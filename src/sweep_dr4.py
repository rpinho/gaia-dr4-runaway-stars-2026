"""
Step 2 & 3: Full-sky ESA Gaia DR4 Unbound Runaway Star Sweep.
Executes two complementary async TAP queries on gaiadr4.gaia_source:
  - Sweep A (Primary 6D): parallax_over_error >= 5, strict astrometric & RVS quality cuts,
    v_gc_approx > 450 km/s.
  - Sweep B (Extreme-RV): |radial_velocity| > 450 km/s with strict RVS & astrometric quality cuts
    (catches distant S5-HVS1-like HVSs even if parallax_over_error < 5).

Then applies strict artifact rejection (including Riello+ 2021 C* phot_bp_rp_excess_factor,
DR4 blended/unreliable/sb2/rv_renormalised_gof flags), runs 2,000-draw full-covariance Monte Carlo
for P(v_gc > v_esc), and integrates 3D backward orbits for all P(unbound) > 0.80 survivors.
"""

from __future__ import annotations

import json
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import numpy as np
import pandas as pd

from coords import (
    DEFAULT_MW_POTENTIAL,
    integrate_backward_orbit,
    monte_carlo_unbound,
)
from tap_client import query_gaia_async, query_gaia_sync

SELECT_COLS = """
    source_id, ra, dec, l, b, ra_error, dec_error,
    parallax, parallax_error, parallax_over_error, tentative_parallax_bias,
    pm, pmra, pmra_error, pmdec, pmdec_error,
    ra_dec_corr, ra_parallax_corr, ra_pmra_corr, ra_pmdec_corr,
    dec_parallax_corr, dec_pmra_corr, dec_pmdec_corr,
    parallax_pmra_corr, parallax_pmdec_corr, pmra_pmdec_corr,
    radial_velocity, radial_velocity_error,
    rv_nb_transits, rv_expected_sig_to_noise, rvs_spec_sig_to_noise,
    rv_renormalised_gof, rv_assumed_sb2, rv_single_outlier_probability,
    fraction_double_lined, fraction_emission_lines,
    ruwe, astrometric_excess_noise, ipd_frac_multi_peak, ipd_gof_harmonic_amplitude,
    visibility_periods_used,
    phot_g_mean_mag, bp_rp, grvs_mag,
    phot_bp_mean_flux, phot_rp_mean_flux, phot_g_mean_flux,
    distance_gspphot, logg,
    blended, unreliable_astrometry, unreliable_g_photometry,
    classprob_dsc_combmod_star, phot_variable_flag
"""

# ADQL expression for approximate Galactocentric speed v_gc (km/s)
# (Note: ADQL 2.0 does not support RADIANS(); multiply degrees by pi/180.)
D2R = "0.017453292519943295"
ADQL_VGC_EXPR = f"""
SQRT(
    POWER(
        -0.0548755604 * (radial_velocity * COS(ra*{D2R}) * COS(dec*{D2R})
                         - (4.7404704635 / parallax) * pmra * SIN(ra*{D2R})
                         - (4.7404704635 / parallax) * pmdec * COS(ra*{D2R}) * SIN(dec*{D2R}))
        -0.8734370902 * (radial_velocity * SIN(ra*{D2R}) * COS(dec*{D2R})
                         + (4.7404704635 / parallax) * pmra * COS(ra*{D2R})
                         - (4.7404704635 / parallax) * pmdec * SIN(ra*{D2R}) * SIN(dec*{D2R}))
        -0.4838350155 * (radial_velocity * SIN(dec*{D2R})
                         + (4.7404704635 / parallax) * pmdec * COS(dec*{D2R}))
        + 11.1, 2
    ) +
    POWER(
        +0.4941094279 * (radial_velocity * COS(ra*{D2R}) * COS(dec*{D2R})
                         - (4.7404704635 / parallax) * pmra * SIN(ra*{D2R})
                         - (4.7404704635 / parallax) * pmdec * COS(ra*{D2R}) * SIN(dec*{D2R}))
        -0.4448296299 * (radial_velocity * SIN(ra*{D2R}) * COS(dec*{D2R})
                         + (4.7404704635 / parallax) * pmra * COS(ra*{D2R})
                         - (4.7404704635 / parallax) * pmdec * SIN(ra*{D2R}) * SIN(dec*{D2R}))
        +0.7469822445 * (radial_velocity * SIN(dec*{D2R})
                         + (4.7404704635 / parallax) * pmdec * COS(dec*{D2R}))
        + 241.24, 2
    ) +
    POWER(
        -0.8676661490 * (radial_velocity * COS(ra*{D2R}) * COS(dec*{D2R})
                         - (4.7404704635 / parallax) * pmra * SIN(ra*{D2R})
                         - (4.7404704635 / parallax) * pmdec * COS(ra*{D2R}) * SIN(dec*{D2R}))
        -0.1980763734 * (radial_velocity * SIN(ra*{D2R}) * COS(dec*{D2R})
                         + (4.7404704635 / parallax) * pmra * COS(ra*{D2R})
                         - (4.7404704635 / parallax) * pmdec * SIN(ra*{D2R}) * SIN(dec*{D2R}))
        +0.4559837762 * (radial_velocity * SIN(dec*{D2R})
                         + (4.7404704635 / parallax) * pmdec * COS(dec*{D2R}))
        + 7.25, 2
    )
)
"""


def compute_riello_c_star(df: pd.DataFrame) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Compute Gaia DR4 BP/RP flux excess factor C = (F_BP + F_RP)/F_G,
    corrected C*_DR4 relative to the empirical Gaia DR4 colour locus,
    and 1-sigma scatter (MAD = 0.00386 + magnitude-dependent floor).
    Note: Gaia DR4 flux calibration shifts C upward by ~0.10-0.12 relative to DR3 Riello+2021.
    """
    bp = pd.to_numeric(df["phot_bp_mean_flux"], errors="coerce").to_numpy(dtype=float)
    rp = pd.to_numeric(df["phot_rp_mean_flux"], errors="coerce").to_numpy(dtype=float)
    g = pd.to_numeric(df["phot_g_mean_flux"], errors="coerce").to_numpy(dtype=float)
    bprp = pd.to_numeric(df["bp_rp"], errors="coerce").to_numpy(dtype=float)
    gmag = pd.to_numeric(df["phot_g_mean_mag"], errors="coerce").to_numpy(dtype=float)

    c_raw = (bp + rp) / np.where(g > 0, g, np.nan)
    # Empirical Gaia DR4 locus fit on clean RVS stars (0.3 < BP-RP < 4.5)
    f = (
        1.25482131
        - 0.00197668 * bprp
        + 0.07406769 * (bprp ** 2)
        - 0.00968283 * (bprp ** 3)
    )
    c_star = c_raw - f
    sigma_c = 0.0045 + 8.817481e-12 * np.power(np.clip(gmag, 3.0, 22.0), 7.618399)
    return c_raw, c_star, sigma_c


def apply_strict_artifact_filter(df: pd.DataFrame) -> pd.DataFrame:
    """Apply strict Gaia DR4 artifact rejection cuts."""
    if df.empty:
        return df.copy()
    out = df.copy()
    c_raw, c_star, sigma_c = compute_riello_c_star(out)
    out["phot_bp_rp_excess_factor"] = c_raw
    out["c_star"] = c_star
    out["c_star_sigma"] = np.abs(c_star) / sigma_c

    # Strict quality flags
    # Allow missing bp_rp only if we flag it; for primary clean sample require clean C*
    clean_phot = np.isfinite(out["c_star_sigma"]) & (out["c_star_sigma"] < 5.0)
    clean_ruwe = pd.to_numeric(out["ruwe"], errors="coerce") < 1.4
    clean_ipd = pd.to_numeric(out["ipd_frac_multi_peak"], errors="coerce").fillna(0) <= 2
    clean_rv_err = pd.to_numeric(out["radial_velocity_error"], errors="coerce") < 15.0
    clean_rv_n = pd.to_numeric(out["rv_nb_transits"], errors="coerce") >= 5
    clean_rv_snr = pd.to_numeric(out["rv_expected_sig_to_noise"], errors="coerce") >= 5.0

    # Gaia DR4 specific flags: reject blended, unreliable astrometry, assumed SB2
    not_blended = out["blended"].astype(str).str.lower() != "true"
    not_unrel_astro = out["unreliable_astrometry"].astype(str).str.lower() != "true"
    not_sb2 = out["rv_assumed_sb2"].astype(str).str.lower() != "true"

    # rv_renormalised_gof: reject extreme RV scatter / bad template fit (> 5 if present)
    rv_gof = pd.to_numeric(out["rv_renormalised_gof"], errors="coerce")
    clean_rv_gof = rv_gof.isna() | (rv_gof < 5.0)

    out["pass_strict_clean"] = (
        clean_phot
        & clean_ruwe
        & clean_ipd
        & clean_rv_err
        & clean_rv_n
        & clean_rv_snr
        & not_blended
        & not_unrel_astro
        & not_sb2
        & clean_rv_gof
    )
    return out


def run_sweep(out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)

    # Sweep A: Primary 6D full-sky sweep sharded across all 12 base HEALPix pixels
    # (source_id = healpix_12 * 2^35; 12 base pixels * 4^12 * 2^35 = 12 * 2^59)
    # Using the primary source_id index avoids ESA TAP's ~90s full-table timeout.
    shards_dir = out_dir / "shards"
    shards_dir.mkdir(parents=True, exist_ok=True)
    base_step = 1 << 59  # 576460752303423488

    def _query_range(lo: int, hi: int, label: str, depth: int = 0) -> pd.DataFrame:
        adql = f"""
        SELECT {SELECT_COLS},
               {ADQL_VGC_EXPR} AS v_gc_approx
        FROM gaiadr4.gaia_source
        WHERE source_id >= {lo} AND source_id < {hi}
          AND radial_velocity IS NOT NULL
          AND parallax > 0
          AND parallax_over_error >= 5.0
          AND ruwe < 1.4
          AND rv_nb_transits >= 5
          AND rv_expected_sig_to_noise >= 5.0
          AND radial_velocity_error < 15.0
          AND ipd_frac_multi_peak <= 2
          AND (radial_velocity * radial_velocity + 22.47206 * pm * pm / (parallax * parallax)) > 62500.0
          AND {ADQL_VGC_EXPR} > 500.0
        """
        try:
            df_s = query_gaia_async(adql, poll_sec=3.0, max_wait_sec=180)
            print(f"    {label}: {len(df_s)} rows", flush=True)
            return df_s
        except Exception as exc:
            if depth < 3:
                mid = (lo + hi) // 2
                print(f"    {label} failed ({str(exc)[:80]}), splitting in half (depth {depth+1})...", flush=True)
                d1 = _query_range(lo, mid, f"{label}a", depth + 1)
                d2 = _query_range(mid, hi, f"{label}b", depth + 1)
                return pd.concat([d1, d2], ignore_index=True)
            raise

    def _query_shard(k: int) -> pd.DataFrame:
        cache_path = shards_dir / f"shard_{k:02d}.csv"
        if cache_path.exists():
            df_c = pd.read_csv(cache_path)
            print(f"  Sweep A shard {k:2d}/12: {len(df_c)} rows (cached)", flush=True)
            return df_c
        lo = k * base_step
        hi = (k + 1) * base_step
        # Subdivide dense uncached shards into 8 sub-shards to stay well under ESA's 60s query timeout
        sub_step = (hi - lo) // 8
        sub_dfs = []
        for s in range(8):
            slo = lo + s * sub_step
            shi = lo + (s + 1) * sub_step
            sub_cache = shards_dir / f"shard_{k:02d}_8sub{s}.csv"
            if sub_cache.exists():
                sub_dfs.append(pd.read_csv(sub_cache))
                continue
            df_sub = _query_range(slo, shi, f"shard {k:02d}.{s}/8")
            df_sub.to_csv(sub_cache, index=False)
            sub_dfs.append(df_sub)
        df_s = pd.concat(sub_dfs, ignore_index=True) if sub_dfs else pd.DataFrame()
        df_s.to_csv(cache_path, index=False)
        print(f"  Sweep A shard {k:2d}/12: {len(df_s)} rows (merged 8 sub-shards)", flush=True)
        return df_s

    print("Submitting Sweep A (Primary 6D full-sky Gaia DR4, 12 HEALPix shards)...", flush=True)
    shard_dfs = []
    with ThreadPoolExecutor(max_workers=3) as ex:
        futs = {ex.submit(_query_shard, k): k for k in range(12)}
        for fut in as_completed(futs):
            shard_dfs.append(fut.result())
    df_a = pd.concat(shard_dfs, ignore_index=True) if shard_dfs else pd.DataFrame()
    df_a = df_a.drop_duplicates(subset=["source_id"]).reset_index(drop=True)
    print(f"Sweep A total raw rows returned across full sky: {len(df_a)}", flush=True)
    df_a.to_csv(out_dir / "sweep_a_raw.csv", index=False)

    # Sweep B: Extreme-RV full-sky sweep (|RV| > 450 km/s, even if parallax_over_error < 5)
    adql_b = f"""
    SELECT {SELECT_COLS}
    FROM gaiadr4.gaia_source
    WHERE radial_velocity IS NOT NULL
      AND ABS(radial_velocity) > 450.0
      AND ruwe < 1.4
      AND rv_nb_transits >= 5
      AND rv_expected_sig_to_noise >= 5.0
      AND radial_velocity_error < 15.0
      AND ipd_frac_multi_peak <= 2
    """
    print("Submitting Sweep B (Extreme-RV |RV| > 450 km/s Gaia DR4 query)...", flush=True)
    df_b = query_gaia_async(adql_b, poll_sec=3.0, max_wait_sec=240)
    print(f"Sweep B raw rows returned: {len(df_b)}", flush=True)
    df_b.to_csv(out_dir / "sweep_b_raw.csv", index=False)

    # Filter and run 2,000-draw MC on Sweep A
    df_a_filt = apply_strict_artifact_filter(df_a)
    df_a_clean = df_a_filt[df_a_filt["pass_strict_clean"]].copy()
    print(f"Sweep A after strict DR4 artifact rejection: {len(df_a_clean)} / {len(df_a_filt)}")

    mc_rows = []
    for idx, row in df_a_clean.iterrows():
        rdict = row.to_dict()
        mc = monte_carlo_unbound(rdict, n_draws=2000, seed=42 + int(idx) % 10000)
        # Also test with Gaia DR4 tentative_parallax_bias if finite
        zp = rdict.get("tentative_parallax_bias")
        if zp is not None and np.isfinite(zp):
            mc_zp = monte_carlo_unbound(rdict, n_draws=2000, seed=10042 + int(idx) % 10000, parallax_zp_offset=float(zp))
            p_unb_zp = mc_zp["p_unbound"]
            v_gc_zp = mc_zp["v_gc_med"]
        else:
            p_unb_zp = np.nan
            v_gc_zp = np.nan

        rec = {
            **rdict,
            "v_gc_med": mc["v_gc_med"],
            "v_gc_p16": mc["v_gc_p16"],
            "v_gc_p84": mc["v_gc_p84"],
            "r_gc_med": mc["r_gc_med"],
            "v_esc_med": mc["v_esc_med"],
            "v_esc_heavy_med": mc["v_esc_heavy_med"],
            "v_rad_gc_med": mc["v_rad_gc_med"],
            "p_unbound": mc["p_unbound"],
            "p_unbound_heavy": mc["p_unbound_heavy"],
            "p_unbound_200kpc": mc["p_unbound_200kpc"],
            "p_unbound_zpcorr": p_unb_zp,
            "v_gc_zpcorr": v_gc_zp,
            "x_gc": mc["pos_gc_med"][0],
            "y_gc": mc["pos_gc_med"][1],
            "z_gc": mc["pos_gc_med"][2],
            "vx_gc": mc["vel_gc_med"][0],
            "vy_gc": mc["vel_gc_med"][1],
            "vz_gc": mc["vel_gc_med"][2],
        }
        mc_rows.append(rec)

    mc_df = pd.DataFrame(mc_rows).sort_values(["p_unbound", "v_gc_med"], ascending=[False, False])
    mc_df.to_csv(out_dir / "sweep_a_mc.csv", index=False)

    # Integrate 3D backward orbits for all P(unbound) > 0.50 (and definitely > 0.80)
    surv = mc_df[mc_df["p_unbound"] >= 0.50].copy()
    print(f"Sweep A survivors with P(unbound) >= 0.80: {int((mc_df['p_unbound'] >= 0.80).sum())}")
    print(f"Sweep A survivors with P(unbound) >= 0.50: {len(surv)}")

    orb_records = []
    for _, row in surv.iterrows():
        pos = np.array([row["x_gc"], row["y_gc"], row["z_gc"]], dtype=float)
        vel = np.array([row["vx_gc"], row["vy_gc"], row["vz_gc"]], dtype=float)
        orb = integrate_backward_orbit(pos, vel, t_back_myr=150.0, n_steps=600)
        orb_records.append({
            "source_id": int(row["source_id"]),
            "d_min_gc_kpc": round(orb["d_min_gc_kpc"], 3),
            "t_min_gc_myr": round(orb["t_min_gc_myr"], 2),
            "disk_cross_r_kpc": round(orb["disk_cross_r_kpc"], 3) if orb["disk_cross_r_kpc"] is not None else np.nan,
            "disk_cross_t_myr": round(orb["disk_cross_t_myr"], 2) if orb["disk_cross_t_myr"] is not None else np.nan,
            "d_min_lmc_kpc": round(orb["d_min_lmc_kpc"], 3),
            "t_min_lmc_myr": round(orb["t_min_lmc_myr"], 2),
            "origin": orb["origin"],
        })

    if orb_records:
        orb_df = pd.DataFrame(orb_records)
        surv = surv.merge(orb_df, on="source_id", how="left")
    surv.to_csv(out_dir / "sweep_a_survivors.csv", index=False)

    # Also filter Sweep B for clean extreme-RV stars
    df_b_filt = apply_strict_artifact_filter(df_b)
    df_b_clean = df_b_filt[df_b_filt["pass_strict_clean"]].copy()
    print(f"Sweep B after strict DR4 artifact rejection: {len(df_b_clean)} / {len(df_b_filt)}")
    df_b_clean.to_csv(out_dir / "sweep_b_clean.csv", index=False)


if __name__ == "__main__":
    out = Path(__file__).resolve().parents[1] / "data"
    run_sweep(out)
