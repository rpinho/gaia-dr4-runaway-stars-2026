"""
Deep forensic vetting of all ZP-corrected unbound Gaia DR4 survivors (P_zp >= 0.50):
  1. Compare Gaia DR4 vs Gaia DR3 (parallax, pm, radial_velocity, ruwe) via live ESA TAP.
  2. Compute ZP-corrected 3D backward orbits (Sgr A*, LMC, Galactic disk) with MC error propagation.
  3. Run exhaustive prior-art cross-match (SIMBAD TAP, VizieR HVS catalogs, arXiv API).
"""

from __future__ import annotations

import time
from pathlib import Path
import numpy as np
import pandas as pd

from coords import (
    DEFAULT_MW_POTENTIAL,
    HEAVY_MW_POTENTIAL,
    icrs_to_galactocentric,
    integrate_backward_orbit,
    monte_carlo_unbound,
)
from tap_client import query_gaia_sync
from prior_art import check_candidate_prior_art


def is_rvs_epoch_artifact(
    rv: float,
    rv_median_robust: float | None,
    rv_mad: float | None,
    rv_nb_stat_transits_robust: float | None,
) -> bool:
    """Reject combined-CCF RVS aliases whose robust epoch statistics disagree with the published RV."""
    if pd.notna(rv_median_robust) and abs(float(rv) - float(rv_median_robust)) >= 50.0:
        return True
    if pd.notna(rv_mad) and float(rv_mad) >= 100.0:
        return True
    if pd.notna(rv_nb_stat_transits_robust) and float(rv_nb_stat_transits_robust) < 5:
        return True
    return False


def vet_all_zp_survivors(data_dir: Path) -> pd.DataFrame:
    df = pd.read_csv(data_dir / "sweep_a_mc.csv")
    surv = df[df["p_unbound_zpcorr"] >= 0.50].sort_values(
        ["p_unbound_zpcorr", "v_gc_zpcorr"], ascending=[False, False]
    ).reset_index(drop=True)
    print(f"Vetting {len(surv)} ZP-corrected candidates (P_zp >= 0.50; {int((surv['p_unbound_zpcorr'] >= 0.80).sum())} with P_zp >= 0.80)...")

    # 1. Batch query Gaia DR3 for all candidate source_ids
    sids = ",".join(str(int(s)) for s in surv["source_id"])
    adql_dr3 = f"""
    SELECT source_id, parallax AS dr3_plx, parallax_error AS dr3_plx_err,
           pmra AS dr3_pmra, pmdec AS dr3_pmdec,
           radial_velocity AS dr3_rv, radial_velocity_error AS dr3_rv_err,
           rv_nb_transits AS dr3_rv_n, rv_expected_sig_to_noise AS dr3_rv_snr,
           ruwe AS dr3_ruwe, phot_g_mean_mag AS dr3_g
    FROM gaiadr3.gaia_source
    WHERE source_id IN ({sids})
    """
    dr3_df = query_gaia_sync(adql_dr3, timeout=60)
    print(f"Matched {len(dr3_df)}/{len(surv)} in gaiadr3.gaia_source")

    # 2. Query gaiadr4.all_source_rvs for extra RVS & epoch-consistency diagnostics
    adql_rvs = f"""
    SELECT source_id, rv_template_teff, rv_template_logg, rv_template_fe_h,
           rv_chisq_pvalue, rv_amplitude_robust, rv_time_duration,
           rv_median_robust, rv_mean_robust, rv_mad, rv_std_dev,
           rv_nb_stat_transits_robust, rv_nb_deblended_transits, rv_mean_ccf_max
    FROM gaiadr4.all_source_rvs
    WHERE source_id IN ({sids})
    """
    try:
        rvs_df = query_gaia_sync(adql_rvs, timeout=60)
        print(f"Matched {len(rvs_df)}/{len(surv)} in gaiadr4.all_source_rvs")
    except Exception as exc:
        print(f"Note: gaiadr4.all_source_rvs query skipped ({str(exc)[:100]})")
        rvs_df = pd.DataFrame(columns=["source_id"])

    surv = surv.merge(dr3_df, on="source_id", how="left")
    if not rvs_df.empty:
        surv = surv.merge(rvs_df, on="source_id", how="left")

    # 3. Re-compute ZP-corrected 3D orbits + heavy-halo ZP P(unbound) + prior-art check
    extra_rows = []
    for idx, r in surv.iterrows():
        sid = int(r["source_id"])
        zp = float(r["tentative_parallax_bias"])
        mc_zp = monte_carlo_unbound(r.to_dict(), n_draws=2000, seed=7000 + idx, parallax_zp_offset=zp)
        pos_zp = np.array(mc_zp["pos_gc_med"], dtype=float)
        vel_zp = np.array(mc_zp["vel_gc_med"], dtype=float)
        orb = integrate_backward_orbit(pos_zp, vel_zp, t_back_myr=150.0, n_steps=600)

        pa = check_candidate_prior_art(sid, float(r["ra"]), float(r["dec"]))
        time.sleep(0.4)

        # Forensic RVS / astrometry flags
        d_zp = 1.0 / (float(r["parallax"]) - zp)
        v_tan_zp = 4.74047 * float(r["pm"]) * d_zp
        rv = float(r["radial_velocity"])
        dr3_rv = r.get("dr3_rv")
        dr3_rv_diff = abs(rv - float(dr3_rv)) if pd.notna(dr3_rv) else np.nan
        # Flag suspicious faint-M-dwarf low-SNR RV-only artifact (v_tan < 50 km/s, |RV| > 450, bp_rp > 2.5, snrRV < 7)
        rv_artifact_suspect = (
            (v_tan_zp < 50.0)
            and (abs(rv) > 450.0)
            and (float(r["bp_rp"]) > 2.5)
            and (float(r["rv_expected_sig_to_noise"]) < 7.0)
        )
        # Also flag if DR3 had a completely different RV (|diff| > 50 km/s)
        if pd.notna(dr3_rv_diff) and dr3_rv_diff > 50.0:
            rv_artifact_suspect = True
        # Automated gaiadr4.all_source_rvs epoch-consistency gate (catches combined-CCF aliases like DR4 2004993542424302464)
        if is_rvs_epoch_artifact(
            rv,
            r.get("rv_median_robust"),
            r.get("rv_mad"),
            r.get("rv_nb_stat_transits_robust"),
        ):
            rv_artifact_suspect = True

        extra_rows.append({
            "source_id": sid,
            "d_zp_kpc": round(d_zp, 3),
            "v_tan_zp_kms": round(v_tan_zp, 1),
            "v_gc_zp_med": round(mc_zp["v_gc_med"], 1),
            "v_gc_zp_p16": round(mc_zp["v_gc_p16"], 1),
            "v_gc_zp_p84": round(mc_zp["v_gc_p84"], 1),
            "r_gc_zp_med": round(mc_zp["r_gc_med"], 2),
            "v_esc_zp_med": round(mc_zp["v_esc_med"], 1),
            "p_unb_zp_def": round(mc_zp["p_unbound"], 4),
            "p_unb_zp_hvy": round(mc_zp["p_unbound_heavy"], 4),
            "p_unb_zp_200": round(mc_zp["p_unbound_200kpc"], 4),
            "x_gc_zp": round(pos_zp[0], 3),
            "y_gc_zp": round(pos_zp[1], 3),
            "z_gc_zp": round(pos_zp[2], 3),
            "vx_gc_zp": round(vel_zp[0], 1),
            "vy_gc_zp": round(vel_zp[1], 1),
            "vz_gc_zp": round(vel_zp[2], 1),
            "d_min_gc_kpc": round(orb["d_min_gc_kpc"], 2),
            "t_min_gc_myr": round(orb["t_min_gc_myr"], 2),
            "disk_cross_r_kpc": round(orb["disk_cross_r_kpc"], 2) if orb["disk_cross_r_kpc"] is not None else np.nan,
            "disk_cross_t_myr": round(orb["disk_cross_t_myr"], 2) if orb["disk_cross_t_myr"] is not None else np.nan,
            "d_min_lmc_kpc": round(orb["d_min_lmc_kpc"], 2),
            "t_min_lmc_myr": round(orb["t_min_lmc_myr"], 2),
            "origin_zp": orb["origin"],
            "dr3_rv_diff": round(dr3_rv_diff, 1) if pd.notna(dr3_rv_diff) else np.nan,
            "rv_artifact_suspect": rv_artifact_suspect,
            "simbad_hit": pa["simbad_hit"],
            "simbad_id": pa["simbad_id"],
            "simbad_otype": pa["simbad_otype"],
            "simbad_nbref": pa["simbad_nbref"],
            "simbad_rv": pa["simbad_rv"],
            "vizier_hvs_hits": pa["vizier_hvs_hits"],
            "arxiv_hits": pa["arxiv_hits"],
            "prior_art_status": pa["prior_art_status"],
        })

    vet_df = surv.merge(pd.DataFrame(extra_rows), on="source_id", how="left")
    vet_df.to_csv(data_dir / "zp_survivors_vetted.csv", index=False)

    print("\n=== FORENSIC VETTING SUMMARY (ALL P_zp >= 0.50) ===")
    for i, r in vet_df.iterrows():
        dr3_rv_s = f"{r['dr3_rv']:+.1f}" if pd.notna(r.get("dr3_rv")) else "None"
        print(
            f"{i+1:2d}. DR4 {int(r['source_id']):19d} | G={r['phot_g_mean_mag']:5.2f} bprp={r['bp_rp']:4.2f} "
            f"d_zp={r['d_zp_kpc']:4.2f}kpc v_tan={r['v_tan_zp_kms']:5.1f} RV_DR4={r['radial_velocity']:+6.1f} (DR3={dr3_rv_s:>6s}) "
            f"v_gc={r['v_gc_zp_med']:6.1f}±{(r['v_gc_zp_p84']-r['v_gc_zp_p16'])/2:4.1f} "
            f"P_zp={r['p_unb_zp_def']:.3f} P_hvy={r['p_unb_zp_hvy']:.3f} | "
            f"suspect={str(r['rv_artifact_suspect']):5s} | {r['origin_zp']:30s} | "
            f"{r['prior_art_status']} SIMBAD={r['simbad_id']!r} ({r['simbad_otype']}, nref={r['simbad_nbref']}) Viz={r['vizier_hvs_hits']!r}"
        )
    return vet_df


if __name__ == "__main__":
    vet_all_zp_survivors(Path(__file__).resolve().parents[1] / "data")
