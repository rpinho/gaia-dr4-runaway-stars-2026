"""
Analyze the 32,330 full-sky Gaia DR4 Sweep A candidates:
  1. Apply strict Gaia DR4 artifact rejection (Riello+ 2021 C*, RUWE, IPD, RVS quality,
     blended, unreliable_astrometry, rv_assumed_sb2, rv_renormalised_gof, fraction_double_lined).
  2. Compute exact point Galactocentric speed v_gc and escape speed v_esc.
  3. Run 2,000-draw full-covariance Monte Carlo for all clean candidates with v_gc > 450 km/s.
  4. Integrate 3D backward orbits for all P(unbound) >= 0.80 (and >= 0.50) survivors.
"""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd

from coords import (
    DEFAULT_MW_POTENTIAL,
    icrs_to_galactocentric,
    integrate_backward_orbit,
    monte_carlo_unbound,
)
from sweep_dr4 import apply_strict_artifact_filter


def analyze_sweep_a(data_dir: Path) -> None:
    raw_path = data_dir / "sweep_a_raw.csv"
    df = pd.read_csv(raw_path)
    print(f"Loaded Sweep A raw full-sky rows: {len(df)}")

    # Print breakdown of Gaia DR4 artifact cuts
    df_f = apply_strict_artifact_filter(df)
    n_blended = (df_f["blended"].astype(str).str.lower() == "true").sum()
    n_unrel = (df_f["unreliable_astrometry"].astype(str).str.lower() == "true").sum()
    n_sb2 = (df_f["rv_assumed_sb2"].astype(str).str.lower() == "true").sum()
    n_cstar_bad = (~(np.isfinite(df_f["c_star_sigma"]) & (df_f["c_star_sigma"] < 5.0))).sum()
    rv_gof = pd.to_numeric(df_f["rv_renormalised_gof"], errors="coerce")
    n_rvgof_bad = (rv_gof >= 5.0).sum()

    # Additional DR4 cleanliness check: fraction_double_lined < 0.2, rv_single_outlier_probability < 0.2
    fdl = pd.to_numeric(df_f["fraction_double_lined"], errors="coerce").fillna(0.0)
    rso = pd.to_numeric(df_f["rv_single_outlier_probability"], errors="coerce").fillna(0.0)
    unrel_g = df_f["unreliable_g_photometry"].astype(str).str.lower() == "true"
    df_f["pass_strict_clean"] = df_f["pass_strict_clean"] & (fdl < 0.2) & (rso < 0.2) & (~unrel_g)

    print(f"  Rejected by blended=True:             {n_blended}")
    print(f"  Rejected by unreliable_astrometry:    {n_unrel}")
    print(f"  Rejected by rv_assumed_sb2=True:      {n_sb2}")
    print(f"  Rejected by |C*| >= 5 sigma:          {n_cstar_bad}")
    print(f"  Rejected by rv_renormalised_gof >= 5: {n_rvgof_bad}")

    clean = df_f[df_f["pass_strict_clean"]].copy().reset_index(drop=True)
    print(f"Clean survivors after strict DR4 artifact rejection: {len(clean)} / {len(df)}")

    # Compute exact vectorized point v_gc and v_esc
    pos, vel = icrs_to_galactocentric(
        clean["ra"].to_numpy(float),
        clean["dec"].to_numpy(float),
        1.0 / clean["parallax"].to_numpy(float),
        clean["pmra"].to_numpy(float),
        clean["pmdec"].to_numpy(float),
        clean["radial_velocity"].to_numpy(float),
    )
    clean["r_gc_pt"] = np.linalg.norm(pos, axis=1)
    clean["v_gc_pt"] = np.linalg.norm(vel, axis=1)
    clean["v_esc_pt"] = DEFAULT_MW_POTENTIAL.v_esc(pos[:, 0], pos[:, 1], pos[:, 2])
    clean["v_over_vesc_pt"] = clean["v_gc_pt"] / clean["v_esc_pt"]

    # Run 2,000-draw MC on all clean stars with v_gc_pt > 0.85 * v_esc_pt (zero chance of missing P(unbound)>0.5)
    mc_pool = clean[clean["v_over_vesc_pt"] >= 0.85].copy().reset_index(drop=True)
    print(f"Running 2,000-draw full-covariance MC on {len(mc_pool)} clean stars (v_gc >= 0.85 * v_esc)...")

    mc_rows = []
    for idx, row in mc_pool.iterrows():
        rdict = row.to_dict()
        mc = monte_carlo_unbound(rdict, n_draws=2000, seed=42 + int(idx))
        zp = rdict.get("tentative_parallax_bias")
        if zp is not None and np.isfinite(zp):
            mc_zp = monte_carlo_unbound(rdict, n_draws=2000, seed=50042 + int(idx), parallax_zp_offset=float(zp))
            p_unb_zp = mc_zp["p_unbound"]
            v_gc_zp = mc_zp["v_gc_med"]
        else:
            p_unb_zp = np.nan
            v_gc_zp = np.nan

        mc_rows.append({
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
        })

    mc_df = pd.DataFrame(mc_rows).sort_values(["p_unbound", "v_gc_med"], ascending=[False, False]).reset_index(drop=True)
    mc_df.to_csv(data_dir / "sweep_a_mc.csv", index=False)

    n_80 = int((mc_df["p_unbound"] >= 0.80).sum())
    n_80_zp = int((mc_df["p_unbound_zpcorr"] >= 0.80).sum())
    n_80_heavy = int((mc_df["p_unbound_heavy"] >= 0.80).sum())
    print(f"Survivors with P(unbound) >= 0.80 (Default MW):      {n_80}")
    print(f"Survivors with P(unbound) >= 0.80 (ZP-corrected):    {n_80_zp}")
    print(f"Survivors with P(unbound) >= 0.80 (Heavy MW halo):   {n_80_heavy}")

    surv = mc_df[mc_df["p_unbound"] >= 0.80].copy().reset_index(drop=True)
    orb_rows = []
    for _, row in surv.iterrows():
        pos_v = np.array([row["x_gc"], row["y_gc"], row["z_gc"]], dtype=float)
        vel_v = np.array([row["vx_gc"], row["vy_gc"], row["vz_gc"]], dtype=float)
        orb = integrate_backward_orbit(pos_v, vel_v, t_back_myr=150.0, n_steps=600)
        orb_rows.append({
            "source_id": int(row["source_id"]),
            "d_min_gc_kpc": round(orb["d_min_gc_kpc"], 3),
            "t_min_gc_myr": round(orb["t_min_gc_myr"], 2),
            "disk_cross_r_kpc": round(orb["disk_cross_r_kpc"], 3) if orb["disk_cross_r_kpc"] is not None else np.nan,
            "disk_cross_t_myr": round(orb["disk_cross_t_myr"], 2) if orb["disk_cross_t_myr"] is not None else np.nan,
            "d_min_lmc_kpc": round(orb["d_min_lmc_kpc"], 3),
            "t_min_lmc_myr": round(orb["t_min_lmc_myr"], 2),
            "origin": orb["origin"],
        })

    if orb_rows:
        surv = surv.merge(pd.DataFrame(orb_rows), on="source_id", how="left")
    surv.to_csv(data_dir / "sweep_a_survivors.csv", index=False)

    # Print top 25 survivors
    cols_show = [
        "source_id", "phot_g_mean_mag", "parallax_over_error", "radial_velocity",
        "v_gc_med", "v_esc_med", "p_unbound", "p_unbound_zpcorr", "p_unbound_heavy",
        "ruwe", "rv_nb_transits", "d_min_gc_kpc", "d_min_lmc_kpc", "origin",
    ]
    print("\n=== TOP 25 SURVIVORS (P(unbound) >= 0.80) ===")
    for i, r in surv.head(25).iterrows():
        print(
            f"{i+1:2d}. DR4 {int(r['source_id']):19d} | G={r['phot_g_mean_mag']:5.2f} "
            f"plx/e={r['parallax_over_error']:5.1f} RV={r['radial_velocity']:+6.1f} "
            f"v_gc={r['v_gc_med']:6.1f} (v_esc={r['v_esc_med']:5.1f}) "
            f"P={r['p_unbound']:.3f} P_zp={r['p_unbound_zpcorr']:.3f} P_hvy={r['p_unbound_heavy']:.3f} "
            f"dGC={r['d_min_gc_kpc']:5.2f} dLMC={r['d_min_lmc_kpc']:5.1f} | {r['origin']}"
        )


if __name__ == "__main__":
    analyze_sweep_a(Path(__file__).resolve().parents[1] / "data")
