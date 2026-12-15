"""
Step 1: Positive Controls verification against live ESA Gaia DR4 + SIMBAD.
Recovers known hypervelocity stars in gaiadr4.gaia_source to verify:
  - ICRS -> Galactocentric transform
  - Escape velocity curve and P(v_gc > v_esc)
  - Backward orbit integration (e.g., S5-HVS1 -> Galactic Center)
"""

from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import pandas as pd

from coords import (
    DEFAULT_MW_POTENTIAL,
    icrs_to_galactocentric,
    integrate_backward_orbit,
    monte_carlo_unbound,
)
from tap_client import query_gaia_sync, query_simbad_sync

# Known HVS positive controls with literature coordinates, spectroscopic RV (km/s), and distance (kpc)
# (used as fallback when Gaia RVS is unavailable for faint/hot B-stars or parallax SNR < 5)
POSITIVE_CONTROLS = [
    {"name": "S5-HVS1", "ra": 343.71535, "dec": -51.19474, "lit_rv": 1017.0, "lit_dist_kpc": 8.88, "lit_vgc": 1755.0, "lit_origin": "Galactic Center"},
    {"name": "HVS1", "ra": 136.93746, "dec": 2.75189, "lit_rv": 831.1, "lit_dist_kpc": 102.0, "lit_vgc": 673.0, "lit_origin": "Galactic Center"},
    {"name": "HVS4", "ra": 138.25421, "dec": 30.85550, "lit_rv": 600.9, "lit_dist_kpc": 64.0, "lit_vgc": 551.0, "lit_origin": "Galactic Center"},
    {"name": "HVS5", "ra": 139.49783, "dec": 67.37731, "lit_rv": 545.5, "lit_dist_kpc": 45.0, "lit_vgc": 648.0, "lit_origin": "Galactic Center"},
    {"name": "HVS7", "ra": 173.30050, "dec": 1.14025, "lit_rv": 526.9, "lit_dist_kpc": 52.0, "lit_vgc": 491.0, "lit_origin": "Galactic Center"},
    {"name": "HVS8", "ra": 145.55850, "dec": 20.05614, "lit_rv": 499.3, "lit_dist_kpc": 53.0, "lit_vgc": 417.0, "lit_origin": "Galactic Center"},
    {"name": "HVS9", "ra": 155.40450, "dec": -0.87633, "lit_rv": 616.8, "lit_dist_kpc": 74.0, "lit_vgc": 468.0, "lit_origin": "Galactic Center"},
    {"name": "HVS10", "ra": 180.90771, "dec": 18.04733, "lit_rv": 467.9, "lit_dist_kpc": 52.0, "lit_vgc": 422.0, "lit_origin": "Galactic Center"},
    {"name": "HVS17", "ra": 250.48471, "dec": 47.39611, "lit_rv": 250.2, "lit_dist_kpc": 49.0, "lit_vgc": 438.0, "lit_origin": "Galactic Center"},
    {"name": "PG 1610+062", "ra": 243.22172, "dec": 6.09411, "lit_rv": 157.4, "lit_dist_kpc": 17.3, "lit_vgc": 550.0, "lit_origin": "Galactic Disk"},
    {"name": "HE 0437-5439 (HVS3)", "ra": 69.55333, "dec": -54.55333, "lit_rv": 723.0, "lit_dist_kpc": 61.0, "lit_vgc": 560.0, "lit_origin": "LMC"},
    {"name": "HD 271791", "ra": 90.61617, "dec": -66.79136, "lit_rv": 441.0, "lit_dist_kpc": 21.0, "lit_vgc": 530.0, "lit_origin": "Outer Disk"},
    {"name": "LP 40-365", "ra": 226.62500, "dec": 75.32444, "lit_rv": 498.0, "lit_dist_kpc": 0.61, "lit_vgc": 852.0, "lit_origin": "Type Iax SN / Disk"},
]

GAIA_COLS = """
    source_id, ra, dec, ra_error, dec_error,
    parallax, parallax_error, parallax_over_error,
    pmra, pmra_error, pmdec, pmdec_error,
    ra_dec_corr, ra_parallax_corr, ra_pmra_corr, ra_pmdec_corr,
    dec_parallax_corr, dec_pmra_corr, dec_pmdec_corr,
    parallax_pmra_corr, parallax_pmdec_corr, pmra_pmdec_corr,
    radial_velocity, radial_velocity_error,
    rv_nb_transits, rv_expected_sig_to_noise, rv_renormalised_gof,
    ruwe, ipd_frac_multi_peak,
    phot_g_mean_mag, bp_rp,
    phot_bp_mean_flux, phot_rp_mean_flux, phot_g_mean_flux,
    blended, unreliable_astrometry, rv_assumed_sb2, tentative_parallax_bias
"""


def run_positive_controls(out_dir: Path) -> pd.DataFrame:
    rows = []
    for ctrl in POSITIVE_CONTROLS:
        ra, dec = ctrl["ra"], ctrl["dec"]
        adql = f"""
        SELECT TOP 3 {GAIA_COLS},
               DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra:.6f}, {dec:.6f})) * 3600.0 AS sep_arcsec
        FROM gaiadr4.gaia_source
        WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {10.0/3600.0:.6f}))
        ORDER BY sep_arcsec ASC
        """
        df = query_gaia_sync(adql, timeout=60)
        if df.empty:
            print(f"[MISS] {ctrl['name']} not found within 10 arcsec")
            rows.append({"name": ctrl["name"], "found_dr4": False})
            continue

        # Pick closest match (or brightest if multiple within 2 arcsec)
        best = df.iloc[0].to_dict()
        has_rv = best.get("radial_velocity") is not None and np.isfinite(best["radial_velocity"])
        plx = best.get("parallax")
        plx_snr = best.get("parallax_over_error")
        use_gaia_dist = (plx is not None and np.isfinite(plx) and plx > 0 and plx_snr is not None and plx_snr >= 5.0)

        dist_kpc = (1.0 / float(plx)) if use_gaia_dist else ctrl["lit_dist_kpc"]
        rv_use = float(best["radial_velocity"]) if has_rv else ctrl["lit_rv"]
        pmra = float(best["pmra"]) if (best.get("pmra") is not None and np.isfinite(best["pmra"])) else 0.0
        pmdec = float(best["pmdec"]) if (best.get("pmdec") is not None and np.isfinite(best["pmdec"])) else 0.0

        pos_gc, vel_gc = icrs_to_galactocentric(
            float(best["ra"]), float(best["dec"]), dist_kpc, pmra, pmdec, rv_use
        )
        r_gc = float(np.linalg.norm(pos_gc))
        v_gc = float(np.linalg.norm(vel_gc))
        v_esc = float(DEFAULT_MW_POTENTIAL.v_esc(pos_gc[0], pos_gc[1], pos_gc[2]))

        orb = integrate_backward_orbit(pos_gc, vel_gc, t_back_myr=120.0, n_steps=400)

        # If full 6D Gaia DR4 with plx_snr >= 5 and RV exists, also run MC
        p_unbound_gaia = np.nan
        if has_rv and use_gaia_dist:
            mc = monte_carlo_unbound(best, n_draws=2000, seed=42)
            p_unbound_gaia = mc["p_unbound"]

        rec = {
            "name": ctrl["name"],
            "found_dr4": True,
            "source_id": int(best["source_id"]),
            "sep_arcsec": round(float(best["sep_arcsec"]), 3),
            "g_mag": round(float(best["phot_g_mean_mag"]), 2) if best.get("phot_g_mean_mag") is not None else np.nan,
            "parallax": best.get("parallax"),
            "parallax_over_error": plx_snr,
            "pmra": pmra,
            "pmdec": pmdec,
            "gaia_rv": float(best["radial_velocity"]) if has_rv else np.nan,
            "rv_used": rv_use,
            "dist_used_kpc": round(dist_kpc, 3),
            "dist_source": "Gaia_DR4" if use_gaia_dist else "Literature",
            "r_gc_kpc": round(r_gc, 2),
            "v_gc_kms": round(v_gc, 1),
            "v_esc_kms": round(v_esc, 1),
            "unbound_point": bool(v_gc > v_esc),
            "p_unbound_gaia6d": p_unbound_gaia,
            "lit_vgc": ctrl["lit_vgc"],
            "d_min_gc_kpc": round(orb["d_min_gc_kpc"], 2),
            "t_min_gc_myr": round(orb["t_min_gc_myr"], 2),
            "d_min_lmc_kpc": round(orb["d_min_lmc_kpc"], 2),
            "inferred_origin": orb["origin"],
            "lit_origin": ctrl["lit_origin"],
            "ruwe": best.get("ruwe"),
        }
        rows.append(rec)
        print(
            f"[OK] {rec['name']:18s} DR4={rec['source_id']} G={rec['g_mag']:5.2f} "
            f"plx/e={str(round(plx_snr,1)) if plx_snr is not None else 'None':>6s} "
            f"RV={rv_use:7.1f} ({'DR4' if has_rv else 'Lit'}) "
            f"v_gc={v_gc:6.1f} (v_esc={v_esc:5.1f}, lit={ctrl['lit_vgc']}) "
            f"dGC={rec['d_min_gc_kpc']:5.2f}kpc -> {rec['inferred_origin']}"
        )

    res_df = pd.DataFrame(rows)
    res_df.to_csv(out_dir / "positive_controls.csv", index=False)
    return res_df


if __name__ == "__main__":
    out = Path(__file__).resolve().parents[1] / "data"
    out.mkdir(parents=True, exist_ok=True)
    run_positive_controls(out)
