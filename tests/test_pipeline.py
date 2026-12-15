"""End-to-end data integrity and filter tests for the Gaia DR4 unbound HVS pipeline."""

import sys
from pathlib import Path
import pandas as pd

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE / "src"))

from sweep_dr4 import apply_strict_artifact_filter
from vet_survivors import is_rvs_epoch_artifact


def test_positive_controls_csv_recall():
    pc = pd.read_csv(BASE / "data" / "positive_controls.csv")
    assert len(pc) == 13
    assert int(pc["found_dr4"].sum()) == 13
    # All 12 genuinely unbound HVS controls are unbound; PG 1610+062 is bound
    s5 = pc[pc["name"] == "S5-HVS1"].iloc[0]
    assert s5["v_gc_kms"] > 1600.0
    assert s5["d_min_gc_kpc"] < 0.2
    hvs3 = pc[pc["name"] == "HE 0437-5439 (HVS3)"].iloc[0]
    assert "LMC" in hvs3["inferred_origin"]
    pg = pc[pc["name"] == "PG 1610+062"].iloc[0]
    assert not bool(pg["unbound_point"])
    assert "disk" in pg["inferred_origin"].lower()


def test_vetted_survivors_and_plots_exist():
    vet = pd.read_csv(BASE / "data" / "zp_survivors_vetted.csv")
    assert len(vet) >= 12
    tier1 = {6319177312362752384, 5702846138134737152}
    sub = vet[vet["source_id"].isin(tier1)]
    assert len(sub) == 2
    assert (sub["p_unb_zp_def"] >= 0.80).all()
    assert (sub["prior_art_status"] == "UNREPORTED_CANDIDATE").all()
    assert (BASE / "plots" / "fig1_velocity_vs_radius.png").exists()
    assert (BASE / "plots" / "fig2_3d_backward_orbits.png").exists()
    assert (BASE / "REPORT.md").exists()


def test_rvs_epoch_consistency_gate_rejects_alias():
    # Rejects DR4 2004993542424302464-like combined-CCF alias
    assert is_rvs_epoch_artifact(420.31, -18.32, 360.1, 6) is True
    # Accepts DR4 5702846138134737152-like epoch-consistent RV
    assert is_rvs_epoch_artifact(16.51, 16.55, 19.8, 27) is False
    # Accepts DR4 6319177312362752384-like epoch-consistent RV
    assert is_rvs_epoch_artifact(137.25, 140.62, 24.3, 28) is False


def test_strict_artifact_filter_rejects_bad_rows():
    df = pd.DataFrame([
        {
            "phot_bp_mean_flux": 6000.0, "phot_rp_mean_flux": 7200.0, "phot_g_mean_flux": 10000.0,
            "bp_rp": 1.0, "phot_g_mean_mag": 14.0, "ruwe": 1.05, "ipd_frac_multi_peak": 0,
            "radial_velocity_error": 3.0, "rv_nb_transits": 20, "rv_expected_sig_to_noise": 12.0,
            "blended": 0, "unreliable_astrometry": False, "rv_assumed_sb2": False, "rv_renormalised_gof": 1.2,
        },
        {
            "phot_bp_mean_flux": 12000.0, "phot_rp_mean_flux": 12000.0, "phot_g_mean_flux": 10000.0,
            "bp_rp": 1.0, "phot_g_mean_mag": 14.0, "ruwe": 1.05, "ipd_frac_multi_peak": 0,
            "radial_velocity_error": 3.0, "rv_nb_transits": 20, "rv_expected_sig_to_noise": 12.0,
            "blended": 0, "unreliable_astrometry": False, "rv_assumed_sb2": False, "rv_renormalised_gof": 1.2,
        },
    ])
    out = apply_strict_artifact_filter(df)
    assert bool(out.iloc[0]["pass_strict_clean"]) is True
    assert bool(out.iloc[1]["pass_strict_clean"]) is False
