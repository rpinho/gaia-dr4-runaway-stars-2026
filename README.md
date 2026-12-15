# Gaia DR4 Full-Sky Unbound Runaway Star Sweep (`gaiadr4.gaia_source`)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25243620.svg)](https://doi.org/10.5281/zenodo.25243620)

> **Status:** Independently checked (`CLEAN_ROOM` blind referee audit in [REFEREE.md](REFEREE.md); all referee edits applied). Unreported runaway/hypervelocity star **candidates** pending ground-based spectroscopic confirmation.
> **Zenodo Archive:** Version DOI [`10.5281/zenodo.25243620`](https://doi.org/10.5281/zenodo.25243620) · Concept DOI [`10.5281/zenodo.25243619`](https://doi.org/10.5281/zenodo.25243619)

## Overview

Full-sky 6D kinematic sweep of the ESA Gaia DR4 archive (`gaiadr4.gaia_source`, released 2026-12-02) for unreported unbound runaway and hypervelocity stars (`v_gc > 500 km/s`):

- **13/13 positive controls recovered** (12/12 unbound HVS recall including `S5-HVS1` traced to `0.06 kpc` of Sgr A* and `HVS3` traced to the LMC; `PG 1610+062` correctly recovered as a bound Galactic-disk ejection).
- **99.84% Gaia DR4 parallax-bias collapse:** Out of `32,330` full-sky TAP pre-selected stars (`26,706` passing strict DR4 photometric/astrometric/RVS cuts), `7,534` appear unbound (`P >= 0.80`) under raw DR4 parallaxes, but applying Gaia DR4's per-source `tentative_parallax_bias` (median `-0.059 mas`, sign empirically verified on 1,000 Gaia DR4 AGNs) collapses 99.84% to bound orbits, leaving **12** ZP-corrected survivors (`P_zp >= 0.80`) and **5** borderline stars (`0.50 <= P_zp < 0.80`).
- **Forensic rejection of 10/12 ZP survivors:** Cross-checking `gaiadr3.gaia_source`, `gaiadr4.all_source_rvs`, `gaiadr4.ap_xp`, `gaiadr4.ap_rvs`, `gaiadr4.nss_*`, and SIMBAD rejected 10 of the 12 ZP survivors (including combined-CCF RVS alias `2004993542424302464`, caught by the blind referee audit and now automatically rejected by `is_rvs_epoch_artifact`).
- **Surviving Unreported Candidates (0 hits in SIMBAD, VizieR HVS catalogs, arXiv, and Skydex as of 2026-12-15):**
  1. **`Gaia DR4 5702846138134737152`** *(Tier-1, strongest)* — Metal-poor, alpha-enhanced halo giant (`[M/H] = -1.68`, `[alpha/Fe] = +0.43`), `v_gc = 556.4 ± 45.4 km/s`, `P_zp = 0.814` (`P_200kpc = 0.996`, `P_heavy = 0.315`), DR3/DR4 astrometry and RV (`+16.5 km/s`) agree `<1.1 sigma`, unbound across all 4 distance estimators. *Caveats:* `ipd_gof_harmonic_amplitude = 1.051`, `ruwe = 1.26`, `astrometric_excess_noise = 0.114 mas`, bound in Heavy halo.
  2. **`Gaia DR4 6319177312362752384`** *(Tier-1, binary-suspect)* — Metal-poor halo giant (`[M/H] = -1.84`, `[alpha/Fe] = +0.65`), `v_gc = 645.4 ± 48.7 km/s`, `P_zp = 0.918` (`P_200kpc = 0.997`, `P_heavy = 0.474`). *Caveats:* `14.5 sigma` DR3-to-DR4 proper-motion shift and `3.2 sigma` parallax drop (bound in DR3); requires RV/spectroscopic follow-up to rule out an unmodelled astrometric binary.
  3. **`Gaia DR4 6036514244636913408`** *(Tier-2, GC-passing)* — Metal-poor halo giant (`[M/H] = -1.41`, `[alpha/Fe] = +0.56`), `v_gc = 636.6 ± 56.8 km/s`, `P_zp = 0.547` (`P_200kpc = 0.893`, `P_heavy = 0.205`), clean astrometry (`ruwe = 0.997`, `excess_noise = 0`), backward 3D orbit passes within **`1.33 kpc` of Sgr A\*** at `t = -4.0 Myr`.

## Diagnostic Figures

![Galactocentric Speed vs Radius](plots/fig1_velocity_vs_radius.png)

![3D Backward Orbits](plots/fig2_3d_backward_orbits.png)

## Reproduction

```bash
pip install -r requirements.txt
pytest -v
python src/make_plots.py
```

Full methodology, tables, and caveats are in [REPORT.md](REPORT.md) and the independent blind referee audit is in [REFEREE.md](REFEREE.md).

## Author & AI-Assistance Disclosure

- **Author:** Ricardo Pinho (ORCID: [0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599))
- **Disclosure:** Ricardo Pinho directed the research design, target selection, and release gates. AI agents (Antigravity / Gemini) assisted with TAP query scripting, kinematic pipeline implementation, blind clean-room refereeing, and documentation. All numbers and diagnostic figures are deterministically reproduced by the bundled code and verified by `pytest` and independent live ESA Gaia DR4 TAP re-queries.

## License

Licensed under [CC-BY-4.0](LICENSE).
