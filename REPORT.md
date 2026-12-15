# Gaia DR4 Full-Sky Unbound Runaway Star Sweep (`gaiadr4.gaia_source`)

> **Status:** Independently checked (`CLEAN_ROOM` blind referee audit in [REFEREE.md](REFEREE.md); all referee edits applied). Unreported runaway/HVS **candidates** pending ground-based spectroscopic confirmation.

## 1. Executive Summary

We executed a full-sky 6D kinematic sweep of the live ESA Gaia DR4 archive (`https://gea.esac.esa.int/tap-server/tap`, table `gaiadr4.gaia_source`, released 2026-12-02) for unreported hypervelocity and unbound runaway stars (`v_gc > 500 km/s`).

Key findings:
- **Positive Controls (13/13 recovered in Gaia DR4; 12/12 unbound HVS recall):** All 13 benchmark hypervelocity and runaway stars (`S5-HVS1`, `HVS1`, `HVS4`, `HVS5`, `HVS7`, `HVS8`, `HVS9`, `HVS10`, `HVS17`, `PG 1610+062`, `HE 0437-5439 / HVS3`, `HD 271791`, `LP 40-365`) were recovered in `gaiadr4.gaia_source`. Backward 3D orbit integration traces `S5-HVS1` to within `0.06 kpc` of Sgr A*, `HVS3` to the LMC, and `PG 1610+062` to a bound Galactic disk ejection (`R = 5.8 kpc`, `v_gc = 312.5 km/s < v_esc = 511.7 km/s`), matching Irrgang et al. (2019).
- **Critical Gaia DR4 Systematic (Parallax Bias Collapse):** Across all 12 HEALPix base shards (`source_id` covering 100% of the sky), 32,330 sources satisfied initial quality and `v_gc_approx > 500 km/s` cuts, of which 26,706 survived strict photometric (`|C*_DR4| < 5 sigma`), astrometric (`ruwe < 1.4`, `ipd_frac_multi_peak <= 2`, `blended = 0`, `unreliable_astrometry = False`), and RVS (`rv_nb_transits >= 5`, `rv_expected_sig_to_noise >= 5`, `radial_velocity_error < 15 km/s`, `rv_renormalised_gof < 5`, `rv_assumed_sb2 = False`) filters. Using raw Gaia DR4 parallaxes, 7,534 stars yielded `P(v_gc > v_esc) >= 0.80`. Applying Gaia DR4's per-source `tentative_parallax_bias` (median `-0.059 mas`, sign empirically verified on 1,000 Gaia DR4 AGNs) collapsed **99.84%** of those apparent HVSs to bound orbits, leaving **12** ZP-corrected survivors with `P(unbound) >= 0.80` (and 5 borderline stars with `0.50 <= P(unbound) < 0.80`).
- **Forensic Artifact Rejection of 10/12 ZP Survivors (including RVS epoch-consistency gate):** Cross-checking `gaiadr3.gaia_source`, `gaiadr4.all_source_rvs`, `gaiadr4.ap_xp`, `gaiadr4.ap_rvs`, `gaiadr4.nss_*`, and SIMBAD rejected **10 of the 12** ZP-corrected survivors:
  - 3 nearby faint M-dwarfs/YSOs with low-SNR RVS template aliases (`2263817205195935232`, `2548729976809866368`, `1632499687479090944`),
  - **1 A-type combined-CCF RVS alias (`2004993542424302464`)** caught by the blind referee audit (`gaiadr4.all_source_rvs`: `rv_std_dev = 465.9 km/s`, `rv_mad = 360.1 km/s`, 27/33 transits rejected, robust epoch median `rv_median_robust = -18.3 km/s` = completely bound; now automatically rejected by `is_rvs_epoch_artifact` in `src/vet_survivors.py`),
  - 1 eclipsing binary (`3045253313201944832` / `ATO J109.1413-11.7654`),
  - 1 emission-line star (`5565247411879487104` / `WRAY 15-11`),
  - 1 `nss_multiplicity` pair with RVS template mismatch (`5254506424972210560`), and
  - 3 heavily reddened (`A_G > 4.1 mag`) stars with severe `Teff_gspphot` vs `rv_template_teff` mismatches and no DR3 RV (`5863010278987618944`, `4155985835127349760`, `5966343309464724224`).
- **Two Unreported Tier-1 Unbound Halo-Giant Candidates (`P_zp >= 0.81`, zero prior art, explicit astrometric & halo-mass caveats):**
  1. **`Gaia DR4 5702846138134737152`** *(strongest surviving candidate)* — Metal-poor, alpha-enhanced halo giant (`[M/H] = -1.68`, `[alpha/Fe] = +0.43`, `Teff = 4,881 K`, `logg = 2.07`), tangential-velocity-dominated (`pm = 17.65 mas/yr`, `v_tan = 546 km/s`), DR3/DR4 proper motions, ZP-corrected parallaxes, `distance_gspphot`, and RVs (`+16.5 ± 1.8 km/s`, `rv_median_robust = +16.6 km/s`) all agree within `<1.1 sigma`. `v_gc = 556.4 ± 45.4 km/s`, `P(unbound, ZP-corr) = 0.814` (`P_200kpc = 0.996`, `P_heavy = 0.315`), unbound across all four independent distance estimators (`d_raw`, `d_zp`, `d_gspphot`, `d_DR3`). **Caveats:** carries elevated `ipd_gof_harmonic_amplitude = 1.051` (>99th percentile of the clean DR4 sweep, up from `0.007` in DR3), `ruwe = 1.26`, `astrometric_excess_noise = 0.114 mas`, and is bound in the Heavy Milky Way halo (`P_heavy = 0.315`).
  2. **`Gaia DR4 6319177312362752384`** *(astrometric-binary-suspect candidate)* — Metal-poor, alpha-enhanced halo giant (`[M/H] = -1.84`, `[alpha/Fe] = +0.65`, `Teff = 5,290 K`, `logg = 2.45`), tangential-velocity-dominated (`pm = 48.07 mas/yr`, `v_tan = 873 km/s`, DR3-confirmed `RV = +137.2 ± 2.6 km/s`, `rv_median_robust = +140.6 km/s`), `v_gc = 645.4 ± 48.7 km/s`, `P(unbound, ZP-corr) = 0.918` (`P_200kpc = 0.997`, `P_heavy = 0.474`). **Caveats:** exhibits an undisclosed DR3-to-DR4 proper-motion shift (`Delta_pmra = -0.223 mas/yr` [9.6 sigma], `Delta_pmdec = +0.299 mas/yr` [14.5 sigma]), a `3.2 sigma` parallax drop (`0.286 -> 0.201 mas`, bound in DR3 at `525 km/s`), `astrometric_excess_noise = 0.078 mas`, and `P_heavy = 0.474`; requires spectroscopic distance and RV monitoring to rule out an unmodelled astrometric binary biasing the DR4 parallax downward.
- **One Unreported Tier-2 Borderline Galactic-Center Halo-Giant Candidate:** **`Gaia DR4 6036514244636913408`** (`[M/H] = -1.41`, `[alpha/Fe] = +0.56`, `v_gc = 636.6 ± 56.8 km/s`, `P_zp = 0.547`, `P_200kpc = 0.893`, `P_heavy = 0.205`, DR3-confirmed `RV = -290.0 ± 2.2 km/s`, `rv_median_robust = -288.6 km/s`, `ruwe = 0.997`, `astrometric_excess_noise = 0.000 mas`), whose backward 3D orbit passes within **`d_min_GC = 1.33 kpc`** of Sgr A* at `t = -4.0 Myr`.

---

## 2. Coordinate Frame, Milky Way Potential, and Positive Controls

We transform Gaia DR4 ICRS astrometry and radial velocities to right-handed Galactocentric Cartesian coordinates (`+X` from Sun toward Galactic Center, `+Y` along Galactic rotation, `+Z` toward North Galactic Pole) using the ESA Hipparcos/Gaia rotation matrix `A_G`, `R_sun = 8.122 kpc`, `z_sun = 0.0208 kpc`, `v_circ = 229.0 km/s`, and solar peculiar velocity `(U, V, W)_sun = (11.1, 12.24, 7.25) km/s`. Independent verification with `astropy.coordinates.Galactocentric` agrees to `0.0000 kpc` and `0.000 km/s`.

Escape velocities and 3D backward orbits (DOP853 integrator, `rtol = 1e-9`) are computed in a 4-component axisymmetric Milky Way potential (Hernquist nucleus + Hernquist bulge + Miyamoto-Nagai disk + NFW halo) with `v_circ(R_sun) = 231.5 km/s`, `v_esc(R_sun, inf) = 559.2 km/s`, and `v_esc(R_sun, 200 kpc) = 498.6 km/s`. A heavier halo (`v_esc(R_sun, inf) = 623.6 km/s`) is evaluated as a sensitivity check.

| Control Star | Gaia DR4 `source_id` | `G` (mag) | `r_GC` (kpc) | `v_GC` (km/s) | `v_esc` (km/s) | Unbound? | `d_min,GC` (kpc) | Inferred Origin | Literature Origin |
|---|---|---:|---:|---:|---:|---|---:|---|---|
| S5-HVS1 | `6513109241989477504` | 16.02 | 8.58 | 1722.4 | 543.4 | Yes | 0.06 | Galactic Center (Sgr A*) | Galactic Center |
| HVS1 | `577294697514301440` | 19.94 | 106.84 | 687.3 | 308.9 | Yes | 28.23 | Halo / unclear | Galactic Center |
| HVS4 | `699811079173836928` | 18.60 | 70.11 | 561.3 | 349.0 | Yes | 11.07 | Galactic disk (R=14.0 kpc) | Galactic Center |
| HVS5 | `1069326945513133952` | 18.06 | 50.61 | 647.8 | 380.6 | Yes | 5.95 | Galactic disk (R=8.9 kpc) | Galactic Center |
| HVS7 | `3799146650623432704` | 17.95 | 53.03 | 457.8 | 375.8 | Yes | 18.91 | Galactic disk (R=19.7 kpc) | Galactic Center |
| HVS8 | `633599760258827776` | 18.21 | 58.13 | 454.8 | 367.0 | Yes | 15.40 | Halo / unclear | Galactic Center |
| HVS9 | `3830584196322129920` | 18.96 | 76.78 | 487.9 | 340.0 | Yes | 26.93 | Halo / unclear | Galactic Center |
| HVS10 | `3926757653770374272` | 19.47 | 53.30 | 523.0 | 375.3 | Yes | 26.17 | Halo / unclear | Galactic Center |
| HVS17 | `1407293627068696192` | 17.67 | 47.90 | 475.0 | 385.9 | Yes | 22.41 | Halo / unclear | Galactic Center |
| PG 1610+062 | `4450123955938796160` | 15.51 | 12.46 | 312.5 | 511.7 | No (Bound) | 5.15 | Galactic disk (R=5.8 kpc) | Galactic Disk (bound) |
| HE 0437-5439 (HVS3) | `4777328613382967040` | 16.37 | 62.13 | 769.3 | 360.4 | Yes | 37.49 | LMC candidate | LMC |
| HD 271791 | `5284151216932205312` | 12.24 | 21.84 | 519.4 | 462.6 | Yes | 13.85 | Galactic disk (R=14.1 kpc) | Outer Disk |
| LP 40-365 | `1701037534341004288` | 17.43 | 8.21 | 699.7 | 546.1 | Yes | 8.47 | Galactic disk (R=8.5 kpc) | Type Iax SN / Disk |

---

## 3. Gaia DR4 Sweep Architecture and Artifact Rejection

To scan 100% of `gaiadr4.gaia_source` without hitting ESA TAP's ~60 s per-query timeout, Sweep A sharded the sky across all 12 base HEALPix `source_id` ranges (`k * 2^59` to `(k+1) * 2^59`), recursively subdividing dense Galactic-plane tiles (`03`, `07`, `09`, `10`, `11`).

Selection funnel:
1. **TAP Pre-selection (`parallax_over_error >= 5`, `ruwe < 1.4`, `rv_nb_transits >= 5`, `rv_expected_sig_to_noise >= 5`, `radial_velocity_error < 15 km/s`, `ipd_frac_multi_peak <= 2`, `v_gc_approx > 500 km/s`):** 32,330 sources.
2. **Gaia DR4 Strict Artifact Rejection:** Empirical Gaia DR4 BP/RP excess-factor locus (`|C*_DR4| < 5 sigma`, rejecting 272 sources; note that DR4 `C` is shifted ~+0.12 above the DR3 Riello et al. 2021 polynomial), `rv_renormalised_gof < 5` (rejecting 1,167 sources), `fraction_double_lined < 0.2`, `rv_single_outlier_probability < 0.2`, `blended = 0`, `unreliable_astrometry = False`, `unreliable_g_photometry = False`, `rv_assumed_sb2 = False` -> **26,706 clean sources** (25,471 with `v_gc >= 0.85 * v_esc`).
3. **2,000-Draw Full-Covariance Monte Carlo:** Sampled full 6D `(ra, dec, parallax, pmra, pmdec, radial_velocity)` covariance matrices including all 10 Gaia astrometric correlation coefficients, both with raw parallax and with Gaia DR4's `tentative_parallax_bias` subtracted (`plx_corr = plx - tentative_parallax_bias`).
   - Raw parallax `P(unbound) >= 0.80`: **7,534** sources.
   - ZP-corrected `P(unbound) >= 0.80`: **12** sources (5 additional borderline sources with `0.50 <= P_zp < 0.80`).
4. **Forensic Spectroscopic, Epoch-RV & Multiplicity Vetting (`gaiadr3.gaia_source`, `gaiadr4.all_source_rvs`, `gaiadr4.ap_xp`, `gaiadr4.ap_rvs`, `gaiadr4.nss_*`, SIMBAD):** Eliminated **10 of the 12** `P_zp >= 0.80` sources as faint M-dwarf/YSO RVS template aliases, the combined-CCF A-star RVS alias `2004993542424302464` (`rv_median_robust = -18.3 km/s`), eclipsing/emission-line stars, an `nss_multiplicity` pair, or heavily reddened (`A_G > 4.1 mag`) RVS template mismatches.

---

## 4. Surviving Unreported Unbound Halo-Giant Candidates

### 4.1 Tier-1 & Tier-2 Unreported Survivors (`P_zp >= 0.55`, Zero Prior Art)

| Gaia DR4 `source_id` | `G` | `Teff` / `logg` | `[M/H]` / `[a/Fe]` (`ap_rvs`) | `plx` / `plx/e` | `d_zp` / `d_gsp` (kpc) | `pm` (mas/yr) | `RV_DR4` / `RV_rob` (km/s) | `v_gc,zp` (km/s) | `P_zp` (`P_200` / `P_hvy`) | Key Caveats & Orbit |
|---|---:|---|---|---:|---:|---:|---:|---:|---:|---|
| **`5702846138134737152`** *(Tier-1, strongest)* | 13.98 | 4881 K / 2.07 | **-1.68 / +0.43** | 0.087 / 6.3 | 6.53 / 6.82 | 17.65 | +16.5 ± 1.8 / +16.6 | **556.4 ± 45.4** | **0.814** (0.996 / 0.315) | DR3/DR4 agree `<1.1 sigma`; `ipd_gof_harm_amp=1.051`, `ruwe=1.26`; crosses `z=0` at `R=13.6 kpc` (`-3.1 Myr`) |
| **`6319177312362752384`** *(Tier-1, binary-suspect)* | 13.89 | 5290 K / 2.45 | **-1.84 / +0.65** | 0.201 / 13.7 | 3.83 / 4.20 | 48.07 | +137.2 ± 2.6 / +140.6 | **645.4 ± 48.7** | **0.918** (0.997 / 0.474) | `14.5 sigma` DR3->DR4 pm shift, `3.2 sigma` plx drop (bound in DR3); crosses `z=0` at `R=12.2 kpc` (`-19.1 Myr`) |
| **`6036514244636913408`** *(Tier-2, GC-passing)* | 14.04 | 5340 K / 2.30 | **-1.41 / +0.56** | 0.078 / 6.0 | 7.26 / 7.60 | 21.78 | -290.0 ± 2.2 / -288.6 | **636.6 ± 56.8** | **0.547** (0.893 / 0.205) | Clean astrometry (`ruwe=0.997`, `excess_noise=0`); passes within **`1.33 kpc` of Sgr A\*** at `-4.0 Myr` |

*Chemodynamical note:* `gaiadr4.ap_rvs` shows that all three surviving giants are **metal-poor, alpha-enhanced halo giants** (`[M/H] = -1.84` to `-1.41`, `[alpha/Fe] = +0.43` to `+0.65`), pointing to an old Galactic halo, accreted-stream, or globular-cluster / Galactic-Center population rather than young Galactic-disk ejections, even where backward trajectories intersect the `z = 0` plane.

### 4.2 Distance-Estimator Sensitivity Check

| Gaia DR4 `source_id` | `d_raw` / `v_gc` | `d_zp` / `v_gc` | `d_gspphot` / `v_gc` | `d_DR3(+0.017)` / `v_gc` | `v_esc(r)` | Notes |
|---|---|---|---|---|---:|---|
| `5702846138134737152` | 11.44 / 948.7 | **6.53 / 558.5** | **6.82 / 580.6** | **6.63 / 566.2** | 518.1 | Unbound across all 4 independent distance estimators |
| `6319177312362752384` | 4.98 / 903.4 | **3.83 / 645.0** | **4.20 / 726.7** | 3.30 / 525.3 | 583.7 | Unbound in DR4 ZP & XP; bound in DR3 (`14.5 sigma` DR3->DR4 pm shift) |
| `6036514244636913408` | 12.78 / 1156.6 | **7.26 / 638.6** | **7.60 / 667.7** | 6.95 / 612.4 | 630.1 | Tier-2 (`P_zp = 0.547`), passes within **1.33 kpc of Sgr A\*** at `t = -4.0 Myr` |

---

## 5. Diagnostic Figures

- **[plots/fig1_velocity_vs_radius.png](plots/fig1_velocity_vs_radius.png):** Galactocentric speed vs. Galactocentric radius comparing the Milky Way escape velocity curves (`r_trunc = 200 kpc`, Default `inf`, Heavy Halo `inf`), all 13 positive controls, the clean ZP-corrected Gaia DR4 background (`N = 25,471`), and the surviving Tier-1/Tier-2 unreported halo-giant candidates.
- **[plots/fig2_3d_backward_orbits.png](plots/fig2_3d_backward_orbits.png):** Face-on `(X, Y)` and edge-on `(X, Z)` 3D backward orbits (`0` to `-35 Myr`) for `S5-HVS1` (control tracing to Sgr A*) and the surviving Tier-1/Tier-2 unreported Gaia DR4 candidates.

---

## 6. Prior-Art Cross-Match Methodology

All 17 ZP-corrected candidates (`P_zp >= 0.50`) were cross-matched via live queries (re-verified on 2026-12-15 via Harvard SIMBAD/VizieR mirrors while CDS Strasbourg returned HTTP 404):
1. **Harvard SIMBAD TAP (`simbad.harvard.edu`):** 10 arcsec cone search for identifiers, object types, radial velocities, and reference counts.
2. **Harvard VizieR (`vizier.cfa.harvard.edu`):** 10 arcsec cone search across 14 published HVS and runaway catalogs (Marchetti+ 2019/2021/2022, Li+ 2021/2023, Koposov+ 2020, Brown+ 2014/2018, Hattori+ 2018, Bromley+ 2018, Boubert+ 2018, Du+ 2019, Quispe-Huaynasi+ 2022) plus a broad 2 arcsec cone search across all `J/*` and spectroscopic survey catalogs.
3. **arXiv API, `macrogrants/skydex`, & Web Search:** Exact 19-digit Gaia `source_id` queries.

None of the surviving Tier-1 halo giants (`5702846138134737152`, `6319177312362752384`) or the Tier-2 Galactic-Center candidate (`6036514244636913408`) appear in SIMBAD, VizieR HVS catalogs, arXiv, or Skydex.

---

## 7. Reproducibility & Verification

- Independent Blind Referee Report: [REFEREE.md](REFEREE.md)
- Core physics & orbit code: [src/coords.py](src/coords.py)
- TAP & catalog clients: [src/tap_client.py](src/tap_client.py)
- Positive controls: [src/positive_controls.py](src/positive_controls.py) -> `data/positive_controls.csv`
- Full-sky Gaia DR4 sweep: [src/sweep_dr4.py](src/sweep_dr4.py) -> `data/sweep_a_raw.csv`
- Artifact filtering, MC, and orbits: [src/analyze_sweep.py](src/analyze_sweep.py) -> `data/sweep_a_mc.csv`, `data/sweep_a_survivors.csv`
- Forensic vetting & prior art: [src/vet_survivors.py](src/vet_survivors.py), [src/prior_art.py](src/prior_art.py) -> `data/zp_survivors_vetted.csv`
- Diagnostic figures: [src/make_plots.py](src/make_plots.py)
- Test suite: [tests/test_coords.py](tests/test_coords.py), [tests/test_pipeline.py](tests/test_pipeline.py)
