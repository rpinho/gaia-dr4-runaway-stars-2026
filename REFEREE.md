# Independent Blind Clean-Room Referee Report — Study (A) HVS-1 (`01_unbound_hvs_sweep`)

**VERDICT: ACCEPT_WITH_EDITS**

> **Summary of Verdict:** The full-sky Gaia DR4 sweep architecture, coordinate transformations (`0.0000 kpc` / `0.000 km/s` agreement with `astropy`), empirical parallax-bias sign (`plx - tentative_parallax_bias`), test suite (9/9 passing), and prior-art novelty checks are sound and reproducible. **However, `REPORT.md` cannot be released as written because one of the three headline Tier-1 candidates (`Gaia DR4 2004993542424302464`) is a confirmed RVS cross-correlation alias false positive (`rv_median_robust = -18.3 km/s`, `rv_mad = 360.1 km/s`, 18/33 deblended transits), and the other two Tier-1 candidates carry significant undisclosed astrometric flags (`14.5σ` DR3→DR4 proper-motion anomaly for `6319177312362752384`; `ipd_gof_harmonic_amplitude = 1.051` >99th percentile for `5702846138134737152`) and are bound in the Heavy Milky Way halo (`P_heavy = 0.474` and `0.315`).** Mandatory edits are listed in Section 5.

---

## 1. Pytest Suite Verification

Executed `pytest -v` in the repository root:

- **Result:** **9 passed in 1.09s** (`tests/test_coords.py`: 6/6 passed; `tests/test_pipeline.py`: 3/3 passed).
- **Local funnel count verification (`data/sweep_a_raw.csv`, `data/sweep_a_mc.csv`, `data/zp_survivors_vetted.csv`):**
  - Raw full-sky rows: `32,330` (matches `REPORT.md`).
  - MC pool (`v_gc >= 0.85 v_esc`): `25,471` (matches `REPORT.md`).
  - Raw `P(unbound) >= 0.80`: `7,534` (matches `REPORT.md`).
  - ZP-corrected `P(unbound) >= 0.80`: `12`; borderline `0.50 <= P_zp < 0.80`: `5`; total vetted: `17` (matches `REPORT.md`).
  - Median `tentative_parallax_bias` in MC pool: `-0.0591 mas` (matches `REPORT.md` `-0.059 mas`).

---

## 2. Independent Physics, Coordinate, and Parallax-Bias Verification

### 2.1 Empirical Sign Check of `tentative_parallax_bias`
Independently queried 1,000 Gaia DR4 AGNs (`gaiadr4.vari_agn` ⋈ `gaiadr4.gaia_source`, `15 <= G <= 19`) from live ESA Gaia TAP:
- Median raw `parallax`: `-0.0606 mas`
- Median `tentative_parallax_bias`: `-0.0587 mas`
- Median `parallax - tentative_parallax_bias`: **`-0.0054 mas`** (consistent with 0)
- Median `parallax + tentative_parallax_bias`: `-0.1167 mas` (wrong sign)

**Conclusion:** The sign convention `plx_corr = plx - tentative_parallax_bias` in `src/coords.py` and `src/analyze_sweep.py` is **empirically confirmed**.

### 2.2 Independent `astropy.coordinates.Galactocentric` & 10,000-Draw MC Check
Independently transformed all 4 candidates using `astropy.coordinates.Galactocentric(galcen_distance=8.122*kpc, z_sun=20.8*pc, galcen_v_sun=[11.1, 241.24, 7.25]*km/s)` and ran 10,000-draw full-covariance MC + 1,500-step DOP853 backward orbits:

| Source ID | `r_GC` (Astropy vs `coords.py`) | `v_GC,zp` (Astropy vs `coords.py`) | `v_esc(inf)` / `v_esc(200)` / `v_esc(hvy)` (km/s) | 10k MC `P_def` / `P_200` / `P_hvy` | `REPORT.md` `P_zp` (`P_200`) | Orbit Origin (`d_min_GC`, disk `R`, `t`) |
|---|---:|---:|---:|---:|---:|---|
| `6319177312362752384` | 5.692 vs 5.692 (`Δ=0.0000`) | 644.98 vs 644.98 (`Δ=0.000`) | 583.7 / 525.9 / 647.6 | 0.920 / 0.998 / **0.474** | 0.918 (0.996*) | `d_GC=5.63`, `R=12.15`, `t=-19.12 Myr` |
| `5702846138134737152` | 12.365 vs 12.365 (`Δ=0.0000`) | 558.49 vs 558.49 (`Δ=0.000`) | 518.1 / 451.9 / 583.4 | 0.818 / 0.997 / **0.315** | 0.814 (0.985*) | `d_GC=12.37`, `R=13.58`, `t=-3.13 Myr` |
| `2004993542424302464` | 8.933 vs 8.933 (`Δ=0.0000`) | 659.02 vs 659.02 (`Δ=0.000`) | 550.1 / 488.3 / 614.7 | 1.000 / 1.000 / 0.999 | 1.000 (1.000) | `d_GC=8.34`, `R=8.49`, `t=-2.54 Myr` (**invalid RV**) |
| `6036514244636913408` | 2.970 vs 2.970 (`Δ=0.0000`) | 638.56 vs 638.56 (`Δ=0.000`) | 630.1 / 576.9 / 691.8 | 0.552 / 0.893 / **0.205** | 0.547 (—) | `d_GC=1.34`, `R=2.80`, `t=-4.00 Myr` |

*\*Minor table typo in `REPORT.md`: `zp_survivors_vetted.csv` has `p_unb_zp_200 = 0.9955` for `5702846138134737152` (reported as `0.985`) and `0.997` for `6319177312362752384` (reported as `0.996`).*

---

## 3. Live ESA Gaia DR4 / DR3 Forensic Re-Verification

All 4 candidates were independently re-queried against live ESA TAP tables: `gaiadr4.gaia_source`, `gaiadr4.all_source_rvs`, `gaiadr4.ap_xp`, `gaiadr4.ap_rvs`, `gaiadr3.gaia_source`, `gaiadr4.nss_{two_body_orbit,acceleration_astro,multiplicity,resolved_pair,non_linear_spectro}`, `gaiadr4.rvs_two_body_orbit`, `gaiadr4.vari_classifier_result`, `gaiadr4.vari_eclipsing_binary`, plus 10" neighbor cone searches in `gaiadr4.gaia_source`.

| Parameter | `6319177312362752384` (T1 #1) | `5702846138134737152` (T1 #2) | `2004993542424302464` (T1 #3) | `6036514244636913408` (T2 GC) | Match `REPORT.md`? |
|---|---:|---:|---:|---:|---|
| `G` (mag) | 13.894 | 13.984 | 14.260 | 14.044 | Yes |
| `plx` ± `err` (mas) | 0.2007 ± 0.0147 | 0.0874 ± 0.0140 | 0.3580 ± 0.0127 | 0.0783 ± 0.0130 | Yes |
| `tentative_parallax_bias` (mas) | -0.0602 | -0.0657 | -0.0613 | -0.0595 | Yes |
| `d_zp` / `distance_gspphot` (kpc) | 3.833 / 4.197 | 6.531 / 6.819 | 2.385 / 2.421 | 7.260 / 7.595 | Yes |
| `pmra`, `pmdec` (DR4, mas/yr) | -34.896, -33.059 | +17.289, -3.526 | -0.921, -2.652 | -19.453, -9.802 | Yes |
| `pmra`, `pmdec` (DR3, mas/yr) | -34.674, -33.358 | +17.314, -3.529 | -0.721, -2.555 | -19.512, -9.870 | **Undisclosed anomaly!** |
| **DR3→DR4 Δpm significance** | **9.6σ (RA), 14.5σ (Dec)** | **1.1σ (RA), 0.15σ (Dec)** | **10.7σ (RA), 5.4σ (Dec)** | **2.4σ (RA), 4.2σ (Dec)** | **Missing from REPORT** |
| **DR3→DR4 Δplx** | **-0.086 mas (3.2σ)** | -0.046 mas (0.1σ post-ZP) | -0.018 mas | -0.049 mas (0.3σ post-ZP) | **Missing from REPORT** |
| `RV_DR4` / `RV_DR3` (km/s) | +137.25 ± 2.56 / +136.62 | +16.51 ± 1.81 / +14.46 | +420.31 ± 14.23 / None | -289.98 ± 2.23 / -288.35 | Yes |
| **`all_source_rvs` `rv_median_robust`** | **+140.62 km/s (28/32)** | **+16.55 km/s (27/35)** | **-18.32 km/s (6/33!)** | **-288.59 km/s (27/31)** | **FATAL for T1 #3** |
| **`all_source_rvs` `rv_mad` / `rv_std_dev`** | 24.3 / 150.4 km/s | 19.8 / 230.2 km/s | **360.1 / 465.9 km/s** | 22.4 / 248.9 km/s | **FATAL for T1 #3** |
| **`rv_nb_deblended_transits` / `rv_nb_transits`** | 4 / 32 (12.5%) | 8 / 35 (22.9%) | **18 / 33 (54.5%)** | 4 / 31 (12.9%) | **FATAL for T1 #3** |
| `ruwe` / `astrometric_excess_noise` (mas) | 1.166 / 0.078 | 1.261 / 0.114 | 1.218 / 0.113 | 0.997 / 0.000 | Undisclosed excess noise |
| **`ipd_gof_harmonic_amplitude`** (DR4 / DR3) | **0.188** / 0.047 | **1.051** / 0.007 | 0.096 / 0.022 | 0.124 / 0.032 | **Undisclosed (>99%ile for T1 #2)** |
| `Teff_gspphot` / `logg_gspphot` (`ap_xp`) | 5290 K / 2.45 | 4881 K / 2.07 | 8409 K / 4.03 | 5340 K / 2.30 | Yes |
| **`ap_rvs` `[M/H]` / `[α/Fe]`** | **-1.84 / +0.65** | **-1.68 / +0.43** | **NaN / NaN (`999999390000`)** | **-1.41 / +0.56** | **Undisclosed halo chemistry** |
| `nss_*` / `vari_classifier` / `vari_eb` hits | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | Yes (clean) |
| Neighbors within 10" (`gaiadr4`) | 0 | 2 (`G=17.0` at 3.71") | 6 (`G=18.7–20.5` at 5.6–9.6") | 4 (`G=16.6` at 5.23") | Clean (no <3" blends) |

---

## 4. Independent Prior-Art Audit

- **CDS SIMBAD TAP (`simbad.cds.unistra.fr`) & CDS VizieR (`vizier.cds.unistra.fr`):** Returned HTTP `404 Page unavailable — CDS` (Strasbourg CDS service was down during this audit).
- **Harvard SIMBAD TAP (`simbad.harvard.edu`, UP, HTTP 200):** 10" cone search returned **0 hits** for all 4 candidates.
- **Harvard VizieR (`vizier.cfa.harvard.edu`, UP, HTTP 200):**
  - 10" cone search across 14 published HVS/runaway catalogs (`J/MNRAS/490/157`, `503/1374`, `515/767`, `J/ApJS/252/3`, `J/AJ/166/12`, `J/MNRAS/491/2465`, `J/ApJ/787/89`, `866/39`, `866/121`, `868/25`, `J/MNRAS/479/2789`, `J/ApJS/244/4`, `J/MNRAS/517/3888`, `527/2893`) returned **0 hits** for all 4 candidates.
  - Broad 2" cone search across all VizieR `J/*` and spectroscopic survey catalogs returned **0 hits** for all 4 candidates.
- **arXiv API (`export.arxiv.org`):** Exact 19-digit `source_id` search returned **0 hits** for all 4 candidates.
- **`macrogrants/skydex` (`gh api search/code`):** **0 hits** for all 4 source IDs.
- **Web search:** **0 hits** for all 4 source IDs.

**Conclusion:** Prior-art novelty is confirmed for all 4 candidates.

---

## 5. Required Edits (Fatal, Major, Minor)

### FATAL (Must Fix Before Release)
1. **DROP `Gaia DR4 2004993542424302464` from Tier-1:**
   - Its `radial_velocity = +420.3 ± 14.2 km/s` (`rv_single_method_used = 2`, combined-CCF) is a catastrophic Paschen-line / noise alias in a crowded A-star (`Teff = 8409 K`, `rv_nb_deblended_transits = 18/33`, `rv_mean_ccf_max = 0.067`, `ap_rvs` completely unmeasurable with `flags_gspspec_ann = 999999390000`).
   - Its 33 epoch RVs scatter across `[-942, +943] km/s` (`rv_std_dev = 465.9 km/s`, `rv_mad = 360.1 km/s`), 27/33 transits are rejected as outliers, and the robust epoch median is **`rv_median_robust = -18.3 km/s`** (`rv_mean_robust = -31.0 km/s`) — an ordinary bound disk star.
   - Move `2004993542424302464` into the rejected RVS-alias artifacts list (10 of 12 ZP survivors rejected, leaving **2** Tier-1 candidates), and add an automated `all_source_rvs` epoch-consistency gate (`|radial_velocity - rv_median_robust| < 50 km/s`, `rv_mad < 100 km/s`, `rv_nb_stat_transits_robust >= 5`) to `src/vet_survivors.py`.

### MAJOR (Must Disclose / Revise Before Release)
2. **Disclose the `14.5σ` DR3→DR4 proper-motion anomaly on `6319177312362752384`:**
   - Remove the "zero red flags" claim. Between DR3 and DR4, `pmra` shifted by `-0.223 mas/yr` (`9.6σ`), `pmdec` shifted by `+0.299 mas/yr` (`14.5σ`), `parallax` dropped from `0.286` to `0.201 mas` (`3.2σ`), and `astrometric_excess_noise` rose from `0.017` to `0.078 mas`.
   - Because `6319177312362752384` is tangential-velocity-dominated, bound in DR3 (`v_gc = 525 km/s`), and bound in the Heavy MW halo (`P_heavy = 0.474`), an unmodelled astrometric binary could bias the DR4 parallax downward. Caveat it explicitly as an astrometric-binary-suspect candidate requiring ground-based spectroscopic distance/RV monitoring.
3. **Disclose `ipd_gof_harmonic_amplitude = 1.051` and `P_heavy = 0.315` on `5702846138134737152`:**
   - `5702846138134737152` is the **strongest surviving candidate** (DR3/DR4 proper motions, ZP-corrected parallaxes, `distance_gspphot`, and RVs all agree within `<1.1σ`).
   - However, remove the "zero red flags" claim and disclose `ipd_gof_harmonic_amplitude = 1.051` (>99th percentile of the clean DR4 sweep, up from `0.007` in DR3), `ruwe = 1.26`, `astrometric_excess_noise = 0.114 mas`, and `P_heavy = 0.315`.
4. **Revise Galactic-disk origin claims using `gaiadr4.ap_rvs` halo chemistry:**
   - All three surviving giants (`6319177312362752384`, `5702846138134737152`, `6036514244636913408`) are **metal-poor, alpha-enhanced halo giants** (`[M/H] = -1.84, -1.68, -1.41`; `[α/Fe] = +0.65, +0.43, +0.56`). Note that their chemistry points to an old halo / accreted-stream (or globular-cluster / Galactic-Center) population rather than a young Galactic disk ejection, even where backward orbits cross `z = 0`.

### MINOR
5. Fix Table 4.1 `P_200` typos (`5702846138134737152`: `0.985` → `0.996`; `6319177312362752384`: `0.996` → `0.997`), update `plots/fig1_velocity_vs_radius.png` and `plots/fig2_3d_backward_orbits.png` after dropping `2004993542424302464`, and note in Section 6 that SIMBAD/VizieR queries used the Harvard mirrors because CDS Strasbourg was unavailable.
