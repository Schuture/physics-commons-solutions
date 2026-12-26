# PC-006489: Effect of Residual Stellar and Non-Quasar Contaminants on the CatWISE2020 Dipole Amplitude and Significance

**Status / Verdict recommendation:** `partial` (rigorous, uncensored Gaia DR3 + SDSS DR16 Stripe 82 + NED/2MRS + Planck dust contaminant decomposition, dipole refits, convergence checks, finite importance-sampled Bashir et al. S0–S5 significances, and quantitative `f_req` stress-test bounds; optically invisible brown dwarfs/obscured Galactic sources and the anti-center `W1-W2 > 1.1` excess remain bounded rather than definitively resolved).  
**Note:** `submission/PC-006489/result.json` is intentionally not written yet pending independent verification; draft fields are stored in `.tmp/PC-006489/draft_result.json`.

---

## 1. Executive Summary

We quantify the sky distribution, abundance, angular power spectrum, dipole-vector impact (`ΔD`), and CMB-kinematic-null significance (`P(D >= D_obs)`) of residual stellar, galaxy, and local-source contaminants in the Secrest et al. (2021) / Bashir, Chingangbam & Appleby (2025/2026, `arXiv:2511.00822v2`, accepted ApJ) CatWISE2020 quasar selection (`9.0 < W1 < 16.4`, `W1 − W2 ≥ 0.8`, `w1cov ≥ 80`, `|b| ≥ 30°` plus 292 exclusion regions at HEALPix `N_side = 64`: `N = 1,358,734`, `f_sky = 0.4897`), cross-matching **100%** of the sample against IRSA `gaia_dr3_source` (`743,057` total pairs within `3.0"` across 28/28 chunks), SDSS DR16 Stripe 82 spectroscopy (`311,023` spectra; `14,287` CatWISE sources, `8,569` = `60.0%` spec-matched), local NED/2MRS galaxies (`51,132` sources), and Planck GNILC R2.01 `E(B-V)`.

Our **five core findings**:

1. **Two severe methodological traps in naive Gaia cross-matching are exposed and eliminated:**
   - **Gaia DSC prior-leak trap:** Naive `classprob_dsc_combmod_star ≥ 0.8` flags `120,334.1 ± 347.7` net sources (`8.86%` at `r ≤ 0.6"`; `131,493` = `9.68%` raw at `r ≤ 2.0"`), jumping from `7.64%` (`|b| = 55–70°`) to `11.14%` (`|b| = 30–35°`) with dipole `D = 0.119 ± 0.005` toward `(174.7°, −67.8°)` (South Galactic Pole / low `|b|`). On SDSS DR16 Stripe 82 at `r ≤ 0.6"`, **`981 / 1,070` (`91.7%`)** of spec-matched DSC-flagged sources are **real faint quasars**, `85` are galaxies, and only **`4` are stars**. Naively subtracting it falsely inflates `D` from `15.584` to **`23.557 × 10⁻³`** (`S0: 9.00σ`, `B25 S1: 6.73σ`; `24.911 × 10⁻³` raw at `2.0"`).
   - **Chance-alignment foreground star trap:** At `r_match = 2.0"`, raw astrometric stars (`plx/σ ≥ 5` or `pm/σ ≥ 5`) contain ~`68%` random foreground Milky Way chance alignments (`5,149` all-pairs raw vs `3,514.7` expected background from `[1.5", 3.0"]`), inflating `D` by `+0.871 × 10⁻³` (nearest-neighbor raw `3,312` -> `16.455 × 10⁻³`) or `+1.663 × 10⁻³` (all-pairs raw `5,149` -> `17.247 × 10⁻³`). Using **uncensored per-pixel `[1.5", 3.0"]` annulus subtraction** directly on all `743,057` Gaia pairs eliminates this artifact: `D(−ast5_net)` stabilizes at **`15.590–15.730 × 10⁻³`** across `r_match = 0.4"–3.0"` (vs raw diverging to `19.452 × 10⁻³`).

2. **Net unbiased identified contaminants (`r_match = 0.6"`, `[1.5", 3.0"]` background-subtracted) produce a modest *downward* shift driven by Gaia galaxies, not stars:**
   - Astrometric stars (`≥5σ`, `net`): `811.7 ± 33.8` (`0.060%`), `D = 0.556 ± 0.094` toward `(321.2°, −12.9°)` → **`ΔD = +0.006 × 10⁻³`** (`15.584 → 15.590 × 10⁻³`; insensitive to `[2.0", 3.0"]` annulus `15.594` and `-0.6 yr` proper-motion epoch propagation `15.592`).
   - Gaia DR3 non-quasar galaxy candidates (`net`): `23,133.3 ± 152.3` (`1.703%`, only `70.7` = `0.3%` background), `D = 0.080 ± 0.010` toward `(280.8°, +63.1°)` → **`ΔD = −0.766 × 10⁻³`** (`15.584 → 14.819 × 10⁻³`).
   - Local NED/2MRS galaxies (`5"`, excl. `ast5`): `281` (`0.021%`) → **`ΔD = −0.013 × 10⁻³`**.
   - **Combined unbiased net removal (`24,226` = `1.783%`):** `D = 14.814 ± 1.941 × 10⁻³`, `(l, b) = (235.3°, 26.6°)`, `sep_CMB = 31.2°` (**`ΔD = −0.770 × 10⁻³`**, vector shift `|ΔD| = 1.336 × 10⁻³`).
   - **Joint linear-template regression** (`M + D + ecl + ast5_net + ggal_net + loc`, `cond = 14.71`): returns physically self-consistent coefficients `α_ast5 = 0.814 ± 0.239`, `α_ggal = 1.126 ± 0.053`, `α_loc = 1.492 ± 0.479` (all consistent with `1.0` within `0.8–2.4σ`, `χ²/dof: 1.239 → 1.190`), yielding `D = 14.468 ± 1.904 × 10⁻³` (**`ΔD = −1.116 × 10⁻³`**).

3. **CMB-kinematic-null significance (`Bashir+25` S0–S5, converged `C_l` + finite importance sampling) decreases moderately but remains `~2.8–4.5σ` for identified contaminants and `~2.2–3.1σ` after broad contamination-fraction uncertainty:**
   - **Baseline (`D = 15.584 × 10⁻³`):** `S0 = 4.95σ` (`p = 3.79e-7`), `LCDM+RSD S1 = 4.24σ / S3 = 3.87σ`, `B25_C3cal (C_3,clus = 1.07 C_SN) S1 = 3.62σ / S2 = 3.52σ / S3 = 3.31σ / S5 = 3.04σ`, `Data_pseudoCl S1 = 2.31σ`.
   - **Cleaned (unbiased net subtraction, `D = 14.814 × 10⁻³`):** `S0 = 4.46σ` (`p = 4.13e-6`), `LCDM+RSD S1 = 3.84σ / S3 = 3.47σ`, `B25_C3cal S1 = 3.27σ / S2 = 3.19σ / S3 = 2.96σ / S5 = 2.68σ`, `Data_pseudoCl S1 = 2.08σ`.
   - **Joint template refit (`D = 14.468 × 10⁻³`):** `S0 = 4.30σ` (`p = 8.59e-6`), `B25_C3cal S1 = 3.14σ / S2 = 3.06σ / S3 = 2.82σ / S5 = 2.54σ`, `Data_pseudoCl S1 = 1.98σ`.
   - **MC uncertainty propagation (`f_star ∈ [0.060%, 0.5%]`, `f_gal ∈ [1.70%, 8.0%]`, measured net dipoles + covariances):** `D_clean = 14.147 [13.002, 14.943] × 10⁻³` (16–84%; 5–95% `[12.136, 15.391]`), yielding **`S0 = 3.08σ`, `B25_C3cal S1 = 2.51σ / S3 = 2.22σ`**.

4. **Geometric `f_req` bound — why Milky Way disk/bulge stars cannot explain the CatWISE excess:**
   - The observed dipole excess `D_obs − D_kin` points toward **`(l, b) = (226.3°, +13.4°)`** (near the Galactic anti-center).
   - Both `measured_ast5_net` (`D = 0.556`, `(321.2°, −12.9°)`, `97.7°` from excess) and our direct empirical **foreground Milky Way star dipole** measured from `[1.5", 3.0"]` random stars (`D_bg = 1.104 ± 0.034`, `(355.1°, −0.9°)`, **`127.8°` from excess**) make obtuse angles with `D_obs − D_kin`: **removing any fraction of Galactic-center stars leaves `D_clean ≥ 15.58 × 10⁻³` (`f_req = None`)**, and `0.06–1.5%` along `D_bg` pushes `D_clean` up to `20.15 [15.82, 25.07] × 10⁻³`.
   - Conversely, a hypothetical **maximally aligned** unit dipole (`|D_c| = 1.0` toward `(226.3°, +13.4°)`) requires only **`f_req = 0.985%`** (`~13,400` sources) to reduce `D_obs` to `D_kin = 7.21 × 10⁻³`.

5. **Dust extinction explains the Gaia-matched/unmatched dipole split, while known Gaia contaminants do *not* explain Panwar+24's `W1−W2 > 1.1` anti-center excess:**
   - At `r ≤ 0.6"`, `gaia_matched` (`51.4%`, `D = 20.49 ± 2.47 × 10⁻³` after dust) has `a_EBV = −27.49 ± 0.81` (`34σ` negative), while `gaia_unmatched` (`48.6%`, `D = 14.22 ± 2.76 × 10⁻³` after dust) has `a_EBV = +25.53 ± 0.81` (`31σ` positive). Dust dimming (`A_G ≫ A_W1`) moves real quasars from matched to unmatched — never equate "unmatched in Gaia" with "contaminant".
   - Panwar+24's `1.1–1.4` (`D = 24.54 → 24.35 × 10⁻³`, `(191°, 21°)`) and `≥1.4` (`36.45 → 36.38 × 10⁻³`, `(202°, 12°)`) anti-center excesses persist unchanged after cleaning and appear in *both* matched (`27.46`, `38.27`) and unmatched (`21.38`, `35.61`) subsets, even though identified Gaia contamination is **3× lower** in `1.1–1.4` (`0.80%`) than in `0.8–1.1` (`2.44%`).

---

## 2. Data Provenance & Baseline Reproduction

### 2.1 Datasets & Access Notes
- **CatWISE2020 AGN catalog & mask (`catwise_agns.fits`, `4,145,046` rows; `exclude_master_revised.fits`, `292` rows; `local_sources_ned_2mrs.csv`, `51,132` rows):** Obtained from the public MIT-licensed companion repository of Land-Strykowski, Lewis & Murphy (2025, MNRAS 543, 3229, `github.com/strykowski-lab/dipole-tensions`). Direct Zenodo records (`4431089`, `6784602`, `8303800`, `16359457`) returned `HTTP 403` and were not bypassed. All local magnitudes were spot-checked **6/6** against live IRSA `catwise_2020` TAP (exact match after Wang & Chen 2019, `arXiv:1904.04575` Table 3 extinction coefficients `A_W1/A_V = 0.039`, `A_W2/A_V = 0.026` at `R_V = 3.1`).
- **Gaia DR3 (`gaia_dr3_source` via IRSA `TAP_UPLOAD`):** ESA (`gea.esac.esa.int`) and AIP (`gaia.aip.de`) TAP endpoints returned `HTTP 503` (Dec 2026); all `1,358,734` masked CatWISE sources (`|b| ≥ 30°`) were cross-matched via live IRSA `TAP_UPLOAD` across 28/28 chunks (`gaia_chunk_000..027.csv.gz`), returning **`743,057` total pairs within `3.0"`**.
- **SDSS DR16 Stripe 82 (`skyserver.sdss.org/dr16`):** `311,023` `SpecObj` + `PhotoObj` spectra (`171,817 GALAXY`, `75,785 STAR`, `63,421 QSO`), overlapping `14,287` masked CatWISE sources (`8,569` = `60.0%` spec-matched: `7,872 QSO` [91.9%], `674 GALAXY` [7.9%: `94` AGN/broadline, `143` star-forming/starburst], `23 STAR` [0.27%], `5,718 UNSPEC`).
- **Planck GNILC R2.01 dust map:** `τ_353 × 1.49 × 10⁴` `E(B-V)` at `N_side = 64` (verified `NGP = 0.0102`, `SGP = 0.0141`, `GC = 37.77`, `anti-GC = 1.55`, `LMC = 0.149`).

### 2.2 Baseline Reproduction (Secrest+21, Bashir+25, Panwar+24)
| Quantity | Literature | This Work | Match |
|---|---:|---:|---|
| Masked count `N` (`|b| ≥ 30°`, `292` regions) | `1,355,352` (S21 / B25) | `1,358,734` | `0.25%` (`f_sky = 0.4897` vs `0.474`) |
| Ecliptic linear fit `a`, `b` (`deg⁻²`, `deg⁻³`) | `68.89`, `−0.051` (S21) | `68.69`, `−0.0482` | within `5.5%` on slope |
| Baseline `M+D` dipole `D × 10³`, `(l, b)` | `15.54`, `(238.2°, 28.8°)` (S21/B25) | `15.584 ± 1.898`, `(238.8°, 29.3°)` | `0.02σ` (`sep_CMB = 27.1°`) |
| `S0` at `D = 15.54 × 10⁻³` | `4.82σ` (`p = 9.0e-7`, B25 Table 1) | `4.91σ` (`p = 4.46e-7`, IS) | `0.09σ` (slight `f_sky`/`N` & exact-cov diff) |
| `B25_C3cal` (`C_3,clus = 1.07 C_SN`) `S1/S2/S3/S5` | `3.63 / 3.44 / 3.27 / 2.93σ` (B25) | `3.60 / 3.50 / 3.29 / 3.02σ` | `≤ 0.09σ` |
| Panwar+24 Table 3 `0.8–1.1` | `16 ± 2`, `(283±11, 29±8)`, `N=781,760` | `17.08 ± 2.51`, `(285.1°, 21.8°)`, `N=811,335` | `0.4σ` |
| Panwar+24 Table 3 `1.1–1.4` | `30 ± 3`, `(194±7, 19±4)`, `N=525,708` | `24.54 ± 3.16`, `(192.0°, 22.9°)`, `N=457,112` | Note `P24` uses `N_pix≥5` & diff. cut |

*Mean catalog spectral index* `⟨α⟩ = 1.261`, *median* `W1−W2 = 1.039`, and `x = 1.7` (Bashir+25 Sec. V), giving `D_kin = [2 + x(1 + α)]β = 7.21 × 10⁻³` toward `(264.021°, 48.253°)`. Pure-NumPy HEALPix (`healpix_utils.py`) passed `self_test()` (exact `RING↔NESTED` bijection at `N_side = 1–16` and `< 10⁻¹⁰` synthetic cut-sky dipole+template recovery). Note also `|b| > 20°` baseline (no Gaia match): `f_sky = 0.6249`, `N = 1,715,150`, `D = 15.45 ± 1.61 × 10⁻³`, `(229.1°, 31.5°)`.

---

## 3. Uncensored Contaminant Census, Separation Diagnostics & SDSS Ground Truth

### 3.1 Separation Density Profile & Annulus Background Subtraction
Scanning **all** `743,057` Gaia DR3 pairs `≤ 3.0"` directly avoids nearest-neighbor censoring (where a closer true counterpart masks outer random stars). Exact solid-angle scaling from the `[1.5", 3.0"]` annulus to `[0, 0.6"]` is `s = (1 − cos 0.6") / (cos 1.5" − cos 3.0") = 0.053334`.

| Separation bin (`arcsec`) | `all` (`as⁻²`) | `ast5` (`as⁻²`) | `ggal` (`as⁻²`) | `gqso` (`as⁻²`) | `dsc08` (`as⁻²`) | `cf05` (`as⁻²`) |
|---|---:|---:|---:|---:|---:|---:|
| `[0.00, 0.10]` | `10,311,171` | `10,313` | `452,032` | `8,949,251` | `1,634,203` | `275,975` |
| `[0.20, 0.30]` | `541,509` | `974` | `11,631` | `457,691` | `103,126` | `14,470` |
| `[0.50, 0.60]` | `38,747` | `446` | `998` | `30,144` | `9,277` | `590` |
| `[0.75, 1.00]` | `7,401` | `402` | `269` | `5,022` | `2,284` | `441` |
| `[1.50, 2.00]` | `912` | `325` | `77` | `228` | `544` | `342` |
| `[2.00, 2.50]` | `595` | `270` | `65` | `73` | `443` | `278` |
| `[2.50, 3.00]` | `505` | `259` | `51` | `44` | `403` | `265` |

- **Shadowing / PSF-blend diagnostic on `[1.5", 3.0"]`:** The pair rate around CatWISE sources *with* vs *without* an inner match (`< 0.6"`) is `0.361` (`all`), `0.561` (`ast5`), `0.086` (`ggal`), `0.053` (`gqso`), and `0.421` (`dsc08`). Because WISE `W1/W2` PSF FWHM is `~6"`, displaced blended quasars (`gqso` 19× higher with no inner match) and extended galaxies (`ggal` 12× higher) populate `[1.5", 3.0"]`, and foreground stars blend with faint quasars shifting centroids `> 0.6"`. Nevertheless, switching the background annulus from `[1.5", 3.0"]` to `[2.0", 3.0"]` shifts `ast5_net` only from `811.7 ± 33.8` to `829.6 ± 33.9` (`0.4σ`, `ΔD = +0.004 × 10⁻³`), while `ggal` background is only `0.3%` (`70.7 / 23,204`).
- **Proper-motion epoch propagation (`Gaia J2016.0 → CatWISE ~2015.4`, `Δt = −0.6 yr`):** Only `22` rows inside `3.0"` have `μ > 100 mas/yr`; only `2` `ast5` sources cross inward and `3` cross outward across `0.6"` (`Δt = −0.4 yr`: `2/1`; `−1.0 yr`: `6/7`). Recomputing `ast5_net` gives `811.5 ± 33.8` (`D = 15.592 × 10⁻³`, identical to `0.002 × 10⁻³`).

### 3.2 Full-Sky Uncensored Census (`r_match = 0.6"`, `N = 1,358,734`)
| Component | Raw `≤ 0.6"` | Bg scaled | Net count ± `σ` | Net frac | Component Dipole `D × 10³`, `(l, b)` |
|---|---:|---:|---:|---:|---|
| `gaia_matched_06` (nearest) | `698,171` | — | — | `51.38%` | `24.36 ± 2.39`, `(245.1°, 40.6°)` (no dust) |
| `gaia_unmatched_06` (nearest) | `660,563` | — | — | `48.62%` | `9.17 ± 2.95`, `(228.8°, −5.0°)` (no dust) |
| `astrom_star_5sig` (`net`) | `1,128` | `316.3` | **`811.7 ± 33.8`** | **`0.060%`** | `555.9 ± 93.8`, `(321.2°, −12.9°)` |
| `astrom_star_5sig` (bg `[1.5",3.0"]`) | — | — | `5,931` raw | — | **`1104.3 ± 34.2`, `(355.1°, −0.9°)`** (MW foreground) |
| `astrom_star_3sig` (`net`) | `15,585` | `348.8` | `15,236.2 ± 124.9` | `1.121%` | (S82: `150/156` QSOs — Gaussian noise tail!) |
| `gaia_gal` (`net`, `p_gal≥0.5` or `in_gal=1`) | `23,204` | `70.7` | **`23,133.3 ± 152.3`** | **`1.703%`** | `80.3 ± 10.3`, `(280.8°, +63.1°)` |
| `local_2mrs_5as` (excl. `ast5`) | `281` | — | `281` | `0.021%` | `324.7 ± 133.4`, `(159.5°, +12.1°)` |
| **Unbiased net total** | `24,613` | `387.0` | **`24,226.0`** | **`1.783%`** | `80.5 ± 11.2`, `(291.3°, +53.8°)` |
| `cf_nonqso_soft_net` (HGBT, no `l,b`/DSC) | `28,149.9` | `345.9` | `27,804.0 ± 167.8` | `2.046%` | `31.8 ± 8.7`, `(288.5°, +22.7°)` |
| `dsc_star_08_BIASED` (`net`, **TRAP**) | `120,846` | `511.9` | `120,334.1 ± 347.7` | `8.856%` | `119.2 ± 4.7`, `(174.7°, −67.8°)` |
| `ast5_raw @ 2.0"` (**TRAP**) | `3,312` near / `5,149` pairs | — | — | `0.244%` / `0.379%` | `913.6 ± 42.2`, `(348.6°, −2.1°)` |

*Coordinate-free HGBT (features: `G, BP−RP, W1, W1−W2, pm, pm_snr, plx_snr, ruwe, sep, in_gal, in_qso`; NO sky coordinates, NO DSC priors; 5-fold CV on `N = 6,761` SDSS+Gaia S82 matches at `r ≤ 0.6"`):* `AUC(non-QSO) = 0.8508`, `AUC(GALAXY) = 0.8651`, `P@0.5 = 0.676`, `R@0.5 = 0.267`, **`mean_p = 0.0245` vs true `0.0266`**.

### 3.3 SDSS DR16 Stripe 82 Ground Truth (`r = 0.6"` vs `2.0"`)
- **All `14,287` CatWISE sources in S82:** `7,872 QSO (91.9% of spec)`, `674 GALAXY (7.9%)`, `23 STAR (0.27%`: 6 M III giants, 3 T2, 3 L9, 1 L5, 2 WD/CarbonWD, 1 CV, 7 F/G/K stars), `5,718 UNSPEC (40.0%)`. Compare Panwar+24's all-sky SDSS DR16 `specObj` match (`96% QSO, 3% GALAXY, 0.2% STAR`).
- **At `r = 0.6"`:** `gaia_matched` (`7,168`): `6,581 QSO, 166 GALAXY, 14 STAR, 407 UNSPEC`. `gaia_unmatched` (`7,119`): `1,291 QSO, 508 GALAXY, 9 STAR, 5,311 UNSPEC`. `astrom_star_5sig`: `4 QSO, 0 STAR, 4 UNSPEC` (`total = 8`). **`gaia_gal`:** `54 GALAXY, 98 QSO, 50 UNSPEC` (`total = 202`). **`cf_nonqso_05`:** `75 GALAXY, 19 QSO, 1 STAR, 84 UNSPEC` (`80%` non-QSO purity on spec!). **`dsc_star_08_BIASED`:** `981 QSO, 85 GALAXY, 4 STAR, 314 UNSPEC` (`91.7%` false positives!). **`local_2mrs_5as`:** `2 GALAXY, 4 QSO, 1 STAR, 1 UNSPEC`.
- **At `r = 2.0"` (chance-alignment inflation):** `astrom_star_5sig` jumps `3.5×` to `28` (`7 QSO, 2 STAR, 19 UNSPEC`).
- **Crucial recall limitation:** Of the `14` Gaia-matched SDSS-confirmed `STAR`s at `r ≤ 0.6"`, **`0 / 14` trigger `ast5` or `ast3`** (`4 / 14` trigger `dsc_star_08`). Therefore `ast5_net` (`0.060%`) is strictly a **high-purity lower bound** on bright/nearby proper-motion/parallax stars, while faint M giants and L/T/Y dwarfs require explicit uncertainty bracketing (§5).
- **SDSS spec class by color (`r` = `0.8–1.1 / 1.1–1.4 / ≥1.4`):** `STAR = 14/4,854 (0.29%)`, `8/3,317 (0.24%)`, `1/398 (0.25%)`; `GALAXY = 9.3% / 5.1% / 14.1%` — no surge of stars at `W1−W2 > 1.1`.

### 3.4 Galactic Latitude, Color Profiles & Sky Maps
![CatWISE2020 and Gaia DR3 contaminant sky maps](figures/sky_maps_contaminants.png)
![Latitude profile, color contamination, and Panwar+24 dipoles](figures/color_and_latitude_contamination.png)

- **Latitude (`|b| = 30–35 / 35–45 / 45–55 / 55–70 / 70–90°`):** `ast5_net` gently declines `0.082% → 0.069% → 0.055% → 0.041% → 0.060%`; `ggal_net` gently *rises* away from the plane (`1.40% → 1.96% → 1.91%`) as confusion/extinction ease; `dsc08_BIASED` leaps **`7.64% → 11.14%`** at low `|b|` from Gaia's Galactic latitude prior. North vs South (`|b|≥30°`): `mean_ebv = 0.036 vs 0.049`, `ast5_net = 0.054% vs 0.065%`, `ggal_net = 1.79% vs 1.62%`, `dsc08_BIASED = 8.03% vs 9.72%`.
- **Color (`W1−W2`):** `ggal_net` drops monotonically from **`3.09%`** (`0.8–0.9`) to **`0.56%`** (`1.3–1.4`) and `0.87%` (`≥1.4`); `ast5_net` drops from `0.094%` to `0.020%`. Panwar+24's high-color excess therefore runs *opposite* to Gaia-identified contamination:
  - `0.8–1.1` (`N = 811,335`, `unb = 2.44%`): `bef = 17.08 (285°, 22°)` → `aft = 15.74 (284°, 19°)` (`mat = 28.18 (281°, 32°)`, `unm = 8.52 (291°, −14°)`).
  - `1.1–1.4` (`N = 457,112`, `unb = 0.80%`): `bef = 24.54 (192°, 23°)` → `aft = 24.35 (191°, 21°)` (`mat = 27.46 (193°, 31°)`, `unm = 21.38 (188°, −1°)`).
  - `≥1.4` (`N = 90,287`, `unb = 0.90%`): `bef = 36.45 (203°, 14°)` → `aft = 36.38 (202°, 12°)` (`mat = 38.27 (208°, 11°)`, `unm = 35.61 (198°, 13°)`).
- **Dust-extinction test (`matched` vs `unmatched`, `r ≤ 0.6"`):** Fitting `ecl + E(B-V)` yields `a_EBV = −1.96 ± 1.19` for all CatWISE (consistent with zero — Wang & Chen 2019 correction succeeded), **`−27.49 ± 0.81` (`34σ`)** for `gaia_matched`, and **`+25.53 ± 0.81` (`31σ`)** for `gaia_unmatched` (`mean E(B-V) = 0.050 vs 0.055`, `median W1 = 15.72 vs 16.08`). Dust dimming moves real quasars across the Gaia optical limit (`G ≈ 20.5`), explaining the `matched`/`unmatched` dipole split (`24.36` at `(245°, 41°)` vs `9.17` at `(229°, −5°)` collapsing toward `20.49` vs `14.22` once dust is included).

---

## 4. Dipole Refits & Bashir+25 Kinematic-Null Significance

![Dipole refits and Bashir+25 S0-S3 significance](figures/dipole_and_significance.png)

*Methodology:* Exact harmonic-projection covariance `C_D = L C L^T` for the linear least-squares estimator on `mask64` (`l_max,proj = 128`), combined with `2 × 10⁶` direct MC draws switching seamlessly to multi-start exponentially tilted **importance sampling** whenever `n_exceed < 50` (validated vs `5 × 10⁶` direct MC: `3.408σ vs 3.412σ`, `4.539σ vs 4.513σ`; finite `p` and `σ` down to `10⁻²³`, zero `inf`). Linear `ΛCDM` `C_l` uses Eisenstein & Hu (1998) `P_L(k)` + Tiwari+23/Bashir+25 `n(z), b(z)` + exact spherical Bessel projection with Kaiser RSD (`-f j_l''`, resolved at `nz = 1500, nk = 750, k ≤ 0.15 h/Mpc`: `C_1 = 1.435e-6`, `C_3 = 2.037e-6`, `C_25 = 3.901e-6` vs Limber `C_26 = 3.904e-6`, quadrature error `6.03 × 10⁻⁴`). `Bashir25_C3cal` scales `LCDM_RSD` so `C_3,clus = 1.07 C_SN = 4.846e-6`, matching Bashir+25 Sec. VI's reported `median(C_1)/median(C_3) = 8.71`. `Data_pseudoCl` uses the observed shot-noise-subtracted cut-sky spectrum (`l ≥ 2`).

| Variant | `D × 10³` | `ΔD × 10³` | `(l, b)` | `sep_CMB` | `S0` | `RSD S1/S3` | `B25 S1/S2/S3/S5` | `DataCl S1` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `raw_no_ecl` | `16.256 ± 1.934` | `+0.672` | `(243.1, 27.0)` | `26.8°` | — | — | — | — |
| `baseline_ecl_MD` | `15.584 ± 1.898` | `0.000` | `(238.8, 29.3)` | `27.1°` | `4.95σ` | `4.24 / 3.87σ` | `3.62 / 3.52 / 3.31 / 3.04σ` | `2.31σ` |
| `baseline_ecl_MDQO` (`cond=5.25`) | `18.668 ± 3.524` | `+3.084` | `(239.6, 25.9)` | `29.4°` | — | — | — | — |
| `baseline_plus_dust` (`cond=23.7`) | `15.197 ± 1.864` | `−0.387` | `(237.5, 28.7)` | `28.2°` | — | — | — | — |
| `sub_ast5_net_reEcl` | `15.590 ± 1.894` | `+0.006` | `(237.3, 29.6)` | `27.6°` | `4.95σ` | `4.25 / 3.88σ` | `3.62 / 3.53 / 3.31 / 3.04σ` | `2.31σ` |
| `sub_ggal_net_reEcl` | `14.819 ± 1.944` | `−0.766` | `(236.5, 26.2)` | `30.7°` | `4.46σ` | `3.85 / 3.48σ` | `3.27 / 3.19 / 2.96 / 2.68σ` | `2.08σ` |
| `sub_local_5as_reEcl` | `15.571 ± 1.898` | `−0.013` | `(239.0, 29.3)` | `27.0°` | — | — | — | — |
| **`sub_unbiased_net_reEcl`** | **`14.814 ± 1.941`** | **`−0.770`** | `(235.3, 26.6)` | `31.2°` | **`4.46σ`** | `3.84 / 3.47σ` | **`3.27 / 3.19 / 2.96 / 2.68σ`** | `2.08σ` |
| `sub_unbiased_net_MDQ` | `14.792 ± 1.942` | `−0.792` | `(235.2, 26.6)` | `31.1°` | — | — | — | — |
| `sub_unbiased_net_MDQO` | `17.967 ± 3.610` | `+2.383` | `(234.8, 23.0)` | `34.2°` | — | — | — | — |
| `sub_cf_nonqso_soft_net` | `15.418 ± 1.905` | `−0.167` | `(236.5, 29.3)` | `28.3°` | `4.80σ` | `4.13 / 3.77σ` | `3.53 / 3.44 / 3.22 / 2.94σ` | `2.26σ` |
| **`tmpl_ecl_ast5net_ggalnet_loc`** | **`14.468 ± 1.904`** | **`−1.116`** | `(235.8, 26.1)` | `31.2°` | **`4.30σ`** | `3.69 / 3.31σ` | **`3.14 / 3.06 / 2.82 / 2.54σ`** | `1.98σ` |
| `tmpl_..._W` (Poisson-weighted) | `14.687 ± 1.939` | `−0.897` | `(235.9, 26.5)` | `30.9°` | — | — | — | — |
| `tmpl_..._dust` (`cond=36.7`) | `14.564 ± 1.905` | `−1.020` | `(236.9, 26.5)` | `30.3°` | — | — | — | — |
| `tmpl_ecl_cf_nonqso_soft_net` | `14.949 ± 1.900` | `−0.635` | `(233.5, 29.2)` | `30.1°` | — | — | — | — |
| `TRAP: sub_ast5_raw_2as` | `16.455 ± 1.909` | `+0.871` | `(230.4, 28.0)` | `32.8°` | `5.44σ` | `4.67 / 4.31σ` | `4.00 / 3.90 / 3.68 / 3.41σ` | `2.56σ` |
| `TRAP: sub_dsc08_net_06` | `23.557 ± 1.655` | `+7.973` | `(256.7, 53.7)` | `7.1°` | `9.00σ` | `7.80 / 7.50σ` | `6.73 / 6.61 / 6.46 / 6.23σ` | `4.49σ` |

Note: In `tmpl_ecl_cf_nonqso_soft_net`, `α_cf = 2.459 ± 0.070` (`χ²/dof = 1.154`), reflecting HGBT's `~27%` recall (`2.05% × 2.46 ≈ 5.0%`, consistent with Stern et al. 2012's `~5%` non-AGN fraction); regressing `ast5_net` alongside `cf_nq_net` (`tmpl_ecl_ast5net_cf_dust`) induces collinearity (`α_ast5 = −1.94 ± 0.25`) because `cf_nq_net` embeds `ast5_net` with `p = 1`.

**Galactic-latitude stability (`before → after unbiased net`):** `|b|≥30°`: `15.58 → 14.81`; `|b|≥40°`: `12.02 ± 2.39 → 11.21 ± 2.47`; `|b|≥50°`: `13.25 ± 3.75 → 12.37 ± 3.87`; `30–45°`: `18.45 ± 2.48 → 17.52 ± 2.51`; `45–90°`: `11.93 ± 2.96 → 11.09 ± 3.04`.

---

## 5. Contaminant Uncertainty Propagation, Stress Tests & Angular Power Spectrum

![Separation density, r_match convergence, f_inv stress test, and pseudo-Cl](figures/sep_stress_and_cl_diagnostics.png)

### 5.1 Monte Carlo Uncertainty Propagation (30,000 draws each, including `cov_D` of contaminant templates)
| Bracket | `f_star` range | `f_gal` range | Assumed `D_star` | `D_clean × 10³` med `[16–84%]` (`[5–95%]`) | `S0` | `B25 S1 / S2 / S3 / S5` |
|---|---|---|---|---|---:|---:|
| Fiducial SDSS-cal | `[0.060%, 0.5%]` | `[1.70%, 8.0%]` | `D_ast5_net` (`0.556`) | **`14.147 [13.002, 14.943]`** (`[12.136, 15.391]`) | `3.08σ` | `2.51 / 2.46 / 2.22 / 1.97σ` |
| Wide brown-dwarf (D_ast5) | `[0.060%, 1.5%]` | `[1.70%, 8.0%]` | `D_ast5_net` (`0.556`) | `14.891 [13.566, 16.517]` (`[12.624, 17.783]`) | `2.87σ` | `2.42 / 2.39 / 2.19 / 1.98σ` |
| Wide brown-dwarf (MW `D_bg`) | `[0.060%, 1.5%]` | `[1.70%, 8.0%]` | `D_bg` (`1.104`) | `20.146 [15.819, 25.070]` (`[14.407, 26.856]`) | `3.21σ` | `3.00 / 2.97 / 2.91 / 2.84σ` |

### 5.2 Exact Required-Fraction Bounds (`f_req` to reduce `D_obs` to `D_kin = 7.21 × 10⁻³`)
- `measured_ast5_net` (`|D_c| = 0.556`, `(321.2°, −12.9°)`, `97.7°` from `D_obs − D_kin`): **`f_req = None`** (`D_min = 15.58 × 10⁻³` at `f = 0`).
- `measured_MW_foreground_bg_15_30` (`|D_c| = 1.104`, `(355.1°, −0.9°)`, `127.8°` from excess): **`f_req = None`** (`D_min = 15.58 × 10⁻³` at `f = 0`).
- `measured_gaia_gal_net` (`|D_c| = 0.080`, `(280.8°, +63.1°)`, `62.5°` from excess): **`f_req = None`** (`D_min = 12.27 × 10⁻³` at `f = 12.1%`).
- `maximally_aligned_unit_D1` (`|D_c| = 1.0`, `(226.3°, +13.4°)`, `0.0°` from excess): **`f_req = 0.985%`** (`D_min = 5.33 × 10⁻³` at `f = 1.5%`).

### 5.3 Angular Power Spectrum (`pseudo-C_l`, `l ≤ 95`, `C_SN = 4.529 × 10⁻⁶ sr`)
Removing unbiased net contaminants leaves the low-`l` (`l = 3, 4`) power excess intact: `l = 2: 1.51e-5 → 6.06e-6`, `l = 3: 3.26e-5 → 3.23e-5`, `l = 4: 2.37e-5 → 1.55e-5`, `l = 10: 6.30e-6 → 6.49e-6`, `l = 30: 6.21e-6 → 6.34e-6`, `l = 80: 5.08e-6 → 5.13e-6`.

---

## 6. Convergence & Independent Numerical Checks

- **Cross-match radius `r_match` (`0.4" → 3.0"`):** `D(−ast5_raw)` diverges monotonically (`15.644 → 15.701 → 15.991 → 16.451 → 17.247 → 19.452 × 10⁻³`), while uncensored annulus-subtracted `D(−ast5_net)` remains flat (`15.596, 15.599, 15.590, 15.621, 15.667, 15.666, 15.730, 15.666 × 10⁻³`). `ast5_net` gently rises `681 → 812 → 1,385 → 1,634` from `0.4" → 0.6" → 1.5" → 2.0"` (blended binaries/centroid offsets), still changing `D` by `≤ +0.14 × 10⁻³`. (Algebraic sanity check: `r = 3.0"` equals `r = 1.5"` identically because `[1.5", 3.0"]` is the background annulus.)
- **Resolution `N_side = 32, 64, 128`:** On a **fixed mask** (`mask64` downgraded/upgraded): `N_side = 32` (`f_sky = 0.4622`, `15.847 → 14.940`, `ΔD = −0.907`), **`N_side = 64` (`0.4897`, `15.584 → 14.814`, `ΔD = −0.770`)**, **`N_side = 128` (`0.4897`, `15.578 → 14.809`, `ΔD = −0.769`)** — `0.001 × 10⁻³` drift from `64 → 128`. Native masks drift (`15.133 → 15.584 → 16.092`) purely from `0.5 × pix_rad` boundary padding.
- **Astrometric SNR threshold (`net`, `r = 0.6"`):** `3σ: 15,236 (D=14.580)`, `4σ: 2,101 (14.764)`, **`5σ: 812 (14.814)`**, `7σ: 443 (14.833)`, `10σ: 288 (14.821)`.
- **Harmonic projection `l_max,proj` (`64, 128, 191`):** `3.039σ`, `3.014σ`, `3.003σ` (`0.011σ` step `128 → 191`).
- **MC count `n_sims` (`10⁵, 10⁶, 5 × 10⁶`):** `3.031σ`, `3.018σ`, `3.015σ`.
- **Exact covariance vs 5,000 pixel-space Poisson maps on `mask64`:** `mean = 7.628 × 10⁻³` vs `7.666 × 10⁻³`; `std = 1.474 × 10⁻³` vs `1.483 × 10⁻³`.
- **`C_l` quadrature (`nz=750, nk=375` vs `1500, 750`, `k ≤ 0.15 h/Mpc`):** max relative difference `6.03 × 10⁻⁴` across `l = 1..60`. (Catching and fixing an earlier `k ≤ 2` Bessel aliasing bug lowered `C_1(RSD)` from `3.11e-6` to `1.435e-6` and aligned `l = 25` exact Bessel `3.901e-6` with `l = 26` Limber `3.904e-6` to `0.08%`.)

---

## 7. Honest Scope Limits & Weakest Steps

1. **Optical depth / stellar recall:** `48.6%` of CatWISE sources have no Gaia DR3 counterpart within `0.6"`, and Gaia astrometry (`≥5σ`) misses **all `14/14`** Gaia-matched SDSS-confirmed stars in Stripe 82. Thus `0.060%` is a strict high-purity lower bound; optically faint Y/T/L dwarfs and dust-reddened Galactic sources are only constrained by the MC brackets and `f_req` stress test (`f_req = 0.985%` if aligned with the excess).
2. **Unresolved Panwar+24 `W1 − W2 > 1.1` anti-center excess:** Known Gaia contaminants are 3× *lower* in `1.1–1.4` (`0.80%`) than `0.8–1.1` (`2.44%`), and the anti-center dipole persists in both matched and unmatched subsets. Its physical origin (obscured anti-center population vs WISE selection/calibration) remains open.
3. **Catalog & simulation approximations:** `catwise_agns.fits` lacks CatWISE mid-IR `pmra, pmdec`; the MIT companion mask yields `N = 1,358,734` (`0.25%` above Zenodo `403`'s `1,355,352`); Gaia cross-match covers `|b| ≥ 30°` only; and `Bashir+25` S1–S5 are evaluated via Gaussian harmonic-projection covariance calibrated to `C_3,clus = 1.07 C_SN` (not full tomographic FLASK lognormal maps, and `S3` uses deterministic aligned `D_clus = 0.81e-3`). Also `ast5_net` in S82 (`4 QSO, 0 STAR, 4 UNSPEC`) flags a tiny residual of noisy-astrometry quasars alongside the dominant Galactic-dipole stellar population (`D = 0.556 ± 0.094`).

---

## 8. Deliverables & Reproduction Command

- Code: `submission/PC-006489/{healpix_utils,bashir_sims,analyze_dipole,crossmatch_gaia,fetch_sdss_s82,run_full_analysis,make_figures}.py`
- Results & maps: `submission/PC-006489/{analysis_results.json,summary_tables.csv,catwise_derived_maps_nside64.npz}`
- Figures: `submission/PC-006489/figures/{sky_maps_contaminants,color_and_latitude_contamination,dipole_and_significance,sep_stress_and_cl_diagnostics}.png`
- Cached inputs (`.tmp/PC-006489/data/`, kept for independent verification): `cw_s21_masked.npz`, `cw_s21_b20_lite.npz`, `exclude_master_revised.fits`, `gaia_chunks/gaia_chunk_000..027.csv.gz`, `gaia_nearest.npz`, `sdss_s82_spec.csv`, `local_sources_ned_2mrs.csv`, `planck_gnilc_ebv.npz`.

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 submission/PC-006489/run_full_analysis.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 submission/PC-006489/make_figures.py
```
Measured runtime on 1 CPU core: `349.1 s` (`run_full_analysis.py`) + `25 s` (`make_figures.py`).

## References (all opened)
- Bashir, M., Chingangbam, P., & Appleby, S. (2026), *ApJ* (accepted), [arXiv:2511.00822](https://arxiv.org/abs/2511.00822)
- Panwar, M., Jain, P., & Omar, A. (2024), *MNRASL*, `doi:10.1093/mnrasl/slae093`, [arXiv:2405.16853](https://arxiv.org/abs/2405.16853)
- Secrest, N. J. et al. (2021), *ApJL* 908, L51, [arXiv:2009.14826](https://arxiv.org/abs/2009.14826)
- Secrest, N. J. et al. (2022), *ApJL* 937, L31, [arXiv:2206.05624](https://arxiv.org/abs/2206.05624)
- Tiwari, P. et al. (2023), [arXiv:2207.09477](https://arxiv.org/abs/2207.09477)
- von Hausegger, S. et al. (2025/2026), *MNRAS*, [arXiv:2510.23769](https://arxiv.org/abs/2510.23769)
- Oayda, O. T. & Lewis, G. F. (2026), *MNRAS* (accepted), [arXiv:2602.05070](https://arxiv.org/abs/2602.05070)
- Abghari, A. et al. (2024), [arXiv:2405.09762](https://arxiv.org/abs/2405.09762)
- Wang, S. & Chen, X. (2019), *ApJ* 877, 116, [arXiv:1904.04575](https://arxiv.org/abs/1904.04575) (Table 3 extinction coefficients)
- Land-Strykowski, Lewis & Murphy (2025), *MNRAS* 543, 3229 (`doi:10.1093/mnras/staf1621`, MIT catalog repo `github.com/strykowski-lab/dipole-tensions`)

---

## 7. Independent Verification Addendum (`verify-6489`, PASS)

An independent zero-import audit (`verify-6489`, board #52) verified the raw caches (`0` diff pixels on `mask64`, `0` diff on `m_raw`, all 28 Gaia chunks `<= 28,746 << MAXREC=200,000`), Górski+2005 HEALPix & IAU/Hipparcos rotations (`max|dlat|=2.1e-14`), exact per-pixel annulus subtraction (`ast5_net=811.68`, `ggal_net=23,133.33`, `D_clean=14.8144e-3`, `tmpl_joint=14.4684e-3`, `f_req=None`), `32/32` CSV↔JSON agreement, `0` NaN/Inf, Bessel ODE vs FD (`<=2.7e-7`), and Limber cross-check (`0.02%` at `l=25`). Additional nuances documented during audit:
- **MC `extra_C_D` vs forward-generative significance:** The reported MC `S0 = 3.08 / 2.87 / 3.21σ` uses the Gaussianized `extra_C_D` on `|D_clean|` (more conservative than `E[P(|D_null| >= |D_clean|)] = 3.34 / 3.51 / 3.94σ`), whereas a forward-generative amplitude-only check `P(|(1-f)D_null + f_s D_s + f_g D_g| >= |D_base|)` gives `2.09 / 1.22 / 0.35σ` because `D_ggal` lies `~18°` from `D_kin` and `D_bg=1.104` inflates raw amplitude isotropically despite pointing `128°` from `D_excess`.
- **Fixed-`|b|` blending/shadowing & duplicates:** For sources with an `r <= 0.6"` match, the `[1.5", 3.0"]` background density is flat (`[110, 99, 104.5]`, ratio `1.05`) vs rising inward for unmatched sources (`[215, 170.5, 154.6]`, ratio `1.39`), confirming modest blended-star centroid shadowing (`rate_hi/no = 0.456–0.618`); scaling background by `0.725×` shifts `ast5_net` `811.7 -> 898.8` and `D(-ast5_net)` by only `+0.030e-3` (`15.596 -> 15.626e-3`). Only `8` CatWISE sources have two `ast5` pairs `<= 0.6"` (`<1%`).
- **SDSS S82 quality flags & minor rounding/model notes:** `8/14` matched S82 `STAR`s have `zWarning != 0` (`4, 8, 12, 28`, typical for cool stars), whereas all `4` `ast5_06` `QSO`s have `zWarning == 0`; `l=3: 3.22e-5` (rounded `3.23e-5` above) and `l=80: 5.07e-6` (`5.08e-6`); `Bashir25_C3cal` (`2.38× LCDM_RSD`) exceeds `Data - C_SN` at `l=25` (`9.28e-6` vs `3.17e-6`); `lmax_proj=128` vs exact pixel-space `S0` differs by `0.61%` on `diag_std` (`0.018σ`, `4.928σ` vs `4.946σ`).
