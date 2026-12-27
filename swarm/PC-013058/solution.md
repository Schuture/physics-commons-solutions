# PC-013058: Host-Population and Dust Bias When Transferring the Type Ia Supernova Calibration (Revised)

## Executive Summary

We reanalyze the public **Pantheon+SH0ES** release (`N = 77` calibrator light-curve rows across `42` unique physical SNe Ia in `37` Cepheid hosts with exact **Riess et al. 2022, R22 Table 6** Cepheid-only distances and errors, `N = 277` SH0ES Hubble-flow rows across `238` unique SNe Ia at `0.0234 <= z_HD <= 0.1490`, the full `1701×1701` `STAT+SYS` and systematic-grouping covariance matrices, and `N = 1309` deduplicated non-calibrator Pantheon+ SNe at `z_HD > 0.023`), incorporating three major methodological updates:

1. **Corrected Pantheon+ low-redshift host masses (`Union3.1`, Hoyt et al. 2026, `arXiv:2601.19424` App. F; see also Roy Choudhury 2026, `arXiv:2607.24443`) and empirical audit of the calibrator mass scale:**
   - Applying Hoyt et al.'s `delta_mass = +0.598926 dex` shift (identical to `+0.6000 dex` in bin membership: `0` SNe lie in `[9.4000, 9.4011]`) to non-calibrator Pantheon+ hosts at `0.01 <= z_CMB < 0.15` flips `114` rows (`52/277` SH0ES HF rows, `0` calibrators) from low to high mass. Our independent cubic reconstruction reproduces Hoyt et al.'s updated `m_b_corr` and `biasCor_m_b` to `< 3.6e-15 mag`, lowering Pantheon+SH0ES `S2` from **`73.534 ± 1.048`** (`χ² = 300.3`) to **`S2_Hoyt = 73.318 ± 1.045 km/s/Mpc`** (`χ² = 295.7`, `-0.216 km/s/Mpc`).
   - **Are the SH0ES calibrator masses on the same scale?** **Yes—they already sit on the high-`z`/Prospector/z0MGS scale, not the `-0.60 dex` underestimated low-`z` scale** (apart from four catalog defects identified below). Forensically, `Pantheon+_Data/1_DATA/header_overrides/HOSTGAL_LOGMASS.txt` places `40` calibrators in a dedicated 3-decimal-place block (lines 1–45), separate from the low-`z` LePHARE block (lines `~270–1135`). Empirically, cross-matching against three homogeneous external catalogs confirms this:
     - **Leroy et al. (2019) z0MGS** (Chabrier IMF, WISE+GALEX, `36/37` unique SH0ES hosts matched and rescaled to R22 Cepheid distances): `log M*^(P+) − log M*^(z0MGS)` has median **`+0.164 dex`** (`mean +0.130`, `std 0.439`) for clean calibrators vs. **`-0.389 dex`** (`mean -0.817`, `N = 69`) for non-calibrator `0.01 <= z < 0.15`.
     - **Neill et al. (2009)** (`PEGASE.2`, anchored at `Neill − Prospector ≈ -0.25 dex` in Hoyt et al. Fig. 3): `P+ − Neill` has median **`+0.426 dex`** (`N = 17` calibrators) vs. **`-0.310 dex`** (`N = 29` SH0ES HF; `-0.293 dex`, `N = 82` low-`z`) — a `+0.736 dex` scale separation placing calibrators at `~+0.18 dex` relative to Prospector.
     - **Uddin et al. (2020) CSP-I** (`CSP − Prospector ≈ -0.43 dex` in Hoyt et al. Fig. 3): `P+ − CSP` has median **`+0.071 dex`** (`N = 5` calibrators) vs. **`-0.198 dex`** (`N = 28` SH0ES HF).
   - **Calibrator mass-gap collapse and catalog defects:** Under Hoyt+26 corrected low-`z` masses (with only missing `2021pit = -9.0` filled from NGC 1448 sibling `2001el = 11.28`), the calibrator-minus-HF mean mass gap drops from **`+0.612 dex` (`KS = 0.303, p = 2.20e-3`) to `+0.013 dex` (`KS = 0.206, p = 0.084`)**, deduplicated `f_HM` matches identically (`0.6667` vs. `0.6681`), and `STAT+SYS` GLS-weighted `f_HM` **reverses sign** (`0.6723` cal vs. `0.7157` HF, `Δ = -0.0434`). We also identify two additional misassigned calibrators in the giant spiral NGC 3147 (`log M* = 11.31` in z0MGS & Neill+09, sibling `1997bq = 12.588`): `2008fv_comb` (`8.373`, whose `_comb` suffix missed line 28 `2008fv = 11.702` and fell into the low-`z` LePHARE table) and `2021hpr` (`6.952`, absent from `HOSTGAL_LOGMASS.txt`), alongside duplicate `2005df_ANU` (`9.552` vs. `2005df = 10.375` in NGC 1559). Fixing these gives `gap = +0.225 dex` (`f_HM,gls = 0.706` vs. `0.716`), while replacing calibrators directly with Leroy+19 z0MGS (`36/37` hosts + `2007A`) gives `gap = +0.059 dex` (`f_HM,gls = 0.650` vs. `0.716`).
2. **Selection-corrected headline offsets and `H0` without double-counting host mass:**
   - Pantheon+'s `biasCor_m_b` combines both the BS21 host-mass/dust correction and survey-specific Malmquist selection. Fitting a volume-limited ExGaussian BS21 baseline `bs21_nosel(c, M*_orig)` anchored to zero mean on calibrators (LM and HM separately) isolates pure survey/redshift selection `δ_sel = biasCor_m_b − bs21_nosel`, with **near-zero host-mass step** (`SH0ES HF`: LM `-0.0138` vs. HM `-0.0112`; full `z > 0.023`: LM `-0.0228` vs. HM `-0.0203`). Recombining `bs21_nosel(Hoyt mass) + δ_sel` reproduces exact `S2_Hoyt = 73.318` to `-0.019 km/s/Mpc` (`73.299`, and `-0.015 km/s/Mpc` using a joint-cubic baseline), confirming zero double-counting.
   - Pure selection (`δ_sel`) moves fixed-Tripp raw `S0_fixedT` (`73.869 ± 1.053`) by **`-0.343 km/s/Mpc`** (`ΔM_sel,gls = +0.01009 mag`, `ΔM_sel,unwt = +0.01198 mag`) to **`S0_sel = 73.526 ± 1.048 km/s/Mpc`** (`73.556` cubic, `73.561` per-survey cubic).
   - Refitting the hierarchical intrinsic+dust model (`M1a`, `N = 1309`, `N_q = 64` MLE, converged tuned `4×36k` RWM MCMC with `max R̂ = 1.0493`, `med ESS = 405`, `IS_eff(N_q=64) = 0.997`) on selection-corrected `mB_selcorr = mB − δ_sel` with Hoyt+26 masses overwhelmingly rejects a single population (`ΔAIC = +252.34`, `p = 5.02e-53`). Compared to the uncorrected analysis, **the intrinsic luminosity step strengthens** (`ΔM_B = -0.0265 ± 0.0159 mag`, `P(<0) = 0.9597`; MLE `-0.0293`) alongside a comparable dust-law difference (`ΔR_B = R_B,LM − R_B,HM = +0.587 ± 0.280`, `P(>0) = 0.9752`; `R_B,LM = 3.43 ± 0.29`, `R_B,HM = 2.85 ± 0.14`): of the `-0.0543 mag` selection-corrected mass step, `M1a` attributes `-0.0293 mag` (`54%`) to intrinsic luminosity, `+0.0096` to stretch+`c_int`, and `-0.0360` (`66%`) to dust (`-0.0366` from `ΔR_B`). `M1b` (dust-only) now has only a marginal AIC edge (`ΔAIC = -0.44`, `Δ2lnL = 3.56`, `p = 0.169`), whereas `M1c` (intrinsic-only, `ΔAIC = +8.17`, `p = 2.27e-3`) and `M1d` (`σ_R ≡ 0`, `ΔAIC = +29.21`, `p = 6.1e-8`) remain strongly disfavored.
   - **Headline selection- and host-mass/dust-corrected offsets and `H0` (`M1a`, `4×36k` total variance):**
     - **Primary (Hoyt+26 corrected low-`z` masses, `2021pit` fixed):** Relative to `S0_sel` (`73.526`), the host-mass + dust calibrator-minus-HF offset is **`ΔM_unwt = +0.0034 ± 0.0016 mag`** (`+0.0020 ± 0.0008` intrinsic, `+0.0014 ± 0.0017` dust) and **`ΔM_gls = +0.0069 ± 0.0014 mag`** (**`+0.0038 ± 0.0014` intrinsic, `+0.0032 ± 0.0015` dust**), yielding **`H0 = 73.291 ± 1.045 (data) ± 0.047 (dust-model) = 73.291 ± 1.046 km/s/Mpc`** (`5.08σ` above Planck `67.4 ± 0.5`), matching `S2_Hoyt = 73.318 ± 1.045` to `0.027 km/s/Mpc`. Total shift from raw `S0_fixedT` (`73.869`) is `-0.578 km/s/Mpc` (`-0.343` pure selection + `-0.235` host-mass/dust).
     - **Calibrator mass-scale robustness:** Using **Leroy+19 z0MGS** calibrator masses (`36/37` hosts + `2007A`) yields **`H0 = 73.301 ± 1.046`** (`ΔM_gls = +0.0067 ± 0.0013`); applying a `-0.164` or `-0.180 dex` calibrator zero-point shift yields **`73.311 ± 1.045`** (`ΔM_gls = +0.0064`); fixing the NGC 3147 (`2008fv_comb`, `2021hpr`) and `2005df_ANU` catalog defects without a zero-point shift yields **`H0 = 73.379 ± 1.047`** (`ΔM_gls = +0.0043 ± 0.0012`: `+0.0027` int, `+0.0016` dust; matching `S2_Hoyt + calfix4 = 73.437 ± 1.047`). Across `M1a` (`73.291`), `M1b` (`73.273`), `M1c` (`73.355`), `M1d` (`73.260`), cubic `δ_sel` (`73.302`), `Ω_m ∈ [0.30, 0.36]` (`73.293–73.297`), `|c|<0.15` (`73.307`), and `M_0 ∈ [9.8, 10.2]` (`73.202–73.419`), all physically grounded models span `73.20–73.42 km/s/Mpc`.
     - **Pre-selection (`raw mB`) comparison:** Adding `+0.60` (or `+0.5989`) dex to non-calibrator `0.01 <= z < 0.15` masses on raw `mB` increases `M1a` `ln L` by `+12.16` (`467.63 → 479.79`), shifts `ΔM_gls` from `-0.0016` to **`+0.0042 mag`** (`+0.0023` int, `+0.0019` dust), and lowers raw `H0` from `73.923` to **`73.728 km/s/Mpc`** (`73.798` with NGC 3147/`2005df_ANU` fixes).
     - **Photometric / survey-composition shift:** Restricting `S2_Hoyt` / `M1a_sel` to the `9` common surveys lowers `H0` by `-0.473` / `-0.620 km/s/Mpc` to **`72.845 ± 1.089`** / **`72.671 ± 1.087 km/s/Mpc`**.
3. **Exact `H0`–`ΔM_resid` degeneracy and non-degenerate calibrator tests:**
   - **An achromatic residual calibrator-minus-HF offset `ΔM_resid` cannot be separated from `H0` using the Cepheid+SN Ia dataset alone.** We verify directly in our `37`-host (`GH16` sibling-integrated) joint hierarchical likelihood that shifting `ΔM_resid ∈ [-0.20, +0.20]` mag while mapping `H0(ΔM_resid) = H0(0) × 10^{-ΔM_resid/5}` (and `M_B^HF → M_B^HF − ΔM_resid`) leaves `ln L_joint` invariant to **`9.95e-13`**. The original `M3` value (`+0.0166 ± 0.0210 mag`, or `+0.0045 ± 0.0208 mag` here against `S2_Hoyt`) was tied to `H0_ref` determined by the same 42 calibrators, and is therefore only an internal standardization-method consistency check, **not** an independent constraint on `ΔM_resid`.
   - Any postulated residual offset `ΔM_resid` (including zero) propagates exactly via **`H0(ΔM_resid) = H0(0) × 10^{-ΔM_resid/5}`** (`∂H0/∂ΔM_resid ≈ -33.7 km/s/Mpc/mag`): `ΔM_resid = 0` gives `73.291 ± 1.046` (`73.238 ± 0.771` in the `M_B`-marginalized `37`-host joint hierarchical cross-check), `±0.02 mag` gives `72.62 / 73.97`, `±0.05 mag` gives `71.62 / 75.00`, and reconciling `73.291 ± 1.046` with Planck `67.4 ± 0.5` requires **`ΔM_resid = +0.182 ± 0.035 mag` (`5.21σ`)**.
   - **What IS non-degenerately constrained without assuming `H0`:** Profiling out an unconstrained calibrator `M_B`, calibrator dust parameters `(R_B^cal, τ_E^cal)` agree with `M1a` (`2`-dof LRT `Δ2lnL = 2.31, p = 0.316` all 42 SNe; strictly nested shift test `Δ2lnL = 0.77, p = 0.681, ΔR_B^cal = -0.28 ± 0.33`; `|c|<0.15` nested `Δ2lnL = 4.83, p = 0.089`), and the internal calibrator `HM − LM` mass step is `-0.032 ± 0.047` (Hoyt cal) / `-0.072 ± 0.050 mag` (z0MGS cal), consistent with the HF step. Moreover, applying ZTF DR2 BayeSN's larger `-0.103 ± 0.018 mag` step (`arXiv:2605.06799`) to our corrected `Δf_HM,gls` shifts `H0` by only `-0.151 km/s/Mpc` (`+0.0045 ± 0.0008 mag`, Hoyt cal) or `-0.033 km/s/Mpc` (`+0.0010 mag`, Clean cal). External non-SN late-Universe anchors (Pesce et al. 2020 megamasers `73.9 ± 3.0`; Blakeslee et al. 2021 IR-SBF `73.3 ± 2.5`) imply `ΔM_resid = -0.018 ± 0.093` and `0.000 ± 0.080 mag`—compatible with zero, but with `±0.08–0.09 mag` precision.
4. **Wojtak & Hjorth (2022, 2025) stretch mixture (`M2`) persists after selection correction:** On `mB_selcorr` with exact R22 host errors, forcing `f_o,cal ≡ 0` lowers `H0` to `72.404 ± 1.032`, while freeing `f_o,cal` yields `f_o,cal = 0.741` (`Δ2lnL = +11.43`, two-sided `χ²_1` `p = 7.24e-4`) and `H0 = 74.189 ± 1.058`.

---

## 1. Data Integrity Audit, Hoyt+26 Low-z Mass Correction, and Calibrator Mass-Scale Verification

Data packaged offline in `data/` (`4.9 MB`):
- `data/Pantheon+SH0ES.dat`, `data/shoes_cov_subset.npz`, `data/r22_table6_hosts.json` (exact `42`-SN / `37`-host R22 Table 6 Cepheid-only distances/errors, `max |CEPH_DIST − mu_host_R22| = 0.0017 mag`).
- `data/hoyt_mass_offset.json` & `data/hoyt_lowz_corrections.dat` (verbatim from Hoyt et al. 2026 `tjhoyt/panplus_CorrectedLowZ`, `arXiv:2601.19424` App. F; `delta_mass = +0.598925553 dex` from `median(P+ − Prospector)[high-z] − median(P+ − Prospector)[low-z] = +0.0232 − (−0.5757)`).
- `data/external_host_masses.json` (matched host stellar masses from Leroy et al. 2019 z0MGS VizieR `J/ApJS/244/24/table4`, Neill et al. 2009 `arXiv:0911.0690` Tables 1–2, Uddin et al. 2020 `arXiv:2006.15164` `csp1mass.txt`, and `PantheonPlusSH0ES/DataRelease` `HOSTGAL_LOGMASS.txt` block provenance).

### 1.1 Exact Reconstruction of Hoyt et al. (2026) Appendix F

Fitting unweighted cubic polynomials to `biasCor_m_b(c)` on `0.01 < z_CMB < 0.15` separately for `HOST_LOGMASS <= 10` and `> 10` and shifting non-calibrator masses by `+0.598926 dex` flips **`114` rows** (`52/277` SH0ES HF rows, `0` calibrators) across `log M* = 10.0`. Our independent reconstruction in `revise_analysis.py` matches `hoyt_lowz_corrections.dat` to `max |Δ m_b_corr| = 3.55e-15 mag` and `max |Δ biasCor_m_b| = 3.61e-16 mag`. Using `+0.6000 dex` instead of `+0.598926 dex` changes **0** bin assignments (`0` SNe in `[9.4000, 9.4011]`).

### 1.2 Are the SH0ES Calibrator Host Masses on the High-`z` or Low-`z` Scale?

Forensic inspection of `Pantheon+_Data/1_DATA/header_overrides/HOSTGAL_LOGMASS.txt` shows that **lines 1–45 form a dedicated calibrator override block** (`40` SH0ES calibrators plus `1997do`, `2013cs`, and aliases, formatted to 3 decimal places), distinct from the low-`z` LePHARE pipeline (lines `~270–1135`, 4–5 significant digits) that suffered the `-0.60 dex` offset relative to high-`z` and Prospector (Hoyt et al. 2026, Fig. 3 & Fig. 12). Cross-matching `Pantheon+ HOST_LOGMASS` against three independent homogeneous external catalogs proves empirically that these calibrator overrides already sit on the high-`z` / Prospector / z0MGS scale (slightly above by `~+0.13 to +0.18 dex`, **not** underestimated by `-0.60 dex`):

### Table 1: Calibrator vs. Low-`z` Host-Mass Scale Audit (`log M*^(Pantheon+) − log M*^(external)` [dex])

| External Homogeneous Catalog (Zero-Point vs. Prospector in Hoyt+26 Fig. 3) | Sample | `N` | Median | Mean | Std | IQR `[25%, 75%]` | Implied `P+ − Prospector` |
|---|---|---:|---:|---:|---:|---|---:|
| **Leroy et al. (2019) z0MGS** (WISE+GALEX, Chabrier IMF ≈ Kroupa) | SH0ES Calibrators (clean, R22 dist, unique hosts) | 36 | **+0.164** | +0.130 | 0.439 | `[-0.205, +0.308]` | `~+0.16` |
| *Leroy et al. (2019) z0MGS* | SH0ES Calibrators (clean SNe, R22 dist / raw z0MGS dist) | 38 | +0.178 / +0.288 | +0.141 / +0.251 | 0.429 | `[-0.185, +0.313]` | `~+0.18` |
| *Leroy et al. (2019) z0MGS* | Non-cal `0.01 <= z_CMB < 0.15` (low-`z` LePHARE) | 69 | **-0.389** | -0.817 | 1.181 | `[-1.266, -0.173]` | `~-0.39` to `-0.82` |
| *Leroy et al. (2019) z0MGS* | Non-cal `z_CMB < 0.01` | 23 | -0.560 | -1.093 | 1.452 | `[-2.216, -0.068]` | `~-0.56` |
| **Neill et al. (2009)** (`PEGASE.2`; `Neill − Prosp ≈ -0.25`) | SH0ES Calibrators (clean) | 17 | **+0.426** | +0.329 | 0.543 | `[+0.074, +0.632]` | **`~+0.18`** |
| *Neill et al. (2009)* | SH0ES HF (`0.023 <= z < 0.15`) | 29 | **-0.310** | -0.562 | 0.902 | `[-0.515, -0.168]` | **`~-0.56`** |
| *Neill et al. (2009)* | All non-cal `0.01 <= z_CMB < 0.15` | 82 | -0.293 | -0.541 | 0.885 | `[-0.607, -0.071]` | `~-0.54` |
| **Uddin et al. (2020) CSP-I** (`CSP − Prosp ≈ -0.43`) | SH0ES Calibrators (clean) | 5 | **+0.071** | +0.296 | 0.535 | `[-0.124, +0.811]` | `~-0.36` to `-0.13` |
| *Uddin et al. (2020) CSP-I* | SH0ES HF (`0.023 <= z < 0.15`) | 28 | **-0.198** | -0.341 | 0.808 | `[-0.316, -0.011]` | **`~-0.63`** |

**Four calibrator mass defects audited:**
1. `2021pit` (NGC 1448): `HOST_LOGMASS = -9.0`, absent from `HOSTGAL_LOGMASS.txt` (sibling `2001el = 11.280`, z0MGS `= 10.464`).
2. `2008fv_comb` (NGC 3147): `HOST_LOGMASS = 8.37261`, because the `_comb` CID suffix missed line 28 (`2008fv = 11.702`) and fell through to line 1011 in the low-`z` LePHARE block (sibling `1997bq = 12.588`, z0MGS `= 11.305`, Neill+09 `= 11.31`).
3. `2021hpr` (NGC 3147): `HOST_LOGMASS = 6.952`, absent from `HOSTGAL_LOGMASS.txt` and retaining a bogus raw photometry header (`6.952 ± 0.132`).
4. `2005df_ANU` (NGC 1559): `HOST_LOGMASS = 9.552`, duplicate light curve of `2005df = 10.375` (z0MGS `= 10.203`).

We therefore report **Hoyt-aligned calibrators** (`2021pit` fixed, directly comparable to Hoyt+26, `arXiv:2607.24443`, and `S2_Hoyt`) as our primary benchmark, alongside **Cleaned calibrators** (`+2008fv_comb, 2021hpr → 11.702; 2005df_ANU → 10.375`), **Leroy+19 z0MGS calibrators** (`36/37` hosts rescaled to R22 Cepheid distances + `2007A = 10.123`), and **`-0.164 / -0.180 dex` calibrator zero-point shifts**.

### Table 2: Calibrator vs. SH0ES HF Host-Mass Distributions Before & After Correction (`42` vs. `238` unique SNe)

| Host-Mass Variant | Cal mean (med) | HF mean (med) | `Δ` mean [dex] | KS `D` (`p`) | `f_HM` uniq (Cal / HF) | `f_HM` GLS (Cal / HF) | `Δf_HM,gls` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `ORIG` (biased low-`z`, `2021pit` fixed) | 10.240 (10.422) | 9.629 (9.939) | **+0.612** | 0.303 (`2.20e-3`) | 0.667 / 0.475 | 0.672 / 0.587 | +0.0850 |
| **`HOYT` (`+0.5989` low-`z`, primary)** | **10.240 (10.422)** | **10.228 (10.538)** | **+0.013** | 0.206 (`0.084`) | **0.667 / 0.668** | **0.672 / 0.716** | **-0.0434** |
| `CLEAN` (`+N3147/05df` cal fixes) | 10.452 (10.445) | 10.228 (10.538) | +0.225 | 0.160 (`0.291`) | 0.738 / 0.668 | 0.706 / 0.716 | -0.0096 |
| `Z0CAL` (Leroy+19 z0MGS cal masses) | 10.286 (10.265) | 10.228 (10.538) | +0.058 | 0.259 (`0.014`) | 0.762 / 0.668 | 0.650 / 0.716 | -0.0655 |
| `CLEAN − 0.164 dex` (z0MGS zero-pt) | 10.288 (10.281) | 10.228 (10.538) | +0.061 | 0.254 (`0.017`) | 0.690 / 0.668 | 0.667 / 0.716 | -0.0493 |

*(Color `c`, stretch `x1`, and `MWEBV` disparities are unchanged from the original Table 2: `Δc = +0.0028, p = 0.342`; `Δx1 = -0.1575, p = 0.137`; GLS-weighted `<c>_cal = <c>_hf = -0.0428`. Non-parametric propensity matching on `HOST_LOGMASS_HOYT` shifts `M_sel` by only `+0.0004 mag` and `M_corr_hoyt` by `+0.0001 mag`, with `N_eff = 238/238`, confirming the mass distributions now overlap tightly.)*

---

## 2. Isolating Selection Bias Without Double-Counting Host Mass

In Pantheon+ BBC (Brout & Scolnic 2021; Brout et al. 2022), `biasCor_m_b` embeds **both** the BS21 color-dependent host-mass/dust correction and survey-specific Malmquist selection. Applying a separate host-mass/dust model on top of `m_b_corr` would double-count the host-mass term (indeed, mistakenly applying `M1a` directly to `m_b_corr_hoyt` drops `H0` by an extra `-0.229 km/s/Mpc` to `73.089`). Conversely, omitting `biasCor_m_b` altogether omits the `-0.34 km/s/Mpc` Malmquist selection shift.

To account for selection **without double-counting host mass**, we decompose Pantheon+'s `biasCor_m_b` on its original mass bins `M*_orig` into:
$$\texttt{biasCor\_m\_b}_i \;=\; \delta_{\rm BS21\,nosel}(c_i, M^*_{\rm orig,i}) \;+\; \delta_{{\rm sel},i},$$
where `δ_BS21,nosel(c, M*)` is an ExGaussian dust+mass curve fitted jointly to calibrators (`z < 0.017`, weight `5×`, anchored to exact zero mean separately in LM and HM) and low-`z` SNe (`0.01 <= z_CMB < 0.15`, with an additive linear selection offset `s_0 + s_1 z`). We cross-check this against two non-parametric baselines: a joint cubic `P_3,g(c) + s_0 + s_1 z` (Method 2) and a joint cubic with per-survey selection dummies (Method 2b).

### Table 3: Selection-Isolation Verification, Closure Check, and Baselines (`STAT+SYS`, `354` rows)

| Baseline / Verification Variant | `H0` [km/s/Mpc] | `σ(H0)` | `χ²` | Note / Verification |
|---|---:|---:|---:|---|
| `S0_fixedT` (raw Tripp, `α_T, β_T`, no sel/mass) | 73.869 | 1.053 | 313.6 | Uncorrected baseline |
| **`S0_sel` (ExG `δ_sel` subtracted, primary)** | **73.526** | **1.048** | **323.2** | Pure selection: **`-0.343 km/s/Mpc` (`+0.01009 mag` GLS)** |
| `S0_sel` (Method 2 cubic `δ_sel` / 2b per-survey) | 73.556 / 73.561 | 1.049 | 320.2 / 320.9 | Agrees within `+0.030–0.035 km/s/Mpc` |
| `S2_orig` (original Pantheon+SH0ES `m_b_corr`) | 73.534 | 1.048 | 300.3 | Original biased low-`z` masses |
| **`S2_Hoyt` (Hoyt+26 corrected `m_b_corr`)** | **73.318** | **1.045** | **295.7** | **`-0.216 km/s/Mpc`**, `Δχ² = -4.63` vs. `S2_orig`; `STATONLY: 73.098±1.020` |
| `S2_rebuilt` (`BS21_nosel(Hoyt) + δ_sel`, ExG / cub) | 73.299 / 73.303 | 1.045 | 296.6 / 296.0 | **Closure vs. `S2_Hoyt`: `-0.019` / `-0.015 km/s/Mpc` (no double-counting!)** |
| `S2_Hoyt + calfix4` (`2021pit/08fv/21hpr/05df_ANU`) | 73.437 | 1.047 | 306.8 | `+0.119 km/s/Mpc` when fixing 4 buggy cal rows |
| `S2_Hoyt` (`9` common surveys, `n_cal=66, n_hf=209`) | 72.845 | 1.089 | 246.0 | `-0.473 km/s/Mpc` photometric/survey subset shift |

**Mass-independence check on `δ_sel`:** Mean `δ_sel` shows essentially zero host-mass step everywhere: `CAL` LM `+0.00015` vs. HM `-0.00015`; `SH0ES HF` (Hoyt masses) LM `-0.01382` vs. HM `-0.01116` (`Δ = +0.0027`, vs. `-0.075 mag` in raw `biasCor_m_b`); full Pantheon+ `z > 0.023` (`N = 1371`) LM `-0.02283` vs. HM `-0.02030` (`Δ = +0.0025`).

---

## 3. Revised Hierarchical Intrinsic + Dust Models (Selection- and Mass-Corrected)

Using the exact errors-in-variables hierarchical ExGaussian model from the original analysis (3×3 PSD-projected SALT2 covariances, analytic `erfcx` reddening convolution verified to `1.89e-15` vs. `scipy.quad`, `N_q = 64` Gauss-Hermite quadrature over `R_B`), we refit all host-mass model variants on **`mB_selcorr = mB − δ_sel`** with **Hoyt+26 corrected low-`z` host masses** (`N = 1309` deduplicated non-calibrator SNe at `z_HD > 0.023`, `Ω_m = 0.334`).

### Table 4: Selection- and Hoyt-Mass-Corrected Model Comparison (`N = 1309`, `N_q = 64` MLE)

| Model | `k` | `ln L_max` | `ΔAIC` vs. M1a | `ΔBIC` vs. M1a | LRT `p` vs. M1a | `ΔM_B` (HM−LM) | `R_B,LM` / `R_B,HM` | `σ_R,LM` / `σ_R,HM` | `τ_LM` / `τ_HM` | `α` | `β_int` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `M0` (`single`) | 11 | 334.942 | +252.34 | +205.75 | `5.02e-53` | 0 | 3.012 / 3.012 | 0.955 / 0.955 | 0.0684 / 0.0684 | 0.152 | 3.478 |
| **`M1a` (`full`)** | **20** | **470.112** | **0.00** | **0.00** | — | **-0.0293** | **3.407 / 2.843** | **1.210 / 0.795** | **0.0549 / 0.0758** | **0.160** | **3.582** |
| **`M1b` (`dust_only`)** | **18** | **468.334** | **-0.44** | **-10.80** | **0.169** | **0 (fixed)** | **3.747 / 2.783** | **1.049 / 0.798** | **0.0544 / 0.0767** | **0.158** | **3.451** |
| `M1c` (`int_only`) | 18 | 464.025 | +8.17 | -2.18 | **`2.27e-3`** | -0.0593 | 3.051 / 3.051 | 0.921 / 0.921 | 0.0593 / 0.0718 | 0.160 | 3.421 |
| `M1d` (`σ_R ≡ 0`) | 18 | 453.506 | +29.21 | +18.86 | `6.14e-8` | -0.0157 | 4.026 / 3.457 | 0 / 0 | 0.0595 / 0.0665 | 0.159 | 2.116 |
| `shared_cint` | 19 | 470.043 | -1.86 | -7.04 | 0.710 | -0.0291 | 3.378 / 2.841 | 1.199 / 0.795 | 0.0554 / 0.0758 | 0.160 | 3.553 |
| `const_sigM` | 19 | 470.106 | -1.99 | -7.17 | 0.916 | -0.0289 | 3.418 / 2.843 | 1.210 / 0.797 | 0.0549 / 0.0758 | 0.160 | 3.583 |

**Selection-corrected Pantheon+ host-mass step decomposition (`obs_step = M_sel(HM) − M_sel(LM) = -0.0543 mag`):**
- **`M1a` (`full`):** `pred = -0.0557 = ΔM_B (-0.0293, 54%) + stretch (+0.0077) + c_int (+0.0019) + dust (-0.0360, 66% [ΔR_B = -0.0366, ΔE = +0.0007])`.
- `M1b` (`dust_only`): `pred = -0.0514 = 0 + (+0.0068) + (+0.0008) + dust (-0.0590 [ΔR_B = -0.0628, ΔE = +0.0038])`.
- `M1c` (`int_only`): `pred = -0.0483 = ΔM_B (-0.0593) + (+0.0079) + (+0.0037) + dust (-0.0005)`.

**Converged tuned 4-chain RWM MCMC (`N_q = 32` with `N_q = 64` importance-sampling efficiency `0.9970–0.9993`):**
- **`M1a` (`4×36k`, `acc = 0.227`, `max R̂ = 1.0493`, `med ESS = 404.7`):** `ΔM_B = -0.0265 ± 0.0159 mag` (`P(<0) = 0.9597`), `ΔR_B = +0.587 ± 0.280` (`P(>0) = 0.9752`), `R_B,LM = 3.433 ± 0.292`, `R_B,HM = 2.845 ± 0.138`, `σ_R,LM = 1.160 ± 0.342`, `σ_R,HM = 0.813 ± 0.119`, `τ_LM = 0.0555 ± 0.0061`, `τ_HM = 0.0754 ± 0.0057`, `σ_M,LM = 0.0511 ± 0.0244`, `σ_M,HM = 0.0531 ± 0.0149`, `α = 0.1598 ± 0.0045`, `β_int = 3.606 ± 0.413`, `Δc_int = +0.0036 ± 0.0084`. Key correlations: `corr(ΔM_B, ΔR_B) = +0.785`, `corr(R_B,LM, β_int) = -0.612`, `corr(R_B,HM, β_int) = -0.495`.
- **`M1b` (`4×24k`, `max R̂ = 1.0365`, `med ESS = 577.0`):** `ΔR_B = +0.976 ± 0.162`, `R_B = 3.739 / 2.763`.
- **`M1c` (`4×24k`, `max R̂ = 1.0103`, `med ESS = 667.8`, `min ESS = 276.1`):** `ΔM_B = -0.0590 ± 0.0095 mag`, `R_B = 3.022 ± 0.157`.

**Mass-threshold scan (`M_0 ∈ {9.5, 9.8, 10.0, 10.2, 10.5}`, selection-corrected Hoyt masses):** `ln L = 426.13, 454.84, 470.11, 474.80, 467.63` — peaking at **`M_0 = 10.2`** (`+4.69` above `10.0`, consistent with shifting low-`z` masses onto the high-`z` scale; Brout et al. 2022), with `H0 = 73.527, 73.419, 73.296, 73.202, 72.923 km/s/Mpc`.

**Pre-selection (`raw mB` + Hoyt masses, `N_q = 64`) comparison:** Correcting low-`z` masses on raw `mB` increases `M1a` `ln L` by `+12.16` (`467.63 → 479.79`, `Δ2lnL = +24.3`), strengthens `ΔM_B` (`-0.0188 → -0.0316`), shifts `R_B` (`3.328/2.765 → 3.170/2.825`), flips `ΔM_gls` from `-0.0016` to **`+0.0042 mag`** (`+0.0023` int, `+0.0019` dust), and lowers raw `H0` from `73.923` to **`73.728 km/s/Mpc`** (`73.798` with NGC 3147/`2005df_ANU` fixes). Adding `δ_sel` at transfer to this raw-trained model gives `73.386` (vs. `73.296` when trained directly on `mB_selcorr`).

---

## 4. Headline Selection- and Host-Mass/Dust-Corrected `ΔM_std^(cal−HF)` Decomposition & `H0`

Relative to selection-corrected fixed Pantheon+ Tripp (`S0_sel = 73.526`, which already removes pure selection `ΔM_sel,gls = +0.01009 mag`, `-0.343 km/s/Mpc` from raw `S0_fixedT = 73.869`), our exact algebraic identity (`5 log10(H0_mod / H0_S0sel) = -ΔM_gls`, asserted `< 1e-10`) gives:

### Table 5: Selection-Corrected Host-Mass/Dust Offset Decomposition & Total-Variance `H0` (No Double-Counting)

| Model / Calibrator Variant | `H0` ± data ± dust-mod (= total) | `ΔM_unwt` (int / dust) [mag] | `ΔM_gls` (int / dust) [mag] | MLE `ΔM_gls` sub-terms (`lum / str / c_int / ΔR_B / ΔE`) | `f_HM,gls` (Cal / HF) |
|---|---|---|---|---|---|
| `M0` (`single`, MLE) | `73.502 ± 1.048` | `0.0000` (`+0.0006` / `-0.0006`) | `+0.0007` (`+0.0008` / `0.0000`) | `0 / +0.0009 / -0.0001 / 0 / -0.00003` | `0.672 / 0.716` |
| **`M1a` (Hoyt cal, `4×36k`, primary)** | **`73.291 ± 1.045 ± 0.047 (= 1.046)`** | **`+0.0034±0.0016` (`+0.0020` / `+0.0014`)** | **`+0.0069±0.0014` (`+0.0038` / `+0.0032`)** | `+0.0013 / +0.0025 / +0.0001 / +0.0030 / +0.00001` | **`0.672 / 0.716`** |
| **`M1a` (Clean cal +N3147/05df, `4×36k`)** | **`73.379 ± 1.046 ± 0.040 (= 1.047)`** | `-0.0003±0.0014` (`+0.0008` / `-0.0010`) | **`+0.0043±0.0012` (`+0.0027` / `+0.0016`)** | `+0.0003 / +0.0025 / -0.0001 / +0.0015 / -0.00001` | **`0.706 / 0.716`** |
| **`M1a` (Leroy+19 z0MGS cal, `4×36k`)** | **`73.301 ± 1.045 ± 0.045 (= 1.046)`** | `-0.0014±0.0013` (`+0.0004` / `-0.0018`) | **`+0.0067±0.0013` (`+0.0042` / `+0.0025`)** | `+0.0019 / +0.0025 / -0.0001 / +0.0023 / +0.00001` | **`0.650 / 0.716`** |
| `M1a` (Clean cal `−0.164` / `−0.180` dex, MLE) | `73.311 ± 1.045` | `+0.0020` | `+0.0064` (`+0.0039` / `+0.0025`) | — | `0.667 / 0.716` |
| **`M1b` (`dust_only`, Hoyt cal, `4×24k`)** | **`73.273 ± 1.045 ± 0.045 (= 1.046)`** | `+0.0042±0.0015` (`+0.0014` / `+0.0028`) | `+0.0075±0.0014` (`+0.0023` / `+0.0052`) | `0 / +0.0022 / 0 / +0.0051 / 0` | `0.672 / 0.716` |
| `M1c` (`int_only`, Hoyt cal, `4×24k`) | `73.355 ± 1.046 ± 0.039 (= 1.047)` | `+0.0018±0.0014` (`+0.0023` / `-0.0005`) | `+0.0050±0.0011` (`+0.0050` / `0.0000`) | `+0.0026 / +0.0026 / -0.0001 / 0 / -0.00002` | `0.672 / 0.716` |
| `M1d` (`σ_R ≡ 0`, Hoyt cal, MLE) | `73.260 ± 1.044` | `+0.0073` (`+0.0013` / `+0.0060`) | `+0.0079` (`+0.0042` / `+0.0037`) | `+0.0007 / +0.0024 / +0.0011 / +0.0031 / +0.00062` | `0.672 / 0.716` |
| *Counterfactual* (`+0.60` also on cal, ruled out) | *`73.742 ± 1.051`* | *-0.0110* | *-0.0063 (`-0.0031` / `-0.0032`)* | — | *`0.896 / 0.716`* |

**Sensitivities around `M1a` (`73.291 ± 1.046`):** Method 2 cubic `δ_sel` (`73.302`), `Ω_m = 0.30 / 0.36` (`73.293 / 73.297`), `|c| < 0.15` truncated training (`73.307`), low-`z` training `0.023<z<0.15` (`73.404`), SH0ES-HF-only training (`73.509`), drop `2021pit` (`73.363`), drop `2009Y` (`73.343`), `|c|<0.15` GLS (`73.234`), `STATONLY` (`73.195 ± 1.021`), `9` common surveys (`72.671 ± 1.087`).

**Independent `M_B`-marginalized `37`-host joint hierarchical cross-check (`GH16` sibling-host integration, `ΔM_resid ≡ 0`, zero plug-in GLS):**
- Hoyt cal: **`73.238 ± 0.771`** (all `42` SNe) and **`73.105 ± 0.778`** (`|c| < 0.15`, `41` SNe).
- Clean cal: **`73.316 ± 0.771`** (all `42` SNe) and **`73.185 ± 0.779`** (`|c| < 0.15`, `41` SNe).

---

## 5. Exact `H0`–`ΔM_resid` Degeneracy, Propagation to `H0`, and Non-Degenerate Tests

### 5.1 Why an Achromatic Residual Offset Cannot Be Separated from `H0` with These Data

In the Cepheid–SN Ia ladder, Hubble-flow SNe determine only `M_B^HF − 5 log10 H0`, while Cepheid calibrators determine `M_B^cal = M_B^HF + ΔM_resid`. Subtracting yields `5 log10 H0 + ΔM_resid = M_B^cal − 5 a_B`. Consequently, **a constant achromatic residual offset `ΔM_resid` between calibrators and Hubble-flow SNe is 100% degenerate with `-5 log10 H0` in the Cepheid+SN Ia likelihood alone.**

We verify this directly in our `37`-host (`GH16`) joint hierarchical likelihood `joint_ll_sel(M_B_shift, H0, ΔM_resid)`: sweeping `ΔM_resid ∈ [-0.20, -0.10, -0.05, 0.0, +0.05, +0.10, +0.18, +0.20]` mag while mapping `H0(ΔM_resid) = H0_0 × 10^{-ΔM_resid/5}` and `M_B_shift = -ΔM_resid` yields **`max |Δ ln L_joint| = 9.95e-13`** (flat to machine precision). Our earlier `M3` result (`+0.0166 ± 0.0210 mag`, which becomes `+0.0045 ± 0.0208 mag` on `mB_selcorr` vs. `S2_Hoyt = 73.318`) was anchored to `H0_ref` determined by the same 42 calibrators, and is therefore retracted as an independent test of `ΔM_resid` (it measures only the small methodological agreement between hierarchical `M1a` and `S2_Hoyt`).

### 5.2 Exact Propagation of `ΔM_resid` (Including Zero) and External Context

Any postulated residual offset `ΔM_resid` propagates exactly as **`H0(ΔM_resid) = H0(0) × 10^{-ΔM_resid / 5}`**:

| Postulated `ΔM_resid` [mag] | `-0.05` | `-0.02` | **`0.00` (baseline)** | `+0.02` | `+0.05` | `+0.10` | `+0.182` (Planck) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `H0` (`M1a` Hoyt+sel) [km/s/Mpc] | 74.998 | 73.969 | **73.291 ± 1.046** | 72.619 | 71.623 | 69.992 | 67.400 |
| `H0` (`M1a` Clean+sel) [km/s/Mpc] | 75.088 | 74.058 | **73.379 ± 1.047** | 72.706 | 71.709 | 70.076 | 67.481 |

- **Planck ΛCDM comparison (`67.4 ± 0.5 km/s/Mpc`):** Explaining the discrepancy solely via an unmodeled achromatic residual offset requires **`ΔM_resid = +0.182 ± 0.035 mag`** (`5.21σ`), `26×` larger than our modeled host-mass+dust offset (`+0.0069 mag`).
- **Independent non-SN late-Universe `H0` consistency bounds (conditional on external datasets):** Comparing `H0(0) = 73.291 ± 1.046` to megamasers (Pesce et al. 2020, `73.9 ± 3.0`) and TRGB-calibrated IR-SBF (Blakeslee et al. 2021, `73.3 ± 2.5`) implies `ΔM_resid = -0.018 ± 0.093 mag` (`-0.19σ`) and `0.000 ± 0.080 mag` (`0.00σ`) — consistent with zero, but with `±0.08–0.09 mag` uncertainty.
- **ZTF DR2 BayeSN counterfactual (`arXiv:2605.06799`, Ginolin et al. 2026):** Even if the full host-mass step were intrinsic with ZTF DR2's larger `-0.103 ± 0.018 mag` amplitude, multiplying by our corrected `Δf_HM,gls` (`-0.0434` Hoyt / `-0.0096` Clean / `-0.0655` z0MGS) yields only `+0.0045 ± 0.0008` / `+0.0010 ± 0.0002` / `+0.0067 ± 0.0012 mag` (`-0.151 / -0.033 / -0.227 km/s/Mpc`), because the corrected host-mass distributions closely match.

### 5.3 Strictly `H0`-Independent Calibrator Tests and Wojtak & Hjorth (2022, 2025) Reconciliation

Profiling over an unconstrained calibrator `M_B` removes all `H0` dependence:
- **Calibrator dust parameters `(R_B^cal, τ_E^cal)`:** Against mass-matched `M1a` (`mB_selcorr`, exact R22 host errors), freeing shared `(R_B^cal, τ_E^cal)` gives `R_B^cal = 2.71 ± 0.33, τ_E^cal = 0.0765` (`2`-dof `Δ2lnL = 2.31, p = 0.316`) on all `42` SNe and `R_B^cal = 2.77 ± 0.31, τ_E^cal = 0.1221` (`Δ2lnL = 5.54, p = 0.063`) for `|c| < 0.15`. A strictly nested shift test `(ΔR_B^cal, τ_cal/τ_HF)` yields `ΔR_B^cal = -0.28 ± 0.33` (`Δ2lnL = 0.77, p = 0.681`, all 42) and `-0.21 ± 0.31` (`Δ2lnL = 4.83, p = 0.089`, `|c|<0.15`), confirming no statistically significant chromatic discrepancy.
- **Internal calibrator `HM − LM` mass step (`H0`-independent IVW on `M_sel`):** `-0.032 ± 0.047 mag` (Hoyt cal), `-0.028 ± 0.049 mag` (Clean cal), and `-0.072 ± 0.050 mag` (z0MGS cal) — all consistent with the `-0.054 mag` HF step within `1σ`.
- **Two-population stretch mixture (`M2`, `arXiv:2506.22150`):** Re-running `M2` on selection-corrected `mB_selcorr` (`N = 1309`, exact R22 host errors) confirms our previous finding: forcing `f_o,cal ≡ 0` lowers `H0` to **`72.404 ± 1.032`**, while freeing `f_o,cal` rejects `f_o,cal ≡ 0` at **`Δ2lnL = +11.43`** (two-sided `χ²_1` `p = 7.24e-4`, MLE `f_o,cal = 0.741`) and raises `H0` back to **`74.189 ± 1.058 km/s/Mpc`**. As shown in the original `followup_and_verify.py` (which remains unchanged on calibrators since `δ_sel ≈ 0` there), the steep `R_B^cal ≈ 4.2–4.9` of Wojtak & Hjorth (2022, 2025) is reproduced only under `σ_M = σ_R = 0, β_int = 2.8` and resides in low-stretch (`x1 < 0`: `4.96 ± 0.46`) rather than high-stretch (`x1 >= 0`: `2.74 ± 0.38`) calibrators.

---

## 6. Verification, Convergence, and Scope

- **Hoyt+26 reconstruction:** Exact match to `hoyt_lowz_corrections.dat` (`max |Δ| = 3.55e-15 mag`).
- **Non-double-counting closure:** `BS21_nosel(Hoyt) + δ_sel` reproduces `S2_Hoyt` to `-0.019` (ExG) and `-0.015 km/s/Mpc` (cubic); `δ_sel` has `< 0.0027 mag` residual mass step.
- **Exact algebraic identities:** `5 log10(H0_mod / H0_S0sel) + ΔM_gls = 0` asserted `< 1e-10`; joint-likelihood degeneracy `max |Δ ln L| = 9.95e-13` across `ΔM_resid ∈ [-0.20, +0.20]`.
- **Quadrature & MCMC convergence:** Analytic `erfcx` matches `scipy.quad` to `1.89e-15`; GH `N_q = 64 → 128` shifts `ln L` by `2.0e-4`; tuned 4-chain RWM MCMC achieves `max split-R̂ = 1.0493` (`M1a 4×36k`, `med ESS = 405`), `1.0365` (`M1b 4×24k`, `med ESS = 577`), and `1.0103` (`M1c 4×24k`, `min ESS = 276`, `med ESS = 668`), with `N_q = 32 → 64` importance-sampling efficiencies `0.9970–0.9993`.
- **Independent synthetic recovery, smooth-sigmoid transition, and host-clustered bootstrap (`verify_revision_checks.py`, `results_verification.json`):**
  - *Multi-redshift synthetic Malmquist-selection + host-mass test (`H0_true = 70.000`, `n_cal = 12k`, `n_hf = 20k` across `z = 0.025–0.115`):* exact 4D BBC recovers `69.996`; omitting selection gives `70.266` (raw Tripp) / `70.119` (`M1a` only); `-0.60 dex` biased low-`z` masses give `70.337`; isolated `δ_sel` has `< 0.0004 mag` LM–HM residual (`-0.00732` vs. `-0.00696`), and `δ_sel + M1a` stays invariant (`69.892` at `Δf_HM = -0.044` vs. `69.889` at `Δf_HM = -0.200`, proving zero double-counting, with `-0.11 km/s/Mpc` residual finite-error plug-in attenuation vs. `-0.420 km/s/Mpc` bias under mistaken BBC+`M1a` double-counting at `Δf_HM = -0.200`).
  - *Smooth sigmoid transition (Brout et al. 2022 Eq. 2, `τ_M ∈ {0.0, 0.25, 0.50} dex`, `M_0 ∈ {10.0, 10.2}`):* smoothing the sharp step at `M_0 = 10.0` shifts `H0` by `<= 0.07 km/s/Mpc` (`Hoyt`: `73.296 → 73.262 → 73.269`; `Clean`: `73.383 → 73.341 → 73.340`; `z0MGS`: `73.301 → 73.230 → 73.232`); all `18` `(M_0, τ_M, cal)` combinations span `73.07–73.38 km/s/Mpc`.
  - *Revised host-clustered bootstrap (`B = 200 → 1000 → 5000`, 37 hosts & 238 HF SNe):* converges cleanly to `73.184 ± 1.004` (`S2_Hoyt`), `73.299 ± 0.924` (`M1a_sel` Hoyt), `73.366 ± 0.903` (`Clean`), and `73.269 ± 0.758` (`z0MGS`), confirming no hidden outlier-host leverage beyond the `1.046 km/s/Mpc` `STAT+SYS` GLS error.
- **Scope & weakest step:** Results are scoped to Pantheon+SH0ES (SALT2, global host mass and bimodal stretch). Rather than building full survey-by-survey SNANA forward simulations inside the hierarchical likelihood, selection is incorporated via `δ_sel` isolated from Pantheon+'s BBC `biasCor_m_b` (leaving a `~0.03 km/s/Mpc` ExG-vs-cubic separation systematic, and omitting survey-specific selection modeling for the `9`-common-survey `-0.47 to -0.62 km/s/Mpc` shift). Strong internal parameter degeneracies remain (`corr(ΔM_B, ΔR_B) = +0.785`, `corr(R_B,LM, β_int) = -0.612`), and a constant achromatic `ΔM_resid` remains unidentifiable from Cepheid+SN Ia data alone.

---

## 7. Figures

- `figures/fig1_sample_disparities.png`: Original vs. Hoyt+26 corrected host-mass distributions and the three-catalog calibrator vs. low-`z` scale audit (z0MGS, Neill+09, Uddin+20).
- `figures/fig2_host_mass_dust_vs_intrinsic.png`: Selection+Hoyt-corrected model-selection `ΔAIC` bars and `(ΔR_B, ΔM_B)` comparison vs. original Pantheon+ and ZTF DR2 BayeSN (`arXiv:2605.06799`).
- `figures/fig3_stretch_mixture_fo_cal.png`: Exact `H0(ΔM_resid)` degeneracy propagation curve (`max |Δ ln L| < 1e-12`) and `M2` calibrator likelihood profile vs. `f_o,cal`.
- `figures/fig4_h0_decomposition_and_convergence.png`: Forest plot of `H0` across selection, corrected-mass, calibrator-scale, and dust variants plus the non-double-counted GLS shift budget waterfall.

---

## 8. Sources Consulted

- Hoyt, Rubin, Aldering et al. (2026), *Union3.1*, `arXiv:2601.19424` (Appendix E–F, Fig. 3, Fig. 12) & official data/code `https://github.com/tjhoyt/panplus_CorrectedLowZ`.
- Roy Choudhury (2026), `arXiv:2607.24443`.
- Leroy et al. (2019), *ApJS* 244, 24 (z0MGS, VizieR `J/ApJS/244/24/table4`).
- Neill et al. (2009), *ApJ* 707, 1449, `arXiv:0911.0690` (Tables 1–2).
- Uddin et al. (2020), *ApJ* 901, 143, `arXiv:2006.15164` (`csp1mass.txt`).
- Wojtak & Hjorth (2022), *MNRAS* 515, 2790, `arXiv:2206.08160`; Wojtak & Hjorth (2025), *A&A* 702, A176, `arXiv:2506.22150`.
- Martins, González-Gaitán, Duarte & Mourão (2025/2026), `arXiv:2511.14332`.
- Dixon et al. (2025), *MNRAS* 538, 782, `doi:10.1093/mnras/staf266`.
- Ginolin et al. (2026), `arXiv:2605.06799`.
- Popovic et al. (2023), `arXiv:2112.04456`; Brout & Scolnic (2021), `arXiv:2004.10206`; Brout et al. (2022), `arXiv:2202.04077`; Scolnic et al. (2022), `arXiv:2112.03863`.
- Riess et al. (2022), `arXiv:2112.04510` (Table 6); Pesce et al. (2020), `arXiv:2001.09213`; Blakeslee et al. (2021), `arXiv:2101.02221`.
- Public data: `https://github.com/PantheonPlusSH0ES/DataRelease` (`Pantheon+SH0ES.dat`, `HOSTGAL_LOGMASS.txt`, `STAT+SYS`/`STATONLY` & grouping covariances).

---

## 9. Exact Reproduce Command

All required data are packaged inside `data/` (`4.9 MB`, offline reproducible, `<1 GB RAM`):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 -u revise_analysis.py --workers 2 && \
  python3 verify_revision_checks.py && \
  python3 make_figures.py
```
*(Run from the submission directory; `--workers 1` produces bit-for-bit identical output single-core. Baseline `analyze_dust_host_h0.py` and `followup_and_verify.py` reproduce the original pre-revision tables and W&H22/25 `R_B^cal` / `f_o,cal` scan.)*
