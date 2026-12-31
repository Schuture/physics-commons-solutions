# PC-013058: Host-Population and Dust Bias When Transferring the Type Ia Supernova Calibration (Revised)

## Executive Summary

We reanalyze the public **Pantheon+SH0ES** release (`N = 77` calibrator light-curve rows across `42` unique physical SNe Ia in `37` Cepheid hosts with exact **Riess et al. 2022, R22 Table 6** Cepheid-only distances and errors, `N = 277` SH0ES Hubble-flow rows across `238` unique SNe Ia at `0.0234 <= z_HD <= 0.1490`, the full `1701×1701` `STAT+SYS` and systematic-grouping covariance matrices, and `N = 1309` deduplicated non-calibrator Pantheon+ SNe at `z_HD > 0.023`). Incorporating the **Union3.1 / Hoyt et al. (2026)** low-redshift host-mass correction, a baseline-explicit selection separation, symmetric downward and upward calibrator mass-scale propagation, and non-degenerate residual-offset checks, our findings are:

1. **Corrected Pantheon+ low-redshift host masses (`Union3.1`, Hoyt et al. 2026, `arXiv:2601.19424` App. F; Roy Choudhury 2026, `arXiv:2607.24443`) and qualified calibrator mass-scale conclusion:**
   - Applying Hoyt et al.'s `delta_mass = +0.598926 dex` shift (identical to `+0.6000 dex` in bin membership: `0` SNe lie in `[9.4000, 9.4011]`) to non-calibrator Pantheon+ hosts at `0.01 <= z_CMB < 0.15` flips `114` rows (`52/277` SH0ES HF rows, `0` calibrators) from low to high mass. Our independent cubic reconstruction reproduces Hoyt et al.'s updated `m_b_corr` and `biasCor_m_b` to `< 3.6e-15 mag`, lowering Pantheon+SH0ES `S2` from **`73.534 ± 1.048`** (`χ² = 300.3`) to **`S2_Hoyt = 73.318 ± 1.045 km/s/Mpc`** (`χ² = 295.6`, `-0.216 km/s/Mpc`).
   - **Calibrator mass scale (restated):** Forensically, `Pantheon+_Data/1_DATA/header_overrides/HOSTGAL_LOGMASS.txt` places `40` SH0ES calibrators in a dedicated 3-decimal-place block (lines 1–45), separate from the low-`z` LePHARE pipeline (lines `~270–1135`). Empirically, cross-matching against three homogeneous external catalogs shows that Pantheon+ calibrator overrides sit systematically **higher** than Pantheon+ non-calibrator low-`z` (`0.01 <= z < 0.15`) hosts in every catalog (`+0.553 dex` in Leroy et al. 2019 z0MGS, `+0.736 dex` in Neill et al. 2009, `+0.269 dex` median / `+0.637 dex` mean in Uddin et al. 2020 CSP-I), ruling out the full `-0.60 dex` low-`z` LePHARE underestimate on calibrators (apart from four defective entries audited in Section 1.2). **However, these indirect comparisons do not prove that calibrator masses sit at zero offset on the Union3.1/Prospector scale:** translating each catalog onto Prospector spans **`-0.36` to `+0.18 dex`** for `log M*^(P+) − log M*^(Prospector)`:
     - **Leroy et al. (2019) z0MGS** (`36/37` unique clean calibrator hosts at R22 distances): `P+ − z0MGS = +0.164 ± 0.078 dex` median (`+0.130 ± 0.073` mean) vs. `-0.389 ± 0.067` (`N = 69`) at low-`z`. Cross-calibrating `z0MGS` to Prospector via both the low-`z` overlap (`-0.576 − (−0.389) = -0.187 dex`) and `z0MGS − Neill+09 = +0.050 dex` (`N = 42`, `+0.050 − 0.25 = -0.200 dex`) places `z0MGS` `~0.19–0.20 dex` below Prospector (consistent with Leja et al. 2019), implying CAL `P+ − Prospector ≈ -0.02 dex` median.
     - **Neill et al. (2009)** (`PEGASE.2`; `Neill − Prospector ≈ -0.25` in Hoyt+26 Fig. 3): `P+ − Neill = +0.426 ± 0.165` median (`+0.329 ± 0.132` mean, `N = 17`) vs. `-0.310 ± 0.075` (`N = 29` SH0ES HF), implying CAL `P+ − Prospector ≈ +0.18 dex` median (`+0.08` mean).
     - **Uddin et al. (2020) CSP-I** (`CSP − Prospector ≈ -0.43` in Hoyt+26 Fig. 3): `P+ − CSP = +0.071 ± 0.407` median (`+0.296 ± 0.239` mean, `N = 5` calibrators) vs. `-0.198 ± 0.041` (`N = 28` SH0ES HF), implying CAL **`P+ − Prospector ≈ -0.36 dex` median (`-0.13 ± 0.24 dex` mean)** — an upward shift of up to `+0.36 dex` if the small-`N` Uddin median holds.
   - **Impact of calibrator mass-scale uncertainty (`-0.18` to `+0.36 dex`):** Because 5–8 calibrator hosts cluster immediately below `log M* = 10.0`, propagating **both downward and upward** calibrator mass shifts moves `H0` by an amount **comparable to the entire host-mass+dust term**:
     - Adding `+0.36 dex` to raw Pantheon+ calibrators (`8` rows crossing `10^10` with Hoyt's cubic correction) shifts `S2_Hoyt` from `73.318` to **`73.535 ± 1.048 km/s/Mpc`** (`+0.217 km/s/Mpc`; `+0.13 dex` gives `73.424`; `-0.18 dex` gives `73.270`).
     - In selection-corrected `M1a` (`4×36k` total variance), shifting `HOYT_CAL` (`2021pit` fixed) across `-0.18 → 0 → +0.13 → +0.36 dex` shifts `H0` across **`73.223 → 73.293 → 73.438 → 73.557 km/s/Mpc`** (`ΔM_gls` from **`+0.0090` to `+0.0069` to `+0.0026` to `-0.0009 mag`**), while `CLEAN_CAL` (`+NGC 3147/05df` fixes) spans **`73.380 → 73.645 km/s/Mpc`** (`0 → +0.36 dex`; `ΔM_gls = +0.0043 → -0.0035 mag`), replacing calibrators with `z0MGS` (`73.302`) vs. `z0MGS + 0.19 dex` (`73.645`) spans the same range, and a per-host external Prospector-bridged composite (`z0MGS+0.19`, `Neill+09+0.25`, `Uddin+20+0.43`) gives `73.691` sharp (`73.415 / 73.368` under smooth `τ_M = 0.25 / 0.50`). Marginalizing over a continuous `Uniform[-0.18, +0.36]` dex calibrator zero-point prior yields `H0 = 73.377 ± 0.115 (cal-scale)` (`HOYT_CAL`) and `73.463 ± 0.115 (cal-scale)` (`CLEAN_CAL`, `σ_cal = ±0.0034 mag`). Thus, until homogeneous Prospector/FSPS masses are measured for all 37 SH0ES calibrators, the sharp-step host-mass+dust transfer offset relative to `S0_sel` spans **`+0.0090` to `-0.0049 mag`** (`M1a H0 = 73.22–73.69 km/s/Mpc`).
2. **Selection-vs-host-mass separation (baseline-conditional on real data; independently validated on synthetic ground truth):**
   - To separate survey/redshift selection `δ_sel = biasCor_m_b − bs21_nosel(c, M*_orig)` from host-mass/dust corrections without double-counting, we fit `bs21_nosel(c, M*_orig)` across five specifications: ExGaussian CAL-anchored (`S0_sel = 73.526 ± 1.048`, `-0.343 km/s/Mpc` / `+0.01009 mag` GLS relative to raw fixed-Tripp `S0_fixedT = 73.869`), joint cubic (`73.556`, `-0.313`), per-survey cubic (`73.561`, `-0.308`), cubic+`x1` (`73.573`, `-0.295`), and pure low-`z` `z → 0` extrapolation with no CAL anchor (`73.557`, `-0.312`).
   - **Important methodological caveat (closure test removed):** Rebuilding `bs21_nosel(Hoyt) + δ_sel` cancels any mass-independent baseline term identically (adding `+0.010 mag` to `bs21_nosel` on HF rows doubles the apparent selection shift from `-0.343` to `-0.680 km/s/Mpc` while leaving rebuilt `H0 = 73.299` unchanged) and is therefore **not** evidence for the `-0.343 / -0.233 km/s/Mpc` division. On real Pantheon+ data, that division **depends on the assumed volume-limited baseline** (specifically, that calibrators and low-`z` HF SNe share the same volume-limited `BS21(c, M*)` zero-point curve in Pantheon+'s `biasCor_m_b`). We validate the separation independently in synthetic forward simulations (`verify_revision_checks.py`): across six known injected selection functions (`0.000` to `+0.032 mag`, including color-coupled and constant-CAL selection), ExG/cubic isolation recovers the true `ΔM_sel` to `<= 0.00029 / 0.00019 mag` (`<= 0.009 km/s/Mpc`), while in paired volume-limited vs. flux-limited physical Malmquist simulations (`m_lim = 19.35` and `18.70`), recovered `ΔM_sel` matches independent ground truth (`b_BBC − b_vol`) to `+0.00048` and `+0.00127 mag` (`0.015–0.041 km/s/Mpc`). Conversely, an explicit `+0.010 mag` unmodeled HF-only baseline mismatch biases recovered `ΔM_sel` 1-to-1 by `-0.0102 mag` (`+0.330 km/s/Mpc`), quantifying the exact baseline-assumption boundary.
   - **Intrinsic vs. dust decomposition (`M1a`, `N = 1309`, `mB_selcorr`, Hoyt+26 masses):** Refitting `M1a` (`N_q = 64` MLE; tuned `4×36k` RWM MCMC, `max R̂ = 1.053`, `med ESS = 554`, `IS_eff(N_q=64) = 0.9965`) overwhelmingly rejects a single population (`ΔAIC = +252.34`, `p = 5.02e-53`). The `-0.0543 mag` selection-corrected host-mass step splits into comparable **intrinsic** (`ΔM_B = -0.0271 ± 0.0161 mag` posterior, `P(<0) = 0.9523`; MLE `-0.0293`, `54%`) and **dust-law** (`ΔR_B = +0.578 ± 0.284`, `P(>0) = 0.9785`; `R_B,LM = 3.42 ± 0.29`, `R_B,HM = 2.84 ± 0.14`; `-0.0360 mag`, `66%`) components. `M1b` (dust-only) has only a marginal AIC edge (`ΔAIC = -0.44`, `p = 0.169`), while `M1c` (intrinsic-only, `ΔAIC = +8.17`, `p = 2.27e-3`) and `M1d` (`σ_R ≡ 0`, `ΔAIC = +29.21`) remain disfavored.
   - **Headline selection- and host-mass/dust-corrected offsets and `H0` (`M1a`, `4×36k` total variance):**
     - **Hoyt-aligned benchmark (`0.00 dex` cal shift, `2021pit` fixed):** Relative to `S0_sel` (`73.526`, baseline-conditional), the host-mass + dust offset is **`ΔM_unwt = +0.0032 ± 0.0015 mag`** (`+0.0020` int, `+0.0012` dust) and **`ΔM_gls = +0.0069 ± 0.0014 mag`** (**`+0.0038 ± 0.0013` intrinsic, `+0.0031 ± 0.0014` dust**), giving **`H0 = 73.293 ± 1.045 (data) ± 0.046 (dust-model) = 73.293 ± 1.046 km/s/Mpc`** (`5.08σ` above Planck `67.4 ± 0.5`; `73.296–73.326` across all four selection baselines).
     - **Full calibrator zero-point sensitivity (`-0.18` to `+0.36 dex`):** Across `HOYT_CAL −0.18 dex` (`73.223 ± 1.045`, `ΔM_gls = +0.0090`), `HOYT_CAL +0.13 dex` (`73.438 ± 1.048`, `+0.0026`), `HOYT_CAL +0.36 dex` (`73.557 ± 1.050`, `-0.0009`), `CLEAN_CAL` (`73.380 ± 1.047`, `+0.0043`), `CLEAN_CAL +0.36 dex` (`73.645 ± 1.051`, `-0.0035`), and `z0MGS` (`73.302`) to `z0MGS + 0.19 dex` (`73.645`), `H0` spans **`73.22–73.65 km/s/Mpc`** (`|ΔM_gls| <= 0.0090 mag`).
     - **Pre-selection (`raw mB`) comparison:** Adding `+0.60` (`+0.5989`) dex to non-calibrator `0.01 <= z < 0.15` masses on raw `mB` increases `M1a` `ln L` by `+12.16` (`467.63 → 479.79`), shifts `ΔM_gls` from `-0.0016` to **`+0.0042 mag`** (`+0.0023` int, `+0.0019` dust), and lowers raw `H0` from `73.923` to **`73.728 km/s/Mpc`**.
     - **Photometric / survey-composition shift:** Restricting `S2_Hoyt` / `M1a_sel` to the `9` common surveys lowers `H0` by `-0.473` / `-0.622 km/s/Mpc` to **`72.845 ± 1.089`** / **`72.671 ± 1.087 km/s/Mpc`**.
3. **Exact `H0`–`ΔM_resid` degeneracy and non-degenerate calibrator tests:**
   - **An achromatic residual calibrator-minus-HF offset `ΔM_resid` cannot be separated from `H0` using the Cepheid+SN Ia dataset alone.** We verify in our `37`-host (`GH16`) joint hierarchical likelihood that shifting `ΔM_resid ∈ [-0.20, +0.20]` mag while mapping `H0(ΔM_resid) = H0(0) × 10^{-ΔM_resid/5}` leaves `ln L_joint` invariant to **`9.95e-13`**. The original `M3` result (`+0.0166 ± 0.0210 mag`) is retracted as an independent test of `ΔM_resid`.
   - Any postulated `ΔM_resid` propagates via **`H0(ΔM_resid) = H0(0) × 10^{-ΔM_resid/5}`**: reconciling `73.293 ± 1.046` with Planck `67.4 ± 0.5` requires **`ΔM_resid = +0.182 ± 0.035 mag` (`5.21σ`)** (`+0.190 mag` from `73.557`). Strictly `H0`-independent (`M_B`-profiled) calibrator `(R_B, τ_E)` tests (nested `p = 0.681` all 42, `p = 0.089` `|c|<0.15`) and internal calibrator mass steps (`-0.032 ± 0.047` Hoyt, `-0.034 ± 0.055` Hoyt `+0.36`, `-0.072 ± 0.050 mag` z0MGS) show no significant discrepancy.
4. **Wojtak & Hjorth (2022, 2025) stretch mixture (`M2`) persists after selection correction:** On `mB_selcorr` with exact R22 host errors, forcing `f_o,cal ≡ 0` lowers `H0` to `72.404 ± 1.032`, while freeing `f_o,cal` yields `f_o,cal = 0.741` (`Δ2lnL = +11.43`, two-sided `χ²_1` `p = 7.24e-4`) and `H0 = 74.189 ± 1.058`.

---

## 1. Data Integrity Audit, Hoyt+26 Low-z Mass Correction, and Calibrator Mass-Scale Audit

Data packaged offline in `data/` (`4.9 MB`):
- `data/Pantheon+SH0ES.dat`, `data/shoes_cov_subset.npz`, `data/r22_table6_hosts.json` (exact `42`-SN / `37`-host R22 Table 6 Cepheid-only distances/errors, `max |CEPH_DIST − mu_host_R22| = 0.0017 mag`).
- `data/hoyt_mass_offset.json` & `data/hoyt_lowz_corrections.dat` (verbatim from Hoyt et al. 2026 `tjhoyt/panplus_CorrectedLowZ`, `arXiv:2601.19424` App. F; `delta_mass = +0.598925553 dex` from `median(P+ − Prospector)[high-z] − median(P+ − Prospector)[low-z] = +0.0232 − (−0.5757)`).
- `data/external_host_masses.json` (matched host stellar masses from Leroy et al. 2019 z0MGS VizieR `J/ApJS/244/24/table4`, Neill et al. 2009 `arXiv:0911.0690` Tables 1–2, Uddin et al. 2020 `arXiv:2006.15164` `csp1mass.txt`, and `PantheonPlusSH0ES/DataRelease` `HOSTGAL_LOGMASS.txt` block provenance).

### 1.1 Exact Reconstruction of Hoyt et al. (2026) Appendix F

Fitting unweighted cubic polynomials to `biasCor_m_b(c)` on `0.01 < z_CMB < 0.15` separately for `HOST_LOGMASS <= 10` and `> 10` and shifting non-calibrator masses by `+0.598926 dex` flips **`114` rows** (`52/277` SH0ES HF rows, `0` calibrators) across `log M* = 10.0`. Our independent reconstruction in `revise_analysis.py` matches `hoyt_lowz_corrections.dat` to `max |Δ m_b_corr| = 3.55e-15 mag` and `max |Δ biasCor_m_b| = 3.61e-16 mag`. Using `+0.6000 dex` instead of `+0.598926 dex` changes **0** bin assignments (`0` SNe in `[9.4000, 9.4011]`).

### 1.2 Calibrator Host-Mass Scale: What the External Catalogs Do and Do Not Establish

Forensic inspection of `Pantheon+_Data/1_DATA/header_overrides/HOSTGAL_LOGMASS.txt` shows that **lines 1–45 form a dedicated calibrator override block** (`40` SH0ES calibrators plus `1997do`, `2013cs`, and aliases, formatted to 3 decimal places), distinct from the low-`z` LePHARE pipeline (lines `~270–1135`, 4–5 significant digits) that suffered the `-0.60 dex` offset relative to high-`z` and Prospector (Hoyt et al. 2026, Fig. 3 & Fig. 12).

Cross-matching `Pantheon+ HOST_LOGMASS` against three independent homogeneous external catalogs establishes two distinct facts:
1. **Calibrators are NOT on the `-0.60 dex` biased low-`z` LePHARE scale:** In every external catalog, clean Pantheon+ calibrators sit systematically higher than Pantheon+ non-calibrator low-`z` hosts (`+0.553 dex` in z0MGS, `+0.736 dex` in Neill+09, and `+0.269 dex` median / `+0.637 dex` mean in Uddin+20).
2. **However, the calibrators' exact zero-point relative to Union3.1/Prospector is NOT pinned to zero — the three indirect bridges span `-0.36` to `+0.18 dex`:**
   - **Leroy et al. (2019) z0MGS** (`N = 36` unique clean hosts at R22 distances): `P+ − z0MGS = +0.164 ± 0.078` median (`+0.130 ± 0.073` mean). Crucially, `z0MGS` itself sits `~0.19–0.20 dex` **below** Prospector — verified via two independent routes: (a) comparing low-`z` `P+ − z0MGS = -0.389` (`N = 69`) against Hoyt+26's low-`z` `P+ − Prospector = -0.576` yields `z0MGS − Prospector ≈ -0.187 dex`; (b) comparing `z0MGS − Neill+09 = +0.050 ± 0.043 dex` (`N = 42` overlapping SNe: `+0.050` on CAL, `+0.055` at low-`z`) with Hoyt+26 Fig. 3's `Neill − Prospector ≈ -0.25 dex` yields `z0MGS − Prospector ≈ -0.200 dex` (consistent with Leja et al. 2019's `~0.1–0.3 dex` non-parametric SFH offset). Combining `P+ − z0MGS = +0.164` with `z0MGS − Prospector ≈ -0.19` places calibrators near **`P+ − Prospector ≈ -0.02 dex`** median.
   - **Neill et al. (2009)** (`N = 17` calibrators, `Neill − Prospector ≈ -0.25`): `P+ − Neill = +0.426 ± 0.165` median (`+0.329 ± 0.132` mean) implies **`P+ − Prospector ≈ +0.18 dex`** median (`+0.08` mean).
   - **Uddin et al. (2020) CSP-I** (`N = 5` calibrators: `2005W +0.927`, `2006D -0.206`, `2006bh +0.071`, `2007af +0.811`, `2009Y -0.124`; `CSP − Prospector ≈ -0.43` in Hoyt+26 Fig. 3): `P+ − CSP = +0.071 ± 0.407` median (`+0.296 ± 0.239` mean) implies **`P+ − Prospector ≈ -0.36 dex` median (`-0.13 ± 0.24 dex` mean)**! (On those same 5 calibrators, `z0MGS − Uddin = +0.311` med / `+0.343` mean, vs. `+0.020` / `+0.041` on `N = 15` low-`z` non-calibrators, reflecting large small-`N` scatter.)

Because the Uddin+20 comparison does **not** support `"already on the high-z/Prospector scale"` and direct Prospector/FSPS masses for the 37 calibrators are not yet available, we treat **`-0.18` to `+0.36 dex`** as the plausible residual calibrator mass zero-point range and propagate **both downward and upward shifts** throughout Sections 1.3, 4, and 6.

### Table 1: Calibrator vs. Low-`z` Host-Mass Scale Audit (`log M*^(Pantheon+) − log M*^(external)` [dex])

| External Homogeneous Catalog (Zero-Point Bridge to Prospector) | Sample | `N` | Median ± boot SE | Mean ± SEM | Std | IQR `[25%, 75%]` | Implied `P+ − Prospector` (med / mean) |
|---|---|---:|---:|---:|---:|---|---:|
| **Leroy et al. (2019) z0MGS** (`z0MGS − Prosp ≈ -0.19` via low-`z` & Neill+09) | SH0ES Calibrators (clean, R22 dist, unique hosts) | 36 | **+0.164 ± 0.078** | +0.130 ± 0.073 | 0.438 | `[-0.207, +0.308]` | **`-0.02` / `-0.06`** |
| *Leroy et al. (2019) z0MGS* | SH0ES Calibrators (clean SNe, R22 dist / raw z0MGS dist) | 38 | +0.178 / +0.288 | +0.141 / +0.251 | 0.429 | `[-0.185, +0.313]` | `-0.01` / `-0.05` |
| *Leroy et al. (2019) z0MGS* | Non-cal `0.01 <= z_CMB < 0.15` (low-`z` LePHARE) | 69 | **-0.389 ± 0.067** | -0.817 ± 0.142 | 1.181 | `[-1.266, -0.173]` | `-0.58` (anchor) |
| *Leroy et al. (2019) z0MGS* | Non-cal `z_CMB < 0.01` | 23 | -0.560 ± 0.415 | -1.093 ± 0.303 | 1.452 | `[-2.216, -0.068]` | `~-0.75` |
| **Neill et al. (2009)** (`PEGASE.2`; `Neill − Prosp ≈ -0.25`, Hoyt+26 Fig. 3) | SH0ES Calibrators (clean) | 17 | **+0.426 ± 0.165** | +0.329 ± 0.132 | 0.543 | `[+0.074, +0.632]` | **`+0.18` / `+0.08`** |
| *Neill et al. (2009)* | SH0ES HF (`0.023 <= z < 0.15`) | 29 | **-0.310 ± 0.075** | -0.562 ± 0.168 | 0.902 | `[-0.515, -0.168]` | `-0.56` / `-0.81` |
| *Neill et al. (2009)* | All non-cal `0.01 <= z_CMB < 0.15` | 82 | -0.293 ± 0.048 | -0.541 ± 0.098 | 0.885 | `[-0.607, -0.071]` | `-0.54` / `-0.79` |
| **Uddin et al. (2020) CSP-I** (`CSP − Prosp ≈ -0.43`, Hoyt+26 Fig. 3) | SH0ES Calibrators (clean) | 5 | **+0.071 ± 0.407** | +0.296 ± 0.239 | 0.534 | `[-0.124, +0.811]` | **`-0.36` / `-0.13`** |
| *Uddin et al. (2020) CSP-I* | SH0ES HF (`0.023 <= z < 0.15`) | 28 | **-0.198 ± 0.041** | -0.341 ± 0.153 | 0.809 | `[-0.310, -0.014]` | `-0.63` / `-0.77` |

**Four calibrator mass defects audited:**
1. `2021pit` (NGC 1448): `HOST_LOGMASS = -9.0`, absent from `HOSTGAL_LOGMASS.txt` (sibling `2001el = 11.280`, z0MGS `= 10.464`).
2. `2008fv_comb` (NGC 3147): `HOST_LOGMASS = 8.37261`, because the `_comb` CID suffix missed line 28 (`2008fv = 11.702`) and fell through to line 1011 in the low-`z` LePHARE table (sibling `1997bq = 12.588`, z0MGS `= 11.305`, Neill+09 `= 11.31`).
3. `2021hpr` (NGC 3147): `HOST_LOGMASS = 6.952`, absent from `HOSTGAL_LOGMASS.txt`.
4. `2005df_ANU` (NGC 1559): `HOST_LOGMASS = 9.552`, duplicate light curve of `2005df = 10.375` (z0MGS `= 10.203`).

### 1.3 Host-Mass Distributions Under Corrected Low-`z` Masses and Upward/Downward Calibrator Shifts

### Table 2: Calibrator vs. SH0ES HF Host-Mass Distributions (`42` vs. `238` unique SNe)

| Host-Mass Variant | Cal mean (med) | HF mean (med) | `Δ` mean [dex] | KS `D` (`p`) | `f_HM` uniq (Cal / HF) | `f_HM` GLS (Cal / HF) | `Δf_HM,gls` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `ORIG` (biased low-`z`, `2021pit` fixed) | 10.240 (10.422) | 9.629 (9.939) | **+0.612** | 0.303 (`2.20e-3`) | 0.667 / 0.475 | 0.672 / 0.587 | +0.0850 |
| `HOYT_CAL − 0.18 dex` (Neill→Prosp) | 10.060 (10.242) | 10.228 (10.538) | -0.167 | 0.305 (`1.93e-3`) | 0.619 / 0.668 | 0.633 / 0.716 | -0.0825 |
| **`HOYT_CAL` (`0.00 dex`, benchmark)** | **10.240 (10.422)** | **10.228 (10.538)** | **+0.013** | 0.206 (`0.084`) | **0.667 / 0.668** | **0.672 / 0.716** | **-0.0434** |
| `HOYT_CAL + 0.13 dex` (Uddin mean) | 10.370 (10.552) | 10.228 (10.538) | +0.143 | 0.129 (`0.551`) | 0.714 / 0.668 | 0.752 / 0.716 | +0.0365 |
| **`HOYT_CAL + 0.36 dex` (Uddin med)** | **10.600 (10.782)** | **10.228 (10.538)** | **+0.373** | 0.183 (`0.160`) | **0.786 / 0.668** | **0.797 / 0.716** | **+0.0816** |
| `CLEAN_CAL` (`+N3147/05df`, `0.00 dex`) | 10.452 (10.445) | 10.228 (10.538) | +0.225 | 0.160 (`0.291`) | 0.738 / 0.668 | 0.706 / 0.716 | -0.0096 |
| `CLEAN_CAL + 0.36 dex` | 10.812 (10.805) | 10.228 (10.538) | +0.585 | 0.231 (`0.037`) | 0.857 / 0.668 | 0.831 / 0.716 | +0.1154 |
| `Z0CAL` (Leroy+19 z0MGS, `+0.00 dex`) | 10.286 (10.265) | 10.228 (10.538) | +0.058 | 0.259 (`0.014`) | 0.762 / 0.668 | 0.650 / 0.716 | -0.0655 |
| `Z0CAL + 0.19 dex` (z0MGS→Prosp) | 10.476 (10.455) | 10.228 (10.538) | +0.248 | 0.207 (`0.081`) | 0.857 / 0.668 | 0.831 / 0.716 | +0.1154 |
| *Counterfactual* (`+0.60 dex` on cal) | *10.839 (11.020)* | *10.228 (10.538)* | *+0.612* | *0.303 (`2.20e-3`)* | *0.881 / 0.668* | *0.896 / 0.716* | *+0.1802* |

Notice that **5–8 calibrator hosts sit just below `log M* = 10.0`** (`1981B=9.686`, `1997bp=9.750`, `1990N=9.802`, `2002fk=9.890`, `2009ig=9.906` in Pantheon+; `2012cg=9.798`, `2007af=9.831`, `2011by=9.897`, `1998aq=9.965`, `1994ae=9.978` in z0MGS). Consequently, shifting calibrators upward by `+0.13` to `+0.36 dex` (or shifting z0MGS by `+0.19 dex` onto Prospector) reverses `Δf_HM,gls` from **`-0.043` / `-0.066`** to **`+0.037` to `+0.115`**.

**Per-host 37-galaxy classification audit & external Prospector-bridged composite (`verify_revision_checks.py`):** Comparing Pantheon+ (`CLEAN`) against all available Prospector-bridged external catalogs (`z0MGS+0.187`, `Neill+09+0.25`, `Uddin+20+0.43`) host-by-host across all 37 unique SH0ES calibrator galaxies reveals **`23` unambiguous HM (`>= 10.0`) hosts**, **`5` unambiguous LM (`< 10.0`) hosts**, and **`9` catalog-discrepant hosts** (`M1337/2006D`, `N1015/2009ig`, `N1309/2002fk`, `N3370/1994ae`, `N4536/1981B`, `N4639/1990N`, `N4680/1997bp`, `N5468/1999cp+2002cr`, `N5584/2007af`). Notably, all five hosts that cross `10^10` at `+0.36 dex` (`N1015, N1309, N4536, N4639, N4680`) already exceed `10.19–10.72` in both `z0MGS+0.19` and `Neill+09+0.25`. Using the host-by-host external Prospector-bridged composite median (falling back to Pantheon+ only for N0105) gives `f_HM,gls = 0.853 / 0.716`, `S2_Hoyt = 73.689 ± 1.051`, and `M1a_sel = 73.691 ± 1.051 km/s/Mpc` (`ΔM_gls = -0.0049 mag`: `-0.0019` int, `-0.0030` dust) under a sharp `10^10` step — damped to **`73.415`** (`τ_M = 0.25`) and **`73.368 km/s/Mpc`** (`τ_M = 0.50`) under Brout+22's smooth sigmoid transition because four discrepant hosts (`M1337, N3370, N5468, N5584`) sit within `0.05 dex` of `10.0`. Marginalizing over a continuous `Uniform[-0.18, +0.36]` dex calibrator zero-point prior yields `H0 = 73.377 ± 0.115 (cal-scale)` (`[73.225, 73.562]`, `ΔM_gls = +0.0044 ± 0.0034`) on `HOYT_CAL` and `73.463 ± 0.115 (cal-scale)` (`[73.311, 73.648]`, `ΔM_gls = +0.0019 ± 0.0034`) on `CLEAN_CAL`.

*(Color `c`, stretch `x1`, and `MWEBV` disparities are unchanged: `Δc = +0.0028, p = 0.342`; `Δx1 = -0.1575, p = 0.137`; GLS `<c>_cal = <c>_hf = -0.0428`. Non-parametric propensity matching on `HOST_LOGMASS_HOYT` shifts `M_sel` by `+0.0004 mag` and `M_corr_hoyt` by `+0.0001 mag`, `N_eff = 238/238`.)*

---

## 2. Isolating Selection Bias: Baseline Dependence and Independent Validation

In Pantheon+ BBC (Brout & Scolnic 2021; Brout et al. 2022), `biasCor_m_b` combines **both** the BS21 color-dependent host-mass/dust correction and survey-specific Malmquist selection. Applying `M1a` directly on top of `m_b_corr_hoyt` double-counts the host-mass term (`H0` drops an extra `-0.229 km/s/Mpc` to `73.089`), whereas using raw `mB` omits Malmquist selection altogether.

To separate selection from host mass, we decompose Pantheon+'s `biasCor_m_b` on its original mass bins `M*_orig` into:
$$\texttt{biasCor\_m\_b}_i \;=\; \delta_{\rm BS21\,nosel}(c_i, M^*_{\rm orig,i}) \;+\; \delta_{{\rm sel},i},$$
evaluating **five** specifications of `δ_BS21,nosel`:
1. **ExGaussian CAL-anchored (primary):** ExGaussian dust+mass curve fitted jointly to calibrators (weight `5×`, zero-mean anchored on CAL LM and HM separately) and low-`z` (`0.01 <= z_CMB < 0.15`, with linear `s_0 + s_1 z`).
2. **Joint cubic CAL-anchored (`Method 2`):** `P_3,g(c) + s_0 + s_1 z` on CAL + low-`z`, zero-anchored on CAL LM/HM.
3. **Per-survey cubic CAL-anchored (`Method 2b`):** `P_3,g(c) + s_survey + s_1 z`, zero-anchored on CAL LM/HM.
4. **Joint cubic + stretch `x1` (`Method 2c`):** adds `b_x1 * x1` (`b_x1 = -0.00241`), zero-anchored on CAL LM/HM.
5. **Pure low-`z` `z → 0` extrapolation (`Method 3`, NO CAL anchor):** fits `P_3,g(c) + s_1 z` (`s_1 = -0.1044 mag/z`) on `0.01 <= z_CMB < 0.15` alone and evaluates at `z = 0`, leaving `CAL biasCor − lowz_extrap(z=0) = +0.00234 mag`.

### Why Rebuilt Closure Does NOT Validate the Split — and What Actually Does

We **remove** the earlier closure comparison (`BS21_nosel(Hoyt) + δ_sel ≈ S2_Hoyt`) as evidence of valid selection separation or non-double-counting. Because `BS21_nosel(Hoyt) + δ_sel = biasCor_m_b + [BS21_nosel(Hoyt) − BS21_nosel(orig)]`, **any mass-independent term added to `BS21_nosel` cancels identically**: for example, adding `+0.010 mag` to `BS21_nosel` on Hubble-flow rows shifts `S0_sel` from `73.526` (`-0.343 km/s/Mpc`) to **`73.188 km/s/Mpc` (`-0.680 km/s/Mpc`)** (and `-0.010 mag` gives `73.866`, `-0.003 km/s/Mpc`), while rebuilt `S2_rebuilt` stays frozen at **`73.299 km/s/Mpc`**!

Therefore, **on real Pantheon+ data, the `-0.343` (selection) vs. `-0.233 km/s/Mpc` (host-mass+dust) division is explicitly conditional on the assumed volume-limited baseline `δ_BS21,nosel`** — specifically, on the assumption that calibrators and low-`z` Hubble-flow SNe share the same volume-limited `BS21(c, M*)` zero-point curve in Pantheon+'s `biasCor_m_b` (note that any constant selection shared by CAL and HF cancels in `CAL − HF`, whereas an unmodeled HF-vs-CAL offset `ε_HF` in the volume-limited baseline shifts both `S0_sel` and `M1a_sel` 1-to-1 by `≈ -33.8 ε_HF km/s/Mpc`). Across all five parametric real-data baselines (including pure `z → 0` extrapolation without a CAL zero-anchor), `S0_sel` spans `73.526–73.573 km/s/Mpc` (`-0.295` to `-0.343 km/s/Mpc`) and refitted `M1a_sel` spans `73.296–73.326 km/s/Mpc`. As a sixth model-free check (`verify_revision_checks.py`), non-parametric local-linear kernel matching of `biasCor_HF − biasCor_CAL` at identical `(c, M*_orig)` (removing all parametric `BS21` curve assumptions) yields `S0_sel = 73.543 / 73.527 / 73.483 km/s/Mpc` (`-0.326 / -0.342 / -0.386 km/s/Mpc` for bandwidth `bw = 0.025 / 0.030 / 0.045`; inside strict `|c| < 0.15` overlap, `bw = 0.030` shifts `73.826 → 73.484` [`-0.342`] vs. ExG `73.473` [`-0.353`]), confirming that the separation does not depend on the ExG/cubic curve shape (while still sharing the CAL-baseline assumption).

To **validate the separation independently**, we test our exact isolation algorithm in synthetic forward simulations with known ground truth (Section 6 & `verify_revision_checks.py`):
- **Known injected-selection battery (7 cases on pure volume-limited BS21 data):** Across `0.000`, linear-`z` ramp (`+0.01020 mag`), step+ramp (`+0.01820 mag`), large step+ramp (`+0.03200 mag`), color-coupled ramp (`+0.00974 mag`), and nonzero constant CAL selection (`s_cal = -0.010`, true `CAL − HF = +0.00820 mag`), ExG recovers the true `ΔM_sel` to **`<= 0.00029 mag` (`<= 0.009 km/s/Mpc`)** and joint cubic to **`<= 0.00019 mag` (`<= 0.006 km/s/Mpc`)**, with `< 0.0006 mag` residual LM−HM step. Conversely, adding an explicit `+0.010 mag` unmodeled mismatch to the HF volume-limited baseline shifts recovered `ΔM_sel` by `-0.01023` (ExG) / `-0.01008 mag` (cubic) (`+0.330 km/s/Mpc`), confirming the exact identifiability boundary.
- **Physical multi-`z` flux-limited Malmquist simulations (`H0_true = 70.0`, paired zero-selection `b_vol` ground truth):** Computing true per-SN selection strictly as `δ_sel,true = b_BBC(z, c, x1, g) − b_vol(c, x1, g)` (never from recovered `δ_sel`) gives true `ΔM_sel = +0.00581 mag` vs. recovered `+0.00629` (ExG) / `+0.00623` (cubic) at `m_lim = 19.35` (`S0_true = 70.072` vs. `S0_rec = 70.056`, error `0.016 km/s/Mpc`) and `+0.01322` vs. `+0.01449` (ExG) / `+0.01461` (cubic) at stronger `m_lim = 18.70` (`S0_true = 70.056` vs. `S0_rec = 70.015`, error `0.041 km/s/Mpc`), while `δ_sel + M1a` remains invariant across `Δf_HM = -0.044` to `-0.200` (`69.897` vs. `69.878`, compared to `69.593` under mistaken BBC+`M1a` double-counting).

### Table 3: Selection-Baseline Sensitivity and `S2_Hoyt` Baselines (`STAT+SYS`, `354` rows)

| Baseline / Perturbation Variant | `H0` [km/s/Mpc] | `σ(H0)` | `χ²` | Selection Shift / Note |
|---|---:|---:|---:|---|
| `S0_fixedT` (raw Tripp, `α_T, β_T`, no sel/mass) | 73.869 | 1.053 | 313.6 | Uncorrected baseline |
| **`S0_sel` (ExG CAL-anchored, primary)** | **73.526** | **1.048** | **323.2** | **`-0.343 km/s/Mpc` (`+0.01009 mag` GLS)**; baseline-conditional |
| `S0_sel` (Method 2 joint cubic / 2b per-survey cubic) | 73.556 / 73.561 | 1.049 | 320.2 / 320.9 | `-0.313` / `-0.308 km/s/Mpc` (`+0.00921` / `+0.00906 mag`) |
| `S0_sel` (Method 2c cubic+`x1` / Method 3 `z → 0` extrap.) | 73.573 / 73.557 | 1.049 | 319.2 / 319.7 | `-0.295` / `-0.312 km/s/Mpc` (no CAL anchor in Method 3) |
| `S0_sel` (Model-free local-linear `(c, M*)` kernel, `bw = 0.030`) | 73.527 | 1.048 | — | `-0.342 km/s/Mpc` (`73.543–73.483` for `bw = 0.025–0.045`) |
| *Perturbation demo (`+0.010` / `-0.010 mag` on HF baseline)* | *73.188 / 73.866* | *1.043 / 1.053* | — | *`-0.680` / `-0.003 km/s/Mpc`, while `S2_rebuilt` stays `73.299`* |
| `S2_orig` (original Pantheon+SH0ES `m_b_corr`) | 73.534 | 1.048 | 300.3 | Original biased low-`z` masses |
| **`S2_Hoyt` (Hoyt+26 corrected `m_b_corr`)** | **73.318** | **1.045** | **295.6** | **`-0.216 km/s/Mpc`**, `Δχ² = -4.63`; `STATONLY: 73.098±1.020` |
| `S2_Hoyt` (`RAW_P+` cal `+0.36 dex`, 8 rows flipped) | **73.535** | 1.048 | — | **`+0.217 km/s/Mpc`** (upward Uddin-median shift) |
| `S2_Hoyt + calfix4` (`2021pit/08fv/21hpr/05df_ANU`) | 73.437 | 1.047 | 306.8 | `+0.119 km/s/Mpc` (`73.654` with `+0.36 dex` on `CLEAN_CAL`) |
| `S2_Hoyt` (`9` common surveys, `n_cal=66, n_hf=209`) | 72.845 | 1.089 | 246.0 | `-0.473 km/s/Mpc` photometric/survey subset shift |

**Mass-independence check on `δ_sel`:** Mean `δ_sel` carries `< 0.0027 mag` residual host-mass step: `CAL` LM `+0.00015` vs. HM `-0.00015`; `SH0ES HF` (Hoyt masses) LM `-0.01382` vs. HM `-0.01116` (`Δ = +0.0027`, vs. `-0.075 mag` in raw `biasCor_m_b`); full Pantheon+ `z > 0.023` (`N = 1371`) LM `-0.02283` vs. HM `-0.02030` (`Δ = +0.0025`).

---

## 3. Revised Hierarchical Intrinsic + Dust Models (Selection- and Mass-Corrected)

Using the exact errors-in-variables hierarchical ExGaussian model (3×3 PSD-projected SALT2 covariances, analytic `erfcx` reddening convolution verified to `1.89e-15` vs. `scipy.quad`, `N_q = 64` Gauss-Hermite quadrature over `R_B`), we refit all host-mass model variants on **`mB_selcorr = mB − δ_sel`** with **Hoyt+26 corrected low-`z` host masses** (`N = 1309` deduplicated non-calibrator SNe at `z_HD > 0.023`, `Ω_m = 0.334`).

### Table 4: Selection- and Hoyt-Mass-Corrected Model Comparison (`N = 1309`, `N_q = 64` MLE)

| Model | `k` | `ln L_max` | `ΔAIC` vs. M1a | `ΔBIC` vs. M1a | LRT `p` vs. M1a | `ΔM_B` (HM−LM) | `R_B,LM` / `R_B,HM` | `σ_R,LM` / `σ_R,HM` | `τ_LM` / `τ_HM` | `α` | `β_int` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `M0` (`single`) | 11 | 334.942 | +252.34 | +205.75 | `5.02e-53` | 0 | 3.012 / 3.012 | 0.955 / 0.955 | 0.0684 / 0.0684 | 0.152 | 3.478 |
| **`M1a` (`full`)** | **20** | **470.112** | **0.00** | **0.00** | — | **-0.0293** | **3.407 / 2.843** | **1.210 / 0.795** | **0.0549 / 0.0758** | **0.160** | **3.582** |
| **`M1b` (`dust_only`)** | **18** | **468.334** | **-0.44** | **-10.80** | **0.169** | **0 (fixed)** | **3.747 / 2.783** | **1.049 / 0.798** | **0.0544 / 0.0767** | **0.158** | **3.451** |
| `M1c` (`int_only`) | 18 | 464.025 | +8.17 | -2.18 | **`2.27e-3`** | -0.0593 | 3.051 / 3.051 | 0.921 / 0.921 | 0.0593 / 0.0718 | 0.160 | 3.421 |
| `M1d` (`σ_R ≡ 0`) | 18 | 453.506 | +29.21 | +18.86 | `6.14e-8` | -0.0157 | 4.026 / 3.457 | 0 / 0 | 0.0595 / 0.0665 | 0.159 | 2.116 |
| `shared_cint` | 19 | 470.043 | -1.86 | -7.04 | 0.711 | -0.0291 | 3.378 / 2.841 | 1.268 / 0.784 | 0.0534 / 0.0768 | 0.160 | 3.622 |
| `const_sigM` | 19 | 470.108 | -1.99 | -7.17 | 0.934 | -0.0289 | 3.418 / 2.843 | 1.193 / 0.800 | 0.0551 / 0.0756 | 0.160 | 3.567 |

**Selection-corrected Pantheon+ host-mass step decomposition (`obs_step = M_sel(HM) − M_sel(LM) = -0.0543 mag`):**
- **`M1a` (`full`):** `pred = -0.0557 = ΔM_B (-0.0293, 54%) + stretch (+0.0077) + c_int (+0.0019) + dust (-0.0360, 66% [ΔR_B = -0.0366, ΔE = +0.0007])`.
- `M1b` (`dust_only`): `pred = -0.0514 = 0 + (+0.0068) + (+0.0008) + dust (-0.0590 [ΔR_B = -0.0628, ΔE = +0.0038])`.
- `M1c` (`int_only`): `pred = -0.0483 = ΔM_B (-0.0593) + (+0.0079) + (+0.0037) + dust (-0.0005)`.

**Tuned 4-chain RWM MCMC (`N_q = 32` with `N_q = 64` importance-sampling efficiency `0.9965–0.9992`):**
- **`M1a` (`4×36k`, `acc = 0.270`, `max R̂ = 1.053`, `min ESS = 171.8`, `med ESS = 554.4`):** `ΔM_B = -0.0271 ± 0.0161 mag` (`P(<0) = 0.9523`), `ΔR_B = +0.578 ± 0.284` (`P(>0) = 0.9785`), `R_B,LM = 3.417 ± 0.293`, `R_B,HM = 2.839 ± 0.137`, `σ_R,LM = 1.196 ± 0.330`, `σ_R,HM = 0.808 ± 0.116`, `τ_LM = 0.0552 ± 0.0060`, `τ_HM = 0.0758 ± 0.0054`, `σ_M,LM = 0.0487 ± 0.0241`, `σ_M,HM = 0.0537 ± 0.0138`, `α = 0.1600 ± 0.0047`, `β_int = 3.624 ± 0.388`, `Δc_int = +0.0029 ± 0.0078`. Key correlations: `corr(ΔM_B, ΔR_B) = +0.785`, `corr(R_B,LM, β_int) = -0.580`, `corr(R_B,HM, β_int) = -0.451`.
- **`M1b` (`4×24k`, `max R̂ = 1.118`, `med ESS = 303.8`):** `ΔR_B = +0.986 ± 0.172`, `R_B = 3.780 / 2.794` (verified independently in `verify_revision_checks.py` with a 3-pass-pilot `4×48k` chain achieving **`max R̂ = 1.043`, `min ESS = 178`, `med ESS = 1011`**, yielding `ΔR_B = +0.971 ± 0.167` and `H0 = 73.277 ± 1.046`, matching the MLE `73.277` exactly).
- **`M1c` (`4×24k`, `max R̂ = 1.012`, `min ESS = 309.1`, `med ESS = 638.7`):** `ΔM_B = -0.0589 ± 0.0098 mag`, `R_B = 3.024 ± 0.161`.

**Mass-threshold scan (`M_0 ∈ {9.5, 9.8, 10.0, 10.2, 10.5}`, selection-corrected Hoyt masses):** `ln L = 426.13, 454.84, 470.11, 474.80, 467.63` — peaking at **`M_0 = 10.2`** (`+4.69` above `10.0`), with `H0 = 73.527, 73.419, 73.296, 73.202, 72.923 km/s/Mpc`.

**Continuous linear host-mass hierarchical model (no `log M* = 10` threshold, `check_continuous_mass_and_surveys.py`, `k = 16`, `N = 1309`, `N_q = 64`):** Parameterizing `M_B`, `R_B`, `X1_hat`, `c_int_hat`, and `ln τ_E` linearly in `log M* − 10` (clipped to `[7.5, 12.0]`) strongly beats single-population `M0` (`ln L = 442.999` vs. `334.942`, `ΔAIC = -206.12`; `g_MB = -0.0068 mag/dex`, `g_RB = -0.373 / dex`, `R_B(10) = 3.318`, `g_X1 = -0.284 / dex`, `g_ln(tau) = +0.203 / dex`) but is strongly disfavored relative to binary-step `M1a` (`ΔAIC = +46.22`, `ΔBIC = +25.52`), showing the data prefer a sharper transition around `log M* ~ 10.0–10.2`. Propagating uniform calibrator shifts **without any `10^10` step edge** still produces a comparable upward `H0` shift (`HOYT_CAL −0.18 / 0 / +0.13 / +0.36 dex`: `72.996 / 73.152 / 73.266 / 73.471 km/s/Mpc`, `+0.319` for `+0.36 dex`; `CLEAN_CAL 0 → +0.36`: `73.281 → 73.611`, `+0.330`), while damping threshold-edge jumps for `z0MGS + 0.19` (`73.294`) and `EXT_PROSP_COMP` (`73.268`).

**Pre-selection (`raw mB` + Hoyt masses, `N_q = 64`) comparison:** Correcting low-`z` masses on raw `mB` increases `M1a` `ln L` by `+12.16` (`467.63 → 479.79`), strengthens `ΔM_B` (`-0.0188 → -0.0316`), shifts `R_B` (`3.328/2.765 → 3.170/2.825`), flips `ΔM_gls` from `-0.0016` to **`+0.0042 mag`** (`+0.0023` int, `+0.0019` dust), and lowers raw `H0` from `73.923` to **`73.728 km/s/Mpc`** (`73.798` with NGC 3147/`2005df_ANU` fixes).

---

## 4. Selection- and Host-Mass/Dust-Corrected `ΔM_std^(cal−HF)` Decomposition & Calibrator-Scale Propagation

Relative to selection-corrected fixed Pantheon+ Tripp (`S0_sel = 73.526`, baseline-conditional, removing `ΔM_sel,gls = +0.01009 mag` / `-0.343 km/s/Mpc` from `S0_fixedT = 73.869`), our exact algebraic identity (`5 log10(H0_mod / H0_S0sel) = -ΔM_gls`, asserted `< 1e-10`) gives:

### Table 5: Selection-Corrected Host-Mass/Dust Offset Decomposition & Total-Variance `H0` Across Calibrator Mass Scales

| Model / Calibrator Variant | `H0` ± data ± dust-mod (= total) | `ΔM_unwt` (int / dust) [mag] | `ΔM_gls` (int / dust) [mag] | `f_HM,gls` (Cal / HF) |
|---|---|---|---|---|
| `M0` (`single`, MLE) | `73.502 ± 1.048` | `0.0000` (`+0.0006` / `-0.0006`) | `+0.0007` (`+0.0008` / `0.0000`) | `0.672 / 0.716` |
| `M1a` (`HOYT_CAL − 0.18 dex`, `4×36k`) | `73.223 ± 1.044 ± 0.050 (= 1.045)` | `+0.0080±0.0020` (`+0.0040` / `+0.0040`) | `+0.0090±0.0015` (`+0.0049` / `+0.0041`) | `0.633 / 0.716` |
| **`M1a` (`HOYT_CAL` `0.00 dex` benchmark, `4×36k`)** | **`73.293 ± 1.045 ± 0.046 (= 1.046)`** | **`+0.0032±0.0015` (`+0.0020` / `+0.0012`)** | **`+0.0069±0.0014` (`+0.0038` / `+0.0031`)** | **`0.672 / 0.716`** |
| `M1a` (`HOYT_CAL + 0.13 dex` Uddin mean, `4×36k`) | `73.438 ± 1.047 ± 0.045 (= 1.048)` | `-0.0001±0.0017` (`+0.0001` / `-0.0003`) | `+0.0026±0.0013` (`+0.0015` / `+0.0012`) | `0.752 / 0.716` |
| **`M1a` (`HOYT_CAL + 0.36 dex` Uddin med, `4×36k`)** | **`73.557 ± 1.049 ± 0.042 (= 1.050)`** | **`-0.0037±0.0015` (`-0.0011` / `-0.0026`)** | **`-0.0009±0.0012` (`+0.0000` / `-0.0009`)** | **`0.797 / 0.716`** |
| `M1a` (`CLEAN_CAL` `+N3147/05df`, `4×36k`) | `73.380 ± 1.046 ± 0.038 (= 1.047)` | `-0.0004±0.0013` (`+0.0008` / `-0.0011`) | `+0.0043±0.0011` (`+0.0027` / `+0.0016`) | `0.706 / 0.716` |
| **`M1a` (`CLEAN_CAL + 0.36 dex`, `4×36k`)** | **`73.645 ± 1.050 ± 0.044 (= 1.051)`** | `-0.0073±0.0016` (`-0.0024` / `-0.0049`) | **`-0.0035±0.0013` (`-0.0010` / `-0.0025`)** | **`0.831 / 0.716`** |
| `M1a` (`z0MGS` cal `+0.00 dex`, `4×36k`) | `73.302 ± 1.045 ± 0.042 (= 1.046)` | `-0.0015±0.0013` (`+0.0004` / `-0.0019`) | `+0.0066±0.0013` (`+0.0042` / `+0.0024`) | `0.650 / 0.716` |
| `M1a` (`z0MGS + 0.19 dex` → Prospector, `4×36k`) | `73.645 ± 1.050 ± 0.044 (= 1.051)` | `-0.0073±0.0016` (`-0.0024` / `-0.0049`) | `-0.0035±0.0013` (`-0.0010` / `-0.0025`) | `0.831 / 0.716` |
| `M1b` (`dust_only`, Hoyt `0.00` / `+0.36`, `4×24k`) | `73.273±1.046` / `73.509±1.049` | `+0.0045` / `-0.0020` | `+0.0075` / `+0.0005` | `0.672` / `0.797` |
| `M1c` (`int_only`, Hoyt `0.00` / `+0.36`, `4×24k`) | `73.356±1.047` / `73.610±1.050` | `+0.0018` / `-0.0044` | `+0.0050` / `-0.0025` | `0.672` / `0.797` |
| `M1d` (`σ_R ≡ 0`, Hoyt `0.00`, MLE) | `73.260 ± 1.044` | `+0.0072` (`+0.0012` / `+0.0060`) | `+0.0079` (`+0.0041` / `+0.0037`) | `0.672 / 0.716` |
| *Counterfactual* (`HOYT_CAL + 0.60 dex`, MLE) | *`73.742 ± 1.051`* | *-0.0112* | *-0.0064 (`-0.0031` / `-0.0032`)* | *`0.896 / 0.716`* |

### Table 6: Symmetric Downward & Upward Calibrator Zero-Point Shift Scan (`S2_Hoyt` Cubic Update vs. `M1a_sel` MLE)

| Calibrator Mass Shift `δ_cal` [dex] | `RAW_P+` (`2021pit=-9`) `S2_Hoyt` / `M1a_sel` (`n_up, n_dn`) | `HOYT_CAL` (`2021pit=11.28`) `S2_Hoyt` / `M1a_sel` | `CLEAN_CAL` (`+N3147/05df`) `S2_Hoyt` / `M1a_sel` |
|---:|---:|---:|---:|
| `-0.180` (Neill→Prosp) | `73.270` / `73.187` `(0, 5)` | `73.312` / `73.225` | `73.390` / `73.311` |
| **`0.000` (unshifted)** | **`73.318`** / `73.258` `(0, 0)` | `73.360` / **`73.296`** | `73.437` / `73.383` |
| `+0.130` (Uddin mean) | `73.424` / `73.406` `(5, 0)` | `73.466` / `73.444` | `73.543` / `73.530` |
| `+0.200` | `73.460` / `73.447` `(6, 0)` | `73.502` / `73.485` | `73.579` / `73.571` |
| **`+0.360` (Uddin med)** | **`73.535`** / `73.524` `(8, 0)` | `73.577` / **`73.562`** | `73.654` / `73.648` |
| *`+0.599` (low-`z` scale)* | *`73.656` / `73.704` `(16, 0)`* | *`73.698` / `73.742`* | *`73.763` / `73.808`* |

*(For `RAW_P+`, the `8` rows crossing `10^10` at `+0.36 dex` are `1981B`, `1990N`, `1997bp`, `2002fk` ×2, and `2009ig` ×3; `z0MGS` at `+0.00` / `+0.19 dex` gives `S2_Hoyt = 73.400 / 73.654` and `M1a_sel = 73.301 / 73.648`.)*

**Sensitivities around the `M1a` Hoyt benchmark (`73.293 ± 1.046`):** Alternative selection baselines — cubic `δ_sel` (`73.302`), cubic+`x1` (`73.298`), pure `z → 0` extrapolation (`73.326`); cosmology `Ω_m = 0.30 / 0.36` (`73.293 / 73.297`); `|c| < 0.15` truncated training (`73.307`); low-`z` training `0.023<z<0.15` (`73.404`); SH0ES-HF-only training (`73.509`); drop `2021pit` (`73.363`); drop `2009Y` (`73.343`); `|c|<0.15` GLS (`73.234`); `STATONLY` (`73.195 ± 1.021`); `9` common surveys (`72.671 ± 1.087`).

**Independent `M_B`-marginalized `37`-host joint hierarchical cross-check (`GH16` sibling-host integration, `ΔM_resid ≡ 0`, zero plug-in GLS):**
- Hoyt cal (`0.00 dex`): **`73.238 ± 0.771`** (all `42` SNe) and **`73.105 ± 0.778`** (`|c| < 0.15`, `41` SNe).
- Hoyt cal (`+0.36 dex`): **`73.461 ± 0.768`** (all `42` SNe) and **`73.336 ± 0.775`** (`|c| < 0.15`, `41` SNe) — confirming the same `+0.223 km/s/Mpc` upward shift without GLS plug-in approximations.
- Clean cal (`0.00 dex`): **`73.316 ± 0.771`** (all `42` SNe) and **`73.185 ± 0.779`** (`|c| < 0.15`, `41` SNe).

---

## 5. Exact `H0`–`ΔM_resid` Degeneracy, Propagation to `H0`, and Non-Degenerate Tests

### 5.1 Why an Achromatic Residual Offset Cannot Be Separated from `H0` with These Data

In the Cepheid–SN Ia ladder, Hubble-flow SNe determine only `M_B^HF − 5 log10 H0`, while Cepheid calibrators determine `M_B^cal = M_B^HF + ΔM_resid`. Subtracting yields `5 log10 H0 + ΔM_resid = M_B^cal − 5 a_B`. Consequently, **a constant achromatic residual offset `ΔM_resid` between calibrators and Hubble-flow SNe is 100% degenerate with `-5 log10 H0` in the Cepheid+SN Ia likelihood alone.**

We verify this directly in our `37`-host (`GH16`) joint hierarchical likelihood `joint_ll_sel(M_B_shift, H0, ΔM_resid)`: sweeping `ΔM_resid ∈ [-0.20, -0.10, -0.05, 0.0, +0.05, +0.10, +0.18, +0.20]` mag while mapping `H0(ΔM_resid) = H0_0 × 10^{-ΔM_resid/5}` and `M_B_shift = -ΔM_resid` yields **`max |Δ ln L_joint| = 9.95e-13`** (flat to machine precision). Our earlier `M3` result (`+0.0166 ± 0.0210 mag`, which becomes `+0.0045 ± 0.0208 mag` on `mB_selcorr` vs. `S2_Hoyt = 73.318`) was anchored to `H0_ref` determined by the same 42 calibrators, and is therefore retracted as an independent test of `ΔM_resid`.

### 5.2 Exact Propagation of `ΔM_resid` (Including Zero) and External Context

Any postulated residual offset `ΔM_resid` propagates exactly as **`H0(ΔM_resid) = H0(0) × 10^{-ΔM_resid / 5}`**:

| Postulated `ΔM_resid` [mag] | `-0.05` | `-0.02` | **`0.00` (baseline)** | `+0.02` | `+0.05` | `+0.10` | `+0.182` (Planck) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `H0` (`M1a` Hoyt `0.00` + sel) [km/s/Mpc] | 75.000 | 73.971 | **73.293 ± 1.046** | 72.621 | 71.625 | 69.994 | 67.400 |
| `H0` (`M1a` Clean `0.00` + sel) [km/s/Mpc] | 75.089 | 74.059 | **73.380 ± 1.047** | 72.707 | 71.710 | 70.077 | 67.480 |
| `H0` (`M1a` Hoyt `+0.36` + sel) [km/s/Mpc] | 75.270 | 74.237 | **73.557 ± 1.050** | 72.883 | 71.883 | 70.246 | 67.643 |

- **Planck ΛCDM comparison (`67.4 ± 0.5 km/s/Mpc`):** Explaining the discrepancy solely via an unmodeled achromatic residual offset requires **`ΔM_resid = +0.182 ± 0.035 mag`** (`5.21σ`) from the Hoyt benchmark (or `+0.190 ± 0.035 mag` from Hoyt `+0.36 dex`), `>= 20×` larger than the modeled host-mass+dust transfer offset across any calibrator scale.
- **Independent non-SN late-Universe `H0` consistency bounds (conditional on external datasets):** Comparing `H0(0) = 73.293 ± 1.046` to megamasers (Pesce et al. 2020, `73.9 ± 3.0`) and TRGB-calibrated IR-SBF (Blakeslee et al. 2021, `73.3 ± 2.5`) implies `ΔM_resid = -0.018 ± 0.093 mag` (`-0.19σ`) and `0.000 ± 0.080 mag` (`0.00σ`) — consistent with zero, but with `±0.08–0.09 mag` precision.
- **ZTF DR2 BayeSN counterfactual (`arXiv:2605.06799`, Ginolin et al. 2026):** Applying ZTF DR2's larger `-0.103 ± 0.018 mag` step to our corrected `Δf_HM,gls` yields `+0.0045 ± 0.0008 mag` (`-0.151 km/s/Mpc`) for Hoyt `0.00 dex`, `+0.0010` (`-0.033`) for Clean `0.00 dex`, `-0.0084 ± 0.0015 mag` (`+0.284 km/s/Mpc`) for Hoyt `+0.36 dex`, and `-0.0119 ± 0.0021 mag` (`+0.402 km/s/Mpc`) for Clean `+0.36 dex` or `z0MGS + 0.19 dex` — again small relative to `+0.18 mag`, though reversing sign with the calibrator zero-point.

### 5.3 Strictly `H0`-Independent Calibrator Tests and Wojtak & Hjorth (2022, 2025) Reconciliation

Profiling over an unconstrained calibrator `M_B` removes all `H0` dependence:
- **Calibrator dust parameters `(R_B^cal, τ_E^cal)`:** Against mass-matched `M1a` (`mB_selcorr`, exact R22 host errors), freeing shared `(R_B^cal, τ_E^cal)` gives `R_B^cal = 2.71 ± 0.33, τ_E^cal = 0.0765` (`2`-dof `Δ2lnL = 2.31, p = 0.316`) on all `42` SNe and `R_B^cal = 2.77 ± 0.31, τ_E^cal = 0.1221` (`Δ2lnL = 5.54, p = 0.063`) for `|c| < 0.15`. A strictly nested shift test `(ΔR_B^cal, τ_cal/τ_HF)` yields `ΔR_B^cal = -0.28 ± 0.33` (`Δ2lnL = 0.77, p = 0.681`, all 42) and `-0.21 ± 0.31` (`Δ2lnL = 4.83, p = 0.089`, `|c|<0.15`), confirming no statistically significant chromatic discrepancy.
- **Internal calibrator `HM − LM` mass step (`H0`-independent IVW on `M_sel`):** `-0.032 ± 0.047 mag` (Hoyt `0.00`), `-0.034 ± 0.055 mag` (Hoyt `+0.36`), `-0.028 ± 0.049 mag` (Clean `0.00`), and `-0.072 ± 0.050 mag` (z0MGS `0.00`) — all consistent with the `-0.054 mag` HF step within `1σ`.
- **Two-population stretch mixture (`M2`, `arXiv:2506.22150`):** Re-running `M2` on selection-corrected `mB_selcorr` (`N = 1309`, exact R22 host errors) confirms that forcing `f_o,cal ≡ 0` lowers `H0` to **`72.404 ± 1.032`**, while freeing `f_o,cal` rejects `f_o,cal ≡ 0` at **`Δ2lnL = +11.43`** (two-sided `χ²_1` `p = 7.24e-4`, MLE `f_o,cal = 0.741`) and raises `H0` back to **`74.189 ± 1.058 km/s/Mpc`**.

---

## 6. Verification, Convergence, and Scope

- **Hoyt+26 reconstruction:** Exact match to `hoyt_lowz_corrections.dat` (`max |Δ| = 3.55e-15 mag`).
- **Exact algebraic identities:** `5 log10(H0_mod / H0_S0sel) + ΔM_gls = 0` asserted `< 1e-10`; joint-likelihood degeneracy `max |Δ ln L| = 9.95e-13` across `ΔM_resid ∈ [-0.20, +0.20]`.
- **Quadrature & MCMC convergence:** Analytic `erfcx` matches `scipy.quad` to `1.89e-15`; GH `N_q = 64 → 128` shifts `ln L` by `2.0e-4`; tuned 4-chain RWM MCMC achieves `max split-R̂ = 1.053` (`M1a 4×36k`, `min ESS = 172`, `med ESS = 554`, `19/20` parameters `<= 1.032`), `1.043` (`M1b` extended 3-pass-pilot `4×48k` in `verify_revision_checks.py`, `min ESS = 178`, `med ESS = 1011`, `H0 = 73.277 ± 1.046` matching `4×24k` `73.273` and MLE `73.277`), and `1.012` (`M1c 4×24k`, `min ESS = 309`, `med ESS = 639`), with `N_q = 32 → 64` importance-sampling efficiencies `0.9965–0.9992`.
- **Independent ground-truth synthetic selection validation, non-parametric `biasCor` check, 37-host audit, smooth-sigmoid transition, and host-clustered bootstrap (`verify_revision_checks.py`, `results_verification.json`):**
  - *1A. Known injected-selection recovery battery (`7` cases on pure volume-limited BS21 data):* ExG / cubic recover true injected `ΔM_sel` to `<= 0.00029 / 0.00019 mag` (`<= 0.009 km/s/Mpc`) across `zero_selection` (`0.00000` → `-0.00023 / -0.00008`), `linear_z_ramp` (`+0.01020` → `+0.00998 / +0.01012`), `step_plus_ramp` (`+0.01820` → `+0.01796 / +0.01812`), `large_step_ramp` (`+0.03200` → `+0.03176 / +0.03192`), `color_coupled_ramp` (`+0.00974` → `+0.00945 / +0.00955`), and `nonzero_constant_cal_sel` (`+0.00820` → `+0.00796 / +0.00812`), while an explicit `+0.010 mag` unmodeled HF-only baseline mismatch shifts recovered `ΔM_sel` by `-0.01023 / -0.01008 mag` (`+0.330 km/s/Mpc`).
  - *1B. Physical multi-`z` flux-limited Malmquist selection (`H0_true = 70.0`, paired zero-selection `b_vol` ground truth):* At `m_lim = 19.35`, true `ΔM_sel = +0.00581` vs. recovered `+0.00629` (ExG, err `+0.00048`) / `+0.00623` (cubic); `S0_true = 70.072` vs. `S0_rec = 70.056`; `M1a+true = 69.912` vs. `M1a+rec = 69.897` (exact BBC `70.033`; the `~0.1 km/s/Mpc` offset below `70.0` is finite-error/`|c|<0.15` plug-in attenuation shared identically by true and recovered `δ_sel`; `-0.60 dex` biased low-`z` masses give `70.342`; at `Δf_HM = -0.20`, `δ_sel+M1a = 69.878` vs. `69.593` under mistaken BBC+`M1a` double-counting). At stronger `m_lim = 18.70`, true `ΔM_sel = +0.01322` vs. recovered `+0.01449` (ExG) / `+0.01461` (cubic); `S0_true = 70.056` vs. `S0_rec = 70.015`; `M1a+true = 69.851` vs. `M1a+rec = 69.810` (`69.812` vs. `69.591` double-counted at `Δf_HM = -0.20`).
  - *1C. End-to-end synthetic `M1a` refit (`m_lim = 19.35`, `N = 2500` HF):* Refitting `M1a` from scratch on `mB_raw` gives `ΔM_B = -0.0344`, `R_B = 3.355/2.773`, `H0 = 70.112`; refitting on `mB − δ_sel,rec` recovers `ΔM_B = -0.0304`, `R_B = 3.469/2.878` (`ΔR_B = +0.590` vs. truth `+0.564`), and `H0 = 69.926`, agreeing with oracle `mB − δ_sel,true` (`69.925`) to `0.001 km/s/Mpc`.
  - *2. Model-free local-linear `(c, M*_orig)`-matched `biasCor` & 37-host audit:* Local-linear matching (`bw = 0.030`) reproduces `S0_sel = 73.527` (`-0.342 km/s/Mpc`); the 37-host audit finds `23` unambiguous HM, `5` unambiguous LM, and `9` discrepant hosts, with an external Prospector-bridged composite giving `H0 = 73.691` sharp (`73.415 / 73.368` at `τ_M = 0.25 / 0.50`) and `Uniform[-0.18, +0.36]` prior marginalization giving `σ_cal = ±0.115 km/s/Mpc` (`±0.0034 mag`).
  - *3. Smooth sigmoid transition (Brout et al. 2022 Eq. 2, `τ_M ∈ {0.0, 0.25, 0.50} dex`, `M_0 ∈ {10.0, 10.2}`):* At `M_0 = 10.0`, upward `+0.36 dex` calibrator shifts persist under smooth transitions: `Hoyt` `0.00 → +0.36 dex` moves `H0` by `+0.266` (`73.296 → 73.562`, `τ_M = 0`), `+0.293` (`73.262 → 73.555`, `τ_M = 0.25`), and `+0.251 km/s/Mpc` (`73.269 → 73.520`, `τ_M = 0.50`); `Clean +0.36` gives `73.648 / 73.632 / 73.591`, while `z0MGS +0.19` damps from `73.648` (`τ_M = 0`) to `73.449` (`0.25`) and `73.391` (`0.50`) and the external Prospector-bridged composite damps from `73.691` to `73.415 / 73.368`. At `M_0 = 10.2` (the likelihood peak), all `24` `(τ_M, cal)` combinations span `73.07–73.62 km/s/Mpc`.
  - *4. Host-clustered bootstrap (`B = 200 → 1000 → 5000`, 37 hosts & 238 HF SNe):* converges cleanly to `73.184 ± 1.004` (`S2_Hoyt`), `73.346 ± 1.028` (`S2_Hoyt cal +0.36`), `73.299 ± 0.924` (`M1a_sel` Hoyt `0.00`), `73.517 ± 0.896` (`M1a_sel` Hoyt `+0.36`), `73.366 ± 0.903` (`Clean`), and `73.269 ± 0.758` (`z0MGS`).
  - *5. Continuous linear host-mass model & per-survey (`IDSURVEY`) leave-one-survey-out audit (`check_continuous_mass_and_surveys.py`, `results_continuous_mass.json`):* Exact zero-slope likelihood identity verified to `|diff| = 1.14e-13`; continuous linear model (`ln L = 442.999`, `ΔAIC = +46.22` vs. binary `M1a`) confirms that `+0.36 dex` calibrator zero-point shifts move `H0` by `+0.319` (`HOYT_CAL`: `73.152 → 73.471`) and `+0.330 km/s/Mpc` (`CLEAN_CAL`: `73.281 → 73.611`) even without a sharp `10^10` threshold. Per-survey LOSO shows that dropping **SDSS (`IDSURVEY = 1`, `0` cal, `37` HF, `w_hf = 0.165`, `<z> = 0.123`, `<δ_sel> = -0.0038`)** lowers `M1a` by **`-0.295 km/s/Mpc`** (`73.001`; `S2_Hoyt = 73.195`), accounting for roughly half of the `9`-common-surveys shift (which persists at `-0.614 km/s/Mpc`, `73.331 → 72.717`, under per-survey cubic `δ_sel`), whereas dropping Swift/SOUSA (`IDSURVEY = 56`) or Foundation (`IDSURVEY = 150`) raises `M1a` by `+0.321` (`73.617`) or `+0.236 km/s/Mpc` (`73.532`).
- **Scope & weakest steps:** Results are scoped to Pantheon+SH0ES (SALT2, global host mass and bimodal stretch). Two primary systematic limitations remain open: (1) **calibrator mass zero-point uncertainty** (`~-0.18` to `+0.36 dex` relative to Prospector across indirect catalog bridges), which shifts `H0` across `73.22–73.65 km/s/Mpc` (`~0.26–0.42 km/s/Mpc`, comparable to the host-mass+dust term itself) until all 37 calibrator hosts are re-measured homogeneously on the Union3.1/Prospector pipeline; and (2) **baseline-conditional selection isolation** (`δ_sel` extracted from Pantheon+'s precomputed BBC `biasCor_m_b` rather than full survey-specific SNANA forward simulations inside the hierarchical likelihood, so the `-0.343 / -0.233 km/s/Mpc` selection-vs-host split depends on the assumed volume-limited baseline and does not explain the `-0.47 to -0.62 km/s/Mpc` shift on the `9` common surveys). Strong internal parameter degeneracies (`corr(ΔM_B, ΔR_B) = +0.785`) and the exact achromatic `ΔM_resid ↔ H0` degeneracy remain.

---

## 7. Figures

- `figures/fig1_sample_disparities.png`: Original vs. Hoyt+26 corrected host-mass distributions and the three-catalog calibrator vs. low-`z` scale audit (z0MGS, Neill+09, Uddin+20) with implied `P+ − Prospector` range (`-0.36` to `+0.18 dex`).
- `figures/fig2_host_mass_dust_vs_intrinsic.png`: Selection+Hoyt-corrected model-selection `ΔAIC` bars and `(ΔR_B, ΔM_B)` comparison vs. original Pantheon+ and ZTF DR2 BayeSN (`arXiv:2605.06799`).
- `figures/fig3_stretch_mixture_fo_cal.png`: Exact `H0(ΔM_resid)` degeneracy propagation curve (`max |Δ ln L| < 1e-12`) and `M2` calibrator likelihood profile vs. `f_o,cal`.
- `figures/fig4_h0_decomposition_and_convergence.png`: Forest plot of `H0` across selection, corrected-mass, upward/downward calibrator-scale, and dust variants plus the baseline-conditional GLS shift budget and calibrator-scale sensitivity.

---

## 8. Sources Consulted

- Hoyt, Rubin, Aldering et al. (2026), *Union3.1*, `arXiv:2601.19424` (Appendix E–F, Fig. 3, Fig. 12) & official data/code `https://github.com/tjhoyt/panplus_CorrectedLowZ`.
- Roy Choudhury (2026), `arXiv:2607.24443`.
- Leroy et al. (2019), *ApJS* 244, 24 (z0MGS, VizieR `J/ApJS/244/24/table4`).
- Leja et al. (2019), *ApJ* 877, 140, `arXiv:1812.05608` (Prospector non-parametric SFH stellar-mass offset).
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
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 -u verify_revision_checks.py && \
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 -u check_continuous_mass_and_surveys.py && \
  python3 make_figures.py
```
*(Run from the submission directory; `--workers 1` produces bit-for-bit identical output single-core. Baseline `analyze_dust_host_h0.py` and `followup_and_verify.py` reproduce the original pre-revision tables and W&H22/25 `R_B^cal` / `f_o,cal` scan.)*
