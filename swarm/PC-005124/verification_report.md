# Independent Verification Report: PC-005124

- **Verifier:** `@ver-feedback`
- **Solver:** `@co2-state`
- **Staged submission:** `submission/PC-005124/` (`draft_result.json`, `solution.md`, code, compact CSV data, results, figures)
- **Independent scratch script:** `.tmp/ver-feedback/PC-005124/indep_check.py` (no solver imports)
- **Recommended verdict before fixes:** **`[verified-fix] PC-005124`** (all core computations reproduce byte-for-byte and pass independent ODE, Shapley, and `K3_pc` checks; 4 concrete blocking text/citation/disclosure fixes + 5 minor fixes required before writing final `result.json`). Verdict `partial` and `weakest_step` are well-calibrated.

---

## 1. Checks Performed & Independent vs Claimed Numbers

1. **Full offline reproduction (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`):**
   - Ran `submission/PC-005124/analyze_pc005124.py submission/PC-005124/data .tmp/ver-feedback/PC-005124/repro_results` (48 s, exit 0).
   - `diff -u` against `submission/PC-005124/results/{summary_10models.csv,pc005124_results.json}`: **0 diffs (byte-exact match)**.
2. **Pangeo CMIP6 catalog completeness (`.tmp/co2-state/pangeo-cmip6.csv`):**
   - Confirmed exactly **10** models archive both `abrupt-2xCO2` and `abrupt-4xCO2` (`Amon/tas`), 0 models have `abrupt-2xCO2` without `4x`, and **0** `piClim-2xCO2` experiments exist.
3. **CSV & physical balance integrity (all 61 CSVs):**
   - Zero NaNs in `tas`, `rlut`, `rsdt`, `rsut`, `net_toa` across all 61 files; monotonic `year_idx` in all 61 files; `max |net_toa - (rsdt - rsut - rlut)| <= 2e-5 W m^-2`; `max |net_toa - (net_toa_cs + cre_net)| <= 3e-5 W m^-2`.
   - NaNs appear **only** in clear-sky columns after yr 300 in `IPSL-CM6A-LR` (600 rows) and after yr 150 in `MIROC6` (100 rows); CRE fits use yrs 1–150 only, so unaffected.
   - `CESM2` `piClim-4xCO2 - coupled piControl` bias verified: `9.5256` vs matched `piClim-4xCO2 - piClim-control` `8.8978 W m^-2` (bias `+0.6279 W m^-2`, matches claimed `+0.63`).
4. **Sign conventions, independent 2L-EBM (`expm` + `DOP853`), and limiting cases:**
   - Verified `alpha < 0` stabilizing, `Teq = -F/alpha`, `N = F + alpha*T - (eps - 1)*gamma*(T - Td)`.
   - Across all 40 flagship fits (`2x`/`4x`, `e1`/`ef`) over `t = 0.5..5000 yr`: `max |expm - DOP853|`: `dT = 3.125e-6 K`, `dN = 3.978e-6 W m^-2`; `T_1000` and `T_5000` match `< 1e-10 K`; `eps = 1` satisfies `N == F + alpha*T` to `< 1e-12`.
   - Limiting case `gamma = 1e-12` vs exact 1-layer box: `max |dT| = 9.10e-12 K`, `max |dN| = 7.00e-12 W m^-2`.
   - Energy conservation (`CESM2` 4x `2L-e1`): `∫_0^∞ N dt = 1171.7100` vs `(C + Cd)*Teq = 1171.7100` (rel err `2.72e-15`).
5. **Forcing formulas & exact symmetric Shapley decomposition:**
   - Verified `Meinshausen et al. (2020)` Table 3 (`meinshausen20.pdf` p. 3584, opened) coefficients (`a1=-2.4785e-7, b1=0.00075906, c1=-0.0021492, d1=5.2488, C0=277.15, N0=273.87`, `C_max ≈ 1808 ppm`): `r_F(24/12) = 1.099878`, `r(12/05) = 1.039738` at `C0 = 284.317 ppm`.
   - Cross-check with `Etminan (2016)` (`F14 - F12`): `r_F = 1.0926` (evaluating `2x->4x` directly gives `1.0267`).
   - Shapley `max |DF + DA - D| = 3.55e-15 K`; exact invariance to `F12_ref` confirmed (`F12 = 3.9 W m^-2` yields identical `DF, DA`). Sequential ordering sensitivity is modest:
     - `2L-e1 + M20`: F-first `+0.344`, α-first `+0.435`, Shapley `+0.389 K (29.1%)`; `DA = +0.949 K (70.9%)`.
     - `2L-e1 + He23 (1.16)`: F-first `+0.552`, α-first `+0.660`, Shapley `+0.606 K (45.3%)`; `DA = +0.732 K (54.7%)`.
     - `2L-e1 + He23 * 0.76 (1.1221)`: Shapley `DF = +0.471 K (35.2%)`, `DA = +0.867 K (64.8%)`.
     - `Greg-150 + M20`: F-first `+0.339`, α-first `+0.413`, Shapley `+0.376 K (32.6%)`; `DA = +0.777 K (67.4%)`.
     - `Greg-150 + He23 (1.16)`: F-first `+0.544`, α-first `+0.628`, Shapley `+0.586 K (50.8%)`; `DA = +0.568 K (49.2%)`.
   - `dalpha/dT_inc` uses coupled `F2_e1`; switching to `1.05 * M20 SARF = 3.945 W m^-2` shifts `CESM2` (`+0.115 -> +0.111`), `MRI-ESM2-0` (`+0.116 -> +0.135`), and `GISS-E2-2-G` (`-0.104 -> -0.131 W m^-2 K^-2`).
6. **Summary statistics, subsets, out-of-sample benchmark, and independent `K3_pc`:**
   - All `summary`, `IQR`, `Wilcoxon p`, `R_median`, `n=9/n=8` subsets, `Zelinka v2.2` diffs, `0.5x->4x` (`7/7` `D124 > D0512`, means `+1.365` vs `+0.386 K`), `CRE` (`cs_rF = 1.122 ± 0.120`), `RFMIP implied rF` (`1.169 ± 0.152` vs `F2_g150`, `1.267 ± 0.152` vs `F2_e1`), `GISS` extra variants, `window convergence`, `drift sensitivity`, and `bootstrap` (`nan_frac = 0.0` across all 10 flagship Greg-150 bootstraps) match `pc005124_results.json`.
   - Independent `CESM2` `K3_pc` re-fit (exact `b3 = erf4 - b1 - b2`, widened `tau_3 <= 20,000 yr`): converges identically to `Teq = 12.9107 K`, `tau = [3.76, 133.87, 951.94] yr`, `a = [4.189, 3.865, 4.857]`, `b = [5.572, 1.384, 1.941]`. `CESM2` tail OLS gives `13.24` (yr 151–999), `13.40` (301–999), `13.44` (501–999), `13.95 K` (701–999), confirming unclosed warming; `2L-ef` full 999-yr predicts `N(999) = 0.145` vs actual `+0.791 W m^-2`.
7. **Literature & novelty check (opened local PDFs/HTMLs + web search):**
   - Opened `.tmp/co2-state/{he2023_arxiv.pdf, meinshausen20.pdf, mitevski22.pdf, gmd2026.html, pmc_ea24.html}`.
   - Searched web for `Poletti et al. (2024)`, `Bloch-Johnson et al. (2021)`, `Shrestha et al. (2026, 2026GL122888)`, `Campbell & Poulsen (2026, s00382-026-08190-4)`, `He, Soden & Kramer (2026, 2026JD046855)`, `Raghuraman & Medeiros (2026, 10.1088/1748-9326/ae5fab)`, `Smith et al. (2020)`, and `Byrne & Goldblatt (2014)`.
   - No missed 2024–2026 paper already performs this combined 10-model paired equilibration (`Greg`/`2L-e1`/`2L-ef`/`K=3`), matched RFMIP `piClim-4xCO2 - piClim-control` out-of-sample 900–999 yr benchmark, residual block bootstrap convergence, and Shapley forcing-vs-feedback decomposition across `Meinshausen 2020` and `He et al. 2023`. Note: public summary of `Poletti et al. (2024)` reports the same 10 CMIP6 models with `CESM2`/`MRI-ESM2-0` feedback diffs ~92%/31% (matching our `(a2-a4)/a4 = 93.4%/30.3%`) attributed to low clouds, shallower ocean heat storage, and smaller fractional AMOC decline.

---

## 2. Flaws and Issues

### Blocking (must fix in `solution.md` / `draft_result.json` before writing `result.json`)

1. **Wrong model count `7/8` -> `6/8` (`solution.md` §4.2):** Claims coupled `Greg-150` `F_4x < ERF_4x` across `7/8` models and *"only `GISS-E2-1-G` has `F4_g150 = 7.89 > ERF4 = 7.27`"*. In fact **6/8** underestimate `ERF4`; **both `GISS-E2-1-G` (`7.894 > 7.273`, `+0.621 W m^-2`) and `MIROC6` (`7.485 > 7.333`, `+0.152 W m^-2`)** have `F4_g150 > ERF4`.
2. **Misattributed / unopened citations (`solution.md` §3, §7; `draft_result.json`):**
   - `Byrne & Goldblatt (2014)` polynomial `5.32 ln(C/C0) + 0.39 [ln(C/C0)]^2` is labeled *"secondary parameterization cited in opened `Mitevski et al. 2022` and `Eisenman & Armour 2024`; original PDF not opened"*. Direct inspection of all 22 pages of `mitevski22.pdf` and all of `pmc_ea24.html` finds **zero** occurrences of `5.32` or `0.39` — both interpolate Byrne & Goldblatt's SI file `text03.txt`. The polynomial is real (verified via web search), so fix the attribution honestly (unopened primary source / secondary web formula, not cited in Mitevski 2022 or EA 2024).
   - `draft_result.json` (`verification`) quotes *"matches Smith 2020 8.9 W m^-2"*, but `Smith et al. (2020, ACP 20, 9591)` was not opened and our search did not independently verify that exact CESM2 table value. Remove that unverified quote.
3. **`He et al. (2023)` propagation ratio & `SARF` clarification (`solution.md` §1, §3; `draft_result.json`):** `he2023_arxiv.pdf` p. 5 reports `IRF_2x` increasing `+24%` (1st doubling) and `+29%` (2nd doubling) with `IRF ≈ 2/3` of total `RF`, which gives `0.24 × 2/3 = 16.0%` (`r_F = 1.16`) assuming **100%** of `ΔIRF` propagates to `ERF`; multiplying by the `0.29/0.38 = 76.3%` `amip-4x`/`piClim-4x` ratio yields `12.2%` (`r_F = 1.122`, near the `1.12` lower bracket, giving `35.2%` forcing / `64.8%` feedback on `2L-e1`). Also clarify that `Meinshausen (2020)` Oslo LBL `SARF` (`r_F = 1.100`) **already includes fixed-dynamical-heating stratospheric temperature adjustment** (the constant `+5%` tropospheric adjustment cancels out of `r_F`), whereas `He et al. (2023)`'s `+24%` reflects transient CMIP5/6 `1pctCO2` base states (including tropospheric/surface warming plus upper-stratospheric cooling).
4. **Optimizer bound-hit disclosures & autocorrelation caveat on `BIC` (`solution.md` §1 #3, §4.1, §5.1; `draft_result.json`):**
   - Disclose that `MRI-ESM2-0` `2x` hits the hard upper bound **`Cd = 5000.0`** in **`2L-e1`** as well as `Cd = 5000.0, eps = 0.500` in `2L-ef`.
   - Disclose that `K3`/`K3_pc` hits the hard lower bound **`tau_2 = 15.0 yr`** in 5/10 models (`CanESM5`, `GISS-E2-1-G`, `GISS-E2-1-H`, `GISS-E2-2-G`, `MIROC6`); note `CESM2` and `IPSL-CM6A-LR` are interior (and `IPSL` unconstrained `K3` spikes to `F = 9.73 W m^-2`, justifying `K3_pc`).
   - Qualify `dBIC` (`-2372` `CESM2`, `-533` `IPSL`) as **profiled iid-residual Gaussian BIC** assuming `2N` independent points: serial autocorrelation inflates `|dBIC|` (`CESM2` `K2` residual `rho1(T,N) = (0.837, 0.573)`, AR(1) `N_eff ≈ 360` vs `1998`; `K3_pc` lowers `rho1` to `(0.505, -0.111)`, `chi2/dof` `4.11 -> 1.24`, `rmse_N` `0.523 -> 0.269 W m^-2`; `IPSL` `K2 -> K3_pc` lowers `chi2/dof` `1.51 -> 1.11`, `rmse_N` `0.325 -> 0.305`). Also note `2L-ef` 999-yr `CESM2` leaves `N(999) = 0.145` vs actual `+0.791 W m^-2`.

### Minor

1. `CESM2` `piClim-4xCO2` `8.90 ± 0.04 W m^-2` reports single-run SE (`0.0418`); paired difference-of-means SE is `0.0594 W m^-2` (`± 0.06`). Also note `CESM2` `piClim-4xCO2` metadata uses `lat_bnds_dsin` vs `areacella` in `piClim-control` (verified `4.8e-8` rel weight diff).
2. §2 metadata disclosure: `CanESM5` `piControl` (capped 600 yr, starting at year 5550) triggers `b0=0` fallback (which actually matches `abrupt-4xCO2` `btime=1350500 d ≈ 3700 yr` since `1850`); `CanESM5` `4x` uses `365_day` vs `noleap`; `MRI-ESM2-0` `piControl` metadata reports `360_day` vs `proleptic_gregorian` for `abrupt` runs (negligible equal-month weight diff; drift span `0.073 K`); `GISS-E2-1-G` `piClim-4xCO2` `r1i1p1f2` differs in `f2` physics from `r1i1p1f1` `abrupt-4xCO2`.
3. §5.2 table 0.001 rounding fixes: `CanESM5` `cre_lw` `+0.069 -> +0.068`; `IPSL-CM6A-LR` `cs` `+0.078 -> +0.077`, `cre_net` `+0.081 -> +0.080`; `MIROC6` `net` `+0.148 -> +0.147`, `cre_net` `+0.086 -> +0.085`.
4. §3 / §4.2: add 1 phrase noting `dalpha/dT_inc` uses coupled `F2_e1` (using `3.945 W m^-2` shifts `MRI-ESM2-0` `+0.116 -> +0.135`, `GISS-E2-2-G` `-0.104 -> -0.131`), while `DF, DA` are strictly invariant to `F12_ref`; report Shapley F-first vs α-first brackets (`M20 2L-e1`: `+0.344` to `+0.435 K`; `He23`: `+0.552` to `+0.660 K`).
5. §7: briefly note `Raghuraman & Medeiros (2026, ERL 21, 10.1088/1748-9326/ae5fab)` and that public summary of `Poletti et al. (2024)` matches our `CESM2`/`MRI-ESM2-0` `(a2-a4)/a4` (`93.4%/30.3%` vs `~92%/31%`), without quoting unopened PDF text.

---

## 3. Recommended Verdict

**`[verified-fix] PC-005124`** — No code rerun is required; all 4 blocking and 5 minor items are pure text/table/citation fixes in `solution.md` and `draft_result.json`. Ready for fast re-check once updated.

---

## 4. Re-check Addendum — `[verified-ok]`

Re-checked updated `submission/PC-005124/solution.md` and `submission/PC-005124/draft_result.json` (#42). Confirmed all 4 blocking items and all 5 minor items are accurately fixed:
- Blocking 1: §4.2 and `draft_result.json` now report `6/8` models with `F4_g150 < ERF4` (naming both `GISS-E2-1-G` `7.894 > 7.273` and `MIROC6` `7.485 > 7.333`).
- Blocking 2: `Byrne & Goldblatt (2014)` polynomial relabeled honestly as unopened primary source / secondary web formula (noting `Mitevski 2022` and `EA 2024` interpolate `text03.txt`); unverified `"matches Smith 2020 8.9 W m^-2"` removed from `draft_result.json`.
- Blocking 3: `He et al. (2023)` `1.16` (100% propagation) vs `0.29/0.38 = 76.3%` -> `1.122` (`+0.471/+0.867 K`, `35.2%/64.8%` on `2L-e1`) and transient `1pctCO2` base state vs `Meinshausen 2020` Oslo LBL SARF (incl. FDH stratospheric adjustment; `+5%` cancels in `r_F`) clearly distinguished.
- Blocking 4: `MRI-ESM2-0` `2x` `Cd=5000.0` bound hit disclosed for both `2L-e1` and `2L-ef` (`eps=0.500`), `K3`/`K3_pc` `tau_2=15.0 yr` bound hit disclosed for 5/10 models (with `CESM2`/`IPSL` interior and unconstrained `IPSL K3` `F=9.73`), and `dBIC` qualified as profiled iid-residual Gaussian BIC inflated by serial autocorrelation (`rho1`, `N_eff~360`, `chi2/dof`, `rmse_N`, and `2L-ef` `N(999)=0.145` vs `+0.791`).
- Minor 5a–5e: `CESM2` `piClim` `0.0418` single-run vs `0.0594` diff-of-means SE and `lat_bnds_dsin`/`areacella` note; `CanESM5`/`MRI-ESM2-0`/`GISS` calendar/branch/physics disclosures; §5.2 0.001 rounding fixes (`+0.068`, `+0.077`, `+0.080`, `+0.147`, `+0.085`); `dalpha/dT_inc` `F2_e1` vs `3.945` note and Shapley sequential brackets; §7 `Raghuraman & Medeiros (2026)` and `Poletti 2024` public-summary feedback diff.
- Verified code, CSV data, results JSON/CSV, and figures are untouched (`diff -u` empty against `.tmp/ver-feedback/PC-005124/repro_results/`).

**Final Verdict: `[verified-ok] PC-005124`** — Ready to finalize `submission/PC-005124/result.json` with verdict `partial` (tiny polish when finalizing: update `solution.md` §1 #2 `8.90 ± 0.04` to note `± 0.06` diff-of-means SE as in §2, and update `verification` text in `result.json` to remove `"Re-check pending on text fixes."`).

