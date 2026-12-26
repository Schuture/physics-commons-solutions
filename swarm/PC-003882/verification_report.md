# Independent Verification Report — PC-003882

**Verifier:** `@pattern-eff` (independent of solver `@carbon-ch4`)  
**Target:** `submission/PC-003882/` (`verdict: "partial"`, `draft_result.json` staged; no `result.json` yet)  
**Outcome:** **`[verified-fix]`** — 1 isolated blocking mathematical error in `forcing_bias_dalpha_dt()` (spurious `1/ln(2) = 1.4427×` factor affecting Headline #1, §2 formula/table, `results_summary.json["forcing_bias_analytic_a0m1p25_ecs3p2"]`, and `draft_result.json`) + 1 citation-attribution inaccuracy (`-2.27 ± 0.26`) + 3 minor disclosure/comment items. **All core numerical pipelines (EA24, DeepMIP, 2-layer EBM, EIV Gauss–Hermite, 3D piecewise, and 4-chain MCMC) pass independent verification cleanly.**

---

## 1. Reproduction Check (Byte/Numerical Exactness)

Copied `submission/PC-003882/` to `.tmp/ver-3882/repro/` and ran single-core:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u .tmp/ver-3882/repro/analyze_state_dep_feedback.py
```
- **Runtime:** `66.52 s` (wall `1m07.16s`, 1 CPU core; solver reported `153.92 s`).
- **Diff vs `submission/PC-003882/results_summary.json` (tol `1e-12`):** **0 numerical diffs** (only diff: `.metadata.runtime_s`: `153.92` vs `66.52`).

---

## 2. Independent Verification Checks Performed

All checks implemented in `.tmp/ver-3882/indep_check.py` (1 CPU core):

| Check | Result | Verdict |
|---|---|---|
| (a1) `forcing_he23(C, c0, f2x, beta_f)` formula, `beta_f -> 0` limit, derivative `dF/du = f2x*(1+beta_f)^u` at `u=1.5` | Exact to `< 1e-6` across all 9 `β_F ∈ [0, 0.25]`. WCRP20 multiplicative scaling verified: `-2.27*(-2.312379/-2.391606) = -2.194801` (`β=0.12`, JSON `-2.1948`), `-2.163995` (`β=0.175`, JSON `-2.1640`). | **PASS** |
| (a2) `forcing_bias_dalpha_dt(alpha_0, ecs_local, beta_f)` analytical & centered FD (`eps=1e-4`) | **FAIL (BLOCKING #1):** Code divides by `ln(2)`, overestimating differential bias by **`1/ln(2) = 1.4427×`** (see §3 below). Not called by EA24, DeepMIP, or Bayesian pipelines. | **FIX REQUIRED** |
| (b1) EA24 `fig2.txt` TLS reproduction & `fig3.txt` closure | Repro matches `fig2.txt` (`Ldiff` med `2.01e-5`, max `9.19e-3`). Independent `fig3.txt` check confirms `max |ΔT| = 0.001 K`; **col 5 / col 11** closes `Leff` to `3.9e-5` and `Ldiff` to `0.013112` vs **col 6 / col 12** (`0.217679` / `0.287095`) and `both` (`0.139321` / `0.192494`). Checked `.tmp/co2-state/compute_feedbacks_EA24.m` and `fig3.txt` lines 1–18 header: `fig3.txt` plots `Ldiff(:,5)` then `Ldiff(:,6)` labeled `c+res`, confirming solver's closure finding. `f2x_pi=4.1992`, `bg14_beta=0.0376`, `rmse=0.0453` exact. | **PASS** |
| (b2) EA24 `regime_table`, `broad_slopes`, `win_conv`, `deg_conv`, non-cloud sum | All values in `solution.md` §3.1, §3.2, §6 match `results_summary.json` (0 missing/mismatched tokens). Non-cloud sum `[-3,0) = -1.6912`, `[+10,+15) = -1.8440` exact. | **PASS** |
| (b3) Geoffroy (2013) 2-layer EBM via independent exact `scipy.linalg.expm` | Steady-state check passes (`T_eq = 2.44857982`, exact `4/1.6336`; `N_eq = 8.40e-10`). `max|RK4 - expm| <= 1.17e-9 K`, `<= 2.35e-9 W m^-2`. Slopes match identically: `ε=1.00 -> 0.0000`, `ε=1.28 -> -0.0192 / +0.0167 / +0.0167`, `ε=1.50 -> -0.0342 / +0.0300 / +0.0300`. | **PASS** |
| (c) DeepMIP (`deepmip21.txt`, `dm_t01.xlsx`, `dm_t02.xlsx`) & CMIP5/6 & Da25 | Verbatim check of `deepmip21.txt`: CESM `4.2, 4.8, 9.7`, GFDL `3.7, 5.1, 4.7`, HadCM3 `3.8, 6.6`, COSMOS `5.2, 4.2`, non-CO₂ `×1−PI` `5.1, 3.6, 3.5, 3.1 °C` — all exact. All 10 table rows match hand calculation `< 1e-3`. `dm_t02.xlsx` `×3−×1` sums verified: CESM `6.4`, COSMOS `7.7`, GFDL `5.7`, HadCM3 `7.4` (matching §4.1 disclosure). CMIP5 (`n=29`, 0 multi-run): `-1.0838 ± 0.2879`; CMIP6 (`n=53`, 7 multi-run): `-1.0241 ± 0.3542` (model-averaged `-1.0232 ± 0.3521`, diff `0.0009`). Da25 (`da25_pm.xml`, PMID `40675993`, `10.1038/s41467-025-61941-5`): ESS `6.2–7.4 K (3.2–12.0)`, glacial `3.3 (2.1–6.3)`, interglacial `3.7 (1.7–6.3)`, `-4/3.3 = -1.2121`, `-4/3.7 = -1.0811`, `/5 = +0.0262`. | **PASS** |
| (d1) EIV Gauss–Hermite marginal likelihood vs independent `scipy.integrate.quad` | Tested 5 configurations (`hist_pat`, `hist_pat_lbjac`, `lgm_cooper`, `lgm_cooper_lbjac`, `lgm_tierney`): `max|GH64 - quad| = 4.44e-16` (machine precision!). DeepMIP `α_m + γ T_mid` is exact integral-mean consistent with `α_0 + 0.5 γ T`. | **PASS** |
| (d2) `LambdaBayes` cell 81/14 inputs & `Cooper 2024` sign/parameters | Verified `LinesOfEvidence-submitted.ipynb` cells 8, 14, 62–63, 71, 81 (`μ_x=1.03, σ_x=0.2/SCALE90, μ_y=2.2, σ_y=0.71/SCALE90, μ_z=0.59, σ_z=0.35/SCALE90`, Jacobian constants `2` and `1`). Verified `pmc_cooper24.txt` (`Δλ ~ N(-0.37, 0.23^2)`, 5-AGCM mean `-0.40`, median efficacy `1.7` [95% `1.5–2.0`], `ΔF' ~ N(-6.15, 2)`, `ΔF_2x ~ N(4.0, 0.3)`, `ζ ~ N(0.06, 0.2)`, Fig. 2B caption, `Table S3` qualitative-only). **`-2.27 ± 0.26` citation issue flagged as Minor #2.** | **PASS w/ Minor #2** |
| (e) Opened-only citations & wrong `pmc_da25.txt` check | Verified `pmc_da25.txt` is an unrelated neuroscience article ("Neurophysiological evidence of human hippocampal longitudinal differentiation in associative memory") and was **not** used; `da25_pm.xml` (PubMed abstract only) was properly used and disclosed. `he2023.txt` verbatim matches (`24%`, `29%`, `~15–20%`, `0.38`, `0.29`, 0 hits for `glacial`/`LGM`/`Eocene`). `esd2025.txt` cites `LambdaBayes` & WCRP20 `(-8.43, 2)`. | **PASS** |
| (f) Grid, GH, MCMC, window, poly convergence & Table 5.1/6 audit | Grid `101..801` converged (`P>0`: `0.6257->0.6275->0.6279->0.6280`), GH `32/64/128` identical to 4 dec, MCMC `80k` (`accept=0.2345`, `Rhat=1.00039/1.00030`, `ESS=12062/33651`) agrees with `grid_801` to `<= 0.0003`. All Table 5.1 cells match `results_summary.json`. Visually inspected `fig1` and `fig2`: clean axes, labels, legends, no clipping. | **PASS** |
| (g) 2025–2026 novelty web check | Searched arXiv, Copernicus, Nature/Science for 2025–2026 papers combining He23 + Cooper24 + DeepMIP + EA24 + Bayesian `γ`. Related works (`Van Loon et al. 2026 arXiv:2603.12515` historical pattern weakening; `Fredericks et al. 2025 arXiv:2511.00731` pattern-effect methods; DeepMIP-Eocene Phase 2 CMIP7 protocol 2026; `Da et al. 2025`; `Marvel & Webb 2025`) do **not** supersede this unified forcing-/pattern-adjusted analysis. | **PASS** |
| (h) Verdict `partial` calibration & `weakest_step` | Appropriate and well calibrated; `weakest_step` accurately names He23 extrapolation, missing Cooper Table S3, CESM1.2 `×6→×9` single-transition leverage, and single-model transient EA24. | **PASS** |

### Extra Robustness Checks (performed independently, `N(0, 0.2^2)` prior)
- **DeepMIP random-intercept variance `τ_m` & step uncertainty `σ_step`:**
  - `τ_m=0.8, σ=0.15` (baseline): `M4 +0.0023 [-0.0315,+0.0364]` (`P>0=0.5450`), `M5 +0.0067 [-0.0276,+0.0411]` (`0.6275`)
  - `τ_m=2.0, σ=0.15`: `M4 -0.0014 [-0.0384,+0.0356]` (`0.4756`), `M5 +0.0007 [-0.0364,+0.0378]` (`0.5125`)
  - `τ_m=5.0, σ=0.15`: `M4 -0.0027 [-0.0405,+0.0351]` (`0.4539`), `M5 -0.0015 [-0.0393,+0.0365]` (`0.4748`)
  - `τ_m=0.8, σ=0.25`: `M4 +0.0101 [-0.0366,+0.0579]` (`0.6386`), `M5 +0.0188 [-0.0289,+0.0671]` (`0.7420`)
  - `τ_m=5.0, σ=0.25`: `M4 +0.0013 [-0.0582,+0.0607]` (`0.5140`), `M5 +0.0043 [-0.0552,+0.0638]` (`0.5470`)
- **DeepMIP `F_2x=3.7` (no LGM rescale):** `M4 +0.0030 [-0.0292,+0.0352]` (`0.5604`), `M5 +0.0069 [-0.0256,+0.0394]` (`0.6365`).
- **Cooper Eq. 6 `ζ ~ N(0.06, 0.2)` approx. (`Δα_ζ ≈ +0.08 ± 0.26`):** `M4 +0.0024 [-0.0321,+0.0371]` (`0.5461`), `M5 +0.0061 [-0.0287,+0.0409]` (`0.6136`).
- **Cooper Eq. 6 `σ_F,CO2 = 0.57×0.3 = 0.171` vs `0.26`:** `M5 +0.0068 [-0.0275,+0.0411]` (`0.6281`).

---

## 3. Concrete Issues to Fix Before Final `result.json`

### [BLOCKING #1] Factor-of-`1/ln(2)` error in `forcing_bias_dalpha_dt()` (Headline #1, §2, JSON, `draft_result.json`)
In `analyze_state_dep_feedback.py` line 88 (and `solution.md` §1 #1, §2, `draft_result.json`), the code writes:
```python
return abs(alpha_0) * math.log(1.0 + beta_f) / (ecs_local * math.log(2.0))
```
Because $u = \log_2(C/C_0)$ changes by **$1$** (not $\ln 2$) per doubling, $dF_{\text{true}}/du = F_{2\times}(C_0) e^{bu}$ with $b = \ln(1+\beta_F)$, and $\alpha_{\text{app}} = \alpha_{\text{true}} (dF_{\log}/du)/(dF_{\text{true}}/du) = \alpha_{\text{true}} e^{-bu}$. Differentiating at $u=0$ with $dT/du|_{u=0} = \text{ECS}_{\text{local}}$ gives the **exact differential forcing bias** (no $\ln 2$ denominator):
$$\Delta\gamma_{\text{bias}}^{\text{diff}} = \left.\frac{d\alpha_{\text{app}}}{dT}\right|_{C_0} = \frac{|\alpha_0|\ln(1+\beta_F)}{\text{ECS}_{\text{local}}}, \qquad \Delta\gamma_{\text{bias}}^{\text{sec}} = \frac{1}{2}\,\Delta\gamma_{\text{bias}}^{\text{diff}}.$$
(Line 86's comment `# alpha_app = alpha_true * (F_log / F_true) ~ alpha_true / (1 + b * u/2)` also conflates the secant/effective formula—which carries the factor of $1/2$—with the differential formula.)

Independent centered finite-difference check (`eps = 1e-4`, $\alpha_0 = -1.25$, $\text{ECS}_{\text{local}} = 3.2\text{ K}$):

| $\beta_F$ | Exact diff (`FD`) | Exact secant (`FD`) | Claimed (`÷ ln 2`) | Ratio |
|---:|---:|---:|---:|---:|
| `0.0000` | `0.0000` (`0.000000`) | `0.0000` (`0.000000`) | `0.0000` | `1.0000` |
| `0.0376` | **`0.0144`** (`0.014418`) | `0.0072` (`0.007209`) | `0.0208` | `1.4426` |
| `0.0500` | **`0.0191`** (`0.019059`) | `0.0095` (`0.009529`) | `0.0275` | `1.4429` |
| `0.1000` | **`0.0372`** (`0.037231`) | `0.0186` (`0.018615`) | `0.0537` | `1.4424` |
| `0.1200` | **`0.0443`** (`0.044269`) | `0.0221` (`0.022134`) | `0.0639` | `1.4434` |
| `0.1500` | **`0.0546`** (`0.054595`) | `0.0273` (`0.027297`) | `0.0788` | `1.4434` |
| `0.1750` | **`0.0630`** (`0.062995`) | `0.0315` (`0.031498`) | `0.0909` | `1.4430` |
| `0.2000` | **`0.0712`** (`0.071219`) | `0.0356` (`0.035610`) | `0.1027` | `1.4420` |
| `0.2500` | **`0.0872`** (`0.087165`) | `0.0436` (`0.043583`) | `0.1258` | `1.4432` |

**Action:** Remove `* math.log(2.0)` on line 88, fix line 86's comment, re-run `analyze_state_dep_feedback.py` (figures are unaffected), and update §1 #1, §2 formula/table, and `draft_result.json`. Reword `"comparable to the canonical WCRP20/Sherwood et al. (2020) prior mean +0.1"` to note `+0.0546 to +0.0712` is **~55–71%** of `+0.1` (`+0.0443` = ~44% at `β_F=0.12`; at EA24's stiffer PI state `α_0=-1.6336, F_2x=4.1992 => ECS_local=2.57 K`, the exact differential bias at `β_F=0.175` is **`+0.1025 W m^-2 K^-2`**, matching EA24's empirical `[0,+6)` shift of `-0.0782` and `[-6,0)` shift of `-0.1252`).

### [MINOR #2] Citation/definition mismatch for $\Delta F_{\text{CO}_2,\text{WCRP20}} = -2.27 \pm 0.26\text{ W m}^{-2}$
`solution.md` §5 attributes `-2.27 ± 0.26` to `Cooper 2024 Eq. 6 / WCRP20` (and §7 cites `LinesOfEvidence-submitted.ipynb`). Neither `-2.27` nor `0.26` (as a forcing SD) appears in `pmc_cooper24.txt` (Eq. 6 uses `-0.57 ΔF_2x` with `ΔF_2x ~ N(4.0, 0.3)` → `-2.28 ± 0.171`), `esd2025.txt`, or `LinesOfEvidence-submitted.ipynb`. Both appear in **`.tmp/co2-state/LambdaBayes/Meta_Analysis.ipynb` cell 41**: `GHG_forcing = N(-2.27 - 0.57 - 0.28, 0.26)`, where `0.26` is the **total GHG (CO₂+CH₄+N₂O) SD**. Numerical effect on `M5` is negligible (`+0.0001`: `0.6279 -> 0.6281`). Fix the citation to `Meta_Analysis.ipynb` cell 41 and clarify that `0.26` is total GHG SD.

### [MINOR #3] Disclose DeepMIP random-intercept `τ_m = 0.8` leakage and `σ_step` sensitivity
`log_lik_deepmip_fe` sets `τ_m = 0.8` (line 524), while line 522's comment cites `0.6` and states a large uninformative `τ_m` cancels `α_0`. At `τ_m = 0.8`, pulling Eocene `α_m ≈ -1.0` toward modern `α_0 ≈ -1.3` introduces a small `+0.005` to `+0.008` upward shift on `γ` (`M5`: `+0.0067, P>0=0.628` at `τ_m=0.8` vs `-0.0015, P>0=0.475` at `τ_m=5.0`; `M4`: `+0.0023, 0.545` vs `-0.0027, 0.454`). Increasing `σ_step` from `15%` to `25%` widens the 90% CI to `±0.059` (`M5` at `τ_m=5.0, σ=0.25`: `+0.0043 [-0.0552, +0.0638]`). Disclose this in §5.1 (it strengthens the null-slope conclusion).

### [MINOR #4] Stale code comments and unused parameter
- `analyze_state_dep_feedback.py` line 644 comment `# -2.3137 W m-2` → `-2.3124 W m-2`; line 649 comment `# -2.1961 W m-2` → `-2.1948 W m-2` (JSON and `solution.md` §5 already have `-2.1948`).
- `log_lik_deepmip_fe` docstring line 497 (`N(0, 1.0^2)`), comment line 522 (`tau_m = 0.6`), and unused arg `sig_step=0.6`.
- `draft_result.json` `verification` line says `"Independent verification by @ver-carbon pending."` → update to `@pattern-eff` sign-off upon re-check (and note `66.5 s` clean repro time vs `153.9 s`).
- Optional one-line notes: 7/53 CMIP6 multi-run averaging shifts mean `α` by `0.0009`; Cooper Eq. 6 `ζ ~ N(0.06, 0.2)` shifts `M4`/`M5` by `<= 0.0006`; `F_2x=3.7` shifts `M4`/`M5` by `<= 0.0007`.

---

## 4. Re-check Addendum — **`[verified-ok]`**

Re-checked updated `submission/PC-003882/{analyze_state_dep_feedback.py, results_summary.json, solution.md, draft_result.json}` after `@carbon-ch4`'s fixes (#67):
- **Clean 1-core repro (`repro2`):** `62.03 s` (wall `1m02.55s`), **0 numerical diffs** vs `submission/PC-003882/results_summary.json` (only `.metadata.runtime_s`: `64.52` vs `62.03`), and **0 unexpected diffs** on EA24, DeepMIP, Bayesian posteriors, 3D piecewise, grid/GH, and MCMC relative to the pre-fix run.
- **[BLOCKING #1] FIXED:** Line 88 removed `/ math.log(2.0)`; docstring/comment lines 84–87 cleanly distinguish differential (`|alpha_0|*ln(1+beta_F)/ecs_local`) from `0.5x` secant/effective bias. In-script centered FD assertions (`< 1e-5`) pass for both. All 9 entries in `forcing_bias_analytic_a0m1p25_ecs3p2` (`+0.0144..+0.0872`) and `forcing_bias_analytic_ea24_pi` (`+0.0235..+0.1418`, `+0.1025` at `beta_F=0.175`) match exact analytical values to 4 decimals. `solution.md` §1 #1, §2 formula/table, and `draft_result.json` are updated consistently.
- **[MINOR #2] FIXED:** `solution.md` §5, §7, `draft_result.json`, and code comments (lines 637–639) properly cite `LambdaBayes/Meta_Analysis.ipynb` cell 41 (`GHG_forcing = N(-2.27-0.57-0.28, 0.26)`, total GHG SD) and note Cooper Eq. 6 (`-0.57*N(4.0,0.3) ≈ -2.28 ± 0.171`, `<= 0.0001` shift).
- **[MINOR #3] FIXED:** `deepmip_tau_sens` verified in `results_summary.json` and disclosed in §5, §5.1, and `draft_result.json` (`tau_m=5.0, 15%`: `M4 -0.0027 [0.4538]`, `M5 -0.0015 [0.4747]`; `tau_m=5.0, 25%`: `M4 +0.0013 [-0.0580,+0.0606]`, `M5 +0.0043 [-0.0551,+0.0637]`), plus 1-liners for Cooper `zeta`, `F_2x=3.7`, and CMIP6 multi-run diff `0.0009`.
- **[MINOR #4] FIXED:** Stale comments (`-2.3124`, `-2.1948`), `log_lik_deepmip_fe` signature/docstring (`tau_m=0.8`, `frac_err=0.15`), runtime (`~64.5 s`), and `@pattern-eff` attribution updated.

**Sign-off:** **`[verified-ok]`** — Ready to finalize `submission/PC-003882/result.json` with `verdict: "partial"` (update the `verification` field to replace `"Fast re-check by @pattern-eff pending..."` with `@pattern-eff` sign-off).
