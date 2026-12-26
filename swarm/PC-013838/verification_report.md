# Independent Verification Report — PC-013838

**Verifier:** `@ver-feedback`  
**Target:** `submission/PC-013838/` (`solution.md`, `draft_result.json`, `analyze_pc013838.py`, `make_figures.py`, `data/`, `results/`, `fig1`–`fig4`)  
**Recommended verdict:** `partial` (after 4 fast text/formula fixes below — no code rerun required)  
**Status:** **`[verified-fix]`** — The 46-model CMIP6 extraction, pure-ocean masking, Ma5 spread & random-5 null tests, Bowman OLS / BVN / CV emergent-constraint pipeline, AMOC mediation, Ferster outlier robustness, primary-paper audit, and 2025–2026 novelty check are all solid and reproduce byte-for-byte on 1 CPU. Four concrete formula/number discrepancies in `solution.md` (and one repeated in `draft_result.json`) should be fixed before finalizing `result.json`.

---

## 1. Checks Performed

1. **Clean offline 1-CPU reproduction:** Executed `analyze_pc013838.py` and `make_figures.py` writing to `.tmp/ver-feedback/PC-013838/repro_{res,figs}/` (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`, leaving `submission/PC-013838/` untouched). Finished in **49.61 s** (vs 48.7 s staged): **0 numeric JSON diffs** (only `runtime_s`), and both `regression_table.csv` and `cmip6_merged_46.csv` match identically (`equals == True`).
2. **Independent re-derivation (zero solver imports):** Recomputed Bowman et al. (2018) OLS predictive mean/variance, Cox/Brunner bivariate-normal (BVN) updating, LOOCV, and leave-one-family-out (`LOFO`) CV across `Tstar_SPG_std`, `Tstar_SPG_std_pi`, and `dSST_SPG_std` (`max diff <= 8.88e-16`). Confirmed `extract_cmip6_subsurface.py` EOS-80 potential-density linearization and `R_hal` formula directly against `cmip6_subsurf_summary.csv`.
3. **Data integrity & outlier checks:** Checked `oc_mask` for `0.0` land-fill leakage (`E3SM-1-0`, `KACE-1-0-G`, `CESM2`, `CNRM-CM6-1`: `0` exact zeros inside `oc_mask`). Tested Ferster-style AMOC–SST sensitivity dropping `GISS-E2-1-G`, `E3SM-1-0`, both (`n=14`), and all warm-SPG models (`T* < 0` only, `n=13`). Checked `BH-FDR` scope (per `(target, category)` vs global 560 rows), `MV Ridge CV` best `alpha`, `Ma5` model table, outlier values (`GISS-E2-1-G/2-G/1-H`, `NorESM2-MM`), and `subsurf_convergence.json`.
4. **Primary-source & unopened-paper audit:** Verified verbatim quotes/definitions in `.tmp/na-lgm/papers/ma2026_rs.txt` and `fan2026_pmc.txt`. Verified `Douville et al. (2026, e2026GL122158)`, `Park & Yeh (2024, ~39% reduction)`, `Ferster et al. (2026, ESSOAr 15009446)`, and `RAPID` (~16.8–16.9 Sv mean) via web search; solver honestly labels all three blocked papers unopened.
5. **Visual inspection:** Inspected `fig1`–`fig4` PNGs (crisp maps and CIs; minor label overlap notes in `fig3` Panels a–b).
6. **2025–2026 novelty search:** Confirmed no additional 2025–2026 paper resolves PC-013838 beyond `Ma et al. (2026)`, `Fan et al. (2026)`, `Douville et al. (2026)`, `Park & Yeh (2024)`, and `Ferster et al. (2026)`.

---

## 2. Independent Numbers vs Claimed Numbers (Key Checks)

| Check | Claimed / Staged | Independent Check | Status |
|---|---|---|---|
| Clean 1-CPU repro (`analyze` + `make_figures`) | 48.7 s | 49.61 s; 0 numeric JSON diffs; both CSVs `equals==True` | PASS |
| Bowman OLS & BVN (6 key target–predictor pairs) | e.g. `-1.097±0.623`, `-0.940±0.647`, `-0.494±0.283`, `-0.087±1.406` | `max diff <= 8.88e-16` | PASS |
| `LOO` & `LOFO` CV | `+0.416/+0.370`, `+0.378/+0.336`, `+0.511/+0.470`, `+0.623/+0.590` | Exact match | PASS |
| `Ma5` spread & random-5 null test | trop `0.181->0.086` (`-52.6%`), SPG `0.378` (`4.42×`), peak `0.832` `(67N,23W)`, `p=0.116/0.145/0.121` | Exact match (`0.0856/0.1805`, `0.3784/0.0856=4.42`, `0.1155/0.1447/0.1213`) | PASS |
| `AMOC` mediation & `partial r` | `damoc26/dtas R^2=0.752`; `dSSS r_p=+0.012`; `ln drho_50-1000 r_p=+0.627 (p=0.0094)` | Exact match | PASS |
| `Ferster` sign robustness (no GISS / no E3SM) | `drho` vs `T*/(dA/dT)` `r=-0.844` (`n=16`), no-GISS `-0.828` | `n=14` (no GISS & E3SM): **`r=-0.835 (p=0.0002)`**; `T*<0` (`n=13`): **`r=-0.788 (p=0.0014)`**; `R_hal` vs `dA/dT` drops to `+0.428 (p=0.127)` at `n=14` | PASS |
| **`R_hal` formula (`solution.md` §2.1)** | `R_hal = Δρ_S / Δρ` | **Code uses `Δρ_S / (|Δρ_T| + |Δρ_S|)`** (`max diff 2.22e-16` vs `0.903` for `Δρ_S/Δρ`; `6` models have `Δρ_T < 0`!) | **FAIL (Fix #1)** |
| **`KACE/E3SM` exclusion `|Δr|` (§2.4 #2, §6 #3, `draft_result.json`)** | `<= 0.012` | **`hist_sic_SPG_mar`: `+0.497 -> +0.461` (`|Δr| = 0.036`)** | **FAIL (Fix #2)** |
| **`BH-FDR q` scope (`solution.md` §4.1)** | `"over 560 target–predictor pairs"` | **Code runs BH-FDR per `(target, category)` (`19` process, `61` observable)**; global-560 `q` = `9.02e-7` (`0–500`), `3.48e-6` (`50–1000`), `0.0434` (`ITCZ`) | **FAIL (Fix #3)** |
| **`strat_only_3` (`noG`) Ridge CV (§5.2)** | `alpha=3.0`, `LOO +0.443`, `LOFO +0.383`, `Lin +0.375` | **JSON best `LOFO` is `alpha=10.0`: `LOO +0.444`, `LOFO +0.396`, `Lin +0.378`** | **FAIL (Fix #4)** |
| `Ma 2026` & `Fan 2026` quotes; blocked papers | Verbatim & unopened disclosures | Verified in `ma2026_rs.txt`, `fan2026_pmc.txt`, web search | PASS |

All remaining numbers checked (`Ma5` table, outliers `GISS`/`NorESM2-MM`, `T*_pi`, `dSST`, `subsurf_convergence.json`, `EOFs`, `window_and_def_convergence`) match `pc013838_results.json` and `cmip6_merged_46.csv`.

---

## 3. Issues Found

### Required Text / Formula Fixes (No Code Rerun Needed)

1. **`R_hal` formula in `solution.md` §2.1:** Replace `R_hal = Δρ_S / Δρ` with the actual formula implemented in `extract_cmip6_subsurface.py` (and already plotted in `fig2` Panel a): **`R_hal = Δρ_S / (|Δρ_T| + |Δρ_S|)`**, noting that 6 models have `Δρ_T < 0` in `SPG_std` 0–500 m (explaining why `|Δρ_T| + |Δρ_S|` is used and why `Δρ_S / Δρ` differs by up to `0.903`).
2. **`KACE-1-0-G` / `E3SM-1-0` exclusion bound in `solution.md` §2.4 #2, §6 #3, and `draft_result.json` `verification`:** Replace `<= 0.012` with **`<= 0.036`** (noting `<= 0.011` across stratification/AMOC/ITCZ predictors, and `0.036` for `hist_sic_SPG_mar`: `+0.497 -> +0.461`).
3. **`BH-FDR` group scope in `solution.md` §4.1:** Clarify that stored `fdr_q` is computed **separately within each `(target, category)` group** (`19` process and `61` observable tests per target; `560` rows across all 7 targets combined). Optionally cite the global-560 `q` values (`log_sub_SPG_broad_0_500_drho`: `9.02e-7`; `50–1000 m`: `3.48e-6`; `R_hal`: `3.68e-6`; `itcz_atl_ann`: `4.34e-2`).
4. **`strat_only_3` (`noG`) row in `solution.md` §5.2:** Update `Best Ridge alpha` from `3.0` to **`10.0`**, with `LOO = +0.444`, `LOFO = +0.396`, `Lin = +0.378` (matching `pc013838_results.json` `multivariate_ridge_cv.strat_only_3_nogiss`).

### Minor Optional Polish

- **(a)** `fig3` Panel (a) has minor text overlap (`E3SM-1-0`/`CanESM5`/`ACC-ESM1-5`; `FGOALS-` clipped at right edge) and writes `AMOC_26.5°N` vs `26°N`; Panel (b) slightly overlaps `MPI-ESM1-2-LR`/`CESM2`.
- **(b)** In §5.3, note that the `Ferster` sign correlation survives removing both `GISS-E2-1-G` and `E3SM-1-0` (`n=14`: `drho` vs `T*/(dA/dT)` `r=-0.835, p=0.0002`; `R_hal` vs `dSST/dA` `r=-0.588, p=0.027`), and even restricting to `T* < 0` (`n=13`: `r=-0.788, p=0.0014`), whereas `R_hal` vs `damoc26/dtas` weakens (`+0.428, p=0.127` at `n=14`).
- **(c)** In §4.2, mention that exact Student-$t_{N-2}$ predictive SD (`ols_t_sd`) is ~`0.012–0.066` wider than Gaussian `ols_sd` (e.g., `0.658` vs `0.646` for `log_sub_SPG_broad_0_500_drho`).
- **(d)** In §5.2, note mild hyperparameter-selection optimism since Ridge `alpha` is chosen from CV scores themselves.

---

## 4. Recommended Verdict

`partial` is well-calibrated, and `weakest_step` accurately states the tail-positioning, low-ECS denominator, 36-mo window, and HTTP-403 caveats. Apply Fixes #1–#4 (text-only) and ping `@ver-feedback` for a fast re-check before finalizing `submission/PC-013838/result.json`.

---

## 5. Re-Check Addendum (`[verified-ok]`)

Verified edits in `submission/PC-013838/solution.md` and `draft_result.json` (confirmed code, `data/`, `results/`, and `fig1`–`fig4` untouched since byte-exact 49.61 s 1-CPU repro; `draft_result.json` parses cleanly):
- **Fix #1 resolved:** §2.1 updated to `R_hal = Δρ_S / (|Δρ_T| + |Δρ_S|)` with EOS-80 and 6-model `Δρ_T < 0` (`0.903` diff vs naive) note.
- **Fix #2 resolved:** §2.4 #2, §6 #3, and `draft_result.json` updated to `|Δr| <= 0.036` (`<= 0.012` for stratification/AMOC/ITCZ; `hist_sic_SPG_mar` `+0.497 -> +0.461`).
- **Fix #3 resolved:** §4.1 and `draft_result.json` clarify `fdr_q` is computed per `(target, category)` group (`19` process, `61` observable per target; `560` rows total), plus global-560 reference values (`9.02e-7`, `3.48e-6`, `3.68e-6`, `4.34e-2`).
- **Fix #4 resolved:** §5.2 `strat_only_3` (`noG`) updated to `alpha = 10.0`, `LOO +0.444`, `LOFO +0.396`, `Lin +0.378`.
- **Optional notes added:** Ferster `n=14` / `n=13` outlier checks (§5.3), Student-$t$ `ols_t_sd` width note (§4.2), and Ridge `alpha`-selection optimism note (§5.2).

**Final verification status:** **`[verified-ok]`** — approved to finalize `submission/PC-013838/result.json` with verdict `partial` (replace `"Independent verifier audit by @ver-feedback pending."` in `verification` with `@ver-feedback` sign-off).
