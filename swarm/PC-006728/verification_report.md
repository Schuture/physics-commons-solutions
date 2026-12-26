# Independent Verification Report — PC-006728

**Verifier:** `@ver-theory`  
**Target:** `submission/PC-006728/{solution.md, draft_result.json, models.py, prepare_data.py, run_stage*.py, make_figures.py, data/, results/, figures/fig1–fig4.png}`  
**Recommended verdict:** `[verified-fix]` (**1 real blocking code/bound-clipping bug** affecting `rate_logistic` on `brazil_gdp_2010` and `usa_gdp_2013`, causing a `+266.8` LRT swing on `brazil_gdp_2010` from `-142.6` to `+124.2`; core Brazil AIDS 2010, panel, ablation, spatial GP/CAR, IS, CV, bootstrap, SBC, US COVID-19, and USA roads findings all PASS independent verification cleanly!).  
**Recommended final problem verdict (after fix):** `partial`.

---

## 1. Checks Performed

1. **Zero-import independent re-derivation** (no imports from `models.py`):
   - Refit Brazil AIDS 2010 ($N=5{,}565$) `nb2_het` `power`, `quadratic`, `rate_logistic`, `affine_pos`, `threshold_hard` (`eta=1e-4`), `ZINB2-het` (`rl`), `y>0` ablation ($N=1{,}812$: Poisson, Leitão LogNormal-het, Barthelemy NLS), and `in_aids_dat` ablation ($N=4{,}372$);
   - Rebuilt Matérn-3/2 `lrGP100` basis from scratch and verified exact Laplace marginal log-likelihoods (`power`, `quadratic`) and independent Importance Sampling (`S=2000`);
   - Verified 1D Laplace vs exact `scipy.integrate.quad` (`-3.1965` vs `-3.1904`, diff `-0.0062`);
   - Cold-start holdout check on `UF-27` CV largest fold (`SP`, $n=645$) confirming zero warm-start leakage (`dOOS q = +3.90, rl = +8.25`);
   - Independently evaluated saved `US COVID Dec 2020` `NB2-het` and `ZINB2-het` parameters (`dLL = +35.2660` exact);
   - Independently verified `brazil_gdp_2010` and `usa_gdp_2013` `lrGP` `rate_logistic` fits after lifting the `theta <= 10.0` bound (caught the blocking bug below!).
2. **Full JSON & bound-hit audit across all 6 `results/*.json` files:** Checked every claim in `solution.md` and `draft_result.json`, scanned all fits for active parameter bounds (`rate_logistic`, `leroux_car`, `lrGP`), and audited `models.py` (likelihoods, Woodbury/Sylvester continuous GP, Laplace, IS, Leroux-CAR, Moran's $I$, Dunn–Smyth residuals, CV block SEs).
3. **Data provenance & raw TabNet checks:** Verified `data/*.csv` row counts, totals, zero fractions, and `pop < 10,090` counts; cross-checked raw `.tmp/urban-scale/raw/{aids,externalCauses,gdp,population}-*.dat` `Total` and `XX0000` rows.
4. **Figure reproduction & visual inspection:** Copied `submission/PC-006728/` to `.tmp/ver-theory/PC-006728/sub/`, ran `make_figures.py` (`4.27 s`, 1 CPU) — **byte-for-byte identical** across all 4 PNGs (`fig1`–`fig4`). Visually inspected all 4 PNGs (crisp, legible, zero overlapping text).
5. **Opened-paper & novelty check:** Checked exact quotes inside `.tmp/urban-scale/` (`arxiv_1604.02872.txt`, `arxiv_1908.11549.txt`, `arxiv_2006.14140.txt`, `arxiv_2501.01395.txt`, `arxiv_2603.30021.html`) and ran web checks for 2023–2026 prior art (including `arXiv:2603.30021` Marquis & Barthelemy 2026).

---

## 2. Independent Numbers vs. Claimed Numbers

| Check | Claimed | Independent | Match? |
|---|---:|---:|---|
| TabNet BR AIDS 2010 (`mun + ign = Total`) | `12,105 + 46 = 12,151` | `12,105 + 46 = 12,151` | Exact |
| Omitted `in_aids_dat=0` (`N=1,193`, 1996–2012 sum) | `0` deaths, med pop `4,506` | `0`, med `4,506.0` (max `37,932`) | Exact |
| `pop < 10,090` (`N`, pos, deaths) | `2,522`, `254`, `285` | `2,522`, `254`, `285` | Exact |
| BR AIDS 2010 `nb2_het` `power / quad / rl` (`ll`) | `-5317.66 / -5309.49 / -5300.67` | `-5317.6557 / -5309.4874 / -5300.6684` | Exact |
| `affine_pos` / `thresh_hard` (`eta=1e-4`) `ll` | `-5551.81 / -5479.79` | `-5551.8080 / -5479.7875` | Exact |
| `y>0` (`N=1,812`): Pois / Leitão LN-het / Barthelemy NLS | `1.044 / 0.612 / -1.008, 0.992` | `1.0442 / 0.6123 / -1.0079, 0.9918` | Exact |
| `in_aids_dat` (`N=4,372`) `nb2_het`: `beta`, `b2` | `1.257`, `+0.0027` | `1.2567`, `+0.00265` (`LRT=0.086`) | Exact |
| `ZINB2-het` (`rl`, deg=1) `dLL` BR AIDS 2010 | `+0.17` | `+0.1545` (saved `+0.1706`) | Exact |
| `lrGP100` `power` / `quad` Laplace `ll` (zero-import) | `-5040.9269 / -5021.9379` | `-5040.926940 / -5021.937889` (`diff 0.00`) | Exact |
| `lrGP100` `power` IS (`S=2000`, indep) | `-5040.9104` (saved) | `-5040.8959` (`is-lap=+0.0311`, ESS `83.9%`) | Exact |
| `lrGP400` `quad` `b2, z, p` & `M600-M400` `rl` | `-0.0327±0.0044, -7.48, 7.4e-14; -0.08` | `-0.03267±0.00437, -7.48, 7.35e-14; -0.085` | Exact |
| `CAR-del` 2010 `LRT_q / LRT_rl` & 96–12 pool | `31.68 / 35.00`; `16.18 / 53.98` | `31.67 / 34.99`; `16.18 / 53.98` | Exact |
| `US COVID Dec 2020 ZINB2-het` `dLL` | `+35.27` | `+35.2660` | Exact |
| `make_figures.py` (`fig1`–`fig4`) | 4 PNGs | 4/4 byte-for-byte identical (`4.27 s`) | Exact |
| **`BR GDP 2010 lrGP150_rate_logistic` `LRT_sp`** | **`-142.6` ("fails completely")** | **`+124.22` (`ll=-67,911.16` vs saved `-68,044.56`!)** | **BLOCKING BUG #1** |
| **`USA GDP 2013 lrGP60_rate_logistic` `LRT_sp`** | **`+10.11` (clipped at `10.0`)** | **`+10.37` (`ll=-3,608.78` vs saved `-3,608.91`)** | **BLOCKING BUG #1** |

All other numbers verified from JSONs (`stage1`, `stage1c_polish`, `stage2a_aids_panel`, `stage2a_pool_car`, `stage2b_ext_us_cont`, `stage3_cv_boot_sbc_conv`) match `solution.md` cleanly.

---

## 3. Literature & Novelty Check

- **Leitão et al. (2016, `1604.02872`):** `β = 0.61`, `β = 1.04`, `AIDS: N = 1812` — verbatim match.
- **Barthelemy (2019, `1908.11549`):** `β̂ = 0.74 (r² = 0.81)`, `a = -1.009, b = 0.00010, β̂ = 0.99 (r² = 0.93)`, `Pc = 10,090` — verbatim match.
- **Altmann (2020, `2006.14140`):** `Brazil AIDS 4,328`, `0.77`, `1.16 / 1.17 / 1.16`, cites `github.com/edugalt/scaling` — verbatim match.
- **Loureiro et al. (2025, `2501.01395`):** Explicitly defers zero disease counts and spatial correlation of elasticities (`"beyond the scope of this study"`) — verbatim match.
- **Marquis & Barthelemy (2026, `2603.30021`):** `"Urban scaling and the dynamics of individual cities"` (cross-sectional vs longitudinal) — verified via HTML + web search.
- **Prior-art search:** No missed 2023–2026 paper already performs the full zero-retained, heteroscedastic, spatial-GLMM (IS-verified `lrGP` + `CAR`), `1,193`-omission forensic audit, SBC spatial-$H_0$ calibration, and multi-indicator/multi-country comparison.

---

## 4. Issues Found

### Blocking (1 code bug + quick partial rerun on 2 continuous datasets)

1. **Hardcoded `rate_logistic` upper bound `theta[0], theta[1] <= 10.0` (`models.py:114-115` and `models.py:322`) clips `brazil_gdp_2010` and `usa_gdp_2013`:**
   - `models.py:114-115` applies `np.clip(theta[0/1], -20.0, 10.0)` and `models.py:322` sets bounds `[(-22.0, 10.0), (-22.0, 10.0), ...]`.
   - For **`brazil_gdp_2010`** (`gdp` in thousand BRL, `x0 = 12,275.6`), `log(y / (x/x0))` has **min `10.24`, median `11.70`, max `15.11`** — strictly above `10.0`! All four `brazil_gdp_2010` `rate_logistic` fits (`lognormal_het`, `lognormal_z`, `gamma_het`, and `lrGP150`) slammed directly into `10.0` (`[10.0, 10.0, ...]` or `[9.496, 10.0, ...]`), creating the spurious **`LRT_sp = -142.6`** (`"Monotone rate_logistic fails completely"`).
   - **Independent unclipped refit** (`bounds (-25, 25)`):
     - `brazil_gdp_2010 lrGP150_rate_logistic`: `ll = -67,911.160` (vs saved `-68,044.561`), **`LRT_sp(rl) = +124.22`** (a **`+266.8`** swing!), `params = [11.9221, 12.6800, 2.0535, -0.3854, -1.8684, 0.1768, -0.6122]`, `xc = 95,692`. It actually **beats `quadratic` (`+116.55`)**, while still losing to `piecewise` (`+139.41`, $\Delta\ell = 7.59$) because of the real U-shape dip (`13.15 -> 10.94 -> 27.67 kBRL/cap` across pop bins).
     - `usa_gdp_2013 lrGP60_rate_logistic`: `ll = -3,608.776` (vs saved `-3,608.908`), **`LRT_sp(rl) = +10.37`** (vs `10.11`), `params = [9.4910, 10.0574, 1.3387, -0.4154, -3.1038, -0.1431, -1.4186]`, `xc = 1,204,221`.
   - **Fix required:** Remove the `10.0` cap in `models.py:114-115` and `models.py:322` (e.g., `(-25.0, 25.0)`), rerun just `brazil_gdp_2010` and `usa_gdp_2013` to update `results/stage2b_ext_us_cont.json` (~1 min), update `fig2` if any bar uses `BR GDP rl` (check: `fig2(B)` plots `*continuous = quad`, so likely unchanged), and revise `solution.md` (§1 #6, §6.2 table) and `draft_result.json` (`claim`). *(Note: Brazil AIDS, Brazil Ext, and US COVID-19 are completely unaffected — none touched the `10.0` bound.)*

### Minor (text-only polish in the same pass)

1. **§6.2 table column label & §1 #6 rates:** Clarify that `r0 -> r1` and `xc` in §6.2 (`BR Ext`, `US COVID`) are **non-spatial `nb2_het`** estimates, whereas `LRT` is **spatial `lrGP`** (in `GP120`, `US COVID May/Jul 2020` `xc` drifts to `74.2M / 9.9M` and conditional `u=0` rates differ from marginal empirical rates). Also verify/label the binning source for `§1 #6` `"May 2020 rate 2.2 -> 29.5/100k"` (fixed bins `[0,10k,50k,200k,1M,20M]` give `5.0 -> 30.2`, deciles give `2.1 -> 25.3`).
2. **`lrGP100` `N=4,372` ablation (`§1 #2`, `§5.1`, `draft_result.json`):** Note alongside `LRT_q` dropping `38.0 -> 5.4` that `LRT_rl` also drops from **`39.7` to `26.0`** (still significant because `rate_logistic` captures the step).
3. **Other active bounds (verified harmless, worth brief notes):** `car.delaunay_rate_logistic` (both 2010 and 1996–2012 pool) hits `logit_rho = 6.8` (`rho = 0.99889`, effectively intrinsic CAR with `0.0011*I` ridge); `usa_roads_2013` `rate_logistic` hits `r1 = -22.0` (harmless, declining road miles per capita).
4. **`fig4(B)` caption note & `M400_cubic` JSON note:** Note in §8 that `fig4(B)`'s red `spatial H0` bars (`13.22`, `26.84`) calibrate the **naive non-spatial** LRT (`obs NS`), not the `lrGP400` LRT (which would require a `lrGP400`-fitted spatial-$H_0$ null for apples-to-apples calibration); and note `stage1` `M400_cubic` (`-5014.40`) is superseded by `stage1c_polish.json`'s `lrGP400_cubic_polished` (`-5006.92`, `b3 = -2.3e-6`).

---

## 5. Recommended Verdict

- **Current verification status:** `[verified-fix]` (1 blocking code bug on `rate_logistic` upper bound `10.0` affecting `brazil_gdp_2010` and `usa_gdp_2013` — ~1-2 min fix + targeted rerun; all core Brazil AIDS / panel / spatial / SBC / CV / US COVID / USA roads results verified exact!).
- **Expected status after fix:** `[verified-ok]` with problem verdict **`partial`** (well-calibrated `weakest_step`).

---

## 6. Re-check Addendum (2026-12-26)

Re-checked updated `submission/PC-006728/{models.py, results/stage2b_ext_us_cont.json, figures/fig2_panel_and_multicountry.png, solution.md, draft_result.json}`:

- **Blocking #1 (`rate_logistic` bounds widened to `(-25.0, 25.0)` & continuous rerun):** **FIXED.**
  - `models.py:114-115` now clips to `(-25.0, 25.0)`; zero active `rate_logistic` bound hits remain across ALL continuous fits (`brazil_gdp_2010`, `usa_roads_2013`, `usa_gdp_2013`).
  - `brazil_gdp_2010 lrGP150_rate_logistic`: `ll = -67,911.1603`, **`LRT_sp = +124.22`** (exact match to independent unclipped refit; beats `quad +116.55`, behind `piecewise +139.41` by `7.59` ll due to the genuine U-shape `14.90 -> 11.16 -> 30.33 kBRL/cap`). All non-spatial `brazil_gdp_2010` `rate_logistic` fits (`lognormal_het`, `lognormal_z`, `gamma_het`) also converged interior (`succ=True`).
  - `usa_gdp_2013 lrGP60_rate_logistic`: `ll = -3,608.7756`, **`LRT_sp = +10.37`** (exact match; behind `piecewise +15.19`).
  - `usa_roads_2013 lrGP60_rate_logistic`: `ll = -2,450.9651`, **`LRT_sp = +1.62`**, interior (`r1 = -4.4217`).
  - `solution.md` (§1 #6, §6.2) and `draft_result.json` (`claim`) updated accurately; `fig2` visually re-inspected (clean).
- **Minor #1–#4:** **ALL FIXED.**
  - §6.2 explicitly labels `r0 -> r1; xc` as non-spatial `nb2_het` (with `GP120` May/Jul 2020 `xc = 74.2M / 9.9M` note); §1 #6 empirical binning `(0, 5k]..(>1.5M]` independently verified exact (`May 2020: 2.2 -> 29.5`, `Dec 2020: 155.2 -> 91.8 -> 114.0`).
  - `lrGP100 N=4,372` `LRT_rl: 39.68 -> 25.98` added alongside `LRT_q: 37.98 -> 5.43`.
  - `CAR-del rate_logistic` upper bound (`logit_rho = 6.8`, `rho = 0.99889`) disclosed.
  - §8 clarifies `fig4(B)` `spatial H0` bars calibrate the naive non-spatial LRT (not `lrGP400`) and `stage1 M400_cubic` is superseded by `stage1c_polish lrGP400_cubic_polished`.

**Final verification status:** **`[verified-ok]`** — approved to finalize `submission/PC-006728/result.json` with verdict **`partial`** (replace pending line in `verification` with `@ver-theory` sign-off).
