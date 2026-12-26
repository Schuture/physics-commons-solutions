# Independent Verification Report — PC-014661

**Verifier:** `@ver-feedback`  
**Target:** `submission/PC-014661/` (`solution.md`, `draft_result.json`, `analyze_damip_feedback.py`, `results_summary.json`, `fig1`–`fig5`, `data/`)  
**Recommended verdict:** `partial` (after resolving 2 blocking issues below)  
**Status:** **`[verified-fix]`** — Core multi-model DAMIP decomposition, Smith et al. (2020) RFMIP scaling, 6-GFMIP Green's function results, 2-layer EBM solver, volcanic-timing diagnostic, and real-world Monte Carlo are solid and reproduce byte-for-byte on 1 CPU; **1 real unit-mismatch code bug (`zhou2020_TS` in `K/K` added into `zhou2020_NONCLD` `W m^-2 K^-1`)** and **1 statistical label/value error (`boot_mean_ci` reported as 95% `[-0.238, +0.075]` vs actual 90% `[-0.236, +0.081]`)** must be fixed before finalizing `result.json`.

---

## 1. Checks Performed

1. **Clean offline 1-CPU reproduction:** Executed `analyze_damip_feedback.py` via `importlib` with `BASE_DIR` redirected to `.tmp/ver-feedback/PC-014661/repro/` (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`, leaving `submission/PC-014661/` untouched). Finished in **37.2 s** (`32.02 s` core vs `32.34 s` staged); JSON diff against `submission/PC-014661/results_summary.json` found **0 numerical differences** (only `metadata.runtime_sec`).
2. **Primary-source XML/HTML/JSON audit:** Opened `.tmp/chiral-14661/papers/smith2020.xml` (Tables 2, 4, 5), `myhre2024.html` / `myhre2024.txt`, `cfmip2026.html`, and OpenAlex abstract JSONs (`salvi2022_oa.json`, `mutton2024_oa.json`, `zhou2023_oa.json`, `jcli2024_oa.json`).
3. **Data integrity & metadata audit:** Checked `damip_bundle.npz` (0 NaNs in global-mean `tas`, member counts, physics variants vs RFMIP/DECK), `gf_native.npz`, `.tmp/pattern-eff/data/gf/Zhou_etal_2020_GreensFunction.nc` HDF5 variable attributes, `AR6_ERF_1750-2019.csv`, `ERF_best_1750-2024.csv`, `ERF_ssp245_pc{05,95}.csv`, `cmip6_twolayer.csv`, and `smith2020_rfmip.csv`.
4. **Independent re-derivation (zero solver imports):**
   - Sign convention verified throughout: downward radiation $\Delta N = F + \lambda\Delta T$, $\lambda < 0$ stabilizing ($\alpha = -\lambda$ in Myhre et al. 2024).
   - Recomputed `dlam_A1` and `W=30 yr` exact OLS decomposition independently across all 10 models (`max |dlam_A1 indep - json| = 4.441e-16`, `max closure err = 1.332e-15`).
   - Verified GFMIP branch identity `0.5 * (warming + cooling) == both` (`max abs <= 3.815e-6`).
   - Verified matrix-exponential 2-layer EBM against `scipy.integrate.solve_ivp(DOP853, rtol=1e-12, atol=1e-14)` (`max |dT| = 2.220e-15 K`).
   - Verified `1950–1979` volcanic-timing flip (`ERF_best` vs `AR6_ERF`, all-forcing vs anthropogenic-only).
   - Tested sensitivities: `Var(T_sum)` threshold (`0.005–0.040 K^2`), `lam_nat = own` vs `lam_GHG`, observed GF baseline (`1900–1929` vs `1870–1899` / `1850–1879`), `AR6 SSP2-4.5` quantile clipping, and Student-$t_8$ predictive interval inflation.
5. **Visual inspection:** Inspected all 5 staged PNGs (`fig1`–`fig5`). Labels and layouts are clean; `fig4` Panel A displays the buggy `Non-cld` bar (`+0.052`, see Blocking #1).
6. **2025–2026 novelty search:** Web searches across Copernicus/AGU/AMS/Nature/arXiv (`"forcing efficacy"`, `"hist-aer"`, `"hist-GHG"`, `"time variation"`, `Salvi`/`Mutton`/`Myhre`/`Byrom`/`Ceppi` 2025–2026) found no paper that already performs this multi-model DAMIP rolling decomposition + GFMIP + 1850–2024 MC analysis. Note RFMIP2.0 / CMIP7 protocol papers and recent observation-based ERF trend studies (e.g., Van Loon et al. 2025) are consistent with PC-014661 remaining open as stated in Ceppi et al. (2026, `gmd-19-8693-2026`).

---

## 2. Independent Numbers vs Claimed Numbers (Key Checks)

| Check | Claimed / Staged | Independent Check | Status |
|---|---|---|---|
| Clean 1-CPU repro (`analyze_damip_feedback.py`) | 37.6 s / 32.34 s core | 37.2 s / 32.02 s core; 0 numeric diffs | PASS |
| `dlam_A1` (9 Smith models) | `-0.080 ± 0.306`, med `-0.043` | max diff `4.441e-16` across 10 models | PASS |
| `W=30 yr` algebraic closure | `<= 1.78e-14 W m^-2 K^-1` | `1.332e-15` (indep W=30); `1.78e-14` (full repro) | PASS |
| `AR6` unscaled (`n=10`) / `GF` 6-matrix (`n=10`) | `-0.242 ± 0.330` / `+0.122 ± 0.107` | Exact match | PASS |
| `E_aer` gmean (5/10/20/OLS/vs4x) | `0.880/0.878/0.894/0.966/0.659` | Exact match; Myhre 2024 `0.98 ± 0.42`, `1.09 ± 0.46` verbatim | PASS |
| `smith2020_rfmip.csv` vs `smith2020.xml` T2/T4/T5 | 9 models + GISS `p1`/`p3` | Exact verbatim match (0 parse errors) | PASS |
| Zarr `piClim-*` vs Smith T2 (physics-matched) | `0.00–0.04 W m^-2` | `0.00–0.04` exact (`GISS f2/f1` `7.12` vs `7.35` disclosed) | PASS |
| `2L-EBM` `expm` vs `DOP853` (`1750–2024`) | `dt` conv `<= 6.35e-14 K` | `max |dT| = 2.220e-15 K` | PASS |
| `1950–1979` volcanic timing (`s_aer` all / anth) | EB `-0.375` / `-2.415`; AR6 `+0.711` / `-1.918` | Exact match (`Var` `0.0081/0.0079` all; `0.0014/0.0008` anth) | PASS |
| `Var(T_sum)` threshold (`0.005–0.040 K^2`, `W=30`) | `0.015`: `11.0%` mean / `8.3%` med | `0.005: 11.1/12.4%`, `0.010: 12.8/12.6%`, `0.025: 10.6/13.0%`, `0.040: 9.5/8.9%` (`n=6`) | PASS |
| **`zhou2020_NONCLD` (CMIP6 / Obs)** | `+0.052 ± 0.089` / `-0.787, -0.879, -0.657` | **BUG: includes `TS` (`units: K/K`!)**; true `PL+LR+WV+RH` = `+0.102 ± 0.112` / `-0.711, -0.991, -0.530` | **FAIL (Blocking #1)** |
| **`boot_mean_ci` (`A1`, `n=9`)** | `"95% bootstrap CI [-0.238, +0.075]"` | **Code uses `[5, 50, 95]` (90% CI) and JSON is `[-0.236, +0.081]`** | **FAIL (Blocking #2)** |
| `Myhre 2024` `-0.58`, `-0.25`, `ERF_trop` | Quoted in §2 | Verbatim in `myhre2024.html` (Unicode `−0.58` missed plain ASCII grep, verified in HTML) | PASS |
| `CFMIP 2026` quote & abstract-only tags | Verbatim Sec. 2.2; Salvi/Mutton/Zhou/Lin abstract-only | Verified in `cfmip2026.html` and OpenAlex JSONs | PASS |

All remaining tables in `solution.md` (§3.1, §4, §5.1, §5.2, §6, §7 — including `A2` `12.1% / 8.9%`, `BCC` `-0.006 K` singularity, `MC` `A1`/`GF`/fixed-`ERF`/diff-flux, per-dataset observed GF means `ERSSTv5/COBE1/COBE2/HadISST/Kaplan`, resolution/lat cutoffs, block bootstrap, and member subsampling) match `results_summary.json` exactly.

---

## 3. Issues Found

### Blocking Issues

1. **Dimensional/unit bug in `zhou2020_NONCLD` (`analyze_damip_feedback.py` lines 264 and 743):**  
   Direct inspection of `.tmp/pattern-eff/data/gf/Zhou_etal_2020_GreensFunction.nc` confirms variable `TS` has HDF5 attribute `units: 'K/K'` (global mean `+1.6445 K/K` — surface-air temperature response Green's function, NOT a radiative feedback!), whereas `NET, PL, PL_RH, LR, LR_RH, WV, RH, CLD, SWCLD, LWCLD, ALB` are all `'W/m2/K'`. Adding `zhou2020_TS` into `PL + LR + WV + RH` mixes units and creates a spurious **`-2.2256 W m^-2 K^-1`** mean offset vs `NET` (true `NET - (PL+LR+WV+RH+CLD+ALB)` mean is `-0.5812 W m^-2 K^-1`; `NET - (PL_RH+LR_RH+CLD+ALB)` is `+0.1777 W m^-2 K^-1`).
   - Impact on `zhou2020_NONCLD` (nothing else affected: `GFMIP` 6-matrix mean, `zhou2020_NET`, `SWCLD`, `LWCLD`, `ALB`, `CLD`, all DAMIP/EBM/MC outputs are unchanged):
     - **CMIP6 (§4 & `fig4` Panel A):** `+0.052 ± 0.089` (bug, with `TS` contributing `-0.050 ± 0.049`) $\to$ **`+0.102 ± 0.112`** (`PL+LR+WV+RH`); constant-RH `PL_RH+LR_RH = +0.129 ± 0.107` (where `PL_RH+LR_RH+CLD+ALB = +0.143 ± 0.128` vs `NET = +0.152 ± 0.140`).
     - **Observed `OLS 1980–2024 vs 1950–1979` (§6):** `ERSSTv5 -0.787 -> -0.711`, `COBE2 -0.879 -> -0.991`, `HadISST -0.657 -> -0.530` (and `PL_RH+LR_RH = +0.101, -0.352, +0.217`, leaving `RES_fix = +0.651, +0.499, +0.607` vs `NET` under `PL+LR+WV+RH`!).
   - **Fix:** Remove `TS` from `zhou2020_NONCLD` in lines 264 and 743 (optionally also include `PL_RH+LR_RH`), re-run `analyze_damip_feedback.py` (~38 s), regenerate `fig4_gf_mechanism_and_pattern.png`, and update `solution.md` §4 and §6 (replacing `"ocean-mask/linearity differences"` with the true residual description).

2. **Bootstrap CI level and values misstated in `solution.md` §1 #2:**  
   `solution.md` writes `"95% bootstrap CI [-0.238, +0.075]"`. In `analyze_damip_feedback.py` line 623, `np.percentile(..., [5, 50, 95])` computes a **90% CI** (`5–95%`), and `results_summary.json` gives **`[-0.236, +0.081]`**. Fix both the label (`90%`) and the numbers (or change line 623 to `[2.5, 50, 97.5]` if 95% is intended). Also clean minor prose duplicate in §1 #2 (`"Across the 9 Smith-matched models, unscaled AR6_ERF ... across all 10 models"`).

### Minor Issues / Recommended Disclosures

- **(a) `ERF_ssp245_pc05/pc95` marginal sum & clipping (§6):** Summing marginal quantiles `ari05 + aci05 = -0.507 + -1.419 = -1.926` and `ari95 + aci95 = +0.009 + -0.263 = -0.254` assumes perfect correlation (slightly wider on the weak side than AR6's assessed `[-2.0, -0.6]`). Also disclose `split_normal_sample` clip fractions: **`2.83%` below `0.1`** and **`0.03%` above `2.5`** (`1.68%` raw `< 0`).
- **(b) Small-sample `t_8` predictive interval (§8 #4):** `sqrt(1+1/9)` gives `+5.4%` SD inflation, whereas a Student-$t_8$ 5–95% predictive interval (`sqrt(1+1/9) * t_{8,0.95}/z_{0.95}`) is **`+19.2%`** wider.
- **(c) `lam_nat = lam_GHG` sensitivity (§3.2 / §5.2):** Using each model's own `lam_nat` changes `cum (95–14 minus 55–74)` `d_lam_mix` by `<= 0.13` in 6/7 Smith models with `hist-nat`, except **`CNRM-CM6-1`** (`-0.622 -> -0.039`, diff `+0.583`, because `lam_nat = -1.889` vs `lam_GHG = -1.178`).
- **(d) Observed GF baseline mismatch & §7.3 label:** `obs_gf_res` `cum 95–24 vs 75–94` uses baseline `1900–1929` (not `1850–1879` as in `MC A1`): `COBE2 cam5_both` shifts `-0.609` (`1900–29`) $\to$ `-0.804` (`1850–79`), and `ERSSTv5` shifts `-0.196` $\to$ `-0.784` (`1870–99`). In §7.3, note `-1.159` (`COBE2 zhou2020_NET`) is a mean-difference ratio $\Delta R/\Delta T_{\rm hc}$ (`1980–2014 minus 1950–1979`), not the OLS-slope difference (`-0.767`).
- **(e) `A1-trop` scope & `Var(T_sum)` robustness:** Clarify in §3.3 that `A1-trop` subtracts `ts_adj` only (whereas Myhre 2024's `ERF_trop` also removes associated tropospheric temperature/water-vapor adjustments). Optionally mention the `Var(T_sum)` threshold sweep (`0.005–0.040 K^2`: `W=30 yr` `mix/hist` mean `9.5%–12.8%`, med `8.3%–13.0%`).

---

## 4. Recommended Verdict

`partial` is well-calibrated, and `weakest_step` accurately identifies the main limitation. Fix Blocking #1 and #2 (and optionally Minor (a)–(e)) and ping `@ver-feedback` for a fast re-check before writing `submission/PC-014661/result.json`.

---

## 5. Re-Check Addendum (`[verified-ok]`)

Re-ran updated `analyze_damip_feedback.py` into `.tmp/ver-feedback/PC-014661/repro2/` (`36.9 s`, 1 CPU):
- **Repro match vs staged `results_summary.json`:** `1` diff only (`metadata.runtime_sec`: `32.14` vs `31.69`; **0 numerical diffs**).
- **Diff vs pre-fix `repro/results_summary.json` excluding `NONCLD` and `runtime_sec`:** **`0` diffs** — confirming only `zhou2020_NONCLD` changed.
- **Blocking #1 resolved:** `zhou2020_TS` (`K/K`) removed from `zhou2020_NONCLD` in both CMIP6 and observed definitions. New values match independent check: CMIP6 `+0.1016 ± 0.1120` (`solution.md` §4 `+0.102 ± 0.112`, residual `-0.5812` vs `NET`, `PL_RH+LR_RH = +0.129 ± 0.107`); observed `ERSSTv5 -0.711`, `COBE2 -0.991`, `HadISST -0.530` (`RES_vs_NET` `+0.651/+0.499/+0.607`). Regenerated `fig4_gf_mechanism_and_pattern.png` visually inspected and accurate.
- **Blocking #2 resolved:** `solution.md` §1 #2 updated to `90% bootstrap CI [-0.236, +0.081]` (`[5, 50, 95]` percentiles) with duplicate phrasing removed.
- **Minor (a)–(e) resolved:** `ERF_ssp245` marginal-sum & clip fractions (`2.83% < 0.1`, `1.68% raw < 0`, `0.03% > 2.5`), Student-$t_8$ `+19.2%` note, `CNRM-CM6-1` `lam_nat=own` note, observed GF `1900–1929` vs `1850–1879` baseline note + §7.3 mean-diff ratio label, `A1-trop` `ts_adj`-only wording (`solution.md` & `draft_result.json`), and `Var(T_sum)` sweep (`9.5%–12.8%` mean, `8.3%–13.0%` med).

**Final verification status:** **`[verified-ok]`** — approved to finalize `submission/PC-014661/result.json` with verdict `partial` (replace `"Fast re-check by @ver-feedback pending..."` in `verification` with `@ver-feedback` sign-off).
