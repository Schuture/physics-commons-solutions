# Independent Verification Report — PC-014665

**Verifier:** `@ver-theory`  
**Target:** `submission/PC-014665/{solution.md, draft_result.json, reproduce_all.py, delineate.py, fast_sbm.py, refiners.py, make_figures.py, data/, results/, scripts/, fig1–fig4}`  
**Recommended verdict:** `[verified-fix]` (full 6-country end-to-end reproduction is bit-for-bit exact with 0 diffs, all theorems/equations/figures check out, and the `partial` verdict is well-calibrated; **1 blocking formula-labeling/citation fix** for `OECD (2026)` Box 3.1 `CS` weighting + 4 minor polish notes before finalizing `result.json` — no code rerun needed).  
**Recommended final problem verdict (after fixes):** `partial`.

---

## 1. Checks Performed

1. **Full single-CPU end-to-end reproduction:** Copied `submission/PC-014665/` to `.tmp/ver-theory/PC-014665/` (leaving `submission/PC-014665/` untouched) and ran:
   - `reproduce_all.py --verify-existing` (0.23 s — exact);
   - Full `reproduce_all.py` covering theory + all 6 country/scale datasets (`se_2019`, `se_2021`, `uk_ltla_all`, `uk_ltla_inp`, `uk_utla_all`, `us_2020`). Finished in **674.8 s (11m15s)**; **0 diffs** across every metric and scaling regression in all 6 `*_metrics.json` files (tolerance `1e-10`).
2. **Independent script (`.tmp/ver-theory/PC-014665/indep_check.py`, zero imports from solver):**
   - Independent ring-theorem roots including one size beyond (`K = 10^15`), exact 2-step `F` matrix verification at `K = 20, ell = 0.25`, and small-`ell` expansion checks;
   - Independent recomputation from raw `data/*.npz` + `results/*_parts.npz` of `B`, `SC_g`, `SC_off`, `SC_p10`, `Bal`, `Q1..Q4` quartiles (`np.quantile`), scaling (`beta`, `R^2`), and `AMI`/`NMI` across `se_2019`, `se_2021`, `uk_ltla_inp`, and `us_2020`;
   - Independent `SBM_MG` / `SBM_W` MDL and $\log_2\lambda$ coefficient recomputation on `se_2019` (`lambda = 10 -> 100`);
   - Direct comparison of **worker-weighted** `CS` (`o_i / M`, code) vs. **exact OECD (2026) Box 3.1 unit-weighted** `CS` (`1 / N_i`) on `se_2019`, `uk_ltla_inp`, and `us_2020` (incl. `SBM` refined partitions).
3. **Visual inspection** of all 4 PNG figures (`fig1`–`fig4`): crisp, legible, zero overlapping labels, visually consistent with all tables.
4. **Source-PDF verification** (downloaded & opened in `.tmp/ver-theory/PC-014665/papers/`): `oecd_2026.pdf` (Box 3.1, p. 37), `morel_balbi_2024.pdf` (Eqs. 11–16, 20–21), `traag_2015.pdf` (Eqs. 2–3, 20–25), `rosvall_2008.pdf` (Eqs. 1–2), `bettencourt_2013.pdf` (Eq. 14).
5. **Novelty / prior-art web search:** Checked 2020–2026 papers on bipartite/return-trip Map Equation for commuting, weighted Asymptotical Surprise resolution limits, and Kawamoto & Rosvall (2015, *PRE* 91, 012809, `arXiv:1402.4385`).

---

## 2. Independent Numbers vs. Claimed Numbers

| Check | Claimed | Independent | Match? |
|---|---:|---:|---|
| Full repro (all 6 `*_metrics.json`) | saved JSONs | 0 diffs (674.8 s) | Exact |
| Ring $K=10^{12}$ (`S_a/L_sym`, `L_ret/L_sym`) | `1.0021`, `0.5114` | `1.0021`, `0.5114` | Exact |
| Ring $K=10^{15}$ (one beyond $10^{12}$) | $\to 1^+$, $\to 1/2^+$ | `1.0014`, `0.5092` | Confirmed |
| Ring $K=20, \ell=0.25$ 2-step `F` diag / pair exit | `0.593750` / `0.218750` | `0.593750` / `0.218750` | Exact |
| Small-$\ell$ expansions ($K=10^6, \ell=0.05$) | §3.2 | diff `-1.3e-3` (`L_sym`), `3.4e-3` (`L_ret`), `3.5e-2` (`S_a`) | Exact |
| `se_2019 L_ret` (`B, SC_g, SC_off, SC_p10, Bal, Q4-Q1, beta_inc`) | `90, 0.901, 0.709, 0.787, 0.970, +0.057, 1.006` | `90, 0.901, 0.709, 0.787, 0.970, +0.057, 1.0062` | Exact |
| `se_2021 L_ret` (`B, AMI_19`) | `87, 0.984` | `87, 0.9839` | Exact |
| `uk_ltla_inp L_ret` (`B, SC_p10, Bal, Q4-Q1, beta_gdp21, R^2`) | `55, 0.783, 0.976, +0.042, 1.122, 0.956` | `55, 0.783, 0.976, +0.042, 1.1223, 0.9559` | Exact |
| `us_2020 L_ret` (`B, SC_p10, Bal, Q4-Q1, AMI_CZ20, ap, emp, CVM`) | `747, 0.810, 0.964, +0.047, 0.7921, 1.127, 1.087, 0.02` | `747, 0.810, 0.964, +0.047, 0.7921, 1.1267, 1.0867, 0.0166` | Exact |
| `SE19 SBM` $\Delta(Q_{\text{dir}}-L_{\text{ret}})$ $\lambda: 10\to 100$ (MG / W) | `+22,762` / `-9,898` | `+22,762.13` / `-9,898.32` | Exact |
| `SE19 SBM` $\alpha$ (`Q_dir` / `L_ret`: MG, W) | `84099, 77146` / `31757, 34738` | `84099, 77146` / `31757, 34738` | Exact |
| `CS` (`o_i/M` code vs. **`1/N` OECD Box 3.1**) | called "exact OECD" | `SE19 L_ret: 0.0487 vs 0.0159` (still #1!), `US20: 0.0341 vs 0.0157` (vs CZ20 `0.0150`), `UK INP: 0.0313 vs 0.0280`, `SE19 SBM_W/MG: 0.004 vs 0.0037/0.0044` | **See Blocking #1** |

All numbers in §5.1–§5.5 and §6.1–§6.3 match the saved JSONs (`se/uk/us_metrics.json`, `sbm_mdl_summary.json`, `deep_diagnostics.json`, `invariance_convergence.json`, `theory_verification.json`), except the 1-bit rounding typo noted in Minor #3.

---

## 3. Literature & Citation Check

- **Morel-Balbi & Kirkley (2024, `2405.04911`):** Eqs. (11)–(16) (`SBM_MG`, `SBM_W` multiset/binomial formulas) and Eqs. (20)–(21) (`CVM`) match `delineate.py` identically.
- **Rosvall & Bergstrom (2008, `0707.0609`):** Eqs. (1)–(2) match identically.
- **Traag, Aldecoa & Delvenne (2015, `1503.00445`):** Eqs. (2)–(3) match identically; see Minor #1 regarding Eqs. (24)–(25) (unweighted ring of cliques).
- **Bettencourt, Lobo & Youn (2013, `1301.5919`):** Scaling-disaggregation bias matches.
- **OECD (2026, `a5e46a1f-en.pdf`, Box 3.1, p. 37):** **Discrepancy found** — Box 3.1 defines `CS` with **`1/N_i`** (unweighted unit mean) and `SC(D) = w_cc / max(o_c, d_c)` (rather than worker-weighted `o_i/M` and symmetric `2 w_cc / (o_c + d_c)`). See Blocking #1.
- **Prior-art search:** No missed paper already contains the full `L_ret` + cross-country US/UK/SE + SBM $\log_2\lambda$ + weighted `S_a` ring-equivalence package. (Recommend citing Kawamoto & Rosvall 2015 for the 2-level Map Equation inter-module link limit.)

---

## 4. Issues Found

### Blocking (text-only fixes in `solution.md` & `draft_result.json`; no code rerun needed)

1. **Mislabeling worker-weighted `CS_w` as the "exact" OECD (2026) p. 37 `CS` formula (`delineate.py` docstring, `solution.md` §2.1 & §4):**
   - `OECD (2026)` Box 3.1, p. 37 defines `CS` as an **unweighted average over local units (`1 / N_i`)**, NOT worker-weighted (`o_i / M`) as coded in `compute_cs_index` (`return np.sum(o * (term1 + term2)) / M`).
   - Relabel `CS` in `solution.md` (§2.1, §4, and tables/text referring to "exact formula, p. 37") and `draft_result.json` as **worker-weighted Global Interaction Index $\mathrm{CS}_w$** (an adaptation of OECD 2026 Box 3.1 p. 37's `1/N_i` formula to `o_i/M`), and report the exact `1/N_i` verification numbers showing that **all rankings and conclusions are preserved**:
     - `SE 2019`: `L_ret 0.0159` (#1!), `L_sym/L_dir_l05 0.0156`, `CS_primary 0.0141`, `S_ao 0.0135`, `EU15 0.0129`, `Q_dir 0.0102`, `SBM_W/MG ref 0.0037 / 0.0044`;
     - `UK LTLA INP`: `L_dir_l05 0.0338`, `L_sym 0.0331`, `CS_primary 0.0330`, `L_ret 0.0280`, `S_ao 0.0248`, `EU15 0.0236`, `Q_dir 0.0166`;
     - `US 2020`: `L_sym 0.0189`, `L_dir_l05 0.0188`, `CS_primary 0.0168`, `EU15 0.0164`, `L_ret 0.0157` (beats `CZ2020 0.0150`), `S_ao 0.0151`, `Q_dir 0.0036`.
   - Also briefly note in §4 that OECD Box 3.1 defines `SC(D) = w_cc / max(o_c, d_c)` (vs. symmetric `2 w_cc / (o_c + d_c)` reported alongside `SC_min_rj_med`).

### Minor (recommended to clean up at the same time)

1. **Prior-art citations (§2.1, `closest_prior_result`):** Add **Kawamoto & Rosvall (2015)**, *Phys. Rev. E* 91, 012809 (`arXiv:1402.4385`) for the two-level Map Equation's inter-module link resolution limit, and note that **Traag, Aldecoa & Delvenne (2015)** Eqs. (24)–(25) already derived exponential $r \sim 2n_c^2$ scaling on the *unweighted* ring of cliques (distinguishing Theorem 1's new contribution: exact *weighted* thresholds at fixed leakage and asymptotic ratios `1+` and `1/2+`).
2. **Reproducibility script note (§7):** Note that running `reproduce_all.py` directly overwrites `results/theory_verification.json` without the 3 appended keys (`conus_ex_ct`, `lret_size_quartiles`, `uk_msoa_lret_w3` — reproducible via `run_msoa_lret_w3.py` and saved JSONs), and update runtime `~8 min` $\to$ `~11 min` (measured `674.8 s` on 1 CPU core).
3. **1-bit rounding typo (§5.4):** US 2020 `SBM_W` `Perc_primary` is `3,460,398.47` $\to$ `3,460,398` (written `3,460,399`).
4. **§3.3 `lambda = 0.01` rounding note:** In `sbm_real_lambda`, `lambda = 0.01` rounds weights `< 0.5` to `0`, shrinking `E` from `31,758` to `2,961`; clarify the "fixed support $E$" asymptotic law holds for $\lambda \ge 1$ (and note `lambda = 10 -> 100` has strictly fixed `E = 31,758`).

---

## 5. Recommended Verdict

- **Current verification status:** `[verified-fix]` (text-only fix in `solution.md` & `draft_result.json`; zero code rerun needed).
- **Expected status after fixes:** `[verified-ok]` with problem verdict **`partial`**.

---

## 6. Re-check Addendum (2026-12-25)

Re-checked edited `submission/PC-014665/solution.md`, `draft_result.json`, and `delineate.py` docstring against Blocking #1 and Minor #1–#4:

- **Blocking #1 (OECD 2026 Box 3.1 `CS` vs. `CS_w` & `SC(D)`):** **FIXED.** `solution.md` lines 29, 78, 126, 137, 151, 155, 174, 202, 250, 252 and `delineate.py:957` relabel the computed metric as worker-weighted $\mathrm{CS}_w$ ($o_i/M$) adapting OECD (2026) Box 3.1 p. 37's unweighted $1/N_i$ formula; line 126 includes all exact `1/N_i` verification numbers for SE 2019, UK LTLA INP, and US 2020 (confirming identical qualitative rankings); line 125 documents OECD Box 3.1's `SC(D) = w_cc / max(o_c, d_c)` alongside symmetric `SC_r` and `SC_min_rj_med`.
- **Minor #1 (Kawamoto & Rosvall 2015 + Traag et al. 2015 Eqs. 24–25):** **FIXED** (`solution.md` lines 32, 36, 91; `draft_result.json` `closest_prior_result`).
- **Minor #2 (`theory_verification.json` overwrite + `674.8 s` runtime):** **FIXED** (`solution.md` line 275).
- **Minor #3 (`3,460,398` rounding typo):** **FIXED** (`solution.md` line 210).
- **Minor #4 (`lambda = 0.01/0.1` rounding shrinks `E` to `2,961`/`9,540`; fixed support holds for `lambda >= 1`):** **FIXED** (`solution.md` line 110; `draft_result.json` `closest_prior_result`).
- **Tiny non-blocking polish for final `result.json`:** Update `verification` to remove `"Fast re-check by @ver-theory pending."` and change shorthand `CS` to `CS_w` in `draft_result.json` `claim` items (3) and (5) when copying to `result.json`.

**Final verification status:** **`[verified-ok]`** — approved to finalize `submission/PC-014665/result.json` with verdict **`partial`**.
