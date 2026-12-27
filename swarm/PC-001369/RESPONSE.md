The main claim is narrowed slightly in ensemble size from 98 glasses to a fully bundled 69-glass dataset (53,000 atoms, 300 unique double wells, 17 near-threshold S1 TLS) spanning all three system sizes (N = 500, 1000, 1500) and all three preparation temperatures (T_f = 0.092, 0.070, 0.062), with all headline qualitative conclusions unchanged and every number reproducible bit-for-bit from the included data.

1. Added the complete underlying dataset under `data/` (21 gzip-compressed CSV tables, 2.76 MB total: `N{500,1000,1500}_Tf{0092,0070,0062}_{atoms,dws}.csv.gz` and `N1000_Tf{0092,0070,0062}_neb_conv.csv.gz`), regenerated from the original deterministic seeds across all nine `(N, T_f)` cells: all 36 `N=500` glasses (12/12/12, reproducing the original `N=500` tables to 10 decimal places), 29 `N=1000` glasses (16 at `T_f=0.062` reproducing the original table to 10 decimal places, plus exact seed prefixes of 7 glasses at `T_f=0.070` and 6 glasses at `T_f=0.092`, with full CI-NEB `Nb=12/24/40` convergence tables across 22 converged double wells), and 4 `N=1500` glasses (2/1/1 across `T_f=0.092/0.070/0.062`).

   Because the original 98-glass CSV files were not committed initially and only the 69-glass prefix dataset was regenerated in full here, we re-ran `analyze_pc001369.py` and `make_figures.py` directly on `data/` and updated `results_summary.json`, `solution.md` (Executive Summary, Tables 1–5, Sections 3–6), `result.json`, `ISSUE.md`, `reproduce_pc001369.py` (`FULL_REGEN_COMMANDS` and temp-directory handling), and both summary PNG figures (`fig1_localization_and_direction.png`, `fig2_curvature_and_asymmetry.png`) so that every reported number matches the bundled data exactly.

   Key updated numbers at `N=1000` (29 glasses, 29,000 atoms, 151 DW sites on `r_0`, 153 unique DWs) and across sizes:
   - Whole-glass DW localization via Schur stiffness `s_min`: ROC-AUC `0.9344 [0.9225, 0.9474]` (R@5% `55.6%`; `S1` TLS AUC `0.9004 [0.7924, 0.9739]`); 5-fold LGO CV `struct+harm_Schur` DW AUC `0.9510 [0.9394, 0.9618]`; OOD transfer to `T_f=0.062` AUC `0.9679` (`R@5% = 78.7%`).
   - Direction overlap `c = |r_AB . u| / |r_AB|`: site-conditioned Schur dipole `u_{a1}^{loc}` stays size-invariant at `0.765 / 0.809 [0.776, 0.835] / 0.831` for `N=500/1000/1500` (`0.739 [0.662, 0.755]` on pooled `S1` TLS, `n=17`), and site-conditioned cubic NQM reaches `0.671 / 0.768 / 0.881` (vs best global linear mode degrading `0.372 -> 0.281 -> 0.256`; unconditioned blind `K=45` hybrid library `0.762`).
   - Valley-floor softening `q_eff < 0` holds on `100.0%` of DWs (`+13.0 -> -51.3`; straight 1D cut DW rate `7.8%`), and Level-2 FIRE push-off recovers the exact second minimum `B` on `71.2%` of DWs at `N=1000` (`>= 48.4%` strictly unconditioned top-5%).
   - Site-conditioned 5-fold LGO CV Ridge regression at `N=1000` gives `|r_AB|` `log-R^2 = 0.358` (MRE `29.9%`; HistGB `log-R^2 = 0.378`, MRE `28.1%`), `V_bA` `0.533`, `S_WKB` `0.479`, and Ar splitting `E_qs` `0.025` (confirming the asymmetry/ZPE ceiling: `103/153 = 67.3%` have `|E_B - E_A| > 3 E_thr^{Ar}`).

   Running `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 reproduce_pc001369.py` now compiles `glass_tls_engine.cpp`, passes all 5 analytical/numerical unit tests, checks 1D Schrödinger grid convergence, runs the smoke simulation, executes `analyze_pc001369.py` on `data/`, and verifies exact numerical agreement (`< 1e-9`) against `results_summary.json`. The Materials link will point to the updated commit containing `data/` upon posting.

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck
