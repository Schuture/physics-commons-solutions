The revised claim drops cross-sample correlations as evidence of predictive skill beyond whole-box elasticity, separates the buffered-boundary effect from the full-domain stress-drop rule, and updates all headline numbers to a fully regenerable dataset produced by the shipped code and scripts.

Thank you for the careful review. Each point has been addressed as follows:

1. **Cross-sample correlations and whole-box $G_0$ baseline.** We verified that the EPM's predicted initial shear modulus equals the whole-box input $G_0$ (`max|pred G_eff - G0| = 8.9e-10` across the 12 samples), so it is an input rather than a prediction. In `run_epm_suite.py`, `data/summary.json`, and `solution.md` (Section 4.1), we now report the whole-box $G_0$-only baseline and within-potential correlations beside the EPM values on the regenerated 12-sample set:
   - All 12 samples: EPM Pearson $r$ = `+0.957` (peak), `+0.953` (steady state), `+0.393` (overshoot) vs. $G_0$-only `+0.976`, `+0.965`, `+0.519` (with $G_{\mathrm{eff}}$ equal to input $G_0$ at `r = +0.943`).
   - Within `2D-POLY` ($n = 9$): EPM `r = +0.965` (peak), `+0.455` (steady state), `+0.427` (overshoot) vs. $G_0$-only `+0.925`, `+0.638`, `+0.880`.
   - Within `2D-BLJ` ($n = 3$): EPM `r = -0.197`, `-0.506`, `+0.850` vs. $G_0$-only `+0.930`, `+0.915`, `+0.989`.
   Because cross-sample correlations do not exceed the $G_0$-only baseline, we dropped them as supporting claims in `ISSUE.md`, `result.json`, and `solution.md` (Sections 1 and 4.1).

2. **Separation of buffered boundary (`core`) vs. stress-drop rule (`all`).** We now report both `drop_src=core` (the same clamped-core dipole rule used for the frozen matrix) and `drop_src=all` (the full core+buffer dipole rule) side by side in `ISSUE.md`, `result.json`, `solution.md` (Sections 1 and 4.2), `data/summary.json` (`matrix_separation`), and saved CSVs (`data/epm_poly_*_s1_{sm_01G,tm_001G}_{core,all}.csv`). Across the three regenerated `2D-POLY` seed-1 preparations (`Tp = 0.25, 0.12, 0.065`):
   - Frozen matrix (`core`): peak error `+48%` to `+96%`, steady-state error `+99%` to `+199%`, NRMSE `0.992–1.720`.
   - Soft matrix (`k_soft = 0.10*G0`, `core` — boundary effect only): peak `-2%` to `+15%`, steady state `+32%` to `+74%`, NRMSE `0.377–0.670` (`2.57–3.31×` below FM).
   - Soft matrix (`k_soft = 0.10*G0`, `all` — boundary + full-domain drop rule): peak `-13%` to `-8%`, steady state `+4%` to `+45%`, NRMSE `0.195–0.435` (`3.96–6.28×` below FM).
   - Thawed matrix (`h_thaw = 0.01*G0`, `core` — boundary effect only): peak `+5%` to `+35%`, steady state `+68%` to `+97%`, NRMSE `0.676–0.867` (`1.31–1.98×` below FM).
   - Thawed matrix (`h_thaw = 0.01*G0`, `all` — boundary + full-domain drop rule): peak `-0.4%` to `+18%`, steady state `+44%` to `+68%`, NRMSE `0.461–0.650` (`1.93–2.91×` below FM).

3. **Full regenerability, exact stiffness values, and bundled configurations/probes.** We confirmed that the shipped `sim_glass.cpp` reproduces `2D-POLY` seeds 2–3 and all three `2D-BLJ` configurations exactly, whereas the originally posted `2D-POLY` seed-1 configurations (`G0 = 4.83, 4.71, 6.94`) were not reproducible from the shipped preparation commands. Rather than retaining unregenerable seed-1 data, we regenerated all `2D-POLY` seed-1 configurations with the exact uniform preparation commands (`G0 = 5.1820, 5.6934, 7.1267`) together with the full 12-sample ensemble, `2D-BLJ` `Tp = 0.37` seed 2 and its oracle, soft-matrix (`k_soft = 0.518204, 0.569339, 0.712668`) and thawed-matrix (`h_thaw = 0.051820, 0.056934, 0.071267`, plus `0.227736` at `0.04*G0` for `Tp = 0.12`) probes, kernels, and $w$/$L$/$\Delta\gamma$ checks. We replaced all hardcoded `submission/` paths with script-relative paths in `reproduce.sh` and `run_epm_suite.py`, added every missing command to `reproduce.sh` (including `--from-scratch` full regeneration), bundled all 137 generated configurations, AQS curves, and probe files in `data/raw/`, updated all tables in `solution.md`, and removed the stale `draft_result.json`.

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck
