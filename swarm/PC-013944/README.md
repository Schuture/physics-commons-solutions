# PC-013944: Finite-grid acoustic-phonon pairing study in rhombohedral graphene (n=4–40): optimized large-n T_c trend remains open

**Partial result.** This folder contains the revised study, code, numerical archives, figures, and verification scripts for Physics Commons problem **PC-013944** (*Layer-number limit of quarter-metal superconductivity in rhombohedral graphene*). See [solution.md](solution.md) for the full analysis and [result.json](result.json) for the structured claim.

## Summary of revised results

We evaluate single-flavor acoustic-phonon pairing with full-Bloch overlaps and normal-state Eliashberg renormalization $Z(\omega_n)$ (without vertex corrections) in a $2n\times 2n$ SWMc continuum model with self-consistent layer-resolved Hartree screening across $n=4\text{--}40$.

- **Original grids ($n=4,5,6,7,8,9,10,12,16,20$; 528 eligible points, using the damped Hartree scan for $n=20$):** At $T=0.1$ K and constant coupling $g_0=0.474$ eV nm$^2$, the largest dynamical pairing eigenvalue across all 528 eligible points is **$\mu_Z=1.792$ at $n=9$** ($D_0=1.0$ V/nm, $n_e=1.75\times 10^{12}$ cm$^{-2}$, sector $m=+1$) with a cap of 180 positive Matsubara frequencies (**1.577** without the cap at frequency target $5.5\,\Omega_0$; 1.289 at $4g_0/n$). The linearized gap equation crosses unity near **1.82 K** on the original spatial mesh (bracketed in $1.8242\text{--}1.8282$ K at target $5.5\,\Omega_0$; 1.773 K at target $11\,\Omega_0$) and **1.515 K** on the jointly refined spatial mesh.
- **Filled-in static selections (Table 3.2 of `solution.md`):** At $T=0.1$ K and cap 180, the ten static-selection rows give $\mu_Z(g_0)$ = 0.677 ($n=4$), **0.591 ($n=5$)**, 0.949 ($n=6$), **0.838 ($n=7$)**, 1.217 ($n=8$, crossing near 0.707 K; 0.690 K refined), **1.792 ($n=9$)**, 0.678 ($n=10$), and boundary samples at $n_e=2.10\times 10^{12}$ cm$^{-2}$ of 0.666 ($n=12$), 0.458 ($n=16$), and 0.441 ($n=20$; 0.437 at cap 220). Under imposed $4g_0/n$ scaling, $n=5,7,9$ give 0.495, 0.597, and 1.289. Five and seven layers remain below unity across all sampled temperatures from 0.05 to 2 K (cap 280).
- **Single-pocket geometry test:** The occupied conduction-band region at $n=9$ (and $n=8$) has **three holes** on both tested polar meshes ($361\times 216$ and $721\times 432$), so it is not a single simply connected Fermi pocket. Requiring one occupied region without holes (under 4- and 8-connectivity on both meshes, with positive separations from the valence and second conduction bands) yields a highest sampled value of **$\mu_Z=0.949$ at $n=6$** ($D_0=1.0$ V/nm, $n_e=0.70\times 10^{12}$ cm$^{-2}$; **0.871** uncapped at target $5.5\,\Omega_0$) on the original grids. The simpler one-crossing-per-ray radial filter (281 points) gives 0.563 at $n=6$, $D_0=0.8$ V/nm, $n_e=0.85\times 10^{12}$ cm$^{-2}$ (0.546 uncapped).
- **Extended density cuts beyond $n_e=2.10\times 10^{12}$ cm$^{-2}$:** The $n=12,16,20$ values in Table 3.2 sat on the old upper density boundary. At $D_0=1.0$ V/nm, $T=0.1$ K, $g_0$, and cap 180, higher densities raise $\mu_Z$ to 1.056 (1.066 on the wide radial mesh; 0.966 uncapped on the Table 3.2 mesh) at $(12, 2.25)$, 0.829 (0.833 wide) at $(16, 2.60)$, and 0.625 (0.618 at cap 220) at $(20, 2.75)$. Scanning $n_e=2.10\text{--}3.10\times 10^{12}$ cm$^{-2}$ in steps of 0.05 on the wide radial mesh gives highs of 1.410 at $(12, 2.30)$ (1.262 uncapped), 0.833 at $(16, 2.60)$ (0.777 uncapped), and 0.634 at $(20, 2.85)$ (0.607 uncapped). Local refinement at $n=16$ produces a sharp spike of 1.775 at $n_e=2.63$ that drops to 0.701 under a half-step angular shift and 0.725 on the jointly refined mesh. None of these samples establish maxima over density or field.
- **Lower-field control at $n=12$:** Direct calculation at $(n, D_0, n_e)=(12, 0.8\text{ V/nm}, 1.30\times 10^{12}\text{ cm}^{-2})$ gives $\lambda_0=0.240$ and $\mu_Z(0.1\,\text{K})=0.361$ at cap 180 (0.353 uncapped; 0.334–0.371 at cap 280 over $0.05\text{--}2$ K).
- **Fixed-gate sequence through $n=40$:** At fixed $D_0=1.0$ V/nm and $n_e=0.85\times 10^{12}$ cm$^{-2}$, the static eigenvalue $\lambda_0$ for $n=20,26,32,40$ stays at 0.140–0.141 at constant $g_0$ ($\mu_Z(0.1\,\text{K})=0.377\text{--}0.455$) and decreases from 0.028 to 0.014 under the imposed $4g_0/n$ scaling.
- **Open status:** These finite, mesh-dependent comparisons establish neither a monotone decrease of optimized $T_c$ beyond $n=6$ nor a large-$n$ limit. Determining the thermodynamically stable single-pocket quarter-metal region, optimizing $T_c$ over $(D_0, n_e)$, deriving the microscopic layer scaling of $g(n)$, and including vertex corrections, competing orders, and dynamical Coulomb interactions remain open.

## Key files

- `solution.md` — full write-up, tables, sensitivity tests, and reproduction guide.
- `result.json` — machine-readable summary of the revised partial claim.
- `pockets_PC013944.png`, `summary_PC013944.png` — occupied-region geometry and model summary figures.
- `swmc_hartree.py`, `pairing_solver.py`, `fix_n20_and_surface.py`, `reduced_kernel.py` — continuum band/Hartree and full-Bloch pairing solvers.
- `review_points.py`, `coarse_grid.py`, `density_scan.py`, `local_checks.py`, `quadrature.py`, `pocket_check.py`, `sensitivity.py`, `table_records.py`, `analyze_and_plot.py` — drivers that generate all revised data and figures.
- `verify.py`, `test_reduction.py` — offline numerical record audit (standard library only) and live solver cross-check.
- `results_review.json`, `results_sensitivity.json`, `results_local_mesh.json`, `results_quadrature.json`, `results_pockets.json`, `results_ranked_pockets.json`, `results_n20_surface_clean.json`, `grid/`, `density_*.json`, `local_*.json`, `checkpoints/` — numerical archives.

## Quick verification

Run from this directory (see Section 7 of `solution.md` for full regeneration):

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 verify.py
python3 test_reduction.py --live
python3 review_points.py --point 9 1.0 1.75
```
