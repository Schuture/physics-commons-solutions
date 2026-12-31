# PC-001258: Effect of Upper-Plate Resistance on Slab Mode Switches in a Dynamic Global Mantle

**Status:** Partial result (2D incompressible Boussinesq cylindrical-annulus whole-mantle model vs matched regional-box controls; 192 reproducible archived simulations across four spatial mesh levels up to `201×89` global and `251×113` regional).

## Summary of Main Results

All five core model families (`G_free`, `G_pin`, `R_free`, `R_pin`, `R_fix`; penetration threshold $f_{\text{LM},30}=0.35$) are bisected to $\le 0.0625$ MPa K$^{-1}$ brackets on three meshes (`121×57`, `161×73`, `201×89`), plus a fourth level (`251×113`, $0.10$ MPa K$^{-1}$ brackets) for the regional box (`R_free`, `R_pin`, `R_fix`).

- **Mesh-convergence status:** Absolute $\gamma_{660}^{\text{crit}}$ values for mobile-OP cases (`G_free`, `R_free`, `G_pin`, `R_pin`) are **not yet mesh-converged** at `201×89` or `251×113` because the 25-km dipping weak crustal channel ($4000\times$ viscosity contrast) still sharpens as horizontal trench spacing drops ($41.2 \to 30.9 \to 24.7 \to 19.8$ km), whereas locked `R_fix` stabilizes at $-3.66$ MPa K$^{-1}$ (`-3.664` on `201×89`, `-3.665` on `251×113`). Quoted brackets represent fixed-mesh bisection uncertainty only, not mesh error.
- **Cross-mesh robust findings (`121×57 → 161×73 → 201×89`, and `251×113` box):**
  1. **Dynamic global switch window (`G_free → G_pin`):** `0.791 → 0.734 → 0.684` MPa K$^{-1}$ (`201×89` fixed-mesh bounds `[0.612, 0.725]`; `G_free` `-2.147` `[-2.1875, -2.1250]` to `G_pin` `-2.830` `[-2.8500, -2.8000]`).
  2. **Matched compliant regional window (`R_free → R_pin`):** stable across all four meshes at `0.806 → 0.775 → 0.821 → 0.802` MPa K$^{-1}$ (`201×89` `[0.738, 0.850]`, `251×113` `[0.650, 0.850]`).
  3. **Regional fixed-vs-free kinematic extreme (`R_free → R_fix`):** widens with resolution (`1.124 → 1.151 → 1.412 → 1.554` MPa K$^{-1}$), exceeding `G_free → G_pin` by `1.42× → 1.57× → 2.07×` (`201×89` `[1.86, 2.41]×`). On every mesh, the dominant share comes from kinematic OP locking ($u_{\text{OP}}=0$) vs lithospheric compliance (`R_free→R_fix / R_free→R_pin = 1.39× → 1.48× → 1.72× → 1.94×`; `R_pin − R_fix = +0.318 → +0.376 → +0.591 → +0.752` MPa K$^{-1}$), while matched global-vs-regional window narrowing (`R_free→R_pin / G_free→G_pin = 1.02× → 1.06× → 1.20×`, `[1.02, 1.39]×` on `201×89`) is secondary.
  4. **Global-vs-box absolute offsets:** Global dynamic closure and far-field plate mobility shift both `G_free` (`+0.315 → +0.163 → +0.105` `[+0.062, +0.188]` MPa K$^{-1}$) and `G_pin` (`+0.330 → +0.205 → +0.242` `[+0.200, +0.300]` MPa K$^{-1}$) strictly warmer (more stagnation-prone) than `R_free` and `R_pin` on every mesh.
- **Mechanistic checks confirmed on both `161×73` and `201×89` (`data/p6_fine_confirm/`, 24 runs):** Rigid-craton `G_pin_rig` translates faster than `R_pin_rig` at $\gamma_{660}=-3.5$ MPa K$^{-1}$ (`4.1×` on `161×73`: `-0.57` vs `-0.14` cm yr$^{-1}$; `3.3×` on `201×89`: `-0.69` vs `-0.21` cm yr$^{-1}$, `f_LM,30 = 0.388` vs `0.540`); thickening an unanchored 2-plate overriding plate (`G_2pl`, $h_{\text{OP}}=50\to 260$ km at $-2.5$) slows $|v_{\text{OP}}|$ `2.54×` (`161×73`) and `2.75×` (`201×89`) without switching mode (`f_LM,30 = 0.033 -> 0.028` and `0.032 -> 0.079`, all **S**); time-dependent `R_driven(v_OP(t))` closely tracks `G` across both `161×73` (6 runs, mean `+0.006`) and `201×89` (4 runs, $\Delta f_{\text{LM},30} \in [0.000, +0.019]$, mean `+0.011`, zero mode flips); and constant-velocity `R_driven(U_OP)` at $-3.5$ is non-monotonic on both meshes (`201×89`: `0.005` at `-3`, peak `0.549` at `+1`, `0.198` at `+2` cm yr$^{-1}$). A 3-mesh `h_c = 50 km` control test (`v_OP = -5.03 -> -5.01 -> -4.92` cm yr$^{-1}$, `f_LM,30 = 0.670 -> 0.667 -> 0.656`) directly confirms that sub-cell averaging of `h_c = 25 km` drives the mobile-OP mesh drift.
- **Excluded / open:** Cylindrical-curvature boundary shifts (`G` vs `P`), mesh-converged absolute mobile-OP boundaries ($\Delta s \ll 25$ km), 3D spherical toroidal flow, multi-plate networks, compressibility/latent heat, non-Newtonian rheology, and converged coupling/yield/transient/ablation sweeps remain open.

## Repository Layout

- `solution.md` — Complete scientific report, multi-mesh tables, convergence diagnosis, and scope limits.
- `result.json` — Machine-readable claim, open parts, verification summary, and weakest step.
- `reproduce.sh` — End-to-end compilation, analytical benchmark verification, lubrication scaling, and figure/summary regeneration (~10 s on 1 core).
- `code/` — C/OpenBLAS Stokes + thermal diffusion + RK2 marker solver (`stokes_slab.c`), Python simulator (`subduction_sim.py`), 8 analytical verification benchmarks (`verify_benchmarks.py`), 1D 2-layer lubrication scaling (`theory_balance.py`), batch/bisection runners (`run_suite.py`, `run_fine_confirm.py`), and analysis/plotting script (`analyze_and_plot.py`).
- `data/` — 192 reproducible simulation outputs (`p1_main`: 49, `p1b_bisect`: 26, `p5_conv`: 93, `p6_fine_confirm`: 24), `theory_balance.json`, and `analysis_summary.json`.
- `figures/` — Generated publication figures (`fig1_morphologies.png`–`fig4_convergence_and_collapse.png`).

## Quick Reproduction

```bash
bash reproduce.sh
```
See `solution.md` Sec. 7 for commands to rerun individual simulation batches from scratch.
