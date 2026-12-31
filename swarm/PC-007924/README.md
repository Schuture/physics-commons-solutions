# PC-007924: Frictional Soliton in Suspension Pipe Flow — Two-Phase Dilation–Darcy Model at Raised Permeability (Near-Onset Contraction, Full-Pipe Outlet-Lip Nucleation at $2\tau_c$, and 1.5D Length-Scaling Limits)

**Verdict:** `partial`

## Summary of Revised Claim

This folder contains a coupled 1.5D axisymmetric two-phase pipe flow model (Boyer–Guazzelli–Pouliquen rheology, Wyart–Cates frictional contact activation, Reynolds dilatancy, 2D axisymmetric Darcy pore pressure with impermeable wall $\partial_r P_f|_{r=R}=0$, 1.5D radial momentum balance, and exact global pipe force balance), together with uniform-flow linear stability analysis, an independent 2D axisymmetric MAC Stokes solver, Mode 1–3 pore-pressure ablations, co-moving-frame Newton continuation, and full-pipe seed-free nucleation checks.

### What is shown (at raised permeability)
- **Axial compaction–dilation localization without diameter-scaled length selection:** Static ($L_w = 16, 24, 32 R$) and dynamical Mode 1–3 + pure-1D-axial ablations (`run_ablations.py`, `ablation_table.csv`) show that axial compaction–dilation balance is required to localize a traveling soliton, while disabling radial Darcy variation ($k_r \equiv 0$) leaves $w_{50}$ unchanged within $0.5\text{–}2.1\%$ (`PERC`: $1.99 R$ vs $2.00 R$; `noPerc`: $2.93 R$ vs $2.87 R$). Consequently, **this 1.5D model does NOT explain or select a geometric soliton length proportional to $R$ and independent of $L$ or $\kappa$** (the earlier one-diameter claim is withdrawn): in `PERC`, $w_{50}$ grows with $L$ ($1.31 \to 3.25 R$ over $L = 0.06\text{–}0.60\text{ m}$), grows with permeability ($1.61 \to 2.71 R$ over $k_m = 40\text{–}300$; stopping at $k_m = 30$), varies with $\gamma_0$ ($1.80 \to 2.37 R$), and stays nearly constant in millimetres across $R = 3.0, 5.15, 7.0\text{ mm}$ at $L = 0.2\text{ m}$ ($9.97, 10.28, 10.60\text{ mm}$; stopping at $R = 10, 17\text{ mm}$), all collapsed by an approximate 1D axial dipole scaling ($w_{50}/\ell_{\text{1D}} = 1.54\text{–}1.87$). Co-moving-frame Newton continuation (`run_comoving_continuation.py`) extends `PERC` down to $k_m = 10$ ($w_{50} = 1.84 R$) and $R = 15\text{ mm}$ at fixed $L/R$ ($w_{50} = 1.71 R$), remaining $>93\%$ 1D axial up to a low-$C_D$ jamming limit without transitioning to radial screening.
- **Near-onset contraction:** At fixed geometry ($k_m = 100, L = 0.2\text{ m}, R = 5.15\text{ mm}$), `PERC` gives $w_{50}$ falling from $2.39 R$ to $1.43 R$ as $\langle\tau_w\rangle/\tau_c$ drops from $2.90$ to $1.05$ (`noPerc`: $3.75 \to 1.59 R$).
- **Full-pipe outlet-lip nucleation at $\langle\tau_w\rangle/\tau_c = 2.0$ (and $\ge 1.5$):** Uniform Poiseuille flow loses stability abruptly at $\tau_w = \tau_c$ (`linear_stability.py`), and 2D MAC Stokes solves show an exit stick-slip wall-stress divergence ($\sim \Delta r^{-0.45}$ over $0.29\text{–}0.33 R$; `stokes_2d_check.py`). On the **full pipe length** $L_w = L/R = 38.835$ at $k_m = 30, \langle\tau_w\rangle/\tau_c = 2.00$ (`run_diagnostics.py`, `run_nucleation_check.py`, `nucleation_table.csv`), seed-free runs with an imposed exit-lip stress enhancement ($A_{\text{lip}} = 0.8, L_{\text{lip}} = 0.5$) nucleate first at the outlet (`noPerc`: $t = 1.12, x = -0.88 R$ vs control $t = 4.65, x = -30.19 R$; `PERC`: $t = 1.26, x = -0.88 R$ vs control $t = 4.41, x = -30.94 R$), detach upstream, and clamp both boundaries ($f_{\text{exit}} \le 0.0004, f_{\text{in}} = 0.0000$). Outlet-first nucleation persists under halved timestep ($\Delta t_{\max} = 0.02$), finer mesh ($232\times 14$), joint refinement ($232\times 14, \Delta t_{\max} = 0.02$: `noPerc` $t = 1.03, w_{50} = 2.68 R$; `PERC` $t = 1.16, w_{50} = 1.51 R$), ultra-fine refinement ($310\times 16, \Delta t_{\max} = 0.02$: $t = 0.99, w_{50} = 2.51 R$ / $t = 1.11, w_{50} = 1.50 R$), a longer full pipe ($L = 0.3\text{ m}, L_w = 58.25 R$: identical $t = 1.12$ / $1.26$), weaker lip ($A_{\text{lip}} = 0.4$), Stokes-matched lip length ($L_{\text{lip}} = 0.30 R$), a parameter-free 2D MAC Stokes exit stress field (`run_stokes_lip_check.py`, `stokes_lip_and_ramp.csv`: $t = 2.62$ / $2.94$ vs matched controls $3.40$ / $3.24$), and down to $\langle\tau_w\rangle/\tau_c = 1.50$. The earlier truncated-window ($16 R$) nucleation claim at $k_m = 30, \langle\tau_w\rangle/\tau_c = 1.30$ is **withdrawn**: full-pipe runs at $1.3\text{–}1.4\,\tau_c$ nucleate at the inlet because elevated bulk Darcy diffusivity $C_D \propto k_m$ plus advective washout caps local lip suction (persisting even under undrained-exit $\partial_x\psi|_{x=0}=0$ or Neumann $\partial_x\phi = \partial_x f = 0$).
- **Near-wall structure and 2D Stokes validation:** Converged $96\times 16$ snapshots at $k_m = 100, \langle\tau_w\rangle/\tau_c = 2.0$ give $\delta_\phi = 0.19\text{–}0.25 R$ and $\dot\gamma_w = 2.4\text{–}4.9\,U_c/R$ ($12\text{–}25\text{ s}^{-1}$), validated within $5.8\text{–}7.4\%$ on $\tau_w^{\max}$ by the 2D MAC Stokes solver (`U_w^down/U_w^up = 2.41–2.47` vs Bougouin `2.17`), with a stress-dependent wall-depletion slip scaling reconciling $U_w(50\,\mu\text{m})/U = 0.041$ (laminar) and $0.596$ ($2\text{ kPa}$ soliton).

### What remains open
1. Geometric length selection ($\ell \sim D \propto R$ independent of $L$ and $\kappa$); radial compaction screening at fine-cornstarch permeability ($k_m = 1$) is an untested hypothesis.
2. Full-pipe near-onset ($1.05\text{–}1.4\,\tau_c$) outlet nucleation at lower permeability without low-$C_D$ solver stalling, and slow-ramp competition with inlet-BC pinning.
3. Direct time-marching at fine-cornstarch permeability ($k_m = 1, L = 2\text{ m}$) and large pipe radii ($R = 10, 17\text{ mm}$), time-coupled 2D axisymmetric Stokes dynamics, and the Fig. 3D bubble-expansion magnitude gap.

## Files & Reproduction

- Report & metadata: `solution.md`, `result.json`, `README.md`
- Scripts: `sim_soliton.py`, `stokes_2d_check.py`, `linear_stability.py`, `analytical_checks.py`, `run_diagnostics.py`, `run_nucleation_check.py`, `run_stokes_lip_check.py`, `run_ablations.py`, `run_comoving_continuation.py`, `run_slip_check.py`, `run_convergence.py`, `digitize_fig3c.py`, `make_figures.py`
- Archived data & figures: `bougouin_fig3c_digitized.csv`, `convergence_table.csv`, `sensitivity_table.csv`, `ablation_table.csv`, `ablation_summary.json`, `comoving_continuation.csv`, `slip_table.csv`, `nucleation_table.csv`, `nucleation_summary.json`, `stokes_lip_and_ramp.csv`, `analytical_summary.json`, `diagnostics_summary.json`, `soliton_snapshot_perc.npz`, `soliton_snapshot_noperc.npz`, `fig_soliton_structure.png`, `fig_scaling_convergence.png`, `fig_length_scaling_ablations.png`, `fig_nucleation.png`

Reproduce all outputs from inside this folder:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 bash -c '
  python3 analytical_checks.py &&
  python3 linear_stability.py &&
  python3 stokes_2d_check.py &&
  python3 run_diagnostics.py &&
  python3 run_nucleation_check.py &&
  python3 run_stokes_lip_check.py &&
  python3 run_ablations.py &&
  python3 run_comoving_continuation.py &&
  python3 run_slip_check.py &&
  python3 run_convergence.py &&
  python3 make_figures.py
'
```
