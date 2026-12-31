# PC-008508: Real-Time Evolution of Critical Baryon Correlations Through Freeze-Out

Self-contained solution, solver, verification suite, benchmark, data, and figures for **PC-008508** within linearized fluctuating $4\times 4$ Hydro+ / coupled Model H on Bjorken $0+1$D and $1+1$D Woods–Saxon radial-flow backgrounds, using a continuum $(2+1)$-flavor lattice-QCD plus exact-derivative 3D Ising equation of state.

## Summary of Headline Results

**Canonical assumptions:** Bjorken $0+1$D expansion initialized in local equilibrium at $\tau_i = 1.0\text{ fm}$ with $T_i = 110, 120,$ and $160\text{ MeV}$ along isentropes $m = s/n = 6.95, 7.70,$ and $11.15$ for three assumed critical points—**CEP-A** $(89.93, 600)\text{ MeV}$, **CEP-B** $(107.00, 635)\text{ MeV}$ (fRG), and **CEP-C** $(115.98, 500)\text{ MeV}$—with Ising mapping $(w,\rho,\alpha_2)=(5,1,0^\circ)$, $f_\xi=0.5$, $\xi_0=0.5\text{ fm}$, Model H baseline diffusivity $D_0=0.5\text{ fm}$, freeze-out gap $\Delta T_f = 6\text{ MeV}$ below crossover, and rapidity acceptance $y_{\max} = 1.0$. Real-space inverse Fourier transforms use a cosine-tapered $Q_{\max} = 16\text{ fm}^{-1}$ ($N_Q = 641$) grid on a **$16\text{ fm}$** spatial window ($\Delta x \in [0.1, 16.0]\text{ fm}$, converged to $0.06\%$ at $Q_{\max} = 24\text{ fm}^{-1}$).

1. **Equal-time freeze-out separation ($\Delta T_f = 6\text{ MeV}$, $y_{\max}=1$):**
   - Total Model H ratios $R_{\rm full/eq} = 0.342, 0.490, 0.230$ closely track the non-critical Model H baselines $R_{\rm nc/eq,nc} = 0.322, 0.490, 0.202$ (while coupled non-conserved Model A already gives higher non-critical baselines $0.753, 0.627, 0.786$ for $\Gamma_0=1\text{ fm}^{-1}$ and $0.820, 0.890, 0.809$ for $\Gamma_0=8\text{ fm}^{-1}$ than full ratios $0.582, 0.509, 0.631$ and $0.804, 0.651, 0.802$). Total suppression, the total Model H–Model A gap, and strong $T_i$ sensitivity (lowering $T_i$ to $100, 114, 130\text{ MeV}$ moves Model H $R_{\rm full/eq}$ to $0.622, 0.884, 0.473$ alongside non-critical $0.575, 0.871, 0.416$) are predominantly non-critical baryon-conservation and Bjorken-expansion effects.
   - Separated coupled critical contribution $I_{\rm crit} = I_{\rm full} - I_{\rm nc}$ versus the **constant-$D_0$ no-slowing-down control** (`critical_slowing_down=False`, replacing the Kawasaki diffusivity factor in $\lambda_{\rm crit}$ by $D_0$ while keeping the static singular susceptibility):
     - **Crossover ($\Delta T_f = 0$):** Model H gives $I_{\rm crit}/I_{\rm eq,crit} = \mathbf{0.0028, 0.0103, 0.0047}$, whereas the constant-$D_0$ control already gives $\mathbf{0.0039, 0.0128, 0.0060}$ (shifted $<0.1\%$ if $\zeta_{\rm crit}=0$). Crossover values $\lesssim 1\%$ are primarily due to conserved diffusion ($D_0 Q^2$), static Ornstein–Zernike narrowing ($Q\lesssim 1/\xi$), and short transit time; critical slowing down adds a further $-28.9\%, -19.7\%, -22.2\%$ reduction ($I_{\rm crit}^{\rm H}/I_{\rm crit}^{\rm ctrl} = 0.711, 0.803, 0.778$).
     - **$\Delta T_f = 2\text{ MeV}$:** Model H gives $I_{\rm crit}/I_{\rm eq,crit} = \mathbf{0.229, 0.551, 0.337}$ vs control $\mathbf{0.366, 0.708, 0.496}$ ($I_{\rm crit}^{\rm H}/I_{\rm crit}^{\rm ctrl} = 0.625, 0.778, 0.680$).
     - **Canonical freeze-out ($\Delta T_f = 6\text{ MeV}$):** Model H retains positive critical memory $I_{\rm crit}/I_{\rm nc} = \mathbf{+1.79\%, +0.45\%, +6.23\%}$ vs control $\mathbf{+2.89\%, +0.58\%, +9.17\%}$ ($I_{\rm crit}^{\rm H}/I_{\rm crit}^{\rm ctrl} = 0.621, 0.775, 0.679$; on CEP-B $I_{\rm crit}/I_{\rm eq,crit} = 0.655$ vs control $0.846$), with negative real-space conservation dips at $\Delta x = 10.2, 4.0,$ and $12.3\text{ fm}$ inside the $16\text{ fm}$ window.

2. **Consistent CEP-B freeze-out curve ($\Delta T_f = 6\text{ MeV}$, $\mu_{B,f} = 515.7\text{–}611.4\text{ MeV}$):**
   - At fixed initial offset $T_i - T_{\rm co}(\mu_i) = 20\text{ MeV}$ ($\tau_i = 1\text{ fm}$), total ratios are smooth ($0.528\text{–}0.491$, tracking non-critical $0.525\text{–}0.490$) while $I_{\rm crit}/I_{\rm eq,crit}$ drops from $0.840$ ($m=10.5$; peak $0.863$ at $m=9.5$) to $0.525$ ($m=7.3$). Without critical slowing down, the constant-$D_0$ control still falls from $0.909$ ($m=10.5$; $0.959$ at $m=9.5$, peak $0.987$ at $m=8.6$, $0.960$ at $m=8.2$) to $0.761$ ($m=7.3$), so critical slowing down accounts for part of the drop, reducing the isolated ratio $I_{\rm crit}^{\rm H}/I_{\rm crit}^{\rm ctrl}$ monotonically from $0.924$ to $0.690$ ($0.948 \to 0.772$ at $15\text{ MeV}$ offset; $0.974 \to 0.797$ at fixed $\tau_f/\tau_i = 2.00$, where the control drops $1.565 \to 0.929$ vs Model H $1.524 \to 0.741$).

3. **Coupled unequal-time critical correlator ($\tau_{\rm peak} \to \tau_f$, $Q = 0.25\text{ fm}^{-1}$):**
   - For the primary coupled $4\times 4$ difference $W_{nn}^{\rm crit}(\tau, \tau'; Q) = \sqrt{\tau\tau'}\,C_{nn}^{\rm crit}(\tau, \tau'; Q) = W_{nn}^{\rm full} - W_{nn}^{\rm nc}$, the peak-to-freeze-out ratio $W_{nn}^{\rm crit}(\tau_f,\tau_{\rm peak};Q)/W_{nn}^{\rm crit}(\tau_{\rm peak},\tau_{\rm peak};Q)$ (including the Bjorken Wigner factor $\sqrt{\tau_f/\tau_{\rm peak}} = 1.497, 1.166, 1.433$, and identically equal to $\sqrt{\tau_{\rm peak}/\tau_f}$ at $Q=0$) at $Q = 0.25\text{ fm}^{-1}$ is **$\mathbf{0.679}$ (CEP-A), $\mathbf{0.855}$ (CEP-B), and $\mathbf{0.635}$ (CEP-C)**, compared with $0.645, 0.845,$ and $0.529$ in the constant-$D_0$ control.
   - In unscaled comoving density covariance $C_{nn}^{\rm crit}(\tau_f,\tau_{\rm peak};Q)/C_{nn}^{\rm crit}(\tau_{\rm peak},\tau_{\rm peak};Q)$, the corresponding $Q = 0.25\text{ fm}^{-1}$ ratios are **$\mathbf{0.453}$, $\mathbf{0.733}$, and $\mathbf{0.443}$** (control: $0.431, 0.725, 0.369$).
   - The clipped fixed-$p$ single-mode diagnostic (`evolve_isolated_crit_mode`) is retained only as a secondary diagnostic because its $n_m(\tau_f)/n_m(\tau_{\rm peak})$ projection breaks exact $Q=0$ baryon conservation.

## Files in This Folder

- `solution.md` — Full derivation, verification, convergence tables, results, caveats, and literature comparison.
- `result.json` — Structured claim, verification summary, prior work, and caveats.
- `ising_eos.py`, `qcd_ising_hydro_eos.py`, `tf_pdg2020.dat` — Continuum $(2+1)$f lattice-QCD + exact-derivative 3D Ising equation of state.
- `hydro_modelh.py` — Linearized $4\times 4$ Hydro+/Model H (with `critical_slowing_down` control toggle), Model A, and $1+1$D radial hydrodynamics solver.
- `run_pc008508.py` — Main production driver producing `results_pc008508.json`.
- `verify_basics.py` — Standalone 10-test verification suite (exact thermodynamics, Kawasaki series, FDT/KMS, conservation, Sogabe–Yin limit, radial-to-Bjorken limit, `expm` unequal-time cross-check, radial volume & batch-vs-scalar conservation, rapidity dip, constant-$D_0$ control, and continuous `Radau` ODE + PSD audit).
- `bench_2204.py`, `bench_2204.json` — Benchmark reproducing Pradeep et al. `2204.00639` Fig. 7.
- `make_figures.py`, `fig1_spectra_and_spatial.png`, `fig2_unequal_time_and_memory.png`, `fig3_freezeout_modelH_vs_modelA.png`, `fig4_radial_and_sensitivity.png` — Figure generator and publication figures (using the $16\text{ fm}$ spatial window).

## Reproduction (1 CPU Core)

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_basics.py   # ~100 s (10/10 PASS)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 bench_2204.py      # ~25 s
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_pc008508.py    # ~19.3 min
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 make_figures.py    # ~2 s
```
