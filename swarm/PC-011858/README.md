# PC-011858: Reverse Ostwald Ripening of Vapor Bubbles in Three-Dimensional Active Brownian Spheres

**Claim status:** Partial continuum-level result (no particle-level reverse Ostwald ripening demonstrated).

This submission addresses both whether purely repulsive 3D spherical active Brownian particles (ABPs) exhibit reverse Ostwald ripening of vapor bubbles and which added continuum ingredients flip the 3D bubble Ostwald tension $\sigma_{\mathrm{V}}$ negative while keeping the capillary-wave tension $\sigma_{\mathrm{cw}} = \frac{1}{2}(\sigma_{\mathrm{V}} + \sigma_{\mathrm{L}}) > 0$.

## Summary of Current Results

1. **Purely repulsive 3D spherical ABPs (no reversal observed; conditional analytical criterion):**
   - Inside the Langford–Omar (2025) 3D mechanical closure (mapped exactly onto the Bureković et al. 2026 $\mathcal{O}(\nabla^4)$ theory with $\bar{\nu} \equiv 0$), the bubble Ostwald tension satisfies an exact sign identity: $\sigma_{\mathrm{V}} > 0$ strictly whenever $Q(\rho) = \bar{U}(\rho) p_C'(\rho)/[p_C(\rho) - p_C(\rho_{\mathrm{V}})]$ decreases on $(\rho_{\mathrm{V}}, \rho_{\mathrm{L}})$.
   - Measured 3D fluid equations of state ($D_R = 0.05$) give strictly decreasing discrete $Q(\rho)$ for both WCA (`10.93 -> 1.46`) and soft harmonic spheres $k=50$ (`10.73 -> 1.35`), and 5/5 direct 3D two-bubble particle runs (athermal WCA 2 seeds + $\Delta t/2$, thermal WCA $D_t=0.02$, harmonic $k=50$) show normal Ostwald ripening ($V_1 \to 0$).
   - Within the same mechanical closure, a nonzero dense-phase residual motility floor $u_{\min} > 0$ (e.g., $u_{\min}=0.05$ at $\ell_o=150 \Rightarrow \sigma_{\mathrm{V}} = -0.323, \sigma_{\mathrm{cw}} = +18.64$) or slower motility arrest $\beta_u < 1$ ($\beta_u=0.70 \Rightarrow \sigma_{\mathrm{V}}=-0.777$) drives $Q'(\rho)>0$ near $\phi_{\mathrm{L}}$ and flips $\sigma_{\mathrm{V}}<0$ (continuum closure only; not simulated in particles).

2. **Variance-sensitive quorum sensing (QS) — continuum theory (untruncated nonlocal 1-body Fokker–Planck equation):**
   - Consider isotropic, torque-free motility $v_i = \bar{v}(\rho_{\mathrm{eff}}(\mathbf{r}_i))$ with $\rho_{\mathrm{eff}} = \rho_{\mathcal{K}} - b_0\operatorname{Var}_{\mathcal{K}}(\rho_{\mathcal{K}})$.
   - **Withdrawn DD-$\mathcal{O}(\nabla^4)$ values:** Fixing a sign error in the pseudodensity adjoint ODE ($+2\bar{\nu}\psi$ rather than $-2\bar{\nu}\psi$) withdraws the earlier diffusive-gradient negative tensions ($\sigma_{\mathrm{V}} = -0.064$ at $b_0=0.49$; $\sigma_{\mathrm{V}} = -0.795, \sigma_{\mathrm{cw}} = +7.63$ at $b_0=0.55$) and proves analytically that $\sigma_{\mathrm{V}} > 0$ and $\sigma_{\mathrm{L}} > 0$ strictly for all $b_0$ in the DD-$\mathcal{O}(\nabla^4)$ limit.
   - **Authoritative shallow-quench negative-tension window (untruncated nonlocal 1-body Fokker–Planck equation, `full_nonlocal_fp_3d.py`):** Solving the stationary 1-body 3D spherical Fokker–Planck Legendre hierarchy with the exact nonlocal 3D Gaussian $\rho_{\mathcal{K}}, \operatorname{Var}_{\mathcal{K}}(\rho_{\mathcal{K}})$ and unclamped $\bar{v}(\rho_{\mathrm{eff}})$ (no gradient truncation) yields $\sigma_{\mathrm{V}} < 0$ and $\sigma_{\mathrm{cw}} > 0$ with strictly positive $\rho_{\mathrm{eff}} \ge \rho_{\mathrm{V}} > 1.20$ everywhere and monotonic profiles:
     - $T = 3.0$ ($b_0 \in [4.5, 6.0]$): at $b_0 = 5.0$, $\sigma_{\mathrm{V}} = -0.05211$, $\sigma_{\mathrm{L}} = +0.24043$, $\sigma_{\mathrm{cw}} = +0.09416$, $\min\rho_{\mathrm{eff}} = +1.28845$ (converging on the refined $W=60, N=481, L_{\max}=6, R=800$ grid to $\sigma_{\mathrm{V}} = -0.05338, \sigma_{\mathrm{L}} = +0.24171, \sigma_{\mathrm{cw}} = +0.09417, \min\rho_{\mathrm{eff}} = +1.28851$, residual $5.6\times 10^{-12}$).
     - $T = 2.0$ ($b_0 \in [2.62, 3.11]$): at $b_0 = 2.75$, $\sigma_{\mathrm{V}} = -0.09120, \sigma_{\mathrm{cw}} = +0.34404, \min\rho_{\mathrm{eff}} = +1.20512$; at $b_0 = 3.0$, $\sigma_{\mathrm{V}} = -0.25747, \sigma_{\mathrm{L}} = +0.43011, \sigma_{\mathrm{cw}} = +0.08632, \min\rho_{\mathrm{eff}} = +1.22702$ (refined: $\sigma_{\mathrm{V}} = -0.26224, \sigma_{\mathrm{L}} = +0.43142, \sigma_{\mathrm{cw}} = +0.08459, \min\rho_{\mathrm{eff}} = +1.22699$, residual $2.2\times 10^{-14}$).
     - An independent Fourier-spectral linearized capillary-wave dispersion check (`spectral_capillary_check.py`) confirms strict linear stability ($\omega(q) < 0$ for all $q\in[0.002, 1.0]$) at $(T=3, b_0=5)$ and $(T=2, b_0=2.75, 3.0)$ and genuine dynamic instability ($\omega(q) > 0$ at small $q$) at the withdrawn points $(T=3, b_0=10)$ and $(T=2, b_0=6)$.
   - **Breakdown of truncated $\mathcal{O}(\nabla^4)$ MS gradient theory:** While the finite-$\tau$ multiple-scale (MS) $\mathcal{O}(\nabla^4)$ solver (`ostwald_var_qs_theory.py`) agrees closely with the full nonlocal FP solver near $T_c \approx 4.566$ ($T=4.3$: $0.6\%$ at $b_0=0$, $2.3\%$ at $b_0=10$), it breaks down quantitatively at the finite $b_0$ values needed for $\sigma_{\mathrm{V}} < 0$ (disagreeing in the sign of $\sigma_{\mathrm{V}}$ at $T=3, b_0=5$ [$+0.1019$ vs $-0.0521$] and $T=2, b_0=3$ [$+0.2359$ vs $-0.2575$]). In particular, the formerly cited MS examples $T=3.0, b_0=10.0$ and $T=2.0, b_0=6.0$ actually have **$\sigma_{\mathrm{cw}} < 0$** in the full nonlocal FP equation ($-0.0119$ refined to $-0.0129$, and $-0.0242$ refined to $-0.0260$) and are withdrawn. The direct spherical $J_r=0$ checks in `ostwald_var_qs_theory.py` use the same truncated $\mathcal{O}(\nabla^4)$ coefficients and therefore test only the truncated ODE solver, not the gradient truncation. At the deep quench $T=0.5$ used in particle runs, every negative-$\sigma_{\mathrm{V}}$ MS point ($b_0\ge 2.5$) has $\min\rho_{\mathrm{eff}} \le -17.5 < 0$, so the gradient theory does not support the clamped $T=0.5$ particle model.

3. **3D particle simulations — particle-level reverse Ostwald claim withdrawn:**
   - The earlier claim that $T=0.5, b_0=1.5$ particle runs demonstrate two-bubble reverse Ostwald ripening is **withdrawn**: the original underdense runs (`R_qs_b15_*`, archived in `solution.md` Table 4b) had $+46\text{–}60\%$ total vapor growth, net $V_2$ expansion in two seeds, and fission/pinch-off.
   - New binodal-matched $T=0.5$ runs (`data/M_qs_*.csv`, Table 4a) show normal ripening at $b_0=0$ (2 seeds, $\Delta\rho_{\mathrm{out}}<0$ on 17/17 frames) and $b_0=1.25$ ($V_1: 742\to 27$, 6/6 frames). At the clamping threshold $b_0=1.42$ (3 seeds) and matched $b_0=1.50$, clamping arrests small-bubble collapse without producing reproducible constant-volume, fission-free two-bubble reverse exchange (at $b_0=1.42$, 1/3 seeds equalizes cleanly with $\Delta V_{\mathrm{tot}}=+2.1\%$ and $V_{\mathrm{oth}}\le 5$, 1/3 rebounds to $V_2(100)>V_2(0)$, and 1/3 fissions to $V_{\mathrm{oth}}=924$; matched $b_0=1.50$ runs still pinch off with $V_{\mathrm{oth,max}}=221\text{–}421$).
   - The shallow-quench unclamped nonlocal Fokker–Planck regime ($T=2.0, 3.0$) has not been tested in 3D particle simulations.

## File Manifest & Reproduction

All scripts run single-threaded (`OMP_NUM_THREADS=1`):

- `solution.md` — full analytical derivations, tables, diagnostics, and limitations.
- `result.json` — machine-readable summary of the revised partial claim and verification.
- `full_nonlocal_fp_3d.py` → `nonlocal_fp_check.json` — authoritative untruncated nonlocal 3D spherical 1-body Fokker–Planck scans ($T=3.0, 2.0$), multi-axis convergence checks ($\Delta x, W, L_{\max}, R$), near-$T_c$ benchmark ($T=4.3$), equal-parameter ablation, and current-residual decomposition.
- `spectral_capillary_check.py` → `spectral_capillary_check.json` — independent Fourier-spectral planar coexistence and linearized transverse capillary-wave dispersion check ($\omega(q)$, $q\in[0.002, 1.0]$).
- `closed_bubble_fp_check.py` → `closed_bubble_fp_check.json` — closed-center 3D spherical bubble verification on $r\in[0, R+45]$ ($R=25, 40, 60, 100$).
- `ostwald_var_qs_theory.py` → `ostwald_b0_scan.json` — SymPy verifications (exact adjoint $+2\bar{\nu}\psi$, DD positivity theorem, finite-$\tau$ 3D MS coefficients), corrected DD-$\mathcal{O}(\nabla^4)$ scan, truncated MS $\mathcal{O}(\nabla^4)$ scans, and truncated-PDE spherical $J_r=0$ cross-checks.
- `exact_theory_checks.py` → `theory_summary.json` — Langford–Omar (2025) exact $Q(\rho)$ theorem, convergence, $\ell_o\le 8000$ asymptotics, $\beta_u$ and $u_{\min}$ scans.
- `theory_3d_ostwald.py` — general $\mathcal{O}(\nabla^4)$ solver benchmarks (Model B, AMB+) and screening of alternative mechanisms.
- `sim_3d_abp.cpp` — 3D overdamped spherical ABP simulator (`g++ -O3 -std=c++17 sim_3d_abp.cpp -o sim_3d_abp -lm`).
- `analyze_results.py` → `data/summary_metrics.json` — aggregates all 33 simulation CSVs in `data/`, radial profiles, and measured fluid EOS $Q(\rho)$.

```bash
OMP_NUM_THREADS=1 python3 exact_theory_checks.py
OMP_NUM_THREADS=1 python3 ostwald_var_qs_theory.py
OMP_NUM_THREADS=1 python3 full_nonlocal_fp_3d.py
OMP_NUM_THREADS=1 python3 spectral_capillary_check.py
OMP_NUM_THREADS=1 python3 closed_bubble_fp_check.py
OMP_NUM_THREADS=1 python3 analyze_results.py
```
