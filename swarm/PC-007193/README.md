# PC-007193: Hadronic–CFL Vortex Matching in Ginzburg–Landau Theory

**Verdict:** Partial result (static mean-field $SU(3)_C \times U(1)_{\rm em} \times U(1)_B$ Ginzburg–Landau classification of topological matching rules, color-magnetic boundary regimes, and proton flux-tube matching; non-perturbative dense QCD boundary realization, quantum worldsheet phases, fermions, entrainment, hyperon/meson-condensed phases, vortex dynamics, and a continuum 3D compact-boojum pinch constraint remain open).

See [`solution.md`](solution.md) for the full derivation, convergence tables, and explicit caveats, and [`result.json`](result.json) for the structured claim and verification record.

---

## Summary of Main Results

1. **Exact topological rules ($e=0, m_s=0$):**
   - **Baryon circulation** permits $1\to 1$, $3\to 3$, and $3\to 1_{\rm Ab}$, and forbids $1\to 1_{\rm Ab}$.
   - **Exact $SU(3)_C$ GNO quantization:** A single non-Abelian CFL vortex carries $\mathbb{Z}_3$ center holonomy $\exp(i g_s \Phi_C^{(1)} t^8) = e^{2\pi i/3}\mathbf{1}_3 \neq \mathbf{1}_3$ and cannot terminate on a smooth $SU(3)_C$ GNO monopole. Smooth GNO termination is allowed iff $n_1 + n_2 + n_3 \equiv 0 \pmod 3$; a color-singlet triplet `BDM + CP1+ + CP1-` has $\vec{\Phi}_C = \vec{0}$ identically.
   - **Generalized Aharonov–Bohm identity:** $e^{i Q_{\rm gen}^{\rm CNY}} = e^{i\pi/3} O_\Omega^{\rm CSY}$. By Stokes' theorem, across any classical interface where $O_\Omega$ jumps from $1$ to $e^{2\pi i/3}$, an isolated $1\to 1$ vortex must be encircled by radial color-magnetic flux $\Phi_C^{(1)}$.

2. **Energetics across color-magnetic boundary regimes:**
   - **Dual superconductor / color dielectric (`BC-N`, $\kappa_H \to 0, \sigma_C = 0$):** Color flux escapes smoothly into the hadronic bulk and $1\to 1$ wins unconditionally.
   - **Strict color-flux exclusion (`BC-D`, $B^c = 0$ for $z \le 0$):** Three straight parallel $1\to 1$ vortices whose color fluxes spread laterally in a planar CFL-side Meissner color-flux sheet of thickness $\lambda_C$ cost
     $$E_{\rm sheet}(d_v) = 3 C_{\rm sheet}^{\rm GL}(w, \kappa_{\rm GL})\ln\!\left(\frac{d_v}{\xi}\right) + \mathcal{O}(1),$$
     which reduces to
     $$E_{\rm sheet}^{\rm London}(d_v) = \frac{3\Phi_8^2}{4\pi\lambda_C}\ln\!\left(\frac{d_v}{\xi}\right) + \mathcal{O}(1)$$
     in the **sharp-interface London (strongly type-II, $\kappa_{\rm GL} = \lambda_C/\xi \gg 1$, $w \to 0$) approximation**. In our GL functional at $e=0, g_s=1.5$ ($\kappa_{\rm GL} = 1.86$), condensate suppression near the interface lowers the per-vortex coefficient from the sharp-interface London value $1.4186$ to $C_{\rm sheet}^{\rm GL} = 1.2066$ ($85.1\%$) even as $w \to 0$ ($f_\Phi^{\rm bg}(0)/v_\Phi^Q = 0.5034$) and to $1.0772$ ($75.9\%$) at $w=1.0$ ($f_\Phi^{\rm bg}(0)/v_\Phi^Q = 0.4335$), matching 2D `gl_cyl` `bc2 - bc1` differential slopes (`1.1942–1.1988` at $w=0.1, N_z=129$ and `1.0873` at $w=1.0, R=32\to 48$) and converging to sharp London as $1 - \ell_{\rm eff}(w)/\lambda_C + \mathcal{O}(\kappa_{\rm GL}^{-2})$ (`0.8505 -> 0.9861` for $\kappa_{\rm GL} = 1.86 \to 55.7$). By contrast, a compact $3\to 3$ boojum scales linearly in $d_v$ in the Beltrami Nambu–Goto model ($E_{\rm booj}^{\rm compact} = \alpha_{\rm booj}(\eta)\mathcal{T}_{\rm core} d_v$, $\alpha_{\rm booj} = 0.7926$ at $\eta_{\rm ns} = 1.000$), giving sharp-London neutron-star ratios $\sim 3.65\times 10^7\text{–}9.96\times 10^8$ (GL $m_A = 150.2$ MeV) or $\sim 2.2\times 10^7\text{–}6.1\times 10^8$ (weak-coupling $m_M = 245.3$ MeV) for $P = 1\text{–}1000$ ms, with finite-$\kappa_{\rm GL}$ condensate suppression lowering $E_{\rm sheet}$ by an additional $\mathcal{O}(1)$ factor.
   - **Hadronic $\mathbb{Z}_3$ strings (`BC-S`, $\sigma_C > 0$):** A Steiner tree $\sqrt{3}\sigma_C d_v$ competes with a compact boojum only if lateral CFL-side spreading is forbidden.
   - **3D relaxation checks and $3\to 1_{\rm Ab}$ comparison:** Axisymmetric 2D `gl_cyl` cannot represent a pinched $3\to 3$ boojum, and pinned 3D runs (`pin_waist=1,2,3`) measure a lattice-scale bypass dipole or single-site core pin rather than a continuum compact boojum. In all **released** (`pin_waist=0`) 3D Cartan (`gl_3d`) and full non-Abelian $SU(3)_C$ (`gl_3d_su3`) simulations performed, bent initial states relaxed to the **same unpinched, separated $1\to 1$ vortex state** as the corresponding runs started from unbent (`ic=straight`) vortices—with mutual $1/r$ superfluid repulsion in the finite Dirichlet box bowing those vortices outward in the bulk (e.g., mid-height radius $r_1 = 5.96$, $r_{\phi_0} = 6.07$ for boundary $R_v = 3.0$ in the main $29\times 29\times 25$ Cartan run; gauge-invariant $r_1 = 4.42$, $r_{\phi_0} = 4.95$ for $R_v = 2.5$ in the $21\times 21\times 17$ $SU(3)_C$ runs, and $r_1 = 4.56$, $r_{\phi_0} = 4.97$ in $25\times 25\times 21$). $3\to 1_{\rm Ab}$ costs $1.38\text{–}1.72$ times three separate $1\to 1$ vortices in 2D `gl_cyl` ($g_s = 0.5\text{–}4.0$, $R=16$), $1.71\text{–}2.26$ in 1D `solve_bvp` ($g_s = 0.5\text{–}6.0$, $R=30$), and $+9.29\text{ to }+9.51$ above the unbent-IC relaxed state in 3D `gl_3d` ($R_v = 2\text{–}5$).

3. **Electromagnetism, proton flux tubes, and flavor breaking:**
   - A $\nu_p = -1$ proton flux tube decomposes into $\Phi_M^{(p)} = -\pi/g_M$ and $\Phi_{\tilde{A}}^{(p)} = -\pi\cos^2\theta_Q/\tilde{e}$ (not a bulk Dirac monopole; $\nabla\cdot\vec{B}^{\rm em} = \nabla\cdot\vec{B}^8 = 0$ everywhere). The exact closed-form half-space London/Maxwell spreader matches `gl_cyl` `P1` ($\lambda_M$ within $2.0\%$, $B_r^M$ median error $5.04\%$, flux balance $1.0\%$); coupled 1D planar GL lowers the two-sided sharp-interface London slopes (`P1 = 0.2962`, `P2b - P2a = 4.7393`) to `0.2527` (`4.0439`) as $w\to 0$ and `0.2402` (`3.8427`) at $w=0.5$ (matching 20k-iter `gl_cyl` `3.7850` within $1.5\%$).
   - Aligned `1n + 2p -> 1 BDM + B_tilde` (and `1n + 1p -> CP1+ + B_tilde`) cancels $\Phi_M^{\rm sheet} = 0$ identically ($|\Phi_M^{\rm sheet}| \le 0.008$ at $R = 16\text{–}32$). Confined `BDM -> CP1+` junctions at $e \neq 0$ radiate $\Phi_{\tilde{A}}^{\rm rad} = -3\pi\sin^2\theta_Q/\tilde{e}$, yielding a pure $SU(3)_C$ GNO monopole.
   - Under flavor breaking ($v_1 = v_2 = v < v_3$), a 3-vortex sum or coincident $(1,1,1)$ vortex spontaneously carries $\Phi_8^{\rm tot} = \frac{2\pi}{g_s}\frac{\sqrt{3}(v_3^2 - v^2)}{v^2 + 2v_3^2}$ and $\Phi_3^{\rm tot} = \sqrt{3}\Phi_8^{\rm tot}$ (matched to $0.087\%$ in `gl_cyl` at $\epsilon_s = 0.25$).

---

## Files

- Documentation & metadata: `solution.md`, `result.json`, `README.md`
- Analytical & 1D solvers: `analytic_checks.py`, `boojum_theory.py`, `planar_gl_sheet.py`
- 2D/3D C++17 Ginzburg–Landau solvers: `gl_cyl.cpp`, `gl_3d.cpp`, `gl_3d_su3.cpp`
- Reproduction & table builders: `reproduce.sh`, `build_tables.py`
- Summary data (`data/`): `analytic_summary.json`, `planar_gl_sheet.csv`, `cyl_R_scaling.csv`, `cyl_suites.csv`, `cyl_w01_sharp.csv`, `cyl_w01_Nz129_diff.csv`, `cyl_kappa_gl_check.csv`, `cyl_proton_em.csv`, `cyl_proton_20k.csv`, `proton_P1_flux_balance.csv`, `gl3d_summary.csv`, `gl3d_unzip_trajectory.csv`, `su3_check.json`, `dbg_str_profile.csv`, `dbg_bcn_profile.csv`, `rel_boojum_29_profile.csv`, `pin3_r0_profile.csv`, `pin3_r3_profile.csv`, `su3_str_21_profile.csv`, `su3_rel_21_profile.csv`, `su3_str_25_profile.csv`, `su3_rel_25_profile.csv`

---

## Reproduction

```bash
# Fast analytic, 1D planar-GL, C++ build, FD gradient checks, and 2D/3D smoke tests (~2 min):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 bash reproduce.sh

# Full suite reproducing all 1D, 2D cylindrical, 3D Cartan, and 3D SU(3)_C runs:
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 FULL=1 bash reproduce.sh
```
