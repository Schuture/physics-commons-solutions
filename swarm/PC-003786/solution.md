# PC-003786: Robustness of Multifield Inflation to Strongly Inhomogeneous Initial Conditions (1+1D Planar Full GR)

> **Scope & Symmetry Limitation:** All full-GR PDE simulations in this work are strictly scoped to **1+1D planar symmetry** with periodic spatial coordinate $x \in [0, L]$ ($T^1$ topology) and translational symmetry in $y, z$ (retaining the full symmetric $3\times 3$ spatial metric $\gamma_{ij}(t,x)$ and extrinsic curvature $K_{ij}(t,x)$, including both shear polarizations). Accordingly, all numerical thresholds apply to 1+1D planar GR and **do not establish 3+1D universality**: spherical black-hole collapse, transverse gravitational-wave mixmaster dynamics, and 3D random-phase mode coupling are absent. In addition, for **class (iii) hybrid models**, all reported thresholds count only **accelerated e-folds in the pre-waterfall inflationary valley before $\phi$ reaches $\phi_{\rm crit}$** ($|\phi| > \phi_{\rm crit}$ and $|\chi| < 0.5\,M_{\rm hyb}$); the waterfall transition itself is not tested by these thresholds (Section 4.4). Throughout, $M_{\rm Pl} \equiv 1/\sqrt{8\pi G} = 1$.

---

## 1. Executive Summary (Raise vs. Lower Thresholds)

We compare a matched single-field Starobinsky plateau control ($V_{\rm plat}(\phi) = V_0(1 - e^{-\gamma\phi})^2$, $\gamma = \sqrt{2/3}$, $\phi_0 = 6.0\,M_{\rm Pl}$, $N_{\rm hom} \approx 101.4$) against all three multifield extensions using **two independent 1+1D planar full-GR PDE codes** — a pole-free BSSNOK cosmological $1+\log$ solver ([bssn1d_2field.cpp](file://bssn1d_2field.cpp)) and an orthonormal-tetrad CMC solver ([tetrad_cmc_2field.cpp](file://tetrad_cmc_2field.cpp)) — across **both** matching conventions:

- **Convention (a) [fixed total $\Omega$ budget]:** Fixed $\Omega_{\rm grad,tot}^{\rm tgt} = 0.05$ (split equally across $\phi,\chi$ for two-field runs), bisecting the nominal kinetic target $\Omega_{\rm kin,tot}^{\rm tgt}$. For the Starobinsky models (control, (i), (ii), where inflation ends dynamically at $V(0,0)=0$), this is the threshold above which **no spatial region** completes $60$ accelerated e-folds. For the class (iii) hybrid models (where $V(\phi,0) \ge V_0 > 0$ never vanishes in the control), this is the threshold above which no spatial region completes **$60$ accelerated e-folds before $\phi$ reaches $\phi_c$** (counting $N_{\rm val}$ only while $|\phi| > \phi_c$ and $|\chi| < 0.5 M$; the waterfall stage itself is not tested). Because solving the momentum constraint diverts longitudinal shear $\Omega_\sigma^0$ from kinetic energy and because $\frac{1}{2}g^2\phi^2\chi^2$ alters initial $\rho_V$, we **always report three quantities separately**: nominal target $\Omega_{\rm kin,tot}^{\rm tgt}$, post-constraint $\Omega_{\rm kin,tot}^0$, and total kinetic+shear budget $\Omega_{\rm kin,tot}^0 + \Omega_\sigma^0$.
- **Convention (b) [fixed inflaton fluctuation + added $\chi$]:** Fixed inflaton gradient-to-potential ratio $r_{g\phi} \equiv \langle \frac{1}{2}(\partial_x\phi)^2\rangle_{\rm nom}/V(\phi_0,0) = 0.25$ (with equal added $r_{g\chi} = r_{g\phi}$ and $r_{k\chi} = r_{k\phi}$ for two-field runs), bisecting the inflaton kinetic threshold $r_{k\phi}^{\rm crit} \equiv \frac{1}{2}\dot\phi_{\rm nom}^2/V(\phi_0,0)$ in the **common control energy unit** $V(\phi_0,0)$ (using total accelerated e-folds $N_{\rm acc}\ge 60$ for (i)–(ii) and pre-waterfall valley e-folds $N_{\rm val}\ge 60$ before $\phi$ reaches $\phi_c$ for (iii)).

**Headline Answer (Regime A, $k/H_0 = 1.0$, $\phi_0 = 6.0$ for (i)–(ii), $\phi_0 = 5.5$ for (iii)):**

| Case | Conv (a) nominal $\Omega_{\rm kin,tot}^{\rm tgt}$ | Conv (a) post-constraint $\Omega_{\rm kin,tot}^0 + \Omega_\sigma^0$ | Conv (b) inflaton $r_{k\phi}^{\rm crit}$ | Gradient rescue $r_{g\phi}^{\min}$ (at $r_{k\phi}=5$) |
| :--- | :---: | :---: | :---: | :---: |
| **Control (1-field)** | `0.7172` (**baseline**) | `0.7193` (`0.5088 + 0.2105`) | `3.285` | `0.586` |
| **(i) Light uncoupled** ($m_\chi/H_{\rm inf}=0\text{--}0.3$) | **RAISES** (`0.7942–0.7974`) | **RAISES** (`0.7949–0.7978`; same-sign `0.7966`, opp-sign `0.7857`) | **LOWERS** (`2.980–3.051`, $-7\text{ to }-9\%$) | **Harder** (`0.840`, **raises** needed grad) |
| **(ii) Potential-coupled** ($\lambda_g \equiv g^2/V_0 = 0.05\text{--}5.0$) | **RAISES** monotonically (`0.7963 → 0.8997`) | **Crossover:** RAISES at $\lambda_g \le 0.2$ (`0.780 → 0.769`), **LOWERS** at $\lambda_g \ge 1.0$ (`0.675 → 0.515`; same-sign $\lambda_g=0.5$: `0.697 < 0.719`) | **Crossover:** LOWERS at $\lambda_g = 0.05$ (`3.051`), **RAISES** for $\lambda_g \ge 0.2$ (`3.566 → 6.449`, $+96\%$) | **Easier** for $\lambda_g \ge 0.2$: drops monotonically `0.770 → 0.549 → 0.420 → 0.336 → 0.248 → 0.148` |
| **(iii) Smooth hybrid — pre-waterfall valley only\*** ($M=1.0, \phi_c=2.5, c_\phi=2.0$; ctrl `0.6646` / `2.716` $= 8.03\,V_0$) | **Crossover:** RAISES at $\chi_0\le 0.50$ (`0.7525 → 0.7214`), **LOWERS** at $\chi_0=0.90$ (`0.6442` vs `0.6646`) | **Crossover:** RAISES slightly at $\chi_0=0.05,0.25$ (`0.6956, 0.6940`), **LOWERS** at $\chi_0=0.50,0.90$ (`0.6633 → 0.5899` vs `0.6667`) | **Crossover:** slight dip at $\chi_0=0.05$ (`2.590` / `7.66 V0`, $-4.6\%$), then **RAISES** monotonically at $\chi_0=0.25,0.50,0.90$: `2.795 → 3.042 → 3.365` (`8.26 → 8.99 → 9.95 V0`, $+24\%$; same-sign: `2.679 → 3.519`) | **Crossover (`hybM1`):** slightly harder at $\chi_0=0.05,0.25$ (`0.974, 0.839` vs `0.810` ctrl), **easier** at $\chi_0=0.50,0.90$ (`0.703 → 0.558`, $-31\%$) |

*\*Class (iii) scope note:* All class (iii) hybrid thresholds count only **accelerated e-folds completed before $\phi$ reaches $\phi_c$** ($N_{\rm val}$, requiring $|\phi| > \phi_c$ and $|\chi| < 0.5 M$ for the two-field model and $|\phi| > \phi_c$ for the control). They are **not** thresholds above which no region completes 60 total accelerated e-folds, and **the waterfall stage itself is not tested**: at the moment the last grid point crosses $\phi_c$, $\max_x|\chi| \le 8.1\times 10^{-5}$ globally across all `hybM1` Conv (b) brackets and $|\chi| \sim 7\times 10^{-38}$ at the peak-$\phi$ patch. Including post-$\phi_c$ accelerated e-folds allows regions above these thresholds to exceed 60 e-folds on the false-vacuum ridge while the single-field control inflates indefinitely ($V(\phi,0) \ge V_0 > 0$), and classical post-$\phi_c$ evolution fails mesh convergence at unresolved $\mathbb{Z}_2$ domain walls (Section 4.4).

**Key physical mechanisms:**
1. **Why (i) raises total $\Omega_{\rm kin,tot}$ yet lowers $r_{k\phi}^{\rm crit}$:** In the exact homogeneous limit ($\phi_0 = 6.0$), splitting total kinetic energy equally between $\phi$ and a massless $\chi$ raises $\Omega_{\rm kin,tot}^{\rm crit}$ from `0.3787` ($r=0.610$) to `0.5904` ($r_{\rm tot}=1.442$) because $\dot\phi_0$ falls by $1/\sqrt{2}$, shortening the kination roll $\Delta\phi_{\rm kin}$. This survives full GR regardless of momentum cancellation: same-sign constructive shear (`s_kin_chi = -1, d_chi = 0`) yields $\Omega_{\rm kt}^0+\Omega_\sigma^0 = 0.7966$ vs. control `0.7188`, and opposite-sign exact zero-shear (`s_kin_chi = +1, d_chi = 0, \Omega_\sigma^0 = 0.0000`) yields `0.7857` vs. `0.7188`. Strong TT shear (`a1=0.6, a2=0.4`) likewise preserves the ordering (`0.8382` vs. `0.7462`). In Convention (b), adding $r_{k\chi} = r_{k\phi}$ doubles total kinetic energy and prolongs kination, lowering the critical inflaton kinetic ratio $r_{k\phi}^{\rm crit}$ by $7\text{--}9\%$.
2. **Why (ii) flips sign with $\lambda_g = g^2/V_0$:** The coupling term $\frac{1}{2}g^2\phi^2\chi^2$ adds positive effective potential energy during kination, boosting Hubble friction ($H$) and damping $\dot\phi$ before $\chi$ settles to $0$. This sharply **raises** $r_{k\phi}^{\rm crit}$ (up to `6.449`, nearly $2\times$ control at $\lambda_g=5$) and monotonically **lowers** the gradient energy $r_{g\phi}^{\min}$ required to rescue a fast-rolling patch. Simultaneously, $\frac{1}{2}g^2\phi^2\chi^2$ inflates $\Omega_V^0$ (from `0.156` to `0.440`), squeezing the post-constraint kinetic+shear budget $\Omega_{\rm kt}^0+\Omega_\sigma^0$ below the single-field control for $\lambda_g \ge 1.0$ (and at $\lambda_g = 0.5$ with same-sign momentum, `0.6966 < 0.7188`).
3. **Why (iii) exhibits the same stabilizing-potential crossover as (ii) in the pre-waterfall valley ($\phi_0 > \phi_{\rm crit}$):** Along any slice with $\phi > \phi_{\rm crit}$, $\partial_\chi V = \frac{4V_0\chi}{M_{\rm hyb}^2}(\phi^2/\phi_{\rm crit}^2 - 1 + \chi^2/M_{\rm hyb}^2) > 0$ for all $\chi > 0$, so $\chi = 0$ is the **unique stabilizing minimum** rather than a waterfall instability edge (the tachyonic instability only opens once $\phi < \phi_{\rm crit}$). Dynamical traces confirm that for all $\chi_0 \in [0.05, 0.90]$ at $\phi_0=5.5$, $\chi$ damps to $|\chi| < 10^{-3}$ within $t \approx 30$ ($\sim 2.5$ e-folds), and by the time the last grid point crosses $\phi_{\rm crit}=2.5$ ($\sim 60$ e-folds later), $\max_x|\chi| \le 8.1\times 10^{-5}$ globally (`hybM1` Conv (b)) and $|\chi| \sim 7\times 10^{-38}$ at the peak-$\phi$ patch. Thus the class (iii) thresholds strictly measure **60 accelerated e-folds in the pre-waterfall valley before $\phi$ reaches $\phi_{\rm crit}$**, and **do not test the waterfall stage itself** (Section 4.4). At tiny $\chi_0=0.05$, $V(\phi_0,\chi_0) = 1.0065\,V(\phi_0,0)$ adds negligible potential lift while the added $\chi$ kination slightly lowers $r_{k\phi}^{\rm crit}$ (`2.716 → 2.590`, $-4.6\%$) and raises $r_{g\phi}^{\min}$ (`0.810 → 0.974`), paralleling Class (i). For $\chi_0 = 0.25, 0.50, 0.90$, the stabilizing wall $\phi^2\chi^2/\nu^4$ lifts $V(\phi_0,\chi_0)$ to $1.16\times, 1.67\times, 3.33\times V(\phi_0,0)$ ($V(\phi_0,0)=2.9554\,V_0$), boosting Hubble friction $H$ during kination and monotonically **raising** the pre-waterfall $r_{k\phi}^{\rm crit}$ above the control (`2.795 → 3.042 → 3.365`, i.e., `8.26 → 8.99 → 9.95 V0` vs. `8.03 V0` control; same-sign momentum `2.679 → 3.519`), while monotonically lowering $r_{g\phi}^{\min}$ (`0.974 → 0.558`). Simultaneously, this potential lift inflates $\Omega_V^0$ (up to `0.367`) and squeezes the post-constraint kinetic+shear fraction $\Omega_{\rm kt}^0+\Omega_\sigma^0$ below the control (`0.689 → 0.585` in Conv (b), `0.667 → 0.590` in Conv (a)). Notably, in the low-kinetic homogeneous ODE limit ($r_{g\phi}=0$, pre-waterfall $r_{k\phi}^{\rm crit}\approx 0.37$), the downward coupling force $\partial_\phi V \supset 2\phi\chi^2/\nu^4$ outweighs Hubble damping of the small $\dot\phi_0$ and lowers $r_{k\phi}^{\rm crit}$ (`0.373 → 0.263`), whereas in strongly kinetic-dominated inhomogeneous GR ($r_{k\phi}\sim 3$) enhanced Hubble friction on the large $\dot\phi_0$ dominates.
4. **No finite pure-gradient failure up to York saturation at $\phi_0 = 6.0$ (or $5.5$), $k/H_0 = 1.0$:** At small kinetic energy ($r_{k\phi}=0.25$), **all** tested models (control, (i), (ii), (iii)) pass $60$ e-folds up to $r_{g\phi}=500$ ($\Omega_{\rm grad,tot}^0 = 0.723\text{--}0.906$), because the Hubble-scale gradient restoring force locks $\phi$ near the plateau (generalizing the restoring-force rescue of Corman & East [2212.04479]); in the hybrid models, 60 accelerated e-folds are already completed before $\phi$ reaches $\phi_c$ (hence $N_{\rm acc} \ge N_{\rm val} \ge 60$ as well).
5. **Exact classical scale invariance & quantum-runaway ($B_{\rm multi}$) boundary:** In dimensionless `omega`/`ratio` initial data, classical GR depends only on $\lambda_g \equiv g^2/V_0$ and dimensionless ratios, verified to 12 digits across $V_0/M_{\rm Pl}^4 \in \{10^{-2}, 10^{-4}, 10^{-6}\}$. Only the quantum-runaway diagnostic $B_{\rm multi} \equiv \frac{3}{2\pi^2} H^4/\dot\phi^2$ (Shterenberg et al. [2608.24997] Eq. (10)) breaks scale invariance ($B_{\rm multi} \propto V_0/M_{\rm Pl}^4$): slow-roll runaway ($B_{\rm multi} > 1$) begins at $\phi_{\rm sr} = 8.07\,M_{\rm Pl}$ for $V_0 = 10^{-4}\,M_{\rm Pl}^4$ and $\phi_{\rm sr} = 16.53\,M_{\rm Pl}$ for CMB-scale $V_0 = 10^{-10}\,M_{\rm Pl}^4$.

---

## 2. Numerical Formulations, Initial Data, and Models

### 2.1 Dual Full-GR 1+1D Planar PDE Solvers
All PDEs evolve full $3\times 3$ symmetric spatial geometry with variation strictly along periodic $x \in [0, L]$ ($\partial_y = \partial_z = 0$), minimally coupled to two canonical scalar fields $(\phi, \chi)$ with total potential $V(\phi, \chi)$:

1. **Production solver — BSSNOK cosmological $1+\log$ ([bssn1d_2field.cpp](file://bssn1d_2field.cpp)):**
   Evolves 22 PDE variables $\{\phi_B, \tilde\gamma_{ij}, K, \tilde A_{ij}, \tilde\Gamma^i, \alpha, \phi, \Pi_\phi, \chi, \Pi_\chi\}$ plus local e-fold counters $(N_{\rm acc}, N_{\rm val})$ where $\gamma_{ij} = e^{4\phi_B}\tilde\gamma_{ij}$, $\det\tilde\gamma = 1$, $K = -3H$ ($K<0$ for expansion), $\Pi_I = \alpha^{-1}\partial_t\phi_I$, and shiftless damped cosmological $1+\log$ slicing:
   $$\partial_t \alpha = -c_1 \alpha (K - \langle K\rangle) - c_2 |\langle K\rangle|(\alpha - 1), \qquad \beta^i = 0, \quad c_1 = c_2 = 1.$$
   Spatial derivatives use 4th-order centered finite differences (direct 5-point stencil for $\partial_x^2$), RK4 time stepping, algebraic projection ($\det\tilde\gamma=1, \operatorname{tr}\tilde A=0$), and 6th-order Kreiss–Oliger dissipation ($\sigma_{\rm KO}=0.05$ in production; $\sigma_{\rm KO}=0$ in PDE convergence and cross-code checks). Because there is no elliptic lapse solve, it avoids CMC de Sitter ceiling poles and evolves cleanly through closed-curvature patches, turnaround, coupled oscillations, waterfall transitions, and reheating. Local accelerated e-folds $N_{\rm acc}$ integrate $\alpha(-K/3)$ whenever $K<0$ and $V > \Pi_\phi^2 + \Pi_\chi^2 + \tilde A_{ij}\tilde A^{ij}$. For all Starobinsky models (control, (i), (ii)), $N_{\rm val} \equiv N_{\rm acc}$ identically and pass/fail (`any_inf_60`) tests $N_{\rm acc}^{\max} \ge 60$. For hybrid models (with the default `--require_valley_for_hyb 1 --hyb_chi_gate 1`), $N_{\rm val}$ additionally requires $|\phi| > \phi_{\rm crit}$ and $|\chi| < 0.5\,M_{\rm hyb}$ (or $|\phi| > \phi_{\rm crit}$ for the 1-field hybrid control), and `any_inf_60` tests $N_{\rm val}^{\max} \ge 60$ — i.e., **60 accelerated e-folds completed before $\phi$ reaches $\phi_{\rm crit}$**, excluding any post-$\phi_{\rm crit}$ waterfall stage (analyzed separately in Section 4.4, which also tests `--hyb_chi_gate 0` to include the initial $t<15$ transient where $|\chi| > 0.5\,M_{\rm hyb}$ while $|\phi| > \phi_{\rm crit}$).

   > **Diagnostic note on `max_M` scaling:** In `bssn1d_2field.cpp`, `max_H_rel = |H_res| / ((2/3)K^2 + 2\rho)` is strictly dimensionless and scale-invariant, whereas `max_M = |M_a| / \sqrt{(2/3)K^2 + 2\rho}` is the unscaled coordinate-covector residual (`\propto \sqrt{V_0}` and `a = e^{2\phi_B}` relative to the physical norm `e^{-2\phi_B}|M_x|/H^2`). Section 7 verifies exact $\max M \propto \sqrt{V_0}$ scaling across 4 decades of $V_0$ and exact 4th-order spatial convergence in both `l2_H` and `l2_M`.

2. **Cross-validation & benchmark solver — Orthonormal-tetrad CMC ([tetrad_cmc_2field.cpp](file://tetrad_cmc_2field.cpp)):**
   Implements the mean-curvature-normalized orthonormal-tetrad CMC Einstein–scalar system of Garfinkle, Ijjas, & Steinhardt [2304.12150] Appendix A (Eqs. 52–60) extended to two scalar fields, with two verified fixes essential for stability and convergence:
   - **Sign correction in Eq. (54) ($\tilde\partial_t \bar n_{ab}$):** Appendix A of [2304.12150] prints $-\epsilon^{cd}_{(a}\bar\Sigma_{b)c}\bar D_d\tilde{\mathcal N}$. Testing both signs against constraint conservation shows `-` blows up constraints while `+` matches exact RK4 16×/halving down to `1e-15`.
   - **Momentum-constraint substitution in Eq. (55) ($\tilde\partial_t \bar A_c$):** Substituting Eq. (60) for $\bar D_a\bar\Sigma^a_c$ eliminates the constraint-violating elliptic growth mode ($\sigma = c k/\sqrt{3}$) and yields clean 4th-order convergence across all six constraints.
   Also provides a `--rigid_flrw 1` mode for rigid-background hybrid tests following [1406.2869], Weyl invariants $(\hat C, \hat P)$, and $B_{\rm multi}$.

### 2.2 Spectral York Conformal Initial Data & Non-Uniqueness Audit
Both solvers construct exact periodic CMC constraint-satisfying initial data on a conformally flat slice $\gamma_{ij} = \psi^4\delta_{ij}$, $K = -3h_0$, solving the momentum constraint analytically via radix-2 FFT for the longitudinal trace-free shear $A_{11}^L$ ($\partial_x A_{11}^L = -(Q_\phi\partial_x\phi + Q_\chi\partial_x\chi)$, $A_{22}^L = A_{33}^L = -\frac{1}{2}A_{11}^L$) and solving the Lichnerowicz Hamiltonian equation
$$\partial_x^2\psi + \frac{1}{8}(Z^2 + Q_\phi^2 + Q_\chi^2)\psi^{-7} - \frac{3}{4}\left(h_0^2 - \frac{V(\phi,\chi)}{3}\right)\psi^5 + \frac{1}{8}\left((\partial_x\phi)^2 + (\partial_x\chi)^2\right)\psi = 0$$
by Newton iteration with an $O(N)$ cyclic-pentadiagonal Woodbury solver to `id_ham_res < 1e-12` (relative to $\max(1, h_0^2)$).

> **Lichnerowicz–York Branch Audit (Retraction of Wide-Bracket Artifacts):** When local potential peaks satisfy $V(x) > 3 h_0^2$ (e.g., large $\frac{1}{2}g^2\phi^2\chi^2$ or steep $M_{\rm hyb}=0.5$ hybrid spikes at large $\Omega_{\rm grad}$), the coefficient $h_0^2 - V/3$ changes sign and the uniqueness theorem fails. An unconverged Newton iteration then triggers the outer $h_0$-rescaling loop in `solve_york_id`, jumping onto a secondary $(\psi < 1\text{ or }\psi \gg 1, h_0)$ root. We explicitly audited $(\psi_{\min}, \psi_{\max}, h_0, \text{id\_ham\_res})$ on **every** quoted threshold row: all 24 bracketed `A_kin_a`/`A_kin_b` rows in `thresholds_regimeA.csv` satisfy $\psi \in [0.968, 1.133]$ and `id_ham_res <= 1.9e-12`. Three wide-bracket artifacts detected during the audit were **retracted and re-run cleanly**:
> - `A_grad_rescue_b` for `ii_coup_lg1.0`: initial `[0.01, 20.0]` bracket hit `id_failed` at `r_gp=5.0075` and a $\psi_{\max}=26.59$ spike at `5.027`; clean bracket `[0.05, 2.0]` gives `r_gp = [0.332, 0.339]` ($\psi \in [0.99, 1.03]$, identical at $N=256$ and $512$).
> - `scale_inv_V0_1e-4` and `1e-6` in `sensitivity.csv` at $\Omega_{kt}=0.40$: hit secondary $\psi\approx 0.79$ branch at $10^{-4}$; clean single-branch test at $\Omega_{kt}=0.80$ matches to 12 digits (Section 7).
> - `iii_hyb_c0.05` `N=512` convergence row at $\Omega_{kt}=0.55$: hit $\psi=[0.769,0.782]$ branch; replaced by smooth-$\psi$ `hybM1_c0.25` ($M_{\rm hyb}=1.0, \phi_c=2.5$), which exhibits exact 4th-order convergence across $N=128,256,512,1024$ (Section 7).

### 2.3 Potentials and Matching Conventions
All production runs use $V_0 = 10^{-2}$ (rescaling freely by exact classical invariance; Section 7), $k/H_0 = 1.0$, $\phi_0 = 6.0$ (Starobinsky) or $5.5$ (hybrid), $\Delta\chi = 0.7$, $m_\phi = m_\chi = 1$, and zero oscillating velocity ($f_{\rm osc} = 0$) unless varied in sensitivity checks:

- **Control (`starobinsky_1f`):** $V(\phi) = V_0 (1 - e^{-\gamma\phi})^2$, $\gamma = \sqrt{2/3}$, $N_{\rm hom}(\phi_0=6.0) \approx 101.4$.
- **(i) Light uncoupled (`starobinsky_light`):** $V_{\rm plat}(\phi) + \frac{1}{2} m_\chi^2 \chi^2$, $m_\chi = \mu_\chi H_{\rm inf} = \mu_\chi\sqrt{V_0/3}$ with $\mu_\chi \in \{0.0, 0.1, 0.3\}$, $\chi_0 = 0$.
- **(ii) Potential-coupled (`starobinsky_coupled`):** $V_{\rm plat}(\phi) + \frac{1}{2} g^2 \phi^2 \chi^2$ with dimensionless $\lambda_g \equiv g^2 / V_0 \in \{0.05, 0.2, 0.5, 1.0, 2.0, 5.0\}$, $\chi_0 = 0$.
- **(iii) Hybrid plateau waterfall (`hybrid_plat` vs. `hybrid_plat_ctrl`):**
  $$V(\phi,\chi) = V_0 \left[\left(1 - \frac{\chi^2}{M_{\rm hyb}^2}\right)^2 + c_\phi (1 - e^{-\gamma\phi})^2 + \frac{\phi^2\chi^2}{\nu^4}\right], \qquad \nu^4 = \frac{1}{2}\phi_{\rm crit}^2 M_{\rm hyb}^2,$$
  so the effective $\chi$ mass squared at $\chi=0$ vanishes exactly at $\phi = \phi_{\rm crit}$: $m_{\chi,\rm eff}^2(0) = \frac{4 V_0}{M_{\rm hyb}^2}(\phi^2/\phi_{\rm crit}^2 - 1)$. Primary smooth-$\psi$ model: `hybM1` ($M_{\rm hyb}=1.0, c_\phi=2.0, \phi_{\rm crit}=2.5, \phi_0=5.5$, $\chi_0 \in \{0.05, 0.25, 0.50, 0.90\}$; zero-velocity homogeneous pre-waterfall valley e-folds $N_{\rm val,ctrl}=91.94$, $N_{\rm val,2f}=91.88\text{--}78.48$). Secondary steep model from `thresholds_regimeA.csv`: $M_{\rm hyb}=0.5, c_\phi=2.0, \phi_{\rm crit}=2.0, \phi_0=5.5$ ($N_{\rm val,ctrl}=94.85$, $N_{\rm val,2f}=94.59\text{--}83.61$). Control sets $\chi \equiv 0$, so $V_{\rm ctrl}(\phi) = V_0[1 + c_\phi(1 - e^{-\gamma\phi})^2] \ge V_0 > 0$ never exits inflation dynamically unless terminated at $\phi = \phi_{\rm crit}$ (Section 4.4).
- **EPR hybrid benchmark (`hybrid_epr`):** $V(\phi,\chi) = V_0[(1-\chi^2/M^2)^2 + \phi^2/\mu^2 + \phi^2\chi^2/\nu^4]$ with Table 1 ratios of [1406.2869]: $M=0.03, \mu=500, \nu=0.015$ ($\phi_{\rm crit}=0.0106066$), $V_0=10^{-8}$.

In `omega` mode (Convention (a)), nominal target ratios $r_I = \Omega_I/(1-\Omega_{\rm tot})$ scale with the local background potential $V_{\rm here} = V(\phi_0, \chi_0)$. In `ratio` mode (Convention (b)), all gradient and kinetic ratios $(r_{gI}, r_{kI})$ scale against the **common control energy unit** $V_{\rm unit} = V(\phi_0, 0)$ (so $A_I = \sqrt{4 r_{gI} V(\phi_0, 0)}/k_I$ and $Q_{0I} = s_{{\rm kin},I}\sqrt{2 r_{kI} V(\phi_0, 0)}$, identical to $V(\phi_0, \chi_0)$ whenever $\chi_0 = 0$), while $\rho_{\rm est} = V(\phi_0, \chi_0) + V(\phi_0, 0)(r_{g\phi}+r_{k\phi}+r_{g\chi}+r_{k\chi})$ retains the true local potential energy to set $k_{\rm phys} = (k/H_0)h_0$ before recomputing $h_0$ from the slice-averaged $\langle\rho\rangle/3$ and solving the Lichnerowicz equation.

---

## 3. Benchmarks & Cross-Code Validation

All benchmark data are saved in [benchmarks.json](file://data/benchmarks.json) and [followup_part2.json](file://data/followup_part2.json).

1. **Benchmark 1 — Homogeneous Starobinsky limit vs. exact ODE** ($N_{\rm end}^{\rm exact} = 61.270223$, $\phi(N_e=50) = 3.537635579704$):
   - `tetrad_cmc_2field`: $|\phi(50) - \phi_{\rm exact}|$ converges from `1.06e-10` (`dt=0.05`) → `6.09e-12` (`0.02`) → `3.91e-12` (`0.01`, `max_H = 7.77e-13`) → `3.91e-12` (`0.005`, `max_H = 4.80e-14`), well below `1e-6`.
   - `bssn1d_2field`: $N_{\rm acc,end} = 61.269052$ (`|ΔN_e| = 1.17e-3`, `max_H = 3.64e-11`, reflecting discrete Raychaudhuri crossing).

2. **Benchmark 2a — Shterenberg et al. [2608.24997] 1+1D Starobinsky tetrad GR (`N=512`, $L=10/h_0$):**
   *(Note: uses periodic $k = 2\pi m/L$ interpretation of Eqs. (12)–(19) of [2608.24997].)*
   - **FM1 (anti-ultralocal failure):** $\hat C_0^{\max} = 585.3$, $\hat P_0^{\max} = 6.86$, $\Omega_{k\phi}^0 = 0.877$, $\Omega_{g\phi}^0 = 0.067$, $\Omega_V^0 = 3.31\times 10^{-5}$. When $\hat C$ drops to $10^{-10}$, $\phi = 2.595 < 5.45\,M_{\rm Pl}$ (the minimum required for $60$ e-folds stated in [2608.24997]), giving $N_{\rm acc}^{\max} = 12.39 \ll 60$ (`N_smooth = 6.54`, `max_H = 4.82e-5`, `max_M = 1.12e-9`).
   - **FM2 (quantum-runaway failure, $V_0$ scaled to $10^{-4}\,M_{\rm Pl}^4$):** $\hat C_0^{\max} = 299.0$, $\Omega_{g\phi}^0 = 0.9992$, $\phi_{\rm avg,f} = 9.97$, yielding $B_{\rm multi}^{\min} = 22.36 > 1$ sustained for `7.2` e-folds (`max_H = 5.94e-9`, `max_M = 3.50e-11`). Run stopped at `rk2_fail` after $9.78$ e-folds when $\tilde{\mathcal N}$ approached its ceiling, well after establishing FM2.

3. **Benchmark 2a-cross — Independent PDE Cross-Code Comparison (`bssn1d_2field` vs. `tetrad_cmc_2field`, $N=256$, $\sigma_{\rm KO}=0$):**
   On a smooth two-field light model ($\phi_0=6.0, \chi_0=0.5, \mu_\chi=0.1, \Omega_{g\phi}=\Omega_{g\chi}=0.05, \Omega_{k\phi}=\Omega_{k\chi}=0.20, \Delta\chi=0.7$), comparing spatial averages interpolated onto matched $H$ slices (`max_H_bssn = 2.00e-8`, `max_H_tet = 1.16e-8`):

   | $H_{\rm slice}$ | $\phi_{\rm avg}$ (BSSN) | $\phi_{\rm avg}$ (Tetrad) | $|\Delta\phi|$ | $\chi_{\rm avg}$ (BSSN) | $\chi_{\rm avg}$ (Tetrad) | $|\Delta\chi|$ |
   | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
   | `0.075` | `5.93431` | `5.93429` | `2.03e-5` | `0.56563` | `0.56564` | `3.48e-6` |
   | `0.070` | `5.87025` | `5.87016` | `8.78e-5` | `0.62954` | `0.62955` | `1.65e-5` |
   | `0.065` | `5.78915` | `5.78895` | `1.94e-4` | `0.71011` | `0.71006` | `5.75e-5` |
   | `0.060` | `5.67393` | `5.67341` | `5.22e-4` | `0.82308` | `0.82272` | `3.61e-4` |

   Agreement at $2\times 10^{-5}\text{--}5\times 10^{-4}$ across two completely distinct formulations confirms both implementations (residual difference reflects slicing difference between cosmological $1+\log$ and exact CMC). An earlier coupled comparison (`lambda_g=0.05`) in `benchmarks.json` also agreed to `0.5–0.7%` in `phi_avg, Om_V`.
   - **Direct `hybM1` cross-code validation (`[W6]` in [waterfall_audit.json](file://data/waterfall_audit.json), $N=256$, `ic_mode="ratio"`):** Comparing `hybM1_ctrl` ($r_{k\phi}=2.7148$), `c0.05` ($2.5889$), `c0.50` ($3.0398$), and `c0.90` ($3.3633$) between `bssn1d_2field` and `tetrad_cmc_2field` confirms exact 10-digit initial-data parity (`|Δh0| = |ΔL| = |ΔΩ_V0| = 0.0`) and close agreement at slow-roll entry ($H = 0.10$, after nonlinear kination and stabilizing-wall damping): $\phi_{\max}$ agrees to `1.99e-3` (`ctrl`: `5.32761` vs. `5.33820`), `1.03e-3` (`c0.05`: `5.06495` vs. `5.07018`), `9.38e-5` (`c0.50`: `5.05988` vs. `5.06036`), and `1.26e-5` (`c0.90`: `5.05208` vs. `5.05202`), with `max_H <= 3.2e-7` (BSSN) and `<= 7.4e-8` (tetrad).

4. **Benchmark 2b — Corman & East [2212.04479] quadratic restoring-force rescue** ($V = \frac{1}{2}m^2\phi^2, m=0.05, \phi_0=11.0, k/H_0=2.0$):
   Adding gradient energy consistently rescues kinetic collapse: at $r_{k\phi}=4.0$ (`24.51` hom $\to$ `27.80` at $r_{g\phi}=4.0$, `max_H=8.6e-5`); at $r_{k\phi}=9.0$ (`22.89` $\to$ `27.75` at $r_{g\phi}=9.0$, `max_H=1.1e-3`); at $r_{k\phi}=50.0$ (`19.47` $\to$ `26.69` at $r_{g\phi}=20.0$, `30.42` at $r_{g\phi}=99.0$, though `max_H=0.034–0.073` at $N=256$).

5. **Benchmark 3 — Easther, Price, & Rasero [1406.2869] hybrid waterfall (rigid FLRW vs. full GR, *qualitative*):**
   - Homogeneous `DOP853` vs. `bssn1d_2field` (`dt_pot_fac=0.05`) at `(phi0, chi0) = (0.06, 0.005)`, `t=2000`: $\phi_{\rm DOP}=-0.032051$ vs. $\phi_{\rm BSSN}=-0.032043$; $\chi_{\rm DOP}=-5.03\times 10^{-4}$ vs. $\chi_{\rm BSSN}=-4.98\times 10^{-4}$ (before chaotic Lyapunov divergence at $t\gtrsim 5000$).
   - 1D single-sine ensembles ($A \in \{0.05, 0.2, 0.5\}$ at $f \in \{0.1, 0.3, 0.6\}$ in `benchmarks.json`, and sub-horizon $A \in \{0.2, 0.5, 0.8\}$ at $f \in \{0.02, 0.04, 0.08\}$ in `followup_part2.json`, $N=64$): **0/9** fail→rescue and **0/9** succeed→survive in both rigid FLRW and full GR (threshold $N_{\rm val} \ge 5$). However, **GR backreaction shifts $N_{\rm acc}$ dramatically**: at moderate $\Omega_g \in [0.005, 0.027]$ ($f=0.04$), GR boosts $N_{\rm acc}$ by **3.8×–7.7×** over rigid FLRW (e.g., $\chi_0=0.005, A=0.2$: `0.145 → 1.031`; $A=0.8$: `0.071 → 0.546`), whereas at extreme $\Omega_g > 0.995$ ($f=0.08, A=0.2$), conformal collapse ($\psi \approx 0.051$) **reverses** rigid FLRW's boost (`0.881 → 0.026`). **Caveat:** Because $m_\chi \sim 200\text{--}326 H$, $N=64$ full-GR runs have elevated `max_H = 0.38–5.04`, and a 1D sine wave lacks [1406.2869]'s 3D Gaussian-random mode ensemble; this comparison is strictly qualitative.

---

## 4. Regime A Full-GR Threshold Tables (Control, (i), (ii), (iii))

All rows in Tables 4.1–4.3 are bracketed at $N=256$, verified on the unique $\psi \in [0.968, 1.133]$ York branch (`id_ham_res <= 1.9e-12`), with `max_H <= 9.5e-5` and zero turnaround (`turnaround = 0`). Source: [thresholds_regimeA.csv](file://data/thresholds_regimeA.csv), [followup_part2.json](file://data/followup_part2.json) (`[F1]–[F3]`), [hybrid_revision.json](file://data/hybrid_revision.json), and [waterfall_audit.json](file://data/waterfall_audit.json).

### 4.1 Cases (i) & (ii) vs. Single-Field Control ($\phi_0 = 6.0, s_{k\phi}=-1, s_{k\chi}=+1, \Delta\chi=0.7$)

| Model | Conv (a) nominal $\Omega_{kt}^{\rm tgt}$ | $\Omega_{kt}^0$ | $\Omega_\sigma^0$ | $\Omega_{kt}^0+\Omega_\sigma^0$ | $\Omega_V^0$ | Conv (b) $r_{k\phi}^{\rm crit}$ | $\Omega_{kt}^0$ (b) | $\Omega_\sigma^0$ (b) | `max_H` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `ctrl_1f` | `[0.7169, 0.7175]` | `0.5088` | `0.2105` | **`0.7193`** | `0.2328` | `[3.2734, 3.2969]` | `0.4996` | `0.2270` | `8.1e-5` |
| `(i) m_chi=0.0 H` | `[0.7939, 0.7945]` | `0.7561` | `0.0388` | **`0.7949`** | `0.1560` | `[2.9688, 2.9922]` | `0.7489` | `0.0511` | `9.5e-5` |
| `(i) m_chi=0.1 H` | `[0.7945, 0.7950]` | `0.7566` | `0.0388` | **`0.7954`** | `0.1555` | `[2.9688, 2.9922]` | `0.7488` | `0.0511` | `8.5e-5` |
| `(i) m_chi=0.3 H` | `[0.7971, 0.7976]` | `0.7589` | `0.0389` | **`0.7978`** | `0.1531` | `[3.0391, 3.0625]` | `0.7529` | `0.0504` | `9.5e-5` |
| `(ii) lg=0.05` | `[0.7960, 0.7966]` | `0.7422` | `0.0383` | **`0.7805`** | `0.1714` | `[3.0391, 3.0625]` | `0.7352` | `0.0496` | `9.5e-5` |
| `(ii) lg=0.2` | `[0.8224, 0.8229]` | `0.7309` | `0.0383` | **`0.7692`** | `0.1848` | `[3.5547, 3.5781]` | `0.7257` | `0.0440` | `8.1e-5` |
| `(ii) lg=0.5` | `[0.8393, 0.8398]` | `0.6913` | `0.0371` | **`0.7284`** | `0.2283` | `[3.9531, 3.9766]` | `0.6883` | `0.0392` | `8.0e-5` |
| `(ii) lg=1.0` | `[0.8546, 0.8551]` | `0.6397` | `0.0354` | **`0.6752`** | `0.2836` | `[4.3750, 4.3984]` | `0.6402` | `0.0346` | `8.5e-5` |
| `(ii) lg=2.0` | `[0.8730, 0.8736]` | `0.5746` | `0.0332` | **`0.6078`** | `0.3517` | `[5.0312, 5.0547]` | `0.5821` | `0.0291` | `9.2e-5` |
| `(ii) lg=5.0` | `[0.8994, 0.8999]` | `0.4851` | `0.0301` | **`0.5151`** | `0.4404` | `[6.4375, 6.4609]` | `0.5020` | `0.0216` | `9.4e-5` |

*Exact homogeneous ODE baseline (`[F1]`, $\phi_0=6.0$, uncoupled massless $\chi$):* 1-field $\Omega_{\rm kin}^{\rm crit} = 0.3787$ ($r_{k\phi}=0.610$); 2-field $\Omega_{\rm kin,tot}^{\rm crit} = 0.5904$ ($r_{k\phi}=0.721, r_{\rm tot}=1.442$). Full-GR longitudinal shear and Hubble-scale gradient restoring force raise both thresholds substantially above the homogeneous baseline while preserving the ordering.

### 4.2 Case (iii) Hybrid Model — Pre-Waterfall Valley Thresholds ($\phi > \phi_c, |\chi| < 0.5 M$; Waterfall Not Tested)

> **Criterion & Scope of Table 4.2:** Every threshold in this subsection (primary `hybM1`, same-sign check, homogeneous ODE baseline, and secondary $M_{\rm hyb}=0.5$) is a **pre-waterfall valley threshold** for completing 60 accelerated e-folds **before $\phi$ reaches $\phi_c$** ($N_{\rm val}^{\max} \ge 60$, counting only while $|\phi| > \phi_c$ and $|\chi| < 0.5 M$ for the two-field model and $|\phi| > \phi_c$ for the control). These are **not** thresholds above which no region completes 60 total accelerated e-folds, and **the waterfall transition itself is not tested** (Section 4.4 shows that when the last grid point crosses $\phi_c$, $\max_x|\chi| \le 8.1\times 10^{-5}$ globally in `hybM1` Conv (b) and $|\chi| \sim 7\times 10^{-38}$ at the peak-$\phi$ patch).

For `hybM1` at $\phi_0 = 5.5$, the common control energy unit is $V(\phi_0, 0) = 2.9554\,V_0$, while the stabilizing coupling lifts $V(\phi_0, \chi_0)/V(\phi_0, 0) = 1.0065, 1.1637, 1.6708, 3.3269$ at $\chi_0 = 0.05, 0.25, 0.50, 0.90$. All rows below are at $N=256$ on the unique York branch ($\psi \in [0.972, 1.061]$, `id_ham_res <= 6.7e-13`, `turnaround = 0`); source: [followup_part2.json](file://data/followup_part2.json) and [hybrid_revision.json](file://data/hybrid_revision.json).

| Model | Conv (a) $\Omega_{kt}^{\rm tgt}$ ($N_{\rm val}\ge 60$) | $\Omega_{kt}^0+\Omega_\sigma^0$ (a) | Conv (b) $r_{k\phi}^{\rm crit}$ [$V(\phi_0,0)$, $N_{\rm val}\ge 60$] | Conv (b) $E_{k\phi,\rm nom}^{\rm crit}/V_0$ | $\Omega_{kt}^0$ (b) | $\Omega_{kt}^0+\Omega_\sigma^0$ (b) | $\Omega_V^0$ (b) | `psi` (b) | `max_H` (b) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `hybM1_ctrl` | `[0.6641, 0.6650]` | `0.6667` (`0.4710+0.1957`) | `[2.7148, 2.7178]` | `[8.023, 8.032]` | `0.4545` | **`0.6889`** | `0.2519` | `[1.02,1.05]` | `3.2e-7` |
| `hybM1_c0.05` | `[0.7521, 0.7529]` | `0.6956` (`0.6607+0.0348`) | `[2.5889, 2.5918]` | `[7.651, 7.660]` | `0.6577` | **`0.7089`** | `0.2243` | `[1.00,1.02]` | `1.1e-7` |
| `hybM1_c0.25` | `[0.7521, 0.7529]` | `0.6940` (`0.6592+0.0348`) | `[2.7939, 2.7969]` | `[8.257, 8.266]` | `0.6574` | **`0.7048`** | `0.2329` | `[0.99,1.03]` | `1.1e-7` |
| `hybM1_c0.50` | `[0.7210, 0.7219]` | `0.6633` (`0.6300+0.0332`) | `[3.0398, 3.0438]` | `[8.984, 8.996]` | `0.6340` | **`0.6743`** | `0.2694` | `[0.98,1.04]` | `8.8e-8` |
| `hybM1_c0.90` | `[0.6438, 0.6446]` | `0.5899` (`0.5604+0.0295`) | `[3.3633, 3.3672]` | `[9.940, 9.951]` | `0.5572` | **`0.5850`** | `0.3669` | `[0.97,1.06]` | `4.4e-8` |

- **Shear-cancellation independence (`s_kin_chi = -1`, same-sign constructive shear, $N=256$; [hybrid_revision.json](file://data/hybrid_revision.json)):** `hybM1` Conv (b) pre-waterfall valley thresholds preserve the exact same crossover and monotonic rise: `chi0=0.05 → [2.6738, 2.6836]` (`7.902–7.931 V0`, `kt+sig=0.7167`), `0.25 → [2.8691, 2.8789]` (`8.479–8.508 V0`, `0.7108`), `0.50 → [3.1328, 3.1426]` (`9.259–9.288 V0`, `0.6812`), `0.90 → [3.5137, 3.5234]` (`10.384–10.413 V0`, `0.5964`; all `max_H <= 8.2e-7`).
- **Homogeneous `hybM1` ODE pre-waterfall baseline ($r_{g\phi}=0$, $N_{\rm val}\ge 60$, common unit $V(\phi_0,0)$):** `ctrl: 0.3726` (`1.101 V0`), `chi0=0.05: 0.3750` (`1.108 V0`), `0.25: 0.3596` (`1.063 V0`), `0.50: 0.3278` (`0.969 V0`), `0.90: 0.2634` (`0.778 V0`). Unlike the kinetic-dominated inhomogeneous GR regime ($r_{k\phi}\sim 3$), at low homogeneous $r_{k\phi}\sim 0.37$ the downward coupling force $\partial_\phi V \supset 2\phi\chi^2/\nu^4$ outweighs Hubble damping of the small $\dot\phi_0$.
- **Secondary steep model ($M_{\rm hyb}=0.5, \phi_c=2.0, \phi_0=5.5$, pre-waterfall valley $N_{\rm val}\ge 60$):** At smaller total gradient $\Omega_{gt}^{\rm tgt} = 0.008$ with same-sign velocity (`s_kin_chi = -1`), Conv (a) converges smoothly (`max_H <= 1.2e-7`, `max_M <= 1.8e-5`): `ctrl` `0.5250` (`kt+sig=0.5247`), `chi0=0.05` `0.6912` (`0.6096`), `chi0=0.25` `0.6228` (`0.5595`). In Conv (b) under the common $V(\phi_0,0)$ unit (`thresholds_regimeA.csv`, starting above the low-$r_{k\phi}$ Lichnerowicz fold, $\psi \in [0.964, 1.132]$, `max_H <= 2.2e-6`), pre-waterfall $r_{k\phi}^{\rm crit}$ rises monotonically above control (`ctrl 2.934` $= 8.67\,V_0$, `chi0=0.05: 3.971` $= 11.74\,V_0$, `chi0=0.25: 4.891` $= 14.45\,V_0$, `chi0=0.45: 5.652` $= 16.70\,V_0$, $+93\%$) while $\Omega_{kt}^0+\Omega_\sigma^0$ drops below control (`0.704 → 0.624 → 0.629 → 0.565`), confirming the exact same stabilizing-wall mechanism (with elevated `max_M = 0.78–7.7` from the steeper $\phi_0^2/\nu^4 = 60.5$ wall vs. `9.68` for `hybM1`).

### 4.3 Gradient Rescue ($r_{k\phi} = 5.0$, minimum $r_{g\phi}^{\min}$) & Upper-Limit Check

At $r_{k\phi}=5.0$ in common $V(\phi_0,0)$ units (fast-roll failure at $r_{g\phi}=0$), bisecting $r_{g\phi}^{\min}$ strictly below the Lichnerowicz fold (`psi in [0.97, 1.08], max_H <= 8.8e-5`; [followup_part2.json](file://data/followup_part2.json) and [hybrid_revision.json](file://data/hybrid_revision.json)):
- **Starobinsky ($\phi_0 = 6.0$, total accelerated e-folds $N_{\rm acc}\ge 60$):**
  - `ctrl_1f`: **`[0.576, 0.596]`** (`Om_gt=0.0785`, `Om_V=0.1513`)
  - `(i) light_m0.1`: **`[0.830, 0.849]`** (`Om_gt=0.1260`, `Om_V=0.0786`) — harder to rescue than control
  - `(ii) coupled`: **`lg=0.05: [0.766, 0.774]`** → **`0.20: [0.545, 0.553]`** → **`0.50: [0.416, 0.423]`** → **`1.00: [0.332, 0.339]`** (exact match at $N=512$!) → **`2.00: [0.247, 0.249]`** → **`5.00: [0.142, 0.154]`** (`Om_gt: 0.1138 → 0.0166`, `Om_V: 0.1040 → 0.4511`) — strictly monotonic reduction in required gradient rescue!
- **(iii) Smooth hybrid `hybM1` ($\phi_0 = 5.5$, $M=1.0, \phi_c=2.5$, pre-waterfall valley $N_{\rm val}\ge 60$ before $\phi$ reaches $\phi_c$, `max_H <= 5.2e-6`):**
  - `hybM1_ctrl`: **`[0.805, 0.814]`** (`Om_gt=0.1006`, `Om_V=0.1463`)
  - `chi0=0.05`: **`[0.969, 0.979]`** (`0.1290`, `0.1645`) → `0.25`: **`[0.834, 0.843]`** (`0.1128`, `0.1770`) → `0.50`: **`[0.698, 0.708]`** (`0.0936`, `0.2107`) → `0.90`: **`[0.553, 0.563]`** (`0.0682`, `0.2994`) — matching crossover from slightly harder at $\chi_0=0.05$ to $31\%$ easier at $\chi_0=0.90$.

**Upper-limit check (`A_grad_upper_check`, $r_{k\phi}=0.25, r_{g\phi}=500$):** All tested models (control, (i), (ii), steep $M=0.5$ hybrid, and all 5 `hybM1` cases with `Om_gt0 = 0.833–0.897`, `max_H <= 5.4e-4`, `turnaround=0`) pass 60 e-folds up to York saturation (in the hybrid models, already completing $N_{\rm val} \ge 60$ before $\phi$ reaches $\phi_c$, which implies $N_{\rm acc} \ge 60$ as well).

### 4.4 Class (iii) Waterfall-Stage Audit: Pre-Waterfall $\chi$-Damping, Post-$\phi_c$ Evolution, and $\mathbb{Z}_2$ Domain-Wall Non-Convergence

To test explicitly what happens at and after $\phi = \phi_c$ (and why Table 4.2 is restricted to pre-waterfall valley thresholds $N_{\rm val}\ge 60$), we ran a dedicated audit in [run_waterfall_audit.py](file://run_waterfall_audit.py) (results in [waterfall_audit.json](file://data/waterfall_audit.json)):

1. **The waterfall is not yet active when the last point crosses $\phi_c$ (`[W1]`, $N=256$):** Auditing the spatial profile at the first trace step where $\phi_{\max} \le \phi_c$ across every `hybM1` fail bracket (just above the Table 4.2 pre-waterfall threshold) shows that massive pre-waterfall damping has driven $|\chi|$ down to $\sim 7\times 10^{-38}$ at the inflation-determining peak-$\phi$ grid point $x_{\rm peak}$, and below $10^{-4}$ globally in all Conv (b) cases (with only the earliest-crossing low-$\phi$ patch beginning tachyonic growth):

   | Fail-bracket run (`N=256`) | $t_{\rm cross}$ | $\phi_{\max}(t_{\rm cross})$ | Global $\max_x |\chi|$ | Peak-patch $|\chi(x_{\rm peak})|$ | $N_{\rm val}^{\max}$ | $N_{\rm acc}^{\max}(t_{\rm cross})$ |
   | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
   | `hybM1_c0.05` Conv (b) (`r_kp=2.5918`) | `564.1` | `2.490` | `3.41e-7` | `8.07e-38` | `60.00` | `60.66` |
   | `hybM1_c0.25` Conv (b) (`r_kp=2.7969`) | `563.5` | `2.469` | `3.09e-6` | `7.47e-38` | `59.97` | `60.88` |
   | `hybM1_c0.50` Conv (b) (`r_kp=3.0438`) | `561.1` | `2.465` | `3.34e-5` | `7.33e-38` | `59.97` | `60.96` |
   | `hybM1_c0.90` Conv (b) (`r_kp=3.3672`) | `558.3` | `2.485` | `8.05e-5` | `7.34e-38` | `59.98` | `60.96` |
   | `hybM1_c0.05..0.90` Conv (a) fail | `570.4–558.6` | `2.498–2.461` | `2.3e-10–1.4e-4` | `(6.4–8.5)e-38` | `59.89–59.97` | `60.52–61.12` |
   | `hybM0.5_c0.05..0.45` Conv (b) fail | `564.0–568.8` | `1.989–1.946` | `0.259–0.636`\* | `(0.86–1.42)e-39` | `59.63–59.85` | `60.19–60.44` |

   *\*In the steeper secondary model $M_{\rm hyb}=0.5$ ($\lambda_+ = 5.59$ vs. $2.275$ for `hybM1`), the earliest-crossing low-$\phi$ patch has already fallen toward $\pm M$ when the peak-$\phi$ patch crosses $\phi_c=2.0$, whereas $|\chi(x_{\rm peak})| \sim 10^{-39}$ at the peak-$\phi$ patch itself. Note also that $N_{\rm acc}^{\max}(t_{\rm cross})$ already exceeds $N_{\rm val}^{\max}$ by $0.5\text{--}1.1$ e-folds from the early initial transient where $|\chi| > 0.5 M$ before $\chi$ damps into the valley.*

2. **Post-$\phi_c$ accelerated e-folds above the pre-waterfall threshold & eternal control inflation (`[W2]`, $N=256$):**
   - At `hybM1_c0.90`, $r_{k\phi} = 3.5$ (above the `3.365` pre-waterfall threshold, $N=256$): when $\phi_{\max}$ crosses $\phi_c=2.5$ ($t = 548.8$, $\phi_{\max}=2.472$), $\max_x|\chi| = 3.68\times 10^{-5}$, $|\chi(x_{\rm peak})| = 3.41\times 10^{-37}$, $N_{\rm val}^{\max} = 58.61$, and `0/256` points have $N_{\rm acc} \ge 60$. By the time the waterfall is under way ($t = 629.0$, $\max_x|\chi| = 0.634$), **`97/256` (`37.9%`)** of grid points already have $N_{\rm acc} \ge 60$ with $N_{\rm acc}^{\max} = 68.21$. Continuing through waterfall completion ($t = 1500$, $H_f = 7.5\times 10^{-4}$, $|\chi| \approx 1.007$), **`169/256` (`66.0%`)** of grid points reach $N_{\rm acc} \ge 60$ with $N_{\rm acc}^{\max} = 103.13$ (and `60` $\chi$ sign changes / $\mathbb{Z}_2$ domain walls). The same post-$\phi_c$ excess occurs just above every `hybM1` pre-waterfall threshold (`c0.05` at $r_{k\phi}=2.75$: $N_{\rm val}=57.96$ vs. $N_{\rm acc}^{\max}=101.45$, `71.1%` $\ge 60$; `c0.25` at `2.95`: `58.05` vs. `102.02`, `69.5%`; `c0.50` at `3.20`: `58.14` vs. `101.24`, `67.2%`).
   - Meanwhile, `hybM1_ctrl` at $r_{k\phi} = 5.0$ ($N=256$) with `--require_valley_for_hyb 0` reaches $N_{\rm acc}^{\max} = 60.12$ at $t = 695.5$ (`any_inf_60 = 1`) and by $t = 1500$ reaches $N_{\rm acc} \in [94.11, 106.57]$ at constant $H = 0.057735 = \sqrt{V_0/3}$ (`frac_acc = 1.00`), because $V_{\rm ctrl}(\phi) = V_0[1 + c_\phi(1 - e^{-\gamma\phi})^2] \ge V_0 > 0$ never terminates inflation dynamically.

3. **Why purely classical full-waterfall `N_acc` thresholds on `hybM1` are ill-posed without stochastic quantum waterfall seeding (`[W3]`–`[W4]`):**
   - **Unphysical classical damping delay (`[W4]`):** In exact homogeneous ODEs, massive damping during $N_{\rm pre}$ pre-waterfall e-folds shrinks $|\chi(\phi_c)|$ to $10^{-38}\text{--}10^{-63}$, adding $\Delta N_{\rm wf}^{\rm cl} \approx \frac{1.5}{\lambda_+} N_{\rm pre} \approx 42.6\text{--}65.1$ e-folds in `hybM1` ($\lambda_+ = \frac{-3+\sqrt{57}}{2} = 2.275$) and $25.3\text{--}28.2$ e-folds in `hybM0.5` ($\lambda_+ = 5.589$). By contrast, a quantum fluctuation floor $\delta\chi_q \sim H_{\rm wf}/(2\pi)$ at $\phi_c$ yields only $\Delta N_{\rm wf}^q \approx \lambda_+^{-1}\ln(0.5 M/\delta\chi_q) \approx 5.81$ e-folds for `hybM1` ($2.24$ for `hybM0.5`) at CMB scale $V_0 = 10^{-10}\,M_{\rm Pl}^4$ (and $1.76$ / $0.59$ e-folds at $V_0 = 10^{-2}$). Thus the classical post-$\phi_c$ e-fold excess is overwhelmingly a classical-damping artifact that breaks classical scale invariance once quantum seeding is included.
   - **Mesh non-convergence at unresolved sub-grid $\mathbb{Z}_2$ domain walls (`[W3]`):** Because the oscillating massive field $\chi(t,x)$ develops spatial zero-crossings before $\phi_c$, regions with $\chi > 0$ and $\chi < 0$ fall into opposite vacua $\pm M$, forming sharp $\mathbb{Z}_2$ domain walls whose comoving width shrinks by $e^{-40\text{--}60} \ll dx$. Near any zero-crossing $\chi(x_*)=0$, the classical waterfall delay $\Delta N_{\rm wf}(x) \sim \lambda_+^{-1}\ln(M/|\chi(t_c,x)|)$ diverges logarithmically as grid refinement samples closer to $\chi = 0$, while finite differences across the unresolved step discontinuity drive `max_M` upward linearly with $N$:

   | Run (`t_max=1500, stop_on_60=0`) | $N$ | $\sigma_{\rm KO}$ | $N_{\rm val}^{\max}$ | $N_{\rm acc}^{\max}$ | `N_acc >= 60`? | Walls | Cells to wall | `max_H` | `max_M` |
   | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
   | `hybM1_c0.90`, $r_{k\phi}=10.0$ | `128` | `0.00` | `32.96` | `59.861` | **FAIL** | `16` | `1` | `2.9e-5` | `9.88` |
   | `hybM1_c0.90`, $r_{k\phi}=10.0$ | `128` | `0.05` | `32.96` | `59.861` | **FAIL** | `16` | `1` | `2.9e-5` | `9.88` |
   | `hybM1_c0.90`, $r_{k\phi}=10.0$ | `256` | `0.05` | `32.97` | `60.516` | **PASS** | `16` | `0` | `3.2e-5` | `21.47` |
   | `hybM1_c0.90`, $r_{k\phi}=10.0$ | `512` | `0.05` | `32.96` | `60.520` | **PASS** | `16` | `0` | `3.0e-5` | `38.92` |
   | `hybM1_c0.50`, $r_{k\phi}=9.0$ | `128` | `0.05` | `32.29` | `58.399` | FAIL | `14` | `11` | `2.8e-5` | `9.78` |
   | `hybM1_c0.50`, $r_{k\phi}=9.0$ | `256` | `0.05` | `32.29` | `58.412` | FAIL | `14` | `22` | `2.8e-5` | `20.03` |
   | `hybM1_c0.50`, $r_{k\phi}=9.0$ | `512` | `0.05` | `32.29` | `58.407` | FAIL | `14` | `1` | `3.1e-5` | `38.39` |

   While pre-waterfall $N_{\rm val}^{\max}$ is fully converged across $N=128,256,512$ (`32.96–32.97` and `32.29`), full-waterfall $N_{\rm acc}^{\max}$ jumps across $60$ (`59.861 → 60.516`) directly adjacent to a domain wall (`0–1` grid cells) and `max_M` doubles with every doubling of $N$ (`9.88 → 21.47 → 38.92`; `9.78 → 20.03 → 38.39`). Accordingly, in purely classical GR we strictly scope class (iii) to the well-posed, 4th-order-convergent **pre-waterfall valley thresholds ($N_{\rm val}\ge 60$)** and leave the full dynamical waterfall stage (with quantum-seeded onset and matched end-of-inflation dynamics) explicitly open (Section 9).

4. **Early-transient $|\chi| < 0.5 M$ gate sensitivity (`[W5]`, $N=256$):** Because Table 4.2 uses $N_{\rm val}$ (`--hyb_chi_gate 1`), it excludes the initial $\sim 0.5\text{--}1.1$ accelerated e-folds at $t \lesssim 15$ while $\chi$ damps from $\chi_0 \pm A_\chi$ down below $0.5 M$. Rerunning all `hybM1` brackets with `--hyb_chi_gate 0` (counting **all** accelerated e-folds while $|\phi| > \phi_c$, with `max_H <= 1.1e-7`) shifts every threshold upward by only `1.8–2.5%` in Conv (b) and `0.5–1.2%` in Conv (a), preserving the exact crossover, dip at $\chi_0=0.05$, monotonic rise for $\chi_0 \ge 0.25$, and downward $\Omega_{kt}^0+\Omega_\sigma^0$ crossover:

   | `hybM1` case ($N=256$) | Conv (b) $r_{k\phi}^{\rm crit}$ (`gate=1` / Table 4.2) | Conv (b) $r_{k\phi}^{\rm crit}$ (`gate=0`, pure $|\phi|>\phi_c$) | Conv (b) $\Omega_{kt}^0+\Omega_\sigma^0$ (`gate=0`) | Conv (a) $\Omega_{kt}^{\rm tgt}$ (`gate=0`) | Conv (a) $\Omega_{kt}^0+\Omega_\sigma^0$ (`gate=0`) |
   | :--- | :---: | :---: | :---: | :---: | :---: |
   | `hybM1_ctrl` | `2.716` (`8.03 V0`) | `2.716` (`8.03 V0`, unchanged) | `0.6889` | `0.6646` | `0.6667` |
   | `hybM1_c0.05` | `2.590` (`7.66 V0`) | `[2.6348, 2.6375]` (`2.636` = `7.79 V0`, $-3.0\%$) | `0.7134` | `[0.7558, 0.7564]` | `0.7000` |
   | `hybM1_c0.25` | `2.795` (`8.26 V0`) | `[2.8457, 2.8484]` (`2.847` = `8.41 V0`, $+4.8\%$) | `0.7095` | `[0.7564, 0.7571]` | `0.6993` |
   | `hybM1_c0.50` | `3.042` (`8.99 V0`) | `[3.1000, 3.1031]` (`3.102` = `9.17 V0`, $+14.2\%$) | `0.6795` | `[0.7264, 0.7271]` | `0.6696` |
   | `hybM1_c0.90` | `3.365` (`9.95 V0`) | `[3.4484, 3.4523]` (`3.450` = `10.20 V0`, $+27.0\%$) | `0.5921` | `[0.6518, 0.6524]` | `0.5989` |

5. **Sensitivity to a CMB-scale quantum-seeded waterfall proxy (`[W8]`, `target_Ne=54`, `--hyb_chi_gate 0`, $N=256$):** If a CMB-scale quantum fluctuation floor ($\delta\chi_q = H_{\rm wf}/(2\pi)$ at $V_0=10^{-10}$, giving $\Delta N_{\rm wf}^q \approx 5.81$ e-folds in `[W4]`) supplies $\sim 6$ post-$\phi_c$ accelerated e-folds so that completing 60 total accelerated e-folds requires `54` pre-$\phi_c$ e-folds, `hybM1` Conv (b) thresholds rise cleanly to `c0.05: [3.164, 3.168]` (`9.36 V0`, `kt+sig=0.7571`), `c0.25: [3.402, 3.406]` (`10.06 V0`, `0.7525`), `c0.50: [3.693, 3.698]` (`10.92 V0`, `0.7235`), and `c0.90: [4.138, 4.144]` (`12.24 V0`, `0.6418`; all `max_H <= 1.1e-7`), compared against a matched $N_e=54$ control (`[3.168, 3.172]`, `9.37 V0`, `kt+sig=0.7202`) or an instantaneous-waterfall $N_e=60$ control (`2.716`). This preserves the monotonic upward trend with $\chi_0$ while illustrating the $\sim 20\%$ sensitivity to the post-$\phi_c$ waterfall duration.

---

## 5. Momentum-Constraint Shear Decomposition & Strong TT Shear

Because $\partial_x A_{11}^L = -(Q_\phi\partial_x\phi + Q_\chi\partial_x\chi)$, varying $(s_{k\chi}, \Delta\chi)$ switches between constructive shear, exact cancellation ($\Omega_\sigma^0 = 0$), and oscillatory zero-mean velocity ($f_{\rm osc}=1$). Results at $\Omega_{gt}^{\rm tgt}=0.05, N=256$ (`[F2]` and `[F9]`):

| Run | Nominal $\Omega_{kt}^{\rm tgt}$ | $\Omega_{kt}^0$ | $\Omega_\sigma^0$ | $\Omega_{kt}^0+\Omega_\sigma^0$ | `psi` | `max_H` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `ctrl_1f_fosc0` | `[0.7165, 0.7175]` | `0.5084` | `0.2104` | `0.7188` | `[1.02,1.04]` | `8.0e-5` |
| `i_light_samesign_d0` (`s=-1, Δ=0`) | `[0.7948, 0.7959]` | `0.5644` | `0.2322` | `0.7966` | `[1.01,1.04]` | `3.3e-5` |
| `i_light_oppsign_d0` (`s=+1, Δ=0`) | `[0.7854, 0.7865]` | `0.7857` | **`0.0000`** | `0.7857` | `[1.00,1.00]` | `7.6e-5` |
| `i_light_samesign_d0.7` | `[0.8157, 0.8168]` | `0.5991` | `0.2185` | `0.8176` | `[1.01,1.04]` | `6.8e-5` |
| `i_light_oppsign_d1.57` | `[0.8126, 0.8136]` | `0.6723` | `0.1421` | `0.8145` | `[1.01,1.03]` | `8.1e-5` |
| `ii_lg0.5_samesign_d0` | `[0.8234, 0.8246]` | `0.5050` | `0.1916` | **`0.6966`** | `[1.00,1.06]` | `7.0e-5` |
| `ii_lg0.5_oppsign_d1.57` | `[0.8324, 0.8335]` | `0.5921` | `0.1251` | **`0.7172`** | `[1.00,1.03]` | `7.4e-5` |
| `ctrl_1f_fosc1` (oscillating) | `[0.9495, 0.9505]` | `0.8128` | `0.0756` | `0.8883` | `[0.93,1.04]` | `1.9e-3` |
| `i_light_fosc1` (oscillating) | `[0.9495, 0.9505]` | `0.8173` | `0.0670` | `0.8843` | `[0.92,1.03]` | `1.8e-3` |
| `ctrl_1f_TTstrong` (`a1=0.6, a2=0.4`) | `[0.7203, 0.7231]` | `0.4872` | `0.2590` | `0.7462` | `[1.01,1.05]` | `5.8e-5` |
| `i_light_m0.1_TTstrong` | `[0.8216, 0.8244]` | `0.5690` | `0.2691` | **`0.8382`** | `[1.01,1.04]` | `6.7e-5` |
| `ii_coup_lg0.5_TTstrong` | `[0.8328, 0.8356]` | `0.5075` | `0.2291` | **`0.7365`** | `[1.00,1.06]` | `6.7e-5` |

**Conclusion:** The sign of Case (i) (**raises** total threshold) and the sign of Case (ii) at $\lambda_g = 0.5$ (**raises** nominal target while **lowering** $\Omega_{kt}^0 + \Omega_\sigma^0$ below control!) are **strictly independent** of momentum-constraint cancellation and hold under strong anisotropic TT shear ($\Omega_\sigma^0 \approx 0.23\text{--}0.27$).

---

## 6. Low-$V_0$ Regime B, Quantum Runaway ($B_{\rm multi}$), and Sensitivity

- **Low-$V_0$ Regime B (`[F5]`, $\phi_0 = 11.0, r_{g\phi}=500, \Omega_V^0 \approx 5\times 10^{-6}\text{--}1.4\times 10^{-5}$):** All 7 models hit `even_hi_passes` at $r_{k\phi} = 10^5$ because the Hubble-scale gradient restoring force locks $\phi$ high on the plateau (`i_light_m0.1_op`, `ii_coup_lg0.5`, `ii_coup_lg2.0` have clean `max_H = 6.4e-5–1.7e-3`, `turnaround = 0`; the remaining same-sign runs develop `max_H = 0.05–2.0` and turnaround patches, so only qualitative pass status is noted). *Note: legacy `thresholds_regimeB.csv` from `run_all.py` used `m_phi=8, mz=14` in `raw` mode causing `max_H=0.5–5.6` and `even_lo_fails`, and is **superseded** and excluded from all claims.*
- **Quantum-runaway audit (`[F7]`, [2608.24997] Eq. (10)):** Using slow-roll $B_{\rm multi}(\phi) = \frac{3 V_0}{16\pi^2} e^{2\gamma\phi}$:
  - Runaway threshold $B_{\rm multi}=1$: $\phi_{\rm sr}(V_0=10^{-4}) = 8.07\,M_{\rm Pl}$, $\phi_{\rm sr}(V_0=10^{-10}) = 16.53\,M_{\rm Pl}$.
  - At $\phi_0 = 6.0$ (Regime A): $B_{\rm multi} = 0.034$ ($V_0=10^{-4}$) and $3.4\times 10^{-8}$ ($V_0=10^{-10}$) — firmly classical (except at $k/H_0=0.5, r_{g\phi}=500$ where $\phi_{\max}$ can exceed $8.1\,M_{\rm Pl}$ for $V_0=10^{-4}$).
  - At $\phi_0 = 11.0$ (Regime B): $B_{\rm multi} = 120.2$ ($V_0=10^{-4}$, quantum runaway!) vs. $1.2\times 10^{-4}$ ($V_0=10^{-10}$, still classical).
- **Wavenumber, phase, and energy-partition sensitivity ([sensitivity.csv](file://data/sensitivity.csv), $N=256$):**
  - **Wavenumber $k/H_0$** (`i_light_m0.1`): `0.5 → [0.9237, 0.9258]`, `1.0 → [0.7938, 0.7960]`, `2.0 → [0.5937, 0.5959]`. Longer wavelengths boost $A_\phi \propto k^{-1}$ onto the flatter tail of the plateau and raise the threshold; sub-Hubble modes lower it. (`ii_coup_lg0.5`: `1.0 → 0.8396`, `2.0 → 0.6161`; `k/H_0=0.5` hit `id_failed` at `0.40`.)
  - **Energy share $f_\chi = \Omega_\chi / \Omega_{\rm tot}$** (`i_light_m0.1`): `0.2 → 0.7247`, `0.5 → 0.7949`, `0.8 → 0.9141`; (`ii_coup_lg0.5`): `0.2 → 0.7609`, `0.5 → 0.8396`, `0.8 → 0.9141`. Parking more initial energy in $\chi$ monotonically raises the total kinetic threshold.
  - **Phase $\Delta\chi$** (`i_light_m0.1`): `0.0 → 0.7864`, `0.7 → 0.7949`, `1.57 → 0.8141`, `3.14 → 0.7949` ($\pm 2\%$ shift — mild!).
  - **`hybM1` wavenumber & phase sensitivity (`[W12]` in [waterfall_audit.json](file://data/waterfall_audit.json), Conv (b), $N=256$, `max_H <= 1.9e-6`):** At $\Delta\chi=0.7$, the upward shift of `hybM1_c0.90` over `hybM1_ctrl` in $r_{k\phi}^{\rm crit}$ (and downward shift in $\Omega_{kt}^0+\Omega_\sigma^0$) persists across super-Hubble, Hubble, and sub-Hubble wavelengths: $k/H_0 = 0.5$ (`9.947` / `29.40 V0` vs. `8.602` / `25.42 V0`, `+15.6%`; `kt+sig`: `0.7875 < 0.8725`), $k/H_0 = 1.0$ (`3.365` vs. `2.716`, `+23.9%`; `0.5850 < 0.6889`), and $k/H_0 = 2.0$ (`0.806` / `2.38 V0` vs. `0.764` / `2.26 V0`, `+5.5%`; `0.2439 < 0.3885`). By contrast, unlike $\chi_0=0$ class (i), nonzero background $\chi_0=0.90$ induces strong relative-phase dependence via local alignment of the stabilizing wall $\phi^2\chi^2/\nu^4$ with the peak-$\phi$ patch: $r_{k\phi}^{\rm crit}$ decreases monotonically with $\Delta\chi$ from `3.505` (`10.36 V0`, $\Delta\chi=0$) → `3.365` (`9.95 V0`, `0.7`) → `2.822` (`8.34 V0`, $\pi/2$) and flips **below** control at anti-phase $\Delta\chi=\pi$ (`1.570` / `4.64 V0`, `-42.2%`, where the peak-$\phi$ patch sits at the $\chi_0 - A_\chi$ trough with $\sim 15\times$ weaker local wall lift while $\chi$ still doubles kination), whereas $\Omega_{kt}^0+\Omega_\sigma^0$ remains below control at every phase (`0.592, 0.585, 0.552, 0.409` vs. `0.689`).
  - **Weak TT shear** (`a1=0.15, a2=0.08`): unchanged to 4 digits (`0.7949` / `0.8396`).

---

## 7. Four-Resolution Convergence, CFL Halving, and Scale Invariance

### 7.1 PDE Constraint Convergence (`bssn1d_2field`, coupled 2f + TT shear, $\sigma_{\rm KO}=0$, no projection, $t=10$; [convergence_pde.csv](file://data/convergence_pde.csv))

| $N$ | `l2_H` | $p_H$ | `l2_M` | $p_M$ | `max_G` | $p_G$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `64` | `3.048e-5` | — | `9.611e-6` | — | `2.752e-5` | — |
| `128` | `1.971e-6` | `3.95` | `6.281e-7` | `3.94` | `1.803e-6` | `3.93` |
| `256` | `1.242e-7` | `3.99` | `3.968e-8` | `3.98` | `1.145e-7` | `3.98` |
| `512` | `7.779e-9` | `4.00` | `2.486e-9` | `4.00` | `7.187e-9` | `3.99` |
| `1024` | `4.866e-10` | `4.00` | `1.588e-10` | `3.97` | `4.497e-10` | `4.00` |

*Direct hybrid-potential PDE convergence (`hybM1_c0.90`, `r_kp=3.36`, $\sigma_{\rm KO}=0$, no projection, $t=10$; `[W9]` in [waterfall_audit.json](file://data/waterfall_audit.json)):* Across $N = 64, 128, 256, 512$, `l2_H` decays `3.894e-6 → 2.469e-7 (p=3.98) → 1.550e-8 (p=3.99) → 9.694e-10 (p=4.00)`, `l2_M` decays `1.128e-6 → 7.116e-8 (p=3.99) → 4.496e-9 (p=3.98) → 2.812e-10 (p=4.00)`, and `max_G` decays `1.045e-5 → 6.585e-7 (p=3.99) → 4.122e-8 (p=4.00) → 2.577e-9 (p=4.00)`.

### 7.2 Four-Resolution Critical Threshold Shift ($N = 128, 256, 512, 1024$; [convergence_thresholds.csv](file://data/convergence_thresholds.csv) & `followup_part2.json`)

| Model | $N=128$ | $N=256$ | $N=512$ | $N=1024$ | `max_M` ($128 \to 1024$) | `max_H` ($1024$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `ctrl_1f` | `[0.71682, 0.71758]` | `[0.71682, 0.71758]` | `[0.71682, 0.71758]` | `[0.71682, 0.71758]` | `6.75e-2 → 3.36e-5` | `8.1e-5` |
| `i_light_m0.1` | `[0.79451, 0.79527]` | `[0.79451, 0.79527]` | `[0.79451, 0.79527]` | `[0.79451, 0.79527]` | `4.37e-2 → 2.69e-5` | `8.6e-5` |
| `ii_coup_lg0.5` | `[0.83945, 0.84021]` | `[0.83869, 0.83945]` | `[0.83869, 0.83945]` | `[0.83869, 0.83945]` | `7.38e-2 → 5.53e-5` | `7.9e-5` |
| `hybM1_c0.25` | `[0.75184, 0.75266]` | `[0.75184, 0.75266]` | `[0.75184, 0.75266]` | `[0.75184, 0.75266]`\* | `2.3e-3 → 8.16e-7` | `2.0e-10` |

*\*At $N=1024$ for `hybM1_c0.25` (pre-waterfall valley threshold $N_{\rm val}\ge 60$), verified directly via 2-point bracket confirmation: `0.75184 → pass (N_val >= 60, max_H=1.99e-10, max_M=8.16e-7)`, `0.75266 → fail (N_val=59.92)`. Zero shift across two resolutions beyond the relied-upon $N=256$ production grid.*

**Multi-resolution confirmation of all `hybM1` pre-waterfall valley thresholds ($N_{\rm val}\ge 60$, $N = 128, 256, 512, 1024$; [hybrid_revision.json](file://data/hybrid_revision.json) & `[W7]`/`[W7b]`/`[W11]` in [waterfall_audit.json](file://data/waterfall_audit.json)):**
- **Conv (b) across four resolutions ($N = 128, 256, 512, 1024$):** Across all five cases (`ctrl, c0.05, c0.25, c0.50, c0.90`), $N=128$ and $N=256$ produce **identical brackets** to 4 decimal places (`[2.7148, 2.7178]`, `[2.5889, 2.5918]`, `[2.7939, 2.7969]`, `[3.0398, 3.0438]`, `[3.3633, 3.3672]`). At $N=512$ and **$N=1024$**, all four brackets `ctrl`, `c0.05`, `c0.50`, and `c0.90` confirm with **zero shift** and $256\times$ fourth-order `max_H` decay from $N=256$ to $N=1024$ (`ctrl`: `1.31e-9`, `c0.05`: `4.58e-10`, `c0.50`: `3.67e-10`, `c0.90`: `1.87e-10`, `max_M = 1.4e-6–1.1e-5`); `c0.25` sits right on its boundary (`2.7939` gives `N_val=59.9998` at $N=512$ and `60.00+` at $N=1024$, `max_H=4.47e-10`, shift `<0.1%`).
- **Conv (a):** All five `hybM1` brackets are confirmed at $N=512$ with exact $16\times$ fourth-order `max_H` decay (`ctrl`: `1.1e-8`, `c0.05`: `2.3e-9`, `c0.25`: `2.9e-9` and `2.0e-10` at $N=1024$, `c0.50`: `3.3e-9`, `c0.90`: `3.2e-9`). (By contrast, classical full-waterfall `N_acc` fails mesh convergence at unresolved $\mathbb{Z}_2$ domain walls; Section 4.4.)

### 7.3 CFL Halving, Dissipation/Gauge Invariance, and Exact Classical Scale Invariance

- **CFL / `dt_frac_H` halving** (`ii_coup_lg0.5`, $\Omega_{kt}=0.80, N=256$; [convergence.json](file://data/convergence.json)):
  - `(0.40, 0.0300)`: `N_acc = [37.5535, 60.0970]`, `phi_max = 2.8156`, `max_H = 8.43e-8`
  - `(0.20, 0.0150)`: `N_acc = [37.5560, 60.5083]`, `phi_max = 2.7416`, `max_H = 6.35e-8`
  - `(0.10, 0.0075)`: `N_acc = [37.5529, 60.4754]`, `phi_max = 2.7479`, `max_H = 6.46e-8`
  (`N_acc_min` agrees to `0.003` e-folds out of `37.55`, `<0.01%`; `N_acc_max` reflects discrete `trace_every=20` stop after crossing 60.)
- **Direct `hybM1_c0.90` robustness (`[W10]` in [waterfall_audit.json](file://data/waterfall_audit.json), `[3.3633, 3.3672]`, $N=256$):**
  - *Time-step halving (`cfl, dt_frac_H, dt_pot_fac`):* `1×` (`0.30, 0.015, 0.10`) → `0.5×` → `0.25×` all confirm `pass_ok=1, fail_ok=1` (`N_val_fail = 59.9838 → 59.9787 → 59.9782`, `<0.001` e-fold change at `0.25×`).
  - *KO dissipation:* $\sigma_{\rm KO} = 0.00, 0.05, 0.10$ give identical `N_val_pass = 60.0168` and `N_val_fail = 59.9838` to 6 digits.
  - *Slicing/gauge invariance:* `gauge_c1 = 0.5, 1.0, 2.0` and pure synchronous geodesic gauge ($\alpha \equiv 1$) all confirm `hybM1_c0.90` `[3.3633, 3.3672]` (`N_val_pass = 60.017–60.031`, `N_val_fail = 59.972–59.998`), and pure geodesic gauge on `hybM1_ctrl` gives `N_val = 59.9991` at `2.7148` (`<0.003%` shift).
  - *Exact classical scale invariance on `hybM1_c0.90` (`ic_mode="ratio"`):* Across $V_0 \in \{10^{-2}, 10^{-4}, 10^{-6}\}$, `steps = 3540`, `t_final * sqrt(V0) = 55.8246770`, `N_val_max = 60.0168050`, `max_H = 4.39e-8`, and `max_M / sqrt(V0) = 0.00321953` agree to 9–12 significant digits.
- **Exact classical scale invariance (`starobinsky_coupled`)** (`ii_coup_lg0.5`, $\Omega_{kt}=0.80, N=256$; `followup_part2.json` `[F8]`): Across $V_0 \in \{10^{-2}, 10^{-4}, 10^{-6}\}$, `steps = 3580`, `t_final * sqrt(V0) = 89.6580197774`, `N_acc = [37.5540398445, 60.2560733084]`, `psi = [0.993644694305, 1.0206570216]`, `max_H = 6.0445e-8`, and `max_M / sqrt(V0) = 0.0159016510011` — **identical to all 12 digits**.

---

## 8. Reproduction Commands & Artifacts

All standalone code and data live in this folder:

```bash
# 1. Compile both solvers (0 warnings for bssn1d_2field)
mkdir -p ../.tmp/pc003786
g++ -O3 -std=c++17 -o ../.tmp/pc003786/bssn1d_2field bssn1d_2field.cpp -lm
g++ -O3 -std=c++17 -o ../.tmp/pc003786/tetrad_cmc_2field tetrad_cmc_2field.cpp -lm

# 2. Benchmarks, Regime A thresholds, sensitivity, 4-res PDE + threshold conv, CFL halving (<=2 cores)
OMP_NUM_THREADS=1 python3 -u run_all.py > ../.tmp/pc003786/run_all.log 2>&1

# 3. Follow-ups [F1]-[F3] (homogeneous baseline, momentum-shear decomp, smooth hybM1)
OMP_NUM_THREADS=1 python3 -u run_followup.py > ../.tmp/pc003786/followup.log 2>&1

# 4. Follow-ups Part 2 (hybM1 N=1024 bracket, clean ii_lg0.5 same-sign, [F4]-[F10])
OMP_NUM_THREADS=1 python3 -u run_followup_part2.py > ../.tmp/pc003786/followup_part2.log 2>&1

# 5. Class (iii) common-unit V(phi0,0) pre-waterfall valley suite (N=128,256,512, s_kin_chi=-1, Conv a, rescue)
OMP_NUM_THREADS=1 python3 -u run_hybrid_revision.py > ../.tmp/pc003786/hybrid_revision.log 2>&1

# 6. Class (iii) waterfall-stage, chi-damping, Z2 domain-wall, gate, cross-code, N=1024 & kH/phase audit ([W1]-[W12])
OMP_NUM_THREADS=1 python3 -u run_waterfall_audit.py > ../.tmp/pc003786/waterfall_audit.log 2>&1

# 7. Quick single-run check for lg=2.00 clean rescue gradient (r_gp=0.2485 passes, 0.2467 fails, ~2 s)
OMP_NUM_THREADS=1 ../.tmp/pc003786/bssn1d_2field --model starobinsky_coupled --lambda_g 2.0 --N 256 \
  --phi0 6.0 --chi0 0.0 --V0 1e-2 --k_over_h0 1.0 --d_chi 0.7 --s_kin_phi -1 --s_kin_chi 1 \
  --ic_mode ratio --r_gp 0.2485 --r_gc 0.2485 --r_kp 5.0 --r_kc 5.0 \
  --t_max 4000 --target_Ne 60 --stop_on_60 1 --cfl 0.3 --dt_frac_H 0.015 --dt_pot_fac 0.12 --ko_sigma 0.05
```

**Data files:**
- [benchmarks.json](file://data/benchmarks.json)
- [thresholds_regimeA.csv](file://data/thresholds_regimeA.csv) / [.json](file://data/thresholds_regimeA.json)
- [sensitivity.csv](file://data/sensitivity.csv)
- [convergence.json](file://data/convergence.json), [convergence_pde.csv](file://data/convergence_pde.csv), [convergence_thresholds.csv](file://data/convergence_thresholds.csv)
- [followup_part2.json](file://data/followup_part2.json) *(includes an annotated archived pre-revision log superseded by `hybrid_revision.json` for `hybM1` Conv (b))*
- [hybrid_revision.json](file://data/hybrid_revision.json)
- [waterfall_audit.json](file://data/waterfall_audit.json)
- *(Legacy [thresholds_regimeB.csv](file://data/thresholds_regimeB.csv) contains unconverged `m_phi=8, mz=14` `raw`-mode rows and is explicitly excluded/superseded.)*

---

## 9. Open Limitations & Future Directions

1. **Class (iii) dynamical waterfall stage:** Our class (iii) hybrid thresholds test only pre-waterfall valley inflation ($N_{\rm val}\ge 60$ while $|\phi| > \phi_c$ and $|\chi| < 0.5 M$); the waterfall transition itself is not tested. Full-waterfall 60-e-fold thresholds—incorporating post-$\phi_c$ accelerated e-folds, quantum-seeded waterfall onset ($\delta\chi_q \sim H/(2\pi)$), $\mathbb{Z}_2$ domain-wall dynamics, and a physically matched end-of-inflation rule for both two-field and control models—remain open.
2. **1+1D planar symmetry:** Full 3+1D non-planar two-field bisections (capturing spherical black-hole formation, transverse GW polarization coupling, and 3D random-phase spectra) remain open.
3. **EPR 3D hybrid basin:** High-resolution ($N \ge 256\text{--}512$) full-GR evolution of the 3D Gaussian-random initial spectrum of [1406.2869] (beyond our qualitative $N=64$ 1D sine test) remains open.
4. **Extreme anti-ultralocal ($V_0/(3H_0^2)\le 10^{-4}$) sub-Hubble multi-mode thresholds & stochastic runaway:** Explicit coupling of GR backreaction with stochastic Langevin evolution where $B_{\rm multi} > 1$ remains open.
5. **Curved field-space manifolds:** Non-minimal couplings (Einstein-frame $G_{IJ}(\phi) \neq \delta_{IJ}$) and derivative couplings are not tested here.

---

## References *(all directly opened and inspected from arXiv HTML)*

1. J. Shterenberg, D. Garfinkle, A. I. Rosenzweig, D. Shlivko, and P. J. Steinhardt, *Anti-Ultralocality and Plateau Models of Inflation*, `arXiv:2608.24997v2` [gr-qc] (2 Sep 2026).
2. D. Garfinkle, A. Ijjas, and P. J. Steinhardt, *Initial conditions problem in cosmological inflation revisited*, `arXiv:2304.12150v1` [gr-qc] (24 Apr 2023).
3. W. G. Cook, I. A. Glushchenko, A. Ijjas, F. Pretorius, and P. J. Steinhardt, *Supersmoothing through Slow Contraction*, `arXiv:2006.01172v1` [gr-qc] (1 Jun 2020).
4. M. Corman and W. E. East, *Starting inflation from inhomogeneous initial conditions with momentum*, `arXiv:2212.04479v2` [gr-qc] (14 Dec 2023).
5. R. Easther, L. C. Price, and J. Rasero, *Inflating an Inhomogeneous Universe*, `arXiv:1406.2869v3` [astro-ph.CO] (19 Aug 2014).
6. C. Joana, *Gravitational dynamics in Higgs inflation: Preinflation and preheating with an auxiliary field*, `arXiv:2202.07604v2` [astro-ph.CO] (4 Jul 2022).
7. M. Elley, J. C. Aurrekoetxea, K. Clough, R. Flauger, P. Giannadakis, and E. A. Lim, *Robustness of inflation to kinetic inhomogeneities*, `arXiv:2405.03490v2` [astro-ph.CO] (8 Oct 2024).
8. J. C. Aurrekoetxea, K. Clough, and E. A. Lim, *Cosmology using numerical relativity*, `arXiv:2409.01939v2` [gr-qc] (23 Jun 2025).
