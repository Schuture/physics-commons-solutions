# PC-015336: Nonequilibrium Survival of the Fourth Proton Factorial-Cumulant Dip

## Executive Summary

We compute how slow critical fluctuations of the conserved baryon ($n$) and energy ($\epsilon$) densities alter the **sign, amplitude, and freeze-out baryon chemical potential ($\mu_B$) position** of the equilibrium negative dip and positive peak of the critical fourth proton factorial cumulant per mean proton, $\widehat{\Delta}\omega_{4p}$, after maximum-entropy particlization (Karthein et al., *Phys. Rev. D* **113**, 074010 (2026), `arXiv:2508.19237v2`, Eqs. (32) and (45)).

We couple the exact 3D Ising-mapped QCD equation of state and 433-species Boltzmann HRG baseline directly to **four complementary nonequilibrium frameworks** with zero Monte Carlo noise in the main predictions:

1. **Model Ia (2D coupled $(\delta\epsilon, \delta n)$ tree-level cumulant ODEs, isotropic Model H relaxation, $z=3$):** Extends Mukherjee–Venugopalan–Yin (`arXiv:1506.00645`) to the full 2-component $(\delta\epsilon, \delta n)$ space driven by the exact 3D Ising-mapped QCD potential along cooling trajectories.
2. **Model Ib (2D coupled $(\delta\epsilon, \delta n)$ with physical hydro mode split):** Relaxes the slow specific-entropy mode $m = s/n$ at $\tau_m = \tau_0(\xi/\xi_0)^3$ and the fast pressure mode $p$ at $\tau_p = 0.2$ or $0.5\text{ fm}$.
3. **Model II (1+1D conserved-mode momentum-resolved Model H Fourier hierarchy):** Deterministic Bjorken evolution of $C_2(k_1)$, $C_3(k_1,k_2)$, and $C_4(k_1,k_2,k_3)$ with Kawasaki relaxation rate $\Gamma_H(Q) = (D_0\xi_0/\xi^3)K(Q\xi)$ obeying **exact conservation $\Gamma_H(0)=0$**, compared against its non-conserved Model A counterpart ($\Gamma_A(0)\neq 0$) and integrated over finite rapidity acceptance $\Delta\eta \in \{0.5, 1.0, 2.0\}$.
4. **Independent nonlinear & stochastic cross-checks:** (i) Exact 1D nonlinear Fokker–Planck PDE along the slow Ising mode (quantifying non-conserved mean-$\langle M\rangle$ lag across $h(\tau)=0$ relative to tree-level closure), and (ii) compiled C++ 1+1D conserved stochastic Langevin PDE ([stoch_check.cpp](file://stoch_check.cpp), $N_{\rm ens}=50{,}000$, cross-checking conserved diffusion $C_2$ and high-$k$ memory overshoot).

**Headline quantitative finding (benchmark $w=1, \rho=1, \Delta T_f=4\text{ MeV}$, exact Eq. (32c); equilibrium dip $-0.5586$ at $475\text{ MeV}$, peak $+18.2926$ at $555\text{ MeV}$):**

- **Conservation qualitatively flips the fate of the pre-peak negative dip.**
  - **Without local conservation (`Ia`, `Ib`, and `II` Model A):** The equilibrium pre-peak dip **always survives, deepens, and shifts to higher $\mu_B$**. In `Ia` ($\tau_0=0.05\text{--}2.0\text{ fm}$, HRG isentrope), the dip deepens up to **$5.1\times$** ($-0.591\text{ to }-2.863$) and shifts right by **$0\text{ to }+80\text{ MeV}$** ($475\text{ to }555\text{ MeV}$). In `Ib` ($m/p$ split, $\tau_p=0.2\text{ fm}$), it deepens up to **$23\times$** ($-1.251@490\text{ to }-12.938@560\text{ MeV}$ at $\tau_0=1.0\text{ fm}$). In `II` Model A ($D_0=1.0\text{ fm}$, no conservation), it survives at $-0.5747@490\text{ MeV}$ ($+15\text{ MeV}$). Non-conserved memory even **resurrects** a negative dip in the equilibrium no-dip case $\Delta T_f=6\text{ MeV}$ ($+0.107@430 \to -0.066@450$ in `Ia`, $-0.548@480$ in `Ib`).
  - **With exact local conservation (`II` Model H, $D_0=0.5\text{--}4.0\text{ fm}$, $\Delta\eta=0.5\text{--}2.0$, HRG-isentrope or const-$\mu$, with or without Ornstein–Zernike factor):** The **pre-peak equilibrium negative dip ($\mu_B \le 555\text{ MeV}$) is completely destroyed** at $w=1, \rho\in\{0.5,1\}$ and $w=5, \rho\in\{0.5,1\}$ (staying strictly positive: $+0.305$ to $+0.365$ for $w=1,\rho=1,\Delta T_f=4\text{ MeV}$; $+1.011$ at $\mu_B=475\text{ MeV}$ for $D_0=1.0,\Delta\eta=1.0$). The mechanism is a strong suppression of critical $C_2, C_3, C_4$ ($R_{234} = (0.608, 0.005, 0.199)$ at $\mu_B=475\text{ MeV}$), which eliminates the negative bare critical $c_4$ contribution to $\Delta H_4$ ($+0.124 \to +1.054$) and weakens the negative $-4\Delta H_2\bar H_4 - 3\Delta H_2\bar H_3^2$ terms ($-1.036 \to -0.638$). In the **globally stable, weak-critical** mapping $w=20, \rho=0.5, \Delta T_f=4\text{ MeV}$ (full backreacted isentrope), a small shifted negative dip persists even in conserved Model H ($-0.016@410 \to -0.051@580\text{ MeV}$).
- **Peak transformation:**
  - **Non-conserved (`Ia`, `Ib`, `II` A):** The peak shifts **right** by $+0\text{ to }+65\text{ MeV}$ and undergoes **non-monotonic memory amplification**: `Ia` peaks at $1.65\times (+30.1@555) \to 7.60\times (+139.1@570) \to 11.52\times (+210.8@580) \to 6.72\times (+122.9@600) \to 2.35\times (+43.1@620\text{ MeV})$ across $\tau_0 = 0.05\text{--}2.0\text{ fm}$; `Ib` reaches $+116.4\text{--}+188.2$ ($6.4\text{--}10.3\times$); `II` A reaches $+40.91@570\text{ MeV}$ ($2.24\times$).
  - **Conserved (`II` H):** The equilibrium peak at $\mu_B=550\text{--}555\text{ MeV}$ is **strongly suppressed** to $0.29\text{--}0.47\times$ ($+5.38\text{ to }+8.54$ at $555\text{ MeV}$). At $\mu_B=620\text{ MeV}$—where the cooling isentrope passes within $(1.5, 4.5)\text{ MeV}$ of the critical point $(89.93, 600)\text{ MeV}$ ($\xi_{\rm c,max}=2.73\text{ fm}$)—a **secondary high-$\mu_B$ structure** emerges, yielding a sharp memory peak ($+7.09$ to $+26.44$ for $D_0=1\text{--}2\text{ fm}$) or a **post-peak negative trough** ($-2.69@610$ for $D_0=0.5\text{ fm}$, $-0.67@590$ for $D_0=1.0\text{ fm}$, $-0.82@590$ for const-$\mu$ $D_0=2.0\text{ fm}$) driven by a conservation-lag sign flip $R_4 < 0$ ($R_{234}=(0.833, 0.162, -0.109)$ already at $555\text{ MeV}$).

> [!NOTE]
> All main conclusions are scoped explicitly to direct Boltzmann protons ($N_p$, no resonance feed-down), the exact 3D Ising + HRG baseline (`arXiv:2508.19237v2`), and the stated dynamical closures (2D tree-level cumulant ODEs, scalar-critical-mode 1+1D conserved Fourier hierarchy, and 1D Fokker–Planck PDE). Full 3+1D coupled conserved hydrodynamics of $(\delta\epsilon, \delta n, \mathbf{g})$ with non-Gaussian feedback, lattice regular pressure, and resonance decays remains open.

---

## 1. Equilibrium Baseline, Discrepancy Audit, and EoS Stability

### 1.1 Exact 3D Ising-Mapped EoS and Maximum-Entropy Particlization

We implement exact degree-4 bivariate Taylor-jet automatic differentiation (`Jet2` in [ising_eos.py](file://ising_eos.py)) of the 3D Ising Schofield parametrization (`arXiv:2508.19237v2` Appendix A, Eq. (62)):
$$r = R(1-\theta^2),\quad h = h_0 R^{\beta\delta}\theta(1+a\theta^2+b\theta^4),\quad M = M_0 R^\beta \theta,\quad G_{\rm Ising} = h_0 M_0 R^{\beta(1+\delta)}g(\theta) - Mh,$$
with $\beta=0.326$, $\delta=4.8$, $a=-0.76201$, $b=0.00804$, $h_0=0.364$, $M_0=0.605$, and $P^{\rm sing}(\mu,T) = -T_c^4 G_{\rm Ising}(r,h)$ ($\mu \equiv \mu_B$). The quadratic crossover mapping uses $T_0=158\text{ MeV}$, $\mu_c=600\text{ MeV}$, $\alpha_2=0^\circ$, and the rational $\kappa_2^{BB}(T)$ parameterization of `arXiv:2402.08636v3` Eq. (8) Table 2 ($A_1=0.035, A_2=1.47, a_2=0.652, a_3=-2.60, b_0=21.4, b_1=-9.81$), which reproduces
$$T_c = 89.9271\text{ MeV},\qquad \alpha_1 = 16.6141^\circ,$$
matching the `2508.19237v2` figure metadata (`Tc0.0899271_Alpha10.289971`) to 7 significant digits. The Taylor-jet singular derivatives match 50-digit `mpmath` finite differences to $\le 1.97\times 10^{-9}$ through 4th order.

The regular HRG baseline ([tf_pdg2020.dat](file://tf_pdg2020.dat), 433 Thermal-FIST PDG2020 hadron species including antiparticles) is evaluated via exact modified Bessel functions $K_k(m/T)$ (matching `scipy.integrate.quad` to $\le 4.87\times 10^{-16}$). Freeze-out curves follow $T_f(\mu_B) = T_{\rm crossover}(\mu_B) - \Delta T_f$.

Maximum-entropy freeze-out (`arXiv:2508.19237v2` Eqs. (32) and (45)) converts conserved-density cumulants $\Delta H_{a_1\dots a_k}$ ($a_i \in \{\epsilon, n\}$) into irreducible relative cumulants (IRCs) and direct-proton factorial cumulants:
$$\widehat{\Delta}H_{ab} = \Delta H_{ab},$$
$$\widehat{\Delta}H_{abc} = \bigl[\Delta H_{abc} - 3\,\widehat{\Delta}H_{ad}\bar H^d_{bc}\bigr]_{\overline{abc}},$$
$$\widehat{\Delta}H_{abcd} = \bigl[\Delta H_{abcd} - 6\,\widehat{\Delta}H_{abf}\bar H^f_{cd} - 4\,\widehat{\Delta}H_{af}\bar H^f_{bcd} - 3\,\widehat{\Delta}H_{ef}\bar H^e_{ab}\bar H^f_{cd}\bigr]_{\overline{abcd}},$$
$$\widehat{\Delta}\omega_{kp} = \frac{\widehat{\Delta}H_{a_1\dots a_k} P^{a_1}_p \dots P^{a_k}_p}{\langle N_p\rangle},$$
with indices raised by $(\bar H^{-1})^{ab}$ of the uncorrelated HRG. As in `2508.19237v2` Eqs. (50)–(51), the main scans evaluate $P_p^a$, $\bar H$, and linearized map Jacobians at the critical point $(600, 89.9271)\text{ MeV}$ with $\mu_S=0$ (and are cross-checked against local HRG + full quadratic map derivatives on $\mu_B\le 600\text{ MeV}$ in Sec. 4). For direct protons alone we obtain $\bar R_{\epsilon n} = \mu_c P_p^\epsilon / P_p^n = -0.2286$ at $(600, T_c)$ and $R_{\epsilon n} = -0.3609$ at $(600, T_c - 0.1\text{ MeV})$ (whereas `2508.19237v2` Eqs. (65) and (67) quote $\bar R_{\epsilon n}\approx -0.12$, $R_{\epsilon n}\approx -0.18$ with resonance feed-down $\sum_A \Gamma_{A\to p} P_A^a$).

### 1.2 Benchmark vs `arXiv:2508.19237v2` Figs. 6–8 (Exact Eq. (32c) vs `dH3`-Substituted Diagnostic)

Our exact Eq. (32c) implementation satisfies (a) the 1-species proton Stirling test (`diff = 3.25e-19`), (b) the exact law-of-total-cumulants identity, and (c) a 2-variable shifted-Poisson MGF check (`rel = 5.7e-4` to `5.5e-3` at finite $s=0.05$). Comparing with the published figures of `2508.19237v2` across $\mu_B \in [250, 650]\text{ MeV}$ (81 points, $5\text{ MeV}$ spacing):

| $(w,\rho,\Delta T_f)$ | $\widehat{\Delta}\omega_{2p}$ max (or $\mu=250$) | $\widehat{\Delta}\omega_{3p}$ [min, max] | $\widehat{\Delta}\omega_{4p}$ **Exact Eq. (32c)** | $\widehat{\Delta}\omega_{4p}$ **`dH3`-sub diag.** |
| --- | --- | --- | --- | --- |
| $(1, 0.5, 4)$ | $1.8070@555$ ($0.3071$) | $[-0.4081@485,\,+3.0593@565]$ | $[-0.1388@530,\,+17.3838@570]$ | $[-2.4882@535,\,+14.5939@570]$ |
| $(1, 1.0, 4)$ | $1.9437@530$ ($0.6205$) | $[-0.5029@385,\,+3.2408@550]$ | $[-0.5586@475,\,+18.2926@555]$ | $[-3.1225@485,\,+15.3684@555]$ |
| $(20, 2.0, 4)$ | $0.0443@265$ ($0.0443$) | $[+0.0186@650,\,+0.0657@435]$ | $[+0.1044@650,\,+0.3817@460]$ | $[+0.0642@650,\,+0.3141@465]$ |
| $(1, 1.0, 6)$ | $1.3711@505$ ($0.6227$) | $[-0.4307@340,\,+1.1430@530]$ | $[+0.1062@435,\,+5.1213@540]$ | $[-1.8166@450,\,+3.0715@540]$ |
| $(20, 0.5, 4)$ | $0.0529@505$ ($0.0255$) | $[-0.0140@250,\,+0.0874@530]$ | $[-0.0158@415,\,+0.4936@540]$ | $[-0.0848@430,\,+0.4141@540]$ |

Figs. 6 and 7 are reproduced closely (e.g., $(1,0.5,4)$: $\omega_{2p,\max}=1.81$ vs $1.82$, $\omega_{3p}=[-0.41,+3.06]$ vs $[-0.40,+3.06]$; $(20,2,4)$: $\omega_{2p}(250)=0.0443$ vs $0.044$). **Discrepancy noted:** The published Fig. 8 of `2508.19237v2` matches replacing the *irreducible* $\widehat{\Delta}H_{abf}$ with the *raw* $\Delta H_{abf}$ inside Eq. (32c) (`max_ent_diag(..., use_dh3_sub_bug=True)`), which shifts $\widehat{\Delta}\omega_{4p}$ downward by $1.65\text{--}1.72\,\widehat{\Delta}\omega_{2p}$ in the full 433-species HRG (e.g., at $(1,1,4)$: $\widehat{\Delta}\omega_{4p}^{\rm exact} - \widehat{\Delta}\omega_{4p}^{\rm sub} = +2.4899 = +1.6518\,\widehat{\Delta}\omega_{2p}$ at $475\text{ MeV}$ and $+2.9242 = +1.7152\,\widehat{\Delta}\omega_{2p}$ at $555\text{ MeV}$), shifting $(1,1,4)$ from $[-0.56@475,+18.29@555]$ to $[-3.12@485,+15.37@555]$ and creating a dip at $(1,1,6)$. All main calculations in this report use the **mathematically exact Eq. (32c)**; we also verified that conserved Model H strongly suppresses even the `dH3`-substituted dip (from $-3.0486$ to $-0.5210$ at $\mu_B=475\text{ MeV}$, a $5.9\times$ reduction).

### 1.3 Full-EoS Thermodynamic Stability Along Freeze-Out

Evaluating `full_thermo` (HRG + 3D Ising without lattice QGP regular pressure) along $T_f(\mu_B)$ for $\mu_B\in[300, 650]\text{ MeV}$ ($\Delta T_f=4\text{ MeV}$, 36 points):

| $(w,\rho)$ | $\min c_s^2$ | $\min C_V$ | $\min (s/n)$ | Points with $c_s^2<0$ | Points with $s/n<0$ | Trajectory used |
| --- | --- | --- | --- | --- | --- | --- |
| $(1, 1.0)$ | $-5.3650$ | $-1.633\times 10^6$ | $-52.7660$ | $5$ ($580\text{--}620$) | $4$ | `hrg_isentrope` (+ `const_mu`) |
| $(1, 0.5)$ | $-2.1040$ | $-1.630\times 10^7$ | $-42.7045$ | $3$ ($590\text{--}610$) | $2$ | `hrg_isentrope` |
| $(5, 0.5)$ | $+0.1161$ | $+1.407\times 10^6$ | $-15.5971$ | $0$ | $1$ | `hrg_isentrope` |
| $(5, 1.0)$ | $+0.1216$ | $+1.533\times 10^6$ | $-155.8958$ | $0$ | $1$ | `hrg_isentrope` |
| $(20, 0.5)$ | $+0.1051$ | $+1.660\times 10^6$ | $+11.8300$ | $0$ | $0$ | **`full_isentrope` (backreacted)** |
| $(20, 2.0)$ | $+0.1084$ | $+1.746\times 10^6$ | $+11.7743$ | $0$ | $0$ | `hrg_isentrope` |

Following `arXiv:2204.00639` (which notes small critical backreaction on background trajectories away from the narrow CP spike), we evolve `w=1, 5` along background `hrg_isentrope` ($s_{\rm HRG}/n_{\rm HRG}=\text{const}$, $s_{\rm HRG}(\tau)=s_i\tau_i/\tau$, starting at $T_i=\min(165\text{ MeV}, T_f+40\text{ MeV})$, $\tau_i=1.0\text{ fm}$) and cross-check against `const_mu` ($T(\tau)=T_i(\tau_i/\tau)^{0.2}$), while evolving the globally stable $(20, 0.5)$ mapping on exact **full backreacted** Ising+HRG isentropes.

---

## 2. Nonequilibrium Dynamical Models

Every model uses $\xi_{\rm crit}(\mu,T) = \xi_0\sqrt{\xi^2_{\rm norm}(r,h)}$ regularized with $\xi = \sqrt{\xi_{\rm crit}^2 + \xi_0^2}$ ($\xi_0 = 0.5\text{ fm}$), and initializes in equilibrium at $(\tau_i, T_i, \mu_i)$.

### 2.1 Model I: Coupled 2D $(\delta\epsilon, \delta n)$ Cumulant Evolution

We generalize `arXiv:1506.00645` Eq. (11) to the 2-component conserved-density vector $x = (\delta\epsilon/\text{GeV}, \delta n)$ with rescaling $S = \mathrm{diag}(10^{-3}, 1)$ and exact symmetric cumulants $H_{ab}, H_{abc}, H_{abcd}$ derived from the 3D Ising-mapped QCD free energy via its equilibrium couplings $K_2 = H_2^{-1}$, $K_3 = -K_2^{\otimes 3} H_3$, $K_4 = -K_2^{\otimes 4} H_4 + 3\,\mathrm{sym}(K_3 K_2 K_3)$. With relaxation matrix $\Gamma$:
- **Model Ia (`isotropic`):** $\Gamma = \tau_{\rm rel}^{-1} H_2^{\rm eq}$ with Model H scaling $\tau_{\rm rel} = \tau_0(\xi/\xi_0)^z$ ($z=3$ default; checked against $z=2$). Integrated with an exact endpoint-aware ETDRK2 integrating-factor cascade.
- **Model Ib (`hydro_mp`):** Splits into slow specific-entropy mode $v_m = (1000, -(\epsilon+P)/n)$ with $\tau_m = \tau_0(\xi/\xi_0)^3$ and conjugate fast pressure mode $v_p$ orthogonalized in the $H_2^{\rm eq}$ inner product with $\tau_p \in \{0.2, 0.5\}\text{ fm}$, giving $\Gamma = \frac{c_m c_m^T}{(v_m^T c_m)\tau_m} + \frac{c_p c_p^T}{(v_p^T c_p)\tau_p}$ ($c_i = H_2^{\rm eq} v_i$). Integrated with Crank–Nicolson on the exact scalarized 12-component system.

Both variants satisfy the exact static fixed point, fast-relaxation equilibrium limit, frozen initial-state limit, and Gaussian closure limit (Sec. 5).

### 2.2 Model II: 1+1D Conserved-Mode Momentum-Resolved Model H Hierarchy

To incorporate **exact local conservation** without Monte Carlo noise, we project along the normalized freeze-out critical eigenvector $u_{\rm crit}$ of $S \Delta H_2^{\rm eq}(\tau_f) S$ and evolve the noise-free Fourier cumulants $C_2(k_1)$, $C_3(k_1,k_2)$, and $C_4(k_1,k_2,k_3)$ in Bjorken rapidity wavenumber $k_\eta$ with redshifted physical wavenumber $Q_i(\tau) = k_i/\tau$:
- **Model H (`model_H`):** $\Gamma_H(Q) = \frac{D_0\xi_0}{\xi^3} K(Q\xi)$, with exact Kawasaki function $K(x) = \frac{3}{4}[1+x^2+(x^3-x^{-1})\arctan x] \sim x^2$ as $x\to 0$. Thus **$\Gamma_H(0) = 0$ identically**, enforcing exact conservation of the global $k=0$ mode.
- **Model A control (`model_A`):** $\Gamma_A(Q) = \frac{D_0\xi_0}{\xi^3}[1+(Q\xi)^2]$ (non-zero at $Q=0$), isolating the pure effect of conservation with identical critical scaling and trajectory.

$C_2(k)$ is solved on a 241-point 1D grid covering $[0, 4k_{\max}]$, while $C_3, C_4$ evolve on a symmetric uniform grid $[-k_{\max}, k_{\max}]$ with $n_k$ odd (so $k=0$ is exact). The effective cumulants inside a rapidity acceptance window $\Delta\eta$ are weighted by the sinc filter $W(k) = \sin(k\Delta\eta/2)/(k\Delta\eta/2)$ and normalized to $R_k = H_k^{\rm eff}/H_k^{\rm eq}$ (exact $R_{234}=1$ at equilibrium). To avoid zero-crossing poles near $\mu_B\approx 307$ ($c_3=0$) and $\mu_B\approx 504\text{ MeV}$ ($c_4=0$), we reconstruct the full 2D tensors using the **pole-free additive dual vector** $v_{\rm dual} = S^{-1}u_{\rm crit}$:
$$\Delta H_k = \Delta H_k^{\rm eq}(\tau_f) + \bigl(H_k^{\rm eff,norm} - c_k^{\rm eq}(\tau_f)\bigr)\, s_{\rm crit}^k\, v_{\rm dual}^{\otimes k}.$$

### 2.3 Exact 1D Nonlinear Fokker–Planck PDE and C++ Stochastic PDE Cross-Checks

To test tree-level truncation directly, `run_exact_1d_fp_check` evolves the exact 1D nonlinear Fokker–Planck PDE (Chang–Cooper discretization, zero truncation) under the full nonlinear Schofield potential $\Omega(M; r(\tau), h(\tau))$ for correlation-volume ratios $V_{\rm eff} \in \{5, 20, 80\}$. Independently, [stoch_check.cpp](file://stoch_check.cpp) integrates the 1+1D conserved Langevin PDE in real space ($N=32$, $L=8$, $\Delta\eta=1$, $V_{\rm cell}=20$, $N_{\rm ens}=50{,}000$) along the exported trajectories [traj_475.csv](file://traj_475.csv) and [traj_555.csv](file://traj_555.csv).

---

## 3. Main Results: Dip and Peak Evolution

### 3.1 Benchmark Scan ($w=1, \rho=1, \Delta T_f=4\text{ MeV}$, Exact Eq. (32c))

All Model II curves below use refined resolution $(n_k, k_{\max}, n_{\rm steps}) = (17, 16.0, 180)$ for $\mu_B \ge 550\text{ MeV}$ and $(13, 12.0, 45)$ for $\mu_B < 550\text{ MeV}$ (all stored in [pc015336_results.json](file://pc015336_results.json)).

| Model / parameters | Pre-peak dip ($\mu_B\le 555$) | Global min ($\mu_B\in[300,650]$) | Peak $\widehat{\Delta}\omega_{4p}$ | $\widehat{\Delta}\omega_{4p}(475)$ | $\widehat{\Delta}\omega_{4p}(555)$ |
| --- | --- | --- | --- | --- | --- |
| **Eq (exact Eq. 32c)** | $-0.5586@475$ | $-0.5586@475$ | $+18.2926@555$ | $-0.5586$ | $+18.2926$ |
| **Ia iso**, $\tau_0=0.05$ fm | $-0.5912@475$ ($1.06\times$) | $-0.5912@475$ | $+30.1481@555$ ($1.65\times$) | $-0.5912$ | $+30.1481$ |
| **Ia iso**, $\tau_0=0.2$ fm | $-0.7678@480$ ($1.37\times$) | $-0.7678@480$ | $+139.1063@570$ ($7.60\times$) | $-0.7285$ | $+98.7356$ |
| **Ia iso**, $\tau_0=0.5$ fm | $-1.3624@500$ ($2.44\times$) | $-1.3624@500$ | $+210.8193@580$ ($11.52\times$)* | $-0.8013$ | $+51.8481$ |
| **Ia iso**, $\tau_0=1.0$ fm | $-2.3645@530$ ($4.23\times$) | $-2.3645@530$ | $+122.8564@600$ ($6.72\times$) | $-0.4601$ | $+4.2173$ |
| **Ia iso**, $\tau_0=2.0$ fm | $-2.8631@555$ ($5.13\times$) | $-2.8631@555$ | $+43.0562@620$ ($2.35\times$) | $+0.0646$ | $-2.8631$ |
| **Ia const-$\mu$**, $\tau_0=0.5, z=3$ | $-3.3086@530$ ($5.92\times$) | $-3.3086@530$ | $+162.8355@590$ ($8.90\times$) | $-0.8946$ | $+12.1836$ |
| **Ia const-$\mu$**, $\tau_0=1.0, z=3$ | $-5.1508@555$ ($9.22\times$) | $-5.1508@555$ | $+49.0661@610$ ($2.68\times$) | $-0.2538$ | $-5.1508$ |
| **Ia const-$\mu$**, $\tau_0=0.5, z=2$ | $-1.8294@500$ ($3.27\times$) | $-1.8294@500$ | $+610.2420@590$ ($33.4\times$) | $-1.0393$ | $+104.6743$ |
| **Ib $m/p$**, $\tau_0=0.2, \tau_p=0.2$ | $-1.2506@490$ ($2.24\times$) | $-1.2506@490$ | $+116.4356@570$ ($6.37\times$) | $-0.9608$ | $+76.4919$ |
| **Ib $m/p$**, $\tau_0=0.5, \tau_p=0.2$ | $-5.3385@530$ ($9.56\times$) | $-5.3385@530$ | $+177.4023@590$ ($9.70\times$) | $-1.0940$ | $+13.6482$ |
| **Ib $m/p$**, $\tau_0=1.0, \tau_p=0.2$ | $-12.5559@555$ ($22.5\times$) | $-12.9378@560$ | $+110.4926@610$ ($6.04\times$) | $-0.4628$ | $-12.5559$ |
| **Ib $m/p$**, $\tau_0=0.5, \tau_p=0.5$ | $-3.5152@520$ ($6.29\times$) | $-3.5152@520$ | $+188.2223@590$ ($10.3\times$) | $-1.0121$ | $+22.8361$ |
| **II A (no cons.)**, $D_0=1, \Delta\eta=1$ | **$-0.5747@490$** (survives) | $-0.5747@490$ | $+40.9071@570$ ($2.24\times$) | $-0.4665$ | $+27.1538$ |
| **II H**, $D_0=0.5, \Delta\eta=1$ | $+0.3265@330$ (**destroyed**) | $-2.6880@610$ | $+8.2560@550$ ($0.45\times$) | $+1.0620$ | $+8.0575$ |
| **II H**, $D_0=1.0, \Delta\eta=1$ | $+0.3396@300$ (**destroyed**) | $-0.6738@590$ | $+7.0855@620$ ($0.39\times$) | $+1.0110$ | $+6.4971$ |
| **II H**, $D_0=2.0, \Delta\eta=1$ | $+0.3518@300$ (**destroyed**) | $+0.3518@300$ | $+16.5538@620$ ($0.90\times$) | $+0.8970$ | $+5.3824$ |
| **II H**, $D_0=4.0, \Delta\eta=1$ | $+0.3645@300$ (**destroyed**) | $+0.3645@300$ | $+12.5502@600$ ($0.69\times$) | $+0.7747$ | $+6.6319$ |
| **II H**, $D_0=1.0, \Delta\eta=0.5$ | $+0.3410@400$ (**destroyed**) | $+0.3410@400$ | $+26.4412@620$ ($1.45\times$) | $+0.6006$ | $+8.3616$ |
| **II H**, $D_0=1.0, \Delta\eta=2.0$ | $+0.3048@370$ (**destroyed**) | $+0.3048@370$ | $+8.6602@550$ ($0.47\times$) | $+1.0438$ | $+8.5365$ |
| **II H const-$\mu$**, $D_0=1, \Delta\eta=1$ | $+0.3409@300$ (**destroyed**) | $+0.3339@650$ | $+8.2899@550$ ($0.45\times$) | $+1.0659$ | $+8.1386$ |
| **II H const-$\mu$**, $D_0=2, \Delta\eta=1$ | $+0.3529@300$ (**destroyed**) | $-0.8219@590$ | $+6.4035@540$ ($0.35\times$) | $+0.9625$ | $+5.6650$ |
| **II H (`oz=True`)**, $D_0=1, \Delta\eta=1$ | $+0.1828@300$ (**destroyed**) | $+0.1828@300$ | $+8.0189@550$ ($0.44\times$) | — | — |

*\*`Ia iso` $\tau_0=0.5$ fm has a broad flat maximum between $580\text{ MeV}$ ($+210.8193$) and $590\text{ MeV}$ ($+210.6165$) on the $10\text{ MeV}$ grid. The sharp drop above $\mu_B=620\text{ MeV}$ in `II H` occurs because the $\mu_B=620$ isentrope grazes the CP ($\xi_{\rm c,max}=2.73\text{ fm}$ at $(91.38, 595.48)\text{ MeV}$), whereas $\mu_B=630$ passes below the CP ($\xi_{\rm c,max}=1.55\text{ fm}$).*

![Model Ia and Ib fourth factorial cumulant curves and dip zoom](file://fig1_model_I_w4p.png)

![Model II 1+1D conserved Model H vs non-conserved Model A and acceptance window scan](file://fig2_model_II_conserved.png)

### 3.2 Exact Term-by-Term Mechanism of Dip Destruction

Decomposing Eq. (32c) at $\mu_B=475$ and $555\text{ MeV}$ ($w=1,\rho=1,\Delta T_f=4\text{ MeV}$) explains exactly why conservation destroys the pre-peak dip while non-conserved Model A preserves it:

| $\mu_B$ / Case | $\widehat{\Delta}\omega_{4p}$ | Bare $\Delta H_4$ | $-6\widehat{\Delta}H_3\bar H_3$ | $-4\Delta H_2\bar H_4$ | $-3\Delta H_2\bar H_3^2$ | $(R_2, R_3, R_4)$ |
| --- | --- | --- | --- | --- | --- | --- |
| $475$ EQ | $-0.5586$ | $+0.1238$ | $+0.3531$ | $-0.6547$ | $-0.3808$ | $(1, 1, 1)$ |
| $475$ **II H** ($D_0=1$) | **$+1.0076$** | **$+1.0541$** | $+0.5913$ | $-0.4049$ | $-0.2329$ | $(0.608, 0.005, 0.199)$ |
| $475$ **II A** ($D_0=1$) | $-0.4707$ | — | — | — | — | $(0.974, 0.697, 1.207)$ |
| $555$ EQ | $+18.2926$ | $+24.7223$ | $-5.2270$ | $-0.7450$ | $-0.4576$ | $(1, 1, 1)$ |
| $555$ **II H** ($D_0=1$) | **$+6.4976$** | **$+7.8301$** | $-0.3276$ | $-0.6233$ | $-0.3816$ | $(0.833, 0.162, -0.109)$ |
| $555$ **II A** ($D_0=1$) | $+27.2535$ | — | — | — | — | $(1.212, 1.624, 1.828)$ |

At $\mu_B=475\text{ MeV}$, the equilibrium negative dip arises because the negative bare critical $c_4^{\rm eq}=-6.325\times 10^{-6}$ pulls $\Delta H_4$ down to $+0.1238$, letting the negative HRG terms ($-1.0355$) win. Exact conservation strongly suppresses $R_4=0.199$ (shifting $\Delta H_4$ up by $+0.930$), crushes $R_3=0.005$ (shifting $-6\widehat{\Delta}H_3\bar H_3$ up by $+0.238$), and lowers $R_2=0.608$ (weakening the negative $\Delta H_2$ terms by $+0.398$), pushing $\widehat{\Delta}\omega_{4p}$ to $+1.0076$. At $\mu_B=555\text{ MeV}$, conservation flips $R_4$ slightly negative ($-0.109$) and suppresses $R_3=0.162$, reducing the peak from $+18.29$ to $+6.50$ (whereas Model A amplifies $R_{234}=(1.212, 1.624, 1.828)$ to $+27.25$). The accompanying 2nd and 3rd factorial cumulants are shown in Fig. 4.

![Second and third proton factorial cumulants comparing Eq, Model Ia, and Model II](file://fig4_w2p_w3p.png)

---

## 4. Mapping Sensitivity, Dip Resurrection, and Local-HRG Check

Across 6 $(w, \rho, \Delta T_f)$ parameter sets ($\mu_B\in[300, 650]\text{ MeV}$, $10\text{ MeV}$ spacing; `Ia`: $\tau_0=0.5\text{ fm}$, `Ib`: $\tau_0=0.5, \tau_p=0.2\text{ fm}$, `II`: Model H $D_0=1.0, \Delta\eta=1.0$, $(n_k,k_{\max},n_{\rm steps})=(13,12,50)$):

| Mapping $(w,\rho,\Delta T_f)$ | EQ [min, max] | Ia [min, max] | Ib [min, max] | II H [pre-pk min, max] (global min) |
| --- | --- | --- | --- | --- |
| $(1, 0.5, 4)$ | $[-0.139@530, +17.38@570]$ | $[-0.608@550, +110.23@590]$ | $[-3.124@560, +151.91@590]$ | $[+0.048@500, +13.09@570]$ ($+0.048$) |
| $(5, 0.5, 4)$ | $[-0.073@490, +2.59@560]$ | $[-0.383@560, +4.70@610]$ | $[-1.973@580, +7.02@620]$ | $[+0.042@390, +1.23@550]$ ($-0.153@600$) |
| $(5, 1.0, 4)$ | $[-0.077@370, +2.62@530]$ | $[-0.437@540, +5.20@620]$ | $[-1.008@580, +3.17@640]$ | $[+0.080@300, +0.52@500]$ ($-1.168@590$) |
| $(20, 0.5, 4)$ **full iso** | $[-0.016@410, +0.49@540]$ | $[-0.045@600, +2.43@650]$ | $[-0.233@620, +1.91@650]$ | $[-0.051@580, +0.52@650]$ ($-0.051$) |
| $(20, 2.0, 4)$ no-dip ctrl | $[+0.281@300, +0.38@460]$ | $[-0.078@630, +0.03@300]$ | $[-0.092@630, +0.03@300]$ | $[-0.109@350, -0.05@430]$ ($-0.665@600$) |
| $(1, 1.0, 6)$ no-dip EQ | $[+0.107@430, +5.12@540]$ | **$-0.066@450$**, $+48.19@560$ | **$-0.548@480$**, $+40.59@570$ | $[+0.339@300, +5.15@630]$ ($+0.339$) |

Key observations (Fig. 3):
- **Non-conserved dip resurrection:** At $(1,1,6)$ (strictly positive equilibrium under exact Eq. (32c), min $+0.107@430$), non-conserved memory creates a negative dip in both `Ia` ($-0.066@450$) and `Ib` ($-0.548@480$), while conserved `II H` remains strictly positive ($+0.339@300$).
- **Large-$(w,\rho)$ sign-flip effect in `II H`:** At $(5,1,4)$ ($\mu_B=590$: $R_{234}=(1.671, 1.252, -1.108)$) and $(20,2,4)$ ($\mu_B=350, 430, 600$: $R_4 = -0.329, -0.259, -1.553$ at $(17,16,180)$), conservation lag drives $R_4$ **negative** relative to the positive equilibrium $c_4^{\rm eq}$, flipping $\widehat{\Delta}\omega_{4p}$ negative across a broad window (even on the equilibrium no-dip control $(20,2,4)$). Note that at $(20,2,4)$, $\mu_B=600\text{ MeV}$, the coarse scan grid $(13,12,50)$ gives $-0.6647$ ($R_4=-2.0422$) while refined $(17,16,180)$ and $(21,20,180)$ converge to $-0.5097$ ($R_4=-1.5533$) and $-0.5148$ ($R_4=-1.5813$).
- **Local HRG + full quadratic map derivatives (`w=1, rho=1, dTf=4`, $\mu_B\le 600\text{ MeV}$, `evolve_total=True`):** Equilibrium dip shrinks dramatically to $-0.0028@440$ (peak $+10.18@570$), yet `Ia` ($\tau_0=0.5\text{ fm}$) still amplifies and shifts both features right to $-0.2008@510$ ($72\times$ deeper) and $+733.94@600\text{ MeV}$. (Restricted to $\mu_B\le 600\text{ MeV}$ because total $H_2$ loses positive-definiteness inside the $w=1$ first-order region at $\mu_B=625\text{ MeV}$.)

![Mapping sensitivity across six (w, rho, dTf) combinations](file://fig3_mapping_sensitivity.png)

---

## 5. Verification, Convergence, and Nonlinear / Stochastic Cross-Checks

### 5.1 Unit Checks (from `pc015336_results.json`)

| Check | Result |
| --- | --- |
| Model Ia static fixed-point relative residual | `2.27e-7` |
| Model Ib (`hydro_mp`) static fixed-point relative residual | `9.31e-8` |
| Fast-relaxation limit ($\tau_0=10^{-4}\text{ fm}$): $\omega_{2p}$, $\omega_{4p}$ rel. err. vs EQ | `2.92e-5`, `4.96e-4` |
| Frozen limit ($\tau_0=10^6\text{ fm}$): $\omega_{4p}$ rel. err. vs initial state | `6.48e-7` |
| Gaussian limit: $\max|\text{RHS}(\Delta H_{3,4})|$ | `0.0` |
| Model II static fixed-point $(R_2, R_3, R_4)$ | `(1.0000000000000002, 0.9999999999999997, 0.9999999999999994)` |
| Model II exact conservation error at $k=0$ | `3.39e-21` (`0.0` in convergence runs) |

### 5.2 Convergence Tables (Extended One Step Beyond Relied-Upon Resolution)

**Model I trajectory grid** ($w=1,\rho=1,\Delta T_f=4\text{ MeV}$, $\tau_0=0.5\text{ fm}$; main scans use $n_{\rm pts}=60$):

| $n_{\rm pts}$ | `Ia(475)` | `Ia(555)` | `Ib(475)` | `Ib(555)` |
| --- | --- | --- | --- | --- |
| 40 | $-0.793725$ | $+51.012511$ | $-1.087395$ | $+13.554288$ |
| 80 | $-0.803973$ | $+52.142299$ | $-1.095744$ | $+13.714382$ |
| 160 | $-0.806494$ | $+52.425248$ | $-1.097704$ | $+13.743194$ |
| 320 | $-0.807117$ | $+52.495464$ | $-1.097483$ | $+13.781706$ |

**Model II Fourier grid & time-stepping** ($D_0=1.0, \Delta\eta=1.0$):

| $(n_k, k_{\max}, n_{\rm steps})$ | $\omega_{4p}(475)$ | $\omega_{4p}(555)$ | $R_2(555)$ | `cons_err` |
| --- | --- | --- | --- | --- |
| $(9, 9.0, 40)$ | $+1.056681$ | $+6.501963$ | $0.83313$ | `0.0` |
| $(13, 12.0, 60)$ | $+1.010758$ | $+6.633320$ | $0.83279$ | `0.0` |
| $(17, 16.0, 100)$ | $+1.007607$ | $+6.497404$ | $0.83268$ | `0.0` |
| $(21, 20.0, 150)$ | $+0.994319$ | $+6.510333$ | $0.83279$ | `0.0` |

**Stiff near-CEP Model II check ($\mu_B=590, 620\text{ MeV}$; main refined scans use $(17, 16.0, 180)$):**

| $D_0$ (fm) | $\mu_B$ (MeV) | $(17, 16, 180)$ | $(21, 20, 240)$ | Rel. diff |
| --- | --- | --- | --- | --- |
| 1.0 | 590 | $-0.6736$ | $-0.6534$ | $3.0\%$ |
| 1.0 | 620 | $+7.0813$ | $+6.8974$ | $2.6\%$ |
| 2.0 | 590 | $+6.1919$ | $+6.1915$ | $0.006\%$ |
| 2.0 | 620 | $+16.5457$ | $+16.3215$ | $1.4\%$ |

**Exact 1D Fokker–Planck PDE convergence** (fixed Scharfetter–Gummel flux, $\mu_B=555\text{ MeV}, V_{\rm eff}=20$; detailed balance `db_J = 3.2e-16`, boundary mass `<= 2.4e-29`):
- $(n_{\rm grid}, n_{\rm steps}) = (161, 150) \to (241, 250) \to (361, 400) \to (481, 600)$: ratio $c_{2,3,4}^{\rm noneq}/c_{2,3,4}^{\rm eq}$ $= [1.10920, -0.17149, -4.76419] \to [1.10904, -0.16770, -4.75997] \to [1.10894, -0.16558, -4.75831] \to [1.10887, -0.16442, -4.75796]$.
- Fast-relaxation limit ($\tau_0=10^{-3}\text{ fm}$, $241,400$): `db_J = 3.21e-16`, `edge = 5.56e-28`, $c_2/c_2^{\rm eq}=1.00259$, $\langle M\rangle = +0.34268$ vs $M_{\rm eq} = +0.34439$. Frozen limit ($\tau_0=10^4\text{ fm}$): `db_J = 3.21e-16`, `edge = 9.33e-43`, $\langle M\rangle = -0.40661$.

### 5.3 Independent Nonlinear Fokker–Planck PDE & C++ 1+1D Stochastic PDE Cross-Checks

1. **Exact 1D nonlinear Fokker–Planck PDE vs tree-level ODEs:** With the corrected detailed-balance Scharfetter–Gummel flux $J_{i+1/2}=(D_M/\Delta M)[B(\Delta U)P_i - B(-\Delta U)P_{i+1}]$ (verified `db_J = 1.4e-16–3.6e-16`, `edge_mass <= 2.6e-9` at $V_{\rm eff}=5$ and `0.0` at $V_{\rm eff}\ge 400$), the dominant discrepancy between the full PDE and tree-level cumulant ODEs at $\tau_0=0.5\text{ fm}$ is **mean-$\langle M\rangle$ lag across the crossover $h(\tau)=0$** in non-conserved dynamics (tree ODEs evaluate equilibrium couplings around the instantaneous $M_{\rm eq}(\tau)$, whereas the evolving PDE packet lags near $M\approx 0$):
   - $\mu_B=475\text{ MeV}$ ($V_{\rm eff}=5, 20, 80, 400, 2000$): $\langle M\rangle_{\rm FP}$ vs $M_{\rm eq}$ $= (+0.0271,+0.1268),\,(+0.0096,+0.1745),\,(+0.0012,+0.1977),\,(-0.0012,+0.2057),\,(-0.0031,+0.2074)$; ratios $c_{2,3,4}^{\rm noneq}/c_{2,3,4}^{\rm eq}$ $= [0.980,+0.057,1.000],\,[0.967,-0.130,1.140],\,[0.971,-0.201,1.550],\,[1.005,-0.309,2.141],\,[1.427,-0.616,12.660]$ (vs tree $[0.931, 0.498, 1.830]$).
   - $\mu_B=555\text{ MeV}$ ($V_{\rm eff}=5, 20, 80, 400, 2000$): $\langle M\rangle_{\rm FP}$ vs $M_{\rm eq}$ $= (+0.0425,+0.1934),\,(-0.0057,+0.3444),\,(-0.0367,+0.4459),\,(-0.0474,+0.4793),\,(-0.0508,+0.4860)$; ratios $= [1.003,+0.100,+1.180],\,[1.109,-0.168,-4.760],\,[1.462,-0.367,-0.562],\,[1.773,-0.680,-0.467],\,[2.456,-2.731,+0.740]$ (vs tree $[1.301, 1.300, 0.459]$).
   Crucially, in **conserved Model H** dynamics exact conservation pins $\langle M\rangle$, eliminating this non-conserved mean-lag channel for the conserved mode; it remains a genuine caveat for non-conserved Model Ia/Ib trajectories crossing $h=0$ at large $V_{\rm eff}$.
2. **Independent C++ 1+1D conserved stochastic Langevin PDE (`stoch_check.cpp`, $N=32, L=8, \Delta\eta=1, V_{\rm cell}=20, N_{\rm ens}=50{,}000$, pure low-$Q$ diffusive rate $D_{\rm phys}=D_0\xi_0/\xi$, initial condition $\psi=0$):**
   - $\mu_B=475\text{ MeV}$: `max_cons = 7.88e-15`, `m0 = 4.84e-31`, $c_2/f_2 = 0.6143$ vs exact discrete-box `pure_diff` ($\psi(0)=0$) **$0.6091$ ($0.85\%$)**, continuum `pure_diff` (eq. IC) **$0.5965$ ($2.89\%$)**, and Kawasaki `Model II` $R_2=0.608$; mode ratios $C_2/C_2^{\rm eq} = \{m_1:0.253, m_2:0.558, m_4:0.836, m_8:0.970\}$; $c_3=+0.001687$, $c_4=-0.039033$.
   - $\mu_B=555\text{ MeV}$: `max_cons = 1.00e-14`, `m0 = 7.05e-31`, $c_2/f_2 = 0.8750$ vs exact discrete-box `pure_diff` ($\psi(0)=0$) **$0.8687$ ($0.72\%$)**, continuum `pure_diff` (eq. IC) **$0.8128$ ($7.11\%$)**, and Kawasaki `Model II` $R_2=0.833$; mode ratios $\{m_1:0.320, m_2:0.782, m_4:1.281, m_8:1.342\}$ (directly confirming high-$k$ memory overshoot $>1$ while low-$k$ modes remain conservation-suppressed).

---

## 6. Limitations and Open Scope

- **Scalar-projected conservation (Model II) vs full 2D/3D spatial hydrodynamics:** Model II enforces exact conservation along the freeze-out critical eigenvector $u_{\rm crit}$ in 1+1D Bjorken rapidity ($k_\eta$); full 3+1D coupled conserved $(\delta\epsilon, \delta n, \mathbf{g})$ hydrodynamic fluctuation evolution (with transverse diffusion, sound-mode advection, and confluent 4-point terms beyond `arXiv:2604.14110` / `arXiv:2604.27730`) remains open.
- **Tree-level cumulant closure & non-conserved mean-$\langle M\rangle$ lag:** Models I and II neglect non-Gaussian fluctuation loop feedback; additionally, the exact 1D nonlinear Fokker–Planck PDE shows that **non-conserved** evolution across $h(\tau)=0$ suffers a significant mean-$\langle M\rangle$ lag (with $\langle M\rangle_{\rm FP}\approx 0$ vs $M_{\rm eq}=+0.21\text{--}+0.49$ at $V_{\rm eff}=2000$), which tree-level ODEs expanded around $M_{\rm eq}(\tau)$ miss (whereas exact conservation pins $\langle M\rangle$ in Model H).
- **Direct protons & HRG regular pressure:** Following `2508.19237v2` Eqs. (45) and (50)–(51), the main scans count direct Boltzmann protons without resonance feed-down, quantum statistics, or lattice-QCD regular pressure (causing negative $c_s^2$ / $s/n$ near/above the CEP for $w=1,5$, handled via background HRG isentropes and cross-checked with exact full backreaction at globally stable $w=20,\rho=0.5$).
- **Grid spacing:** The $w=1,\rho=1,\Delta T_f=4\text{ MeV}$ main scan uses $10\text{ MeV}$ spacing (plus exact $475, 555\text{ MeV}$), and mapping comparisons use $10\text{ MeV}$ spacing.

---

## 7. Files and Exact Reproduction

Self-contained directory `submission/PC-015336/` (zero external `.tmp/` dependencies):
- [ising_eos.py](file://ising_eos.py), [tf_pdg2020.dat](file://tf_pdg2020.dat): Exact Taylor-jet 3D Ising-mapped EoS, Bessel-exact 433-species HRG, maximum-entropy Eqs. (32) & (45).
- [solve_pc015336.py](file://solve_pc015336.py), [finish_pc015336.py](file://finish_pc015336.py): Models Ia, Ib, II, 1D Fokker–Planck PDE, unit checks, scans, convergence tables, and trajectory exporter.
- [stoch_check.cpp](file://stoch_check.cpp), [traj_475.csv](file://traj_475.csv), [traj_555.csv](file://traj_555.csv): Independent C++ 1+1D conserved stochastic Langevin PDE cross-check.
- [make_figures.py](file://make_figures.py), [pc015336_results.json](file://pc015336_results.json), `fig1_model_I_w4p.png` – `fig4_w2p_w3p.png`.

Reproduce on 1 CPU core (~12 min total for `finish_pc015336.py`, ~5 s for figures, ~10 s for C++ check):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-015336/finish_pc015336.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-015336/make_figures.py
g++ -O3 -std=c++17 submission/PC-015336/stoch_check.cpp -o .tmp/PC-015336/stoch_check && .tmp/PC-015336/stoch_check traj 20.0 50000 32 submission/PC-015336/traj_475.csv
```
