# PC-015336: Nonequilibrium Survival of the Fourth Proton Factorial-Cumulant Dip

## Executive Summary

We compute how slow critical fluctuations of the conserved baryon ($n$) and energy ($\epsilon$) densities alter the **sign, amplitude, and freeze-out baryon chemical potential ($\mu_B$) position** of the equilibrium negative dip and positive peak of the critical fourth proton factorial cumulant per mean proton, $\widehat{\Delta}\omega_{4p}$, after maximum-entropy particlization (Karthein et al., *Phys. Rev. D* **113**, 074010 (2026), `arXiv:2508.19237v2`, Eqs. (32) and (45)).

We couple the exact 3D Ising-mapped QCD equation of state and 433-species Boltzmann HRG baseline directly to **four complementary nonequilibrium frameworks** with zero Monte Carlo noise in the main predictions:

1. **Model Ia (2D coupled $(\delta\epsilon, \delta n)$ tree-level cumulant ODEs, isotropic Model H relaxation, $z=3$):** Extends Mukherjee–Venugopalan–Yin (`arXiv:1506.00645`) to the full 2-component $(\delta\epsilon, \delta n)$ space driven by the exact 3D Ising-mapped QCD potential along cooling trajectories.
2. **Model Ib (2D coupled $(\delta\epsilon, \delta n)$ with physical hydro mode split):** Relaxes the slow specific-entropy mode $m = s/n$ at $\tau_m = \tau_0(\xi/\xi_0)^3$ and the fast pressure mode $p$ at $\tau_p = 0.2$ or $0.5\text{ fm}$.
3. **Model II (1+1D conserved-mode momentum-resolved Model H Fourier hierarchy with Bjorken expansion dilution):** Deterministic Bjorken evolution of $C_2(k_1)$, $C_3(k_1,k_2)$, and $C_4(k_1,k_2,k_3)$ for the freeze-out-normalized conserved density $\tilde{\psi}(\tau,\eta) = (\tau/\tau_f)\delta\psi(\tau,\eta)$ relaxing toward Bjorken-diluted local-equilibrium cumulants $\tilde{c}_k^{\rm eq}(\tau) = (\tau/\tau_f)c_k^{\rm eq}(T,\mu)$ ($k=2,3,4$) with Kawasaki rate $\Gamma_H(Q) = (D_0\xi_0/\xi^3)K(Q\xi)$ obeying **exact conservation $\Gamma_H(0)=0$**, compared against its non-conserved Model A counterpart ($\Gamma_A(0)\neq 0$) and integrated over finite rapidity acceptance $\Delta\eta \in \{0.5, 1.0, 2.0\}$.
4. **Independent nonlinear & stochastic cross-checks:** (i) Exact 1D nonlinear Fokker–Planck PDE along the slow Ising mode (quantifying non-conserved mean-$\langle M\rangle$ lag across $h(\tau)=0$ relative to tree-level closure), and (ii) compiled C++ 1+1D conserved stochastic Langevin PDE ([stoch_check.cpp](file://stoch_check.cpp), $N_{\rm ens}=50{,}000$, evolving $\tilde{\psi}$ with Bjorken-diluted couplings and cross-checking conserved diffusion $C_2$ and high-$k$ memory overshoot).

**Headline quantitative finding (benchmark $w=1, \rho=1, \Delta T_f=4\text{ MeV}$, exact Eq. (32c); equilibrium dip $-0.5586$ at $475\text{ MeV}$, peak $+18.2926$ at $555\text{ MeV}$):**

- **Conservation qualitatively flips the fate of the benchmark pre-peak negative dip.**
  - **Without local conservation (`Ia`, `Ib`, and `II` Model A):** The equilibrium pre-peak dip **always survives, deepens (in Ia/Ib), and shifts to higher $\mu_B$**. In `Ia` ($\tau_0=0.05\text{--}2.0\text{ fm}$, HRG isentrope), the dip deepens up to **$5.1\times$** ($-0.591\text{ to }-2.863$) and shifts right by **$0\text{ to }+80\text{ MeV}$** ($475\text{ to }555\text{ MeV}$). In `Ib` ($m/p$ split, $\tau_p=0.2\text{ fm}$), it deepens up to **$23\times$** ($-1.251@490\text{ to }-12.938@560\text{ MeV}$ at $\tau_0=1.0\text{ fm}$). In `II` Model A ($D_0=1.0\text{ fm}$, no conservation), it survives even on the identical Bjorken-diluted equilibrium target ($-0.1311@480\text{ MeV}$; $-0.5749@490\text{ MeV}$ without dilution). Non-conserved memory even **resurrects** a negative dip in the equilibrium no-dip case $\Delta T_f=6\text{ MeV}$ ($+0.107@430 \to -0.066@450$ in `Ia`, $-0.548@480$ in `Ib`).
  - **With exact local conservation and Bjorken expansion dilution (`II` Model H, $D_0=0.5\text{--}4.0\text{ fm}$, $\Delta\eta=0.5\text{--}2.0$, HRG-isentrope or const-$\mu$, with or without Ornstein–Zernike factor):** At the benchmark ($w=1,\rho=1,\Delta T_f=4\text{ MeV}$) in the single-mode $u_{\rm crit}$-projected Model II (`v_dual`), the **negative dip is completely absent across the entire scan $\mu_B\in[300,650]\text{ MeV}$** (staying strictly positive everywhere: pre-peak minima $+0.074\text{ to }+0.292$, global minima $+0.074\text{ to }+0.277$; $+0.903$ at $\mu_B=475\text{ MeV}$ for $D_0=1.0,\Delta\eta=1.0$). The mechanism is a strong suppression of critical $C_2, C_3, C_4$ ($R_{234} = (0.432, 0.010, 0.069)$ at $\mu_B=475\text{ MeV}$), which lifts the bare critical $\Delta H_4$ contribution ($+0.124 \to +1.205$) and weakens the negative $-4\Delta H_2\bar H_4 - 3\Delta H_2\bar H_3^2$ terms ($-1.036 \to -0.460$). Across the wider mapping scan ($D_0=1\text{ fm},\Delta\eta=1$), single-mode conserved Model H likewise removes the equilibrium dip for $(5,0.5,4)$, $(5,1,4)$ (pre-peak), and the **globally stable, full backreacted** $(20,0.5,4)$ mapping (strictly positive everywhere: min $+0.010@300\text{ MeV}$, $+0.053$ at $580\text{ MeV}$). By contrast, for $(1,0.5,4)$, although the equilibrium dip at $530\text{ MeV}$ turns positive ($-0.139 \to +0.527$), stronger suppression of the positive $-6\widehat{\Delta}H_3\bar H_3$ term ($R_3=0.141$) relative to the negative $\Delta H_2$ terms ($R_2=0.407$) produces a shallow **left-shifted** pre-peak negative dip ($-0.107$ at $500\text{ MeV}$).
  - **Projection and 2D-coupling sensitivity (Sec. 5.4):** Comparing single-mode `v_dual` against (i) projecting strictly along the pure Ising ordering-field direction (`h_proj`, leaving only genuine subleading $r$-derivatives in equilibrium), (ii) an exact coordinate-invariant 2D coupled $(\delta\epsilon, \delta n)$ isotropic conserved 1+1D Bjorken Model H hierarchy (`2D_sing` and `2D_tot_loc`), and (iii) an exact 2D conserved hydrodynamic $m/p$ split (`2D_hydro_mp`, slow conserved $m=s/n$ at $\Gamma_H(Q)$ and fast pressure mode $p$ at $\tau_p=0.2\text{ fm}$) confirms that **removal of the equilibrium dip at $\mu_B=440\text{--}475\text{ MeV}$ ($+0.28\text{ to }+1.07$) and strong suppression at $555\text{ MeV}$ are robust across every conserved 1+1D realization**. However, in the near-CEP window $\mu_B=550\text{--}620\text{ MeV}$, the strict positivity and $+7.2\text{--}+8.5$ peak height of `v_dual` rely on a $3.68^\circ$ tilt between $u_{\rm crit}$ and the pure Ising $h$-field leaving $+8.29$ of bare $h^4$ static in the un-evolved `crit^3 perp^1` remainder; eliminating that static leakage (`h_proj`, `2D_tot_loc`, `2D_sing`, `2D_hydro_mp`) suppresses $\widehat{\Delta}\omega_{4p}$ through zero across $555\text{--}590\text{ MeV}$ (creating a right-shifted negative dip of $-1.45\text{ to }-3.99$) followed by a right-shifted positive peak at $620\text{ MeV}$ ($+8.36, +28.9, +69.3, +38.5$ at $D_0=1\text{ fm}$).
- **Peak transformation:**
  - **Non-conserved (`Ia`, `Ib`, `II` A):** The peak shifts **right** by $+0\text{ to }+65\text{ MeV}$ and undergoes **non-monotonic memory amplification**: `Ia` peaks at $1.65\times (+30.1@555) \to 7.60\times (+139.1@570) \to 11.52\times (+210.8@580) \to 6.72\times (+122.9@600) \to 2.35\times (+43.1@620\text{ MeV})$ across $\tau_0 = 0.05\text{--}2.0\text{ fm}$; `Ib` reaches $+110.5\text{--}+188.2$ ($6.0\text{--}10.3\times$); `II` A reaches $+26.26@570\text{ MeV}$ ($1.44\times$) with Bjorken dilution ($+40.81@570\text{ MeV}$, $2.23\times$, without dilution).
  - **Conserved (`II` H with Bjorken dilution):** The benchmark peak stays near $\mu_B=550\text{--}570\text{ MeV}$ and is **strongly suppressed to $0.40\text{--}0.47\times$** ($+7.24\text{ to }+8.52$; $+7.09\text{ to }+8.42$ at $555\text{ MeV}$, with $R_{234}=(0.564, 0.055, -0.031)$ at $D_0=1,\Delta\eta=1$). With expansion dilution included, **no post-peak negative trough occurs at the benchmark** (e.g., $+0.587$ at $610\text{ MeV}$ for $D_0=0.5\text{ fm}$ and $+1.923$ at $590\text{ MeV}$ for $D_0=1.0\text{ fm}$), and the near-CEP grazing trajectory at $\mu_B=620\text{ MeV}$ produces only a subdominant high-$\mu_B$ shoulder ($+0.33\text{ to }+6.82$, always below the main $550\text{--}570\text{ MeV}$ peak).

> [!NOTE]
> All main conclusions are scoped explicitly to direct Boltzmann protons ($N_p$, no resonance feed-down), the exact 3D Ising + HRG baseline (`arXiv:2508.19237v2`), and the stated dynamical closures (2D tree-level cumulant ODEs, scalar-critical-mode 1+1D conserved Bjorken Fourier hierarchy, and 1D Fokker–Planck PDE). Full 3+1D coupled conserved hydrodynamics of $(\delta\epsilon, \delta n, \mathbf{g})$ with non-Gaussian feedback, lattice regular pressure, and resonance decays remains open.

---

## 1. Equilibrium Baseline, Discrepancy Audit, and EoS Stability

### 1.1 Exact 3D Ising-Mapped EoS and Maximum-Entropy Particlization

We implement exact degree-4 bivariate Taylor-jet automatic differentiation (`Jet2` in [ising_eos.py](file://ising_eos.py)) of the 3D Ising Schofield parametrization (`arXiv:2508.19237v2` Appendix A, Eq. (62)):
$$r = R(1-\theta^2),\quad h = h_0 R^{\beta\delta}\theta(1+a\theta^2+b\theta^4),\quad M = M_0 R^\beta \theta,\quad G_{\rm Ising} = h_0 M_0 R^{\beta(1+\delta)}g(\theta) - Mh,$$
with $\beta=0.326$, $\delta=4.8$, $a=-0.76201$, $b=0.00804$, $h_0=0.364$, $M_0=0.605$, and $P^{\rm sing}(\mu,T) = -T_c^4 G_{\rm Ising}(r,h)$ ($\mu \equiv \mu_B$). The quadratic crossover mapping uses $T_0=158\text{ MeV}$, $\mu_c=600\text{ MeV}$, $\alpha_2=0^\circ$, and the rational $\kappa_2^{BB}(T)$ parameterization of `arXiv:2402.08636v3` Eq. (8) Table 2 ($A_1=0.035, A_2=1.47, a_2=0.652, a_3=-2.60, b_0=21.4, b_1=-9.81$), which reproduces
$$T_c = 89.9271\text{ MeV},\qquad \alpha_1 = 16.6141^\circ,$$
matching the `2508.19237v2` figure metadata (`Tc0.0899271_Alpha10.289971`) to 7 significant digits. The Taylor-jet singular derivatives match 50-digit `mpmath` finite differences to $\le 1.72\times 10^{-12}$ through 4th order (at $\mu_B=475, 555\text{ MeV}$).

The regular HRG baseline ([tf_pdg2020.dat](file://tf_pdg2020.dat), 433 Thermal-FIST PDG2020 hadron species including antiparticles) is evaluated via exact modified Bessel functions $K_k(m/T)$ (matching `scipy.integrate.quad` to $\le 6.54\times 10^{-16}$). Freeze-out curves follow $T_f(\mu_B) = T_{\rm crossover}(\mu_B) - \Delta T_f$.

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

Figs. 6 and 7 are reproduced closely (e.g., $(1,0.5,4)$: $\omega_{2p,\max}=1.81$ vs $1.82$, $\omega_{3p}=[-0.41,+3.06]$ vs $[-0.40,+3.06]$; $(20,2,4)$: $\omega_{2p}(250)=0.0443$ vs $0.044$). **Discrepancy noted:** The published Fig. 8 of `2508.19237v2` matches replacing the *irreducible* $\widehat{\Delta}H_{abf}$ with the *raw* $\Delta H_{abf}$ inside Eq. (32c) (`max_ent_diag(..., use_dh3_sub_bug=True)`), which shifts $\widehat{\Delta}\omega_{4p}$ downward by $1.65\text{--}1.72\,\widehat{\Delta}\omega_{2p}$ in the full 433-species HRG (e.g., at $(1,1,4)$: $\widehat{\Delta}\omega_{4p}^{\rm exact} - \widehat{\Delta}\omega_{4p}^{\rm sub} = +2.4899 = +1.6518\,\widehat{\Delta}\omega_{2p}$ at $475\text{ MeV}$ and $+2.9242 = +1.7152\,\widehat{\Delta}\omega_{2p}$ at $555\text{ MeV}$), shifting $(1,1,4)$ from $[-0.56@475,+18.29@555]$ to $[-3.12@485,+15.37@555]$ and creating a dip at $(1,1,6)$. All main calculations in this report use the **mathematically exact Eq. (32c)**; we also verified that Bjorken-diluted conserved Model H strongly suppresses even the `dH3`-substituted dip (from $-3.0486$ to $-0.1968$ at $\mu_B=475\text{ MeV}$, a $15.5\times$ reduction).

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

### 2.1 Model I: Coupled 2D $(\delta\epsilon, \delta n)$ Cumulant Evolution (Non-Conserved)

We generalize `arXiv:1506.00645` Eq. (11) to the 2-component conserved-density vector $x = (\delta\epsilon/\text{GeV}, \delta n)$ with rescaling $S = \mathrm{diag}(10^{-3}, 1)$ and exact symmetric cumulants $H_{ab}, H_{abc}, H_{abcd}$ derived from the 3D Ising-mapped QCD free energy via its equilibrium couplings $K_2 = H_2^{-1}$, $K_3 = -K_2^{\otimes 3} H_3$, $K_4 = -K_2^{\otimes 4} H_4 + 3\,\mathrm{sym}(K_3 K_2 K_3)$. As a non-conserved local relaxation model (no continuity constraint $\partial_\tau(\tau\delta\psi)+\partial_\eta(\tau J^\eta)=0$), Model I relaxes per-volume cumulants directly toward their instantaneous equilibrium values with relaxation matrix $\Gamma$:
- **Model Ia (`isotropic`):** $\Gamma = \tau_{\rm rel}^{-1} H_2^{\rm eq}$ with Model H scaling $\tau_{\rm rel} = \tau_0(\xi/\xi_0)^z$ ($z=3$ default; checked against $z=2$). Integrated with an exact endpoint-aware ETDRK2 integrating-factor cascade.
- **Model Ib (`hydro_mp`):** Splits into slow specific-entropy mode $v_m = (1000, -(\epsilon+P)/n)$ with $\tau_m = \tau_0(\xi/\xi_0)^3$ and conjugate fast pressure mode $v_p$ orthogonalized in the $H_2^{\rm eq}$ inner product with $\tau_p \in \{0.2, 0.5\}\text{ fm}$, giving $\Gamma = \frac{c_m c_m^T}{(v_m^T c_m)\tau_m} + \frac{c_p c_p^T}{(v_p^T c_p)\tau_p}$ ($c_i = H_2^{\rm eq} v_i$). Integrated with Crank–Nicolson on the exact scalarized 12-component system.

Both variants satisfy the exact static fixed point, fast-relaxation equilibrium limit, frozen initial-state limit, and Gaussian closure limit (Sec. 5).

### 2.2 Model II: 1+1D Conserved-Mode Momentum-Resolved Model H Hierarchy with Bjorken Expansion Dilution

To incorporate **exact local conservation** in 1+1D Bjorken flow without Monte Carlo noise, we project along the normalized freeze-out critical eigenvector $u_{\rm crit}$ of $S \Delta H_2^{\rm eq}(\tau_f) S$ and track the conserved rapidity density. Under Bjorken flow ($dV = A_\perp \tau\, d\eta$), the local conservation law is $\partial_\tau(\tau\delta\psi) + \partial_\eta(\tau J^\eta) = 0$: the conserved charge per unit rapidity and transverse area is $\tau\,\delta\psi$, not the per-volume density $\delta\psi$ itself. Defining the freeze-out-normalized conserved field
$$\tilde{\psi}(\tau,\eta) = \frac{\tau}{\tau_f}\,\delta\psi(\tau,\eta)$$
(which equals $\delta\psi$ at freeze-out $\tau=\tau_f$), substituting $\delta\psi = (\tau_f/\tau)\tilde{\psi}$ into the Bjorken free-energy functional $S_{\rm eff}[\delta\psi] = A_\perp\int d\eta\,\tau\,\bigl[\frac{1}{2}K_2\delta\psi^2 + \frac{1}{6}K_3\delta\psi^3 + \frac{1}{24}K_4\delta\psi^4\bigr]$ gives
$$S_{\rm eff}[\tilde{\psi}] = A_\perp\tau_f \int d\eta\,\left[\frac{1}{2}\tilde{K}_2\tilde{\psi}^2 + \frac{1}{6}\tilde{K}_3\tilde{\psi}^3 + \frac{1}{24}\tilde{K}_4\tilde{\psi}^4\right], \qquad \tilde{K}_k(\tau) = \left(\frac{\tau_f}{\tau}\right)^{k-1} K_k(T(\tau),\mu(\tau)).$$
Equivalently, the local-equilibrium cumulants of $\tilde{\psi}$ carry a uniform **Bjorken expansion dilution factor $\tau/\tau_f$** at every order $k=2,3,4$:
$$\tilde{c}_k^{\rm eq}(\tau) = \frac{\tau}{\tau_f}\, c_k^{\rm eq}(T(\tau), \mu(\tau)) \qquad (k = 2, 3, 4),$$
while the redshifted linear relaxation rate $\Gamma(Q(\tau))$ with $Q_i(\tau) = k_i/\tau$ is unchanged and the stochastic FDT mobility $\tilde{\Lambda}(k) = \Gamma(k/\tau)\,\tilde{c}_2^{\rm eq}(\tau)$ preserves the exact form of the Fourier cumulant hierarchy for $C_2(k_1)$, $C_3(k_1,k_2)$, and $C_4(k_1,k_2,k_3)$ (`bjorken_dilution=True` in [solve_pc015336.py](file://solve_pc015336.py)). At freeze-out ($\tau = \tau_f$), $\tau/\tau_f = 1$, so $C_k(\tau_f)$ directly gives the per-volume freeze-out cumulants. Crucially, for a classical ideal Boltzmann gas evolving along its own isentrope ($c_k^{\rm eq} \propto 1/\tau$), $\tilde{c}_k^{\rm eq}(\tau)$ is constant in $\tau$, so $R_{2,3,4} = 1$ (verified in Sec. 5.1: 433-species HRG baryon density $n_B$ at $\mu_B=475\text{ MeV}$ moves from $(2.626, 5.921, 7.475)$ without dilution to $(1.0044, 1.0087, 1.0089)$ with $\tau/\tau_f$, and an exact $1/\tau$ ideal gas gives $(1, 1, 1)$ to machine precision).

We compare two relaxation kernels on the same Bjorken-diluted target $\tilde{c}_k^{\rm eq}(\tau)$:
- **Model H (`model_H`):** $\Gamma_H(Q) = \frac{D_0\xi_0}{\xi^3} K(Q\xi)$, with exact Kawasaki function $K(x) = \frac{3}{4}[1+x^2+(x^3-x^{-1})\arctan x] \sim x^2$ as $x\to 0$. Thus **$\Gamma_H(0) = 0$ identically**, pinning the global $k=0$ mode to its conserved initial value $\tilde{c}_k^{\rm eq}(\tau_i)$.
- **Model A control (`model_A`):** $\Gamma_A(Q) = \frac{D_0\xi_0}{\xi^3}[1+(Q\xi)^2]$ (non-zero at $Q=0$), isolating the pure effect of $\Gamma(0)=0$ conservation on the identical Bjorken-diluted target (also cross-checked without dilution, `A_D1.0_de1_pervol`, corresponding to direct per-volume relaxation).

$C_2(k)$ is solved on a 241-point 1D grid covering $[0, 4k_{\max}]$, while $C_3, C_4$ evolve on a symmetric uniform grid $[-k_{\max}, k_{\max}]$ with $n_k$ odd (so $k=0$ is exact). The effective cumulants inside a rapidity acceptance window $\Delta\eta$ are weighted by the sinc filter $W(k) = \sin(k\Delta\eta/2)/(k\Delta\eta/2)$ and normalized to $R_k = H_k^{\rm eff}/H_k^{\rm eq}$ (exact $R_{234}=1$ at equilibrium). To avoid zero-crossing poles near $\mu_B\approx 307$ ($c_3=0$) and $\mu_B\approx 504\text{ MeV}$ ($c_4=0$), we reconstruct the full 2D tensors using the **pole-free additive dual vector** $v_{\rm dual} = S^{-1}u_{\rm crit}$:
$$\Delta H_k = \Delta H_k^{\rm eq}(\tau_f) + \bigl(H_k^{\rm eff,norm} - c_k^{\rm eq}(\tau_f)\bigr)\, s_{\rm crit}^k\, v_{\rm dual}^{\otimes k}.$$

### 2.3 Exact 1D Nonlinear Fokker–Planck PDE and C++ Stochastic PDE Cross-Checks

To test tree-level truncation directly, `run_exact_1d_fp_check` evolves the exact 1D nonlinear Fokker–Planck PDE (Chang–Cooper discretization, zero truncation) under the full nonlinear Schofield potential $\Omega(M; r(\tau), h(\tau))$ for correlation-volume ratios $V_{\rm eff} \in \{5, 20, 80, 400, 2000\}$. Independently, [stoch_check.cpp](file://stoch_check.cpp) integrates the 1+1D conserved Langevin PDE in real space ($N=32$, $L=8$, $\Delta\eta=1$, $V_{\rm cell}=20$, $N_{\rm ens}=50{,}000$) for $\tilde{\psi}(\tau,\eta)$ along the exported Bjorken-diluted trajectories [traj_475.csv](file://traj_475.csv) and [traj_555.csv](file://traj_555.csv).

---

## 3. Main Results: Dip and Peak Evolution

### 3.1 Benchmark Scan ($w=1, \rho=1, \Delta T_f=4\text{ MeV}$, Exact Eq. (32c))

All Model II curves below include Bjorken expansion dilution ($\tau/\tau_f$) and use refined resolution $(n_k, k_{\max}, n_{\rm steps}) = (17, 16.0, 180)$ for $\mu_B \ge 550\text{ MeV}$ and $(13, 12.0, 45)$ for $\mu_B < 550\text{ MeV}$ — except $D_0 = 4.0\text{ fm}$, which uses finer momentum spacing `dk = 1.0` ($(25, 12.0, 60)$ for $\mu_B < 550$ and $(25, 16.0, 180)$ for $\mu_B \ge 550$) to resolve the narrower $k=0$ conservation notch to $<0.4\%$ (Sec. 5.2). All curves are stored in [pc015336_results.json](file://pc015336_results.json).

| Model / parameters | Pre-peak dip ($\mu_B\le 555$) | Global min ($\mu_B\in[300,650]$) | Peak $\widehat{\Delta}\omega_{4p}$ | $\widehat{\Delta}\omega_{4p}(475)$ | $\widehat{\Delta}\omega_{4p}(555)$ | $\widehat{\Delta}\omega_{4p}(620)$ |
| --- | --- | --- | --- | --- | --- | --- |
| **Eq (exact Eq. 32c)** | $-0.5586@475$ | $-0.5586@475$ | $+18.2926@555$ | $-0.5586$ | $+18.2926$ | $+1.0927$ |
| **Ia iso**, $\tau_0=0.05$ fm | $-0.5912@475$ ($1.06\times$) | $-0.5912@475$ | $+30.1481@555$ ($1.65\times$) | $-0.5912$ | $+30.1481$ | $+1.2079$ |
| **Ia iso**, $\tau_0=0.2$ fm | $-0.7678@480$ ($1.37\times$) | $-0.7678@480$ | $+139.1063@570$ ($7.60\times$) | $-0.7285$ | $+98.7356$ | $+1.7495$ |
| **Ia iso**, $\tau_0=0.5$ fm | $-1.3624@500$ ($2.44\times$) | $-1.3624@500$ | $+210.8193@580$ ($11.52\times$)* | $-0.8013$ | $+51.8481$ | $+15.6187$ |
| **Ia iso**, $\tau_0=1.0$ fm | $-2.3645@530$ ($4.23\times$) | $-2.3645@530$ | $+122.8564@600$ ($6.72\times$) | $-0.4601$ | $+4.2173$ | $+62.3177$ |
| **Ia iso**, $\tau_0=2.0$ fm | $-2.8631@555$ ($5.13\times$) | $-2.8631@555$ | $+43.0562@620$ ($2.35\times$) | $+0.0646$ | $-2.8631$ | $+43.0562$ |
| **Ia const-$\mu$**, $\tau_0=0.5, z=3$ | $-3.3086@530$ ($5.92\times$) | $-3.3086@530$ | $+162.8355@590$ ($8.90\times$) | $-0.8946$ | $+12.1836$ | $+28.2195$ |
| **Ia const-$\mu$**, $\tau_0=1.0, z=3$ | $-5.1508@555$ ($9.22\times$) | $-5.1508@555$ | $+49.0661@610$ ($2.68\times$) | $-0.2538$ | $-5.1508$ | $+30.9173$ |
| **Ia const-$\mu$**, $\tau_0=0.5, z=2$ | $-1.8294@500$ ($3.27\times$) | $-1.8294@500$ | $+610.2420@590$ ($33.4\times$) | $-1.0393$ | $+104.6743$ | $+19.0299$ |
| **Ib $m/p$**, $\tau_0=0.2, \tau_p=0.2$ | $-1.2506@490$ ($2.24\times$) | $-1.2506@490$ | $+116.4356@570$ ($6.37\times$) | $-0.9608$ | $+76.4919$ | $+1.6823$ |
| **Ib $m/p$**, $\tau_0=0.5, \tau_p=0.2$ | $-5.3385@530$ ($9.56\times$) | $-5.3385@530$ | $+177.4023@590$ ($9.70\times$) | $-1.0940$ | $+13.6482$ | $+15.4927$ |
| **Ib $m/p$**, $\tau_0=1.0, \tau_p=0.2$ | $-12.5559@555$ ($22.5\times$) | $-12.9378@560$ | $+110.4926@610$ ($6.04\times$) | $-0.4628$ | $-12.5559$ | $+74.6956$ |
| **Ib $m/p$**, $\tau_0=0.5, \tau_p=0.5$ | $-3.5152@520$ ($6.29\times$) | $-3.5152@520$ | $+188.2223@590$ ($10.3\times$) | $-1.0121$ | $+22.8361$ | $+15.6236$ |
| **II A (no cons., dil.)**, $D_0=1, \Delta\eta=1$ | **$-0.1311@480$** (survives) | $-0.1311@480$ | $+26.2574@570$ ($1.44\times$) | $-0.1291$ | $+19.1630$ | $+1.2349$ |
| **II A (no cons., per-vol)**, $D_0=1, \Delta\eta=1$ | **$-0.5749@490$** (survives) | $-0.5749@490$ | $+40.8062@570$ ($2.23\times$) | $-0.4666$ | $+27.2556$ | $+1.3551$ |
| **II H**, $D_0=0.5, \Delta\eta=1$ | $+0.1471@390$ (**absent**) | $+0.1471@390$ | $+8.4812@550$ ($0.46\times$) | $+0.8398$ | $+8.3725$ | $+0.3316$ |
| **II H**, $D_0=1.0, \Delta\eta=1$ | $+0.2055@380$ (**absent**) | $+0.2055@380$ | $+8.1184@550$ ($0.44\times$) | $+0.9028$ | $+7.9036$ | $+2.1392$ |
| **II H**, $D_0=2.0, \Delta\eta=1$ | $+0.2560@360$ (**absent**) | $+0.2560@360$ | $+7.4002@550$ ($0.40\times$) | $+0.9187$ | $+7.1398$ | $+4.0156$ |
| **II H**, $D_0=4.0, \Delta\eta=1$ (`dk=1`) | $+0.2878@370$ (**absent**) | $+0.2746@650$ | $+7.2405@555$ ($0.40\times$) | $+0.8153$ | $+7.2405$ | $+4.5332$ |
| **II H**, $D_0=1.0, \Delta\eta=0.5$ | $+0.2921@370$ (**absent**) | $+0.2770@650$ | $+8.1474@570$ ($0.45\times$) | $+0.8072$ | $+7.9058$ | $+6.8153$ |
| **II H**, $D_0=1.0, \Delta\eta=2.0$ | $+0.0742@400$ (**absent**) | $+0.0742@400$ | $+8.4052@550$ ($0.46\times$) | $+0.7373$ | $+8.2992$ | $+1.7629$ |
| **II H const-$\mu$**, $D_0=1, \Delta\eta=1$ | $+0.2243@370$ (**absent**) | $+0.2164@650$ | $+8.5221@550$ ($0.47\times$) | $+0.9301$ | $+8.4226$ | $+0.7717$ |
| **II H const-$\mu$**, $D_0=2, \Delta\eta=1$ | $+0.2708@360$ (**absent**) | $+0.2363@650$ | $+7.4450@550$ ($0.41\times$) | $+0.9419$ | $+7.0942$ | $+0.7365$ |
| **II H (`oz=True`)**, $D_0=1, \Delta\eta=1$ | $+0.0735@360$ (**absent**) | $+0.0735@360$ | $+8.2614@550$ ($0.45\times$) | — | — | — |

*\*`Ia iso` $\tau_0=0.5$ fm has a broad flat maximum between $580\text{ MeV}$ ($+210.8193$) and $590\text{ MeV}$ ($+210.6165$) on the $10\text{ MeV}$ grid. At $\mu_B=610\text{ MeV}$, Bjorken-diluted `II H` gives $+0.5866$ ($D_0=0.5$), $+1.2582$ ($D_0=1.0$), $+3.5070$ ($D_0=2.0$), $+5.5199$ ($D_0=4.0$), and $+6.9932$ ($\Delta\eta=0.5$); all post-peak negative troughs and dominant $620\text{ MeV}$ spikes that appeared when expansion dilution was omitted vanish.*

![Model Ia and Ib fourth factorial cumulant curves and dip zoom](file://fig1_model_I_w4p.png)

![Model II 1+1D conserved Model H vs non-conserved Model A and acceptance window scan](file://fig2_model_II_conserved.png)

### 3.2 Exact Term-by-Term Mechanism of Dip Destruction

Decomposing Eq. (32c) at $\mu_B=475$ and $555\text{ MeV}$ ($w=1,\rho=1,\Delta T_f=4\text{ MeV}$, $D_0=1.0,\Delta\eta=1.0$, Bjorken-diluted) explains why conservation removes the benchmark dip while non-conserved Model A preserves it even on the identical diluted equilibrium target:

| $\mu_B$ / Case | $\widehat{\Delta}\omega_{4p}$ | Bare $\Delta H_4$ | $-6\widehat{\Delta}H_3\bar H_3$ | $-4\Delta H_2\bar H_4$ | $-3\Delta H_2\bar H_3^2$ | $(R_2, R_3, R_4)$ |
| --- | --- | --- | --- | --- | --- | --- |
| $475$ EQ | $-0.5586$ | $+0.1238$ | $+0.3531$ | $-0.6547$ | $-0.3808$ | $(1, 1, 1)$ |
| $475$ **II H** ($D_0=1$) | **$+0.9014$** | **$+1.2054$** | $+0.1558$ | $-0.2931$ | $-0.1667$ | $(0.432, 0.010, 0.069)$ |
| $475$ **II A** ($D_0=1$, dil.) | **$-0.1345$** | $+0.1777$ | $+0.6341$ | $-0.5986$ | $-0.3476$ | $(0.912, 0.588, 0.954)$ |
| $555$ EQ | $+18.2926$ | $+24.7223$ | $-5.2270$ | $-0.7450$ | $-0.4576$ | $(1, 1, 1)$ |
| $555$ **II H** ($D_0=1$) | **$+7.9034$** | **$+9.0094$** | $-0.4184$ | $-0.4279$ | $-0.2597$ | $(0.564, 0.055, -0.031)$ |
| $555$ **II A** ($D_0=1$, dil.) | **$+19.1667$** | $+26.8542$ | $-6.3765$ | $-0.8117$ | $-0.4992$ | $(1.092, 1.220, 1.140)$ |

At $\mu_B=475\text{ MeV}$, the equilibrium negative dip arises because the negative bare critical $c_4^{\rm eq}$ pulls $\Delta H_4$ down to $+0.1238$, letting the negative HRG terms ($-1.0355$) dominate. Exact conservation with Bjorken dilution strongly suppresses $R_4=0.069$ (raising $\Delta H_4$ by $+1.082$ to $+1.2054$) and lowers $R_2=0.432$ (weakening the negative $\Delta H_2$ terms from $-1.0355$ to $-0.4598$), pushing $\widehat{\Delta}\omega_{4p}$ cleanly positive to $+0.9014$. At $\mu_B=555\text{ MeV}$, conservation reduces $R_{234}=(0.564, 0.055, -0.031)$, suppressing the peak from $+18.29$ to $+7.90$ (whereas Model A on the identical Bjorken-diluted target amplifies $R_{234}=(1.092, 1.220, 1.140)$ to $+19.17$ at $555\text{ MeV}$ and $+26.26$ at $570\text{ MeV}$). The accompanying 2nd and 3rd factorial cumulants are shown in Fig. 4.

![Second and third proton factorial cumulants comparing Eq, Model Ia, and Model II](file://fig4_w2p_w3p.png)

---

## 4. Mapping Sensitivity, Dip Resurrection, and Local-HRG Check

Across 6 $(w, \rho, \Delta T_f)$ parameter sets ($\mu_B\in[300, 650]\text{ MeV}$, $10\text{ MeV}$ spacing; `Ia`: $\tau_0=0.5\text{ fm}$, `Ib`: $\tau_0=0.5, \tau_p=0.2\text{ fm}$, `II`: Bjorken-diluted Model H $D_0=1.0, \Delta\eta=1.0$, $(17,16,180)$ for $\mu_B\ge 550$ and $(13,12,50)$ for $\mu_B<550$):

| Mapping $(w,\rho,\Delta T_f)$ | EQ [min, max] | Ia [min, max] | Ib [min, max] | II H [pre-pk min, max] (global min) |
| --- | --- | --- | --- | --- |
| $(1, 0.5, 4)$ | $[-0.139@530, +17.38@570]$ | $[-0.608@550, +110.23@590]$ | $[-3.123@560, +151.91@590]$ | **$[-0.107@500, +13.13@570]$** ($-0.107@500$) |
| $(5, 0.5, 4)$ | $[-0.073@490, +2.59@560]$ | $[-0.383@560, +4.70@610]$ | $[-1.973@580, +7.02@620]$ | $[+0.018@410, +1.29@550]$ ($+0.018@410$) |
| $(5, 1.0, 4)$ | $[-0.077@370, +2.62@530]$ | $[-0.437@540, +5.20@620]$ | $[-1.008@580, +3.17@640]$ | $[+0.077@300, +0.68@520]$ ($-0.090@600$) |
| $(20, 0.5, 4)$ **full iso** | $[-0.016@410, +0.49@540]$ | $[-0.045@600, +2.43@650]$ | $[-0.233@620, +1.91@650]$ | **$[+0.010@300, +0.16@530]$** ($+0.010@300$) |
| $(20, 2.0, 4)$ no-dip ctrl | $[+0.281@300, +0.38@460]$ | $[-0.078@630, +0.03@300]$ | $[-0.092@630, +0.03@300]$ | $[-0.035@300, +0.015@430]$ ($-0.132@570$) |
| $(1, 1.0, 6)$ no-dip EQ | $[+0.107@430, +5.12@540]$ | **$-0.066@450$**, $+48.19@560$ | **$-0.548@480$**, $+40.59@570$ | $[+0.228@310, +2.80@530]$ ($+0.185@650$) |

Key observations (Fig. 3):
- **Globally stable $(20, 0.5, 4)$ (full backreacted isentrope) and $(5, 0.5, 4)$:** With Bjorken expansion dilution included, conserved Model H removes the equilibrium dip completely and stays **strictly positive everywhere**: $(20,0.5,4)$ has min $+0.010@300\text{ MeV}$, peak $+0.158@530\text{ MeV}$, and $\widehat{\Delta}\omega_{4p}(580)=+0.053$ (turning positive at $580\text{ MeV}$); $(5,0.5,4)$ has min $+0.018@410\text{ MeV}$ and peak $+1.29@550\text{ MeV}$. For $(5,1,4)$, the pre-peak dip is also removed ($+0.077@300\text{ MeV}$, peak $+0.684@520\text{ MeV}$), leaving only a tiny post-peak undershoot ($-0.090@600\text{ MeV}$).
- **Mapping-dependent shallow left-shifted dip at $(1, 0.5, 4)$:** Even in conserved Model H, the fate of the pre-peak dip is not universally strictly positive across all $(w,\rho)$ mappings. At $(1, 0.5, 4)$, the equilibrium dip at $\mu_B=530\text{ MeV}$ turns strongly positive ($-0.139 \to +0.527$), **but** at $\mu_B=500\text{ MeV}$ (where EQ is $+0.188$ with bare $\Delta H_4 = -0.079$, $-6\widehat{\Delta}H_3\bar H_3 = +0.929$, and negative $\Delta H_2$ terms $-0.662$), Bjorken-diluted conservation crushes the positive $-6\widehat{\Delta}H_3\bar H_3$ term ($+0.929 \to +0.013$, $R_3=0.141$) much harder than the negative $\Delta H_2$ terms ($-0.662 \to -0.318$, $R_2=0.407$), leaving a shallow left-shifted negative dip of $-0.107$ at $500\text{ MeV}$ (with peak $+13.13@570\text{ MeV}$).
- **Non-conserved dip resurrection:** At $(1,1,6)$ (strictly positive equilibrium under exact Eq. (32c), min $+0.107@430$), non-conserved memory creates a negative dip in both `Ia` ($-0.066@450$) and `Ib` ($-0.548@480$), while conserved `II H` remains strictly positive ($+0.228@310$, global min $+0.185@650$, peak $+2.80@530$).
- **Reduced conservation-lag sign flip at $(20, 2, 4)$:** With Bjorken dilution, the conservation-lag negative $R_4$ excursion on the no-dip control $(20,2,4)$ shrinks by more than $6\times$ at $\mu_B=600\text{ MeV}$: $(13,12,50) \to (17,16,180) \to (21,20,180)$ yields $-0.1203 \to -0.0783 \to -0.0829$ ($R_4 = -0.367 \to -0.250 \to -0.270$), and the curve recovers a positive maximum $+0.015@430\text{ MeV}$ (global min $-0.132@570\text{ MeV}$).
- **Local HRG + full quadratic map derivatives (`w=1, rho=1, dTf=4`, $\mu_B\le 600\text{ MeV}$, `evolve_total=True`):** Equilibrium dip shrinks to $-0.0028@440$ (peak $+10.18@570$), yet `Ia` ($\tau_0=0.5\text{ fm}$) still amplifies and shifts both features right to $-0.2008@510$ ($72\times$ deeper) and $+733.94@600\text{ MeV}$. (Restricted to $\mu_B\le 600\text{ MeV}$ because total $H_2$ loses positive-definiteness inside the $w=1$ first-order region at $\mu_B=625\text{ MeV}$.)

![Mapping sensitivity across six (w, rho, dTf) combinations](file://fig3_mapping_sensitivity.png)

---

## 5. Verification, Convergence, and Nonlinear / Stochastic Cross-Checks

### 5.1 Unit Checks and Bjorken Ideal-Gas Dilution Verification (from `pc015336_results.json`)

| Check | Result |
| --- | --- |
| Model Ia static fixed-point relative residual | `2.27e-7` |
| Model Ib (`hydro_mp`) static fixed-point relative residual | `9.31e-8` |
| Fast-relaxation limit ($\tau_0=10^{-4}\text{ fm}$): $\omega_{2p}$, $\omega_{4p}$ rel. err. vs EQ | `2.92e-5`, `4.96e-4` |
| Frozen limit ($\tau_0=10^6\text{ fm}$): $\omega_{4p}$ rel. err. vs initial state | `6.48e-7` |
| Gaussian limit: $\max|\text{RHS}(\Delta H_{3,4})|$ | `0.0` |
| Model II static-volume fixed point (`bjorken_dilution=False`): $(R_2, R_3, R_4)$ | `(1.0000000000000002, 0.9999999999999997, 0.9999999999999994)` (`cons_err = 3.39e-21`) |
| **Model II exact $1/\tau$ Bjorken ideal-gas fixed point (`bjorken_dilution=True`)** | **`(1.0000000000000000, 0.9999999999999997, 0.9999999999999990)` (`cons_err = 0.0`)** |
| **Model II 433-species HRG baryon $n_B$ on own isentrope ($\mu_B=475\text{ MeV}$, $\xi(\tau)$)** | **With $\tau/\tau_f$: `(1.0044, 1.0087, 1.0089)`** (vs `(2.6259, 5.9206, 7.4751)` without dilution) |
| **Model II 433-species HRG baryon $n_B$ ($\mu_B=475\text{ MeV}$, $\xi=0.5\text{ fm}$)** | **With $\tau/\tau_f$: `(1.0040, 1.0086, 1.0091)`** (vs `(2.4756, 5.6756, 7.7675)` without dilution) |

In the 433-species HRG test, the residual $<0.9\%$ departure from $1$ arises solely from the small antibaryon contribution ($c_2^{nn} = n_{B=1}+n_{B=-1}$ vs conserved $n_B = n_{B=1}-n_{B=-1}$); for an exact single-species Boltzmann ideal gas ($c_k(\tau) \propto 1/\tau$), $R_{2,3,4}=1$ holds to machine precision ($10^{-15}$).

### 5.2 Convergence Tables (Extended One Step Beyond Relied-Upon Resolution)

**Model I trajectory grid** ($w=1,\rho=1,\Delta T_f=4\text{ MeV}$, $\tau_0=0.5\text{ fm}$; main scans use $n_{\rm pts}=60$):

| $n_{\rm pts}$ | `Ia(475)` | `Ia(555)` | `Ib(475)` | `Ib(555)` |
| --- | --- | --- | --- | --- |
| 40 | $-0.793725$ | $+51.012511$ | $-1.087395$ | $+13.554288$ |
| 80 | $-0.803973$ | $+52.142299$ | $-1.095744$ | $+13.714382$ |
| 160 | $-0.806494$ | $+52.425248$ | $-1.097704$ | $+13.743194$ |
| 320 | $-0.807117$ | $+52.495464$ | $-1.097483$ | $+13.781706$ |

**Model II Fourier grid & time-stepping (with Bjorken dilution, $D_0=1.0, \Delta\eta=1.0$):**

| $(n_k, k_{\max}, \Delta k, n_{\rm steps})$ | $\omega_{4p}(475)$ | $\omega_{4p}(555)$ | $R_2(555)$ | `cons_err` |
| --- | --- | --- | --- | --- |
| $(9, 9.0, 2.25, 40)$ | $+0.925532$ | $+7.903204$ | $0.56411$ | `0.0` |
| $(13, 12.0, 2.00, 60)$ | $+0.902940$ | $+7.939176$ | $0.56397$ | `0.0` |
| $(17, 16.0, 2.00, 100)$ | $+0.901419$ | $+7.903524$ | $0.56400$ | `0.0` |
| $(21, 20.0, 2.00, 150)$ | $+0.893676$ | $+7.894084$ | $0.56417$ | `0.0` |
| $(33, 16.0, 1.00, 120)$ | $+0.899757$ | $+7.894015$ | $0.56396$ | `0.0` |

**Odd vs even $n_k$ continuum bracket at $\mu_B=475\text{ MeV}$ ($k_{\max}=12, n_{\rm steps}=60$, bracketing the $k_i=0$ conservation notch):**

| $D_0$ (fm) | $n_k=13$ ($\Delta k=2.0$) | $n_k=14$ ($\Delta k=1.85$) | $n_k=25$ ($\Delta k=1.0$) | $n_k=26$ ($\Delta k=0.96$) | $n_k=37$ ($\Delta k=0.67$) |
| --- | --- | --- | --- | --- | --- |
| $0.5$ | $+0.8399$ | $+0.8400$ | $+0.8390$ | $+0.8390$ | $+0.8388$ |
| $1.0$ | $+0.9029$ | $+0.9008$ | $+0.8999$ | $+0.8999$ | $+0.8996$ |
| $2.0$ | $+0.9187$ | $+0.8929$ | $+0.9001$ | $+0.9000$ | $+0.8996$ |
| $4.0$ | $+0.8905$ | $+0.7690$ | $+0.8152$ | $+0.8107$ | $+0.8124$ |

At $D_0=0.5\text{--}2.0\text{ fm}$, $\Delta k=2.0$ is already within $0.1\text{--}2.1\%$ of the continuum integral; at $D_0=4.0\text{ fm}$, the narrower $k=0$ notch requires $\Delta k=1.0$ ($n_k=25$), which narrows the odd/even bracket to $0.5\%$ and agrees with $n_k=37$ to $0.3\%$.

**Stiff near-CEP Model II check (with Bjorken dilution, $\mu_B=590, 620\text{ MeV}$; main scans use $(17, 16.0, 180)$):**

| $D_0$ (fm) | $\mu_B$ (MeV) | $(17, 16, 180)$ | $(21, 20, 240)$ | Rel. diff |
| --- | --- | --- | --- | --- |
| 1.0 | 590 | $+1.9235$ | $+1.9050$ | $0.97\%$ |
| 1.0 | 620 | $+2.1362$ | $+2.0803$ | $2.62\%$ |
| 2.0 | 590 | $+3.2119$ | $+3.1984$ | $0.42\%$ |
| 2.0 | 620 | $+4.0084$ | $+3.9500$ | $1.46\%$ |

**Independent 3-axis error separation for Model II ($D_0=1.0,\Delta\eta=1.0$, varying one axis at a time):**
- Trajectory grid $n_{\rm pts} = 40 \to 60 \to 120 \to 240$ (fixed $n_k=17, k_{\max}=16, n_{\rm steps}=100$): $\omega_{4p}(475) = 0.901447 \to 0.901431 \to 0.901420 \to 0.901418$ ($<0.004\%$); $\omega_{4p}(555) = 7.904067 \to 7.903739 \to 7.903550 \to 7.903504$ ($<0.008\%$).
- Time steps $n_{\rm steps} = 30 \to 60 \to 120 \to 240$ (fixed $n_{\rm pts}=100, n_k=17, k_{\max}=16$): $\omega_{4p}(475) = 0.900859 \to 0.901285 \to 0.901452 \to 0.901521$ ($<0.08\%$); $\omega_{4p}(555) = 7.905860 \to 7.903944 \to 7.903519 \to 7.903405$ ($<0.04\%$).
- UV cutoff $k_{\max} = 8 \to 12 \to 16 \to 20$ at fixed $\Delta k=2.0$ ($n_{\rm pts}=100, n_{\rm steps}=120$): $\omega_{4p}(475) = 0.927574 \to 0.903127 \to 0.901452 \to 0.893653$ ($0.86\%$ from $16$ to $20$); $\omega_{4p}(555) = 7.890955 \to 7.938842 \to 7.903519 \to 7.894169$ ($0.12\%$ from $16$ to $20$).
- Independent ODE integrator cross-check (`scipy.integrate.solve_ivp('Radau')`, `rtol=1e-7`, `atol=1e-9` on the $n_k=5, k_{\max}=6$ Bjorken-diluted Model II ODE system vs our exponential-midpoint stepper at $n_{\rm steps}=400$): $\max|R_k^{\rm exp} - R_k^{\rm Radau}| = 8.69\times 10^{-6}$ at $\mu_B=475\text{ MeV}$ and $9.71\times 10^{-6}$ at $\mu_B=555\text{ MeV}$.

**Exact 1D Fokker–Planck PDE convergence** (Scharfetter–Gummel flux, $\mu_B=555\text{ MeV}, V_{\rm eff}=20$; detailed balance `db_J = 3.2e-16`, boundary mass `<= 2.4e-29`):
- $(n_{\rm grid}, n_{\rm steps}) = (161, 150) \to (241, 250) \to (361, 400) \to (481, 600)$: ratio $c_{2,3,4}^{\rm noneq}/c_{2,3,4}^{\rm eq}$ $= [1.10923, -0.17147, -4.76455] \to [1.10906, -0.16768, -4.76031] \to [1.10896, -0.16556, -4.75865] \to [1.10889, -0.16440, -4.75829]$.
- Fast-relaxation limit ($\tau_0=10^{-3}\text{ fm}$, $241,400$): `db_J = 3.21e-16`, `edge = 5.56e-28`, $c_2/c_2^{\rm eq}=1.00259$, $\langle M\rangle = +0.34268$ vs $M_{\rm eq} = +0.34439$. Frozen limit ($\tau_0=10^4\text{ fm}$): `db_J = 3.21e-16`, `edge = 9.33e-43`, $\langle M\rangle = -0.40661$.

### 5.3 Independent Nonlinear Fokker–Planck PDE & C++ 1+1D Stochastic PDE Cross-Checks

1. **Exact 1D nonlinear Fokker–Planck PDE vs tree-level ODEs:** With the detailed-balance Scharfetter–Gummel flux $J_{i+1/2}=(D_M/\Delta M)[B(\Delta U)P_i - B(-\Delta U)P_{i+1}]$ (verified `db_J = 1.4e-16–3.6e-16`, `edge_mass <= 2.6e-9` at $V_{\rm eff}=5$ and `0.0` at $V_{\rm eff}\ge 400$), the dominant discrepancy between the full PDE and tree-level cumulant ODEs at $\tau_0=0.5\text{ fm}$ is **mean-$\langle M\rangle$ lag across the crossover $h(\tau)=0$** in non-conserved dynamics (tree ODEs evaluate equilibrium couplings around the instantaneous $M_{\rm eq}(\tau)$, whereas the evolving PDE packet lags near $M\approx 0$):
   - $\mu_B=475\text{ MeV}$ ($V_{\rm eff}=5, 20, 80, 400, 2000$): $\langle M\rangle_{\rm FP}$ vs $M_{\rm eq}$ $= (+0.0271,+0.1268),\,(+0.0096,+0.1745),\,(+0.0012,+0.1977),\,(-0.0012,+0.2057),\,(-0.0031,+0.2074)$; ratios $c_{2,3,4}^{\rm noneq}/c_{2,3,4}^{\rm eq}$ $= [0.980,+0.057,1.000],\,[0.967,-0.130,1.140],\,[0.971,-0.201,1.549],\,[1.005,-0.309,2.141],\,[1.427,-0.616,12.659]$ (vs tree $[0.931, 0.498, 1.830]$).
   - $\mu_B=555\text{ MeV}$ ($V_{\rm eff}=5, 20, 80, 400, 2000$): $\langle M\rangle_{\rm FP}$ vs $M_{\rm eq}$ $= (+0.0425,+0.1934),\,(-0.0057,+0.3444),\,(-0.0367,+0.4459),\,(-0.0474,+0.4793),\,(-0.0508,+0.4860)$; ratios $= [1.002,+0.099,+1.180],\,[1.109,-0.168,-4.760],\,[1.462,-0.367,-0.562],\,[1.773,-0.680,-0.466],\,[2.456,-2.730,+0.740]$ (vs tree $[1.301, 1.300, 0.459]$).
   Crucially, in **conserved Model H** dynamics exact conservation pins $\langle M\rangle$, eliminating this non-conserved mean-lag channel for the conserved mode; it remains a genuine caveat for non-conserved Model Ia/Ib trajectories crossing $h=0$ at large $V_{\rm eff}$.
2. **Independent C++ 1+1D conserved stochastic Langevin PDE (`stoch_check.cpp`, $N=32, L=8, \Delta\eta=1, V_{\rm cell}=20, N_{\rm ens}=50{,}000$, pure low-$Q$ diffusive rate $D_{\rm phys}=D_0\xi_0/\xi$, initial condition $\tilde{\psi}=0$, Bjorken-diluted couplings $\tilde{K}_{2,3,4}(\tau)$ in `traj_475.csv` and `traj_555.csv`):**
   - $\mu_B=475\text{ MeV}$: `max_cons = 5.22e-15`, `m0 = 2.57e-31`, $c_2/f_2 = 0.4534$ vs exact discrete-box `pure_diff` ($\tilde{\psi}(0)=0$) **$0.4491$ ($0.95\%$)**, continuum `pure_diff` (eq. IC) **$0.4175$**, and Kawasaki `Model II` $R_2=0.4321$; mode ratios $C_2/C_2^{\rm eq} = \{m_1:0.1294, m_2:0.3470, m_4:0.6612, m_8:0.8797\}$ (exact discrete-box: $\{0.1296, 0.3483, 0.6499, 0.8660\}$); $c_3=+0.000900$, $c_4=-0.014596$.
   - $\mu_B=555\text{ MeV}$: `max_cons = 6.76e-15`, `m0 = 3.67e-31`, $c_2/f_2 = 0.6083$ vs exact discrete-box `pure_diff` ($\tilde{\psi}(0)=0$) **$0.6035$ ($0.79\%$)**, continuum `pure_diff` (eq. IC) **$0.5416$**, and Kawasaki `Model II` $R_2=0.5640$; mode ratios $\{m_1:0.1583, m_2:0.4583, m_4:0.9377, m_8:1.1567\}$ (exact discrete-box: $\{0.1585, 0.4604, 0.9228, 1.1415\}$, directly confirming high-$k$ memory overshoot $>1$ while low-$k$ modes remain conservation-suppressed); $c_3=+0.000215$, $c_4=-0.019949$.
   - Independent C++ HRG ideal-gas $n_B$ dilution check ($\mu_B=475\text{ MeV}, V_{\rm cell}=50, \tilde{\psi}(0)=0$): without $\tau/\tau_f$, modes overshoot above equilibrium (`m1=1.754, m2=1.950, m4=1.299, m8=1.101`, `c2/f2=1.579`); with $\tau/\tau_f$, equilibrated modes relax directly to $1$ (`m2=0.981, m4=1.019, m8=1.019`, `max_cons=7.16e-15`).

### 5.4 Projection-Choice and Exact 2D Coupled Conserved Model H Sensitivity Check

To test the single-mode $u_{\rm crit}$ projection (`v_dual`) used in Model II, we implemented three projection-free / exact-direction conserved 1+1D Bjorken Model H diagnostics in [solve_pc015336.py](file://solve_pc015336.py):
1. **Pure Ising $h$-field scalar projection (`evolve_model_II_h_proj`):** Evolves the exact Ising ordering-field susceptibilities $G_{hh}, G_{hhh}, G_{hhhh}$ along $h_a = (-h_\beta, h_{\hat\mu})$, leaving only the genuine subleading $r$-derivatives in equilibrium.
2. **Exact coordinate-invariant 2D coupled $(\delta\epsilon, \delta n)$ isotropic conserved 1+1D Bjorken Model H (`evolve_model_II_2d_exact`):** Evolves the full 2D tensors $C_2^{ab}(k)$, $C_3^{abc}(k_1,k_2)$, $C_4^{abcd}(k_1,k_2,k_3)$ with $\Gamma^{ab}(Q)=\gamma_H(Q)\tilde{H}_2^{{\rm eq},ab}$ and zero scalar-projection approximation, verified for both singular-only (`2D_sing`) and better-conditioned total `HRG(T,\mu)+sing` (`2D_tot_loc`) evolution. Unit checks: 2D static-volume fixed-point relative errors `(7.06e-16, 1.09e-10, 2.66e-8)` (`cons_err_k0 = 0.0`), and exact invariance under energy rescaling `rescale_e` $\in \{500, 1000, 2000\}\text{ MeV}$ (`max_diff = 0.00e+00`).
3. **Exact 2D coupled conserved hydrodynamic $m/p$ split (`evolve_model_II_2d_hydromp`):** Evolves total `HRG(T,\mu)+sing` cumulants in the $k$-independent $H_2$-whitened eigenbasis with the slow conserved specific-entropy mode $m=s/n$ relaxing at $\Gamma_H(k/\tau)$ ($\Gamma_H(0)=0$) and the fast pressure mode $p$ relaxing at $\tau_p=0.2\text{ fm}$ (static-volume 2D fixed-point relative errors `(1.14e-14, 1.02e-12, 6.88e-12)`).

At $\mu_B=555\text{ MeV}$, decomposing the bare critical $\Delta H_4$ ($+24.7223$) reveals why `v_dual` differs from `h_proj` and the 2D models above $550\text{ MeV}$: the pure Ising $h^4$ term is $+25.7875$ (genuine $r$-derivatives sum to $-1.0652$), whereas in the $(v_{\rm dual}, v_\perp)$ eigenbasis of $S\Delta H_2 S$ a $3.68^\circ$ tilt between $u_{\rm crit}$ and $S h$—amplified by $|v_\perp\cdot P_p|/|v_{\rm dual}\cdot P_p|=2.31$—places $+8.2937$ into the un-evolved static `crit^3 perp^1` remainder (leaving only $+15.2335$ in `crit^4`). Comparison table below uses $(15, 14, 120)$ for $\mu_B\ge 550\text{ MeV}$ and $(13, 12, 45)$ for $\mu_B<550\text{ MeV}$ (`v_dual`, `h_proj`, `2D_sing`, `2D_tot_loc`) and $(13, 12, 60)$ for `2D_hydro_mp`:

| $\mu_B$ (MeV) | EQ | `v_dual` ($D_0=1$) | `h_proj` ($D_0=1$) | `2D_sing` ($D_0=1$) | `2D_tot_loc` ($D_0=1$) | `2D_hydro_mp` ($\tau_p=0.2$) |
| --- | --- | --- | --- | --- | --- | --- |
| 380 | $+0.245$ | $+0.205$ | $+0.376$ | $+0.357$ | $+0.432$ | $+0.457$ |
| 440 | $-0.194$ | $+0.331$ | $+0.592$ | $+0.379$ | $+0.360$ | $+0.461$ |
| 475 | $-0.559$ | $+0.903$ | $+1.071$ | $+0.353$ | $+0.277$ | $+0.353$ |
| 500 | $+0.403$ | $+2.272$ | $+1.785$ | $+0.243$ | $+0.147$ | $+0.135$ |
| 530 | $+9.257$ | $+6.236$ | $+2.030$ | $-0.199$ | $-0.209$ | $-0.568$ |
| 555 | $+18.293$ | $+7.928$ | $-1.203$ | $-1.323$ | $-0.895$ | $-2.088$ |
| 570 | $+14.413$ | $+5.628$ | $-3.347$ | $-2.361$ | $-1.454$ | $-3.381$ |
| 590 | $+5.995$ | $+2.006$ | $-3.993$ | $+0.475$ | $+0.112$ | $-0.701$ |
| 610 | $+1.915$ | $+1.314$ | $+0.874$ | $+26.889$ | $+11.854$ | $+19.151$ |
| 620 | $+1.093$ | $+2.291$ | $+8.364$ | $+69.332$ | $+28.898$ | $+38.516$ |
| 640 | $+0.421$ | $+0.343$ | $+0.056$ | $+2.225$ | $+1.378$ | $+2.642$ |

Convergence of exact 2D coupled Model H from $(13,12,60) \to (17,16,140)$ at $\mu_B=(475, 570, 620)\text{ MeV}$: `2D_tot_loc` gives $(+0.2773, -1.3505, +25.8637) \to (+0.2702, -1.6814, +26.2881)$; `2D_sing` gives $(+0.3534, -2.1854, +63.6387) \to (+0.3439, -2.7434, +63.4927)$; `2D_hydro_mp` from $(13,12,60) \to (17,16,120)$ gives $(+0.3530, -3.3806, +38.5164) \to (+0.3439, -3.7480, +42.1543)$, is invariant under `rescale_e` $\in \{500,1000,2000\}\text{ MeV}$ (`diff = 8.83e-15`), shows a smooth $\tau_p \to 0$ limit across $\tau_p = (0.05, 0.2, 0.5)\text{ fm}$ (`+0.349, +0.353, +0.355` at $475\text{ MeV}$; `-3.401, -3.381, -3.212` at $570\text{ MeV}$), and likewise stays strictly positive on the globally stable full-backreacted $(20,0.5,4)$ mapping (`+0.132@410, +0.081@530, +0.310@580, +0.199@620`). Across $D_0=0.5, 1.0, 2.0, 4.0\text{ fm}$ (Fig. 5, right), `h_proj` consistently removes the $440\text{--}475\text{ MeV}$ dip ($+0.54\text{--}+1.07$) while producing a right-shifted negative dip across $555\text{--}620\text{ MeV}$ ($-3.11@620$, $-3.99@590$, $-3.69@570$, $-1.75@555$) and a right-shifted peak at $620\text{ MeV}$ ($+8.36, +18.51, +17.87$ for $D_0=1, 2, 4\text{ fm}$). Thus, **removal of the equilibrium dip at $440\text{--}475\text{ MeV}$ and strong suppression at $555\text{ MeV}$ are robust across all five conserved 1+1D realizations (`v_dual`, `h_proj`, `2D_sing`, `2D_tot_loc`, and physical `2D_hydro_mp`), whereas strict positivity across $550\text{--}620\text{ MeV}$ is specific to the $u_{\rm crit}$ (`v_dual`) projection** (all four projection-free / exact-direction models replace it with a right-shifted dip at $570\text{--}590\text{ MeV}$ and peak at $620\text{ MeV}$).

![Projection and exact 2D coupled conserved Model H sensitivity check](file://fig5_projection_2d_check.png)

---

## 6. Limitations and Open Scope

- **Scalar-projected conservation (Model II) vs 2D/3D spatial hydrodynamics:** Our primary Model II enforces exact conservation with Bjorken expansion dilution in 1+1D rapidity ($k_\eta$) on a single critical mode projected along $u_{\rm crit}$ (`v_dual`), leaving subleading/orthogonal components in equilibrium; as quantified in Sec. 5.4, eliminating the $+8.29$ static `crit^3 perp^1` leakage via pure Ising $h$-field projection (`h_proj`) or exact coordinate-invariant 2D coupled conserved evolution (`2D_tot_loc`/`2D_sing`) preserves removal of the $440\text{--}475\text{ MeV}$ equilibrium dip but shifts a negative dip into $555\text{--}590\text{ MeV}$ followed by a peak near $620\text{ MeV}$. Full 3+1D coupled conserved $(\delta\epsilon, \delta n, \mathbf{g})$ hydrodynamic fluctuation evolution (with fast sound/pressure propagation vs slow diffusive specific entropy $m=s/n$, transverse diffusion, and confluent 4-point terms beyond `arXiv:2604.14110` / `arXiv:2604.27730`) remains open.
- **Tree-level cumulant closure & non-conserved mean-$\langle M\rangle$ lag:** Models I and II neglect non-Gaussian fluctuation loop feedback; additionally, the exact 1D nonlinear Fokker–Planck PDE shows that **non-conserved** evolution across $h(\tau)=0$ suffers a significant mean-$\langle M\rangle$ lag (with $\langle M\rangle_{\rm FP}\approx 0$ vs $M_{\rm eq}=+0.21\text{--}+0.49$ at $V_{\rm eff}=2000$), which tree-level ODEs expanded around $M_{\rm eq}(\tau)$ miss (whereas exact conservation pins $\langle M\rangle$ in Model H).
- **Direct protons & HRG regular pressure:** Following `2508.19237v2` Eqs. (45) and (50)–(51), the main scans count direct Boltzmann protons without resonance feed-down, quantum statistics, or lattice-QCD regular pressure (causing negative $c_s^2$ / $s/n$ near/above the CEP for $w=1,5$, handled via background HRG isentropes and cross-checked with exact full backreaction at globally stable $w=20,\rho=0.5$).
- **Grid spacing:** The $w=1,\rho=1,\Delta T_f=4\text{ MeV}$ main scan uses $10\text{ MeV}$ spacing (plus exact $475, 555\text{ MeV}$), and mapping comparisons use $10\text{ MeV}$ spacing.

---

## 7. Files and Exact Reproduction

Self-contained directory:
- [README.md](file://README.md), [solution.md](file://solution.md), [result.json](file://result.json): Updated overview, complete technical report, and structured claim/verification metadata.
- [ising_eos.py](file://ising_eos.py), [tf_pdg2020.dat](file://tf_pdg2020.dat): Exact Taylor-jet 3D Ising-mapped EoS, Bessel-exact 433-species HRG, maximum-entropy Eqs. (32) & (45).
- [solve_pc015336.py](file://solve_pc015336.py), [finish_pc015336.py](file://finish_pc015336.py): Models Ia, Ib, Bjorken-diluted Model II, 1D Fokker–Planck PDE, ideal-gas & unit checks, scans, convergence tables, and trajectory exporter / C++ cross-check driver.
- [stoch_check.cpp](file://stoch_check.cpp), [traj_475.csv](file://traj_475.csv), [traj_555.csv](file://traj_555.csv): Independent C++ 1+1D conserved stochastic Langevin PDE cross-check with Bjorken-diluted couplings.
- [make_figures.py](file://make_figures.py), [pc015336_results.json](file://pc015336_results.json), `fig1_model_I_w4p.png` – `fig5_projection_2d_check.png`.

Reproduce on 1 CPU core (~35 min total for `finish_pc015336.py` including baseline audit, all extended 2D/projection & Radau checks, C++ cross-check, and convergence suite, ~5 s for figures):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 finish_pc015336.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 make_figures.py
```
