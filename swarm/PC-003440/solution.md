# PC-003440: How Hydrogen-Localized Plastic Deformation Initiates Cracks in Bulk Metals (Transgranular vs. Intergranular/Interface Separation)

## Executive Summary & Exact Scope

We formulate, verify, and solve a coupled mesoscale micromechanical model connecting **localized planar slip** to **first microcrack initiation** in initially crack-free bulk face-centered cubic (FCC) metals (specifically pure Ni and $\gamma''$-strengthened Ni-based alloys 725, 718, and 945X under room-temperature monotonic uniaxial tension). The framework is mechanistically calibrated from independent literature and mesoscale inputs **without fitting fracture-mode transitions**, using **one unified Ni grain-boundary cohesive law** ($\sigma_{c,0}^{\rm GB}=15.5\;\text{GPa}$, $\chi_{\rm HEDE}=0.50$, $E_b^{\rm GB}=0.210\text{--}0.215\;\text{eV}$) and **one unified HESIV vacancy-coalescence law** ($g_{\rm nuc,0}=3.0\times 10^{-6}$, $E_{f,0}^v=1.40\;\text{eV}$, $E_b^{\rm vH}=0.26\;\text{eV}$, $n_{\rm vH}=3.0$, $f_{c,0}=0.15\to f_{c,H}=0.035$) across all three alloys. It integrates three coupled physics modules:

1. **Exact Discrete Dislocation Pileup Equilibrium (`pileup_solver.py`)**: Exact single-ended Eshelby–Frank–Nabarro (EFN) pileups ($N=10\text{--}400$, verified to $<1.2\times 10^{-15}$ against Golub–Welsch generalized Laguerre roots $L_{N-1}^{(1)}(z)=0$), double-ended Bilby–Cottrell–Swinden (BCS) finite-grain pileups ($N_{\rm half}=10\text{--}200$), and **2D interacting multi-plane finite-thickness slip bands** ($M=1\text{--}15$ parallel $\{111\}$ planes spanning physical band width $h_{\rm SB}$, up to $N_{\rm tot}=900$ dislocations converged to residual $<3\times 10^{-14}$), benchmarked against 14-digit Gauss–Legendre continuum finite-band integrals and incorporating Cottrell-atmosphere hydrogen elastic shielding $\eta_{\rm sh}(c_L)\in[0,0.35]$.
2. **Coupled 2D Transient Stress-Driven Hydrogen Drift-Diffusion & Oriani Trapping (`h_transport_2d.py`)**: Finite-volume Scharfetter–Gummel PDE solver (preserving exact Boltzmann–Oriani steady state to $<8\times 10^{-14}$) around the evolving arrested slip-band head, incorporating both matrix $\gamma''$ precipitate traps ($E_b^{\gamma''}=25\;\text{kJ/mol}$) and dynamic slip-band dislocation traps ($E_b^{\rm disl}=27\;\text{kJ/mol}$). Its normalized drift-enrichment progress $f_{\rm eq} = (c_L^{\rm tip}/c_{L,0}-1)/(e^\psi-1)\in[0,1]$ is piped directly into the crack-initiation competition and polycrystal ensembles (`f_eq = 0.4409` for Alloy 725 uniform matrix, `0.5654` with trap-free CTB conduit, and `0.8608` for pure Ni).
3. **Incremental Strain-Path Three-Mode Crack-Initiation Competition (`competition_model.py`, `benchmarks.py`)**: Competes three crack-initiation pathways dynamically as tensile strain $\varepsilon(t)=\dot\varepsilon t$ ramps from zero:
   - **Mode IG-Slip**: Arrested slip-band pileup + stress-driven local H enrichment $\to$ interfacial HEDE decohesion at a grain boundary (GB), thin twin lamella, or precipitate interface;
   - **Mode TG-Slip**: Intragranular slip-band hydrogen-enhanced strain-induced vacancy (HESIV) nanovoid nucleation and Rice–Tracey/Gurson growth to shear-band ligament coalescence at peak slip;
   - **Mode IG-NoSlip**: Direct HEDE at preexisting microstructural/surface stress concentrators (cuboidal carbides, inclusions, triple junctions, surface flaws) without prior localized slip.

### Main Scientific Findings
1. **Exact Spatial–Temporal Initiation Sequence**: Under monotonic loading, localized slip initiates in low-friction channels (e.g., $\gamma''$-denuded zones flanking coherent twin boundaries in Alloy 725/945X, where H suppresses Argon–East cross-slip hardening) and advances until meeting an obstacle with slip-transmission barrier $\tau_{\rm trans}$. In 2D multi-plane pileups, attractive edge–edge interactions ($|X|<|Y|$) produce **vertical tilt-wall polygonization** at the obstacle (increasing the Burgers-vector fraction inside $x\le h_{\rm SB}$ from $17.95\%$ for an uncoupled continuum sheet to $28.9\%$), elevating regularized opening stress $\sigma_1$ by **$+33\%$** ($\mathcal{C}_{s1}=1.21\text{--}1.24$ vs. $0.918$ at $x=-h_{\rm SB}$) and peak tensile hydrostatic stress $\sigma_h$ by **$+47\%$** ($\mathcal{C}_{sh}=0.437\text{--}0.449$ vs. $0.300$) in the **same** tensile quadrant ($\theta\approx -70^\circ$ to $-90^\circ$). Stress-driven H drift then depletes the compressive lobe ($y>0$) and enriches the tensile lobe ($y<0$), governed by a **2D supply-area Damköhler number** $\Pi_{\rm diff}=D_{\rm app}t_{\rm load}/(r_{\rm lobe}^2 e^\psi)$ (not the naive 1D $D_{\rm app}t_{\rm load}/h_{\rm SB}^2$): at Alloy 725's slow room-temperature diffusivity ($D_{\rm app}=5.8\;\mu\text{m}^2/\text{h}$, $t_{\rm load}=2000\;\text{s}$), local tip lattice H reaches equilibration ratio $c_L^{\rm tip}/c_{L,\rm eq}^{\rm tip}=0.530$ (**normalized enrichment progress $f_{\rm eq}=0.441$**) in uniform matrix diffusion ($0.635$, **$f_{\rm eq}=0.565$** when the trap-free $60\;\text{nm}$ $\gamma''$-denuded CTB channel acts as a fast-diffusion conduit), compared to **$f_{\rm eq}=0.861$** ($c_L^{\rm tip}/c_{L,\rm eq}^{\rm tip}=0.920$) in pure Ni. Whichever mode first crosses unity in the incremental strain race sets both the initiation strain $\varepsilon_{\rm init}$ and site/mode.
2. **Exact Four-Number Phase Criterion**: Four explicit dimensionless control numbers partition the competition cleanly (Fig. 2b):
   - $\Pi_{\rm trans} = \mathcal{C}_{s1}\tau_{\rm trans}/(\sigma_c^{\rm GB}(\theta_{\rm tip})-\sigma_{nn}^{\rm app})$: **slip arrest ($\Pi_{\rm trans}>1$) vs. transmission ($\Pi_{\rm trans}<1$)**;
   - $\Pi_{\rm IG/TG} = \Delta d_t^{\rm TG}/\Delta d_t^{\rm IG}$: **arrested-slip IG ($\Pi_{\rm IG/TG}>1$) vs. intragranular slip-band TG ($\Pi_{\rm IG/TG}<1$)**, in which slip-band thickness $h_{\rm SB}$ cancels to leading order;
   - $\Pi_{\rm slip/HEDE} \equiv R_{\rm NS}(\varepsilon_{\rm slip})$ evaluated at $\varepsilon_{\rm slip}=\min(\varepsilon_{\rm init}^{\rm IG\text{-}Slip},\,\varepsilon_{\rm init}^{\rm TG\text{-}Slip},\,\varepsilon_{\max})$: strictly continuous and monotonic across all regimes, with exact phase boundary at unity ($\Pi_{\rm slip/HEDE}>1\iff\text{IG-NoSlip}$ initiates before both slip modes; $<1\iff$ slip-assisted wins);
   - $\Pi_{\rm diff} = D_{\rm app}t_{\rm load}/(r_{\rm lobe}^2 e^{\sigma_h^{\rm tip}\bar{V}_H/(RT)})$: **local drift enrichment vs. high-strain-rate kinetic starvation**.
3. **Mechanistic Resolution of Alloy 725's Sharp Low$\to$High H Transition (`PMC466962`)**: Independent Oriani partitioning of H between lattice sites and $\gamma''$ precipitate traps ($E_b^{\gamma''}=25\;\text{kJ/mol}$, $N_T^{\gamma''}\approx 3000\;\text{appm}$) resolves two coupled puzzles simultaneously without fitting fracture modes: (a) why Alloy 725 requires $\sim 5\times$ higher total H ($1033\text{--}5120\;\text{appm}$) than pure Ni ($200\text{--}843\;\text{appm}$) to embrittle GBs (similar mobile lattice chemical potential $c_L\approx 39\text{--}1089\;\text{appm}$), and (b) why a mere $+19\%$ rise in areal H from Medium to High H ($1.75\to 2.08\times 10^{18}\;\text{H/cm}^2$) triggers a sharp shift toward no-slip initiation ($\gamma''$ trap saturation causes a nonlinear $4.2\times$ surge in $c_L$, driving $\theta_{\rm GB}^{\rm flaw}\to 0.90$ and enabling direct HEDE at flaws near yield before slip bands develop).
4. **Quantitative Validation Across Three Independent Benchmarks**: Using the exact unified Ni GB cohesive law ($\sigma_{c,0}^{\rm GB}=15.5\;\text{GPa}$, $\chi_{\rm HEDE}=0.50$), unified HESIV law, and PDE-coupled $f_{\rm eq}$:
   - **Alloy 725 (`PMC466962`) & Lu & Wang micropillars** ($f_{\rm eq}=0.4409$): Predicts near-zero cracking in H-free ($0.20\%$ of GBs), $\langle\Delta d_t^*\rangle=0.39\;\mu\text{m}$ (IQR $0.32\text{--}0.46\;\mu\text{m}$; $0.50\;\mu\text{m}$ at $h_{\rm SB}=80\;\text{nm}$ vs. observed $\sim 0.5\;\mu\text{m}$), $58\text{--}74\%$ of slip-assisted cracks at thin twin lamellae (obs. $>60\%$), $0.0\%$ on unobstructed boundaries (obs. $0\%$), monotonic shift in Mode IG-NoSlip from $4.0\%$ (Low H) $\to 19.6\%$ (Med H) $\to 44.8\%$ (High H; $45.4\%$ with PDE PDZ conduit; full physical sensitivity band $26.7\text{--}61.4\%$), monotonic $+21.2\;\text{pp}$ shift in 3D$\to$2D trace inclination $>60^\circ$ ($44.6\%\to 52.3\%\to 65.7\%$), binomial $P$-value crossing $0.0004\to 0.011\to 0.112$ (obs. $0.001\to 0.0006\to 0.15$), and **exact zero-crack micropillar cutoff for $D\le 5\;\mu\text{m}$** ($P_{\rm cr}=0.000\%$ for $D=1\text{--}5\;\mu\text{m}$, jumping to $2.78\%$ at $10\;\mu\text{m}$ and $8.05\%$ at $\ge 15\;\mu\text{m}$).
   - **Pure Ni (`arXiv:2512.02979`, $4\text{--}14.5\;\text{wppm}$, unified $15.5\;\text{GPa}$ non-CTB law, $f_{\rm eq}=0.8608$)**: Predicts near-zero uncharged IG cracking ($0.02\%$), rising $A_{\rm IG}$ initiation share ($0.02\%\to 17.4\%\to 19.3\%\to 31.5\%\to 41.5\%$ vs. $0\%\to 25\%\to 12\%\to 58\%\to 65\%$ post-mortem fracture-surface area), strong $\Sigma 3$ resistance ($0.0\text{--}0.26\%$ of cracked GBs vs. $46\%$ baseline, resolving the Pure Ni vs. Alloy 725 $\Sigma 3$ paradox), and strong $70^\circ\text{--}90^\circ$ trace alignment ($69\text{--}76\%$). Critically, under uniform $15.5\;\text{GPa}$ non-CTB cohesion, $\Sigma$-low ($3<\Sigma\le 29$) cracks at its non-$\Sigma 3$ baseline proportion ($6.0\text{--}6.4\%$) rather than Quan et al.'s observed $24\%$ $\Sigma 23/\Sigma 29$ excess — diagnosing an intrinsic boundary-specific cohesion reduction at $\Sigma 23/\Sigma 29$ not yet quantified by DFT in `arXiv:2512.02979` Fig. 12a.
   - **Alloy 718 / 945X vs. Alloy 725 (`PMC7524752`, `PMC11117190`)**: Keeping Alloy 725's **exact unified GB + HESIV law** and changing only independently measured microstructure ($\sigma_y=1178\;\text{MPa}$, $h_{\rm SB}=40\;\text{nm}$, $N_T^{\gamma''}=4500\;\text{appm}$, $d_g=80\;\mu\text{m}$, intersecting DSB triaxiality $T=0.85$) drops $\Pi_{\rm IG/TG}$ from $2.16$ (Alloy 725 Low-H $\to$ **IG-Slip**) to $0.77\text{--}0.94$ ($\to$ **TG-Slip** at $\varepsilon_{\rm init}=2.99\text{--}3.22\%$ with $\Pi_{\rm trans}=1.23\text{--}1.51>1$ and $\Pi_{\rm slip/HEDE}=0.81\text{--}0.96<1$; $2.64\%$ and $\Pi_{\rm IG/TG}=0.53$ under a $10\times$ jog-vacancy sensitivity boost), whereas adding brittle GB $\delta$-phase ($\sigma_{c,0}^{\rm GB}=10.5\;\text{GPa}$) drives $\Pi_{\rm slip/HEDE}=1.29>1$ and reverts initiation to **IG-NoSlip** at $\varepsilon_{\rm init}=0.52\%$.

**Exact Scope & Non-Claims**: Results apply to monotonic room-temperature uniaxial tension in FCC pure Ni and $\gamma''$-strengthened Ni-based alloys modeled via 2D plane-strain isotropic linear-elastic edge-dislocation pileups coupled to Fickian drift-diffusion and Oriani trapping. We do **not** claim universality across BCC ferritic/martensitic steels (where screw kink-pair mechanics and fast $D_L\sim 10^{-8}\;\text{m}^2/\text{s}$ alter both slip localization and $\Pi_{\rm diff}$), cyclic fatigue, 3D curved dislocation loop climb, dynamic dislocation-swept H drag, or multi-grain crack propagation beyond first microcrack initiation.

---

## 1. Mathematical Formulation

### 1.1 Exact Discrete Dislocation Pileups & 2D Multi-Plane Slip Bands (`pileup_solver.py`)

Consider $N$ positive edge dislocations with Burgers vector $\mathbf{b}=(b,0)$ (extra half-plane at $y>0$) in an isotropic plane-strain solid ($\mu$, $\nu$, interaction constant $A_{\rm eff}=\mu_{\rm eff} b/[2\pi(1-\nu)]$). The exact stress tensor of a single dislocation at $(0,0)$ is
$$\sigma_{xx} = -A_{\rm eff}\frac{y(3x^2+y^2)}{(x^2+y^2)^2}, \qquad \sigma_{yy} = A_{\rm eff}\frac{y(x^2-y^2)}{(x^2+y^2)^2}, \qquad \sigma_{xy} = A_{\rm eff}\frac{x(x^2-y^2)}{(x^2+y^2)^2}, \qquad \sigma_h = -\frac{2(1+\nu)}{3}A_{\rm eff}\frac{y}{x^2+y^2}.$$

1. **Single-Ended Eshelby–Frank–Nabarro (EFN) Pileup**: With lead dislocation locked at $x_1=0$ and $x_2,\dots,x_N>0$ driven in $-x$ by uniform $\tau_{\rm eff}=\tau_{\rm app}-\tau_f$, exact equilibrium requires
$$\sum_{j\neq k}\frac{A_{\rm eff}}{x_k - x_j} - \tau_{\rm eff} = 0, \qquad k = 2,\dots,N.$$
In dimensionless coordinates $z_k = 2\tau_{\rm eff} x_k / A_{\rm eff}$, Stieltjes' theorem guarantees that $\{z_2,\dots,z_N\}$ are the exact roots of $L_{N-1}^{(1)}(z)=0$ (computed stably for arbitrary $N$ via the symmetric tridiagonal Golub–Welsch matrix), with exact lead force $F_1 = N\tau_{\rm eff}b$, continuum length $L_{\rm EFN} = 2NA_{\rm eff}/\tau_{\rm eff}$, total slip step $\Delta d_t = Nb = \pi(1-\nu)\tau_{\rm eff}L_{\rm EFN}/\mu_{\rm eff}$, Mode-II stress intensity $K_{\rm II}=\tau_{\rm eff}\sqrt{2\pi L_{\rm EFN}}$, energy release rate $G_{\rm II} = \frac{1-\nu}{2\mu_{\rm eff}}K_{\rm II}^2 = N\tau_{\rm eff}b \equiv F_1$, and asymptotic lead spacing $d_{12} = (j_{1,1}^2/8)A_{\rm eff}/(N\tau_{\rm eff})\approx 1.83525\,A_{\rm eff}/(N\tau_{\rm eff})$.
2. **Double-Ended Bilby–Cottrell–Swinden (BCS) Finite-Grain Pileup**: For $N_{\rm half}$ positive dislocations on $(0,a]$ (locked at $+a=L/2$) and $N_{\rm half}$ negative mirror dislocations on $[-a,0)$ (locked at $-a$), equilibrium is
$$\sum_{j\neq k}\frac{A_{\rm eff}}{x_k-x_j} - \sum_{j=1}^{N_{\rm half}}\frac{A_{\rm eff}}{x_k+x_j} + \tau_{\rm eff} = 0, \qquad k=1,\dots,N_{\rm half}-1,$$
with continuum limit $\tau_{\rm eff}=\pi N_{\rm half}A_{\rm eff}/a$, bell-shaped slip profile $\Delta d_t(x)=\frac{2(1-\nu)\tau_{\rm eff}}{\mu_{\rm eff}}\sqrt{a^2-x^2}$ (reproducing the zero-at-arrest, peak-at-mid-band profile observed in Alloy 725 Fig. 6A of `PMC466962`), and tip force $\tau_{\rm lead}^{\rm BCS}=(\pi/4)N_{\rm half}\tau_{\rm eff}$.
3. **2D Multi-Plane Finite-Thickness Slip Band**: A bulk slip discontinuity $\Delta d_t\approx 0.5\;\mu\text{m}$ corresponds to $\sim 2000\,b$; on a single plane, $d_{12}\approx 0.013\;\text{nm}\ll b$ is unphysical. Real planar slip bands in $\gamma''$-strengthened Ni alloys span $h_{\rm SB}\approx 40\text{--}80\;\text{nm}$ (`PMC7524752` Fig. 6b). We model $M$ parallel $\{111\}$ planes uniformly spanning $y\in[-h_{\rm SB}/2,+h_{\rm SB}/2]$ with $N_p$ dislocations per plane ($N_{\rm tot}=MN_p$, lead dislocations locked at $x=0$). Because $-\partial_X U_{\rm int}(X,Y)=\tau_{xy}^{\rm edge}(X,Y)b$ derives from the exact pair potential
$$U_{\rm int}(X,Y) = -A_{\rm eff}b\left[\frac{1}{2}\ln(X^2+Y^2) + \frac{Y^2}{X^2+Y^2}\right],$$
we minimize the exact 2D total elastic energy $E=\sum_a \tau_{\rm eff}b\, x_a + \frac{1}{2}\sum_{a\neq b}U_{\rm int}$ using mirror-symmetry folding ($y\to -y$), L-BFGS-B in log-gap coordinates, and exact symmetric Newton polish. We also compute the exact non-singular continuum finite-band integral ($x=L\sin^2\theta$, $\theta\in[0,\pi/2]$, uniform $y\in[-h_{\rm SB}/2,+h_{\rm SB}/2]$) via Gauss–Legendre quadrature.
4. **Hydrogen Elastic Shielding**: Following Sofronis–Birnbaum linear-elastic dilatational shielding around a Cottrell dislocation atmosphere ($E_b^{\rm disl}=27\;\text{kJ/mol}$, directly validated up to $35\%$ strain reduction at $30\;\text{nm}$ by in-situ 3D BCDI in `arXiv:2501.12364`),
$$\mu_{\rm eff}(c_L) = \mu\big(1-\eta_{\rm sh}(c_L)\big), \qquad \eta_{\rm sh}(c_L)=\min\!\left(0.35,\;\frac{\chi_{\rm el}c_{\rm atm}}{1+\chi_{\rm el}c_{\rm atm}}\right), \qquad \chi_{\rm el}=\frac{2(1+\nu)\mu\bar{V}_H^2}{9(1-\nu)RT\Omega_M},$$
with $c_{\rm atm}=0.06\,K_d c_L/(1+K_d c_L)$ and $\Omega_M=6.59\times 10^{-6}\;\text{m}^3/\text{mol}$. At fixed $(\tau_{\rm eff},L)$, elastic shielding packs more dislocations into the same slip band ($N_{\rm eq},\Delta d_t,G_{\rm II}\propto (1-\eta_{\rm sh})^{-1}$) while leaving far-field $K_{\rm II}=\tau_{\rm eff}\sqrt{2\pi L}$ invariant.

### 1.2 Coupled 2D Transient Drift-Diffusion + Oriani Trapping PDE (`h_transport_2d.py`)

Around the arrested slip-band head $(0,0)$, lattice H site occupancy $\theta_L(\mathbf{r},t)=c_L/N_L$ and Oriani-equilibrated trap occupancies obey total mass conservation:
$$\frac{\partial}{\partial t}\left[\theta_L + \sum_\alpha \frac{n_{T,\alpha}(\mathbf{r},t)\,K_\alpha\theta_L}{1+K_\alpha\theta_L}\right] = \nabla\cdot\Big[D_L\big(\nabla\theta_L - \theta_L\nabla\psi(\mathbf{r},t)\big)\Big], \qquad \psi(\mathbf{r},t) = \frac{\sigma_h(\mathbf{r},t)\,\bar{V}_H}{RT},$$
where $K_\alpha=\exp(E_{b,\alpha}/RT)$. The PDE is discretized on a symmetric $\sinh$-stretched 2D finite-volume grid resolving $\Delta x_{\min}\sim 16\text{--}26\;\text{nm}$ near $(0,0)$ out to far-field Dirichlet boundary $R_{\rm dom}=8\;\mu\text{m}$ ($\theta_L=\theta_{L,0}e^{\psi_{\rm bc}}$) using the **Scharfetter–Gummel Bernoulli flux** $J_{i+1/2}=-(D_L/h)[B(\Delta\psi)\theta_{i+1}-B(-\Delta\psi)\theta_i]$, $B(z)=z/(e^z-1)$, integrated implicitly via Backward-Euler + Newton–Raphson. This guarantees an $M$-matrix (strict positivity at arbitrary Péclet number) and exact preservation of the Boltzmann steady state $\theta_L^\infty(\mathbf{r})=\theta_{L,0}e^{\psi(\mathbf{r})}$ to machine precision ($<8\times 10^{-14}$). The continuum pileup hydrostatic field uses physical half-band core regularization $r_c = 0.5\,h_{\rm SB}=30\;\text{nm}$ and smooth Prandtl plastic saturation $\sigma_h=4.5\;\text{GPa}\,\tanh(\sigma_{h,\rm raw}/4.5\;\text{GPa})$, probed by bilinear interpolation at $(-h_{\rm SB},-h_{\rm SB})=(-60,-60)\;\text{nm}$.

We explicitly distinguish two kinetic equilibration metrics returned by `h_transport_2d.py`:
- **Equilibration ratio** $c_L^{\rm tip}/c_{L,\rm eq}^{\rm tip} = c_L^{\rm tip}/(c_{L,0}e^\psi)$, which has an un-enriched baseline floor $e^{-\psi}\approx 0.159$ at $t=0$ (for $\sigma_h=2.29\;\text{GPa}$);
- **Normalized drift-enrichment progress**
$$f_{\rm eq} \equiv \frac{c_L^{\rm tip}/c_{L,0} - 1}{e^\psi - 1} \in [0, 1],$$
which satisfies $f_{\rm eq}=0$ at zero drift ($c_L^{\rm tip}=c_{L,0}$) and $f_{\rm eq}=1$ at exact Boltzmann steady state ($c_L^{\rm tip}=c_{L,0}e^\psi$). The PDE-computed $f_{\rm eq}$ (`0.4409` Alloy 725 uniform matrix, `0.5654` Alloy 725 PDZ fast conduit, `0.8608` pure Ni) is passed directly into `competition_model.py` and `benchmarks.py` with no intermediate empirical approximation.

### 1.3 Unified Three-Mode Competition & Four Dimensionless Control Numbers (`competition_model.py`)

Given bulk/near-surface total H concentration $c_{\rm tot}$, Oriani partitioning with matrix $\gamma''$ precipitate traps ($N_T^{\gamma''}, E_b^{\gamma''}$) yields the mobile lattice concentration $c_L$ exactly via $c_{\rm tot}=c_L + N_T^{\gamma''}K_{\gamma''}c_L/(1+K_{\gamma''}c_L)$. Along an incremental uniaxial strain path $\varepsilon\in(0,\varepsilon_{\max}]$ with true flow stress $\sigma_{\rm app}(\varepsilon)=\sigma_y+K_h\varepsilon_p^{n_h}$ (for $\varepsilon>\sigma_y/E$), the slip-band displacement grows as $\Delta d_t(\varepsilon_p)=\min\big(\pi(1-\nu)\tau_{\rm eff}L/\mu_{\rm eff},\;\lambda_{\rm SB}L\varepsilon_p\big)$ with $\tau_{\rm eff}=\max(0,m\sigma_{\rm app}-\tau_f)$. In $\gamma''$-strengthened alloys (`PMC466962`, `PMC7524752`), $\tau_f=\tau_f^{\rm PDZ}\ll\tau_f^{\rm int}$ along CTB channels when $c_L>2\;\text{appm}$ suppresses cross-slip hardening; in H-free conditions ($c_L\le 2\;\text{appm}$), Argon–East cross-slip hardening shifts slip to grain interiors ($\tau_f=\tau_f^{\rm int}$).

The three initiation ratios evolved at every strain step are:
1. **Mode IG-Slip**: Using our converged 2D multi-plane pileup factors at $x=-h_{\rm SB}$ ($\mathcal{C}_{s1}=1.21$, $\mathcal{C}_{sh}=0.437$),
$$\sigma_1^{\rm pileup} = \min\!\left(\mathcal{C}_{s1}\sqrt{\frac{\mu_{\rm eff}\tau_{\rm eff}\Delta d_t}{\pi(1-\nu)h_{\rm SB}}},\;\mathcal{C}_{s1}\tau_{\rm trans}\right), \qquad R_{\rm IGS}(\varepsilon) = \frac{\sigma_1^{\rm pileup} + \sigma_{\rm app}\sin^2\phi}{\sigma_c^{\rm GB}(\theta_{\rm tip})},$$
where $\sigma_c^{\rm GB}(\theta)=\sigma_{c,0}^{\rm GB}(1-\chi_{\rm HEDE}\theta)$ and $\theta_{\rm tip}=K_{\rm GB}c_L^{\rm tip}/(1+K_{\rm GB}c_L^{\rm tip})$ with kinetically modulated drift $c_L^{\rm tip}=c_L[1+f_{\rm eq}(e^{\sigma_h^{\rm tip}\bar{V}_H/(RT)}-1)]$ ($f_{\rm eq}$ directly from the 2D PDE).
2. **Mode TG-Slip**: Inside the slip band ($\gamma_p=\Delta d_t/h_{\rm SB}$), coupled HESIV strain-induced vacancy nucleation (Saada $\tau/\mu$ scaling + H vacancy stabilization $E_f^v=E_{f,0}^v-n_{\rm vH}\theta_{\rm SB}E_b^{\rm vH}$) and Rice–Tracey/Gurson void growth $\frac{df}{d\gamma_p}=g_{\rm nuc}(\theta_{\rm SB})+\frac{3}{2}f\sinh(\frac{3}{2}T)$ yield the exact analytical critical band shear strain for ligament coalescence $f(\gamma_p^{\rm crit})=f_c(\theta_{\rm SB})$:
$$\gamma_p^{\rm crit} = \frac{1}{\frac{3}{2}\sinh(\frac{3}{2}T)}\ln\!\left(1 + \frac{f_c(\theta_{\rm SB})\cdot\frac{3}{2}\sinh(\frac{3}{2}T)}{g_{\rm nuc}(\theta_{\rm SB})}\right), \qquad R_{\rm TGS}(\varepsilon) = \frac{\Delta d_t(\varepsilon)}{h_{\rm SB}\,\gamma_p^{\rm crit}}.$$
3. **Mode IG-NoSlip**: At a preexisting stress concentrator (cuboidal carbide, inclusion, triple junction, or surface flaw of half-size $a_{\rm flaw}$ and SGP-blunted root radius $\rho_{\rm eff}$, $K_t=1+2\sqrt{a_{\rm flaw}/\rho_{\rm eff}}$), using the exact same PDE-computed $f_{\rm eq}$ (with no artificial flaw multiplier),
$$R_{\rm NS}(\varepsilon) = \frac{K_t\,\sigma_{\rm app}(\varepsilon)\sin^2\phi}{\sigma_c^{\rm GB}(\theta_{\rm flaw})}, \qquad \sigma_h^{\rm flaw} = \min\!\big(2.5\;\text{GPa},\;1.8\,\sigma_{\rm app}\sin\phi\big).$$

The first mode to cross $1.0$ defines $\varepsilon_{\rm init}=\min(\varepsilon_{\rm IGS},\varepsilon_{\rm TGS},\varepsilon_{\rm NS})$ and the winning initiation mechanism. Evaluating slip competition at the earliest slip-initiation strain $\varepsilon_{\rm slip}=\min(\varepsilon_{\rm IGS},\,\varepsilon_{\rm TGS},\,\varepsilon_{\max})$ defines four explicit, continuous dimensionless control numbers:
$$\Pi_{\rm trans} = \frac{\mathcal{C}_{s1}\tau_{\rm trans}}{\sigma_c^{\rm GB}(\theta_{\rm tip})-\sigma_{nn}^{\rm app}}, \qquad \Pi_{\rm IG/TG} = \frac{\Delta d_t^{\rm TG}}{\Delta d_t^{\rm IG}} = \frac{\mathcal{C}_{s1}^2\mu_{\rm eff}\tau_{\rm eff}\gamma_p^{\rm crit}}{\pi(1-\nu)(\sigma_c^{\rm GB}(\theta_{\rm tip})-\sigma_{nn}^{\rm app})^2},$$
$$\Pi_{\rm slip/HEDE} \equiv R_{\rm NS}(\varepsilon_{\rm slip}), \qquad \Pi_{\rm diff} = \frac{D_{\rm app}t_{\rm load}}{r_{\rm lobe}^2\,\exp(\sigma_h^{\rm tip}\bar{V}_H/(RT))}.$$
Notice that: (i) **$h_{\rm SB}$ cancels out of $\Pi_{\rm IG/TG}$ to leading order**, (ii) $\Pi_{\rm slip/HEDE}=R_{\rm NS}(\varepsilon_{\rm slip})$ is **strictly continuous and monotonic** across all crossing and non-crossing regimes with an exact phase boundary at $\Pi_{\rm slip/HEDE}=1$ ($\Pi_{\rm slip/HEDE}>1 \iff \varepsilon_{\rm NS}<\varepsilon_{\rm slip} \iff \text{IG-NoSlip}$ wins before both slip modes), and (iii) in $(\Pi_{\rm IG/TG},\Pi_{\rm slip/HEDE})$ space (for $\Pi_{\rm trans}>1$), the three modes partition orthogonally around the triple point $(1,1)$.

---

## 2. Transparent Parameter Provenance (Mechanistically Calibrated Without Fitting Mode Transitions)

### Part A — Independently Measured / DFT-Published Physical Parameters (Unified GB & HESIV Laws)
| Parameter | Alloy 725 | Pure Ni | Alloy 718 / 945X | Independent Source / Physical Basis |
| :--- | :---: | :---: | :---: | :--- |
| $E,\;\mu,\;\nu$ | $204,\;78\;\text{GPa},\;0.31$ | $209,\;80\;\text{GPa},\;0.30$ | $205,\;79\;\text{GPa},\;0.30$ | UNS N07725/718 standard; Ni cubic Reuss avg (`arXiv:2606.12238` Table II) |
| $d_g$ | $105\;\mu\text{m}$ | $101\;\mu\text{m}$ | $80\;\mu\text{m}$ | `PMC6107512` (same 725 bar: $90\text{--}125\;\mu\text{m}$); `arXiv:2512.02979` ($101\pm 7\;\mu\text{m}$) |
| $\sigma_y,\;K_h,\;n_h$ | $950,\;850\;\text{MPa},\;0.45$ | $80,\;520\;\text{MPa},\;0.42$ | $1178,\;700\;\text{MPa},\;0.40$ | UNS N07725; `arXiv:2512.02979` Fig. 4; `PMC7524752` ($1178\pm 11\;\text{MPa}$) |
| $h_{\rm SB}$ | $60\;\text{nm}$ ($40\text{--}80$) | $200\to 60\;\text{nm}$ (H-planar) | $40\;\text{nm}$ | `PMC7524752` Fig. 6b ($40\;\text{nm}$ $\gamma''$-PDZ); `PMC11117190` Sec. 2.3.2.4 (Ni H-planarity) |
| $D_{\rm app},\;D_{\rm lat}$ (300 K) | $1.61\times 10^{-15},\;1.54\times 10^{-14}\;\text{m}^2/\text{s}$ | $1.54\times 10^{-14}\;\text{m}^2/\text{s}$ | $1.61\times 10^{-15},\;1.54\times 10^{-14}$ | `PMC466962` ($5.8\;\mu\text{m}^2/\text{h}$); `PMC11117190` Table 4 ($D_0=7.43\times 10^{-7}, H_D=44.1\;\text{kJ/mol}$) |
| $N_T^{\gamma''},\;E_b^{\gamma''}$ | $3000\;\text{appm},\;25.0\;\text{kJ/mol}$ | $0,\;0$ | $4500\;\text{appm},\;25.0\;\text{kJ/mol}$ | `PMC11117190` Table 3 ($\gamma''$: $23.15\text{--}27.01\;\text{kJ/mol}$); $f_{\gamma''}\sim 12\text{--}18\%$ |
| $E_b^{\rm GB},\;E_b^{\Sigma 3}$ | $0.210,\;0.020\;\text{eV}$ | $0.215,\;0.020\;\text{eV}$ | $0.210,\;0.020\;\text{eV}$ | **Unified:** `PMC11117190` Table 3 ($20.26\;\text{kJ/mol}$); `arXiv:2512.02979` Fig. 12b ($\Sigma 3=-0.02\;\text{eV}$) |
| $\sigma_{c,0}^{\rm GB},\;\sigma_{c,0}^{\Sigma 3},\;\chi_{\rm HEDE}$ | **$15.5,\;21.6\;\text{GPa},\;0.50$** | **$15.5,\;21.6\;\text{GPa},\;0.50$** | **$15.5,\;21.6\;\text{GPa},\;0.50$** | **Strictly unified across all 3 alloys:** Ni DFT $W_{\rm sep}^0\approx 3.5\text{--}4.0\;\text{J/m}^2$ (`2512.02979` Fig. 12a); $50\%$ Ni slow-fracture limit (`2606.12238`) |
| $g_{\rm nuc,0},\;E_{f,0}^v,\;E_b^{\rm vH},\;n_{\rm vH},\;f_{c,0}\to f_{c,H}$ | **$3\times 10^{-6},\;1.40,\;0.26,\;3.0,\;0.15\to 0.035$** | **Identical** | **Identical** | **Strictly unified across all 3 alloys:** Saito L-TDS (`PMC11117190` Sec. 2.3.2.3) + shear-band coalescence (Sec. 2.3.6.4) |
| $\eta_{\rm sh,\max}$ | $0.35$ | $0.35$ | $0.35$ | `arXiv:2501.12364` (in-situ 3D BCDI single-dislocation H elastic shielding up to $35\%$) |

### Part B — Explicitly Disclosed Mesoscale Closure & Ensemble Parameters
To keep the provenance audit completely transparent, all mesoscale closure and polycrystal ensemble parameters not directly measured site-by-site are listed here (and tested by sensitivity sweeps in Section 5):
- **Band plastic shear concentration $\lambda_{\rm SB}$ (`slip_conc_factor`)**: `0.14` for planar-slip $\gamma''$-strengthened Alloy 725 and Alloy 718/945X ($\Delta d_t\sim 0.4\text{--}0.5\;\mu\text{m}$ at $\varepsilon_p\sim 0.08, L\sim 45\;\mu\text{m}$), `0.025` for wavy/higher-SFE pure Ni (`d_g=101 um`, $\varepsilon_f\sim 0.3\text{--}0.6$).
- **Slip-transmission stress barriers $\tau_{\rm trans}$**: `11.0 GPa` (thin twin lamella, $44\%$ of Alloy 725 obstacles per `PMC466962` Fig. S2), `7.5 GPa` (general HAGB, $36\%$), `2.2 GPa` (unobstructed/easy-transmission boundary, $20\%$); `7.0 / 6.5 GPa` in Pure Ni.
- **Microflaw/inclusion geometry ($a_{\rm flaw}, \rho_{\rm eff}$)**: Deterministic phase-diagram/Table 4.3 comparisons evaluate an upper-tail cuboidal carbide / FIB-mark flaw $a_{\rm flaw}=4.5\;\mu\text{m}$ in Alloy 725 (`3.5 um` in Alloy 718/945X) with SGP-blunted root radius $\rho_{\rm eff}=260\;\text{nm}$ (`PMC466962` reports $\sim 10\;\mu\text{m}$ carbides and $4\text{--}7\;\mu\text{m}$ FIB marks); the Alloy 725 polycrystal MC ensemble draws lognormal $a_{\rm flaw}$ with median $2.5\;\mu\text{m}$ (clipped $0.4\text{--}9.0\;\mu\text{m}$).
- **Alloy 725 ensemble termination & 3D slip geometry**: Terminates at surface crack density $f_{\rm crack,fail}=0.08$ ($\sim 8$ cracks per $100$ GBs in `PMC466962` FOV) or ductility cap $\varepsilon_{\rm cap}=0.14$. Active 3D slip planes are sampled isotropically conditioned on Schmid factor $m\ge 0.32$, returning BOTH $m$ and the exact 2D SEM surface trace inclination $\phi_{\rm slip,2D}=\arctan(|n_z/n_x|)$ (`sample_3d_slip_plane_schmid_and_trace`).
- **Pure Ni ensemble closures**: Uses Quan et al.'s measured baseline GB distribution (`46%` $\Sigma 3$ split `92% CTB / 8% ITB` per Brandon $\Delta\theta=8.66^\circ$, `3%` $\Sigma$-low [$1.6\%$ $\Sigma 5/7/9$, $1.4\%$ $\Sigma 23/29$], `51%` General), unified `15.5 +- 1.5 GPa` clean cohesion for ALL non-CTB boundaries, DFT $E_{\rm seg}$ from `2512.02979` Fig. 12b (`0.020 eV` CTB, `0.105 eV` ITB, `0.230 eV` $\Sigma 5\text{--}9$, `0.220 eV` $\Sigma 23\text{--}29$, `0.215 eV` General), orientation opening projection $f_{\rm geom}=0.18+1.05\sin^2\phi$, necking triaxial boost $(1+0.55\varepsilon_p)$, Prandtl cap $\sigma_h\le 3.2\sigma_{\rm flow}$, and coupled failure criterion $D=(\varepsilon/0.60)^2+f_{\rm IG}/0.14=1$.

---

## 3. Numerical Verification & Convergence Tables (Running One Resolution Beyond Reliance)

### 3.1 Table 1A — Single-Plane EFN Pileup ($N=10\to 400$; relying on $N=200$, verified at $N=400$)
| $N$ | $L_N / L_{\rm EFN}$ | Max Pos. Err vs. Laguerre $L_{N-1}^{(1)}$ | Max Rel. Force Res. | $F_1 / (N\tau_{\rm eff}b)$ | $d_{12}/d_{12}^{\rm asymp}$ | $\sigma_{xy}(-0.05L)/\tau_{\rm cont}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 10 | 0.70296 | $5.15\times 10^{-16}$ | $1.09\times 10^{-14}$ | $1.000000000000$ | 1.00308 | 1.07311 |
| 25 | 0.83368 | $9.89\times 10^{-16}$ | $2.04\times 10^{-15}$ | $1.000000000000$ | 1.00049 | 1.02757 |
| 50 | 0.89384 | $4.94\times 10^{-16}$ | $5.79\times 10^{-15}$ | $1.000000000000$ | 1.00012 | 1.01353 |
| 100 | 0.93257 | $3.30\times 10^{-16}$ | $1.60\times 10^{-14}$ | $1.000000000000$ | 1.00003 | 1.00671 |
| **200** | **0.95730** | **$1.15\times 10^{-15}$** | **$3.08\times 10^{-14}$** | **$1.000000000000$** | **1.00001** | **1.00334** |
| 400 | 0.97302 | $9.89\times 10^{-16}$ | $3.68\times 10^{-14}$ | $1.000000000000$ | 1.00000 | 1.00167 |

### 3.2 Table 1B — Double-Ended BCS Finite-Grain Pileup ($N_{\rm half}=10\to 200$; relying on $100$, verified at $200$)
| $N_{\rm half}$ | Max Rel. Force Res. | $\tau_{\rm lead}/\tau_{\rm lead}^{\rm BCS}$ | Newton Iters |
|---:|---:|---:|---:|
| 10 | $2.90\times 10^{-14}$ | 1.01591 | 7 |
| 25 | $8.25\times 10^{-13}$ | 1.00796 | 7 |
| 50 | $5.85\times 10^{-12}$ | 1.00460 | 7 |
| **100** | **$5.09\times 10^{-11}$** | **1.00262** | 40 |
| 200 | $4.11\times 10^{-10}$ | 1.00147 | 40 |

### 3.3 Table 1C — 2D Multi-Plane Finite-Thickness Slip Band ($h_{\rm SB}/L=0.02$, relying on $M=9,N_p=40$, verified beyond at $N_{\rm tot}=720$ and $900$) & Elastic Shielding Sweep
| Discretization $(M, N_p)$ | $N_{\rm tot}$ | Max Rel. Res. | $L/L_c$ | $\mathcal{C}_{s1}(-h_{\rm SB})$ | $\mathcal{C}_{sh}(-h_{\rm SB})$ | $\mathcal{C}_{s1}(-0.5h_{\rm SB})$ |
|---|---:|---:|---:|---:|---:|---:|
| Continuum Sheet ($n_\theta=120, n_y=24$) | $\infty$ | exact quad | 1.0000 | 0.91775 | 0.30026 | — |
| Continuum Sheet ($n_\theta=400, n_y=80$) | $\infty$ | exact quad | 1.0000 | 0.91775 | 0.30026 | — |
| Discrete 2D $(1, 60)$ | 60 | $5.96\times 10^{-15}$ | 0.9057 | 0.98816 | 0.30853 | 1.45667 |
| Discrete 2D $(3, 40)$ | 120 | $6.22\times 10^{-15}$ | 0.8941 | 1.10414 | 0.39786 | 1.49442 |
| Discrete 2D $(5, 40)$ | 200 | $1.17\times 10^{-14}$ | 0.9107 | 1.16033 | 0.41837 | 1.59065 |
| **Discrete 2D $(9, 40)$** | **360** | **$1.47\times 10^{-14}$** | **0.9135** | **1.21924** | **0.44035** | **1.70326** |
| Discrete 2D $(9, 80)$ | 720 | $7.38\times 10^{-12}$ | 0.9268 | 1.20829 | 0.43660 | 1.68191 |
| Discrete 2D $(15, 60)$ | 900 | $2.88\times 10^{-14}$ | 0.9396 | 1.24051 | 0.44860 | 1.74816 |

Between $(9,40)$ and $(9,80)/(15,60)$, $\mathcal{C}_{s1}(-h_{\rm SB})$ shifts by $-0.90\%/+1.74\%$ and $\mathcal{C}_{sh}(-h_{\rm SB})$ by $-0.85\%/+1.87\%$, confirming both convergence and the physical $+33\%/+47\%$ tilt-wall polygonization enhancement over the uncoupled uniform-sheet continuum limit.
*H Elastic Shielding Sweep* ($\tau_{\rm eff}=350\;\text{MPa}$, $L=45\;\mu\text{m}$): As $\eta_{\rm sh}$ increases $0.00\to 0.10\to 0.20\to 0.35$, equilibrium dislocation count $N_{\rm eq}$ increases $1751\to 1945\to 2189\to 2694$, slip step $\Delta d_t$ rises $0.438\to 0.486\to 0.547\to 0.673\;\mu\text{m}$, and $G_{\rm II}$ increases $153.2\to 170.2\to 191.5\to 235.7\;\text{J/m}^2$ while far-field $K_{\rm II}=5.885\;\text{MPa}\sqrt{\text{m}}$ stays invariant.

### 3.4 Table 2 — 2D Transient Scharfetter–Gummel PDE Convergence (Alloy 725 Low-H, $c_{L,0}=39.4\;\text{appm}$, $t_{\rm load}=2000\;\text{s}$, probe $(-60,-60)\;\text{nm}$)
| Study | Grid $N_g^2$ | $R_{\rm dom}$ ($\mu$m) | $\Delta x_{\min}$ (nm) | $N_t$ | SS Exact Err | $\sigma_h$ (GPa) | $c_L^{\rm tip}$ (appm) | Equil. Ratio $c_L^{\rm tip}/c_{L,\rm eq}^{\rm tip}$ | Normalized $f_{\rm eq}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Spatial | $41^2$ | 8.0 | 49.25 | 50 | $3.73\times 10^{-14}$ | 2.2757 | 132.47 | 0.5422 | 0.4542 |
| Spatial | $61^2$ | 8.0 | 33.07 | 50 | $3.81\times 10^{-14}$ | 2.2694 | 133.03 | 0.5473 | 0.4597 |
| **Spatial** | **$81^2$** | **8.0** | **24.90** | **50** | **$7.88\times 10^{-14}$** | **2.2928** | **131.42** | **0.5306** | **0.4418** |
| Spatial | $101^2$ | 8.0 | 19.96 | 50 | $6.35\times 10^{-14}$ | 2.3152 | 129.90 | 0.5151 | 0.4253 |
| Spatial | $121^2$ | 8.0 | 16.66 | 50 | $4.68\times 10^{-14}$ | 2.3043 | 130.67 | 0.5227 | 0.4334 |
| Domain (matched $\Delta x$) | $61^2$ | 4.0 | 25.84 | 50 | $1.80\times 10^{-14}$ | 2.2962 | 135.32 | 0.5449 | 0.4591 |
| **Domain (matched $\Delta x$)** | **$81^2$** | **8.0** | **24.90** | **50** | **$7.88\times 10^{-14}$** | **2.2928** | **131.42** | **0.5306** | **0.4418** |
| Domain (matched $\Delta x$) | $101^2$ | 12.0 | 21.98 | 50 | $7.42\times 10^{-14}$ | 2.2950 | 131.36 | 0.5294 | 0.4406 |
| Temporal | $81^2$ | 8.0 | 24.90 | 25 | $7.88\times 10^{-14}$ | 2.2928 | 131.79 | 0.5321 | 0.4436 |
| **Temporal** | **$81^2$** | **8.0** | **24.90** | **100** | **$7.88\times 10^{-14}$** | **2.2928** | **131.24** | **0.5299** | **0.4409** |
| Temporal | $81^2$ | 8.0 | 24.90 | 200 | $7.88\times 10^{-14}$ | 2.2928 | 131.14 | 0.5295 | 0.4405 |

Spatial refinement from $81^2$ to $121^2$ changes $c_L^{\rm tip}$ by **$0.57\%$** ($f_{\rm eq}$ by $1.9\%$); temporal refinement from $N_t=100$ to $200$ changes $c_L^{\rm tip}$ by **$0.07\%$** ($f_{\rm eq}$ by $0.10\%$); matched-$\Delta x_{\min}$ domain expansion from $R_{\rm dom}=8\to 12\;\mu\text{m}$ changes $c_L^{\rm tip}$ by **$0.05\%$**, `equil_ratio` by **$0.23\%$**, and $f_{\rm eq}$ by **$0.28\%$**; and exact Boltzmann steady state is preserved to $<8\times 10^{-14}$.
- *Nonlinear Oriani Trap + Trap-Free $60\;\text{nm}$ CTB PDZ Conduit Run* ($D_{\rm lat}=1.54\times 10^{-14}\;\text{m}^2/\text{s}$, matrix $\gamma''$ traps $3000\;\text{appm}$ at $25\;\text{kJ/mol}$ absent inside PDZ + dynamic dislocation traps up to $500\;\text{appm}$ at $27\;\text{kJ/mol}$): boosts $c_L^{\rm tip}$ from $131.24\to\mathbf{157.16\;\text{appm}}$ (`equil_ratio` $=0.6345$, **$f_{\rm eq}=0.5654$**, steady-state error $4.33\times 10^{-14}$).
- *Pure Ni 2D PDE Run* ($D_{\rm lat}=1.54\times 10^{-14}\;\text{m}^2/\text{s}$, $t_{\rm load}=2000\;\text{s}$, $R_{\rm dom}=12\;\mu\text{m}$, Prandtl cap $1.4\;\text{GPa}$, probe $\sigma_h=1.069\;\text{GPa}$): gives $c_L^{\rm tip}=494.28\;\text{appm}$ from $228\;\text{appm}$ (`equil_ratio` $=0.9198$, **$f_{\rm eq}=0.8608$**, steady-state error $3.86\times 10^{-14}$), piped directly into Benchmark 2.
- *Strain-Rate Kinetic Crossover* ($\dot\varepsilon=4\times 10^{-6}\to 4\times 10^{-1}\;\text{s}^{-1}$, Fig. 1c): `equil_ratio` drops $0.8013\to 0.5299\to 0.3353\to 0.2480\to 0.2165\to 0.1679$ while normalized **$f_{\rm eq}$ drops cleanly to zero** from $0.7637$ ($\Pi_{\rm diff}=356$) $\to 0.4409$ ($4\times 10^{-5}\;\text{s}^{-1}$, $\Pi_{\rm diff}=35.6$) $\to 0.2095$ ($\Pi_{\rm diff}=3.56$) $\to 0.1058$ ($\Pi_{\rm diff}=0.356$) $\to 0.0683$ ($\Pi_{\rm diff}=0.036$) $\to \mathbf{0.0105}$ ($0.4\;\text{s}^{-1}$, $\Pi_{\rm diff}=0.0036$, $c_L^{\rm tip}/c_{L,0}=1.056$).

![Exact 2D pileup hydrostatic field and transient drift-diffusion kinetics](fig1_pileup_and_transport.png)

### 3.5 Table 3 — Polycrystal Monte Carlo Ensemble Convergence ($N_{\rm MC}=2000\to 80000$; relying on $40000$, verified at $80000$)
| $N_{\rm MC}$ | Alloy 725 High-H: IG-Slip | Alloy 725 High-H: NoSlip | Alloy 725 High-H: $\phi_{2\rm D}>60^\circ$ | Pure Ni 8.18 wppm: $A_{\rm IG}$ | Pure Ni 8.18 wppm: $\Sigma 3$ | Pure Ni 8.18 wppm: General |
|---:|---:|---:|---:|---:|---:|---:|
| 2,000 | 52.76% | 46.01% | 65.64% | 31.93% | 1.10% | 94.51% |
| 10,000 | 53.77% | 45.61% | 67.12% | 30.76% | 0.00% | 94.20% |
| **40,000** | **54.87%** | **44.79%** | **65.74%** | **31.46%** | **0.17%** | **93.81%** |
| 80,000 | 55.08% | 44.41% | 66.94% | 31.31% | 0.06% | 92.88% |

All ensemble fractions agree within $\le 1.2$ percentage points between $N_{\rm MC}=40{,}000$ and $80{,}000$.

---

## 4. Quantitative Validation Against Independent Experimental Benchmarks

### 4.1 Benchmark 1: Alloy 725 Four-Level H Dataset (`PMC466962`) & Lu & Wang Micropillar Cutoff
Using mid-test near-surface concentrations (arithmetic mean of as-charged and post-4h-test peaks from `PMC466962`: $5,\;1451,\;2824,\;3972\;\text{appm}$), Table 2's observed slipping-GB fractions ($0.25,\;0.392,\;0.276$), and the 2D PDE-coupled $f_{\rm eq}=0.4409$ ($N_{\rm MC}=40{,}000$):

| Sample (`PMC466962`) | $c_{\rm tot}$ / $c_L$ (appm) | Crack Prob. / GB | Mode IG-Slip | Mode TG-Slip | Mode IG-NoSlip | $\langle\Delta d_t^*\rangle$ ($\mu$m) | Twin-Lamella / Unobstructed | $\phi_{2\rm D}>60^\circ$ (Model / Exp) | Binomial $P$ (Model / Exp) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| H-free ($<0.04$) | 5 / 0.07 | **0.20%** (0 obs.) | 17.9% | 44.9% | 37.2% | 0.62 | 100% / 0.0% | — | — |
| Low ($0.85$) | 1451 / 39.4 | 8.01% | **83.3%** | **12.7%** | **4.0%** (0% obs.) | **0.39** (IQR 0.32–0.46) | **74.4% / 0.0%** | **44.6% / ~20%** | **0.0004 / 0.001** |
| Medium ($1.75$) | 2824 / 260.6 | 8.23% | **79.0%** | **1.4%** | **19.6%** | **0.29** (IQR 0.24–0.33) | **61.4% / 0.0%** | **52.3% / ~20%** | **0.011 / 0.0006** |
| High ($2.08$) | 3972 / 1089.4 | 8.12% | **54.9%** | **0.3%** | **44.8%** (maj. obs.) | **0.25** (IQR 0.21–0.28) | **58.1% / 0.0%** | **65.7% / 55%** | **0.112 / 0.15** |

Two quantitative discrepancies are retained and diagnosed transparently (rather than hidden by ad-hoc adjustments):
1. **Minor Low-H TG-Slip share (`12.7%`, explicitly shown in Fig. 3a)**: At Low H ($\varepsilon_{\rm end}=8.9\%$), the longest, highest-Schmid slipping bands in the unified HESIV law reach $\gamma_p^{\rm crit}$ slightly before obstacle decohesion, whereas `PMC466962` observed $0\%$ intragranular initiation at Low H. Given the small number of Low-H surface cracks in `PMC466962`'s FOV ($\sim 5\text{--}10$ events, for which a $12.7\%$ rate yields $P(0)=0.26\text{--}0.51$), this is statistically compatible with finite-FOV sampling and/or a modestly lower vacancy-production efficiency $g_{\rm nuc,0}$ in single planar CTB channels than the uniform Saito L-TDS value.
2. **Unbiased 3D$\to$2D slip-trace inclination offset (`44.6% -> 52.3% -> 65.7%` vs. `~20% -> ~20% -> 55%`, Fig. 3b)**: Sampling 3D isotropic slip planes conditioned solely on $m\ge 0.32$ reproduces the monotonic $+21.2\;\text{pp}$ shift toward Mode-I orientation with increasing H, while sitting $\sim 10\text{--}25\;\text{pp}$ higher at Low/Med H because projecting dipping 3D slip planes ($n_x\approx 0$) onto an arbitrary $xz$ SEM face inflates apparent 2D trace angles ($P(\phi_{2\rm D}>60^\circ)=42.1\%$ even though only $9.6\%$ of those planes have 3D inclination $\arcsin(n_z)>60^\circ$). In 2D DIC (`PMC466962`), however, dipping slip planes with $\phi_{2\rm D}\to 90^\circ$ have vanishing **in-plane** tangential slip $|\mathbf{s}\cdot\mathbf{t}|\to 0$ (their Burgers vector plunges out of the free surface), selectively biasing DIC-detected slipping traces toward $|\mathbf{s}\cdot\mathbf{t}|\gtrsim 0.6$ ($P(\phi_{2\rm D}>60^\circ)\approx 25\text{--}30\%$).

*Lu & Wang Micropillar Cutoff* (High-H Alloy 725, $L\le D$, clean pillar without bulk carbides, Fig. 3c): Predicted crack probability per GB is **$0.000\%$** for ALL $D=1,\;2,\;3,\;4,\;5\;\mu\text{m}$, jumping to $0.54\%$ at $D=7.5\;\mu\text{m}$, $2.78\%$ at $D=10\;\mu\text{m}$, and $8.05\%$ at $D\ge 15\;\mu\text{m}$ — quantitatively explaining Lu & Wang's zero-crack cutoff for $D<5\;\mu\text{m}$ (cited in `PMC466962` Discussion).

![Alloy 725 4-level H validation and Lu & Wang micropillar cutoff](fig3_alloy725_and_micropillar.png)

### 4.2 Benchmark 2: Pure Ni ($4\text{--}14.5\;\text{wppm}$ H, `arXiv:2512.02979`, Unified $15.5\;\text{GPa}$ Cohesion)
With zero $\gamma''$ traps ($c_L=c_{\rm tot}$), 2D PDE-coupled $f_{\rm eq}=0.8608$, Quan et al.'s baseline GB distribution ($46\%$ $\Sigma 3$, $3\%$ $\Sigma$-low, $51\%$ General), and the **strictly unified** $\sigma_{c,0}^{\rm GB}=15.5\pm 1.5\;\text{GPa}$ across all non-CTB boundaries ($N_{\rm MC}=40{,}000$, Fig. 4):

| Condition (`2512.02979`) | $\varepsilon_f$ (Model / Fig. 4) | $A_{\rm IG}$ (Model init. / Fig. 5a surf.) | $\Sigma 3$ (Base 46%) | $\Sigma$-low (Base 3%; $\Sigma 5\text{--}9$ / $\Sigma 23\text{--}29$) | General (Base 51%) | $\phi_{2\rm D}\ge 70^\circ$ |
|---|---:|---:|---:|---:|---:|---:|
| Uncharged (0 mobile) | 0.600 / 0.67 | **0.02% / 0%** | — | — | — | — |
| 3.45 wppm (201 appm) | 0.546 / 0.45 | **17.4% / 25%** | **0.00%** | **6.4%** (4.0% / 2.4%) | **93.6%** | **76.1%** |
| 3.91 wppm (228 appm) | 0.540 / 0.55 | **19.3% / 12%** | **0.00%** | **6.4%** (4.0% / 2.4%) | **93.6%** | **75.7%** |
| 8.18 wppm (476 appm) | 0.497 / 0.40 | **31.5% / 58%** | **0.17%** | **6.0%** (3.7% / 2.3%) | **93.8%** | **72.0%** |
| 14.47 wppm (843 appm) | 0.461 / 0.31 | **41.5% / 65%** | **0.26%** | **6.0%** (3.6% / 2.5%) | **93.7%** | **69.0%** |

Without circular per-$\Sigma$ cohesion fitting, the unified non-CTB model cleanly captures: (i) zero uncharged IG cracking and monotonic rise of $A_{\rm IG}$ across $3.45\text{--}14.47\;\text{wppm}$ (noting the expected $\sim 20\text{--}25\%$ gap at $8\text{--}14.5\;\text{wppm}$ between single-GB initiation share and post-mortem fracture-surface $A_{\rm IG}$, where multi-GB crack propagation links adjacent weakened GBs), (ii) extreme resistance of $\Sigma 3$ ($0.0\text{--}0.26\%$ vs. $46\%$ baseline; obs. $8\%$ overall in `2512.02979` Sec. 3.3), and (iii) strong $70^\circ\text{--}90^\circ$ trace alignment ($69\text{--}76\%$). Equally importantly, comparing Benchmark 1 and Benchmark 2 resolves the **$\Sigma 3$ paradox**: coherent $\Sigma 3$ boundaries are intrinsically H-resistant ($E_{\rm seg}=-0.02\;\text{eV}$, $\sigma_{c,0}^{\Sigma 3}=21.6\;\text{GPa}$), and become preferential crack-initiation sites in Alloy 725/945X **only** because V-shaped $\gamma''$ trilayer complexions (`PMC7524752`) carve soft $40\;\text{nm}$ precipitate-denuded slip channels along CTBs. Finally, the fact that uniform $15.5\;\text{GPa}$ non-CTB cohesion predicts $\Sigma$-low cracking near its non-$\Sigma 3$ baseline share ($6.0\text{--}6.4\%$ vs. Quan et al.'s observed $24\%$ concentrated at $\Sigma 23/\Sigma 29$) **diagnoses** that Quan et al.'s $\Sigma 23/\Sigma 29$ enrichment cannot stem from Langmuir–McLean segregation energy alone and requires an intrinsic boundary-specific cohesive reduction $W_{\rm sep}^0$ (or 5-parameter plane vulnerability) at $\Sigma 23/\Sigma 29$ awaiting direct DFT calculation (not present in `2512.02979` Fig. 12a).

![Pure Ni IG crossover and GB character susceptibility vs Quan et al. 2025](fig4_pure_ni_and_718.png)

### 4.3 Benchmark 3: Transgranular Alloy 718 / 945X vs. Intergranular Alloy 725 Contrast (`PMC466962`, `PMC7524752`, `PMC11117190`)
Deterministic incremental strain-race comparison at $L=45\;\mu\text{m}$ with PDE-coupled $f_{\rm eq}=0.4409$ and harmonized upper-tail carbide/FIB flaw $a_{\rm flaw}=4.5\;\mu\text{m}$ in Alloy 725 (vs. $2.5\;\mu\text{m}$ polycrystal median in Table 4.1, which explains why deterministic Med-H crosses into `IG-NoSlip` at this upper-tail flaw while the full polycrystal ensemble in Table 4.1 remains `79.0%` IG-Slip) and $3.5\;\mu\text{m}$ in Alloy 718/945X. We explicitly distinguish `PMC7524752` Alloy 945X ($\sigma_y=1178\pm 11\;\text{MPa}$, parallel $40\;\text{nm}$ $\gamma''$-denuded CTB-flanking DSB cracks, `2%` H-charged failure elongation) from intersecting non-parallel $\{111\}$ DSBs in $\delta$-free peak-aged Alloy 718 ($T=0.85$, Zhang et al. 2016/2017 reviewed in `PMC466962` & `PMC11117190` Sec. 2.3.3.2 & Fig. 22b–c). **Crucially, the primary Alloy 718/945X rows keep Alloy 725's EXACT unified GB cohesive law and EXACT unified HESIV law:**

| Case ($L=45\;\mu\text{m}$, $f_{\rm eq}=0.4409$) | Winner | $\varepsilon_{\rm init}$ | $\Delta d_t^{\rm IG}$ / $\Delta d_t^{\rm TG}$ ($\mu$m) | $\Pi_{\rm trans}$ | $\Pi_{\rm IG/TG}$ | $\Pi_{\rm slip/HEDE}$ |
|---|---|---:|---:|---:|---:|---:|
| Alloy 725 (H-free, 5 appm) | **No-Crack** | — | 0.685 / 0.773 | 0.94 | 1.13 | 0.81 |
| Alloy 725 (Low-H, 1451 appm) | **IG-Slip** | 0.0550 | 0.316 / 0.683 | 1.37 | **2.16** | **0.82** |
| Alloy 725 (Med-H, 2824 appm, $a_{\rm flaw}=4.5\;\mu\text{m}$) | **IG-NoSlip** | 0.0203 | 0.228 / 0.590 | 1.71 | 2.58 | **1.07** |
| Alloy 725 (High-H, 3972 appm, $a_{\rm flaw}=4.5\;\mu\text{m}$) | **IG-NoSlip** | 0.0045 | 0.192 / 0.556 | 1.90 | 2.90 | **1.24** |
| **Alloy 718/945X unified (Low-H, 1500 appm)** | **TG-Slip** | **0.0322** | 0.217 / 0.167 | **1.23** | **0.77** | **0.81** |
| **Alloy 718/945X unified (Med-H, 3000 appm)** | **TG-Slip** | **0.0299** | 0.161 / 0.152 | **1.51** | **0.94** | **0.96** |
| Alloy 718 + GB $\delta$-phase (2500 appm, $\sigma_{c,0}^{\rm GB}=10.5\;\text{GPa}$) | **IG-NoSlip** | 0.0052 | 0.093 / 0.157 | 1.99 | 1.69 | **1.29** |
| *Sensitivity:* Alloy 718 ($10\times$ jog vacancy, $g_{\rm nuc,0}=3\times 10^{-5}$, 1500 appm) | **TG-Slip** | **0.0264** | 0.247 / 0.130 | 1.16 | **0.53** | **0.80** |

Every plotted condition on Fig. 2b satisfies $\Pi_{\rm trans}>1$ ($1.16\text{--}1.99$), and $\Pi_{\rm slip/HEDE}=R_{\rm NS}(\varepsilon_{\rm slip})$ increases strictly monotonically across H-free $\to$ Low $\to$ Med $\to$ High H ($0.81\to 0.82\to 1.07\to 1.24$).

![Alloy 725 regime map and exact dimensionless three-mode phase diagram](fig2_regime_diagrams.png)

---

## 5. Independent Parameter Sensitivity & Uncertainty Analysis (Alloy 725)

| Sensitivity Variant ($N_{\rm MC}=15{,}000$) | Low-H IG-Slip | Low-H NoSlip | Low-H $\langle\Delta d_t^*\rangle$ ($\mu$m) | High-H IG-Slip | High-H NoSlip | High-H $\phi_{2\rm D}>60^\circ$ |
|---|---:|---:|---:|---:|---:|---:|
| **Baseline (PDE uniform $f_{\rm eq}=0.4409$, $N_T=3000$, $\chi=0.50$, $h=60\;\text{nm}$)** | **84.6%** | **3.0%** | **0.394** | **55.4%** | **44.3%** | **64.4%** |
| Coupled PDE PDZ-conduit ($f_{\rm eq}=0.5654$) | 87.0% | 4.0% | 0.378 | 54.3% | 45.4% | 65.3% |
| $N_T^{\gamma''}=2000\;\text{appm}$ | 86.0% | 7.4% | 0.349 | 48.8% | 50.9% | 68.3% |
| $N_T^{\gamma''}=4000\;\text{appm}$ | 81.1% | 1.8% | 0.413 | 72.4% | 26.7% | 54.8% |
| $\chi_{\rm HEDE}=0.45$ | 78.2% | 2.6% | 0.414 | 66.3% | 31.7% | 56.9% |
| $\chi_{\rm HEDE}=0.55$ | 87.8% | 4.4% | 0.372 | 38.6% | 61.4% | 73.0% |
| $h_{\rm SB}=40\;\text{nm}$ | 80.6% | 1.7% | 0.275 | 61.6% | 37.6% | 61.2% |
| $h_{\rm SB}=80\;\text{nm}$ | 83.4% | 5.5% | 0.496 | 51.5% | 48.3% | 66.5% |
| Elastic Shielding OFF ($\eta_{\rm sh}=0$) | 92.5% | 2.7% | 0.312 | 62.1% | 37.9% | 61.4% |
| Elastic Shielding MAX ($\eta_{\rm sh}=0.35$) | 74.6% | 3.3% | 0.437 | 55.3% | 44.3% | 64.5% |

Every variant preserves the monotonic Low$\to$High H shift from overwhelmingly slip-assisted initiation ($75\text{--}93\%$) to major/majority no-slip initiation ($27\text{--}61\%$), confirms that switching between uniform-matrix and PDZ-conduit PDE $f_{\rm eq}$ shifts High-H NoSlip by only $+1.1\;\text{pp}$ ($44.3\%\to 45.4\%$), and demonstrates that **H elastic shielding alone is secondary** ($\Delta\text{NoSlip}\approx 6.4\;\text{pp}$ across $\eta_{\rm sh}\in[0,0.35]$) compared to **$\gamma''$ trap saturation ($N_T^{\gamma''}$) and HEDE strength reduction ($\chi_{\rm HEDE}$)**.

---

## 6. Closest Prior Results, Open Gaps, Weakest Step, and Reproduction

- **Closest Prior Results**: (i) Liu, Jiang & Demkowicz (`PMC466962`, *Sci. Adv.* 2024) experimentally resolved the arrested-slip vs. no-slip transition in Alloy 725 without a quantitative predictive model; (ii) Quan et al. (`arXiv:2512.02979`, Dec 2025) mapped $\Sigma$-dependent IG cracking in pure Ni via static Langmuir–McLean decohesion without dislocation pileups or TG competition; (iii) Bouobda-Moladje et al. (`arXiv:2606.12238`, Jun 2026) formulated a purely elastic KKS HEDE phase-field model of pre-existing crack propagation without dislocations or plasticity; (iv) Yang et al. (`arXiv:2501.12364`, *Adv. Mater.* 2025) measured single-dislocation H shielding in 316 SS without crack initiation; (v) Yu et al. (`PMC11117190`, *Chem. Rev.* 2024) reviewed HELP/HEDE/HESIV models and posed the missing link from localized plasticity to first crack initiation. **What is new here**: a single converged, non-circular mesoscale theory unifying exact 2D multi-plane discrete pileups (revealing $+33\%/+47\%$ tilt-wall polygonization enhancement), 2D transient Scharfetter–Gummel H drift-diffusion directly coupled via normalized $f_{\rm eq}$ (revealing the 2D supply-area Damköhler number $\Pi_{\rm diff}$), $\gamma''$ trap-saturation chemical-potential switching, and strictly continuous four-number three-mode competition validated under one unified GB + HESIV law across Alloy 725, Lu & Wang micropillars, pure Ni, and Alloy 718/945X.
- **What Remains Open**: Extension to BCC ferritic/martensitic steels (screw kink-pair mobility + fast H diffusion), explicit 3D dislocation-line bow-out and dislocation-dragged H advection ($\mathbf{v}_d c_T^{\rm core}$), direct DFT cohesive strengths $W_{\rm sep}^0$ for $\Sigma 23/\Sigma 29$ and 5-parameter GB planes (BLIPs, `PMC6107512`) to quantify Quan et al.'s $\Sigma 23/\Sigma 29$ enrichment, and coupling first microcrack initiation to multi-grain crack propagation and link-up (needed to close the $\sim 20\text{--}25\%$ initiation-vs-fracture-surface $A_{\rm IG}$ gap in high-H pure Ni).
- **Weakest Step**: The exact High-H no-slip crossover fraction in Alloy 725 ($44.8\%$ baseline; $26.7\text{--}61.4\%$ across physical parameter sweeps) depends most sensitively on three microstructural quantities not directly measured site-by-site in `PMC466962` — the effective $\gamma''$ precipitate trap site fraction $N_T^{\gamma''}\in[2000,4000]\;\text{appm}$, the HEDE strength-loss slope $\chi_{\rm HEDE}\in[0.45,0.55]$, and the statistical distribution of preexisting microflaw sharpness $K_t=1+2\sqrt{a_{\rm flaw}/\rho_{\rm eff}}$ — alongside our 2D plane-strain isotropic linear-elastic pileup approximation with fixed standoff $x=-h_{\rm SB}$ and disclosed mesoscale closures ($\lambda_{\rm SB}$, $\tau_{\rm trans}$).
- **Files & Exact Reproduction Command** (~133 s on 2 CPU cores):
  - Files in `submission/PC-003440/`: `pileup_solver.py`, `h_transport_2d.py`, `competition_model.py`, `benchmarks.py`, `run_all.py`, `experimental_data.json`, `results_tables.json`, `fig1_pileup_and_transport.png`–`fig4_pure_ni_and_718.png`, `solution.md`, `result.json`.
  - Command:
    ```bash
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
      python3 submission/PC-003440/run_all.py
    ```
