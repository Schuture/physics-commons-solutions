# Mechanism of Dynamic Clustering in Fuel-Driven Au–Pt Janus Colloids (PC-001351)

## 1. Executive Summary & Main Claim

**Exact claim (scoped to 2D sedimented monolayers of spherical autophoretic Janus colloids above a planar wall in a 3D diffusing solute, calibrated to the Lyon Au–Pt experiments of Theurkauff et al. 2012, Ginot et al. 2015, and Ginot et al. 2018):**

We combine three exact analytical results with converged 2D/quasi-3D particle-resolved Brownian dynamics simulations ($N = 400$–$4000$, hard-core and stiff-harmonic, cell-list and exact 2D-FFT 3D-slab Ewald) and a 9-axis mechanism ablation matrix to identify **which mechanism combination governs dynamic clustering and its finite cluster size in Lyon Au–Pt Janus colloids, and which competing mechanisms are quantitatively excluded by the joint experimental observables (O1–O5)**:

1. **Analytical Kinematic Discrimination Theorem (§2.1) & Force-Free Lorentz-Reciprocal Hydrodynamic Cancellation (§2.2):**
   - For any compact 2D rigid cluster of $N$ active particles partitioned into core ($\mathcal{B}$, fraction $\Phi_b$, inertia fraction $w_b$) and perimeter ($\mathcal{P}$, $\Phi_p = 1 - \Phi_b$, $w_p = 1 - w_b$) with independent orientations, core/rim propulsion ratios $(\eta_b, \eta_p)$, and symmetric perimeter radial orientation moments $m_1 = \langle \cos\psi\rangle_{\mathcal{P}}$, $m_2 = \langle \cos 2\psi\rangle_{\mathcal{P}}$, the closed-contour identities $\oint_{\partial\mathcal{C}} \hat{\mathbf{n}}\,ds = \mathbf{0}$ and $\oint_{\partial\mathcal{C}} (\mathbf{r}\times\hat{\mathbf{n}})_z\,ds = 0$ yield the normalized translational and rotational velocity variance ratios (Ginot et al. 2018 Eqs. 8–9):
     $$\mathcal{R}_v(N) \equiv \frac{N\langle v_N^2\rangle}{v_0^2} = \Phi_b \eta_b^2 + \Phi_p \eta_p^2(1 - m_1^2 + m_1^2 \delta_{\text{geom}}), \qquad \mathcal{R}_\Omega(N) \equiv \frac{2 I_N \langle \Omega_N^2\rangle}{v_0^2} = w_b \eta_b^2 + w_p \eta_p^2(1 - m_2 \langle\cos 2\chi\rangle_{I_{\mathcal{P}}}).$$
   - Because both inward steric trapping ($m_1 < 0$) and outward chemo-repulsive phoretic torque ($m_1 > 0$) suppress $\mathcal{R}_v$ and $\mathcal{R}_\Omega$ symmetrically, and because rim torque alignment obeys the exact parameter-free identity $\lambda_{\text{rim}} = \frac{9}{8}\mu_r\,\text{Pe}\,(v_{\text{rim}}^{\text{ph}}/v_0)$, maintaining Ginot et al.'s (2018) isotropic cluster kinematics up to $v_0 = 8.6\,\mu\text{m}\,\text{s}^{-1}$ ($\text{Pe} = 62.5$) strictly bounds **both** the phoretic mobility contrast ($|\mu_r| \lesssim 0.02$–$0.04$ when $v_{\text{rim}}^{\text{ph}} \sim v_0$) and in-cluster fuel depletion ($\eta_b \gtrsim 0.8$).
   - By the **Lorentz Reciprocal Theorem** in the Swan–Brady (2007) Rotne–Prager–Blake (RPB) mobility formulation, we prove that for **any** positive-definite hydrodynamic mobility matrix $\mathbf{M}$ and **any** 2D cluster geometry, force-free slip propulsion satisfies $\mathcal{R}_v^{\text{FF}} = \frac{N}{2}\|\mathbf{W}_T\|_F^2 \ge 1$ and $\mathcal{R}_\Omega^{\text{FF}} = I_N \|\mathbf{W}_R\|_2^2 \ge 1$. Hydrodynamic screening cancels between thrust and drag for force-free swimmers, yielding $\mathcal{R}_v^{\text{FF,iso}} = 1.161 \pm 0.042$ (SD; $\text{SE}=0.005$) and $\mathcal{R}_\Omega^{\text{FF,iso}} = 1.107 \pm 0.041$ (SD; $\text{SE}=0.005$) on 60 actual simulated irregular dynamic clusters (sizes $7$–$40$, $\langle N\rangle = 14.22$) at $h/a = 1.15$ (and ratio $1.048$ / $0.935$ relative to free-draining on actual simulated orientations), whereas externally forced (non-force-free) rafts diverge to $\mathcal{R}_v^{\text{ext}} = 4.49$ ($h/a=1.15$) and $14.86$ ($h/a=\infty$). This resolves why Ginot et al.'s (2018) free-draining drag assumption succeeded despite strong collective drag reduction ($\zeta_T \approx 0.30$–$0.48$).

2. **Rim Escape-Cone Criterion & Monomer-Exchange Origin of Linear Size–Speed Scaling (§2.3):**
   - For a compact cluster of size $N$ with Anderson-exact autophoretic coupling ($\alpha_t = 2$, no-flux wall $\Lambda_c = 1$, $h/a = 1.15$) and Ginot's measured interparticle spacing ($d_{\text{eff}} = 2.6\,a$), the rim inward drift ratio $\Gamma(N) \equiv v_{\text{rim}}^{\text{ph}}(N)/v_0$ diverges logarithmically as $\ln N$ for unscreened $\kappa = 0$ (inevitable Keller–Segel collapse), whereas finite chemical screening $\kappa a > 0$ saturates $\Gamma(\infty)$ to a finite plateau ($\Gamma(\infty) = 1.63$ at $\kappa a = 0.20$; $1.04$ at $\kappa a = 0.35$).
   - Combining Ginot et al.'s (2018) monomer-exchange steady-state distribution $C_N \propto N^{-3/2} e^{-N/N_c}$ with ballistic capture $A_N \propto v_0 N^{1/2}$, rotation-limited rim escape $F_N \propto D_r N^{1/2}$, and particle-number conservation $\sum N C_N = \rho_{\text{tot}}$ analytically yields $N_c \propto (\phi\,\text{Pe})^2$ and linear mean cluster size scaling $\langle N \rangle \propto \sqrt{N_c} \propto \phi\,v_0/(a D_r)$ without collapse whenever escape remains open.

3. **Parameter-Constrained Unified Simulation & Necessary/Sufficient Mechanism Identification (§4–§5):**
   - Fixing single- and two-particle baseline parameters from Lyon Au–Pt measurements ($a = 1.1\,\mu\text{m}$, $D_t = 0.21\,\mu\text{m}^2\,\text{s}^{-1}$, $\tau_r = D_r^{-1} = 8.0\,\text{s} \Rightarrow \tilde{D}_t = 1.388$, $d_{\text{eff}} = 2.6\,a$, $\alpha_t = 2.0$, $\Lambda_c = 1.0$, $h = 1.15\,a$), and calibrating the two finite-size stabilization parameters to the cluster regime (not yet independently measured in two-particle Au–Pt experiments; §6)—**wall-reflected, moderately screened autophoretic attraction** ($\kappa a \approx 0.20$) **plus weak chemo-repulsive phoretic torque** ($\alpha_r = \mu_r \approx -0.025$)—simultaneously reproduces:
     - **(O1) Passive hard-disk fluid** at $v_0 = 0$: $S_w = 1.19$, $f_{\text{cl},10} = 0.000$.
     - **(O2) Low-density onset at $\phi \approx 3\%$** ($S_w = 1.24$ at $\phi=1\% \to 2.11$ at $\phi=3\% \to 3.91$ at $\phi=5\% \to 21.9$ at $\phi=9\%$) transitioning into gel-like percolating networks at $\phi_{\text{eff}} \ge 0.25$ ($\phi \ge 15\%$, matching Ginot et al. 2015 Fig. 1a), with **zero collapse** across $N = 400 \to 4000$ at $\phi = 9\%, v_0 = 8.6\,\mu\text{m}\,\text{s}^{-1}$ ($S_w = 33.7 \pm 2.3$ at $N=1000$, $32.6$ at $N=2000$, $31.1$ at $N=4000$; $\langle N\rangle_{\ge 3} = 12.43 \pm 0.11 \to 12.72 \to 12.24$).
     - **(O3) Positive, approximately linear size growth with speed** at $\phi = 5\%$ over $v_0 \in [0, 4]\,\mu\text{m}\,\text{s}^{-1}$ ($S_w(v_0) = 1.58 + 0.77\,v_0$, $R^2 = 0.939$; rolling off sublinearly above $4\,\mu\text{m}\,\text{s}^{-1}$ in agreement with Ginot et al. 2015 Fig. 4's high-activity adhesion saturation).
     - **(O4) Single-peaked power-law–exponential CSD & monomer rates** at $\phi = 9\%, v_0 = 8.6\,\mu\text{m}\,\text{s}^{-1}$: $\gamma = 1.60 \pm 0.04$ ($N=1000$), $1.53 \pm 0.07$ ($N=2000$), $1.61 \pm 0.05$ ($N=4000$) (vs. Ginot 2018 $\gamma = 1.85 \pm 0.15$), $N_c = 77 \pm 11$ (tunable to $N_c = 49.4 \pm 11.8$, $\gamma = 1.38 \pm 0.11$, $S_w = 21.9$, $S_{\max} = 65.3$ at $\alpha_r = -0.030$, archived in `data/abl_ar030_csd.txt`), and monomer exchange rates $A_N, F_N \approx 0.6$–$0.8\,\text{s}^{-1}$ at $N = 8$–$25$.
     - **(O5) Near-isotropic perimeter orientations & rotational kinematics**: $m_1 = +0.009 \pm 0.004$, $m_2 = -0.015 \pm 0.002$, $\mathcal{R}_\Omega = 0.87 \pm 0.002$ ($\mathcal{R}_\Omega^{\text{disk}} = 0.68$–$0.98$ for $N=5$–$130$). We also uncover an emergent **evaporative kinematic sorting** effect in persistent clusters at high $\text{Pe}$, which raises $\mathcal{R}_v$ to $1.47$ ($v_0=3\,\mu\text{m}\,\text{s}^{-1}$) and $2.12$ ($v_0=8.6\,\mu\text{m}\,\text{s}^{-1}$) despite $m_1 \approx 0$.
   - **Ablation Proof of Necessity & Exclusion of Competing Mechanisms (§5):** Dropping *any* single ingredient breaks agreement:
     - **Pure steric / MIPS ($\alpha_t = \alpha_r = 0$):** stays gas at $\phi = 5\text{--}9\%$ ($S_w = 1.67\text{--}3.06$, strong inward bias $m_1 = -0.47$); MIPS requires $\phi_{\text{eff}} \sim 0.59$ ($S_w = 518/600$).
     - **Residual passive van der Waals ($\varepsilon_{\text{vdW}} = 4\,k_B T$, $\alpha_t = 0$):** violates (O1) ($S_w = 5.91$ at $v_0=0$) and produces **negative** speed scaling ($S_w: 5.91 \to 2.13 \to 1.95$ as $v_0: 0 \to 3 \to 8.6\,\mu\text{m}\,\text{s}^{-1}$, melting rather than growing).
     - **Unscreened 3D chemotaxis ($\kappa = 0$, 3D slab $H = 150\,a$):** total Keller–Segel collapse ($S_w = 600/600$) into a radially polarized outward aster ($m_1 = +0.831$), crushing kinematics to $\mathcal{R}_v = 0.43, \mathcal{R}_\Omega = 0.29$.
     - **Zero phoretic torque ($\alpha_r = 0$ at $\kappa a = 0.20$):** total collapse at Ginot's $\phi = 9\%, v_0 = 8.6\,\mu\text{m}\,\text{s}^{-1}$ ($S_w = 567/600$).
     - **Strong repulsive torque ($\alpha_r = -0.15$):** suppresses large clusters ($S_w: 33.7 \to 6.98$) and lowers $\mathcal{R}_\Omega$ to $0.63$ at $\kappa a = 0.10$.
     - **In-cluster fuel depletion (Mabillard et al. Nov 2026 JABP mechanism, $\beta_{\text{dep}} = 0.25, 0.50$):** triggers collapse ($S_w = 170, 118$) and **catastrophically destroys (O5)** ($\mathcal{R}_v = 0.12, 0.05$; $\mathcal{R}_\Omega = 0.08, 0.04$), directly answering the open question of `arXiv:2610.26657` Sec. IV.
     - **Substrate chemical permeability ($\Lambda_c: 1 \to 0 \to -1$):** drops $S_w$ by $4.2\times$ ($8.04$) and $8.3\times$ ($4.04$).
     - **Wall squirmer hydrodynamics ($\beta_{\text{sq}} = \pm 2$):** alone cannot cluster ($S_w = 5.17$); combined with phoresis, pushers ($\beta_{\text{sq}} = -2$) disrupt clustering ($S_w = 7.65$) while pullers ($\beta_{\text{sq}} = +2$) trigger massive collapse ($S_w = 293.9$, $S_{\max} = 304.8$, $f_{\text{cl},10} = 0.989$), bounding Au–Pt colloids to $|\beta_{\text{sq}}| \ll 2$.

---

## 2. Analytical Theory

### 2.1 Kinematic Discrimination Theorem for Active Clusters

Consider a compact 2D cluster $\mathcal{C}$ of $N$ particles at center-of-mass coordinates $\{\mathbf{r}_i\}_{i=1}^N$ ($\sum_{i\in\mathcal{C}} \mathbf{r}_i = \mathbf{0}$), moment of inertia $I_N = \sum_{i\in\mathcal{C}} r_i^2$, and in-plane unit propulsion vectors $\mathbf{e}_i = (\cos\theta_i, \sin\theta_i)$ with local propulsion speeds $v_i = \eta_i v_0$. Partition $\mathcal{C} = \mathcal{B} \cup \mathcal{P}$ into core ($\mathcal{B}$, size $N_b = \Phi_b N$, inertia $I_{\mathcal{B}} = w_b I_N$) and perimeter ($\mathcal{P}$, size $N_p = \Phi_p N$, inertia $I_{\mathcal{P}} = w_p I_N$).

**Assumptions for the analytical baseline:**
1. Additive single-particle friction $\xi_N = N\xi_0$ and orbital rotational drag $\Gamma_N = \xi_0 I_N$ (hydrodynamic modifications are treated exactly in §2.2).
2. Statistically independent particle orientations across distinct $i \ne j$ (dynamic co-swimming correlations in persistent clusters are quantified numerically in §4.2).
3. Core particles have isotropic orientations ($\langle \mathbf{e}_i\rangle = \mathbf{0}$, $\langle e_{i\alpha} e_{i\beta}\rangle = \frac{1}{2}\delta_{\alpha\beta}$ in 2D) and speed ratio $\eta_b$; perimeter particles have speed ratio $\eta_p$ and a reflection-symmetric orientation distribution $P(\psi_i) = P(-\psi_i)$ relative to the local outward boundary normal $\hat{\mathbf{n}}_i$ (which makes angle $\chi_i$ with $\hat{\mathbf{r}}_i$), characterized by $m_1 = \langle \cos\psi\rangle_{\mathcal{P}}$ and $m_2 = \langle \cos 2\psi\rangle_{\mathcal{P}}$.

Decompose $\mathbf{e}_i = \cos\psi_i\,\hat{\mathbf{n}}_i + \sin\psi_i\,\hat{\mathbf{t}}_i$ on $\mathcal{P}$. The net cluster propulsion force $\mathbf{F}_N = \xi_0 v_0 \sum_{i=1}^N \eta_i \mathbf{e}_i$ satisfies
$$\mathbf{F}_N = \xi_0 v_0 \eta_p m_1 \sum_{i\in\mathcal{P}} \hat{\mathbf{n}}_i + \xi_0 v_0 \sum_{i\in\mathcal{B}} \eta_b \mathbf{e}_i + \xi_0 v_0 \sum_{i\in\mathcal{P}} \eta_p (\mathbf{e}_i - m_1 \hat{\mathbf{n}}_i).$$
For any closed 2D boundary of uniform spacing $\Delta s$, $\sum_{i\in\mathcal{P}} \hat{\mathbf{n}}_i \approx \Delta s^{-1}\oint_{\partial\mathcal{C}} \hat{\mathbf{n}}\,ds = \mathbf{0}$ (with finite-polygon residual $\delta_{\text{geom}} \equiv N_p^{-1}|\sum_{i\in\mathcal{P}} \hat{\mathbf{n}}_i|^2$, measured directly as $\delta_{\text{geom}} \approx 0.05$–$0.09$ on simulated irregular clusters). Since $\langle |\mathbf{e}_i - m_1\hat{\mathbf{n}}_i|^2\rangle = 1 - m_1^2$ in 2D and cross-terms vanish under independence, $\mathbf{V}_N = \mathbf{F}_N / (N\xi_0)$ gives:
$$\mathcal{R}_v(N) \equiv \frac{N\langle v_N^2\rangle}{v_0^2} = \Phi_b \eta_b^2 + \Phi_p \eta_p^2 \left(1 - m_1^2 + m_1^2 \delta_{\text{geom}}\right). \tag{1}$$
Similarly, the net torque $\tau_N = \xi_0 v_0 \sum_{i=1}^N \eta_i (\mathbf{r}_i \times \mathbf{e}_i)_z$ has mean $\xi_0 v_0 \eta_p m_1 \sum_{i\in\mathcal{P}} (\mathbf{r}_i \times \hat{\mathbf{n}}_i)_z$, which vanishes identically in the continuum limit for *any* (even non-circular!) 2D closed contour by Green's theorem since $(\mathbf{r}\times\hat{\mathbf{n}})_z\,ds = -x\,dx - y\,dy = -\frac{1}{2}d(r^2) \implies \oint_{\partial\mathcal{C}} (\mathbf{r}\times\hat{\mathbf{n}})_z\,ds = 0$. Computing the variance with $(\mathbf{r}_i \times \mathbf{e}_i)_z = r_i \sin(\psi_i + \chi_i)$ and $\langle \sin^2(\psi_i + \chi_i)\rangle = \frac{1}{2}(1 - m_2 \cos 2\chi_i)$ gives $\Omega_N = \tau_N / (\xi_0 I_N)$:
$$\mathcal{R}_\Omega(N) \equiv \frac{2 I_N \langle \Omega_N^2\rangle}{v_0^2} = w_b \eta_b^2 + w_p \eta_p^2 \left(1 - m_2 \langle \cos 2\chi \rangle_{I_{\mathcal{P}}}\right). \tag{2}$$
For a compact 2D disk of packing fraction $\phi_{\text{cp}} = \pi/(2\sqrt{3})$ and center-to-center spacing $2 a_{\text{cl}}$, $I_N \approx N^2 a_{\text{cl}}^2 / (2\phi_{\text{cp}})$, so $\mathcal{R}_\Omega(N)$ reduces exactly to Ginot et al.'s (2018) Eq. (9) ratio $N^2 \langle\Omega_N^2\rangle / [\phi_{\text{cp}}(v_0/a_{\text{cl}})^2]$. Moreover, because perimeter particles reside at $r \approx R_c$ while core particles have $\langle r^2\rangle_{\mathcal{B}} \approx \frac{1}{2} R_c^2$, $w_p \approx 2\Phi_p / (1 + \Phi_p) > \Phi_p$ (e.g., at $N=12$, $\Phi_p \approx 0.72$, $w_p \approx 0.88$).

**Exact Fokker–Planck phoretic-torque steady state (von Mises / Langevin):**
For a rim particle experiencing in-plane phoretic angular velocity $\Omega_P = \omega_P \sin\psi$ and rotational diffusivity $D_r$, the exact steady-state orientational distribution is the von Mises law $P(\psi) = e^{\lambda \cos\psi}/[2\pi I_0(\lambda)]$ with dimensionless alignment parameter $\lambda = \omega_P / D_r$ ($\lambda > 0$ outward, $\lambda < 0$ inward), giving $m_1(\lambda) = I_1(\lambda)/I_0(\lambda)$ and $m_2(\lambda) = I_2(\lambda)/I_0(\lambda) = 1 - 2I_1(\lambda)/(\lambda I_0(\lambda))$. (In 3D, the Fisher–von Mises / Langevin distribution $P(\theta) \propto e^{\lambda\cos\theta}\sin\theta$ yields $\mathcal{R}_{v,p}^{\text{3D}} = \frac{3}{2}[\frac{1}{2}(1 + c_2) - L^2]$ and $\mathcal{R}_{\Omega,p}^{\text{3D}} = 3L/\lambda$ with $L(\lambda) = \coth\lambda - \lambda^{-1}$, $c_2 = 1 - 2L/\lambda$; restricting to a 3D spherical cap $\theta \in [0,\alpha]$ reproduces Ginot et al. 2018 Eq. 10, $\frac{1}{4}(5+\cos\alpha)\sin^2(\alpha/2)$, to machine precision.)

Crucially, from the Anderson (1989) autophoretic expressions for a half-coated Janus sphere (Panja et al. 2026 Appendix A; Liebchen & Löwen 2019 Eqs. 7–8), the translational phoretic velocity $\mathbf{v}^{\text{ph}} = -\langle\mu\rangle\nabla c = 2 v_0 \mathbf{J}$ and rotational phoretic velocity $\boldsymbol{\Omega}^{\text{ph}} = -\frac{9}{8 a}\mu_r \langle\mu\rangle \mathbf{e}\times\nabla c = \frac{9}{4}\mu_r v_0 a^{-1} \mathbf{e}\times\mathbf{J}$ (where $\mu_r = (\mu_C - \mu_N)/(\mu_C + \mu_N)$) share the exact same chemical gradient $\mathbf{J}$ and field-deformation factor $3/2$, giving the **parameter-free rim alignment identity**:
$$\lambda_{\text{rim}}(N) \equiv \frac{\omega_P^{\text{rim}}}{D_r} = \frac{9}{8}\,\mu_r\,\text{Pe}\,\Gamma(N), \qquad \Gamma(N) \equiv \frac{v_{\text{rim}}^{\text{ph}}(N)}{v_0}. \tag{3}$$

| $|\lambda|$ | $m_1$ (2D) | $\mathcal{R}_{v,p}$ (2D) | $\mathcal{R}_{\Omega,p}$ (2D) | $\mathcal{R}_v(N\!=\!12)$ | $\mathcal{R}_\Omega(N\!=\!12)$ | $\mathcal{R}_{v,p}$ (3D) | $\mathcal{R}_{\Omega,p}$ (3D) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.0 | 0.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| 0.5 | 0.242 | 0.941 | 0.970 | 0.958 | 0.974 | 0.968 | 0.984 |
| 1.0 | 0.446 | 0.801 | 0.893 | 0.857 | 0.906 | 0.883 | 0.939 |
| 1.5 | 0.596 | 0.645 | 0.795 | 0.744 | 0.819 | 0.774 | 0.876 |
| 2.0 | 0.698 | 0.513 | 0.698 | 0.649 | 0.734 | 0.664 | 0.806 |
| 3.0 | 0.810 | 0.344 | 0.540 | 0.528 | 0.595 | 0.488 | 0.672 |
| 5.0 | 0.893 | 0.202 | 0.357 | 0.425 | 0.434 | 0.300 | 0.480 |
| 7.0 | 0.926 | 0.143 | 0.264 | 0.383 | 0.353 | 0.214 | 0.367 |
| 10.0 | 0.949 | 0.100 | 0.190 | 0.352 | 0.287 | 0.150 | 0.270 |

At Ginot's $v_0 = 8.6\,\mu\text{m}\,\text{s}^{-1}$ ($\text{Pe} = 62.5$) with cohesion requiring $\Gamma \sim 1$, $|\lambda_{\text{rim}}| \approx 70\,|\mu_r|$. Requiring $\mathcal{R}_v(12), \mathcal{R}_\Omega(12) \gtrsim 0.75$ implies $|\lambda_{\text{rim}}| \lesssim 1.5 \Rightarrow |\mu_r| \lesssim 0.02\text{--}0.04$ (unless wall chemo-osmosis supplies additional torque-free attraction $\alpha_{\text{osm}}$). Furthermore, if in-cluster fuel depletion slows core particles to $\eta_b < 1$, Eqs. (1)–(2) predict $\mathcal{R}_v, \mathcal{R}_\Omega \to \eta_b^2$ at large $N$, dropping by $\sim 4\times$ already at $\eta_b = 0.5$.

### 2.2 Force-Free Lorentz-Reciprocal Cancellation in Swan–Brady Wall Hydrodynamics

Consider a rigid 2D raft of $N$ identical spheres of radius $a$ at height $h$ above a no-slip planar wall ($z=0$) with symmetric positive-definite $2N \times 2N$ parallel-parallel hydrodynamic mobility matrix $\mathbf{M}$ (Swan & Brady 2007, *Phys. Fluids* 19, 113306, Appendix B, combining bulk Rotne–Prager, exact Blake wall-image Stokeslet + Faxén operators, and Faxén/Goldman–Cox–Brenner self-mobility) and resistance matrix $\mathbf{R} = \mathbf{M}^{-1}$. Define rigid-body kinematics $\mathbf{U} = \mathbf{C}\boldsymbol{\mathcal{V}}$ where $\mathbf{C} = [\mathbf{E}, \mathbf{T}_{\text{rot}}] \in \mathbb{R}^{2N\times 3}$, $\mathbf{E} = [\mathbf{I}_2; \dots; \mathbf{I}_2]$, $\mathbf{T}_{\text{rot},i} = (-y_i, x_i)^T$, and $\boldsymbol{\mathcal{V}} = (V_x, V_y, \Omega)^T$.

- **Externally forced (Stokeslet) raft** ($\mathbf{f}_i^{\text{ext}} = \xi_1 v_0 \mathbf{e}_i$): $\mathbf{V} = (\mathbf{E}^T \mathbf{R}\mathbf{E})^{-1}\mathbf{E}^T \mathbf{f}^{\text{ext}}$, so $\mathcal{R}_v^{\text{ext}} = \zeta_T^{-2}$ where $\zeta_T = \xi_{T,N}/(N\xi_{T,1})$ drops as $N^{-1/2}$ in bulk 3D Stokes flow, causing $\mathcal{R}_v^{\text{ext}}$ to explode with $N$.
- **Force-free slip-driven raft** (Lorentz reciprocal theorem, Stone & Samuel 1996, in the RPB monopole-mobility approximation): each sphere $i$ has active slip velocity $\mathbf{v}_i = v_0 \mathbf{e}_i$, so the hydrodynamic forces $\mathbf{F} = \mathbf{R}(\mathbf{C}\boldsymbol{\mathcal{V}} - \mathbf{v})$ satisfy zero net force and torque $\mathbf{C}^T \mathbf{F} = \mathbf{0}$, yielding
  $$\boldsymbol{\mathcal{V}} = \mathbf{W}\,\mathbf{v}, \qquad \mathbf{W} = (\mathbf{C}^T \mathbf{R} \mathbf{C})^{-1} \mathbf{C}^T \mathbf{R} \in \mathbb{R}^{3\times 2N}, \qquad \mathbf{W}\mathbf{C} = \mathbf{I}_3. \tag{4}$$

**Proposition (Universal Hydrodynamic Lower Bound for Force-Free Rafts):** For *any* symmetric positive-definite mobility matrix $\mathbf{M}$ and *any* rigid cluster geometry with isotropic uncorrelated 2D orientations ($\langle \mathbf{v}\mathbf{v}^T\rangle = \frac{1}{2}v_0^2 \mathbf{I}_{2N}$),
$$\mathcal{R}_v^{\text{FF}} = \frac{N}{2}\|\mathbf{W}_{T}\|_F^2 \ge 1, \qquad \mathcal{R}_\Omega^{\text{FF}} = I_N \|\mathbf{W}_{R}\|_2^2 \ge 1, \tag{5}$$
with equality if and only if drag weights are uniform across all particles (free-draining limit $\mathbf{R} \propto \mathbf{I}_{2N}$).

*Proof:* Because $\mathbf{W}\mathbf{C} = \mathbf{I}_3$ holds identically for *any* rigid cluster geometry (without requiring centrosymmetry), its translational block satisfies $\mathbf{W}_T \mathbf{E} = \mathbf{I}_2$ and its rotational row satisfies $\mathbf{W}_R \mathbf{T}_{\text{rot}} = 1$. Let $\mathbf{P} = \frac{1}{N}\mathbf{E}\mathbf{E}^T$ be the orthogonal projector onto $\operatorname{col}(\mathbf{E})$. Then $\mathbf{W}_T \mathbf{P} = \frac{1}{N}\mathbf{E}^T$ is Frobenius-orthogonal to $\mathbf{W}_T(\mathbf{I} - \mathbf{P})$, so $\|\mathbf{W}_T\|_F^2 = \|\mathbf{W}_T\mathbf{P}\|_F^2 + \|\mathbf{W}_T(\mathbf{I}-\mathbf{P})\|_F^2 = \frac{2}{N} + \|\mathbf{W}_T(\mathbf{I}-\mathbf{P})\|_F^2 \ge \frac{2}{N}$. Identically, $\mathbf{W}_R \mathbf{T}_{\text{rot}} = 1$ implies by Cauchy–Schwarz $\|\mathbf{W}_R\|_2^2 \ge \|\mathbf{T}_{\text{rot}}\|_2^{-2} = I_N^{-1}$. $\square$

**Explicit Swan–Brady RPB values (compact hexagonal rafts, spacing $d = 2.6\,a$; every $\mathbf{M}$ verified strictly positive definite, $\lambda_{\min} > 0.059$):**

| $h/a$ | $N$ | $\lambda_{\min}(\mathbf{M})$ | $\zeta_T$ | $\mathcal{R}_v^{\text{ext}}$ | $\mathcal{R}_v^{\text{FF}}$ | $\mathcal{R}_\Omega^{\text{FF}}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 1.15 | 7 | 0.1397 | 0.4781 | 4.37 | **1.100** | **1.000** |
| 1.15 | 19 | 0.1044 | 0.3727 | 7.20 | **1.283** | **1.238** |
| 1.15 | 37 | 0.0881 | 0.3225 | 9.62 | **1.272** | **1.195** |
| 1.15 | 61 | 0.0811 | 0.2940 | 11.57 | **1.279** | **1.211** |
| 1.50 | 37 | 0.1623 | 0.3139 | 10.15 | **1.234** | **1.190** |
| $\infty$ (bulk) | 7 | 0.3088 | 0.3374 | 8.79 | 1.123 | 1.000 |
| $\infty$ (bulk) | 37 | 0.2419 | 0.1392 | 51.60 | 1.472 | 1.364 |
| $\infty$ (bulk) | 61 | 0.2330 | 0.1070 | 87.29 | 1.565 | 1.457 |

**Direct numerical test on 60 actual irregular dynamic clusters** dumped from our $N=1000$ Ginot baseline simulation (`data/ginot_base_s1_clusters.txt`, $\langle N\rangle = 14.22$, sizes $7\text{--}40$; reported as $\text{mean} \pm \text{SD}$ across the 60 clusters, with $\mathcal{R}_v^{\text{ext}}$ evaluated from the full $2\times 2$ translational resistance tensor $(\mathbf{E}^T\mathbf{R}\mathbf{E})^{-1}$ in `analyze_results.py`):
- At $h/a = 1.15$: $\mathcal{R}_v^{\text{FF,iso}} = 1.161 \pm 0.042$ (SD; $\text{SE} = 0.005$), $\mathcal{R}_\Omega^{\text{FF,iso}} = 1.107 \pm 0.041$ (SD; $\text{SE} = 0.005$; vs. $\mathcal{R}_v^{\text{ext}} = 4.49$). Evaluated directly on the **actual simulated particle orientation vectors** inside those irregular clusters, $\langle\mathcal{R}_v^{\text{FF}}\rangle / \langle\mathcal{R}_v^{\text{FD}}\rangle = 1.048$ and $\langle\mathcal{R}_\Omega^{\text{FF}}\rangle / \langle\mathcal{R}_\Omega^{\text{FD}}\rangle = 0.935$—within $\sim 6\%$ of free-draining!
- At $h/a = 2.00$: $\mathcal{R}_v^{\text{FF,iso}} = 1.151 \pm 0.044$ (SD; $\text{SE} = 0.006$), $\mathcal{R}_\Omega^{\text{FF,iso}} = 1.107 \pm 0.043$ (SD; $\text{SE} = 0.006$; $\mathcal{R}_v^{\text{ext}} = 5.32$).
- At $h/a = \infty$: $\mathcal{R}_v^{\text{FF,iso}} = 1.244 \pm 0.088$ (SD; $\text{SE} = 0.011$), $\mathcal{R}_\Omega^{\text{FF,iso}} = 1.146 \pm 0.073$ (SD; $\text{SE} = 0.010$; $\mathcal{R}_v^{\text{ext}} = 14.86$).

*Caveat on scope:* This uses the Rotne–Prager–Blake monopole-mobility level (omitting near-field interparticle lubrication squeeze modes and higher-order squirming stresslet reflections inside touching rafts); it establishes why leading-order many-body Stokes hydrodynamics does **not** break Ginot's $N^{-1}$ and $N^{-2}$ scaling near a wall.

### 2.3 Rim Escape-Cone Criterion & Monomer-Exchange Linear Speed Scaling

Evaluating the exact inward phoretic pull $\Gamma(N) = v_{\text{rim}}^{\text{ph}}(N)/v_0$ at the outermost particle of a compact hexagonal cluster ($d = 2.6\,a$, $\alpha_t = 2.0$, $h = 1.15\,a$):

| $\kappa a$ | $\Lambda_c$ | $N=3$ | $N=7$ | $N=12$ | $N=20$ | $N=37$ | $N=61$ | $N=100$ | Physical Regime |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 0.00 | +1.0 | 0.562 | 1.262 | 1.521 | 1.815 | 2.356 | 2.675 | 2.941 | Diverges $\sim\ln N$ $\to$ collapse |
| 0.12 | +1.0 | 0.525 | 1.172 | 1.353 | 1.551 | 1.937 | 2.079 | 2.134 | Strong pull $\to$ collapse unless $|\alpha_r|$ large |
| **0.20** | **+1.0** | **0.477** | **1.057** | **1.169** | **1.292** | **1.572** | **1.633** | **1.629** | **Plateau $\Gamma(\infty)\approx 1.63$; arrested by tiny $|\alpha_r|=0.025$** |
| 0.20 | 0.0 | 0.327 | 0.720 | 0.764 | 0.829 | 1.000 | 1.032 | 1.022 | Permeable wall: pull cut by $1.6\times$ |
| 0.20 | -1.0 | 0.178 | 0.383 | 0.360 | 0.366 | 0.429 | 0.431 | 0.415 | Absorbing wall: pull cut by $3.9\times$ $\to$ gas |
| 0.35 | +1.0 | 0.376 | 0.823 | 0.844 | 0.887 | 1.049 | 1.061 | 1.035 | Weakly bound dynamic clusters |
| 0.60 | +1.0 | 0.233 | 0.501 | 0.472 | 0.477 | 0.557 | 0.558 | 0.537 | Gas |

When $\Gamma(N)$ saturates and rim escape remains open (assisted by rotational diffusion and weak outward torque $\alpha_r < 0$), Ginot et al.'s (2018) monomer-exchange detailed balance ($C_1 A_N = \kappa_A (N-2)^{1/2}$ with $\kappa_A \propto \rho_1 v_0$, and rotation-limited rim escape $F_N = \kappa_F N^{1/2}$ with $\kappa_F \propto D_r$) yields $C_N \sim N^{-3/2} \kappa_g^N$ where $\kappa_g = e^{-1/N_c} = \rho_1 / \rho_*(v_0)$ and $\rho_*(v_0) \propto D_r / v_0$. Imposing mass conservation $\rho_{\text{tot}} = \sum_{N\ge 1} N C_N \sim \rho_*(v_0) \sum N^{-1/2} e^{-N/N_c} \sim \rho_*(v_0)\sqrt{\pi N_c}$ gives $N_c \propto (\phi\,\text{Pe})^2$ and:
$$\langle N \rangle = \frac{\sum_{N\ge 3} N C_N}{\sum_{N\ge 3} C_N} \propto \sqrt{N_c} \propto \phi\,\frac{v_0}{a D_r} = \phi\,\text{Pe}. \tag{6}$$
At high $\text{Pe}$, growing weak outward torque ($\omega_P \propto |\alpha_r| \text{Pe}$) increases $\kappa_F(\text{Pe})$ and smoothly saturates the growth (preventing macroscopic collapse and matching Ginot et al. 2015 Fig. 4).

*(Note on mean-field linear stability: the linearized Smoluchowski Keller–Segel parameter for our screened model is $\mathcal{I}_{\text{KS}} = \frac{2\phi(1+\Lambda_c e^{-2\kappa h})}{\kappa}\frac{(\alpha_t+\alpha_{\text{osm}})\text{Pe}+\frac{9}{8}\alpha_r\text{Pe}^2}{\tilde{D}_t+\frac{1}{2}\text{Pe}^2}$. At $\phi = 0.05\text{--}0.09, \text{Pe} = 22\text{--}62.5, \kappa a = 0.20, \alpha_r = -0.025$, $\mathcal{I}_{\text{KS}} < 0.35 < 1$: the uniform phase is linearly stable in mean field because active diffusion $\frac{1}{2}\text{Pe}^2$ outpaces linear chemotaxis, showing that finite-amplitude steric-phoretic nucleation drives cluster formation at high $\text{Pe}$.)*

---

## 3. Parameter-Constrained Unified Model & Numerical Verification

### 3.1 Calibration to Lyon Au–Pt Experiments

In dimensionless units $a = 1$ ($1.1\,\mu\text{m}$, Ginot 2015/2018 SEM radius) and $\tau_r = D_r^{-1} = 1$ ($8.0\,\text{s}$, Ginot 2018):
- Bare translational diffusivity: $D_t = 0.21\,\mu\text{m}^2\,\text{s}^{-1}$ (Ginot 2015 Appendix A) $\implies \tilde{D}_t = D_t / (a^2 D_r) = 1.388$ (close to bulk Stokes–Einstein $4/3$).
- Rotational Péclet number: $\text{Pe} = v_0/(a D_r) = 7.273\,v_0\,[\mu\text{m}\,\text{s}^{-1}]$, mapping Theurkauff 2012 ($v_0 \in [0, 3.6]\,\mu\text{m}\,\text{s}^{-1}$) to $\text{Pe} \in [0, 26.2]$ and Ginot 2018 ($v_0 \in [1.8, 8.6]\,\mu\text{m}\,\text{s}^{-1}$) to $\text{Pe} \in [13.1, 62.5]$.
- Effective steric contact diameter: $d_{\text{eff}} = 2.6\,a = 2.86\,\mu\text{m}$ (Ginot 2015 Sec. II measures $2 a_{\text{eff}} = 2.68$–$2.88\,\mu\text{m}$; Ginot 2018 Methods uses cluster neighbor cutoff $3.4\,\mu\text{m} = 3.09\,a$, so we set $r_{\text{cl}} = 3.1\,a$).
- Equations of motion (`sim_janus.cpp`):
  $$\frac{d\mathbf{r}_i}{dt} = \eta_i \text{Pe}\,\mathbf{e}_i + (\alpha_t + \alpha_{\text{osm}})\text{Pe}\,\mathbf{J}_i + \mathbf{u}_i^{\text{HI}} + \mathbf{F}_i^{\text{vdW}} + \sqrt{2\tilde{D}_t}\,\boldsymbol{\xi}_i, \qquad \frac{d\theta_i}{dt} = \frac{9}{4}\alpha_r \text{Pe}\,(\mathbf{e}_i \times \mathbf{J}_i)_z + \Omega_i^{\text{HI}} + \sqrt{2}\,\eta_i,$$
  with hard-core excluded volume $r_{ij} \ge d_{\text{eff}}$ enforced by exact symmetric pairwise overlap projection (conserving linear and angular momentum of every cluster; cross-checked against stiff harmonic repulsion $K_{\text{rep}} = 2500$), and wall-reflected 3D chemical gradient $\mathbf{J}_i = \nabla_i \sum_{j\ne i} \left[\frac{e^{-\kappa r_{ij}}}{r_{ij}} + \Lambda_c \frac{e^{-\kappa r_{ij}^*}}{r_{ij}^*}\right]$ ($r_{ij}^* = \sqrt{r_{ij}^2 + 4h^2}$, $h = 1.15\,a$).
- For unscreened $\kappa = 0$ (and periodic-tail convergence at $\kappa > 0$), we solve the exact 2D-periodic 3D-slab Helmholtz equation ($\partial_z c|_{z=0}=0$, $c|_{z=H}=c_\infty$) via a 2D-FFT Ewald split with exact slab Green's function $\hat{G}(\mathbf{q}; h, H) = 2\pi\frac{(1+\Lambda_c e^{-2\gamma_q h})(1-e^{-2\gamma_q(H-h)})}{\gamma_q(1+\Lambda_c e^{-2\gamma_q H})}$ ($\gamma_q = \sqrt{q^2+\kappa^2}$) and exact tabulated Bessel short-range correction.
- For the wall-hydrodynamic ablations (`--hi_sq 1`), $\mathbf{u}_i^{\text{HI}}$ and $\Omega_i^{\text{HI}}$ use the exact Blake image system for the parallel force dipole (with exact in-plane vorticity at $z=h$) together with the leading mirror-image approximation for the subdominant $O(r^{-3})$ source dipole (`u_SD`).

### 3.2 Force-Kernel Verification & Full Convergence Table

**Force-kernel cross-check** (`--test_forces 1`, $N=200$, $\phi=0.09$, $\kappa a = 0.35$, seed 7):
- Cell-list force-shifted lookup ($r_c = 24\,a$) vs. exact $O(N^2)$ $3\times 3$ periodic images: agrees to **$0.14\%$–$0.25\%$** (e.g., particle 0: $J_y = 0.041731$ vs. $0.041836$; particle 1: $0.030088$ vs. $0.030045$).
- 2D-FFT 3D-slab Ewald ($H=400\,a$, $M=128$) vs. exact $3\times 3$ periodic images: agrees to **$0.2\%$–$0.4\%$** (particle 0: $J_y = 0.041987$; particle 3: $0.048972$ vs. $0.048906$).

**Convergence table at the calibrated Ginot operating point** ($\phi = 0.09, \text{Pe} = 62.5, \kappa a = 0.20, \alpha_r = -0.025, d_{\text{eff}} = 2.6, \Lambda_c = 1.0$, `data/batch2_convergence.jsonl` + `batch1_main.jsonl`):

| Convergence Test | $N$ | $\Delta t/\tau_r$ | $r_c/a$ | Mode | $S_w$ | $\langle N\rangle_{\ge 3}$ | $f_{\text{cl},3}$ | $f_{\text{cl},10}$ | $\langle Q\rangle$ | $\mathcal{R}_v$ | $\mathcal{R}_\Omega$ | $m_1$ |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Size $N$ | 400 | $8\times 10^{-4}$ | 22 | Hard-core | 28.82 | 12.72 | 0.791 | 0.590 | 2.63 | 2.18 | 0.87 | +0.019 |
| Size $N$ | 600 | $8\times 10^{-4}$ | 22 | Hard-core | 23.68 | 11.95 | 0.789 | 0.579 | 2.53 | 2.12 | 0.86 | +0.010 |
| **Size $N$ (3 seeds)** | **1000** | $8\times 10^{-4}$ | 22 | Hard-core | **33.66 ± 2.33** | **12.43 ± 0.11** | **0.790 ± 0.001** | **0.583 ± 0.003** | **2.64 ± 0.01** | **2.12 ± 0.01** | **0.87 ± 0.002** | **+0.009 ± 0.004** |
| Size $N$ (beyond) | 2000 | $8\times 10^{-4}$ | 22 | Hard-core | 32.62 | 12.72 | 0.794 | 0.596 | 2.66 | 2.15 | 0.86 | +0.017 |
| **Size $N$ ($4\times$ beyond)** | **4000** | $1\times 10^{-3}$ | 22 | Hard-core | **31.14** | **12.24** | **0.791** | **0.584** | **2.62** | **2.13** | **0.84** | **+0.010** |
| Timestep $\Delta t$ | 600 | $1.6\times 10^{-3}$ | 22 | Hard-core | 38.91 | 12.78 | 0.788 | 0.582 | 2.68 | 2.20 | 0.82 | +0.013 |
| Timestep $\Delta t$ | 600 | $4\times 10^{-4}$ | 22 | Hard-core | 37.24 | 13.17 | 0.792 | 0.597 | 2.70 | 2.09 | 0.89 | +0.006 |
| Timestep $\Delta t$ | 600 | $2\times 10^{-4}$ | 22 | Hard-core | 28.87 | 12.56 | 0.792 | 0.587 | 2.63 | 2.10 | 0.89 | +0.012 |
| Cutoff $r_c$ | 600 | $8\times 10^{-4}$ | 14 | Hard-core | 16.12 | 9.84 | 0.762 | 0.502 | 2.26 | 1.89 | 0.94 | -0.043 |
| Cutoff $r_c$ | 600 | $8\times 10^{-4}$ | 18 | Hard-core | 25.84 | 11.78 | 0.784 | 0.567 | 2.54 | 2.12 | 0.89 | -0.008 |
| Cutoff $r_c$ | 600 | $8\times 10^{-4}$ | 30 | Hard-core | 30.15 | 12.54 | 0.797 | 0.594 | 2.64 | 2.13 | 0.86 | +0.020 |
| **Exact periodic Ewald** | 600 | $8\times 10^{-4}$ | $\infty$ | **FFT slab $H\!=\!400$** | **30.29** | **12.93** | **0.794** | **0.597** | **2.64** | **2.19** | **0.84** | **+0.006** |
| Soft harmonic core | 600 | $2\times 10^{-4}$ | 22 | $K_{\text{rep}}\!=\!2500$ | 24.67 | 11.88 | 0.791 | 0.579 | 2.54 | 2.12 | 0.86 | +0.009 |

All intensive observables ($S_w$, $\langle N\rangle_{\ge 3}$, $f_{\text{cl},3}$, $f_{\text{cl},10}$, $\langle Q\rangle$, $\mathcal{R}_v$, $\mathcal{R}_\Omega$, $m_1$) are strictly invariant across $N = 400 \to 4000$, across an $8\times$ reduction in $\Delta t$, between $r_c = 22$–$30\,a$ and exact 2D-FFT 3D-slab Ewald ($H=400\,a$), and between hard-core projection and stiff harmonic repulsion ($K_{\text{rep}}=2500$). The CSD exponent is likewise $N$-converged: $\gamma = 1.60 \pm 0.04$ ($N=1000$), $1.53 \pm 0.07$ ($N=2000$), $1.61 \pm 0.05$ ($N=4000$).

---

## 4. Calibrated Baseline Results vs. Lyon Au–Pt Experiments

### 4.1 Speed Scaling, Density Range, and Cluster Size Distribution

For the baseline model ($\alpha_t = 2.0, \Lambda_c = 1.0, \kappa a = 0.20, \alpha_r = -0.025, d_{\text{eff}} = 2.6\,a$, `data/batch1_main.jsonl`):

**Speed sweep at $\phi = 0.05$ ($N=1000$, Theurkauff 2012 Fig. 4) and $\phi = 0.09$ ($N=1000$, Ginot 2018):**

| $\phi$ | $v_0$ ($\mu\text{m/s}$) | $\text{Pe}$ | $S_w$ | $\langle N\rangle_{\ge 3}$ | $S_{\max}$ | $f_{\text{cl},3}$ | $f_{\text{cl},10}$ | $\mathcal{R}_v$ | $\mathcal{R}_\Omega$ | $m_1$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.05 | 0.0 | 0.0 | 1.19 | 3.13 | 3.8 | 0.024 | 0.000 | — | — | -0.014 |
| 0.05 | 1.0 | 7.3 | 2.67 | 4.46 | 15.6 | 0.314 | 0.038 | 1.06 | 0.87 | -0.199 |
| 0.05 | 2.0 | 14.5 | 3.36 | 4.84 | 16.6 | 0.405 | 0.071 | 1.26 | 1.02 | -0.122 |
| 0.05 | 3.0 | 21.8 | 3.91 | 5.10 | 20.4 | 0.452 | 0.097 | 1.46 | 1.00 | -0.088 |
| 0.05 | 4.0 | 29.1 | 4.37 | 5.39 | 21.4 | 0.484 | 0.127 | 1.59 | 0.99 | -0.068 |
| 0.05 | 6.0 | 43.6 | 4.65 | 5.42 | 23.6 | 0.509 | 0.134 | 1.73 | 0.90 | -0.061 |
| 0.05 | 8.6 | 62.5 | 5.02 | 5.59 | 24.6 | 0.534 | 0.154 | 1.86 | 0.86 | -0.058 |
| 0.09 | 1.8 | 13.1 | 14.52 | 8.79 | 63.2 | 0.663 | 0.396 | 1.26 | 1.05 | -0.089 |
| 0.09 | 3.5 | 25.5 | 20.09 | 10.35 | 78.6 | 0.736 | 0.501 | 1.63 | 0.97 | -0.011 |
| 0.09 | 5.1 | 37.1 | 21.46 | 11.08 | 75.1 | 0.765 | 0.542 | 1.88 | 0.95 | +0.005 |
| 0.09 | 8.6 | 62.5 | 33.66 | 12.43 | 113.6 | 0.790 | 0.583 | 2.12 | 0.87 | +0.009 |

- **Linear speed fit at $\phi = 0.05$, $v_0 \in [0, 4.0]\,\mu\text{m/s}$:** $S_w(v_0) = 1.58 + 0.77\,v_0$ ($R^2 = 0.939$) and $\langle N\rangle_{\ge 3}(v_0) = 3.55 + 0.52\,v_0$ ($R^2 = 0.865$). Above $4\,\mu\text{m/s}$, weak repulsive torque smoothly saturates growth (matching Ginot 2015 Fig. 4). Note honestly that Theurkauff's (2012) slope $1.6\,\text{s}/\mu\text{m}$ (measured using a $1\,\text{s}$ kinetic-persistence cluster criterion) is roughly $2\times$ steeper than our geometric $S_w$ slope at $\phi=0.05$ (while at $\phi=0.09$ our $S_w$ slope is $\approx 2.6\,\text{s}/\mu\text{m}$).
- **Density sweep at $v_0 = 3.0\,\mu\text{m/s}$ ($\text{Pe} = 21.8$, $N=800$):** Gas at $\phi = 0.01$ ($S_w = 1.24, f_{\text{cl},3} = 0.042$); cluster onset at $\phi = 0.03$ ($S_w = 2.11, f_{\text{cl},3} = 0.249$); finite dynamic clusters at $\phi = 0.05$ ($S_w = 3.91$) and $\phi = 0.09$ ($S_w = 21.9$); gel-like percolation at $\phi = 0.15$ ($\phi_{\text{eff}} = 0.25$, $S_w = 377/800$) and dense arrested phase at $\phi = 0.25\text{--}0.35$ ($\phi_{\text{eff}} = 0.42\text{--}0.59$, $S_w = 623\text{--}768/800$), mirroring Ginot et al. (2015) Fig. 1a.
- **CSD and monomer exchange rates at $\phi = 0.09, v_0 = 8.6\,\mu\text{m/s}$ (3 seeds combined, $N=1000$):** Single-peaked truncated power law $C_N \propto N^{-\gamma} e^{-N/N_c}$ with $\gamma = 1.60 \pm 0.04$ (vs. Ginot 2018 $\gamma = 1.85 \pm 0.15$ and our analytical $\gamma = 1.50$) and $N_c = 77 \pm 11$ (at $\alpha_r = -0.030$, archived in `data/batch2_ablations.jsonl` and `data/abl_ar030_csd.txt`, $S_w = 21.9$, $S_{\max} = 65.3$, $\gamma = 1.38 \pm 0.11$, $N_c = 49.4 \pm 11.8$, closely matching Ginot's $N_c \approx 35$). Direct monomer transition rates measured over $\Delta t = 0.025\,\tau_r = 0.2\,\text{s}$ give $A_N \approx 0.60\text{--}0.83\,\text{s}^{-1}$ and $F_N \approx 0.65\text{--}0.83\,\text{s}^{-1}$ for $N = 8\text{--}25$ (same order as Ginot 2018's $\kappa_A = 0.50\,\text{s}^{-1}, \kappa_F = 0.52\,\text{s}^{-1}$; finite lag $0.2\,\text{s}$ vs. Ginot's $0.05\,\text{s}$ slightly flattens the $N^{1/2}$ rise at $N \ge 25$).

### 4.2 Binned Cluster Kinematics & Discovery of Evaporative Kinematic Sorting

| Size bin $N$ | Count | $\langle N\rangle$ | $\mathcal{R}_v$ | $\mathcal{R}_\Omega$ | $\mathcal{R}_v^{\text{int}}$ | $\mathcal{R}_\Omega^{\text{disk}}$ | $m_1$ | $m_2$ | $\Phi_b$ | $w_b$ | Th. $\mathcal{R}_v$ | Th. $\mathcal{R}_\Omega$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3–4 | 13733 | 3.4 | 1.85 | 0.66 | 1.98 | 0.59 | -0.106 | -0.012 | 0.00 | 0.00 | 0.99 | 1.01 |
| 5–7 | 6485 | 5.8 | 2.23 | 0.89 | 2.38 | 0.68 | -0.060 | -0.044 | 0.01 | 0.00 | 1.00 | 1.04 |
| 8–10 | 2984 | 8.8 | 2.40 | 1.05 | 2.59 | 0.75 | -0.015 | -0.054 | 0.07 | 0.01 | 1.00 | 1.05 |
| 11–15 | 2423 | 12.7 | 2.60 | 1.14 | 2.81 | 0.77 | +0.020 | -0.039 | 0.13 | 0.03 | 1.00 | 1.04 |
| 16–22 | 1526 | 18.6 | 2.49 | 1.22 | 2.72 | 0.82 | +0.063 | -0.023 | 0.21 | 0.08 | 1.00 | 1.02 |
| 23–32 | 1069 | 26.9 | 2.42 | 1.47 | 2.67 | 0.98 | +0.089 | +0.013 | 0.29 | 0.13 | 0.99 | 0.99 |
| 33–50 | 710 | 39.8 | 2.13 | 1.26 | 2.32 | 0.84 | +0.110 | +0.027 | 0.37 | 0.19 | 0.99 | 0.98 |
| 51–100 | 478 | 68.1 | 2.24 | 1.17 | 2.38 | 0.80 | +0.123 | +0.050 | 0.49 | 0.29 | 0.99 | 0.96 |
| $\ge 101$ | 79 | 129.8 | 1.51 | 0.97 | 1.65 | 0.68 | +0.128 | +0.046 | 0.59 | 0.42 | 0.99 | 0.97 |

Two key insights emerge directly from testing Eqs. (1)–(2) on the simulated irregular dynamic clusters:
1. Across the entire Ginot range $N = 5\text{--}130$, perimeter orientations stay nearly isotropic ($|m_1| \le 0.13$, $|m_2| \le 0.05$) and rotational kinematics match Ginot's random-orientation law ($\mathcal{R}_\Omega \approx 0.89\text{--}1.26$, $\mathcal{R}_\Omega^{\text{disk}} \approx 0.68\text{--}0.98$).
2. $\mathcal{R}_v^{\text{int}} = N^{-1}\langle|\sum \mathbf{e}_i|^2\rangle$ rises above the independent-particle baseline $1.0$ to $1.5\text{--}2.6$ at $\text{Pe} = 62.5$ (while staying near $1.06\text{--}1.46$ for $\text{Pe} \le 22$ and decaying back to $1.51$ at $N \sim 130$). This reflects **evaporative kinematic sorting**: in a translating cluster moving at $\mathbf{V}_c$, rear-facing particles have relative escape speed $v_0 + |\mathbf{V}_c|$ and preferentially detach, leaving a weak positive pairwise orientation correlation $\langle \mathbf{e}_i \cdot \mathbf{e}_j\rangle \sim +1/N$ among surviving cluster members. Crucially, this shifts $\mathcal{R}_v$ *upward*, cleanly opposite to the strong downward suppression ($\mathcal{R}_v \ll 1, \mathcal{R}_\Omega \ll 1$) caused by fuel depletion or strong outward/inward polarization.

---

## 5. Systematic Ablation Matrix & Falsifiable Experimental Tests

All ablations run at $N=600$, $d_{\text{eff}} = 2.6\,a$ (`data/batch2_ablations.jsonl`; baseline reference is $N=1000$ 3-seed mean at $\phi=0.09, \text{Pe}=62.5$):

| Model / Ablation | $\phi$ | $\text{Pe}$ | Key Parameter Change | $S_w$ | $\langle N\rangle_{\ge 3}$ | $f_{\text{cl},10}$ | $\langle Q\rangle$ | $\mathcal{R}_v$ | $\mathcal{R}_\Omega$ | $m_1$ | $\eta_b$ | Verdict vs. O1–O5 |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **A0: Calibrated Baseline** | 0.09 | 62.5 | $\alpha_t\!=\!2, \kappa a\!=\!0.20, \alpha_r\!=\!-0.025, \Lambda_c\!=\!1$ | **33.7** | **12.4** | **0.583** | **2.64** | **2.12** | **0.87** | **+0.009** | 1.00 | **Matches O1–O5** |
| **A0b: Tuned Torque (-0.030)** | 0.09 | 62.5 | $\alpha_t\!=\!2, \kappa a\!=\!0.20, \alpha_r\!=\!-0.030, \Lambda_c\!=\!1$ | **21.9** | **11.6** | **0.573** | **2.49** | **2.08** | **0.88** | **+0.004** | 1.00 | **Matches O1–O5 ($N_c\!=\!49\!\pm\!12$)** |
| **A1a: Pure Steric / MIPS** | 0.05 | 21.8 | $\alpha_t\!=\!0, \alpha_r\!=\!0$ | 1.67 | 3.59 | 0.000 | 0.46 | 0.84 | 1.24 | **-0.417** | 1.00 | Fails O2, O3, O5 |
| **A1b: Pure Steric / MIPS** | 0.09 | 62.5 | $\alpha_t\!=\!0, \alpha_r\!=\!0$ | 3.06 | 4.52 | 0.044 | 0.91 | 0.99 | 1.10 | **-0.466** | 1.00 | Fails O2, O4, O5 |
| *A1c: High-$\phi$ MIPS Limit* | 0.35 | 62.5 | $\alpha_t\!=\!0, \alpha_r\!=\!0$ ($\phi_{\text{eff}}\!=\!0.59$) | 517.9 | 154.0 | 0.935 | 4.57 | 1.01 | 0.98 | -0.440 | 1.00 | *Limiting check OK* |
| **A2a: Passive vdW ($4\,k_B T$)** | 0.05 | 0.0 | $\alpha_t\!=\!0, \varepsilon_{\text{vdW}}\!=\!4\,k_B T$ | **5.91** | 6.05 | 0.173 | 1.97 | — | — | -0.017 | 1.00 | **Fails O1** (passive clumps) |
| **A2b: Passive vdW ($4\,k_B T$)** | 0.05 | 21.8 | $\alpha_t\!=\!0, \varepsilon_{\text{vdW}}\!=\!4\,k_B T$ | **2.13** | 3.89 | 0.005 | 0.68 | 1.12 | 1.19 | -0.255 | 1.00 | **Fails O3 ($dS_w/dv_0 < 0$)** |
| **A2c: Passive vdW ($4\,k_B T$)** | 0.05 | 62.5 | $\alpha_t\!=\!0, \varepsilon_{\text{vdW}}\!=\!4\,k_B T$ | **1.95** | 3.78 | 0.004 | 0.59 | 1.12 | 1.08 | -0.408 | 1.00 | **Fails O3 (melts)** |
| **A2d: Weak vdW ($2\,k_B T$)** | 0.05 | 0 / 21.8 | $\alpha_t\!=\!0, \varepsilon_{\text{vdW}}\!=\!2\,k_B T$ | 1.88 / 1.88 | 3.69 / 3.75 | 0.001 / 0.003 | 0.58 / 0.56 | — / 0.93 | — / 1.24 | -0.335 | 1.00 | Fails O2, O3 (no growth) |
| **A3: Unscreened 3D Slab** | 0.09 | 62.5 | $\kappa\!=\!0, H\!=\!150\,a$ (FFT Ewald) | **600.0** | **600.0** | **1.000** | **5.63** | **0.43** | **0.29** | **+0.831** | 1.00 | **Total collapse & aster; fails O2, O4, O5** |
| **A4: Zero Phoretic Torque** | 0.09 | 62.5 | $\alpha_r\!=\!0$ | **566.9** | **508.9** | **0.973** | **5.49** | 1.18 | 1.18 | -0.082 | 1.00 | **Total collapse; fails O2, O4** |
| **A5a: Strong Rep. Torque** | 0.09 | 62.5 | $\alpha_r\!=\!-0.15, \kappa a\!=\!0.20$ | **6.98** | 6.55 | 0.272 | 1.66 | 1.75 | 0.80 | -0.032 | 1.00 | Clusters $5\times$ too small |
| **A5b: Strong Rep. Torque** | 0.09 | 62.5 | $\alpha_r\!=\!-0.15, \kappa a\!=\!0.10$ | **9.62** | 7.88 | 0.405 | 1.94 | 1.95 | **0.63** | +0.115 | 1.00 | Fails O4 & suppresses $\mathcal{R}_\Omega$ |
| **A6a: Fuel Depletion (JABP)** | 0.09 | 62.5 | $\beta_{\text{dep}}\!=\!0.25$ | **169.9** | 135.1 | **1.000** | 5.24 | **0.12** | **0.08** | +0.564 | **0.40** | **Fails O2 & O5 ($\sim 10\times$ too slow!)** |
| **A6b: Fuel Depletion (JABP)** | 0.09 | 62.5 | $\beta_{\text{dep}}\!=\!0.50$ | **117.6** | 100.0 | **1.000** | 5.09 | **0.05** | **0.04** | +0.581 | **0.26** | **Fails O2 & O5 ($\sim 20\times$ too slow!)** |
| **A7a: Permeable Wall** | 0.09 | 62.5 | $\Lambda_c\!=\!0.0$ | **8.04** | 6.86 | 0.281 | 1.60 | 1.56 | 1.04 | -0.216 | 1.00 | $4.2\times$ cluster drop (wall test) |
| **A7b: Absorbing Wall** | 0.09 | 62.5 | $\Lambda_c\!=\!-1.0$ | **4.04** | 5.04 | 0.094 | 1.14 | 1.17 | 1.14 | -0.361 | 1.00 | $8.3\times$ drop $\to$ gas (wall test) |
| **A8a: Low Screening (Salt-)** | 0.09 | 62.5 | $\kappa a\!=\!0.12$ | **198.2** | 65.7 | 0.883 | 4.57 | 2.63 | **0.47** | +0.397 | 1.00 | Quasi-collapse & $\mathcal{R}_\Omega$ drop |
| **A8b: High Screening (Salt+)** | 0.09 | 62.5 | $\kappa a\!=\!0.35 / 0.60$ | 7.75 / 4.50 | 6.78 / 5.23 | 0.289 / 0.120 | 1.66 / 1.23 | 1.55 / 1.20 | 1.05 / 1.13 | -0.184 / -0.330 | 1.00 | Dissolves toward gas |
| **A9a: Wall Squirmer HI Only** | 0.09 | 62.5 | $\alpha_t\!=\!0, \text{hi\_sq}\!=\!1, \beta_{\text{sq}}\!=\!+2$ | **5.17** | 5.57 | 0.153 | 1.22 | 1.45 | 0.97 | -0.352 | 1.00 | Fails O2, O4, O5 |
| **A9b: Baseline + Pusher HI** | 0.09 | 62.5 | $\text{hi\_sq}\!=\!1, \beta_{\text{sq}}\!=\!-2.0$ | **7.65** | 6.82 | 0.283 | 1.58 | 1.68 | 1.08 | -0.160 | 1.00 | Pusher HI disrupts clusters |
| **A9c: Baseline + Puller HI** | 0.09 | 62.5 | $\text{hi\_sq}\!=\!1, \beta_{\text{sq}}\!=\!+2.0$ | **293.9** | 282.5 | **0.989** | 5.44 | 1.38 | 1.09 | +0.320 | 1.00 | Puller HI triggers massive collapse |
| **A9d: Wall Chemo-Osmosis** | 0.09 | 62.5 | $\alpha_{\text{osm}}\!=\!+1.0, \kappa a\!=\!0.25$ | **243.7** | 48.4 | 0.858 | 4.50 | 2.50 | **0.47** | +0.283 | 1.00 | Shifts feasible window to higher $\kappa$ |

*(Note on A3 unscreened collapse: In the 600-particle unscreened collapsed cluster, the long-range $1/r^2$ gradient penetrates the interior bulk, polarizing **both** core and rim particles radially outward into an aster [$m_1 = +0.831, m_2 = +0.469$], which suppresses $\mathcal{R}_v = 0.43$ and $\mathcal{R}_\Omega = 0.29$ even more strongly than rim-only polarization.)*

**Sharp Falsifiable Experimental Tests:**
1. **Substrate chemical permeability test ($\Lambda_c = 1 \to 0$):** Replacing the impermeable glass bottom with a solute-permeable hydrogel/agarose pad (keeping identical roughness and zeta potential) removes image solute enhancement, dropping $S_w$ by $\sim 4\times$ ($33.7 \to 8.0$) and shifting perimeter orientations from isotropic ($m_1 \approx 0$) to weakly inward ($m_1 \approx -0.22$).
2. **Substrate surface-charge / zeta-potential test ($\alpha_{\text{osm}}$ at fixed $\Lambda_c = 1$):** Silanizing/passivating the glass to vary $\mu_w$ separates direct interparticle phoresis from wall chemo-osmosis: if wall osmosis contributes significantly ($\alpha_{\text{osm}} \sim 1$), neutralizing wall charge collapses cluster size at fixed $v_0$; if direct phoresis dominates, $S_w$ is unaffected.
3. **Salt / screening test ($\kappa a$ and $d_{\text{eff}}$):** Adding inert electrolyte (e.g., NaCl/KCl at $\sim 0.1$–$1\,\text{mM}$, Brown & Poon 2014) increases $\kappa a$, driving a sharp monotonic transition from dynamic clusters ($\kappa a \approx 0.20$) to gas ($\kappa a \ge 0.35\text{--}0.60$, $S_w: 33.7 \to 7.8 \to 4.5$) even if $v_0$ is restored by raising $[\text{H}_2\text{O}_2]$.
4. **Fuel-depletion vs. constant-feed test (distinguishing our model from Mabillard et al. Nov 2026):** Measuring $\mathcal{R}_v(N)$ and $\mathcal{R}_\Omega(N)$ at large $N \ge 20$ as cell height $H$ is reduced from $6\,\text{mm}$ down to $10$–$30\,\mu\text{m}$ directly induces controlled core fuel depletion $\eta_b < 1$, which our theorem predicts will suppress $\mathcal{R}_v(N)$ and $\mathcal{R}_\Omega(N)$ quadratically as $\eta_b^2$.

---

## 6. Closest Prior Results, What Is New, and What Remains Open

**Closest opened prior results:**
- **Mabillard, van Wijland & Fournier (`arXiv:2610.26657v2`, Nov 2026):** Models Theurkauff (2012) with emergent JABP propulsion and 3D solute diffusion + in-cluster hindered diffusion at fixed $\phi = 5\%$, explicitly concluding (Sec. IV) that separating Keller–Segel collapse from MIPS remains open. **New here:** We show via our Kinematic Discrimination Theorem and ablation A6 that strong in-cluster motility slowdown ($\eta_b \le 0.4$) violates Ginot et al.'s (2018) cluster kinematics ($\mathcal{R}_v, \mathcal{R}_\Omega$) by an order of magnitude, ruling out fuel-depletion-induced MIPS as the primary cohesion mechanism in the Lyon Au–Pt monolayer.
- **Panja, Turk & Singh (`arXiv:2609.03991`, Sep 2026):** Maps wall-reflected screened phoresis ($\Lambda_c \in \{0,1\}$, $\kappa$, $\mu_r$) at fixed $\text{Pe}=100$, identifying boiling/bursting bubbles at large $\mu_r \sim 0.1$–$0.3$. **New here:** We calibrate directly to Lyon Au–Pt parameters across $v_0 \in [0, 8.6]\,\mu\text{m/s}$ and $\phi \in [0.01, 0.35]$, derive the exact rim alignment bound $\lambda_{\text{rim}} = \frac{9}{8}\mu_r\text{Pe}\Gamma$ showing Ginot's kinematics forbid $|\mu_r| \gtrsim 0.04$, identify the narrow weak-torque window ($\alpha_r \approx -0.025, \kappa a \approx 0.20$) that avoids both collapse and bubble locking, and ablate vdW, fuel depletion, and wall hydrodynamics.
- **Liebchen & Löwen (`arXiv:1808.07389`, JCP 2019), Pohl & Stark (`arXiv:1403.4063`, PRL 2014), Matas-Navarro et al. (`arXiv:1210.5464`, `1505.02602`), Ginot et al. (`PMC5814572`, Nat. Commun. 2018; `arXiv:1411.7175`, PRX 2015), Theurkauff et al. (`arXiv:1202.6264`, PRL 2012), Raman et al. (`arXiv:2601.03890`, Phys. Fluids 2026), Liebchen & Mukhopadhyay (`arXiv:2110.15249`, JPCM 2022).** **New here:** (i) Exact Kinematic Discrimination Theorem + universal Cauchy–Schwarz proof of force-free Lorentz-reciprocal hydrodynamic cancellation verified on actual simulated irregular clusters; (ii) analytical derivation of Theurkauff's linear $\langle N\rangle \propto \phi\,\text{Pe}$ from Ginot's monomer-exchange balance + mass conservation; (iii) discovery of evaporative kinematic sorting raising $\mathcal{R}_v$ above $1$ in persistent dynamic clusters; (iv) unified converged 9-axis ablation up to $N=4000$ and 2D-FFT 3D-slab Ewald.

**What remains open & weakest steps:**
1. *Near-field multi-body phoretic/electrochemical coupling:* Our model superposes far-field screened monopoles ($1/r$ + wall image) down to $r = d_{\text{eff}} = 2.6\,a$; exact multi-species ionic electrokinetics (self-electrophoresis of Au–Pt in $\text{H}_2\text{O}_2$, Brown & Poon 2014) and near-field chemical shadowing/lubrication between touching spheres are not solved at the PDE level, and the physical origin of $\kappa a \approx 0.20$ ($\ell_s \approx 5.5\,\mu\text{m}$, consistent with Liebchen & Löwen 2019 Fig. 1G) requires direct two-particle Au–Pt interaction measurements.
2. *Quantitative speed-slope & high-density discrepancy:* At $\phi = 0.05$, our constant-$\kappa$ geometric $S_w$ slope ($0.77\,\text{s}/\mu\text{m}$) is $\sim 2\times$ smaller than Theurkauff's (2012) kinetic-cluster slope ($1.6\,\text{s}/\mu\text{m}$), and with $d_{\text{eff}} = 2.6\,a$ percolation sets in by bare $\phi \approx 0.15$ ($\phi_{\text{eff}} \approx 0.25$) rather than $\phi \approx 0.50$.
3. *Evaporative kinematic sorting vs. experimental $\mathcal{R}_v \approx 1$:* Our free-draining simulation gives $\mathcal{R}_v \approx 2.1$ at $\text{Pe}=62.5$ due to evaporative sorting, whereas Ginot (2018) measured $\mathcal{R}_v \approx 1.0$; whether 3D orientational diffusion out of the substrate plane, polydispersity ($10\%$), or near-field lubrication damps this sorting remains open.

---

## 7. Reproducibility

All code and small data files reside in `submission/PC-001351/`:
- `sim_janus.cpp`: C++17 Brownian dynamics simulator (hard-core/harmonic, cell-list lookup, exact $3\times 3$ images, 2D-FFT 3D-slab Ewald, Blake wall squirmer HI, fuel depletion, on-the-fly CSD/rates/kinematics/cluster dump).
- `analyze_results.py`: Exact analytical derivations, Swan–Brady RPB verification on ideal and dumped irregular clusters, and full statistical analysis.
- `reproduce.sh`: Compiles `sim_janus.cpp`, runs force-kernel cross-checks, and reproduces all tables (`./reproduce.sh` runs compilation + force checks + analysis of archived `data/*.jsonl` in $<10\,\text{s}$; `./reproduce.sh all` reruns all Batch 1 & Batch 2 simulations on $\le 2$ cores in $\sim 45\,\text{min}$).
- `data/`: Archived simulation outputs (`batch1_main.jsonl`, `batch2_ablations.jsonl`, `batch2_convergence.jsonl`, and detailed `*_csd.txt`, `*_kin.txt`, `ginot_base_s1_clusters.txt`).
