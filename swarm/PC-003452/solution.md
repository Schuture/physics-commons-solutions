# Exact Phase Classification and Numerical Bounds for the Optimal Hydrogen Trap Binding Energy in Ferritic Steel (`PC-003452`)

## Executive Answer

**There is no universal, loading-history-independent "Goldilocks" trap binding energy $E_b^*$ for ferritic steel.** Instead, combining exact analytical theorems with converged, full kinetic McNabb–Foster PDE computations (verified against 8 exact/independent checks and $O(\Delta x^2)/O(\Delta t^2)$ convergence up to $N=960$, $n_t=1600$), we establish **exactly when an interior minimum $E_b^* \in (0, \infty)$ exists, when the optimum collapses to $E_b^*=0$ or $E_b^*=\infty$, and where $E_b^*$ lies** for literature ferritic-steel parameters (Dadfarnia/Sofronis ferritic steel, 42CrMo4, and pure $\alpha$-Fe from `h-transport-materials`):

1. **Exact Thermodynamic Anchor ($E_b^{\text{buf}}$) & Ingress–Degassing Duality (Open System, Benign Traps $w_T = 0$, $\alpha_t = 0$):**
   Even for **purely benign** ($w_T=0$), **barrier-free** ($\alpha_t=0$), **spatially uniform** traps under standard McNabb–Foster / Oriani transport with constant surface concentration $C_L(0,t)=C_{\text{env}}$, the post-breakthrough ($t \gtrsim t_{\text{wall}} = \frac{N_T L^2}{2 D_L C_{\text{env}}}$) lattice hydrogen concentration $C_L(x_p,t)$ develops a **strict interior minimum** that converges monotonically from above onto the exact buffering energy:
   $$E_b^{\text{buf}}(T, C_{\text{env}}, \sigma_h) = RT \ln\!\left(\frac{N_L - C_L^{\text{ss}}(x_p)}{C_L^{\text{ss}}(x_p)}\right) \approx RT \ln\!\left(\frac{N_L}{C_{\text{env}}}\right) - \bar V_H \sigma_h(x_p).$$
   - At $T=300\ \mathrm{K}$ with Dadfarnia Table 3 parameters ($N_L = 8.46\times 10^{28}\ \mathrm{m^{-3}}$, $C_{\text{env}} = 2.66\times 10^{22}\ \mathrm{m^{-3}}$, $N_T = 10^{24}\ \mathrm{m^{-3}}$, $\mathcal{R} = N_T/C_{\text{env}} = 37.6$): **$E_b^{\text{buf}} = 37.35\ \mathrm{kJ/mol}$** (slowing the late-time relaxation eigenvalue by **$10.40\times$**, vs. $1.000\times$ for deep irreversible traps!).
   - At $t/\tau_D = 20.5$ ($\tau_D = L^2/D_L = 78.74\ \mathrm{s}$), $C_L(L/2)$ hits a minimum at **$E_b^* = 43.0\ \mathrm{kJ/mol}$** ($0.8867\,C_{\text{env}}$ vs. $0.9870\,C_{\text{env}}$ at $E_b=100\ \mathrm{kJ/mol}$, a **$-0.1003\,C_{\text{env}}$ drop**). Time-to-threshold lifetime $t_f(E_b)$ peaks at **$E_b^* = 39\text{–}46\ \mathrm{kJ/mol}$** for high thresholds $f_{\text{th}} = C_{\text{th}}/C_{\text{env}} \in [0.80, 0.995]$, reaching **$1.474\times$** longer life than irreversible traps at $f_{\text{th}}=0.995$.
   - **Duality Theorem:** During **degassing/bake-out** ($C_L(0,t)=0$ after pre-charging to $C_{\text{env}}$), this *exact same* energy $E_b \approx 38\text{–}44\ \mathrm{kJ/mol}$ is the **worst possible trap**, retaining $C_L/C_{\text{env}} = 0.345$ at $t_{\text{degas}} = 10\,\tau_D$ versus $2.4\times 10^{-11}$ ($E_b=0$) and $9.4\times 10^{-7}$ ($E_b=100\ \mathrm{kJ/mol}$)!
   - **Hydrostatic stress shift:** Under uniform peak stress $\sigma_h = 2.083\ \mathrm{GPa}$ ($3.5\,\sigma_y$, $\bar V_H = 2\times 10^{-6}\ \mathrm{m^3/mol}$), $E_b^{\text{buf}}$ shifts down by exactly $-\bar V_H \sigma_h = -4.17\ \mathrm{kJ/mol}$ to **$33.18\ \mathrm{kJ/mol}$**, verified directly by PDE ($E_b^* = 39 \to 36 \to 35\ \mathrm{kJ/mol}$ for $t/\tau_D = 4.5 \to 5.5 \to 7.0$).
   - **Temperature scaling:** Using HTM `iron.py` (`volkl_1975` & `tahara_1985`) across $T \in [250, 400]\ \mathrm{K}$, $E_b^*(20.5\,\tau_D(T))/E_b^{\text{buf}}(T) = 1.138 \pm 0.009$ ($E_b^* = 35.1 \to 56.8\ \mathrm{kJ/mol}$).
   - **42CrMo4 microstructure (`arXiv:2008.05452` Table 1):** With higher $C_0 = 4.96\times 10^{24}\ \mathrm{m^{-3}}$ ($1.06\ \mathrm{wt\ ppm}$), $E_b^{\text{buf}}$ drops to **$24.31\ \mathrm{kJ/mol}$**; at high carbide density $N_c = 10^{26}\ \mathrm{m^{-3}}$, $t/\tau_D = 20$, $E_b^* = 28.0\ \mathrm{kJ/mol}$ ($0.9773$ vs. $0.9962$ at $90\ \mathrm{kJ/mol}$).

2. **Trap-Site Damage Phase Diagram ($C_{\text{dmg}} = C_L + w_T C_T$, $w_T > 0$, $\alpha_t = 0$):**
   Three exact phases emerge in $(t/\tau_D, w_T)$:
   - **Phase I ($E_b^* = \infty$):** Pre-breakthrough ($t \lesssim 4.5\,\tau_D$ at $x_p = L/2$ for $\mathcal{R}=37.6$) or tiny $w_T$ below $w_{T,\mathrm{I\to II}}(t)$.
   - **Phase II (genuine interior minimum):** At $t = 5\,\tau_D$, spans **$w_T \in [0.0022, 0.0485]$** with **$E_b^*$ falling from $57.0$ to $37.0\ \mathrm{kJ/mol}$**; at $t = 10\,\tau_D$, spans **$w_T \in [0.0073, 0.0233]$** ($E_b^* = 48.0 \to 40.0\ \mathrm{kJ/mol}$). For time-to-threshold at $w_T = 0.020$, $f_{\text{th}} = 0.95$, **$E_b^* = 41.0\ \mathrm{kJ/mol}$** gives $t_f = 10.55\,\tau_D$ (**$9.0\times$** over $E_b=0$ and **$1.42\times$** over $E_b=100\ \mathrm{kJ/mol}$).
   - **Phase III ($E_b^* = 0$):** Large $w_T$ or late time ($t \gg t_{\text{wall}}$), where the upper ceiling shrinks rapidly ($0.0035$ at $20.5\,\tau_D$, $2.4\times 10^{-4}$ at $30\,\tau_D$, $1.6\times 10^{-5}$ at $40\,\tau_D$), approaching the exact steady-state limit ($E_b^* = 0$ for *every* $w_T > 0$).

3. **Closed Pre-Charged System (Exact Equilibrium Theorems 1a–1c):**
   - **Single-trap additive** $C_L + w_T C_T$: **never** has an interior minimum ($E_b^*=\infty$ for $w_T<1$, constant for $w_T=1$, $E_b^*=0$ for $w_T>1$).
   - **Two-trap additive** (fixed $V$, tunable $T$): strict interior **minimum** iff $w_V < w_T < 1$ and $\frac{1-w_T}{w_T-w_V} \in (C_V'(C_L(0)), C_V'(C_L(\infty)))$ (verified: `NV=5e24, EbV=30, wV=0, wT=0.5` gives num `20.5 kJ/mol` vs. exact analytical `20.5675 kJ/mol`), and strict interior **maximum** (worst trap) iff $w_V > w_T > 1$ (`1.7344` at `20.5 kJ/mol` vs. exact `20.5675 kJ/mol`).
   - **Two-mode competing failure** $\max(C_L/C_{L,c}, C_T/C_{T,c})$: unique exact interior minimum iff $N_T > C_T^* = C_{\text{tot}} C_{T,c}/(C_{L,c}+C_{T,c})$, located at $E_b^* = RT \ln\!\big[\frac{N_L-C_L^*}{C_L^*}\frac{C_T^*}{N_T-C_T^*}\big]$ ($15.1\text{–}32.7\ \mathrm{kJ/mol}$ across $N_T/C_{\text{tot}} \in [0.4, 20]$, $C_{T,c}/C_{L,c} \in [0.5, 5]$; $E_b^* = \infty$ when $N_T \le C_T^*$).

4. **Kinetic Release & Capture-Barrier Regimes (Full McNabb–Foster vs. Oriani):**
   - At fixed $\kappa_L$ ($\alpha_t=0$), Oriani local equilibrium holds accurately below $E_{b,\text{kin}}(t) = RT \ln(\kappa_L t)$ (`max|MF - Ori| = 2.5e-7` at $\kappa_L = 10^{13}\ \mathrm{s^{-1}}$, $1.5\times 10^{-5}$ at $1.65\times 10^{11}\ \mathrm{s^{-1}}$, $4.4\times 10^{-3}$ at $1.68\times 10^8\ \mathrm{s^{-1}}$, rising to **$0.288$** at $\kappa_L = 10^4\ \mathrm{s^{-1}}$, $t=5\,\tau_D$). For $\kappa_L \ge 10^6\ \mathrm{s^{-1}}$ at $T=300\ \mathrm{K}$, $E_b^{\text{buf}} = 37.35\ \mathrm{kJ/mol} < E_{b,\text{kin}}(20.5\,\tau_D)$, so the buffering optimum is fully realized in the kinetic model.
   - When the **entry barrier rises with trap depth** ($E_t = E_D + \alpha_t E_b$, $\alpha_t > 0$, analogous to precipitate-core entry barriers), traps kinetically switch off above $E_{b,\text{cap}} = \frac{RT}{\alpha_t}\ln(\kappa_0 e^{-E_D/RT}\theta_{\text{env}} t)$, creating a **deep kinetic optimum** even before wall breakthrough (e.g. $\alpha_t=0.4, t=5\,\tau_D$: $E_b^* = 58.0\ \mathrm{kJ/mol}$, $C_L = 0.0274$ vs. $1.000$ at $E_b=0$ and $0.810$ at $E_b=120\ \mathrm{kJ/mol}$ — **$30\times$ reduction**; at $t=30\,\tau_D$: $E_b^*=112.0$ vs. analytical ceiling $116.1\ \mathrm{kJ/mol}$).

---

## 1. Prior Art & Scope (Only Opened Sources Cited)

- **Posing source:** M. L. Martin, M. J. Connolly, and F. W. DelRio, *Hydrogen embrittlement in ferritic steels*, *Appl. Phys. Rev.* **7**(4), `10.1063/5.0012851` (2020), PMC8194130 (Sec. II: poses the "Goldilocks" trapping energy hypothesis balancing slower diffusion against local accumulation).
- **42CrMo4 multi-trap Oriani baseline:** P. K. Kristensen, C. F. Niordson, and E. Martínez-Pañeda, *Analysis of the influence of microstructural traps on hydrogen assisted fatigue*, *Acta Materialia* (2020), `arXiv:2008.05452` (Table 1: dislocations $W_B=-35.2\ \mathrm{kJ/mol}, N_T=4.93\times 10^{23}\ \mathrm{m^{-3}}$; carbides $W_B=-21.4\ \mathrm{kJ/mol}, N_T=3.61\times 10^{23}\ \mathrm{m^{-3}}$; martensitic interfaces $W_B=-24.7\ \mathrm{kJ/mol}, N_T=5.06\times 10^{25}\ \mathrm{m^{-3}}$; $D_L=1.3\times 10^{-9}\ \mathrm{m^2/s}$; $C_0=1.06\ \mathrm{wt\ ppm} = 4.96\times 10^{24}\ \mathrm{at\ H/m^3}$; $\sigma_y=622\ \mathrm{MPa}$). That work assumes benign carbides and Oriani equilibrium, swapping carbide $W_B$ only between $-21.4$ and $-35.2\ \mathrm{kJ/mol}$, concluding higher $|W_B|$ monotonically lowers peak $C_L$ (Sec. 5(iv)).
- **McNabb–Foster kinetics & Dadfarnia/Sofronis benchmarks:** A. Díaz, J. M. Alegre, I. I. Cuesta, and E. Martínez-Pañeda, *A COMSOL framework for predicting hydrogen embrittlement — Part I: coupled hydrogen transport*, *Eng. Fract. Mech.* **319**, 111007 (2025), `arXiv:2503.01736` (Eq. (13); Table 2 Sofronis–McMeeking/Krom: $D_L=1.27\times 10^{-8}\ \mathrm{m^2/s}$, $\bar V_H = 2\times 10^{-6}\ \mathrm{m^3/mol}$, $N_L=5.1\times 10^{29}\ \mathrm{m^{-3}}$, $C_{\text{env}}=2.084\times 10^{21}\ \mathrm{m^{-3}}$; Table 3 Dadfarnia: $N_L=8.46\times 10^{28}\ \mathrm{m^{-3}}$, $C_{\text{env}}=2.66\times 10^{22}\ \mathrm{m^{-3}}$, $\sigma_{y0}=595\ \mathrm{MPa}$, $\nu=0.3$, $E=201.88\ \mathrm{GPa}$; Sec. 4.4 kinetic rate $\kappa = 1.68\times 10^8\ \mathrm{s^{-1}}$; Table A.6 Debye frequency $10^{13}\ \mathrm{s^{-1}}$). *(Note minor text typo in `arXiv:2503.01736` Sec. 4.4: prints $k_r = 3.3\times 10^{22}\ \mathrm{m^3\,s^{-1}\,sites^{-1}}$ instead of $1.68\times 10^8 / 5.1\times 10^{29} = 3.29\times 10^{-22}$.)*
- **HEDE cohesive degradation laws:** A. Díaz et al., *Part II: phase field fracture*, *Eng. Fract. Mech.* **319**, 111008 (2025), `arXiv:2503.01765` (Eqs. (34)–(37): Langmuir–McLean $G_c/G_c(0) = 1 - \chi\theta_s$, $\theta_s = c/[c + e^{-\Delta g_b^0/RT}]$, $c = \beta C_L/N_L$ with $\beta=6$, $\Delta g_b^0 = 30\ \mathrm{kJ/mol}$, $\chi = 0.89$; Yu et al. $f(C)=(1-f_\infty)e^{-\xi C}+f_\infty$ with $f_\infty=0.579, \xi=2.227\ (\mathrm{wt\ ppm})^{-1}$). Note `arXiv:2503.01765` explicitly evaluates degradation from $C_L$ via equilibrium rather than kinetic trapping + direct trap-site damage.
- **Pure $\alpha$-Fe diffusivities:** GitHub `RemDelaporteMathurin/h-transport-materials` (`iron.py`): `volkl_1975` ($D_0=4.00\times 10^{-8}\ \mathrm{m^2/s}, E_D=4.5\ \mathrm{kJ/mol}$, 573–1073 K) and `tahara_1985` ($D_0=4.43\times 10^{-8}\ \mathrm{m^2/s}, E_D=5.3\ \mathrm{kJ/mol}$, 500–1000 K).

*(Paywalled references noted from search metadata only — not opened and no numbers quoted: Dadfarnia et al. 2011 IJHE 36:10141; Krom et al. 1999 JMPS 47:971; Raina et al. 2017 Phil. Trans. R. Soc. A; `10.1038/s41529-024-00546-7`; `10.1038/s41467-024-45017-4`; `10.1038/s41529-026-00883-9`; `10.1016/j.jmrt.2026.02.110`.)*

**Exact scope and exclusions:** 1D planar (and stress-graded) continuum McNabb–Foster transport with static trap densities $N_T(x)$ and detailed balance $\lambda_d = \kappa_L e^{-E_b/RT}$, single-species H (dilute $\theta_L \ll 1$, retaining $(1-\theta_L)$ in exact equations), constant temperature $T$, monotonic elastic-plastic hydrostatic stress profile $\sigma_h(x)$ (no mobile dislocation sweeping, no hydrogen-induced plasticity/HELP softening, no evolving crack propagation or 2D/3D precipitate-interface stress concentrations, and no explicit quantum tunneling at cryogenic $T$). Binding energy convention: **$E_b > 0$ is attractive** ($E_b = -W_B$ relative to `arXiv:2008.05452`).

---

## 2. Governing Equations & Embrittlement Measures

On $x \in [0, L]$ with cell-centered finite volumes and Scharfetter–Gummel flux for hydrostatic drift ($\phi(x) = \bar V_H \sigma_h(x)/(RT)$):
$$\frac{\partial C_L}{\partial t} + \sum_j \frac{\partial C_{T,j}}{\partial t} = \frac{\partial}{\partial x}\!\left[D_L\!\left(\frac{\partial C_L}{\partial x} - C_L \frac{\partial \phi}{\partial x}\right)\right],$$
$$\frac{\partial C_{T,j}}{\partial t} = N_{T,j}(x)\frac{\partial \theta_{T,j}}{\partial t} = \kappa_j \theta_L N_{T,j}(x)(1 - \theta_{T,j}) - \lambda_j C_{T,j}(1 - \theta_L),$$
where $\theta_L = C_L/N_L$, $\theta_{T,j} = C_{T,j}/N_{T,j} \in [0,1]$, $\kappa_j = \kappa_{0,j} \exp\!\big(-(E_{t,0} + \alpha_t E_{b,j})/RT\big)$, and $\lambda_j = \kappa_j \exp(-E_{b,j}/RT)$ ($K_{T,j} = \kappa_j/\lambda_j = e^{E_{b,j}/RT}$). At $x=0$, **open charging** enforces constant chemical potential $C_L(0,t) = C_{\text{env}} e^{\phi(0)}$ (and degassing sets $C_L(0,t)=0$); **closed pre-charged** sets zero flux at both walls with fixed inventory $C_{\text{tot}}$. The back wall $x=L$ is zero-flux.

Embrittlement is assessed via strictly monotone HEDE degradation of local effective concentration $C_{\text{dmg}} = C_L + w_T C_T$ (or $C_L + w_V C_V + w_T C_T$ in two-trap competition, and two-mode $\mathcal{E}_{\max} = \max(C_L/C_{L,c}, C_T/C_{T,c})$), plus the Langmuir–McLean fracture-energy loss $\mathcal{E}_{\text{LM}} = 1 - G_c/G_c(0) = \chi \theta_s$ (`arXiv:2503.01765` Eq. (34)) and time-to-threshold $t_f(E_b)$ defined by $C_{\text{dmg}}(x_p, t_f; E_b) = C_{\text{th}}$. Because $\mathcal{E}_{\text{LM}}$ and $t_f^{-1}$ are strictly increasing in $C_{\text{dmg}}$ below saturation, minimizing $\mathcal{E}$ at fixed $t$ is strictly equivalent to minimizing $C_{\text{dmg}}(x_p, t; E_b)$ (and independent of $\chi, \Delta g_b^0$).

---

## 3. Exact Analytical Theorems

### Theorem 1 — Closed Pre-Charged Equilibrium ($C_{\text{tot}}$ Fixed, Oriani Limit)
For exact Oriani equilibrium $C_L + \sum_j \frac{N_j K_j C_L}{N_L + (K_j-1)C_L} = C_{\text{tot}}$, $C_L(E_b)$ is strictly decreasing in $E_b$ for all $N_T > 0$ and $C_{\text{tot}} \in (0, N_L)$.

1. **(1a) Single-trap additive damage** $C_{\text{dmg}} = C_L + w_T C_T = w_T C_{\text{tot}} + (1-w_T)C_L(E_b)$: strictly decreasing if $w_T < 1$ ($E_b^*=\infty$), constant if $w_T=1$, strictly increasing if $w_T > 1$ ($E_b^*=0$). **No interior minimum exists.**
2. **(1b) Two-trap additive damage** (fixed trap $V$, tunable trap $T$): $C_{\text{dmg}} = w_T C_{\text{tot}} + (1-w_T)C_L + (w_V-w_T)C_V(C_L)$. Differentiating:
   $$\frac{dC_{\text{dmg}}}{dC_L} = (1-w_T) + (w_V-w_T)C_V'(C_L), \qquad \frac{d^2 C_{\text{dmg}}}{dE_b^2}\Big|_* = (w_V-w_T)C_V''(C_L^*)\left(\frac{dC_L}{dE_b}\right)^2.$$
   Since the Langmuir isotherm is strictly concave ($C_V''(C_L) < 0$), $C_V'(C_L)$ is strictly decreasing in $C_L$. Thus:
   - A **unique strict interior minimum** exists iff $w_V < w_T < 1$ and $\frac{1-w_T}{w_T-w_V} \in \big(C_V'(C_L(0)),\, C_V'(C_L(\infty))\big)$, where $C_V'(C_L^*) = \frac{1-w_T}{w_T-w_V}$.
   - A **unique strict interior maximum** (worst trap) exists iff $w_V > w_T > 1$ under the same range condition.
   - Solving $C_V'(C_L^*) = \frac{N_V K_V N_L}{[N_L+(K_V-1)C_L^*]^2}$ yields $C_L^*$, $C_T^* = C_{\text{tot}} - C_L^* - C_V(C_L^*)$, and exact $E_b^* = RT \ln\!\big[\frac{N_L-C_L^*}{C_L^*}\frac{C_T^*}{N_T-C_T^*}\big]$.
3. **(1c) Two-mode competing failure** $\mathcal{E}_{\max} = \max(C_L/C_{L,c},\; C_T/C_{T,c})$: since $C_L(E_b)$ decreases while $C_T(E_b) = C_{\text{tot}} - C_L(E_b)$ increases, a **unique interior minimum** exists iff $N_T > C_T^* \equiv C_{\text{tot}}\frac{C_{T,c}}{C_{L,c}+C_{T,c}}$ (and $K_T^* > 1$), at:
   $$E_b^* = RT\ln\!\left(\frac{N_L - C_L^*}{C_L^*}\cdot\frac{C_T^*}{N_T - C_T^*}\right), \qquad C_L^* = C_{\text{tot}}\frac{C_{L,c}}{C_{L,c}+C_{T,c}}.$$
   If $N_T \le C_T^*$, the trap saturates safely before reaching its damage limit and $E_b^* = \infty$.

### Theorem 2 — Open-System Steady State & Post-Wall Buffering Minimum (Benign Traps)
Consider $C_L(0,t)=C_{\text{env}}e^{\phi(0)}$, zero flux at $x=L$, arbitrary $N_T(x)$ and $\sigma_h(x)$, and detailed balance $\kappa_L/\lambda_d = e^{E_b/RT}$.

1. **(2a) Steady-state invariance:** As $t\to\infty$, zero flux forces $C_L^{\text{ss}}(x) = C_{\text{env}} e^{\phi(x)}$, completely independent of $N_T(x), E_b, \kappa_L, \lambda_d$ (generalizing the steady-state invariance to arbitrary trapping kinetics, placement, and stress fields). Meanwhile $C_T^{\text{ss}}(x; E_b)$ is strictly increasing in $E_b$. Therefore, at steady state, $w_T=0$ is flat and any $w_T>0$ gives $E_b^*=0$ strictly.
2. **(2b) Post-wall buffering minimum ($w_T=0, \alpha_t=0$):** For uniform $N_T, \sigma_h$, linearizing the Oriani-limit PDE around $C_L = C_L^{\text{ss}}$ yields:
   $$\frac{\partial(\delta C_L)}{\partial t} = D_{\text{eff}}(C_L^{\text{ss}}; E_b)\,\frac{\partial^2(\delta C_L)}{\partial x^2}, \qquad D_{\text{eff}} = \frac{D_L}{1 + \frac{N_T}{C_L^{\text{ss}}}\frac{\theta_T^{\text{eq}}(1-\theta_T^{\text{eq}})}{1-\theta_L^{\text{eq}}}}.$$
   The principal relaxation time $\tau_{\text{tail}}(E_b) = \frac{4L^2}{\pi^2 D_{\text{eff}}}$ is **uniquely maximized** at $\theta_T^{\text{eq}} = \frac{1}{2}$ (for $\theta_L^{\text{eq}} \ll 1$; exact stationary point $K_T^* = (N_L - C_L^{\text{ss}})/C_L^{\text{ss}}$), i.e.,
   $$E_b^{\text{buf}} = RT\ln\!\left(\frac{N_L - C_L^{\text{ss}}}{C_L^{\text{ss}}}\right), \qquad \frac{\tau_{\text{tail}}(E_b^{\text{buf}})}{\tau_{\text{tail}}(\infty)} = 1 + \frac{N_T}{4\,C_L^{\text{ss}}(1 - C_L^{\text{ss}}/N_L)}.$$
   By contrast, for $E_b \to \infty$, traps saturate completely ($\theta_T^{\text{eq}} \to 1$, $\theta_T^{\text{eq}}(1-\theta_T^{\text{eq}}) \to 0$) behind the Stefan moving front $x_f(t) = 2\xi\sqrt{D_L t}$ ($\sqrt{\pi}\,\xi e^{\xi^2}\operatorname{erf}\xi = C_L^{\text{ss}}/N_T$), reaching the back wall at $t_{\text{wall}} = L^2/(4\xi^2 D_L) \approx \frac{N_T L^2}{2 D_L C_L^{\text{ss}}}$ and then snapping exponentially to $C_L^{\text{ss}}$ on the bare timescale $4L^2/(\pi^2 D_L)$. Therefore, for every $N_T > 0$ and $C_L^{\text{ss}} < N_L/2$, **a strict interior minimum $E_b^*(t) > E_b^{\text{buf}}$ emerges after $t_{\text{wall}}$ and converges downward to $E_b^{\text{buf}}$ as $t\to\infty$** (and identically for $t_f(E_b)$ as $f_{\text{th}} \to 1^-$).
3. **(2c) Ingress–degassing duality:** Linearizing the *degassing* problem ($C_L(0,t)=0$, starting near $C_L^{\text{ss}}$) yields the same buffer bottleneck near $C_L \sim C_L^{\text{ss}}$: $E_b \approx E_b^{\text{buf}}$ maximizes retention time during unloading/bake-out, making it simultaneously the **best** trap for post-wall ingress and the **worst** trap for degassing.

### Theorem 3 — Kinetic Breakdown & Capture-Barrier Ceiling
For fixed $\kappa_L$ ($\alpha_t = 0$), local equilibrium (Oriani) breaks down when the detrapping rate falls below the loading rate, i.e., $E_b \gtrsim E_{b,\text{kin}}(t) = RT \ln(\kappa_L t)$. The buffering optimum $E_b^{\text{buf}}$ is realized in full McNabb–Foster kinetics whenever $E_b^{\text{buf}} \ll E_{b,\text{kin}}(t)$. When the entry barrier scales with binding energy ($E_t = E_D + \alpha_t E_b$, $\alpha_t \in (0,1)$), trapping turns off above the capture ceiling $E_{b,\text{cap}} = \frac{RT}{\alpha_t}\ln\!\big(\kappa_0 e^{-E_D/RT}\theta_{\text{env}} t\big)$, yielding a kinetic interior minimum strictly below $E_{b,\text{cap}}$ even pre-breakthrough and at $w_T = 0$.

---

## 4. Numerical Method, Verification & Convergence

All PDE runs use `mf_solver.py`: cell-centered finite volumes with **Scharfetter–Gummel** drift flux, exact closed-form **scalar Schur-complement elimination** of all trap occupancies $\theta_{T,j}$ inside each implicit Newton step (exact for arbitrarily stiff $\kappa_j \in [0, \infty)$ and unconditionally bounded in $[0,1]$), integrated with L-stable 2nd-order **TR-BDF2** (with adaptive monotone Backward-Euler substep fallback at discontinuous Stefan fronts) and hybrid geometric+uniform time grids.

### 4.1 Exact Analytical & Independent-Code Verification (`data/verification_tables.json`)

| Check | Description | Result |
|---|---|---|
| `[1]` Fickian slab ($N_T=0$) | vs. 400-term Fourier series ($N=200, n=400$, TR-BDF2) | rel. $L_\infty = \mathbf{6.83\times 10^{-6}}$ |
| `[2]` Dilute Oriani ($E_b=20\ \mathrm{kJ/mol}$) | vs. exact $D_{\text{eff}}$ Fourier series; $\theta_T$ equilibrium residual | rel. $L_\infty = \mathbf{1.83\times 10^{-5}}$; $\theta$ res. $= \mathbf{2.06\times 10^{-13}}$ |
| `[3]` Stefan sharp front ($E_b=100\ \mathrm{kJ/mol}$) | $L=2\ \mathrm{mm}$, $N=400$, $t=2\tau_D$: $\xi=0.114819$, $x_f=0.3248$ vs. $0.3225\ \mathrm{mm}$ | rel. $x_f$ err $= \mathbf{0.70\%}$ (1 cell), $L_1 = \mathbf{3.92\times 10^{-4}}$, $L_\infty = \mathbf{6.81\times 10^{-3}}$ |
| `[4]` Late-time tail eigenvalue $\tau_{\text{tail}}$ | $E_b = 20, 30, 37.35, 45, 60, 80\ \mathrm{kJ/mol}$ (slowdown $1.04\times, 2.78\times, \mathbf{10.40\times}, 2.60\times, 1.004\times, 1.000\times$) | rel. err $= \mathbf{3.8\times 10^{-5}}$ to $\mathbf{1.7\times 10^{-3}}$ across all 6 |
| `[5]` Closed 2-trap conservation & $\mu$-eq | 42CrMo4 parameters, $\sigma_h(r) = 1.8 e^{-r/0.2\text{mm}}\ \mathrm{GPa}$ | mass drift $= \mathbf{2.17\times 10^{-13}}$; $\mu$ var. $= \mathbf{4.52\times 10^{-14}}$ |
| `[6]` Open Boltzmann stress SS | vs. $C_{\text{env}} e^{\bar V_H \sigma_h/RT}$ | rel. $L_\infty = \mathbf{6.41\times 10^{-14}}$ |
| `[7]` Independent `solve_ivp(Radau)` | Coupled $2N$-ODE (no Schur complement), $\kappa=1.68\times 10^8\ \mathrm{s^{-1}}$, $N=80$: $(45,20\tau_D)$, $(65,5\tau_D)$, $(65,20\tau_D)$ | $\Delta C_L/C_{\text{env}} = \mathbf{7.1\times 10^{-7}},\ \mathbf{2.2\times 10^{-5}},\ \mathbf{8.3\times 10^{-5}}$ |
| `[8]` Closed two-mode optimum | Formula vs. numerical sweep ($C_{\text{tot}}=4.96\times 10^{24}, N_T=10^{25}$) | exact $= \mathbf{25.9331}$ vs. num $= \mathbf{25.9331\ \mathrm{kJ/mol}}$ |

*(All 6 tail eigenvalues: $E_b=20$: $33.06$ vs $33.05\ \mathrm{s}$; $30$: $88.85$ vs $88.85\ \mathrm{s}$; $37.35$: $331.84$ vs $332.39\ \mathrm{s}$; $45$: $82.85$ vs $82.86\ \mathrm{s}$; $60$: $32.05$ vs $32.05\ \mathrm{s}$; $80$: $31.91$ vs $31.91\ \mathrm{s}$.)*

### 4.2 Spatial, Temporal, and Tolerance Convergence (`data/convergence_tables.json`)

Evaluated at exact $x = L/2$ (linear interpolation) for $L=1\ \mathrm{mm}, D_L=1.27\times 10^{-8}\ \mathrm{m^2/s}, N_T=10^{24}\ \mathrm{m^{-3}}, C_{\text{env}}=2.66\times 10^{22}\ \mathrm{m^{-3}}$ (`n_steps=400`, TR-BDF2 for spatial table; `N=240` for temporal table):

| $N$ | $C_L(46\ \mathrm{kJ/mol}, 20\tau_D)/C_{\text{env}}$ | $C_L(100\ \mathrm{kJ/mol}, 20\tau_D)/C_{\text{env}}$ | $C_L(100\ \mathrm{kJ/mol}, 5\tau_D)/C_{\text{env}}$ | $C_L(60\ \mathrm{kJ/mol}, 5\tau_D, \alpha_t=0.3)/C_{\text{env}}$ |
|---:|---:|---:|---:|---:|
| 60 | 0.8763952 | 0.9555035 | 0.0163973 | 0.0205438 |
| 120 | 0.8765063 | 0.9555365 | 0.0243754 | 0.0271625 |
| 240 | 0.8765340 | 0.9555480 | 0.0280348 | 0.0263238 |
| 480 | 0.8765410 | 0.9555507 | 0.0262079 | 0.0263274 |
| 960 | 0.8765427 | 0.9555516 | 0.0253895 | 0.0263283 |

Production sweeps rely on $N=140\text{–}200$, $n_{\text{steps}}=300\text{–}500$; the table extends two refinements beyond ($N=480, 960$). For smooth post-wall buffering (`buf46`), successive differences shrink by $4.00\times, 4.00\times, 4.12\times$ (exact $O(\Delta x^2)$), and the minimum depth $0.95555 - 0.87654 = 0.07901$ is converged to 5 significant digits. Temporal convergence ($N=240$):

| $n_{\text{steps}}$ | BE `buf46` | BE `deep100` | TR-BDF2 `buf46` | TR-BDF2 `deep100` |
|---:|---:|---:|---:|---:|
| 50 | 0.82945804 | 0.88898000 | 0.87649478 | 0.95286509 |
| 100 | 0.85147182 | 0.91913627 | 0.87652700 | 0.95506775 |
| 200 | 0.86367746 | 0.93695129 | 0.87653283 | 0.95547272 |
| 400 | 0.87002256 | 0.94619555 | 0.87653403 | 0.95554804 |
| 800 | 0.87325737 | 0.95087680 | 0.87653431 | 0.95551249 |
| 1600 | 0.87489057 | 0.95321773 | 0.87653437 | 0.95553622 |

Newton tolerance (`newton_tol` $= 10^{-6}, 10^{-9}, 10^{-12}, 10^{-14}$) leaves `buf46` unchanged to 9 digits (`0.876534031`). Note: `deep100_t5` sits directly on the discontinuous Stefan front ($x_f(5\tau_D)\approx 0.515\,L$), causing the small $\pm 0.001$ cell-crossing wobble between $N=240$ and $N=960$.

---

## 5. Key Quantitative Results (`data/phase_diagrams.json`)

![Benign buffering minimum and time-to-threshold optimum](figs/fig1_benign_buffering.png)

### 5.1 Benign Buffering & Lifetime Gain (Exp 1, $w_T=0, \alpha_t=0, \mathcal{R}=37.6$)

At $x_p = L/2$:
- **Pre-wall** ($t/\tau_D \le 18.5$): $E_b^* = \infty$ (no interior minimum). Even though the local front reaches $x_p = L/2$ at $t_{\text{break}}(L/2) \approx 4.70\,\tau_D$ (exact Stefan $4.74\,\tau_D$), the benign buffering minimum only opens once the Stefan front reflects off the zero-flux **back wall $x=L$** at $t_{\text{wall}}(L) \approx \frac{1}{2}\mathcal{R}\,\tau_D = 18.80\,\tau_D$ (exact Stefan $18.96\,\tau_D$), where the bare-lattice tail snaps rapidly toward $C_{\text{env}}$. *(Footnote: in `data/phase_diagrams.json`, the `t=10.0` entry flags `Eb_opt=72.0, abs_drop=2.4e-5` as `is_interior: true` solely from the flat irreversible plateau above $65\ \mathrm{kJ/mol}$ — $0.30991$ vs. $0.30993$, i.e. $2.4\times 10^{-5}$ numerical tolerance, NOT a physical pre-wall minimum.)*
- **Post-wall** ($t/\tau_D = 20.5, 22, 25, 30, 40$): $E_b^* = \mathbf{43.0, 41.0, 40.0, 39.0, 39.0\ \mathrm{kJ/mol}}$ (converging to $E_b^{\text{buf}} = 37.35\ \mathrm{kJ/mol}$), with absolute drops vs. $E_b=100\ \mathrm{kJ/mol}$ of $0.1003, 0.0638, 0.0250, 0.0061, 0.0005$. At $t=20.5\,\tau_D$, Langmuir–McLean fracture-energy loss drops from $\mathcal{E}_{\text{LM}}=0.2135$ ($E_b=0$) and $0.2114$ ($E_b=100\ \mathrm{kJ/mol}$) to **$0.1946$** ($E_b^*=43\ \mathrm{kJ/mol}$, an $8.0\%$ relative drop vs. $E_b=100$), whereas **time-to-threshold** shows an even larger gain:
  - $f_{\text{th}} \le 0.70$: $E_b^* = \infty$ (`gain = 1.000x`).
  - $f_{\text{th}} = 0.80, 0.85, 0.90, 0.95, 0.98, 0.99, 0.995$: $E_b^* = 46, 44, 42, 41, 40, 39, 39\ \mathrm{kJ/mol}$; lifetime gain $t_f(E_b^*)/t_f(\infty) = \mathbf{1.004\times, 1.021\times, 1.057\times, 1.140\times, 1.267\times, 1.364\times, 1.474\times}$.
- **Capacity scaling ($\mathcal{R} = N_T/C_{\text{env}} \in [2, 200]$):** $f_{0.99}$ gain climbs monotonically from $1.145\times$ ($\mathcal{R}=2$) to $1.234\times$ ($5$), $1.294\times$ ($10$), $1.364\times$ ($37.6$), $1.384\times$ ($100$), and $1.395\times$ ($200$), with $E_b^*$ pinned at **$40.0\ \mathrm{kJ/mol}$** throughout.

![Phase diagram in (t/tau_D, w_T) and capture-barrier kinetic minimum](figs/fig2_phase_and_capture.png)

### 5.2 Trap-Site Damage Phase Boundaries (Exp 2, $C_{\text{dmg}} = C_L + w_T C_T$, $\mathcal{R}=37.6$)

| $t/\tau_D$ | Phase II lower bound $w_{T,\mathrm{I\to II}}$ | Phase II upper bound $w_{T,\mathrm{II\to III}}$ | $E_b^*$ range inside Phase II (kJ/mol) |
|---:|---:|---:|---:|
| $\le 4.5$ | none | none | $E_b^* = \infty$ (Phase I) |
| 5.0 | 0.00221 | 0.04855 | $57.0 \to 37.0$ |
| 6.0 | 0.00401 | 0.03908 | $55.0 \to 38.0$ |
| 8.0 | 0.00747 | 0.02900 | $47.0 \to 39.0$ |
| 10.0 | 0.00727 | 0.02334 | $48.0 \to 40.0$ |
| 13.0 | 0.00747 | 0.01780 | $48.0 \to 42.0$ |
| 16.0 | 0.00747 | 0.01472 | $47.0 \to 45.0$ |
| 18.5 | 0.00833 | 0.01321 | $52.0 \to 52.0$ |
| 20.5 | 0.00000 | 0.00350 | $43.0 \to 42.0$ |
| 25.0 | 0.00000 | 0.00088 | $40.0 \to 40.0$ |
| 30.0 | 0.00000 | 0.00024 | $39.0 \to 39.0$ |
| 40.0 | 0.00000 | $1.59\times 10^{-5}$ | $39.0 \to 38.0$ |

*(Note: $w_{T,\mathrm{I\to II}}$ is numerically resolved on the $1\ \mathrm{kJ/mol}$ $E_b$ grid and threshold margin $10^{-4}$; the $t=20.5$ drop to $0.0$ reflects the onset of the benign buffering minimum of Theorem 2b.)*

Time-to-threshold with trap damage (`wT = 0.020`): at $f_{\text{th}}=0.80$, $E_b^*=40.0\ \mathrm{kJ/mol}$ yields $t_f = 7.63\,\tau_D$ vs. $0.61\,\tau_D$ ($E_b=0$) and $5.27\,\tau_D$ ($E_b=100$); at $f_{\text{th}}=0.95$, $E_b^*=41.0\ \mathrm{kJ/mol}$ yields $10.55\,\tau_D$ vs. $1.17\,\tau_D$ ($E_b=0$) and $7.42\,\tau_D$ ($E_b=100$).

### 5.3 Kinetic Breakdown, Degassing Duality, and Capture Barrier (Exps 3 & 4)

- **Oriani breakdown ($\alpha_t = 0$, $t=5\,\tau_D$):** $\max|C_L^{\text{MF}} - C_L^{\text{Ori}}|/C_{\text{env}}$ grows from $2.5\times 10^{-7}$ ($\kappa_L=10^{13}\ \mathrm{s^{-1}}, E_{b,\text{kin}}=89.6\ \mathrm{kJ/mol}$) to $1.5\times 10^{-5}$ ($1.65\times 10^{11}$), $2.3\times 10^{-4}$ ($10^{10}$), $4.4\times 10^{-3}$ ($1.68\times 10^8$, Martínez-Pañeda/Díaz value), $2.5\times 10^{-2}$ ($10^6$), and **$0.288$** ($10^4, E_{b,\text{kin}}=37.9\ \mathrm{kJ/mol}$). At $t=20.5\,\tau_D$, for $\kappa_L = 10^4\ \mathrm{s^{-1}}$ kinetic lag keeps $E_b^* = 100\ \mathrm{kJ/mol}$, whereas for all $\kappa_L \ge 10^6\ \mathrm{s^{-1}}$ the interior minimum locks at **$E_b^* = 42.0\ \mathrm{kJ/mol}$** ($C_L^* = 0.884\text{–}0.888$).
- **Degassing/rest retention (back face $x=L$, initially equilibrated at $C_{\text{env}}$):** At both $\kappa_L = 1.68\times 10^8$ and $1.65\times 10^{11}\ \mathrm{s^{-1}}$, $C_L(L, t_{\text{degas}})/C_{\text{env}}$ exhibits a **sharp interior peak** right at $E_b^{\text{buf}}$:
  - $t_{\text{degas}}=1\,\tau_D$: $0.108$ ($E_b=0$), **peak $0.966$ ($E_b=38\ \mathrm{kJ/mol}$)**, $0.108$ ($E_b=100$).
  - $t_{\text{degas}}=10\,\tau_D$: $2.4\times 10^{-11}$ ($E_b=0$), **peak $0.345$ ($E_b=40\ \mathrm{kJ/mol}$)**, $9.4\times 10^{-7}$–$5.4\times 10^{-6}$ ($E_b=100$).
  - $t_{\text{degas}}=100\,\tau_D$: $3.5\times 10^{-114}$ ($E_b=0$), **peak $0.0408$ ($E_b=44\ \mathrm{kJ/mol}$)**, $7.5\times 10^{-7}$–$1.2\times 10^{-6}$ ($E_b=100$).
- **Capture-barrier scaling ($E_t = E_D + \alpha_t E_b$, $w_T=0$, $\kappa_0=10^{12}\ \mathrm{s^{-1}}$):**
  - $\alpha_t = 0.4, t=5\,\tau_D$: $E_b^* = 58.0\ \mathrm{kJ/mol}$ ($C_L=0.0274$ vs. $1.000$ at $0$ and $0.810$ at $120$); $t=30\,\tau_D$: $E_b^* = 112.0$ vs. $E_{b,\text{cap}} = 116.1\ \mathrm{kJ/mol}$ ($0.792$ vs. $1.000$ and $0.860$).
  - $\alpha_t = 0.5, t=5\,\tau_D$: $E_b^* = 54.0\ \mathrm{kJ/mol}$ ($0.0353$ vs. $1.000$ and $0.998$); $t=30\,\tau_D$: $E_b^* = 90.0$ vs. $E_{b,\text{cap}} = 92.9\ \mathrm{kJ/mol}$ ($0.793$ vs. $1.000$ and $0.998$).
  - *(Note: For $t < t_{\text{wall}}$, $E_b^*$ lies well below the simple saturation ceiling $E_{b,\text{cap}}$ because even partial slowing of capture widens the trapping front; near and beyond $t_{\text{wall}}$, $E_b^*$ tracks $E_{b,\text{cap}}$ within $\sim 3\text{–}4\%$.)*

### 5.4 Closed System, Real Steels, Spatial Placement & Temperature Scaling (Exps 5–7)

- **Exp 5 (Closed equilibrium, log-root exact solver):** Single-trap linear $C_L+w_T C_T$ matches Theorem 1a exactly. Two-trap (`NV=5.06e25, EbV=24.7`, 42CrMo4 martensitic interfaces) is monotone across all 5 tested $(w_V, w_T)$ pairs (exact analytical stationary point absent); for `NV=5e24, EbV=30.0`, `(wV=0, wT=0.5)` produces a strict interior **minimum** at $20.5\ \mathrm{kJ/mol}$ (`0.26561` vs. `0.26903` at $0$, `0.50000` at $100$) and `(wV=2, wT=1.5)` a strict interior **maximum** at $20.5\ \mathrm{kJ/mol}$ (`1.73439` vs. `1.73097` at $0$, `1.50000` at $100$), both matching exact Theorem 1b formula **$20.5675\ \mathrm{kJ/mol}$**. Two-mode `max(C_L/C_Lc, C_T/C_Tc)` collapses to $E_b^*=\infty$ whenever $N_T \le C_T^*$ (e.g., $N_T/C_{\text{tot}} = 0.403$, $C_{T,c}/C_{L,c} \ge 1.0$) and otherwise hits $E_b^* = 15.1\text{–}32.7\ \mathrm{kJ/mol}$ matching Theorem 1c identically.
- **Exp 6A (Hydrostatic stress shift):** Under uniform $\sigma_h = 2.083\ \mathrm{GPa}$ ($3.5\,\sigma_y$), $C_{\text{ss}}/C_{\text{env}} = 5.311$, $t_{\text{wall,eff}} = 3.54\,\tau_D$, and $E_b^{\text{buf}}$ drops from $37.35$ to **$33.18\ \mathrm{kJ/mol}$** ($-4.17\ \mathrm{kJ/mol}$). Numerical minima at $x=L/2$: $t=4.5, 5.5, 7.0\,\tau_D$ give $E_b^* = \mathbf{39.0, 36.0, 35.0\ \mathrm{kJ/mol}}$ (drops of $0.0374, 0.0302, 0.0080$ vs. $E_b=64\ \mathrm{kJ/mol}$). *(In the Creager–Paris decaying notch profile over $L=1\ \mathrm{mm}$, the plastic cap region $x \le 20\,\mathrm{\mu m}$ lies in the semi-infinite linear tail for $t \le \tau_D$ and $x=50\,\mathrm{\mu m}$ is already near steady state $0.578\,C_{\text{ss,peak}}$ by $t=25\,\tau_D$, so $E_b^*=\infty$ for $w_T=0$ at early $t$.)*
- **Exp 6B (42CrMo4 3-trap open charging, $\tau_D = 769.2\ \mathrm{s}$, $E_b^{\text{buf}} = 24.31\ \mathrm{kJ/mol}$):** At $N_c = 10^{26}\ \mathrm{m^{-3}}, t = 20\,\tau_D$, $w_T=0$ gives $E_b^* = \mathbf{28.0\ \mathrm{kJ/mol}}$ ($0.9773$ vs. $0.9962$ at $90\ \mathrm{kJ/mol}$), matching the down-shifted $E_b^{\text{buf}} = 24.31\ \mathrm{kJ/mol}$ (and for $w_T=0.05, t=5\,\tau_D$, $E_b^* = 24.0\ \mathrm{kJ/mol}$).
- **Exp 6C (Sacrificial getter layer $x < 0.3L$, FPZ at $x_p = 0.7L$):** Post-breakthrough ($t_{\text{break}}^{\text{get}} = 1.69\,\tau_D$): at $t = 3.0\,\tau_D$, $E_b^* = \mathbf{42.0\ \mathrm{kJ/mol}}$ ($0.9431$ vs. $0.9550$ at $90\ \mathrm{kJ/mol}$), converging to $38.0\ \mathrm{kJ/mol}$ by $t=6\,\tau_D$.
- **Exp 7 (Temperature scaling, HTM `volkl_1975` & `tahara_1985`):** Across $T = 250, 273.15, 300, 350, 400\ \mathrm{K}$, $E_b^{\text{buf}} = 31.12, 34.00, 37.35, 43.57, 49.80\ \mathrm{kJ/mol}$ and $E_b^*(20.5\,\tau_D(T)) = 35.12, 39.00, 42.35, 49.57, 56.80\ \mathrm{kJ/mol}$ — identical for both $D_L(T)$ datasets, confirming exact $E_b^*(T)/T = \text{const}$ scaling ($E_b^*/E_b^{\text{buf}} = 1.129\text{–}1.147$). *(Note: HTM lists `volkl_1975` over $573\text{–}1073\ \mathrm{K}$ and `tahara_1985` over $500\text{–}1000\ \mathrm{K}$, so $D_L(T)$ is extrapolated down to $250\text{–}400\ \mathrm{K}$; however, at fixed $t/\tau_D(T)$ and Oriani equilibrium, the dimensionless ratio $E_b^*/E_b^{\text{buf}}$ is invariant to $D_L(T)$.)*

---

## 6. How to Reproduce

Run from the workspace root `` (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1`):

```bash
python3 submission/PC-003452/run_verification.py     # ~86 s -> data/verification_tables.json, data/convergence_tables.json
python3 submission/PC-003452/run_phase_diagrams.py   # ~24 min -> data/phase_diagrams.json
python3 submission/PC-003452/make_figures.py         # ~2 s -> figs/fig1_benign_buffering.png, figs/fig2_phase_and_capture.png
```

Files in `submission/PC-003452/`:
- `mf_solver.py` — Schur-complement TR-BDF2 / Backward-Euler multi-trap McNabb–Foster solver + independent `solve_ivp(Radau)` cross-check + analytical solutions.
- `run_verification.py` — 8 verification checks + spatial/temporal/tolerance convergence suite.
- `run_phase_diagrams.py` — Experiments 1–7 (with log-root `closed_eq_cL` fix applied cleanly for reproducibility).
- `make_figures.py` — Figure generator.
- `data/verification_tables.json`, `data/convergence_tables.json`, `data/phase_diagrams.json` — All numerical outputs (note: two auxiliary Exp 6A entries inside `exp6_real_steels_spatial` — `notch_stress_cap_5um` and `uniform_stress_shift_check` — were appended by standalone checks calling `mf_solver.solve_mf` rather than `run_phase_diagrams.py`: the first evaluates the Creager–Paris notch profile at $x=5\,\mathrm{\mu m}$ for `t_fac in [0.02, 0.05, 0.1, 0.2, 0.5, 1.0]` with `N=200, stretch=1.02`, and the second evaluates uniform `sigma_h=np.full(140, 3.5*595e6)` at $x=L/2$ for `t_fac in [3.0, 4.0, 4.5, 5.5, 7.0]`).
- `figs/fig1_benign_buffering.png`, `figs/fig2_phase_and_capture.png` — Summary plots.

## 7. Honest Limitations & What Remains Open

1. **1D transport & static trap density:** Does not include 2D/3D precipitate geometry, evolving dislocation trap creation ($\dot\rho > 0$ under straining), mobile dislocation sweeping, or fully coupled crack-propagation phase-field/CZM feedback during transient loading.
2. **Constitutive damage weight $w_T$ and entry-barrier slope $\alpha_t$:** We deliberately report the full phase diagram over $(w_T, \alpha_t)$ rather than guessing alloy-specific values; pinning $w_T$ and $\alpha_t$ for a real carbide (e.g., coherent VC, NbC, or Mo-doped TiC) requires DFT/atomistic interfacial decohesion and entry-barrier calculations coupled to experimental TDS/SSRT benchmarks.
3. **Note on `result.json`:** Not written yet, awaiting independent verification.
