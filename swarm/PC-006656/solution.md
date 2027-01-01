# Kinetic Stability and Reconnection Onset in Overstretched Thin Current Sheets in Earth's Magnetotail (PC-006656)

## 1. Executive Summary & Scientific Contribution

In Earth's magnetotail, thin current sheets (TCS) with ion-scale half-thickness $L_{\rm TCS} \sim 1\text{--}3\,\rho_{0\perp i}$ embedded inside a wider plasma sheet ($L_H \sim 5\text{--}15\,\rho_{0\perp i}$) persist over tens of Earth radii during substorm growth phases without undergoing the exponential Schindler thickening $L_H(x) \propto \exp(\int B_z dx / (B_0 L_0))$ required of isotropic Harris–Schindler sheets. Weak field-aligned ion pressure anisotropy ($\delta_1 \equiv 1 - T_{i\perp}/T_{i\parallel} > 0$) generates meandering Speiser ions carrying off-diagonal stress $\partial_z P_{xz}$ that balances equatorial magnetic tension $J_y B_z$ and maintains these **overstretched thin current sheets (OTCS)** (Sitnov & Arnold 2022; Zhan et al. 2026).

While Zhan et al. (2026, *ApJ* 1007:107) solved the **1D ($B_z = 0, k_y = 0$)** linear Vlasov–Maxwell tearing problem for Sitnov–Arnold (2022) equilibria—finding that weak ion anisotropy *stabilizes* 1D tearing above $\delta_{1,\rm crit} \approx 0.25$—and Sitnov & Arnold (2025, 2026) explored 2D/3D driven OTCS reconnection onset using PIC simulations, a converged 2D/3D semi-analytical kinetic stability model with finite $B_z(x)$, localized $B_z$-humps (flux accumulation), competing local 3D ($k_y \neq 0$) modes, and a quantitative comparison against observed Earth magnetotail profiles remained open.

We construct and test a self-contained 2D/3D semi-analytical kinetic variational, Lorentz-orbit, and local 3D dispersion framework extending Pellat, Coroniti & Pritchett (1991), Sitnov & Schindler (2010), Merkin & Sitnov (2016), and Zhan et al. (2026) to 2D OTCS with arbitrary $B_z(x)$ profiles (localized $\operatorname{sech}^2$ flux humps and empirical earthward dipolar gradients). Our principal findings—explicitly distinguishing equilibrium/1D-$I_z$ results from **closure-dependent sensitivity estimates** under an assumed finite-$B_z$ chaotic-scattering closure—are:

1. **Overstretching and Off-Diagonal Speiser Stress (§2):** In asymptotic 2D Sitnov–Arnold equilibria ($\delta_2 = 0.2, \tau = T_e/T_i = 0.1, b_{z0} = 0.03, \alpha = 3$), weak ion anisotropy $\delta_1 = 0.10\text{--}0.20$ holds the embedded current half-thickness at $L_{\rm TCS}/\rho_{i,\rm loc} = 1.01\text{--}1.20$ at $\zeta = 30\,L_0$ downtail (versus $4.41$ for isotropic Harris), with off-diagonal Speiser stress supporting **$f_{xz} = \partial_z P_{xz}/(J_y B_z) = 55.8\%\text{--}67.8\%$** of equatorial tension and amplifying the effective flux-tube parameter $C_{d,\rm eff} = V B_z / (\pi L_{\rm eff})$ from $2.27$ to $7.04\text{--}12.58$.
2. **2D Variational Operator, Heuristic Closure Bracket, and Independent Local Finite-$B_z$ Vlasov Orbit-Integral Tests (§3, §5):**
   - We formulate a non-WKB magnetized-electron compressibility operator consistent with vertical force balance $P_{zz}(\zeta,0) = \frac{1}{2}b_{\rm lobe}^2 = \frac{1}{2}e^{-2\delta_2 a}$, with effective adiabatic index $\gamma_{\rm eff}(\delta_1, \tau) = \frac{(1-\delta_1)^{-1} + \frac{5}{3}\tau}{1+\tau}$ (3D bounce-averaged adiabatic electrons $\gamma_e = 5/3$; isothermal Pellat–Coroniti–Pritchett 1991 uses $\gamma_e = 1$, a $6\%$ shift at $\tau = 0.1$).
   - Placing all five local 2D slice kinetic operators ($\mathbf{W}_{{\rm adi},iH}, \mathbf{W}_{{\rm adi},ia}, \mathbf{W}_{{\rm adi},e}, \mathbf{W}_{{\rm res},ia}, \mathbf{W}_{{\rm d}J/{\rm d}A}$) consistently on the $\partial j_0/\partial a_0 = \partial j_{\rm loc}/\partial \hat{a}$ scale with a Liouville-symmetric positive semi-definite (SPD) zero-$\omega$ Speiser shielding matrix $\mathbf{W}_{{\rm res},ia} \succeq 0$ shows a sharp contrast between two ion-orbit closures:
     - **Model I ($f_{\rm cons} = 1$, strict 1D $I_z$-conservation):** Nonlocal Speiser shielding $\mathbf{W}_{{\rm res},ia} > 0$ stabilizes all weakly anisotropic OTCS ($\delta_1 \ge 0.05$) across the entire 2D parameter space tested ($\lambda_{\rm M1} > 0$ even with a strong $B_z$-hump $\alpha = 4$ and late-growth-phase thinning $L_{\rm eff} \approx 2.9\,\rho_i$).
     - **Model II ($f_{\rm cons} = f_{\rm cons}(\kappa_i)$, assumed heuristic chaotic-scattering closure):** Model II blends $\mathbf{W}_{\rm adi} + \mathbf{W}_{{\rm res},ia}$ with the local current-gradient operator $\mathbf{W}_{{\rm d}J/{\rm d}A}$ using weight $f_{\rm cons}(\kappa_i) = \langle e^{-|\Delta\mu|/\mu}\rangle$ measured from 3V-2D RK4 Lorentz trajectories ($1.000$ at $\kappa_i = 0$, $0.600\text{--}0.678$ across $\kappa_i \in [0.12, 0.55]$, $0.519$ at $\kappa_i = 0.77$). Because this scalar mixing rule is **not derived rigorously from the global 2D linearized Vlasov equation**, all Model II instability thresholds and growth times are **sensitivity estimates for an assumed closure**.
     - **Independent Local Finite-$B_z$ Linearized Vlasov Orbit-Integral Tests (§3.3):** To test Model II independently without assuming $f_{\rm cons}(\kappa_i)$, we run two local uniform-$b_z$ open-lobe 3V-2D trajectory calculations on trial profile $a_1(z) = \operatorname{sech}(0.2z)$ ($\delta_1=0.15, \delta_2=0.2, \tau=0.1, k_x=0.08$): (i) a Method-of-Characteristics orbit integral $W_{{\rm res},ia}^{\rm orb}(b_z, k_x, \gamma)$ shows finite-$B_z$ Speiser ejection suppresses 1D resonant shielding strongly at long wavelengths (`ratio = 1.00 -> 0.471 -> 0.245 -> 0.049 -> ~0` for $b_z = 0 \to 0.25$ at $\gamma=0.005$), while also demonstrating substantial $(b_z, k_x, \gamma)$ dependence (`ratio = 0.030, 0.237, 1.620` at $k_x=0.04, 0.08, 0.12$ for $b_z=0.08$); and (ii) a coupled Backward-Liouville static perturbed-Vlasov test (verified by a $\delta_1=0$ null check) yields $W_{\rm free}^{\rm VL} = -0.469 \pm 0.049$ to $-0.570 \pm 0.054$ for exited transient Speiser orbits (and $-0.423 \pm 0.086$ to $-0.539 \pm 0.077$ over all orbits) across $b_z \in [0.06, 0.25]$, lying between Model I ($-0.311$) and local $W_{{\rm d}J/{\rm d}A}$ ($-0.835$) and comparable in magnitude to Model II ($-0.479$ to $-0.520$). Because these checks remain local uniform-$b_z$ slab tests on a fixed trial profile (not a global 2D closed-field-line Vlasov eigenmatrix or PIC runs), they motivate—rather than establish—the Model II closure, and we report full sensitivity sweeps over $f_{\rm cons} \in [0, 1]$ alongside exact marginal weights $f_{\rm cons,crit}$.
   - **Closure-Conditional Finding (§5):** Within this variational model, strict $I_z$ conservation keeps all sheets with $\delta_1 \ge 0.05$ stable, whereas under the assumed Model II closure, uniform-$B_z$ sheets ($\alpha=0$) remain stable for $\delta_1 \ge 0.05$ ($f_{\rm cons,crit} = 0.583\text{--}0.598 < f_{\rm cons}^{\rm M2} \approx 0.71$), while combining reduced $I_z$-shielding ($f_{\rm cons} < f_{\rm cons,crit} \approx 0.62\text{--}0.68$), a localized $B_z$-hump ($\alpha \ge 1\text{--}3$), and thinning ($\delta_2 \gtrsim 0.20\text{--}0.35$) produces tearing/IDMR instability ($\lambda_{\rm M2} = -0.00383, \gamma_{\rm M2} = 1.88\times 10^{-3}\,\Omega_{0i}$ at $\delta_1 = 0.10, \alpha = 3.0$, decaying monotonically to $-0.00038$ at $\delta_1 = 0.30$).
3. **Benchmarks, Discrepancy Accounting & 4-Level Convergence (§4):**
   - We check four published limits and report exact agreement and discrepancies honestly: (i) Zhan et al. (2026) 1D $B_z=0$: matches the monotonic anisotropy-stabilization trend and marginal $\delta_{1,\rm crit} = 0.225$ vs $0.247$ ($\sim 9\%$ lower), while unnormalized energies differ by $3.5\%\text{--}55\%$ (`-0.165` vs `-0.231` at $\delta_1=0.1$, `-0.044` vs `-0.098` at $\delta_1=0.2$) due to our zero-$\omega, k_x\to 0$ SPD approximation and $L^2$-eigenvector normalization; (ii) Lembège–Pellat (1982) / Pellat–Coroniti–Pritchett (1991): uniform-$B_z$ $C_d = 0.999971$ vs exact $1.000000$, with non-WKB $k_x L_0/b_{z0} = 3.50, 2.88, 2.16$ vs asymptotic $\pi = 3.14$ ($11\%\text{--}31\%$ finite-$b_{z0}$ non-WKB shift); (iii) Sitnov & Schindler (2010) / Merkin & Sitnov (2016) Fig. 23a: $C_{d,\rm peak} = 2.278$, ideal-MHD crossing at $C_{d,\rm crit}^2/(5/3) = 1.069$ vs WKB $1.000$ ($6.9\%$ non-WKB shift); (iv) Pritchett et al. (1991) pure ion tearing: fixed-profile $\operatorname{sech}(0.7z)$ yields $\gamma/\Omega_{0i} = 0.122$ at $\tau=0.1$ ($19\%\text{--}28\%$ below $0.15\text{--}0.17$) and $0.162$ at Pritchett et al.'s $\tau=0.2$.
   - Our 4-level 2D convergence audit (`L1` through `L4_beyond` up to $N_x=24, N_z=16, N_a=160, N_q=80, N_\xi=180, N_{\zeta,\rm eq}=19$) achieves **`2.08%`** `L3 -> L4` convergence on $\lambda_{\rm M2}$ (`-0.005770 -> -0.005890`), **`1.0%–1.2%`** on $(E_{\rm adi}, E_{\rm res}, E_{\rm comp})$, and **`1.65%`** sensitivity between Dirichlet and open-earthward Neumann boundary conditions.
   - Every unstable hump-driven 2D tearing/IDMR eigenmode produces a **bipolar $\delta B_z$ signature**: positive $\delta B_z > 0$ (earthward dipolarization front) $4.2\text{--}5.2\,L_0$ earthward of $\zeta_h$, paired with negative $\delta B_z < 0$ (tailward flux reduction / X-line seed) tailward of the earthward flank.
4. **Local 3D ($k_y \neq 0$) Mode Comparison (§6):**
   - Oblique tearing/IDMR cuts off at $k_{y,\max} = \sqrt{-\lambda_{\min}(0)}$ (under Model II at $\delta_1=0.10, \alpha=3.0$: $k_{y,\max}\rho_{0i} = 0.0619$, minimum cross-tail width $L_{y,\min} = \pi/k_{y,\max} = 50.8\,\rho_{0i} \approx 2.39\,R_E$).
   - Local electromagnetic lower-hybrid drift instability (EM-LHDI at $m_i/m_e = 1836$) is suppressed inside the high-$\beta$ OTCS core ($|\xi| \le 1.5\,\rho_{0i}$: $\gamma_{\rm LHDI} \le 0.0020\,\Omega_{0i}$ at $\delta_1 = 0.15$) and confined to the low-$\beta$ plasma-sheet boundary, where anisotropy reduces peak edge growth by **$2.5\times$** ($0.0578 \to 0.0232\,\Omega_{0i}$ for $\delta_1 = 0 \to 0.35$).
   - On the earthward flank of the $B_z$-hump, local 3D kinetic ballooning–interchange (BICI, $\gamma_{\rm BICI} = 0.0148 \to 0.0063\,\Omega_{0i}$) and double-gradient flapping ($\gamma_{\rm flap} = 0.0452 \to 0.0312\,\Omega_{0i}$) grow faster linearly than Model II $k_y=0$ tearing ($\gamma_{\rm tear} = 0.00188 \to 0.00106\,\Omega_{0i}$ at $\delta_1=0.10$), are damped **$2.34\times$** by embedded halo background pressure $P_b/P_{\rm cs} = 0 \to 1$ (vs $1.77\times$ for 2D tearing), and do not linearly produce an equatorial $B_z$ reversal. Thus, **within the set of linear modes evaluated here (2D variational tearing/IDMR plus local WKB EM-LHDI, BICI, and flapping)**, quasi-2D ion-tearing/IDMR ($k_y < k_{y,\max}$) is the only linear mode that directly drives an equatorial $\delta B_z$ reversal capable of changing magnetic topology; global 3D eigenmode coupling and nonlinear feedback from BICI, flapping, or LHDI remain unmodeled.
5. **Closure-Sensitivity Estimates at Observed Earth Magnetotail Distances ($X \in [-12, -35]\,R_E$, §7):**
   - Evaluated on empirical THEMIS/Cluster magnetotail profiles (Artemyev et al. 2013 Models A & B; Artemyev et al. 2011a; Runov et al. 2006; Sitnov et al. 2019) with the observed earthward dipolar slope $\beta_{\rm dip}(X) = -d\ln B_z/d|X|$:
     1. **Early/mid-growth-phase thickness ($L_H = 0.50\,R_E, L_{\rm eff} \approx 5.9\text{--}7.5\,\rho_i$):** At $\alpha = 2.5$, all anisotropic OTCS ($\delta_1 = 0.08\text{--}0.25$) remain stable under **both** Model I and Model II ($\gamma = 0$; Model II $\alpha_{\rm crit}^{\rm M2} = 3.57\text{--}>5.0$ in Model A and $4.09\text{--}>5.0$ in Model B) across $-12$ to $-35\,R_E$, while isotropic sheets are stable at $|X|=12\,R_E$ ($C_d(0)=0.77, \alpha_{\rm crit}>5.0$) and grow slowly ($\tau = 31\text{--}84\,\text{min}$) tailward.
     2. **Intermediate thinning ($L_H = 0.22\,R_E, L_{\rm eff} \approx 4.2\text{--}4.5\,\rho_i \approx 1000\text{--}1500\,\text{km}$):** Stable in Model I; weakly unstable under the assumed Model II closure at $\alpha = 2.5$ with slow growth times $\tau_{\rm grow} = 6.4\text{--}47\,\text{min}$ ($\delta_1=0.10$) and $8.3\text{--}125\,\text{min}$ ($\delta_1=0.15$) across $15\text{--}30\,R_E$.
     3. **Late-growth-phase thinning ($L_H = 0.13\,R_E \implies L_{\rm eff} \approx 2.8\text{--}3.0\,\rho_i \approx 720\text{--}1010\,\text{km}$, matching Runov et al. 2006):** Strict $I_z$-conserving Model I stays stable ($\lambda_{\rm M1} = +0.00043\text{--}+0.00431 > 0$), while instability turns on once the assumed closure weight drops below $f_{\rm cons,crit} = 0.802\text{--}0.908$ ($\delta_1=0.10$) or $0.710\text{--}0.782$ ($\delta_1=0.15$) across $X \in [-15, -30]\,R_E$ at $\alpha = 2.5$. Under the assumed Model II closure ($f_{\rm cons} = 0.58\text{--}0.61$), this yields sensitivity-estimate growth times **$\tau_{\rm grow} = 107\text{--}310\,\text{s}$ (1.8–5.2 min, $\gamma/\Omega_{zn} = 0.03\text{--}0.05$)** for $\delta_1 = 0.10$ and **$176\text{--}406\,\text{s}$ (2.9–6.8 min, $\gamma/\Omega_{zn} = 0.03$)** for $\delta_1 = 0.15$, spanning from $13\text{--}65\,\text{s}$ at the local $dJ_0/dA_0$ bound ($f_{\rm cons}=0$) to $580\text{--}700\,\text{s}$ ($\delta_1=0.10$) or stable / $\sim 2900\,\text{s}$ ($\delta_1=0.15$) at $f_{\rm cons}=0.75$ and $\infty$ at $f_{\rm cons}=1$.

---

## 2. Asymptotic 2D Overstretched Thin Current Sheet (OTCS) Equilibrium

### 2.1 Dimensionless Formulation
Following Sitnov & Arnold (2022) and Zhan et al. (2026), we work in dimensionless tail coordinates $(\zeta, \xi) = (-x_{\rm GSM}/\rho_{0\perp i},\, z_{\rm GSM}/\rho_{0\perp i})$ where $\zeta$ increases **tailward**, $\rho_{0\perp i} = v_{T\perp i}/\Omega_{0i}$ is the thermal ion gyroradius in the reference lobe field $B_{00}$, $\tau = T_e/T_{i\perp}$ is the electron-to-ion temperature ratio, $\delta_2 = \rho_{0\perp i}/L_0$ is the halo embedding parameter (with $L_0 = 1/\delta_2$ the reference Harris scale), and $\delta_1 = 1 - T_{i\perp}/T_{i\parallel} \in [0, 0.4]$ measures weak field-aligned ion anisotropy. The dimensionless vector potential $a = -A_y / (B_{00}\rho_{0\perp i})$ gives $b_x = \partial_\xi a$ and $b_z = \partial_\zeta a$.

Under the 2D asymptotic magnetotail stretching expansion ($\partial_\zeta \ll \partial_\xi$), the 2D Sitnov–Arnold (2022) OTCS equilibrium is constructed in [`otcs_2d_core.py`](file://otcs_2d_core.py) as:
$$a_0(\zeta, \xi) = a_{\rm eq}(\zeta) + \frac{1}{\theta(\zeta)}\int_0^\xi b_{\rm weak1}\!\left(\xi';\,\delta_1,\,\frac{\delta_2}{\theta(\zeta)},\,\tau\right) d\xi', \qquad \theta(\zeta) = \exp\!\big[\delta_2 a_{\rm eq}(\zeta)\big],$$
where $a_{\rm eq}(\zeta) = \int_0^\zeta b_z(s)\,ds$ and $b_{\rm weak1}(\xi;\delta_1,\delta_{2g},\tau)$ is the Sitnov–Arnold (2022) / Zhan et al. (2026) embedded OTCS profile (reducing identically to $\tanh(\delta_{2g}\xi)$ as $\delta_1 \to 0$). The equatorial normal field combines an empirical earthward dipolar slope $\beta_{\rm dip} \ge 0$ with a localized magnetic flux accumulation ($B_z$-hump) of amplitude $\alpha = \Delta B_z/B_{z0}$ and half-width $\ell_h$ centered at $\zeta_h$:
$$b_z(\zeta) = b_{z0}\!\left[\exp\!\big(-\beta_{\rm dip}(\zeta - \zeta_h)\big) + \alpha \operatorname{sech}^2\!\left(\frac{\zeta - \zeta_h}{\ell_h}\right)\right].$$

### 2.2 Overstretching Length and Off-Diagonal Speiser Stress Fraction $f_{xz}$
In an isotropic 2D Schindler sheet ($\delta_1 = 0$), force balance $j_y b_z = -\partial_\zeta P_{\rm iso}$ enforces uniform current-sheet inflation $L_{\rm TCS}(\zeta) = L_H(\zeta) = \theta(\zeta)/\delta_2$. In an OTCS ($\delta_1 > 0$), meandering Speiser ions generate off-diagonal stress $\partial_\xi P_{xz}$ supporting equatorial tension:
$$j_y(\zeta,0)\,b_z(\zeta) = -\left.\frac{\partial P_{xx}}{\partial \zeta}\right|_{\xi=0} - \left.\frac{\partial P_{xz}}{\partial \xi}\right|_{\xi=0}, \qquad f_{xz}(\zeta) \equiv \frac{-\partial_\xi P_{xz}|_0}{j_y(\zeta,0)\,b_z(\zeta)} = 1 - \frac{j_{\rm iso}(\zeta,0)}{j_y(\zeta,0)}.$$

Table 1 (Part 3 of `reproduce.py`, $\delta_2=0.2, \tau=0.1, b_{z0}=0.03, \alpha=3.0, \ell_h=5\,L_0, L_\zeta=60\,L_0$) quantifies overstretching and Speiser off-diagonal stress downtail:

| $\delta_1$ | $L_{\rm TCS}/\rho_{i,\rm loc}$ ($\zeta=0$) | $L_{\rm TCS}/\rho_{i,\rm loc}$ ($\zeta=30\,L_0$) | $L_H/\rho_{i,\rm loc}$ ($\zeta=30\,L_0$) | $f_{xz}(0)$ | $f_{xz}(30\,L_0)$ | $C_{d,\max}$ | $C_{d,\rm eff,\max}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | 4.407 | 4.407 | 5.000 | 0.029 | 0.000 | 2.267 | 2.267 |
| 0.05 | 3.904 | 1.463 | 5.000 | 0.054 | 0.422 | 2.223 | 4.283 |
| 0.10 | 3.484 | 1.197 | 5.000 | 0.068 | 0.558 | 2.185 | 7.036 |
| 0.15 | 3.174 | 1.087 | 5.000 | 0.074 | 0.631 | 2.150 | 9.730 |
| 0.20 | 2.955 | 1.014 | 5.000 | 0.072 | 0.678 | 2.116 | 12.581 |
| 0.30 | 2.680 | 0.908 | 5.000 | 0.049 | 0.734 | 2.049 | 20.636 |

---

## 3. 2D Kinetic Variational Energy Principle, Finite-$B_z$ Lorentz Ion Kinetics & Independent Vlasov Orbit-Integral Tests

### 3.1 Non-WKB 2D Kinetic Energy Functional & Assumed Ion-Orbit Closure Bracket
Extending Laval & Pellat (1964), Schindler (1966, 2007), Pellat, Coroniti & Pritchett (1991), and Zhan et al. (2026) to 2D weakly anisotropic OTCS with magnetized electrons ($k_x \rho_{en} \ll 1$) and meandering ions, the normalized ($\delta W_{\rm code} = 8\pi\,\delta W_{\rm phys}$) quadratic energy functional is:
$$\delta W[a_1] = \delta W_B + \delta W_{\rm free} + \delta W_{\rm comp},$$
where:
1. **Magnetic field-line bending energy:** $\delta W_B = \iint (|\partial_\zeta a_1|^2 + |\partial_\xi a_1|^2 + k_y^2 |a_1|^2)\,d\zeta\,d\xi$.
2. **Non-WKB magnetized-electron + halo compressibility:**
   Canonical momentum $P_{ye}$ conservation ties perturbed electron density to flux-tube volume perturbations $\delta V(a) = \partial_a G(a)$, where $G(a) = \int_{a_0=a} a_1\,\frac{ds}{b}$ and $V(a) = \int_{a_0=a} \frac{ds}{b}$ (evaluated without apex singularity via $\zeta = \zeta_{\rm eq}(a) - u^2$). Enforcing vertical force balance $P_{zz}(\zeta,0) = \frac{1}{2}b_{\rm lobe}^2 = \frac{1}{2}\theta^{-2} = \frac{1}{2}e^{-2\delta_2 a}$ together with quasineutrality between bounce-averaged magnetized electrons and unmagnetized weakly anisotropic ions ($T_{i\parallel} = T_{i\perp}/(1-\delta_1)$) yields:
   $$\delta W_{\rm comp} = \frac{1}{2}\,\gamma_{\rm eff}(\delta_1, \tau)\int da\,\frac{e^{-2\delta_2 a} + p_{\rm bg}}{V(a)}\left|\frac{\partial}{\partial a}\int_{a_0=a} a_1\,\frac{ds}{b}\right|^2, \qquad \gamma_{\rm eff}(\delta_1, \tau) = \frac{(1-\delta_1)^{-1} + \frac{5}{3}\tau}{1+\tau}.$$
   *Electron equation-of-state note:* The $\frac{5}{3}\tau$ numerator term corresponds to 3D bounce-averaged adiabatic magnetized electrons ($\gamma_e = 5/3$). Using strictly isothermal electrons ($\gamma_e = 1$, as in Pellat–Coroniti–Pritchett 1991) replaces $\frac{5}{3}\tau \to \tau$, shifting $\gamma_{\rm eff}$ downward by $6\%$ at $\tau = 0.1$ ($1.061 \to 1.000$ at $\delta_1=0$). Replacing $\gamma_{\rm eff} \to 5/3$ recovers the ideal-MHD MFRI criterion $\gamma(1+p) > C_d^2$ (Merkin & Sitnov 2016; Sitnov et al. 2019 Eq. 6).
3. **Free-energy operator & assumed heuristic finite-$B_z$ closure (Model I vs Model II):**
   Because $b_x(\zeta,\xi) = \theta^{-1} b_{\rm weak1}(\xi;\delta_1,\delta_{2g},\tau)$ and $\tilde{a}_0 = \theta^{-1}\hat{a}(\xi)$ ($\delta_{2g} = \delta_2/\theta$), the equilibrium current satisfies $j_0 = \theta^{-1} j_{\rm loc}$, so $\partial j_0/\partial a_0 = (\theta^{-1}\partial j_{\rm loc})/(\theta^{-1}\partial\hat{a}) = \partial j_{\rm loc}/\partial\hat{a}$ carries no extra $\theta^{-2}$ factor—placing all five local slice operators ($\mathbf{W}_{{\rm adi},iH}, \mathbf{W}_{{\rm adi},ia}, \mathbf{W}_{{\rm adi},e}, \mathbf{W}_{{\rm res},ia}, \mathbf{W}_{{\rm d}J/{\rm d}A}$) on the same physical scale. By Liouville's theorem along closed periodic 1D ($B_z=0$) orbits (where $f_0 = n_{{\rm eq},i} F$ and period $T_p$ are orbit invariants), the zero-$\omega, k_x\to 0$ anisotropic Speiser shielding operator is assembled in strictly symmetric positive semi-definite (SPD) outer-product form:
   $$\left(\mathbf{W}_{{\rm res},ia}^{(z)}\right)_{mn} = \frac{\delta_1}{2\pi^2(1+\tau)}\int d\xi\,n_{{\rm eq},i}\iint dw_y\,dw_z\,T_p\,F\,\bar{g}_m\,\bar{g}_n \succeq 0, \qquad \bar{g}_n \equiv \frac{1}{T_p}\int_0^{T_p} v_y(t)\,\psi_{2n}(z(t))\,dt,$$
   guaranteeing $\lambda_{\min}(\mathbf{W}_{{\rm res},ia}) > 0$ on every quadrature grid (verified at $\delta_1=0.20, \delta_{2g}=0.05, \theta=4$: $\lambda_{\min} = +9.34\times 10^{-6} > 0$).

   At finite $B_z$ ($\kappa_i \equiv (B_z/B_0)\sqrt{L_{\rm eff}/\rho_{0i}} \gtrsim 0.1$), ion orbits are non-integrable and suffer chaotic jumps $\Delta I_z$ at separatrix crossings (Büchner & Zelenyi 1989). Because a full global 2D non-integrable Vlasov orbit-integral matrix cannot be written in closed 1D action–angle form, we parameterize sensitivity to partial loss of 1D $I_z$-conservation via the **assumed heuristic mixing operator**:
   $$\mathbf{W}_{\rm free}(f_{\rm cons}) = f_{\rm cons}\,\big(\mathbf{W}_{\rm adi} + \mathbf{W}_{{\rm res},ia}\big) + (1 - f_{\rm cons})\,\mathbf{W}_{{\rm d}J/{\rm d}A},$$
   where $\mathbf{W}_{{\rm d}J/{\rm d}A} = -\iint (\partial J_0/\partial A_0)|a_1|^2\,d\zeta\,d\xi$ is the local equilibrium current-gradient operator. We compare **Model I** ($f_{\rm cons} = 1$, strict 1D $I_z$-conservation), **Model II** ($f_{\rm cons} = f_{\rm cons}(\kappa_{\rm eff}) = \langle e^{-|\Delta\mu|/\mu}\rangle$, with $\kappa_{\rm eff}$ evaluated consistently at the $C_d$ peak via `kappa_eff_at_Cd_peak`), and **continuous closure-sensitivity sweeps over $f_{\rm cons} \in [0, 1]$** (§5.3, §7.3). We emphasize that the Model II mixing formula with weight $\langle e^{-|\Delta\mu|/\mu}\rangle$ is a **phenomenological closure assumption, not derived from the linearized 2D Vlasov equation**; §3.3 tests it directly against independent local finite-$B_z$ linearized Vlasov orbit-integral calculations. We discretize $a_1(\zeta,\xi) = \sum_{m=1}^{N_x}\sum_{n=0}^{N_z-1} c_{mn}\,\phi_m(\zeta)\,\psi_{2n}(\xi)$ with Fourier sine/cosine modes in $\zeta$ and adaptive even Hermite functions ($\alpha_z = (1+2\delta_1)\delta_2/\theta(\zeta_h)$) in $\xi$, solving $\mathbf{W}_{\rm tot}\mathbf{c} = \lambda\mathbf{c}$ (unstable iff $\lambda_{\min} < 0$).

### 3.2 3V-2D Finite-$B_z$ Lorentz-Force Ion Orbits
In [`otcs_finite_bz_orbits.py`](file://otcs_finite_bz_orbits.py), 3D-velocity RK4 Lorentz trajectories in $\mathbf{B} = (b_{\rm weak1}(z;\delta_1,\delta_2,\tau),\,0,\,b_z)$ (energy conserved to $|\Delta v^2|/v^2 \le 5.4\times 10^{-8}$) measure:

1. **Thermal-Maxwellian chaotic scattering $f_{\rm cons}(\kappa_i) = \langle e^{-|\Delta\mu|/\mu}\rangle$** ($v \in [0.45, 2.25]\,v_{Ti}$, $v^3 e^{-v^2}\sin\alpha_p\cos\alpha_p$ flux weight, $1008$ trajectories per $b_z$; resolution check at $b_z=0.15$: coarse $0.6227$, medium $0.6003$, fine $0.6114$; Fig. 1a):

| $b_z$ | $\kappa_i$ | Thermal $f_{\rm cons}$ | Thermal $\langle|\Delta\mu|/\mu\rangle$ | $f_{\rm trap}$ | Mono-energetic $f_{\rm mono}$ |
|---:|---:|---:|---:|---:|---:|
| 0.000 | 0.0000 | 1.0000 | 0.0000 | 0.0000 | 1.0000 |
| 0.020 | 0.0406 | 0.8165 | 0.2765 | 0.0437 | 0.8331 |
| 0.040 | 0.0811 | 0.7550 | 0.4355 | 0.0276 | 0.7644 |
| 0.060 | 0.1217 | 0.6784 | 0.6094 | 0.0632 | 0.7333 |
| 0.080 | 0.1622 | 0.6730 | 0.5833 | 0.0601 | 0.6016 |
| 0.110 | 0.2231 | 0.6328 | 0.7225 | 0.0386 | 0.8269 |
| 0.150 | 0.3042 | 0.6003 | 0.8137 | 0.0369 | 0.7283 |
| 0.200 | 0.4056 | 0.6052 | 0.8352 | 0.0251 | 0.4872 |
| 0.280 | 0.5678 | 0.6112 | 0.7956 | 0.0325 | 0.6256 |
| 0.380 | 0.7706 | 0.5189 | 1.1041 | 0.0246 | 0.5206 |

2. **Finite-$B_z$ ion Landau/Speiser dissipation $D_i(\gamma, k_x, b_z)$** (resolution check at $b_z=0.06, \gamma=0.01$: coarse $0.05037$, medium $0.04883$, fine $0.04932$; Fig. 1b):

| $b_z$ | $\kappa_i$ | $D_i(0.005)$ | $D_i(0.010)$ | $D_i(0.020)$ | $D_i(0.040)$ | $D_i(0.080)$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.000 | 0.0000 | 0.02689 | 0.05047 | 0.08963 | 0.14522 | 0.20689 |
| 0.030 | 0.0608 | 0.02817 | 0.05238 | 0.09162 | 0.14564 | 0.20455 |
| 0.060 | 0.1217 | 0.02630 | 0.04883 | 0.08528 | 0.13563 | 0.19238 |
| 0.100 | 0.2028 | 0.01849 | 0.03467 | 0.06198 | 0.10371 | 0.16001 |
| 0.160 | 0.3244 | 0.01097 | 0.02090 | 0.03848 | 0.06799 | 0.11542 |
| 0.250 | 0.5069 | 0.00595 | 0.01149 | 0.02167 | 0.03998 | 0.07339 |

Across all 36 $(\gamma, b_z)$ grid points, $D_i$ fits to $\text{RMSE} = 0.00397$ via
$$D_i(\gamma, \kappa_i) = \frac{a_0\,\gamma/(1 + \gamma/\gamma_{\rm sat})}{1 + (\kappa_i/k_D)^{q_D}}, \qquad a_0^{\rm ref}=5.793,\; \gamma_{\rm sat}^{\rm ref}=0.0679,\; k_D=0.335,\; q_D=2.12,$$
solving $D_i(\gamma, \kappa_i) + \gamma^2/(1+\tau) = -\lambda_{\min}$ for $\gamma/\Omega_{0i}$ (`invert_gamma_kin`). *Wavenumber-scaling note:* Rescaling $a_0 \propto k_x^{-1}$ from $k_x^{\rm ref} = 0.08$ matches Lorentz $D_i$ to $10\%\text{--}20\%$ across $k_x\rho_i \in [0.08, 0.16]$, and underestimates $\gamma$ by $\sim 1.6\times$ at longer wavelengths ($k_x\rho_i \approx 0.04$) where finite-$B_z$ gyration caps free-streaming transit time.

![Exact 2D Finite-Bz Lorentz Orbits](figures/fig1_finite_bz_lorentz_orbits.png)

### 3.3 Independent Local Finite-$B_z$ Linearized Vlasov Orbit-Integral Tests of Model II
To test Model II's heuristic mixing operator directly against independent orbit-integral calculations without assuming $f_{\rm cons}(\kappa_i)$, [`otcs_vlasov_closure_test.py`](file://otcs_vlasov_closure_test.py) evaluates two complementary local uniform-$b_z$ open-lobe linearized Vlasov diagnostics on the fixed trial mode $a_1(z) = \operatorname{sech}(0.2 z)\cos(k_x x)$ at $\delta_1 = 0.15, \delta_2 = 0.20, \tau = 0.10, k_x = 0.08$ (where the 1D $b_z=0$ reference gives $W_B = +0.1969$, $W_{\rm free}^{\rm M1} = W_{\rm adi} + W_{{\rm res},ia} = -0.9734 + 0.6627 = -0.3107$, and local $W_{{\rm d}J/{\rm d}A} = -0.8348$):

1. **Test A — Direct Method-of-Characteristics orbit integral $W_{{\rm res},ia}^{\rm orb}(b_z, k_x, \gamma)$ (Fig. 5a):**
   We replace the 1D periodic orbits in the anisotropic resonant shielding term with exact backward 3V-2D RK4 Lorentz trajectories in $\mathbf{B}_0 = (b_{\rm weak1}(z), 0, b_z)$:
   $$W_{{\rm res},ia}^{\rm orb}(b_z, k_x, \gamma) = \frac{\delta_1}{2\pi^2(1+\tau)}\int dz_0\,n_i(z_0)a_1(z_0)\int d^3v_0\,v_{y0} T_p F_0\,\text{Re}\!\int_{-T_{\max}}^0 dt'\,(\gamma + i k_x v_x(t')) e^{\gamma t' + i k_x x(t')} v_y(t') a_1(z(t')).$$
   At $b_z = 0$ this reproduces the finite-$(k_x, \gamma)$ 1D Zhan et al. shielding integral ($+0.5193$ at $\gamma=0.005$, $+0.5259$ at $\gamma=0.015$). At finite $b_z$ (resolution check at $b_z=0.08, \gamma=0.005$: coarse $+0.1257$ vs production $+0.1273$):

| $b_z$ | $\kappa_i$ | $W_{{\rm res},ia}^{\rm orb}(\gamma=0.005)$ | Ratio to $b_z=0$ ($\gamma=0.005$) | $W_{{\rm res},ia}^{\rm orb}(\gamma=0.015)$ | Ratio to $b_z=0$ ($\gamma=0.015$) | Model II $f_{\rm cons}(\kappa_i)$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.000 | 0.000 | $+0.5193$ | $1.000$ | $+0.5259$ | $1.000$ | $1.000$ |
| 0.020 | 0.041 | $+0.5247$ | $1.010$ | $+0.5206$ | $0.990$ | $0.817$ |
| 0.040 | 0.081 | $+0.4290$ | $0.826$ | $+0.4499$ | $0.855$ | $0.755$ |
| 0.060 | 0.122 | $+0.2445$ | $0.471$ | $+0.2994$ | $0.569$ | $0.678$ |
| 0.080 | 0.162 | $+0.1273$ | $0.245$ | $+0.1902$ | $0.362$ | $0.673$ |
| 0.120 | 0.243 | $+0.0252$ | $0.049$ | $+0.0786$ | $0.149$ | $0.625$ |
| 0.160 | 0.324 | $-0.0000$ | $0.000$ | $+0.0387$ | $0.074$ | $0.601$ |
| 0.250 | 0.507 | $-0.0160$ | $-0.031$ | $+0.0061$ | $0.012$ | $0.609$ |

   *Wavenumber dependence ($b_z=0.08, \gamma=0.005$):* At $k_x = 0.04, 0.08, 0.12$, the ratio $W_{{\rm res},ia}^{\rm orb}(0.08)/W_{{\rm res},ia}^{\rm orb}(0)$ varies strongly as **$0.030, 0.237, 1.620$** (reflecting the finite Speiser residence time $\tau_{\rm Sp} \sim \pi/b_z$ relative to $1/(k_x v_x)$ and $b_z=0$ bounce-harmonic cancellations at $k_x=0.12$). Test A confirms that finite-$B_z$ lobe ejection strongly disrupts 1D resonant shielding at long wavelengths ($k_x \lesssim 0.08$), while also demonstrating two key caveats: (a) the suppression depends on $(b_z, k_x, \gamma)$ rather than solely on scalar $\langle e^{-|\Delta\mu|/\mu}\rangle$, and (b) holding 1D $W_{{\rm adi},ia}$ fixed while modifying only $W_{{\rm res},ia}$ is inconsistent at finite $b_z$ where $I_z$ is not conserved along orbits.

2. **Test B — Coupled Backward-Liouville Static Perturbed-Vlasov Test $W_{\rm free}^{\rm VL}(b_z, k_x)$ (Fig. 5b):**
   To evaluate the **coupled** adiabatic + resonant static anisotropic free energy without splitting $W_{{\rm adi},ia}$ and $W_{{\rm res},ia}$ and without any closure assumption (and avoiding exponential Lyapunov blowup of chaotic tangent maps), we trace exact backward 3V-2D trajectories in $\mathbf{B}_0(z) + \epsilon\mathbf{B}_1(x,z)$ to the lobe boundary $|z| = z_{\rm lobe} = 2.8/\delta_2$ ($2000$ stratified importance-sampled velocities/phases per $z$ across $15$ $z$-slices, $T_{\rm cap}=280$) and read off the strictly bounded lobe invariant $\mathcal{I}_{\rm in} = v_{\perp,\rm exit}^2/(B_{\rm exit}/B_{\rm lobe})$ ($\mathcal{I}_{\rm in} \to I_z$ as $b_z \to 0$). The $\delta_1=0$ null test at $b_z=0.15$ gives $W_{iH+e} = -0.53785$ (exact Harris $-\frac{8}{3}\delta_2 = -0.5333$) and $W_{\rm an} = 0.00000$. At $\delta_1=0.15, k_x=0.08$:

| $b_z$ | $\kappa_i$ | $\epsilon$ | $W_{\rm free}^{\rm VL}$ (exited, $\pm 1\sigma$) | $W_{\rm free}^{\rm VL}$ (all orbits, $\pm 1\sigma$) | Model II $W_{\rm free}^{\rm M2}$ | Model I $W_{\rm free}^{\rm M1}$ | Local $W_{{\rm d}J/{\rm d}A}$ | $f_{\rm unexited}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.06 | 0.122 | 0.05 | $-0.4689 \pm 0.0489$ | $-0.5023 \pm 0.1160$ | $-0.4792$ | $-0.3107$ | $-0.8348$ | $0.605$ |
| 0.10 | 0.203 | 0.05 | $-0.4673 \pm 0.0423$ | $-0.4610 \pm 0.1137$ | $-0.4961$ | $-0.3107$ | $-0.8348$ | $0.459$ |
| 0.15 | 0.304 | 0.03 | $-0.5700 \pm 0.0536$ | $-0.4589 \pm 0.1502$ | $-0.5202$ | $-0.3107$ | $-0.8348$ | $0.350$ |
| 0.15 | 0.304 | 0.06 | $-0.5095 \pm 0.0304$ | $-0.4234 \pm 0.0864$ | $-0.5202$ | $-0.3107$ | $-0.8348$ | $0.350$ |
| 0.25 | 0.507 | 0.05 | $-0.5665 \pm 0.0547$ | $-0.5385 \pm 0.0767$ | $-0.5157$ | $-0.3107$ | $-0.8348$ | $0.216$ |

   *Additional Test B convergence & parameter checks at $b_z = 0.15$:*
   - **$T_{\rm cap}$ convergence ($\delta_1=0.15, k_x=0.08, \epsilon=0.06$):** Doubling $T_{\rm cap} = 280 \to 560$ cuts $f_{\rm unexited}$ nearly in half ($0.350 \to 0.194$) while keeping $W_{\rm free}^{\rm VL}$ (exited) steady at $-0.4962 \pm 0.0413$ (vs $-0.5095 \pm 0.0304$) and moving $W_{\rm free}^{\rm VL}$ (all) to $-0.4620 \pm 0.0760$ ($2.0\sigma$ below Model I $-0.3107$).
   - **Longer wavelength ($k_x = 0.04, \delta_1=0.15, \epsilon=0.05$):** $W_{\rm free}^{\rm VL}$ (exited) $= -0.4995 \pm 0.0264$ and (all) $= -0.5368 \pm 0.0905$, consistent with $k_x=0.08$ and Model II ($-0.5202$)—showing weaker $k_x$-sensitivity in the coupled static response than in the uncoupled Test A integral.
   - **Lower anisotropy ($\delta_1 = 0.10, k_x = 0.08, \epsilon=0.05, T_{\rm cap}=280$):** Exited transient Speiser orbits give $W_{\rm free}^{\rm VL} = -0.5435 \pm 0.0247$ (tracking Model II $-0.5287$, well below Model I $-0.3799$ and above local $W_{{\rm d}J/{\rm d}A} = -0.7524$), whereas the all-orbit estimate including the $36.0\%$ unexited/trapped trajectories shifts back to $-0.3807 \pm 0.0798$ (near Model I), underscoring how strongly the net operator depends on the trapped/bouncing ion population.

   *Assessment of Tests A & B:* In Test B, exited transient Speiser orbits ($-0.467$ to $-0.570$, $\pm 0.025\text{--}0.055$, consistent across $\epsilon=0.03/0.06$, $T_{\rm cap}=280/560$, and $k_x=0.04/0.08$) consistently yield static free energies between strict 1D $I_z$-conserving Model I and local $W_{{\rm d}J/{\rm d}A}$, tracking the order of magnitude of Model II (effective implied weight $f_{\rm eff} \approx 0.50\text{--}0.70$). At the same time, the $\delta_1=0.10$ all-orbit shift ($-0.381 \pm 0.080$ vs exited $-0.544 \pm 0.025$) and Test A's $(b_z, k_x, \gamma)$ dependence show that trapped/unexited orbits and global closed-field-line mirroring can alter the net shielding substantially.

3. **Test C — True 2D Inhomogeneous $B_z$-Hump Closed-Field-Line Multi-Bounce Scattering (`otcs_2d_closed_field_orbits.py`):**
   To check the effect of true 2D spatial inhomogeneity and real earthward dipolar mirroring (absent from uniform-$b_z$ open-lobe slabs), we integrate 3V-2D RK4 Lorentz trajectories in the exact divergence-free 2D Sitnov–Arnold + $B_z$-hump field $\mathbf{B}_0(\zeta, \xi) = (\partial_\xi a_0, 0, \partial_\zeta a_0)$ ($\delta_1=0.10, \delta_2=0.20, \tau=0.10, b_{z0}=0.05, \alpha=3.0, \ell_h=3.5 L_0$, with $|\Delta v^2|/v^2 \le 4.1\times 10^{-6}$), measuring the gyrophase-free magnetic moment $\mu_k = v^2/(2 B_{\rm mirror})$ at consecutive earthward mirror points after $k = 1, 2, 3, 4$ neutral-sheet crossings ($90\%\text{--}98\%$ mirroring, $50\%\text{--}65\%$ completing 4 crossings within $T_{\max}=1500$):

| Profile / $\Delta\zeta/L_0$ | $\kappa_{\rm loc}$ | 1D slab $f_{\rm cons}$ | $f_{\rm cons}^{\rm 2D}(1)$ | $f_{\rm cons}^{\rm 2D}(2)$ | $f_{\rm cons}^{\rm 2D}(3)$ | $f_{\rm cons}^{\rm 2D}(4)$ | Mirror frac | 4-cross frac |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Hump $\Delta\zeta = -4 L_0$ | $0.322$ | $0.601$ | $0.771$ | $0.775$ | $0.755$ | $0.777$ | $0.909$ | $0.649$ |
| Hump $\Delta\zeta = -2 L_0$ | $0.617$ | $0.589$ | $0.662$ | $0.665$ | $0.635$ | $0.632$ | $0.936$ | $0.556$ |
| Hump $\Delta\zeta = -1 L_0$ | $0.817$ | $0.519$ | $0.689$ | $0.661$ | $0.674$ | $0.652$ | $0.978$ | $0.594$ |
| Hump $\Delta\zeta = 0$ | $0.983$ | $0.519$ | $0.666$ | $0.674$ | $0.674$ | $0.682$ | $0.933$ | $0.588$ |
| Hump $\Delta\zeta = +2 L_0$ | $0.978$ | $0.519$ | $0.659$ | $0.649$ | $0.629$ | $0.632$ | $0.929$ | $0.546$ |
| Uniform $B_z$ ($\alpha=0$) | $0.173$ | $0.666$ | $0.780$ | $0.763$ | $0.769$ | $0.779$ | $0.916$ | $0.501$ |

   Test C shows two important closed-field-line effects (fine-grid resolution check at $\Delta\zeta=-2 L_0$ with $1008$ trajectories and $dt=0.04$ gives $f_{\rm cons}^{\rm 2D}(1\text{--}4) = 0.668, 0.664, 0.663, 0.667$, within $1\%$ on crossings 1–2): (i) multi-bounce scattering rapidly saturates to a plateau across $k = 1\text{--}4$ crossings rather than decaying exponentially toward zero, and (ii) real 2D dipolar mirroring yields higher preservation ($f_{\rm cons}^{\rm 2D} \approx 0.63\text{--}0.69$ across the hump, $0.76\text{--}0.78$ in uniform $B_z$) than the 1D open-slab lookup ($0.519$ and $0.666$). Compared against the marginal thresholds $f_{\rm cons,crit}$ in Tables 5C and 7C, this higher 2D closed-field-line value places Scan A ($\delta_2=0.20, \alpha=3.0$, $f_{\rm cons,crit} = 0.643\text{--}0.684$) near marginal stability (while keeping $\alpha=0$ strictly stable since $0.77 > 0.583$), and keeps thinned magnetotail sheets ($f_{\rm cons,crit} = 0.802\text{--}0.908$ at $\delta_1=0.10$ and $0.710\text{--}0.782$ at $\delta_1=0.15$) below threshold while shifting estimated growth times upward relative to Model II. Because Tests A–C still do not assemble a full global 2D closed-field-line Vlasov–Maxwell eigenmatrix or PIC simulation, they **do not constitute a derivation or proof of Model II**, and all 2D instability thresholds and magnetotail growth times below are presented explicitly as **closure-dependent sensitivity estimates** alongside full $f_{\rm cons} \in [0, 1]$ sweeps.

![Independent Finite-Bz Vlasov Tests and Closure Sensitivity](figures/fig5_vlasov_closure_test.png)

---

## 4. Benchmarks & 4-Level Convergence Verification

### 4.1 Four Published Limits Checked (Agreement and Discrepancies)

1. **Benchmark 1 — Zhan et al. (2026, *ApJ* 1007:107, Fig. 2e & OSF `10.17605/OSF.IO/R759H`, 1D $B_z=0, \delta_2=0.2, \tau=0.1, k_x\rho_{0\perp i}=0.1$):**

   | $\delta_1$ | $W_{\rm tot}$ (ours, SPD) | $W_B$ | $W_{\rm adi}$ | $W_{{\rm res},ia}$ | $W_{{\rm d}J/{\rm d}A}$ | Zhan+2026 OSF $W_{\rm tot}$ | Difference |
   |---:|---:|---:|---:|---:|---:|---:|---:|
   | 0.0 | $-0.30065$ | $0.23408$ | $-0.53472$ | $+0.00000$ | $-0.52776$ | $-0.31161$ | $+0.011$ ($3.5\%$) |
   | 0.1 | $-0.16546$ | $0.22027$ | $-0.82485$ | $+0.43911$ | $-0.75147$ | $-0.23075$ | $+0.065$ ($28\%$) |
   | 0.2 | $-0.04434$ | $0.21898$ | $-1.12051$ | $+0.85719$ | $-0.91215$ | $-0.09775$ | $+0.053$ ($55\%$) |
   | 0.3 | $+0.13305$ | $0.26519$ | $-1.45432$ | $+1.32218$ | $-1.07598$ | $+0.11137$ | $+0.022$ ($19\%$) |
   | 0.4 | $+0.50017$ | $0.46739$ | $-1.49777$ | $+1.53055$ | $-1.03630$ | $+0.46608$ | $+0.034$ ($7.3\%$) |

   *Accuracy assessment & error separation:* Our zero-$\omega, k_x \to 0$ Hermitian SPD slice operator reproduces the monotonic anisotropy-stabilization trend and critical 1D threshold within $\sim 9\%$ ($\delta_{1,\rm crit} = 0.2250$ vs $0.2467$ from Zhan et al. 2026 OSF `.mat`), **but does not match the unnormalized energies quantitatively at $\delta_1 = 0.1, 0.2$** ($28\%$ and $55\%$ less negative). Part 2 of [`otcs_2d_closed_field_orbits.py`](file://otcs_2d_closed_field_orbits.py) separates the two systematic contributions quantitatively: (i) retaining finite-$(k_x=0.1, \gamma=0.005)$ orbit harmonics shifts $W_{\rm tot}$ downward by $-0.010, -0.013, -0.023, -0.081$ at $\delta_1 = 0.1, 0.2, 0.3, 0.4$ (bringing $\delta_1=0.3, 0.4$ to $+0.095, +0.448$, within $0.016\text{--}0.018$ of Zhan et al.), and (ii) the remaining $+0.056, +0.045$ offset at $\delta_1=0.1, 0.2$ arises from evaluating $W_{\rm tot}$ on the $L^2$-normalized minimum Hermite eigenvector renormalized to $\max|a_1|=1$ rather than Zhan et al.'s broader finite-$\gamma$ shooting eigenmode (which already shifts $\delta_1=0$ from $-0.301$ to $-0.312$).

2. **Benchmark 2 — Lembège–Pellat (1982) / Pellat–Coroniti–Pritchett (1991) ($\delta_1=0, \alpha=0$):**
   Uniform-$B_z$ $C_d = 0.999971$ (exact $1.000000$). Non-WKB 2D variational thresholds: $b_{z0}=0.03 \Rightarrow L_{\rm crit}/L_0=29.89$ ($\lambda_{\rm crit}=59.8\,L_0$ vs Sitnov et al. 2019 $\sim 60\,L$, $k_x L_0/b_{z0}=3.50$ vs asymptotic WKB $\pi=3.14$, $+11\%$); $b_{z0}=0.05 \Rightarrow 21.84$ ($2.88$, $-8\%$); $b_{z0}=0.08 \Rightarrow 18.17$ ($2.16$, $-31\%$, reflecting finite-$b_{z0}$ non-WKB effects).

3. **Benchmark 3 — Sitnov & Schindler (2010) / Merkin & Sitnov (2016) / Sitnov et al. (2019) Fig. 23a ($\varepsilon_1=0.03, \varepsilon_2=0.2, \alpha=3$):**
   $C_{d,\rm peak} = 2.2784$, $C_d^2/(5/3) = 3.115$ at $\Delta\zeta/L_0 = -1.50$, $Q = 0.2221 \implies 2/(\frac{5}{3}Q) = 5.402 > C_d^2/(5/3)$. Ideal-MHD ($\gamma_{\rm eff}=5/3$) 2D eigenvalue crosses zero at $C_{d,\rm crit}^2/(5/3) = 1.069$ vs asymptotic WKB $1.000$ ($+6.9\%$ non-WKB shift).

4. **Benchmark 4 — Pritchett et al. (1991) pure ion tearing ($\delta_2=1.0, k_x L=0.5, B_z=0$):**
   Using the fixed single-scale trial profile $a_1(z) = \operatorname{sech}(0.7z)$ ($W_{\rm free} = -0.6741$) and Lorentz-orbit $D_i(\gamma)$, we obtain $\gamma/\Omega_{0i} = 0.1219$ at $\tau = 0.1$, which is **$19\%\text{--}28\%$ below** Pritchett et al. (1991)'s $\gamma_{\max} \approx 0.15\text{--}0.17$. Part D of [`otcs_vlasov_closure_test.py`](file://otcs_vlasov_closure_test.py) shows that evaluating the same trial profile at Pritchett et al.'s $\tau = T_e/T_i = 0.2$ gives $\gamma/\Omega_{0i} = 0.1615$ (and $0.2800$ at $\tau=1.0$), showing that the discrepancy reflects both the $\tau=0.1$ vs $0.2$ parameter mismatch and the single-scale trial-profile approximation (rather than a self-consistent kinetic eigenmode or PIC dispersion).

### 4.2 Four-Level 2D Convergence Audit & Boundary-Condition Sensitivity
Audited on the flagship thinned OTCS with $B_z$-hump ($\delta_1=0.10, \delta_2=0.30, \tau=0.10, b_{z0}=0.05, \alpha=3.0, \ell_h=4\,L_0, L_\zeta=24\,L_0, f_{\rm cons}=0.60$) across four nested levels including `L4_beyond`:

| Level | $(N_x, N_z)$ | $(N_a, N_q)$ | $(N_\xi, N_{\zeta,\rm eq}, N_v)$ | $\lambda_{\rm M1}$ | $\lambda_{\rm M2}$ | $\lambda_{\rm MHD}$ | $E_B$ | $E_{\rm adi}$ | $E_{\rm res}$ | $E_{\rm comp}$ | $C_{d,\max}$ | Time |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `L1_coarse` | $(10,6)$ | $(64,32)$ | $(96,7,14)$ | $+0.002269$ | $-0.005713$ | $-0.002249$ | $0.00677$ | $-0.04219$ | $0.03100$ | $0.01041$ | $2.0601$ | 4.3s |
| `L2_medium` | $(14,10)$ | $(96,48)$ | $(120,11,16)$ | $+0.002248$ | $-0.005223$ | $-0.001873$ | $0.00664$ | $-0.04056$ | $0.03080$ | $0.01022$ | $2.0594$ | 10.2s |
| `L3_production` | $(18,12)$ | $(128,64)$ | $(144,15,18)$ | $+0.002036$ | $-0.005770$ | $-0.002447$ | $0.00709$ | $-0.04212$ | $0.03210$ | $0.01002$ | $2.0597$ | 34.2s |
| `L4_beyond` | $(24,16)$ | $(160,80)$ | $(180,19,20)$ | $+0.001908$ | $-0.005890$ | $-0.002538$ | $0.00728$ | $-0.04254$ | $0.03244$ | $0.01014$ | $2.0602$ | 74.9s |

- **Convergence (`L3 -> L4`):** $\lambda_{\rm M2}$ converges to **`2.08%`** ($-0.005770 \to -0.005890$), $(E_{\rm adi}, E_{\rm res}, E_{\rm comp})$ converge to **`1.0%–1.2%`**, $\lambda_{\rm MHD}$ to `3.7%`, and $C_{d,\max}$ to `0.02%` (`2.0597 -> 2.0602`).
- **BC sensitivity (`L3`):** Closed Dirichlet ($\lambda_{\rm M1}=+0.002036, \lambda_{\rm M2}=-0.005770$) vs open-earthward Neumann ($\lambda_{\rm M1}=+0.001156, \lambda_{\rm M2}=-0.005865$) shifts $\lambda_{\rm M2}$ by **`1.65%`** with identical stability signs.

---

## 5. 2D Parametric Stability Phase Diagrams, Eigenmode Topology & Closure Sensitivity

### 5.1 Anisotropy $\delta_1$ vs $B_z$-Hump Amplitude $\alpha$ (Scan A)
Figure 2 and the table below (`bz0=0.05, d2=0.20, tau=0.10, ell_h=3.5*L0, L_box=24*L0`) compare Model I ($f_{\rm cons}=1$) against the assumed Model II closure ($f_{\rm cons}(\kappa_{\rm eff})$ at the $C_d$ peak) across $\delta_1 \in [0, 0.30]$ and $\alpha \in [0, 4.0]$:

| $\delta_1$ | $\alpha$ | $\kappa_{\rm eff}$ | $f_{\rm cons}^{\rm M2}$ | $\lambda_{\rm M1}$ | $\gamma_{\rm M1}/\Omega_{0i}$ | $\lambda_{\rm M2}$ | $\gamma_{\rm M2}/\Omega_{0i}$ | $\lambda_{\rm MHD}$ | $\Delta\zeta_{\rm df}/L_0$ | $\Delta\zeta_{\rm xline}/L_0$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | 0.0 | 0.217 | 0.637 | $-0.00034$ | $0.00003$ | $-0.00034$ | $0.00003$ | $+0.00174$ | $-13.0$ | $+11.0$ |
| 0.00 | 2.0 | 0.777 | 0.519 | $-0.00259$ | $0.00146$ | $-0.00259$ | $0.00146$ | $-0.00050$ | $-4.4$ | $+1.0$ |
| 0.00 | 3.0 | 1.049 | 0.519 | $-0.00267$ | $0.00289$ | $-0.00267$ | $0.00289$ | $-0.00074$ | $-4.8$ | $+0.2$ |
| 0.05 | 0.0 | 0.108 | 0.705 | $+0.00213$ | $0.00000$ | $+0.00084$ | $0.00000$ | $+0.00242$ | $-13.0$ | $+11.0$ |
| 0.05 | 2.0 | 0.655 | 0.572 | $+0.00120$ | $0.00000$ | $-0.00275$ | $0.00103$ | $-0.00073$ | $-4.2$ | $+1.0$ |
| 0.05 | 3.0 | 0.872 | 0.519 | $+0.00131$ | $0.00000$ | $-0.00248$ | $0.00159$ | $-0.00051$ | $-5.0$ | $+0.2$ |
| 0.10 | 0.0 | 0.104 | 0.711 | $+0.00325$ | $0.00000$ | $+0.00169$ | $0.00000$ | $+0.00298$ | $-13.0$ | $+7.0$ |
| 0.10 | 2.0 | 0.586 | 0.603 | $+0.00213$ | $0.00000$ | $-0.00078$ | $0.00019$ | $+0.00063$ | $-13.0$ | $+1.0$ |
| 0.10 | 3.0 | 0.775 | 0.519 | $+0.00175$ | $0.00000$ | $-0.00383$ | $0.00188$ | $-0.00202$ | $-4.6$ | $+0.4$ |
| 0.15 | 0.0 | 0.101 | 0.717 | $+0.00420$ | $0.00000$ | $+0.00258$ | $0.00000$ | $+0.00361$ | $-13.0$ | $+2.6$ |
| 0.15 | 3.0 | 0.709 | 0.547 | $+0.00209$ | $0.00000$ | $-0.00264$ | $0.00092$ | $-0.00123$ | $-5.0$ | $+0.2$ |
| 0.20 | 0.0 | 0.099 | 0.722 | $+0.00505$ | $0.00000$ | $+0.00317$ | $0.00000$ | $+0.00406$ | $-13.0$ | $+5.4$ |
| 0.20 | 3.0 | 0.659 | 0.570 | $+0.00237$ | $0.00000$ | $-0.00130$ | $0.00033$ | $-0.00034$ | $-5.2$ | $-0.8$ |
| 0.30 | 0.0 | 0.094 | 0.731 | $+0.00722$ | $0.00000$ | $+0.00554$ | $0.00000$ | $+0.00592$ | $-13.0$ | $+8.0$ |
| 0.30 | 3.0 | 0.582 | 0.605 | $+0.00274$ | $0.00000$ | $-0.00038$ | $0.00007$ | $-0.00001$ | $-5.0$ | $+0.2$ |

Scan A highlights three structural features of this variational model:
1. **Strict $I_z$-conserving Model I stays stabilized by weak anisotropy:** For all $\delta_1 \ge 0.05$, $\lambda_{\rm M1} > 0$ even up to $\alpha = 4.0$ (black marginal contour sits at $\delta_1 \approx 0.01\text{--}0.035$ in Fig. 2a), showing that within the 1D $I_z$-conserving closure weak anisotropy suppresses tearing across all hump amplitudes tested (qualitatively consistent with Zhan et al. 2026 and Sitnov & Arnold 2025).
2. **Closure-dependent instability under Model II ($\alpha = 0$ vs $\alpha > 0$):** At $\alpha = 0$, Model II rises monotonically from $-0.00034$ ($\delta_1=0$) to $+0.00084$ ($\delta_1=0.05$) $\to +0.00554$ ($\delta_1=0.30$), keeping uniform-$B_z$ sheets stable for $\delta_1 \ge 0.05$ under the assumed $f_{\rm cons}(\kappa_{\rm eff}) \approx 0.71$. Adding a localized $B_z$-hump ($\alpha = 1 \to 4$) shifts the cyan marginal boundary in Fig. 2b upward to $\delta_1 = 0.30$ at $\alpha \approx 2.7$, giving Model II sensitivity estimates $\gamma_{\rm M2} = 1.59\text{--}1.88\times 10^{-3}\,\Omega_{0i}$ at $\delta_1 = 0.05\text{--}0.10, \alpha = 3.0$ that decline monotonically with $\delta_1$ ($0.92 \to 0.33 \to 0.07\times 10^{-3}\,\Omega_{0i}$ for $\delta_1 = 0.15 \to 0.20 \to 0.30$).
3. **Bipolar topology-changing eigenmode anatomy:** Every unstable hump-driven eigenmode ($\alpha \ge 2$) produces positive $\delta B_z > 0$ (earthward dipolarization front) centered $4.2\text{--}5.2\,L_0$ earthward of $\zeta_h$ paired with a negative $\delta B_z < 0$ (flux-reduction / X-line seed) trough tailward of the earthward flank, providing the linear signature for equatorial $B_z$ reduction under weak external driving.

![2D Stability Phase Diagram](figures/fig2_2d_stability_phase_diagram.png)

### 5.2 Dependence on Sheet Thickness ($\delta_2$) and $B_z(x)$ Profile ($b_{z0}, \ell_h$) (Scans B & C)
- **Sheet thickness $\delta_2 = \rho_{0\perp i}/L_H$ (Scan B; $\delta_1=0.10, b_{z0}=0.05, \alpha=2.5, \ell_h=4\,L_0$):**
  At thick plasma-sheet embedding $\delta_2 = 0.10$ ($L_H = 10\,\rho_i, L_{\rm eff} = 3.16\,\rho_i$), both Model I ($+0.00054$) and Model II ($+0.00014$) are stable. Thinning across $\delta_2 = 0.15 \to 0.20 \to 0.30 \to 0.40$ ($L_{\rm eff} = 2.98 \to 2.00\,\rho_i$) monotonically lowers $\lambda_{\rm M2}$ ($-0.00187 \to -0.00287 \to -0.00550 \to -0.00874$), increasing Model II $\gamma_{\rm M2}$ by $7.3\times$ from $5.4\times 10^{-4}$ to $3.95\times 10^{-3}\,\Omega_{0i}$ while Model I remains positive ($+0.00062\text{--}+0.00236$).
- **Background normal field $b_{z0}$ (Scan C; $\delta_1=0.10, \delta_2=0.20, \alpha=2.5$):**
  Raising $b_{z0} = 0.02 \to 0.03 \to 0.05 \to 0.08 \to 0.12$ raises $\kappa_{\rm eff}$ ($0.198 \to 2.367$) and reduces $C_{d,\max}$ ($2.402 \to 1.447$). Model II free energy peaks at $b_{z0} = 0.03$ ($\lambda_{\rm M2} = -0.00441$) and approaches marginality at $b_{z0} = 0.12$ ($\lambda_{\rm M2} = -0.00030$), while $\gamma_{\rm M2}$ peaks at $b_{z0} = 0.08$ ($2.00\times 10^{-3}\,\Omega_{0i}$) as higher $\kappa_{\rm eff}$ lowers ion Landau drag before $C_d$-suppression cuts off growth at $b_{z0} = 0.12$ ($7.8\times 10^{-4}\,\Omega_{0i}$).
- **Hump width $\ell_h/L_0 \in [2.0, 12.0]$ (Scan C; $b_{z0}=0.05, \alpha=2.5, L_{\rm box}=30\,L_0$):**
  An intermediate hump width $\ell_h = 5.0\,L_0$ ($C_d = 1.799$) maximizes both $-\lambda_{\rm M2} = 0.00351$ and $\gamma_{\rm M2} = 1.20\times 10^{-3}\,\Omega_{0i}$, bounded by short-$k_x$ line bending at $\ell_h = 2.0\,L_0$ ($\lambda_{\rm M2}=-0.00210$) and declining $C_d$ at $\ell_h = 12.0\,L_0$ ($C_d=1.418, \lambda_{\rm M2}=-0.00060, \gamma_{\rm M2}=1.3\times 10^{-4}\,\Omega_{0i}$).

### 5.3 Scan A Closure-Sensitivity Sweep ($f_{\rm cons} \in [0, 1]$)
Because Model II's weight $f_{\rm cons}(\kappa_{\rm eff})$ is an assumed closure, Table 5C (Part C of [`otcs_vlasov_closure_test.py`](file://otcs_vlasov_closure_test.py)) maps $\lambda_{\min}(f_{\rm cons})$ across $f_{\rm cons} \in [0, 1]$ and finds the exact marginal closure weight $f_{\rm cons,crit}$ (unstable iff $f_{\rm cons} < f_{\rm cons,crit}$):

| $\delta_1$ | $\alpha$ | $f_{\rm cons}^{\rm M2}$ | $f_{\rm cons,crit}$ | $\lambda(0.00)$ | $\lambda(0.50)$ | $\lambda_{\rm M2}$ | $\lambda(0.75)$ | $\lambda(1.00)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.05 | 0.0 | $0.705$ | $0.5979$ | $-0.01139$ | $-0.00105$ | $+0.00084$ | $+0.00112$ | $+0.00213$ |
| 0.10 | 0.0 | $0.711$ | $0.5831$ | $-0.02205$ | $-0.00174$ | $+0.00169$ | $+0.00203$ | $+0.00325$ |
| 0.10 | 2.0 | $0.603$ | $0.6447$ | $-0.02738$ | $-0.00350$ | $-0.00078$ | $+0.00121$ | $+0.00213$ |
| 0.10 | 3.0 | $0.519$ | $0.6843$ | $-0.02650$ | $-0.00442$ | $-0.00383$ | $+0.00078$ | $+0.00175$ |
| 0.15 | 3.0 | $0.547$ | $0.6430$ | $-0.03369$ | $-0.00440$ | $-0.00264$ | $+0.00135$ | $+0.00209$ |
| 0.20 | 3.0 | $0.570$ | $0.6168$ | $-0.03952$ | $-0.00405$ | $-0.00130$ | $+0.00169$ | $+0.00237$ |
| 0.30 | 3.0 | $0.605$ | $0.6179$ | $-0.04865$ | $-0.00496$ | $-0.00038$ | $+0.00193$ | $+0.00274$ |

This table makes the closure sensitivity explicit: in Scan A ($\delta_2=0.20$), stability at $\alpha=0$ requires $f_{\rm cons} > 0.583\text{--}0.598$, while instability at $\alpha=3.0$ requires $f_{\rm cons} < 0.617\text{--}0.684$. At $\delta_1=0.30, \alpha=3.0$, Model II ($0.605$) lies only $0.013$ below $f_{\rm cons,crit}$ ($0.618$), so the high-$\delta_1$ stability boundary in Fig. 2b is directly sensitive to small changes in the assumed closure.

---

## 6. Competing Local 3D ($k_y \neq 0$) Kinetic Instabilities & Mode Comparison

Using [`otcs_3d_modes.py`](file://otcs_3d_modes.py) with unified $\kappa_{\rm eff}$ at the $C_d$ peak and vertical-balance background halo pressure $p_{\rm bg}\,\theta_{\rm pk}^{-2}$ (Fig. 3):

1. **Oblique 3D Tearing/IDMR ($k_y \neq 0$):** Exact variational stability cutoff $k_{y,\max} = \sqrt{-\lambda_{\min}(0)}$. Under the assumed Model II closure at $\delta_1=0.10, \alpha=3.0$ ($\kappa_{\rm eff}=0.775, f_{\rm cons}=0.519, \lambda_{\rm M2}(0) = -0.00383$), $k_{y,\max}\rho_{0i} = 0.0619$, giving a minimum cross-tail channel width $L_{y,\min} = \pi/k_{y,\max} = 50.8\,\rho_{0i} \approx 2.39\,R_E$ (under Model I, tearing is stable for all $k_y$).
2. **Local Electromagnetic Lower-Hybrid Drift Instability (EM-LHDI, $m_i/m_e = 1836$, Fig. 3a):** Strongly suppressed inside the high-$\beta$ OTCS core ($|\xi| \le 1.5\,\rho_{0i}$: $\gamma_{\rm LHDI} = 0.0000, 0.0020, 0.0047, 0.0086\,\Omega_{0i}$ for $\delta_1=0, 0.15, 0.25, 0.35$) and confined to the low-$\beta$ outer plasma-sheet edge ($\xi \ge 11\,\rho_{0i}, k_y\rho_e \approx 1.1\text{--}1.3$), where OTCS anisotropy cuts peak edge growth by **$2.5\times$** ($0.0578 \to 0.0413 \to 0.0317 \to 0.0232\,\Omega_{0i}$).
3. **Local 3D Kinetic BICI (Pritchett & Coroniti 2010, 2013) & Double-Gradient Flapping (Erkaev et al. 2007) vs 2D Tearing (Fig. 3b, $b_{z0}=0.05, \alpha=3.0, \ell_h=3.5\,L_0$):**

| $\delta_1$ | $P_b/P_{\rm cs}$ | $\lambda_{\rm M1}$ | $\lambda_{\rm M2}$ | $\gamma_{\rm tear,M2}/\Omega_{0i}$ | $I_{\rm int}$ | $\gamma_{\rm flute}/\Omega_{0i}$ | $\gamma_{\rm BICI}/\Omega_{0i}$ | $\gamma_{\rm flap}/\Omega_{0i}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | 0.0 | $-0.00267$ | $-0.00267$ | $0.00289$ | $4.71$ | $0.03715$ | $0.01583$ | $0.03344$ |
| 0.00 | 1.0 | $-0.00120$ | $-0.00120$ | $0.00125$ | $2.36$ | $0.02246$ | $0.00664$ | $0.02365$ |
| 0.10 | 0.0 | $+0.00175$ | $-0.00383$ | $0.00188$ | $5.11$ | $0.04795$ | $0.01476$ | $0.04521$ |
| 0.10 | 0.2 | $+0.00184$ | $-0.00347$ | $0.00169$ | $4.26$ | $0.04270$ | $0.01193$ | $0.04093$ |
| 0.10 | 0.5 | $+0.00196$ | $-0.00298$ | $0.00144$ | $3.41$ | $0.03670$ | $0.00911$ | $0.03631$ |
| 0.10 | 1.0 | $+0.00212$ | $-0.00223$ | $0.00106$ | $2.56$ | $0.02950$ | $0.00630$ | $0.03119$ |
| 0.20 | 0.0 | $+0.00237$ | $-0.00130$ | $0.00033$ | $5.27$ | $0.05508$ | $0.01439$ | $0.05321$ |
| 0.20 | 1.0 | $+0.00286$ | $+0.00003$ | $0.00000$ | $2.63$ | $0.03408$ | $0.00617$ | $0.03565$ |

Local high-$k_y$ kinetic BICI ($\gamma_{\rm BICI} = 0.006\text{--}0.015\,\Omega_{0i}$) and double-gradient flapping ($\gamma_{\rm flap} = 0.024\text{--}0.053\,\Omega_{0i}$) grow faster linearly on the earthward flank of the $B_z$-hump, are damped $2.34\times$ by embedded halo pressure $P_b/P_{\rm cs} = 0 \to 1$ (vs $1.77\times$ for Model II 2D tearing at $\delta_1=0.10$), and do not linearly generate an equatorial $B_z$ reversal (interchange fingers / kink corrugations preserve topology in linear theory). At higher anisotropy ($\delta_1=0.20$), strong halo pressure ($P_b/P_{\rm cs}=1.0$) stabilizes even Model II 2D tearing ($\lambda_{\rm M2}=+0.00003$). Thus, **within this 2D variational + local 3D WKB linear comparison**, quasi-2D ion-tearing/IDMR ($k_y < k_{y,\max}$) is the only evaluated linear mode whose eigenstructure directly drives an equatorial $\delta B_z$ reversal capable of changing magnetic topology; however, global 3D eigenmode coupling and nonlinear 3D feedback (e.g., BICI or flapping modifying local $B_z$ or sheet thickness prior to reconnection) are not captured by local dispersion relations.

![3D Mode Competition and EM-LHDI](figures/fig3_3d_mode_competition_and_lhdi.png)

---

## 7. Closure-Sensitivity Test at Observed Earth Magnetotail Downtail Distances ($-12$ to $-35\,R_E$)

We evaluate the 2D variational model at `(Nx=14, Nz=10, n_zeta_eq=7)` resolution on empirical THEMIS/Cluster profiles (`otcs_magnetotail_test.py`, Part 7 of `reproduce.py`): Artemyev et al. (2013) Models A & B for $B_z(X), T_e(X)$ (late-growth-phase closed-flux stretching factor $0.55$), Artemyev et al. (2011a) $T_p(\text{MK}) = 11\,T_e(\text{MK})^{0.62}$, lobe field $B_0(X) = 30\,\text{nT}\,(|X|/20R_E)^{-0.85}$ (Sitnov et al. 2019 Sec. 2.3), and the local empirical earthward dipolar slope $\beta_{\rm dip}(X) = -d\ln B_{z,\rm emp}/d|X|\cdot \rho_{0i}(X)$ ($L_{\rm dip} = 7.0 \to 30.0\,R_E$ across $-12 \to -35\,R_E$).

### 7.1 Early/Mid Growth Phase ($L_H = 0.50\,R_E\,(|X|/20R_E)^{1/2} \implies L_{\rm eff} \approx 5.9\text{--}7.5\,\rho_i$)
Table 7A (Model A; Model B gives closely matching Model II $\alpha_{\rm crit}^{\rm M2} = >5.0, >5.0, >5.0, 4.90, 4.09, 4.74, >5.0$ for $\delta_1=0.15$) indicates that at early/mid-growth-phase thickness, all anisotropic OTCS ($\delta_1 = 0.08\text{--}0.25$) remain stable at $\alpha = 2.5$ under **both** Model I and Model II across $-12$ to $-35\,R_E$:

| $X_{\rm GSM}$ ($R_E$) | $B_0$ (nT) | $B_z$ (nT) | $b_{z0}$ | $L_{\rm dip}$ ($R_E$) | $L_{\rm iso,Sch}/\rho_i$ | $\delta_1$ | $L_{\rm eff}/\rho_i$ | $C_d(0)$ | $C_d(2.5)$ | $\alpha_{\rm crit}^{\rm M1}$ | $\alpha_{\rm crit}^{\rm M2}$ | $\tau_{\rm grow}^{\rm M2}$ (s, $\alpha=2.5$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $-12.0$ | 46.3 | 2.75 | 0.059 | 7.0 | 10.1 | 0.00 | 10.76 | 0.77 | 1.41 | $>5.0$ | $>5.0$ | $\infty$ (stable) |
| $-12.0$ | 46.3 | 2.75 | 0.059 | 7.0 | 10.1 | 0.08–0.25 | 4.77–7.40 | 0.66–0.72 | 1.22–1.34 | $>5.0$ | $>5.0$ | $\infty$ (stable) |
| $-15.0$ | 38.3 | 1.93 | 0.050 | 10.0 | 17.6 | 0.00 | 11.11 | 0.78 | 1.38 | $1.85$ | $1.85$ | $1916$ |
| $-15.0$ | 38.3 | 1.93 | 0.050 | 10.0 | 17.6 | 0.15 | 5.98 | 0.71 | 1.24 | $>5.0$ | $>5.0$ | $\infty$ (stable) |
| $-18.0$ | 32.8 | 1.48 | 0.045 | 13.0 | 26.1 | 0.00 | 11.31 | 0.79 | 1.42 | $1.32$ | $1.32$ | $1858$ |
| $-18.0$ | 32.8 | 1.48 | 0.045 | 13.0 | 26.1 | 0.08 | 7.47 | 0.74 | 1.34 | $>5.0$ | $3.57$ | $\infty$ (stable) |
| $-20.0$ | 30.0 | 1.28 | 0.043 | 15.0 | 32.2 | 0.08 | 7.47 | 0.74 | 1.39 | $>5.0$ | $3.67$ | $\infty$ (stable) |
| $-25.0$ | 24.8 | 0.96 | 0.039 | 20.0 | 48.6 | 0.15 | 5.91 | 0.70 | 1.43 | $>5.0$ | $3.73$ | $\infty$ (stable) |
| $-30.0$ | 21.3 | 0.77 | 0.036 | 25.0 | 66.4 | 0.15 | 5.88 | 0.70 | 1.51 | $>5.0$ | $3.92$ | $\infty$ (stable) |
| $-35.0$ | 18.6 | 0.64 | 0.034 | 30.0 | 85.2 | 0.08 | 7.43 | 0.74 | 1.63 | $>5.0$ | $4.80$ | $\infty$ (stable) |

*(Dipolar-gradient ablation at $\delta_1=0.15, \alpha=2.5$: removing $\beta_{\rm dip}$ inflates $C_d$ from $1.29\text{--}1.51$ to $1.94\text{--}2.13$, while the thick $L_{\rm eff}\approx 6\,\rho_i$ OTCS stays slightly positive $\lambda_{\rm M2} = +0.00023\text{--}+0.00060$ either way, indicating that ion-scale thinning is needed even in Model II.)*

### 7.2 Intermediate & Late-Growth-Phase Thinning Sensitivity (Part 7B, Model A, $\alpha = 2.5$)
When growth-phase loading thins the embedded OTCS to intermediate thickness ($L_H = 0.22\,R_E \implies L_{\rm eff} = 4.1\text{--}4.5\,\rho_i \approx 950\text{--}1620\,\text{km}$) and then to late-growth-phase ion-scale thickness ($L_H = 0.13\,R_E \implies L_{\rm eff} = 2.8\text{--}3.0\,\rho_i \approx 650\text{--}1090\,\text{km}$, matching Cluster observations in Runov et al. 2006), **strict $I_z$-conserving Model I remains stable everywhere ($\lambda_{\rm M1} > 0$)**, whereas under the **assumed Model II closure**, estimated growth times drop from slow values ($\tau_{\rm grow} \sim 6\text{--}47\,\text{min}$ at $L_{\rm eff} \approx 4.4\,\rho_i$) to minutes across $X \in [-15, -30]\,R_E$:

| $L_{H0}$ ($R_E$) | $X_{\rm GSM}$ ($R_E$) | $\delta_1$ | $\delta_2$ | $L_{\rm eff}/\rho_i$ | $L_{\rm eff}$ (km) | $\kappa_{\rm eff}$ | $C_d$ | $\lambda_{\rm M1}$ | $\lambda_{\rm M2}$ | $\gamma_{\rm M2}/\Omega_{0i}$ | $\tau_{\rm grow}^{\rm M2}$ (s, closure est.) | $\gamma_{\rm M2}/\Omega_{zn}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.22 | $-15.0$ | 0.10 | 0.20 | 4.38 | 1089 | 0.72 | 1.44 | $+0.00162$ | $-0.00167$ | $0.0007$ | $383$ | $0.01$ |
| 0.22 | $-20.0$ | 0.10 | 0.20 | 4.44 | 1241 | 0.59 | 1.53 | $+0.00187$ | $-0.00096$ | $0.0003$ | $1273$ | $0.01$ |
| 0.22 | $-30.0$ | 0.10 | 0.20 | 4.46 | 1504 | 0.44 | 1.64 | $+0.00216$ | $-0.00098$ | $0.0002$ | $2849$ | $0.00$ |
| 0.13 | $-12.0$ | 0.10 | 0.36 | 2.84 | 652 | 0.82 | 1.49 | $+0.00336$ | $-0.00374$ | $0.0030$ | $76$ | $0.05$ |
| 0.13 | $-15.0$ | 0.10 | 0.35 | 2.91 | 724 | 0.64 | 1.58 | $+0.00259$ | $-0.00504$ | $0.0025$ | $107$ | $0.05$ |
| 0.13 | $-18.0$ | 0.10 | 0.34 | 2.95 | 789 | 0.53 | 1.64 | $+0.00273$ | $-0.00415$ | $0.0016$ | $204$ | $0.03$ |
| 0.13 | $-20.0$ | 0.10 | 0.34 | 2.97 | 830 | 0.50 | 1.67 | $+0.00220$ | $-0.00532$ | $0.0018$ | $194$ | $0.04$ |
| 0.13 | $-25.0$ | 0.10 | 0.33 | 2.99 | 925 | 0.43 | 1.73 | $+0.00189$ | $-0.00606$ | $0.0016$ | $258$ | $0.04$ |
| 0.13 | $-30.0$ | 0.10 | 0.33 | 3.00 | 1011 | 0.37 | 1.78 | $+0.00142$ | $-0.00694$ | $0.0016$ | $310$ | $0.04$ |
| 0.13 | $-35.0$ | 0.10 | 0.33 | 3.00 | 1090 | 0.36 | 1.81 | $+0.00043$ | $-0.00846$ | $0.0018$ | $312$ | $0.05$ |
| 0.13 | $-15.0$ | 0.15 | 0.35 | 2.92 | 725 | 0.61 | 1.57 | $+0.00416$ | $-0.00351$ | $0.0015$ | $176$ | $0.03$ |
| 0.13 | $-18.0$ | 0.15 | 0.34 | 2.95 | 789 | 0.51 | 1.63 | $+0.00408$ | $-0.00427$ | $0.0014$ | $222$ | $0.03$ |
| 0.13 | $-20.0$ | 0.15 | 0.34 | 2.96 | 829 | 0.45 | 1.66 | $+0.00431$ | $-0.00415$ | $0.0012$ | $298$ | $0.03$ |
| 0.13 | $-25.0$ | 0.15 | 0.33 | 2.98 | 922 | 0.41 | 1.73 | $+0.00415$ | $-0.00541$ | $0.0013$ | $328$ | $0.03$ |
| 0.13 | $-30.0$ | 0.15 | 0.33 | 2.99 | 1007 | 0.36 | 1.77 | $+0.00419$ | $-0.00584$ | $0.0012$ | $406$ | $0.03$ |

### 7.3 Sensitivity of Thin-Tail Growth Times to the Assumed Closure Weight $f_{\rm cons}$
To show directly how the thin-sheet ($L_{H0} = 0.13\,R_E, \alpha = 2.5$) growth-time estimates depend on the assumed closure weight, Table 7C (Part C of [`otcs_vlasov_closure_test.py`](file://otcs_vlasov_closure_test.py); Fig. 5c) reports $f_{\rm cons,crit}$ and $\tau_{\rm grow}(f_{\rm cons})$ across $f_{\rm cons} \in [0, 1]$:

| $X_{\rm GSM}$ ($R_E$) | $\delta_1$ | $f_{\rm cons}^{\rm M2}$ | $f_{\rm cons,crit}$ | $\tau(0.00)$ (s) | $\tau(0.40)$ (s) | $\tau_{\rm M2}$ (s) | $\tau(0.75)$ (s) | $\tau(1.00)$ (s) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $-15.0$ | 0.10 | $0.580$ | $0.8015$ | $16$ | $48$ | $107$ | $591$ | $\infty$ |
| $-20.0$ | 0.10 | $0.609$ | $0.8448$ | $30$ | $82$ | $194$ | $580$ | $\infty$ |
| $-25.0$ | 0.10 | $0.606$ | $0.8722$ | $47$ | $118$ | $258$ | $668$ | $\infty$ |
| $-30.0$ | 0.10 | $0.604$ | $0.9078$ | $65$ | $154$ | $310$ | $700$ | $\infty$ |
| $-15.0$ | 0.15 | $0.594$ | $0.7098$ | $13$ | $48$ | $176$ | $\infty$ | $\infty$ |
| $-20.0$ | 0.15 | $0.607$ | $0.7402$ | $27$ | $88$ | $298$ | $\infty$ | $\infty$ |
| $-25.0$ | 0.15 | $0.605$ | $0.7735$ | $38$ | $114$ | $328$ | $2978$ | $\infty$ |
| $-30.0$ | 0.15 | $0.603$ | $0.7818$ | $52$ | $149$ | $406$ | $2868$ | $\infty$ |

**Closure-Conditional Assessment of the Downtail Onset Test:** Across the observed $15\text{--}30\,R_E$ magnetotail region, strict $I_z$-conserving Model I remains stable at every thickness and hump amplitude tested. Instability occurs in this variational model **only if** finite-$B_z$ orbit dynamics reduce 1D $I_z$-shielding below $f_{\rm cons,crit} \approx 0.80\text{--}0.91$ ($\delta_1=0.10$) or $0.71\text{--}0.78$ ($\delta_1=0.15$), combined with (i) thinning from $L_{\rm eff} \approx 6\,\rho_i$ to $L_{\rm eff} \approx 2.8\text{--}3.0\,\rho_{0i}$ ($720\text{--}1010\,\text{km}$, sustained against Schindler inflation $L_{\rm iso,Sch} = 17.6\text{--}66.4\,\rho_i$ by $\delta_1 \approx 0.10\text{--}0.15$) and (ii) a localized $B_z$-hump ($\alpha \approx 2.5$) overcoming the empirical earthward dipolar slope. Under the assumed Model II closure ($f_{\rm cons} \approx 0.58\text{--}0.61$), this yields sensitivity-estimate growth times of **$107\text{--}310\,\text{s}$** ($\delta_1=0.10$) and **$176\text{--}406\,\text{s}$** ($\delta_1=0.15$)—within the observed $1\text{--}7\,\text{min}$ substorm growth-phase timescale—but establishing the true onset threshold and growth rate requires replacing the scalar $f_{\rm cons}$ mixing rule with a global 2D non-integrable Vlasov–Maxwell orbit-integral eigenmatrix or self-consistent kinetic PIC simulations.

![Magnetotail Downtail Onset Test](figures/fig4_magnetotail_downtail_onset.png)

---

## 8. Explicit Kinetic Approximations, Limitations & Weakest Step

1. **Assumed heuristic finite-$B_z$ ion-orbit closure (Primary Weakest Step):** Model II's free-energy operator $\mathbf{W}_{\rm free}(f_{\rm cons}) = f_{\rm cons}(\mathbf{W}_{\rm adi} + \mathbf{W}_{{\rm res},ia}) + (1-f_{\rm cons})\mathbf{W}_{{\rm d}J/{\rm d}A}$ with scalar weight $f_{\rm cons}(\kappa_{\rm eff}) = \langle e^{-|\Delta\mu|/\mu}\rangle$ is **not derived from the global 2D linearized Vlasov equation**. All anisotropic-sheet instability thresholds and the $107\text{--}406\,\text{s}$ magnetotail growth times arise solely when $f_{\rm cons} < f_{\rm cons,crit}$ (since strict $I_z$-conserving Model I stays stable for all $\delta_1 \ge 0.05$). Our new local uniform-$b_z$ open-lobe Vlasov orbit-integral tests (§3.3) show that finite-$B_z$ transient Speiser orbits do weaken 1D $I_z$-shielding—placing the static Backward-Liouville free energy $W_{\rm free}^{\rm VL}$ between Model I and local $W_{{\rm d}J/{\rm d}A}$ near Model II—while simultaneously showing $(b_z, k_x, \gamma)$ dependence and non-negligible trapped/unexited-orbit variance. Replacing the scalar closure with a global 2D closed-field-line non-integrable Vlasov eigenmatrix or kinetic PIC benchmarks remains open.
2. **Benchmark accuracy offsets (§4.1):** Our zero-$\omega, k_x\to 0$ SPD slice operator matches Zhan et al. (2026) $\delta_{1,\rm crit}$ to $\sim 9\%$ ($0.225$ vs $0.247$), but its unnormalized energies are $28\%\text{--}55\%$ less negative at $\delta_1 = 0.1\text{--}0.2$ (`-0.165` vs `-0.231`, `-0.044` vs `-0.098`); similarly, the single-scale trial-profile Pritchett et al. (1991) check gives $0.122$ at $\tau=0.1$ ($19\%\text{--}28\%$ below $0.15\text{--}0.17$) vs $0.162$ at $\tau=0.2$.
3. **Dissipation $k_x$-rescaling:** `invert_gamma_kin` scales $a_0 \propto k_x^{-1}$ from Lorentz-calibrated $k_x^{\rm ref} = 0.08$, accurate to $10\%\text{--}20\%$ across $k_x\rho_i \in [0.08, 0.16]$ and conservative by $\sim 1.6\times$ at $k_x\rho_i \approx 0.04$ where finite-$B_z$ gyration caps free-streaming transit time.
4. **Asymptotic 2D equilibrium ($\partial_\zeta \ll \partial_\xi$):** Steep $B_z$-humps ($\ell_h \lesssim 2\,L_0$) incur finite $\mathcal{O}(\partial_\zeta^2 a_0)$ Grad–Shafranov corrections.
5. **Local WKB 3D dispersion & linear onset vs nonlinear 3D evolution:** Competing 3D BICI, flapping, and EM-LHDI are solved locally rather than as global 3D eigenmodes, and topology change is inferred linearly from the bipolar $\delta B_z$ eigenmode without modeling nonlinear 3D time evolution under external driving or nonlinear feedback from BICI/flapping/LHDI.

---

## 9. Self-Contained Reproduction Instructions

All code, generated data, and figures reside in this submission directory:
- [`otcs_2d_core.py`](file://otcs_2d_core.py): 2D Sitnov–Arnold OTCS equilibrium, nonsingular flux-tube $V(a)$ & non-WKB $\mathbf{W}_{\rm comp}$ (vertical balance $e^{-2\delta_2 a}$), Liouville-SPD $\mathbf{W}_{{\rm res},ia}$, unified `kappa_eff_at_Cd_peak`, and 2D Hermitian eigensolver.
- [`otcs_finite_bz_orbits.py`](file://otcs_finite_bz_orbits.py): 3V-2D RK4 Lorentz ion orbit solver for thermal $f_{\rm cons}(\kappa_i)$ and finite-$B_z$ Landau/Speiser dissipation $D_i(\gamma, k_x, b_z)$.
- [`otcs_vlasov_closure_test.py`](file://otcs_vlasov_closure_test.py): Independent local finite-$B_z$ linearized Vlasov orbit-integral tests (Part A Method-of-Characteristics $W_{{\rm res},ia}^{\rm orb}$; Part B Backward-Liouville static perturbed-Vlasov test $W_{\rm free}^{\rm VL}$ with 1-$\sigma$ error bars), Part C $f_{\rm cons} \in [0, 1]$ closure-sensitivity sweeps and $f_{\rm cons,crit}$, and Part D Benchmark 4 $\tau$-diagnostic.
- [`otcs_2d_closed_field_orbits.py`](file://otcs_2d_closed_field_orbits.py): True 2D inhomogeneous $B_z$-hump closed-field-line multi-bounce mirror-to-mirror scattering ($k=1\text{--}4$, Test C) and Benchmark 1 (Zhan et al. 2026) finite-$k_x$ error separation (generating [`results_2d_closed_field_orbits.json`](file://results_2d_closed_field_orbits.json)).
- [`otcs_3d_modes.py`](file://otcs_3d_modes.py): 3D oblique tearing cutoff, local finite-$\beta$ EM-LHDI ($m_i/m_e=1836$), local kinetic BICI, MHD flute interchange, and double-gradient flapping.
- [`otcs_diagnostics.py`](file://otcs_diagnostics.py): 2D OTCS overstretching ($L_{\rm TCS}/\rho_{i,\rm loc}, f_{xz}$) and 2D eigenmode topology ($\zeta_{\rm df}, \zeta_{\rm xline}, k_{x,\rm eff}$).
- [`otcs_magnetotail_test.py`](file://otcs_magnetotail_test.py): Empirical Earth magnetotail profiles (Artemyev et al. 2013 Models A & B; Artemyev et al. 2011a; Runov et al. 2006; Sitnov et al. 2019).
- [`reproduce.py`](file://reproduce.py) & [`make_figures.py`](file://make_figures.py): Master reproduction script generating [`results_pc006656.json`](file://results_pc006656.json) and Figures 1–5 (with [`results_vlasov_closure_test.json`](file://results_vlasov_closure_test.json) generating Figure 5).

**Reproduction Commands (from inside this directory, max 2 CPU cores):**
```bash
# 1. Fast verification of main 2D/3D framework (~6 min cold Numba cache):
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
  python3 reproduce.py --fast

# 2. Full reproduction of main 2D/3D framework (~16 min, L1..L4_beyond audit, dense phase diagrams, Part 7):
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
  python3 reproduce.py

# 3. Independent finite-Bz Vlasov orbit-integral tests, f_cons sensitivity sweeps, and Benchmark 4 check (~14 min):
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
  python3 otcs_vlasov_closure_test.py && python3 make_figures.py

# 4. True 2D closed-field-line multi-bounce scattering & Benchmark 1 error separation (~90 s):
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
  python3 otcs_2d_closed_field_orbits.py
```

---

## 10. References (Primary Sources)

1. **Zhan, H. W., Huang, S. Y., Xiong, Q. Y., Li, G., Bian, N., Yuan, Z. G., Jiang, K., Tang, Y. T., & Bai, H. (2026)**, *Tearing Instability of Weakly Anisotropic Embedded Thin Current Sheets in Space Plasmas*, Astrophys. J. 1007:107, `doi:10.3847/1538-4357/ae90a0`, and OSF code/data archive `doi:10.17605/OSF.IO/R759H`.
2. **Sitnov, M., Birn, J., Ferdousi, B., Gordeev, E., Khotyaintsev, Y., Merkin, V., Motoba, T., Otto, A., Panov, E., Pritchett, P., Pucci, F., Raeder, J., Runov, A., Sergeev, V., Velli, M., & Zhou, X. (2019)**, *Explosive Magnetotail Activity*, Space Sci. Rev. 215:31, `doi:10.1007/s11214-019-0599-5` / `PMC6528807` (source for Eqs. 1–7 summarizing Lembège & Pellat 1982, Pellat et al. 1991, Sitnov & Schindler 2010, Merkin & Sitnov 2016, Pritchett & Coroniti 2010/2013, Erkaev et al. 2007, and Fig. 23).
3. **Nakamura, R., et al. (2025)**, *Outstanding Questions and Future Research of Magnetic Reconnection*, Space Sci. Rev. 221:17, `arXiv:2407.09670` (Sec. 2.3.1).
4. **Artemyev, A. V., Petrukovich, A. A., Nakamura, R., & Zelenyi, L. M. (2013)**, *Profiles of electron temperature and $B_z$ along Earth's magnetotail*, Ann. Geophys. 31, 1109–1114, `doi:10.5194/angeo-31-1109-2013` (empirical THEMIS Models A & B).
5. **Artemyev, A. V., Baumjohann, W., Petrukovich, A. A., Nakamura, R., Dandouras, I., & Fazakerley, A. (2011a)**, *Proton/electron temperature ratio in the magnetotail*, Ann. Geophys. 29, 2253–2257, `doi:10.5194/angeo-29-2253-2011` (Cluster $T_p = 11\,T_e^{0.62}$ MK).
6. **Runov, A., Sergeev, V. A., Nakamura, R., et al. (2006)**, *Local structure of the magnetotail current sheet: 2001 Cluster observations*, Ann. Geophys. 24, 247–262, `doi:10.5194/angeo-24-247-2006` (embedded thin current sheet thicknesses at $19\,R_E$).
7. **Sitnov, M. I. & Arnold, H. (2022)** `doi:10.1029/2022JA030945`; **Arnold, H. & Sitnov, M. I. (2023)** `doi:10.1029/2023GL104534`; **Sitnov, M. I. & Arnold, H. (2025)** `doi:10.1029/2025JA033863`; **Sitnov, M. I. & Arnold, H. (2026)** `doi:10.1029/2026JA035659`.
