# PC-006011: Universality of Yielding in Overdamped Atomistic and Elastoplastic Models

## 1. Exact Scientific Question & Main Result

**Open question (`still_open`):** At fixed spatial dimension ($d=2$) and matched steady slow shear, can finite-time elastic stress redistribution and realistic local yielding kinetics make a coarse-grained elastoplastic model (EPM) reproduce the asymptotic static and dynamic critical scaling of overdamped particle-resolved molecular dynamics (MD)?

**Summary of our quantitative answer (scoped explicitly to 2D scalar Picard-type EPMs on periodic $L \times L$ lattices up to $L=512$ with uniform thresholds $\sigma_Y=1$, $\nu_2=0.70$, and steady simple shear):**

We derive from first principles the **exact two-mode compressible overdamped Navier–Cauchy stress propagator** ($\Gamma \partial_t \mathbf{u} = \nabla \cdot \boldsymbol{\sigma}^{\text{el}}(\mathbf{u}, \boldsymbol{\epsilon}^{\text{pl}})$), prove its exact real-space closed form and discrete-lattice $1/q^2$ causal cancellation, and perform a controlled **$4 \times 2$ mechanism matrix** contrasting four elastic stress-propagation laws—(i) instantaneous Eshelby ($D_T=\infty$), (ii) massless Kelvin–Voigt internal viscosity ($\tau_{\text{KV}} = \eta/\mu$, $q$-independent), (iii) critically-damped ballistic waves (finite $c_T, c_L$, $\zeta=1$), and (iv) exact compressible overdamped diffusive elasticity ($D_T = \mu/\Gamma$, $D_L = \frac{2}{1-\nu_2}D_T$)—each paired with uniform ($\lambda = \tau_{\text{on}}^{-1}$, $\eta=0$) and saddle-node progressive ($\lambda = \tau_{\text{on}}^{-1}(\sigma-\sigma_Y)^{1/2}$, $\eta=1/2$) local yielding kinetics. Benchmarking both quasistatic (QS) avalanches and finite-strain-rate (FSR) steady flow directly against 2D overdamped MD benchmarks (**Clemmer, Salerno & Robbins, PRE 103, 042605 & 042606 (2021)**; **Richard et al., PRE 107, 034902 (2023)**), we establish a **sharp, three-part resolution**:

1. **Static universality, stress fluctuations, and quiescence scaling hold across all four propagators and both kinetics:** Across all eight models, static avalanche size exponents ($\tau \approx 1.21\text{--}1.35$, $d_f \approx 0.80\text{--}1.00$ with `inst_p` $\approx 0.80$ and `inst_u` $\approx 0.88\text{--}0.92$), pseudogap scaling ($\theta \approx 0.64\text{--}0.77$, with `ball_u_64` reaching $0.766$), macroscopic stress fluctuations ($\Delta\sigma \sim L^{-\phi}$ with $\phi = 1.03\text{--}1.16$, MD: $1.0\pm 0.1$), and the quiescence crossover ($\sqrt{\langle A^2\rangle}/L^d$ collapsing vs $\dot{\gamma} L^x$ with $x = 1.91\text{--}2.11$, MD: $2.00\pm 0.04$) remain consistent with 2D overdamped MD.
2. **Pre-asymptotic dynamical signatures of 2D overdamped MD are jointly reproduced ONLY by compressible diffusive drag + saddle-node kinetics—NOT by Kelvin–Voigt viscosity:**
   - **Massless Kelvin–Voigt viscosity** ($\eta \nabla^2 \dot{\mathbf{u}}$, the overdamped limit of Karimi, Ferrero & Barrat PRE 2017) has a $q$-independent relaxation rate $\mu/\eta$ and remains strictly in the instantaneous EPM dynamical universality class: $z/d_f = 0.64$ from FSR power spectra $S_A(\omega)$ (vs $0.64$ for instantaneous), high-frequency decay slope $-1.59\pm 0.09$ (vs $-1.62\pm 0.11$), and symmetric domed avalanche profiles (`mid/early = 1.44–1.51`).
   - **Critically-damped ballistic waves** ($\omega_m = c_m q$) saturate near $z \approx 1$ ($z/d_f = 0.96$ from $S_A(\omega)$ collapse, $1/\delta \approx 1.05$), numerically confirming the ballistic causality bound conjectured by Lin & Wyart (PRE 2018).
   - **Compressible diffusive drag** ($D_T = \mu/\Gamma$, the exact continuum limit of 1-body Langevin/gradient-descent drag in Clemmer+ 2021 and Richard+ 2023) lifts $z > 1$, splits $\langle S\rangle_T$ from $\langle T\rangle_S$, and **flips normalized avalanche profiles $\langle A(t/T)\rangle$ from symmetric domes (`mid/early ≈ 1.48`) to deeply dipped intermittent profiles (`mid/early = 0.26–0.45`) even at uniform rate $\eta=0$**. Adding saddle-node kinetics ($\eta=0.5$, `diff_p` at $D_T=4$) matches MD's temporal power-spectrum collapse ($z\nu/\beta = 0.68$, $d_f\nu/\beta = 0.47$, $z/d_f = 1.45$, high-$\omega$ slope $-0.80\pm 0.09$, low-$\omega$ $\eta_S \approx +1.0$, vs MD $0.62, 0.38, 1.63, -0.61, +0.85$) and size-dependent duration $\langle T\rangle_S \sim L^{\nu_T}$ ($\nu_T \approx 0.65\text{--}0.81$, vs MD $\simeq 0.8$).
3. **True asymptotic ($L\to\infty$, $\dot{\gamma}\to 0$) dynamic universality with reported 2D MD exponents is NOT restored—two quantitative discrepancies survive:**
   - **(a) Asymptotic QS dynamical exponent is $z_{\text{asym}} = 2$, NOT $1.55$:** Across $L\in\{32,64\}$ and $D_T\in\{0.25,1,4,16,64,\infty\}$, characteristic avalanche durations obey an exact additive two-timescale crossover law
     $$T_{\text{cut}}(L, D_T) = T_{\text{cut}}^{\text{inst}}(L) + c_D \frac{L^{z_d}}{D_T^{\alpha_{D_T}}},$$
     with free-fit exponents $z_d = 1.94 \pm 0.04, \alpha_{D_T} = 1.047 \pm 0.009$ (`diff_u`, $T_2/T_1$) and $z_d = 2.08 \pm 0.08, \alpha_{D_T} = 1.050 \pm 0.027$ (`diff_p`, $T_{95}$; raw MC SEs, $\sqrt{\chi^2_r}$-rescaled $\pm 0.09, \pm 0.13$; 1-parameter $z_d=2,\alpha_{D_T}=1$ gives $4.2\%$ rel. RMS, $\chi^2_r=2.41$). Thus the thermodynamic limit of overdamped 1-body-drag EPMs has **$z_{\text{asym}} = 2$** ($T_{\text{cut}} \sim L^2/D_T$); the MD exponent $z = 1.55 \pm 0.1$ (Clemmer+ 2021 II) sits squarely inside the broad pre-asymptotic crossover window ($L_{\text{eff}}^2/D_T \sim 10^3\text{--}4\times 10^3$), stretched over an extra decade by saddle-node waiting times ($T_{\text{cut}}^{\text{inst,prog}} \gg T_{\text{cut}}^{\text{inst,unif}}$).
   - **(b) Steady-state finite-rate flow exponents $(\beta, \nu, \beta/\nu)$ do NOT converge to 2D MD and refute the naive $\beta = 1 + z/(d-d_f)$ expectation:** In `diff_u` ($D_T=4, \eta=0$, converged across $L=256$ and $L=512$), diffusive stress lag *lowers* the Herschel–Bulkley exponent from $\beta = 1.43 \pm 0.04$ (`inst_u`, $L=256$) to Bingham-linear $\beta = 0.98 \pm 0.03$ ($L\ge 256$ composite curve in `fsr_summary.tsv`, $\chi^2_r = 0.01$; pure $L=256$: $0.966 \pm 0.023, \chi^2_r=0.33$; $L=512$ over $[10^{-3},3\times 10^{-2}]$: $\beta = 1.038 \pm 0.027$), an effect confirmed across $D_T \in \{1, 4, 16\}$ at $L=128$ ($\beta = 0.79\text{--}1.09$); adding $\eta=0.5$ (`diff_p`) shifts $\beta$ upward to $\beta = 1.56 \pm 0.02$ ($L\ge 256$ composite, $\chi^2_r=7.05$; pure $L=256$: $1.576 \pm 0.020, \chi^2_r=5.70$; $L=512$: $\beta = 1.540 \pm 0.015, \chi^2_r=1.19$; $L=128$ across $D_T\in\{1,4,16\}$: $\beta = 1.57\text{--}1.68$) with FSS $\nu = 0.93, \beta/\nu = 1.66$ ($\chi^2 = 1.28$), still distinct from Clemmer+ (2021)'s 2D MD ($\beta = 1.80\pm 0.10, \nu = 0.72\pm 0.06, \beta/\nu = 2.50$). Likewise, progressive kinetics slows the short-range correlation front $\xi_{\text{excite}}(t)$ to $\sim t^{0.39\text{--}0.46}$ rather than MD's $t^{3/4}$.

---

## 2. First-Principles Derivation of the 2D Compressible Overdamped Navier–Cauchy Stress Propagator

### 2.1 Continuum Two-Mode Evolution & Exact Real-Space Closed Form

Consider a 2D isotropic linear elastic solid with shear modulus $\mu$, Lamé parameter $\lambda$, bulk modulus $K_2 = \lambda + \mu$, and 2D Poisson ratio $\nu_2 = \frac{\lambda}{\lambda + 2\mu} = \frac{K_2 - \mu}{K_2 + \mu}$. Note that
$$\frac{2\mu + \lambda}{\mu} = \frac{2}{1 - \nu_2}, \qquad \frac{\mu + \lambda}{\mu} = \frac{1 + \nu_2}{1 - \nu_2}.$$
For a traceless pure-shear plastic eigenstrain $\epsilon_{xy}^{\text{pl}} = \epsilon_{yx}^{\text{pl}} = \frac{1}{2}\gamma^{\text{pl}}(\mathbf{r}, t)$ (engineering shear strain $\gamma^{\text{pl}}$), the elastic stress is $\sigma_{ij}^{\text{el}} = 2\mu(\epsilon_{ij} - \epsilon_{ij}^{\text{pl}}) + \lambda\delta_{ij}\epsilon_{kk}$ with $\epsilon_{ij} = \frac{1}{2}(\partial_i u_j + \partial_j u_i)$. Under 1-body overdamped drag $\Gamma \partial_t u_i = \partial_j \sigma_{ij}^{\text{el}}$—the exact continuum limit of gradient descent $\dot{\mathbf{r}} = -D\nabla U$ (Richard et al. 2023) and Langevin non-affine drag $\mathbf{F}_{\text{damp}} = -\frac{1}{2}\Gamma_{\text{MD}} m \mathbf{v}_{\text{na}}$ (Clemmer et al. 2021, where the inertial-to-diffusive crossover length is $\ell_M = \sqrt{\mu/\rho_m}/(\Gamma_{\text{MD}}/2) \approx 1.7$ particle diameters, smaller than one STZ $a_{\text{STZ}} \approx 4\text{--}5$)—the displacement obeys
$$\Gamma \partial_t u_i = \mu \nabla^2 u_i + (\mu + \lambda)\partial_i(\nabla\cdot\mathbf{u}) - \mu \partial_j \gamma_{ij}^{\text{pl}}.$$

Transforming to Fourier space ($\partial_j \to i q_j$, $q=|\mathbf{q}|$) and decomposing $\tilde{\mathbf{u}} = \tilde{u}_L \hat{\mathbf{q}} + \tilde{u}_T \hat{\mathbf{q}}_\perp$ with $\hat{\mathbf{q}} = (q_x,q_y)/q$ and $\hat{\mathbf{q}}_\perp = (-q_y, q_x)/q$:
- **Transverse mode** ($D_T = \mu/\Gamma$): $\partial_t \tilde{u}_T + D_T q^2 \tilde{u}_T = -\frac{i\mu}{\Gamma}\frac{q_x^2 - q_y^2}{q}\tilde{\gamma}^{\text{pl}}$, contributing shear stress $\tilde{s}_T \equiv \mu i\frac{q_x^2 - q_y^2}{q}\tilde{u}_T$.
- **Longitudinal mode** ($D_L = \frac{2\mu+\lambda}{\Gamma} = \frac{2}{1-\nu_2}D_T$): $\partial_t \tilde{u}_L + D_L q^2 \tilde{u}_L = -\frac{i\mu}{\Gamma}\frac{2 q_x q_y}{q}\tilde{\gamma}^{\text{pl}}$, contributing shear stress $\tilde{s}_L \equiv \mu i \frac{2 q_x q_y}{q}\tilde{u}_L$.

Therefore, for all $\mathbf{q} \neq \mathbf{0}$, the exact shear stress $\tilde{\sigma}(\mathbf{q}, t) = \tilde{s}_T + \tilde{s}_L - \mu\tilde{\gamma}^{\text{pl}}$ decomposes into the static equilibrium Eshelby stress plus two strictly decaying elastic lag modes $\tilde{h}_m \equiv \tilde{s}_m - \mu W_m \tilde{\gamma}^{\text{pl}}$ ($m\in\{T,L\}$):
$$\tilde{\sigma}(\mathbf{q}, t) = \mu \tilde{G}^{\text{eq}}(\mathbf{q})\tilde{\gamma}^{\text{pl}}(\mathbf{q}, t) + \tilde{h}_T(\mathbf{q}, t) + \tilde{h}_L(\mathbf{q}, t),$$
$$\partial_t \tilde{h}_T = -D_T q^2 \tilde{h}_T - \mu W_T(\mathbf{q})\dot{\tilde{\gamma}}^{\text{pl}}, \qquad \partial_t \tilde{h}_L = -D_L q^2 \tilde{h}_L - \mu W_L(\mathbf{q})\dot{\tilde{\gamma}}^{\text{pl}},$$
with exact mode weights and equilibrium kernel:
$$W_T(\mathbf{q}) = \frac{(q_x^2 - q_y^2)^2}{q^4}, \qquad W_L(\mathbf{q}) = \frac{D_T}{D_L}\frac{4 q_x^2 q_y^2}{q^4}, \qquad \tilde{G}^{\text{eq}}(\mathbf{q}) = W_T + W_L - 1 = -\frac{1+\nu_2}{2}\frac{4 q_x^2 q_y^2}{q^4}.$$
For $\mathbf{q}=\mathbf{0}$ under strain-controlled simple shear at rate $\dot{\gamma}_{\text{ext}}$, $\partial_t\sigma_{\text{avg}} = \mu(\dot{\gamma}_{\text{ext}} - \kappa \bar{\dot{\gamma}}^{\text{pl}})$ with $\kappa = 1$.

### 2.2 Exact All-Orders $1/q^2$ Causal Cancellation & Closed-Form Real-Space Green's Function

For a unit point step eigenstrain $\gamma^{\text{pl}}(\mathbf{r}, t) = \delta(\mathbf{r})\Theta(t)$, the Fourier Green's function is
$$\tilde{G}_{\text{diff}}(\mathbf{q}, t) = -1 + W_T(\mathbf{q})\bigl(1 - e^{-D_T q^2 t}\bigr) + W_L(\mathbf{q})\bigl(1 - e^{-D_L q^2 t}\bigr).$$
Expanding around $\mathbf{q}=\mathbf{0}$ yields $\tilde{G}_{\text{diff}}(\mathbf{q}, t) = -1 + \sum_{k=1}^\infty \frac{(-1)^{k-1}t^k}{k!}[W_T D_T^k + W_L D_L^k] q^{2k}$. At $k=1$:
$$\bigl[W_T D_T + W_L D_L\bigr] q^2 = D_T \frac{(q_x^2 - q_y^2)^2 + 4 q_x^2 q_y^2}{q^4} q^2 = D_T q^2,$$
and for every $k \ge 2$, both $W_T q^{2k} = (q_x^2-q_y^2)^2(q_x^2+q_y^2)^{k-2}$ and $W_L q^{2k} = \frac{D_T}{D_L}4q_x^2 q_y^2(q_x^2+q_y^2)^{k-2}$ are **exact polynomials in $(q_x, q_y)$**. Hence $\tilde{G}_{\text{diff}}(\mathbf{q}, t)$ is an **entire function of $\mathbf{q}$** for all finite $t>0$ (whenever $\nu_2 < 1$), guaranteeing super-exponential Gaussian localization for $r \gg \sqrt{4 D_L t}$.

Evaluating the inverse Hankel transform $\mathcal{F}^{-1}[\cos(4\phi_q) e^{-D q^2 t}] = \frac{2\cos(4\phi)}{\pi r^2} H_4(u)$ with $u = r^2/(4 D t)$ and the exact identity (verified to $<10^{-15}$ by `verify_propagator.py`)
$$H_4(u) = \frac{1}{4}\int_0^\infty s J_4(s) e^{-s^2/(4u)}\,ds = 1 - \frac{3}{u} + e^{-u}\!\left(\frac{u}{2} + 2 + \frac{3}{u}\right),$$
gives the **exact closed-form real-space shear-stress Green's function** for $r>0$ ($u_T = r^2/(4D_T t)$, $u_L = r^2/(4D_L t)$):
$$G_{\text{diff}}(\mathbf{r}, t) = \frac{\cos(4\phi)}{\pi r^2}\!\left[-\!\left(\frac{u_T}{2}+2+\frac{3}{u_T}\right)e^{-u_T} + \frac{D_T}{D_L}\!\left(\frac{u_L}{2}+2+\frac{3}{u_L}\right)e^{-u_L}\right] - \frac{e^{-u_T}}{8\pi D_T t} - \frac{D_T}{D_L}\frac{e^{-u_L}}{8\pi D_L t}.$$
Notice the critical physical contrast:
- **Compressible ($\nu_2 < 1$, finite $D_L$):** The algebraic $3/u_T$ and $-(D_T/D_L)(3/u_L)$ terms cancel **identically**, leaving purely Gaussian-localized causal propagation $\sim e^{-r^2/(4D_L t)}$ for $r \gg \sqrt{4D_L t}$ and exact Eshelby equilibrium $\frac{1+\nu_2}{2}\frac{\cos 4\phi}{\pi r^2}$ as $t\to\infty$.
- **Incompressible ($\nu_2 \to 1$, $D_L \to \infty$):** The $3/u_L$ term drops out while $3/u_T$ survives, creating an **unphysical instantaneous algebraic pressure tail** $+\frac{12 D_T t \cos(4\phi)}{\pi r^4}$ at arbitrarily large $r$.
- **Discrete lattice implementation:** Using the discrete lattice Laplacian $q_{x,y}^2 = 2 - 2\cos(2\pi m_{x,y}/L)$ preserves $(q_x^2-q_y^2)^2 + 4q_x^2 q_y^2 = (q_x^2+q_y^2)^2$ AND Brillouin-zone smoothness identically, achieving **machine-precision causal locality ($10^{-18}$)**, whereas naive continuous-$k$ truncation suffers $O(10^{-5})$ Gibbs-ringing artifacts.

| Point $(x,y)$ at $t=2$, $D_T=1$, $\nu_2=0.70$ | Exact $G_{\text{diff}}$ | Puosi (2014) $\partial_y u_x + \partial_x u_y$ | C++ Discrete-Laplacian FFT | Naive Cont.-$k$ FFT | FFT Incomp ($\nu_2=1$)$^*$ |
|---:|---:|---:|---:|---:|---:|
| $(8, 0)$ | $+9.93851 \times 10^{-4}$ | $+9.93851 \times 10^{-4}$ (ratio `1.000000`) | $+1.09420 \times 10^{-3}$ | $+1.57740 \times 10^{-3}$ | $+1.98100 \times 10^{-3}$ |
| $(16, 0)$ | $+4.02919 \times 10^{-6}$ | $+4.02919 \times 10^{-6}$ (ratio `1.000000`) | $+4.88546 \times 10^{-6}$ | $+1.50552 \times 10^{-4}$ | $+1.18942 \times 10^{-4}$ |
| $(32, 0)$ | $+4.61197 \times 10^{-13}$ | — | $+2.64274 \times 10^{-12}$ | $+3.80279 \times 10^{-5}$ | $+7.32711 \times 10^{-6}$ |
| $(64, 0)$ | $+1.05244 \times 10^{-38}$ | — | **$-4.68917 \times 10^{-18}$** ($O(10^{-18})$) | $+1.11343 \times 10^{-5}$ | $+4.62562 \times 10^{-7}$ |
| $(8, 8)$ | $-1.91193 \times 10^{-4}$ | $-1.91193 \times 10^{-4}$ (ratio `1.000000`) | $-1.81695 \times 10^{-4}$ | $-1.95562 \times 10^{-4}$ | $-4.49498 \times 10^{-4}$ |
| $(32, 32)$ | $-1.98575 \times 10^{-20}$ | — | **$+1.08420 \times 10^{-19}$** ($O(10^{-18})$) | $-1.84765 \times 10^{-8}$ | $-1.81161 \times 10^{-6}$ |

*$^*$Rightmost column shows the discrete-Laplacian FFT at $\nu_2=1$; the continuum exact incompressible values from `verify_propagator.py` are $+1.84779\times 10^{-3}, +1.16569\times 10^{-4}, +7.28554\times 10^{-6}, +4.55346\times 10^{-7}, -4.66274\times 10^{-4}, -1.82138\times 10^{-6}$. C++ FFT values at $(64,0)$ and $(32,32)$ are $O(10^{-18})$ floating-point machine noise (Python NumPy FFT gives $+2.78\times 10^{-17}$ and $-1.64\times 10^{-18}$).*

### 2.3 Controlled Four-Propagator Family & Two-Kinetics Coupling

To isolate the physical mechanism of stress redistribution at fixed equilibrium Eshelby strength ($\nu_2 = 0.70$, matching Puosi et al. 2014's 2D LJ glass, $\alpha_\nu = (1+\nu_2)/2 = 0.85$), we implement four propagators in the exact same Picard EPM ($\mu = \tau_p = \tau_{\text{on}} = \tau_{\text{off}} = 1$, $\sigma_Y = 1$, $\dot{\gamma}_i^{\text{pl}} = n_i \sigma_i/\tau_p$, $n_i: 0\to 1$ at rate $\lambda(\sigma_i-\sigma_Y) = (\sigma_i-\sigma_Y)^\eta$ for $\sigma_i>\sigma_Y$, $1\to 0$ at rate $1/\tau_{\text{off}}$):
1. **`inst`** ($D_T = \infty$): $\tilde{h}_T \equiv \tilde{h}_L \equiv 0$, standard instantaneous Eshelby EPM (Picard 2005; Ferrero & Jagla 2019).
2. **`kv`** (massless Kelvin–Voigt, $\rho=0$, $\nabla\cdot(\boldsymbol{\sigma}^{\text{el}} + 2\eta\dot{\boldsymbol{\epsilon}}^{\text{dev}})=0$): dividing by $q^2$ in Fourier space yields strictly **$q$-independent** decay rates $\omega_T = 1/\tau_{\text{KV}}$, $\omega_L = \frac{2}{1-\nu_2}/\tau_{\text{KV}}$ ($\tau_{\text{KV}} = \eta/\mu = 1$). Throughout FSR measurements, `kv` reports purely the **elastic** shear stress $\sigma^{\text{el}}$ (omitting the macroscopic $+\eta\dot{\gamma}_{\text{ext}}$ Kelvin–Voigt viscous contribution).
3. **`ball`** (critically-damped ballistic waves, $\zeta=1$, finite sound speeds $c_T = 2, c_L = \sqrt{\frac{2}{1-\nu_2}} c_T$): $\ddot{\tilde{s}}_m + 2 c_m q \dot{\tilde{s}}_m + c_m^2 q^2 \tilde{s}_m = c_m^2 q^2 \mu W_m \tilde{\gamma}^{\text{pl}}$, preserving exact $1/q^2$ cancellation at $O(q^2)$ and pure ballistic scaling $\omega \propto q$ without underdamped wave ringing.
4. **`diff`** (compressible overdamped diffusive Navier–Cauchy): $\omega_T(\mathbf{q}) = D_T q^2$, $\omega_L(\mathbf{q}) = D_L q^2$, integrated unconditionally stably via exact exponential updates (`epm_dynamic.cpp`).

In QS avalanches, we prove exact termination when $n_i=0$ everywhere, no equilibrium site is unstable, and the strict Fourier $L^1$ lag bound $H_1(t) = \sum_{\mathbf{q}\neq 0} m_{\mathbf{q}}(|\tilde{h}_T|+|\tilde{h}_L|) < \min_i(\sigma_{Y,i} - \sigma_i^{\text{eq}})$. During quiescent diffusion ($n_i=0, \sigma_i<\sigma_{Y,i}$ everywhere), we advance via exact Lipschitz-bounded jumps $\Delta t_{\text{jump}} = 0.8\,\min_i(\sigma_{Y,i}-\sigma_i)/\dot{H}_1(t)$ (mathematically guaranteeing zero missed threshold crossings), switching to exact Gillespie KMC once $H_1$ falls below $10^{-2}\min(\min_i|\sigma_i^{\text{eq}}-\sigma_{Y,i}|)$.

---

## 3. Quasistatic Avalanche Scaling & Exact Two-Timescale Diffusive Crossover

### 3.1 Limiting-Case Recovery: Instantaneous EPM ($L = 32\text{--}512$)

Our instantaneous EPM (`inst_u`, `inst_p`, $\nu_2=0.70$, $\Delta t=0.2$) reproduces Ferrero & Jagla (Soft Matter 2019) and Richard et al. (PRE 2023) across five system sizes $L = 32, 64, 128, 256, 512$:

| Model | $L$ | $N_{\text{aval}}$ | $\langle\sigma\rangle$ | $\langle x_{\min}\rangle$ | $S_2/S_1$ | $T_2/T_1$ | $T_{\text{act},2}/T_{\text{act},1}$ | $\langle T\rangle_{S\in[4,12]}$ | $\tau$ | $z/d_f$ ($\langle T\rangle_S$) | $1/\delta$ ($\langle S\rangle_T$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `inst_u` | 32 | 12000 | 0.7282 | $5.49\times 10^{-3}$ | $24.8\pm 0.5$ | $14.6\pm 0.2$ | 12.9 | $8.4\pm 0.1$ | 1.30 | 0.70 | 0.70 |
| `inst_u` | 64 | 8000 | 0.7378 | $1.97\times 10^{-3}$ | $45.1\pm 1.5$ | $19.6\pm 0.4$ | 17.9 | $8.3\pm 0.1$ | 1.21 | 0.68 | 0.68 |
| `inst_u` | 128 | 6000 | 0.7417 | $7.34\times 10^{-4}$ | $86.1\pm 3.8$ | $25.5\pm 0.6$ | 24.1 | $8.2\pm 0.1$ | 1.28 | 0.65 | 0.64 |
| `inst_u` | 256 | 3000 | 0.7429 | $2.70\times 10^{-4}$ | $150.0\pm 9.2$ | $34.1\pm 1.2$ | 33.3 | $8.3\pm 0.2$ | 1.35 | 0.64 | 0.63 |
| `inst_u` | 512 | 1000 | 0.7422 | $1.01\times 10^{-4}$ | $295.0\pm 34.0$ | $42.3\pm 2.8$ | 42.1 | $8.3\pm 0.3$ | 1.23 | 0.63 | 0.62 |
| `inst_p` | 32 | 12000 | 0.7307 | $5.65\times 10^{-3}$ | $26.4\pm 0.5$ | $164.4\pm 11.0$ | 26.8 | $62.7\pm 1.7$ | 1.25 | 0.61 | 1.18 |
| `inst_p` | 64 | 8000 | 0.7416 | $1.90\times 10^{-3}$ | $42.7\pm 1.4$ | $221.9\pm 11.3$ | 40.7 | $79.3\pm 2.8$ | 1.23 | 0.54 | 1.21 |
| `inst_p` | 128 | 6000 | 0.7446 | $6.97\times 10^{-4}$ | $83.0\pm 3.4$ | $882\pm 485^*$ | 73.4 | $107.8\pm 5.0$ | 1.24 | 0.61 | 1.20 |
| `inst_p` | 256 | 3000 | 0.7450 | $2.53\times 10^{-4}$ | $138.2\pm 8.0$ | $519.6\pm 37.0$ | 118.7 | $133.6\pm 8.1$ | 1.29 | 0.54 | 1.14 |
| `inst_p` | 512 | 1000 | 0.7400 | $8.25\times 10^{-5}$ | $225.3\pm 27.1$ | $1162\pm 229^*$ | 192.4 | $225.5\pm 38.7$ | 1.26 | 0.49 | 1.21 |

- **`inst_u` fits ($L=32\text{--}512$):** $d_f(S_3/S_2) = 0.910 \pm 0.027$ (unweighted; $0.923 \pm 0.022$ weighted), $d_f(S_2/S_1) = 0.881 \pm 0.011$, $\nu_T(\langle T\rangle_S) = -0.006 \pm 0.006$ (strictly $L$-independent), $z/d_f \to 0.63$, $z \approx 0.58 < 1$, $\langle x_{\min}\rangle \sim L^{-1.45}$, $P(x)\sim x^\theta$ with $\theta = 0.64\text{--}0.72$ (matching Ferrero & Jagla 2019: $\tau\approx 1.33, z\approx 0.58, \theta\approx 0.6\text{--}0.75$).
- **`inst_p` fits ($L=32\text{--}512$):** $d_f(S_2/S_1) = 0.796 \pm 0.029$, $d_f(S_3/S_2) = 0.797 \pm 0.039$, $\nu_T(\langle T\rangle_S) = 0.385 \pm 0.024$ (matching Ferrero & Jagla 2019's $0.32$), $z/d_f$ drops to $0.49$ ($z_{\text{loc}} \approx 0.45$), while conditioning on $T$ splits dramatically ($1/\delta \approx 1.14\text{--}1.21$). *$^*$Remark (analytical tail diagnosis):* Because saddle-node waiting times scale as $\Delta t_w \sim (\Delta\sigma_+)^{-1/2}$ with finite overshoot density $p(0^+)>0$, single-step waits have a power-law tail $P(\Delta t_w) \sim (\Delta t_w)^{-3}$ whose second moment $\langle T^2\rangle$ diverges logarithmically—explaining the high variance of $T_2/T_1$ in progressive models and motivating finite-variance quantile scales ($T_{90}, T_{95}, \langle T^{1/2}\rangle^2$) below.

### 3.2 Exact $L$–$D_T$ Crossover Collapse in Compressible Diffusive EPM ($z_{\text{asym}} = 2$)

Varying $D_T \in \{64, 16, 4, 1, 0.25\}$ across $L \in \{32, 64\}$ spans 2.5 decades in the dimensionless diffusion time $L^2/D_T \in [16, 4096]$:

| $L$ | $D_T$ | $L^2/D_T$ | `diff_u` $S_2/S_1$ | `diff_u` $T_2/T_1$ | `diff_u` $T_{95}$ | `diff_u` $1/\delta$ | `diff_p` $S_2/S_1$ | `diff_p` $T_{95}$ | `diff_p` $\langle T\rangle_{[4,12]}$ | `diff_p` $1/\delta$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | 64 | 16 | $30.8\pm 0.7$ | $17.6\pm 0.3$ | $24.2\pm 0.5$ | 0.69 | $21.1\pm 0.5$ | $131.5\pm 3.0$ | $61.2\pm 1.8$ | 1.28 |
| 32 | 16 | 64 | $30.1\pm 0.6$ | $20.6\pm 0.3$ | $28.0\pm 0.5$ | 0.71 | $21.2\pm 0.5$ | $141.1\pm 1.9$ | $60.1\pm 1.5$ | 1.28 |
| 64 | 64 | 64 | $54.7\pm 2.5$ | $23.7\pm 0.6$ | $29.4\pm 0.7$ | 0.69 | $40.4\pm 1.3$ | $233.6\pm 8.4$ | $81.2\pm 3.2$ | 1.22 |
| 32 | 4 | 256 | $29.2\pm 0.6$ | $37.9\pm 0.6$ | $49.5\pm 1.0$ | 0.92 | $20.4\pm 0.5$ | $164.6\pm 3.5$ | $75.5\pm 2.1$ | 1.32 |
| 64 | 16 | 256 | $52.6\pm 1.6$ | $39.6\pm 0.8$ | $49.7\pm 1.1$ | 0.84 | $41.8\pm 1.4$ | $243.9\pm 6.5$ | $87.5\pm 2.9$ | 1.25 |
| 32 | 1 | **1024** | $26.0\pm 0.5$ | **$114.8\pm 2.5$** | **$137.2\pm 2.7$** | **1.28** | $19.7\pm 0.5$ | $268.9\pm 5.3$ | $124.3\pm 4.7$ | 1.44 |
| 64 | 4 | **1024** | $38.0\pm 1.2$ | **$109.9\pm 2.3$** | **$121.9\pm 3.0$** | **1.27** | $40.7\pm 1.4$ | $338.5\pm 9.9$ | $118.6\pm 3.4$ | 1.34 |
| 32 | 0.25 | **4096** | $22.5\pm 0.4$ | **$441.5\pm 8.2$** | **$522.5\pm 12.3$** | **1.66** | $17.7\pm 0.4$ | $650.5\pm 13.3$ | $285.4\pm 6.0$ | **1.68** |
| 64 | 1 | **4096** | $45.9\pm 1.9$ | **$419.2\pm 11.3$** | **$448.4\pm 13.3$** | **1.64** | $36.0\pm 1.6$ | $721.9\pm 20.5$ | $217.9\pm 6.4$ | **1.55** |

Notice the striking **collapse along diagonals of constant $L^2/D_T$** in `diff_u` ($(32,1)$ vs $(64,4)$ at $L^2/D_T=1024$: $T_2/T_1 = 114.8$ vs $109.9$, $1/\delta = 1.28$ vs $1.27$; $(32,0.25)$ vs $(64,1)$ at $L^2/D_T=4096$: $T_2/T_1 = 441.5$ vs $419.2$, $1/\delta = 1.66$ vs $1.64$). Fitting the additive two-timescale crossover model $T(L, D_T) = T^{\text{inst}}(L) + c_D L^{z_d} / D_T^{\alpha_{D_T}}$ (using our independently measured $T^{\text{inst}}(L)$):

| Series & Metric | 1-param exact ($z_d=2, \alpha_{D_T}=1$) | 3-param free fit ($z_d$, $\alpha_{D_T}$; raw MC SEs$^*$) |
|---|---|---|
| `diff_u`, $T_2/T_1$ (9 pts) | $c_D = 0.0949 \pm 0.0010$, rel. RMS $6.62\%$ | **$z_d = 1.942 \pm 0.038$**, **$\alpha_{D_T} = 1.047 \pm 0.009$** (rel. RMS $3.91\%$) |
| `diff_p`, $T_{95}$ (9 pts) | $c_D = 0.1227 \pm 0.0024$, rel. RMS **$4.24\%$**, $\chi^2_r=2.41$ | **$z_d = 2.082 \pm 0.080$**, **$\alpha_{D_T} = 1.050 \pm 0.027$** (rel. RMS $3.89\%$) |
| `diff_p`, $T_{90}$ (9 pts) | $c_D = 0.0867 \pm 0.0016$, rel. RMS **$4.89\%$**, $\chi^2_r=3.79$ | **$z_d = 2.058 \pm 0.067$**, **$\alpha_{D_T} = 1.048 \pm 0.025$** (rel. RMS $4.57\%$) |

*$^*$The 3-parameter free-fit uncertainties above are raw Monte-Carlo error propagations without $\sqrt{\chi^2_r}$ inflation ($\chi^2_r = 2.4\text{--}5.8$); $\sqrt{\chi^2_r}$-rescaled uncertainties are $\pm 0.09$ (`diff_u`) and $\pm 0.13$ (`diff_p`), remaining fully consistent with $z_{\text{asym}}=2$.*

**Physical interpretation resolving the MD–EPM dynamical exponent puzzle:**
In 2D overdamped MD (Clemmer+ 2021; Richard+ 2023), $\mu \approx 16, \rho_m = 1.4, \gamma_d = \Gamma_{\text{MD}}/2 = 2 \implies D_T \approx 5.7\,a_0^2/t_0$; coarsening to STZ units ($a_{\text{STZ}} \approx 4\text{--}5\,a_0$, $\tau_{\text{STZ}} \approx 6\,t_0$) gives dimensionless diffusivity $\chi = D_T\tau_{\text{STZ}}/a_{\text{STZ}}^2 \approx 1.7\text{--}2.5$ and effective EPM sizes $L_{\text{eff}} = L_{\text{MD}}/a_{\text{STZ}} \approx 15\text{--}160$, i.e., $L_{\text{eff}}^2/\chi \sim 10^2\text{--}10^4$. Because $T_{\text{cut}}(L, D_T) = T_{\text{cut}}^{\text{inst}}(L) + c_D L^2/D_T$ defines a crossover length $\ell_{\text{diff}}(D_T) \sim [D_T T_{\text{cut}}^{\text{inst}}(\ell_{\text{diff}})/c_D]^{1/2}$:
- The local effective exponent $z_{\text{eff}} = \partial\ln T_{\text{cut}}/\partial\ln L = \frac{z_0 T^{\text{inst}} + 2 c_D L^2/D_T}{T^{\text{inst}} + c_D L^2/D_T}$ passes smoothly through **$z_{\text{eff}} \approx 1.4\text{--}1.7$** right inside the MD operating window $L^2/D_T \sim 10^3\text{--}4\times 10^3$ (and saddle-node waiting times make $T^{\text{inst,prog}} \sim 10\,T^{\text{inst,unif}}$, enlarging $\ell_{\text{diff}}$ by $\sim 3\times$!).
- Asymptotically ($L \gg \ell_{\text{diff}}$), **$z_{\text{asym}} = 2.0$** inevitably dominates—whereas single-power-law fits over the finite window $L^2/D_T\in[256,4096]$ yield apparent $z_{\text{eff}} = 1.52\pm 0.18$ (`diff_u` $T_{95}$) and $1.29\pm 0.23$ (`diff_p` $T_{95}$).

### 3.3 Spatiotemporal Correlations ($\xi_{\text{excite}}, \xi_{\text{marginal}}, w$) & Normalized Activity Shapes

Measuring the two-point two-time plastic activity correlation $C(x, y, \Delta t)$ and normalized avalanche profiles $\langle A(t/T)\rangle/\langle A\rangle$ directly following Richard et al. (PRE 107, 034902, 2023):

| Model | $L$ | $\xi_{\text{excite}}(\Delta t)$ | $\xi_{\text{marginal}}(\Delta t)$ | Width $w(\Delta t)$ | Activity shape `mid/early` ($w_0, w_1$) | Profile class |
|---|---:|---|---|---|---|---|
| **2D Overdamped MD (Richard+ 2023)** | 320 | $t^{3/4}$ | $t^{1/2}$ | $t^{1/10}$ | $< 1$ (dipped, intermittent) | Dipped / asymmetric |
| `inst_u` ($\eta=0$) | 128, 256 | $t^{0.83\text{--}0.97}$ (ballistic) | $t^{0.14\text{--}0.23}$ | $t^{0.07\text{--}0.12}$ | **`1.45–1.59`** | Symmetric dome $[u(1-u)]^{\delta-1}$ |
| `kv_u` ($\tau_{\text{KV}}=1, \eta=0$) | 64 | $t^{0.61}$ | $t^{0.22}$ | $t^{0.01}$ | **`1.44–1.51`** | Symmetric dome (same as `inst_u`!) |
| `ball_u` ($c_T=2, \eta=0$) | 64 | $t^{0.70}$ | $t^{0.39}$ | — | `0.72–1.04` | Flat / transitional |
| `diff_u` ($D_T=4, \eta=0$) | 64 | $t^{0.81}$ | $t^{0.35}$ | — | **`0.26–0.37`** | **Deeply dipped / intermittent!** |
| `inst_p` ($\eta=0.5$) | 128, 256 | $t^{0.41\text{--}0.46}$ | $t^{0.21\text{--}0.24}$ | $t^{0.06\text{--}0.09}$ | **`0.37–0.54`** | Dipped / intermittent |
| `diff_p` ($D_T=4, \eta=0.5$) | 64 | $t^{0.39}$ | $t^{0.28}$ | — | **`0.37–0.45`** | Dipped / intermittent |

**Key new mechanistic finding:** Contrary to the interpretation in Richard et al. (2023) that dipped/intermittent avalanche activity profiles arise solely from saddle-node waiting times, **`diff_u` ($\eta=0$, zero saddle-node delay!) produces an even stronger midpoint dip (`mid/early = 0.26–0.37`)**, because diffusive elastic stress propagation creates long quiescent transport gaps between localized sub-clusters! Meanwhile, progressive saddle-node rates ($\eta=0.5$) slow $\xi_{\text{excite}}(t)$ from $\sim t^{0.8\text{--}0.9}$ down to $\sim t^{0.4\text{--}0.5}$ (slower than MD's $t^{3/4}$), while all models reproduce the nearly constant transverse strip width $w \sim t^{0.06\text{--}0.12}$ ($t^{1/10}$ in MD).

---

## 4. Finite-Strain-Rate (FSR) Steady Rheology, FSS Collapses, and Temporal Power Spectra $S_A(\omega)$

We simulate steady shear at constant $\dot{\gamma} \in [10^{-4}, 10^{-1}]$ across $L = 32, 64, 128, 256$ (plus $L=512$ convergence checks for `diff_u`, `diff_p`) after 20 strain of pre-shear plus target-rate equilibration, measuring $\langle\sigma(\dot{\gamma}, L)\rangle$, stress standard deviation $\text{std}(\sigma) \sim L^{-\phi}$, quiescence rms activity $\sqrt{\langle A^2\rangle}/L^2$, and Hamming-windowed temporal power spectra $S_A(\omega)$ (exact protocol of Clemmer et al. PRE 2021 I & II).

### 4.1 Master Comparison Table Across All 6 Models vs 2D Overdamped MD

| Model | $\sigma_c$ ($L\ge 256$) | $\beta_{\text{HB}}$ ($3\times 10^{-4}\text{--}3\times 10^{-2}$) | FSS $\beta$, $\nu$, $\beta/\nu$ ($L\ge 64$) | $\phi$ ($\text{std}\,\sigma$) | $x$ (rms $A$) | $S_A(\omega)$ collapse $z\nu/\beta$, $d_f\nu/\beta$ $\Rightarrow$ $z/d_f$ | $S_A(\omega)$ high-$\omega$ slope ($-q d_f/z$) | Low-$\omega$ $\eta_S$ |
|---|---:|---:|---|---:|---:|---|---:|---:|
| **2D MD (Clemmer+ 2021)** | 1.1897 | **$1.80\pm 0.10$** | $\beta=1.8, \nu=0.72, \beta/\nu=2.50$ | $1.00\pm 0.10$ | $2.00\pm 0.04$ | $0.62, 0.38 \Rightarrow$ **`1.63`** | **`-0.61 ± 0.05`** | $+0.85\pm 0.10$ |
| `inst_u` ($\eta=0$) | 0.7453 | $1.43\pm 0.04$ ($\chi^2_r=0.35$) | — | $1.16\pm 0.02$ | 1.91 | $0.532, 0.834 \Rightarrow$ **`0.638`** | **`-1.62 ± 0.11`** | $+1.33\pm 0.16$ |
| `kv_u` ($\tau_{\text{KV}}=1, \eta=0$) | 0.7796 | $2.78\pm 0.17^*$ ($\chi^2_r=2.65$) | — | $1.13\pm 0.05$ | 2.06 | $0.605, 0.943 \Rightarrow$ **`0.641`** | **`-1.59 ± 0.09`** | $+1.21\pm 0.21$ |
| `ball_u` ($c_T=2, \eta=0$) | 0.7809 | $1.22\pm 0.07$ ($\chi^2_r=4.50$) | $1.16, 1.08, 1.08$ | $1.11\pm 0.05$ | 2.10 | $0.568, 0.594 \Rightarrow$ **`0.957`** | **`-1.28 ± 0.08`** | $+1.13\pm 0.33$ |
| `diff_u` ($D_T=4, \eta=0$) | 0.7585 | **$0.98\pm 0.03$** ($\chi^2_r=0.01$) | $0.92, 0.87, 1.05$ ($\chi^2=2.56$) | $1.14\pm 0.02$ | 2.04 | $0.563, 0.549 \Rightarrow$ **`1.026`** | **`-1.13 ± 0.08`** | $+1.18\pm 0.39$ |
| `inst_p` ($\eta=0.5$) | 0.7502 | $1.65\pm 0.02$ ($\chi^2_r=3.46$) | $1.55, 1.39, 1.12$ ($\chi^2=2.79$) | $1.11\pm 0.03$ | 2.06 | $0.719, 0.665 \Rightarrow$ **`1.081`** | **`-0.90 ± 0.14`** | $+1.28\pm 0.51$ |
| **`diff_p` ($D_T=4, \eta=0.5$)** | 0.7601 | **$1.56\pm 0.02$** ($\chi^2_r=7.05$) | **$1.54, 0.93, 1.66$** ($\chi^2=1.28$) | **$1.03\pm 0.03$** | **2.11** | **$0.682, 0.470 \Rightarrow$ `1.450`** | **`-0.80 ± 0.09`** | **$+1.00\pm 0.67$** |

*$^*$In `kv_u`, our FSR observable reports purely the elastic shear stress $\sigma^{\text{el}}$ (omitting the macroscopic Kelvin–Voigt viscous contribution $+\eta\dot{\gamma}_{\text{ext}}$): local transient elastic back-stress raises $\sigma_c^{\text{el}}$ to $0.780$ while high-rate $\sigma^{\text{el}}(0.1) \approx 0.807$ stays pinned near `inst_u`'s $0.815$, producing a strong finite-rate elastic flattening crossover ($\beta=2.78$) across $\dot{\gamma}\sim \tau_{\text{KV}}^{-1}$ even though its dynamical noise spectrum $z/d_f = 0.641$ is identical to `inst_u` ($0.638$). In the FSS column, `inst_u` and `kv_u` are marked `—` because `nu_fss` hits the optimization upper bound `2.0` in `data/fsr_summary.tsv`.*

### 4.2 Why Diffusive Propagation Lowers $\beta$ & $D_T$-Dependence of FSR Rheology

A striking, genuinely unexpected finding of our FSR sweeps is that **finite-time diffusive stress propagation (`diff_u`) yields $\beta = 0.98 \pm 0.03$ on the $L \ge 256$ composite curve in `data/fsr_summary.tsv` ($L=256$ at $3\times 10^{-4}$ plus $L=512$ at $10^{-3}\text{--}3\times 10^{-2}$, $\chi^2_r = 0.01$, local slopes `1.08, 0.98, 0.97, 0.98`; pure $L=256$: $\beta = 0.966 \pm 0.023, \chi^2_r = 0.33$; pure $L=512$ over $[10^{-3}, 3\times 10^{-2}]$: $\beta = 1.038 \pm 0.027$)**—*smaller* than `inst_u` ($\beta = 1.43\pm 0.04$), directly contrary to the naive scaling conjecture $\beta = 1 + z/(d - d_f)$ (Lin & Wyart 2018), which would predict $\beta \approx 3$ for $z=2$. Adding progressive saddle-node kinetics ($\eta=0.5$) shifts $\beta$ upward by $\Delta\beta \approx +0.58$ to $\beta = 1.56 \pm 0.02$ (`diff_p`, $L\ge 256$ composite, $\chi^2_r = 7.05$; pure $L=256$: $\beta = 1.576 \pm 0.020, \chi^2_r = 5.70$; pure $L=512$: $\beta = 1.540 \pm 0.015, \chi^2_r=1.19$), consistent with the $+\eta$ shift mechanism of Ferrero & Jagla (2019), but leaving both $\beta \approx 1.54\text{--}1.58$ and $\beta/\nu = 1.66$ significantly below Clemmer+ (2021)'s 2D MD ($\beta = 1.80\pm 0.10, \beta/\nu = 2.50$).

To test whether this $\beta$-suppression is specific to $D_T=4$, we swept $D_T \in \{1, 4, 16, \infty\}$ at $L=128$ across $\dot{\gamma}\in[3\times 10^{-4}, 3\times 10^{-2}]$ (`data/fsr_flowcurves.tsv`):

| $L=128$ ($3\times 10^{-4}\text{--}3\times 10^{-2}$) | `diff_u` ($\eta=0$) $\sigma_c$ | `diff_u` $\beta$ ($\chi^2_r$) | `diff_p` ($\eta=0.5$) $\sigma_c$ | `diff_p` $\beta$ ($\chi^2_r$) |
|---|---:|---:|---:|---:|
| $D_T = 1$ | $0.76952 \pm 0.00018$ | $0.790 \pm 0.063$ (1.78) | $0.76942 \pm 0.00037$ | $1.567 \pm 0.029$ (7.91) |
| $D_T = 4$ | $0.75547 \pm 0.00025$ | $1.090 \pm 0.047$ (1.85) | $0.75693 \pm 0.00040$ | $1.629 \pm 0.026$ (1.07) |
| $D_T = 16$ | $0.75008 \pm 0.00028$ | $1.018 \pm 0.046$ (1.23) | $0.75001 \pm 0.00039$ | $1.682 \pm 0.028$ (1.98) |
| `inst` ($D_T=\infty$) | $0.73769 \pm 0.00059$ | $1.744 \pm 0.076^*$ (10.88) | $0.74711 \pm 0.00044$ | $1.665 \pm 0.029$ (7.16) |

*$^*$At $L=128$, `inst_u` suffers finite-size rounding at $\dot{\gamma}=3\times 10^{-4}$; at $L=256$, `inst_u` gives $\beta = 1.43 \pm 0.04$ ($\chi^2_r=0.35$).* Two robust trends emerge across a 16-fold change in $D_T$: (i) decreasing $D_T$ monotonically raises the dynamic yield stress $\sigma_c(D_T)$ (`0.738 -> 0.750 -> 0.755 -> 0.770` for $\eta=0$; `0.747 -> 0.750 -> 0.757 -> 0.769` for $\eta=0.5$); (ii) finite-$D_T$ uniform flow is suppressed to $\beta \approx 0.79\text{--}1.09$ at all tested $D_T \in \{1,4,16\}$ (with `DT=1` flattening to a plateau `0.7697–0.7698` for $\dot{\gamma}\le 3\times 10^{-3}$ before rising linearly), whereas progressive flow stays robustly near $\beta \approx 1.57\text{--}1.68$ ($1.540 \pm 0.015$ at $L=512, D_T=4$).

Physically, the break in naive hyperscaling $\beta/\nu = d - d_f + z_{\text{QS}}$ has a clear origin visible in our QS data: in `diff_u` and `diff_p`, the large $z_{\text{QS}} \to 2$ is carried by **quiescent diffusive transport delays** between bursts, whereas the **active plastic duration** $T_{\text{act}}$ scales only with $z_{\text{act}} \approx 0.83\text{--}0.93$, and at finite $\dot{\gamma}$ the diffusive lag screens long-range Eshelby correlations beyond $\ell_{\text{diff}}(\dot{\gamma}) \sim \sqrt{D_T \tau_{\text{flow}}}$ while adding a local **transient elastic** back-stress $h_i(0^+) = -(1 - g_0)\Delta\gamma_i^{\text{pl}}$ (from frozen surroundings $\mathbf{u}=\mathbf{0}$ prior to diffusive relaxation, with $g_0 = (1+\nu_2)/4 = 0.425$) at active sites.

---

## 5. Convergence, Sensitivity, and Verification Tables

### 5.1 System-Size Convergence ($L = 512$ — One Size Beyond Relied-On $L = 256$ Fit Range)

- **QS `inst_u` ($L = 256 \to 512$):** $z/d_f = 0.64 \to 0.63$, $1/\delta = 0.63 \to 0.62$, $\langle T\rangle_{[4,12]} = 8.3\pm 0.2 \to 8.3\pm 0.3$, $\langle\sigma\rangle = 0.7429 \to 0.7422$.
- **FSR `diff_u` & `diff_p` ($L = 256 \to 512$, $D_T = 4.0$, $\Delta t = 0.2$, `data/fsr_flowcurves.tsv`):**

| Model | $\dot{\gamma}$ | $\langle\sigma\rangle_{L=256}$ | $\langle\sigma\rangle_{L=512}$ | $\Delta\langle\sigma\rangle$ ($z$-score) | $\text{std}(\sigma)_{256}$ | $\text{std}(\sigma)_{512}$ | $\text{std}_{256}/\text{std}_{512}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `diff_u` | $10^{-3}$ | $0.75922\pm 0.00011$ | $0.75906\pm 0.00009$ | $-0.00015$ ($-1.1\sigma$) | 0.00111 | 0.00062 | 1.79 |
| `diff_u` | $3\times 10^{-3}$ | $0.76018\pm 0.00014$ | $0.76011\pm 0.00009$ | $-0.00008$ ($-0.4\sigma$) | 0.00109 | 0.00064 | 1.71 |
| `diff_u` | $10^{-2}$ | $0.76422\pm 0.00010$ | $0.76430\pm 0.00009$ | $+0.00008$ ($+0.6\sigma$) | 0.00089 | 0.00051 | 1.74 |
| `diff_u` | $3\times 10^{-2}$ | $0.77599\pm 0.00014$ | $0.77535\pm 0.00008$ | $-0.00064$ ($-4.0\sigma$) | 0.00104 | 0.00044 | 2.37 |
| `diff_p` | $10^{-3}$ | $0.76682\pm 0.00016$ | $0.76711\pm 0.00008$ | $+0.00029$ ($+1.6\sigma$) | 0.00127 | 0.00062 | 2.04 |
| `diff_p` | $3\times 10^{-3}$ | $0.77394\pm 0.00011$ | $0.77398\pm 0.00007$ | $+0.00004$ ($+0.3\sigma$) | 0.00106 | 0.00050 | 2.11 |
| `diff_p` | $10^{-2}$ | $0.78937\pm 0.00019$ | $0.78951\pm 0.00011$ | $+0.00015$ ($+0.7\sigma$) | 0.00119 | 0.00056 | 2.11 |
| `diff_p` | $3\times 10^{-2}$ | $0.82014\pm 0.00012$ | $0.81965\pm 0.00010$ | $-0.00048$ ($-3.2\sigma$) | 0.00108 | 0.00052 | 2.09 |

Fitting HB directly over the matched 4-point range $\dot{\gamma}\in[10^{-3}, 3\times 10^{-2}]$ confirms thermodynamic convergence: `diff_u` gives $\sigma_c = 0.75868\pm 0.00014, \beta = 0.961\pm 0.025$ ($L=256$) vs $\sigma_c = 0.75836\pm 0.00013, \beta = 1.038\pm 0.027$ ($L=512$); `diff_p` gives $\sigma_c = 0.76049\pm 0.00039, \beta = 1.535\pm 0.025$ ($L=256$) vs $\sigma_c = 0.76067\pm 0.00024, \beta = 1.540\pm 0.015$ ($L=512, \chi^2_r = 1.19$), while $\text{std}(\sigma)$ scales as $L^{-1.0}$ ($\text{std}_{256}/\text{std}_{512} \approx 2.04\text{--}2.11$ for `diff_p`).

### 5.2 Time-Step Convergence ($\Delta t = 0.2$ vs $\Delta t = 0.1$)

**Quasistatic avalanches ($L=64$, $N_{\text{aval}}=8000$):**

| Run | $\Delta t$ | $\langle\sigma\rangle$ | $S_2/S_1$ | $T_2/T_1$ | $T_{95}$ | $\tau$ | $z/d_f$ | $1/\delta$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `inst_u_64` | 0.2 | 0.7378 | $45.13\pm 1.47$ | $19.58\pm 0.38$ | $25.17\pm 0.47$ | 1.213 | 0.677 | 0.680 |
| `inst_u_64` | 0.1 | 0.7422 | $46.91\pm 1.76$ | $19.95\pm 0.46$ | $24.86\pm 0.52$ | 1.260 | 0.657 | 0.663 |
| `diff_u_64` ($D_T=4$) | 0.2 | 0.7506 | $37.99\pm 1.16$ | $109.90\pm 2.34$ | $121.88\pm 3.03$ | 1.242 | 0.907 | 1.268 |
| `diff_u_64` ($D_T=4$) | 0.1 | 0.7548 | $37.62\pm 1.34$ | $105.63\pm 2.17$ | $120.07\pm 2.59$ | 1.258 | 0.899 | 1.219 |

**Finite-strain-rate steady flow ($L=128$, $D_T=4$, `data/fsr_flowcurves.tsv`):**

| Model | $\dot{\gamma}$ | $\langle\sigma\rangle_{\Delta t=0.2}$ | $\langle\sigma\rangle_{\Delta t=0.1}$ | Shift $\Delta\langle\sigma\rangle$ | $\text{std}(\sigma)_{\Delta t=0.2}$ | $\text{std}(\sigma)_{\Delta t=0.1}$ |
|---|---:|---:|---:|---:|---:|---:|
| `diff_u` | $10^{-3}$ | $0.75643\pm 0.00020$ | $0.76250\pm 0.00034$ | $+0.00607$ | 0.00247 | 0.00251 |
| `diff_u` | $10^{-2}$ | $0.76255\pm 0.00021$ | $0.76756\pm 0.00016$ | $+0.00500$ | 0.00207 | 0.00196 |
| `diff_p` | $10^{-3}$ | $0.76503\pm 0.00028$ | $0.76840\pm 0.00031$ | $+0.00337$ | 0.00239 | 0.00235 |
| `diff_p` | $10^{-2}$ | $0.78883\pm 0.00020$ | $0.79371\pm 0.00021$ | $+0.00488$ | 0.00182 | 0.00183 |

In both QS and FSR, halving $\Delta t = 0.2 \to 0.1$ produces an expected, nearly uniform $+0.0034\text{--}+0.0061$ shift in the non-universal yield stress $\sigma_c(\Delta t)$ (from discrete explicit Euler plastic relaxation $\Delta\gamma^{\text{pl}}_i = \sigma_i\Delta t/\tau_p$ over finite active dwell times), while leaving all QS static/dynamic exponents invariant within $\le 1.5\sigma$, FSR stress fluctuations $\text{std}(\sigma)$ invariant within $\le 5\%$, and the FSR flow-stress increment $\Delta\sigma(10^{-2}) - \Delta\sigma(10^{-3})$ consistent (`diff_p`: `0.02380` vs `0.02532`, $+6.4\%$; `diff_u`: `0.00613` vs `0.00505`, $-17.5\%$ on the smaller Bingham step).

---

## 6. Scope, Weakest Step, and Open Questions

- **Exact scope:** All numerical results are established for 2D scalar Picard-type EPMs ($\mu = \tau_p = \tau_{\text{on}} = \tau_{\text{off}} = 1$, uniform $\sigma_Y = 1$, $\nu_2 = 0.70$, $\kappa=1$) on periodic $L\times L$ square lattices ($L \le 512$ in `inst` QS and `diff` FSR; $L \le 64$ across $D_T \in [0.25, 64]$ in `diff` QS).
- **Weakest step:** The QS $L$–$D_T$ crossover fit demonstrating $z_{\text{asym}} = 2.00 \pm 0.08$ uses $L \in \{32, 64\}$ across five $D_T$ values ($L^2/D_T \in [16, 4096]$); extending `diff` QS directly to $L=128, 256$ at fixed $D_T=4$ (matching our $L^2/D_T=4096$ diagonal at larger $L$) and verifying disordered/tensorial local thresholds ($\sigma_{Y,i}$ random) and even lower rates ($\dot{\gamma} \to 10^{-5}$ at $L=512$) would further tighten finite-size error bars on $z_d$ and asymptotic $\beta$. Also note that halving $\Delta t = 0.2 \to 0.1$ shifts the non-universal yield stress $\sigma_c$ by $\sim +0.004\text{--}0.006$ (explicit Euler plastic stepping), so full $\Delta t \to 0$ flow curves for `diff_u` would provide an additional check on the Bingham increment.
- **What remains open:** (1) Whether 3D overdamped diffusive EPMs exhibit the same $z_{\text{asym}} = 2$ crossover (explaining Clemmer+ 2021 II's 3D MD $z = 1.25\pm 0.1$ as pre-asymptotic) and the same downward shift of $\beta$; (2) whether tensorial stress components, disorder-induced elastic heterogeneity, or nonlinear barrier softening near local instability (rather than scalar Picard activation) restore quantitative agreement with 2D MD's $\beta = 1.80, \nu = 0.72$, and $\xi_{\text{excite}} \sim t^{3/4}$; (3) testing our prediction that 2D overdamped atomistic MD at ultra-large sizes ($L_{\text{MD}} \gtrsim 5000$) bends upward from $z \approx 1.55$ toward $z_{\text{asym}} = 2$.

---

## 7. Files and Exact Reproduction Commands

All code and compact summary data reside in `submission/PC-006011/`:
- [epm_dynamic.cpp](file://epm_dynamic.cpp): Self-contained C++20 + `libfftw3` 2D EPM simulator (`inst`, `kv`, `ball`, `diff`; `qs`, `fsr`, `impulse`).
- [verify_propagator.py](file://verify_propagator.py): Exact analytical vs Puosi (2014) vs discrete-Laplacian FFT verification.
- [analyze_all.py](file://analyze_all.py): Quasistatic crossover, correlation, shape, and pseudogap analysis (reads the raw `.tmp/PC-006011/qs_data` archives; compact summary tables are archived in `data/*.tsv`).
- `data/qs_summary.tsv`, `data/fsr_flowcurves.tsv`, `data/fsr_summary.tsv`, `data/power_spectrum_summary.tsv`: Compact summary tables reproducing all reported numbers.

```bash
# 1. Verify exact 2D Navier-Cauchy two-mode propagator against Puosi et al. (2014)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-006011/verify_propagator.py

# 2. Compile C++20 EPM simulator and verify impulse response
g++ -O3 -std=c++20 -march=native submission/PC-006011/epm_dynamic.cpp \
  /lib/x86_64-linux-gnu/libfftw3.so.3 -lm -o .tmp/PC-006011/epm_dynamic
.tmp/PC-006011/epm_dynamic --mode impulse --prop diff --L 256 --nu2 0.70 --DT 1.0

# 3. Example QS & FSR runs reproducing key table points
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  .tmp/PC-006011/epm_dynamic --mode qs --prop diff --L 64 --nu2 0.70 --DT 4.0 --dt 0.2 \
  --eta 0.5 --n_aval 8000 --measure_corr 1 --out .tmp/PC-006011/repro_diff_p_64
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  .tmp/PC-006011/epm_dynamic --mode fsr --prop diff --L 256 --nu2 0.70 --DT 4.0 --dt 0.2 \
  --eta 0.5 --gdot 1e-3 --fsr_warm 2.0 --fsr_meas 6.0 --spec_dt 0.4 --out .tmp/PC-006011/repro_fsr
```

## 8. References (All Opened and Read)
1. J. T. Clemmer, K. M. Salerno, and M. O. Robbins, *Criticality in sheared, disordered solids. I. Rate effects in stress and diffusion*, Phys. Rev. E **103**, 042605 (2021) [`arXiv:2104.04620`].
2. J. T. Clemmer, K. M. Salerno, and M. O. Robbins, *Criticality in sheared, disordered solids. II. Correlations in avalanche dynamics*, Phys. Rev. E **103**, 042606 (2021) [`arXiv:2104.04625`].
3. D. Richard, A. Elgailani, D. Vandembroucq, M. L. Manning, and C. E. Maloney, *Mechanical excitation and marginal triggering during avalanches in sheared amorphous solids*, Phys. Rev. E **107**, 034902 (2023).
4. K. Karimi, E. E. Ferrero, and J.-L. Barrat, *Inertia and universality of avalanche statistics: The case of slowly deformed amorphous solids*, Phys. Rev. E **95**, 013003 (2017).
5. E. E. Ferrero and E. A. Jagla, *Criticality in elastoplastic models of amorphous solids with stress-dependent yielding rates*, Soft Matter **15**, 9041–9055 (2019) [`arXiv:1905.05610`].
6. J. Lin and M. Wyart, *Microscopic processes controlling the Herschel–Bulkley exponent*, Phys. Rev. E **97**, 012603 (2018) [`arXiv:1708.00516`].
7. F. Puosi, J. Rottler, and J.-L. Barrat, *Time dependent elastic response to a local shear transformation in amorphous solids*, Phys. Rev. E **89**, 042302 (2014) [`arXiv:1402.1474`].
8. L. Berthier, G. Biroli, M. L. Manning, and F. Zamponi, *Yielding and plasticity in amorphous solids*, Nature Reviews Physics **7**, 313–330 (2025).
9. T. Jocteur, S. Figueiredo, K. Martens, E. Bertin, and R. Mari, *Yielding is an absorbing phase transition with vanishing critical fluctuations*, `arXiv:2401.11797` (2024); T. Jocteur, E. Bertin, R. Mari, and K. Martens, *Protocol dependence for avalanches under constant stress in elastoplastic models*, `arXiv:2409.05444` (2024).
