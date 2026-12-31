# PC-006011: Universality of Yielding in Overdamped Atomistic and Elastoplastic Models

## 1. Exact Scientific Question & Main Result

**Open question (`still_open`):** At fixed spatial dimension ($d=2$) and matched steady slow shear, can finite-time elastic stress redistribution and realistic local yielding kinetics make a coarse-grained elastoplastic model (EPM) reproduce the asymptotic static and dynamic critical scaling of overdamped particle-resolved molecular dynamics (MD)?

**Summary of our quantitative answer (scoped explicitly to 2D scalar Picard-type EPMs on periodic $L \times L$ lattices up to $L=512$ with uniform thresholds $\sigma_Y=1$, $\nu_2=0.70$, and steady simple shear):**

We derive from first principles the **exact two-mode compressible overdamped Navier–Cauchy stress propagator** ($\Gamma \partial_t \mathbf{u} = \nabla \cdot \boldsymbol{\sigma}^{\text{el}}(\mathbf{u}, \boldsymbol{\epsilon}^{\text{pl}})$), prove its exact real-space closed form and discrete-lattice $1/q^2$ causal cancellation, and perform a controlled **$4 \times 2$ mechanism matrix** contrasting four elastic stress-propagation laws—(i) instantaneous Eshelby ($D_T=\infty$), (ii) massless Kelvin–Voigt internal viscosity ($\tau_{\text{KV}} = \eta/\mu$, $q$-independent), (iii) critically-damped ballistic waves (finite $c_T, c_L$, $\zeta=1$), and (iv) exact compressible overdamped diffusive elasticity ($D_T = \mu/\Gamma$, $D_L = \frac{2}{1-\nu_2}D_T$)—each paired with uniform ($\lambda = \tau_{\text{on}}^{-1}$, $\eta=0$) and saddle-node progressive ($\lambda = \tau_{\text{on}}^{-1}(\sigma-\sigma_Y)^{1/2}$, $\eta=1/2$) local yielding kinetics. Benchmarking both quasistatic (QS) avalanches and finite-strain-rate (FSR) steady flow directly against 2D overdamped MD benchmarks (**Clemmer, Salerno & Robbins, PRE 103, 042605 & 042606 (2021)**; **Richard et al., PRE 107, 034902 (2023)**), we establish a **three-part partial resolution**:

1. **Static universality, stress fluctuations, and quiescence scaling hold across all four propagators and both kinetics:** Across all eight models, static avalanche size exponents ($\tau \approx 1.18\text{--}1.34$, $d_f \approx 0.84\text{--}0.98$ with `inst_p` $0.84\pm 0.02$ and `inst_u` $0.93\pm 0.03$), pseudogap scaling ($\theta = 0.65\text{--}0.77$, with `ball_u_64` reaching $0.766$), macroscopic stress fluctuations ($\Delta\sigma \sim L^{-\phi}$ with $\phi = 1.02\text{--}1.16$, MD: $1.0\pm 0.1$), and the quiescence crossover ($\sqrt{\langle A^2\rangle}$ collapsing vs $\dot{\gamma} L^x$ with $x = 1.94\text{--}1.99$, MD: $2.00\pm 0.04$) remain consistent with 2D overdamped MD.
2. **Pre-asymptotic dynamical trends move toward 2D overdamped MD under compressible diffusive drag + saddle-node kinetics—NOT Kelvin–Voigt viscosity—but do not sharply reproduce MD's power-spectrum collapse or its separate $z$ and $d_f$:**
   - **Massless Kelvin–Voigt viscosity** ($\eta \nabla^2 \dot{\mathbf{u}}$, the overdamped limit of Karimi, Ferrero & Barrat PRE 2017) has a $q$-independent relaxation rate $\mu/\eta$ and remains close to the instantaneous EPM dynamical class: steep high-frequency spectral decay $-1.56\pm 0.10$ (vs $-1.42\pm 0.45$ for `inst_u` in 4-seed ensemble spectra), $z/d_f = 0.68\pm 0.05$ from 4-seed $L=256$ Welch–Hamming $S_A(\omega)$ collapse (vs $0.62\pm 0.03$ for `inst_u`), and symmetric domed avalanche profiles (`mid/early = 1.44–1.51`).
   - **Critically-damped ballistic waves** ($\omega_m = c_m q$) sit near 4-seed ensemble $z/d_f = 1.00\pm 0.09$ from $S_A(\omega)$ collapse ($1/\delta \approx 0.84\text{--}0.90$ in QS), consistent with the ballistic causality bound $z \approx 1$ conjectured by Lin & Wyart (PRE 2018).
   - **Compressible diffusive drag** ($D_T = \mu/\Gamma$, the exact continuum limit of 1-body Langevin/gradient-descent drag in Clemmer+ 2021 and Richard+ 2023) lifts $z/d_f > 1$ (4-seed ensemble `diff_u`: $z/d_f = 1.19 \pm 0.04$), splits $\langle S\rangle_T$ from $\langle T\rangle_S$, and **flips normalized avalanche profiles $\langle A(t/T)\rangle$ from symmetric domes (`mid/early = 1.41–1.66`) to deeply dipped intermittent profiles (`mid/early = 0.26–0.37`) even at uniform rate $\eta=0$**. Adding saddle-node kinetics ($\eta=0.5$, `diff_p` at $D_T=4$) gives size-dependent duration $\langle T\rangle_{[4,12]} \sim L^{\nu_T}$ ($\nu_T = 0.69$ at $D_T=4$, spanning $0.58\text{--}1.03$ for $D_T=16\text{--}1$, vs MD $\simeq 0.8$) and raises the $L=256$ power-spectrum collapse ratio above all other 2D EPMs tested, but with substantial seed and fit-choice uncertainty: across 8 independent seeds (`12345, 1..7`) at the default window ($\omega \le 0.65, \dot{\gamma} \le 10^{-2}$), single-seed $z/d_f$ spans $1.21\text{--}1.69$ (mean $1.42 \pm 0.16$ SD; `seed=1`: $1.33$, `seed=2`: $1.62$, `seed=12345`: $1.69$ at the upper tail, with archived single-seed fit span $1.48\text{--}2.26$). Averaging spectra over all 8 seeds halves the collapse residual (`rms_log = 0.14` vs `0.29`) and yields $z\nu/\beta = 0.581 \pm 0.021$, $d_f\nu/\beta = 0.409 \pm 0.012$, and $z/d_f = 1.42 \pm 0.06$ (jackknife SE; $\pm 0.19$ SD across fit choices $\omega_{\max}\in[0.3,2.0], \dot{\gamma}_{\max}\in[3\times 10^{-3},3\times 10^{-2}]$, combined $\pm 0.20$; ensemble span $1.21\text{--}1.50$ below the microscopic cutoff $\omega_{\max}\le 0.65$ and $1.21\text{--}1.88$ up to $\omega_{\max}=2.0$), with high-$\omega$ slope $-0.83 \pm 0.04$ and low-$\omega$ $\eta_S = +1.21 \pm 0.41$ (vs MD $0.62, 0.38, 1.63, -0.61\pm 0.05, +0.85\pm 0.10$). Thus only the scaled exponents $(z\nu/\beta, d_f\nu/\beta)$ and their noisy ratio $z/d_f$ fall in the broad neighborhood of MD—not a precise match, and as shown below, the separate exponents $z$ and $d_f$ implied by `diff_p`'s own $\beta/\nu$ do not match MD.
3. **True asymptotic ($L\to\infty$, $\dot{\gamma}\to 0$) dynamic universality with reported 2D MD exponents is NOT restored—three quantitative discrepancies survive:**
   - **(a) Quasistatic diffusive durations point to $z_{\text{asym}} \approx 2$ rather than $1.55 \pm 0.1$:** Across $L\in\{32,64\}$ and $D_T\in\{0.25,1,4,16,64,\infty\}$ (regenerated uniformly with `--nu2 0.70 --dt 0.2 --warm_strain 12.0 --seed 12345`), characteristic durations follow the additive two-timescale crossover ansatz
     $$T_{\text{cut}}(L, D_T) = T_{\text{cut}}^{\text{inst}}(L) + c_D \frac{L^{z_d}}{D_T^{\alpha_{D_T}}},$$
     with free-fit exponents (quadrature weights $\sqrt{\sigma_T^2 + \sigma_{T_{\text{inst}}}^2}$, raw MC SEs and $\sqrt{\max(1,\chi^2_r)}$-rescaled SEs):
     - `diff_u` ($\eta=0$): $z_d = 2.168 \pm 0.040$ (rescaled $\pm 0.077$), $\alpha_{D_T} = 1.105 \pm 0.010$ (rescaled $\pm 0.019$) for $T_2/T_1$ ($\chi^2_r=3.79$); $z_d = 1.966 \pm 0.040$ (rescaled $\pm 0.044$), $\alpha_{D_T} = 1.075 \pm 0.010$ (rescaled $\pm 0.011$) for $T_{95}$ ($\chi^2_r=1.19$).
     - `diff_p` ($\eta=0.5$): $z_d = 2.133 \pm 0.249$ (rescaled $\pm 0.273$), $\alpha_{D_T} = 1.052 \pm 0.077$ (rescaled $\pm 0.084$) for $T_2/T_1$ ($\chi^2_r=1.20$; 1-parameter $z_d=2,\alpha=1$ gives $\chi^2_r=0.96$); $z_d = 1.954 \pm 0.074$, $\alpha_{D_T} = 1.033 \pm 0.029$ for $T_{95}$ ($\chi^2_r=0.10$; 1-parameter $z_d=2,\alpha=1$ gives $2.10\%$ rel. RMS, $\chi^2_r=0.61$).
     All four fits yield $z_d \in [1.95, 2.17]$ and $\alpha_{D_T} \in [1.03, 1.11]$, indicating diffusive scaling $z_{\text{asym}} \approx 2$ rather than MD's $1.55 \pm 0.1$, which lies inside the finite-$L^2/D_T$ crossover window stretched by saddle-node waiting times. A 4-seed ensemble check on `diff_u` (`seed in {12345, 1, 2, 3}`, `data/qs_multiseed_check.tsv`) confirms that these finite-$L$ offsets are reproducible across seeds ($z_d = 2.150 \pm 0.040$ [rescaled $\pm 0.051$], $\alpha_{D_T} = 1.116 \pm 0.011$ for $T_2/T_1$; $z_d = 1.972 \pm 0.039$, $\alpha_{D_T} = 1.092 \pm 0.010$ for $T_{95}$, with single-seed $T_{95}$ ranging $1.85\text{--}2.04$ due to conserved $q_x=0/q_y=0$ Eshelby zero modes). Accordingly, we treat $z_{\text{asym}} \approx 2$ as strongly supported rather than proved at $L \le 64$.
   - **(b) Steady-state finite-rate flow exponents $(\beta, \nu, \beta/\nu)$ do NOT converge to 2D MD and contradict the naive $\beta = 1 + z/(d-d_f)$ expectation:** In `diff_u` ($D_T=4, \eta=0$, converged across $L=256$ and $L=512$), diffusive stress lag *lowers* the Herschel–Bulkley exponent from $\beta = 1.425 \pm 0.030$ (`inst_u`, $L=256$, $\chi^2_r=0.37$) to Bingham-linear $\beta = 1.034 \pm 0.022$ ($L\ge 256$ largest-$L$ composite, $\chi^2_r = 1.15$; pure $L=256$: $0.966 \pm 0.023, \chi^2_r=0.33$; pure $L=512$ over $[10^{-3},3\times 10^{-2}]$: $\beta = 1.038 \pm 0.023, \chi^2_r=1.96$), confirmed across $D_T \in \{1, 4, 16\}$ at $L=128$ ($\beta = 0.79\text{--}1.09$). Adding $\eta=0.5$ (`diff_p`) shifts $\beta$ upward to $\beta = 1.566 \pm 0.013$ (rescaled $\pm 0.037$, $L\ge 256$ composite, $\chi^2_r=7.96$; pure $L=256$: $1.576 \pm 0.020, \chi^2_r=5.70$; pure $L=512$: $\beta = 1.545 \pm 0.014, \chi^2_r=2.00$; $L=128$ across $D_T\in\{1,4,16\}$: $\beta = 1.57\text{--}1.68$) with polynomial FSS collapse $\beta = 1.53, \nu = 0.91, \beta/\nu = 1.68$ ($\chi^2_r = 2.91$; sensitivity range $\beta/\nu \in [1.59, 1.84]$ across well-converged FSS fits), still distinct from Clemmer+ (2021)'s 2D MD ($\beta = 1.80\pm 0.10, \nu = 0.72\pm 0.06, \beta/\nu = 2.50$). Likewise, progressive kinetics slows the short-range correlation front $\xi_{\text{excite}}(t)$ to $\sim t^{0.38\text{--}0.40}$ rather than MD's $t^{3/4}$.
   - **(c) Separate $z$ and $d_f$ extracted from the FSR power-spectrum collapse do NOT match 2D MD:** Multiplying `diff_p`'s scaled spectral exponents by its own FSS $\beta/\nu = 1.68$ gives $z_{\text{spec}} = (z\nu/\beta)(\beta/\nu) = 0.97 \pm 0.04$ (`1.17` on archived `seed=12345`; range $0.88\text{--}1.18$ across ensemble fit choices and FSS $\beta/\nu \in [1.59, 1.84]$) and $d_{f,\text{spec}} = (d_f\nu/\beta)(\beta/\nu) = 0.69 \pm 0.02$ (`0.70` on `seed=12345`; range $0.54\text{--}0.84$), both roughly $25\text{--}37\%$ below 2D MD's $z = 1.55 \pm 0.10$ and $d_f = 0.95 \pm 0.05$. Every other model with finite FSS $\nu$ (`diff_u`, `ball_u`, `inst_p`) is lower still ($z_{\text{spec}} = 0.45\text{--}0.72$, $d_{f,\text{spec}} = 0.42\text{--}0.61$). Thus the scaled combinations $(z\nu/\beta, d_f\nu/\beta)$ and ratio $z/d_f$ in `diff_p` lie closer to MD only because $\beta/\nu \approx 1.68$ is $\sim 33\%$ smaller than MD's $2.50$, partially cancelling the smaller individual $z_{\text{spec}}$ and $d_{f,\text{spec}}$.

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

Evaluating the inverse Hankel transform $\mathcal{F}^{-1}[\cos(4\phi_q) e^{-D q^2 t}] = \frac{2\cos(4\phi)}{\pi r^2} H_4(u)$ with $u = r^2/(4 D t)$ and the exact identity (verified to $\le 1.1\times 10^{-15}$ by `verify_propagator.py`)
$$H_4(u) = \frac{1}{4}\int_0^\infty s J_4(s) e^{-s^2/(4u)}\,ds = 1 - \frac{3}{u} + e^{-u}\!\left(\frac{u}{2} + 2 + \frac{3}{u}\right),$$
gives the **exact closed-form real-space shear-stress Green's function** for $r>0$ ($u_T = r^2/(4D_T t)$, $u_L = r^2/(4D_L t)$):
$$G_{\text{diff}}(\mathbf{r}, t) = \frac{\cos(4\phi)}{\pi r^2}\!\left[-\!\left(\frac{u_T}{2}+2+\frac{3}{u_T}\right)e^{-u_T} + \frac{D_T}{D_L}\!\left(\frac{u_L}{2}+2+\frac{3}{u_L}\right)e^{-u_L}\right] - \frac{e^{-u_T}}{8\pi D_T t} - \frac{D_T}{D_L}\frac{e^{-u_L}}{8\pi D_L t}.$$
Notice the critical physical contrast:
- **Compressible ($\nu_2 < 1$, finite $D_L$):** The algebraic $3/u_T$ and $-(D_T/D_L)(3/u_L)$ terms cancel **identically**, leaving purely Gaussian-localized causal propagation $\sim e^{-r^2/(4D_L t)}$ for $r \gg \sqrt{4D_L t}$ and exact Eshelby equilibrium $\frac{1+\nu_2}{2}\frac{\cos 4\phi}{\pi r^2}$ as $t\to\infty$.
- **Incompressible ($\nu_2 \to 1$, $D_L \to \infty$):** The $3/u_L$ term drops out while $3/u_T$ survives, creating an **unphysical instantaneous algebraic pressure tail** $+\frac{12 D_T t \cos(4\phi)}{\pi r^4}$ at arbitrarily large $r$.
- **Discrete lattice implementation:** Using the discrete lattice Laplacian $q_{x,y}^2 = 2 - 2\cos(2\pi m_{x,y}/L)$ preserves $(q_x^2-q_y^2)^2 + 4q_x^2 q_y^2 = (q_x^2+q_y^2)^2$ AND Brillouin-zone smoothness identically, achieving **machine-precision causal locality ($O(10^{-18})$)**, whereas naive continuous-$k$ truncation suffers $O(10^{-5})$ Gibbs-ringing artifacts.

| Point $(x,y)$ at $t=2$, $D_T=1$, $\nu_2=0.70$ | Exact $G_{\text{diff}}$ | Puosi (2014) $\partial_y u_x + \partial_x u_y$ | C++ Discrete-Laplacian FFT | Naive Cont.-$k$ FFT | FFT Incomp ($\nu_2=1$)$^*$ |
|---:|---:|---:|---:|---:|---:|
| $(8, 0)$ | $+9.93851 \times 10^{-4}$ | $+9.93851 \times 10^{-4}$ (ratio `1.000000`) | $+1.09420 \times 10^{-3}$ | $+1.57740 \times 10^{-3}$ | $+1.98100 \times 10^{-3}$ |
| $(16, 0)$ | $+4.02919 \times 10^{-6}$ | $+4.02919 \times 10^{-6}$ (ratio `1.000000`) | $+4.88546 \times 10^{-6}$ | $+1.50552 \times 10^{-4}$ | $+1.18942 \times 10^{-4}$ |
| $(32, 0)$ | $+4.61197 \times 10^{-13}$ | — | $+2.64274 \times 10^{-12}$ | $+3.80279 \times 10^{-5}$ | $+7.32711 \times 10^{-6}$ |
| $(64, 0)$ | $+1.05244 \times 10^{-38}$ | — | **$-4.68917 \times 10^{-18}$** ($O(10^{-18})$) | $+1.11343 \times 10^{-5}$ | $+4.62562 \times 10^{-7}$ |
| $(8, 8)$ | $-1.91193 \times 10^{-4}$ | $-1.91193 \times 10^{-4}$ (ratio `1.000000`) | $-1.81695 \times 10^{-4}$ | $-1.95562 \times 10^{-4}$ | $-4.49498 \times 10^{-4}$ |
| $(32, 32)$ | $-1.98575 \times 10^{-20}$ | — | **$-7.00129 \times 10^{-19}$** ($O(10^{-18})$) | $-1.84765 \times 10^{-8}$ | $-1.81161 \times 10^{-6}$ |

*$^*$Rightmost column shows the discrete-Laplacian FFT at $\nu_2=1$; the continuum exact incompressible values from `verify_propagator.py` are $+1.84779\times 10^{-3}, +1.16569\times 10^{-4}, +7.28554\times 10^{-6}, +4.55346\times 10^{-7}, -4.66274\times 10^{-4}, -1.82138\times 10^{-6}$. C++ FFT values at $(64,0)$ and $(32,32)$ are $O(10^{-18})$ floating-point machine noise (Python NumPy FFT gives $+2.78\times 10^{-17}$ and $-1.64\times 10^{-18}$).*

### 2.3 Controlled Four-Propagator Family & Two-Kinetics Coupling

To isolate the physical mechanism of stress redistribution at fixed equilibrium Eshelby strength ($\nu_2 = 0.70$, matching Puosi et al. 2014's 2D LJ glass, $\alpha_\nu = (1+\nu_2)/2 = 0.85$), we implement four propagators in the exact same Picard EPM ($\mu = \tau_p = \tau_{\text{on}} = \tau_{\text{off}} = 1$, $\sigma_Y = 1$, $\dot{\gamma}_i^{\text{pl}} = n_i \sigma_i/\tau_p$, $n_i: 0\to 1$ at rate $\lambda(\sigma_i-\sigma_Y) = (\sigma_i-\sigma_Y)^\eta$ for $\sigma_i>\sigma_Y$, $1\to 0$ at rate $1/\tau_{\text{off}}$):
1. **`inst`** ($D_T = \infty$): $\tilde{h}_T \equiv \tilde{h}_L \equiv 0$, standard instantaneous Eshelby EPM (Picard 2005; Ferrero & Jagla 2019).
2. **`kv`** (massless Kelvin–Voigt, $\rho=0$, $\nabla\cdot(\boldsymbol{\sigma}^{\text{el}} + 2\eta\dot{\boldsymbol{\epsilon}}^{\text{dev}})=0$): dividing by $q^2$ in Fourier space yields strictly **$q$-independent** decay rates $\omega_T = 1/\tau_{\text{KV}}$, $\omega_L = \frac{2}{1-\nu_2}/\tau_{\text{KV}}$ ($\tau_{\text{KV}} = \eta/\mu = 1$). Throughout FSR measurements, `kv` reports purely the **elastic** shear stress $\sigma^{\text{el}}$ (omitting the macroscopic $+\eta\dot{\gamma}_{\text{ext}}$ Kelvin–Voigt viscous contribution).
3. **`ball`** (critically-damped ballistic waves, $\zeta=1$, finite sound speeds $c_T = 2, c_L = \sqrt{\frac{2}{1-\nu_2}} c_T$): $\ddot{\tilde{s}}_m + 2 c_m q \dot{\tilde{s}}_m + c_m^2 q^2 \tilde{s}_m = c_m^2 q^2 \mu W_m \tilde{\gamma}^{\text{pl}}$, preserving exact $1/q^2$ cancellation at $O(q^2)$ and pure ballistic scaling $\omega \propto q$ without underdamped wave ringing.
4. **`diff`** (compressible overdamped diffusive Navier–Cauchy): $\omega_T(\mathbf{q}) = D_T q^2$, $\omega_L(\mathbf{q}) = D_L q^2$, integrated unconditionally stably via exact exponential updates (`epm_dynamic.cpp`).

In QS avalanches, we prove exact termination when $n_i=0$ everywhere, no equilibrium site is unstable, and the strict Fourier $L^1$ lag bound $H_1(t) = \sum_{\mathbf{q}\neq 0} m_{\mathbf{q}}(|\tilde{h}_T|+|\tilde{h}_L|) < \min_i(\sigma_{Y,i} - \sigma_i^{\text{eq}})$. During quiescent diffusion ($n_i=0, \sigma_i<\sigma_{Y,i}$ everywhere), we advance via exact Lipschitz-bounded jumps $\Delta t_{\text{jump}} = 0.8\,\min_i(\sigma_{Y,i}-\sigma_i)/\dot{H}_1(t)$ (mathematically guaranteeing zero missed threshold crossings), switching to exact Gillespie KMC once $H_1$ falls below $10^{-2}\min(\min_i|\sigma_i^{\text{eq}}-\sigma_{Y,i}|)$.

---

## 3. Quasistatic Avalanche Scaling & Two-Timescale Diffusive Crossover

All 36 rows of `data/qs_summary.tsv` are regenerated deterministically from the committed `epm_dynamic.cpp` via `run_qs_sweep.py` using uniform settings `--nu2 0.70 --dt 0.2 --warm_strain 12.0 --seed 12345` (and `--tau_kv 1.0`, `--cT 2.0`, `--DT` as listed).

### 3.1 Limiting-Case Recovery: Instantaneous EPM ($L = 32\text{--}512$)

Our instantaneous EPM (`inst_u`, `inst_p`, $\nu_2=0.70$, $\Delta t=0.2$, `seed=12345`) reproduces Ferrero & Jagla (Soft Matter 2019) and Richard et al. (PRE 2023) across five system sizes $L = 32, 64, 128, 256, 512$:

| Model | $L$ | $N_{\text{aval}}$ | $\langle\sigma\rangle$ | $\langle x_{\min}\rangle$ | $S_2/S_1$ | $T_2/T_1$ | $T_{95}$ | $T_{\text{act},2}/T_{\text{act},1}$ | $\langle T\rangle_{S\in[4,12]}$ | $\tau$ | $z/d_f$ ($\langle T\rangle_S$) | $1/\delta$ ($\langle S\rangle_T$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `inst_u` | 32 | 12000 | 0.7304 | $5.34\times 10^{-3}$ | $23.3\pm 0.4$ | $14.2\pm 0.2$ | $19.4\pm 0.3$ | 12.5 | $8.3\pm 0.1$ | 1.29 | 0.72 | 0.69 |
| `inst_u` | 64 | 8000 | 0.7378 | $1.97\times 10^{-3}$ | $45.1\pm 1.5$ | $19.6\pm 0.4$ | $25.2\pm 0.5$ | 17.9 | $8.3\pm 0.1$ | 1.21 | 0.68 | 0.68 |
| `inst_u` | 128 | 6000 | 0.7432 | $6.93\times 10^{-4}$ | $78.5\pm 3.1$ | $24.2\pm 0.6$ | $31.3\pm 1.0$ | 23.0 | $8.5\pm 0.1$ | 1.24 | 0.65 | 0.65 |
| `inst_u` | 256 | 3000 | 0.7415 | $2.67\times 10^{-4}$ | $170.7\pm 18.2$ | $33.9\pm 1.3$ | $38.5\pm 1.8$ | 32.8 | $8.3\pm 0.2$ | 1.31 | 0.64 | 0.64 |
| `inst_u` | 512 | 1000 | 0.7420 | $1.02\times 10^{-4}$ | $298.2\pm 43.0$ | $49.3\pm 3.8$ | $50.4\pm 4.8$ | 49.0 | $8.9\pm 0.3$ | 1.34 | 0.63 | 0.62 |
| `inst_p` | 32 | 12000 | 0.7341 | $5.24\times 10^{-3}$ | $22.8\pm 0.5$ | $137.1\pm 8.4$ | $136.4\pm 2.9$ | 24.3 | $58.9\pm 1.3$ | 1.30 | 0.67 | 1.24 |
| `inst_p` | 64 | 8000 | 0.7416 | $1.90\times 10^{-3}$ | $42.7\pm 1.4$ | $221.9\pm 11.3$ | $217.2\pm 4.5$ | 40.7 | $79.3\pm 2.8$ | 1.23 | 0.54 | 1.21 |
| `inst_p` | 128 | 6000 | 0.7472 | $6.55\times 10^{-4}$ | $70.2\pm 2.6$ | $607\pm 214^*$ | $331.2\pm 8.8$ | 65.7 | $106.2\pm 5.2$ | 1.25 | 0.52 | 1.20 |
| `inst_p` | 256 | 3000 | 0.7458 | $2.51\times 10^{-4}$ | $136.6\pm 9.5$ | $616.4\pm 58.6$ | $523.7\pm 17.5$ | 117.9 | $143.9\pm 12.7$ | 1.29 | 0.49 | 1.18 |
| `inst_p` | 512 | 1000 | 0.7409 | $8.62\times 10^{-5}$ | $231.1\pm 24.5$ | $2225\pm 1206^*$ | $777.1\pm 63.5$ | 187.9 | $290.9\pm 117.8$ | 1.29 | 0.46 | 1.21 |

- **`inst_u` fits ($L=32\text{--}512$):** $d_f(S_2/S_1) = 0.927 \pm 0.026$ (unweighted; $0.907 \pm 0.025$ weighted), $d_f(S_3/S_2) = 0.981 \pm 0.059$, $\nu_T(\langle T\rangle_{[4,12]}) = 0.016 \pm 0.008$ (essentially $L$-independent), $z/d_f \to 0.63$, $z(T_2/T_1) = 0.415 \pm 0.022$, $\langle x_{\min}\rangle \sim L^{-1.430 \pm 0.015}$, $P(x)\sim x^\theta$ with $\theta = 0.65\text{--}0.72$ (matching Ferrero & Jagla 2019: $\tau\approx 1.33, \theta\approx 0.6\text{--}0.75$).
- **`inst_p` fits ($L=32\text{--}512$):** $d_f(S_2/S_1) = 0.837 \pm 0.019$ (weighted $0.838 \pm 0.023$), $d_f(S_3/S_2) = 0.854 \pm 0.038$, $\nu_T(\langle T\rangle_{[4,12]}) = 0.433 \pm 0.017$ (comparable to Ferrero & Jagla 2019's $0.32$), $z/d_f$ drops to $0.46$, while conditioning on $T$ splits dramatically ($1/\delta \approx 1.18\text{--}1.24$). *$^*$Remark (analytical tail diagnosis):* Because saddle-node waiting times scale as $\Delta t_w \sim (\Delta\sigma_+)^{-1/2}$ with finite overshoot density $p(0^+)>0$, single-step waits have a power-law tail $P(\Delta t_w) \sim (\Delta t_w)^{-3}$ whose second moment $\langle T^2\rangle$ diverges logarithmically—explaining the large variance of $T_2/T_1$ in progressive models and motivating finite-variance quantile scales ($T_{90}, T_{95}$) alongside $T_2/T_1$ below.

### 3.2 $L$–$D_T$ Crossover in Compressible Diffusive EPM ($z_d \approx 2$)

Varying $D_T \in \{64, 16, 4, 1, 0.25\}$ across $L \in \{32, 64\}$ spans 2.5 decades in the dimensionless diffusion time $L^2/D_T \in [16, 4096]$ (uniform `--seed 12345`, `--nu2 0.70`, `--dt 0.2`, default `--warm_strain 12.0`):

| $L$ | $D_T$ | $L^2/D_T$ | `diff_u` $S_2/S_1$ | `diff_u` $T_2/T_1$ | `diff_u` $T_{95}$ | `diff_u` $1/\delta$ | `diff_p` $S_2/S_1$ | `diff_p` $T_2/T_1$ | `diff_p` $T_{95}$ | `diff_p` $\langle T\rangle_{[4,12]}$ | `diff_p` $1/\delta$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | 64 | 16 | $23.8\pm 0.6$ | $15.0\pm 0.3$ | $21.0\pm 0.4$ | 0.72 | $24.1\pm 0.6$ | $150.8\pm 9.6$ | $138.3\pm 3.5$ | $62.6\pm 1.9$ | 1.23 |
| 32 | 16 | 64 | $24.0\pm 0.5$ | $18.7\pm 0.3$ | $25.6\pm 0.5$ | 0.75 | $22.7\pm 0.5$ | $157.0\pm 12.8$ | $142.6\pm 3.3$ | $63.7\pm 2.4$ | 1.23 |
| 64 | 64 | 64 | $46.3\pm 1.9$ | $22.8\pm 0.5$ | $29.4\pm 0.8$ | 0.70 | $41.2\pm 1.3$ | $214.7\pm 16.8$ | $220.2\pm 5.6$ | $79.5\pm 3.8$ | 1.19 |
| 32 | 4 | 256 | $22.8\pm 0.5$ | $33.7\pm 0.6$ | $43.3\pm 0.8$ | 0.95 | $21.1\pm 0.5$ | $163.2\pm 9.5$ | $167.6\pm 3.5$ | $73.7\pm 2.2$ | 1.29 |
| 64 | 16 | 256 | $39.7\pm 1.4$ | $35.3\pm 0.7$ | $44.6\pm 0.9$ | 0.86 | $40.9\pm 1.7$ | $303.2\pm 25.3$ | $242.6\pm 6.9$ | $95.4\pm 5.2$ | 1.25 |
| 32 | 1 | **1024** | $20.0\pm 0.5$ | **$105.3\pm 2.2$** | **$125.9\pm 2.8$** | **1.38** | $20.0\pm 0.5$ | $236.6\pm 11.7$ | $268.2\pm 5.2$ | $113.1\pm 2.4$ | 1.43 |
| 64 | 4 | **1024** | $38.0\pm 1.2$ | **$109.9\pm 2.3$** | **$121.9\pm 3.0$** | **1.27** | $40.7\pm 1.4$ | $313.0\pm 11.6$ | $338.5\pm 9.9$ | $118.6\pm 3.4$ | 1.34 |
| 32 | 0.25 | **4096** | $18.3\pm 0.4$ | **$413.0\pm 7.5$** | **$491.1\pm 7.8$** | **1.78** | $18.2\pm 0.4$ | $570.2\pm 13.6$ | $680.3\pm 16.8$ | $280.9\pm 6.0$ | **1.69** |
| 64 | 1 | **4096** | $36.8\pm 1.3$ | **$425.4\pm 12.0$** | **$444.4\pm 11.2$** | **1.66** | $35.7\pm 1.2$ | $683.1\pm 51.9$ | $723.1\pm 16.6$ | $230.8\pm 7.1$ | **1.57** |

With uniform seeding, `S2/S1` varies smoothly and monotonically with $D_T$ at both $L=32$ (`23.8 -> 18.3`) and $L=64$ (`46.3 -> 36.8`), and `diff_u` durations collapse closely along diagonals of constant $L^2/D_T$ ($(32,1)$ vs $(64,4)$ at $L^2/D_T=1024$: $T_2/T_1 = 105.3$ vs $109.9$, $T_{95} = 125.9$ vs $121.9$; $(32,0.25)$ vs $(64,1)$ at $L^2/D_T=4096$: $T_2/T_1 = 413.0$ vs $425.4$, $T_{95} = 491.1$ vs $444.4$). Fitting the additive two-timescale crossover ansatz $T(L, D_T) = T^{\text{inst}}(L) + c_D L^{z_d} / D_T^{\alpha_{D_T}}$ via weighted nonlinear least squares (`analyze_all.py`, quadrature weights $\sigma_i = \sqrt{\sigma_{T,i}^2 + \sigma_{T^{\text{inst}}(L_i)}^2}$ using the independently measured $T^{\text{inst}}(L)$):

| Series & Metric | 1-param diffusive ($z_d=2, \alpha_{D_T}=1$) | 3-param free fit ($z_d$, $\alpha_{D_T}$; raw SE [$\sqrt{\max(1,\chi^2_r)}$-rescaled SE]) |
|---|---|---|
| `diff_u` ($\eta=0$), $T_2/T_1$ (9 pts) | $c_D = 0.0872 \pm 0.0009$ [$\pm 0.0042$], rel. RMS $9.51\%$, $\chi^2_r=19.46$ | **$z_d = 2.168 \pm 0.040$ [$\pm 0.077$]**, **$\alpha_{D_T} = 1.105 \pm 0.010$ [$\pm 0.019$]** (rel. RMS $3.64\%$, $\chi^2_r=3.79$) |
| `diff_u` ($\eta=0$), $T_{95}$ (9 pts) | $c_D = 0.1027 \pm 0.0011$ [$\pm 0.0041$], rel. RMS $7.37\%$, $\chi^2_r=13.55$ | **$z_d = 1.966 \pm 0.040$ [$\pm 0.044$]**, **$\alpha_{D_T} = 1.075 \pm 0.010$ [$\pm 0.011$]** (rel. RMS $2.10\%$, $\chi^2_r=1.19$) |
| `diff_u` ($\eta=0$), $T_{90}$ (9 pts) | $c_D = 0.0707 \pm 0.0009$ [$\pm 0.0030$], rel. RMS $8.51\%$, $\chi^2_r=12.16$ | $z_d = 1.906 \pm 0.043$ [$\pm 0.043$], $\alpha_{D_T} = 1.077 \pm 0.012$ [$\pm 0.012$] (rel. RMS $2.20\%$, $\chi^2_r=0.82$) |
| `diff_p` ($\eta=0.5$), $T_2/T_1$ (9 pts) | $c_D = 0.1051 \pm 0.0035$ [$\pm 0.0035$], rel. RMS $7.88\%$, $\chi^2_r=0.96$ | **$z_d = 2.133 \pm 0.249$ [$\pm 0.273$]**, **$\alpha_{D_T} = 1.052 \pm 0.077$ [$\pm 0.084$]** (rel. RMS $7.97\%$, $\chi^2_r=1.20$) |
| `diff_p` ($\eta=0.5$), $T_{95}$ (9 pts) | $c_D = 0.1273 \pm 0.0025$ [$\pm 0.0025$], rel. RMS **$2.10\%$**, $\chi^2_r=0.61$ | **$z_d = 1.954 \pm 0.074$ [$\pm 0.074$]**, **$\alpha_{D_T} = 1.033 \pm 0.029$ [$\pm 0.029$]** (rel. RMS **$0.84\%$**, $\chi^2_r=0.10$) |
| `diff_p` ($\eta=0.5$), $T_{90}$ (9 pts) | $c_D = 0.0901 \pm 0.0017$ [$\pm 0.0029$], rel. RMS $4.05\%$, $\chi^2_r=2.83$ | $z_d = 1.771 \pm 0.071$ [$\pm 0.071$], $\alpha_{D_T} = 1.005 \pm 0.025$ [$\pm 0.025$] (rel. RMS $2.06\%$, $\chi^2_r=0.77$) |

*(Fitting with raw $\sigma_{T,i}$ alone, without $\sigma_{T^{\text{inst}}}$, gives nearly identical exponents: `diff_u` $T_2/T_1$: $z_d = 2.160, \alpha = 1.106$; `diff_u` $T_{95}$: $z_d = 1.960, \alpha = 1.075$; `diff_p` $T_2/T_1$: $z_d = 2.107, \alpha = 1.056$; `diff_p` $T_{95}$: $z_d = 1.954, \alpha = 1.035$.)*

**Conserved $q_x=0/q_y=0$ Eshelby zero modes and 4-seed crossover check:**
Because $\tilde{G}^{\text{eq}}(q_x, 0) = \tilde{G}^{\text{eq}}(0, q_y) = 0$ identically in 2D simple shear, the $2L-2$ row- and column-mean stress components initialized by `sigma_eq[i] = (rng.uniform() - 0.5) * 0.5` in `epm_dynamic.cpp:init_state()` are strictly conserved quenched modes of typical amplitude $\sim 0.5/\sqrt{12L}$. Running three additional full independent `diff_u` + `inst_u` sweeps at $L \in \{32, 64\}$ (`seed in {1, 2, 3}`, `run_multiseed_check.py`, `data/qs_multiseed_check.tsv`) alongside `seed=12345` confirms both the seed-to-seed variance of individual rows (e.g., at $L=32, D_T=4$, $S_2/S_1$ spans $22.8\text{--}28.9$ across seeds) and the robustness of the additive fit exponents across all four seeds:
- `diff_u` $T_2/T_1$: individual seeds give $z_d = 2.136, 2.096, 2.118, 2.168$ (mean $2.129 \pm 0.030$ SD), $\alpha_{D_T} = 1.106 \pm 0.008$; fitting the 4-seed ensemble-averaged durations yields $z_d = 2.150 \pm 0.040$ [rescaled $\pm 0.051$], $\alpha_{D_T} = 1.116 \pm 0.011$ [$\pm 0.014$] (rel. RMS $2.79\%, \chi^2_r = 1.65$; 1-param $(2,1)$ rel. RMS $9.43\%, \chi^2_r = 18.27$).
- `diff_u` $T_{95}$: individual seeds give $z_d = 2.042, 2.012, 1.847, 1.966$ (mean $1.967 \pm 0.086$ SD), $\alpha_{D_T} = 1.084 \pm 0.008$; the 4-seed ensemble-mean fit yields $z_d = 1.972 \pm 0.039$, $\alpha_{D_T} = 1.092 \pm 0.010$ (rel. RMS $1.84\%, \chi^2_r = 0.92$; 1-param $(2,1)$ rel. RMS $7.99\%, \chi^2_r = 14.79$).

Thus, while seed-dependent zero modes explain the large discrepancies in mixed-seed tables (and cause a $\sim 0.2$ single-seed range in $z_d(T_{95})$ at $L=32,64$), the slight excess $\alpha_{D_T} \approx 1.09\text{--}1.12 > 1$ and the separation $z_d(T_2/T_1) \approx 2.15$ vs $z_d(T_{95}) \approx 1.97$ in `diff_u` are genuine finite-$L$ features at $L \in \{32, 64\}$ (accompanied by weak $D_T$-suppression of $S_2/S_1$). Together with `diff_p` ($z_d = 2.13 \pm 0.27$ for $T_2/T_1$ and $1.95 \pm 0.07$ for $T_{95}$, 1-param $\chi^2_r = 0.61\text{--}0.96$), the $L\in\{32,64\}$ sweep strongly supports diffusive scaling $z_{\text{asym}} \approx 2$ (well above 2D MD's $1.55 \pm 0.1$) rather than establishing $z_{\text{asym}} = 2$ as an exact identity at these lattice sizes.

**Physical interpretation of the MD–EPM dynamical exponent discrepancy:**
In 2D overdamped MD (Clemmer+ 2021; Richard+ 2023), $\mu \approx 16, \rho_m = 1.4, \gamma_d = \Gamma_{\text{MD}}/2 = 2 \implies D_T \approx 5.7\,a_0^2/t_0$; coarsening to STZ units ($a_{\text{STZ}} \approx 4\text{--}5\,a_0$, $\tau_{\text{STZ}} \approx 6\,t_0$) gives dimensionless diffusivity $\chi = D_T\tau_{\text{STZ}}/a_{\text{STZ}}^2 \approx 1.7\text{--}2.5$ and effective EPM sizes $L_{\text{eff}} = L_{\text{MD}}/a_{\text{STZ}} \approx 15\text{--}160$, i.e., $L_{\text{eff}}^2/\chi \sim 10^2\text{--}10^4$. Because $T_{\text{cut}}(L, D_T) \approx T_{\text{cut}}^{\text{inst}}(L) + c_D L^2/D_T$ defines a crossover length $\ell_{\text{diff}}(D_T) \sim [D_T T_{\text{cut}}^{\text{inst}}(\ell_{\text{diff}})/c_D]^{1/2}$, single-power-law fits over the finite window $L^2/D_T \ge 256$ yield apparent exponents $z_{\text{eff}} = 1.84 \pm 0.11$ (`diff_u` $T_2/T_1$), $1.66 \pm 0.15$ (`diff_u` $T_{95}$), $1.16 \pm 0.37$ (`diff_p` $T_2/T_1$), and $1.26 \pm 0.22$ (`diff_p` $T_{95}$)—bracketing MD's $1.55 \pm 0.1$, with saddle-node waiting times ($T^{\text{inst,prog}} \sim 10\,T^{\text{inst,unif}}$) stretching the crossover over an extra decade in $L^2/D_T$.

### 3.3 Spatiotemporal Correlations ($\xi_{\text{excite}}, \xi_{\text{marginal}}, w$) & Normalized Activity Shapes

Measuring the two-point two-time plastic activity correlation $C(x, y, \Delta t)$ and normalized avalanche profiles $\langle A(t/T)\rangle/\langle A\rangle$ directly following Richard et al. (PRE 107, 034902, 2023) (`data/qs_corr_prof.tsv`):

| Model | $L$ | $\xi_{\text{excite}}(\Delta t)$ | $\xi_{\text{marginal}}(\Delta t)$ | Width $w(\Delta t)$ | Activity shape `mid/early` ($w_0, w_1$) | Profile class |
|---|---:|---|---|---|---|---|
| **2D Overdamped MD (Richard+ 2023)** | 320 | $t^{3/4}$ | $t^{1/2}$ | $t^{1/10}$ | $< 1$ (dipped, intermittent) | Dipped / asymmetric |
| `inst_u` ($\eta=0$) | 128, 256 | $t^{0.88\text{--}0.91}$ (ballistic) | $t^{0.18}$ ($L=128$)$^*$ | $t^{0.08\text{--}0.11}$ | **`1.41–1.66`** | Symmetric dome $[u(1-u)]^{\delta-1}$ |
| `kv_u` ($\tau_{\text{KV}}=1, \eta=0$) | 64 | $t^{0.61}$ | $t^{0.22}$ | $t^{0.01}$ | **`1.44–1.51`** | Symmetric dome (same as `inst_u`) |
| `ball_u` ($c_T=2, \eta=0$) | 64 | $t^{0.70}$ | $t^{0.39}$ | — | `0.72–1.04` | Flat / transitional |
| `diff_u` ($D_T=4, \eta=0$) | 64 | $t^{0.81}$ | $t^{0.35}$ | — | **`0.26–0.37`** | **Deeply dipped / intermittent!** |
| `inst_p` ($\eta=0.5$) | 128, 256 | $t^{0.38\text{--}0.40}$ | $t^{0.18\text{--}0.19}$ | $t^{-0.04\text{--}0.10}$ | **`0.33–0.55`** | Dipped / intermittent |
| `diff_p` ($D_T=4, \eta=0.5$) | 64 | $t^{0.39}$ | $t^{0.28}$ | — | **`0.37–0.45`** | Dipped / intermittent |

*$^*$At $L=256$ (`seed=12345`), the first zero crossing of $C_{\text{axis},t_0}$ for `inst_u` yields noisy exponent $0.00$ due to smaller sample count ($N=3000$), whereas $L=128$ ($N=6000$) gives $t^{0.18}$.*

**Key mechanistic finding:** Contrary to the interpretation in Richard et al. (2023) that dipped/intermittent avalanche activity profiles arise solely from saddle-node waiting times, **`diff_u` ($\eta=0$, zero saddle-node delay!) produces an even stronger midpoint dip (`mid/early = 0.26–0.37`)**, because diffusive elastic stress propagation creates long quiescent transport gaps between localized sub-clusters. Meanwhile, progressive saddle-node rates ($\eta=0.5$) slow $\xi_{\text{excite}}(t)$ from $\sim t^{0.8\text{--}0.9}$ down to $\sim t^{0.38\text{--}0.40}$ (slower than MD's $t^{3/4}$).

---

## 4. Finite-Strain-Rate (FSR) Steady Rheology, FSS Collapses, and Temporal Power Spectra $S_A(\omega)$

We analyze steady shear at constant $\dot{\gamma} \in [10^{-4}, 10^{-1}]$ across $L = 32, 64, 128, 256$ (plus $L=512$ convergence checks for `diff_u`, `diff_p`, archived in `data/fsr_flowcurves.tsv`) after 20 strain of pre-shear plus target-rate equilibration. All Herschel–Bulkley (HB), finite-size scaling (FSS), stress-fluctuation ($\phi$), quiescence ($x$), and power-spectrum collapse fits are performed directly by `analyze_all.py`:
- **Herschel–Bulkley fits:** weighted nonlinear least squares (`scipy.optimize.curve_fit`, raw block-averaged `se_sig`, `absolute_sigma=True`) of $\sigma(\dot{\gamma}) = \sigma_c + A\dot{\gamma}^{1/\beta}$ over $\dot{\gamma} \in [3\times 10^{-4}, 3\times 10^{-2}]$ on the largest-$L$ ($L \ge 256$) composite curve (using $L=512$ where available at $10^{-3}\text{--}3\times 10^{-2}$ and $L=256$ at $3\times 10^{-4}$). Both raw SEs and $\sqrt{\max(1, \chi^2_r)}$-rescaled SEs are reported below.
- **Finite-size scaling (FSS) collapse:** weighted fit of $\sigma(\dot{\gamma}, L) = \sigma_c + L^{-1/\nu}\sum_{k=0}^4 c_k (\dot{\gamma}^{1/\beta} L^{1/\nu})^k$ over $L \ge 64$, $\dot{\gamma} \le 3\times 10^{-2}$ (`L-BFGS-B` on $(\sigma_c, \beta, \nu) \in [0.70,0.82]\times[0.5,3.0]\times[0.3,2.0]$ with linear least squares for $\{c_k\}$).
- **Fluctuations ($\phi$) & quiescence ($x$):** $\phi$ is the mean $\pm$ SE of $-\partial\ln(\text{std}\,\sigma)/\partial\ln L$ across $\dot{\gamma}\in\{10^{-3}, 3\times 10^{-3}, 10^{-2}\}$; $x$ is obtained by pairwise log-log collapse of $\text{rms}(A)$ vs $\dot{\gamma} L^x$ (and cross-checked by the burst-variance model $\text{rms}(A)/\langle A\rangle = \sqrt{1 + c/(\dot{\gamma} L^x)}$, giving $x_{\text{var}} = 1.76\text{--}2.08$).
- **Temporal power spectra $S_A(\omega)$:** regenerated deterministically at $L=256$ across all 6 families via `run_fsr_spectra.py` (`--nu2 0.70 --dt 0.2 --spec_dt 0.4`, 4-segment 50%-overlap Welch–Hamming windows, log-binned at 8 bins/decade) for both the primary `seed=12345` archive (`data/power_spectra.tsv`) and multi-seed ensembles (`data/power_spectra_multiseed.tsv`: 7 additional seeds `1..7` for `diff_p` forming an 8-seed ensemble; 3 additional seeds `1..3` for each of the other 5 families forming 4-seed ensembles). Normalized spectra $P(\omega) = S_A(\omega)/(L^2\dot{\gamma})$ at baseline $\dot{\gamma} \in [3\times 10^{-4}, 10^{-2}]$ and $\omega \le 0.65$ (below the single-event microscopic relaxation floor at $\omega \sim 1/\tau_{\text{off}} = 1$) are collapsed via $P(\omega)\dot{\gamma}^{d_f\nu/\beta} = \mathcal{H}(\omega\dot{\gamma}^{-z\nu/\beta})$ by minimizing pairwise log-log interpolation RMS error (`rms_log`), with seed uncertainties quantified via per-seed spread and leave-one-seed-out jackknife SEs on ensemble-averaged PSDs, and fit-choice sensitivity mapped across $\omega_{\max} \in \{0.30, 0.45, 0.65, 1.0, 1.5, 2.0\}$ and $\dot{\gamma}_{\max} \in \{3\times 10^{-3}, 10^{-2}, 3\times 10^{-2}\}$ (Section 4.3).

### 4.1 Master Comparison Table Across All 6 Models vs 2D Overdamped MD

Table 4.1 reports the multi-seed ensemble-averaged $S_A(\omega)$ collapse parameters (baseline $\omega \le 0.65, \dot{\gamma} \le 10^{-2}$, with leave-one-seed-out jackknife SEs and full fit-choice span over $\omega_{\max}\in[0.3,2.0], \dot{\gamma}_{\max}\in[3\times 10^{-3},3\times 10^{-2}]$); single-seed `seed=12345` values and separate $(z, d_f)$ comparisons are detailed in Section 4.3.

| Model | $\sigma_c$ ($L\ge 256$) | $\beta_{\text{HB}}$ ($3\times 10^{-4}\text{--}3\times 10^{-2}$; raw [resc.] SE, $\chi^2_r$) | FSS $\beta$, $\nu$, $\beta/\nu$ ($\chi^2_r$, $L\ge 64$) | $\phi$ ($\text{std}\,\sigma$) | $x$ (rms $A$) | Multi-seed $S_A(\omega)$ ($n_s$): $z\nu/\beta$, $d_f\nu/\beta \Rightarrow z/d_f$ $\pm$ jk SE [fit span] (`rms`) | High-$\omega$ slope | Low-$\omega$ $\eta_S$ |
|---|---:|---:|---|---:|---:|---|---:|---:|
| **2D MD (Clemmer+ 2021)** | 1.1897 | **$1.80\pm 0.10$** | $\beta=1.8, \nu=0.72, \beta/\nu=2.50$ | $1.00\pm 0.10$ | $2.00\pm 0.04$ | $0.62, 0.38 \Rightarrow$ **`1.63`** ($z=1.55, d_f=0.95$) | **`-0.61 ± 0.05`** | $+0.85\pm 0.10$ |
| `inst_u` ($\eta=0$) | 0.7453 | $1.425\pm 0.030$ [0.030] (0.37) | — ($\nu\to 2.0$) | $1.16\pm 0.01$ | 1.99 | (4) $0.468, 0.751 \Rightarrow$ **`0.62 ± 0.03`** `[0.58–0.72]` (0.15) | **`-1.42 ± 0.45`** | $+1.27\pm 0.19$ |
| `kv_u` ($\tau_{\text{KV}}=1, \eta=0$) | 0.7794 | $2.809\pm 0.129^*$ [0.306] (5.63) | — ($\nu\to 2.0$) | $1.13\pm 0.04$ | 1.99 | (4) $0.484, 0.711 \Rightarrow$ **`0.68 ± 0.05`** `[0.65–1.00]` (0.16) | **`-1.56 ± 0.10`** | $+1.30\pm 0.32$ |
| `ball_u` ($c_T=2, \eta=0$) | 0.7810 | $1.211\pm 0.057$ [0.168] (8.52) | $1.12, 1.09, 1.03$ (9.63) | $1.11\pm 0.03$ | 1.98 | (4) $0.532, 0.530 \Rightarrow$ **`1.00 ± 0.09`** `[0.96–1.62]` (0.21) | **`-1.23 ± 0.07`** | $+1.08\pm 0.31$ |
| `inst_p` ($\eta=0.5$) | 0.7503 | $1.648\pm 0.015$ [0.035] (5.32) | $1.54, 1.90, 0.81$ (5.52) | $1.11\pm 0.02$ | 1.95 | (4) $0.558, 0.515 \Rightarrow$ **`1.08 ± 0.03`** `[0.97–1.46]` (0.14) | **`-0.94 ± 0.19`** | $+0.96\pm 0.15$ |
| `diff_u` ($D_T=4, \eta=0$) | 0.7584 | **$1.034\pm 0.022$** [0.023] (1.15) | $0.96, 0.75, 1.28$ (6.30) | $1.08\pm 0.02$ | 1.97 | (4) $0.566, 0.476 \Rightarrow$ **`1.19 ± 0.04`** `[0.99–1.53]` (0.20) | **`-1.26 ± 0.13`** | $+1.04\pm 0.33$ |
| **`diff_p` ($D_T=4, \eta=0.5$)** | 0.7603 | **$1.566\pm 0.013$** [0.037] (7.96) | **$1.53, 0.91, 1.68$** (2.91) | **$1.02\pm 0.03$** | **1.94** | (8) **$0.581, 0.409 \Rightarrow$ `1.42 ± 0.06`** `[1.21–1.88]` (0.14) | **`-0.83 ± 0.04`** | **$+1.21\pm 0.41$** |

*$^*$In `kv_u`, our FSR observable reports purely the elastic shear stress $\sigma^{\text{el}}$ (omitting the macroscopic Kelvin–Voigt viscous contribution $+\eta\dot{\gamma}_{\text{ext}}$): local transient elastic back-stress raises $\sigma_c^{\text{el}}$ to $0.779$ while high-rate $\sigma^{\text{el}}(0.1) \approx 0.807$ stays pinned near `inst_u`'s $0.815$, producing a strong finite-rate elastic flattening crossover ($\beta=2.81$) across $\dot{\gamma}\sim \tau_{\text{KV}}^{-1}$. In the FSS column, `inst_u` and `kv_u` are marked `—` because `nu_fss` hits the optimization upper bound `2.0` in `data/fsr_summary.tsv`. Single-seed (`seed=12345`) collapses from `data/power_spectra.tsv` are: `inst_u` $0.56$, `kv_u` $0.79$, `ball_u` $0.91$, `inst_p` $1.04$, `diff_u` $1.18$, `diff_p` $1.69$ (`z\nu/\beta=0.700, d_f\nu/\beta=0.415`).*

### 4.2 Why Diffusive Propagation Lowers $\beta$ & $D_T$-Dependence of FSR Rheology

A striking finding of our FSR sweeps is that **finite-time diffusive stress propagation (`diff_u`) yields Bingham-linear $\beta = 1.034 \pm 0.022$ on the $L \ge 256$ composite curve ($\chi^2_r = 1.15$; pure $L=256$: $\beta = 0.966 \pm 0.023, \chi^2_r = 0.33$; pure $L=512$ over $[10^{-3}, 3\times 10^{-2}]$: $\beta = 1.038 \pm 0.023, \chi^2_r = 1.96$)**—*smaller* than `inst_u` ($\beta = 1.425\pm 0.030$), contrary to the naive scaling conjecture $\beta = 1 + z/(d - d_f)$ (Lin & Wyart 2018), which would predict $\beta \approx 3$ for $z=2$. Adding progressive saddle-node kinetics ($\eta=0.5$) shifts $\beta$ upward by $\Delta\beta \approx +0.53$ to $\beta = 1.566 \pm 0.013$ (rescaled $\pm 0.037$, `diff_p` $L\ge 256$ composite, $\chi^2_r = 7.96$; pure $L=256$: $1.576 \pm 0.020, \chi^2_r = 5.70$; pure $L=512$: $1.545 \pm 0.014, \chi^2_r=2.00$), consistent with the $+\eta$ shift mechanism of Ferrero & Jagla (2019), but leaving both $\beta \approx 1.55\text{--}1.58$ and $\beta/\nu = 1.68$ significantly below Clemmer+ (2021)'s 2D MD ($\beta = 1.80\pm 0.10, \beta/\nu = 2.50$).

To test whether this $\beta$-suppression is specific to $D_T=4$, we swept $D_T \in \{1, 4, 16, \infty\}$ at $L=128$ across $\dot{\gamma}\in[3\times 10^{-4}, 3\times 10^{-2}]$ (`data/fsr_flowcurves.tsv`):

| $L=128$ ($3\times 10^{-4}\text{--}3\times 10^{-2}$) | `diff_u` ($\eta=0$) $\sigma_c$ | `diff_u` $\beta$ ($\chi^2_r$) | `diff_p` ($\eta=0.5$) $\sigma_c$ | `diff_p` $\beta$ ($\chi^2_r$) |
|---|---:|---:|---:|---:|
| $D_T = 1$ | $0.76952 \pm 0.00018$ | $0.790 \pm 0.063$ (1.78) | $0.76942 \pm 0.00037$ | $1.567 \pm 0.029$ (7.91) |
| $D_T = 4$ | $0.75547 \pm 0.00025$ | $1.090 \pm 0.047$ (1.85) | $0.75693 \pm 0.00040$ | $1.629 \pm 0.026$ (1.07) |
| $D_T = 16$ | $0.75008 \pm 0.00028$ | $1.018 \pm 0.046$ (1.23) | $0.75001 \pm 0.00039$ | $1.682 \pm 0.028$ (1.98) |
| `inst` ($D_T=\infty$) | $0.73769 \pm 0.00059$ | $1.744 \pm 0.076^*$ (10.88) | $0.74711 \pm 0.00044$ | $1.665 \pm 0.029$ (7.16) |

*$^*$At $L=128$, `inst_u` suffers finite-size rounding at $\dot{\gamma}=3\times 10^{-4}$; at $L=256$, `inst_u` gives $\beta = 1.425 \pm 0.030$ ($\chi^2_r=0.37$).* Two robust trends emerge across a 16-fold change in $D_T$: (i) decreasing $D_T$ monotonically raises the dynamic yield stress $\sigma_c(D_T)$ (`0.738 -> 0.750 -> 0.755 -> 0.770` for $\eta=0$; `0.747 -> 0.750 -> 0.757 -> 0.769` for $\eta=0.5$); (ii) finite-$D_T$ uniform flow is suppressed to $\beta \approx 0.79\text{--}1.09$ at all tested $D_T \in \{1,4,16\}$, whereas progressive flow stays robustly near $\beta \approx 1.57\text{--}1.68$ ($1.545 \pm 0.014$ at $L=512, D_T=4$).

Physically, the break in naive hyperscaling $\beta/\nu = d - d_f + z_{\text{QS}}$ has a clear origin visible in our QS data: in `diff_u` and `diff_p`, the large $z_{\text{QS}} \approx 2$ is carried by **quiescent diffusive transport delays** between bursts, whereas the **active plastic duration** $T_{\text{act}}$ scales much more slowly, and at finite $\dot{\gamma}$ the diffusive lag screens long-range Eshelby correlations beyond $\ell_{\text{diff}}(\dot{\gamma}) \sim \sqrt{D_T \tau_{\text{flow}}}$ while adding a local **transient elastic** back-stress $h_i(0^+) = -(1 - g_0)\Delta\gamma_i^{\text{pl}}$ (from frozen surroundings $\mathbf{u}=\mathbf{0}$ prior to diffusive relaxation, with $g_0 = (1+\nu_2)/4 = 0.425$) at active sites.

### 4.3 Power-Spectrum Collapse Uncertainties (Seed & Fit Choices) and Separate $(z, d_f)$ Comparison

To quantify both random-seed noise and fit-choice sensitivity in the $L=256$ power-spectrum collapses (`run_fsr_spectra.py --preset multiseed`, archived in `data/power_spectra_multiseed.tsv`), we generated 7 additional independent seeds (`1..7`) for `diff_p` (8 seeds total with `seed=12345`) and 3 additional seeds (`1..3`) for each of the other 5 families (4 seeds total each), and swept $(\omega_{\max}, \dot{\gamma}_{\max})$ across all 18 combinations of $\omega_{\max} \in \{0.30, 0.45, 0.65, 1.0, 1.5, 2.0\}$ and $\dot{\gamma}_{\max} \in \{3\times 10^{-3}, 10^{-2}, 3\times 10^{-2}\}$.

**1. Per-seed spread vs 8-seed ensemble for `diff_p` ($\dot{\gamma} \le 10^{-2}, \omega \le 0.65$):**

| Seed (`diff_p`, $L=256$) | $z\nu/\beta$ | $d_f\nu/\beta$ | $z/d_f$ | `rms_log` | High-$\omega$ slope | Low-$\omega$ $\eta_S$ |
|---|---:|---:|---:|---:|---:|---:|
| `12345` (primary archive) | 0.700 | 0.415 | **1.685** | 0.292 | $-0.962$ | $+1.214$ |
| `1` | 0.521 | 0.391 | **1.331** | 0.299 | $-0.700$ | $+0.883$ |
| `2` | 0.573 | 0.353 | **1.621** | 0.348 | $-0.703$ | $+1.156$ |
| `3` | 0.504 | 0.418 | **1.207** | 0.312 | $-0.769$ | $+1.116$ |
| `4` | 0.602 | 0.415 | **1.451** | 0.420 | $-0.797$ | $+1.587$ |
| `5` | 0.539 | 0.400 | **1.349** | 0.299 | $-0.840$ | $+1.995$ |
| `6` | 0.563 | 0.399 | **1.410** | 0.324 | $-0.648$ | $+0.601$ |
| `7` | 0.588 | 0.447 | **1.317** | 0.515 | $-0.771$ | $+1.669$ |
| **8 single seeds (mean $\pm$ SD)** | **$0.574 \pm 0.061$** | **$0.405 \pm 0.027$** | **$1.421 \pm 0.161$** | — | $-0.774 \pm 0.098$ | $+1.28 \pm 0.45$ |
| **8-seed ensemble PSD ($\pm$ jk SE)** | **$0.581 \pm 0.021$** | **$0.409 \pm 0.012$** | **$1.419 \pm 0.060$** | **0.139** | **$-0.828 \pm 0.040$** | **$+1.21 \pm 0.41$** |

The archived `seed=12345` value ($z/d_f = 1.685$) sits at the upper edge of the 8-seed single-seed distribution (`1.21–1.69`; `seed=1` gives `1.331`, `seed=2` gives `1.621`). Averaging the spectra linearly across all 8 seeds (geometric averaging gives nearly identical $z/d_f = 1.407$) cuts the collapse residual `rms_log` by more than half (`0.29 -> 0.14`) and converges to $z/d_f = 1.42 \pm 0.06$ (leave-one-seed-out jackknife SE), matching the 8-seed mean ($1.42 \pm 0.06$ SE).

**2. Fit-choice sensitivity ($\omega_{\max}$ and $\dot{\gamma}_{\max}$) on `diff_p` ($z/d_f$ and `rms_log`):**

| Dataset & $\dot{\gamma}_{\max}$ | $\omega \le 0.30$ | $\omega \le 0.45$ | $\omega \le 0.65$ | $\omega \le 1.00$ | $\omega \le 1.50$ | $\omega \le 2.00$ |
|---|---:|---:|---:|---:|---:|---:|
| `seed=12345`, $\le 3\times 10^{-3}$ | 1.477 (0.29) | 1.497 (0.28) | 1.490 (0.26) | 1.663 (0.27) | 1.791 (0.30) | 1.874 (0.31) |
| `seed=12345`, $\le 1\times 10^{-2}$ | 1.988 (0.30) | 1.807 (0.29) | **1.685** (0.29) | 1.737 (0.28) | 1.789 (0.29) | 1.839 (0.30) |
| `seed=12345`, $\le 3\times 10^{-2}$ | 2.001 (0.28) | 2.260 (0.31) | 1.997 (0.31) | 1.874 (0.29) | 1.930 (0.29) | 1.989 (0.29) |
| **8-seed ens.**, $\le 3\times 10^{-3}$ | 1.215 (0.14) | 1.287 (0.14) | 1.328 (0.14) | 1.521 (0.19) | 1.618 (0.21) | 1.690 (0.22) |
| **8-seed ens.**, $\le 1\times 10^{-2}$ | 1.331 (0.14) | 1.379 (0.14) | **1.419** (0.14) | 1.596 (0.18) | 1.683 (0.20) | 1.770 (0.21) |
| **8-seed ens.**, $\le 3\times 10^{-2}$ | 1.410 (0.14) | 1.435 (0.14) | 1.499 (0.14) | 1.691 (0.17) | 1.803 (0.19) | 1.880 (0.20) |

Two systematic effects explain this variation cleanly:
1. For $\omega_{\max} \le 0.65$ (below the single-event healing scale $\omega \sim 1/\tau_{\text{off}} = 1$), the 8-seed collapse residual stays flat at its minimum `rms_log = 0.14`, and $z/d_f$ spans **`1.21–1.50`** across $\dot{\gamma}_{\max} \in [3\times 10^{-3}, 3\times 10^{-2}]$ (systematically below MD's `1.63`).
2. Extending $\omega_{\max}$ above $1/\tau_{\text{off}} = 1$ ($\omega_{\max} \in \{1.0, 1.5, 2.0\}$) brings in the non-scaling microscopic single-event relaxation tail (and at $\dot{\gamma} = 3\times 10^{-2}$, the spectral peak itself reaches $\omega_{\text{pk}} \approx 0.91 \sim 1/\tau_{\text{off}}$): `rms_log` jumps sharply from `0.14` to `0.17–0.22` and pushes $z/d_f$ upward to `1.52–1.88` (full 18-point ensemble span `1.21–1.88`, SD `0.19`; archived `seed=12345` spans `1.48–2.26`). Combining seed jackknife SE ($\pm 0.06$) and fit-choice SD ($\pm 0.19$) yields **$z/d_f = 1.42 \pm 0.20$** (full ensemble grid $1.42^{+0.46}_{-0.20}$, sub-microscopic $1.42^{+0.08}_{-0.20}$). As an independent method cross-check (`analyze_all.py`, Section 5F), an **empirical-variance-weighted degree-4 polynomial master-curve $\chi^2$ collapse** using the 8-seed bin-by-bin variance gives $z\nu/\beta = 0.597 \pm 0.017$, $d_f\nu/\beta = 0.388 \pm 0.015$, $z/d_f = 1.54 \pm 0.04$ ($\chi^2_r = 2.96$; invariant across polynomial degrees 3–6: `1.53–1.54`; sub-microscopic span `1.32–1.56` with $\chi^2_r = 2.2\text{--}3.3$), while directly confirming collapse breakdown above $\omega \sim 1/\tau_{\text{off}}$: $\chi^2_r$ jumps fourfold to `10.1–13.4` for $\omega_{\max} \in [1.0, 2.0]$ (driving the apparent $z/d_f$ to `1.89–2.36`). A 4-seed $L=128$ size check (`data/power_spectra_size_check.tsv`, Section 5G) gives consistent values ($z/d_f = 1.56 \pm 0.12$ pairwise, $1.58 \pm 0.07$ weighted $\chi^2_r = 2.98$), confirming no upward drift toward MD from $L=128$ to $L=256$. Consequently, `diff_p` lifts $z/d_f$ above every other 2D EPM variant into a broad band overlapping MD's $1.63$, rather than sharply reproducing MD's collapse.

**3. Separate comparison of $z$ and $d_f$ against 2D MD:**

Multiplying the scaled spectral collapse exponents $(z\nu/\beta, d_f\nu/\beta)$ by each model's own FSS $\beta/\nu$ extracts $z_{\text{spec}} = (z\nu/\beta)(\beta/\nu)$ and $d_{f,\text{spec}} = (d_f\nu/\beta)(\beta/\nu)$ individually (`analyze_all.py`, Section 5E):

| Model | FSS $\beta/\nu$ | Ensemble $z\nu/\beta$ | Ensemble $d_f\nu/\beta$ | $z_{\text{spec}}$ (ens $\pm$ jk SE; `s12345`) | $d_{f,\text{spec}}$ (ens $\pm$ jk SE; `s12345`) | QS reference ($d_f^{\text{QS}}$; $z_{\text{eff}}$ / $z_d$) |
|---|---:|---:|---:|---|---|---|
| **2D MD (Clemmer+ 2021)** | **2.50** | **0.62** | **0.38** | **$1.55 \pm 0.10$** | **$0.95 \pm 0.05$** | $d_f = 0.95 \pm 0.05$, $z = 1.55 \pm 0.10$ |
| `inst_p` ($\eta=0.5$) | 0.81 | $0.558\pm 0.019$ | $0.515\pm 0.018$ | $0.45 \pm 0.02$ (`0.43`) | $0.42 \pm 0.02$ (`0.41`) | $d_f = 0.84\pm 0.02$, $z(T_{95})=0.64$ |
| `ball_u` ($c_T=2, \eta=0$) | 1.03 | $0.532\pm 0.033$ | $0.530\pm 0.026$ | $0.55 \pm 0.03$ (`0.52`) | $0.54 \pm 0.03$ (`0.57`) | $\log_2(S_{64}/S_{32})=0.92$ |
| `diff_u` ($D_T=4, \eta=0$) | 1.28 | $0.566\pm 0.009$ | $0.476\pm 0.011$ | $0.72 \pm 0.01$ (`0.73`) | $0.61 \pm 0.01$ (`0.61`) | $z_{\text{eff}} \approx 1.66\text{--}1.84$; $z_d \approx 1.97\text{--}2.17$ |
| **`diff_p` ($D_T=4, \eta=0.5$)** | **1.68**$^*$ | **$0.581\pm 0.021$** | **$0.409\pm 0.012$** | **$0.97 \pm 0.04$ (`1.17`)** | **$0.69 \pm 0.02$ (`0.70`)** | $\log_2(S_{64}/S_{32})=0.95$; $z_{\text{eff}} \approx 1.16\text{--}1.26$; $z_d \approx 1.95\text{--}2.13$ |

*$^*$For `diff_p`, varying the FSS polynomial degree (3–5) and fit range ($L \ge 64$ or $128$, $\dot{\gamma} \le 10^{-2}$ or $3\times 10^{-2}$) yields $\nu \in [0.85, 0.94]$ and $\beta/\nu \in [1.59, 1.84]$ ($\chi^2_r = 1.9\text{--}4.1$); a rescaled parametric bootstrap ($N=100$, Section 5E) gives $\beta = 1.53 \pm 0.03$, $\nu = 0.91 \pm 0.16$, $\beta/\nu = 1.68 \pm 0.26$ (95% CI $[1.25, 2.30]$, excluding MD's $2.50$). Propagating this full bootstrap FSS uncertainty gives $z_{\text{spec}} = 0.97 \pm 0.15$ (unweighted) / $1.00 \pm 0.15$ (weighted $\chi^2$) and $d_{f,\text{spec}} = 0.69 \pm 0.11$ / $0.65 \pm 0.10$ (and propagating the 18-point spectral grid with $\beta/\nu \in [1.59, 1.84]$ spans $z_{\text{spec}} \in [0.88, 1.18]$, $d_{f,\text{spec}} \in [0.54, 0.84]$)—strictly below MD's $z = 1.55 \pm 0.10$ and $d_f = 0.95 \pm 0.05$. (`inst_u` and `kv_u` are omitted because their FSS $\nu$ hits the upper bound `2.0`.)*

This separate comparison clarifies an essential caveat: **neither $z$ nor $d_f$ extracted from `diff_p`'s FSR power spectrum matches 2D MD.** Only the $\beta/\nu$-scaled combinations $(z\nu/\beta, d_f\nu/\beta)$ and their ratio $z/d_f$ lie near MD, because `diff_p`'s $\beta/\nu \approx 1.68$ is $\sim 33\%$ smaller than MD's $2.50$, which partially cancels the $\sim 25\text{--}37\%$ smaller individual $z_{\text{spec}}$ and $d_{f,\text{spec}}$. Moreover, $d_{f,\text{spec}} \approx 0.69$ is smaller than QS $d_f^{\text{QS}} \approx 0.84\text{--}0.95$ (indicating finite-rate diffusive screening and burst overlap suppress the growth of the spectral peak relative to naive $\dot{\gamma}^{-d_f^{\text{QS}}\nu/\beta}$ scaling), while $z_{\text{spec}} \approx 0.97\text{--}1.17$ sits near the pre-asymptotic QS finite-window exponent $z_{\text{eff}} \approx 1.16\text{--}1.26$ rather than either MD's $1.55 \pm 0.10$ or the asymptotic diffusive limit $z_d \approx 2$.

---

## 5. Convergence, Sensitivity, and Verification Tables

### 5.1 System-Size Convergence ($L = 512$ — One Size Beyond Relied-On $L = 256$ Fit Range)

- **QS `inst_u` ($L = 256 \to 512$):** $z/d_f = 0.64 \to 0.63$, $1/\delta = 0.64 \to 0.62$, $\langle T\rangle_{[4,12]} = 8.3\pm 0.2 \to 8.9\pm 0.3$, $\langle\sigma\rangle = 0.7415 \to 0.7420$.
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
| `diff_p` | $3\times 10^{-2}$ | $0.82014\pm 0.00012$ | $0.81965\pm 0.00010$ | $-0.00048$ ($-3.1\sigma$) | 0.00108 | 0.00052 | 2.09 |

Fitting HB directly over the matched 4-point range $\dot{\gamma}\in[10^{-3}, 3\times 10^{-2}]$ confirms thermodynamic convergence: `diff_u` gives $\sigma_c = 0.75868, \beta = 0.961\pm 0.025$ ($L=256, \chi^2_r=0.41$) vs $\sigma_c = 0.75837, \beta = 1.038\pm 0.023$ ($L=512, \chi^2_r=1.96$); `diff_p` gives $\sigma_c = 0.76049, \beta = 1.535\pm 0.025$ ($L=256, \chi^2_r=5.08$) vs $\sigma_c = 0.76062, \beta = 1.545\pm 0.014$ ($L=512, \chi^2_r = 2.00$), while $\text{std}(\sigma)$ scales as $L^{-1.0}$ ($\text{std}_{256}/\text{std}_{512} \approx 2.04\text{--}2.11$ for `diff_p`).

### 5.2 Time-Step Convergence ($\Delta t = 0.2$ vs $\Delta t = 0.1$)

**Quasistatic avalanches ($L=64$, $N_{\text{aval}}=8000$, `seed=12345`, `data/qs_convergence.tsv`):**

| Run | $\Delta t$ | $\langle\sigma\rangle$ | $S_2/S_1$ | $T_2/T_1$ | $T_{95}$ | $\tau$ | $z/d_f$ | $1/\delta$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `inst_u_64` | 0.2 | 0.7378 | $45.13\pm 1.47$ | $19.58\pm 0.38$ | $25.17\pm 0.47$ | 1.213 | 0.677 | 0.680 |
| `inst_u_64` | 0.1 | 0.7415 | $45.54\pm 1.64$ | $18.99\pm 0.38$ | $24.36\pm 0.58$ | 1.249 | 0.669 | 0.673 |
| `diff_u_64` ($D_T=4$) | 0.2 | 0.7506 | $37.99\pm 1.16$ | $109.90\pm 2.34$ | $121.88\pm 3.03$ | 1.242 | 0.907 | 1.268 |
| `diff_u_64` ($D_T=4$) | 0.1 | 0.7548 | $37.62\pm 1.34$ | $105.64\pm 2.17$ | $120.07\pm 2.59$ | 1.258 | 0.899 | 1.219 |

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

- **Exact scope:** All numerical results are established for 2D scalar Picard-type EPMs ($\mu = \tau_p = \tau_{\text{on}} = \tau_{\text{off}} = 1$, uniform $\sigma_Y = 1$, $\nu_2 = 0.70$, $\kappa=1$) on periodic $L\times L$ square lattices ($L \le 512$ in `inst` QS and `diff` FSR; $L \le 64$ across $D_T \in [0.25, 64]$ in `diff` QS; $L = 256$ for temporal power spectra).
- **Weakest step:** Two limitations constrain the asymptotic extrapolation. First, the QS $L$–$D_T$ crossover fit uses two system sizes $L \in \{32, 64\}$ across five $D_T$ values ($L^2/D_T \in [16, 4096]$); as verified by our 4-seed ensemble check (`data/qs_multiseed_check.tsv`), the $2L-2$ conserved $q_x=0/q_y=0$ zero modes of $\tilde{G}^{\text{eq}}$ initialized in `init_state()` introduce single-seed spread at $L=32, 64$ ($z_d(T_{95})$ ranges $1.85\text{--}2.04$), and even after 4-seed averaging `diff_u` retains finite-size corrections ($\alpha_{D_T} \approx 1.09\text{--}1.12 > 1$, $z_d(T_2/T_1) = 2.15 \pm 0.05$ vs $z_d(T_{95}) = 1.97 \pm 0.04$). Second, the $L=256$ FSR power-spectrum collapse depends noticeably on random seed (single-seed `diff_p` $z/d_f \in [1.21, 1.69]$ across 8 seeds) and frequency/rate cutoffs (8-seed ensemble $z/d_f \in [1.21, 1.50]$ for $\omega_{\max} \le 0.65$ and $1.21\text{--}1.88$ up to $\omega_{\max}=2.0$), and multiplying $(z\nu/\beta, d_f\nu/\beta)$ by FSS $\beta/\nu$ yields individual $z_{\text{spec}} = 0.97 \pm 0.04$ (`1.17` on `seed=12345`) and $d_{f,\text{spec}} = 0.69 \pm 0.02$ well below both 2D MD and QS scaling. Extending diffusive QS to $L=128, 256$ with multi-seed averaging (or zeroing initial axial zero modes), testing disordered/tensorial local thresholds, and extending FSR spectra and flow curves down to $\dot{\gamma} \to 10^{-5}$ at $L=512$ would tighten asymptotic constraints on $z_d$, $z_{\text{spec}}$, $d_{f,\text{spec}}$, and $\beta$.
- **What remains open:** (1) Whether 3D overdamped diffusive EPMs exhibit the same $z_{\text{asym}} \approx 2$ crossover (explaining Clemmer+ 2021 II's 3D MD $z = 1.25\pm 0.1$ as pre-asymptotic) and the same downward shift of $\beta$; (2) whether tensorial stress components, disorder-induced elastic heterogeneity, or nonlinear barrier softening near local instability (rather than scalar Picard activation) restore quantitative agreement with 2D MD's $\beta = 1.80, \nu = 0.72$, and $\xi_{\text{excite}} \sim t^{3/4}$; (3) testing whether 2D overdamped atomistic MD at ultra-large sizes ($L_{\text{MD}} \gtrsim 5000$) bends upward from $z \approx 1.55$ toward $z_{\text{asym}} = 2$.

---

## 7. Files and Exact Reproduction Commands

All code and input summary tables reside in this folder:
- `README.md`: Concise folder overview aligned with all updated fits and reproduction commands.
- `epm_dynamic.cpp`: Self-contained C++20 + `libfftw3` 2D EPM simulator (`inst`, `kv`, `ball`, `diff`; `qs`, `fsr`, `impulse`).
- `verify_propagator.py`: Exact analytical vs Puosi (2014) vs discrete-Laplacian FFT verification.
- `run_qs_sweep.py`: Deterministic runner reproducing all 36 rows of `data/qs_summary.tsv`, the 4 rows of `data/qs_convergence.tsv`, `data/qs_corr_prof.tsv`, and `data/qs_px_summary.tsv` from `epm_dynamic.cpp` (`--nu2 0.70 --dt 0.2 --warm_strain 12.0 --seed 12345`).
- `run_multiseed_check.py`: Deterministic runner reproducing `data/qs_multiseed_check.tsv` (conserved $q_x=0/q_y=0$ zero-mode seed sensitivity).
- `run_fsr_spectra.py`: Deterministic runner reproducing the 30 $L=256$ primary FSR runs (`--seed 12345` $\to$ `data/power_spectra.tsv`), the 110 multi-seed $L=256$ FSR runs (`--preset multiseed` $\to$ `data/power_spectra_multiseed.tsv`: `diff_p` seeds `1..7`, all other 5 families seeds `1..3`), and the 20 $L=128$ 4-seed `diff_p` size-check runs (`--preset sizecheck` $\to$ `data/power_spectra_size_check.tsv`).
- `analyze_all.py`: Self-contained master analysis script reading exclusively from `data/*.tsv` and reproducing every fit reported in this document (instantaneous QS scaling, diffusive additive crossover fits for $T_2/T_1, T_{95}, T_{90}$, HB fits, polynomial FSS collapse and bootstrap, $\phi$, $x$, $D_T$-sweep, convergence tables, single-seed and multi-seed ensemble $S_A(\omega)$ collapses with jackknife, fit-choice, weighted $\chi^2$ master-curve, and $L=128$ vs $256$ size checks, and separate $(z, d_f)$ extraction).
- `data/`: `qs_summary.tsv`, `qs_convergence.tsv`, `qs_corr_prof.tsv`, `qs_px_summary.tsv`, `qs_multiseed_check.tsv`, `fsr_flowcurves.tsv`, `fsr_summary.tsv`, `power_spectra.tsv`, `power_spectra_multiseed.tsv`, `power_spectra_size_check.tsv`, `power_spectrum_summary.tsv`.

```bash
# 1. Verify exact 2D Navier-Cauchy two-mode propagator against Puosi et al. (2014)
python3 verify_propagator.py

# 2. Compile C++20 EPM simulator and verify impulse response
#    (use /lib/x86_64-linux-gnu/libfftw3.so.3 instead of -lfftw3 if libfftw3-dev symlink is absent)
g++ -O3 -std=c++20 -march=native epm_dynamic.cpp -lfftw3 -lm -o epm_dynamic
./epm_dynamic --mode impulse --prop diff --L 256 --nu2 0.70 --DT 1.0

# 3. Reproduce all tables, uncertainties, and fits directly from archived data/*.tsv inputs (< 30 s)
python3 analyze_all.py --data-dir data

# 4. (Optional full regeneration) Regenerate QS sweep, multi-seed check, and L=256 power spectra
python3 run_qs_sweep.py --binary ./epm_dynamic --data-dir data --workers 2
python3 run_multiseed_check.py --binary ./epm_dynamic --data-dir data --workers 2
python3 run_fsr_spectra.py --binary ./epm_dynamic --data-dir data --L 256 --seed 12345 --workers 2
python3 run_fsr_spectra.py --binary ./epm_dynamic --data-dir data --L 256 --preset multiseed --workers 2
python3 analyze_all.py --data-dir data --write-summaries
```

## 8. References
1. J. T. Clemmer, K. M. Salerno, and M. O. Robbins, *Criticality in sheared, disordered solids. I. Rate effects in stress and diffusion*, Phys. Rev. E **103**, 042605 (2021) [`arXiv:2104.04620`].
2. J. T. Clemmer, K. M. Salerno, and M. O. Robbins, *Criticality in sheared, disordered solids. II. Correlations in avalanche dynamics*, Phys. Rev. E **103**, 042606 (2021) [`arXiv:2104.04625`].
3. D. Richard, A. Elgailani, D. Vandembroucq, M. L. Manning, and C. E. Maloney, *Mechanical excitation and marginal triggering during avalanches in sheared amorphous solids*, Phys. Rev. E **107**, 034902 (2023).
4. K. Karimi, E. E. Ferrero, and J.-L. Barrat, *Inertia and universality of avalanche statistics: The case of slowly deformed amorphous solids*, Phys. Rev. E **95**, 013003 (2017).
5. E. E. Ferrero and E. A. Jagla, *Criticality in elastoplastic models of amorphous solids with stress-dependent yielding rates*, Soft Matter **15**, 9041–9055 (2019) [`arXiv:1905.05610`].
6. J. Lin and M. Wyart, *Microscopic processes controlling the Herschel–Bulkley exponent*, Phys. Rev. E **97**, 012603 (2018) [`arXiv:1708.00516`].
7. F. Puosi, J. Rottler, and J.-L. Barrat, *Time dependent elastic response to a local shear transformation in amorphous solids*, Phys. Rev. E **89**, 042302 (2014) [`arXiv:1402.1474`].
8. L. Berthier, G. Biroli, M. L. Manning, and F. Zamponi, *Yielding and plasticity in amorphous solids*, Nature Reviews Physics **7**, 313–330 (2025).
9. T. Jocteur, S. Figueiredo, K. Martens, E. Bertin, and R. Mari, *Yielding is an absorbing phase transition with vanishing critical fluctuations*, `arXiv:2401.11797` (2024); T. Jocteur, E. Bertin, R. Mari, and K. Martens, *Protocol dependence for avalanches under constant stress in elastoplastic models*, `arXiv:2409.05444` (2024).
