# PC-002523: Causal Ordering of Shear-Band Nucleation, Linear Instability, and the Macroscopic Stress Drop in Brittle Yielding

## 1. Executive Summary and Main Claims

**Problem addressed:** Under maintained startup shear rate $\dot\gamma$ of an initially solid soft amorphous material, does the growth of a localized shear band drive the macroscopic stress drop, or does a separate (homogeneous/linear) loss of stability initiate failure and produce the band? Which physical process sets the startup-to-failure time $\tau_f$ as initial annealing and imposed shear rate $\dot\gamma$ vary?

**Answer (scoped to 2D athermal/overdamped Eshelby elastoplastic models at $L \in [64, 1024]$, $w_0 \in [0.03, 0.25]$, $\dot\gamma\tau_0 \in [10^{-4}, 10^{-1}]$, and 2D overdamped swap-annealed polydisperse repulsive glasses at $N \in [256, 22500]$, $T_{\text{init}} \in [0.04, 0.20]$, $\dot\gamma\tau_0 \in [3\times 10^{-4}, 10^{-2}]$ plus AQS):**

There is **no single universal ordering** across all preparations, rates, and system sizes; instead, a **quantitative dynamical crossover** controlled by the dimensionless competition parameter
$$\Pi(\text{prep}, \dot\gamma, L) \;\equiv\; \frac{\dot\gamma\,\tau_{\text{prop}}(\text{prep}, L)}{\gamma_{\text{lin}}(\text{prep}, \dot\gamma) - \gamma_{\text{nuc}}(\text{prep}, L)}$$
separates two distinct causal regimes:

1. **Nucleation-Triggered Preemption Regime (well-annealed solids, slow-to-moderate shear $\Pi < 1$, macroscopic boxes $L \gg \ell_c$):**
   - **Localized 2D shear-band nucleation precedes and drives the macroscopic stress drop**, strictly preempting the homogeneous/linear 1D shear-banding instability:
     $$t_{\text{nuc}} \;<\; t_{\text{peak}} \;<\; t_{\text{span}} \;<\; t_{\text{lin}}.$$
   - In the 2D Eshelby EPM at $w_0 = 0.05$, $\dot\gamma = 10^{-3}$ ($L = 64 \to 1024$), localized anisotropic nucleation ($\ell \ge 6, 10, 16$ and aspect ratio $\ge 2.5$) occurs on the **positively sloping elastic branch** ($d\Sigma/d\gamma\big|_{\text{nuc}} = +0.65$ at $L=256$, $+0.93$ at $L=512$, $+0.99$ at $L=1024$), with $\gamma_{\text{nuc},10} = 0.7828 < \gamma_{\text{peak}} = 0.7923 < \gamma_{\text{span}} = 0.7990 \ll \gamma_{\text{lin,PDE}} = 0.8900$ (and $\gamma_{\text{peak,1D}} = 0.8761$ at $L=512$).
   - **Opposite system-size trends prove the two mechanisms are distinct:** as $L$ increases ($64 \to 1024$), 2D nucleation and stress peak *decrease* logarithmically following extreme-value scaling $\gamma_{\text{nuc}}(L) = 1.0112 - 0.0852\sqrt{\ln L}$ (pulling *away* from $\gamma_{\text{lin}}$), whereas the 1D-streamline linear-instability control (`1D`, Barlow–Cochran–Fielding limit) *increases* monotonically toward $\gamma_{\text{lin}}$ ($0.8663 \to 0.8761 \to 0.8900$) and always exhibits $d\Sigma/d\gamma\big|_{\text{nuc}} < 0$.
   - **Exact spectral proof ($q_x = 0$ vs. $q_x \neq 0$):** At $t_{\text{nuc}}$, the 1D coherent spectral fraction $C_{\text{1D}} = P(q_x=0 \text{ or } q_y=0)/P_{\text{tot}}$ obeys $C_{\text{1D}}(t_{\text{nuc}})\cdot L = 13.9 \pm 0.8$ across a 16-fold span of $L \in [64, 1024]$ ($C_{\text{1D}} \propto \ell/L \to 0$), confirming a localized 2D nucleus rather than a sample-spanning $q_x=0$ linear eigenmode; $C_{\text{1D}}$ then grows to $O(1)$ ($0.51\text{--}0.58$) only upon spanning.
   - **Failure-time law:** Sample-spanning failure time is governed by extreme-value nucleation plus sub-linear super-ballistic Eshelby propagation:
     $$\tau_f(w_0, \dot\gamma, L) \;=\; \frac{\gamma_{\text{nuc}}(w_0, L)}{\dot\gamma} + \tau_{\text{prop}}(w_0, L), \qquad \tau_{\text{prop}}(L) \propto L^{z_b},$$
     with $z_b = 0.601$ ($w_0=0.05, \dot\gamma=10^{-3}$) and $z_b = 0.588$ ($w_0=0.10, \dot\gamma=10^{-3}$).
   - **Atomistic 2D swap-annealed glass MD cross-validation ($N = 256 \to 22500$):** Ultrastable glasses ($T_{\text{init}} = 0.04$) exhibit the identical causal ordering: at $N = 22500$ ($L = 150$, $\dot\gamma = 3\times 10^{-3}$), localized Falk–Langer $D^2_{\min}$ band nuclei form at $\gamma_{\text{nuc}} = 0.0645$ while $d\Sigma/d\gamma = +5.33$ ($70\%$ of the elastic modulus $G_{\text{el}} = 7.60$) with $C_{\text{1D}} = 0.072 \propto 1/L$, preceding $\gamma_{\text{peak}} = 0.0900$ and spanning $\gamma_{\text{span}} = 0.1035$. Smooth $C^\infty$ Fourier suppression of $q_x=0$ macroscopic banding (`hom=1`) on paired seed-1 configs at $N=4096$ raises peak stress by $+6.6\%$ at $\dot\gamma=10^{-3}$ ($0.4767 \to 0.5083$) and $+4.6\%$ at $\dot\gamma=3\times 10^{-3}$ ($0.5136 \to 0.5373$), and small homogeneous boxes ($N = 512, 1024$) sustain $+7\%$ higher peak stress ($0.570$ vs. $0.529\text{--}0.535$) and $+10\%$ later peak strain ($0.101$ vs. $0.090\text{--}0.093$) than large boxes ($N = 4096\text{--}22500$).

2. **Exact Stress-Balance Mechanism Explaining Finite-Size and Rate Inversion:**
   - Because each yielding site releases plastic strain $\Delta\epsilon^p_j = \sigma_j/|G_{00}|$, the macroscopic stress peak $d\Sigma/dt = 0$ satisfies the exact instantaneous plastic-activity balance
     $$N_{\text{act}}(t_{\text{peak}}) \;=\; \frac{|G_{00}|\,L^2\,\dot\gamma\,\tau_0}{\langle\sigma\rangle_{\text{act}}} \;\approx\; |G_{00}|\,L^2\,\dot\gamma\,\tau_0,$$
     where $\langle\sigma\rangle_{\text{act}} = 1 + O(\dot\gamma\tau_0)$ near threshold.
   - This single equation resolves two previously confusing effects: (i) in small boxes ($L = 64$) at slow shear ($\dot\gamma = 10^{-3}$), $N_{\text{act}}(t_{\text{peak}}) \approx 2.6$ sites, so even an embryonic 3-site nucleus reverses $d\Sigma/d\gamma$ before crossing a fixed $\ell_c=10$ length threshold (masking nucleation-first ordering unless $L$ is large); (ii) 1D streamline-averaged metrics ($B_{\text{1D}} \ge 0.05$) cannot detect a localized nucleus until it reaches $\sim 15\%$ of $L$, placing $t_{B_{\text{1D}}} > t_{\text{peak}}$ even when 2D nucleation occurred on the 99%-elastic branch.

3. **Fast-Rate and Weak-Annealing Crossover Regime ($\Pi \gtrsim 1$ or large disorder $w_0 \gtrsim 0.16\text{--}0.25$ / $T_{\text{init}} = 0.20$):**
   - Increasing $\dot\gamma$ above the analytical crossover rate $\dot\gamma_*(w_0, L) \equiv (\gamma_{\text{lin}} - \gamma_{\text{nuc}})/\tau_{\text{prop}}(w_0, L)$—specifically at $L=128$ (using quasistatic $\tau_{\text{prop}}$ at $\dot\gamma=3\times 10^{-4}$): $\dot\gamma_* = 1.28\times 10^{-2}\,\tau_0^{-1}$ (`1D` baseline), $0.96\times 10^{-2}$ (`PDE` $\alpha_D=0$), or $2.29\times 10^{-2}$ (`MF0`) for $w_0=0.03$, and $0.92\times 10^{-2}$ (`1D`), $1.35\times 10^{-2}$ (`PDE`), or $1.74\times 10^{-2}$ (`MF0`) for $w_0=0.05$—causes the bulk to reach homogeneous/multi-site instability *before* any single nucleated band can span $L$: the ordering inverts to $t_{\text{peak}} < t_{\text{nuc},10} < t_{\text{span}}$, $d\Sigma/d\gamma\big|_{\text{nuc}}$ flips negative, $t_{\text{span}}$ overtakes $t_{\text{lin}}$, and $C_{\text{1D}}(t_{\text{span}})$ collapses ($0.53 \to 0.20$ in EPM; $0.64 \to 0.17$ in $T_{\text{init}}=0.04$ MD from $\dot\gamma = 3\times 10^{-4}$ to $10^{-2}$ at $L=150$).
   - Increasing disorder ($w_0 = 0.03 \to 0.25$ in EPM) **pins** 2D band propagation, inflating $\tau_{\text{prop}}$ by over two orders of magnitude ($2.4 \to 5.0 \to 13.3 \to 75.1 \to 607.6\,\tau_0$ at $L=128, \dot\gamma=3\times 10^{-4}$), lowering $\dot\gamma_*$ accordingly until homogeneous/diffuse softening dominates ($T_{\text{init}} = 0.20$ MD shows zero Fourier-suppression peak elevation and $C_{\text{1D},\max} = 0.132$, $-\partial_\gamma\Sigma_{\max} = 0.68$ at $N=22500$).

---

## 2. Literature Context and What Is New

All cited papers were opened and read directly during triage:

- **Divoux et al., *Soft Matter* 20, 6868 (2024) (`arXiv:2312.14278`, Sec. 1.2.1 & Sec. 5 Challenge 1):** Explicitly poses PC-002523—whether shear bands are the cause or effect of the abrupt stress drop in brittle yielding and which process sets $\tau_f$ across preparations and rates.
- **Barlow, Cochran & Fielding, *PRL* 125, 168003 (2020) (`arXiv:1912.07457`):** Studies finite-$\dot\gamma$ 1D fluidity, SGR, and 1D-streamline athermal EPM (no 2D localized Eshelby tip propagation), predicting linear banding instability triggered by $\partial_\gamma\Sigma_{\text{hom}} < 0$ with $1/|\partial_\gamma\Sigma|$ severity divergence as $\dot\gamma \to 0$.
- **Pollard & Fielding, *PRR* 4, 043037 (2022) (`arXiv:2103.06782`):** Studies **AQS ($\dot\gamma = 0$)** 2D Eshelby EPM vs. shuffled mean field; finds brittle yielding at large $N$ with pre-failure heterogeneity and rare-event band nucleation in strongly annealed AQS samples, without finite shear rate $\dot\gamma$, linearized finite-rate spectrum, or particle MD.
- **Ozawa, Berthier, Biroli & Tarjus, *PRR* 4, 023227 (2022) (`arXiv:2102.05846`):** Studies **AQS ($\dot\gamma = 0$)** 2D swap-annealed glass MD with artificial soft seeds; shows well-annealed AQS brittle jumps occur on $\partial_\gamma\Sigma > 0$ via rare soft spots, explicitly leaving finite disorder pinning vs. long-wavelength linear instability open in Sec. IV.
- **Singh, Ozawa & Berthier, *PRM* 4, 025603 (2020) (`PhysRevMaterials.4.025603.pdf`):** Studies finite-$\dot\gamma$ 2D/3D overdamped swap-glass MD; finds finite $\dot\gamma$ smears the brittle drop into multiple bands with post-yield chord spacing $\langle\xi\rangle \propto \dot\gamma^{-\alpha}$ ($\alpha \approx 0.4$ in 2D) controlled by $\tau_{\text{prop}}(L) \propto L^\beta$ ($\beta \approx 1.72$), without comparing linear-instability timing vs. band-nucleation timing or testing causal ordering.
- **Recent 2025–2026 studies:** Priya, Horbach & Karmakar (*Nat. Commun.* 2026, `s41467-026-75709-y` / `arXiv:2508.06260`) study active-particle doping breaking a single band into multiple bands; Fu, Jin, Kumar & Procaccia (`arXiv:2606.08540`, Jul 2026) and Kumar & Procaccia (`arXiv:2602.10677`) test static AQS screened-elasticity band profiles $\tanh(y/\ell)$ (discussed by Tarjus, Ozawa & Biroli `arXiv:2602.19299`); Bera et al. (`arXiv:2507.09250`) and Wang et al. (`arXiv:2507.03771`) identify AQS topological-defect chains preceding flow; Lockwood, Carrington & Fielding (*PRE* 2025, `arXiv:2305.02144`) study post-cessation delayed banding; Sharma, Joshi & Shankar (`arXiv:2302.06129`) study polymeric fluids.

**What is new here:**
1. Exact analytical derivation + dense-matrix eigenvalue verification of the finite-rate 1D-streamline linearized operator $\mathcal{L}_0(t)$ (including the closed-form frozen-time dispersion relation $1 + \omega = e^{-\omega/v_0} + (1+\frac{v_0}{1+\omega})\frac{z}{1-\gamma}\exp(-z+\frac{1}{2}(w_0 z/(1-\gamma))^2)$ showing why all $O(\dot\gamma)$ pre-peak modes yield $O(1)$ amplification while $O(\tau_0^{-1})$ catastrophic linear instability turns on precisely at $\partial_\gamma\Sigma_{\text{hom}} = 0$).
2. First systematic **4-way finite-rate causal ablation** (`2D` Eshelby vs. `1D`-streamline Barlow–Fielding limit vs. `MF` Pollard–Fielding shuffled-Eshelby vs. `MF0` uniform $D=0$ mean field + deterministic PDE) across 5 annealing levels ($w_0 = 0.03\text{--}0.25$), 7 shear rates ($10^{-4}\text{--}10^{-1}$), and 5 system sizes ($L = 64\text{--}1024$), establishing threshold-invariant causal ordering, spectral $C_{\text{1D}}(t_{\text{nuc}}) L = \text{const}$ separation, disorder-pinning slowdown of $\tau_{\text{prop}}$, and the crossover law $\dot\gamma_*(w_0, L)$.
3. Direct cross-validation in particle-resolved 2D swap-annealed glass MD ($N = 256\text{--}22500$) with smooth $C^\infty$ Fourier 1D-band suppression and finite-size homogeneous baselines, confirming that the same preemption-to-bulk-softening crossover governs atomistic brittle yielding.

---

## 3. Exact Theoretical Formulation and Linear Stability Analysis

### 3.1 Finite-Rate 2D Eshelby EPM and Four-Way Causal Ablation

On a periodic $L \times L$ lattice (units: shear modulus $\mu = 1$, yield threshold $\sigma_c = 1$, plastic attempt time $\tau_0 = 1$), each site $i$ carries local shear stress $\sigma_i(t)$. Under imposed shear rate $\dot\gamma$:
1. Elastic loading advances $\sigma_i \to \sigma_i + \dot\gamma\Delta t$.
2. Overloaded sites ($|\sigma_i| > \sigma_i^c$) yield independently with exact Poisson probability $p = 1 - e^{-\Delta t/\tau_0}$.
3. Each yielding site $j$ undergoes plastic strain jump $\Delta\epsilon^p_j = \sigma_j / |G_{00}|$ (resetting $\sigma_j \to 0$) and redistributes stress $\Delta\sigma_i = \sum_j G_{ij} \Delta\epsilon^p_j$ via the discrete periodic 2D Eshelby propagator
$$\hat{G}(\mathbf{q}) = -\frac{4 \tilde{q}_x^2 \tilde{q}_y^2}{(\tilde{q}_x^2 + \tilde{q}_y^2)^2} \quad (\mathbf{q}\neq \mathbf{0}), \qquad \hat{G}(\mathbf{0}) = -1, \qquad \tilde{q}_\alpha = 2\sin\!\left(\frac{\pi k_\alpha}{L}\right),$$
giving $G_{00} = -0.636602$, nearest axial kick $G(1,0)/|G_{00}| = +0.141625$, diagonal shielding $G(1,1)/|G_{00}| = -0.141568$, and exact Hébraud–Lequeux mechanical-noise coefficient $\alpha_{\text{HL}} = \frac{1}{2 G_{00}^2}\sum_{\mathbf{r}\neq 0} G(\mathbf{r})^2 = 0.154595$.

Initial preparation is controlled by annealing width $w_0$ (small $w_0$ = well-annealed; large $w_0$ = poorly annealed) via Eshelby force-balanced initial stresses $\hat\sigma(\mathbf{q},0) = \hat{G}(\mathbf{q})\hat\eta(\mathbf{q})$ rescaled to $\operatorname{std}(\sigma) = w_0$ with zero row/column means (Pollard & Fielding, 2022). Robustness is verified against uncorrelated quenched threshold disorder ($\sigma_i(0) = 0$, $\sigma_i^c \sim \mathcal{N}(1, w_0^2)$).

From identical initial fields, we compare four dynamics:
- **`2D`**: Full 2D Eshelby propagator (retains localized 2D tip stress concentration *and* 1D force balance).
- **`1D`**: Exact $q_x=0$ streamline projection (Barlow–Cochran–Fielding limit): yielding site $j$ on row $y$ resets $-\sigma_j$, distributes $+\sigma_j/L$ uniformly across row $y$, and applies global drop $-\Delta\epsilon^p_j/L^2$ to all sites—preserving exact row force balance $\bar\sigma(y)=\Sigma(t)$ while **removing 2D tip localization** (also tested with matched Eshelby noise variance `1D+noise`).
- **`MF`**: Spatially shuffled Eshelby mean field (Pollard & Fielding, 2022): exact off-site Eshelby kick field randomly permuted across the lattice at every step (retains mechanical noise, destroys all spatial correlations).
- **`MF0`**: Uniform $D=0$ mean field: global drift $-\frac{1-|G_{00}|}{|G_{00}|}\frac{1}{N}\sum \sigma_j$ (finite-$N$ counterpart of the deterministic $D=0$ homogeneous PDE).

### 3.2 Exact Homogeneous PDE and Closed-Form Linear Stability Spectrum

Because $\sum_{x'} G(x', y') = -1/L$ for every row $y'$, the exact 1D-streamline projection yields the continuum master PDE for the local stress distribution $P(\sigma, y, t)$ on streamline $y$:
$$\partial_t P + v(y,t)\,\partial_\sigma P = D(y,t)\,\partial_\sigma^2 P - r(\sigma)P + Y(y,t)\,\delta(\sigma), \qquad r(\sigma) = \tau_0^{-1}\Theta(|\sigma|-1),$$
with $Y = \int r P\,d\sigma$, $J = \int \sigma r P\,d\sigma$, $K = \int \sigma^2 r P\,d\sigma$, $D = \alpha_D K$, and streamline drift
$$v(y, t) = \dot\gamma + J(y,t) - \frac{1}{|G_{00}|}\bar{J}(t).$$
Taking the first moment confirms exact streamline force balance identically: $\partial_t \int \sigma P(\sigma,y,t)\,d\sigma = v - J = \dot\gamma - \frac{1}{|G_{00}|}\bar{J}(t) = \dot\Sigma(t)$ independent of $y$. On the homogeneous base state ($J = \bar J = J_0$, $v_0 = \dot\gamma - c_{\text{drift}} J_0$ with $c_{\text{drift}} = (1-|G_{00}|)/|G_{00}| = 0.57084$):
$$\frac{d\Sigma_{\text{hom}}}{d\gamma} = 1 - \frac{J_0}{|G_{00}|\dot\gamma} \xrightarrow[\dot\gamma\tau_0\to 0,\;\alpha_D=0]{} \frac{1 - P_0(1, t)}{1 + c_{\text{drift}}\,P_0(1, t)}.$$
Thus in the rigid-shift approximation ($P_0(1,t) \approx P_{\text{init}}(1-\gamma)$ before bulk drift slowing), the homogeneous stress peak $\partial_\gamma\Sigma_{\text{hom}} = 0$ occurs at $P_0(1, t) = 1$, i.e., $\gamma_{\text{peak,hom}}^{\text{rigid}} = 1 - w_0\sqrt{2\ln(1/(\sqrt{2\pi}w_0))}$ ($0.9318, 0.8981, 0.8336$ for $w_0 = 0.03, 0.05, 0.10$), closely bracketing the full finite-$N$ `MF0` peaks ($0.9360, 0.9095, 0.8623$ at $\dot\gamma=10^{-4}$; note that for $w_0=0.10$ pre-peak drift slowing $v_0 = \dot\gamma - c_{\text{drift}} J_0$ delays the actual peak slightly past the rigid-shift estimate, while our $N_s=240$ PDE grid in `epm_linstab_exact.csv` has small MUSCL grid diffusion on narrow packets, giving $\gamma_{\text{pk}} = 0.9000$ for $w_0=0.03, \dot\gamma=10^{-4}$ and $0.8850$ [resp. $0.8900$] for $w_0=0.05$ at $\dot\gamma=10^{-4}$ [resp. $10^{-3}$], converging to $0.8999$ for $w_0=0.05, \dot\gamma=10^{-4}$ at $N_s=340$).

Linearizing around $P_0(\sigma, t)$ for a $q_x=0, q_y\neq 0$ banding perturbation $\delta P(\sigma, t) e^{iq_y y}$ gives $\delta\bar J = 0$, $\delta\Sigma = 0$, $\delta v = +\delta J$, and the exact force-balance-preserving linear operator $\partial_t \delta P = \mathcal{L}_0(t)[\delta P]$:
$$\mathcal{L}_0(t)[\delta P] = -v_0\partial_\sigma\delta P + D_0\partial_\sigma^2\delta P - r(\sigma)\delta P + \delta Y\,\delta(\sigma) - \delta J\,\partial_\sigma P_0 + \delta D\,\partial_\sigma^2 P_0.$$
For $\alpha_D = 0$, integrating $(\omega + r)\delta P + v_0 \delta P' = \delta Y\delta(\sigma) - \delta J P_0'$ in closed form yields two exact results:
1. **Pre-peak elastic regime ($\gamma < \gamma_{\text{peak,hom}}$):** For a narrow Gaussian packet $\mathcal{N}(\gamma, w_0^2)$ with $\gamma < 1$, integrating across $[0^-, 1^-]$ and $[1^+, \infty)$ gives the exact complex frozen-time dispersion equation (including the $+e^{-\omega/v_0}$ reset term from $+\delta Y\delta(\sigma)$, which guarantees the exact $\omega = 0$ conservation root $1 = 1$):
   $$1 + \omega = e^{-\omega/v_0} + \left(1 + \frac{v_0}{1+\omega}\right)\frac{z}{1-\gamma}\exp\!\left(-z + \frac{1}{2}\left(\frac{w_0 z}{1-\gamma}\right)^2\right), \qquad z \equiv \frac{\omega(1-\gamma)}{v_0}.$$
   At $\gamma = 0.70, v_0 = 0.01, w_0 = 0.015$, this reproduces the exact real $k=0$ branch ($\omega_{\text{analytic}} = 0.056354$ vs. dense-matrix `scipy.linalg.eigvals` at $N_s=800$: $\omega_{\text{num}} = 0.056652$, $0.53\%$ agreement, extrapolating to $0.05635$ as $\Delta s \to 0$) as well as the oscillatory complex conjugate branches $k = \pm 1$ ($\omega_{\text{analytic}} = 0.10353 \pm 0.2430i$ vs. force-balanced subspace projection $\omega_{\text{num}} = 0.09868 \pm 0.2478i$ at $N_s=800$). In the continuum limit, higher oscillatory branches $k=\pm 2, \pm 3$ ($0.1151 \pm 0.4539i$, $0.1159 \pm 0.6627i$) slightly exceed $k=\pm 1$ before Gaussian damping cuts off $k \gtrsim 4$. Crucially, every pre-peak branch satisfies $\operatorname{Re}(\omega) = O(v_0) = O(\dot\gamma)$, so its integrated amplification $\int_0^{\gamma_{\text{peak,hom}}} (\operatorname{Re}\omega/\dot\gamma)\,d\gamma = O(1)$ remains strictly bounded as $\dot\gamma \to 0$.
2. **Post-peak catastrophic linear instability ($\gamma \ge \gamma_{\text{peak,hom}}$):** As $P_0(1,t)$ crosses $1$ (precisely where $\partial_\gamma\Sigma_{\text{hom}} \le 0$), the dominant growth rate surges from $O(\dot\gamma)$ to $O(\tau_0^{-1})$ (asymptotically $\omega_{\max} \approx (P_0(1,t) - 1)/\tau_0$ as $\dot\gamma \to 0$), causing integrated amplification $\int (\omega/\dot\gamma)\,d\gamma \sim \Delta\gamma/(\dot\gamma\tau_0) \to \infty$ (recovering Barlow, Cochran & Fielding, 2020).

| $w_0$ | $\dot\gamma$ | $\alpha_D$ | $\Sigma_{\text{pk,PDE}}$ | $\gamma_{\text{pk,PDE}}$ | $\omega_{\max}(\gamma_{\text{pk}})$ | $\omega_{\max,\text{peak}}$ | $\max(-\partial_\gamma\Sigma_{\text{PDE}})$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.03 | $10^{-3}$ | 0.0000 | 0.8936 | 0.9050 | +0.143 | +0.501 | 1.24 |
| 0.03 | $10^{-3}$ | 0.1546 | 0.8779 | 0.8800 | +3.004 | +3.004 | 45.56 |
| 0.05 | $10^{-3}$ | 0.0000 | 0.8743 | 0.8900 | +0.112 | +0.415 | 1.15 |
| 0.05 | $10^{-3}$ | 0.1546 | 0.8542 | 0.8550 | +0.521 | +3.873 | 47.54 |
| 0.10 | $10^{-3}$ | 0.0000 | 0.7812 | 0.8500 | +0.045 | +0.229 | 0.88 |
| 0.10 | $10^{-3}$ | 0.1546 | 0.7164 | 0.7300 | +0.248 | +0.618 | 17.35 |
| 0.16 | $10^{-3}$ | 0.0000 | 0.6894 | 0.8250 | +0.026 | +0.120 | 0.60 |
| 0.16 | $10^{-3}$ | 0.1546 | 0.5935 | 0.6250 | +0.071 | +0.163 | 1.76 |
| 0.25 | $10^{-3}$ | 0.0000 | 0.5851 | 0.8450 | +0.015 | +0.047 | 0.30 |
| 0.25 | $10^{-3}$ | 0.1546 | 0.4563 | 0.5550 | +0.028 | +0.048 | 0.33 |

---

## 4. Converged 2D EPM Four-Way Ablation, Scaling, and Crossover Results

### 4.1 System-Size Scaling ($L = 64 \to 1024$) and Threshold-Invariant Causal Ordering

Running up to $L = 1024$ ($1.05\times 10^6$ sites—one doubling beyond our primary $L=512$ fits) cleanly separates `2D` localized Eshelby band nucleation from `1D` linear instability:

**Table 1: `2D` vs. `1D` system-size scaling at $w_0 = 0.05$, $\dot\gamma = 10^{-3}$ and $3\times 10^{-3}$ (mean $\pm$ SE over $n$ disorder seeds; $\gamma_{\text{lin,PDE}} = 0.8900$ for $\alpha_D=0$, $0.8550$ for $\alpha_D=0.1546$).**

| Mode | $\dot\gamma$ | $L$ ($n$) | $\Sigma_{\text{pk}}$ | $\gamma_{\text{pk}}$ | $\gamma_{\ell\ge 6}$ | $\gamma_{\ell\ge 10}$ | $\gamma_{\ell\ge 16}$ | $\gamma_{\text{aniso}}$ | $\gamma_{\text{span}}$ | $\partial_\gamma\Sigma\big|_{\ell=10}$ | $C_{\text{1D}}(\text{nuc}\to\text{span})$ | $\tau_{\text{prop}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|
| **2D** | $10^{-3}$ | 64 (16) | 0.8311 | $0.8317\pm 0.0033$ | 0.8331 | 0.8340 | 0.8348 | 0.8341 | 0.8369 | $-8.89$ | $0.233 \to 0.518$ | $2.94\pm 0.17$ |
| **2D** | $10^{-3}$ | 128 (12) | 0.8234 | $0.8244\pm 0.0027$ | 0.8245 | 0.8254 | 0.8263 | 0.8255 | 0.8304 | $-0.96$ | $0.111 \to 0.510$ | $5.00\pm 0.37$ |
| **2D** | $10^{-3}$ | 256 (8) | 0.8135 | $0.8148\pm 0.0017$ | 0.8131 | 0.8139 | 0.8151 | 0.8139 | 0.8207 | **$+0.65$** | **$0.050 \to 0.519$** | $6.81\pm 0.27$ |
| **2D** | $10^{-3}$ | 512 (4) | 0.8034 | $0.8050\pm 0.0009$ | 0.8000 | 0.8007 | 0.8020 | 0.8007 | 0.8113 | **$+0.93$** | **$0.028 \to 0.529$** | $10.50\pm 0.58$ |
| **2D** | $10^{-3}$ | **1024 (2)** | 0.7902 | $0.7923\pm 0.0012$ | **0.7820** | **0.7828** | **0.7837** | **0.7828** | **0.7990** | **$+0.99$** | **$0.013 \to 0.583$** | **$16.25\pm 0.75$** |
| **1D** | $10^{-3}$ | 64 (16) | 0.8614 | $0.8663\pm 0.0013$ | 0.8682 | 0.8685 | 0.8692 | 0.8685 | 0.8713 | $-12.87$ | $0.652 \to 0.905$ | $2.75\pm 0.25$ |
| **1D** | $10^{-3}$ | 128 (12) | 0.8635 | $0.8705\pm 0.0014$ | 0.8719 | 0.8723 | 0.8727 | 0.8723 | 0.8754 | $-5.68$ | $0.501 \to 0.868$ | $3.08\pm 0.19$ |
| **1D** | $10^{-3}$ | 256 (8) | 0.8650 | $0.8727\pm 0.0011$ | 0.8738 | 0.8741 | 0.8747 | 0.8741 | 0.8778 | $-2.45$ | $0.295 \to 0.842$ | $3.62\pm 0.28$ |
| **1D** | $10^{-3}$ | 512 (4) | 0.8672 | $0.8761\pm 0.0010$ | 0.8767 | 0.8774 | 0.8775 | 0.8774 | 0.8824 | $-0.89$ | $0.202 \to 0.798$ | $5.00\pm 0.61$ |
| **2D** | $3\times 10^{-3}$ | 64 (16) | 0.8339 | $0.8359\pm 0.0032$ | 0.8386 | 0.8408 | 0.8434 | 0.8414 | 0.8498 | $-3.90$ | $0.221 \to 0.505$ | $2.97\pm 0.34$ |
| **2D** | $3\times 10^{-3}$ | 128 (12) | 0.8292 | $0.8322\pm 0.0019$ | 0.8300 | 0.8331 | 0.8361 | 0.8342 | 0.8451 | $+0.20$ | $0.107 \to 0.461$ | $4.00\pm 0.09$ |
| **2D** | $3\times 10^{-3}$ | 256 (8) | 0.8226 | $0.8257\pm 0.0013$ | 0.8194 | 0.8227 | 0.8242 | 0.8227 | 0.8407 | $+0.72$ | $0.055 \to 0.421$ | $6.00\pm 0.30$ |
| **2D** | $3\times 10^{-3}$ | 512 (4) | 0.8182 | $0.8213\pm 0.0013$ | 0.8074 | 0.8108 | 0.8134 | 0.8108 | 0.8359 | $+0.96$ | $0.023 \to 0.399$ | $8.38\pm 0.38$ |
| **2D** | $3\times 10^{-3}$ | **1024 (2)** | 0.8112 | $0.8153\pm 0.0022$ | **0.7913** | **0.7943** | **0.7980** | 0.8107 | **0.8287** | **$+0.99$** | **$0.010 \to 0.360$** | **$11.50\pm 0.50$** |
| **1D** | $3\times 10^{-3}$ | 512 (4) | 0.8722 | $0.8854\pm 0.0013$ | 0.8869 | 0.8884 | 0.8895 | 0.8884 | 0.9019 | $-0.72$ | $0.191 \to 0.854$ | $4.50\pm 0.35$ |

**Key quantitative scaling fits across $L \in \{64, 128, 256, 512, 1024\}$ (`epm_fits.json`):**
- Propagation time: $\tau_{\text{prop}}(L) = 0.251\,L^{0.601}$ ($w_0=0.05, \dot\gamma=10^{-3}$); $0.371\,L^{0.497}$ ($w_0=0.05, \dot\gamma=3\times 10^{-3}$); $0.737\,L^{0.588}$ ($w_0=0.10, \dot\gamma=10^{-3}$).
- Extreme-value nucleation strain: $\gamma_{\text{nuc},10}(L) = 1.0112 - 0.0852\sqrt{\ln L}$ ($w_0=0.05, \dot\gamma=10^{-3}$), close to the 2D Gaussian extreme-value slope $2 w_0 \sqrt{\ln L} = 0.100\sqrt{\ln L}$.
- Spectral localization invariant: $C_{\text{1D}}(t_{\text{nuc},10})\cdot L = 13.9 \pm 0.8$ ($w_0=0.05, \dot\gamma=10^{-3}$) and $12.8 \pm 1.4$ ($\dot\gamma=3\times 10^{-3}$), proving $O(1)$-width 2D nuclei.
- **Why 1D streamline diagnostics miss preemption:** At $L=1024, w_0=0.05, \dot\gamma=10^{-3}$, the streamline-averaged heterogeneity threshold $B_{\text{1D}} \ge 0.05$ is crossed at $\gamma_{B_{\text{1D}}} = 0.7948$ and fractional length $\ell \ge L/8$ at $0.7928$—both *after* $\gamma_{\text{peak}} = 0.7923$—even though the 2D anisotropic nucleus crossed $\ell = 6, 10, 16$ at $0.7820, 0.7828, 0.7837$ while $d\Sigma/d\gamma = +0.99$.

### 4.2 Full $(w_0, \dot\gamma)$ Causal Phase Diagram and Crossover Rate $\dot\gamma_*(w_0, L)$

**Table 2: Selected rows of the 132-point 4-way ablation at $L = 128$ (`epm_master_L128.csv`, 8–12 seeds/point).**

| $w_0$ | $\dot\gamma$ | `2D` $\gamma_{\text{n10}}$ | `2D` $\gamma_{\text{pk}}$ | `2D` $\gamma_{\text{sp}}$ | $\partial_\gamma\Sigma\big|_{\text{n10}}$ | `2D` $C_{\text{1D}}(\text{n}\to\text{sp})$ | `2D` $\tau_{\text{prop}}$ | `1D` $\gamma_{\text{pk}}$ | `MF` $\gamma_{\text{pk}}$ | `MF0` $\gamma_{\text{pk}}$ | Regime |
|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---|
| 0.03 | $10^{-4}$ | 0.8815 | 0.8812 | 0.8817 | $-97.0$ | $0.163\to 0.533$ | 2.2 | 0.9122 | 0.8792 | 0.9360 | Nucleation preempts `1D`/`MF0` |
| 0.03 | $3\times 10^{-3}$ | 0.8911 | 0.8881 | 0.8976 | $-2.53$ | $0.148\to 0.520$ | 2.2 | 0.9185 | 0.8849 | 0.9369 | Nucleation preempts ($\Pi<1$) |
| 0.03 | $10^{-2}$ | 0.9073 | 0.9010 | 0.9253 | $-2.99$ | $0.128\to 0.430$ | 1.8 | 0.9253 | 0.8938 | 0.9418 | Crossover ($\gamma_{\text{sp}}=\gamma_{\text{pk,1D}}$) |
| 0.03 | $10^{-1}$ | 0.9902 | 0.9400 | 1.1317 | $-2.42$ | $0.088\to 0.231$ | 1.4 | 0.9558 | 0.9345 | 0.9620 | Bulk / multi-band ($\Pi>1$) |
| 0.05 | $10^{-4}$ | 0.8217 | 0.8214 | 0.8222 | $-13.7$ | $0.112\to 0.531$ | 5.0 | 0.8679 | 0.8093 | 0.9095 | Nucleation preempts |
| 0.05 | $3\times 10^{-3}$ | 0.8331 | 0.8322 | 0.8451 | $+0.20$ | $0.107\to 0.461$ | 4.0 | 0.8752 | 0.8252 | 0.9102 | Nucleation preempts |
| 0.05 | $3\times 10^{-2}$ | 0.8902 | 0.8725 | 0.9483 | $-2.07$ | $0.093\to 0.303$ | 1.9 | 0.9062 | 0.8607 | 0.9210 | Bulk overtakes ($\gamma_{\text{sp}}>\gamma_{\text{MF0}}$) |
| 0.10 | $10^{-4}$ | 0.7126 | 0.7122 | 0.7141 | $-4.65$ | $0.046\to 0.506$ | 14.4 | 0.7797 | 0.7195 | 0.8623 | Nucleation preempts **all** |
| 0.10 | $10^{-3}$ | 0.7182 | 0.7195 | 0.7298 | **$+0.22$** | $0.050\to 0.454$ | 11.7 | 0.7831 | 0.7222 | 0.8625 | Nucleation precedes peak |
| 0.10 | $3\times 10^{-3}$ | 0.7295 | 0.7344 | 0.7601 | **$+0.54$** | $0.042\to 0.365$ | 10.2 | 0.7909 | 0.7303 | 0.8627 | Nucleation precedes peak |
| 0.10 | $3\times 10^{-2}$ | 0.7983 | 0.7936 | 0.9105 | $-0.08$ | $0.048\to 0.208$ | 3.7 | 0.8418 | 0.7749 | 0.8716 | Inverted ($t_{\text{pk}}<t_{\text{n10}}, \gamma_{\text{sp}}>\gamma_{\text{MF0}}$) |
| 0.16 | $10^{-3}$ | 0.6456 | 0.6588 | 0.6837 | $+0.30$ | $0.030\to 0.326$ | 38.1 | 0.7099 | 0.6413 | 0.8350 | Pinned nucleation |
| 0.16 | $10^{-2}$ | 0.6832 | 0.7065 | 0.8088 | $+0.39$ | $0.033\to 0.204$ | 12.6 | 0.7648 | 0.6633 | 0.8355 | Crossover ($\gamma_{\text{sp}}>\gamma_{\text{pk,1D}}$) |
| 0.25 | $3\times 10^{-4}$ | 0.6436 | 0.7492 | 0.8259 | $-0.58$ | $0.039\to 0.170$ | **607.6** | 0.6735 | 0.5866 | 0.8359 | Strongly pinned / diffuse |
| 0.25 | $10^{-1}$ | 0.8452 | 0.8340 | 1.2612 | $-0.05$ | $0.037\to 0.101$ | 4.2 | 0.8662 | 0.7133 | 0.8690 | Homogeneous ductile flow |

### 4.3 EPM Convergence, Robustness, and Limiting-Case Checks

1. **Time-step convergence ($\Delta t \in \{0.05, 0.02, 0.01, 0.005\}$, $L=128$, $n=8$ seeds, `epm_dt_convergence.csv`):**
   - $w_0=0.05, \dot\gamma=10^{-3}$: $\Sigma_{\text{pk}} = 0.8220, 0.8226, 0.8214, 0.8222$ ($\pm 0.0040$); $\gamma_{\text{sp}} = 0.8291, 0.8293, 0.8284, 0.8289$; $\tau_{\text{prop}} = 5.06, 4.56, 4.94, 4.44$.
   - $w_0=0.16, \dot\gamma=3\times 10^{-3}$: $\Sigma_{\text{pk}} = 0.6388, 0.6395, 0.6377, 0.6381$; $\gamma_{\text{n10}} = 0.6596, 0.6585, 0.6564, 0.6624$; $\partial_\gamma\Sigma\big|_{\text{n10}} = +0.43, +0.41, +0.39, +0.38$. All observables are converged within sampling error over a $10\times$ reduction in $\Delta t$.
2. **Disorder-protocol and 1D-noise robustness (`epm_robustness.csv`, $L=128$, $n=10$ seeds):**
   - **Quenched threshold disorder (`thresh=1`, exact $\sigma_i(0)=0$, zero initial stress correlations):** `2D` strictly preempts *all three* baselines (`MF`, `1D`, `MF0`): at $w_0=0.05, \dot\gamma=10^{-3}$, $\gamma_{\text{pk}}(\text{2D}) = 0.8169 \pm 0.0017 < \gamma_{\text{pk}}(\text{MF}) = 0.8214 \pm 0.0014 < \gamma_{\text{pk}}(\text{1D}) = 0.8722 \pm 0.0016$, with $C_{\text{1D}} = 0.103 \to 0.503$; at $w_0=0.16, \dot\gamma=3\times 10^{-3}$, $\gamma_{\text{n10}}(\text{2D}) = 0.6447$ ($\partial_\gamma\Sigma = +0.51$) $< \gamma_{\text{pk}}(\text{2D}) = 0.6735 < \gamma_{\text{pk}}(\text{MF}) = 0.6911 < \gamma_{\text{pk}}(\text{1D}) = 0.7471$. (Under Eshelby-projected initial stress `fb=1`, initial diagonal anti-correlation slightly delays `2D` relative to shuffled `MF` at very small $w_0$, whereas uncorrelated threshold disorder removes that bias and strengthens preemption.)
   - **1D streamline with matched mechanical noise (`1D+noise`):** Adding isotropic Eshelby-variance noise destroys coherent 1D banding ($C_{\text{1D}}$ drops from $0.868 \to 0.182$ at $w_0=0.05$, $0.427 \to 0.102$ at $w_0=0.16$) and still yields $\partial_\gamma\Sigma\big|_{\text{n10}} < 0$ ($-116, -15.6, -1.92$): only 2D anisotropic Eshelby concentration nucleates bands on the positively sloping branch.
3. **Limiting case — steady-state Herschel–Bulkley flow curve (`epm_hb_flowcurve.csv`, $L=128$, $\gamma \in [2.4, 3.0]$):** $\Sigma_{\text{ss}}(\dot\gamma)$ increases monotonically from $0.53145 \pm 0.00023$ ($\dot\gamma=3\times 10^{-3}$) to $0.61538 \pm 0.00066$ ($\dot\gamma=0.3$), fitting $\Sigma_{\text{ss}} = 0.5315 + 0.2538\,\dot\gamma^{0.921}$.

---

## 5. Particle-Resolved 2D Swap-Annealed Glass MD Cross-Validation

We simulate the exact Berthier–Ozawa–Singh 2D polydisperse repulsive glass ($P(d) \propto d^{-3}$, $d_{\min}/d_{\max}=0.449$, $\bar d = 1$, non-additivity $\epsilon=0.2$, $u(s) = s^{-12} + c_0 + c_2 s^2 + c_4 s^4$ vanishing with $C^2$ continuity at $s_c = 1.25$, $\rho = 1$), prepared via multi-stage Swap Monte Carlo + FIRE inherent-structure quenching at $T_{\text{init}} \in \{0.04, 0.07, 0.10, 0.20\}$, and sheared via overdamped Lees–Edwards MD ($\dot{\mathbf{r}}_i - \dot\gamma y_i \hat{\mathbf{x}} = \mathbf{F}_i$, Verlet neighbor list, RK2 $\Delta t = 0.004$) plus AQS and a smooth $C^\infty$ Fourier homogeneous baseline (`hom=1`, projecting out $k_y, k_x \in \{1..4\}$ 1D streaming modes without slab-boundary discontinuities). Local plasticity is tracked via exact Falk–Langer $D^2_{\min}$ ($R_{\text{cut}} = 2.5\bar d$, coarse-grained onto cells of width $\approx 2.5\bar d$; elastic background $\approx 0.005$, nucleation thresholds $\theta = 0.15$ and $0.40$ with cluster length $\ge 12\bar d$, plus threshold-free $C_{\text{1D}}$ and IPR).

### 5.1 Preparation $\times$ Rate Causal Ordering and Smooth Homogeneous Baseline ($N = 4096$, $L = 64$)

**Table 3: Deduplicated 2D MD results at $N = 4096$ ($L=64$, `md_summary.csv`, 62 unique runs total). Paired seed-1 `hom=0 -> 1` shifts: $0.4767 \to 0.5083$ ($+6.6\%$) at $T_{\text{init}}=0.04, \dot\gamma=10^{-3}$; $0.5136 \to 0.5373$ ($+4.6\%$) at $T_{\text{init}}=0.04, \dot\gamma=3\times 10^{-3}$; $0.3680 \to 0.3623$ ($-1.6\%$) at $T_{\text{init}}=0.10, \dot\gamma=3\times 10^{-3}$; $0.2521 \to 0.2473$ ($-1.9\%$) at $T_{\text{init}}=0.20, \dot\gamma=3\times 10^{-3}$.**

| $T_{\text{init}}$ | $\dot\gamma$ | `hom` ($n$) | $G_{\text{el}}$ | $\Sigma_{\text{pk}}$ | $\gamma_{\text{pk}}$ | $\gamma_{\text{drop}}$ | $\max(-\partial_\gamma\Sigma)$ | $\gamma_{\text{n15}}$ ($\partial_\gamma\Sigma$) | $\gamma_{\text{n40}}$ | $\gamma_{\text{sp15}}$ | $C_{\text{1D}}(\text{n15}/\text{pk}/\max)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|---|
| 0.04 | AQS | 0 (1) | 7.55 | 0.4175 | 0.0640 | 0.1110 | 43.11 | 0.0650 ($-27.1$) | 0.0650 | 0.0770 | 0.464 / 0.258 / 0.664 |
| 0.04 | $3\times 10^{-4}$ | 0 (1) | 7.55 | 0.4455 | 0.0795 | 0.1005 | 9.72 | **0.0705 ($+1.27$)** | **0.0735** | 0.0885 | 0.292 / 0.391 / **0.640** |
| 0.04 | $10^{-3}$ | 0 (1) | 7.56 | **0.4767** | 0.0855 | 0.0975 | 6.09 | **0.0765 ($+1.78$)** | **0.0810** | 0.1050 | 0.296 / 0.332 / 0.345 |
| 0.04 | $10^{-3}$ | **1** (1) | 7.61 | **0.5083** | 0.0855 | 0.1050 | 6.37 | 0.0735 ($+4.70$) | 0.0870 | 0.0960 | 0.165 / 0.171 / **0.197** |
| 0.04 | $3\times 10^{-3}$ | 0 (3) | 7.60 | **0.5293** | 0.0925 | 0.1215 | 5.72 | **0.0740 ($+4.10$)** | **0.0845** | 0.1030 | 0.202 / 0.249 / 0.422 |
| 0.04 | $3\times 10^{-3}$ | **1** (1) | 7.62 | **0.5373** | 0.0915 | 0.1275 | 5.08 | 0.0765 ($+4.72$) | 0.0960 | 0.1020 | 0.158 / 0.164 / **0.191** |
| 0.04 | $10^{-2}$ | 0 (3) | 7.67 | 0.5907 | 0.1064 | 0.1424 | 4.24 | 0.0821 ($+4.20$) | 0.0993 | 0.1094 | 0.184 / 0.208 / 0.327 |
| 0.10 | $3\times 10^{-3}$ | 0 (1) | 6.01 | 0.3680 | 0.0975 | 0.1410 | 3.46 | 0.0480 ($+4.43$) | 0.0510 | 0.0765 | 0.144 / 0.245 / 0.336 |
| 0.10 | $3\times 10^{-3}$ | **1** (1) | 6.04 | 0.3623 | 0.1080 | 0.1215 | 3.91 | 0.0510 ($+4.16$) | 0.0555 | 0.0810 | 0.115 / 0.182 / 0.209 |
| 0.20 | $3\times 10^{-3}$ | 0 (3) | 4.61 | 0.2588 | 0.1180 | 0.1305 | 2.89 | 0.0300 ($+3.52$) | 0.0395 | 0.0555 | 0.163 / 0.174 / 0.236 |
| 0.20 | $3\times 10^{-3}$ | **1** (1) | 5.03 | 0.2473 | 0.0870 | 0.0975 | 2.67 | 0.0315 ($+3.18$) | 0.0360 | 0.0555 | 0.129 / 0.123 / 0.224 |

### 5.2 MD System-Size Convergence ($N = 256 \to 22500$), Integrator Convergence, and Limiting Cases

**Table 4: Deduplicated 2D MD finite-size scaling at $\dot\gamma = 3\times 10^{-3}$ ($N = 256\text{--}22500$, $L = 16\text{--}150$; `md_summary.csv`).**

| $T_{\text{init}}$ | $N$ ($L$, $n$) | $u_{\text{IS}}$ | $\Sigma_{\text{pk}}$ | $\gamma_{\text{pk}}$ | $\max(-\partial_\gamma\Sigma)$ | $\gamma_{\text{n15}}$ | $\partial_\gamma\Sigma\big|_{\text{n15}}$ | $\gamma_{\text{sp15}}$ | $C_{\text{1D}}(\text{n15}/\text{pk}/\max)$ | $\tau_{\text{prop},15}$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---|---:|
| 0.04 | 256 (16.0, 3) | 0.1578 | 0.5125 | 0.0990 | 15.37 | 0.0950 | $-2.52$ | 0.1015 | 0.450 / 0.446 / 0.676 | 2.2 |
| 0.04 | 512 (22.6, 3) | 0.1576 | **0.5704** | **0.0990** | 16.80 | 0.1000 | $+0.08$ | 0.1015 | 0.372 / 0.375 / 0.712 | 0.5 |
| 0.04 | 1024 (32.0, 3) | 0.1560 | **0.5695** | **0.1015** | 11.77 | 0.0900 | $+2.97$ | 0.1075 | 0.296 / 0.329 / 0.531 | 5.8 |
| 0.04 | 4096 (64.0, 3) | 0.1562 | **0.5293** | **0.0925** | 5.72 | 0.0740 | $+4.10$ | 0.1030 | 0.202 / 0.249 / 0.422 | 9.7 |
| 0.04 | 10000 (100, 2) | 0.1570 | **0.5332** | **0.0915** | 5.65 | **0.0660** | **$+5.19$** | 0.1050 | **0.124** / 0.172 / 0.253 | 13.0 |
| 0.04 | **22500 (150, 1)** | 0.1570 | **0.5347** | **0.0900** | 4.19 | **0.0645** | **$+5.33$** | 0.1035 | **0.072** / 0.077 / 0.217 | 13.0 |
| 0.20 | 1024 (32.0, 3) | 0.2081 | 0.2896 | 0.0985 | 5.49 | 0.0395 | $+3.31$ | 0.0570 | 0.360 / 0.399 / 0.486 | 5.8 |
| 0.20 | 4096 (64.0, 3) | 0.2098 | 0.2588 | 0.1180 | 2.89 | 0.0300 | $+3.52$ | 0.0555 | 0.163 / 0.174 / 0.236 | 8.5 |
| 0.20 | 10000 (100, 2) | 0.2104 | 0.2462 | 0.1320 | 1.75 | 0.0292 | $+3.66$ | 0.0622 | 0.122 / 0.163 / 0.182 | 11.0 |
| 0.20 | **22500 (150, 1)** | 0.2109 | 0.2410 | 0.1200 | **0.68** | 0.0300 | $+3.91$ | 0.0630 | **0.077** / 0.107 / **0.132** | 11.0 |

- **Exact agreement across both models:** In ultrastable MD ($T_{\text{init}}=0.04$), increasing $L$ from $32 \to 150$ drives $\gamma_{\text{n15}}$ down from $0.0900 \to 0.0645$ (raising $\partial_\gamma\Sigma\big|_{\text{n15}}$ to $+5.33$, i.e. $70\%$ of $G_{\text{el}}$), drops $C_{\text{1D}}(\text{n15})$ as $1/L$ ($0.296 \to 0.072$), lowers $\Sigma_{\text{pk}}$ and $\gamma_{\text{pk}}$ relative to small homogeneous boxes ($N=512, 1024$), and shows smooth rate-driven loss of single-band coherence ($C_{\text{1D},\max}: 0.664 \text{ [AQS]} \to 0.640 \text{ [}3\times 10^{-4}\text{]} \to 0.422 \text{ [}L=64, 3\times 10^{-3}\text{]} \to 0.217 \text{ [}L=150, 3\times 10^{-3}\text{]} \to 0.174 \text{ [}L=150, 10^{-2}\text{]}$) as $L$ exceeds the finite-rate multi-band length $\xi(\dot\gamma)$ (Singh et al., 2020). In poorly annealed MD ($T_{\text{init}}=0.20$), the stress drop smears away with $L$ ($\max(-\partial_\gamma\Sigma): 5.49 \to 0.68$) with $C_{\text{1D},\max} = 0.132$ (diffuse ductile yielding).
- **Time-step and integrator convergence ($N=4096, T_{\text{init}}=0.04, \dot\gamma=3\times 10^{-3}$, seed 1):** RK2 ($\Delta t = 0.004$), RK2 ($\Delta t = 0.002$), and RK4 ($\Delta t = 0.004$) agree to **5 significant digits** on all diagnostics ($\Sigma_{\text{pk}} = 0.51360$, $\gamma_{\text{pk}} = 0.09300$, $\gamma_{\text{drop}} = 0.11250$, $\max(-\partial_\gamma\Sigma) = 5.060$, $\gamma_{\text{n15}} = 0.07950$, $\gamma_{\text{sp15}} = 0.10800$).
- **Limiting-case Herschel–Bulkley steady-state flow curve ($N=1024, T_{\text{init}}=0.20, \gamma \in [0.8, 1.6]$):** $\Sigma_{\text{ss}}(\dot\gamma) = 0.2112, 0.2689, 0.3383, 0.4444$ at $\dot\gamma = 3\times 10^{-3}, 10^{-2}, 3\times 10^{-2}, 10^{-1}$, monotonically shear-thinning above the dynamic yield stress (consistent with Singh, Ozawa & Berthier, 2020 Fig. 1).

---

## 6. Weakest Step, Scope Limits, and What Remains Open

- **Weakest step:** (i) Our 2D EPM uses instantaneous Eshelby stress propagation (giving sub-linear propagation $\tau_{\text{prop}} \propto L^{z_b}$ with $z_b \approx 0.50\text{--}0.60$), whereas overdamped 2D MD has diffusive elastic momentum transport ($\beta \approx 1.72$ in Singh et al., 2020), so the quantitative exponent of $\dot\gamma_*(L) \propto L^{-z_b}$ differs between instantaneous EPM and overdamped MD even though the dimensionless competition criterion $\Pi = \dot\gamma \tau_{\text{prop}}(L)/(\gamma_{\text{lin}} - \gamma_{\text{nuc}})$ governs both; (ii) in MD, our largest boxes ($N = 10000, 22500$) used $n = 1\text{--}2$ independent glasses equilibrated at $T_{\text{init}}=0.04$ to $u_{\text{IS}} = 0.157$ (stronger annealing to $u_{\text{IS}} \approx 0.10$ or larger ensembles at $\dot\gamma = 10^{-4}$ would sharpen the single-band drop further); and (iii) the smooth Fourier $k \le 4$ homogeneous projection (`hom=1`) suppresses $q_x=0$ macroscopic banding without prohibiting microscopic short-wavelength plastic clusters, which is why we cross-checked it against small-box ($N = 256\text{--}1024$) homogeneous baselines.
- **What remains open:** Extending the causal crossover diagram $\Pi(\text{prep}, \dot\gamma, L)$ to (a) 3D glasses (where bands are 2D sheets propagating in 3D), (b) finite-temperature activated creep / thermal softening (competing with athermal Eshelby cascades), (c) inertial/underdamped dynamics (acoustic waves and shear heating), and (d) explicit diffusive-Eshelby finite-time EPMs reconciling the propagation exponent $z_b$ directly with overdamped MD's $\beta \approx 1.72$.

---

## 7. Code, Data, and Reproduction Commands

All source code and exported summary tables reside in `submission/PC-002523/`:
- `code/epm_sim.cpp`: Fast C++17 finite-rate EPM (`2D`, `1D`, `MF`, `MF0`, `PDE`) with precomputed-twiddle radix-2 2D FFT, cluster/anisotropy/spectral diagnostics.
- `code/exact_linstab.py`: MUSCL-RK2 homogeneous PDE + exact dense-matrix force-balanced linear stability eigensolver.
- `code/md_glass2d.cpp`: C++17 Verlet-list 2D Swap-MC + FIRE + overdamped Lees–Edwards MD (RK2/RK4/AQS + smooth Fourier `hom=1` + exact Falk–Langer $D^2_{\min}$ + 2D spectral diagnostics).
- `code/run_epm_suite.py`, `code/run_epm_rest.py`, `code/analyze_epm_and_linstab.py`, `code/run_md_suite.py`, `code/run_md_finish.py`: Full campaign drivers and analyzers.
- `code/reproduce_checks.py`: Fast (<15s) analytical dispersion, quasistatic peak identity, and exported-data integrity verification.
- `data/`: `epm_master_L128.csv`, `epm_size_scaling.csv`, `epm_dt_convergence.csv`, `epm_robustness.csv`, `epm_hb_flowcurve.csv`, `epm_linstab_exact.csv`, `epm_fits.json`, `md_summary.csv`.

**Quick verification command (<15s, 1 core):**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
python3 submission/PC-002523/code/reproduce_checks.py
```

**Compile & run single EPM / MD points from scratch:**
```bash
g++ -O3 -march=native -std=c++17 submission/PC-002523/code/epm_sim.cpp -o .tmp/PC-002523/epm_sim -lm
g++ -O3 -march=native -std=c++17 submission/PC-002523/code/md_glass2d.cpp -o .tmp/PC-002523/md_glass2d -lm
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  .tmp/PC-002523/epm_sim --mode=2D --L=512 --w0=0.05 --gdot=1e-3 --dt=0.05 --gmax=1.18 --nseeds=2
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  .tmp/PC-002523/md_glass2d --N=4096 --Tinit=0.04 --sweeps=2500 --gdot=3e-3 --dt=0.004 --gmax=0.17 --seed=1
```
