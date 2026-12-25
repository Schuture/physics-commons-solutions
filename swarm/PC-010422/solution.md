# PC-010422: Macroscopic Localization at Radiation-Allowed Diósi–Penrose Cutoffs

## Executive Summary

Working strictly in **one stated normalization**—the **Diósi normalization**—with exact Gaussian-smeared Newtonian self-energy integrals evaluated via the Schwinger and Fourier representations, we determine whether a radiation-allowed interval of the Markovian Diósi–Penrose (DP) cutoff $R_0$ survives across a comprehensive spectrum of detector records, macroscopic pointers, and human-perception criteria:

- **Lower bound (radiation searches, converted to Diósi normalization):** XENONnT (*Phys. Rev. Lett.* **136**, 120201 (2026), arXiv:2506.05507) sets the strongest limit, **$R_0 > 4.5 \times 10^{-10}\text{ m}$ (95% C.L.)** ($4.9 \times 10^{-10}\text{ m}$ at 90% C.L.), **already in Diósi normalization** (independently verified against XENONnT's CSL limit with rate ratio $0.975$ and best-fit rate $44.5$ vs $50\text{ events/(t}\cdot\text{y)}$). Majorana (2022/2023) converts from the $8\pi$-larger convention to $R_0 > (8.67 \pm 0.10) \times 10^{-11}\text{ m}$ (95% C.L.), and Gran Sasso / LNGS (Donadi et al. 2021) converts to $R_0 > 1.84 \times 10^{-11}\text{ m}$ (95% posterior probability)—we flag that Curceanu et al. (*Quantum Rep.* **8**, 131 (2026)) converted Majorana ($8.7\times 10^{-11}\text{ m}$) but left Gran Sasso unconverted ($5.4\times 10^{-11}\text{ m}$) in Fig. 1 and Sec. 4.2.
- **Universal geometry- and lattice-independent no-go bound:** For any two equal-mass nonnegative density distributions $\rho_1, \rho_2$ with moved mass $M_{\mathrm{diff}} = \frac{1}{2}\|\rho_1 - \rho_2\|_{L^1}$ and Kantorovich–Rubinstein ($W_1$) transport distance $W_1(\rho_1,\rho_2)$,
  $$E_{\mathrm{DP}}(R_0) \le \min\!\left(\frac{G M_{\mathrm{diff}}^2}{\sqrt{\pi}\,R_0},\; \frac{G W_1^2}{12\sqrt{\pi}\,R_0^3}\right) \qquad \forall\, R_0 > 0.$$
  At $R_0 \ge 4.5 \times 10^{-10}\text{ m}$, requiring $\tau \le 0.01\text{ s}$ ($0.1\text{ s}$) strictly forces $M_{\mathrm{diff}} \ge 3.55\times 10^{-16}\text{ kg}$ ($1.12\times 10^{-16}\text{ kg}$) and $W_1 \ge 5.53\times 10^{-25}\text{ kg}\cdot\text{m}$ ($1.75\times 10^{-25}\text{ kg}\cdot\text{m}$).
- **Atomic-lattice granularity is exponentially extinguished at $R_0 \ge 4.5\text{ Å}$:** By Poisson summation, crystalline Bragg terms are suppressed by $e^{-G_{\min}^2 R_{\mathrm{eff}}^2}$, yielding Bragg-to-continuum ratios of $6.5\times 10^{-36}$ (diamond Si), $5.3\times 10^{-80}$ (FCC Cu), $6.2\times 10^{-63}$ (FCC Au), and $7.7\times 10^{-32}$ (AB graphite, allowed $(002)$ peak). For liquid water (Percus–Yevick hard-sphere $S(k)$), the granularity correction is $6.5\times 10^{-5}$. Consequently, **all crystalline nuclear-granularity enhancements** (including Quandt-Wiese's $93\text{ ms}$ parameter-free SPAD capacitor) vanish at radiation-allowed $R_0$, and the continuum density governs every solid and liquid record.
- **Core answer (interval of allowed $R_0$):** Whether a radiation-allowed window exists depends sharply on **which physical record must become definite**:
  1. **Empty window** for *all* purely electronic/superconducting detector records, isolated capacitor-biased SPADs, photon-recoil optomechanical mirrors, thin graphene monolayers up to $L < 464.5\ \mu\text{m}$, latent photographic images, and ionic retinal/cortical neural signaling:
     - Transmon (1 Cooper pair, $200\ \mu\text{m}$): $\tau(4.5\text{ Å}) = 3.80\times 10^{26}\text{ s}$ (**EMPTY**).
     - Flux qubit / SQUID ($1\ \mu\text{A}, 100\text{ pH}$; $\Delta\rho = 0$ in Newtonian DP, magnetic-energy bound $\Delta E_B/c^2$): $\ge 4.07\times 10^{45}\text{ s}$ (**EMPTY**).
     - PMT ($10^7 e^-, 5\text{ cm}$), SPAD avalanche ($10^8 e^-, 70\ \mu\text{m}$), XENONnT 10 keV ER (thermal + $730\,e^-$), SNSPD NbN hotspot, DRAM/CMOS $10\text{ fF}$ pixel, DAQ $1\ \mu\text{F}$ capacitor: $1.65\times 10^2$ to $1.91\times 10^{15}\text{ s}$ (**EMPTY**).
     - Quandt-Wiese (2026) isolated capacitor-biased SPAD: $\tau(4.5\text{ Å}) = 22.6\text{ s}$ (rounded $\Delta d = 0.3\times 10^{-3}\text{ Å}$) or $28.5\text{ s}$ (unrounded $\Delta d = 0.267\times 10^{-3}\text{ Å}$ at $435\text{ V}$), rising as $R_0^5$ above $R_0 \sim 7\text{ cm}$ (**EMPTY** for $\tau \le 0.01\text{ s}$ and $1\text{ s}$).
     - Graphene monolayer (converted from Figurato et al. 2024's $8\pi$-larger rate): $L=25\ \mu\text{m}$ gives $\tau(4.5\text{ Å}) = 64.1\text{ s}$ (**EMPTY**; still $58.7\text{ s}$ as $d\to\infty$); $L=246\ \mu\text{m}$ gives $\tau(4.5\text{ Å}) = 0.0673\text{ s}$ (**EMPTY** at $\tau \le 0.01\text{ s}$). The exact monolayer threshold in Diósi normalization is **$L_{\min} = 464.5\ \mu\text{m}$** ($N = 8.23\times 10^{12}$ atoms), not $246\ \mu\text{m}$ (and $1.80\ \mu\text{m}$ vs $0.94\ \mu\text{m}$ for a 3D graphite cube).
     - Marshall–Simon–Penrose–Bouwmeester (2003) $10\ \mu\text{m}$ Si cube at realistic photon-recoil displacement $d = 10^{-13}\text{ m}$: $\tau(4.5\text{ Å}) = 1.39\times 10^{10}\text{ s}$ (**EMPTY**).
     - Human 6-photon retinal rod cascade (Bassi–Deckert–Ferialdi 2010): $\tau \ge 1.80\times 10^5\text{ s}$ (**EMPTY**); $10^7$ separated cortical neurons firing one $\mathrm{Na}^+$ spike across $5\text{ nm}$ bilayers: $\tau(4.5\text{ Å}) = 3.84\times 10^4\text{ s}$ (**EMPTY**).
     - Photographic latent image ($100\text{ Ag}$ atoms, $100\text{ nm}$): $\tau(4.5\text{ Å}) = 3.96\times 10^{12}\text{ s}$ (**EMPTY**); developed $0.5\ \mu\text{m}$ Ag grain: $\tau = 37.4\text{ ms}$ (**EMPTY** at $0.01\text{ s}$; $(4.5\times 10^{-10}, 3.12\times 10^{-7}]\text{ m}$ at $0.1\text{ s}$).
  2. **Non-empty window** for *macroscopic mechanical, fluid/thermodynamic, or bulk-3D-visible detector records* (all upper ends are insensitive to $R_{0,\min}$ because $\tau$ stays far below $\tau_{\max}$ across the plateau):
     - **Speculative cortical mechanical signal** ($10^7$ neurons, $1\text{ nm}$ bilayer swelling, $\tau \le 0.1\text{ s}$): $(4.5\times 10^{-10},\; 1.71\times 10^{-7}]\text{ m}$ (note caveats below).
     - **Salart et al. (2008) 2 mg mirror** ($3\times 2\times 0.15\text{ mm}^3$, $d=12.6\text{ nm}$ along thickness; exact rectangular block gives $\tau(4.5\text{ Å}) = 0.414\ \mu\text{s}$ vs $1.07\ \mu\text{s}$ in their equal-volume sphere formula): **$(4.5\times 10^{-10},\; 7.64\times 10^{-5}]\text{ m}$** for $\tau \le 1\ \mu\text{s}$ (empty at $100$ e-folds), **$(4.5\times 10^{-10},\; 9.42\times 10^{-4}]\text{ m}$** for $\tau \le 60\ \mu\text{s}$ (18 km light-travel time), **$(4.5\times 10^{-10},\; 5.72\times 10^{-3}]\text{ m}$** for $\tau \le 0.01\text{ s}$.
     - **Quandt-Wiese (2026) piezo + 2 mg $\mathrm{SiO}_2$ mirror** ($R=1.5\text{ mm}$, $11\text{ mg}$ PZT + $1.87\text{ mg}$ $\mathrm{SiO}_2$): exact disk (including the finite-radius piezo–mirror cross term, which lowers $E_{\mathrm{DP}}$ by $23.1\%$ relative to QW Eq. (37) and shifts $T_G$ from $0.603\ \mu\text{s}$ at $\Delta s = 53.9\text{ Å}$ to $0.667\ \mu\text{s}$ at $57.8\text{ Å}$) gives **$(4.5\times 10^{-10},\; 1.17\times 10^{-4}]\text{ m}$** (time-integrated $T_G \le 1\ \mu\text{s}$) and **$(4.5\times 10^{-10},\; 1.08\times 10^{-2}]\text{ m}$** ($T_G \le 0.01\text{ s}$).
     - **Wilson cloud-chamber water droplet** ($a = 10\ \mu\text{m}$ condensing from saturated $20^\circ\text{C}$ vapor, exact zero-dipole $R_0^{-5}$ tail; $\tau \le 0.01\text{ s}$): **$(4.5\times 10^{-10},\; 3.34\times 10^{-4}]\text{ m}$** ($7.10\times 10^{-5}\text{ m}$ for $a=5\ \mu\text{m}$; EMPTY for $a=1\ \mu\text{m}$).
     - **3D barely-visible $25\ \mu\text{m}$ cube** ($d = 100\ \mu\text{m}$, $\tau \le 0.01\text{ s}$): **$(4.5\times 10^{-10},\; 8.99\times 10^{-4}]\text{ m}$** (water), **$1.55\times 10^{-3}\text{ m}$** (graphite), **$6.47\times 10^{-3}\text{ m}$** (gold).
     - **Glaser $\mathrm{LH}_2$ bubble chamber** ($a = 100\ \mu\text{m}$, $R_{\mathrm{ch}} = 0.1\text{ m}$, $\tau \le 0.01\text{ s}$): **$(4.5\times 10^{-10},\; 0.199]\text{ m}$**, obeying the analytical chamber-wall scaling $R_{0,\max} \propto R_{\mathrm{ch}}^{4/5}$ ($0.0317\text{ m}$ at $R_{\mathrm{ch}}=1\text{ cm}$, $1.23\text{ m}$ at $R_{\mathrm{ch}}=1\text{ m}$).
     - **Classical macroscopic pointer / relay** ($10\text{ mg}$ armature moving $0.1\text{ mm}$, or $1\text{ mg}$ needle moving $1\text{ mm}$; both $Md = 10^{-9}\text{ kg}\cdot\text{m}$; $\tau \le 0.01\text{ s}$): **$(4.5\times 10^{-10},\; 6.68]\text{ m}$** ($1.44\text{ m}$ at $100$ e-folds).

**Recommended physically justified answer:** Requiring localization of the **classical macroscopic record** that terminates an actual measurement in standard laboratory or historical particle-physics detectors—a barely-visible 3D body ($25\ \mu\text{m}$ water/graphite cube), a $10\ \mu\text{m}$ cloud-chamber droplet, or a piezo-driven $2\text{ mg}$ mirror within $\tau \le 1\ \mu\text{s}$–$10\text{ ms}$—yields a **non-empty** Markovian DP window starting at **$4.5\times 10^{-10}\text{ m}$** (XENONnT 95% C.L.) and ending between **$R_{0,\max} \approx 7.6\times 10^{-5}\text{ m}$** (Salart 2 mg mirror, $1\ \mu\text{s}$) and **$1.6\times 10^{-3}\text{ m}$** ($25\ \mu\text{m}$ graphite cube, $10\text{ ms}$) (up to $\sim 0.2\text{–}6.7\text{ m}$ for bubble-chamber/relay records), **whereas** if one demands collapse at the **electronic readout, isolated SPAD, photon-recoil mirror, single-layer $25\text{–}246\ \mu\text{m}$ graphene sheet, or retinal/cortical $\mathrm{Na}^+$-ion level**, the radiation-allowed interval is **empty**.

---

## 1. Single Normalization & Audit of Experimental Lower Bounds

Throughout this document we adopt **exclusively the Diósi normalization**:
$$
\frac{d\hat{\rho}}{dt} = -\frac{i}{\hbar}[\hat{H}, \hat{\rho}] - \frac{G}{2\hbar}\iint \frac{d^3r\,d^3r'}{|\mathbf{r}-\mathbf{r}'|} \left[\hat{\mu}_{R_0}(\mathbf{r}'), \left[\hat{\mu}_{R_0}(\mathbf{r}), \hat{\rho}\right]\right],
$$
with Gaussian-smeared mass density $\hat{\mu}_{R_0}(\mathbf{r}) = \sum_i m_i (2\pi R_0^2)^{-3/2} \exp\!\left[-(\mathbf{r}-\hat{\mathbf{x}}_i)^2/(2R_0^2)\right]$. For two classical configurations $\rho_1, \rho_2$ with $\Delta\rho = \rho_1 - \rho_2$, the off-diagonal coherence decays as $e^{-t/\tau(R_0)}$ with $\tau(R_0) = \hbar / E_{\mathrm{DP}}(R_0)$ and
$$
E_{\mathrm{DP}}(R_0) = \frac{G}{2}\iint \frac{\Delta\rho_{R_0}(\mathbf{r})\,\Delta\rho_{R_0}(\mathbf{r}')}{|\mathbf{r}-\mathbf{r}'|}\,d^3r\,d^3r'
= \frac{G}{4\pi^2} \int \frac{d^3k}{k^2}\,|\Delta\tilde{\rho}(\mathbf{k})|^2\,e^{-k^2 R_0^2}.
\tag{1}
$$
Part of the literature (herein denoted "Penrose-$8\pi$") uses a dissipator prefactor $-4\pi G/\hbar$ instead of $-G/(2\hbar)$, i.e., **exactly $8\pi \approx 25.1327$ times larger** in both collapse rate and spontaneous radiation rate. Because radiation rate scales as $R_0^{-3}$, converting a lower bound from Penrose-$8\pi$ to Diósi divides $R_0$ by $(8\pi)^{1/3} = 2.92917$.

| Experiment / Reference | Printed $R_0$ lower bound | Convention in source | Converted to Diósi norm | Method / C.L. |
|---|---:|---|---:|---|
| Vinante & Ulbricht, *AVS Quantum Sci.* **3**, 045602 (2021) (arXiv:2109.14980) | $4.6\times 10^{-12}\text{ m}$ | Diósi ($dE/dt = G\hbar m/(4\sqrt{\pi}R_0^3)$) | **$4.6\times 10^{-12}\text{ m}$** | Cu cryostat heat leak |
| Donadi et al., *Nat. Phys.* **17**, 74 (2021) (arXiv:2111.13490) | $0.54\times 10^{-10}\text{ m}$ | Penrose-$8\pi$ (Eqs. 3–4, S50) | **$1.84\times 10^{-11}\text{ m}$** | LNGS HPGe $\gamma$-rays, 95% prob. |
| MAJORANA, *PRL* **129**, 080401 (2022); Erratum **130**, 239902 (2023) (arXiv:2202.01343) | $(2.54\pm 0.03)\times 10^{-10}\text{ m}$ | Penrose-$8\pi$ (Eq. 2) | **$(8.67\pm 0.10)\times 10^{-11}\text{ m}$** | Enr. Ge X-rays (19–100 keV), 95% C.L. |
| XENONnT, *PRL* **136**, 120201 (2026) (arXiv:2506.05507) | $4.9\times 10^{-10}\text{ m}$ (90%), $4.5\times 10^{-10}\text{ m}$ (95%) | **Diósi** (SM line 17) | **$4.5\times 10^{-10}\text{ m}$ (95% C.L.)** | LXe ER (1–140 keV, 1.16 t·y) |

**Independent cross-check of XENONnT's normalization:** Using the exact Diósi radiation kernel from Manti et al. (2026, arXiv:2608.07205, Eq. 21), $\frac{d\Gamma}{dE}|_{Z^2} = \frac{G e^2 Z^2 N_a}{12\pi^{5/2}\varepsilon_0 c^3 R_0^3 E}$, together with XENONnT's Table S1 orbital cancellation model ($\alpha = 1.25$, $\beta = 1.04$), the DP 95% C.L. bound $R_0 = 4.5\times 10^{-10}\text{ m}$ predicts $368.4\text{ events/(t}\cdot\text{y)}$ in 1–140 keV, matching XENONnT's CSL 95% C.L. bound $\lambda/r_C^2 = 3.7\times 10^{-3}\text{ s}^{-1}\text{m}^{-2}$ ($377.9\text{ events/(t}\cdot\text{y)}$, ratio **$0.975$**; if Penrose-$8\pi$ had been used, the ratio would be $24.5$). Likewise, XENONnT's DP best fit $R_0 = 9.1\times 10^{-10}\text{ m}$ predicts $44.5\text{ events/(t}\cdot\text{y)}$, matching the CSL best fit $50^{+200}_{-50}\text{ events/(t}\cdot\text{y)}$.

**Discrepancy noted in prior literature:** Curceanu et al. (*Quantum Rep.* **8**, 131 (2026)) correctly converted Majorana's bound to $8.7\times 10^{-11}\text{ m}$ in Diósi normalization, and cited XENONnT's $4.5\times 10^{-10}\text{ m}$ in Diósi normalization, yet retained Gran Sasso's unconverted $5.4\times 10^{-11}\text{ m}$ in Sec. 4.2 and Fig. 1 (and printed the $8\pi$-larger Eq. (3) above it). In Diósi normalization, Gran Sasso's bound is $1.84\times 10^{-11}\text{ m}$ (still $3.7\times$ above the Ge nuclear spread $R_P \simeq 5\times 10^{-12}\text{ m}$).

**Note on colored-noise extensions:** As shown in Figurato et al. (2024, Eqs. 13–14), replacing white noise by exponentially decaying colored noise $f(t) = \frac{\Omega_C}{2} e^{-\Omega_C |t|}$ replaces $t$ by $g(t) = t[1 - (\Omega_C t)^{-1}(1 - e^{-\Omega_C t})] < t$, strictly increasing $\tau(R_0,t)$ for all finite $\Omega_C > 0$. Thus every upper bound $R_{0,\max}$ derived here remains a valid upper bound under colored noise (while XENONnT's lower bound weakens).

---

## 2. Exact Analytical Results and Numerical Formulation

### 2.1 Monotonicity, Universal $M_{\mathrm{diff}}$ and $W_1$ Bounds, and Asymptotics

From Eq. (1), $\partial E_{\mathrm{DP}} / \partial(R_0^2) = -\frac{G}{4\pi^2} \int d^3k\,|\Delta\tilde{\rho}(\mathbf{k})|^2 e^{-k^2 R_0^2} < 0$ for every $\Delta\rho \not\equiv 0$. Therefore $\tau(R_0)$ is strictly increasing, and $\{R_0 > R_{0,\min} : \tau(R_0) \le \tau_{\max}\}$ is either empty or a unique half-open interval $(R_{0,\min}, R_{0,\max}]$.

**Theorem (Universal $M_{\mathrm{diff}}$–$W_1$ upper bound).** For any two nonnegative mass densities $\rho_1, \rho_2$ of equal total mass, let $\Delta\rho = \rho_+ - \rho_-$ with $\rho_\pm = \max(\pm\Delta\rho, 0)$, moved mass $M_{\mathrm{diff}} = \int \rho_+ = \frac{1}{2}\|\rho_1-\rho_2\|_{L^1}$, and Wasserstein-1 distance $W_1 = \inf_\gamma \iint |\mathbf{r}_1 - \mathbf{r}_2|\,\gamma(d\mathbf{r}_1, d\mathbf{r}_2)$. Then for all $R_0 > 0$:
$$
E_{\mathrm{DP}}(R_0) \le \min\!\left(\frac{G M_{\mathrm{diff}}^2}{\sqrt{\pi}\,R_0},\; \frac{G W_1^2}{12\sqrt{\pi}\,R_0^3}\right).
\tag{2}
$$
*Proof.* (i) Since $\rho_{+,R_0}, \rho_{-,R_0} \ge 0$, dropping the negative cross-term in Eq. (1) and applying $|\tilde{\rho}_\pm(\mathbf{k})| \le M_{\mathrm{diff}}$ yields $E_{\mathrm{DP}} \le \frac{G M_{\mathrm{diff}}^2}{2\pi^2}\int \frac{d^3k}{k^2} e^{-k^2 R_0^2} = \frac{G M_{\mathrm{diff}}^2}{\sqrt{\pi} R_0}$ (sharp as $d\to\infty$ for point masses). (ii) For any coupling $\gamma$, $|\Delta\tilde{\rho}(\mathbf{k})| \le \iint |\mathbf{k}\cdot(\mathbf{r}_1-\mathbf{r}_2)|\,d\gamma$; Minkowski's integral inequality in $L^2(S^2, d\Omega/4\pi)$ gives $\langle |\Delta\tilde{\rho}(k\hat{\mathbf{k}})|^2\rangle_{\hat{\mathbf{k}}} \le \frac{k^2}{3} W_1^2$. Substituting into Eq. (1) and using $\int_0^\infty k^2 e^{-k^2 R_0^2} dk = \frac{\sqrt{\pi}}{4 R_0^3}$ gives $\frac{G W_1^2}{12\sqrt{\pi} R_0^3}$ (sharp for rigid translations with $L, d \ll R_0$). $\square$

At the XENONnT 95% C.L. cutoff $R_{0,\min} = 4.5\times 10^{-10}\text{ m}$, Eq. (2) gives hard necessary thresholds:

| $\tau_{\max}$ [s] | $M_{\mathrm{diff}}^{\min}$ [kg] | $M_{\mathrm{diff}}^{\min}$ [$u$] | $W_1^{\min}$ [$\text{kg}\cdot\text{m}$] |
|---:|---:|---:|---:|
| $10^{-6}$ | $3.550\times 10^{-14}$ | $2.138\times 10^{13}$ | $5.534\times 10^{-23}$ |
| $10^{-4}$ | $3.550\times 10^{-15}$ | $2.138\times 10^{12}$ | $5.534\times 10^{-24}$ |
| $10^{-3}$ | $1.123\times 10^{-15}$ | $6.761\times 10^{11}$ | $1.750\times 10^{-24}$ |
| $10^{-2}$ | $3.550\times 10^{-16}$ | $2.138\times 10^{11}$ | $5.534\times 10^{-25}$ |
| $10^{-1}$ | $1.123\times 10^{-16}$ | $6.761\times 10^{10}$ | $1.750\times 10^{-25}$ |
| $1$ | $3.550\times 10^{-17}$ | $2.138\times 10^{10}$ | $5.534\times 10^{-26}$ |

**Large-$R_0$ multipole scaling:** For $R_0 \gg L, d$:
- **Dipole-active** ($\Delta\mathbf{D} = \int \mathbf{r}\,\Delta\rho\,d^3r \ne \mathbf{0}$, e.g. rigid shifts, piezo mirror, relay): $E_{\mathrm{DP}} \simeq \frac{G|\Delta\mathbf{D}|^2}{12\sqrt{\pi} R_0^3}$, so $R_{0,\max} \propto |\Delta\mathbf{D}|^{2/3} \tau_{\max}^{1/3}$ (100 e-folds shrinks $R_{0,\max}$ by $100^{1/3} = 4.64$).
- **Zero-dipole, quadrupole-active** ($\Delta\mathbf{D} = \mathbf{0}$, e.g. symmetric capacitor compression, cloud-droplet condensation, bubble expansion beyond $R_{\mathrm{ch}}$): $E_{\mathrm{DP}} \simeq \frac{G}{160\sqrt{\pi} R_0^5}[(\mathrm{Tr}\,\Delta Q)^2 + 2\mathrm{Tr}(\Delta Q^2)]$, so $R_{0,\max} \propto \tau_{\max}^{1/5}$ (100 e-folds shrinks $R_{0,\max}$ by $100^{1/5} = 2.51$). For a spherical bubble of mass deficit $m_{\mathrm{cav}}$ in an incompressible chamber of radius $R_{\mathrm{ch}} \gg a$, $\Delta Q \propto m_{\mathrm{cav}} R_{\mathrm{ch}}^2$, yielding the exact scaling law **$R_{0,\max} \propto (m_{\mathrm{cav}}^2 \tau_{\max})^{1/5} R_{\mathrm{ch}}^{4/5}$**.

### 2.2 Exact 1D Quadrature Formulas

Using $\mathrm{erf}(r/(2R_0))/r = \pi^{-1/2}\int_{R_0}^\infty s^{-2} e^{-r^2/(4s^2)} ds$, every 3D rectangular block ($L_x\times L_y\times L_z$, or 2D sheet with $L_z=0$), multilayer parallel-plate capacitor, and cylindrical piezo+mirror stack reduces to an **exact 1D integral** over $u = \ln(s/R_0)$:
$$
E_{\mathrm{DP}}^{\mathrm{block}}(R_0) = 8\pi G M^2 \int_{R_0}^\infty s\,ds\left[J(L_x,0;s)J(L_y,0;s)J(L_z,0;s) - J(L_x,d_x;s)J(L_y,d_y;s)J(L_z,d_z;s)\right],
$$
where $J(L,\delta;s) = [\Phi(L-\delta;s)+\Phi(L+\delta;s)-2\Phi(\delta;s)]/L^2$ with $\Phi(a;s) = \frac{a}{2}\mathrm{erf}\!\left(\frac{a}{2s}\right) + \frac{s}{\sqrt{\pi}}(e^{-a^2/(4s^2)}-1)$, and $J(0,\delta;s) = (2\sqrt{\pi}s)^{-1}e^{-\delta^2/(4s^2)}$. Cancellation-free Taylor / Gauss–Legendre $k_z$-space branches are used whenever $s > 5\max(L,|\delta|)$ or $|\delta| < 10^{-3}\min(L,s)$. For the capacitor and piezo+mirror, exact linear-perturbation $\Delta\rho(z)$ decompositions eliminate $10^{-11}$ float64 cancellation from $\Delta d/d \sim 3\times 10^{-11}$. Spheres, condensing droplets, and bubbles use exact 1D radial $k$-space integrals, with the outer bubble shell self-energy evaluated in closed form: $E_{\mathrm{shell}} = \frac{G m^2}{2 R_m}\!\left[\mathrm{erf}(R_m/R_0) + \frac{R_0}{\sqrt{\pi}R_m}(e^{-R_m^2/R_0^2}-1)\right]$.

---

## 3. Atomic-Lattice vs. Continuum Granularity

By Poisson summation, a crystal with nuclei of Debye–Waller spread $\sigma_{\mathrm{DW}}$ has $R_{\mathrm{eff}} = \sqrt{R_0^2 + \sigma_{\mathrm{DW}}^2}$ (at $R_0 = 4.5\text{ Å}$ and $300\text{ K}$, $R_{\mathrm{eff}}/R_0 = 1.00015$ for Si, $1.00018$ for Cu, $1.00069$ for Pb). Its bulk structure splits into the continuum integral at $R_{\mathrm{eff}}$ plus reciprocal-lattice Bragg terms weighted by $e^{-G^2 R_{\mathrm{eff}}^2}$ (or $\mathrm{erfc}(|G|R_{\mathrm{eff}})$ in 2D graphene).

| System ($d = 0.1\text{ Å}$ unless noted) | $G_{\min}$ [$\text{Å}^{-1}$] | $e^{-G_{\min}^2 R_{\mathrm{eff}}^2}$ at $4.5\text{ Å}$ | Granularity / continuum at $R_{\mathrm{eff}} = 4.5\text{ Å}$ |
|---|---:|---:|---:|
| Diamond Si (max-coupling shift) | $2.004$ | $4.87\times 10^{-36}$ | $6.47\times 10^{-36}$ |
| Diamond Si ($d = 12.6\text{ nm}$, ang.-avg.) | $2.004$ | $4.87\times 10^{-36}$ | $6.09\times 10^{-40}$ |
| FCC Cu | $3.010$ | $1.98\times 10^{-80}$ | $5.26\times 10^{-80}$ |
| FCC Au | $2.669$ | $2.33\times 10^{-63}$ | $6.20\times 10^{-63}$ |
| AB Graphite (note $S_{001}=0$, first peak $(002)$) | $0.938$ | $1.84\times 10^{-8}$ | $7.70\times 10^{-32}$ |
| Graphene monolayer ($N=80{,}000$) | $2.950$ | $1.2\times 10^{-77}$ | $4.74\times 10^{-81}$ |
| Liquid water (Percus–Yevick HS, $a=2.75\text{ Å}$, $\eta=0.45$) | — | — | $6.49\times 10^{-5}$ |

For diamond Si, the Bragg/continuum crossover occurs at $R_{\mathrm{eff}} \approx 0.48\text{ Å}$ (`Bragg/cont = 102` at $0.05\text{ Å}$, `0.881` at $0.5\text{ Å}$, `0.0241` at $1.0\text{ Å}$, `1.41e-7` at $2.0\text{ Å}$, `6.47e-36` at $4.5\text{ Å}$). For a graphene $60^\circ$-rhombus lattice ($N_1=N_2=200$, $N=80{,}000$) at $R_{\mathrm{eff}}=4.5\text{ Å}$, the exact symmetry-reduced lattice sum matches the **same-shape** $60^\circ$-rhombus continuum integral to **$1.000018$** ($0.0018\%$), while the $-2.18\%$ offset relative to an equal-area square ($0.978216$) matches the pure continuum rhombus-to-square shape factor ($0.978198$).

---

## 4. Benchmark Re-Evaluation Against Prior Sources

### 4.1 Graphene Plates and Stacks (Figurato et al., *NJP* 26, 113004 (2024), arXiv:2406.18494)

Using $a = 2.46\text{ Å}$, $m_C = 12.011\,u$, $\sigma_{\mathrm{2D}} = 7.611\times 10^{-7}\text{ kg/m}^2$, and graphite interlayer spacing $c_0 = 3.35\text{ Å}$ ($\rho = 2272\text{ kg/m}^3$), our code reproduces Figurato et al.'s $8\pi$-normalized numbers closely:
- $60^\circ$-rhombus monolayer $L = 246\ \mu\text{m}$ ($N = 2\times 10^{12}$), $d = 4L$: $\tau_{8\pi}(4.5\text{ Å}) = 3.30\times 10^{-3}\text{ s}$, **$R_{0,\max}^{(8\pi)} = 9.99\times 10^{-5}\text{ m}$** (published: $\approx 10^{-4}\text{ m}$).
- Graphite cube $L = 10\ \mu\text{m}$: $\tau_{8\pi}(4.5\text{ Å}) = 7.46\times 10^{-8}\text{ s}$, $R_{0,\max}^{(8\pi)} = 3.95\times 10^{-4}\text{ m}$ (published: $\simeq 6\times 10^{-8}\text{ s}$, $\lesssim 5\times 10^{-4}\text{ m}$).
- **Converted to Diósi normalization ($R_0 \ge 4.5\times 10^{-10}\text{ m}$, $\tau_{\max}=0.01\text{ s}$, $d=4L$):**
  - Square monolayer $L = 25\ \mu\text{m}$: $\tau(4.5\text{ Å}) = 64.13\text{ s}$ (**EMPTY**). Displacement scan at $R_0 = 4.5\text{ Å}$: $93.80\text{ s}$ ($d=L$), $64.13\text{ s}$ ($4L$), $60.76\text{ s}$ ($10L$), $58.91\text{ s}$ ($100L$), **$58.71\text{ s}$ ($d\to\infty$)**.
  - Square monolayer $L = 246\ \mu\text{m}$: $\tau(4.5\text{ Å}) = 0.06731\text{ s}$ (**EMPTY** at $0.01\text{ s}$; $(4.5\times 10^{-10}, 3.67\times 10^{-5}]\text{ m}$ at $0.1\text{ s}$).
  - Exact threshold monolayer size: **$L_{\min}^{\mathrm{mono}} = 464.47\ \mu\text{m}$** ($N = 8.23\times 10^{12}$; vs $158.57\ \mu\text{m}$ in Penrose-$8\pi$, ratio $2.929 = (8\pi)^{1/3}$).
  - Graphite cube: $L=0.1\ \mu\text{m} \to 1.88\times 10^4\text{ s}$ (**EMPTY**); $L=1.0\ \mu\text{m} \to 0.1875\text{ s}$ (**EMPTY**); $L=10.0\ \mu\text{m} \to 1.875\times 10^{-6}\text{ s}$ ($R_{0,\max} = 1.35\times 10^{-4}\text{ m}$); $L=25\ \mu\text{m} \to 1.92\times 10^{-8}\text{ s}$ ($R_{0,\max} = 1.55\times 10^{-3}\text{ m}$). Threshold cube: **$L_{\min}^{\mathrm{cube}} = 1.797\ \mu\text{m}$** ($N = 6.61\times 10^{11}$; vs $0.943\ \mu\text{m}$ in Penrose-$8\pi$).

### 4.2 Salart et al. (2008, arXiv:0803.2425) & Quandt-Wiese (2026, arXiv:1701.00353)

- **Salart et al. 2 mg mirror** ($3\times 2\times 0.15\text{ mm}^3$, $d=12.6\text{ nm}$): their equal-volume sphere formula ($R_{\mathrm{eq}} = 0.599\text{ mm}$) gives $\tau(4.5\text{ Å}) = 1.069\ \mu\text{s}$. Our exact rectangular-block calculation gives **$\tau_z(4.5\text{ Å}) = 0.4145\ \mu\text{s}$** along the thickness ($2.58\times$ faster because of the slab shape factor) and $\tau_x = 6.424\ \mu\text{s}$ along the $3\text{ mm}$ edge. Including the $140\text{ mg}$ PZT block ($3\times 3\times 2\text{ mm}^3$, effective $6.3\text{ nm}$ rigid shift) lowers $\tau$ to $1.36\times 10^{-8}\text{ s}$ and raises $R_{0,\max}(1\ \mu\text{s})$ to $2.76\times 10^{-3}\text{ m}$.
- **Quandt-Wiese Fig. 7 isolated capacitor-biased SPAD** ($7\times 7\text{ cm}^2$ Cu plates of $0.03\text{ mm}$, $1\text{ mm}$ $\mathrm{Al}_2\mathrm{O}_3$ dielectric, $C = 390.5\text{ pF}$, $V: 435\to 420\text{ V}$):
  - Eq. (29) yields $\Delta d = 0.2674\times 10^{-3}\text{ Å}$ at $435\text{ V}$ ($0.2628\times 10^{-3}\text{ Å}$ at $V_{\mathrm{avg}}=427.5\text{ V}$), rounded to $0.3\times 10^{-3}\text{ Å}$ in Fig. 7. This accounts for the continuum plateau **$\tau(100\text{ nm}) = 28.49\text{ s}$** (exact $\Delta d$) vs $22.63\text{ s}$ (rounded $0.3\times 10^{-3}\text{ Å}$; printed: $28\text{ s}$). Other components at continuum plateau: Si SPAD disk $2.05\times 10^6\text{ s}$ ($568\text{ h}$ vs $620\text{ h}$), Si resistor $1.33\times 10^7\text{ s}$ ($3697\text{ h}$ vs $3500\text{ h}$), Cu wire $7.98\times 10^{15}\text{ s}$ ($253\text{ My}$ vs $170\text{ My}$), electron charge shift $1.14\times 10^6\text{ s}$.
  - Because symmetric compression has $\Delta\mathbf{D} = \mathbf{0}$, for $R_0 > d_{\mathrm{diel}} = 1\text{ mm}$ the continuum lifetime climbs rapidly: $41.7\text{ s}$ ($0.1\text{ mm}$), $2089\text{ s}$ ($1\text{ mm}$), $3.06\times 10^6\text{ s}$ ($1\text{ cm}$), $7.99\times 10^{10}\text{ s}$ ($0.1\text{ m}$), $7.77\times 10^{15}\text{ s}$ ($1\text{ m}$, $R_0^5$ scaling).
  - The $93\text{ ms}$ "parameter-free" lifetime relies on nuclear granularity ($\sigma_{\mathrm{DW}} \approx 0.053\text{–}0.086\text{ Å}$), which is extinguished by XENONnT ($R_0 > 4.5\text{ Å}$).
- **Quandt-Wiese Fig. 8 piezo + 2 mg $\mathrm{SiO}_2$ mirror** ($R = 1.5\text{ mm}$, $d_p = 0.2\text{ mm}$ PZT, $d_m = 0.1\text{ mm}$ $\mathrm{SiO}_2$, $d_{33} = 600\text{ pm/V}$, $V_E = 15\text{ V} \implies \Delta s_\infty = 90\text{ Å}$, $\tau_p = R_{\mathrm{SPAD}} C_p = 0.65\ \mu\text{s}$):
  - Our exact disk kernel reproduces QW Eq. (37) in the infinite-area limit ($R=100\text{ m}$, rel. diff. $4.0\times 10^{-4}$). At the actual finite radius $R = 1.5\text{ mm}$, the **piezo–mirror cross term** and exact disk geometry reduce $E_{\mathrm{DP}}$ to **$76.9\%$** of QW Eq. (37).
  - Solving $\int_0^{T_G} E_{\mathrm{DP}}(t; R_0)\,dt = \hbar$ with QW Eq. (37) and $\tau_p = 0.66\ \mu\text{s}$ reproduces their printed $T_G = 0.603\ \mu\text{s}$, $\Delta s = 53.9\text{ Å}$. With our exact disk kernel and $\tau_p = 0.65\ \mu\text{s}$, we find **$T_G(100\text{ nm}) = 0.667\ \mu\text{s}$ ($\Delta s = 57.8\text{ Å}$)**, **$R_{0,\max}(T_G \le 1\ \mu\text{s}) = 1.17\times 10^{-4}\text{ m}$**, and **$R_{0,\max}(T_G \le 10\text{ ms}) = 1.08\times 10^{-2}\text{ m}$**.

---

## 5. Complete Table of Radiation-Allowed $R_0$ Intervals (Diósi Normalization)

All intervals use XENONnT 95% C.L. $R_{0,\min} = 4.5\times 10^{-10}\text{ m}$. Replacing $R_{0,\min}$ by XENONnT 90% ($4.9\times 10^{-10}\text{ m}$), Majorana ($8.67\times 10^{-11}\text{ m}$), or Gran Sasso ($1.84\times 10^{-11}\text{ m}$) leaves **every non-empty $R_{0,\max}$ unchanged** to $>4$ significant digits (and keeps every empty case empty).

| Criterion / Detector Record | $\tau(4.5\text{ Å})$ [s] | $\tau_{\max}$ [s] | Allowed interval $(R_{0,\min}, R_{0,\max}]$ [m] | $R_{0,\max}$ (100 e-folds) |
|---|---:|---:|---:|---:|
| Transmon (1 Cooper pair, $200\ \mu\text{m}$) | $3.80\times 10^{26}$ | $0.01$ | **EMPTY** | **EMPTY** |
| Flux qubit ($1\ \mu\text{A}, 100\text{ pH}$; $\Delta E_B/c^2$ bound) | $4.07\times 10^{45}$ | $0.01$ | **EMPTY** | **EMPTY** |
| PMT ($10^7 e^-, 5\text{ cm}$) | $1.52\times 10^{13}$ | $0.01$ | **EMPTY** | **EMPTY** |
| SPAD avalanche ($10^8 e^-, 70\ \mu\text{m}$) | $1.52\times 10^{11}$ | $0.01$ | **EMPTY** | **EMPTY** |
| XENONnT 10 keV ER (thermal + $730\,e^-$) | $1.14\times 10^{7}$ | $0.01$ | **EMPTY** | **EMPTY** |
| CMOS/DRAM pixel ($10\text{ fF}, 1\text{ V}$) | $1.91\times 10^{15}$ | $0.01$ | **EMPTY** | **EMPTY** |
| SNSPD NbN hotspot ($100\times 5\times 1000\text{ nm}^3, \Delta T=8\text{ K}$) | $2.71\times 10^{4}$ | $0.01$ | **EMPTY** | **EMPTY** |
| DAQ capacitor ($1\ \mu\text{F}, 5\text{ V}, d=10\ \mu\text{m}$) | $1.65\times 10^{2}$ | $0.01$ | **EMPTY** | **EMPTY** |
| QW2026 isolated SPAD capacitor ($\Delta d = 0.3\times 10^{-3}\text{ Å}$) | $22.61$ | $0.01$ ($1$) | **EMPTY** (**EMPTY**) | **EMPTY** |
| Graphene monolayer $25\ \mu\text{m}$, $d=100\ \mu\text{m}$ | $64.13$ | $0.01$ | **EMPTY** | **EMPTY** |
| Graphene monolayer $246\ \mu\text{m}$, $d=984\ \mu\text{m}$ | $6.73\times 10^{-2}$ | $0.01$ ($0.1$) | **EMPTY** ($3.67\times 10^{-5}$) | **EMPTY** |
| MSPB $10\ \mu\text{m}$ Si cube, $d=10^{-13}\text{ m}$ | $1.39\times 10^{10}$ | $0.01$ | **EMPTY** | **EMPTY** |
| Photo latent image ($100\text{ Ag}$, $100\text{ nm}$) | $3.96\times 10^{12}$ | $0.01$ | **EMPTY** | **EMPTY** |
| 6-photon rod cascade (BDF 2010; $M_{\mathrm{diff}}/W_1$ bound) | $\ge 1.80\times 10^{5}$ | $0.1$ | **EMPTY** | **EMPTY** |
| 6 rods ($10^7\text{ Na}^+$/rod, $50\ \mu\text{m}$; bound) | $\ge 2.40\times 10^{2}$ | $0.1$ | **EMPTY** | **EMPTY** |
| $10^7$ cortical neurons ($\mathrm{Na}^+$ across $5\text{ nm}$ bilayer) | $3.84\times 10^{4}$ | $0.1$ | **EMPTY** | **EMPTY** |
| $10^7$ cortical neurons ($1\text{ nm}$ bilayer swell, caveat) | $9.11\times 10^{-4}$ | $0.1$ ($0.01$) | $(R_{\min},\, 1.71\times 10^{-7}]$ ($1.75\times 10^{-8}$) | — |
| Developed Ag grain ($a=0.5\ \mu\text{m}, d=1\ \mu\text{m}$) | $3.74\times 10^{-2}$ | $0.01$ ($0.1$) | **EMPTY** ($3.12\times 10^{-7}$) | — |
| Cloud droplet $a=1\ \mu\text{m}$ (condensing) | $0.156$ | $0.01$ ($0.1$) | **EMPTY** (**EMPTY**) | — |
| Cloud droplet $a=5\ \mu\text{m}$ (condensing) | $5.00\times 10^{-5}$ | $0.01$ | $(R_{\min},\, 7.10\times 10^{-5}]$ | — |
| Cloud droplet $a=10\ \mu\text{m}$ (condensing) | $1.56\times 10^{-6}$ | $0.01$ | $(R_{\min},\, 3.34\times 10^{-4}]$ | $9.64\times 10^{-5}$ |
| Cloud droplet $a=10\ \mu\text{m}$ (Stokes fall, $10\text{ ms}$) | $8.06\times 10^{-7}$ | $0.01$ | $(R_{\min},\, 4.22\times 10^{-4}]$ | — |
| Cloud droplet $a=50\ \mu\text{m}$ (condensing) | $5.00\times 10^{-10}$ | $0.01$ | $(R_{\min},\, 8.73\times 10^{-3}]$ | — |
| Salart 2008 2 mg mirror (exact block, $z$) | $4.14\times 10^{-7}$ | $10^{-6}$ | $(R_{\min},\, 7.64\times 10^{-5}]$ | **EMPTY** |
| Salart 2008 2 mg mirror (exact block, $z$) | $4.14\times 10^{-7}$ | $6\times 10^{-5}$ | $(R_{\min},\, 9.42\times 10^{-4}]$ | non-empty ($\tau(4.5\text{ Å}) < 0.6\ \mu\text{s}$) |
| Salart 2008 2 mg mirror (exact block, $z$) | $4.14\times 10^{-7}$ | $0.01$ | $(R_{\min},\, 5.72\times 10^{-3}]$ | $1.15\times 10^{-3}$ |
| QW2026 piezo+mirror (static $\Delta s = 54\text{ Å}$) | $3.23\times 10^{-7}$ | $10^{-6}$ ($0.01$) | $(R_{\min},\, 1.44\times 10^{-4}]$ ($7.68\times 10^{-3}$) | **EMPTY** |
| QW2026 piezo+mirror (time-int. $T_G$, exact disk) | $6.67\times 10^{-7}$ | $10^{-6}$ ($0.01$) | $(R_{\min},\, 1.17\times 10^{-4}]$ ($1.08\times 10^{-2}$) | — |
| 3D water cube $25\ \mu\text{m}$, $d=100\ \mu\text{m}$ | $9.91\times 10^{-8}$ | $0.01$ | $(R_{\min},\, 8.99\times 10^{-4}]$ | $1.92\times 10^{-4}$ |
| 3D graphite cube $25\ \mu\text{m}$, $d=100\ \mu\text{m}$ | $1.92\times 10^{-8}$ | $0.01$ | $(R_{\min},\, 1.55\times 10^{-3}]$ | $3.34\times 10^{-4}$ |
| 3D gold cube $25\ \mu\text{m}$, $d=100\ \mu\text{m}$ | $2.66\times 10^{-10}$ | $0.01$ | $(R_{\min},\, 6.47\times 10^{-3}]$ | — |
| $\mathrm{LH}_2$ bubble $100\ \mu\text{m}$ ($R_{\mathrm{ch}}=0.01, 0.1, 1\text{ m}$) | $2.98\times 10^{-9}$ | $0.01$ | $3.17\times 10^{-2},\; 0.199,\; 1.23$ | $7.35\times 10^{-2}$ ($R_{\mathrm{ch}}=0.1\text{ m}$) |
| Relay armature $10\text{ mg}$, $d=0.1\text{ mm}$ | $5.40\times 10^{-16}$ | $0.01$ | $(R_{\min},\, 6.68]$ | $1.44$ |
| Pointer needle $1\text{ mg}$, $d=1\text{ mm}$ | $1.76\times 10^{-15}$ | $0.01$ | $(R_{\min},\, 6.68]$ | $1.44$ |
| Cortical BOLD blood shift ($21\ \mu\text{g}, 0.5\text{ mm}$; **1–2 s**) | $6.95\times 10^{-13}$ | $1.0$ | $(R_{\min},\, 1.50]$ | — |

*(The bubble-chamber scaling ratios are $R_{0,\max}(0.1)/R_{0,\max}(0.01) = 6.262$ and $R_{0,\max}(1.0)/R_{0,\max}(0.1) = 6.187$, matching the analytical quadrupole law $10^{4/5} = 6.310$.)*

![Collapse time landscape](dp_collapse_landscape.png)

![Allowed R_0 windows](dp_allowed_windows.png)

---

## 6. Verification, Limiting Cases, and Convergence Tables

### 6.1 Analytical Limiting-Case & Independent 3D Checks (`dp_results.json`)

| Test | Relative difference |
|---|---:|
| 2D sheet 1D Schwinger integral vs independent 3D Gauss–Legendre $k$-quadrature ($40\times 24\times 24$) | $1.63\times 10^{-14}$ |
| Block vs exact dipole asymptote ($R_0 = 10\text{ m}$) | $3.27\times 10^{-9}$ |
| Piezo+mirror disk vs exact dipole asymptote ($R_0 = 10\text{ m}$) | $3.42\times 10^{-9}$ |
| Sphere vs exact dipole asymptote ($R_0 = 1\text{ m}$) | $3.00\times 10^{-7}$ |
| Bubble expansion vs small-$R_0$ exact $(3/5)Gm^2/a - Gm^2/(2R_{\mathrm{liq}})$ | $2.50\times 10^{-6}$ |
| Droplet condensation vs exact quadrupole asymptote ($R_0 = 0.1\text{ m}$) | $2.86\times 10^{-6}$ |
| Capacitor exact vs exact quadrupole asymptote ($R_0 = 10\text{ m}$) | $2.92\times 10^{-6}$ |
| Sphere vs Salart Eq. (1) ($d, R_0 \ll R$) | $1.52\times 10^{-4}$ |
| Piezo+mirror ($R=100\text{ m}$) vs Quandt-Wiese Eq. (37) | $4.02\times 10^{-4}$ |
| Block vs infinite slab ($L=10\text{ m}, h=1\text{ mm}$) | $6.36\times 10^{-4}$ |
| Bubble expansion vs cavity-monopole asymptote | $1.01\times 10^{-3}$ |
| Block ($1\text{ pm}$ cube) vs point-mass formula ($d=100\text{ nm}$) | $1.16\times 10^{-3}$ |
| Capacitor ($100\text{ m}$) vs Quandt-Wiese Eq. (31) | $1.17\times 10^{-3}$ |
| Graphene lattice ($N_1=200$, $4.5\text{ Å}$) vs same-shape $60^\circ$-rhombus continuum | $1.76\times 10^{-5}$ |

### 6.2 Quadrature Convergence (including one refinement beyond relied-upon level)

Relied-upon settings are `epsrel=1e-11, limit=200, s_max_factor=1e6` (Schwinger) and `epsrel=1e-11, limit=300` (sphere $k$-space). Finest row is one refinement beyond:

| Case | `epsrel=1e-5` | `1e-7` | `1e-9` | `1e-11` (relied-upon) | `1e-13` (beyond) | Finest $\tau$ [s] |
|---|---:|---:|---:|---:|---:|---:|
| Graphene $246\ \mu\text{m}$ ($4.5\text{ Å}$) | $4.31\times 10^{-12}$ | $1.31\times 10^{-15}$ | $0$ | $0$ | $0$ | $6.731011503763\times 10^{-2}$ |
| Salart 2 mg mirror ($0.1\text{ mm}$) | $9.17\times 10^{-13}$ | $9.75\times 10^{-16}$ | $0$ | $0$ | $0$ | $1.310178726756\times 10^{-6}$ |
| QW2026 capacitor ($1\text{ mm}$) | $0$ | $0$ | $0$ | $0$ | $0$ | $2.088812601882\times 10^{3}$ |
| QW2026 piezo+mirror ($1\text{ mm}$) | $3.97\times 10^{-10}$ | $3.97\times 10^{-13}$ | $3.91\times 10^{-16}$ | $0$ | $0$ | $2.944269134818\times 10^{-5}$ |
| Cloud droplet $10\ \mu\text{m}$ ($1\text{ mm}$) | $7.21\times 10^{-13}$ | $7.21\times 10^{-13}$ | $7.22\times 10^{-13}$ | $7.28\times 10^{-13}$ | $0$ | $1.958314498573$ |
| $\mathrm{LH}_2$ bubble $100\ \mu\text{m}$ ($1\text{ mm}$) | $0$ | $0$ | $0$ | $0$ | $0$ | $6.454077931415\times 10^{-8}$ |
| Salart sphere ($0.1\text{ mm}$) | $0$ | $0$ | $0$ | $0$ | $0$ | $1.479517540696\times 10^{-6}$ |

### 6.3 Finite-Size Lattice-to-Continuum Convergence (Graphene, $R_0 = 4.5\text{ Å}$)

| $N_1 = N_2$ | $N = 2N_1^2$ | $L_{\mathrm{eq}}$ [nm] | $E_{\mathrm{lat}} / E_{\mathrm{sq,cont}}$ |
|---:|---:|---:|---:|
| $50$ | $5{,}000$ | $11.4$ | $0.976913$ |
| $100$ | $20{,}000$ | $22.9$ | $0.977742$ |
| $200$ | $80{,}000$ | $45.8$ | $0.978216$ |
| $400$ | $320{,}000$ | $91.6$ | $0.978469$ |
| $800$ | $1{,}280{,}000$ | $183.1$ | $0.978599$ |

Converges smoothly toward the exact $60^\circ$-rhombus-to-square continuum factor $0.9782$–$0.9787$ (at $N_1=200$, exact rhombus continuum agrees with the lattice sum to $1.76\times 10^{-5}$).

---

## 7. Weakest Step & Honest Caveats

1. **Fundamental philosophical/criterion ambiguity (dominant uncertainty, ~5 orders of magnitude):** The DP model alone does not dictate *which* physical record constitutes a definite macroscopic outcome. Depending on whether one requires localization of an electronic/ionic state (EMPTY), a 1 nm axonal bilayer swelling ($R_{0,\max}\sim 1.7\times 10^{-7}\text{ m}$), a $2\text{ mg}$ piezo mirror within $1\ \mu\text{s}$ ($7.6\times 10^{-5}\text{ m}$), a $10\ \mu\text{m}$ cloud droplet ($3.3\times 10^{-4}\text{ m}$), a $25\ \mu\text{m}$ 3D cube ($9.0\times 10^{-4}$–$6.5\times 10^{-3}\text{ m}$), a bubble-chamber bubble ($0.20\text{ m}$, chamber-wall dependent), or a mechanical relay/pointer ($6.7\text{ m}$), the upper bound varies by orders of magnitude—while the radiation lower bound $4.5\times 10^{-10}\text{ m}$ is fixed experimentally.
2. **Biological/neural physiological modeling:** The $10^7$-neuron $1\text{ nm}$ bilayer-swelling estimate treats $10^7$ planar axon membranes incoherently and assumes net outward lipid-bilayer displacement (rather than volume-conserving transmembrane water exchange); it is an order-of-magnitude benchmark rather than a neurophysiological theorem. By contrast, our **EMPTY** verdicts for the 6-photon retinal rod cascade and pure $\mathrm{Na}^+$ transmembrane flux are robust (margins of $10^3$–$10^6\times$).
3. **Rigid-body / Markovian / Newtonian approximations:** All calculations assume Markovian white noise (non-Markovian colored noise weakens XENONnT's lower bound while tightening $\tau$, keeping $R_{0,\max}$ valid as an upper bound), ignore relativistic magnetic/spin terms, and treat the $140\text{ mg}$ PZT block in Salart (2008) as an effective rigid shift of $6.3\text{ nm}$ rather than a linear strain profile (exact strain profile differs by $O(1)$).

---

## 8. Reproduction Command

All files live in `submission/PC-010422/`. Total runtime is ~2.5 min on 1 CPU core (< 300 MB RAM):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-010422/compute_dp_bounds.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-010422/make_plots_and_extra_checks.py
```

Generated artifacts: `dp_results.json`, `extra_checks.json`, `dp_collapse_landscape.png`, `dp_allowed_windows.png`.

---

## 9. Primary Sources Opened and Cited

1. L. Figurato, M. Dirindin, J. L. Gaona-Reyes, M. Carlesso, A. Bassi, and S. Donadi, *On the effectiveness of the collapse in the Diósi–Penrose model*, New J. Phys. **26**, 113004 (2024), arXiv:2406.18494.
2. L. Figurato, PhD Thesis, University of Trieste (2026), Ch. 4 (`tesi PhD Laria Figurato.pdf`).
3. XENON Collaboration (E. Aprile et al.), *Challenging Spontaneous Quantum Collapse with the XENONnT Dark Matter Detector*, Phys. Rev. Lett. **136**, 120201 (2026), arXiv:2506.05507, doi:10.1103/2jm3-4976.
4. C. Curceanu, N. Bortolotti, L. Diósi, S. Manti, and K. Piscicchia, *Did the Gran Sasso Experiment Rule Out the Diósi–Penrose Theory? Musing on the 2021 Result and the Present Experimental Status*, Quantum Rep. **8**, 131 (2026), doi:10.3390/quantum8040131.
5. G. Quandt-Wiese, *How long single-photon detectors stay in quantum superpositions during detection according to the Diósi–Penrose criterion*, AIP Advances **16**, 035039 (2026), arXiv:1701.00353.
6. D. Salart, A. Baas, J. A. W. van Houwelingen, N. Gisin, and H. Zbinden, *Space-like Separation in a Bell Test assuming Gravitationally Induced Collapses*, Phys. Rev. Lett. **100**, 220404 (2008), arXiv:0803.2425.
7. S. Donadi, K. Piscicchia, C. Curceanu, L. Diósi, M. Laubenstein, and A. Bassi, *Underground test of gravity-related wave function collapse*, Nature Phys. **17**, 74–78 (2021), arXiv:2111.13490.
8. MAJORANA Collaboration (I. J. Arnquist et al.), *Search for Spontaneous Radiation from Wave Function Collapse in the Majorana Demonstrator*, Phys. Rev. Lett. **129**, 080401 (2022); Erratum **130**, 239902 (2023), arXiv:2202.01343.
9. A. Vinante and H. Ulbricht, *Gravity-related collapse of the wave function and spontaneous heating: revisiting the experimental bounds*, AVS Quantum Sci. **3**, 045602 (2021), arXiv:2109.14980.
10. S. Manti, N. Bortolotti, L. Diósi, K. Piscicchia, and C. Curceanu, *Atomic correlation effects in collapse-induced spontaneous radiation*, arXiv:2608.07205 (2026).
11. A. Bassi, D.-A. Deckert, and L. Ferialdi, *Breaking quantum linearity: constraints from human perception and cosmological implications*, EPL **92**, 50006 (2010), arXiv:1011.3767.
