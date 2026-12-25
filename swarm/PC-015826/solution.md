# PC-015826: Testing Colored-Noise Diósi–Penrose Collapse at Penrose’s Spatial Resolution

**Verdict:** `partial`

We test whether a **single** time-correlated (colored-noise) Diósi–Penrose (DP) dynamics and temporal spectrum $\tilde{f}(\omega)$ at Penrose's prescribed spatial resolution $R_0$ ($\simeq 5.0\times 10^{-12}\text{ m}$ for Ge at 77 K, $\simeq 4.3\times 10^{-12}\text{ m}$ for Cu below 1 mK, and material-/temperature-dependent Debye spreads $u_{x,\mathrm{rms}}(T)$ across other targets) simultaneously: (a) preserves the Penrose localization timescale $\tau_{\mathrm{DP}}=\hbar/E_{\mathrm{DP}}$ for macroscopic superpositions, (b) satisfies spontaneous X-ray/$\gamma$-ray radiation bounds (XENONnT 2026, Majorana Demonstrator 2022/2023, Gran Sasso 2021), (c) satisfies cryogenic bulk-heating bounds (Cu $<1$ mK nuclear demagnetization cryostat, plus astrophysical cross-checks), (d) satisfies mechanical force-noise bounds (LISA Pathfinder, ultracold multilayer cantilever, AURIGA, LIGO), and (e) satisfies matter-wave interferometry bounds (172 kDa Na clusters 2026, 25 kDa molecules 2019).

**Bottom line:**
1. **A wide phenomenological bandwidth window survives** across all five experimental constraints and five positive-definite temporal spectra (Lorentzian/OU, dipole $L^2$ with $\omega^{-4}$ tail, Gaussian, 4th-order super-Gaussian, and sharp band-limited boxcar), in **both** standard normalizations:
   - **Diósi convention ($c_{\mathrm{norm}}=1$):** $\Omega_c \in [5.3\times 10^6,\; 1.4\times 10^{14}]\text{ rad s}^{-1}$ (Lorentzian; **7.4 decades**; upper edge $1.0\times 10^{14}$–$2.1\times 10^{14}\text{ rad s}^{-1}$ across all five kernels) preserving $\tau_{\mathrm{DP}}$ within $10\%$ for a $10\,\mu\text{m}$ graphite cube ($d=4L$, $\tau_{\mathrm{DP}}=1.88\,\mu\text{s}$), and up to $M_{\mathrm{cross}}\simeq 6.5\times 10^{-8}\text{ kg}$ ($L\simeq 306\,\mu\text{m}$).
   - **Penrose-1996 convention ($c_{\mathrm{norm}}=8\pi$):** $\Omega_c \in [1.3\times 10^8,\; 7.2\times 10^{12}]\text{ rad s}^{-1}$ (Lorentzian; **4.7 decades**; upper edge $1.6\times 10^{13}$–$1.9\times 10^{13}\text{ rad s}^{-1}$ for steeper kernels; **4.9–5.3 decades**) preserving $\tau_{\mathrm{DP}}$ within $10\%$ for the $10\,\mu\text{m}$ graphite cube ($\tau_{\mathrm{DP}}=74.9\text{ ns}$), and up to $M_{\mathrm{cross}}\simeq 1.6\times 10^{-9}\text{ kg}$ ($L\simeq 88\,\mu\text{m}$).
2. **Cryogenic Cu bulk heating—NOT XENONnT—sets the tightest upper bound on $\Omega_c$** by 1.6–5.0 orders of magnitude across all five kernels and both normalizations. Using the **exact multiphonon harmonic-crystal dynamic structure factor** $S_M(\mathbf{q},\omega)$ (converged to $\sim 4\times 10^{-7}$, with $|N_{25}-N_{30}|=8.3\times 10^{-8}$ at $10^{13}\text{ rad s}^{-1}$ and $3.9\times 10^{-7}$ at $10^{14}\text{ rad s}^{-1}$, tail $1-\sum w_n=1.2\times 10^{-7}$, and checked against the exact $f$-sum rule, complex time-domain Bloch integral, and coherent FCC lattice interference), we show that the long-wavelength dipole approximation of Adler & Vinante (2018) breaks down at Penrose's $R_0=4.3\text{ pm}\ll a_{\mathrm{Cu}}$ ($q u_{x,\mathrm{rms}}\approx 1$) and overestimates $\Omega_c^{\max}$ by **16–42×**.
3. **Why the verdict is `partial` rather than `result`:**
   - First, while the **density-matrix** dynamics at $\mathcal{O}(G)$ (TCL2 / random-unitary potential) is mathematically consistent and survives all five experimental bounds over 4.7–7.5 decades, a **non-perturbative, Born-rule-preserving state-vector unraveling (non-Markovian SSE)** for a general interacting many-body Hamiltonian with the smeared Newtonian operator $\hat{\mu}_{R_0}(\mathbf{r})$ remains **open** (exact solutions exist only for commuting collapse/Hamiltonian operators or quadratic potentials).
   - Second, for truly heavy superpositions with $\tau_{\mathrm{DP}}\lesssim \Omega_c^{-1}$ (e.g., $M=1\text{ g}$, $d=1\text{ cm}$, $\tau_{\mathrm{DP}}^{(D)}=1.1\times 10^{-20}\text{ s}$), no colored spectrum consistent with XENONnT ($\Omega_c\le 1.5\times 10^{18}\text{ rad s}^{-1}$ even for a sharp boxcar) or Cu heating preserves the literal numerical value $\hbar/E_{\mathrm{DP}}$; instead localization crosses over to quadratic Zeno scaling $\tau_{\mathrm{coll}}\simeq\sqrt{\tau_{\mathrm{DP}}/f(0)}$ ($\sim 10^{-17}\text{ s}$ for 1 g, operationally instantaneous but slower than $\hbar/E_{\mathrm{DP}}$).
   - Third, Penrose's material- and temperature-dependent $R_0(M,T)$ is not a fixed universal constant (embedding it in a fundamental collapse law induces state-dependence/nonlinearity requiring further dynamical specification to guarantee no-signalling).
   - Fourth, Zenodo record 21630029 (`Bryant_Temporal_Propagation_v2_8.pdf`) returned HTTP 403 Forbidden (automated-traffic restriction; not bypassed), so Bryant v2.8's specific algebraic derivation could not be audited line by line.
4. **Independent literature audits (two convention/crystal-cell discrepancies found):**
   - In `arXiv:2610.35608` (Curceanu et al., *Quantum Reports* 8, 131, 2026), Majorana's corrected bound ($2.54\times 10^{-10}\text{ m}$ in $c_{\mathrm{norm}}=8\pi$) was converted to Diósi ($8.7\times 10^{-11}\text{ m}$), whereas Gran Sasso 2021 ($0.54\times 10^{-10}\text{ m}$ in $c_{\mathrm{norm}}=8\pi$) was left unconverted; in the uniform Diósi convention Gran Sasso is $R_0^{(D)}>1.84\times 10^{-11}\text{ m}$, so XENONnT ($4.5\times 10^{-10}\text{ m}$) improves on Gran Sasso by $24.4\times$, not $8.3\times$.
   - In `arXiv:1606.03637` (Helou et al. 2017) and `arXiv:2411.17588` (Dai et al. 2024), the simple-cubic cell mass $\rho a^3\approx 766\text{ u}$ was substituted for FCC Au/Pt ($4$ atoms per unit cell, $m_{\mathrm{AuPt}}=196.46\text{ u}$), overestimating the LISA Pathfinder lower bound on $R_0$ by $4^{1/3}=1.587\times$ for exact $a_{\mathrm{FCC}}$ ($1.574\times$ using Helou's rounded $a=4.0\text{ \AA}$; giving $25.5\text{ fm}$ vs. $40.1\text{ fm}$ for Helou 2017, and $181\text{ fm}$ vs. $285.5\text{ fm}$ for Dai 2024 in Diósi normalization).
   - We also note a caveat to `arXiv:2109.14980` (Vinante & Ulbricht 2021): in a *dissipative* KMS bath at $T_{\mathrm{DP}}\sim 1\text{ K}$, Cu THz phonons ($\Theta_M=310\text{ K}$) have $\exp(-\Theta_M/T_{\mathrm{DP}})\approx 2.3\times 10^{-135}$, so $T_{\mathrm{DP}}=1\text{ K}$ does **not** act as an infinite-temperature bath for THz phonons (only for modes with $\hbar\omega\ll k_B T_{\mathrm{DP}}\sim 1.3\times 10^{11}\text{ rad s}^{-1}$).

---

## 1. Unified Colored-Noise DP Dynamics & Normalization Reconciliation

### 1.1 Action/Noise Specification and $8\pi$ Factor

Couple the Gaussian-smeared mass-density operator
$$\hat{\mu}_{R_0}(\mathbf{r}) = \sum_{a=1}^{N} m_a g_{R_0}(\mathbf{r}-\hat{\mathbf{x}}_a), \qquad g_{R_0}(\mathbf{r}) = \frac{1}{(2\pi R_0^2)^{3/2}}\exp\!\left(-\frac{\mathbf{r}^2}{2R_0^2}\right),$$
to a real, zero-mean, stationary Gaussian field $\phi(\mathbf{r},t)$ via $\hat{H}_{\mathrm{int}}(t)=\int d^3r\,\hat{\mu}_{R_0}(\mathbf{r})\phi(\mathbf{r},t)$ with two-point function
$$\mathbb{E}\!\left[\phi(\mathbf{r},t)\phi(\mathbf{r}',t')\right] = c_{\mathrm{norm}}\frac{\hbar G}{|\mathbf{r}-\mathbf{r}'|} f(t-t'),$$
where $f(\tau)=f(-\tau)$ is positive-definite (Bochner's theorem) and normalized so that
$$\tilde{f}(\omega) = \int_{-\infty}^{\infty} d\tau\, e^{i\omega\tau} f(\tau) \ge 0, \qquad \tilde{f}(0) = \int_{-\infty}^{\infty} f(\tau)\,d\tau = 1.$$
The standard Markovian (white-noise) limit is recovered for $\Omega_c\to\infty$, where $f(\tau)\to\delta(\tau)$ and $\tilde{f}(\omega)\to 1$.

The normalization constant $c_{\mathrm{norm}}$ tracks the two conventions in the literature:
- **Diósi convention ($c_{\mathrm{norm}}=1$):** used by Diósi (1987, 1989, `arXiv:1404.6644`), Vinante & Ulbricht (`arXiv:2109.14980`), Piscicchia et al. (`arXiv:2301.09920`), XENONnT (`arXiv:2506.05507`), Itzhaki (`arXiv:2603.24429`), and intended in `arXiv:2610.35608`. Here $E_{\mathrm{DP}}^{(D)}=\frac{G}{2}\iint \frac{\delta\rho(\mathbf{r})\delta\rho(\mathbf{r}')}{|\mathbf{r}-\mathbf{r}'|} d^3r\,d^3r'$, $\tau_{\mathrm{DP}}^{(D)}=\hbar/E_{\mathrm{DP}}^{(D)}$, white heating rate $\frac{dE}{dt\,dM}=\frac{G\hbar}{4\sqrt{\pi}R_0^3}$, and high-energy radiation prefactor $\beta_D=\frac{Ge^2}{12\pi^{5/2}\varepsilon_0 c^3}=3.421\times 10^{-65}\text{ m}^3\text{ s}^{-1}$.
- **Penrose-1996 convention ($c_{\mathrm{norm}}=8\pi$):** used in Donadi et al. (`arXiv:2111.13490`, Eq. 3), Majorana (`arXiv:2202.01343`, Eq. 7; Erratum *PRL* 130, 239902), and Figurato et al. (`arXiv:2406.18494`, Eq. 2). All rates are $8\pi=25.132741\times$ larger, so cutoff lower bounds scale as $R_0^{(P)} = (8\pi)^{1/3} R_0^{(D)} = 2.929184\, R_0^{(D)}$.

Exact numerical checks (`verify_conventions.py`):
- Gran Sasso (`2111.13490`): $\beta_{\mathrm{GS}} = \frac{2}{3}\frac{Ge^2}{\pi^{3/2}\varepsilon_0 c^3} = 8\pi \beta_D = 8.598\times 10^{-64}\text{ m}^3\text{ s}^{-1}$; with $a=1.756\times 10^{-29}\text{ m}^3$ and $616-507=109$, $(a/109)^{1/3}=5.441\times 10^{-11}\text{ m}$ (published $R_0>0.54\times 10^{-10}\text{ m}$). In Diósi convention: $R_0^{(D)}>1.844\times 10^{-11}\text{ m}$.
- Majorana (`2202.01343` + Erratum *PRL* 130, 239902 as cited in `2610.35608`): from $R_{\mathrm{rate}}<0.0368\text{ kg}^{-1}\text{ d}^{-1}$ and 88% $^{76}$Ge ($A_{\mathrm{eff}}=75.60$), $\beta_{\mathrm{GS}} Z^2 N_a / R_{\mathrm{rate}}$ gives $R_{\mathrm{DP}}>2.544\times 10^{-10}\text{ m}$ (Erratum: $(2.54\pm 0.03)\times 10^{-10}\text{ m}$). In Diósi convention: $R_0^{(D)}>8.686\times 10^{-11}\text{ m}$ (`2610.35608`: $\approx 8.7\times 10^{-11}\text{ m}$). *(Note: `2508.18822` line 463 still quotes the pre-erratum $4.94\times 10^{-10}\text{ m}$.)*
- XENONnT (`2506.05507`): explicitly states Diósi convention in Supplemental Material. At $R_0=4.5\times 10^{-10}\text{ m}$ and $E=140\text{ keV}$, our formula gives $1.15\text{ events/(t}\cdot\text{y}\cdot\text{keV)}$ (uncancelled) and $1.23$ (cancelled $\times \epsilon$), matching `log_wfc_csl_dp_spectra.png` ($\approx 1.25$); ratio of CSL GRW to DP at 140 keV is $2.78$, matching the figure. Converted to $c_{\mathrm{norm}}=8\pi$: $R_0^{(P)}>1.318\times 10^{-9}\text{ m}$.
- Cryogenic Cu heat leak (`2109.14980`): $P_{\mathrm{white}}^{(D)}(4.3\text{ pm}) = 12.49\text{ pW/kg}$ (paper: $\approx 12\text{ pW/kg}$), $R_0^{(D)}>4.630\times 10^{-12}\text{ m}$ for $P\le 10\text{ pW/kg}$ (paper: $4.6\times 10^{-12}\text{ m}$). For $c_{\mathrm{norm}}=8\pi$: $P_{\mathrm{white}}^{(P)}(4.3\text{ pm})=313.82\text{ pW/kg}$.
- LISA Pathfinder (`1606.03637`, `2411.17588`): both papers substitute $\rho a^3 = 766.2\text{ u}$ (4 atoms per FCC Au/Pt conventional unit cell, $a=4.0\text{ \AA}$) into the simple-cubic expression, yielding $40.1\text{ fm}$ (`1606.03637`) and $285.5\text{ fm}$ (`2411.17588`). Using the single-atom mass $m_{\mathrm{AuPt}} = 196.46\text{ u}$ gives exact Diósi bounds $R_0^{(D)}>25.49\text{ fm}$ (Helou 2017, $\sqrt{S_a}=5.2\text{ fm s}^{-2}\text{ Hz}^{-1/2}$) and $R_0^{(D)}>181.4\text{ fm}$ (Dai 2024, $\Delta S_a^{\mathrm{Brown}}=0.075\text{ fm}^2\text{ s}^{-4}\text{ Hz}^{-1}$, $1\sigma$; $153.7\text{ fm}$ for one-sided $95\%$ C.L. $\times 1.645$).

### 1.2 Five Positive-Definite Temporal Kernels Tested

All five kernels satisfy $\tilde{f}(\omega)\ge 0$ everywhere and $\tilde{f}(0)=1$:

| Kernel | $\tilde{f}(\omega)$ ($x=|\omega|/\Omega_c$) | $f(\tau)$ | $g(t)/t$ ($T=\Omega_c t$) |
| :--- | :--- | :--- | :--- |
| Lorentzian (OU) | $(1+x^2)^{-1}$ | $\frac{\Omega_c}{2}e^{-\Omega_c|\tau|}$ | $1 - \frac{1-e^{-T}}{T}$ |
| Dipole $L^2$ | $(1+x^2)^{-2}$ | $\frac{\Omega_c}{4}(1+\Omega_c|\tau|)e^{-\Omega_c|\tau|}$ | $1 - \frac{3}{2T} + \frac{3+T}{2T}e^{-T}$ |
| Gaussian | $e^{-x^2}$ | $\frac{\Omega_c}{2\sqrt{\pi}}e^{-\Omega_c^2\tau^2/4}$ | $\mathrm{erf}(T/2) - \frac{2}{\sqrt{\pi}T}(1-e^{-T^2/4})$ |
| Super-Gauss ($n=4$) | $e^{-x^4}$ | $\frac{1}{\pi}\int_0^\infty \cos(\omega\tau)e^{-(\omega/\Omega_c)^4}d\omega$ | $\frac{2}{\pi T}\int_0^\infty e^{-u^4}\frac{1-\cos(uT)}{u^2}du$ |
| Boxcar (sharp) | $\Theta(1-x)$ | $\frac{\sin(\Omega_c\tau)}{\pi\tau}$ | $\frac{2}{\pi}\!\left[\mathrm{Si}(T)-\frac{1-\cos T}{T}\right]$ |

Here $g(t) = 2\int_0^t ds\int_0^s ds'\,f(s-s') = \frac{2}{\pi}\int_0^\infty d\omega\,\tilde{f}(\omega)\frac{1-\cos(\omega t)}{\omega^2}$. Analytical formulas were cross-checked against direct Wiener–Khinchin Fourier quadrature, matching to max error $1.85\times 10^{-13}$ (`results_summary.json`).

Note that the **dipole $L^2$** kernel matches the $\omega^{-4}$ high-frequency falloff of Itzhaki's growing-dipole stringy toy model (`arXiv:2603.24429`, Appendix C). The **Gaussian** convention $\tilde{f}_G(\omega)=e^{-\omega^2/\Omega_c^2}$ matches Adler & Vinante (`arXiv:1801.06857`) Eq. (32) with $t_c=1/\Omega_c$.

### 1.3 Second-Order Master Equation and Theoretical Consistency

In the second-order (TCL2) expansion in the noise (`arXiv:2406.18494`, Eq. 11), the reduced density matrix evolves as
$$\frac{d\hat{\rho}}{dt} = -\frac{i}{\hbar}[\hat{H},\hat{\rho}] - c_{\mathrm{norm}}\frac{G}{\hbar}\int_0^t ds\,f(t-s)\int\frac{d^3q}{(2\pi)^3}\frac{4\pi e^{-R_0^2 q^2}}{q^2}\left[\hat{M}_{\mathbf{q}},\left[e^{i\hat{H}(s-t)/\hbar}\hat{M}_{-\mathbf{q}}e^{-i\hat{H}(s-t)/\hbar},\hat{\rho}(t)\right]\right],$$
where $\hat{M}_{\mathbf{q}}=\sum_a m_a e^{-i\mathbf{q}\cdot\hat{\mathbf{x}}_a}$. (Checking the white limit $f(t-s)=\delta(t-s)$ with $\int_0^t \delta(t-s)\,ds = \frac{1}{2}$ reproduces $\mathcal{D}^{(D)}[\hat{\rho}]=-\frac{G}{2\hbar}\int\frac{d^3q}{(2\pi)^3}\frac{4\pi e^{-R_0^2 q^2}}{q^2}[\hat{M}_{\mathbf{q}},[\hat{M}_{-\mathbf{q}},\hat{\rho}]]$.)

Crucial consistency distinctions:
1. **Random-unitary realization (purely imaginary noise in collapse eq.) vs. genuine collapse SSE (real noise):** Because $f(\tau)$ is positive-definite, the stochastic Hermitian potential $\hat{H}_{\mathrm{int}}(t)$ defines a **manifestly CPTP, no-signalling** dynamical map $\hat{\rho}(t)=\mathbb{E}[\hat{U}_\phi(t)\hat{\rho}(0)\hat{U}_\phi^\dagger(t)]$ whose $\mathcal{O}(G)$ expansion is the TCL2 master equation above—yielding exact predictions for decoherence, heating, force noise, interferometry, and (via perturbative QED + propagator decay, Donadi & Bassi `arXiv:1408.2793`, eliminating the spurious $\tilde{f}(0)$ non-resonant term) spontaneous radiation. However, individual random-unitary trajectories remain unitary and **do not collapse** superpositions.
2. **Genuine non-Markovian collapse SSE:** Using the Diósi–Strunz / Adler–Bassi (`arXiv:0708.3624`) / Bassi–Ferialdi (`arXiv:0907.1615`) non-Markovian state-vector equation (real Gaussian noise with functional derivative $-2\int_0^t ds\,f(t-s)\frac{\delta}{\delta w_s}$), the **same** $\mathcal{O}(G)$ TCL2 master equation emerges for the ensemble average under the physical Girsanov measure $\mathbb{P}_t(dw)=\|\psi_t\|^2\mathbb{Q}(dw)$ (`arXiv:2507.06954`, Eq. 1). While exact state-vector solutions and Born-rule convergence are known for commuting $[\hat{H},\hat{\mu}]=0$ and quadratic Hamiltonians (free particle / harmonic oscillator, `arXiv:0907.1615`), **no closed-form non-perturbative Born-rule unraveling** is yet proven for a general interacting many-body crystal/atom with Gaussian-smeared Newtonian kernel $\hat{\mu}_{R_0}(\mathbf{r})$. Only the Lorentzian/OU kernel admits a finite-order classical-noise Markovian embedding ($\dot{z}=-\Omega_c z + \sqrt{2\Omega_c}\dot{W}$), and even then the quantum state-diffusion functional derivative remains history-dependent when $[\hat{H},\hat{\mu}]\neq 0$.
3. **Material-/temperature-dependent $R_0(M,T)$:** Penrose's prescription sets $R_0$ to the local constituent's positional spread in matter. This is not a fixed universal length, and implementing it dynamically as $\mu(\mathbf{r})=m|\psi(\mathbf{r})|^2$ renders the equation nonlinear in $\hat{\rho}$ (outside standard linear-noise collapse models, risking superluminal signalling). Below we evaluate **both** fixed $R_0\in\{4.3, 5.0\}\text{ pm}$ and material-/temperature-dependent $R_0(M,T)$.
4. **Dissipative KMS bath note:** In a non-dissipative colored-noise DP model (this study), there is no friction/KMS temperature. If one instead embeds DP into a thermal bath at $T_{\mathrm{DP}}\sim 1\text{ K}$ (as discussed in `arXiv:2109.14980`), Cu phonons at $\Theta_M=310\text{ K}$ have $\exp(-\Theta_M/T_{\mathrm{DP}})=2.34\times 10^{-135}$, so $T_{\mathrm{DP}}=1\text{ K}$ does **not** mimic an infinite-temperature bath for THz phonons (only for modes $\omega\ll k_B T_{\mathrm{DP}}/\hbar=1.31\times 10^{11}\text{ rad s}^{-1}$; at $T_{\mathrm{DP}}=100\text{ K}$, $e^{-\Theta_M/T_{\mathrm{DP}}}=0.045$; at $300\text{ K}$, $0.356$; at $1000\text{ K}$, $0.733$).

---

## 2. Material- and Temperature-Dependent Penrose $R_0$

In the isotropic Debye model, the 1D RMS nuclear displacement matching the crystallographic convention $R_0=\sqrt{\langle u_x^2\rangle}=\sqrt{B/(8\pi^2)}$ used in both `arXiv:2111.13490` (Ge at 77 K: $B=0.20\text{ \AA}^2\to 5.03\text{ pm}$) and `arXiv:2109.14980` (Cu $<1$ mK: $B=0.146\text{ \AA}^2\to 4.30\text{ pm}$) is
$$u_{x,\mathrm{rms}}(T) = \sqrt{\frac{3\hbar}{4 m_A \omega_D}\left[1 + 4\left(\frac{T}{\Theta_D}\right)^2\int_0^{\Theta_D/T}\frac{x\,dx}{e^x-1}\right]}, \qquad \omega_D=\frac{k_B\Theta_D}{\hbar}.$$

| Material & $T$ | Debye parameter | $R_0 = u_{x,\mathrm{rms}}$ [m] | Notes |
| :--- | :--- | :--- | :--- |
| Cu, $T<1$ mK (cryostat) | $\Theta_M=310$ K ($\Theta_D=343$ K) | $4.298\times 10^{-12}$ ($4.086\times 10^{-12}$) | Matches `2109.14980` $B=0.146\text{ \AA}^2\to 4.30\text{ pm}$ |
| Ge, $T=77$ K (Gran Sasso) | $\Theta_M=290$ K ($\Theta_D=374$ K) | $4.974\times 10^{-12}$ ($4.126\times 10^{-12}$) | Matches `2111.13490` $B=0.20\text{ \AA}^2\to 5.03\text{ pm}$ |
| Ge, $T=90$ K (Majorana) | $\Theta_M=290$ K | $5.204\times 10^{-12}$ | LN$_2$/cryocooled Ge |
| Au/Pt, $T=285$ K (LPF) | $\Theta_{\mathrm{eff}}=185$ K | $7.900\times 10^{-12}$ | 73% Au / 27% Pt ($m=196.46$ u) |
| Xe, $T=165$ K (XENONnT) | $\lambda_{\mathrm{dB}}$ / solid $\Theta_D=64$ K / liq. | $1.186$ / $2.118$ / $3.5\times 10^{-11}$ | Liquid has no lattice; all 3 + 5.0 pm tested |
| Na, $T=77$ K (Pedalino 2026) | $\Theta_D=158$ K | $1.474\times 10^{-11}$ | Metal clusters prepared at 77 K |
| Si, $T=0.1$ K (cantilever) | $\Theta_D=645$ K | $4.482\times 10^{-12}$ | Zero-point dominated |
| Silicate, $T=1200$ K (Moon) | $\Theta_D=600$ K, $m=21$ u | $1.525\times 10^{-11}$ | Interior mantle estimate |
| Silicate, $T=3000$ K (Earth) | $\Theta_D=600$ K, $m=21$ u | $2.404\times 10^{-11}$ | Mantle/core average |
| H$_2$O/ice, $T=5000$ K (Neptune) | $\Theta_D=600$ K, $m=6$ u | $5.805\times 10^{-11}$ | Order-of-magnitude core estimate |

*(Sensitivity to 3D RMS $R_{0,3\mathrm{D}}=\sqrt{3}\,u_{x,\mathrm{rms}}=7.44\text{ pm}$ for Cu is reported in Section 3.3.)*

---

## 3. All Five Constraints Evaluated with One Consistent Dynamics

### 3.1 Constraint (a): Macroscopic Localization Timescale

For two rigid mass distributions separated by $\mathbf{d}$, the TCL2 decoherence time is (`arXiv:2406.18494`, Eq. 12)
$$\tau(\mathbf{d},t) = \tau_{\mathrm{DP}}(\mathbf{d})\,\frac{t}{g(t)}, \qquad \tau_{\mathrm{DP}}(\mathbf{d}) = \frac{\hbar}{\Delta E_{\mathrm{DP}}(\mathbf{d})},$$
where $\Delta E_{\mathrm{DP}}$ combines the incoherent single-nucleus Gaussian self-energy
$$\Delta E_{\mathrm{nuc}}^{(D)} = N\frac{G m^2}{\sqrt{\pi} R_0}\left[1 - \frac{\sqrt{\pi} R_0}{d}\,\mathrm{erf}\!\left(\frac{d}{2R_0}\right)\right]$$
and the coherent bulk self-energy (evaluated with exact unit-cube integral $I_{\mathrm{cube}}=1.882312644390$, independently verified by spherical-octant `dblquad` to $\pm 2.7\times 10^{-14}$; monopole cross-term $I_{\mathrm{cross}}(4)=0.249972$ vs. $1/4=0.250000$; and exact 2D unit-square integral $I_{\mathrm{sq}}=4(\ln(1+\sqrt{2})+(1-\sqrt{2})/3)=2.973209598247$, verified by quadrature to $8.9\times 10^{-16}$).

| Benchmark ($R_0=5.0\text{ pm}$) | $M$ [kg] | $\tau_{\mathrm{DP}}^{(D)}$ [s] ($c=1$) | $\tau_{\mathrm{DP}}^{(P)}$ [s] ($c=8\pi$) | Notes |
| :--- | :--- | :--- | :--- | :--- |
| Marshall 2003 (HS, $R_0=10^{-14}$ m, $d=10^{-13}$ m) | $5\times 10^{-12}$ | $5.75\times 10^{-2}$ | $2.29\times 10^{-3}$ | Matches `2111.13490` SI ($0.0023$ s) |
| Marshall 2003 ($R_0=5\text{ pm}$, $d=10^{-13}$ m) | $5\times 10^{-12}$ | $1.68\times 10^{6}$ | $6.68\times 10^{4}$ | $d\ll R_0$ suppresses nuc. term ($\Delta E_{\mathrm{bulk}}^{(D)}=1.85\times 10^{-44}$ J) |
| Graphene plate ($L=25\,\mu\text{m}, d=4L$) | $3.99\times 10^{-16}$ | $91.2$ | $3.63$ | Matches `2406.18494` ($\sim 3$ s) |
| Graphite cube ($L=1\,\mu\text{m}, d=4L$) | $2.27\times 10^{-15}$ | $0.188$ | $7.49\times 10^{-3}$ | $c=1$: fails $\le 10$ ms even for white noise |
| Graphite cube ($L=10\,\mu\text{m}, d=4L$) | $2.27\times 10^{-12}$ | $1.88\times 10^{-6}$ | $7.49\times 10^{-8}$ | Matches `2406.18494` Fig. 3 ($\sim 6\times 10^{-8}$ s) |
| Sphere ($R=5\text{ mm}, d=1\text{ cm}$) | $10^{-3}$ | $1.13\times 10^{-20}$ | $4.49\times 10^{-22}$ | Enters Zeno regime $\tau_{\mathrm{coll}}\simeq\sqrt{\tau_{\mathrm{DP}}/f(0)}\sim 10^{-17}$ s |
| Sphere ($R=5\text{ cm}, d=10\text{ cm}$) | $1.0$ | $1.13\times 10^{-25}$ | $4.49\times 10^{-27}$ | Unphysical $\tau_{\mathrm{DP}}\ll d/c$; Zeno regime |

*(For $c_{\mathrm{norm}}=1$, the minimum graphite cube with $\tau_{\mathrm{DP}}^{(D)}\le 10\text{ ms}$ at $d=4L$ is $L=1.80\,\mu\text{m}$.)*

To preserve $\tau_{\mathrm{coll}}\le 1.1\,\tau_{\mathrm{DP}}$ (within $10\%$), we solve $g(1.1\,\tau_{\mathrm{DP}})/(1.1\,\tau_{\mathrm{DP}})=1/1.1$:
- For the $10\,\mu\text{m}$ graphite cube ($d=4L$): $\Omega_c^{\min}$ is $5.31\times 10^6$ (Lorentzian), $7.96\times 10^6$ ($L^2$), $5.99\times 10^6$ (Gaussian), $4.15\times 10^6$ (super-Gauss-4), $3.78\times 10^6\text{ rad s}^{-1}$ (boxcar) in Diósi ($c_{\mathrm{norm}}=1$); and $25.13\times$ higher ($9.49\times 10^7$–$2.00\times 10^8\text{ rad s}^{-1}$) in Penrose ($c_{\mathrm{norm}}=8\pi$).
- **Quantum-Zeno crossover mass:** Setting $\tau_{\mathrm{DP}}=10/\Omega_c^{\max}$ (at the Lorentzian Cu $10\text{ pW/kg}$ upper bound) gives $M_{\mathrm{cross}}=6.52\times 10^{-8}\text{ kg}$ ($L=306\,\mu\text{m}$) for Diósi ($c_{\mathrm{norm}}=1$) and $1.56\times 10^{-9}\text{ kg}$ ($L=88\,\mu\text{m}$) for Penrose ($c_{\mathrm{norm}}=8\pi$). Every heavier object collapses faster than at $M_{\mathrm{cross}}$ ($\tau_{\mathrm{coll}}\simeq\sqrt{\tau_{\mathrm{DP}}/f(0)}\propto M^{-1}$), but *slower* than the literal Markovian estimate $\hbar/E_{\mathrm{DP}}$ (e.g., $1{,}112\times$ slower for a $1\text{ g}$ sphere in Diósi normalization: $\tau_{\mathrm{Zeno}}=1.25\times 10^{-17}\text{ s}$ vs. $\tau_{\mathrm{DP}}=1.13\times 10^{-20}\text{ s}$).

### 3.2 Constraint (b): Spontaneous X-Ray / $\gamma$-Ray Radiation

From Piscicchia et al. (`arXiv:2301.09920`, Eq. 11–13), the colored-DP differential emission rate per unit target mass is
$$\frac{d\Gamma}{dE\,dM} = c_{\mathrm{norm}}\frac{G e^2 N_a}{12\pi^{5/2}\varepsilon_0 c^3 R_0^3 E}\,\mathcal{C}_Z(E,R_0)\,\tilde{f}(E/\hbar),$$
with the atomic coherence/cancellation factor
$$\mathcal{C}_Z(E,R_0) = N_p^2 + N_e + 2\sum_{o<o'} N_o N_{o'}\,\mathrm{sinc}\!\left(\frac{\beta|\rho_o-\rho_{o'}|E}{\hbar c}\right)e^{-\frac{\beta^2(\rho_o-\rho_{o'})^2}{4R_0^2}} + \sum_o N_o(N_o-1)\,\mathrm{sinc}\!\left(\frac{\alpha\rho_o E}{\hbar c}\right)e^{-\frac{\alpha^2\rho_o^2}{4R_0^2}} - 2N_p\sum_o N_o\,\mathrm{sinc}\!\left(\frac{\rho_o E}{\hbar c}\right)e^{-\frac{\rho_o^2}{4R_0^2}}.$$
For Xe we use the exact DFT orbital mean radii from XENONnT Supplemental Material Table S1 (`arXiv:2506.05507`), $\alpha=1.25$, $\beta=1.04$, and efficiency $\epsilon(E)=0.97\times\frac{1}{2}[1+\mathrm{erf}((E-1.8\text{ keV})/1.0\text{ keV})]$ calibrated to `log_wfc_csl_dp_spectra.png`.

**Cancellation turn-off at Penrose's $R_0$:** At $R_0=5.0\text{ pm}$, outer shells ($\rho_o\ge 0.149\text{ \AA}$ for `3d`–`5p`) satisfy $e^{-\rho_o^2/(4R_0^2)}\ll 1$ and stop cancelling the nuclear charge. At $E=1\text{ keV}$, $\mathcal{C}_{\mathrm{Xe}}(1\text{ keV}, 5\text{ pm})/\mathcal{C}_{\mathrm{Xe}}(1\text{ keV}, 4.5\text{ \AA}) = 5.00\times 10^7$, which is **$68.6\times$ larger** than naive $(4.5/0.05)^3=7.29\times 10^5$ scaling (and **$1.69\times$** larger integrated over $1$–$140\text{ keV}$).

Upper bounds on $\Omega_c$ [$\text{rad s}^{-1}$] at $R_0=5.0\text{ pm}$ (and liquid/solid Xe $R_0=24\text{ pm}$ in parentheses for XENONnT):

| Kernel | Conv. | XENONnT matched (`1–140 keV`) | XENONnT raw data (no bg sub.) | Majorana (`19–100 keV`) | Gran Sasso (`1.0–3.8 MeV`) |
| :--- | :---: | :--- | :--- | :--- | :--- |
| Lorentzian | $1$ | $6.41\times 10^{15}$ ($1.08\times 10^{17}$) | $3.64\times 10^{15}$ ($6.15\times 10^{16}$) | $7.29\times 10^{17}$ | $3.69\times 10^{20}$ |
| Dipole $L^2$ | $1$ | $1.32\times 10^{17}$ ($5.67\times 10^{17}$) | $1.24\times 10^{17}$ ($5.16\times 10^{17}$) | $5.47\times 10^{18}$ | $9.78\times 10^{20}$ |
| Gaussian | $1$ | $5.47\times 10^{17}$ ($8.77\times 10^{17}$) | $5.57\times 10^{17}$ ($9.14\times 10^{17}$) | $1.23\times 10^{19}$ | $1.09\times 10^{21}$ |
| Super-Gauss-4 | $1$ | $9.32\times 10^{17}$ ($1.22\times 10^{18}$) | $9.42\times 10^{17}$ ($1.26\times 10^{18}$) | $1.94\times 10^{19}$ | $1.38\times 10^{21}$ |
| Boxcar | $1$ | $1.52\times 10^{18}$ ($1.52\times 10^{18}$) | $3.04\times 10^{18}$ ($3.04\times 10^{18}$) | $2.89\times 10^{19}$ | $1.52\times 10^{21}$ |
| Lorentzian | $8\pi$ | $1.28\times 10^{15}$ ($2.16\times 10^{16}$) | $7.25\times 10^{14}$ ($1.23\times 10^{16}$) | $1.45\times 10^{17}$ | $7.25\times 10^{19}$ |
| Dipole $L^2$ | $8\pi$ | $5.90\times 10^{16}$ ($2.46\times 10^{17}$) | $5.54\times 10^{16}$ ($2.29\times 10^{17}$) | $2.42\times 10^{18}$ | $3.97\times 10^{20}$ |
| Gaussian | $8\pi$ | $4.66\times 10^{17}$ ($6.43\times 10^{17}$) | $4.73\times 10^{17}$ ($6.59\times 10^{17}$) | $9.97\times 10^{18}$ | $7.18\times 10^{20}$ |
| Super-Gauss-4 | $8\pi$ | $8.55\times 10^{17}$ ($1.02\times 10^{18}$) | $8.62\times 10^{17}$ ($1.04\times 10^{18}$) | $1.73\times 10^{19}$ | $1.08\times 10^{21}$ |
| Boxcar | $8\pi$ | $1.52\times 10^{18}$ ($1.52\times 10^{18}$) | $3.04\times 10^{18}$ ($3.04\times 10^{18}$) | $2.89\times 10^{19}$ | $1.52\times 10^{21}$ |

- **XENONnT sensitivity checks (`extra_checks.json`):** Varying $\alpha\in[1.0,1.5]$ shifts $\Omega_c^{\max}$ by $<0.3\%$ (Lorentzian: $6.430\times 10^{15}$ to $6.396\times 10^{15}\text{ rad s}^{-1}$). Setting $\epsilon(E)\equiv 1$ down to $1\text{ keV}$ tightens Lorentzian from $6.41\times 10^{15}$ to $4.17\times 10^{15}\text{ rad s}^{-1}$ (Gaussian: $5.47\times 10^{17}\to 4.94\times 10^{17}$). Full results for $R_0=4.3, 5.0, 12, 24, 35\text{ pm}$ are in `results_summary.json`.
- **Majorana Ge cancellation check (Slater radii):** $\mathcal{C}_{\mathrm{Ge}}/(Z^2+Z) = [0.797, 0.827, 0.901, 0.992]$ at $[19, 30, 50, 100]\text{ keV}$ for $R_0=5.0\text{ pm}$, confirming the high-energy formula is accurate to $\sim 20\%$.
- **Sub-keV Lorentzian tail & total radiated power:** At the Cu-allowed upper edge ($\Omega_c=1.43\times 10^{14}\text{ rad s}^{-1}$ for $c_{\mathrm{norm}}=1$; $7.16\times 10^{12}\text{ rad s}^{-1}$ for $c_{\mathrm{norm}}=8\pi$), the uncancelled total radiated power in Cu is only $8.1\times 10^{-23}\text{ W/kg}$ ($c_{\mathrm{norm}}=1$) or $\sim 10^{-23}\text{ W/kg}$ ($c_{\mathrm{norm}}=8\pi$), 11–12 orders below $10\text{ pW/kg}$; even at $E=1.5\text{ eV}$ in Si (where Eq. `ratecdp` is *below* its stated $1\text{ keV}$ validity limit because band structure/dielectric screening enters), the uncancelled Lorentzian tail is $\le 0.38\text{ events/(kg}\cdot\text{d}\cdot\text{eV)}$ ($c_{\mathrm{norm}}=1$), and strictly zero for the boxcar kernel. Note however that XENONnT's ionization-only (S2-only) search (`arXiv:2601.11296`, *Phys. Rev. Lett.* 137, 051003, 2026; 7.8 t·y exposure in the $40\text{–}700\text{ eV}_{\mathrm{ee}}$ region) could probe the uncancelled $40\text{ eV}$ Lorentzian tail if $R_0$ is held fixed at $5\text{ pm}$ ($\sim 1.36\times 10^4\text{ events/(t}\cdot\text{y}\cdot\text{keV)}$ at $\Omega_c=1.43\times 10^{14}\text{ rad s}^{-1}$, outside Eq. `ratecdp`'s $\ge 1\text{ keV}$ domain), whereas material-dependent Xe $R_0=24\text{–}35\text{ pm}$ gives only $10\text{–}45\text{ events/(t}\cdot\text{y}\cdot\text{keV)}$.

### 3.3 Constraint (c): Cryogenic Cu Bulk Heating (Exact Multiphonon Calculation)

From the TCL2 master equation via Fermi's Golden Rule (matching `arXiv:1801.06857` Eq. 20), the steady-state power absorbed by a crystal is
$$\frac{dE}{dt} = c_{\mathrm{norm}}\frac{G}{\hbar}\int\frac{d^3q}{(2\pi)^3}\frac{4\pi e^{-R_0^2 q^2}}{q^2}\int_{-\infty}^{\infty} d\omega\,\hbar\omega\,S_M(\mathbf{q},\omega)\,\tilde{f}(\omega),$$
where $S_M(\mathbf{q},\omega)=\frac{1}{2\pi}\int dt\,e^{-i\omega t}\langle\hat{M}_{-\mathbf{q}}(0)\hat{M}_{\mathbf{q}}(t)\rangle$. The exact $f$-sum rule $\int d\omega\,\omega\,S_M(\mathbf{q},\omega)=\frac{M\hbar q^2}{2}$ guarantees $\frac{dE}{dt\,dM}\to c_{\mathrm{norm}}\frac{G\hbar}{4\sqrt{\pi}R_0^3}$ as $\tilde{f}(\omega)\to 1$.

**Why Adler–Vinante (2018) fails at Penrose's $R_0$:** For Cu at $T<1\text{ mK}$, $R_0=4.30\text{ pm}\ll a_{\mathrm{FCC}}=3.615\text{ \AA}$, so $R_0 k_D = 0.0736$, the fraction of 1-phonon spectral weight inside the 1st Brillouin zone ($G=0$) is only $8.43\times 10^{-4}$, and nearest-neighbor coherent interference is bounded by $12\exp(-d_{\mathrm{nn}}^2/(8R_0^2))=1.73\times 10^{-191}$. Moreover, $q u_{x,\mathrm{rms}}\sim 1$ (since $R_0 = u_{x,\mathrm{rms}}$), so the dipole expansion $e^{i\mathbf{q}\cdot\mathbf{u}}\approx 1+i\mathbf{q}\cdot\mathbf{u}$ fails completely and multiphonon transitions carry $64.6\%$ of the heating power!

For a harmonic crystal in the incoherent approximation with $2W(q)=\alpha_W R_0^2 q^2$ ($\alpha_W=u_{x,\mathrm{rms}}^2/R_0^2=1$ at Penrose's $R_0$) and normalized 1-phonon distribution $p_1(\omega)=\frac{g(\omega)/\omega}{\langle\omega^{-1}\rangle}$, the $q$-integral evaluates **analytically** to give the exact heating suppression factor $\eta_{\mathrm{heat}}(\Omega_c)\equiv P/P_{\mathrm{white}}$:
$$\eta_{\mathrm{heat}}(\Omega_c) = \sum_{n=1}^{\infty} w_n(\alpha_W)\int d\omega\,\mathcal{P}_n(\omega)\,\tilde{f}(\omega), \qquad w_n(\alpha_W) = \frac{2}{\sqrt{\pi}}\frac{\Gamma(n+\frac{1}{2})}{(n-1)!}\frac{\alpha_W^{n-1}}{(1+\alpha_W)^{n+1/2}}, \qquad \mathcal{P}_n(\omega) = \frac{\omega\,p_1^{*n}(\omega)}{n\bar{\omega}_1},$$
with $\sum_{n=1}^\infty w_n(\alpha_W)=1$ identically.

**Convergence table** (Cu, $R_0=4.3\text{ pm}$, $\Theta_M=310\text{ K}$, Lorentzian; relied-upon run: $N_{\mathrm{ph}}=25, M=300$):

| $N_{\mathrm{ph}}$ | $M_{\mathrm{grid}}$ | $\sum_{n=1}^{N_{\mathrm{ph}}} w_n$ | $\eta(10^{13}\text{ rad/s})$ | $\eta(10^{14}\text{ rad/s})$ | $\eta(\infty)$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 5 | 100 | 0.9356748165 | 0.05640280 | 0.68192368 | 0.9356748165 |
| 10 | 100 | 0.9973479883 | 0.05659389 | 0.69612453 | 0.9973479883 |
| 15 | 200 | 0.9999012626 | 0.05659516 | 0.69634923 | 0.9999012626 |
| 20 | 200 | 0.9999964931 | 0.05659521 | 0.69635366 | 0.9999964931 |
| **25** | **300** | **0.9999998788** | **0.05659497** | **0.69635263** | **0.9999998788** |
| 30 | 400 | 0.9999999959 | 0.05659489 | 0.69635224 | 0.9999999959 |

Results for Cu ($T<1\text{ mK}$, $R_0=4.3\text{ pm}$, $\Theta_M=310\text{ K}$, $P_{\mathrm{lim}}=10\text{ pW/kg}$, Gloos et al. 1988 via `arXiv:2109.14980`):

| Kernel | Conv. | Exact $\Omega_c^{\max}$ | Naive Adler–Vinante | Free-recoil limit | Factorized $\tilde{f}(\omega_D)$ | $P\le 3$ pW/kg | $\Theta_D=343$ K |
| :--- | :---: | :--- | :--- | :--- | :--- | :--- | :--- |
| Lorentzian | $1$ | $1.43\times 10^{14}$ | $3.38\times 10^{15}$ | $8.29\times 10^{13}$ | $8.14\times 10^{13}$ | $2.69\times 10^{13}$ | $1.50\times 10^{14}$ |
| Dipole $L^2$ | $1$ | $2.15\times 10^{14}$ | $4.95\times 10^{15}$ | $1.25\times 10^{14}$ | $1.18\times 10^{14}$ | $4.65\times 10^{13}$ | $2.24\times 10^{14}$ |
| Gaussian | $1$ | $1.61\times 10^{14}$ | $3.63\times 10^{15}$ | $9.45\times 10^{13}$ | $8.61\times 10^{13}$ | $3.93\times 10^{13}$ | $1.68\times 10^{14}$ |
| Super-Gauss-4 | $1$ | $1.25\times 10^{14}$ | $2.64\times 10^{15}$ | $7.51\times 10^{13}$ | $5.91\times 10^{13}$ | $3.81\times 10^{13}$ | $1.30\times 10^{14}$ |
| Boxcar | $1$ | $1.04\times 10^{14}$ | $2.12\times 10^{15}$ | $6.29\times 10^{13}$ | $4.06\times 10^{13}$ | $3.50\times 10^{13}$ | $1.08\times 10^{14}$ |
| Lorentzian | $8\pi$ | $7.16\times 10^{12}$ | $2.51\times 10^{14}$ | $1.98\times 10^{12}$ | $7.36\times 10^{12}$ | $3.71\times 10^{12}$ | $7.67\times 10^{12}$ |
| Dipole $L^2$ | $8\pi$ | $1.63\times 10^{13}$ | $6.06\times 10^{14}$ | $4.07\times 10^{12}$ | $1.89\times 10^{13}$ | $1.01\times 10^{13}$ | $1.75\times 10^{13}$ |
| Gaussian | $8\pi$ | $1.64\times 10^{13}$ | $6.42\times 10^{14}$ | $3.71\times 10^{12}$ | $2.19\times 10^{13}$ | $1.10\times 10^{13}$ | $1.77\times 10^{13}$ |
| Super-Gauss-4 | $8\pi$ | $1.86\times 10^{13}$ | $7.54\times 10^{14}$ | $3.76\times 10^{12}$ | $2.98\times 10^{13}$ | $1.25\times 10^{13}$ | $2.01\times 10^{13}$ |
| Boxcar | $8\pi$ | $1.81\times 10^{13}$ | $7.54\times 10^{14}$ | $3.46\times 10^{12}$ | $4.06\times 10^{13}$ | $1.21\times 10^{13}$ | $1.95\times 10^{13}$ |

- **DOS & 1D/3D-$R_0$ sensitivity:** Replacing Debye $\Theta_M=310\text{ K}$ with a two-peak FCC Cu-like DOS (20 meV TA [2/3] + 28 meV LA [1/3]) or Einstein model ($\omega_E=\frac{3}{4}\omega_D$) shifts $\Omega_c^{\max}$ by only $1\text{–}13\%$ (Lorentzian) and $1\text{–}18\%$ (Gaussian); for 3D RMS $R_0=7.44\text{ pm}$, $P_{\mathrm{white}}^{(D)}=2.41\text{ pW/kg}<10\text{ pW/kg}$ (unconstrained) and $P_{\mathrm{white}}^{(P)}=60.5\text{ pW/kg}$ ($\Omega_c^{\max}=1.48\times 10^{13}\text{ rad s}^{-1}$ Lorentzian).
- **Future underground cryostat trajectory** (even at $P_{\mathrm{lim}}=0.1\text{ pW/kg}$, a $100\times$ improvement): Lorentzian $\Omega_c^{\max}$ drops to $3.38\times 10^{12}\text{ rad s}^{-1}$ ($c_{\mathrm{norm}}=1$) and $6.45\times 10^{11}\text{ rad s}^{-1}$ ($c_{\mathrm{norm}}=8\pi$); boxcar to $1.15\times 10^{13}$ and $3.96\times 10^{12}\text{ rad s}^{-1}$ — still leaving 3.7–6.5 decades open!
- **Astrophysical heating cross-checks** (`arXiv:2406.04463` Ocampo et al. 2024): Moon ($3\sigma$: $2.84\text{ pW/kg}$), Earth ($3\sigma$: $8.88\text{ pW/kg}$), Neptune ($20\text{ pW/kg}$). Under Penrose's $T$-dependent $R_0(T)$:
  - Diósi ($c_{\mathrm{norm}}=1$): Moon ($T=1200\text{ K}, R_0=15.3\text{ pm}$) has $P_{\mathrm{white}}/P_{\mathrm{lim}}=0.099$, Earth $0.008$, Neptune $0.0002$ (all unconstrained!).
  - Penrose ($c_{\mathrm{norm}}=8\pi$): Moon ($T=1200\text{ K}$) has $P_{\mathrm{white}}=7.03\text{ pW/kg}$ ($2.48\times$ limit), and exact finite-$T$ multiphonon calculation gives $\Omega_c^{\max}=6.84\times 10^{13}$ (Lorentzian), $9.05\times 10^{13}$ (Gaussian), $7.35\times 10^{13}\text{ rad s}^{-1}$ (boxcar) — all $4\text{–}9.5\times$ **looser** than Cu $<1\text{ mK}$. (If $R_0$ were held *universally* fixed at $4.3\text{ pm}$ in the Moon, $P_{\mathrm{white}}/P_{\mathrm{lim}}=4.40$ for $c_{\mathrm{norm}}=1$ and $110.5$ for $c_{\mathrm{norm}}=8\pi$.)

### 3.4 Constraint (d): Mechanical Force Noise

Exact single-atom DP one-sided force-noise PSD: $S_F^{(c\mathrm{DP})}(\omega) = c_{\mathrm{norm}}\frac{G\hbar}{3\sqrt{\pi}R_0^3}\left(\sum_s M_s m_s\right)\tilde{f}(\omega)$. All mechanical platforms lie **3–12 orders of magnitude below** their experimental limits even in the white-noise limit:

| Experiment | $f$ [Hz] | $S_{\mathrm{white}}/S_{\mathrm{lim}}$ ($c=1$, $4.3\text{ pm}$) | $S_{\mathrm{white}}/S_{\mathrm{lim}}$ ($c=8\pi$, $4.3\text{ pm}$) | Exact $R_0^{\min}$ ($c=1$ / $8\pi$) |
| :--- | :---: | :---: | :---: | :--- |
| LPF Helou 2017 | 0.01 | $2.08\times 10^{-7}$ | $5.24\times 10^{-6}$ | $25.5\text{ fm}$ / $74.7\text{ fm}$ |
| LPF Dai 2024 ($1\sigma$) | 0.01 | $7.51\times 10^{-5}$ | $1.89\times 10^{-3}$ | $181\text{ fm}$ / $531\text{ fm}$ |
| LPF Dai 2024 (95% CL) | 0.01 | $4.57\times 10^{-5}$ | $1.15\times 10^{-3}$ | $154\text{ fm}$ / $450\text{ fm}$ |
| Cantilever Vinante 2020 | 3532.7 | $1.13\times 10^{-9}$ | $2.84\times 10^{-8}$ | $4.48\text{ fm}$ / $13.1\text{ fm}$ |
| LIGO (`1805.10100`) | 32.5 | $2.66\times 10^{-9}$ | $6.68\times 10^{-8}$ | $5.96\text{ fm}$ / $17.4\text{ fm}$ |
| AURIGA (`1805.10100`) | 931.0 | $1.23\times 10^{-11}$ | $3.08\times 10^{-10}$ | $0.99\text{ fm}$ / $2.90\text{ fm}$ |

At Penrose's Au/Pt $285\text{ K}$ spread ($R_0=7.90\text{ pm}$), the LPF ratios drop by another factor $(7.90/4.30)^3=6.20\times$.

### 3.5 Constraint (e): Matter-Wave Interferometry

Using Toroš & Bassi (`arXiv:1601.02931`, `arXiv:1601.03672`), for a symmetric Talbot–Lau interferometer with flight time $t=L/v_z$ and grating separation $x_{\mathrm{sep}}=\lambda_{\mathrm{dB}}L/d\gg R_{\mathrm{cl}}\gg R_0$, the colored-DP contrast suppression obeys $-\ln D_{\mathrm{DP}}(x)\le 2(\Delta E_{\mathrm{nuc}}+\Delta E_{\mathrm{bulk}})t/\hbar$ (since $g(t)\le t$):
- **Pedalino et al., *Nature* 2026 (`arXiv:2507.21211`, 172 kDa Na clusters, $N\approx 7482$, $R_{\mathrm{cl}}=4\text{ nm}$, $L=0.983\text{ m}$, $v_z=160\text{ m/s}$, $d=133\text{ nm}$, $t=6.14\text{ ms}$, $x_{\mathrm{sep}}=107.2\text{ nm}$, $\mu=15.5$):** at $R_0=4.3\text{ pm}$, $\Delta E_{\mathrm{nuc}}^{(D)}=9.55\times 10^{-47}\text{ J}$, $\Delta E_{\mathrm{bulk}}^{(D)}=1.58\times 10^{-45}\text{ J}$, yielding $-\ln D_{\mathrm{DP}} \le 1.96\times 10^{-13}$ ($c_{\mathrm{norm}}=1$) and $\le 4.91\times 10^{-12}$ ($c_{\mathrm{norm}}=8\pi$) — **10–12 orders of magnitude** below observability.
- **Fein et al. 2019 (25 kDa molecules, $t=5\text{ ms}$):** $-\ln D_{\mathrm{DP}} \le 7.22\times 10^{-15}$ ($c_{\mathrm{norm}}=1$) and $\le 1.82\times 10^{-13}$ ($c_{\mathrm{norm}}=8\pi$).

---

## 4. Consolidated Bandwidth Windows & Figures

All five constraints are satisfied simultaneously for $\Omega_c \in [\Omega_c^{\min},\,\Omega_c^{\max}]$ (lower bound: $10\,\mu\text{m}$ graphite cube preserving $\tau_{\mathrm{DP}}$ within $10\%$; upper bound: minimum of Cu $<1\text{ mK}$ $10\text{ pW/kg}$, XENONnT $R_0=5.0\text{ pm}$, and Majorana $R_0=5.0\text{ pm}$ — dominated in every case by Cu heating):

| Kernel | Conv. | $\Omega_c^{\min}$ [rad/s] | $\Omega_c^{\max}$ (Cu 10 pW/kg) | $\Omega_c^{\max}$ (XENONnT 5 pm) | Window [decades] |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Lorentzian (OU) | $1$ | $5.31\times 10^{6}$ | $1.43\times 10^{14}$ | $6.41\times 10^{15}$ | **7.43** |
| Dipole $L^2$ | $1$ | $7.96\times 10^{6}$ | $2.15\times 10^{14}$ | $1.32\times 10^{17}$ | **7.43** |
| Gaussian | $1$ | $5.99\times 10^{6}$ | $1.61\times 10^{14}$ | $5.47\times 10^{17}$ | **7.43** |
| Super-Gauss-4 | $1$ | $4.15\times 10^{6}$ | $1.25\times 10^{14}$ | $9.32\times 10^{17}$ | **7.48** |
| Boxcar (sharp) | $1$ | $3.78\times 10^{6}$ | $1.04\times 10^{14}$ | $1.52\times 10^{18}$ | **7.44** |
| Lorentzian (OU) | $8\pi$ | $1.33\times 10^{8}$ | $7.16\times 10^{12}$ | $1.28\times 10^{15}$ | **4.73** |
| Dipole $L^2$ | $8\pi$ | $2.00\times 10^{8}$ | $1.63\times 10^{13}$ | $5.90\times 10^{16}$ | **4.91** |
| Gaussian | $8\pi$ | $1.51\times 10^{8}$ | $1.64\times 10^{13}$ | $4.66\times 10^{17}$ | **5.04** |
| Super-Gauss-4 | $8\pi$ | $1.04\times 10^{8}$ | $1.86\times 10^{13}$ | $8.55\times 10^{17}$ | **5.25** |
| Boxcar (sharp) | $8\pi$ | $9.49\times 10^{7}$ | $1.81\times 10^{13}$ | $1.52\times 10^{18}$ | **5.28** |

![Bandwidth windows across all 5 kernels and both normalizations](bandwidth_window.png)
![Cu multiphonon heating suppression and XENONnT atomic-cancellation spectra](observables_detail.png)

*(If one relaxes $\tilde{f}(0)=A\neq 1$, all upper bounds on $\tilde{f}$ tighten by $1/A$ while $\tau_{\mathrm{coll}}$ scales as $1/A$; preserving $\tau_{\mathrm{DP}}$ fixes $A\simeq 1$.)*

---

## 5. What Remains Open & Weakest Step

- **Open:** (1) Constructing a non-perturbative, Born-rule-preserving state-vector unraveling (non-Markovian SSE) for colored-noise DP with general interacting many-body Hamiltonians and smeared Newtonian coupling $\hat{\mu}_{R_0}(\mathbf{r})$. (2) Resolving the foundational tension between a material-/temperature-dependent Penrose $R_0(M,T)$ and universal, linear-noise, no-signalling dynamics. (3) Auditing Bryant v2.8 (Zenodo 21630029, blocked by HTTP 403) once openly accessible. (4) Testing eV-scale spontaneous emission in semiconductors/noble liquids with full solid-state dielectric response (to check Lorentzian tails below $1\text{ keV}$).
- **Weakest step:** Our XENONnT efficiency curve $\epsilon(E)$ is a smooth erf parameterization calibrated visually to `log_wfc_csl_dp_spectra.png` rather than XENONnT's private unbinned likelihood (mitigated by also computing the $\epsilon\equiv 1$ bound and zero-background-subtraction raw-data bound, which agree within $35\%$ for Lorentzian and $10\%$ for Gaussian and remain 1.6–5 decades above the controlling Cu heating bound). Similarly, the Cu heating model uses the harmonic Debye/two-peak/Einstein approximation without anharmonicity or exact first-principles Born–von Kármán DOS (variation across DOS models is $\le 13\%$ for Lorentzian and $\le 18\%$ for Gaussian).

---

## 6. Sources Opened

- `arXiv:2111.13490` — Donadi et al., *Nature Physics* 17, 74–78 (2021) [Gran Sasso]
- `arXiv:2109.14980` — Vinante & Ulbricht, *AVS Quantum Sci.* 3, 045602 (2021) [Cu cryogenic heat leak]
- `arXiv:2406.18494` — Figurato et al., *New J. Phys.* (2024) [DP effectiveness & colored exponential correlation]
- `arXiv:2610.35608` — Curceanu, Bortolotti, Diósi, Manti, Piscicchia, *Quantum Reports* 8, 131 (2026)
- `arXiv:2506.05507` — Aprile et al. (XENON Collaboration), *Phys. Rev. Lett.* 136, 120201 (2026)
- `arXiv:2202.01343` — Arnquist et al. (Majorana Collaboration), *Phys. Rev. Lett.* 129, 080401 (2022) [Erratum *PRL* 130, 239902 (2023) cited via `arXiv:2610.35608` and verified numerically from Eq. 7]
- `arXiv:2301.09920` — Piscicchia et al., *Phys. Rev. Lett.* 132, 250203 (2024) [atomic cancellation formula]
- `arXiv:2608.07205` — Manti et al. (2026) [atomic RDFs]
- `arXiv:1606.03637` — Helou, Slagmolen, McClelland, Chen, *Phys. Rev. D* 95, 084054 (2017) [LISA Pathfinder]
- `arXiv:2411.17588` — Dai, Miao, Ma (2024) [updated LISA Pathfinder]
- `arXiv:2002.09782` — Vinante et al., *Phys. Rev. Lett.* 125, 100404 (2020) [ultracold multilayer cantilever]
- `arXiv:1805.10100` — Carlesso, Ferialdi, Bassi, *Eur. Phys. J. D* 72, 159 (2018) [AURIGA, LIGO, colored CSL]
- `arXiv:1801.06857` — Adler & Vinante, *Phys. Rev. A* 97, 052119 (2018) [phonon heating]
- `arXiv:1404.6644` — Diósi, *New J. Phys.* 16, 105006 (2014) [bulk matter DP]
- `arXiv:1601.02931` — Toroš & Bassi, *J. Phys. A* 51, 115302 (2018) [interferometry]
- `arXiv:1601.03672` — Toroš, Gasbarri, Bassi, *Phys. Lett. A* (2017) [cdCSL interferometry]
- `arXiv:2507.21211` — Pedalino et al., *Nature* (2026) [172 kDa Na cluster interferometry]
- `arXiv:2603.24429` — Itzhaki (2026) [stringy colored DP-like dipole model]
- `arXiv:2406.04463` — Ocampo, Miller Bertolami, León, *JCAP* 10, 018 (2024) [Moon, Earth, icy giants, WD, pulsar]
- `arXiv:2508.18822` — Carlesso et al. (2025) [review]
- `arXiv:2507.06954` — Gundhi, Diósi, Carlesso, *Phys. Rev. A* 114, 012203 (2026) [relativistic non-Markovian collapse]
- `arXiv:0708.3624` — Adler & Bassi, *J. Phys. A* 40, 15083 (2007) [non-white collapse SSE]
- `arXiv:0907.1615` — Bassi & Ferialdi, *Phys. Rev. Lett.* 103, 050403 (2009) [exact non-Markovian trajectories]
- `arXiv:1408.2793` — Donadi & Bassi, *J. Phys. A* 48, 035305 (2015) [general colored radiation emission]
- `arXiv:2601.11296` — XENON Collaboration, *Phys. Rev. Lett.* 137, 051003 (2026) [7.8 t·y ionization-only search; abstract opened]
- *Attempted, not opened:* Zenodo 21630029 (`Bryant_Temporal_Propagation_v2_8.pdf`) returned HTTP 403 Forbidden (not bypassed).

---

## 7. Reproduction Command

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 submission/PC-015826/verify_conventions.py
python3 submission/PC-015826/colored_dp_analysis.py
python3 submission/PC-015826/extra_checks_and_plots.py
```

Outputs: `submission/PC-015826/results_summary.json`, `submission/PC-015826/extra_checks.json`, `submission/PC-015826/bandwidth_window.png`, `submission/PC-015826/observables_detail.png` (total runtime $\sim 18\text{ s}$, single CPU process, $<200\text{ MB}$ RAM).
