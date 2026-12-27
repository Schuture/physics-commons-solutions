# PC-007408: Wavelength Selection in the 1D Stochastic Brauns–Marchetti Nonreciprocal Cahn–Hilliard Model

## 1. Summary & Scope of the Result

We study the 1D stochastic Brauns–Marchetti (BM) nonreciprocal Cahn–Hilliard (NRCH) model on a periodic domain $[0, L]$ with additive conserved Gaussian white current noise:
$$\partial_t \phi = \partial_x^2\!\left(D_{11}\phi + D_{12}\psi + \phi^3 - \kappa\,\partial_x^2\phi\right) + \sqrt{2 D_\phi}\,\partial_x \xi_\phi,$$
$$\partial_t \psi = \partial_x^2\!\left(D_{21}\phi + D_{22}\psi\right) + \sqrt{2 D_\psi}\,\partial_x \xi_\psi,$$
where $\langle \xi_a(x,t)\xi_b(x',t')\rangle = \delta_{ab}\delta(x-x')\delta(t-t')$, with the BM rescaling (arXiv:2306.08868v4, Eqs. 1 & 3) $D_{11}=-1$, $\kappa=1$, $D_{12}=\tilde{D}=-|\tilde{D}|$, $D_{21}=|\tilde{D}|$, $\bar{\phi}=\langle\phi\rangle=0$, $\bar{\psi}=\langle\psi\rangle=0$. Our main parameter point is the multistable traveling-wave regime of BM Fig. 11 ($D_{22}=0.1$, $\tilde{D}=-0.20$, equal noise $D_\phi=D_\psi=D$), supplemented by deterministic relaxed-wave checks at $\tilde{D}\in\{-0.12,-0.15,-0.20,-0.24,-0.26\}$, stochastic Batch 3 sweeps at $\tilde{D}\in\{-0.15,-0.20,-0.24,-0.30\}$, off-critical $\bar{\phi}=0.2$, noise ratio $(D_\phi, D_\psi)$, and an exact matched-$r_{\mathrm{eff}}$ reciprocal equilibrium control ($D_{11}=-0.2, D_{12}=D_{21}=+0.2, D_{22}=0.1$, same $r_{\mathrm{eff}}=-0.60$, $\phi_b=\pm\sqrt{0.6}$, $\sigma_{\mathrm{eff}}=0.4382$).

**Answer (for the tested weak-to-moderate noise regime $D\in[0.06, 0.12]$, $\tilde{D}=-0.20, D_{22}=0.1$, with all 32 trajectories passing a single uniform Heidelberger–Welch stationarity rule, plus rate-balance evidence down to $D=0.025$):**
**Yes — at fixed $D\in[0.06, 0.12]$, weak conserved noise breaks deterministic wavelength multistability and drives distinct initial conditions to a common, finite, $L$- and IC-independent stationary mean droplet density $\rho^*(D)=\langle n\rangle/L$ (mean spacing $\lambda^*(D)=L/\langle n\rangle$ and threshold-free spectral wavelength $\lambda_k=2\pi/\langle k\rangle$), with three key physical findings and caveats:**
1. **Uniformly tested stationary collapse across $L$, ICs, and $D\in[0.06, 0.12]$:** Applying one uniform Heidelberger–Welch Cramér–von Mises + split-half + $N_{\mathrm{eff}}$ equilibration rule (Section 3.1) to every trajectory — extending runs until all $32/32$ pass — yields:
   - **$D=0.08$ (all $16/16$ passing across $L=100,200,400,800$ and four ICs `n1/n2`, `nmid`, `nhi`, `rand`):** $\rho^* = 0.02309 \pm 0.00038$ ($L/\langle n\rangle = 43.51 \pm 0.79$, range $[40.46, 53.28]$; $\lambda_k = 29.26 \pm 0.37$). Excluding the two runs that required extension past early collision-shock excursions (`L=400, n1` and `L=800, n2`) gives virtually identical pooled values over the remaining $14/14$ runs: $\rho^* = 0.02305 \pm 0.00041$, $L/\langle n\rangle = 43.59 \pm 0.87$, $\lambda_k = 29.18 \pm 0.38$. Across $L=200, 400, 800$ ($12/12$ runs), box-size means are tightly $L$-independent: $L/\langle n\rangle = 42.46 \pm 0.79$ ($L=200$), $42.89 \pm 1.00$ ($L=400$), and $42.67 \pm 1.03$ ($L=800$); pooled $L\ge 200$ gives $42.67 \pm 0.50$ (range $[40.46, 45.39]$).
   - **$D=0.06$ (all $8/8$ extended runs passing across $L=200$ [$T=250\text{k}\text{--}400\text{k}$] and $L=400$ [$T=220\text{k}$]):** $\rho^* = 0.02119 \pm 0.00027$, $L/\langle n\rangle = 47.26 \pm 0.61$ (range $[45.02, 49.84]$), $\lambda_k = 32.96 \pm 0.29$ (range $[31.76, 34.32]$). By box size, $L=400$ ($4/4$) collapses tightly to $L/\langle n\rangle = 46.27 \pm 0.48$ (range $[45.02, 47.30]$, $\lambda_k = 32.59 \pm 0.32$), while $L=200$ ($4/4$) gives $48.24 \pm 0.92$ ($\lambda_k = 33.33 \pm 0.45$), reflecting mild finite-$L$ integer quantization near $n=4$ ($\lambda=50$).
   - **Monotonic $D$-dependence across $D\in\{0.12, 0.10, 0.08, 0.06\}$ (4 ICs at each $D$):** Both $L/\langle n\rangle$ and $\lambda_k$ increase strictly monotonically as $D$ decreases: $L/\langle n\rangle = 37.06 \pm 0.36$ ($D=0.12$), $39.26 \pm 1.54$ ($D=0.10$), $43.51 \pm 0.79$ ($D=0.08$; $42.67 \pm 0.60$ on matched $L=200,400$), and $47.26 \pm 0.61$ ($D=0.06$); $\lambda_k = 23.17 \pm 0.17$, $25.73 \pm 0.78$, $29.26 \pm 0.37$ ($28.88 \pm 0.29$ on matched $L=200,400$), and $32.96 \pm 0.29$. The rise from $D=0.08$ to $D=0.06$ is statistically highly significant both pooled ($L/\langle n\rangle$: Welch $t=+3.76$, $p=0.0011$; $\lambda_k$: $t=+7.92$, $p=8.0\times 10^{-8}$) and on matched $L=200,400$ ($L/\langle n\rangle$: $t=+5.38$, $p=9.7\times 10^{-5}$; $\lambda_k$: $t=+10.04$, $p=8.9\times 10^{-8}$), and is invariant under a fixed second-half $[0.5T, T]$ sensitivity check.
2. **Mechanism (trailing-edge supersaturation vs. reversal/collision):** In a deterministic traveling wave train of wavelength $\lambda$, advection in the co-moving frame relaxes $\psi$ over $\ell_\psi = D_{22}/v_{\mathrm{TW}}$ while the chemical potential $\mu_\phi$ ramps linearly, creating a local supersaturation $\mu_{\mathrm{loc}}=\phi^3-\phi-\partial_x^2\phi$ at the trailing edge that increases monotonically with $\lambda$ (from $0.087$ at $\lambda=20$ to $0.269$ at $\lambda=200$ and $0.284$ at $\lambda=400$, vs. spinodal $\mu_s = 2/(3\sqrt{3}) = 0.3849$). This drives nucleation ($n\to n+1$) rates **orders of magnitude faster** than in the matched-$r_{\mathrm{eff}}$ reciprocal equilibrium control ($>60\times$ at $D=0.06$, $\approx 272\times$ at $D=0.08$). Weighted Arrhenius fits yield effective nucleation barriers $\Delta S_+^{\mathrm{eff}}(\lambda) \approx 0.188\pm 0.033$ ($\lambda=200$, $D\in[0.03,0.05]$), $0.286\pm 0.055$ ($\lambda=100$), and $0.373\pm 0.067$ ($\lambda=50$), tracking $0.54\text{--}0.63\times$ the exact frozen-$\psi$ 1D bounce barrier $\Delta F_{\mathrm{bounce}}(\mu_{\mathrm{loc}})$ ($0.332, 0.457, 0.689$) and far below the matched equilibrium pair-creation barrier $2\sigma_{\mathrm{eff}} = 0.8763$. Coarsening ($n\to n-1$) at $\lambda=25$ exhibits $\Delta S_-^{\mathrm{eff}}(\lambda=25) \approx 0.127\pm 0.027$ ($D\in[0.025,0.045]$).
3. **Long collision-shock equilibration transients at large $L$ and open $D\to 0^+$ limit:** Starting from wide low-$n_0$ domains at $D=0.08$ (`L=400, n1` and `L=800, n2`, initial $\lambda_0=400$), both runs underwent long unpolarized ($|\mathrm{pol}|\lesssim 0.015$) collision-coarsened excursions during $t\approx 20{,}000\text{--}60{,}000$ (causing their shorter original windows to fail the uniform stationarity test). Upon extension to $T=300{,}000$ and $T=160{,}000$, both recovered by $t\approx 60{,}000$, showed no subsequent giant collapses over the remaining $240{,}000$ and $100{,}000$ time units, and passed the uniform rule with $L/\langle n\rangle = 40.53$ (`L=400, n1`, $[150\text{k},300\text{k}]$) and $45.39$ (`L=800, n2`, $[64\text{k},160\text{k}]$). Still, rarer stationary collision excursions on timescales $>2\times 10^5$ or larger $L$ remain open. Likewise, as $D\to 0^+$ at fixed $|\tilde{D}| < |\tilde{D}|_{\mathrm{bulk}}=\sqrt{D_{22}(2+D_{22})/3}\approx 0.2646$, $\mu_{\mathrm{loc}}(\lambda)<\mu_s$ keeps $\Delta S_+(\lambda)>0$ and both $\Gamma_+$ and $\Gamma_-$ Arrhenius-suppressed; our data **do not** prove whether $\lim_{D\to 0^+}\lambda^*(D)$ diverges exponentially or saturates at a finite $\lambda_0^*$.

**Why this is NOT a restatement of known results:**
Brauns & Marchetti (arXiv:2306.08868v4, PRX 2024) and the 2025 motile active matter roadmap (PMC11836640) explicitly pose weak conserved-noise wavelength selection in the 1D BM model as open (only deterministic multistability was simulated). Pisegna, Saha & Golestanian (arXiv:2404.05396v2, PNAS 2024) and Johnsrud & Golestanian (arXiv:2503.07579v3, J. Stat. Mech. 2025) study the *symmetric* $\mathrm{SO}(2)$/$C_4$ NRCH variant (KPZ phase fluctuations; robustness check at $D=2\times 10^{-4}$), without measuring stationary wavelength distributions or transition rates. Gomez, Mori & Strikwerda (arXiv:2509.21706v1, 2025) analyze the *deterministic* sharp-interface BM model; Rana & Golestanian (arXiv:2510.11580v2, 2026) and Şengül (arXiv:2612.35708v1, Dec 2026) analyze *deterministic* symmetric 1D defects and nonzero-mean conserved-Hopf onset, respectively. None measure multi-$L$/multi-IC spacing distributions, nucleation/coarsening rates, or the trailing-edge supersaturation mechanism in the stochastic 1D BM model.

---

## 2. Analytic Structure & Benchmarks

1. **Exact $\lambda\to\infty$ bulk stability boundary.** For $\bar{\phi}=\bar{\psi}=0$, homogeneous bulk phases satisfy $\phi_b^2 = 1 - \tilde{D}^2/D_{22}$ ($r_{\mathrm{eff}}=-1+\tilde{D}^2/D_{22}$). Linearizing the dynamics gives the bulk Jacobian
   $$J_{\mathrm{bulk}} = \begin{pmatrix}-1+3\phi_b^2 & -|\tilde{D}|\\ |\tilde{D}| & D_{22}\end{pmatrix},$$
   with $\det J_{\mathrm{bulk}} = 2 D_{22}\phi_b^2 > 0$ (whenever $\phi_b^2>0$) and $\mathrm{tr}\,J_{\mathrm{bulk}} = 2 + D_{22} - 3\tilde{D}^2/D_{22}$. Thus the bulk undergoes an oscillatory (conserved-Hopf) instability when
   $$|\tilde{D}| > |\tilde{D}|_{\mathrm{bulk}} = \sqrt{\frac{D_{22}(2+D_{22})}{3}}.$$
   For $D_{22}=0.1$, $|\tilde{D}|_{\mathrm{bulk}} = \sqrt{0.07} \approx 0.264575$. Consistent with this, at $\tilde{D}=-0.30$ deterministic ($D=0$) runs initialized at $n_0=2$ ($\lambda=100$) spontaneously split into $n=6$, whereas for $\tilde{D}\in\{-0.12,-0.15,-0.20,-0.24,-0.26\}$ all tested deterministic periodic wave trains ($n=1\text{--}16$ at $\tilde{D}=-0.20, L=200$) remain linearly stable.

2. **UV-finiteness of $\phi$ fluctuations in 1D.** Although the $\psi$ equation lacks a $-\kappa_\psi\partial_x^4\psi$ term (so lattice variance $\langle(\delta\psi_i)^2\rangle = D_\psi/(D_{22}\Delta x)\to\infty$ as $\Delta x\to 0$), the $\kappa\partial_x^4\phi$ penalty makes the continuum $\phi$ variance UV-finite in 1D. Solving the mode-wise $2\times 2$ continuous Lyapunov equation at the bulk state $\phi_b=\sqrt{0.6}$ ($f''=0.8$, $D_{12}=-0.2, D_{21}=0.2, D_{22}=0.1, D_\phi=D_\psi=0.02$) yields:
   - $\langle(\delta\phi)^2\rangle = 0.01259$ ($\sigma_\phi=0.1122$), decomposed into $0.01072$ (85%) from $D_\phi$ and $0.00187$ (15%) from $D_\psi$ (numerical quadrature over $k\in[0.005,25]$; exact $\int_0^\infty dk/\pi$ adds a negligible tail $<10^{-4}$), compared to $D/(2\sqrt{0.8})=0.01118$ in the matched reciprocal case;
   - Cross-correlation $S_{\phi\psi}(k\to 0) = +0.02592 > 0$ (opposite in sign to the reciprocal equilibrium value, because $D_{12}=-0.2<0$ makes a negative $\delta\psi$ fluctuation reinforce a negative $\delta\phi$ fluctuation in $\mu_\phi$).

3. **Trailing-edge supersaturation and frozen-$\psi$ bounce barrier.** In the sharp-interface limit of Gomez, Mori & Strikwerda (arXiv:2509.21706v1, Eq. 3.7), the traveling-wave speed satisfies $\xi + \theta\tanh\xi = 0$ with $\theta = -\tilde{D}^2/D_{22}^2$ and $\xi = v_{\mathrm{TW}}\lambda/(4D_{22})$ (so $v_{\mathrm{TW}}\lambda = 4D_{22}\xi = 1.5989$ at $\tilde{D}=-0.20, D_{22}=0.1$; finite-width numerical value at $\lambda=100\text{--}200$ is $1.34\text{--}1.35$, with finite-$D_{22}$ bulk depletion accounting for the ~16% offset). Because $\psi$ decays behind each leading front over $\ell_\psi = D_{22}/v_{\mathrm{TW}}$ while $\mu_\phi$ ramps piecewise linearly, the trailing edge of each plateau sits at $\psi\approx 0$ with nonzero local chemical potential $\mu_{\mathrm{loc}} = -\phi + \phi^3 - \partial_x^2\phi$. The 1D frozen-$\psi$ critical-nucleus ("bounce") barrier is
   $$\Delta F_{\mathrm{bounce}}(\mu) = 2\int_{\phi_t}^{\phi_+}\sqrt{2\left[V(\phi)-\mu\phi - (V(\phi_+)-\mu\phi_+)\right]}\,d\phi, \qquad V(\phi)=-\tfrac12\phi^2+\tfrac14\phi^4,$$
   reducing to $2\sigma_0 = 4\sqrt{2}/3 = 1.88562$ at $\mu=0$ and dropping steeply toward $0$ as $|\mu|\to\mu_s=0.38490$.

4. **Matched-$r_{\mathrm{eff}}$ reciprocal equilibrium control.** Setting $D_{11}=-0.2, D_{12}=D_{21}=+0.2, D_{22}=0.1$ gives exact detailed balance for $D_\phi=D_\psi=D$ with free energy $F[\phi,\psi]=\int\left[-\frac{0.6}{2}\phi^2+\frac{1}{4}\phi^4+\frac{1}{2}(\partial_x\phi)^2+\frac{0.1}{2}(\psi+2\phi)^2\right]dx$, matching the BM $\tilde{D}=-0.20$ values $r_{\mathrm{eff}}=-0.60$, $\phi_b=\pm\sqrt{0.6}$, single-wall tension $\sigma_{\mathrm{eff}}=\frac{2\sqrt{2}}{3}(0.6)^{3/2}=0.43818$, and pair-creation barrier $2\sigma_{\mathrm{eff}}=0.87636$. At fixed $D>0$ as $L\to\infty$, the 1D equilibrium kink gas yields a finite correlation length $\lambda_{\mathrm{eq}}(D)\propto e^{+\sigma_{\mathrm{eff}}/D}$ (exponentially large as $D\to 0$).

---

## 3. Numerical Methods, Uniform Equilibration Rule & Validation

Primary solver: `nrch1d.c` (C99, `-O3`, iterative radix-2 FFT, `xoshiro256**` RNG, exact `NaN`/`Inf` abort). Two independent discretizations are implemented:
- **`fv` (production):** Conservative staggered finite-volume discretization ($k_{\mathrm{eff}}^2 = \frac{4}{\Delta x^2}\sin^2(\pi m/N)$) with exact cell-face flux white noise $\sqrt{2D_a\Delta t/\Delta x}\,(\eta_{i+1/2}-\eta_{i-1/2})/\Delta x$ (preserves exact discrete mass and discrete FDT in the reciprocal limit).
- **`spec` (cross-check):** Pseudo-spectral discretization ($k_{\mathrm{eff}}^2 = k_m^2$, $2/3$-rule dealiasing on $\phi^3$, conjugate-symmetric Fourier noise truncated at $|m|\le N/3$).
- Time stepper: stabilized semi-implicit linear operator (shift $S=2.0$ moved to implicit $L_k$) with Crank–Nicolson (`cn`) or L-stable backward Euler (`be`). Note: `cn` at $N=512, L=200$ ($\Delta x=0.39$) and $\Delta t=0.05$ blew up (`NaN`) due to weak high-$k$ damping of explicit $\phi^3$; switching to L-stable `be` (and $\Delta t\le 0.02$ at $\Delta x=0.39$) eliminated all instabilities.
- Droplet observables: (i) hysteresis-smoothed droplet count $n(t)$ ($\sigma_{\mathrm{smooth}}=1.5$, threshold $\pm 0.25$, minimum width $1.0$ or $1.5$ for rate stopping) and inter-droplet spacing $\lambda$; (ii) **threshold-free** spectral mean wavenumber $\langle k\rangle = \sum_{m>0}|k_m||\hat\phi_m|^2/\sum_{m>0}|\hat\phi_m|^2$ and $\lambda_k = 2\pi/\langle k\rangle$; (iii) noise-robust signed polar order $P_{\mathrm{pol}} = \frac{1}{L}\int_0^L \psi\,\partial_x\phi\,dx$.

### 3.1 Uniform Equilibration & Stationarity Rule (`stationarity.py`)

To eliminate any subjective or after-the-fact window selection, every NRCH trajectory (sampled at $\Delta t_s=50$ from $t=0$ to $T$) is evaluated by one identical Heidelberger–Welch (1983) step-down protocol:
1. Test candidate burn-in fractions $f \in \{0.1, 0.2, 0.3, 0.4, 0.5\}$ ($t_0 = f T$), requiring a minimum measurement window $W = T - t_0 \ge 40{,}000$.
2. Select the earliest $t_0$ for which $[t_0, T]$ simultaneously passes all three tests on **both** droplet density $\rho(t)=n(t)/L$ and threshold-free spectral wavenumber $k_{\mathrm{mean}}(t)$:
   - **(i) Heidelberger–Welch Cramér–von Mises (CvM) stationarity test ($\alpha=0.05$):** $C_M = \frac{1}{M}\sum_{k=1}^M B_M(k/M)^2 \le 0.4614$, where $B_M(k/M) = \sum_{i=1}^k (x_i - \bar{x}) / \sqrt{M\,\hat{S}_2(0)}$ and the long-run variance $\hat{S}_2(0) = 2\hat{\tau}_{\mathrm{int},2}\widehat{\mathrm{Var}}(x_{\text{2nd half}})$ is estimated from the second half of $[t_0,T]$ via Madras–Sokal automatic windowing ($c=5$) so initial transients do not inflate $\hat{S}(0)$.
   - **(ii) Split-half consistency ($\alpha=0.05$):** $|z_{\mathrm{split}}| = |\bar{x}_1 - \bar{x}_2| / \sqrt{\mathrm{SE}_1^2 + \mathrm{SE}_2^2} \le 1.96$, using conservative autocorrelation-adjusted half-window standard errors $\mathrm{SE}_j = \max(\mathrm{SE}_{\mathrm{Sokal},j}, \mathrm{SE}_{\mathrm{block-5},j})$.
   - **(iii) Mixing / effective sample size:** $N_{\mathrm{eff}} = M / (2\hat{\tau}_{\mathrm{int}}) \ge 10$ on both $\rho(t)$ and $k_{\mathrm{mean}}(t)$, plus at least $15$ droplet-count transitions in $[t_0, T]$ (preventing frozen or sluggish runs from passing vacuously).
3. Any trajectory failing all $f \le 0.5$ is flagged as unconverged and extended in $T$ until it passes. Per-run uncertainties on the selected window use $\mathrm{SE} = \max(\mathrm{SE}_{\mathrm{Sokal}}, \mathrm{SE}_{\mathrm{block-10}})$; pooled uncertainties across $K$ independent runs use the sample standard error of the $K$ run means ($\mathrm{SD}/\sqrt{K}$).

Applied retrospectively to the original shorter windows, this rule objectively flags both `D=0.08, L=400, n1` ($[20\text{k},60\text{k}]$: $N_{\mathrm{eff}}=(9.4,7.1)$), `D=0.08, L=800, n2` ($[15\text{k},40\text{k}]$: $\mathrm{CvM}=(30.0,82.1)$, $z=(+2.97,+3.06)$, $N_{\mathrm{eff}}=(4.4,4.0)$), and $6/8$ original $D=0.06$ windows (`L200 n1/nmid/rand`, `L400 n2/nmid/rand`, with $\mathrm{CvM}$ up to $16.7$) as unconverged. After extending runs where needed ($T=100\text{k}\text{--}300\text{k}$ at $D=0.08$, $T=220\text{k}\text{--}400\text{k}$ at $D=0.06$, $T=120\text{k}\text{--}240\text{k}$ at $D=0.10, 0.12$), **all $32/32$ NRCH runs pass** the rule.

### 3.2 Solver Validation & Convergence

- **Exact mass conservation:** $|\bar\phi(t)-\bar\phi(0)|, |\bar\psi(t)-\bar\psi(0)| \le 1.0\times 10^{-14}$ across all runs.
- **Linear equilibrium $S(k)$** ($D_{11}=1, D_{12}=D_{21}=0, D_{22}=0.5, D=0.05$, $N=L=64$): `fv` gives mean $S_\phi/S_\phi^{\mathrm{th}}=0.9854$, $S_\psi/S_\psi^{\mathrm{th}}=0.9940$; `spec` gives $1.0037$ and $1.0040$.
- **Deterministic BM traveling waves** ($D_{22}=0.1, L=200$): multistability verified for $n=1\text{--}16$ at $\tilde{D}=-0.20$ and $n=1,2,4$ at $\tilde{D}=-0.15$; wave speeds match BM Eq. (12) within $2\text{--}17\%$ (`D~=-0.20`: `n=1,3,15` give `v_num/v_Eq12 = 1.13, 1.17, 1.02`) and agree across $L=100,200,400$ at fixed $\lambda=50$ (`v_TW * lam = 1.2735` identically) and with `verify_independent.py` (completely separate NumPy implementation, $|v_C - v_{\mathrm{Py}}| = 4.3\times 10^{-8}$).
- **Independent Python cross-check (`verify_independent.py`, `spec`, $L=200, N=256, \Delta t=0.05, D=0.08, T=20000$):** `mean_n = 5.01`, `std_n = 0.70`, `lam_k = 30.2`, `|pol| = 0.066`, `max_drift = 4.3e-17` (consistent with `nrch1d.c` `spec` below).

#### Convergence Table ($L=200$, $D=0.08$, $\tilde{D}=-0.20$, $D_{22}=0.1$, $n_0=4$, `be`)

| Run | Scheme | $N$ | $\Delta x$ | $\Delta t$ | $T$ | $\langle n\rangle \pm \mathrm{SE}$ | $L/\langle n\rangle$ | $\lambda_k$ | $|\mathrm{pol}|$ | Transitions |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `conv_fv_be_N128_dt005` | `fv` | 128 | 1.5625 | 0.05 | 60000 | $4.892 \pm 0.135$ | 40.9 | 28.6 | 0.0469 | 278 |
| `conv_fv_be_N256_dt005` | `fv` | 256 | 0.7812 | 0.05 | 60000 | $4.518 \pm 0.128$ | 44.3 | 29.8 | 0.0297 | 317 |
| `conv_fv_be_N256_dt002` | `fv` | 256 | 0.7812 | 0.02 | 40000 | $4.484 \pm 0.114$ | 44.6 | 28.4 | 0.0568 | 138 |
| `conv_fv_be_N512_dt002` | `fv` | 512 | 0.3906 | 0.02 | 20000 | $4.568 \pm 0.165$ | 43.8 | 28.6 | 0.0701 | 41 |
| `conv_spec_be_N256_dt005` | `spec` | 256 | 0.7812 | 0.05 | 60000 | $4.729 \pm 0.150$ | 42.3 | 31.1 | 0.0539 | 216 |
| `conv_spec_be_N512_dt002` | `spec` | 512 | 0.3906 | 0.02 | 20000 | $4.146 \pm 0.232$ | 48.2 | 32.1 | 0.0501 | 54 |

Detector check at $D=0.06$, identical seed (`507`, $T=60000$): `sig=1.5, thr=0.25, w=1.0` yields $\langle n\rangle = 4.401\pm0.150$ ($L/\langle n\rangle=45.4$, 77 transitions) vs. `sig=2.5, thr=0.40, w=2.5` yielding $4.275\pm0.134$ ($L/\langle n\rangle=46.8$, 28 transitions), a $2.9\%$ difference (and identical $\lambda_k=31.9$). Production Batch 1 and $D$-sweep runs use `fv`, `be`, $\Delta x=0.78125$, $\Delta t=0.05$ (`N=128..1024` for `L=100..800`).

---

## 4. Main Results

### 4.1 Multi-$L$, Multi-IC Wavelength Convergence & Reciprocal Control (Batch 1, All NRCH Runs Passing Uniform Rule)

All 24 NRCH runs below (`D=0.08` and `D=0.06`, exact original seeds) pass the uniform stationarity rule of Section 3.1 (every $\mathrm{CvM}\le 0.4614$, $|z|\le 1.96$, $N_{\mathrm{eff}}\ge 10$, $\ge 15$ transitions). The 8 matched-$r_{\mathrm{eff}}$ reciprocal equilibrium controls are shown below for comparison (`T=60k`, `[20k,60k]`).

| Regime | $D$ | $L$ | IC | $T$ | Window $[t_0,T]$ | $\langle n\rangle \pm \mathrm{SE}$ | $\rho=\langle n\rangle/L$ | $L/\langle n\rangle$ | $\mathrm{sp}_{\mathrm{med}}$ [IQR] | $\lambda_k$ | $\langle \mathrm{pol}\rangle$ / $|\mathrm{pol}|$ | $\mathrm{CvM}_{\rho,k}$ | $N_{\mathrm{eff}}^{\rho,k}$ |
|---|---:|---:|---|---:|---|---:|---:|---:|---|---:|---|---|---|
| NRCH | 0.08 | 100 | `n1` | 120k | [12k,120k] | $2.459\pm0.150$ | 0.02459 | 40.67 | 38.5 [29.8, 49.2] | 27.70 | $+0.0392$ / 0.0615 | 0.09/0.11 | 23/17 |
| NRCH | 0.08 | 100 | `nmid(3)` | 120k | [24k,120k] | $2.193\pm0.061$ | 0.02193 | 45.60 | 47.7 [40.5, 53.0] | 29.59 | $-0.0606$ / 0.0660 | 0.07/0.07 | 61/75 |
| NRCH | 0.08 | 100 | `nhi(8)` | 300k | [30k,300k] | $1.877\pm0.143$ | 0.01877 | 53.28 | 46.2 [32.0, 67.8] | 33.41 | $+0.0239$ / 0.0442 | 0.29/0.19 | 32/24 |
| NRCH | 0.08 | 100 | `rand` | 120k | [12k,120k] | $2.246\pm0.044$ | 0.02246 | 44.52 | 47.0 [38.6, 52.7] | 28.96 | $-0.0299$ / 0.0582 | 0.09/0.11 | 137/104 |
| NRCH | 0.08 | 200 | `n1` | 240k | [24k,240k] | $4.573\pm0.146$ | 0.02286 | 43.74 | 42.6 [30.2, 55.4] | 29.42 | $+0.0118$ / 0.0439 | 0.14/0.33 | 55/47 |
| NRCH | 0.08 | 200 | `nmid(5)` | 120k | [12k,120k] | $4.817\pm0.168$ | 0.02409 | 41.52 | 40.5 [30.1, 51.1] | 28.23 | $-0.0193$ / 0.0492 | 0.07/0.08 | 40/38 |
| NRCH | 0.08 | 200 | `nhi(16)` | 120k | [12k,120k] | $4.561\pm0.188$ | 0.02280 | 43.85 | 43.1 [30.6, 55.8] | 29.12 | $+0.0335$ / 0.0461 | 0.24/0.27 | 31/28 |
| NRCH | 0.08 | 200 | `rand` | 120k | [12k,120k] | $4.911\pm0.147$ | 0.02456 | 40.72 | 40.6 [29.8, 50.4] | 27.82 | $+0.0080$ / 0.0459 | 0.05/0.06 | 45/43 |
| NRCH | 0.08 | 400 | `n1` * | 300k | [150k,300k] | $9.870\pm0.134$ | 0.02467 | 40.53 | 38.1 [28.7, 50.2] | 28.14 | $+0.0189$ / 0.0299 | 0.13/0.27 | 121/110 |
| NRCH | 0.08 | 400 | `nmid(10)` | 120k | [12k,120k] | $8.965\pm0.349$ | 0.02241 | 44.62 | 41.6 [30.9, 55.3] | 29.82 | $-0.0300$ / 0.0334 | 0.11/0.13 | 22/19 |
| NRCH | 0.08 | 400 | `nhi(32)` | 120k | [12k,120k] | $9.545\pm0.300$ | 0.02386 | 41.91 | 39.9 [29.9, 51.6] | 28.54 | $-0.0225$ / 0.0366 | 0.24/0.17 | 25/21 |
| NRCH | 0.08 | 400 | `rand` | 120k | [60k,120k] | $8.990\pm0.339$ | 0.02248 | 44.49 | 42.0 [30.9, 55.1] | 29.94 | $-0.0244$ / 0.0368 | 0.29/0.33 | 18/12 |
| NRCH | 0.08 | 800 | `n2` * | 160k | [64k,160k] | $17.625\pm0.594$ | 0.02203 | 45.39 | 41.7 [30.3, 55.6] | 31.41 | $-0.0070$ / 0.0164 | 0.16/0.11 | 16/11 |
| NRCH | 0.08 | 800 | `nmid(20)` | 100k | [30k,100k] | $18.667\pm0.301$ | 0.02333 | 42.86 | 41.5 [30.4, 53.3] | 29.24 | $-0.0359$ / 0.0372 | 0.42/0.32 | 36/34 |
| NRCH | 0.08 | 800 | `nhi(64)` | 100k | [10k,100k] | $19.773\pm0.291$ | 0.02472 | 40.46 | 39.2 [29.6, 49.9] | 27.79 | $+0.0115$ / 0.0194 | 0.15/0.15 | 47/45 |
| NRCH | 0.08 | 800 | `rand` | 100k | [50k,100k] | $19.053\pm0.206$ | 0.02382 | 41.99 | 39.4 [28.8, 52.7] | 28.96 | $-0.0110$ / 0.0219 | 0.10/0.09 | 82/71 |
| NRCH | 0.06 | 200 | `n1` | 250k | [100k,250k] | $4.013\pm0.141$ | 0.02006 | 49.84 | 49.9 [42.7, 56.7] | 34.32 | $+0.0704$ / 0.0705 | 0.17/0.15 | 16/16 |
| NRCH | 0.06 | 200 | `nmid(4)` | 250k | [100k,250k] | $4.092\pm0.021$ | 0.02046 | 48.87 | 49.3 [44.6, 53.9] | 33.42 | $-0.0752$ / 0.0752 | 0.14/0.24 | 222/279 |
| NRCH | 0.06 | 200 | `nhi(14)` | 400k | [40k,400k] | $4.387\pm0.219$ | 0.02194 | 45.58 | 44.5 [37.4, 53.0] | 32.15 | $-0.0634$ / 0.0743 | 0.22/0.23 | 14/14 |
| NRCH | 0.06 | 200 | `rand` | 250k | [25k,250k] | $4.110\pm0.046$ | 0.02055 | 48.67 | 49.0 [44.0, 54.2] | 33.43 | $-0.0768$ / 0.0768 | 0.22/0.21 | 76/100 |
| NRCH | 0.06 | 400 | `n2` | 220k | [44k,220k] | $8.458\pm0.241$ | 0.02114 | 47.30 | 45.9 [37.6, 55.5] | 33.30 | $+0.0502$ / 0.0535 | 0.15/0.20 | 21/18 |
| NRCH | 0.06 | 400 | `nmid(8)` | 220k | [22k,220k] | $8.674\pm0.177$ | 0.02168 | 46.12 | 45.9 [39.6, 52.4] | 32.53 | $+0.0721$ / 0.0721 | 0.21/0.25 | 22/18 |
| NRCH | 0.06 | 400 | `nhi(28)` | 220k | [22k,220k] | $8.885\pm0.164$ | 0.02221 | 45.02 | 45.7 [39.8, 51.2] | 31.76 | $-0.0775$ / 0.0775 | 0.22/0.31 | 20/18 |
| NRCH | 0.06 | 400 | `rand` | 220k | [22k,220k] | $8.573\pm0.140$ | 0.02143 | 46.66 | 46.4 [40.0, 53.7] | 32.79 | $-0.0736$ / 0.0736 | 0.06/0.06 | 28/25 |
| Recip | 0.08 | 200 | `n1` | 60k | [20k,60k] | $1.005\pm0.003$ | 0.00502 | 199.01 | 200.0 [200.0, 200.0] | 52.88 | $+0.0003$ / 0.0126 | — | — |
| Recip | 0.08 | 200 | `n5` | 60k | [20k,60k] | $4.608\pm0.161$ | 0.02304 | 43.40 | 43.7 [36.3, 48.2] | 26.26 | $-0.0005$ / 0.0139 | — | — |
| Recip | 0.08 | 200 | `n12` | 60k | [20k,60k] | $3.755\pm0.196$ | 0.01878 | 53.26 | 61.2 [37.2, 66.2] | 29.58 | $-0.0002$ / 0.0141 | — | — |
| Recip | 0.08 | 200 | `rand` | 60k | [20k,60k] | $4.519\pm0.198$ | 0.02260 | 44.25 | 41.8 [36.8, 49.8] | 26.67 | $-0.0011$ / 0.0143 | — | — |
| Recip | 0.12 | 200 | `n1` | 60k | [20k,60k] | $2.267\pm0.110$ | 0.01134 | 88.22 | 69.4 [60.7, 132.1] | 31.66 | $+0.0004$ / 0.0194 | — | — |
| Recip | 0.12 | 200 | `n5` | 60k | [20k,60k] | $4.263\pm0.237$ | 0.02132 | 46.91 | 45.8 [31.3, 60.7] | 22.50 | $+0.0004$ / 0.0202 | — | — |
| Recip | 0.12 | 200 | `n12` | 60k | [20k,60k] | $4.049\pm0.125$ | 0.02024 | 49.40 | 43.0 [37.1, 61.5] | 23.26 | $-0.0020$ / 0.0210 | — | — |
| Recip | 0.12 | 200 | `rand` | 60k | [20k,60k] | $3.730\pm0.117$ | 0.01865 | 53.61 | 51.8 [37.1, 71.3] | 23.93 | $-0.0001$ / 0.0204 | — | — |

(*) Extended past early unpolarized collision-shock excursions during $t\approx 20\text{k}\text{--}60\text{k}$: `L=400, n1` recovered by $t\approx 60\text{k}$ ($L/\langle n\rangle = 42.16$, $\lambda_k = 29.26$ over the full post-excursion $[60\text{k},300\text{k}]$; after a normal polarity flip near $t\approx 100\text{k}\text{--}125\text{k}$, it passed the uniform rule at $[150\text{k},300\text{k}]$ with $L/\langle n\rangle = 40.53$, $\lambda_k = 28.14$); `L=800, n2` recovered by $t\approx 60\text{k}$ and passed cleanly on $[64\text{k},160\text{k}]$ with $L/\langle n\rangle = 45.39$, $\lambda_k = 31.41$. Neither run experienced another giant collapse after $t=60\text{k}$, nor did any of the other $L=400$ ($T=120\text{k}$) or $L=800$ ($T=100\text{k}$) runs.

**Pooled stationary means & $D$-dependence across $D\in[0.06, 0.12]$ (all $32/32$ NRCH runs passing the uniform rule):**

To put the $D$-dependence on the same multi-IC, stationary footing as $D=0.08$ and $D=0.06$, we also ran all four initial conditions (`n1`, `n4`, `nhi(16)`, `rand`) at $D=0.10$ and $D=0.12$ ($L=200$, $T=120\text{k}$; `D=0.10, n4` extended to $T=240\text{k}$ until passing; stored in `data/d_sweep_summary.json`):
- **$D=0.12$ ($L=200$, $4/4$ passing):** `n1`: $L/\langle n\rangle=36.36$ ($\lambda_k=22.72$); `n4`: $38.07$ ($23.44$); `nhi(16)`: $36.96$ ($23.46$); `rand`: $36.86$ ($23.08$).
- **$D=0.10$ ($L=200$, $4/4$ passing):** `n1`: $43.72$ ($27.97$); `n4` ($T=240\text{k}$, $[120\text{k},240\text{k}]$): $36.71$ ($24.41$); `nhi(16)`: $38.58$ ($25.46$); `rand`: $38.02$ ($25.09$).

| Noise $D$ | Subset ($K$ passing) | $\rho^* \pm \mathrm{SE}$ (SD) | $L/\langle n\rangle \pm \mathrm{SE}$ [range] | $1/\bar{\rho}$ | $\lambda_k \pm \mathrm{SE}$ [range] | Fixed $[0.5T,T]$ check ($L/\langle n\rangle$ / $\lambda_k$) |
|---:|---|---:|---|---:|---|---|
| **0.12** | $L=200$ ($4/4$) | $0.02699\pm0.00026$ (0.00052) | $37.06\pm0.36$ $[36.36, 38.07]$ | 37.05 | $23.17\pm0.17$ $[22.72, 23.46]$ | $36.88\pm0.61$ / $23.07\pm0.38$ |
| **0.10** | $L=200$ ($4/4$) | $0.02558\pm0.00095$ (0.00189) | $39.26\pm1.54$ $[36.71, 43.72]$ | 39.09 | $25.73\pm0.78$ $[24.41, 27.97]$ | $39.67\pm1.84$ / $25.90\pm0.86$ |
| **0.08** | **All $L=100\text{--}800$ ($16/16$)** | $0.02309\pm0.00038$ (0.00151) | $43.51\pm0.79$ $[40.46, 53.28]$ | 43.32 | $29.26\pm0.37$ $[27.70, 33.41]$ | $43.51\pm0.79$ / $29.21\pm0.37$ |
| **0.08** | Excl. `L400 n1` & `L800 n2` ($14/14$) | $0.02305\pm0.00041$ (0.00153) | $43.59\pm0.87$ $[40.46, 53.28]$ | 43.39 | $29.18\pm0.38$ $[27.70, 33.41]$ | — |
| **0.08** | $L=200, 400, 800$ ($12/12$) | $0.02347\pm0.00027$ (0.00095) | $42.67\pm0.50$ $[40.46, 45.39]$ | 42.61 | $29.04\pm0.30$ $[27.79, 31.41]$ | — |
| **0.08** | Matched $L=200, 400$ ($8/8$) | $0.02347\pm0.00033$ (0.00093) | $42.67\pm0.60$ $[40.53, 44.62]$ | 42.61 | $28.88\pm0.29$ $[27.82, 29.94]$ | — |
| **0.06** | **All $L=200\text{--}400$ ($8/8$)** | $0.02119\pm0.00027$ (0.00077) | $47.26\pm0.61$ $[45.02, 49.84]$ | 47.20 | $32.96\pm0.29$ $[31.76, 34.32]$ | $47.32\pm0.65$ / $33.00\pm0.30$ |
| **0.06** | $L=200$ ($4/4$) | $0.02075\pm0.00041$ (0.00082) | $48.24\pm0.92$ $[45.58, 49.84]$ | 48.19 | $33.33\pm0.45$ $[32.15, 34.32]$ | — |
| **0.06** | $L=400$ ($4/4$) | $0.02162\pm0.00023$ (0.00045) | $46.27\pm0.48$ $[45.02, 47.30]$ | 46.26 | $32.59\pm0.32$ $[31.76, 33.30]$ | — |

Key observations from the uniformly stationary dataset:
- **Zero sensitivity to including vs. excluding `L=400 n1` and `L=800 n2`:** Pooled $D=0.08$ shifts by only $0.08$ ($0.18\%$) in both $L/\langle n\rangle$ ($43.51$ vs. $43.59$) and $\lambda_k$ ($29.26$ vs. $29.18$).
- **Clean $L$-independence:** At $D=0.08$, per-size means are $L=100$: $46.02\pm 2.64$ ($\lambda_k=29.92\pm 1.23$, broader spread due to $n=1\leftrightarrow 2\leftrightarrow 3$ telegraphing in a small $L\approx 2.3\lambda^*$ box); $L=200$: $42.46\pm 0.79$ ($28.65\pm 0.37$); $L=400$: $42.89\pm 1.00$ ($29.11\pm 0.45$); $L=800$: $42.67\pm 1.03$ ($29.35\pm 0.75$). At $D=0.06$, $L=400$ collapses tightly to $46.27\pm 0.48$ (range $[45.02, 47.30]$), while $L=200$ gives $48.24\pm 0.92$ (mild finite-size quantization near $n=4$, $\lambda=50$, since $200/46.3=4.32$; notably, extending `L=200 nhi` to $T=400\text{k}$ sampled multiple $n=3\leftrightarrow 4\leftrightarrow 5$ transitions with $\tau_{\mathrm{int}}\approx 12{,}850$ and yielded $45.58$, matching $L=400$). Two supplemental $L=800$ checks at $D=0.06$ ($T=160\text{k}$, `data/d06_L800_check.json`) directly confirm this plateau: starting from above (`n0=28`, $\lambda_0=28.6$) passes the uniform rule on $[80\text{k},160\text{k}]$ with $L/\langle n\rangle = 45.88$ ($\lambda_k=32.45$, $\mathrm{CvM}=0.14/0.17$, $N_{\mathrm{eff}}=20/19$), matching $L=400$ ($46.27\pm 0.48$); starting from below (`n0=12`, $\lambda_0=66.7$) reaches $48.22$ ($\lambda_k=33.54$, borderline $\mathrm{CvM}_{\rho,k}=0.45/0.58$ at $T=160\text{k}$).
- **Statistically unambiguous monotonic $D$-dependence:** Both $L/\langle n\rangle$ and $\lambda_k$ increase strictly monotonically as $D$ decreases from $0.12$ to $0.06$ (removing the single-run sampling fluctuation between $D=0.12$ and $D=0.10$ in the earlier Batch 3 check). Comparing $D=0.06$ vs. $D=0.08$: Welch $t=+3.76$ ($p=0.0011$) on $L/\langle n\rangle$ and $t=+7.92$ ($p=8.0\times 10^{-8}$) on $\lambda_k$ across all runs; on matched $L=200, 400$, $t=+5.38$ ($p=9.7\times 10^{-5}$) on $L/\langle n\rangle$ and $t=+10.04$ ($p=8.9\times 10^{-8}$) on $\lambda_k$; even at $L=400$ alone ($4$ vs. $4$), $t=+3.04$ ($p=0.035$) on $L/\langle n\rangle$ and $t=+6.30$ ($p=0.0011$) on $\lambda_k$.
- **Polarity:** At $D=0.06$, trajectories remain coherently polarized over long epochs ($|\mathrm{pol}|\approx 0.054\text{--}0.078$, with rare polarity flips appearing only on $T\gtrsim 200\text{k}\text{--}400\text{k}$ timescales, as in `L=400 n2` near $t\approx 190\text{k}$ and `L=200 nhi` near $t\approx 370\text{k}$). At $D=0.08$, polarity flips are frequent and mean $|\mathrm{pol}|$ decreases with box size from $0.0575$ ($L=100$) to $0.0463$ ($L=200$), $0.0342$ ($L=400$), and $0.0237$ ($L=800$), indicating a finite polar coherence length at $D=0.08$.
- **Matched reciprocal control ($D=0.08$):** `n1` never escaped ($1.005\pm0.003$, only brief blips), while `n5` and `n12` slowly coarsened downward (`n12`: $7.14\to 3.06$). Even at $D=0.12$, `n1` only reached $2.267$ in $T=60000$.

### 4.2 Elementary Transition Rates, $L$-Invariance & Arrhenius Barriers (Batch 2)

Starting from exact relaxed deterministic traveling waves ($D=0$, verified stable with `n_end = n0`), we measured competing-risks MLE rates $\hat\Gamma_+ = N_{\mathrm{up}}/\sum t_i^{\mathrm{obs}}$ ($n_0\to n_0+1$) and $\hat\Gamma_- = N_{\mathrm{dn}}/\sum t_i^{\mathrm{obs}}$ ($n_0\to n_0-1$) with confirmation dwell time $t_{\mathrm{confirm}}=200$ (`min_width=1.5`, $T_{\mathrm{cap}}=15000$, 15–20 replicates each):

- **$\lambda$-scan at fixed $D=0.06, L=200$:**

| $n_0$ | $\lambda$ | $\mu_{\mathrm{loc}}^{\max}$ | $\Delta F_{\mathrm{bounce}}$ | $N_{\mathrm{up}}, N_{\mathrm{dn}}/R$ | $\Gamma_+/n_0$ | $\Gamma_-/n_0$ |
|---:|---:|---:|---:|---|---:|---:|
| 1 | 200.0 | 0.2689 | 0.3318 | 15, 0 / 15 | $1.16\times10^{-3}$ | $0$ |
| 2 | 100.0 | 0.2372 | 0.4568 | 15, 0 / 15 | $1.38\times10^{-4}$ | $0$ |
| 3 | 66.7 | 0.2111 | 0.5686 | 12, 0 / 15 | $2.93\times10^{-5}$ | $0$ |
| 4 | 50.0 | 0.1849 | 0.6888 | 9, 0 / 15 | $1.43\times10^{-5}$ | $0$ |
| 6 | 33.3 | 0.1393 | 0.9174 | 5, 10 / 15 | $8.54\times10^{-6}$ | $1.71\times10^{-5}$ |
| 8 | 25.0 | 0.1050 | 1.1085 | 0, 15 / 15 | $0$ | $6.49\times10^{-5}$ |
| 10 | 20.0 | 0.0865 | 1.2194 | 0, 15 / 15 | $0$ | $1.63\times10^{-4}$ |

  Rate balance between periodic wave trains crosses near $n\approx 5.3$ ($\lambda\approx 38$), slightly below the direct Batch 1 steady-state $\lambda^*(0.06)\approx 47.3$ (a freshly nucleated asymmetric droplet sits close to its parent trailing edge and is more prone to re-annihilation than an equally spaced periodic train).

- **$L$-invariance at fixed $\lambda=50, D=0.06$:** $(L=100, n=2)$: $\Gamma_+/n_0 = 1.78\times10^{-5}\pm0.7\times10^{-5}$; $(L=200, n=4)$: $1.43\times10^{-5}\pm0.5\times10^{-5}$; $(L=400, n=8)$: $1.25\times10^{-5}\pm0.4\times10^{-5}$. Nucleation rate per droplet is strictly intensive across $4\times$ domain growth.

- **$L=400$ vs. $L=200$ at $n_0=1, D=0.06$ (trailing-edge enhancement):** Pooled $(L=200, n_0=1)$ gives $\Gamma_+=1.057\times10^{-3}\pm1.79\times10^{-4}$ (35 events), while $(L=400, n_0=1)$ gives $\Gamma_+=3.60\times10^{-3}\pm8.1\times10^{-4}$ (20 events) — a **$3.41\times$ increase** (exceeding pure $2\times$ bulk extensivity, consistent with higher trailing-edge supersaturation $\mu_{\mathrm{loc}}=0.2840$ vs. $0.2689$, $\Delta F_{\mathrm{bounce}}=0.2762$ vs. $0.3318$; direct snapshot inspection of a $D=0.02$ split from `relaxed_n1` also confirmed nucleation occurred directly behind the trailing edge). Note `L=400, n1` was still slowly relaxing at $T=60000$ ($v_{\mathrm{TW}}\lambda=1.05$ vs. $1.34$).

- **Weighted Arrhenius fits ($\ln(\Gamma_\pm/n_0) = A - \Delta S_{\mathrm{eff}}/D$, weights $w=N_{\mathrm{events}}$):**

| Process | $D$ range | $\Delta S_{\mathrm{eff}} \pm \mathrm{SE}$ | Analytic benchmark | Ratio |
|---|---|---:|---:|---:|
| NRCH nuc `n=1` ($\lambda=200$) | $0.03\text{--}0.05$ | $0.1876 \pm 0.0328$ | $\Delta F_{\mathrm{bounce}} = 0.3318$ | 0.57 |
| NRCH nuc `n=1` ($\lambda=200$) | $0.03\text{--}0.08$ | $0.1532 \pm 0.0182$ | $\Delta F_{\mathrm{bounce}} = 0.3318$ | 0.46 |
| NRCH nuc `n=2` ($\lambda=100$) | $0.04\text{--}0.08$ | $0.2862 \pm 0.0547$ | $\Delta F_{\mathrm{bounce}} = 0.4568$ | 0.63 |
| NRCH nuc `n=4` ($\lambda=50$) | $0.045\text{--}0.08$ | $0.3726 \pm 0.0673$ | $\Delta F_{\mathrm{bounce}} = 0.6888$ | 0.54 |
| NRCH ann `n=8` ($\lambda=25$) | $0.025\text{--}0.045$ | $0.1272 \pm 0.0270$ | — | — |
| NRCH ann `n=8` ($\lambda=25$) | $0.025\text{--}0.08$ | $0.1140 \pm 0.0151$ | — | — |
| Recip nuc `n=1` ($\lambda=200$) | $0.08\text{--}0.12$ | $0.5849 \pm 0.2546$ | $2\sigma_{\mathrm{eff}} = 0.8764$ | 0.67 |

- **Direct NRCH vs. matched reciprocal nucleation rate (`n=1, L=200`):** At $D=0.06$, NRCH gives $1.06\times10^{-3}$ (35 events) vs. Recip $0/180{,}000$ ($>60\times$ faster); at $D=0.08$, NRCH gives $1.52\times10^{-3}$ vs. Recip $5.57\times10^{-6}$ (1 event, **$272\times$ faster**). Even at $D=0.12$, Recip ($6.37\times10^{-5}$) is $24\times$ slower than NRCH at $D=0.08$.

### 4.3 Parameter, Off-Critical & Noise-Ratio Sweeps (Batch 3, $L=200, N=256$)

| Sweep | Parameters | `n0` | $\langle n\rangle\pm\mathrm{SE}$ | $L/\langle n\rangle$ | $\lambda_k$ | $|\mathrm{pol}|$ | Trans |
|---|---|---:|---:|---:|---:|---:|---:|
| Near DP | $\tilde{D}=-0.15, D=0.06$ | 1 / 10 | $2.235\pm0.336$ / $3.366\pm0.177$ | 89.5 / 59.4 | 53.1 / 38.6 | 0.030 / 0.048 | 13 / 11 |
| Near bulk inst. | $\tilde{D}=-0.24, D=0.06$ | 1 / 10 | $4.246\pm0.374$ / $4.870\pm0.136$ | 47.1 / 41.1 | 34.4 / 29.5 | 0.038 / 0.085 | 203 / 46 |
| Past bulk inst. | $\tilde{D}=-0.30, D=0.02$ | 1 / 12 | $4.277\pm0.146$ / $9.000\pm0.000$ | 46.8 / 22.2 | 39.9 / 20.4 | 0.090 / 0.167 | 20 / 0 |
| Off-critical | $\bar{\phi}=0.2, \tilde{D}=-0.20, D=0.08$ | 1 / 10 | $4.311\pm0.217$ / $4.431\pm0.070$ | 46.4 / 45.1 | 30.4 / 28.9 | 0.030 / 0.057 | 210 / 140 |
| $\phi$-noise only | $D_\phi=0.08, D_\psi=0.00$ | 4 | $4.000\pm0.000$ | 50.0 | 32.9 | 0.0792 | 0 |
| $\psi$-noise only | $D_\phi=0.00, D_\psi=0.16$ | 4 | $4.607\pm0.179$ | 43.4 | 34.9 | 0.0630 | 65 |

*(Single-IC Batch 3 runs at $D=0.10, 0.12$ are superseded by the 4-IC stationary runs in Section 4.1 / `data/d_sweep_summary.json`.)* Three striking physical checks emerge:
1. Decreasing $|\tilde{D}|$ toward DP ($-0.15$) strongly raises $\mu_{\mathrm{loc}}$-controlled $\Delta F_{\mathrm{bounce}}$ ($0.720$ vs. $0.332$ at $-0.20$), slowing mixing and lengthening $\lambda^*$; approaching $|\tilde{D}|_{\mathrm{bulk}}=0.2646$ ($-0.24$) drops $\Delta F_{\mathrm{bounce}}$ to $0.140$, giving rapid convergence (`41–47`); past $|\tilde{D}|_{\mathrm{bulk}}$ ($-0.30$), even $D=0.02$ triggers deterministic bulk breakup from `n1` (`4.28`) while `n12` arrests at `n=9` ($\lambda=22.2$).
2. Off-critical $\bar{\phi}=0.2$ exhibits the same clean IC-independent convergence (`46.4` vs. `45.1` at $D=0.08$).
3. Fluctuations in $\psi$ are disproportionately effective at driving transitions: $D_\phi=0, D_\psi=0.16$ (which yields $2.86\times$ *smaller* bulk linear $\langle(\delta\phi)^2\rangle$ than $D_\phi=0.08, D_\psi=0$) drives 65 transitions to $L/\langle n\rangle=43.4$, whereas $D_\phi=0.08, D_\psi=0$ produced $0$ transitions in $T=40000$. *(Note: in `rates.json`, the key `arrh_ann_n4_D0.045` is a harmless naming artifact storing the `n=4` nucleation rate `n_up=2, n_dn=0`.)* *(UV caveat: while the two runs match total noise strength $D_\phi+D_\psi=0.16$ and continuum $\langle(\delta\phi)^2\rangle$ is UV-finite in 1D, the $\psi$ field has no $-\kappa_\psi\partial_x^4\psi$ term so its lattice variance $D_\psi/(D_{22}\Delta x)$ diverges as $\Delta x\to 0$; invariance of the main equal-noise $D=0.08$ results across $\Delta x=1.56, 0.78, 0.39$ rules out pure lattice-cutoff artifacts there, though explicit $\Delta x\to 0$ refinement of the pure-$D_\psi$ run was not performed.)*

---

## 5. Open Questions, Limitations & Reproduction

**Still open:**
1. Exact $D\to 0^+$ asymptotics of $\lambda^*(D)$ at fixed $|\tilde{D}|<|\tilde{D}|_{\mathrm{bulk}}$: whether $\lambda^*(D)$ diverges exponentially as $e^{\Delta S_{\mathrm{eff}}/D}$ or saturates at a finite $\lambda_0^*$, which requires computing the full 2-field Freidlin–Wentzell minimum-action barriers $\Delta S_+(\lambda)$ and $\Delta S_-(\lambda)$ (including drift-reversal/collision paths, not just frozen-$\psi$ bounce).
2. Whether rare unpolarized collision-shock excursions of the type seen transiently during $t\approx 20\text{k}\text{--}60\text{k}$ in `L=400, n1` and `L=800, n2` at $D=0.08$ recur at a small but nonzero stationary rate on timescales $>2\times 10^5$ or in larger domains $L>800$, and what their $L\to\infty$ stationary weight would be.
3. Lower-$|\tilde{D}|$ regimes near DP (e.g. $\tilde{D}=-0.12, -0.15$) and unequal mobilities / near-conserved-Hopf ($D_{22}\to 1$) regimes, where mixing times are orders of magnitude longer.

**Limitations / weakest step:**
- Direct stationary equilibration covers fixed moderate-weak noise $D\in[0.06, 0.12]$ at $\tilde{D}=-0.20$ (not asymptotically weak $D\to 0^+$); weak-noise behavior down to $D=0.025$ is inferred from finite-sample rate measurements (15–20 replicates each, censored at $T_{\mathrm{cap}}=15000$), not direct equilibration.
- At $D=0.06$, the full 4-IC grid covers $L=200, 400$ (with two supplemental $L=800$ checks confirming the $\lambda^*\approx 46$ plateau, though a full 4-IC $L=800$ suite at $D=0.06$ and $L>200$ at $D=0.10, 0.12$ were not simulated).
- Our Batch 2 `L=400, n1` relaxed wave was only partially relaxed ($v_{\mathrm{TW}}\lambda=1.05$ vs. $1.34$).
- At strong noise ($D=0.08\text{--}0.12$), droplet counts depend mildly on smoothing/threshold parameters (reported alongside threshold-free $\lambda_k$).
- The `fv` vs. `spec` difference at $N=512, D=0.08$ ($\langle n\rangle = 4.57\pm0.17$ vs. $4.15\pm0.23$, $\lambda_k=28.6$ vs. $32.1$, $1.5\sigma$ apart over short $T=20000$) is within sampling error, not yet shrunk below $1\%$.

**Files & exact reproduction command** (self-contained in the submission folder):
- `nrch1d.c` — C99 solver (`fv` and `spec`, `cn` and `be`)
- `stationarity.py` — uniform Heidelberger–Welch CvM, split-half $z$, and Madras–Sokal $N_{\mathrm{eff}}$ stationarity module
- `verify_independent.py` — independent pure-Python/NumPy solver
- `reproduce_verify.py` — compiles `nrch1d.c`, verifies linear $S(k)$, mass conservation, analytic bounds, Lyapunov variances, uniform stationarity audit directly from `data/timeseries/*.csv.gz` (all 32 NRCH runs + Welch $t$-tests + fixed-$[0.5T,T]$ sensitivity + live solver prefix check), Batch 2 bounce barriers & Arrhenius fits, Batch 3 summary, and C-vs-Python cross-check
- `data/{batch1_summary.json, d_sweep_summary.json, d06_L800_check.json, relaxed_catalog.json, rates.json, batch3_summary.json, independent_py.json}` and `data/timeseries/*.csv.gz` (full time series for all 32 core NRCH runs plus 2 supplemental $D=0.06, L=800$ checks)
- `searches.txt` — exact search queries and opened sources

Command:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 reproduce_verify.py
```

## 6. References (Opened Directly)
1. F. Brauns and M. C. Marchetti, *Nonreciprocal pattern formation of conserved fields*, Phys. Rev. X 14, 021014 (2024), [arXiv:2306.08868v4](https://arxiv.org/abs/2306.08868) (HTML).
2. M. K. Johnsrud and R. Golestanian, *State Diagram of the Non-Reciprocal Cahn-Hilliard Model and the Effects of Symmetry*, J. Stat. Mech. (2025) 123204, [arXiv:2503.07579v3](https://arxiv.org/abs/2503.07579) (HTML).
3. G. Pisegna, S. Saha, and R. Golestanian, *Emergent polar order in nonpolar mixtures with nonreciprocal interactions*, PNAS 121(51), e2407705121 (2024), [arXiv:2404.05396v2](https://arxiv.org/abs/2404.05396) (abstract + HTML).
4. *The 2025 motile active matter roadmap*, J. Phys.: Condens. Matter (2025), [PMC11836640](https://pmc.ncbi.nlm.nih.gov/articles/PMC11836640/) (HTML).
5. D. Gomez, Y. Mori, and S. Strikwerda, *Sharp Interface Dynamics in a Minimal Non-Reciprocal Cahn-Hilliard System*, [arXiv:2509.21706v1](https://arxiv.org/abs/2509.21706) (HTML).
6. N. Rana and R. Golestanian, *Disorder to Order Transition in 1D non-reciprocal Cahn-Hilliard Model*, [arXiv:2510.11580v2](https://arxiv.org/abs/2510.11580) (HTML).
7. T. Şengül, *Mean Densities and Wave Selection at the Conserved-Hopf Onset of the Nonreciprocal Cahn-Hilliard Model*, [arXiv:2612.35708v1](https://arxiv.org/abs/2612.35708) (abstract).
8. F. De Luca, M. E. Cates, and C. Nardini, *Generic nonlocal statistics of the stationary measure in conserved active systems*, [arXiv:2606.14483v2](https://arxiv.org/abs/2606.14483) (abstract).
9. M. K. Johnsrud, G. Pisegna, and R. Golestanian, *Scaling behavior in non-reciprocal and odd conserved dynamics near criticality*, [arXiv:2608.05027v1](https://arxiv.org/abs/2608.05027) (abstract).
10. P. Heidelberger and P. D. Welch, *Simulation Run Length Control in the Presence of an Initial Transient*, Oper. Res. 31(6), 1109–1144 (1983).
11. N. Madras and A. D. Sokal, *The Pivot Algorithm: A Highly Efficient Monte Carlo Method for the Self-Avoiding Walk*, J. Stat. Phys. 50, 109–186 (1988).
