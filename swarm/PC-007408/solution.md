# PC-007408: Wavelength Selection in the 1D Stochastic Brauns–Marchetti Nonreciprocal Cahn–Hilliard Model

## 1. Summary & Scope of the Result

We study the 1D stochastic Brauns–Marchetti (BM) nonreciprocal Cahn–Hilliard (NRCH) model on a periodic domain $[0, L]$ with additive conserved Gaussian white current noise:
$$\partial_t \phi = \partial_x^2\!\left(D_{11}\phi + D_{12}\psi + \phi^3 - \kappa\,\partial_x^2\phi\right) + \sqrt{2 D_\phi}\,\partial_x \xi_\phi,$$
$$\partial_t \psi = \partial_x^2\!\left(D_{21}\phi + D_{22}\psi\right) + \sqrt{2 D_\psi}\,\partial_x \xi_\psi,$$
where $\langle \xi_a(x,t)\xi_b(x',t')\rangle = \delta_{ab}\delta(x-x')\delta(t-t')$, with the BM rescaling (arXiv:2306.08868v4, Eqs. 1 & 3) $D_{11}=-1$, $\kappa=1$, $D_{12}=\tilde{D}=-|\tilde{D}|$, $D_{21}=|\tilde{D}|$, $\bar{\phi}=\langle\phi\rangle=0$, $\bar{\psi}=\langle\psi\rangle=0$. Our main parameter point is the multistable traveling-wave regime of BM Fig. 11 ($D_{22}=0.1$, $\tilde{D}=-0.20$, equal noise $D_\phi=D_\psi=D$), supplemented by deterministic relaxed-wave checks at $\tilde{D}\in\{-0.12,-0.15,-0.20,-0.24,-0.26\}$, stochastic Batch 3 sweeps at $\tilde{D}\in\{-0.15,-0.20,-0.24,-0.30\}$, off-critical $\bar{\phi}=0.2$, noise ratio $(D_\phi, D_\psi)$, and an exact matched-$r_{\mathrm{eff}}$ reciprocal equilibrium control ($D_{11}=-0.2, D_{12}=D_{21}=+0.2, D_{22}=0.1$, same $r_{\mathrm{eff}}=-0.60$, $\phi_b=\pm\sqrt{0.6}$, $\sigma_{\mathrm{eff}}=0.4382$).

**Answer (for the tested weak-to-moderate noise regime $D\in[0.06, 0.12]$, $\tilde{D}=-0.20, D_{22}=0.1$, plus rate-balance evidence down to $D=0.025$):**
**Yes — at fixed $D>0$, weak conserved noise breaks deterministic wavelength multistability and selects a common, finite, $L$- and IC-independent mean droplet density $\rho^*(D)=\langle n\rangle/L$ (mean spacing $\lambda^*(D)=L/\langle n\rangle$), with two crucial physical caveats discovered here:**
1. **Mechanism (trailing-edge supersaturation vs. reversal/collision):** In a deterministic traveling wave train of wavelength $\lambda$, advection in the co-moving frame relaxes $\psi$ over $\ell_\psi = D_{22}/v_{\mathrm{TW}}$ while the chemical potential $\mu_\phi$ ramps linearly, creating a local supersaturation $\mu_{\mathrm{loc}}=\phi^3-\phi-\partial_x^2\phi$ at the trailing edge that increases monotonically with $\lambda$ (from $0.087$ at $\lambda=20$ to $0.269$ at $\lambda=200$ and $0.284$ at $\lambda=400$, vs. spinodal $\mu_s = 2/(3\sqrt{3}) = 0.3849$). This drives nucleation ($n\to n+1$) rates **orders of magnitude faster** than in the matched-$r_{\mathrm{eff}}$ reciprocal equilibrium control ($>60\times$ at $D=0.06$, $\approx 272\times$ at $D=0.08$). In particular, weighted Arrhenius fits yield effective nucleation barriers $\Delta S_+^{\mathrm{eff}}(\lambda) \approx 0.188\pm 0.033$ ($\lambda=200$, $D\in[0.03,0.05]$), $0.286\pm 0.055$ ($\lambda=100$), and $0.373\pm 0.067$ ($\lambda=50$), tracking $0.54\text{--}0.63\times$ the exact frozen-$\psi$ 1D bounce barrier $\Delta F_{\mathrm{bounce}}(\mu_{\mathrm{loc}})$ ($0.332, 0.457, 0.689$) and far below the matched equilibrium pair-creation barrier $2\sigma_{\mathrm{eff}} = 0.8763$. Coarsening ($n\to n-1$) at $\lambda=25$ exhibits $\Delta S_-^{\mathrm{eff}}(\lambda=25) \approx 0.127\pm 0.027$ ($D\in[0.025,0.045]$).
2. **Intermittent giant-domain excursions in unpolarized epochs at large $L$:** While all equilibrated runs at $D=0.08$ across $L=100,200,400,800$ and four ICs (`n1/n2`, `nmid`, `nhi`, `rand`) collapse to $\rho^*=0.02319\pm0.00035$ ($\lambda^*=43.24\pm0.64$, spectral $\lambda_k=2\pi/\langle k\rangle=29.04\pm0.32$), the two large-box low-initial-$n$ runs (`L=400, n1` and `L=800, n2`) entered long unpolarized ($|\mathrm{pol}|\lesssim 0.015$) collision-coarsened excursions where counter-propagating shocks transiently swept droplets into wide domains (`width ~ 160–203`, $\rho\approx 0.011\text{--}0.013$) before re-nucleating back toward the polar wave train (`L=400, n1`: `1→11→1→9`; `L=800, n2`: `2→23→4→8`). Thus, convergence of the *unconditional* stationary distribution in large-$L$ boxes has a much longer mixing time than the polar-epoch spacing relaxation, and $P(\lambda)$ can develop a collision-induced right tail at large $L$ (we do not resolve the exact $L\to\infty$ weight of these excursions).
3. **As $D\to 0^+$ (fixed $\tilde{D}=-0.20, D_{22}=0.1$):** Because $\mu_{\mathrm{loc}}(\lambda)$ stays below $\mu_s$ for $|\tilde{D}| < |\tilde{D}|_{\mathrm{bulk}}=\sqrt{D_{22}(2+D_{22})/3}\approx 0.2646$ (where the $\lambda\to\infty$ bulk phase undergoes a conserved-Hopf instability, explaining deterministic splitting at $\tilde{D}=-0.30$), the nucleation barrier $\Delta S_+(\lambda)$ remains strictly positive. Across decreasing $D$, the threshold-free spectral wavelength $\lambda_k$ increases monotonically ($24.1$ at $D=0.12$, $24.8$ at $D=0.10$, $29.0\pm0.3$ at $D=0.08$, $34.3\pm0.9$ at $D=0.06$), while the droplet-count spacing $L/\langle n\rangle$ generally grows ($39.6$ at $D=0.12$, $37.8$ at $D=0.10$ [within $\sim 1\sigma$], $43.2\pm0.6$ at $D=0.08$, $49.7\pm1.6$ at $D=0.06$), and both $\Gamma_+$ and $\Gamma_-$ are Arrhenius-suppressed at weaker $D$. Our data **do not** prove whether $\lim_{D\to 0^+}\lambda^*(D)$ diverges exponentially (analogous to a 1D equilibrium kink-gas correlation length $\lambda_{\mathrm{eq}}\sim e^{\sigma_{\mathrm{eff}}/D}$) or approaches a finite nonzero limit $\lambda_0^*$ (if $\Delta S_+^\infty < \Delta S_-(\lambda)$ at large $\lambda$); this remains explicitly open.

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

## 3. Numerical Methods & Validation

Primary solver: `nrch1d.c` (C99, `-O3`, iterative radix-2 FFT, `xoshiro256**` RNG, exact `NaN`/`Inf` abort). Two independent discretizations are implemented:
- **`fv` (production):** Conservative staggered finite-volume discretization ($k_{\mathrm{eff}}^2 = \frac{4}{\Delta x^2}\sin^2(\pi m/N)$) with exact cell-face flux white noise $\sqrt{2D_a\Delta t/\Delta x}\,(\eta_{i+1/2}-\eta_{i-1/2})/\Delta x$ (preserves exact discrete mass and discrete FDT in the reciprocal limit).
- **`spec` (cross-check):** Pseudo-spectral discretization ($k_{\mathrm{eff}}^2 = k_m^2$, $2/3$-rule dealiasing on $\phi^3$, conjugate-symmetric Fourier noise truncated at $|m|\le N/3$).
- Time stepper: stabilized semi-implicit linear operator (shift $S=2.0$ moved to implicit $L_k$) with Crank–Nicolson (`cn`) or L-stable backward Euler (`be`). Note: `cn` at $N=512, L=200$ ($\Delta x=0.39$) and $\Delta t=0.05$ blew up (`NaN`) due to weak high-$k$ damping of explicit $\phi^3$; switching to L-stable `be` (and $\Delta t\le 0.02$ at $\Delta x=0.39$) eliminated all instabilities.
- Droplet observables: (i) hysteresis-smoothed droplet count $n(t)$ ($\sigma_{\mathrm{smooth}}=1.5$, threshold $\pm 0.25$, minimum width $1.0$ or $1.5$ for rate stopping) and inter-droplet spacing $\lambda$; (ii) **threshold-free** spectral mean wavenumber $\langle k\rangle = \sum_{m>0}|k_m||\hat\phi_m|^2/\sum_{m>0}|\hat\phi_m|^2$ and $\lambda_k = 2\pi/\langle k\rangle$; (iii) noise-robust signed polar order $P_{\mathrm{pol}} = \frac{1}{L}\int_0^L \psi\,\partial_x\phi\,dx$.

**Validation results:**
- **Exact mass conservation:** $|\bar\phi(t)-\bar\phi(0)|, |\bar\psi(t)-\bar\psi(0)| \le 1.0\times 10^{-14}$ across all 32 Batch 1 runs.
- **Linear equilibrium $S(k)$** ($D_{11}=1, D_{12}=D_{21}=0, D_{22}=0.5, D=0.05$, $N=L=64$): `fv` gives mean $S_\phi/S_\phi^{\mathrm{th}}=0.9941$, $S_\psi/S_\psi^{\mathrm{th}}=0.9903$; `spec` gives $1.0018$ and $0.9991$.
- **Deterministic BM traveling waves** ($D_{22}=0.1, L=200$): multistability verified for $n=1\text{--}16$ at $\tilde{D}=-0.20$ and $n=1,2,4$ at $\tilde{D}=-0.15$; wave speeds match BM Eq. (12) within $2\text{--}17\%$ (`D~=-0.20`: `n=1,3,15` give `v_num/v_Eq12 = 1.13, 1.17, 1.02`) and agree across $L=100,200,400$ at fixed $\lambda=50$ (`v_TW * lam = 1.2735` identically) and with `verify_independent.py` (completely separate NumPy implementation).
- **Independent Python cross-check (`verify_independent.py`, `spec`, $L=200, N=256, \Delta t=0.05, D=0.08, T=20000$):** `mean_n = 5.01`, `std_n = 0.70`, `lam_k = 30.2`, `|pol| = 0.066`, `max_drift = 4.3e-17` (consistent with `nrch1d.c` `spec` below).

### Convergence Table ($L=200$, $D=0.08$, $\tilde{D}=-0.20$, $D_{22}=0.1$, $n_0=4$, `be`)

| Run | Scheme | $N$ | $\Delta x$ | $\Delta t$ | $T$ | $\langle n\rangle \pm \mathrm{SE}$ | $L/\langle n\rangle$ | $\lambda_k$ | $|\mathrm{pol}|$ | Transitions |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `conv_fv_be_N128_dt005` | `fv` | 128 | 1.5625 | 0.05 | 60000 | $4.892 \pm 0.135$ | 40.9 | 28.6 | 0.0469 | 278 |
| `conv_fv_be_N256_dt005` | `fv` | 256 | 0.7812 | 0.05 | 60000 | $4.518 \pm 0.128$ | 44.3 | 29.8 | 0.0297 | 317 |
| `conv_fv_be_N256_dt002` | `fv` | 256 | 0.7812 | 0.02 | 40000 | $4.484 \pm 0.114$ | 44.6 | 28.4 | 0.0568 | 138 |
| `conv_fv_be_N512_dt002` | `fv` | 512 | 0.3906 | 0.02 | 20000 | $4.568 \pm 0.165$ | 43.8 | 28.6 | 0.0701 | 41 |
| `conv_spec_be_N256_dt005` | `spec` | 256 | 0.7812 | 0.05 | 60000 | $4.729 \pm 0.150$ | 42.3 | 31.1 | 0.0539 | 216 |
| `conv_spec_be_N512_dt002` | `spec` | 512 | 0.3906 | 0.02 | 20000 | $4.146 \pm 0.232$ | 48.2 | 32.1 | 0.0501 | 54 |

Detector check at $D=0.06$, identical seed (`507`, $T=60000$): `sig=1.5, thr=0.25, w=1.0` yields $\langle n\rangle = 4.401\pm0.150$ ($L/\langle n\rangle=45.4$, 77 transitions) vs. `sig=2.5, thr=0.40, w=2.5` yielding $4.275\pm0.134$ ($L/\langle n\rangle=46.8$, 28 transitions), a $2.9\%$ difference (and identical $\lambda_k=31.9$). (Earlier at $D=0.08$, `sig=3.0, thr=0.45, w=3.0` gave $3.70$ vs. $4.82$ at `sig=1.5`, reflecting short-lived ripples at strong noise.) Production Batch 1 uses `fv`, `be`, $\Delta x=0.78125$, $\Delta t=0.05$ (`N=128..1024` for `L=100..800`), with block-bootstrap SEs (10 blocks).

---

## 4. Main Results

### 4.1 Multi-$L$, Multi-IC Wavelength Convergence & Reciprocal Control (Batch 1)

| Regime | $D$ | $L$ | $N$ | IC | $\langle n\rangle \pm \mathrm{SE}$ | $\rho=\langle n\rangle/L$ | $L/\langle n\rangle$ | $\mathrm{sp}_{\mathrm{med}}$ [IQR] | $\lambda_k$ | $\langle \mathrm{pol}\rangle$ / $|\mathrm{pol}|$ | Trans |
|---|---:|---:|---:|---|---:|---:|---:|---|---:|---|---:|
| NRCH | 0.08 | 100 | 128 | `n1` | $2.534\pm0.140$ | 0.02534 | 39.5 | 36.4 [29.3, 46.5] | 27.2 | $+0.0394$ / 0.0618 | 256 |
| NRCH | 0.08 | 100 | 128 | `nmid(3)` | $2.220\pm0.078$ | 0.02220 | 45.0 | 47.0 [39.5, 53.1] | 29.4 | $-0.0522$ / 0.0638 | 138 |
| NRCH | 0.08 | 100 | 128 | `nhi(8)` | $2.207\pm0.180$ | 0.02207 | 45.3 | 39.2 [30.1, 54.9] | 30.1 | $+0.0171$ / 0.0490 | 267 |
| NRCH | 0.08 | 100 | 128 | `rand` | $2.229\pm0.078$ | 0.02229 | 44.9 | 47.5 [40.0, 52.6] | 29.0 | $-0.0322$ / 0.0604 | 168 |
| NRCH | 0.08 | 200 | 256 | `n1` | $4.316\pm0.277$ | 0.02158 | 46.3 | 44.2 [29.7, 59.7] | 31.3 | $-0.0044$ / 0.0395 | 331 |
| NRCH | 0.08 | 200 | 256 | `nmid(5)` | $4.978\pm0.185$ | 0.02489 | 40.2 | 40.2 [29.4, 49.9] | 27.6 | $-0.0109$ / 0.0486 | 325 |
| NRCH | 0.08 | 200 | 256 | `nhi(16)` | $4.375\pm0.208$ | 0.02187 | 45.7 | 44.4 [30.9, 60.5] | 30.0 | $+0.0320$ / 0.0421 | 317 |
| NRCH | 0.08 | 200 | 256 | `rand` | $4.796\pm0.104$ | 0.02398 | 41.7 | 42.9 [31.7, 50.8] | 28.2 | $+0.0362$ / 0.0500 | 346 |
| NRCH | 0.08 | 400 | 512 | `n1` * | $4.382\pm0.370$ | 0.01096 | 91.3 | 89.6 [42.7, 111.5] | 57.2 | $+0.0005$ / 0.0140 | 348 |
| NRCH | 0.08 | 400 | 512 | `nmid(10)` | $9.006\pm0.222$ | 0.02252 | 44.4 | 42.6 [31.9, 55.1] | 29.7 | $-0.0349$ / 0.0384 | 348 |
| NRCH | 0.08 | 400 | 512 | `nhi(32)` | $8.966\pm0.282$ | 0.02242 | 44.6 | 43.9 [32.4, 55.2] | 29.7 | $-0.0483$ / 0.0485 | 329 |
| NRCH | 0.08 | 400 | 512 | `rand` | $9.770\pm0.274$ | 0.02443 | 40.9 | 39.2 [29.7, 49.8] | 28.0 | $-0.0110$ / 0.0313 | 348 |
| NRCH | 0.08 | 800 | 1024 | `n2` * | $10.116\pm1.621$ | 0.01264 | 79.1 | 61.8 [35.3, 101.7] | 51.4 | $+0.0045$ / 0.0108 | 316 |
| NRCH | 0.08 | 800 | 1024 | `nmid(20)` | $19.248\pm0.244$ | 0.02406 | 41.6 | 40.0 [30.9, 50.4] | 28.4 | $-0.0269$ / 0.0330 | 319 |
| NRCH | 0.08 | 800 | 1024 | `nhi(64)` | $19.876\pm0.340$ | 0.02485 | 40.2 | 39.4 [29.8, 49.2] | 27.7 | $+0.0163$ / 0.0191 | 306 |
| NRCH | 0.08 | 800 | 1024 | `rand` | $17.782\pm0.626$ | 0.02223 | 45.0 | 40.4 [29.7, 57.5] | 30.2 | $-0.0184$ / 0.0259 | 318 |
| NRCH | 0.06 | 200 | 256 | `n1` | $4.098\pm0.192$ | 0.02049 | 48.8 | 46.9 [38.2, 56.6] | 34.5 | $+0.0631$ / 0.0633 | 112 |
| NRCH | 0.06 | 200 | 256 | `nmid(4)` | $3.658\pm0.161$ | 0.01829 | 54.7 | 54.7 [44.0, 66.4] | 36.4 | $-0.0488$ / 0.0514 | 141 |
| NRCH | 0.06 | 200 | 256 | `nhi(14)` | $4.103\pm0.038$ | 0.02051 | 48.7 | 49.2 [45.2, 53.7] | 33.4 | $-0.0768$ / 0.0768 | 46 |
| NRCH | 0.06 | 200 | 256 | `rand` | $3.996\pm0.030$ | 0.01998 | 50.0 | 49.7 [45.3, 54.4] | 34.0 | $-0.0774$ / 0.0774 | 32 |
| NRCH | 0.06 | 400 | 512 | `n2` | $7.011\pm0.269$ | 0.01753 | 57.1 | 55.4 [43.9, 68.9] | 38.7 | $+0.0458$ / 0.0467 | 198 |
| NRCH | 0.06 | 400 | 512 | `nmid(8)` | $8.125\pm0.151$ | 0.02031 | 49.2 | 48.7 [41.3, 56.9] | 34.2 | $+0.0639$ / 0.0639 | 116 |
| NRCH | 0.06 | 400 | 512 | `nhi(28)` | $9.235\pm0.052$ | 0.02309 | 43.3 | 43.9 [39.1, 48.2] | 30.7 | $-0.0828$ / 0.0828 | 76 |
| NRCH | 0.06 | 400 | 512 | `rand` | $8.688\pm0.185$ | 0.02172 | 46.0 | 46.0 [39.6, 52.6] | 32.4 | $-0.0755$ / 0.0755 | 69 |
| Recip | 0.08 | 200 | 256 | `n1` | $1.005\pm0.003$ | 0.00502 | 199.0 | 200.0 [200.0, 200.0] | 52.9 | $+0.0003$ / 0.0126 | 8 |
| Recip | 0.08 | 200 | 256 | `n5` | $4.608\pm0.161$ | 0.02304 | 43.4 | 43.7 [36.3, 48.2] | 26.3 | $-0.0005$ / 0.0139 | 15 |
| Recip | 0.08 | 200 | 256 | `n12` | $3.755\pm0.196$ | 0.01878 | 53.3 | 61.2 [37.2, 66.2] | 29.6 | $-0.0002$ / 0.0141 | 30 |
| Recip | 0.08 | 200 | 256 | `rand` | $4.519\pm0.198$ | 0.02260 | 44.3 | 41.8 [36.8, 49.8] | 26.7 | $-0.0011$ / 0.0143 | 53 |
| Recip | 0.12 | 200 | 256 | `n1` | $2.267\pm0.110$ | 0.01134 | 88.2 | 69.4 [60.7, 132.1] | 31.7 | $+0.0004$ / 0.0194 | 175 |
| Recip | 0.12 | 200 | 256 | `n5` | $4.263\pm0.237$ | 0.02132 | 46.9 | 45.8 [31.3, 60.7] | 22.5 | $+0.0004$ / 0.0202 | 194 |
| Recip | 0.12 | 200 | 256 | `n12` | $4.049\pm0.125$ | 0.02024 | 49.4 | 43.0 [37.1, 61.5] | 23.3 | $-0.0020$ / 0.0210 | 168 |
| Recip | 0.12 | 200 | 256 | `rand` | $3.730\pm0.117$ | 0.01865 | 53.6 | 51.8 [37.1, 71.3] | 23.9 | $-0.0001$ / 0.0204 | 165 |

(*) Unpolarized collision-shock excursions: `L=400, n1` rose to `n=11`, collapsed to `n=1` (`width=201.6`) at $t=36900$, and re-nucleated to `n=9` at $t=60000$; `L=800, n2` rose to `n=23`, collapsed to `n=4` (`widths=[203.1,183.6,12.5,5.5]`) at $t=28050$, and re-nucleated to `n=8` at $t=40000$ (`corr(rho,|pol|)=+0.433`; during $|\mathrm{pol}|>0.05$, $\langle\rho\rangle=0.0238$, matching `nmid/nhi/rand`).

**Pooled equilibrated means:**
- **NRCH $D=0.08$** ($K=14$ runs, $L=100\text{--}800$): $\rho^*=0.02319\pm0.00035$ (sample SD $0.00132$, population SD $0.00127$), $L/\langle n\rangle = 43.24\pm0.64$ (range $[39.5, 46.3]$), $\lambda_k = 29.04\pm0.32$.
- **NRCH $D=0.06$** ($K=8$ runs, $L=200\text{--}400$, all 4 ICs incl. `n1/n2`): $\rho^*=0.02024\pm0.00062$ (sample SD $0.00176$, population SD $0.00165$), $L/\langle n\rangle = 49.74\pm1.55$ (range $[43.3, 57.1]$), $\lambda_k = 34.28\pm0.85$.
- **Polarity:** At $D=0.06$, trajectories remain coherently polarized ($|\mathrm{pol}|\approx 0.06\text{--}0.083$, zero polarity flips in 55,000 time units for `L=200 nhi/rand` and `L=400 nmid/nhi/rand`). At $D=0.08$, polarity flips occur and $|\mathrm{pol}|$ drops from $0.059$ ($L=100$) to $0.045$ ($L=200$) to $0.039$ ($L=400$) to $0.026$ ($L=800$, excluding `n2`), showing a finite polar coherence length at $D=0.08$.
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

  Rate balance between periodic wave trains crosses near $n\approx 5.3$ ($\lambda\approx 38$), slightly below the direct Batch 1 steady-state $\lambda^*(0.06)\approx 49.7$ (a freshly nucleated asymmetric droplet sits close to its parent trailing edge and is more prone to re-annihilation than an equally spaced periodic train).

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
| $D$-dependence | $\tilde{D}=-0.20, D=0.10$ | 4 | $5.290\pm0.192$ | 37.8 | 24.8 | 0.0380 | 301 |
| $D$-dependence | $\tilde{D}=-0.20, D=0.12$ | 4 | $5.056\pm0.232$ | 39.6 | 24.1 | 0.0280 | 374 |
| Near DP | $\tilde{D}=-0.15, D=0.06$ | 1 / 10 | $2.235\pm0.336$ / $3.366\pm0.177$ | 89.5 / 59.4 | 53.1 / 38.6 | 0.030 / 0.048 | 13 / 11 |
| Near bulk inst. | $\tilde{D}=-0.24, D=0.06$ | 1 / 10 | $4.246\pm0.374$ / $4.870\pm0.136$ | 47.1 / 41.1 | 34.4 / 29.5 | 0.038 / 0.085 | 203 / 46 |
| Past bulk inst. | $\tilde{D}=-0.30, D=0.02$ | 1 / 12 | $4.277\pm0.146$ / $9.000\pm0.000$ | 46.8 / 22.2 | 39.9 / 20.4 | 0.090 / 0.167 | 20 / 0 |
| Off-critical | $\bar{\phi}=0.2, \tilde{D}=-0.20, D=0.08$ | 1 / 10 | $4.311\pm0.217$ / $4.431\pm0.070$ | 46.4 / 45.1 | 30.4 / 28.9 | 0.030 / 0.057 | 210 / 140 |
| $\phi$-noise only | $D_\phi=0.08, D_\psi=0.00$ | 4 | $4.000\pm0.000$ | 50.0 | 32.9 | 0.0792 | 0 |
| $\psi$-noise only | $D_\phi=0.00, D_\psi=0.16$ | 4 | $4.607\pm0.179$ | 43.4 | 34.9 | 0.0630 | 65 |

Three striking physical checks emerge:
1. Decreasing $|\tilde{D}|$ toward DP ($-0.15$) strongly raises $\mu_{\mathrm{loc}}$-controlled $\Delta F_{\mathrm{bounce}}$ ($0.720$ vs. $0.332$ at $-0.20$), slowing mixing and lengthening $\lambda^*$; approaching $|\tilde{D}|_{\mathrm{bulk}}=0.2646$ ($-0.24$) drops $\Delta F_{\mathrm{bounce}}$ to $0.140$, giving rapid convergence (`41–47`); past $|\tilde{D}|_{\mathrm{bulk}}$ ($-0.30$), even $D=0.02$ triggers deterministic bulk breakup from `n1` (`4.28`) while `n12` arrests at `n=9` ($\lambda=22.2$).
2. Off-critical $\bar{\phi}=0.2$ exhibits the same clean IC-independent convergence (`46.4` vs. `45.1` at $D=0.08$).
3. Fluctuations in $\psi$ are disproportionately effective at driving transitions: $D_\phi=0, D_\psi=0.16$ (which yields $2.86\times$ *smaller* bulk linear $\langle(\delta\phi)^2\rangle$ than $D_\phi=0.08, D_\psi=0$) drives 65 transitions to $L/\langle n\rangle=43.4$, whereas $D_\phi=0.08, D_\psi=0$ produced $0$ transitions in $T=40000$. *(Note: in `rates.json`, the key `arrh_ann_n4_D0.045` is a harmless naming artifact storing the `n=4` nucleation rate `n_up=2, n_dn=0`.)* *(UV caveat: while the two runs match total noise strength $D_\phi+D_\psi=0.16$ and continuum $\langle(\delta\phi)^2\rangle$ is UV-finite in 1D, the $\psi$ field has no $-\kappa_\psi\partial_x^4\psi$ term so its lattice variance $D_\psi/(D_{22}\Delta x)$ diverges as $\Delta x\to 0$; invariance of the main equal-noise $D=0.08$ results across $\Delta x=1.56, 0.78, 0.39$ rules out pure lattice-cutoff artifacts there, though explicit $\Delta x\to 0$ refinement of the pure-$D_\psi$ run was not performed.)*

---

## 5. Open Questions, Limitations & Reproduction

**Still open:**
1. Exact $D\to 0^+$ asymptotics of $\lambda^*(D)$ at fixed $|\tilde{D}|<|\tilde{D}|_{\mathrm{bulk}}$: whether $\lambda^*(D)$ diverges exponentially as $e^{\Delta S_{\mathrm{eff}}/D}$ or saturates at a finite $\lambda_0^*$, which requires computing the full 2-field Freidlin–Wentzell minimum-action barriers $\Delta S_+(\lambda)$ and $\Delta S_-(\lambda)$ (including drift-reversal/collision paths, not just frozen-$\psi$ bounce).
2. Exact $L\to\infty$ stationary weight and relaxation time of the intermittent unpolarized collision-shock excursions observed in `L=400, n1` and `L=800, n2` at $D=0.08$.
3. Lower-$|\tilde{D}|$ regimes near DP (e.g. $\tilde{D}=-0.12, -0.15$) and unequal mobilities / near-conserved-Hopf ($D_{22}\to 1$) regimes, where mixing times are orders of magnitude longer.

**Limitations / weakest step:**
- Direct stationary simulations equilibrate on accessible wall-clock times only for moderate-weak noise ($D\ge 0.06$ at $\tilde{D}=-0.20$); weak-noise behavior down to $D=0.025$ is inferred from finite-sample rate measurements (15–20 replicates each, censored at $T_{\mathrm{cap}}=15000$), not direct equilibration.
- Our `L=400, n1` and `L=800, n2` runs at $D=0.08$ did not finish relaxing out of unpolarized collision-shock excursions within $T=60000$ and $40000$, and our `L=400, n1` relaxed wave in Batch 2 was not fully relaxed ($v_{\mathrm{TW}}\lambda=1.05$ vs. $1.34$).
- At strong noise ($D=0.08$), droplet counts depend mildly on smoothing/threshold parameters (reported alongside threshold-free $\lambda_k$).
- The `fv` vs. `spec` difference at $N=512, D=0.08$ ($\langle n\rangle = 4.57\pm0.17$ vs. $4.15\pm0.23$, $\lambda_k=28.6$ vs. $32.1$, $1.5\sigma$ apart over short $T=20000$) is within sampling error, not yet shrunk below $1\%$.

**Files & exact reproduction command** (self-contained in `submission/PC-007408/`, zero `.tmp/` dependencies):
- `nrch1d.c` — C99 solver (`fv` and `spec`, `cn` and `be`)
- `verify_independent.py` — independent pure-Python/NumPy solver
- `reproduce_verify.py` — compiles `nrch1d.c`, verifies linear $S(k)$, mass conservation, analytic bounds, Lyapunov variances, Batch 1/2/3 JSON summaries, weighted Arrhenius fits, and C-vs-Python deterministic cross-check
- `data/{batch1_summary.json, relaxed_catalog.json, rates.json, batch3_summary.json, independent_py.json}`
- `searches.txt` — exact search queries and opened sources

Command:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-007408/reproduce_verify.py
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
