# PC-011571: Low-Frequency Exponent of Strongly Mixed Quasi-Localized Vibrations in Two-Dimensional Glasses

**Proposed verdict:** `partial` (strictly scoped to unpinned 2D swap-equilibrated polydisperse IPL-10 glasses at $\rho = 1.0$, high-statistics ensembles at $N = 500, 1000, 4000$ plus single-configuration checks up to $N = 64{,}000$; true $N \to \infty$ before $\omega \to 0$ asymptotics require large ensembles beyond $N = 4000$).

---

## Executive Summary

We perform a head-to-head comparison of spectral-assignment methods for the low-frequency non-phononic exponent $\beta$ (defined by $D_Q(\omega) \sim \omega^\beta$, cumulative $I_Q(\omega) \sim \omega^{\beta+1}$) on the **exact same unpinned 2D polydisperse inverse-power-law (IPL-10) glass ensembles** at fixed density $\rho = 1.0$ across three preparation temperatures ($T_p = 0.50, 0.14, 0.08$, spanning $e_{\rm IS} = 0.238 \to 0.208 \to 0.181$) and three full-statistics sizes ($N = 500, 1000, 4000$; **1,265 clean minima**, including **203 paired Extended-Hessian shear-relaxed minima**, **1,120 detected pseudoharmonic modes**, and **24 wave-packet dispersion runs**, plus single-configuration validation checks at $N = 16{,}000, 32{,}000, 64{,}000$).

Our central quantitative findings resolve why conflicting exponents ($\beta \approx 3.5$ vs $\beta = 4$ vs steeper values) emerge in finite unpinned 2D glasses:

1. **Three distinct regimes give sharply different apparent exponents on the exact same unpinned configurations:**
   - **Cutoff-free unpinned bond-space operator $\mathcal{A} = \mathcal{S} \mathcal{M}^+ \mathcal{S}^T$ tail** ($P(>\lambda) \sim \lambda^{-(\beta+1)/2}$, $\beta = 2\alpha - 3$, enforced strictly above the 99th percentile of the $K$-th largest eigenvalue so zero modes are missing): collapses $N=1000$ and $N=4000$ onto a single size-independent curve (`fig4(a)`), yet **$\hat{\beta}_{\mathcal{A}}$ increases monotonically with both $N$ and annealing stability**:
     - $T_p = 0.50$ ($e_{\rm IS} = 0.238$, equilibrated): $2.73\pm 0.06$ ($N=500$) $\to$ $2.98\pm 0.07$ ($N=1000$) $\to$ **$3.41\pm 0.11$** ($N=4000$, $\lambda \ge 0.62$, $n=1746$; rising to $3.56\pm 0.17$ at $\lambda \ge 0.94$, $\Delta\ln L(4\text{ vs }3.5)=-3.2$). Paired EH shear-relaxation at $N=4000$ yields $3.52\pm 0.17 \to 4.01\pm 0.41$ ($\lambda \ge 1.21$).
     - $T_p = 0.14$ ($e_{\rm IS} = 0.208$, equilibrated): $3.02\pm 0.07$ ($N=500$) $\to$ $3.26\pm 0.07$ ($N=1000$) $\to$ **$3.65\pm 0.13$** ($N=4000$, $\lambda \ge 0.56$, $n=1330$; $3.84\pm 0.21$ at $\lambda \ge 0.85$, $\Delta\ln L=+1.1$). Paired EH at $N=1000$ shifts $3.26\to 3.46$ ($\lambda\ge 0.28$) and $3.70\to 4.30$ ($\lambda\ge 0.71$).
     - $T_p = 0.08$ ($e_{\rm IS} = 0.181$, deeply annealed; ~1% energy drift $6\text{k}\to 12\text{k}$ sweeps): $4.57\pm 0.11$ ($N=500$) $\to$ $5.12\pm 0.13$ ($N=1000$, $\Delta\ln L=+55.3$) $\to$ **$5.50\pm 0.22$** ($N=4000$, $\lambda \ge 0.37$, $n=835$, $\Delta\ln L=+23.7$).
   - **Original-eigenvector weighted $D_Q(\omega)$ inside the strongly mixed band $[\omega_{T1}, 0.60]$:** Removing acoustic contamination via background-subtracted cage-relative energy ($w_{\rm CR,exc}$), orthonormalized raw-dipole bond-operator projection ($w_{\mathcal{A},d}$, using $\mathcal{S}^T\mathbf{b}_m$), and frequency-adaptive plane-wave complement ($w_{\rm nonPW,band}$) yields mutually consistent effective exponents that **increase with stability** but sit **below 3.5** across the mixed band ($N=4000$: $1.77\text{--}2.29$ at $T_p=0.50$, $2.10\text{--}2.54$ at $T_p=0.14$, $2.53\text{--}2.87$ at $T_p=0.08$), reflecting the crossover into the soft-mode shoulder / boson peak rather than the $\omega\to 0$ asymptote. By contrast, participation-ratio cutoffs ($PR < p_c$) miss modes or fluctuate wildly, and the $\mathcal{M}^{-1}\mathcal{S}^T\mathbf{b}_m$ displacement projector ($w_{\mathcal{A},u}$) suffers severe $\omega_{T1}$ amplification (`beta = 0.09..0.36`).
   - **Raw cumulative spectrum strictly below $0.85\,\omega_{T1}(L)$ and WSF scaling:** After removing two exact floating-rattler zero modes (`deg = 0`, $\omega \approx 0$, $PR = 1/N$, $s_{\rm bond} = 0$, found in 1/160 configs of `N500_Tp0.14` and 1/80 configs of `N4000_Tp0.50`), Wang–Szamel–Flenner rescaling $x = \omega\sqrt{\ln N}$ strictly reduces cross-$N$ curve spread relative to unscaled $\omega$ at all three $T_p$ ($0.277\to 0.178$ at $0.50$, $0.0470\to 0.0418$ at $0.14$ with optimal power $0.40$, $0.141\to 0.083$ at $0.08$), and the fixed-frequency prefactor $A_g(N)$ at $\omega_{\rm ref}=0.1812$ ($T_p=0.14$) grows monotonically ($0.321 \to 0.481 \to 0.751$ for $N=500,1000,4000$), consistent with Lerner & Bouchbinder (`arXiv:2208.05725`). However, for $N \ge 4000$ very few modes lie below $0.85\,\omega_{T1}$ ($n = 29, 15, 0$ across $T_p=0.50,0.14,0.08$), making sub-$\omega_{T1}$ MLE extremely sensitive to acoustic-wing leakage, rattlers, and shear relaxation.
2. **Extended-Hessian (EH) shear relaxation stiffens the sub-$\omega_{T1}$ tail and lowers $A_g$ by 5–13%:** Paired area-preserving pure-shear relaxation (`relax_box=1`, 0% EH-unstable after relaxation) shifts sub-$\omega_{T1}$ $\hat{\beta}$ upward ($N=1000, T_p=0.50$: $4.45\pm 0.60 \to 6.68\pm 0.78$, $A_g$ ratio $0.874$; $N=1000, T_p=0.14$: $4.95\pm 1.00 \to 7.49\pm 1.15$, ratio $0.904$; $N=4000, T_p=0.50$: $6.36\pm 2.27 \to 12.66\pm 7.46$, ratio $0.947$) and raises $\hat{\beta}_{\mathcal{A}}$ mildly ($+0.06$ to $+0.20$ at base $\lambda_{\min}$).
3. **2D acoustic dispersion exhibits slight *fast-sound* (positive) transverse dispersion that vanishes on annealing:** Exact eigenvector-projected $S_T(k,\omega)$ fits give $\alpha_{\rm con} = -0.181$ ($T_p=0.50$), $-0.113$ ($T_p=0.14$), and $-0.003$ ($T_p=0.08$) in $\omega_T(k) = c_T k(1-\alpha k^2)$ (consistent with `N=4000` wave-packet fits: $\alpha = -0.129, -0.110, -0.062$). Thus the $O(\omega^4)$ continuum nonlinear-dispersion correction to $I_{\rm ph}(\omega)$ is small and slightly negative ($B_3/4 = -8\times 10^{-4}$ to $-10^{-5}$), which shifts the `N4000_Tp0.50` continuum excess slope upward from `3.62` (Debye) to `4.77` (NL-disp continuum, `+1.14` gap), while at `Tp=0.14` (`2.86` vs `3.00`) and `Tp=0.08` (`1.56` vs `1.62`) the gap narrows as $\alpha_T \to 0$. Meanwhile **discrete periodic-box subtraction** yields noisy shell-oscillation slopes (`1.58–1.67` at $0.50$; `2.01–2.03` at $0.14$; `3.21` at $0.08$).
4. **Why PC-011571 remains `partial`:** At $N \le 4000$, neither $\beta = 3.5$ nor $\beta = 4.0$ holds universally across $T_p$ and $N$: poorly annealed $T_p=0.50$ gives $\hat{\beta}_{\mathcal{A}} \approx 3.4\text{--}3.6$ (mildly favoring $3.5$), equilibrated $T_p=0.14$ crosses $3.65\text{--}4.02$ (spanning both $3.5$ and $4.0$), and deeply annealed $T_p=0.08$ gives $5.1\text{--}5.5$ (strongly steeper than $4.0$). Resolving whether all $T_p$ converge asymptotically to $\beta = 4$ (or stay at $\beta = 3.5$) in the strict $N\to\infty$-then-$\omega\to 0$ limit requires large ensembles at $N \ge 16{,}000\text{--}64{,}000$.

---

## 1. Context and Opened Literature

We opened and checked the following primary sources (quoting only papers actually opened):

- **Lerner & Bouchbinder (2022)**, *J. Chem. Phys.* 157, 166101 ([arXiv:2208.05725](https://arxiv.org/abs/2208.05725), HTML opened): Argues that the prefactor $A_{\rm g}$ of the 2D nonphononic spectrum grows with $N$ and that $\beta(N) < 4$ rises with $N$ and protocol toward a universal $\beta = 4$ thermodynamic limit (citing nonlinear analyses up to $N = 25{,}600$).
- **Wang, Szamel & Flenner (2023)**, *J. Chem. Phys.* 158, 126101 ([arXiv:2211.07543](https://arxiv.org/abs/2211.07543), HTML opened): Reports unpinned 2D IPL-10 cumulative spectra for $100 < N \le 30{,}000$ following $I(\omega) = f(\omega\sqrt{\ln N})$ with $\beta \approx 3.5$ below the first transverse sound mode, while explicitly stating they *"cannot statistically rule out $\beta = 4$ on this analysis alone"*.
- **Shiraishi, Mizuno & Ikeda (2023)**, *J. Chem. Phys.* 158, 174502 ([arXiv:2301.06225](https://arxiv.org/abs/2301.06225), HTML opened): Random pinning ($c = 0.20$, $N = 16{,}000$ to $2\times 10^6$) suppresses phonons and yields truly localized modes with $g(\omega) \propto \omega^4$, but pinning alters the unpinned dynamics/elasticity.
- **Richard, Kapteijns & Lerner (2023)**, *Phys. Rev. E* ([arXiv:2303.12887](https://arxiv.org/abs/2303.12887), HTML opened): Introduces dipole-seeded pseudoharmonic modes (PHMs, Eq. 4: $\mathcal{C}_{\rm PHM}(\mathbf{z}) = \kappa^2 / \sum_{\langle ij\rangle} |\mathbf{z}_{ij}|^4$) on 2D swap IPL glasses ($T_p = 0.2\text{--}1.0$) and recovers $D(\omega) = A_g \omega^4$; note PHM directions are distinct from spectral weights inside the original mixed harmonic eigenvectors.
- **Giannini, Richard, Manning & Lerner (2021)**, *Phys. Rev. E* 104, 044905 ([arXiv:2106.16231](https://arxiv.org/abs/2106.16231), HTML opened): Defines the bond-force-response operator $\mathcal{A} = \mathcal{S}\mathcal{M}^+\mathcal{S}^T = \sum_l \mathcal{S}|\psi_l\rangle\langle\psi_l|\mathcal{S}^T/\omega_l^2$ (Eq. 7), whose high-$\lambda$ tail isolates QLMs from phonons in a system-size-independent way.
- **Mahajan, Han, Jiang, Baggioli & Pica Ciamarra (2025)**, *Phys. Rev. E* 112, 035413 ([arXiv:2409.13169](https://arxiv.org/abs/2409.13169), HTML opened): Uses cage-relative (CR) displacements $\mathbf{u}_i^{\rm cr} = \mathbf{u}_i - N_v^{-1}\sum_{j\in\mathcal{N}(i)} \mathbf{u}_j$ on harmonic eigenvectors to remove plane-wave backgrounds near the boson peak.
- **Vaknin, Bouchbinder & Lerner (2024)**, *J. Chem. Phys.* 161, 014502 ([arXiv:2404.12735](https://arxiv.org/abs/2404.12735), HTML opened) and **Lerner & Bouchbinder (2026)** ([arXiv:2605.04986](https://arxiv.org/abs/2605.04986), HTML opened): Additive Debye subtraction and nonlinear phonon dispersion $\omega_{s,\ell}(k) \simeq c_{s,\ell} k - c_{s,\ell}\Upsilon\xi_{s,\ell}^2 k^3$ ($\Upsilon = 1/96$).
- **Mocanu et al. (2026)** ([arXiv:2609.12665](https://arxiv.org/abs/2609.12665), v2 Nov 2026, HTML opened) and **Chakraborty et al. (2025)**, *J. Chem. Phys.* ([arXiv:2412.06475](https://arxiv.org/abs/2412.06475), HTML opened): Highlight potential-truncation sensitivity and fixed-box vs Extended-Hessian (EH) shear-stability effects.
- **Note:** `PMC11258317` (`10.1038/s41467-024-45671-8`) encountered a reCAPTCHA gate so was not opened; `10.1088/1361-6633/ae0e34` and `10.1103/311v-1ftn` were paywalled/not opened. No claims from those un-opened texts are quoted here.

---

## 2. Model, Equilibration, Validation, and Stability Controls

### 2.1 Canonical 2D Polydisperse IPL-10 Glass (`glass2d.cpp`)
- Periodic 2D square box, fixed number density $\rho = N/V = 1.0$, $L = \sqrt{N}$, particle masses $m = 1$, energy unit $\epsilon = 1$.
- Non-additive pair diameters $\sigma_{ij} = \frac{1}{2}(\sigma_i + \sigma_j)(1 - 0.2|\sigma_i - \sigma_j|)$ with quantile-spaced $P(\sigma) \propto \sigma^{-3}$ on $[0.73, 1.62]$ (block size $N_d = \min(N, 1000)$ repeated across larger $N$, randomly permuted per sample).
- Smooth $C^2$-truncated repulsive IPL-10 potential ($x = r/\sigma_{ij} < x_c = 1.25$):
  $$v(r) = x^{-10} + c_0 + c_2 x^2 + c_4 x^4, \qquad c_0 = -21 x_c^{-10},\; c_2 = 35 x_c^{-12},\; c_4 = -15 x_c^{-14}.$$
- **Swap Monte Carlo:** Fixed square box, cell lists, exact local pair energy excluding the swapped partner `i-j` (`skip=j`/`skip=i`, exact detailed balance), swap probability `0.20–0.25` (pairs with $|\sigma_i-\sigma_j| < 0.25$, symmetric rule), adaptive displacement step targeting ~40% acceptance.
  - **Equilibration checks ($N=1000$):**
    - $T_p = 0.50$: `dacc=0.399, sacc=0.442`; $e_{\rm IS}(500, 1500, 4000, 10000) = 0.2349, 0.2358, 0.2358, 0.2354$ (**equilibrated**; production `sw=900–1000`).
    - $T_p = 0.14$: `dacc=0.415–0.421, sacc=0.289–0.291`; $e_{\rm IS}(500, 1500, 4000, 10000) = 0.2273, 0.2141, 0.2039, 0.2044$ (**equilibrated**; production `sw=3000–3500`).
    - $T_p = 0.08$: `dacc=0.401–0.405, sacc=0.236–0.237`; $e_{\rm IS}(3000, 6000, 12000) = 0.1835, 0.1816, 0.1797$ (**1.0% aging drift** between `6k` and `12k` sweeps; labeled deeply annealed rather than fully equilibrated; production `sw=5500–6000`).
  - **Amorphous verification:** Mean hexatic order $|\Psi_6|$ is `0.041–0.049` ($N=500$), `0.030–0.036` ($N=1000$), `0.016–0.018` ($N=4000$), and `0.0027–0.0085` ($N=16\text{k}\text{--}64\text{k}$), confirming zero crystallization.

### 2.2 Quenching, Tolerance Check, and Exact Derivative Verification
- **Minimization:** FIRE2 handoff (`frms < 1e-2` after 60 steps, `max_fire=1000`) to scaled L-BFGS (`M=12`, `max_lbfgs=12000`) targeting RMS force tolerance `ftol = 1e-12` (fixed-box AND unimodular area-preserving box $\mathbf{h} = L\,\mathrm{diag}(e^\varepsilon, e^{-\varepsilon})\begin{pmatrix}1&\gamma\\0&1\end{pmatrix}$ for EH shear relaxation).
- **Exact derivative selftests (`analyze2d.py --selftest`):**
  - Hessian symmetry error `1.42e-14` to `2.13e-14`; translational row-sum norm `2.55e-13` ($N=1000$) to `2.14e-12` ($N=64\text{k}$).
  - Exact finite-strain Born moduli vs central finite differences ($h=10^{-5}$): $\partial^2 U/\partial\varepsilon^2$ err `4.4e-6..6.0e-6`, $\partial^2 U/\partial\gamma^2$ err `1.1e-7..8.8e-7`, $\partial^2 U/\partial\varepsilon\partial\gamma$ err `3.0e-8..1.6e-7` (verified on `N=1k, 4k, 32k, 64k`).
  - Transverse sound speed check: $c_T = \sqrt{(C_{66} - p/2)/\rho_m}$ predicts $\omega_{T1} = c_T (2\pi/L) = 0.05371$ at $N=64{,}000$ vs actual lowest modes `[0.05293, 0.05343, 0.05375, 0.05433]` (0.1% match; omitting $-p/2$ gives `0.06054`, +13% off).
- **Force-tolerance check (`selftest.bin`, `N=1000, Tp=0.14`):** `ftol = 1e-10, 1e-12, 1e-14` give identical lowest 6 eigenfrequencies `[0.31016, 0.35266, 0.41428, 0.43945, 0.45436, 0.45962]` and top 5 bond-operator eigenvalues `[1.865, 1.627, 1.320, 1.088, 0.990]` to all printed digits.
- **Excluded corrupted/rattler states (full transparency):**
  - Two configs in `N1000_Tp0.50` failed minimization (`s0062`: `frms=1.09e+16`, whose EH run `N1000EH_Tp0.50_s0062` also diverged to `Nb=0`; `s0086`: `frms=nan`) and were excluded (`158/160` fixed-box and `79/80` EH kept). All other 1,265 production ensemble configs (`N=500, 1000, 4000`) satisfy `frms <= 3.67e-12` (`<= 1.00e-12` for all fixed-box production configs) and have **zero negative eigenvalues** (`neg_cfgs = 0` everywhere). Among the three single-config large-$N$ checks, `N16000` (`9.99e-13`) and `N32000` (`1.43e-12`) converged cleanly, while `N64000_Tp0.14_single` stopped at the `max_lbfgs` cap with `frms = 5.78e-09` (still zero negative eigenvalues and `wT1` matched to `0.1%`).
  - Exactly **two floating rattler zero modes** (`deg=0`, $\omega=0$, $PR=1/N$, $s_{\rm bond}=0$) were detected in `N500_Tp0.14` (1/160 configs) and `N4000_Tp0.50` (1/80 configs, also in `N4000EH_Tp0.50`). They are excluded from all MLEs and CDFs via $\omega > 10^{-4}$ (before filtering, those two zeros dragged `N4000_Tp0.50` raw `<0.85 wT1` MLE from `4.95` to `0.09` and `N500_Tp0.14` from `3.83` to `2.14`).
- **Sparse eigensolver efficiency:** Switching SuperLU from `MMD_AT_PLUS_A` to `COLAMD` cut `N=16k` factorization from `35.86s` (`142x` fill) to `1.23s` (`23.4x` fill), `N=32k` full eigen+bond analysis from `278s / 2.75 GB` to `8.52s / 403 MB`, and `N=64k` (`128k x 128k` Hessian) to `20.13s / 789 MB` (`112.9s` with 220 modes + 30 bond modes + plane-wave basis).

### 2.3 Ensemble Summary

| Ensemble | $N$ | $n_{\rm cfg}$ | Modes | $\langle e_{\rm IS}\rangle$ | $\langle p\rangle$ | $\langle z\rangle$ | $c_T$ | $c_L$ | $\omega_{T1}$ | EH-uni unst. | $\langle|\Psi_6|\rangle$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `N500_Tp0.50` | 500 | 160 | 12,800 | 0.2375 | 2.750 | 5.611 | 2.032 | 5.545 | 0.571 | 2.5% (4) | 0.047 |
| `N500_Tp0.14` | 500 | 160 | 12,800 | 0.2077 | 2.499 | 5.656 | 2.084 | 5.406 | 0.586 | 2.5% (4) | 0.049 |
| `N500_Tp0.08` | 500 | 120 | 9,600 | 0.1812 | 2.284 | 5.766 | 2.420 | 5.445 | 0.680 | 0.0% (0) | 0.041 |
| `N1000_Tp0.50` | 1000 | 158 | 18,960 | 0.2376 | 2.751 | 5.615 | 2.074 | 5.569 | 0.412 | 0.6% (1) | 0.036 |
| `N1000_Tp0.14` | 1000 | 160 | 19,200 | 0.2074 | 2.497 | 5.657 | 2.094 | 5.428 | 0.416 | 1.3% (2) | 0.032 |
| `N1000_Tp0.08` | 1000 | 120 | 14,400 | 0.1810 | 2.284 | 5.766 | 2.424 | 5.444 | 0.482 | 0.0% (0) | 0.030 |
| `N1000EH_Tp0.50` | 1000 | 79 | 9,480 | 0.2370 | 2.747 | 5.617 | 2.112 | 5.578 | 0.420 | 0.0% (0) | 0.035 |
| `N1000EH_Tp0.14` | 1000 | 80 | 9,600 | 0.2071 | 2.495 | 5.659 | 2.172 | 5.435 | 0.432 | 0.0% (0) | 0.031 |
| `N4000_Tp0.50` | 4000 | 80 | 12,800 | 0.2382 | 2.757 | 5.618 | 2.088 | 5.570 | 0.207 | 0.0% (0) | 0.016 |
| `N4000_Tp0.14` | 4000 | 64 | 10,240 | 0.2083 | 2.505 | 5.661 | 2.145 | 5.446 | 0.213 | 0.0% (0) | 0.018 |
| `N4000_Tp0.08` | 4000 | 40 | 6,400 | 0.1816 | 2.289 | 5.770 | 2.429 | 5.450 | 0.241 | 0.0% (0) | 0.017 |
| `N4000EH_Tp0.50` | 4000 | 32 | 5,120 | 0.2379 | 2.755 | 5.617 | 2.111 | 5.578 | 0.210 | 0.0% (0) | 0.017 |
| `N4000EH_Tp0.14` | 4000 | 12 | 1,920 | 0.2079 | 2.501 | 5.663 | 2.148 | 5.452 | 0.213 | 0.0% (0) | 0.019 |
| `N16k/32k/64k_Tp0.14` | 16k–64k | 1 ea | 200–220 | 0.212–0.214 | 2.53–2.55 | 5.66 | 2.07–2.16 | 5.46–5.47 | 0.103 / 0.076 / 0.054 | 0% | 0.003–0.009 |

---

## 3. Results: Head-to-Head Comparison Across All Methods

### 3.1 Raw Sub-$\omega_{T1}$ Continuous MLE & WSF $\omega\sqrt{\ln N}$ Collapse (`fig1`)

Exact continuous power-law MLE for $p(\omega) = (\beta+1)\omega^\beta / \omega_{\max}^{\beta+1}$ on $(10^{-4}, \omega_{\max}]$ with configuration-level cluster bootstrap 95% CIs (400 resamples) and log-likelihood difference $\Delta\ln L = \ln L(4.0) - \ln L(3.5)$:

| Ensemble | $\omega \le 0.75\omega_{T1}$ ($n$) | $\omega \le 0.85\omega_{T1}$ ($n$, $\Delta\ln L$) | $\omega \le 0.95\omega_{T1}$ ($n$, $\Delta\ln L$) |
|---|---:|---:|---:|
| `N500_Tp0.50` | 3.72 [3.03, 4.58] (118) | **3.41 [2.94, 3.87]** (196, $-1.6$) | 3.60 [3.25, 4.03] (340, $-1.1$) |
| `N500_Tp0.14` | — | **3.83 [3.28, 4.54]** (192, $+0.3$) | 3.71 [3.27, 4.24] (320, $-0.3$) |
| `N500_Tp0.08` | 3.93 [2.30, 8.37] (14) | **7.07 [4.74, 11.17]** (51, $+2.2$) | 9.03 [7.61, 11.29] (179, $+9.9$) |
| `N1000_Tp0.50` | 5.44 [4.14, 7.14] (77) | **4.75 [4.02, 5.67]** (148, $+2.7$) | 5.32 [4.70, 6.04] (318, $+8.3$) |
| `N1000_Tp0.14` | 3.77 [2.62, 5.58] (56) | **4.35 [3.44, 5.47]** (119, $+1.4$) | 5.00 [4.36, 5.78] (253, $+5.6$) |
| `N1000_Tp0.08` | 5.34 [3.14, 11.38] (8) | **7.99 [5.40, 12.92]** (28, $+1.4$) | 11.32 [9.17, 14.09] (127, $+8.2$) |
| `N4000_Tp0.50` | — | **4.95 [3.13, 7.57]** (29, $+0.6$) | 7.12 [5.81, 9.08] (92, $+4.0$) |
| `N4000_Tp0.14` | — | **19.49 [12.89, 37.26]** (15, $+1.2$) | 14.65 [12.19, 17.95] (81, $+5.9$) |
| `N4000_Tp0.08` | — | n/a ($n=0$) | 49.22 [31.05, 85.00] (19, $+1.8$) |

- **Diagnostic insight:** At $N=4000$, the $\omega \le 0.85\omega_{T1}$ window contains only $0\text{--}29$ modes, and the steep rises at $0.85\text{--}0.95\omega_{T1}$ ($\hat{\beta}=7\text{--}49$) reflect the **lower Gaussian/broadened wing of the $\omega_{T1}$ transverse phonon band**, not an ultra-low-frequency power law.
- **WSF $\omega\sqrt{\ln N}$ collapse (`fig1(b)`):** RMS $\log_{10} I$ spread across $N=500, 1000, 4000$ drops at every $T_p$: `0.2773 -> 0.1782` ($T_p=0.50$, optimal $(\ln N)^p$ at $p=-0.18$, spread `0.1524`), `0.0470 -> 0.0418` ($T_p=0.14$, optimal $p=0.40$, spread `0.0386`), `0.1413 -> 0.0832` ($T_p=0.08$, optimal $p=1.00$, spread `0.0583`).
- **System-size growth of $A_g(N)$ at fixed $\omega_{\rm ref} = 0.85\omega_{T1}(4000)$:** At $T_p=0.14$ ($\omega_{\rm ref}=0.1812$), $A_g = 5 I(\omega_{\rm ref})/\omega_{\rm ref}^5 = 0.321 \to 0.481 \to 0.751$ ($N=500, 1000, 4000$); at $T_p=0.50$ ($\omega_{\rm ref}=0.1763$), $0.551, 0.186, 1.330$ (noisy at low count).

![Raw sub-wT1 scaling, WSF collapse, and MLE exponent vs N](figures/fig1_raw_and_wsf_scaling.png)

### 3.2 Original-Eigenvector Weighted $D_Q(\omega)$ in the Strongly Mixed Regime $[\omega_{T1}, 0.60]$ (`fig2`, `fig5`)

Using truncated power-law MLE on $[\omega_{T1}, 0.60]$ (with 300-resample cluster bootstrap 95% CIs) across five complementary mode-level weights applied to the **exact same unpinned harmonic eigenvectors** (reusing the single `COLAMD` LU factor per configuration):

| Ensemble | `raw_all` | $w_{\rm CR,exc}$ | $w_{\rm nonPW,band}$ | $w_{\mathcal{A},d}$ (`S^T b`) | $w_{\mathcal{A},u}$ (`H^-1 S^T b`) | $w_{\rm PHM,proj}$ | PHM standalone ($<0.60$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `N1000_Tp0.50` | $-0.78$ | **1.78** [1.32,2.26] | 0.99 [0.54,1.51] | **1.71** [1.27,2.20] | $-0.94$ | 0.03 | 3.77 ($n=35$, $<0.45$: 3.31) |
| `N1000_Tp0.14` | $-0.94$ | **2.43** [1.94,2.91] | 1.52 [1.07,2.04] | **2.27** [1.81,2.71] | $-0.98$ | $-0.98$ | 3.11 ($n=25$) |
| `N1000_Tp0.08` *(upper `<0.60`, not mixed-band)* | 3.39 | **3.44** [2.89,4.08] | 3.00 [2.54,3.57] | **3.30** [2.77,3.99] | 3.22 | 2.88 [2.60,3.22] | 4.75 ($<0.80$, $n=12$) |
| `N4000_Tp0.50` | 1.29 | **2.29** [2.16,2.42] | 1.77 [1.64,1.89] | **1.94** [1.81,2.08] | 0.22 | 0.40 | 2.19 ($n=53$, $<0.45$: 3.75) |
| `N4000_Tp0.14` | 1.39 | **2.54** [2.36,2.70] | 2.10 [1.95,2.24] | **2.26** [2.08,2.43] | 0.36 | 0.70 | 2.18 ($n=39$, $<0.45$: 2.42) |
| `N4000_Tp0.08` | 1.66 | **2.87** [2.29,3.52] | 2.53 [2.11,2.99] | **2.67** [2.03,3.40] | 0.09 | 0.86 | n/a ($n=2$) |

- **Key structural agreement:** Across all six rows above, background-subtracted cage-relative weighting ($w_{\rm CR,exc}$), orthonormalized raw-dipole bond-operator projection ($w_{\mathcal{A},d}$), and adaptive plane-wave complement ($w_{\rm nonPW,band}$) track one another closely (within $\sim 0.3\text{--}0.5$ in $\hat{\beta}$) and **all rise monotonically with annealing stability**. Every one falls strictly **below 3.5** across $[\omega_{T1}, 0.60]$ because the mixed band already reaches the crossover into the soft-mode shoulder / boson peak (all curves in `fig2` decline smoothly in $I_Q(\omega)/\omega^5$ above $\omega_{T1}$).
- **Method failure modes exposed:** Sharp `PR < p_c` thresholds fail catastrophically across `p_c = 0.02..0.10` (`fig2`, dashed/dotted curves jump erratically and miss nearly all low-$\omega$ modes at $N=4000$); the inverse-Hessian bond projector $w_{\mathcal{A},u}$ and capped-seed $w_{\rm PHM,proj}$ retain heavy $\omega_{T1}$ amplification (giving $\hat{\beta} \in [-1.0, 0.9]$). Standalone PHMs below $\omega < 0.45$ give $3.75$ ($n=24, T_p=0.50$) and $2.42$ ($n=15, T_p=0.14$), bending down to $\sim 2.2$ by $\omega=0.60$ and $\sim 1.7$ by $\omega=0.80$ — directly confirming that the $[\omega_{T1}, 0.60]$ window sits past the asymptotic tail!

![Mixed-regime original-eigenvector weighted I_Q(w)/w^5 comparison](figures/fig2_mixed_weights_comparison.png)

### 3.3 Cutoff-Free Unpinned Bond-Space Operator $\mathcal{A}$ Tail (`fig4(a)`)

From the exact top $K=30$ eigenvalues of $\mathcal{A} = \mathcal{S} P_\perp \mathcal{M}^{-1} P_\perp \mathcal{S}^T$ (with lower truncation $\lambda_{\min}$ set strictly above the 99th percentile of $\lambda_{30}$ across configs so **zero** eigenvalues $\ge \lambda_{\min}$ are missing), exact Pareto MLE $\hat{\alpha} = 1 + n/\sum\ln(\lambda_i/\lambda_{\min})$ maps to $\hat{\beta}_{\mathcal{A}} = 2\hat{\alpha} - 3$ ($\beta = 4 \Leftrightarrow \alpha = 3.5, P(>\lambda)\sim\lambda^{-2.5}$; $\beta = 3.5 \Leftrightarrow \alpha = 3.25, P(>\lambda)\sim\lambda^{-2.25}$):

| Ensemble | Safe $\lambda_{\min}$ ($n$) | $1.25\lambda_{\min}$ ($n$) | $1.5\lambda_{\min}$ ($n$) | $2.0\lambda_{\min}$ ($n$) | $2.5\lambda_{\min}$ ($n$) |
|---|---:|---:|---:|---:|---:|
| `N500_Tp0.50` | 2.73±0.06 (3667, $-105.6$) | 2.81±0.08 (2461) | 2.91±0.09 (1776) | 3.10±0.13 (1053) | 3.07±0.16 (665, $-11.6$) |
| `N500_Tp0.14` | 3.02±0.07 (3497, $-66.8$) | 3.11±0.09 (2272) | 3.20±0.11 (1588) | 3.16±0.14 (861) | 3.24±0.18 (549, $-6.9$) |
| `N500_Tp0.08` | 4.57±0.11 (2467, $+38.3$) | 4.94±0.16 (1385) | 5.30±0.22 (839) | 5.39±0.35 (336) | 5.52±0.51 (165, $+4.7$) |
| `N1000_Tp0.50` | 2.98±0.07 (3377, $-68.3$) | 3.13±0.09 (2226) | 3.29±0.11 (1576) | 3.41±0.15 (866) | 3.63±0.20 (549, $-1.4$) |
| `N1000_Tp0.14` | 3.26±0.07 (3661, $-43.8$) | 3.37±0.09 (2321) | 3.58±0.11 (1616) | 3.70±0.16 (845) | 3.59±0.21 (490, $-1.7$) |
| `N1000_Tp0.08` | 5.12±0.13 (2341, $+55.3$) | 5.48±0.18 (1228) | 5.36±0.25 (667) | 5.20±0.38 (261) | 5.10±0.54 (130, $+3.0$) |
| `N4000_Tp0.50` | **3.41±0.11** (1746, $-14.2$) | 3.52±0.14 (1088) | 3.56±0.17 (722) | 3.49±0.23 (371) | 3.47±0.30 (225, $-1.5$) |
| `N4000_Tp0.14` | **3.65±0.13** (1330, $-2.8$) | 3.82±0.17 (811) | 3.84±0.21 (524) | 3.86±0.30 (260) | 4.02±0.41 (153, $+0.9$) |
| `N4000_Tp0.08` | **5.50±0.22** (835, $+23.7$) | 5.60±0.33 (409) | 5.41±0.43 (220) | 6.01±0.73 (93) | 5.74±1.04 (42, $+1.3$) |
| `N1000EH_Tp0.50` | 3.04±0.10 (1793, $-32.7$) | 3.25±0.12 (1187) | 3.34±0.15 (819) | 3.61±0.21 (461) | 3.88±0.29 (288, $+0.8$) |
| `N1000EH_Tp0.14` | 3.46±0.10 (1810, $-12.3$) | 3.70±0.14 (1151) | 3.85±0.18 (769) | 4.05±0.25 (395) | 4.30±0.35 (232, $+2.6$) |
| `N4000EH_Tp0.50` | 3.52±0.17 (714, $-3.7$) | 3.65±0.22 (440) | 3.72±0.28 (290) | 4.01±0.41 (153) | 3.84±0.53 (85, $+0.2$) |

*(Numbers in parentheses after $n$ are $\Delta\ln L(\beta=4\text{ vs }3.5)$.)*

- **`fig4(a)` demonstrates near-exact size collapse** of the normalized tail density $N(>\lambda)/(N N_{\rm cfg})$ between `N1000_Tp0.50` and `N4000_Tp0.50` over a full decade in $\lambda$.
- **Both $N$-drift and $T_p$-dependence are statistically decisive:** At fixed $\lambda_{\min}$ multiplier, $\hat{\beta}_{\mathcal{A}}$ climbs by `+0.6–0.9` from $N=500\to 4000$ at every $T_p$ (because $K=30$ pushes $\lambda_{\min}$ deeper into the asymptotic tail as $N$ grows: $0.20\to 0.62$ at $T_p=0.50$!), **and** at matched $\lambda \approx 0.7\text{--}0.9$, $T_p=0.50$ sits at `3.5–3.6`, $T_p=0.14$ at `3.8–3.9`, and $T_p=0.08$ at `5.7–6.0`. Note that the 1-config checks at $N=16\text{k}, 32\text{k}, 64\text{k}$ ($T_p=0.14$) give `4.72, 4.37, 5.08` (single-config high-$\lambda$ tail, low $n$).

![Bond-space operator A tail and paired fixed-box vs EH comparison](figures/fig4_bond_operator_and_eh.png)

### 3.4 Dispersion-Corrected Acoustic Subtraction (`fig3`)

| Dataset | $c_T^{\rm el}$ ($c_T^{\rm fit}$) | $\alpha_T^{\rm con}$ (WP `N4000`) | $c_L^{\rm el}$ ($c_L^{\rm fit}$) | $\alpha_L^{\rm con}$ (WP) | $B_3/4$ | $\beta_{\rm ex}^{\rm Deb,c}$ | $\beta_{\rm ex}^{\rm NL,c}$ | $\beta_{\rm ex}^{\rm Deb,d}$ | $\beta_{\rm ex}^{\rm NL,d}$ | $\beta_{\rm CR}$ | $\beta_{\rm nPW}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `N4000_Tp0.50` | 2.088 (2.290) | $-0.181$ ($-0.129$) | 5.570 (5.657) | $+0.009$ ($-0.006$) | $-0.0008$ | 3.62 | 4.77 | 1.58 | 1.67 | 2.30 | 1.87 |
| `N4000_Tp0.14` | 2.145 (2.331) | $-0.113$ ($-0.110$) | 5.446 (5.518) | $+0.134$ ($-0.001$) | $-0.0004$ | 2.86 | 3.00 | 2.01 | 2.03 | 2.52 | 2.12 |
| `N4000_Tp0.08` | 2.429 (2.504) | $-0.003$ ($-0.062$) | 5.450 (5.488) | $+0.088$ ($+0.006$) | $-0.0000$ | 1.56 | 1.62 | 3.21 | 3.21 | 3.19 | 2.83 |

- Analytically, in 2D, $\omega(k) = ck(1-\alpha k^2)$ gives $n_{\rm ph}(\omega) = A_D\omega + \frac{1}{\pi\rho}(\alpha_T c_T^{-4} + \alpha_L c_L^{-4})\omega^3 + O(\omega^5)$, so softening ($\alpha > 0$) leaves a $+B_3\omega^3$ artifact under linear Debye subtraction. Here, however, the transverse branch exhibits **positive fast-sound dispersion** ($\alpha_T < 0$, largest at $T_p=0.50$ and vanishing at $T_p=0.08$), yielding tiny negative $B_3/4 \sim -10^{-3}$. Because $I_{\rm ex}(\omega) = I(\omega) - I_{\rm ph}(\omega)$ nearly cancels near $\omega \approx 0.30\text{--}0.35$ at $T_p=0.50$ (`fig3(b)`, brown dashed Debye curve drops steeply near $\omega=0.32$), that small negative correction shifts the log-log slope at `N4000_Tp0.50` from `3.62` (Debye cont.) to `4.77` (NL-disp cont., `+1.14` gap), while at $T_p=0.14$ (`2.86` vs `3.00`) and $T_p=0.08$ (`1.56` vs `1.62`) the two converge as $\alpha_T\to 0$. Meanwhile, **discrete periodic-box subtraction** fluctuates strongly (`1.58–1.67` at $T_p=0.50$; `2.01–2.03` at $T_p=0.14$; `3.21` at $T_p=0.08$) due to finite-box wavevector shell steps (`fig3(b)`).

![2D phase velocity dispersion and linear Debye vs nonlinear-dispersion subtraction](figures/fig3_dispersion_and_subtraction.png)

### 3.5 Paired Fixed-Box vs Extended-Hessian Shear-Relaxed Comparison (`fig4(b)`)

| Subset | $(n_{\rm fb}, n_{\rm eh})$ | $\langle e_{\rm IS}\rangle$ (fb, eh) | $G_{\rm simple}$ (fb, eh) | $\hat{\beta}_{<0.85\omega_{T1}}$ (fb, eh) | $A_g^{\rm eh}/A_g^{\rm fb}$ |
|---|---:|---:|---:|---:|---:|
| `N1000_Tp0.50` *(index slice `cfg_idx<80` after dropping `s0062/s0086`, shifted by 1–2 past `s0062`)* | (80, 79) | (0.23751, 0.23704) | (5.679, 5.853) | $4.45\pm 0.60 \to 6.68\pm 0.78$ | 0.874 |
| `N1000_Tp0.14` *(exact pairs)* | (80, 80) | (0.20736, 0.20709) | (5.731, 5.976) | $4.95\pm 1.00 \to 7.49\pm 1.15$ | 0.904 |
| `N4000_Tp0.50` *(exact pairs)* | (32, 32) | (0.23822, 0.23791) | (5.748, 5.841) | $6.36\pm 2.27 \to 12.66\pm 7.46$ | 0.947 |
| `N4000_Tp0.14` *(exact pairs)* | (12, 12) | (0.20791, 0.20786) | (5.823, 5.869) | n/a ($n<5$) | 2.927 *(low count)* |

Removing residual shear stress via unimodular box relaxation eliminates all EH-unstable states, increases $G_{\rm simple}$ by $1.6\text{--}4.3\%$, depletes $A_g$ by $5\text{--}13\%$ (for $n\ge 32$), and steepens both sub-$\omega_{T1}$ $\hat{\beta}$ and $\hat{\beta}_{\mathcal{A}}$ (`fig4(b)`).

![Master forest plot of beta estimates across methods and Tp](figures/fig5_prep_and_beta_summary.png)

*(Off-scale points in `fig5` below `x=1.3`: `N4000_Tp0.50/0.14/0.08` `w_Aproj_u = 0.22, 0.36, 0.09`; `PR<0.05` sparse/noisy; `N4000_Tp0.14 raw <.85wT1 = 19.49` off-right.)*

---

## 4. Honest Limitations & Weakest Steps

1. **System-size ceiling (`partial` scope):** Full ensembles stop at $N = 4000$ ($L = 63.2$); only single configurations were analyzed at $N = 16{,}000, 32{,}000, 64{,}000$ (verifying the `COLAMD` eigensolver, exact $\omega_{T1}$, and zero negative modes). Thus we cannot definitively distinguish asymptotic $\beta = 4$ vs $\beta = 3.5$ in the strict $N \to \infty$ limit before $\omega \to 0$.
2. **Incomplete equilibration at $T_p = 0.08$:** `e_IS` drifts by `1.0%` from `sw=6000` (`0.1816`) to `12000` (`0.1797`), whereas $T_p=0.50$ and $0.14$ are fully equilibrated.
3. **Top-30 bond-operator truncation & high-$T_p$ PHM seed cap:** $\hat{\beta}_{\mathcal{A}}$ uses the exact safe truncation $\lambda_{\min} > p_{99}(\lambda_{30})$, which shifts $\lambda_{\min}$ upward from $N=500$ to $N=4000$ (so part of the $N=500\to 4000$ rise in $\hat{\beta}_{\mathcal{A}}$ reflects probing higher $\lambda$, as directly seen in the $\lambda_{\min}$ sweep table); PHM libraries use coarse grid stride (`7.5` at $1\text{k}$, `12.0` at $4\text{k}$) on a subset (`12–16` cfgs at $1\text{k}$, `6–8` at $4\text{k}$).
4. **Rattler & failed-quench exclusions:** Disclosed explicitly (2 failed quenches in `N1000_Tp0.50`, 2 exact floating rattler zero modes in `N500_Tp0.14` and `N4000_Tp0.50`).
5. **Single interaction law:** Only repulsive $C^2$ IPL-10 at $\rho=1.0$ was studied (see `PC-007932` for cross-potential comparison).

---

## 5. Files & Reproduction Command

- `glass2d.cpp`: C++17/OpenMP 2D polydisperse IPL-10 swap-MC, FIRE2+L-BFGS, EH shear relaxation, state export, and wave-packet dispersion engine.
- `analyze2d.py`: Exact CSR Hessian, compatibility matrix $\mathcal{S}$, Born/NA moduli, EH stability, `COLAMD` shift-invert `eigsh`, matrix-free bond-space operator $\mathcal{A}$, CR/plane-wave/PHM projectors, and `--selftest`.
- `run_analysis.py`, `run_dispersion.py`, `fit_and_plot.py`, `extra_checks.py`, `make_figures.py`: Batch spectral extraction, dispersion fitting, CSN/truncated weighted MLE + cluster bootstrap, paired EH & $\lambda_{\min}$ sensitivity checks, and plotting.
- `summary_results.json`: Complete numerical tables backing every figure and claim above.
- `figures/fig1_raw_and_wsf_scaling.png` .. `fig5_prep_and_beta_summary.png`.

**Exact reproduction command:**
```bash
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TMPDIR=./.tmp/qlm-2d
mkdir -p .tmp/qlm-2d/data .tmp/qlm-2d/npz
g++ -O3 -march=native -fopenmp -Wall -Wextra -o .tmp/qlm-2d/glass2d submission/PC-011571/glass2d.cpp
# Generate Wave A (fixed-box + paired EH + N=4000 wave-packet dispersion):
.tmp/qlm-2d/glass2d batch 500  1.0 0.50 1000 160 100000 1e-12 0 .tmp/qlm-2d/data/N500_Tp0.50  500  0
.tmp/qlm-2d/glass2d batch 500  1.0 0.14 3500 160 110000 1e-12 0 .tmp/qlm-2d/data/N500_Tp0.14  500  0
.tmp/qlm-2d/glass2d batch 500  1.0 0.08 6000 120 120000 1e-12 0 .tmp/qlm-2d/data/N500_Tp0.08  500  0
.tmp/qlm-2d/glass2d batch 1000 1.0 0.50 1000 160 200000 1e-12 0 .tmp/qlm-2d/data/N1000_Tp0.50 1000 0
.tmp/qlm-2d/glass2d batch 1000 1.0 0.14 3500 160 210000 1e-12 0 .tmp/qlm-2d/data/N1000_Tp0.14 1000 0
.tmp/qlm-2d/glass2d batch 1000 1.0 0.08 6000 120 220000 1e-12 0 .tmp/qlm-2d/data/N1000_Tp0.08 1000 0
.tmp/qlm-2d/glass2d batch 4000 1.0 0.50 900  80  300000 1e-12 0 .tmp/qlm-2d/data/N4000_Tp0.50 1000 8
.tmp/qlm-2d/glass2d batch 4000 1.0 0.14 3000 64  310000 1e-12 0 .tmp/qlm-2d/data/N4000_Tp0.14 1000 8
.tmp/qlm-2d/glass2d batch 4000 1.0 0.08 5500 40  320000 1e-12 0 .tmp/qlm-2d/data/N4000_Tp0.08 1000 8
# Drop s0062, s0086 from N1000_Tp0.50 (failed quenches), then remin EH pairs, run run_analysis.py per ensemble (workers=2, OMP=1), and:
python3 submission/PC-011571/fit_and_plot.py .tmp/qlm-2d/npz submission/PC-011571/summary_results.json submission/PC-011571/figures
python3 submission/PC-011571/extra_checks.py .tmp/qlm-2d/npz submission/PC-011571/summary_results.json
python3 submission/PC-011571/make_figures.py .tmp/qlm-2d/npz .tmp/qlm-2d/data submission/PC-011571/summary_results.json submission/PC-011571/figures
```
