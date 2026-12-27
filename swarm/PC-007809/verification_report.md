# Verification Report — PC-007809 (Revised Submission)

**Target:** `solution.md`, `verify_urban_gravity.py`, `results_data.json`, `result.json`, `ISSUE.md`, `RESPONSE.md`  
**Problem verdict:** `partial` (narrowed claim; every numerical entry reproduced and independently checked).

---

## 1. Reproduction of `verify_urban_gravity.py`

Running on a single CPU core:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_urban_gravity.py
```
completes cleanly with exit code 0 (zero warnings under `-W error`) in ~264 s, writing `results_data.json` (173,636 bytes) with all seven experiments:
- **Exp 1:** 2D square-lattice kernel moments ($L = 64 \to 2048$) and Theorem 1 empirical 3D compatibility window (Bettencourt & Lobo 2015, Table 1; Molinero & Thurner 2021 $D_p = 2.14$).
- **Exp 2:** Continuous preferential-attachment Bessel CF / Hankel transform, exact $\gamma = 3$ Cauchy Poisson-series cross-check ($\le 1.08\times 10^{-12}$), quadrature convergence, 2D stable tail convergence, asymptotic area inversion ($\rho_* = 10^{-5}$), and Yule branching random walk check ($M = 4096$, 200 trials).
- **Exp 3:** Binary Rybski et al. (2013, Eq. 1) 2D FFT simulations ($N = 65 \to 513$) and Eq. (5) Bernoulli MLE recovery ($\hat{\gamma}_{\text{MLE}} = 2.5$).
- **Exp 4:** 2D Schläpfer co-visitation integral $I(r)$, generalized 3D fractal-street scaling, Soneira–Peebles fractal baselines ($D_p = 1.5, N = 128 \to 4096$), MaxEnt log-cost inversion with independently determined commuting distances (Dong et al. 2022; Louf & Barthelemy 2014), exact $R_{\text{crit}}$ crossover, $r_1$ sensitivity, required linear-$R_{\max}$ scaling for constant $\gamma = 1.76$, finite-span comparison over Schläpfer et al. (2014)'s Portuguese city range ($N \in [4\times 10^3, 5\times 10^5]$), and empirical contact-data benchmarks (Lambiotte et al. 2008; Krings et al. 2009; Goldenberg & Levy 2009; Onnela et al. 2011; Schläpfer et al. 2014).
- **Exp 5:** Boucherie et al. (2025) SI Eqs. (158)–(162) piecewise-to-global aggregation and Hong et al. (2019) radiation-on-landscape exponents.
- **Exp 6:** AMM–logit sensitivity sweep and master synthesis comparison.
- **Exp 7:** (7a) Comparison of Theorem 2 with Li, Rybski & Kropp (2021, *Singularity cities*) via exact discrete-time Fourier mean-field ($M = 512, 1024, 2048$), exact $N = 513$ open-boundary ($Z_j$) vs. periodic ($M = 512, 2048$) vs. infinite-lattice 2D stable boundary separation at $S = 10^5$, exact $\gamma = 3^-$ perturbation ($\partial_\gamma \alpha_{\text{eff}}|_{\gamma=3} = 1 + 4/x + O(x^{-2})$), linear crossover fits ($2.10\gamma - 3.09$ at $r = 200$), Eq. (2) $S^{1/3}$ collapse residuals, open-boundary stochastic runs ($N = 257$, 3 seeds each), and an open-boundary inside-vs-outside $R_c$ crossover check (8-seed stochastic ensemble + open-boundary deterministic mean-field on $N = 257$); (7b) city-relevant density-threshold sensitivity ($\rho_* a^2 \in [10^{-5}, 93.75]$, fixed total $M$, fixed enclosed $M_{\text{in}}$, cross-$\gamma \in [2.25, 3.00]$, and 15-city French FUA cross-sectional OLS over $M \in [5\times 10^5, 1.15\times 10^7]$), exact fourth-order cancellation identity $C_1(\gamma) = \frac{\zeta(3)}{2}(\gamma - 2)^4 + O((\gamma - 2)^5)$, exact 5% tail-accuracy bounds ($a \le 7.2\text{ m}$ at $300\text{ km}^{-2}$ for $M = 2.4\times 10^6$; $a \le 11.8\text{ m}$ for Paris), parameter-free peak-to-boundary density-contrast bounds ($\rho(0)/\rho_* \ge 7{,}593$–$9{,}017$ for 5% accuracy, central $1\text{ km}^2$ disk average $\ge 4.37\times 10^5$–$1.05\times 10^6\text{ km}^{-2}$, realistic contrasts $[20, 150]$ locking $x_* \in [0.53, 1.52]$ and $\beta_A^{\text{total}} \in [0.978, 1.115]$), and full finite-$a$ Bessel cross-checks (including $\beta_A^{\text{total}} = 1.0508$ vs. $1.0502$ at $\rho_* a^2 = 3.0$, and smooth Bessel peak density $7.3\%$–$10.4\%$ above $f_\nu(0)/L^2$ at $\gamma = 2.50$).

---

## 2. Independent Numerical & Analytical Cross-Checks

All baseline checks (Theorems 1, 2, 3a–3c, Section 5) plus new checks for the revised sections were verified independently without importing `verify_urban_gravity.py`:

| Check | Result in `results_data.json` / `solution.md` | Independent check | Agreement |
|---|---|---|---|
| Thm 1: full-grid lattice $Z, F_{\text{out}}, \langle r \rangle$ ($L=128, 256$) | Table §2 | Direct full grid | $< 10^{-10}$ |
| Thm 2: Bessel CF vs. Schwinger integral ($\gamma=2.3, 2.5, 3.5$) | §3.1 | Direct integral | $\le 2.2\times 10^{-15}$ |
| Thm 2: contour-rotated 2D stable $f_\nu(x)$ vs. convergent series ($\gamma = 2.5, x = 1.267$) | `exp7.threshold_bessel_vs_stable_g25` | 60-term exact series | $2.24\times 10^{-16}$ |
| Thm 2: 2D stable CDF identity $dF_\nu/dx = 2\pi x f_\nu(x)$ ($\gamma = 2.25\text{–}3.30$) | `exp7` | Numerical derivative | $< 10^{-5}$ |
| Exp 7a: discrete-time tail prefactor $w(\mathbf{r}, T)/[S_T \tau_{\text{eff}} P(\mathbf{r})]$ ($G_0 = 5.0, r = 60$) | §3.1.1 ($\tau_{\text{eff}} = \sum G_n/(1+G_n)$) | Direct 2D FFT ($M=256$) | $1.015$ (vs. $0.633$ using $\ln S$, $0.315$ using $\sum G_n$) |
| Exp 7a: larger-grid 4-seed stochastic open-boundary $N = 513$ Li et al. Eq. (1) ($\gamma = 2.25, 2.50, 2.75$) | §3.1.1 crossover & Fig. 6(b) $\delta$ | Direct open $N = 513$ 4-seed ens. | $\gamma=2.25$: inside $1.136 \to$ outside $1.622$ ($>1.50$), $\delta=1.108\pm 0.021$ ($1.073$); $\gamma=2.50$: inside $1.729 \to$ outside $2.449$ ($>2.00$), $\delta=1.200\pm 0.017$ ($1.193$); $\gamma=2.75$: inside $2.242 \to$ outside $3.133$ ($>2.50$), $\delta=1.298\pm 0.017$ ($1.368$) |
| Exp 7b: exact analytic $\beta_A^{\text{total}}$ and $\beta_A^{\text{in}}$ vs. finite differences ($x_* \ge 0.25$) | Table §3.1.2 | Direct closed-form eval | $\le 8.35\times 10^{-4}$ ($\beta_A^{\text{total}}$), $\le 1.56\times 10^{-4}$ ($\beta_A^{\text{in}}$) |
| Exp 7b: finite-$a$ full Bessel vs. 2D stable ($\gamma = 2.50, t = 14.69$, density $r = 10\text{–}250$ and full threshold sweep $\rho_* a^2 \in [0.03, 93.75]$) | Table §3.1.2 | Direct Hankel $J_0, J_1$ quad | Density $1.20\%$ ($r=10$) $\to 0.029\%$ ($r=250$); $\beta_A^{\text{total}}, \beta_A^{\text{in}}$ agree $\le 0.25\%$ across $\rho_* a^2 \in [0.03, 18.75]$ ($0.9047$–$1.3164$ / $0.8470$–$0.8586$); at $93.75$: $\beta_A^{\text{total}} = 4.022$, $\beta_A^{\text{in}} = 0.936$ |
| Thm 3c: independent US commuting MaxEnt check (Louf & Barthelemy 2014, $23\text{ mi/day}$, half $18.5\text{ km}$, $r_1=50\text{ m}$) | §4.4 size-dependent $\gamma(R)$ | Exact $\phi(q)$ inversion | $R_{\text{crit}} = 147.9\text{ km}$; $\gamma(R)$ drifts $0.391 \to 1.431 \to 1.866 \to 2.004$ ($R = 30 \to 150\text{ km}$) |
| Thm 3a: $I(r)$ ($r = 10, 20, 40, 80$) | §4.2 | 2D polar `dblquad` | $\le 9.1\times 10^{-8}$ |
| Thm 3b: $Y = \sum \Lambda^2$ kernel independence ($\eta = 0.5, 1.84, 2.0, 5.0$) | §4.3 | Periodic ring test | Exact ($2500.000000$) |
| Thm 3c: discrete 20,000-bin MaxEnt & MLE score check (Shanghai, Beijing) | Table §4.4 | Discrete 20k-bin solver | Diff $7.1\times 10^{-9}$ (Shanghai), $4.7\times 10^{-9}$ (Beijing); MLE score $0.00$ |
| Thm 3c: exact $R_{\text{crit}}$ for $\langle C_d \rangle = 7.84\text{ km}$ ($r_1 = 10, 50, 100\text{ m}$) | $69.35, 54.95, 48.60\text{ km}$ | $(R_{\text{crit}}-r_1)/\ln(R_{\text{crit}}/r_1)$ | $< 10^{-10}$ |
| Sec 5: Boucherie et al. SI Eqs. (158)–(162) ($p_{\text{wt}} = 2, 4$) | §5 | Adaptive `quad` + $R_{\max}=10^7$ | $\le 0.003$ (cusp trapz) |
| Exp 3: Rybski Eq. (5) MLE ($\gamma_{\text{true}} = 2.5, N = 129$) | $\hat{\gamma}_{\text{MLE}} = 2.5$ | Exact log-likelihood | Exact |

---

## 3. Primary Literature Verification

All empirical values quoted in `solution.md`, `result.json`, `ISSUE.md`, and `RESPONSE.md` were checked directly against opened primary PDFs/postprints:
- **Li, Rybski & Kropp (2021)** (open PIK postprint): Eq. (1), $g$-schedule, Eq. (2) rescaling, Eq. (5) $\alpha = 2\gamma - 3$, major-cluster restriction $r \le R_c$, Fig. 6(b) $\delta = 0.45\gamma^2 - 1.66\gamma + 2.53$.
- **Lambiotte et al. (2008)** (`arXiv:0802.2178`): 2.5M Belgian mobile users, 810M calls/SMS, $P_d = L_d/N_d \propto d^{-2}$ ($5$–$100\text{ km}$).
- **Krings et al. (2009)** (`arXiv:0905.0692`): 571 Belgian cities, $L_{AB} = K P_A P_B / d_{AB}^2$ ($d > 10\text{ km}$).
- **Goldenberg & Levy (2009)** (`arXiv:0906.3202`): 100k Facebook users (1,297 zip pairs) & 4,455 emails, $f(r) \propto r^{-1.03\pm 0.03}$ (Newman MLE $1.12$ FB, $1.20$ email).
- **Onnela et al. (2011)** (`arXiv:1011.4859`): 3.4M European mobile users, 5.2M reciprocated ties, MLE $P(d) \propto d^{-\alpha}$ with $\alpha \approx 1.58$ (voice, $d_{\min} = 7.1\text{ km}$) and $\alpha \approx 1.49$ (text, $d_{\min} = 4.1\text{ km}$) for $d < 800\text{ km}$.
- **Schläpfer et al. (2014)** (`arXiv:1210.5215`): Portugal mobile $K_r \propto N^\beta$, $\beta = 1.12\,[1.11, 1.14]$ (overall $1.05$–$1.15$, non-reciprocal $1.13$–$1.24$), UK landlines $\beta = 1.08$–$1.14\,[1.05, 1.17]$.
- **Louf & Barthelemy (2014)** (`arXiv:1401.8200`): 441 US urbanized areas, $L_{\text{tot}}/P = 23 \pm 7\text{ miles/day}$, $A \sim P^{0.85}$.
- **Dong et al. (2022)** (`arXiv:2204.12865`): ~50M smartphone users across 234 Chinese cities, $\langle C_d \rangle = 7.84 \pm 0.066\text{ km}$ ($p = 0.327, r^2 < 0.01$ vs. population; $p = 0.916, r^2 < 0.01$ vs. built-up area; Shanghai $8.82\text{ km}$, Daqing $8.64\text{ km}$), Extended Data Table 2 built-up areas.
- Previously verified primary sources: **Bettencourt & Lobo (2015)**, **Molinero & Thurner (2021)**, **Schläpfer et al. (2021)**, **Rybski et al. (2013)**, **Kwon et al. (2023)**, **Boucherie et al. (2025)**, **Ribeiro & Rybski (2023)**.
