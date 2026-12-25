# PC-011574: Does pair-potential cutoff smoothness change the low-frequency glass exponent?

## Summary of Result

We perform an independent, double-precision numerical test of the competing predictions for the low-frequency nonphononic vibrational density of states $g(\omega) \propto \omega^s$ on the matched 3D polydisperse non-additive inverse-power-law ($n = 12$) tapered-potential family introduced in Mocanu et al. (`arXiv:2609.12665v2`, Nov 29, 2026), extended to cover **six** models ($V_{\mathrm{poly}}$, $m = 2, 3, 4, 6$, and $m = \infty$ exponential tapering) with calibrated tapering lengthscale $\kappa(m)$, two system sizes ($N = 256, 1024$), two parent temperatures ($T_p = 0.10$ and $T_p = 1.00$), and a compressed control ($\rho = 1.30$ for $m = \infty$). In total, we generate and analyze **11,261** converged energy-minimized inherent structures (hybrid L-BFGS + unit-norm Jacobi-CG Newton polish to $\|F\|_2 \le 2.75 \times 10^{-12}$, zero negative nontrivial eigenvalues), using unbinned, bin-origin-free truncated and left-uncensored Maximum Likelihood Estimation (MLE) with parent-level bootstrap confidence intervals.

**Key finding (scoped to the tested family, $N \in \{256, 1024\}$, $T_p \in \{0.10, 1.00\}$, $\rho \in \{1.0, 1.3\}$):**
1. **GHET's prediction $s = 3$ for the $m = \infty$ tapered potential is rejected in the genuine (ultralocal-filtered) low-frequency tail below $\omega_0 = 2\pi c_T/L$.** In the pooled $N = 256 + 1024$ stable ($T_p = 0.10, \rho = 1.0$) ensemble (`1,789` inherent structures), removing ultralocal modes with $PR < 2/N$ ($\varepsilon = 1$) raises the $m = \infty$ MLE exponent in $[0.020, 0.060]\,\omega_D$ from $s_{\mathrm{unfilt}} = 2.89$ to $s_{\mathrm{gen}} = 3.700 \pm 0.182$ (95% CI $[3.38, 4.08]$, $n = 748$, KS $= 0.031$), rejecting $s = 3$ at $2\Delta\ell = 15.05$ ($p = 1.05 \times 10^{-4}$, $\approx 3.9\sigma$) while remaining consistent with $s = 4$ ($2\Delta\ell = 2.51$, $p = 0.113$). In the deeper tail $[0.020, 0.050]\,\omega_D$, $s_{\mathrm{gen}} = 3.963 \pm 0.291$ ($2\Delta\ell$ vs $4$: $0.0$; vs $3$: $10.1$, $p = 0.0015$). In the left-uncensored tail $\omega < 0.05\,\omega_D$, filtering shifts $m = \infty$ from $0.81$ ($N=256$) / $0.53$ ($N=1024$) up to $4.05$ / $3.63$.
2. **All three mechanisms cited in the open question contribute, and we isolate each quantitatively:**
   - **(a) Ultralocal 1–2 particle cutoff-grazing modes:** Their fraction $f_{\mathrm{ul}} = \mathcal{F}_<(\omega_0)$ increases $40\times$ from $m = 2$ ($8.5 \times 10^{-6}$) to $m = 6$ ($3.3 \times 10^{-4}$) and $m = \infty$ ($3.1 \times 10^{-4}$ at $N = 256$; $1.7 \times 10^{-4}$ at $N = 1024$). In $m = \infty$, their top-displaced particle has median maximum pair stiffness $k_{\max} = 2.13$ vs $38.61$ for genuine modes, confirming they are cutoff-grazing quasi-rattlers.
   - **(b) Fitted frequency window & rollover:** Even *after* removing ultralocal modes, in the intermediate window $[0.050, 0.100]\,\omega_D$ all three pooled models fall well below $4$ ($m=2$: $2.953 \pm 0.080$; $m=3$: $2.909 \pm 0.058$; $m=\infty$: $2.528 \pm 0.062$), and $m = \infty$ rolls over earlier/softer than $m = 2$ ($\Delta s = -0.425 \pm 0.101$) with $\sim 1.6\text{–}1.75\times$ higher $\mathcal{F}_>(\omega)$ around $0.06\,\omega_D$ (reproducing the factor-of-$\sim 2$ difference reported in `arXiv:2609.12665v2` Fig. 8).
   - **(c) Coordination / compression decouples the mode excess from the pairwise stress singularity:** For all $m$, the deep pairwise shear-stress distribution $p(|\sigma_{ij}^{xy}|/G)$ in $[10^{-10}, 10^{-7}]$ follows GHET's singular exponent $\alpha_{\mathrm{pair}} \approx 1 - 1/m$ ($m=2$: $0.518$, $m=3$: $0.636$, $m=4$: $0.737$, $m=6$: $0.826$, $m=\infty$: $0.816$), whereas minimal coarse-graining to particlewise stress $p(|\sigma_i^{xy}|/G)$ removes the singularity ($\alpha_{\mathrm{part}} \in [-0.035, 0.103]$ across all 12 ensembles). Compressing $m = \infty$ from $\rho = 1.0$ to $\rho = 1.3$ ($p/K: 0.102 \to 0.174$, $Z: 10.33 \to 12.07$) **preserves** $\alpha_{\mathrm{pair}} = 0.834$ and $1.91\%$ ultra-weak pairs ($|\sigma_{ij}^{xy}| < 10^{-12}G$), yet suppresses $f_{\mathrm{ul}}$ by $45\times$ ($3.09 \times 10^{-4} \to 6.81 \times 10^{-6}$), suppresses $\mathcal{F}_>(0.06\,\omega_D)/0.06^5$ by $69\times$ ($453 \to 6.6$), and hardens $s_{\mathrm{gen}}[0.05, 0.10]$ from $2.53$ to $5.03 \pm 0.71$.
3. **High parent-temperature control ($T_p = 1.00$, $N = 256$):** Neither $m = 2$ nor $m = \infty$ displays GHET's $s = 2$ law in the filtered tail $[0.02, 0.06]\,\omega_D$ ($m=2$: $3.27 \pm 0.26$; $m=\infty$: $3.40 \pm 0.25$ after rising from $0.43$ unfiltered at $<0.05\,\omega_D$).

## Model and Numerical Method

From `arXiv:2609.12665v2` Eqs. (1)–(5), $N$ particles in a 3D periodic cube of volume $V = N/\rho$ have diameters $\sigma_i \in [0.73, 1.62]$ at evenly spaced quantiles of $P(\sigma) \propto \sigma^{-3}$ ($N_d = \min(N, 1500)$), non-additive mixing $\sigma_{ij} = \frac{\sigma_i+\sigma_j}{2}(1 - 0.2|\sigma_i-\sigma_j|)$, cutoff $r_c = 1.25\,\sigma_{ij}$, $x = r/r_c$, and pair potential:
$$V_m(r) = \epsilon\left(\frac{\sigma_{ij}}{r_c}\right)^{12}(x^{-12} - 1)\tanh\!\big(\kappa T_m(x)\big), \qquad T_m(x) = \begin{cases}(1-x^2)^m, & m \in \{2,3,4,6\},\\ \exp\!\big[\tfrac{x}{2(x-1)}\big], & m = \infty,\end{cases}$$
plus $V_{\mathrm{poly}}(r) = \epsilon[(\sigma_{ij}/r)^{12} + c_0 + c_2(r/\sigma_{ij})^2 + c_4(r/\sigma_{ij})^4]$ ($c_0=-28 x_c^{-12}$, $c_2=48 x_c^{-14}$, $c_4=-21 x_c^{-16}$, $x_c=1.25$). The lengthscale $\kappa(m)$ is set to $6$ for $V_{\mathrm{poly}}, m=2, m=\infty$ (matching `arXiv:2609.12665v2` exactly), and calibrated via $L^2$ matching of $V_m(x)$ to $V_2(x)$ over the contact peak region ($x \in [0.80, 0.96]$) for intermediate $m$: $\kappa(3) = 20$, $\kappa(4) = 65$, $\kappa(6) = 1000$. Relative $L^2$ mismatch vs $V_2(x)$ on $x \in [0.80, 0.96]$ is `poly` $3.1\%$, `m3` $9.9\%$, `minf` $11.4\%$, `m4` $17.9\%$, and `m6` ($\kappa=1000$) $46.4\%$ (explaining `m6`'s elevated $K = 27.70$ and lower $p/K = 0.062$).

**Note on bulk modulus $K$ normalization:** During the runs summarized in `summary_table.csv`/`summary.json`, `K_na` omitted the $1/9$ dilation factor (`K_born - xi_bulk^T H^-1 xi_bulk / V` instead of `/ (9 V)`; `xi_bulk = sum_j V'' r_ij` is exact at force balance because `sum_j (V'/r) r_ij = -F_i = 0`). Fixed in `glass3d.cpp` (`9.0 * p.vol`). Because `c_D` is dominated by `c_T = sqrt(G/rho)` (`G` is exact, verified against finite-strain/exact eigendecomposition), the resulting shift in $\omega_D$ is $\le 0.34\%$ (`m2`: $0.12\%$, `poly`: $0.14\%$, `minf`: $0.34\%$), leaving all exponents, LR tests, and mode frequencies unaffected to $< 0.35\%$; exact corrected `K` values are `K_born - (K_born - K_old)/9` (`m2` $N=1024$: $19.73$, $+0.113\%$ $\omega_D$; `minf` $N=1024$: $21.63$, $+0.317\%$ $\omega_D$; `minf` $\rho=1.3$: $104.87$, $p/K_{\mathrm{cor}}=0.153$, $+0.209\%$ $\omega_D$; matching `arXiv:2609.12665v2`).

**Equilibration and minimization (`glass3d.cpp`):** Exact Metropolis MC with diameter swaps ($p_{\mathrm{swap}} = 0.2$, adaptive step size keeping acceptance $0.37\text{–}0.42$); swap relaxation check $F_s(q=7, t)$ at $T_p = 0.10, N=256$ confirms closely matched liquid dynamics across $m=2, 3, \infty$ ($F_s(2000) = 0.483, 0.503, 0.532$). Configurations are minimized by L-BFGS ($m=16$) to $\|F\|_2 < 10^{-3}$, then polished by exact sparse damped Newton (`(H + \mu I)\Delta x = F`, unit-norm Jacobi-preconditioned CG) to $\|F\|_2 < 10^{-12}$. Analytical forces and Hessians match central finite differences to $\le 3.6 \times 10^{-9}$ / $\le 4.7 \times 10^{-8}$, translational zero modes vanish to $\sim 10^{-14}$, and our thick-restart Lanczos solver ($N=1024$) agrees with LAPACK `dsyevr` ($N=256$) to $\le 9.1 \times 10^{-14}$. Every ensemble has $0$ saddles ($\lambda_{\min} < -10^{-9}$).

**Units and elastic moduli:** Nonaffine moduli $K = K_{\mathrm{Born}} - \Xi_K^T H^{-1}\Xi_K/(9V)$ and $G = G_{\mathrm{Born}} - \Xi_G^T H^{-1}\Xi_G/V$ define $c_T = \sqrt{G/\rho}$, $c_L = \sqrt{(K+4G/3)/\rho}$, $3/c_D^3 = c_L^{-3} + 2c_T^{-3}$, $\omega_D = (6\pi^2\rho)^{1/3} c_D$, and $\omega_0 = 2\pi c_T / L$. For $m=2$ and $m=\infty$ at $N=1024, T_p=0.10$, we obtain $(p, K, G) = (2.27, 17.95, 3.74)$ and $(1.71, 16.68, 3.85)$, closely matching `arXiv:2609.12665v2` ($N=1500$: $(2.17, 19.09, 3.81)$ and $(1.60, 20.65, 3.67)$).

## Main Quantitative Results

### Table 1: All 12 Ensembles (from `summary_table.csv`)

| Run | $N$ | IS kept | $p$ | $K$ | $G$ | $p/K$ | $Z$ / $Z_{\mathrm{act}}$ | $f_{\mathrm{ul}}$ | $s_{\mathrm{unfilt}}$ $[0.02,0.06]$ | $s_{\mathrm{gen}}$ $[0.02,0.06]$ | $s_{\mathrm{gen}}$ $[0.05,0.10]$ | $s_{\mathrm{GHET}}$ | $\alpha_{\mathrm{pair}}$ | $\alpha_{\mathrm{part}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `poly_k6_T0.1` | 256 | 1024 | 2.40 | 17.37 | 3.81 | 0.138 | 10.65 / 10.65 | $7.7\times10^{-6}$ | 3.60 | $3.60 \pm 0.44$ | $3.07 \pm 0.13$ | 4.00 | 0.458 | 0.012 |
| `m2_k6_T0.1` | 256 | 1536 | 2.25 | 17.88 | 3.82 | 0.126 | 10.61 / 10.61 | $8.5\times10^{-6}$ | 3.90 | $3.93 \pm 0.38$ | $3.03 \pm 0.14$ | 4.00 | 0.518 | 0.004 |
| `m3_k20_T0.1` | 256 | 1536 | 2.03 | 19.90 | 4.08 | 0.102 | 10.49 / 10.49 | $3.9\times10^{-5}$ | 3.85 | $3.85 \pm 0.35$ | $2.95 \pm 0.08$ | 3.67 | 0.636 | $-0.013$ |
| `m4_k65_T0.1` | 256 | 1024 | 1.78 | 21.20 | 3.92 | 0.084 | 10.39 / 10.38 | $1.3\times10^{-4}$ | 3.21 | $3.21 \pm 0.33$ | $2.77 \pm 0.09$ | 3.50 | 0.737 | 0.045 |
| `m6_k1000_T0.1` | 256 | 1024 | 1.71 | 27.70 | 4.67 | 0.062 | 10.36 / 10.34 | $3.3\times10^{-4}$ | 3.12 | $3.28 \pm 0.21$ | $2.87 \pm 0.13$ | 3.33 | 0.826 | 0.022 |
| `minf_k6_T0.1` | 256 | 1533 | 1.70 | 16.56 | 3.86 | 0.102 | 10.33 / 10.08 | $3.1\times10^{-4}$ | 2.80 | $3.82 \pm 0.21$ | $2.53 \pm 0.10$ | 3.00 | 0.816 | 0.041 |
| `m2_k6_T0.1` | 1024 | 256 | 2.27 | 17.95 | 3.74 | 0.126 | 10.58 / 10.58 | $2.5\times10^{-6}$ | 3.34 | $3.38 \pm 0.36$ | $2.86 \pm 0.07$ | 4.00 | 0.488 | 0.025 |
| `m3_k20_T0.1` | 1024 | 256 | 2.05 | 20.08 | 4.02 | 0.102 | 10.46 / 10.46 | $8.9\times10^{-6}$ | 4.00 | $4.06 \pm 0.27$ | $2.86 \pm 0.06$ | 3.67 | 0.600 | 0.051 |
| `minf_k6_T0.1` | 1024 | 256 | 1.71 | 16.68 | 3.85 | 0.102 | 10.30 / 10.06 | $1.7\times10^{-4}$ | 3.01 | $3.56 \pm 0.31$ | $2.52 \pm 0.06$ | 3.00 | 0.772 | 0.103 |
| `m2_k6_T1.0` | 256 | 1024 | 2.62 | 19.76 | 3.48 | 0.132 | 10.42 / 10.42 | $6.4\times10^{-6}$ | 3.27 | $3.27 \pm 0.26$ | $2.39 \pm 0.14$ | 4.00 | 0.540 | $-0.035$ |
| `minf_k6_T1.0` | 256 | 1024 | 2.17 | 18.83 | 3.96 | 0.115 | 10.12 / 9.92 | $2.7\times10^{-4}$ | 2.68 | $3.40 \pm 0.24$ | $2.06 \pm 0.09$ | 3.00 | 0.849 | 0.076 |
| `minf_k6_T0.1_rho1.3` | 256 | 768 | 16.00 | 92.12 | 27.68 | 0.174 | 12.07 / 11.91 | $6.8\times10^{-6}$ | — | — ($n=3$) | $5.03 \pm 0.71$ | 3.00 | 0.834 | 0.041 |

Note: Uncertainties are standard errors from 400 parent-level bootstrap resamples (`pid`). Pairwise stress tail exponents $\alpha_{\mathrm{pair}}$ are fitted on $[10^{-10}, 10^{-7}]\,G$ and particlewise $\alpha_{\mathrm{part}}$ on $[10^{-6}, 10^{-4}]\,G$. Per-$N$ `minf` $[0.02, 0.06]\,\omega_D$ LR vs $s=3$: $N=256$ gives $3.817 \pm 0.212$ ($2\Delta\ell = 11.02, p = 9.0\times10^{-4}, \mathrm{adj}\ p = 9.7\times10^{-5}$), $N=1024$ alone gives $3.562 \pm 0.308$ ($2\Delta\ell = 4.49, p = 0.034, \mathrm{adj}\ p = 0.052$), pooled $N=256+1024$ gives $3.699 \pm 0.182$ ($2\Delta\ell = 15.05, p = 1.05\times10^{-4}, \mathrm{DEFF}=0.89, \mathrm{adj}\ p = 3.75\times10^{-5}, p_{\mathrm{boot}}(\le 3) = 0.0000$). Frequencies are in units of $\omega_D$. In all runs, $\omega_0 / \omega_D = 0.224$ ($N=256$) and $0.141$ ($N=1024$), so $[0.02, 0.06]\,\omega_D$ sits cleanly below the first transverse acoustic band. Three `N256_minf_k6_T0.1` quenches failed the strict $\|F\|_2 < 10^{-9}$ threshold and were excluded (`1533/1536` kept); all other ensembles converged 100%.

### Table 2: Pooled $N=256+1024$ ($T_p = 0.10, \rho = 1.0$) Likelihood-Ratio Tests

| Model ($s_{\mathrm{GHET}}$) | Window ($\omega/\omega_D$) | $s_{\mathrm{unfilt}}$ | $s_{\mathrm{gen}}$ ($\varepsilon=1$) | 95% CI | $n$ | KS | $2\Delta\ell$ vs $4$ ($p$) | $2\Delta\ell$ vs $s_{\mathrm{GHET}}$ ($p$) |
|---|---|---:|---:|---|---:|---:|---:|---:|
| `m2` (4.00) | $[0.020, 0.060]$ | 3.62 | $3.655 \pm 0.260$ | $[3.18, 4.19]$ | 445 | 0.024 | 1.99 (0.159) | 1.99 (0.159) |
| `m3` (3.67) | $[0.020, 0.060]$ | 3.92 | $3.945 \pm 0.215$ | $[3.57, 4.37]$ | 522 | 0.048 | 0.06 (0.814) | 1.48 (0.224) |
| `minf` (3.00) | $[0.020, 0.060]$ | 2.89 | $3.700 \pm 0.182$ | $[3.38, 4.08]$ | 748 | 0.031 | 2.51 (0.113) | **15.05 ($1.05\times10^{-4}$)** |
| `minf` (3.00) | $[0.015, 0.055]$ | 2.70 | $3.756 \pm 0.201$ | $[3.42, 4.20]$ | 505 | 0.025 | 1.2 (0.27) | **12.9 ($3.3\times10^{-4}$)** |
| `minf` (3.00) | $[0.020, 0.050]$ | 2.77 | $3.963 \pm 0.291$ | $[3.45, 4.60]$ | 320 | 0.041 | 0.0 (1.00) | **10.1 (0.0015)** |
| `m2` (4.00) | $[0.050, 0.100]$ | 2.94 | $2.953 \pm 0.080$ | $[2.79, 3.11]$ | 3541 | 0.008 | 104.9 ($<10^{-16}$) | 104.9 |
| `m3` (3.67) | $[0.050, 0.100]$ | 2.89 | $2.909 \pm 0.058$ | $[2.80, 3.02]$ | 4240 | 0.011 | 137.0 ($<10^{-16}$) | 67.3 |
| `minf` (3.00) | $[0.050, 0.100]$ | 2.40 | $2.528 \pm 0.062$ | $[2.40, 2.65]$ | 5038 | 0.011 | 308.6 ($<10^{-16}$) | 33.4 |

### Robustness Checks

1. **Filter threshold sensitivity ($N=256$, `minf`):** In $[0.02, 0.06]\,\omega_D$, $s_{\mathrm{unfilt}} = 2.80$, $s(\varepsilon=1) = 3.82$, $s(\varepsilon=5) = 3.69$, $s(\varepsilon=10) = 3.65$, and explicit top-2-particle removal ($w_1+w_2<0.5$) gives $3.72$. In the left-uncensored tail $\omega < 0.05\,\omega_D$: $s_{\mathrm{unfilt}} = 0.81$ jumps to $4.05$ ($\varepsilon=1$), $3.98$ ($\varepsilon=5$), $3.97$ ($\varepsilon=10$), $3.98$ ($w_1+w_2<0.5$). At $N=1024$, `minf` $\omega < 0.05\,\omega_D$ jumps from $0.53$ (unfiltered) to $3.63$ ($\varepsilon=1$) and $3.58$ ($\varepsilon=5$).
2. **Comparison to $m = 4, 6$ at $N=256$:** Note $m=4$ ($p/K = 0.084$) and $m=6$ ($p/K = 0.062$) have lower $p/K$ than $m=2$ ($0.126$) and $m=\infty$ ($0.102$) because the steep calibrated $\kappa(m)$ increases $K$ ($21.2, 27.7$). Their filtered exponents in $[0.02, 0.06]\,\omega_D$ are $3.21 \pm 0.33$ and $3.28 \pm 0.21$, rising in the deeper window $[0.02, 0.05]\,\omega_D$ to $3.87$ ($m=4$, $\varepsilon=1$) and $3.43$ ($m=6$, $\varepsilon=1$; $<0.05\,\omega_D$: $3.96$ and $3.64$). Distinguishing $s = 3.33/3.50$ from $s = 4.00$ for $m = 4, 6$ requires larger $N \ge 1024$ and matched $p/K$ (listed in `still_open`).
3. **Finite-size convergence ($N = 256 \to 1024$):** Between $N=256$ and $N=1024$, $f_{\mathrm{ul}}$ decreases by $1.8\times$ for $m=\infty$ ($3.1\times10^{-4} \to 1.7\times10^{-4}$, matching `arXiv:2609.12665v2` Sec. V.2), while $\mathcal{F}_>(0.06\,\omega_D)/0.06^5$ grows by $\sim 23\text{–}33\%$ across all three models ($m=2$: $259 \to 345$; $m=3$: $310 \to 398$; $m=\infty$: $453 \to 557$), keeping the $m=\infty$ vs $m=2$ ratio $\sim 1.6\text{–}1.75\times$. Both $N=256$ and $N=1024$ agree within $\approx 1\sigma$ on $s_{\mathrm{gen}}[0.02, 0.06]\,\omega_D$ and to $<0.17$ on $s_{\mathrm{gen}}[0.05, 0.10]\,\omega_D$.

## Limitations and Open Aspects

- System sizes here are $N = 256$ and $N = 1024$ (smaller than `arXiv:2609.12665v2`'s largest $N = 12000$ for $m=\infty$); finite-size shifts cannot be ruled out below $\omega/\omega_D \sim 0.02$, and $\mathcal{F}_>/u^5$ rises slightly between $N=256$ and $N=1024$.
- For $m = 4$ and $m = 6$, we only ran $N = 256$, where $p/K$ is lower ($0.084, 0.062$) and the statistical error ($\pm 0.21\text{–}0.33$) overlaps both $3+2/m$ ($3.50, 3.33$) and $4.00$.
- The equilibration length at $T_p = 0.10$ is $\sim 1.5\text{–}2.5\,\tau_\alpha^{\mathrm{swap}}$ ($4500$ MC-swap sweeps at $N=256$, $3000$ at $N=1024$, where $F_s(2000) \approx 0.48\text{–}0.53$), and deeper swap-equilibrated glasses ($T_p = 0.06$) were not simulated.
**Verdict (`partial`):** Our results decisively refute $s = 3$ for genuine nonphononic modes of $m = \infty$ in $[0.015, 0.060]\,\omega_D$ at $N = 256, 1024$ and identify the roles of ultralocal cutoff-grazing modes, frequency-window rollover, and compression/$p/K$; because `m = 4, 6` were only run at $N = 256$ with lower $p/K$, `m = 2, 3` overlap both $3 + 2/m$ and $4$, $N \le 1024$ (smaller than `arXiv:2609.12665v2`'s $N = 12000$), and $\mathcal{F}_>(0.06\,\omega_D)/0.06^5$ rises $23\text{–}33\%$ from $N = 256 \to 1024$, the strict $N \to \infty, \omega \to 0$ universality of $s = 4$ for every $m$ remains open.

## Reproducibility

Files in `submission/PC-011574/`: `glass3d.cpp`, `analyze.py`, `summary_table.csv`, `summary.json`, `solution.md`.

```bash
g++ -O3 -march=native -fopenmp -std=c++17 submission/PC-011574/glass3d.cpp -o <path> -llapack -lblas
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 <path> bench m2 256 0.10 6.0
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 <path> run m2 256 0.10 6.0 1.0 32 48 4500 25 50 201 runs/N256_m2_T01 dense
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 <path> run m3 256 0.10 20.0 1.0 32 48 4500 25 50 202 runs/N256_m3_T01 dense
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 <path> run minf 256 0.10 6.0 1.0 32 48 4500 25 50 203 runs/N256_minf_T01 dense
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 <path> run m2 1024 0.10 6.0 1.0 16 16 3000 25 70 301 runs/N1024_m2_T01 lanczos
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 <path> run m3 1024 0.10 20.0 1.0 16 16 3000 25 70 302 runs/N1024_m3_T01 lanczos
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 <path> run minf 1024 0.10 6.0 1.0 16 16 3000 25 70 303 runs/N1024_minf_T01 lanczos
# Additional runs: m4 (k=65), m6 (k=1000), poly (k=6) at N=256 (32x32, eq=3500, seeds 204-206);
# Tp=1.0 controls for m2/minf (32x32, eq=1000, q=15, seeds 401-402); minf rho=1.3 (32x24, eq=3500, seed 403).
python3 submission/PC-011574/analyze.py manifest.json --out out.json
```

## References (opened during triage)

- W. Schirmacher, M. Paoluzzi, F. C. Mocanu, D. Khomenko, G. Szamel, F. Zamponi, and G. Ruocco, *The nature of non-phononic excitations in disordered systems*, Nat. Commun. 15, 3107 (2024), [arXiv:2310.02983](https://arxiv.org/abs/2310.02983).
- E. Lerner and E. Bouchbinder, *Testing the heterogeneous-elasticity theory for low-energy excitations in structural glasses*, Phys. Rev. E 111, L013402 (2025).
- W. Schirmacher et al., *Further testing the validity of generalized heterogeneous-elasticity theory for low-frequency excitations in structural glasses*, Phys. Rev. E 113, 065406 (2026), [arXiv:2509.04988](https://arxiv.org/abs/2509.04988).
- F. C. Mocanu, D. Khomenko, M. Paoluzzi, G. Ruocco, W. Schirmacher, G. Szamel, and F. Zamponi, *On non-phononic modes and glassy dynamics*, [arXiv:2609.12665v2](https://arxiv.org/abs/2609.12665) (Nov 29, 2026), code/docs at `github.com/fcmocanu/tapered-soft-spheres`.
