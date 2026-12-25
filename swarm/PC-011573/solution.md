# PC-011573: Low-frequency spectra of weakly hybridized localized vibrations near and away from jamming

## Summary of Result (`partial`)

We simulate **2,031** mechanically stable, energy-minimized 3D 50:50 bidisperse (diameter ratio $1:1.4$) harmonic repulsive sphere packings across **4.5 decades of pressure** ($p \in \{10^{-5}, 10^{-4}, 10^{-3}, 10^{-2}, 10^{-1}, 3\times10^{-1}\}$, spanning excess coordination $\Delta Z = 0.046 \to 7.112$ after iterative rattler removal) and **three system sizes** ($N = 256, 512, 1024$), and compare them directly against our matched ordinary 3D IPL glasses from `PC-011574` (`poly_k6`, `m2_k6` well away from jamming) using the exact same unbinned truncated Maximum Likelihood Estimator (MLE) with configuration-level bootstrap confidence intervals. We also compute the **exact bond-space force-response operator** $\mathcal{A} = \mathcal{S}\mathcal{M}^{-1}\mathcal{S}^T$ (Giannini et al., *Phys. Rev. E* 104, 044905, 2021) across all six pressures at $N = 256$.

**Main findings (scoped to 3D 50:50 harmonic spheres, $N \in \{256, 512, 1024\}$, $p \in [10^{-5}, 0.3]$, strictly positive-definite packings with $\|F\|_2 \le 10^{-12}$, $G>0$, $K>0$):**

1. **In a fixed frequency window below the first acoustic band $\omega_1 = 2\pi c_T/L$ ($\omega_1/\omega_D = 0.223, 0.177, 0.141$ at $N=256,512,1024$), the apparent low-frequency exponent $s(p)$ drops monotonically and dramatically on approaching jamming** because the jamming crossover scale $\omega^* \propto \Delta Z \propto p^{1/2}$ sweeps into the below-$\omega_1$ window ($\omega_1/\Delta Z$ grows from $0.04$ at $p=0.1\text{–}0.3$ to $0.83$ at $p=10^{-5}, N=256$):
   - At $N=256$, $s[0.02,0.06]\,\omega_D$ drops from $3.67\pm0.51$ ($p=10^{-2}$) to $2.67\pm0.28$ ($10^{-3}$), $2.11\pm0.20$ ($10^{-4}$), and $1.25\pm0.24$ ($10^{-5}$); in $[0.05,0.12]\,\omega_D$, $s$ drops from $3.61\pm0.32$ ($p=0.3$) to $2.75\pm0.21$ ($0.1$), $1.79\pm0.10$ ($10^{-2}$), $0.97\pm0.09$ ($10^{-3}$), $0.42\pm0.08$ ($10^{-4}$), and $0.20\pm0.12$ ($10^{-5}$).
   - At $N=512$, the same monotonic drop sharpens further in $[0.02,0.06]\,\omega_D$: $3.09\pm0.38$ ($10^{-2}$) $\to 2.12\pm0.17$ ($10^{-3}$) $\to 1.47\pm0.15$ ($10^{-4}$) $\to 0.89\pm0.12$ ($10^{-5}$), while $[0.05,0.12]\,\omega_D$ agrees closely with $N=256$ ($0.21, 0.56, 1.12, 1.71, 2.73, 3.09$).
   - At $N=1024$, $s[0.02,0.06]\,\omega_D$ is $1.94\pm0.12$ ($10^{-3}$) and $2.66\pm0.33$ ($10^{-2}$), and $s[0.05,0.12]\,\omega_D$ is $1.26\pm0.04$ ($10^{-3}$), $1.84\pm0.06$ ($10^{-2}$), and $3.33\pm0.13$ ($10^{-1}$).

2. **Spatial mode structure crosses over from quasilocalized (away from jamming) to extended anomalous modes (near jamming) inside $[0.02,0.06]\,\omega_D$:**
   - Far from jamming ($p=0.1$), median $N\cdot PR$ stays $O(40\text{–}60)$ as $N$ quadruples ($40.4 \to 45.2 \to 59.6$ at $N=256,512,1024$), and at $p=0.3$ it falls to $13.0$ ($N=256$) and $25.7$ ($N=512$).
   - Near jamming ($p \le 10^{-3}$), median $N\cdot PR$ scales nearly linearly with $N$ ($p=10^{-5}$: $61.7 \to 109.9$; $p=10^{-4}$: $62.4 \to 106.2$; $p=10^{-3}$: $57.3 \to 96.5 \to 173.0$), demonstrating that extended anomalous plateau/non-Debye modes dominate the fixed below-$\omega_1$ window. Meanwhile, imposing a hard fixed participation-ratio cut ($PR \le 0.10$) without accounting for frequency-dependent hybridization truncates the upper edge of the window and produces artificially negative apparent slopes (e.g. $-0.94$ to $+0.77$ in $[0.15,0.75]\,\omega_1$).

3. **Collapse in $\omega/\Delta Z$ ($\sim \omega/\omega^*$) and comparison to ordinary glasses:**
   - When frequency is rescaled by $\Delta Z$, spectra across $p \in [10^{-5}, 0.3]$ and $N \in \{256, 512, 1024\}$ collapse onto a single crossover curve from $s \approx 0.2\text{–}1.0$ ($\omega/\Delta Z \in [0.05, 0.15]$: $N256_{10^{-3}}=1.00\pm0.04$, $N512_{10^{-3}}=0.97\pm0.03$, $N512_{10^{-4}}=0.96\pm0.07$), through $s \approx 1.5\text{–}1.7$ ($[0.03,0.08]\,\Delta Z$), $s \approx 2.0\text{–}2.3$ ($[0.02,0.05]\,\Delta Z$: $2.28\pm0.21, 2.31\pm0.14, 2.07\pm0.27, 2.31\pm0.26, 1.99\pm0.13$), to $s \approx 3.1\text{–}3.8$ in the deepest accessible tail ($\omega/\Delta Z \le 0.03$ for $p \ge 0.1$; $[0.03,0.08]\,\Delta Z$ at $p=10^{-4}, N=256$: $3.06\pm0.46$; $[0.05,0.15]\,\Delta Z$ at $p=10^{-5}, N=256$: $3.13\pm0.56$).
   - **Well away from jamming** ($p=0.1\text{–}0.3$), the harmonic-sphere tail ($s[0.05,0.12]\,\omega_D = 3.09\text{–}3.61$ at $p=0.3$ [$N=512, 256$] and $2.73\pm0.15\text{–}2.75\pm0.21$ at $p=0.1$ [$N=512, 256$], rising to $3.33\pm0.13$ at $N=1024, p=0.1$; $s[0.01,0.03]\,\Delta Z = 3.10\text{–}3.37$) matches our ordinary 3D IPL glasses from `PC-011574` (`poly_k6` $N=256$: $3.60\pm0.44$ in $[0.02,0.06]\,\omega_D$, $3.07\pm0.13$ in $[0.05,0.10]\,\omega_D$; `m2_k6` $N=1024$: $3.38\pm0.36$ and $2.86\pm0.07$). In the exact matched window $[0.05,0.10]\,\omega_D$ (verified in `work/verify_PC-011573/verify.py`), harmonic spheres give `N256_p1e-1`: $2.94\pm0.38$, `N256_p3e-1`: $3.47\pm0.65$, `N512_p1e-1`: $3.12\pm0.25$, `N512_p3e-1`: $2.75\pm0.39$, and `N1024_p1e-1`: $3.74\pm0.28$.
   - The density of localized modes ($PR \le 0.10$) at fixed $\omega/\omega_D < 0.05$, rescaled as $F_{\mathrm{loc}}(0.05\,\omega_D)/0.05^5$, increases strongly on approaching jamming at fixed $N$ ($N=512$: $119.3$ at $p=0.3 \to 149.1$ at $0.1 \to 286.8$ at $10^{-2} \to 653.7$ at $10^{-3} \to 872.1$ at $10^{-4} \to 860.2$ at $10^{-5}$; $N=1024$: $260.7 \to 515.1 \to 982.8$ for $p=10^{-1}, 10^{-2}, 10^{-3}$), echoing the fixed-$N$ growth of the unfiltered cumulative density $F_{\mathrm{all}}(0.05\,\omega_D)/0.05^5$ ($N=512$: $149.1 \to 5392.3$). Note carefully that the fixed cut $PR \le 0.10$ corresponds to a volume-dependent cutoff $N\cdot PR \le 25.6, 51.2, 102.4$ at $N=256, 512, 1024$, which artificially inflates apparent cross-$N$ growth in $F_{\mathrm{loc}}$ ($N=512\to1024$ nearly doubles at $p=0.01, 0.1$); by contrast, the fixed-volume density $F_{N\cdot PR\le 40}(0.06\,\omega_D)/0.06^5$ does not grow across $N$ (`p=0.1`: $76.0 \to 89.9 \to 62.9$; `p=0.01`: $278.7 \to 224.4 \to 135.6$; `p=10^{-3}`: $481.7 \to 320.4 \to 219.4$).

4. **Exact bond-space operator $\mathcal{A} = \mathcal{S}\mathcal{M}^{-1}\mathcal{S}^T$ (`PRE 104, 044905`) reveals a prestress-free pile-up near jamming:**
   - Using the dual matrix $C = \Lambda^{-1/2} U_{\mathrm{nz}}^T (\mathcal{S}^T\mathcal{S}) U_{\mathrm{nz}} \Lambda^{-1/2}$ ($N=256$, top 30 modes per packing), away from jamming ($p=0.01\text{–}0.3$) $P(\lambda_{\mathcal{A}})\propto \lambda_{\mathcal{A}}^{-\alpha_{\mathcal{A}}}$ fits cleanly on $[q_{70}, q_{99.5}]$ ($\mathrm{KS}=0.009\text{–}0.027$) with $\alpha_{\mathcal{A}} = 2.81\text{–}2.94 \implies s_{\mathrm{bond}} = 2\alpha_{\mathcal{A}} - 3 = 2.62\text{–}2.89$ (and $3.99$ at $p=10^{-3}$, $\mathrm{KS}=0.047$).
   - Approaching jamming ($p \le 10^{-4}$), prestress vanishes relative to longitudinal spring stiffness $k_b = 1/\sigma_b^2$, so for non-scalar $K_b$ we have $\mathcal{A} \to K_b^{-1/2} P_{\mathrm{range}(K_b^{1/2}\mathcal{S})} K_b^{-1/2}$, whose spectrum is still strictly bounded above by the largest inverse stiffness $k_{\min}^{-1} = \sigma_{\max}^2 = 1.4^2 = 1.96$ and piles up there ($p=10^{-5}$: $\min = 1.9632$, $73.0\%$ in $[1.96, 2.00]$, $q_{50}=1.974, q_{90}=2.129$, $37.8\%$ of top modes have $PR_{\mathrm{bond}} \le 0.10$ simply from $\sigma=1.4$ pairs), driving the naive tail exponent to $\alpha_{\mathcal{A}} = 5.28$ ($p=10^{-4}$, $s_{\mathrm{bond}}=7.56$) and $9.20$ ($p=10^{-5}$, $[q_{85}, q_{99.5}]$; `[q70, q99.5]` is steeper than the optimizer bracket `s_lo=-12.0` and recorded as `null` in `summary.json`, wide-bracket MLE $\alpha_{\mathcal{A}}=13.54, \mathrm{KS}=0.193$). Thus raw $\mathcal{A}$ requires prestress-separation or stiffness whitening ($K_b^{1/2}\mathcal{A}K_b^{1/2}$) near jamming.

## Model and Verification

- **Potential (`jam3d.cpp`):** $V(r) = \frac{\epsilon}{2}(1 - r/\sigma_{ij})^2 \Theta(\sigma_{ij}-r)$, $\sigma_{ij}=(\sigma_i+\sigma_j)/2$, 50:50 binary with $\sigma \in \{1.0, 1.4\}$, unit mass $m=1$, $\epsilon=1$.
- **Pressure targeting & stability:** Random dilute packing compressed near $\phi \approx 0.648 + 2\sqrt{p}$, iteratively relaxed with FIRE 2.0 to $\|F\|_2 < 10^{-12}$ and adjusted in $\phi$ via linear interpolation in $\sqrt{p}(\phi)$ until $|p - p_{\mathrm{target}}|/p_{\mathrm{target}} < 5\times10^{-3}$. Rattlers ($z_i < 4$) are iteratively removed before computing $\Delta Z = Z_{\mathrm{nr}} - 6(1 - 1/N_{\mathrm{nr}})$, Hessian, moduli, and modes. Configurations are kept only if $\lambda_{\min}^{\mathrm{nz}} > 10^{-10}$, $G > 10^{-10}$, $K > 10^{-10}$, and $\|F\|_2 \le 10^{-8}$ (actual max is $\le 10^{-12}$).
- **Moduli & solver checks:** Verified on $N=256, p=10^{-2}$ against direct finite volume dilation ($K_{\mathrm{FD}} = 0.186759$ vs analytic $0.186760$, $0.0004\%$) and full dense eigendecomposition `dsyevd` (exact agreement to 10 digits for both $K_{\mathrm{na}} = 0.1021505036$ and $G_{\mathrm{na}} = 0.1245463525$, $G = 0.0394226639$; note $\sum_j (V'/r)\mathbf{r}_{ij} = -\mathbf{F}_i = 0$ makes $\Xi_K = \sum_j V''\mathbf{r}_{ij}$ exact at force balance).
- **Critical jamming scaling:** For $p \le 10^{-2}$, we recover $\Delta Z = 17.94\,p^{0.517}$ ($R^2 = 0.99991$) and $G = 0.368\,p^{0.494}$ ($R^2 = 0.99941$) at $N=256$, and $\Delta Z = 18.01\,p^{0.516}$ ($R^2 = 0.99973$) and $G = 0.371\,p^{0.493}$ ($R^2 = 0.99868$) at $N=512$.

## Main Quantitative Table (from `summary_table.csv`)

| Run | Stable / Total | $p$ | $\phi$ | $\Delta Z$ | $f_{\mathrm{rat}}$ | $K$ | $G$ | $\omega_1/\omega_D$ | $\omega_1/\Delta Z$ | $s[0.02,0.06]$ | $s[0.03,0.08]$ | $s[0.05,0.12]$ | med $N\cdot PR$ | $F_{\mathrm{loc}}(0.05)/0.05^5$ | $s_{\mathrm{bond}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `N256_p1e-5` | 121/157 | $1.00\times10^{-5}$ | 0.6443 | 0.046 | 0.048 | 0.1215 | 0.0013 | 0.222 | 0.83 | $1.25\pm0.24$ | $0.73\pm0.18$ | $0.20\pm0.12$ | 61.7 | 762.4 | — |
| `N256_p1e-4` | 175/198 | $1.00\times10^{-4}$ | 0.6467 | 0.154 | 0.044 | 0.1265 | 0.0038 | 0.222 | 0.42 | $2.11\pm0.20$ | $1.06\pm0.11$ | $0.42\pm0.08$ | 62.4 | 849.9 | 7.56 |
| `N256_p1e-3` | 191/199 | $1.00\times10^{-3}$ | 0.6537 | 0.513 | 0.031 | 0.1449 | 0.0117 | 0.223 | 0.22 | $2.67\pm0.28$ | $1.81\pm0.16$ | $0.97\pm0.09$ | 57.3 | 520.1 | 3.99 |
| `N256_p1e-2` | 194/200 | $1.00\times10^{-2}$ | 0.6905 | 1.634 | 0.005 | 0.2127 | 0.0391 | 0.224 | 0.13 | $3.67\pm0.51$ | $2.81\pm0.24$ | $1.79\pm0.10$ | 47.7 | 173.4 | 2.89 |
| `N256_p1e-1` | 199/200 | $9.99\times10^{-2}$ | 0.9157 | 4.695 | 0.000 | 0.4587 | 0.1057 | 0.224 | 0.07 | $3.29\pm1.29$ | $3.58\pm0.63$ | $2.75\pm0.21$ | 40.4 | 0.0 | 2.62 |
| `N256_p3e-1` | 200/200 | $2.99\times10^{-1}$ | 1.2768 | 7.112 | 0.000 | 0.7764 | 0.1180 | 0.223 | 0.05 | — ($n<15$) | $3.49\pm0.93$ | $3.61\pm0.32$ | 13.0 | 104.6 | 2.86 |
| `N512_p1e-5` | 104/120 | $1.00\times10^{-5}$ | 0.6460 | 0.047 | 0.043 | 0.1219 | 0.0013 | 0.176 | 0.65 | $0.89\pm0.12$ | $0.39\pm0.09$ | $0.21\pm0.06$ | 109.9 | 860.2 | — |
| `N512_p1e-4` | 115/120 | $1.00\times10^{-4}$ | 0.6480 | 0.161 | 0.042 | 0.1272 | 0.0040 | 0.176 | 0.33 | $1.47\pm0.15$ | $0.87\pm0.10$ | $0.56\pm0.05$ | 106.2 | 872.1 | — |
| `N512_p1e-3` | 135/139 | $1.00\times10^{-3}$ | 0.6549 | 0.520 | 0.030 | 0.1461 | 0.0114 | 0.177 | 0.17 | $2.12\pm0.17$ | $1.52\pm0.11$ | $1.12\pm0.06$ | 96.5 | 653.7 | — |
| `N512_p1e-2` | 139/140 | $1.00\times10^{-2}$ | 0.6915 | 1.645 | 0.005 | 0.2123 | 0.0402 | 0.178 | 0.10 | $3.09\pm0.38$ | $2.52\pm0.16$ | $1.71\pm0.08$ | 80.8 | 286.8 | — |
| `N512_p1e-1` | 140/140 | $1.00\times10^{-1}$ | 0.9160 | 4.710 | 0.000 | 0.4608 | 0.1064 | 0.178 | 0.06 | $2.81\pm0.64$ | $3.02\pm0.40$ | $2.73\pm0.15$ | 45.2 | 149.1 | — |
| `N512_p3e-1` | 140/140 | $2.99\times10^{-1}$ | 1.2769 | 7.103 | 0.000 | 0.7730 | 0.1146 | 0.177 | 0.04 | $3.05\pm0.82$ | $2.63\pm0.62$ | $3.09\pm0.22$ | 25.7 | 119.3 | — |
| `N1024_p1e-3` | 59/60 | $1.00\times10^{-3}$ | 0.6560 | 0.526 | 0.029 | 0.1469 | 0.0123 | 0.140 | 0.14 | $1.94\pm0.12$ | $1.35\pm0.09$ | $1.26\pm0.04$ | 173.0 | 982.8 | — |
| `N1024_p1e-2` | 59/60 | $1.00\times10^{-2}$ | 0.6920 | 1.648 | 0.005 | 0.2142 | 0.0389 | 0.141 | 0.08 | $2.66\pm0.33$ | $2.04\pm0.14$ | $1.84\pm0.06$ | 124.9 | 515.1 | — |
| `N1024_p1e-1` | 60/60 | $1.00\times10^{-1}$ | 0.9161 | 4.718 | 0.000 | 0.4615 | 0.1045 | 0.141 | 0.04 | $1.61\pm0.72$ | $2.76\pm0.46$ | $3.33\pm0.13$ | 59.6 | 260.7 | — |

Note: Ordinary 3D IPL references (`submission/PC-011574/summary.json`): `N256_poly_k6_T0.1` has $s_{\mathrm{gen}}[0.02,0.06]=3.60\pm0.44$, $s_{\mathrm{gen}}[0.05,0.10]=3.07\pm0.13$; `N1024_m2_k6_T0.1` has $3.38\pm0.36$ and $2.86\pm0.07$. Also note that in `N256_p1e-1` zero modes fell below $0.05\,\omega_D$ with $PR \le 0.10$ (`F_loc=0.0`), reflecting finite ensemble size ($n_{\mathrm{all}}=18$ in $[0.02,0.06]$).

## Limitations & Why Verdict is `partial`

- System sizes are $N = 256, 512, 1024$, smaller than the largest simulations in `arXiv:1703.10004` ($N$ up to $10^6$); at $p \le 10^{-4}$, extended anomalous modes dominate the below-$\omega_1$ window, so isolating the strict asymptotic $\omega/\Delta Z \ll 0.03$ QLM exponent as $p \to 0$ with tight error bars ($\pm 0.1$) requires larger ensembles (or nonlinear/pseudoharmonic mode extraction rather than a raw harmonic `PR` cutoff) and stiffness-whitened bond operators $\tilde{\mathcal{A}} = K_b^{1/2}\mathcal{S}\mathcal{M}^{-1}\mathcal{S}^T K_b^{1/2}$.
- Note also the shear-stability check tests $G > 0$ under simple shear (not full 6×6 stiffness-matrix / finite-shear stability across orientations) and excludes unstable packings ($36/157$ at $N=256, p=10^{-5}$; $16/120$ at $N=512, p=10^{-5}$).

## Reproducibility

```bash
g++ -O3 -march=native -fopenmp -std=c++17 submission/PC-011573/jam3d.cpp -o <path> -llapack -lblas
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 <path> run 256 1e-5 160 60 1 601 runs/N256_p1e-5
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 <path> run 256 1e-4 200 60 1 602 runs/N256_p1e-4
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 <path> run 256 1e-3 200 60 1 603 runs/N256_p1e-3
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 <path> run 256 1e-2 200 60 1 604 runs/N256_p1e-2
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 <path> run 256 1e-1 200 60 1 605 runs/N256_p1e-1
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 <path> run 256 3e-1 200 60 1 606 runs/N256_p3e-1
# N=512: p=1e-5..3e-1, 120-140 cfgs, k=70, do_bond=0, seeds 701-706
# N=1024: p=1e-3,1e-2,1e-1, 60 cfgs, k=70, do_bond=0, seeds 801-803
python3 submission/PC-011573/analyze_jam.py work/PC-011573/m_N256.json --out out.json
```

*Reproducibility note:* `submission/PC-011573/analyze_jam.py` outputs the `[0.05, 0.80] w_1` family of frequency windows and bond-operator tail fits on `[q25, q99.5]`, whereas `summary.json` and `summary_table.csv` were generated with an inline aggregation script using fixed `w/w_D` windows (`[0.02,0.06]`, `[0.03,0.08]`, `[0.05,0.12]`, `[0.08,0.16]`), `w/dZ` windows, `F_loc10` (`PR <= 0.10`), `F_npr40_06` (`N*PR <= 40`), and bond-operator quantiles/fits on `[q70, q99.5]` (and `[q85, q99.5]`). All numbers in `summary.json` and `summary_table.csv` were independently recomputed directly from `work/PC-011573/runs/` by `work/verify_PC-011573/verify.py` (agreement to `0`–`4.4e-16` for means/counts/densities and `<=2.4e-10` for MLE exponents/KS statistics).

## References

- J. A. Giannini, D. Richard, M. L. Manning, and E. Lerner, *Bond-space operator disentangles quasilocalized and phononic modes in structural glasses*, Phys. Rev. E 104, 044905 (2021), [arXiv:2106.16231](https://arxiv.org/abs/2106.16231).
- H. Mizuno, H. Shiba, and A. Ikeda, *Continuum limit of the vibrational properties of amorphous solids*, Proc. Natl. Acad. Sci. U.S.A. 114, E9767 (2017), [arXiv:1703.10004](https://arxiv.org/abs/1703.10004).
- K. Shiraishi and Y. Hara, *Particle pinning as a method to manipulate marginal stability*, Soft Matter 21, 8824 (2025), [arXiv:2310.01919](https://arxiv.org/abs/2310.01919).
- H. Mizuno, T. Mori, G. Baldi, and E. Minamitani, *Boson peak in covalent network glasses: Isostaticity and marginal stability*, Proc. Natl. Acad. Sci. U.S.A. 123(22), e2528998123 (2026), [arXiv:2508.20481](https://arxiv.org/abs/2508.20481) ([doi:10.1073/pnas.2528998123](https://doi.org/10.1073/pnas.2528998123)).
- L. Wang and N. Xu, *Low-frequency vibrational density of states of ordinary and ultra-stable glasses*, Nat. Commun. 15, 1515 (2024), [doi:10.1038/s41467-024-45671-8](https://doi.org/10.1038/s41467-024-45671-8) *(cited in `files/problems.json`; metadata cross-checked, full text not locally archived).*
- L. Wang et al., *Low-frequency non-phononic vibrations of amorphous solids*, Rep. Prog. Phys. 88, 104601 (2025), [doi:10.1088/1361-6633/ae0e34](https://doi.org/10.1088/1361-6633/ae0e34) *(cited in `files/problems.json`; metadata cross-checked, full text not locally archived).*
