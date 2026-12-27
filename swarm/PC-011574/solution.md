# PC-011574 · Cutoff smoothness and the low-frequency glass exponent

## What the fits establish

**Partial result.** For the three tapers simulated at both sizes, the filtered density slope falls when the fit moves from 0.02–0.06 to 0.03–0.08 in Debye units. For the infinitely smooth taper the corrected estimate falls from $3.702\pm0.180$ to $3.103\pm0.090$. On the first interval the nominal likelihood-ratio test disfavors $s=3$ ($p=8.70\times10^{-5}$) and is compatible with $s=4$ ($p=0.114$). On the second interval the ordering reverses ($p=0.303$ and $8.75\times10^{-18}$, respectively). We withdraw the claim that $s=3$ is rejected throughout the region below the first acoustic frequency.

The main comparison covers $m=2,3,\infty$ at $T_p=0.10$, $\rho=1$ and $N=256,1024$. Let $u=\omega/\omega_D$. On the **original** scale, the pooled, filtered $m=\infty$ estimate was 3.6995 on $[0.02,0.06]$ and falls to 3.2957 on $[0.02,0.07]$ and 3.1226 on $[0.03,0.08]$. On the last interval the nominal likelihood-ratio probability is 0.224 for $s=3$ and $7.22\times10^{-17}$ for $s=4$. The corrected Debye scale changes window membership. Tables 1–2 use that correction, and Table 3 reconstructs the submitted comparison.

**Window choice.** Treat 0.02–0.06 as an exploratory, retrospective choice. The submitted script labeled the windows relative to $\omega_0$ as primary and listed 0.02–0.07, 0.03–0.08 and 0.04–0.10 on the Debye scale. The shorter 0.02–0.06 interval appeared in the additional `window_summary` and pooled outputs and was highlighted in the issue. The record does not document a selection rule fixed before inspecting the spectra. A practical reason to retain it for comparison is the tradeoff between low frequencies and counts. At the original normalization, raising the upper edge from 0.05 to 0.06 at fixed lower edge 0.02 gives 445 instead of 186 filtered modes for $m=2$, 522 instead of 211 for $m=3$ and 748 instead of 320 for $m=\infty$. Neither endpoint follows from an acoustic boundary or a demonstrated scaling plateau. All seven doubly truncated Debye windows in the submitted stable-run fits are shown below.

![Filtered exponents for three tapers across overlapping windows. Shading identifies the posted window and the two requested comparisons.](windows.png)

The circles show fitted **density** exponents on the corrected scale with 95% parent-bootstrap intervals. The diamonds use the original scale. The dashed lines mark $s=3,4$. The shaded rows highlight the three comparisons above. These windows share many modes.

## Model and preparation

We use the tapered repulsive spheres of [Mocanu et al., Sec. II](https://arxiv.org/html/2609.12665v2), with the additional finite $m$ values in the submission. Mass and energy units are one. The cube is periodic, $V=N/\rho$, $L=V^{1/3}$. Diameters are the $N$ equally spaced quantiles including the endpoints of $P(\sigma)\propto\sigma^{-3}$ on $[0.73,1.62]$. With $\sigma_{ij}=(\sigma_i+\sigma_j)(1-0.2|\sigma_i-\sigma_j|)/2$, $r_c=1.25\sigma_{ij}$ and $x=r/r_c$, the potential inside the cutoff is

$$
V_m=1.25^{-12}(x^{-12}-1)\tanh(\kappa T_m(x)),\qquad
T_m(x)=\begin{cases}
(1-x^2)^m & m=2,3,4,6,\\
\exp[x/(2(x-1))] & m=\infty.
\end{cases}
$$

It vanishes outside. For finite $m$ the extra zero of $x^{-12}-1$ gives order $m+1$ at the cutoff. The code sets the exponentially small term to zero for $1-x\leq 0.0007$. The respective $\kappa$ values are 6, 20, 65, 1000 and 6. The separate polynomial control uses $1.25^{-12}(x^{-12}-28+48x^2-21x^4)$ inside the cutoff. It is excluded from the $m=2$ pool. Matching the preparation protocol leaves differences in the interaction profile, elastic response and coordination.

After a short overlap-removal stage and 500 hot sweeps, each parent evolves by Metropolis moves including diameter swaps with probability 0.2. The main runs use 32 independently seeded chains at $N=256$ (4,500 equilibration sweeps, 48 quenches each) and 16 at $N=1024$ (3,000 sweeps, 16 quenches each). In these runs the first quench follows the equilibration sweeps and subsequent snapshots are separated by 25 sweeps. Minimization acts on a copy. `manifest.json` gives the other runs and seeds. “Stable” labels the lower-temperature protocol. The finite runs do not establish full liquid equilibration or equal distance from marginal stability for different potentials.

L-BFGS is followed by damped Newton refinement. The nominal force-norm target is $10^{-12}$ and the acceptance cutoff is $10^{-9}$, with a negative-eigenvalue flag below $-10^{-9}$. Three $m=\infty$, $N=256$, $T_p=0.10$, $\rho=1$ trials failed the force cut. A dense check (`data/rejected_dense.csv`) finds negative curvature in all three. A negative eigenvalue can precede the translations in sorted order. For instance, for parent 14, quench 16, the first eigenvalue is $-1.0311\times10^{-7}$ and the fourth is about $4.9\times10^{-14}$. The original dense test skipped the first three values. We now check for negatives before skipping translations. These three trials were already excluded. Across all 12 runs, 11,261 of 11,264 trials are retained, with maximum force norm $2.75\times10^{-12}$. This diagnostic on unconverged trials does not classify them as stationary points.

## Table 1. Corrected elastic response

The displacement coupling $\Xi_K$ in `glass3d.cpp` is with respect to **linear** dilation. A fractional volume change is three times the linear strain to first order. The nonaffine contribution is quadratic in the coupling, so

$$
K_B=\frac{1}{9V}\sum_{i<j}(r^2 V''-2rV'),\qquad
K=K_B-\frac{\Xi_K^\mathsf{T}H^+\Xi_K}{9V}
=K_B-\frac{K_B-K_{\rm old}}{9}.
$$

$H^+$ is the inverse Hessian on the subspace orthogonal to translations. The earlier tables used $V$ in the denominator of the relaxation term. The posted C++ file already contained the factor of nine, so the tabulated data needed to be regenerated. We use the corrected per-structure $K$ and check the linear identity against the archived means. The shear modulus $G$ and pressure $p$ are unchanged by this correction. The tabulated pressure ratio is $\bar p/\bar K$, with equal weight per retained structure. $Z$ is the mean number of interacting neighbors. The table uses simulation units.

<!-- moduli -->
| Taper | N | Tₚ | ρ | Kept | p | K (Born) | K | G | p/K | Z | ωᴅ | ω₀/ωᴅ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| poly | 256 | 0.10 | 1.0 | 1024 | 2.399 | 19.554 | 19.311 | 3.810 | 0.12424 | 10.65 | 8.6219 | 0.2240 |
| 2 | 256 | 0.10 | 1.0 | 1536 | 2.248 | 19.847 | 19.628 | 3.818 | 0.11455 | 10.61 | 8.6315 | 0.2240 |
| 3 | 256 | 0.10 | 1.0 | 1536 | 2.032 | 22.148 | 21.898 | 4.077 | 0.09281 | 10.49 | 8.9242 | 0.2239 |
| 4 | 256 | 0.10 | 1.0 | 1024 | 1.782 | 23.224 | 22.999 | 3.924 | 0.07748 | 10.39 | 8.7636 | 0.2237 |
| 6 | 256 | 0.10 | 1.0 | 1024 | 1.707 | 29.787 | 29.555 | 4.671 | 0.05777 | 10.36 | 9.5680 | 0.2235 |
| ∞ | 256 | 0.10 | 1.0 | 1533 | 1.697 | 22.136 | 21.517 | 3.855 | 0.07887 | 10.33 | 8.6819 | 0.2238 |
| 2 | 1024 | 0.10 | 1.0 | 256 | 2.265 | 19.957 | 19.733 | 3.740 | 0.11480 | 10.58 | 8.5457 | 0.1411 |
| 3 | 1024 | 0.10 | 1.0 | 256 | 2.052 | 22.319 | 22.070 | 4.015 | 0.09297 | 10.46 | 8.8588 | 0.1410 |
| ∞ | 1024 | 0.10 | 1.0 | 256 | 1.708 | 22.249 | 21.630 | 3.848 | 0.07894 | 10.30 | 8.6744 | 0.1410 |
| 2 | 256 | 1.00 | 1.0 | 1024 | 2.616 | 22.109 | 21.848 | 3.478 | 0.11972 | 10.42 | 8.2565 | 0.2235 |
| ∞ | 256 | 1.00 | 1.0 | 1024 | 2.169 | 25.908 | 25.121 | 3.956 | 0.08633 | 10.12 | 8.8060 | 0.2235 |
| ∞ | 256 | 0.10 | 1.3 | 768 | 15.996 | 106.467 | 104.873 | 27.679 | 0.15253 | 12.07 | 22.1555 | 0.2249 |
<!-- /moduli -->

At $N=1024$, $T_p=0.10$, $\rho=1$, the corrected ratios for $m=2,3,\infty$ are **0.11480, 0.09297, 0.07894**. The apparent equality of the last two at the precision of the old table disappears. At $N=256$ the respective ratios are 0.11455, 0.09281 and 0.07887. In particular, changing the taper at fixed density and parent temperature need not hold $p/K$ fixed.

**Independent pressure check.** At $N=256$ take parent 0, quench 0 for $m=2,3,\infty$ and for the compressed $m=\infty$ control. Scale the box and positions isotropically to $V(1\pm h)$ and minimize anew at each volume. Compare $[p(V(1-h))-p(V(1+h))]/(2h)$ with the corrected Hessian modulus at $V$. Halving $h$ from $10^{-4}$ to $5\times 10^{-5}$ to $2.5\times 10^{-5}$ reduces the maximum relative discrepancy over the four tests from $1.32\times10^{-7}$ to $3.31\times10^{-8}$ to $8.27\times10^{-9}$. For instance the $m=3$ structure gives $K=21.9980245$, compared with $19.8799096$ before the correction and $21.9980247$ from the finest pressure step (`bulk_check.csv`). These are individual minima, distinct from the means in Table 1.

For each run, using mean moduli, $c_T^2=G/\rho$, $c_L^2=(K+4G/3)/\rho$, $3/c_D^3=2/c_T^3+1/c_L^3$ and $\omega_D=(6\pi^2\rho)^{1/3}c_D$. The box scale $\omega_0=2\pi c_T/L$ is an elastic estimate. For the six main runs $\omega_0/\omega_D$ is about 0.141 at $N=1024$ and 0.224 at $N=256$. Thus **every** interval in Tables 2 and 3 is sub-acoustic by this criterion, including those compatible with $s=3$ for the exponential taper. The criterion aims to reduce acoustic contamination. It does not certify that a mode is nonphononic or that a power law has set in. Changing $K$ leaves the raw eigenfrequencies unchanged. It changes both $\omega_D$ and the **raw** endpoints $a\omega_D,b\omega_D$. We recompute membership and refit throughout.

## Table 2. Pooled fits on the corrected scale

For normalized eigenvectors with particle weights $w_i=|\mathbf e_i|^2$, $PR=1/(N\sum_i w_i^2)$. Retain $N\,PR>2$ after excluding the three translations. The cut is a proxy for concentration on one or two particles. There are no threshold ties in the stored rows. We divide each frequency by its own ensemble's $\omega_D$ and concatenate the modes for the same taper at the two sizes. “All” uses both sides of the participation cut. Counts and tests refer to the filtered sample.

For $a\leq u\leq b$, the conditional model has density $u^s/Z(s)$ with $Z=(b^{s+1}-a^{s+1})/(s+1)$, using its continuous limit at $s=-1$. The log likelihood is $s\sum_i\log u_i-n\log Z$. For $R=\log(b/a)$ and $q=1+s$, its score equation is

$$
\overline{\log(u/b)}=\frac{R}{\exp(qR)-1}-\frac{1}{q}.
$$

The right side increases with $s$ because its derivative is the variance of $\log u$. Pooling therefore adds log sums and counts, or equivalently weights the individual mean logs by mode count. Directly averaging the exponents would only be approximate. This is a common-slope fit conditional on interval membership. It does not impose equal mode abundances at both sizes.

<!-- pooled -->
| Window | m | Modes (256 + 1024) | All | Filtered ± SE | 95% CI | p (3 + 2/m) | p (4) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.020–0.050 | 2 | 95 + 92 = 187 | 3.472 | 3.524 ± 0.367 | [2.85, 4.28] | 0.231 | 0.231 |
| 0.020–0.050 | 3 | 115 + 97 = 212 | 4.223 | 4.243 ± 0.369 | [3.55, 5.01] | 0.141 | 0.54 |
| 0.020–0.050 | ∞ | 176 + 153 = 329 | 2.838 | 4.030 ± 0.303 | [3.49, 4.66] | 5.93e-4 | 0.924 |
| 0.015–0.055 | 2 | 155 + 138 = 293 | 3.526 | 3.555 ± 0.282 | [3.04, 4.13] | 0.121 | 0.121 |
| 0.015–0.055 | 3 | 197 + 165 = 362 | 4.163 | 4.193 ± 0.260 | [3.71, 4.73] | 0.0532 | 0.487 |
| 0.015–0.055 | ∞ | 275 + 238 = 513 | 2.703 | 3.758 ± 0.202 | [3.39, 4.17] | 2.93e-4 | 0.276 |
| 0.020–0.060 | 2 | 237 + 214 = 451 | 3.660 | 3.697 ± 0.252 | [3.24, 4.23] | 0.215 | 0.215 |
| 0.020–0.060 | 3 | 284 + 241 = 525 | 3.919 | 3.946 ± 0.222 | [3.53, 4.40] | 0.221 | 0.816 |
| 0.020–0.060 | ∞ | 415 + 345 = 760 | 2.903 | 3.702 ± 0.180 | [3.37, 4.07] | 8.70e-5 | 0.114 |
| 0.020–0.070 | 2 | 448 + 404 = 852 | 3.358 | 3.368 ± 0.145 | [3.10, 3.67] | 1.39e-4 | 1.39e-4 |
| 0.020–0.070 | 3 | 540 + 472 = 1012 | 3.557 | 3.553 ± 0.125 | [3.31, 3.81] | 0.455 | 0.00401 |
| 0.020–0.070 | ∞ | 776 + 624 = 1400 | 2.765 | 3.290 ± 0.098 | [3.11, 3.49] | 0.0166 | 3.15e-8 |
| 0.030–0.080 | 2 | 801 + 702 = 1503 | 3.270 | 3.293 ± 0.115 | [3.08, 3.53] | 1.26e-7 | 1.26e-7 |
| 0.030–0.080 | 3 | 975 + 827 = 1802 | 3.402 | 3.405 ± 0.105 | [3.20, 3.61] | 0.0317 | 1.44e-6 |
| 0.030–0.080 | ∞ | 1342 + 1041 = 2383 | 2.812 | 3.103 ± 0.090 | [2.93, 3.28] | 0.303 | 8.75e-18 |
| 0.040–0.100 | 2 | 2023 + 1661 = 3684 | 3.038 | 3.044 ± 0.070 | [2.91, 3.19] | 1.22e-28 | 1.22e-28 |
| 0.040–0.100 | 3 | 2408 + 1997 = 4405 | 2.983 | 2.996 ± 0.064 | [2.87, 3.12] | 4.63e-18 | 1.69e-37 |
| 0.040–0.100 | ∞ | 3006 + 2302 = 5308 | 2.458 | 2.599 ± 0.053 | [2.50, 2.70] | 1.84e-9 | 4.97e-91 |
| 0.050–0.100 | 2 | 1955 + 1607 = 3562 | 2.953 | 2.962 ± 0.086 | [2.80, 3.13] | 2.58e-24 | 2.58e-24 |
| 0.050–0.100 | 3 | 2329 + 1927 = 4256 | 2.889 | 2.903 ± 0.057 | [2.79, 3.02] | 1.22e-16 | 4.29e-32 |
| 0.050–0.100 | ∞ | 2879 + 2199 = 5078 | 2.400 | 2.520 ± 0.059 | [2.40, 2.64] | 3.64e-9 | 2.21e-70 |
<!-- /pooled -->

For $m=\infty$ on 0.02–0.06, 12 filtered frequencies enter the interval and none leave when $K$ is corrected. This gives 760 modes from 1,789 retained structures. The likelihood-ratio statistics against 3 and 4 are 15.400 and 2.504. The two-sided Kolmogorov–Smirnov distance from the fitted law is 0.0297. On 0.02–0.07 there are 1,400 modes and the fit lies between 3 and 4, with nominal $p=0.0166$ against 3 and $3.15\times10^{-8}$ against 4. The higher 0.04–0.10 and 0.05–0.10 intervals give estimates **below** three for this taper. Thus the change in conclusion across windows survives the change in normalization.

For $m=2$ and $3$, 0.02–0.06 is compatible with four and with the respective $3+2/m$ values at the nominal 5% level. On 0.03–0.08 the estimates are below both predictions for each of these tapers. For $m=2$ the two predictions are identical, so this shift cannot distinguish them.

The test columns compare the fitted slope with $3+2/m$ and 4. The reference is $\chi^2_1$ for $2[\ell(\hat s)-\ell(s_0)]$. The resulting **nominal** p-values assume independent modes, a fixed interval and an exact truncated power law. Quenches and modes within a chain can be correlated. There is no multiplicity or interval-selection correction. These numbers describe local likelihood contrasts and are unsuitable for a global test of either asymptotic theory.

Errors and percentile intervals use 4,096 parent bootstrap draws. We omit draws with fewer than 20 modes and record the usable count for each fit. We draw 32 chains with replacement at size 256 and 16 at size 1024, independently within each stratum, keeping all their quenches and allowing zero in-window counts. Identical numeric parent IDs at different sizes are separate chains. The tabulated errors condition on each run's frequency normalization. `pooled_fits.csv` also gives intervals recomputing $\omega_D$ and reselecting modes on every draw. Common bootstrap draws across intervals allow a paired comparison of windows (`window_change` in `summary.json`). The intervals measure sampling variation under this protocol. They omit bias from finite size, equilibration, mode classification and model choice.

**Comparison of overlapping windows.** Taking the 0.03–0.08 slope minus the 0.02–0.06 slope gives $-0.404$ for $m=2$ (paired 95% interval $[-0.89,0.05]$), $-0.541$ for $m=3$ ($[-0.97,-0.13]$) and $-0.599$ for $m=\infty$ ($[-0.92,-0.29]$). All three point estimates suggest a common rollover. The $m=2$ interval includes zero and the shifts need not have the same origin or magnitude. Allowing the Debye scales to fluctuate gives intervals for $m=\infty$ of $[3.36,4.04]$ on 0.02–0.06 and $[2.93,3.29]$ on 0.03–0.08.

## Table 3. Audit on the original Debye scale

These are filtered pooled slopes with counts in parentheses. The p-value columns refer to the exponential taper. The archived run means determine the historical Debye scales. `archive.py` reconstructs the pooled likelihood from the per-size slopes and counts on shared windows, using the score equation above. `analyze.py` independently fits the regenerated rows at the archived scale, including the 0.015–0.055 interval that was stored only as a pooled fit.

<!-- original -->
| Window | m = 2 | m = 3 | m = ∞ | p (3), ∞ | p (4), ∞ |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 0.020–0.050 | 3.5246 (186) | 4.2512 (211) | 3.9626 (320) | 0.00146 | 0.906 |
| 0.015–0.055 | 3.5471 (291) | 4.1336 (356) | 3.7562 (505) | 3.37e-4 | 0.276 |
| 0.020–0.060 | 3.6549 (445) | 3.9452 (522) | 3.6995 (748) | 1.05e-4 | 0.113 |
| 0.020–0.070 | 3.3756 (849) | 3.5487 (1006) | 3.2957 (1382) | 0.0154 | 4.95e-8 |
| 0.030–0.080 | 3.3072 (1499) | 3.4250 (1799) | 3.1226 (2358) | 0.224 | 7.22e-17 |
| 0.040–0.100 | 3.0337 (3663) | 2.9977 (4389) | 2.6152 (5261) | 9.36e-9 | 4.80e-88 |
| 0.050–0.100 | 2.9528 (3541) | 2.9088 (4240) | 2.5277 (5038) | 7.48e-9 | 4.42e-69 |
<!-- /original -->

The reviewers' check is borne out. On 0.02–0.07 even the $m=2$ estimate is well below four. For $m=\infty$, the 0.02–0.07 fit is intermediate between three and four and both point nulls have small nominal probabilities. On 0.03–0.08 the same data are compatible with three and far from four. For $m=\infty$ on 0.02–0.05 the original likelihood statistic against four was 0.0141 ($p=0.906$), where the earlier table displayed 0.0 and 1.00. No union of these intervals was tested as one power-law tail.

**Reproducing the posted errors.** The submission did not include the pooled bootstrap code. One convention inferred from the outputs reproduces all 12 posted standard errors and percentile endpoints to within $2\times10^{-8}$. It samples all 48 parents together for 500 draws with seed 9 and lexicographically ordered size and parent strings (`replay.py`). On 0.02–0.06 this gives $3.6549\pm0.2597$, $3.9452\pm0.2155$ and $3.6995\pm0.1824$ for $m=2,3,\infty$. The revised resampling keeps the number of parents at each size fixed by design.

## Table 4. Size dependence

These are filtered density slopes on the corrected scale, with separate parent bootstraps at each size. For an abundance comparison, $A_{0.06}=\mathcal F_>(0.06)/0.06^5$ where $\mathcal F_>(u)$ is the count of modes passing the participation cut below $u$, divided by $3(N-1)n_{\rm kept}$ for $n_{\rm kept}$ retained structures. The fifth power is a reference normalization for a quartic density, independent of the fitting procedure.

<!-- sizes -->
| m | N | 0.02–0.06 | 0.02–0.07 | 0.03–0.08 | 0.05–0.10 | A₀.₀₆ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 256 | 3.968 ± 0.373 | 3.465 ± 0.239 | 3.356 ± 0.161 | 3.046 ± 0.146 | 262.7 |
| 2 | 1024 | 3.421 ± 0.344 | 3.264 ± 0.164 | 3.223 ± 0.169 | 2.861 ± 0.076 | 350.3 |
| 3 | 256 | 3.881 ± 0.346 | 3.476 ± 0.198 | 3.414 ± 0.163 | 2.954 ± 0.092 | 313.0 |
| 3 | 1024 | 4.024 ± 0.260 | 3.643 ± 0.142 | 3.395 ± 0.126 | 2.843 ± 0.063 | 397.8 |
| ∞ | 256 | 3.783 ± 0.213 | 3.351 ± 0.122 | 3.226 ± 0.125 | 2.505 ± 0.092 | 457.3 |
| ∞ | 1024 | 3.607 ± 0.304 | 3.217 ± 0.156 | 2.950 ± 0.127 | 2.539 ± 0.067 | 569.6 |
<!-- /sizes -->

$A_{0.06}$ rises with size for all three tapers. The ratio for $m=\infty$ relative to $m=2$ is 1.74 at $N=256$ and 1.63 at $N=1024$. This is a difference in low-mode abundance. It does not determine the exponent. The two sizes also differ in chain length and equilibration sweeps, which limits the interpretation of their differences as a size effect.

## Table 5. Participation, preparation and compression

“Removed” counts $N\,PR<2$ below $u=0.10$ and the fraction uses the full nontranslational mode denominator. This common bound is within the supplied low spectra. It replaces the older diagnostic up to $\omega_0$. Neither the denominator nor the threshold varies with a fitted slope. The final columns give filtered fits. We omit slopes for samples with fewer than 20 modes.

<!-- controls -->
| Taper | N | Tₚ | ρ | Removed | Fraction | α pair | α particle | 0.02–0.06 | 0.05–0.10 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| poly | 256 | 0.10 | 1.0 | 2 | 2.55e-06 | 0.458 | 0.012 | 3.646 ± 0.430 | 3.100 ± 0.141 |
| 2 | 256 | 0.10 | 1.0 | 7 | 5.96e-06 | 0.518 | 0.004 | 3.968 ± 0.373 | 3.046 ± 0.146 |
| 3 | 256 | 0.10 | 1.0 | 19 | 1.62e-05 | 0.636 | -0.013 | 3.881 ± 0.346 | 2.954 ± 0.092 |
| 4 | 256 | 0.10 | 1.0 | 56 | 7.15e-05 | 0.737 | 0.045 | 3.254 ± 0.331 | 2.773 ± 0.094 |
| 6 | 256 | 0.10 | 1.0 | 163 | 0.000208 | 0.826 | 0.022 | 3.307 ± 0.216 | 2.875 ± 0.126 |
| ∞ | 256 | 0.10 | 1.0 | 258 | 0.00022 | 0.816 | 0.041 | 3.783 ± 0.213 | 2.505 ± 0.092 |
| 2 | 1024 | 0.10 | 1.0 | 2 | 2.55e-06 | 0.488 | 0.025 | 3.421 ± 0.344 | 2.861 ± 0.076 |
| 3 | 1024 | 0.10 | 1.0 | 7 | 8.91e-06 | 0.600 | 0.051 | 4.024 ± 0.260 | 2.843 ± 0.063 |
| ∞ | 1024 | 0.10 | 1.0 | 126 | 0.00016 | 0.772 | 0.103 | 3.607 ± 0.304 | 2.539 ± 0.067 |
| 2 | 256 | 1.00 | 1.0 | 1 | 1.28e-06 | 0.540 | -0.035 | 3.245 ± 0.261 | 2.382 ± 0.143 |
| ∞ | 256 | 1.00 | 1.0 | 144 | 0.000184 | 0.849 | 0.076 | 3.398 ± 0.231 | 2.058 ± 0.088 |
| ∞ | 256 | 0.10 | 1.3 | 4 | 6.81e-06 | 0.834 | 0.041 | — (n=3) | 5.172 ± 0.777 |
<!-- /controls -->

**Sensitivity to the cut.** On 0.02–0.06 in the $m=\infty$ pool, the slope changes from 2.903 using all 905 modes to 3.702 after the participation cut. Using $N\,PR>6$ or $>11$ gives 3.622 and 3.598. Requiring the two largest particle weights to sum to less than 0.5 gives 3.647 (`filter_sensitivity` in `summary.json`). For each mode, identify the particle of greatest weight and find the largest radial pair stiffness incident on it. At $N=256$, $\rho=1$, $m=\infty$ and $T_p=0.10$ the median of this statistic is 1.44 among removed modes below $u=0.10$, versus 52.27 among retained modes there. This is consistent with very weak contacts on some particles. Participation alone cannot identify the microscopic origin of a mode.

The stress columns are descriptive fits of $p(x)\propto x^{-\alpha}$ on the retained first quench of each chain. For pairs, $x=|r_x r_y V'/r|/(VG)$ and the interval is $[10^{-10},10^{-7}]$. For particles, sum signed pair contributions before taking the absolute value and use $[10^{-6},10^{-4}]$. The statistics and intervals differ. A stress slope in one range cannot by itself determine a mode-density exponent in another.

**Other finite tapers.** At $N=256$ the corrected $p/K$ values for $m=4$ and 6 are 0.07748 and 0.05777. The filtered estimates on 0.02–0.06 are 3.254 and 3.307, with 95% parent intervals $[2.64,3.95]$ and $[2.92,3.76]$. Shortening the upper bound to 0.05 gives 3.896 and 3.410 with much wider intervals $[2.87,5.12]$ and $[2.68,4.27]$. Both four and the respective $3+2/m$ values fall in those wider intervals. The lack of a second size and the difference in elastic response prevent a matched extrapolation.

**High parent temperature.** At $T_p=1.00$ the filtered 0.02–0.06 estimates are 3.245 for $m=2$ and 3.398 for $m=\infty$. On 0.05–0.10 the latter estimate is $2.058\pm0.088$. This sensitivity to the interval and the lack of a separate test for marginal stability preclude an inference about a limiting $s=2$ law from these controls.

**Compression at fixed size.** For $N=256$, $T_p=0.10$ and $m=\infty$, changing $\rho$ from 1 to 1.3 increases $p/K$ from 0.07887 to 0.15253 and $Z$ from 10.33 to 12.07. The fraction removed below 0.10 falls by a factor of 32.3. The earlier factor of 45.3 used a different upper limit, $\omega_0$, with 362 and 4 excluded modes in the archived counts (`normalization_check.csv`). The corrected $A_{0.06}$ falls from 457.3 to 6.57, based on 417 and just 3 filtered modes below 0.06. This last count is too small for a meaningful low-window exponent. The pair stress estimates remain similar (0.816 and 0.834) while the low-mode counts change substantially. This comparison changes several properties together and cannot isolate an effect of pressure alone.

## What remains open

[Schirmacher et al.](https://doi.org/10.1103/96wr-b4l1) report evidence for taper dependence over finite frequency ranges. [Mocanu et al., Figs. 5–8](https://arxiv.org/html/2609.12665v2) separate low-participation modes and discuss window dependence of the cumulative spectrum. For an exact power law extending to zero, the cumulative exponent is $s+1$. Our conditional fits concern the density over nonzero intervals.

These data help quantify how the apparent exponent changes with the window and participation cut. They cannot decide between $s=3+2/m$ and universal $s=4$ in the joint low-frequency, large-system limit. Only two sizes are pooled, $m=4,6$ have only one size, and the first acoustic scale falls with increasing box length. Establishing the limiting behavior would require control of the frequency and size limits, equivalent glass stability, and separation of acoustic and few-particle modes.

## Reproduction

All 12 ensembles contribute 141,276 low-mode records. The six main runs contribute 70,620 of these across 5,373 retained structures. The maximum absolute difference between the directly averaged $K$ and $(8\bar K_B+\bar K_{\rm old})/9$ over the 12 runs is $1.46\times10^{-9}$, consistent with rounding of the structure files. The highest stored reduced frequency of every such structure exceeds 0.109 on the corrected scale. At the original scale all 36 available individual filtered counts agree with the posted summary, with maximum slope discrepancy below $2\times10^{-11}$. The two $m=3$ solver checks compare 480 frequencies and participation ratios at $N=256$ and 256 at $N=1024$. Both sets agree at the precision of the mode files.

Run `python3 analyze.py` and `python3 verify.py` with the supplied `data/`. See [README.md](README.md) for the data dictionary, archive-only calculation, solver comparisons and optional regeneration. The manifest specifies all simulation inputs. The stored rows were regenerated from the submitted code and seeds. The archive comparison tests the resulting aggregates without assuming the original per-mode files were available.

