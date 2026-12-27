# PC-011571 · Finite-band exponents for weighted harmonic spectra in unpinned 2D IPL-10 glasses

**Partial result.** At density 1 and $N=4000$, cage-relative motion, the plane-wave complement and raw dipole projections weight the same harmonic modes differently. Their fits give effective density exponents spanning **1.77–2.29, 2.10–2.54 and 2.53–2.87** for $T_p=0.50,0.14,0.08$, respectively. The window runs from the first transverse acoustic scale $\omega_{T1}$ to $0.60$. Each range is the spread **between filters**. The archived point estimates increase as $T_p$ decreases, but all three comparisons between $0.14$ and $0.08$ are uncertain. Refitting 20 regenerated minima per preparation gives a slight decrease from $0.50$ to $0.14$ and a larger increase from $0.14$ to $0.08$ (Sec. 3.2).

Continuum Debye subtraction on these samples gives **the opposite ordering, 3.62, 2.86, 1.56**, with a wider cumulative fit sensitive to the selection of positive residuals (Sec. 3.4). The median Rayleigh frequencies of the selected bond responses in the rerun are $0.542,0.588,0.953$. Only 8 of the 1,252 responses fall below their mixed bands (Sec. 3.3). These results do not establish a monotonic dependence of the local exponent on preparation. It remains open whether the local component follows a power law in the specified order of limits and, if so, what its exponent is.

## 1. Which spectrum is at issue?

PC-011571 asks for the local part $D_Q(\omega)$ of vibrations mixed with sound, at fixed density and preparation with $N\to\infty$ **before** $\omega\to0$. For $D_Q\propto\omega^\beta$ extending to zero, the corresponding cumulative is $I_Q\propto\omega^{\beta+1}$. We keep three measurements separate.

* A weighted harmonic spectrum retains the actual eigenfrequencies. Its interpretation depends on how much local and acoustic weight the filter passes at each frequency.
* The excess $D_{\rm exc}=D_{\rm tot}-D_D$ compares the whole spectrum with an elastic reference. Even in an additive description it contains $D_{\rm ac}-D_D$ as well as any local contribution. Dispersion, broadening and discrete wavevector shells can all matter.
* A static bond-response eigenvalue measures compliance. Associating a frequency with its displacement direction does not make that direction a harmonic eigenmode.

**The quadratic excess benchmark.** Wang, Szamel and Flenner, [Phys. Rev. Lett. **127**, 248001 (2021)](https://doi.org/10.1103/PhysRevLett.127.248001) ([arXiv:2107.01505](https://arxiv.org/abs/2107.01505), Eq. 1 and Fig. 1), subtracted an elastic Debye cumulative. For large glasses they found $I_{\rm exc}\simeq A_2\omega^3/3$, hence $D_{\rm exc}\simeq A_2\omega^2$, up to roughly the boson peak across stabilities. The amplitude $A_2$ decreased in more stable glasses. Their stability series in Fig. 1 used $N=20\,000$ polydisperse IPL-12 glasses. Our preparation series uses IPL-10.

Their [Erratum, Phys. Rev. Lett. **129**, 019901 (2022)](https://doi.org/10.1103/PhysRevLett.129.019901) places cumulative counts at the upper edges of bins instead of their centers. It retains the large-glass excess result. For **small systems below first sound**, the corrected data were better described by $I\sim\omega^{4.5}$ ($D\sim\omega^{3.5}$) than the earlier $I\sim\omega^4$ ($D\sim\omega^3$). The [subsequent size-scaling study](https://arxiv.org/abs/2211.07543) concerns that latter window. Section 3.4 compares the mixed-band filters directly with the quadratic benchmark.

[Fu, Zheng and Wang](https://doi.org/10.1088/1674-1056/ad205e) extended the quadratic **excess** observation to other densities and interactions. The quartic spectra obtained by [Shiraishi, Mizuno and Ikeda](https://arxiv.org/abs/2301.06225) with pinning and by [Richard, Kapteijns and Lerner](https://arxiv.org/abs/2303.12887) with pseudoharmonic directions answer related questions. Pinning changes the dynamics, and reconstructed directions do not by themselves specify local weights in the unpinned harmonic spectrum.

## 2. Model and sample accounting

### 2.1 Preparation

The primary ensembles are periodic square boxes with $L=\sqrt N$, number density $\rho=1$, unit masses and no pinning. Diameters sample midpoint quantiles of $P(\sigma)\propto\sigma^{-3}$ on $[0.73,1.62]$, in repeated, shuffled blocks of $\min(N,1000)$. With $\sigma_{ij}=(\sigma_i+\sigma_j)(1-0.2|\sigma_i-\sigma_j|)/2$, $x=r/\sigma_{ij}$ and $x_c=1.25$, the pair energy is

$$
v(x)=x^{-10}-21x_c^{-10}+35x_c^{-12}x^2-15x_c^{-14}x^4
\quad (x<x_c),\qquad v(x)=0\quad (x\ge x_c).
$$

The potential and its first two derivatives vanish at $x_c$. The `glass2d.cpp` batch protocol uses displacement and diameter-swap Monte Carlo followed by FIRE and L-BFGS minimization. $T_p$ labels a **protocol**. Lower mean inherent-structure energy $e_{\rm IS}$ orders the preparations here. The original preparation check reported continuing energy drift at $T_p=0.08$, so equilibration of this series is not assumed.

| $T_p$ | $N=4000$ samples | Target sweeps | Mean $e_{\rm IS}$ | $\langle c_T\rangle$ | $\langle c_L\rangle$ | $\omega_{T1}$ | Harmonic modes in band |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0.50 | 80 | 900 | 0.23821 | 2.0878 | 5.5702 | 0.20742 | 2739 |
| 0.14 | 64 | 3000 | 0.20833 | 2.1453 | 5.4460 | 0.21313 | 2011 |
| 0.08 | 40 | 5500 | 0.18165 | 2.4285 | 5.4502 | 0.24127 | 897 |

The table uses the archived fixed-box ensembles in `summary_results.json`. Sweeps are at the target temperature, in addition to the pre-cooling stages in `batch`. The $N=500$ and $1000$ fixed-box ensembles have respectively $(160,160,120)$ and $(158,160,120)$ samples in the same temperature order. Two failed $N=1000$, $T_p=0.50$ quenches (`s0062` and `s0086`) were omitted. Shear-relaxed samples are used separately (Sec. 3.5).

### 2.2 Harmonic analysis

For a bond with unit vector $\hat r$, the pair Hessian block is $(v''-v'/r)\hat r\hat r^T+(v'/r)\mathbf{1}$ with radial derivatives. Let $H$ denote the assembled Hessian, $H e_i=\omega_i^2e_i$, $\|e_i\|=1$, and $(Su)_{ij}=\hat r_{ij}\cdot(u_j-u_i)$. The sparse calculation uses a shifted solve and identifies the two uniform translations by overlap. Frequencies $\omega\le10^{-4}$ are excluded, including residual zero modes associated with disconnected particles reported at $N=500,T_p=0.14$ and $N=4000,T_p=0.50$. The archived fixed-box ensembles through $N=4000$ have rms forces at most $10^{-12}$ and no reported negatives among the computed low modes.

The elastic estimate is $\omega_{T1}=2\pi\langle c_T\rangle/L$, a reference for a broadened band. In the code's symmetric-strain convention, $c_T^2=(C_{66}-p/2)/\rho$ and $c_L^2=(C_{11}+C_{22})/(2\rho)$ using relaxed elastic constants (negative squared speeds clipped at zero). Each configuration contributes to the mean speeds. The original $N=4000$ calculation retained 160 low modes per sample. The smallest last frequency across these samples exceeds $1.22$, above the upper fit boundary.

## 3. Results

### 3.1 The sub-acoustic window is a separate control

Counts of frequencies in $(10^{-4},0.85\,\omega_{T1}]$ are pooled over each ensemble. The last column gives the total count at a higher cut for $N=4000$.

| $T_p$ | $N=500$ | $N=1000$ | $N=4000$ | $N=4000$ through $0.95\,\omega_{T1}$ |
|---|---:|---:|---:|---:|
| 0.50 | 196 | 148 | 29 | 92 |
| 0.14 | 192 | 119 | 15 | 81 |
| 0.08 | 51 | 28 | 0 | 19 |

The rapid growth near first sound is susceptible to broadened acoustic bands. At $T_p=0.08$ the old $N=4000$ rescaling grid ran from $0.23404$ down to $0.20508$, entering frequencies above the intended cutoff. We withdraw that three-size spread comparison. The count at the cutoff is zero. This sub-acoustic window shrinks as $1/L$. Even a successful rescaling by $\sqrt{\ln N}$ there would probe a different limit from the problem's mixed regime. The size dependence of such fits has been discussed by [Lerner and Bouchbinder](https://arxiv.org/abs/2208.05725) and [Wang, Szamel and Flenner](https://arxiv.org/abs/2211.07543).

![Sub-acoustic cumulative counts and frequency rescaling](figures/fig1_raw_and_wsf_scaling.png)

**Figure 1.** At $T_p=0.50$ each curve ends at its own $0.85\,\omega_{T1}$. The right panel changes only the horizontal coordinate.

### 3.2 Weights on original mixed harmonic modes

For $M$ minima the measured spectrum is

$$
D_w(\omega)=\frac{1}{M(2N-2)}\sum_{s=1}^M\sum_i
w_{si}\,\delta(\omega-\omega_{si}).
$$

We use the same eigenvectors for all three filters. Each $w$ is a proxy for local motion, with no calibration of its absolute efficiency or residual acoustic leakage.

1. **Excess cage-relative norm (CR).** For each particle, $R$ subtracts the mean displacement of its interacting neighbors, following the cage-relative idea of [Mahajan et al.](https://arxiv.org/abs/2409.13169). Fit $b_2k^2+b_4k^4$ to the ensemble mean of $\|R e_{\rm PW}\|^2$ for transverse plane waves. Evaluate the baseline $B$ at $k=\omega_i/\langle c_T\rangle$ and clip it to $[0,0.99]$. The weight is $(\|R e_i\|^2-B)/(1-B)$ clipped to $[0,1]$.
2. **Plane-wave complement (PW).** Subtract the sum of squared overlaps with normalized transverse and longitudinal sine and cosine waves from one, clipping to $[0,1]$. Use waves with bare frequency $0.35\omega_i\le c_{\rm pol}k\le1.9\omega_i$ for the sample. At disordered particle positions the waves need not be mutually orthogonal. This complement approximates the weight outside the acoustic subspace.
3. **Raw dipole projection (D).** If $b_m$ are the 30 leading bond eigenvectors (Sec. 3.3), take a QR basis $Q_d$ of the forces $S^Tb_m$ and use $\|Q_d^Te_i\|^2$. This uses **all 30** per sample, independently of any tail cutoff. Applying $H^+$ to the forces before QR gives a different displacement filter.

For $a=\omega_{T1}$, $b=0.60$, let $Z(\beta)=\int_a^b \omega^\beta\,d\omega$. The truncated weighted fit solves
$$
\partial_\beta\log Z(\beta)
=\frac{\sum_{a\le\omega_i\le b}w_i\log\omega_i}{\sum_{a\le\omega_i\le b}w_i}.
$$
This is a finite-window shape estimate. The original 95% intervals use the 2.5 and 97.5 percentiles of 300 resamples of contributing configurations, holding the window and filter calibration fixed. Modes within a sample and the different filters are correlated.

| $T_p$, $N=4000$ | All modes | CR [95%] | PW [95%] | D [95%] |
|---|---:|---:|---:|---:|
| 0.50 | 1.29 | 2.29 [2.16, 2.42] | 1.77 [1.64, 1.89] | 1.94 [1.81, 2.08] |
| 0.14 | 1.39 | 2.54 [2.36, 2.70] | 2.10 [1.95, 2.24] | 2.26 [2.08, 2.43] |
| 0.08 | 1.66 | 2.87 [2.29, 3.52] | 2.53 [2.11, 2.99] | 2.67 [2.03, 3.40] |

The intervals for $0.14$ and $0.08$ overlap within each filter. Marginal overlap alone is not a test of a difference. As a check, the following **approximate** 95% intervals use $\Delta\pm1.96\sqrt{s_1^2+s_2^2}$, with the original configuration-bootstrap standard errors for independent preparation ensembles. Differences use unrounded values. These are pointwise normal approximations, without adjustment for multiple comparisons or filter bias. The archived summaries do not contain the original bootstrap draws.

| Colder minus warmer | CR | PW | D |
|---|---:|---:|---:|
| $0.14-0.50$ | +0.25 [0.03, 0.47] | +0.33 [0.13, 0.53] | +0.32 [0.09, 0.56] |
| $0.08-0.14$ | +0.34 [−0.32, 0.99] | +0.44 [−0.05, 0.92] | +0.40 [−0.33, 1.14] |

There is some evidence for the first step in these specific fits. The second step is unresolved for every filter. This leaves room for both a change and no change. The filters also differ within each preparation. For instance, at $0.50$ the CR and PW intervals are disjoint. The $\omega_{T1}$ boundary itself moves with preparation.

![Finite-band estimates by filter, with individual configuration-bootstrap intervals](figures/fig5_prep_and_beta_summary.png)

**Figure 5.** The intervals show configuration resampling at fixed filter and window. The reference at two is the large-system excess-density benchmark.

<!-- subset-table -->

**Window check on the regenerated subset.** The first 20 seeds per preparation (Sec. 3.3) allow direct refits. We compare the original limits with a common lower boundary equal to the largest original $\omega_{T1}$ and then lower the upper cut. Entries are point estimates in the order CR / PW / D.

| $T_p$ | Original limits | $[0.24127,0.60]$ | $[0.24127,0.50]$ |
|---|---:|---:|---:|
| 0.50 | 2.45 / 1.92 / 2.14 | 2.39 / 1.85 / 2.03 | 2.66 / 2.07 / 2.34 |
| 0.14 | 2.38 / 1.90 / 2.09 | 2.35 / 1.90 / 2.03 | 2.36 / 2.01 / 2.05 |
| 0.08 | 3.64 / 3.08 / 3.51 | 3.64 / 3.08 / 3.51 | 4.90 / 4.29 / 5.25 |

Comparisons across columns hold the samples and filters fixed. This table uses fewer samples than the main comparison. For each window we also computed the difference between the two colder preparations using 5,000 independent pairs of configuration resamples. The following entries give the subset difference and its 95% percentile interval.

| $\hat\beta(0.08)-\hat\beta(0.14)$ | CR | PW | D |
|---|---:|---:|---:|
| Original limits | +1.26 [0.51, 2.14] | +1.17 [0.68, 1.70] | +1.42 [0.56, 2.44] |
| Common lower cut | +1.29 [0.54, 2.17] | +1.18 [0.68, 1.72] | +1.48 [0.62, 2.51] |
| Common lower cut, upper 0.50 | +2.54 [2.00, 3.03] | +2.29 [1.75, 2.77] | +3.19 [2.55, 3.89] |

At the original limits all three subset intervals lie above zero. The larger archived ensembles give smaller contrasts and the approximate intervals for those contrasts include zero.

For the first step, $0.14$ minus $0.50$, this same subset at the original limits gives −0.07 [−0.45, 0.29], −0.01 [−0.37, 0.33] and −0.05 [−0.45, 0.35] for CR, PW and D, using unrounded fits.

<!-- end-subset-table -->

Thus even the sign of the first step changes between the two sample sets, and the subset intervals for it all include zero. Section 3.3 shows how the second step varies as successive seeds enter the fit. Resampling only describes variation within the available configurations at a given window and filter. Since the subset reuses the original seed sequences, it provides no independent replication of the full study.

Two controls illustrate the sensitivity to the weight. At $N=4000$, a participation ratio below $0.05$ retains just $23,20,5$ modes in the respective bands. Projecting onto the displacement responses instead of the forces gives $0.22,0.36,0.09$. At $N=1000$ the narrower mixed windows give $(1.78,0.99,1.71)$ and $(2.43,1.52,2.27)$ for (CR, PW, D) at $0.50,0.14$. At $0.08$ the code's minimum bandwidth criterion $b>1.35a$ fails. That ensemble's upper-only fit combines sub-acoustic and mixed modes and is omitted from the mixed comparison.

![Weighted harmonic cumulatives at all three preparations](figures/fig2_mixed_weights_comparison.png)

**Figure 2.** These cumulatives include modes below the fit window. A horizontal curve would correspond to a quadratic density extending down to zero. The truncated likelihood uses only modes in the window.

### 3.3 Bond-response tails and the frequencies they sample

Following [Giannini, Richard, Manning and Lerner](https://doi.org/10.1103/PhysRevE.104.044905), define $\mathcal A=SH^+S^T$ on bond space. Numerically the inverse is projected off translations and regularized by $H+\delta\mathbf{1}$ with $\delta=10^{-8}$. We report a **density** index $p(\lambda)\propto\lambda^{-\alpha}$, with survival exponent $1-\alpha$. The nominal Pareto fit above $c$ is
$$
\widehat\alpha(c)=1+\frac{n}{\sum_{\lambda_i\ge c}\log(\lambda_i/c)} .
$$

| $T_p$, $N=4000$ | Original $c$ | $\hat\alpha(c)$ ($n$) | $\hat\alpha(1.5c)$ ($n$) | $\hat\alpha(2c)$ ($n$) |
|---|---:|---:|---:|---:|
| 0.50 | 0.624545 | 3.203 (1746) | 3.278 (722) | 3.244 (371) |
| 0.14 | 0.564455 | 3.326 (1330) | 3.421 (524) | 3.431 (260) |
| 0.08 | 0.365670 | 4.249 (835) | 4.204 (220) | 4.506 (93) |

The actual lower cut was $1.02$ times the 99th percentile of the 30th eigenvalue within each ensemble. A percentile, even with a margin, need not exceed the largest 30th eigenvalue. The archived summary lacks this maximum. The table describes the **retained** eigenvalues and makes no completeness claim. Cutoffs also change with $N$. The formula $(\hat\alpha-1)/\sqrt n$ in the data assumes independent Pareto draws and a fixed cut. It does not account for clustering, rank truncation, or cutoff selection.

**Frequency convention.** For each unit bond eigenvector $b_m$ of the regularized operator, form $x_m=(H+\delta\mathbf{1})^{-1}S^Tb_m$ on the translation-free subspace and $u_m=x_m/\|x_m\|$, before any QR. We measure the Rayleigh frequency $\Omega_m=\sqrt{u_m^THu_m}$. Since $Sx_m=\lambda_m b_m$ and $x_m^T(H+\delta\mathbf{1})x_m=\lambda_m$,

$$
\lambda_m(\Omega_m^2+\delta)=\|Su_m\|^2,\qquad
\Omega_m^2=\sum_i |\langle e_i,u_m\rangle|^2\omega_i^2 .
$$

Thus the frequency scale can vary at fixed $\lambda$ through the bond strain. A response mixes several harmonic frequencies. The conditional change of variables $\lambda=C/\omega^2$ with a fixed scale and equal counting would give $\alpha=(\beta+3)/2$. The earlier values $3.41,3.65,5.50$ were $2\hat\alpha-3$ under that assumption. We withdraw their interpretation as measurements of $\beta_Q$. Neither the assumed frequency scaling nor equivalence to the weighted harmonic density has been established on these cuts.

**Seeded frequency check.** The original archive contains aggregate fits and curves, without the bond eigenvectors needed for this measurement. We therefore regenerated a balanced subset of the posted $N=4000$ seed sequences with the original sweep counts, skipped the optional wave-packet step and saved the minimized coordinates. Floating-point differences can change the basin reached by a seeded trajectory, so we do not assume exact correspondence with individual historical minima. The primary test uses the unrounded **original** $c$ and $\omega_{T1}$ at each temperature, fixed before examining the new spectra. `bond_frequencies.py` expands the retained rank if necessary until the last eigenvalue is below both the original and rounded cut. `review_checks.json` also gives results at the rounded cuts $0.62,0.56,0.37$.

<!-- frequency-table -->

The 20 minima per preparation use sample indices 0–19. We pool directions satisfying $\lambda\ge c$ within each preparation. The middle 50% describes the spread of frequencies. The 95% interval for the median uses 5,000 configuration resamples. The last three columns count directions according to $\Omega$.

| $T_p$ | Directions | Median $\Omega$ [middle 50%] | 95% for median | $<\omega_{T1}$ | In band | $>0.60$ |
|---|---:|---:|---:|---:|---:|---:|
| 0.50 | 426 | 0.542 [0.451, 0.629] | [0.515, 0.563] | 6 | 281 | 139 |
| 0.14 | 425 | 0.588 [0.470, 0.685] | [0.566, 0.609] | 2 | 221 | 202 |
| 0.08 | 401 | 0.953 [0.800, 1.105] | [0.921, 0.979] | 0 | 19 | 382 |

To resolve the relation near and above each cut, the next entries give median $\Omega$ (count) in bins of $\lambda/c$.

| $T_p$ | $[1,1.25)$ | $[1.25,1.5)$ | $[1.5,2)$ | $[2,\infty)$ |
|---|---:|---:|---:|---:|
| 0.50 | 0.623 (153) | 0.565 (95) | 0.487 (92) | 0.363 (86) |
| 0.14 | 0.685 (166) | 0.586 (85) | 0.522 (85) | 0.394 (89) |
| 0.08 | 1.037 (203) | 0.927 (93) | 0.824 (63) | 0.675 (42) |

At the rounded cuts the medians are 0.545, 0.589, 0.944. As a check using the same absolute cut for all three, at the largest original cut the medians are 0.542, 0.550, 0.693 from 426, 339, 66 directions. A common $\lambda$ threshold still yields different frequency distributions.

The fixed-scale conversion would make $\Omega\sqrt{\lambda}$ constant. Its sample 10th–90th percentiles are 0.422–0.625, 0.432–0.656, 0.508–0.864 in temperature order. This spread leaves open an approximate scaling at larger $\lambda$.

**Harmonic support.** For each direction we also sum $p_{im}=|\langle e_i,u_m\rangle|^2$ over the original mixed band. Its mean over selected directions is 60.1%, 53.6%, 30.0% in temperature order. The fraction of the compliance $\lambda_m$ carried by harmonic mode $i$ is $p_{im}(\omega_i^2+\delta)/(\Omega_m^2+\delta)$, from the spectral expansion of $\mathcal A$. The corresponding mean band fractions are 39.9%, 34.9%, 8.7%. The last retained harmonic frequency always exceeds $0.60$, and no renormalization to the computed modes is used. These spectral shares and the counts based on $\Omega$ answer different questions.

**Numerical checks.** The maxima of $\lambda_{30}$ in this subset are 0.5954, 0.5427, 0.3620. All 30th eigenvalues were below the respective original cuts. The largest rank used for the primary measurements was 30. Repeating sample 0 at each temperature with 45 bond and 160 harmonic modes and $\delta=10^{-10}$ instead of $10^{-8}$ leaves the selected counts unchanged. The largest absolute change in $\Omega$ by rank was 9.4e-07.

**Sample sensitivity.** Here we use the first $m$ seeds at each temperature and the original cuts. The left triplet gives medians for $T_p=0.50,0.14,0.08$. The right triplet gives the corresponding change in the harmonic fits of Sec. 3.2 between the two colder preparations. Rows are nested.

| $m$ | Median $\Omega$ by preparation | $\hat\beta(0.08)-\hat\beta(0.14)$ for CR / PW / D |
|---:|---:|---:|
| 4 | 0.528 / 0.557 / 0.995 | +2.20 / +1.66 / +2.59 |
| 8 | 0.529 / 0.586 / 0.957 | +1.67 / +1.32 / +1.77 |
| 12 | 0.529 / 0.588 / 0.956 | +1.46 / +1.21 / +1.70 |
| 16 | 0.542 / 0.589 / 0.957 | +1.20 / +1.08 / +1.30 |
| 20 | 0.542 / 0.588 / 0.953 | +1.26 / +1.17 / +1.42 |

<!-- end-frequency-table -->

For comparison, the full-ensemble differences in Sec. 3.2 are $+0.34,+0.44,+0.40$. All three differences are larger in the 20-seed check. The larger archived ensembles leave that step unresolved. The high median response frequency at $0.08$ is evident even in the four-seed check.

We checked the frequency assignment a second way. Solving $S^TSu=\lambda(H+\delta\mathbf{1})u$ directly in particle space on the saved minima reproduces the selected counts. Across 1,252 directions, the maximum absolute differences by rank are $4.3\times10^{-11}$ in $\lambda$ and $8.43\times10^{-10}$ in $\Omega$ (`verify.py --particle-basis`). This tests the implementation of the assignment. It does not make $\Omega$ a harmonic eigenfrequency.

![Rayleigh frequencies of the bond responses versus their measured eigenvalues](figures/fig6_bond_frequencies.png)

**Figure 6.** The shaded band uses the respective lower acoustic boundary. Diamonds give median response frequencies in bins of $\lambda/c$. Bars describe the spread of directions within bins.

The first two selections have substantial support in the mixed band and above it. The lowest-$T_p$ selection probes appreciably higher frequencies. The proposed explanation that the filters give smaller slopes because the mixed band is already past a lower-frequency bond tail is unsupported. We have not located a crossover or boson peak with these fits. Different observables, weights, cutoffs and acoustic contributions can affect the comparison. This calculation does not isolate the source of the discrepancy.

### 3.4 Acoustic subtraction and comparison with the quadratic excess

We reconstruct the **signed** cumulative from the archive. At density $\rho$ the continuum reference per degree of freedom and the linear excess are
$$
I_D(\omega)=\frac{\omega^2}{8\pi\rho}(c_T^{-2}+c_L^{-2}),\qquad
I_{\rm exc}=I_{\rm tot}-I_D.
$$
Here $I_{\rm tot}$ counts frequencies $10^{-4}<\omega_i\le\omega$ divided by $M(2N-2)$, and $c_T,c_L$ denote the ensemble mean speeds. `emp_cdf` counts through each grid frequency inclusively. There is no assignment of a cumulative count to a bin center.

**The contrary ordering.** The original estimator fits a line to $\log I_{\rm exc}$ versus $\log\omega$ and subtracts one from its slope. On a 35-point geometric grid it considers $1.1\,\omega_{T1}\le\omega\le0.85\,\omega_{\rm last}$, where $\omega_{\rm last}$ is the minimum last computed mode frequency across samples. It keeps only residuals $>10^{-6}$ and requires at least five retained points. This uses the same configurations as Sec. 3.2 with a wider window, a different statistic and a sign selection. The endpoints below are the first and last **retained** grid points. Some intervening points are excluded.

| $T_p$ | Kept / eligible | Endpoints | Linear continuum | All positive, floor 0 | Linear discrete | Corrected dispersive continuum |
|---|---:|---:|---:|---:|---:|---:|
| 0.50 | 13/20 | 0.299–0.997 | **3.62** | 4.72 | 1.58 | 3.88 |
| 0.14 | 11/20 | 0.478–1.011 | **2.86** | 2.86 | 2.01 | 2.85 |
| 0.08 | 9/20 | 0.545–1.158 | **1.56** | 3.55 | 3.21 | 1.55 |

The linear continuum point estimates **decrease** as the samples become more stable. Even this ordering depends on the residual floor. At $T_p=0.50,\ \omega=0.32194$, for example, $I_{\rm tot}=0.00107996$ and $I_D=0.00107897$ leave $9.91\times10^{-7}$, just below the threshold. The discrete reference instead counts periodic wavevectors $2\pi\mathbf n/L$, $\mathbf n\ne 0$, of each polarization through the grid frequency and divides by $2N-2$. The different ordering in that column further illustrates sensitivity to finite acoustic shells. Cumulative grid points are correlated. We attach no independent-point regression significance to these slopes.

**Matching the regression points within each preparation.** Applying the same cumulative log regression to CR, PW and D on exactly the grid points retained by the linear continuum fit gives $(2.19,1.78,1.69)$, $(2.22,1.88,1.60)$ and $(2.90,2.65,2.55)$, respectively for $T_p=0.50,0.14,0.08$. Changing only the observable thus matters even before comparing different estimation methods. The selected frequencies still differ across preparations.

**Restricting the same grid to $[\omega_{T1},0.60]$** leaves only $6/14$, $4/14$ and $2/12$ residuals above $10^{-6}$. The first fit gives 5.55 (7.54 with every positive residual), while the last two fail the original five-point requirement. There is no stable three-preparation subtraction fit on this narrower grid.

![Signed continuum Debye residuals and the dispersion correction](figures/fig3_dispersion_and_subtraction.png)

**Figure 3.** Both signs of the excess are shown. The lower panels isolate the mixed window, where a positive-residual fit discards many of the observations.

**Dispersion correction.** For the optional model $\omega_s=c_s k(1-a_s k^2)$, we use the small-$k$ inverse $k_s(\omega)$ for either sign of $a_s$ and count the two disks directly,
$$
I_{\rm ph}=\frac{k_T^2+k_L^2}{8\pi\rho}
=I_D+\frac{\omega^4}{4\pi\rho}
\left(\frac{a_T}{c_T^4}+\frac{a_L}{c_L^4}\right)+O(\omega^6).
$$
The constrained fit pools plane-wave spectral first moments across $N=500,1000,4000$ at each preparation, with $c_s$ fixed by the $N=4000$ elastic estimate. It uses $k\le1.2$ with mean retained squared overlap at least $0.72$. The original continuum routine set negative coefficients to zero and integrated by a right-endpoint sum. This mattered because the fitted $a_T$ values were $-0.181,-0.113,-0.003$. The revised `run_dispersion.py` and `make_figures.py` use the disk formula. It replaces the previous nonlinear slopes $4.77,3.00,1.62$ with the final column above. The linear result is unchanged. `review_analysis.py` checks inversion, the zero-dispersion limit, the derivative of the cumulative and the earlier calculation. The dispersive model is a sensitivity check, with no claim that it removes all acoustic effects.

**Comparison with Wang, Szamel and Flenner.** Two is a reference for the *density* of the total excess (Sec. 1). At $0.50$, the three mixed-band point estimates straddle two and only the raw dipole interval contains it. At $0.14$ all three point estimates exceed two, with the PW interval containing it. At $0.08$ all three intervals lie above two. This comparison is descriptive. The effects of a frequency-dependent filter cannot in general be represented by a constant amplitude multiplying $D_{\rm exc}$. In particular, the colder point estimates do not demonstrate a change of the exponent reported for the total excess. Conversely a quadratic excess with a changing amplitude does not fix the slope of the local part inside mixed eigenvectors. Our own closer comparator, the signed subtraction, is too sensitive to shell and fit choices here to test the large-system law decisively.

### 3.5 Other finite-size controls

The archive includes a coarse, seed-limited pseudoharmonic search. At $N=4000$, $T_p=0.50,0.14$, the standalone upper-only fits at $0.45$ give $3.75,2.42$ from $24,15$ directions. Extending the cut to $0.60$ gives $2.19,2.18$ from $53,39$. At $0.08$ just two directions lie below $0.60$. These subsets cannot locate the onset of an asymptotic tail.

The area-preserving box relaxation is a separate preparation control. For example, the $N=4000$, $T_p=0.50$ paired subset has only 13 frequencies below each ensemble's $0.85\,\omega_{T1}$ boundary before and after relaxation. At $0.14$ the counts are one and three. The $N=1000$, $T_p=0.50$ fixed-box and relaxed index slices have unequal lengths (80 and 79) after a failed quench. We do not treat those slices as exact pairs or infer a change of mixed-mode exponent from these checks.

![Bond tail sensitivity to cutoff and sub-acoustic counts in box-relaxation subsets](figures/fig4_bond_operator_and_eh.png)

**Figure 4.** Changing the eigenvalue cutoff changes the fitted density index. The box-relaxation check compares counts below first sound, with the size mismatch described above.

## 4. What remains open

The multi-sample comparison ends at $N=4000$ for a single interaction and density. The archived $N=16\,000,32\,000,64\,000$ single configurations are checks of the numerical method. They cannot supply ensemble slopes. A test of the requested limit would compare increasingly large systems in common physical windows at fixed preparation, check the acoustic leakage and local sensitivity of each weight, and then lower the frequency window. For example, keeping just 30 bond directions as $N$ grows changes the fraction of modes represented. Neither a preparation-independent exponent nor a preparation-dependent one for $D_Q$ is selected by this finite-band study.

## 5. Reproduction

Run these commands in the directory containing `solution.md` with Python, NumPy, SciPy and Matplotlib. All three use the saved data. No new quench is needed.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 review_analysis.py
python3 make_figures.py --from-summary
python3 verify.py
```

* `summary_results.json` contains the original aggregate measurements, with unavailable values encoded as `null`, bond fits expressed on the $\alpha$ scale, and the nonlinear continuum column corrected. The original per-sample spectra were not distributed. `review_analysis.py` reads the original marginal fits and standard errors, reconstructs the subtractions from the cumulative arrays, computes contrasts and analyzes the new mode tables. It writes `review_checks.json`.
* `data/states.npz` contains the regenerated positions and diameters. `data/minima.csv`, `data/harmonic_modes.csv`, `data/bond_modes.csv` and `data/solver_check.csv` are sufficient for the new tables and numerical checks. These samples reuse the initial seed sequences. They are a check on the interpretation, not additional independent ensembles.
* [Reproduction notes](REPRODUCE.md) give commands for re-diagonalizing the saved minima, generating them from seeds, running the original larger analysis and interpreting the data fields. The larger historical runs are separate from the fast checks.

