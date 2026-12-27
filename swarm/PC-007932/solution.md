# PC-007932 · When is the nonphononic vibrational spectrum of structural glasses quartic?

## 1. Scope and answer

**Partial result.** At $N=1500$ (IPL-12) and $N=1000$ (KA-LJ), we detected no pairwise difference in the fitted density-of-states exponent $\beta$ on $[0.01,0.50]\,\omega_0$ within either the fixed-box (FB) or shear-minimized (SM) class. This applies to the modes passing the participation cut below. All 12 pointwise 95% intervals for the exponent differences contain zero (§3.2). They allow sizable effects. For example, in SM the difference for $m=2$ minus $m=\infty$ is $+0.63$ with interval $[-0.14,+1.54]$. Equality of the exponents and an asymptotic quartic law are separate questions, both unresolved.

**Only the three IPL-12 models share the preparation protocol.** Their cutoffs are polynomial, $m=2$ and $m=\infty$. At $N=1500$ and $T_p=0.10$, the last has about twice the filtered cumulative mode density of the other two at $0.50\,\omega_0$. The separate Kob–Andersen Lennard–Jones (KA-LJ) ensemble differs in dynamics, size, temperature and density. Its contrasts cannot isolate an interaction effect.

**The window matters.** On $[0.05,0.70]\,\omega_0$ four of six pairs show differences in **both** FB and SM. Polynomial and $m=2$ each give larger fitted exponents than both $m=\infty$ and KA-LJ. The interval and shape diagnostics are given for every pair in §3.3. Phonon hybridization as an explanation for any of these differences is an **untested hypothesis**. At the other extreme, restricting the upper limit to $0.35\,\omega_0$ gives SM estimates from 5.05 to 7.96 with only 20–108 modes each. These data constrain finite-window behavior. Whether changing interactions alters the asymptotic exponent at comparable preparation and stability remains open.

![The 12 primary intervals span zero. In the wider window four pairs exclude zero in both classes, with one additional borderline SM interval.](figures/fig5_pairwise_intervals.png)

## 2. Ensembles, stability and estimator

### 2.1 What is held fixed

For each parent we sampled successive ordinary molecular dynamics (MD) segments with velocities redrawn before each segment. Each endpoint was quenched in a cubic box and that same FB state was then relaxed with respect to box shape at fixed volume. The FB and SM states at an endpoint form a pair. Each model evolves its own parent trajectories. The primary runs use the same sequence of simulation seeds across models, so common random inputs could correlate the estimates (§3.4).

| Model (code) | N | Density | $T_p$ | Parent preparation | Parents × segments | FB / SM states |
|---|---:|---:|---:|---|---:|---:|
| Polynomial (`poly`) | 1500 | 1.00 | 0.10 | swap-assisted MD | 18 × 20 | 360 / 360 |
| $m=2$ (`m2`) | 1500 | 1.00 | 0.10 | swap-assisted MD | 12 × 18 | 216 / 216 |
| $m=\infty$ (`minf`) | 1500 | 1.00 | 0.10 | swap-assisted MD | 18 × 20 | 360 / 360 |
| KA-LJ (`kalj`) | 1000 | 1.20 | 0.55 | ordinary MD | 12 × 14 | 168 / 168 |

**IPL-12 family.** The models follow [Mocanu et al., §§II–IV](https://arxiv.org/html/2609.12665v2). Diameters use 1500 quantiles of $P(\sigma)\propto\sigma^{-3}$ on $[0.73,1.62]$ with $\sigma_{ij}=(\sigma_i+\sigma_j)(1-0.2|\sigma_i-\sigma_j|)/2$. Write $u=r/\sigma_{ij}$, $u_c=1.25$ and $x=u/u_c$. For $u<u_c$ the potentials in reduced units are

$$
V_{\rm poly}=u^{-12}+u_c^{-12}(-28+48x^2-21x^4),\qquad
V_m=u_c^{-12}(x^{-12}-1)\tanh[6T_m(x)],
$$

where $T_2=(1-x^2)^2$ and $T_\infty=\exp[x/(2(x-1))]$. All vanish beyond the cutoff. The code sets the exponential taper to zero for arguments below $-55$ or $1-x\le 8\times10^{-4}$. The common protocol used $dt=0.01$, 500 melt steps at $T=1$, then 15,000 steps at $T_p$ with $1.5N$ swap attempts every 10 steps. Sampling segments lasted 150 steps each.

**Preparation caveat.** The archived $N=1500$ runs used a swap routine that evaluated trial particle energies before interchanging the stored diameters. For neighboring $i,j$ the mutual term could then use two like-diameter energies instead of the unchanged cross energy counted twice. This can bias parent sampling. The quenches and Hessians used the specified interactions. “Matched” refers to the common protocol within IPL-12. The error and possible differences in relaxation preclude inferring equal equilibration from that protocol. The supplied [engine](qlm_engine.cpp) interchanges diameters before the trial evaluation and restores them on rejection. It was used for the $N=3000$ checks. Their different size and preparation duration prevent a controlled estimate of this bias.

**Separate KA-LJ comparison.** The 80:20 binary mixture uses $(\sigma_{AA},\sigma_{AB},\sigma_{BB})=(1,0.8,0.88)$ and $(\epsilon_{AA},\epsilon_{AB},\epsilon_{BB})=(1,1.5,0.5)$. Its $4\epsilon(u^{-12}-u^{-6}+c_0+c_2u^2+c_4u^4)$ is cut off with two continuous derivatives at $u=2.5$ (coefficients in `qlm_engine.cpp`). With $dt=0.005$ the melt lasted 800 steps at $T=1.5$, preparation 12,000 steps at $T_p$ and each sampling segment 150 steps. There were no swaps. The mean FB pressure is 0.66. We have no common annealing scale across KA-LJ and IPL-12.

### 2.2 Mechanical stability

* **FB** requires particle stability at fixed box. The analysis excludes configurations with a computed non-translational eigenvalue of the particle Hessian $H_{rr}$ below $-10^{-7}$. None of the 2,208 primary FB and SM records was flagged. This is a check of the computed low modes. Some frequencies are stored as zero and are excluded. FB permits residual shear stress and negative curvature under box deformation.
* **Extended-Hessian selections** use the five traceless symmetric shear strains $E_a$ with $\mathrm{tr}(E_aE_b)=\delta_{ab}$. For a positive particle block on the non-translational subspace, eliminating the particles gives $M_{\rm lin}=H_{ss}^{\rm lin}-H_{rs}^{T}H_{rr}^{+}H_{rs}$. This is the Schur complement governing the extra negative directions. Numerically the solve projects out translations and uses a small diagonal shift (`run_factorial.py`). For the volume-preserving convention $M_{\rm VP}=M_{\rm lin}-pV I_5$, since $\det(I+tE_a)=1-t^2/2+O(t^3)$. Equivalently, add $pV$ to the energy before taking the linear-strain Hessian at the reference pressure. The two shear blocks divided by $2V$ differ by $p/2$. `EH_lin5+` and `EH_VP5+` retain FB states with no negative eigenvalue in the indicated block. A negative sign denotes at least one negative direction. These are curvature selections on FB states with possible residual stress.
* **SM** minimizes particle coordinates and all five box-shape degrees of freedom at fixed volume and also requires a nonnegative VP shear block. The target maximum residual deviatoric stress component was $10^{-9}$. The largest recorded value was $2.06\times10^{-9}$ (§5). This relaxation is distinct from selecting FB states by their curvature.
* **Branch selections** use athermal quasistatic shear (AQS) on subsets of FB states. Separate simple (S) and pure (P) paths drive the three off-diagonal or two independent diagonal deviatoric stress components toward zero, respectively. The code uses a forward step cap of 0.002 and then returns the box to its original shape, minimizing particle positions at each step. A return mean-square displacement below $10^{-6}$ after removing center-of-mass motion defines true (T), otherwise fictitious (F). `ST_PT` and `SF_PF` denote the intersections. They test reversibility over a path. They do not impose stress minimization on the measured configurations.

### 2.3 From modes to exponents

For each configuration define $y=\omega/\omega_0$, where $\omega_0=2\pi\sqrt{G/\rho}/V^{1/3}$ and $G=\mathrm{tr}(M_{\rm VP})/(10V)$ on the five shear coordinates. This estimates the first transverse acoustic frequency from an averaged modulus. For particle displacements $\mathbf e_i$ in a mode,

$$
PR=\frac{(\sum_i|\mathbf e_i|^2)^2}{N\sum_i|\mathbf e_i|^4}.
$$

We use positive-frequency modes with $N\,PR>2$ as a proxy for the quasilocalized spectrum (the `gen` sample in the code). This removes ultralocal motion while retaining extended and possibly mixed modes. Define $\mathcal F_>(t)$ and $\mathcal F_<(t)$ as the counts with $0<y<t$ and respectively $N\,PR>2$ or $\le2$, divided by $3(N-1)n_{\rm cfg}$. These are fractions of the nominal non-translational spectrum. Their values compare prevalence in scaled frequency units. They are not estimates of a common dimensional prefactor. For every primary configuration the highest stored $y$ exceeds 1.11, above the fitted windows.

On $a\le y\le b$, condition on the observed count $n$ and fit a truncated density proportional to $y^\beta$ using

$$
\ell(\beta)=\beta\sum_{i=1}^{n}\log y_i
-n\log\!\left(\frac{b^{\beta+1}-a^{\beta+1}}{\beta+1}\right).
$$

The numerical search is bounded by $-0.5\le\beta\le15$ and requires five modes. The slope is an **effective DOS exponent**. A pure quartic density integrated from zero would give a fifth power in the cumulative spectrum. The conditional fit removes amplitude and uses no bins. It need not describe a single power all the way to zero.

* **Intervals.** Resample whole parents with replacement within each model, carrying all sampled segments and modes together. The tables keep the original 500-resample protocol (seed 42 for each individual fit, independent draws with seeds 101 and 102 for A and B). The 95% intervals are the 2.5th and 97.5th percentiles of the estimates or of the replicate differences $\hat\beta_A^*-\hat\beta_B^*$. The contrasts are calculated from unrounded fits. The reported $z$ is the observed difference divided by its bootstrap standard deviation. Intervals are pointwise, conditional on the protocol, PR cut and window. They omit systematic uncertainty from preparation, finite size and mode mixing. The small number of independent parents limits their accuracy.
* **Shape check.** $D$ is the maximum separation of the two empirical conditional frequency CDFs. Two-sided, two-sample Kolmogorov–Smirnov (KS) $p$-values use the independent-mode reference law. Correlations within chains and configurations can affect this calibration. KS is sensitive to any difference in conditional shape. Neither the intervals nor the $p$-values are adjusted for the many pairs, classes or windows. The windows overlap.

## 3. Results

### 3.1 Model estimates in both windows

The primary window is $[0.01,0.50]\,\omega_0$ and the wider window is $[0.05,0.70]\,\omega_0$. Both cumulative fractions are evaluated at $y=0.50$. Parentheses give numbers of modes used in the fits.

<!-- fits -->
| Model | Class | Configs | $10^4\mathcal F_{>}$ | $10^4\mathcal F_{<}$ | Primary β [95% CI] (modes) | Wider β [95% CI] (modes) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| polynomial | FB | 360 | 2.502 | 0.111 | 3.78 [3.38, 4.23] (405) | 3.55 [3.35, 3.82] (1829) |
| polynomial | SM | 360 | 2.045 | 0.074 | 4.35 [4.01, 4.77] (331) | 3.95 [3.75, 4.22] (1739) |
| m=2 | FB | 216 | 2.152 | 0.041 | 3.97 [3.53, 4.56] (209) | 3.87 [3.62, 4.14] (1069) |
| m=2 | SM | 216 | 1.657 | 0.021 | 4.74 [4.01, 5.50] (161) | 4.39 [4.07, 4.76] (993) |
| m=∞ | FB | 360 | 4.565 | 1.396 | 3.66 [3.41, 3.90] (739) | 3.21 [3.12, 3.30] (2941) |
| m=∞ | SM | 360 | 3.916 | 1.470 | 4.11 [3.79, 4.46] (634) | 3.58 [3.44, 3.71] (2884) |
| KA-LJ | FB | 168 | 4.826 | 0.000 | 3.81 [3.32, 4.38] (243) | 3.17 [3.00, 3.36] (939) |
| KA-LJ | SM | 168 | 4.111 | 0.000 | 4.40 [3.84, 5.01] (207) | 3.49 [3.38, 3.60] (899) |
<!-- /fits -->

All four SM point estimates in the primary window exceed their FB counterparts by 0.45–0.77, while $\mathcal F_>(0.50)$ decreases by 14–23%. Among the IPL-12 FB samples, $m=\infty$ has 1.82 times the filtered fraction of polynomial and 2.12 times that of $m=2$. The corresponding ultralocal fractions differ even more. The [rescaled cumulative curves](figures/fig1_factorial_rescaled_F.png) and [two participation groups](figures/fig2_genuine_vs_ultralocal.png) display these scales.

### 3.2 Primary window $[0.01,0.50]\,\omega_0$

Each pair is ordered as A minus B for $\Delta\hat\beta$. The last column is the reverse ratio $\mathcal F_{>,B}(0.50)/\mathcal F_{>,A}(0.50)$. The first three pairs compare IPL-12 cutoffs under the common preparation protocol (§2.1). The last three use the separate KA-LJ sample.

<!-- primary -->
| A − B | Class | Modes A / B | Δβ [95% CI] | z | KS D | KS p | F(B) / F(A) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| polynomial − m=2 | FB | 405 / 209 | -0.191 [-0.917, +0.411] | -0.55 | 0.0726 | 0.4362 | 0.86 |
| polynomial − m=2 | SM | 331 / 161 | -0.393 [-1.223, +0.564] | -0.84 | 0.0445 | 0.9742 | 0.81 |
| polynomial − m=∞ | FB | 405 / 739 | +0.121 [-0.372, +0.583] | +0.49 | 0.0472 | 0.5837 | 1.82 |
| polynomial − m=∞ | SM | 331 / 634 | +0.235 [-0.246, +0.715] | +0.91 | 0.0501 | 0.6211 | 1.92 |
| m=2 − m=∞ | FB | 209 / 739 | +0.312 [-0.237, +0.932] | +1.01 | 0.0698 | 0.3849 | 2.12 |
| m=2 − m=∞ | SM | 161 / 634 | +0.627 [-0.139, +1.542] | +1.46 | 0.0574 | 0.7654 | 2.36 |
| polynomial − KA-LJ | FB | 405 / 243 | -0.033 [-0.735, +0.602] | -0.09 | 0.0436 | 0.9237 | 1.93 |
| polynomial − KA-LJ | SM | 331 / 207 | -0.053 [-0.710, +0.591] | -0.16 | 0.0546 | 0.8159 | 2.01 |
| m=2 − KA-LJ | FB | 209 / 243 | +0.158 [-0.576, +0.940] | +0.40 | 0.0909 | 0.2873 | 2.24 |
| m=2 − KA-LJ | SM | 161 / 207 | +0.339 [-0.646, +1.235] | +0.67 | 0.0573 | 0.9086 | 2.48 |
| m=∞ − KA-LJ | FB | 739 / 243 | -0.153 [-0.765, +0.423] | -0.50 | 0.0333 | 0.982 | 1.06 |
| m=∞ − KA-LJ | SM | 634 / 207 | -0.288 [-0.920, +0.368] | -0.87 | 0.0338 | 0.991 | 1.05 |
<!-- /primary -->

All 12 intervals cross zero. Nominal KS $p$ ranges from 0.287 to 0.982 for FB and from 0.621 to 0.991 for SM. In particular, the added $m=2$ versus KA-LJ comparison gives the smallest FB value. A finding of no detected difference has limited resolution here. Even within IPL-12, differences of order one remain compatible with several SM intervals. The comparison asks whether fitted exponents differ **between** models. For example, the individual $m=\infty$ FB interval $[3.41,3.90]$ excludes four even though every primary FB interval for a difference contains zero.

### 3.3 Wider window $[0.05,0.70]\,\omega_0$

The sign convention and uncertainty calculation are unchanged.

<!-- wide -->
| A − B | Class | Modes A / B | Δβ [95% CI] | z | KS D | KS p |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| polynomial − m=2 | FB | 1829 / 1069 | -0.318 [-0.654, +0.080] | -1.70 | 0.0412 | 0.1947 |
| polynomial − m=2 | SM | 1739 / 993 | -0.432 [-0.857, -0.021] | -1.98 | 0.0530 | 0.05502 |
| polynomial − m=∞ | FB | 1829 / 2941 | +0.343 [+0.138, +0.591] | +2.79 | 0.0527 | 0.003643 |
| polynomial − m=∞ | SM | 1739 / 2884 | +0.377 [+0.148, +0.629] | +2.88 | 0.0425 | 0.03825 |
| m=2 − m=∞ | FB | 1069 / 2941 | +0.660 [+0.404, +0.959] | +4.48 | 0.0728 | 0.0004659 |
| m=2 − m=∞ | SM | 993 / 2884 | +0.809 [+0.471, +1.233] | +4.25 | 0.0796 | 0.0001585 |
| polynomial − KA-LJ | FB | 1829 / 939 | +0.380 [+0.094, +0.664] | +2.56 | 0.0671 | 0.00706 |
| polynomial − KA-LJ | SM | 1739 / 899 | +0.465 [+0.232, +0.739] | +3.64 | 0.0588 | 0.03151 |
| m=2 − KA-LJ | FB | 1069 / 939 | +0.698 [+0.403, +1.033] | +4.10 | 0.0859 | 0.001145 |
| m=2 − KA-LJ | SM | 993 / 899 | +0.897 [+0.569, +1.303] | +4.87 | 0.0958 | 0.0003158 |
| m=∞ − KA-LJ | FB | 2941 / 939 | +0.037 [-0.161, +0.232] | +0.36 | 0.0206 | 0.9162 |
| m=∞ − KA-LJ | SM | 2884 / 899 | +0.089 [-0.079, +0.252] | +1.04 | 0.0259 | 0.733 |
<!-- /wide -->

Four pairs have positive difference intervals and nominal KS $p<0.05$ in **both** classes. They are polynomial versus $m=\infty$, $m=2$ versus $m=\infty$, polynomial versus KA-LJ, and $m=2$ versus KA-LJ. Only the first two compare models under the matched protocol. For $m=\infty$ versus KA-LJ both intervals include zero. For polynomial versus $m=2$ the FB interval includes zero, while the SM interval just misses zero ($[-0.857,-0.021]$, $z=-1.98$) and its KS $p=0.0550$. An interval for a fitted slope and a KS comparison of the full conditional distributions can give different signals.

**Phonon hybridization is untested for all six pairs**, including polynomial versus $m=\infty$. No acoustic projection, mode tracking or subtraction was performed. Neither a higher filtered density nor a shift in the rescaled cumulative curve identifies the origin of the different slopes. Spectral curvature, preparation and finite size remain possible influences. The larger mode counts also improve precision. Crossing a significance threshold in one window does not by itself test whether a pairwise difference changed between windows.

### 3.4 Window and participation checks

**Bootstrap precision.** An [independent calculation from the mode archives](verify_windows.py) solves the likelihood score by bisection. It reproduces the 500-draw comparisons and extends the same parent draws to 50,000. The same intervals in §§3.2–3.3 contain zero with either draw count. For SM, the primary $m=2$ minus $m=\infty$ interval becomes $[-0.244,+1.466]$, and the wider polynomial minus $m=2$ interval becomes $[-0.875,-0.034]$. Extra draws reduce Monte Carlo variation of the interval endpoints without increasing the number of independent glasses. Both sets are in [window_checks.json](data/window_checks.json).

**Shared simulation seeds.** The tables resample the two models independently. For a sensitivity check, we used 50,000 draws that resample common parent seed IDs jointly within each pair. All primary runs assign seed $100000+1000003j$ to parent $j$, starting at $j=0$. For a pair with 12 and 18 parents, the 12 common IDs are drawn together and the six remaining IDs are drawn separately with replacement. For equal counts, all IDs are drawn together. The same seed can initialize different trajectories and gives no assurance of matched annealing. All 12 primary intervals still contain zero. The four wider-window pairs identified in §3.3 still exclude zero in both classes. The borderline SM interval for polynomial minus $m=2$ now spans $[-0.909,+0.013]$ (field `ci95_shared_seeds_50000`). Whether this interval excludes zero depends on the resampling scheme.

**Which frequencies enter?** None of the retained primary FB or SM modes lies in $[0.01,0.05)\,\omega_0$. For either upper limit (0.50 or 0.70), changing only the lower bound between 0.01 and 0.05 alters the likelihood normalization and moves each estimate by less than 0.0011. The wider fit adds many modes at the upper end.

**Spatial extent.** The three frequency columns give the number of modes with $N\,PR>300$ divided by the number passing $N\,PR>2$ in each bin. The last columns compare the wider-window slope with two diagnostic refits imposing additional upper participation cuts. None of the cuts identifies acoustic content.

<!-- participation -->
| Model | Class | 0.01–0.50 | 0.50–0.60 | 0.60–0.70 | Wider β | Also NPR ≤ 300 | Also PR ≤ 0.20 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| polynomial | FB | 0/405 | 1/512 | 23/912 | 3.55 | 3.50 | 3.50 |
| polynomial | SM | 0/331 | 0/499 | 33/909 | 3.95 | 3.88 | 3.88 |
| m=2 | FB | 0/209 | 0/291 | 25/569 | 3.87 | 3.77 | 3.77 |
| m=2 | SM | 0/161 | 0/280 | 35/552 | 4.39 | 4.23 | 4.23 |
| m=∞ | FB | 3/739 | 19/823 | 88/1379 | 3.21 | 3.11 | 3.11 |
| m=∞ | SM | 0/634 | 13/841 | 87/1409 | 3.58 | 3.47 | 3.47 |
| KA-LJ | FB | 2/243 | 7/263 | 34/433 | 3.17 | 3.05 | 2.33 |
| KA-LJ | SM | 0/207 | 6/263 | 36/429 | 3.49 | 3.34 | 2.70 |
<!-- /participation -->

The bins include their left edge and exclude their right edge. No retained FB or SM modes fall exactly on those boundaries. For IPL-12 the two upper cuts coincide. For KA-LJ ($N=1000$), $N\,PR\le300$ means $PR\le0.30$. The stricter $PR\le0.20$ cut removes 320 of 939 wider-window FB modes there and reduces the fitted exponent from 3.17 to 2.33. Removing high-participation modes can select against the high-frequency part of the window. These refits illustrate selection sensitivity, with no inference about a phonon-corrected exponent.

Varying the **lower** participation cut to $N\,PR>1+\varepsilon$ for $\varepsilon=0.5,1,2,5,10$ moves primary FB/SM estimates by at most 0.27 relative to $\varepsilon=1$ (`pr_sensitivity` in the [summary](data/summary_analysis.json)).

**Narrower windows.** The next fits start at $0.01\,\omega_0$. Each list gives $\mathrm{AIC}_{\rm fixed}-\mathrm{AIC}_{\rm free}=2(\ell_{\rm free}-\ell_{\rm fixed})-2$ for fixed $\beta=3,4,5,6.5$ in that order. These compare a fixed slope with a one-parameter fit *within the same sample*. The working likelihood treats modes as independent, so the AIC differences are descriptive. They do not provide parent-calibrated significance levels.

<!-- lower -->
| Model | Class | β to 0.35 (n) | ΔAIC at 0.35 | β to 0.45 (n) | ΔAIC at 0.45 |
| --- | --- | ---: | ---: | ---: | ---: |
| polynomial | FB | 4.68 (70) | +5.7, -0.9, -1.8, +3.9 | 4.29 (263) | +16.9, -1.2, +2.3, +33.9 |
| polynomial | SM | 5.05 (48) | +5.2, -0.4, -2.0, +0.4 | 4.32 (187) | +11.9, -1.3, +0.8, +22.8 |
| m=2 | FB | 3.94 (34) | -0.6, -2.0, -0.6, +4.9 | 4.12 (127) | +5.2, -1.9, +1.3, +19.0 |
| m=2 | SM | 7.10 (20) | +6.0, +2.0, -0.4, -1.9 | 5.09 (92) | +12.2, +1.3, -2.0, +2.3 |
| m=∞ | FB | 4.80 (150) | +16.3, +1.1, -1.8, +8.8 | 3.84 (463) | +14.0, -1.5, +20.8, +100.8 |
| m=∞ | SM | 5.24 (108) | +16.5, +2.9, -1.8, +1.9 | 4.22 (374) | +22.4, -1.3, +5.5, +53.5 |
| KA-LJ | FB | 5.18 (44) | +5.3, -0.1, -2.0, -0.2 | 4.04 (150) | +5.4, -2.0, +2.9, +25.3 |
| KA-LJ | SM | 7.96 (33) | +14.7, +7.3, +2.7, -1.0 | 5.01 (127) | +16.5, +2.1, -2.0, +4.7 |
<!-- /lower -->

SM fits steepen in all four models when the upper limit is reduced from 0.50 to 0.35. With such limited counts this does not resolve the limiting law. For example, the KA-LJ SM fit has 33 modes up to 0.35 and 207 up to 0.50. The [window and AQS plot](figures/fig4_windows_and_aqs_branches.png) sweeps the upper limit while keeping the lower limit at 0.01.

### 3.5 Additional stability selections

The bulk modulus $K$, shear modulus $G$ and pressure $p$ below are FB means. Negative counts use the linear and VP shear blocks defined in §2.2. The last two columns give fractions of AQS-tested states.

<!-- stability -->
| Model | K | G | p | FB lin5− | FB VP5− | SM VP5− | AQS | ST_PT | SF_PF |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| polynomial | 18.78 | 3.80 | 2.31 | 1/360 | 2/360 | 0/360 | 144 | 41.0% | 22.2% |
| m=2 | 19.09 | 3.84 | 2.17 | 0/216 | 0/216 | 0/216 | 72 | 56.9% | 11.1% |
| m=∞ | 20.60 | 3.72 | 1.59 | 1/360 | 3/360 | 0/360 | 144 | 23.6% | 29.2% |
| KA-LJ | 68.30 | 16.63 | 0.66 | 0/168 | 0/168 | 0/168 | 36 | 27.8% | 27.8% |
<!-- /stability -->

The VP criterion flags two polynomial and three $m=\infty$ configurations at fixed box. Within each of those two models the linear criterion flags just one. These five cases provide too few examples to estimate an unstable-subset tail. Ordering the IPL-12 samples by increasing FB $\mathcal F_>(0.50)$ gives $m=2$, polynomial, $m=\infty$. The fraction true under both shears falls across these three samples and the fraction fictitious under both rises. KA-LJ breaks both orderings. These fractions do not establish a monotonic law or causal mechanism.

<!-- selections -->
| Model | Class | Configs | $10^4\mathcal F_{>}$ | $10^4\mathcal F_{<}$ | Primary β [95% CI] (modes) | Wider β [95% CI] (modes) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| polynomial | EH_lin5+ | 359 | 2.502 | 0.105 | 3.83 [3.47, 4.24] (404) | 3.56 [3.37, 3.82] (1826) |
| polynomial | EH_VP5+ | 358 | 2.497 | 0.106 | 3.89 [3.48, 4.37] (402) | 3.58 [3.38, 3.83] (1822) |
| polynomial | ST_PT | 59 | 1.960 | 0.038 | 4.03 [2.91, 5.80] (52) | 3.85 [3.53, 4.24] (274) |
| polynomial | SF_PF | 32 | 2.919 | 0.139 | 3.80 [2.42, 6.12] (42) | 3.46 [2.96, 4.09] (183) |
| m=2 | EH_lin5+ | 216 | 2.152 | 0.041 | 3.97 [3.53, 4.56] (209) | 3.87 [3.62, 4.14] (1069) |
| m=2 | EH_VP5+ | 216 | 2.152 | 0.041 | 3.97 [3.53, 4.56] (209) | 3.87 [3.62, 4.14] (1069) |
| m=2 | ST_PT | 41 | 2.061 | 0.000 | 4.83 [3.35, 8.25] (38) | 4.30 [3.39, 5.56] (192) |
| m=2 | SF_PF | 8 | 2.224 | 0.000 | 2.00 [1.34, 4.25] (8) | 3.52 [2.81, 4.50] (46) |
| m=∞ | EH_lin5+ | 359 | 4.571 | 1.400 | 3.69 [3.45, 3.93] (738) | 3.21 [3.13, 3.31] (2940) |
| m=∞ | EH_VP5+ | 357 | 4.566 | 1.401 | 3.74 [3.51, 3.97] (733) | 3.23 [3.15, 3.32] (2926) |
| m=∞ | ST_PT | 34 | 4.120 | 1.504 | 3.60 [2.62, 4.71] (63) | 3.31 [2.96, 3.75] (273) |
| m=∞ | SF_PF | 42 | 4.659 | 1.218 | 3.16 [2.45, 4.09] (88) | 3.07 [2.86, 3.34] (346) |
| KA-LJ | EH_lin5+ | 168 | 4.826 | 0.000 | 3.81 [3.32, 4.38] (243) | 3.17 [3.00, 3.36] (939) |
| KA-LJ | EH_VP5+ | 168 | 4.826 | 0.000 | 3.81 [3.32, 4.38] (243) | 3.17 [3.00, 3.36] (939) |
| KA-LJ | ST_PT | 10 | 4.004 | 0.000 | 3.24 [2.11, 5.27] (12) | 3.27 [2.90, 3.87] (53) |
| KA-LJ | SF_PF | 10 | 5.672 | 0.000 | 2.61 [1.31, 4.76] (17) | 2.57 [2.11, 3.24] (58) |
<!-- /selections -->

The EH selections overlap almost completely with FB. The AQS intersections have only 8–59 configurations from 6–18 parents. Their uncertainties can be much larger than those of the primary FB/SM contrasts. The [pairwise table](data/pairwise.csv) includes all six pairs for each of these four selections as well as FB and SM. For these four additional selections all 24 primary-window difference intervals include zero. The smallest nominal KS $p$ among them is 0.172 for $m=2$ versus KA-LJ in `ST_PT`. Intervals for these exploratory subsets are conditional on the parents represented in the subset. We discard bootstrap fits with fewer than five modes and pair the remaining draws in order up to the shorter list.

### 3.6 Finite-size check

At $N=3000$ the polynomial and $m=\infty$ samples each have three parents and four segments per parent. Both use 4,000 preparation steps and 100-step segments with the corrected swap algorithm. At $y=0.50$ the filtered counts (FB, SM) are (7, 5) for polynomial and (17, 15) for $m=\infty$. The corresponding $\mathcal F_>$ values are $(6.48,4.63)\times10^{-5}$ and $(1.57,1.39)\times10^{-4}$.

The [same analysis at this size](data/pairwise.csv) gives polynomial minus $m=\infty$ differences of $-2.36\,[-4.79,-0.49]$ in FB and $+5.84\,[+4.40,+6.77]$ in SM on $[0.01,0.50]$. These nominal intervals exclude zero in opposite directions. On $[0.05,0.70]$ they give $+0.05\,[-0.65,+0.77]$ in FB and $+2.16\,[+0.22,+6.68]$ in SM. These estimates are fragile. With three parents each model has at most $3^3=27$ ordered bootstrap samples, including permutations, and draws with fewer than five modes are dropped. The polynomial SM fit at 0.50 uses exactly five modes before resampling. This check cannot resolve a size trend. The contrasts in §§3.1–3.5 refer exclusively to $N=1500$ IPL-12 and $N=1000$ KA-LJ.

## 4. Literature comparison

**Fixed-box baseline.** [Mocanu et al., arXiv:2609.12665v2, caption to Fig. 8, p. 7](https://arxiv.org/pdf/2609.12665v2#page=7) already report similar frequency dependence below $\omega_0$ for the three **fixed-box IPL-12** models (polynomial, $m=2$, $m=\infty$). At $N=1500$, $T_p=0.10$, $\varepsilon=1$, the caption describes a window-dependent effective slope between four and five in the filtered cumulative scaling plot and a level about twice as high for $m=\infty$. Their panels divide the cumulative fraction by fourth and fifth powers of $\omega/\omega_D$, with $\omega_D$ the Debye frequency. Here $\beta$ parametrizes the density fitted in units of $\omega_0$. Similar dependence need not imply equality on every subinterval. The three-model FB comparison serves as a baseline here. **The extension of the exponent comparison relative to Fig. 8 is limited to the additional stability classes (extended-Hessian selections, SM and AQS branches) and the separate KA-LJ model.**

[Chakraborty et al.](https://arxiv.org/html/2412.06475v1) ([journal article](https://doi.org/10.1063/5.0279200)) studied shear stability and elastic branches, reporting a steeper, approximately $\omega^{6.5}$ spectrum after shear relaxation. Their 3D KA-LJ systems were prepared at zero pressure. Our KA-LJ states are at fixed density, with a nonzero mean pressure and a strong dependence of the SM fit on the window. [Lerner and Bouchbinder](https://arxiv.org/abs/2405.07851v2) tested heterogeneous-elasticity predictions in finite-dimensional glasses. Their [two-dimensional study](https://arxiv.org/abs/2208.05725v2) emphasizes preparation and size dependence. The [mean-field analysis of Pettinari, Lerner and Düring](https://arxiv.org/abs/2611.27564v1) distinguishes the glassy phase from its boundary. It cannot settle this finite-dimensional comparison.

[Schirmacher et al.](https://arxiv.org/abs/2310.02983v1) and their [follow-up](https://arxiv.org/abs/2509.04988v3) motivate examining the interaction cutoff and weak pair stresses. Using the first FB endpoint of each parent, log-log fits of $p(|\sigma_{ij}|)\propto|\sigma_{ij}|^{-\alpha}$ over $[10^{-5},10^{-2}]$ give $\alpha=0.40,0.44,0.61$ for polynomial, $m=2$, $m=\infty$. A fixed $\beta=3$ fit to the $m=\infty$ primary window costs 14.4 (FB) or 33.4 (SM) in the descriptive AIC comparison. This is a comparison in the chosen window. It does not test an asymptotic mechanism. The [stress and coupling plot](figures/fig3_stress_and_shear_coupling.png) omits KA-LJ from the stress histogram because the original pair buffer was exceeded. Its second panel shows the median of $\|g_\alpha\|^2/(2VG\omega_0^2)$ in bins with at least ten modes, where $g_\alpha=H_{rs}^{T}\mathbf e_\alpha$ uses the five shear coordinates. Couplings are scaled per configuration. They are descriptive and cannot identify the cause of a negative direction by themselves.

## 5. Numerical checks and reproduction

**Numerical precision.** `run_factorial.py` uses shift-invert diagonalization with translations projected out. It stored 45 modes per primary state (55 for $m=\infty$), with a zero frequency recorded for eigenvalues $\le10^{-14}$. Force tolerances are targets. The largest recorded force norms were $5.01\times10^{-6}$ in FB and $7.31\times10^{-7}$ in SM, both for $m=\infty$. One SM state there exceeded the $10^{-9}$ deviatoric stress target. The main analysis retains the posted samples under the stability criteria in §2.2. As a sensitivity check, excluding records with force norm above $10^{-9}$ or, for SM, deviatoric stress above $10^{-9}$ removes 12 FB and 6 SM states. The largest change in any individual FB or SM point estimate across the two reported windows is below 0.041 ([residual check](data/window_checks.json)).

In [paired force-tolerance checks](data/tol_convergence.json) at $N=1500$, 48 states per model were minimized with targets $10^{-10}$ and $10^{-12}$. The median over states of the maximum relative change across the lowest 15 positive frequencies was $2.13\times10^{-10}$ for polynomial and $5.21\times10^{-10}$ for $m=\infty$. All VP shear classifications agreed. The [AQS step check](data/aqs_dg_convergence.json) compares $0.002$ with $0.0005$ on 36 states per model. Simple and pure classifications agreed for both models on that check. These comparisons address numerical errors in the selected runs. The swap and mixing uncertainties remain.

**Box-deformation check.** To compare with the VP stiffness even when the FB stress is anisotropic, [test_validate.py](test_validate.py) uses the same volume-preserving symmetric xy deformation $F(t)=(I+tE_5)/\det(I+tE_5)^{1/3}$ in the relaxed finite difference. The second derivative at zero includes the $-pV$ term because $F''(0)=I/3$. A simple shear path can give a different curvature in a prestressed sample. Differencing the relaxed work rate per volume $\sigma:F'F^{-1}$ and dividing by two gives the shear modulus in the chosen normalization. At $N=128$ the largest absolute deviation from the Schur value over the four models and an auxiliary $m=4$ test was $1.73\times10^{-3}$, $1.73\times10^{-5}$ and $1.85\times10^{-7}$ for step sizes $10^{-4},10^{-5},10^{-6}$, respectively ([output](data/validation.txt)). This check changes no archived frequencies.

**Reproducing the tables.** Run these commands in the folder containing this document with Python 3, NumPy, SciPy and Matplotlib installed.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 analyze_factorial.py
python3 verify_windows.py --write
python3 make_tables.py
python3 make_tables.py --check
```

[analyze_factorial.py](analyze_factorial.py) reads the six archived `.npz` files in `data/` and uses [stats_tools.py](stats_tools.py) for fits, intervals and nominal tests. It regenerates [summary_analysis.json](data/summary_analysis.json) and Figures 1–4. [verify_windows.py](verify_windows.py) checks all 160 pairwise rows using the six mode files. It also checks the paired convergence records. With `--write` it saves the 50,000-draw results for the 24 main comparisons and the participation and residual diagnostics. Without arguments it checks these against the saved values. [make_tables.py](make_tables.py) renders Figure 5, the numerical tables, the `pairwise` field of [result.json](result.json) and [pairwise.csv](data/pairwise.csv). Use `make_tables.py --check` to check the tables, CSV and numerical contrasts against the saved summary. Unavailable estimates are `null` in JSON and empty in CSV. For example, only two modes pass the $[0.01,0.45]$ cut in polynomial SM at $N=3000$, below the five-mode minimum. The one-sample KS reference values in `summary_analysis.json` additionally ignore estimation of the fitted exponent.

**Simulation provenance.** The recorded run arguments are stored as JSON in the `meta` field of each archive. The C++ engine, [simulation driver](run_factorial.py), [extra checks](run_extra_checks.py), [dynamics calibration](calibrate_dynamics.py) and [calibration data](calibration.json) document the preparation and numerical tests. Reproducing the statistical results uses the archived frequencies, participation ratios and configuration records. Fresh simulations with the corrected engine will sample different $N=1500$ IPL-12 parents.

**Trajectory spot check.** [replay_archive.py](replay_archive.py) reruns the first segment of parent 0 in each archive with one worker, omitting AQS. For the three primary IPL-12 archives only, it reconstructs the historical swap order in an isolated build. The other archives use the supplied engine unchanged. All 12 checked states (one FB and one SM per archive) matched at stored precision in energy per particle, $K$, $G$, $p$, $\omega_0$, frequencies and participation ratios ([comparison](data/replay_check.json)). This check covers a single endpoint per archive. It does not measure the sampling bias. Individual trajectories can vary across compiler and hardware combinations.

The optional command below creates a new `replay/` directory, including `comparison.json`. It requires a C++17 compiler with OpenMP.

```bash
python3 replay_archive.py --models poly m2 minf kalj poly3000 minf3000
```

The small finite-difference checks are optional. From the same directory run

```bash
g++ -O3 -march=native -std=c++17 -fopenmp -shared -fPIC qlm_engine.cpp -o libqlm.so
python3 test_validate.py
```

**Remaining question.** To distinguish an interaction-dependent asymptote from differing mode populations and crossover ranges requires comparable preparation with controlled equilibration, a way of separating mixed acoustic modes, and enough independent samples to resolve successively lower frequencies at several sizes in each stability class.

