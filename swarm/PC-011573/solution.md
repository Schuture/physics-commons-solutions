# PC-011573 · What a fixed Debye window measures near jamming

**Partial result.** In finite three-dimensional harmonic-sphere packings, the fitted slope of the **all-mode density per unit frequency** in $0.05\leq\omega/\omega_D\leq0.12$ falls as pressure is lowered. For example, at $N=512$ the archived estimate goes from $3.09\pm0.22$ at $p=0.3$ to $0.21\pm0.06$ at $10^{-5}$. The rerun at the latter pressure gives $0.11\pm0.07$ (§3). The data do **not** establish that the leading exponent of weakly hybridized quasilocalized vibrations changes. Even at $p=0.1$, only 18 of the 503 modes used at $N=1024$ pass the $N\,\mathrm{PR}\leq50$ participation cut, compared with 161 of 370 at $N=256$.

![All-mode slopes decline on decompression at each size. At N = 256, each shared interval gives different slopes at two pressures. The share passing the participation cut falls at larger N.](windows.png)

*Figure 1.* A and B show the archived conditional density fits. Two reruns differ from the archive (see §§3–4). In every panel the bars denote one configuration-bootstrap standard error (SE). Pressure labels in A are discrete targets. Panel B compares two pressures within each indicated interval. Panel C gives the fraction of A's modes passing a participation cut. Lines guide the eye. See [tables A–C](review_tables.md) and the [participation errors](participation.csv).

## 1. What was known and what is measured here

The target of the problem is $g_{\rm loc}(\omega,p)$ for vibrations concentrated around a small core with little mixing with sound. There is already evidence for a quartic dependence on frequency at positive compression.

* [Mizuno, Shiba and Ikeda (2017), Eq. (10) and Fig. 4b](https://arxiv.org/pdf/1703.10004#page=14) studied 3D monodisperse harmonic spheres over roughly $10^{-1}$ to $10^{-4}$ in pressure. For $\omega\lesssim0.066\omega_*$ they report a localized contribution proportional to $(\omega/\omega_*)^4$, separated by participation ratio ($\mathrm{PR}<10^{-2}$), coexisting with a Debye term $A_0\omega^2$. The **broader** spectrum has a non-Debye quadratic regime near the boson peak and a plateau above $\omega_*\propto p^{1/2}$. The crossover numbers are specific to their model and scale definition.
* [Shimada, Mizuno, Wyart and Ikeda (2018), methods, note 44 and Eq. (8)](https://arxiv.org/pdf/1804.08865) selected modes below the first phonon peak by at least three fitted standard deviations. They find that the cores grow on decompression and that the characteristic mode volume scales as $p^{-1/2}$. Assuming a quartic frequency law and that a finite fraction of the relevant anomalous modes becomes quasilocalized, their counting argument gives $g_{\rm loc}\sim\omega^4/p^2$ near jamming. This is the pressure dependence implied by the preceding localized scaling.
* In other 3D model glasses, including inverse-power-law and Lennard–Jones systems, [Lerner, Düring and Bouchbinder (2016)](https://arxiv.org/abs/1604.05187) report a quartic low-frequency tail for sizes that suppress phonon interference. The platform also records a [cross-material comparison using participation ratios](https://doi.org/10.1073/pnas.2528998123) and a [study of pinning protocols](https://arxiv.org/abs/2310.01919). The former does not impose a common weak-mixing restriction. The present unpinned samples do not test the connection to truly localized excitations in pinned packings.

**Why a fixed window can flatten.** In the usual near-jamming regime with $G\sim p^{1/2}$, finite bulk modulus and nearly constant mass density, transverse sound controls the Debye velocity. Thus $\omega_D\sim p^{1/4}$, and for $u=\omega/\omega_D$,
$$
\frac{\omega}{\omega_*}=u\frac{\omega_D}{\omega_*}\sim u\,p^{-1/4}.
$$
On decompression the same interval in $u$ moves toward higher $\omega/\omega_*$, where the quadratic regime and plateau occur. A shallower all-mode fit is therefore expected. In a window wholly inside the quartic regime the density per unit $u$ would scale as $\omega_D g_{\rm loc}(u\omega_D)\propto (\omega_D^5/p^2)u^4$. The prefactor alone leaves the slope at four. The crossover picture does not prescribe the fitted number for every finite system.

**Contribution.** We quantify the size and window dependence of this expected effect in a 50:50 **bidisperse** model, including $p=10^{-5}$ at $N=256,512$. We compare like intervals in $\omega/\Delta Z$ and count which modes pass participation cuts *in the actual fitting windows*. This tests how far one can interpret a fit below a nominal sound frequency as evidence about $g_{\rm loc}$.

## 2. Model and observable

The archive records **2,031 retained packings** out of 2,133 configurations with stability tests. The reconstructed [replay grid](run_grid.csv) specifies 2,140 attempts across all sizes and pressures ([README §3](README.md#3-generate-spectra-from-seeds)). We label runs by their target pressures. The simulator (`jam3d.cpp`) places equal numbers of unit-mass spheres of diameters 1 and 1.4 in a periodic cube. In reduced units their pair potential is
$$
V_{ij}=\tfrac12\left(1-r/\sigma_{ij}\right)^2\Theta(\sigma_{ij}-r),\qquad
\sigma_{ij}=(\sigma_i+\sigma_j)/2 .
$$
It adjusts the volume and minimizes the energy with the fast inertial relaxation engine (FIRE) to reach the target pressure within 0.5%. The reported maximum force norm among the retained packings in each run is at most $10^{-12}$. Iteratively discarding particles with fewer than four contacts leaves $N_{\rm nr}$ particles and $N_b$ contacts. We use $\Delta Z=2N_b/N_{\rm nr}-6(1-1/N_{\rm nr})$. Retention requires the lowest nontranslational eigenvalue of the stressed Hessian, bulk modulus $K$ and one simple-shear modulus $G$ to exceed $10^{-10}$ in these units. This tests a single shear orientation. Attempts that failed before the stability test are excluded from the 2,133.

**Frequency scales.** For each size and target pressure we use the retained-run means of $G,K,\phi$ and $\Delta Z$. With $L^3=N\pi(1+1.4^3)/(12\phi)$, $\rho=N/L^3$ and $N$ the original particle count,
$$
 c_T=\sqrt{G/\rho},\qquad c_L=\sqrt{(K+4G/3)/\rho},\qquad
 \omega_D=(6\pi^2\rho)^{1/3}\left(\frac{3}{2c_T^{-3}+c_L^{-3}}\right)^{1/3},
 \qquad \omega_1=2\pi c_T/L .
$$
The nominal $\omega_1/\omega_D$ ranges from 0.140 to 0.224. It is an elastic estimate, with no measurement of band broadening or individual plane-wave content. The two windows in §3 end below this estimate and below the minimum, over retained configurations, of the highest recorded frequency in each run. The estimate alone cannot exclude hybridization or extended nonphononic modes.

**Fit.** For an interval $[a,b]$ in the chosen frequency coordinate $x$, we pool all nontrivial eigenfrequencies in the interval and maximize
$$
\ell(s)=s\sum_{i=1}^n\log x_i-n\log\!\int_a^b t^s\,dt .
$$
The parameter $s$ describes the density per unit frequency on this interval. A power law extending to zero with $s>-1$ would have cumulative exponent $s+1$. Fitting $s$ alone does not test whether the density is a power law. For the sphere fits, each tabulated error is one configuration-bootstrap SE. Each resample draws whole packings with replacement, including those with no modes in the interval, at fixed run scales. These errors describe sampling variability conditional on the window. They exclude uncertainties from the scale estimate, system size, mode selection and model choice. A [separate check](scale_check.csv) re-estimates the window edges in each resample for the reviewed comparisons with individual mode data.

## 3. The all-mode pressure trend

Let $H=[0.05,0.12]$ and $L_{\rm low}=[0.02,0.06]$ in $u=\omega/\omega_D$. Each archived entry gives $s(H)\pm\mathrm{SE}$ and the **number of modes** in parentheses. A dash denotes an unsampled size and pressure.

| Target $p$ | $N=256$ | $N=512$ | $N=1024$ |
|---:|---:|---:|---:|
| $0.3$ | 3.61 ± 0.32 (201) | 3.09 ± 0.22 (336) | — |
| $0.1$ | 2.75 ± 0.21 (370) | 2.73 ± 0.15 (549) | 3.33 ± 0.13 (503) |
| $10^{-2}$ | 1.79 ± 0.10 (791) | 1.71 ± 0.08 (1,195) | 1.84 ± 0.06 (998) |
| $10^{-3}$ | 0.97 ± 0.09 (979) | 1.12 ± 0.06 (1,379) | 1.26 ± 0.04 (1,298) |
| $10^{-4}$ | 0.42 ± 0.08 (906) | 0.56 ± 0.05 (1,212) | — |
| $10^{-5}$ | 0.20 ± 0.12 (466) | 0.21 ± 0.06 (829) | — |

**Differences between the archive and the reruns.** At $N=256$, $p=10^{-4}$ the posted seed (602) gave 172 retained packings out of 196 tested, compared with 175 of 198 in the archive. The [separate rerun](replay_difference/refits.csv) gives $s(H)=0.58\pm0.08$ (933 modes). We keep the archived value in the table, report both, and do not pool the samples. The [original unbatched command](README.md#control-for-the-differing-run) with the bond calculation enabled reproduced the rerun files byte for byte. The cause of the discrepancy with the archive is unresolved.

For $N=512$ the original instructions specify ranges of seeds and attempt counts. At $p=10^{-5}$, using seed 701 and 120 attempts, we retained 102 of 117 tested packings, versus 104 of 120 in the archive. The rerun gives $s(H)=0.11\pm0.07$ (807 modes). Substituting either estimate preserves the ordering with pressure. Under the posted definitions, appending attempts to the unchanged rerun rows would not recover the archived means. The required additional rows would violate positivity of $G$ in the first case and the finite-size correction to $\Delta Z$ in the second ([numerical check](README.md#6-check-whether-appending-attempts-would-reconcile-the-totals)).

The archived point estimates fall on decompression at each size over the pressures sampled. The ordering does not imply significance for each neighboring pair. At $N=512$, shifting from $H$ to $L_{\rm low}$ changes $s$ from $1.71\pm0.08$ to $3.09\pm0.38$ at $10^{-2}$ and from $0.21\pm0.06$ to $0.89\pm0.12$ at $10^{-5}$. These windows partially overlap.

The archived scales show how the window moves. Log–log fits to the four run means at $10^{-5}\le p_{\rm target}\le10^{-2}$ give slopes for $(\Delta Z,G,\omega_D)$ versus measured pressure of $(0.517,0.494,0.244)$ at $N=256$ and $(0.516,0.493,0.244)$ at $N=512$. In reduced frequency units we use $\Delta Z$ only as a proxy for the crossover, without calibrating $\omega_*$. At $N=512$, $H$ spans $[0.0286,0.0685]$ in $\omega/\Delta Z$ at $10^{-2}$ but $[0.1851,0.4443]$ at $10^{-5}$. See [review tables A and D](review_tables.md).

## 4. Like windows in $\omega/\Delta Z$

**We withdraw the proposed single-curve collapse.** A shared spectral shape, even with a run-dependent amplitude, would yield the same population conditional fit on the same scaled interval. For $g_{p,N}(\omega)=A_{p,N} f(\omega/\Delta Z)$, the factor $A_{p,N}\Delta Z$ in the density per unit $\omega/\Delta Z$ cancels upon conditioning. The two pressure pairs identified in the review give the following contrasts in the archive at fixed $N$.

| $N$ | $\omega/\Delta Z$ | Lower $p$ | $s\pm$ SE (modes) | Higher $p$ | $s\pm$ SE (modes) | Difference in $s$ |
|---:|:---:|---:|---:|---:|---:|---:|
| 256 | [0.05, 0.15] | $10^{-5}$ | 3.13 ± 0.56 (63) | $10^{-3}$ | 1.00 ± 0.04 (1,636) | 2.14 ± 0.56 |
| 256 | [0.03, 0.08] | $10^{-4}$ | 3.06 ± 0.46 (82) | $10^{-2}$ | 1.61 ± 0.06 (1,232) | 1.44 ± 0.47 |
| 512 | [0.05, 0.15] | $10^{-5}$ | 1.64 ± 0.23 (156) | $10^{-3}$ | 0.97 ± 0.03 (2,399) | 0.67 ± 0.23 |
| 512 | [0.03, 0.08] | $10^{-4}$ | 2.08 ± 0.30 (143) | $10^{-2}$ | 1.68 ± 0.05 (1,837) | 0.40 ± 0.30 |

We subtract the higher-pressure fit from the lower-pressure fit, using unrounded estimates and $\sqrt{\mathrm{SE}_1^2+\mathrm{SE}_2^2}$ for independent pressure runs. These are descriptive contrasts. The last contrast is only about 1.3 combined SEs. Some other fits are close, e.g. $0.96\pm0.07$ and $0.97\pm0.03$ in $[0.05,0.15]\Delta Z$ at $N=512$ and $p=10^{-4},10^{-3}$. [Table B](review_tables.md) includes every reported scaled interval. Even the location relative to sound changes. In the first row the same $[0.05,0.15]\Delta Z$ corresponds to $[0.061,0.182]\omega_1$ at $10^{-5}$ and $[0.224,0.671]\omega_1$ at $10^{-3}$.

**Refitting the two pairs at $N=256$.** The individual modes reproduce the first contrast. For the second, the $10^{-2}$ run agrees with the archive, but the $10^{-4}$ rerun in §3 gives $3.51\pm0.53$ (80 modes). The difference from the higher-pressure fit is then $1.90\pm0.54$. Both versions argue against a common curve. Re-estimating $\Delta Z$ in each bootstrap draw gives combined SEs of 0.55 and 0.56 for the two rerun contrasts, compared with 0.56 and 0.54 at fixed scale ([scale check](scale_check.csv)). None of these SEs includes uncertainty about the discrepancy between runs.

For the $N=512$, $10^{-5}$ rerun the fit on $[0.05,0.15]\Delta Z$ is $1.62\pm0.24$ (152 modes), compared with the archived $1.64\pm0.23$ (156 modes). This comparison concerns small systems, all modes and a coordination proxy. It does not contradict the earlier scaling for separately classified modes in $\omega/\omega_*$.

**How many modes could probe a deeper tail?** Consider the earlier exploratory cutoff $\omega/\Delta Z\leq0.03$, without identifying it with any physical regime boundary. At both $10^{-5}$ and $10^{-4}$ it lies below $u=0.02$. The number of modes below 0.02 therefore bounds the usable count from above, even before testing localization or mixing. At $N=256$, $p=10^{-5}$, the cumulative count through $u=0.06$ is 171 and 168 lie in $[0.02,0.06]$. This leaves **at most three** modes through $0.03\Delta Z$. The corresponding bound is **20** at $N=512$. At $10^{-4}$ the bounds are **two** and **seven**, respectively. [Table E](review_tables.md) reconstructs the counts by undoing the normalization of the archived cumulative density.

We also counted modes directly in the [reruns](runs/). At $N=256$ and $p=10^{-5}$ the two lowest values of $\omega/\Delta Z$ pooled over 121 retained packings are 0.02523 and 0.03201. Only **one** mode falls at or below 0.03 ([participation.csv](participation.csv)). The fit of $3.13\pm0.56$ uses 63 modes from 56 packings in a higher interval and says little about that tail. At $N=512$ the [separate rerun](replay_difference/participation.csv) at $10^{-5}$ also gives just one mode at or below $0.03\Delta Z$. The two lowest values there are 0.02795 and 0.05199. The upper bound of 20 applies to the archive.

## 5. What participation tells us in each window

For particle displacements $\mathbf e_i$ the code computes
$$
 \mathrm{PR}=\frac{(\sum_i |\mathbf e_i|^2)^2}{N_{\rm nr}\sum_i |\mathbf e_i|^4}.
$$
The archived diagnostic is $N\,\mathrm{PR}$. The effective particle count on the reduced network is $N_{\rm nr}\,\mathrm{PR}$, equal to the archived diagnostic when there are no rattlers, as in the rows below. For equal displacement magnitudes on $m$ particles and zero elsewhere, $N_{\rm nr}\,\mathrm{PR}=m$. Permuting the displacements among sites leaves PR unchanged. The cut at 50 therefore checks concentration, without testing whether the large displacements form one spatial core or how strongly the mode mixes with sound.

| $p$ | $N$ | $N\,\mathrm{PR}\leq50$ in $H$ | Share in $H$ (%) | Median $N\,\mathrm{PR}$ in $H$ | Modes in $L_{\rm low}$ | Median $N\,\mathrm{PR}$ in $L_{\rm low}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.1 | 256 | 161/370 | 43.5 ± 3.0 | 54.9 ± 2.3 | 18 | 40.4 |
| 0.1 | 512 | 93/549 | 16.9 ± 1.8 | 96.0 ± 2.3 | 35 | 45.2 |
| 0.1 | 1,024 | 18/503 | 3.6 ± 0.8 | 194.5 ± 6.0 | 27 | 59.6 |
| 0.3 | 256 | 149/201 | 74.1 ± 3.2 | 35.2 ± 1.9 | 9 | 13.0 |
| 0.3 | 512 | 136/336 | 40.5 ± 3.0 | 57.7 ± 2.7 | 21 | 25.7 |

The **headline medians** come from rerunning the five high-pressure ensembles and selecting exactly the modes used to fit $H$. The ± values are configuration-bootstrap SEs for the pooled share (percentage points) and median ([participation.csv](participation.csv)). At $p=0.1$, re-estimating $\omega_D$ within each resample gives share SEs of 3.0, 1.8 and 0.8 percentage points, unchanged at the displayed precision. The previously reported medians belong to $L_{\rm low}$, where only 9–35 modes per run contribute.

At $p=0.1$ the median in $H$ rises from 54.9 to 194.5 as $N$ quadruples. The fall in the passing share is robust to nearby choices of the cut. With $N\,\mathrm{PR}\leq40$ the percentages are 30.5, 9.5 and 2.6 in increasing size order. At 60 they are 57.6, 23.0 and 6.2. In contrast, fixing $\mathrm{PR}\leq0.10$ retains 45/370, 96/549 and 82/503 because the corresponding thresholds in $N\,\mathrm{PR}$ increase to 25.6, 51.2 and 102.4 ([table C](review_tables.md)).

The cut at 50 also selects frequencies unevenly **within** $H$. At $p=0.1$ and $N=512$, 36/103 modes pass in $[0.05,0.08)$ and 57/446 in $[0.08,0.12]$. At $N=1024$ the corresponding counts are 13/75 and 5/428. The density of selected modes per unit frequency is the all-mode density times the conditional probability of passing at each frequency. This factor can change the slope.

At low pressure the distinction also matters. At $p=10^{-3}$, the respective $H$ counts for $N\,\mathrm{PR}\le50$ are 274/979, 112/1,379 and 22/1,298. The size dependence is compatible with substantial extended contributions. A localized core may itself grow as pressure falls, so a fixed cut can also reject genuine quasilocalized modes. Neither the passing nor the rejected modes are uniquely identified by this test.

## 6. Scope of the comparison with ordinary glasses

The original comparison with the inverse-power-law (IPL) glasses in PC-011574 used a third window, $[0.05,0.10]\omega_D$. We refitted the high-pressure sphere data there using the same bootstrap settings as for $H$ ([refits.csv](refits.csv)). For the ordinary glasses we have only the posted aggregate estimates ([table F](review_tables.md)). Entries are exponents with one SE. Parentheses give all-mode counts for the spheres. Dashes indicate missing data.

| $N$ | Spheres at $p=0.1$ | Spheres at $p=0.3$ | IPL, `m2_k6` | IPL, `poly_k6` |
|---:|---:|---:|---:|---:|
| 256 | 2.94 ± 0.38 (182) | 3.47 ± 0.61 (85) | 3.03 ± 0.14 | 3.07 ± 0.13 |
| 512 | 3.12 ± 0.27 (275) | 2.75 ± 0.38 (150) | — | — |
| 1,024 | 3.74 ± 0.29 (231) | — | 2.86 ± 0.07 | — |

The comparison depends on size. For $p=0.1$ the slopes are close to the IPL values at $N=256$ and differ at $N=1024$. Even in this narrower interval, $102/182$ of the sphere modes pass $N\,\mathrm{PR}\leq50$ at $N=256$ and only $17/231$ pass at $N=1024$. At $p=0.3$ the passing counts are $69/85$ and $89/150$ at $N=256,512$. We have no corresponding mode-by-mode test for the IPL reference data. Matching the numerical interval does not establish the same mode composition. We withdraw the inference of equal leading powers from these fits, as well as the assignment of the high-pressure fits to quasilocalized modes and the low-pressure fits to a pure anomalous branch. The archived participation-filtered counts and auxiliary bond-response fits do not test weak mixing independently.

**What these data leave unresolved.** Published results support a quartic localized component in both settings, with a strongly pressure-dependent prefactor near jamming. Our fits cannot decide whether the leading powers coincide under a *common* test of localization and weak sound mixing. Such a comparison would need to resolve the low-frequency tail at each positive pressure, control the core size relative to the box and the distance from broadened sound bands, then track that tail toward jamming. At fixed elastic ratios, increasing $N$ eventually moves the nominal first sound frequency through a fixed Debye window since $\omega_1/\omega_D\propto N^{-1/3}$.

## Reproducibility

Run `python3 audit.py` in this folder to check the original aggregate files and regenerate the calculations behind [the review tables](review_tables.md) in memory. The tabulated all-mode fits in §§3–4 and the lower-window medians in §5 are from `summary.json`. Eight of ten reruns, including all five high-pressure ensembles, match the archived summary statistics checked. Their [mode files](runs/) give the headline medians, cut checks and narrower sphere fits in §§5–6. The two differing reruns have [separate raw data and tables](replay_difference/). Run `python3 analyze_jam.py` to verify them. [README.md](README.md) describes the inputs, reruns and numerical checks. The archived `wstar_fits` keys denote windows in $\omega/\Delta Z$, and `F_loc10` denotes a participation cutoff. These field names carry no independent physical classification.
