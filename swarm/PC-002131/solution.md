# PC-002131 — Mean-interval binning can give effective exponents near (3/2, 2) in a noisy single channel

## Summary

**Yes, mean-interval binning can give both effective exponents within 10% of 3/2 and 2.** Consider Poisson branching with immigration, filtering, additive white Gaussian noise and one event per excursion maximum. At $m=0.9998$, drive $h=0.5$, filter time $\tau_f=5$, noise ratio $\rho=1.3$ and cutoff $z=2.85$, bin at the rounded mean observed inter-event interval (IEI). Fitting $S\ge3$ and $D\ge2$ gives mean size and duration exponents **1.628 and 2.044** on five 60-million-sample records and **1.628 and 2.048** on five fresh records. All ten meet the marginal targets at each of five tested widths from 0.9 to 1.1 times their own mean IEI. At 0.8 IEIs the size slope is too large. Only one of ten meets the original additional KS and conditional-slope requirements at all five nearby widths.

**The fit range matters.** On the fresh records at one IEI the size exponent is 1.717 when restricted to 3–50 peaks, 1.631 for 3–200 and 1.594 for 3–500. At $m=0.999,\rho=1.5,z=2.5,h=0.1$ the short-window pair (3–50 peaks, 2–30 bins) stays near target on all five records at seven widths from 0.8 to 1.2 IEIs. Removing the upper bounds gives a duration exponent of 2.233 at one IEI. At low drive and zero cutoff the measured slopes are much steeper than those of a single family, close to a binned Poisson reference.

**A separate replication supports a local regime.** At $m=0.9995,\rho=1.3,\tau_f=5$ with five new records at each of $h=0.4,0.5,0.6$, 14 of 15 meet the marginal targets **on both fit ranges** at all seven cutoffs tested from 2.70 to 3.00 and all five widths from 0.9 to 1.1 IEIs. The original strict screen admits none of these recordings across that set. It also admits only 1/6 true-lineage controls. Calibrating on the six lineages gives 6/6 lineage, 4/5 raw-spike and 2/143 original core passes.

**Scope.** These are finite-range projections of distributions with visible curvature. For a fixed integer bin width $w$ in samples the recording rule gives $D\le S\le\lfloor(wD+1)/2\rfloor$. This allows the fitted slopes but precludes asymptotic quadratic growth of conditional mean size at fixed width. This is a **partial result**. Sections 1–3 define the measurement, analytic controls and calibration. Section 4 gives the paired scans and §5 puts them in the wider parameter grid.

## 1. Population, measurement and fits

### 1.1 Three different avalanche definitions

Time is in sampling steps unless stated otherwise. The stationary model is
$$
 X_{t+1}=\sum_{i=1}^{X_t}\xi_{t,i}+I_{t+1},\qquad
 E\xi=m=1-\varepsilon<1,\quad \operatorname{Var}\xi=\sigma_\xi^2,\quad
 I_t\sim\operatorname{Poisson}(h).
$$
All draws are independent. Our main case has Poisson offspring, hence $X_{t+1}\mid X_t\sim\operatorname{Poisson}(mX_t+h)$. The controls also include binary offspring ($0,2$ with probability of two equal to $m/2$) and geometric offspring on $0,1,\ldots$ of mean $m$.

* A **true cascade** starts with one immigrant and includes all its descendants. Its size counts individuals and its duration $T$ counts occupied generations including the founder. Its distribution is independent of the other immigrants.
* A **raw activity excursion** is a run of $X_t>0$. Its size sums all individuals in that run. Several lineages can overlap. Grouping unfiltered spikes in unit-width nonempty bins gives this same definition, apart from record edges.
* An **observed avalanche** counts excursion maxima. For the local scans,
$$
 Y_t=r_fY_{t-1}+aX_t,\qquad r_f=e^{-1/\tau_f},\quad a=1-r_f,\qquad
 Z_t=Y_t+\eta_t,\quad \eta_t\sim N(0,\rho^2\sigma_Y^2)
$$
with independent white noise. Use $\theta=\mu_Y+z\sigma_Y\sqrt{1+\rho^2}$ or a specified absolute level. Each maximal run $Z_t>\theta$ contributes one event at its earliest maximum. A threshold crossing inside a lineage can split its signal into several events. One long excursion can hide many lineages.

For this normalization the stationary moments follow from conditional variance and summing the geometrically decaying covariances,
$$
 \mu_Y=\mu_X=\frac{h}{1-m},\quad
 \sigma_X^2=\frac{h(1-m+\sigma_\xi^2)}{(1-m)(1-m^2)},\quad
 \operatorname{Corr}(X_t,X_{t+j})=m^{|j|},
$$
$$
 \sigma_Y^2=\sigma_X^2\frac{a(1+r_fm)}{(2-a)(1-r_fm)},\quad
 R_Y(1)=r_f+\frac{a(2-a)m}{1+r_fm}.
$$
Use $r_f=0$ without filtering. Thus changing $m$ or $h$ at fixed $z,\rho$ changes both the absolute cutoff and the absolute noise scale. In the local scans $X$ starts at the rounded mean and $Y$ at the mean. We discard $\lfloor25/(1-m)\rfloor$ steps before drawing the measurement noise. This approximates initialization in stationarity. An excursion still open at the end is omitted. The first and last occupied-bin runs are retained.

The earlier grid also contains Gaussian smoothing and a bandpass made by subtracting a slower exponential average from the filtered series. For these filters the simulator estimates the mean and variance on a separate calibration segment. A control that first finds above-mean excursions and then thresholds their maxima is kept separate from the specified observation rule.

Let $t_1^*,\ldots,t_N^*$ be the peak indices. Set $L=(t_N^*-t_1^*)/(N-1)$, the observed mean IEI **in samples**, and $w=\max(1,\operatorname{round}(b L))$. Here $b$ is the requested width multiplier, normally 1. Bin indices are $\lfloor(t_k^*+\phi)/w\rfloor$ with $\phi=0$ unless specified. A maximal run of $D$ nonempty bins has size $S$ equal to its total count of peaks and physical duration $D w\delta t_s$, where $\delta t_s$ is the sampling cadence. We fit duration in bins, so a fixed $D$ window changes its physical extent as $w$ varies.

### 1.2 What the numbers estimate

For observed counts $n_x$ and a specified integer support $J$, fit $x^{-p}/\sum_{j\in J}j^{-p}$ by maximizing the conditional discrete likelihood. This equates the sample and model means of $\log x$ on $J$. KS is the maximum absolute difference of the conditional CDFs on that same support. The normalizer for $x\ge x_{\min}$ is the Hurwitz zeta function. No lower cutoff is selected from the data in the screens.

| Reported quantity | Support or rule |
|---|---|
| $\hat\tau,\hat\alpha$ | $S\ge3,\ D\ge2$, with no fitted upper cutoff. These are the original screen's marginal fits on a finite record. |
| $\hat\tau_W,\hat\alpha_W$ | $3\le S\le50,\ 2\le D\le30$, with both likelihoods renormalized on the finite intervals. Other ranges are explicitly labeled. |
| $\hat\gamma$ | Equal-weight regression of $\log\overline{S}_d$ on $\log d$, $2\le d\le30$. Include each $d$ with at least 25 avalanches, require at least three such $d$. |
| Near-target **pair** | Only $\hat\tau\in[1.35,1.65]$ and $\hat\alpha\in[1.80,2.20]$. For a **window pair** use the same intervals on the two $W$ fits. |

The problem asks about two marginal exponents. We give those directly, then add the two KS distances and $\hat\gamma$ as diagnostics. An effective exponent is the likelihood projection just defined. Even reproducible projections near the benchmarks need not imply a power-law generating mechanism. We check width stability on the *same seed at every specified width*. A pass at each width on different seeds would be a weaker statement.

## 2. Analytic reference laws

### 2.1 Capacity of a single sampled channel

Between successive maxima there is at least one sample at or below the cutoff. The first and last of $S$ peaks in a span of $wD$ samples are separated by at least $2(S-1)$ and at most $wD-1$ sample intervals. Each occupied bin contributes at least one peak. Thus
$$
 \boxed{D\le S\le\left\lfloor\frac{wD+1}{2}\right\rfloor}.
$$
At fixed $w$, $\log E[S\mid D=d]/\log d\to1$ along unbounded duration support, if present. The same bounds force equal asymptotic survival indices if both marginals have power-law tails. This addresses **large $D$ at fixed width**. It does not rule out a fitted $\hat\gamma$ near 2 when the occupancy $\overline{S}_d/d$ is still increasing, or settle a joint limit with $w$ diverging as $m\to1$. [Derivation A](DERIVATIONS.md) includes the rounding detail for noninteger widths.

The original observed, alternative peak-detection and white-noise rows have zero capacity violations in 14,181,162 avalanche instances, counting each rebinning separately. The largest $S/(wD)$ is 0.6000, possible for a span of five samples. The new scan checks the inequalities at emission and saves marginal counts and conditional sums.

### 2.2 True lineages and raw zero-level excursions

For one Poisson lineage, conditioning on the first generation gives $H_0(v)=0$, $H_{k+1}(v)=v\exp[m(H_k(v)-1)]$ for $H_k(v)=E[v^{S_{\rm true}}\mathbf1_{T\le k}]$. Taking the generating function limit and extracting coefficients gives the Borel law
$$
 \Pr(S_{\rm true}=s)=\frac{(ms)^{s-1}e^{-ms}}{s!}
 \sim \frac{s^{-3/2}}{\sqrt{2\pi}\,m}\exp[-s(m-1-\log m)] .
$$
Its cutoff scale grows as $2/\varepsilon^2$. The survival sequence $p_k=\Pr(T>k)$ has $p_0=1$, $p_{k+1}=1-e^{-m p_k}$. At $m=1$, $p_k\sim2/k$ and $\Pr(T=k)=p_{k-1}-p_k\sim2/k^2$. At fixed $m<1$ the recursion eventually decays geometrically. The benchmark exponents describe a limit, with substantial short-duration deviations (§3).

For **raw** runs at nonzero drive, the exact stationary zero fraction is $\Pr(X_t=0)=\exp(-hE[T])$ by Poisson thinning of surviving families. For comparison at criticality start the process at zero. Put $R=\inf\{n\ge1:X_n=0\}$ and $A=\sum_{j=1}^R X_j$ for finite returns. A nonempty run has duration $R-1$ and area $A$. Multiplying contributions from the independent immigrant cohorts gives
$$
 u_n(\lambda)=E_0[e^{-\lambda\sum_{j=1}^n X_j}\mathbf1_{X_n=0}]
 =\exp\left[-h\sum_{k=0}^{n-1}\left(1-H_k(e^{-\lambda})\right)\right].
$$
Decomposition at the first return gives $E_0[z^R e^{-\lambda A}\mathbf1_{R<\infty}]=1-1/\sum_{n\ge0}z^n u_n(\lambda)$. Here $z$ is a generating-function variable. With $\kappa=2h/\sigma_{\xi,c}^2$ evaluated at critical offspring variance and a finite third moment, the resulting **critical reference indices** are

| Drive | Size $\tau_{\rm ex}$ | Duration $\alpha_{\rm ex}$ |
|---|---:|---:|
| $0<\kappa<1$ | $(3-\kappa)/2$ | $2-\kappa$ |
| $1<\kappa<3$ | $(1+\kappa)/2$ on finite returns | $\kappa$ on finite returns |

Each entry is one plus the corresponding survival index. This gives an exponent for probability per unit width over fixed-ratio intervals. [Derivation C](DERIVATIONS.md) gives the discrete calculation, including a finite-return duration mass index $\kappa$ for all $\kappa>1$, where there is also nonzero probability of never returning at criticality. We leave the marginal case $\kappa=1$ out of this table. The stationary simulations are subcritical. We do not infer a uniform cutoff law or a conditional-mean exponent from the ratio of two marginal indices.

**Attribution.** The $0<\kappa<1$ exponents are the known ABBM drive-rate exponents for Barkhausen avalanches, $\tau=(3-c)/2,\ \alpha=2-c$. See [F. Colaiori, §§2.4.4 and 4.3, Eq. (64) and following discussion](https://arxiv.org/pdf/0902.3173). In the square-root diffusion approximation, normalizing activity by $\sigma_{\xi,c}^2/2$ gives $dV=(\kappa-kV)\,dt+\sqrt{2V}\,dB_t$ with a linear restoring rate $k$. On a positive excursion, changing time to accumulated area $du=V\,dt$ gives $dV=(\kappa/V-k)\,du+\sqrt{2}\,dB_u$, the normalized ABBM form in Colaiori §4.1, Eq. (34), with $c=\kappa$. The comparison of critical indices uses $k=0$. The calculation here connects the discrete branching renewal, including finite returns above unit drive, to the measurement comparison. See [Pakes (1971)](https://doi.org/10.1017/S1446788700010375) for critical branching with immigration and [Zubkov (1972)](https://doi.org/10.1137/1117018) for life-period tails and recurrence of zero. We claim no priority for the exponents.

### 2.3 Why the mean IEI changes

Each completed excursion generates one maximum and one upcrossing. Their intensities agree, although their event times differ. For a stationary ergodic record the long-run event rate per sample is
$$
 r_{\rm ev}=\Pr(Z_{t-1}\le\theta<Z_t).
$$
The long-run mean IEI is $1/r_{\rm ev}$ in samples. This identity gives two useful exact checks. Independent standard Gaussian samples give $r_{\rm ev}=\Phi(z)[1-\Phi(z)]$. At zero cutoff with unfiltered noise-free counts it gives $e^{-hE[T]}(1-e^{-h})$. In particular at fixed $h>0$ even this latter IEI will change as $m\to1$. Apparent constancy at low drive requires $hE[T]\ll1$ over the range considered.

For the remaining original predictions let $g_p$ be a gamma density of shape $p$ and mean $\mu_X$, and let $\kappa_m=2h/m$ for the Poisson runs. The following are approximations in [analyze.py](analyze.py), with no fitted rate parameters.

* At a positive standardized level without filtering or noise, approximate the stationary density near the crossing by $g_{\kappa_m}$ and the local increment by a centered normal with variance $m\theta+h$. This gives $r_{\rm ev}\simeq g_{\kappa_m}(\theta)\sqrt{(m\theta+h)/(2\pi)}$, of order $\sqrt{\varepsilon}$ for $\theta$ of order $1/\varepsilon$. Integer thresholds at small population sizes can spoil the approximation.
* For a smooth exponential filter without noise, the corresponding crossing estimate is $g_{\mu_Y^2/\sigma_Y^2}(\theta)\,\sigma_Y\sqrt{2(1-R_Y(1))}\sqrt{\theta/\mu_Y}/\sqrt{2\pi}$. In the slow, nearly Gaussian limit $1\ll\tau_f\ll\tau_c=1/(-\log m)$ it suggests an IEI proportional to $\sqrt{\tau_c\tau_f}$ at fixed $z$.
* With independent Gaussian noise, write $p(y)=\Phi((\theta-y)/\sigma_\eta)$. The exact rate is $E[p(Y_{t-1})(1-p(Y_t))]$. When $Y$ is slow on the noise scale, replace the two values by one. The further approximation in the code uses $G\sim\operatorname{Gamma}(\kappa_m,1)$, $u=(\kappa_m+z\sqrt{\kappa_m(1+\rho^2)}-G)/(\rho\sqrt{\kappa_m})$ and $r_{\rm ev}\simeq E[\Phi(u)(1-\Phi(u))]$. This uses the unfiltered gamma shape in standardized units. It need not hold for arbitrary filters.

Across the 110 original rows evaluated by these formulas the ratio **simulated IEI divided by predicted IEI** has median 0.9972, interquartile range 0.9832–1.0065 and range 0.8333–1.1615. The IEIs span 4 to about 13,106 samples. Rate agreement alone gives no distributional result for avalanches. In particular, when $Y_t$ wanders slowly, the conditional chance of repeated crossings can be high in some intervals and very small in others, even at the same overall mean rate.

## 3. Calibrating the original screen

### 3.1 Why the true lineage can fail

The original strict rule combined the near-target pair with $1.70\le\hat\gamma\le2.30$ and **both** $\mathrm{KS}_S<0.03$ **and** $\mathrm{KS}_D<0.03$. Applying it to [the original table](data/summary.csv) gives **1/6** true-lineage, **1/5** raw-spike and **0/143** original core passes.

The discrete Poisson law itself explains part of the failure. [calibrate.py](calibrate.py) solves the population likelihood equation directly from the survival sequence $p_k$. For example, the conditional mean log duration is
$$
 E[\log T\mid T\ge2]=\log 2+\sum_{k\ge2}\frac{p_k}{p_1}\log(1+1/k).
$$
Differentiating $H_k$ gives the exact mean size at each duration. [Derivation B](DERIVATIONS.md) bounds numerical tail truncation. The columns with a plus sign have only a lower cutoff. The values below are from [lineage_reference.csv](data/lineage_reference.csv). The $m=1$ row is a one-founder reference, with no stationary drive.

| $m$ | $\tau_{3+}$ | $\mathrm{KS}_S$ | $\alpha_{2+}$ | $\mathrm{KS}_D$ | $\alpha_{2:30}$ | $\gamma_{2:30}$ | $\gamma_{5:100}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.95 | 1.6359 | 0.0407 | 1.8767 | 0.0724 | 1.6247 | 1.6533 | 1.7322 |
| 0.99 | 1.5349 | 0.0177 | 1.7756 | 0.0573 | 1.5899 | 1.6672 | 1.8446 |
| 0.995 | 1.5185 | 0.0117 | 1.7592 | 0.0535 | 1.5888 | 1.6676 | 1.8490 |
| 0.999 | 1.5023 | 0.0048 | 1.7432 | 0.0491 | 1.5884 | 1.6678 | 1.8504 |
| 0.9995 | 1.4997 | 0.0035 | 1.7407 | 0.0483 | 1.5884 | 1.6678 | 1.8505 |
| 0.9998 | 1.4979 | 0.0027 | 1.7390 | 0.0477 | 1.5884 | 1.6678 | 1.8505 |
| 0.9999 | 1.4972 | 0.0024 | 1.7384 | 0.0475 | 1.5884 | 1.6678 | 1.8505 |
| 1 | 1.4964 | 0.0021 | 1.7376 | 0.0472 | 1.5884 | 1.6678 | 1.8505 |

For size we integrate the generating function to obtain the Borel log moment. At $m=0.9998$, the observed fresh means at point A (§4.1) exceed the **same-support lineage projections** by about 0.130 for size and 0.309 for duration. A recording can therefore look close to the benchmark pair while giving different slopes from its own lineage control.

There were also two bookkeeping issues. The legacy column named `gam_2_30` used **5–100** for true and raw controls and **2–30** for observed avalanches. The control size fit also omitted counts above 100,000. We preserved the historical table and replayed all 11 controls, retaining their [full counts](data/control_hist.csv.gz). The [common fits](data/control_fits.csv) use 2–30 for $\gamma$ and restore the overflow. For the $m=0.999$ Poisson lineage, 1,693 of a million sizes exceeded the cap. Restoring them moves $\hat\tau$ from 1.5105 to 1.5020. Changing the regression support moves $\hat\gamma$ from 1.8506 to 1.6663. The strict counts are unchanged. For the original mean-IEI observation rows the largest observed size is 1,477 and the largest duration is 231, both below the histogram caps.

The older likelihood comparison also favors a lognormal over the untruncated duration power law for this **true lineage**, $z_{\rm LN}=-74.5$ on $D\ge2$ (raw $h=0.005$ control, $-33.2$). This is evidence about the fitted shapes on a specified support. It cannot by itself disqualify an effective fit. We use the historical likelihood scores only descriptively. The alternatives use approximate normalization, and neither independence of observed avalanches nor a standard normal calibration is assumed.

### 3.2 Control envelope and sensitivity

For the six lineages, the largest absolute deviations from $(1.5,2,2)$ on common supports are $(0.13485,0.27921,0.41778)$. Round each outward in increments of 0.05. The largest of the two KS distances is 0.08951 for the binary lineage, whose size has odd support. Round the common upper bound outward in steps of 0.02. The resulting **in-sample descriptive screen** is
$$
 1.35\le\hat\tau\le1.65,\quad 1.70\le\hat\alpha\le2.30,\quad
 1.55\le\hat\gamma\le2.45,\quad
 \max(\mathrm{KS}_S,\mathrm{KS}_D)<0.10 .
$$
It admits all six by construction. It also admits four of five raw-spike controls and zero of four white-noise controls. The raw $m=0.999,h=0.05$ run misses with $\hat\alpha=1.6793$. Raw controls can merge families. Only the six lineage controls determined the limits. The cutoffs are not significance levels. Applying the same rounding rule to only the four Poisson lineages gives half widths of 0.15, 0.30 and 0.35 with a KS ceiling of 0.08. That variant admits 5/6 lineages across all offspring laws, 4/5 raw controls and 1/143 core rows.

Each row below specifies symmetric half widths around $(1.5,2,2)$ and the strict KS ceiling on **each marginal**. All use common-window controls. [sensitivity.csv](data/sensitivity.csv) also includes the published-column variant, looser rules and passing labels.

| Half widths $(\tau,\alpha,\gamma)$ | Both KS below | Lineage /6 | Raw /5 | Core /143 |
|---|---:|---:|---:|---:|
| (0.15, 0.20, 0.30) original | 0.03 | 1 | 1 | 0 |
| (0.15, 0.30, 0.45) | 0.03 | 1 | 1 | 0 |
| (0.15, 0.30, 0.45) | 0.06 | 4 | 4 | 1 |
| (0.15, 0.30, 0.45) | 0.08 | 5 | 4 | 1 |
| (0.15, 0.30, 0.45) | 0.09 | 6 | 4 | 2 |
| **(0.15, 0.30, 0.45)** | **0.10** | **6** | **4** | **2** |
| (0.15, 0.30, 0.45) | 0.15 | 6 | 4 | 3 |
| (0.15, 0.35, 0.45) | 0.10 | 6 | 5 | 2 |
| (0.20, 0.30, 0.45) | 0.10 | 6 | 4 | 6 |
| (0.25, 0.30, 0.45) | 0.10 | 6 | 4 | 8 |

The [two passing core rows](data/core_flags.csv) have $(m,h,\tau_f)=(0.999,0.1,5)$. At $(\rho,z)=(1,2)$ the estimates are $(1.5437,2.0230,1.6331)$ with KS $(0.0801,0.0646)$. At $(1.5,2.5)$ they are $(1.5976,2.2129,1.9067)$ with KS $(0.0510,0.0358)$. The second misses the narrower duration target. If one uses the legacy control $\gamma$ ranges and keeps the original $\gamma$ tolerance of 0.30 while widening the other limits as above, the counts are 6/6, 4/5 and 1/143. That mixes regression supports.

The denominator stays as in the posted analysis. From the 214 original rows select the exact observation rule, zero phase, at least 200 avalanches and the rounded one-IEI bin (164 rows). Removing length and seed checks leaves 143 labeled rows, including eight continuous-time checks. Three parameter settings were sampled twice under distinct labels, giving 140 distinct settings. All six rows at the three repeated settings fail the calibrated screen. Two missing $\gamma$ fits count as failures. The targeted scan in §4 is reported separately.

## 4. Is there a local regime near (3/2, 2)?

### 4.1 Replays and fresh records

**The evidence supports a local regime for specified fits and widths.** We use the original marginal intervals of §1.2, which allow a 10% deviation from each benchmark. This is a weaker statement than constancy of either slope. We ask separately whether both KS distances and the conditional-size slope also meet the original or calibrated limits. All rows in this section have exponential filtering with $\tau_f=5$.

| Point | $m$ | $h$ | $\rho$ | $z$ | Replayed seeds | Fresh seeds |
|---|---:|---:|---:|---:|---|---|
| A | 0.9998 | 0.5 | 1.3 | 2.85 | 777000–777004 | 810000–810004 |
| B | 0.999 | 0.1 | 1.5 | 2.5 | 10105 | 810100–810104 |
| C | 0.999 | 0.5 | 1.5 | 2.5 | 10113 | 810200–810204 |
| D | 0.999 | 5 | 1.5 | 2.5 | 10111 | 810300–810304 |

The specified old grid location has three drive values. [Replaying the original procedure](data/replay.csv) reproduces all three 30-million-step rows. Their short-window pairs at one IEI are respectively $(1.615,2.037)$, $(1.629,1.977)$ and $(1.610,2.009)$. The corresponding lower-cutoff pairs are $(1.598,2.213)$, $(1.691,2.167)$ and $(1.761,2.198)$. For A, the [original recording routine](replay.cpp) and the [multi-threshold routine](scan.cpp) agree at the original precision on 75 binnings of the five reviewer records.

The next table uses **60 million samples per record**. Entries are arithmetic means of individual fits, with sample standard deviations across five seeds. $L$ is in samples. The last column gives counts out of five in the order **pair / window pair / original strict / calibrated**. No screen is applied to the average.

| Records | $L$ | $\hat\tau$ | $\hat\alpha$ | $\hat\gamma$ | KS size, duration | $\hat\tau_W,\hat\alpha_W$ | Counts |
|---|---:|---:|---:|---:|---:|---:|---:|
| A reviewer | 195.3 | 1.628 ± .004 | 2.044 ± .012 | 1.915 ± .026 | .0282, .0277 | 1.706, 1.904 | 5 / 0 / 4 / 5 |
| A fresh | 194.1 | 1.628 ± .004 | 2.048 ± .009 | 1.898 ± .033 | .0277, .0249 | 1.717, 1.912 | 5 / 0 / 5 / 5 |
| B fresh | 129.9 | 1.601 ± .003 | 2.233 ± .008 | 1.849 ± .029 | .0538, .0410 | 1.579, 2.065 | 0 / 5 / 0 / 5 |
| C fresh | 112.4 | 1.693 ± .002 | 2.169 ± .008 | 1.810 ± .009 | .0327, .0454 | 1.645, 1.984 | 0 / 3 / 0 / 0 |
| D fresh | 139.3 | 1.772 ± .003 | 2.207 ± .006 | 1.731 ± .015 | .0352, .0584 | 1.646, 2.023 | 0 / 3 / 0 / 0 |

At A, **seed 777003 misses only on size KS**, 0.030346 (duration KS 0.025652). Seed 810001 has size KS 0.0299983, which would print as 0.0300 in the old table. We compare before rounding in the new scans. Even the smallest A record here has 4,376 avalanches with $S\ge3$ and 5,087 with $D\ge2$. These counts are not independent sample sizes. [Per-record values](data/centers.csv) and [summaries](data/widths.csv) include support counts and the number of eligible duration levels.

### 4.2 Changing bin width on the same peaks

Use $b=0.5,0.75,0.8,0.9,0.95,1,1.05,1.1,1.2,1.25,1.5,2$. Each recording and cutoff has its own $L$. The width changes while the peak list stays fixed. Table entries are fresh-seed means of the size and duration exponents, in that order, with [paired changes](data/paired_changes.csv) computed within each record.

| Point | Fit | $b=0.8$ | $b=0.9$ | $b=1$ | $b=1.1$ | $b=1.2$ |
|---|---|---:|---:|---:|---:|---:|
| A | Lower cutoffs | 1.660, 2.059 | 1.641, 2.049 | 1.628, 2.048 | 1.616, 2.039 | 1.606, 2.037 |
| B | Lower cutoffs | 1.612, 2.186 | 1.605, 2.210 | 1.601, 2.233 | 1.598, 2.254 | 1.595, 2.272 |
| A | Short windows | 1.762, 1.963 | 1.728, 1.932 | 1.717, 1.912 | 1.689, 1.886 | 1.675, 1.877 |
| B | Short windows | 1.591, 2.009 | 1.585, 2.037 | 1.579, 2.065 | 1.582, 2.091 | 1.581, 2.112 |
| C | Short windows | 1.695, 2.007 | 1.668, 1.995 | 1.645, 1.984 | 1.622, 1.984 | 1.606, 1.978 |
| D | Short windows | 1.715, 2.064 | 1.678, 2.041 | 1.646, 2.023 | 1.614, 2.007 | 1.586, 1.994 |

* **A.** All ten seeds meet the lower-cutoff pair criterion at **all five** widths $b=0.9,0.95,1,1.05,1.1$. None meet it at 0.8. At 0.5 and 2 the fresh mean size slopes are 1.727 and 1.550. Even from 0.9 to 1.1, the paired change in size slope is $-0.0250\pm0.0019$, distinguishable from seed scatter. The paired duration change is $-0.0100\pm0.0102$. The original strict counts at 0.9, 1 and 1.1 are 3, 4 and 0 out of five for the reviewer records and 5, 5 and 1 for the fresh records. Only one of ten passes that full screen at all five widths. For example, the fresh mean duration KS rises from 0.0253 at 0.9 to 0.0315 at 1.1. All ten pass the calibrated screen throughout this five-width check.
* **B.** All five fresh seeds meet the short-window pair criterion at every one of the seven widths from 0.8 through 1.2. Even here the duration estimate changes systematically, by $+0.0538\pm0.0049$ from 0.9 to 1.1. At $b=2$ its mean reaches 2.296. Removing the upper bounds already moves $\hat\alpha$ above 2.2 at $b=1$.
* **C and D.** The short-window mean size slopes are just inside the target at one IEI. At each point the number of window pairs at $b=0.9,1,1.1$ is 0, 3 and 5 out of five. No seed at either point passes all five nearby widths. The paired shifts in $\hat\tau_W$ from 0.9 to 1.1 are $-0.0458\pm0.0046$ and $-0.0645\pm0.0031$. The lower-cutoff size slopes also move, from 1.707 to 1.681 and from 1.791 to 1.754, respectively.

![Fresh-record slopes versus bin width for both fit conventions](figures/fig5_widths.png)

*Figure 5. Points show seed means. Shading marks the target intervals, held fixed across the two fit conventions. The width axis uses the requested multiplier before integer rounding.*

Changing the bin origin alone gives a further check. At $b=1$ use $\phi=j\lfloor w/4\rfloor$ for $j=0,1,2,3$. Across those origins, fresh A means range from 1.6284 to 1.6299 for size and 2.0416 to 2.0483 for duration. The original strict counts are 5, 4, 3 and 4 out of five ([phases.csv](data/phases.csv)). With **exact real** width $L$ and zero phase, the reviewer records give 3/5 strict passes and 5/5 marginal pairs. Binning by integer division of the rational times in [length.cpp](length.cpp) avoids floating-point edge decisions. Rounding $L$ moves the edges throughout the record, even when the relative width change is small.

### 4.3 Finite windows, curvature and conditional size

Here are the fresh-record means at $b=1$ for different finite upper limits, using the same lower limits throughout. Fit ranges beyond the original short windows are sensitivity checks. The final column counts records meeting the pair criterion **at every one of seven widths from 0.8 to 1.2**, for $S=3$–$500,D=2$–$30$.

| Point | $\tau_{3:50}$ | $\tau_{3:100}$ | $\tau_{3:200}$ | $\tau_{3:500}$ | $\alpha_{2:30}$ | $\alpha_{2:60}$ | Seven widths |
|---|---:|---:|---:|---:|---:|---:|---:|
| A | 1.717 | 1.670 | 1.631 | 1.594 | 1.912 | 1.936 | 5/5 |
| B | 1.579 | 1.505 | 1.449 | 1.465 | 2.065 | 2.152 | 5/5 |
| C | 1.645 | 1.615 | 1.589 | 1.601 | 1.984 | 2.075 | 5/5 |
| D | 1.646 | 1.643 | 1.660 | 1.700 | 2.023 | 2.121 | 0/5 |

All five reviewer records at A also meet that seven-width condition. At A the fresh mean pair on these bounded ranges goes from $(1.636,1.963)$ at 0.8 to $(1.564,1.877)$ at 1.2. At one IEI the mean size KS is 0.0370. Reducing the upper size limit to 50 reduces this KS to 0.0159 but moves the slope out of range. Moving *both* lower endpoints also matters. Using $S=10$–$500,D=5$–$50$ gives $(1.458,1.865)$ at A and $(1.371,2.415)$ at B. [All seven window choices](data/windows.csv) and [same-record width counts](data/window_stability.csv) show how far the conclusion depends on support.

For a direct shape check, pool the five fresh histograms per point at $b=1$ and refit. At A the empirical fraction with $S\ge1000$ among $S\ge3$ is **0.0117** against **0.0233** from the fitted law. The fraction with $D\ge30$ among $D\ge2$ is 0.0320 against 0.0457. At B the corresponding duration fractions are 0.00335 and 0.02659. Thus even small absolute CDF discrepancies can coexist with substantial relative tail errors.

![Survival functions and occupancy versus duration](figures/fig7_profiles.png)

*Figure 7. Pooled measurements and conditional discrete power-law predictions at one IEI. Survival curves stop when fewer than ten observations remain in the tail. The right panel shows maxima per occupied bin at durations with at least 25 examples. See [profiles.csv](data/profiles.csv).*

At A this occupancy rises from 1.48 at $d=2$ to 4.97 at 10 and 15.67 at 30, well below the capacity at $w\simeq194$. Individual fresh A records include only 17–21 of the 29 duration levels in the $\hat\gamma$ regression after the count cut. B, C and D include 20–23, 24–27 and 22–24. After pooling, all 29 qualify and the slopes are respectively 1.919, 1.742, 1.788 and 1.715 ([pooled fits](data/pooled_fits.csv)). The difference at B illustrates why $\hat\gamma$ can change as longer durations become well populated. The pooled diagnostics do not enter the per-seed counts.

### 4.4 Varying $m$, drive and cutoff together

The local scan has 279 fresh parameter settings at $\tau_f=5$. At each $(m,h,\rho)$ we apply nine cutoffs to the same recording and use all twelve widths at every cutoff. Where the same $(m,h)$ appears at both noise ratios, the population and standard-normal draws are shared. There are 92 fresh trajectories and five reviewer trajectories, each of 60 million steps. Each of the four central $(m,h)$ choices has five fresh seeds, each other choice three. Thus the 945 fresh seed–parameter combinations at one IEI are dependent. The settings were selected to explore neighborhoods, so counts describe these grids only.

| $\rho$ | Population and drive | Standardized cutoffs |
|---|---|---|
| 1.3 | $m=0.9997,0.9998,0.9999$ crossed with $h=0.4,0.5,0.6$. Also $m=0.999,0.9995$ at $h=0.5$ and $h=0.25,1$ at $m=0.9998$. | 2.55, 2.70, 2.75, 2.80, 2.85, 2.90, 2.95, 3.00, 3.15 |
| 1.5 | $m=0.998,0.999,0.9995,0.9998$ crossed with $h=0.1,0.5,5$. Also $h=0.05,0.2,0.25,1,2.5,10$ at $m=0.999$. | 2.20, 2.35, 2.40, 2.45, 2.50, 2.55, 2.60, 2.65, 2.80 |

**Around A.** The table holds $h=0.5,\rho=1.3,z=2.85$ fixed and changes $m$. Means are at one IEI. The last column requires the lower-cutoff pair on each of the five widths 0.9 through 1.1.

| $m$ | $\hat\tau,\hat\alpha$ | $\hat\tau_W,\hat\alpha_W$ | Strict at 1 | Calibrated at 1 | Pair over five widths |
|---|---:|---:|---:|---:|---:|
| 0.999 | 1.596, 2.239 | 1.446, 2.061 | 0/5 | 5/5 | 0/5 |
| 0.9995 | 1.588, 2.092 | 1.534, 1.870 | 0/3 | 3/3 | 3/3 |
| 0.9997 | 1.607, 2.064 | 1.630, 1.881 | 0/3 | 3/3 | 3/3 |
| 0.9998 | 1.628, 2.048 | 1.717, 1.912 | 5/5 | 5/5 | 5/5 |
| 0.9999 | 1.690, 2.073 | 1.837, 2.043 | 0/3 | 0/3 | 0/3 |

At $m=0.9998$ the one-IEI pairs at $h=0.4$ and 0.6 are $(1.610,2.030)$ and $(1.642,2.057)$. Both have 1/3 strict passes. The pair survives the five-width check on 3/3 and 0/3 respectively. At $h=0.5$, raising $z$ from 2.70 to 3.00 lengthens the mean interval from 151 to 249 samples and moves the mean pair from $(1.664,2.058)$ to $(1.593,2.038)$. For $z=2.70,2.75,\ldots,3.00$ the strict counts at one IEI are **0, 2, 5, 5, 3, 0, 0** out of five. At $z=2.90,2.95,3.00$ all five seeds still satisfy the pair over all five nearby widths. The loss of strict passes goes with rising duration KS.

**Around B–D.** The entries below are *short-window* means at $b=1$. Each column changes one parameter from $m=0.999,z=2.5$. The outer columns have three seeds, the middle three have five.

| $h$ | $m=0.998$ | $z=2.40$ | Central | $z=2.60$ | $m=0.9995$ |
|---|---:|---:|---:|---:|---:|
| 0.1 | 1.435, 2.226 | 1.667, 2.112 | 1.579, 2.065 | 1.517, 2.041 | 1.725, 2.059 |
| 0.5 | 1.526, 2.126 | 1.691, 1.990 | 1.645, 1.984 | 1.598, 2.004 | 1.782, 2.013 |
| 5 | 1.566, 2.172 | 1.683, 1.997 | 1.646, 2.023 | 1.609, 2.074 | 1.762, 2.008 |

Over the five nearby widths the window pair at $z=2.40$ holds for 0/5 at each drive. At $z=2.60$ the counts become 5/5, 5/5 and 4/5. Drive changes alone also matter. At $m=0.999,z=2.5$, $h=0.05$ gives $(1.637,2.312)$ on the short windows. At $h=0.2$ both the short-window $(1.601,1.985)$ and the lower-cutoff $(1.637,2.171)$ fits meet the targets on all three records across all five nearby widths.

**Across the two grids.** Each entry counts settings out of 279 where **every fresh seed** passes at **every indicated width**, with zero phase. The "both" column requires the two marginal targets on each support. The strict and calibrated rules use the lower-cutoff fits and include both KS distances and $\hat\gamma$. A setting has three or five seeds. These counts describe the selected points, with no weighting by parameter volume.

| Widths in IEIs | Lower-cutoff pair | Short-window pair | Both | Strict | Calibrated |
|---|---:|---:|---:|---:|---:|
| 1 alone | 80 | 84 | 38 | 2 | 96 |
| Five from 0.90 to 1.10 | 67 | 59 | 25 | 0 | 82 |
| Seven from 0.80 to 1.20 | 46 | 47 | 16 | 0 | 63 |
| All twelve from 0.50 to 2.00 | 6 | 5 | 0 | 0 | 7 |

The two unanimous strict settings at one IEI are A and the same point with $z=2.80$. Although neither keeps that distinction at all five nearby widths, 25 settings still give a pair near the targets on both supports. Figure 6 locates them.

![Cutoff and drive locations with reproducible pairs across widths](figures/fig6_neighborhood.png)

*Figure 6. A cell is colored only if every fresh seed meets the indicated marginal criterion at every tested width from 0.9 to 1.1 IEIs. Gray includes partial successes. Each column is a distinct cutoff, with no interpolation. The full [cell means and standard deviations](data/cells.csv) and [pass counts](data/stability.csv) include both KS screens.*

### 4.5 A separate check after selecting a region

The three fresh records at $m=0.9995,h=0.5,\rho=1.3$ suggested a particularly stable region. We fixed the seven cutoffs from 2.70 through 3.00 in increments of 0.05 and the five widths from 0.9 through 1.1 in increments of 0.05, then used [15 additional records](VALIDATION.md). The **joint** criterion asks each record to satisfy the two marginal targets on **both** the lower-cutoff and short-window fits at every specified width. The initial records are excluded.

| $h$ | Lower-cutoff pair at $z=2.85,b=1$ | Short-window pair there | Joint counts by cutoff, low to high, out of five | Joint over all 35 | Strict over all 35 | Calibrated over all 35 |
|---|---:|---:|---|---:|---:|---:|
| 0.4 | 1.580, 2.089 | 1.543, 1.872 | 5, 5, 5, 5, 5, 5, 5 | 5/5 | 0/5 | 5/5 |
| 0.5 | 1.592, 2.105 | 1.537, 1.890 | 5, 5, 5, 5, 5, 5, 5 | 5/5 | 0/5 | 5/5 |
| 0.6 | 1.604, 2.118 | 1.559, 1.908 | 5, 5, 5, 5, 5, 5, 4 | 4/5 | 0/5 | 5/5 |

Thus **14 of 15 additional records** meet the joint criterion over the entire tested set at their respective drives. There is [one miss](data/validation_misses.csv), seed 882203 at $z=3.00,b=1.10$, where $\hat\alpha=2.2022$. Over the 525 dependent measurements, the lower-cutoff slopes range from 1.550 to 1.642 and 2.049 to 2.202. The short-window slopes range from 1.440 to 1.648 and 1.829 to 2.012. The lower-cutoff duration KS ranges from 0.0396 to 0.0808. Thus every one of these measurements fails the original strict KS requirement. The [per-cutoff results](data/validation_summary.csv) and [per-seed intersections](data/validation_joint.csv) support a local regime under the stated 10% criterion, without implying constant slopes, coverage between grid points or asymptotic power laws.

### 4.6 Length and edge checks

To separate record length from new-seed variation, follow the same five fresh A trajectories and recompute the mean IEI on each prefix. Here $b=1$ with the original rounding. The second column gives the range across seeds of the number of durations with at least 25 observations.

| Samples per path | Eligible $d$ | $\hat\tau$ | $\hat\alpha$ | $\hat\gamma$ | KS size, duration | Strict /5 |
|---|---:|---:|---:|---:|---:|---:|
| 15 million | 7–9 | 1.634 | 2.045 | 1.761 | .0320, .0294 | 1 |
| 30 million | 12–13 | 1.630 | 2.041 | 1.834 | .0287, .0273 | 2 |
| 60 million | 17–21 | 1.628 | 2.048 | 1.898 | .0277, .0249 | 5 |
| 120 million | 27–29 | 1.629 | 2.049 | 1.932 | .0266, .0266 | 5 |
| 240 million | 29 | 1.629 | 2.049 | 1.935 | .0262, .0264 | 5 |

The marginal pair holds on all five paths at each length. The conditional-size slope moves much more than the marginal slopes as additional durations enter the regression. At 240 million the across-seed SDs are 0.0012, 0.0065 and 0.0122, respectively. At 60 million, using the literal mean IEI on the fresh A paths gives $(1.630,2.039,1.906)$ and 4/5 strict passes. At 240 million, 4/5 fresh A paths pass even the strict screen at all three widths $b=0.9,1,1.1$ under each edge convention. All five still meet the lower-cutoff pair criterion over those widths.

At 120 million samples the short-window means at one rounded IEI for B, C and D are $(1.581,2.062)$, $(1.645,1.990)$ and $(1.645,2.022)$. At **all three widths together** the short-window pair holds on 5/5, 0/5 and 0/5 records, respectively, whether widths are rounded or literal. Thus the difference between these drives persists on longer records. See [individual fits](data/length.csv), [length summaries](data/length_summary.csv) and [paired differences](data/rounding_changes.csv). Prefixes are dependent and provide a stability check at fixed parameters, separate from a limit in $m$.

## 5. Where the mean interval gives biased estimates

### 5.1 Reference counts and low drive

Consider homogeneous Poisson **event times** with bins of one mean IEI. This is a comparison process, distinct from Poisson offspring. Each bin has a Poisson(1) count, with empty probability $q=e^{-1}$. Given the start of a run, $P(D=d)=q(1-q)^{d-1}$. Given $D=d$, size is a sum of $d$ independent positive-conditioned Poisson(1) counts. With $H(v)=(e^v-1)/(e-1)$ this gives
$$
 E[v^S]=\frac{qH(v)}{1-(1-q)H(v)},\qquad E[D]=e,\qquad E[S]=\frac{e}{1-e^{-1}}\simeq4.3003 .
$$
Both distributions have exponentially decreasing tails. Fitting from **one** nonetheless gives $(1.6172,1.8340)$, with KS $(0.2323,0.1775)$. Starting at 3 and 2 gives $(2.3349,2.3880)$. The numerical projections use probabilities through 100, omitting less than $2\times10^{-12}$ mass in either marginal ([Poisson reference](data/analysis_results.json)). On the original core, 84/143 marginal pairs are near target when fitting from one, 5/143 with the lower cutoffs and 5/143 on the short windows. The latter two sets have no row in common.

At $m=0.999$ with no filter or noise, compare a single family with all spikes and then with the peak recording. Here $h=0.005$ for the population. The peak rows use one mean IEI. The first two rows use the common fits of §3.

| Observable | Width in samples | $\hat\tau$ | $\hat\alpha$ | $\hat\gamma$ |
|---|---:|---:|---:|---:|
| One Poisson lineage | 1 generation | 1.5020 | 1.7431 | 1.6663 |
| Raw spikes | 1 | 1.4986 | 1.7361 | 1.6678 |
| One peak per positive run, $\theta=0$ | 214 | 2.3218 | 2.3452 | 0.9938 |
| Excursion peaks, $\theta=10.5$ | 867 | 2.1883 | 3.5316 | 0.9600 |

At zero threshold (regime I) near-isolated runs contribute only one peak regardless of their area. The mean observed size and duration are 4.373 events and 2.807 bins, close to the Poisson comparison. The pure white-noise control at $z=2$ also gives 4.373 and 2.814. These similarities do not imply independent event times.

![Distributions for lineages, spikes and peak recordings](figures/fig1_pmf_comparison.png)

*Figure 1. Logarithmically grouped probabilities per unit width at $m=0.999$. The size unit is an individual for the first two curves and a marked maximum for the others. The dotted curves are the homogeneous Poisson comparison.*

For **uncollapsed** Poisson excursions at $m=0.9995$, the original fits used 15–30,000 individuals and 20–400 generations. For duration we can benchmark this actual support. Set $f_n=\Pr(R=n)$ and iterate $f_n=u_n(0)-\sum_{j<n} f_j u_{n-j}(0)$ from §2.2. Fit the masses $f_{d+1}$ over 20–400. The [renewal calculation](data/renewal_reference.csv) makes the finite-window deviation from critical indices explicit.

| $h$ | Simulated area slope | Simulated duration slope | Duration from renewal | Critical duration index |
|---|---:|---:|---:|---:|
| 0.005 | 1.497 | 1.927 | 1.917 | 1.990 |
| 0.100 | 1.402 | 1.726 | 1.722 | 1.800 |
| 0.350 | 1.232 | 1.374 | 1.369 | 1.300 |
| 0.500 | 1.206 | 1.308 | 1.305 | — |
| 0.750 | 1.317 | 1.415 | 1.445 | 1.500 on finite returns |

At $h=0.75$ the 50-million-step record contains only 700 completed runs. At $h=0.1$ the binary and geometric controls yield $(1.408,1.703)$ and $(1.456,1.883)$ respectively. The critical offspring variances are 1 and 2. Their raw excursion indices differ even though each unforced critical lineage has the same benchmark indices.

![Raw excursion indices and mean interval checks](figures/fig2_exact_theory.png)

*Figure 2. Left, fixed-support fits at finite $m$ alongside the critical raw-excursion indices. Right, the rate comparisons of §2.3.*

### 5.2 Positive levels, filtering and noise

The following comparisons use the [original grid](data/summary.csv). Each varies the stated parameters while recomputing the mean IEI for that recording. The regimes describe examples, with no proposed sharp boundaries.

* **II. Repeated level crossings.** Without filtering or noise at $h=0.05,z=1$, increasing $m$ from 0.99 to 0.9998 raises $L$ from 175 to 1,321 and mean size from 5.40 to 18.68. $\hat\tau$ falls from 2.118 to 1.560 while $\hat\alpha$ remains high (3.243 to 2.848). For $h=0.05,5$ and $z=0,1,2$, the [log–log slopes](data/slopes.csv) versus $1/(1-m)$ for $m\ge0.99$ range from 0.497 to 0.510 for $L$ and 0.155 to 0.360 for mean size. These are four- or five-point regressions. On the same $m=0.999,h=0.05,z=1$ trajectory at $b=0.1,1,4$, mean size is 4.18, 10.85, 19.27, and the fitted pairs are $(2.214,2.757)$, $(1.734,3.158)$ and $(1.560,2.918)$.
* **III. Smoothing without noise.** At $h=5,z=1,\tau_f=0.02/(1-m)$ and $m=0.99,0.995,0.999$, the intervals are 157, 311 and 1,559. Mean sizes are 4.99–5.04 and the lower-cutoff pairs range from $(2.183,2.625)$ at the first point to $(2.159,2.619)$ at the last. A growing physical time per bin need not imply a growing count per avalanche.
* **IV. Noise on slowly varying activity.** At $m=0.999,h=0.1,z=1,\rho=0.2$, raising $\tau_f$ from 1 to 500 gives nearly the same mean IEI at both ends (120.46 and 119.91), yet mean size doubles from 20.22 to 40.48 and the size KS grows from 0.226 to 0.342. At $m=0.995,\tau_f=5,z=1,\rho=0.2$, raising $h$ from 0.005 to 5 shortens $L$ from 1,023 to 44.6 and changes the fitted pair from $(2.176,3.884)$ to $(1.716,2.339)$. The high-noise, high-cutoff cases in §4 are another outcome in this regime.

![Mean observed intervals and avalanche counts versus distance to criticality](figures/fig3_m_scaling_regimes.png)

*Figure 3. The dotted and dashed trends are reference slopes or levels. In particular, the quarter-power guide does not specify an asymptotic mean-size exponent.*

![Original two-dimensional cutoff and noise sweep](figures/fig4_phase_map_nf_z.png)

*Figure 4. The earlier noise–cutoff grid at $m=0.999,h=0.1,\tau_f=5$ is coarse compared with §4. The top row uses short windows. The size KS below uses the lower-cutoff fit.*

The fixed sampling cadence matters when noise is independent from sample to sample. In the ancillary continuous-time binary branching check (particle update rate 1, mean offspring 0.98, immigration rate 0.1, $\tau_f=2,z=1$), reducing sample spacing from 1 to 0.125 at $\rho=0.2$ reduces the physical IEI from 103.68 to 15.05 and raises mean size from 5.02 to 14.32. Without noise, the corresponding sizes are 4.19 and 4.26. Holding noise variance per sample fixed changes its time structure under cadence refinement.

## 6. Relation to the open question and reproducibility

[Villegas et al.](https://arxiv.org/abs/1902.10465) study threshold and area definitions. [Pausch](https://arxiv.org/abs/2109.10292) studies temporal binning in a continuously pumped branching process. [Pinheiro Neto, Spitzner and Priesemann](https://arxiv.org/abs/1910.09984) examine sampling, overlap and binning in neuronal avalanche recordings. The comparison here isolates **one marked maximum per above-cutoff excursion of one recorded population**. Replacing the peak count by area or by raw spikes changes both the relevant control and the capacity argument.

Mean-IEI binning fixes an average count per bin near one. It cannot fix the clustering of those counts or recover the identity of an immigrant's descendants. There is evidence for repeatable effective exponents within the stated ranges on discrete sets of parameters. The full filtered, noisy joint size–duration law, the asymptotic mean size in regime II and the joint limit in which $m$ and bin width change together remain unresolved here. The local checks reach $m=0.9999$ at selected settings. They do not extrapolate to colored noise, varying drive or spatially overlapping channels.

We independently refit the four marginal slopes, four KS distances and conditional-size slope from stored counts for all [12,210 scan rows](data/scan.csv) and [1,665 replication rows](data/validation.csv). The [largest absolute discrepancy](data/revision_results.json) from the simulation code was below $2.6\times10^{-7}$. The missing fits agreed. For each quantity entering the screens the maximum discrepancy was smaller than the closest finite estimate's distance to a decision boundary. The original recording code also agrees with the multi-cutoff implementation at the original output precision for all 75 binnings of the five reviewer trajectories.

The [data guide](data/README.md) describes supports, files, seeds and reproduction options. Figures 1–4 retain the original numbering. Figures 5–7 show the new scans. From this folder, run

~~~sh
bash run_all.sh --audit
bash run_all.sh --analysis
~~~

The first command recomputes counts and checks tables with the Python standard library. The second also refits the saved histograms and regenerates the figures. To compare 507 numerical entries in the tables with the data at their displayed precision, run `python3 verify_tables.py`. Use **--replay** for the eight original trajectories, **--review** for the new simulations with the posted grid retained, or **--all** to include regeneration of that grid. All simulation stages are serial.
