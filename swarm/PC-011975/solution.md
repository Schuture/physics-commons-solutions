# PC-011975 · Can a GR-only LISA global fit precede unbiased a-posteriori tests of general relativity?

**Partial result.** A GR-only fit can be useful for locating sources and identifying which need a joint reanalysis. In the fixed catalogs studied here, freezing the other sources at that fit can mask a real deviation or make a GR neighbour look anomalous. Releasing both binaries while retaining a GR-only noise estimate in a separate stress test mainly changes the uncertainty in the deviation. These experiments do not establish a calibrated procedure for a mission-length LISA catalog.

The main comparisons are conditional on these particular signals and data segments.

* **Freezing neighbours.** In a three-binary cluster the ringdown masking ratio is 0.514. For an $8\sigma$ deviation in #1, the GR neighbour #2 exceeds $|z|=3$ in 13/40 post-processing tests. When all ordinary parameters are refit but a deviation is allowed only in #2, the count rises to 35/40 (§3).
* **Freezing noise.** For a $30\sigma$ −1PN deviation in a different binary pair, fixing the GR noise spectrum while refitting both sources reduces $z$ by 28.5%, 15.5% and 9.6% on 2-, 5- and 10-day grids. The centres change by at most 0.25 of the fixed-spectrum error in these three examples (§5).

## 1. Question, model and comparisons

The [posing review by Berti et al.](https://arxiv.org/html/2505.23895v3) asks whether omitting deviations during extraction already compromises later GR tests. [Duque and Gair, §§5–8](https://arxiv.org/html/2610.27069v2#S5) derived a masking ratio in the linear-signal approximation and tested it with 21 chirps at known noise. Here we study that mechanism with a LISA response and overlapping merger waveforms, test attribution to a neighbour over repeated noise draws, and vary the fitted noise spectrum separately. All inferences are conditional on a fixed catalog and a local search region.

**Two distinct operations matter.** In best-fit post-processing (PP), fit all sources under GR, subtract the fitted neighbours, then free the target's 11 ordinary parameters and one deviation $b$ on that residual. The global comparison (GF) fits those parameters and all neighbours to the original data with $b$ allowed. A subset refit also frees the ordinary parameters of the selected neighbours. In §3 the test is deliberately on the *wrong* source. In §5 the test is on the *right* source and we can hold only the noise estimate fixed, without subtracting any sources.

### Simulation and observables

* The frequency grid has $\Delta f=1/T$. The rigid, equal-arm TDI-1.5 response uses heliocentric cartwheel orbits, $L=2.5\times10^9$ m, finite-arm transfer functions, and channels $A,E,T$. The 256-knot implementation interpolates the slowly varying response and Doppler delay on a log-frequency grid. Waveform phases and amplitudes are evaluated at every frequency. The analytic aligned-spin inspiral, merger and ringdown model has $(2,2)$ and $(3,3)$ harmonics. The fractional shift `df_220` also moves the surrogate's $(3,3)$ frequency with half that fractional shift. The phase coefficient `dphi_m2` adds a tapered $v^{-2}$ term inside the leading inspiral phase bracket. Injections and fits share this model.
* The nominal one-sided spectra use optical metrology and acceleration noise plus a fixed Robson–Cornish–Liu type confusion foreground in $A,E$. The two instrumental amplitude scales are $15$ pm/$\sqrt{\mathrm{Hz}}$ and $3$ fm s$^{-2}/\sqrt{\mathrm{Hz}}$. Independent real and imaginary noise components have variance $S_c(f_j)/(4\Delta f)$. For $r=d-\sum h$ the full-grid Whittle objective, up to an additive constant, is
  $$
  -\log L=\sum_{c,j}\left[\frac{2\Delta f\,|r_{cj}|^2}{S_c(f_j)}+\log S_c(f_j)\right].
  $$
  The sum uses the band of each experiment. Noise is stationary within each simulated segment. Shortening a segment changes the grid and the available noise information. It does not simulate time-varying noise.
* Injection strength $m$ means $b_{\rm inj}=m\sigma_{\rm GF,0}$ on source 1, using the joint source Fisher error at the GR catalog and nominal PSD. The refits in §§3 and 5 maximize the nonlinear likelihood (with the stated noise prior when fitting noise). At the selected point we form $\Gamma_{ij}=(\partial_i h|\partial_j h)$, with $(a|b)=4\Delta f\,\mathrm{Re}\sum_{c,j}a^*_{cj}b_{cj}/S_{cj}$. We report
  $$
  \sigma=\sqrt{(\Gamma^{-1})_{bb}},\qquad
  z=\hat b/\sigma,\qquad e=(\hat b-b_{\rm true})/\sigma.
  $$
  All free **source** correlations enter this width. It is conditional on the final PSD, including for GF in §5. These local Wald statistics omit noise marginalization, posterior tails and other modes. A threshold on $|z|$ is a diagnostic, without a catalog-wide false-alarm interpretation. A single $e$ is an estimation error. Bias would require an expectation over repetitions.

The model, original injection normalization and simulation seeds are in `lisa_model.py`, `run_experiments.py`, `relocation.py` and `experiment_c.py`. The reviewed calculations use `refit.py` and `derivatives.py`. See §6 and [the reproduction guide](README.md).

## 2. Overlap and masking

At fixed PSD let $D$ be the derivative with respect to $b$, $V$ the target's GR tangent space and $C$ the neighbours' GR tangent space. Write $P^\perp$ for a noise-weighted orthogonal complement projector. In the single-deviation linear model,
$$
R=\frac{\|P_{V+C}^\perp D\|}{\|P_V^\perp D\|}
  =\frac{\sigma_{\rm PP}}{\sigma_{\rm GF}} .
$$
The GR fit leaves the projection of signal plus noise orthogonal to $V+C$. The numerator of the fitted deviation's normal equation is then the same for PP and GF, but the denominator is $\|P_V^\perp D\|^2$ for PP and $\|P_{V+C}^\perp D\|^2$ for GF. Thus $\hat b_{\rm PP}=R^2\hat b_{\rm GF}$ and $z_{\rm PP}=R z_{\rm GF}$ at this order. Under the null, repeated PP estimates in units of their own quoted width have scatter $R$. With injection strength $m$, their expected standardized error is $-(1-R^2)m/R$. A narrower reported interval and overcoverage at the null can therefore coexist.

### Experiment A

On a 5-day grid from 0.4 to 20 mHz (8,468 bins), the redshifted masses of the three massive black hole binaries are $(2.0,1.8,3.5)\times10^6 M_\odot$, the distances are $(6,8,7)$ Gpc, and the signal-to-noise ratios are approximately $(4886,2645,9677)$. The pair calculation varies the merger time of #2 relative to #1. The cluster uses +50 s for #2 and +5 s for #3. The other parameters are fixed by `canonical_sources`. These are selected loud examples.

The table gives the normalized waveform inner product and the one-parameter Fisher ratios from `data/expA.json`. The last column gives the least favourable ringdown direction from the two-parameter Fisher comparison.

| Separation (s) | Overlap | $R_{-1\rm PN}$ | $R_{0\rm PN}$ | $R_{1\rm PN}$ | $R_{f_{220}}$ | $R_{\tau_{220}}$ | $\sqrt{w_{\min}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | +0.264 | 0.897 | 0.763 | 0.717 | 0.754 | 0.731 | 0.717 |
| 5 | +0.118 | 0.880 | 0.757 | 0.704 | 0.755 | 0.778 | 0.745 |
| 50 | -0.012 | 0.887 | 0.812 | 0.739 | 0.746 | 0.832 | 0.710 |
| 500 | -0.009 | 0.985 | 0.989 | 0.991 | 0.988 | 0.983 | 0.982 |
| 5000 | +0.000 | 0.989 | 0.994 | 0.999 | 1.000 | 1.000 | 1.000 |
| 50000 | +0.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |

The overlap at 50 s is small even though $R_{f_{220}}=0.746$. At the three sampled separations of 500, 5,000 and 50,000 s the five one-parameter ratios are all at least 0.983 to three decimals. That is evidence for weak local masking for this pair. The scan supplies neither a universal separation threshold nor a coverage test at those separations.

For the three-source cluster, the residual ratio after freeing a subset $S$ is $\|P_{V+C}^\perp D\|/\|P_{V+S}^\perp D\|$. Freeing both neighbours gives unity by definition. The best single neighbour depends on the parameter.

| Deviation on #1 | $\sigma_{\rm GF,0}$ | PP | Refit #2 | Refit #3 |
|---|---:|---:|---:|---:|
| $\delta f_{220}$ | $3.732\times10^{-4}$ | 0.514 | 0.689 | 0.690 |
| $\delta\varphi_0$ | $1.055\times10^{-3}$ | 0.645 | 0.794 | 0.881 |
| $\delta\varphi_{-2}$ | $3.101\times10^{-5}$ | 0.795 | 0.895 | 0.843 |

Averaging over GR subtraction draws can broaden intervals while preserving the leading shift in their centres. In the exploratory $5\sigma$ ringdown example the width relative to best-fit PP is 1.327, compared with the linear value $\sqrt{2-R^2}=1.317$ from [Duque and Gair, §5.4](https://arxiv.org/html/2610.27069v2#S5.SS4). The corresponding null example gives 1.212. The chain limitations in §6 preclude a precise validation.

## 3. Attributing a deviation to a GR neighbour

Use the three-binary data and known noise spectrum of §2. Only binary #1 carries a ringdown shift. In **PP** subtract the fitted GR waveforms of #1 and #3 and test #2. In **joint** refit all 33 ordinary parameters and allow only $b_2=\delta f_{220}^{(2)}$ to depart from GR. In particular, the ordinary parameters of #1 may move but $b_1=0$ in both tests. The two tests use the same noise draws.

The 8σ ensemble uses the original seeds 9800–9839 and the strict threshold $|z|>3$. The individual fits are in `data/relocation_8sig.json`.

<!-- begin flags -->
| Test on #2 | Mean $z$ | Sample SD | Flags | Fraction | 95% Wilson interval |
| :--- | ---: | ---: | ---: | ---: | ---: |
| PP | 2.686 | 0.500 | 13/40 | 32.5% | 20.1%–48.0% |
| Joint | 4.052 | 0.856 | 35/40 | 87.5% | 73.9%–94.5% |
<!-- end flags -->

Both fits flag #2 in 13 draws, the joint test alone in 22, PP alone in none and neither test in 5. The Wilson intervals describe Monte Carlo uncertainty for each marginal fraction. These are **conditional** rates given the injected deviation in #1. They do not estimate the false-alarm probability under an all-GR null.

Initialization matters even after local convergence. For seed 9818 the better of two initial joint fits gives $z=2.547$. A third start reaches $z=3.520$ at a log likelihood higher by 0.176, changing the classification. For seed 9838 the gain is 2.589 log units and both solutions exceed threshold. Keeping the best of only the first two starts gives 34/40 joint flags. We include the extra start on all draws (§6).

### A linear check on the same experiment

Let $a=P^\perp D_1$ and $b=P^\perp D_2$, projecting out all 33 GR tangents. Here $D_i$ is the ringdown derivative for source $i$. For $u=b/\|b\|$, $\rho=(a|u)/\|a\|$, and $R_2=\|b\|/\|P_{V_2}^\perp D_2\|$, projecting the data in the two normal equations gives
$$
z_{\rm joint}=m\rho+(u|n),\qquad z_{\rm PP}=R_2 z_{\rm joint}.
$$
With whitened Gaussian noise $(u|n)\sim N(0,1)$. The derivatives give $\rho=0.49632$ and $R_2=0.64790$. At $m=8$ the linear probabilities for $|z|>3$ are 25.47% (PP) and 83.41% (joint), using both tails at $3/R_2$ and 3 respectively. Projecting the actual 40 noise vectors instead gives 8/40 and 33/40 in this approximation. These are distinct from the nonlinear counts. The relation explains why releasing ordinary parameters while testing only the neighbour can increase its apparent significance. It does not predict exact ratios at different nonlinear maxima.

![Pairwise masking and the conditional false flags on binary 2](figures/fig1_masking_and_relocation.png)

## 4. Coverage on the deviating source

This is the separate, original importance-sampling experiment in `data/expB.json`. Here the allowed deviation is on source #1. The data contain the three binaries and stationary noise with known PSD. Each method uses 250 Student-$t$ proposal draws per realization around a short Gauss–Newton fit. The entries are empirical fractions for central 90% intervals and for $|\mathrm{mean}/\mathrm{sd}|>3$ from the weighted samples. The latter is a detection diagnostic on the target, distinct from the false flags in §3.

| $\delta f_{220}^{(1)}$ injection | Draws of noise | GF coverage | PP coverage | Refit #2 coverage | GF detection | PP detection | Refit #2 detection |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 50 | 0.880 | 1.000 | 0.960 | 0.040 | 0.000 | 0.000 |
| 2 | 30 | 0.700 | 0.033 | 0.533 | 0.400 | 0.000 | 0.000 |
| 4 | 30 | 0.767 | 0.000 | 0.000 | 0.933 | 0.067 | 0.433 |
| 6 | 40 | 0.725 | 0.000 | 0.000 | 1.000 | 0.775 | 0.950 |
| 12 | 25 | 0.840 | 0.000 | 0.000 | 1.000 | 1.000 | 1.000 |

In these runs the PP null upper bound (mean posterior 90th percentile of $|b|$) is 0.523 times the GF value. The PP standardized error at the null has mean 0.09 and sample standard deviation 0.47. At the sampled $4,6,12\sigma$ injections no PP interval covered the truth, even as detected fractions increased. Zero observed coverage need not mean zero population coverage. For the separate $5\sigma$ phase-deviation test $\delta\varphi_0$ the observed PP coverage is 0/35 and the detected fraction is 22/35.

These are descriptive results from the original finite-budget analysis. The median Kish effective sample size in the 34-dimensional ringdown GF fits ranges from about 12 to 17. The initializers also use short fits. The revised optimizer checks in §§3 and 5 do not validate these importance samples or establish the true coverage of a well-mixed GF posterior. The linear calculation in §2 supplies an independent reason for concern about subtraction.

![Original importance sampling diagnostics for the target](figures/fig2_calibration_pp_coverage_power.png)


## 5. Holding the GR noise estimate fixed

### Experiment C

This separate pair has redshifted masses $(5.0,4.4)\times10^6 M_\odot$, mass ratios $(0.5,0.6)$, distances $(15,20)$ Gpc and merger times $0.7T$ and $0.7T+40$ s. The GR ringdown frequency of #1 is about 4.35 mHz. Use 0.3–20 mHz and one noise draw per duration (seeds 3002, 3005 and 3010), reused across injections and noise models within that duration. The high injection strengths stress the noise model. They do not estimate the prevalence of such events.

Let $a$ contain the natural logs of two instrumental amplitude scales relative to nominal and a relative foreground **power** scale. Their contributions to the PSD are multiplied by $e^{2a_1}, e^{2a_2}, e^{a_3}$ respectively. Multiply the resulting $A,E$ spectrum by $\exp[\sum_{j=1}^K c_j B_j(\log f)]$ with clamped cubic B-splines. The $T$ spectrum has only the instrumental terms. The penalty added to the negative log likelihood is
$$
\frac12\left(\|a\|^2+\frac{\|c\|^2}{0.8^2}
                  +\frac{\sum_{j=2}^K(c_j-c_{j-1})^2}{0.35^2}\right),
\qquad |a_i|\le 2.5,\quad |c_j|\le 4 .
$$
Even $K=0$ allows the three scales to vary.

* **GR** fits both binaries with $b=0$ and the noise parameters free, producing $S_{\rm GR}$.
* **GF** refits both binaries and the noise with $b$ free on #1. **Fixed** refits both binaries including $b$ on the same data at $S_{\rm GR}$. Comparing these isolates the effect of retaining the noise estimate.
* **AE** repeats Fixed omitting $T$ only in the final source fit. **PP** fixes the same spectrum and also subtracts #2 at its GR fit, refitting #1 alone in all three channels.

GR and GF use the penalized Whittle likelihood including its log determinant. The other fits optimize the signal likelihood at a specified PSD. In all cases the selected point is the best found across starts (§6).

### Results for all original configurations

RD denotes $\delta f_{220}$ and −1PN denotes $\delta\varphi_{-2}$. The two PSD entries are the band mean and full-grid maximum of $S_{\rm GR}/S_{\rm nominal}$ in $A,E$, **ratios** with unity as the baseline. The band uses bins $[i_5,i_{95})$ of the cumulative nominal $A,E$ power of the **unprojected** derivative $D$ at GR. Its bin count is a descriptive bandwidth, not the effective number of independent constraints on $b$. The four $z$ columns use their respective conditional widths. The last two columns give signed errors $e$ as defined in §1.

<!-- begin C -->
| Test | Days | $K$ | $m$ | Band / peak | $z$ GF | $z$ Fixed | $z$ AE | $z$ PP | $e$ GF | $e$ Fixed |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| RD | 2 | 0 | 30 | 1.09 / 1.42 | 30.36 | 28.57 | 28.56 | 19.24 | +0.37 | +0.31 |
| RD | 2 | 6 | 30 | 1.23 / 1.65 | 30.30 | 27.46 | 27.45 | 18.88 | +0.37 | +0.30 |
| RD | 2 | 12 | 0 | 1.01 / 1.07 | 0.87 | 0.87 | 0.86 | 0.48 | +0.87 | +0.87 |
| RD | 2 | 12 | 15 | 1.07 / 1.13 | 15.62 | 15.16 | 15.15 | 9.56 | +0.65 | +0.61 |
| RD | 2 | 12 | 30 | 1.27 / 1.56 | 30.17 | 26.96 | 26.95 | 18.73 | +0.36 | +0.24 |
| RD | 2 | 12 | 50 | 1.85 / 3.23 | 49.34 | 37.32 | 37.31 | 29.34 | +0.17 | -0.13 |
| RD | 2 | 24 | 30 | 1.25 / 1.72 | 30.16 | 26.59 | 26.58 | 18.55 | +0.36 | +0.19 |
| RD | 2 | 40 | 30 | 1.27 / 1.93 | 30.35 | 26.23 | 26.22 | 18.29 | +0.38 | +0.16 |
| −1PN | 2 | 12 | 30 | 1.96 / 12.45 | 29.41 | 21.04 | 20.94 | 19.50 | -0.20 | -0.10 |
| −1PN | 2 | 12 | 50 | 4.29 / 45.59 | 45.65 | 27.47 | 27.31 | 25.28 | +0.15 | +0.10 |
| RD | 5 | 12 | 0 | 1.01 / 1.12 | -0.87 | -0.87 | -0.87 | -0.52 | -0.87 | -0.87 |
| RD | 5 | 12 | 15 | 1.03 / 1.09 | 14.13 | 14.02 | 14.01 | 7.53 | -0.80 | -0.80 |
| RD | 5 | 12 | 30 | 1.10 / 1.16 | 29.16 | 28.02 | 28.01 | 17.60 | -0.72 | -0.71 |
| RD | 5 | 12 | 50 | 1.29 / 1.54 | 48.99 | 43.48 | 43.47 | 31.74 | -0.57 | -0.54 |
| −1PN | 5 | 12 | 30 | 1.29 / 4.45 | 29.95 | 25.31 | 25.19 | 23.76 | +1.25 | +1.22 |
| −1PN | 5 | 12 | 50 | 1.89 / 15.30 | 45.62 | 33.07 | 32.90 | 29.90 | +0.22 | +0.21 |
| RD | 10 | 12 | 0 | 0.99 / 1.07 | 0.40 | 0.40 | 0.35 | 0.25 | +0.40 | +0.40 |
| RD | 10 | 12 | 15 | 1.00 / 1.07 | 15.55 | 15.48 | 15.42 | 6.85 | +0.40 | +0.40 |
| RD | 10 | 12 | 30 | 1.02 / 1.09 | 30.80 | 30.28 | 30.22 | 16.52 | +0.31 | +0.29 |
| RD | 10 | 12 | 50 | 1.10 / 1.26 | 51.14 | 48.33 | 48.27 | 31.84 | +0.18 | +0.15 |
| −1PN | 10 | 12 | 30 | 1.12 / 2.66 | 28.91 | 26.13 | 25.83 | 24.15 | -0.20 | +0.07 |
| −1PN | 10 | 12 | 50 | 1.36 / 7.44 | 46.37 | 37.42 | 37.05 | 32.21 | +0.42 | +0.31 |
<!-- end C -->

### Width versus centre

For the two all-source fits define $w=\sigma_{\rm GF}/\sigma_{\rm fixed}$ and $d=(\hat b_{\rm fixed}-\hat b_{\rm GF})/\sigma_{\rm fixed}$. The exact decomposition $z_{\rm fixed}=w z_{\rm GF}+d$ separates the change in precision from the displacement of the estimate. Loss is $100(1-z_{\rm fixed}/z_{\rm GF})$ for these positive detections at $K=12$.

<!-- begin decomposition -->
| Test | Days | $m$ | $w$ | $d$ | Loss |
| :--- | ---: | ---: | ---: | ---: | ---: |
| −1PN | 2 | 30 | 0.7136 | +0.049 | 28.5% |
| −1PN | 5 | 30 | 0.8394 | +0.167 | 15.5% |
| −1PN | 10 | 30 | 0.8952 | +0.249 | 9.6% |
| RD | 2 | 50 | 0.7617 | -0.259 | 24.4% |
<!-- end decomposition -->

The 30σ −1PN examples lose 28.5%, 15.5% and 9.6% in local significance. The 5-day fixed-PSD error of $+1.22\sigma$ is close to the GF error of $+1.25\sigma$ in the same realization. The **change** of centre is only $+0.17$ fixed-PSD widths. For the 2-day 50σ ringdown case the reduction from 49.34 to 37.32 is also mostly due to widening. The four examples show small centre changes relative to their statistical widths. One draw per duration cannot measure ensemble bias or calibration. Subtracting #2 as well is a different operation. For example, PP has errors of $-5.41,-4.06,-5.70$ of its own widths in the three −1PN examples above.

Precision loss depends on the injection and the freedom in the noise model. At 2 days the stronger 50σ −1PN injection changes from 45.65 to 27.47 ($39.8\%$ loss), with $e_{\rm fixed}=+0.10$. At the same duration the 30σ RD result changes from 30.36 to 28.57 with just the three noise scales and from 30.35 to 26.23 with 40 additional spline coefficients. These comparisons use the same noise draw.

![Both-source significance and signed errors at K=12, with two-day noise spectra and shaded derivative bands](figures/fig3_noise_psd_absorption.png)

### Relation to masking

At fixed source positions a common rescaling of all spectra cancels in $R$. Changing the frequency weights need not cancel. For the 2-day 50σ ringdown injection the ratio at the GR injection catalog changes from 0.549 to 0.585 when **only** the metric changes to $S_{\rm GR}$. Evaluating instead at the fitted GR catalog as well gives 0.710. The shift to 0.710 therefore includes changes in the source tangent spaces. For the three 30σ −1PN cases the corresponding changes with only the metric varied are $0.838\to0.821$, $0.845\to0.829$ and $0.849\to0.833$. These $R$ values describe signal subtraction within each metric. They differ conceptually from the ratio of the two all-source significances.

This is consistent with [Duque and Gair, §9](https://arxiv.org/html/2610.27069v2#S9). The mixed mean–covariance Fisher terms vanish in expectation at truth because the residual has zero mean. A deterministic mismatch $s$ adds $|s|^2$ to the expected power of $n+s$ at fixed $s$. A strong, localized residual can therefore raise the fitted noise and lower the weight of the affected frequencies. The argument allows a loss of precision and a change in $R$ for frequency-dependent inflation. It does not imply exact invariance of the fitted centre for a given noise draw. These large-injection, short-segment examples give no basis for extrapolating the size of the effect to year-long data.

### Diagnosing the earlier result

To hold the input PSD constant during the optimizer comparison, `old_psd_check.py` reconstructs the former four GR/noise alternations and freezes that spectrum. The next table is **only a replay of the superseded procedure**. It shows the original five source steps from the GR catalog with injected $b$, the same five steps from the injection, and the best multi-start refit at this old PSD. $\Delta\log L$ compares the refit with the first five-step result at identical weights. The last column measures the separate improvement in the GR fit after reoptimizing sources and noise, including the determinant and prior.

<!-- begin replay -->
| Test | Days | $m$ | GR start $z$ ($e$) | Injection $z$ ($e$) | Refit $z$ ($e$) | $\Delta\log L$ | $\Delta\log p_{\rm GR}$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| −1PN | 2 | 30 | 8.11 (-12.67) | 19.07 (-0.11) | 19.07 (-0.11) | +87.231 | +52.161 |
| −1PN | 5 | 30 | 8.21 (-16.85) | 23.16 (+0.34) | 23.96 (+1.26) | +243.002 | +34.416 |
| −1PN | 10 | 30 | 11.46 (-16.14) | 25.63 (-0.02) | 25.73 (+0.10) | +6486.941 | +7.800 |
| RD | 2 | 50 | 41.66 (-3.18) | 36.74 (-0.09) | 36.67 (-0.15) | +55.962 | +51.272 |
<!-- end replay -->

The five-day −1PN row illustrates the remaining small discrepancy with the review. With the original PSD, five steps from the injection give $z=23.165$, $e=+0.337$, consistent with the reported check. Continuing to the common peak increases $\log L$ by another 0.478, giving $z=23.958$, $e=+1.256$. All three starts give $23.9574<z<23.9576$ there. Thus an error below one width in the short run need not persist at the higher likelihood.

Stopping after a fixed number of steps from a displaced GR catalog confounded optimization error with noise reweighting. The main table also replaces the GR spectrum and recomputes GF and all final source widths. This explains why the revised values need not match a correction to the second stage alone. The former short blocked-chain PSD check is withdrawn.

## 6. Numerical checks and scope

### Search and stopping rules

`refit.py` uses bounded damped Gauss–Newton steps with a curvature correction, fractional backtracking when needed and an objective improvement test. For the free-noise fits it reoptimizes the spectrum by a bounded Newton solve at each accepted source point. The source metric uses the full frequency grid. `derivatives.py` differences the waveform coefficients and response on their knot grid and differentiates the remaining frequency dependence by the chain rule. The search boxes are given by `make_bounds_multi` in `run_experiments.py`. The initial catalogs and injected starts are available because this is a simulation. This test of parameter recovery assumes the catalog is known.

The dimensionless source stopping statistic is $\sqrt{g^T\Gamma^{-1}g}$ for the source score $g$, restricted to free directions at an active box constraint. At a bin exactly on the ringdown amplitude taper's corner, the code checks the interval of one-sided scores and uses the averaged slope for the Fisher width. A local secant update accelerates slow directions. The requested C source tolerance is $4\times10^{-4}$ and the conditional PSD Newton tolerance is $2\times10^{-7}$. Trial endpoints, including any line-search or iteration stops, remain in `data/expC_fits.json`.

* Each C fit has three primary starts. GR uses the ordinary injected parameters with $b=0$, a six-step source fit at nominal noise and a displaced catalog. A transfer check revealed additional sky solutions. For nonzero 2- and 5-day RD runs and the 50σ −1PN cases at those durations we therefore also start GR from rounded catalog coordinates in `data/sky_seeds.json`. These came from fitting the shorter data after shifting the longer fits’ merger times by $0.7\Delta T$. We tested solutions from other injection strengths and durations as well. All source and noise parameters are optimized anew. `gr_continuation.py` documents this search. These simulation-informed seeds do not constitute a blind detection pipeline.
* GF uses the full injection, an offset injection and the GR catalog with zero deviation unless specified below. Fixed uses the injection and the GR catalog with injected $b$, plus a start at GR with zero $b$. AE uses the same starts. For the cases with added GR sky starts and the 30σ and 50σ ten-day RD runs, we use a displaced catalog in place of the zero-deviation GR start in Fixed, and the injected $b$ at the GR catalog for GF. AE then uses the injection and two oppositely displaced catalogs with $b$ scaled by 0.85 and 1.15. PP uses the injected target and the GR target with either zero or $R^2 b_{\rm inj}$. At the null, displaced starts replace duplicate initializations in Fixed, AE and PP.
* We select the highest log likelihood at fixed noise or the highest log posterior at free noise. If fewer than three trials agree to $10^{-4}$ log units, or the selected score exceeds 0.002, additional starts perturb the best point by Gaussian draws with covariance $0.45^2\Gamma^{-1}$. These test local reproducibility. The table separates agreement from all three **primary** starts from agreement including extra sky starts and local restarts. Spreads refer to the highest group for each case, maximized over cases.
* When a primary start misses the best group, `confirm_starts.py` separately tries additional displacements in masses, spins, phases, times, angles and, when applicable, injection amplitude. These offsets use the injection catalog or, for a GR solution reached via an alternative sky seed, that **starting** catalog. These checks appear in `data/independent_starts.json` and are excluded from the trial counts below.
* For §3 we start the restricted GR fit at the catalog and a displaced catalog, then both source tests at the catalog and the fitted GR parameters. We also try a second sky and phase configuration for #2 in every joint fit, using rounded coordinates of a secondary solution found in the first pass. We refine large scores and perturb the best point if needed. We compare likelihoods without regard to the resulting flag. The initial source tolerance is $5\times10^{-4}$ and the refinement tolerance is $2\times10^{-4}$.

<!-- begin convergence -->
| Fit | Cases | Trials | All initial | ≥3 total | Max log spread | Max $z$ spread | Max selected score |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| GR | 22 | 121 | 6 | 22 | 5.6e-07 | — | 0.00044 |
| GF | 22 | 81 | 7 | 22 | 9.9e-08 | 0.00044 | 0.00014 |
| Fixed | 22 | 82 | 7 | 22 | 7.1e-08 | 0.00052 | 0.0002 |
| AE | 22 | 70 | 20 | 22 | 8.3e-08 | 0.00019 | 0.00024 |
| PP | 22 | 66 | 22 | 22 | 1.9e-07 | 0.00046 | 0.00024 |
<!-- end convergence -->

The 420 trials include lower peaks and unfinished paths. **Starting at the injection reached the highest group for all 88 fits with a free deviation.** In particular, all three primary starts reached the same group in each of the GR, GF and Fixed fits for the three $30\sigma$ −1PN examples. Their largest Fixed log likelihood spread was $6.67\times10^{-8}$ and their largest Fixed $z$ spread was 0.000522 or less.

In the GR-only search all three primary starts missed the selected group in 15 of 22 cases. For instance, all three reached $-11419.127$ in log posterior for the two-day $50\sigma$ RD case at $K=12$. Starting from the $30\sigma$ sky solution raised this to $-11397.347$, a gain of 21.779. In the ten-day $30\sigma$ RD case all three primary trials reached the 90-step limit. Further iterations from perturbed points gained 55.966 over the best of them. Starts from five days and from the weaker ten-day injection reproduced this peak within $10^{-6}$ log units. The 30 additional trials in `data/gr_continuation.json` check transfers across durations and strengths. For all 48 fits in which one or more primary starts missed the highest group, at least two additional catalog offsets reproduced the objective within $10^{-4}$ with score below 0.001.

Of 110 selected C fits, 109 met the requested source tolerance. The two-day $30\sigma$ RD GR fit with $K=40$ stopped at the line search with score 0.0004415. Two other trials had scores below 0.0004 and matched the log posterior within $5\times10^{-8}$. Among the selected fits, only the ten-day $50\sigma$ RD GR fit hit a box constraint, the lower distance bound on #2. No selected noise parameter hit a bound. Across agreeing GR trials the maximum log-spectrum difference from the selected fit was $7.49\times10^{-5}$ or less. Among these groups the maximum spread in unpenalized log likelihood was 0.00204, versus $5.57\times10^{-7}$ in the optimized log posterior. The difference comes from the noise prior.

As an independent numerical check, `verify.py --full-fd` regenerated the data and evaluated the original waveform directly at all 420 C endpoints. The absolute change in log objective was below $4.12\times10^{-8}$ throughout. For the 88 fits with a free deviation, we also computed central differences of that waveform at one quarter of the original step sizes and projected out the other source derivatives by least squares. The largest relative width difference was $4.22\times10^{-5}$ and the largest absolute change in $z$ was 0.00192 (`data/verification_full.json`). These checks concern the local calculation, leaving the choice of mode and the statistical interpretation of its width as separate uncertainties.

In the 8σ neighbour experiment all 120 selected fits (GR, PP and joint for 40 seeds) met the source tolerance. As a further check, starting the restricted GR fits with #2 in the alternative sky configuration reproduced all 40 log likelihoods within $1.1\times10^{-7}$ (`alt_gr.py`). The maximum score of the 120 selected fits was $4.86\times10^{-4}$. Each selected likelihood was reached at least twice within $10^{-4}$ log units. Some additional starts converged to lower likelihoods. The closest $|z|$ values to the threshold were 0.0185 away for PP and 0.0702 away for joint. Recomputing all 80 test widths by central differences of the direct waveform changed $z$ by at most 0.00036. No flag changed.

Agreement shows that the best likelihood found is reproducible within the search region. It supplies no global optimality certificate. In particular, an all-sky multimodal posterior might give different inferences.

### Other numerical limits

The original response checks in `data/expD.json` give $R_{f_{220}}=0.779376,0.779365,0.779363$ with 128, 256 and 512 response knots in a 10-day, 50 s pair test. Multiplying the original finite-difference steps by 10, 1 and 0.1 gives $0.779310,0.779365,0.779362$. The tests vary the numerical resolution for this pair only.

The exploratory addition of 200 Galactic binaries changes the three-source Fisher estimate from 0.51417 to 0.50328 by summing individual information losses, neglecting correlations between the added binaries. The 1,655-parameter sampling example including an extreme mass-ratio inspiral has effective sample size 15.6 for the deviation and zero acceptance for that inspiral block. In `data/convergence_supplement.json` the three-binary deviation has $\hat R=1.050$ and effective sample size 92, while the largest parameter $\hat R$ is 1.655. These diagnostics do not support population-level conclusions.

### Implication for the open problem

For a fixed catalog, a GR extraction supplies a way to estimate local masking and identify correlated neighbours. In these examples a small waveform overlap alone is an unreliable guide. When $R$ is small, the linear calculation and the simulations favour refitting the correlated signals together, allowing the deviation on plausible hosts. Comparing fixed and refitted noise estimates is useful when the restricted fit leaves appreciable residual power in the relevant band. Even $R$ near one is only a local screening result. Calibration still requires injection and recovery at the relevant signal strengths.

The open step is to establish coverage, power and attribution under realistic population draws, uncertain source counts, source selection, lower signal-to-noise ratios, waveform mismatch, time-varying noise, gaps and glitches, and a mission-length response with evolving arms. The examples here are conditional tests of mechanisms in a short fixed catalog.
