# PC-009294 · Does restricting particle translations reduce fragility?

## 1. Comparison at equal relaxation time

**Partial result.** In the retained swap Monte Carlo data, the five-point quadratic fit gives *higher* packing-fraction slopes for both planar fractions at $\log_{10}\tau_\alpha^*=5.5$ (time in sweeps). At 50% confinement even the sign depends on the slope estimator. At 80% the increase varies substantially in magnitude. The data do not establish that both rules are in the activated regime, so the question about that regime remains open.

Write $y=\log_{10}\tau_\alpha$, $t^*=\log_{10}\tau_\alpha^*$ and $y(\phi_g)=t^*$. The requested measure is

$$
m_\phi=\left.\frac{d y}{d(\phi/\phi_g)}\right|_{\phi=\phi_g}
       =\phi_g\,y'(\phi_g).
$$

The table compares the same $t^*=5.5$ for $N=512$ with all particles eligible to swap ($f_R=0$). The fraction constrained to random planes is $f_P$. The pressure-based slope $m_Z$ uses $Z=P/(\rho k_B T)$ in place of $\phi$. Parentheses show changes relative to $f_P=0$, computed before rounding. The errors are **conditional bootstrap standard errors** (§3).

| $f_P$ | $\phi_g$ PCHIP | $\phi_g$ quadratic | $m_\phi$ quadratic | $m_Z$ quadratic | $m_{Z_b}$ quadratic |
|---:|---:|---:|---:|---:|---:|
| 0 | 0.6206 | 0.6207 | 19.02 ± 0.41 | 3.51 ± 0.10 | 3.78 ± 0.10 |
| 0.5 | 0.5859 | 0.5868 | 21.01 ± 0.81 (+10.5%) | 4.44 ± 0.21 (+26.5%) | 4.69 ± 0.22 (+24.1%) |
| 0.8 | 0.5668 | 0.5659 | 21.63 ± 0.40 (+13.7%) | 5.08 ± 0.12 (+44.6%) | 5.38 ± 0.12 (+42.5%) |

The packing-slope differences are $+1.99\pm0.90$ and $+2.61\pm0.57$. For the contact-based pressure slope they are $+0.93\pm0.23$ and $+1.57\pm0.16$. These difference errors use quadrature assuming independent estimates. These errors do not cover the sensitivity to preparation and fit choice. In particular, substituting each of two longer-prepared trajectories at $\phi=0.628$ separately gives unrestricted $m_Z$ values on opposite sides of the 50% estimate (§2).

A shift to smaller $\phi_g$ can coexist with an increase in $m_\phi$. Likewise, for an exact smooth equation of state, $m_Z=m_\phi Z_g/[\phi_g Z'(\phi_g)]$. Different $\phi_g$ values change this conversion factor. Here we fit $y$ separately against each coordinate, so the fitted slopes need not obey this identity exactly. $Z_b$ uses the approximate Boublík–Mansoori–Carnahan–Starling–Leland (BMCSL) equation of state as a sensitivity check. Neither pressure measure replaces the packing slope in the question.

![Relaxation data and normalized packing and pressure plots](figures/fig1_tau_and_angell.png)

## 2. Exclusion and equilibration

**All seven trajectories at $\phi=0.638$ were removed together.** The archive provides one pooled row for this density. Removing just two runs would require their individual decays and lag weights to refit the pooled relaxation time. It combined two pilots with 150,000 equilibration sweeps, three runs with 300,000 and two with 800,000. Even the longest preparation was about half a reported relaxation time there. The half-run aging ratio was unavailable. The row is absent from `data/summary_points.csv`, and `analyze.py` excludes that density from either legacy input route before any fit or bootstrap. It also filters raw metadata before pooling. No slope, equation-of-state comparison, global model or figure here uses that point.

The retained table has **78 groups and 200 trajectories**. Of these, 73 groups (189 trajectories) have a finite fitted $\tau_\alpha$ at the primary wavevector. The other five lack sufficient decay for that fit. The three main rules have seven usable densities each. Their actual brackets at $t^*=5.5$ are

| $f_P$ | $\phi$ below | $y$ below | $\phi$ above | $y$ above | $\tau_{h_2}/\tau_{h_1}$ below, above |
|---:|---:|---:|---:|---:|---:|
| 0 | 0.615 | 5.3307 | 0.628 | 5.7338 | 0.966, 1.020 |
| 0.5 | 0.585 | 5.4704 | 0.595 | 5.7932 | 1.179, 0.992 |
| 0.8 | 0.562 | 5.2932 | 0.572 | 5.7801 | 1.025, 1.011 |

The same pairs bracket $t^*=5.7$. In particular, the unrestricted upper endpoint is only 0.034 decades above that target. Removing $\phi=0.628$ as well would leave $5.5$ and $5.7$ unbracketed. At $5.3$, where the comparison remains possible, that further cut changes the unrestricted $m_\phi$ from 17.77 to 16.56 and $m_Z$ from 3.315 to 3.314.

The simulation prepares an overlap-free configuration, runs unrestricted swap dynamics, assigns the quenched labels and normals, tunes step size, and then measures with fixed steps. The unrestricted preparation tunes the translation step toward 50% acceptance before the specified equilibration sweeps. Production targets 75% acceptance. Counts in units of production $\tau_\alpha$ give a scale for comparison because the two clocks differ. At $\phi=0.615$ and $0.628$ the largest archived preparation counts are just 120,000 and 200,000 sweeps, or 0.56 and 0.37 times the corresponding unrestricted production $\tau_\alpha$. The half-run ratios compare fits to decays within each production half. Near-unity ratios are a limited stationarity check. They cannot exclude a common preparation bias, particularly for short runs.

For example, using only the first or only the second half of each retained unrestricted group gives $m_\phi=20.56$ or $19.94$ and $m_Z=3.88$ or $3.74$ at $5.5$. The half traces have shorter lags and different weights (§3). These estimates diagnose sensitivity to data selection. Their spread is not a standard error.

### Separate check of the unrestricted bracket

I reran the unrestricted dynamics at the two bracketing densities with longer preparation. At $\phi=0.615$ each of two runs used 1.0 million preparation and 1.1 million production sweeps. At $0.628$ each of two runs used 2.4 million preparation and 2.8 million production sweeps. Each run had 5,000 tuning sweeps between preparation and production. These trajectories are **separate** from the 200 in the historical pool.

Each row replaces only the indicated density in the unrestricted curve. The final two columns are refits at $5.5$, compared with 19.02 and 3.51 in the archived fit. Each pooled row refits the origin-count-weighted decay of the two new trajectories at that density.

| $\phi$ | Seed | Preparation / $\tau_\alpha$ | $y$ | $\tau_{h_2}/\tau_{h_1}$ | $Z$ | $m_\phi$ | $m_Z$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.615 | 1002 | 4.94 | 5.3063 | 1.002 | 27.190 | 19.03 | 3.46 |
| 0.615 | 1004 | 4.45 | 5.3515 | 1.536 | 27.695 | 19.01 | 3.50 |
| 0.615 | Pooled | 4.69 | 5.3288 | 1.224 | 27.443 | 19.02 | 3.48 |
| 0.628 | 1001 | 4.03 | 5.7748 | 1.496 | 29.812 | 19.73 | 4.58 |
| 0.628 | 1003 | 4.45 | 5.7318 | 0.967 | 30.963 | 18.98 | 3.68 |
| 0.628 | Pooled | 4.21 | 5.7561 | 1.186 | 30.388 | 19.41 | 4.14 |

Replacing both bracket points together gives $m_\phi=19.41$ and $m_Z=4.11$ using the two pooled decays. Using one new run at each density gives $m_\phi$ from 18.98 to 19.74 and $m_Z$ from 3.62 to 4.58 over all four pairings. The pairings share data, so these ranges do not constitute confidence intervals.

Seed 1001 illustrates the sensitivity of the pressure fit. The half-run times are 536,370 and 802,250 sweeps. Its contact estimate falls from the archived 31.269 to 29.812. At $\phi=0.628$, substituting only the new time gives $m_Z=3.69$, only the new pressure gives 4.40, and both together give 4.58. The last value exceeds 4.44 at 50% confinement. Seed 1003 gives 3.68, below 4.44.

All eight half-run decays cross $1/e$. The pooled second-to-first half ratios are 1.224 and 1.186 at $\phi=0.615$ and $0.628$ using stretched-exponential fits, or 1.196 and 1.060 using the direct crossings. The largest individual ratios occur for seeds 1004 and 1001, with direct ratios of 1.451 and 1.271. Longer preparation therefore gives no assurance of stationarity in these short production records.

Each new run supplies just 30 structural snapshots. The seeds and production lengths differ from the historical data, and fluctuations can affect both half-run times. These checks measure sensitivity without isolating a preparation effect or establishing equilibration. See the [decays and pressures](data/endpoint_points.csv), [refits](data/endpoint_slopes.csv) and [run outputs](data/endpoint/).

![Full decays and the two production halves for each longer-prepared run](figures/fig5_endpoint_decays.png)

## 3. Model, measurements and error calculation

**Common rules.** The primary sample uses stratified quantiles of $p(\sigma)\propto\sigma^{-3}$ with support ratio 0.44889, mean diameter one and relative width about 0.23, in a 3D periodic cube. One sweep is $N$ attempts. With probability 0.20 two distinct, uniformly chosen labels attempt to exchange diameters without exchanging centers. Otherwise a random label proposes a local displacement. Free particles use three independent uniform components in $[-\ell/2,\ell/2]$. Constrained particles use two such components in an orthonormal basis of their fixed plane. Normals are isotropic, and the selected labels and normals stay fixed through swaps. Both types use the same $\ell$ within a run, tuned to about 75% overall translation acceptance.

Reject overlaps. For fixed labels, normals and step size, reversing a translation changes the sign of its components and a swap is its own inverse. Thus both production rules preserve the same uniform hard-sphere measure on allowed positions and diameter permutations. This stationarity argument does not certify equilibration of any finite trajectory.

**Relaxation time.** The self-intermediate scattering function $F_s(k,t)$ is the particle and time-origin average of $\cos[\mathbf k\cdot(\mathbf r_i(t_0+t)-\mathbf r_i(t_0))]$, averaged over 12 periodic wavevectors closest in magnitude to the common target $k_1=2\pi/\langle\sigma\rangle$. The finite box makes the mean magnitude slightly density dependent (6.237–6.330 for the 21 primary groups). The multi-tau output pools $F_s$ at each lag by origin count. The code caps the number of samples within each half at short lags, so the available origins need not span the whole run. We fit the stretched exponential $\exp[-(t/\tau_\alpha)^\beta]$ over the decay (normally $0.02\le F_s\le0.96$), requiring an observed minimum at most 0.42. All 73 retained fits reach below $1/e$ and have a corresponding first crossing interpolated linearly in $\log t$. Half-run traces are averaged over contributing runs at each lag.

**Pressure.** For gap $u=r_{ij}/[(\sigma_i+\sigma_j)/2]-1$, the simulation bins unordered pair counts per snapshot divided by $3N\Delta u(1+u)^2$. `analyze.py` extrapolates the log of this quantity linearly over the first ten bins ($0\le u<0.02$), then adds one to the exponentiated intercept. The principal $Z$ is the mean of these per-run estimates (`Z_exp`). At the retained unrestricted endpoint it is 31.269, versus 30.466 from BMCSL. Pressure agreement alone would not establish that relaxation had equilibrated.

**Local slope.** Require a crossing within the measured log-time range of each rule. Shape-preserving cubic interpolation (PCHIP) locates the tabulated `phi_g` and `Z_g`. As in the original estimator, the unweighted quadratic uses the five points nearest the target in $y$ (all available if fewer). The fit is $q(x)$ for $x=\phi,Z,Z_b$. Use the root $q(x_g)=t^*$ nearest the interpolated crossing, and report $x_g q'(x_g)$. The quadratic uses its own root for both normalization and differentiation. At $5.5$ the unrestricted fit uses $\phi=0.550,0.580,0.600,0.615,0.628$. Keeping five points brings $0.550$ into the fit after the cut. Only the last point lies above the target, so the inferred derivative depends on the curvature fitted over a broad lower-density interval. Its contact-pressure root is 29.291, compared with 29.050 from PCHIP. The two-point check interpolates and differentiates the line through the measured bracketing pair.

**Uncertainty.** We retained the posted group means and `log10_tau1_se` values. The underlying group procedure resamples runs, preferentially using those with at least half of the longest production duration if two or more qualify. The archived group summaries are the starting data here. We reran the slope bootstrap from them, adding independent Gaussian perturbations to the log-times with those standard errors, reselecting the local points and refitting on every bracketed draw (400 draws per target, NumPy seed 123, standard deviation with divisor equal to the number retained). The refit changes the sequence of draws for subsequent groups, so even unchanged central values can have slightly different Monte Carlo errors.

We discard unbracketed draws and require fitted roots within their local data range. For $m_\phi$ and $m_Z$ all three rules retain 400 of 400 draws at $5.5$. At $5.7$ the counts are 394, 397 and 400. An independent quadratic solver reproduces these errors. The following check compares the conditional errors with 20,000 draws (seed 9294) and first-order error propagation at fixed fit window (`verify.py` and [error table](data/summary_errors.csv)).

| $f_P$ at $5.5$ | SE of $m_\phi$, 400 | 20,000 | Linearized | SE of $m_Z$, 400 | 20,000 | Linearized |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.411 | 0.427 | 0.426 | 0.100 | 0.103 | 0.103 |
| 0.5 | 0.805 | 0.792 | 0.790 | 0.211 | 0.206 | 0.205 |
| 0.8 | 0.396 | 0.416 | 0.416 | 0.118 | 0.125 | 0.125 |

These errors hold the abscissas fixed. They omit pressure uncertainty, pressure–time covariance, systematic equilibration errors, finite-size effects, fit choice and any correlations between groups. The archived `Z_se` is for the **linear** contact extrapolation. It is not an error on `Z_exp`.

**Pressure uncertainty check.** For the alternative `Z_lin` coordinate we can propagate its own errors. At $5.5$ the quadratic slopes using that pressure are 3.59, 4.51 and 5.42. First-order propagation gives time-only errors 0.106, 0.209 and 0.134, and pressure-only errors 0.159, 0.354 and 0.202. Assuming independent inputs gives combined errors 0.191, 0.412 and 0.242. Thus the horizontal-coordinate contribution can matter. These are sensitivity estimates for `Z_lin` alone. The [pressure error table](data/summary_pressure_errors.csv) also allows arbitrary time–pressure correlation within each group, assuming independent groups.

## 4. Sensitivity and range

### 4.1 Reference time

All entries below use the same primary rules and quadratic procedure. In each set of three the order is $f_P=0,0.5,0.8$.

| $t^*$ | $m_\phi(0)$ | $m_\phi(0.5)$ | $m_\phi(0.8)$ | $m_Z(0)$ | $m_Z(0.5)$ | $m_Z(0.8)$ |
|---:|---:|---:|---:|---:|---:|---:|
| 4.5 | 12.06 ± 0.10 | 13.33 ± 0.26 | 12.64 ± 0.20 | 2.55 ± 0.02 | 3.23 ± 0.05 | 3.21 ± 0.04 |
| 5.0 | 15.80 ± 0.28 | 17.28 ± 0.46 | 17.77 ± 0.26 | 3.02 ± 0.04 | 3.77 ± 0.09 | 4.29 ± 0.06 |
| 5.3 | 17.77 ± 0.39 | 19.57 ± 0.69 | 20.14 ± 0.36 | 3.31 ± 0.08 | 4.17 ± 0.16 | 4.76 ± 0.10 |
| 5.5 | 19.02 ± 0.41 | 21.01 ± 0.81 | 21.63 ± 0.40 | 3.51 ± 0.10 | 4.44 ± 0.21 | 5.08 ± 0.12 |
| 5.7 | 20.22 ± 0.49 | 22.39 ± 0.92 | 23.06 ± 0.45 | 3.71 ± 0.13 | 4.72 ± 0.26 | 5.40 ± 0.14 |

At $5.7$ the packing changes are +10.7% and +14.0%, and the contact-pressure changes are +27.1% and +45.6%. The corresponding BMCSL slopes are 4.02, 5.00 (+24.6%) and 5.78 (+44.0%). The unrestricted $k_2$ time reaches only 5.556 in log units, so there is no $k_2$ comparison at 5.7.

![Conditional slope errors over the available reference times](figures/fig2_fragility_vs_taustar.png)

### 4.2 Estimator and time definition

| Method at $t^*=5.5$ | $m_\phi(0)$ | $m_\phi(0.5)$ | $m_\phi(0.8)$ | $m_Z(0)$ | $m_Z(0.5)$ | $m_Z(0.8)$ |
|---|---:|---:|---:|---:|---:|---:|
| Five-point quadratic | 19.02 | 21.01 | 21.63 | 3.51 | 4.44 | 5.08 |
| Four-point quadratic | 20.00 | 21.14 | 24.00 | 3.69 | 4.17 | 5.51 |
| Three-point quadratic | 19.16 | 19.69 | 27.28 | 3.36 | 4.18 | 6.97 |
| PCHIP derivative | 19.17 | 19.75 | 27.81 | 3.37 | 3.97 | 7.20 |
| Bracketing secant | 19.24 | 18.91 | 27.57 | 3.25 | 3.24 | 7.03 |
| Direct $1/e$ time, five points | 18.91 | 20.55 | 21.00 | 3.49 | 4.34 | 4.92 |
| $k_2$ target 7.3, five points | 20.10 | 22.02 | 23.23 | 3.69 | 4.66 | 5.46 |

At 50% confinement the two-point estimate gives a small decrease in both measures. Repeating the bracket selection in every bootstrap draw gives packing secants of $19.24\pm0.79$, $18.91\pm2.78$ and $27.57\pm1.40$. The first difference, $-0.32\pm2.89$ before rounding the individual estimates, is too uncertain to resolve a drop. For the PCHIP derivative the same difference is $+0.58\pm1.84$. The five-point fit samples a wider range of curvature. At 80% confinement the last interval is particularly steep. The [sensitivity table](data/summary_sensitivity.csv) collects these correlated checks.

As a check on density-dependent step tuning, define $\tau_0=6/[k_{\rm eff}^2\,\mathrm{MSD}(1)]$ using the one-sweep mean squared displacement. Fitting $\log_{10}(\tau_\alpha/\tau_0)$ at a **common relative target of 1.9** gives packing slopes 14.02, 14.72 and 14.13 and pressure slopes 2.63, 3.13 and 3.38. The largest unrestricted value is 2.009, so a comparison to unrestricted motion at 2.1 has been removed. This proxy changes the reference state and the time variable.

### 4.3 Scope of the other controls

The supplementary files retain the other submitted sizes, the uniform diameter distribution, the alternative planar step, and the $f_R=0.63$ and $1$ controls. Restricting swaps changes the kinetic comparison. The smaller data sets and controls do not extend the time range of the primary three-rule comparison. In particular the $N=1000$ data at $5.3$ give packing slopes 17.57 and 17.34 for $f_P=0$ and $0.5$. They do not establish the sign at $5.5$ in the large-system limit.

In the separate $f_R=1$ control, every production swap attempt is rejected in both rules. At $5.3$ the quadratic $m_\phi$ decreases from $24.29\pm0.54$ to $20.28\pm0.41$ with 50% confinement. The corresponding secants are closer (24.81 and 23.89). The planar control does not bracket $5.5$, and this control cannot establish the activated-regime sign for the swap-enabled comparison.

The figures below show the separate stretched-exponential times for planar and free labels, the fitted exponent, and the size and pressure checks. In the last panel $\chi_4=N(\langle Q^2\rangle-\langle Q\rangle^2)$ uses the fraction $Q$ moving less than 0.3 mean diameters. The peak is the maximum over sampled lags of the mean of the within-run estimates. Short runs limit its interpretation.

![Subpopulation relaxation, stretching and size checks](figures/fig3_decoupling_and_fss.png)

![Contact-pressure estimates and finite-run overlap fluctuations](figures/fig4_eos_and_chi4.png)

## 5. Interpretation and the open question

The [earlier relaxation curves and transition locations](https://arxiv.org/pdf/2308.00196) (Gavazzoni, Brito & Wyart, Fig. 2 and Appendices A–B) concern how the kinetic rules shift the operational glass packing fraction. Their reference is $10^7$ attempts per particle. Here we evaluate the derivative after scaling by each rule's own transition location at shorter, measured times.

In the scenario discussed by [Bouchaud, §§3.2 and 5](https://arxiv.org/html/2402.01883v1), the extra freedom of the less constrained liquid delays local metastability. If its relaxation time then grows fast enough to approach that of the constrained liquid once both are activated, its fragility could be greater. A horizontal shift of the measured curves alone does not imply that behavior.

On the seven retained unrestricted points ($0.480\le\phi\le0.628$), the unweighted root mean square residuals in $y$ are 0.0101 for the Vogel–Fulcher–Tammann form $A+B/(\phi_c-\phi)$ and 0.0125 for the mode-coupling form $A-\gamma\log_{10}(\phi_c-\phi)$. The ordering has reversed after the exclusion. The respective pairs are 0.0238 and 0.0261 for $f_P=0.5$, and 0.0333 and 0.0250 for $f_P=0.8$. Such short-range fits do not identify activated relaxation. We do not extrapolate them to assign an activated threshold or a sign to the fragility difference there.

The restricted samples reach the common measured time at smaller $\phi_g$. Within the retained range the swap-enabled slopes show **no consistent reduction** under the planar restriction. Establishing the sign once both rules are demonstrably equilibrated and activated still requires evidence beyond these comparisons.

## 6. Reproduction

See [README.md](README.md) for the commands, [the state points](data/summary_points.csv) for the retained inputs, and the [absolute](data/summary_fragility.csv), [relative](data/summary_fragility_rel.csv) and [model](data/summary_models.csv) tables for unrounded estimates.
