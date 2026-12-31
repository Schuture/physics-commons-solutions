# PC-009294 · Does restricting particle translations reduce fragility?

## 1. Comparison at equal relaxation time

**Partial result.** In the retained swap Monte Carlo archive (`mmsd = 0`, equal proposal boxes $\ell_p=\ell_f$), five-point quadratic fits give *higher* packing-fraction and pressure slopes for both planar fractions ($f_P=0.5$ and $0.8$) at $\log_{10}\tau_\alpha^*=5.5$ (time in sweeps). However, the archived two-run control with matched-displacement planar steps (`mmsd = 1`, $\ell_p=\sqrt{3/2}\,\ell_f$, $f_P=0.5$, stopping at $\phi=0.585$) gives *lower* quadratic $m_\phi$ than unrestricted motion at $\log_{10}\tau_\alpha^*=5.0$ and $5.3$ (while keeping $m_Z$ higher). A separate five-seed paired follow-up extending `mmsd = 1` to $\phi=0.595$ (§4.3) resolves that archived reduction as upper-window truncation plus two-run scatter: on the shared six-point grid through $\phi=0.595$, both step rules agree within uncertainty and give higher slopes than unrestricted motion through $5.7$. Even so, finite-time slopes remain sensitive to the upper density window, estimator choice, and endpoint preparation/pressure fluctuations, and the data do not establish that both dynamics have reached the activated regime. The activated-regime sign remains open.

Write $y=\log_{10}\tau_\alpha$, $t^*=\log_{10}\tau_\alpha^*$ and $y(\phi_g)=t^*$. The requested measure is

$$
m_\phi=\left.\frac{d y}{d(\phi/\phi_g)}\right|_{\phi=\phi_g}
       =\phi_g\,y'(\phi_g).
$$

### Primary archived comparison at $t^* = 5.5$ (`mmsd = 0`)

The table compares the same $t^*=5.5$ for $N=512$ with all particles eligible to swap ($f_R=0$) and equal proposal box widths ($\ell_p=\ell_f$, `mmsd = 0`). The fraction constrained to random planes is $f_P$. The pressure-based slope $m_Z$ uses $Z=P/(\rho k_B T)$ in place of $\phi$. Parentheses show changes relative to $f_P=0$, computed before rounding. The errors are **conditional bootstrap standard errors** (§3).

| $f_P$ | $\phi_g$ PCHIP | $\phi_g$ quadratic | $m_\phi$ quadratic | $m_Z$ quadratic | $m_{Z_b}$ quadratic |
|---:|---:|---:|---:|---:|---:|
| 0 | 0.6206 | 0.6207 | 19.02 ± 0.41 | 3.51 ± 0.10 | 3.78 ± 0.10 |
| 0.5 | 0.5859 | 0.5868 | 21.01 ± 0.81 (+10.5%) | 4.44 ± 0.21 (+26.5%) | 4.69 ± 0.22 (+24.1%) |
| 0.8 | 0.5668 | 0.5659 | 21.63 ± 0.40 (+13.7%) | 5.08 ± 0.12 (+44.6%) | 5.38 ± 0.12 (+42.5%) |

The packing-slope differences are $+1.99\pm0.90$ and $+2.61\pm0.57$. For the contact-based pressure slope they are $+0.93\pm0.23$ and $+1.57\pm0.16$. These difference errors use quadrature assuming independent estimates. These errors do not cover the sensitivity to preparation and fit choice. In particular, at 50% confinement the two-point packing secant at $5.5$ is slightly lower than unrestricted ($18.91$ vs $19.24$, difference $-0.32\pm2.89$), and substituting each of two longer-prepared trajectories at $\phi=0.628$ separately gives unrestricted $m_Z$ values on opposite sides of the 50% estimate (§2).

### Matched-displacement planar-step control (`mmsd = 1`, $f_P = 0.5$)

In the archived pool, the swap-enabled control with $\ell_p=\sqrt{3/2}\,\ell_f$ (`mmsd = 1`, matching single-step proposal mean squared displacement between planar and free particles) contains two runs per density on $\phi\in\{0.500,0.530,0.550,0.570,0.585\}$, ending at $\log_{10}\tau_\alpha=5.3550$ without bracketing $5.5$ or $5.7$. Across its shared upper targets $t^*=5.0$ and $5.3$, the archived `mmsd = 1` control gives *lower* quadratic $m_\phi$ than unrestricted motion, whereas its pressure slopes remain higher:

| Rule ($N=512$, $f_R=0$) | $m_\phi$ at $5.0$ | $m_Z$ at $5.0$ | $m_\phi$ at $5.3$ | $m_Z$ at $5.3$ | $m_\phi$ at $5.5$ | $m_Z$ at $5.5$ |
|---|---:|---:|---:|---:|---:|---:|
| Unrestricted ($f_P=0$, archive) | 15.80 ± 0.28 | 3.02 ± 0.04 | 17.77 ± 0.39 | 3.31 ± 0.08 | 19.02 ± 0.41 | 3.51 ± 0.10 |
| $f_P=0.5$, equal step (`mmsd = 0`, archive) | 17.28 ± 0.46 (+9.4%) | 3.77 ± 0.09 (+24.9%) | 19.57 ± 0.69 (+10.1%) | 4.17 ± 0.16 (+25.8%) | 21.01 ± 0.81 (+10.5%) | 4.44 ± 0.21 (+26.5%) |
| $f_P=0.5$, scaled step (`mmsd = 1`, archive, $\phi\le0.585$) | 15.02 ± 0.22 (−4.9%) | 3.52 ± 0.05 (+16.8%) | 16.62 ± 0.28 (−6.5%) | 3.93 ± 0.08 (+18.6%) | — | — |
| $f_P=0.5$, equal step (`mmsd = 0`, new 5-seed paired) | 17.73 ± 0.42 (+12.2%) | 4.03 ± 0.09 (+33.5%) | 20.38 ± 0.51 (+14.7%) | 4.69 ± 0.13 (+41.4%) | 22.02 ± 0.64 (+15.8%) | 5.12 ± 0.17 (+45.8%) |
| $f_P=0.5$, scaled step (`mmsd = 1`, new 5-seed paired) | 17.62 ± 0.29 (+11.5%) | 4.08 ± 0.07 (+35.4%) | 20.29 ± 0.39 (+14.2%) | 4.77 ± 0.10 (+43.9%) | 21.94 ± 0.48 (+15.4%) | 5.22 ± 0.13 (+48.7%) |

On the archived relative clock $\log_{10}(\tau_\alpha/\tau_0)^*=1.9$, `mmsd = 1` likewise drops below unrestricted ($12.28\pm0.26$ vs $14.02\pm0.45$, $-12.4\%$). As shown in the separate 60-trajectory paired check (§4.3), this archived reduction disappears once `mmsd = 1` is extended to $\phi=0.595$ with five paired seeds: on the shared six-point grid, `mmsd = 1` and `mmsd = 0` agree within statistical error (paired seed difference $-0.11\pm0.99$ at $5.5$) and both exceed unrestricted motion at $5.0, 5.3, 5.5, 5.7$ and at relative target $1.9$ ($15.47\pm0.38$ and $15.50\pm0.51$ vs $14.02\pm0.45$).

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

**Common rules.** The primary sample uses stratified quantiles of $p(\sigma)\propto\sigma^{-3}$ with support ratio 0.44889, mean diameter one and relative width about 0.23, in a 3D periodic cube. One sweep is $N$ attempts. With probability 0.20 two distinct, uniformly chosen labels attempt to exchange diameters without exchanging centers. Otherwise a random label proposes a local displacement. Free particles use three independent uniform components in $[-\ell_f/2,\ell_f/2]$. Constrained particles use two uniform components in $[-\ell_p/2,\ell_p/2]$ in an orthonormal basis of their fixed plane. Normals are isotropic, and the selected labels and normals stay fixed through swaps. In the primary equal-box rule (`mmsd = 0`), $\ell_p=\ell_f$. In the matched-displacement rule (`mmsd = 1`), $\ell_p=\sqrt{3/2}\,\ell_f$, equalizing the single-attempt proposed mean squared displacement $\ell_f^2/4$ of free and planar particles. In both rules $\ell_f$ is tuned during the 5,000-sweep tuning stage to about 75% overall translation acceptance, after which step sizes remain fixed during production.

Reject overlaps. For fixed labels, normals and step sizes, reversing a translation changes the sign of its components and a swap is its own inverse. Thus both planar step rules and the unrestricted rule preserve the exact same uniform hard-sphere equilibrium measure on allowed positions and diameter permutations. This stationarity argument does not certify equilibration of any finite trajectory.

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

All entries below use the archived $N=512$, $f_R=0$ curves and five-point quadratic procedure, including the archived `mmsd = 1` control at $f_P=0.5$ where it brackets the target.

| $t^*$ | $m_\phi(0)$ | $m_\phi(0.5,\text{eq})$ | $m_\phi(0.5,\text{scaled})$ | $m_\phi(0.8)$ | $m_Z(0)$ | $m_Z(0.5,\text{eq})$ | $m_Z(0.5,\text{scaled})$ | $m_Z(0.8)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4.5 | 12.06 ± 0.10 | 13.33 ± 0.26 | 12.11 ± 0.11 | 12.64 ± 0.20 | 2.55 ± 0.02 | 3.23 ± 0.05 | 2.86 ± 0.02 | 3.21 ± 0.04 |
| 5.0 | 15.80 ± 0.28 | 17.28 ± 0.46 | 15.02 ± 0.22 | 17.77 ± 0.26 | 3.02 ± 0.04 | 3.77 ± 0.09 | 3.52 ± 0.05 | 4.29 ± 0.06 |
| 5.3 | 17.77 ± 0.39 | 19.57 ± 0.69 | 16.62 ± 0.28 | 20.14 ± 0.36 | 3.31 ± 0.08 | 4.17 ± 0.16 | 3.93 ± 0.08 | 4.76 ± 0.10 |
| 5.5 | 19.02 ± 0.41 | 21.01 ± 0.81 | — | 21.63 ± 0.40 | 3.51 ± 0.10 | 4.44 ± 0.21 | — | 5.08 ± 0.12 |
| 5.7 | 20.22 ± 0.49 | 22.39 ± 0.92 | — | 23.06 ± 0.45 | 3.71 ± 0.13 | 4.72 ± 0.26 | — | 5.40 ± 0.14 |

At $5.7$ the archived `mmsd = 0` packing changes are +10.7% and +14.0%, and the contact-pressure changes are +27.1% and +45.6%. The corresponding BMCSL slopes are 4.02, 5.00 (+24.6%) and 5.78 (+44.0%). The unrestricted $k_2$ time reaches only 5.556 in log units, so there is no $k_2$ comparison at 5.7.

![Conditional slope errors over the available archived reference times, including mmsd=1](figures/fig2_fragility_vs_taustar.png)

### 4.2 Estimator and time definition

| Method at $t^*=5.5$ (`mmsd = 0`) | $m_\phi(0)$ | $m_\phi(0.5)$ | $m_\phi(0.8)$ | $m_Z(0)$ | $m_Z(0.5)$ | $m_Z(0.8)$ |
|---|---:|---:|---:|---:|---:|---:|
| Five-point quadratic | 19.02 | 21.01 | 21.63 | 3.51 | 4.44 | 5.08 |
| Four-point quadratic | 20.00 | 21.14 | 24.00 | 3.69 | 4.17 | 5.51 |
| Three-point quadratic | 19.16 | 19.69 | 27.28 | 3.36 | 4.18 | 6.97 |
| PCHIP derivative | 19.17 | 19.75 | 27.81 | 3.37 | 3.97 | 7.20 |
| Bracketing secant | 19.24 | 18.91 | 27.57 | 3.25 | 3.24 | 7.03 |
| Direct $1/e$ time, five points | 18.91 | 20.55 | 21.00 | 3.49 | 4.34 | 4.92 |
| $k_2$ target 7.3, five points | 20.10 | 22.02 | 23.23 | 3.69 | 4.66 | 5.46 |

At 50% confinement the archived two-point estimate gives a small decrease in both measures. Repeating the bracket selection in every bootstrap draw gives packing secants of $19.24\pm0.79$, $18.91\pm2.78$ and $27.57\pm1.40$. The first difference, $-0.32\pm2.89$ before rounding the individual estimates, is too uncertain to resolve a drop. For the PCHIP derivative the same difference is $+0.58\pm1.84$. The five-point fit samples a wider range of curvature. At 80% confinement the last interval is particularly steep. The [sensitivity table](data/summary_sensitivity.csv) collects these correlated checks, including `mmsd = 1` at $5.0$ and $5.3$.

As a check on density-dependent step tuning, define $\tau_0=6/[k_{\rm eff}^2\,\mathrm{MSD}(1)]$ using the one-sweep mean squared displacement. Fitting $\log_{10}(\tau_\alpha/\tau_0)$ at a **common relative target of 1.9** gives archived packing slopes $14.02\pm0.45$ ($f_P=0$), $14.72\pm0.59$ ($0.5$, `mmsd = 0`), $12.28\pm0.26$ ($0.5$, `mmsd = 1`, $-12.4\%$), and $14.13\pm0.27$ ($0.8$), and pressure slopes $2.63\pm0.11$, $3.13\pm0.13$, $2.93\pm0.07$ ($+11.3\%$), and $3.38\pm0.06$. The largest unrestricted value is 2.009, so a comparison to unrestricted motion at 2.1 has been removed. This proxy changes the reference state and the time variable.

### 4.3 Planar step-rule check: `mmsd = 1` versus `mmsd = 0`

Why did the archived `mmsd = 1` control at $f_P=0.5$ give lower quadratic $m_\phi$ than unrestricted motion at $5.0$ ($15.02\pm0.22$ vs $15.80\pm0.28$, $-4.9\%$) and $5.3$ ($16.62\pm0.28$ vs $17.77\pm0.39$, $-6.5\%$), as well as lower PCHIP ($14.44$, $13.73$), secant ($13.85$, $14.15$) and relative-clock ($12.28$ vs $14.02$ at $1.9$) slopes? Inspection of the archived `mmsd = 1` points reveals two limitations:

1. **Truncated upper density window.** Archived `mmsd = 1` stops at $\phi=0.585$ ($\log_{10}\tau_\alpha=5.3550$), omitting $\phi=0.595$. Its five-point quadratic fit at $5.0$ and $5.3$ therefore uses $\{0.500,0.530,0.550,0.570,0.585\}$ rather than $\{0.530,0.550,0.570,0.585,0.595\}$ as in archived `mmsd = 0`. Fitting a quadratic over a lower, broader interval of a curve with growing curvature systematically underestimates the slope near the upper boundary.
2. **Two-run scatter at $\phi=0.570$–$0.585$.** Archived `mmsd = 1` has only two runs per density (`seeds 30, 31`). Its mean jumped high at $\phi=0.570$ ($4.9908$ vs $4.9259$ for archived `mmsd = 0`) and fell low at $\phi=0.585$ ($5.3550$ vs $5.4704$), making the interval slope $dy/d\phi$ *decrease* with density from $26.68$ on $[0.550,0.570]$ to $24.28$ on $[0.570,0.585]$ while yielding tiny two-run bootstrap SEs ($0.0054$ at both points).

To resolve whether the planar step rule itself changes the slope, I ran a **separate five-seed paired check** (`seeds 2001–2005`, 60 trajectories total in `data/mmsd_check/`, kept separate from the 200-trajectory historical pool) for $N=512$, $f_R=0$, $f_P=0.5$ across all six densities $\phi\in\{0.500,0.530,0.550,0.570,0.585,0.595\}$. At each density and seed, `mmsd = 0` and `mmsd = 1` share the same initial unrestricted-swap equilibrated configuration ($3\times10^4$ to $3.5\times10^5$ preparation sweeps, $\ge 5$ unrestricted relaxation times at every density) and the exact same quenched planar labels and isotropic normals; only the post-assignment step ratio $\ell_p/\ell_f$ differs ($1$ vs $\sqrt{3/2}$, both tuned over $5{,}000$ sweeps to $75\%$ overall acceptance). Production durations match or exceed the archive ($10^5$ to $1.8\times10^6$ sweeps).

| $\phi$ | `mmsd = 0` $y$ (5 runs) | $\tau_{h_2}/\tau_{h_1}$ | `mmsd = 1` $y$ (5 runs) | $\tau_{h_2}/\tau_{h_1}$ | Paired $\Delta y$ (`1 − 0`) | Archived $\Delta y$ (unpaired) |
|---:|---:|---:|---:|---:|---:|---:|
| 0.500 | 3.6368 ± 0.0070 | 1.018 | 3.6378 ± 0.0058 | 0.963 | +0.0011 ± 0.0083 | +0.0095 |
| 0.530 | 4.0785 ± 0.0033 | 1.001 | 4.0860 ± 0.0066 | 0.976 | +0.0077 ± 0.0105 | +0.0289 |
| 0.550 | 4.4433 ± 0.0130 | 1.047 | 4.4582 ± 0.0072 | 1.077 | +0.0149 ± 0.0136 | +0.0156 |
| 0.570 | 4.9171 ± 0.0072 | 1.093 | 4.9072 ± 0.0133 | 0.846 | −0.0097 ± 0.0167 | +0.0649 |
| 0.585 | 5.3961 ± 0.0080 | 0.936 | 5.4064 ± 0.0262 | 0.946 | +0.0113 ± 0.0323 | −0.1154 |
| 0.595 | 5.8321 ± 0.0313 | 0.861 | 5.8295 ± 0.0213 | 1.091 | −0.0049 ± 0.0562 | — |

In the paired runs, tuning $\ell_p=\sqrt{3/2}\,\ell_f$ to 75% overall acceptance reduces $\ell_f$ by a nearly constant factor $0.91\text{–}0.92$ and increases $\ell_p$ by $1.11\text{–}1.13$ across density. Free particles slow slightly ($\Delta\log_{10}\tau_{\rm free}\approx+0.007\text{ to }+0.029$) while overall $\log_{10}\tau_\alpha$ shifts by at most $0.015$ decades, consistent with zero at all six densities (within $1.1\,\text{SE}$) and showing no concave-down kink at $\phi=0.585$. Both new curves cleanly bracket $t^*=5.5$ and $5.7$.

The table below isolates the effect of window truncation and step rule on five-point quadratic $m_\phi$ and $m_Z$ (percentages relative to archived unrestricted $f_P=0$):

| Series ($f_P=0.5$ unless noted) | Grid | $m_\phi(5.0)$ | $m_\phi(5.3)$ | $m_\phi(5.5)$ | $m_\phi(5.7)$ | $m_Z(5.5)$ |
|---|---|---:|---:|---:|---:|---:|
| Unrestricted ($f_P=0$, archive) | 0.48–0.628 | 15.80 ± 0.28 | 17.77 ± 0.39 | 19.02 ± 0.41 | 20.22 ± 0.49 | 3.51 ± 0.10 |
| Archive `mmsd = 0` | 0.46–0.595 | 17.28 ± 0.46 | 19.57 ± 0.69 | 21.01 ± 0.81 | 22.39 ± 0.92 | 4.44 ± 0.21 |
| Archive `mmsd = 1` | 0.50–0.585 | 15.02 ± 0.22 | 16.62 ± 0.28 | — | — | — |
| Archive `mmsd = 1` + new $\phi=0.595$ | 0.50–0.595 | 16.80 ± 0.31 | 19.14 ± 0.39 | 20.60 ± 0.50 | 22.00 ± 0.55 | 4.86 ± 0.12 |
| New paired `mmsd = 0` (5 runs/pt) | 0.50–0.595 | 17.73 ± 0.42 | 20.38 ± 0.51 | 22.02 ± 0.64 | 23.59 ± 0.68 | 5.12 ± 0.17 |
| New paired `mmsd = 1` (5 runs/pt) | 0.50–0.595 | 17.62 ± 0.29 | 20.29 ± 0.39 | 21.94 ± 0.48 | 23.52 ± 0.51 | 5.22 ± 0.13 |
| New paired `mmsd = 0`, truncated | 0.50–0.585 | 15.82 ± 0.18 | 17.59 ± 0.23 | — | — | — |
| New paired `mmsd = 1`, truncated | 0.50–0.585 | 15.71 ± 0.35 | 17.46 ± 0.43 | — | — | — |

Three findings resolve the step-rule discrepancy:
- **No reduction under `mmsd = 1` on the shared grid.** Across all five individual seeds (`2001–2005`), `mmsd = 1` gives higher $m_\phi$ than unrestricted motion at $5.0$ ($17.19\text{–}18.38$), $5.3$ ($19.77\text{–}21.33$), $5.5$ ($21.35\text{–}23.14$), and $5.7$ ($22.86\text{–}24.86$). Paired seed-by-seed differences $m_\phi(\text{mmsd}=1)-m_\phi(\text{mmsd}=0)$ are $-0.14\pm0.64$ at $5.0$, $-0.12\pm0.86$ at $5.3$, $-0.11\pm0.99$ at $5.5$, and $-0.10\pm1.10$ at $5.7$ (using run-dispersion SEs on the pooled curves gives $22.02\pm0.73$ vs $21.94\pm0.53$ at $5.5$). PCHIP and bracketing secants at $5.5$ also exceed unrestricted for both new curves (`mmsd = 0`: $24.18$ and $25.61$; `mmsd = 1`: $23.61$ and $24.84$, vs $19.17$ and $19.24$), as do the relative-clock slopes at $1.9$ ($15.50\pm0.51$ and $15.47\pm0.38$ vs $14.02\pm0.45$).
- **Window truncation accounts for most of the drop.** Dropping $\phi=0.595$ from the *same* new five-seed data depresses five-point quadratic $m_\phi$ by $1.9\text{–}2.8$ units ($17.73\to15.82$ and $20.38\to17.59$ for `mmsd = 0`, dipping below unrestricted $17.77$ at $5.3$; $17.62\to15.71$ and $20.29\to17.46$ for `mmsd = 1`, dipping below unrestricted at both $5.0$ and $5.3$). Conversely, appending only the new pooled $\phi=0.595$ point to the five archived `mmsd = 1` points immediately lifts quadratic $m_\phi$ above unrestricted ($16.80$ at $5.0$, $19.14$ at $5.3$, $20.60$ at $5.5$, $22.00$ at $5.7$).
- **Two-run scatter accounts for the remainder.** The residual gap between archived `mmsd = 1` ($15.02$, $16.62$) and truncated new `mmsd = 1` ($15.71$, $17.46$) reflects the two-run high/low fluctuation at $\phi=0.570$–$0.585$ in the archive. See [mmsd_points.csv](data/mmsd_points.csv), [mmsd_paired.csv](data/mmsd_paired.csv), [mmsd_slopes.csv](data/mmsd_slopes.csv), and [data/mmsd_check/](data/mmsd_check/).

![Paired step-rule comparison across phi=0.500-0.595](figures/fig6_step_rule_check.png)

### 4.4 Scope of the other controls

The supplementary files retain the other submitted sizes, the uniform diameter distribution, and the $f_R=0.63$ and $1$ controls. Restricting swaps changes the kinetic comparison. The smaller swap-enabled data sets stop at $\phi=0.585$ (for $f_P=0.5$) and $0.615$ (for $f_P=0$), so they do not reach $t^*=5.5$ and experience the same five-point quadratic truncation bias noted in §4.3:
- At $N=1000$ ($\sigma^{-3}$), quadratic $m_\phi$ at $5.0$ and $5.3$ is $15.62\pm0.07$ vs $15.66\pm0.28$ and $17.34\pm0.09$ vs $17.57\pm0.36$ for $f_P=0.5$ vs $0$, even though the PCHIP derivative ($19.09$ vs $17.14$) and bracketing secant ($17.66$ vs $16.43$) at $5.3$ are higher for $f_P=0.5$ (while $m_Z$ rises from $3.12\pm0.09$ to $4.06\pm0.02$).
- At $N=256$ ($\sigma^{-3}$), quadratic $m_\phi$ at $5.0$ is lower ($15.19\pm0.32$ vs $16.26\pm0.49$); $f_P=0$ reaches only $\log_{10}\tau_\alpha=5.299$ and does not bracket $5.3$.
- For $N=512$ with uniform diameters, quadratic $m_\phi$ is slightly higher ($15.80\pm0.07$ vs $15.55\pm0.19$ at $5.0$; $17.60\pm0.08$ vs $17.29\pm0.22$ at $5.3$).
These two-run controls do not establish the sign at $5.5$ in the large-system limit.

In the separate $f_R=1$ control, every production swap attempt is rejected in both rules. At $5.3$ the quadratic $m_\phi$ decreases from $24.29\pm0.54$ to $20.28\pm0.41$ with 50% confinement. The corresponding secants are closer (24.81 and 23.89). The planar control does not bracket $5.5$, and this control cannot establish the activated-regime sign for the swap-enabled comparison.

The figures below show the separate stretched-exponential times for planar and free labels, the fitted exponent, and the size and pressure checks. In the last panel $\chi_4=N(\langle Q^2\rangle-\langle Q\rangle^2)$ uses the fraction $Q$ moving less than 0.3 mean diameters. The peak is the maximum over sampled lags of the mean of the within-run estimates. Short runs limit its interpretation.

![Subpopulation relaxation, stretching and size checks](figures/fig3_decoupling_and_fss.png)

![Contact-pressure estimates and finite-run overlap fluctuations](figures/fig4_eos_and_chi4.png)

## 5. Interpretation and the open question

The [earlier relaxation curves and transition locations](https://arxiv.org/pdf/2308.00196) (Gavazzoni, Brito & Wyart, Fig. 2 and Appendices A–B) concern how the kinetic rules shift the operational glass packing fraction. Their reference is $10^7$ attempts per particle. Here we evaluate the derivative after scaling by each rule's own transition location at shorter, measured times.

In the scenario discussed by [Bouchaud, §§3.2 and 5](https://arxiv.org/html/2402.01883v1), the extra freedom of the less constrained liquid delays local metastability. If its relaxation time then grows fast enough to approach that of the constrained liquid once both are activated, its fragility could be greater. A horizontal shift of the measured curves alone does not imply that behavior.

On the seven retained unrestricted points ($0.480\le\phi\le0.628$), the unweighted root mean square residuals in $y$ are 0.0101 for the Vogel–Fulcher–Tammann form $A+B/(\phi_c-\phi)$ and 0.0125 for the mode-coupling form $A-\gamma\log_{10}(\phi_c-\phi)$. The ordering has reversed after the exclusion. The respective pairs are 0.0238 and 0.0261 for $f_P=0.5$, and 0.0333 and 0.0250 for $f_P=0.8$. Such short-range fits do not identify activated relaxation. We do not extrapolate them to assign an activated threshold or a sign to the fragility difference there.

The restricted samples reach the common measured time at smaller $\phi_g$. Within the archived swap-enabled dataset, the sign of the packing-slope change at $f_P=0.5$ is **not uniform across controls and estimators**: the archived matched-displacement step control (`mmsd = 1`, ending at $\phi=0.585$) gives lower quadratic $m_\phi$ than unrestricted motion at $5.0$ and $5.3$ (and on the relative clock at $1.9$), the truncated $N=256$ and $N=1000$ controls also lie at or below unrestricted at $5.0$–$5.3$, and the archived two-point secant at $5.5$ dips slightly below unrestricted ($18.91$ vs $19.24$). The separate five-seed paired follow-up (§4.3) resolves the apparent `mmsd = 1` reduction as an artifact of upper-window truncation (omitting $\phi=0.595$) and two-run scatter at $\phi=0.570\text{–}0.585$: on the shared six-point grid through $\phi=0.595$, both equal-box and matched-displacement planar steps yield higher $m_\phi$ and $m_Z$ than unrestricted motion across $t^*=5.0\text{–}5.7$. Nonetheless, finite-time slopes remain sensitive to the upper density cutoff, local fit window, estimator choice, and endpoint preparation/pressure fluctuations. Establishing the sign once both rules are demonstrably equilibrated and activated still requires evidence beyond these finite-time comparisons.

## 6. Reproduction

See [README.md](README.md) for the commands, [the state points](data/summary_points.csv) for the retained historical inputs, [the absolute](data/summary_fragility.csv), [relative](data/summary_fragility_rel.csv), [comparison](data/summary_comparisons.csv), [sensitivity](data/summary_sensitivity.csv), and [model](data/summary_models.csv) tables for archived estimates, [endpoint_check.py](endpoint_check.py) for the unrestricted bracket check, and [mmsd_check.py](mmsd_check.py) with [mmsd_points.csv](data/mmsd_points.csv), [mmsd_paired.csv](data/mmsd_paired.csv), and [mmsd_slopes.csv](data/mmsd_slopes.csv) for the paired step-rule check.
