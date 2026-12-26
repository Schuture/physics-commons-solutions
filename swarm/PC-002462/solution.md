# PC-002462 · A matched-order comparison of head-on news with linear infall

**Partial result.** For the equal-mass, nonspinning head-on merger [SXS:BBH:3994](https://data.caltech.edu/records/s1ca2-tjt44), the $(2,0)$ news exceeds the linear infall prediction by **32.3%, 34.9% and 36.2% of the numerical relativity (NR) amplitude at $u=400$**. At $u=480$ the excesses are **37.4%, 40.1% and 41.4%**. These are root-mean-square (RMS) amplitudes at the highest resolution, Lev3. The three values at each time correspond to extrapolation orders $N=2,3,4$, with the same order and nominal extraction radii on both sides.

Lev2 gives similar results at these times. At the coarsest resolution, Lev1, the sign reverses at 480. The ranges at Lev3 describe sensitivity to extrapolation order alone. The continuum value and the physical origin of the difference remain open.

## 1. Prior result and scope

[De Amicis et al., *Late-time tails in nonlinear evolutions of merging black holes*, PRL **135**, 171401 (2025), arXiv:2412.06887](https://arxiv.org/pdf/2412.06887) measured the tail in these full-GR head-on SpEC simulations and compared it with a linear calculation of radial infall from rest at infinity into a Schwarzschild black hole. They reported the growing late-time mismatch, with the NR signal decaying more slowly. The [lower panel of their Fig. 4](https://arxiv.org/pdf/2412.06887#page=10) plots the absolute value of the percentage residual in Eq. (4), including the perturbative result, for equal-mass [SXS:BBH:3991](https://data.caltech.edu/records/f1236-gxx66). The reference throughout that panel is the highest resolution, Lev3, at $N=2$. The figure also includes $N=3$ NR. Their Fig. 5 tests $N=2$ extrapolation of linear waveforms against direct extraction at future null infinity.

Our contribution is a separate **numerical table for 3994** at matched orders through $N=4$, including $u=450$ and 480, a calibration of the order bias with our own linear solver and a check on 3991. Both runs have initial separation $D_0=100M$. The outer Cauchy boundary is at $8000M$ in 3994 and $4000M$ in 3991 (their Table I). This boundary radius differs from the radii at which waves are extracted. Our signed, peak-aligned, windowed comparison uses the NR amplitude at each order as its denominator. De Amicis et al. used total mass units and aligned their perturbative waveform by minimizing the post-peak mismatch. Our values are computed directly from the waveforms.

The target is the intermediate, slowly varying signal in the $(2,0)$ **news**. A time-dependent effective slope is appropriate for a sourced transient [as discussed by De Amicis, Albanesi & Carullo (2024)](https://arxiv.org/abs/2406.17018). The data do not establish the asymptotic Price exponent. The question left open by the earlier comparison is how much of the discrepancy, if any, comes from additional nonlinear sources.

## 2. Measurement and comparison

### 2.1 Frame, clock and amplitudes

We use the public SXS v3.0 radius-scaled strain modes, in units of the mass $M$ used in the catalog. For the head-on benchmark, we rotate the catalog inertial axes to put the initial separation along $+z$. In the ideal equal-mass nonspinning problem, symmetry fixes zero recoil in the center-of-mass frame. We use this as the remnant rest-frame approximation for 3994. The metadata give $M_f/M=0.999350$ and a remnant speed of $6.16\times10^{-7}$ in simulation coordinates. The [strain metadata](https://data.caltech.edu/records/s1ca2-tjt44/files/Lev3:Strain_N2.json?download=1) record a center-of-mass transformation and a memory correction. We retain both. We do not apply another boost or determine a superrest frame from Bondi charges. The speed by itself gives no uncertainty estimate for a small mode. For orbiting systems the axis follows the remnant spin, with the same frame limitation.

With $t$ denoting catalog retarded time, we obtain $N_{2m}=d(rh_{2m}/M)/d(t/M)$ by differentiating a cubic spline through the complex strain. Differentiation removes a constant strain offset. An angle-dependent change of cut can still mix modes of the news at fixed time [Boyle (2016), Eqs. 21–23](https://arxiv.org/pdf/1509.00862). For each simulation and resolution we define

$$
 N_{\rm pk}=\max_t\sqrt{\sum_{m=-2}^2 |N_{2m}^{(2)}(t)|^2},
 \qquad u=\frac{t-t_{\rm pk}}{M_f},\qquad
 \eta=\frac{m_1m_2}{(m_1+m_2)^2}.
$$

The superscript denotes extraction degree. The peak search is around common horizon formation, from $60M$ before to $80M$ after, excluding the first $30M$ of data. We use the $N=2$ sampled maximum for all orders. For 3994 Lev3, all three maxima occur at the same sampled time. We find $N_{\rm pk}=0.0586688$, $\eta=1/4$ and $u_{\rm end}=567.87$.

At each listed $u$, let $W$ contain the native NR samples within $u\pm2.5$ and let $\|z\|_W=(\sum_{i\in W}|z_i|^2/|W|)^{1/2}$. We evaluate the linear signal at **the same times**. With $L_N$ the linear news RMS per unit $\eta$, we report

$$
 A_N=\frac{\|N_{20}^{(N)}\|_W}{\eta},
 \qquad E_N=100\,\frac{A_N-L_N}{A_N}.
$$

Positive $E_N$ means the NR amplitude is larger. We take the difference after forming the two RMS amplitudes. This observable carries no phase information and does not measure an energy fraction. The raw late-time amplitude is a proxy for the tail in this benchmark. Section 3 checks residual ringing.

### 2.2 Linear baseline and extraction

[Martel & Poisson (2005), Eqs. 4.25–4.27 and 6.13–6.16](https://arxiv.org/pdf/gr-qc/0502028) fix the even-parity Zerilli–Moncrief equation and normalization used in [rwz_headon.py](rwz_headon.py). In Schwarzschild units $M_{\rm BH}=1$ we start the particle at $r_0=100$ on the ingoing **$E=1$ geodesic**. The particle is at rest at infinity. At the finite starting radius $dr/dt=-(1-2/r)\sqrt{2/r}$. The initial field and time derivative vanish. This finite start omits prior radiation. We prescribe the geodesic without radiation reaction. De Amicis et al. used RWZHyp with a radiation-reaction prescription. The two calculations also differ in extraction and alignment.

For each observer use $x=r_*=r+2\ln(r/2-1)$, $\tau=t-x$, and the signed proxy $(\sqrt{24}/2)\,\partial_t\Psi_{\rm even}$ per unit particle mass. The factor follows directly from Eq. (6.14) of Martel & Poisson. For this mode we have

$$
 (\partial_\theta^2+3)Y_{20}=3\sqrt{5/(16\pi)}\sin^2\theta
 =\sqrt{6}\,{}_{-2}Y_{20}.
$$

Thus $rh_{20}=\sqrt{6}\,\Psi_{\rm even}$ in the radiation limit. The master variable used in Eq. (3) of De Amicis et al. has a different normalization. We keep the Martel–Poisson source and strain conventions together, using this asymptotic factor at each finite radius for extrapolation. In the test-mass limit the particle mass in background units equals $\eta$ to leading order. This sets the scale of $L_N$ without fitting an amplitude to NR.

[linear_scan.py](linear_scan.py) records all observers of a configuration in one evolution with fourth-order spatial differences, second-order leapfrog, $\Delta x=0.20$, $\Delta t=0.10$, and a Gaussian of width $0.6$ in $x$ for the delta distribution and its derivative. The first time step includes half the initial acceleration times $\Delta t^2$. Section 3 varies these choices.

The 24 labels in [the 3994 sidecar](https://data.caltech.edu/records/s1ca2-tjt44/files/Lev3:Strain_N2.json?download=1) under `modifications.extrapolate.CoordRadii` are

```text
300 310 320 332 345 358 372 388 405 424 445 467
492 520 551 587 627 673 726 788 862 951 1061 1200
```

We take these as nominal Schwarzschild $r/M_{\rm BH}$, sample the nearest tortoise-grid cell and use its actual $r$ in the fit. At each common $\tau$, fit the **signed** linear news to $\sum_{k=0}^N b_k(\tau) r^{-k}$ by equal-weight least squares. Take $b_0$ before forming the RMS. With fixed radii this linear operation commutes with differentiation. We spline the observer data to a common $\tau$ grid of spacing 0.25, use the $N=2$ extrapolated news peak ($\tau_{\rm pk}=502.934$) as the common origin for all baseline orders and controls, and spline to $u_i+\tau_{\rm pk}$. Each additional evolution uses its own peak. The clock unit on the linear side is the background mass, the test-mass limit of $M_f$.

On the NR side we use the released `Strain_N2`, `Strain_N3` and `Strain_N4` products. Thus we match **degree and nominal radius sampling**. We do not reconstruct the time-dependent NR areal radii, lapse corrections, gauge or full [SXS extrapolation and frame processing](https://github.com/moble/scri/blob/v2022.9.0/scri/extrapolation.py). Common extraction bias need not cancel exactly.

### 2.3 Matched results

For 3994 Lev3, each amplitude column gives $A_N$ and $L_N$ in that order, both in units of $10^{-6}$. The last three columns are percentages with the corresponding $A_N$ in the denominator. [comparison.csv](comparison.csv) includes unrounded amplitudes, signed differences and a resolution check.

| $u$ | $A_2,\ L_2$ | $A_3,\ L_3$ | $A_4,\ L_4$ | $E_2$ | $E_3$ | $E_4$ |
|---:|---:|---:|---:|---:|---:|---:|
| 150 | 25.589, 23.100 | 26.207, 23.421 | 26.376, 23.444 | 9.7 | 10.6 | 11.1 |
| 200 | 12.366, 10.677 | 12.850, 10.923 | 12.976, 10.956 | 13.7 | 15.0 | 15.6 |
| 250 | 6.9042, 5.6584 | 7.2840, 5.8471 | 7.4146, 5.8796 | 18.0 | 19.7 | 20.7 |
| 300 | 4.2590, 3.2829 | 4.5793, 3.4289 | 4.6925, 3.4596 | 22.9 | 25.1 | 26.3 |
| 350 | 2.8208, 2.0321 | 3.0771, 2.1462 | 3.1860, 2.1743 | 28.0 | 30.3 | 31.8 |
| **400** | **1.9459, 1.3182** | **2.1634, 1.4082** | **2.2473, 1.4334** | **32.3** | **34.9** | **36.2** |
| 450 | 1.3831, 0.88768 | 1.5507, 0.95927 | 1.6332, 0.98162 | 35.8 | 38.1 | 39.9 |
| **480** | **1.1361, 0.71122** | **1.2927, 0.77388** | **1.3549, 0.79458** | **37.4** | **40.1** | **41.4** |

For 3991 Lev3, using its own samples and clock, we get **32.4%, 35.2%, 36.5%** at $u=400$. The 3991 data end at $u=456.80$. Only 3994 covers $u=480$. The increase across the listed checkpoints is consistent with the previously reported mismatch.

## 3. Extraction bias, numerical sensitivity and tail identification

### 3.1 Why matching matters

Our earlier submission compared low-order NR from $300$–$1200M$ with a linear fit from much greater distances. Equal polynomial degree alone did not match the finite-radius suppression. To measure that suppression within the linear model, let $F$ be the window RMS of a separate cubic intercept from 14 nominal radii spanning $1200$–$4800M$, with the same evolution, clock and sampling. Define the signed loss $B_N=100(1-L_N/F)$. This is a second finite-radius extrapolation.

| $u$ | $10^6 F$ | $B_2$ (%) | $B_3$ (%) | $B_4$ (%) | NR increase 2 to 3 | NR increase 3 to 4 |
|---:|---:|---:|---:|---:|---:|---:|
| 150 | 23.364 | 1.13 | −0.24 | −0.34 | 2.41% | 0.65% |
| 200 | 10.937 | 2.38 | 0.12 | −0.17 | 3.91% | 0.98% |
| 300 | 3.4508 | 4.87 | 0.64 | −0.25 | 7.52% | 2.47% |
| 400 | 1.4310 | **7.89** | 1.60 | −0.17 | **11.18%** | 3.88% |
| 480 | 0.79482 | **10.52** | 2.64 | 0.03 | **13.78%** | 4.81% |

The last two columns use the lower order in each pair as denominator. Changing the control among degrees 2–4 over $1200$–$4800M$ or $1800$–$4800M$ gives $B_2$ of 7.77–8.06% at 400 and 10.35–10.59% at 480. A negative loss means a slight overshoot of the control. We **use $L_N$ directly** in the matched comparison. We do not also rescale the NR data by $B_N$.

![Matched excess over linear infall and linear extrapolation loss by order, 150 to 480 remnant masses](comparison.png)

*Left, the excess $E_N$ for 3994 Lev3. Right, the linear loss $B_N$ relative to the larger-radius control. Lines connect the sampled times. Both panels show systematic changes with order.*

We also evolved the homogeneous linear exterior in outgoing, compactified coordinates from a single surface to future null infinity. Using the history at $r\simeq300M$ gives a loss of **7.85% at 400 and 10.48% at 480** for the near order-2 fit. [The derivation and tests](exterior_control.md) include changes of surface, grid and radial degree and a flat-space analytic solution. Both procedures use the same interior perturbation calculation. Their agreement tests the linear extraction only.

To isolate the effect of matching, hold the window and $A_2$ fixed. At 400 the larger-radius control gives $100(1-F/A_2)=26.46\%$. Switching from $F$ to $L_2$ adds $B_2 F/A_2=5.80$ percentage points, giving $32.26\%$. The original 25.2% also used a point estimator and three independently peak-aligned, more distant observers. [audit_previous.py](audit_previous.py) reconstructs that calculation. With the matched extraction, the single-time results at 400 are 32.2%, 35.2% and 35.6%.

The order shift is directional. Combining it in quadrature with a resolution difference and interpreting the result as random scatter would be unjustified. At 400 and 480 higher orders reduce the linear loss. They also allow larger amplification of errors at individual radii. For the 24 linear observers, the sums of the absolute intercept weights are 6.57, 18.22 and 52.55 for orders 2, 3 and 4. These factors describe worst-case sensitivity to input perturbations of equal maximum size. They give no reason to treat order 4 as exact.

### 3.2 Separate checks

**Resolution.** We repeat the full comparison with the same linear solution on each resolution's native epochs, using that level's own mass and peak time. Here are the excesses in percent for 3994, with the same $N$ on both sides in each column.

| $u$ | NR level | $E_2$ | $E_3$ | $E_4$ |
|---:|:---|---:|---:|---:|
| 400 | Lev1 | 17.4 | 9.9 | 13.2 |
| 400 | Lev2 | 33.5 | 36.1 | 37.0 |
| 400 | Lev3 | 32.3 | 34.9 | 36.2 |
| 480 | Lev1 | −8.0 | −23.8 | −29.5 |
| 480 | Lev2 | 38.2 | 40.6 | 41.9 |
| 480 | Lev3 | 37.4 | 40.1 | 41.4 |

The two finest levels agree in sign at both times. Across **all** levels and orders the observed ranges are 9.9–37.0% at 400 and −29.5% to +41.9% at 480. Lev1 differs strongly at late times even though all three peak times agree to within $10^{-6}M$. An [independent decoding and rotation check](report.md#independent-check-of-the-two-equal-mass-inputs) reproduces the Lev1 data. We do not extrapolate in grid spacing.

**Sensitivity of the comparison.** Each entry below is the **largest absolute change in $E_N$ in percentage points** across the three degrees at that time. We change one analysis choice per row. The two width changes use the fine grid as their common reference. All other rows use the baseline.

| Change | $u=150$ | $u=400$ | $u=480$ |
|---|---:|---:|---:|
| 3994 Lev3 to Lev2, at each order | 1.418 | 1.254 | 0.813 |
| 3994 Lev3 to Lev1, at each order | 8.046 | 24.987 | 70.892 |
| Linear grid $0.20$ to $0.125$, width 0.6 | 0.094 | 0.034 | 0.028 |
| Width 0.6 to 0.4 or 0.8 at grid 0.125 | 0.035 | 0.007 | 0.006 |
| Interpret radius labels as $r_*$ and fit in $1/r_*$ | 0.181 | 0.152 | 0.150 |
| Use every second linear observer starting at 300 | 0.126 | 0.487 | 0.587 |
| RMS half-width 2.5 to 1.25 or 5 | 0.038 | 0.410 | 0.476 |
| Single central sample in place of RMS | 0.045 | 0.625 | 0.750 |

The Lev2–Lev3 agreement also varies with time. At 250 the largest shift is 3.45 points. At 300 the [survey check](results_sxs.json) gives a ratio of 0.38 for the order-2 RMS differences of magnitudes between levels (Lev2–1 divided by Lev3–2, using Lev3 mass and epochs). We do not infer uniform convergence or a total error bar from these checks.

The linear solver uses zero outer cells on both sides. The earliest continuum return from the truncated initial source via either boundary has $\tau>1226$ for the tested grids, beyond the stored segment ending at $\tau=1040$. Moving both boundaries outward by $200M$ changes the tabulated excesses by less than 0.001 percentage point. Using two zero initial time slices as in the earlier solver changes them by less than 0.005 point. These checks concern this linear calculation only. A change of physical initial data, source dynamics or gauge is a separate modeling uncertainty.

**Curvature check.** On 3994 Lev3, compare the change in complex news to the integral of the separately supplied $P=rM\Psi_4^{20}$. For each interval $[a,b]$, shift both endpoints by the same $\delta$ from −2.5 to 2.5 in steps of 0.1. We spline both series and report $100\|\Delta N_{20}+(M_f/M)\int_{a+\delta}^{b+\delta} P\,du\|_\delta / \|\Delta N_{20}\|_\delta$, using RMS over offsets and the SXS sign convention.

| Interval | Order 2 | Order 3 | Order 4 |
|---|---:|---:|---:|
| 200–300 | 0.54% | 0.17% | 0.59% |
| 300–400 | 2.00% | 0.69% | 1.17% |
| 400–480 | 2.25% | 9.00% | 3.43% |

Agreement worsens on the last interval, particularly at order 3. These discrepancies refer to **changes** of the news. The two products share the NR evolution and parts of the processing. A constant offset cancels in $\Delta N_{20}$, so agreement here leaves the absolute news level uncertain.

### 3.3 Size relative to ringdown and effective decay

The news peak provides a fixed scale as ringing decays. As a check on using raw news in §2, we also fit a damped oscillatory signal $Q$ on $20\le u\le80$ by linear least squares. We use the Schwarzschild fundamental and first overtone $M_f\omega=0.37367168-0.08896232i,\ 0.34671099-0.27391488i$ and their partners $-\omega^*$, with time dependence $\exp(-i\omega u)$. We compare the RMS of the complex residual $N_{20}-Q$ to a rational-filter residual. [qnm_tools.py](qnm_tools.py) integrates backward with piecewise-linear input and shifts the output time by $\sum_\omega 2|\operatorname{Im}\omega|/|\omega|^2$ for the low-frequency component. Finite data length can contaminate that filter near the endpoint. Neither subtraction enters $E_N$.

| $u$ | Raw RMS | Fitted ringing RMS | Subtracted RMS | Filtered RMS |
|---:|---:|---:|---:|---:|
| 80 | 1.570e−3 | 1.153e−3 | 4.562e−4 | 4.918e−4 |
| 100 | 2.520e−4 | 1.245e−4 | 2.866e−4 | 2.920e−4 |
| 120 | 1.536e−4 | 3.619e−5 | 1.892e−4 | 1.890e−4 |
| 140 | 1.272e−4 | 4.371e−6 | 1.299e−4 | 1.297e−4 |
| 150 | 1.090e−4 | 1.382e−6 | 1.093e−4 | 1.094e−4 |
| 200 | 5.269e−5 | 1.689e−8 | 5.269e−5 | 5.271e−5 |

All four columns refer to 3994 Lev3, order 2, divided by $N_{\rm pk}$. Interference allows the residual to exceed the raw amplitude. At $u=150$, the residual RMS is about 79 times the **model** ringing RMS. Varying the fit interval among $[15,75]$, $[20,80]$ and $[25,85]$ gives a residual between $1.0932\times10^{-4}$ and $1.0944\times10^{-4}$ of peak there. The extrapolation of $Q$ depends on the fit model and loses physical significance at very late times.

For decay we give the local news slope $s=d\ln |N_{20}|/d\ln u$. The convention of De Amicis et al. (Eq. 1) is $p=1+s$. On a grid of spacing 0.2 we smooth the amplitude with linear Savitzky–Golay windows of widths 20 then 6, differentiate in log coordinates, and smooth the slope over 20. We use centered windows at every reported epoch, including those after 400.

| $u$ | Order 2 RMS / peak | Order 3 RMS / peak | Order 4 RMS / peak | $s_2$ | $s_3$ | $s_4$ |
|---:|---:|---:|---:|---:|---:|---:|
| 150 | 1.090e−4 | 1.117e−4 | 1.124e−4 | −2.52 | −2.48 | −2.47 |
| 200 | 5.269e−5 | 5.476e−5 | 5.529e−5 | −2.59 | −2.53 | −2.51 |
| 300 | 1.815e−5 | 1.951e−5 | 2.000e−5 | −2.66 | −2.56 | −2.51 |
| 400 | 8.292e−6 | 9.219e−6 | 9.576e−6 | −2.84 | −2.72 | −2.69 |
| 480 | 4.841e−6 | 5.508e−6 | 5.773e−6 | −3.07 | −2.93 | −2.89 |

These slopes are sensitive to smoothing and order. For instance, the unsmoothed order-2 news slope at 400 is −2.66. They are appreciably shallower than the asymptotic Schwarzschild quadrupole expectation $s=-5$ ($p=-4$).

## 4. What the mass-ratio test tells us

The $q=1,2,3$ series uses **3991, 3997, 3998**, all with $R_{\rm out}=4000M$. At each common checkpoint we fit the three amplitude magnitudes divided by $\eta$ to $c_1+c_2\eta$ by ordinary least squares. The diagnostic $100(0.25\,c_2/c_1)$ measures the fitted slope relative to the fitted intercept. It is neither a fraction of the total NR signal nor a decomposition by physical source.

| Estimator at $u=400$ | Order 2 | Order 3 | Order 4 |
|---|---:|---:|---:|
| Point amplitude, as in the earlier fit | 8.31% | 13.90% | 7.01% |
| RMS as in §2 | 8.36% | 11.32% | 9.75% |

For the point estimate at $u=400$ and order 2, the three scaled amplitudes in units of $10^{-6}$ are 1.94880, 1.91950 and 1.91060. Just fitting pairs gives 15.65% for $q=1,2$, 8.51% for $q=1,3$ and 3.44% for $q=2,3$. We omit 480 from the regression because 3991 ends earlier. The released numbers use the unrounded catalog masses.

Even with a fixed positive test-mass intercept, the three measurements alone impose no bound on the quadratic coefficient if higher terms in the amplitude expansion are unrestricted. For any positive differentiable interpolant $f(\eta)$ of the scaled amplitudes, multiply it by $\exp[\lambda\eta\prod_i(1-\eta/\eta_i)]$. Values at zero and the three measured $\eta_i$ are unchanged, while the logarithmic derivative at zero changes by $\lambda$. [The certificate](identifiability.md) gives the construction and its scope. The measured residual can also reflect changes to the trajectory at finite mass ratio, evolution of the background, initial data and extraction. We assign none of it uniquely to a nonlinear sourced tail.

## 5. Eccentric and spinning systems remain unresolved here

The broader tables contain 34 SXS simulations and six Bondi Cauchy-characteristic extraction (CCE) cases. They record **waveform and sensitivity diagnostics only** outside the head-on comparison. Resolution differences do not capture a bias shared by several resolutions. Even the total mode amplitude need not bound one component when other contributions can interfere.

### 5.1 Order check on candidate signals

The entries are unnormalized RMS news amplitudes from the indicated strain orders, in units of $10^{-6}$, before division by $\eta$ or peak. The last column is the ratio of orders 4 and 2. See [results_extrap_audit.json](results_extrap_audit.json), which also includes the catalog curvature mode $\Psi_4^{20}$ at orders 2, 3 and 4.

| SXS:BBH | $u$ | Order 2 | Order 3 | Order 4 | Ratio |
|---|---:|---:|---:|---:|---:|
| 3994, head-on reference | 400 | 0.48646 | 0.54086 | 0.56182 | 1.15 |
| 3873, radial member of AlmostHeadOn | 140 | 8.2174 | 16.371 | 32.179 | **3.92** |
| 3885, grazing | 140 | 3.9839 | 8.2529 | 15.962 | 4.01 |
| 3889, grazing | 140 | 3.9132 | 8.5654 | 15.667 | 4.00 |
| 1136, spinning eccentric | 200 | 0.29549 | 0.43242 | 0.67121 | 2.27 |
| 1136, spinning eccentric | 300 | 0.13957 | 0.31637 | 0.58009 | **4.16** |
| 2527, nonspinning eccentric | 300 | 0.017991 | 0.15585 | 0.18872 | **10.49** |
| 2527, nonspinning eccentric | 400 | 0.018963 | 0.020968 | 0.035393 | 1.87 |

For [2527](https://data.caltech.edu/records/6a82g-wdk64) we added the previously omitted higher-order waveforms. The catalog gives an eccentricity of 0.799 at the reference time. Its eccentricity at plunge is a separate quantity. Neither the small order-2 signal in this case nor the large changes in [1136](https://data.caltech.edu/records/zb64f-jw828) and [3873](https://data.caltech.edu/records/2tbr3-wtz58) provide calibrated limits. The changes also do not establish that the entire signal is spurious.

### 5.2 CCE and spin

The [SXS BBH CCE catalog](https://data.caltech.edu/records/dg36q-8nm21) comparison in [results_cce.json](results_cce.json) uses the largest and next-largest available worldtubes. At $u=140$ the equal-mass nonspinning case has $(2,0)$ RMS $1.29\times10^{-6}$ of peak. The RMS change of the magnitude with worldtube radius is $1.02\times10^{-6}$ of peak, versus $3.91\times10^{-9}$ between the two resolutions. In the equal-mass aligned-spin case (`bbh_q1_aligned_chi0_6`) the corresponding numbers are $2.13\times10^{-6}$, $1.23\times10^{-6}$ and $4.97\times10^{-10}$. The raw $(2,2)$ amplitudes at that time are $1.61\times10^{-5}$ and $7.39\times10^{-5}$ of peak, respectively, and include ringing. The worldtube variation and short durations impede a tail comparison. A backward filter also depends on how the signal ends.

These cases illustrate why we report neither detections nor upper limits across the inspiral survey. The dependence on eccentricity and progenitor spin still needs separation of ringing, memory-related radiation and extraction systematics in a consistently fixed remnant frame. Longer waveforms and independent extraction or matching checks, such as those motivated by [Ma et al. (2025)](https://arxiv.org/abs/2412.06906), would help.

## 6. Reproduction

Run from the folder containing this document with Python 3.10 or later. The offline comparison uses NumPy and SciPy. The verification includes a [check of the printed tables](verify_tables.py) at the displayed precision. The optional HDF5 decoding uses h5py and curl. For a single thread use

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 verify.py
python3 compare_orders.py
python3 exterior_control.py
```

- [nr_samples.npz](nr_samples.npz) and [nr_metadata.json](nr_metadata.json) hold derived native-time series, masses, peaks and radius labels. [nr_sources.json](nr_sources.json) lists the SXS Collaboration v3.0 records, file sizes and catalog checksums. `python3 prepare_nr.py --fetch --check` downloads the pinned raw subset and compares a fresh decoding to the archive. Omit `--check` to regenerate the archive. [verify_reader.py](verify_reader.py) optionally cross-checks the two equal-mass head-on inputs using the SXS Python package.
- [rwz_samples.npz](rwz_samples.npz) contains signed observer samples. `python3 linear_scan.py --check` repeats the evolutions and compares them to the archive. Omit `--check` to regenerate it.
- [compare_orders.py](compare_orders.py) generates [comparison.csv](comparison.csv), [results_headon_sep.json](results_headon_sep.json) and [results_extrap_audit.json](results_extrap_audit.json). The JSON includes control fits, variation by order, the 3991 cross-check, regression inputs, local exponents and ringdown diagnostics. All percentages use the denominator specified in the relevant section.
- [exterior_control.py](exterior_control.py) generates [results_exterior.json](results_exterior.json). [plot_orders.py](plot_orders.py) recreates the figure with Matplotlib.
- [results_sxs.json](results_sxs.json), [results_summary.csv](results_summary.csv) and [results_cce.json](results_cce.json) give the broader sample diagnostics. [The reproduction notes](report.md) describe the optional catalog rebuild and verification.
