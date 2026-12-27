# PC-011971 · Ringdown start times and the choice of overtone reference

## 1. Partial result

For the spherical $(2,2)$ strain in complex white noise, a three-mode Kerr fit can meet a one-sigma remnant-bias criterion while its second-overtone amplitude is still sensitive to the reference used to judge it. We measure the two effects separately. All times below are offsets from the $|h_{22}|$ peak in units of the catalog remnant mass $M_f$. SNR means **peak to end**, even when the fit starts later.

* **Mass ratio.** With $n=0,1,2$ (N2) and SNR 100, the nonspinning $q=1$ and $q=15$ examples give remnant mass and spin starts of **1.6 and 3.5**, and residual-SNR starts of **4.4 and 3.0**. Varying the second-overtone reference start in the original truncated basis and repeating at two resolutions gives **6.2–10.2 and 5.8–9.1** for magnitude consistency. Using higher-order references gives **7.2–12.2 and 6.1–15.7**. These higher-order fits are unstable at both endpoints. We withdraw the earlier estimate of a $3.3\,M_f$ physical decrease.
* **Aligned spin.** At nearly equal masses the N2 remnant start goes from 0.0 at $\chi_{\rm eff}=-0.969$ to **16.6** at $+0.994$ (21.8 at SNR 500 for the latter). For SXS:BBH:0178, reference fits through $n=4$ and 5 including $(3,2,0)$ give **$|C_{222}|=102.4$–$110.6$**. The SNR-100 magnitude start is **22.1–22.8** for N2 and **21.1–21.7** when the *target* also includes $(3,2,0)$.
* **Interpretation.** These ranges span the specified fits. They quantify sensitivity, without assigning probabilities or bounding the true excitation. A small residual, a small remnant bias and agreement with a fitted magnitude are distinct tests. Even for 0178, the phase changes across the higher-order reference fits. This calculation does not establish a time of unbiased physical mode recovery.

### What this addresses

The [spectroscopy review](https://arxiv.org/html/2505.23895v3) discusses stability under changes of fit start. The roughly $8\,M_f$ benchmark in the problem concerns a different stability test. [Crescimbeni et al.](https://arxiv.org/abs/2511.02915) compare NR-calibrated waveforms by mismatch. [Völkel and Dhani](https://arxiv.org/abs/2507.22122) study linearized systematic biases and their statistical interpretation. [Kuntz](https://arxiv.org/abs/2611.05472) obtains a convergence time near $9.4M$ for an ISCO plunge into Schwarzschild. That limit concerns a different source and an expansion with different content. We draw no bound or extrapolation from it. The [high-overtone study by Coleman and Finch](https://arxiv.org/abs/2512.08098) also emphasizes correlations among fitted amplitudes.

Here the advance is an **NR-based comparison of SNR-scaled criteria for specified free-amplitude models** on a discrete sample. The inputs and rules can be fixed before examining detector data. The maps are conditional on the model, the reference prescription and the noise model. They leave open an independent calibration of the physical amplitudes and phases, simultaneous unbiased recovery of all frequencies and damping times, and general mode selection. Precessing sources, high eccentricity with tails, joint higher harmonics and quadratic modes, and a detector-specific parameter-space survey remain open.

## 2. Data, models and criteria

### 2.1 Sample and normalization

The archived SXS v3.0 sample contains 33 distinct simulations and 73 numerical resolutions. There are 17 nonspinning quasicircular binaries with $q=m_1/m_2\simeq1$–15, 11 further nearly equal-mass systems with spins along or opposite to the orbital axis, the GW150914-like 0305, three eccentric contrasts and the separate near-duplicate 1132. The spin sequence includes 1155 from the mass-ratio sequence. We use $\chi_{\rm eff}=(q\chi_{1z}+\chi_{2z})/(q+1)$ and distinguish it from the remnant spin $\chi_f$. IDs below omit the prefix `SXS:BBH:`.

`data/catalog_summary.json` gives the CaltechDATA record IDs, strain filenames and remnant parameters. `data/*.npz` contains peak-aligned modes from the extrapolated `Strain_N2.h5` files. This filename's N2 describes the SXS extrapolation. Throughout the fit analysis N2 instead specifies the maximum **overtone index**. The supplied reader uses the nearly axial corotating-frame rotation to approximate inertial modes. For each level the time origin is the quadratic-refined peak of the original $|h_{22}|$, before offset subtraction. The remnant metadata are held fixed between levels. Amplitudes retain the normalization of the stored strain.

As in the posted calculation, fit a constant and the Kerr 220 and 320 columns on the late raw waveform. Use the last $65\,M_f$ starting no earlier than 35, or the last $60\,M_f$ starting no earlier than 65 at $\chi_f>0.85$, subject to the sample checks in `estimate_and_remove_dc`. Subtract the fitted constant if its magnitude is below 0.005 and at least five formal least-squares standard errors. This is an offset-removal convention for correlated simulation data. Section 5 tests the raw waveform too.

For $t=(t_{\rm code}-t_{\rm peak})/M_f$, spline-interpolate the cleaned waveform $h$ at $\Delta t=0.1$ through $T=\min(100,t_{\max}-0.1)$, taking the last included grid point. Write
$$
\|a\|_u^2=\sum_{t_j\ge u} w_j |a(t_j)|^2,\qquad
\sigma=\frac{\|h\|_0}{\rho_{\rm peak}},\qquad
\rho(u)=\rho_{\rm peak}\frac{\|h\|_u}{\|h\|_0}.
$$
Here $w_j$ are trapezoidal weights recomputed on each segment. The noise-weighted real inner product divides $\operatorname{Re}\sum_j w_j a_j^* b_j$ by $\sigma^2$, with equal noise in both quadratures. The waveform normalization thus cancels from bias in sigma units.

### 2.2 Target fits

A mode label $\ell mn$ specifies a Kerr frequency $\omega_{\ell mn}$ with $\operatorname{Im}\omega<0$. We compute it by a Leaver continued fraction with a spheroidal angular eigensolve (`kerr_qnm.py`), continuing in spin from Schwarzschild. Fits use cubic interpolation on the spin grid. At trial start $u$ the design and the complex amplitude transported to the peak are
$$
 B_{jk}(u)=\exp[-i\omega_k(t_j-u)],\qquad
 C_k(u)=c_k(u)\exp(i\omega_k u).
$$
Fit the complex $c_k$ by weighted least squares. An order-$N$ model contains $22n$ for $0\le n\le N$, so N2 has three columns. The suffix `_mix`, or superscript $m$ on a time, adds a free 320 column in $h_{22}$. `N2_retro` adds the mirror fundamental to `N2_mix`. No $h_{32}$ data enter these fits.

The following tests use zero-noise offsets from the catalog values. For nonlinear parameters the fits profile over complex amplitudes and use bounded least squares initialized at the catalog parameters. We use the local Fisher covariance evaluated there with the best linear coefficients at those frequencies. Bounds and the local optimizer can affect the results, especially for weak modes. A Fisher unit is a local scale, without a guarantee of posterior coverage.

* $G$ requires the residual SNR of the fit with free mass and spin to be at most one.
* $K$ requires each absolute displacement in $M_f$ and $\chi_f$ to be at most one marginal Fisher standard deviation, including amplitude correlations. The fitted mass is in units of the catalog $M_f$. This is a componentwise criterion.
* $F$ tests the frequency and damping time of 220 with other frequencies fixed to Kerr. $H$ tests fractional frequency and damping-time deviations of 221 with mass and spin also free. Each uses the larger marginal bias in sigma units. These criteria need not imply that both quantities are measured precisely.
* $X_n$ tests the **magnitude** of the peak-referred $22n$ coefficient at fixed catalog frequencies. For $n=0$ the reference is the componentwise complex median from 220 and 320 fits starting at integer times 25–42. For $n=1$ it is the complex mean from the nine consecutive half-step starts with minimum relative complex spread between 10 and 28 in `N1_mix`. We retain these two benchmarks for comparison only. The concerns about interpreting a fitted reference as ground truth apply to them as well.

More explicitly, let $J$ be the waveform Jacobian including the real and imaginary amplitude columns, $W=\mathrm{diag}(w_j)$, and $V=[\mathrm{Re}(J^\dagger WJ)]^{-1}$ at unit noise. We scale the diagonal to unity for inversion and use a pseudoinverse for poorly conditioned matrices (condition number at least $10^{13}$, relative cutoff $10^{-12}$). The nonlinear tests $K,F,H$ compare $\max_a |\Delta\theta_a|/(\sigma\sqrt{V_{aa}})$ to one for their respective parameters. $G$ compares $\|h-h_{\rm fit}\|_u/\sigma$ to one. The mass and spin bounds are $[0.5,2]$ and $[-0.2,0.98]$. For $F$ the frequency and inverse damping time ratios are bounded by $[0.05,3]$ and $[0.05,5]$, and for $H$ both fractional shifts are bounded by $[-0.5,0.8]$.

For a fixed reference magnitude $A_*$ the second-overtone test uses
$$
 s_2(u)=e^{-\operatorname{Im}(\omega_{222})u}
 \sqrt{[(B^\dagger W B)^{-1}]_{222,222}},\qquad
 b_2(u;A_*)=\rho_{\rm peak}\,\beta_2(u;A_*)
 =\frac{\big||C_{222}(u)|-A_*\big|}{\sigma s_2(u)}.
$$
The inverse Gram diagonal gives the variance of either quadrature at unit noise. Circularity gives the same first-order radial variance, after transport to the peak. `reference_scan.py` computes this with a singular value decomposition (SVD). $s_2$ is evaluated for the **target** basis only. No reference uncertainty is added to $\sigma s_2$. Instead, the whole calculation is repeated for every reference. At low significance the radial approximation can fail, and $\sigma s_2$ grows rapidly with start time. A late pass can result from loss of information.

For any criterion the reported start is the first node $u$ on $-2,-1.5,\ldots,35$ for which the test passes at **every sampled start** from $u$ through
$$
 \min(35,\max(30,u+8)).
$$
We require at least two nodes and use the original log-linear interpolation of positive bias or residual ratios across the final transition into that passing interval. Otherwise we report the node. A value of $-2$ may be left-censored. A dash or JSON `null` denotes no qualifying start on the grid where a criterion applies. The principal threshold is one. Digits beyond the grid spacing describe the interpolation and numerical comparisons. They do not indicate physical accuracy. The auxiliary complex-coefficient comparison replaces the numerator by $|C_{222}(u)-C_*|$ and uses unit radius in two quadratures, a different test from a one-dimensional probability interval.

## 3. How the second-overtone reference changes the answer

### 3.1 Two reference scans

The reference start $s$ and trial start $u$ have different roles. Construct every $C_*$ by fitting the **same level** at fixed catalog frequencies on $[s,T]$, transporting to the same peak as the target, then set $A_*=|C_*|$. Each reference basis includes **320**, even when the target omits it.

* **R2** varies the original `N2_mix` reference over $s=8,8.5,\ldots,18$. It also includes the former estimator for comparison. That estimator scanned half-steps over 6–20, selected the seven consecutive starts minimizing $\max_j|C_j-\bar C|/|\bar C|$ and used their complex mean. A slowly rising curve can have a minimum of this statistic. R2 measures sensitivity within this truncated model.
* **R45** uses `N4_mix` and `N5_mix` at $s=8,8.5,\ldots,16$. These additional overtones enter the **reference extraction**. The tested N2 and `N2_mix` models still end at $n=2$. We use the full range across both orders for the corrected high-spin comparison. We also archive the intermediate `N3_mix` order and starts over 6–20 for all orders.

At each resolution evaluate $b_2$ and the persistence test **separately** for every fixed $C_*$. Pool the two highest available resolutions after computing the times. Thus R2 has 44 candidates and R45 has 68. All ranges are extrema over discrete choices, rounded only after taking extrema. We neither assume a monotone dependence on $A_*$ nor switch references as $u$ changes. Additional coarser resolutions are reported separately. These are sensitivity ranges conditional on the windows, orders and cleaning. They are not confidence intervals. With the same basis for reference and target, the point at $u=s$ even agrees by construction. Persistence helps exclude an isolated agreement, but the fits remain correlated.

As a descriptive magnitude check we report
$$
 D=\frac{A_{\max}-A_{\min}}{A_{\max}+A_{\min}}.
$$
A flag of $D\le 10\%$ means all the R45 magnitudes lie within 10% of the midrange across both orders, starts and levels. This stated tolerance is a diagnostic choice. It selects no individual fit and does not change the intervals. We check the phase and sensitivity to wider windows separately.

### 3.2 Drift and the mass-ratio comparison

The following are individual `N2_mix` reference magnitudes. The last column also shows what happens outside R2's point grid.

<!-- drift -->

| SXS level / $s$ | 8 | 10 | 12 | 14 | 16 | 18 | 20 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1155 Lev3 | 5.67 | 6.92 | 8.15 | 9.37 | 10.67 | 12.22 | 13.41 |
| 1155 Lev2 | 5.70 | 6.97 | 8.23 | 9.49 | 10.90 | 12.68 | 14.30 |
| 2477 Lev3 | 1.04 | 1.28 | 1.38 | 1.50 | 2.04 | 2.23 | 1.22 |
| 2477 Lev2 | 1.03 | 1.26 | 1.33 | 1.38 | 1.76 | 1.60 | 2.58 |
| 0178 Lev5 | 25.83 | 32.62 | 39.87 | 47.31 | 54.62 | 61.57 | 67.99 |
| 0178 Lev4 | 25.80 | 32.58 | 39.82 | 47.24 | 54.54 | 61.48 | 67.87 |

<!-- /drift -->

On 1155 every half-step from 8 through 18 increases the magnitude by at least 0.301 on Lev3 and 0.312 on Lev2. The original rule picked 17–20 and 12.5–15.5, giving 12.53 and 9.51. Their 24.1% difference conflates resolution and window switching. At fixed $s$ in 8–18, the largest relative resolution difference is only 3.71%, yet the high-level magnitude more than doubles. For 2477 the former 3.0% difference also gives little indication of the sensitivity over starts. The largest matched difference is 27.95%. All level differences here use the higher level as denominator.

At SNR 100 the magnitude and start ranges are as follows. “High” and “next” refer to the top two resolutions considered separately.

<!-- endpoints -->

| ID | Ref. | $A_\star$ | $D$ (%) | N2 high | N2 next | N2 both | N2 mix both |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1155 | R2 | 5.67–12.68 | 38.2 | 6.16–10.15 | 6.17–10.19 | 6.16–10.19 | 5.96–9.69 |
| 1155 | R45 | 6.84–20.64 | 50.2 | 7.16–11.71 | 9.97–12.18 | 7.16–12.18 | 6.89–11.53 |
| 2477 | R2 | 1.03–2.34 | 38.8 | 5.85–9.06 | 5.82–8.28 | 5.82–9.06 | 5.67–8.55 |
| 2477 | R45 | 1.12–27.96 | 92.3 | 6.13–15.42 | 6.26–15.66 | 6.13–15.66 | 5.95–15.10 |

<!-- /endpoints -->

Matching R2 point starts and resolution ranks between the two binaries gives $X_2(1)-X_2(15)=0.31$–$1.42$ on the top levels and $0.35$–$2.54$ on the next levels. Allowing independent R2 choices spans $-2.90$ to $+4.37$. With matched higher orders, starts and ranks the R45 difference spans $-8.26$ to $+5.85$. The lower-order comparison suggests an earlier magnitude start at $q=15$ when the reference choices are matched. The order check leaves even the sign of a physical trend unresolved.

![Dependence of the SNR-100 magnitude start on individual reference starts for 1155, 2477 and 0178.](figures/fig6_reference_dependence.png)

### 3.3 High-spin correction

For 0178 the effective binary spin is 0.994 and the remnant spin used for the frequencies is 0.950. The truncated estimate increases at **all 24 half-steps** between 8 and 20 on each of Lev5 and Lev4. The selected 17–20 means, 62.99 and 62.89, agree to 0.16% while sharing this drift. Replacing this reference changes the former SNR-100 starts of 17.03 (N2) and 16.04 (with mixing) to **22.12–22.81** and **21.06–21.73**. At $u=22$ on Lev5, N2 gives $|C_{222}|=70.97$ and $\sigma s_2=30.25$. The old magnitude is within that scale. Every R45 reference on that level is still outside it. The remaining SNR is 48.17, yet the magnitude estimate is only 2.35 radial error scales from zero. This ratio is sensitive to the strong correlations between the damped sinusoids.

An example illustrates why we tested each reference separately. On 0178 Lev5, taking truncated references at $s=8,15,18$ gives increasing magnitudes 25.83, 51.00 and 61.57, but the SNR-100 N2 starts first fall and then rise (23.86, 14.74 and 16.77). The target can move through a small reference and subsequently exceed it by more than one error scale. Evaluating only the endpoints of a magnitude interval would miss the early crossing.

For a comparison over the same reference starts, restrict 0178 Lev5 to $s=8$–16. The magnitude spans 25.83–54.62 at order 2 and 69.88–99.28 at order 3. Orders 4 and 5 give overlapping magnitude ranges on that level, although their phases still vary.

In the next table “Old high” is the superseded magnitude on the highest level. N4 and N5 show the new reference magnitudes separately on that level. R45 pools both orders on both levels. The maximum level difference compares $|C|$ at matched $(N,s)$. Phase spans are the ranges of unwrapped $\arg C$ on the highest level within each order, avoiding arbitrary phase origins between resolutions.

<!-- order -->

| ID | Old high | N4 high | N5 high | R45 both | $D$ (%) | Max level diff. (%) | Phase span 4 / 5 (rad) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1122 | 22.72 | 24.92–29.68 | 27.52–30.89 | 24.35–36.13 | 19.48 | 18.42 | 0.15 / 0.43 |
| 1123 | 25.40 | 28.43–36.26 | 31.41–43.75 | 27.70–43.75 | 22.47 | 26.71 | 0.09 / 0.14 |
| 2102 | 30.33 | 34.69–40.35 | 36.17–40.69 | 34.67–40.69 | 7.98 | 0.97 | 0.11 / 0.09 |
| 1497 | 35.11 | 41.53–47.80 | 45.19–47.98 | 41.53–48.72 | 7.97 | 3.99 | 0.16 / 0.04 |
| 0176 | 59.63 | 91.59–99.70 | 93.94–96.69 | 91.15–99.70 | 4.48 | 0.87 | 0.50 / 0.35 |
| 0172 | 60.27 | 95.75–103.27 | 98.27–100.64 | 95.75–104.91 | 4.57 | 3.63 | 0.51 / 0.34 |
| 0178 | 62.99 | 102.57–110.60 | 103.92–106.79 | 102.39–110.60 | 3.85 | 0.35 | 0.53 / 0.37 |

<!-- /order -->

![Peak-referred amplitude versus reference start. The two nonspinning panels use logarithmic vertical scales.](figures/fig5_amplitude_stability.png)

Five systems satisfy the stated magnitude tolerance (2102, 1497, 0176, 0172 and 0178). At 5% only 0176, 0172 and 0178 remain. Even on 0178 the phase spans 0.53 and 0.37 rad. The corresponding R45 complex-distance test for N2 at SNR 100 gives 22.22–23.84. Magnitude agreement alone does not imply a constant complex excitation.

As a window check, retain both orders and resolutions and change the reference interval. Each pair of columns gives $D$ in percent and the N2 SNR-100 magnitude start.

<!-- window -->

| ID | $D$ 10–14 | N2 10–14 | $D$ 8–16 | N2 8–16 | $D$ 6–20 | N2 6–20 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1122 | 15.6 | 12.81–14.33 | 19.5 | 12.38–14.34 | 51.5 | 10.25–15.93 |
| 1123 | 15.8 | 12.82–14.52 | 22.5 | 12.82–15.17 | 28.0 | 12.37–15.34 |
| 2102 | 4.8 | 14.24–14.78 | 8.0 | 13.86–14.78 | 55.7 | 8.05–14.78 |
| 1497 | 4.7 | 15.15–15.71 | 8.0 | 14.74–15.71 | 28.4 | 11.85–15.71 |
| 0176 | 2.5 | 21.11–21.49 | 4.5 | 20.76–21.49 | 8.6 | 20.01–21.49 |
| 0172 | 3.0 | 21.72–22.18 | 4.6 | 21.43–22.22 | 9.7 | 20.45–22.22 |
| 0178 | 2.3 | 22.40–22.81 | 3.9 | 22.12–22.81 | 7.8 | 21.36–22.81 |

<!-- /window -->

On 0178 Lev5 the maximum condition numbers of $W^{1/2}B$ over the stated windows are about 35, 959 and 2,616 for the reference models of orders 2, 4 and 5, respectively. The extra columns change the fitted magnitude and increase sensitivity to small waveform errors. Checking the linear solver alone cannot resolve this tradeoff.

The late high-spin shift on 0178 persists over 6–20. For 1497 and 2102 the wider interval materially changes the inference. We attach the 8–16 comparison explicitly to its window.

## 4. Parameter, SNR and mode comparisons

### 4.1 Nonspinning quasicircular binaries

The table gives $G,K$ on the highest level for the N2 target. Their subscripts denote SNR. The magnitude column and first three $X_2$ columns use R2, with the higher-order stress test at SNR 100 in the last column. None of these nonspinning examples meets the R45 tolerance. In the plot the two sets of range bars are offset slightly in $q$ for legibility. Lines connect the simulated cases to guide the eye.

<!-- mass -->

| ID | $q$ | $\chi_f$ | $G_{100}$ | $K_{50}$ | $K_{100}$ | $K_{500}$ | $A_\star$ R2 | $X_2$ 50 | $X_2$ 100 | $X_2$ 500 | R45 100 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1155 | 1.00 | 0.686 | 4.4 | 0.1 | 1.6 | 4.3 | 5.67–12.68 | 5.4–8.9 | 6.2–10.2 | 8.0–13.4 | 7.2–12.2 |
| 0593 | 1.50 | 0.664 | 4.1 | 0.2 | 1.7 | 4.5 | 5.10–10.85 | 5.3–8.5 | 6.1–9.8 | 7.9–12.8 | 8.0–11.7 |
| 1166 | 2.00 | 0.623 | 3.7 | 0.3 | 1.8 | 4.7 | 4.28–8.54 | 5.1–8.0 | 5.9–9.2 | 7.4–12.0 | 8.8–11.7 |
| 0259 | 2.50 | 0.581 | 3.4 | 0.4 | 2.1 | 5.4 | 3.58–7.95 | 4.9–8.0 | 5.7–9.1 | 6.9–13.2 | 7.0–17.7 |
| 1179 | 3.00 | 0.539 | 3.1 | 0.6 | 2.1 | 5.1 | 1.88–3.81 | 2.7–5.6 | 3.1–6.6 | 6.5–12.3 | 2.9–12.7 |
| 0294 | 3.50 | 0.504 | 2.9 | 0.6 | 2.2 | 5.4 | 2.87–9.58 | 4.9–9.2 | 5.8–10.4 | 7.1–15.1 | 8.4–20.1 |
| 1220 | 4.00 | 0.472 | 2.8 | 0.7 | 2.3 | 5.2 | 0.97–3.06 | 0.9–5.5 | 2.6–7.7 | 6.1–12.6 | 2.6–13.1 |
| 0295 | 4.50 | 0.443 | 2.9 | 0.9 | 2.5 | 5.4 | 1.82–3.79 | 3.7–6.6 | 4.4–7.7 | 6.6–10.6 | 4.0–15.6 |
| 0296 | 5.50 | 0.393 | 2.9 | 1.1 | 2.7 | 5.6 | 0.73–2.82 | 0.9–5.9 | 2.9–7.8 | 6.4–12.4 | 4.8–12.2 |
| 0297 | 6.50 | 0.354 | 2.7 | 1.1 | 2.8 | 5.7 | 1.78–2.44 | 4.8–5.9 | 5.6–7.0 | 7.0–9.3 | 6.0–13.9 |
| 0298 | 7.00 | 0.337 | 2.7 | 1.2 | 2.8 | 5.8 | 1.69–2.21 | 4.8–5.8 | 5.6–6.8 | 7.1–9.0 | 6.4–14.1 |
| 0195 | 7.76 | 0.313 | 2.8 | 1.3 | 3.0 | 6.0 | 1.59–2.43 | 4.8–6.4 | 5.6–7.4 | 7.0–9.9 | 7.3–13.8 |
| 0300 | 8.50 | 0.294 | 2.8 | 1.3 | 3.0 | 5.9 | 1.50–2.25 | 4.9–6.3 | 5.7–7.4 | 7.1–10.0 | 7.0–14.6 |
| 0301 | 9.00 | 0.282 | 2.9 | 1.5 | 3.2 | 6.1 | 1.51–2.52 | 4.9–6.8 | 5.7–7.9 | 7.1–10.6 | 7.8–13.9 |
| 0185 | 9.99 | 0.261 | 2.8 | 1.5 | 3.2 | 6.4 | 1.33–2.39 | 4.9–6.9 | 5.7–8.1 | 7.0–10.7 | 7.5–15.0 |
| 2480 | 14.00 | 0.200 | 3.0 | 1.7 | 3.4 | 6.5 | 1.09–2.40 | 5.0–7.7 | 5.8–9.0 | 7.1–12.0 | 4.2–15.3 |
| 2477 | 15.00 | 0.189 | 3.0 | 1.8 | 3.5 | 6.6 | 1.03–2.34 | 5.0–7.8 | 5.8–9.1 | 7.1–12.1 | 6.1–15.7 |

<!-- /mass -->

![Nonspinning start times at two SNRs. Vertical bars span reference choices and resolutions.](figures/fig1_nonspinning_Xq.png)

### 4.2 Nearly equal masses with aligned or antialigned spins

Superscript $m$ adds 320 in the **target**. These remnant and residual starts on the highest level use no fitted overtone reference.

<!-- spin -->

| ID | $\chi_{\rm eff}$ | $\chi_f$ | $G_{50}$ | $G_{100}$ | $K_{50}$ | $K_{100}$ | $K_{500}$ | $K^m_{50}$ | $K^m_{100}$ | $K^m_{500}$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1137 | -0.969 | 0.369 | -0.5 | 1.6 | -1.5 | 0.0 | 3.1 | -2.0 | -2.0 | 3.7 |
| 0329 | -0.800 | 0.427 | -0.2 | 2.0 | -1.2 | 0.3 | 3.4 | -2.0 | -2.0 | 4.2 |
| 2089 | -0.600 | 0.494 | 0.2 | 2.4 | -0.9 | 0.6 | 3.7 | -2.0 | -1.0 | 4.8 |
| 1141 | -0.438 | 0.548 | 0.6 | 2.9 | -0.7 | 0.8 | 3.8 | -2.0 | -0.2 | 5.4 |
| 1155 | +0.000 | 0.686 | 2.2 | 4.4 | 0.1 | 1.6 | 4.3 | -0.6 | 2.4 | 7.4 |
| 1122 | +0.438 | 0.814 | 4.8 | 7.1 | 1.2 | 2.5 | 10.0 | 3.6 | 6.0 | 10.7 |
| 1123 | +0.500 | 0.831 | 5.4 | 7.7 | 1.4 | 3.9 | 11.0 | 4.3 | 6.7 | 11.4 |
| 2102 | +0.600 | 0.858 | 6.4 | 8.7 | 1.9 | 6.4 | 12.3 | 5.6 | 7.9 | 12.5 |
| 1497 | +0.675 | 0.877 | 7.3 | 9.7 | 4.7 | 8.0 | 13.6 | 6.8 | 9.0 | 13.6 |
| 0176 | +0.960 | 0.943 | 12.7 | 15.4 | 12.9 | 15.4 | 20.5 | 13.0 | 15.2 | 20.0 |
| 0172 | +0.979 | 0.947 | 13.3 | 15.9 | 13.5 | 16.0 | 21.2 | 13.6 | 15.8 | 20.6 |
| 0178 | +0.994 | 0.950 | 13.8 | 16.5 | 14.1 | 16.6 | 21.8 | 14.2 | 16.4 | 21.2 |

<!-- /spin -->

The second table gives R45 magnitude ranges and the corresponding start ranges at three peak-to-end SNRs. A dagger flags $D>10\%$, for which the $X_2$ entries illustrate instability.

<!-- spin_amp -->

| ID | $A_\star$ | $X_2$ 50 | $X_2$ 100 | $X_2$ 500 | $X_2^m$ 50 | $X_2^m$ 100 | $X_2^m$ 500 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1137† | 0.06–153.18 | 0.3–15.2 | 2.40–16.70 | 5.0–19.9 | [-1.0, 14.6] | 0.60–16.07 | 4.6–19.3 |
| 0329† | 3.31–90.82 | 4.8–14.2 | 5.79–15.72 | 7.7–19.1 | 4.5–13.5 | 5.55–15.03 | 7.8–18.4 |
| 2089† | 5.75–46.73 | 6.6–12.7 | 7.81–14.31 | 10.6–18.0 | 6.2–12.0 | 7.44–13.58 | 10.2–17.1 |
| 1141† | 6.43–49.14 | 6.8–13.0 | 8.07–14.60 | 10.9–18.2 | 6.4–12.3 | 7.68–13.85 | 10.5–17.4 |
| 1155† | 6.84–20.64 | 6.3–10.6 | 7.16–12.18 | 8.6–16.0 | 5.9–10.0 | 6.89–11.53 | 8.6–15.0 |
| 1122† | 24.35–36.13 | 11.0–12.7 | 12.38–14.34 | 15.5–18.1 | 10.4–12.0 | 11.79–13.62 | 14.8–17.2 |
| 1123† | 27.70–43.75 | 11.5–13.5 | 12.82–15.17 | 16.0–19.1 | 10.9–12.8 | 12.24–14.42 | 15.3–18.2 |
| 2102 | 34.67–40.69 | 12.4–13.2 | 13.86–14.78 | 17.0–18.3 | 11.8–12.5 | 13.22–14.09 | 16.3–17.5 |
| 1497 | 41.53–48.72 | 13.3–14.1 | 14.74–15.71 | 17.9–19.3 | 12.6–13.4 | 14.07–14.99 | 17.2–18.5 |
| 0176 | 91.15–99.70 | 18.9–19.5 | 20.76–21.49 | 25.1–26.2 | 17.9–18.5 | 19.77–20.49 | 24.0–25.0 |
| 0172 | 95.75–104.91 | 19.5–20.2 | 21.43–22.22 | 25.9–27.3 | 18.5–19.2 | 20.40–21.17 | 24.7–26.0 |
| 0178 | 102.39–110.60 | 20.2–20.7 | 22.12–22.81 | 26.8–27.8 | 19.1–19.7 | 21.06–21.73 | 25.6–26.6 |

<!-- /spin_amp -->

![Spin dependence of the two target models. Orange bars are the truncated-reference sensitivity check.](figures/fig2_aligned_spin_Xchi.png)

### 4.3 Eccentric contrasts, benchmark and resolution caution

At SNR 100, compare 1355 and 1363 to 1155, and 1370 to 1166. The column $e_0$ gives the catalog eccentricity. 0305 is the unequal-spin benchmark. 1132 is a separate nearly equal-mass low-spin simulation kept outside the primary sequences.

<!-- contrast -->

| ID | $q$ | $e_0$ | $G$ | $K$ | $F$ | R2 N2 | R2 N2 mix | R45 N2 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1155 | 1.00 | 0.0000 | 4.4 | 1.6 | 4.7 | 6.2–10.2 | 6.0–9.7 | 7.2–12.2 |
| 1355 | 1.00 | 0.0953 | 4.5 | 1.6 | 4.7 | 6.2–10.1 | 6.0–9.6 | 4.0–11.6 |
| 1363 | 1.00 | 0.3507 | 4.2 | 1.3 | 4.4 | 6.1–9.8 | 5.8–9.3 | 7.2–11.9 |
| 1166 | 2.00 | 0.0004 | 3.7 | 1.8 | 4.1 | 5.9–9.2 | 5.7–8.8 | 8.8–11.7 |
| 1370 | 2.00 | 0.2924 | 3.8 | 1.9 | 4.2 | 6.0–9.6 | 5.7–9.2 | 8.3–12.0 |
| 0305 | 1.22 | 0.0010 | 4.6 | 1.6 | 4.7 | 6.2–10.1 | 6.0–9.6 | 5.2–11.4 |
| 1132 | 1.00 | 0.0000 | 4.0 | 1.0 | 3.8 | 3.5–14.5 | 2.0–14.0 | 11.0–20.8 |

<!-- /contrast -->

The three eccentric examples have similar remnant starts to their quasicircular counterparts. This small comparison does not calibrate eccentricity dependence. The phase-maximized peak-to-end mismatch between the two highest resolutions is about $7.8\times10^{-5}$ on 1132 versus $5.6\times10^{-8}$ on 1155. Their $K_{500}$ values are 17.0 and 4.3. Such differences warrant caution at high SNR.

### 4.4 What the residual misses

Let $\hat h$ be the fixed-Kerr weighted projection for the target and $h_*$ any reference waveform in the same span. Orthogonality gives
$$
 d^2=r^2+p^2,\qquad
 (d,r,p)=\frac{1}{\|h\|_0}
  \left(\|h-h_*\|_u,\ \|h-\hat h\|_u,\ \|\hat h-h_*\|_u\right).
$$
Thus refitting amplitudes can remove a large component of a **reference-dependent** discrepancy. This identity holds for any such $h_*$ and cannot determine the physical one. The nonlinear residual used by $G$ does not enter it.

For N2 on the top resolution, keep the Section 2 lower-mode benchmarks fixed and insert each candidate **complex** $C_*$ for 222. Compute all three norms directly. The table gives separate extrema in each column. Column endpoints need not come from the same reference.

<!-- projection -->

| ID and ref. | $t_0$ | $r$ | $p$ | $d$ | $p/r$ | $100\beta_2$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1155 R2 | 0 | 0.06486 | 1.3724–6.2586 | 1.3739–6.2590 | 21.16–96.50 | 52.520–139.265 |
| 1155 R2 | 4 | 0.01795 | 0.1161–0.9138 | 0.1175–0.9140 | 6.47–50.90 | 5.618–22.102 |
| 1155 R2 | 6 | 0.00830 | 0.0404–0.3358 | 0.0413–0.3359 | 4.87–40.45 | 1.186–8.372 |
| 1155 R2 | 8 | 0.00344 | 0.0147–0.1204 | 0.0151–0.1205 | 4.27–35.02 | 0.067–3.056 |
| 1155 R2 | 12 | 0.00054 | 0.0045–0.0211 | 0.0046–0.0211 | 8.32–38.84 | 0.006–0.386 |
| 0178 R45 | 16 | 0.01648 | 0.6105–0.8553 | 0.6107–0.8555 | 37.03–51.89 | 8.433–9.751 |
| 0178 R45 | 20 | 0.00495 | 0.2157–0.3072 | 0.2158–0.3073 | 43.55–62.02 | 2.114–2.567 |
| 0178 R45 | 22 | 0.00263 | 0.1357–0.1950 | 0.1358–0.1950 | 51.62–74.16 | 1.045–1.310 |
| 0178 R45 | 24 | 0.00138 | 0.0904–0.1300 | 0.0904–0.1300 | 65.63–94.35 | 0.517–0.673 |

<!-- /projection -->

On 1155 at the peak, the R2 magnitude error spans about 53–139 Fisher units at SNR 100. At $u=6$ the residual already passes even for fixed frequencies, but all the listed R2 magnitude errors exceed one. At $u=8$ the magnitude test depends strongly on the reference. The previous single “absorbed fraction” is therefore not an estimate of a fraction of the physical signal. On the two examples, both families and the whole start grid, the maximum $|\operatorname{hypot}(r,p)-d|$ is below $1.6\times10^{-13}$.

![SNR dependence of the remnant criterion and variation of projected discrepancy and amplitude bias on 1155.](figures/fig3_snr_pythagorean_1155.png)

### 4.5 Other parameters and model content

$F,H$ and the lower-mode benchmarks use the conventions in Section 2. All entries here are at SNR 100.

<!-- other -->

| ID | $K$ | $F$ | $H^m$ | $X_0$ | $X_1$ | $X_0^m$ | $X_1^m$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1155 | 1.6 | 4.7 | 2.7 | -1.3 | 7.0 | 3.5 | 6.0 |
| 1220 | 2.3 | 3.1 | 0.1 | 2.0 | 5.1 | -2.0 | 4.4 |
| 0185 | 3.2 | 2.6 | 0.5 | 3.6 | 5.8 | 0.5 | 5.2 |
| 2477 | 3.5 | 2.8 | 1.0 | 3.9 | 6.3 | 1.1 | 5.7 |
| 0305 | 1.6 | 4.7 | 2.8 | -1.5 | 6.8 | 3.7 | 5.7 |
| 1497 | 8.0 | 9.3 | 8.7 | 9.5 | 9.4 | 9.7 | 7.4 |
| 0176 | 15.4 | 15.2 | 14.7 | 15.9 | 17.8 | 15.3 | 17.9 |
| 0172 | 16.0 | 15.8 | 15.2 | 16.4 | 18.7 | 15.8 | 18.6 |
| 0178 | 16.6 | 16.3 | 15.8 | 17.0 | 19.8 | 16.4 | 19.5 |

<!-- /other -->

The following ladder shows how changing mode content can move the remnant criterion, including to times before the peak. A lower $K$ does not establish that the added modes were excited or are individually measurable.

<!-- ladder -->

| ID | Model | $K_{20}$ | $K_{50}$ | $K_{100}$ | $K_{200}$ | $K_{500}$ | $K_{1000}$ | $G_{100}$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1155 | `N0` | 9.7 | 14.2 | 17.2 | 19.9 | 23.1 | 25.3 | 18.5 |
| 1155 | `N1` | 1.9 | 4.7 | 6.4 | 8.0 | 9.8 | 11.9 | 9.6 |
| 1155 | `N2` | -2.0 | 0.1 | 1.6 | 2.9 | 4.3 | 6.5 | 4.4 |
| 1155 | `N2_mix` | -2.0 | -0.6 | 2.4 | 4.8 | 7.4 | 9.2 | 3.6 |
| 1155 | `N2_retro` | -2.0 | -1.4 | 1.8 | 4.4 | 7.1 | 8.9 | 3.3 |
| 1155 | `N3` | -2.0 | -2.0 | -1.5 | -0.2 | 1.2 | 2.2 | 0.9 |
| 1155 | `N4` | -2.0 | -2.0 | -2.0 | -2.0 | -1.0 | 0.0 | -1.9 |
| 0185 | `N0` | 9.7 | 13.6 | 16.3 | 19.0 | 22.6 | 25.6 | 15.8 |
| 0185 | `N1` | 2.6 | 5.6 | 7.4 | 9.1 | 11.2 | 13.0 | 7.4 |
| 0185 | `N2` | -1.3 | 1.5 | 3.2 | 4.7 | 6.4 | 7.7 | 2.8 |
| 0185 | `N2_mix` | -2.0 | -1.2 | 0.8 | 2.5 | 4.6 | 6.0 | 2.0 |
| 0185 | `N2_retro` | -2.0 | -1.4 | 0.6 | 2.4 | 4.6 | 6.2 | 1.7 |
| 0185 | `N3` | -2.0 | -1.3 | 0.4 | 1.8 | 3.5 | 4.7 | -0.3 |
| 0185 | `N4` | -2.0 | -2.0 | -1.7 | -0.3 | 1.3 | 2.5 | -2.0 |
| 0178 | `N0` | 18.5 | 26.2 | 31.1 | — | — | — | — |
| 0178 | `N1` | 14.2 | 19.5 | 22.9 | 26.1 | 30.1 | 33.0 | 23.5 |
| 0178 | `N2` | 10.4 | 14.1 | 16.6 | 18.9 | 21.8 | 24.0 | 16.5 |
| 0178 | `N2_mix` | 11.1 | 14.2 | 16.4 | 18.4 | 21.2 | 23.3 | 15.6 |
| 0178 | `N2_retro` | 10.8 | 14.0 | 16.2 | 18.3 | 21.0 | 23.1 | 15.4 |
| 0178 | `N3` | 6.1 | 9.2 | 11.3 | 13.2 | 15.7 | 17.6 | 11.4 |
| 0178 | `N4` | 2.3 | 5.2 | 7.0 | 8.8 | 11.1 | 12.6 | 7.5 |

<!-- /ladder -->

A rank check identified a separate error in the optional `N2_retro` fits. The nominal zero-spin spline seed rounded slightly negative. The previous sign guard then allowed the mirror mode to follow 220. `kerr_qnm.py` now applies $\omega_{\ell,-m,n}(a)=-\omega_{\ell,m,n}^*(-a)$ on both sides of zero. We recomputed that variant. For 1155 at SNR 100, adding the mirror to `N2_mix` gives $K=1.83$ compared with 2.43. Neither N2 nor `N2_mix` uses the mirror column.

## 5. Sensitivity and checks

### 5.1 Vary the reference and target together

The first check shows variation of the reference within each resolution. Each row gives SNR-100 ranges on just that level. The primary two-level intervals do not include lower levels. In particular, Lev2 of 0178 gives much larger scatter.

<!-- resolution -->

| SXS level | Ref. | $A_\star$ | N2 | N2 mix |
| :--- | ---: | ---: | ---: | ---: |
| 1155 Lev3 | R2 | 5.67–12.53 | 6.16–10.15 | 5.96–9.65 |
| 1155 Lev2 | R2 | 5.70–12.68 | 6.17–10.19 | 5.97–9.69 |
| 1155 Lev1 | R2 | 5.73–13.12 | 6.18–10.31 | 5.98–9.80 |
| 2477 Lev3 | R2 | 1.04–2.34 | 5.85–9.06 | 5.69–8.55 |
| 2477 Lev2 | R2 | 1.03–1.88 | 5.82–8.28 | 5.67–7.83 |
| 0178 Lev5 | R45 | 102.57–110.60 | 22.12–22.81 | 21.06–21.73 |
| 0178 Lev4 | R45 | 102.39–110.48 | 22.12–22.81 | 21.06–21.73 |
| 0178 Lev3 | R45 | 101.84–110.18 | 22.09–22.79 | 21.02–21.72 |
| 0178 Lev2 | R45 | 117.28–213.50 | 21.63–25.90 | 20.87–25.10 |

<!-- /resolution -->

To isolate the two ways resolution enters, start with both fits on the highest level. For each point reference $(N,s)$, replace the reference magnitude, the target curve including its error scale, or both with their counterparts at the next resolution. The last three columns give the largest absolute N2 SNR-100 start change under each substitution. They need not add. The first numerical column instead varies $(N,s)$ within the high level and gives the full start span. This check omits the legacy window estimator. Cross-level substitutions enter only this diagnostic.

<!-- split -->

| ID | Ref. | Span on high | Change reference | Change target | Change both |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 1155 | R2 | 3.883 | 0.164 | 0.018 | 0.146 |
| 1155 | R45 | 4.551 | 3.698 | 0.018 | 3.681 |
| 2477 | R2 | 3.213 | 1.259 | 0.038 | 1.230 |
| 2477 | R45 | 9.285 | 3.949 | 0.043 | 3.992 |
| 2102 | R45 | 0.916 | 0.055 | 0.005 | 0.050 |
| 1497 | R45 | 0.881 | 0.235 | 0.003 | 0.232 |
| 0176 | R45 | 0.730 | 0.075 | 0.039 | 0.037 |
| 0172 | R45 | 0.661 | 0.310 | 0.069 | 0.248 |
| 0178 | R45 | 0.682 | 0.032 | 0.013 | 0.019 |

<!-- /split -->

For 1155 with R2, varying the reference start moves the crossing by 3.88 compared with at most 0.15 from changing both levels at fixed start. For 0178 with R45 the matched two-level change is below 0.02, far smaller than the shift from the old reference. On 2477 the higher-order reference itself is very sensitive to resolution.

The following N2 SNR-100 tests use only the top level. “Half step” changes waveform sampling from 0.1 to 0.05. “Finer grids” also halves the reference-start and target-start spacings to 0.25, retaining the old estimator on its original grid. “End 80” and “Cap 140” change the right endpoint subject to available data. “Direct roots” refines the interpolated frequencies at the catalog spin with continued-fraction depth 800 and angular padding 22 instead of 400 and 16, keeping the offset estimate fixed. “Raw” skips offset subtraction. Extra digits here display numerical sensitivity.

<!-- reference_grid -->

| ID and ref. | Base | Half step | Finer grids | End 80 | Cap 140 | Direct roots | Raw |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1155 R2 | 6.158–10.153 | 6.158–10.152 | 6.167–10.152 | 6.158–10.153 | 6.158–10.153 | 6.158–10.153 | 6.184–10.317 |
| 2477 R2 | 5.847–9.061 | 5.847–9.060 | 5.852–9.061 | 5.847–9.061 | 5.847–9.061 | 5.847–9.061 | 5.895–7.822 |
| 1497 R45 | 14.742–15.624 | 14.742–15.623 | 14.743–15.624 | 14.742–15.625 | 14.743–15.624 | 14.742–15.624 | 14.734–15.576 |
| 0176 R45 | 20.763–21.493 | 20.763–21.492 | 20.763–21.493 | 20.758–21.486 | 20.764–21.493 | 20.763–21.493 | 20.768–21.459 |
| 0172 R45 | 21.485–22.146 | 21.486–22.145 | 21.486–22.146 | 21.478–22.136 | 21.487–22.146 | 21.485–22.146 | 21.468–22.163 |
| 0178 R45 | 22.124–22.807 | 22.124–22.806 | 22.124–22.806 | 22.115–22.795 | 22.126–22.807 | 22.124–22.807 | 22.128–22.846 |

<!-- /reference_grid -->

The sampling variation is small for these entries compared with reference variation. The raw 2477 upper end changes from 9.06 to 7.82, so the low-spin amplitude results are also conditional on cleaning. `results/reference_convergence.csv` includes both targets, the actual end times and additional runs.

### 5.2 Numerical cross-checks

For comparison, the N2 remnant and residual criteria depend on waveform resolution but are independent of both reference families. The table uses the same start search on each of the two leading levels.

<!-- remnant_levels -->

| ID | High | Next | $G_{100}$ high | $G_{100}$ next | $K_{100}$ high | $K_{100}$ next | $K_{500}$ high | $K_{500}$ next |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1155 | Lev3 | Lev2 | 4.44 | 4.44 | 1.61 | 1.61 | 4.33 | 4.35 |
| 2477 | Lev3 | Lev2 | 3.04 | 3.06 | 3.52 | 3.51 | 6.60 | 6.52 |
| 2102 | Lev4 | Lev3 | 8.74 | 8.74 | 6.39 | 6.39 | 12.31 | 12.31 |
| 1497 | Lev3 | Lev2 | 9.69 | 9.69 | 8.02 | 8.03 | 13.60 | 13.62 |
| 0176 | Lev4 | Lev3 | 15.39 | 15.38 | 15.37 | 15.35 | 20.47 | 20.44 |
| 0172 | Lev4 | Lev3 | 15.91 | 15.95 | 16.03 | 15.99 | 21.18 | 21.21 |
| 0178 | Lev5 | Lev4 | 16.46 | 16.47 | 16.61 | 16.61 | 21.79 | 21.77 |

<!-- /remnant_levels -->

The time grid is rounded before applying start cuts to include coincident endpoints. For SNR 100, as the waveform spacing goes from 0.5 to 0.25, 0.1 and 0.05, the 1155 remnant start goes from 1.68 to 1.62, 1.61 and 1.60. For 0178 it goes from 16.65 to 16.62, 16.61 and 16.61. Ending the fit early matters more for the slowly decaying 0178 waveform. At end times 60, 80 and 100 its residual starts are 15.53, 16.26 and 16.46 and its remnant starts are 16.89, 16.71 and 16.61. Each end-time check also renormalizes the peak-to-end SNR.

`verify_revision.py` fits directly in a peak-referred basis on the waveforms. It removes all other columns by QR projection and uses the inverse norm of the remaining 222 column for the unit-noise error. On 3,724 fits across seven runs and their two top resolutions, the largest $|\Delta C|/\max(1,|C|)$ against the start-referred SVD is below $9\times10^{-12}$ and the largest relative error in the radial scale is below $8\times10^{-15}$. The script also recomputes 136,656 scalar magnitude crossings across 73 levels, both targets and eight SNRs, including diagnostic starts. It also checks 17,082 complex-distance crossings at SNR 100 and 4,128 entries in the default nonlinear map, including the lower-mode benchmarks. These checks address numerical implementation. They share the data and the frequencies.

The overtone labels follow continuation from Schwarzschild and are retained even if damping rates reorder. `verify_spectrum.py` repeats the continuations for $n=0,\ldots,5$ with a maximum spin step of 0.0025 instead of 0.005, visits each catalog spin directly and uses depth 800 and angular padding 22. Over the 33 simulations the largest absolute change in $M_f\omega$ is $8.66\times10^{-7}$ and the maximum residual of the refined continued fraction is below $8\times10^{-14}$. This is a consistency check using the same equations and zero-spin seeds. The “Direct roots” column in Section 5.1 tests the effect of refining all positive-frequency roots on the propagated starts.

This check also exposed a problem with the old standalone `qnm_omega` helper when called without a starting guess. Near high spin, large continuation steps could land on another root even with a small continued-fraction residual. At $\chi_f=0.95$ the former steps gave damping rates $-\operatorname{Im}(M_f\omega)$ of 0.37574 for 222 and 0.60152 for 224. Using a maximum spin step of 0.005 for overtones gives 0.26700 and 0.48678, in agreement with step 0.0025. `results/spectrum_check.json` records both calculations. The production splines already continued from spin zero in steps of 0.005 and did not use the coarse standalone paths.

### 5.3 Ancillary comparisons

The following checks do not independently calibrate $C_{222}$.

**The 320 column.** The suffix `_mix` specifies basis content only. A separate comparison in `compare_dw_and_convergence.py` fits 220 and 320 to the raw $h_{22}$ and $h_{32}$ separately on 25–55. On 0178 the ratio of fitted 320 magnitudes in those two harmonics is 8.39, whereas the ratio of angular mixing coefficients for a pure 320 contribution is 0.17. This two-mode check omits the higher overtones and uses different preprocessing. It illustrates why we do not identify the free column with a measured physical mixing amplitude.

**Posterior checks.** The seeded chains in `validate_mcmc_and_lsa.py` use flat priors on the fitted mass divided by the catalog mass in $[0.5,2]$, spin in $[-0.2,0.98]$ and the real and imaginary start coefficients. Integrating out the coefficients includes the Gram determinant. For 1155, N2, $u=8$ and SNR 100, the marginalized and eight-dimensional runs give mass and spin medians of $(0.994,0.675)$ and $(0.996,0.676)$, respectively. At SNR 20 the mass median is displaced by 0.77 posterior half-widths even though the local fit offset is below 0.01 Fisher units. The posterior scale used here and in the plot is half the 16th-to-84th percentile span. In 20 noisy injections on 1155 at $u=8$ and SNR 50, 16 mass intervals and 15 spin intervals between the 16th and 84th percentiles contain the catalog values. This sample is small for estimating coverage.

**Colored noise.** The spot check uses a regularized Toeplitz covariance from an analytic aLIGO spectrum on four systems and two masses. It takes the first passing node on $0,2,\ldots,26$ that passes through the last node, with end time 80. For 1155 at SNR 100 and $65\,M_\odot$, the colored-noise remnant start shifts from 0 to 2 when the waveform spacing halves from 0.5 to 0.25. The white-noise start is 2 at both spacings. At $200\,M_\odot$ the corresponding values are 4 for colored and 2 for white at both spacings. These are grid values without interpolation.

**Direct wave.** The direct-wave (DW) column follows [Dyer, Moore and Staelens, Eqs. 1–7](https://arxiv.org/html/2612.31193v1) with $(\alpha,\beta,\gamma)=(0.855,0.65,0.0088)$ and known peak time. It supplements 220 and 320 with or without 221. Its original search convention uses integer starts from $-15$ to 20 and checks through $\min(20,\max(16,u+5))$. For the model including 221 on 1155, the SNR-100 values of $G,K,X_0$ are $-2.62,-5.66,2.38$, respectively. The small changes from the posted direct-wave values reflect rounding the sampling grid before selecting start samples. The N2 comparisons use the Section 2 grid. These different searches and the supplied peak time limit the interpretation of earlier DW crossings.

![Direct-wave and remnant posterior comparisons.](figures/fig4_dw_and_mcmc_validation.png)

## 6. Reproduction

The supplied waveforms suffice for an offline run. `requirements.txt` records the tested versions for Python 3.10. From the directory containing this file, with NumPy, SciPy, mpmath and Matplotlib installed, run

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 reference_scan.py
python3 verify_revision.py --reference-only
python3 verify_spectrum.py
python3 analyze_ringdown_validity.py
python3 compare_dw_and_convergence.py
python3 validate_mcmc_and_lsa.py
python3 verify_revision.py
python3 make_tables.py --check
python3 make_figures.py
```

The first two Python commands reproduce and check the requested reference corrections independently of the nonlinear map. With the included results, `python3 verify_revision.py` and `python3 make_tables.py --check` suffice to audit the main numbers and tables. Omitting `--check` rewrites the numerical tables. The nonlinear map runs both N2 variants everywhere and the larger ladder on 1155, 0185 and 0178. `--all-models` extends that ladder to all rows. The fixed-frequency reference scan already includes all six targets in the supplied ladder that contain 222. `python3 kerr_qnm.py` runs additional frequency checks.

* `results/reference_curves.csv` gives each complex reference and the propagated times for the two primary targets. `results/target_curves.csv` gives target coefficients, scales and fixed-frequency residuals. In `reference_curves.csv` select `resolution_rank` 1 and 2 for the two leading levels. Join to `target_curves.csv` on `sid` and `lev`.
* `results/reference_ranges.json` contains the level-specific and pooled (`joint`) R2 and R45 intervals. `X` denotes magnitude consistency, `X_complex` the complex-distance test. `results/reference_projection.csv` and `results/reference_convergence.csv` support Sections 4–5.
* `results/sxs_validity_map.json` holds the other criteria and target curves. `results/convergence_and_dw.json`, `results/validation_mcmc_lsa_colored.json`, `results/spectrum_check.json` and `results/audit.json` hold additional checks. `results/README.md` illustrates how to trace endpoints to individual fits. `fetch_sxs_data.py` and `rpdmb_reader.py` document the optional data extraction from [CaltechDATA](https://data.caltech.edu/).
