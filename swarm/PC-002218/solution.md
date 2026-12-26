# PC-002218 · Localized crystal ordering after quenches of a truncated-and-shifted Lennard-Jones liquid at $T^{\ast}=0.58$ and $0.65$

**Partial result.** At fixed $P^{\ast}=5.68$, the kinetics of the three-dimensional truncated-and-shifted Lennard-Jones liquid support localized ordering at $T^{\ast}=0.58$ and $0.65$. On average, the largest crystal-like cluster reaches 40 particles sooner in larger boxes. In the largest box at each temperature in the original series, every such crossing preceded the first observation of 5% solid-like particles. The mean waiting time also falls at thresholds of 15 and 25 particles. In some smaller boxes even a cluster of 45 particles winds around a periodic direction (§2.4). **The reversible work of forming a critical nucleus remains undetermined.** The data allow both rapid activated nucleation and barrierless local ordering.

PC-002218 asks whether small perturbations grow in a locally equilibrated supercooled liquid. A short wait for a local signal (§2), a small change in a projected profile (§§3–4) and an ordering time comparable to structural relaxation (§5) have different physical meanings. None establishes that instability.

## 1. Model and observables

The particles have unit mass, with $\sigma=\varepsilon=k_B=1$ and time measured in $\tau_{\rm LJ}=\sigma\sqrt{m/\varepsilon}$. The pair potential is $v(r)=4(r^{-12}-r^{-6})-4(r_c^{-12}-r_c^{-6})$ for $r\le r_c=2.5$ and zero beyond, without a tail correction. The cubic periodic boxes have a common target pressure. For orientation, the two-phase slab in `data/cx_p568_nph2.csv` averages $T^{\ast}=1.0590$ over $60\le t\le125$ (27 frames, sample SD 0.0133). This is a temperature scale from one trajectory. No melting-point precision is needed for the size comparisons.

The original first-passage runs use velocity Verlet with step 0.005, stochastic velocity rescaling and isotropic stochastic cell rescaling. The integrator carries forces computed before the volume update into the next half kick. The comparisons refer to this discretization. The target temperature changes abruptly, with initial velocity rescaling. Density and structure then relax. The clock starts at the quench. These are transient measurements. In particular, sampling at constant target pressure does not establish a stationary metastable ensemble.

- **Bond-coherence clusters.** For neighbors within 1.40, form each particle's vector of neighbor-averaged degree-six spherical harmonics. A bond is coherent if the real scalar product of normalized vectors exceeds 0.50. A particle is solid-like with at least ten coherent neighbors (ten Wolde–Frenkel type criterion). Connect all such particles within 1.40, including pairs whose own bond is not coherent. The largest connected component has size $n_{\max}$.
- **Averaged bond order.** Average the local harmonic vectors over a particle and its neighbors following [Lechner and Dellago](https://arxiv.org/abs/0806.3345) before taking the rotational invariant $\bar q_6$. Use $\bar q_6>0.30$ and the same distance rule to define $n_{\max,\bar q_6}$. This changes the classifier but shares particles and trajectories with the first measure.
- **Other coordinates.** Global $Q_6$ combines all neighbor bonds. The energy per particle is $u=U/N$. Neither is a count of particles in a particular cluster.

Here “crystal-like” describes the local classifiers. We make no assignment of a bulk crystal phase or polymorph at first detection.

## 2. What the size series tests

### 2.1 First crossings at several thresholds

Let $t_m$ be the first recorded time with $n_{\max}\ge m$ and let $t_{\bar q,40}$ use the second classifier. A crossing allows overshoot and subsequent dissolution. It does not identify the eventual growing cluster. The table gives means ± sample standard errors over runs ($s/\sqrt{R}$). **All runs reached all four thresholds** in this table.

| $T^{\ast}$ | $N$ | Runs $R$ | $t_{15}$ | $t_{25}$ | $t_{40}$ | $t_{\bar q,40}$ |
|---|---:|---:|---:|---:|---:|---:|
| 0.58 | 500 | 24 | 10.89 ± 1.24 | 21.47 ± 2.60 | 27.37 ± 2.87 | 27.21 ± 2.86 |
| 0.58 | 1000 | 24 | 9.41 ± 1.09 | 14.30 ± 1.52 | 20.58 ± 2.37 | 20.96 ± 2.47 |
| 0.58 | 2000 | 15 | 5.87 ± 0.59 | 10.39 ± 0.99 | 14.84 ± 1.32 | 12.99 ± 0.96 |
| 0.58 | 4000 | 12 | 6.15 ± 0.45 | 8.08 ± 0.53 | 12.67 ± 1.28 | 12.93 ± 1.00 |
| 0.58 | 8000 | 6 | 4.73 ± 0.72 | 6.70 ± 0.74 | 10.17 ± 1.18 | 10.17 ± 1.21 |
| 0.65 | 500 | 20 | 12.68 ± 2.34 | 22.55 ± 3.73 | 32.33 ± 4.07 | 31.75 ± 3.89 |
| 0.65 | 1000 | 24 | 10.38 ± 1.21 | 16.46 ± 2.80 | 27.80 ± 4.05 | 27.62 ± 3.97 |
| 0.65 | 2000 | 12 | 10.10 ± 1.72 | 18.33 ± 1.76 | 23.92 ± 2.92 | 23.38 ± 1.66 |
| 0.65 | 4000 | 8 | 6.68 ± 0.99 | 13.10 ± 1.18 | 17.60 ± 1.62 | 17.25 ± 1.64 |

The endpoint decreases extend to 15 and 25, both below the kinetic reference in §3.3. They need not be monotone between adjacent sizes. For example, the mean $t_{15}$ at 0.58 increases slightly from 2000 to 4000 particles, and $t_{25}$ at 0.65 increases from 1000 to 2000.

The original methods report different preparations. $N=1000,2000$ started at $T_{\mathrm{eq}}^{\ast}=1.4$ and the other sizes at 3.0. Recording intervals were 0.1 for $N=500,1000$ and 0.2 for the larger boxes. Thus the endpoints share a preparation temperature, though compression, starting grids and sampling intervals may affect the trend. For $t_{40}$ the small-minus-large differences are 17.20 and 14.73, with approximate 95% Welch intervals [10.83, 23.57] and [5.68, 23.78] at 0.58 and 0.65. These quantify run-to-run variability under independent sampling, excluding systematic effects. The largest boxes have few runs. Different thresholds on one trajectory are correlated and seed labels can recur across temperatures.

![First crossings versus particle number for both temperatures](figures/fig2_system_size_and_Sk.png)

*Original size series.* Symbols in the top panels are displaced slightly in the horizontal direction for legibility. Lines connect sample means. The bottom panels describe the fraction of runs crossing 40 before 5% solid-like particles and the early shell-averaged structure factor (§2.3).

### 2.2 A limited null hypothesis

For each threshold we minimize $\sum_N (\bar t_N-f(N))^2/\mathrm{SE}_N^2$ over a constant or $f(N)=a+A/N$, including the largest box. Each entry gives the weighted sum of squared residuals followed by the degrees of freedom.

| $T^{\ast}$ | Model | $t_{15}$ | $t_{25}$ | $t_{40}$ | $t_{\bar q,40}$ |
|---|---|---:|---:|---:|---:|
| 0.58 | constant | 27.19 / 4 | 49.30 / 4 | 41.27 / 4 | 40.28 / 4 |
| 0.58 | $a+A/N$ | 4.34 / 3 | 0.40 / 3 | 1.21 / 3 | 3.65 / 3 |
| 0.65 | constant | 9.64 / 3 | 10.39 / 3 | 15.91 / 3 | 17.32 / 3 |
| 0.65 | $a+A/N$ | 1.87 / 2 | 3.84 / 2 | 2.09 / 2 | 3.58 / 2 |

The original constant-mean $t_{40}$ tests give nominal $p=2.36\times10^{-8}$ and $0.00118$ under a Gaussian approximation with fixed errors. These are unadjusted diagnostics. In reality the errors are estimated and the times can be skewed. We use these results to disfavor only a collective scenario predicting **size-independent mean first passage for these observables**. They do not test all collective modes. We assign no nucleation rate to $A$.

To see the ambiguity, take $M\propto N$ independent regions and a common lag $a$. In one model each region awaits an exponential activated escape of rate $k$. In another, every small positive perturbation grows deterministically as $x(t)=x_0e^{k(t-a)}$ after the lag, with $x_0$ uniform on $(0,1)$ and detection at 1. The probability of no detection in one region at $t\ge a$ is $e^{-k(t-a)}$ in **both** models. The first of $M$ has mean $a+1/(Mk)$. If both models continue with the same deterministic growth after detection, higher thresholds simply add the same delays to either clock. This [counterexample](clock_example.md) shows the ambiguity of a decreasing size law. It is not a fit to the trajectories.

### 2.3 Evidence for localized order

At $N=4000$, $t_{40}$ precedes the first frame with 5% solid-like particles in 12/12 runs at 0.58 and 8/8 at 0.65. At the first crossing of 40, 5/12 and 6/8 runs, respectively, already have at least two disconnected clusters of size $\ge10$. At $N=8000$, 0.58, both statements hold in 6/6 runs. These are observations of separate patches of order. Counting clusters of ten or more does not establish how many are independent critical nuclei. There is also a geometric reason the 5% comparison changes with size. Forty particles alone occupy 8% of a box of 500.

The early $N=1000$, 0.58 ensemble provides a limited bulk check. Over $t=0.1$ to 12, the subsampled shell mean of $S(\mathbf k,t)$ for $5.8\le |\mathbf k|\le 8.2$ ranges from 1.66 to 1.87 while the mean density changes from 0.881 to 1.018. Averaging directions and runs can hide growing modes. A quench and a shell average are not a linear response measurement on an equilibrated liquid.

### 2.4 New control with common preparation

To check the sensitivity to preparation and observe the geometry directly, we ran a separate series at 0.58 and 0.65 and added 0.46, where the ordering and relaxation times are close (§5). We used cubic grids of side 8, 10 and 13 at initial density 1, avoiding partly filled starting layers. Each run used a separate seed, 1000 steps at $T^{\ast}=3.0$, then a velocity rescaling to the target. The pressure, time step and bond criterion are as in §1. The thermostat and cell-rescaling parameters in `matched.cpp` are $\tau_T=0.2$, $\tau_P=0.5$ and $\beta_T=0.02$. Sampling starts at the quench and continues every 0.1 LJ units until the first crossing of 40 or a time of 40 LJ units.

For each threshold we report the mean ± SE of $\min(t_m,40)$ across **all** runs. A run still below threshold at the time limit contributes 40 without counting as a crossing. Parentheses in the hit column count first crossings whose largest cluster winds around the periodic box. The last two columns describe crossing frames only. We give the mean fraction of all particles classified solid-like and the mean radius of gyration of the largest cluster divided by box side. We unwrap along minimum-image bonds and use $R_g^2=n^{-1}\sum_i |\mathbf r_i-\bar{\mathbf r}|^2$ for a cluster of $n$ particles. We omit its radius if a closed path winds around the periodic box. A component can cross a face without winding.

| $T^{\ast}$ | $N$ | Hits of 40 (winding) | $t_{15}$ capped | $t_{25}$ capped | $t_{40}$ capped | Solid fraction | $R_g/L$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0.46 | 512 | 4/6 (0) | 8.02 ± 1.72 | 13.53 ± 4.46 | 24.67 ± 6.45 | 0.093 | 0.338 |
| 0.46 | 1000 | 6/6 (0) | 6.17 ± 1.91 | 11.17 ± 4.00 | 17.18 ± 5.23 | 0.060 | 0.268 |
| 0.46 | 2197 | 6/6 (0) | 5.05 ± 0.59 | 9.17 ± 1.61 | 10.40 ± 1.36 | 0.038 | 0.229 |
| 0.58 | 512 | 5/6 (1) | 12.90 ± 3.52 | 16.65 ± 3.82 | 21.92 ± 5.30 | 0.090 | 0.350 |
| 0.58 | 1000 | 6/6 (1) | 10.60 ± 2.37 | 16.33 ± 4.44 | 19.73 ± 4.45 | 0.058 | 0.297 |
| 0.58 | 2197 | 6/6 (0) | 7.90 ± 0.88 | 11.05 ± 1.49 | 16.78 ± 0.88 | 0.042 | 0.223 |
| 0.65 | 512 | 2/6 (0) | 14.62 ± 4.47 | 32.75 ± 5.57 | 33.67 ± 5.34 | 0.093 | 0.376 |
| 0.65 | 1000 | 4/6 (0) | 12.88 ± 2.04 | 18.02 ± 2.23 | 28.58 ± 4.22 | 0.052 | 0.298 |
| 0.65 | 2197 | 6/6 (0) | 6.60 ± 0.87 | 10.68 ± 0.76 | 19.93 ± 1.91 | 0.037 | 0.206 |

For $t_{40}$ the [small-minus-large differences](tables/matched_contrasts.csv) in these restricted means are 14.27 ± 6.59 at 0.46, 5.13 ± 5.38 at 0.58 and 13.73 ± 5.68 at 0.65, in LJ time units. The standard errors combine the two endpoint variances of the mean for disjoint seed sets. The direction agrees with the original warmer series, but the contrast at 0.58 is smaller than its standard error. At 0.65 only two of six 512-particle boxes reached 40 by the time limit. The 0.46 comparison is exploratory.

Of 54 trajectories, 45 reached 40. All reached 15 and 51 reached 25. The three missed crossings of 25 were all at 0.65 with 512 particles. At the quench $n_{\max}=0$ for all starts. Independent reclassification of all 45 [crossing frames](data/matched/matched_hits.csv.gz) reproduced the solid labels, both largest-cluster sizes and global $Q_6$. The largest cluster wound around the periodic box in 2 of these frames. Both were 45-particle clusters at 0.58, one at $N=512$ (seed 581408004) and one at $N=1000$ (seed 581410005). Each contains a closed path with net displacement of one box length along $x$. The extent depends on the connectivity cutoff and is conditional on reaching 40 by the time limit.

![Individual restricted times and relative cluster radii in the separate size control](figures/fig5_matched_control.png)

*Common preparation.* Horizontal offsets separate runs. The same offset in a pair of panels denotes the same trajectory. The upper panels include censored runs and the lower panels show only crossings with an unambiguous radius.

For reference, applying the [same time limit](tables/archive_restricted.csv) to the original series gives mean times to 40 of 25.30 and 10.17 at its small and large endpoints at 0.58, and 28.36 and 17.60 at 0.65. The sizes and starting conditions differ between series. We do not pool them. At $N=2197$ the mean solid fractions at first detection were 0.042 at 0.58 and 0.037 at 0.65. The minimum possible fraction at a hit is $40/N$, which itself decreases with size. Even a small solid fraction can span a small box. The short runs and size-dependent censoring limit comparisons of the radii. Neither these geometries nor the restricted times separate the mechanisms in §2.2.

## 3. Free-energy rises and the kinetic reference

### 3.1 Four projections at $T^{\ast}=0.58$, $N=1000$

The original umbrella runs were processed with the weighted histogram analysis method (WHAM). The deposited binned profiles are $F_X/(k_BT)=-\ln \widehat P_N(X)+C_X$ for the directly biased coordinate $X$, each shifted to its sampled minimum. For each continuous coordinate the probabilities are expressed as densities on equal-width bins. We retain the original comparison bins so the scope of the correction is explicit.

| Biased coordinate | Reference bin | Selected bin | Sampled rise in $k_BT$ | Archived `F_err` at selected bin |
|---|---:|---:|---:|---:|
| $n_{\max}$ | 5 | 60 | 3.11 | 1.40 |
| $n_{\max,\bar q_6}$ | 7 | 64 | 4.40 | 0.70 |
| $Q_6$ | 0.03682 | 0.10636 | 3.92 | 0.64 |
| $u$ | −5.96575 | −6.04868 | 4.82 | 0.52 |

**These are nominal projected free-energy rises over sampled intervals. None of the four profiles resolves a maximum that identifies the work of forming a critical crystal nucleus.** The selected bins are neither a common physical state nor a bracket for a single barrier. Projection, binning and finite size matter. We draw no upper or lower bound on the critical work from these numbers.

- For $n_{\max}$ the values at 60 and 63 are 3.11 and 2.47. Bins 68 and 70 are empty. The value 5.73 at 72 lies beyond these gaps. Even within the earlier stretch, 46 gives 3.94. There is a fall to 2.93 at 83, but errors are missing at 81 and 82. Local fluctuations and this fall beyond the gaps do not establish a reproducible turnover.
- The second cluster profile has an empty bin at 52, then 4.42 at 63, 4.40 at 64 and 4.57 at 66. The bin at 66 and the last two bins lack finite errors.
- Global $Q_6$ has an apparent hump of 3.66 at 0.08713 with missing errors there and in adjacent bins. It rises again to 4.83 in the final bin at 0.10784, also without an error estimate.
- The energy profile has values of 5.84 and 5.97 on either side of the 4.82 bin, both with missing errors. There is also an empty bin on the high-energy side near −5.88854. No reliable descending branch follows the selected rises.

![Four projected free-energy profiles with empty bins and missing error estimates marked](figures/fig3_barriers_and_ev_artifact.png)

*Archived projections at 0.58, 1000 particles.* Diamonds mark the selected bins. The energy result carries a separate implementation error described below.

The error column gives the original block-bootstrap spread of shifted profile ordinates. The reference bin can change in resampling. The archive lacks the raw windows and joint resamples needed to estimate the uncertainty of fixed-bin differences or check window overlap and convergence. An empty bin gives no physical cost estimate. A missing error gives no precision estimate.

**Sampler limitations.** In the original code, `assign_velocities` in `lj_spinodal.cpp` fixed $K=3(N-1)T/2$ at the start of hybrid Monte Carlo (HMC) proposals. A trajectory generally ends with a different kinetic energy. The reverse momentum then lies outside the refresh shell, so the [standard canonical HMC argument](https://arxiv.org/pdf/1206.1901#page=12) does not apply. The size of this systematic error is unknown. The error column covers neither this effect nor incomplete relaxation of other coordinates.

There is an additional defect specific to the energy bias. In `mode_us`, a trial volume gave a new energy `U1` while the bias evaluator read the old `sys.U`. This affects both acceptance and the stored coordinate. The **4.82** entry is retained only as an archived numerical contrast. We do not rely on the energy-biased run for thermodynamics.

For new umbrella runs the code now uses projected Gaussian momenta and the proposed energy. In a [volume-only regression check](tables/sampler_checks.json) on a 500-particle lattice, the printed bias coordinate and $U/N$ differed in 31 of 40 cycles with the archival settings and 0 of 40 after correction. The unrestrained control accepted a trial compression from density 1 to 1.00258. Under a strong energy restraint, the original sampler accepted the same trial and the corrected sampler rejected it. These tests check the code. We have not re-estimated the liquid profiles. The changes do not affect the molecular dynamics size series.

### 3.2 Counts of all clusters

For the bond-coherence definition let $C_n$ count **all** clusters of size $n$ in a box, $c_N(n)=\langle C_n\rangle/N$ and $g_N(n)=-\ln c_N(n)$. Normalization per particle removes a trivial factor of $N$. Convergence with $N$ and equilibration must still be tested. This is different from the log probability that the **largest** cluster has size $n$.

The archived reweighting to this same count observable from each bias gives the following dimensionless values at 0.58. The energy row documents only the support in the defective run. The last row uses the smaller box.

| $N$ | Bias | $g_N(2)$ | $g_N(35)$ | $g_N(37)$ | $g_N(38)$ | $g_N(39)$ | $g_N(42)$ | $g_N(60)$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 1000 | $n_{\max}$ | 6.69 | 12.50 | 12.00 | 11.72 | 11.83 | 11.72 | 12.95 |
| 1000 | $n_{\max,\bar q_6}$ | 6.58 | 11.95 | 12.73 | 12.10 | 12.64 | 13.10 | 13.62 |
| 1000 | $Q_6$ | 7.04 | 12.69 | 12.10 | 13.71 | 12.90 | 12.31 | 13.46 |
| 1000 | $u$ | 6.75 | — | — | — | — | — | — |
| 500 | $n_{\max}$ | 6.79 | 13.23 | 13.47 | 13.48 | 13.50 | 13.71 | — |

A dash indicates no positive reweighted count in that bin. The last positive count in the energy-biased file is at 36 (listed range through 249). Near 38 the shapes differ and the primary profile has a local dip. The all-cluster files contain no uncertainty estimates. In the **direct largest-cluster projection** of §3.1, the rises to size 38 are 5.77 at $N=500$ from its minimum at 1 and 1.88 at 1000 from its minimum at 5. These are distinct from the per-particle log counts in this table. Sampling details also differ. These comparisons do not isolate a size effect on an intensive maximum.

### 3.3 Forward flux sampling (FFS)

The saved FFS trials at $N=1000$ estimate reaching $n_{\max}\ge96$ before returning to $n_{\max}\le10$. Multiply the successive conditional success fractions from each interface onward. At 0.58, the stages from 28 through 42, 58, 76 to 96 give $27/50$, $36/50$, $41/50$ and $47/50$. Their product is 0.300 from 28 and the last three give 0.555 from 42. Linear interpolation to one half gives **38.99**, close to the earlier rough estimate near 38. At 0.65 the corresponding values are 0.458, 0.739 and 30.08.

The interpolation is a kinetic reference. The two bounding interfaces are 14 particles apart, so the decimal places report arithmetic only. Trials reuse parent configurations, refresh momenta at fixed $K$, and may cross an interface with overshoot. The result characterizes those shooting ensembles. It does not locate a saddle of $g_N$ or give a barrier height. Similarly, applying a one-coordinate steady-state inversion to transient occupation histograms would need further dynamical assumptions. We withdraw barrier inferences from those histograms and from the other archived temperatures.

## 4. An extreme-value illustration and its limits

Suppose the $C_n$ are independent Poisson counts with means $N c(n)$. A maximum of $n\ge1$ requires at least one cluster of size $n$ and no larger cluster, giving

$$
p_N(n)=(1-e^{-N c(n)})\exp\!\left(-N\sum_{m>n}c(m)\right),
\qquad p_N(0)=\exp\!\left(-N\sum_{m\ge1}c(m)\right).
$$

Hold $c(n)$ fixed using `all_count/(1000 × 8715)` for sizes 1–99 in `mfpt_N1000_T0.58.csv.hist.csv`, zero outside. These are correlated post-quench frames before the first sampled $n_{\max}\ge100$, including compression. The input $-\ln c(n)$ increases by 7.56 from 1 to 60 but has 15 downward steps. It is not a monotone equilibrium work curve.

| $N$ | Model mode | $\ln[p_N(\mathrm{mode})/p_N(60)]$ | Observed mode | Observed log ratio |
|---:|---:|---:|---:|---:|
| 500 | 1 | 4.84 | 1 | 2.94 |
| 1000 | 4 | 3.48 | 5 | 3.37 |
| 2000 | 9 | 2.27 | — | — |
| 4000 | 19 | 1.34 | 1 | 2.18 |
| 8000 | 41 | 0.77 | 1 | 3.22 |

![All-cluster log counts for four biases and largest-cluster log ratios for the model and archived histograms](figures/fig4_cluster_counts.png)

*Left,* the four biases at $N=1000$ reweighted to the same cluster definition. Shading marks the FFS interfaces at 28 and 42 and the dotted line marks the half-probability interpolation. *Right,* the largest-cluster comparison at $T^{\ast}=0.58$.

The observed columns use each available post-quench `max_count` histogram with its own mode. There is no corresponding 2000-particle histogram in the archive. At $N=8000$ the model mode is 41 versus 1 in the histogram, and just one of 504 frames has maximum 60. The input at 1000 comes from the same frames as the comparison at that size. Preparation, stopping, finite sampling and correlations between counts can all affect this comparison. The model demonstrates **possible sensitivity of a largest-cluster ordinate to volume at fixed input**. It does not quantitatively explain the observed size dependence or establish that any reported loss of a barrier is an artifact.

## 5. Relaxation and the deepest quenches

![Ordering and relaxation at fixed size](figures/fig1_timescales_and_cv.png)

*Original fixed-size series.* Horizontal offsets separate overlapping observations. Triangles give the last observation times for two runs that did not reach 60.

In the original $N=1000$ series there are 24 quenches per temperature. The separate `liq_eq` runs estimate $\tau_\alpha$ by interpolating the decay of $F_s(k=7,t)$ to $1/e$ using up to 40 early time origins after a 1000-step preparation interval (5 LJ time units). The code averages $\sin(k|\Delta \mathbf r|)/(k|\Delta \mathbf r|)$ over particles and available origins at each lag, using unwrapped displacements. Measurement stops at $n_{\max}\ge100$ or $Q_6\ge0.20$. We give across-run means ± standard errors for observed crossings. The last column includes **all** quenches by averaging $\min(t_{60},80)$, which is known even for runs censored at or after 80.

| $T^{\ast}$ | $\tau_\alpha$ (observed/3) | $t_{40}$ | $t_{60}$ among hits (hits/24) | Restricted mean to 80 |
|---|---:|---:|---:|---:|
| 0.65 | 2.80 ± 0.10 (3) | 27.80 ± 4.05 | 36.67 ± 4.05 (23) | 38.32 |
| 0.58 | 4.89 ± 0.45 (3) | 20.58 ± 2.37 | 28.40 ± 3.67 (23) | 30.55 |
| 0.52 | 7.55 ± 1.09 (3) | 20.87 ± 2.56 | 28.18 ± 3.29 (24) | 28.18 |
| 0.46 | 12.25 ± 2.14 (3) | 16.56 ± 2.30 | 22.68 ± 2.76 (24) | 22.68 |
| 0.40 | 13.47 ± 0.67 (2) | 18.67 ± 2.38 | 30.56 ± 4.39 (24) | 30.14 |

One $t_{60}$ is censored at 100 at 0.65 and one at 80 at 0.58. At 0.40 one of three relaxation runs met the structural stopping criterion at time 13.5 of measurement, with the last available $F_s=0.389$ at lag 13.4 still above $1/e$. Thus the quoted relaxation mean there is conditional on observation. Different clocks, short histories and few relaxation runs preclude a precise crossover temperature. The proximity of $t_{40}$ and $\tau_\alpha$ at 0.46 and 0.40 raises a local equilibration concern. It does not imply that reversible work vanishes.

**What remains open.** The original kinetics at $T^{\ast}=0.40,0.46,0.52$ cover only $N=1000$. The new short controls at 0.46 add size and geometry information, with no independent equilibration test. At 0.40 and 0.52 the data still cover just one size. Whether a critical barrier remains is open at all these temperatures. Resolving it would require checking local equilibration, sampling a reproducible intensive work profile through any proposed maximum with overlap and a descending side, varying box size and structural variables, and testing the growth or decay of small perturbations in the prepared liquid. A missing maximum in a limited profile is not evidence for zero work.

## 6. Relation to previous work and reproduction

[Sosso et al.](https://arxiv.org/abs/1611.06456) review the debate about spinodal freezing. [Wang, Gould and Klein, §III](https://arxiv.org/pdf/0706.0328) discuss multiple large clusters when the apparent largest-cluster barrier becomes small in a constant-volume Lennard-Jones system. Their state points differ from this isobar. [Richard and Speck, Eq. 13](https://arxiv.org/pdf/1803.05218) give the product formula used for the kinetic comparison in a study of hard spheres.

Run `python3 reanalysis.py`, `python3 verify_matched.py`, `python3 verify_tables.py` and `python3 make_figures.py` from this folder. [README.md](README.md) documents the input files, limitations and checks. The [size series](tables/kinetics.csv), [matched controls](tables/matched_summary.csv), [fits](tables/fits.csv), [endpoint contrasts](tables/endpoint_contrasts.csv), [individual bins](tables/profile_bins.csv), [reweighted counts in log units](tables/all_clusters.csv), [FFS products](tables/splitting.csv), [Poisson comparison](tables/extreme_values.csv) and [relaxation table](tables/relaxation.csv) are machine-readable.
