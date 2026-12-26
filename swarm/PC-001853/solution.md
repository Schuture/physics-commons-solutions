# PC-001853 · Relative suppression of unfacilitated activity onset rates on cooling a 2D glass former

**Partial result.** For the primary persistent-displacement indicator, the onset rate at sites **without** recent nearby activity falls from about 66% of the rate at sites **with** such activity at $T=0.300$ to about 2.3% at $T=0.095$. Both rates decrease. This answers the question about local violations in a conditional, finite-temperature sense. Most onsets at the colder endpoint still have no detected active neighbour. The experiment leaves the dynamics of a continuing excitation and the trend down to the operational glass temperature open.

## 1. Main findings

1. **Activity onsets.** In the $N=1000$ swap-prepared liquid, the ratio $\mathcal R_+=k_+^{\rm fac}/k_+^{\rm unf}$ rises from $1.51\pm0.10$ at $T=0.300$ to $43.69\pm7.24$ at $0.095$. The primary indicator requires a cage-relative displacement above $0.20$ over a slice of duration 10, with smoothing and a persistence check. We look for another active particle within 2.5 mean diameters in the preceding slice. The pooled point estimates increase on cooling through the measured mode-coupling crossover. Adjacent temperatures need not be statistically distinguishable. The estimate $89.02\pm133.41$ at $0.085$ is too uncertain to extend the conclusion.

2. **What a switch-off means.** Each slice has a new displacement origin. A particle can move once, remain at its new position and give $h_i(m-1)=1,\ h_i(m)=0$. Persistence of the displacement relative to the old origin is compatible with that switch. The bond indicator similarly resets its neighbour list, and a cell mark expires after its prescribed holding window. Thus $1\to0$ records failure to renew a mark. It does not establish re-caging or the loss of an underlying excitation. Whether such loss is suppressed remains open. Section 4 reports the switch-off probabilities as a diagnostic of the definitions.

3. **Local conditioning.** The absence of a local mark leaves open the possibility of an earlier or more distant source, subthreshold motion, or a common local propensity for motion. The primary persistence check also uses some frames in the next nominal slice. The rate ratio describes an association. Checks using adjacent inherent-structure and bond-breaking intervals without forward lookahead give a similar direction of change (§3). Stress measurements constrain the interpretation (§5).

## 2. System and scope

### Relation to the platform record

[Keys et al., Phys. Rev. X **1**, 021013 (2011), pp. 13–14](https://arxiv.org/pdf/1107.3628) distinguish enduring excitations from the intermittent changes that reveal them. That distinction applies to both ends of a run of activity marks. Here “creation” means the onset of a measured run and can include reactivation at a previously visited site. There is no test here of the conservation of excitation lines.

[Chacko et al., Phys. Rev. Lett. **127**, 048002 (2021)](https://arxiv.org/abs/2103.01852) found a long-range elastic contribution to facilitation in a 2D liquid on cooling. [Scalliet, Guiselin and Berthier, Phys. Rev. X **12**, 041028 (2022), §§III.2 and VI](https://arxiv.org/html/2207.00491v3) found sparse early relaxation followed by growth and accumulation of motion. The comparison here adds the **rate per previously inactive site-time** in each local environment. It separates the frequency of onsets from the changing abundance of those environments.

### Model and preparation

The 2D polydisperse soft-sphere model has unit mass, number density, mean diameter, energy scale and Boltzmann constant. The periodic square has side $L=\sqrt{N}$. Diameters are stratified draws from a density proportional to $\sigma^{-3}$ on $[0.73,1.62]$, rescaled to sample mean 1. For
$x=r_{ij}/\sigma_{ij}$, with $\sigma_{ij}=(\sigma_i+\sigma_j)(1-0.2|\sigma_i-\sigma_j|)/2$, the pair potential is

$$
v(x)=x^{-12}-28x_c^{-12}+48x^2 x_c^{-14}-21x^4 x_c^{-16}
\quad (x<x_c=1.25),
$$

and zero outside the cutoff.

Each preparation cycle consists of 100 Langevin steps and $12N$ swap attempts. The number of cycles increases from 30 to 350 over the sweep. After drawing velocities, running 1,000 Langevin warm-up steps and removing centre-of-mass velocity, the simulation uses velocity Verlet at fixed energy without swaps. The main timestep is 0.01, with frames every 2 time units. [protocol.csv](protocol.csv) gives the production lengths and seed counts. The main sweep has 61 runs. In [the preparation audit](data/equilibration_audit.csv), temperature-wise mean swap acceptance ranges from 0.132 to 0.205. The largest temperature-wise mean absolute difference in potential energy per particle between production halves is 0.001053, and the largest recorded absolute energy drift per particle is $1.687\times10^{-4}$. These checks support stationarity over the observed intervals. Equilibration of the slowest modes is an assumption of the swap preparation.

### Temperature reach

The [archived relaxation runs](data/relaxation_times.csv) use the first downward crossing of $e^{-1}$ by the seed-averaged cage-relative self-intermediate scattering function at $q=6.9$, interpolated linearly in time. This uses a fixed initial cage radius of 1.45 and averages the cosines for the two coordinate directions. The crossing is at about 3,974 at $T=0.135$. At $0.125$ the function is still 0.477 at time 6,000. An unweighted fit of $\log\tau=\log A-\gamma\log(T-T_{\rm MCT})$ to the five archived crossings from $0.135$ to $0.250$ gives $T_{\rm MCT}=0.1205\pm0.0019$ and $\gamma=2.64\pm0.14$. The errors here are from the fit covariance, conditional on the fit form and interval. These values set a scale for the data.

The reference $T_g\simeq0.070$ is the 2D estimate of Scalliet et al. from extrapolating $\tau_\alpha/\tau_o$ to $10^{12}$. We did not measure $T_g$. Our main endpoint $0.095$ is about $0.79\,T_{\rm MCT}$ or $1.36\,T_g$. Below the crossover the production runs cover only early relaxation, at most 2,000 time units per seed. A further increase, saturation or reversal of the rate ratio nearer $T_g$ remains possible.

## 3. Measuring onsets

### Activity and locality

For particle $i$, let $h_i(m)$ denote the binary activity mark for nominal slice $m$. At the transition $m-1\to m$, call the environment **facilitated** if any $j\ne i$ within $R_{\rm cut}$ at the start of slice $m-1$ was marked in any of slices $m-K_{\rm cut},\ldots,m-1$. Otherwise call it **unfacilitated**. The labels describe detected neighbours only. The particle reference settings are $R_{\rm cut}=2.5$ and $K_{\rm cut}=1$. The cell rule below uses its own neighbourhood.

- **Cage-relative displacement (CR).** Smooth unwrapped positions over $2b+1$ frames. Subtract from the displacement of $i$ the mean displacement of other particles within 1.45 at the smoothed slice start $t_s$. Keep these cage neighbours fixed for all checks on this slice. With $t_e=t_s+\Delta t_w$ and frame interval $\delta=2$, set
  $$
  h_i(m)=\mathbf 1\!\left\{\min_{s=0,\ldots,w_p}
       \left\|\Delta\mathbf r_i^{\rm CR}(t_s,t_e+s\delta)\right\|>a\right\}.
  $$
  The primary settings are $a=0.20$, $\Delta t_w=10$, $b=1$, $w_p=2$. The nominal slices abut. The smoothing and persistence tests for the prior mark reach $(b+w_p)\delta=6$ time units into the current slice. This is 60% of a width-10 slice and exceeds a width-4 slice. The primary measurement is therefore retrospective.
- **Inherent structures (IS).** Use cage-relative displacements above 0.25 between FIRE-minimized snapshots 20 units apart. The cage radius is 1.45. FIRE targets an RMS force below $10^{-6}$ or stops at 1,200 iterations.
- **Scaled bond breaking (CBFIX).** For each particle, count neighbours initially within $1.45\sigma_{ij}$ and measure the fraction $C_B^i$ retained within $1.70\sigma_{ij}$ at the end. Mark $C_B^i<0.70$ over 20 time units in the comparison below. The code stores the fraction in single precision before the comparison, so exactly 7 of 10 retained bonds gives $0.699999988\ldots$ and is included. A site with no initial bonds gets $C_B^i=1$. IS and CBFIX share a boundary snapshot between adjacent slices, with no future frames used to label the previous interval.
- **Cells (CELL).** Assign CR marks with $a=0.30$ to cells at the smoothed slice start. A cell is active if it contains a mark in the current or preceding slice ($K_h=2$). The nominal side 2 gives a $16\times16$ grid at $N=1000$. Use the eight adjacent cells with periodic boundaries and one prior cell slice. This rolling union inherits CR lookahead and is a coarse-graining check only.

### Estimator and dilution

For environment $x$ (unfacilitated or facilitated), count previously inactive site-slices $n_{0,x}$ and their $0\to1$ onsets $b_x$. Pool counts across seeds before division. The discrete probability per slice divided by the slice width gives the rate

$$
k_+^x=\frac{b_x}{n_{0,x}\Delta t_w},
\qquad \mathcal R_+=\frac{k_+^{\rm fac}}{k_+^{\rm unf}} .
$$

Errors for ratios and rates use a leave-one-seed-out jackknife. For $M$ seeds and estimates $\theta_{(-s)}$ omitting each seed in turn, the variance estimate is $(M-1)\sum_s(\theta_{(-s)}-\bar\theta_{(-)})^2/M$. This resamples whole trajectories. A large number of correlated site-slices need not give a precise estimate.

Let $p_0=n_{0,\rm unf}/(n_{0,\rm unf}+n_{0,\rm fac})$. The fraction of all observed onsets without a recent active neighbour satisfies the counting identity

$$
f_+^{\rm unf}=\frac{b_{\rm unf}}{b_{\rm unf}+b_{\rm fac}}
=\frac{p_0}{p_0+(1-p_0)\mathcal R_+}.
$$

For equal conditional rates the reference fraction is the empirical $p_0$ without a Poisson assumption. From $T=0.300$ to $0.095$, $p_0$ rises from 0.02975 to 0.99408 and $f_+^{\rm unf}$ from 0.01995 to 0.79363. At the colder endpoint, 773 of 974 onsets are locally unaccompanied even though the corresponding rate per inactive site-time is much smaller. A claim that the raw fraction of local violations decreases would have the wrong sign over this interval.

### Table 1. Primary onset rates

The source is [main_rates.csv](data/main_rates.csv). Parentheses give one jackknife standard error (SE). Rates are per previously inactive particle per time unit.

| $T$ | Seeds | $b_{\rm unf}$ | $b_{\rm fac}$ | $k_+^{\rm unf}$ | $k_+^{\rm fac}$ | $\mathcal R_+$ (SE) | $f_+^{\rm unf}$ | $p_0$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.300 | 3 | 532 | 26138 | 3.41e−2 | 5.13e−2 | 1.51 (0.10) | 0.020 | 0.030 |
| 0.250 | 3 | 2680 | 34989 | 2.40e−2 | 3.66e−2 | 1.53 (0.07) | 0.071 | 0.105 |
| 0.200 | 4 | 10413 | 32473 | 1.15e−2 | 2.01e−2 | 1.75 (0.05) | 0.243 | 0.359 |
| 0.170 | 4 | 10935 | 15284 | 4.87e−3 | 1.14e−2 | 2.34 (0.11) | 0.417 | 0.626 |
| 0.150 | 5 | 10506 | 8560 | 2.33e−3 | 7.45e−3 | 3.21 (0.22) | 0.551 | 0.797 |
| 0.135 | 5 | 9697 | 6519 | 1.47e−3 | 5.98e−3 | 4.08 (0.61) | 0.598 | 0.859 |
| 0.125 | 6 | 6901 | 3384 | 7.03e−4 | 4.52e−3 | 6.43 (0.80) | 0.671 | 0.929 |
| 0.115 | 7 | 3548 | 916 | 2.65e−4 | 2.23e−3 | 8.41 (0.85) | 0.795 | 0.970 |
| 0.105 | 8 | 2199 | 564 | 1.41e−4 | 2.21e−3 | 15.62 (3.93) | 0.796 | 0.984 |
| 0.095 | 8 | 773 | 201 | 4.91e−5 | 2.15e−3 | 43.69 (7.24) | 0.794 | 0.994 |
| 0.085 | 8 | 283 | 47 | 1.79e−5 | 1.59e−3 | 89.02 (133.41) | 0.858 | 0.998 |

At $0.095$, seven of eight seeds contribute facilitated onsets. At $0.085$, only two do. The pooled estimates include seeds with zero observed onsets in either class.

The [log-rate fits](fit_scales.py) illustrate sensitivity to the temperature interval. For unweighted straight lines $\log k_+^x=A_x-E_x/T$ over $0.095\le T\le0.150$, the ratio $E_{\rm unf}/E_{\rm fac}$ is 2.83. Including the intermittent $0.085$ point raises it to 3.22 ($E_{\rm unf}\simeq0.991$, $E_{\rm fac}\simeq0.308$). These are descriptive slopes. The main comparison uses the measured rates and makes no Arrhenius extrapolation.

### Table 2. Onset ratios with other activity definitions

| $T$ | CR, $a=0.30$, width 4 | IS, width 20 | CBFIX, width 20 | CELL, width 10 |
|---:|---:|---:|---:|---:|
| 0.250 | 1.80 (0.07) | 1.25 (0.08) | 1.15 (0.04) | 1.42 (0.09) |
| 0.200 | 2.60 (0.12) | 1.49 (0.04) | 1.47 (0.08) | 1.67 (0.04) |
| 0.150 | 6.75 (0.88) | 3.35 (0.08) | 2.77 (0.50) | 3.07 (0.14) |
| 0.125 | 17.53 (4.13) | 6.71 (0.97) | 6.55 (15.12) | 5.66 (1.10) |
| 0.115 | 23.68 (8.06) | 9.42 (1.84) | 10.24 (4.27) | 9.88 (2.21) |
| 0.105 | 32.21 (22.94) | 24.96 (38.36) | 17.98 (1.88) | 13.28 (5.03) |
| 0.095 | 92.37 (129.98) | 29.04 (5.93) | — | 40.40 (16.88) |

Changes in the threshold and window affect the magnitude and the precision. For instance the CBFIX value at $0.105$ has just five facilitated onsets. At $0.095$ it has zero facilitated and three unfacilitated onsets, so the observed zero ratio is omitted here. The switch-off count filter in §4 applies only to the separate switch-off diagnostic. For CR at $a=0.30$, choosing widths 4, 10 and 40 at $T=0.200,0.150,0.125$ gives roughly comparable activity fractions $c=0.0195,0.0153,0.0119$ and ratios $2.60,3.67,5.95$. Changing the time resolution also changes the meaning of “recent.”

At $T=0.150$ the primary ratio ranges from 2.93 to 3.21 over $N=400,1000,2000,4000$. At $0.115$ it ranges from 5.29 to 10.01, with just one seed at $N=4000$. In a separate three-seed timestep check at $0.150$ the primary ratio is $3.10\pm0.04$ at $dt=0.010$ and $2.92\pm0.24$ at $0.005$. These [size and timestep checks](data/convergence_fss_dt.csv) do not settle the large-system limit at the cold endpoint.

![Onset rates and ratios, switch-off probabilities and exposure fractions](figs/fig1_rates_and_asymmetry.png)

*Figure 1.* Panels A, B and D show the range through $T=0.095$. Panel B shows definitions with at least five onsets in each class. The primary curve carries jackknife error bars. Table 2 gives uncertainties for the comparisons. Panel C reports a detector diagnostic and includes $0.085$ for CR. It uses the switch-off count cut in §4.

## 4. Switch-off diagnostic

### Per-slice probabilities

For a previously active site let $n_{1,x}$ count exposures to environment $x$ and $d_x$ count observed $1\to0$ switches. The descriptive switch-off probability is $p_x=d_x/n_{1,x}$, the corresponding rate is $k_-^x=p_x/\Delta t_w$, and the ratio in the data is $\mathcal R_-=p_{\rm fac}/p_{\rm unf}$. These quantities concern the slice mark. If $q_x$ is the probability that the mark repeats in the next slice, then

$$
\mathcal R_-=\frac{1-q_{\rm fac}}{1-q_{\rm unf}},
\qquad
\mathcal R_- - 1=\frac{q_{\rm unf}-q_{\rm fac}}{1-q_{\rm unf}} .
$$

When repeats are rare in both classes this ratio is forced close to one. Even if no facilitated mark ever repeated, the ratio could be at most $1/p_{\rm unf}$ for fixed $p_{\rm unf}>0$. For example, at $T=0.095$ the primary mark turns off in $170/198$ unfacilitated exposures and $797/926$ facilitated exposures. The observed mark ratio is 1.0025 (SE 0.0273). The upper bound given the first class is only $198/170\simeq1.165$. A ratio near one cannot distinguish mechanisms for loss of a continuing state.

[A synthetic check](test_switch_off.py) passes three permanent steps through the same CR analyzer. One particle is isolated and two are within the activity radius of one another. All three step by 0.35 once and stay at their displaced positions. The marks switch off in 1/1 isolated and 2/2 neighbouring exposures. This illustrates the change of reference in the detector. The synthetic counts are separate from all liquid measurements and the event cut.

### Table 3. Probability of switching off given activity in the preceding slice

Columns show $p_{\rm unf}$, $p_{\rm fac}$ and the pooled value $p_{\rm off}=(d_{\rm unf}+d_{\rm fac})/(n_{1,\rm unf}+n_{1,\rm fac})$. The count pairs are the pooled numerator and denominator. The bond criterion is $C_B^i<0.70$ with width 20.

| $T$ | CR unf | CR fac | CR pooled | CR counts | Bond unf | Bond fac | Bond pooled | Bond counts |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.150 | 0.817 | 0.816 | 0.816 | 19033/23326 | 0.968 | 0.955 | 0.958 | 853/890 |
| 0.135 | 0.867 | 0.829 | 0.832 | 16239/19525 | 0.983 | 0.957 | 0.967 | 296/306 |
| 0.125 | 0.885 | 0.839 | 0.843 | 10294/12210 | 0.965 | 0.982 | 0.974 | 221/227 |
| 0.115 | 0.878 | 0.848 | 0.853 | 4453/5222 | 0.972 | 0.978 | 0.975 | 157/161 |
| 0.105 | 0.882 | 0.850 | 0.854 | 2759/3229 | 0.932 | 1.000 | 0.969 | 93/96 |
| 0.095 | 0.859 | 0.861 | 0.860 | 967/1124 | 1.000 | — | 1.000 | 3/3 |
| 0.085 | 0.960 | 0.859 | 0.872 | 334/383 | — | — | — | — |

At $T\le0.150$ the pooled probabilities span **0.816–0.872** for primary CR and **0.958–1.000** for bond breaking. The bond value $3/3$ at $0.095$ has no facilitated exposure and is shown to flag the sparse denominator. Among rows meeting the switch-off count cut below, the bond range is **0.958–0.975**. There was no CBFIX run at $0.085$.

### Denominators and the event cut

The published [rate table](data/main_rates.csv) reports $c=H/S$ for **current** active marks $H$ on $S$ site transitions. The needed exposure counts **previous** active marks. Writing $b=b_{\rm unf}+b_{\rm fac}$ and $d=d_{\rm unf}+d_{\rm fac}$, there are exactly $H-b$ repeats. Hence $n_1=H-b+d$. This identity accounts for the first and last slices without a stationarity approximation. For primary CR at $0.095$, $S=8\times1000\times198$, $H=1131$, $b=974$ and $d=967$, giving $n_1=1124$.

[The audit](audit_rates.py) derives $S$ from the saved-frame schedule, smoothing, persistence and initial slices skipped in each estimator. It checks that exactly one integer $H$ reproduces the archived six-significant-digit $c$. It also checks that the remaining inactive exposure can reproduce the archived onset counts, rates and background fraction. Pooled probabilities need no $\mathcal R_-$ input. To display class probabilities the audit enumerates feasible integer splits of $n_1$ and retains a split when uniquely specified by the counts and the rounded ratio. If there are no repeats, $n_{1,x}=d_x$ directly. Unresolved splits and zero-denominator probabilities are left blank. Inverting the ratio for this purpose provides no independent estimate of it.

For the descriptive range, select rows of **main_rates.csv only** with **both** $d_{\rm unf}\ge10$ **and** $d_{\rm fac}\ge10$, using pooled switch counts for each definition, width and temperature. This retains **129 of 154** rows (85 CR, 20 CELL, 17 CBFIX and 7 IS). The minimum and maximum recorded $\mathcal R_-$ are **0.7669 and 1.3756** (about **0.77–1.38**). The table shows both endpoints and the two excluded examples near 0.66. The cut uses the numerators.

| Status | Definition | $T$ | Width | $d_{\rm unf}/n_{1,\rm unf}$ | $d_{\rm fac}/n_{1,\rm fac}$ | $\mathcal R_-$ |
|:--|:--|---:|---:|---:|---:|---:|
| Minimum retained | CELL, $a=0.30$, $K_h=2$ | 0.300 | 4 | 124/337 | 8923/31623 | 0.7669 |
| Maximum retained | IS, $a_{\rm IS}=0.25$ | 0.115 | 20 | 27/49 | 974/1285 | 1.3756 |
| Excluded | CR, $a=0.15$ | 0.300 | 10 | 3/6 | 24440/73840 | 0.6620 |
| Excluded | CELL, $a=0.30$, $K_h=2$ | 0.250 | 10 | 8/28 | 5483/29101 | 0.6594 |

For **all four rows**, [direct per-seed counts](data/seed_counts.csv) from reruns reproduce the numerators, denominators and ratios above without using the rounded ratios to infer exposures. [The full diagnostic table](data/slice_diagnostics.csv) includes the mask `keep` and reports the ratio in `R_minus_kept` only for retained rows. The two retained endpoints have individual seed jackknife SEs of 0.0425 and 0.0244, respectively. The count cut is a reporting convention, with no guarantee of independent events or precise estimates. The range is neither a confidence interval nor a test of a constraint on excitation loss.

## 5. Locality and elastic stress

At $T=0.095$, with one prior slice, the [cutoff sweep](data/rk_sweeps.csv) gives $\mathcal R_+=73.34,43.69,15.10,6.96,4.02,2.94$ for $R_{\rm cut}=1.5,2.5,5,8,12,15$. At fixed radius 2.5, increasing $K_{\rm cut}$ from 1 to 2 to 4 gives ratios $43.69,44.49,37.71$ and unaccompanied onset fractions $0.794,0.668,0.566$. Enlarging the neighbourhood changes which sites are compared. Even the largest radius here is close to half the box length. A radius sweep alone cannot isolate long-range triggering.

We therefore also use the change in the local deviatoric virial stress vector $\boldsymbol\tau=((\sigma_{xx}-\sigma_{yy})/2,\sigma_{xy})$ between minimized structures. In the main IS analysis, consider sites with no activity above 0.25 at the site or within radius 3 in the preceding slice. Compare mean prior $\|\Delta\boldsymbol\tau\|$ between sites that move above threshold next and those that stay below it. The CLEAN subset requires all those prior local displacements to be below 0.05.

### Table 4. Prior stress changes at locally inactive sites

[Stress controls](data/kick_controls.csv) give hop-to-quiescent ratios in the middle columns. The last column gives a **difference** in stress units from a separate within-slice control. Errors are seed jackknife SEs.

| $T$ | Raw ratio | CLEAN ratio | Centred hops | Centred mean excess |
|---:|---:|---:|---:|---:|
| 0.150 | 1.223 (0.022) | 0.895 (0.025) | 1384 | −0.00482 (0.00150) |
| 0.135 | 1.453 (0.143) | 0.985 (0.060) | 1377 | −0.00572 (0.00217) |
| 0.125 | 1.455 (0.143) | 0.920 (0.132) | 941 | −0.00013 (0.01230) |
| 0.115 | 2.161 (0.550) | 0.966 (0.221) | 486 | +0.00667 (0.00291) |
| 0.105 | 4.025 (3.644) | 2.477 (2.208) | 271 | +0.00173 (0.00969) |
| 0.095 | 9.361 (25.952) | 2.303 (0.787) | 0 | — |

At $0.115$ the raw ratio falls from 2.16 to 0.97 under the stricter local filter. Subthreshold motion is a substantial potential confounder. The separate `KICKWS` control subtracts the mean over CLEAN sites in each slice before averaging over next-slice hops. It uses independent control runs with a scaled cage radius $1.45\sigma_{ij}$, requires an active source somewhere and at least 20 CLEAN sites, and thus has different conditioning from the main IS analysis. At $0.115$, the corresponding centred excess using the magnitude of a model quadrupolar stress sum from sources at $r\ge3$ (weights proportional to $1/r^2$) is $0.00419\pm0.00395$. At $0.095$ there are no eligible hops for the centred estimate.

A [recoil control](data/eshelby_recoil_control.csv) also distinguishes sources still above the displacement threshold after two IS intervals from those ending within threshold. For example, at $0.115$ and $r\simeq1.68$ the mean normalized stress-change alignment weighted by the source quadrupole for quiescent targets is $-0.033$ for persistent and $-0.170$ for returning sources. Elastic recoil can enter the statistic even when the target has no detected onset. The source split itself uses the later snapshot. These associations are compatible with a nonlocal contribution, but leave the fraction of genuinely spontaneous events undetermined.

### Additional plots

- [Figure 2](figs/fig2_sweeps_and_convergence.png) shows window, radius, size and smoothing checks. The smoothing variants in panel D use two seeds, while the standard curve pools the main runs. Differences there include seed variability.
- [Figure 3](figs/fig3_relaxation_and_elasticity.png) shows the archived relaxation fit and spatial correlations. In panel A the orange legacy bond points are excluded from the fit. In panel B only positive excesses above 0.01 are displayed. The inverse-square line is a guide. The quadrupolar stress projection in panel C is a same-interval measurement. Panel D uses the later snapshot to classify sources. The plots do not establish a causal power law.
- [Figure 4](figs/fig4_stress_kick_controls.png) shows the prior-stress checks and primary onset ratios by seed. Use Table 4 for untruncated errors. Panel C uses uncentred bins and is sensitive to pooling across slices. Panel D displays positive per-seed ratios with at least one facilitated onset, so it omits silent seeds. The red bars use all seeds.

## 6. Reproduction

Run commands from the folder containing this file. The following checks use only the Python 3 standard library.

```bash
python3 audit_rates.py          # recompute and check the saved diagnostics
python3 audit_rates.py --write  # regenerate data/slice_diagnostics.csv
python3 seed_check.py --verbose # check the subset of direct per-seed counts
python3 verify_tables.py        # compare the displayed tables with the CSVs
```

The [per-seed file](data/seed_counts.csv) contains direct C++ counts from 19 rerun trajectories covering 37 of 154 rows. The sample includes CR and CELL at $T=0.300,0.250,0.150$, IS at $0.300,0.250,0.115$ and the three bond controls at $0.150$. The check sums the records and recomputes the rates, both ratios and the jackknife errors independently of the class-split reconstruction. When only displacement, cell or bond counts are needed, the replay skips the optional FIRE minimizations on copies of the coordinates. The seed identifier is paired with temperature. The main and control series use offsets 2000 and 7000, respectively.

The simulations use C++17. Analysis of the raw logs, curve fitting and plotting use NumPy, SciPy and Matplotlib.

```bash
python3 fit_scales.py           # refit the archived relaxation times and onset slopes
python3 plot_rates.py           # regenerate Figure 1 from the two CSVs
bash run_all.sh --fixture       # run the permanent-step check with the C++ analyzer
bash run_all.sh --quick         # three-temperature smoke test
bash run_all.sh --recount 0.300 # replay this temperature from seed_counts.csv
bash run_all.sh --recount       # replay all groups saved in seed_counts.csv
bash run_all.sh                 # full single-core simulation and export
```

The [simulator](sim_2d_swap.cpp), [slice analysis](analyze_excitations.cpp) and [bond and stress controls](control_cb_esh.cpp) emit counts and sums. [summarize_results.py](summarize_results.py) pools them and performs the jackknife. [export_data_and_figs.py](export_data_and_figs.py) exports tables and plots. Full reruns can differ numerically with compiler and floating-point settings. The default full-run output goes to `.tmp/PC-001853/results/` relative to the working directory. Set `TMPDIR_PC1853` to choose a different work directory. The distributed data remain separate.

The archived relaxation table predates correction of inconsistent initial and retained bond cutoffs. Its legacy `tau_CB07`, `tau_CB05` and `CB_end` columns are excluded from the conclusions. The online scattering and mean-square displacement calculations now use a fixed-radius cage list separate from the diameter-scaled bond list. Replaying the four relaxation seeds at $T=0.300$ gives the archived scattering time 5.78053. The scattering fit is used only as a reference. The bond comparison in §§3–4 uses the separate, consistently scaled `CBFIX` counts.

