# PC-007930 · Thermal and rate rounding of brittle yielding at shear startup

## 1. Partial result at finite size

**The drop can broaden in strain while the plastic slip becomes more localized in space.** We find this in a two-dimensional thermal Eshelby elastoplastic model (EPM) with a fixed initial stress distribution ($R=0.08$) and barrier exponent $\alpha=3/2$. The deformation temperature $T$ enters the dynamics after preparation. We report the crossover at the sampled sizes $L$. The particle-glass calculations are limited checks.

- **Increasing temperature at a slow rate.** At $L=64$, $\dot\gamma=10^{-3}$, raising $T$ from 0 to $10^{-2}$ lowers the mean drop $\Delta\sigma$ from 0.40207 to 0.30304. Its mean 10–90% strain width $\Delta\gamma$ increases from 0.00964 to 0.01986 and its median duration from 9.41 to 14.69. The participation ratio $P$ falls from 0.1607 to 0.1309 (40 runs each), indicating a more concentrated slip field. In a separate sweep at the same size and rate, raising $T$ from 0.02 to 0.10 reduces $\Delta\sigma$ from 0.24341 to 0.06555, increases $\Delta\gamma$ from 0.05835 to 0.22448 and **increases** $P$ from 0.13894 to 0.37843 (25 runs each). These values use the original recording windows. With the shorter runs extended to a common final strain in each comparison, the direction of the changes persists but their magnitudes shift, especially at high $T$ (Sections 5.3–5.4).
- **Changing rate and size.** At $T=0$, $\dot\gamma=3\times10^{-2}$ and $L=64,128,256,512$, $\Delta\gamma$ stays near 0.136 and $P$ near 0.30 while the mean band count rises from 3.88 to 27.33. The magnitude still falls by 6.0%, from 0.40041 to 0.37634. At $\dot\gamma=3\times10^{-3}$ the width and localization continue to change appreciably through $L=512$. Section 5.2 gives the size dependence at both $T=0$ and $10^{-2}$. We infer neither a common crossover size $L^*(T,\dot\gamma)$ nor asymptotic rate exponents from these sizes.
- **Timing the drop without further loading.** After athermal quasistatic (AQS) loading, each sample starts its replay at its own peak immediately before its largest avalanche. At $T=0$ the mean starting stress falls from 0.79400 at $L=16$ to 0.67074 at $L=384$. The fit $\tau_{\rm SB}\simeq(2.085\pm0.114)L^{0.3947\pm0.0118}$ includes this change in starting stress. A separate temperature control reuses the same set of starting states at $L=64$ (Section 5.1).

## 2. Relation to the open problem

[Singh, Ozawa & Berthier (2020)](https://arxiv.org/abs/1912.06416) studied finite-rate rounding and multiple bands in athermal particle glasses. [Rossi et al. (2022)](https://arxiv.org/abs/2204.10683) give the quasistatic EPM used as our starting point. The platform record also identifies the athermal mean-field treatment of [Parley & Sollich (2024)](https://arxiv.org/abs/2310.07843) and the thermal softening of the startup and steady yield stresses studied by [Wan & Berthier (2026)](https://arxiv.org/abs/2610.16424). The peak alone does not determine how far the stress subsequently falls, how much strain the fall takes, or how localized the slip is. We measure these together in simple shear at fixed preparation. The [tensile failure studied by Richard et al.](https://arxiv.org/abs/2212.10102) involves a different loading geometry. Our measurements are confined to two dimensions.

## 3. Model and measurements

### 3.1 Thermal EPM

The `epm2d.c` lattice has $N=L^2$ periodic sites. With shear modulus, threshold, attempt frequency and barrier scale set to one, initial stresses are independent draws from

$$
P_0(s)\propto(1-s^2)\exp[-s^2/(2R^2)],\qquad -1<s<1.
$$

Uniform loading adds $\dot\gamma\,dt$ to each local stress. A plastic release $p$ at site $i$ changes $s_j$ by $G_{ji}p$. The discrete kernel has $\widehat G_0=-1$ and

$$
\widehat G_{\mathbf q\ne0}
=-\frac{4 k_x^2 k_y^2}{\mathcal G(k_x^2+k_y^2)^2},\qquad
k_\mu^2=2-2\cos(2\pi n_\mu/L),
$$

with $\mathcal G$ chosen for $G_{ii}=-1$. Redistribution is instantaneous. In `mode=dyn` a site with $|s|\ge1$ yields at unit rate, releasing $\operatorname{sgn}(s)(|s|-1+\eta)$ with $\eta$ exponential of mean one. Stable sites activate in either direction at rates $r_\pm=\exp[-(1\mp s)^\alpha/T]$, releasing $\pm\eta$. These rates vanish at $T=0$. At positive $T$ the implementation neglects directions with $(1\mp s)^\alpha/T\ge36$. We use $\alpha=1.5$ and Poisson delays except for the controls specified below.

The code uses $\Delta t=0.1$ in the driven grid and 0.05 for replays. In active steps it tests events with probability $1-\exp(-r\Delta t)$ and redistributes the releases together. For small thermal hazards it can advance across several steps of elastic loading, approximating the integrated activation hazard at the midpoint and skipping a test if this hazard is at most $10^{-14}$. Section 4 gives step-size checks. AQS instead loads to the next instability, then relaxes in synchronous rounds at unchanged strain. The AQS reference measures the largest avalanche. It assigns no physical time to those rounds.

### 3.2 Stress and slip observables

We use **single-sample** drops. In driven startup the stress maximum before $0.92\gamma_{\max}$ defines $\sigma_{\rm pk}$. We track the subsequent minimum until a fall greater than 0.10 is followed by a rebound greater than 0.04 from the running minimum, or until the record ends. The difference between the peak and that minimum is $\Delta\sigma$. We interpolate the first downward crossings of $\sigma_{\rm pk}-f\Delta\sigma$ in the unbinned stress record for $f=0.1,0.9$. Then

$$
\Delta\gamma=\gamma_{90}-\gamma_{10}=\dot\gamma\,\tau,\qquad
\tau=t_{90}-t_{10}.
$$

At a given positive rate, mean width and mean duration thus carry the same information. A median time can differ considerably from the mean. For small or broad drops the minimum can depend on the observation window.

The slip field $\Delta p_i$ is the accumulated signed plastic release per site. In driven runs `p_drop` stores the change from the running peak to the trough giving the largest stress fall tracked online. This window can extend past the rebound used by the stress analysis. It is not restricted to the 10–90% interval. AQS uses the largest avalanche and replays use the whole retained relaxation. We report

$$
P=\frac{(\sum_i|\Delta p_i|)^2}{N\sum_i(\Delta p_i)^2},\qquad
w_{\rm eff}=LP .
$$

Smaller $P$ indicates greater spatial concentration. $w_{\rm eff}$ is an effective width, which can include several bands. The chord spacing $\xi$ is the mean length of inactive runs along periodic rows and columns with both active and inactive sites. The activity threshold is twice the mean absolute slip (half the maximum if all sites would fall below threshold). If no chords occur the code returns $L$. For $N_{\rm SB}$, use the more variable of the row and column sums of absolute slip, counting contiguous periodic regions at or above the mean plus half a standard deviation. This projection can merge crossing bands. Neither $\xi$ nor $L/\langle N_{\rm SB}\rangle$ directly measures $L^*$.

The binned ensemble statistics are $\chi_{\rm con}=\max_\gamma(-d\langle\sigma\rangle/d\gamma)$ and $\chi_{\rm dis}=N\max_\gamma{\rm Var}(\sigma)$, where $\mathrm{Var}(\sigma)=n^{-1}\sum_{r=1}^n(\sigma_r-\langle\sigma\rangle)^2$ in each bin. They are distinct from single-sample widths.

### 3.3 Ensembles and errors

All tabulated values are means unless marked otherwise. Parentheses in the tables give one standard error (SE) in the last digits, computed from the sample standard deviation divided by $\sqrt n$. The raw `gpk(...)` field and `gpk_err` in the grid CSV are exceptions giving a standard deviation. Run counts decline with increasing size. Several comparisons reuse seeds, so marginal SEs describe each mean separately. Fit errors below are nominal diagonal weighted least-squares errors. They omit covariance between state points, discretization, dependence on measurement windows and uncertainty about extrapolation.

The main grid combines `03_main_grid.txt` and `03b_main_tail.txt`, using the latter if keys coincide. `analysis_out/epm_main_grid.csv` gives all sampled sizes and rates. Select `mode=dyn` for driven startup. In both `mode=aqs` and `mode=tau_sb` the printed `gdot` is an unused default. The driven grid uses seed 301 through $L=256$ and 302 at $L=512$. At $T=0$ the end strain is 1.15 (1.25 at rate 0.03) through $L=256$ and 1.20 at $L=512$. At $T=0.01$ it is 0.98 except at rate 0.03 and $L\le64$, where it is 1.25. Section 5.4 checks the effect of these differences. Section 5.6 describes the particle model.

## 4. Numerical checks

### 4.1 Kernel and time step

In `epm_data/01_convergence.txt` the $L=64,128$ kernel tests give $G_{ii}=\sum_jG_{ji}=-1$ to the printed precision and zero reported horizontal-band error. The following step-size tests use $R=0.08$ and $L=64$. The time column gives the mean followed by the median in square brackets. At zero drive the replay has a duration but no driven strain width.

| $T$ | $\dot\gamma$ | $\Delta t$ | $n$ | $\Delta\sigma$ | $\Delta\gamma$ | $\tau$ [median] | $P$ | $\xi$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.003 | 0.001 | 0.4 | 30 | 0.3659(52) | 0.01349(61) | 13.49 [12.23] | 0.1541(37) | 17.12(65) |
| 0.003 | 0.001 | 0.2 | 30 | 0.3671(68) | 0.01183(53) | 11.83 [11.47] | 0.1541(32) | 15.82(48) |
| 0.003 | 0.001 | 0.1 | 30 | 0.3604(69) | 0.01221(57) | 12.21 [10.75] | 0.1463(41) | 16.42(62) |
| 0.003 | 0.001 | 0.05 | 30 | 0.3517(70) | 0.01248(54) | 12.48 [12.28] | 0.1440(41) | 17.29(78) |
| 0.003 | 0.001 | 0.025 | 30 | 0.3637(61) | 0.01298(165) | 12.98 [11.23] | 0.1458(47) | 17.48(91) |
| 0.0 | 0.01 | 0.2 | 30 | 0.3840(67) | 0.06886(247) | 6.89 [6.61] | 0.2153(44) | 11.22(37) |
| 0.0 | 0.01 | 0.1 | 30 | 0.3812(55) | 0.06873(204) | 6.87 [6.65] | 0.2124(46) | 11.88(57) |
| 0.0 | 0.01 | 0.05 | 30 | 0.3828(55) | 0.07622(387) | 7.62 [6.86] | 0.2114(44) | 11.49(34) |
| 0.0 | 0.01 | 0.025 | 30 | 0.3920(51) | 0.06644(184) | 6.64 [6.51] | 0.2047(40) | 12.22(48) |
| 0.0 | replay | 0.2 | 40 | 0.4023(66) | — | 11.59 [10.71] | 0.1558(41) | 14.77(52) |
| 0.0 | replay | 0.1 | 40 | 0.3972(62) | — | 10.28 [10.05] | 0.1524(35) | 15.66(58) |
| 0.0 | replay | 0.05 | 40 | 0.4049(63) | — | 10.59 [10.00] | 0.1563(43) | 15.33(73) |
| 0.0 | replay | 0.025 | 40 | 0.4022(66) | — | 10.26 [9.70] | 0.1517(36) | 15.53(54) |

For example, at $(T,\dot\gamma)=(0.003,0.001)$ changing $\Delta t$ from 0.1 to 0.025 changes $P$ from 0.1463 to 0.1458 and the mean width from 0.01221 to 0.01298. The scatter limits the precision of comparisons between nearby points.

### 4.2 Athermal approach to AQS at fixed size

This rate sweep in `01_convergence.txt` uses $L=64$, $T=0$, $n=40$, seed 104 and $\gamma_{\max}=1.1$. It is separate from the main grid. In AQS the drop occurs at a single strain. The dashes indicate that no physical driving interval or elapsed time was measured. At the smallest positive rate the width SE rounds to zero at the printed precision and is omitted.

| $\dot\gamma$ | $\sigma_{\rm pk}$ | $\Delta\sigma$ | $\Delta\gamma$ | $\tau$ [median] | $P$ | $\xi$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.03 | 0.7938(22) | 0.3908(42) | 0.13890(264) | 4.63 [4.53] | 0.2874(38) | 8.17(19) |
| 0.01 | 0.7638(30) | 0.3881(45) | 0.06719(206) | 6.72 [6.47] | 0.2168(33) | 11.61(46) |
| 0.003 | 0.7426(41) | 0.3850(60) | 0.02750(94) | 9.17 [9.09] | 0.1760(43) | 14.41(49) |
| 0.001 | 0.7385(43) | 0.3923(55) | 0.01026(32) | 10.26 [10.11] | 0.1613(30) | 15.60(47) |
| 0.0003 | 0.7355(43) | 0.3879(54) | 0.00353(35) | 11.76 [10.54] | 0.1562(34) | 16.48(57) |
| 0.0001 | 0.7357(43) | 0.3921(61) | 0.00114(5) | 11.45 [10.74] | 0.1569(43) | 16.63(70) |
| 3e-05 | 0.7358(43) | 0.3921(54) | 0.00033(2) | 11.14 [10.81] | 0.1582(43) | 15.50(49) |
| 1e-05 | 0.7357(43) | 0.3944(53) | 0.00011 | 11.28 [10.62] | 0.1541(39) | 16.12(61) |
| AQS | 0.7376(40) | 0.3911(63) | — | — | 0.1549(49) | 17.85(72) |

As the imposed rate decreases, the stress drop stays near 0.39 while the strain interval narrows and $P$ approaches the AQS value. The main-grid AQS series provides a size check. The mean stress drop in the largest avalanche is 0.486 at $L=16$ and 0.312 at $L=256$. Between those sizes, $P$ decreases from 0.241 to 0.080 and the mean band count from 1.47 to 1.17. This is the brittle reference for the chosen preparation.

### 4.3 Peak softening and steady flow as separate diagnostics

For the main grid, define $d=\sigma_{\rm pk}(0,\dot\gamma,L)-\sigma_{\rm pk}(T,\dot\gamma,L)$. The original exploratory comparison keeps $T=0.001,0.003,0.01$ and $d>0.015$ (76 points). For $y=d^{3/2}/T$ the diagonal weight is $[1.5\sqrt{d}\sqrt{{\rm SE}_0^2+{\rm SE}_T^2}/T]^{-2}$, using the SEs of the peaks. With free slope and intercept, the unweighted $R^2$ of these weighted fits is 0.7471 for $\ln(1/\dot\gamma)$, 0.7889 for $\ln(T^{2/3}/\dot\gamma)$ and $-0.6471$ for $\ln(L^2 T^{2/3}/\dot\gamma)$. The score can be negative because the fitted objective is weighted. Allowing the three logarithms separate coefficients gives $-0.0604$ for $\ln L^2$, $+0.5627$ for $\ln(1/\dot\gamma)$ and $+0.4953$ for $\ln T$. This disfavors the particular positive area factor tested. Selection on $d$ and shared athermal baselines limit interpretation, and residual size dependence remains.

The `mode=steady` rows of `04_highT_steady.txt` use $L=32$, $n=10$, rates 0.001–0.03 and strains 1.2–3.0 for averaging. Fitting $\sigma_{\rm ss}=\sigma_y+K\sqrt{\dot\gamma}$ gives $\sigma_y=0.4089,0.3929,0.3835,0.3545,0.2741$ for $T=0,0.001,0.003,0.01,0.03$. With two degrees of freedom the respective $\chi^2$ values are 7.95, 2.06, 2.11, 0.45 and 19.91. A fit of $\sigma_y(0)-A_{\rm ss}T^{2/3}$ with both coefficients free gives $A_{\rm ss}=1.399\pm0.025$ ($\chi^2=11.47$ for 3 degrees of freedom). At $L=64$, $\dot\gamma=0.001$, fitting $d=A_{\max}T^{2/3}$ at $T=0.0003,0.001,0.003,0.01$ gives $A_{\max}=2.386\pm0.089$. These fits compare different protocols and sizes and have appreciable residuals. We measure the drop directly, without identifying the trough with a steady-state extrapolation.

## 5. Size, rate and temperature dependence

### 5.1 Zero-drive propagation from each sample's AQS peak

In `epm2d.c`, `mode=tau_sb` first loads the sample quasistatically. Whenever a larger avalanche is found, the code saves the stress field immediately before its trigger (`sig_pre`), the mean starting stress (`best_s0`), the trigger site and the first release. Here “peak” means the pre-avalanche stress at the **largest AQS drop**. The sample then evolves with zero additional strain. Its stress relaxes freely. On the first attempt the saved first release initiates the relaxation. If the replay drops less than half as far as the AQS event, the code retries from the same field with a new, enhanced first release ($1.5+\eta$), up to ten attempts in all, retaining the last if needed. The replay need not follow the same avalanche trajectory. At $T=0$ the relaxation stops when a step begins with no unstable sites. At $T>0$ the code requires five time units with neither instability nor a release. Both protocols have a time limit of 2,000.

The propagation-time proxy $\tau_{\rm SB}$ is the interval between the first 10% and 90% crossings of the replay's own total stress decrease. The raw `dgam1090` field in this mode repeats the time, so only `tau` is used. We do not infer a front velocity from this measurement.

**Size scan at $T=0$.** These are the ten size-series rows of `epm_data/02_tau_sb.txt` (seed 201, $\Delta t=0.05$, AQS loading to $\gamma_{\max}=1.1$). The starting stress is the reported `spk`. The per-run file `epm_data/replay_samples.csv` gives the individual starting stresses, strains and durations for all 442 size-series runs and for the temperature control below. Even at a single size the trigger stress varies. For example, the 60 samples at $L=64$ in the size scan start at stresses ranging from 0.66658 to 0.77921.

| $L$ | $n$ | $\sigma_{\rm start}$ | $\tau_{\rm SB}$ | $P$ | $N_{\rm SB}$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 60 | 0.79400(357) | 5.96(39) | 0.2199(64) | 1.47(7) |
| 24 | 60 | 0.77458(347) | 7.05(29) | 0.2022(39) | 1.78(10) |
| 32 | 60 | 0.76726(339) | 8.03(25) | 0.1866(41) | 1.67(11) |
| 48 | 60 | 0.74619(309) | 10.29(36) | 0.1628(34) | 1.60(10) |
| 64 | 60 | 0.73838(283) | 10.96(31) | 0.1488(24) | 1.57(11) |
| 96 | 60 | 0.72320(293) | 12.83(31) | 0.1272(24) | 1.35(7) |
| 128 | 30 | 0.71085(378) | 14.08(42) | 0.1125(30) | 1.33(9) |
| 192 | 30 | 0.70285(367) | 16.12(42) | 0.0990(25) | 1.10(7) |
| 256 | 16 | 0.68993(494) | 18.54(66) | 0.0829(30) | 1.12(9) |
| 384 | 6 | 0.67074(995) | 21.96(73) | 0.0668(34) | 1.00 |

![The AQS replays at ten sizes show a declining starting stress and an increasing 10–90% duration as L grows.](analysis_out/replay_sizes.png)

*Points show size means with one SE. The horizontal axis shows size on a logarithmic scale. The line on the left connects measurements. The curve on the right fits the replay duration over the measured sizes.*

Fitting the **mean times in linear time units** by minimizing $\sum_L[(\bar\tau_L-aL^\beta)/{\rm SE}_L]^2$ gives

$$
a=2.085\pm0.114,\qquad \beta=0.3947\pm0.0118,\qquad
\chi^2=7.48\quad(8\ {\rm degrees\ of\ freedom}).
$$

The same weights give $\chi^2=24.09$ for $c_0+c_1\ln L$. Fitting only through $L=256$ predicts 21.76 (power) or 18.97 (log) at 384, where the measurement is $21.96\pm0.73$. The largest size has only six runs. **The mean starting stress decreases from $0.79400\pm0.00357$ to $0.67074\pm0.00995$. The effective size exponent includes this change.** The fit does not separate the effect of size from the change in the starting state. It is not used to estimate $L^*$ from driven drop durations.

**Temperature control at $L=64$.** The other seven rows use seed 202 and 40 samples, including their own $T=0$ reference. Each sample's pre-trigger state is reused across replay temperatures. The mean starting stress is $0.72995\pm0.00373$ throughout this series, distinct from $0.73838\pm0.00283$ for the 60-sample $L=64$ size-series point. At $T=0,0.01,0.02$, respectively, $P$ is 0.1412, 0.2086, 0.2568, $\xi$ is 16.46, 10.90, 8.24 and $N_{\rm SB}$ is 1.30, 3.38, 5.30. Heating after the trigger here has a different effect from heating throughout slow startup (Section 5.3).

### 5.2 Driven drops at the measured sizes

For each rate and temperature below, $L=64,128,256,512$ have $n=40,24,12,6$ respectively. All columns give separate sample means at each size. For example, $0.40041(237)$ denotes $0.40041\pm0.00237$. The main grid CSV also includes $L=16,32$, intermediate temperatures and slower rates where available.

![At T=0, increasing L at rate 0.003 gives wider drops, lower participation and longer chords. Width and participation vary little at rate 0.03.](analysis_out/driven_sizes.png)

*Points show the main-grid means with one SE, sometimes smaller than the symbols. Lines connect measured sizes. Size is plotted on a logarithmic scale.*

**$T=0$**

| $\dot\gamma$ | $L$ | $\Delta\sigma$ | $\Delta\gamma$ | $\tau$ | $P$ | $\xi$ | $N_{\rm SB}$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.03 | 64 | 0.40041(237) | 0.13671(244) | 4.56(8) | 0.29929(385) | 7.94(15) | 3.88(27) |
| 0.03 | 128 | 0.38506(318) | 0.13834(240) | 4.61(8) | 0.29412(438) | 8.05(19) | 6.33(65) |
| 0.03 | 256 | 0.37924(178) | 0.13705(188) | 4.57(6) | 0.29786(268) | 7.70(11) | 9.75(103) |
| 0.03 | 512 | 0.37634(151) | 0.13562(113) | 4.52(4) | 0.30194(150) | 7.28(4) | 27.33(150) |
| 0.01 | 64 | 0.39516(396) | 0.07008(267) | 7.01(27) | 0.20907(335) | 12.26(38) | 1.98(20) |
| 0.01 | 128 | 0.36970(430) | 0.07248(196) | 7.25(20) | 0.19845(458) | 14.23(81) | 2.42(28) |
| 0.01 | 256 | 0.36044(236) | 0.07390(231) | 7.39(23) | 0.19936(588) | 14.23(142) | 5.42(76) |
| 0.01 | 512 | 0.34943(235) | 0.07625(76) | 7.63(8) | 0.20406(241) | 12.51(47) | 9.50(188) |
| 0.003 | 64 | 0.39887(557) | 0.02563(77) | 8.54(26) | 0.17780(402) | 13.97(50) | 1.88(20) |
| 0.003 | 128 | 0.35814(531) | 0.03177(72) | 10.59(24) | 0.14216(401) | 22.24(109) | 1.67(21) |
| 0.003 | 256 | 0.33920(425) | 0.03537(104) | 11.79(35) | 0.12360(468) | 31.80(220) | 1.75(25) |
| 0.003 | 512 | 0.32366(498) | 0.04131(205) | 13.77(68) | 0.10940(809) | 51.57(1064) | 2.83(70) |

**$T=10^{-2}$**

| $\dot\gamma$ | $L$ | $\Delta\sigma$ | $\Delta\gamma$ | $\tau$ | $P$ | $\xi$ | $N_{\rm SB}$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.03 | 64 | 0.35979(345) | 0.15365(374) | 5.12(12) | 0.29918(444) | 7.93(16) | 4.33(33) |
| 0.03 | 128 | 0.34075(303) | 0.13660(177) | 4.55(6) | 0.27320(279) | 7.66(15) | 8.33(66) |
| 0.03 | 256 | 0.33649(201) | 0.13343(108) | 4.45(4) | 0.27989(163) | 7.28(7) | 17.50(171) |
| 0.03 | 512 | 0.33322(130) | 0.13511(36) | 4.50(1) | 0.27915(131) | 7.23(5) | 32.50(238) |
| 0.01 | 64 | 0.34556(470) | 0.07126(171) | 7.13(17) | 0.21329(336) | 10.51(26) | 2.52(20) |
| 0.01 | 128 | 0.32721(330) | 0.07795(150) | 7.79(15) | 0.20368(414) | 12.33(49) | 4.12(58) |
| 0.01 | 256 | 0.31538(292) | 0.08210(121) | 8.21(12) | 0.20061(580) | 12.56(91) | 6.75(96) |
| 0.01 | 512 | 0.30642(181) | 0.08279(78) | 8.28(8) | 0.21088(218) | 10.92(20) | 12.67(138) |
| 0.003 | 64 | 0.31198(454) | 0.04087(245) | 13.62(82) | 0.14645(304) | 17.71(67) | 1.52(11) |
| 0.003 | 128 | 0.29614(291) | 0.03771(89) | 12.57(30) | 0.13589(344) | 21.52(118) | 2.71(39) |
| 0.003 | 256 | 0.28262(332) | 0.04227(80) | 14.09(27) | 0.11777(533) | 29.95(300) | 2.67(57) |
| 0.003 | 512 | 0.27672(377) | 0.04716(171) | 15.72(57) | 0.11660(639) | 30.47(453) | 3.00(73) |

**Fastest rate, $\dot\gamma=3\times10^{-2}$.** At $T=0$ over $L=64$–512, the width ranges from 0.13562 to 0.13834 and $P$ from 0.29412 to 0.30194. The drop magnitude decreases from 0.40041 to 0.37634, with a smaller fractional change from 128 to 512 (−2.3%). This decline is larger than the individual SEs at the endpoints. We describe only the width and participation as approximately flat over $L=64$–512 at $T=0$. In the original $T=10^{-2}$ grid the $L=64$ width is 0.15365, while the three larger sizes have widths 0.13343–0.13660 and $P=0.27320$–0.27989. These three ensembles used a shorter strain window, which shifts the values (Section 5.4).

The mean band count increases at this rate. We do not fit a growth law to it. At $T=0$, $L/\langle N_{\rm SB}\rangle$ takes the values 16.5, 20.2, 26.3 and 18.7, using the printed mean counts. The spacing decreases from 7.94 to 7.28 between the endpoints. The disconnected susceptibility takes the values 3.53, 6.03, 4.04 and 7.59. We do not infer simultaneous saturation of these quantities.

**Intermediate rate, $\dot\gamma=10^{-2}$.** At $T=0$ from $L=128$ to 512, $P$ stays near 0.20, but $\Delta\sigma$ decreases by 5.5% and $\Delta\gamma$ increases by 5.2%. At $T=10^{-2}$ the corresponding changes are −6.4% and +6.2%. We retain this size dependence.

**Slower rate, $\dot\gamma=3\times10^{-3}$.** At $T=0$, for $L=128,256,512$, the chord spacings are **22.2, 31.8, 51.6** and the participation ratios are **0.142, 0.124, 0.109**. Although the last spacing has an SE of 10.64, the drift also appears in the stress observables. The magnitude falls from 0.35814 to 0.32366 and the width rises from 0.03177 to 0.04131 (+30.0%), with mean time increasing from 10.59 to 13.77. At $T=10^{-2}$ the last two estimates of $P$ are close, yet width grows from 0.03771 at 128 to 0.04716 at 512 (+25.1%). Pooling $L\ge128$ would mix visibly different values. The large-size limit at this and slower rates remains open.

### 5.3 Heating during startup

The following main-grid comparisons use $R=0.08$ throughout. The mean width and median time are reported separately.

| $\dot\gamma$ | $L$ | $T$ | $n$ | $\Delta\sigma$ | $\Delta\gamma$ | Median $\tau$ | $P$ | $\xi$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.001 | 64 | 0.0 | 40 | 0.40207(557) | 0.00964(30) | 9.41 | 0.16072(357) | 15.64(59) |
| 0.001 | 64 | 0.01 | 40 | 0.30304(359) | 0.01986(305) | 14.69 | 0.13093(332) | 18.60(64) |
| 0.001 | 128 | 0.0 | 24 | 0.35555(619) | 0.01279(35) | 12.63 | 0.11830(292) | 27.92(100) |
| 0.001 | 128 | 0.01 | 24 | 0.28491(394) | 0.01964(154) | 17.68 | 0.10810(339) | 27.33(122) |
| 0.001 | 256 | 0.0 | 12 | 0.33273(490) | 0.01542(40) | 15.38 | 0.09532(343) | 44.98(281) |
| 0.001 | 256 | 0.01 | 12 | 0.25474(470) | 0.02054(78) | 19.95 | 0.08640(541) | 43.19(381) |
| 0.0001 | 128 | 0.0 | 24 | 0.35508(724) | 0.00139(4) | 13.81 | 0.11376(245) | 27.82(155) |
| 0.0001 | 128 | 0.01 | 16 | 0.24502(632) | 0.00411(40) | 40.20 | 0.07605(324) | 34.63(153) |

**Rate dependence at positive temperature.** Read across Sections 5.2 and 5.3 at the same $L=128$, $T=0.01$ and final strain 0.98. Lowering the rate from 0.003 to 0.001 to 0.0001 lowers the mean drop (0.29614, 0.28491, 0.24502) and participation (0.13589, 0.10810, 0.07605). The drop takes longer in time (median 12.29, 17.68, 40.20) but spans less strain (mean width 0.03771, 0.01964, 0.00411).

**Temperature dependence at fixed rate.** At $\dot\gamma=10^{-3}$ the decline in participation on heating from 0 to 0.01 is most pronounced at $L=64$. At the two larger sizes the differences in $P$ are smaller and $\xi$ does not show the same increase. At the slower $\dot\gamma=10^{-4}$ and $L=128$, the mean width increases from 0.00139 to 0.00411 while $P$ declines from 0.11376 to 0.07605. These are finite-size comparisons. Neither the sign nor the size of a thermal change should be assumed to hold at arbitrary $L$.

The separate sweep in `epm_data/04_highT_steady.txt` uses $L=64$, $\dot\gamma=10^{-3}$, seed 401 and $n=25$ per temperature.

| $T$ | $\sigma_{\rm pk}$ | $\Delta\sigma$ | $\Delta\gamma$ | Median $\tau$ | $P$ | $\xi$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.0 | 0.7302(50) | 0.38020(616) | 0.01104(56) | 10.11 | 0.14478(429) | 17.89(81) |
| 0.0001 | 0.7385(43) | 0.39834(743) | 0.00998(38) | 9.88 | 0.16308(447) | 14.85(65) |
| 0.0003 | 0.7329(53) | 0.39207(750) | 0.01000(52) | 10.00 | 0.15600(457) | 15.66(78) |
| 0.001 | 0.7229(42) | 0.37868(651) | 0.01113(48) | 10.71 | 0.15019(324) | 16.36(62) |
| 0.003 | 0.6939(50) | 0.35285(627) | 0.01199(49) | 11.63 | 0.14763(516) | 17.04(86) |
| 0.01 | 0.6265(41) | 0.30771(655) | 0.02284(308) | 17.64 | 0.13226(533) | 18.37(94) |
| 0.02 | 0.5477(32) | 0.24341(482) | 0.05835(1518) | 29.04 | 0.13894(779) | 18.27(104) |
| 0.03 | 0.4796(33) | 0.19804(414) | 0.13446(2380) | 92.11 | 0.15314(831) | 16.75(84) |
| 0.05 | 0.3693(20) | 0.13878(311) | 0.13870(1258) | 120.29 | 0.19278(739) | 10.87(54) |
| 0.08 | 0.2319(10) | 0.09034(195) | 0.17704(900) | 180.34 | 0.30412(769) | 6.89(9) |
| 0.1 | 0.1573(9) | 0.06555(143) | 0.22448(1102) | 241.03 | 0.37843(818) | 6.78(11) |

The decrease in $P$ between $T=0$ and 0.01 is smaller in this sweep than in the 40-run grid. The sign of the change reverses on further heating, with a broad, less localized drop by $T=0.10$. The data do not imply strict monotonicity at the lowest temperatures or locate a sharp boundary. At $T=0.02$ the mean time is 58.35 and the median 29.04, illustrating the sensitivity of a mean to long drops. For $T=0.05,0.08,0.10$ the maximum strain is shortened to 0.75, 0.60, 0.55 respectively from 1.0. Once a drop is too small to satisfy the rebound rule, its measured extent is especially sensitive to the end of the trajectory.

### 5.4 Check with a common final strain

The original records end at different $\gamma_{\max}$. This matters because the peak search and the subsequent minimum depend on the available strain interval, and the online slip measurement can extend beyond the first trough. We repeated the shorter runs with the **same seeds, sample counts and time step**, changing only $\gamma_{\max}$ to match the comparison runs. The tables below give the extended measurements. The arrows indicate the old and new final strains. These are sensitivity checks on the same samples, so we do not pool them with the originals. The inputs are in `epm_data/06_window_check.txt`.

**Main grid.** At $\dot\gamma=0.03$ we use 1.25 for $L=64$–512 at both temperatures. At $\dot\gamma=0.003$ we use 1.20 for $T=0$. All four $T=0.01$ records at that rate already end at 0.98. For the $L=64$, $\dot\gamma=0.001$ temperature comparison we use 1.15.

| $\dot\gamma$ | $L$ | $T$ | $n$ | $\gamma_{\max}$ | $\Delta\sigma$ | $\Delta\gamma$ | Median $\tau$ | $P$ | $\xi$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.03 | 512 | 0.0 | 6 | 1.2 → 1.25 | 0.37634(151) | 0.13562(113) | 4.52 | 0.30194(150) | 7.28(4) |
| 0.03 | 128 | 0.01 | 24 | 0.98 → 1.25 | 0.35149(283) | 0.14741(277) | 4.87 | 0.30064(377) | 7.69(17) |
| 0.03 | 256 | 0.01 | 12 | 0.98 → 1.25 | 0.34503(198) | 0.14238(110) | 4.76 | 0.31088(335) | 7.26(8) |
| 0.03 | 512 | 0.01 | 6 | 0.98 → 1.25 | 0.34005(130) | 0.14233(46) | 4.74 | 0.30926(188) | 7.16(5) |
| 0.003 | 64 | 0.0 | 40 | 1.15 → 1.2 | 0.39887(557) | 0.02563(77) | 8.39 | 0.17835(397) | 14.04(51) |
| 0.003 | 128 | 0.0 | 24 | 1.15 → 1.2 | 0.35814(531) | 0.03177(72) | 10.41 | 0.14216(401) | 22.24(109) |
| 0.003 | 256 | 0.0 | 12 | 1.15 → 1.2 | 0.33920(425) | 0.03537(104) | 11.70 | 0.12360(468) | 31.80(220) |
| 0.001 | 64 | 0.01 | 40 | 0.98 → 1.15 | 0.30367(346) | 0.02002(305) | 14.69 | 0.14053(509) | 18.89(64) |

- At $T=0$, extending $L=512$ at rate 0.03 leaves the reported $\Delta\sigma,\Delta\gamma,P,\xi$ unchanged to the printed precision. At rate 0.003 the same holds for $L=128,256$. Thus the substantial drift over $L=128,256,512$ survives matching the end strain.
- At $T=0.01$ and rate 0.03 the short records affect the apparent leveling. At $L=512$, extending 0.98 to 1.25 changes $\Delta\gamma$ from 0.13511 to 0.14233 and $P$ from 0.27915 to 0.30926. In particular, a small size variation within one window does not imply a temperature-independent value.
- At $L=64$ and rate 0.001, matching the end strain to the $T=0$ runs changes $P$ at $T=0.01$ from 0.13093 to 0.14053. This is still below 0.16072 at $T=0$. The median time stays at 14.69, above the athermal 9.41.

**Separate temperature sweep.** Extending the last three temperatures to the common end strain of 1.0 gives

| $\dot\gamma$ | $L$ | $T$ | $n$ | $\gamma_{\max}$ | $\Delta\sigma$ | $\Delta\gamma$ | Median $\tau$ | $P$ | $\xi$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.001 | 64 | 0.05 | 25 | 0.75 → 1.0 | 0.15165(277) | 0.27983(2577) | 293.40 | 0.26103(1118) | 10.93(59) |
| 0.001 | 64 | 0.08 | 25 | 0.6 → 1.0 | 0.10027(130) | 0.30819(2691) | 260.76 | 0.45543(1251) | 9.03(23) |
| 0.001 | 64 | 0.1 | 25 | 0.55 → 1.0 | 0.07217(114) | 0.33610(3161) | 277.49 | 0.51812(1850) | 9.36(34) |

Comparing $T=0.02$ with 0.10 at this common endpoint, the mean drop still decreases (0.24341 to 0.07217), while the width (0.05835 to 0.33610) and participation (0.13894 to 0.51812) increase. The magnitudes depend strongly on the observation window. In particular, at $T=0.05$ the measured width changes from 0.13870 to 0.27983. At high $T$ these are finite-record measures of a broad decline, with no claim of a well-separated single avalanche.

### 5.5 Model controls

In `epm_data/05_robustness.txt`, varying $R$ at $L=64$ and $\dot\gamma=10^{-3}$ gives the following comparisons from $T=0$ to 0.01 ($n=25$). At $R=0.05$ participation drops from 0.2081 to 0.1583 and spacing increases from 12.67 to 17.17. At $R=0.25$ participation rises from 0.1320 to 0.1661 and spacing falls from 14.01 to 11.74. The sizable increase in $P$ when only the replay temperature is raised (Section 5.1) also cautions against attributing the entire driven trend to band propagation. One possible interpretation is that thermal yielding earlier in the loading history leaves less of the bulk near instability during the drop. The controls do not isolate that mechanism.

At the same size and rate with $R=0.08$, the peak shifts $d$ at $T=0.01$ are 0.0231, 0.1041 and 0.1935 for $\alpha=1,1.5,2$, respectively. These three barrier choices give different magnitudes of softening. Replacing the Poisson slip delay by a unit deterministic delay at $T=0$, $\dot\gamma=0.03$ gives widths 0.08816 and 0.08961 and participation 0.4178 and 0.4210 at $L=64$ and 128 ($n=20$). Two sizes provide a local comparison only.

### 5.6 Limited off-lattice checks

`glass2d.c` describes a 2D polydisperse glass at unit number density with Lees–Edwards boundaries. The interaction is a smoothed inverse twelfth power cut off at $1.25d_{ij}$, where $d_{ij}=(d_i+d_j)(1-0.2|d_i-d_j|)/2$. Diameters follow $P(d)\propto d^{-3}$ with $d_{\min}/d_{\max}=0.45$. Swap Monte Carlo preparation ends at fixed $T_p=0.045$ (8,000 final sweeps through $N=4096$, 6,000 at 8192). The same parent configurations are used across deformation conditions. The maximum global sixfold order is 0.0648 and the size-group means of $U_{\rm eq}-U_{\rm IS}$ per particle span 0.0440–0.0452. These diagnostics alone do not establish equilibration.

AQS uses strain increments of $5\times10^{-4}$ and FIRE minimization. For $N=1024,2048$ ($n=6,3$), mean largest single-step drops are 0.2044 and 0.2103. The corresponding participation values computed across that step are 0.1404(203) and 0.0828(67). For driven deformation the code integrates overdamped Langevin dynamics with unit drag, noise amplitude $\sqrt{2T\Delta t}$ and, for $T>0$, 50 time units at zero shear before loading. At $N=1024$, $T=0.03$, $\dot\gamma=0.0003$ one parent's smoothed peak changes from 0.4601 to 0.4590 when $\Delta t$ is halved from 0.001 to 0.0005.

Here `pr_dump` applies the participation formula to the nonaffine displacement measure $D^2_{\min}$ (neighbor radius 2.5) accumulated from zero strain to a prescribed strain. `xi_dump` uses a threshold of 2 on its spatially binned field. These measures can include thermal motion and use a different window than the EPM slip field. We use the fixed-strain values to avoid possible boundary-neighbor clipping in the auxiliary particle `pr_drop` calculation for large, already sheared reference configurations.

| $N$ | $n$ | `pr_dump` at 0.01 | `xi_dump` at 0.01 | `pr_dump` at 0.003 | `xi_dump` at 0.003 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1024 | 6 | 0.4196(127) | 7.17(38) | 0.2962(171) | 10.33(75) |
| 2048 | 4 | 0.4146(176) | 7.09(23) | 0.3286(164) | 8.89(25) |
| 4096 | 3 | 0.4030(129) | 7.29(21) | 0.2948(149) | 9.45(13) |
| 8192 | 1 | 0.4247 | 6.99 | 0.3197 | 9.27 |

The column labels give strain rates at $T=0$. The measurement strains are 0.19 at rate 0.01 and 0.16 at 0.003. The single $N=8192$ parent has no estimable between-parent SE. At rate 0.003 and $N=1024$, `pr_dump` is 0.2962(171), 0.2949(175), 0.3075(257), 0.2780(144), 0.3132(197) for $T=0,0.003,0.01,0.02,0.03$. Only $N=1024$ reaches $T=0.03$. At $N=2048,4096$ the paired $T=0$ to 0.02 comparison uses four and two parents, respectively. At rate 0.0003 the paired $N=1024$ subset has four parents, with `pr_dump` changing from 0.1799(198) to 0.2112(290) between $T=0$ and 0.03. These checks do not resolve a large-size limit, temperature independence, or the EPM's low-temperature localization trend in the particle model.

## 6. Scope and open questions

At fixed preparation the athermal drop spans a narrow strain interval at slow drive and a broad one with several bands at the fastest rate. At $L=64$ and rate 0.001 the comparison from $T=0$ to 0.01 shows a smaller, slower, more spatially concentrated drop. At higher $T$ the slip spreads out. The size dependence differs between observables. We leave open how chord spacing, size divided by band count and any scale inferred from replay time are related.

Large-$L$ behavior at slow drive and the joint dependence of a crossover size on $T$ and $\dot\gamma$ remain open. The size scan also leaves propagation at matched starting stress unresolved. The EPM has instantaneous redistribution and a common activation scale. Its quantitative trends should not be transferred to particle dynamics, different annealing histories or three dimensions without further tests.

## 7. Reproduction

From this folder, run

```bash
bash reproduce.sh
```

To use the archived simulations without compiling, run `bash reproduce.sh --analysis`. It recalculates both analyses, checks all ten numerical tables against this document, compares the individual replay peaks and times with `02_tau_sb.txt` and independently refits the ten-size time series. Run `python3 plot_sizes.py` to regenerate the figures. See [README.md](README.md) for the protocol split, data files and simulation commands.
