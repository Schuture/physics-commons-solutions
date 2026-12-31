# Local vibrational weight and transverse attenuation in 2D glasses

## 1. Question and scope

This is a partial numerical result about **variation of the Rayleigh coefficient across glasses**. The observable is a window average of $\Gamma_T(\omega)/\omega^3$ in the harmonic approximation at zero temperature. The predictor counts directions with concentrated relative motion on bonds, separately from the acoustic mode spectrum. The two-term fit is an empirical comparison. Its terms need not be statistically independent or additive scattering channels.

For the 16 states, write $y=B_3\omega_0^2$ for reduced damping, $p=B_3^D\omega_0^2$ for a Debye estimate and $n$ for the per-particle count of local directions up to $0.50\omega_0$. Here $\omega_0$ is the transverse sound speed times the square root of number density. The revised relative-error fit is

$$
\widehat y=2.0167\,p+314.96\,n .
$$

Its leave-one-interaction-out mean absolute error is **0.1177 dex**, compared with 0.1444 for $n$ alone and 0.2819 for $p$ alone under the same fitting loss. Local weight tracks a substantial part of the variation. The gain over the count alone is uncertain under resampling. A single predictor based on the shear-modulus interquartile range (IQR) has lower held-out error here, 0.0855 dex. I withdraw the original claim that the two-term fit transfers best. The Debye estimate differs from the frequency-preserving wave substitution in the literature (Section 6).

The [original linked deposit](https://github.com/Schuture/physics-commons-solutions/tree/2ad180c8cf2c82b308b895584631893c3e855594/swarm/PC-011568) contains ensemble means but lacks the original engine header and configuration tables. The inventory and aggregate are preserved in `audit/`. All revised measurements use a **new implementation and fresh configurations** for the same four interactions and 16 preparation labels. They replace the old measurements. Reusing the seed labels does not recover the old configurations. Section 4 separates the effect of changing a cutoff on identical samples from the change of dataset.

## 2. Glasses and damping

All masses are one and the square box is periodic. IPL12, IPL8 and IPL6 have $\rho=1$ and interactions $(\sigma_{ij}/r)^m$ with $m=12,8,6$. Diameter quantiles at the midpoints of equal-probability intervals in $p(\sigma)\propto\sigma^{-3}$ have endpoint ratio 0.45 for the parent distribution and are rescaled to sample mean one. We use $\sigma_{ij}=(\sigma_i+\sigma_j)(1-0.2|\sigma_i-\sigma_j|)/2$. KALJ is the 65:35 Kob–Andersen (KA) binary Lennard-Jones glass at $\rho=1.2$ with $(\sigma,\epsilon)_{AA,AB,BB}=(1,1),(0.8,1.5),(0.88,0.5)$ and potential $4\epsilon[(\sigma/r)^{12}-(\sigma/r)^6]$. In both families a polynomial in $1,(r/\sigma)^2,(r/\sigma)^4$ sets the value and first two derivatives to zero at the cutoff, $1.25\sigma$ for IPL and $2.5\sigma$ for KA.

The submitted cooling schedule starts with 500 Monte Carlo sweeps at 2.5 (IPL) or 3.5 (KA). The replacement uses random displacements with step adaptation in the first half of each stage and 25% swap attempts for IPL only. See `preparation.hpp` and `states.tsv` for all stages, seeds and final sweep counts. $T_p$ labels a finite hold before quench. Equilibration at each $T_p$ is unestablished. Energy per particle and elastic moduli give additional checks on changes of stability.

FIRE followed by Newton steps yields fixed-cell minima. We attempt Newton polishing once the largest absolute force component falls below $0.002$, with at least 81 FIRE steps between attempts. Two large KA quenches were slow with this early switch. For **all** $N=4096$ KA glasses we therefore delay the switch until $10^{-5}$ and allow a retry after 801 steps. The final tests are the same for every model. We require a maximum absolute force component $\le10^{-10}$ and a positive Cholesky factorization of the Hessian $H$ with two translations removed. For zero-net-force inputs fixing one particle and recentering the solution implements $H^+$. The elastic response subtracts $\Xi_a^T H^+\Xi_b/V$ from the affine curvature per area, where $\Xi_a$ is the force derivative under strain $a$. The two shear deformations are simple shear $x\mapsto x+\gamma y$ and pure shear $(x,y)\mapsto(e^{\delta/2}x,e^{-\delta/2}y)$ applied after it. This convention includes the stress terms in the second derivatives. We retain configurations with positive two-dimensional shear curvature, positive bulk modulus $K$ and relative solve residual below $10^{-7}$. Rejected rows remain in `data/configs.tsv`.

For shear $s$ with $v_s^2=G_s/\rho$, we use the small-wavevector nonaffine-force expression of [Flenner and Szamel, Eq. (2)](https://arxiv.org/abs/2406.18667) with a finite spectral resolution,

$$
\Gamma_{s,\eta}(\omega)=
\frac{\omega}{Nv_s^2}\operatorname{Im}\big[\Xi_s^T(H-(\omega+i\eta)^2I)^{-1}\Xi_s\big].
$$

Here $\Gamma$ is the energy linewidth (amplitude envelope $e^{-\Gamma t/2}$). At positive frequency the zero-width spectral weight of eigenmode $E_j$ is $\pi |\Xi_s^T E_j|^2/(2Nv_s^2)$. We use the three-term Lanczos continued fraction for this scalar response (1,200 steps for IPL, 2,400 for KA). We average the two shear rates, divide by $\omega^3$, then average equally over the grid in the **posted** window `wlo..whi` and equally over accepted $N=4096$ samples. The grid step is 0.02 for IPL and 0.04 for KA. Both endpoints are included. The primary width is 0.04. We call the result $B_3$ throughout. These are finite-box, finite-window estimates. We do not take an infinite-volume or zero-width limit.

For scaling we use $v_T^2=G_{xy}/\rho$, $v_L^2=(K+G_{xy})/\rho$, $\omega_0=\sqrt\rho\,\langle v_T\rangle_{4096}$, $y=B_3\omega_0^2$. The plane-wave covariate $p=B_3^D\omega_0^2$ uses the deposited Debye prescription defined in Section 6.

## 3. What is counted

For every interacting bond let $(Dz)_{ij}=(z_i-z_j)\cdot\hat r_{ij}$. As in the submission we use a radial-bond variant of the pseudoharmonic mode (PHM) search,

$$
 C(z)=\frac{(z^THz)^2}{\sum_b(Dz)_b^4},\qquad
 z'\propto H^+D^T(Dz)^{\circ 3},\qquad \omega_z=\sqrt{z^THz}
$$

with centered unit vectors and componentwise cubing. A normalized smooth wave has bond differences of order $k/\sqrt N$, so at small $k$ the denominator is of order $k^4/N$ while the numerator is of order $k^4$. Concentrating strain in a core can greatly lower this cost. The returned directions can still have extended displacement tails. Their Rayleigh quotients define a **catalogue of local excitations**, not a partition of the harmonic eigenvectors.

On $N=1024$ glasses the grid has $\operatorname{round}(L/2.5)$ points per side. In each radius-4 cavity, eight local solves starting with a central bond dipole initialize the global iteration. Outside particles are clamped only for initialization. We stop near repeats of a converged direction (absolute overlap above 0.99999 on iterations 1 or multiples of 3). Otherwise within 100 global iterations we require

$$
 \frac{\|Hz-\lambda D^T(Dz)^{\circ3}\|}{\|Hz\|}\le10^{-5},
 \qquad \lambda=\frac{z^THz}{\sum_b(Dz)_b^4}.
$$

We sort by frequency, keep a direction if its absolute overlap with every retained one is at most 0.5, then apply the output ceiling. This finite search does not certify all minima. We exclude $N_{\rm eff}=1/\sum_i|z_i|^4<3$ from analysis. The participation and seeding checks below quantify some of the ambiguity of this separation.

For $x=\omega_z/\omega_0$ and $M$ accepted small boxes at a state we distinguish

$$
 n=\frac{\#\{x\le0.50\}}{1024M},\qquad
 n_{\rm band}=\frac{\#\{0.15\le x\le0.50\}}{1024M},\qquad
 A_4=\frac{5n_{\rm band}}{0.50^5-0.15^5}.
$$

This resolves an ambiguity in the issue text. The posted code’s `n_qlm` was cumulative. Its `Ag4_dl` used the band and divided by all attempted boxes, including rejects. Both now use accepted IDs, with zero counts retained. $A_4$ is a rescaled band integral. It would equal $A_g\omega_0^5$ for an exact per-particle density $A_g\omega^4$ on this interval. Because the two predictors share nearly all their modes, agreement between their regressions gives no independent confirmation of a quartic law.

## 4. Cutoff correction

The old KA jobs requested 2.0, below all three posted upper band edges. The missing historical routine prevents an inference about its exact behavior. The replacement searches without a frequency restriction and saves through 3.2 for KA and 2.4 for IPL. `analyze_11568.py` checks coverage and fails on missing configurations or inconsistent mode totals. To isolate censoring we also trim **the same new KA lists** at 2.0, holding all other inputs fixed.

First, with the *posted* $\omega_0$ values, the comparison is as follows. The column “posted” is a separate historical observation. The last three count columns all use the replacement search.

| $T_p$ | Posted upper edge | Posted band | New through 2 | New above 2 in band | New full band | Apparent $\beta$ clipped → full |
|---:|---:|---:|---:|---:|---:|---:|
| 1.00 | 2.27764 | 66 | 70 | 20 | 90 | 0.050 → 0.923 |
| 0.65 | 2.24539 | 55 | 76 | 20 | 96 | 0.270 → 1.050 |
| 0.45 | 2.25879 | 58 | 83 | 19 | 102 | 0.076 → 0.814 |

These 59 frequencies are in `audit/posted_edge_tail.tsv`. For samples with at least ten band modes the exponent maximizes $\beta\sum\log x_i-m\log\int_{0.15}^{0.50}x^\beta dx$ for $m$ observations. The clipped diagnostic deliberately keeps the nominal upper endpoint in the likelihood to illustrate the bias. We also fit with the correctly shortened support in `tables/cutoff.tsv`. We estimate exponent errors by deleting one configuration at a time, holding the edges fixed. The corrected exponents need not approach four.

For the revised fits we recompute the edges from the new large boxes. The penultimate column fits the truncated list twice, first with the nominal support and then with the support ending at 2. The last column gives the spectral exponent using the full band.

| KA $T_p$ | New edge | Band through 2 → full | Cumulative through 2 → full | Added | Apparent $\beta$ → shortened support | $\beta$ full |
|:---|---:|---:|---:|---:|---:|---:|
| 1 | 2.29520 | 70 → 91 | 72 → 93 | 21 | -0.018 → 1.108 | 0.888 ± 0.412 |
| 0.65 | 2.24782 | 76 → 96 | 78 → 98 | 20 | 0.260 → 1.288 | 1.039 ± 0.377 |
| 0.45 | 2.29375 | 83 → 103 | 84 → 104 | 20 | -0.060 → 1.039 | 0.697 ± 0.385 |

The 61 frequencies above 2 in the revised bands, including seed, grid index and residual, are in `tables/KALJ_tail.tsv`. On one minimum per temperature (80000, 81000, 82000), separate runs with ceilings 2, 3.2 and 4 give band counts (10, 11, 11), (12, 12, 13) and (12, 12, 13). Common frequencies agree to the stored precision. Increasing the grid from 12 to 17 points per side gives (12, 12, 13) at 3.2. The check in `tables/cutoff_check.tsv` isolates the ceiling effect for this search.

The revised KA exponents increase relative to the incorrectly truncated likelihood. They remain well below four. The count is therefore a direct empirical observable here, whereas the quartic normalization is a convention.

To distinguish upper-edge coverage from convergence of the search itself we also changed the grid on **all 30** KA minima. With 289 starts per box instead of 144, band counts are (92, 99, 104), cumulative counts (94, 101, 105), and 4 boxes change their band count. The denser search gives exponents 0.906, 1.138 and 0.776. The catalogue still depends on the local optimization and overlap rules. The results below use the original grid spacing for all interactions. See `tables/grid_counts.tsv` and `tables/grid_check.tsv`.

### State data

There are 417 accepted small boxes out of 420 and 69 accepted large boxes out of 70. We use the same small boxes for modes and modulus fluctuations. The table gives accepted sample sizes (small/large), the scale, the two damping estimates with configuration standard errors, counts (cumulative/band), local predictors and the spectral exponent. We attempted four large boxes per state except for ten at IPL12 0.03 to compare with the paper. The posted schedule used ten large boxes at every IPL state and separate modulus statistics on 60 small IPL or 20 small KA boxes. The new modulus estimates use the same 30 IPL or 10 KA attempts per state as the mode search. The four shear rejections are seeds 30006, 50000, 51011 and 71001. Dashes denote fewer than ten band modes. See `summary_PC011568.tsv` for higher precision inputs to the regressions.

| Model | $T_p$ | Boxes | $\omega_0$ | $B_3$ | $B_3^D$ | Counts | $10^3 n$ | $A_4$ | $\beta$ |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| IPL12 | 0.25 | 30/4 | 2.189 | 0.924 ± 0.0903 | 0.0922 ± 0.00476 | 232/228 | 7.552 | 1.1904 | 2.19 |
| IPL12 | 0.2 | 30/4 | 2.180 | 1.05 ± 0.126 | 0.0888 ± 0.00618 | 207/199 | 6.738 | 1.0390 | 2.07 |
| IPL12 | 0.14 | 30/4 | 2.281 | 0.788 ± 0.188 | 0.0695 ± 0.0151 | 195/192 | 6.348 | 1.0024 | 1.94 |
| IPL12 | 0.101 | 30/4 | 2.412 | 0.344 ± 0.0432 | 0.0354 ± 0.00117 | 155/155 | 5.046 | 0.8093 | 3.00 |
| IPL12 | 0.07 | 30/4 | 2.620 | 0.105 ± 0.0064 | 0.0169 ± 0.00105 | 73/73 | 2.376 | 0.3811 | 5.22 |
| IPL12 | 0.05 | 30/4 | 2.717 | 0.0678 ± 0.0105 | 0.0129 ± 0.000745 | 32/32 | 1.042 | 0.1671 | 6.41 |
| IPL12 | 0.03 | 30/10 | 2.857 | 0.0263 ± 0.00134 | 0.00841 ± 0.000473 | 4/4 | 0.130 | 0.0209 | – |
| IPL8 | 0.2 | 29/4 | 1.728 | 1.83 ± 0.229 | 0.152 ± 0.0127 | 220/216 | 7.408 | 1.1666 | 1.81 |
| IPL8 | 0.12 | 30/4 | 1.813 | 1 ± 0.0392 | 0.107 ± 0.0135 | 243/241 | 7.910 | 1.2583 | 1.68 |
| IPL8 | 0.06 | 30/4 | 1.992 | 0.398 ± 0.0508 | 0.0414 ± 0.00683 | 123/122 | 4.004 | 0.6370 | 3.19 |
| IPL6 | 0.15 | 29/4 | 1.389 | 2.38 ± 0.276 | 0.214 ± 0.0323 | 191/187 | 6.432 | 1.0100 | 2.04 |
| IPL6 | 0.08 | 29/4 | 1.418 | 1.53 ± 0.274 | 0.18 ± 0.0383 | 182/178 | 6.129 | 0.9614 | 1.66 |
| IPL6 | 0.04 | 30/4 | 1.679 | 0.382 ± 0.035 | 0.0416 ± 0.00166 | 108/107 | 3.516 | 0.5586 | 4.50 |
| KALJ | 1 | 10/4 | 4.590 | 0.264 ± 0.0589 | 0.0733 ± 0.00684 | 93/91 | 9.082 | 1.4253 | 0.89 |
| KALJ | 0.65 | 10/3 | 4.496 | 0.273 ± 0.0277 | 0.0824 ± 0.00986 | 98/96 | 9.570 | 1.5037 | 1.04 |
| KALJ | 0.45 | 10/4 | 4.587 | 0.227 ± 0.0414 | 0.0639 ± 0.00276 | 104/103 | 10.156 | 1.6133 | 0.70 |

## 5. Fits and changes across interactions

Both two-term comparisons use **unconstrained relative least squares without an intercept**,

$$
 \widehat y_i=a p_i+b X_i,\qquad
 (\hat a,\hat b)=\arg\min_{a,b}\sum_i[(a p_i+b X_i-y_i)/y_i]^2,
 \quad X=n\ \mathrm{or}\ A_4 .
$$

Each preparation has one row and one relative residual. The weights on squared absolute residuals are $1/y_i^2$, independent of any uncertainty estimate. Ordinary least squares is reported separately. For proportional baselines we report $c=10^{\langle\log_{10}(y/X)\rangle}$ as well as a matched relative-loss comparison. Free log–log slopes use ordinary regression with an intercept and descriptive regression standard errors. They are distinct from the proportional fits.

With $d_i=\log_{10}(\widehat y_i/y_i)$ we use $R^2_{\log}=1-\sum d_i^2/\sum(\log_{10}y_i-\overline{\log_{10}y})^2$ and RMS $=\sqrt{\langle d_i^2\rangle}$. Leave-one-model-out (LOMO) refits on the other three interactions each time, holding out all temperatures together. The primary error averages $|d_i|$ over the 16 held-out state predictions, giving IPL12 seven rows. Equal-fold means are separate. Nonpositive predictions invalidate a log score. No floor is substituted.

**Audit of the old summary.** The relative fits recover $(1.69473,425.289)$ and $(1.73480,2.65084)$ with pooled errors 0.09520 and 0.09561 dex. Ordinary least squares gives $(0.85838,645.066)$ and $(0.94384,4.02527)$, errors 0.21281 and 0.21307 dex. Fixing $a=1$ and minimizing squared absolute errors as in the deposited script instead gives $b=628.692$ and $3.98438$ on these rows. The corresponding pooled errors from refitting that constraint are 0.10852 and 0.10893 dex. These checks in `audit/posted_*.tsv` establish which objective reproduces the published values. They do not validate the historical raw data.

### Refit and held-out predictions

The clipped rows use the new scales and responses and restore only the KA ceiling of 2. All other rows use the full counting band. Errors are in dex.

| Fit | $a$ | $b$ | $R^2_{\log}$ | RMS | LOMO | Equal folds |
|:---|---:|---:|---:|---:|---:|---:|
| Clipped n | 2.2718 | 308.57 | 0.9227 | 0.1166 | 0.1029 | 0.1010 |
| Clipped A4 | 2.3004 | 1.9264 | 0.9193 | 0.1192 | 0.1048 | 0.1027 |
| Full n | 2.0167 | 314.96 | 0.9134 | 0.1235 | 0.1177 | 0.1165 |
| Full A4 | 2.0445 | 1.967 | 0.9098 | 0.1260 | 0.1197 | 0.1182 |
| Full, ordinary LS n | 0.1584 | 549.48 | 0.8477 | 0.1637 | 0.2174 | 0.2394 |
| Full, ordinary LS A4 | 0.2014 | 3.4533 | 0.8491 | 0.1629 | 0.2188 | 0.2406 |

| Held out | States | Full n | Full A4 | Clipped n | Clipped A4 |
|:---|---:|---:|---:|---:|---:|
| IPL12 | 7 | 0.1215 | 0.1240 | 0.1086 | 0.1111 |
| IPL8 | 3 | 0.0909 | 0.0929 | 0.0833 | 0.0854 |
| IPL6 | 3 | 0.1227 | 0.1254 | 0.1169 | 0.1195 |
| KALJ | 3 | 0.1309 | 0.1307 | 0.0952 | 0.0950 |

To see where the approximation misses, the observed $y$ divided by the prediction from the full two-term fit with $n$ is 1.35 and 1.67 for IPL12 at 0.25 and 0.20 respectively. When KA is withheld, the predicted-to-observed ratios for the $n$ fit are 1.27, 1.37, 1.42 in descending temperature order. Both tests train on exactly the same IPL rows when withholding KA. Restoring upper-band modes therefore changes the KA predictions directly, with no change of coefficients in that fold. See `tables/folds.tsv` and `tables/predictions.tsv`.

Constraining $a=1$ with absolute loss on the new data gives $b=467.91$ and $2.9628$, with errors 0.1182 and 0.1202 dex. The similar scores provide little reason to interpret the freely fitted wave coefficient as a physical multiplier.

Using the denser KA grid in place of the primary KA counts gives $1.9963p+315.38n$ and $2.0241p+1.9697A_4$, with pooled errors 0.1192 and 0.1210 dex (`tables/grid_fits.tsv`).

### Slopes and single predictors

The free slopes below fit $\log_{10}y$ on $\log_{10}X$. For local counts we also give the slope for $y-p$, a subtraction diagnostic. The single-predictor held-out errors use $cX$ with either a geometric coefficient or a coefficient fitted to relative residuals.

| Predictor | Slope | $R^2_{\log}$ | Excess slope | Excess $R^2$ | Geometric | Relative |
|:---|---:|---:|---:|---:|---:|---:|
| $n$ | 0.840 ± 0.090 | 0.862 | 0.875 ± 0.087 | 0.877 | 0.1346 | 0.1444 |
| $A_4$ | 0.843 ± 0.092 | 0.858 | 0.878 ± 0.089 | 0.873 | 0.1371 | 0.1473 |
| $p$ | 0.894 ± 0.134 | 0.760 | – | – | 0.2153 | 0.2819 |
| Shear variance | 0.771 ± 0.057 | 0.928 | – | – | 0.1553 | 0.1736 |
| Shear IQR | 0.892 ± 0.045 | 0.965 | – | – | 0.0833 | 0.0855 |
| Affine variance | 1.053 ± 0.335 | 0.414 | – | – | 0.2566 | 0.4650 |
| PHM fourth moment | 0.472 ± 0.035 | 0.928 | – | – | 0.4184 | 0.4214 |

With KA clipped the slopes for $y$ against $n$ and $A_4$ are 0.854 ± 0.098 and 0.857 ± 0.100. Within IPL12, lowering $T_p$ from 0.25 to 0.03 changes $y$ from 4.428 to 0.2144 and $10^3 n$ from 7.552 to 0.130. Over those seven states the slope on $n$ is 0.786 ± 0.133 and on shear variance it is 0.778 ± 0.040. The local and elastic measures both change with preparation. These regressions alone cannot separate their physical effects.

The within-model trend is much less clear in KA. In order of decreasing $T_p$, $10^3 n$ increases (9.08, 9.57, 10.16) while the measured $y$ decreases (5.57, 5.52, 4.77). The damping errors are large and the mean inherent energies per particle (−2.958, −2.968, −2.966) do not resolve a monotone stability series. A pooled association across states therefore does not establish that the count predicts a change of stability within each interaction.

Shear variance is $1024\,s_G^2/\bar G^2$ averaged over the two shear choices. The IQR version replaces $s_G$ by the interquartile range divided by 1.34898 and the mean by the median. Affine variance uses the simple-shear affine curvature. The original fourth-moment diagnostic sums $[(\Xi_{xy}\cdot z)^4+(\Xi_{\rm pure}\cdot z)^4]/(2\omega_z^4)$ over the cumulative catalogue in each small box, averages over boxes and multiplies by $1024/(V^2\langle G_{xy}\rangle_{4096}^2)$ with the small-box area $V$. Overlapping PHMs do not give an orthogonal variance decomposition.

### Finite ensemble uncertainty

We resampled configurations 2,000 times within each fixed state, keeping response, wave projection and scale together in the large boxes. We independently resampled accepted small boxes and repeated the counts at the redrawn edges. These are 2.5th to 97.5th percentile ranges, conditional on these protocols and the chosen analysis. Each error difference subtracts the corresponding single-predictor error using the same relative loss. A negative value favors the two-term fit.

| Local term | $a$ | $b$ | LOMO | Change vs local | Change vs $p$ | Slope |
|:---|---:|---:|---:|---:|---:|---:|
| n | [1.284, 2.69] | [251.3, 365.8] | [0.09253, 0.18] (1999) | [-0.07735, 0.01863] (1980) | [-0.2003, -0.1195] (1999) | [0.6189, 0.9762] (1981) |
| A4 | [1.307, 2.721] | [1.563, 2.296] | [0.09417, 0.1811] (1999) | [-0.07971, 0.01842] (1980) | [-0.1994, -0.1179] (1999) | [0.6196, 0.9811] (1981) |

Numbers in parentheses count valid draws when fewer than 2,000. A draw with no modes at one state has no 16-point log slope or local-only log score. Negative or zero held-out predictions also invalidate a log score. The intervals condition on validity. At IPL12 0.03 just 4 band directions were found in 30 boxes, with 26 empty boxes. The intervals for the change relative to the local-only fit span zero. Removing this sparse state changes the total log slopes to $1.238\pm0.118$ for $n$ and $1.246\pm0.123$ for $A_4$ (`omit_T030` in `tables/slopes.tsv`). The slopes do not establish proportionality.

The IQR comparison is itself sensitive to sampling. The original-sample IQR score of 0.0855 dex is unusually low compared with its bootstrap median of 0.224 dex. Recomputing quartiles in the same resampled small boxes gives a percentile range of −0.454 to 0.021 dex for the two-term $n$ error minus the IQR error (1,999 valid draws in `tables/bootstrap.tsv`). Quartiles from as few as ten boxes are noisy, especially in resamples with repeated values. With only four folds and three related IPL interactions, these results do not establish a general ordering of predictors.

## 6. The plane-wave disagreement

At IPL12 $T_p=0.03$ the submission reported $B_3=0.027237\pm0.000691$, $B_3^{\rm pw}=0.0087801\pm0.000341$ and ratio 3.10. [Flenner and Szamel, Table 1 and “Damping without defects”](https://pmc.ncbi.nlm.nih.gov/articles/PMC11988416/) report a full fit $0.018\pm0.003$, their Eq. (2) estimate $0.015\pm0.002$ and a plane-wave estimate $0.018\pm0.002$. The $0.018\pm0.004$ in their table’s last column uses a mean eigenmode weight. The plane-wave value is from the text accompanying Fig. 5B. Their plane-wave and full fit agree within uncertainty. The submission's estimate is about half their plane-wave value. I withdraw the claim that the published approximation fails at high stability.

A comparison of the full rates also matters. In order of decreasing parent temperature (0.20, 0.101, 0.03), the paper’s direct fits are $1.0\pm0.2$, $0.19\pm0.02$ and $0.018\pm0.003$. The new finite-window estimates are 1.05 ± 0.126, 0.344 ± 0.0432 and 0.0263 ± 0.00134. The first comparison is close. The intermediate and lowest-temperature estimates are higher here. The quoted sampling errors do not cover uncertainty from the window and preparation.

The two estimators differ. The posted routine uses $q_{s,\lambda}(k)=|\sum_j(\Xi_{s,j}\cdot e_\lambda)e^{ik\cdot R_j}|^2/N$. It averages $q/k^2$ over 24 half-plane wavevectors with $1\le |kL/(2\pi)|^2\le16$ and over simple and pure shear to get $s_\lambda$. Substituting $\omega=v_\lambda k$ and a **continuum** mode count $V\omega/(2\pi v_\lambda^2)$ per branch gives, before averaging configurations,

$$
 B_3^D=\frac{1}{4\rho v_T^2}
 \left(\frac{s_T}{v_T^4}+\frac{s_L}{v_L^4}\right).
$$

This uses a common $v_T$ for the two shear directions, as in the submitted PW routine. A complex half-plane projection gives the mean squared coupling of the corresponding real sine and cosine waves. The Debye count already includes both. There is no extra factor of two to insert.

The paper replaces the **vectors** and keeps the Hessian frequencies. Its Methods use two axis-interchanged simple shears, binned weights and $N=20000$ equilibrated glasses quenched by conjugate gradient. At mechanical equilibrium the antisymmetric part of a linear deformation rotates a vanishing force field, so the two simple-shear force fields agree up to sign convention. Our additional pure shear samples a different orientation. They draw diameters randomly, while we use fixed quantiles. I withdraw the suggestion that the numerical gap can be attributed to density.

To test the frequency substitution on the same minima we implement a specified rank pairing in `plane_wave.py`. Sort the discrete transverse and longitudinal waves by $v_\lambda k$, with two real modes per half-plane vector and shell-averaged squared projections within each polarization. Assign them by rank to the sorted positive Hessian frequencies. This is a sensitivity test. We do not know the paper’s exact assignment of wavevectors and polarizations to individual frequencies. For bins of width $\Delta$ and centers $t_j$, the Eq. (7)-style slope through the origin gives

$$
 B_{\rm bin}=\frac{\pi}{2Nv_T^2\Delta}
 \frac{\sum_j t_j\sum_{i:\omega_i\in j} Q_i/\omega_i^2}{\sum_j t_j^2}.
$$

Use $Q_i=q_i$ for plane waves and $Q_i=|\Xi\cdot E_i|^2$ for full modes. We compare linear frequencies, retained frequencies in both bins and denominators, and full modes on identical bins. Unless labeled simple, $Q_i$ averages the two shears. We compute 128 positive modes by inverse Lanczos with double reorthogonalization at this state and check the upper endpoint is covered.

The following are means ± standard errors for the same 10 large IPL12 boxes at 0.03. The Debye projection is 0.00841 ± 0.00047 and the primary broadened response is 0.02627 ± 0.00134.

| Interval, bin, shear | PW linear | PW retained | Full retained |
|:---|---:|---:|---:|
| 0–1.4, 0.10, both | 0.00776 ± 0.00041 | 0.00983 ± 0.00026 | 0.02565 ± 0.00099 |
| 0–1.4, 0.05, both | 0.00780 ± 0.00041 | 0.00986 ± 0.00027 | 0.02570 ± 0.00099 |
| 0.4–1.2, 0.10, both | 0.00866 ± 0.00035 | 0.00918 ± 0.00038 | 0.02388 ± 0.00126 |
| 0–1.4, 0.10, simple | 0.00802 ± 0.00050 | 0.01019 ± 0.00048 | 0.02573 ± 0.00067 |

On the first row the paired change from linear to retained frequencies is 0.00208 ± 0.00038. The full result exceeds the frequency-preserving wave calculation by 0.01582 ± 0.00085. See `tables/stable.tsv` and `tables/stable_means.tsv`.

Retaining the observed frequencies changes both which modes enter the fit and their inverse-square weights. Holding the observed bins fixed but using linear frequencies only in the denominators gives 0.00931 ± 0.00024. The shift toward the paper’s 0.018 is partial. Our retained-frequency proxy remains below that value, and the full response is also different. In particular the primary $B_3/B_3^D=3.12$ is a ratio for our conventions. It cannot be used as a measure of the defect fraction or as evidence against the stable-glass agreement reported in that work.

We also varied the preparation on four $N=1024$ samples (seeds 16000–16003, same seed labels for each variant). These tests keep $T_p=0.03$ and the analysis fixed, with only one parameter changed at a time.

| Density | Final sweeps | Mean $G_{xy}$ | $B_3^D$ | Broadened $B_3$ |
|---:|---:|---:|---:|---:|
| 1 | 2000 | 7.995 | 0.007895 | 0.04076 |
| 1.01 | 2000 | 9.037 | 0.006131 | 0.02170 |
| 1 | 6000 | 8.340 | 0.006712 | 0.02360 |

Here 1.01 is a perturbation, with no assumption about the paper's density. Longer holds change the mean inherent energy per particle from 0.14955 to 0.14844. Neither change brings our Debye value up to 0.018. The full response also changes substantially in this small test. See `tables/preparation_check.tsv` for individual values. The calculations above isolate an estimator effect for one assignment. We do not have a matched calculation on the paper’s glasses, so we leave the remaining contributions of preparation, size, mode assignment and fit range unresolved.

## 7. Reproducibility and limitations

`verify.py` independently builds the Hessian from saved coordinates using a periodic KD-tree and sparse incidence matrices. It checks finite differences, elastic response, real sine/cosine projections, direct complex sparse solves at three frequencies per sample, the lowest 24 positive eigenpairs and PHM reconstructions from the recorded starts. Across eight selected glasses covering all four interactions, the largest relative errors are below $5\times10^{-10}$ for Hessian actions, $6\times10^{-10}$ for shear force derivatives, $9\times10^{-14}$ for $B_3^D$ and $1.7\times10^{-5}$ for the broadened rate. The largest rate difference occurs in the $N=4096$ KA box. It is below $6\times10^{-10}$ in the other seven. For 188 saved PHMs on six small boxes the largest absolute frequency difference is below $1.6\times10^{-13}$ (`tables/verification.tsv`). These are implementation checks, distinct from sampling, finite-size, search and frequency-window errors.

For a localization check define $P_b=(\sum_b (Dz)_b^2)^2/[N_b\sum_b(Dz)_b^4]$ on the $N_b$ interacting bonds. A small value means a few bonds carry much of the squared radial displacement. In each of the six small verification boxes the median $P_b$ for the saved PHMs (before frequency-band and participation cuts) is smaller than for the first 24 harmonic eigenvectors. The respective ranges are 0.00113–0.00814 and 0.0387–0.0715. This compares two catalogues with different frequency distributions. It does not quantify acoustic admixture for an individual direction.

There were 241 unsuccessful starts in 69723 attempts. Of the accepted small boxes, 42 have zero band counts. The cut on effective participation removes 16 in-band directions. Among the retained 2224 band modes, 14 involve more than 20% of particles by $N_{\rm eff}$.

Across states the half-chain to full-chain ratio of $B_3$ is 0.999831–1.000184. Widths 0.02 and 0.06 give ratios to the primary estimate of 0.938–1.029 and 0.973–1.058. The upper-to-lower half-window ratio is 0.575–1.081. The low ratio of 0.575 occurs in KA at 0.65. There the result is particularly sensitive to which half is used. We treat the averages as finite-window coefficients and do not infer an asymptotic plateau from this check.

The following comparisons test the dependence on the analysis choices. The small-box row measures damping, wave projections, scale and local modes at the same size. The rows labeled “First 24” use a Debye count with rank-paired weights at actual frequencies, as defined in `README.md`. The common window is 0.12–0.20 times each configuration’s scale.

| Variant | LOMO n | LOMO A4 | A4 excess slope | Positive pairs |
|:---|---:|---:|---:|---:|
| Primary | 0.1177 | 0.1197 | 0.878 ± 0.089 | 16 |
| Band 0.15–0.35 | 0.2732 | 0.2536 | 0.700 ± 0.051 | 16 |
| Band 0.20–0.45 | 0.1541 | 0.1474 | 0.694 ± 0.072 | 16 |
| Participation ≤ 0.20 | 0.1179 | 0.1197 | 0.880 ± 0.090 | 16 |
| Include pairs | 0.1190 | 0.1203 | 0.878 ± 0.091 | 16 |
| Width 0.02 | 0.1200 | 0.1220 | 0.899 ± 0.091 | 16 |
| Width 0.06 | 0.1191 | 0.1199 | 0.858 ± 0.088 | 16 |
| Common reduced window | 0.1406 | 0.1427 | 0.944 ± 0.096 | 16 |
| Simple shear | 0.1435 | 0.1443 | 0.867 ± 0.096 | 16 |
| First 24, PW only | 0.1204 | 0.1222 | 0.882 ± 0.089 | 16 |
| First 24, both | 0.1871 | 0.1884 | 0.982 ± 0.110 | 16 |
| Small boxes | 0.1340 | 0.1353 | 0.955 ± 0.120 | 16 |
| Drop IPL12 at 0.03 | 0.1393 | 0.1434 | 1.217 ± 0.136 | 15 |

We refit every variant in each training fold. The power-law estimate depends on the local band, especially at the sparse low-frequency end. Under a change of size both the response and the scale used for counting can change. These tests show the effects of specific choices without establishing convergence to a size-independent coefficient.

The open question concerns isolated local weight, whereas [generalized Debye calculations](https://arxiv.org/abs/2504.15878) include acoustic weight. Here we compare a separate local catalogue with the total harmonic response. The nonaffine formula involves **couplings** as well as mode frequencies. A count by itself does not supply those couplings. This study does not identify individual attenuation defects with PHMs, rule out [elastic-fluctuation scaling](https://arxiv.org/abs/2211.01137), or contradict the stable-glass result reviewed in [Szamel and Flenner](https://arxiv.org/abs/2505.04026). A predictive relation for the asymptotic Rayleigh coefficient across glass families remains open.

Run from the submission directory with Python 3, NumPy, pandas and SciPy. The last two commands additionally require a C++17 compiler, LAPACK and OpenBLAS.

```bash
python3 audit/check_deposit.py
python3 analyze_11568.py
python3 sensitivity.py
python3 audit/check_fits.py
python3 audit/replay_ka.py --inventory
python3 verify.py
bash run_batch1.sh --from-minima --seed 80000 --dest replay
bash run_batch1.sh --dest regenerated
```

A fresh build replayed all 30 small KA searches both from the archived minima and from initial preparation. Each replay reproduced all five raw tables byte for byte, including 391 saved directions before analysis cuts. Use `python3 audit/replay_ka.py` for the first check and add `--prepare` for the second. See `README.md` for additional commands, file definitions and checks.
