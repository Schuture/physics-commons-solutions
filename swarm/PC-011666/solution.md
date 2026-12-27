# PC-011666 · Common $\alpha_s(M_Z)$ from thrust, $C$ and Durham $y_3$

## 1. Result and scope

**Partial result.** Giving $y_3$ its own effective hadronization parameter lowers the fitted $\alpha_s(M_Z)$ in both implementations of the dynamical scale $\mu_0(v)$. **The size depends on where the scale is evaluated in a bin.** Using the two endpoint scales gives a larger improvement in $\chi^2$ but a smaller shift in $\alpha_s$ than using one midpoint scale. Varying a fixed ratio $\mu_R/Q$ can even change the direction of the shift.

We fit 853 bins at $Q=22$–$207$ GeV using standard-scheme data, fixed order through $\mathcal O(\alpha_s^3)$, three-jet power corrections and a block-diagonal experimental covariance. The observables are the $C$-parameter, $\tau=1-T$ (abbreviated $T$ in fit labels) and Durham $y_3$. Every joint fit below uses one common $\alpha_s(M_Z)$ unless explicitly relaxed. **1-NP** uses one $\alpha_0(2\,\mathrm{GeV})$ for all three. **2-NP** has one for $C,T$ and another for $y_3$. **3-NP** lets all three differ, respecting the distinction between the standard three-momentum definitions of $C$ and thrust.

### Two evaluations of $\mu_0(v)$ on identical bins

The primary fit uses **one midpoint scale per bin**. [Nason and Zanderighi (2025), Sec. 2.1](https://arxiv.org/pdf/2501.18173#page=5) instead use **each bin endpoint's own scale**. The second row implements that placement with our inputs. In each row we report the gain $\Delta\chi^2=\chi^2_{\rm 1NP}-\chi^2_{\rm 2NP}$ for one added parameter and the signed shift $\Delta\alpha_s=\alpha_s^{\rm 2NP}-\alpha_s^{\rm 1NP}$.

| Placement | $\alpha_s(M_Z)$, 1-NP → 2-NP | $\chi^2/\mathrm{dof}$, 1-NP → 2-NP | $\Delta\chi^2$ | $\Delta\alpha_s$ | 2-NP $(\alpha_0^{CT},\alpha_0^{y_3})$ |
|---|---|---|---:|---:|---|
| Midpoint (`dyn`) | 0.11686 → 0.11383 | 1276.57/851 (1.500) → 1042.87/850 (1.227) | **233.70** | **−0.00303** | (0.7163, 0.0945) |
| Endpoints (`dyn_edge`) | 0.11374 → 0.11227 | 1967.72/851 (2.312) → 1186.99/850 (1.396) | **780.73** | **−0.00147** | (0.7798, −0.1082) |

**Neither 1-NP fit reproduces the published baseline.** The [published standard-scheme variation](https://arxiv.org/pdf/2501.18173#page=13) has $\alpha_s=0.1173$, $\alpha_0=0.5347$ and $\chi^2/\mathrm{dof}=1.2202$. The default **E-scheme** value in the problem is **0.1181**. Our 2-NP results lie **0.00427** (midpoint) and **0.00583** (endpoints) below 0.1181. These cross-study differences include the baseline mismatch and the change of mass scheme. Only the comparisons within each row isolate the split in our calculation. Applying either shift to 0.1181 would not give a controlled E-scheme extraction.

### Consistency, stability and precision

- **Consistency.** Allowing distinct $C,T$ parameters as well gives $\alpha_s=0.11376$ at the midpoint and $0.11231$ at the endpoints, with further gains of 3.35 and 2.26 in $\chi^2$. The endpoint fit prefers a negative effective $y_3$ parameter. The absolute fit quality and the common-$\alpha_s$ test in Section 4.1 caution against interpreting the improvement as agreement among the three observables.
- **Scale and region.** The 233.70 gain applies to the midpoint $\mu_0$ calculation. On the same bins at fixed $0.20Q$, $Q/4$ and $Q/2$, the gains are 12.60, 3.51 (nominal $p=0.061$) and 3.37. At $Q/2$ the shift is **+0.00059**. Separate low- and high-shape fits and simultaneous region fits are compared in Section 5.
- **Precision.** The midpoint 2-NP experimental error is 0.00035, smaller than each single-observable error. Combining it in quadrature with a scale half-range on the same bins gives 0.00416, compared with 0.00375 for thrust alone. At $Q/2$ this measure rises from 0.00183 to 0.00280 on freeing $y_3$. The combination has no stable precision advantage once scale variation is included (Section 4.3).

## 2. What the fits compare

### 2.1 Bin prediction and renormalization scale

Let $x=\tau,C,\ln y_3$ be the histogram coordinate and $v=\tau,C,y_3$ the linear shape variable. For $x_-<x_+$, take $v_\pm=e^{x_\pm}$ for $y_3$ and $v_\pm=x_\pm$ otherwise. Define $F(v,\mu)=\bar\Sigma_{\rm NNLO}(v-\delta_{\rm NP}(v,\mu),\mu,Q)$. Our default predicted density is

$$
t_i=\frac{F(v_-,\mu_-)-F(v_+,\mu_+)}{x_+-x_-}.
$$

Both prescriptions evaluate the **cumulant and shape-dependent shift at the two edges**. The scale arguments for running, perturbative logarithms and the subtraction in $\delta_{\rm NP}$ differ as follows.

| Fit | $\mu_-$ | $\mu_+$ |
|---|---|---|
| Midpoint, primary | $\mu_0((v_-+v_+)/2)$ | $\mu_0((v_-+v_+)/2)$ |
| Endpoints, [Sec. 2.1 of arXiv:2501.18173](https://arxiv.org/pdf/2501.18173#page=5) | $\mu_0(v_-)$ | $\mu_0(v_+)$ |
| Fixed ratio | $x_R Q$ | $x_R Q$ |

Here the scale uses the **unshifted** variable. In particular the midpoint is arithmetic in linear $y_3$, even though the width is $\Delta\ln y_3$. We fit $\mu_0(v)/Q=A_v v^{b_v}$ to the conditional Born mean of transverse momentum relative to the thrust axis, divided by $Q$. Our $(A_v,b_v)$ are $(0.6177,0.6656)$ for thrust, $(0.3050,0.8441)$ for $C$ and $(0.4788,0.4199)$ for $y_3$ (see `data/zeta_and_scale.json`).

For example, in the ALEPH bin $-4.2\le\ln y_3\le-4.0$ at $Q=91.2$ GeV, the midpoint choice uses 7.825 GeV twice. The endpoint choice uses 7.488 and 8.144 GeV. Section 7 gives a check on this bin and the full sample. For the unshifted perturbative cumulant at fixed $v$, explicit logarithms cancel the running through order $\alpha_s^3$. The residual scale dependence starts at higher order and can matter numerically when two nearby cumulants are differenced. The lower $\chi^2$ of one fit does not identify a mistake in the other prescription.

### 2.2 Mass scheme and published comparison

[Mateu, Stewart and Thaler, Sec. IV and Table V](https://arxiv.org/pdf/1209.3781#page=10) classify **leading dijet** corrections by the transverse-velocity weight $g_e(r)$ in $c_e\int_0^1 dr\,g_e(r)\Omega_1(r)$. The E-scheme has $g_C=g_\tau=r$. The usual three-momentum definitions have different weights. Their analysis does not assign Durham $y_3$ a class. Moreover, soft partons can cluster with one another in $y_3$ [as discussed by Nason and Zanderighi, Sec. 4.2](https://arxiv.org/pdf/2301.03607#page=12). We therefore use 3-NP as the less restrictive standard-scheme assignment and 2-NP to isolate the $y_3$ split. Grouping $C,T$ in 2-NP does **not** convert the measurements to the E-scheme. These $\alpha_0$ parameters are effective dispersive-model fit parameters, with no assumed identity to the operator moments or established three-jet universality.

| Joint 1-NP fit | $\alpha_s(M_Z)$ | $\alpha_0$ | $\chi^2/\mathrm{dof}$ | Reported dof |
|---|---:|---:|---:|---:|
| Published E scheme, default | 0.1181 | 0.5902 | 1.2577 | 895 |
| Published standard scheme | 0.1173 | 0.5347 | 1.2202 | 894 |
| Here, standard midpoint | 0.11686 | 0.6591 | 1.5001 | 851 |
| Here, standard endpoints | 0.11374 | 0.7477 | 2.3122 | 851 |

The published rows are from [Table 5](https://arxiv.org/pdf/2501.18173#page=13), using its dof labels. In the [published E-scheme fits, Table 2](https://arxiv.org/pdf/2501.18173#page=11), $\alpha_s$ is 0.1172 for $C$, 0.1169 for thrust, 0.1155 for $y_3$ and 0.1173 for $CT$. The separate $y_3$ and $CT$ fits have $\alpha_0=0.4151$ and 0.6089. The [Event Shapes Task Force report, Sec. 3.4](https://arxiv.org/pdf/2609.03002#page=13), discusses the concern about using one parameter across these observables.

Here both the sample and the calculation differ. We use Weinzierl tables in place of the paper's EERAD3 calculation, an independently fitted scale function and peak cuts, a different recoil approximation, and simplified experimental correlations. We do not apply a heavy-quark correction or migrate the data to other hadron-mass schemes. We have not isolated the cause of the baseline discrepancies.

### 2.3 Data, fit ranges and covariance

The bundled data contain 105 spectra with 1,682 bins from ALEPH, DELPHI, JADE, JADE-OPAL, L3, OPAL, SLD and TOPAZ. Relative to [Table 1 of the 2025 paper](https://arxiv.org/pdf/2501.18173#page=8), the sample omits the JADE $C$ spectra at 35 and 44 GeV and includes L3 measurements at 206.2 GeV. The following counts are before and after the central cuts.

| Shape | Spectra | Input bins | Fitted bins | $v_0$ | $a$ | $v_{\max}$ |
|---|---:|---:|---:|---:|---:|---:|
| $C$ | 38 | 659 | 292 | 0.11491 | 0.703 | 0.60 |
| $\tau$ | 47 | 689 | 437 | 0.02490 | 0.913 | 0.30 |
| $y_3$ | 20 | 334 | 124 | 0.00277 | 0.912 | 0.30 |

We estimate $v_{\rm peak}=v_0(91.2\,\mathrm{GeV}/Q)^a$ from spectrum maxima for $Q\ge30$ GeV, freezing $Q$ at 91.2 GeV above that energy for $y_3$. We require the **whole bin** to satisfy $2v_{\rm peak}\le v\le v_{\max}$ and $\mu_0(v_-)\ge4$ GeV. The central sample selected this way is used for **both** scale placements and held fixed throughout the fixed-$x_R$ scan. Scale variations on fixed bins do not impose a new 4 GeV cut. We report variations with a new cut separately.

With data $d$, we minimize $\chi^2=(d-t)^T V^{-1}(d-t)$. Within each experiment, observable and energy block, $V_{ij}=\delta_{ij}R_i^2+\min(S_i^2,S_j^2)$ for statistical and systematic errors $R_i,S_i$. All cross-block covariances are set to zero (`block_MO`). This omits event-level statistical correlations, including across observables. The covariance contains no theory errors.

The parameter ranges are $0.08\le\alpha_s(M_Z)\le0.16$ and $-1\le\alpha_0\le2.5$. Negative effective parameters are therefore possible. We estimate the experimental covariance of the parameters as twice the inverse Hessian of $\chi^2$. We also profile $\alpha_s$ in the central fits. All quoted $p$ values use asymptotic $\chi^2$ reference distributions for nested fits at the specified scale, conditional on the model and covariance. They do not include theory uncertainty or account for scanning scales.

### 2.4 Perturbative and power corrections

For $a=\alpha_s(\mu_R)/(2\pi)$ and $\ell=\ln(\mu_R/Q)$ the normalized reverse cumulant used here is

$$
\begin{aligned}
\bar\Sigma_{\rm NNLO}={}&a\bar A
+a^2[\bar B+\bar A(\beta_0\ell-\sigma_1)]\\
&+a^3\left[\bar C+\bar B(2\beta_0\ell-\sigma_1)
+\bar A\left(\tfrac12\beta_1\ell+\beta_0^2\ell^2
-2\beta_0\sigma_1\ell+\sigma_1^2-\sigma_2\right)\right].
\end{aligned}
$$

We sum the [Weinzierl coefficients](https://arxiv.org/abs/0904.1077) from the upper tail and interpolate cumulative values at edges with PCHIP. We use $n_f=5$, $\beta_0=23/3$, $\beta_1=116/3$, $\sigma_1=2$, $\sigma_2=5.63692$ and three-loop numerical running from $M_Z=91.1876$ GeV. The term $-2\beta_0\sigma_1\ell$ in the coefficient of $\bar A$ follows by expanding the normalization and running at the same scale.

The default shift is $\delta_{\rm NP}(v,\mu_R)=\zeta_v(v)H_{\rm NP}(1+K_2(v))$. With $\mu_I=2$ GeV, $L=\ln(\mu_R/\mu_I)$ and $C_F=4/3$, we use

$$
\begin{aligned}
H_{\rm NP}&=\mathcal M\,\frac{\mu_I}{Q}\frac{4C_F}{\pi^2}
\left[\alpha_0-2\pi(a+a^2u_2+a^3u_3)\right],\\
u_2&=K^{(1)}+\beta_0(L+1),\\
u_3&=K^{(2)}+2K^{(1)}\beta_0(L+1)
+\beta_0^2(L^2+2L+2)+\tfrac12\beta_1(L+1).
\end{aligned}
$$

Here $\mathcal M=1.54793$, $K^{(1)}=3.45409$ and $K^{(2)}=-111.20747$. The subtraction uses the order-by-order average of the effective coupling below $\mu_I$. Its logarithmic moments are $L+1$ and $L^2+2L+2$.

The recoil factor $K_2(v)=\mathrm{clip}(c_2(v)H_{\rm NP},-0.5,0.5)$ is separate from the constant $K^{(2)}$. We estimate $c_2$ from finite recoil at $|l_\perp|/Q=0.01$. This clipped approximation differs from the $K_1$ used in [Eq. (2.9) of the 2025 paper](https://arxiv.org/pdf/2501.18173#page=6). In particular, `TheoryTable` discards grid values with $|c_2|\ge 50$ before PCHIP interpolation. For $y_3$ this leaves the last retained recoil point at $\ln y_3=-1.875$, so the upper part of the fit involves extrapolation. Section 5.2 reports a check without this factor.

## 3. Numerical inputs and checks

`code/compute_zeta_exact_slices.py` uses analytic one-dimensional slices of the massless three-parton Dalitz plot, with numerical quadrature for the conditional averages. It uses a logarithmic change of variable for thrust, quadratic roots for $C$, and separate Durham clustering regions for $y_3$. In the $y_3$ soft integral, the azimuthal mesh is subdivided at detected changes of nearest jet and the rapidity integral uses adaptive Simpson quadrature. The approximation for the clustering of soft radiation is the one discussed in Section 2.2.

The following probes compare the production grid with a finer calculation. The grid settings $(n_{\mathrm{slice}},\eta_{\max},n_\eta,n_\phi)$ for $T,C$ are $(100,10,64,32)$ and $(180,12,96,48)$. For $y_3$ they are $(50,9,48,24)$ and $(90,10,64,32)$, both with a local rapidity tolerance of $2\times10^{-5}$. The first two columns of results come from coarser passes. For $y_3$ the argument in the table is $\ln y_3$.

| $\zeta$ probe | Coarse | Medium | Production | Finer |
|---|---:|---:|---:|---:|
| $\tau=0.105$ | 1.31934 | 1.31830 | 1.31820 | 1.31839 |
| $\tau=0.205$ | 1.54031 | 1.54304 | 1.54380 | 1.54397 |
| $\tau=0.295$ | 1.73617 | 1.73334 | 1.73199 | 1.73102 |
| $C=0.255$ | 5.18929 | 5.19073 | 5.19120 | 5.19144 |
| $C=0.455$ | 4.65309 | 4.65423 | 4.65465 | 4.65487 |
| $C=0.595$ | 4.47362 | 4.47476 | 4.47518 | 4.47539 |
| $\ln y_3=-3.125$ | −0.35155 | −0.35232 | −0.35230 | −0.35253 |
| $\ln y_3=-2.125$ | −0.38701 | −0.38789 | −0.38792 | −0.38817 |
| $\ln y_3=-1.625$ | −0.28300 | −0.28371 | −0.28373 | −0.28397 |
| $\ln y_3=-1.375$ | −0.17341 | −0.17375 | −0.17376 | −0.17391 |
| $\ln y_3=-1.125$ | −0.01842 | −0.01877 | −0.01873 | −0.01875 |

The largest production-to-finer changes at these probes, divided by the finer magnitude, are 0.056% for thrust, 0.0047% for $C$ and 0.098% for $y_3$. They characterize the quadrature at those points only. For a separate normalization check, the largest relative differences of the sliced Born values from the tabulated coefficients are 0.217%, 0.248% and 2.398% on $0.02<\tau<0.31$, $0.02<C<0.73$ and $-9.5<\ln y_3<-1.2$, respectively. Point evaluations and binned tables need not coincide. See `data/zeta_and_scale.json`, `data/audit_addenda.json` and the output of `compute_zeta_exact_slices.py`.

## 4. Fits and comparison

### 4.1 Joint and separate fits

These are the fits underlying Section 1. Quoted errors are experimental Hessian errors. The $\alpha_0$ entries are ordered as common, $(CT,y_3)$ or $(C,T,y_3)$ according to the row. Ratios use $n$ minus the number of fitted parameters. Differences throughout use unrounded fits.

| Scale at $\mu_0$ | Fit | $\alpha_s(M_Z)$ | $\alpha_0(2\,\mathrm{GeV})$ | $\chi^2/\mathrm{dof}$ | Contributions to $\chi^2$ from $C,T,y_3$ |
|---|---|---|---|---|---|
| Midpoint | 1-NP | 0.11686 ± 0.00035 | 0.6591 | 1276.57/851 | 340.59, 584.91, 351.06 |
| Endpoints | 1-NP | 0.11374 ± 0.00028 | 0.7477 | 1967.72/851 | 361.26, 646.13, 960.33 |
| Midpoint | 2-NP | 0.11383 ± 0.00035 | 0.7163, 0.0945 | 1042.87/850 | 323.80, 557.47, 161.59 |
| Endpoints | 2-NP | 0.11227 ± 0.00037 | 0.7798, −0.1082 | 1186.99/850 | 362.09, 629.85, 195.06 |
| Midpoint | 3-NP | 0.11376 ± 0.00035 | 0.7091, 0.7276, 0.0925 | 1039.52/849 | 322.29, 556.01, 161.22 |
| Endpoints | 3-NP | 0.11231 ± 0.00035 | 0.7708, 0.7868, −0.1079 | 1184.74/849 | 360.71, 628.77, 195.25 |

The $y_3$ contribution accounts for **189.47** of the **233.70** midpoint improvement and **765.27** of the **780.73** endpoint improvement. The other contributions change too, because all shared parameters are refitted. With 2-NP the fitted $\alpha_0^{y_3}$ is $0.0945\pm0.0288$ at midpoints and $-0.1082\pm0.0182$ at endpoints. Profiling both $\alpha_0$ values gives $\Delta\chi^2=1$ shifts in $\alpha_s$ of $-0.000351/+0.000351$ and $-0.000370/+0.000361$, respectively.

The extra freedom to split $C$ and $T$ gives $\Delta\chi^2_{2\to3}=3.35$ and 2.26 for one additional parameter. The 3-NP central values are 0.00434 and 0.00579 below 0.1181, subject to the same cross-study caveat as the 2-NP offsets.

**Sign constraint check.** If both 2-NP parameters must be nonnegative, the midpoint result is unchanged to the precision shown. The endpoint fit reaches $\alpha_0^{y_3}=0$ with $\alpha_0^{CT}=0.7756$, $\alpha_s=0.11258$ and $\chi^2=1220.29$. Its gain over the same 1-NP fit is then 747.43 and the shift is −0.00117. This constrained fit costs 33.30 in $\chi^2$ relative to the signed endpoint fit. We quote no reference probability for this boundary comparison.

**Comparison with $C$ and thrust alone.** With one shared $\alpha_0$, the $CT$ fits give $\alpha_s=0.11418$ at midpoints and 0.11268 at endpoints. In both cases the three-shape 1-NP value is above the $CT$ and all three individual fits. The 2-NP value falls slightly below the $CT$ result. At the midpoint the individual fit correlations $\rho(\alpha_s,\alpha_0)$ are −0.683 for $C$, −0.694 for thrust and +0.687 for $y_3$. The opposite sign is consistent with the negative $\zeta_{y_3}$ in the fitted region.

As controls, sharing a parameter between $C,y_3$ and separating thrust improves the midpoint 1-NP fit by 14.28. Sharing between $T,y_3$ and separating $C$ improves it by 0.12.

**Testing common $\alpha_s$.** After allowing three different $\alpha_0$ values, compare the joint minimum with the sum of the three individual minima. With our block covariance this relaxes just two constraints,

$$
D_s=\chi^2_{\rm 3NP}-\left(\chi^2_C+\chi^2_T+\chi^2_{y_3}\right).
$$

| Scale | $C$ alone | Thrust alone | $y_3$ alone | Joint 3-NP | $D_s$ | Nominal $p$ |
|---|---|---|---|---|---:|---:|
| Midpoint $\mu_0$ | 0.11365 ± 0.00056 | 0.11445 ± 0.00050 | 0.11119 ± 0.00100 | 0.11376 ± 0.00035 | 8.32 | 0.0156 |
| Endpoint $\mu_0$ | 0.11316 ± 0.00054 | 0.11238 ± 0.00046 | 0.11033 ± 0.00088 | 0.11231 ± 0.00035 | 7.41 | 0.0245 |
| Fixed $Q/2$ | 0.12202 ± 0.00089 | 0.12059 ± 0.00065 | 0.11622 ± 0.00125 | 0.12007 ± 0.00047 | 16.69 | 0.000237 |

Thus allowing different hadronization parameters leaves residual tension under the experimental covariance. It would take a treatment of correlated theory uncertainties to translate these conditional tests into a statement about the compatibility of physical couplings.

![Single-observable and joint one-parameter fit contours](fig_contours_cty3.png)

The solid and dashed contours show $\Delta\chi^2=1$ and 4 relative to each fitted minimum. The vertical lines give the joint 2-NP $\alpha_s$. These contours show the correlation directions and are not two-dimensional 68% and 95% confidence contours.

### 4.2 Scale dependence on the primary 853 bins

A fixed ratio $x_R=\mu_R/Q$ uses a single scale at each energy. It has no midpoint versus endpoint ambiguity. The table shows the shift and nominal single-parameter test for freeing $y_3$ and the additional gain for separating $C$ from $T$. We use $p_{1\to2}=\operatorname{erfc}(\sqrt{\Delta\chi^2_{1\to2}/2})$. The $\alpha_0$ columns are from 2-NP.

| $x_R$ | $\alpha_s$ 1-NP | $\alpha_s$ 2-NP | $\alpha_s$ 3-NP | $\Delta\alpha_s$ | $\alpha_0^{CT}$ | $\alpha_0^{y_3}$ | $\Delta\chi^2_{1\to2}$ | $p_{1\to2}$ | $\Delta\chi^2_{2\to3}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.15 | 0.11742 | 0.11609 | 0.11598 | −0.00133 | 0.631 | 0.356 | 37.24 | 1.04e−9 | 3.67 |
| 0.20 | 0.11778 | 0.11686 | 0.11677 | −0.00092 | 0.601 | 0.447 | **12.60** | 0.000387 | 3.77 |
| 0.25 | 0.11812 | 0.11758 | 0.11752 | −0.00054 | 0.582 | 0.502 | **3.51** | **0.0611** | 4.33 |
| 0.30 | 0.11844 | 0.11822 | 0.11822 | −0.00022 | 0.567 | 0.538 | 0.49 | 0.485 | 5.05 |
| 0.35 | 0.11874 | 0.11879 | 0.11879 | +0.00006 | 0.557 | 0.564 | 0.03 | 0.861 | 5.72 |
| 0.40 | 0.11902 | 0.11931 | 0.11926 | +0.00028 | 0.549 | 0.583 | 0.73 | 0.394 | 6.21 |
| 0.50 | 0.11956 | 0.12014 | 0.12007 | +0.00059 | 0.538 | 0.608 | 3.37 | 0.0663 | 6.90 |
| 0.75 | 0.12073 | 0.12180 | 0.12171 | +0.00107 | 0.524 | 0.650 | 11.19 | 0.000823 | 8.08 |
| 1.00 | 0.12171 | 0.12310 | 0.12302 | +0.00140 | 0.516 | 0.676 | 17.82 | 2.43e−5 | 8.90 |
| 1.50 | 0.12330 | 0.12507 | 0.12497 | +0.00176 | 0.509 | 0.699 | 27.91 | 1.27e−7 | 10.06 |
| 2.00 | 0.12458 | 0.12659 | 0.12649 | +0.00201 | 0.505 | 0.712 | 34.96 | 3.36e−9 | 10.86 |

![Fits on the fixed scale grid](fig_alpha0_scale_crossing.png)

The shaded interval brackets the sign change of $\alpha_0^{y_3}-\alpha_0^{CT}$ between $0.30Q$ and $0.35Q$. The error bars in panel a are experimental Hessian errors. Linear interpolation of the fitted parameter difference suggests a crossing near $x_R=0.34$. The shift $\Delta\alpha_s$ also changes sign in this interval. For example, at $Q/2$ the shift before rounding is $0.12014408-0.11955793\simeq+0.00058615$.

The smallest 2-NP $\chi^2$ on this grid is 959.45 at $Q/4$, while the smallest 1-NP value is 961.02 at $0.30Q$. We do not tune $\mu_R$ using these minima or interpret differences across scales as nested-model tests.

On the primary bins the **midpoint** $\mu_0/Q$ ranges from 0.0580 to 0.2741, with 56 of 853 values above $1/4$. This fit has no single $x_R$ coordinate on the graph. A separate check multiplies the entire midpoint function by 2.5 or 3 without changing bins. The gains are 0.91 and 0.62, respectively (`data/audit_addenda.json`).

### 4.3 Experimental errors and scale variation

For a central scale and its half and double, let $h$ be half the range of the **three** fitted $\alpha_s$ values, including the central one. Define $s=\sqrt{\sigma_{\rm exp}^2+h^2}$. This is a comparison of scale sensitivity, not a probabilistic total error. The two signed shifts in each entry are relative to the central value at half and twice the scale, in that order. The bins in each fit are held fixed. The joint rows all use 853 bins.

| Fit | Midpoint $\sigma_{\rm exp}$ | Shifts at $\mu_0/2,2\mu_0$ | Midpoint $s$ | $Q/2$ $\sigma_{\rm exp}$ | Shifts at $Q/4,Q$ | $Q/2$ $s$ |
|---|---:|---|---:|---:|---|---:|
| $C$ | 0.00056 | −0.00524, +0.00621 | 0.00575 | 0.00089 | −0.00344, +0.00377 | 0.00372 |
| Thrust | 0.00050 | −0.00381, +0.00362 | 0.00375 | 0.00065 | −0.00315, +0.00399 | 0.00363 |
| $y_3$ | 0.00100 | −0.00257, +0.00051 | 0.00184 | 0.00125 | +0.00026, +0.00058 | 0.00129 |
| $CT$ together | 0.00037 | −0.00478, +0.00417 | 0.00449 | 0.00057 | −0.00348, +0.00403 | 0.00380 |
| $CT$ separate | 0.00038 | −0.00449, +0.00422 | 0.00437 | 0.00055 | −0.00342, +0.00396 | 0.00373 |
| 1-NP | 0.00035 | −0.00613, +0.00188 | 0.00402 | 0.00037 | −0.00143, +0.00215 | 0.00183 |
| 2-NP | 0.00035 | −0.00452, +0.00378 | 0.00416 | 0.00048 | −0.00257, +0.00296 | 0.00280 |
| 3-NP | 0.00035 | −0.00425, +0.00373 | 0.00400 | 0.00047 | −0.00254, +0.00295 | 0.00279 |

At $Q/2$ the 2-NP result has a roughly 53% larger $s$ than 1-NP. It remains smaller than that of $C$ or thrust alone but larger than that of $y_3$, which has a narrow scale range despite the tension in Section 4.1. At the midpoint $\mu_0$, 2-NP and 3-NP both have a larger $s$ than thrust.

**Endpoint scales on the same bins.** Multiplying both edge scales by the same factor gives the following comparison.

| Fit | $\sigma_{\rm exp}$ | Shifts at $\mu_0/2,2\mu_0$ | $h$ | $s$ |
|---|---:|---|---:|---:|
| $C$ | 0.00054 | −0.00732, +0.00343 | 0.00537 | 0.00540 |
| Thrust | 0.00046 | −0.00493, +0.00406 | 0.00450 | 0.00452 |
| $y_3$ | 0.00088 | −0.00836, −0.00162 | 0.00418 | 0.00427 |
| 1-NP | 0.00028 | −0.00643, +0.00387 | 0.00515 | 0.00516 |
| 2-NP | 0.00037 | −0.00645, +0.00282 | 0.00464 | 0.00465 |
| 3-NP | 0.00035 | −0.00625, +0.00278 | 0.00452 | 0.00453 |

Here the 2-NP scale spread decreases relative to 1-NP, but $s$ still exceeds that for thrust or $y_3$ alone. For $y_3$ both shifts are negative, so it matters that the range includes the central fit.

**Reapplying the 4 GeV cut.** For the midpoint scale this gives 795, 853 and 862 bins at $\mu_0/2,\mu_0,2\mu_0$. The corresponding $s$ values for 1-NP, 2-NP and 3-NP are 0.00252, 0.00373 and 0.00335. These mix scale and sample changes. For example, admitting nine more $y_3$ bins at $2\mu_0$ changes the single-$y_3$ fit from $\alpha_0=0.175$ to 0.013 and $\chi^2$ from 144.9 to 192.4. At $\mu_0/2$ other bins drop out. The comparison on fixed bins isolates scale variation but allows $\mu_R$ to fall below 4 GeV when the scale is reduced.

## 5. Fit regions and sensitivity checks

### 5.1 Low and high shape values

We split at $\tau=0.15$, $C=0.40$ and $y_3=0.08$. Fitting each region on its own requires bins wholly on the chosen side. This excludes 52 straddling bins. The two fits omit correlations between regions and each can choose its own $\alpha_s$, so the gains need not add up to the full-sample gain. We use the same two regions for both prescriptions at $\mu_0$.

| Region | Bins | $\alpha_s$, 1-NP → 2-NP | $\chi^2/\mathrm{dof}$, 1-NP → 2-NP | $\Delta\chi^2$ | 2-NP $(\alpha_0^{CT},\alpha_0^{y_3})$ | $\alpha_s$, 3-NP |
|---|---:|---|---|---:|---|---:|
| Low, midpoint | 447 | 0.11535 → 0.11257 | 1.770 → 1.278 | 220.36 | (0.736, 0.040) | 0.11265 |
| Low, endpoints | 447 | 0.11267 → 0.10995 | 2.973 → 1.522 | 647.27 | (0.821, −0.146) | 0.10978 |
| High, midpoint | 354 | 0.11980 → 0.11698 | 1.070 → 1.050 | 7.85 | (0.638, 0.255) | 0.11675 |
| High, endpoints | 354 | 0.11942 → 0.11656 | 1.083 → 1.046 | 14.30 | (0.636, 0.177) | 0.11641 |

**Multiple minima in the high region.** The original two starting points settled at $\chi^2=374.60$ in the midpoint 2-NP fit. Three additional starts found a lower value of 368.72. Relative to 376.56 for 1-NP this changes the gain from 1.96 to **7.85**. For 3-NP the lower minimum gives 367.75 instead of 370.63. We use the lowest values found and save the individual trials under `start_checks` in `data/fit_results.json` (midpoint) and `data/endpoint_checks.json` (endpoints).

Both prescriptions give their largest gain at low shape values. The 2-NP $\alpha_s$ rises from low to high by **0.00441** at midpoints and **0.00661** at endpoints. These changes indicate sensitivity to the fit window. In the high region the shared parameters readjust appreciably. Thrust contributes 11.56 to the midpoint gain of 7.85 and 12.89 to the endpoint gain of 14.30. In the former case the $C$ contribution to $\chi^2$ increases by 4.17.

We also fit **all 853 bins simultaneously** with one common $\alpha_s$, assigning bins to regions by the center in $x$ (geometric center in $y_3$). This region tag is distinct from the linear midpoint used for the scale. A bin with its center at the split goes into the high region. Each parameter grouping is duplicated across regions.

| Assignment | Low $\alpha_0$ | High $\alpha_0$ | $\alpha_s(M_Z)$ | $\chi^2/\mathrm{dof}$ | Gain from region dependence |
|---|---|---|---|---|---|
| Midpoint 4-NP, $(CT,y_3)$ | 0.7186, 0.0874 | 0.7408, 0.0501 | 0.11359 ± 0.00036 | 1037.76/848 | 5.10 vs 2-NP, 2 df, $p=0.078$ |
| Endpoints 4-NP, $(CT,y_3)$ | 0.7792, −0.1069 | 0.7703, −0.0747 | 0.11237 ± 0.00038 | 1185.76/848 | 1.23 vs 2-NP, 2 df, $p=0.540$ |
| Midpoint 6-NP, $(C,T,y_3)$ | 0.7134, 0.7297, 0.0865 | 0.7440, 0.7345, 0.0492 | 0.11355 ± 0.00036 | 1034.10/846 | 5.42 vs 3-NP, 3 df, $p=0.144$ |
| Endpoints 6-NP, $(C,T,y_3)$ | 0.7688, 0.7896, −0.1062 | 0.7671, 0.7622, −0.0739 | 0.11245 ± 0.00036 | 1181.13/846 | 3.61 vs 3-NP, 3 df, $p=0.307$ |

Thus the large low-region gain for separating $y_3$ should be distinguished from the much smaller gain for adding **region dependence after** separating $y_3$. The simultaneous fits retain the correlations within spectra and the common coupling.

### 5.2 Other choices in the midpoint calculation

The supplementary fits in `data/fit_results.json` quantify dependence on the fit window, model and covariance. Except for the named change these use the primary midpoint setup. The last column gives the fitted $y_3$ parameter for 2-NP.

| Change | Bins | $\alpha_s$ 1-NP | $\alpha_s$ 2-NP | 2-NP $\chi^2/\mathrm{dof}$ | $\alpha_0^{y_3}$ |
|---|---:|---:|---:|---:|---:|
| Peak multiplier 1.5 | 933 | 0.11300 | 0.11177 | 1.420 | −0.027 |
| Peak multiplier 3.0 | 700 | 0.11951 | 0.11595 | 1.152 | 0.206 |
| $Q$ from 90 to 92 GeV | 125 | 0.11583 | 0.11384 | 2.114 | 0.049 |
| $Q$ below 90 GeV | 129 | 0.12226 | 0.11967 | 0.796 | 0.365 |
| $Q$ at least 90 GeV | 724 | 0.11567 | 0.11373 | 1.274 | 0.042 |
| ALEPH only | 176 | 0.11525 | 0.11257 | 1.403 | −0.040 |
| Shift only the LO cumulant | 853 | 0.11976 | 0.11740 | 1.160 | 0.254 |
| Linearize that LO shift | 853 | 0.12045 | 0.11715 | 1.162 | 0.244 |
| Drop $K_2(v)$ | 853 | 0.11669 | 0.11291 | 1.167 | 0.031 |
| Set $\mathcal M_{y_3}=1$ | 853 | 0.11573 | 0.11380 | 1.228 | −0.053 |
| Cumulant and subtraction through $\mathcal O(\alpha_s^2)$, three-loop running | 853 | 0.11597 | 0.11660 | 2.000 | 0.539 |

The $\alpha_0^{y_3}$ estimate is sensitive to the shift model. For example, setting $\mathcal M_{y_3}=1$ changes its sign while barely changing the 2-NP $\alpha_s$. In the primary single-$y_3$ fit 2 of 124 lower edges hit the $K_2$ clip. Omitting $K_2$ in that fit changes $\chi^2$ from 154.86 to 143.85 and $\alpha_0$ from 0.0330 to −0.0241. In the alternative dijet-limit calculation $\zeta_{y_3}(0)=0$, so an independent $\alpha_0^{y_3}$ would drop out. We do not interpret the numerical optimizer's values for unconstrained parameters in such controls.

| Experimental covariance | $\alpha_s$ 1-NP | $\alpha_s$ 2-NP | $\Delta\chi^2_{1\to2}$ | $\Delta\chi^2_{2\to3}$ |
|---|---:|---:|---:|---:|
| Minimal overlap per spectrum | 0.11686 | 0.11383 | 233.70 | 3.35 |
| Minimal overlap across energies per experiment and shape | 0.11664 | 0.11363 | 258.96 | 6.75 |
| Minimal overlap across all bins | 0.11561 | 0.11475 | 392.29 | 2.44 |
| Diagonal statistical and systematic | 0.11965 | 0.11559 | 178.89 | 1.51 |
| Statistical only | 0.12048 | 0.11368 | 2833.72 | 38.96 |

These gains differ substantially in size. The statistical-only fit omits systematic errors and is included solely to show sensitivity to weighting.

### 5.3 Numerical precision

For midpoint 1-NP, 2-NP and 3-NP, changing the cumulant interpolation from PCHIP to natural cubic gives $\alpha_s=0.11712,0.11423,0.11418$, respectively. Changing from three- to four-loop running shifts each by about −0.00002. The 40 Gaussian replicas of the Weinzierl table entries give standard deviations 0.001138, 0.000522 and 0.000843 for those three fits. They perturb the tabulated coefficients independently by their quoted numerical errors, using the same table for all observables' joint fits in each replica. These are model-dependent estimates of table sensitivity and are separate from the experimental covariance. In particular the 2-NP estimate is comparable to or larger than its Hessian error. Additional checks, including 30-replica variations by observable, are in `data/audit_addenda.json`.

## 6. How far the result extends

**Scale dependence.** The gain of **233.70** for a separate $y_3$ parameter belongs specifically to the **midpoint $\mu_0$** calculation. With the **endpoint** placement at $\mu_0$ it is **780.73**, while the magnitude of the $\alpha_s$ shift falls from 0.00303 to 0.00147. A function of the shape variable and a fixed fraction of $Q$ are different scale choices. On the fixed-scale grid the gain is **12.60 at $0.20Q$** and **3.51 at $Q/4$** (one extra parameter, nominal **$p=0.061$**). At $0.35Q$ it is only 0.03. The scan gives no basis for a uniform rejection of one $\alpha_0$ through $Q/4$. Nor does a small gain at one scale establish equality of the hadronization parameters.

**Interpretation.** The strong dependence on bin placement, fit region and scale limits what can be inferred about hadronization. The $y_3$ shift assumes an approximation to soft clustering. Low-shape bins can also be sensitive to unresummed logarithms. This calculation does not determine which effect explains the discrepancy. A negative fitted $\alpha_0^{y_3}$ at the endpoints is a warning about interpreting it as the mean of a positive infrared coupling. The conditional $\chi^2$ gains cannot by themselves establish a physical universality class or a satisfactory absolute fit.

**Baseline and precision.** Matching the published endpoint prescription leaves the differences listed in Section 2.2. Neither implementation replicates the standard-scheme baseline or the E-scheme extraction. Repeating the latter with separate parameters would require consistently migrated data and a controlled one-parameter comparison. The experimental errors and scale spreads in Section 4.3 exclude modeling, migration, fit-window and perturbative-table uncertainties. We find no prescription-independent improvement in precision and do not infer a new reference value for $\alpha_s(M_Z)$.

## 7. Reproduction

The inputs in `data/` are the parsed spectra (`hepdata_cty3.json`), perturbative coefficients (`weinzierl_nnlo.json`) and numerical power corrections and scale fits (`zeta_and_scale.json`). Run the following commands **from the folder containing this solution**. Each script locates data relative to itself. The fits run offline with Python, NumPy and SciPy. Regenerating the quadrature and figures also uses Numba and Matplotlib. The versions used with Python 3.10.19 are listed in `requirements.txt`.

**Check the reported comparisons.** The first Python command needs only the standard library. The second repeats the 1-, 2- and 3-NP fits for both placements of $\mu_0$ and all 11 fixed ratios.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python3 code/compare_scales.py
python3 code/compare_scales.py --refit
```

The check compares the selected bin identities and covariance, verifies the scale arguments in every bin and refits using least squares on Cholesky-whitened residuals. Across 39 fits the absolute differences from the main Nelder–Mead/Powell results were below $1.64\times10^{-7}$ in $\alpha_s$, $2.42\times10^{-6}$ in $\alpha_0$ and $1.90\times10^{-7}$ in $\chi^2$. At each saved 2-NP optimum the check also compares two implementations of the prediction. They differ by at most $4.2\times10^{-6}$ of a bin's experimental standard deviation in these checks (16 versus 12 running-coupling integration steps). They share the same model and input functions.

**Regenerate the outputs.** Use the thread settings above and run in order.

```bash
python3 code/compute_zeta_exact_slices.py
python3 code/fit_cty3.py
python3 code/make_plots_and_extras.py
python3 code/compare_scales.py --write --refit
python3 code/endpoint_checks.py
python3 code/compute_audit_addenda.py
```

- `compute_zeta_exact_slices.py` uses the helper functions in `compute_zeta_and_scale.py`. Skip the first Python command to reuse the bundled quadrature.
- In `data/fit_results.json` the primary midpoint fits are under `primary` and the endpoints under `scale_var.dyn_edge_mu0`. Compare `CTy3_1NP`, `CTy3_2NP_CT_y3` and `CTy3_3NP` within a block. The other `mu0` variations in this file use midpoint scales. `summary_budget` reselects the bins.
- `data/crossing_scan.json` holds the fixed-scale fits. `data/scale_comparison.json` records differences before rounding, nominal probabilities, offsets and the interpolation of the crossing.
- `data/endpoint_checks.json` gives the sign-constrained fits for both prescriptions and the endpoint scale and region tests. The 4-NP order is $(CT_{\rm lo},CT_{\rm hi},y_{3,\rm lo},y_{3,\rm hi})$. The 6-NP order is $(C,T,y_3)$ for low, then high.
- `data/audit_addenda.json` contains the midpoint fixed-bin budget and supplementary checks. `data/contour_grids_fine.json` supplies the contour values. To render both figures from saved data only, run `python3 code/make_plots_and_extras.py --plots-only`.
- `parse_hepdata.py` and `parse_weinzierl.py` document upstream conversion. Their first arguments are a directory of HEPData CSVs with the filenames in the parser and the Weinzierl article's LaTeX file, respectively. These raw sources are outside the bundle. Neither parser is required to reproduce the fits.

## 8. References and data

1. P. Nason and G. Zanderighi, [*Fits of $\alpha_s$ from event-shapes in the three-jet region: extension to all energies*](https://arxiv.org/abs/2501.18173), Secs. 2–5, especially Sec. 2.1 and Tables 1, 2 and 5.
2. P. Nason and G. Zanderighi, [*Fits of $\alpha_s$ using power corrections in the three-jet region*](https://arxiv.org/abs/2301.03607), Secs. 4–6.
3. V. Mateu, I. W. Stewart and J. Thaler, [*Power Corrections to Event Shapes with Mass-Dependent Operators*](https://arxiv.org/abs/1209.3781), Sec. IV.
4. S. Weinzierl, [*Event shapes and jet rates in electron-positron annihilation at NNLO*](https://arxiv.org/abs/0904.1077), coefficient tables for thrust, $C$ and Durham $y_{23}$.
5. HEPData records used in `code/parse_hepdata.py` are [ALEPH](https://www.hepdata.net/record/ins636645), DELPHI [1](https://www.hepdata.net/record/ins499183), [2](https://www.hepdata.net/record/ins522656), [3](https://www.hepdata.net/record/ins620250), [JADE](https://www.hepdata.net/record/ins447560), [JADE-OPAL](https://www.hepdata.net/record/ins513337), L3 [1](https://www.hepdata.net/record/ins334954), [2](https://www.hepdata.net/record/ins652683), [OPAL](https://www.hepdata.net/record/ins669402), [SLD](https://www.hepdata.net/record/ins378545) and [TOPAZ](https://www.hepdata.net/record/ins361661).
6. A. Badea, L. Buonocore, G. Vita (eds.) et al., [*A Task Force on Strong Coupling Determinations from Event Shapes*](https://arxiv.org/abs/2609.03002), Sec. 3.4.
7. A. Banfi and B. K. El-Menoufi, [*Characterising hadronisation across the phase space*](https://arxiv.org/abs/2511.17708), abstract, for context on soft radiation away from the dijet limit.
