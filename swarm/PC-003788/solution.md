# PC-003788 — What geodesic redshift maps measure in nonlinear simulations

## 1. Revised claim

**Partial result.** With the same initial slice, observer tags and frames, freely falling clocks give a reproducible redshift statistic in four evolution gauges. In the two-dimensionally inhomogeneous Einstein–scalar runs, the spread of the filtered power in shell 2 falls from 4.14% at $N=32$ to 0.0064% at $N=128$. The corresponding flat TT projection of conformal extrinsic curvature differs by a factor of 4.86 between synchronous and radiation slicings. This is a test of coordinate consistency for specified observers at fixed sampling.

**The second-order spectrum recovery claim is withdrawn.** In the radiation-era tensor control B1, at $\epsilon=0.05$, $\eta_r=4$, $R=3$, the Newtonian bin-1 reference is $2.36074\times10^{-6}$. The original template gives $3.82408\times10^{-6}$ in chart N, **61.99% high**. Section 5.2 separates this error from numerical ray tracing. The successful flat free-wave test in Section 5.1 has a different time dependence and endpoint response.

**In the nonlinear runs, `gw_obs` denotes filtered redshift power passed through a free-wave template.** Its small cross-gauge spread coexists with large fit errors. Section 5.3 gives all three bins and the gauge-by-gauge values, including the bin-1 excess over every total $\tilde A$-TT diagnostic. Section 5.5 gives the only retained 3D bin. No wave component has been isolated in those runs. The requested general weak-limit recovery, stochastic GW spectrum during sourcing and present-day prediction remain open.

## 2. Relation to the problem and earlier results

[Domènech, Pi & Wang, Eqs. (10), (11) and (13)](https://arxiv.org/html/2512.15704v3) identify the **GW part** of a geodesic clock signal with the Newtonian-gauge tensor at second order. This requires distinguishing propagation from observer motion and other terms. Their result concerns strain. A fit to multipoles of the full redshift with emitters selected by affine length has additional assumptions. Even for a pure tensor perturbation, the redshift from a shifted emission time in an expanding background matters here.

[Kou et al.](https://arxiv.org/abs/2112.07626) studied the gauge sensitivity of preheating spectra. [Ota, Macpherson & Coulton](https://arxiv.org/abs/2111.09163) explain the importance of matching the physical hypersurface for a covariant TT projection. The problem also lists an [extrinsic-curvature diagnostic](https://arxiv.org/abs/2611.24581) and [Weyl diagnostics](https://arxiv.org/abs/2608.06383). Here the comparison uses signals between specified worldlines. It tests a step towards the open problem without identifying a slice projection, curvature diagnostic or redshift multipole with the physical stochastic background.

## 3. Observable and diagnostic

### 3.1 Fixing the experiment

Use signature $(-+++)$. Fix a spacelike initial surface $\Sigma_i$, a physical labelling of points $X$ and an initial spatial frame at each point. In the simulations this is the same initial-data surface in each run, with constant $K$, zero scalar momentum $\Pi$, conformally flat spatial metric and $\tilde A_{ij}=0$. $K$ is negative, so the surface is expanding. Launch the future unit normals as geodesics with $\tau=0$ there. The numerical triads are obtained by Gram–Schmidt from the common initial axes and parallel transported.

At receiver proper time $\tau_r$, for a unit direction $n$ in the triad, integrate a past-directed null ray with tangent
$$
 b_r=-u_r+n^{\hat\imath}e_{\hat\imath},\qquad u_r\cdot b_r=1
$$
to affine parameter $R$. This normalization fixes the scale of the affine parameter. Find the initial label of the member of the same congruence passing through the endpoint, by shooting to its spatial position at its coordinate time. Record the emitter proper time and
$$
 1+z(X,n,R)=\frac{(u_e\cdot b)_e}{(u_r\cdot b)_r}.
$$
Require regular charts covering the experiment and a single-valued congruence throughout. A shooting residual and a sampled Jacobian alone do not establish the absence of caustics. Section 5.2 discusses failed solves. The C implementation uses RK4 and six-point interpolants of the metric, with differentiated interpolation weights.

A smooth coordinate change carrying along the initial data, axes, labels and clocks maps each geodesic and transported triad to the solution of the transformed initial-value problem. It maps the selected endpoint and unique emitter to the corresponding events. Both contractions, $R$ and the clocks are scalars, so this gives the same sky map in the continuum. Changing the physical family, or using the new coordinate axes as new frames, changes the experiment.

### 3.2 Filtering

Let $\bar z$ be the mean over tags and solid angle, and $Z=(z-\bar z)/(1+\bar z)$. Use a normalized discrete Fourier transform of $Z$ over the fixed, initially uniform tags. In the frame with polar axis $\hat k$ form
$$
 a_{\ell m}(\mathbf k)=\int d\Omega\,Y^*_{\ell m}(\hat n_{\mathbf k})Z_{\mathbf k}(\hat n),\qquad
 P_j=\sum_{\mathbf k\in j}\sum_{\ell=3}^6
 \big(|a_{\ell,2}|^2+|a_{\ell,-2}|^2\big).
$$
$P_j$ is `shell_m2`. Here $j=\operatorname{round}(|\mathbf k|/k_0)$, $k_0=2\pi/L_{\rm box}$. Both signs of a mode count. Zero and component Nyquist modes are omitted and $1\le j\le\min(n_{\rm obs,x}/2-1,6)$ for these even grids. These are discrete shell sums on a single realization, with no division by a logarithmic bandwidth. The label wavenumber need not be a physical inverse distance.

In the continuum, an individual linear scalar Fourier mode is azimuthally symmetric in this frame and a transverse vector has $|m|=1$. A **local** quadratic $n^i n^j Q_{ij}(X)$ has only $\ell=0,2$. These facts explain the filter. An emitter term evaluated away from the receiver can carry a phase $\exp(i k\chi\mu)$, where $\mu=\hat k\cdot n$. Multiplying a quadrupole by this phase can put power into $\ell\ge3, |m|=2$. Products of scalar perturbations and perturbed photon paths can also contribute. Finite observer grids and sky quadrature introduce further leakage.

A fresh FFT on warped initial coordinates does not keep the same tags. For that test, use a same-observer sky correlation instead,
$$
 C_\ell(0)=
 \left\langle\int\frac{d\Omega\,d\Omega'}{(4\pi)^2}\,
 z(X,n)z(X,n')\,P_\ell^{\rm Legendre}(n\cdot n')\right\rangle_{dA_i}.
$$
Here $dA_i$ is the proper area on the initial two-dimensional observer sheet, normalized to unit total area. This statistic uses the raw $z$ and all angular $m$. It needs no comparison of triads at different points. Only zero separation is tested. Extracting a spatial spectrum from correlations at finite separation remains open.

### 3.3 What the template computes

For each $k$ define the four-component vectors $b_+=(a_{\ell,2}+a_{\ell,-2})/2$ and $b_\times=(a_{\ell,-2}-a_{\ell,2})/(2i)$. An overall cross-polarization sign has no effect on these powers. The archived template describes a **constant-amplitude** wave on a straight conformal ray. For $s=\pm1$ it uses
$$
 M_{\ell s}=\int d\Omega\,Y^*_{\ell,2}\,\frac{(1-\mu^2)\cos(2\varphi)}2
 \frac{\exp[i(s+\mu)kL_c]-1}{i(s+\mu)}.
$$
The quotient tends to $kL_c$ at its removable singularity. Fit $c_A=\arg\min_c\|Mc-b_A\|_2$ for each polarization $A$. The dimensionless output in `shell_gw_obs` is
$$
 T_j=\sum_{\mathbf k\in j}\frac{2k^2}{12a_*^2H_*^2}
 \sum_{A=+,\times}|c_{A,+1}+c_{A,-1}|^2.
$$
If the input consists only of the assumed free waves, $k\sum_s c_{A,s}$ estimates $h'_A$ at reception. The definition of $T_j$ then has the usual kinetic normalization. In general it is a quadratic statistic of the fitted data.

In the nonlinear runs $a_*=a_V=(V/L_{\rm box}^3)^{1/3}$ (per unit coordinate depth in 2D) and $H_*=H_V=-\langle\alpha K\rangle_V/(3\langle\alpha\rangle_V)$ come from **coordinate slices**. The comparison uses $L_c=(R/a_V)(1+\langle z\rangle_{\rm grid}/2)$, where this last average is unweighted over the ray grid. These are heuristic, slicing-dependent inputs. They do not inherit the invariance argument for $z$. The separate archived sky-quadrature series uses a common $L_c$ based on the reference run's sky monopole instead.

The stored `shell_fit_res` is the arithmetic mean in each shell of
$$
 r_{\mathbf k A}=\frac{\|Mc_A-b_A\|_2}{\|b_A\|_2+10^{-30}}
$$
over $(\mathbf k,A)$ with $\|b_A\|_2>10^{-6}\max_{\mathbf k',A'}\|b_{A'}\|_2$ across the analyzed modes. This mean describes relative **amplitude** misfits. The cut applies only to this mean. The additional `shell_fit_l2` pools squared residuals over the full shell, divides by the pooled squared signal norm, then takes the square root. See [Independent checks](CHECKS.md) for why the statistics differ. Neither gives a fraction of GW power. A small residual does not rule out a bias in the fitted subspace.

### 3.4 Conditional propagation

For **independently isolated**, freely propagating subhorizon waves in an approximately flat FLRW era, let $\Omega_f$ and $k_{\rm phys}$ be the physical fractional power and physical angular wavenumber at extraction. Assume constant $w$ for $N_{\rm reh}=\ln(a_{\rm rh}/a_f)$ e-folds, then radiation domination and entropy conservation. With $c=1$ and energy units for $k_{\rm phys}$,
$$
\begin{aligned}
 \rho_{\rm rh}&=3M_{\rm Pl}^2H_f^2e^{-3(1+w)N_{\rm reh}},\\
 \frac{a_{\rm rh}}{a_0}&=\left(\frac{g_{s,0}}{g_{s,*}}\right)^{1/3}
 \left(\frac{g_*}{g_0}\frac{\rho_{r,0}}{\rho_{\rm rh}}\right)^{1/4},\\
 f_0&=\frac{k_{\rm phys}}{2\pi\hbar}e^{-N_{\rm reh}}\frac{a_{\rm rh}}{a_0},\\
 h^2\Omega_{{\rm GW},0}&=\Omega_f\,h^2\Omega_{r,0}\,
 \frac{g_*}{g_0}\left(\frac{g_{s,0}}{g_{s,*}}\right)^{4/3}
 e^{-(1-3w)N_{\rm reh}} .
\end{aligned}
$$
Here $h$ in $h^2\Omega$ is the reduced Hubble constant. For $g_*=g_{s,*}=106.75$, $g_0=3.363$, $g_{s,0}=3.909$, $h^2\Omega_{r,0}=4.184\times10^{-5}$ and immediate radiation domination, `code/propagate_today.py` gives $h^2\Omega_{{\rm GW},0}/\Omega_f=1.61496\times10^{-5}$. This is a transfer coefficient only. Inserting $T_j$ would propagate its scalar contributions and model errors as radiation. The previous numerical forecasts from the nonlinear run are withdrawn.

## 4. Checks that do not involve the inversion

For an initially scalar metric, `code/check_2nd_order_sympy2.py` expands a coordinate pullback through second order and checks the $(2,1,0)$ cross term of modes $(1,0,0)$ and $(1,1,0)$. The plus projection obeys $h_{\rm exp}+h_{\sigma}+h_{EE}=0$ in the exponential convention, with $h_\sigma$ and $h_{EE}$ the projections of $\sigma_{,i}\sigma_{,j}$ and $E_{,im} E_{,mj}$. In the linear metric convention it obeys $h_{\rm lin}+h_\sigma-h_{\psi E}-h_{EE}=0$, with the scalar times shear term defined in the script. These are transformation checks for this pair of modes.

`code/check_tidal_and_clock.py` starts in Minkowski space and builds Gaussian normal coordinates from $t=\epsilon[\cos X+\cos(X+Y)]$. It gives a flat TT plus cosine coefficient of $K_{ij}$ at order $\epsilon^2$ equal to $\tau/10$ for the same sum mode. This illustrates slicing artifacts. `code/symbolic_audit.py` asserts the stated identities and checks the sign of a longitudinal term in this example.

`code/test_m2_filter.py` tests the angular selection rules and the matched free-wave template. For the unit local test terms in a well-resolved, $\mathbf k$-aligned frame the largest leakage is below $10^{-12}$. Multiplying the local quadrupole by $e^{5i\mu}$ gives a norm of 1.255 for the four $m=2$ coefficients, with zero tensor input. See [Independent checks](CHECKS.md) for the small-distance calculation. None of these tests establishes the full second-order map from redshift to tensor power.

## 5. Numerical evidence

### 5.1 A — Prescribed traveling wave on a flat background

In a box of side $2\pi$ a single mode $\mathbf k=(2,1,0)$ has plus and cross amplitudes $0.004$ and $0.0025$ in quadrature. The linear prediction is
$\langle\dot h_{ij}\dot h_{ij}\rangle=5(0.004^2+0.0025^2)=1.1125\times10^{-4}$.
There is no cosmological density normalization in this test. The code sets $a_*=H_*=1$ and reports $12T_2$. It samples a prescribed metric on $32^2$ points with one invariant direction, $8^2$ receivers, $14^2$ rays each, $\tau_r=4.5$ and $R=2.5$. S is a finite time and space transformation that preserves the initial tags. S2 also replaces initial coordinates by $x_N=x_{S2}+0.14\sin x_{S2}$ and similarly for $y$.

| Quantity | N | S | S2 |
|---|---:|---:|---:|
| $12T_2$ | 1.1110573e-4 | 1.1110612e-4 | 1.0585013e-4 |
| Mean relative misfit in shell 2 | 0.0194 | 0.4833 | 0.3940 |
| Metric TT, derivative power | 1.11251e-4 | 3.27054e-4 | 1.70533e-2 |
| $\tilde A$ TT, derivative power | 1.11251e-4 | 4.87899e-4 | 1.79474e-2 |
| $C_3(0)$ | 9.61853e-8 | 9.61861e-8 | 9.61850e-8 |
| $C_4(0)$ | 7.92348e-8 | 7.92298e-8 | 7.92319e-8 |
| $C_5(0)$ | 4.72657e-8 | 4.72617e-8 | 4.72636e-8 |
| $C_6(0)$ | 1.39194e-8 | 1.39170e-8 | 1.39181e-8 |

The N and S powers are about 0.13% below the injected value. The unweighted misfit also counts weak modes that pass the cut. We make no claim of a uniformly good fit. The slice comparisons use the $t=4.4$ snapshot. Reusing the FFT on S2's new coordinate lattice moves the fitted shell power by 4.7%, while the same-point correlations in the table change by at most $1.7\times10^{-4}$ relative to N. See `data/opt_dist_S2.json`. This is a controlled flat-space amplitude check.

### 5.2 B — Radiation era, $a(\eta)=\eta$

**Reference.** `code/benchB_dpw.py` uses two first-order scalar modes $p(\eta)\cos x+q(\eta)\cos(x+y)$ with amplitudes $\epsilon,0.9\epsilon$ at $\eta_i=1$, zero initial derivatives and zero initial tensor and tensor derivative. It evolves the sourced Newtonian tensor. In **B1** the scalars are omitted only from the metric supplied to the clocks. The tensor still has the driven time history. In **B2** the metric retains the scalar perturbations. These are prescribed perturbative tests.

An independent check in `code/b1_response.py` reduces the spectral problem to four real amplitudes. The scalar amplitudes obey $p''+4p'/\eta+p/3=0$ and $q''+4q'/\eta+2q/3=0$. For the TT source the product $-4\Phi\partial_i\partial_j\Phi$ is equivalent under projection to $4\partial_i\Phi\partial_j\Phi$, since the difference is a total spatial derivative. With the other gradient terms in `sigma_source`, the plus sources at the difference and sum wavevectors are
$$
 F=2pq+(p+\eta p')(q+\eta q'),\qquad F/5.
$$
The factors follow by contracting with transverse axes $(1,0,0)$ and $(-1,2,0)/\sqrt5$, respectively, and the common second axis $(0,0,1)$. Hence the tensor cosine amplitudes $u$ at $(0,1,0)$ and $v$ at $(2,1,0)$ satisfy
$$
 u''+2u'/\eta+u=F,\qquad
 v''+2v'/\eta+5v=F/5 .
$$
For either cosine the two conjugate coefficients and $e^+:e^+=2$ give the reference shell power $|u'|^2/(12a_r^2H_r^2)$ or $|v'|^2/(12a_r^2H_r^2)$. This is the benchmark's kinetic convention. The prime is a partial conformal-time derivative.

At $\eta_r=4$, $\tau_r=7.5$, $H_r=1/16$, $R=3$, use an $8^2$ receiver grid and $12^2$ angular quadrature on chart N. The code evolves a $32^2$ grid with RK4 and checks its derivative against the reduced system solved with DOP853. [A retarded integral using analytic scalar solutions](CHECKS.md) also checks the derivatives without ODE time stepping.

| B1, $\epsilon=0.05$ | Tensor reference | Snapshot metric TT | Filtered $P_j$ | Original $T_j$ | Mean misfit |
|---|---:|---:|---:|---:|---:|
| $j=1$ | 2.360743e-6 | 2.360700e-6 | 1.26338e-11 | 3.824079e-6 | 0.00935 |
| $j=2$ | 4.348730e-9 | 4.346717e-9 | 3.71311e-9 | 1.279178e-8 | 0.36780 |
| $j=3$ | 0 | 2.91013e-15 | 6.91067e-17 | 1.04128e-13 | 0.32858 |

The old “True” printout was the snapshot metric bin, obtained by differencing an interpolated metric. It agrees with the direct derivative to the quoted $2.361\times10^{-6}$. **Bin 1 fails by +61.99% and bin 2 by +194.15%.** There is no excited third shell at this perturbative order. For $\epsilon=0.01$, the bin-1 reference is $3.77719\times10^{-9}$. Multiplying by $5^4$ gives $2.36074\times10^{-6}$, as $h^{(2)}\propto\epsilon^2$. The earlier $3.784\times10^{-9}$ was the **total** snapshot metric TT value. The corresponding chart N fit is $6.11865\times10^{-9}$, again 61.99% high. The error persists when the amplitude is reduced.

**Fixed-affine endpoint.** In B1, to first order in the tensor (second order in $\epsilon$), the observers are comoving. Write $\chi=\eta_r-\eta$ and evaluate the tensor on $\mathbf x_r+\chi n$. Let $E=u\cdot b$ and $\mathcal E=aE=-a^2 b^\eta$. The null geodesic equation for $b_\eta$ cancels the background derivative of $a^2$ by nullness and gives
$$
 \frac{d\ln\mathcal E}{d\chi}=\tfrac12 n^i n^j h'_{ij},\quad
 J(x)=\tfrac12 n^i n^j\int_0^x h'_{ij}\,d\chi,\quad
 \mathcal E=a_r(1+J)+O(h^2).
$$
At fixed affine parameter $d\lambda=a^2\,d\chi/\mathcal E$. With unperturbed conformal distance $L_c$ and endpoint perturbation $\delta L$, expansion of $R$ gives
$$
 a_rR=\int_0^{L_c+\delta L}a^2(1-J)\,d\chi,\qquad
 \delta L=\frac{1}{a_e^2}\int_0^{L_c}a^2J\,d\chi,\qquad
 \delta\eta_e=-\delta L .
$$
Here $a_e$ is evaluated at the background emission time. Consequently the fractional redshift includes $+\mathcal H_e\delta L$ from the background ratio $a_r/a(\eta_e)$, where $\mathcal H=a'/a$. For nonzero modes at this order,
$$
 Z=J(L_c)+\mathcal H_e\delta L
 =\tfrac12 n^i n^j\int_0^{L_c}W(\chi)\,h'_{ij}\,d\chi,\quad
 W=1+\frac{\mathcal H_e}{a_e^2}\int_\chi^{L_c}a^2(s)\,ds .
$$
For radiation $\eta_e=(\eta_r^3-3a_rR)^{1/3}=28^{1/3}$, $L_c=0.9634110$ and $W=1+[(\eta_r-\chi)^3-\eta_e^3]/(3\eta_e^3)$. Substituting the correct background distance alone misses this term.

**Separating model error.** Generate the projected redshift from the *known* driven $u'$ with this weight. This independent linear-in-tensor forward calculation gives $P_1=1.26357\times10^{-11}$. Fit the same four multipoles with the following two-column models. All columns in this test are normalized to unit derivative at reception.

| Model fitted to that same B1 forward signal | Bin-1 template power | Signed error | Relative residual |
|---|---:|---:|---:|
| Original constant amplitude, omit $W$ | 3.823855e-6 | +61.98% | 0.00223 |
| Constant amplitude, include $W$ | 2.619721e-6 | +10.97% | 0.00096 |
| Free radiation-era solutions, include $W$ | 2.089122e-6 | −11.51% | 0.00147 |

The first row closely reproduces the ray result. The second accounts for most of the excess. The last row uses the derivative of $e^{-isk\eta}/\eta$ with $s=\pm1$. It includes free expansion damping but still omits the source $F$. Even small misfits can accompany biased powers, particularly for ill-conditioned columns (condition number 87.3 in the first row). This calculation diagnoses the failure. It does not supply a corrected estimator for the nonlinear runs. Increasing both quadrature orders from 48 to 80 while tightening the ODE tolerance changes the tested powers by less than $10^{-9}$ relative. See `data/b1_response.json` for both excited modes and the direct double-integral check.

**Direct check using the recorded emitter times.** In B1 the comoving clocks obey $a(\tau)=\sqrt{1+2\tau}$. Repeat the chart N analysis using $(1+z)\sqrt{1+2\tau_e}/4-1$ in place of $z$ before monopole removal. At linear order in $h$ this leaves $J$ alone. With the original template and $\epsilon=0.05$, this gives $T_1=2.632430\times10^{-6}$ (+11.51%), compared with $2.632168\times10^{-6}$ from generating the unshifted $J$ signal directly. This changes the data, while the second row above changes the design matrix. The two diagnostics need not coincide if the modeled time dependence is wrong. This use of $a(\tau)$ is specific to the B1 experiment. The emitter-time data and replay are in `data/skies/` and `code/sky_audit.py`.

**Ray and angular refinement.** Repeat the same B1 chart N test at $\epsilon=0.05$ with smaller timelike and affine steps, then more angles. The spatial grid, metric snapshots and original fitting matrix are unchanged.

| B1 sky | $\Delta\tau,\Delta\lambda$ | $P_1$ | $T_1$ | Bias in $T_1$ | Mean $r_1$ | $T_2$ |
|---|---|---:|---:|---:|---:|---:|
| $12^2$ | 0.12, 0.06 | 1.263376e-11 | 3.824079e-6 | +61.986% | 0.009350 | 1.279178e-8 |
| $12^2$ | 0.06, 0.03 | 1.263899e-11 | 3.824395e-6 | +62.000% | 0.009347 | 1.279685e-8 |
| $16^2$ | 0.06, 0.03 | 1.263549e-11 | 3.823632e-6 | +61.967% | 0.002236 | 1.234256e-8 |

The smaller misfit on the finer sky is consistent with the independent forward calculation. The power error persists. These are limited sampling tests, with no extrapolation in the spatial or snapshot grid.

In chart S, a time-dependent pullback with amplitude 0.025 and frequencies 1.4 and 1.9, the original $12^2$ rays give $T_1=3.72702\times10^{-6}$ at $\epsilon=0.05$ (+57.87%) and $3.70386\times10^{-9}$ at $\epsilon=0.01$ (−1.94%). The latter value comes with a pooled bin-1 misfit of 0.327 and disagrees with the chart N fit. Its proximity to the reference at one amplitude does not validate recovery. The refinement and emission-time tests above refer to N.

**B2.** At $\epsilon=0.01$ the original chart N redshift has $P_1\simeq1.616\times10^{-10}$ versus $2.02\times10^{-14}$ for B1 at the same amplitude, a factor of about 8000. The tensor history was held fixed. Thus retaining scalars changes the filtered power dramatically. This comparison alone does not apportion it between motion, lensing, other propagation terms, interference or numerical leakage. The original chart S calculation reported 716 failed emitter solves out of 9216. Its cross-chart percentages are withdrawn. A positive sampled Jacobian is insufficient to diagnose those failures as physical caustics.

### 5.3 Nonlinear Einstein–scalar evolutions with two-dimensional inhomogeneity

The periodic BSSN runs evolve a $3+1$ metric with one translational symmetry. In units $8\pi G=m=1$ the potential is
$$
 V(\phi)=\frac{m^2M^2}{2\alpha}\left[(1+\phi^2/M^2)^\alpha-1\right],
 \qquad M=0.1,\quad \alpha=0.18 .
$$
The box has side 16. Initial data use `init_data.py`, mode `twomode` (a fixed sum of four cosines), background 0.15 and amplitude parameter 0.10. A spectral Newton iteration sets the conformal factor and constant initial $K$. Evolution uses fourth-order differences, RK4 and Kreiss–Oliger coefficient 0.05. Gauge names below denote synchronous, cosmological 1+log with zero shift, radiation, and 1+log with Gamma-driver shift. The same $8^2$ labels, $\tau_r=7$, $R=4$ and $12\times12$ rays per receiver are used at each $N$.

**All retained shells at $N=128$.** Each entry in a $T_j$ column is the archived `shell_gw_obs` diagnostic. Each $r_j$ is the mean relative residual defined in Section 3.3. The **0.067%** bin-2 spread is the variation **between gauges**, alongside a misfit of about **0.36**. The other two bins have misfits of about **0.19** and **0.75**.

| Gauge | $T_1$ | $r_1$ | $T_2$ | $r_2$ | $T_3$ | $r_3$ | Total $\tilde A$ TT |
|---|---:|---:|---:|---:|---:|---:|---:|
| sync | 3.053295e-4 | 0.19477 | 3.288812e-5 | 0.35872 | 1.345377e-5 | 0.75017 | 1.074472e-4 |
| 1+log | 3.049019e-4 | 0.19484 | 3.289466e-5 | 0.35870 | 1.345989e-5 | 0.75014 | 7.333706e-5 |
| radiation | 3.051229e-4 | 0.19472 | 3.287255e-5 | 0.35873 | 1.345934e-5 | 0.75014 | 6.448044e-5 |
| 1+log+Gamma | 3.051773e-4 | 0.19483 | 3.288516e-5 | 0.35868 | 1.345943e-5 | 0.75016 | 7.523910e-5 |
| Spread in $T_j$ | 0.1402% | | **0.0673%** | | 0.0455% | | |

Shell 1 alone, about $3.05\times10^{-4}$, exceeds the **entire** $\tilde A$-TT sum in each gauge by factors of 2.84, 4.16, 4.73 and 4.06, respectively. The comparator is `Om_At`, the flat TT projection of $-2\tilde A_{ij}$ with squared norm divided by $12H_V^2$, omitting the zero mode. It is slicing-dependent and supplies no truth bound. It is distinct from the covariant York calculation. Small cross-gauge differences in the redshift experiment do not establish the correctness of $T_j$ as wave power.

| $j$ ($k/k_0$ rounded) | $P_j$ across gauges | Spread of $P_j$ | $\tilde A$ TT in this shell |
|---|---:|---:|---:|
| 1 | 3.574709e-7 to 3.574962e-7 | 0.00708% | 4.74358e-5 to 5.34344e-5 |
| 2 | 1.677632e-6 to 1.677740e-6 | **0.00644%** | 7.34141e-6 to 3.56608e-5 |
| 3 | 3.704891e-7 to 3.705552e-7 | 0.01783% | 4.33533e-6 to 1.08188e-5 |

**Resolution study.** Spreads throughout are $100(\max/\min-1)$ percent, computed before rounding. The pointwise residuals below are the unweighted rms of $z-z_{\rm 1+log}$ over receivers and rays. $\mathcal C_H$ is the rms Hamiltonian constraint residual at $t=8$ in sync. The slice projections use coordinate time $t=7$ in each run, which can select different physical events. The ratio is for the same shell number as $P_2$.

| $N$ | $\mathcal C_H$ | rms sync | rms radiation | rms Gamma | $\tilde A$ TT, shell 2, sync / radiation | Spread of $P_2$ |
|---:|---:|---:|---:|---:|---:|---:|
| 32 | 9.23e-4 | 1.45e-4 | 1.20e-4 | 4.93e-5 | 4.884 | 4.136% |
| 48 | 2.28e-4 | 3.96e-5 | 3.90e-5 | 1.42e-5 | 4.863 | 0.962% |
| 64 | 7.92e-5 | 1.43e-5 | 1.51e-5 | 4.99e-6 | 4.859 | 0.223% |
| 96 | 1.68e-5 | 3.05e-6 | 3.30e-6 | 9.79e-7 | 4.858 | 0.0253% |
| 128 | 5.44e-6 | 9.92e-7 | 1.07e-6 | 3.14e-7 | 4.857 | 0.00644% |

On the last pair the effective orders $\log(e_{96}/e_{128})/\log(128/96)$ for the three clock discrepancies are 3.90, 3.93 and 3.95. These are orders of inter-gauge **differences**. Common errors can cancel. `data/conv2d_results.json` contains the individual runs, and `data/summary_metrics.json` also reports the earlier pairs. The York diagnostic in these files includes homogeneous shear and uses a numerical divergence solve. Check `york_div_rel` and `york_info` before using it. The $N=32$ radiation run reached the iteration cap.

### 5.4 Separate angular and integration sensitivity

In the archived $N=64$ 1+log study, $q$ is the number of nodes in **each** angular coordinate. The two step sizes are for timelike proper time and null affine parameter. `data/ko_quad_checks.json` uses the reference monopole convention in Section 3.3.

| $q$ | Steps | $P_1$ | $P_2$ | $P_3$ | $T_1$ | $T_2$ | $T_3$ |
|---:|---|---:|---:|---:|---:|---:|---:|
| 8 | 0.08, 0.04 | 2.84153e-4 | 3.47789e-5 | 6.86802e-6 | 3.08811e-2 | 2.81033e-3 | 4.35982e-5 |
| 12 | 0.08, 0.04 | 3.57409e-7 | 1.68103e-6 | 3.70949e-7 | 2.93273e-4 | 3.30037e-5 | 1.34732e-5 |
| 16 | 0.04, 0.02 | 3.57278e-7 | 1.61885e-6 | 1.87456e-7 | 2.80630e-4 | 1.89492e-5 | 1.68993e-5 |
| 20 | 0.04, 0.02 | 3.56631e-7 | 1.61927e-6 | 1.87578e-7 | 2.88172e-4 | 1.88233e-5 | 1.68976e-5 |

From 12 to 20 both quadrature and steps change. $P_2$ drops by 3.67% and $T_2$ by 42.97% relative to 12. At fixed fine steps from 16 to 20, $P_2$ changes by +0.026% and $T_2$ by −0.665%, while $T_1$ changes by +2.69%. This does not establish continuum amplitudes. The separate zero-dissipation runs in the same file also have different ray steps from the main sequence. The small fixed-grid gauge spreads are not estimates of these systematic errors.

### 5.5 Three-dimensional check

With the same potential and box, amplitude parameter 0.08 and a genuinely 3D initial field, the archived runs use $4^3$ receivers, $8^2$ rays, $\tau_r=5.2$ and $R=3$. The only retained observer shell is $j=1$. The slice values use $t=5.40$ for $24^3$ and $5.44$ for $32^3$. Small grids introduce aliasing and no angular convergence is assumed.

| Grid | Gauge | rms $\Delta z$ | $P_1$ | $T_1$ | Mean $r_1$ | Total $\tilde A$ TT |
|---|---|---:|---:|---:|---:|---:|
| $24^3$ | sync | 2.52e-5 | 1.083220e-4 | 2.149542e-2 | 0.59691 | 2.92233e-5 |
| $24^3$ | 1+log | ref | 1.083144e-4 | 2.225146e-2 | 0.59411 | 2.64466e-5 |
| $24^3$ | radiation | 1.56e-5 | 1.083374e-4 | 2.193826e-2 | 0.59395 | 2.78196e-5 |
| $24^3$ | 1+log+Gamma | 1.68e-5 | 1.083214e-4 | 2.221765e-2 | 0.59630 | 2.49941e-5 |
| $32^3$ | sync | 9.04e-6 | 1.083801e-4 | 2.192088e-2 | 0.59851 | 2.90437e-5 |
| $32^3$ | 1+log | ref | 1.083689e-4 | 2.213336e-2 | 0.59864 | 2.62432e-5 |
| $32^3$ | radiation | 5.86e-6 | 1.083896e-4 | 2.206809e-2 | 0.59795 | 2.75840e-5 |
| $32^3$ | 1+log+Gamma | 5.94e-6 | 1.083797e-4 | 2.217637e-2 | 0.59954 | 2.49656e-5 |

At $32^3$, $P_1$ agrees across gauges to 0.0191%, yet the template has a mean relative misfit near 0.60 and its outputs are hundreds of times the slice totals. The two-resolution check tests the consistency of the skies at coarse sampling. It offers no calibration of a wave spectrum. The data in `data/full3d_results.json` flag several York solves at the iteration cap.

## 6. Reproduction and remaining work

Run from the directory containing this document with Python 3, NumPy, SciPy (with `sph_harm_y`), SymPy and GCC with OpenMP. Limit numerical libraries to one thread. `make` builds into `.tmp/PC-003788`. Set `PC_WORK` to select a different scratch directory. Replays write under that directory, leaving the archived JSON untouched.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
make verify
python3 code/review_metrics.py
python3 code/b1_response.py
python3 code/symbolic_audit.py
make
python3 code/benchB_dpw.py 0.05 --charts NS
for q in 12 16; do
  python3 code/benchB_dpw.py 0.05 --q "$q" --dtau 0.06 --dlam 0.03
done
python3 code/benchB_dpw.py 0.01 --charts NS
python3 code/benchB_dpw.py 0.01 --case B2
python3 code/benchB_dpw.py 0.01 --case scalar
python3 code/test_exact_benchmarks.py
python3 code/test_opt_dist_S2.py
```

The independent B1 calculation and the table audit run without the costly BSSN evolutions. `python3 code/sky_audit.py` re-fits the losslessly stored maps and `python3 code/sky_audit.py --json` regenerates `data/sky_audit.json`. `python3 code/review_metrics.py --json` regenerates `data/summary_metrics.json` from the archived runs. To regenerate the simulation series, use `python3 code/run_convergence_suite.py all` and `python3 code/run_3d_check.py`. Both run serially. The original field name `shell_gw_obs` is preserved for reproducibility. No program passes these simulation outputs to the propagation formula.

For PC-003788, a further step would have to isolate the wave contribution including the emitter and propagation corrections, validate it against sourced weak perturbations, control spatial and angular sampling, and follow the waves into a regime with an established physical scale and subsequent thermal history. A comparison of correlations at nonzero physical separation and treatment of intersecting congruences also remain open.
