# PC-002567 · Finite-size tests near the upper endpoint of the diluted eight-state clock model

**Partial result.** At $p=8$ and $T=0.455$, the density barrier rises over much of the measured range. This suggests weak first-order behavior, but logarithmic growth fits just as well as linear growth, and the largest three sizes are consistent with a constant. The change in barrier trends near $T=0.460$ is a finite-size observation. It does not distinguish our earlier estimate from that of Rogé, Holdsworth and Poncet.

At the upper boundary of the quasi-long-range ordered phase, the question is where the Berezinskii–Kosterlitz–Thouless (BKT) transition gives way to a density jump. We test the proposed susceptibility law at fixed temperatures near that boundary. A vanishing thermal dimension alone does not imply that law. For continuous angles we find that a finite scan can pass through a sharp change in density without a visible hysteresis loop on the displayed grid. We withdraw the earlier XY value $0.459(4)$ as an estimate of the thermodynamic endpoint. The limiting magnetic and density dimensions, the order of the eight-state transition at $0.455$, and a common universality class across clock and XY models remain open.

## 1. Model and diagnostics

Use a periodic square of $N=L^2$ sites, $J=k_B=1$, $h=0$, and $\beta=1/T$. With $n=\sum_i\eta_i$, the Hamiltonian is

$$
H=-\sum_{\langle i,j\rangle}\eta_i\eta_j\cos(\theta_i-\theta_j)-\mu n,
\qquad \eta_i\in\{0,1\}.
$$

We sum $k_i=0,\ldots,p-1$ with $\theta_i=2\pi k_i/p$ at every site, including empty ones. Dividing the partition function by the constant $p^N$ gives a uniform **normalized** angular measure for each site. Equivalently, if an empty site has one state and the occupied angles are **summed**, the chemical potential in that convention is $\mu-T\ln p$. For XY (coded as $p=0$) we integrate $d\theta/(2\pi)$ at each site. Section 5 checks this convention against the vector Blume–Capel model.

The umbrella simulations use overlapping windows of $n$, local Metropolis moves, two Wolff reflections per sweep and attempted exchanges between adjacent windows. After warm-up, each window has a fixed chemical potential. The weighted histogram analysis method (WHAM) combines the windows and reweights in $\mu$. With $\rho=n/N$, we use

$$
\chi_\rho^{\max}=\max_\mu\{\beta N\,\mathrm{Var}(\rho)\},\qquad
\Delta F=\ln\frac{\sqrt{P_\mu(\rho_-)\,P_\mu(\rho_+)}}{P_\mu(\rho_{\min})}.
$$

The peak heights are balanced at $\mu_{\rm eq}$, which can differ from the location of the susceptibility maximum. The barrier is dimensionless. The analysis smooths the histogram with a Gaussian of width $\max(1,0.008N)$ in particle number and finds the largest peak on either side of $\rho=0.58$ and the intervening minimum. The code assigns zero barrier if the maxima are separated by fewer than three bins or if either log peak-to-valley ratio is at most $0.02$. Smoothing, the split and limited sampling matter when a valley is shallow. The reported $U_{\Delta\rho}=1-\langle(\rho-\bar\rho)^4\rangle/(3\,\mathrm{Var}(\rho)^2)$ is evaluated at the susceptibility maximum.

**Scope of the errors.** The original archive (`summary_results.json`) contains 94 rounded run summaries and 13 tensor bisections. Of those runs, 72 have a minimum adjacent-window overlap count `ov_min` of at least 500. Of these, 70 enter fits covering at least two sizes. The remaining two are single-size $p=12$ observations. The overlap count measures histogram support. Correlations can reduce the number of independent configurations considerably. We treat the posted ten-block jackknife errors as independent absolute standard errors. The archived barrier fits impose a minimum error of 0.05, inactive in the comparisons below. For a design matrix $X$ with intercept, weights $W_{ii}=1/e_i^2$ give coefficient covariance $(X^\top W X)^{-1}$, without rescaling by reduced $\chi^2$. We report **raw** $\chi^2$ and degrees of freedom separately unless specified. For $\chi_\rho^{\max}\sim L^\alpha$ the fit uses $\ln\chi_\rho^{\max}$ versus $\ln L$ with $e_i=\delta\chi_i/\chi_i$. Parentheses give errors on the last digits.

For the original simulations, reproducibility starts at the archived summaries. Without the underlying block files we cannot recheck the autocorrelation times, histogram tails or coverage of the reported errors. Fit errors exclude uncertainty from the size range, choice of model, endpoint location and other systematics. The new XY comparison in Section 5 includes its own raw histograms and scan totals.

## 2. What the $p=8$ barriers show

### 2.1 Minimum size and functional form at $T=0.455$

These are the six inputs. Gaps count breaks in the sequence of sampled occupancy bins. The last column lists the barriers from the two halves of each run.

| $L$ | $\mu_{\rm eq}$ | $\Delta F$ | $\chi_\rho^{\max}$ | $\rho_+-\rho_-$ | $U_{\Delta\rho}$ | Overlap | Gaps | Halves |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|16|−1.11857|3.12(15)|59.1(8)|0.723|0.605|3942|0|3.13 / 3.16|
|24|−1.11498|3.36(17)|121.8(19)|0.684|0.616|3907|0|3.32 / 3.45|
|32|−1.11394|3.45(24)|201.1(36)|0.667|0.614|3616|0|3.61 / 3.48|
|48|−1.11356|4.21(22)|421.6(93)|0.620|0.627|2040|0|4.19 / 4.35|
|64|−1.11311|4.87(48)|739.4(213)|0.600|0.641|1795|10|5.09 / 5.10|
|96|−1.11250|4.25(60)|1448.6(797)|0.580|0.633|1302|5|4.19 / 4.55|

Compare $\Delta F=A+sL$ and $\Delta F=C+q\ln L$ on each identical subset through $L=96$. Both intercepts are free. The fits use `dF_err` directly here. The tabulated $\nu=n_{\rm runs}-2$ applies to both models.

| $L_{\min}$ | Runs | $\nu$ | $A$ | $s$ | $\chi^2_L$ | $C$ | $q$ | $\chi^2_{\ln L}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|16|6|4|2.749(183)|+0.0257(54)|4.975|0.483(627)|0.927(191)|3.633|
|24|5|3|2.834(273)|+0.0240(68)|4.800|−0.225(1047)|1.118(296)|2.920|
|32|4|2|3.023(451)|+0.0207(92)|4.524|−0.842(1849)|1.275(487)|2.756|
|48|3|1|4.047(737)|+0.0049(129)|1.433|2.637(3460)|0.422(867)|1.340|
|64|2|0|6.110(1874)|−0.0194(240)|—|11.229(8190)|−1.529(1895)|—|

The two-point fits just interpolate. The nested cuts share data. For all sizes a constant gives $\chi^2=27.26$ on 5 degrees of freedom, so there is evidence for size dependence. The linear and logarithmic fits give reduced $\chi^2=1.24$ and $0.91$. With $L\ge48$ even a constant gives $\chi^2=1.58$ on 2 degrees of freedom. A positive slope relative to its error **within the linear model** does not select that model.

![Barrier fits and the fitted linear slope as the minimum size increases](barrier_fits.png)

*Left, the two fits to all six barriers. Right, fitted slopes for cuts with positive residual degrees of freedom. Error bars denote one nominal standard error.*

One can also allow **both** terms in $\Delta F=A+sL+q\ln L$ as a sensitivity check. On all six sizes this gives $s=0.0034\pm0.0198$, $q=0.812\pm0.693$ and $\chi^2=3.60$ on 3 degrees of freedom. The fitted coefficients have correlation $-0.961$ from the WLS covariance. The data separate these two contributions poorly.

If two interfaces of length $L$ dominate the valley on the periodic square, the leading contribution in the coexistence regime is $2\beta\sigma L$, with $\sigma$ the interface free energy per unit length (see [Wiese on the periodic two-interface geometry](https://arxiv.org/abs/hep-lat/9209006)). Neither the dominance of this term nor a positive limiting tension follows from these fits. We therefore quote $s$ only as a fitted trend. The reduction of the peak separation from 0.723 to 0.580 and the nonmonotone cumulant also leave the limiting jump unresolved. The logarithm is a competing description on these sizes, without an assumed asymptotic interpretation.

As a sensitivity check, using the equal-weight barriers (`dF_ew`) with the same weights changes $s$ from 0.02595 for all sizes to 0.00626 for $L\ge48$. The two half-run series give 0.02638 and 0.02883 for all sizes, and 0.00564 and 0.00845 on the last three. These variants reuse the same observations. The positions of the gaps at $L=64,96$ are unavailable. Excluding all runs with gaps leaves only $16$–$48$ and gives $s=0.0329(81)$, so it removes the very sizes needed to assess large-$L$ growth.

### 2.2 Temperature dependence and the earlier estimate

| $T$ | $L$ | $s$ | $\chi^2_L/\nu$ | $\chi^2_{\ln L}/\nu$ | $\alpha$ | $\alpha$ for $L\ge32$ |
|---:|:---|---:|---:|---:|---:|---:|
|0.445|16, 24, 32, 48, 64|+0.0984(62)|2.46/3|20.40/3|1.958(9)|1.968(15)|
|0.455|16, 24, 32, 48, 64, 96|+0.0257(54)|4.97/4|3.63/4|1.799(16)|1.839(38)|
|0.460|24, 32, 48, 64a, 64b, 96|−0.0001(37)|13.29/4|13.29/4|1.599(26)|1.542(39)|
|0.465|24, 32, 48, 64a, 64b, 96|−0.0212(42)|4.15/4|3.29/4|1.274(40)|1.100(69)|
|0.470|24, 32, 48, 64, 96|−0.0175(25)|5.56/3|3.09/3|0.911(59)|0.703(96)|

Here and below a pair such as 2.46/3 lists raw $\chi^2$ / degrees of freedom. At $0.445$ the linear fit has a clear advantage over the same logarithmic alternative. At $0.460$ we retain the two separately reported $L=64$ runs as independent observations as in the posted fits. Their barriers, $2.30(34)$ and $2.48(17)$, dip below $3.17(16)$ at $L=48$ and $3.19(33)$ at $L=96$. The near-zero slope conceals a poor fit. A constant also fits poorly ($13.29/5$). At $0.465$ the barrier generally decreases. A negative fitted slope is local to the measured interval.

The nominal finite-size estimate in the earlier submission was $(T_t,\mu_t)=(0.460(4),-1.103(8))$. This summarizes the change of trend near $0.460$ and $\mu_{\rm eq}=-1.10296$ at $L=96$. The quoted widths were heuristic, with no controlled extrapolation. [Rogé, Holdsworth and Poncet, Sec. IV B and Fig. 10](https://arxiv.org/pdf/2609.13110v1#page=8) estimated $(0.4545(30),-1.1137(50))$ from the gauge-invariant peak and also reported a susceptibility estimate near $T=0.457$. The nominal temperature ranges $[0.456,0.464]$ and $[0.4515,0.4575]$ overlap on $[0.456,0.4575]$. The nominal chemical-potential ranges overlap on $[-1.111,-1.1087]$. We see no basis for revising their location on the strength of this shift. We retain $0.460$ as a reference temperature for comparisons below.

## 3. Test of the vanishing-thermal-dimension proposal

[Rogé et al., Sec. IV B](https://arxiv.org/pdf/2609.13110v1#page=8) quote $\Delta_h^t=0.075(10)$ and $\Delta_g^t=0.24(1)$. Their argument for $\chi_\rho^{\max}\sim L^{y_g}$ explicitly assumes that the bulk amplitude vanishes. It is useful to separate that assumption from setting $\Delta_t=0$.

Write $g=\delta\mu+a\,\delta T$ as in the question and allow $t=\delta T+b\,\delta\mu$, with $1-ab\ne0$. Let $f=-(T/N)\ln Z$. Assume differentiable finite-size scaling of the singular part of the pressure $-f$,

$$
-f_s=L^{-2}\Phi(u,v),\qquad u=tL^{y_t},\quad v=gL^{y_g},\quad
y_i=2-\Delta_i .
$$

For these linear fields at fixed $T$ the singular part of $\chi_\rho=-\partial_\mu^2 f=\beta\,\mathrm{Var}(n)/N$ is

$$
\chi_{\rho,s}
=b^2 L^{2y_t-2}\Phi_{uu}
+2b L^{y_t+y_g-2}\Phi_{uv}
+L^{2y_g-2}\Phi_{vv}.
$$

For $y_t=2$ and $\Delta_g=0.24$ the powers are $2,\ 1.76,\ 1.52$. Taking $t=\delta T$ literally, as in the displayed field choice of Rogé et al., gives $b=0$. Then both of the first two terms disappear. Pure $g$ scaling predicts a peak exponent $2-2\Delta_g$ if the peak stays in the scaling window with finite nonzero curvature.

Allowing $b\ne0$ gives a thermal term that generically leads. Obtaining $1.76$ from the mixed derivative would require suppression of the thermal contribution **at the peak** while retaining a mixed contribution. There is no need to posit a cancellation for every $v$. Moreover, a fixed-$T$ scan in $\mu$ need not follow $u=0$.

There is a useful constraint under the same regular scaling assumptions. In the natural couplings $(\beta,\beta\mu)$ the Hessian of $N^{-1}\ln Z$ is the covariance matrix of the bond sum and $n$, divided by $N$. It is positive semidefinite. Transform both directions to the linearized $(t,g)$ basis and scale row and column $i$ by $L^{1-y_i}$. Positivity is preserved. If the scaled Hessian converges at the peak to the Hessian of $\Phi$ up to a positive factor, then $\Phi_{uv}^2\le\Phi_{uu}\Phi_{vv}$. Bounded regular terms drop out for $y_t,y_g>1$, as do bounded first-derivative terms from smooth changes of variables. Thus zero limiting thermal curvature with finite density curvature also removes the leading mixed amplitude in this setting. This argument leaves room for subleading terms, other scaling forms, and crossover. It does not determine which description applies to this endpoint.

**Numerical test.** Fit $\ln\chi_\rho^{\max}=\ln B+\alpha\ln L$ with only $B$ free for each fixed power, using the sizes in Section 2.2. This tests a single power with no additive background or corrections. We use the central value $0.24$ in both predictions.

| $p=8$, $T$ | Cut | $\chi^2$ at 1.52 | $\chi^2$ at 1.76 | Degrees of freedom |
|---:|:---|---:|---:|---:|
|0.455|all|295.04|8.74|5|
|0.455|$L\ge32$|72.74|5.97|3|
|0.460|all|15.18|43.85|5|
|0.460|$L\ge32$|2.64|33.85|4|
|0.465|all|48.07|155.81|5|

The preference reverses across two neighboring simulated temperatures. At $0.460$ even the $1.52$ fit improves substantially on removing the smallest size. A pure $g$ interpretation with $\Delta_g=0.21$ would give $1.58$, close to the free fit at $0.460$. Neither this proximity nor the fit to $1.76$ at $0.455$ identifies a limiting dimension. The data do not settle $\Delta_t=0$ or the proposed susceptibility law at the unknown endpoint.

For a control, $p=2$ maps to the spin-1 Blume–Capel model with $D=-\mu+T\ln2$ because **two** occupied states are counted separately there. Its tricritical eigenvalues $9/5,4/5$ give a leading mixed-field susceptibility power $2(9/5)-2=8/5$ when the thermal component is present [Moueddene et al., Eqs. (21)–(23)](https://arxiv.org/pdf/2401.02720#page=13). The archived near-tricritical $T=0.6086$ control gives $1.568(23)$ on $L=16,24,32,48$ ($\chi^2=5.18$ for 2 degrees of freedom). This checks the scale of the observable, without calibrating the field mixing of the clock model.

## 4. Magnetic and density sectors

The symmetry-preserving tensor-network renormalization calculation (Gilt-TNR) resolves total charge $Q$ and translation parity $P$ on a two-site transfer matrix. We report effective gaps $-\ln(|\lambda|/|\lambda_0|)/\pi$ using the conventions in `sym_gilt.py`. The first excited $(0,+)$ gap $x_0$ has the symmetries of the density and bond energy. Symmetry does not determine its projection onto the $g$ field. The leading $(1,+)$ gap $x_1$ has magnetic charge. The charge-two sector is distinct, e.g. at $0.460$, bond dimension $\chi=40$, scale 8 its leading even gap is 0.2882, compared with $x_0=0.2086$.

Values below use the stored lower edge (`h_lo`) of each chemical-potential bisection. The labels $L=2^k$ denote tensor length scales. At $\chi=28,40$ the truncation tolerances are $6\times10^{-5},3\times10^{-5}$ respectively and the bisection uses the flow through scales 256 and 128 respectively. Thus differences include tuning, truncation and stopping effects. They are not estimates of a single error bar.

| $T$ | $\chi$ | Bisection midpoint $\mu$ | Gap | $L=4$ | 8 | 16 | 32 | 64 |
|---:|---:|---:|:---|---:|---:|---:|---:|---:|
|0.455|28|−1.112356|$x_0$|0.1895|0.1746|0.1577|0.1311|0.0985|
|0.455|40|−1.113071|$x_0$|0.1922|0.1760|0.1482|0.1175|0.3919|
|0.460|28|−1.102708|$x_0$|0.2075|0.2085|0.2229|0.2616|0.3699|
|0.460|40|−1.103465|$x_0$|0.2097|0.2086|0.2114|0.2432|0.4919|
|0.460|28|−1.102708|$x_1$|0.0936|0.1033|0.1207|0.1537|0.2380|
|0.460|40|−1.103465|$x_1$|0.0951|0.1055|0.1282|0.1957|0.4629|

The fall of $x_0$ at $0.455$ reverses by scale 64 at $\chi=40$. At $0.460$ the near-0.21 singlet gap over a few steps coincides with drift in $x_1$. At $\chi=40$ the corresponding effective central charge changes from $1.430$ at scale 8 to $1.923$ at 64 and $0.496$ at 128. The last scale is used in the phase classifier itself. These flows give no stable joint extrapolation of either dimension or of $c$.

For comparison, the archived $L=96$, $T=0.460$ run gives $\beta\Upsilon_{\rm hi}=0.958$ after conditioning on densities above the midpoint of the peaks. The Gaussian expression $1/(4\pi\beta\Upsilon_{\rm hi})$ then gives 0.0831. Applying that relation assumes a Gaussian description of the selected configurations. It gives no bound on the endpoint magnetic dimension.

## 5. Continuous angles and the 2010 comparison

### 5.1 Matching the vacancy weight

[Dillon, Chiesa and Scalettar, *Phys. Rev. B* **82**, 184421 (2010)](https://doi.org/10.1103/PhysRevB.82.184421) studied the square-lattice vector Blume–Capel model. [Their Eq. (2) and Sec. II](https://scalettar.physics.ucdavis.edu/publications/PhysRevB.82.184421.pdf#page=1) have $t_i=0,1$ and $+D\sum_i t_i^2=+D n$ with the same exchange. They describe a phase sweep followed by a vacancy sweep. In a full-site angular sweep the angle of a vacancy is inert. Its integral is one with the normalized measure. Equivalently, integrating $d\theta$ at **every** site multiplies both sectors by the same overall $(2\pi)^N$.

For fixed occupations the weight after the inert angles are removed is

$$
e^{-\beta D n}\int\prod_{i:\eta_i=1}\frac{d\theta_i}{2\pi}
\exp\left[\beta\sum_{\langle i,j\rangle}\eta_i\eta_j\cos(\theta_i-\theta_j)\right].
$$

The occupied-to-empty weight at a decoupled site is $e^{-\beta D}=e^{\beta\mu}$, so **$D=-\mu$** and the vacancy fraction is $1-\rho$. The density and vacancy variances coincide. A factor $2\pi$ per particle would arise only from an unnormalized integral on occupied sites alone with unit vacancy weight. There is no such shift for the normalized measure. In `mc_umbrella.cpp` the uniform insertion angle implements this normalization. The XY tensor has empty weight one and occupied prefactor $e^{\beta\mu}$.

**Direct check.** On a periodic $2\times2$ square each nearest-neighbor pair has two bonds. Write $z=e^{-D/T}$ and $I_m=I_m(2/T)$ for modified Bessel functions. Enumerating occupations with normalized integrals only on occupied sites gives

$$
Z=1+4z+(2+4I_0)z^2+4I_0^2z^3+z^4\sum_{m=-\infty}^{\infty}I_m^4 .
$$

There are two diagonal and four adjacent occupied pairs. A triple is a two-edge path and the fully occupied cycle has one conserved Fourier index. At $T=0.420,D=1.15$, the sum through $|m|=32$ and the independently constructed XY tensor at $\mu=-1.15$ (bond cutoff 10) both give $12.8429496412$, with relative difference $7.6\times10^{-13}$ (`verify_pc002567.py`).

The predicted mean density on this torus is $0.882100$. Testing the two Monte Carlo implementations separately gives $0.8817(19)$ from a single unrestricted umbrella window reweighted to the specified field, and $0.8826(13)$ from local phase and vacancy sweeps. Each error is the sample standard deviation across 16 independent runs divided by four. This tests the statistical weight implemented by the moves. It does not check equilibration on larger lattices.

### 5.2 Comparing two different criteria

[Sections III B, III D and IV, Figs. 5, 6 and 9](https://scalettar.physics.ucdavis.edu/publications/PhysRevB.82.184421.pdf#page=3) report $T_t=0.40\pm0.02,\ D_t=1.15\pm0.05$, i.e. $\mu_t=-1.15\pm0.05$. Our submitted XY estimate $(T_t,\mu_t)=(0.459(4),-1.102(8))$ corresponds to $D_t=1.102(8)$. The temperature difference is 0.059. The nominal temperature ranges $[0.38,0.42]$ and $[0.455,0.463]$ are disjoint, even though the $D$ ranges overlap. A convention change does not account for the discrepancy.

The 2010 phase diagram includes $L=16,32$ and uses helicity crossings on the BKT side. The authors located the change of order from hysteresis in vacancy density while increasing and decreasing $D$, starting each run from the previous configuration. Their $L=16$ Fig. 6 shows a loop at $0.41$ and none resolved at $0.42$. Section II reports 10,000 equilibration and 100,000 measurement sweeps at $L=16$, and four times as many at $L=32$. They explicitly discuss dependence on size, update moves and run duration when assigning their uncertainties.

At finite $L$ the equilibrium distribution has a single mean vacancy fraction $V=1-\langle\rho\rangle$ at each $D$, even with a bimodal histogram. Indeed, $\partial_D V=\beta N\,\mathrm{Var}(\rho)$ follows directly from the finite partition function. An observable loop requires slow switching compared with the scan time. Small systems can switch between branches and a discrete scan may also step past the narrow region of comparable weights. Thus the visible loop can disappear below the temperature where equilibrium barriers cease to grow. Conversely, a finite barrier measured by WHAM can persist during a crossover and overstate the extent of coexistence. The two criteria can therefore disagree in the observed direction.

### 5.3 Equilibrium barriers and the field spacing in Fig. 6

We ran the XY umbrella estimator at the temperatures in [Fig. 6 of Dillon et al.](https://scalettar.physics.ucdavis.edu/publications/PhysRevB.82.184421.pdf#page=4). At $T=0.420$, the two plotted points bracketing the jump are at $D\simeq1.10$ and $1.20$. Reading the marker centers gives vacancy fractions about 0.026 and 0.884 on the increasing branch and 0.026 and 0.886 on the decreasing branch (`dcs_fig6.py`). These are readings from a graph. Their precision does not measure the authors' statistical uncertainty.

Our two $L=16$ runs at that temperature give $V=0.0261,0.0266$ at $D=1.10$ and $0.8842,0.8842$ at $D=1.20$. This agreement also checks the numerical scale of $D$. To measure how quickly the weights interchange, sum the unsmoothed probabilities at and above the equal-height valley bin. Keep this density cut fixed as $D$ varies. Write $w$ for the resulting high-density probability, and $D_{90}$ and $D_{10}$ for the fields where $w=0.90$ and $0.10$. Differentiating the ratio of the two restricted partition sums gives

$$
\frac{d}{dD}\ln\frac{w}{1-w}
=-\beta N\big(\langle\rho\rangle_{\rm hi}-\langle\rho\rangle_{\rm lo}\big).
$$

Thus a large difference of conditional mean densities makes the change in weights sharp even at finite $L$. The table gives the equilibrium width $D_{10}-D_{90}$ and two independent seeds at each setting. The errors on $D_{\rm eq}$ and $\Delta F$ use ten time blocks per seed.

| $T$ | $L$ | $D_{\rm eq}$, seeds a / b | $\Delta F$, seeds a / b | Width, seeds a / b |
|---:|---:|:---|:---|:---|
|0.410|16|1.19534(57) / 1.19493(65)|8.77(14) / 8.81(13)|0.00832 / 0.00833|
|0.420|16|1.17904(44) / 1.17930(65)|7.58(15) / 7.48(13)|0.00886 / 0.00885|
|0.420|24|1.17633(23) / 1.17587(39)|9.80(17) / 9.59(20)|0.00395 / 0.00395|
|0.420|32|1.17509(32) / 1.17529(16)|12.31(24) / 12.78(18)|0.00223 / 0.00222|

At $T=0.420,L=16$ the two weight changes occur in $[1.17346,1.18232]$ and $[1.17368,1.18253]$. Each interval is about one eleventh as wide as the spacing between the plotted points. Thus the branches can nearly agree at both points without probing the narrow region of comparable weights. At $T=0.410$ the equal-height field is much closer to the scan point 1.20.

At $0.420$ both series show larger barriers and narrower weight changes as $L$ goes from 16 to 32. This is consistent with coexistence on these sizes. Three sizes do not establish asymptotic linear growth. In particular, the two $L=32$ barriers differ by 0.47, which is larger than either individual jackknife error.

**Checks on the new histograms.** In [the eight runs](xy_barriers.csv) the minimum overlap count ranges from 3233 to 5993. There are up to three breaks in the sampled bins, all outside the interval between peaks. For $L=24,32$ the lower window limits are $n=23,51$ respectively. The estimated mass in the lowest 2% of the covered bins at the susceptibility maximum is below $0.00006$ in all runs. This diagnostic does not bound the unmeasured tail.

Changing to equal integrated weights moves the barriers by less than 0.036. Varying the smoothing width between $0.004N$ and $0.012N$ (minimum one bin) at the same field changes them by up to 0.13. The two halves of a run differ by up to 0.45. Jackknife errors on $\Delta F$ range from 0.13 to 0.24 with ten blocks and from 0.07 to 0.23 with five. These checks leave sampling uncertainty, including the risk of slow equilibration. In comparison, the two WHAM solvers agree within $2.5\times10^{-9}$ in log weight on the full histograms, after matching the normalization.

### 5.4 Finite-time test of the scan protocol

To test this explanation directly, we used local Metropolis sweeps on $L=16$. Each sweep proposes uniform angles at all sites, then proposes toggling each occupation. At each field we discarded 10,000 sweeps and averaged over 100,000. Starting fully occupied and aligned, we visited $D=1.00,1.10,1.20,1.30$ and reversed the sequence, keeping the final configuration for the next point. At $T=0.420$ we also sampled $D=1.18$, chosen from the umbrella calculation. The **shifted** grid replaces 1.20 by 1.18 on both legs while keeping the sweep count fixed. The **added** grid includes both values and spends more time near the jump. We chose the proposals, initialization and grids for this test. These scans illustrate protocol dependence and need not match individual historical trajectories.

We compare the mean vacancy fractions on each leg at the same field. For each protocol we form $V_{\downarrow}-V_{\uparrow}$ within each of eight independent cycles. The standard error is the sample standard deviation of those eight differences divided by $\sqrt{8}$.

| $T$ | Grid | $D$ | $V_\uparrow$ | $V_\downarrow$ | Mean difference | Standard error |
|---:|:---|---:|---:|---:|---:|---:|
|0.410|coarse|1.20|0.1251|0.8891|+0.7640|0.0593|
|0.420|coarse|1.20|0.8754|0.8842|+0.0088|0.0061|
|0.420|shifted|1.18|0.2311|0.8640|+0.6329|0.0697|
|0.420|added|1.18|0.4961|0.8192|+0.3231|0.1005|
|0.420|added|1.20|0.8845|0.8845|0.0000|0.0002|

At $D=1.20$ on the coarse grid, the large difference at $0.410$ nearly disappears at $0.420$. Six of the eight differences at $0.420$ have magnitude below 0.002, with the other two about 0.041 and 0.031. Moving the visit to $1.18$ at the same sweep count gives a substantial difference in every cycle, ranging from 0.340 to 0.817. With both points included, the mean difference is again much larger at $1.18$ than at $1.20$. The full cycle totals are in [xy_ramps.csv](xy_data/xy_ramps.csv).

![Equilibrium vacancy fractions and differences between decreasing and increasing scans at L=16](xy_scan.png)

*Left, mean WHAM curves for the two seeds with the range between seeds shaded. Dotted lines mark $D=1.18$ and $1.20$. Right, open circles are the eight within-cycle differences per setting. Diamonds and bars show their mean and one standard error. The plot shows the added grid at $1.18$ only.*

The same finite system can exhibit a visible loop or very little lag depending on the field sampled. This gives a mechanism for losing visible hysteresis while the equilibrium histogram still shows two peaks. The test probes finite-time switching at $L=16$. It cannot assign the entire offset between endpoint estimates to the historical protocol.

### 5.5 What the original XY scan resolves

| $T$ | $L$ | Barriers in increasing $L$ | $s$ | $\alpha$ |
|---:|:---|:---|---:|---:|
|0.455|24, 32, 48|3.02(10), 3.20(29), 3.68(21)|+0.0274(96)|1.730(41)|
|0.460|24, 32, 48, 64|2.46(17), 2.65(19), 2.67(32), 2.59(44)|+0.0050(100)|1.556(52)|
|0.465|32, 48, 64|1.58(11), 1.14(26), 1.14(27)|−0.0161(85)|1.180(98)|

There are only one or two residual degrees of freedom per free fit. The $0.460$ slope changes to $-0.0011(137)$ for $L\ge32$. The $L=64$ half-run barriers there are 3.31 and 1.97. The largest-size drift and this fluctuation both matter. We withdraw $T_t^{\rm XY}=0.459(4)$ as a thermodynamic estimate. The **sampled crossover region** $0.455$–$0.465$, with $\mu_{\rm eq}\simeq-1.102$ at $0.460$, describes these finite sizes only. There is no calibrated confidence interval or bound on $T_t^{\rm XY}$ from these fits. We do not combine the two estimates or claim to have explained the entire 0.059 offset.

## 6. Comparison across $p$ and XY

To compare like sizes, restrict the original data to $L=24,32,48$ at the temperatures highlighted in the submission. Each free fit now has just one residual degree of freedom. The last two columns repeat the tests in Section 3 with a separate amplitude in each row and two degrees of freedom per fit.

| Model | $T$ | $\mu_{\rm eq}(48)$ | $s$ | $\alpha$ | $\chi^2$ at 1.52 | $\chi^2$ at 1.76 |
|:---|---:|---:|---:|---:|---:|---:|
|$p=6$|0.505|−1.04364|−0.0021(124)|1.495(80)|0.93|11.75|
|$p=7$|0.470|−1.09037|−0.0014(131)|1.595(85)|1.37|4.37|
|$p=8$|0.455|−1.11356|+0.0357(116)|1.789(39)|48.47|0.95|
|$p=8$|0.460|−1.10347|+0.0191(86)|1.653(42)|12.05|8.52|
|XY|0.455|−1.11121|+0.0274(96)|1.730(41)|25.80|0.53|
|XY|0.460|−1.10172|+0.0100(149)|1.564(68)|2.04|9.97|

On these sizes $1.76$ describes both $p=8$ and XY at $0.455$. At $0.460$ the XY fit favors $1.52$ and both fixed powers fit $p=8$ poorly. Restricting $p=8$ to these sizes gives a positive barrier slope even at $0.460$. The higher reference temperatures for 6 and 7 suggest a shift, but locating the respective upper BKT endpoints would require separate control of orientational order and of the barrier limit. A barrier trend alone does not distinguish a phase with algebraic correlations from clock locking.

At $T=0.460,L=48$, $p=12$ and XY have $\mu_{\rm eq}=-1.10170,-1.10172$ and barriers $2.49(23),2.67(32)$ respectively. At $\chi=24$ both bisections return the same midpoint to the displayed precision, $-1.1016494$, but the singlet gaps at scale 32 differ slightly (0.4921 and 0.4927). A single common Monte Carlo size at this temperature gives no $p=12$ exponent. For $p=5$ all archived runs have zero minimum overlap, so the barriers are excluded. A tensor invariant near six at scale 8 at $0.460$ is compatible with competition of five ordered states and a disordered state, but its subsequent drift leaves the $p=5$ phase boundaries unresolved. These comparisons do not establish common endpoint scaling for $p>4$ or XY.

## 7. Reproduction and limits

Run from the directory containing this file. The refit uses only Python's standard library. The tensor and histogram checks require NumPy and SciPy. Regenerating the figures requires Matplotlib.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 refit.py
python3 verify_pc002567.py
python3 dcs_fig6.py
python3 xy_barriers.py
python3 analyze_ramps.py --individual
python3 review_tables.py
python3 plot_checks.py
```

- `refit.py` checks the 20 archived fitted groups and `finite_size_fits.csv`. Use `--write` to regenerate the CSV. Each row lists its run identifiers. Models `linear`, `log` and `constant` fit the barrier. `power` fits the log susceptibility with free exponent, and `power_1.52`, `power_1.76` and `power_2.00` fix it. A blank reduced statistic means zero residual degrees of freedom. The fit with both $L$ and $\ln L$ is printed separately.
- `summary_results.json` preserves the posted values, with undefined `NaN` entries represented by JSON `null`. Names such as `dF_2bsig` in this historical file denote fitted slopes, with no inference of a limiting tension. `build_summary.py` is a utility for processing raw histogram files. Do not overwrite the archive with a subset of runs.
- `sym_gilt.py` and `sym_scan.py` implement the tensor calculations. `refit.py` prints the archived low-edge spectra used here. `verify_pc002567.py` checks small-torus partition functions, synthetic WHAM recovery and a Blume–Capel tensor example. Its optional `--samplers` test compiles both C++ programs with GCC and compares their mean densities on the small XY torus.
- [The XY data notes](xy_data/README.md) describe the new runs and the histograms. `xy_barriers.py --audit` additionally cross-checks the full-sample WHAM solutions against the original iterative implementation. For the four graph readings, `dcs_fig6.py` runs offline and can optionally check coordinates against a supplied copy of the linked PDF using PyMuPDF.
- `bash replay_xy.sh` recompiles the C++17 programs and regenerates the new XY samples serially in a fresh directory. Reanalysis from the supplied files is much faster. Random trajectories may differ with the compiler or math library.
- `review_tables.py` rebuilds the numerical rows from the archived data, derived XY histogram table and individual scan totals. It checks their order and rounding against this file. Use `--show` to print them.

A decision about the endpoint would need equilibrated larger lattices at more closely spaced temperatures, control of the orientation correlations and of tensor truncation, and a joint test of energy and density fluctuations to separate field mixing. No limiting $\Delta_h^t$, $\Delta_g^t$ or $c$ is inferred.

