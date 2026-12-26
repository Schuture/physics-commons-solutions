# PC-003394 · Broken-phase washout with a dynamical real singlet

## Result and scope

For the two-step $\mathbb Z_2$ family F2, **the unit-prefactor semiclassical model gives $W=1$ at $v_n/T_n=0.8875$ and $v_c/T_c=0.6197$**. These are two coordinates of one crossing. They apply locally along this family, with the assumptions below. The corresponding singlet mass input is $M_S=218.03$ GeV, outside the original scan. At 215 GeV, after restoring the missing matching terms, the sampled two-field bounce action bottoms out near 170, above our nucleation criterion of 140.

The calculation gives a gauge-fixing-independent *exponential estimate* and a conditional strength bound. Its normalization is assumed. The singlet fluctuation factor alone is about $7\times10^{-6}$ on the sphaleron near the crossing. The corresponding change in the bubble calculation is large, too. **The old constant-prefactor choices do not define an uncertainty interval.** Section 5 explains why we refrain from quoting a physical one-loop bound.

## 1. What is calculated

Keep a spatial $SU(2)$ field, a Higgs doublet $H_3$ and a real scalar $S_3$ with canonical kinetic terms. Hypercharge enters the matching, while the classical saddle calculation omits the spatial $U(1)$ field. Set $G=g_3^2$, measure distance in units $1/G$, and use $\varphi=\sqrt{2H_3^\dagger H_3}/g_3$ and $\sigma=S_3/g_3$. In units $G^3$ the potential for F2 is
$$
U=\tfrac12 y\varphi^2+\tfrac14 x\varphi^4+
  \tfrac12 y_S\sigma^2+\tfrac14 x_S\sigma^4+
  \tfrac14 x_{HS}\varphi^2\sigma^2 ,
\qquad
(x,x_S,x_{HS})=\frac{(\lambda_3,b_{4,3},a_{2,3})}{G},
\quad (y,y_S)=\frac{(m_3^2,\mu_{S,3}^2)}{G^2}.
$$
Write $v_\phi=\sqrt{-y/x}$, $w=\sqrt{-y_S/x_S}$. The phases of interest are $(0,w)$ and $(v_\phi,0)$. The strength variable $v/T=\sqrt{G/T}\,v_\phi$ is the tree-level modulus, equivalently the square root of the tree condensate jump in this normalization at coexistence. Its loop-level identification with a measured condensate would require further matching.

In the spherical ansatz, $\xi=Gv_\phi r$, $\varphi=v_\phi h$, $\sigma=v_\phi s$, and the gauge profile is $f$. With primes denoting $\xi$ derivatives, the static exponent is
$$
S_{\rm sph}=4\pi v_\phi\!\int_0^\infty\!\!d\xi\,
\left[4 f'^2+\frac{8f^2(1-f)^2}{\xi^2}+(1-f)^2h^2
+\frac{\xi^2}{2}(h'^2+s'^2)
+\frac{\xi^2}{v_\phi^4}\{U(v_\phi h,v_\phi s)-U(v_\phi,0)\}\right].
$$
We solve for stationary profiles with $f(0)=h(0)=s'(0)=0$, $(f,h,s)(\infty)=(1,1,0)$. The **rate per unit volume** used for the main results is
$$
\Gamma_0(T)=T^4\exp[-S_{\rm sph}(x,y,x_S,y_S,x_{HS})].
$$
This is the original LO prescription. No gauge parameter is used in the retained matching terms, the tree barrier, the saddle equations or the singlet determinant. The potential depends on the doublet through its norm and the action includes the gauge-field gradients. No gauge-fixed thermal Higgs expectation value is inserted. This argument applies at the specified truncation. It does not supply the missing fluctuation or real-time factors.

For F2 the solutions tested with zero and nonzero singlet seeds give $s=0$ on the sphaleron. Then $S_{\rm sph}=4\pi v_\phi E(x)$, with $E$ the integral above evaluated at $s=0$. This simplification follows from $y/v_\phi^2=-x$. The singlet is active in the transition, including its gradient in the two-field bounce. It also fluctuates about the sphaleron. The symmetric-phase singlet mass parameter $y_S$ is negative, so an expansion integrating out a positive, heavy singlet at the origin would not describe this history.

At the revised crossing at $T_n$,
$$
(x,y,x_S,y_S,x_{HS})=(0.36155,-0.71389,3.81986,-1.84544,6.46746),\qquad G/T_n=0.39888.
$$
Here $m_S^{\rm EW}/(2m_W)=1.5163$, $E=1.93701$, $S_{\rm sph}=34.204$ and $\Gamma_0/T_n^4=1.398\times10^{-15}$. The lowest singlet eigenvalue in units $(2m_W)^2$ is 1.31042 and 1.31044 at two radial resolutions. We also obtain zero negative modes in the fixed-angle radial Hessian and negative curvature along the noncontractible loop. This is a restricted stability test. We make no inference about the entire fluctuation spectrum from the radial count. See `data/checks.json` for seeds, eigenvalues and residuals at six temperatures during cooling. A separate sufficient singlet stability test in [radial_bound.md](radial_bound.md) gives a maximum weighted negative-potential integral of 0.255 (rounded up) against a limit of 1 over 33 sampled temperatures.

## 2. Mass matching and its sensitivity

F2 uses $a_2=2,\ b_4=1$ with four-dimensional portal $a_2 H^\dagger H S^2/2$. The tree input at $M_Z$ is $\mu_S^2=M_S^2-a_2v_0^2/2$. The parameter $M_S$ labels a tree input, without a loop-level pole-mass conversion. We keep the other input values in `dr_xsm.py` and use $\mu_{\rm 4D}=\pi T$, $\Lambda_3=T$ unless indicated.

We added the hard terms proportional to
$$
L_3=c+\ln(3T/\Lambda_3),\qquad
c=\tfrac12\left[\ln(8\pi/9)+\zeta'(2)/\zeta(2)-2\gamma_E\right]
=-0.34872273635 .
$$
Thus $L_3=0.74988955$ at the default scale. The old $\ln(\Lambda_3/T)$ term has been replaced. The coefficients below follow [Schicho, Tenkanen and Österman, Eqs. (4.40), (4.41), (4.43)](https://arxiv.org/pdf/2102.11145#page=33), with a cross-check against [Niemi, Schicho and Tenkanen, Eqs. (27), (29)–(31)](https://arxiv.org/pdf/2103.07467#page=7).

In this paragraph use **pre-temporal-reduction** couplings $G,G'=g_3'^2,\lambda=\lambda_{h,3},A=a_{2,3},B_4=b_{4,3}$ and $h,h',h''$ for the three Higgs–temporal portals. All have mass dimension one. The added mass-squared terms are
$$
\begin{aligned}
(4\pi)^2\delta m_3^2 &= L_3(C_{\rm SM}-A^2/2),\\
C_{\rm SM} &= \tfrac{39}{16}G^2+12Gh-6h^2+9G\lambda-12\lambda^2
-\tfrac5{16}G'^2-\tfrac98 GG'-2h'^2-3h''^2+3G'\lambda,\\
(4\pi)^2\delta\mu_{S,3}^2&=L_3\big[(3G+G')A-2A^2-6B_4^2\big].
\end{aligned}
$$
The default uses the code's hard-matched couplings and $h''=gg'T/2$. The `leading` check uses only leading couplings inside these coefficients, e.g. $A=a_2T$. At $M_S=215$ GeV and $T=123.475$ GeV the default adds $+74.58-240.34=-165.76$ GeV$^2$ to the Higgs mass squared and $-1720.00$ GeV$^2$ to the singlet mass squared.

For the $\Lambda_3$ check, the change of the temporal threshold relative to its value at $T$ is also included in $m_3^2$, following [Eq. (4.68)](https://arxiv.org/pdf/2102.11145#page=38). It is
$$
\frac{\ln(\Lambda_3/T)}{(4\pi)^2}
\left[-\tfrac34G^2+12Gh-6h^2-2h'^2-3h''^2\right].
$$
This cancels the $h,h',h''$ dependence of the scale slope. We keep the rest of the posted prescription fixed to isolate the requested correction. It uses one-loop 4D running, selected hard and temporal matching terms, and the bosonic logarithm multiplying the running of the thermal coefficients. It omits other finite pieces, including those associated with $L_f-L_b$, and other temporal thresholds. It is **partial matching**. No estimate of a 0.5 GeV finite-matching error is retained.

| Mass prescription | $T_c$ at 215 | $v_c/T_c$ at 215 | $M_S$ at $W_0=1$ | $T_n$ there | $v_c/T_c$ there | $v_n/T_n$ there |
|---|---:|---:|---:|---:|---:|---:|
| Old masses, control |132.390|0.5478|214.940|123.514|0.5565|0.8871|
| Restored, leading coefficients |125.322|0.8600|217.337|124.243|0.6066|0.8874|
| Restored, matched coefficients |123.475|0.9297|218.032|124.424|0.6197|0.8875|
| Matched, $\Lambda_3=T/2$ |117.096|1.1649|220.880|125.433|0.6606|0.8878|
| Matched, $\Lambda_3=2T$ |131.178|0.5990|215.255|123.443|0.5639|0.8871|

All masses and temperatures in tables are in GeV. Columns headed “there” refer to the re-solved crossing in each row. The 3D scale scan moves the mass appreciably, even though the required nucleation strength changes little. It measures prescription sensitivity. It carries no coverage probability. `data/variations.json` also varies the 4D scale separately.

## 3. Critical temperature, nucleation and cooling

At coexistence we solve $y/\sqrt{x}=y_S/\sqrt{x_S}$ with both masses squared negative and $x_{HS}>2\sqrt{x x_S}$. The free-energy difference in dimensionless units is $\Delta U=U(0,w)-U(v_\phi,0)=y^2/(4x)-y_S^2/(4x_S)$, positive on cooling through $T_c$.

For the bubble set $z=\sqrt{-y}\,Gr$, $(u,j)=(\varphi,\sigma)/v_\phi$, $a=x_{HS}/(2x)$, $b=x_S/x$, $d=y_S/y$ and $j_f=\sqrt{d/b}$. The dimensionless action relative to the singlet phase is
$$
B=\frac{4\pi\sqrt{-y}}{x}\int_0^\infty z^2 dz\left[
\tfrac12(u'^2+j'^2)+\tfrac14u^2(u^2-2)+\tfrac b4(j^2-j_f^2)^2+
\tfrac a2u^2j^2\right].
$$
Here primes denote $z$ derivatives. Both derivatives vanish at the origin and $(u,j)\to(0,j_f)$ at large $z$. We use the **high-temperature crossing $B(T_n)=140$ with $dB/dT>0$**, the proxy actually used in the posted F2 code. We do not identify this with an exact probabilistic nucleation or percolation criterion. Supplementary `frozen_beta_proxy` entries retain the old percolation estimate for comparison only. They never set the start of washout.

`two_step.py` solves the coupled radial equations by adaptive collocation. The acceptance checks include a nontrivial monotone profile, the virial relation $K+3V=0$ and, at a reported crossing, a negative lowest radial eigenvalue and a positive next one. At the unit-prefactor crossing $(K+3V)/B=5.2\times10^{-8}$, the first two radial eigenvalues in $z$ units are $-0.0432,+1.224$, and $dB/dT=17.568$ GeV$^{-1}$ from differentiating the on-shell action. Differencing two new bounces gives the same slope to the displayed precision.

**What happens to the old points?** `bounce_check.py` samples 51 temperatures from 25 GeV to $d/\sqrt b=0.88$ on the high-temperature side and locally refines the minimum. The following are numerical minima on the branch searched, with the sample values, gradients and checks in `data/bounce_check.json`.

| $M_S$ | $T_c$ | $T$ at minimum | $B_{\min}$ | Resolved $T_n$ |
|---:|---:|---:|---:|---:|
|214.0|120.54|82.38|219.99|—|
|214.5|122.02|84.43|193.63|—|
|215.0|123.47|86.61|170.32|—|
|215.5|124.91|88.92|149.61|—|
|216.0|126.33|91.40|131.15|101.81|

At 215 GeV a separate path-deformation initialization and solve in the original radial units gives $B=170.318865$ at the minimum. The upper end of the scan has $B=591.1$ at 116.43 GeV. Continuing to $d/\sqrt b=0.91$ gives $B=1020.2$ at 118.69 GeV. Closer to coexistence a dilation bound gives $B>153.3$ whenever $0.91\le d/\sqrt b<1$, $a/\sqrt b\ge2.6$ and $\sqrt{-y}/x\ge2.15$. See [the bound and rational certificate](radial_bound.md) and `data/branch_checks.json` for the sampled coupling tests. A dash means that the search did not resolve a crossing. We assign neither a nucleation temperature nor a washout number in those cases. We do not exclude other branches or infer cosmological trapping from this scan.

We assume radiation domination, $dT/dt=-HT$, constant $g_*=107.75$, $H=\sqrt{4\pi^3g_*/45}\,T^2/(1.22\times10^{19}\ {\rm GeV})$, and a fluid element starting in the broken phase at $T_n$ with no reheating. In the convention of [Li et al., Eqs. (4.3), (4.10)–(4.11)](https://arxiv.org/pdf/2506.01585#page=34), the surviving fraction is $e^{-W}$. With $2N_\rho=39/2$ our integral is
$$
W=\int_{T_f}^{T_n} F(T)\,dT,\qquad F(T)=\frac{2N_\rho}{H(T)}\frac{\Gamma(T)}{T^4},
\qquad T_f=\max(20\ {\rm GeV},0.3T_n).
$$
This is washout for that cooling history. Bubble growth, a distribution of passage times and reheating are outside it. In particular $W=1$ means a factor $e^{-1}$ of survival.

## 4. Recomputed bounds and numerical checks

### 4.1 Isolating the quadrature change

At the *posted* $T_n$ and with the *old* masses, uniform 28-point Simpson integration misses the boundary layer. The table uses $T=T_n-(T_n-T_f)t^2$ for the new Simpson grids of $n$ intervals in $0\le t\le1$, including the Jacobian $2(T_n-T_f)t$. The last row is an independent 16-point Gauss–Legendre rule **on each interval in temperature** split at 1, 3, 7, 15 and 30 GeV below $T_n$.

| $W_0$ calculation | 214.5, $T_n=117.354306$ | 215.0, $124.197675$ | 215.5, $129.056091$ |
|---|---:|---:|---:|
| Old uniform 28 points, replay |0.000721798|4.412084|4118.44|
| $n=32$ |0.000440597|2.439785|1994.4455|
| $n=64$ |0.000440295|2.437590|1991.9074|
| $n=128$ |0.000440278|2.437469|1991.7712|
| $n=256$ |0.000440277|2.437462|1991.7630|
| $n=512$ |0.000440277|2.437461|1991.7624|
| $n=1024$ |0.000440277|2.437461|1991.7624|
| Gauss–Legendre |0.000440277|2.437461|1991.7624|

Repeating the old two-point interpolation in $\ln W_0$ gives $v_n/T_n=0.88706$, $v_c/T_c=0.55500$. Solving $B=140$ and $\ln W_0=0$ simultaneously with old masses gives $0.88713,0.55646$. This small difference is distinct from the substantial *matching* change in Section 2. `data/controls.json` covers all 11 distinct posted histories with an integral, including F1 and the scale checks. It separates the legacy replay, grid-only change, co-located profile meshes and re-solved $T_n$.

### 4.2 Restored masses

| F2 $M_S$ | $T_c$ | $T_n$ | $v_c/T_c$ | $v_n/T_n$ | $S_{\rm sph}(T_n)$ | $W_0$ |
|---:|---:|---:|---:|---:|---:|---:|
|216.0|126.325|101.810|0.8315|1.6122|62.024|$1.23\times10^{-12}$|
|216.5|127.721|110.234|0.7815|1.3412|51.634|$3.60\times10^{-8}$|
|217.0|129.100|115.893|0.7304|1.1631|44.798|$3.05\times10^{-5}$|
|217.5|130.462|120.392|0.6778|1.0200|39.300|0.006794|
|218.0|131.807|124.197|0.6233|0.8951|34.499|0.74968|
|218.03234|131.893|124.424|0.6197|0.8875|34.204|1.00000|
|218.1|132.074|124.895|0.6121|0.8716|33.592|1.8180|
|218.5|133.136|127.516|0.5661|0.7805|30.086|55.52|
|219.0|134.451|130.464|0.5050|0.6708|25.866|3338.37|

On this branch the stronger transitions have lower $M_S$. In the immediate neighborhood of the crossing, $M_S=218.01234,218.05234$ gives $W_0=0.837,1.194$, respectively. Thus $W_0\le1$ corresponds locally to strengths **above** the values at the crossing. The critical and nucleation ratios differ because the fields evolve between $T_c$ and $T_n$.

The integrand at the crossing changes by a factor $e$ on a local scale of 0.794 GeV. The first 1, 3 and 5 GeV of cooling account for 71.0%, 97.5% and 99.77% of $W_0$. Changing the cutoff from $0.3T_n$ to $0.5T_n$ changes this integral by less than $10^{-8}$ relatively. The high-temperature theory is used far below the transition only to test the numerical tail. The constant-$\eta_y$ approximation, with $\eta_y=T_n y'(T_n)$ and $T/H$ fixed at nucleation, gives $W_0=1.00582$ here. We withdraw the earlier 0.4% accuracy claim.

| Re-solved grid | $M_S$ | $T_n$ | $v_c/T_c$ | $v_n/T_n$ |
|---|---:|---:|---:|---:|
|32|218.032242|124.423723|0.619738|0.887494|
|64|218.032335|124.424375|0.619728|0.887472|
|128|218.032341|124.424411|0.619727|0.887471|
|512|218.032341|124.424413|0.619727|0.887471|
|1024|218.032341|124.424413|0.619727|0.887471|
|Gauss–Legendre, tighter spatial solves|218.032341|124.424413|0.619727|0.887471|

The solver tabulates $E(x)$ at 33 points in $[0.25,0.5]$ using 72 Chebyshev intervals to $\xi=30$ and interpolates by cubic spline. The last row uses 65 points, 96 intervals to $\xi=36$, and tightens the bubble tolerance from $3\times10^{-7}$ to $10^{-8}$ with six more radial units in the tail. The 512-interval Simpson and Gauss–Legendre values each agree with 1024-interval integration within $3\times10^{-8}$ relatively across the reported thermal rows in `controls`, `central`, `thresholds` and `variations`, for fixed profiles and endpoints. A further direct test re-solves the sphaleron at each temperature without the $E(x)$ spline. Uniform steps of 0.25, 0.125 and 0.0625 GeV in the first 16 GeV give $W_0=1.0000552,\ 1.0000035,\ 1.0000002$, respectively, including the small tail. These are numerical checks only. The theoretical assumptions dominate.

### 4.3 Prefactor examples only

For comparability we also re-solve the posted alternatives. Define $Z=N_{\rm tr}^3\,8\pi^2 N_{\rm rot}^3$ using the $v_\phi$ convention in `washout.example_Z`. For the rows labelled $Zk$, replace $\Gamma_0$ by $kZ(v/T)^6\Gamma_0$. The HTL example uses $k=1$ and a further factor $(G/T)^2/(\sigma_{\rm el}/T)$ with the conductivity model in `washout.py`. These are **assumed total prefactors** with no calculated singlet correction folded into the histories. We use $\mu_{\rm 4D}=\pi T$ throughout this table.

| F2 example at $W=1$ | $M_S$ | $T_c$ | $T_n$ | $v_c/T_c$ | $v_n/T_n$ |
|---|---:|---:|---:|---:|---:|
| Unit |218.032|131.893|124.424|0.6197|0.8875|
| $Z$, $k=10^{-4}$ |218.064|131.977|124.644|0.6162|0.8801|
| $Z$, $k=10^{-2}$ |217.477|130.400|120.206|0.6803|1.0260|
| $Z$, $k=1$ |216.985|129.058|115.740|0.7320|1.1679|
| HTL example |217.161|129.539|117.434|0.7137|1.1144|

For the original $2\pi T$ scale example the new $k=1$ crossing is $M_S=216.723$, $v_c/T_c=0.7357$, $v_n/T_n=1.1688$. It is recorded separately in `data/variations.json`. The old near-crossing $W=1.07$ is superseded. The F1 check ($a_2=1.5,b_4=0.5$) gives the unit crossing $M_S=190.968$, $v_c/T_c=0.5958$, $v_n/T_n=0.8935$. `data/thresholds.json` includes all five prescriptions for F1, F2 and the old-mass F2 control, plus the other illustrated washout tolerances. By linearity in $k$, e.g. $W_{Z1}=100$ is the same point as $W_{Z0.01}=1$.

## 5. Singlet loop and the limits of a prefactor correction

### 5.1 The actual F2 determinant

At $s=0$ the $S$ fluctuation decouples at quadratic order. In $\xi$ units, let $M^2(\xi)=y_S/v_\phi^2+x_{HS}h^2(\xi)/2$, $m=M(\infty)$ and $U_1=M^2-m^2$. The renormalized quantity is
$$
D_s=-\ln\kappa_S=\frac12\ln\frac{\det(-\nabla^2+M^2)}{\det(-\nabla^2+m^2)}
=-\frac m2\int \xi^2 U_1\,d\xi+
\sum_{\ell=0}^{\infty}(\ell+\tfrac12)
\big[\ln R_\ell-(\ln R_\ell)_{\rm Born\,1}\big].
$$
$R_\ell$ is the large-radius ratio of regular radial solutions with and without $U_1$, normalized identically at the origin. We subtract the linear response of each log and restore the 3D dimensionally regularized tadpole $-m/(4\pi)$, using the radial determinant method of [Dunne and Kirsten](https://arxiv.org/abs/hep-th/0607066). The singlet mass squared is locally negative in the core, but the fluctuation operator has positive lowest eigenvalue at the tested points. Replacing $M^2$ by its absolute value in a local cubic potential would change the problem.

| Background at $T_n$ | $D_s$ | $\kappa_S$ |
|---|---:|---:|
| Posted masses and $T_n$, 214.5 |11.75721|$7.83\times10^{-6}$|
| Posted masses and $T_n$, 215.0 |11.84116|$7.20\times10^{-6}$|
| Old-mass direct $W_0=1$ crossing |11.83419|$7.25\times10^{-6}$|
| Restored-mass $W_0=1$ crossing |11.85562|$7.10\times10^{-6}$|

`singlet_loop.py` uses spectral interpolation of the Higgs profile and a subtracted Riccati equation. For the partial-wave tail it fits powers $(\ell+1/2)^{-2,-4,-6}$ and sums them with the Hurwitz zeta function. The leading coefficient independently follows from the second Born term, $-\int \xi^3 U_1^2\,d\xi/8$. At the restored crossing the fitted and integrated coefficients are both $-3.12036$. The tadpole is $+13.13476$, the subtracted sum through $\ell=256$ is $-1.26700$, and the remaining tail is $-0.01214$. Varying $(N_{\rm profile},R,n_{\rm radial},\ell_{\max})$ from $(72,24,1200,64)$ to $(112,36,5760,256)$ changes $D_s$ from 11.85561 to 11.85562. With the coarser spectral profile sampled on its radial mesh, the original Gelfand–Yaglom routine gives 11.85597. The tables use the refined values.

As a check on both the finite subtraction and the radial discretization, `crosschecks.py` uses independently solved adaptive profiles, transfer matrices on a log-radius mesh and the single asymptotic subtraction of [Dunne and Kirsten, Eq. (1.9)](https://arxiv.org/pdf/hep-th/0607066#page=4). Extrapolating 4096 and 8192 steps yields $D_s=11.855621$, compared with $11.855620$ above. The analogous bubble block agrees within $3\times10^{-6}$ (`data/crosschecks.json`).

### 5.2 What would have to shift with it?

To test consistency, multiply just the $S,S$ block contribution to the 3D effective action by a bookkeeping parameter $\epsilon$. We report **derivatives at zero**, denoted by dots. On the two homogeneous axes the singlet masses in $G$ units obey $m_e^2=y_S+x_{HS}v_\phi^2/2$ and $m_f^2=-2y_S$. The block contributes $-M_S^3(\varphi,\sigma)/(12\pi)$ to the dimensionless potential, where here $M_S^2(\varphi,\sigma)=y_S+3x_S\sigma^2+x_{HS}\varphi^2/2$. Differentiating the minimum and coexistence conditions gives
$$
\left.\frac{\dot v_\phi}{v_\phi}\right|_T=\frac{x_{HS}m_e}{16\pi(-y)},\qquad
\left.\frac{\dot w}{w}\right|_T=\frac{3x_S}{4\pi m_f},\qquad
\dot T_c=-\frac{(m_e^3-m_f^3)/(12\pi)}{d\Delta U/dT}\bigg|_{T_c}.
$$
For nucleation, we evaluate the same block on the *inhomogeneous* stationary bubble relative to the false vacuum. In $z$ units its mass squared is $-d+3bj^2+au^2$, approaching $2d$. Denote the half log determinant ratio by $D_b^{SS}$. First variations of the classical action with respect to the stationary profiles vanish. Thus at fixed mass input
$$
\dot T_n=-D_b^{SS}/B'(T_n),\qquad
\dot{\ln W_0}=-\langle D_s\rangle_{F_0}
+\frac{F_0(T_n)-0.3 F_0(T_f)}{W_0}\dot T_n .
$$
The brackets denote a normalized average with weight $F_0\,dT$. The on-shell determinant already includes the action change from the local singlet effective potential at this order. Adding a second exponent change by inserting the shifted minimum into the classical action would double count part of it.

At the restored crossing $\dot v_\phi/v_\phi=0.528$ at $T_c$ and $0.384$ at $T_n$. We find $\dot T_c=-1.86$ GeV, $D_b^{SS}=315.52$, $\dot T_n=-17.96$ GeV, $\langle D_s\rangle=11.877$ and $\dot{\ln W_0}=-34.26$ at fixed $M_S$. The $S,S$ factor in the bubble action **exceeds the tree action 140**. With both constraints differentiated, $d\ln W_0/dM_S=8.884$ GeV$^{-1}$ along the tree nucleation curve, so the local response of the crossing is $\dot M_S=+3.86$ GeV. `loop_response.py` checks the derivatives by small symmetric displacements including re-minimization. These coefficients should not be extrapolated to $\epsilon=1$.

In particular the bubble has a nonzero off-diagonal scalar Hessian $x_{HS}\varphi\sigma$. Factoring out the $S,S$ block leaves a coupled contribution (the Schur complement) which could change these estimates substantially. We have not computed that remainder, the gauge–Higgs determinant or the real-time prefactor. The large response precludes a controlled extrapolation on this evidence. We give no loop-improved physical strength bound.

## 6. What the comparison means

For a unit prefactor and $W_0\le 1$, the local F2 thresholds are 11.3% below unity at nucleation and 38.0% below unity at coexistence. The gap $T_c-T_n=7.47$ GeV is essential to this distinction. A rule phrased only in terms of $v_c/T_c$ does not specify how much washout occurs after nucleation.

**Comparison at the same washout tolerance.** There is no unique prescription for keeping a two-step thermal history fixed when the singlet is removed. For an explicit comparison, take the original minimal $SU(2)$–Higgs potential $y_m\varphi^2/2-q\varphi^3/2+x_m\varphi^4/4$, with the leading gauge cubic $q=1/(8\pi)$ and constant $x_m$. Match its $T_c$, $G(T)/T$, expansion history and thermal mass *drift* to the F2 crossing by choosing
$$
y_m(T)=\frac{q^2}{2x_m}+y_{\rm F2}(T)-y_{\rm F2}(T_c).
$$
This illustrative EFT trajectory uses the same $B=140$, unit prefactor and $W_0=1$ criteria. It is not the result of integrating the tachyonic singlet out of F2.

| Trajectory | $x(T_c)$ | $T_c$ | $T_n$ | $v_c/T_c$ | $v_n/T_n$ |
|---|---:|---:|---:|---:|---:|
| Minimal EFT reference |0.03092|131.893|131.762|0.8124|0.9519|
| Light-singlet F2 |0.36205|131.893|124.424|0.6197|0.8875|
| F2 minus reference | | | |$-0.1927$|$-0.0644$|

In `minimal_reference.py` the reduced bounce has potential $\alpha u^2/4-u^3/2+u^4/4$, $\alpha=2x_m y_m/q^2$, $u=x_m\varphi/q$, and $B=q\widehat B(\alpha)/x_m^{3/2}$. We determine $x_m$ from $B=140$ and solve for $\alpha$ at $W_0=1$. The faster variation of the minimal rate near $T_n$ motivates $T=T_n-0.7T_n t^3$ for this reference. Mapped infinite-radius profiles with 512 Simpson intervals and finite-radius profiles with composite Gauss–Legendre quadrature agree to the shown precision (`data/minimal_reference.json`). This comparison includes the different transition mechanisms and supercooling histories.

**Literature benchmark.** When the extra field is heavy the minimal $SU(2)$–Higgs EFT is relevant. [Annala, Rummukainen and Tenkanen](https://arxiv.org/abs/2506.04939) give a sufficient freeze-out condition $x(T_c)\lesssim0.025$, corresponding to a condensate jump $v_c/T_c\gtrsim1.33$. Here $x(T_c)=0.3621$ and the tree $v_c/T_c$ at $W_0=1$ is numerically 0.71 below 1.33. This difference compares distinct observables, accuracy and preservation criteria. It cannot be interpreted as a 0.71 shift caused solely by retaining a light scalar. The minimal result uses freeze-out before percolation. Our model permits finite washout and has a tree barrier between two different phases. A large $x$ alone does not rule it out. The supplemental minimal-EFT fixed-action comparison (`data/benchmarks.json`) gives $x=0.02575$ with the different proxy $S_{\rm sph}=39$ and the original minimal nucleation curve.

The earlier [triplet sphaleron calculation](https://arxiv.org/abs/2307.04713) concerns a static energy. The present thermal example concerns a real singlet. Neither the rate with a dynamical triplet nor a universal light-to-heavy conversion is established here.

## 7. Reproduction

Run from this folder with Python 3, NumPy and SciPy (tested with 3.10.19, 2.2.6 and 1.15.3).

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 bounce_check.py
python3 run_revision.py
python3 loop_response.py
python3 minimal_reference.py
python3 crosschecks.py
python3 radial_bound.py
python3 branch_checks.py
```

- `dr_xsm.py` implements the thermal map. `two_step.py` and `washout.py` use it for the history and rate. `sphaleron_3d.py` supplies the original profile solver.
- `data/posted_inputs.json` preserves the original input temperatures for the isolated quadrature check. No old washout value is an input. `run_revision.py` accepts individual groups `controls`, `central`, `thresholds`, `variations` and `checks`, each writing its own JSON file under `data/`. `bounce_check.py` and `loop_response.py` write `bounce_check.json` and `singlet_loop.json`.
- The ancillary dimensionless studies and benchmark gates are retained separately. Run `python3 benchmarks_and_gates.py`, `python3 physics_scans.py` and `python3 followup_scans.py` for the corresponding JSON files. Those studies use the generic `bounce_3d.py` and include fixed-action and one-step tests. They are not inputs to the F2 histories, their singlet loop checks or the revised washout thresholds. A null in the ancillary tables marks an unavailable calculation.
