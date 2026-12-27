# PC-003394 · Broken-phase washout with a dynamical real singlet

## Result and scope

For the two-step $\mathbb Z_2$ family F2, **the tree-level thermal history with the unit-prefactor rate prescription $\Gamma_0/T^4=e^{-S_{\rm sph}}$ gives $W_0=1$ at $v_n/T_n=0.8875$ and $v_c/T_c=0.6197$**. These are two coordinates of one crossing. They apply locally along this family, with the assumptions below. The corresponding singlet mass input is $M_S=218.03$ GeV, outside the original scan. At 215 GeV, after restoring the missing matching terms, the sampled two-field bounce action bottoms out near 170, above our nucleation criterion of 140.

This is a **conditional tree-level, unit-prefactor estimate**, not a physical washout bound. The calculation gives a gauge-fixing-independent classical exponent at the specified truncation, while the rate prefactor is assumed and the uncontrolled singlet one-loop terms are large: at the revised crossing $-\ln\kappa_S=11.86$ ($\approx 11.9$, $\kappa_S=7.10\times10^{-6}$) on the sphaleron, and the singlet $S,S$-block determinant on the bubble is $D_b^{SS}=315.52$ against a tree-level bounce action of $B=140$. **The earlier $M_S\in[214.0,215.5]$ GeV values ($v_n/T_n\ge 0.902$, $v_c/T_c\ge 0.560$) and constant-prefactor $\kappa$ range as an uncertainty interval are withdrawn.** Section 5 explains why we refrain from quoting a physical one-loop washout bound.

Two changes affect the earlier result differently. First, resolving the washout integral with the posted masses moves $v_n/T_n$ from 0.902 to about 0.887. Second, restoring the mass terms moves the crossing to a different thermal history with a higher critical strength. For comparison, the minimal EFT trajectory in Section 6 gives $v_n/T_n=0.9519$ and $v_c/T_c=0.8124$ with the same washout tolerance.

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

Use the spherical sphaleron at the midpoint of the noncontractible loop, in the normalization of [Li et al., Appendix A](https://arxiv.org/pdf/2506.01585#page=51) with $v_\phi=\sqrt{2}\,v_3$. One regular-gauge representation uses $\mathcal U=i\hat r^a\tau^a$ (Pauli matrices) and $D_i=\partial_i-i g_3 A_i$. In terms of $\xi=Gv_\phi r$ the fields are
$$
H_3=\frac{g_3 v_\phi}{\sqrt 2}h(\xi)\mathcal U\binom{0}{1},
\qquad A_i=-\frac{i}{g_3}f(\xi)(\partial_i\mathcal U)\mathcal U^{-1},
\qquad S_3=g_3v_\phi s(\xi).
$$
With primes denoting $\xi$ derivatives, the static exponent above the broken vacuum is
$$
S_{\rm sph}=4\pi v_\phi\!\int_0^\infty\!\!d\xi\,
\left[4 f'^2+\frac{8f^2(1-f)^2}{\xi^2}+(1-f)^2h^2
+\frac{\xi^2}{2}(h'^2+s'^2)
+\frac{\xi^2}{v_\phi^4}\{U(v_\phi h,v_\phi s)-U(v_\phi,0)\}\right].
$$
The profiles obey $f(0)=h(0)=s'(0)=0$, $(f,h,s)(\infty)=(1,1,0)$. We vary all three profiles. In particular,
$$
s''+2s'/\xi=(y_S/v_\phi^2+x_{HS}h^2/2+x_Ss^2)s .
$$
The **rate per unit volume** used for the main results is
$$
\Gamma_0(T)=T^4\exp[-S_{\rm sph}(x,y,x_S,y_S,x_{HS})].
$$
This is the original LO prescription, using the dimensional estimate of [Li et al., Eq. (4.14)](https://arxiv.org/pdf/2506.01585#page=37). We use their response rate $\Gamma_{\rm sph}$, with $\Gamma_{\rm diff}=2\Gamma_{\rm sph}$ in their convention (footnote 29). No gauge parameter is used in the retained matching terms, the tree barrier, the saddle equations or the singlet determinant. The potential depends on the doublet through its norm and the action includes the gauge-field gradients. No gauge-fixed thermal Higgs expectation value is inserted. This argument applies at the specified truncation. It does not supply the missing fluctuation or real-time factors.

For F2 the solutions tested with zero and nonzero singlet seeds give $s=0$ on the sphaleron. Then $S_{\rm sph}=4\pi v_\phi E(x)$, with $E$ the integral above evaluated at $s=0$. This simplification follows from $y/v_\phi^2=-x$. The singlet is active in the transition, including its gradient in the two-field bounce. It also fluctuates about the sphaleron. The symmetric-phase singlet mass parameter $y_S$ is negative, so an expansion integrating out a positive, heavy singlet at the origin would not describe this history.

At the revised crossing at $T_n$,
$$
(x,y,x_S,y_S,x_{HS})=(0.36155,-0.71389,3.81986,-1.84544,6.46746),\qquad G/T_n=0.39888.
$$
The electroweak-phase singlet curvature gives $m_S^{\rm EW}/T_n=(G/T_n)\sqrt{y_S+x_{HS}v_\phi^2/2}=0.850$, well below the first nonzero bosonic Matsubara frequency in these units, $2\pi$. We find $m_S^{\rm EW}/(2m_W)=1.5163$, $E=1.93701$, $S_{\rm sph}=34.204$ and $\Gamma_0/T_n^4=1.398\times10^{-15}$, or $\Gamma_0(T_n)=3.3503\times10^{-7}$ GeV$^4$. [The rate table](tables.md) gives six points during cooling. The lowest singlet eigenvalue in units $(2m_W)^2$ is 1.31042 and 1.31044 at two radial resolutions. We also obtain zero negative modes in the fixed-angle radial Hessian and negative curvature along the noncontractible loop. This is a restricted stability test. We make no inference about the entire fluctuation spectrum from the radial count. See `data/checks.json` for seeds, eigenvalues and residuals at six temperatures during cooling. A separate sufficient singlet stability test in [radial_bound.md](radial_bound.md) gives a maximum weighted negative-potential integral of 0.255 (rounded up) against a limit of 1 over 33 sampled temperatures.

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
The default uses the hard-matched couplings in the code and $h''=gg'T/2$. The `leading` check uses only leading couplings inside these coefficients, e.g. $A=a_2T$. At $M_S=215$ GeV and $T=123.475$ GeV the default adds $+74.58-240.34=-165.76$ GeV$^2$ to the Higgs mass squared and $-1720.00$ GeV$^2$ to the singlet mass squared.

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

All masses and temperatures in tables are in GeV. Columns headed “there” refer to the re-solved crossing in each row. The 3D scale scan moves the mass appreciably, even though the required nucleation strength changes little. It measures prescription sensitivity. It carries no coverage probability. `data/variations.json` also varies the 4D scale separately. At the default 3D scale, varying $\mu_{\rm 4D}/T$ from $\pi/2$ to $2\pi$ moves the unit crossing from $M_S=218.118$ to $217.802$ GeV and $v_c/T_c$ from 0.6166 to 0.6221.

`crosschecks.py` recombines the hard and temporal coefficients in a second form. For example the $G^2$ coefficient of $-\ln(\Lambda_3/T)$ becomes $51/16$ after temporal reduction. Using an independent finite difference of $\zeta$ for $c$, the resulting additive shifts agree with the implementation within $2\times10^{-9}$ GeV$^2$ at four temperatures and all three 3D scales.

## 3. Critical temperature, nucleation and cooling

At coexistence we solve $y/\sqrt{x}=y_S/\sqrt{x_S}$ with both masses squared negative and $x_{HS}>2\sqrt{x x_S}$. The free-energy difference in dimensionless units is $\Delta U=U(0,w)-U(v_\phi,0)=y^2/(4x)-y_S^2/(4x_S)$, positive on cooling through $T_c$.

At the revised $W_0=1$ input we checked the tree electroweak minimum against the singlet minimum at zero temperature. The electroweak minimum is deeper, since $(M_h^2/2)^2/\lambda_0>(\mu_S^2)^2/b_4$, and $a_2>2\sqrt{\lambda_0 b_4}$ makes a mixed extremum a saddle. In the thermal map the origin loses stability in the singlet direction at 147.090 GeV and the Higgs mass parameter changes sign at 140.388 GeV. This second zero is at the origin. The Higgs curvature at $(0,w)$, $y+x_{HS}w^2/2$, stays positive on a 129-point grid from the first zero to $T_n$ and is 0.8484 at $T_n$. A mixed stationary point with both fields nonzero has negative Hessian determinant $\varphi^2\sigma^2(4xx_S-x_{HS}^2)$ in this regime. These checks on the two-step interpretation are in `data/branch_checks.json`.

For the bubble set $z=\sqrt{-y}\,Gr$, $(u,j)=(\varphi,\sigma)/v_\phi$, $a=x_{HS}/(2x)$, $b=x_S/x$, $d=y_S/y$ and $j_f=\sqrt{d/b}$. The dimensionless action relative to the singlet phase is
$$
B=\frac{4\pi\sqrt{-y}}{x}\int_0^\infty z^2 dz\left[
\tfrac12(u'^2+j'^2)+\tfrac14u^2(u^2-2)+\tfrac b4(j^2-j_f^2)^2+
\tfrac a2u^2j^2\right].
$$
Here primes denote $z$ derivatives. Both derivatives vanish at the origin and $(u,j)\to(0,j_f)$ at large $z$. We use the **high-temperature crossing $B(T_n)=140$ with $dB/dT>0$**, the proxy actually used in the posted F2 code. We do not identify this with an exact probabilistic nucleation or percolation criterion. Supplementary `frozen_beta_proxy` entries retain the old percolation estimate for comparison only. They never set the start of washout.

`two_step.py` solves the coupled radial equations by adaptive collocation. The acceptance checks include a nontrivial monotone profile, the virial relation $K+3V=0$ and, at a reported crossing, a negative lowest radial eigenvalue and a positive next one. At the unit-prefactor crossing $(K+3V)/B=5.2\times10^{-8}$, the first two radial eigenvalues in $z$ units are $-0.0432,+1.224$, and $dB/dT=17.568$ GeV$^{-1}$ from differentiating the on-shell action. Differencing two new bounces gives the same slope to the displayed precision.

**What happens to the old points?** `bounce_check.py` samples 51 temperatures from 25 GeV to $d/\sqrt b=0.88$ on the high-temperature side and locally refines the minimum. The table gives numerical minima on the branch searched. The sampled actions, slopes and checks are in `data/bounce_check.json`.

| $M_S$ | $T_c$ | $T$ at minimum | $B_{\min}$ | Resolved $T_n$ |
|---:|---:|---:|---:|---:|
|214.0|120.54|82.38|219.99|—|
|214.5|122.02|84.43|193.63|—|
|214.667|122.51|85.14|185.55|—|
|215.0|123.47|86.61|170.32|—|
|215.5|124.91|88.92|149.61|—|
|216.0|126.33|91.40|131.15|101.81|

At 215 GeV a separate path-deformation initialization and solve in the original radial units gives $B=170.318865$ at the minimum. The upper end of the scan has $B=591.1$ at 116.43 GeV. Continuing to $d/\sqrt b=0.91$ gives $B=1020.2$ at 118.69 GeV. Closer to coexistence a dilation bound gives $B>153.3$ whenever $0.91\le d/\sqrt b<1$, $a/\sqrt b\ge2.6$ and $\sqrt{-y}/x\ge2.15$. See [the bound and rational certificate](radial_bound.md) and `data/branch_checks.json` for the sampled coupling tests. A dash means that the search did not resolve a crossing. We assign neither a nucleation temperature nor a washout number in those cases. We do not exclude other branches or infer cosmological trapping from this scan.

`refit_inputs.py` repeats the search for all 11 model and scale choices that had washout values in the posting. It brackets a zero of $dB/dT$ on a separate 22-point grid and checks the slope by finite differences. At the three reviewed masses, the minimum actions agree with direct minimization within $10^{-6}$. Of the 11 inputs only F1 at 190 GeV resolves the high-temperature crossing in this search, with $T_n=116.311$ GeV and $W_0=4.90\times10^{-7}$. All the results, including null entries for unresolved histories, are in `data/refit_inputs.json`.

The fixed-mass test also illustrates scale sensitivity. At 215 GeV, leading coefficients give $B_{\min}=157.72$ at $\Lambda_3=T$. With matched coefficients at $T/2$ and $2T$ the minima are 217.49 and 108.61, respectively. In the latter case the high-temperature root is $T_n=120.411$ GeV, $v_n/T_n=0.9898$, $W_0=0.02101$. This is a variation at a fixed mass input, distinct from re-solving for $W_0=1$ in Section 2.

We assume radiation domination, $dT/dt=-HT$, constant $g_*=107.75$, $H=\sqrt{4\pi^3g_*/45}\,T^2/(1.22\times10^{19}\ {\rm GeV})$, and a fluid element starting in the broken phase at $T_n$ with no reheating. In the convention of [Li et al., Eqs. (4.3), (4.10)–(4.11)](https://arxiv.org/pdf/2506.01585#page=34), the surviving fraction of baryon number per unit entropy is $e^{-W}$. Adiabatic dilution cancels in this ratio. With $2N_\rho=39/2$ our integral is
$$
W=\int_{T_f}^{T_n} F(T)\,dT,\qquad F(T)=\frac{2N_\rho}{H(T)}\frac{\Gamma(T)}{T^4},
\qquad T_f=\max(20\ {\rm GeV},0.3T_n).
$$
We use the same integrand as Li et al. Their Eq. (4.11) ends at the instantaneous freeze-out temperature $T_*$ defined by $T_* F(T_*)=1$. Following the posted calculation, we include the subsequent low-rate tail down to $T_f$ and check the cutoff in Section 4.2. Bubble growth, a distribution of passage times and reheating are outside it. In particular $W=1$ means a factor $e^{-1}$ of survival.

## 4. Recomputed conditional thresholds and numerical checks

[The numerical comparison tables](tables.md) collect the 11 old histories, their matched replacements, and all threshold solves. Each threshold is a joint root in $(M_S,T_n)$ of $B-140$ and $\ln(W/W_{\rm target})$. The solver evaluates the two-field boundary-value problem and the cooling integral at each trial pair. The two-point interpolation below is used only to compare with the posting.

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

With the posted grid the two-point interpolation in $\ln W_0$ gives $v_n/T_n=0.90237$, $v_c/T_c=0.55967$. Repeating it with resolved integration gives $v_n/T_n=0.88706$, $v_c/T_c=0.55500$. Solving $B=140$ and $\ln W_0=0$ simultaneously with old masses gives $0.88713,0.55646$. This small difference is distinct from the substantial *matching* change in Section 2. `data/controls.json` covers all 11 distinct posted histories with an integral, including F1 and the scale checks. The file separates the 28-point replay (`W_28_replay`), the quadrature change alone (`W_grid_only`), the resolved integral with updated spatial profiles (`W`) and the result after re-solving $B=140$ (`W_redetermined`). For example, at 215 GeV the last step changes $T_n$ from 124.197675 to 124.199128 GeV and $W_0$ from 2.43746 to 2.44206. These controls all use the old mass prescription.

As a further check, `posted_grid.py` holds the original spatial mesh and prefactor prescription fixed. Across all 11 endpoints and five rates, Gauss–Legendre and 1024-interval Simpson integrals differ by at most $1.1\times10^{-9}$ relatively. The old $s=0$ controls coincide with the unit result on this branch. For the constant-$\eta_y$ approximation, the coarse secant estimate of $\eta_y=T_n y'(T_n)$ at 215 GeV changes from 6.9500 to 6.6924 using a centered derivative. With refined quadrature in $y$, the corresponding approximation to $W_0$ changes from 4.4360 to 2.4509. The direct result is 2.4375.

[Six further $W=1$ controls](tables.md) use this original spatial prescription with the new two-field bubble solver. For example the original $k=1$ choice at $\mu_{\rm 4D}=2\pi T$ gives $M_S=214.0144$, $v_c/T_c=0.6364$ and $v_n/T_n=1.1688$. Changing only the integration rule from 512 Simpson intervals to Gauss–Legendre moves either strength by less than $4\times10^{-10}$ in these six solves. The effect of correcting the rotational factor separately is discussed in Section 4.3.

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

![Bubble actions near the nucleation threshold and cumulative washout during the first five GeV of cooling](data/revision.png)

*Left, points at the action minima and the rising-side crossing for 216 GeV. The lines join sampled actions. Right, the fraction of $W_0$ accumulated at the revised 218.032 GeV threshold. The dashed line marks the first nonzero temperature drop an equally spaced 28-point grid would sample.*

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

To compare with the other rate prescriptions, define $Z=N_{\rm tr}^3\,8\pi^2 N_{\rm rot}^3$ in the $v_\phi$ convention of `washout.example_Z`. The translation factor satisfies $N_{\rm tr}^2=(16E_{\rm YM}+8E_{\rm grad})/6$, where the first two terms in the integral of Section 1 give $E_{\rm YM}$ and the Higgs and singlet gradient terms, including $(1-f)^2h^2$, give $E_{\rm grad}$. The rotational factor is discussed below. For the rows labelled $Zk$, replace $\Gamma_0$ by $kZ(v/T)^6\Gamma_0$. The HTL example uses $k=1$ and a further factor $(G/T)^2/(\sigma_{\rm el}/T)$ with the conductivity model in `washout.py`. These are **assumed total prefactors** with no calculated singlet correction folded into the histories. We use $\mu_{\rm 4D}=\pi T$ throughout this table.

| F2 example at $W=1$ | $M_S$ | $T_c$ | $T_n$ | $v_c/T_c$ | $v_n/T_n$ |
|---|---:|---:|---:|---:|---:|
| Unit |218.032|131.893|124.424|0.6197|0.8875|
| $Z$, $k=10^{-4}$ |218.169|132.259|125.367|0.6043|0.8555|
| $Z$, $k=10^{-2}$ |217.568|130.645|120.943|0.6706|1.0022|
| $Z$, $k=1$ |217.059|129.263|116.475|0.7242|1.1447|
| HTL example |217.241|129.760|118.172|0.7052|1.0910|

For these examples the rotational equations are those in [Wu, Eqs. (6.47)–(6.50)](https://arxiv.org/pdf/2607.24026#page=108). At the origin, the regular $\ell=0$ combination has $(2P+Q)'=0$ while the $\ell=2$ combination has $P-Q=0$. A common nonzero constant is allowed. We use a common grid for the profiles and these equations.
There is also a factor of two in the transverse projection. With $P_\perp=I-\hat r\hat r^t$ and $P_\parallel=\hat r\hat r^t$, the compensating gauge rotation is $\widetilde\Lambda=4(PP_\perp+QP_\parallel)$ and the magnetic field in these units is $-2f'P_\perp/\xi-4f(1-f)P_\parallel/\xi^2$. Since the traces of the projectors are 2 and 1, the $\epsilon_{jkl}\widetilde\Lambda_j^a F_{kl}^a$ term gives a subtraction
$$
C=32\int d\xi\,\big[\xi f'P+f(1-f)Q\big],\qquad
N_{\rm rot}^2=\tfrac23\left\{\int d\xi\,\big[8\xi^2 f'^2+32 f^2(1-f)^2+2\xi^2(1-f)^2h^2\big]-C\right\}.
$$
The posted coefficient of $\xi f'P$ was 16. As a check we also multiply the two radial equations by $32\xi^2P$ and $16\xi^2Q$ respectively and integrate the Laplacians by parts. The resulting quadratic form and the corrected source integral both give $C=12.44047$ (the old contraction on the same profiles gives 7.70307) at $x(T_n)$ of the unit crossing. Using the corrected contraction, $N_{\rm rot}=2.185530$ at 72 and 96 intervals. Forcing $P(0)=Q(0)=0$ gives 2.183384 and 2.184322 at outer radius 30. The original mesh, origin prescription and contraction are retained together in the grid-only controls. None of these changes affect $W_0$.

For the original $2\pi T$ scale example the new $k=1$ crossing is $M_S=216.800$, $v_c/T_c=0.7278$, $v_n/T_n=1.1456$. It is recorded separately in `data/variations.json`. With the original masses and the posted $T_n$ at $M_S=214.0$ GeV, the former near-crossing $W=1.07$ becomes $0.733$ with the grid change alone and $0.339$ with the updated profiles and projection. The F1 check ($a_2=1.5,b_4=0.5$) gives the unit crossing $M_S=190.968$, $v_c/T_c=0.5958$, $v_n/T_n=0.8935$. `data/thresholds.json` includes all five prescriptions for F1, F2 and the old-mass F2 control, plus the other illustrated washout tolerances. By linearity in $k$, $W_{Z1}=100$ is the same point as $W_{Z0.01}=1$.

`threshold_resolution.py` repeats the 31 threshold solves in the direct comparison table, including the scale and tolerance checks, using the tighter spatial setup with Gauss–Legendre integration. At the unrefined roots the maximum relative changes in $W$ are $1.4\times10^{-8}$ from quadrature alone and $1.01\times10^{-8}$ from refining the sphaleron profiles at fixed quadrature. Re-solving both constraints changes either strength coordinate by less than $4\times10^{-10}$ (`data/threshold_resolution.json`).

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

To test consistency, multiply just the $S,S$ block contribution to the 3D effective action by a bookkeeping parameter $\epsilon$. We report **derivatives at zero**, denoted by dots. On the two homogeneous axes the singlet masses in $G$ units obey $m_e^2=y_S+x_{HS}v_\phi^2/2$ and $m_f^2=-2y_S$. The block contributes $-\mathcal M_{SS}^3(\varphi,\sigma)/(12\pi)$ to the dimensionless potential, where $\mathcal M_{SS}^2(\varphi,\sigma)=y_S+3x_S\sigma^2+x_{HS}\varphi^2/2$. Differentiating the minimum and coexistence conditions gives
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

For temperature derivatives we re-solve $B=140$ even in the old-mass controls. Each row holds $M_S$ fixed. The minimum response in the third column is evaluated at fixed $T=T_n$.

| Input | $T_n$ | $\dot v_\phi/v_\phi$ | $\dot T_c$ | $D_b^{SS}$ | $\dot T_n$ |
|---|---:|---:|---:|---:|---:|
| Old masses, 214.5 |117.354|0.309|$-2.17$|251.54|$-51.54$|
| Old masses, 215.0 |124.199|0.394|$-1.94$|325.02|$-27.91$|
| Restored, 218.03234 |124.424|0.384|$-1.86$|315.52|$-17.96$|

At the restored crossing $\dot v_\phi/v_\phi=0.528$ at $T_c$, and $\dot w/w=0.612,0.475$ at $T_c,T_n$. We find $\langle D_s\rangle=11.877$ and $\dot{\ln W_0}=-34.26$ at fixed $M_S$. The $S,S$ contribution to the bubble action **exceeds the tree action 140**. With both constraints differentiated, $d\ln W_0/dM_S=8.884$ GeV$^{-1}$ along the tree nucleation curve, so the local response of the crossing is $\dot M_S=+3.86$ GeV. `loop_response.py` checks the derivatives by symmetric displacements $\epsilon=\pm10^{-4}$ including re-minimization. It freezes the determinant inputs at the expansion mass for this check, which suffices to first order. These coefficients should not be extrapolated to $\epsilon=1$.

In particular the bubble has a nonzero off-diagonal scalar Hessian $x_{HS}\varphi\sigma$. Factoring out the $S,S$ block leaves a coupled contribution (the Schur complement) which could change these estimates substantially. We have not computed that remainder, the gauge–Higgs determinant or the real-time prefactor. The large response precludes a controlled extrapolation on this evidence. We give no loop-improved physical strength bound.

## 6. What the comparison means

For a unit prefactor and $W_0\le 1$, the local F2 thresholds are 11.3% below unity at nucleation and 38.0% below unity at coexistence. The gap $T_c-T_n=7.47$ GeV is essential to this distinction. A rule phrased only in terms of $v_c/T_c$ does not specify how much washout occurs after nucleation.

**Comparison at the same washout tolerance.** A minimal EFT comparison requires a choice of thermal trajectory. For an explicit comparison, take the original minimal $SU(2)$–Higgs potential $y_m\varphi^2/2-q\varphi^3/2+x_m\varphi^4/4$, with the leading gauge cubic $q=1/(8\pi)$ and constant $x_m$. Match its $T_c$, $G(T)/T$, expansion history and thermal mass *drift* to the F2 crossing by choosing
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

Run from this folder. The core scripts use Python 3.10 or newer, NumPy and SciPy (tested with 3.10.19, 2.2.6 and 1.15.3). `verify.py`, `audit_tables.py` and `audit_posted.py` use only the standard library.

```sh
python3 verify.py        # check supplied numerical tables
python3 audit_tables.py  # compare printed entries to the supplied data
sh reproduce.sh          # regenerate the revision and run verify.py
python3 plot_revision.py # optional figure, requires Matplotlib
```

For a quick check at two fixed masses, run the following in Python. Specify `mu_4d_factor=pi` explicitly for F2. The generic `XSM4D` constructor retains its earlier default $4\pi e^{-\gamma_E}$.

```python
from math import pi
from dr_xsm import XSM4D
from physics_scans import analyze_4d_twostep_point

for mass in (215.0, 218.032340889):
    model = XSM4D(mass, a2=2.0, b4=1.0, mu_4d_factor=pi)
    r = analyze_4d_twostep_point(model)
    print(mass, r["status"], r["T_c"], r.get("T_n"), r.get("W_LO"))
```

The first row returns `no_crossing_resolved`. The second gives $W_0\simeq1$. For the old-mass control use `mass_logs="off"` at $\Lambda_3=T$.

The regeneration script sets single-threaded BLAS and runs the calculations in dependency order. `data/posted_inputs.json` is the sole archived input. It supplies model parameters for the refits and original temperatures for the grid controls. No posted washout values enter the solves. As a separate provenance check, run `python3 audit_posted.py DIRECTORY` with the original posting's data directory. The script compares all 11 histories, including scale subentries. The 28-point replay agrees within $8.1\times10^{-9}$ relatively for 46 archived rate integrals, eight $s=0$ controls and eight constant-$\eta_y$ estimates. The script also checks coverage of the 14 F2 targets in the posted threshold table, accounting for equivalent choices of $k$ and $W$.

| Program | Output in `data/` |
|---|---|
| `bounce_check.py` and `branch_checks.py` | `bounce_check.json` and `branch_checks.json` for the action scan, upper branch and singlet stability |
| `run_revision.py` | `controls.json`, `central.json`, `thresholds.json`, `variations.json` and `checks.json`. Each stem is also an optional command-line argument |
| `posted_grid.py` | `posted_grid.json` checks the archived spatial prescription with resolved quadrature |
| `refit_inputs.py` and `threshold_resolution.py` | `refit_inputs.json` and `threshold_resolution.json` for fixed input masses and refined thresholds |
| `loop_response.py` | `singlet_loop.json` for spectra, cutoff variations, local derivatives and their numerical checks |
| `minimal_reference.py` and `crosschecks.py` | `minimal_reference.json` and `crosschecks.json` for the comparison and alternative numerical methods |

`review_tables.py` generates [tables.md](tables.md) from these outputs. `dr_xsm.py` implements the thermal map. `two_step.py` and `washout.py` use it for the history and rate. `sphaleron_3d.py` supplies the profile solver, `singlet_loop.py` the subtracted determinants and `radial_bound.py` the arithmetic certificate.

For the original dimensionless studies run `python3 benchmarks_and_gates.py`, `python3 physics_scans.py` and `python3 followup_scans.py` separately with `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1` and `OMP_NUM_THREADS=1`. They retain diagnostic trials, including unsuccessful ones, and fixed-action proxies. Their rotational diagnostics retain the posted convention. The HTM trials with $\rho_1-\rho_2=10$ fail the virial check. We dropped the old Study 2 column labelled “full” because some rows used a one-field fallback. These ancillary tables are separate from the revision pipeline. None enter the F2 histories, determinants or revised thresholds.
