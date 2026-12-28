# Mixing ideal number and threshold detectors

## Result

**Proved with computer assistance.** In addition to the theorem for threshold detectors, we can replace a **positive fraction** of them by ideal number-resolving detectors in a substantial open set of parameters. The subset is prescribed independently of the circuit. Write $f$ for its limiting fraction, $0\le f<1$. Use $s=\sinh^2 r$, $\rho=\alpha s$, $\beta=(1+(2-\alpha)s)/(1+\rho)^2$, and put
\[
 d_f=\frac{1+f\rho}{1+\rho},\qquad
 \beta_f=(1+f\rho)\beta .
\]
If
\[
             \beta_f<1
 \quad\Longleftrightarrow\quad
           \alpha>\frac{2(1+f\rho)}{3-f+(1+f)\rho},              \tag{1}
\]
there is a polynomial classical sampler for the entire joint readout in the same sense as [theorem.md](theorem.md), including arbitrary fixed inverse powers for both tolerances. It can also report the total photon number. In particular **at full filling it suffices that any fixed positive fraction of modes remain threshold detectors**, at every fixed positive squeezing. There is no loss. The proof uses the two integer sign checks [certificate.py](certificate.py) and [mixed_sign.py](mixed_sign.py), and is independent of the fitted-field proof for $\beta>1$.

There is a sharp transition for approximation by the Haar average. Write $\overline P$ for that average on the mixed readout, without the total. For $\beta_f<1$ the likelihood relative to $\overline P$ under independent $U$ and readout converges in law to a mean-one lognormal with log variance
\[
              V_f=-\tfrac12\log((1-\beta_f)(1+d_f)).
\]
In Haar probability the distance from $\overline P$ tends to $2\Phi(\sqrt{V_f}/2)-1$ with $\Phi$ the standard normal cdf. For $\beta_f\ge1$ the distance tends to one, also against every proposal with bounded average squared likelihood relative to $\overline P$. The latter obstruction is analytic and includes $f=1$. It is an obstruction in the specified reference model. We make no hardness claim for general algorithms on the other side of (1). We give all details of the changes to the unmixed calculation below.

## 1. The sector calculation

As in [twocopy.md](twocopy.md), condition on total $n$ even, and use the Haar reference which reports the observations from a uniform weak composition. Write $m_R$ for the number of resolving sites, $\ell_i$ for their observed occupations, $n_R=\sum_{i\in R}\ell_i$ here with $R$ the resolving set, $n_C=n-n_R$, and $h$ for the number of positive threshold observations. The trace-one detector operator $M$ is the tensor of the number projectors on $R$ and the uniform positive composition operator on $h$ sites at $n_C$, with vacuum elsewhere. Its sector likelihood against the reference is
\[
              L=D_n(m)\operatorname{tr} M\Gamma(U) I\Gamma(U)^\dagger ,
\]
where $I$ is the normalized pair input projector. This follows by averaging that input over the sector. The two-color formula (2) of twocopy holds as written, and for its transform one has
\[
      f_M(\cosh z)= f_{h,n_C}(\cosh z)
                           \prod_{i\in R}P_{\ell_i}(\cosh z).     \tag{2}
\]
Here $f_{h,n_C}$ is (7) of twocopy for the positive compositions, and $P_l$ is Legendre. This is the diagonal color matrix element at two identical number observations by the calculation just before (3) there.

We will work on typical observations in the following sense:
\[
 \frac nm\to\rho,\quad \frac{n_C}m\to(1-f)\rho,\quad
 \frac hm\to(1-f)\frac{\rho}{1+\rho},\qquad
 \frac1m\sum_{i\in R}\ell_i^j\to f\,\mathbb E L_0^j
                                      \quad(j=1,2,3,4),
                                                                    \tag{3}
\]
where $L_0$ is geometric of mean $\rho$ on nonnegative integers. Also use $\max_i\ell_i=O(\log m)$ on $R$, and convergence of each fixed empirical resolving frequency divided by $m$ to $f$ times the geometric mass. Empty maxima are zero. These observations can be selected with exceptions costing $O(m^{-A})$ for any prescribed fixed $A$ under either joint law, with constants depending on $A$. Indeed both laws have the same outcome marginal including the total by Haar integration. Restrict first to $|n-ks|\le C_A\sqrt{m\log m}$ by the pair law. Conditional on this total, use independent geometrics of mean $n/m$ and condition on their sum, at cost $O(\sqrt m)$ by Stirling. Apply the geometric tail bound to the maximum. For the averages use the $2l$-th centered moment bound $O_l(m^{-l})$ at every fixed $l$ by expanding independent sums with bounded moments, with for instance error threshold $m^{-1/4}$ and $l$ sufficiently large. Frequency tests up to $\lceil\log m\rceil$ suffice. Compare to the actual proportions and geometric law of mean $n/m$ in these tests. Rounding levels with slack suffices and all tests are polynomial. Convergence in (3) follows. We may bound the empirical fourth moment also along every such sequence, even if $f=0$.

Define
\[
       A=\rho(1+\rho/\alpha),\qquad B=\rho(1+\rho),\qquad
       C_f=\rho(2+\rho+ f\rho)=B(1+d_f).
\]
The infinitesimal tilt coefficient in (2) is $m(C_f+o(1))/4$ in the log at order $z^2$. Indeed the resolving factors have second derivatives $\ell_i(\ell_i+1)/2$ and the threshold block gives $n_C(1+n_C/h)/2$. Equivalently average $\ell_i+\ell_i^2$ at number sites and use the same expression for the mean $n_C/h$ at positive threshold sites. In particular
\[
                1/C_f+1/(2A)>1/B
                          \quad\Longleftrightarrow\quad\beta_f<1. \tag{4}
\]

All the central estimates (9)–(11) of twocopy hold with $C_f$ in place of $C$. To check the complex strip, the modulus of each resolving factor at $\sigma+i\theta$ is at most its value at $\sigma$, since its magnetic coefficients in the tilted basis are probabilities. At real tilt the absolute third log derivative is at most $8\ell_i^3$ by the centered third moment of a variable supported on $[-\ell_i,\ell_i]$, and one may use a fourth derivative bound $C'\ell_i^4$ by the fourth cumulant. Use evenness and (3). Multiply by the strip bound for the threshold block, which has linear size and $n_C/h\to1+\rho$. The averaging argument proving (11) there only needs $n_C/h$ in a compact subinterval of $(1,\infty)$. This supplies $e^{-c m\theta^2}$ through the whole principal interval. For imaginary arguments $i u/\sqrt m$ with bounded $u$, each resolving log has the second-order expansion with remainder $O_u(\ell_i^4/m^2)$ by the support bound and evenness, since $\max\ell_i=o(\sqrt m)$. Thus the product has the required central characteristic function. Legendre inversion with the same contour proves the two weight bounds. The only remaining spin estimate for the second moment is at positive fractions of $m$.

## 2. A comparison for the mixed transform

Write $g_C(z)$ for (12) of twocopy at density $\rho$, and define for $z\ge0$
\[
 g_N(z)=\inf_{0<r'<e^{-z}}
 \left\{-\tfrac12\log(1-2r'\cosh z+(r')^2)
                           -\rho\log r'-D(1,\rho)\right\}.
\]
Here $D$ is the entropy function there. For typical data,
\[
     \limsup m^{-1}\log f_M(\cosh z)
                        \le g_f(z):=(1-f)g_C(z)+f g_N(z).         \tag{5}
\]
The threshold factor uses the coefficient bound (12) there. For the number sites, $0\le\log P_l(\cosh z)\le l z$ for $z\ge0$, and (3) and frequency convergence suffice. Apply Jensen to
$r'^{L_0}P_{L_0}(\cosh z)/\Pr(L_0)$, where the denominator means the geometric mass at the realized value. The mean is $(1-2r'\cosh z+(r')^2)^{-1/2}$ by the Legendre generating function, which also follows by summing the integral before (3) in twocopy as a geometric series and using the tangent half-angle substitution. The entropy is $D(1,\rho)$. Rearranging gives (5).

The Legendre dual of $g_N$ on $0\le x\le\rho$ is $I_1(x)/2$ of twocopy. Indeed optimize in $r'e^{\pm z}$ as in (5) of that file with $\alpha=1$. The optimal arguments for the dual are $(\rho\pm x)/(1+\rho\pm x)$. Thus with $p=\rho/(1+\rho)$,
\[
   \frac1\rho g_N'(z)=u\quad\Longleftrightarrow\quad
            z=\operatorname{atanh}(u)-\operatorname{atanh}(pu)
           \qquad (0<u<1).
\]
Both $g_C,g_N$ are smooth strictly convex increasing for positive arguments, vanish with zero derivative at zero, and their derivatives tend to $\rho$. For $g_C$ see §4 of twocopy.

For $p\le w<1$ put
\[
 T(u,w)=\operatorname{atanh}u-2\operatorname{atanh}(pu)
                            +\operatorname{atanh}(wu),\qquad
              H=(1-2p+w)^{-1}.
\]
For $z>0$ let $u_z(H)\in(0,1)$ solve $T(u,w)=z$. This exists uniquely since $T_u>0$ by monotonicity of $a/(1-a^2u^2)$ in $a\in[0,1]$ and $T\to\infty$ at one. It is increasing and **concave** in $H$.

Here is a sign proof of concavity. At fixed $z$ set $t=u^2$, $D_0=1-2p+w$, and
\[
 C=-u\,dw/du=w+(1-tw^2)\left(\frac1{1-t}-\frac{2p}{1-tp^2}\right)>0.
\]
Thus $dH/du=C/(uD_0^2)>0$ and
\[
  u^2 D_0^3\frac{d^2 H}{du^2}
         =V:=D_0(2t C_t-C C_w-C)+2 C^2 .
\]
To check positivity, put $P=V(1-t)^2(1-p^2t)^2/(2t)$. This is a polynomial. Substitute $p=x/(1+x)$, $w=p+a/((1+x)(1+a))$, $t=b/(1+b)$. The product of the substituted $P$ with $(1+x)^8(1+a)^3(1+b)^3$ has 95 positive integer coefficients and no negative coefficients, with constant term 2. The exact expansion is [mixed_sign.py](mixed_sign.py) with [output](mixed_sign.txt). These variables cover the required domain including $w=p$ by $a=0$. This proves strict convexity of the inverse relation and the claimed concavity.

At $H_N=1+\rho$ one has $w=p$ and $g_N'(z)=\rho u_z(H_N)$. At $H_C=(2+\rho)/2$ one has $w=\rho/(\rho+2/(3+\rho))$. The strict comparison (14) of twocopy gives $g_C'(z)<\rho u_z(H_C)$ for every $z>0$. Taking $H_f=(1-f)H_C+fH_N$ now gives
\[
             g_f'(z)<\rho u_z(H_f)
\]
by concavity and $f<1$. The corresponding $w$ equals $\rho/(\rho+\alpha_f)$ for $\alpha_f=2(1+f\rho)/(3-f+(1+f)\rho)$, by substitution.

Write $I_f^*(x)=\sup_{z\ge0}(xz-g_f(z))$. Its derivative for $0<x<\rho$ therefore exceeds $T(x/\rho,\rho/(\rho+\alpha_f))$, which equals $I_1'(x)-I_{\alpha_f}'(x)/2$. Integrating from zero and using that $I_\alpha'$ is increasing in $\alpha$, we get
\[
       I_f^*(x)+I_\alpha(x)/2>I_1(x)
                    \qquad (0<x\le\rho,\quad \alpha\ge\alpha_f). \tag{6}
\]
At the endpoint use monotonicity of the dual and continuity of the other rates, keeping a positive integrated gap from any closed interior interval. By (5) and the lower bound on $P_J$ this proves exponential suppression of every macroscopic spin contribution, uniformly for $J\ge cm$ for each $c>0$ along (3). Indeed otherwise take a subsequence with $J/m$ convergent and use (5) of twocopy for the input and dimension and any one fixed tilt in (5) here.

Under (1) the small-spin inequality is strict as well. The same central summation proof as §5 of twocopy now gives
\[
             \mathbb E_U L^2\longrightarrow
       \frac{B}{C_f}\,[1-2A(1/B-1/C_f)]^{-1/2}
               =[(1-\beta_f)(1+d_f)]^{-1/2}.                     \tag{7}
\]
In the last equality use $\beta_f=d_f(2A/B-1)$. The sequence argument makes this uniform on the typical data.

## 3. Evaluating the likelihood and sampling

We give the modifications of [logdegree.md](logdegree.md) explicitly since the individual number states here need not have uniformly bounded exponential moment. On typical data use the $m$-mode product $\nu$ of the prescribed number states at resolving sites, positive geometrics at threshold clicks with ratio $1-h/n_C$, and vacuum elsewhere. The probability of $n$ is $\asymp m^{-1/2}$ by Stirling on the sum of the positive geometrics, and conditioning gives precisely $M$. The normalizations of the input are the known pair coefficients. For all large sizes the positive ratio is in a compact subinterval of $(0,1)$.

* In §2 of logdegree, the original-transform bounds (4), (5), (7) follow directly from the complex strip bound proved after (4) here, with the additional factor cost allowed in that file. The projected-transform proofs use positivity of the harmonic coefficients, that original real bound, the flat trace alone and $C_f<2B$. Thus they apply on the whole $m$-dimensional space, with $C=C_f$. The input has the required tail by (5)–(6) of twocopy and (4) here. The joint macroscopic gap is (6) here. Consequently logarithmic degree gives any fixed inverse polynomial error in mean square as in (2) of logdegree.
* In §3 there the number site of count $\ell$ has
\[
    B_i(X_i,Y_i;\phi)=e^{i\ell\phi}
       \sum_{j=0}^{\ell}\binom{\ell}j (X_iY_i)^j/j!,
        \qquad Q_i=\ell X_iY_i .
\]
This follows by acting on $|\ell\rangle$. In the weighted factorial norm at $\delta=\sqrt{d/m}$, $d=\lceil K\log m\rceil$, the normalized coefficients of the phase-free factor and its quadratic exponential are bounded by $\ell^j$ at degree $2j$. The difference starts at $j=2$. Therefore for $|\lambda|\le m^{0.1}$ the squared norm of $e^{Q_i}+\lambda D_i$ is at most
\[
          1+C'\delta^2\ell^2+C'|\lambda|^2\delta^4\ell^4,
\]
by geometric summation, since $\delta\max\ell_i=o(1)$. On all resolving sites the product is bounded by $\exp(O(d))$ using (3). This is exactly the product control needed for the bounded number of corrections in (9) of logdegree. On the deleted part of the phase integral the positive geometric sites still give the uniform characteristic function loss. Even the crude cost of all individual normalized coefficients on the other sites at total degree through $2d$ is at most $\exp(O_K(\log^2 m))$ by the maximum bound. This preserves the deleted-arc estimate.
* Sections 4–5 there apply with no further change. The new one-site polynomials are explicit, and each new frequency $\ell$ is below the cutoff $m^3$. The quadratic entries may grow as $O(\log m)$, harmless in formal series of polynomial order with polynomial bit cost. Thus the estimate to accuracy $m^{-A}$ in mean square costs polynomial time for each fixed $A>0$.

Take the real part and clip to $[0,m^D]$. The positive part cannot increase the absolute error, and the mean true likelihood above this cap costs $O(m^{-D})$ by (7). On atypical observations use zero. Since the Haar mean likelihood of each observation equals one, averaging over the reference gives any inverse polynomial error in summed absolute joint weights after choosing $A,D$ and the typicality bounds. Propose from the reference by drawing the total and a uniform composition, and accept with the clipped estimate divided by the cap. Reject immediately on omitted sectors. As in [fixedplane §5](fixedplane.md), use $\lceil m^{D+1}\rceil$ trials, with a fallback on timeout. On circuits with summed absolute error below $1/2$ normalization costs at most this error in TV and timeout costs at most $e^{-m/2}$. The remaining circuits have probability at most twice the mean error. Polynomial-bit operations from logdegree §5 and [containment §5](containment.md) apply, making the dyadic rounding error in all draws negligible by increasing precision. Finite enumeration at a finite set of small sizes gives the all-size convention of the theorem. This proves (1).

## 4. Distribution and obstruction

Here is the extension of [cycles.md](cycles.md). Define $a,b,Z,q_{ij}$ and the finite-size parameters there using the **unmodified** squeezing and filling. On threshold sites use its standardized bit $Y_i$. On number sites use
\[
          Y_i=\frac{N_i-\rho_m}{\sqrt{\rho_m}},\qquad
          \rho_m=ks/m .
\]
Use the same statistics (1) there with exactly the same optical coefficients, including the subtraction in the double edge. Let $r_i=1$ on thresholds and $r_i=1+\rho_m$ on resolving sites.

For the conditional product of any fixed powers of $Y_i$ on distinct sites, let $D$ be the sites of multiplicity one. Its order is $O_{L^l(U)}(m^{-|D|/2})$ for each fixed $l$. At this order the expression is the sum in (3) of cycles on $D$, multiplied by $\prod_{i\in D}r_i$ and by the separate thermal moments at all the higher multiplicities, with remainder $O_{L^l(U)}(m^{-(|D|+1)/2})$. In particular a double occurrence gives thermal moment $r_i$.

To verify this statement use the complex heterodyne variables $v$ divided by $\sqrt{1+\rho_m}$ so the reference at each site is density $\pi^{-1}e^{-|v|^2}$. A number power has a radial polynomial test on this variable. Indeed $|v|^{2k}$ integrated against the one-mode coherent projector kernel gives the diagonal polynomial $(N+1)_k/(1+\rho_m)^k$ by the Gaussian moment formula. These span the powers, with bounded coefficients at fixed order. At a singleton use
\[
       \frac{1+\rho_m}{\sqrt{\rho_m}}(|v|^2-1)
       \quad\hbox{or}\quad
       \frac{1-\pi\delta_0(v)}{\sqrt{\rho_m}}
\]
on a number or threshold site respectively, using the coherent vacuum identity. The delta is two-dimensional. Threshold powers are reduced first by the binary identity. The test operators on distinct sites commute, so use the product of the tests on the joint Gaussian marginal. Under the reference standard Gaussian the singleton means vanish. Their integrals against $|v|^2-1$ are respectively $(1+\rho_m)/\sqrt{\rho_m}$ and $1/\sqrt{\rho_m}$.

In the covariance Taylor expansion of this Gaussian density about the reference, order $k$ has degree at most $2k$ in the coordinates after removing the standard density. The first possible nonzero term thus uses at least two powers per singleton, since angular integration kills unbalanced powers and the constant integrates to zero. At order $|D|$ every singleton uses exactly its $v\bar v$ term and the other sites use none. These terms are the same ones as in the all-threshold singleton calculation, with just the ratios $r_i$ computed above. The all-threshold result is (3) of cycles, also when other sites are present by integrating out their Gaussian coordinates before computing the coefficient. Remainders follow as in the polynomial continuation lemma of [iteration.md](iteration.md), by fixed covariance bounds, Gaussian tails and the fixed-order Haar entry estimates of cycles. The radial polynomials and point masses preserve those bounds.

Now repeat the moment proof of cycles §3. Only pairs of tested cycles and singleton completions can survive. Each matched group contributes one factor $r_i$ per vertex in either case. In a labeled sum over distinct vertices at fixed order the average multiplier per vertex tends to $1+f\rho$. The limiting variances, also the means under the physical law, are therefore
\[
                      v_{j,f}=\frac{\beta_f^j+(-d_f)^j}{2j}.
\]
Independence in the limiting Gaussian vector, including the two independent reference readouts at common $U$, follows by the same pairing calculation.

For $\beta_f<1$, $\sum_j v_{j,f}=V_f$ and $e^{V_f}$ equals (7). Apply the finite-polynomial approximation proof of [sampler §§1–3](sampler.md) on the typical set (3). For clarity, the joint likelihood including the total has squared norm tending to $e^{V_f}$ there. Its inner products with fixed polynomials of the statistics converge to their expectations under the shifted Gaussians, even with the truncation by (3), by uniform higher moments and vanishing physical mass of the excluded outcomes. The unshifted Gaussian likelihood of this translation on the first $k$ coordinates is $\exp(\sum_{j\le k} T_j-\sum_{j\le k}v_{j,f}/2)$ with squared norm $\exp(\sum_{j\le k}v_{j,f})$. Taylor polynomials approximate it in Gaussian $L^2$. Taking $k$ large proves approximation to any fixed mean absolute accuracy by statistics that do not need the total. Marginalizing the total contracts that error. The two-reference-copy argument of sampler §3 gives the TV concentration and stated limit. If $\beta_f\ge1$, the sums of $v_{j,f}$ diverge (even $j$ suffice). The test against bounded mean squared likelihoods of sampler §3 applies by summing a sufficiently large fixed number of cycles. This proves the claimed obstruction, including for fully resolved readout.

All constants in the algorithm may depend on the fixed limiting point and the requested error powers. The new sign calculation can be reproduced with SymPy by running

~~~bash
python3 -B submission/mixed_sign.py | diff - submission/mixed_sign.txt
~~~

## 5. Choosing among clicked sites

**Corollary, with the same two integer checks.** Under (1) one may alternatively give the user of the sampler all bits and the total $n$, then answer $\lfloor f h_{\rm all}\rfloor$ distinct photon-number queries among the $h_{\rm all}$ clicked sites. Here the polynomial-time query rule may use the mask, total and previous answers, and is specified in advance independently of $U$. This is a theorem for simulating the joint transcript of the given rule. For an interactive version one must take account of the rejection step, which can resimulate the rule. Requests at unclicked sites can always be answered with zero.

To see this, propose the entire transcript by running the rule on a uniform composition conditional on total. Each leaf is exactly the event of the mask and the queried occupations at those particular sites, since every such composition follows the same path. Under the Haar reference, conditional on the total and mask, successive distinct clicked-site answers have the same law as in any fixed order of the positive composition, by exchangeability conditional on each previous answer. With arbitrarily high polynomial accuracy $h_{\rm all}=p m+O(\sqrt{m\log m})$ by the usual count bounds. The positive numbers have the law of independent positive geometrics of mean $n/h_{\rm all}$ conditional on their sum, again at cost $O(\sqrt m)$. Thus the typicality conclusion of §1 holds, with the positive resolving frequencies divided by $m$ tending to $f\Pr(L_0=l)$ at each $l>0$. At zero there is no resolving mass. This change does not enter any of the moment tests of positive order or the bound (5) because $P_0=1$. The unqueried positive sites have $h/m\to(1-f)p$ and total $n_C/m\to(1-f)\rho$. Formula (2) and all proofs in §§1–3 apply. Use the indicated sampling proof with the new reference. The limiting-law assertion of §4 is not needed in this corollary.
