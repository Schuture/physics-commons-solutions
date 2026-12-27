# The angular energy distribution over a whole range of times

**Theorem U (proved).** Work in the ordinary, unmodulated identical-sphere packing of [X](rayleigh.md), or with the other local Poisson-factor laws there. Use physical coordinates, $e=1+\delta b$, $1\le e\le M$, $0<f\le F_*<\infty$, $N_0=2+\delta^{-1}+f+f^{-1}$ and the **static** effective index $n=\sqrt{c(\delta)}$ of the infinite law. The scalar $c(\delta)$ is the minimum of $\mathbb E e|p+g|^2$ over stationary gradients at any constant unit vector $p$, as in (24), so $1\le n\le\sqrt M$. In this statement $b$ has a fixed law independent of $f,\delta$. Time and Fourier conventions are those of [V](pulse.md).

Let $h$ be **any** complex or real smooth compactly supported divergence-free magnetic field on $\mathbb R^3$ with norm one. Set
$$
   m_f=(f^{3/2}h(f\,\cdot),0),\qquad
   \Psi(t)=e^{2\pi i t T}\varphi(T/f)m_f .
$$
Fix $\varphi\in C_c^\infty(\mathbb R)$ with $|\varphi|\le1$, or $\varphi=1$, or the indicator of a fixed bounded interval, with any endpoint convention. For every $\epsilon>0$ there exist $C<\infty$, $a>0$ such that, at sufficiently large $N_0$, with probability at least $1-\epsilon$ the following holds **simultaneously** for
$$
          C/f\le t\le a/(\delta^2 f^4)
$$
and all real test functions $g$ on $\mathbb R^3$ bounded by one with Lipschitz constant at most one:
$$
 \left|\int_{\mathbb R^3} g(x/t)|\Psi(t,x)|_W^2\,dx
 -\frac12\sum_{\sigma=\pm1}\int_{\mathbb R^3}
     g\left(\frac{-\sigma k}{n|k|}\right)
     \left|\varphi\left(\frac{\sigma |k|}{n}\right)\right|^2
           |\widehat h(k)|^2\,dk\right|\le\epsilon .                 \tag{U1}
$$
Here $|\Psi|_W^2=|H|^2+e|E|^2$ and the value at $k=0$ in the integral is immaterial. Constants can depend on the law, $M,F_*,\epsilon,h,\varphi$. There is no extra logarithm in this time span. The two signs and the minus sign in the direction are dictated by the convention $e^{2\pi i t T}$ and the magnetic input.

For example in the unfiltered case and for any desired small fraction $\alpha>0$, one can require at least $1-\alpha$ of the energy **at all these times** in
$$
                    \big||x|-t/n\big|\le \alpha t
$$
with probability at least $1-\alpha$, by applying (U1) with smaller tolerance to a clipped distance from the velocity sphere. The formula moreover gives the energy fractions in angular sectors whose boundary has zero limiting mass. It describes the scaled energy distribution, without a claim of small error in optical phase or in the wave field in norm. At fixed small $\delta,f$, the assertion ends at a constant times the Rayleigh scale. This is compatible with eventual localization.

The proof uses [the mean-response estimate (V2)](response.md), the quasimodes of [V](pulse.md) and the crossing argument of [V′](beam.md). We need two further ingredients. We identify the limiting speed for all directions and gain a small **power** in the magnetic high-frequency error, so the estimates can be summed over geometrically spaced times. [Small tests](../code/velocity.py) and [log](../data/velocity.log) check the sign convention, static comparison, two polarizations and energy tests.

## 1. Extending the estimates and identifying the index

Use $N\le N_0<2N$ with $N$ dyadic, $L=N^{10}$, $\ell=1+\log N$, $r=\delta^2 f^3$, $\gamma=\delta^2 f^2\ell^3$. Then
$$
        N^{-5}\lesssim r\lesssim N^{-2},\qquad
        \gamma=O(N^{-2}\ell^3),\qquad Lf\gtrsim N^9 .
$$
Throughout, constants are allowed to depend on fixed annuli and cutoffs. We first restrict torus input momenta to a fixed annulus
$$
                     0<a_1\le |k|/f\le a_2<\infty .
$$
Here $k$ is a torus momentum in $L^{-1}\mathbb Z^3$, with the orthonormal Fourier basis. When using a symbol derivative we take continuous $k$ by the convention of (V7). Use a slightly larger compact annulus and a compact interval of $\nu/f$ in $(0,\infty)$ containing, in its interior, all $|k|/(nf)$ for those momenta. We allow enlargements with fixed slack.

Use (V1)–(V9) with this interval in place of $[1/2,2]$. We explain why this change does not alter the estimates. Take $A$ large after the new fixed endpoints, so the ratios $Af/\nu$ satisfy all the lower size requirements in X and (V1). The support of the annulus and every sphere of radii up to $10\sqrt M\nu$ must be well inside $|k|<Af$. In (V7) one can take any larger fixed multiple of $f$ for the momentum bound before fixing $A$. The estimates on annuli in (X12)–(X17) use $f$ and $\nu$ only up to their fixed ratio, and the detuning line counts and radial integrals use scaling by $\nu$. All derivative, norm and counting bounds persist with constants depending on the endpoints. The smallness used in (V3), (V7), (V13)–(V18) is unchanged since $r,\gamma$ and the cutoff in $N$ have the same orders. This verifies the extension. We use fixed $A$ for each annulus.

Let $B=\delta b$ and $P$ be the ordinary longitudinal projection on the torus with $P(0)=0$, and set
$$
        K_{\rm st}=B(I+PB)^{-1},\qquad
        K_\nu=B(I-G_\nu B)^{-1}.
$$
For a unit constant Fourier mode $v_0$, the plane-wave estimate (V6) gives
$$
     \mathbb E\|(G_\nu+P)K_\nu v_0\|^2\lesssim \gamma .             \tag{U2}
$$
Indeed the multiplier vanishes at momentum zero. At other momenta $p$ it is bounded by $C f/|p|$, by its low cutoff on the longitudinal part and decay on the transverse part. For $0<|p|\le1$ use (V6) and $L^{-3}\sum_{0<|p|\le1}|p|^{-2}\le C$ by integer shells. On $|p|>1$ use $\|K_\nu\|\le2\delta$. Exactly the same reasoning for **any** input mode $v_k$ at the indicated momenta, in any unit polarization, gives
$$
              \mathbb E\|(C G_\nu/\nu)K_\nu v_k\|^2
                                \lesssim\gamma,\qquad
              C=\operatorname{curl}/(2\pi).                        \tag{U3}
$$
Here the multiplier is zero at $k$ and at zero, and is again bounded by $C' f/|p|$ elsewhere since the curl kills the longitudinal part. Both bounds concern the unweighted norm. Only pointwise expectations at deterministic parameters are used.

Use the identity
$K_\nu-K_{\rm st}=K_{\rm st}(G_\nu+P)K_\nu$,
with $\|K_{\rm st}\|\le\delta$ by the positive compression formula in (X6). On constant inputs $I+(K_{\rm st})_{00}$ is the periodic effective tensor, the subscript denoting compression to constants. Indeed $(I+PB)^{-1}v_0$ is the same constant plus a gradient with divergence-free flux. The mean of its flux gives the stated tensor, with constant vectors normalized by $L^{-3/2}$. This tensor has eigenvalues in $[1,M]$. Its inverse is the dual tensor, by the orthogonal decomposition into constants, periodic gradients and periodic curls, proved by Fourier series or the argument of (24).

The expectation of this tensor tends to $c(\delta)I_3$, uniformly for $0\le\delta\le M-1$. For a direct proof, for each fixed block side $b_0$ tile as much as possible of the large torus with such cubes. For large $L$, each restriction including the requisite input collar is in law the restriction of the infinite medium, by locality. Test the primal upper bound with added compact gradients in these cubes, and the dual with compact curls. Leftover volume fraction $O(b_0/L)$ costs at most $M$ times this fraction. Thus for each unit input the two limsups in expectation are bounded by the corresponding expected block tests (21). As $b_0\to\infty$ these are at most $c(\delta),1/c(\delta)$ by the stationary trial proof of [(24)](packing.md), applicable to the Poisson space by [P, Sections 3–4](packing-poisson.md). In particular stationarity, ergodicity and strong continuity follow by finite-input approximation and the symmetry of the tensor by signed permutations. The scalar inequality $1\le \mathbb E(p^*A p)\,\mathbb E(p^*A^{-1}p)$ for a positive random tensor $A$ and a unit $p$ gives the matching lower bound. Uniformity in $\delta$ follows by a finite net, since both the periodic and stationary primal minima are uniformly Lipschitz by relative comparison of the weights.

By (U2), (V7) and the preceding proof,
$$
      J_\nu(k)=(n^2-1)I_3+o(1)
       \quad\text{in } C^1 \text{ in } (k/f,\nu/f)
            \text{ on the fixed ranges}.                           \tag{U4}
$$
In detail $(U2)$ controls the zero block in mean, (V7) controls its change in $k$, and the scaled second derivatives are uniformly bounded by Section 2 of the response proof. Thus uniform convergence of values on enlarged ranges gives convergence of first derivatives by two-point differences with a small fixed step and then letting that step tend to zero. All little-oh terms below are uniform as $N\to\infty$, including if $\delta$ varies.

## 2. Two polarizations in every direction

Put $\omega=k/|k|$. In orthonormal coordinates along $\omega$ and its perpendicular plane, let $S(k,\nu)$ be the Schur complement on that plane of
$$
        D_\nu(k)=(|k|^2/\nu^2)(I-\omega\omega^T)-I-J_\nu(k).
$$
The longitudinal entry $D_{LL}$ is $\le-1$, and we are writing the symbol in (V1) with $a(k)=1$. In smooth local frames on the sphere,
$$
        S(k,\nu)=(|k|^2/\nu^2-n^2)I_2+o(1)
$$
with its first derivatives in scaled variables by (U4). A finite cover with bounded frame derivatives is sufficient, for example using a fixed coordinate direction projected onto the plane where it has projected norm $>1/2$. Nearby directions can use the same chart.

As in (V29), both ordered eigenvalues cross zero exactly once on the chosen interval for large $N$, by strict decrease and the endpoint signs. Denote the roots by $\nu_i(k)=|k|/n+o(f)$ and choose unit null vectors $u_i$ in the plane, $i=1,2$. Use an orthonormal choice if the roots coincide. For distinct roots the two unit vectors have inner product $o(1)$ by pairing their equations and integrating $-\partial_\nu S$, which along the joining interval equals $(2n^3/|k|)(I_2+o(1))$. In three-vector notation define
$$
       p_i=\frac{\nu_i}{|k|}
              (-D_{LL}^{-1}D_{LT}u_i,\ u_i),\qquad
       h_i=-\omega\times u_i .
$$
Then $D_{\nu_i}(k)p_i=0$ and $i C(k) p_i/\nu_i=h_i$ exactly. Each $p_i$ is bounded. The two $h_i$ form a basis of the transverse magnetic plane with Gram matrix $I_2+o(1)$. There is no need for a global continuous choice of basis.

For the moment take either the smooth filter or $\varphi=1$. Define $M_t^\sigma(k)$ by its action on this basis
$$
       h_i\longmapsto
             \exp(2\pi i t\sigma\nu_i(k))\varphi(\sigma\nu_i(k)/f)\,h_i,
                  \qquad \sigma=\pm1 ,
$$
and by zero on the orthogonal line. These symbols are uniformly bounded. With $P_T(k)=I-\omega\omega^T$ we have
$$
 \begin{split}
  M_t^\sigma(k)^*M_t^\sigma(k)
        &=|\varphi(\sigma |k|/(nf))|^2 P_T(k)+o(1),\\
  \left\|M_t^\sigma(k+p)-
      e^{2\pi i t\sigma\omega\cdot p/n} M_t^\sigma(k)\right\|
        &\le (o(1)+C|p|/f)(1+t|p|) .                               \tag{U5}
 \end{split}
$$
The latter is for sufficiently small $|p|/f$ with both momenta in the enlarged annulus. The first assertion follows from the Gram matrix and the smoothness of $\varphi$. We give details of the second to avoid assuming smooth branches.

For roots at $k,k+p$ write $\nu,\nu'$ and use null vectors $u,u'$ in a common smooth chart. Integrate the differential of $S$ along the straight segment between the two parameter points, pairing with these fixed two-vectors. Its frequency derivative equals $-(2n^3/|k|)B$ on average, where $\|B-I_2\|\le o(1)+C|p|/f$, by (U4) and the root locations. Its spatial derivative in direction $p$ equals $(2n^3/|k|)((\omega\cdot p/n) I_2+O((o(1)+C|p|/f)|p|))$ on average. Thus
$$
    |(\nu'-\nu-\omega\cdot p/n)(u')^* B u|
                       \le (o(1)+C|p|/f)|p| .
$$
Consequently the difference of the two phases, including the comparison phase, times this overlap costs at most $2\pi t$ times the right side. Replace the overlap by the ordinary overlap of magnetic vectors at cost $o(1)+O(|p|/f)$ using the bound two on a phase difference, the smooth frame and $B-I_2$. The filter values differ by $o(1)+O(|p|/f)$ by the root locations. As in (V30), the Gram bound lets one replace the rows formed by the primed vectors' adjoints by the dual rows at cost $o(1)$, obtaining the matrix estimate between their two planes. Components through the complementary lines cost $O(|p|/f)$ by the plane rotation. This proves (U5), including at crossings.

## 3. Expected error in transporting a magnetic input

Take smooth real $0\le\psi_+\le1$ of compact support in $(0,\infty)$ equal to one on the fixed interval of positive $\nu/f$, and $\psi_-(s)=\psi_+(-s)$. On the torus apply these filters to $T_L/f$, abbreviated by $\psi_\pm$ when used as operators. Write
$$
               D_* = 1-\psi_+^2-\psi_-^2 .
$$
Use a deterministic magnetic-only transverse input $m$ of ordinary norm at most one, supported in the momentum annulus. Put $m_t^\sigma=M_t^\sigma m$, also magnetic-only. For $ft\ge1$, $t\le 1/(K_1 fr)$ with the constant in (V2) for our fixed auxiliary interval, we have
$$
 \begin{split}
 \mathbb E\left\| e^{2\pi i t T_L}\varphi(T_L/f)m
                   -\sum_{\sigma=\pm1}\psi_\sigma m_t^\sigma\right\|_W^2
       &\le C(\gamma+rft),\\
 \mathbb E\|D_*m_t^\sigma\|_W^2&\le C(\gamma+rft).                  \tag{U6}
 \end{split}
$$

Start with the plane wave at $k$ with polarization $h_i$. Use (V22) with $\eta=1/(ft)$ and $u_0$ the plane wave at $k$ with vector $p_i$. Since $D_{\nu_i}(k)p_i=0$, we have
$\mathbb E\|u-u_0\|^2\lesssim r/\eta$.
The Maxwell fields $E=U\sqrt a\,u$, $H=i CE/\nu_i$ of (V23) satisfy
$$
 \begin{split}
       \|(T_L-\sigma \nu_i)(H,\sigma E)\|_W
                              &\le \nu_i\eta\|u-u_0\|,\\
       \mathbb E\|H-h_i\|^2   &\lesssim r/\eta+\gamma,             \tag{U7}
 \end{split}
$$
using the plane wave notation in the second line. For that line the contribution from $u-u_0$ uses $\|C U\sqrt a/\nu_i\|\le C_A$ by the multipliers in V. The term on $u_0$ is exactly the desired magnetic field plus the high correction in (U3), since $U=I+G_{\nu_i}K_{\nu_i}$. This sharper bound than (V24) does not require $A$ to increase with time or $N$.

The average of the two signed pairs in (U7) is $(H,0)$. The function $s\mapsto e^{2\pi i t s}\varphi(s/f)$ is Lipschitz with constant $O(t+1/f)$, and the filters $\psi_\pm(s/f),D_*(s/f)$ have constants $O(1/f)$. Applying any of these functions to one pair instead of its value at $\sigma\nu_i$ costs its Lipschitz constant times the first residual in (U7), by the spectral theorem. The values of $\psi_\pm$ select the corresponding signs and $D_*$ gives zero on both. Averaging the pairs and using the second bound of (U7) proves the first estimate of (U6) on the plane magnetic input and the bound for $D_*$ on such an input. For a linear combination at that momentum use the uniform basis bound. Finally errors at distinct momenta have zero expected energy inner product by translation invariance as in (V26). This applies directly to the actual filtered errors, without any choice of joint quasimodes. Superposition proves both assertions since $m_t^\sigma$ has uniformly bounded norm.

## 4. A weak measurement of energy

Take a grid momentum $p$ and let $P_p$ be multiplication by $e^{2\pi i p\cdot x}$. The operator commutator with either smooth filter has norm $O(|p|/f)$ since $[T_L,P_p]$ is bounded by $|p|$ by (1). Indeed integrate the group commutator in time by differentiation on the domain, and apply Fourier inversion with the finite first absolute moment of the transform. In particular the mixed filtered terms have this bound up to fixed factors since $\psi_+\psi_-=0$. For a magnetic vector $u$ the sign symmetry gives exactly
$$
           \langle u,P_p\psi_\sigma^2 u\rangle_W
                   =\tfrac12\langle u,P_p(1-D_*)u\rangle_W .
$$
The sign-changing unitary commutes with $P_p$ and fixes magnetic inputs. Consequently if the three error norms in (U6) are each $\le b$ then for $\Psi_L=e^{2\pi i tT_L}\varphi(T_L/f)m$,
$$
 \left|\langle\Psi_L,P_p\Psi_L\rangle_W
       -\tfrac12\sum_\sigma\langle m_t^\sigma,P_p m_t^\sigma\rangle\right|
                              \le C(b+|p|/f).                     \tag{U8}
$$
This is an energy identity up to small error for a slowly varying spatial test. It avoids omitting the longitudinal contribution to the electric energy.

Use for $m$ the torus version of $m_f$ with a fixed smooth scalar momentum cutoff $\chi(k/f)$ supported in the annulus, $0\le\chi\le1$. The input fits in the torus interior for sufficiently large $N$ and is transverse there. Its exact magnetic Fourier coefficients after the cutoff are
$$
                 (Lf)^{-3/2}\chi(k/f)\widehat h(k/f).
$$
The squared cost of the cutoff converges to $\int |1-\chi|^2|\widehat h|^2$ by Riemann sums, with rapid decay at infinity by smooth compact support. It can thus be made arbitrarily small by the original choice of annulus and $\chi$. Extending the coefficients by zero, the norm of their vector of differences under a grid shift $p$ is $O(|p|/f)$ for small $|p|/f$ by the smooth function and the number of terms. The constants at this step may depend on $h,\chi$.

Fix $\xi\in\mathbb R^3$ and take $p$ a nearest grid point to $\xi/t$. For $ft$ sufficiently large we can use (U5) wherever the coefficients are supported, including their shifts. In the Fourier expression for the single-sign term in (U8), the summands are the inner products of the coefficient at $k+p$ against that at $k$, conjugating the former. By the shift bound on input coefficients, (U5) and Cauchy–Schwarz, this term is
$$
 \sum_{k} |\widehat m(k)|^2
  e^{-2\pi i t\sigma\,\omega\cdot p/n}
  |\varphi(\sigma |k|/(nf))|^2
        + O_\xi((ft)^{-1})+o(1).
$$
Here $t|p|\le|\xi|+O(t/L)$ with $t/L\to0$ uniformly since $(fr)^{-1}\lesssim N^6$. Replace $tp$ by $\xi$ at negligible cost. Riemann sums on the compact annulus now give exactly the corresponding integral on the right of (U1) for $g(v)=e^{2\pi i \xi\cdot v}$ with $\widehat h$ replaced by $\chi\widehat h$. The convergence is uniform in $n\in[1,\sqrt M]$. In removing the momentum cutoff the integral error and the error in the energy measurement for the full torus input are bounded by a fixed multiple of the input norm error. This uses contraction of the actual filtered evolution, without applying a cutoff to the physical law.

## 5. Full space and simultaneous times

We detail the order of limits. Take first the compact smooth filter or no filter. The total mass of each measure is at most one by the spectral theorem and Parseval. Up to arbitrarily small norm, uniformly in $f,t$, the wave from the **uncut** compact input lies inside radius
$$
                       t+B/f
$$
on space and on the torus before reaching its boundary. Indeed for $\varphi$ smooth restrict the Fourier inversion time in $\varphi(T/f)$ to $|s|\le D/f$, using the integrable tail of the fixed transform, and apply finite speed as proved in V, Section 4. Increase $B$ for the support of $h$ and the chosen $D$. With $\varphi=1$ no inversion is needed. All retained waves agree exactly between the two spaces by the coupling of V, Section 4. They are supported at distance $>1$ from the torus boundary for large $N$. There the replacement of $P_p$ by $e^{2\pi i\xi\cdot x/t}$ changes the measurement by $O((t+B/f)/L)$, which tends to zero uniformly.

For precision fix a desired small tolerance. On the velocity ball of radius two choose a finite uniform net of the real Lipschitz tests in the statement, to a sufficiently small fraction of that tolerance. Existence follows by sampling on a sufficiently fine spatial grid and rounding values, retaining one test from each occupied set of rounded values. Approximate these finitely many tests by finite trigonometric sums on the ball, extending first to a larger periodic cube with a cutoff and using products of Fejér kernels. Such convolutions converge uniformly by continuity and concentration of the normalized kernels at zero. The approximating polynomials can be bounded by one everywhere. Thus it suffices to treat finitely many fixed $\xi$ with a smaller fixed error bound, provided the mass beyond radius two is small. Make the time truncation error and the norm cost of the momentum cutoff small enough for these finitely many tests. Then take the error threshold $b$ in (U8) small enough. Choose the lower constant $C$ for $ft$ large enough to absorb all $1/(ft)$ errors and to have $B/f\le t$. These choices are independent of how many times are to be tested.

Use a geometric time grid beginning at $C/f$, with ratio $1+\zeta$ for a fixed small $\zeta>0$, through $a/(fr)$, where $a\le1/K_1$. At the tested times (U6) and Markov have total failure probability at most
$$
 C_{b,\zeta}\big(\gamma(1+\log N)+a\big).
$$
Indeed there are at most $C_\zeta(1+\log N)$ times and $\sum r f t\le a(1+\zeta)/\zeta$. No independence in time is required. First take $a$ small enough, then $N$ sufficiently large to make this probability at most $\epsilon$. The same errors in (U6) bound all the finite character tests. By the preceding comparisons, (U1) on this grid holds with arbitrarily small fixed tolerance on that event.

For any intervening $t$ take the preceding grid time $t_0$. Variation of the expectation of $g(x/t_0)$ under the actual evolution costs at most $|t-t_0|/t_0$ by differentiating with the first-order commutator as in V. Lipschitz multipliers work by the curl product rule. Replacing $x/t_0$ by $x/t$ inside the test costs at most $2\zeta$ on $|x|\le2t$, with the remaining contribution bounded by the previously chosen tail. The right side of (U1) is independent of $t$. Choose $\zeta$ sufficiently small before choosing $a$ and the final size threshold. This fills every intervening time. All simultaneous assertions can be made with measurable events, by continuity and countable dense grids and tests.

**Sharp filter.** Let $\varphi=1_H$ for a bounded interval $H$ in the scaled frequency variable. Choose a smooth filter of values in $[0,1]$ agreeing except within a small neighborhood of the two endpoints, and a second compact smooth filter equal to one on this neighborhood and zero beyond a slightly larger one. Uniformly for $1\le n\le\sqrt M$ the limiting mass in those larger neighborhoods is arbitrarily small by making their widths small. Indeed they correspond to finitely many radial annuli of small volume inside a bounded ball and $\widehat h$ is bounded. Apply the smooth assertion for the second filter with $g=1$ at arbitrarily small tolerance and failure probability. Its output norm bounds the cost of replacing the smooth first filter by $1_H$ **at every time** by the spectral theorem. The same approximation applies in the limiting integrals. Intersect the two events and take the larger lower time constant and smaller upper time constant for the two applications. This proves the theorem including endpoints and possible spectral atoms.

**Connection with the pulse tests.** The conclusion for a fixed-wavelength-size input in (V27) can also be made simultaneous over the time interval with the static speed $1/n$. For a fixed relative interval containing one, use magnetic fields concentrated about $-n e_1$ in the unscaled Fourier variable, with polarization orthogonal to $e_1$. For instance take the curl construction of V, Section 3 in unscaled coordinates with increasingly large fixed envelope size. For the $n$ used here this is a compact family of smooth inputs with common support and uniformly bounded derivatives since $1\le n\le\sqrt M$ and the pre-normalization norm is bounded below. The proof of (U1) applies uniformly on such a family, or use a finite $L^2$ net, contraction and a union bound. Take the envelope size large enough that at least $1-\epsilon/10$ of the Fourier mass is mapped inside the velocity ball of half the requested radius, at frequencies in a fixed smaller closed subinterval. Use a Lipschitz test one there and zero outside the requested ball, rescaled by its Lipschitz constant, with sufficiently small tolerance. This gives the first inequality of (V27) simultaneously. For the second use a smooth positive filter supported in $I$ and one on that smaller subinterval, applying (U1) also to this filter. Its initial filtered field has norm at most $1/\sqrt2$ and can be cut back to a ball of fixed radius in wavelengths with arbitrarily small norm loss, by the same finite-speed truncation as above. Propagation with the sharp filter preserves the comparison, giving the second inequality after division by the input norm. This argument does not improve the narrower receiver of (V19).
