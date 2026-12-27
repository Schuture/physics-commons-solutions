# From staggered grid phase averages to continuum Maxwell

**Proved**, with the **computer-assisted (certified)** continuum inputs of [Example 3](examples.md). The bounds are intentionally loose. Their purpose is to justify the limiting observable and an order of limits. They do **not** give small continuum error bars on our affordable meshes. The argument deals with arbitrary degeneracies and has no minimum level-spacing hypothesis.

## 1. Result

Take the smooth host and ellipsoid profile in Example 3. Allow any odd integer site pitch $A\ge1$, $L^3$ possible sites, $P=AL$. Let $N$ be the even mesh density per unit side and use [the staggered curl](../sim/methods.md) of order six or eight, with either grid registration. Use the phase in cycles, $\theta\in\mathbb R^3/\mathbb Z^3$, and let $T_0=2\pi\sqrt3$. Write $D_P(f),g_P(f)$ for the expectations with a **uniform phase** of the two arithmetic densities $D,g$ of Section 1 there, with the ensemble average included. Thus $P^3 D_P$ is a count per unit frequency and $g_P$ a sum of absolute velocities divided by $T_0$ per unit frequency. Use a superscript $N$ for the analogous lattice quantities. Frequencies are in $J^\circ=(.606,.618)$.

Consider either the independent activation and uniform marks of Example 3 or the ordered control, all sites active with the same uniform mark. For both laws these continuum expectations have continuous densities. The simple-level prescriptions in the numerical methods, with the convention below at multiplicities, give those densities at **every fixed frequency** after phase integration. Both densities are strictly positive for $p>0$ wherever $B(f)>1$ in [(A10)](interior.md), in particular at $.612$. With the subscript $A$ denoting one site along each axis, the ordered law satisfies
$$
              D_P=D_A,\qquad g_P=L^2 g_A .                           \tag{GR1}
$$
For independent marks under (F2) and $P\ge3$, $g_P(f)\le G(P)$ in [(W1)](winding.md). In particular the strictly positive response decays at least exponentially up to a polynomial in $P$ if $A=1$ and $0<p\le10^{-21}$.

For all even $N\ge 10^{11}$ both lattice quantities are also continuous densities. At fixed $P$,
$$
 \begin{split}
 D_P^N&\longrightarrow D_P\quad\text{locally uniformly},\\
 |g_P^N-g_P|&\le
 \frac{W_0 J_0}{T_0}
  \left[\sqrt{48 J_0 H E}+2m_0\sqrt3\,L_1 E\right],\qquad
 E=2 A_0\,10^{16}/N^2,                                                \tag{GR2}\\
 m_0&=L^3,\qquad J_0=2(1+16P)^3,\qquad d=.002,\qquad
 A_0=100/d^2,\quad L_1=A_0/P,\qquad H=1000/(P^2 d^3).
 \end{split}
$$
Use $W_0=m_0$ for independent marks and $1$ for the ordered control. The velocity estimate is uniform throughout the window. In particular there is an absolute bound $C(P^{13/2}/N+P^8/N^2)$ on the error for these laws. A sufficient simultaneous limit at fixed pitch is e.g. $N\ge P^7$, which gives vanishing absolute error. Exponentially small absolute error can be obtained by exponential refinement.

There is a third case. Continuity and (GR2) also apply to the [disorder scan](../sim/methods.md) and its ordered control, with $W_0=1/(16\kappa)$, $\kappa=.0015$. Use (GR1) for that control, without the occupation and positivity assertions in this case. These bounds concern the exact averaged statistic. The fixed phases, Monte Carlo errors, typical values, estimates of solver errors and mesh comparisons in [the study](../NUMERICS.md) are separate. (GR2) is too expensive to substitute for the mesh comparisons.

## 2. Uniform low-band accuracy

Use all $P$-periodic configurations with common site factor $8\psi_i$ and arbitrary amplitudes $0\le t_i\le 2$, lifting twists as usual. Thus $1\le\varepsilon\le22$, $a=\varepsilon^{-1}$. We may take
$$
            \|\nabla a\|_\infty\le b=4096,\qquad
            \|\nabla^2 a\|_\infty\le 10^{10}.                         \tag{GR3}
$$
Indeed the first two derivatives of the degree-32 binomial tail as a function of its success probability are bounded by $32,2\cdot32^2$, by differencing the coefficients once and twice. Use $|\partial_i u|\le 2\pi$, $|\partial_{ij} u|\le 2(2\pi)^2$ in the [gap certificate](../cert/certificate.md), including the spatial scale. For the bump the quintic has first two derivatives bounded by $2,60$. In its transition zone the ellipsoidal radius is at least $.65$ and its gradient and Hessian have norms $\le1/.24$ and $\le 2/(.65\cdot.24^2)$. These bounds give (GR3) by the chain rule, with the same gradient bound for $\varepsilon$. All coefficients are $C^2$ across the transition endpoints.

Use the magnetic form $\langle X,aX\rangle$ with $X=CH$, $C=\operatorname{curl}/(2\pi)$, on transverse fields. On the grid use the magnetic-to-electric curl with multiplier $i q\times$ and the corresponding sample inner products and $a$ on electric edges. These forms give precisely the positive squared frequencies by eliminating the electric component. Include **two** zero entries for the zero momentum in both rank lists. Use unitary Fourier transforms for both norms. For grid comparison take labels
$$
    p=(k+\theta)/P,\qquad -PN/2\le k_i<PN/2,\qquad
         k_i\in\mathbb Z,\quad 0\le\theta_i<1 .
$$
The grid transform has the phases at the actual component locations. We have
$$
 (2/\pi)|p_i|\le |q_i|\le |p_i|,\qquad
   |q-p|\le 2|p|^3/N^2,\qquad |q-p|\le 2|p|^2/N.                      \tag{GR4}
$$
In the first inequalities use the sine chord bound and positivity of the remaining arcsine series. In the next one use $x-\sin x\le x^3/6$ for $x\ge0$, and finally $|p|\le\sqrt3 N/2$.

Here is the accuracy claim. For each ordered squared frequency in **either** list through one, the other list reaches that rank and its value there is at most the first value plus
$$
                     E_\lambda=10^{16}/N^2.                          \tag{GR5}
$$
The vacuum comparison bounds the number through one on either list by $J_0$, since $|p|\le(\pi/2)\sqrt{22}<8$ suffices for the vacuum count. Thus the grid dimension is sufficient in our range. The estimate is uniform including at multiple eigenvalues and for every phase.

Take any unit $H$ in such a lower spectral span. The form operator on $H$ has norm at most one and $\|X\|\le\sqrt{22}$. In the following norm estimates $|p|$ denotes the Fourier multiplier. We claim
$$
             \||p|X\|\le M=10^6 .                                    \tag{GR6}
$$
Write $\partial_i^h$ for translation difference along $e_i$ divided by $2\pi h$, using $h=1/N$ on grid and any $h>0$ in continuum. Its joint symbol magnitude $s$ is bounded by $|q|$ on grid and $|p|$ in continuum. Testing the form operator against $\sum_i(\partial_i^h)^*\partial_i^h H$ costs at most $\|sX\|$ by transversality, since $\|s^2 H\|\le\|s X\|$. Translations commute with the curls. Taking the difference of the product $aX$ on each component grid gives
$$
            \|sX\|^2/22\le \|sX\|\left(1+\sqrt3 b\sqrt{22}/(2\pi)\right).
$$
The positive term uses translated $a$ and the error uses $\|\partial_i^h a\|_\infty\le b/(2\pi)$ from (GR3). In particular $(\pi/2)22(1+\sqrt3 b\sqrt{22}/(2\pi))<2\cdot10^5<M$. Now $|p|\le(\pi/2)s$ on the grid, and in continuum take the lower limit as $h\downarrow0$ in the squared Fourier sum. This proves (GR6).

Transfer from continuum to grid by first discarding labels outside the grid box. Their $|p|$ is at least $N/2$. Thus the loss of squared magnetic norm is $\le 88/N^2$ and the discarded curl has norm at most $2M/N$. In either direction on the box, rotate the magnetic coefficients taking the old momentum direction to the new one in their joint plane. Use identity for equal directions or zero. This preserves transversality and norm, using the same pair for the zero entries. Regard both sets of curl coefficients temporarily as continuum Fourier polynomials. For one label the curl changes by at most $|p-q|\,|H_p|$, since the curls rotate with the momentum and scale in its length, and the rotation angle is the angle between the momenta. Write $X_0$ for the original curl, initially interpreting a grid input as such a polynomial. Write $\Delta$ for the change to the transferred coefficients, including any truncation. Then
$$
 \|\Delta\|\le 10 M/N,\qquad
 \||p|^{-1}\Delta\|\le10M/N^2,\qquad
 \||p|(X_0+\Delta)\|\le 2M .
$$
Use (GR4), $|p||H_p|\le(\pi/2)|(X_0)_p|$ in the box, (GR6), and zero for the inverse multiplier at zero. Since $\||p|a X_0\|\le M+\sqrt3 b\sqrt{22}\le2M$ by the product rule, the continuum form change is bounded by $140M^2/N^2$ by expanding to first and second order in $\Delta$.

For clarity, here is the required **quadrature** estimate. The grid-side curl polynomial $Y$ in this comparison has $\|Y\|\le5$ and $\||p|Y\|\le2M$. Translate the component samples by $z$ uniform on the centered cube of side $1/N$. The exact continuum form equals the mean sampled form with both $Y,a$ translated by $z$, by tiling. The sampled change $B_z=Y(\cdot+z)-Y$ has norm $\le 13 M/N$ by Parseval, since all frequencies belong to the box. Its average has multiplier $\prod_i \operatorname{sinc}(\pi p_i/N)-1$ on $Y$, where $\operatorname{sinc}(x)=\sin(x)/x$ with its continuous extension. The multiplier is bounded in absolute value by $20|p|^2/N^2$ by the centered second-order remainder for an exponential. The discrete Parseval estimate on the original samples gives
$$
 \||p| a Y\|_{\rm grid}
   \le 2(2M+\sqrt3 b\cdot5)\le 5M
$$
by the same difference product rule and $|p|\le(\pi/2)s$. Thus the cross term with the averaged $B_z$ costs $\le400M^2/N^2$, including the factor two. The quadratic term with $B_z$ costs $\le169 M^2/N^2$. Terms with $a(\cdot+z)-a$ and one or more $B_z$ cost at most
$(b/N)(10+13M/N)13M/N$. On $|Y|^2$ alone the linear change of $a$ averages to zero and the remainder costs $\le25\cdot10^{10}/N^2$ by (GR3). In total the quadrature error is $\le 1000 M^2/N^2$. This argument accounts for aliasing and different component locations, without assuming an order of convergence of Fourier coefficients at a fixed wavevector.

Apply the variational characterization to the transferred span, dividing by at least $1-88/N^2$ for the magnetic norm. This proves (GR5). In particular the numerical host has clearance $\ge3d$ on $J$ when $N\ge10^{11}$, by the continuum clearance $4d$ and the bounds in both directions near these positive frequencies.

## 3. A coordinate shared by all active marks

Work first at a fixed nonempty activation set of size $m$. Use the normalization of (D10), $U_i(H,E)=\sqrt{8\psi_i}\,E$, $\eta_i=1/t_i$, **eight times** the numerical inverse amplitudes. The kernel $K=f U (D-f W_*)^{-1}U^*$ is likewise eight times the kernel in the code. The discrete first-order pencil uses the adjoint staggered pair of curls in place of the continuum curls, and the same elimination gives the numerical electric formula. Both versions have
$$
       \|K_f\|\le A_0,\qquad
       \|K_{\theta_i}\|\le L_1,\qquad
       \|K_{\theta_i\theta_i}\|\le H,\qquad
       \|K_{ff}\|\le 1000/d^3 .                                      \tag{GR7}
$$
Use periodic fields, absorbing the phase into the curl symbols, and site spaces in the same gauge. In these coordinates $U$ and the dielectric are phase independent. For (GR7) differentiate the weighted resolvent with norm at most $(2d)^{-1}$, a bound valid also up to $2E_\lambda$ outside $J$. The norm of $U W_*^{-1/2}$ is $\le\sqrt8$. First phase derivatives of the curl have norm at most $1/P$, second at most $100/P^2$. Indeed for the grid the first scalar derivative in momentum is cosine times a partial sum for $(1-z)^{-1/2}$ with $z=\sin^2(\pi p_i/N)$, and the second bound follows by differentiating that polynomial times cosine. Spectral values are periodic in phase by the gauge transform, also on the staggered grids. For the latter, crossing the Fourier box adds modulus-one component phases when a label wraps, and flips the corresponding sign in $q$ in accordance with the half-grid offsets. Equivalently apply the original local stencil in a seam gauge.

Write $\eta_i=r+\zeta_i$ in the following integration rules, with $r\in [l,h]$ and density $w(r)$ against $dr$ conditional on an outer integration. This density need not integrate to one before the outer integration.
* For independent uniform $t_i$ use each possible minimizing index for $r=\min_i\eta_i$ with its offset zero, and integrate the remaining $\zeta_i\ge0$ with Lebesgue measure. Then $l=1$, $h=\infty$, $w(r)=\prod_i(r+\zeta_i)^{-2}$. This follows by a change with determinant one and ties have measure zero.
* For a common uniform mark all offsets are zero, $l=1$, $h=\infty$, $w(r)=r^{-2}$.
* For the scan use $l=8(c-\kappa)$, $h=8(c+\kappa)$, $w(r)=1/(16\kappa)$ and $\zeta_i=8w_{\rm scan} X_i$ where $w_{\rm scan}$ is the parameter called $w$ in Section 5 of the numerical methods. Average over the corresponding $X_i$, independent or common.

In every case $l+\zeta_i\ge1$, $0<w(r)\le w(l)$ on the interval, the weight is Lipschitz there with constant at most $2m_0 w(l)$, and the outer integral of $w(l)$ is at most $W_0$. Expectations over activation are included at the end, with zero for the empty set.

Let $\lambda_j$ denote the upper variational values of $K-\operatorname{diag}\zeta$ in descending order. Put
$$
 u_j=\min((\lambda_j-l)_+,h-l).
$$
Only ranks above the threshold $l$ before clipping need be used. In particular add zeros for unused ranks if a space is too small. Around that threshold and above it there are only isolated eigenvalues of finite multiplicity, by the even multiplier truncation argument of [(D3)](spectral-average.md) for the entire torus, since $l+\zeta_i\ge1$. Each $u_j$ is continuous, with coordinate Lipschitz bounds (GR7), by the variational principle.

Here is a useful identity for $r\ge l$, with no upper restriction on $r$. Count the positive frequencies strictly below $f$ for $\varepsilon(r)=\sigma+\sum_i 8\psi_i/(r+\zeta_i)$ and for the host. The difference of these counts is exactly
$$
                     \#\{j:\lambda_j>r\}.                            \tag{GR8}
$$
Indeed the difference vanishes for large $r$ by the host gap. As $r$ decreases the material increases, and each passage of $f$ corresponds by elimination to equality $\lambda_j=r$ with the same multiplicity. Each contributing rank crosses in the required direction, since a plateau would contradict discreteness in $r$, and the ranks are continuous and monotone. This proves (GR8), including the convention at equality. It also proves $u_j=0$ beyond $J_0$. The argument holds for the grid. By (GR5) the count for any such material on the grid lies between the continuum counts at $f\pm2E_\lambda$ (their squared shifts exceed $E_\lambda$), with the host counts identical there. The reverse bracketing holds as well. Apply (GR8) to all $r$ and then (GR7). We obtain, for every phase, offset and frequency,
$$
                       |u_j^N-u_j|\le E .                           \tag{GR9}
$$
This avoids approximating an inverse between source spaces of different dimensions.

## 4. Integrated and pointwise crossing rules

Each fixed smooth periodic dielectric from these laws has a level at a given $f>0$ on a phase set of measure zero by [the witness and determinant proof in Section 2 of B](bloch-tail.md), rescaled to side $P$. The same holds for the grid. In Fourier coordinates the finite electric matrix is
$$
 \operatorname{diag}_p((q\cdot q)I-q q^T)-f^2 S ,
$$
with $S$ positive definite, independent of twist and block diagonal in the three components. Continue the polynomial-trigonometric formula in the first twist to large positive imaginary part. Write $Q$ for the diagonal of first components $q_1$. Every diagonal entry tends to infinity in modulus, by the leading sine power. Group components 2 and 3 together. Their block is $\operatorname{diag}(Q,Q)^2$ plus a fixed matrix, and the coupling to component 1 is $-Q(q_2,q_3)$ in diagonal notation. Thus the subtracted term of the Schur complement tends to $q_2^2+q_3^2$, by factoring out the two big diagonals before inverting. The complement tends to $-f^2 S_1$ which is invertible. For each fixed pair of the other real phases the determinant is therefore a nontrivial analytic function. Its real zeros have measure zero. This proves the assertion. In particular saturation and deletion endpoints, and the finite endpoints $l,h$ in the rules above, have no levels for almost every phase at each fixed $f$ with other data fixed.

In the following formulas $\int_{\rm out}$ means all outer integration just specified, including activation. We claim
$$
 \begin{split}
 P^3 D_P(f)
    &=\partial_f\int_{\rm out}\int_{[0,1]^3}
                       \sum_{j=1}^{J_0}\int_l^{l+u_j} w(r)\,dr\,d\theta,\\
 T_0 g_P(f)
    &=\int_{\rm out}\int_{[0,1]^3}
                    \sum_{j=1}^{J_0} w(l+u_j)\,|\nabla_\theta u_j|\,d\theta .
 \end{split}                                                         \tag{GR10}
$$
The same formulas hold on grid. The first primitive counts excess levels by (GR8). At fixed $f$, for almost every phase the active clusters are separated from the endpoints and only isolated finite-rank projections are involved. Differentiating their weighted cumulative sum gives the sum of $w(\lambda_j)A(a_j)$ over the open crossings, using a site-orthonormal eigenbasis and (D10). This follows by taking a contour projection onto each cluster and transporting an orthonormal frame by projection and orthonormalization. In the finite matrix thus obtained the derivative of the trace of the scalar primitive at a scalar matrix is the scalar weight times the trace derivative. Basis derivatives cancel at a scalar matrix. The derivative sum is continuous there in $f$ by the same cluster argument and continuity of $w$. Difference quotients are bounded by $J_0 w(l) A_0$. Dominated convergence shows that the first formula defines a continuous function of $f$.

To see the second identity first as a density almost everywhere, use the monotone change of variable through $r$ as in (D6), (D11)–(D13). At crossings, for a site unit vector $a$, the tested forms for the frequency derivatives in $r,\theta_i$ are
$$
                  \partial_r f=1/A(a),\qquad
                  \partial_{\theta_i}f=-b_i(a)/A(a).
$$
Indeed $\partial_r\operatorname{diag}\eta=I$. On compact $r$ ranges the positive ranks in the window are locally Lipschitz in all parameters, by relative form comparison in $r$ and bounded first-order perturbation in twist, as in (20). At a.e. $(r,\theta)$ these partials exist and their values agree within each multiple cluster. As in (D13), testing the convergent eigenvectors against the original cluster shows the corresponding forms are scalar there in the physical metric. Since $\partial_r f=1/A(a)>0$, $A(a)$ and the $b_i(a)$ are constant on the site unit sphere of such a cluster. This proves the change of variable with the multiplicity convention (D7), by the Lipschitz line argument of (D6) applied first on bounded ranges. Almost everywhere in $(f,\theta)$ at interior crossings one has $\partial_{\theta_i}u_j=b_i(a)$ as well, by the ordinary tested perturbation identity for the ordered eigenvalues of $K-\operatorname{diag}\zeta$. At an equality between ranks all existing derivatives in one coordinate agree, since ordered differences are nonnegative and vanish there. Thus after the Jacobian cancels one obtains the second formula. It defines a continuous representative by Section 5 below.

The same last argument at **each fixed $f$** shows that the shared-coordinate velocity formula in (GR10) is obtained by summing $w(\lambda_j)\|b(a_j)\|$ over interior crossings for almost every phase. Use any orthonormal site basis of a multiple crossing. Partial differentiability in $\theta$ at fixed $f$ holds almost everywhere by the one-variable Lipschitz theorem and Fubini. This proves also the density interpretation of the scan and the ordered estimators, including the convolution in the ordered scan. With common marks, folding gives a union of the one-site spectra at $(\theta+k)/L$, $k\in\{0,\ldots,L-1\}^3$, by the translations in (A10). Derivatives in $\theta$ hence include $1/L$, and integration maps the sectors onto equal phase subcubes. This proves (GR1) in density almost everywhere and then everywhere by continuity. The estimate (W1) passes to the continuous density by integrating over all phases and shrinking intervals.

There is a subtlety for an **independent tagged** estimator. We justify the following pointwise convention. At each crossing as $\eta_i$ alone varies use the sums of $A(a)$ and $\|b(a)\|$ on an orthonormal basis of the **full** site kernel, each times $\eta_i^{-2}$. Sum over tags after conditioning. For the count, this is (D12), for the velocity it agrees in integrated measure with (D12) by the scalar-form argument there, applied also to twists and using Fubini over phases. The pointwise convention here for a multiple crossing need not use a maximum physical derivative norm. On the grid the same (D12)–(D13) proof applies, since endpoints and deleted levels have measure zero by the phase argument and the same inverse identities hold. In this proof the whole active field-to-site map on a cluster is injective by the host gap, so the identity for $A(a)$ using the sum of mark responses still holds.

We show continuity of the expected tagged sums, to upgrade that equality of densities to every frequency. Fix $f$. Almost surely in the phase and other marks the deletion is invertible there and no endpoint contributes. The tagged eigenvalues $\eta_i>1$ are isolated eigenvalues of the reduced operator $L_i$ of (F7), with no accumulation at one. One can see isolation directly from the full block: at any root $\eta_i\ge1$ its essential upper bound after subtracting all $\eta$ is strictly negative by (D3) on the whole torus, and the other block is invertible. Elimination preserves finite kernel and closed range, by invertible triangular factors. The same holds a little below one. The tagged operator is bounded and locally analytic in the other inverse marks and twists and in $f$, as is the lift of a tag vector to the full kernel at a root. The lift has the tag itself as its tag component.

At almost all these parameter points the ordered isolated roots have partial derivatives in each other inverse mark and phase, by local Lipschitz estimates and Fubini on countably many neighborhoods. The same tested-vector argument used above makes every such compressed derivative scalar in the tag metric. On a tag unit vector with lift $a$ (not renormalized), the derivative in $\eta_k$, $k\ne i$, is $-\|a_k\|^2$ by differentiating the inverse in (F7), and that in $\theta_j$ is $b_j(a)$ by differentiating the elimination. Thus the **full** Gram form of the lift is scalar too, since the tag has norm one. At a multiple root the $b_j$ therefore are scalar on the full unit sphere. As $f'$ tends to $f$, bases in the tagged cluster can be taken convergent along subsequences by finite-rank projection continuity. For distinct split roots they are mutually orthogonal in the tag metric. Their lifted limits are orthogonal up to common scaling by the Gram assertion. Within any remaining equal roots the lift can be orthonormalized. Consequently the count trace and the sum of norms of the velocity forms have the same limit for every such subsequence. Endpoint gaps and invertibility persist locally. This proves almost sure continuity at each fixed $f$ with the stated convention, regardless of choices at exceptional multiple roots. There are at most $J_0$ crossings through a tag by monotonicity, invertibility of the deletion and the vacuum count, and (GR7) dominates each term. This gives continuity under expectation. The same argument covers one active site without a deletion block. Translation now permits the single-tag estimator with multiplier $pL^3$ as used in the code.

To prove strict positivity when $B(f)>1$, restrict first to all sites active, a positive probability. At zero offsets some phase has $\lambda_1>1$ by folding. This persists for all sufficiently small offsets. For each such fixed offset the continuous function $u_1$ cannot be constant positive, since that would give an actual level $f$ at a fixed $r>1$ for all phases, violating the witness. Thus the integral of its gradient norm is positive by absolute continuity on coordinate lines. The weight is strictly positive and the small offsets have positive outer measure. This proves the assertion for $g_P$, and $A(a)>0$ in the counts gives it also for $D_P$.

## 5. Stability of the derivatives

We give the argument for the velocity first. On a coordinate line in phase, for $a=l$ or finite $a=h$ put
$$
                    S_j=\sum_{k\le j}(\lambda_k-a)_+ .
$$
It is the supremum of traces of $K-\operatorname{diag}\zeta-a$ over orthonormal families of size at most $j$, including the empty family. To see this, project onto the isolated positive eigenvectors and note that each receives weight at most one with total at most $j$. The optimal family uses the first available positive eigenvectors. Each test trace has second derivative bounded below by $-jH$ by (GR7). Adding $jH\theta_i^2/2$ thus makes the supremum convex on the line, including across phase seams in the periodic gauge. The distributional second derivative of $S_j$ over a cycle has total variation at most $2jH$. Indeed its negative mass is at most $jH$ and its total mass is zero by periodicity. Equivalently use periodic smoothing and integrate the positive and negative parts of the smooth second derivative. A clipped value $u_j$ is a difference of adjacent sums at the lower endpoint, less the same difference at a finite upper endpoint, so this bound becomes $8jH$. It holds for both models.

Let two sets of these functions differ in sup norm by at most $E$ for each $j$. Integration by parts on the periodic lines for the difference $v_j$ gives
$$
 \int_{[0,1]^3}|\nabla v_j|^2\,d\theta\le 48jHE .                    \tag{GR11}
$$
Indeed the second derivatives along each axis have variation at most $16jH$ for that difference. One can smooth periodically first, preserving these bounds, and take the limit in the first derivatives in $L^2$ by Lipschitz regularity. Use (GR9), (GR11) and Cauchy–Schwarz for the change of gradient in (GR10). For the change of weight use its Lipschitz bound and $|\nabla u_j|\le\sqrt3 L_1$. This proves the velocity bound (GR2). Comparing two frequencies the same way with $E=A_0|f-f'|$ gives continuity, with an explicit modulus. This argument is why a bound on the low-band **values** suffices even near unresolved crossings.

For the counts we apply semiconvexity separately to partial sums of eigenvalues. At fixed offsets and phase, for each rank one already has uniform convergence in frequency of **both** positive parts $(\lambda_j-l)_+$ and $(\lambda_j-h)_+$ when $h$ is finite. Indeed repeat (GR8)–(GR9) with just the lower threshold $l$ and no clipping above. Thus the sums $S_j$ for each threshold converge uniformly in frequency. On a neighborhood of any interior frequency, add the same quadratic correction with second derivative $j\,1000/d^3$ to all these sums so they are convex. At a point where a continuum sum is differentiable, derivatives of the corrected grid sums, or their one-sided slopes, converge to the continuum derivative even when evaluated at moving points $f_N\to f$. This follows by bounding them between secants to $f\pm\epsilon$ and then decreasing $\epsilon$. At a multiple eigenvalue the individual ordered ranks need not have such a property. But for any cluster strictly between the thresholds, the sums **through both ends of the cluster** are differentiable in the continuum at $f$. This follows from the separated-projection trace argument above. For the approximants evaluated at $f_N$ the group stays separated and interior, and its derivative trace therefore converges. Replacing the individual weights of that group by their common limit costs $o(1)$ times the fixed bound $J_0 A_0$. At each fixed $f$ the endpoints are absent for almost every phase. Only finitely many groups can be involved and no others enter from below $l$, using (GR8)–(GR9) also with a slightly lowered threshold (allowed down to $l-1/4$ since $t_i\le 2$ was allowed). These arguments and dominated convergence give $D_P^N(f_N)\to D_P(f)$ along every such sequence, proving local uniform convergence by compactness.

**Numerical.** See [grid.py](../code/grid.py) and [output](../data/grid.log) for independent small tests of the symbol, rotation, weighted differences, quadrature, index comparison, multiple lifts and clipped derivative bounds. The complex-phase Schur test includes a shift of two imaginary cycles at which the limiting cancellation is still inaccurate, then three cycles. The proof of nonflatness uses the limit in exact arithmetic.
