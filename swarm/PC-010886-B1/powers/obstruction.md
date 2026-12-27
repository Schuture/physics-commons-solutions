# What is needed at dimension three

Write $\mathcal E_r$ for the spins at max distance at least $r$ from the origin, and
\[
 q_W(r)=\max_i\|\mathbb E[W_i\mid\mathcal E_r]\|_\infty
\]
for a finite list of bounded centered, spin-even lattice observables $W_i$ at the origin, assumed to have centered approximants on cubes of radius $m$ with supremum error $O(e^{-cm})$. This includes $J,U$ of [charge.md](charge.md). The following spectral condition is used only where specified.

**Hypothesis P.** In the even germ space of [O1](../scaling/germ.md) there is no nonzero primary vector of energy 3 fixed by $O(3)$. Here "even" refers to spin reversal, "primary" means annihilated by all $K_i$ of O3, and energy means a dilation eigenvalue. This condition will not restrict any additional eigenvalues strictly between $E$ and 3.

**Proved** (the second inequality conditional on P). For every $\epsilon>0$, and some $\rho>0$ under P,
\[
           q_J(r)\le C_\epsilon r^{-3+\epsilon},\qquad
           q_U(r)\le C r^{-3-\rho}.                                  \tag{R1}
\]
The method is related to the large-scale insertion argument of [Huang, §§33.3–33.4 and (34.3)–(34.4)](https://hexagonmath.org/pdf/2612.02399v2). Here the symmetric part suffices, and the obstruction is identified by elementary unitarity at very low energies.

## R1. Extracting an insertion

Suppose along $R\to\infty$ we have $q_W(R)=Q\ge c R^{-\alpha}$, and
\[
       q_W(r)/Q\le C(r/R)^{-\alpha}\quad (1\le r\le R).
\]
We may also have $q_W(r)/Q\le C(r/R)^{-\beta}$ for $r\ge R$. Use $\beta=0$ if there is no such extra information, by monotonicity. We claim that after extraction each component defines an exterior functional with predictions on spheres of every Euclidean radius $s>0$ of the form
\[
        u_i(s)=s^{-D}v_i\quad\text{in unit coordinates},\qquad
        v_i=\sum_{\beta\le\lambda\le\alpha} (v_i)_\lambda .               \tag{R2}
\]
These are centered spin-even vectors in the Hilbert space of O1, with at least one nonzero. Here is the precise assertion and proof.

Test $W_i/Q$ against a cylinder of spin smears supported at positive distance from the origin. For each rational $a>0$ project to the lattice layer at Euclidean radius $aR$, first truncating the observable at radius $aR/10$ in max norm. This last truncation costs $o(1)$ after division by $Q$. The layer projection has supremum norm at most
\[
       C\max(a^{-\alpha},a^{-\beta})+o_a(1)
\]
by conditioning first on $\mathcal E_{\lfloor aR/3\rfloor}$. For tests farther out it gives the same pairing up to $o(1)$ by separation. Extract jointly weak representatives $X_{i,a}$ by D1 of [channel.md](channel.md) for all such layers. For rational $s>a$, let $u_i(s)=U_{1/s}P_s X_{i,a}$, using the notation there. This is independent of $a<s$. Indeed the exterior pairings against all cylinders outside radius $s$ are independent of $a$, and their continuum closure contains the radius-$s$ germ by O1. The limiting functional on those tests is pairing with $U_s u_i(s)$ by (D1). For $t>s$ rational, $u_i(t)=(s/t)^D u_i(s)$ by projection as in (D2). Their norms are bounded by $C\max(s^{-\alpha},s^{-\beta})$ by taking $a$ near $s/2$. Project on each discrete eigenvalue. As $s\downarrow0$ this excludes those above $\alpha$ and as $s\to\infty$ those below $\beta$. This proves (R2), with finite sums by compactness. The formula now applies to arbitrary radii by intervening rational radii and O1.

For nonvanishing, take a fixed component on a subsequence and a test $Y_R$ on $\mathcal E_R$ of $L^1$ norm one such that $\mathbb E[W_i Y_R]\ge Q/2$. One can use a signed normalized indicator of a set near the essential supremum in absolute value. For this test truncate $W_i$ and project as above with $a=1/8$. The truncation error is controlled by the first moment. Project $Y_R$ onto a spherical layer at $3R/4$. Its supremum norm is uniformly bounded by N1, and the pairing is unchanged by the projection. Apply (D2) along a further subsequence to the two projected variables. A zero $v_i$ would give zero pairing, a contradiction.

The vectors have all the signed-permutation symmetries of the components by equivariance of the limiting functional and totality of the exterior tests. For this purpose one may use nearest-site cells in [screen.md](../scaling/screen.md), since the moment convergence and all the bounds there hold unchanged. Translations of the insertions with $z/R\to x$ give the same limits with the test translated by $-x$. Indeed use a projected version at fixed small $a$, the translated tests converging in the mean-square comparison by the pair row bound and uniform moments. In particular on a compact set at positive clearance the convergence is uniform to a continuous function of $x$. Products of smears are permitted by uniform integrability after projection.

## R2. The low angular possibilities

We recall a short justification of the angular decomposition in this application. On each finite-dimensional primary space for $D$, split the orthogonal $SO(3)$ representation into irreducibles. Each has the type of spherical harmonics of some integer degree $j$. To see this directly, complexify and decompose into complex irreducibles. The infinitesimal generator of rotations about the third axis has eigenvalues $\mathrm i m$ with integer $m$ by periodicity. The weights in an irreducible have no gaps, since the two other rotation generators in complex combinations change $m$ by one in the two directions, by their commutators. A gap splits the span into invariant subspaces. A rotation reversing the third axis makes the weights symmetric, so there is weight zero. A nonzero such vector is fixed by the stabilizer of the north pole. Its matrix coefficients on its orbit embed the irreducible into functions on the two-sphere. Some harmonic projection is nonzero, giving the asserted type by the irreducibility argument in B6 of [graded.md](../bootstrap/graded.md). These arguments apply also to exclude a real intertwiner by complexification. The matrices act smoothly by the smooth projected symbols of O3.

By (B7), applicable to these primaries by O3, at energy below 3 only primary spins 0 and 1 are possible. All nonconstant spin-even energies are at least $E>1$, and the primary spin 1 has energy at least 2. Thus below 3 the only possible nonzero descendants are first translations of scalars, transforming as vectors. Indeed at each energy the orthogonal complement of primary vectors is spanned by translations from one unit lower, by adjointness. Translations of the constant vanish.

No ordinary vector occurs in a symmetric rank-two tensor restricted to proper cubic rotations. A vector fixed along the first axis is fixed by a quarter turn there. A symmetric matrix fixed by that turn is diagonal with the last two entries equal, and is fixed also by a half turn reversing the first axis. This proves vanishing of any intertwiner, using the three axes. The cubic invariant matrices are just scalar matrices. Therefore a symmetric tensor transforming under the cubic group, supported at energies below 3 as in (R2), is $\delta_{ij}v$ with $v$ a sum of scalar primaries of energies $\lambda>1$.

At energy exactly 3 the spin-even vectors invariant under the full signed permutation group are precisely the $O(3)$-invariant primaries. Indeed spin 2 primaries are traceless symmetric matrices, with no cubic invariant. Primary vectors and translations of scalars have none either. The only possible further case is translation of a spin 1 primary at energy 2. Its only candidate for an invariant under proper cubic rotations is the divergence, by the scalar matrix calculation (skew matrices are vectors). This divergence is zero by equality in (B7) for $l=1$, the squared norm being $2(2-2)\sum_i\|w_i\|^2$. Higher translations cannot contribute since $E>1$. Finally invariance under central reflection removes pseudoscalars.

## R3. Excluding slow decay

If the first estimate in (R1) failed for $0<\epsilon<1$, take successive unbounded records of $R^{3-\epsilon}q_J(R)$. Apply R1 above with $\alpha=3-\epsilon$. By R2 the extracted insertion has form $\delta_{ij}v$ with $v\ne0$ a sum of scalar primaries. Write $F_v(x)$ for its limiting scalar pairing with an arbitrary fixed product of smooth spin smears away from $x$.

For a smooth test function $h$ supported at positive distance from those smears, take $f(z)=R^2 h(z/R)$ in (T4). The first consequence in T3 applies after integration against the smears with only polynomial losses, since the lattice normalization is $1/\sqrt{g_R}$ per mark. Divide the pairing by $R^3 Q$, with $Q=q_J(R)$. By uniform translated convergence and convergence of the discrete Hessian this gives
\[
                     \int (\nabla^2 h)(x) F_v(x)\,dx=0,                \tag{R3}
\]
where $\nabla^2$ denotes the scalar Laplacian. Thus $F_v$ is harmonic off the tests, distributionally.

Take the smears in disjoint small balls outside the unit sphere, and shrink them to distinct points $y_b$ there. By inversion in a unit sphere about $x$ and O1 the point version of the function near $x=0$ is
\[
       \Big(\prod_b|y_b-x|^{-2\Delta}\Big)
               \langle v,V((I(y_b-x))_b)\rangle,\qquad I(y)=y/|y|^2.
\]
The smoothness and continuity on such compact sets in O1 justify shrinking in (R3). In this formula differentiating in $x_i$ applies $K_i$ to the vector on the right, including the derivative of the prefactor. Indeed the derivative of $I(y-x)$ is $2z_i z-|z|^2 e_i$ with $z=I(y-x)$, and that of the log prefactor adds $2\Delta z_i$. This is exactly the field in O3. By adjointness, a second derivative in the pairing gives $P_i^2 v$ on the left, and hence $\sum_i P_i^2 v=0$ by harmonicity and totality of the interior point lists in O1. For a scalar primary $v_\lambda$ of energy $\lambda$, (B5) gives
\[
          K_j\sum_i P_i^2 v_\lambda=4(\lambda-\tfrac12)P_j v_\lambda,
 \quad \Big\|\sum_i P_i^2v_\lambda\Big\|^2
              =24\lambda(\lambda-\tfrac12)\|v_\lambda\|^2 .
\]
Use orthogonality at different energies. This contradicts $v\ne0$ and proves the first bound of (R1).

For the trace, under P choose $\rho>0$ so small that $[3-\rho,3+\rho]$ has no energy of an even cubic-invariant vector. This is possible by R2 and discreteness at bounded levels. Suppose $s^{3+\rho}q_U(s)$ is unbounded. Along a sequence making it tend to infinity maximize over integer $r\ge1$
\[
       \frac{r^3 q_U(r)}{\max(r/s,s/r)^\rho}.
\]
The maximum is achieved by the first estimate of (R1) with $\epsilon<\rho$. The maximizing $R$ tends to infinity, since after multiplication by $s^\rho$ the test at $r=s$ tends to infinity, whereas each bounded $r$ gives a bounded value. Comparing with every $r$ gives the two estimates for extraction with $\alpha=3+\rho,\ \beta=3-\rho$ by submultiplicativity of the penalty. In particular $Q\ge cR^{-\alpha}$ by testing a fixed radius with $q_U>0$. The result would be a nonzero even cubic-invariant vector in the forbidden interval. This proves (R1).

**Numerical.** The last check of [charge.py](../tests/charge.py) and [output](../tests/charge.txt) computes the trace-descendant norm from the reflected scalar kernel at four trial dimensions. The powers in (R1) are consequences of the limiting argument, with no numerical estimates of $\epsilon$ or $\rho$ needed.
