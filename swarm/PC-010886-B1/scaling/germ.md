# Two low eigenspaces of spherical prediction

**Proved.** This section supplies two critical inputs for the thermal limit. The odd one uses the two-list bound of [T. C. Huang, v1, Lemma 2.3, (2.14)–(2.15)](https://hexagonmath.org/pdf/2612.02399v1). The even simplicity argument is due to [D. Goel, Theorem 2.1 and Lemmas 2.2–2.6](https://hexagonmath.org/pdf/2612.07009v1). We give the proofs, using [N4 and the full-tuple moment input](screen.md). We use just the dilation spectrum, elementary angular projections and a first-order expansion. In particular we do not require a general expansion theorem for products of arbitrary critical fields. Denote the dimension of the spin by $\Delta=p/2$ and write $E=3-Y$ for the dimension inferred from the lattice bond. We have $1/2<\Delta<3/4$ and $2\Delta<E<2$, by the preceding exponent bounds.

## O1. Sphere projections

Write $U_g$ for the transformation of observations which moves spin insertions by a similarity or inversion $g$, multiplying each by the local length factor to power $\Delta$. For example $U_s\Phi(x)=s^\Delta\Phi(sx)$ and $I\Phi(x)=|x|^{-2\Delta}\Phi(x/|x|^2)$ for dilation and unit inversion. Equalities involving point fields are initially smeared. These transformations preserve joint laws by (B1) and moment determinacy and thus act unitarily on $L^2$, preserving products of bounded functions and carrying local sigma fields to their images. Smooth compact tests away from exceptional points suffice by density. The action of similarities is strongly continuous, first on continuous bounded cylinders by mean-square convergence, then by density.

Use the Euclidean unit sphere, write $\mathcal G_r$ for its radius-$r$ germ as in N4, and put
$\mathcal H=L^2(\mathcal G_1)$ over the reals. The conditional expectation onto this space is denoted $[\cdot]$. Inversion preserves $\mathcal G_1$ and acts on it as the identity. Indeed reflection positivity holds for all $L^2$ observations of the open ball. For the half-space it follows for polynomials in smooth smears by lattice plane conditioning as in [B2](../bootstrap/input.md), now using convergence of all smeared moments. One can use nearest-site cells instead of lower-corner cells there, since the same almost-everywhere limits and majorants hold. Conjugate by the map in B2, extend to all such observations by density, and use $U_s u\to u$ for $u\in\mathcal H$, $s\uparrow1$, since $U_s u$ is measurable inside the open ball. An orthogonal involution positive on the germ is the identity. By conditional independence from N4,
\[
        \langle[X],[Y]\rangle=\mathbb E[X\,IY]
                    \qquad(X,Y\text{ inside}).                 \tag{O1}
\]
If $F$ is exterior then $[F]=[IF]$. Every germ element is a limit of interior observations, by the same dilations, and the same holds from outside.

For $s=e^{-t}\le1$ the operator $S_t u=[U_s u]$ on $\mathcal H$ is a self-adjoint contraction by inversion. It obeys $S_{t+t'}=S_t S_{t'}$ by conditioning successively on concentric germs. More generally $[U_s X]=S_t[X]$ for any interior $X$. For exterior observations, prediction onto the radius-$s$ germ, then dilation back to the unit sphere, gives $S_t[F]$. These identities follow first with gaps and extend by $L^2$ approximation. Thus $S_t=e^{-tD}$ with $D\ge0$ by the square-root argument in [B4](../bootstrap/graded.md).

For $0<s<1$ the joint law of observations in two small disjoint open collars of radii $s,1$ has bounded density relative to the product of the marginals. Indeed the uniform lattice ratio bound in N1 holds for the collars, using a fixed covering by cubes. Pass to bounded continuous nonnegative cylinder tests, then to measurable tests by monotone classes. This gives the same bound on product rectangles, hence on their finite disjoint unions and all measurable sets. A countable set of generating coordinates suffices, with null sets handled by completion. It follows by restriction that $S_t$ at positive time is Hilbert–Schmidt, with a bounded kernel. More explicitly its matrix elements on the two germ spaces are integration against the restricted joint density on their product. The spaces are separable, so one may generate them modulo null sets by countably many observations. Therefore $D$ has finite-dimensional eigenspaces and only finitely many eigenvalues below each fixed level. Each eigenvector is essentially bounded by applying $S_t$ at positive time. We use the same bounded density argument for any fixed finite family of relatively separated closed balls or spheres, one region against the remaining union in succession.

**Point conventions.** For an ordered list $X$ of distinct points in the open ball write
\[
               V(X)=[\Phi(x_1)\cdots\Phi(x_m)] .
\]
These symbols exist as Hilbert limits of projections of products of smooth unit-mass bumps shrinking to the points. For lists omitting the origin, take inner products using (O1). The reflected kernel is smooth since all points in the reflected correlation are distinct. This proves the Cauchy property and smoothness by mixed difference quotients as in B2. For a single point the kernel is explicitly $(1-2x\cdot y+|x|^2|y|^2)^{-\Delta}$, which extends smoothly to the origin. In particular $\sigma=V(0)$ is a unit vector with eigenvalue $\Delta$, since $S_t V(x)=s^\Delta V(sx)$.

One can project each single spin first onto a small sphere about a fixed centre very near it, choosing disjoint spheres separated from any other regions in the calculation. This gives the same value in any joint moment against observations in those other regions by N4, initially for bounded tests and then by truncation. The single-spin projections converge smoothly in $L^2$ as functions of the point by the kernel just given, translated and scaled. The product of projected variables lies in $L^2$ with norm at most a constant times the product of their $L^2$ norms by bounded density on those disjoint spheres. Consequently $V(X)$ is smooth even at a configuration including the origin. The same construction permits point insertions in moments with any other fixed separated bounded germ observations, with continuity in all the spin positions. It gives the ordinary $S_m$ in the absence of further observations, by shrinking independent smears.

The $V(X)$ for distinct tuples away from the origin, including $V(\varnothing)=1$, are total. In fact one can first approximate a germ observation in $L^2$ by interior polynomials. Subdivide the support of each smooth smear into small cells, keeping just terms with disjoint cells in a product, and approximate by smooth smears on smaller closed subsets. The discarded terms have vanishing $L^2$ norm by the integrated Wick bound, since the diagonal has measure zero. Products of disjoint smears are integrals of the point projections by continuity. This argument also proves totality using nonnegative smears before taking linear spans and separately in each spin parity.

## O2. Which energies are present

Here are the required estimates on moments of two lists. On a finite graph write $S(A)$ for a spin moment and $W(A)$ for the full Wick sum of products of pair functions. Write $M(a,b;c,d)$ for the mass of two currents with sources $ab,cd$ in which their marked clusters are distinct, with the usual vacuum normalization. It equals $G(a,b)G(c,d)-J(a,b,c,d)$ in [F1](../finite.md). In particular
$0\le M(a,b;c,d)\le \operatorname{Cov}(\sigma_a\sigma_c,\sigma_b\sigma_d)$.
For distinct sites in two lists $A,B$ of even lengths $m,l$ one has
\[
 0\le S(AB)-S(A)S(B)
   \le 2^{m+l}\sum_{a\ne c\in A,\ b\ne d\in B}
         W(AB\setminus\{a,b,c,d\}) M(a,b;c,d).       \tag{O2}
\]
For two odd lengths, with extra distinct $x,z$,
\[
 |S(AB)G(x,z)-S(Az)S(xB)|
 \le 2^{m+l}\sum_{a\in A,\ b\in B} W(AB\setminus\{a,b\})
       \big(M(a,b;x,z)+M(a,z;x,b)\big).             \tag{O3}
\]

For clarity, exposing a component here fixes both internal currents and its vacant cut. The remaining normalized weight is a common partition factor times the two moments on the complement. In (O2) the left side is the mass in the $AB,\varnothing$ sector where a component meets $B$ oddly, by switching. Sum over at most $2^{m+l}$ choices of the labels $I$ on one such component. They meet $A$ and $B$ oddly, as do the remaining labels. Switch $I$ into the second current and expose its component. Bound the remaining moment by Wick and retain one cross pair $cd$ in each pairing, chosen deterministically, taking all the other pair factors on the full graph by Griffiths. The retained pair on the complement leaves the sector $cd,I$ with the marked clusters separated. Drop restrictions except that the component of $c,d$ misses $I$, expose that component, and do the same Wick reduction retaining a cross pair $ab$ from $I$. This gives (O2).

For (O3) switch $Bz$ between the two sectors. Only totals failing the parity test contribute to the absolute difference. In $AB,xz$ there is a component away from $x,z$ meeting $B$ oddly and hence $A$ oddly. Fix its labels $I$, expose it, retain $xz$ in the complement, and bound all the remaining first-current pairs there by Wick and Griffiths. Expose the component of $x,z$ with the restriction that it misses $I$, and keep a cross pair $ab$ in the list $I$ on its complement. This gives the first $M$. In $Az,xB$ a failure means that $x,z$ are in different components. Fix the labels in $AB$ on the component of $z$, expose it, and retain the pair $xb$ of $x$ in the second current on the complement, bounding all other pairs by Wick and Griffiths. Expose the component of $x,b$ which misses $z$ and the fixed labels, and retain $az$ on its complement. This gives the second $M$. In these reductions the discarded pairings are part of a single Wick matching and recoverable from it with the fixed labels and retained pairs specified. These are Huang's two reductions.

Pass to free exhaustion and the continuum at distinct points, first for coordinate-generic tuples and then by continuity. Each product has the same number of labels before and after reduction. Put the inner list at $sX$ for fixed $X$ away from the origin inside the unit ball, and use the inverted list outside. The odd estimate also uses one extra point $s x$ inside and its inverted partner $Ix$ outside, with $x$ distinct from $X$ and nonzero. After multiplying by $s^\Delta$ per inner label, including any extra one, each Wick pair has bounded normalized value. Each $M$ costs $O(s^E)$ in this normalization. Indeed it is bounded by a covariance with the two inner marks paired together and the two outer marks paired together, so use the estimate in [B3](../bootstrap/input.md). Inversion factors for the outer list are fixed constants.

For even $X$ this gives
\[
        \langle V(X)-S_m(X),S_t(V(X)-S_m(X))\rangle=O_X(s^E).
\]
Thus the even space off constants has spectrum at least $E$ by positivity and totality. Equality occurs by the lower bound in B3 for two spins. For odd $X$ the direct Wick bound gives $\langle V(X),S_t V(X)\rangle=O_X(s^\Delta)$, since some pair must cross. The matrix of $S_t$ on $V(X),V(x)$ has determinant $O_{X,x}(s^E)$ by (O3). Its $s^{-2\Delta}$ multiple tends to zero since $E>2\Delta$. The projection of $V(x)$ at $\Delta$ is exactly $\sigma$ by $s^{-\Delta}S_t V(x)=V(sx)$. Thus every odd list projects onto its span at $\Delta$. The odd spectrum starts there with multiplicity one.


## O3. Translations and angular components

Write $V_\lambda(X)$ for the projection to energy $\lambda$. The elementary argument of [B4–B6](../bootstrap/graded.md) applies with the following two changes. First, on the point symbols for raw, unnormalized spin products, $D$ has an additional $\Delta$ per point and $K_i$ an additional $2\Delta x_i$ per point in (B4), acting by multiplication. This follows by differentiation of $S_t V(X)=s^{m\Delta}V(sX)$ and of (O1) under translation, where the latter also differentiates the factor $|y|^{-2\Delta}$ in the inverted field. The adjoint relations and (B5) follow by the product rule as there. Second, we have honest finite-dimensional projections. For any derivative symbols $u,w$,
\[
   \langle P_i u,S_t w\rangle=e^{-t}\langle u,S_t K_i w\rangle
   \quad\Longrightarrow\quad
   \langle (P_i u)_{\lambda+1},w_{\lambda+1}\rangle
                   =\langle u_\lambda,(K_i w)_\lambda\rangle .
\]
Use uniqueness of the coefficients of the decaying exponentials, or polynomial density after $D\mapsto e^{-D}$. Missing spaces are taken as zero. Since projected symbols span, this defines adjoint operators $P_i,K_i$ raising and lowering energy by one on every eigenspace, with $P_i u_\lambda=(P_i u)_{\lambda+1}$, $K_i u_\lambda=(K_i u)_{\lambda-1}$, and (B5) follows there by the same shifts. Rotations act within each eigenspace with the skew generators in (B4).

Every vector $w$ of the even space $\mathcal V$ at $E$ is killed by the $K_i$, since $0<E-1<E$. Thus for each even list the function
\[
 W_w(X)=R^E\mathbb E[(U_R w)\Phi(X)]
        =R^{E-m\Delta}\langle w,V(X/R)\rangle,\qquad R>\max_j |x_j|,
                                                        \tag{O4}
\]
is independent of $R$ by projection across spheres. It is translation invariant by $P_i^*=K_i$, differentiating the point symbols with $R$ large. In particular it is unchanged if the enclosing germ is centred at any other $a$, using $X-a$ on the right. It is homogeneous of degree $E-m\Delta$. We write $A_w(\infty)$ for this operation using an enclosing sphere. At a finite point $a$ write $A_w(a)$ for placement of $r^{-E}U_r w$ translated to the sphere of radius $r$ about $a$ in a free gap. Independence of $r$ follows again by projection. For mixed insertions with $A_w(\infty)$ and $A_v(a)$ we always centre the enclosing sphere at $a$.

For a pair the vector of coefficients $W_w$ is rotationally scalar. In detail the function of a unit difference is even under reversing the difference. The span of its rotations is finite dimensional. Any nonconstant component would give an intertwiner from spherical harmonics of some degree $l\ge2$ into the primary space at $E$ by integration against that degree. The primary space consists of vectors killed by all $K_i$. As in (B7), such an intertwiner forces $E\ge l+1$, impossible. This uses just irreducibility of the spherical harmonics and the commutator in (B5). Thus there is a rotation-invariant vector with nonzero pair coefficient by the lower estimate in B3. For any $v\in\mathcal V$, its coefficient is a constant $c_v$ times $|x-y|^{E-2\Delta}$. Inverting through a unit sphere centred at $a$ gives
\[
  \langle A_v(a)\Phi(x)\Phi(y)\rangle
     =c_v |x-a|^{-E}|y-a|^{-E}|x-y|^{E-2\Delta}.       \tag{O5}
\]
Here the germ inversion is the identity in unit coordinates, so the small-sphere factor becomes exactly the large-sphere factor in (O4).

We will need a single angular projection in the odd space. For any primary triplet at energy $\lambda$ transforming as an ordinary vector under $SO(3)$, in our sign convention $\sum_j J_{ij} w_j=-2w_i$. Thus
\[
         0\le\|\textstyle\sum_i P_i w_i\|^2
                =2(\lambda-2)\textstyle\sum_i\|w_i\|^2 .
\]
By O2 and adjointness, every vector at odd energy at most $\Delta+1$ orthogonal to $P_i\sigma$ for all $i$ is primary. Hence an equivariant vector-valued angular integral of degree one with values in the odd space, projected to energies $\le\Delta+1$, lies in the span of the $P_i\sigma$. The three vectors there have Gram matrix $2\Delta$ times the identity by (B5), and inserting $P_i\sigma$ at a point as above with dimension $\Delta+1$ is differentiation of a spin insertion. Indeed $P_i V(0)=\partial_i V(0)$ and derivatives of the single-spin projection scale by the extra inverse radius.

## O4. Conditional positivity and the even eigenspace

Follow Goel's argument using a second copy. On a finite graph call its spins $\tau$ and put $\omega_i=\sigma_i\tau_i$. Conditional on $\omega$ the first spins are zero-field Ising spins with doubled couplings on the two induced graphs on $\omega=\pm1$ and no other edges. Therefore for any site lists $A,B$ and nonnegative function $f$ of the overlap,
\[
       \mathbb E[(\sigma_A-\tau_A)f(\omega)(\sigma_B-\tau_B)]\ge0 ,
                                                        \tag{O6}
\]
by Griffiths applied to $(1-\omega_A)(1-\omega_B)\sigma_A\sigma_B$ given the overlap. This passes to free exhaustion for finite observations.

For two independent continuum copies, define $Q(f)$ on real smooth compact tests as the $L^2$ limit of
$\int f(x)\Phi_{1,\epsilon}(x)\Phi_{2,\epsilon}(x)\,dx$ using smooth compactly supported nonnegative mollifiers of mass one. This is a local variable. It is the joint distributional limit with spin smears of
$\int f(x)\varphi_{R,1}(x)\varphi_{R,2}(x)\,dx$. We justify the limit and operations on it.
* For a pair of mollifications, including the lattice case with no smoothing, the inner product is the integral of the squared twice-smoothed pair kernel (one smoothing in each variable) times the two tests, by independence. The lattice pair kernels converge in $L^2$ on larger windows. Mollification is a contraction on $L^2$ after zero extension and tends strongly to the identity. This proves the Cauchy property in the limit field and a vanishing limsup in $L^2$ for the lattice smoothing error as the smoothing scale goes to zero. For fixed smoothing, approximate the integral by a Riemann sum with uniformly small $L^2$ error by the smooth dependence of the smears in $L^2$ and the row bound. This proves joint convergence.
* All fixed moments of the overlap and its mollifications are bounded on fixed windows. For even $k$ use the integral of the squared $k$-point kernel against $k$ tests and (N5), with mollification in each coordinate. Inversion transforms $Q(f)$ supported away from zero to $Q(|y|^{4\Delta-6}f(Iy))$. One way to check this is to transform the mollified integral. After changing variables each spin uses a local kernel supported within $C\epsilon$ of $y$, bounded by $C\epsilon^{-3}$, with mass tending to one uniformly after removing the spin factor. On compact annuli these averaging operators are uniformly bounded on $L^2$ by their row and column integrals and converge strongly by testing on continuous functions. Thus the same squared-kernel proof identifies the transformed limit. Rotations and dilations follow in the same manner.

Take bounded continuous globally even functions with values in $[0,1]$ of finite lists of such $Q(f)$, all supported in an annulus $a^{-1}<|x|<a$. Call each such observation $L$. It is invariant under exchanging replicas and under either spin reversal. On the space $\mathcal H_*$ of two-copy states even in each copy and antisymmetric under exchange, put
\[
       \langle w,T_a(L)u\rangle=\mathbb E[(U_a w)L(U_{1/a}u)] .
\]
The two-copy germ projections factor by independence. The two-copy generator $D_*=D\otimes 1+1\otimes D$ has bottom $E$ on this space, with eigenspace canonically isometric to $\mathcal V$ via $\widetilde v=(v\otimes1-1\otimes v)/\sqrt2$. Let $P$ project onto this eigenspace. Write $M(L)=a^{2E} PT_a(L)P$ on it. This is independent of increasing $a$ by prediction across the extra margins. It obeys $M(1)=1$, $M(1-L)=1-M(L)$ and $M(IL)=M(L)^*$. The family is closed under adjoints and rotations.

Let $U$ range over the differences between copies of an even product of nonnegative spin smears in the unit ball away from the origin (nonnegative **test functions**). The vectors $u=P[U]$ span the bottom space by O1. For any such two $u,w$ and any list of the bounded observations,
\[
                 \langle w,M(L_k)\cdots M(L_1)u\rangle\ge0 .  \tag{O7}
\]
Indeed choose common radius $a$. Place dilates of the annuli in increasing radial order with ratio $e^b$ between adjacent boundaries, and put the inner test and the inversion of the other test at the ends, also leaving gaps of ratio $e^b$. All tests are transformed by the unitary dilations. The expectation of this product is nonnegative by (O6), joint convergence and uniform integrability, since the spin products have bounded higher moments at fixed placement and all $L_i$ come from bounded nonnegative functions of lattice overlaps. By conditional independence across the successive spheres, the same expression pairs the **unprojected in energy** germ vectors with the product of the $T_a(L_i)$ separated and flanked by $e^{-bD_*}$. Multiply by $a^{2kE}e^{(k+1)bE}$ and send $b$ to infinity. Every rescaled gap operator converges in norm to $P$. This proves (O7), also for the empty list.

The closed convex cone generated by all products in (O7) applied to $u$ spans the space. Its elements have nonnegative mutual inner products by adjoint closure and (O7). Thus it is pointed, and its extreme rays span. For example, slice by inner product one against a sum of spanning elements, strictly positive on every nonzero cone element. The slice is compact by positivity on the unit section, and is spanned affinely by extreme points by successive reduction to faces of lower dimension at boundary points. Since $M(L)$ and $1-M(L)$ preserve the cone, they split every extreme vector into two nonnegative multiples of it. A basis of extreme vectors therefore diagonalizes all these operators. Adjoint closure gives normality and the real eigenvalues give self-adjointness. The orthogonal joint eigenspaces are preserved by $SO(3)$ since the connected rotation group permutes a finite collection continuously. Project the invariant vector with nonzero pair coefficient from O3 onto these spaces. At least one component still has nonzero coefficient. Normalize it to $v\in\mathcal V$. For $w\in\mathcal V$ orthogonal to $v$ we obtain
$\langle\widetilde w,M(L)\widetilde v\rangle=0$ for every $L$.

Use for $L$ a product of an even number of clipped $Q(f_j)$ with disjoint supports, by taking linear combinations of the allowed observations. Remove clipping, then use mollifications and let their widths tend to zero. This is justified by the overlap moment bounds, $L^2$ convergence and boundedness of the two germ representatives. On expanding the differences between copies, independence gives, with the common factors from the two radii cancelled,
\[
 \langle A_v(0)\Phi(X) A_w(\infty)\rangle\, S_m(X)
       =\langle A_v(0)\Phi(X)\rangle\, W_w(X).       \tag{O8}
\]
In detail, before shrinking the $f_j$ this equality is integrated against $\prod f_j$ over the annulus. Each copy sees the same point variables, with mollifications removed by continuity on the separated supports from O1. Shrinking to distinct points gives (O8) everywhere away from zero. Translating the entire configuration gives the same formula at any centre $a\notin X$, by the convention for the outer sphere in O3 and translation invariance of (O4).


## O5. Eliminating the orthogonal complement

Fix a separated exterior product $F$ of spins with or without the enclosing $A_w(\infty)$. Write $d\mu$ for uniform probability on the unit sphere and put $c=c_v\ne0$, $q=1-E/(2\Delta)$. For $a$ in a gap and unit $n$, one has uniformly in $n$
\[
 \begin{aligned}
 r^E\langle A_v(a)\Phi(a+rn)F\rangle
    &= c\,\langle\Phi(a)F\rangle+o(1),\\
 3r^E\int n\langle A_v(a)\Phi(a+rn)F\rangle\,d\mu(n)
    &=r c q\,\nabla_a\langle\Phi(a)F\rangle+o(r).
 \end{aligned}                                               \tag{O9}
\]
In the derivative we vary the single spin while holding other insertions fixed. In the term with $A_w(\infty)$ its sphere can stay fixed in this derivative by (O4).

To see (O9), put $\psi(n)=[A_v(0)\Phi(n/2)]$. Its norm is bounded uniformly by O1, and it is covariant under rotations since $v$ is invariant. Dilate by $2r$ and translate to $a$. Across a fixed sphere of radius $b$ in the gap, $2r<b$, the projection of the rescaled product multiplied by $r^E$, in unit coordinates, is
\[
           2^{-E}(2r)^{-\Delta}
                \sum_\lambda (2r/b)^\lambda \psi_\lambda(n).
\]
This is an orthogonal sum. The part above $\Delta+1$ has norm $o(r)$ uniformly by discreteness. Pairing with the exterior has bounded norm by O1. The leading scalar comes from $\sigma$. The integral with $3n$ through energy $\Delta+1$ can only use its first derivatives by O3 and rotation covariance. The coefficient matrix there is scalar by rotation covariance. In the local insertion convention these terms are therefore an unknown multiple of $\Phi(a)$ and an unknown multiple of $r\nabla\Phi(a)$ after angular integration. Take $F=\Phi(y)$ in (O5). With $Y'=y-a$ the expansion after multiplying by $r^E$ is
\[
 c |Y'|^{-2\Delta}
      +c(2\Delta-E) r (n\cdot Y')|Y'|^{-2\Delta-2}+O(r^2).
\]
Since $\nabla_a |Y'|^{-2\Delta}=2\Delta Y' |Y'|^{-2\Delta-2}$ and $3\int nn^{\mathsf T}d\mu=1$ as a matrix, the coefficients are precisely those of (O9).

Hold an odd list $B$ fixed. Put $F(z)=S_m(z,B)$ and $W(z)=W_w(z,B)$, with $m=1+|B|$. Use (O8) at centre $a$ with $X=(a+rn,B)$. Multiply by $3r^E n$, integrate, divide by $rc$ and let $r\to0$. For the factors $F(a+rn),W(a+rn)$ use their first derivatives, multiplying the linear terms by just the leading asymptotic from (O9). The constant terms use the second line of (O9). This gives
\[
            (1-q)\big(W(a)\nabla F(a)-F(a)\nabla W(a)\big)=0 .
\]
Now $1-q>0$, and $F>0$ by Griffiths, bounding below by any product of pair functions and passing to distinct points. The complement of $B$ is connected. Hence $W/F$ is constant in that position, and then in all positions by symmetry and connectedness of the distinct configurations. By (O4) this ratio is homogeneous of degree $E>0$. Thus it is zero. Totality of even products and orthogonality to constants give $w=0$. This proves
\[
                  \mathcal V=\mathbb R v,\qquad c_v\ne0. \tag{O10}
\]
We take $c_v>0$. The vector is invariant under the full orthogonal group by the pair coefficient. This finishes the needed part of Goel's simplicity theorem.

**Computer-assisted (certified) for finite cases and numerical for the angular test.** [germ.py](../tests/germ.py) and [output](../tests/germ.txt) test (O2)–(O3) on eight distinct marks and the conditional overlap moments by integer summation on a ladder. In the overlap calculation the integer array entries are bounded by $256\cdot3^{20}<2^{63}$. The remaining sums use Python integers. Gauss–Legendre quadrature checks the angular coefficient against (O5) at three trial pairs of dimensions.

