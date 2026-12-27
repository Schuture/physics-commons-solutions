# 67. Excluding stationary modes at a prescribed momentum

**Proved, with Section 68.** For the short-correlation isotropic law (64.1), the following strengthens the momentum quantifier of Section 8. At fixed admissible nonzero contrast, for $a$ small enough, on some entire interval $0<E<E_0$ the stationary operator (8.3) has **no eigenvalues for any $p\ne0$**. This holds for both the scalar and Maxwell equations in $d=2,3$. It holds also at $p=0$ in $d=2$. The statement uses the stationary space of Section 61.4 with the additional marks $u_j,b_j$ of (64.1), or the canonical space of the medium. Do not include an artificial lattice-origin mark in this assertion. In particular at each specified nonzero momentum the time mean square of every low-band coherent component tends to zero. This result uses neither the kinetic limit nor the hierarchy in Section 63.

We first give a testing principle for the real self-adjoint low operator. It uses nearby momenta on one sphere, all at exactly the **same** energy. This is why a single exceptional radius of momenta is covered as well.

## 67.1 Low fields

Fix $X$ and $A_b$ as in Section 29 with $4b_0<K$, $b_0$ small. Let $S=S(E)$ of (29.3) at small real positive $E$. In physical space it is a real self-adjoint bounded operator with rapidly decreasing cube-block bounds. All deterministic estimates needed for (29.1)–(29.4) apply to (64.1), since there is just one separated pair per anchor and $f a^{-d}\to0$. Use the variable $w_{j,\pm}$ of (64.1) in (62.1). For real bounded changes in $b_j,u_j$ with bounded first and second speeds, $S$ has the same type of majorants for its first two derivatives. On a smaller fixed energy disk this holds for $X V_z X$ as well. Indeed the proof of Section 29.2 uses only the speed and separation bounds and the inverse on balls. The exact gap holds throughout such changes. Section 68 will calculate the leading shape terms. No common derivative sign is assumed here.

Suppose that (8.3) has an eigenvector $F$ at $p,E$, and let $B=E\lambda I$. In stationary space at this $p$ we have
$$
        F=R_H B F+ X^2 F,\qquad
        U=X F\ne0,\qquad S U=0 .
                                                               \tag{67.1}
$$
Indeed multiply the equation by $R_H$, then by $X$ in the original equation, and use $(1-R_H B)^{-1}$ as in (29.1). The assertion $U\ne0$ follows from this same inverse. Also $XU\ne0$ since $X$ is self-adjoint. Normalize $\|XU\|_2=1$. Here the norms of stationary tests are unweighted. The physical lift
$$
             U_p(x,\omega)=e^{ip\cdot x}U(T_x\omega)
$$
is a solution $S U_p=0$ with the ordinary physical operator. This follows by the lifting and block argument of Section 63.2. Its frequency support is in $|q|\le b_0$ by (67.1). We use smooth representatives, given for example by a slightly larger smooth convolution, with bounded mean-square local suprema as in (63.1). Put $Z_p=XU_p$ and $z_j=e^{-ip\cdot x_j} Z_p(x_j)$ at the original anchors. Then $\{z_j\}$ are translation-covariant marks. In particular for any integrable covariant marks $h_j$ write
$$
                  [h]=\mathbb E\sum_{x_j\in[0,1)^d} h_j.
$$
The corresponding expected sum against a deterministic integrable spatial weight is $[h]$ times its integral, by translation invariance of the expected measure. We have
$$
                    \nu/2\le [|z|^2]\le 2\nu                 \tag{67.2}
$$
by (63.1). The covariance and evaluations here can also be defined by applying the smooth physical convolutions directly to the lift on the configuration space, so no conditioning on a point at a Lebesgue-null location is necessary.

## 67.2 A beam at a single energy

Let $p\ne0$ and use coordinates $(x',x_d)$ along and perpendicular to its direction, $p=(0,t)$ with $t>0$. For $q\in\mathbb R^{d-1}$ in a fixed small ball and $R$ large put
$$
     p_R(q)=(q/R,\sqrt{t^2-|q|^2/R^2}).
$$
Use small rotations carrying $p$ to $p_R(q)$ to define the other eigenvectors by equivariance of the law and equation. In stationary $L^2$ they converge to $U$ uniformly on this ball, and the same holds after applying $X$ at the corresponding momenta. In fact rotations act strongly continuously by the bounded compact tests of Section 61.4 and approximation, including the ordinary rotation of vector components. One may use rotations continuous on the patch, for example the shortest rotation in the plane spanned by the two directions. Work on the original isotropic space of Section 61, with uniform directions and separation labels, independently of its integer-grid implementation.

Choose a real even smooth compactly supported $\varphi$ on this small ball with
$\int|\varphi(q)|^2\,dq/(2\pi)^{d-1}=1$.
Write $d\bar q=dq/(2\pi)^{d-1}$. Form the exact solution and deterministic envelope
$$
 \begin{split}
 W_R(x)&=\int\varphi(q)U_{p_R(q)}(x)\,d\bar q,\\
 g_R(x)&=\int\varphi(q)e^{i(p_R(q)-p)\cdot x}\,d\bar q .
 \end{split}                                                   \tag{67.3}
$$
The integral makes sense in local mean square. All lifts in it solve the same physical equation, so $S W_R=0$ by summable majorants. In variables $y=x'/R$, $s=x_d/R^2$, the envelope is the inverse transverse Fourier transform of
$$
         \varphi(q)\exp\left(\frac{-i s |q|^2}
                                  {t+\sqrt{t^2-|q|^2/R^2}}\right).
$$
Thus for $|s|\le C$ it is rapidly decreasing in $y$ uniformly, has squared integral one in $y$, and converges with these bounds to the envelope with denominator $2t$.

For each longitudinal coordinate, in expected squared $L^2(dx')$ norm the beam has size $R^{d-1}\|U\|^2$, and
$$
 \mathbb E\!\int_{\mathbb R^{d-1}}\!
    (|W_R-g_R U_p|^2+|X W_R-g_R Z_p|^2)\,dx'=o(R^{d-1})
                                                               \tag{67.4}
$$
uniformly in $x_d$. Indeed at every $x$ move $T_x$ out of all random factors by invariance before integrating the squared norm. Apply transverse Plancherel with values in stationary $L^2$ and use the convergence of the rotated vectors. This computation applies to the smoothly lifted fields by Fubini, or first a.e. in slices, which suffices. It justifies integration in the unbounded transverse slab.

We will also allow $d=2,p=0$. In this case use $W_R=U_p$, $g_R=1$ and ordinary isotropic boxes of size $R$. The changes for this case are specified below.

## 67.3 Allowed perturbations and probability bounds

At each original anchor allow a real variation of the separation $b_j$ or of the direction $u_j$ along its sphere. The initial speed is a bounded covariant function of the original geometry and marks, multiplied by a bounded deterministic scalar factor evaluated at $x_j$. The speed can depend measurably on the geometry of the original anchors and their underlying data, and smoothly on the extra marks $(b_i,u_i)$ within any **fixed** radius $L$ of $x_j$, with uniform first two derivatives in the marks. The geometry and current do not depend on these extra marks. For directions use tangent vectors, realized for example by adding the speed times the parameter and normalizing. We will use complex linear combinations of such **real** tests after proving the identity for each. The bound on allowable speeds may depend on the fixed test.

For now perturb only the anchors in
$$
              |x'|\le A R,\quad |x_d|\le 2R^2                 \tag{67.5}
$$
for fixed $A\ge1$. There are $O_A(R^{d+1})$ anchors. Use thinning to ensure the needed independence. Give independent additional uniform priorities for this test, independent of all variables of the equation. Select each anchor if its priority is largest among anchors within $3L+3$. These tests of priority do not require the comparison neighbors to be in (67.5). Multiply the selected speeds by the number of anchors compared, including the anchor itself. This factor is uniformly bounded at fixed $L$. The conditional mean speed given the original configuration is exactly the desired speed inside (67.5), zero outside. Conditional on geometry, priorities and inactive extra marks, the transformations of active marks are separate one-site transformations, since another active mark is never in a site's dependence region.

Put $\ell=R^2$, $\mathcal V_R=R^{d+1}$ and $\delta=h/\ell$ with $h>0$ small. Let $\omega'$ denote the transformed sample, using parameter $\delta$. We use a common **subprobability** for comparing the two fields, dominated by the original law in each marginal and with missing mass at most $C_A h$, with constants allowed to depend on the test. To see this condition as above. For one site the $L^2$ distance between square roots of the input density and its image density is $\le C|\delta|$. The original square-root density on the real line times the sphere is continuously differentiable with compact support by the choice following (64.1). Each transformation is within $O(|\delta|)$ of identity in $C^1$, with Jacobian $1+O(|\delta|)$. One may extend the speeds smoothly a short distance beyond the support and cut off in the real variable, so the map has a global inverse for small parameter. For example injectivity follows from the Lipschitz norm of the displacement being less than one in the ambient distance, and surjectivity follows by the local inverse and closed image, using identity outside a compact set. Thus the stated distance follows by change of variables. For products the squared distance is at most the sum of squared distances, since the affinities (integrals of products of the square roots) multiply. Total variation distance is at most this product $L^2$ distance of square roots by Cauchy–Schwarz. Hence it is at most
$$
                     C_A |\delta|\sqrt{\mathcal V_R}
                             \le C_A h\qquad(d\le3).           \tag{67.6}
$$
Use the lesser of the two densities on the transformed variables, pulling it back to the original variables by the transformation. This gives the claimed measure after removing the conditioning. Denote expectation in this subprobability by $\mathbb E_o$. Both the original and transformed eigen-equations hold in it.

Uniformly for translations $x$, for a fixed stationary $L^2$ function $f$ one has
$$
         \mathbb E_o |f(T_x\omega')-f(T_x\omega)|^2=o(1)
                 \quad(R\to\infty,\ h,A\text{ fixed}).         \tag{67.7}
$$
Approximate by a bounded function of the unchanged geometry and of the finitely many extra marks in a fixed observation ball, uniformly Lipschitz in those marks. Such approximations are dense by conditioning, the packing bound and polynomial approximation on compact rectangles and spheres. The approximation costs at most the original $L^2$ error for each marginal for every $x$. The change in the approximant is uniformly $O(|\delta|)$. No continuity of the eigenfunction as a function of individual inputs is being assumed. In particular by (67.4) and $\int |g_R|^2 dx'=R^{d-1}$,
$$
        \mathbb E_o\|W_R'-W_R\|^2_{L^2(|x_d|\le C\ell)}
                       =o(\mathcal V_R) .                     \tag{67.8}
$$
Outside these slabs the squared norm over any unit longitudinal strip is $O(R^{d-1})$ in either marginal, by (67.4) and its norm calculation.

For $p=0,d=2$, take $\ell=R$, $\mathcal V_R=R^2$, perturb within a ball of radius $2R$, and replace slabs of width $C\ell$ by balls of radius $C\ell$. Use (67.7) directly. The expected squared norm over each unit cube is bounded. These give the same (67.6)–(67.8).

## 67.4 The commutator identity

Let $\chi_R=\chi_0(x_d/\ell)$ for a nonnegative nonzero smooth $\chi_0$ supported on $(-1,1)$. In the zero-momentum variant use $\chi_0(x/\ell)$ supported in the unit ball. Use $\eta_R$ similarly with a smooth cutoff equal to one up to radius $3/2$, supported below radius two. Denote the real operator at the transformed sample by $S'$ and its derivative at parameter zero for the chosen test by $\dot S$. Testing the two equations gives
$$
      \langle W_R',\chi_R (S'-S) W_R\rangle
                      =-\langle W_R',[S',\chi_R]W_R\rangle .    \tag{67.9}
$$
Either use this Hermitian pairing or replace the first argument by $\overline{W_R'}$ to obtain the complex bilinear pairing. This is permitted since $S'$ is real in physical space.

Here are bounds for these identities with infinite transverse support. For an operator with the common rapid block majorants, between two unit longitudinal slabs at separation $j$ the operator norm is $O_m((1+|j|)^{-m})$ for all $m$, by summation over transverse displacements. For its commutator with $\chi_R$ there is an additional factor $C/\ell$ with one power of distance used, since the variation on a pair of cubes is at most $C(1+\text{distance})/\ell$. On the diagonal block subtract the same constant at both ends. The commutator vanishes when both ends are away from the support. Thus outside the enlarged slab $|x_d|\le 3\ell$ at one end, the expected pairing is smaller than every power of $R^{-1}$ by summing the tails with the strip bounds after (67.8). Inside, Cauchy–Schwarz and (67.8) allow replacing $W_R'$ by $W_R$ on the right at cost $o(\mathcal V_R/\ell)$. The same argument uses cubes and summable tails for the zero-momentum variant. These bounds justify testing by truncation to finite regions. In the Hermitian case take the real part. The resulting right side with the replacement is exactly zero by skew-adjointness, or in the bilinear case by skew symmetry with no real part needed.

On the left expand $S'-S=\delta\dot S+O(\delta^2)$ with the same block bounds. By (67.8) again replace $W_R'$ by $W_R$. One may put $\eta_R W_R$ in the right-hand slot by the tail bound just proved. Divide by $\delta\mathcal V_R$ and let $R\to\infty$ for fixed $h>0$. To replace $\mathbb E_o$ by full expectation in the resulting expression the cost tends to zero as $h\to0$, uniformly in the limit superior in $R$. Indeed the divided matrix elements after the Taylor expansion are bounded by a constant times $\|W_R\|^2_{L^2(|x_d|\le 3\ell)}/\mathcal V_R$ plus negligible tails. By (67.4) we can replace $W_R$ there by $g_R U_p$ up to $o(1)$ in this normalized integral. Its expectation on the missing mass is small uniformly, by truncating the stationary $|U|^2$ at a large constant and using (67.6) and the integral of $|g_R|^2$. For $p=0,d=2$ use the direct box bound and the same truncation. Finally average the thinning priorities. Linearity of the derivative restores the original prescribed speeds inside (67.5).

We have proved, using the full expectation and those prescribed speeds,
$$
 \begin{split}
   \lim_{R\to\infty}\mathcal V_R^{-1}
      \operatorname{Re}\mathbb E
       \langle \chi_R W_R,\dot S\,\eta_R W_R\rangle &=0,\\
   \lim_{R\to\infty}\mathcal V_R^{-1}\mathbb E
       \langle \chi_R\overline{W_R},\dot S\,\eta_R W_R\rangle &=0 .
 \end{split}                                                     \tag{67.10}
$$
The first limit is for real variations and the second extends by linearity to complex ones. In using (67.10) we may hold $A$ arbitrarily large but fixed and take it to infinity afterwards. The dimension restriction in (67.6) is the reason for the aspect ratio of the beam.

**Numerical.** [check_beam.py](../scripts/check_beam.py) tests the transverse packet identities, the uniform spatial tail estimate, product overlap, angular changes and commutator bounds. See [output](../data/check_beam.txt).
