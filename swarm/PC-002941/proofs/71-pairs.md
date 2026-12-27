# 71. A quantitative bulk coefficient up to the threshold

**Proved.** Here we make the positive-frequency, fourth-order result quantitative for two simple laws. In particular, the law of Section 1 works without any random orientation of the pairs. The coefficient calculation also motivates an independent large-sample test of the double scattering, with a frequency strictly above zero.

## 71.1 Results

In $d=2,3$ take either of the following.

* **Lattice reference.** Use (1.1)–(1.2) in the indicated dimension with one pair per cell. Write $A=aB$, $B$ uniform on $[1,2]$ and $u=e_1$ for the fixed unit direction of the pair. Use $K=1$, anchor intensity $\nu=1$.
* **Isotropic.** Use Section 64, writing $B=b_j$ and $u=u_j$ for a typical mark. Use the indicated $\nu$ and any sufficiently small fixed $K$ as there.

Use identical balls of volume $f$ and **any** radii $0<r\le a/2$. The assertion for this variable choice of radii concerns weak contrast. The separate fixed-contrast assertion in Section 64 uses its specified scaling. Write $s_d=|\mathbb S^{d-1}|$, $\Phi$ as in Section 24.1. Define
$$
    U=2\Phi(2B),\qquad
    M=\frac{2(d u u^T-\mathbf1)}{s_d(2B)^d},\qquad
    W=\mathbb E (M-\mathbb E M)^2.
$$
The square in $W$ is a matrix product. For the positive operator $C(p)$ in (41.2), put $t=|p|$ and
$$
                   c_d=\frac{\pi s_d}{2(2\pi)^d}.
$$
Uniformly on the **entire** open set $0<t<K/2$ as $a\to0$, with the displayed compressions restricted to $p^\perp$,
$$
 \boxed{\begin{aligned}
    \frac{C_{\rm scalar}(p)}{c_d t^{d+6} f^4 a^{4-2d}}
        &\ \ge\ \nu\operatorname{Var} U-o(1),\\
    \frac{C_{\rm Maxwell}(p)}{c_d t^{d+2} f^4 a^{-2d}}
        &=\frac{d-1}{d}\nu\,T(p) W T(p)+o(1).
 \end{aligned}}                                                \tag{71.1}
$$
In the scalar line there is **equality to $o(1)$** except possibly in the isotropic two-dimensional case. For a lattice reference
$$
     W=\frac{4\operatorname{Var}(B^{-d})}{s_d^2\,2^{2d}}
                 (d e_1 e_1^T-\mathbf1)^2 ,
$$
and in the isotropic law $W=4(d-1)\mathbb E B^{-2d}\,\mathbf1/(s_d^2\,2^{2d})$ by the spherical second moment. In both cases $W$ is strictly positive and $\operatorname{Var} U>0$. Thus for sufficiently small $a$ the quartic loss density is positive definite for **all** radii and directions in this range. In particular the possible discrete exceptions of Section 41 are absent, and Sections 43–44 apply at every such fixed momentum. This does not give uniformity in $p$ of the error in the subsequent **contrast** limit. Neither the kinetic limit nor the loss density for a finite test is being substituted for the other one.

## 71.2 Normalization and recentering

Use (41.5)–(41.7) at $E=t^2$. For the vector calculation multiply $F_{p,E}$ by $t^2$, so the final density must be divided by $t^4$. Thus our high symbols are (65.1) in the scalar case and **minus** its vector expression for Maxwell. In either case call the multiplier $G$. We show how to calculate the variance per volume of the phased output of $V G(D)V$. The tested relative frequency is denoted by $h$, $|h|<K$, with $h=t\omega-p$ in the final formula.

Use the anchored description with unit cubes. For a translated local output, integrate against $e^{-ih\cdot x}$ inside each cube and center by its anchored expectation. The full sum with the translation phases over an $N$-box of sites, divided by $N^{d/2}$, has limiting expected squared modulus given by the covariance sum in (41.5). The assertion applies entrywise and with a deterministic positive matrix on the output of a matrix functional. In this proof we can also assign the integral on a whole ball to the cube of its original anchor, retaining the **actual** phases. The difference of the sums consists of a bounded thickness boundary with centered contributions. For any fixed parameters its expected square is $O(N^{d-1})$ before normalization. Indeed the centered, cut or uncut assigned integrals have uniformly summable covariance tails. To see this use the rapid locality in Sections 1 or 62–64. In the latter case use the integer-grid implementation of Section 64.1. The anchor lists in a cube and local currents can be copied from independent inputs within distance $R$ except with error probability $C e^{-c R}$ as in Section 64.2. The displacements are rapidly local also under such copying by Section 62.2 on the agreement event in a neighborhood of radius $R/2$. Equivalently use a fresh independent exterior beyond $R$ and then take conditional expectations. The resulting error of an indicator on a fixed cube in $L^2$ of probability and space is rapidly small, by moved volume. This is still true after a deterministic cut, including on any one assigned slot. Apply the rapidly decreasing cube-block bounds of Section 41.2 to $G(D)$ and split at $R/2$. In the lattice case the same argument uses deterministic locality. The number of summands assigned to one cube is bounded. These estimates at fixed parameters suffice for reassignment. We will need uniform estimates only after certain terms have been removed.

By the spectral gap the variance per volume of $V$ vanishes at all such $h$. In fact its continuous anchored density is zero in the gap by the box Fourier argument of Section 41.3 and the centered gap, including at zero by continuity. The same holds for the linear output $G(D)V$ as $G$ is smooth at each fixed $p$. So we can replace the outer $V$ by $I$ and omit constants in the right input when $G$ kills constants. Also the phased **sum of points** has zero centered variance per volume in this range. For example the assigned integral of $V$ differs after centering from that point sum times the individual shape transform by a vanishing boundary contribution in normalized mean square. The shape transform is nonzero since $r$ is small. By Cauchy–Schwarz all terms of zero variance per volume decouple from the others. In particular we may subtract any identical self term per point times its translation phase, no matter how large the identical factor is at the fixed parameters.

In what follows all observables are divided by $f^2$ and then multiplied by $a^{d-2}$ (scalar) or $a^d$ (Maxwell). We shall approximate them by limits in the variance norm, uniformly in $p,h$ in the stated open ranges. A sufficient criterion for a remainder to tend to zero there is that its assigned, centered per-cube value tend to zero uniformly in $L^2$ and admit independent-input approximations of radius $R$ with uniform $L^2$ errors $C_n(1+R)^{-n}$ for each $n$. Indeed split the covariance sum into finitely many lags and a uniformly summable tail by disjoint neighborhoods.

## 71.3 Smooth low part uniformly in the incoming momentum

Split with the high cutoff $\psi$ of Section 65.1, taking it radial. For the low part let $g=G_{\rm low}(D)V/f$. Even near $t=K/2$ it is a bounded smooth function with rapidly local approximations, uniformly with any fixed number of spatial derivatives. In the lattice case it tends uniformly to zero. In the isotropic case it differs by $o(1)$ from a function of the geometry **without** the pair marks, with the same bounds.

Here are details of these claims. In the isotropic case apply (65.2) on the **input only**. The single factor $1-\chi$ suffices for uniform smoothness of the compact symbol including the divergence. Indeed on $|q|\ge K$ the denominator is bounded below by $|q|(|q|-K)$ and the cutoff difference is flat at $K$. The normalized ball convolution has mass one and tends to the identity on these smooth kernels. The current $J_c$ has bounded variation per cube, and when evaluating against smooth decaying kernels one can use a smooth partition of unity. Local approximation follows from the same copying as in Section 71.2 and Section 62.2. The limit with the pair offsets zero uses a displacement $v^0$ depending only on the geometry. The uniform displacement error is $O(a)$ by contraction and the offset bounds. Moving the segments through $O(a)$ costs $O(a)$ against each smooth test with bounded first derivative on a bounded enlargement. Summing with the rapid kernel bounds gives the asserted approximation independently of $p$.

For the lattice case, the low support $|q|\le3$ is inside the Brillouin cube. In (1.6) subtract the solution (1.2). Up to the common midpoint phase and normalized ball transform, the exact low-frequency centered input divided by $f$ is
$$
   -2i q_1 (1-\chi_d(q))
       \sum_{n\ge2}(-i q_1)^{n-1}\widehat{m_n}(q)/n! .
                                                               \tag{71.2}
$$
Include here the subtraction of the mean at the origin. Use the same uniform smoothness argument, now with $1-\chi_d$ flat on the closed unit ball. Inverse Fourier kernels of each compact term have rapid bounds costing at most a polynomial in $n$ times $C^n$ before the factorial. Sections 1.1–1.2 bound the moments and give rapid locality uniformly, with the sum of sizes $O(a^2)$. This proves the claims for the lattice law as well.

The low contribution after the outer $I$ integration is thus negligible in the variance norm, except possibly for the isotropic scalar problem in dimension two. There it has, up to a negligible error, a value independent of the marks, by sampling the limiting smooth function at the displaced anchors $y_j^0=x_j+v^0(x_j)$ twice with the phase there. Uniform locality for all the quantities follows also for these samples, by the smoothness and the copying just proved.

## 71.4 High part

Use the high symbols of Section 71.2. The self contribution of **each single ball** to the assigned integral has a common value times the phase at its center by translation invariance. Omit it by Section 71.2. This is valid even for the high longitudinal distribution in the Maxwell symbol, since at fixed parameters the single-ball integral exists by the $L^2$ multiplier bound. For the other terms the kernel is evaluated away from zero.

Between different anchors all distances have a fixed positive lower bound as $a\to0$. After division by $f^2$ these contributions and their first displacement derivatives have bounds summable with every polynomial weight in anchor distance, uniformly in $p,h$ by Section 65.2. At each pair of anchors, replace the points inside the ball integrations by the corresponding $y_j^0$ (unperturbed lattice midpoints in the lattice case). The error summed per cube is $O(a)$ before the extra power of $a$, by the displacement estimates and smoothness. The same neighborhood splitting and copying as in Section 71.3 yield uniform rapid $L^2$ locality. Thus the contribution in the normalized variance is negligible except again for the possible geometry term in the isotropic scalar planar case. In that case the leading replacement depends only on the original geometry. In the lattice case the replacement is deterministic in anchored coordinates.

For partners of a single anchor, the principal off-diagonal kernels are the Newton function $\Phi$ and its Hessian
$$
            \frac{d\hat x\hat x^T-\mathbf1}{s_d |x|^d}.
$$
Indeed the high vector multiplier in this sign convention has principal term $-q q^T/|q|^2$. By harmonicity off zero, double integration on disjoint balls of each principal term, with no phase, gives exactly $f^2$ times the value at the difference of the centers. This uses the ball mean value property twice. Here the distances of all pairs of arguments are between $a$ and $5a$. Replacing the testing phase in a ball by the phase at its center thus costs, after normalization, at most $C a(1+|\log a|)$. Replacing each center phase by that at $y_j^0$ for the bounded remaining terms costs $O(a)$.

To specify the subtraction in the planar scalar case, remove $-(\log a)/(2\pi)$ times each center phase, **before** replacing center phases by anchor phases. This is allowed by Section 71.2 and leaves $\Phi(2B)$ per point. The remainder kernels after the principal terms have the derivative bounds (65.3). For scalars in dimension two there is a finite common value at zero for the remainder, with $O(a(1+|\log a|))$ variation on the ball pair. Indeed integrate the gradient down a ray and on small circles, using the uniform bounds away from zero. Remove this common value times each center phase too. In dimension three the scalar remainder at separation of order $a$ is $O(1+|\log a|)$ and thus negligible after multiplying by $a$. The vector remainder in both dimensions is $O(a^{1-d})$ by radial integration, negligible after multiplying by $a^d$. All these errors obey the uniform locality criterion. In more detail, after the indicated phase subtractions the normalized within-pair expressions are uniformly bounded functions of the two pair marks, $p,h,r,a$, times the phase at the displaced anchor. The kernels depend only on **relative** coordinates within that anchor. Thus copying the geometry and local marks leaves only an error from the rapidly local displacement in the common phase, with bounded factors. This last observation avoids a uniform displacement derivative bound on a near-contact kernel.

## 71.5 Variance and angular integration

We have obtained, within errors tending to zero in the covariance norm, an assigned sum with a term
$$
                   e^{-ih\cdot y_j^0}\,U_j
         \quad\text{or}\quad e^{-ih\cdot y_j^0}\,M_j
                                                               \tag{71.3}
$$
per anchor, plus in the planar scalar case a possible geometry term. Both orders of the pair are included in $U,M$. Here $j$ labels an anchor. In the lattice case subtract the mark means in (71.3) by the anchored centering. In the isotropic vector case $\mathbb E M=0$. In the isotropic scalar case the mean times the phased anchor sum has zero centered variance per volume since the $y_j^0$ have the same gap by (62.1) with offsets zero. Indeed apply that identity to the normalized cluster measure with coincident offsets and use the continuous covariance argument of Section 71.2 (or decorate these anchors by very small disjoint balls). These subtractions leave independent centered variables conditional on the original geometry. Hence the covariance per volume of the resulting output against a projection $P$ is exactly
$$
      \nu\operatorname{Var} U
      \quad\text{or}\quad
      \nu\,\mathbb E[(M-\mathbb E M) P (M-\mathbb E M)].
$$
This follows by summing over anchors in the tested cubes, using the expected count $\nu$ per cube. Cross terms with centered geometry terms are zero by conditioning. The latter therefore add only a nonnegative scalar in the planar case, uniformly bounded by the locality estimates. This proves the corresponding bounds on (41.5) at $|h|<K$, uniformly also for projections. Integrate with $P=T(\omega)$ in (41.7), using $\int T(\omega)\,d\omega=s_d(d-1)\mathbf1/d$ in the vector case. Restoring the factors specified in Section 71.2 gives exactly (71.1).

**Numerical.** [ewald.py](../scripts/ewald.py) tests the angle-dependent expression before angular integration at $t=\pi/8$, with a small-ball limit on each periodic sample and the exact on-shell reciprocal directions other than forward. See [raw calculations](../data/ewald.txt) and [independent checks](../data/check_ewald.txt). Neither taking that limit at finite period nor averaging those discrete directions substitutes for (41.7). [NUMERICS.md](../NUMERICS.md) gives details.
