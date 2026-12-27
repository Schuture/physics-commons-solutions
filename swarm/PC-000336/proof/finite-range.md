# An isotropic finite-range comparison on growing samples

**Theorem P″ (proved, finite sizes and times).** For each of the parameters in [C″](thin.md), there are two stationary isotropic laws of packings of the same spheres as there. Both have **finite range of dependence** for each fixed design. Both use the same stopped random parent law, and keep all pairs. One has independent uniform displacements. The other has the same joint displacement laws through order $2m-1$ given the parent data, including their orientations and grouping. Consequently the dielectric evaluations and the point factorial moment measures agree through that order. The centers have no nonempty periodic subset almost surely. There is a coupling in which the entire materials on the cube of radius $A/(200K)$ agree with probability at least $1-2/K$.

Despite this local agreement, with probability $\ge1-2/K$ the estimates **(PA1) in the dependent and (PA2) in the independent packing** of [P′](drive.md) hold simultaneously, with
$$
          \sigma'=d/2^{62},\quad w=A/n_1,\quad R=U^{5/4},
                  \qquad 2000A\le b\le R/2 .                         \tag{TB1}
$$
Use $\sigma'$ everywhere for $\sigma$. This includes all passive exteriors in P′. It includes the one-period drive with the stated accuracy there and common early propagation through time $n_c A/(500K)$. The error budgets (PA9) carry over too. Thus the total variation distance of the laws of the **materials** restricted to a cube of radius $4b$ in this range is at least $1-4/K$. There is no need to observe the marks to distinguish these restrictions.

The dependence range bound here **exceeds** the largest sample. The theorem neither proves infinite-volume localization for a finite-range law nor predicts transport beyond this range. It shows why accurate finite-size observations can leave that issue unresolved. It permits $R/A\to\infty$ and even $dA/K\to\infty$.

## 1. Construction

Take the raw parent process cut off at the stage used for the static response of C″, $\lceil(\log_2 U)/6\rceil$ as in [Q](power-static.md). Require every target of a group to have a parent within distance $2h$ as in (DC3). Otherwise do not form the group. This preserves all separation conditions in (J1), but there is no global cover requirement. The microscopic rules including the groups need only the independent inputs within distance $U^2 h$ as in Q, using that $m$ is fixed and $U$ sufficiently large. In the independent law use exactly the uniforms of (J1).

Independently take a homogeneous Poisson process of intensity $T^{-3}$ in conventional units where
$$
                          T=2^{40}K^8 R .
$$
Mark each point $z$ independently with a copy $B_z$ of the **entire stationary bias field** of C″, and an independent uniform rotation $O_z$ in three dimensions. Only a bounded restriction of a copy is used. At an anchor $x$ take the nearest such point within Euclidean distance $2KT$, setting
$$
                  s(x)=B_z(O_z^{-1}(x-z)).
$$
If there is no such point set $s(x)=0$. Ties have probability zero for the countably many anchors. Use (DC2) with this bias. The other marks are unchanged. Couple to the independent law by the coupling of C′, in particular using identical displacements throughout unbiased groups.

This joint law is translation and rotation invariant. If reflection invariance is desired take uniform orthogonal maps instead, using axial magnetic fields under reflections. The anchor rule is equivariant, and the orientation matrices and anchor directions in (J1),(DC2) have precisely the simultaneous rotation invariance needed. Material in a set uses only independent inputs in its $(2KT+2U^2 h)$-neighborhood, counting each copy as a single mark. Thus $10KT$ suffices for a Euclidean independence range. Conditional on the geometry and orientations, the mean of each $s(x)$ is zero by its independent stationary mark and (DC6), including when the choice of point is conditioned on. To see the independence claim, expand the conditional product of (DC2) on any finite list of coordinates. Every nonconstant term requires all $m$ minus vectors in each participating group. A list of length below $2m$ has at most one such group, and the term for that group integrates to zero by centering. The resulting conditional marginal densities equal one. The point and dielectric assertions follow by summing over possible contributing individuals as in C′, using nonoverlap. Absolute continuity of all finite lists of shifts rules out any three distinct collinear centers with one exactly halfway between the other two, by a countable union. Every nonempty subset invariant under a nonzero translation would contain such a triple.

## 2. One copy on a large test set

Except with probability $1/(2K)$, a single mark is used throughout the Euclidean ball of radius $10R$ at zero. Indeed the probability of no point in radius $KT$ is $e^{-4\pi K^3/3}<1/(4K)$. In lengths divided by $T$, let $g=20R/T$. Bound the probability of two distinct points of radii $\le K+g$ differing by at most $g$ by the expected number of these ordered pairs, at most
$$
                \frac{4\pi}3(K+g)^3 \,4\pi(K+2g)^2\,2g
                              < 1/(4K).
$$
Use unit intensity and the shell volume about the origin, or first sum over disjoint small boxes using independence and the Poisson second factorial moment on each box and then let their diameters go to zero. This bound and the elementary separation by a radial gap give the assertion, including the cutoff $2KT$. Independently, by (P2) the stopped and full parent rules coincide on the ball of radius $10R$ with failure probability at most $e^{-U^{2/5}}$, by the same union estimate as in C″. The factor for covering this ball in microscopic units is polynomial in $U$ since $h^{-1}\le U^{331}$.

Condition on the extra Poisson points on the success event for their radii and on the selected rotation. Retain that point's mark and extend its use to the entire space, also extending the stopped parent law to the full rule using the original inputs. By stationarity and the rotation invariance of the microscopic law, these two extended media have the jointly rotated law of C″ and its independent comparison, before imposing the parent success event. On both success events they coincide with the constructed media throughout the cube of radius $5R$ in lab axes, since $5\sqrt3 R+2U^2h<10R$. Hence the common cube of radius $A/(100K)$ in the rotated axes implies agreement on the claimed smaller lab cube, with the stated probability by a union bound.

## 3. Laboratory direction and arbitrary cuts

The current and receiver are prescribed in lab axes, independently of the selected mark. To verify the test after rotation use (CA2) on a covering of each rotated unit cube by at most $125$ unit cubes in the original axes. At lab separation $s$ their center separation in maximum norm is at least $s/\sqrt3-4\ge s/2$ for all the pairs needed in (PA6), hence at least $400A$. Rotation conjugates both curls with their vector components, leaving $T$ of (1) unitarily equivalent with the rotated coefficient. The local norm for any bounded spectral multiplier is bounded by the sum on the covering pairs. Thus in (PA6) one may use
$$
                  \mathbb E Z_{xy}^2\le125^4 e^{-ds/2^{51}} .
$$
Taking $\sigma'$ in (TB1) gives the same bound $U^{-100}$ on the sum, since now $d/2^{51}=2048\sigma'$ and $\sigma' A\ge2^{38} n_1^{10}$. The homogeneous comparison remains isotropic. The common lab cube is large enough for its translated pulse through distance $A/(500K)$ with all the margins of C″. Thus (PA5) and the early propagation follow using the homogeneous success event in lab axes, exactly as in C″. The rest of (PA7)–(PA8) uses only the resulting norm estimates. Adding $1/(2K)$, $e^{-U^{2/5}}$, $1/(5K)$, $U^{-400}$ and $U^{-100}$ gives less than $2/K$. The laws of the restrictions are all that enter the cut problem since $4b\le2R$. This proves the simultaneous comparison.

For total variation use the drive (PA3) with vacuum exterior and test whether the norm on $Y_b$ at $2n_c b-b/64$ exceeds $1/2$. This time is below $e^{\sigma' b}$ by (TA2)–(TA3), and $Y_b$ lies beyond radius $b$. The response is a measurable functional of the restricted material. For instance on bounded sets approximate the coefficient by its finer dyadic averages, keeping vacuum outside. Multiplications and their inverses converge strongly on $L^2$ by uniform bounds and local $L^2$ convergence. At a fixed nonreal spectral parameter the inverse pencil in (1) then converges strongly by the resolvent identity, hence the self-adjoint versions conjugated by the square roots of the weights have strongly convergent resolvents. This gives convergence for the time evolution by continuous spectral approximation with a large compact cutoff (the spectral tail on each fixed input is uniformly small by convergence of the cutoff and conservation of the full norm). Integrate the prescribed drive and restrict the output. For step coefficients the same argument gives continuous dependence on the finite lists of values. The probability of the test in one law is at least $1-2/K$ and in the other at most $2/K$, giving the lower bound.

**Numerical checks.** The radial shell bound, its scaling and clearance estimates are tested in [thin.py](../code/thin.py) with [output](../data/thin.log). Pulse and error estimates have separate [checks](../code/drive.py).
