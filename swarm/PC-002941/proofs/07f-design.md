# 7F. Stacks with a coherent transmission band in two and three dimensions

**Proved, with Sections 7G–7H.** There is also a positive answer, in a specified direction, with genuine randomness. For $d=2$ or $3$ and any prescribed $\lambda\in(-1,\infty)\setminus\{0\}$ there are stationary ergodic stealthy arrangements of identical separated balls with the following properties.

* Their exact gap is $0<|q|<2\pi$ in the sense of having zero diffraction there. They have transverse lattice periods, with a positive-entropy aperiodic sequence of rows. The amount of random information is extensive in the number of rows, not in the $d$-dimensional volume. They describe anisotropic disorder.
* On an interval $0<k<k_*$ the **normal-incidence coherent amplitude in identical leads** satisfies
$$
                  |\mathbb E t_N|\ge c>0                       \tag{7F.1}
$$
for all thicknesses of $N$ complete rows, for each of (5.2) and (5.3) simultaneously. In particular this covers both polarizations in both dimensions, including full vector Maxwell in three dimensions. The sample powers are bounded below as well. Use the faces and transmission convention of Section 5.1. In the infinite medium there are bounded propagating solutions in the corresponding normal sectors with a deterministic linear phase and a uniformly small phase error. We do not claim exact unit transmission or (7F.1) for oblique incidence.
* On this low interval the **physical full-space spectrum** of both systems is purely absolutely continuous. See Section 7H, which proves a more general statement using the transverse periodicity. There are no spatially square-integrable localized eigenmodes. The normal Bloch sectors themselves also have no modes square integrable in the crossing coordinate. A general statement about other *fixed transverse fibers* would be stronger than this and is not needed for the full-space conclusion.

As in 5.1 the scalar channel has a longitudinal elastic realization. In particular transverse periodicity does not decide the coherent-wave question: Sections 5–7E gave exponential attenuation, including for normal incidence. This section changes the row decoration and its statistics. The law is selected at fixed contrast, then kept fixed throughout the band.

## F1. Moving balls transversely

In each row of height one, at height $j+1/2$, take the transverse lattice $\mathbb Z^{d-1}$ decorated by
$$
       s_{j,l}\,v,\qquad v\in\mathcal V=\{\pm e_i:1\le i\le d-1\},
                              \qquad l=1,2,3 .                  \tag{7F.2}
$$
Write $h=2(d-1)=|\mathcal V|$. Use base values $s=(\sigma^2,\sigma,0.31)$ with $\sigma>0$ sufficiently small. The entries will stay in a small neighborhood of these values. The ball radius $R$ is sufficiently small after choosing $\sigma$. This ensures uniform disjointness, also in transverse projection within one row. Write $f=|B_R|$ for the volume of one ball and $f_0=3hf$. At transverse zero frequency each row has the same weight at the same height, and the other transverse frequencies have modulus at least $2\pi$. Section 5.1 therefore proves the gap for arbitrary allowed entries and after common ball decoration. The row symmetries give the uncoupled equal transverse channels for (5.2) at normal incidence.

Use the exact real transfers of Section 5 at normal incidence, normalized by (5.6). We need their smoothness in the sequences of transverse positions, including all label derivatives through order two. Here are details addressing the discontinuity of a moving indicator. In (5.4) restrict the first equation to the balls, identifying their interiors by translation with reference balls. The unknowns become $Z$ and these restricted fields. The input $\iota u$ and the output $\pi(IF)$ are now fixed bounded operators independent of the transverse positions, since there is no displacement in $y$. The compressed $K_k$ on each individual ball is unchanged by its transverse translation. Every other pair has positive separation. The pair kernels and any fixed positive number of transverse position derivatives are bounded as operators with exponential decay between distant rows. For different heights with $|y-y'|$ bounded below this follows directly from (5.5) and its scalar analogue by summing the modes with polynomial factors.

For pairs at the same height one can see smoothness in the transverse differences as follows. On the full cylinder use the high part of the corresponding full Fourier multiplier, multiplying by $1-\chi$ with $\chi$ smooth, one on the unit ball and zero outside radius $\pi$. It is analytic in a disk of small $k$. In physical space it is the transverse periodization of a kernel smooth away from zero with rapidly decreasing derivatives at infinity. To check this decompose the Euclidean high multiplier on dyadic shells of size $L\ge1$. The inverse transforms with $b$ derivatives are bounded by $C_{b,M} L^{d+b}(1+L|x|)^{-M}$ for every $M$ by rescaling and integration by parts (the symbol has order at most zero). This suffices away from the singularity, and periodization follows by taking transverse Fourier coefficients, initially for finite sums. On the cylinder this procedure changes only the $G=0$ part of $K_k$, a bounded convolution operator in height independent of the transverse displacements. This proves the assertion also for the vector contact term.

The weighted inverses of Section 5.3 apply in these coordinates by the same compressed equation. Thus the normalized transfers are smooth maps of the bounded sequences, analytically in $k$ on a smaller disk, with all needed uniform derivatives by the inverse formula. They are continuous at each cell under coordinatewise convergence. Their first derivatives as kernels are exponentially local, uniformly for smaller complex $k$. Indeed at an anchor the source in the differentiated compressed equation is from interactions with the varied balls. Between weights $\delta_1<\delta_2$ as in 5.3 its norm is bounded by $C e^{-c l}$ for a unit change at distance $l$: either the source is there or it has an exponentially decaying factor bridging to that cell. Take the two weights sufficiently small compared with the bridging exponent. The inverses with the larger weight then give that decay in the anchored solution. For a change of all data beyond distance $l$ one may equivalently compare equations, using the same bound summed over those cells. The derivative in a direction varying coordinatewise continuously has the same continuity, by truncating these tails and applying the differentiated equation. Frequency derivatives have the estimates by analyticity. The real transfer at $k=0$ is identity. At negative $k$ it is conjugated from the positive-$k$ one by $\operatorname{diag}(1,-1)$, by (5.4). In traveling coordinates this gives the symmetry of 4G.

## F2. Two responses of a periodic decoration

Let $C_j$ be the static polarization in (6.2) for the new rows. Define
$$
  U_j=\int_{\text{cell }j} I K^{(2)} I,\qquad
     K^{(2)}_G(y)= e^{-|G||y|}/(2|G|)\quad(G\ne0),
                       \qquad K^{(2)}_0=0,
$$
with the last $I$ the indicator on the whole cylinder. For constant choices of $s_{j,l}=s_l$ write $C(s),U(s)$ for these two responses. We claim
$$
               \det\frac{\partial(C,U)}{\partial(s_1,s_2)}
                                             \ne0 .             \tag{7F.3}
$$
The two scales of the decoration are used to give this independence.

On the unit $d$-torus let $G_*$ be the inverse Laplacian kernel with zero mean, for $-\Delta$. Near zero it is the Newton potential $\Phi$ plus a smooth function, with $-\Delta\Phi=\delta_0$. Indeed subtract a smooth cutoff of $\Phi$ localized to a small coordinate ball. The remaining Poisson right side is smooth with mean zero, hence its nonconstant Fourier coefficients divided by squared frequency give a smooth correction. Write
$$
       \Phi'(r)=-1/(\omega_d r^{d-1}),\qquad
        \omega_d=|\mathbb S^{d-1}|.
$$
Denote the $3h$ centers by $z_i$ on the torus. For fixed distinct centers, as $R\downarrow0$,
$$
 \begin{split}
 \frac{\partial_{s_l} U}{f^2}
   &\ \longrightarrow\
       \partial_{s_l}\sum_{i\ne j}G_*(z_i-z_j),\\
 \frac{\partial_{s_l} C}{f^2}
   &\ \longrightarrow\
       \lambda^2 c_\lambda^2\,
       \partial_{s_l}\sum_{i\ne j}
         (\partial_1^2 G_*)(z_i-z_j),
              \qquad c_\lambda=(1+\lambda/d)^{-1}.             \tag{7F.4}
 \end{split}
$$
For the first equality, removing the zero transverse modes does not change the derivative since the height profile of total occupied area is fixed. The self integrals are independent of translation, and shrinking the other ball averages proves the result.

For the second equality, for a periodic input the static solution is the periodic corrector of (6.4), by the same transverse reflection and weighted inverse argument. On the balls let $T$ be the compression of the periodic Hessian convolution $\nabla\nabla^T G_*$, which is minus the longitudinal projection on the nonconstant torus modes. Set $F=(1-\lambda T)^{-1}e_1$ on their union. The self-adjoint inverse has norm at most $1/\min(1,1+\lambda)$. In the coordinates on the translated balls,
$$
  C=\lambda\langle e_1,F\rangle,\qquad
  \partial_{s_l}C=\lambda^2\langle F,(\partial_{s_l}T)F\rangle .
$$
Subtract the individual full-space singular self terms in $T$. The rest and its position derivatives have norm $O_s(f)$ for fixed centers by bounded kernels, where the subscript permits dependence on the separations. The Hessian of $\Phi$ convolved against a ball indicator is $-1/d$ times identity inside that ball, by radial symmetry and the Poisson equation. Consequently
$\|F-c_\lambda e_1\|_2=O_s(f^{3/2})$
by applying the bounded inverse to the residual. The self terms have zero position derivative, so substitution and the smooth remaining kernel averages prove (7F.4).

We check the two columns of (7F.4) as $\sigma\to0$ **in the limiting coefficients after removing $f^2$**. Permutation symmetry replaces $\partial_1^2$ in the sum by the average over the $d-1$ transverse second derivatives. On a transverse difference of length $r$ the Newton part of this average is
$$
 \frac{1}{(d-1)\omega_d}\,r^{-d}.
$$
Indeed the vertical second derivative is $-1/(\omega_d r^d)$ and the Laplacian vanishes there. Use the constants
$$
        A=\sum_{v\ne w\in\mathcal V}|v-w|^{2-d},\qquad
        B=\sum_{v\ne w\in\mathcal V}|v-w|^{-d}
$$
with ordered pairs. Then for columns $l=1,2$, respectively, the limiting scalar derivatives multiplied by $s_l^{d-1}$ tend to
$$
                -\omega_d^{-1}(A,\ A+2h^2),
$$
and the limiting electric derivatives multiplied by $s_l^{d+1}/(\lambda^2 c_\lambda^2)$ tend to
$$
                 -\frac{d}{(d-1)\omega_d}(B,\ B+2h^2).
$$
For column one the leading terms are within orbit one. Terms with orbit two have derivative at most a constant times $s_2^{1-d}$ or $s_2^{-d-1}$ respectively and hence disappear after scaling. For column two the $2h^2$ ordered terms with orbit one contribute as differences of length asymptotic to $s_2$ with radial derivative tending to one. All terms with orbit three and the smooth remainders stay bounded. This proves the two formulas. The cross product of the first electric and second scalar derivatives dominates the other product by a factor growing as a positive constant times $(s_2/s_1)^2$. Thus choose $\sigma$ sufficiently small, then $R$ sufficiently small for that choice, proving (7F.3) for the **exact** responses. This ordering works at any fixed admissible nonzero contrast.

**Numerical.** [check_rows.py](../scripts/check_rows.py) tests (7F.4) in the small-radius limit with a heat-kernel split on the torus and three pairs of scales. See [output](../data/check_rows.txt). The final column uses repeated point dipoles as an additional approximation only.
