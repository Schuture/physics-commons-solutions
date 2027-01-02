# Rigid identical spheres. A packing with only positional disorder

**Proved, using PC-3620.** We give a version in which every particle is an identical dielectric ball, of one radius and one refractive index. All that varies is placement. The construction uses the group correlation of [Theorem P](packing-poisson.md) and a different spectral response argument. Position changes need not be monotone as changes in a scalar multiplication operator.

## 1. The result

**Theorem T.** For each $\delta>0$ and integer $m\ge3$ there is an effectively specified stationary mixing packing of equal non-overlapping spheres in vacuum, all of relative permittivity $1+D$ with
$$
 \min(1,\delta)/12\le D\le\min(1/3,\delta).
$$
(More sharply, the interpolation nodes $D_j\in[D_0/6,D_0/3]$ of Theorem P, Section 5 give $\min(1,\delta)/12<D\le\min(1,\delta)/3\le\min(1/3,\delta)$, so $\delta/12\le D\le\delta/3$ for every $0<\delta\le1$.)
The nonmagnetic, lossless Maxwell operator almost surely has an open interval $(a,b)$ in its positive spectrum with pure point spectral subspace, exponential eigenfield tails of amplitude length $\le64/d$ in conventional units and the dynamical bound (7) of [Theorem L](localization.md). In cycles per conventional length the width is $b-a$, and the squared-frequency width is $b^2-a^2$. In vacuum wavelengths the conventional length is $f\in(a,b)$ and the tail bound is $64f/d$.

The law has no periodic set of sites. Even a bounded-displacement match of the centers to a periodic point set is almost surely impossible. There is a stationary isotropic, spatially unmodulated comparison **point process** with exactly the same joint distributions of up to $m-1$ dielectric point evaluations, and the same point factorial moments to that order. We do not claim it has a different spectral type. The actual process need not be isotropic. The design uses a slowly strained periodic template solely in correlations of $m$ local occupancy decisions. It also has small rigid groups with internal spacings that can fluctuate. Here “rigid” refers to each ball.

The argument for the interval is constructive in the algorithmic sense of Theorem P, Section 9. All parameter bounds are sufficient and extremely conservative. In particular this construction has large voids relative to the particle radius and many small-scale features per wavelength. It is an existence result for ordinary positive bounded scalar dielectrics in the continuum model.

## 2. Placement rule and comparison gap

Let $D_0$ be as in Theorem P. Fix
$$
 \rho=10^{-3},\quad v=4\pi\rho^3/3,\quad \beta=10^{-50}D_0^2,\quad
 \ell=\beta h ,
$$
where $h$ below scales the parent process. The sphere radius is $\rho\ell$ or $\rho\ell f$ in wavelengths. For the moment work at parent scale $h=1$.

Use the parent points $\mathcal X$, anchors and groups in Sections 2–3 of Theorem P. At every ungrouped point keep the parent. At each group draw the visibility vector $b\in\{0,1\}^m$ with conditional probability
$$
 2^{-m}\left(1+\frac{s}{2}\prod_{i=1}^m(2b_i-1)\right).              \tag{T1}
$$
Keep those parents with $b_i=1$. These draws are independent given the grouping and the assigned signs. All proper marginals are independent unbiased bits. The groups are widely spaced internally and between groups. In particular two deleted parents are at least $S-4$ apart with $S=10^4m$. The kept set has covering radius at most seven. If a parent within two was deleted, find a parent within two of a point at distance three from it. This must be a different, hence retained, parent within five of the deleted one.

At a kept parent $c$ take independent $t_c$ uniform in $[0,1]$ and a uniform orthogonal orientation. Use four centers
$$
    c+\beta q_c d_j,\qquad q_c=2-t_c,\qquad
    \{d_j\}_{j=1}^4=\text{oriented copies of }
    \{(\pm1,\pm1,\pm1):\text{product of signs }+1\}.
$$
All four share the same orientation and $t_c$. Uniform orientations can be sampled by taking a uniform unit vector, a uniform azimuth for a second perpendicular vector, and their cross product with an independent random sign for the third. Parent-neighborhood radii are less than $4\beta$. Within a group of four the minimum center distance is $\sqrt8\beta>2\rho\beta$. All draws for these local arrangements can be made before the visibility decisions.

For each **constant** sign obtain a stationary isotropic mixing two-phase medium at permittivity $1+D$ inside all spheres, with air elsewhere. The proof of (P4)–(P7) applies to the indicator of the spheres, with the following changes. Condition on the potential centers of all tetrahedra, the grouping and orientations. At order $m$ the difference of joint indicator expectations is zero except for visits to distinct parent tetrahedra of one full group, where it is $2^{-m}$ by (T1). Indeed the difference of the probabilities of all being kept is $2^{-m}$. Before that order all proper marginals agree. Positions inside the visited balls are within $2+4\beta<2+1/4$ of their targets. Hence the trace sign and diameter bounds in (P5)–(P6) are unchanged. Even using just the first ball of each tetrahedron in one ordering gives a volume per visit $v\beta^3$. Thus in (P6) replace $96^{-m}$ by $(10^{-9}\beta^3)^m$ since $v/2>10^{-9}$. Apply the interpolation with this changed rational constant. The prior choice of $\beta$ was independent of the node $D$.

Use the resulting two effective scalars to form the sign mask with a complete comparison gap as in Section 5 of Theorem P. In physical space scale parents, anchors, displacements and radii by $h$ and assign signs at the anchors by $\mathfrak s(\Phi_0(a_h))$. Superimpose no background material. Take the restrictions there on $a,b,d,F,h$ and the independent environment (28), and require in addition
$$
             d\le\beta^3,\qquad h F\le\beta^6,\qquad h^{-1}\in32\mathbb N.   \tag{T2}
$$
In the coordinate proof flatten $\Phi_0$ once about each **parent**, included even when hidden, using the inner and outer radii $h/4,h/3$. The whole small arrangement is translated, preserving its internal geometry. In reference space $Q=I$ there, $\kappa=\|Q-I\|_\infty\le d/(4F)$ globally and $Q$ is independent of all spacings $t_c$. Parent reference separation is at least $(1-\epsilon)h$, retained cover radius at most $7(1+\epsilon)h$. These facts hold for every realization for which the cover property holds.

The argument for (6) in Section 6 of Theorem P applies as written to the retained tetrahedra. The variance proof only needs homogeneous input, isotropy, boundedness, the local determination in (P2) and an enlargement by $10R$ in parent units, which still covers the extra displacements and visibility decisions. At fixed pitch the material still converges in measure on the starting box as the coordinate displacements tend to a translation, with eventual agreement of the finitely many relevant signs. The stage tests in Section 9 there apply with (T1), the new radius and tetrahedron formula. Conditional visibility probabilities are rational and orientations are additional elementary uniform inputs. Requirements (T2) only make the final choices finer. In the concentration and multiscale steps one may use $M=1024h^{-3}$ counting **parents** whose possible arrangement meets the box, by the separation bound. We verify the spectral response needed for these steps next.

## 3. Uniform positive response of a single isolated tetrahedron

We use electrostatics here as an estimate for the *actual* field on very small supports. Section 4 bounds the error in applying it to an arbitrary Maxwell eigenfield. The whole proof includes all multipoles. See [tetra.py](../code/tetra.py) for separate finite-dimensional checks and [tetra.log](../data/tetra.log).

Scale $\ell$ to one and use a fixed orientation. Write $U_t$ for the union of the four balls of radius $\rho$ at $q d_j$, $q=2-t$. On all of $\mathbb R^3$ use the orthogonal projection $P$ onto gradients, the multiplier $\widehat k\widehat k^T$ at nonzero Fourier momentum. This is the closure of compactly supported smooth gradients. For example the orthogonal complement is exactly the divergence-free space by testing and Fourier transformation. For a constant complex vector $p$ define
$$
 \mathcal A(t,p)=\min_{u\in{\rm ran}\,P}
       \left(\int_{\mathbb R^3}|u|^2+D\int_{U_t}|p+u|^2\right).
$$
The minimizing gradient $u$ satisfies $u=-D P\,1_{U_t}(p+u)$. Thus, with $\Gamma$ the compression of $P$ to the four balls, and $Jp$ the constant vector on these balls,
$$
 1_{U_t}(p+u)=(I+D\Gamma)^{-1}Jp,\qquad
 \mathcal A=D\langle Jp,(I+D\Gamma)^{-1}Jp\rangle .                  \tag{T3}
$$
The value follows by testing the minimizing equation with $u$. Identify the four component spaces by translation with $L^2$ on balls at zero. In these coordinates $J$ is fixed with $\|Jp\|^2=4v|p|^2$.

Split $\Gamma=\Gamma_0+L$ into diagonal and off-diagonal blocks. The diagonal is independent of positions and $\Gamma_0 Jp=Jp/3$. Indeed $P$ is convolution with the negative Hessian of the Newton potential in distributions, by Fourier transformation or the integrated heat kernels in (P5). The Newton potential of a unit-density ball with kernel $1/(4\pi|x|)$ is radial with Laplacian $-1$ inside, hence a constant minus $|x|^2/6$ there. This follows as well from angular integration of $1/|x-y|$. The off-diagonal blocks have smooth kernel $K(x)$ of (P5) between different balls. For $|x|\ge2$,
$$
 \|K(x)\|\le2/(4\pi |x|^3),\qquad
 \|\partial_e K(x)\|\le12/(4\pi |x|^4)<0.06\quad(|e|=1).
$$
Differentiate the unit vector and the scalar radial factor to get the second bound. Across a pair the speed is $\sqrt8$, and the distance exceeds two. Bounding each block by $v$ times its kernel bound, then the three-block row and column sums, gives
$$
 \|L\|\le0.06\,v,\qquad \|L'\|\le v ,
$$
where prime means increasing $t$. These estimates also prove norm differentiability by the smooth kernel on the compact separated sets.

For $|r|\le \rho$ the value in ball $i$ is
$$
 (L Jp)_i(r)= v q^{-3} \sum_{j\ne i} K(d_i-d_j+r/q)\,p .             \tag{T4}
$$
This follows by spherical averaging in the source ball, since each component of the kernel is harmonic there. The spherical mean identity follows by integrating the Laplacian over concentric balls to get zero radial derivative of the mean. Also the average in the receiving ball equals the center value. At a vertex the sum of the three numerator matrices is
$3I-3\sum_{j\ne i} n_{ij}n_{ij}^T$, with $n_{ij}=(d_i-d_j)/\sqrt8$. Direct multiplication gives $\sum_{j\ne i}n_{ij}n_{ij}^T=(I+d_i d_i^T)/2$. The numerator sum has eigenvalues $-3,3/2,3/2$. It sums to zero over vertices. Therefore
$$
 \langle Jp,LJp\rangle=0,\qquad
 \|LJp\|\ge \frac{v}{2000}\|Jp\|,
$$
using $(3/2)/(4\pi(\sqrt8)^3\cdot8)>1/2000$ and the norm of the averages. Differentiating (T4) gives
$$
 L'Jp=(3/q)LJp+W,\qquad
 \|W\|\le 0.18\rho\,v\|Jp\|\le0.36\|LJp\|.
$$
Indeed the differentiated arguments contribute a factor at most $\rho q^{-2}$ in a region where the derivative bound applies.

Put $R_c=(I+D\Gamma_0)^{-1}$. Then $I/2\le R_c\le I$ and $R_c Jp=a_c Jp$, $a_c=(1+D/3)^{-1}\ge3/4$. Expand (T3) in the absolutely norm-convergent series with powers of $-D L R_c$ after the first $R_c$. The linear-in-$L$ term vanishes. The quadratic term is $D^3a_c^2\langle LJp,R_c LJp\rangle$. The derivative of the inner product is at least
$$
 (3/q-0.72)\|LJp\|^2\ge0.78\|LJp\|^2 .
$$
Use the uniform derivative bounds to differentiate the remaining terms. Their total derivative in absolute value is at most
$$
 \|Jp\|^2\sum_{j\ge3}jD^{j+1} v(0.06v)^{j-1}
 \le0.02 D^4 v^3\|Jp\|^2
$$
by the geometric series and $v<5\cdot10^{-9}$. Combining these inequalities gives the conservative bound
$$
                \partial_t\mathcal A(t,p)\ge10^{-8}D^3 v^3|p|^2 .   \tag{T5}
$$
The cancellation before the positive quadratic term in the coupling is important. A general displacement of one ball does not have the tetrahedral cancellation used here.

**Shape identity.** Choose a $C^1$ vector field $X$ equal to $-d_j$ on each ball and zero outside the union of the balls of radius $1/2$ around their centers. Use translated radial cubic cutoffs equal to one up to radius $1/8$, then decreasing to zero at $1/2$ by the polynomial in (28). These supports are disjoint. Put
$$
 M_X=(\operatorname{div}X)I-DX-DX^T .
$$
Here $DX$ is the Jacobian, not the contrast times $X$. We have $\|DX\|\le20$, $\|M_X\|\le100$ and $\int M_X=0$. The map $y=x+sX(x)$ for small signed $s$ transports each ball exactly to its position at $t+s$. Its material weight pulled to the original variables is multiplied by
$$
 \det(I+sDX)(I+sDX)^{-1}(I+sDX)^{-T}=I+s M_X+O(s^2).
$$
This is the inverse coordinate convention to the physical-to-reference map in (28), since the deformation now goes from old to new geometry and we use new fields on old coordinates.

For $e=1+D1_{U_t}$ and $E_p=p+u$ from (T3), one has
$$
          \partial_t\mathcal A(t,p)=\int e\,E_p^* M_X E_p .           \tag{T6}
$$
For proof use the old minimizer as a transported trial. Its total gradient in new coordinates is $(I+sDX)^{-T}E_p$, with the right side evaluated at the preimage. It is again $p$ plus an admissible gradient, since the change of scalar potential from $p\cdot y+\phi(y)$, $u=\nabla\phi$, is compactly supported and locally $H^1$. This argument can also be performed first on smooth potentials approximating in gradient norm. The difference in the two $\int|u|^2$ terms equals the difference of the integrals of the **total** squared gradients on a bounded domain containing the deformation. The constant parts cancel and the cross term integrates to zero by compact support of the potential change. Thus the change in the trial energy has linear term exactly the right side of (T6). Since the minimum is differentiable by (T3)–(T4), comparison for the two signs of $s$ proves equality. The potential exists also directly from the Newton formula below. A constant magnetic vector has zero contribution to this shape integral. At scale $\ell$ translate the field $X$ and multiply it by $\ell$ with argument divided by $\ell$. The matrix bound is unchanged and (T5)–(T6) acquire the volume factor $\ell^3$.

## 4. Quantitative approximation near all the moving clusters

Consider any finite torus used by Theorem L in reference coordinates and a joint eigenfield $\Psi=(H,E)$ at $f\in J_{2d}$ normalized in energy. Call a kept parent interior if its reference center $c_i$ is inside the box and more than $h/2$ from the faces. Move only these parents' four-ball arrangements, via their own $t_i$. Let $X$ denote the sum of the scaled fields in (T6) for them. Their supports are disjoint and in $Q=I$. The exterior parent clusters and those near the seam never need to be moved.

Write $E_T,H_T$ for the ordinary divergence-free projections, including the constants. By equipartition of the weighted energy in (1) ($\int H^*QH=\int E^*\varepsilon QE=1/2$) with $\tfrac12 I\le Q\le 2I$ and $1\le\varepsilon\le4/3$, we have $\|E\|\ge1/\sqrt8$ and $\|E\|,\|H\|\le1$; the curl equations $CE=-ifQH$, $CH=if\varepsilon QE$ at $f\le F$ then give $\|\nabla E_T\|=2\pi\|CE\|\le20F$ and $\|\nabla H_T\|=2\pi\|CH\|\le20F$. Here $\kappa\le\beta^3$. Projecting $QH$ and $\varepsilon Q E$ onto gradients,
$$
 \|H-H_T\|\le\kappa,\qquad
 \|E-E_T\|\le(\kappa+(1+\kappa)D)\|E\|,
 \qquad \|E_T\|\ge 1/5.                                              \tag{T7}
$$
The last inequality uses $D\le1/3$.

Let $B_i$ be the cube of side $h/2$ centered on an interior parent and $p_i,k_i$ the averages of $E_T,H_T$ on it. These cubes are disjoint since their diameter is $\sqrt3 h/2$. Then
$$
 \sum_i h^3(|p_i|^2+|k_i|^2)\le16,\qquad
                      \sum_i h^3 |p_i|^2\ge10^{-8}.                  \tag{T8}
$$
For the lower bound tile the torus by cubes of side $32h$. Each contains a $B_i$ by the retained cover estimate, using the center of the tile. Replacing $E_T$ by tile averages costs at most $32h\|\nabla E_T\|$ by cube Poincaré. Replacing the average of each tile by that of its selected $B_i$ costs at most $512$ times this, by Cauchy–Schwarz and the square root volume ratio. Hence
$$
 \|E_T\|\le\sqrt{32^3}\left(\sum_i h^3|p_i|^2\right)^{1/2}
     +32\cdot513\,h\|\nabla E_T\|.
$$
Now use (T2) and (T7).

Write $\chi_i$ for the indicator of the four actual balls at the interior parent, $u_i=\nabla\phi_i$ for its isolated static corrector in $\mathbb R^3$ with incident field $p_i$. Use the actual length $\ell$, rotation and position. By (T3), for $b_i=\chi_i(p_i+u_i)$,
$$
 \|b_i\|_2\le (4v\ell^3)^{1/2}|p_i|,\qquad
 \|b_i\|_1\le4v\ell^3 |p_i|,\qquad \|u_i\|_2\le D\|b_i\|_2.
$$
The Newton formula is $\phi_i=D\sum_j(\partial_j(1/(4\pi|\cdot|)))*(b_i)_j$ since its gradient is $-D P b_i$. This defines a locally $H^1$ function by local integrability of the potential kernel, the $L^2$ input of compact support and the projection bound. At distance at least $h/10$ from the parent, the distance to the support is at least $h/20$. Consequently
$$
               |u_i|+|\phi_i|/h\le 10^5\beta^3 |p_i|                 \tag{T9}
$$
by the first and second Newton derivative bounds.

Cut $\phi_i$ off with a radial function $\eta_i$ about $c_i$ equal to one out to $h/10$ and zero from $h/5$ on with slope bounded by $10/h$. Its support is inside $B_i$ in $Q=I$. Put $\widetilde u_i=\nabla(\eta_i\phi_i)$. For a scalar $H^1$ test $g$ on the torus, test $\operatorname{div}(u_i+D b_i)=0$ against $\eta_i(g-\bar g_i)$, where the bar denotes the $B_i$ average. This test is supported inside $B_i$. It gives
$$
 \left|\langle \widetilde u_i+D b_i,\nabla g\rangle\right|
 \le 2\cdot10^6\beta^3 h^{3/2}|p_i|\|\nabla g\|_{B_i}.
$$
Indeed the two remaining terms involve $\phi_i\nabla\eta_i$ paired with $\nabla g$ and $u_i$ paired with $(g-\bar g_i)\nabla\eta_i$. Use (T9), $\|g-\bar g_i\|\le(h/2)\|\nabla g\|_{B_i}$ on that cube and the volume bound. Summing costs at most $10^7\beta^3\|\nabla g\|$ by (T8).

Let $P_{\rm grad}$ project onto periodic gradients. The corrected field therefore obeys
$$
 \left\| P_{\rm grad}\varepsilon Q\left(E_T+\sum_i\widetilde u_i\right)\right\|
 \le \kappa+10^7\beta^3+10 hF+ \sqrt{500hF}.                           \tag{T10}
$$
To verify the last two terms, all four balls of each interior cluster are in the region where $\eta_i=1$. The unexplained material term there is $D\chi_i(E_T-p_i)$, whose total norm is at most $(h/2)\|\nabla E_T\|$ by Poincaré. Every part of the remaining material within the torus lies in a strip of width $h$ along the seam, and $Q=I$ within the particles even if clipped. The estimate in Section 3 of [Theorem R](radii.md) bounds the norm of $E_T$ on the strip by $\sqrt{500hF}$. Everywhere else the error relative to the identity on $E_T$ is at most $\kappa$ in norm. This proves (T10).

The difference between the true electric field and the one inside (T10) is a periodic gradient. Project its weighted value and use $P_{\rm grad}\varepsilon QE=0$, $\varepsilon Q\ge I/2$, testing with the difference itself. Its norm is at most twice the right side of (T10). On the union of supports of $X$, compare the true pair with the local pairs
$$
                    (k_i,\,p_i+u_i)
$$
on each respective support. The joint unweighted norm of the difference there is at most $10^9\beta^3$ by (T2), (T7), (T10) and the cube Poincaré estimates for $p_i,k_i$. The norm of the local pairs there is at most $200\beta^{3/2}$ by (T8), the bound on $\|u_i\|$ and volume at most $(8\ell)^3$ per support. These are uniform estimates over normalized eigenfields, with no regularity assumptions at a clipped interface.

## 5. Spectral concentration from a collective motion

By the norm bound on $M_X$, replacing the actual fields by the above local pairs in the next integral costs at most
$$
 200\big(400\beta^{3/2}10^9\beta^3+10^{18}\beta^6\big)
   \le 10^{21}\beta^{9/2}.
$$
For each local pair the constant magnetic contribution is zero, and the electric contribution is given by (T5)–(T6). We conclude from (T8) that
$$
 \begin{aligned}
 \mathcal R
   &=\int H^*M_X H+\varepsilon E^*M_X E\\
   &\ge 10^{-16}D^3 v^3\beta^3-10^{21}\beta^{9/2}
    \ \ge\ 10^{-47}D_0^3\beta^3 .
 \end{aligned}                                                       \tag{T11}
$$
Indeed $D\ge D_0/6$, $v>10^{-9}$ and $\beta^{3/2}=10^{-75}D_0^3$.

Condition on the parent geometry, orientations, visibility, large-scale environment and any noninterior spacings involved in a given test. The remaining $t_i$ are independent uniform. Increase **all interior** $t_i$ by the same small $s>0$ staying inside their parameter cube. Under $x\mapsto x+s X(x)$ the geometry goes precisely to the displaced one. This is a diffeomorphism of the torus equal to identity near the seam. For the pulled-back pencil the operator $D$ of (1) is fixed (here the letter for the differential operator is as in Theorem L). The weight changes in norm by
$$
 s\,\operatorname{diag}(M_X,\varepsilon M_X)+O(s^2).
$$
In fact the transformation is supported inside a region of identity metric and leaves the pulled-back material interfaces fixed. The same calculation works with independent sufficiently small changes to each spacing, proving local continuity and Lipschitz bounds for the ordered frequencies by relative comparison of the two quotient forms and masses in (2).

At **every** ordered frequency $f=f_j(t)\in J_{2d}$ the lower right rate of decrease along the simultaneous direction is at least
$$
       f\,10^{-47}D_0^3\beta^3
          \ge \frac{d^3}{1024 F^2}.
$$
This uses (T2), $f\ge2d$ and $\beta=10^{-50}D_0^2$. At a multiple eigenvalue use the converging-subsequence argument of (10) for the pulled-back fields on the fixed domain. The first-order term in the tested eigen-equation is $f\mathcal R$ on a normalized limiting eigenfield. The uniformity in (T11) justifies the lower bound along every subsequence.

For the probability estimate we do **not** need individual monotonicity. Let $I$ be a closed interval strictly inside $J_{2d}$, and $Y$ one ordered frequency clipped to $I$. Along lines parallel to the common direction $Y$ is nonincreasing. Indeed it is Lipschitz on compact segments, with nonpositive derivative almost everywhere by the bound wherever the value is interior. At a clipping endpoint a derivative of the clipped function, if it exists at an interior point of the line, must be zero there. Integrate along each segment. With $n$ interior variables, this gives the nonnegative difference
$$
 0\le\int_{[0,1-s]^n}\!\big[Y(t)-Y(t+s\mathbf 1)\big]\,dt
 \ \le\ n s |I|.
$$
For the upper bound translate the second cube, cancel the overlap, and subtract the lower endpoint before bounding the remaining integral by the missing volume times $|I|$. Apply Fatou to the difference divided by $s$, using the lower right rate at levels in the interior of $I$. Slight enlargements handle endpoints. Since disjoint balls of radius $(1-\epsilon)h/2$ around the interior parents lie inside the radius-$R$ box of volume $(2R+1)^3\le 27R^3$, their count obeys $n\le 27R^3/(\tfrac{4\pi}{3}((1-\epsilon)h/2)^3)<55h^{-3}R^3\le 27MR^3$ (with $M=1024h^{-3}$). The count (9) then yields (11), in fact with unit density in this calculation (so the density bound $\rho_{\rm dens}\in\{1,2\}$ in (5)—distinct from the sphere-radius ratio $\rho=10^{-3}$ here—holds). All tests used in (12) allow their own conditioning for this single-box estimate. For independence between the two big boxes condition on geometry and visibility, leaving the independent spacings in the two disjoint lists. The local approximations in (P8) still work since they compute the parents in an enlarged neighborhood, then the group decisions and orientations and independent local spacing variables there. This proves (14) in its separated version and all the localization assertions of Theorem T by Section 8 of Theorem P (with the simultaneous-spacing Wegner bound (11) above replacing Section 7 of Theorem P).

## 6. Spectral occupation and statistics of the physical packing

Use the stage-zero parent patches of pitch $1.02$ from Section 2 of Theorem P. Require all relevant parents visible, with spacings near $t=1/2$ and orientations close to the identity. For any fixed patch size and tolerances this has probability bounded below by a strictly positive constant conditional on the parent and anchor processes and sign environment, by (T1) and the independent local draws. Infinitely many sufficiently separated parent patches recur, so every requisite finite approximation occurs almost surely. The corresponding exactly repeated tetrahedron packing has period $1.02h$. Its lowest transverse band starts at zero and exceeds $F$ at an axial half reciprocal vector by the same vacuum comparison as in Section 6 of Theorem R. Thus the cut-off Bloch trial argument there puts all of $(0,F]$ in the spectrum almost surely. This uses positive probabilities only for spectral occupation, independently of the proof of localization on the window.

The same argument at pitches 1.02 and 1.60, without the orientation or spacing restrictions, gives large patches of two different local number densities, each four times the corresponding parent density at physical scale. This proves the bounded-displacement obstruction. Almost surely no three distinct sphere centers form an arithmetic progression. This is true within one tetrahedron by noncollinearity. For any triple from more than one parent, at least one parent occurs just once in the triple and its independent continuous spacing has nonzero vector coefficient in the candidate linear relation. Take a countable union. This proves the assertion about periodic subsets.

Stationarity and mixing follow by the product and factor argument of Theorem P. As a homogeneous comparison point process use the same parent process, grouping and local arrangements but independent fair visibility bits at the designated parents and visibility one elsewhere. It is isotropic. Conditional on all these potential arrangements, an observation at a point can depend on at most one visibility bit since parent neighborhoods are disjoint. Thus any $m-1$ such observations have exactly the comparison joint law. A sum over distinct actual sphere centers of a bounded compactly supported test of $j<m$ positions has the same expectation as in that comparison process. Indeed each summand on the potential centers uses at most $j$ visibility bits, and local counts are bounded. This proves the factorial-moment assertion. Higher-order correlations can still encode long-range information. The proof exploits this information in the comparison gap.

