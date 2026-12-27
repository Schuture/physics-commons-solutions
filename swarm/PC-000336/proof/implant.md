# A lower density bound from changing only displacements in a finite cube

**Theorem D″ (proved).** In the packing of [C](cores.md), for each fixed allowed $m$ and all sufficiently small contrast allowances, the *same* law satisfies
$$
             e^{-U^{1010}}|I|\le \nu(I)\le C|I|,
                      \qquad I\subset J^\circ\ \text{Borel}.         \tag{DB1}
$$
Here $\nu$ is the expected physical spectral measure per unit volume. The same assertion holds in [J](pairs.md) and [N](nonperiodic.md), including [M](rate.md). It holds also for the expected count divided by volume on sufficiently large aligned untwisted tori. The upper bound is [D′](density.md). The lower bound is tiny, and compatible with the extreme upper bound on **total** weight in (O2) for the packings without cores. Its feature is the linear dependence on interval length down to arbitrarily fine resolution, with no exceptional subintervals. It complements the much stronger count asymptotic on the scales of (CA3).

Here is the strategy. We use two rare local distributions of the **existing** independent displacements, both with bounded density relative to the original local law. They change the scalar static response at order $D^3$ with no change in the number or radius of the spheres. A sufficiently large test cube has a different number of levels below the target at the two endpoints. The change of count survives insertion of that cube in a much larger system. A localized resolvent estimate and a relative count argument are needed here. Agreement of eigenfrequencies to a small error independent of $|I|$ would not suffice. We then integrate along a path between the two displacements, charging its velocity only to **local** spectral weight.

Use the notation of C and D′, in particular $A$ is the block side, one for the packings without cores. Write $F=16U^{97/200}$, $d=2^{-26}U^{-103/200}$, $U=\rho^{-200}$. We take the allowance small enough in the estimates below for fixed $m$. Constants in asymptotic notations never depend on the target $f\in J$ or on the side of the larger torus. In particular $F/300\le f\le F$. The lower proof does not require the volume-linear upper bound of D′. It uses only the local tests leading to (DA2).

## 1. Two auxiliary laws of displaced pairs

Work first at microscopic pitch one. Use the homogeneous parent process of [P](packing-poisson.md), also its truncation at the stage of [(Q9)](power-packing.md). Keep **all** parents for these auxiliary laws. Use exactly (J1) with independent orientations and ordinary independent $-$ coordinates. For a $+$ coordinate vector take
$$
        t_{i,+}=\tfrac12\mathbf 1+\epsilon z_i,\qquad
           \epsilon=2^{-16},\qquad z_i\in[-1/2,1/2]^3.
$$
Thus the physical displacement from its unperturbed place is $\alpha O_i z_i$, $\alpha=\epsilon/200$, in these microscopic units. To group the $z_i$ use extra independent oriented Poisson anchors, with the rule of P for triples but with
$$
                 S=2^{128},\qquad R=12 S .
$$
Use targets $a,a+S e,a+2S e$ for unit direction $e$, with the same isolation, distance-two cutoff and nearest-parent rule as in [the static proof](power-static.md), Section 1. These groups are disjoint, and independent across groups conditional on the geometry. Unassigned $z_i$ are independent uniform. In each triple write $1_j^\pm$ for the indicator on $z_j$ of a ball of radius $1/32$ centered at $\pm O_j^T e/4$, and $1_j^0$ with the same radius at zero. Put
$$
 H_1=1_1^+-1_1^-,\qquad
 H_2=(1_2^++1_2^--2\,1_2^0)/2,\qquad H_3=1_3^+-1_3^- .
$$
The densities on the three cubes for endpoints $0,1$ are respectively
$$
          1+\tfrac12 H_1H_2H_3,\qquad 1-\tfrac12 H_1H_2H_3.          \tag{DB2}
$$
All three signed factors have integral zero, absolute value at most one and supports inside the respective cubes. The proper marginals are unchanged. The rule is isotropic by the use of the rotations at the individual parents. It can be sampled with independent uniforms at the anchors, for instance by rejection from the uniform triple. This dependence on raw data has the same spatial bounds as for P with its new (fixed) $R$.

Denote the stopped-law effective scalars by $c_0,c_1$, evaluated at contrast $D$. Then
$$
                  1\le c_i\le 1+D,\qquad
               c_1-c_0\ge b D^3\ge U^{-1/32}                       \tag{DB3}
$$
for a constant $b>0$ and sufficiently small allowance. We give the sign proof since a scalar difference at second order would be problematic at fixed volume fraction.

Use the projection series (P4). Orders one and two agree by the proper marginals in (DB2). At order three, the difference of the two expectations involves only visits, in some order, to the **three different $+$ balls of one group**. All other terms omit a signed factor and integrate to zero. This follows at the integrable heat cutoffs in P, Section 4 by conditioning on geometry including the orientations. The three regions stay uniformly separated. Thus all kernels of this difference converge there to (P5), and the translation average can be taken per anchor as in (P6). Sum the six orderings and put
$$
  \mathcal H(X_1,X_2,X_3)=
       \tfrac13\sum_{\pi\in S_3}
       \operatorname{tr}\big(K(X_{\pi_1}-X_{\pi_2})
                             K(X_{\pi_2}-X_{\pi_3})\big),\quad
  K(w)=\frac{|w|^2 I-3w w^T}{4\pi |w|^5}.
$$
Use $X_i$ for the actual three points being integrated, including their offsets **within** their respective balls. At $0,e,2e$ the derivative $\partial_{1,e}\partial_{2,e}^2\partial_{3,e}$ of $\mathcal H$ is $-414/(4\pi)^2$. Indeed on the line set $v_1=(y-x)^{-3}$, $v_2=(z-y)^{-3}$, $v_3=(z-x)^{-3}$ for coordinates $x<y<z$. The expression is $4(v_1v_2+v_2v_3+v_3v_1)/(4\pi)^2$, whose three products have derivatives $-72,-63/4,-63/4$ at $0,1,2$.

In coordinates divided by $S$ after subtracting $a$, all deviations from this triple throughout the displacement tests have length $\le4/S$. The indicated fourth derivative stays below $-1$. For detail, rotate $e$ to the first axis. On the complex polydisk of coordinate radii $1/64$ about the ideal triple the squared lengths continued as $w^T w$ have positive real parts above $.8$, since each difference vector changes in norm by at most $2\sqrt3/64$. Use the branch positive on the real axis. Direct substitution bounds $|\mathcal H|$ by $2^{20}$. All fifth partials on the smaller deviations are then bounded by $120\cdot2^{20}128^5$ by the analytic power series coefficient bound on circles of radius $1/128$ (integrate against the corresponding negative Fourier power in each variable). Multiplying by $9\cdot 4/S$ gives less than one. By homogeneity the unscaled fourth derivative is at most $-S^{-10}$.

Integrate over the signed cubes by first translating each small ball of integration back to the one at zero. The three signed sums are now centered differences in direction $e$ with step $\alpha/4$ in physical microscopic coordinates, first, half the second and first, respectively. Integrate the fourth derivative by the fundamental theorem, using the triangular weight of integral $(\alpha/4)^2$ for the second difference. The product thus gives a negative contribution of magnitude at least $2(\alpha/4)^4 S^{-10}$ before multiplying by the three small volumes and three physical ball volumes. The difference in (DB2), endpoint one minus zero, has **minus** the signed product. Hence the scalar difference coefficient at order three is at least
$$
 b_0=\frac{2^{-48}}{20 R^3}
     \left(\frac{4\pi}{3\cdot20^3}\frac{4\pi}{3\cdot32^3}\right)^3
              2(\alpha/4)^4 S^{-10}>0 .                             \tag{DB4}
$$
The usable anchor intensity bound follows from the first-layer prescription in Q, Part I, for three targets, uniformly over stopping stages. Disjoint balls allow the occupation expansion by summing their indicators. There is no point dipole approximation in this calculation. The normalized higher-order tail is bounded in absolute difference by $2 D^4/(1-D)$ by projection contraction. Take $b=b_0/2$ in (DB3). The final inequality holds since $U=\Theta_m(D^{-200m})$ and $200m/32>3$.

The expectation estimates (Q4)–(Q5) apply also to these two auxiliary laws with exactly the stated $U,h,l,\eta$ of Q. Indeed they use only a stopped stationary isotropic coefficient in $[1,1+D]$ with raw determination radius at most $U^2$ in microscopic units, which holds since $12S$ is fixed and the anchor and candidate parent neighborhoods are as in Q. In using the laws in a physical cube we use the **infinite** parent process, with the usual high probability agreement up to the specified stopping stage in any of the polynomial sized boxes below.

## 2. Changing a cube while retaining absolute continuity

Take an ordinary aligned untwisted reference test torus of odd side $P$ in conventional units, made of an odd number of blocks per side, and choose one block as center. No seam of this torus is needed in the following small cube. Choose an odd number of blocks for a concentric test of side $B$ with $U^3\le B<U^3+2A$. Take $P\ge4B$. We call the restriction to that test with periodic identification the small torus. When the larger torus is recentered cyclically we always keep this same small test. Work at fixed environmental data as in (DA2), and with original raw data generating the particle geometry.

Use a central reference cube of side $B-20U$. Select every potential parent whose reference center lies there. These centers use $\Phi_0$ at the parent, since the flattening fixes this value. Force visibility of every member of each original group meeting the selection. All other visibility decisions are unchanged. Thus all selected parents are kept, including the originally unassigned ones. Use independent extra anchors as in Section 1, assigning (DB2) only on triples wholly in the selection. Give all other selected parents independent uniform $z_i$ as there. Sample endpoints independently conditional on geometry, original keep flags after forcing, orientations, auxiliary grouping, and everything except the selected $+$ vectors. Use **identical** data outside those vectors at the two endpoints. At parameter $t\in[0,1]$ interpolate linearly between the endpoint $+$ vectors. Use the same ordinary packing outside the modification. The alteration from the original coupled material is supported within distance one of the central cube since all group diameters times $h$ are $<1/4$. In particular no decision changes the metric $Q$.

At each interpolation parameter the distribution of the new sample is dominated by the original law times
$$
                            K_U=\exp(U^{1006}).                       \tag{DB5}
$$
This bound is uniform in the fixed environment. To see it, there are at most $C(B/h)^3\le C' U^{1002}$ selected parents by separation and $h^{-1}\le U^{331}$. The conditional cost for a forced group is at most $2^{m+1}$. At either endpoint the selected vector law has density at most $(2\epsilon^{-3})^k$ relative to the original uniforms, $k$ the number selected. At an intermediate point condition on the endpoint with smaller coefficient. The other coefficient is at least $1/2$, costing at most a further $2^{3k}$. This proves (DB5) for fixed $m$ by conditioning and integration. The cost of the modification affects the eventual lower bound, not the probability estimates in the next steps.

At either **endpoint**, the bound (O3) still holds on every test used below with right side enlarged by $10^6$. For this claim use directly (J10)–(J12) as in O, rather than applying (DB5). At a selected interior $+$ coordinate, conditional on all other coordinates, the scalar density is bounded by $3/\epsilon$ by (DB2) on a subinterval of $[0,1]$. Elsewhere the bound one still applies. Conditional on the auxiliary group data this is true even for groups meeting a test face. In (J12) the almost-everywhere derivative estimate uses only absolute continuity and the same geometry. Each slice integral (J10) is multiplied by at most $3/\epsilon<10^6$. The kept cover and separation used there persist since the forced changes only add parents from the original separated set. This proves the bound at both endpoints, also for cut and recentered tests.

## 3. An excess of levels in the small test

Let $N_i^{B}(f)$ be the number of positive frequencies **strictly below** $f$ on the small torus at endpoint $i$. We claim, except with probability $o(1)$ in the auxiliary sampling, simultaneously for all $f\in J$,
$$
                          N_1^{B}(f)>N_0^{B}(f).                    \tag{DB6}
$$
On all the mesoscopic cubes of side $l=1/(M_c U^{32})$ at distance more than two from the boundary inside the central cube, (Q6) holds for each endpoint with $\sigma_0=c_i$, except on an event of probability $o(1)$. For verification, use the coupling of (Q11) in each unit cell, with the all-kept homogeneous stopped law of Section 1. All decisions affecting those mesoscopic cubes are made as in this law, since the entire necessary neighborhood of each group lies in the selection. Conditional draws on wholly selected triples can be shared with the auxiliary homogeneous law by using the same uniforms. The recentering and derivative bounds are unchanged, including the transport of every ball. The truncation error in a unit cell is bounded as in O, Section 2 by $e^{-2U^{2/5}}$. The parity concentration estimate there applies to stopped tiles at either endpoint with no bias lookup. The error and boundary fractions of (Q11) apply on each of these cubes. Sum the bounds over at most $(B/l)^3\le 8U^{126}$ cubes. Call the union of all remaining mesoscopic cubes $\mathcal B$. Its volume fraction is $O(U^{-2})$ since it is within $11U$ of the small torus faces, for large $U$. The actual scalar dielectric everywhere is between one and $1+D$.

Here are count details including the treatment of the transition region. At first omit the metric distortion $Q-I$. Put
$$
                   K=F U^{1/8},\qquad \tau=U^{-1/8}.
$$
For a transverse magnetic field $H$ on the small torus, with zero mean, take $H_{\le K}$ to be its low Fourier part in cycles per conventional unit, and set $p=C H_{\le K}$. Here $C$ in formulas involving curls is the differential operator of (1). Impose linear conditions ensuring
$$
                         \|1_{\mathcal B}p\|\le\tau\|p\|.
$$
On the space of such $p$ they cost at most
$$
         C (BK)^3 U^{-2} \tau^{-2}
                       \le C B^3 F^3 U^{-11/8}                     \tag{DB7}
$$
in codimension. Use the trace of the compression of $1_{\mathcal B}$ as in (CB1)–(CB4), with complex exponentials of constant modulus in a square box of labels containing the Fourier ball. Pull back the constraints by the linear map producing $p$. Also $\|\nabla p\|\le2\pi K\|p\|$. On the good mesoscopic cubes, use the gradient and curl trials of (21) for the individual cube means of $p$. Use zero corrections on $\mathcal B$. Denote the pasted gradient and curl by $g,s$ respectively. Cube Poincaré gives at most $2\pi Kl\|p\|$ error in replacing $p$ by its means. The two tests give, for the actual scalar $e$ at this endpoint,
$$
 \begin{split}
 \|\sqrt e(p+g)\|^2 &\le (c_i+C\tau^2)\|p\|^2,\qquad
 \|e^{-1/2}(p+s)\|^2 \le (c_i^{-1}+C\tau^2)\|p\|^2 ,\\
                 & C W'=s,\qquad \|W'\|\le C' l\|p\| .
 \end{split}                                                         \tag{DB8}
$$
In the first line use (Q6), adding the bad region in squared norm and then using $Kl+\eta=o(\tau^2)$. For the second, $s$ has zero cube means and $\|s\|\le 4\|p\|$, so use the transverse zero-mean inverse curl estimate in Q, Section 1. All corrections can be chosen linearly, by minimization on fixed closed subspaces in the indicated norms.

For an upper count use the entire magnetic subspace below $f$ in (2), imposing (DB7). Every vector satisfies $\|CH\|\le\sqrt{1+D} f\|H\|$, hence $\|H-H_{\le K}\|\le 2\tau\|H\|$. By orthogonality of curls to gradients,
$$
 \|p\|^2=\langle CH,p+g\rangle
       \le f\|H\|\sqrt{c_i+C\tau^2}\,\|p\| .
$$
Projection to $H_{\le K}$ is injective on this subspace, so by min–max the constrained dimension is at most the vacuum count at $f\sqrt{c_i}(1+C'\tau^2)$, enlarging the constant for strictness. For the lower count use the vacuum modes below $f\sqrt{c_i}(1-C''\tau^2)$, again imposing (DB7). These modes are already low and $p=CH$. Use $H+W'$ as a trial. Its mass norm differs from that of $H$ by $O(Fl)\|H\|$ and (DB8) bounds its numerator in (2). Taking $C''$ sufficiently large gives the desired strict inequality. In particular the trial map is injective. No loss of order $D$ from the norm of the electric corrector is allowed in this comparison.

The metric reinstated in (2) changes the rank frequencies by relative $O(\|Q-I\|_\infty)=O(U^{-400})$ by comparison of quotient masses and inverse weights. In the two arguments one may enlarge the constant multiplying $\tau^2$ to accommodate this, or apply them at slightly shifted frequencies in $[F/400,2F]$. Bounding the count of nonzero vacuum momenta by the balls enlarged and shrunk by $\sqrt3/B$, two polarizations each, therefore gives
$$
       \frac{N_i^{B}(f)}{B^3}
        =\frac{8\pi}3 f^3 c_i^{3/2}
                 + O\big(F^3(U^{-1/4}+U^{-11/8}+1/(B F))\big).       \tag{DB9}
$$
The constant zero momenta cost $O(B^{-3})$. This proves (DB6) by (DB3), including strict count conventions. This step uses a comparison of whole low magnetic subspaces. It does not approximate the full spectral counting function by inspecting a few individual eigenvalues.

## 4. Screening from the exterior at one target frequency

Fix now $f\in J$. We compare the **change** of counts on the two tori. Use $\mathcal V$ equal to the central cube enlarged by one in each direction. For $i=0,1$ let $G^i_P(f)$ and $G^i_B(f)$ be the unweighted inverses of the first-order pencils at the endpoints, with superscripts for the two laws. We need the following event, of probability $1-o(1)$ **uniformly in $P$ and the fixed $f$**, without simultaneous probability over $f$:
$$
 \begin{split}
 &\text{all four inverses exist},\quad \|G^i_B(f)\|\le B^{10000},\\
 &\|1_{\mathcal V}(G^0_B(f)-G^0_P(f))1_{\mathcal V}\|
                                              \le e^{-U^{1/3}} .
 \end{split}                                                         \tag{DB10}
$$
Compressions use the same coordinates on $\mathcal V$. The power bound for $B$ follows from the end of Section 2 and (O3). For the last line descend through intermediate restrictions. Here is a verification that the exterior volume need not be restricted from above.

Take consecutive sizes $b=B$, then $2B+A,\,2(2B+A)+A,\ldots$ until the next size reaches or passes $P$, taking $P$ as the last size. All are odd multiples of $A$. Center the restrictions on the same block, using the cyclic coordinates of the large torus. Each size $b$ is followed by $b'$ satisfying $b<b'\le 3b$ when there is a next one. Require at both endpoints in all these tests
$$
                       \|G^i_b(f)\|\le b^{10000}.
$$
The sum of the failure probabilities is $o(1)$ since the individual bound is $2\cdot10^6 U^{4000}b^{12-10000}$ by Section 2. Here $B\ge U^3$, and only the last ratio could be close to one.

For each size $b<P$ use a Lipschitz cutoff equal to one through maximum radius $b/2-4U$ and zero by radius $b/2-4U+1$ if $b=B$. If $b>B$ use the same convention with starting radius $.4b$. Denote the region of change by $S$. For each block meeting $S$, take a test centered there of block radius
$$
          r=\lfloor U/A\rfloor\quad(b=B),\qquad
          r=\lfloor b/(32A)\rfloor\quad(b>B).
$$
Such tests lie outside $\mathcal V$, inside the smaller of the two tori and unchanged from the **original** sample, including any internal seams. For $b>B$ use $b\ge2B$. At $b=B$ the two margins are at least $3U$ and $5U$ for large $U$ since $A\le U^{.56}$. All relevant tests are legitimate restrictions of the original larger torus. In particular their failure costs need not be multiplied by (DB5).

Require on each test the energy norm of the center-to-outer-layer resolvent to be at most $\exp(-d A r/2^{35})$. By (I10) or (CA10) and Markov with square root power, including weight conversion, the failure per test at this fixed $f$ is at most $4\exp(-d A r/2^{34})$. There are at most $(3b)^3$ tests per size. The failure sum is $o(1)$ since $dU=2^{-26}U^{97/200}$, and at subsequent sizes the exponent grows at least as a fixed multiple of $db$. In this application $r$ is above the starting radius, also in (I10).

For any source supported on $\mathcal V$, the endpoint zero field on either torus solves a homogeneous equation in these tests. Thus (15), summation over the blocks meeting $S$ and conversion of norms give
$$
             \|1_S G_b^0(f)1_{\mathcal V}\|
                   \le 4(3b)^3 b^{10000} e^{-d A r/2^{35}} .
$$
Insert the indicated cutoff in the resolvent comparison between $b$ and $b'$. It is one on $\mathcal V$ and its commutator has norm at most one. By self-adjointness the difference of the two compressions is bounded by the last display times $(b')^{10000}$. Summing gives (DB10), since $97/200>1/3$ and the powers of $b$ are absorbed by the exponential. No assumption that the original law is typical **inside** the modified cube is used.

## 5. A relative count that is stable under this comparison

We now prove deterministically on (DB10) that for the interpolated materials the two count changes **agree exactly**,
$$
                  N_1^P(f)-N_0^P(f)=N_1^B(f)-N_0^B(f).             \tag{DB11}
$$
We give details to deal with the static kernel, indefinite signs and possible tangent or multiple crossings. After the weight path is constructed, [an alternative proof using finite matrices](inertia.md) gives the same comparison (DB11). Moving the individual ordered frequencies by an error of order $e^{-U^{1/3}}$ would not by itself prove (DB11) uniformly in the exterior.

In both tori pull back the linear motion on $0\le t\le1$ by the identical map $x\mapsto x+t X(x)$ of J, Section 3, acting only inside $\mathcal V$. Use the initial $+$ centers, with direction vectors the actual differences of the parameter vectors after rotation, of length at most $\sqrt3\epsilon$. All motions are on disjoint supports with $Q=I$ near the balls and within the unchanged array of parents. They can cross internal unit faces in this **ordinary** region since the true physical arrangement is used there before restriction. The map is invertible by the derivative bound, transports the balls exactly, and the curl and weight formulas of (28) hold. Thus the new pencil is
$$
                 D_{\rm op}-u(W_0+\Delta_t)
$$
at frequency $u$ in either initial coordinate system, where $\Delta_0=0$, $\Delta_t$ is supported on $\mathcal V$, the same multiplication there in both problems, and $\|\Delta_t\|\le .01$. This follows for example from $20\sqrt3\epsilon$ for the metric change as in J, Section 5, multiplied by at most two. The path is norm continuously differentiable in the weights. The pulled-back weights remain $\ge I/3$ and have bounded inverses. Unweighted pencil inverse norms in these coordinates cost at most four times those before pullback by the covector norm comparison in (I9).

For $u$ near $f$ where the initial inverses exist let $R_j(u)=1_{\mathcal V}G^0_j(u)1_{\mathcal V}$ for $j=B,P$. On the two copies of the common local field space consider the bounded self-adjoint operator
$$
     H(R,t,u)=
      \begin{pmatrix}
                  -R & I\\
                   I & -u\Delta_t
      \end{pmatrix}.                                                \tag{DB12}
$$
At $R=R_j(u)$ its kernel vectors $(x,y)$ satisfy $y=R x$, $x=u\Delta_t y$. They correspond exactly to the global level at $u$ for parameter $t$ by $\Psi=G_j^0(u)1_{\mathcal V} x$, $y=\Psi|_{\mathcal V}$, using extension by zero in the input. Multiplicities agree. The derivative of (DB12) with respect to $u$ on such a vector is strictly negative:
$$
        -\langle x,R_j'(u)x\rangle-\langle y,\Delta_t y\rangle
                   =-\|\Psi\|_{W_0+\Delta_t}^2.                    \tag{DB13}
$$
Use ordinary inverse differentiation in the first term.

Zero is either absent or an isolated eigenvalue of finite multiplicity for (DB12), also for $R=(1-v)R_B(f)+v R_P(f)$, $0\le v\le1$, at $u=f$. Indeed $R_j(u)$ is a finite-rank operator plus one of norm at most $4/u$ by splitting the initial spectral resolution at $[u/2,2u]$ and using $W_0\ge I/2$. Convex combinations preserve this property. With just the norm-bounded part in (DB12) the operator is invertible by elimination and $4\|\Delta_t\|<1$. Adding a finite-rank term gives finite kernel and closed range (reduce identity plus finite rank to its finite range and a complement). Self-adjointness now gives the claim.

At $t=0$ (DB12) is invertible for every $v$. At $t=1$, the inverse of $I-f\Delta_1 R_B(f)$ is
$$
       I+ f\Delta_1\,1_{\mathcal V}
        (D_{\rm op}-f(W_0+\Delta_1))^{-1}_B 1_{\mathcal V},
$$
by the resolvent identity. Its norm is at most $1+4F B^{10000}$ by (DB10) and transport. The change of $f\Delta_1 R$ for the convex combination is at most $F e^{-U^{1/3}}$, smaller than the reciprocal of that inverse bound. Thus the entire $t=1$ edge is invertible, by a geometric series and elimination.

For clarity we verify the elementary counting argument on the parameter rectangle $(v,t)$. For a continuous self-adjoint family as here, each point has a neighborhood and $\beta>0$ such that the spectral projection on $[-\beta,\beta]$ is finite rank with endpoints in the resolvent, and has constant rank there. This follows by a small enclosing contour and continuity in norm. Along a path in this neighborhood use the change of
$$
                     \operatorname{rank}1_{(-\beta,0)}(H)
$$
as signed count. Subdivide longer paths into finitely many such pieces and add. This is independent of the choices, since on a common piece the rank between any two admissible negative endpoints is constant, by the same contour argument. Subdivide the compact rectangle into a fine grid so each small rectangle lies in such a neighborhood. On each small boundary the signed count is zero by telescoping, hence on the whole boundary it is zero by cancellation. The invertible edges contribute zero.

Finally on each edge $v=0,1$ the signed count as $t$ runs from zero to one is the physical difference of counts below $f$. To check locally take any $(t_*,f)$ on that edge, allowing $u$ also in a small interval around $f$ with the initial inverse well defined. If there is a kernel, use a small spectral cluster of (DB12) and continue an orthonormal basis by projection and finite orthonormalization. By (DB13) each passage through zero as $u$ increases for fixed $t$ is from positive to negative with full multiplicity. Indeed on the zero eigenspace the linear part is strictly negative and terms from differentiating the basis cancel there, or use the tested limit argument of (10). Take a lower endpoint $f-\eta$ with no kernel throughout a sufficiently small $t$ neighborhood, so the small-cluster endpoints $\pm\beta$ remain clear over this short frequency strip. Then the rank in $(-\beta,0)$ at $u=f$ minus that at $f-\eta$ counts exactly the physical levels in $[f-\eta,f)$, since zeros at $f$ do not yet contribute. There are only finitely many positive levels up to this frequency, with continuous ranks by relative comparison of the transported weights. Both the rank and the physical count at $f-\eta$ are locally constant in $t$. This proves the claimed identity locally, also trivially at invertible points, hence along both edges by addition. The rectangle argument proves (DB11).

## 6. Integrating the displacement path

By (DB6) and (DB10)–(DB11) for each fixed $f\in J$ the auxiliary experiment satisfies
$$
         \mathbb E_{\rm aux}|N_1^P(f)-N_0^P(f)|\ge 1/2 .             \tag{DB14}
$$
There is no multiplication of a failure probability by a count of order $P^3$: the absolute value allows us just to keep successes. The assertion does not require one success event for an uncountable set of targets.

Let $I$ be an open subinterval of $J^\circ$. Integrating in $f$ and using the triangle inequality rank by rank gives
$$
 \frac{|I|}{2}\le
     \mathbb E_{\rm aux}\int_0^1
            \sum_{f_j(t)\in I} |f_j'(t)|\,dt .
$$
Indeed the integral of the absolute difference of the two threshold indicators at a rank is the change in its clipped value in absolute value, bounded by the integrated absolute derivative while in $I$. The transported weights give local Lipschitz continuity of all the relevant ordered ranks, with a finite cutoff by (9). At a.e. $t$ the sum of speeds is bounded by
$$
               100 F\operatorname{tr}
               \big(1_{\mathcal V}1_I(T_t)1_{\mathcal V}\big)
$$
in the energy norm. Test the eigenvalue derivatives as in J, Section 6 against a basis at each cluster. Each velocity is bounded by $f_j$ times the absolute response form of the weight derivative, bounded in relative norm by 100 and supported in $\mathcal V$. For this last bound differentiate the determinant and two inverses of the relative metric with $\|DX\|\le2\sqrt3\epsilon$. The trace is unchanged on returning to the actual fields since the map preserves $\mathcal V$. Thus (DB5) gives for the **original** law
$$
        \mathbb E\operatorname{tr}
                (1_{\mathcal V}1_I(T_P)1_{\mathcal V})
                     \ge |I|/(200 F K_U).                          \tag{DB15}
$$
The same estimates hold with the uniform environmental conditioning or after its removal.

Use many such small cubes inside the larger torus. For example partition each axis starting at the lower face in disjoint segments of the prescribed odd block length, omitting any remainder. At least $(P/(2B))^3$ disjoint cubes fit. Each proof of (DB15) uses the **original** law for its conclusion, so no simultaneous imposition of rare data is needed. Adding traces and dividing by $P^3$ gives at least $|I|/(1600 B^3 F K_U)\ge e^{-U^{1010}}|I|$. As usual this domination passes to Borel sets by regularity of the measures, or by increasing continuous tests on open sets and outer regularity. The constants are uniform for all sufficiently large aligned tori.

For the passage to physical space use the continuous-filter comparison of [C, count proof, Section 5](core-count.md), also for the other phase maps. The original anchored map (28) is uniformly sublinear after subtracting identity, by the same finite-layer and tail argument as for (M7). For a nonnegative compactly supported continuous filter the integral on each torus dominates $e^{-U^{1010}}$ times the Lebesgue integral by the finite-volume lower bound. Take the limit and use regularity again. This proves (DB1).

**Numerical.** The [tests](../code/implant.py) and [output](../data/implant.log) check the derivative and sign estimates, conservation of relative count under the local comparison, the dual test and scale inequalities. They also illustrate how small the constant of the third-order displacement effect used in this proof can be. No inference of its magnitude for unconstrained independent displacements is made.
