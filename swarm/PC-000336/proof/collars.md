# Almost exponential dynamics and bounds on how rare the levels are

**Theorem O (proved).** Use the identical-sphere packings of [J](pairs.md) or [N](nonperiodic.md) with *all parameters unchanged*. Use $T$ in (1) in physical space, $U=\rho^{-200}\ge 2^{10000}$, $d=2^{-26}U^{-103/200}$, and the same localized window $J^\circ$ as there. For a Borel frequency set $I$ let
$$
  \nu(I)=\mathbb E\operatorname{tr}P_0\,1_I(T)P_0,\qquad
  Z_{xy}=\sup_{|g|\le1}\|P_y g(T)1_{J^\circ}(T)P_x\| ,
$$
using conventional unit cubes and energy norms. By stationarity $\nu$ is the mean count measure per unit volume. Then
$$
 \begin{split}
 \mathbb E\sum_{y\in\mathbb Z^3}
  \exp\left(\frac{d |x-y|_\infty}{2^{24}\log(2+d |x-y|_\infty)}\right) Z_{xy}^2
       &\le \exp(-U^{1/4}),                                      \tag{O1}\\
 \exp[-U^{1000}\Delta^{-3}(1+\log(1/\Delta))]
       \ \le\ \nu(I)&\le \nu(J^\circ)\le \exp(-U^{1/3}) .          \tag{O2}
 \end{split}
$$
In (O2) take any open interval $I\subset J^\circ$ of **radius** $\Delta>0$, including $I=J^\circ$. The upper bound is for the mass of the interval. No claim of a density bounded below pointwise is made for this model. The very small counts have experimental implications. Even a positive spectral projection in every such interval gives no guarantee of seeing a single level in a sample of practical size. For instance the direct torus test of radius $\lceil U^2\rceil$ in reference units has **no** levels in $J$ with probability at least $1-\exp(-U^{2/5})$, as proved below.

Equation (O1) implies (7) with **every** polynomial moment. It does not improve the stated asymptotic length for each eigenmode. In particular the small total on the right of (O1) depends on the very small spectral weight, and is not a bound after dividing by the energy of a prepared filtered pulse. [Theorem Y](packet.md) compares to the other medium without such a renormalization. We give the details of a second route to the time estimate, based on weak powers of the **norm** of a finite-box resolvent. It uses neither rank-one randomness nor monotonicity of the eigenvalues. Numerical tests are in [collars.py](../code/collars.py) with [output](../data/collars.log).

## 1. Local tests with internal cuts

Work first in the reference coordinates of [Q](power-packing.md). Condition throughout on the environmental function $\Phi_0$ and, in N, on the three strings of labels. All subsequent bounds are uniform in this conditioning. Small boxes may themselves be cut from tori across their seams. We describe explicitly which rearrangements this allows.

Index the cells of a testing torus by three copies of the cyclic indices $\{-r,\ldots,r\}$, $r$ a positive integer. A test uses the actual coefficients, including $Q$ in (1), copied **one conventional unit cell at a time**, from the infinite sample. The original indices are
$$
             (\iota_1(i),\iota_2(j),\iota_3(k)).
$$
Each $\iota_l$ is an injection into $\mathbb Z$ with distances between its images at least the cyclic distances of the indices. The tests are untwisted. Ordinary restrictions are included. A subbox of smaller radius centered anywhere on this torus uses another such map, even if it crosses a seam. Indeed on an arc of fewer than $2r+1$ consecutive cyclic sites, the distance on closing the arc to its own circle can only be smaller than or equal to the old cyclic distance. Translation and composition preserve the required form. This device is only for tests. No material is rearranged in the infinite-space conclusion.

For $f\in J$, denote the resolvent by $\mathcal R_r=(T_r-f)^{-1}$ and set
$$
 X_r=\|P_0\mathcal R_r S_r\|,\quad
 D_r=U^{4000}r^{12},\quad
 \Pr(\|\mathcal R_r\|>t)\le\min(1,D_r/t),\qquad
 \mathbb E\|\mathcal R_r\|^{1/2}\le 2\sqrt{D_r}.                    \tag{O3}
$$
Here $P_0,S_r$ in the test refer to its center and outer layer. Integrate the first bound to obtain the second. We verify the first even with the indicated cuts, using (J12). Declare an interior parent to be at distance greater than $h/2$ from **every face of its own unit cell**. These parents remain separated by $.99h$ including across all identifications, and none of their movements changes another piece of an input cell. A potential parent occurs as an interior parent at most once. All other ball portions lie within distance $h$ of unit faces. The transverse strip estimate used for (J4) holds with its identical constant. Use the one-dimensional estimate in [R, Section 3](radii.md) on each interval of length one, sum in the three axes, and apply Cauchy–Schwarz to the sum of products of norms on these intervals. This costs at most $12h(1+40F)\le500hF$ in squared norm. Every unit cell is a union of $32h$ tiles by (Q9), so the cover proof of (T8) still uses a full interior pair in each such tile. The movements, projection, interaction with all periodic images, and one-coordinate variation bounds (J3)–(J11) thus apply unchanged. Conditional on everything preceding the interior $+$ displacements and on all other displacements, the tested coordinates are independent uniforms, since their entire pairs are present within their cells. Their number is at most $27Mr^3$, by the same volume bound as in J. No assumptions on the material across the new seams are needed.

This proves (J12) in the new tests. Use an interval of radius $1/t<d$, and the trivial bound otherwise. Indeed
$2\cdot10^{60}M^2(F/d)^{10}\le U^{4000}$ by (Q9)–(Q10), and $d\ge U^{-1}$. The same concentration estimate holds conditionally for either of two ordinarily restricted, well-separated boxes given the other's levels. For this, first fix the geometry through the visibility and orientations and all but the interior $+$ jitters in the selected box. The other box does not use these jitters.

## 2. Strong start and upper count

For every test in Section 1 with $r\le U^2$ we have
$$
 \Pr\{\text{the exclusion of }J_{2d}\text{ fails}\}
                    \le e^{-U^{2/5}}.                              \tag{O4}
$$
We supply details because a variance estimate alone would lose much of the time bound. Recenter **each** original unit cell at its own preimage center and use the coupling of Q, Section 3 in this cell. The local estimates (Q11) and the bias lookup are unchanged. Tiles used for the two tests are within this cell, as are the aligned mesoscopic cubes and voxels. Neighboring original inputs outside the cell remain available when generating its restriction. In the rearranged pattern the comparison is still a cyclic word in each axis, because the choices use $\iota_l$ separately. Thus it has the uniform clearance proved in N, or is just the periodic comparison in J. Neither (Q6)–(Q8) nor the trials pasted inside the tiles involve continuity across unit faces.

The cost of truncating at the stage of (Q9) in any one such test cell is at most
$$
   2^{18}(60U^{334}+3)^3\,8\sqrt U\,\exp(-2^{-16}\sqrt U)
                 \le e^{-2 U^{2/5}}
$$
by (P2), using the larger enlargement already allowed in Q. Within a single mesoscopic cube, color the $s_0^3$ homogeneous tiles by the parities of their indices. The $s_0^3/8$ tiles of a given color use disjoint raw inputs in the stopped law since $b_1>2H$ in Q. In any one entry of a test matrix the variables are real and bounded by two in absolute value. For the mean of $n$ such independent variables, deviation by $a\le1$ from its expectation costs at most $2e^{-na^2/128}$. In fact for a centered summand $|Y|\le4$ use $e^{tY}\le 1+tY+(tY)^2 e^{4|t|}/2$, so $\mathbb E e^{tY}\le e^{16t^2}$ for $|t|\le1/8$. Apply the exponential Markov inequality with $t=\pm a/32$. Set $a=\eta/3$, $\eta=U^{-12}$, $s_0=U^{256}$. Sum over 18 entries, eight colors and at most $27U^{126}$ mesoscopic cubes. The exponent per test is at least $U^{744}/10^4$. Even including the truncation costs per cell over at most $27U^6$ cells the result is bounded by $e^{-U^{2/5}}$, since $U^{1/10}\ge2^{1000}$. Consequently (Q6) holds with at most this failure probability. Apply (Q7) and the $Q-I$ perturbation in Section 4 of [L](localization.md) to get (O4).

On the event of exclusion, the conjugated resolvent estimate used for (13) gives, simultaneously for all $f\in J$,
$$
                 X_r\le e^{-d r/2}
       \quad\text{if } dr/2\ge d+\log(1/d).                        \tag{O5}
$$
For $r=U^2$ this holds. In a larger torus containing the test, on this event each normalized eigenfield with frequency in $J$ has central norm at most $e^{-dr/2}$ times its shell norm by (15). The trace estimate (18) therefore gives the following bound in a fixed reference cell after expectation:
$$
 C_F\big[e^{-U^{2/5}}+(3U^2)^3 e^{-dU^2}\big]\le e^{-2U^{1/3}} .
$$
Here $C_F\le U^4$ by $F\le U$ and $U\ge 2^{10000}$. Test finite orthonormal families and continuous filters from below in the infinite-volume limit as in Section 5 of L. The same bound holds for the trace localized in the cell for $J^\circ$. A physical unit cube maps under the flattened $\Phi$ inside the union of at most 125 reference cells, chosen about its center image under **$\Phi_0$**, which is fixed in the conditioning. Indeed $\|D\Phi_0-I\|\le12U^{-400}$ and $\|\Phi-\Phi_0\|_\infty\le 12h U^{-400}$. The trace is additive over spatially disjoint pieces, by summing squared norms of restricted basis fields. Energy unitarity proves the upper bound of (O2).

## 3. Local determination with a rapidly decreasing error

Use the increasing integer radii
$$
 r_0=\lceil10^{12}(\log U)/d\rceil,\qquad
 r_j=2r_{j-1}+\lceil G_j\rceil,\qquad
 G_j=r_{j-1}/(j+1)^2,\quad j\ge1.                                 \tag{O6}
$$
Then $r_0\le U$ by the formula for $d$, $2^j r_0\le r_j\le 2^{j+1}r_0$, $r_j\le 3r_{j-1}$, $G_j\ge r_0/5$. For the second upper bound divide by the doubled radius and bound the product by the exponential of $\tfrac12\sum_{j\ge1}((j+1)^{-2}+1/r_{j-1})<.6$. The lower bound on $G_j$ uses the minimum of $2^{j-1}/(j+1)^2$ at $j=2$.

Inside any radius-$r_j$ torus consider two radius-$r_{j-1}$ subboxes centered at torus index distance $r_j$. Their unit-cell lists lifted to original reference space have mutual distance at least $G_j-1$, by Section 1. Their preimages under $\Phi_0$ thus have separation $>.9 G_j$ in physical space. Let $T'=G_j/h$. We will only use $T'\ge 2^{400}$. We claim there are independent success tests for the two subboxes and, on success in a box, its **entire** coefficient is determined by the raw Poisson data restricted to within physical distance $G_j/5$ of that box's preimage. Failure in either costs probability at most $e^{-(T')^{5/4}/2}$. All assertions of independence here are after the environmental conditioning. Small differences of the maps $\Phi,\Phi_0$ are covered by the enlargement for determining the local parent geometry.

To prove the claim, work in microscopic units. Include a neighborhood of $10R$ of the preimage for all anchor, nearest-center, flattening and group decisions as in (P8), where $R=4mS$ in P satisfies $R<U$. Include every microscopic integer unit cube meeting this neighborhood. At most $(100 T')^6$ such cubes are needed. Indeed per reference cell one needs at most $(20/h)^3$, since $Rh\ll1$ and the distortion is bounded. The number of reference cells is at most $(3r_{j-1})^3$, and $(j+1)^2\le T'$ by (O6) and $(j+1)^4\le 10^3\,2^{j-1}$. This counting does not require all the lifted cells to be close together.

Choose $n$ maximal with $2^{6n}\le T'/4096$. On each microscopic unit cube perform the proposal test of (P2) at stage $n$. Call the cube deficient if one of its grid points fails to get an isolated proposal of the specified kind in all the layers of that stage. By (P2) the probability is bounded by
$$
       2^{18}4^3 2^{3n} e^{-2^{3n-16}}
                       \le e^{-\sqrt{T'}/2^{26}} .
$$
Here $\sqrt{T'}/512<2^{3n}\le\sqrt{T'}$. The **proposal test**, unlike the determination of accepted centers, uses only stage-$n$ data within $1+2z_n$ of the cube. Hence cubes with indices of one residue triple modulo four have independent tests. All additions **after** stage $n$ are in deficient cubes, since the earlier accepted centers already cover the others to strictly less than $r_{n+1}$ in the notation of P. This implication does not assume independence of previously accepted centers.

Link deficient cube indices at maximum distance at most three. Require no simple path of $m'=\lfloor T'/128\rfloor$ links starting in the required list. A prescribed path of distinct vertices has at least $(m'+1)/64$ vertices in one residue class, so failure costs at most
$$
        (100 T')^6\,343^{m'}\exp[-(m'+1)\sqrt{T'}/2^{32}]
                   \le e^{-(T')^{5/4}} .
$$
The last comparison uses $(T')^{1/4}\ge2^{100}$. This path test is local. On success the needed deficient components are wholly within maximum distance $3m'+2$ of the list. To compute the parent decisions there up to stage $n$ costs an extra radius at most $5\cdot2^{6n}\le T'/800$. Future decisions in each component need only these past accepted centers within distance two, earlier additions in the component itself, and same-layer proposals out to distance one for isolation. Indeed every possible blocker from a later stage than $n$ would be in a linked cube. This determines the restrictions measurably by the countable layer construction. Including all the preceding margins, even after converting maximum to Euclidean distance, stays within $T'/5$ in microscopic units. The anchor and displacement uniforms are attached to the raw data as before. This proves the claim by disjointness. In particular a restricted resolvent statistic multiplied by the indicator of success, and given value zero on failure, is independent of the corresponding truncated statistic of the other subbox.

## 4. A two-ended resolvent estimate

For fixed $f\in J$, put
$$
   H_j=4+2j,\qquad
   Y_j=\sup \left(\mathbb E X_{r_j}^{1/H_j}\right)^{H_j}
$$
with the supremum over tests of Section 1 (uniform in the conditioning). We prove
$$
                      Y_j\le\exp(-d r_j/8).                        \tag{O7}
$$
The loss of two in the **reciprocal** fractional power per doubling is the source of the logarithm in (O1).

At the first scale, by (O3)–(O5) and Cauchy–Schwarz,
$$
 Y_0\le 8\big(e^{-dr_0/2}+4D_{r_0}e^{-2U^{2/5}}\big)
       \le e^{-.4dr_0}.
$$
For the induction work in a torus of radius $r_j$. For a cell $y$ of its shell take the two smaller tests of radius $r_{j-1}$ centered at zero and $y$, with respective statistics $X',X''$. We have almost surely
$$
       \|P_0\mathcal R_{r_j}P_y\|\le X' X''\|\mathcal R_{r_j}\| .     \tag{O8}
$$
In fact apply (15) to the full resolvent with sources in the cell at $y$, in the first small box. This leaves the norm of the full resolvent between that first small shell and $y$. By self-adjointness apply (15) a second time in the other small box, to sources on the first small shell. The shell is disjoint from the other small box. Multipliers, norms and weights agree through all internal seams because the test material was restricted from the torus. Existence of these inverses at any fixed tested $f$ is from (O3).

Write $s=1/H_j$. On joint success use Hölder on the full resolvent norm with exponent $1/2$ in the unpowered variables and on the product of subbox norms with exponent $1/(H_j-2)=1/H_{j-1}$. Explicitly the conjugate exponents on the $s$ powers are $H_j/2$ and $H_j/(H_j-2)$. The two success-restricted factors in the latter product are independent by Section 3. Their expectations are bounded by their unrestricted expectations. On failure use just $\|\mathcal R_{r_j}\|$ and the same Hölder exponents with the failure indicator. Sum the $s$ powers over at most $(3r_j)^3$ choices of $y$, using subadditivity. This proves
$$
 \begin{split}
 Y_j&\le B_j\max\big(Y_{j-1}^2,
                  e^{-(H_j-2)(T')^{5/4}/2}\big),\\
 B_j&=\big(2(3r_j)^3\big)^{H_j}\,4D_{r_j}.
 \end{split}                                                        \tag{O9}
$$
There is no assumption of independence between an inner and the full resolvent.

For clarity, $\log B_j\le 10^4(1+j)^2\log U$ by (O6), so
$\sum_{j\ge1}2^{-j}\log B_j\le 11\cdot10^4\log U<.01 d r_0$ by the differentiated geometric series. Also $(T')^{5/4}\ge d r_0 2^j$ by $T'\ge U^{324}2^{j-1}r_0/(j+1)^2$ and $(j+1)^{5/2}2^{-j/4}<10^4$, the latter by maximizing the continuous function. Induction gives
$-\log Y_j\ge 2^j(.4d r_0-\sum_{l=1}^j 2^{-l}\log B_l)$,
also if some expectation vanishes. This gives (O7).

## 5. From a fixed frequency to all times

Set $u_j=d r_j/(1024H_j)$, so $u_j>5000\log U+30\log r_j$ by (O6) and $2^j/(4+2j)\ge (j+1)/16$. In two ordinarily restricted boxes of radius $r_j$ and separation of centers at least $3r_j$, call a box regular at $f$ if the inverse exists with $X_{r_j}\le e^{-4u_j}$. The probability that **any common** $f\in J$ is irregular for both is at most $e^{-2u_j}$.

Indeed put $\tau=e^{-4u_j}<d/4$. A simultaneous distance below $\tau$ from the spectra costs at most
$10^6 F^3 r_j^3\cdot 4D_{r_j}\tau\le e^{-3u_j}$
by (9), (J12) and the conditioning after (O3). Otherwise an irregular box has distance at least $\tau$ from the spectrum at the indicated frequency. At a mesh point within $\tau^3/4$ it has $X_{r_j}\ge\tau/2$ by the resolvent identity, since both inverse norms there are bounded by $2/\tau$ and at the first point by $1/\tau$. A mesh in $J$ of at most $2+4U e^{12u_j}$ points suffices. At each point (O7) and Markov give probability at most $2 e^{4u_j/H_j-128u_j}$. Summing over the mesh and both boxes plus the simultaneous-distance event proves the assertion.

As in (19) of L use larger tori containing both boxes and the uniform local trace estimate. For center distance $r\in[3r_j,3r_{j+1})$, the infinite reference-coordinate expectation of the squared supremum is then at most
$$
 e^{-2u_j}+4 C_F^2 (3r_j)^3 e^{-8u_j}\le e^{-u_j}.
$$
The cutoff, Borel supremum and strong resolvent passage are exactly as in Section 5 of L. For physical distance $t=|x-y|_\infty\ge10r_0$, every pair of the two reference covers in Section 2 can be taken with $r\ge .4t$, $r\le 2t$ (use the Lipschitz bound on displacement and bounded cell enlargements). Thus $t<30 r_j$, $H_j\le 4+3\log(2+dt)$ by $d r_0>1$. With
$$
                      b(t)=\frac{dt}{2^{24}\log(2+dt)}
$$
we have $u_j\ge 16 b(t)$. The at most $125^4$ factor even with the triangle inequality and squaring is absorbed by the slack in $u_j$, giving $\mathbb E Z_{xy}^2\le e^{-8b(t)}$.

At **all** distances, $\mathbb E Z_{xy}^2\le e^{-U^{1/3}}$ by the upper trace bound of (O2), because every filter is a contraction on the spectral subspace. Combine by geometric mean at the large distances. At $t<10r_0$, $b(t)\le 10 d r_0\le U^{1/3}/20$ so the resulting bound $\mathbb E Z_{xy}^2\le e^{-U^{1/3}/2-4b(t)}$ holds there as well. Finally
$\sum_y e^{-3b(t)}\le U^{10}$.
For instance group by $n\le\sqrt{dt}<n+1$, $n\ge0$. Each group has at most $27(n+1)^6 d^{-3}$ points and for $n\ge1$ the bound $\log(2+dt)\le2\sqrt{dt}$ gives a factor at most $e^{-n/2^{25}}$. The sum costs less than $2^{220}d^{-3}$ by integration of $(x+2)^6 e^{-x/2^{25}}$. This proves (O1).

## 6. A quantitative occupied patch

We finish (O2) by a construction directly in physical space. Write $f_*$ for the middle of $I$, and set
$$
       L=\lceil 10^4/\Delta\rceil,\qquad
       \tau=\Delta U^{-8},\qquad a=1.02h .
$$
Consider the perfect cubic array of **pairs** of J on pitch $a$ with $O_i=I$, both jitter marks at the center of their cubes and all pairs present. There is a Bloch eigenfield at $f_*$ by the argument of Section 2 of J. More explicitly the bottom frequency with the two zero modes retained is continuous along the segment from zero to a reciprocal face by the rotation comparison of [the packing proof](packing.md). It starts at zero and reaches at least $1/(2a\sqrt{1+D})>F$. Choose any nonzero joint eigenfield at a crossing.

Prescribe the following event on a cube of side $L$.

* In the first proposal layer, use one point within $\tau h$ of each target parent of this perfect array through the cube enlarged by $4h$ in each direction, and no others in the cube enlarged by $8h$. The targets have separation $1.02h$, so these points are isolated and accepted. No later layer can add a parent inside the cube plus a margin of $h$ since the covering distance there is at most $(1.02\sqrt3/2+\tau)h<1.5h$.
* Make all the prescribed parents visible. Require each first orientation column to be within $\tau$ of $e_1$ in Euclidean norm. For each of the six scalar displacements at a parent require distance at most $\tau/2$ from $1/2$. Only the first column matters for the oriented separation at the centers of the mark cubes.

The number of targets and also the enlarged volume in microscopic units are at most
$K=(3L/h)^3\le U^{994}\Delta^{-3}$. The first-layer probability is at least $e^{-K}(\tau^3/4)^K$ by disjointness and the intensity $1/10$ in microscopic units. Given the geometry and environment, enforcing visible bits costs at worst a factor $4^{-K}$, by the product marginals for a proper subset of a group and the lower bound $2^{-m-1}$ for a full group. The first-column cap has probability $\tau^2/4$ by its area, and the scalar displacement requirements have probability $\tau^6$ together per parent. These extra marks are independent. This gives total probability at least
$$
                 \exp[-U^{998}\Delta^{-3}(1+\log(1/\Delta))] .
$$

On this event actual centers differ from perfect ones by at most $2\tau h$. In the interior of the patch the actual dielectric is the exact transported perfect array by a diffeomorphism with derivative within $300\tau$ of identity. To construct it translate each ball on its radius $.05h$ and cut the translation off to zero by $.06h$ using the cubic of (28). These supports are disjoint since perfect pair separation is $.125h$, and inversion follows by contraction. Use this construction for all prescribed balls, irrespective of the material outside the patch. On the smaller interior the lift to perfect coordinates changes the metric in (1) by at most $10^4\tau$ by the determinant formula (T6). The construction is local on the support used next.

Multiply the perfect field by the product of $\cos(2\pi x_i/L)$ on the concentric cube of side $L/2$, zero outside, using centered coordinates. Its gradient costs at most $11/L$ and the multiplier on the concentric side-$L/4$ cube is at least $2^{-3/2}$. The latter cube contains at least $(L/(8a))^3$ whole cells and the support meets at most $(L/a)^3$. By periodicity of energy density and the commutator bound of L, the residual at $f_*$ after normalization in the perfect material costs at most
$$
            \frac{11}{2\pi L}\sqrt{8\cdot8^3}<\Delta/50.
$$
For the pulled-back metric the two norms change by factors between $1/2$ and two, and the pencil acquires an additional relative weight term bounded by $10^4 f_*\tau$ in the perfect weighted norm. The resulting relative operator residual is less than $\Delta/2$, using $f_*\le U$. Push the field to physical space by the energy unitary of (28). It is supported entirely inside the original cube of side $L$ and has the same residual bound there. This avoids estimating any field on a moving dielectric boundary by pointwise continuity.

By the spectral theorem the squared norm of the projection to $I$ on this normalized input is at least $3/4$. The trace localized in the large cube is at least that much on the specified event. Its expectation equals $L^3\nu(I)$ by stationarity and integer $L$. Dividing the event bound by $L^3$ and absorbing the constant gives the lower bound of (O2). In particular the two sides of (O2) concern the same physical operator. The approximation of the medium by its comparison dielectric would give zero in this window.

