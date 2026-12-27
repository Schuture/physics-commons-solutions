# Populated localization in a mixing packing of identical spheres

**Theorem C (proved).** This is a different design from [J](pairs.md), [N](nonperiodic.md) and [M](rate.md). It keeps their weak-contrast powers, exponential localization, matching of correlations to high order, and the obstruction to periodic approximation. It also gives a **bulk mode count asymptotic** and a test with a prescribed compact electromagnetic pulse. Instead of requiring a gap test across the whole starting box, we use it only through a network of strips between large cores. The cores, too, are made of disordered spheres. Their *probability rule* there is spatially homogeneous.

## 1. Construction

Take any fixed $m\in\{1,3,4,\ldots\}$ and contrast allowance $\delta>0$. The inputs are precisely these.

* Use [J, Sections 1–2](pairs.md), with the eight arrays and parameters of N, and [M, Section 9](rate.md) if $m=1$. In particular take the same $U=\rho^{-200}\ge 2^{10000}$, $D=D_0/6<10^{-32}$, $F=16U^{97/200}$, $d=2^{-26}U^{-103/200}$, $J=[f'-d,f'+d]$, $h=1/(M_c U^{324})$, $l=1/(M_c U^{32})$ and $\eta=U^{-12}$. The conventional length unit is the side of one array. The eight arrays, the lookup function from a voxel value to a rational bias, and the frequencies are obtained **before** making the following modifications. All choices up to the modifications, including the required finite searches, are specified in [Q, Section 2](power-packing.md) as modified in N and J. In particular $\rho$ and $d$ are integer powers of two.
* In reference space let
$$
   n=\log_2 U,\qquad A=1+2^{100} n^{10}/d,\qquad
   b=(A-1)/2^{11},\quad v=b/8,\qquad L=A-2b .                     \tag{CA1}
$$
These are integers with $A,L$ odd, $n\ge 10000$ and $A\le U^{.56}$ (use $127+10\log_2 n+.515n<.56n$). Use blocks of side $A$ centered at $A i$, $i\in\mathbb Z^3$. Use M's three independent stationary binary strings with indices the **block** coordinates. Replicate each axis bit through the $A$ consecutive unit cells in that block on that axis. This is permitted by N's common exclusion for arbitrary words. Call the resulting voxel bias function $B_{\rm wall}$. Let $s_c$ be its mean over one block and the strings. It is the arithmetic mean of the eight spatial means since the one-index marginals are fair. Each word change in M is a permutation of letters within segments. Write $c=c_{s_c}$ for the homogeneous scalar of [Q, Part I](power-static.md) at the **same stopping stage** as Q. In particular $1\le c\le 1+D$.
* In each block independently choose an integer triple $u_i$ uniform on $\{-v,\ldots,v\}^3$, independent of all other data. In the cube of side $L$ centered at $Ai+u_i$ replace the bias by $s_c$. This is a union of unit cells and leaves a margin of at least $7v$ on every face of the block. Write $B_{\rm ref}$ for this new bias, using half-open cube conventions throughout. These random shifts can have either sign in every coordinate.
* For the phase map $\Phi_0$ use M, Section 4, with every layer radius and every vector mark multiplied by $A$, and $\Theta$ uniform on a cube of side $A$ centered at zero. Point intensities scale by $A^{-3}$ as prescribed by the radius. Equivalently take $A\Phi_{0,M}(x/A)$ with the centered convention for the Haar shift. In particular all derivative bounds are unchanged. Use $B(x)=B_{\rm ref}(\Phi_0(x))$ at physical anchors. Use all the same continuous Poisson, orientation, visibility and individual displacement laws as in J and M. The physical dielectric is $1+D$ on every ball of radius $h/20$, and one elsewhere. As in J we flatten the map locally about all potential parents to obtain $\Phi$ **only for analysis**. We use $Q$ for the resulting metric and $\kappa=\|Q-I\|_\infty\le 1200 U^{-400}$. The actual material has permeability one, real scalar permittivity, no absorption, gain or secondary emission.

Here are the conclusions, in frequency and length units of [(1)](localization.md). The estimates for fixed parameters are intentionally conservative.

1. The process is stationary mixing, has no nonempty periodic subset of centers or bounded-displacement matching to a periodic point set, and has independent displacements of individual balls conditional on their potential geometry, orientations and visibility. These are the displacements (J1) with standard deviation $h/(200\sqrt{12})$ per coordinate. A statistically homogeneous isotropic comparison with *no* bias pattern is obtained by using the one constant $s_c$ throughout. All joint laws of dielectric point readings and all factorial moment measures through order $2m-1$ agree with that comparison. The difference can be detected at total order $2m$. The two-window covariance supremum $b_1(r)$ of M obeys (M1), (M8), including the failure of $O(r^{-2})$. The latent comparison $e_{\rm cmp}=c_{B(x)}$ obeys (N2) with $\rho/10^5$ in place of $\rho/40$.
2. Almost surely $(0,F]$ lies in the Maxwell spectrum. On $J^\circ$ there is pure point spectral subspace with exponential eigenfield tails of Euclidean amplitude length at most $2^{52}/d$ in conventional units. With $Z_{xy}$ of [O](collars.md) in physical space and $s=|x-y|_\infty$,
$$
 \mathbb E Z_{xy}^2\le e^{-ds/2^{50}}\quad(s\ge400A),\qquad
       \mathbb E\sum_y e^{d|x-y|_\infty/2^{51}} Z_{xy}^2<\infty .    \tag{CA2}
$$
In particular the interval has relative width $\Theta_m(\delta^{200m})$, squared width $\Theta_m(\delta^{6m})$ and the amplitude and dynamical length bounds are $O_m(\delta^{-200m})$ vacuum wavelengths at sufficiently small contrast. Here **squared width** means width in $f^2$. The new side $Af$ in vacuum wavelengths is $\Theta_m(\delta^{-200m}\log^{10}(1/\delta))$. This larger scale is relevant for the size of a mode's core. The length bounds describe asymptotic tails.
3. Let $\nu(I)$ be the expected positive spectral measure per unit volume of O. For every open interval $I\subset J^\circ$ with $a=|I|\ge d/n$ put
$$
     V(I)=8\pi\int_I f^2\,df,\quad
      \varphi=(1-2^{-10})^3,\qquad z=D+1/n.
$$
Then
$$
           \left|\frac{\nu(I)}{V(I)}-\varphi\right|\le 50 z .        \tag{CA3}
$$
The same estimate with $P^{-3}\#\{f_j\in I\}$ in place of $\nu(I)$ holds simultaneously for all these intervals and **all twists** with probability at least $1-e^{-U^{1/3}}$ on a reference torus of side $P=AN$, $N$ any odd positive integer, aligned with the blocks. Thus the count is at least $.99$ times the vacuum order with its actual coefficient. The limiting ratio as $\delta\downarrow0$ is $\varphi$. There is no pointwise assertion on the derivative of the count at finer resolutions.
4. On that torus for $N\ge1025$, simultaneously on every straight segment of twists in the unit cube, speeds of all ordered levels while in $J$ are at most
$$
               e^{-d P/2^{46}}                                    \tag{CA4}
$$
except with probability at most $e^{-dP/2^{50}}$. Motion is measured per unit path length in cycles, including absolute one-sided difference quotient bounds at crossings. For each interval in part 3 the expected sum of absolute variations of the levels clipped to that interval along any prescribed straight segment of length at most one, divided by $|I|$, is at most $e^{-dP/2^{51}}$. The count and motion failures can be union bounded. These are continuum bounds.
5. A single deterministically specified physical pulse of compactly supported solenoidal magnetic field and electric displacement sends essentially all its energy to a distant receiver in the homogeneous comparison with high probability. In the designed law it keeps almost all its energy close to its preparation region **for all time** with probability at least $.99$. This comparison does not require throwing away most of the pulse with a narrow filter. Quantitative statements and proofs of parts 3 and 5 are in [the count and pulse argument](core-count.md).

For $m=1$ the statistical match in part 1 is just order one. All structure has finite feature sizes for a fixed allowance, in the continuum sense of the examples. The physical sizes, accuracy of programming the microscopic process and frequency selectivity implicit here are extreme. This is a deliberately correlated packing with a block construction in the **law**. No localization conclusion for a homogeneous fluid follows.

## 2. Statistics and spectral support

The Haar and reindexing argument of N, Section 5, now works with the quotient by $A\mathbb Z^3$, reindexing the independent block offsets as well. The projected increment map divided by $A$ in scaled coordinates has exactly the law in M. The argument of M, Sections 1 and 5, applies with windows in those coordinates. We detail the changes to ensure that the bound concerns observations of the actual packing.

The finite length of each of the three strings needed in a fixed enlarged window is bounded by the same $l_{\rm word}=\lceil 10(w+3)\rceil$ used in M for an observation radius $w$. At separation tending to infinity the lists of block triples used by the two windows are disjoint by the distortion bound (some coordinate separation tends to infinity in absolute maximum). Hence one may first average independently over their offsets conditional on the phase map and strings. This yields the bounded functions of words used in Section 5 there, with no additional dependence on the integer shifts except through the strings. Use (M3)–(M7) with distance divided by $A$, a fixed divisor at fixed design. The Lipschitz estimate after phase averaging in M, Section 1, uses the same voxel spacing $1/M_c$ here because every change in $B_{\rm ref}$ occurs at a voxel face, including the random core edges. The probability of coming within the increment error of any face in a coordinate is bounded by twice $M_c$ times that error. Uniformity of the shift on the block and stationarity under block reindexing suffice. The raw-input error estimate is unchanged. This proves (M1).

The obstruction argument of N, Section 6, works on arbitrarily large runs of $000$ and $001$ blocks, with any offsets. If necessary clip both the response function and a hypothetical periodic approximant to
$[c_- -\eta,c_-(1+20\rho)+\eta]$.
This does not increase their difference. It preserves every wall response. In the cores the clipped value is the same constant for all blocks. Outside, the average uses a fixed number $A^3-L^3$ of whole unit arrays per block, all of the same type within a run. Thus the two averages differ by at least
$$
                  (1-(L/A)^3)\rho/9> .0003\rho .
$$
The determinant error in N can be bounded more closely here. The bound on the ratio minus one is $<7\cdot10^{-6}$, and $c_-\le1+D$ gives an oscillation bound $21\rho$ for the clipped approximant. Thus two distorted averages differ in the limit by at most $2\cdot21\cdot 7\cdot10^{-6}\rho$. For an even sharper comparison use the **midrange** instead of the lower endpoint in the change of variables there. The factor $21$ is then replaced by $10.5$, since the normalized Jacobian differs from one by at most the ratio minus one. Including two approximation costs $\rho/10^5$ gives a total less than $.0003\rho$. This proves the claimed obstruction, with all quantifiers over scalar functions and distortions as in (N2). The same argument and the final expansion in N, Section 6, give an obstruction bounded away from zero in the bias at sufficiently small contrast for fixed $m$.

The expected bias is still $s_c$, since the core replaces a fixed number of **whole** unit arrays of the relevant type. Thus the matching argument of M, Section 8, gives the exact joint laws claimed. Its strict distinction at $2m$ and the lower rate argument of Section 7 hold too. In (M9) the increment in voxel units is still $M_c$ times the physical phase increment, and a uniform shift within the block has independent uniform fractional voxel coordinates. The discrete autocorrelation on that grid is stationary after also averaging the initial voxel index uniformly over the block and the stationary strings and offsets. At least one neighbor loss is strictly positive by the just proved obstruction to constancy. In (M10)–(M11) use the new layer radius $A L_j$ and multiply the available mark variation by $A$. The lower bound is thus at least as large as needed with the new radius. The anchor event, its sign, and the variance integral in M, Section 7, do not change. This verifies (M8). The no-period and covering assertions and the positive spectral support up to $F$ follow directly from J, Section 2. Each finite visibility prescription retains its lower probability bound independently of how the bias is selected, so all the required patches still occur. The powers follow from (CA1), (Q1), (Q9) and J or M, Section 9.

## 3. Local tests at block scale

To prove localization work in reference space, conditioning on the phase map $\Phi_0$, strings and offsets. For tests use a cube of $2R+1$ **blocks** along each axis, with $R\ge1$. It is a torus of conventional radius
$$
                       R^\flat=AR+(A-1)/2 .
$$
Use the seamed copying rule in O, Section 1, on the **block** indices. We specify precisely which unit-cell properties are needed. For two distinct block labels at cyclic distance $j$, the conventional coordinate difference in the image of the injection has absolute value at least $Aj-(A-1)$. We clarify a distinction concerning the exact noncontraction in that rule below. The maps in each coordinate remain injective on unit cells, the unit faces correspond to unit faces, and each block is copied without reflecting or rearranging its contents. All coefficient and response estimates based on unit-cell interiors are valid. The same applies to subboxes crossing any of the seams. In particular the resulting **wall-only** arrangement, obtained by removing the core overrides of the biases, has an allowed cyclic string of unit labels in each coordinate. No continuity at torus seams is required.

More precisely one needs only the following two properties of the block maps. Their subboxes inherit the injection and noncontraction at the **block** level by the arc argument in O. Lists of unit cells in two sets whose block indices have mutual maximum distance at least $g$ are separated in reference space by at least $A(g-1)$ between their closed supports. We use the latter inequality, avoiding any assumption that all pairwise unit-center distances are noncontracted when adjacent blocks are reordered. Sections 1, 2 and 4 of O and Sections 1–4 of [I](weighted.md) require just injectivity of the copied unit cells and the unit-cell seam, geometry and cover properties there. In particular the prescribed interiors in O for independent $+$ movements, the strip volume and (J7) image bounds are the same. Only O, Section 3, will require the quantitative separation between two lists.

Write $G$ for the unweighted inverse pencil at fixed $f\in J$, and take $P_i$ for a whole block. The D in the pencil is the block curl of (1), denoted $D_{\rm op}$ to avoid confusion with contrast. From (O3) and (I11), for any event $E$ and $T=R^\flat$,
$$
 \Pr(\|G\|>q)\le 2U^{4000}T^{12}/q,\qquad
 \mathbb E [1_E\|G\|^{1/2}]\le4 U^{2000}T^6\Pr(E)^{1/2}.           \tag{CA5}
$$
Also (I7) is valid at radius $T$ for the weighted conditional inverse. These estimates use only (J1), (J2), the cover and conditional displacement laws, not a gap. In (I7) the extra conditioning is on geometry and bins as in I.

Let $G^0$ refer to the same test with wall-only rule, coupled by common randomness, including the candidate displacements and visibility uniforms. Clearly $Q$ can be kept fixed because it uses potential parents. The two weights can differ only within distance **one** of some core in the testing cube. Indeed any altered visibility decision must be in a group with anchor mapped inside a core, and the whole group in reference space is within $2mSh+10h<1$ of this anchor image, by (J1), (Q9), and $4mS<U$. Here $S$ is P's parent-target spacing. This holds even on the new testing seams because every block has the margin specified in Section 1, also before copying.

For $R^\flat\le U^2$ the wall-only test satisfies (O4) with the same probability bound. The proof uses the cyclic label exclusion of N, local tests inside copied unit cells and uniform bounds for their number, unchanged in this setting. For the actual test the **local** estimates in that proof supply another fact needed in the count. Call a block good for counting if on every side-$l$ cube the two tests (Q6) hold for the reference scalar dielectric (omitting $Q$), using $\sigma_0=c_-\sigma$ in the wall and exactly $c$ in the core. In particular a change at a core face is a change between whole voxels. Then
$$
            \Pr(\text{a specified block is not good for counting})
                         \le e^{-U^{2/5}} .                         \tag{CA6}
$$
In fact in the core one uses the homogeneous stopped-model mean (Q5) at $s_c$ without a lookup error. In either region the tile interiors away from voxel faces use the required common bias under the recentering, as in (Q11). In the union bound of O, Section 2, the block has $A^3<U^2$ unit cells. The same margins there prove (CA6) without any spectral assertion for the actual block.

## 4. Starting the inverse estimate in an occupied band

Use $w_T(z')=\exp[-(d/16)(T-|z'|_\infty)_+]$ on the testing torus, with coordinates relative to the central block. Set
$$
 X_R=\|P_0 G w_T\|,\qquad Z(R)=\sup\mathbb E X_R^{1/2},
$$
with supremum over tests, fixed frequencies and environmental conditioning. For $16\le R\le63$ we claim
$$
                          Z(R)\le e^{-d A R/2^{32}}.                \tag{CA7}
$$
In this range $T\le U^2$. Suppose first that the wall-only torus has clearance $2d$ throughout $J$ and that $\|G\|\le e^{dv/64}$. For sources outside the concentric cube of side $3A$, the field obtained from $G$ solves the homogeneous equation with the wall-only weight throughout
$$
   \big|\,|z'|_\infty-(A/2+v)\,\big|\le 3v .
$$
This follows from the $7v$ margin, the distance one allowance, and $v>10$. The strip has maximum outside displacement $4v$ from the face of the central block and maximum inside displacement $2v$. Multiply by a cutoff equal to one except on the two outermost **unit** layers of this strip, tapering there to zero, and invert with $G^0$. The unweighted norm of the restricted field on the middle strip
$\big|\,|z'|_\infty-(A/2+v)\,\big|\le1$
is at most
$$
               (2/d)e^{-2dv}\,\|G\|\,\|\text{source}\| .
$$
Indeed the curl commutator has norm at most one, and exponential conjugation as for (13) in L costs at most $d$ with exponent $d$. The two sets have distance at least $3v-2\ge2v$ also on the torus, using the cyclic norm. Conversion to ordinary pencil norms costs at most two.

Now multiply the original field by a cutoff one inside radius $A/2+v$, tapering to zero over the next unit. The source vanishes on its support. Use $G$ on the resulting commutator, supported on the middle strip. This proves a center-to-remote norm bound $(2/d)e^{-2dv}\|G\|^2\le e^{-dv}$. The contribution to $X_R$ from sources in the cube of side $3A$ is bounded by
$e^{dv/64}e^{-d(T-3A/2)/16}\le e^{-dv}$.
The argument does not need the core itself to have a gap.

Failure of the two hypotheses costs at most
$$
 e^{-U^{2/5}}+2U^{4000} T^{12} e^{-dv/64}\le e^{-dv/128}.
$$
Here $dv=2^{86}n^{10}$, $10^7 n<dv/2^{28}$ and $dv<U^{1/5}$. Apply (CA5) on failure. Thus $Z(R)\le\sqrt2 e^{-dv/2}+4U^{2000}T^6e^{-dv/256}\le e^{-dv/512}$, which proves (CA7).

## 5. Joining larger tests

We give the details of the adaptation of I, Sections 4–5. For the first range in (CA7) take $m_1=d/2^{32}$. For $j\ge2$ and $16\cdot 2^j\le R<16\cdot 2^{j+1}$ take
$$
 \boxed{m_j=m_{j-1}\big(1-(j+1)^{-2}-2/(16\cdot2^j)\big)
           -\frac{10^5(\log U+j)}{16 A\,2^j},\qquad j\ge2 .}       \tag{CA9}
$$
We have $m_j\ge d/2^{33}$, since the product is at least
$1-\sum_{k\ge3} k^{-2}-1/16> .51$
(use $1/9+1/16+\int_4^\infty t^{-2}dt$ for the sum), and the summed subtraction is less than $d/2^{50}$. 

We claim $Z(R)\le e^{-m_j AR}$. Use the half-power sum over all source blocks $y$, at distance $a_y=|y|_\infty$ in **block indices**. The weight factor on each is at most
$$
                e^{d/64}\exp[-d A(R-a_y)/32].
$$
For $a_y<.9R$ this and (CA5) give more decay than needed. Otherwise put $g=\lceil a_y/(j+1)^2\rceil$, $r=\lfloor(a_y-g)/2\rfloor$. We have $g\ge7$, $.38R\le r<16\cdot 2^j$, $r\ge16$ and $2r\ge a_y(1-(j+1)^{-2})-2$. The two subboxes at $0,y$ of block radius $r$ have mutual block distance at least $g$. Their centers are separated by at least $2r^\flat+4$ conventional units.

Use the resampling of (I8) with these centers, conventional radius $r^\flat$ and weight $w_{r^\flat}$. Precisely, $q$ in (I7)–(I9) is the maximum of the two $\exp[-(d/16)|d_i(z')-r^\flat|]$ with conventional cyclic distances $d_i$ to the block centers. The two smaller boxes are also centered on unit cells. The cutoffs taper over their outermost conventional unit layer. They equal one on the entire central block. The pullback maps preserve every unit cell, hence also $P_i$. These are all the needed changes to (I8), which now reads
$$
              \|P_0 G P_y\|
           \le U^2\widehat X_{0,r}\widehat X_{y,r}\|qGq\|.          \tag{CA8}
$$
In particular the bin width choice still uses $q_i^2$, where $i$ there indexes a parent. The estimates hold at all fixed $f$ outside a probability-zero set of geometries and marks for that frequency, as in I.

For local physical determination use O, Section 3 with separation allowance $G'=A(g-1)/2$ and $T'=G'/h$. The following details handle the block groupings. The copied lists are at distance at least $2G'$ before taking inverse images. The derivative and flattening estimates give room for the two $G'/5$ neighborhoods in that argument. Each list uses at most $(3rA)^3$ conventional cells and the number of microscopic unit cubes in the needed enlargement is at most $(100T')^6$, since $r\le g(j+1)^2$, $g\ge7$, and $(j+1)^2\le T'$. Also
$$
 T'\ge U^{324} AR/(4(j+1)^2),\qquad
                       (T')^{5/4}\ge100 AR .
$$
For the latter use $(j+1)^{10}\le 2^{60+j}$ by the ratio test from $j=16$ on and direct comparison below it. The proposal-path test there now gives independent determinations except on a failure of probability at most $\exp(-(T')^{5/4}/2)$. This step is conditional on the full environment. Success uses only the proposals. It involves no conditioning on a displacement after its bin is chosen.

Use (I7) conditionally in (CA8) and independence of the two success-restricted resampled factors as in I, Section 5. On failure use (CA5) for the original inverse. The contribution per far cell is at most
$$
 e^{d/64}e^{-dA(R-a_y)/32}
 \left(U^{1301} T^{14} e^{-2m_{j-1}Ar}+
                   4U^{2000}T^6 e^{-25 AR}\right).
$$
In combining the exponents, the integer rounding in $2r$ would appear to cost $2m_{j-1}A$, too large to absorb as a constant. The extra term $2/(16\cdot 2^j)$ in (CA9) accounts for the lost blocks. This absorbs the entire rounding cost since $R\ge16\cdot2^j$. The near terms are also bounded at this rate, by $1/320>2^{-32}$. The sum of all prefactors is at most $U^{4000}(2R)^{30}$ by $T\le2 U R$ and the $(3R)^3$ block count. Its logarithm is less than $10^5(\log U+j)$, completing the induction. The resulting estimate is
$$
                     Z(R)\le e^{-dAR/2^{33}}\qquad(R\ge16).         \tag{CA10}
$$
## 6. Localization and level motion

In a test with $R\ge16$ put
$$
              t=dAR/2^{40},\qquad \tau=e^{-t}.
$$
Use (13) on the center **block** and the outermost conventional unit layer of the box, testing for existence and weighted norm at most $\tau$. For two tests of this radius with block separation at least $3R$, ordinarily restricted or inside a larger seamed torus, we have
$$
  \Pr(\text{both irregular at some common } f\in J)\le e^{-t/2}.    \tag{CA11}
$$
Indeed, if both spectral distances are less than $\tau$ then the level list in one test, of length at most $10^6 F^3 T^3$ in the relevant range by (9), can be held fixed for the interval estimate in (O3) in the other. This holds even under the environmental conditioning and using all interior $+$ displacements of the second list, by O, Section 1. The total probability cost is at most $4\cdot10^6 U^{4000} F^3 T^{15}\tau$. If one irregularity has spectral distance at least $\tau$, detect it with a mesh in $J$ of pitch at most $\tau^3/4$ as for (I12). The norm test at a mesh point costs at most $8X_R$ by weight conversion and $w_T\ge1/2$ on the shell. Union and Markov with (CA10) cost at most $8(2+4U e^{3t})e^{t/2} e^{-128t}$. These two errors fit in (CA11) since $t>10^6(\log U+\log T)$ by (CA1).

For two reference blocks at index distance $j\ge48$ take $R=\lfloor j/3\rfloor\ge j/4$. Apply the finite-volume estimate of (19) with (15) and (CA11). The cutoff in (15) is one on the entire central block. The trace on any one block is at most $A^3 C_F$ by addition. Consequently the expected squared multiplier supremum between the blocks, conditionally on the environment, is at most
$$
 e^{-t/2}+4 (A^3 C_F)^2 (3R)^3 e^{-2t}\le e^{-t/4} .
$$
For clarity, one can use the even larger $(3T)^3$ in place of $(3R)^3$ by counting all conventional cubes on the shell. In the infinite-volume passage use first continuous spectral filters as in Section 5 of L, then the measurable supremum there over all multipliers of modulus at most one. The physical unit cubes in (CA2) lie after mapping inside fixed lists of at most 125 reference blocks each, chosen around the images under $\Phi_0$. For $s\ge400 A$ the distances of their block indices are at least $s/(2A)$ by (28). The sum over these lists, even with factor $125^4$, gives (CA2). Summability at bounded distances uses only the norm bound one.

The pure point conclusion follows by the same precompactness argument as in L, Section 5. For an individual eigenfield one may apply (CA11) directly, intersecting the probability-one events over central blocks and summing failures over all distant blocks with the preceding choice of $R$. A block with nonzero energy must be irregular for all sufficiently large $R$ at that eigenfrequency by (15). Hence every distant block has field norm at most $e^{-d A j/2^{42}}$ times total norm. Conversion to Euclidean lengths in physical coordinates, allowing even a factor eight, proves the claimed amplitude length. The opposite frequency sign follows by (1).

Finally let $P=AN$ as in (CA4) and $R=\lfloor N/32\rfloor\ge N/34$. Apply (CA11) at most $N^6$ times for pairs of block centers on the torus. This gives the failure bound of (CA4). Outside failure an arbitrary twist can be gauged away in each test, so the maximum block of an energy-normalized eigenfield in $J$ is irregular by $N^{-3/2}>\tau$. Every block at distance at least $3R$ from it has norm at most $\tau$. Use one conventional unit layer opposite this block in each direction for the phase derivatives as in (20). The absolute directional speeds, with one-sided bounds through degeneracies, are at most $6 N^2 e^{-2t}\le e^{-dP/2^{46}}$. This proves (CA4) including the simultaneity. In the clipped variation estimate use the trivial $2/P$ speed on failure, the count $10^6F^3 P^3$, and $|I|\ge d/n$. The logarithm of the product of the count and $n/d$ is less than $dP/2^{54}$ by (CA1) and $N\ge1025$. Integration along the segment as in (W8) proves the expected bound.

**Numerical.** The [tests](../code/cores.py) and [output](../data/cores.log) include the two cutoffs in a chain, the integer rounding loss, the gradient correction, a localized high-mode estimate and the counting tests of the next appendix. A cutoff initially too wide in the toy chain overlapped another well. The proof uses the explicit $7v$ margin and two strips strictly inside the common wall region.

