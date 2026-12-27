# A local crossing count for the displaced spheres

**Theorem D′ (proved).** In the packing of [C](cores.md), or [J](pairs.md) and [N](nonperiodic.md) including the variants of [M](rate.md), the averaged positive spectral measure per unit volume has a **bounded Lebesgue density** on $J^\circ$. In fact for every Borel set $I\subset J^\circ$ and physical unit cubes at $x,y$,
$$
 \mathbb E\sup_{|g|\le1}
    \|P_y g(T)1_I(T)P_x\|_1
     \le C |I| e^{-d|x-y|_\infty/2^{50}},                         \tag{DA1}
$$
where $\|\cdot\|_1$ denotes trace norm between the local energy spaces and the supremum is over Borel multipliers. The same estimate with a possibly different $C$ holds in reference coordinates on all the **untwisted** test tori, using cyclic distance. In particular the expected number in $I$ there is $\le C P^3 |I|$ for side $P$. Constants denoted by $C$ below can depend on the entire fixed design, including $d,h$ and the block side. The exponential rate in (DA1) is explicit. This is a different assertion from estimating a probability by $P^{12}|I|$ as in (J12), and from proving a density bounded below.

We will use the exponential inverse estimates of [I](weighted.md) and C. They were proved using only the coarser count. The gain here is to count, with multiplicity, **all** crossings of one target frequency by changing a single sphere, in a way whose second moment does not grow with the torus. We cannot replace that particle by a finite-rank perturbation of the dielectric. A finite matrix will emerge from local estimates on the resolvent.

## 1. Uniform local inverse moments

Use the tests in I or C, including their seamed copies and the uniform conditioning on the environment, strings and in C the block offsets. Denote the block side by $A$ (one in I), the radius in block indices by $R$ and the conventional radius by $T_R=AR+(A-1)/2$. Here a block projection is written $P_b$, $b$ a block index. We will specify explicitly when a projection is onto a smaller cube. Write $G_R=(D_{\rm op}-fW)^{-1}$ in unweighted space. For each $f\in J$ we have, uniformly,
$$
 \mathbb E\|G_R\|^{1/2}\le C R^6,\qquad
 \mathbb E\|P_b G_R S_R\|^{1/2}\le C e^{-\gamma R},
               \qquad \gamma=dA/2^{33},                            \tag{DA2}
$$
where $S_R$ projects onto the outermost **conventional unit layer** in the test centered at $b$. These follow from (I10)–(I11), (CA5), (CA10), enlarging $C$ over any excluded initial range and using $w_{T_R}\ge1/2$ on the shell. The injection of copied block indices is unchanged in kind by cyclic recentering and by passing to a smaller radius.

We claim for all block pairs, with cyclic index distance $a$ in maximum norm,
$$
        \mathbb E\|P_b G_R P_{b'}\|^{1/4}
                     \le C \exp(-\gamma a/16).                     \tag{DA3}
$$
Indeed for $R\ge4$ use the test of radius $r=\lfloor R/2\rfloor$ at $b$, and the cutoff one except on the outermost conventional unit layer there, going to zero on the boundary. The resolvent identity of (15), now retaining the source, bounds the norm in (DA3) before the power by
$$
       1_{\{a\le r\}}\|P_b G_r P_{b'}\|+
                    \|P_b G_r S_r\|\ \|G_R\|.
$$
In the first term a cutoff of norm one may be present on the source. The expected quarter power of the last product is at most $C R^3 e^{-\gamma r/2}$ by Cauchy–Schwarz. Descend while the first term is present. The sum over the different larger radii, each at least $a$, plus the bounded-size case proves (DA3). In particular all compressions to part of a block, even a block selected after fixing the environmental data, have bounded quarter moment.

## 2. Moving a single sphere

For any scalar coordinate $\alpha$ of an interior $+$ ball use the rule of [O, Section 1](collars.md), so the potential motion is strictly inside **one conventional cell**, independently of seams. Index these possible coordinates within a block in an order fixed before drawing the jitters, adding dummy indices if necessary to have the same deterministic finite bound per block. Ignore dummy coordinates, assigning them zero counts. For each genuine coordinate let
$$
          M_\alpha(f)=\sum_{0\le t\le1}\dim\ker(D_{\rm op}-f W(t))
$$
when that coordinate alone is varied, the other variables being fixed. A continuum of occurrences gives $+\infty$. This count is measurable, e.g. count the solutions on each of the finitely many relevant continuous ordered ranks using the supremum over families of disjoint closed rational subintervals containing a zero. Endpoints 0 and 1 are allowed. Existence on a closed interval can be tested by the infimum of the absolute difference over a dense sequence. We prove
$$
                         \mathbb E M_\alpha(f)^2\le C.              \tag{DA4}
$$
This includes the expectation over the geometry after the environmental conditioning of Section 1, with the index specified by block and slot. It need not hold uniformly in arbitrary geometry.

### A rank estimate in the presence of the static kernel

Take a real starting value $t_0$ at which the inverse exists, writing $G=G_R$, $W=W(t_0)$. Let $V_0,\ldots,V_{64}$ be cubes centered at the parent with sides increasing linearly from $h/3$ to $h/2$. All are in its cell. The local transports of [J, Section 3](pairs.md) for the coordinate are supported inside $V_0$. Put
$$
            X=\|1_{V_{64}}G1_{V_0}\|,\qquad B=1_{V_0}G1_{V_0}.
$$
As an operator on $V_0$, $B$ can be decomposed as
$$
 B=B_0+B_1,\qquad \|B_0\|\le300/f,\quad
       \operatorname{rank} B_1\le C(1+X)^{3/64},\quad \|B_1\|\le X. \tag{DA5}
$$
The operators in this decomposition need not be self-adjoint.

For proof use a source $v$ supported in $V_0$ and $u=Gv$. At step $i$ take a cutoff $\chi$ in $V_i$, one on $V_{i-1}$, going to zero at the faces with slope $\le 1000/h$. Regard this cube as a local torus. With $u'=\chi u$, $w'=W u'+v/f$,
$$
 \|D_{\rm op}u'\|\le C(\|u\|_{V_i}+\|v\|),\qquad
 \|\operatorname{div} w'\|\le C\|u\|_{V_i}.
$$
Use both divergences here. Indeed $D_{\rm op}u=fWu+v$ is divergence free. In the divergence of $w'$ only the derivative of the cutoff against $W u$ remains because $\chi v=v$ and the derivative vanishes on the source. This is valid for $L^2$ sources by distributions, with zero extensions of the cut terms through the faces. Similarly the curl estimate uses just the product rule. No derivative of the discontinuous weights is assumed.

On the local torus use the projection $\Pi_L$ onto gradients excluding zero, on both triples, and $\Pi_T=1-\Pi_L$. The map $\Pi_T+\Pi_L W$ has inverse of norm at most 70 since $I/2\le W\le32 I$, as in [the proof of the count in C](core-count.md), Section 5. Impose vanishing of the Fourier coefficients of $\Pi_T u'+\Pi_L w'$ up to momentum $K$ in cycles. This costs at most $6(1+2Kh)^3$ scalar linear conditions on $v$. On the remaining modes, Fourier series and the last two estimates give
$$
  \|u\|_{V_{i-1}}\le \frac{70}f\|v\|
          +\frac{C_*}{K}(\|u\|_{V_i}+\|v\|) .
$$
The first term is needed for the unregularized gradient response to $v$. $C_*$ is uniform over all these steps and realizations.

Use all 64 sets of conditions with $K=K_0(1+X)^{1/64}$, choosing the fixed $K_0\ge1$ so $C_*/K_0\le 1/(10^4(1+F))$. Iteration gives $\|u\|_{V_0}\le(300/f)\|v\|$, since $(C_*/K)^{64}X\le1/f$. The common kernel of the conditions is closed of codimension at most $C(1+X)^{3/64}$. Composing $B$ with the orthogonal projections on this kernel and its orthogonal complement gives the required $B_0,B_1$. This proves (DA5). The argument only takes a finite number of rank constraints. No compactness claim on the entire local Maxwell inverse is involved.

### Counting with the local determinant

Use the exact coordinate transport at $t_0$ described in J and [I, Section 2](weighted.md). On the fixed complex disk $|s|\le10^{-6}$ the changed weight, pulled back to the original coordinates, is $W+\Delta_s$ where $\Delta_s$ is supported in $V_0$, vanishes at zero, is holomorphic on a neighborhood of the disk and has ordinary norm at most $40|s|$. Here $s=t-t_0$. Indeed the scalar change is removed by the transport and the metric changes by the determinant and inverse formula in J with complex transpose. The velocity derivative is bounded by two and the metric is initially the identity on that support. Only real $t$ require actual movements.

The kernel for a real $s$ is in bijection with that of $I-f B\Delta_s$ on $V_0$, by restricting the field and recovering it with $G f\Delta_s$. The inverse $L_s=(I-f B_0\Delta_s)^{-1}$ is holomorphic with norm at most two by (DA5). Write $B_1=Y R_1$ where $Y$ is the isometric injection of its range in orthonormal coordinates and $\|R_1\|\le X$. Elimination gives the same kernel dimension for
$$
             I-f R_1\Delta_s L_s Y .
$$
For example after multiplying by $L_s$ the full equation has the form $u=f L_s Y R_1\Delta_s u$ and the reduced variable is $R_1\Delta_s u$. The finite determinant has value one at zero and modulus at most
$(1+C X)^{C(1+X)^{3/64}}$
on the disk. At a real zero its order of vanishing is at least the kernel dimension by using a constant basis adapted to that kernel and expanding the columns. Divide out the zero factors as in (I5), now with multiplicities. On $|s|\le10^{-6}/4$ the number of zeros counted with multiplicity is at most
$$
 \frac{C(1+X)^{3/64}\log(1+C X)}{\log4}\le C'(1+X^{1/8}).          \tag{DA6}
$$

Partition $[0,1]$ into $4\cdot10^6$ equal intervals. On **each** interval take $t_0$ uniform there, holding the other variables at their original law. This is the original joint law conditioned on that coordinate belonging to the interval, with cost at most $4\cdot10^6$ in any nonnegative expectation. For slots present only on part of the geometry one can give every slot an independent coordinate whether used or not. Invertibility at $t_0$ holds almost surely by (O3). The entire interval is in the smaller disk for every such $t_0$. The square of (DA6) has bounded expectation by (DA3), since $V_{64}$ lies inside the specified block. Sum the finite number of interval bounds in probability $L^2$. This proves (DA4), with constants very large but independent of torus volume and target frequency.

## 3. From crossings to localized spectral measures

By (I2) with $q=1$, at almost every point in the coordinate cube, every rank in $J$ satisfies
$$
             \sum_\alpha |\partial_\alpha f_j|\ge c_0=10^{-15} dD^2 .
                                                                         \tag{DA7}
$$
At degeneracies take real representatives as in J, Section 6. Their compressed responses are scalar almost everywhere. For every nonnegative Borel function $a$ on $J^\circ$ independent of the coordinate $t$ at slot $\alpha$ (it may depend on all the other data),
$$
  \sum_j\int_0^1 1_I(f_j)|\partial_t f_j|\,a(f_j)\,dt
           \le \int_I M_\alpha(f) a(f)\,df .                       \tag{DA8}
$$
Indeed the partition and clipping argument of (I5) gives this inequality for unweighted interval indicators, since one crossing of multiplicity $k$ can contribute to $k$ ranks. At a fixed finite size the number of relevant ranks is uniformly bounded by (9). By (DA4) and Fubini the right-hand measure is finite almost surely on the window before adding the weight. Interval domination implies Borel domination by regularity. This proves (DA8) first for simple functions then for the asserted weights, and avoids any need to label analytic eigenbranches.

Fix block indices $x,y$ on a large test. For slot $\alpha$ in block $b$ let $z$ be the farther of $x,y$ from $b$ in cyclic maximum distance $a_b$. When $a_b\ge40$, take the test of block radius $\lfloor a_b/2\rfloor$ about $z$, with the coefficients copied from the large torus. No part of this test depends on the displacement at $\alpha$. Write $H_b(f)$ for its center-to-outer-layer resolvent norm in the energy space, taken as infinity on failure of invertibility, and put $a(f)=\min(1,H_b(f))$. Use $a=1$ at shorter distances. At every large-torus frequency $f_j=f\in J^\circ$, every normalized eigenfield $\Psi_j$ has
$$
            \|P_x\Psi_j\|_W\|P_y\Psi_j\|_W\le a(f).
$$
Use (15) on the test at $z$ with the shell norm at most one. All seams match the large torus locally. By (DA2) and weight conversion,
$$
           \mathbb E\,a(f)^2\le C e^{-\gamma a_b/2}
$$
with an enlarged constant at bounded distances. All estimates remain uniform after the specified environmental conditioning.

Sum the product of the two local norms over all large-torus frequencies in $I$ with multiplicity. Insert the partition inequality (DA7) divided by $c_0$ on each term, and for each slot bound the product by the particular $a(f_j)$ just chosen. Integrate first in that slot using (DA8). Then (DA4) and Cauchy–Schwarz bound its contribution in expectation by $C |I| e^{-\gamma a_b/4}$. There are uniformly finitely many slots per block. If $a$ now denotes the cyclic block distance from $x$ to $y$, $a_b\ge a/2$ and $a_b\ge\operatorname{dist}(b,x)$. Summing the two exponential factors gives
$$
    \mathbb E\sum_{f_j\in I}\|P_x\Psi_j\|_W\|P_y\Psi_j\|_W
                     \le C |I| e^{-\gamma a/16}.                  \tag{DA9}
$$
This sum bounds the trace norm in (DA1) simultaneously for all multipliers by the rank-one expansion. Translation within blocks and subdivision into unit cells cost at most fixed constants. The estimate for $x=y$ also bounds the expected local trace. We used no independence between $M_\alpha(f)$ and the small-box inverse.

## 4. Infinite volume

For fixed reference cells, use first continuous multipliers of modulus at most one supported in an open subset $I\subset J^\circ$, and restrict to growing centered odd tori. For finite families of such multipliers and finite orthonormal test lists on either cell, all matrix elements converge by the resolvent cutoffs and uniform approximation in [the count proof, Section 5](core-count.md). In particular each local trace of $1_I$ has expectation at most $C|I|$ by taking continuous nonnegative approximations from below, summing over finite families in the cell and exhausting an orthonormal basis. This also follows using the finite-rank approximation there. It holds conditionally on the environment, with the same deterministic constant.

For general cross terms the trace norm is the supremum of absolute sums of pairings between corresponding orthonormal lists in the two cell spaces. This follows from the singular vector expansion and Cauchy–Schwarz, or first use finite-dimensional compressions. The norm is finite here by factoring through the two locally Hilbert–Schmidt spectral restrictions, as follows also from the local trace assertion. Apply (DA9) to each finite maximum over continuous multipliers and test lists, and pass to the limit. Countable dense families suffice, using multiplication by the local square root of $W$ to identify each energy space with the same unweighted one. For a fixed realization and finite lists, continuous multipliers compactly supported in the open set approximate all Borel ones supported there in the integrals of the finitely many spectral measures, by regularity of finite measures. One can keep modulus at most one by projection onto the closed disk. This extends the supremum to the Borel class. For a Borel set $I$ use open supersets within the window of arbitrarily close Lebesgue measure. Measurability for this last supremum follows likewise by multiplying a countable dense family of continuous functions by $1_I$.

Finally use energy unitarity of the map to physical space and the fixed conditional lists covering the two physical cubes as in C, Section 6. For J or N one uses the same argument with unit blocks. At large separation their block distances are at least $|x-y|_\infty/(2A)$ and otherwise only a design-dependent constant is lost. This gives (DA1), including the density assertion by taking $x=y$. The use of local tests with real fields in (DA7) was essential to this proof. We have not inferred a fixed-twist density bound uniform over complex phases.

**Numerical.** [Small matrix tests](../code/density.py) and [output](../data/density.log) compare the reduced and full determinants including complex increments, count roots with multiplicity, check the local gradient subtraction and the clipped-variation inequality. They do not certify (DA1).
