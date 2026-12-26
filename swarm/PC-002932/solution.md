# PC-002932 • Local correlation errors in coherent Ising annealing

**Partial result.** How long does a particular classical approximation reproduce
spin correlations to a specified accuracy? We benchmark tensor networks evolved by
belief propagation with simple update (BP-SU). For example, on the sampled
16-spin cubic graphs with $\pm1$ couplings at $t_a=2$, the **mean relative error
on edges** is 0.0535, 0.0203, 0.0032 and 0.0006 in girth groups 3, 4, 5 and 6.
At $t_a=6$ it exceeds 0.10 in every group. These are finite-size observations
at bond cap $\chi=8$ with a specified readout. Other graph properties also
vary. A tighter readout check at $t_a=2$ preserves all four rounded means.

Section 4.3 replaces the earlier interpretation of the bicliques. The
results depend both on the bond cap and on how far the BP iterations
are run. On $K_{6,6}$ with bimodal disorder at $t_a=1.5$, the mean
six-pair error increases with order-4 corrections at $\chi=3$, but
decreases at $\chi=4$. A bipartite control shows the same change of sign.
We withdraw the claim of a biclique-driven failure.
Section 2 gives an exact tree comparison with an explicit range of validity.
The polynomial-time versus hardness boundary in PC-002932 remains open.

## 1. Model, estimators and prior work

### 1.1 Evolution and reference

On a finite simple graph $G=(V,E)$ with $N=|V|$, take $\hbar=1$ and
$$
 H_G(t)=J(s)\sum_{uv\in E} J_{uv} Z_u Z_v
             -\Gamma(s)\sum_{v\in V} X_v,\qquad s=t/t_a.
$$
Start from $|+\rangle^{\otimes N}$ and measure $C_{ij}=\langle Z_i Z_j\rangle$
at $t_a$. The primary schedule is $J(s)=s,\ \Gamma(s)=1-s$. One check uses
$J(s)=s^2,\ \Gamma(s)=2(1-s)^2$. Times are dimensionless. We do not identify
the point $J=\Gamma$ with a graph-independent critical point.

Both evolutions use midpoint coefficients and a symmetric product of half
an $X$ layer, a full $ZZ$ layer and half an $X$ layer, with $h=0.10$ unless
specified. The reference is a state vector in the even sector of $\prod_i X_i$,
of dimension $2^{N-1}$. It is exact for this **discretized circuit**, up to
floating-point error. Section 3 checks time discretization separately.
The approximation places one tensor per vertex and one virtual bond per edge.
On each two-site gate it weights the spectator legs by square roots of incoming
norm messages, uses QR and a singular value decomposition, retains at most
$\chi$ singular values, then undoes the weights on their numerical support.
The code discards singular values at or below $10^{-14}$ of the largest
(retaining at least one) and uses an inverse square root only above
$10^{-12}$ of the largest message eigenvalue.
The $ZZ$ gates are visited in lexicographic edge order. Truncation can make
that order relevant. We distinguish the norm messages used in evolution
from subsequent, projector-conditioned messages used to read out observables.

### 1.2 Errors and readout

For a set of distinct, unordered pairs $P$, define
$$
 E_P(C,R)=
 \left(\frac{\sum_{(i,j)\in P}(C_{ij}-R_{ij})^2}
 {\sum_{(i,j)\in P}R_{ij}^2}\right)^{1/2}.
$$
We use this relative norm for nonzero reference vectors. A value above one
is possible. It is neither a maximum error nor a fraction of wrong pairs.
Unless indicated otherwise $R$ is the circuit reference. Each sample is one
graph and coupling realization. We average **per-instance** errors, with
standard error of the mean (SEM) equal to the sample standard deviation
divided by $\sqrt n$. We use $n$ for instance count and $N$ for spin count.
The SEMs quantify sample variation under the stated sampling choices.

* **C1** uses all $\binom{N}{2}$ pairs. For $i<j$, condition on spin $i$ up
  and estimate the magnetization at $j$ from its incident BP messages.
  The **edge** error restricts this same matrix to graph edges.
* **Orders 0 and 4**, written $\ell=0,4$, use a separate two-site readout.
  For $P^\uparrow=(I+Z)/2,\ P^\downarrow=(I-Z)/2$, form contractions
  $T_{ab}=\langle\psi|P_i^aP_j^b|\psi\rangle$ and use
  $(T_{\uparrow\uparrow}-T_{\uparrow\downarrow})/
   (T_{\uparrow\uparrow}+T_{\uparrow\downarrow})$.
  Order 0 uses the BP contraction. The order counts edges in the correction.
  At girth 4 the only nonempty contributions through order 4 are individual
  four-cycles. We add them to each contraction before taking the ratio.
  The two orders share the same BP messages and pair set.
* Both reductions exploit global spin-flip symmetry of the **exact** state.
  A truncated network or its BP estimate need not preserve that symmetry.
  We report errors of these particular estimators without assuming they equal
  the correlators of the truncated state. The six-pair loop errors and
  all-pair C1 errors have different denominators and sampling sets.

### 1.3 What this adds

The BP update, loop expansion and relative correlation norm follow
[Tindall, Mello, Fishman, Stoudenmire and Sels](https://arxiv.org/pdf/2503.05693)
(Eq. 2 and supplemental discussion of BP and loop corrections). Here C1 uses
single-bond BP messages, including on cylinders. The schedules and contraction
choices define our own benchmarks.

[Nocera, Raymond, Bernoudy, Amin and King, *Evaluating classical simulations
with a quantum processor*, arXiv:2508.15759](https://arxiv.org/pdf/2508.15759)
already discuss ineffective loop corrections on their biclique problems
(Section I), energy scale and weak bonds on loops (Section III) and
diminishing returns with bond dimension (Section IV and Fig. 5).
Their Fig. 2 reports median errors over 20-instance ensembles on
54-spin cubic dimer and 50-spin diamond systems. It shows that loop
corrections help less with bimodal couplings and at longer annealing
times, and can increase the error. We credit those qualitative findings
to the earlier work. The simple $K_{m,m}$ graphs here have one spin per
vertex, without a dimer encoding. Differences in graph, schedule,
estimator and reference preclude a direct comparison of error values.

The additions relative to that work are specific finite tests with a known
circuit reference. We compare coupling ensembles at matched population RMS,
group degree-three graphs by girth at fixed $N$, vary $\chi$ on the same
instances of the two 12-spin bipartite graphs, and measure the paired
error changes and BP residuals behind the loop comparison.
On a small cylinder we can also contract the evolved tensor state exactly
to distinguish evolution and measurement errors. The locality estimate below
is a companion argument about exact dynamics.

The [earlier Commons result #7493](https://github.com/OpenRSI-Foundation/physics-commons/issues/7493)
studies final-state Schmidt truncation across a cut. A fidelity threshold
there is different from the observable error of BP-SU during an entire
anneal. [Wiersema's variational Monte Carlo study](https://arxiv.org/abs/2609.01719v1),
listed in the problem record, benchmarks a different ansatz on selected
D-Wave problems. Neither comparison supplies a lower bound on the cost of
other methods for the local observables studied here.

## 2. Tree contraction and the range of an exact local approximation

**Tree statement.** With exact arithmetic, refreshed exact environments,
no numerical cutoff of nonzero singular values and no rank truncation,
simple update on a finite tree represents the Trotter state up to a scalar.
BP at order 0 evaluates its normalized projected contractions exactly.
A sufficient bond cap is $2^{\lfloor N/2\rfloor}$, which can be exponential.

**Argument.** Cutting a bond leaves two components. With the cut index open,
one component gives a family of physical vectors $|\phi_\alpha\rangle$.
The corresponding directed norm message has entries proportional to
$\langle\phi_\beta|\phi_\alpha\rangle$. This follows by contracting from
the leaves towards the cut, exactly the BP recursion. The same recursion
with the projectors inserted evaluates each projected weight, with zero
branches treated as zero before normalization. For a two-site gate the
branches on all spectator legs are disjoint. Absorbing the square roots
of their Gram matrices therefore implements the physical inner product
on their supports. The two-site singular value decomposition in that
metric is a Schmidt decomposition across the updated edge. Undoing the
weights on the supports preserves the gated state when all nonzero values
are kept. The Schmidt rank is at most the Hilbert-space dimension of the
smaller side. Induction from the product state proves the statement.
Spin-flip symmetry then gives both conditional identities of Section 1.2.

**Finite-girth statement.** Let $G$ have maximum degree $z$, finite girth
$g$ and $|J_{uv}|\le J_{\max}$. Let $O$ have support in one vertex
$S$ or the endpoints $S$ of one edge. Set
$$
 R=\begin{cases}
 \lfloor(g-2)/2\rfloor &\text{one vertex},\\
 \lfloor(g-3)/2\rfloor &\text{one edge},
 \end{cases}
 \qquad a=\int_0^{t_a}|J(t/t_a)|\,dt .
$$
The induced ball $T=B_R(S)$ is a tree. Evolve the same product initial
state on $G$ and its restriction on $T$, using the continuous-time
Hamiltonian and retaining just the fields and edges within $T$ in the
second evolution. For any $\mu>0$,
$$
 \left|\langle O\rangle_G(t_a)-\langle O\rangle_T(t_a)\right|
 \le 2zJ_{\max}|S|\,\|O\|\,a\,
 \exp\!\left(2(1+e^\mu)zJ_{\max}a-\mu R\right).
$$

**Argument.** Use a breadth-first spanning tree rooted at the site, or
two breadth-first trees rooted at the endpoints joined by their edge.
An extra edge in the ball would close a cycle of length at most $2R+1$
or $2R+2$, respectively, contradicting the girth. Write the Hamiltonian
as the tree and exterior Hamiltonians plus the crossing edges $\partial T$.
Let $O_T(t_a,t)$ be the observable evolved backwards to $t$ by the
tree Hamiltonian. Duhamel's formula, comparing full and decoupled
propagators, bounds the norm difference of the observables at $t=0$ by
$$
 \int_0^{t_a}|J(t/t_a)|
 \sum_{uv\in\partial T,\ u\in T}|J_{uv}|\,
 \|[Z_u,O_T(t_a,t)]\|\,dt .
$$
Indeed the exterior factor commutes with $O_T$ and has norm one on each
crossing interaction. The norm difference bounds the expectation difference.

In the interaction picture of the on-site terms, $Z_v$ becomes a local
norm-one operator $L_v(t)$. This picture preserves both support and norm.
Use backwards interaction time $b=\int_t^{t_a}|J(r/t_a)|\,dr$.
For each $v\in T$, let $c_v(b)$ be the supremum of
$\|[B_v,\widetilde O_T(t_a,t)]\|$ over norm-one operators supported at $v$.
Then $c_v(0)\le 2\|O\|\mathbf1_{v\in S}$. Differentiate the commutator
for fixed $B_v$. The Jacobi identity gives a homogeneous commutator with
the full interaction-picture Hamiltonian, removed by unitary conjugation,
and source terms from the edges $vw$ incident on $v$. For each such source,
$[B_v,L_vL_w]=[B_v,L_v]L_w$ and $\|[B_v,L_v]\|\le2$. The product rule for
its commutator with $\widetilde O_T$ bounds the source by $2(c_v+c_w)$
times the coupling magnitude. Integrating and taking suprema gives
$$
 c_v(b)\le c_v(0)+2J_{\max}\int_0^b
 \left(\deg_T(v)c_v(q)+\sum_{w\sim_T v} c_w(q)\right)dq .
$$
With $A$ the adjacency matrix of $T$, iteration of this nonnegative
inequality bounds $c(b)$ entrywise by
$e^{2zJ_{\max}b}e^{2J_{\max}bA}c(0)$. Interior endpoints of crossing edges
have distance $R$ from $S$. In the matrix exponential, terms of order
$k<R$ vanish there for a source in $S$. The column sums of $A^k$ are at
most $z^k$. Summing over the boundary vertices thus costs at most
$2\|O\||S|e^{2zJ_{\max}b}\sum_{k\ge R}(2zJ_{\max}b)^k/k!$.
Use $\sum_{k\ge R}x^k/k!\le e^{e^\mu x-\mu R}$ for $x\ge0$, allow at most
$z$ crossing edges per boundary vertex and bound the integrand by its
value at $b=a$. This gives the stated inequality. $\square$

For the linear schedule $a=t_a/2$. The estimate is useful only when the
right-hand side is small. In particular, for an edge at $g=4$ the radius
is zero. A large upper bound gives no evidence of a large error. The ball
comparison neither controls the BP iterations on $G$ nor accounts for
bond truncation, Trotter error or the relative normalization in Section 1.2.

## 3. Numerical checks and interpretation

A small message residual is evidence of a numerical BP fixed point for the
specified network and initialization. It does not certify accuracy, uniqueness
or convergence in $\chi$. We apply an explicit residual test to the revised
comparisons in Section 4.3 and a subset of Section 4.2. The other archived
BP sweeps used finite iteration budgets. Their estimates include any
residual iteration error. For instance,
P1, P2A, P2C and P3C allow four norm updates per step, 50 at the end and
35 per conditioned solve, targeting a last change below $10^{-6}$ at readout.
They did not retain a residual for every solve. We label their results as
finite-iteration data and draw no inference requiring convergence from them.

### 3.1 Small-system identities

In `unit_results.json` the maximum entrywise difference between the full and
parity-reduced six-spin circuit correlators is $1.64\times10^{-15}$. On an
eight-spin binary tree at $t_a=2.5$, $h=0.05$, $\chi=16$, the maximum
differences from the circuit are $1.70\times10^{-13}$ (order 0) and
$1.71\times10^{-13}$ (C1). On a square and on $K_{3,3}$, summing the loop
expansion through all edges reproduces the exactly contracted tensor norm
and a two-site projected weight to relative error below $6\times10^{-15}$
in the stored runs.

The distinction between contracting a state and evolving it matters.
On $K_{3,3}$ at $\chi=3,\ t_a=1.5$, $h=0.05$, orders 0, 4, 6, 8, 9 give errors
0.02256, 0.00147, 0.00194, 0.0000165 and $5.72\times10^{-14}$ against
the **exact contraction of that tensor state**. At order 9 the error against
the **circuit** is still 0.02080. The archive's $C_8$ local-ball example is
only a consistency check. Even at its shortest time the upper bound exceeds
the trivial $2\|O\|$ for $O=Z_0Z_1$.

### 3.2 Time discretization

P3A in `p3_results.json` compares the symmetric circuit to unsplit exponential
midpoint evolution (`expm_multiply`, step 0.01). The latter also has finite
time-step error. Here $t_a=6$ with one bimodal draw per graph, and the
errors use all pairs. The second column changes the **unsplit** step to
0.02. The remaining columns change the circuit step.

| Graph | Midpoint 0.02 | $h=0.2$ | $0.1$ | $0.05$ | $0.025$ | $0.0125$ |
|---|---:|---:|---:|---:|---:|---:|
| $4\times4$ cylinder | 4.53e−6 | 0.00929 | 0.00231 | 0.000577 | 0.000143 | 0.0000351 |
| 16-spin cubic, $g=4$ | 3.87e−6 | 0.00773 | 0.00193 | 0.000482 | 0.000120 | 0.0000294 |
| $K_{4,4}$ | 6.99e−6 | 0.00606 | 0.00150 | 0.000372 | 0.0000913 | 0.0000212 |

The roughly fourfold decrease under step halving is consistent with a
second-order method on these examples. These figures are not error bars for
the other graphs. Using identical circuits for BP-SU and the reference keeps
this discretization comparison separate from the algorithmic errors below.

### 3.3 Bond cap and loop order

P3C gives the following finite-iteration C1 means for three bimodal instances
per row. Each row reuses its three coupling draws as $\chi$ changes.

| Graph | $t_a$ | $\chi=2$ | 4 | 8 | 12 | 16 |
|---|---:|---:|---:|---:|---:|---:|
| $4\times4$ cylinder | 4 | 0.3043 | 0.1946 | 0.1956 | 0.1956 | — |
| $4\times4$ cylinder | 8 | 0.4549 | 0.3728 | 0.3454 | 0.3460 | — |
| 16-spin cubic, $g=4$ | 4 | 0.2873 | 0.1178 | 0.1182 | 0.1182 | 0.1182 |
| 16-spin cubic, $g=4$ | 8 | 0.4049 | 0.2451 | 0.1882 | 0.1875 | 0.1876 |

The changes above 8 are small on this grid of parameters. This does not
isolate truncation from BP error or establish an adequate cap on another
graph. The local discarded singular-value weights in these files are
arithmetic means of gate weights within each layer and then over layers.
They are diagnostics, without a global error guarantee.

P3D varies the loop order at $t_a=4$, $\chi=8$ on the first eight edges
in the stored ordering, with four bimodal instances and at most 40 readout
iterations. For example, the $3\times4$ cylinder gives 0.0763, 0.0235,
0.0168 at orders 0, 4, 6. Such a decrease depends on the specific state,
pairs and iteration settings. Section 4.3 checks that dependence explicitly
for the disputed results.

## 4. Finite-size benchmarks

### 4.1 Coupling scale and distribution

The bimodal ensemble is equiprobable $\pm1$. The raw uniform law is uniform
on $a/128$ with integer $1\le |a|\le128$. Its population root-mean-square
(RMS) is $\sqrt{129\cdot257/(6\cdot128^2)}\simeq0.58073$. The matched
uniform law divides by that RMS. Gaussian draws are standard normal.
Matching is in the population, without rescaling individual samples.
Coupling draws use different seeds across ensembles. For the cubic graphs
we reuse the graph list across laws.

These are all-pair C1 means ± SEM at $\chi=8$. The cylinders are open
in the first direction and periodic in the second. Data are from P1A,
P1B and P1C in `p1_results.json` and P3B in `p3_results.json`.

| Graph and schedule | $n$ | $t_a$ | Raw uniform | Bimodal | Matched uniform | Gaussian |
|---|---:|---:|---:|---:|---:|---:|
| $3\times4$ linear | 10 | 2 | 0.0066 ± 0.0009 | 0.0330 ± 0.0019 | 0.0276 ± 0.0046 | 0.0181 ± 0.0029 |
| $3\times4$ linear | 10 | 4 | 0.0472 ± 0.0053 | 0.1643 ± 0.0087 | 0.1229 ± 0.0169 | 0.0785 ± 0.0077 |
| $3\times4$ linear | 10 | 6 | 0.0855 ± 0.0088 | 0.2060 ± 0.0177 | 0.1767 ± 0.0219 | 0.1255 ± 0.0124 |
| $3\times4$ linear | 10 | 8 | 0.1186 ± 0.0127 | 0.2298 ± 0.0215 | 0.2189 ± 0.0289 | 0.1596 ± 0.0181 |
| $4\times4$ linear | 6 | 4 | 0.0489 ± 0.0102 | 0.1788 ± 0.0106 | 0.1498 ± 0.0135 | 0.0948 ± 0.0130 |
| $4\times4$ linear | 6 | 8 | 0.1214 ± 0.0253 | 0.2609 ± 0.0198 | 0.2523 ± 0.0263 | 0.1856 ± 0.0172 |
| Cubic $N=16,g=4$ linear | 8 | 4 | 0.0179 ± 0.0052 | 0.1265 ± 0.0062 | 0.0692 ± 0.0148 | 0.0413 ± 0.0088 |
| Cubic $N=16,g=4$ linear | 8 | 8 | 0.0565 ± 0.0098 | 0.2189 ± 0.0066 | 0.1581 ± 0.0245 | 0.1042 ± 0.0193 |
| $3\times4$ quadratic | 8 | 4 | — | 0.0211 ± 0.0014 | 0.0135 ± 0.0030 | 0.0045 ± 0.0008 |
| $3\times4$ quadratic | 8 | 8 | — | 0.1097 ± 0.0091 | 0.0597 ± 0.0107 | 0.0243 ± 0.0044 |

For example, at $t_a=4$ on the smaller linear cylinder, replacing the raw
uniform mean by the matched mean closes 64.6% of the observed gap to
bimodal, calculated before rounding as
$(\bar E_\text{matched}-\bar E_\text{raw})/(\bar E_\text{bimodal}-\bar E_\text{raw})$. This is a
descriptive contrast across samples. The ordering of the last three sample
means persists here, although several differences are small compared with
the SEMs. These measurements alone do not identify a causal share, a
loop-weight law or a role for ground-state degeneracy.

### 4.2 Graphs grouped by girth

P2A holds $N=16$, degree 3 and $\chi=8$ fixed. For $g=3,4,5$ it samples
eight connected simple regular graphs by rejection at each specified girth,
with one coupling realization per graph. For $g=6$ it uses eight draws on
the **same** generalized Petersen graph $GP(8,3)$. The seed at a given
instance index is reused across groups. The table shows the mean edge
error with the all-pair C1 mean in parentheses, using the four-place
archive `p2.log` and `p2a_parsed.json`. We make no fit between the sampled
times.

| Couplings | $g$ | $t_a=2$ | $t_a=4$ | $t_a=6$ | $t_a=8$ |
|---|---:|---:|---:|---:|---:|
| Bimodal | 3 | 0.0535 (0.0609) | 0.1349 (0.1701) | 0.1662 (0.2195) | 0.1801 (0.2423) |
| Bimodal | 4 | 0.0203 (0.0235) | 0.1160 (0.1368) | 0.1638 (0.1916) | 0.1836 (0.2122) |
| Bimodal | 5 | 0.0032 (0.0045) | 0.0616 (0.0791) | 0.1213 (0.1488) | 0.1549 (0.1870) |
| Bimodal | 6 | 0.0006 (0.0029) | 0.0394 (0.0561) | 0.1041 (0.1285) | 0.1402 (0.1720) |
| Gaussian | 3 | 0.0413 (0.0445) | 0.0718 (0.0799) | 0.0739 (0.0947) | 0.0861 (0.1180) |
| Gaussian | 4 | 0.0078 (0.0081) | 0.0505 (0.0533) | 0.0807 (0.0892) | 0.1044 (0.1216) |
| Gaussian | 5 | 0.0014 (0.0018) | 0.0203 (0.0254) | 0.0435 (0.0563) | 0.0626 (0.0869) |
| Gaussian | 6 | 0.0006 (0.0012) | 0.0190 (0.0237) | 0.0489 (0.0618) | 0.0694 (0.0940) |

At a target **mean edge error below 5%** for bimodal samples, groups
4–6 meet the target at time 2, only group 6 does at time 4, and none does
at 6 or 8. At time 4 even group 6 misses the same target on all pairs.
The ordering by girth is not strict throughout, as the Gaussian rows
at time 6 illustrate. Cycle counts, distances and the selection of
specific graphs can also affect these comparisons.

**Readout check.** We repeated all 32 bimodal instances at $t_a=2$,
keeping the P2A evolution settings. The original readout reproduces
the logged C1 means, C1 SEMs and edge means at the displayed precision.
Replacing it on the same tensors by the damped readout of Section 4.3
changes each mean edge error by less than $1.1\times10^{-8}$.
Across the 480 damped one-spin solves the maximum undamped residual
was $1.27\times10^{-9}$. The following means ± SEM use eight draws
per row (`girth_check.json`).

| Girth | Edge error | All-pair C1 error |
|---:|---:|---:|
| 3 | 0.053516 ± 0.004260 | 0.060943 ± 0.005314 |
| 4 | 0.020341 ± 0.002730 | 0.023529 ± 0.003424 |
| 5 | 0.003210 ± 0.000237 | 0.004493 ± 0.000286 |
| 6 | 0.000630 ± 0.000021 | 0.002916 ± 0.000013 |

This check addresses readout convergence at the shortest P2A time only.

P2C in `p2bc_results.json` uses one named girth-6 graph and one sampled
girth-4 cubic graph at each $N$. At $t_a=2$ and $\chi=8$ the respective
bimodal edge means are 0.0007 vs 0.0212 (Heawood, $N=14,n=4$),
0.0005 vs 0.0197 (Pappus, $N=18,n=3$), and 0.0005 vs 0.0185
(Desargues, $N=20,n=2$). Variation within each group here is over
coupling draws only.

### 4.3 Matched bond caps and convergence of the biclique readout

This section replaces the original P2B comparison. We withdraw the
tenfold contrast, the interpretation as a biclique-specific breakdown
and the general short-time overshoot claim. The earlier contrast compared
$\chi=3$ on $K_{6,6}$ with $\chi=4$ on its control. We also withdraw
the earlier claim of multiple BP fixed points and the interpretation
of large-$t_a$ saturation as a symmetry-breaking transition.
A converged solution of a network with projectors inserted does not
establish symmetry breaking in the unconditioned state.

**Design.** The principal comparison is between two 12-spin bipartite
graphs of girth 4. The control `BIP12_d4_g4` connects $i$ to
$6+((i+k)\bmod 6)$ for $i=0,\ldots,5$ and $k=0,\ldots,3$. It has
degree 4 and 27 four-cycles, versus degree 6 and 225 four-cycles on
$K_{6,6}$. Matching the bond cap removes one confound. Degree, number
of couplings, loop counts and computational cost still differ.
We use the original coupling generator with seeds $70000+61i$
(bimodal) and $77000+61i$ (Gaussian), beginning at $i=0$. We reuse
couplings across caps **within** each graph. The different edge lists
prevent identifying the graphs with one common disorder realization.
For C1 at $t_a=3.5$ we use the original five $K_{6,6}$ indices on both
graphs, including only the first five of the former six control draws.
For the $t_a=1.5$ loop test and the $K_{5,5}$ correction we use the first
four indices and the original six pairs chosen by cycling through distance
groups (`pick_pairs`, seed $90+N$). These are sampled-pair errors.

**Readout test.** Use the original evolution budget of at most five
norm sweeps after each $ZZ$ layer (target $10^{-6}$). After evolution
allow the original 60 norm sweeps and, if needed, up to 540 further
sweeps to reach a last change below $10^{-11}$. This final refinement
changes the initial messages for readout and leaves the tensors fixed.
These budgets are separate from the conditioned solves.
Start each one-spin solve from the final norm messages and each two-spin
solve from its one-spin solution. Let $F$ be a simultaneous, trace-normalized
BP update. At readout we use $M'=(M+F(M))/2$. Track
$$
 d=\max_e\|M'_e-M_e\|_F,\qquad
 r=\max_e\|F(M')_e-M'_e\|_F
$$
over directed edges, using the Frobenius norm. The first quantity is
the last damped change.
The second is evaluated with an **extra undamped update** on a copy of
the returned messages. We require $d<10^{-9}$ and $r<10^{-8}$, with a
safety cap of 6000 iterations per solve. A failed test stops the calculation
of a revised cell. Maxima include every conditioned solve, including the
one-spin starts. At orders 0 and 4 each pair of estimates therefore has
one shared convergence record.

The revised blocks in `p2bc_results.json` give the vectors in pair order,
coupling seeds, per-solve residuals and separate layer and final norm
diagnostics. The original square-root implementation evaluates $r$
throughout.
`batched_bp.py` speeds up equal-size readout updates on the comparison
graphs by contracting an incoming message directly between ket and bra.
This is the same contraction as absorbing a square root on each side.
`run_p2bc.py --reference` uses the original update throughout. We checked
the first bimodal $K_{6,6}$ draw at $\chi=3,4$ with this option for
C1 at $t_a=3.5$ and both loop orders at $t_a=1.5$. The maximum absolute
difference from the batched readout over all those correlators was
below $2.1\times10^{-13}$ (`audit_results.py --compare-readouts`).

![C1 errors peak at cap 3 on both graphs. Tighter layer solves lower the peak on K6,6. The mean loop correction changes sign between caps 3 and 4 on K6,6. Two K5,5 draws increase and two decrease.](bp_checks.png)

**Figure 1.** A and B compare the same instances on the same scale,
with different norm updates during evolution. A, C and D retain the
five-sweep layer budget. All four panels use the revised readout.
Bars show one SEM, computed on within-draw differences in C. In A–C
the series are slightly offset horizontally for visibility. Lines
join discrete settings. In D each thin line follows one labeled seed.

#### C1 at $t_a=3.5$ with bimodal couplings

Each mean ± SEM uses five draws. The first-draw column gives seed 70000.
The last two columns distinguish the largest readout residual from the
largest last change within the fixed-budget norm updates during evolution.
Each 12-spin case uses all 66 pairs. We also include the two remaining
regular-graph controls at $\chi=4$. These are single girth-4 graphs
with five coupling draws each. `RRG12_d3_g4` has two four-cycles,
and `RRG16_d4_g4` has eighteen and uses all 120 pairs.

| Graph | $\chi$ | First draw | Mean C1 ± SEM | Max readout $r$ | Max layer change |
|---|---:|---:|---:|---:|---:|
| $K_{6,6}$ | 2 | 0.1733 | 0.2225 ± 0.0138 | 1.82e−9 | 1.33e−4 |
| `BIP12_d4_g4` | 2 | 0.2299 | 0.2216 ± 0.0158 | 1.80e−9 | 2.01e−6 |
| $K_{6,6}$ | 3 | 1.1164 | 1.1274 ± 0.0031 | 1.67e−9 | 8.55e−2 |
| `BIP12_d4_g4` | 3 | 0.4891 | 0.4080 ± 0.0795 | 2.07e−9 | 1.68e−4 |
| $K_{6,6}$ | 4 | 0.1885 | 0.1801 ± 0.0026 | 1.60e−9 | 4.68e−6 |
| `BIP12_d4_g4` | 4 | 0.1204 | 0.1196 ± 0.0106 | 1.61e−9 | 9.91e−7 |
| `RRG12_d3_g4` | 4 | 0.1101 | 0.1168 ± 0.0039 | 1.56e−9 | 9.70e−7 |
| `RRG16_d4_g4` | 4 | 0.0827 | 0.0979 ± 0.0088 | 1.57e−9 | 1.01e−6 |

For $K_{6,6}$ and `BIP12_d4_g4` at $\chi=4$, the ratio of means
is about 1.51. At 2 the sample means are close.
At 3 both graphs give larger errors than at 2 or 4, especially
$K_{6,6}$. This describes cap sensitivity of the **whole protocol**.
For example, at $\chi=3$ a five-sweep evolution update on $K_{6,6}$ ends
with a change of 0.0855. Convergence at readout does not undo earlier
evolution errors.

For the first control draw at $\chi=3$ we reproduced C1 = 0.4540 with
the original settings. The last norm change after 60 sweeps was
$2.48\times10^{-8}$ and the largest last change after 45 undamped
conditioned updates was **0.0184**. With 116 final norm sweeps in total
and the damped readout above (up to 2278 iterations actually used), C1 is
0.4891. The original-budget check is saved in `before_norm_refinement`
for that draw in block `c1`.

**Sensitivity to the norm updates.** We also repeated the two 12-spin
comparisons with damping 0.5 in the norm solves after each $ZZ$ layer.
The layer target is $d<10^{-9}$, the final norm target is $d<10^{-11}$,
and both require $r<10^{-8}$ with at most 6000 sweeps per solve. The
gate order, bond caps, draws and conditioned readout are unchanged.
We batch updates when the virtual bonds have equal dimensions and
check every residual with the original update. We refresh the norm
messages after each layer of two-site gates, without a full solve
between individual gates.

At $\chi=3$, the C1 mean ± SEM over the five $K_{6,6}$ draws falls
from 1.1274 ± 0.0031 to **0.6275 ± 0.0172**. The error falls on each
draw. The control changes from 0.4080 ± 0.0795 to **0.3766 ± 0.0692**.
The first draws give 0.6899 and 0.4491, respectively. One $K_{6,6}$
layer required 2893 sweeps. Thus the size of the peak at $\chi=3$
depends on the BP settings during evolution as well as on the cap.
As a check on the change of implementation, we repeated that first
$K_{6,6}$ draw with the original square-root update for both evolution
and readout, keeping the tighter tolerances and damping. All 66
correlations agreed with the batched calculation to within
$4.5\times10^{-14}$ (`run_layer_check.py --check layer_check.json --compare-first`).

At $\chi=2$ and 4 the largest absolute changes in individual C1 errors
over the two graphs are $1.75\times10^{-5}$ and $2.96\times10^{-8}$,
respectively. At both caps all four-place means and SEMs are unchanged.
In `layer_check.json`, across the 30 repeated evolutions, the maximum
undamped residual is $1.99\times10^{-9}$ for the 1080 norm solves and
$1.97\times10^{-9}$ for the 330 readout solves.

#### Six-pair loop readout at $t_a=1.5$

The table uses the same four draws across caps and loop orders within
each graph and coupling law. The errors $E_\ell$ use the exact circuit
as reference. The last column is the **paired** difference
$\Delta=E_4-E_0$ calculated on each draw before taking a mean and SEM.
Positive values mean that including four-cycles made the estimate worse.
The six pairs are fixed within each graph and differ between graphs.

| Couplings | Graph | $\chi$ | $E_0$ ± SEM | $E_4$ ± SEM | $\Delta$ ± SEM |
|---|---|---:|---:|---:|---:|
| Bimodal | $K_{6,6}$ | 2 | 0.07859 ± 0.01393 | 0.08545 ± 0.01713 | +0.00686 ± 0.00570 |
| Bimodal | `BIP12_d4_g4` | 2 | 0.06730 ± 0.01697 | 0.07481 ± 0.01616 | +0.00751 ± 0.00240 |
| Bimodal | $K_{6,6}$ | 3 | 0.02506 ± 0.00437 | 0.03511 ± 0.00765 | +0.01005 ± 0.00507 |
| Bimodal | `BIP12_d4_g4` | 3 | 0.01884 ± 0.00082 | 0.02623 ± 0.00319 | +0.00739 ± 0.00268 |
| Bimodal | $K_{6,6}$ | 4 | 0.01651 ± 0.00244 | 0.00638 ± 0.00149 | −0.01013 ± 0.00371 |
| Bimodal | `BIP12_d4_g4` | 4 | 0.01206 ± 0.00115 | 0.00180 ± 0.00023 | −0.01026 ± 0.00118 |
| Bimodal | `RRG12_d3_g4` | 4 | 0.00197 ± 0.00019 | 0.00120 ± 0.00012 | −0.00077 ± 0.00015 |
| Bimodal | `RRG16_d4_g4` | 4 | 0.00588 ± 0.00183 | 0.00071 ± 0.00009 | −0.00517 ± 0.00184 |
| Gaussian | $K_{6,6}$ | 2 | 0.07794 ± 0.01918 | 0.07916 ± 0.02087 | +0.00122 ± 0.00666 |
| Gaussian | `BIP12_d4_g4` | 2 | 0.04584 ± 0.00421 | 0.04509 ± 0.00420 | −0.00075 ± 0.00105 |
| Gaussian | $K_{6,6}$ | 3 | 0.05015 ± 0.01047 | 0.06109 ± 0.01366 | +0.01093 ± 0.00361 |
| Gaussian | `BIP12_d4_g4` | 3 | 0.03685 ± 0.01120 | 0.03548 ± 0.01064 | −0.00138 ± 0.00080 |
| Gaussian | $K_{6,6}$ | 4 | 0.01943 ± 0.00248 | 0.00448 ± 0.00103 | −0.01495 ± 0.00215 |
| Gaussian | `BIP12_d4_g4` | 4 | 0.00862 ± 0.00305 | 0.00091 ± 0.00047 | −0.00771 ± 0.00261 |
| Gaussian | `RRG12_d3_g4` | 4 | 0.00110 ± 0.00043 | 0.00061 ± 0.00024 | −0.00049 ± 0.00048 |
| Gaussian | `RRG16_d4_g4` | 4 | 0.00505 ± 0.00175 | 0.00043 ± 0.00009 | −0.00461 ± 0.00168 |

For the first bimodal $K_{6,6}$ draw, $E_0\to E_4$ is
$0.03129\to0.05443$ at $\chi=3$ and $0.01338\to0.01035$ at $\chi=4$.
The respective numbers of increases are three and zero out of four.
On `BIP12_d4_g4` they are four and zero. The increase in the mean at 3
is therefore sensitive to the bond cap and occurs on both graphs.
For Gaussian couplings $K_{6,6}$ again has an increase at 3 and a
decrease at 4, this time for each draw. The Gaussian control has
a small negative mean change at 3. At $\chi=4$, order 4 reduces the
error on every draw of $K_{6,6}$ and `BIP12_d4_g4` under both laws.
The other regular graphs also show a decrease in each sample mean
at 4, though only two of four Gaussian draws improve on `RRG12_d3_g4`.

Across this table the largest readout residual is $1.53\times10^{-9}$
and the largest last change during the layer updates is $5.301\times10^{-6}$.

#### Convergence on $K_{5,5}$ at $t_a=5$

With $\chi=4$ and $\pm1$ couplings we used the same four realizations as
the original loop column. The fixed zero-based pairs are
$(1,3),(2,6),(2,8),(3,4),(3,5),(6,8)$. There are four single-spin
solves and twelve two-spin solves per instance. **For $n=4$ the
corrected mean errors ± SEM are
0.6297 ± 0.3113 at order 0 and 0.6566 ± 0.3045 at order 4.** The maximum
last change is $9.99\times10^{-10}$ and the maximum undamped residual is
$2.33\times10^{-9}$ across all 64 solves. The paired mean change
$\Delta=E_4-E_0$ is **+0.02695 ± 0.04835**. Two errors decrease and
two increase. This small sample does not resolve a systematic worsening.

| Seed | $E_0$ | $E_4$ | $\Delta$ | Max iterations | Max $d$ | Max $r$ | Old last change |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 70000 | 0.132202 | 0.055912 | −0.076291 | 187 | 9.67e−10 | 1.73e−9 | 0.00321 |
| 70061 | 0.064869 | 0.220055 | +0.155186 | 227 | 9.77e−10 | 2.33e−9 | 0.30643 |
| 70122 | 1.034299 | 1.066669 | +0.032370 | 1272 | 9.99e−10 | 2.05e−9 | 0.71995 |
| 70183 | 1.287305 | 1.283835 | −0.003469 | 168 | 9.89e−10 | 1.90e−9 | 0.00832 |

The old column gives the largest last change after at most 45 undamped
iterations. All four exceeded the old $10^{-6}$ tolerance. We exclude those
readouts from the revised estimates. With damping 0.5 and a 600-iteration
cap, the means and SEMs over the same four draws round to the corrected
values above, but the largest $d$ is $3.15\times10^{-5}$ and the
largest $r$ is $5.78\times10^{-5}$.
Allowing the slow solve to run to tolerance changes the order-4 mean by
less than $5\times10^{-7}$. The old and capped diagnostics are stored under
`superseded_45_steps` and `capped_600` in block `k55`.

Large errors remain possible after convergence. For seed 70122, for
example, $C_{3,5}=-0.85270$ in the circuit, while both orders give
approximately $+0.999999$. The maximum norm-message changes at an
intermediate layer and in the final norm solve are $4.01\times10^{-6}$
and $8.27\times10^{-12}$ or less, respectively, on these four evolutions.

We checked these four draws again with a tighter evolution budget
(block `tight`). We ran up to 600 undamped norm sweeps after each
$ZZ$ layer, targeting $10^{-10}$, and up to 600 at the end targeting
$10^{-11}$. The largest last changes were $9.98\times10^{-11}$ and
$8.01\times10^{-12}$, respectively. We kept the same damped readout
criterion, with maximum $r=2.33\times10^{-9}$. Relative to the main
estimates, the order-0 mean shifted by $-6.95\times10^{-7}$ and the
order-4 mean by $+1.65\times10^{-7}$. The four-place means and SEMs
are unchanged.

As a separate readout check (block `tolerance`), we kept the original
evolution and used the batched solver with $d<10^{-11}$. Over the same
64 solves, the longest run took 1586 sweeps. The largest $d$ and $r$
were $9.98\times10^{-12}$ and $2.29\times10^{-11}$, respectively.
Each mean changed by less than $4\times10^{-10}$ relative to the main
unbatched readout. These comparisons check stability under the stated
changes, without ruling out dependence on the starting messages.

### 4.4 Evolution, readout and system size

Let $C^T$ be the normalized, exactly contracted correlator matrix of the
evolved tensor state, $C^B$ the chosen BP estimate and $R$ the reference
circuit. Then $E_P(C^T,R)$ isolates evolution error and
$E_P(C^B,C^T)$ isolates readout error on that state. They have different
denominators, and the underlying error vectors can cancel. We do not
subtract these norms or treat either as a lower bound on the total error.

P1A allows this check on the $3\times4$ cylinder at $\chi=8$ with
bimodal couplings. The first two error columns use all pairs and ten
instances. The last two use the same six pairs and the first six instances
of that sweep. The columns report means, with the readout columns measured
against the exact tensor contraction.

| $t_a$ | Evolution | C1 readout | Order-0 readout | Order-4 readout |
|---:|---:|---:|---:|---:|
| 2 | 0.00007 | 0.0331 | 0.0281 | 0.0042 |
| 4 | 0.01107 | 0.1671 | 0.1334 | 0.0448 |
| 6 | 0.04897 | 0.2146 | 0.1968 | 0.0969 |
| 8 | 0.02926 | 0.2413 | 0.1984 | 0.1080 |

Although the evolution error grows between times 4 and 6, the C1 readout
error is larger at both times. These data do not imply a crossover to
dominant evolution error at long times.

P3E reaches $N=20$ on the $4\times5$ cylinder. For two bimodal draws at
$\chi=8$, C1 against the circuit is 0.0251 ± 0.0014, 0.1380 ± 0.0034
and 0.1881 ± 0.0068 at times 2, 4 and 6. Beyond the reference sizes,
P3F records **internal differences only**. For example, at $N=64$,
$t_a=4$, $\chi=8$, the mean relative difference between order 0 and order
$\min(g,6)$, normalized by the latter on the first six edges, is 0.0087
for the sampled cubic graphs ($n=2$), 0.0486 on the $8\times8$ cylinder
($n=1$) and 0.0056 on the periodic diamond graph ($n=1$). Two estimates
can agree while both are inaccurate. These values cannot certify how the
true error scales with size or dimension.

## 5. Scope

The relevant thresholds here are for specified estimators, schedules,
pair sets, time steps and samples. Reaching a target on average does
not guarantee it on each graph or each edge. The time unit and schedules
differ from processor benchmarks. The samples are small, several
comparisons reuse one graph, and bond caps need not give monotonically
improving estimates. An individual site tensor at degree $z$ can already
have $2\chi^z$ entries even at fixed $\chi$. Equal caps do not imply
equal resources.

The local-tree argument controls absolute error between exact evolutions
for one site or edge. Relating it to iterative loopy BP, determining how
accurate alternative contractions or variational families would be on
these inputs, and establishing the cost of achieving a given accuracy
as $N$ grows all remain open. A large BP error supplies no classical
hardness result.

## 6. Reproduction

From this folder, with NumPy and SciPy installed, the following commands
run the small checks, audit the stored P2B statistics against full-state
references, then regenerate the primary comparisons and check the new
file.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 BLIS_NUM_THREADS=1
python3 verify_pc002932.py
python3 audit_results.py --full-state
python3 run_p2bc.py --block k55 --block c1 --block loops
python3 audit_results.py --input rerun/p2bc_results.json
```

See [README.md](README.md) for individual commands, additional controls,
the original update option, and the locations of the other data and
their generating scripts.
