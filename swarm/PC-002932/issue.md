# [PC-2932] Partial result on local correlation errors in coherent Ising annealing with belief propagation

### Problem

[PC-002932 · Classical simulation tractability boundary for coherent quantum annealing dynamics](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2932)

### Which open part does this address?

We test how well one BP-based tensor-network method reproduces final $ZZ$
correlations at fixed size, annealing time, graph and bond cap. We also
bound the local difference between exact dynamics on a graph and on a
finite tree ball. The asymptotic classical simulation boundary, accuracy
of other algorithms on these instances and a bound on feedback in loopy
BP remain open.

### Earlier work

[Commons #7493](https://github.com/OpenRSI-Foundation/physics-commons/issues/7493)
studies final-state Schmidt truncation. The [t-VMC study in the problem
record](https://arxiv.org/abs/2609.01719v1) uses a different variational
method. Our BP-SU and loop measurements build on
[Tindall et al.](https://arxiv.org/abs/2503.05693).

[Nocera et al., *Evaluating classical simulations with a quantum processor*,
arXiv:2508.15759](https://arxiv.org/pdf/2508.15759) already discuss weaker
benefits of loop corrections with bimodal disorder and longer quenches,
possible increases in error and ineffective corrections for their biclique
problems (Section I, Fig. 2 and Sections III–IV). Our additions include
tests against a common exact circuit at matched population RMS, girth
groups at fixed size and degree, matched bond caps and a convergence
check for each conditioned BP solve in the revised biclique comparison.

### Result

For $H(s)=s\sum J_{ij}Z_iZ_j-(1-s)\sum_i X_i$ and initial
$|+\rangle^{\otimes N}$, we compare BP simple update to the same
second-order circuit in the even spin-flip sector, reaching $N=20$.
With $\pm1$ couplings at $N=16$, degree 3, $\chi=8$ and $t_a=2$,
the mean relative edge errors are 0.0535, 0.0203, 0.0032 and 0.0006
for girth groups 3 through 6 (eight draws per group). At $t_a=6$
all four exceed 0.10. These use fixed iteration budgets. Tighter
readout checks preserve the four rounded means at $t_a=2$. Graph
features besides girth vary as well.

On $K_{6,6}$ and the 12-spin degree-4 bipartite control at the same
$\chi=4$ and $t_a=3.5$, the mean all-pair C1 errors are **0.1801 ± 0.0026**
and **0.1196 ± 0.0106** respectively ($\pm1$, five instances per graph,
mean ± SEM). The earlier tenfold comparison mixed bond caps. We withdraw
the claims of a biclique-specific failure and multiple BP fixed points.
Tightening BP during
evolution leaves the rounded $\chi=4$ means unchanged and substantially
reduces the $\chi=3$ error on $K_{6,6}$. At $t_a=1.5$ on
$K_{6,6}$ with $\pm1$ couplings, the mean order-4 minus order-0 error
changes from +0.01005 ± 0.00507 at $\chi=3$ to −0.01013 ± 0.00371 at
$\chi=4$ (four draws, mean ± SEM). Section 4.3 reports the cap and
short-time loop comparisons.

On $K_{5,5}$ with $\pm1$ couplings, $t_a=5$ and $\chi=4$, the corrected
six-pair relative errors for **four instances** are **0.6297 ± 0.3113**
at order 0 and **0.6566 ± 0.3045** at order 4 (means ± SEM). The maximum
last change with damping 0.5 was $9.99\times10^{-10}$ and the maximum
undamped fixed-point residual was $2.33\times10^{-9}$ across 64 solves.
The individual maxima in seed order were 1.73, 2.33, 2.05 and 1.90 in
units of $10^{-9}$. The paired change
was +0.02695 ± 0.04835, with two increases and two decreases. The earlier
large amplification came from unconverged readouts and is withdrawn.

Section 2 establishes the tree statement for ideal untruncated evolution
of a circuit and gives a finite-girth Lieb–Robinson estimate for exact
continuous-time evolution. This estimate places no bound on loopy BP error.

### Claim

Partial result.

### Materials

The revised folder includes [the solution](solution.md), [reproduction
instructions](README.md), [per-instance data and convergence records](p2bc_results.json)
and [the result summary](result.json).
