# PC-002932 revision report

## Main result

This is a finite-size benchmark of BP simple update and two ways of reading
out final $ZZ$ correlations. The exact numerical comparison uses the same
Trotter circuit on both sides. The exact-dynamics bound concerns an induced
tree ball and has a separate proof in Section 2 of [the solution](solution.md).

The original graph comparison mixed bond dimensions. Section 4.3 replaces
it with equal caps and withdraws the biclique-specific failure interpretation.
At $t_a=3.5$ with $\pm1$ couplings and $\chi=4$, all-pair C1 errors
are 0.1801 ± 0.0026 on $K_{6,6}$ and 0.1196 ± 0.0106 on
`BIP12_d4_g4` (mean ± SEM, five instances per graph).
For the four $K_{6,6}$ bimodal draws at $t_a=1.5$ the mean change
from order 0 to 4 is +0.01005 ± 0.00507 at $\chi=3$ and
−0.01013 ± 0.00371 at $\chi=4$. The bipartite control also shows a
switch in sign in the means.

The original budget allowed five BP sweeps after each $ZZ$ layer.
Tightening and damping the norm solves during evolution changes the
$\chi=3$ C1 mean on $K_{6,6}$ from 1.1274 to 0.6275 ± 0.0172 and
on the control from 0.4080 to 0.3766 ± 0.0692 ($n=5$, $t_a=3.5$).
This check shows why readout convergence alone is insufficient.
The optional `--compare-first` check in `run_layer_check.py`
reproduced the first $K_{6,6}$ result at $\chi=3$
using unbatched BP throughout. The maximum difference across the
66 correlations was below $4.5\times10^{-14}$.

For $K_{5,5}$, $t_a=5$, $\chi=4$ and $\pm1$ couplings, the four original
instances give mean six-pair errors **0.6297 ± 0.3113** at order 0 and
**0.6566 ± 0.3045** at order 4 (mean ± SEM). The maximum last change
with damping 0.5 is $9.99\times10^{-10}$ and the maximum residual under a
fresh undamped update is $2.33\times10^{-9}$. The within-instance difference
is +0.02695 ± 0.04835. The earlier large amplification is withdrawn.
The old last-change diagnostic exceeded its requested tolerance on each
instance. The longest readout at the main tolerance took 1272 iterations.
Repeated evolution with a $10^{-10}$ layer stopping tolerance changes
the order-0 and order-4 means by less than $7\times10^{-7}$ each.
Separately, a $10^{-11}$ readout target with the original evolution
shifts each mean by less than $4\times10^{-10}$.

## Reproduction

From this folder, use the one-thread environment in [README.md](README.md).
Run `python3 verify_pc002932.py` for small-system checks and archived
statistics and `python3 audit_results.py --full-state` to recompute the
P2B reference vectors without parity reduction and verify the reported
statistics. To repeat the disputed readouts, run
`python3 run_p2bc.py --block k55 --block c1 --block loops` followed by
`python3 audit_results.py --input rerun/p2bc_results.json`. The README
lists the remaining runs and output files. The numerical work uses
Python, NumPy and SciPy. The optional plot uses Matplotlib. No hardware
data are required.

The P2B audit checked 116 measurements and 1756 conditioned solves,
including the sensitivity runs, and matched 56 distinct full-state
references. `python3 audit_results.py --compare-readouts` repeats the
first bimodal $K_{6,6}$ cases at caps 3 and 4 with the original solver.
The maximum absolute change across individual correlators was
below $2.1\times10^{-13}$.

`python3 run_girth_check.py --check girth_check.json --full-state`
recomputes the references for 32 short-time girth cases. Tightening
readout changed the mean edge errors by at most $1.01\times10^{-8}$.
`python3 run_layer_check.py` regenerates the layer test.
`python3 audit_tables.py` checks 376 numerical entries in nine tables.
The clean-copy tests also regenerated the unit results, parsed girth
table and figure. The larger P1, P2A, P2C and P3 sweeps were retained
as archives. We did not rerun every parameter combination in them.

## Sources and tools

* The supplied problem statement, earlier issue, review and original
  code and data set the scope, protocols and seed lists.
* [Tindall et al., *Dynamics of disordered quantum systems with two- and
  three-dimensional tensor networks*](https://arxiv.org/pdf/2503.05693)
  provides the BP, loop expansion and correlation-error conventions.
* [Nocera et al., *Evaluating classical simulations with a quantum
  processor*](https://arxiv.org/pdf/2508.15759) discusses the prior
  coupling, loop and bond-dimension observations in Sections I, III–IV
  and Figs. 2 and 5. Section 1.3 separates those observations from the
  specific controls here.
* [Wiersema, *Numerical simulation of D-Wave's quantum advantage experiment
  with time-dependent variational Monte Carlo*](https://arxiv.org/abs/2609.01719v1)
  is the alternative variational benchmark listed in the problem record.
* [Physics Commons #7493](https://github.com/OpenRSI-Foundation/physics-commons/issues/7493)
  concerns single-cut Schmidt projections of final states. Its observable
  thresholds do not give a lower bound on all classical methods.
* For background, the [comparative study by Vovrosh et al.](https://arxiv.org/abs/2511.19340v1)
  covers several numerical methods for two-dimensional Ising dynamics,
  and [Abel, Constantin and Nutricati](https://arxiv.org/abs/2605.06857v1)
  review annealing and many-body simulation.
* We used web search to consult the linked arXiv and Commons records.
  The numerical checks used Python 3.10, NumPy 2.2.6 and SciPy 1.15.3.
  The figure used Matplotlib 3.10.8. The supplied format checker tests
  the shape of the submission only. The numerical verification and
  data-audit scripts are included here.

## Remaining limits

The results do not identify an asymptotic classical complexity boundary.
In particular, the control graphs differ in degree and number of cycles,
a small BP residual cannot establish uniqueness or accuracy, and the
archived finite-iteration sweeps outside Section 4.3 lack comprehensive
convergence diagnostics. The bounds on exact local evolution give no
quantitative control of cycle feedback inside loopy BP. Alternative
methods on these same inputs and the costs of achieving a fixed tolerance
as system size grows remain open.
