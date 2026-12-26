# PC-002932 • Reproducing the BP-SU benchmarks

[Solution](solution.md) · [Revised issue](issue.md) · [Review response](RESPONSE.md) · [Result](result.json)

This partial result concerns finite-size errors of one classical
simulation method for coherent transverse-field Ising annealing.
The reference for the numerical comparisons is the identical Trotter
circuit evaluated in the even spin-flip sector. The finite-tree bound in
Section 2 concerns exact continuous-time dynamics. The asymptotic
classical complexity boundary remains open.

## Corrected measurements

Section 4.3 supersedes the former mixed-cap comparison and the claim
of a biclique-specific failure. C1 and the two-site loop readout are
different estimators. C1 uses all pairs and the loop test uses the
original six distance-stratified pairs per graph.

**$K_{6,6}$ and `BIP12_d4_g4`, $\pm1$, $t_a=3.5$, $\chi=4$, $n=5$
per graph.** Their respective all-pair C1 errors are **0.1801 ± 0.0026**
and **0.1196 ± 0.0106** (means ± SEM). The comparison uses the same
five seed indices and the same readout test. Degree and cycle counts
differ, so these numbers do not isolate a topology effect.

**Loop orders at $t_a=1.5$.** On $K_{6,6}$ with $\pm1$ couplings the
mean paired change $E_4-E_0$ is +0.01005 ± 0.00507 at $\chi=3$ and
−0.01013 ± 0.00371 at $\chi=4$ ($n=4$, mean ± SEM). The degree-4
bipartite control also changes sign. The short-time increase depends
on the cap.

**$K_{5,5}$, $\pm1$, $t_a=5$, $\chi=4$, $n=4$ instances.** The mean
relative errors ± SEM are **0.6297 ± 0.3113** at order 0 and
**0.6566 ± 0.3045** at order 4. The maximum last change with damping
0.5 was $9.99\times10^{-10}$. The maximum residual under another
undamped BP update was $2.33\times10^{-9}$ (individual maxima
1.73, 2.33, 2.05 and 1.90 in units of $10^{-9}$). The paired change
is +0.02695 ± 0.04835. Two instances increased and two decreased.
The original 45-iteration readouts missed tolerance on all four. The
slowest damped solve required 1272 iterations for the revised tolerance.

The qualitative warnings about loop corrections for bimodal couplings,
longer quenches and bicliques have precedent in [Nocera et al.,
arXiv:2508.15759](https://arxiv.org/pdf/2508.15759). Section 1.3 describes
the additional comparisons here, including population-RMS matching and
fixed-size, fixed-degree girth groups.

## Running the checks

Run commands from this directory with Python 3.10, NumPy and SciPy.
The revision used NumPy 2.2.6 and SciPy 1.15.3. Reproduction uses one
CPU core, with no network access or external datasets required.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 verify_pc002932.py
python3 audit_results.py --full-state
```

`verify_pc002932.py` checks small-system identities, the batched
implementation and stored statistics. `audit_results.py` prints the
P2B means and SEMs, paired differences, first-instance values,
iteration maxima, individual $K_{5,5}$ results and both convergence
diagnostics. It recomputes the errors from stored pair vectors and
checks all expected conditioned solves. The optional `--full-state`
also recomputes every distinct P2B reference using all $2^N$ amplitudes.
Neither command repeats the large parameter sweeps.

## Repeating the reviewed calculations

New calculations default to `rerun/`, leaving the supplied data intact.
Select one or more blocks, or omit `--block` to include the named cubic
controls (P2C) as well. The commands below write separate output files.

```bash
python3 run_p2bc.py --block k55 --output rerun/k55.json
python3 audit_results.py --input rerun/k55.json
python3 run_p2bc.py --block c1 --block loops --output rerun/matched.json
python3 audit_results.py --input rerun/matched.json
python3 run_p2bc.py --block controls --block tight --output rerun/checks.json
python3 audit_results.py --input rerun/checks.json
```

* `k55` reruns the four original loop instances with their original evolution.
  It includes the old 45-iteration and damped 600-iteration diagnostics.
  When the main calculation already stopped before 600 steps, that row also
  serves as the 600-step diagnostic.
* `c1` runs the five common bimodal seed indices on $K_{6,6}$ and
  `BIP12_d4_g4` at time 3.5. `loops` runs four indices per ensemble at
  time 1.5 on the same graphs. Both repeat $\chi=2,3,4$.
* `controls` checks the other regular-graph C1 controls at $\chi=4$.
  `tight` repeats the $K_{5,5}$ readout after tightening the norm solves
  within evolution. `cubic_N14_18_20` reproduces the separate P2C archive.
* For a faster diagnostic add `--first` to a P2B command and to its
  `audit_results.py --input ...` command. It uses only the first draw
  in each cell and yields no SEM. Add `--reference` to `run_p2bc.py`
  to disable batched readout. The primary `k55` cell already uses the
  original BP routine. All cells use it for evolution and for the
  independent undamped fixed-point residual.

The JSON path `blocks → block name → cell → raw` gives an ordered list
of instances. The cell identifies the graph, ordered edges, bond cap,
ensemble, time, pair list and evolution parameters. Each row stores
the seed, reference and estimated pair vectors, errors, layer and final
norm diagnostics, and solves with the pinned sites (`u` for up, `d` for
down). `max_last_change` and `max_residual` take maxima over directed
edges and all conditioned solves. `delta` is the order-4 error minus
the order-0 error on **the same instance**. The top-level `protocol`
specifies damping and tolerances. For the main runs, any final norm solve
that misses $10^{-11}$ in 60 sweeps continues for up to 540 more. The
original 60-sweep change is then saved under `norm_change_after_60`.
The first-draw diagnostic `before_norm_refinement` uses the old norm
and readout caps. It is excluded from the revised statistics.

Figure 1 in `solution.md` is [bp_checks.png](bp_checks.png).
Running `python3 plot_review.py` with Matplotlib installed recreates
it in `rerun/` from the archived pair vectors. The figure used
Matplotlib 3.10.8. The numerical checks do not require Matplotlib.

## Other datasets

The short-time check in Section 4.2 repeats the 32 bimodal draws at
$N=16$, $t_a=2$ using the P2A evolution. It compares the original
readout settings to a damped readout on each evolved state. The first
command checks the saved data with full-state references and the second
repeats the tensor-network calculation.

```bash
python3 run_girth_check.py --check girth_check.json --full-state
python3 run_girth_check.py
```

The other archived protocols can be repeated separately.

```bash
python3 run_all_pc002932.py --part unit
python3 run_all_pc002932.py --part 1
python3 run_all_pc002932.py --part 2
python3 run_all_pc002932.py --part 3
python3 run_p2bc.py --block cubic_N14_18_20 --output rerun/cubic.json
```

Parts 1–3 are longer independent sweeps. Use `--out-dir` to change the
output directory of `run_all_pc002932.py`. Floating-point details, timings
and behavior near an unstable BP solution may depend on the numerical
libraries. Compare errors and residuals before rounding.

| File | Contents |
|---|---|
| `unit_results.json` | Parity, tree, full loop expansion and local-ball checks |
| `p1_results.json` | Coupling ensembles and exact tensor contractions on a small cylinder |
| `p2.log` and `p2a_parsed.json` | The archived girth sweep at printed precision. `--part parse` recreates the JSON from the log. `--part 2` reruns P2A and also writes full precision `p2a_results.json`. |
| `p2bc_results.json` | Revised P2B data and original P2C named cubic controls |
| `girth_check.json` | Two readouts of the same 32 short-time P2A tensor states |
| `p3_results.json` | Time step, cap, loop order, 20-spin cylinder and larger-size internal comparisons |
| `bp_qa.py` and `batched_bp.py` | Circuit, tensor-network and message contractions |

The P1, P2A, P2C and P3 archive values use fixed iteration budgets.
They do not certify BP convergence. Only internal differences are available
at sizes above the exact reference range.
