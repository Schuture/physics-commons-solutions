# Numerical exploration and how to reproduce it

**Computer-assisted (certified) verification.** Work from the parent directory of this file, `submission/`. Run `python3 verify.py` for the proof. It does not import this search directory. The functional files are `certificates`, `ope`, `extension`, `intervals`, `stress`, `spectral`, `solo`, `supplement` and `angle`, all with extension `.jsonl`. These contain the integerized solver outputs used in the proof. The small linear programs for §17 have separate dual weights in `polish.json`. The third-order bounds in `mass.py` specify their own short weight vectors. Each is self-contained apart from the conditional light-data bounds, which the checker requires to have separate certificates over the whole box of use. The other JSONL files in the parent directory are the targets for supplementary bounds. The checker builds the blocks, tests signs and verifies all required covers from scratch. The runtime requirement applies to that command.

**Numerical search.** These programs describe how the weights were found. None of the following floating-point estimates, tolerances, iteration counts, condition numbers or heuristics enters the enclosure. Regenerating a collection of weights can take much longer and use much more scratch space than verifying it.

## Logs

* `output/provenance.jsonl` has one row per submitted functional. Fields are data file stem, one-based line number, batch name and recorded search diagnostics (or a line of the original output for the early or individual runs). The coefficients and physical domain are stored once, in the corresponding functional file.
* `output/trials.jsonl.gz` is a compact record of the structured trial logs, including failures. Fields are the batch, the inputs before the status field, the result tag and the auxiliary diagnostics. For most mixed jobs the inputs are a box and order. OPE jobs often use $10N+i$ for a request of index $i$ in `xl, xh, rl, rh, yl, yh`, starting at zero. Some individual searches do not have a structured log. `output/batches.json` counts the logged tags. `python3 search/history.py` checks the counts and the correspondence between submission lines and the provenance index. `indexer.py` and the `--export` form of `history.py` were used with the discovery directories to make these reports.
* Common diagnostics include the objective of a sampled conic problem, the minimum over a larger grid, iteration counts and timings in seconds. A tag `no` means no useful candidate was obtained on that attempt. A tag such as `even spin 2` means the exact test at that locus did not succeed for the candidate. These are failures of that search, with no implication that a point is feasible. Some directories have partial logs where I stopped a less promising search. Unselected candidate weights are unnecessary for reproducing the claims.
* `python3 diagnostics.py` runs the small tests and illustrative calculations (also see `output/`). `python3 search/atlas.py` regenerates `atlas.html` from the dimension and OPE files. It uses the independent sweep in `geometry.py`. The area calculation in that script sums products of integer interval lengths and divides by $10^{16}$. The display itself uses ordinary browser arithmetic.

## Optional search replay

One can search for an individual witness from the box, target, order and search settings alone. Use Python with the verification dependencies plus SciPy, Clarabel, threadpoolctl and mpmath. For example, from `submission/` use

```sh
export N3WORK="$PWD/../.tmp/replay"
python3 -B search/replay.py certificates 1
```

Use a fresh scratch directory for `N3WORK`. A clean replay of this example recovered the submitted integers exactly, as recorded in [the sample log](../output/replay.txt). The directory `$N3WORK/cache` stores numerical tables during this optional search. A fourth command-line word after the record number, if supplied, is a new file to write on success. The argument before the number can be any of the nine functional file stems above. The tables and local bases at the highest mixed orders are large. Start with a low order if checking the search implementation. A fresh replay of a high-order search can require several gigabytes of local cache and a long preprocessing step.

`replay.py` takes the batch designation from the provenance index and dispatches to the corresponding routine. It uses the same target bounds as in the data. It reports equality with the original record only **after** rediscovering and testing the weights. Search output varies with roundoff, BLAS, conditioning, and numerical reference tables. No bitwise agreement is presumed and replay can fail, especially for small margins or searches that used a preceding basis. The deterministic way to reproduce all claimed inequalities is to use the functional integers as supplied.

## Method and programs

**Heuristic.** At trial external dimensions evaluate derivative polynomials in a basis adapted to a small box. A common normalization divides each row by a positive factor. For the isolated terms use the physical relative factor between $\sigma$ and $\epsilon$. There are finitely many ordinary primary spin lines below the threshold, and high levels and spins have polynomial controls on a compact square. Matrices on the even lines are real symmetric $2\times 2$. The odd lines and single-correlator rows require only scalar inequalities. Solve a sampled problem, look at additional trial points in the continuous variables and repeat, adding violated constraints. Convert the output through the inverse basis change, rescale it by an overall positive constant and integerize. Only exact successful records enter the proof.

* `build.py`, `oracle.py`, `seed.py` and `driver.py` handle the original search and rectangle bisection. `dense.py` is a numerical primal-dual iteration specialized to the tiny positive-semidefinite blocks. The preconditioning and later searches in `precision.py`, `local.py` and `fastgen.py` use higher precision or fixed-point arithmetic for part of the transformation. Their Taylor and mesh approximations can have error of either sign.
* `single.py`, `lpcut.py`, `one.py`, `pole.py` and `rim.py` are for the initial strips, the scalar pole and the single-correlator boundary. `gap.py`, `mobile.py`, `spread.py` and `stable.py` explore wider windows and the cost of spin-two exchange. `near.py` searches for localized and Ward-normalized weights. `span.py` and `priced.py` also allow a whole interval of low spin-two dimensions.
* `alignment.py` adds two matrix tests with a common scale for §18. `spectral_search.py` and `spectral_cover.py` implement the moment searches of §15. `bare.py`, `scalar_interval.py`, `price_scalar.py`, `direct_scalar.py` and `choose_solo.py` are for §16. Where a functional had already passed both sign tests, a price was sometimes added afterwards by testing the fixed integer vector.
* `ope.py`, `opemap.py`, `lens.py` and `patchwork.py` find the unconditional support for bounds on three-point constants. `sector.py` and its variants use intervals for the OPE ratio. `joint.py` combines the identity and isolated matrix for a dimension tile. `balance.py`, `cluster.py` and `guarded.py` adjust constraint sampling and retention for the small boxes. `blossom.py` and `highmap.py` are for the larger-$s$ boundary. `midleg.py` treats curvature in the response over an external box directly during the search for some high-order mixed functionals.
* `regions.py` and `assemble.py` help select subsets that cover the exterior. The latter uses binary variables for tiles and for setting up derivative orders. Its objective is only an estimate of verification cost. `weightcover.py`, `population.py` and `stresscover.py` help select the supplemental data. The proof never trusts a selection algorithm or an estimate of its cost.
* `sharegen.py` and `warm.py` illustrate optional search-time reuse of locally computed tables. Only use these with one's own trusted cache. For the exploration I also shared read-only arrays in memory, compressed temporary files, and sometimes streamed the tables one at a time to limit disk and RAM use. All of those tables are disposable. There are no serialized verification tables in the proof.
* Other files include unsuccessful trials. For example `plane.py` explores oblique dimension bounds. No oblique constraint is supplied as an assumption to the proof. Small validation scripts are listed in `diagnostics.py`.

**Numerical observations.** The most useful indicator of progress was the remaining exact uncovered region. Increasing the order alone could worsen the numerical separation because of the conditioning. At high orders the most difficult steps were separating very close dimension pairs and keeping both the low-spin minima and the large-energy controls active. A good value on the sampled problem at a single point is especially unreliable near the second component at larger $s$.

## Joint bounds and assembly

**Numerical.** To reproduce the LP step alone, with the selected functional data already present, choose a fresh scratch path and run from `submission/`

```sh
scratch=../.tmp/affine
mkdir -p "$scratch"
python3 -B search/infer.py "$scratch" ope.jsonl
python3 -B search/affine.py "$scratch" "$scratch/polish.json"
```

The first command computes coefficient arrays and exploratory bounds on a full reference box. The second uses the smaller actual remaining region, performs the exact checks of each LP dual comparison using these arrays and writes the candidate. See `output/affine.txt`. To verify the submitted dual data, simply run `python3 verify.py`. This procedure reconstructs every required array, ignoring all scratch files. The slopes tested in the last three rows of §17 came from a numerical width optimization, included as `discovery/tune.py`, rounded to simple decimal coefficients and cleared of denominators.

`discovery/` also contains helpers for preparing the tables and reports on the discovery machine. They refer to the transient search directories, e.g. `.tmp/inf34` for the array cache and `.tmp/r60` for a batch. They are provided to document the search workflow. To limit disk use only the structured trial logs with their inputs, the selected weights and the derivative test outputs have been retained. The names of local search directories still appear as batch identifiers in the provenance file. The scratch code for process sharing uses local pickles and a local socket, and is only suitable for a trusted private directory. Neither the proof checker nor the replay instructions above require it.

## Analytic supplements

**Numerical and exact diagnostics.** Run `python3 diagnostics.py` from `submission/` for the scripts in the following groups. Each has a log with the same stem in `output/`. These scripts are for small tests and reproducing examples. Their empirical observations are not used to extrapolate any sign to infinite intervals.

* `wick_test.py`, `blocks.py` and `gff.py` check mixed contractions, radial blocks and Wick data. `fermion.py` checks the explicit product counterexample. `center.py` explores the small-order moment bound.
* `zero_test.py`, `perturb.py`, `endpoint.py`, `interpolate.py`, `jets.py`, `power.py` and `tube.py` test the interpolation arguments and finite-order obstructions in §8.
* `lightcone.py`, `twist.py`, `average.py`, `abel.py` and `finite_spin.py` test the large-spin and finite-jet arguments.
* `mellin.py`, `rigidity.py`, `filter_pair.py`, `crossed_family.py` and `damped.py` concern the Mellin examples, rigidity proof and exceptional twists.
* `diagonal_tests.py` checks the estimates for the two comparison functions. `green.py` tests the endpoint integral equation and the cut and seam formulas. `stability.py`, `loggrid.py` and `contact.py` test the rounding argument, the limiting contact integral and scalar shifts. The separate `python3 search/comparison.py` runs the sampled linear program used to choose the two polynomials in `diagonal.py`, as recorded in `output/comparison.txt`. Only the exact all-domain check in `diagonal.py` is used for those comparisons.

For two further ways to audit the integer paths see `python3 baseline.py` and `python3 review.py` in the parent directory. The former uses the unaccelerated Python reference path on seven submitted records. The latter runs the high-order check with uncompressed exact data and integer multiplication accelerated by GMP. Neither is required after the complete `verify.py` run.

