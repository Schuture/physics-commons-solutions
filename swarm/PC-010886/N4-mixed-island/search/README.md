# Reconstructing the numerical search

**numerical and heuristic.** This directory is optional. For checking the theorem from the saved integer data use `python3 verify.py` one directory up. That command does not import any file here, including this experiment plan.

For numerical reconstruction use Linux, Python 3.10 and the packages in `search/requirements.txt` (tested with NumPy 2.2.6, SciPy 1.15.3 and python-flint 0.9.0). Here are examples from `submission/`. Each output path must be new. The temporary directory stores regenerable floating-point caches. Running all orders can take many hours, needs several GB on disk, and is not part of the checker time.

```sh
mkdir -p .tmp
export TMPDIR="$PWD/.tmp"
python3 search/replay.py --id 'outer#1' --compare --out .tmp/example
python3 search/replay.py --L 11 --workers 2 --compare --out .tmp/order11
python3 search/replay.py --workers 8 --compare --out .tmp/all
python3 search/replay.py --alternate --workers 2 --compare --out .tmp/alternate
python3 search/replay.py --quick --workers 2 --compare --out .tmp/quick
```

`plan.jsonl` is a list of the successful jobs. Each line contains the region, whether the job is mixed, any angular or magnitude target, and all non-default search options. An optional second plan `alternate.jsonl` holds the four magnitude jobs for `alternate/recheck.py --refined`. The `--alternate` flag selects only these jobs. For this second plan the ID is the line number in `alternate/magnitudes.jsonl`. For the main plan the ID points to the corresponding line in `certificates/<label>.jsonl`, counting from one. The `--quick` option reads `quick.jsonl` here, covering the additional 26 low-order jobs used by `quick.py`. For this plan the ID points to `certificates/quick.jsonl`. All 26 of these jobs reproduced the saved integers with `--compare` here, as recorded in `../logs/replay-quick.log`. A full replay regenerates the individual functionals without using the stored vectors. Only `--compare` reads those vectors, after computing an answer. Floating-point linear algebra can differ on another platform, and small changes can alter the choices of later cuts. The checker accepts or rejects a proposed integer vector by its signs on the entire tile.

## Files and conventions

* `replay.py` groups the jobs for sharing the calculations and sets BLAS threads to one. `--id`, `--L` and `--source` select individual IDs, derivative orders and experimental batch names respectively. For parallelism each group shares a read-only model after a local fork.
* `survey.tryone` decodes the targets, calls the numerical oracle, rounds the weights, and evaluates the independent positivity test. `survey.run` also illustrates the adaptive bisection strategy. The submitted replay plan has the resulting boxes explicitly, so no search for how to split them is needed. The coverage proof does not use a subdivision history.
* `tables.py` generates the first set of floating tables from the moment and derivative formulas in the parent directory. Some orders use the low-degree part of a table calculated at a larger order. The scale parameter sets a positive weight for numerical rows. Positive scale uses $(1+E/\mathrm{scale})^L$ and negative scale uses a degree-$L$ truncation of $\exp(-\mathrm{scale}\,E)$. Absolute coefficients are used in normalizing exchanged-dimension polynomials.
* `stable.py` is used when `stable` is positive. It takes a QR change of basis in each derivative family, applies it to the original ball tables, and computes Taylor coefficients for cheap evaluation near the specified anchor. The default anchor is $(0.518148806,1.41262528)$. The order of this approximation is the value of `stable`. Light terms are evaluated directly at higher precision. A nonzero `center_bias` repeats the change of basis using reweighted rows and higher precision for the product of the transformations. The search does not track the Taylor truncation error of these floating tables. None of them is used to certify a sign.
* `oracle.py` sets up the scalar and two-by-two matrix constraints, initializes grids, forms cuts from approximate local minima and optionally tests further Bernstein subdivisions. The fields `coarse`, `lights`, `sample_zero`, `sample_even`, `merge` and `cut` govern only sampling and cut selection. The option `controls` adds Bernstein controls of a piecewise quadratic interpolation at the light nodes, optionally also at spin 2 on the unitarity boundary. The options `zero_controls` and `even_controls` add such interpolants on the scalar boundary and on the even-sector regular rows. The field `ends` passes both magnitude endpoints used in Eq. (9). The option `guard` changes the margin requested for special rows after normalization. A nonzero `bias` changes QR weights by $\exp(-\mathrm{bias}(\Delta-2))$ for sampled regular rows, or the analogous expression with $K$ in the tail. `full` enables a joint QR factorization in the solver.
* `cones.py` seeks a positive minimum slack in the finite list of constraints via a trace-normalized, primal-dual iteration with Nesterov–Todd scaling for small symmetric blocks. The solver may reuse an earlier iterate when a new cut is added. `barrier.py` supplies normalization and minimum-eigenvalue routines. `blocks.py` and `explore.py` are retained for exploratory calculations. They have no role in the checker.

The actual derivatives are always those of §3 in `NOTES.md`, in the original coordinates. The floating output is rescaled and converted to integers (`survey.tryone` or `stable.Stable.rounded`). Arbitrary positive real scaling of the unrounded vector would preserve every homogeneous inequality. Rounding changes the vector and makes a fresh test essential. The integers themselves are the data in the proof.

## Diagnostics and supplementary calculation

**numerical, with certified rejections.** The following commands are independent of the main search. The first repeats two rejected light tests from saved integers. The second reconstructs the misleading numerical candidates, including a comparison with the conditioned search. See `logs/diagnose-check.log` and `logs/diagnose.log` in the parent directory. The third command searches for the separate Ward functional of §11, using `ward_job.json`. Each output name provided to the numerical search must be unused.

```sh
python3 search/diagnose.py --check-only
python3 search/diagnose.py --out .tmp/rejected.jsonl
python3 search/ward_search.py --compare --out .tmp/ward.json
```

The saved `diagnostic.jsonl` contains intentionally invalid candidates. It is outside the certificate directory. A failure of these particular sign tests is a counterexample to treating the numerical result as a valid functional. It says nothing about compatibility of the decimal reference values with the full CFT assumptions.

**numerical.** For high orders, `oracle.more_cuts` scales polynomial coefficients by powers of two before testing signs and caps the number of extra constraints per call. Run `python3 search/audit_scale.py` to test this step. The test uses scalar multiples of a fixed positive definite matrix, with scalar $1-wz+z^2$ for $z\ge0$. The minimum is $1-w^2/4$ for $w>0$. The positive case $w=1.9$ needs no additional cuts and the indefinite case $w=2.1$ does. This checks the search heuristic on known inputs, including coefficients too large to square in double precision. The separate verifier has no such cut selection step.

**Numerical.** The optional correlated enclosure uses trial support points in the four coordinates $(s,e,b/a,1/a^2)$ to seek rows favorable on one side of an oblique cut. Run `python3 search/project_search.py --quick --compare --out .tmp/new-cuts.jsonl` to reproduce the seven order-15 proposals. The input plan is `projection-quick.jsonl`. Its support points are ignored by the verifier in `projection/enclose.py`.

**Numerical.** Run `python3 search/multiplicity_search.py --out .tmp/new-extra.jsonl --compare` for the two extra rows of §13. This uses a numerical table at order 15 for the first seven derivative orders. The checker `multiplicity.py` uses order 7 directly. The two rows reproduced exactly in `logs/multiplicity-replay.log`.

## Extra relevant scalars and spectral intervals

**Numerical.** The search driver for §14 changes the scalar threshold both in the numerical tables and in the candidate tests. A separate cache suffix distinguishes each threshold. For the second variant add `--lower` to each of the first three commands and choose new output paths. Without `--id`, the first command requests the entire plan. Records are numbered starting with 1 in `threshold.jsonl` and `lower.jsonl` in this directory. The magnitude plans have the additional suffix `-magnitudes`.

```sh
python3 search/threshold_search.py --workers 2 --id 1 --id 15 --compare --out .tmp/cells.jsonl
python3 search/threshold_search.py --workers 2 --ope --compare --out .tmp/absolute.jsonl
python3 search/threshold_extra.py --compare --out .tmp/multiplicity.jsonl
python3 search/windows_search.py --id 1 --compare --out .tmp/interval.jsonl
```

**Numerical.** For §15 the search selects candidate open intervals, intervals starting at the spin-2 endpoint, or upper bounds on closed intervals. In `windows.jsonl`, the first kind has no mode, the second uses `initial`, and the third uses `cap` or `orth`. The oracle can omit an interval in one channel when searching for a lower bound. The optional target weight supplies extra sampled matrix or scalar constraints involving the light terms. Both `cap` and `orth` keep all ordinary regular tests and allow the light contribution to be negative. In `orth` only the squared projection perpendicular to the Ward direction is bounded. All proposed weights are provisional. The independent verifier derives an outward bound from the integer row itself. Indices are one-based. Omitting `--id` requests all rows.

**Numerical.** In the main plan a `proposal` option records a larger domain and support points when the original search optimized for a half-space. Only the ordinary tile test on the smaller rectangle enters the proof. To replay the separate oblique cuts without the quick restriction, use `python3 search/project_search.py --compare --out .tmp/full-cuts.jsonl`.

## Small additional couplings

**Numerical.** To reconstruct the 117 additional vectors of §16 use the same environment and run this command from the parent directory.

~~~sh
python3 search/stability_search.py --compare --workers 4 --out .tmp/stability.jsonl
~~~

The jobs in [stability.jsonl](stability.jsonl) specify the geometry, original tile identifier (with a quadrant number when subdivided), order, trial multiplier and density of extra samples. Order 15 uses the table of that order. Order 17 takes the corresponding columns of order 19 at the same $K=32$. The samples bound the negative parts of the regular and pole contributions on each external corner. The subsequent certificate test uses the whole tile and analytic interval transforms. The 117 rows reproduced exactly here. See [stability-replay.log](../logs/stability-replay.log). The remaining 22 rows are selected from the main job list using [reuse.json](../stability/reuse.json).

**Numerical.** Use this command to reproduce the second set of 118 new vectors for the result on primary couplings.

~~~sh
python3 search/stability_search.py --primary --compare --workers 4 --out .tmp/primary.jsonl
~~~

For the jobs in [primary.jsonl](primary.jsonl), `shift` sets a trial lower bound in units of the identity on samples of the regular part at the external corners. The two entries of `reserve` change the identity shifts for the even and odd residues. When present, `guide` requests additional quadratic control tests from a square grid and `oshift` asks for trial bounds on the full odd term at $z=\Delta-1/2$ equal to `threshold` and several further values. These choices guide the numerical optimizer only. The verifier uses the integer vector, including its sign, with the same analytic tests for all rows of each type described in §16. See [primary-replay.log](../logs/primary-replay.log) for the exact match and [primary-reuse.json](../stability/primary-reuse.json) for the 14 reused rows.

**Numerical.** For the additional strip $[0.54,0.5625]\times[0.5,3]$, the jobs in [strip.jsonl](strip.jsonl) specify 39 new vectors. A slash in the identifier records subdivision of the corresponding source rectangle. The numerical parameters have the same meanings as for the primary couplings. Run
~~~sh
python3 search/stability_search.py --strip --compare --workers 4 --out .tmp/strip.jsonl
~~~
All 39 proposed vectors matched [the verifier inputs](../extension/strip.jsonl). See [the output](../logs/strip-replay.log). The six reused pure rows are specified directly in [the verifier](../extension/strip.py). The near-unitarity tests for 26 of the final records would give a strictly negative result without the correction for extra odd scalars, see [the independent calculation](../logs/strip-points.log).
