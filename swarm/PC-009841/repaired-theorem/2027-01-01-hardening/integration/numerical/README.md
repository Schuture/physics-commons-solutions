# Appendix S numerical materials

This private copy includes the two finite projected samplers, the separate integer sampler and the per-circuit records for the manuscript. The numerical choices are the ones in Appendix S. In particular, the finite projected experiments bypass the closed plan-selection tests or the informative size switch. The data support comparisons on the specified grids.

## Reproduce the exhibits from the records

The following commands start at the workspace root. A fresh scratch directory keeps generated binaries, figures, tables and summary CSVs separate from the original data. The wrapper sets BLAS to one thread per worker. It requires GNU make, a C++17 compiler with 128-bit integer support and overflow builtins, and Python with the packages in `code/requirements.txt`. The supplied Python has these packages. For other environments set `PYTHON` to the absolute path of the interpreter.

```bash
export PYTHON="$PWD/files/python"
mkdir -p .tmp
dest=$(mktemp -d "$PWD/.tmp/numerical-XXXXXXXX")
cp -R submission/numerical/code submission/numerical/data "$dest/"
wrapper="$dest/code/run.sh"
bash "$wrapper" bindings.py
bash "$wrapper" audit.py
bash "$wrapper" top_audit.py --saved --jobs 2
bash "$wrapper" figures.py all
bash "$wrapper" tables.py
diff -r submission/paper/tables "$dest/tables"
for pdf in "$dest"/figures/*.pdf; do
    cmp "$pdf" "submission/paper/figs/$(basename "$pdf")"
done
```

The six tables include the same numeric strings as the original records. Empty cells in the path table denote unavailable TV calculations. The five plots use the original axes, colors and plotting rules. The archived versions used binary64 circuit inputs and a platform with 64-bit significands in `numpy.longdouble`. Font and library changes can affect PDF bytes or final floating-point digits.

## Reproduce an individual sample

With the wrapper above, extract a saved frame or provide a full complex unitary array. The output contains a total and a bit mask, with bit zero indexing the first row.

```bash
bash "$wrapper" frames.py --m 6 --rep 0 --out "$dest/six.npy"
bash "$wrapper" sample.py --method fresh --unitary "$dest/six.npy" --seed 8101 --alpha 1/2 --nu 1/2 --count 3
bash "$wrapper" sample.py --method reject --m 12 --alpha 1 --nu 2 --degree 3 --count 4
bash "$wrapper" sample.py --method integer --m 8 --alpha 1/2 --nu 4 --count 3
```

The `path` option selects the closed continuation. The informative options `warm`, `fixed` and `fresh` respectively use the C1 start, a fixed auxiliary path or fresh paths. The default rectangular contraction is `subset`. The `sites`, `corrected` and `gates` options for `--backend` are diagnostic alternatives. The cutoff and gate choices are specific to each experiment.

## Top directions and data binding

The tables use NumPy 2.4.6 `linalg.eigh`, ascending order and the last column, even at degeneracy. The real block comes first. The lower triangle supplies the solver. The rank completion uses the first minimum of the absolute components of the leading left singular vector, then reduced QR. Appendix S gives the shortcut, fit and near-tie inequalities and the exact projector convention for an independent implementation. Switching conventions changes the experiment.

The supplied `frames.npz` contains the 46 distinct binary64 frames. The 42 rows of `fresh.csv` describe stopping observations. The top-layer joint weights and integer comparisons are in `top.npz` and `top_audit.csv`. The original observations and tables were saved separately. The additional `bindings.json` pairs the recorded counts with digests of the frame, all joint weights and the scalar mask sums after flooring. A digest includes the NumPy dtype string and shape followed by contiguous bytes. This retrospective comparison establishes consistency conditional on the saved data. The signed direction chosen at the time of an observation cannot be recovered from its count alone.

`top_audit.py --saved` checks these bindings first, forces the saved frames and rechecks the hashes in the worker before propagating integer bounds. It verifies the archived interval endpoints and leaves the records unchanged. Newly generated `fresh.py` rows include the three digests at collection. A new `top_audit.py` calculation compares the regenerated tables with those digests before saving the new bindings.

## Regenerate the experiments

Use a separate scratch copy as above because these commands replace data. A full simulation is much more expensive than replay of the recorded results. The seed schedule is in `bench.py`. Set `W7_FRAMES` as below for stored frames or unset it for QR generation from seeds. New host timings and solver outputs belong to the new experiment. Timing columns should be compared only with their stated hardware, library versions, thread counts and workloads.

```bash
export W7_FRAMES="$dest/data/frames.npz"
bash "$wrapper" checks.py --write
bash "$wrapper" examples.py
bash "$wrapper" extra.py
bash "$wrapper" corrected_check.py
bash "$wrapper" calibrate.py
bash "$wrapper" windows.py
bash "$wrapper" gated_p3.py
bash "$wrapper" mesh.py --jobs 2
bash "$wrapper" bench.py closed --jobs 2
bash "$wrapper" bench.py reference18 --jobs 2
bash "$wrapper" integer_audit.py --jobs 1
bash "$wrapper" joint_audit.py --smoke
bash "$wrapper" joint_audit.py --jobs 1
bash "$wrapper" bench.py path --jobs 2
bash "$wrapper" path_cost.py --jobs 1
bash "$wrapper" bench.py info --jobs 2
bash "$wrapper" bench.py fixed --jobs 2
bash "$wrapper" bench.py excursion --jobs 2
bash "$wrapper" fresh.py --jobs 2
bash "$wrapper" top_audit.py --jobs 2
bash "$wrapper" timing.py --jobs 1
bash "$wrapper" figures.py all
bash "$wrapper" tables.py
bash "$wrapper" audit.py
```

See `../verification` for the independent row comparison, exact two-mode example, finite plan decisions, batched versus individual evaluations and records of the saved replay.
