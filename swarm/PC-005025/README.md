# Reproducing the square-grid study

All commands here run from this folder. The numerical logs and witnesses are included. The upper check is independent of the sparse C code, solver status and the reference search.

## Check the saved results

The shortest independent check uses only Python 3.10 or later. It verifies the saved witnesses for one size or for the entire revision. It also checks the statements about the old errors and the new matched errors. See [the certificate notes](CERTIFICATES.md) for the integer enclosure rules.

```sh
python3 -I -S -B portable.py --N 5
python3 -I -S -B portable.py
```

For a second check, use the same sparse field and dense lower-bound verification routines as the numerical experiments. The measured system used CPython 3.10.19 on 64-bit Linux. Install the pinned dependencies in an environment of your choice.

```sh
python3 -m pip install -r requirements.txt
python3 -B replay.py --N 5
python3 -B replay.py --compact
python3 -B analyze_and_plot.py --check
```

The replay itself needs NumPy, SciPy and python-flint. It recomputes the primal and dual endpoints from the witnesses for each selected grid. Identical multiplier vectors within one grid share a check. The program distinguishes the loose-tolerance experiment and a failed field run from the successful comparison. The table check uses the recorded timing logs. It does not rerun the optimizers. `make verify` and `make tables` are shortcuts for the last two commands.

## Rebuild a single instance

GCC and Make are needed for numerical optimization. The C code is compiled with contraction disabled, including the legacy directed-rounding residual routine. The new witness checks use Arb balls.

```sh
make
python3 -B study.py --engine reference newton sparse polar --N 5 --outdir trial
python3 -B study.py --engine field --merge none --N 5 --outdir trial
```

Run `python3 -B study.py --help` for the options. A worker's `cert.upper` is the verified endpoint. Compare it with `cert.lower` in the reference JSON, using `10000*upper <= 10001*lower`. `replay.py` checks the full release set by default. To check your own individual dual log without generating every comparison, use the following snippet.

```sh
python3 -B - <<'PY'
import json
from verify import FieldData
r = json.load(open("trial/sparse_05_1.json"))
check = FieldData(r["N"]).bound(r["y"])
print(check)
assert check["upper"] <= r["cert"]["upper"]
PY
```

## Rebuild the study

Run in a copy to preserve the measured logs. Repetitions run serially, each in a fresh process. On Linux the launcher restricts workers to one logical CPU from its affinity mask. All numerical libraries use one thread. No network access is needed once dependencies are installed.

```sh
make
python3 -B study.py --engine reference --N 2 3 4 5 6 8 12
python3 -B study.py --engine sparse polar --N 2 3 4 5 6 --verbose > data/polar.log
python3 -B study.py --engine sparse --N 8
python3 -B study.py --engine polar --N 8 --verbose > data/polar8.log
python3 -B study.py --engine field --N 2 3 4 5 6 --merge none --verbose > data/field.log
python3 -B study.py --engine field_default --N 6 --verbose > data/field_default.log
python3 -B study.py --engine sparse polar --N 2 3 4 5 6 8 --first 2 --reps 3
python3 -B study.py --engine newton --N 2 3 4 5 6 8 --first 1 --reps 3
python3 -B study.py --engine sparse newton --N 12 --first 1 --reps 3
python3 -B study.py --engine newton_floor --N 2 3 4 5 6 8 12 --first 1 --reps 3
python3 -B study.py --engine field --N 2 3 4 5 6 --merge none --first 2 --reps 3
python3 -B match.py --N 2 3 4 5 6 8 --reps 3
python3 -B match.py --baseline field --N 3 4 5 6 --reps 3
python3 -B study.py --engine polar_loose --N 2 3 4 5 6 --tol 1e-4
python3 -B validation.py
python3 -B fill.py
python3 -B replay.py --compact
python3 -B analyze_and_plot.py
```

Each polarization Clarabel run at side 8 is the largest memory consumer. It used about 3.5 GiB and 133 CPU seconds per run here (four runs total: one pilot plus three timed repetitions). It is unnecessary for checking the stored certificates or for rebuilding the smaller comparisons.

The analyzer regenerates `data/scaling_summary.json`, the marked tables in `solution.md` and `scaling_plots.png`. The prose reports the posted measurements. Repeated runs will have different times and memory, and versions, CPUs or factor orderings can change the final digits or numerical status. Solver output is always subject to the independent checks. A new run that fails verification must not be counted as meeting the tolerance.

## What each program does

* `maxwell_qcqp.py` builds the original stencil and unit source.
* `reduced.py` eliminates the shell, runs the revised sparse solver and builds the two Clarabel models. `spchol_z.c` and `spchol_z.py` provide the sparse factorization, selected inverse, local contractions and limited-memory search direction.
* `reference.py` implements the dense dual-barrier Newton method in polarization coordinates, used both to generate two-sided reference witnesses (`--engine reference`) and as a dense solver baseline paired only with the common upper check (`--engine newton`). `verify.py` rebuilds the exact specified input, checks the upper slack, recovers a feasible mean and checks the primal moments.
* `portable.py` independently checks both endpoints by integer arithmetic in polarization coordinates. It is a dense audit, outside the reported solver timings.
* `study.py` launches workers. `match.py` calibrates the secondary comparison solely by objective error, with a small tighter-gradient sweep for the vacuum case. Its default comparison uses polarization Clarabel. The `--baseline field` option uses the actively decomposed Clarabel pilot instead. `data/README.md` describes the logs.
* `validation.py` tests reduction identities, real cone packing, sparse contractions, derivatives, the 16 designs at side two, the full-grid constraints on the saved moments and rejection of four invalid witnesses or endpoints. `fill.py` counts the reduced sparsity pattern without optimizing.
* `solvers.py`, `run_bench.py` and `verify_cert_mpmath.py` are legacy experiments. To revisit the finite-penalty diagnostic use, for example, `python3 -B run_bench.py --solver rdlb_ldl --N 5 --rho_init 500 --rho_max 500 --tol 1e-4 --keep_history`. The archive preserves exact posted numbers. The legacy runner now labels internal stops explicitly and writes suite reruns to a separate directory.
