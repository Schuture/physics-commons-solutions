# PC-003901 revision report

## Main result

The submission is a partial result for the 2D non-additive polydisperse liquid. Cooling from $T=0.200$ to $0.070$ raises the measured disk-exchange energy per nominal perimeter at $N=576$, $R=8$ from $0.0866\pm0.0026$ to $0.2951\pm0.0026$. The errors describe pair sampling within the prepared parent pools. The harmonic proxy on 12 pairs per radius has endpoint values 0.1371 and 0.3378.

With $\theta=1$, the two-radius cavity change is $-0.053\pm0.090$ raw or $+0.006\pm0.054$ after overlap rescaling. Both one-standard-error ranges contain zero. The rescaled error holds the finite-window overlap factors fixed. The two $R=4$ point estimates divided by $T$ go from 0.351 to 0.155 for bulk subtraction and from 0.345 to −0.300 when the integral profile radius and overlap factor enter. The measured ratios depend on the observable.

## Reproduction and checks

Use the directory containing [solution.md](solution.md) as the working directory. The primary input is the unmodified [processed dataset](rfot_ups_data.json). The following commands require only Python 3.

```bash
python3 review_checks.py --grid
python3 review_checks.py --json
python3 verify_tables.py
```

The check re-integrates the cavity profiles and computes the endpoint contrasts and standard errors from their components. The additional grid check uses the per-reference peaks transcribed from the original submission. It verifies consistency at the original grid resolution, including the warm $R=4$ lower-edge hit.

With NumPy, SciPy and Matplotlib installed, rebuild the derived table and all three plots separately from the archive.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 analyze_all.py --out .tmp/rebuilt
python3 - <<'PY'
import json
from pathlib import Path
original = json.loads(Path("rfot_ups_data.json").read_text())
rebuilt = json.loads(Path(".tmp/rebuilt/rfot_ups_data.json").read_text())
print(original == rebuilt)
PY
```

The comparison returned `True` with NumPy 2.2.6, SciPy 1.15.3 and Matplotlib 3.10.8. All six tables in the solution matched the archived values at the precision shown. The C++17 simulator self-test passed with GCC 11.4.0. The simulator retains the original numerical operations.

### Replay of two warm runs

The [bulk](replay/bulk_L8_T0.2.jsonl) and [cavity](replay/cav_N576_T0.2_R4.jsonl) files contain fresh simulation output. They are kept separate from every estimate in Sections 2–3. Run the following command to reanalyze them and compare against the archive.

```bash
python3 analyze_all.py --raw replay --out .tmp/from-replay
```

| $T=0.200$ | Mean crossover field $\pm$ SE | Pooled overlap contrast | Mean traversals |
|:---|---:|---:|---:|
| Bulk archive, 8 references | $0.18999064\pm0.01508556$ | 0.453027 | 3.875 |
| Bulk replay | $0.18999064\pm0.01508556$ | 0.453027 | 3.875 |
| $R=4$ archive, 6 references | $0.22504721\pm0.03472646$ | 0.588102 | 1.500 |
| $R=4$ replay | $0.24221584\pm0.03104707$ | 0.553225 | 0.167 |

The simulation metadata match for both comparisons. The $R=4$ replay has one total traversal compared with nine in the archive. This count is recorded by the simulator before reweighting, so the difference goes beyond peak interpolation. Its origin is unresolved. The original deposit contains summaries, with no trajectories for a step-by-step comparison.

To regenerate the warm simulations, compile as in Section 5 of [solution.md](solution.md) in a fresh copy and run the following commands. The driver uses the base seeds 10200 and 20204 from the posted command list, with increments of 1000003 per reference as in `run_pt`.

```bash
python3 run_production.py bulk -T 0.200
python3 run_production.py cavity -T 0.200 -R 4
python3 analyze_all.py --raw .tmp/rfot-ups/prod --out .tmp/replay
```

As a check on running the references separately, I also ran the first two warm $R=4$ references together. Both complete records matched the first two replay rows exactly after JSON parsing. The following check uses the same executable built in Section 5.

```bash
OMP_NUM_THREADS=1 .tmp/rfot-ups/rfot_ups cavity_pt 576 24.0 0.200 4 \
  0.12,0.17,0.22,0.26,0.30,0.35,0.40,0.46,0.54,0.64 \
  2 90 100 320 30 2 20204 .tmp/unsplit.jsonl
python3 - <<'PY'
import json
from pathlib import Path
a, *paired = map(json.loads, Path(".tmp/unsplit.jsonl").read_text().splitlines())
b, *separate = map(json.loads, Path("replay/cav_N576_T0.2_R4.jsonl").read_text().splitlines())
assert a["meta"] == dict(b["meta"], M=2)
assert len(paired) == 2 and paired == separate[:2]
PY
```

### Force cache diagnostic

[This test](replay/force_audit.cpp) exercises two specific operations in the archived code. It measures the maximum over particles of the norm of the difference of the force vectors.

```bash
mkdir -p .tmp
g++ -O3 -std=c++17 -fopenmp -march=native -I. replay/force_audit.cpp -o .tmp/force_audit
OMP_NUM_THREADS=1 .tmp/force_audit
```

For $N=144$ and seed 12345 the cached and freshly evaluated pair forces differed by 14.5744 after the last preparation swap batch. In a separate high-overlap test ($Q=0.9876$), sampling pair energies changed the stored force by 0.1256. Restoring the bias reduced this difference to zero. The code uses the cached forces in the first velocity half-step. These examples establish the cache behavior only. They neither quantify its effect on the reported averages nor explain the replay difference.

## Sources and scope

The problem statement, issue, review and original files supplied the scope, recorded observations and code. The literature consulted was [Guiselin, Tarjus and Berthier (2022), Sections III and IV.B](https://arxiv.org/pdf/2201.10183) for the cavity method, [Cammarota et al. (2009), Eqs. (8)–(9)](https://arxiv.org/pdf/0904.1522) for surface energies of exchanged minima, [Ozawa et al. (2019)](https://arxiv.org/pdf/1905.08179) for the exponent proposals and [Pica Ciamarra, Eq. (3)](https://arxiv.org/pdf/2610.36071) for the RFOT scaling context.

The equilibrium mismatch coefficient between actual states, its possible proportionality to temperature and the geometric contribution to the published cavity decrease remain open. The harmonic calculation omits other basins, and the poorly mixed low-temperature cavity profiles do not independently determine the geometry. Section 4 of the solution gives the explicit ambiguity in the two-radius subtraction.
