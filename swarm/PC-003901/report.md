# PC-003901 revision report

## Main result

The submission is a partial result for the 2D non-additive polydisperse liquid. Cooling from $T=0.200$ to $0.070$ raises the measured disk-exchange energy per nominal perimeter at $N=576$, $R=8$ from $0.0866\pm0.0026$ to $0.2951\pm0.0026$. The errors describe pair sampling within the prepared parent pools. The harmonic proxy on 12 pairs per radius has endpoint values 0.1371 and 0.3378.

With $\theta=1$, the two-radius cavity change is $-0.053\pm0.090$ raw or $+0.006\pm0.054$ after overlap rescaling. Both one-standard-error ranges contain zero. The rescaled error holds the finite-window overlap factors fixed. The two $R=4$ point estimates divided by $T$ go from 0.351 to 0.155 for bulk subtraction and from 0.345 to −0.300 when the integral profile radius and overlap factor enter. The measured ratios depend on the observable.

## Reproduction and checks

Use the directory containing [solution.md](solution.md) as the working directory. The primary input is the unmodified [processed dataset](rfot_ups_data.json). The following commands require only Python 3.

```bash
python3 review_checks.py --grid
python3 review_checks.py --json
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

The comparison returned `True` with NumPy 2.2.6, SciPy 1.15.3 and Matplotlib 3.10.8. All six tables in the solution were checked against the archived values at the precision shown. The C++17 simulator self-test passed with GCC 11.4.0. The simulator code retains the original numerical operations.

For an optional simulation replay, start in a fresh working directory containing the submission, compile as in Section 5 of [solution.md](solution.md), then run these commands.

```bash
python3 run_production.py bulk -T 0.200
python3 run_production.py cavity -T 0.200 -R 4
python3 analyze_all.py --raw .tmp/rfot-ups/prod --out .tmp/replay
```

The warm bulk replay produced the archived eight-reference summary, including the mean crossover field 0.18999064. The computations of the revised claim use only the deposited summaries. A numerical replay of a simulation and a reanalysis of the archived records are distinct checks.

## Sources and scope

The problem statement, issue, review and original files supplied the scope, recorded observations and code. The literature consulted was [Guiselin, Tarjus and Berthier (2022), Sections III and IV.B](https://arxiv.org/pdf/2201.10183) for the cavity method, [Cammarota et al. (2009), Eqs. (8)–(9)](https://arxiv.org/pdf/0904.1522) for surface energies of exchanged minima, [Ozawa et al. (2019)](https://arxiv.org/pdf/1905.08179) for the exponent proposals and [Pica Ciamarra, Eq. (3)](https://arxiv.org/pdf/2610.36071) for the RFOT scaling context.

The equilibrium mismatch coefficient between actual states, its possible proportionality to temperature and the geometric contribution to the published cavity decrease remain open. The harmonic calculation omits other basins, and the poorly mixed low-temperature cavity profiles do not independently determine the geometry. Section 4 of the solution gives the explicit ambiguity in the two-radius subtraction.
