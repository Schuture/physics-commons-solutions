# PC-003901 revision report

## Main result

The submission is a partial result for the 2D non-additive polydisperse $r^{-12}$ soft-sphere liquid at unit density ($N=576$). Cooling from $T=0.200$ to $0.070$ raises the measured disk-exchange inherent-structure energy per nominal perimeter at $R=8$ from $0.0866\pm0.0026$ to $0.2951\pm0.0026$ (120 pairs per radius; nominal pair SEs within a 30-parent pool). The harmonic proxy on 12 pairs per radius rises from $0.1371$ to $0.3378$. At $N=1024$ and $T=0.070$, $Y_{\rm IS}(R)$ is $0.2758\pm0.0040$, $0.3017\pm0.0036$ and $0.2998\pm0.0031$ at $R=6,8,10$.

With $\theta=1$, all four bulk runs and all six cavity runs in [rfot_ups_data.json](rfot_ups_data.json) are now computed directly from the ten raw parallel-tempering JSONL trajectories in `replay/` produced by [rfot_ups.cpp](rfot_ups.cpp) and [run_production.py](run_production.py). On cooling from $T=0.200$ to $0.070$, the two-radius cavity estimate changes from $0.0620\pm0.0722$ to $0.0834\pm0.0247$ (change $+0.021\pm0.076$, one-SE range $[-0.055,+0.098]$), or from $0.0445\pm0.0403$ to $0.0521\pm0.0161$ (change $+0.008\pm0.043$, one-SE range $[-0.036,+0.051]$, holding the finite-window overlap contrasts fixed). Both ranges span zero. At $R=4$, the point estimate divided by $T$ goes from $0.522$ to $0.244$ for bulk subtraction ($\Upsilon_{\rm app}(4)/T$) and from $0.330$ to $-0.106$ when the integral profile radius and overlap contrast enter ($\Upsilon_{\rm geom}^D(4;R_{\rm int})/T$). Substituting $R_{\rm fit}$ instead of $R_{\rm int}$ at $T=0.070$ changes $\Upsilon_{\rm geom}^D(4)$ from $-0.0074$ to $+0.0082$.

## Reproduction and checks

Use the directory containing [solution.md](solution.md) as the working directory. The following standard-library checks verify all derived comparisons, integral radii, 4-decimal grid peaks and tables in [solution.md](solution.md) directly from [rfot_ups_data.json](rfot_ups_data.json) and [cavity_grid.json](cavity_grid.json):

```bash
python3 review_checks.py --grid
python3 review_checks.py --json
python3 verify_tables.py
```

With NumPy, SciPy and Matplotlib installed, rebuild the derived table and all three figures in a separate directory and confirm exact equality with [rfot_ups_data.json](rfot_ups_data.json):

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

This returned `True` with NumPy 2.2.6, SciPy 1.15.3 and Matplotlib 3.10.8. All six tables in [solution.md](solution.md) matched at the printed precision, and all six cavity groups showed zero grid-boundary hits. The C++17 simulator self-test passed with GCC 11.4.0 (`g++ -O3 -std=c++17 -fopenmp -march=native rfot_ups.cpp -o .tmp/rfot-ups/rfot_ups`).

### Reanalysis of all ten raw PT trajectories in `replay/`

All four bulk trajectories—[bulk_L8_T0.2.jsonl](replay/bulk_L8_T0.2.jsonl), [bulk_L8_T0.165.jsonl](replay/bulk_L8_T0.165.jsonl), [bulk_L8_T0.115.jsonl](replay/bulk_L8_T0.115.jsonl), [bulk_L8_T0.07.jsonl](replay/bulk_L8_T0.07.jsonl)—and all six cavity trajectories—[cav_N576_T0.2_R2.jsonl](replay/cav_N576_T0.2_R2.jsonl), [cav_N576_T0.2_R4.jsonl](replay/cav_N576_T0.2_R4.jsonl), [cav_N576_T0.115_R2.jsonl](replay/cav_N576_T0.115_R2.jsonl), [cav_N576_T0.115_R4.jsonl](replay/cav_N576_T0.115_R4.jsonl), [cav_N576_T0.07_R2.jsonl](replay/cav_N576_T0.07_R2.jsonl), [cav_N576_T0.07_R4.jsonl](replay/cav_N576_T0.07_R4.jsonl)—are included in `replay/`. Reanalyze them directly with:

```bash
python3 analyze_all.py --raw replay --out .tmp/from-replay
python3 raw_diagnostics.py
```

Every `bulk_L8` and `cav_N576` entry recomputed from `replay/` matches `rfot_ups_data.json` identically, and [raw_diagnostics.py](raw_diagnostics.py) reproduces the joint covariance, split-half drift and jackknife uncertainty numbers reported below.

### Comparison against the earlier archived PT summaries

All four bulk runs reproduced the earlier archived summaries identically (mean-field differences $<10^{-15}$, identical traversal counts), confirming that the compiler, flags and architecture match the archived bulk runs. None of the six earlier archived cavity runs matched bit-for-bit, although every mean field agreed within $0.9\sigma$; notably, the earlier archived warm $R=4$ run had 9 total traversals (`1.500` mean) versus 1 (`0.167` mean) here, and earlier archived $T=0.115$, $R=2$ had `8.000` mean traversals versus `3.250` here. Because the original cavity trajectories were not archived and the code or settings that produced them could not be identified, all six cavity entries in [rfot_ups_data.json](rfot_ups_data.json) now come from the posted-code runs in `replay/`.

| Run | Earlier archive mean field $\pm$ SE | Posted-code mean field $\pm$ SE | Archive $D$ | Posted-code $D$ | Archive traversals | Posted-code traversals |
|:---|---:|---:|---:|---:|---:|---:|
| bulk, $T=0.200$ ($M=8$) | $0.1900\pm0.0151$ | $0.1900\pm0.0151$ | 0.453 | 0.453 | 3.875 | 3.875 |
| bulk, $T=0.165$ ($M=8$) | $0.1474\pm0.0068$ | $0.1474\pm0.0068$ | 0.506 | 0.506 | 2.125 | 2.125 |
| bulk, $T=0.115$ ($M=8$) | $0.0790\pm0.0074$ | $0.0790\pm0.0074$ | 0.562 | 0.562 | 0.625 | 0.625 |
| bulk, $T=0.070$ ($M=8$) | $0.0209\pm0.0016$ | $0.0209\pm0.0016$ | 0.724 | 0.724 | 0.250 | 0.250 |
| $R=2$, $T=0.200$ ($M=6$) | $0.2912\pm0.0196$ | $0.2732\pm0.0184$ | 0.538 | 0.572 | 8.667 | 8.167 |
| $R=4$, $T=0.200$ ($M=6$) | $0.2250\pm0.0347$ | $0.2422\pm0.0310$ | 0.588 | 0.553 | 1.500 | 0.167 |
| $R=2$, $T=0.115$ ($M=4$) | $0.1176\pm0.0250$ | $0.1422\pm0.0145$ | 0.575 | 0.660 | 8.000 | 3.250 |
| $R=4$, $T=0.115$ ($M=4$) | $0.1069\pm0.0188$ | $0.0839\pm0.0174$ | 0.635 | 0.593 | 0.000 | 0.000 |
| $R=2$, $T=0.070$ ($M=4$) | $0.0658\pm0.0211$ | $0.0711\pm0.0116$ | 0.670 | 0.649 | 4.250 | 3.000 |
| $R=4$, $T=0.070$ ($M=4$) | $0.0264\pm0.0017$ | $0.0295\pm0.0042$ | 0.636 | 0.685 | 0.000 | 0.250 |

To regenerate all ten PT runs from scratch, compile as in Section 5 of [solution.md](solution.md) and run:

```bash
python3 run_production.py bulk
python3 run_production.py cavity
python3 analyze_all.py --raw .tmp/rfot-ups/prod --out .tmp/replay
```

Single-reference (`M=1`, `OMP_NUM_THREADS=1`) and multi-reference (`OMP_NUM_THREADS=2`) runs were verified to match row-by-row exactly on `m=0` across warm bulk and the warm and $T=0.115$ cavity schedules.

### Hardware/FMA sensitivity, convergence, covariance, force-cache, and IS checks

1. **Floating-point contraction sensitivity (`-march=native`).** Compiling [rfot_ups.cpp](rfot_ups.cpp) without `-march=native` (disabling fused multiply-add contraction on x86-64) causes chaotic MD trajectories to diverge from the `-march=native` build while remaining statistically consistent: at $T=0.200$, bulk ($M=8$) gave $0.1913\pm0.0068$ ($D=0.459$, mean traversals $3.000$) versus $0.1900\pm0.0151$ ($D=0.453$, $3.875$ traversals), and warm $R=4$ ($M=6$) gave $0.2859\pm0.0199$ ($D=0.568$, 3 traversals across 6 references) versus $0.2422\pm0.0310$ ($D=0.553$, 1 traversal). An independent rerun on separate hardware reported $0.251\pm0.016$ with 1 traversal. None of these reproduces the earlier archived 9 traversals at warm $R=4$.

2. **Warm $R=4$ production-length convergence check (`prod_rounds=960`).** Extending production threefold at $T=0.200$, $R=4$ ($M=6$, seed 20204, keeping all other parameters unchanged) raised total end-to-end traversals from 1 (`[0, 1, 0, 0, 0, 0]`) to 24 (`[7, 7, 2, 1, 3, 4]`, mean $4.000$), reduced the per-reference split-half drift ($h_1-h_0$) from $+0.063\pm0.042$ to $+0.025\pm0.025$, lowered far-field contrast from $0.0123$ to $0.0046$, and shifted $e_4$ from $0.2422\pm0.0310$ to $0.2165\pm0.0253$ ($D_4=0.559$, $R_{\rm int}=4.167$). Substituting this longer warm $R=4$ run gives raw $Y(0.200)=0.1134\pm0.0625$ (change $0.070$ minus $0.200$: $-0.030\pm0.067$) and rescaled $Y_D(0.200)=0.0703\pm0.0353$ (change $-0.018\pm0.039$), both still spanning zero, with $\Upsilon_{\rm app}(4)/T=0.265$ and $\Upsilon_{\rm geom}^D(4;R_{\rm int})/T=0.266$ at $T=0.200$.

3. **Joint overlap-field covariance and radial jackknife uncertainties from `replay/`.** Computing per-reference products $\langle e_{R,m} D_{R,m}\rangle$ directly from the raw trajectories in `replay/` captures both overlap-contrast variance and sample correlation between $e_{R,m}$ and $D_{R,m}$ (which reaches $-0.86$ and $-0.91$ at $T=0.115$ and $+0.62$ and $+0.79$ at $T=0.070$). The resulting two-radius estimate $2(\langle e_{2,m} D_{2,m}\rangle - \langle e_{4,m} D_{4,m}\rangle)$ goes from $0.0384\pm0.0483$ ($T=0.200$) through $0.0872\pm0.0231$ ($T=0.115$) to $0.0513\pm0.0187$ ($T=0.070$), a cold minus warm change of $+0.013\pm0.052$ (one-SE range $[-0.039,+0.065]$; delta-method covariance SE on $\langle e_R\rangle\langle D_R\rangle$ gives $+0.012\pm0.051$). Leave-one-reference-out jackknife over the cavity and bulk trajectories in `replay/` yields $R_{\rm int}=4.283\pm0.186$ ($T=0.200$), $4.469\pm0.178$ ($T=0.115$), and $5.129\pm0.422$ ($T=0.070$) with far-field contrast $0.1188\pm0.0304$ at $T=0.070$, giving $\Upsilon_{\rm geom}^D(4;R_{\rm int})=+0.0660\pm0.0458$ ($/T=+0.330\pm0.229$), $-0.0102\pm0.0236$ ($/T=-0.089\pm0.205$), and $-0.0074\pm0.0039$ ($/T=-0.106\pm0.055$) at $T=0.200, 0.115, 0.070$.

4. **Force-cache diagnostics and bulk box-size check.** [replay/force_audit.cpp](replay/force_audit.cpp) exercises the two cache operations noted in Section 4 of [solution.md](solution.md):

```bash
mkdir -p .tmp
g++ -O3 -std=c++17 -fopenmp -march=native -I. replay/force_audit.cpp -o .tmp/force_audit
OMP_NUM_THREADS=1 .tmp/force_audit
```

For $N=144$ and seed 12345, cached and recomputed pair forces differed by $14.5744$ after the final preparation swap batch; in a high-overlap test ($Q=0.9876$), sampling pair energies changed the stored force by $0.1256$, and restoring the bias reduced the difference to zero. Sensitivity runs with the same seeds tested both fixes:
- Preserving the bias force during radial sampling alone at $T=0.200$, $R=4$ ($M=6$): $0.2618\pm0.0220$ ($D=0.578$, 3 traversals).
- Refreshing pair forces after preparation swaps **and** preserving the bias force during radial sampling: warm bulk ($T=0.200, M=8$) gave $0.1741\pm0.0131$ ($D=0.460$, $3.125$ traversals) vs $0.1900\pm0.0151$ ($0.80\sigma$); cold bulk ($T=0.070, M=8$) gave $0.0228\pm0.0020$ ($D=0.746$, 0 traversals) vs $0.0209\pm0.0016$ ($0.70\sigma$); warm $R=4$ ($T=0.200, M=6$) gave $0.2325\pm0.0179$ ($D=0.568$, 3 traversals) vs $0.2422\pm0.0310$ ($0.27\sigma$).
- Larger periodic bulk box checks with the unmodified code ($N=100, L=10, M=8$): at $T=0.200$ (seed 10200), $e_b=0.2026\pm0.0080$ ($D_b=0.476$, $1.500$ traversals) versus $0.1900\pm0.0151$ at $N=64$ ($0.74\sigma$); at $T=0.070$ (seed 10070), $e_b=0.0227\pm0.0037$ ($D_b=0.733$, 0 traversals) versus $0.0209\pm0.0016$ at $N=64$ ($0.42\sigma$), giving $\Upsilon_{\rm app}(4)/T=0.396\to0.194$ and $\Upsilon_{\rm geom}^D(4;R_{\rm int})/T=-0.159$ at $T=0.070$.
The simulator [rfot_ups.cpp](rfot_ups.cpp) is preserved unchanged for reproducibility.

5. **IS endpoint spot-checks.** Running `is_swap` at $N=576$, $R=8$ (30 parents, 120 pairs, `eq_rounds=500`, seeds 30200 and 30070) gave $Y_{\rm IS}(8)=0.0924\pm0.0026$ at $T=0.200$ and $0.2910\pm0.0024$ at $T=0.070$, compared with $0.0866\pm0.0026$ and $0.2951\pm0.0026$ in `rfot_ups_data.json`. Both confirm the factor-of-three increase on cooling while illustrating the finite 30-parent-pool variation noted in Section 2.4 of [solution.md](solution.md).

## Sources and scope

The problem statement, posted issue, review rounds and original files supplied the scope, data and code. Literature consulted: [Guiselin, Tarjus and Berthier (2022), Sections III and IV.B](https://arxiv.org/pdf/2201.10183) for the cavity method, [Cammarota et al. (2009), Eqs. (8)–(9)](https://arxiv.org/pdf/0904.1522) for surface energies of exchanged inherent structures, [Ozawa et al. (2019)](https://arxiv.org/pdf/1905.08179) for the exponent proposals, and [Pica Ciamarra (2026), Eq. (3)](https://arxiv.org/pdf/2610.36071) for the RFOT scaling context.

The finite-temperature mismatch free-energy coefficient between actual amorphous states, whether it is proportional to $T$, and the geometric contribution to the published cavity decrease remain open.
