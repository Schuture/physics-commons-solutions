# PC-006002: Rapid Compression of a Dilute 3D Binary Hard-Sphere Fluid — Gardner Marginality Study

## Main Claim (Partial Result)

For a 3D 50:50 binary mixture of frictionless hard spheres (diameter ratio $\sigma_L/\sigma_S = 1.4$) equilibrated in the dilute fluid at $\phi_{\mathrm{eq}} = 0.30$ (strictly below the onset density $\phi_{\mathrm{on}} \approx 0.50$) and rapidly compressed at fixed waiting time $c_w \le 512$ collisions/particle:

- **Established over $N = 128\text{–}512$ in ballistic event-driven MD (`LS`) and athermal inflation + FIRE (`CM`), at protocol-specific matched pressures:** Replicate-controlled, waiting-time-growing, drift-filtered collective growth of within-sample bounded clone overlap susceptibility ($\chi_{AB}^{(q),\mathrm{in}}$ and cage-relative bounded $\chi_{AB}^{(q_{\mathrm{CR}}),\mathrm{in}}$) occurs over $N = 128 \to 256 \to 512$ in `LS` ($Z \approx 305\text{–}807$) and in `CM` at matched $Z \approx 1535$ (where `CM` enters its decompression-reversible regime).
- **Not established / still open:** Continued `LS` growth beyond $N = 512$ at fixed $c_w = 512$ (`LS` $N = 1024$ expanded to $N_s = 20$ samples across 10 independent replicates is inconclusive beyond $N = 512$, and both $N = 1024$ and the 2-sample $N = 2048$ check bend below the $N = 128\text{–}512$ power-law extrapolation); uniform monotonic $N$-growth across all three crunching schemes (`LS`, `MC`, `CM`) at a single common pressure; a Gardner-diverging spatial correlation length $\xi_{AB}$ from momentum-conserving NVE $S_{AB}(k)$ (which already grows with $N$ at $Z \approx 40\text{–}43$); and multi-level ultrametric tree hierarchy above an exact finite-$N_c$ Euclidean star-topology null.

See [solution.md](solution.md) for the full analysis, benchmarks, statistical tests, and explicit scope boundaries.

## Key Quantitative Summary (Matched Pressures, $c_w = 512$)

All susceptibility comparisons are strictly at matched pressure bins (`summary_matched_pressure.csv`), never combining peak values across different pressures:

| Scheme | Matched pressure bin | $N = 128$ ($\chi_q$ / $\chi_{q_{\mathrm{CR}}}$) | $N = 256$ ($\chi_q$ / $\chi_{q_{\mathrm{CR}}}$) | $N = 512$ ($\chi_q$ / $\chi_{q_{\mathrm{CR}}}$) | $N = 1024$ ($\chi_q$ / $\chi_{q_{\mathrm{CR}}}$) | Status |
|---|---|---:|---:|---:|---:|---|
| `LS` | `z=0` ($Z \approx 40\text{–}43$, baseline) | $13.7 \pm 1.0$ / $11.7 \pm 0.8$ (`Ns=48`) | $11.5 \pm 1.0$ / $10.4 \pm 1.1$ (`15`) | $12.4 \pm 1.7$ / $9.8 \pm 1.4$ (`9`) | $16.6 \pm 2.0$ / $12.3 \pm 1.6$ (`20`) | Flat ($p_{\mathrm{MWU}} \ge 0.17$) |
| `LS` | `z=2` ($Z \approx 300\text{–}344$) | $32.0 \pm 2.5$ / $29.0 \pm 2.4$ | $44.9 \pm 4.4$ / $37.7 \pm 3.5$ | $60.7 \pm 7.9$ / $49.6 \pm 6.4$ | $81.4 \pm 9.9$ / $67.1 \pm 8.0$ | Established $128\text{–}512$ ($p_{\mathrm{rep}} \le 0.0008$); $1024>512$ $p_{\mathrm{MWU}} = 0.115$, $p_{\mathrm{rep}} = 0.035/0.022$ |
| `LS` | `z=3` ($Z \approx 701\text{–}807$) | $35.7 \pm 3.4$ / $32.3 \pm 3.3$ | $50.4 \pm 3.9$ / $44.0 \pm 4.0$ | $97.5 \pm 8.9$ / $81.5 \pm 7.1$ | $96.5 \pm 16.5$ / $75.1 \pm 12.6$ | Established $128\text{–}512$ (every step $p_{\mathrm{MWU}} \le 0.005$, $p_{\mathrm{rep}} \le 0.024$); $1024$ inconclusive beyond $512$ ($p_{\mathrm{MWU}} = 0.89/0.93$) |
| `MC` | `z=3` ($Z \approx 605\text{–}636$) | $53.0 \pm 11.3$ / $47.5 \pm 10.1$ (`Ns=6`) | $46.3 \pm 7.6$ / $40.3 \pm 6.7$ (`5`) | $90.9 \pm 24.3$ / $73.0 \pm 18.3$ (`3`) | — | Unresolved ($p_{\mathrm{MWU}} = 0.13$) |
| `MC` | `z=4` ($Z \approx 1527\text{–}1594$) | $33.9 \pm 13.3$ / $30.7 \pm 11.8$ | $36.6 \pm 7.0$ / $29.7 \pm 3.8$ | $109.0 \pm 23.1$ / $97.8 \pm 23.6$ | — | Jump at $N=512$ ($p_{\mathrm{MWU}} = 0.024$, $N_s=3$), flat $128 \to 256$ |
| `CM` | `z=3` ($Z \approx 614\text{–}625$) | $41.5 \pm 9.0$ / $36.7 \pm 8.3$ (`Ns=8`) | $43.9 \pm 9.5$ / $36.5 \pm 8.4$ (`6`) | $54.7 \pm 11.9$ / $46.1 \pm 11.2$ (`6`) | — | Unresolved ($p_{\mathrm{MWU}} = 0.17$; aging dominates) |
| `CM` | `z=4` ($Z \approx 1525\text{–}1562$) | $16.3 \pm 2.7$ / $15.9 \pm 2.8$ | $36.0 \pm 4.3$ / $30.8 \pm 3.7$ | $74.8 \pm 10.3$ / $66.6 \pm 9.3$ | — | Established monotonic $>4\times$ growth ($p_{\mathrm{MWU}} = 0.00033$, consecutive $512>256$ $p_{\mathrm{MWU}} \le 0.013$) |

- **Expanded `LS` $N = 1024$ audit ($N_s = 20$, 10 independent replicates) & paired $c_w = 1024$ check:** Maximum single-sample share drops from $57.3\%$ ($N_s=4$) to $16.9\%$ (`z=3`) and $15.7\%$ (`z=2`). At `z=3` ($Z \approx 701$), leave-one-out means ($85.8 / 68.0$) and per-sample medians ($55.2 / 47.4$) remain below $N = 512$ ($97.5 / 81.5$; $1024>512$ $p_{\mathrm{MWU}} = 0.89/0.93$, $p_{\mathrm{rep}} = 0.56/0.69$). Both $N = 1024$ ($96.5 \pm 16.5$) and the 2-sample $N = 2048$ check ($129.7 \pm 11.3$) fall below the $N = 128\text{–}512$ power-law extrapolation ($\chi_q \propto N^{0.73}$ predicting $153$ and $253$). Doubling $c_w$ to $1024$ on paired trajectories (`CONV_CW1024_LS_*`: $N=128, 512, 1024$, $N_s=16, 9, 10$) preserves strong $512 > 128$ growth (`z=3`: $42.2 \to 105.2$ in $\chi_{q_{\mathrm{CR}}}$, $p_{\mathrm{MWU}} = 0.00016$; `z=4`: $53.3 \to 99.5$, $p = 0.013$) while $N=1024$ still does not separate above $N=512$ at any pressure bin ($p_{\mathrm{MWU}} \ge 0.17$; `z=3`: $127.3 / 103.0$, $p = 0.93$).
- **Drift-filtered bounded $\chi_{q_{\mathrm{CR}}}$ vs. unbounded $\chi_{\mathrm{CR}}$:** Unbounded cage-relative $\chi_{\mathrm{CR}}$ stays flat ($11.9, 5.5, 12.6, 12.0$ at `LS` `z=3`) because heavy single-particle displacement tails inflate $\mathrm{Var}_i(\Delta_{ab,i}^{\mathrm{CR}})$. Bounding via $q_{ab,i}^{\mathrm{CR}} = \exp(-|\mathbf{u}_i^{ab,\mathrm{CR}}|^2 / 2 a_{\mathrm{CR}}^2)$ suppresses tail outliers while filtering affine drift, retaining $78\text{–}90\%$ of $\chi_q$ and its full $N=128\text{–}512$ growth.
- **Waiting-time aging ($c_w = 16 \to 512$):** Both $\chi_q$ and $\chi_{q_{\mathrm{CR}}}$ grow $11\times\text{–}51\times$ across sizes and schemes, ruling out stationary harmonic phonons.
- **Decompression reversibility (full data ranges in `summary_decomp.csv` for $Z \ge 600$, `z=3..5`):**
  - `LS` ($N = 128\dots 2048$): $\langle\Delta_{ab}^{\mathrm{dec}}\rangle/\langle\Delta_{ab}^{\mathrm{ref}}\rangle \in [0.95, 1.32]$, $q_{\mathrm{dec}}/q_{\mathrm{ref}} \in [0.94, 1.03]$.
  - `MC` ($N = 128\dots 512$, including `MC N=256`, $N_s=5$): $[0.77, 1.16]$, $q_{\mathrm{dec}}/q_{\mathrm{ref}} \in [0.95, 1.06]$.
  - `CM` ($N = 128\dots 512$): $[0.88, 1.26]$, $q_{\mathrm{dec}}/q_{\mathrm{ref}} \in [0.81, 1.05]$ (transitioning from irreversible aging $1.23\text{–}1.55$ at $Z \approx 260\text{–}625$ to near-complete reversibility $0.88\text{–}1.20$ at $Z \ge 1520$).
- **Ultrametricity ($N_c = 24$, $N = 128$):** Against an exact finite-$N_c$ Euclidean star-topology null, no excess ultrametricity is established in `LS` ($\Delta K_{\mathrm{star}} \in [-0.041, -0.006]$ for $Z \ge 360$) and only intermittent clustering appears in `MC`.

## Files & Reproduction

- `solution.md`: Full technical report, derivations, benchmarks, tables, and scope limits.
- `result.json`: Structured claim, verification log, and open questions.
- `hs_gardner.cpp`: Self-contained C++17 simulation code (`bench_eos`, `bench_cm`, `probe_thermal`, `inflight`).
- `data/`: Per-sample `*_pairs.csv`, `*_decomp.csv`, `*_jam.csv`, and `*_gaps.csv` files for all `LS` (`N=128..512` 3 replicates each; `N=1024` 10 replicates `r1`–`r10`), `MC`, `CM`, and `-O3` (no `-march=native`) control runs.
- `analyze.py`, `make_figures.py`: Recompute all `table_*.csv`, `summary_*.csv`, and `fig1`–`fig4` directly from `data/`.
- `reproduce.sh`:
  - `bash reproduce.sh analyze` (~3–4 min): Recomputes all tables and figures from `data/`.
  - `bash reproduce.sh quick` (~4–5 min): Compiles `hs_gardner.cpp` and runs BMCSL EOS, CM onset, and small 3-scheme checks.
  - `bash reproduce.sh full`: Reproduces the complete multi-$N$, 3-scheme, independent-seed replicate production suite.

Reference compiler/hardware for bit-identical replay: `g++ 11.4.0 -O3 -march=native -std=c++17` on x86_64 AMD EPYC 7302 (AVX2 + FMA). Chaotic EDMD under different CPU ISAs or without `-march=native` produces independent statistical realizations matching within the independent-seed replicate spread (`summary_replicates.csv`).
