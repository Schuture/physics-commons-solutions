# PC-015712: Arrangement and Orientation of Dislocation Scars in Large Spherical Crystals

Complete write-up: [solution.md](solution.md). Machine-readable summary: [result.json](result.json).

## Main Quantitative Results

### 1. Continuum + Read–Shockley Preferred Arm Number $m^*(R/a)$ (All $12m$ Individual Arm Angles Optimized)

For 12 icosahedral $+1$ disclinations dressed by $m$ equal-charge ($1/m$), full-length ($\theta_c = \cos^{-1}(5/6) = 33.56^\circ$) radial tilt walls, optimizing all $12m$ individual arm angles with exact analytical gradients ($|g|_\infty \le 3.7\times 10^{-11}$ at $n_q=24$, verified via strictly positive-definite $12m\times 12m$ Hessians for all $m=1\text{--}10$ and $n_q=16, 24, 32, 48\to\infty$ convergence; `bnt_free_arms_opt.py`, `bnt_free_arms_opt.json`) shows that equal-angle ($2\pi/m$) stars are not stationary for $m\notin\{1,5\}$ and yields well-separated arm ground states:

| $m$ | $E_{\text{free}}^*(n_q=24)/(YR^2)$ | Restricted equal-angle $E_{\text{eq}}^*(n_q=24)$ | Point group ($\|G\|$) | Intra-vertex gaps (deg) |
|---:|---:|---:|---|---|
| 1 | `0.01596703` | `0.01596703` | $T_h$ (24) | `360.00` (all face-directed $36.00^\circ$) |
| 2 | `0.00312097` | `0.00371451` | $T_h$ (24) | `[129.90, 230.10]` (bent $129.90^\circ$) |
| 3 | `0.00107920` | `0.00124737` | $S_6$ (6) | `[95.41, 141.10]` |
| 4 | `0.00048319` | `0.00063344` | $D_3$ (6) | `[69.55, 103.26]` |
| 5 | `0.00021287` | `0.00021287` | Chiral $I$ (60) | `[72.00, 72.00]` ($\alpha^*=19.57^\circ$) |
| 6 | `0.00014454` | `0.00017528` | $D_3$ (6) | `[51.06, 66.52]` |
| 7 | `0.00008433` | `0.00010118` | $S_6$ (6) | `[43.53, 58.29]` |
| 8 | `0.00005540` | `0.00006863` | $S_6$ (6) | `[37.93, 51.77]` |
| 9 | `0.00004007` | `0.00005226` | $C_2$ (2) | `[32.49, 46.02]` |
| 10 | `0.00002544` | `0.00003501` | Chiral $I$ (60) | `[31.89, 40.11]` (alternating) |

Balancing $E_{\text{free}}^*(m)/(YR^2)$ against the exact Read–Shockley finite-spacing energy $0.19409855\,(a/R)\ln m$ gives the strictly ordered lower-envelope preferred sequence **$m = 1 \to 2 \to 3 \to 4 \to 5 \to 7 \to 8 \to 10$** ($n_q=24$, zero free parameters):

- **$1\to 2$:** $R_c/a = 10.47$ ($N_c = 1{,}592$)
- **$2\to 3$:** $R_c/a = 38.55$ ($N_c = 21{,}558$)
- **$3\to 4$:** $R_c/a = 93.69$ ($N_c = 127{,}362$)
- **$4\to 5$:** $R_c/a = 160.22$ ($N_c = 372{,}510$) — $m=4$ is strictly lowest across $R/a\in(93.69, 160.22)$ (no direct $3\to 5$ transition)
- **$5\to 7$:** $R_c/a = 508.07$ ($N_c = 3.75\times 10^6$) — narrowly bypasses $m=6$ (pairwise $5\to 6$: $517.93$; $6\to 7$: $496.89$)
- **$7\to 8$:** $R_c/a = 895.99$ ($N_c = 1.16\times 10^7$)
- **$8\to 10$:** $R_c/a = 1445.71$ ($N_c = 3.03\times 10^7$) — bypasses $m=9$ (pairwise $8\to 9$: $1491.40$)

*(For comparison within the restricted equal-angle $2\pi/m$ family only, `bnt_12angle_opt.json` gives $1\to 2\to 3\to 4\to 5$ at $R_c/a = 10.98, 31.90, 90.94, 102.97$ and $5\to 7$ at $584.4$.)*

### 2. Arm-Length Dependence & Chiral $I$ Bifurcation

- At short finite-size arm lengths ($\theta_{\text{end}} \le 20^\circ$), individual-arm relaxation changes energies by $\le 0.014\%$ for $m=2, 3, 4$, growing sharply only near the Voronoi boundary ($\beta_{\text{NN}}/2 = 31.72^\circ \to \theta_c = 33.56^\circ$).
- For $m=5$, fully unlocked 60-angle optimization preserves exact $72.00^\circ$ spacing at every length: achiral $I_h$ face-directed $\alpha^* = 36.00^\circ = \pi/5$ for $\theta_{\text{end}} \le 29^\circ$, bifurcating above $\theta_{\text{end}} \approx 29^\circ\text{--}30^\circ$ into uniform chiral $I$ symmetry ($\alpha^* = 19.57^\circ$ at $\theta_c$, $3.80\times$ below $0^\circ$ and $2.18\times$ below $36^\circ$).

### 3. Microscopic Interaction Dependence (Riesz $s=0\text{--}12$ and Yukawa $\kappa a=2, 4, 6$)

- Exact 2D triangular-lattice Poisson ratio is $\nu(s)=1$ ($0\le s\le 2$) and $(s+6)/(3s+2)$ ($s>2$); Yukawa spans $\nu=0.9608$ ($\kappa a=0.5$) to $0.5354$ ($\kappa a=8$). Converged flat symmetric-tilt GB energy ratios $E_d(7.34^\circ)/E_d(27.80^\circ) \in [2.69, 2.85]$ are nearly universal.
- Local spherical relaxations across 10 potentials (`panelA_phase_exact.tsv`, `panelB5800_exact.tsv`, `panelB9900_exact.tsv`, `cross_relax_summary.tsv`) show that strengthening 5/7 steric asymmetry and a monotone BNT core-energy shift drive universal collapse of tight 11-site $m=5$ rosettes at $s=12$ (100% in $N=1382, 2000, 2502, 2832$ and 12/12 in $N=9912$) and monotonic suppression of mean $m$ at shorter range.

## Standalone Verification & Files

Run all analytic, Ewald, $12m$-angle free-arm ($m=1\text{--}10$, $n_q=24$, pure NumPy — no C compiler required), equal-angle comparison, Panel A/B, and GB checks in ~10 seconds:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 reproduce_verify.py
```

Key files:
- `solution.md`, `result.json`, `ISSUE.md`, `RESPONSE.md`: complete write-up and summaries.
- `bnt_free_arms_opt.py`, `free_arms_engine.c`, `bnt_free_arms_opt.json`: unconstrained $12m$-angle global optimizer ($m=1\text{--}10$), C engine, and converged data.
- `bnt_12angle_opt.py`, `bnt_12angle_opt.json`: restricted equal-angle ($2\pi/m$) 12-orientation comparison and $m=5$ chiral profile.
- `reproduce_verify.py`, `continuum_arms.py`, `discrete_bnt_arms.py`, `bnt_12vertex_arms.py`, `flat_constants.py`: standalone verification and analytic/continuum scripts.
- `sphere_opt.c`, `flat_disl.c`: C optimizers for spherical and flat-space relaxations.
- `panelA_phase_exact.tsv`, `panelB5800_exact.tsv`, `panelB9900_exact.tsv`, `cross_relax_summary.tsv`, `ed_all_s.tsv`, `ccd_s1_energies.tsv`, `ccd_s1_motifs.txt`, `*.log`: primary numerical datasets and logs.
