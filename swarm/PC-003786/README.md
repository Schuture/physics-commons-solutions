# PC-003786: Robustness of Multifield Inflation to Strongly Inhomogeneous Initial Conditions (1+1D Planar Full GR)

Standalone full-GR 1+1D planar numerical relativity codes, scripts, and data comparing a matched single-field Starobinsky plateau control against two-field models across classes (i) light uncoupled, (ii) potential-coupled, and (iii) hybrid plateau potentials.

> **Scope:** All PDE simulations are scoped to **1+1D planar symmetry** on periodic $T^1$ ($x \in [0, L]$, retaining the full $3\times 3$ symmetric spatial metric $\gamma_{ij}$ and extrinsic curvature $K_{ij}$). For **classes (i)–(ii)** (Starobinsky plateau, dynamically ending at $V(0,0)=0$), reported thresholds mark where no spatial region completes 60 accelerated e-folds. For **class (iii)** (hybrid plateau models, where the control $V(\phi,0) \ge V_0 > 0$ never exits inflation dynamically), all reported thresholds count only **60 accelerated e-folds in the pre-waterfall valley before $\phi$ reaches $\phi_c$** ($|\phi| > \phi_c$ and $|\chi| < 0.5 M$ for two-field runs; $|\phi| > \phi_c$ for the control); they are **not** thresholds above which no region completes 60 total accelerated e-folds, and **the waterfall stage itself is not tested** (see Section 4.4 of [solution.md](solution.md) and [data/waterfall_audit.json](data/waterfall_audit.json)).

## Headline Results (Regime A, $k/H_0 = 1.0$, $N = 256$)

Matching conventions:
- **Convention (a) [fixed total $\Omega$ budget]:** Fixed $\Omega_{\rm grad,tot}^{\rm tgt} = 0.05$ (split equally between $\phi,\chi$), bisecting $\Omega_{\rm kin,tot}^{\rm tgt}$ and reporting post-constraint $\Omega_{\rm kin,tot}^0 + \Omega_\sigma^0$.
- **Convention (b) [fixed inflaton fluctuation + added $\chi$]:** Fixed inflaton gradient $r_{g\phi} = 0.25$ in the **common control energy unit** $V(\phi_0,0)$ with equal added $r_{g\chi} = r_{g\phi}$ and $r_{k\chi} = r_{k\phi}$, bisecting $r_{k\phi}^{\rm crit} = \frac{1}{2}\dot\phi_{\rm nom}^2 / V(\phi_0,0)$.

| Case | Criterion | Conv (a) $\Omega_{kt}^{\rm tgt}$ | Conv (a) $\Omega_{kt}^0+\Omega_\sigma^0$ | Conv (b) $r_{k\phi}^{\rm crit}$ [$V(\phi_0,0)$] | Gradient rescue $r_{g\phi}^{\min}$ ($r_{k\phi}=5$) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Control (1-field Starobinsky, $\phi_0=6$)** | $N_{\rm acc}\ge 60$ | `0.7172` | `0.7193` | `3.285` | `0.586` |
| **(i) Light uncoupled** ($m_\chi/H = 0\text{--}0.3$) | $N_{\rm acc}\ge 60$ | **RAISES** (`0.7942–0.7974`) | **RAISES** (`0.7949–0.7978`) | **LOWERS** (`2.980–3.051`) | **Harder** (`0.840`) |
| **(ii) Potential-coupled** ($\lambda_g = g^2/V_0 = 0.05\text{--}5.0$) | $N_{\rm acc}\ge 60$ | **RAISES** (`0.7963 → 0.8997`) | **Crossover** (`0.7805 → 0.5151`, lowers for $\lambda_g \ge 1.0$) | **Crossover** (`3.051` at `0.05`, **RAISES** `3.566 → 6.449` for $\lambda_g \ge 0.2$) | **Easier** (`0.770 → 0.148`) |
| **(iii) Smooth hybrid `hybM1`** ($M=1.0, \phi_c=2.5, c_\phi=2.0, \phi_0=5.5$, $V(\phi_0,0)=2.9554\,V_0$; ctrl `0.6646` / `2.716` $= 8.03\,V_0$) | **Pre-waterfall only** ($N_{\rm val}\ge 60$ before $\phi_c$; waterfall not tested) | **Crossover** (`0.7525` at $\chi_0=0.05,0.25$; `0.7214` at `0.50`; **LOWERS** to `0.6442` at `0.90`) | **Crossover** (`0.6956, 0.6940` vs `0.6667` ctrl; **LOWERS** to `0.6633 → 0.5899` at $\chi_0=0.50,0.90$) | **Crossover:** slight dip to `2.590` (`7.66 V0`) at $\chi_0=0.05$, then **RAISES** monotonically: `2.795` (`8.26 V0`, $\chi_0=0.25$) → `3.042` (`8.99 V0`, `0.50`) → `3.365` (`9.95 V0`, `0.90`; same-sign `2.679 → 3.519`); post-constraint $\Omega_{kt}^0+\Omega_\sigma^0$ drops `0.6889 → 0.5850` | **Crossover:** `0.974` (`0.05`) → `0.839` (`0.25`) → `0.703` (`0.50`) → `0.558` (`0.90`, vs `0.810` ctrl) |

- **No pure-gradient failure up to York saturation:** At $r_{k\phi}=0.25$, all tested models pass 60 e-folds up to $r_{g\phi}=500$ ($\Omega_{\rm grad,tot}^0 = 0.723\text{--}0.906$; already before $\phi_c$ in the hybrid models).
- **Waterfall-stage & robustness audit ([data/waterfall_audit.json](data/waterfall_audit.json)):** At the instant $\phi_{\max}$ crosses $\phi_c = 2.5$ across all `hybM1` Conv (b) fail brackets, $\max_x|\chi| \le 8.1\times 10^{-5}$ globally and $|\chi| \sim 7\times 10^{-38}$ at the peak-$\phi$ patch. Above the pre-waterfall threshold (e.g., $\chi_0=0.90, r_{k\phi}=3.5$), post-$\phi_c$ evolution adds tens of classical e-folds (`37.9%` of grid points $\ge 60$ with $N_{\rm acc}^{\max}=68.21$ at $\max|\chi|=0.634$, reaching `66.0%` and $N_{\rm acc}^{\max}=103.13$ by $t=1500$), while `hybM1_ctrl` inflates eternally without a $\phi_c$ cutoff ($V \ge V_0 > 0$), and classical post-$\phi_c$ evolution fails mesh convergence across $N=128,256,512$ at unresolved $\mathbb{Z}_2$ domain walls (`59.861 → 60.516 → 60.520` at $\chi_0=0.90, r_{k\phi}=10.0$; `max_M` diverges linearly `9.88 → 21.47 → 38.92`). Removing the early-transient $|\chi|<0.5 M$ gate (`--hyb_chi_gate 0`) shifts pre-$\phi_c$ thresholds by only `+1.8–2.5%` (`2.636 → 2.847 → 3.102 → 3.450`, preserving the exact crossover). Independent BSSNOK vs. tetrad-CMC cross-validation on `hybM1` agrees to 10 digits on initial data and `1.3e-5–2.0e-3` in $\phi_{\max}$ at $H=0.10$; all five `hybM1` Conv (a) brackets are confirmed at $N=512$ and all five Conv (b) rows are confirmed at $N=1024$ (`max_H=1.9e-10–1.3e-9`); `hybM1_c0.90` satisfies exact 4th-order PDE convergence ($p=3.98\text{--}4.00$), time-step/KO/gauge/geodesic/scale invariance, and upward shifts across $k/H_0 \in \{0.5, 1.0, 2.0\}$ (while anti-phase $\Delta\chi=\pi$ flips $r_{k\phi}^{\rm crit}$ to `1.570` below control via local stabilizing-wall depletion).

## Files

- [solution.md](solution.md): Complete write-up, tables, convergence checks, physical mechanisms, waterfall audit, and open limitations.
- [result.json](result.json): Structured summary of claim, verification, closest prior results, and open questions.
- `bssn1d_2field.cpp`: Production 1+1D planar full-GR BSSNOK two-field solver (4th-order FD, RK4, spectral York initial data, cosmological damped $1+\log$ slicing).
- `tetrad_cmc_2field.cpp`: Independent 1+1D planar orthonormal-tetrad CMC two-field solver (plus rigid-FLRW mode for EPR benchmarks).
- `run_all.py`: Benchmarks, Regime A bisections, sensitivity scans, 4-resolution PDE/threshold convergence, and CFL halving.
- `run_followup.py`, `run_followup_part2.py`: Homogeneous ODE baselines, momentum-shear decomposition, strong TT shear, clean coupled gradient rescue, low-$V_0$ Regime B, quantum-runaway $B_{\rm multi}$ audit, exact scale invariance, and BSSNOK-vs-tetrad cross-code validation.
- `run_hybrid_revision.py`: Common-unit $V(\phi_0,0)$ pre-waterfall valley thresholds for `hybM1` ($N=128,256,512$, opposite- and same-sign momentum, Conv (a) & (b), gradient rescue, pure-gradient checks, homogeneous ODE baseline) and secondary `hybM0.5`.
- `run_waterfall_audit.py`: Class (iii) pre-waterfall $\chi$-damping (`[W1]`), post-$\phi_c$ waterfall and eternal-control tests (`[W2]`), 3-resolution $\mathbb{Z}_2$ domain-wall non-convergence (`[W3]`), homogeneous ODE vs. quantum-floor comparison (`[W4]`), early $|\chi|<0.5M$ gate sensitivity (`[W5]`), BSSNOK-vs-tetrad `hybM1` cross-code validation (`[W6]`), $N=512$/$1024$ bracket confirmations (`[W7]`/`[W7b]`/`[W11]`), $N_e=54$ sensitivity (`[W8]`), `hybM1` 4th-order PDE convergence (`[W9]`), dt/KO/gauge/scale invariance (`[W10]`), and $k/H_0$ & $\Delta\chi$ sensitivity (`[W12]`).
- `data/`: Reproducible JSON/CSV datasets (`benchmarks.json`, `thresholds_regimeA.csv/.json`, `sensitivity.csv`, `convergence.json`, `convergence_pde.csv`, `convergence_thresholds.csv`, `followup_part2.json`, `hybrid_revision.json`, `waterfall_audit.json`, plus explicitly superseded legacy `thresholds_regimeB.csv`).

## Build & Reproduction

```bash
mkdir -p ../.tmp/pc003786
g++ -O3 -std=c++17 -o ../.tmp/pc003786/bssn1d_2field bssn1d_2field.cpp -lm
g++ -O3 -std=c++17 -o ../.tmp/pc003786/tetrad_cmc_2field tetrad_cmc_2field.cpp -lm

OMP_NUM_THREADS=1 python3 -u run_all.py
OMP_NUM_THREADS=1 python3 -u run_followup.py
OMP_NUM_THREADS=1 python3 -u run_followup_part2.py
OMP_NUM_THREADS=1 python3 -u run_hybrid_revision.py
OMP_NUM_THREADS=1 python3 -u run_waterfall_audit.py
```
