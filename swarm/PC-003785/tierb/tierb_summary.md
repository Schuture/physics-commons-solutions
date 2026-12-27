# PC-003785 Tier B Summary: 3+1D Octant Pure-Cartesian BSSN (`T^3` vs. `FLRW` vs. `AF`)

**Verdict:** `partial` (together with Tier A's 1+1D spherical $\Pi_0 \neq 0$, localized shear, and plateau checks, Tier B extends the matched `T^3` vs. `FLRW` vs. `AF` boundary comparison to 3+1D non-spherical $\ell=2$ prolate/oblate lumps at $\epsilon=0, \Pi=0, A_{ij}^{\rm TT}=0, V=\frac12 m^2\phi^2$ with constraint-induced longitudinal shear $A_{ij} \neq 0$. Still open: resolving sub-percent `T^3`-vs.-`FLRW` threshold shifts, combined $\Pi \neq 0$ and free $A_{ij}^{\rm TT}$ gravitational waves, non-quadratic 3+1D potentials, trapped-throat strong branches, and the periodic causal-origin question.)

---

## 1. Formulation, Initial Data, and Reproduction
- **Code:** `bssn3d_oct.cpp` (compiled zero warnings: `g++ -O3 -std=c++17 -fopenmp -Wall -Wextra bssn3d_oct.cpp -o bssn3d_oct`).
- **20 evolved fields:** $(\chi=\psi^{-4}, \tilde\gamma_{ij}, K, \tilde A_{ij}, \tilde\Gamma^i, \alpha, \phi, \Pi)$, zero shift ($\beta^i = 0$), modified `1+log` slicing (arXiv:2607.06441 Eq. 34), 4th-order centered FD + KO6 (`ko_eps=0.05`) + RK4. BSSN $\tilde R_{ij}$, $R^\chi_{ij}$, $\Gamma^k_{ij}$, $D^2\alpha$, $\tilde\Gamma^i$ verified numerically against direct Ricci/Christoffel formulas on a random unimodular non-conformally-flat metric to `7e-8` (FD truncation error).
- **Initial data ($\epsilon=0, \psi=1, \Pi=0, A_{ij}^{\rm TT}=0$, with non-zero constraint-induced longitudinal shear $A_{ij}$):**
  - Centered $\ell=2$ lump $\phi = \phi_{\rm bg} + (\phi_0 - \phi_{\rm bg})\exp(-((x^2+y^2)/a^2 + z^2/c^2))$ with matched proper-volume radius $R_{\rm vol} = (a^2 c)^{1/3}$ ($\psi=1$ initially).
  - Only the scalar momentum $\Pi$ and the free transverse-traceless part $A_{ij}^{\rm TT}$ vanish initially. Because $\psi = 1$ (${}^{(3)}R = 0$) makes $K = -\sqrt{24\pi\rho + \frac32 \bar A_{ij}\bar A^{ij}}$ spatially non-uniform, the momentum constraint $D_j \bar A^j{}_i = \frac23 D_i K$ generates a **non-zero longitudinal traceless extrinsic curvature** $\bar A_{ij} = 2\partial_i\partial_j U - \frac23\delta_{ij}\nabla^2 U$ via Picard iteration of $\nabla^2 U = \frac12(K - K_{\rm bg})$ (Red-Black SOR).
  - `T3`: true Cartesian three-torus (reflective octant at $x,y,z=0,L$, period $2L$; uniform grid, $\lambda=0$, symmetric image sum when $L/\sigma < 4$, solvability offset $K_{\rm bg} = \langle K\rangle_{T^3}$).
  - `FLRW`: $\phi_{\rm bg} = 0.55$, analytic $\sinh$-stretching $x(\xi) = L\sinh(\lambda\xi)/\sinh\lambda$ ($\lambda=2.8, L=24$), exact 0D FLRW ODE + Sommerfeld outer BC, $K_{\rm bg} = -\sqrt{24\pi V(0.55)} = -0.5166$.
  - `AF`: $\phi_{\rm bg} = 0$, $\sinh$-stretched ($\lambda=2.8, L=24$), $K_{\rm bg} = 0$, smooth Painlevé–Gullstrand monopole subtraction $U_{\rm PG} = -\frac23 C_{\rm pg}(r^2+r_c^2)^{1/4}$ ($r_c=2.0$) handling the exact $r^{-3/2}$ exterior tail.
- **Origin-extrapolated diagnostic (`N_extrap_0`):** The cell-centered grid places `(NG,NG,NG)` at $(\Delta x_0/2, \Delta x_0/2, \Delta x_0/2)$, introducing an $O(\Delta x_0^2)$ offset in $\phi_c$ and $N_{\rm extrap}$ that is $\sim 3\times$ larger on uniform-grid `T3` than on $\sinh$-stretched `FLRW`/`AF`. `bssn3d_oct.cpp` now emits both the original cell-center `N_extrap` (for backward reproducibility) and the $O(\Delta x_0^4)$ even-extrapolated origin value `N_extrap_0` using $u(0) = u_{000} - w_0[(u_{100}-u_{000})+(u_{010}-u_{000})+(u_{001}-u_{000})]$ with $w_0 = x_0^2/(x_1^2 - x_0^2)$.
- **Reproduction commands:**
  - `OMP_NUM_THREADS=2 python3 -u run_tierb_id_audit.py` -> `tierb_initial_shear_K.csv`
  - `OMP_NUM_THREADS=2 python3 -u run_tierb_thresh_conv.py` -> `results_tierb_thresh_conv.json`, `tierb_thresh_conv_runs.csv`, `tierb_thresh_conv_summary.csv`
  - `python3 plot_tierb_rev.py` -> `fig6_3d_thresh_convergence.png`
  - `OMP_NUM_THREADS=2 python3 -u run_tierb.py` -> original `results_tierb.json`, `tierb_{af60,matched_Rvol3_n48,thresholds,box_t3,convergence}.csv`, `fig4_3d_nonspherical_bias.png`, `fig5_3d_boxsize_and_conv.png`.

---

## 2. Initial Longitudinal Shear and Mean Curvature Across Boundaries (`tierb_initial_shear_K.csv`)

Within the conformally flat $\psi = 1$ ($\epsilon = 0, \Pi = 0, A_{ij}^{\rm TT} = 0$) CTTK family, initial mean curvature $K$ and longitudinal shear $A_{ij}$ **cannot be matched identically across `T3`, `FLRW`, and `AF`** for matched $\phi(x)$:
- `AF` has asymptotic vacuum $K_\infty = 0$ (with a Painlevé–Gullstrand exterior shear tail reaching $\omega_A \equiv A_{ij}A^{ij}/(\frac23 K^2) \approx 1$), whereas `FLRW` approaches $K_\infty = -0.5166$ (smaller radial drop $\Delta K$ and smaller shear).
- On `T3`, the far-corner mean curvature matches `FLRW` ($K_{\rm corner} = -0.517$ to $-0.518$), **but** solvability of $\nabla^2 U = \frac12(K - K_{\rm bg})$ requires subtracting the box average $K_{\rm bg} = \langle K\rangle_{T^3} \in [-0.933, -0.810]$, which is more negative than $-0.5166$ and adds periodic-image tidal shear, raising $\max\sqrt{A_{ij}A^{ij}}$ above `FLRW`.
- Meanwhile, forcing constant mean curvature ($K = \text{const}$, $A_{ij} = 0$ identically) corresponds to the $\epsilon = 1$ Lichnerowicz branch, which has no constraint solution above $\sigma \approx 0.76\,L_{\rm infl}$ (arXiv:2509.26470; Tier A Exp. 1).

**Therefore, all quoted 3+1D boundary shifts include this constraint-induced difference in initial mean curvature $K$ and longitudinal shear $A_{ij}$.** Quantitative values (`|A| \equiv \sqrt{A_{ij}A^{ij}}`, `|A_{ij}|` = max component, `A_0 = |A|(0)`):

| Group / $R_{\rm vol}$ | Shape ($c/a$) | Domain ($n, L$) | $\max|A_{ij}|$ | $\max\sqrt{A_{ij}A^{ij}}$ | $\max\omega_A$ | $|A|(0)$ | $A_{zz}(0)$ | $K_{\rm bg}$ | $K(0)$ | $K_{\rm corner}$ |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Sph. check $4.667$ | spherical (1.0) | `T3` (40, 14) | 0.7193 | **0.8816** | 0.7402 | 0.0000 | 0.0000 | **-0.8488** | -3.0011 | -0.5166 |
| Sph. check $4.667$ | spherical (1.0) | `FLRW` (40, 24) | 0.6066 | **0.7472** | 0.6212 | 0.0000 | 0.0000 | **-0.5166** | -3.0001 | -0.5176 |
| Sph. check $4.667$ | spherical (1.0) | `AF` (40, 24) | 0.7145 | **0.8766** | 1.0074 | 0.0000 | 0.0000 | **0.0000** | -3.0002 | -0.1066 |
| Near-60 $R=5.10$ | oblate (0.5) | `T3` (48, 14) | 0.8064 | 0.9881 | 0.8181 | 0.4415 | +0.3605 | -0.9331 | -3.0498 | -0.5182 |
| Near-60 $R=5.10$ | oblate (0.5) | `FLRW` (48, 24) | 0.7687 | 0.9415 | 0.7449 | 0.4435 | +0.3621 | -0.5166 | -3.0489 | -0.5184 |
| Near-60 $R=5.10$ | oblate (0.5) | `AF` (48, 24) | 0.9724 | 1.1909 | 1.0120 | 0.7063 | +0.5767 | 0.0000 | -3.1225 | -0.1226 |
| Near-60 $R=4.57$ | spherical (1.0) | `T3` (48, 14) | 0.7245 | 0.8879 | 0.7400 | 0.0000 | 0.0000 | -0.8402 | -3.0006 | -0.5166 |
| Near-60 $R=4.57$ | spherical (1.0) | `FLRW` (48, 24) | 0.6150 | 0.7589 | 0.6279 | 0.0000 | 0.0000 | -0.5166 | -3.0001 | -0.5175 |
| Near-60 $R=4.57$ | spherical (1.0) | `AF` (48, 24) | 0.7258 | 0.8917 | 1.0095 | 0.0000 | 0.0000 | 0.0000 | -3.0001 | -0.1035 |
| Near-60 $R=4.94$ | prolate (2.0) | `T3` (48, 14) | 0.7888 | 0.9685 | 0.8386 | 0.0524 | -0.0428 | -0.8953 | -3.0018 | -0.5181 |
| Near-60 $R=4.94$ | prolate (2.0) | `FLRW` (48, 24) | 0.6650 | 0.8438 | 0.6985 | 0.0339 | -0.0277 | -0.5166 | -3.0004 | -0.5181 |
| Near-60 $R=4.94$ | prolate (2.0) | `AF` (48, 24) | 0.7821 | 0.9908 | 1.0108 | 0.1692 | -0.1381 | 0.0000 | -3.0074 | -0.1171 |
| Matched $R=3.0$ | oblate (0.5) | `T3` / `FLRW` / `AF` | 1.44 / 1.47 / 1.83 | 1.76 / 1.80 / 2.24 | 0.89 / 0.87 / 1.01 | 1.37 / 1.35 / 1.77 | +1.12 / +1.11 / +1.45 | -0.86 / -0.52 / 0 | -3.45 / -3.43 / -3.71 | -0.52 / -0.52 / -0.09 |
| Matched $R=3.0$ | spherical (1.0) | `T3` / `FLRW` / `AF` | 0.96 / 0.88 / 1.04 | 1.17 / 1.08 / 1.28 | 0.81 / 0.76 / 1.01 | 0 / 0 / 0 | 0 / 0 / 0 | -0.81 / -0.52 / 0 | -3.01 / -3.00 / -3.00 | -0.52 / -0.52 / -0.08 |
| Matched $R=3.0$ | prolate (2.0) | `T3` / `FLRW` / `AF` | 1.09 / 1.02 / 1.22 | 1.38 / 1.29 / 1.54 | 0.86 / 0.83 / 1.01 | 0.53 / 0.53 / 0.77 | -0.44 / -0.43 / -0.63 | -0.85 / -0.52 / 0 | -3.09 / -3.07 / -3.15 | -0.52 / -0.52 / -0.09 |

For non-spherical lumps ($c/a \neq 1$), the quadrupole distortion induces substantial shear even **at the origin** ($|A|(0) = 1.35\text{--}1.77$ for oblate and $0.53\text{--}0.77$ for prolate at $R_{\rm vol}=3.0$), with `AF` carrying $31\text{--}45\%$ higher central shear than `FLRW` and `T3`.

---

## 3. Threshold Resolution Study Across All Three Shapes (`run_tierb_thresh_conv.py`)

### 3.1 Diagnosis of the Original Unconverged `T3`-vs.-`FLRW` Shift (+2.0% to +2.7%)
Rerunning the original `stop_on_infl=1` cell-center spherical threshold points confirms the lack of convergence:
- `T3` ($R=4.667, L=14$): $N_{\rm extrap} = 60.0006$ ($n=48, t=2.370$), $60.0773$ ($n=56, t=2.197$), $60.1626$ ($n=64, t=1.914$).
- `FLRW` ($R=4.573, L=24$): $N_{\rm extrap} = 60.0001$ ($n=48, t=2.013$), $59.9932$ ($n=56, t=2.189$), $59.9861$ ($n=64, t=2.324$).

Two numerical artifacts drove the spurious `+2.0% to +2.7%` `T3/FLRW` shift in the original `n = 48` table:
1. **Cell-center evaluation offset $O(\Delta x_0^2)$:** Evaluating $(\phi, \Pi, K, \alpha)$ at cell center $(\Delta x_0/2, \Delta x_0/2, \Delta x_0/2)$ rather than extrapolating to $(0,0,0)$ lowered $N_{\rm extrap}$ on uniform-grid `T3` ($\Delta x_0 = 14/48 = 0.292$) by $-0.222$ e-folds at $n = 48$, versus only $-0.079$ e-folds on $\sinh$-stretched `FLRW` ($\Delta x_0 = 0.171$) — a spurious $-0.143$ e-fold bias against `T3` (equivalent to $\sim +1.6\%$ in $R_{60}$).
2. **Discrete `check_every = 10` stopping jitter:** Stopping at `min_infl_tau = 0.5` sampled every 10 steps halted `T3` at $t = 2.37 \to 2.20 \to 1.91$ and `FLRW` at $t = 2.01 \to 2.19 \to 2.32$ while $N_{\rm extrap}(t)$ was still relaxing by $\sim 0.10\text{--}0.17$ e-folds toward its late-time slow-roll asymptote (similarly causing `N(T3) - N(FLRW)` at $R_{\rm vol}=3.0$ to flip sign between $n=48$ and $n=64$ in `tierb_convergence.csv`).

### 3.2 Converged Fixed-Time ($t = 4.0$) Origin-Extrapolated Resolution Ladder (`tierb_thresh_conv_summary.csv`, `fig6_3d_thresh_convergence.png`)
Evaluating at fixed late time $t = 4.0$ (`stop_on_infl = 0`, where `omV_c > 0.996`, $N_{\rm extrap}(t)$ has plateaued to $< 0.007$ e-folds, and `bdry_hit = False` on every run) with both $O(\Delta x_0^4)$ origin extrapolation (`R60_orig`) and cell-center (`R60_cell`) across all three shapes (`T3` at $L=14$, `FLRW`/`AF` at $L=24, \lambda=2.8$):

| Shape ($c/a$) | $n$ | `T3` `R60_orig` (`R60_cell`) | `FLRW` `R60_orig` (`R60_cell`) | `AF` `R60_orig` (`R60_cell`) | `AF/FLRW` (`orig`) | `T3/FLRW` (`orig`) | `T3/FLRW` (`cell`) |
|---|---:|---|---|---|---|---|---|
| **oblate (0.5)** | 32 | 5.0104 (5.3112) | 5.1370 (5.2144) | 5.7043 (5.7870) | `+11.04%` | `-2.46%` | `+1.86%` |
| **oblate (0.5)** | 48 | 5.1280 (5.2365) | 5.1499 (5.1801) | 5.7147 (5.7514) | **`+10.97%`** | `-0.43%` | `+1.09%` |
| **oblate (0.5)** | 64 / 56 | 5.1545 (5.2100) `[64]` | 5.1476 (5.1699) `[56]` | — | — | `+0.13%` | `+0.78%` |
| **spherical (1.0)** | 32 | 4.5561 (4.8063) | 4.5861 (4.6685) | 5.0525 (5.1411) | `+10.17%` | `-0.65%` | `+2.95%` |
| **spherical (1.0)** | 48 | 4.5833 (4.6892) | 4.5888 (4.6245) | 5.0540 (5.0930) | **`+10.14%`** | `-0.12%` | `+1.40%` |
| **spherical (1.0)** | 64 / 56 | 4.5853 (4.6457) `[64]` | 4.5880 (4.6133) `[56]` | — | — | `-0.06%` | `+0.70%` |
| **prolate (2.0)** | 32 | 4.9141 (5.2031) | 4.9530 (5.0339) | 5.4707 (5.5595) | `+10.45%` | `-0.79%` | `+3.36%` |
| **prolate (2.0)** | 48 | 4.9753 (5.0898) | 4.9575 (4.9927) | 5.4742 (5.5135) | **`+10.42%`** | `+0.36%` | `+1.94%` |
| **prolate (2.0)** | 64 / 56 | 4.9850 (5.0473) `[64]` | 4.9548 (4.9816) `[56]` | — | — | `+0.61%` | `+1.32%` |

**Conclusions from the threshold resolution study:**
1. **`AF` vs. `FLRW` is robustly converged:** Between $n=32$ and $n=48$, origin-extrapolated `AF/FLRW` shifts change by $\le 0.07\%$ across all three shapes, settling at **`+10.97%` (oblate), `+10.14%` (spherical), and `+10.42%` (prolate)** — i.e., **`+10.1%` to `+11.0%`** (consistent with Tier A's 1+1D spherical `+9.8%`; using `FLRW n=56` gives `+11.02%`, `+10.16%`, `+10.48%`).
2. **`T3` ($L=14$) vs. `FLRW` is sub-percent and unresolved at current grids:** Once cell-center offset and discrete stopping jitter are removed, the previously claimed `+2.0% to +2.7%` shift disappears; comparing `T3` at $n=64$ against `FLRW` at $n=56$ gives **`+0.13%` (oblate, `5.1545` vs. `5.1476`), `-0.06%` (spherical, `4.5853` vs. `4.5880`), and `+0.61%` (prolate, `4.9850` vs. `4.9548`)** — with spherical and oblate consistent with zero and prolate (tightest periodic ratio $L/c = 1.77$) still shifting by $+0.25\%$ between $n=48$ and $n=64$ (while cell-center `T3/FLRW` still drops from `+1.94%` to `+1.32%`). We therefore withdraw the `+2.0% to +2.7%` claim and report the `T3`-versus-`FLRW` 60 e-fold threshold shift at $L=14$ as **sub-percent (`-0.06%` to `+0.61%`) and unresolved** at current resolutions, matching Tier A's finding that finite-volume periodicity at $L \ge 12$ produces a much smaller 60 e-fold shift than replacing an expanding FLRW exterior by an asymptotically flat vacuum.

---

## 4. Benchmarks, Matched $R_{\rm vol}=3.0$, Box-Size Convergence, and Constraint Convergence (`run_tierb.py`)

### 4.1 Exp B1: Benchmarks
- Homogeneous `T3_n16`: `N_ext=65.0007`, `blew=False`, `H_l2=5.15e-08`, `M_l2=3.33e-16`.
- Homogeneous `FLRW_n24` (`a=1e9`): `N_ext=65.0007`, `blew=False`, `H_l2=5.15e-08`, `M_l2=5.96e-12`.
- **Spherical `AF(60)`** (`n=32, L=24, lam=2.8`, vs. arXiv:2607.06441 Fig. 9): `sig=1.8: 0.70(B)`, `2.0: 40.37(B)`, `2.2: 42.62(B)`, **`2.5: 44.98(I,B)`** (`al_min=0.459`, `bh` triggered by outward expansion proxy `tout<0`, not lapse collapse), `3.0: 48.27(I,B)`, `4.0: 52.71(I)`, `5.0: 55.24(I)`.

### 4.2 Exp B2: Matched $\ell=2$ Comparison ($R_{\rm vol}=3.0$, `quad_65`, $48^3$, `bdry_hit=(F,F)` all 9)
| Shape ($c/a$) | $(a,c)$ | Domain | $N_{\rm extrap}$ | `bh` | `id_H_l2` / `id_M_l2` | $\max\|\mathcal{H}\|_2$ / $\|\mathcal{M}\|_2$ | `sh_0 (x,z)` $\to$ `sh_in (x,z)` | `t_hc (x,z)` / `hc_in (x,z)` |
|---|---|---|---:|---|---|---|---|---|
| oblate (0.5) | (3.780, 1.890) | `T3` | 53.4505 | F | `2.22e-5` / `4.09e-3` | `1.62e-2` / `4.17e-2` | (0.38,1.38) $\to$ (T, F) | (0.66,1.40) / (T, T) |
| oblate (0.5) | (3.780, 1.890) | `FLRW` | 53.3369 | F | `4.09e-5` / `3.23e-3` | `1.74e-2` / `3.12e-2` | (0.26,1.32) $\to$ (T, F) | (0.44,0.44) / (T, T) |
| oblate (0.5) | (3.780, 1.890) | `AF` | 51.8640 | T* | `1.82e-4` / `4.44e-3` | `1.60e-1` / `2.32e-1` | (0.26,1.32) $\to$ (T, F) | (0.43,0.43) / (T, T) |
| spherical (1.0) | (3.000, 3.000) | `T3` | 54.2279 | F | `6.26e-6` / `6.37e-4` | `5.30e-4` / `1.59e-3` | (4.88,4.88) $\to$ (F, F) | (0.66,0.66) / (T, T) |
| spherical (1.0) | (3.000, 3.000) | `FLRW` | 54.2074 | F | `2.59e-5` / `6.79e-4` | `2.20e-3` / `5.52e-3` | (4.72,4.72) $\to$ (F, F) | (0.44,0.44) / (T, T) |
| spherical (1.0) | (3.000, 3.000) | `AF` | 52.4180 | F | `1.50e-4` / `1.70e-3` | `1.46e-2` / `3.59e-2` | (4.72,4.72) $\to$ (F, F) | (0.43,0.43) / (T, T) |
| prolate (2.0) | (2.381, 4.762) | `T3` | 53.3693 | F | `1.98e-5` / `1.79e-3` | `2.53e-3` / `5.57e-3` | (4.12,6.62) $\to$ (F, F) | (0.66,0.66) / (T, T) |
| prolate (2.0) | (2.381, 4.762) | `FLRW` | 53.2930 | F | `5.81e-5` / `1.54e-3` | `5.61e-3` / `1.38e-2` | (4.10,6.15) $\to$ (F, F) | (0.44,0.44) / (T, T) |
| prolate (2.0) | (2.381, 4.762) | `AF` | 51.6112 | F | `1.84e-4` / `2.63e-3` | `2.59e-2` / `5.99e-2` | (4.10,6.56) $\to$ (F, F) | (0.43,0.43) / (T, T) |

*\*`oblate AF 48^3` `bh=True` trigger & zero-shift stretching:* `bh=False` for `t=0..2.558` with `al_min=0.677`; `bh=True` fires on the final step `t=2.984` via `min_tout = -3.724e-3` at `z=3.81` due to zero-shift conformal metric stretching (`gt=[0.064, 29.44]`). At $64^3$, `bh=False` (`N_ext=51.8527`, `H_l2=7.03e-2`). Note also that the small `T3 - FLRW` sign reversal between $48^3$ and $64^3$ for oblate/prolate in `tierb_convergence.csv` reflects the `check_every=10` stopping-time jitter and cell-center offset diagnosed in Sec. 3.1.

### 4.3 Exp B4: Box-Size Convergence (`T3` $\to$ `FLRW`) and Outer $L$-Independence (`prolate c/a=2.0, R_vol=3.0`)
- `T3` ($\Delta x=0.25$): `L=6 (n=24)` failed (`blew_up=True`, excluded); `L=8 (n=32): 53.1266`, `L=10 (n=40): 53.3146`, `L=14 (n=56): 53.3903` vs. `FLRW`: `53.2930`.
- `FLRW` (`L=20, 24, 32`, `bdry=False`): `53.2892, 53.2930, 53.2892` (**`0.0038` e-fold spread**).
- `AF` (`L=20, 24, 32`, `bdry=False`): `51.6120, 51.6112, 51.6109` (**`0.0011` e-fold spread**).

### 4.4 Exp B5: Constraint Convergence Ladder (`24^3 -> 32^3 -> 48^3 -> 64^3`, prolate `c/a=2.0` + oblate `64^3`)
- `prolate T3`: `H_l2 = 1.61e-2 -> 6.94e-3 -> 2.53e-3 -> 1.11e-3` (`p = 2.92, 2.49, 2.85`); `M_l2 = 3.50e-2 -> 1.67e-2 -> 5.57e-3 -> 2.58e-3` (`p = 2.57, 2.71, 2.68`).
- `prolate FLRW`: `H_l2 = 4.12e-2 -> 1.46e-2 -> 5.61e-3 -> 2.97e-3` (`p = 3.61, 2.36, 2.21`); `M_l2 = 7.96e-2 -> 3.02e-2 -> 1.38e-2 -> 7.20e-3` (`p = 3.37, 1.94, 2.25`).
- `prolate AF`: `H_l2 = 1.59e-1 -> 8.21e-2 -> 2.59e-2 -> 3.19e-2` (the `64^3` uptick reflects a later stop `t_final=2.877` vs. `2.558` under zero-shift metric stretching; `--sor_max 6000` reduces `id_H_l2` from `1.43e-3` to `2.50e-4` with `N_ext=51.5952`, `bh=False`).
- `oblate` `64^3`: `T3 = 53.3492 (bh=F, H=1.08e-2)`, `FLRW = 53.3604 (bh=F, H=8.37e-3)`, `AF = 51.8527 (bh=F, H=7.03e-2)`.
