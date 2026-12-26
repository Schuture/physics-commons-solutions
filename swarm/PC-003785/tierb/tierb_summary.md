# PC-003785 Tier B Summary: 3+1D Octant Pure-Cartesian BSSN (`T^3` vs. `FLRW` vs. `AF`)

**Status:** Complete & isolated in `.tmp/pc003785_tierb/` (`submission/PC-003785/` Tier A left completely untouched, PASS verified in `#68`).
**Recommended combined verdict:** `partial` (together, Tier A covers 1+1D spherical $\Pi_0 \neq 0$, independent shear, Starobinsky plateau, and strong-branch curvature; Tier B directly closes the *"beyond spherical symmetry"* and *"true Cartesian $T^3$"* gaps for $\ell=2$ prolate/oblate lumps at $\epsilon=0, \Pi_0=0, V=\frac12 m^2\phi^2$. Still open: combined $\Pi_0 \neq 0$ + free $A_{ij}^{\rm TT}$ gravitational waves + non-spherical $\ell \ge 2$ plateau potentials and `eps > 0` trapped-throat strong branches.)

---

## 1. Formulation & Reproduction
- **Code:** `.tmp/pc003785_tierb/bssn3d_oct.cpp` (compiled zero warnings: `g++ -O3 -std=c++17 -fopenmp -Wall -Wextra`).
- **20 evolved fields:** $(\chi=\psi^{-4}, \tilde\gamma_{ij}, K, \tilde A_{ij}, \tilde\Gamma^i, \alpha, \phi, \Pi)$, zero shift ($\beta^i = 0$), modified `1+log` slicing (arXiv:2607.06441 Eq. 34), 4th-order centered FD + KO6 (`ko_eps=0.05`) + RK4. BSSN $\tilde R_{ij}$, $R^\chi_{ij}$, $\Gamma^k_{ij}$, $D^2\alpha$, $\tilde\Gamma^i$ verified numerically against direct Ricci/Christoffel formulas on a random unimodular non-conformally-flat metric to `7e-8` (FD truncation error).
- **Exact initial data ($\epsilon=0, \Pi=0, \psi=1$, $\mathcal{M}_i=0$ via single Poisson solve):** Centered $\ell=2$ lump $\phi = \phi_{\rm bg} + (\phi_0 - \phi_{\rm bg})\exp(-((x^2+y^2)/a^2 + z^2/c^2))$ with matched proper-volume radius $R_{\rm vol} = (a^2 c)^{1/3}$; Picard iteration of $K = -\sqrt{24\pi\rho + \frac32 \bar A_{ij}\bar A^{ij}}$, $\nabla^2 U = \frac12(K - K_{\rm bg})$ (RB-SOR), $\bar A_{ij} = 2\partial_i\partial_j U - \frac23\delta_{ij}\nabla^2 U$.
  - `T3`: true Cartesian three-torus (reflective octant at $x,y,z=0,L$, period $2L$; uniform grid, $\lambda=0$, symmetric image sum, $K_{\rm bg} = \langle K\rangle$).
  - `FLRW`: $\phi_{\rm bg} = 0.55$, analytic $\sinh$-stretching $x(\xi) = L\sinh(\lambda\xi)/\sinh\lambda$ ($\lambda=2.8, L=24$), exact 0D FLRW ODE + Sommerfeld outer BC.
  - `AF`: $\phi_{\rm bg} = 0$, $\sinh$-stretched ($\lambda=2.8, L=24$), smooth Painlevé–Gullstrand monopole subtraction $U_{\rm PG} = -\frac23 C_{\rm pg}(r^2+r_c^2)^{1/4}$ ($r_c=2.0$) handling the exact $r^{-3/2}$ exterior tail.
- **Repro command:** `OMP_NUM_THREADS=5 OPENBLAS_NUM_THREADS=1 python3 -u .tmp/pc003785_tierb/run_tierb.py` (`2771.3s`, `<1 GB` RAM; saved `results_tierb.json`, 5 CSVs, `fig4_3d_nonspherical_bias.png`, `fig5_3d_boxsize_and_conv.png`).

---

## 2. Key Quantitative Results

### 2.1 Exp B1: Benchmarks
- Homogeneous `T3_n16`: `N_ext=65.0007`, `blew=False`, `H_l2=5.15e-08`, `M_l2=3.33e-16`.
- Homogeneous `FLRW_n24` (`a=1e9`): `N_ext=65.0007`, `blew=False`, `H_l2=5.15e-08`, `M_l2=5.96e-12`.
- **Spherical `AF(60)`** (`n=32, L=24, lam=2.8`, vs. arXiv:2607.06441 Fig. 9): `sig=1.8: 0.70(B)`, `2.0: 40.37(B)`, `2.2: 42.62(B)`, **`2.5: 44.98(I,B)`** (`al_min=0.459`, `bh` triggered by outward expansion proxy `tout<0`, not lapse collapse), `3.0: 48.27(I,B)`, `4.0: 52.71(I)`, `5.0: 55.24(I)`.

### 2.2 Exp B2: Matched $\ell=2$ Comparison ($R_{\rm vol}=3.0$, `quad_65`, $48^3$, `bdry_hit=(F,F)` all 9)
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

*\*`oblate AF 48^3` `bh=True` trigger & zero-shift stretching:* `bh=False` for `t=0..2.558` with `al_min=0.677` (NO lapse collapse); `bh=True` fires **solely on the final step `t=2.984`** via the axis proxy `min_tout = -3.724e-3` at `ax=1 (z), r=3.81`, where zero-shift (`beta^i=0`) differential expansion stretches `gt` to `[0.064, 29.44]` (ratio `~460`) and drives `H_l2[4-8]=0.320`, `H_l2=0.160` (`H_inf=2.14 @ r=7.26`). At $64^3$, `bh=False` (`N_ext=51.8527`, `H_l2=7.03e-2`) reflects both finer resolution and earlier stopping (`t_final=2.558` vs. `2.984`). **CFL caveat:** `bssn3d_oct.cpp:1001` sets `c_loc = al*sqrt(chi)` omitting `1/sqrt(gt_min)` (`~3.95x` at `gt_min=0.064` in `oblate AF 48^3`, effective CFL `~0.99`, still stable).

**`R3_peak` localization (corrected from OpenMP race):** `R3pk` values in `tierb_matched_Rvol3_n48.csv` (`2.57–6.54`) **are** genuine central dynamical curvature peaks, not stretched outer-radius artifacts. Independent spatial localization (`.tmp/verify_3785_tierb/bssn3d_diag`, `LOC_DIAG=1`) confirms: `oblate AF 48^3` reaches `Rpk_in(<8)=4.530 @ r=0.15 (t=0.427)`, **`6.542 @ r=0.28 (t=0.853)`**, `3.365 @ r=0.28 (t=1.279)`; `prolate AF 48^3` reaches **`4.855 @ r=0.15 (t=0.427)`** (`3.287 @ r=0.15, t=0.853`); and `prolate T3 48^3` reaches **`2.851 @ r=0.22 (t=0.657)`**. The spurious `r_at_max_R3` values (`12.15–19.55`) recorded in the saved JSON/CSVs arose from an OpenMP race on `rpk` inside `reduction(max:Rpk)` in `compute_diag` (plus benign concurrent writes to `any_bh`); both are now fixed in `bssn3d_oct.cpp` via thread-local `(Rpk_loc, rpk_loc)` merged in `#pragma omp critical` with deterministic tie-breaking and `reduction(||:any_bh)`. Existing `results_tierb.json` and CSVs are left verbatim from `run_tierb.py`.

### 2.3 Exp B3: Critical Proper-Volume Radius $R_{\rm vol}^{\rm infl}$, $R_{\rm vol}^{(60)}$, and $\phi_0^{(60)}$ (`R_vol=4.0`)
| Shape ($c/a$) | `n` | `T3` ($L=14$) $R_{\rm infl}$ / $R_{60}$ / $\phi_0^{(60)}$ | `FLRW` $R_{\rm infl}$ / $R_{60}$ / $\phi_0^{(60)}$ | `AF` $R_{\rm infl}$ / $R_{60}$ / $\phi_0^{(60)}$ | `AF/FLRW` $R_{60}$ | `T3/FLRW` $R_{60}$ |
|---|---:|---|---|---|---|---|
| oblate (0.5) | 48 | 2.822 / 5.202 / 3.258 | 2.659 / 5.098 / 3.258 | 2.903 / 5.717 / 3.305 | `+12.1%` | `+2.0%` |
| spherical (1.0) | 32 | 2.009 / 4.789 / 3.242 | 2.172 / 4.583 / 3.227 | 2.334 / 5.098 / 3.258 | `+11.3%` | `+4.5%` |
| prolate (2.0) | 32 | 2.416 / 5.202 / 3.258 | 2.253 / 4.995 / 3.258 | 2.578 / 5.511 / 3.289 | `+10.3%` | `+4.1%` |

*(Spherical `FLRW` $R_{60}=4.583$ and `AF` $R_{60}=5.098$ agree with Tier A's `4.528` and `4.972` to `1.2%` and `2.5%`!)*

**Resolution caveat & independent `n=48` verification (`check_b3_n48.py`):** Author bisections at `n=32` have `R_vol_60` bracket width `3.3/32 = 0.103` (half-width `±0.052 ≈ ±1%`, so `oblate T3/FLRW = +2.0%` spans 1 bisection bin). Independent `n=48` bracket checks confirm `AF/FLRW` and tighten `T3/FLRW` across all three shapes:

| Shape ($c/a$) | Domain | Verified `n=48` bracket / interp $R_{60}$ | `n=48` `AF/FLRW` | `n=48` `T3/FLRW` |
|---|---|---|---|---|
| oblate (0.5) | T3 / FLRW / AF | `5.202 / 5.098 / 5.717` (already `n=48`) | `+12.1%` | `+2.0%` (1 bin) |
| spherical (1.0) | T3 / FLRW / AF | `[4.630(59.93), 4.740(60.14)]→4.667` / `[4.530(59.91), 4.640(60.14)]→4.573` / `[5.040(59.98), 5.160(60.21)]→5.049` | **`+10.4%`** | **`+2.1%`** (vs `+4.5%` at `n=32`) |
| prolate (2.0) | T3 / FLRW / AF | `[5.050(59.97), 5.150(60.14)]→5.070` / `4.940(60.001), 5.050(60.21)→4.939` / `[5.450(59.97), 5.570(60.17)]→5.468` | **`+10.7%`** | **`+2.7%`** (vs `+4.1%` at `n=32`) |

- Across all 3 shapes at `n=48`: **`AF/FLRW = +10.4%..+12.1%`** and **`T3/FLRW = +2.0%..+2.7%`** (`n=32` overestimated `T3/FLRW`).
- The **`spherical` `R_vol_infl` sign reversal** at `n=32` (`T3=2.009 < FLRW=2.172`) **disappears at `n=48`**: `T3 R=2.050` blows up (`N=37.98, bh=True, H=1.03e+17`), `T3 R=2.150` gives `N=48.60 (bh=False)`, while `FLRW R=2.100` gives `N=47.35 (bh=False)`.

### 2.4 Exp B4: Box-Size Convergence (`T3` $\to$ `FLRW`) and Outer $L$-Independence (`prolate c/a=2.0, R_vol=3.0`)
- `T3` ($\Delta x=0.25$): `L=6 (n=24): 52.8621` *(**failed run — excluded from converged limit**: `infl=False, blew_up=True, ever_bh=True, bdry_hit_z=True, H_l2=1.402, H_inf=109.5 @ r=5.38, R3_peak=136.89 @ r=5.38, min_tout=-0.337 @ z=5.12`, wall-steepening blowup near `z=L=6`; `tierb_box_t3.csv` omits a `blew` column)*, `L=8 (n=32): 53.1266`, `L=10 (n=40): 53.3146`, `L=14 (n=56): 53.3903` vs. `FLRW`: `53.2930` (converged `T3 -> FLRW` limit rests on `L=8, 10, 14`).
- `FLRW` (`L=20, 24, 32`, `dx0=0.171..0.174`, `bdry=False`): `53.2892, 53.2930, 53.2892` (**`0.0038` e-fold spread**).
- `AF` (`L=20, 24, 32`, `dx0=0.171..0.174`, `bdry=False`): `51.6120, 51.6112, 51.6109` (**`0.0011` e-fold spread** — zero shift + PG monopole subtraction eliminates Tier A's `0.5` e-fold `beta^r` tail drift!).

### 2.5 Exp B5: Convergence Ladder (`24^3 -> 32^3 -> 48^3 -> 64^3`, prolate `c/a=2.0` + oblate `64^3`)
- `prolate T3`: `N_ext = 53.7652 -> 53.6358 -> 53.3693 -> 53.3105`; `H_l2 = 1.61e-2 -> 6.94e-3 -> 2.53e-3 -> 1.11e-3` (`p = 2.92, 2.49, 2.85`); `M_l2 = 3.50e-2 -> 1.67e-2 -> 5.57e-3 -> 2.58e-3` (`p = 2.57, 2.71, 2.68`).
- `prolate FLRW`: `N_ext = 53.4742 -> 53.3447 -> 53.2930 -> 53.3258`; `H_l2 = 4.12e-2 -> 1.46e-2 -> 5.61e-3 -> 2.97e-3` (`p = 3.61, 2.36, 2.21`); `M_l2 = 7.96e-2 -> 3.02e-2 -> 1.38e-2 -> 7.20e-3` (`p = 3.37, 1.94, 2.25`).
- `prolate AF`: `N_ext = 51.8696 -> 51.6920 -> 51.6112 -> 51.5953`; `H_l2 = 1.59e-1 -> 8.21e-2 -> 2.59e-2 -> 3.19e-2`; `M_l2 = 2.87e-1 -> 1.24e-1 -> 5.99e-2 -> 5.67e-2`.
  - Why `64^3` `H_l2=3.19e-2 > 2.59e-2 (48^3)`: `64^3` stopped later (**`t_final=2.877`** vs. `2.558`) while zero-shift conformal metric stretching (`gt=[0.098, 16.93]` at `t=2.558`) drove steep `H_l2(t)` growth in `r=4..12` (`0.0150` at `t=2.13` $\to$ `0.0259` at `t=2.56`), independent of `--sor_max`.
  - Follow-up `--sor_max 6000 --sor_tol 1e-8` on `64^3` (fixing early SOR stop at 1500 iters): `prolate AF` `id_H_l2: 1.43e-3 -> 2.50e-4`, `id_M_l2: 1.26e-2 -> 2.33e-3`, `N_ext=51.5952`, `H_l2=3.19e-2`, `M_l2=5.67e-2`, `bh=False`; `oblate AF` `id_H_l2: 1.44e-3 -> 2.31e-4`, `id_M_l2: 1.25e-2 -> 2.93e-3`, `N_ext=51.8527`, `H_l2=7.03e-2`, `M_l2=1.26e-1`, `bh=False`.
- `oblate` `64^3`: `T3 = 53.3492 (bh=F, H=1.08e-2, M=1.57e-2)`, `FLRW = 53.3604 (bh=F, H=8.37e-3, M=1.69e-2)`, `AF = 51.8527 (bh=F, H=7.03e-2, M=1.26e-1)`.
