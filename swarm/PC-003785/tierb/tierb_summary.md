# PC-003785 Tier B Summary: 3+1D Octant Pure-Cartesian BSSN (`T^3` vs. `FLRW` vs. `AF`, Matched $L_4$ Profiles)

**Verdict:** `partial` (together with Tier A's 1+1D spherical $\Pi_0 \neq 0$, localized shear, and Starobinsky plateau checks, Tier B compares matched-profile `T3`, `FLRW`, and `AF` boundaries for 3+1D non-spherical $\ell=2$ prolate/oblate lumps at $\epsilon=0, \psi=1, \Pi=0, A_{ij}^{\rm TT}=0, V=\frac12 m^2\phi^2$ with constraint-induced longitudinal shear $A_{ij} \neq 0$. Still open: resolving sub-percent `AF`-vs.-`FLRW` and `T3`-vs.-`FLRW` threshold shifts at higher resolution, combined $\Pi \neq 0$ and free $A_{ij}^{\rm TT}$ gravitational waves, non-quadratic 3+1D potentials, trapped-throat strong branches, and the periodic causal-origin question.)

---

## 1. Formulation, Matched Initial Data, and Reproduction

- **Code:** `bssn3d_oct.cpp` (compiled zero warnings: `g++ -O3 -std=c++17 -fopenmp -Wall -Wextra bssn3d_oct.cpp -o bssn3d_oct`).
- **20 evolved fields:** $(\chi=\psi^{-4}, \tilde\gamma_{ij}, K, \tilde A_{ij}, \tilde\Gamma^i, \alpha, \phi, \Pi)$, zero shift ($\beta^i = 0$), modified `1+log` slicing (arXiv:2607.06441 Eq. 34), 4th-order centered FD + KO6 (`ko_eps=0.05`) + RK4. BSSN Ricci/Christoffel operators verified numerically on a random unimodular non-conformally-flat metric to `7e-8`.
- **Matched initial profile (`--prof_mode lp --prof_p 4 --per_norm 0`):**
  - Earlier drafts used $\phi = \phi_{\rm bg} + (\phi_0 - \phi_{\rm bg}) G(x,y,z)$ with $\phi_{\rm bg} = 0.55$ on `FLRW`/`T3` and $0$ on `AF`, reducing the lump amplitude by $17.2\%$ ($2.644$ vs. $3.194$) and producing an artificial $+10.1\text{--}11.0\%$ `AF`-vs.-`FLRW` threshold shift.
  - Both `FLRW` and `T3` now use the **peak-matched $L_4$ floor**:
    $$\phi(x,y,z) = \left[(\phi_0^4 - \phi_{\rm bg}^4)\,G(x,y,z)^4 + \phi_{\rm bg}^4\right]^{1/4},$$
    where $G(x,y,z) = \exp(-((x^2+y^2)/a^2 + z^2/c^2))$ on `AF`/`FLRW` and the unsubtracted periodic lattice sum (`per_norm = 0`) on `T3` when $L/a < 4$ or $L/c < 4$, with matched proper-volume radius $R_{\rm vol} = (a^2 c)^{1/3}$ ($\psi=1$ initially). This matches $\phi(0) = \phi_0$ identically and matches the core lump profile and curvature to $O((\phi_{\rm bg}/\phi_0)^4) = 8.8\times 10^{-4}$, smoothly flooring at $\phi_{\rm bg} = 0.55$ near $r \approx 1.33\,R_{\rm vol}$.
  - Only scalar momentum $\Pi = 0$ and free transverse-traceless shear $A_{ij}^{\rm TT} = 0$ vanish initially; non-uniform $K = -\sqrt{24\pi\rho + \frac32 \bar A_{ij}\bar A^{ij}}$ generates substantial longitudinal shear $\bar A_{ij} = 2\partial_i\partial_j U - \frac23\delta_{ij}\nabla^2 U$ via Picard + Red-Black SOR solution of $\nabla^2 U = \frac12(K - K_{\rm bg})$.
  - `T3`: Cartesian three-torus (reflective octant at $x,y,z = 0, L$, uniform grid, $K_{\rm bg} = \langle K\rangle_{T^3}$).
  - `FLRW`: $\phi_{\rm bg} = 0.55$, $\sinh$-stretched ($\lambda = 2.8, L = 24$), exact 0D FLRW ODE + Sommerfeld outer BC, $K_{\rm bg} = -0.5166$.
  - `AF`: $\phi_{\rm bg} = 0$, $\sinh$-stretched ($\lambda = 2.8, L = 24$), $K_{\rm bg} = 0$, smooth Painlevé–Gullstrand monopole subtraction.
- **Origin-extrapolated diagnostic (`N_extrap_0`):** $O(\Delta x_0^4)$ even extrapolation from $(\Delta x_0/2, \Delta x_0/2, \Delta x_0/2)$ to $(0, 0, 0)$, removing the cell-center offset that penalized uniform-grid `T3` relative to $\sinh$-stretched `FLRW`/`AF`.
- **Reproduction commands:**
  - `OMP_NUM_THREADS=2 python3 -u run_tierb_id_audit.py` -> `tierb_initial_shear_K.csv`
  - `OMP_NUM_THREADS=2 python3 -u run_tierb_thresh_conv.py` -> `tierb_matched_profile_check.csv`, `results_tierb_thresh_conv.json`, `tierb_thresh_conv_{runs,summary}.csv`
  - `OMP_NUM_THREADS=2 python3 -u run_tierb.py` -> `results_tierb.json`, `tierb_{af60,matched_Rvol3_n48,thresholds,box_t3,convergence}.csv`
  - `python3 plot_tierb_rev.py` -> `fig4_3d_nonspherical_bias.png`, `fig5_3d_boxsize_and_conv.png`, `fig6_3d_thresh_convergence.png`.

---

## 2. Initial Longitudinal Shear and Mean Curvature Across Boundaries (`tierb_initial_shear_K.csv`)

With matched $L_4$ profiles, **central shear $|A|(0)$ now aligns within $4\text{--}8\%$ across `T3`, `FLRW`, and `AF`** (whereas the old additive profile reduced `FLRW` central shear by $31\text{--}45\%$). Exterior peak shear $\max\sqrt{A_{ij}A^{ij}}$ (peaking near the $L_4$ transition elbow in `FLRW`/`T3`) and $K_{\rm bg}$ still differ across boundaries due to the $\psi=1$ constraints and topology; all quoted 3+1D shifts include this constraint-induced initial-data difference:

| Group / $R_{\rm vol}$ | Shape ($c/a$) | Domain (`prof`, $n, L$) | $\max|A_{ij}|$ | $\max\sqrt{A_{ij}A^{ij}}$ | $\max\omega_A$ | $|A|(0)$ | $K_{\rm bg}$ | $K(0)$ | $K_{\rm corner}$ |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| Sph. check $4.667$ | spherical (1.0) | `T3` ($L_4$, 40, 14) | 0.9275 | 1.1376 | 0.8479 | 0.0000 | -0.8219 | -3.0019 | -0.5166 |
| Sph. check $4.667$ | spherical (1.0) | `FLRW` ($L_4$, 40, 24) | 0.8278 | 1.0317 | 0.8157 | 0.0000 | -0.5166 | -3.0002 | -0.5174 |
| Sph. check $4.667$ | spherical (1.0) | `FLRW` (add., 40, 24) | 0.6066 | 0.7472 | 0.6212 | 0.0000 | -0.5166 | -3.0001 | -0.5176 |
| Sph. check $4.667$ | spherical (1.0) | `AF` ($L_4$, 40, 24) | 0.7145 | 0.8766 | 1.0074 | 0.0000 | 0.0000 | -3.0002 | -0.1066 |
| Near-60 $R=5.715$ | oblate (0.5) | `T3` ($L_4$, 48, 14) | 0.9831 | 1.2047 | 0.8755 | **0.5091** | -0.9576 | -3.0652 | -0.5180 |
| Near-60 $R=5.715$ | oblate (0.5) | `FLRW` ($L_4$, 48, 24) | 0.9032 | 1.1065 | 0.8535 | **0.5110** | -0.5166 | -3.0647 | -0.5186 |
| Near-60 $R=5.715$ | oblate (0.5) | `FLRW` (add., 48, 24) | 0.6642 | 0.8135 | 0.7134 | 0.2968 | -0.5166 | -3.0220 | -0.5191 |
| Near-60 $R=5.715$ | oblate (0.5) | `AF` ($L_4$, 48, 24) | 0.8391 | 1.0277 | 1.0108 | **0.5323** | 0.0000 | -3.0701 | -0.1321 |
| Near-60 $R=5.054$ | spherical (1.0) | `T3` / `FLRW` / `AF` ($L_4$, 48) | 0.89 / 0.79 / 0.67 | 1.09 / 0.96 / 0.82 | 0.84 / 0.80 / 1.01 | 0 / 0 / 0 | -0.85 / -0.52 / 0 | -3.00 / -3.00 / -3.00 | -0.52 / -0.52 / -0.11 |
| Near-60 $R=5.474$ | prolate (2.0) | `T3` ($L_4$, 48, 14) | 0.9458 | 1.1936 | 0.8676 | **0.0729** | -0.9239 | -3.0022 | -0.5184 |
| Near-60 $R=5.474$ | prolate (2.0) | `FLRW` ($L_4$, 48, 24) | 0.8487 | 1.0705 | 0.8340 | **0.0841** | -0.5166 | -3.0019 | -0.5182 |
| Near-60 $R=5.474$ | prolate (2.0) | `FLRW` (add., 48, 24) | 0.6130 | 0.7811 | 0.6673 | 0.0392 | -0.5166 | -3.0004 | -0.5186 |
| Near-60 $R=5.474$ | prolate (2.0) | `AF` ($L_4$, 48, 24) | 0.7197 | 0.9110 | 1.0104 | **0.0781** | 0.0000 | -3.0016 | -0.1252 |
| Matched $R=3.0$ | oblate / sph. / prolate | `T3` / `FLRW` / `AF` ($L_4$, 48) | — | 2.26 / 2.31 / 2.24 (obl) | — | 1.72 / 1.71 / 1.77 (obl) | -0.86 / -0.52 / 0 | — | — |

---

## 3. Profile-Matching Audit & Fixed-Time ($t = 4.0$) 60 e-Fold Threshold Study (`run_tierb_thresh_conv.py`)

### 3.1 Direct Profile-Matching Audit at $n = 32, t = 2.0$ at the AF Threshold Radii (`tierb_matched_profile_check.csv`, `fig6` left)
| Shape ($R_{\rm vol}$) | `AF` $N_{\rm extrap,0}$ | `FLRW` additive ($\Delta$ vs. AF) | `FLRW` $(g^4+0.55^4)^{1/4}$ ($\Delta$) | `FLRW` peak-$L_4$ ($\Delta$) | `FLRW` peak-$L_6$ ($\Delta$) | `T3` $L=14$ peak-$L_4$ ($\Delta$) |
|---|---:|---|---|---|---|---|
| **oblate** (`5.7147`) | 60.1038 | 60.9946 (`+0.8908`) | 60.1494 (`+0.0456`) | **60.1189 (`+0.0151`)** | *(blew at $n=32$)* | 60.2539 (`+0.1501`) |
| **spherical** (`5.0540`) | 60.1140 | 60.9491 (`+0.8351`) | 60.1497 (`+0.0357`) | **60.1192 (`+0.0052`)** | 60.1140 (`+0.0000`) | 60.1517 (`+0.0377`) |
| **prolate** (`5.4742`) | 60.1094 | 60.9653 (`+0.8559`) | 60.1400 (`+0.0306`) | **60.1095 (`+0.0001`)** | 60.1041 (`-0.0053`) | 60.1901 (`+0.0807`) |

Matched `FLRW` ($L_4$) agrees with `AF` within **`0.0001` to `0.015` e-folds** across all three shapes (and un-normalized $(g^4+0.55^4)^{1/4}$ within `0.031` to `0.046` e-folds), completely eliminating the legacy additive `+0.84` to `+0.89` e-fold bias.

### 3.2 Full 2-Point Bracketed 60 e-Fold Thresholds at Fixed $t = 4.0$ (`tierb_thresh_conv_summary.csv`, `fig6` right)
At $n = 32$, the steeper $L_4$ transition elbow blows up between $t = 2$ and $t = 4$ for non-spherical `FLRW`/`T3` (spherical remains stable at $n = 32$: `AF = 5.0525`, `FLRW = 5.0495` [`+0.06%`], `T3 = 5.0182` [`-0.62%`]). At $n = 48$, **all 9 shape $\times$ domain combinations run cleanly to $t = 4.0$** (`blew = False`, `bh = False`, `bdry_hit = False`, `al_min >= 0.925`, `H_l2 = 5.5e-3` to `3.7e-2`):

| Shape ($c/a$) | $n$ | `AF` `R60_orig` (`R60_cell`) | `FLRW` $L_4$ `R60_orig` (`R60_cell`) | `T3` $L=14$ $L_4$ `R60_orig` (`R60_cell`) | **`AF / FLRW`** (`orig`) | **`T3 / FLRW`** (`orig`) | Legacy add. `FLRW` |
|---|---:|---|---|---|---|---|---|
| **oblate (0.5)** | 48 | 5.7147 (5.7514) | 5.7053 (5.7411) | 5.6651 (5.7802) | **`+0.17%`** | **`-0.70%`** | `5.1499` (`+10.97%`) |
| **spherical (1.0)** | 32 | 5.0525 (5.1411) | 5.0495 (5.1382) | 5.0182 (5.2915) | `+0.06%` | `-0.62%` | `4.5861` (`+10.17%`) |
| **spherical (1.0)** | 48 | 5.0540 (5.0931) | 5.0512 (5.0921) | 5.0464 (5.1635) | **`+0.06%`** | **`-0.10%`** | `4.5888` (`+10.14%`) |
| **prolate (2.0)** | 48 | 5.4742 (5.5135) | 5.4741 (5.5135) | 5.4527 (5.5742) | **`+0.00%`** | **`-0.39%`** | `4.9575` (`+10.42%`) |

**Conclusions:**
1. **`AF` vs. matched `FLRW` is sub-percent (`0.00%` to `+0.17%` at $n=48$):** Matching the lump profile collapses the previously claimed `+10.1%` to `+11.0%` shift to `+0.17%` (oblate), `+0.06%` (spherical; identical at $n=32$ and $n=48$), and `+0.00%` (prolate)—all sub-percent and unresolved at $n = 48$. Note also that 3+1D spherical `AF` (`5.0540`) and `FLRW` (`5.0512`) agree with 1+1D fixed-$t=4.0$ `AF` (`5.0590`) and `FLRW` (`5.0496`) to `0.10%` and `0.03%` respectively.
2. **`T3` ($L=14$) vs. matched `FLRW` is also sub-percent (`-0.70%` to `-0.10%` at $n=48$):** Spherical `T3/FLRW` shrinks from `-0.62%` at $n=32$ to `-0.10%` at $n=48$, while oblate (`-0.70%`) and prolate (`-0.39%`) remain within sub-percent and unresolved at $n = 48$.

---

## 4. Benchmarks, Matched $R_{\rm vol} = 3.0$, Box-Size Convergence, and Constraint Convergence (`run_tierb.py`)

### 4.1 Exp B1: Benchmarks (Unchanged)
- Homogeneous `T3_n16`: `N_ext=65.0007`, `H_l2=5.15e-08`; homogeneous `FLRW_n24`: `N_ext=65.0007`, `H_l2=5.15e-08`.
- Spherical `AF(60)` (`n=32, L=24, lam=2.8`): `sig=1.8: 0.70(B)`, `2.0: 40.37(B)`, `2.2: 42.62(B)`, `2.5: 44.98(I,B)`, `3.0: 48.27(I,B)`, `4.0: 52.71(I)`, `5.0: 55.24(I)`.

### 4.2 Exp B2: Matched $\ell = 2$ Comparison at $R_{\rm vol} = 3.0$ ($48^3$, fixed $t = 1.5$, matched $L_4$)
| Shape ($c/a$) | $(a, c)$ | Domain | $N_{\rm extrap,0}$ | $N_{\rm extrap}$ | `blew` / `bh` | $\max\|\mathcal{H}\|_2$ | `bdry_hit` |
|---|---|---|---:|---:|---|---:|---|
| oblate (0.5) | (3.780, 1.890) | `T3` ($L=12$) | 52.1709* | 52.1709* | T / T | *(blew at elbow)* | F, F |
| oblate (0.5) | (3.780, 1.890) | `FLRW` | 52.1242* | 52.1242* | T / T | `1.87e-01` | F, F |
| oblate (0.5) | (3.780, 1.890) | `AF` | 52.1011 | 52.0634 | F / F | `3.69e-02` | F, F |
| spherical (1.0) | (3.000, 3.000) | `T3` ($L=12$) | 52.9830 | 52.9212 | F / F | `3.67e-02` | F, F |
| spherical (1.0) | (3.000, 3.000) | `FLRW` | 52.8933 | 52.8824 | F / F | `6.91e-02` | F, F |
| spherical (1.0) | (3.000, 3.000) | `AF` | 52.8827 | 52.8718 | F / F | `6.15e-03` | F, F |
| prolate (2.0) | (2.381, 4.762) | `T3` ($L=12$) | 51.9582 | 51.9510 | F / T | `1.27e-01` | F, F |
| prolate (2.0) | (2.381, 4.762) | `FLRW` | 51.8489 | 51.8632 | F / F | `1.52e-01` | F, F |
| prolate (2.0) | (2.381, 4.762) | `AF` | 51.8231 | 51.8375 | F / F | `7.95e-03` | F, F |

*\*At steep oblate $R_{\rm vol} = 3.0$ ($c = 1.890$), the $z$-axis $L_4$ transition elbow is under-resolved at $n = 48$ and blows up before $t = 1.5$ on `FLRW` and `T3`. For spherical and prolate (all `blew = False`), matching profiles collapses the old `AF`-vs.-`FLRW` gap from ~1.7–1.8 e-folds to `0.011` e-folds (spherical) and `0.026` e-folds (prolate).*

### 4.3 Exp B4 & B5: Box-Size Convergence, Outer $L$-Independence, and Constraint Convergence (prolate $R_{\rm vol}=3.0, t=1.5$ & spherical $R_{\rm vol}^{(60)}, t=4.0$)
- **`T3` box-size scan (prolate $R_{\rm vol}=3.0, t=1.5$, fixed $\Delta x = 0.25$, matched $L_4$):** `L=8 (n=32): 51.9319 (H=2.78e-1)`, `L=10 (n=40): 51.9425 (1.78e-1)`, `L=12 (n=48): 51.9582 (1.27e-1)`, `L=14 (n=56): 51.9740 (9.65e-2)` vs. `FLRW (n=48)`: `51.8489`.
- **Outer $L$-independence (prolate $R_{\rm vol}=3.0, n=48, t=1.5$, `bdry=False` throughout):**
  - `FLRW` (`L = 20, 24, 32`): `51.8487, 51.8489, 51.8486` (**`0.0003` e-fold spread**).
  - `AF` (`L = 20, 24, 32`): `51.8230, 51.8231, 51.8229` (**`0.0002` e-fold spread**).
- **Constraint convergence (`fig5` right):**
  - At $R_{\rm vol}^{(60)}$ (`spherical`, $t = 4.0$, `n = 32 -> 48`, `tierb_thresh_conv_summary.csv`): `AF` `H_l2 = 2.34e-2 -> 8.59e-3` ($p = 2.47$), `FLRW` ($L_4$) `5.22e-2 -> 1.65e-2` ($p = 2.84$), `T3` ($L_4$) `1.55e-2 -> 5.54e-3` ($p = 2.54$).
  - At steep prolate $R_{\rm vol} = 3.0, t = 1.5$ (`tierb_convergence.csv`): `AF` converges smoothly (`H_l2 = 4.36e-2 -> 2.41e-2 -> 7.95e-3`, $p = 2.06, 2.73$; $N_{\rm orig} = 52.23 \to 51.92 \to 51.82$), whereas `FLRW` ($L_4$) blows up at the $L_4$ transition elbow on coarse $n = 32$ (`H = 4.04e+5`) before stabilizing at $n = 48$ (`N_orig = 51.8489, H = 1.52e-1`, within `0.026` e-folds of `AF`).
