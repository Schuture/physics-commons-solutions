# Mechanical Rigidity of Spanning Contact Networks in 3D Shear-Thickening Suspensions (PC-007921)

## Executive Summary

**Answer: Yes.** In 3D inertialess, non-Brownian shear-thickening suspensions of bidisperse spheres under Lees–Edwards simple shear (`mu_s = 1.0`, `sigma_tilde = 100`, `kn_tilde = 1000`, `N = 250, 500, 1000`), an exact 3D infinitesimal rigidity-matrix decomposition (distinguishing 3-constraint sticking contacts from 1-constraint normal-only sliding contacts) reveals a **sharp, discontinuous (first-order) spanning-rigidity precursor** emerging in the **still-flowing regime** at `phi in [0.55, 0.56]` (`eta_r ≈ 1060–2064`), i.e., `Delta phi ≈ 0.02–0.03` below the Maron–Pierce rheological divergence: **log-weighted fit** **`phi_m = 0.5778 ± 0.0029`** (`alpha = 1.418 ± 0.268`), **unweighted fit** **`phi_m = 0.5854 ± 0.0054`** (`alpha = 2.487 ± 0.922`) — both consistent with the Mari et al. 2014 3D LF-DEM benchmark `phi_J^{mu=1} ≈ 0.58`.

Five quantitative findings resolve the question and explain why simpler 3D proxies fail:

1. **Discontinuous jump to 3D-wrapping, shear-blocking rigidity (`f_rig` gap).** Across all **148 clean zero-phantom 3D snapshots** (39 runs; `N = 250, 500, 1000`, all strictly `d <= a_i + a_j`), **121** have `f_rig = 0`, **2** have `0 < f_rig <= 0.01` (`n1000_p54_s100_fix/snap_g0.500` and `n1000_p55_s100_fix/snap_final`, single `K_4` tetrahedra with `f_rig = 4/1000 = 0.004`), **0** fall in `(0.01, 0.55)`, and **25** jump directly to `f_rig in [0.564, 0.944]`. Every rigid snapshot (`25/25`) wraps all three periodic axes (`wx = wy = wz = 1`, `xy_rank = 2`, `wrap_dim = 3`) and blocks affine simple shear (`sb = 1`, `||c_gamma_perp|| / ||c_gamma|| > 0`); `0/123` non-rigid snapshots wrap `y` or block shear. *(On the `N <= 500` subset alone — 35 runs / 138 snapshots — `115` have `f_rig = 0`, `0` fall in `(0, 0.55)`, and `23` lie in `[0.564, 0.944]`.)*
2. **Precursor well below flow arrest—and strictly self-contained (`S*`).** Introducing a fixed-point deletion test `S* = lim_{t} largest_rigid_cluster(R[S_t])` separates truly self-contained rigid cores (`N_0(R[S*]) = 3`, zero internal zero modes when all external particles are deleted) from roller-braced clusters (`S_0 > 0, S* = 0`). At **`N = 1000, phi = 0.56`** (clean zero-phantom run), `snap_g0.500` (`eta_r = 1060.0`, `C_net = 11.456`) exhibits a **roller-braced 782-sphere spanning cluster** (`78.2%`, `N_ss = 8`, `wrap_dim = 3, sb = 1`, collapsing `1000 -> 782 -> 8 -> 0`), while `snap_final` (`eta_r = 998.1`, `C_net = 11.227`) is floppy (`f_rig = 0.000`). At **`N = 1000, phi = 0.57`** (`eta_r = 2814.3`, still flowing below `phi_m`), a **788-sphere strictly self-contained core (`78.8%`)** spans all three directions and blocks shear (`1000 -> 817 -> 791 -> 788 -> 788`, `N_0 = 3`, `N_ss = 69`, `C_net(S*) = 12.168`, `C_ind(S*) = 11.9924`, `rel_perp = 0.0313`, `max_edge_rig = 4.86e-12`, `sv_gap = 7.30e10`, **`rank = 4725` invariant over `tau in [10^-11, 10^-5]`**). Across `N = 250, 500, 1000`, coexistence of `S* > 0` and roller-braced `S* = 0` marks the onset band (`phi = 0.55–0.56`), and by `phi = 0.57–0.58` `S*` reaches `79–85%` at all three sizes (with `OPEN_Y` turning on at `N = 250, 500`).
3. **Well above DST onset in stress.** At `phi = 0.56, mu_s = 1.0, N = 250`, discontinuous shear thickening (`d log eta_r / d log sigma_tilde = 1.37`) occurs between `sigma_tilde = 3` (`eta_m = 104.7`) and `sigma_tilde = 10` (`eta_m = 547.8`), where **true rigidity is identically zero (`0/5`)**. True spanning rigidity emerges only at the high-stress branch `sigma_tilde >= 30` (`eta_r = 1341.7`, `S* = 177`).
4. **Sliding vs. sticking and proxy failure.** Treating all frictional contacts as sticking (`ASTK`) falsely predicts spanning shear-blocking rigidity (`f_rig = 0.63–0.88`, `sb = 1`) in `62/107` tested non-rigid snapshots—including `phi = 0.54` (`N = 250, 500`), `phi = 0.55` (`N = 500, 1000`), `phi = 0.56/final` (`N = 1000`, `ASTK = 0.809`), `sigma_tilde = 10` (`phi = 0.56`), and `mu_s = 0.5` (`phi = 0.56, 0.59`). Connectivity proxies percolate far too early: across `123` non-rigid snapshots, `k >= 4` spans `y` in `86`, `C_net,i >= 12` in `72`, and `C_net,i >= 6` in `87/115` tested (already at `phi = 0.50–0.52`).
5. **Universal `C_net` collapse with substantial sliding-only 3D redundancy.** Across all **120 clean frictional snapshots** (`mu_s > 0, sigma_tilde >= 3`; 95 non-`sb`, 25 `sb`), the transition collapses onto `C_net ≈ 11.4–11.7` (non-`sb` max `11.662`, `p95 = 11.295`; `sb` min `11.308`, `p05 = 11.431`; strict core `S* = 0` [`n = 103`] max `11.734` vs `S* > 0` [`n = 17`] min `11.642`), independent of `N`, `phi`, `sigma_tilde`, `mu_s`, `kn_tilde`, and `lub_max_gap`. Unlike 2D (where sliding-only friction shows near-zero redundancy; Agrawal et al. 2026), 3D sliding+sticking networks exhibit large Maxwell redundancy: `C_net - C_ind` grows up to `1.00–1.38` above the transition while `C_ind` saturates below `2 d_f = 12`.

---

## 1. Literature Context & Open Status

Triage searches (exact 27 queries and access classification logged in [searches.txt](file://searches.txt)) verified that exact 3D rank-based infinitesimal rigid-cluster decomposition on sheared frictional suspension snapshots remained open as of December 2026:

- **Opened full PDFs:**
  - Agrawal, Orsi, Trulsson, Brandt, `arXiv:2612.21998v1` (14 Dec 2026): 2D global rank (`C_net` vs `C_ind`) with sliding+rolling friction and `(3,3)` pebble game vs `C_net`-neighbor; explicitly notes that the 3D geometry-dependent constraint-matrix null-space test remains untested; data upon request.
  - Orsi, Pandare, Adu-Poku, Chakraborty, Morris, `arXiv:2606.04605v2` (25 Aug 2026; *Phys. Rev. Fluids* 11, 090504): 2D `(3,3)` pebble game; 3D analysis reports only `k >= 4, 5` neighbor counts and rotation PDFs; data upon request.
  - Mao, van der Naald, Singh, Jaeger, `arXiv:2603.13611v1` (13 Mar 2026): links mean constraint ratio `chi = Z_NL/6 + Z_L/4` to viscosity in 2D and 3D LF-DEM; rigid-cluster decomposition performed in 2D only; data upon request.
  - Clavaud & Singh, `arXiv:2506.11951` (*Rheol. Acta* 64, 563, 2025): explicitly lists extending pebble-game / rigid-cluster rigidity to 3D as an open challenge.
  - Santra, Orsi, Chakraborty, Morris, `arXiv:2401.15165` (*Phys. Rev. Research* 7, 013275, 2025): 2D pebble-game critical transition.
  - Goyal, Martys, Del Gado, `arXiv:2210.00337` (*J. Rheol.* 68, 219, 2024; `doi:10.1122/8.0000786`): 3D thermal suspensions, `k >= 4` frictional-neighbor percolation only.
  - Mari, Seto, Morris, Denn, `arXiv:1403.6793` (*J. Rheol.* 58, 1693, 2014): 3D LF-DEM critical-load model (CLM) benchmark (`phi_J^{mu=1} ≈ 0.58`, `phi_J^0 ≈ 0.66`, `delta = 10^-3`).
- **Abstracts/metadata only (not cited for full-text claims):** `arXiv:2510.16464v2`, `arXiv:2609.21066`, `arXiv:2501.02062`, `arXiv:2505.22747`.
- **Inaccessible (not bypassed):** `JRheol70(343)2026.pdf` (download failed from `gibbs.ccny.cuny.edu`) and *Nature Physics* 2024 (`s41567-023-02354-3`, cookie-gated).
- **Public repositories inspected:** `OSF.IO/E9PYV` (Aminimajd et al. 2025) is 2D only; `github.com/mikevandernaald/rigidCluster_LFDEM` is 2D pebble game; `github.com/ryseto/LF_DEM` requires SuiteSparse (not installed locally). We inspected `ryseto/LF_DEM`'s `LubricationFunctions.h`, `Lubrication.cpp`, `Contact.cpp`, `ContactDashpot.cpp`, and `ParameterSet.h` to match the standard Jeffrey–Onishi leading-order resistance formulas and CLM convention exactly.

---

## 2. Simulation & Rigidity Methodology

### 2.1 Self-contained 3D inertialess LF-DEM (`lfdem3d.cpp`)
Because no public 3D frictional LF-DEM snapshot archive was available, we implemented [lfdem3d.cpp](file://lfdem3d.cpp) (C++17, zero `-Wall -Wextra` warnings):
- **System:** Bidisperse spheres (`a_1 = 1.0`, `a_2 = 1.4`, 50:50 by volume) in a periodic cubic box under Lees–Edwards simple shear (`x` = flow, `y` = gradient, `z` = vorticity), stress-controlled (`sigma_target = 1.0`, `6 pi eta_0 = 1`), Mari et al. (2014) critical load model `F_0 = 6 pi sigma_target / sigma_tilde` (CLM frictional activation when `f_n > F_0`), `k_t = 0.5 k_n`, `lub_delta = 10^-3`, `lub_max_gap = 0.3` (also tested `0.5`).
- **Hydrodynamics & solver:** Pairwise leading-order Jeffrey–Onishi resistance tensors (`XA, YA, YB, YC, XG, YG, YH, XM, YM`) solved via 6×6 block-Jacobi preconditioned conjugate gradient (PCG).
- **Integration & stress-control:** Explicit Euler (`disp_max = 3e-3`, `cg_tol = 1e-6`, `dt_stab_fac = 0.4` with tangential rotational damping `1 + 0.16 log(1/delta)`) across the main sweep, plus a Heun predictor–corrector cross-check (`pc_p56_s100`: `disp_max = 1.5e-3`, `cg_tol = 1e-8`). Relative viscosity is `eta_r = 6 pi / gdot`.
- **Dataset:** **39 clean zero-phantom runs, 148 unique snapshots** spanning `N = 250, 500, 1000`, `phi = 0.50–0.61`, `mu_s = 0.0, 0.5, 1.0`, `sigma_tilde = 0.1, 1, 3, 10, 30, 100`, `kn_tilde = 500, 1000, 2000`, `lub_max_gap = 0.3, 0.5`, and two seeds at `N = 250`. *(Bug fix disclosed: independent verification caught `double ro = rad[i] + rad[j] + 0.005;` on line 655 of the `N > 600` cell-list branch of `lfdem3d.cpp` — the `N <= 600` branch already had exact `rad[i] + rad[j]`, verified `n_phantom = 0` on all 18/18 bundled `N <= 500` snapshots. We fixed line 655, removed the 2 old `n1000` runs, and re-ran clean `n1000_p54/p55/p56/p57_s100_fix` — all 23/23 bundled snapshots in `submission/PC-007921/snapshots/` now pass strict `d <= a_i + a_j` assertion in `reproduce_verify.py`.)* Full tables are in [all_runs.csv](file://all_runs.csv), [all_runs.json](file://all_runs.json), [all_snapshots.csv](file://all_snapshots.csv), and [all_snapshots.json](file://all_snapshots.json). Twenty-three representative clean raw snapshots (18 `N <= 500` + 5 `N = 1000`) are bundled in `submission/PC-007921/snapshots/`.

### 2.2 Exact 3D infinitesimal rigidity matrix (`rigidity3d.py`)
For `N_a` active particles (those with at least one constraint-bearing contact), each particle carries 6 DOFs `(u_i, w_i)` with scaled rotation `w_i = a_bar theta_i` (`a_bar` = mean radius) for conditioning. On contact `c = (i, j)` with unit normal `n_ij` (pointing `i -> j`) and center-to-center distance `d_ij`, we assign contact-point lever arms
$$\ell_i = \frac{a_i}{a_i + a_j} d_{ij}, \qquad \ell_j = \frac{a_j}{a_i + a_j} d_{ij}, \qquad \ell_i + \ell_j = d_{ij},$$
so that global 3D rigid-body translations and rotations lie in `ker(R)` to machine precision **even at finite harmonic overlap**.

- **Contact modes compared:**
  - `frictional_true` (**TRUE**): sticking contact (`state = 1`) contributes **3 rows** (`n`, `t_1`, `t_2`, constraining normal and both tangential relative contact velocities); sliding contact (`state = 2`) contributes **1 row** (`n` only). Frictionless contacts (`f_n <= F_0`, `state = 0`) are excluded (they carry zero friction).
  - `frictional_all_stick` (**ASTK**): all frictional contacts (`state in {1, 2}`) treated as 3-row sticking (diagnostic for over-counting sliding contacts).
  - `slip_perp` (**SLIPP**): sliding contacts contribute 2 rows (`n` and the tangent direction perpendicular to the slip force `t_perp`), leaving only the slip direction free.
- **Row normalization & rank:** Each row is L2-normalized. Connected components are decomposed by dense SVD (`dgesdd`), with singular-value gap `sv_gap = sigma_r / sigma_{r+1}` and rank audited over seven cutoffs `tau in {10^-11, 10^-10, ..., 10^-5}`.
- **Edge-rigidity decomposition:** From an orthonormal basis `K` of `ker(R)` (`D x N_0`), two particles `(i, j)` are mutually infinitesimally rigid iff the 6×`N_0` relative rigid-body motion map vanishes in Frobenius norm (`max_edge_rig < 10^-6`), yielding rigid clusters (maximal cliques / connected components of rigid pairs), largest cluster size `s_max`, and `f_rig = s_max / N`.
- **Constraint density & redundancy:** `C_net = 2 M / N_a` (total rows per active sphere), `C_ind = 2 r / N_a` (independent rows per active sphere), `N_ss = M - r` (states of self-stress).
- **Exact Lees–Edwards shear-blocking theorem:** Appending the affine simple-shear displacement vector `c_gamma` (nonzero for periodic crossings `m_y != 0`, satisfying the exact identity `V sigma_xy = -f^T c_gamma`), the network blocks affine simple shear iff `c_gamma` lies outside `col(R)`, tested by the direct residual `rel_perp = ||c_gamma - U_r (U_r^T c_gamma)|| / ||c_gamma||`.
- **Topological wrapping:** Cycle-space rank of periodic displacement vectors `(m_x, m_y, m_z)` within the largest rigid cluster gives `wx, wy, wz`, `xy_rank` (2D `(x, y)` wrapping requires `xy_rank >= 2`, avoiding false positives from 1D `(1, 1, 0)` diagonals), and `wrap_dim`.
- **Strict self-contained core (`core3d.py`):** Iterating `S_{t+1} = largest_rigid_cluster(R[S_t])` to a fixed point isolates `S*`, which satisfies `N_0(R[S*]) = 3` (zero internal zero modes even after deleting every particle outside `S*`). This eliminates "roller-braced" clusters where `S_0 > 0` relies on external bearing particles retaining slip/spin DOFs.
- **Unilateral Coulomb force admissibility (`lp_diag.py`):** Because linear rank tests treat contacts as bilateral, we also solve an always-feasible L1 minimum force-balance violation LP `min ||R^T f||_1 / sum f_n` subject to `f_n >= 0` and `V sigma_xy = 1` using a 16-gon Coulomb cone approximation (`slide0`: `f_t = 0` on sliding contacts; `slipdir`: exact kinetic slip direction `f_t = -mu_s f_n t_hat` on sliding contacts; `static_cone`: full static cone on frictional contacts; `all_stick_cone`: full cone on all contacts including `f_n <= F_0`).
- **Boundary-condition diagnostics:** `OPEN_Y` (removing periodic links across `y`), `OPEN_ALL` (removing all periodic links), and clamped parallel-plate rheometer `WALL_Y` (freezing particles near `y = 0` and `y = L` while testing affine `x`-displacement of the top plate).
- **Proxy comparators:** `k >= 4` neighbor percolation (Goyal et al. 2024 analog), `C_net,i >= 12` (3D analog of Agrawal et al. 2026), and `C_net,i >= 6` (2D threshold).

---

## 3. Validation & Numerical Audits

1. **12/12 analytical 3D mechanism tests** ([test_rigidity3d.py](file://test_rigidity3d.py)): sticking dimer (`N_0 = 9`), triangle (`N_0 = 9, s_max = 0`), regular `K_4` (`N_0 = 6, s_max = 4`), finite-overlap `K_4` (`N_0 = 6, s_max = 4`), `K_4` with 1 sliding contact (`TRUE: N_0 = 8, s_max = 0` vs `ASTK: N_0 = 6, s_max = 4`), bidisperse `K_4` (`max_rig = 1.72e-15`), octahedron (`N_0 = 6, N_ss = 6, s_max = 6`), periodic `y`-pillar (`wy = 1, sb = 0, rel_perp = 1.33e-15`), periodic `xy`-sheet (`wxy = 1, sb = 1, rel_perp = 0.608`), periodic `yz`-sheet (`sb = 0, rel_perp = 1.04e-15`), unilateral Coulomb LP sign test, and two `K_4` sharing a vertex (`s_max = 7`).
2. **`lfdem3d.cpp` physics self-test:** translation invariance `4.55e-14`, bidisperse rigid-body rotation invariance (`d = 2.4 + 10^-6`) `1.45e-6`, `R_FU` symmetry `7.82e-14`, Lorentz reciprocity `2.84e-14`, 2-sphere Reynolds squeeze force error `8.21e-12`, compressed `(-1,+1)` pair `scd = 3.96e-6 > 0`.
3. **Literature rheology benchmark:** Maron–Pierce fit `eta_r(phi) = alpha (1 - phi / phi_m)^(-2)` over `phi in {0.50, 0.52, 0.54, 0.55, 0.56}` (`eta_r = [70.2, 140.6, 320.2, 827.9, 1292.6]`, [maron_pierce_fit.json](file://maron_pierce_fit.json)): **log-weighted** least squares on `ln eta_r` yields **`phi_m = 0.5778 ± 0.0029`**, `alpha = 1.418 ± 0.268`; **unweighted** least squares on `eta_r` yields **`phi_m = 0.5854 ± 0.0054`**, `alpha = 2.487 ± 0.922`. Both agree with Mari et al. (2014) `phi_J^{mu=1} ≈ 0.58` and lie well above the precursor onset `phi ≈ 0.55–0.56`. Frictionless control `m00_p56_s100` matches low-stress CLM `s_p56_s0.1` identically (`eta_g = 33.4`, `snap_final eta_r = 28.6`).
4. **Singular-value cutoff invariance:** `109/112` tested frictional snapshots (`110` `N <= 500` + `2` clean `N = 1000` spanning snaps) have strictly constant rank across all 7 cutoffs `tau in [10^-11, 10^-5]`. The remaining `3/112` are razor-edge roller-braced states: `lg05_p54_s100/snap_g0.800` and `n500_p56_s100/snap_g0.800` are constant over `[10^-11, 10^-6]` (`sv_gap = 2.00e9, 6.91e9`), shifting by 1 SV at `10^-5`; clean `n1000_p56_s100_fix/snap_g0.500` is constant over `[10^-11, 10^-8]` (`rank = 5451`, `sv_gap = 4.25e7`), shifting to `5450` at `10^-7..10^-6` and `5447` at `10^-5`.
5. **Independent QRP vs SVD rank, stress identity, and force-balance audits** ([fast_audit.json](file://fast_audit.json)): On 11 representative snapshots spanning `N = 250` and `N = 500` (`s_p50/54/55/56/57/58`, `m05_p59/60`, `k2000_p56`, `n500_p56/57`), SciPy column-pivoted QR rank agrees with dense SVD rank in **11/11** cases (including `n500_p56: 2723 == 2723`, `n500_p57: 2790 == 2790`). The direct contact shear-stress identity `V sigma_xy = -f^T c_gamma` matches C++ simulator output to **`1.1e-16`–`7.4e-15`**. The dynamic contact-network force-balance residual `||R^T f|| / ||f||` (measuring how close actual contact forces alone are to static equilibrium without hydrodynamics) drops monotonically from `0.2938` (`s_p50`) → `0.1041` (`s_p54`) → `0.0678` (`s_p55`) → `0.0749` (`s_p56`) → `0.0183` (`s_p57`) → **`0.0003` (`s_p58`)** (and `m05_p59: 0.0539 → m05_p60: 0.0050`, `k2000_p56: 0.0218`, `n500_p56: 0.0552 → n500_p57: 0.0275`).

---

## 4. Quantitative Results

### 4.1 Volume-fraction sweep & finite-size scaling (`mu_s = 1.0, sigma_tilde = 100, kn_tilde = 1000`)

| Run | `N` | `phi` | `n` | `gamma_max` | `eta_g` | `eta_m` | `C_net` | `C_ind` | `TRUE sb` | `TRUE S*` | `k>=4 wy` | `C>=12 wy` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `s_p50_s100` | 250 | 0.50 | 6 | 4.00 | 70.2 | 76.7 | 8.30 | 8.30 | 0/6 | 0/6 | 0.67 | 0.17 |
| `s_p52_s100` | 250 | 0.52 | 14 | 4.00 | 140.6 | 144.1 | 9.44 | 9.44 | 0/14 | 0/14 | 1.00 | 0.64 |
| `s_p54_s100` | 250 | 0.54 | 4 | 2.46 | 402.4 | 412.2 | 10.44 | 10.44 | 0/4 | 0/4 | 1.00 | 1.00 |
| `seed2_p54_s100` | 250 | 0.54 | 6 | 2.41 | 238.0 | 236.9 | 10.04 | 10.04 | 0/6 | 0/6 | 1.00 | 0.67 |
| `s_p55_s100` | 250 | 0.55 | 4 | 1.55 | 946.5 | 1255.0 | 11.51 | 11.34 | 2/4 | 2/4 | 1.00 | 1.00 |
| `seed2_p55_s100` | 250 | 0.55 | 3 | 1.32 | 709.3 | 837.4 | 11.31 | 11.31 | 0/3 | 0/3 | 1.00 | 1.00 |
| `s_p56_s100` | 250 | 0.56 | 2 | 1.20 | 944.0 | 1315.8 | 11.73 | 11.54 | 2/2 | 1/2 | 1.00 | 1.00 |
| `seed2_p56_s100` | 250 | 0.56 | 1 | 0.66 | 1641.3 | 968.1 | 11.18 | 11.18 | 0/1 | 0/1 | 1.00 | 1.00 |
| `s_p57_s100` | 250 | 0.57 | 1 | 0.67 | 2650.4 | 14404.3 | 12.81 | 11.80 | 1/1 | 1/1 | 1.00 | 1.00 |
| `s_p58_s100` | 250 | 0.58 | 1 | 0.30 | 104428.4 | 1676104.9 | 13.15 | 11.78 | 1/1 | 1/1 | 1.00 | 1.00 |
| `n500_p54_s100` | 500 | 0.54 | 7 | 2.37 | 319.7 | 328.8 | 10.46 | 10.46 | 0/7 | 0/7 | 1.00 | 1.00 |
| `n500_p55_s100` | 500 | 0.55 | 4 | 1.48 | 716.1 | 727.3 | 11.19 | 11.19 | 0/4 | 0/4 | 1.00 | 1.00 |
| `n500_p56_s100` | 500 | 0.56 | 2 | 0.94 | 1523.0 | 1526.8 | 11.50 | 11.42 | 2/2 | 0/2 | 1.00 | 1.00 |
| `n500_p57_s100` | 500 | 0.57 | 1 | 0.64 | 3690.0 | 4983.0 | 12.40 | 11.75 | 1/1 | 1/1 | 1.00 | 1.00 |
| `n500_p58_s100` | 500 | 0.58 | 1 | 0.27 | 7929.9 | 7953.5 | 12.65 | 11.81 | 1/1 | 1/1 | 1.00 | 1.00 |
| `n1000_p54_s100_fix` | 1000 | 0.54 | 4 | 1.20 | — | 306.7 | 10.34 | 10.34 | 0/4 | 0/4 | 1.00 | 1.00 |
| `n1000_p55_s100_fix` | 1000 | 0.55 | 3 | 0.93 | — | 673.0 | 11.15 | 11.15 | 0/3 | 0/3 | 1.00 | 1.00 |
| `n1000_p56_s100_fix` | 1000 | 0.56 | 2 | 0.65 | — | 1029.1 | 11.34 | 11.33 | 1/2 | 0/2 | 1.00 | 1.00 |
| `n1000_p57_s100_fix` | 1000 | 0.57 | 1 | 0.35 | — | 2814.3 | 11.87 | 11.58 | 1/1 | 1/1 | 1.00 | 1.00 |

Note: `eta_g` = `6 pi / mean(gdot)` (logged for `N <= 500`), `eta_m` = mean snapshot `eta_r`. None of the 148 clean snapshots reached hard arrest (`arrested = 0`), though `s_p58_s100` (`eta_r = 1.68e6`) and `m05_p61_s100` (`eta_r = 2.83e6`) are effectively arrested. Clean `N = 1000` (all `max_gap <= -1.28e-6`, zero phantom contacts): `n1000_p54_fix` has `f_rig <= 0.004` (`0/4 sb`, single `K_4` at `g=0.5`); `n1000_p55_fix` has `f_rig <= 0.004` (`0/3 sb`, `ASTK = 0.798–0.814 sb=1`); `n1000_p56_fix` catches the razor-edge onset (`snap_final g=0.651: eta_r = 998.1, C_net = 11.227, f_rig = 0.000, ASTK = 0.809 sb=1` vs `snap_g0.500: eta_r = 1060.0, C_net = 11.456, N_ss = 8, S_0 = 782 [78.2%], wrap_dim = 3, sb = 1, rel_perp = 0.00665, S* = 0 [1000 -> 782 -> 8 -> 0]`); `n1000_p57_fix/snap_final` (`eta_r = 2814.3`, still flowing) yields `N_c = 2007` (`1768` stick / `239` slide), `C_net = 11.869`, `C_ind = 11.582`, `N_ss = 134`, `S_0 = 817 (81.7%)`, **`S* = 788 (78.8%, 1000 -> 817 -> 791 -> 788 -> 788)`**, `N_0(S*) = 3`, `N_ss(S*) = 69`, `C_net(S*) = 12.168`, `C_ind(S*) = 11.9924`, `wrap_dim = 3`, `xy_rank = 2`, `sb = 1`, `rel_perp = 0.0313`, `max_edge_rig = 4.86e-12`, `sv_gap = 7.30e10`, and **`rank = 4725` invariant over `10^-11..10^-5`** (while `k >= 4` captures `67.3%` and `C >= 12` only `52.5%`).

### 4.2 Stress sweep at `phi = 0.56, mu_s = 1.0, kn_tilde = 1000, N = 250` (DST vs. rigidity)

| `sigma_tilde` | `n` | `eta_m` | `eta_g` | `d log eta_m / d log sigma` | `TRUE sb` (`f_rig`) | `ASTK sb` (`f_rig`) | `k>=4 wy` | `C>=12 wy` | `C>=6 wy` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.1 | 8 | 32.6 | 33.4 | — | 0.00 (0.000) | 0.00 (0.000) | 0.00 | 0.00 | 0.00 |
| 1.0 | 8 | 42.1 | 41.9 | 0.11 | 0.00 (0.000) | 0.00 (0.000) | 0.00 | 0.00 | 0.00 |
| 3.0 | 8 | 104.7 | 110.8 | 0.83 | 0.00 (0.000) | 0.00 (0.000) | 0.12 | 0.00 | 1.00 |
| 10.0 | 5 | 547.8 | 466.4 | **1.37** | **0.00 (0.000)** | **1.00 (0.675)** | 1.00 | 1.00 | 1.00 |
| 30.0 | 2 | 1117.1 | 996.9 | 0.65 | **0.50 (0.396)** | 1.00 (0.828) | 1.00 | 1.00 | 1.00 |
| 100.0 | 2 | 1315.8 | 944.0 | 0.14 | **1.00 (0.804)** | 1.00 (0.834) | 1.00 | 1.00 | 1.00 |

At `sigma_tilde = 30`, onset is intermittent: `snap_g1.000` (`eta_r = 892.6, C_net = 11.474`) has `TRUE = 0.000`, whereas `snap_final` (`eta_r = 1341.7, C_net = 11.665`) has `TRUE = 0.792, S_0 = 198, S* = 177, N_0 = 3, N_ss = 6, sb = 1`. Thus, unlike 2D observations linking rigidity to DST onset, 3D spanning rigidity arises **above** the steepest DST jump, on the high-stress frictional branch.

### 4.3 Friction variation (`mu_s = 0.0, 0.5, 1.0`), sliding vs. sticking, and proxy failure

- **Frictionless control (`mu_s = 0.0`):** `m00_p56_s100` (`n=7`, `eta_m = 32.9`, `C_net = 3.88`) and `m00_p60_s100` (`n=5`, `eta_m = 73.4`, `C_net = 4.71`) have `TRUE = 0/12`, `k >= 4 wy = 0`, `C >= 12 wy = 0`, `C >= 6 wy = 0`.
- **Moderate friction (`mu_s = 0.5, N = 250, sigma_tilde = 100, kn_tilde = 1000`):**
  - `m05_p56_s100` (`n=6`, `eta_m = 272.2`, `C_net = 9.22`): `TRUE = 0/6`, `ASTK = 0.800 (6/6 sb=1)`, `k>=4 wy = 1.00`, `C>=12 wy = 0.67`.
  - `m05_p59_s100` (`eta_r = 1509.2`, `N_c = 561`, `C_net = 11.177`): `TRUE = 0.000`, `ASTK = 0.884`, `SLIPP = 0.884`.
  - `m05_p60_s100` (`eta_r = 30792.8`, `C_net = 12.722, C_ind = 11.859`): `TRUE = 0.884, S* = 220, N_ss = 104 (86 in S*), sb = 1, OPEN_Y = 199`.
  - `m05_p61_s100` (`eta_r = 2.83e6`, `C_net = 13.325, C_ind = 11.942`): `TRUE = 0.944, S* = 236, N_ss = 166 (163 in S*), sb = 1, OPEN_Y = 200`.
- **False positives across all 123 non-rigid (`TRUE_sb = 0`) snapshots:** `k >= 4 wy = 86/123`, `C >= 12 wy = 72/123`, `C >= 6 wy = 87/115` tested, `ASTK sb = 62/107` tested, `SLIPP sb = 27/103` tested (`ASTK` was not evaluated on the 12 `mu_s = 0` snaps or 4 `n1000_p54_fix` snaps; `SLIPP` omitted on `mu_s = 0`, `n1000`, and 3 deep-rigid snaps). For example, `s_p54_s100/snap_g1.500` has `TRUE = 0.000` while `ASTK = 0.800`, `SLIPP = 0.780`, `k>=4 wy = 1`, `C>=12 wy = 1`; `n1000_p56_s100_fix/snap_final` has `TRUE = 0.000` while `ASTK = 0.809, sb = 1`; `s_p56_s10/snap_final` has `TRUE = 0.000` while `ASTK = 0.712`, `SLIPP = 0.696`.
- **Particle-level proxy precision, recall, and IoU vs. `TRUE` rigid cluster** (`fast_audit.json`, 11 audited snapshots): Below the transition (`s_p50`, `s_p54`, `m05_p59`), `n_true = 0` while `k >= 4` predicts `109–177`, `C >= 12` predicts `54–107`, and `ASTK` predicts `200` (`s_p54`) and `221` (`m05_p59`), yielding **`precision = 0.000, IoU = 0.000`**. Above the transition (`s_p55..s_p58`, `m05_p60`, `k2000_p56`, `n500_p56/57`), `k >= 4` and `C >= 12` have high precision (`0.964–1.000`) but **under-detect** true rigid members (`k >= 4` recall `0.757–0.865`, IoU `0.757–0.861`; `C >= 12` recall **`0.630–0.792`**, IoU **`0.628–0.792`**), because spheres with 3 sticking contacts (9 constraints) still lock rigidly onto the cluster without reaching `k >= 4` or `C >= 12`. Conversely, `ASTK` is always a **superset** (`recall = 1.000`, `precision = 0.900–1.000`), absorbing sliding-connected boundary spheres.

### 4.4 Universal `C_net` collapse & 3D sliding-only redundancy

- Across all **120 clean frictional snapshots** (`mu_s > 0, sigma_tilde >= 3`; 95 non-`sb`, 25 `sb`):
  - `C_net`: non-`sb` max `11.662` (`p95 = 11.295`), `sb` min `11.308` (`p05 = 11.431`).
  - `C_ind`: non-`sb` max `11.662`, `sb` min `11.291`.
  - Strict core `S*`: `S* = 0` (`n = 103`) max `C_net = 11.734`, `S* > 0` (`n = 17`) min `C_net = 11.642`.
- **Comparison with Mao et al. (2026) mean-field constraint ratio `chi = Z_NL/6 + Z_L/4`:** Across all clean `N <= 500, mu_s = 1.0, kn_tilde = 1000` snapshots (`fast_audit.json`), non-`sb` states reach `max(chi) = 0.971` while `sb` states span `chi in [0.939, 1.037]`. Although centered near isostaticity (`chi ≈ 1`), `chi` overlaps across `[0.939, 0.971]`, making active-network `C_net` sharper because `chi` includes frictionless/inactive contacts and ignores contact geometry and redundancy.
- **Large 3D redundancy with sliding friction only:** Unlike 2D (Agrawal et al. 2026), where sliding-only networks show negligible `C_net - C_ind`, 3D suspensions sustain large redundancy above the transition: `dC = C_net - C_ind` reaches `1.004` (`s_p57_s100`: `12.805` vs `11.801`), `1.363` (`s_p58_s100`: `13.148` vs `11.785`), `0.863` (`m05_p60_s100`), and `1.383` (`m05_p61_s100`), while `C_ind` saturates below `2 d_f = 12` (and `C_ind(S*) = 12 - 6/|S*|`: `11.986` for `|S*| = 424`, `11.9924` for `|S*| = 788`).

### 4.5 Roller-braced `S_0` vs. strictly self-contained core `S*`

Some globally rigid clusters (`S_0 > 0`) collapse to `S* = 0` when external particles are deleted, proving they are braced through periodic boundaries by external "bearing/roller" spheres retaining spin/slip DOFs. Above `C_net ≈ 11.6–11.7`, `S*` survives strictly isolated with `N_0 = 3` and `sb = 1` (verbatim records in [cores_and_lp_summary.json](file://cores_and_lp_summary.json)):

| Snapshot | `N` | `eta_r` | `S_0` | `S*` (`frac`) | `N_0(S*)` | `N_ss(S*)` | `sb(S*)` | Class |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `lg05_p54_s100/snap_g0.800` | 250 | 759.3 | 192 | 0 (0.000) | — | — | 0 | Roller-braced |
| `k500_p56_s100/snap_final` | 250 | 639.2 | 207 | 0 (0.000) | — | — | 0 | Roller-braced |
| `k2000_p55_s100/snap_final` | 250 | 1726.2 | 141 | 0 (0.000) | — | — | 0 | Roller-braced |
| `k2000_p57_s100/snap_final` | 250 | 2547.8 | 194 | 0 (0.000) | — | — | 0 | Roller-braced |
| `s_p56_s100/snap_final` | 250 | 1218.9 | 202 | 0 (0.000) | — | — | 0 | Roller-braced |
| `n500_p56_s100/snap_g0.800` | 500 | 1185.7 | 390 | 0 (0.000) | — | — | 0 | Roller-braced |
| `n500_p56_s100/snap_final` | 500 | 1868.0 | 389 | 0 (0.000) | — | — | 0 | Roller-braced |
| `n1000_p56_s100_fix/snap_g0.500` | 1000 | 1060.0 | 782 | 0 (0.000) | — | — | 0 | Roller-braced |
| `s_p55_s100/snap_final` | 250 | 1346.5 | 190 | 180 (0.720) | 3 | 7 | 1 | Strict core |
| `s_p55_s100/snap_g1.500` | 250 | 2063.9 | 211 | 202 (0.808) | 3 | 35 | 1 | Strict core |
| `s_p56_s100/snap_g1.000` | 250 | 1412.6 | 200 | 195 (0.780) | 3 | 17 | 1 | Strict core |
| `s_p56_s30/snap_final` | 250 | 1341.7 | 198 | 177 (0.708) | 3 | 6 | 1 | Strict core |
| `s_p57_s100/snap_final` | 250 | 14404.3 | 208 | 204 (0.816) | 3 | 94 | 1 | Strict core |
| `s_p58_s100/snap_final` | 250 | 1676104.9 | 202 | 201 (0.804) | 3 | 131 | 1 | Strict core |
| `k500_p56_s100/snap_g1.400` | 250 | 1234.3 | 208 | 205 (0.820) | 3 | 43 | 1 | Strict core |
| `k2000_p56_s100/snap_final` | 250 | 7322.2 | 214 | 209 (0.836) | 3 | 42 | 1 | Strict core |
| `lg05_p56_s100/snap_final` | 250 | 3659.3 | 215 | 203 (0.812) | 3 | 42 | 1 | Strict core |
| `pc_p56_s100/snap_final` | 250 | 12302.2 | 206 | 204 (0.816) | 3 | 100 | 1 | Strict core |
| `m05_p60_s100/snap_final` | 250 | 30792.8 | 221 | 220 (0.880) | 3 | 86 | 1 | Strict core |
| `m05_p61_s100/snap_final` | 250 | 2834787.7 | 236 | 236 (0.944) | 3 | 163 | 1 | Strict core |
| `n500_p57_s100/snap_final` | 500 | 4983.0 | 428 | 424 (0.848) | 3 | 115 | 1 | Strict core |
| `n500_p58_s100/snap_final` | 500 | 7953.5 | 422 | 416 (0.832) | 3 | 161 | 1 | Strict core |
| `n1000_p57_s100_fix/snap_final` | 1000 | 2814.3 | 817 | 788 (0.788) | 3 | 69 | 1 | Strict core |

Note: `k500_p56_s100/snap_g0.800` and `snap_g2.000` also have `sbc = 1` in `all_snapshots.json`.

### 4.6 Unilateral Coulomb force admissibility (`LP_L1`) & boundary conditions

Normalized L1 force-balance residual `||R^T f||_1 / sum f_n` at `V sigma_xy = 1` (verbatim from [cores_and_lp_summary.json](file://cores_and_lp_summary.json)):

| Snapshot | `eta_r` | `slide0` (`f_t = 0`) | `slipdir` (kinetic) | `static_cone` | `all_stick_cone` |
| --- | ---: | ---: | ---: | ---: | ---: |
| `s_p50_s100/snap_g2.500` | 83.8 | 2.8329 | 0.5021 | 2.55e-1 | 2.44e-1 |
| `s_p54_s100/snap_g1.500` | 589.5 | 0.0649 | 0.0258 | 7.09e-3 | 6.49e-3 |
| `n500_p54_s100/snap_g1.700` | 511.9 | 0.1452 | 0.0327 | 1.45e-2 | 1.31e-2 |
| `s_p55_s100/snap_final` | 1346.5 | 0.0229 | 0.0042 | 9.08e-5 | 1.98e-5 |
| `s_p55_s100/snap_g1.500` | 2063.9 | 0.0134 | 0.0015 | **0.00** | **0.00** |
| `s_p56_s100/snap_g1.000` | 1412.6 | 0.0273 | 0.0041 | 7.89e-7 | **0.00** |
| `n500_p56_s100/snap_final` | 1868.0 | 0.0300 | 0.0045 | 2.64e-6 | **0.00** |
| `k2000_p56_s100/snap_final` | 7322.2 | 0.0083 | **0.0000** | **0.00** | **0.00** |
| `s_p57_s100/snap_final` | 14404.3 | 0.0001 | **0.0000** | **0.00** | **0.00** |
| `s_p58_s100/snap_final` | 1676104.9 | **0.0000** | **0.0000** | **0.00** | **0.00** |
| `m05_p59_s100/snap_final` | 1509.2 | 0.1411 | 0.0065 | **0.00** | **0.00** |
| `m05_p60_s100/snap_final` | 30792.8 | 0.0127 | **0.0000** | **0.00** | **0.00** |
| `m05_p61_s100/snap_final` | 2834787.7 | 0.0020 | **0.0000** | **0.00** | **0.00** |

This reveals a clean **three-stage unilateral hierarchy**: static Coulomb balance (`static_cone -> 0`) turns admissible in the precursor window (`phi >= 0.55`, and even `m05_p59` where `TRUE = 0`—confirming force admissibility alone does not imply rigidity), kinetic slip-direction balance (`slipdir = 0`) holds for `eta_r >= 7322`, and frictionless sliding (`slide0 = 0`) holds only at near-arrest jamming (`s_p58`, `eta_r = 1.68e6`).

- **Open and clamped-wall boundary conditions:** `OPEN_ALL = 0` on all snapshots tested (`N <= 500`), confirming rigidity at these sizes relies on periodic connectivity (standard in bulk shear-jamming simulations). `OPEN_Y` turns on above the onset band: `s_p57 = 165`, `s_p58 = 171`, `pc_p56 = 186`, `m05_p60 = 199`, `m05_p61 = 200`, `n500_p57 = 374 (74.8%)`, and `n500_p58 = 388 (77.6%)`. Note `OPEN_Y`/`OPEN_ALL` were omitted on `mu_s = 0` (`12` snaps) and the clean `N = 1000` re-runs in `all_snapshots.json`. Under clamped parallel-plate rheometer walls (`WALL_Y`, freezing boundary spheres near `y = 0, L`, `fast_audit.json`), shear-blocking turns on **earlier** (`phi = 0.54`) because walls suppress bulk slip modes: `s_p50` (`TRUE sb=0, lock=0.083`; `ASTK sb=1, 0.531`), `s_p52` (`TRUE sb=0, lock=0.093`; `ASTK sb=1, 0.793`), `s_p54` (`TRUE sb=1, 0.765`), `s_p55` (`0.777`), `s_p56` (`0.823`), `s_p57` (`0.909`), `s_p58` (`0.889`), and at `N = 500`: `n500_p54` (`TRUE sb=1, 0.595`), `n500_p55` (`0.768`), `n500_p56` (`0.817`), `n500_p57` (`0.894`).

### 4.7 Robustness: stiffness, lubrication cutoff, and integrator

- **Contact stiffness (`kn_tilde = 500, 1000, 2000`, `mu_s = 1.0, N = 250`):** Maximum overlap shrinks from `0.126–0.143` (`kn = 500`) to `0.072–0.080` (`kn = 1000`) to `0.040–0.050` (`kn = 2000`). At `phi = 0.54`, `TRUE = 0` at every stiffness (`k500: 0/9`, `k1000: 0/10`, `k2000: 0/3`). At `phi = 0.56`, spanning rigidity persists at every stiffness (`k500: 4/6 sb, 3/6 sbc`, `k1000: 2/2 sb, 1/2 sbc`, `k2000: 1/1 sb, 1/1 sbc, S* = 209, eta_r = 7322.2`). Higher stiffness increases `eta_r` at fixed `phi`, while the `C_net ≈ 11.4–11.7` transition is invariant.
- **Lubrication cutoff (`lub_max_gap = 0.3` vs `0.5`):** `lg05_p54_s100` shows `1/4` roller-braced snapshot (`g0.800: eta_r = 759.3, C_net = 11.308, S_0 = 192, S* = 0`) and `3/4` zero; `lg05_p56_s100` shows `1/2` strict core (`S* = 203, eta_r = 3659.3`).
- **Euler vs. Heun predictor–corrector (honest caveat):** A single short Heun-PC trajectory (`pc_p56_s100`, `disp_max = 1.5e-3, cg_tol = 1e-8, gamma = 0.73`) yielded `eta_r = 12302.2` (`C_net = 12.643, S* = 204, N_ss = 100, sb = 1`) versus Euler `s_p56_s100` `eta_r = 1218.9–1412.6` (`gamma = 0.95–1.20`), showing large trajectory/integrator viscosity variance near jamming. Crucially, the snapshot still obeys the exact same `C_net -> S*` rigidity law.

---

## 5. Limitations & Open Questions

1. **Finite strains & single seeds at `N = 500, 1000`:** Near jamming (`phi = 0.55–0.58`), runs are single-seed at `N = 500, 1000` and short (`gamma = 0.27–0.94`), and `pc_p56_s100` shows substantial single-trajectory viscosity variance (`12302` vs `1219–1413`). Multi-seed, long-strain ensembles are needed to pin down `phi_rig(N -> infinity)` and `phi_J - phi_rig` to better than `±0.01`.
2. **Stiffness & overlap:** `kn_tilde = 500–2000` yields finite maximum overlaps `4–14%` (typical for soft-sphere LF-DEM); stiffer limits (`kn_tilde >= 4000–10000`) should be checked to confirm `phi_rig` shifts only modestly along with `phi_J(kn)`.
3. **Sliding-only vs. rolling friction:** Our simulations include sliding friction only (no rolling resistance, matching Mari et al. 2014). Adding rolling friction in 3D would change constraint counts from 3/1 to 5/3 or 6/4 and could modify `C_net - C_ind` redundancy.
4. **Unilateral cone approximation & bilateral rank:** The LP uses a 16-gon Coulomb cone approximation (and static cone does not enforce kinetic slip-rate compatibility); exact second-order cone programming (SOCP) and dynamic-constraint rigid-cluster checks (distinguishing bilateral vs. unilateral infinitesimal motions) remain future work.
5. **Open-boundary scaling:** `OPEN_ALL = 0` for all `N <= 500` tested; larger `N` (including open-BC checks at `N >= 1000`) is required to test whether `OPEN_ALL` turns on before jamming or remains boundary-dominated until `phi_J`.
6. **Hydrodynamic & contact model:** Pairwise leading-order lubrication only (no far-field many-body Stokesian Ewald sums); no short-range repulsive barrier beyond CLM.

---

## 6. Reproducibility

All verification checks (12 analytical 3D rigidity tests, C++ compilation & physics self-test of `lfdem3d.cpp`, and rank/`tau`-invariance/QRP-vs-SVD/stress-identity/`S*`/`ASTK`/proxy/`LP_L1` checks on 13 bundled snapshots) run self-contained on 1 CPU core with zero `.tmp/` dependencies:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" \
  python3 submission/PC-007921/reproduce_verify.py
```

Verified end-to-end: exit 0 on 1 CPU core (12/12 analytical tests, zero-warning C++17 build & `lfdem3d.cpp` self-test with fixed line 655, 13/13 bundled snapshots passing QRP=SVD, `sigma_dir_err <= 7.4e-15`, `S*`, and `LP_L1` checks, and 23/23 bundled snapshots passing strict `d <= a_i + a_j` zero-phantom-contact assertion).

Key files in `submission/PC-007921/`:
- [lfdem3d.cpp](file://lfdem3d.cpp) — 3D inertialess LF-DEM simulator (C++17)
- [rigidity3d.py](file://rigidity3d.py) — exact 3D rigidity matrix, Lees–Edwards `c_gamma` check, proxies, unilateral LP
- [core3d.py](file://core3d.py) — fixed-point strictly self-contained core `S*`
- [lp_diag.py](file://lp_diag.py) — L1 minimum force-balance residual LP & clamped `WALL_Y` BC
- [rig_metrics.py](file://rig_metrics.py) — QRP vs SVD rank, stress identity, force balance, proxy precision/IoU
- [analyze_snapshots.py](file://analyze_snapshots.py) — batch snapshot analyzer
- [test_rigidity3d.py](file://test_rigidity3d.py) — 12 analytical mechanism tests
- [reproduce_verify.py](file://reproduce_verify.py) — standalone verification runner
- [all_runs.csv](file://all_runs.csv), [all_runs.json](file://all_runs.json), [all_snapshots.csv](file://all_snapshots.csv), [all_snapshots.json](file://all_snapshots.json), [maron_pierce_fit.json](file://maron_pierce_fit.json), [cores_and_lp_summary.json](file://cores_and_lp_summary.json), [fast_audit.json](file://fast_audit.json), [searches.txt](file://searches.txt), and `snapshots/` (23 clean zero-phantom 3D snapshots: 18 `N <= 500` + 5 `N = 1000`).
