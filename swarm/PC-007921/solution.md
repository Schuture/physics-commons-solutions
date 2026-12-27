# Mechanical Rigidity of Spanning Contact Networks in 3D Shear-Thickening Suspensions (PC-007921)

## Executive Summary

In 3D inertialess, non-Brownian shear-thickening suspensions of bidisperse spheres under Lees–Edwards simple shear (`mu_s = 1.0`, `sigma_tilde = 100`, `kn_tilde = 1000`, `lub_delta = 10^-3`), an exact 3D infinitesimal rigidity-matrix decomposition (3 constraints per sticking contact, 1 normal constraint per sliding contact, frictionless contacts excluded) shows that **intermittent spanning, shear-blocking rigid clusters occur in steady flowing states** at `N = 250` across multiple independent seeds, emerging well before rheological divergence and direct flow arrest.

Four quantitative results from our new **50-run multi-seed steady-state & arrest ensemble** (`N = 250`, 265 newly analyzed zero-phantom snapshots) combined with our broader **39-run supplementary sweep** (`N = 250, 500, 1000`, 148 snapshots) establish what is settled and what remains open:

1. **Steady-state spanning-rigidity occurrence across volume fraction (`N = 250`, 4 independent seeds `42, 101, 202, 303`).** Running to demonstrated steady flow (`gamma = 10.0` at `phi = 0.48–0.52`, `6.0` at `0.54`, `5.0` at `0.55`, `2.41–3.95` at `0.56`; half-window stationarity `eta_{h1}/eta_{h2} = 0.84–1.025`, zero arrests), the fraction of steady-state snapshots (`gamma >= 1.5`) containing a 3D-wrapping, affine-shear-blocking (`sb = 1`) rigid cluster rises smoothly with `phi`: **`0/4` (`0%`)** at `phi = 0.48, 0.50, 0.52`, **`1/40` (`2.5%`, `S* = 0/40`)** at `phi = 0.54`, **`12/60` (`20.0%`; strictly self-contained core `S* > 0` in `5/60 = 8.3%`)** at `phi = 0.55` (present in **4/4 seeds**: `sb` `4/15, 2/15, 4/15, 2/15`; `S*` `2/15, 1/15, 1/15, 1/15`; and **`12/52 = 23.1% sb`, `5/52 = 9.6% S*`** restricting strictly to `gamma >= 2.0`), and **`24/37` (`64.9%`; `S* > 0` in `18/37 = 48.6%`)** at `phi = 0.56` (present in **4/4 seeds**: `sb` `8/11, 4/5, 7/10, 5/11`; `S*` `6/11, 3/5, 5/10, 4/11`; **`18/29 = 62.1% sb`, `13/29 = 44.8% S*`** for `gamma >= 2.0`), reaching **`12/12` (`100%`, `S* = 12/12`)** at `phi = 0.570–0.590`. While individual snapshots exhibit a bimodal gap in rigid fraction (`205/253` flowing snapshots have `f_rig = 0`, `1` has a 6-sphere octahedron `f_rig = 0.024`, `0` lie in `(0.024, 0.688)`, and `47` lie in `[0.688, 0.880]`), the steady-state occurrence probability increases intermittently across `phi = 0.54–0.57` rather than jumping discontinuously at finite `N = 250`. Larger systems (`N = 500, 1000`) are presently limited to short single-seed start-up runs (`gamma = 0.27–1.48`), where `S* > 0` is observed from `phi = 0.57` and roller-braced spanning clusters (`S_0 > 0, S* = 0`) at `phi = 0.56`; steady-state finite-size scaling at `N >= 500` remains open.
2. **Steady-state jamming fraction `phi_m` (with fitting-range uncertainty) and direct flow arrest.** From the 4-seed steady-state time-averaged viscosities `eta_t = 6*pi / <gdot>_t` (`43.9 ± 0.8`, `73.7 ± 1.5`, `140.0 ± 4.9`, `334.8 ± 10.3`, `801.2 ± 72.6`, `1997.3 ± 446.2` at `phi = 0.48, 0.50, 0.52, 0.54, 0.55, 0.56`), Maron–Pierce fits `eta_r(phi) = alpha (1 - phi/phi_m)^{-2}` across all 6 nested fitting ranges (`[0.48, 0.54]` through `[0.52, 0.56]`) give a tightly stable inverse-variance weighted divergence **`phi_m = 0.5735 ± 0.0007 (stat)`** on `[0.48, 0.56]` (free-exponent fit: `phi_m = 0.5754 ± 0.0049`, `nu = 2.08`), spanning `[0.5734, 0.5742]` across all 6 ranges under weighted log or weighted linear `eta_t^{-1/2}` fits, and **`[0.5695, 0.5758]`** across all 5 weighting schemes (`wlog, ulog, wlin, ulin, unw`) × 6 ranges. Using strain-harmonic `eta_g = 6*pi / <gdot>_gamma` shifts the weighted range to `[0.5773, 0.5790]` (all methods `[0.5737, 0.5826]`). Direct arrest tests (`gdot < 10^-6`, `eta_r > 1.9e7` for 300 consecutive steps, 3 seeds each) show `0/24` arrests for `phi <= 0.560`, near-arrest at `phi = 0.570` (`gdot` down to `1.04e-6`, `eta_r = 1.81e7` on `sd101`), and **direct hard arrest (`arrested = 1`) from `phi = 0.575` upward** (`1/3` arrested within 30k–40k steps at each of `phi = 0.575, 0.580, 0.590`, hitting exact `gdot = 0` at `phi = 0.590`, while a second seed reaches `eta_r = 5.45e5–4.00e6`). Together these bracket arrest at `phi_J ≈ 0.574` (`[0.570, 0.576]` from `eta_t` fits and direct arrest onset at `0.575`; `[0.574, 0.583]` from `eta_g`), placing the steady-state `N = 250` spanning-rigidity precursor (`phi = 0.55–0.56`) roughly **`Delta phi ≈ 0.01–0.025`** below arrest.
3. **Multi-seed steady-state stress threshold at `phi = 0.56, mu_s = 1.0, N = 250`.** Across 3–4 independent seeds per stress (`gamma = 4.0` at `sigma_tilde = 1, 3`; `3.70–4.38` at `10`; `2.20–3.12` at `30`; `2.41–3.95` at `100`), the steepest shear-thickening interval occurs between `sigma_tilde = 3` (`eta_t = 109.7 ± 7.3`) and `sigma_tilde = 10` (`eta_t = 471.5 ± 33.8`, slope `d log eta_t / d log sigma_tilde = 1.211`), where **spanning rigidity is `0/45` (`0.0%`, `0/37` for `gamma >= 2.0`)** across all 4 seeds (`0/12, 0/10, 0/10, 0/13`). Spanning rigidity appears in all 4 seeds at `sigma_tilde = 30` (`eta_t = 1096.1 ± 83.4`, slope `0.768`: **`sb = 9/23 = 39.1%`**, per seed `3/6, 3/5, 2/4, 1/8`; **`S* = 4/23 = 17.4%`**, `1/6, 1/5, 1/4, 1/8`) and strengthens at `sigma_tilde = 100` (`sb = 24/37 = 64.9%`, `S* = 18/37 = 48.6%`). Because intermediate stresses in `(10, 30)` were not sampled, the steady-state stress onset at `phi = 0.56, N = 250` lies in `sigma_tilde in (10, 30]`, above the steepest thickening interval `[3, 10]`.
4. **Sliding vs. sticking, proxy failure, and `C_net` collapse.** Treating sliding contacts as sticking (`ASTK`) falsely predicts shear-blocking rigidity in `41/45` steady-state snapshots at `sigma_tilde = 10` (`TRUE = 0/45`), while `k >= 4` spans `y` in `45/45` and `C_net,i >= 12` in `43/45`. Across all 235 steady-state frictional snapshots (`sigma_tilde >= 3`), the transition collapses onto active-network constraint density `C_net ≈ 11.4–11.6` (non-`sb` max `11.598`, `p95 = 11.387` vs `sb` min `11.250`, `p05 = 11.411`; `S* = 0` max `11.742`, `p95 = 11.555` vs `S* > 0` min `11.429`, `p05 = 11.543`), with large sliding-only 3D Maxwell redundancy `C_net - C_ind` up to `1.0–1.4`.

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
- **Inaccessible (not bypassed):** `JRheol70(343)2026.pdf` and *Nature Physics* 2024 (`s41567-023-02354-3`).
- **Public repositories inspected:** `OSF.IO/E9PYV` (2D only), `github.com/mikevandernaald/rigidCluster_LFDEM` (2D pebble game), and `github.com/ryseto/LF_DEM` (inspected resistance & CLM formulas).

---

## 2. Simulation & Rigidity Methodology

### 2.1 Self-contained 3D inertialess LF-DEM (`lfdem3d.cpp`)
We simulate bidisperse spheres (`a_1 = 1.0`, `a_2 = 1.4`, 50:50 by volume) in a periodic cubic box under Lees–Edwards simple shear (`x` = flow, `y` = gradient, `z` = vorticity), stress-controlled (`sigma_target = 1.0`, `6 pi eta_0 = 1`), Mari et al. (2014) critical load model `F_0 = 6 pi sigma_target / sigma_tilde`, `k_t = 0.5 k_n`, `lub_delta = 10^-3`, `lub_max_gap = 0.3` (also tested `0.5`), explicit Euler (`disp_max = 3e-3`, `cg_tol = 1e-6`, `dt_stab_fac = 0.4`), plus a Heun predictor–corrector cross-check (`pc_p56_s100`). To reach multi-strain steady states efficiently without altering the physical equations, [lfdem3d.cpp](file://lfdem3d.cpp) uses compact CSR directional lubrication operators (`DirOp`), Eisenstat symmetric block-Gauss-Seidel PCG (`omega = 1`, verified to match the original block-Jacobi solver to 5–6 significant digits over 3,037 steps at `N = 250` and 50 steps at `N = 1000`), linear-extrapolation warm starts, and a Verlet neighbor list (with exact `d <= a_i + a_j` contact criterion across all `N`).

- **Primary multi-seed steady-state & arrest dataset** ([steady_state_runs.csv](file://steady_state_runs.csv), [steady_state_runs.json](file://steady_state_runs.json), [steady_state_snapshots.csv](file://steady_state_snapshots.csv), [steady_state_snapshots.json](file://steady_state_snapshots.json)): **50 independent runs (`N = 250`, `mu_s = 1.0`, `kn_tilde = 1000`, `lub_max_gap = 0.3`) / 265 analyzed zero-phantom snapshots** (`max_gap <= -7.5e-9`):
  - Volume-fraction sweep (`sigma_tilde = 100`, 4 seeds `42, 101, 202, 303` each): `phi = 0.48, 0.50, 0.52` (`gamma = 10.0`), `0.54` (`gamma = 6.0`), `0.55` (`gamma = 5.0`), `0.56` (`gamma = 2.41–3.95`).
  - Direct flow-arrest bracket (`sigma_tilde = 100`, 3 seeds `42, 101, 202` each, `--jam-gdot 1e-6 --jam-consec 300`): `phi = 0.570, 0.575, 0.580, 0.590`.
  - Stress sweep at `phi = 0.56` (3–4 seeds each): `sigma_tilde = 1.0, 3.0` (`gamma = 4.0`, 3 seeds), `10.0` (`gamma = 3.70–4.38`, 4 seeds), `30.0` (`gamma = 2.20–3.12`, 4 seeds), plus `100.0` (`4` seeds above).
- **Supplementary sweep** ([all_runs.csv](file://all_runs.csv), [all_snapshots.csv](file://all_snapshots.csv)): **39 runs / 148 unique zero-phantom snapshots** covering `N = 500, 1000` (short single-seed start-up trajectories `gamma = 0.27–2.37`), `mu_s = 0.0, 0.5`, `kn_tilde = 500, 2000`, `lub_max_gap = 0.5`, Heun-PC, `WALL_Y`, `OPEN_Y`/`OPEN_ALL`, and unilateral `LP_L1`.
- **Steady-state viscosity convention:** In stress-controlled simulations, the exact time-averaged viscosity over a steady-state strain window `[gamma_ss, gamma_max]` (`gamma_ss = 2.0`) is `eta_t = 6*pi / <gdot>_t = (6*pi / Delta_gamma) integral_{gamma_ss}^{gamma_max} (1 / gdot) dgamma`. We also report the strain-harmonic quantity `eta_g = 6*pi / <gdot>_gamma` (used in the earlier submission) so both conventions can be compared directly. Stationarity is audited via the half-window ratio `eta_{h1}/eta_{h2}` comparing `[2.0, mid]` against `[mid, gamma_max]`.

### 2.2 Exact 3D infinitesimal rigidity matrix (`rigidity3d.py`) & strict core (`core3d.py`)
For `N_a` active spheres with scaled rotations `w_i = a_bar theta_i` and exact contact lever arms `ell_i = a_i d_ij / (a_i + a_j)` (`ell_i + ell_j = d_ij`, preserving global rigid-body motions in `ker(R)` to machine precision at finite overlap), we compare:
- `frictional_true` (**TRUE**): 3 rows (`n, t_1, t_2`) per sticking contact (`state = 2`), 1 normal row (`n`) per sliding contact (`state = 3`), frictionless contacts (`state = 1`) excluded.
- `frictional_all_stick` (**ASTK**): 3 rows for every frictional contact (`state in {2, 3}`).
- `frictional_slip_perp` (**SLIPP**): 2 rows (`n, t_perp`) for sliding contacts.

Dense SVD (`dgesdd`) with L2-normalized rows yields `rank`, `N_0 = 6 N_a - rank`, `N_ss = M - rank`, `C_net = 2 M / N_a`, `C_ind = 2 rank / N_a`, and `tau`-sensitivity over `[10^-11, 10^-5]`. Mutual infinitesimal rigidity of contact pairs (`max_edge_rig < 10^-6`) partitions rigid clusters (`f_rig = s_max / N`), periodic cycle-space rank measures `wx, wy, wz, xy_rank, wrap_dim`, and appending the Lees–Edwards affine shear column `c_gamma` tests shear-blocking (`sb = 1` iff `rel_perp = ||c_gamma_perp|| / ||c_gamma|| > 10^-7`). Fixed-point deletion `S_{t+1} = largest_rigid_cluster(R[S_t])` ([core3d.py](file://core3d.py)) extracts the strictly self-contained core `S*` (`N_0(R[S*]) = 3`), separating self-supporting cores from roller-braced clusters (`S_0 > 0, S* = 0`). Unilateral L1 force-balance LP (`lp_diag.py`) and clamped-wall `WALL_Y` / open-BC diagnostics (`OPEN_Y`, `OPEN_ALL`) complement the linear rank test.

---

## 3. Validation & Numerical Audits

1. **12/12 analytical 3D mechanism tests** ([test_rigidity3d.py](file://test_rigidity3d.py)): dimer, triangle, regular/overlapped/bidisperse/1-sliding `K_4`, octahedron, periodic `y`-pillar (`sb = 0`), `xy`-sheet (`sb = 1`), `yz`-sheet (`sb = 0`), unilateral LP sign test, and vertex-sharing `2 K_4`.
2. **`lfdem3d.cpp` physics self-test:** translation invariance `4.53e-14`, bidisperse rigid-body rotation invariance `1.45e-6`, `R_FU` symmetry `3.55e-14`, Lorentz reciprocity `2.84e-14`, Reynolds squeeze error `8.21e-12`, compressed pair `scd = 3.96e-6 > 0`.
3. **Zero-phantom-contact & `tau`-invariance audit:** All **265/265** newly analyzed snapshots (`max_gap <= -7.54e-9`) and all **30/30** bundled snapshots in `snapshots/` satisfy strict `d <= a_i + a_j`. Rank is strictly constant over `tau in [10^-11, 10^-5]` on **248/253** steady-state flowing snapshots (the 5 exceptions are razor-edge roller-braced states at `N_ss <= 10`) and **109/112** supplementary snapshots.
4. **QRP vs SVD rank & stress identity** ([fast_audit.json](file://fast_audit.json)): `11/11` exact QRP == SVD matches across `N = 250, 500`; contact shear stress identity `V sigma_xy = -f^T c_gamma` matches C++ simulator to `1.1e-16–7.4e-15`.

---

## 4. Quantitative Results

### 4.1 Multi-seed steady-state volume-fraction sweep & arrest bracket (`N = 250, mu_s = 1.0, sigma_tilde = 100, kn_tilde = 1000`)

| `phi` | Seeds | Arr | `gamma_max` | `eta_t` (± SEM) | `eta_g` | `eta_{h1}/eta_{h2}` | `sb` (`gamma >= 1.5`) | `S* > 0` (`gamma >= 1.5`) | Per-seed `sb` | `sb` (`gamma >= 2.0`) | `C_net` | `f_rig \| sb` |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: |
| 0.480 | 4 | 0 | 10.00 | 43.9 ± 0.8 | 42.7 | 1.016 | 0/4 (0.0%) | 0/4 (0.0%) | 0/1, 0/1, 0/1, 0/1 | 0/4 | 7.52 | — |
| 0.500 | 4 | 0 | 10.00 | 73.7 ± 1.5 | 70.4 | 0.965 | 0/4 (0.0%) | 0/4 (0.0%) | 0/1, 0/1, 0/1, 0/1 | 0/4 | 8.32 | — |
| 0.520 | 4 | 0 | 10.00 | 140.0 ± 4.9 | 128.4 | 0.932 | 0/4 (0.0%) | 0/4 (0.0%) | 0/1, 0/1, 0/1, 0/1 | 0/4 | 9.50 | — |
| 0.540 | 4 | 0 | 6.00 | 334.8 ± 10.3 | 291.3 | 0.839 | 1/40 (2.5%) | 0/40 (0.0%) | 0/10, 1/10, 0/10, 0/10 | 1/36 | 10.35 | 0.800 |
| 0.550 | 4 | 0 | 5.00 | 801.2 ± 72.6 | 613.9 | 1.025 | **12/60 (20.0%)** | **5/60 (8.3%)** | **4/15, 2/15, 4/15, 2/15** | **12/52 (23.1%)** | 11.06 | 0.790 |
| 0.560 | 4 | 0 | 2.41–3.95 | 1997.3 ± 446.2 | 1164.1 | 0.941 | **24/37 (64.9%)** | **18/37 (48.6%)** | **8/11, 4/5, 7/10, 5/11** | **18/29 (62.1%)** | 11.66 | 0.809 |
| 0.570 | 3 | 0* | 0.24–0.90 | 6070 ± 2485† | 2127† | 0.226† | 3/3 (100%)† | 3/3 (100%)† | 1/1, 1/1, 1/1 | — | 12.83 | 0.864 |
| 0.575 | 3 | **1** | 0.20–0.61 | — (arresting) | — | 0.182† | 3/3 (100%)† | 3/3 (100%)† | 1/1, 1/1, 1/1 | — | 12.93 | 0.824 |
| 0.580 | 3 | **1** | 0.18–0.37 | — (arresting) | — | 0.077† | 3/3 (100%)† | 3/3 (100%)† | 1/1, 1/1, 1/1 | — | 13.07 | 0.827 |
| 0.590 | 3 | **1** | 0.13–0.24 | — (arrested) | — | 0.000† | 3/3 (100%)† | 3/3 (100%)† | 1/1, 1/1, 1/1 | — | 13.05 | 0.835 |

Notes: `†` Runs at `phi >= 0.570` are non-stationary/arresting (`gamma <= 0.90`, end snapshots analyzed) and are excluded from steady-state Maron–Pierce fits. `*` At `phi = 0.570`, `sd101` reached `gdot = 1.04e-6` (`eta_r = 1.81e7`, right at the `10^-6` arrest threshold) and `sd202` reached `eta_r = 5.19e4` within 40k steps. At `phi = 0.575, 0.580, 0.590`, `sd101` formally arrested (`gdot < 10^-6` for 300 steps, hitting exact `gdot = 0` at `phi = 0.590`) at `gamma = 0.203, 0.177, 0.129`, while `sd202` decayed to `eta_r = 5.45e5, 4.00e6, 2.19e6`. At `phi = 0.55`, per-seed strict-core `S* > 0` counts are `2/15, 1/15, 1/15, 1/15` (`5/52 = 9.6%` for `gamma >= 2.0`); at `phi = 0.56`, per-seed `S* > 0` counts are `6/11, 3/5, 5/10, 4/11` (`13/29 = 44.8%` for `gamma >= 2.0`).

Across all **253 steady-state flowing snapshots** (`gamma >= 1.5, phi <= 0.56`), the snapshot-level rigid fraction `f_rig` remains strongly bimodal: `205` have `f_rig = 0`, `1` has a single 6-sphere octahedron (`ss250_p550_s100_sd303/snap_g4.750.txt`, `f_rig = 0.024`), `0` fall in `(0.024, 0.688)`, and `47` lie in `[0.688, 0.880]`. All `46/46` shear-blocking (`sb = 1`) snapshots wrap all 3 periodic axes (`wrap_dim = 3`), while `1/207` non-`sb` snapshots wraps `y` without blocking shear. Thus, individual snapshots jump bimodally between floppy and system-spanning rigidity, while the *steady-state probability* `P_sb(phi)` rises intermittently from `2.5%` (`0.54`) → `20.0%` (`0.55`) → `64.9%` (`0.56`) → `100%` (`>= 0.57`).

### 4.2 Steady-state Maron–Pierce jamming fraction & fitting-range sensitivity

Fitting `eta_r(phi) = alpha (1 - phi/phi_m)^{-2}` to the 4-seed steady-state viscosities (`phi in {0.48, 0.50, 0.52, 0.54, 0.55, 0.56}`, full tables in [maron_pierce_fit.json](file://maron_pierce_fit.json)):

| Fitting range | `n` | `wlog` (`eta_t`) | `ulog` (`eta_t`) | `wlin` `eta_t^{-1/2}` | `unw` (`eta_t`) | Free exponent (`eta_t`) | `wlog` (`eta_g`) |
| --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| `[0.48, 0.54]` | 4 | 0.5741 ± 0.0009 | 0.5745 ± 0.0011 | 0.5741 ± 0.0009 | 0.5757 ± 0.0007 | 0.5893 (`nu=2.55`) | 0.5777 ± 0.0008 |
| `[0.48, 0.55]` | 5 | 0.5734 ± 0.0008 | 0.5720 ± 0.0010 | 0.5734 ± 0.0008 | 0.5696 ± 0.0010 | 0.5758 (`nu=2.09`) | 0.5773 ± 0.0008 |
| **`[0.48, 0.56]`** | **6** | **0.5735 ± 0.0007** | **0.5738 ± 0.0007** | **0.5735 ± 0.0007** | **0.5757 ± 0.0009** | **0.5754 (`nu=2.08`)** | **0.5779 ± 0.0007** |
| `[0.50, 0.55]` | 4 | 0.5742 ± 0.0010 | 0.5721 ± 0.0014 | 0.5741 ± 0.0010 | 0.5695 ± 0.0012 | 0.5662 (`nu=1.65`) | 0.5781 ± 0.0009 |
| `[0.50, 0.56]` | 5 | 0.5742 ± 0.0009 | 0.5740 ± 0.0009 | 0.5741 ± 0.0009 | 0.5758 ± 0.0010 | 0.5717 (`nu=1.88`) | 0.5786 ± 0.0008 |
| `[0.52, 0.56]` | 4 | 0.5740 ± 0.0014 | 0.5742 ± 0.0013 | 0.5738 ± 0.0014 | 0.5758 ± 0.0012 | 0.5705 (`nu=1.79`) | 0.5790 ± 0.0013 |

Unlike the earlier short-run fits, the steady-state weighted divergence is robust across all 6 nested fitting ranges: `phi_m in [0.5734, 0.5742]` for `wlog`/`wlin` on `eta_t` (full spread across all 5 weightings × 6 ranges: `[0.5695, 0.5758]`; strain-harmonic `eta_g` `wlog`: `[0.5773, 0.5790]`, all weightings `[0.5737, 0.5826]`), matching the direct arrest onset at `phi = 0.575` (and near-arrest at `0.570`). Consequently, the steady-state `N = 250` spanning-rigidity precursor (`phi = 0.55–0.56`) lies `Delta phi ≈ 0.01–0.025` below arrest (`0.574` ± range/convention uncertainty `0.004`).

### 4.3 Multi-seed steady-state stress sweep (`phi = 0.56, mu_s = 1.0, kn_tilde = 1000, N = 250`)

| `sigma_tilde` | Seeds | `gamma_max` | `eta_t` (± SEM) | `d log eta_t / d log sigma` | `TRUE sb` (`gamma >= 1.5`) | `TRUE S*` (`gamma >= 1.5`) | Per-seed `sb` | `TRUE sb` (`gamma >= 2.0`) | `ASTK sb` | `k>=4 wy` | `C>=12 wy` |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 1.0 | 3 | 4.00 | 40.1 ± 0.2 | — | 0/18 (0.0%) | 0/18 (0.0%) | 0/6, 0/6, 0/6 | 0/15 | — | 0/18 | 0/18 |
| 3.0 | 3 | 4.00 | 109.7 ± 7.3 | 0.917 | 0/18 (0.0%) | 0/18 (0.0%) | 0/6, 0/6, 0/6 | 0/15 | — | 6/18 | 0/18 |
| 10.0 | 4 | 3.70–4.38 | 471.5 ± 33.8 | **1.211** | **0/45 (0.0%)** | **0/45 (0.0%)** | **0/12, 0/10, 0/10, 0/13** | **0/37 (0.0%)** | **41/45** | **45/45** | **43/45** |
| 30.0 | 4 | 2.20–3.12 | 1096.1 ± 83.4 | 0.768 | **9/23 (39.1%)** | **4/23 (17.4%)** | **3/6, 3/5, 2/4, 1/8** | **6/15 (40.0%)** | 23/23 | 23/23 | 23/23 |
| 100.0 | 4 | 2.41–3.95 | 1997.3 ± 446.2 | 0.498 | **24/37 (64.9%)** | **18/37 (48.6%)** | **8/11, 4/5, 7/10, 5/11** | **18/29 (62.1%)** | — | 37/37 | 37/37 |

Across 4 independent steady-state runs per stress, `sigma_tilde = 10` sits at the top of the steepest shear-thickening interval (`3 -> 10`, slope `1.211 > 1`) with **zero** spanning rigidity (`0/45`, `C_net = 10.49`), whereas `sigma_tilde = 30` exhibits spanning rigidity in **all 4/4 seeds** (`9/23 = 39.1% sb`, `4/23 = 17.4% S*`, `C_net = 11.27`). Thus, at `phi = 0.56, N = 250`, steady-state spanning rigidity turns on in `sigma_tilde in (10, 30]`, above the steepest thickening interval `[3, 10]`, while `ASTK`, `k >= 4`, and `C >= 12` already falsely report spanning clusters in `91–100%` of `sigma_tilde = 10` snapshots.

### 4.4 Larger-system start-up observations (`N = 500, 1000`), friction/stiffness robustness, and `C_net` collapse

Our supplementary sweep ([all_runs.csv](file://all_runs.csv), [all_snapshots.csv](file://all_snapshots.csv), [cores_and_lp_summary.json](file://cores_and_lp_summary.json)) provides finite-strain single-seed checks at larger sizes and varied parameters:
- **`N = 500, 1000` (start-up/short-strain caveat):** Single-seed runs (`gamma = 0.27–2.37`) show `0/7` (`N=500`) and `0/4` (`N=1000`) spanning rigidity at `phi = 0.54`, `0/4` (`N=500`) and `0/3` (`N=1000`) at `phi = 0.55`, roller-braced spanning clusters (`S_0 > 0, S* = 0`) at `phi = 0.56` (`N=500`: `2/2 sb, S*=0`, `eta_r = 1186–1868`; `N=1000`: `1/2 sb` at `g=0.500`, `S_0=782 -> S*=0`, `eta_r = 1060.0`), and strictly self-contained cores `S* > 0` at `phi = 0.57` (`N=500`: `S* = 424 [84.8%]`, `eta_r = 4983`; `N=1000`: `S* = 788 [78.8%]`, `N_0 = 3`, `N_ss = 69`, `rank = 4725` invariant over `[10^-11, 10^-5]`, `sv_gap = 7.30e10`, `eta_r = 2814.3`). Because these `N >= 500` trajectories are short (`gamma <= 0.94` at `phi >= 0.56`), they are reported as finite-strain observations rather than steady-state onset statistics.
- **`C_net` collapse & 3D redundancy:** Across all **235 steady-state frictional snapshots** (`sigma_tilde >= 3`), non-`sb` states have `max C_net = 11.598` (`p95 = 11.387`) vs `sb` `min C_net = 11.250` (`p05 = 11.411`), and `S* = 0` has `max C_net = 11.742` (`p95 = 11.555`) vs `S* > 0` `min C_net = 11.429` (`p05 = 11.543`), closely matching the supplementary sweep (`120` snaps across `N = 250–1000`, `mu_s = 0.5, 1.0`, `kn_tilde = 500–2000`, `lub_max_gap = 0.3, 0.5`, Euler & Heun-PC). Above onset, 3D sliding-only networks sustain large Maxwell redundancy `C_net - C_ind` up to `1.00–1.38` while `C_ind` saturates below `2 d_f = 12`.
- **Frictionless/moderate friction, stiffness, unilateral LP, and boundary conditions (supplementary sweep):** Frictionless controls (`mu_s = 0`, `n = 12`) have `TRUE = 0/12`; at `mu_s = 0.5`, rigidity shifts upward to `phi >= 0.60` (`m05_p59` has `TRUE = 0` vs `ASTK = 0.884`). Varying `kn_tilde in {500, 1000, 2000}` (overlaps `4–14%`) preserves `TRUE = 0` at `phi = 0.54` and spanning rigidity at `phi = 0.56` along the same `C_net` curve. Unilateral L1 Coulomb LP (`lp_diag.py`) reveals a three-stage hierarchy (static cone residual `-> 0` for `phi >= 0.55`; kinetic `slipdir -> 0` for `eta_r >= 7322`; frictionless sliding `slide0 -> 0` only near arrest `eta_r = 1.68e6`). Clamped parallel-plate walls (`WALL_Y`) lock earlier (`phi = 0.54`), `OPEN_Y` turns on at `phi >= 0.57` (`N <= 500`), and `OPEN_ALL = 0` on all tested `N <= 500` snapshots.

---

## 5. Limitations & Open Questions

1. **Steady-state finite-size scaling (`N >= 500`):** Demonstrated multi-seed steady-state statistics are established here at `N = 250`; `N = 500, 1000` runs remain single-seed start-up trajectories (`gamma <= 0.94` at `phi >= 0.56`), so the large-`N` sharpness and location of `phi_rig(N -> infinity)` (and whether `P_sb(phi)` sharpens into a true discontinuous transition or remains continuous) remain open.
2. **Fine stress grid in `(10, 30)`:** At `phi = 0.56, N = 250`, steady-state onset is bracketed to `sigma_tilde in (10, 30]`; intermediate stresses (e.g., `15, 20`) were not simulated.
3. **Stiffness, rolling friction, and hydrodynamics:** `kn_tilde = 1000` gives `~7–9%` maximum overlap; stiffer limits (`kn_tilde >= 4000`), rolling resistance, and far-field many-body Stokesian hydrodynamics remain open.
4. **Bilateral rank vs. unilateral rigidity & open BCs:** Linear rank treats contacts bilaterally (complemented here by 16-gon unilateral L1 force-balance LP); exact SOCP and unilateral infinitesimal rigidity, plus open-BC scaling at `N >= 1000`, remain open.

---

## 6. Reproducibility

All verification checks (12 analytical 3D rigidity tests, zero-warning C++17 build & physics self-test of `lfdem3d.cpp`, strict `d <= a_i + a_j` zero-phantom checks across all 29 bundled snapshots, and exact QRP==SVD / stress-identity / `S*` / `ASTK` / proxy / `LP_L1` checks across original + new steady-state & arrested snapshots) run self-contained on 1 CPU core:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" \
  python3 submission/reproduce_verify.py
```

Key files in `submission/`:
- [lfdem3d.cpp](file://lfdem3d.cpp), [rigidity3d.py](file://rigidity3d.py), [core3d.py](file://core3d.py), [lp_diag.py](file://lp_diag.py), [rig_metrics.py](file://rig_metrics.py), [analyze_snapshots.py](file://analyze_snapshots.py), [test_rigidity3d.py](file://test_rigidity3d.py), [reproduce_verify.py](file://reproduce_verify.py)
- Primary steady-state data: [steady_state_runs.csv](file://steady_state_runs.csv), [steady_state_runs.json](file://steady_state_runs.json), [steady_state_snapshots.csv](file://steady_state_snapshots.csv), [steady_state_snapshots.json](file://steady_state_snapshots.json), [maron_pierce_fit.json](file://maron_pierce_fit.json)
- Supplementary sweep data: [all_runs.csv](file://all_runs.csv), [all_runs.json](file://all_runs.json), [all_snapshots.csv](file://all_snapshots.csv), [all_snapshots.json](file://all_snapshots.json), [cores_and_lp_summary.json](file://cores_and_lp_summary.json), [fast_audit.json](file://fast_audit.json), [searches.txt](file://searches.txt), and `snapshots/` (30 zero-phantom 3D snapshots: 23 original + 7 new steady-state & arrested snapshots).
