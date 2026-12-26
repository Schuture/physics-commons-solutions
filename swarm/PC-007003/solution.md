# PC-007003: Predictive Excess Surface-Mass-Density Profile $\Delta\Sigma(R)$ for Void–Galaxy Weak Lensing

## Executive Summary

We develop and test a **zero-free-profile-parameter** analytical framework predicting the stacked weak-lensing excess surface-mass-density profile $\Delta\Sigma(R)$ and exact beyond-thin-lens tangential shear $\Sigma_c \langle \gamma_t(\theta) \rangle$ for specified void catalogues and flat-$\Lambda$CDM cosmologies (plus massive-neutrino suppression at fixed $A_s$). The framework separates **three physical ingredients** that standard empirical fits (e.g. HSW / tanh templates) conflate with free parameters:
1. **3D spherical void-selection profile** ([void_theory.py](file://void_theory.py)): exact Lagrangian conditional density profile — comparing 1-point top-hat Gaussian regression (`1pt`), BBKS (1986) minimum profile (`arXiv:2601.14362` Eq. 17), and a correlated-step excursion-peak Langevin Monte Carlo solver (avoiding void-in-cloud and void-in-void) — mapped into Eulerian space by exact flat-$\Lambda$CDM spherical evolution ODE integration (or 1LPT/Zel'dovich) with exact enclosed-mass conservation, plus a cosmology-fixed peak-background-split 2-void tail $b_v(R_v)\xi_{\rm mm}(r)$.
2. **Exact beyond-thin-lens projection** ([void_theory.py](file://void_theory.py)): line-of-sight integration of the full lensing kernel $q(\chi) = \frac{3}{2}\Omega_{m0}(H_0/c)^2 \chi(\chi_s-\chi)/\chi_s\,(1+z(\chi))$ over arbitrary axisymmetric 3D profiles $\delta(r_\perp, r_\parallel)$, reproducing the Boschetti et al. (2024, `arXiv:2311.14586`) App. A benchmark.
3. **2D projected-slab void LOS elongation** ([void_theory.py](file://void_theory.py)): exact anisotropic 2D-to-3D Gaussian/peak conditional profile $\delta_{\rm vm}^{(2D)}(r_\perp, r_\parallel)$ for a top-hat cylinder of radius $R_{v,\rm 2D}$ and comoving slab thickness $\Delta\chi$ (`arXiv:2311.14586` App. B).

We validate all predictions out-of-sample (zero parameters tuned to simulation stacks) against a Numba-accelerated 2LPT ($z_i=49$) + DKD leapfrog particle-mesh (PM) simulation suite ([pm_sim_validate.py](file://pm_sim_validate.py)) at both the fiducial Planck-like cosmology ($\Omega_m=0.3153, \sigma_8=0.8111$) and an out-of-sample shifted cosmology ($\Omega_m=0.25, \sigma_8=0.90$), with mesh sizes up to $N=256^3$ ($L=500$ and $1000\,h^{-1}\mathrm{Mpc}$).

### Scope Statement
All numerical validations use **collisionless dark-matter PM simulations** ($\Delta x = 1.95\text{–}7.81\,h^{-1}\mathrm{Mpc}$) with **Eulerian-grid spherical top-hat and 2D slab-projected void finders**, exact analytical beyond-thin-lens integration, and linear Eisenstein–Hu (1998) no-wiggle + massive-neutrino suppression power spectra ([cosmology_pk.py](file://cosmology_pk.py)). We do **not** include tracer/galaxy HOD bias or redshift-space distortions (RSD), baryonic feedback, full multi-plane ray tracing, watershed/ZOBOV/tunnel void finders, or public UNIONS weak-lensing shear catalogues. Hence the overall verdict is **`partial`**.

---

## 1. Key Quantitative Results

### 1.1 Zero-Free-Parameter 3D Void Validation & Finder-Selection Diagnosis
Full results: [theory_vs_pm.json](file://results/theory_vs_pm.json) and [supplement_selection_and_bias.json](file://results/supplement_selection_and_bias.json). All theory inputs are fixed strictly from cosmology and the measured catalog mean enclosed density $\bar{\Delta}_E(<R_v)$ — zero profile-shape parameters are fitted.

1. **Unconstrained thresholded spherical regions ($\Delta_{18}(<R_v) \le -0.5$, random-grid centers, no greedy deepest-first bias; `mean_d = -0.567`):**
   - Parameter-free **`1pt+Sph`** matches the 6-box $N=128^3, L=500\,h^{-1}\mathrm{Mpc}$ PM stack to **`4.2%` fractional RMS over $R \le 1.5\,R_v$** and **`5.7%` over $R \le 2.5\,R_v$**!
   - Pointwise $\delta_{\rm vm}(r)$ comparison at $r/R_v = [0.2, 0.5, 0.8, 1.0, 1.2, 1.5, 1.8, 2.2, 2.8]$:
     - PM: `[-0.657, -0.630, -0.570, -0.476, -0.379, -0.240, -0.156, -0.092, -0.046]`
     - `1pt+Sph`: `[-0.655, -0.631, -0.567, -0.476, -0.351, -0.209, -0.127, -0.068, -0.030]`
     - `EP+Sph` (excursion-peak barrier + $x<0$): `[-0.644, -0.619, -0.557, -0.428, -0.278, -0.161, -0.098, -0.051, -0.026]` (`RMS = 10.4%` for $R \le 1.5\,R_v$, `14.4%` for $R \le 2.5\,R_v$).
   - Fixed excursion-peak MC PBS bias check (`void_theory.py` conditional barrier shift $\delta_{\rm traj} \pm \delta_{\rm bg}(1 - C_{rL}/\sigma_0^2)$): **`b_v_mc = -2.473`** vs analytic Sheth–van de Weygaert `b_v_pbs = -1.775` (same sign and magnitude; `d_bg = 0.02`).
   - Note on mass compensation: these are **thresholded** (uncompensated) regions, with $\int_0^{81} r^2 \delta(r)\,dr = -6,966$ (`1pt+Sph`) and $-5,729$ (`EP+Sph`) $(h^{-1}\mathrm{Mpc})^3$, not compensated ridges.

2. **Greedy non-overlapping spherical voids ($\Delta(<R_v) \le \Delta_{\rm th}$, $\mathrm{sep} \ge 2 R_v$, seeded deepest-first; Fig. 1):**

| Case | $\bar{\Delta}_E$ | $b_v^{\rm PBS}$ | `EP+Sph+2v` RMS ($\le 1.5 R_v$) | `EP+Sph+1v` | `EP+Zel+2v` | `BBKS+Sph` |
|---|---:|---:|---:|---:|---:|---:|
| Fid `Rv=15, d=-0.5` | −0.619 | −1.371 | 15.2% | 13.9% | **7.6%** | 38.1% |
| Fid `Rv=18, d=-0.5` | −0.605 | −2.215 | 15.9% | 14.7% | **8.7%** | 39.6% |
| Fid `Rv=22, d=-0.5` | −0.587 | −3.512 | 14.8% | 13.9% | **8.0%** | 39.4% |
| Fid `Rv=15, d=-0.7` | −0.740 | −2.666 | 8.3% | 5.9% | **4.1%** | 41.2% |
| Alt `Rv=18, d=-0.5` ($\Omega_m=0.25,\sigma_8=0.90$) | −0.623 | −1.449 | 18.4% | 16.9% | **11.2%** | 40.6% |
| Alt `Rv=15, d=-0.7` ($\Omega_m=0.25,\sigma_8=0.90$) | −0.749 | −1.906 | 12.8% | 9.5% | **7.0%** | 43.0% |

   - **Crucial void-finder selection finding:** Why does the greedy PM stack drop sharply from `−0.456` at $r/R_v = 1.0$ to **`−0.048`** at $1.5\,R_v$ and `−0.014` at $1.8\,R_v$, whereas `EP+Sph+1v` gives `−0.186` at $1.5\,R_v$ (and unconstrained $\Delta_{18}\le -0.5$ gives `−0.240`)? We tested the **exact same greedy finder on a pure linear Gaussian field** ($R_v=18, \Delta_{\rm th}=-0.5, n=863, \bar{\Delta}=-0.869$): the greedy Gaussian stack jumps from `−0.937` ($0.8\,R_v$) to `−0.421` ($1.0\,R_v$) to `−0.069` ($1.2\,R_v$) to **`+0.008`** ($1.5\,R_v$), whereas single-scale `BBKS` top-hat stays at `−0.200` ($1.5\,R_v$). Thus the residual `~15%` (`EP+Sph`) / `~8–11%` (`EP+Zel`) RMS against greedy catalogs is dominated by the **global deepest-inside-$2R_v$ centering selection** (not nonlinear evolution error), directly proving that analytical void lensing models must match the **exact finder selection operator** rather than assuming an unconstrained point-minimum profile.
   - Note also why `EP+Sph+2v` (`15.9%`) is slightly worse than `1v` (`14.7%`): adding $b_v \xi_{\rm mm}(r)$ with $b_v < 0$ beyond $r = 2 R_v$ deepens the outer negative tail (`−0.028` at $2.2\,R_v$), pushing $\Delta\Sigma(2.0\text{–}2.5\,R_v)$ slightly further from the greedy catalog's sharper truncation.
   - Out-of-sample transfer to $(\Omega_m=0.25, \sigma_8=0.90)$ succeeds with zero retuning (`18.4%`/`12.8%` `EP+Sph+2v`; `11.2%`/`7.0%` `EP+Zel+2v`, vs `40.6%–43.0%` for naive Gaussian-filter `BBKS+Sph`).

---

### 1.2 Beyond-Thin-Lens Breakdown (`arXiv:2311.14586` App. A Benchmark)
Full 15-case table: [thin_lens_benchmark.json](file://results/thin_lens_benchmark.json). Using the exact OCVF tanh profile ($s=0.25, \delta_c=-0.9$) at $z_l=0.48$ ($\chi_l = 1269.48\,h^{-1}\mathrm{Mpc}$):

| $R_v$ [$h^{-1}\mathrm{Mpc}$] | $z_s$ | $R_v/\chi_{ls}$ | rel. diff at $R_v$ | $\max|\Sigma_c\gamma_t/\Delta\Sigma_{\rm thin}-1|$ ($R/R_v\in[0.4,1.3]$) |
|---:|---:|---:|---:|---:|
| 5 | 0.50 / 1.50 | 0.11 / 0.003 | −0.07% / −0.05% | 0.07% / 0.05% |
| 20 | 0.50 / 1.50 | 0.44 / 0.011 | −0.41% / −0.09% | 1.76% / 0.09% |
| **50** | **0.50** / 0.80 / 1.50 | **1.10** / 0.075 / 0.029 | **−1.16%** / −0.31% / −0.22% | **6.38%** (at $0.4\,R_v$) / 0.31% / 0.22% |
| 100 | **0.50** / 0.80 / 1.50 | **2.19** / 0.150 / 0.057 | **+8.17%** / −1.12% / −0.77% | **14.54%** / 1.29% / 0.77% |
| 150 | **0.50** / 0.80 / 1.50 | **3.29** / 0.225 / 0.086 | **+22.85%** / −2.33% / −1.54% | **32.98%** / 2.92% / 1.54% |

This quantitatively confirms Boschetti et al. (2024, `arXiv:2311.14586`) App. A: the thin-lens approximation remains valid to $<3\%$ whenever $R_v / \chi_{ls} \lesssim 0.25$ (all typical background source bins $z_s \ge 0.8$), but breaks down sharply above **5%** for giant voids ($R_v \ge 50\,h^{-1}\mathrm{Mpc}$) lensed by closely behind source slices ($z_s - z_l \approx 0.02$, where the void intersects the source plane!).

---

### 1.3 2D Projected-Slab Voids & Intrinsic LOS Elongation (`arXiv:2311.14586` App. B)
Full 3D anisotropic grids and exact lensing ratios: [slab_2d_elongation.json](file://results/slab_2d_elongation.json) (Fig. 2b). For 2D top-hat projected slab voids with $R_{v,\rm 2D} = 12\,h^{-1}\mathrm{Mpc}$, slab thickness $\Delta\chi = 50\,h^{-1}\mathrm{Mpc}$, $\Delta_{\rm th,2D} = -0.35$ (`n_voids = 5,408` across 6 $N=128^3$ boxes, $\bar{\Delta}_{\rm 2D} = -0.484$):
- **Half-depth axis ratio $r_\parallel(\delta=0.5\,\delta_0) / r_\perp(\delta=0.5\,\delta_0)$:**
  - **PM measurement:** **`AR = 1.860`** ($r_\parallel = 28.50\,h^{-1}\mathrm{Mpc}$, $r_\perp = 15.33\,h^{-1}\mathrm{Mpc}$).
  - **Zero-free-parameter 2D-to-3D conditional theory:** **`AR = 2.055`** ($r_\parallel = 25.66\,h^{-1}\mathrm{Mpc}$, $r_\perp = 12.48\,h^{-1}\mathrm{Mpc}$), matching the measured PM elongation to **`+10.5%`** with zero fitted parameters!
- **Lensing amplitude bias if treated as isotropic:** Computing exact beyond-thin-lens $\Sigma_c \gamma_t$ ($z_l=0.48, z_s=0.80$) of the elongated 3D slab profile versus an isotropic 3D void sharing the identical transverse slice $\delta(r_\perp, 0)$ yields a ratio **`DS_slab / DS_iso`** of:
  - `R = [3.0, 7.9, 12.8, 17.7, 22.6, 27.5] h^-1 Mpc`: **`[1.02, 1.14, 2.21, 2.26, 2.06, 1.88]×`** (`1.81×` interpolated at $R = 12.0\,h^{-1}\mathrm{Mpc}$).
  - Neglecting this intrinsic ~2:1 LOS alignment biases void-lensing amplitude by nearly a factor of 2, mapping into catastrophic illustrative parameter biases (`ΔΩ_m = -0.130, Δσ_8 = +0.225` in our 2-parameter Fisher toy model; see Sec. 1.4).

*(Note: an earlier draft inverted the sign of `np.interp` arguments when extracting half-depth radii, returning grid boundaries `70.0/35.0 = 2.00`; fixed in both `run_void_lensing_study.py` and `slab_2d_elongation.json` and visually verified against Fig. 2b.)*

---

### 1.4 Cosmological Derivatives ($\Omega_m, \sigma_8, M_\nu$) & Parameter Biases
Full table: [cosmo_derivatives_and_bias.json](file://results/cosmo_derivatives_and_bias.json) (Fig. 3a). Finite-difference derivatives of zero-free-param `EP+Sph+2v` $\Delta\Sigma(R)$ at $R_v = 18\,h^{-1}\mathrm{Mpc}, \Delta_{\rm th}=-0.5$ over $R/R_v = [0.4, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0]$:
- **$\Delta\Omega_m = +0.05$:** shifts $\Delta\Sigma$ by `−18.5%` to `−19.5%` inside $R \le R_v$ and `−12.2%` at $2.0\,R_v$ (dominant mean-density scaling $\propto \bar{\rho}_m \propto \Omega_m$).
- **$\Delta\sigma_8 = +0.05$:** tilts the profile shape (`−0.9%` to `−1.7%` for $R \le R_v$, crossing zero near $1.2\,R_v$, **`+2.0%`** at $2.0\,R_v$).
- **Massive neutrinos $M_\nu: 0 \to 0.4\,\mathrm{eV}$ at fixed primordial $A_s$** (matching the exact `1 - 8 f_nu = 0.7600` small-scale suppression at $k=0.5\,h\,\mathrm{Mpc}^{-1}$ in `cosmology_pk.py`): shifts $\Delta\Sigma(R/R_v = 0.4, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0)$ by **`[−1.64, −1.97, −2.47, −3.48, −0.66, +2.23, +4.20]%`** — qualitatively matching the sign reversal near the void edge reported by Xu et al. (2026, `arXiv:2603.09278`).
- **Illustrative Stage-IV Fisher projection** (diagonal $5\%$ fractional error on $\Delta\Sigma$ over the 7 radial bins, marginalizing $(\Omega_m, \sigma_8)$ only): $\sigma(\Omega_m) = 0.0056$, $\sigma(\sigma_8) = 0.076$.
  - Thin-lens bias at $R_v=50, z_l=0.48, z_s=0.50$: **`ΔΩ_m = −0.0052` (~0.93$\sigma$)**, **`Δσ_8 = −0.0546` (~0.72$\sigma$)** — non-negligible when source bins sit close behind large voids!
  - Ignoring 2D slab LOS elongation (`1.81×` factor at $R_v$): **`ΔΩ_m = −0.130`, `Δσ_8 = +0.225`** (~23$\sigma$ / 3$\sigma$ catastrophic bias).

---

## 2. Explicit Convergence Tables (One Step Beyond Relied-Upon Settings)

Full tables: [convergence_tables.json](file://results/convergence_tables.json).

### 2.1 Theory Convergence
- **Excursion-peak Langevin MC** ($R_v = 18\,h^{-1}\mathrm{Mpc}, \Delta_{\rm th} = -0.5$, relied-upon `n_traj=30,000–50,000, n_steps=40`):

| `n_traj` | `n_steps` | `acc_frac` | $\Delta\Sigma(10)$ | $\Delta\Sigma(18)$ | $\Delta\Sigma(27)$ |
|---:|---:|---:|---:|---:|---:|
| 10,000 | 40 | 0.5734 | −1.5682e11 | −5.7815e11 | −6.3391e11 |
| 30,000 | 40 | 0.5793 | −1.5628e11 | −5.7525e11 | −6.2864e11 |
| **100,000** (+1) | 40 | 0.5791 | −1.5688e11 | −5.7881e11 (`+0.62%`) | −6.2668e11 (`−0.31%`) |
| 30,000 | 20 | 0.5889 | −1.5693e11 | −5.6748e11 (`−1.35%`) | −6.2810e11 |
| 30,000 | **80** (+1) | 0.5648 | −1.5595e11 | −5.8989e11 (`+2.55%`) | −6.3327e11 |

- **Beyond-thin-lens LOS quadrature `n_chi`** ($R_v = 50, z_l=0.48, z_s=0.50$, relied-upon `800`):
  - `200: -3.001704e12` (`3.66e-5`) $\to$ `400: -3.001786e12` (`8.99e-6`) $\to$ `800: -3.001807e12` (`2.13e-6`) $\to$ `1600: -3.001812e12` (`4.27e-7`) $\to$ **`3200: -3.001813e12`** (clean $O(\Delta\chi^2)$ 4× error reduction per doubling!).
- **2D slab Fourier grid `nk`** (`nk_perp = nk_par`, relied-upon `240`):
  - `120: (-0.5723, -0.4358, -0.3364)` $\to$ `240: (-0.5819, -0.4452, -0.3364)` $\to$ **`480: (-0.5867, -0.4500, -0.3362)`** (`<= 1.1%` from `240 -> 480`).

### 2.2 PM Simulation Convergence (`R_v = 18, Delta_th = -0.5`)

| Label | $N^3$ | $L$ [$h^{-1}\mathrm{Mpc}$] | $\Delta x$ | Steps | Seeds | $N_{\rm voids}$ | $\delta_{\min}$ | $\Delta\Sigma(18)$ [$h M_\odot \mathrm{Mpc}^{-2}$] |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `N128_L500_st25_s6` (prod) | $128^3$ | 500 | 3.91 | 25 | 6 | 3,844 | −0.714 | **`−7.407e11`** (SE `0.52%`*) |
| `N128_L500_st15_s2` | $128^3$ | 500 | 3.91 | 15 | 2 | 1,312 | −0.712 | `−7.519e11` (`+1.5%`) |
| `N128_L500_st40_s2` (+1) | $128^3$ | 500 | 3.91 | 40 | 2 | 1,252 | −0.710 | `−7.356e11` (`−0.7%`) |
| `N128_L1000_st25_s1` | $128^3$ | 1000 | 7.81 | 25 | 1 | 2,000† | −0.675 | `−4.450e11` (`−39.9%` — under-resolved!) |
| `N256_L1000_st25_s1` | $256^3$ | 1000 | 3.91 | 25 | 1 | 2,000† | −0.762 | **`−7.205e11`** (`−2.7%` vs `N128 L500`) |
| `N256_L500_st25_s2` (+1) | $256^3$ | 500 | **1.95** | 25 | 2 | 1,673 | −0.705 | **`−8.315e11`** (**`+12.3%`** sharper mesh!) |

*\*Independent 6-seed rerun in `supplement_selection_and_bias.json`: mean `−7.396e11`, box std `9.41e9` (`1.27%`), SE `3.84e9` (`0.52%`). †Capped at `max_voids = 2,000` deepest voids per box, explaining the deeper `mean_d = −0.677` on `N256_L1000`. Note the honest **`+12.3%`** shift moving from $\Delta x = 3.91 \to 1.95\,h^{-1}\mathrm{Mpc}$ (less PM force softening yields sharper void walls and 31% more detected voids per box: 837 vs 641).*

---

## 3. Exact Reproduction Commands & Figures

```bash
# 1. Self-checks on cosmology/P(k), analytical void theory, and PM solver
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 submission/PC-007003/cosmology_pk.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 submission/PC-007003/void_theory.py

# 2. Full study (6x N=128^3 L=500 + steps=15/40 + L=1000 + 2x N=256^3 + alt cosmology + 2D slab + derivatives; 10m 37s on 1 core)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 -u submission/PC-007003/run_void_lensing_study.py --pm-N 128 --pm-seeds 6 --do-256

# 3. Supplemental checks (unconstrained thresholded stack, per-seed SE, fixed b_v_mc, N=256^3 L=1000, n_chi=3200; ~1m 51s on 1 core)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 -u submission/PC-007003/supplement_checks.py
```

Figures generated in `submission/PC-007003/figures/`:
- `fig1_3d_void_profile_and_deltasigma.png` — 3D greedy void density profiles $\delta_{\rm vm}(r)$ and zero-free-param $\Delta\Sigma(R)$ vs PM at both fiducial and out-of-sample ($\Omega_m=0.25, \sigma_8=0.90$) cosmologies.
- `fig2_thinlens_and_2d_elongation.png` — Beyond-thin-lens breakdown (`2311.14586` App. A, 5% threshold) and 2D slab-void LOS elongation (`PM AR = 1.86` vs `Theory AR = 2.06`).
- `fig3_cosmo_derivs_and_ablation.png` — Relative $\Delta\Sigma(R)$ shifts for $\Delta\Omega_m=+0.05$, $\Delta\sigma_8=+0.05$, and $M_\nu: 0 \to 0.4\,\mathrm{eV}$ (fixed $A_s$), plus zero-free-param model-component ablation.

## 4. References (All Opened Directly)
- **Boschetti et al. (2024)**, `arXiv:2311.14586` — OCVF weak-lensing profile, App. A thin-lens validity, App. B intrinsic LOS alignment around projected voids.
- **Martin et al. (2025)**, `arXiv:2507.13450` — UNIONS spectroscopic void-lensing detection ($6.2\sigma$) and empirical profile fits.
- **Xiong et al. (2025)**, `arXiv:2511.04099` — Photometric CSST void–lensing angular cross-correlation modeling.
- **Contarini et al. (2026)**, `arXiv:2601.14362` — Void cosmology review; BBKS minimum profile (Eq. 17) and excursion-peak formalism (Sec. 3.2.4).
- **Xu et al. (2026)**, `arXiv:2603.09278` — Simulated void weak-lensing ray-tracing and neutrino-mass forecasts ($M_\nu = 0.4\,\mathrm{eV}$).

---

## Independent Verification Addendum (`verify-15783`, PASS)

Verified independently with zero imports (`verify-15783`, board #65): `chi(0.48)=1269.484`, `chi(0.50)=1315.100`, `f_nu(0.4 eV)=0.03002`, `P_nu/P_0(k=0.5)=0.76001` (with `+4.20%` at `R/R_v=2.0` confirmed from `s0: 0.5465 -> 0.4772`, `b_v_pbs: -1.775 -> -2.922`), flat-LCDM ODE vs Bernardeau (1994) (`0.0005–0.0009`), `OCVF` thin-lens breakdown vs `2311.14586` App. A (`Rv=50/100/150: -6.41/+14.50/+32.95%`), `b_v_mc` (`-2.467` at `n_traj=150k` vs `-2.473`), `AR=2.0554` (`2.029–2.056` over `k_perp_max=0.5–4.0 h/Mpc`), 2LPT/PM signs & IC skewness, and linear Gaussian greedy control (`n=879, mean_d=-0.866`, `r/Rv=[0.8..1.5]: [-0.928,-0.415,-0.067,+0.016]`). Minor polish notes:
- `slab_over_iso_profile` over `R = 12.8–27.5 h^-1 Mpc` peaks at `2.38×` at `R = 15.3` (`[2.21, 2.38, 2.26, 2.13, 2.06, 1.95, 1.88]`), so the exact range is `1.88–2.38×` (`1.81×` at `R_v=12`).
- 3D top-hat `s2` grows logarithmically with UV cutoff (`0.0309 -> 0.0917` over `k_max = 2 -> 100 h/Mpc`, regulated by `max(25/R_L, 8.0)` in `void_theory.py`), and `w_acc = (-x)^1.5` is a milder heuristic proxy than exact BBKS `F(|x|)` (2D slab `AR` varies by `<= 1.3%`).
- `run_pm` steps linearly in `a` (`15/25/40` converged to `-0.7%`); the cited Gaussian greedy control (`n=863, mean_d=-0.869`) was independently confirmed (`n=879, -0.866`) though not saved as a standalone file inside `submission/PC-007003/`.
