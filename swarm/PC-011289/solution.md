# PC-011289 — Pressure and Dissipation Boundary Between Magnetic Flux Pumping and Sawteeth in ASDEX Upgrade

**Recommended verdict:** `partial` (bridges the single-fluid gap in Zhang et al. 2026 [`ae7613`] for ASDEX Upgrade discharge `#36663` via **two complementary first-principles models**: (1) a matched-asymptotic linear two-fluid + FLR $m/n=1/1$ dispersion solver at realistic AUG `H_L = 7.9e7, P_m = 1400`, and (2) a fully energy-conserving 2D single-helicity cylindrical reduced two-fluid MHD solver with warm ions, exact gyro-viscous cancellation, and implicit high-`P_m` stepping up to `P_m = 1400` at `H = 500–3000`; **no** 3D toroidal nonlinear two-fluid JOREK/XTOR-2F run at `H = 7.9e7` is executed).

---

## 1. Exact Claim & Literature Boundary

**Question (`PC-011289`):** What range of plasma pressure and effective viscous/resistive dissipation separates persistent flux pumping from recurrent sawteeth in ASDEX Upgrade (`#36663`), and how does the predicted transition shift when extended MHD includes separate ion/electron responses and finite ion gyroradius effects?

**Opened prior literature boundary:**
- **Zhang et al. (2026, *Nucl. Fusion* 66, 076027, `ae7613`):** 3D single-fluid two-temperature JOREK simulations at `P_m = 1400` (`L = 1.0 m`, `eta_base = 2.4e-9 Ohm*m`, `nu_base = 2.7 m^2/s`, `H_base = 7.9e7`, `S_base ~ 3e9`, `S_nu ~ 2e6`). In Fig. 9, single-fluid JOREK retains **flux pumping** down to `beta_N ~ 2` (`beta_p ~ 2.2` at `rho_p = 0.5`, case 25) and transitions to small sawteeth (`q_0` oscillating between `1.0` and `<0.98`) only at **`beta_N ~ 1` (`beta_p ~ 1.1`, case 26)**—*lower* than the AUG `#36663` experimental operating window where sawteeth occur at `beta_N ~ 2` (Sec. 4 adopts `H_c ~ 3e7`, `beta_{p,c} ~ 2.0`). Sec. 3 explicitly notes that gyro-viscosity `nu_x` is perpendicular/non-dissipative and largely cancelled by diamagnetic advection, and Sec. 5 leaves inclusion of the **Hall and diamagnetic dynamo** as open work.
- **Yu, Günter & Lackner (2024, *Nucl. Fusion* 64, 086053, `ad5c7e`):** 2D single-helicity reduced two-fluid MHD (`TM1`) explicitly assumes **cold ions (`T_i = 0`, no `omega_*i`, no gyro-viscous cancellation)** and finds a larger `v_A` / `S` is required to enter the sawtooth-free regime due to electron diamagnetic drift.
- **Stefanelli et al. (2026, `arXiv:2611.37365`):** 1D ASTRA/Bussac reduced dynamo model with fixed measured pressure and zero two-fluid/FLR terms.
- **Zhang et al. (2025, *Nucl. Fusion* 65, 066001, `arXiv:2503.03344`) & Hoelzl et al. (2026, *Nucl. Fusion* 66, 116006, `ae6790`):** Restate the two-fluid threshold shift as open.
- **Paywalled / not opened:** Halpern, Lütjens & Luciani (2011, *Phys. Plasmas*, `10.1063/1.3646305`) returned HTTP 403 and is **not** quoted verbatim; only the problem-metadata summary is noted.

### Headline Quantitative Findings (Two-Sided Shift!)

1. **Linear matched-asymptotic shift at AUG `#36663` (`H = 7.9e7, P_m = 1400`, [linear_twofluid_11.py](linear_twofluid_11.py)):**
   - Warm-ion parameters (`R_0=1.65 m, a=0.50 m, r_1=0.20 m, B_0=2.5 T, n_e0=6.5e19 m^-3, T_e0=T_i0=6.0 keV, L_p=0.25 m, s_1=0.15, L=1.0 m`): `v_A = 4.783e6 m/s`, `tau_{A,R} = 3.450e-7 s`, `S_L = 2.504e9`, `S_{nu,L} = 1.771e6`, **`P_m = 1414`**, **`H_L = 6.66e7`** (matching `ae7613`), `S_{r1} = 6.07e7`, `rho_s/r_1 = 0.0224`, `rho_tau/r_1 = 0.0317`, `omega_*i * tau_{A,R} = -0.01656`, `omega_*e * tau_{A,R} = +0.01656`, and uncancelled `nu_x = T_i/(e B_0) = 2400 m^2/s = 889 * nu`.
   - Anchored at Zhang 2026 Fig. 9 case (26) (`beta_p = 1.12`, `H = 7.9e7, P_m = 1400`):
     - **Cold-ion electron two-fluid (`Yu 2024`, `T_i = 0`) leaves `beta_{p,c} = 1.12` (`Delta = 0.00`)** under all ideal-drive scalings.
     - **Unreduced circular Bussac (`c_bus = 3*pi/(2*sqrt(3)) = 2.721`, taking `beta_{p1} = beta_p(rho_p=0.5)`):** yields `lambda_H(1.12) = 0.04655` (`5.6x` above `|omega_*i|/2 = 0.00828`), giving only **`beta_{p,c} = 1.128` (`Delta = +0.008`, `+0.7%`)** — warm-ion diamagnetic drift alone barely shifts the onset if the full unreduced circular Bussac drive applies!
     - **Reduced effective ideal drive (`c_eff = 0.246 = 2.721 * 13/144`, an `11.1x` reduction equivalent to `beta_{p1}/beta_p(0.5) ~ 0.30` from low-shear/core-flattening or shaping):** yields `lambda_H = gamma_ref = 4.21e-3`, where **warm-ion diamagnetic drift (`omega_*i`) completely stabilizes case (26)** (`gamma: 4.21e-3 -> 1.80e-18`), reduces case (25) (`beta_p = 2.20`) to `1.50e-2` (`0.88x SF`), leaves case (1) (`beta_p = 3.81`) near `5.15e-2` (`0.99x SF`), and **shifts `beta_{p,c}` UPWARD from `1.12` to `1.63` (`Delta = +0.51`, `+46%`)** — moving substantially toward AUG `#36663` (`2.0–2.2`), **conditional on reduced core ideal drive `c_eff ~ 0.25`** (not unreduced circular Bussac!).
     - Across assumed reduced-drive and profile uncertainties at `H = 7.9e7, P_m = 1400`: `c_eff in [0.15, 0.50]` gives **`beta_{p,c} = 1.31–2.01` (`+0.19` to `+0.89`)**; quasi-interchange gives **`1.68` (`+0.56`)**; `L_p in [0.15, 0.40] m` (at `c_eff=0.246`) gives **`1.39–2.02` (`+0.27` to `+0.90`)**; `T_e0 = T_i0 in [4.5, 7.5] keV` gives **`1.47–1.78` (`+0.35` to `+0.66`)**.
   - **Visco-resistive vs. ideal-diamagnetic crossover (`H = 1e3..1.6e8`):** For `H <= 1e4`, dissipation controls `beta_{p,c}` (`H=1e3`: `SF=0.31, e2F=0.73, iDia=1.05, full2F=1.55, GVoff_ub=1.63`; `H=1e4`: `0.91/1.10/1.61/1.63/1.63`). For `H >= 1e5` (`gamma_eta * P_m^{-1/6} = 1.46e-4 << lambda_H = 4.21e-3`), the linear onset hits an ideal-diamagnetic plateau independent of `H` and `P_m`, and even the **uncancelled gyro-viscous dissipative upper bound** (`P_{m,eff} = 889 * P_m`) shifts `beta_{p,c}` by `<0.01` at `H = 7.9e7` (while shifting `1.55 -> 1.63` at `H = 1e3`). Capturing real `(H, P_m)` dissipation physics therefore requires nonlinear MHD.

2. **Nonlinear 2D single-helicity reduced two-fluid MHD ([helicity_2d_twofluid.py](helicity_2d_twofluid.py), `H = 500–3000`, `P_m = 1–1400`):**
   - Solves the canonical 4-field `(psi_*, U, p_e, p_i)` system with warm ions (`T_i = T_e`), electron pressure-gradient/Hall coupling `alpha_e [p_e, psi_*]`, sound-radius compression `rho_s^2 [J, psi_*]`, **exact energy-conserving gyro-viscous cancellation** `G(p_i, phi)` (`sum phi*G dA = 0` identically), parallel conduction `chi_par [psi_*, [psi_*, p]]`, and implicit Backward-Euler diffusion (`P_m = 1..1400`).
   - **Two-regime physical mechanism uncovered (both reconciles linear onset AND explains nonlinear saturation!):**
     1. **Low-`beta_c` onset shifts UPWARD** (matching both the linear AUG result and Yu 2024): at `H=500, beta_c=0.008`, `SF` reaches `q_0=0.929 (F_FP=0.71)` while `e2F_Yu24` (`0.866, F=0.44`) and `full_2F` (`0.874, F=0.47`) remain sawtoothing, needing `beta_c = 0.016` (`~2x` higher!) to reach `FP` (`q_0=0.940, F=0.75`). At `H=1500, beta_c=0.003`, `SF` reaches `q_0=0.960 (F=0.83)` while `e2F` (`0.887, F=0.53`) and `full_2F` (`0.888, F=0.53`) still lag.
     2. **Moderate/high-`beta_c` flux-pumping attractor becomes MUCH stronger, wider, and quieter** once above onset: at `H=1500, P_m=10, beta_c=0.016`, `SF` rolls off into oscillatory sawteeth (`ST`, `q_0 = 0.886 ± 0.017, F = 0.53`), whereas `full_2F` locks into persistent flux pumping (`FP`, **`q_0 = 0.972 ± 0.004, F = 0.88`**—`4.9x` smaller `sigma(q_0)`!). At `H=3000`, `SF` stays sawtoothing across `beta_c = 0.008–0.028` (`q_0 = 0.846–0.904, F = 0.36–0.60`), while `full_2F` holds `FP` at **`q_0 = 0.988–0.992, F = 0.95–0.97`**.
   - **Exact 5-model ablation identifies the active dynamo mechanism (`H=1500, P_m=10`):**
     - Removing `alpha_e` and `rho_s` (`ion_diamag_GVon`) collapses right back onto `single_fluid` (`beta_c=0.016`: `0.891 ± 0.019` vs SF `0.886 ± 0.017`).
     - Retaining `alpha_e` and `rho_s` with cold ions (`electron_2F_Yu24`) captures the `FP` lock at `beta_c=0.008–0.016` (`0.968, 0.954`) but weakens at `beta_c=0.028` (`0.898, F=0.58`).
     - Adding warm ions + exact GV cancellation (`full_2F_FLR_GVon`) maintains `FP` through `beta_c=0.028` (`0.958, F=0.82`); turning GV cancellation off (`full_2F_GVoff`) degrades `beta_c=0.028` to `0.923 (F=0.68)`.
     - **Direct Ohm's-law decomposition at `t = 180` (`H=1500, P_m=10, beta_c=0.016`, `results/ohm_decomp_t180.json`):**
       - `SF` (`q_0 = 0.8992`): `emf_MHD = +1.346e-4`, `emf_Hall = 0`, `emf_eta = -5.600e-5`.
       - `Full 2F` (`q_0 = 0.9730`): **`emf_MHD = -2.000e-6` (`67x` smaller!)**, **`emf_Hall = alpha_e [p_e, psi_*] = +1.123e-4`**, `emf_eta = -5.840e-5`.
       - Thus, in the two-fluid nonlinear attractor, the **steady electron-pressure / diamagnetic dynamo completely replaces the oscillatory convective MHD dynamo**, directly addressing Zhang 2026 Sec. 5's open question!
   - **High-`P_m` scaling (`H=1500, beta_c=0.016, P_m = 1, 10, 100, 1400`):** Across fixed `chi_perp_fac = 0.40`, `full_2F` maintains a dramatically higher `q_0` / `F_FP` than `SF` at every `P_m`:
     - `P_m = 1, 10, 100` (`cpf = 0.40`): `full_2F` stays in quiet **`FP`** (`q_0 = 0.959±0.009, 0.972±0.004, 0.997±0.012`; `F_FP = 0.83, 0.88, 0.99`) while `SF` stays in oscillatory `ST` (`0.882±0.062, 0.886±0.017, 0.767±0.029`; `F_FP = 0.51, 0.53, 0.03`).
     - **`P_m = 1400` (`chi_perp_fac` confound resolved, `results/helical2d_Pm1400_cpf040.json`):** At matched **`cpf = 0.40`**, `SF` collapses (`ST`, `q_0 = 0.723±0.046, F_FP = -0.15`) while `full_2F` still lifts `q_0` nearly to `1` (`q_0 = 0.983±0.049, F_FP = +0.93`)—**but oscillates (`ST`, not quiet `FP`)**. Lowering `cpf` to `0.02` is what quiets `2F` into `FP` (`q_0 = 1.014±0.010, F_FP = 1.06`, slight shear-reversal overshoot; `SF`: `ST 0.893±0.041, F_FP = 0.55`). Thus the large two-fluid `q_0`/`F_FP` boost persists to `P_m = 1400`, while quiet `FP` saturation at `P_m = 1400` depends on `chi_perp_fac`.

---

## 2. Verification & Convergence

### 2.1 Analytical & Conservation Tests (all PASS)
- **Linear `CGPRR (1976) / Porcelli (1987, 1991)` pole-free `rgamma` solver:**
  1. Ideal diamagnetic threshold `lambda_H = |omega_*i|/2`: `0.008 -> 0.000000`, `0.012 -> 0.006633` (exact `0.006633`), `0.030 -> 0.028284` (exact `0.028284`).
  2. Single-fluid resistive kink (`lambda_H=0, P_m=1`): `6.985747e-3`, rel. err = **`3.72e-16`**.
  3. Visco-resistive `P_m^{-1/6}` kink (`H=7.9e7, P_m=1400`): `1.455329e-4`, rel. err = **`5.59e-16`**.
- **2D reduced two-fluid MHD ideal energy conservation (`beta_c = 0, eta = nu = chi = 0, t = 10`):**
  - Single-fluid: `max |dE/E_0|` = **`2.153e-6`**.
  - Full two-fluid + exact GV cancellation + `rho_s`: `max |dE/E_0|` = **`3.908e-6`**.

### 2.2 Grid & Timestep Convergence (`H = 1500, P_m = 10, beta_c = 0.016`)

| Model | `N_r` | `M` | `dt` | State | `q0_mean ± q0_std` | `F_FP` | `E_{11,end}` |
|---|---:|---:|---:|---|---|---:|---:|
| `full_2F_FLR_GVon` | 20 | 4 | 0.050 | `FP` | `0.9750 ± 0.0032` | `0.896` | `1.10e-3` |
| `full_2F_FLR_GVon` | 28 | 5 | 0.050 | `FP` | **`0.9719 ± 0.0035`** | **`0.883`** | `1.07e-3` |
| `full_2F_FLR_GVon` | 40 | 7 | 0.050 | `FP` | **`0.9713 ± 0.0039`** | **`0.881`** | `1.05e-3` |
| `full_2F_FLR_GVon` | 28 | 5 | 0.025 | `FP` | **`0.9719 ± 0.0035`** | **`0.883`** | `1.07e-3` |
| `single_fluid` | 28 | 5 | 0.050 | `ST` | `0.8864 ± 0.0174` | `0.527` | `9.09e-4` |
| `single_fluid` | 40 | 7 | 0.050 | `ST` | `0.8752 ± 0.0223` | `0.480` | `9.02e-4` |

`N_r = 28 -> 40` shifts `full_2F` `q0_mean` by only **`0.06%`** (`F_FP` by `0.25%`); halving `dt` leaves it invariant to 4 significant digits!

---

## 3. Figures & Summary Tables

![Linear two-fluid m/n=1/1 rates, beta_{p,c}(H), and profile sensitivity](figures/fig1_linear_twofluid_bpc.png)

![2D single-helicity reduced two-fluid MHD time traces at H=1500, P_m=10, beta_c=0.016](figures/fig2_helical2d_traces.png)

![2D flux-pumping phase diagram, 5-model GV ablation, and P_m scaling](figures/fig3_helical2d_phase.png)

![Convergence, ideal energy conservation, and linear P_m plateau](figures/fig4_convergence_energy.png)

### 3.1 Key 2D Scan Slice (`H = 1500, P_m = 10`, full CSV in `results/helical2d_scan.csv`)

| Model | `beta_c = 0.000` | `beta_c = 0.003` | `beta_c = 0.008` | `beta_c = 0.016` | `beta_c = 0.028` |
|---|---|---|---|---|---|
| `single_fluid` | `0.79±0.01` (`0.13`) | **`0.96±0.01` (`0.83`)** | `0.93±0.02` (`0.71`) | `0.89±0.02` (`0.53`) | `0.85±0.01` (`0.38`) |
| `ion_diamag_GVon` | `0.79±0.01` (`0.11`) | — | `0.93±0.01` (`0.73`) | `0.89±0.02` (`0.55`) | `0.86±0.01` (`0.41`) |
| `electron_2F_Yu24` | `0.78±0.02` (`0.09`) | `0.89±0.03` (`0.53`) | `0.97±0.01` (`0.87`) | `0.95±0.02` (`0.81`) | `0.90±0.01` (`0.58`) |
| `full_2F_GVoff` | `0.78±0.02` (`0.09`) | — | `0.97±0.01` (`0.86`) | `0.96±0.01` (`0.84`) | `0.92±0.01` (`0.68`) |
| `full_2F_FLR_GVon` | `0.78±0.02` (`0.09`) | `0.89±0.03` (`0.53`) | **`0.98±0.01` (`0.90`)** | **`0.97±0.00` (`0.88`)** | **`0.96±0.02` (`0.82`)** |

*(Entries show `q0_mean ± q0_std (F_FP)` over `[0.45*t_end, t_end]`, `q0_eq = 0.76`. Categorical cutoff note: at `H=3000, beta_c=0`, `e2F` and `full_2F` both have `q0=0.83±0.02, F=0.31` while crossing the `E_1 = 1e-6` label threshold differently — use `F_FP` and `q0_mean` as primary metrics.)*

---

## 4. Weakest Step & Risks
1. **Dimensionality & Hartmann gap (`2D cylindrical H <= 3000` vs `3D toroidal AUG H = 7.9e7`):** The 2D single-helicity solver omits toroidal `m/n = 2/2`, `3/2`, and interchange `m = n > 1` coupling, neoclassical bootstrap current, and realistic X-point shaping; and its curvature potential `beta_c [p, r cos alpha]` is a cylindrical proxy rather than a zero-force Shafranov equilibrium. At `P_m = 1400`, lowering `chi_perp_fac` from `0.40` to `0.02` suppresses oscillations (`ST 0.983±0.049 -> FP 1.014±0.010` with slight `q_0 > 1` overshoot; `SF` shifts `0.723±0.046 -> 0.893±0.041`), so quiet `FP` at `P_m = 1400` depends on `chi_perp_fac`.
2. **Linear AUG anchor & reduced-drive sensitivity:** The matched-asymptotic linear model assumes constant `s_1 = 0.15`, `T_i0 = T_e0 = 6.0 keV`, `L_p = 0.25 m`, and no energetic-particle `delta W_h`. Under **unreduced circular Bussac (`c_bus = 2.721`)**, `beta_{p,c}` shifts by only **`+0.008` (`1.12 -> 1.128`)**; obtaining the larger **`+0.51` (`1.12 -> 1.63`)** shift requires a reduced effective ideal drive `c_eff = 0.246` (equivalent to `beta_{p1}/beta_p(0.5) ~ 0.30` from core flattening/shaping; `c_eff in [0.15, 0.50]` spans `1.31–2.01`, quasi-interchange `1.68`, `L_p in [0.15, 0.40] m` spans `1.39–2.02`, `T_0 in [4.5, 7.5] keV` spans `1.47–1.78`). Note also `gam_rho` uses the `S^{-1/3}` semicollisional scaling rather than checking an `S^{-1/7}` Porcelli (1991) variant, though both are far below `lambda_H` at `beta_p >= 2.2`.
3. **Categorical `ST/FP/QS` labels vs continuous `F_FP`:** Discrete state boundaries (`E_1 = 1e-6`, `q_mean = 0.93`) occasionally flip near zero beta; continuous `F_FP` and `q0_mean ± q0_std` avoid threshold artifacts.
4. **Paywalled Halpern 2011 (`10.1063/1.3646305`)** returned HTTP 403 and was not inspected directly.

---

## 5. Reproduction Command

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd submission/PC-011289
python3 -u linear_twofluid_11.py && python3 -u helicity_2d_twofluid.py && python3 -u make_figures.py
```

(Runtimes on 1 core: `linear_twofluid_11.py` `<3 s`; `helicity_2d_twofluid.py` `~17 min`; `make_figures.py` `<3 s`.)
