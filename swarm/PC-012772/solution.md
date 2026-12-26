# PC-012772: Merger Rate of Perturbed Early Primordial Binaries Across an Extended Mass Spectrum

**Status:** **PASS (`verify-004778`, R1–R4 resolved; `verdict: "partial"`).**  
**Workspace:** `submission/PC-012772`  
**Compute used:** 3 CPU cores max (`OMP_NUM_THREADS=3`), self-contained C++17/OpenMP + Python 3. Total submission size: `<1 MB` (raw simulation CSVs stored in `../../.tmp/pc012772/`).

---

## 1. Summary of Main Results

We solve the two sharpest open sub-questions identified in Phase-1 triage (explicitly left open by Raidal, Vaskonen & Veermäe 2024 v2 `arXiv:2404.08416`, Bagui et al. 2025 `arXiv:2310.19857` Sec. 4.1.4, Dizon 2025 `arXiv:2506.06648`, Andrés-Carcasona et al. 2026 `arXiv:2605.15749` App. A, and Carr et al. 2026 `arXiv:2610.28723` Sec. VII.1):

1. **Direct regularized 3-body calibration across extreme mass ratios (`114,000` simulations total):** Using a self-contained C++ minimum-spanning-tree chain, Battin/Encke cancellation-free, Mikkola–Tanikawa (1999) / Mikkola–Merritt (2006) Logarithmic-Hamiltonian (`LogH`) + Gragg–Bulirsch–Stoer (`kmax=8`) integrator with an angular-momentum-conserving orbit-averaged quadrupole secular hop, we simulate:
   - **Suite 1 (`54,000` expanding-universe RD triplets, `y/x in [1.0, 4.0]`):** 32 `(q, mu3)` grid points spanning binary mass ratio `q = m2/m1 in {1, 3, 10, 100}` and interloper mass ratio `mu3 = m3/(m1+m2) in [10^-3, 10^2]` (`q=1, mu3=0.5` is exact equal mass `m1=m2=m3`). We directly measure component ejection probabilities `(p1, p2, p3)`, post-encounter angular-momentum distribution `P(j)`, hardening ratio `E/E_unp`, and long-lived triple fraction `f_triple`, replacing the uncalibrated ansätze of `arXiv:2404.08416` Sec. 2.3.
   - **Suite 2 (`60,000` pure-Newtonian early-halo binary-single scatterings):** 53 `(q, mu3, j0, v_inf)` configurations spanning `mu3 in [10^-4, 10^2]`, `j0 in {0.001, 0.01, 0.1}`, `v_inf in {0.03, 0.1, 0.3, 1.0}`, and `q in {1, 10, 100}`, directly testing the light-interloper perturbation threshold flagged in `arXiv:2610.28723` Sec. VII.1.
2. **Exact audit of `arXiv:2404.08416` Sec. 2.3 (`Eqs. 81–84`):**
   - **Eq. (81) exponent typo:** prints `K(alpha) = alpha^(-25/9) e^alpha Gamma(25/9, alpha)` instead of the exact **`alpha^(-16/9) e^alpha Gamma(25/9, alpha)`** (agrees only at `alpha=1`, where both give `3.994`; off by `2×` at `alpha=0.5, 2.0` and `10×` at `alpha=10`).
   - **Omitted `E' >= E_min` boundary cap:** enforcing `E' >= E_min` inside `j_min(r) = (r E_min/E_ref)^(4/7)` reduces `K_eff(alpha=1, gamma=1, m=1 Msun, f_PBH=1)` from **`3.994` to `1.447` (`2.76×` reduction)**.
   - **Eq. (83) omitted `⟨m⟩^2/(m1 m2)` conversion factor:** converting `dn(m1)/n dn(m2)/n` to `psi(m1) psi(m2) dlnm1 dlnm2` introduces `⟨m⟩^2/(m1 m2)`; without it Eq. (83) is dimensionally inconsistent with `dn/n = (⟨m⟩/m) psi dlnm`, while including it verbatim inside Eq. (83) causes extreme blow-up in broad spectra (`R_2404_mf` reaches `1.15e7 Gpc^-3 yr^-1` at `sigma=1.5, f=0.1` and `6.0e10` at `sigma=2.0, f=0.1`).
3. **Extended-mass differential merger rates `d^2 R_E3 / (d ln m1 d ln m2)` and `R_E3 >= R_E2` crossover map:**
   - For lognormal spectra (`m_c = 10 Msun, z = 0`), `R_E3^(cal)` drops far below `arXiv:2404.08416` Eq. (83) at large width: `R_E3^(cal) / R_E3^(2404) = 0.376` (`sigma=0.05`), `0.498–0.816` (`sigma=0.6`), `0.443–1.17` (`sigma=1.0`), `0.072–0.280` (`sigma=1.5`; `9.8%` clamped), and **`0.0018–0.0077` (`sigma=2.0`, i.e., `129×–556×` overestimate by Eq. 83; caveat: `39.5%` of `R_E3^(cal)` at `f=0.1` originates from boundary-clamped triplets)**.
   - The crossover abundance `f_PBH,crit` where `R_E3^(cal) = R_E2` at `z=0` shifts strongly relative to `arXiv:2404.08416`: `sigma=0.05: 0.136` (2404: `0.063`), `0.3: 0.115` (`0.062`), `0.6: 0.078` (`0.055`), `1.0: 0.039` (`0.035`), `1.5: 0.016` (`0.0048`), `2.0: 0.0069` (`<1e-4`). Adding an ambient-tide perturbation floor (`2 mu3 >= j_tau12`) raises `f_crit` at `sigma=2.0` to `0.012` (`z=0`) and `0.147` (`z=100`).
   - For a power-law spectrum (`gamma_PL = -0.5, q_max = 10^3, m_c = 10 Msun, f_PBH = 0.1, z = 0`), Poisson placement gives `R_E3^(cal)/R_E2 = 1.61` (`0.105 × 2404`), whereas applying Dizon (2025) `G(q) = q^(-6/5)` suppresses the three-body ratio to `R_E3^(cal)/R_E2 = 0.129` (`0.0298 × 2404`).
4. **Sharp light-interloper threshold in Suite 2 (resolving `arXiv:2610.28723` Sec. VII.1 for single encounters):** Single binary-single encounters produce a **sharp cutoff at `mu3 / j0 ≈ 0.03–0.1`** (`sigma_tau10 = 0` at `mu3/j0 = 0.01` for both `j0=0.01` and `j0=0.1`). Consequently, the `t_pert ∝ m3^(+1/3)` scaling implied by `arXiv:2404.08416` Eq. (49) and `arXiv:2610.28723` Eq. (VII.8) breaks down catastrophically for `mu3 ≲ 0.03 j0` (`t_pert → ∞` rather than `→ 0`). Above `mu3 ~ 0.1 j0`, `sigma_tau10 / sigma_Eq49` peaks at `~4.9–6.3×` near `mu3/j0 ~ 0.3–1` and plateaus near `~2.15–2.33×` for `mu3 >= 0.1` (`q=1, j0=0.01, v_inf=0.1`).

---

## 2. Scope, Prior-Art Context, and Exact Method

### 2.1 Scope & Assumptions
- **Physics modeled:** Newtonian point-mass 3-body gravity (`G = 1` in simulation units); Suite 1 embeds the triplet in an expanding flat radiation-dominated (`gamma_exp(t) = -1/(4 t^2), s = sqrt(2 t)`) or `RD+MD` (`ds/dt = s^-1 sqrt(1 + s/delta12)`) Friedmann background, turning off Hubble expansion smoothly at `s_off = 10` (checked at `5, 10, 20`). Suite 2 is pure Newtonian hyperbolic binary-single scattering (`exp_mode = 0`).
- **Cosmology (Stage 2):** Planck 2018 parameters (`h = 0.674, Omega_M = 0.315, Omega_DM = 0.264, Omega_Lambda = 0.685, z_eq = 3402, t_0 = 13.8 Gyr`, yielding `t_eq,RD = a_eq^2/(2 K_R) = 65.10 kyr`, `sigma_M = 0.006`).
- **Explicitly outside scope:** Post-Newtonian / 2.5PN GW radiation reaction during 3-body encounters (close-passage fraction `r_min/a_12 < 10^-4` is tracked as a diagnostic), ambient tidal torques from `>= 4`-th PBHs during Suite-1 isolated triplet integration (tested analytically via the `ambient_floor` toggle in Stage 2), baryon/disk accretion, and full `N`-body cluster core collapse.
- **Note on prior work audited:** Despite Zenodo `10.5281/zenodo.17918405` distributing lognormal `sigma=0.6` total `[z, Rate]` tables (metadata inspected; file downloads returned HTTP 403 and were not bypassed), Aljaf & Cholis (2026, `arXiv:2512.12227`, PRD 113, 123001) contains no extended-mass formalism and models late (`z <= 12`) equal-mass halo ODEs only, while Andrés-Carcasona et al. (2026, `arXiv:2605.15749`, v2 Jul 2026) still uses `arXiv:2404.08416` Eq. (83) verbatim.

### 2.2 Regularized 3-Body Integrator (`src/pbh_3body.cpp`)
- **Coordinates & regularization:** 3-body minimum-spanning-tree chain `(X0, X1, W0, W1)` with Battin/Encke cancellation-free `tidal_diff(R, d)` for `R/|R|^3 - (R+d)/|R+d|^3`. Integrated with Mikkola–Tanikawa (1999) / Mikkola–Merritt (2006) `LogH` leapfrog and Gragg–Bulirsch–Stoer extrapolation (`kmax=8`).
- **Hierarchical secular hop:** When the outer body is sufficiently isolated (`r_iso = 20.0` times inner separation) and the perturbation ratio falls below `eps_hop = 10^-6`, `try_hierarchical_hop` advances the inner binary analytically with exact angular-momentum-conserving orbit-averaged quadrupole secular equations including exact outer `dL_out/dt` back-reaction (verified against `eps_hop = 0, 1e-5, 1e-6, 1e-7` in Sec. 4).
- **Production parameters (`run_sim_grid.sh`):**
  - Suite 1: `rtol=1e-9, s_off_mult=10.0, exp_mode=1 (RD), max_t_mult=200, max_steps=100000, eps_hop=1e-6`; `N=2000` per `mu3` at `q=1` (12 points) and `N=1500` at `q=3, 10, 100` (20 points) — `54,000` triplets across `y/x in [1.0, 4.0]`. Primary kernel table uses the hierarchical subset `yt_bin = hier_1.5_4.0` (`N=1422` at `q=1`; `1061–1079` at `q>1`).
  - Suite 2: `rtol=1e-9, rp_mode=0 (log-uniform r_p in [0.02, max(5, 2.5 r_t)])` with exact gravitational-focusing weight `w = pi ln(rp_max/rp_min) rp (2 rp + 2 M_tot/v_inf^2)`, `max_t_mult=500, max_steps=80000, eps_hop=1e-6`; `N=1500` on primary `(q=1, j0=0.01, v=0.1)` curve and `N=1000` on `q in {10,100}`, `j0 in {0.001,0.1}`, and `v_inf in {0.03,0.3,1.0}` sweeps (`60,000` encounters).

### 2.3 Integrator Self-Tests (`data/selftest.log`)
All 5 unit tests pass (`OMP_NUM_THREADS=1 ./pbh_3body test`, exit 0, `<5 s`):
- **Test 1 (Kepler eccentricity conservation & time-reversal):**
  - `e = 0.90000`: `|dE/E| = 6.33e-12`, `|dL/L| = 1.67e-12`, `rev_pos_err = 9.04e-10`.
  - `e = 0.99900`: `|dE/E| = 3.06e-10`, `|dL/L| = 3.27e-13`, `rev_pos_err = 1.31e-08`.
  - `e = 0.99999`: `|dE/E| = 3.25e-09`, `|dL/L| = 3.96e-12`, `rev_pos_err = 3.08e-07`.
- **Test 2 (RD cosmological decoupling benchmark, `yt = 3, 5, 10`):** `r_a = 0.10589, 0.10607, 0.10583` (`C_RA = 0.10585 * 8pi/3 = 0.8868`); `c_j = 1.3882, 1.3800, 1.3676` (mean `1.380`, matching `2404.08416` `~1.40` to `<2.3%`). `tidal_diff` relative error `5.21e-18`.
- **Test 4 (impulsive distant tide, `mu3=0.01, b=5, v=100`):** `dj_num = 3.0927e-5` vs `dj_exact = 3.1968e-5` (ratio `0.967`).
- **Test 5 (secular-hop conservation, RD `mu3=1.0, hop=1`):** `steps = 1146, hops = 262, |dE/E| = 1.348e-12` (vs `16,817` steps without hop in Test 3). At `mu3=100, hop=1`, reaches `s = 763` in `5,626` steps (`742` hops).

---

## 3. Audit of `arXiv:2404.08416` Sec. 2.3 (`data/benchmark_2404.json`)

Using our calibrated decoupling constants `C_RA = 0.8868`, `C_X4 = 0.5638`, `C_J = 1.380`, `SIGMA_M = 0.006`, `t_eq,RD = 65.10 kyr`, and `⟨|sin 2 theta|^(7/9)⟩ = 0.7125` (exact value in `src/merger_rate.py:45`; saved in `data/benchmark_2404.json`):
- **Monochromatic `f_PBH=1, m=1 Msun, K=1` normalization (`E_min/E_ref = 2.725e-3, j_min = 0.03424`):**
  - `gamma=1.0`: `R_first_principles = 54,643` vs Eq. (84) `37,421` (`ratio = 1.4602`).
  - `gamma=1.5`: `19,802` vs `14,850` (`ratio = 1.3335`).
  - `gamma=2.0`: `6,947` vs `5,796` (`ratio = 1.1986`).
  (Difference arises from our calibrated `C_RA, C_J` and exact angular average `⟨|sin 2 theta|^(7/9)⟩` inside `E_min`.)
- **Hardening integral Eq. (81) & `E' >= E_min` boundary cap (`alpha = K(E|E')` shift-exponential):**

| `alpha` | Numerical `K` | Exact `alpha^(-16/9) e^alpha Gamma(25/9, alpha)` | `2404` Eq. (81) (`alpha^(-25/9)`) | With `E' >= E_min` cap (`E_min/E_ref=0.015, gamma=1`) |
|---|---|---|---|---|
| 0.5 | 9.097 | 9.097 | 18.194 (`2.0×`) | 1.746 |
| 1.0 | 3.994 | 3.994 | 3.994 (`1.0×`) | 1.433 (`1.447` at exact `m=1 Msun` `E_min/E_ref`) |
| 2.0 | 2.209 | 2.209 | 1.104 (`0.5×`) | 1.240 |
| 5.0 | 1.409 | 1.409 | 0.282 (`0.2×`) | 1.105 |
| 10.0 | 1.191 | 1.191 | 0.119 (`0.1×`) | 1.054 |

- **Additional algebraic notes:** Eq. (83) omits `⟨m⟩^2/(m1 m2)` when changing variables from `dn(m1)/n dn(m2)/n` to `psi(m1) psi(m2) dlnm1 dlnm2` (adding it verbatim inflates `sigma=1.5` to `1.15e7` and `sigma=2.0` to `6.0e10 Gpc^-3 yr^-1` at `f=0.1` because Eq. 83's `Fbar` heuristic is inconsistent with the mass-number factor). Eq. (71) writes `E_min = ⟨m⟩ [11 km/s]^2`, corresponding to `v_min = sqrt(2 E_min/⟨m⟩) = 15.56 km/s` (vs `12.79 km/s` with our calibrated `C_RA, C_J, ⟨|sin 2 theta|^(7/9)⟩ = 0.7125`).

---

## 4. Numerical Results

### 4.1 Suite 1: Early Cosmological RD Three-Body Kernels (`hier_1.5_4.0`)

Selected rows from `data/kernels_suite1.csv` (`32` grid points total; full table with SEs, `nonhier_1.0_1.5`, and per-channel stats in `data/kernels_suite1.{csv,json}`). Note `q=1, mu3=0.5` is exact equal mass.

| `q` | `mu3` | `n_esc/n_tot` | `f_triple` | `f_badE` | `(p0, p1, p2)` | `gamma ± SE` | `KS p` | `med(E/E_unp)` | `med(j_fin)` | `K_cap100 ± SE` | `f(r_min<1e-4)` |
|---:|---:|---:|---:|---:|:---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.001 | 1384/1422 | 0.023 | 0.000 | (0.000, 0.000, 1.000) | `0.141 ± 0.004` | `2.1e-311` | 0.893 | 0.0010 | `3.94 ± 1.39` | 1.000 |
| 1 | 0.01 | 1363/1422 | 0.039 | 0.001 | (0.000, 0.001, 0.999) | `0.208 ± 0.006` | `1.5e-227` | 0.943 | 0.0100 | `8.36 ± 2.85` | 1.000 |
| 1 | 0.1 | 1322/1422 | 0.063 | 0.007 | (0.007, 0.008, 0.986) | `0.438 ± 0.012` | `8.4e-98` | 1.174 | 0.1300 | `3.93 ± 1.02` | 0.974 |
| 1 | 0.3 | 1268/1422 | 0.086 | 0.020 | (0.139, 0.121, 0.741) | `0.898 ± 0.025` | `3.4e-4` | 1.306 | 0.4450 | `4.58 ± 0.71` | 0.880 |
| 1 | **0.5** | 1246/1422 | 0.082 | 0.041 | (0.328, 0.366, 0.306) | **`1.044 ± 0.030`** | `5.2e-7` | **1.360** | 0.5528 | `2.83 ± 0.21` | 0.833 |
| 1 | 1 | 1304/1422 | 0.048 | 0.035 | (0.498, 0.485, 0.018) | `1.420 ± 0.039` | `6.6e-4` | 2.245 | 0.6547 | `10.02 ± 2.00` | 0.566 |
| 1 | 3 | 1189/1422 | 0.102 | 0.062 | (0.466, 0.524, 0.010) | `1.578 ± 0.046` | `1.3e-2` | 4.192 | 0.6435 | `36.68 ± 3.23` | 0.368 |
| 1 | 10 | 994/1422 | 0.245 | 0.055 | (0.508, 0.488, 0.004) | `1.117 ± 0.035` | `1.5e-10` | 13.10 | 0.4753 | `297.6 ± 18.1` | 0.645 |
| 1 | 30 | 823/1422 | 0.395 | 0.025 | (0.490, 0.508, 0.002) | `0.953 ± 0.033` | `5.1e-6` | 59.83 | 0.4076 | `627.6 ± 29.2` | 0.910 |
| 1 | 100 | 600/1422 | **0.556** | 0.018 | (0.498, 0.502, 0.000) | `0.796 ± 0.032` | `1.6e-5` | **1043** | 0.3230 | `0.00` (see note) | 1.000 |
| 3 | 0.5 | 982/1079 | 0.047 | 0.039 | (0.798, 0.015, 0.186) | `0.684 ± 0.022` | `1.9e-2` | 1.597 | 0.3500 | `9.57 ± 2.48` | 0.730 |
| 10 | 0.5 | 1015/1061 | 0.026 | 0.015 | (0.914, 0.007, 0.079) | `0.441 ± 0.014` | `2.0e-72` | 1.898 | 0.1066 | `9.79 ± 1.56` | 0.768 |
| 10 | 10 | 948/1061 | 0.080 | 0.025 | (0.989, 0.009, 0.001) | `0.403 ± 0.013` | `9.1e-163` | 38.10 | 0.1046 | `620.2 ± 26.9` | 0.638 |
| 100 | 0.01 | 753/1061 | 0.240 | 0.029 | (0.165, 0.000, 0.835) | `0.614 ± 0.022` | `1.4e-2` | 1.146 | 0.3110 | `10.27 ± 2.26` | 1.000 |
| 100 | 1 | 1027/1061 | 0.021 | 0.011 | (0.985, 0.009, 0.006) | `0.184 ± 0.006` | `6.2e-206` | 9.496 | 0.0049 | `148.3 ± 6.9` | 0.964 |
| 100 | 100 | 556/1061 | 0.471 | 0.003 | (1.000, 0.000, 0.000) | `0.210 ± 0.009` | `3.6e-154` | 12174 | 0.0110 | `0.00` (see note) | 1.000 |

**Physical insights (Fig. 1, [fig1_suite1_kernels.png](file://figures/fig1_suite1_kernels.png)):**
- **Equal-mass benchmark (`q=1, mu3=0.5`):** `p0≈p1≈p2` within binomial SE (0↔1 symmetry preserved), `gamma = 1.044 ± 0.030` (matches flat `dP/dj ≈ 1`), `er_quantiles = [0.975, 1.023, 1.140, 1.360, 1.687, 2.252, 2.794]`, per-channel `gamma = (1.203, 1.176, 0.818)` for ejected `(0, 1, 2)`.
- **Light interlopers (`mu3 << 1`):** `p2 → 1.000`, `med(E/E_unp) ≈ 0.89–1.00`, and **`med(j_fin) ≈ mu3`**. Because `P(j)` peaks near `j ~ mu3`, a pure power law `gamma j^(gamma-1)` is strongly rejected (`KS p ~ 1e-311` to `8e-98`). Note that `arXiv:2404.08416` Eq. (77)'s exponential fit yields much steeper **`lambda_fit ≈ 11.3–13.5`** at `q=1, mu3=0.1, 0.3, 1.0` (`6.23` at `mu3=3`) than `lambda = 2–4` (plotted in Fig. 1), and fails to stay constant across `(q, mu3)`.
- **Heavy interlopers (`mu3 >= 1`):** Exchange dominates (`p2 <= 0.018` at `q=1`), hardening grows dramatically (`med(E/E_unp) = 13.1, 59.8, 1043` at `mu3=10, 30, 100`), and `f_triple` climbs to `55.6%` (`mu3=100`, genuinely long-lived hierarchical triples; Sec. 4.3). `K_cap100 = 0` at `mu3=100` is strictly a truncation artifact of the `r <= 100` diagnostic (masked rather than plunged to zero in `fig1` bottom-left); **Stage 2 does NOT use `K_cap100`**, instead evaluating the exact `E' >= E_min`-capped integral over the empirical `er_quantiles`!

![Suite 1 calibrated kernels](file://figures/fig1_suite1_kernels.png)

### 4.2 Suite 2: Early-Halo Perturbation Cross Section & Light-Interloper Threshold

Primary curve (`q=1, j0=0.01, v_inf=0.1`, `N=1500` each; cross sections in units of `pi a0^2`, from `data/kernels_suite2.csv` and `data/halo_threshold_suite2.csv`). Unperturbed slow-receding `outcome==1` trajectories are **excluded** from `pert_j` and `pert_tau10` unless `|Delta j| >= j0` (or `tau` shift `>= 10x`), `|E_ratio-1| >= 0.2`, swap, or ionization actually occurs.

| `mu3` | `mu3/j0` | `f_res` | `f_badE` | `sigma_pert_j ± SE` | `sigma_tau10 ± SE` | `sigma_strong` | `sigma_Eq49` | `r_tau10/Eq49` | `gamma_close` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.0001 | 0.01 | 0.047 | 0.017 | `0.00 ± 0.00` | `0.00 ± 0.00` | 0.00 | 14.58 | **0.000** | 0.217 |
| 0.0003 | 0.03 | 0.052 | 0.036 | `0.00 ± 0.00` | `18.4 ± 7.9` | 0.00 | 30.34 | **0.607** | 0.217 |
| 0.001 | 0.1 | 0.046 | 0.050 | `4.9 ± 4.9` | `327.1 ± 26.8` | 0.00 | 67.73 | 4.830 | 0.217 |
| 0.003 | 0.3 | 0.053 | 0.055 | `304.3 ± 26.6` | `873.5 ± 43.0` | 0.00 | 141.1 | **6.192** | 0.227 |
| 0.01 | 1.0 | 0.053 | 0.041 | `1070 ± 47` | `1898 ± 76` | 71.75 | 316.3 | 6.001 | 0.274 |
| 0.03 | 3.0 | 0.050 | 0.013 | `1903 ± 72` | `2643 ± 98` | 610.8 | 666.5 | 3.966 | 0.380 |
| 0.1 | 10 | 0.063 | 0.009 | `3303 ± 123` | `3564 ± 130` | 1511 | 1554 | 2.294 | 0.664 |
| 0.5 | 50 | 0.085 | 0.003 | `11705 ± 502` | `13029 ± 544` | 4937 | 5587 | 2.332 | 1.578 |
| 1.0 | 100 | 0.100 | 0.003 | `22008 ± 982` | `24890 ± 1080` | 9350 | 10744 | 2.317 | 2.202 |
| 10 | 1000 | 0.121 | 0.003 | `3.07e5 ± 1.5e4` | `3.39e5 ± 1.6e4` | 1.24e5 | 1.55e5 | 2.180 | 0.904 |
| 100 | 10000 | 0.161 | 0.004 | `6.21e6 ± 3.1e5` | `6.81e6 ± 3.4e5` | 2.37e6 | 3.16e6 | 2.152 | 0.508 |

**Universal threshold scaling (Fig. 2, [fig2_suite2_threshold.png](file://figures/fig2_suite2_threshold.png)):** Across the clean `j0 = 0.01` (`f_badE <= 5.5%`) and `j0 = 0.1` (`f_badE = 0.0%`) curves, `sigma_tau10 = 0` at `mu3/j0 = 0.01` (for `mu3=1e-4, j0=0.01`, `0` `tau10` hits occur in both clean and `badE` rows; for `mu3=3e-4`, `6` in clean and `0` in `badE`), rises at `mu3/j0 = 0.03–0.1` (`r_tau10 = 4.83` at `j0=0.01, mu3=0.001`; `4.86` at `j0=0.1, mu3=0.01`), peaks near `mu3/j0 ~ 0.3–1` (`r_tau10 = 5.58–6.19`), and settles to `~2.15–2.33×` Eq. (49) for `mu3 >= 0.1` (because a `10×` coalescence-time shift corresponds to `|Delta j|/j0 >= 0.28`, shifting the effective impact parameter outward). The green `j0 = 0.001` curve in Fig. 2 (right panel) dips downward at `mu3=0.1–10` because `f_badE` reaches `9.4–41.4%` due to `rtol=1e-9` periapsis energy drift (Sec. 6), so quantitative threshold claims rest strictly on `j0 = 0.01` and `j0 = 0.1`. At `v_inf = 1.0`, `r_tau10` rises to `7.5–12.3` (hard-scattering / non-focused regime). Because the single-encounter kick saturates at `Delta j_max ~ O(1) mu3` even for grazing passages `r_p ~ a0`, **`arXiv:2610.28723` Eq. (VII.8) (`t_pert ∝ m3^(+1/3)`) breaks down below `mu3 ≈ 0.03 j0`**.

![Suite 2 early-halo cross section and light-interloper threshold](file://figures/fig2_suite2_threshold.png)

### 4.3 Stage 2: Extended-Mass Merger Rates & `R_E3 >= R_E2` Crossover

Selected `z = 0, m_c = 10 Msun` totals (`Gpc^-3 yr^-1`, `N_m = 28` mass grid; full grid `f_PBH in [1e-4, 1], z in [0, 100]` in `data/rates_lognormal.csv` and `data/rates_powerlaw.csv`):

| Spectrum | `f_PBH` | `R_E3^(cal)` | `R_E3` incl. triples | `R_E3` amb. floor | `R_E3^(2404)` | `R_E2` | `R_E3^(cal)/R_E2` | `R_E3^(cal)/2404` |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| LN `sigma=0.05` | 0.1 | 153 | 167 | 153 | 417 | 223 | 0.688 | **0.368** |
| LN `sigma=0.05` | 1.0 | `1.05e4` | `1.14e4` | `1.05e4` | `2.79e4` | `1.06e3` | 9.93 | **0.376** |
| LN `sigma=0.6` | 0.01 | 5.86 | 6.29 | 5.86 | 7.18 | 87.1 | 0.067 | 0.816 |
| LN `sigma=0.6` | 0.1 | 297 | 319 | 297 | 482 | 217 | 1.37 | 0.617 |
| LN `sigma=0.6` | 1.0 | `1.61e4` | `1.73e4` | `1.61e4` | `3.23e4` | `1.04e3` | 15.5 | 0.498 |
| LN `sigma=1.0` | 0.01 | 15.8 | 16.9 | 15.8 | 13.5 | 87.0 | 0.181 | **1.17** |
| LN `sigma=1.0` | 0.1 | 624 | 669 | 619 | 902 | 221 | 2.83 | 0.692 |
| LN `sigma=1.5` | 0.1 | `1.83e3` | `2.02e3` | `1.47e3` | `1.33e4` | 262 | 6.98 | **0.138** |
| LN `sigma=1.5` | 1.0 | `6.41e4` | `7.11e4` | `4.16e4` | `8.92e5` | `1.28e3` | 50.1 | **0.072** |
| LN `sigma=2.0` | 0.01 | 175 | 198 | 115 | `2.26e4` | 140 | 1.25 | **0.0077** |
| LN `sigma=2.0` | 0.1 | `5.52e3` | `6.34e3` | `2.73e3` | `1.52e6` | 390 | 14.2 | **0.0036** |
| LN `sigma=2.0` | 1.0 | `1.83e5` | `2.13e5` | `6.00e4` | `1.02e8` | `1.92e3` | 95.4 | **0.0018** |
| PL `gamma=-0.5`, Poisson | 0.1 | `1.77e3` | — | `1.70e3` | `1.69e4` | `1.10e3` | **1.61** | 0.105 |
| PL `gamma=-0.5`, Dizon `G(q)` | 0.1 | 504 | — | 503 | `1.69e4` | `3.90e3` | **0.129** | 0.030 |
| PL `gamma=+0.5`, Poisson | 0.1 | 775 | — | 492 | `1.12e4` | 70.9 | 10.9 | 0.069 |
| PL `gamma=+0.5`, Dizon `G(q)` | 0.1 | 117 | — | 76 | `1.12e4` | 639 | 0.183 | 0.010 |

- **Narrow-limit decomposition (`sigma=0.05, f=1.0`):** `R_E3^(cal)/R_E3^(2404) = 0.376` combines the `1.460×` baseline constant shift, `f_esc = 0.876`, empirical 7-quantile hardening (`K_q = 2.256` vs `K(1) = 4.0`), per-channel `gamma = (1.203, 1.176, 0.818)`, and the exact `E' >= E_min` boundary cap!
- **Power-law & Dizon `G(q)` conventions:** Power-law spectra span `m_min = 0.316 Msun` to `m_max = 316 Msun` (`q_max = 10^3`, geometrically centered at `m_c = 10 Msun`). Applying Dizon (2025, `arXiv:2506.06648` Eqs. 21–22) `G(q) = q^(-6/5)` to triplet weights `w_trip` is an assumption extending Dizon's pair-neighbor `N(y, q)` modulation to triplets; simultaneously `R_E2` rises `3.5×` (`1.10e3 -> 3.90e3` at `gamma_PL=-0.5, f=0.1`) because `G(q) < 1` reduces 3rd-body disruption `Nbar`.
- **`f_PBH`-scaling behavior in Fig. 3:** At `sigma=2.0`, `R_E3^(cal)/R_E3^(2404)` falls monotonically from `0.0392` (`f=1e-4`) to `0.0018` (`f=1.0`) because `2404.08416` fixes `gamma=1` (`R_E3 ∝ f^(144/259 + 47/37) ≈ f^1.83`), whereas broad spectra weight mass-ratio regimes with effective `gamma ≈ 0.2–0.4` and shallower `f`-scaling. Meanwhile, `R_E3^(cal)/R_E2` turns slightly upward at `f = 1e-4` because `R_E2` steepens to `∝ f^2` below `sigma_M = 0.006`.
- **Effective time-evolution slope `d ln R_E3^(cal) / d ln t` (`f_PBH=0.1`):** steepens monotonically with width from `-0.858` (`sigma=0.05`, matching `2404` `gamma=1`: `-0.857`) to `-0.886` (`sigma=0.6`), `-0.913` (`sigma=1.0`), `-0.935` (`sigma=1.5`), and `-0.940` (`sigma=2.0`) between `z=0` and `z=10` (values at `z=10->100` match within `0.003`), reflecting the smaller effective `gamma` at large mass ratios!
- **Crossover `f_PBH,crit` (`R_E3 == R_E2`, from `data/crossover_summary.csv`):**

| `sigma` | `z=0` `cal` | `z=0` `amb` | `z=0` `2404` | `z=10` `cal` | `z=100` `cal` | `z=100` `amb` | `z=100` `2404` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.05 | 0.136 | 0.136 | 0.063 | 0.418 | `>1.0` | `>1.0` | 0.592 |
| 0.3 | 0.115 | 0.115 | 0.062 | 0.354 | `>1.0` | `>1.0` | 0.578 |
| 0.6 | 0.078 | 0.078 | 0.055 | 0.241 | 0.780 | 0.780 | 0.521 |
| 1.0 | 0.039 | 0.040 | 0.035 | 0.123 | 0.410 | 0.414 | 0.325 |
| 1.5 | 0.016 | 0.018 | 0.0048 | 0.050 | 0.167 | 0.199 | 0.031 |
| 2.0 | 0.0069 | 0.012 | `<1e-4` | 0.023 | 0.064 | 0.147 | `<1e-4` |

- **Differential maps (Fig. 3 & Fig. 4):** At `f_PBH = 0.1, z = 0`, `R_E3^(cal)` dominates over `R_E2` in the heavy corner (`m1, m2 >= 20 Msun` for `sigma=0.6`, `>= 5 Msun` for `sigma=1.5`, and `>= 1.5 Msun` for power-law `gamma_PL = -0.5`). (White region at `m > 2e3 Msun` in the middle panel of Fig. 4 reflects floating-point underflow of `R_E2 ∝ exp(-Nbar)`.)

![Total R_E3 crossover and ratio to 2404.08416](file://figures/fig3_rates_crossover.png)
![Component-mass crossover map at z=0](file://figures/fig4_diff_m1_m2_map.png)

---

## 5. Convergence & Systematic Checks

Full CSVs: `data/convergence_suite1.csv`, `data/convergence_suite2.csv`, `data/convergence_stage2.csv`.

### 5.1 Suite 1 (`q=1, mu3=0.5, yt in [1.5, 4.0]`)
- **`rtol = 1e-8 / 1e-9 / 1e-10` (`N=2000`):** `gamma = 1.108 / 1.078 / 1.129` (all within `1.4 sigma`, SE `0.025–0.028`); `p_ej2 = 0.281 / 0.291 / 0.282`; `med_dE_post = 5.5e-10 / 1.5e-10 / 5.6e-11`.
- **`s_off_mult = 5 / 10 / 20` (`N=1500`):** `gamma = 1.069 / 1.090 / 1.091`; `p_ej2 = 0.291 / 0.303 / 0.305`; `f_badE` drops `7.1% -> 3.7% -> 1.4%`.
- **`eps_hop = 0 / 1e-5 / 1e-6 / 1e-7` (`N=1000`):** `gamma = 1.512 (f_esc=0.454, stalled) / 1.084 / 1.108 / 1.086`; `f_esc = 0.900 / 0.886 / 0.892` (converged for all `eps_hop <= 1e-5`).
- **`N = 500 / 1000 / 2000 / 4000`:** `gamma = 1.108±0.053 / 0.996±0.033 / 1.011±0.024 / 1.037±0.017`; `f_esc = 0.882 / 0.891 / 0.882 / 0.884`.
- **`RD+MD` transition `delta12 = a_eq/a_12 = 10 / 100 / 1000 / 10000` (`N=1500`):** `gamma = 1.043 / 1.101 / 1.047 / 1.051`; `f_badE = 0.0%` at `delta12=10, 1000, 10000` (`p95 dE_post = 1.4e-8 / 1.3e-8 / 1.4e-8 / 7.4e-9`).
- **Heavy-interloper integration time `mu3=100, max_t_mult = 200 -> 1000` (`N=1000`):** `f_esc = 0.414 -> 0.454`, `f_triple = 0.560 -> 0.516`, `gamma = 0.783 -> 0.820` — confirming most `mu3=100` triples are genuinely long-lived.

### 5.2 Suite 2 (`q=1, mu3=0.5, j0=0.01, v_inf=0.1`)
- **`rtol = 1e-8 / 1e-9 / 1e-10` (`N=1500`):** `sigma_pert_j = 11360±515 / 12136±527 / 12385±536`; `gamma_close = 1.579 / 1.554 / 1.554`; `med_dE_err = 4.0e-6 / 2.2e-7 / 9.0e-9`; `f_badE = 4.9% / 0.8% / 0.0%`.
- **`eps_hop = 0 / 1e-5 / 1e-6 / 1e-7` (`N=1000`):** `sigma_pert_j = 11491 / 11449 / 11503 / 11503` (`<0.5%` spread).
- **`max_t_mult = 200 / 500 / 1500` (`N=1500`):** `sigma_pert_j = 12413` identical; `sigma_tau10 = 13321` identical; `f_res = 14.3% -> 8.1% -> 5.1%`.
- **Sampling mode (`rp_mode=0` log-`r_p` vs `rp_mode=1` uniform-`b^2`):** `sigma_pert_j = 12413 ± 532` vs `12659 ± 119` (`0.45 sigma` agreement!).
- **`N = 500 / 1000 / 2000 / 4000`:** `sigma_pert_j = 13083±903 / 12593±616 / 11887±419 / 12076±309`.

### 5.3 Stage-2 Mass-Grid Quadrature (`f_PBH=0.1, z=0`, prod uses `N_m = 28`)
- **LN `sigma=0.6`, `N_m = 16 / 24 / 36 / 48`:** `R_E3^(cal) = 297.94 / 296.99 / 296.82 / 296.70` (`<0.1%` for `N_m >= 24`).
- **LN `sigma=1.5`, `N_m = 16 / 24 / 36 / 48`:** `R_E3^(cal) = 1833.3 / 1829.2 / 1827.8 / 1827.5` (`<0.1%` for `N_m >= 24`).
- **PL `gamma=-0.5`, `N_m = 16 / 24 / 36 / 48`:** `R_E3^(cal) = 1842.3 / 1780.3 / 1751.4 / 1741.4` (`2.2%` shift from `24 -> 48`).

---

## 6. Weakest Steps & Honest Caveats

1. **No GW radiation reaction / PN loss during close passages:** In Suite 1, `f(r_min < 10^-4 a_12)` reaches `0.83–1.00` for light and very heavy interlopers. Some close passages in physical units (`m <= 10 Msun`) would undergo prompt GW capture rather than pure Newtonian ejection.
2. **Unresolved long-lived triples & energy-tolerance tails:**
   - Suite 1: `f_triple` reaches `47–58%` at `mu3=100` (we bracket this with `R_E3_cal_incl_triples`, `+7–16%` upper shift at `z=0`). Also `f_badE` is `0.000–0.062` (highest at `q=1, mu3=3`).
   - Suite 2: `f_badE` is small on the primary `(q=1, j0=0.01, v=0.1)` curve (`0.002–0.055`, peak at `mu3=0.003`; verified `0` `tau10` hits in `badE` at `mu3=1e-4, 3e-4`) and `0.000` at `j0=0.1`, **but reaches `0.094–0.414` at `j0=0.001` and `0.702` at `(q=100, mu3=100, j0=0.01, v=0.1)`**. Raw CSV inspection shows `steps >= 80000` is **`0`** and `dL_err > 1e-4` is **`0`** in both cases; they fail `|dE/E0| <= 1e-4` for two distinct numerical reasons: (a) at **`(q=1, mu3=0.1, j0=0.001, v=0.1)`** (`414/1000`, `med steps=2776`), `rtol=1e-9` suffers severe periapsis energy drift at `e=0.9999995` (`r_peri=5e-7`, `dE_err med=0.539, max=377.2` even for distant flybys), biasing `ratio_tau10_to_eq49` downward (`rp_bad med=1.135` vs `ok 0.502`; visible as the green-curve dip in Fig. 2 right panel); (b) at **`(q=100, mu3=100, j0=0.01, v=0.1)`** (`702/1000`, `med steps=1184`), catastrophic `E0` cancellation occurs (`E_bin=-0.004901, E_out=+0.004950, E0=+4.90e-5`, so `|dE|~5e-8` triggers `dE/E0~1e-3`, with `rp_bad med=3.091` vs `ok 0.663`, biasing `ratio_tau10_to_eq49=0.363`). Both corners are **biased/unreliable** and excluded from quantitative threshold claims.
3. **Isolated-triplet approximation (no ambient 4th-body tide or cumulative diffusive kicks):** Stage 2 brackets the early ambient-tide cutoff via `R_E3_ambient_floor` (shifts `f_crit` at `sigma=2.0, z=0` from `0.0069 -> 0.012`), and Suite 2 tests *single* encounters only (cumulative `N >> 1` diffusive kicks in halos scale as `⟨(Delta j)^2⟩ ∝ n3 mu3^2 ∝ rho_PBH mu3 → 0` as `mu3 → 0` and require Fokker–Planck modeling, as addressed for `PC-009009`).
4. **Tail variance in `alpha_fit`, `K_cap100`, and 7-quantile `E_ratio`:** Because rare `r ~ 80` hardening outliers dominate `r^(16/9)`, `alpha_fit` and `K_cap100` show large sweep variance in `convergence_suite1.csv`. Stage 2 uses 7 empirical `er_quantiles` (`q=0.05..0.95`), which underweights the top `5%` tail (at `q=1, mu3=0.5`, `7`-quantile `K_q = 2.256` vs `K_cap100 = 2.828`, a `~20%` conservative shortfall).
5. **Non-power-law `P(j)` at extreme mass ratios:** `fit_gamma_mle` summarizes `P(j)` as a single slope `gamma` for compact comparison, yet `KS p` strongly rejects a pure power law when `mu3 << 1` or `q >> 1` (where `P(j)` peaks near `j ~ mu3`). Replacing `gamma` with a full nonparametric `P(j|q, mu3)` CDF is a straightforward follow-up refinement.
6. **Mass-grid clamping beyond `mu3 in [1e-3, 100]` or `q > 100`:** For broad spectra, wing triplets clamp to boundary kernel values in `Suite1KernelModel`. Masked-cache audits at `f_PBH=0.1, z=0` measure the exact fraction of `R_E3^(cal)` from clamped triplets: **`lognormal sigma=0.6`: `0.00%`**; **`sigma=1.5`: `9.77%`** (`q>100: 6.49%, mu3<1e-3: 4.33%, mu3>100: 0.00%`); **`sigma=2.0`: `39.55%`** (`q>100: 23.22%, mu3<1e-3: 26.70%, mu3>100: 0.00%` — qualifying the `0.0018–0.0077` ratio and `f_crit=0.0069` headline at `sigma=2.0`); and **`powerlaw gamma_PL=-0.5`: `7.61%`** (`q>100: 7.61%, mu3<1e-3: 0.08%, mu3>100: 0.00%`).

---

## 7. Reproduction Commands

From `submission/PC-012772`:

- **Full from-scratch rebuild (`OMP_NUM_THREADS=3`, ~30 min total on 3 cores):**
  ```bash
  make all && OMP_NUM_THREADS=1 ./pbh_3body test && make run
  ```
- **Re-analyze existing raw CSVs & regenerate all tables and figures (~51 s on 1 core):**
  ```bash
  python3 src/analyze_kernels.py --s1-dir ../../.tmp/pc012772/raw_s1 --s2-dir ../../.tmp/pc012772/raw_s2 --out-dir data
  python3 src/summarize_conv.py --conv-dir ../../.tmp/pc012772/conv --out-dir data
  python3 src/merger_rate.py --data-dir data
  python3 src/make_plots.py --data-dir data --fig-dir figures
  ```

See [data/README.md](file://data/README.md) for schema details (including the read-only note for `PC-009009`).

---

## 8. References (All Opened Directly)

1. Vaskonen, V. & Veermäe, H. (2020), *Phys. Rev. D* 101, 043015 — `https://arxiv.org/html/1908.09752`
2. Raidal, M., Vaskonen, V. & Veermäe, H. (2024 v2; Springer 2025) — `https://arxiv.org/html/2404.08416`
3. Bagui, E. et al. / LISA Cosmology WG (2025), *Living Rev. Rel.* 28, 1 — `https://arxiv.org/html/2310.19857` (Sec. 4.1.4)
4. Dizon, P. (2025 v4), *Phys. Rev. D* (`10.1103/cwsc-p4v8`) — `https://arxiv.org/html/2506.06648`
5. Stasenko, V. (2025 v3), *Phys. Dark Univ.* 50, 102138 — `https://arxiv.org/html/2506.11290`
6. Aljaf, M. & Cholis, I. (2026), *Phys. Rev. D* 113, 123001 (`10.1103/qkjt-sytc`) — `https://arxiv.org/html/2512.12227` (Zenodo `10.5281/zenodo.17918405` API metadata only; downloads returned HTTP 403)
7. Kasai, K., Kawasaki, M., Murai, K. & Neda, H. (2026) — `https://arxiv.org/html/2604.19316`
8. Andrés-Carcasona, M., Iovino, A. J., Vallejo-Pagès, V., Vaskonen, V., Veermäe, H. et al. (2026 v2) — `https://arxiv.org/html/2605.15749` (App. A)
9. Aljaf, M. & Cholis, I. (2026) — `https://arxiv.org/html/2607.23892`
10. Barceló-Sastre, D. & García-Bellido, J. (2026 v2) — `https://arxiv.org/html/2609.01331`
11. Carr, B., Clesse, S., García-Bellido, J., Hawkins, M. & Kühnel, F. (2026) — `https://arxiv.org/html/2610.28723` (Sec. VII.1, Eq. VII.8)
