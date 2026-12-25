# PC-012748 — Defect Survival Between Intense Neutron Pulses in Fusion Structural Materials (Fe–9Cr)

**Status / Recommended Verdict:** **`partial`**
**Date:** 2026-12-25
**Primary artifacts:** [cd_sim.cpp](file://cd_sim.cpp), [scd_verify.cpp](file://scd_verify.cpp), [verify_ref.py](file://verify_ref.py), [analyze_results.py](file://analyze_results.py), and saved outputs in [data/](file://data/).

---

## 1. Executive Summary

We formulate, independently verify, and run a multi-species, explicitly conserving Fe–9Cr cluster dynamics (CD) model (`I_n`, `V_m`, `He_p`, `He_p V_m`, lumped tails, and exact defect/He counters) plus a companion Gillespie stochastic cluster dynamics (SCD) checker to evaluate defect survival, interstitial-loop evolution, `He–V` embryo nucleation, and swelling under pulsed vs. continuous 14 MeV fusion-like irradiation.

**Core results (all verbatim from saved files):**
1. **Four quantitative audits of He et al. (2024) (*J. Nucl. Mater.* 601, 155325):**
   - Total DT yield `4.69e19` (`132 MJ / 17.6 MeV = 4.6811e19`) is per shot, not per cm² (unmoderated fluence at `R = 2.5 m` is `5.9602e13 n cm⁻²/shot`, vs. Table 1's `0.85e13 n cm⁻²` over 1 s at 1 Hz).
   - A `10⁶×` PKA-rate confusion equates time-averaged `2.3032e13 PKA cm⁻³ s⁻¹` (`K_avg = 4.2e-8 dpa s⁻¹`) with instantaneous `K_inst = 0.042 dpa s⁻¹` (`2.3032e19 PKA cm⁻³ s⁻¹`). For `V_c = 5000 a_0³ = 1.2194e-19 cm³` (`a_0 = 0.29 nm`) and `Δt_c = 100 ns`, `Λ_ov = 2.8087e-7` at `τ_p = 1 μs`, so true cascade overlap requires **`K_ov = 1.4954e5 dpa s⁻¹`** (NRT, `N_d = 155`) or **`4.4379e4 dpa s⁻¹`** (arc-dpa, `N_d = 46`), or `2.9907e4 dpa s⁻¹` (`5 V_c`).
   - Simulation volume unit typo: Table 2 writes `Ω = 10⁻⁸ cm³`, whereas Appendix B / Fig. B.13 use `10⁻⁸ m³`.
   - Appendix D Eqs. (D.3)–(D.4) omit the geometric exponent `p` and predict an optimal frequency `f* = 1/R_i` **only at fixed pulse count `P`** (where total dose `PK/f ∝ 1/f` shrinks). At fixed irradiation time/dose, the linear geometric sum is strictly monotonic in `f`.
2. **Pulsed `He–V` burst nucleation flips the sign of pulsed swelling relative to He-free Fe–9Cr:**
   - At `573 K, 200 s, 8.4e-6 dpa, 1 Hz, τ_p = 1 μs`, the He-free control gives `swelling p/c = 5.766e-10` (massive pulsed suppression via recombination), whereas **every He-containing model across 13 physics ablations** gives `N_HV p/c = 96.56×–749.2×` and `swelling p/c = 2.673×–411.1×` (`baseline`: `405.6×` / `7.51×`; at `1000 s`: `415.6×` / `26.12×` DFT `2.30 eV`, and `4.014e4×` / `1.492×` Xolotl `0.873 eV`).
   - In the intermediate regime (`573 K`, DFT `2.30 eV`, `200 s`), `N_HV p/c` obeys an exact **`1/f`** law (`f = 0.1, 0.5, 1, 2, 5 Hz` → `3940, 809, 406, 203, 81.3`, product `f × p/c ≈ 394–407`). When `He₁V₁` dissociates between pulses (`773 K`, Xolotl `0.873 eV`), it obeys an exact **`1/f²`** law (`f = 0.1, 0.5, 1, 2 Hz` → `2.91e4, 1.04e3, 256, 63.7`).
   - True **nonlinear non-monotonic `f*` at fixed dose** emerges in the dense `(T, f)` map (`exp3`, `100 s`) at `850 K` DFT (`f = 0.1 → 0.5 → 1.0 → 5.0 Hz`: `HV_p/c = 2.01e4 → 2.87e4 → 1.76e4 → 4.10e3`) and `725 K` Xolotl (`1920 → 112 → 7120 → 2.55 → 4.14e5`), accompanied by sharp interstitial-loop collapse (`I_cl p/c`: `~1.0` at `T ≤ 573 K` → `0.832–0.996` at `650 K` → `0.029–0.822` at `725 K` → `0.001–0.211` at `773 K` → `<10⁻³` at `850 K`).
3. **Defect lifetimes & impulse recombination collapse (`exp4`):**
   - For Fe–9Cr (`ρ_d = 1.5e15 m⁻²`), `τ_He = 147.2–18.70 ns` (`300–900 K`), `τ_I = 199.1 μs → 0.1884 μs` (`1.374 μs ≈ τ_p` at `573 K`), and `τ_V = 80.07 s (300 K) → 0.8527 s (373 K) → 1.262 ms (573 K) → 54.42 μs (773 K) → 15.27 μs (900 K)`.
   - Across `ρ_d = 10¹³–1.5×10¹⁵ m⁻²` in the impulse sub-regime (`τ_p < 0.2 τ_I, t_off > 5 τ_V, n = 60`), the zero-parameter analytical law `ln(1 + Γ_eff)/Γ_eff` collapses surviving fractions with **`RMSE = 0.0748`** (`0.3221` in the long-pulse sub-regime, `n = 54`, due to `D_I ≫ D_V` asymmetry).
4. **Extreme-intensity cascade overlap & post-pulse thermal spikes (`exp5`):**
   - Without overlap (`b_bal = 0`, `573 K`, `K_avg = 10⁻⁵ dpa/s`, `20 s`), raising `K_inst` from `1 → 10⁶ dpa/s` raises `N_HV` only `1.74×` (`2.129e19 → 3.699e19`). With audited arc-dpa overlap (`K_ov = 4.44e4 dpa/s, α_ov = 0.5`), `N_HV` drops `15.6%` at `10⁴` (`3.685e19 → 3.109e19`), `5.7×` at `10⁵` (`6.455e18`), and **`1.6×10⁹×`** at `10⁶ dpa/s` (`2.273e10`, `N_Icl` drops `3.7×10⁴×`). Ballistic breakup (`b_bal = 30 dpa⁻¹`) shifts totals by `<0.3%` at `2×10⁻⁴ dpa`.
   - A transient thermal spike (`τ_T = 10⁻⁴ s`, `ΔT = 0 → 400 K`) strongly suppresses `N_Vcl` (`588×` at `373 K`) and swelling (`210×` at `373 K`), leaving DFT `2.30 eV` `N_HV` nearly flat (`-17%` at `373 K`, `+3.5%` at `573 K`), whereas Xolotl `0.873 eV` `N_HV` drops **`503×`** at `573 K` (`1.711e14 → 3.403e11`).

**Why `partial` (not `full`):** High-dose duration/spacing sweeps (`exp2`, `0.01–1.0 dpa`) and Latin-hypercube global UQ (`exp6`) were stopped before completion to meet the deadline; the baseline uses homogenized parameterized cluster dynamics rather than atomistic MD–OKMC; two auxiliary binding-energy sets (Fu et al. 2005; Fu & Willaime 2005) came from search summaries rather than opened PDFs (bracketed by ablations and the directly opened Xolotl code); high-frequency rows (`13/90` in `exp1`, `13/108` in `exp3`) hit per-run timeouts; and tail truncation shifts `N_Icl`/`swelling` by `~1.5×–1.7×` at `0.01 dpa` on the `24×24×8×12` grid.

---

## 2. Literature Checked & Parameter Provenance

### Directly opened primary sources and code
1. **He et al., *J. Nucl. Mater.* 601, 155325 (2024)** (`doi:10.1016/j.jnucmat.2024.155325`; full 14-page PDF via OSTI `https://www.osti.gov/servlets/purl/2901375`, saved in `.tmp/triage/papers/osti_2901375.pdf`): `ρ_a = 8.5e22 cm⁻³`, `ρ_d = 1.5e15 m⁻²`, `d_gb = 50 μm`, `15%` SIA bias (`bias_I = 1.15`), `E_m(I₁) = 0.27 eV`, `E_m(V₁) = 0.60 eV`, `E_m(He₁) = 0.08 eV`, `K_avg = 4.2e-8 dpa/s`, `K_inst = 0.042 dpa/s`, `8.8 appm He/dpa`, `τ_p = 1 μs`, `1 Hz` LIFE reference parameters, Appendices A–D.
2. **ORNL Xolotl Fe network (`https://github.com/ORNL-Fusion/xolotl`, BSD-3-Clause)** (downloaded source files in `.tmp/pc012748_refs/`: `Constants.h`, `FeTraits.h`, `FeClusterGenerator.h/.tpp`, `FeReactionNetwork.h/.tpp/.cpp`, `FeReaction.tpp`, `FeNetworkHandler.cpp`, `Reaction.tpp`, `SinkReaction.tpp`): `a_0 = 0.287 nm`, `D_0 = 1.0e-7 m²/s`, `r_He1 = 0.30 nm`, spherical radii `r_V(m) = r_I(m) = (a_0/2)(3m/π)^(1/3)`, capillary `V_m` (`E_b,bulk = 1.73 eV, E_b,surf = 2.59 eV`) and `He_p V_m` (`E_b,log = 2.50 eV`, giving `E_b(He₁V₁) = 0.873 eV`), `E_b(I_bulk) = 4.88 eV`, `E_b(He₂) = 0.50 eV`, `E_b(He_n≥3) = 1.00 eV`, `E_b(He→HeV) = 5.0 eV`, `V₂–V₄` (`0.62, 0.37, 0.48 eV`) and `He₂–He₃` mobility scaling, `heTrapTable[1..8]`, logarithmic dislocation sink formula (ablation `sink_model = 1`).
3. **Nordlund et al., *Nature Commun.* 9, 1084 (2018)** (`doi:10.1038/s41467-018-03415-5`; full PDF via OSTI `https://www.osti.gov/servlets/purl/1427709`): Table 1 Fe arc-dpa (`E_d = 40 eV, b = -0.568±0.020, c = 0.286±0.005`, yielding `ξ_surv = 0.327` at `T_d = 15.5 keV`) and rpa (`b = 1018±145 eV, c = 0.95±0.04`).
4. **Wu et al., *Nucl. Fusion* 66, 086045 (2026)** (`doi:10.1088/1741-4326/ae80e2`, PDF opened): steady-rate MD–OKMC only (zero mentions of pulsed/IFE/inertial irradiation).
5. **Yoshie et al., *J. Phys.: Conf. Ser.* 3149, 012012 (2025)** (`doi:10.1088/1742-6596/3149/1/012012`, PDF opened): 8 MeV e⁻ Ni / 2 MeV Fe self-ion at 573 K with small rate-equation model.
6. **Lee et al., *Nucl. Instrum. Methods Phys. Res. B* (1986)** (`doi:10.1016/0168-583x(86)90021-2`, p. 1 abstract opened): early pulsed-irradiation theory.
7. **2025–2026 follow-up check (OpenAlex abstracts/metadata only — PDFs behind publisher gates, none close PC-012748):** `10.1016/j.jnucmat.2025.155906`, `10.1080/15361055.2026.2712786`, `10.1016/j.actamat.2026.122602`, `10.1016/j.jnucmat.2025.156222`, `10.1016/j.nme.2025.101977`, `10.1088/1741-4326/ae38f7`, `10.1016/j.jnucmat.2026.156512`, `10.1016/j.cossms.2026.101291`. (Zenodo API `10497098`/`10515152` returned HTTP 403 anti-bot and was not bypassed.)

### Secondary-summary parameters (NOT PDF-opened; explicitly bracketed)
- **Fu et al., *Nature Mater.* 4, 68 (2005)** (web-search summary): `E_b(I₂) = 0.83 eV`, `E_b(I₃) = 0.92 eV`, `E_b(I₄) = 1.64 eV`, and pure-Fe migration energies (`E_m(V₁) = 0.67 eV, E_m(I₁) = 0.34 eV`) tested in `abl_pure_Fe_Fu2005`.
- **Fu & Willaime, *Phys. Rev. B* 72, 064117 (2005)** (web-search summary): `E_b(He₁V₁) = 2.30 eV`. Because this source was not opened as a full PDF, **all key experiments (`exp1`, `exp3`, `exp5` spikes) were run in parallel with BOTH `2.30 eV` (DFT baseline) AND the directly opened Xolotl formula (`0.873 eV`)**, plus `abl_no_I_diss`, `abl_He_diss_2p5eV`, and `abl_pure_Fe_Fu2005`.

---

## 3. Mathematical Model & Numerics

The ODE system in [cd_sim.cpp](file://cd_sim.cpp) tracks species `I₁..I_{N_I}`, `V₁..V_{N_V}`, `He₁..He_{N_Hp}`, and `He_p V_m` (`1 ≤ p ≤ N_He, 1 ≤ m ≤ N_VH`), plus conserved lumped tails (`I_tail`, `V_tail`, `HV_tail`) and exact cumulative counters (`S_I, S_V, S_He, R_IV, Inj_I, Inj_V, Inj_He, TM`) with atomic volume `Ω_a = a_0³/2` (`ρ_a = 1/Ω_a`). Production uses `f_I_cl = 0.30` (in `I₂..I₄`), `f_V_cl = 0.20` (in `V₂..V₃`), `ξ_surv = 0.327`, and `8.8 appm He/dpa`. Default production grid in `exp1/exp3/exp4/exp5` and `exp7` ablations is `N_I=24, N_V=24, N_Hp=8, N_He=8, N_VH=12` (`rtol=1e-4, atol=1e6 m⁻³`, `max_exact_pulses=10, macro_rel_tol=0.04`).

- **Dislocation + GB sinks:** `k_d² = bias · ρ_d + 24/d_gb²` (baseline `sink_model = 0`; Xolotl logarithmic formula tested as `sink_model = 1`).
- **Time integration:** L-stable TR-BDF2 with exact analytical Jacobian, sparse-skipping immobile-first / mobile-last LU (single factorization reused across stages), and exact auxiliary quadrature weights `0.5/(2-γ), 0.5/(2-γ), b₂` (summing to `1.0`). Long pulse trains (`> max_exact_pulses`) use adaptive RK2 (Heun) stroboscopic cycle-map macro-stepping.
- **Optional physics modules:** Poisson cascade overlap (`K_eff = K_inst · exp(-α_ov K_inst/K_ov)`), ballistic breakup (`b_bal · K_eff`), and exponential post-pulse thermal spike `T(t) = T₀ + ΔT_spike exp(-t_in_cycle / τ_T)`.
- **Companion stochastic check:** [scd_verify.cpp](file://scd_verify.cpp) implements Gillespie SSA master-equation evolution with the Neumann homogeneity check `Ω^{1/3} > ℓ_max`.

---

## 4. Quantitative Audit of He et al. (2024)

| Audit item | Reported in He et al. (2024) | Audited calculation | Factor / implication |
|---|---|---|---|
| DT neutron yield vs. fluence (Sec. 2.1, Table 1) | `4.69e19` per shot; Table 1: `0.85e13 n cm⁻²` (1 s at 1 Hz) | `132 MJ / 17.6 MeV = 4.6811e19 n/shot`; at `R = 2.5 m`, `4.6811e19 / (4πR²) = 5.9602e13 n cm⁻²/shot` | Total yield, not areal fluence (`~7×` vs. moderated Table 1) |
| PKA rate & overlap threshold (Sec. 2.1, App. A) | Equates `2.31e13 PKA cm⁻³ s⁻¹` with `K_inst = 0.042 dpa s⁻¹` | `2.3032e13 cm⁻³ s⁻¹` gives **`K_avg = 4.2e-8 dpa s⁻¹`**; `K_inst = 0.042 dpa s⁻¹` is `2.3032e19 cm⁻³ s⁻¹`. For `V_c = 5000 a_0³ = 1.2194e-19 cm³`, `Δt_c = 100 ns`: `pka_ov = 8.2004e25 cm⁻³ s⁻¹`, `Λ_ov(1 μs) = 2.8087e-7` | **`10⁶×` error.** True overlap threshold: **`K_ov = 1.4954e5 dpa s⁻¹`** (NRT `N_d=155`), **`4.4379e4 dpa s⁻¹`** (arc-dpa `N_d=46`), or `2.9907e4` (`5 V_c`) |
| Simulation volume (Table 2 vs. App. B / Fig. B.13) | Table 2: `Ω = 10⁻⁸ cm³` (`10⁻¹⁴ m³`) | App. B / Fig. B.13 start at `10⁻⁸ m³` (floor `1/Ω = 10⁸ m⁻³`) | `10⁶×` unit typo in Table 2 |
| Optimal frequency (App. D, Eqs. D.3–D.4) | Omits exponent `p`; claims `f* = 1/R_i` | `Σ_{p=0}^{P-1} Δc_i e^{-p δt/R_i}` | `f* = 1/R_i` is a **fixed-`P`** artifact (total dose `∝ 1/f`); at fixed dose, linear sum is strictly monotonic |

**Numerical check of App. D (`verify_ref.py`, `R = 0.2 s`, predicted `f* = 5 Hz`):**

| `f` [Hz] | `He_D4 (P=100)` | `Exact_Geo (P=100)` | `He_D4 (t=100 s)` | `Exact_Geo (t=100 s)` |
|---:|---:|---:|---:|---:|
| 0.5 | `3.2416e+19` | `3.2417e+17` | `1.6208e+19` | `3.2417e+17` |
| 1.0 | `2.4054e+21` | `2.4218e+19` | `2.4054e+21` | `2.4218e+19` |
| 2.0 | `1.4652e+22` | `1.5962e+20` | `2.9304e+22` | `1.5962e+20` |
| **5.0** | **`2.6267e+22` (peak)** | `4.1553e+20` | `1.3133e+23` | `4.1553e+20` |
| 10.0 | `2.1653e+22` | `5.5031e+20` | `2.1653e+23` | `5.5031e+20` |
| 20.0 | `1.3902e+22` | `6.2846e+20` | `2.7803e+23` | `6.2846e+20` |
| 100.0 | `3.3959e+21` | `6.9161e+20` | `3.3959e+23` | `6.9630e+20` |

---

## 5. Verification, Conservation & Convergence

### 5.1 Independent Python/SciPy `Radau` vs. C++ `TR-BDF2` ([verify_ref.py](file://verify_ref.py), `N_I=16, N_V=16, N_He=8, N_VH=12`)
Run duration: `2m19s`, exit `0`.

| Case | `C_I1` rel err | `C_V1` rel err | `C_He1` rel err | `N_Icl` rel err | `mean_Icl` rel err | `N_Vcl` rel err | `N_HV` rel err | `swelling` rel err |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `cont_373_100s` | `5.67e-09` | `8.45e-10` | `1.16e-08` | `5.61e-08` | `1.42e-10` | `6.90e-09` | `1.48e-08` | `5.08e-08` |
| `cont_573_1000s` | `2.71e-08` | `1.54e-08` | `1.89e-08` | `1.65e-08` | `6.67e-09` | `5.86e-09` | `1.91e-08` | `8.42e-09` |
| `cont_773_1000s` | `9.49e-09` | `5.60e-09` | `6.26e-09` | `3.80e-09` | `4.99e-09` | `3.92e-09` | `1.10e-08` | `2.66e-08` |
| `pulse_573_1Hz_10s` | `1.40e-05` | `1.27e-02` | `9.80e-03` | `2.61e-05` | `3.08e-06` | `2.10e-03` | `1.05e-02` | `1.11e-02` |
| `pulse_373_1Hz_10s` | `2.59e-04` | `1.83e-05` | `3.04e-03` | `1.40e-04` | `3.26e-05` | `4.32e-03` | `2.92e-03` | `4.35e-03` |

Continuous runs agree to `1.42e-10–5.61e-08`; exact pulsed runs agree to `3.08e-06–1.27e-02` (governed by ODE tolerance during the `1 μs` burst).

### 5.2 Conservation residuals across all saved datasets
| Dataset | Rows | Max `cons_I` | Max `cons_V` | Max `cons_He` |
|---|---:|---:|---:|---:|
| `exp1_benchmark.csv` | `77/90` | `3.50e-04` | `8.27e-04` | `2.04e-06` |
| `exp3_T_freq.csv` | `95/108` | `1.05e-03` | `2.48e-03` | `4.75e-06` |
| `exp4_scaling_collapse.csv` | `216/216` | `6.73e-04` | `2.91e-04` | `0.00e+00` |
| `exp5_overlap_spikes.csv` | `210/210` | `3.80e-07` | `2.67e-09` | `1.92e-07` |
| `exp7_convergence_ablations.csv` | `55/55` | `6.03e-06` | `6.45e-07` | `4.90e-12` |

### 5.3 Network, tolerance, and macro-stepping convergence (`exp7_convergence_ablations.csv`)
- **Low-dose pulsed network (`573 K, 50 s, 2.1e-6 dpa`):** `16×16×8×10` through `60×60×12×20` agree to all 7 printed digits (`N_Icl = 7.950475e+20`, `mean_Icl = 4.072292`, `N_Vcl = 1.849117e+09`, `N_HV = 3.084553e+15`, `swelling = 4.182798e-14`; `f_tail_I ≤ 5.98e-21`, `f_tail_HV ≤ 4.49e-09`).
- **High-dose continuous network (`573 K, 0.01 dpa`):** tail truncation is non-negligible on smaller grids — report explicitly:

| Grid (`N_I×N_V×N_He×N_VH`) | `N_Icl` [m⁻³] | `mean_Icl` | `N_HV` [m⁻³] | `swelling` | `f_tail_I` | `f_tail_HV` |
|---|---:|---:|---:|---:|---:|---:|
| `16×16×8×10` | `1.282e+23` | `10.88` | `6.463e+16` | `7.078e-11` | `0.837` | `0.996` |
| `24×24×8×12` | `6.085e+22` | `14.00` | `6.069e+16` | `7.021e-11` | `0.677` | `0.995` |
| `40×40×10×16` | `3.759e+22` | `11.45` | `4.896e+16` | `5.582e-11` | `0.234` | `0.991` |
| `60×60×12×20` | `3.562e+22` | `10.00` | `4.220e+16` | `4.685e-11` | `0.024` | `0.985` |

- **Tolerance (`573 K, 20 s pulsed`):** `rtol=1e-3, atol=1e8` vs. `rtol=1e-7, atol=1e0` matches `N_Icl` to `6.93e-05`, `mean_Icl` to `8.06e-06`, `N_HV` to `2.73%`, `swelling` to `2.66%` (`N_Vcl` differs by `12.4%` at `1.8e9 m⁻³`).
- **Stroboscopic macro-step vs. `force_exact=1` (`200 s, 1 Hz, 8.4e-6 dpa`):**
  - `T = 373 K` (`mt = 0.08..0.01`): max rel err `N_Icl ≤ 1.29e-05`, `mean_Icl ≤ 8.04e-06`, `N_Vcl ≤ 4.48e-04`, `N_HV ≤ 4.25e-05`, `swelling ≤ 2.34e-04`.
  - `T = 573 K` (`mt = 0.08..0.01`): `N_Icl ≤ 1.10e-04`, `mean_Icl ≤ 2.86e-05`, `N_HV ≤ 4.81e-05`, `swelling ≤ 1.76e-05`. Note: bare `N_Vcl` decays to trace levels (`1.788e+09` exact vs. `6.88e+02–6.69e+05` macro, `rel_err = 1.00`), irrelevant to swelling (`N_HV = 1.084e+16`).
  - `T = 773 K` (`mt = 0.08..0.01`): `N_Icl ≤ 1.82e-04`, `mean_Icl ≤ 1.68e-06`, `N_Vcl ≤ 1.98e-04`, `N_HV ≤ 9.92e-05`, `swelling ≤ 9.92e-05`.

### 5.4 Stochastic SCD Master-Equation Check ([scd_checks.txt](file://data/scd_checks.txt), `t = 1 s`)
All 6 runs pass Neumann homogeneity (`L = 1.00–2.15 μm ≫ ℓ_max = 25.82 nm`, `neumann_ok = 1`). A `10×` volume rescale at `373 K` continuous confirms invariance: `Ω = 10⁻¹⁸ m³` (`C_V1 = 6.43e20, N_Icl = 1.30e20, mean_Icl = 2.515`) vs. `Ω = 10⁻¹⁷ m³` (`C_V1 = 6.316e20, N_Icl = 1.392e20, mean_Icl = 2.496`). At `573 K` (`1 s`), `N_Icl = 2.4e19` (cont) vs. `2.5e19` (pulsed) with `N_HV = 0`; at `773 K` (`1 s` pulsed), `N_Icl = N_Vcl = N_HV = 0`, illustrating discrete nucleation suppression below the `1/Ω` floor that smooth MFRT misses at ultra-low doses.

---

## 6. Main Physics Results

### 6.1 Scenario 1 & 2 Benchmark (`exp1_benchmark.csv`, `77/90` rows ok)
13 high-frequency rows (`f = 5, 10 Hz` at `573/773 K`) hit the 45 s per-run timeout and are omitted.

**Scenario 1 (`1000 s, 1 Hz, τ_p = 1 μs, K_avg = 4.2e-8 dpa/s`, `4.2e-5 dpa`):**

| `E_b(He₁V₁)` | `T` [K] | `N_Icl` cont | `I_cl p/c` | `N_Vcl` cont | `V_cl p/c` | `N_HV` cont | `HV p/c` | `sw p/c` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| DFT `2.30 eV` | 373 | `2.368e+22` | `0.999` | `2.424e+17` | `1.011e+01` | `5.857e+16` | `1.234` | `16.05` |
| DFT `2.30 eV` | 573 | `7.026e+21` | `1.005` | `6.040e+14` | `2.819e-10` | `8.076e+13` | `415.6` | `26.12` |
| Xolotl `0.873 eV` | 373 | `2.368e+22` | `0.999` | `2.424e+17` | `1.012e+01` | `6.030e+13` | `83.07` | `18.03` |
| Xolotl `0.873 eV` | 573 | `7.026e+21` | `1.005` | `6.040e+14` | `2.899e-10` | `2.686e+10` | `4.014e+04` | `1.492` |

Size-distribution moments at `1000 s, 1 Hz` (`dist_T*_1Hz_*.csv`, DFT `2.30 eV`): `373 K` (`I_cl mean 4.08`, `V_cl mean 3.75 → 6.67`, `HV mean_V 2.06 → 2.15`); `573 K` (`I_cl mean 4.95`, `V_cl N = 6.04e14 → 1.70e5`, `HV mean_V 1.46 → 1.49`); `773 K` (`I_cl N = 1.35e18 → 3.84e15`, `V_cl N = 5.12e12 → 0`, `HV N = 4.38e11 → 4.00e15`, `mean_V = 1.00`).

**Scenario 2 (`200 s`, fixed `K_avg = 4.2e-8 dpa/s`, `HV p/c`):**
- **Exact `1/f` burst-nucleation law (`573 K`, DFT `2.30 eV`):** `f = 0.1, 0.5, 1, 2, 5 Hz` → `HV p/c = 3940, 809, 406, 203, 81.3` (`f × p/c ≈ 394–407`), arising from bimolecular `k_{He,V} C_He C_V ∝ K_inst²` integrated over `P = f t` shots (`∝ 1/(f τ_p)`).
- **Exact `1/f²` law when `He₁V₁` dissociates between pulses (`773 K`, Xolotl `0.873 eV`):** `f = 0.1, 0.5, 1, 2 Hz` → `HV p/c = 2.91e4, 1.04e3, 256, 63.7`.

### 6.2 Dense `(T, f)` Phase Map (`exp3_T_freq.csv`, `95/108` rows ok, `100 s, K_avg = 4.2e-8 dpa/s, τ_p = 1 μs`)
13 high-frequency (`f = 20 Hz` at `T ≥ 450 K`, except `725 K` Xolotl) rows timed out at 30 s.

| `T` [K] | DFT `HV p/c` (`0.1 / 0.5 / 1 / 5 / 20 Hz`) | DFT `cont_HV` | DFT `I_cl p/c` (`0.1 / 0.5 / 1 / 5 Hz`) | Xolotl `HV p/c` (`0.1 / 0.5 / 1 / 5 Hz`) |
|---:|---|---:|---|---|
| 300 | `1.03 / 1.01 / 1.00 / 1.00 / 1.00` | `3.34e+17` | `1.041 / 1.008 / 1.004 / 1.001` | — (`I_cl`: same) |
| 373 | `6.54 / 1.58 / 1.19 / 1.02 / 1.01` | `9.40e+15` | `0.942 / 0.988 / 0.994 / 0.999` | — |
| 450 | `1.47e2 / 3.03e1 / 1.52e1 / 3.07 / N/A` | `3.90e+14` | `1.016 / 0.988 / 0.990 / 0.996` | — |
| 500 | `6.78e2 / 1.39e2 / 6.99e1 / 1.40e1 / N/A` | `8.36e+13` | `1.038 / 1.007 / 1.003 / 1.000` | — |
| 573 | `3.90e3 / 8.03e2 / 4.03e2 / 8.08e1 / N/A` | `1.46e+13` | `1.034 / 1.007 / 1.003 / 1.001` | — |
| 650 | `1.60e4 / 3.30e3 / 1.66e3 / 3.32e2 / N/A` | `3.53e+12` | `0.832 / 0.963 / 0.981 / 0.996` | — |
| 725 | `4.83e4 / 9.99e3 / 5.02e3 / 1.01e3 / N/A` | `1.10e+12` | `0.029 / 0.105 / 0.339 / 0.822` | `1920 / 112 / 7120 / 2.55` (`20 Hz: 4.14e5`) |
| 773 | `8.28e4 / 1.81e4 / 9.13e3 / 1.84e3 / N/A` | `3.55e+11` | `0.001 / 0.001 / 0.003 / 0.211` | `1.65e4 / 588 / 145 / 529` |
| 850 | **`2.01e4 / 2.87e4 / 1.76e4 / 4.10e3 / N/A`** | `8.84e+09` | **`0.000 / 0.000 / 0.000 / 0.000`** | `8.42e4 / 3.08e3 / 1.74e3 / 33.9` |

(Full Xolotl columns are in `data/exp3_T_freq.csv`; `cont_HV` at `725/773/850 K` Xolotl is `3.991e5 / 2.42e4 / 5.33e2 m⁻³`.) Unlike the linear Appendix D formula, **true nonlinear non-monotonic `f*` at fixed dose** appears at `850 K` DFT (`peak at 0.5 Hz`) and in `725–773 K` Xolotl (competition between `He₁V₁` dissociation and inter-pulse recombination/clustering).

### 6.3 Defect Lifetimes & Recombination Scaling Collapse (`exp4_scaling_collapse.csv`, `216/216` rows)
With `k_d² = Z ρ_d + 24/d_gb²`, `ρ_d = 1.5e15 m⁻²`, `d_gb = 50 μm`, `Z_I = 1.15`, `D_0 = 10⁻⁷ m²/s`:

| `T` [K] | `τ_He` [s] | `τ_I` [s] | `τ_V` [s] |
|---:|---:|---:|---:|
| 300 | `1.472e-07` | `1.991e-04` | `8.007e+01` |
| 373 | `8.032e-08` | `2.578e-05` | `8.527e-01` |
| 450 | `5.246e-08` | `6.125e-06` | `3.496e-02` |
| 500 | `4.268e-08` | `3.053e-06` | `7.441e-03` |
| 573 | `3.369e-08` | `1.374e-06` | `1.262e-03` |
| 650 | `2.781e-08` | `7.189e-07` | `2.992e-04` |
| 725 | `2.399e-08` | `4.366e-07` | `9.880e-05` |
| 773 | `2.216e-08` | `3.338e-07` | `5.442e-05` |
| 850 | `1.987e-08` | `2.312e-07` | `2.407e-05` |
| 900 | `1.870e-08` | `1.884e-07` | `1.527e-05` |

Across `ρ_d ∈ {10¹³, 10¹⁴, 1.5×10¹⁵} m⁻²` (`72` rows each), `T ∈ {373, 573, 773} K`, `τ_p ∈ {10⁻⁸, 10⁻⁶, 10⁻⁴, 10⁻²} s`, and `d_shot ∈ [10⁻⁸, 10⁻³] dpa`:
- **Impulse sub-regime (`τ_p < 0.2 τ_I, t_off > 5 τ_V, n = 60`):** zero-parameter `ln(1 + Γ_eff)/Γ_eff` achieves **`RMSE = 0.0748`**.
- **All single-shot runs (`t_off > 5 τ_V, n = 144`):** `RMSE = 0.2235` (max abs `0.7736`; Padé `1/(1+Γ_eff)` gives `0.1872`).
- **Long-pulse quasi-steady sub-regime (`n = 54`):** `(√(1+4Γ_eff)-1)/(2Γ_eff)` gives `RMSE = 0.3221` (since `D_I ≫ D_V` causes `V₁` to accumulate over `min(τ_p, τ_V)` rather than `τ_I`).

### 6.4 Extreme-Intensity Cascade Overlap, Ballistic Breakup & Thermal Spikes (`exp5_overlap_spikes.csv`, `210/210` rows)
Overlap sweep (`573 K, K_avg = 10⁻⁵ dpa/s, 20 s, d_shot = 10⁻⁵ dpa`, `2×10⁻⁴ dpa` total; continuous reference `N_Icl = 1.690e22, N_HV = 5.885e16, sw = 7.959e-12`):

| `K_inst` [dpa/s] | No overlap (`b=0`) `N_Icl / N_HV / sw` | `ov_arc05` (`K_ov=4.44e4, α=0.5`) `N_Icl / N_HV / sw` | `ov_nrt05` (`K_ov=1.50e5, α=0.5`) `N_HV` | `ov_nrt10` (`K_ov=1.50e5, α=1.0`) `N_HV` |
|---:|---|---|---:|---:|
| `1` | `3.017e22 / 2.129e19 / 1.047e-09` | `3.017e22 / 2.129e19 / 1.047e-09` | `2.129e19` | `2.129e19` |
| `1e4` | `3.918e22 / 3.685e19 / 1.695e-09` | `3.524e22 / 3.109e19 / 1.363e-09` | `3.504e19` | `3.332e19` |
| `3e4` | `3.918e22 / 3.694e19 / 1.700e-09` | `2.857e22 / 2.213e19 / 8.833e-10` | `3.176e19` | `2.728e19` |
| `1e5` | `3.919e22 / 3.697e19 / 1.701e-09` | `1.419e22 / 6.455e18 / 1.891e-10` | `2.226e19` | `1.328e19` |
| `3e5` | `3.919e22 / 3.698e19 / 1.701e-09` | `2.309e21 / 1.342e17 / 2.131e-12` | `7.851e18` | `1.522e18` |
| `1e6` | `3.919e22 / 3.699e19 / 1.702e-09` | `1.061e18 / 2.273e10 / 3.025e-19` | `1.429e17` | `2.113e14` |

Ballistic breakup (`b_bal = 30 dpa⁻¹`) shifts `N_Icl`, `N_HV`, and `swelling` by `<0.3%` at `2×10⁻⁴ dpa` (continuous and pulsed).

**Post-pulse thermal spike (`τ_T = 10⁻⁴ s`, `ΔT = 0 → 400 K`, `50 s, 1 Hz`):**
- `373 K`, DFT `2.30 eV`: `N_Icl` `3.488e21 → 8.037e20` (`-4.3×`), `N_Vcl` `2.360e17 → 4.012e14` (`-588×`), `sw` `1.517e-11 → 7.218e-14` (`-210×`), `N_HV` `5.820e15 → 4.830e15` (`-17%`).
- `573 K`, DFT `2.30 eV`: `N_HV` `3.085e15 → 3.192e15` (`+3.5%`), `sw` `4.183e-14 → 3.841e-14`.
- `573 K`, Xolotl `0.873 eV`: `N_HV` **`1.711e14 → 3.403e11` (`-503×`)**, `sw` `5.131e-15 → 9.187e-18`.

### 6.5 Physics Ablation Matrix (`exp7_convergence_ablations.csv`, `573 K, 200 s, 8.4e-6 dpa, 1 Hz`)

| Ablation | `N_Icl` cont | `I_cl p/c` | `N_HV` cont | `HV p/c` | `sw` cont | `sw p/c` |
|---|---:|---:|---:|---:|---:|---:|
| `baseline` | `2.532e+21` | `1.004` | `2.672e+13` | `405.6` | `2.177e-14` | `7.510` |
| `xolotl_log_sink` | `2.825e+21` | `1.002` | `7.465e+12` | **`749.2`** | `1.445e-14` | `5.403` |
| `loop_2d_radius` | `2.500e+21` | `1.004` | `2.671e+13` | `405.7` | `2.177e-14` | `7.511` |
| `no_I_diss` | `2.373e+22` | `1.003` | `2.722e+13` | `417.5` | `2.103e-14` | `8.126` |
| `immobile_V24` | `2.516e+21` | `1.004` | `2.796e+13` | `387.9` | `6.117e-14` | `2.673` |
| `immobile_He23` | `2.532e+21` | `1.004` | `2.672e+13` | `405.6` | `2.177e-14` | `7.510` |
| `mobile_I2` | `2.526e+21` | `1.004` | `2.695e+13` | `405.2` | `2.178e-14` | `7.571` |
| `He_diss_2p5eV` | `2.532e+21` | `1.004` | `2.672e+13` | `405.6` | `2.177e-14` | `7.510` |
| `pure_Fe_Fu2005` | `2.622e+21` | `1.004` | `1.087e+14` | **`96.56`** | `3.171e-14` | `5.309` |
| **`no_He_control`** | `2.532e+21` | `1.004` | `0` | `—` | `2.139e-14` | **`5.766e-10`** |
| `DEMO_10appm_He` | `2.532e+21` | `1.004` | `3.036e+13` | `405.6` | `2.183e-14` | `8.513` |
| `no_clustering` | `3.007e+08` | `8.888e+05` | `2.778e+13` | `410.9` | `3.975e-16` | `411.1` |
| `bias_5pct` | `2.544e+21` | `1.004` | `2.626e+13` | `406.0` | `2.177e-14` | `7.380` |
| `no_trap_mut` | `2.532e+21` | `1.004` | `2.672e+13` | `405.6` | `2.177e-14` | `7.510` |

Note: the baseline `I_n` loop density stays insensitive to pulsing at `573 K` only because `f_I_cl = 0.30` injects `I₂..I₄` directly; turning off in-cascade clustering (`no_clustering`) raises `N_Icl p/c` to `8.888e+05×` and `sw p/c` to `411.1×`.

---

## 7. Honest Limitations & Open Parts

1. **Incomplete high-dose & UQ sweeps:** `exp2` (duration/spacing from `0.01 → 1.0 dpa`) and `exp6` (Latin-hypercube global UQ) were terminated to respect the deadline; no claims are made for `0.1–1.0 dpa` swelling trajectories or global Sobol/LHS confidence intervals.
2. **Model fidelity:** Homogenized 0D mean-field cluster dynamics (plus 6 short Gillespie SSA checks) rather than spatially correlated MD–OKMC cascades with elastic dipole interactions, 1D SIA glide, or dynamic dislocation-loop sink evolution (`ρ_d` is fixed).
3. **Timeout gaps:** `13/90` rows in `exp1` and `13/108` rows in `exp3` (mostly `f = 5, 10, 20 Hz` at `T ≥ 450 K`) exceeded per-run wall caps and are omitted.
4. **Tail truncation at higher dose:** At `0.01 dpa`, `24×24×8×12` overpredicts `60×60×12×20` `N_Icl` by `1.71×` and `swelling` by `1.50×` (`f_tail_HV = 0.985–0.995` remains high even at `60×60×12×20`). All low-dose (`≤ 4.2e-5 dpa`) comparisons are unaffected.
5. **Secondary parameter sources:** Fu et al. (2005) and Fu & Willaime (2005) were consulted via search summaries, not full PDFs; sensitivity is bounded via the directly opened Xolotl parameters (`0.873 eV`) and the 14 ablations above.

---

## 8. Reproduction Commands

```bash
cd submission/PC-012748
g++ -O3 -march=native -std=c++17 -include cstdint -Wall -Wextra -o cd_sim cd_sim.cpp
g++ -O3 -march=native -std=c++17 -Wall -Wextra -o scd_verify scd_verify.cpp
python3 verify_ref.py
python3 analyze_results.py
```

(The data-generation drivers [run_suite.py](file://run_suite.py) and [run_fast_remaining.py](file://run_fast_remaining.py) reproduce the saved CSVs in [data/](file://data/); `exp2` and `exp6` remain unrun. Note: run `python3 verify_ref.py` from inside `submission/PC-012748/` so it invokes `./cd_sim`.)
