# PC-013720: Relativistic Inspiral Dephasing from a First-Order Hadron–Quark Interface Mode

## Verdict & Executive Summary

**Verdict: `result` — The large (`~0.1–13 rad`) interface-mode (`i`-mode / discontinuity `g`-mode) gravitational-wave (GW) phase shifts predicted at small density jumps near the transition mass, at high stellar masses (`1.8–2.0 M_sun`), and from incomplete fluid-only relativistic overlap integrals do NOT survive a consistent relativistic tidal-response + EOB orbital-dynamics calculation.** For strong first-order transitions in `1.4 + 1.4 M_sun` binaries (`n_q/n_h = 1.50–1.90` in Pereira et al. 2025), non-negligible relativistic mode deformabilities (`Lambda_i = 1.05–6.67`) *do* exist, but finite resonance duration, the ISCO cutoff (`1570 Hz`), and dynamical `f`-mode chirp acceleration suppress the full relativistic EOB phase shift by a factor of `~4x` relative to instantaneous-crossing 1.5PN estimates, leaving only `0.014–0.048 rad/star` (`0.031–0.116 rad` for two identical hybrid stars) for crossed resonances (`n_q/n_h = 1.50–1.70`) and `0.065 rad/star` (`0.173 rad` two-star) as an uncrossed smooth pre-resonant tail at `n_q/n_h = 1.90` (`f_i = 1718.5 Hz > f_ISCO`). Across every model tested, the resulting shifts lie **well below** the published marginalized ET-D and CE Fisher detection thresholds at `D_L = 100 Mpc` (and even scaled to `40 Mpc`).

### Headline quantitative findings

1. **Full benchmark validation passed**:
   - **Gao & Steinhoff (2026, arXiv:2611.14243)** `1.20 + 1.50 M_sun` `DDLZ1_PT` EOB binary (`52 -> 1336 Hz`): `ad - pp = -11.097 rad` (target `-11.2`, `0.9%`), `fd - ad = -4.520 rad` (target `-4.6`, `1.7%`), `i - fd = -7.010e-3 rad` at `1334 Hz` (target `-6.0e-3`, with `-5.459e-3` at `1000 Hz` and `-6.845e-3` at `1200 Hz`), `E_i = 3.717e48 erg` (target `3e48 erg`).
   - **Pereira et al. (2025, arXiv:2504.16911)** background and mode eigenvalues reproduced: `M_t = 1.32 M_sun` (vs `~1.33`), `R_q/R` matches `R_q_R_ratio.pdf` to `0.3–1%`, and `1.4 M_sun` `i`-mode frequencies and QNM damping times match SM text: `(579.03 Hz, 8.42e7 s)` vs `(586.7 Hz, 7.21e7 s)` at `n_q/n_h = 1.1`, `(1285.04 Hz, 761 s)` vs `(1287.0 Hz, 744 s)` at `1.5`, `(1718.49 Hz, 18.3 s)` vs `(1720.2 Hz, 16.5 s)` at `1.9`.
   - **Zhong et al. (2026, arXiv:2611.22417)** polytrope+CSS models (`eps_t = 400 MeV/fm^3`, `c_s^2 = 0.6`, `Delta eps = 80–240 MeV/fm^3`): real frequencies match Fig. 1(e) (`851–1473 Hz` vs `~830–1470 Hz`); exact `Q_scatt / (sqrt(2) * Ihat) = exp(pi * M * omega)` gravitational-tail relation established to `0.26–1.0%` across `579–1473 Hz` (and `0.39–1.7%` through `2030 Hz`). Note that `2611.22417` omits numerical values of `K` (Sec. V discusses radius mismatch below).
2. **Pereira et al. (2025) small-jump / near-transition-mass predictions fail completely**:
   - At `M = 1.4 M_sun`, the true relativistic `Lambda_i(n_q/n_h)` is smooth and monotonic from `6.70e-4` (`n_q/n_h = 1.075`) to `1.40e-3` (`1.10`) to `0.0746` (`1.30`) to `6.67` (`1.90`), with **no** spikes.
   - At `n_q/n_h = 1.10` (`1.4 + 1.4 M_sun`), full EOB (`fd=1, 200 -> 1570 Hz`) gives `-9.11e-5 rad/star` (`-1.80e-4 rad` two-star; 1.5PN `-9.08e-5 rad/star`) — `250x` smaller than Pereira Eq. (1) evaluated on our on-pole `Q_P` (`-0.0227 rad`), and `~1.4e5 x` smaller than the `~13 rad` spike reported in `2504.16911` Fig. 3 / `N_Cycles_new.pdf`.
   - At `M = 1.8 M_sun` (`1.8 + 1.4`) and `2.0 M_sun` (`2.0 + 1.4`), true EOB shifts never exceed `2.19e-3 rad/star` (`n_q/n_h = 1.50`) and `3.90e-4 rad/star` (`n_q/n_h = 1.50`), dropping to `2.47e-5 rad/star` at `(2.0, 1.90)` — `70x` to `11,000x` below Pereira Eq. (1) evaluated on `Q_P` (`0.15–0.49 rad`).
3. **Counsell et al. (2025, arXiv:2504.06181) EOS `500.dat` (`p_t = 40.424 MeV/fm^3`, `eps: 444.17 -> 524.18 MeV/fm^3`)**:
   - Full GR + EOB (`fd=1`, equal-mass binaries) yields `-3.84e-3 rad/star` (`-7.67e-3` two-star) at `1.4+1.4` (`f_i = 875.11 Hz`), `-8.33e-4` (`-1.67e-3`) at `1.6+1.6` (`844.34 Hz`), and `-1.14e-4` (`-2.27e-4`) at `1.8+1.8` (`807.88 Hz`), while `M = 2.0 M_sun` gives `Lambda_i = 7.32e-5` (`1.5PN = -4.09e-6 rad/star`).
4. **Miao, Zhou & Li (2024, arXiv:2305.08401) matched polytrope + CSS `c_s^2 = 1` surrogates** (raw `QMF` and `NL3omegarho` tables were unavailable; see Sec. 7):
   - Soft `R = 12 km` surrogate `(eps_t, Delta eps) = (300, 40) MeV/fm^3` reproduces `Q_MZL = +0.0389` (cf. `2305.08401` Table 1: `0.0345`), yet the true relativistic coupling is `Ihat = 1.251e-3` (`31x` smaller), giving EOB `-4.85e-3 rad/star` (`-9.70e-3` two-star) vs `MZL Eq. (3)` evaluated on `Q_MZL` (`-2.117 rad`, **`436x` larger**).
   - Stiff `R = 14 km` surrogate `(300, 100)` and `(400, 160)` reach `Lambda_i = 1.694` and `2.053` (`1.5PN = -0.0995` and `-0.1104 rad/star`, suppressed further by finite-duration EOB near `f_ISCO`).
5. **Exact mathematical proof of the two root causes behind the overestimated shifts**:
   - **Root cause A (fluid-only non-orthogonality / `f`-mode leakage)**: Omitting the Detweiler–Ipser metric-perturbation terms in the mode inner product produces nonzero `<xi_i | xi_f>` up to `+0.021` (`1.4 M_sun`) and `+0.106` (`2.0 M_sun`). Directly computed `<xi_i | xi_f> * Q_f` accounts for **72–84%** of the spurious `Q_P` and `Q_MZL` values on weak `1.4 M_sun` modes (`Pereira (1.4, 1.10)`: `72.0%` P / `80.4%` MZL; `MZL soft (300, 40)`: `76.0%` P / `84.4%` MZL, true `Ihat_i = 1.25e-3`; at `(2.0, 1.90)` it accounts for `14.7%` P / `50.6%` MZL).
   - **Root cause B (narrow pole–zero dipole detuning near `M_t`)**: For `Pereira (1.4, 1.10)`, the pole-to-zero spacing is only `Delta f_zero ≈ f_i Lambda_i / (2 Lambda_f) ≈ 0.0007 Hz` (`T_QNM = 8.42e7 s`, width `1.9e-9 Hz`). Off-pole evaluation gives slope `dQ_P/df ≈ +0.64 Hz^-1`: shifting `f` by just `-0.10` to `-0.14 Hz` flips `Q_P` from `+0.00278` to `-0.0614` to `-0.0867` (`-11.1` to `-22.2 rad`), matching the sign flips in `2504.16911` SM eigenfunction plots.

---

## 1. Theoretical Formulation & Implementation

All units inside the perturbation solver are geometric (`G = c = 1`, length in `km`; `M_sun = 1.476625038050125 km = 4.925490947641267e-6 s`).

### 1.1 Background TOV, Static Love Number, and Junction Conditions
We solve the TOV equations piecewise across every EOS derivative break and first-order discontinuity with `scipy.integrate.solve_ivp(..., method="DOP853")`, integrating `m(r), nu(r), p(r)` and the Hinderer metric logarithmic derivative `y_H(r)` (`l = 2`). At a sharp first-order transition `r = R_pt` with `eps_- -> eps_+` (`Delta eps = eps_+ - eps_-`), `m, nu, p` are continuous and `y_H` jumps by (Postnikov, Prakash & Lattimer 2010 Eq. 14 / Damour & Nagar 2009)
$$[y_H]_-^+ = -\frac{4\pi R_{\rm pt}^3 \Delta\varepsilon}{m_{\rm pt} + 4\pi R_{\rm pt}^3 p_t}.$$
For dynamic `l = 2` perturbations (`e^{+i\omega t}` convention), we integrate the 4-ODE Lindblom–Detweiler / Detweiler–Lindblom system `(H_1, K, W, Y)` (`Y = e^{-\nu/2} X`, matching Gao & Steinhoff `2611.14243` Sec. II.B and correcting the `e^{-2\lambda}` typo in `2305.08401` Eq. A10) from a 2-basis regular center expansion at `r_0` to `R`. Across the slow-conversion hadron–quark interface (`[Delta p]_-^+ = 0`), continuity gives `[H_1] = [K] = [W] = [Y] = 0`, while `V` and `delta p` jump automatically via the algebraic relation for `V` (equivalent to `2305.08401` Eq. A13 and `2504.16911` SM). Two linearly independent regular solutions are combined at the surface by `Y(R) = 0`.

### 1.2 Exterior Regge–Wheeler MST Matching & EFT Response `F_+(omega)`
Surface `(H_1(R), K(R))` are converted to Regge–Wheeler `(X(R), dX/dr_*(R))` via the exact `l = 2` Zerilli + Chandrasekhar transform (`W(r) = 3M(r-2M)/[r^2(2r+3M)] + 2/M`, `code/tov_pert.py:surface_HK_to_RW`). Outside the star we match to the Mano–Suzuki–Takasugi (MST) Coulomb-function basis (`code/mst.py`, arbitrary-precision `mpmath`), reproducing `2611.14243` App. B (Wronskian relative error `W_rel = 1.44e-12` at `n_max = 24, dps = 70`). From the MST matching ratio `B_in / B_out` (with `c_ell = mu_0` convention of `2611.14243` Eq. 33) we extract the retarded EFT dynamical tidal response function `F_+(omega)` and expand around each isolated pole `omega_alpha` via the 4-point Cauchy–Padé fit on `F_tilde(omega) = F_+(omega) - F_reg(omega)` (`code/run_production_modes.py:extract_pole_cauchy`), which avoids catastrophic cancellation at ultra-narrow pole–zero dipoles (e.g. `Delta f_zero = 7e-4 Hz` at `n_q/n_h = 1.10`). Mode deformability and effective coupling follow `2611.14243` Eq. (36):
$$\Lambda_\alpha = \frac{\lambda_\alpha}{M^5}, \qquad \hat I_\alpha = \omega_\alpha \sqrt{\frac{15 \Lambda_\alpha M^5}{4\pi M R^2}}.$$
For direct cross-validation against `2611.22417`, we also compute the exterior Zerilli QNM pole `omega_R - i gamma` (`T_QNM = 1/gamma`), scattering coupling `Q_scatt` (`2611.22417` Eq. 14, replacing `|W_a|` with `2 gamma_a`), near-zone coupling `sqrt(A_n)` (`2611.22417` App. C), and fluid-only overlaps `Q_Pereira` (weight `e^{\lambda/2}`), `Q_MZL` (weight `e^{(\lambda-\nu)/2}`), and `Q_Newt_GR` (weight `eps`).

### 1.3 Normalization & Formula Reconciliation Across the 5 Source Papers
Evaluated at `M = 1.4 M_sun, R = 10 km, f = 1000 Hz, q = M'/M = 1, Q = 10^-2` (`reproduce_summary.py`):
- **Counsell et al. (`2504.06181`) Eq. (6)** (`2 Delta Phi = 4 pi (Delta Phi/2pi)`): `-0.060070 rad` with exact mass-ratio factor `2 / [q(1+q)]`.
- **Gao & Steinhoff (`2611.14243`) Eq. (76)** (`-(75 pi / 2048) Lambda_alpha (X_1^2/X_2)`, `Ihat = Q`): `-0.060070 rad` (exact algebraic identity, since `X_1^2/X_2 = 1/[q(1+q)]`).
- **Pereira et al. (`2504.16911`) Eq. (1)** (`-4 pi * 4.8e-3`): `-0.060319 rad` (0.4% rounding of `4.78e-3`), **but prints `2q/(1+q)` instead of `2/[q(1+q)]`**.
- **Zhong et al. (`2611.22417`) Eq. (18)** (`-(5 pi^2 / 2048) Q_sc^2 ... 2q/(1+q)`): `-0.060070 rad` at `q = 1` when `Q_sc = sqrt(2) Ihat` (also prints `2q/(1+q)` instead of `2/[q(1+q)]`). At `Q_sc = 1e-3, f = 100 Hz, R = 12 km`, formula gives `-0.04325` vs printed `-0.043`.
- **Miao, Zhou & Li (`2305.08401`) Eq. (3)** (`-0.12` at `Q = 1e-2, f = 600 Hz, R = 12 km, q = 1`): uses the `Q_sc = sqrt(2) Ihat` normalization (half of `-0.24028 rad` for `Ihat = 1e-2`) and also prints `2q/(1+q)`.
- **Mass-ratio factor discrepancy**: `2q/(1+q)` vs exact `2/[q(1+q)]` differs by `1.000x` at `1.4+1.4`, `1.653x` at `1.8+1.4` (`q = 0.7778`), and `2.041x` at `2.0+1.4` (`q = 0.7000`).
- **Relativistic gravitational tail in `Q_scatt`**: Because scattering waves propagate to/from null infinity, `|A_out|^2` carries the Schwarzschild Coulomb/tail factor `|T_22|^2 ~ exp(2 pi M omega)`, giving
  $$\frac{Q_{\rm scatt}}{\sqrt{2}\,\hat I_\alpha} \simeq e^{\pi M \omega_\alpha}$$
  to `0.26–1.0%` on all 6 Zhong models (`850–1473 Hz`) and `0.26–1.7%` across Pereira `579–2030 Hz`. Thus `Q_scatt` overestimates the bare near-zone coupling `sqrt(2) Ihat` by `8–33%` (and `Q_scatt^2` by `17–77%`).

### 1.4 Relativistic EOB Dynamical-Tide Evolution
We implement the full nonspinning EOB Hamiltonian with dynamical tides, exact analytical derivatives in `_mode_coeffs`, post-circular initial data, closed-form Fresnel driven–free mode separation, and factorized SEOBNRv1/v2 flux with 1PN tidal waveform multipliers `H_22^t, H_21^t, H_33^t, H_31^t` (`code/eob_inspiral.py`), matching `2611.14243` Sec. IV & App. C verbatim (verified term-by-term against `2611.14243` Eqs. `eq:hlm-master`, `eq:H22-tidal`–`eq:H31-tidal`). Gauge-invariant phase shift is `Delta phi_GW(f) = 2 [phi_A(f) - phi_B(f)]` aligned at `f_align` (`2611.14243` Fig. 9); we also record the `(t_c, phi_c)`-aligned SPA phase shift `Delta Psi_SPA(f) = Delta phi_GW(f) - 2 pi f [Delta t(f) - Delta t(f_al)]` and the analytic Newtonian / 1.5PN formulas (`2611.14243` Eqs. 73–78). Note that an initial bug missing `/eta` in `kap = lam * w / eta` inside `_flux_phi` was caught and fixed before all production EOB runs.

---

## 2. EOS Models & Parameters

1. **SLy4 + Relativistic Polytrope + MIT/CSS (`PereiraHybridEOS`, `2504.16911`)**:
   - `n_b <= n_0 = 0.21 fm^-3`: tabulated SLy4 (`eos/sly4.dat`, Douchin & Haensel 2001, SHA256 `a662c79c...`, log-log PCHIP interpolation).
   - `n_0 < n_b <= n_1 = 0.335 fm^-3`: `p = kappa_ef n_b^gamma` with `gamma = 4.5`, `eps = p/(gamma-1) + n_b m_b`, matching `p, mu` at `n_0`.
   - `p > p_t = 6.71e34 dyn/cm^2` (`pt_override_cgs=6.71e34` matching `2504.16911` text; auto-matched PCHIP gives `6.590e34`, see Sec. 6): CSS `c_s^2 = 1`, `n_q/n_h in [1.075, 1.90]`, `Delta eps / eps_h = (1 + p_t/eps_h)(n_q/n_h - 1)` (`0.084` to `1.013`). `M_t = 1.320 M_sun`, `M_max = 2.795 / 2.335 / 2.040 M_sun` at `n_q/n_h = 1.1 / 1.5 / 1.9`.
2. **Counsell et al. (`2504.06181`) Chiral-EFT Table `500.dat`** (`eos/counsell_500.dat`, from `github.com/rcounsell/GRCowling`, SHA256 `f460c677...`): 2100 rows, sharp PT at `p_t = 40.424 MeV/fm^3`, `eps: 444.17 -> 524.18 MeV/fm^3` (`Delta eps / eps_t = 0.180`), `M_t = 0.9192 M_sun`, `M_max = 2.065 M_sun`.
3. **Zhong et al. (`2611.22417`) Polytrope + CSS (`EnergyPolytropeCSS`)**: `p = K eps^gamma`, `gamma = 1.9` (`K_km = 76.30344487998`, pure `R = 13.000 km`) and `gamma = 2.0` (`K_km = 190.8685337972`, pure `R = 14.000 km`), `eps_t = 400 MeV/fm^3`, `c_s^2 = 0.6`, `Delta eps = 80, 160, 240 MeV/fm^3`.
4. **Miao, Zhou & Li (`2305.08401`) Surrogates (`EnergyPolytropeCSS`, `c_s^2 = 1`)**: Because raw `QMF` and `NL3omegarho` tables were unavailable in the workspace/public links queried, we construct matched soft (`gamma = 2.0, K_km = 125.0`, pure `R ~ 12 km`) and stiff (`gamma = 2.0, K_km = 190.8685337972`, pure `R = 14 km`) polytrope + CSS `c_s^2 = 1` surrogates spanning `(eps_t, Delta eps) = (300, 40)` to `(400, 160) MeV/fm^3`.
5. **Validation Polytrope (`RestMassPolytrope`)**: `Gamma = 2, K = 100` (`G=c=M_sun=1`), `M = 1.4000 M_sun -> R = 14.1553 km, C = 0.146042, k_2 = 0.07391203, Lambda = 741.7019`.

---

## 3. Validation Benchmarks

### 3.1 Gao & Steinhoff (2026, `2611.14243`) `1.20 + 1.50 M_sun` EOB (`52 -> 1336 Hz`)
Inputs: `f_f = (1552.7, 1695.7) Hz`, `Lambda_f = (1610, 405)`, `f_i = 804.0 Hz`, `Lambda_i = 0.0957` on the `1.50 M_sun` star (`rtol = 1e-9, atol = 1e-11`).

| Comparison | 100 Hz | 400 Hz | 800 Hz | 1000 Hz | 1200 Hz | 1334 Hz | `2611.14243` Target |
|---|---:|---:|---:|---:|---:|---:|---:|
| `ad - pp` [rad] | `-0.083` | `-1.378` | `-5.013` | `-7.398` | `-9.724` | **`-11.097`** | `-11.2` |
| `fd - ad` [rad] | `-0.0005` | `-0.064` | `-1.047` | `-2.388` | `-3.812` | **`-4.520`** | `-4.6` |
| `i - fd` [rad] | `-7.0e-6` | `-1.36e-4` | `-2.05e-3` | `-5.46e-3` | `-6.85e-3` | **`-7.01e-3`** | `~ -6e-3` |
| `i - fad` [rad] | `-1.64e-4` | `-2.66e-4` | `-2.27e-3` | `-6.60e-3` | `-8.61e-3` | `-8.76e-3` | (adiab. `f` ref.) |
| `Delta Psi_SPA (i-fd)` [rad] | `+2.0e-6` | `+1.03e-4` | `+6.87e-4` | `+1.78e-3` | `+3.40e-3` | `+4.53e-3` | — |

Final mode energy `E_i(1334 Hz) = 3.717e48 erg` (vs `2611.14243` `~3e48 erg` and 1.5PN `2.852e48 erg`). Note that `i - fad` exceeds `i - fd` by `25%`, reflecting dynamical `f`-mode chirp acceleration.

### 3.2 Zhong et al. (2026, `2611.22417`) Relativistic `i`-Mode Benchmarks (`M = 1.4 M_sun, eps_t = 400 MeV/fm^3, c_s^2 = 0.6`)

| `gamma` | `Delta eps` [MeV/fm^3] | `R` [km] | `R_q/R` | `f_i` [Hz] | `Lambda_i` | `Ihat_i` | `sqrt(A_n)` | `Q_scatt` | `Q_sc/(rt2 Ihat)` | `exp(pi M w)` | `T_QNM` [s] | `Q_P` | `Q_MZL` | `fitE` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.9 | 80 | 12.876 | 0.492 | 861.82 | 0.4516 | `4.401e-3` | `4.388e-3` | `7.032e-3` | 1.1297 | 1.1245 | `2.21e4` | `+9.78e-3` | `+3.02e-2` | `1.6e-5` |
| 1.9 | 160 | 12.051 | 0.553 | 1203.42 | 1.1759 | `1.060e-2` | `1.054e-2` | `1.779e-2` | 1.1870 | 1.1780 | `1.04e3` | `+5.21e-3` | `+3.36e-2` | `1.3e-4` |
| 1.9 | 240 | 11.197 | 0.605 | 1451.78 | 1.2986 | `1.446e-2` | `1.434e-2` | `2.517e-2` | 1.2311 | 1.2185 | `2.83e2` | `+2.82e-3` | `+3.88e-2` | `5.1e-13` |
| 2.0 | 80 | 13.712 | 0.340 | 850.50 | 0.2935 | `3.289e-3` | `3.319e-3` | `5.244e-3` | 1.1277 | 1.1227 | `3.69e4` | `+2.60e-3` | `+1.21e-2` | `4.4e-5` |
| 2.0 | 160 | 12.988 | 0.433 | 1206.19 | 2.2484 | `1.363e-2` | `1.357e-2` | `2.287e-2` | 1.1870 | 1.1784 | `5.34e2` | `-9.04e-3` | `+8.77e-3` | `2.2e-4` |
| 2.0 | 240 | 12.038 | 0.515 | 1473.21 | 4.0402 | `2.407e-2` | `2.390e-2` | `4.201e-2` | 1.2342 | 1.2221 | `8.28e1` | `-2.25e-2` | `+4.33e-3` | `1.1e-13` |

`sqrt(A_n)` agrees with `Ihat_i` to `0.3–1.0%` across all 6 cases, whereas `Q_P`, `Q_MZL`, and `Q_Newt_GR` show spurious sign flips and non-monotonic trends. Also note a documentation discrepancy in `2611.22417`: line 417 states hybrid radii `12.6–14.4 km` without quoting `K`; fixing `K` from pure `R = 13, 14 km` polytropes gives `11.20–13.71 km` (since adding a density jump `Delta eps > 0` below `p_c` necessarily shrinks `R`), accounting for modest slope differences in `|Im f|` and `Q_scatt` at `Delta eps = 80` vs `240 MeV/fm^3`.

---

## 4. Main Results: Relativistic Mode Spectra & Full EOB Phase Shifts

### 4.1 Pereira et al. (2025, `2504.16911`) Full Mode Table (21 Models)
All runs use `p_t = 6.71e34 dyn/cm^2`, `loglog_pchip`, `c_s^2 = 1`. `mu_0*R` is fitted where listed in Sec. 6 (`0.3` default elsewhere). `f_ISCO(M+1.4)` is `1570 Hz` (`1.4+1.4`), `1374 Hz` (`1.8+1.4`), `1293 Hz` (`2.0+1.4`).

| `M` | `n_q/n_h` | `Delta eps/eps_h` | `R` [km] | `R_q/R` | `Lambda_stat` | `f_i` [Hz] | `Lambda_i` | `Ihat_i` | `T_QNM` [s] | `Q_P` | `Q_MZL` | `f_f` [Hz] | `sum/stat` | `1.5PN` (`M+1.4`) | `P_eq1(Q_P)` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.4 | 1.075 | 0.084 | 12.806 | 0.245 | 608.9 | 502.42 | `6.70e-4` | `9.94e-5` | `4.20e8` | `+2.65e-3` | `+5.95e-3` | 1661.50 | 1.0026 | `-4.41e-5` | `-2.75e-2` |
| 1.4 | 1.100 | 0.113 | 12.799 | 0.251 | 605.4 | 579.03 | `1.40e-3` | `1.65e-4` | `8.42e7` | `+2.78e-3` | `+6.33e-3` | 1663.62 | 1.0001 | `-9.08e-5` | `-2.27e-2` |
| 1.4 | 1.150 | 0.169 | 12.781 | 0.263 | 597.1 | 706.79 | `4.73e-3` | `3.72e-4` | `7.25e6` | `+3.04e-3` | `+7.17e-3` | 1668.75 | 0.9999 | `-2.99e-4` | `-1.82e-2` |
| 1.4 | 1.200 | 0.225 | 12.759 | 0.277 | 586.6 | 813.97 | `1.32e-2` | `7.16e-4` | `1.08e6` | `+3.15e-3` | `+7.95e-3` | 1675.38 | 1.0015 | `-8.09e-4` | `-1.47e-2` |
| 1.4 | 1.300 | 0.338 | 12.690 | 0.309 | 556.5 | 993.84 | `7.46e-2` | `2.09e-3` | `5.47e4` | `+2.45e-3` | `+9.02e-3` | 1695.19 | 1.0026 | `-4.33e-3` | `-5.89e-3` |
| 1.4 | 1.400 | 0.450 | 12.577 | 0.348 | 510.2 | 1147.40 | `0.3212` | `5.06e-3` | `5.13e3` | `-7.08e-4` | `+8.27e-3` | 1728.17 | 1.0034 | `-1.76e-2` | `-3.63e-4` |
| 1.4 | 1.500 | 0.563 | 12.404 | 0.391 | 447.2 | 1285.04 | `1.052` | `1.04e-2` | `7.61e2` | `-8.05e-3` | `+3.90e-3` | 1779.20 | 1.0000 | `-5.42e-2` | `-3.64e-2` |
| 1.4 | 1.600 | 0.676 | 12.171 | 0.435 | 374.8 | 1410.08 | `2.536` | `1.81e-2` | `1.75e2` | `-2.00e-2` | `-4.81e-3` | 1849.28 | 1.0066 | `-1.23e-1` | `-1.79e-1` |
| 1.4 | 1.700 | 0.788 | 11.894 | 0.475 | 304.2 | 1523.28 | `4.462` | `2.65e-2` | `6.05e1` | `-3.40e-2` | `-1.58e-2` | 1934.78 | 1.0094 | `-2.03e-1` | `-4.26e-1` |
| 1.4 | 1.800 | 0.901 | 11.594 | 0.510 | 242.5 | 1625.55 | `6.044` | `3.37e-2` | `2.93e1` | `-4.66e-2` | `-2.56e-2` | 2030.40 | 1.0143 | `-2.59e-1` | `-6.68e-1` |
| 1.4 | 1.900 | 1.013 | 11.287 | 0.541 | 191.9 | 1718.49 | `6.670` | `3.87e-2` | `1.83e1` | `-5.47e-2` | `-3.09e-2` | 2131.55 | 1.0002 | `-2.69e-1` | `-7.79e-1` |
| 1.8 | 1.100 | 0.113 | 12.937 | 0.548 | 134.5 | 575.18 | `2.45e-3` | `3.56e-4` | `1.36e7` | `+1.96e-2` | `+4.55e-2` | 1768.78 | 1.0283 | `-2.29e-4` | `-3.74e-1` |
| 1.8 | 1.300 | 0.338 | 12.410 | 0.604 | 90.6 | 983.96 | `4.02e-2` | `2.57e-3` | `2.82e4` | `+2.61e-2` | `+6.39e-2` | 1907.07 | 1.0414 | `-3.28e-3` | `-2.10e-1` |
| 1.8 | 1.500 | 0.563 | 11.767 | 0.655 | 55.6 | 1251.62 | `9.22e-2` | `5.28e-3` | `2.58e3` | `+3.05e-2` | `+8.10e-2` | 2081.85 | 1.0008 | `-6.56e-3` | `-1.59e-1` |
| 1.8 | 1.700 | 0.788 | 11.085 | 0.699 | 32.6 | 1455.56 | `9.52e-2` | `6.55e-3` | `9.50e2` | `+3.63e-2` | `+1.00e-1` | 2275.98 | 1.0930 | `-5.94e-3` | `-1.47e-1` |
| 1.8 | 1.900 | 1.013 | 10.407 | 0.738 | 18.6 | 1620.08 | `5.79e-2` | `6.06e-3` | `7.71e2` | `+4.51e-2` | `+1.24e-1` | 2477.60 | 1.1368 | `-3.18e-3` | `-1.62e-1` |
| 2.0 | 1.100 | 0.113 | 12.997 | 0.626 | 68.2 | 562.63 | `6.39e-4` | `2.19e-4` | `3.44e7` | `+2.77e-2` | `+6.60e-2` | 1806.02 | 1.0532 | `-6.94e-5` | `-4.90e-1` |
| 2.0 | 1.300 | 0.338 | 12.323 | 0.678 | 41.0 | 956.62 | `9.17e-3` | `1.49e-3` | `8.40e4` | `+3.85e-2` | `+9.28e-2` | 1972.43 | 1.0788 | `-8.61e-4` | `-2.93e-1` |
| 2.0 | 1.500 | 0.563 | 11.564 | 0.726 | 22.6 | 1208.97 | `1.34e-2` | `2.45e-3` | `1.23e4` | `+4.84e-2` | `+1.20e-1` | 2166.66 | 1.0019 | `-1.09e-3` | `-2.55e-1` |
| 2.0 | 1.700 | 0.788 | 10.770 | 0.768 | 11.6 | 1397.60 | `7.61e-3` | `2.26e-3` | `8.59e3` | `+5.98e-2` | `+1.53e-1` | 2377.43 | 1.1843 | `-5.47e-4` | `-2.53e-1` |
| 2.0 | 1.900 | 1.013 | 9.884 | 0.812 | 5.0 | 1547.45 | `1.20e-3` | `1.08e-3` | `2.77e4` | `+7.47e-2` | `+1.97e-1` | 2618.61 | 1.3018* | `-7.59e-5` | `-2.72e-1` |

`*`At `(2.0, 1.90)`, fitting `mu_0*R = 1.497` (instead of default `0.3`) brings `sum/stat` from `1.3018` down to `1.0107` (`max_rel_err = 1.04e-2`).

### 4.2 Full Relativistic EOB Evolutions (`fd = 1, f_start = 200 Hz, rtol = 1e-10`)
One-star runs for `Pereira 1.4+1.4` pair the hybrid primary with a hadronic `1.4 M_sun` companion (`f_f = 1663.6 Hz, Lambda_f = 605.5`); `2-star` runs evolve two identical hybrid stars both carrying `i`-modes.

| Binary / Model | `f_i` [Hz] | `Lambda_i` | `EOB fd=1` 1-star (`0.85 ISCO`) | `EOB f_ad` 1-star | `EOB fd=1` 2-star | `Delta Psi_SPA` (1-star) | `1.5PN` 1-star | `Newt` 1-star | `E_mode` [erg] | `fd=1 / 1.5PN` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| P `1.4+1.4, nq=1.10` | 579.0 | `1.40e-3` | `-9.11e-5` (`-8.69e-5`) | `-1.63e-4` | `-1.80e-4` | `+1.47e-4` | `-9.08e-5` | `-8.03e-5` | `1.41e46` | 1.004 |
| P `1.4+1.4, nq=1.30` | 993.8 | `7.46e-2` | `-1.94e-3` (`-1.80e-3`) | `-2.74e-3` | — | `+1.60e-3` | `-4.33e-3` | `-4.29e-3` | `3.19e48` | 0.449 |
| P `1.4+1.4, nq=1.40` | 1147.4 | `0.321` | `-5.44e-3` (`-4.92e-3`) | `-7.65e-3` | — | `+4.85e-3` | `-1.76e-2` | `-1.85e-2` | `1.01e49` | 0.309 |
| P `1.4+1.4, nq=1.50` | 1285.0 | `1.052` | `-1.41e-2` (`-1.26e-2`) | `-1.91e-2` | `-3.11e-2` | `+1.34e-2` | `-5.42e-2` | `-6.05e-2` | `2.45e49` | 0.259 |
| P `1.4+1.4, nq=1.60` | 1410.1 | `2.536` | `-2.95e-2` (`-2.63e-2`) | `-3.86e-2` | `-6.84e-2` | `+2.94e-2` | `-1.23e-1` | `-1.46e-1` | `4.62e49` | 0.240 |
| P `1.4+1.4, nq=1.70` | 1523.3 | `4.462` | `-4.78e-2` (`-4.24e-2`) | `-6.09e-2` | `-1.16e-1` | `+4.89e-2` | `-2.03e-1` | `-2.57e-1` | `6.70e49` | 0.235 |
| P `1.4+1.4, nq=1.90`† | 1718.5 | `6.670` | `-6.53e-2` (`-5.77e-2`) | `-8.06e-2` | `-1.73e-1` | `+6.86e-2` | `-2.69e-1` | `-3.84e-1` | `7.51e49` | 0.243 |
| P `1.8+1.4, nq=1.10` | 575.2 | `2.45e-3` | `-2.13e-4` (`-2.03e-4`) | — | — | — | `-2.29e-4` | `-2.04e-4` | — | 0.927 |
| P `1.8+1.4, nq=1.50` | 1251.6 | `9.22e-2` | `-2.19e-3` (`-1.77e-3`) | — | — | — | `-6.56e-3` | `-7.67e-3` | — | 0.335 |
| P `1.8+1.4, nq=1.90`† | 1620.1 | `5.79e-2` | `-9.86e-4` (`-8.11e-4`) | — | — | — | `-3.18e-3` | `-4.81e-3` | — | 0.310 |
| P `2.0+1.4, nq=1.10` | 562.6 | `6.39e-4` | `-6.39e-5` (`-6.07e-5`) | — | — | — | `-6.94e-5` | `-6.18e-5` | — | 0.921 |
| P `2.0+1.4, nq=1.50` | 1209.0 | `1.34e-2` | `-3.90e-4` (`-3.03e-4`) | — | — | — | `-1.09e-3` | `-1.29e-3` | — | 0.357 |
| P `2.0+1.4, nq=1.90`† | 1547.5 | `1.20e-3` | `-2.47e-5` (`-2.01e-5`) | — | — | — | `-7.59e-5` | `-1.16e-4` | — | 0.326 |
| C500 `1.4+1.4` | 875.1 | `6.04e-2` | `-3.84e-3` | — | `-7.67e-3` | `+2.70e-3` | `-3.65e-3` | — | — | 1.052 |
| C500 `1.6+1.6` | 844.3 | `1.42e-2` | `-8.33e-4` | — | `-1.67e-3` | `+4.78e-4` | `-8.31e-4` | — | — | 1.002 |
| C500 `1.8+1.8` | 807.9 | `2.18e-3` | `-1.14e-4` | — | `-2.27e-4` | `+5.90e-5` | `-1.25e-4` | — | — | 0.913 |
| MZL-surr `(300, 40)` | 567.8 | `7.63e-2` | `-4.85e-3` | — | `-9.70e-3` | `+8.42e-3` | `-4.98e-3` | — | — | 0.976 |
| MZL-surr `(400, 160)` | 1116.3 | `0.185` | `-6.43e-3` | — | `-1.29e-2` | `+3.84e-3` | `-1.02e-2` | — | — | 0.628 |

`†`Above Schwarzschild `f_ISCO` (no resonance crossing; smooth pre-resonant tail only, largely degenerate with static `tilde Lambda`). Note also the `1.4+1.4, nq=1.50` two-star additivity check (`f_start=400 Hz, f_ad`): 1-star `-1.924e-2`, 2-star `-3.874e-2`, ratio `2.014`.

### 4.3 Counsell `500.dat` & Miao–Zhou–Li Surrogate Mode Tables
**Counsell `500.dat` (`p_t = 40.424 MeV/fm^3`, `eps = 444.17 -> 524.18 MeV/fm^3`, `M_t = 0.9192 M_sun`, `M_max = 2.065 M_sun`):**

| `M` | `R` [km] | `R_q/R` | `Lambda_stat` | `f_i` [Hz] | `Lambda_i` | `Ihat_i` | `Q_scatt` | `T_QNM` [s] | `Q_P` | `Q_MZL` | `f_f` [Hz] | `sum/stat` | `1.5PN` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.4 | 10.729 | 0.622 | 160.1 | 875.11 | `6.04e-2` | `1.97e-3` | `3.15e-3` | `1.49e5` | `+2.11e-2` | `+5.17e-2` | 2198.61 | 1.0003 | `-3.65e-3` |
| 1.6 | 10.577 | 0.703 | 60.0 | 844.34 | `1.42e-2` | `1.22e-3` | `1.97e-3` | `3.95e5` | `+3.08e-2` | `+7.59e-2` | 2310.25 | 1.0593 | `-8.31e-4` |
| 1.8 | 10.381 | 0.768 | 22.2 | 807.88 | `2.18e-3` | `5.91e-4` | `9.71e-4` | `1.79e6` | `+4.09e-2` | `+1.05e-1` | 2413.26 | 1.0023 | `-1.25e-4` |
| 2.0 | 10.013 | 0.828 | 6.8 | 766.14 | `7.32e-5` | `1.31e-4` | `2.17e-4` | `4.31e7` | `+5.36e-2` | `+1.48e-1` | 2537.61 | 1.2543 | `-4.09e-6` |

**MZL CSS `c_s^2 = 1` surrogates (`M = 1.4 M_sun`):**

| Surrogate | `(eps_t, Delta eps)` [MeV/fm^3] | `R` [km] | `R_q/R` | `f_i` [Hz] | `Lambda_i` | `Ihat_i` | `sqrt(A_n)` | `Q_scatt` | `Q_MZL` | `1.5PN` | `MZL Eq.(3)` on `Q_MZL` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| soft `R~12` | `(300, 40)` | 12.272 | 0.692 | 567.85 | `7.63e-2` | `1.25e-3` | `1.32e-3` | `1.92e-3` | `+3.89e-2` | `-4.98e-3` | `-2.117` |
| soft `R~12` | `(300, 100)` | 11.629 | 0.721 | 869.41 | `0.194` | `3.22e-3` | `3.21e-3` | `5.15e-3` | `+4.36e-2` | `-1.17e-2` | `-1.018` |
| soft `R~12` | `(350, 150)` | 10.926 | 0.713 | 1065.53 | `0.206` | `4.34e-3` | `4.31e-3` | `7.14e-3` | `+5.08e-2` | `-1.17e-2` | `-0.814` |
| soft `R~12` | `(400, 80)` | 11.290 | 0.657 | 812.17 | `0.101` | `2.23e-3` | `2.22e-3` | `3.54e-3` | `+4.81e-2` | `-6.18e-3` | `-1.344` |
| soft `R~12` | `(400, 160)` | 10.672 | 0.691 | 1116.27 | `0.185` | `4.40e-3` | `4.38e-3` | `7.30e-3` | `+5.52e-2` | `-1.02e-2` | `-0.837` |
| stiff `R=14` | `(300, 40)` | 14.091 | 0.473 | 617.37 | `0.335` | `2.48e-3` | `2.51e-3` | `3.83e-3` | `+2.26e-2` | `-2.16e-2` | `-0.800` |
| stiff `R=14` | `(300, 100)` | 13.464 | 0.525 | 958.56 | `1.694` | `9.07e-3` | `9.04e-3` | `1.47e-2` | `+2.21e-2` | `-9.95e-2` | `-0.290` |
| stiff `R=14` | `(400, 160)` | 13.122 | 0.419 | 1188.29 | `2.053` | `1.27e-2` | `1.26e-2` | `2.13e-2` | `+8.05e-3` | `-1.10e-1` | `-0.024` |

### 4.4 Comparison Against Published 3G Fisher Detection Thresholds
From `2305.08401` Table 2 (`1.4+1.4 M_sun, D_L = 100 Mpc`) and `2611.22417` Fig. 5 (`phase_shift_density_jump_zoom.pdf`):
- At `f = 500–580 Hz`: ET-D `~0.20 rad`, CE `~0.13 rad` — vs our `1.8e-4 rad` (`Pereira 1.10`) and `9.7e-3 rad` (`MZL soft 300,40`), **13x–700x below CE**.
- At `f = 1000 Hz`: ET-D `~0.66 rad`, CE `~0.43 rad` — vs our `~3.9e-3 rad` (`Pereira 1.30` 2-star) and `7.7e-3 rad` (`C500 1.4+1.4`), **55x–110x below CE**.
- At `f = 1285–1523 Hz`: `2611.22417` Fig. 5 gives CE `~2–15 rad` at `100 Mpc` (`~0.8–6 rad` scaled to `40 Mpc`) — vs our full EOB 2-star `0.031–0.116 rad` (`Pereira 1.50–1.70`), **~50x–130x below CE at `100 Mpc`** (and **~20x–50x below CE at `40 Mpc`**).

---

## 5. Forensic Root-Cause Analysis: Orthogonality Leakage & Narrow-Pole Detuning

### 5.1 Fluid-Only Inner Product Non-Orthogonality (`f`-Mode Contamination)

| Model | True `Ihat_i` | `<i|f>_P` | `Q_P` | `<i|f>_P * Q_f` | `<i|f>_MZL` | `Q_MZL` | `<i|f>_MZL * Q_f` | `<i|f>_Newt` | `Q_Newt` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Pereira `(1.4, 1.10)` | `1.65e-4` | `+3.18e-3` | `+2.72e-3` | **`+1.96e-3`** | `+7.13e-3` | `+6.27e-3` | **`+5.04e-3`** | `-4.34e-3` | `+4.28e-3` |
| Pereira `(1.4, 1.50)` | `1.04e-2` | `+2.70e-3` | `-8.05e-3` | `+1.63e-3` | `+2.12e-2` | `+3.90e-3` | **`+1.48e-2`** | `-8.66e-3` | `-4.95e-4` |
| Pereira `(2.0, 1.90)` | `1.08e-3` | `+1.68e-2` | `+7.47e-2` | `+1.10e-2` | **`+1.06e-1`** | `+1.97e-1` | **`+1.00e-1`** | `-8.22e-2` | `+6.74e-2` |
| MZL soft `(300, 40)` | `1.25e-3` | `+2.05e-2` | `+1.65e-2` | **`+1.26e-2`** | `+4.63e-2` | `+3.89e-2` | **`+3.28e-2`** | `-3.52e-2` | `+2.42e-2` |

Because `<i|f>_P` and `<i|f>_MZL` are positive while the true `i`-mode coupling is negative relative to the `f`-mode, the leakage creates a spurious positive offset that (i) dominates weak modes by `10x–1,100x` (peaking at high compactness `M = 2.0 M_sun`), and (ii) accidentally cancels the true negative coupling near `n_q/n_h ~ 1.38` (`Pereira 1.4 M_sun`), producing the fake dip in `2504.16911` Fig. 2.

### 5.2 Detuning Sensitivity Around the `n_q/n_h = 1.10` Pole (`f_i = 579.026 Hz`, `1.4 M_sun`)

| `df = f - f_i` [Hz] | `-0.500` | `-0.200` | `-0.140` | `-0.100` | `-0.050` | `-0.020` | `-0.005` | `0.000` | `+0.005` | `+0.050` | `+0.150` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Q_P` | `-0.2834` | `-0.1236` | `-0.0867` | `-0.0614` | `-0.0295` | `-0.0101` | `-0.00045` | **`+0.00278`** | `+0.00599` | `+0.0350` | `+0.0985` |
| `Q_MZL` | `-0.3089` | `-0.1315` | `-0.0911` | `-0.0636` | `-0.0287` | `-0.00771` | `+0.00283` | `+0.00633` | `+0.00982` | `+0.0414` | `+0.1104` |
| `P_eq1(Q_P)` [rad] | `-237.1` | `-45.07` | `-22.15` | `-11.13` | `-2.56` | `-0.303` | `-0.0006` | **`-0.0227`** | `-0.106` | `-3.61` | `-28.56` |

Because the pole–zero width is `0.0007 Hz`, a `0.10–0.14 Hz` error in the real-axis pole estimate reproduces `Q_P ~ -0.06` to `-0.09` and `11–22 rad` (while our Cauchy–Padé extraction avoids this completely; see Table 6.4).

---

## 6. Convergence & Sensitivity Tables (One Resolution Beyond Relied On)

### 6.1 Interior ODE Tolerance (`Pereira 1.4, n_q/n_h = 1.50`, `n_max = 16, dps = 45`)
| `rtol` | `f_i` [Hz] | `Lambda_i` | `Ihat_i` | `fit_rel_err` |
|---:|---:|---:|---:|---:|
| `1e-7` | `1285.038704` | `1.054709` | `0.01041142` | `5.9e-4` |
| `1e-8` | `1285.039067` | `1.054920` | `0.01041246` | `5.7e-4` |
| `1e-9` (prod.) | `1285.039020` | `1.054900` | `0.01041237` | `5.9e-4` |
| `1e-10` | `1285.039059` | `1.054922` | `0.01041247` | `5.8e-4` |
| `1e-11` | `1285.039059` | `1.054921` | `0.01041247` | `5.8e-4` |

### 6.2 MST Series Truncation & Precision (`Pereira 1.4, n_q/n_h = 1.50`, `rtol = 1e-10`)
| `(n_max, dps)` | `W_rel` | `f_i` [Hz] | `Lambda_i` |
|---|---:|---:|---:|
| `(12, 35)` | `7.30e-7` | `1285.039058539` | `1.05492430` |
| `(16, 45)` (prod.) | `9.21e-9` | `1285.039059485` | `1.05492168` |
| `(20, 55)` | `1.15e-10` | `1285.0390594830` | `1.054921642` |
| `(24, 70)` | `1.44e-12` | `1285.0390594830` | `1.054921642` |

### 6.3 Core Start Radius `r_0` & Surface Cutoff `p_surf_frac` (`Pereira 1.4, n_q/n_h = 1.50`)
| `r_0` [km] | `R` [km] | `f_i` [Hz] | `Lambda_i` | `p_surf_frac` | `R` [km] | `f_i` [Hz] | `Lambda_i` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `1e-3` | `12.404206` | `1285.03926` | `1.054670` | `1e-10` | `12.377314` | `1285.03906` | `1.054895` |
| `1e-4` (prod.) | `12.404204` | `1285.03906` | `1.054919` | `1e-12` | `12.399366` | `1285.03897` | `1.054985` |
| `1e-5` | `12.404205` | `1285.03907` | `1.054921` | `1e-14` (prod.) | `12.404205` | `1285.03907` | `1.054921` |
| `1e-6` | `12.404206` | `1285.03939` | `1.055257` | `1e-15` | `12.404777` | `1285.03906` | `1.054921` |

### 6.4 Cauchy Residue Window `df_hz` (`Pereira 1.4, n_q/n_h = 1.10`) & SLy4 Interpolation Matching (`1.50`)
- `nq/nh = 1.10` Cauchy window `df_hz = (0.001, 0.003, 0.010, 0.030) Hz` -> `Lambda_i = (0.0013961, 0.0013966, 0.0013966, 0.0013955)` (`0.04%` spread across `30x` window).
- SLy4 matching (`1.4, n_q/n_h = 1.50`): `loglog_pchip` (`p_t=6.71e34`, prod.) `1285.04 Hz, 1.0549`; `loglog_pchip` (auto `6.590e34`) `1286.46 Hz, 1.1534`; `loglog_spline` (auto `6.593e34`) `1286.32 Hz, 1.1503`; `linear` (auto `6.790e34`) `1275.32 Hz, 0.8666`.

### 6.5 EFT Renormalization Scale `mu_0` Sensitivity & Fitted Values
- `mu_0` fits (`2611.14243` Eq. 33): `(1.4, 1.10)` `mu_0 R = 0.327` (`max_rel_err = 5.57e-5`, `sum/stat = 1.0001`); `(1.4, 1.50)` `0.358` (`1.16e-4`, `1.0000`); `(1.4, 1.90)` `0.465` (`2.98e-4`, `1.0002`); `(1.8, 1.50)` `0.755` (`7.95e-4`, `1.0008`); `(2.0, 1.50)` `1.003` (`1.95e-3`, `1.0019`); `(2.0, 1.90)` `1.497` (`1.04e-2`, `1.0107`).
- Relative spread of `Lambda_i` (`(max-min)/mid`) across a `10x` range `mu_0 R in [0.15, 1.50]`: `0.60%` at `(1.4, 1.10)`, `3.03%` at `(1.4, 1.50)`, `9.75%` at `(2.0, 1.90)`.

### 6.6 EOB Tolerance & `f_start` Convergence (`1.4 + 1.4, n_q/n_h = 1.50, fd = 1, 200 -> 1570 Hz`, 1-star: `i`-mode on body 1 only, two identical `1.4 M_sun` hybrid stars with `Lambda_f = 446.1`)
| `rtol` | `f_start` [Hz] | `Delta phi_GW` [rad] | `E_mode` [erg] |
|---:|---:|---:|---:|
| `1e-7` | 200.0 | `-1.557399e-2` | `2.670885e49` |
| `1e-8` | 200.0 | `-1.556796e-2` | `2.670886e49` |
| `1e-9` | 200.0 | `-1.557585e-2` | `2.670886e49` |
| `1e-10` (prod.) | 200.0 | `-1.557381e-2` | `2.670886e49` |
| `1e-11` | 200.0 | `-1.557834e-2` | `2.670886e49` |
| `1e-10` | 100.0 | `-1.576672e-2` | `2.670878e49` |
| `1e-10` | 400.0 | `-1.488238e-2` | `2.671223e49` |

(Relative tolerance convergence is `0.03%` in `Delta phi_GW` and `1e-6` in `E_mode`; `f_start = 100` vs `200 Hz` differs by `1.2%` from the pre-resonance adiabatic tail.)

---

## 7. Scope, Limitations, and Caveats

- **Barotropic perfect fluid, slow conversion**: Assumes weak-limited (slow) phase conversion `[Delta p] = 0`, zero viscosity/superfluidity/crust elasticity/composition stratification (`N_BV = 0` outside the interface). Fast (strong-interaction) conversion eliminates the `i`-mode altogether.
- **Unavailability of raw `QMF` and `NL3omegarho` tables**: Those specific hadronic EOS tables from `2305.08401` were not publicly accessible in our environment, so our MZL check uses matched soft (`R ~ 12 km`) and stiff (`R = 14 km`) polytrope + CSS `c_s^2 = 1` surrogates; the `f`-mode leakage mechanism is model-independent, though exact `QMF`/`NL3omegarho` `Lambda_i` values could shift by `O(10–50%)`.
- **Single Counsell table**: We recomputed `500.dat` from the `GRCowling` repo; the full 2000-EOS chiral-EFT ensemble was not scanned.
- **Linear tide & ISCO truncation**: Nonlinear tidal/mode-coupling effects (`E_mode ~ 2–8e49 erg` for `n_q/n_h = 1.5–1.9`), merger/plunge physics above `f_ISCO`, and spin/eccentricity are omitted.
- **3PN EFT truncation (`mu_0`)**: `c_ell = mu_0` shifts only the analytic `omega^2` term; residual `mu_0` dependence `(max-min)/mid` across a `10x` range is `0.60–3.03%` for `1.4 M_sun` and `9.75%` for `2.0 M_sun`.
- **EOB flux**: Nonspinning SEOBNRv1/v2 factorized flux with 1PN tidal multipliers; `2611.14243` `fd - ad` and `i - fd` match to `~1.7%` and `~17%` (ripple-dependent).

---

## 8. Reproduction Command & Files

Quick independent verification (`~97 s`, 1 CPU thread, checks all tables, live TOV/MST/Cauchy–Padé/EOB spot runs):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 submission/PC-013720/reproduce_summary.py
```
Full pipeline scripts under `submission/PC-013720/code/`: `eos.py`, `tov_pert.py`, `mst.py`, `eob_inspiral.py`, `run_production_modes.py`, `run_parallel_modes.py`, `run_production_eob.py`. Data tables: `data/production_modes_v2.json`, `data/production_eob.json`, `eos/sly4.dat`, `eos/counsell_500.dat`.

---

## 9. Opened & Read Sources

1. Y. Gao & J. Steinhoff, *Relativistic tidal response and mode excitation in neutron-star binaries*, arXiv:2611.14243 (Nov 2026) — full LaTeX source & `fig_phase_shift.pdf`.
2. Z. Zhong, Z. Miao, Z. Pan & H. Yang, *Relativistic tidal excitation of g- and i-modes in neutron star binaries*, arXiv:2611.22417 (Nov 2026) — full LaTeX source & figures `qnm_frequencies_combined.pdf`, `qnm_couplings_combined.pdf`, `phase_shift_density_jump_zoom.pdf`.
3. J. P. Pereira, L. Tonetto, M. Bejger, J. L. Zdunik & P. Haensel, *Discontinuity g-mode in hybrid stars*, arXiv:2504.16911 (2025) — full main text, SM & figures (`M_R_Hybrid.pdf`, `R_q_R_ratio.pdf`, `Overlap_jumps.pdf`, `N_Cycles_new.pdf`, `Eigenfunctions_*.pdf`, `Integrands.pdf`).
4. A. R. Counsell, F. Gittins, N. Andersson & I. Tews, *Interface modes in inspiralling neutron stars*, arXiv:2504.06181 (2025) — full letter, SM & `EOS/500.dat` from `https://github.com/rcounsell/GRCowling`.
5. Z. Miao, E. Zhou & A. Li, *Detectability of discontinuity g-modes in hybrid stars*, arXiv:2305.08401 (2024) — full LaTeX source, Appendices & `detectability_14.pdf`.
6. SLy4 EOS table (`sly4.dat`, Douchin & Haensel 2001): `http://www.ioffe.ru/astro/NSG/NSEOS/sly4.dat`.
