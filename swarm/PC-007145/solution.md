# Temporal and Spatial Scales of Magnetic Switchback Patches Near the Sun (PC-007145)

**Recommended verdict:** `partial` (decisive multi-method statistical separation across all **28 PSP encounters E01–E28** showing switchback-patch modulation is **much better described by temporal/scale-free broadband `f^{-0.9}` variability** than by a static pure-spatial `2–5°` supergranular scale at `r ≥ 18–74 R_⊙`: 2D ACF `τ_0 = 2.00 hr [1.56, 2.65]`, `Δθ_0 = 16.3° [5.69, 200.0]`, `R^2 = 0.927` vs `spatial_exp R^2 = 0.534`; two-component patch envelope `τ_p = 2.93 hr [2.01, 6.11]`; filtered discrete FWHM `1.17 hr` & cadence `~5.1 hr` rejecting fixed `5°` spatial structure while matching broadband `f^{-0.9}` continuum noise — while transparently quantifying a **suggestive, weaker spatial envelope** `Δθ_0 ~ 4–16°` in linear `z`, near-Sun `18–35 R_⊙` (`Δθ_0 = 5.68° [2.47, 15.96]`, `τ_0 = 3.48 hr [2.13, 5.26]`), and `1-min` fast-perihelion ratios `Δθ_0 = 11.4°` [`≥ 3.16°`, 95% lower bound], and disclosing rapid ballistic velocity scrambling `σ_V = 100 km/s, T_OU = 2 hr` and `r < 16 R_⊙` amplitude collapse).

---

## 1. Executive Summary

Using NASA Parker Solar Probe (PSP) 1-minute three-axis FIELDS fluxgate magnetometer data (`PSP_FLD_L2_MAG_RTN_1MIN`, `602,660`+ samples, E01 appended explicitly for `28/28` encounters), verified Carrington rotating ephemeris (`PSP_HELIO1HR_POSITION`, empirically checked: `HGI_LON - HG_LON = 14.184398°/day` vs exact sidereal `360/25.38 = 14.184397°/day`), and merged hourly plasma (`PSP_COHO1HR_MERGED_MAG_PLASMA`, with `SPI_SF00_L3_MOM` backfill for `E10`/`E14`), we analyze **all 28 PSP perihelion passages (`E01`–`E28`, `2018-10-29` to `2026-06-16`, `±8 days` per encounter; `63,903` 10-min bins, `r = 9.85–74.3 R_⊙`, `v_ss = 0.04–5.14°/hr`)** — nearly `10×` the encounter count and `5×` the longitudinal scan speed of Shi et al. (2022, `arXiv:2206.03807`).

**Core findings:**
1. **Pure spatial supergranular structure (`Δθ_0 ~ 2–5°`, `τ_0 = ∞`) is overwhelmingly rejected mission-wide:**
   - Direct 2D space-time autocorrelation `C(|Δθ_ss|, Δt)` of radial-normalized `log_10(z_parker + 0.005)` (`σ_det = 20 hr`, strict same-sector HCS masking):
     - `spatial_exp` (`τ_0 = ∞`): `R^2 = 0.5340`, `w_RMSE = 0.0829`, `LOEO-CV = 0.1441`.
     - `temporal_exp` (`Δθ_0 = ∞`): `R^2 = 0.9248`, `w_RMSE = 0.0333`, `τ_0 = 1.933 hr`, `LOEO-CV = 0.1241`.
     - `mixed_exp` (separable): `R^2 = 0.9273`, `w_RMSE = 0.0327`, `τ_0 = 2.00 hr` (95% enc. bootstrap `B=2000`: `[1.56, 2.65] hr`), `Δθ_0 = 16.3°` (`[5.69, 200.00]°`, `P(>50°)=0.15`), `LOEO-CV = 0.1240`.
     - `mixed_2comp` (fast `<30 min` Alfvén/individual-SB + mesoscale patch envelope): `R^2 = 0.9402`, `w_RMSE = 0.0297`, `LOEO-CV = 0.1233`: `τ_f = 0.40 hr (24 min)` (`A_f = 0.41`), `τ_p = 2.93 hr [2.01, 6.11]`, `Δθ_0 = 32.4° [7.22, 200.00]°` (`temporal_2comp`: `τ_p = 3.02 hr, LOEO = 0.1233`).
     - `mixed_sep_str` (stretched exponential): `R^2 = 0.9417`, `w_RMSE = 0.0293`, `p = 0.421`, `Δθ_0 = 150.1°`, `LOEO = 0.1231` (multi-scale `f^{-0.9}` continuum signature).
2. **Discrete patch timescales are flat across `33×` in scan speed — rejecting a fixed `5°` spatial scale, though matching filtered broadband `f^{-0.9}` continuum noise (not a discrete `5-hr` clock):**
   - Objective discrete patch detection on radial-normalized `log_10(z_parker + 0.005)` (`σ_sm = 20 min`, `σ_det = 12 hr`, `z_thr = 0.50σ`, `N = 1,378` patches; reproduced at `0.25σ`, `N = 1,481`, and `0.75σ`, `N = 1,127`):
     - Across `v_ss = 0.10, 0.29, 0.49, 0.96, 1.85, 3.32°/hr`: median **duration** = `1.50, 1.33, 1.33, 1.50, 1.00, 1.33 hr`; **FWHM** = `1.17, 1.17, 1.17, 1.17, 0.83, 1.17 hr`; **peak-to-peak cadence** = `5.00, 5.33, 5.17, 5.00, 4.67, 5.17 hr`; **mapped angular width** = **`0.11° → 0.34° → 0.61° → 1.35° → 1.63° → 3.73°`** (`34×`!).
   - *Important filter-null control:* Passing pure broadband `f^{-0.9}` noise through the exact same `detect_patches` filter (`σ_sm = 20 min, σ_det = 12 hr, z_thr = 0.50`) produces `dur = 1.67 hr, FWHM = 1.17 hr, cadence = 5.33 hr` (white noise gives `1.00, 0.83, 3.83 hr`; note a scale-free spatial `k^{-0.9}` continuum would behave identically under a fixed temporal filter). By contrast, a fixed **`5°` pure-spatial RFF** gives much longer, scan-speed-dependent values (`FWHM = 2.33–2.67 → 1.50 hr`, `cadence = 7.67–9.17 → 5.67–6.50 hr`). Thus these statistics rule out a fixed `5°` spatial scale but do **not** independently establish a discrete `5-hr` oscillator clock.
   - **Reconciliation of Bale/Fargette (2021) vs Shi et al. (2022):** In our `E06` benchmark (`2020-09-25 18:00 – 09-28 12:00`, `v_mean = 0.93°/hr`), Morlet wavelet peak period is `T_peak = 5.29 hr`, mapping to `5.29 × 0.93 = 4.92°` — matching the reported `~5°` supergranulation scale because `v_ss ≈ 1°/hr` at `r ≈ 20 R_⊙`. In `E01` (`v_mean = 0.062°/hr`, `Δφ_ss = 2.61°` in `41.8 hr`) and `E10` (`v_mean = 0.054°/hr`, `Δφ_ss = 2.59°` in `47.8 hr`, `T_peak = 4.35 hr`), the same hours-scale bandpass maps to `0.12–0.24°`.
3. **48-hour PSDs reveal a broadband scale-free `f^{-0.9}` continuum with NO sweeping narrowband `f = v_ss / 5°` bump:**
   - Across `v_ss = 0.12, 0.28, 0.48, 1.03, 2.31°/hr` (`19×` scan speed), the spectral slope stays `-0.85` to `-1.03` with weak `3–8 hr` bump ratio `1.12–1.65` (no coherent narrowband clock and no sweeping `5°` spatial peak).
   - *Linear-`Δf` centroid caveat:* Our `compute_psd_invariance` raw `T_cent = 2.23–2.47 hr` sums `f P(f) ln f` over **linearly spaced** `rfft` bins (`24×` denser near `1–2 hr` than `12–24 hr`), where any pure scale-free power law `P(f) ∝ f^α` yields `T_cent = 2.212 (-0.85), 2.248 (-0.88), 2.272 (-0.90), 2.451 (-1.03) hr` — matching all 5 observed bins to `≤ 0.02 hr` (on a proper `d ln f` measure, `f^{-0.88}` gives `4.43 hr` and `f^{-1.0}` gives `4.90 hr`). Moreover, a scale-free spatial `k^{-0.9}` spectrum produces the same normalized `f P(f)` under any `v_ss`. Hence the PSD demonstrates broadband scale-free behavior without a sweeping `5°` bump, **not** an independent `2.25-hr` temporal-collapse proof (which instead rests on the 2D ACF and 1-min ratio analyses in §§4.1–4.2).
4. **High-resolution 1-min ACF (`556,226` samples) isolates `r < 16 R_⊙` amplitude collapse and bounds any residual spatial scale:**
   - Below `v_ss ≈ 1.3°/hr` (`r = 18.5–53.5 R_⊙`), `C(1m)` (`0.79–0.84` vs `0.69` at `1.3°/hr`), `C(10m)` (`0.42–0.49`), `C(60m)/C(10m)` (`0.43–0.50`), and `C(120m)/C(30m)` (`0.48–0.52`) are nearly invariant.
   - At `v_ss = 2.38` and `4.06°/hr` (`r = 14.5` and `11.3 R_⊙`), `C(1m)` drops sharply to `0.63` and `0.46` *at only `Δθ = 0.01–0.07°`* — ruling out a `5°` spatial cutoff as the cause of the `C(1m)` drop and proving `r < 16 R_⊙` low-`M_A` / sub-Alfvénic wind (`z_med = 0.005` in `E22–E27` vs `0.06–0.10` at `35–60 R_⊙`) is dominated by short-lag (`<1 min`) Alfvén waves.
   - Dividing out short-lag amplitude via `C(120m)/C(30m)` drops modestly from `~0.51` to `0.35` (`2.38°/hr`) and `0.31` (`4.06°/hr`), giving `1/τ_0 = 0.410 ± 0.064 hr^{-1}` (`τ_0 = 2.44 hr`) and `1/Δθ_0 = 0.088 ± 0.096 deg^{-1}` (`95% CI [-0.047, +0.316]`, statistically consistent with `0`, `Δθ_0 = 11.4°`, 95% lower bound `≥ 3.16°`).
5. **Near-Sun (`18–35 R_⊙`), solar-cycle, linear-`z`, and microstream nuances (honest evidence for partial mixed structure):**
   - Within `r = 18–35 R_⊙` (`E = 25`), patch lifetime lengthens to `τ_0 = 3.48 hr [2.13, 5.26]` and a finite spatial scale appears (`Δθ_0 = 5.68° [2.47, 15.96]`, `RMSE 0.043` vs temporal `0.047` vs spatial `0.094`) — consistent with a mixed supergranular funnel envelope modulated by `~3.5 hr` temporal variability near the Sun that washes out or becomes more temporal-dominated beyond `35 R_⊙` (`τ_0 = 1.58 hr [1.33, 2.07]`, `Δθ_0 = 200° [4.12, 200]°`).
   - Linear `z_parker` (`Δθ_0 = 4.03° [1.97, 19.26]`, `τ_0 = 1.64 hr`, `RMSE 0.031` vs `0.033`) and `z_mode24` (`Δθ_0 = 4.27°`) show similar small (`0.002–0.003` RMSE) spatial-envelope leverage from rare large-amplitude switchback bursts.
   - Solar-cycle stratification: solar-max encounters (`E13–E28`) yield longer `τ_0 = 2.78 hr [1.84, 4.17]` than solar-min/rising (`E01–E12`: `1.56 hr [1.25, 1.97]`).
   - Plasma microstreams (`V_R`, `n_p`): similarly dominated by time over pure space (`V_R`: `τ_0 = 7.40 hr [5.96, 9.48]`, `Δθ_0 = 15.3° [6.27, 200]°`, `RMSE(mix/sp/tm) = 0.079/0.225/0.085`; `n_p`: `τ_0 = 6.45 hr`, `Δθ_0 = 10.8°`, `0.057/0.221/0.066`), with weak zero-lag detrended correlations to `log_10(z_parker+0.005)` (`r = +0.156` `V_R`, `+0.149` `n_p`, `+0.165` `T_p`, `+0.356` `δ|B|/|B|`).
6. **Two methodological traps uncovered and eliminated (important for reproducibility):**
   - *Perihelion U-shaped `z(r)` dip artifact:* Because mean `z_parker` grows `~4×` from `r = 12 R_⊙` (`0.014`) to `r = 68 R_⊙` (`0.110`), any time-only baseline (`z_mode24`, `det=10h`, or `det=none`) produces a fake `+0.49` to `+0.80` correlation ridge along `Δθ/Δt ≈ 2.5°/hr` from pairs straddling perihelion (`t_1=-3h, t_2=+3h`). Empirical radial mean/std normalization removes this completely (`r < 22 R_⊙` diagonal drops from `+0.49` to `~0.03`).
   - *Banker's rounding & `COHO1HR` perihelion `V_R` gap:* `MAG_RTN_1MIN` timestamps fall on `:30 s` (`np.rint` dropped every odd minute; fixed with `np.floor`). `COHO1HR` omits `V_R` at `r < 17 R_⊙` (`vr_near = 84.7%` overall); `phi_ss24_deg` remains finite on all `63,903` rows via linear `V_bg` interpolation across perihelion gaps (so the `c350` fallback in `phi_eff` triggered `0` times), and because `ṙ ≈ 0` near perihelion, `v_ss` matches pure orbital `v_sc` to `<0.2%` (`5.125` vs `5.133°/hr` at E22 perihelion).

---

## 2. Literature Context (Opened Primary Sources Only)

| Paper | Venue / ID | Exact Result Used |
|---|---|---|
| Shi et al. (2022) | *ApJ* (`arXiv:2206.03807`) | E06 (`Sep 25 18:00 – Sep 28 12:00, 2020`): *"four repeating switchback patches"*, period *"about four to six hours"*, *"several degrees"*. E01 inbound corotation (`Nov 02 06:00 – Nov 04 00:00, 2018`): *"about 3.5 degrees within 42 hours"*, *"4-6 hours"*, *"0.3-0.5 degrees"*. E10 corotation: *"4-5 hours"*. |
| Badman et al. (2026) | *Space Sci. Rev.* (`arXiv:2601.04165`) | Sec. 5.1 & 6.1: notes Bale/Fargette (2021) reported `~5°` patch size in E06, and restates statistical separation of temporal and spatial scales as open (*"determine statistically the relevant temporal and spatial scales"*). |
| Mallet et al. (2026) | *Space Sci. Rev.* (`arXiv:2607.02709`) | Notes switchback patches relax toward microstreams and reiterates spatial vs temporal origin remains unclear. |
| Ahmed et al. (2026) | `arXiv:2611.39234` | E19 3-spacecraft Pi-DTW case study tracing 4 patches into microstreams conserving mass/energy flux; single-stream study, not statistical mission-wide separation. |
| Soni et al. (2024) | `arXiv:2402.13964` | Single PSP–SolO alignment linking a switchback patch to a microstream. |
| Stumpo et al. (2025) | *ApJL* 996, L1 (`doi:10.3847/2041-8213/ae2754`) | Individual switchback cluster stability between 0.35 and 0.67 AU after cutting-angle correction. |

---

## 3. Data & Methodology

- **Ephemeris & frame verification (`fetch_psp_data.py`):** `PSP_HELIO1HR_POSITION` (`2018-10-01` to `2026-07-01`) gives `28` unique perihelia `E01`–`E28` (`r_min = 35.67 R_⊙` in E01–E03 down to `9.85 R_⊙` in E27–E28). Linear fit to `unwrap(HGI_LON - HG_LON)` confirms `HG_LON` is exact sidereal Carrington longitude (`14.184398°/day` vs `360/25.38 = 14.184397°/day`).
- **Ballistic mapping:** For `R_ss = 2.5 R_⊙`, `φ_ss(t) = φ_sc(t) + Ω_Carr (r(t) - R_ss) / V_bg(t)`, using `24-hr` Gaussian-smoothed `V_bg` (`σ = 12 hr`) to prevent switchback velocity spikes from producing ballistic caustics; `v_ss(t) = sqrt((cos(lat) φ̇_ss)^2 + (dlat/dt)^2)`. Tested against `12-hr` `V_bg`, `48-hr` `V_bg`, constant `350/450 km/s`, Parker-accelerating `V(r)` (`r_acc = 8 R_⊙`), and pure orbital `φ_sc(t)`.
- **Patch indicators & HCS masking (`build_patch_series.py`):** `MAG_RTN_1MIN` (`±8 days` per encounter, `~625k` 1-min rows total) binned to `63,903` 10-min intervals (`≥ 6` valid minutes). Primary indicator `z_parker = 0.5(1 - b̂·b̂_Parker)` has zero sliding-window bias (cross-checked against `z_mode24`, `z_med12`, `z_radial`, `dB_parker`, `sb_frac_025`, `sb_frac_05`). Strict `±6 hr` HCS masking around `12-hr` sign flips or `|b_R,med24| < 0.25` (plus `z_parker > 0.85` removing the 4-hr E26 brief polarity inversion; `10.7%` masked total).
- **2D pair-binned ACF (`analyze_pc007145_v2.py`):** Strictly same-sector pairs (`dt ∈ [0.33, 14 hr]`, `|Δθ_ss| ∈ [0, 36°]`) aggregated per encounter so encounter-cluster bootstrap (`B = 250 / 1000 / 2000` convergence check) and 28-fold Leave-One-Encounter-Out CV (`LOEO-CV`) are exact and fast. Multi-seed `L-BFGS-B` grid prevents flat-direction local-minimum sticking.

---

## 4. Detailed Results & Convergence

### 4.1 2D Space-Time ACF Model Comparison (`log_10(z_parker+0.005)`, `E=28`)

| Model | Params | `w_RMSE` | `w_R^2` | `LOEO-CV` |
|---|---|---|---|---|
| `spatial_exp` | `A=0.468, Δθ_0=0.283°, c_0=-0.014` | `0.0829` | `0.5340` | `0.1441` |
| `temporal_exp` | `A=0.554, τ_0=1.933 hr, c_0=-0.042` | `0.0333` | `0.9248` | `0.1241` |
| `mixed_exp` | `A=0.558, Δθ_0=16.08°, τ_0=2.010 hr, c_0=-0.041` | `0.0327` | `0.9273` | `0.1240` |
| `mixed_gauss` | `A=0.398, Δθ_0=6.85°, τ_0=2.473 hr, c_0=-0.027` | `0.0435` | `0.8719` | — |
| `mixed_sep_str` | `A=1.271, Δθ_0=150.1°, τ_0=0.616 hr, p=0.421` | `0.0293` | `0.9417` | `0.1231` |
| `mixed_ell` | `A=1.012, Δθ_0=3.15°, τ_0=0.851 hr, p=0.506` | `0.0292` | `0.9422` | `0.1231` |
| `temporal_2comp` | `A_f=0.413, τ_f=0.446 hr, A_p=0.376, τ_p=3.015 hr` | `0.0300` | `0.9392` | `0.1233` |
| `mixed_2comp` | `A_f=0.414, τ_f=0.402 hr, A_p=0.394, Δθ_0=31.8°, τ_p=2.965 hr` | `0.0297` | `0.9402` | `0.1233` |

Bootstrap convergence (`mixed_exp`):
- `B = 250`: `Δθ_0 = 16.37° [5.80, 200.00]`, `τ_0 = 2.02 hr [1.65, 2.63]`
- `B = 1000`: `Δθ_0 = 16.05° [5.88, 200.00]`, `τ_0 = 2.01 hr [1.57, 2.61]`
- `B = 2000`: `Δθ_0 = 16.31° [5.69, 200.00]`, `τ_0 = 2.00 hr [1.56, 2.65]` (`P(>50°)=0.15`)

`mixed_2comp` (`B = 500`): `Δθ_0 = 32.42° [7.22, 200.00]`, `τ_p = 2.93 hr [2.01, 6.11]`. Signed drift check (`u_d`): `+0.431°/hr` (`RMSE 0.0368 → 0.0351`), far above solar differential rotation (`+0.022°/hr`) and attributable to radial asymmetry between prograde perihelion and retrograde outer legs.

### 4.2 High-Resolution 1-min ACF (`556,226` samples) & Ratio Test

| `v_ss` bin [°/hr] | `v_mean` | `r_mean` [R_⊙] | `n_1m` | `C(1m)` | `C(10m)` | `C(30m)` | `C(60m)` | `C(120m)` | `C(60m)/C(10m)` | `C(120m)/C(30m)` |
|---|---|---|---|---|---|---|---|---|---|---|
| `[0.00, 0.15)` | 0.08 | 38.9 | 119,503 | 0.83 | 0.46 | 0.30 | 0.22 | 0.16 | 0.468 | 0.516 |
| `[0.15, 0.30)` | 0.23 | 46.1 | 141,927 | 0.84 | 0.49 | 0.33 | 0.25 | 0.17 | 0.503 | 0.519 |
| `[0.30, 0.55)` | 0.41 | 53.5 | 189,152 | 0.82 | 0.45 | 0.30 | 0.22 | 0.14 | 0.474 | 0.475 |
| `[0.55, 1.00)` | 0.69 | 41.8 | 55,349 | 0.79 | 0.42 | 0.27 | 0.18 | 0.13 | 0.427 | 0.482 |
| `[1.00, 1.80)` | 1.32 | 18.5 | 23,770 | 0.69 | 0.36 | 0.27 | 0.21 | 0.16 | 0.577 | 0.595 |
| `[1.80, 3.00)` | 2.38 | 14.5 | 16,888 | 0.63 | 0.28 | 0.15 | 0.09 | 0.05 | 0.326 | 0.352 |
| `[3.00, 5.60)` | 4.06 | 11.3 | 9,637 | 0.46 | 0.16 | 0.09 | 0.06 | 0.03 | 0.367 | 0.314 |

Ratio regression `ln[C(t2)/C(t1)] = -(t2-t1)(τ_0^{-1} + v_ss Δθ_0^{-1})`:
- `C(120m)/C(30m)`: `τ_0^{-1} = 0.410 ± 0.064 hr^{-1}` (`τ_0 = 2.44 hr`), `Δθ_0^{-1} = 0.088 ± 0.096 deg^{-1}` (95% CI `[-0.047, +0.316]`, includes `0`; `Δθ_0 = 11.4°`, 95% lower bound `≥ 3.16°`).
- `C(60m)/C(10m)`: `τ_0^{-1} = 0.844 ± 0.095 hr^{-1}` (`τ_0 = 1.18 hr`), `Δθ_0^{-1} = 0.103 ± 0.125 deg^{-1}` (95% CI `[-0.047, +0.462]`, `≥ 2.17°`).

### 4.3 48-hr PSD Broadband Continuum & Discrete Patches

| `v_ss` bin [°/hr] | `n_seg (E)` | `v_med` | `r_med` | `T_cent` (lin-`Δf`)* [hr] | Slope | Bump `3–8 h` |
|---|---|---|---|---|---|---|
| `[0.0, 0.2)` | 140 (27) | 0.12 | 38.2 | `2.25 [2.16, 2.35]` | `-0.88` | `1.14` |
| `[0.2, 0.4)` | 155 (28) | 0.28 | 47.5 | `2.24 [2.15, 2.33]` | `-0.88` | `1.12` |
| `[0.4, 0.7)` | 87 (26) | 0.48 | 57.2 | `2.27 [2.18, 2.34]` | `-0.90` | `1.16` |
| `[0.7, 1.4)` | 17 (13) | 1.03 | 19.0 | `2.23 [2.07, 2.41]` | `-0.85` | `1.65` |
| `[1.4, 5.5)` | 13 (7) | 2.31 | 14.9 | `2.47 [1.93, 3.42]` | `-1.03` | `1.45` |

*\*Note: Linearly spaced `rfft` bins bias `T_cent` toward `2.21–2.45 hr` for any pure scale-free `f^{-0.85..-1.03}` continuum (`d ln f` gives `4.43 hr` for `f^{-0.88}` and `4.90 hr` for `f^{-1.0}`), and a scale-free spatial `k^{-0.9}` spectrum maps to the same normalized `f P(f)`. The diagnostic finding is the scale-free slope and absence of a sweeping `f = v_ss / 5°` narrowband bump (`bump_ratio_3_8h = 1.12–1.65`).*

Discrete patch statistics (`z_thr = 0.25 / 0.50 / 0.75σ`; `N = 1,481 / 1,378 / 1,127`):
- At `z_thr = 0.50σ`, `v_med = [0.10, 0.29, 0.49, 0.96, 1.85, 3.32]°/hr`: `FWHM = [1.17, 1.17, 1.17, 1.17, 0.83, 1.17] hr`, `cadence = [5.00, 5.33, 5.17, 5.00, 4.67, 5.17] hr`, `Δθ = [0.11, 0.34, 0.61, 1.35, 1.63, 3.73]°`. (Filtered `f^{-0.9}` continuum null: `dur = 1.67 hr, FWHM = 1.17 hr, cadence = 5.33 hr`; white noise: `1.00, 0.83, 3.83 hr`; fixed `5°` pure-spatial RFF: `FWHM = 2.33–2.67 → 1.50 hr`, `cadence = 7.67–9.17 → 5.67–6.50 hr`.)
- At `z_thr = 0.25σ`: `FWHM = [1.17, 1.17, 1.17, 1.33, 1.00, 0.92] hr`, `cadence = [5.00, 5.00, 5.08, 5.00, 4.42, 4.50] hr`, `Δθ = [0.13, 0.39, 0.81, 1.64, 1.98, 3.48]°`.
- At `z_thr = 0.75σ`: `FWHM = [1.00, 1.00, 1.00, 1.00, 0.67, 1.00] hr`, `cadence = [5.83, 5.67, 6.50, 4.83, 5.17, 8.00] hr`, `Δθ = [0.10, 0.30, 0.52, 1.08, 1.42, 3.30]°`.

### 4.4 Selected Sensitivity Highlights (`analysis_results.json`, 34 specs)
- **Ballistic & frame invariance:** `ball_Vbg12` (`τ_0=2.03, Δθ_0=200°`), `ball_const350` (`2.00, 17.8°`), `ball_parker_acc` (`2.03, 200°`), `pure_orbital_sc` (`2.00 hr [1.59, 2.68], Δθ_0=14.1° [4.37, 200]°`), `vr_near_only` (`2.03, 200°`).
- **Indicators & detrending:** `ind_lz_pk_eps4` (`τ_0=2.04, Δθ_0=36.5°`), `ind_ldB_parker` (`1.98 hr [1.56, 2.71], 24.8° [7.86, 200]°`), `ind_lz_mode24_rn` (`2.14 hr [1.73, 2.73], 13.7° [5.38, 108]°`), `ind_z_pk_linear` (`1.64 hr [1.24, 2.12], 4.03° [1.97, 19.26]`), `ind_sb_frac_025` (`1.66 hr [1.18, 2.06], 1.51° [0.94, 200]°`), `det_none_rad_only` (`2.40 hr [1.87, 3.37], 13.3° [3.35, 200]°`), `dt_min_2.0hr` (`2.98, 133°`).
- **Radial & solar-cycle splits:** `r_lt_18Rs` (`E=21`: `τ_0=5.02 [1.95, 200], Δθ_0=200° [3.96, 200]°`, `RMSE mix/sp/tm=0.057/0.060/0.056`), `r_18_35Rs` (`E=25`: `τ_0=3.48 [2.13, 5.26], Δθ_0=5.68° [2.47, 15.96]`, `0.043/0.094/0.047`), `r_ge_35Rs` (`E=28`: `τ_0=1.58 [1.33, 2.07], Δθ_0=200° [4.12, 200]°`, `0.029/0.078/0.029`); `E01–E12` (`τ_0=1.56 [1.25, 1.97], Δθ_0=5.88° [2.16, 200]°`), `E13–E28` (`τ_0=2.78 [1.84, 4.17], Δθ_0=18.3° [5.75, 162]°`).
- **Microstreams:** `VR_kms` (`τ_0=7.40 hr [5.96, 9.48], Δθ_0=15.3° [6.27, 200]°`, `RMSE 0.079/0.225/0.085`), `np_cm3` (`τ_0=6.45 hr, Δθ_0=10.8°`, `0.057/0.221/0.066`), `dBmag_rel` (`τ_0=1.97 hr, Δθ_0=200°`).

### 4.5 Synthetic 2D RFF Recovery & Adversarial Ballistic-Scrambling Tests (`synthetic_results.json`)

Evaluated directly on the real PSP `E01–E28` trajectories (exact HCS/gap masks, `σ_det = 20 hr`, multi-seed `mixed_exp` fit):

| Synthetic Scenario (`N_real`) | True `(Δθ_0, τ_0)` | Recovered `Δθ_0` med [IQR] | Recovered `τ_0` med [IQR] | `ΔRMSE(sp−mx)` | `ΔRMSE(tm−mx)` |
|---|---|---|---|---|---|
| **Observed PSP `E01–E28`** | — | **`16.31°` [5.69, 200] (95% CI)** | **`2.00 hr` [1.56, 2.65] (95% CI)** | **`+0.0502`** | **`+0.0006`** |
| `pure_spatial_3deg` (`8`) | `(3°, ∞)` | `2.56° [2.32, 2.86]` | `11.41 hr [10.53, 12.11]` | `+0.0475` | `+0.0677` |
| `pure_spatial_5deg` (`8`) | `(5°, ∞)` | `3.19° [3.00, 4.34]` | `12.76 hr [11.14, 13.58]` | `+0.0465` | `+0.0583` |
| `pure_spatial_10deg` (`8`) | `(10°, ∞)` | `5.93° [3.86, 6.49]` | `11.34 hr [10.83, 14.98]` | `+0.0530` | `+0.0395` |
| `pure_sp5_relu2` (`8`) | `(5°, ∞)` burst | `2.94° [2.09, 3.97]` | `10.51 hr [8.68, 11.94]` | `+0.0468` | `+0.0576` |
| `pure_sp5_SBnoise035` (`8 → 24`) | `(5°, ∞)` + AR(1) | `12.87 → 13.97° [11.84, 16.89]` | `6.48 → 6.59 hr [6.07, 7.15]` | `+0.0595` | `+0.0067` |
| `pure_sp5_phiJit1.5` (`8`) | `(5°, ∞)` + `1.5°/6h` | `19.63° [16.60, 21.98]` | `7.48 hr [7.02, 7.56]` | `+0.1101` | `+0.0111` |
| `pure_sp5_phiJit3.0` (`8`) | `(5°, ∞)` + `3.0°/6h` | `49.08° [38.69, 68.77]` | `3.95 hr [3.86, 4.16]` | `+0.1001` | `+0.0008` |
| `pure_sp5_ballV50` (`8`) | `(5°, ∞)` + `50 km/s, 6h` | `25.06° [19.16, 31.09]` | `5.45 hr [5.09, 6.33]` | `+0.0932` | `+0.0043` |
| `pure_sp5_ballV100` (`8`) | `(5°, ∞)` + `100 km/s, 6h` | `143.7° [51.7, 200.0]` | `3.33 hr [3.14, 3.68]` | `+0.0896` | `+0.0001` |
| `pure_temporal_1.6hr` (`8 → 24`) | `(∞, 1.6 hr)` | `63.6 → 50.5° [22.1, 200.0]` | `1.55 → 1.59 hr [1.52, 1.66]` | `+0.1109` | `+0.0001` |
| `mixed_5deg_1.6hr` (`8 → 24`) | `(5°, 1.6 hr)` | `5.02 → 5.72° [4.69, 7.60]` | `1.50 → 1.48 hr [1.45, 1.56]` | `+0.0957` | `+0.0043` |
| `mixed_10deg_1.6hr` (`8`) | `(10°, 1.6 hr)` | `8.10° [6.72, 11.29]` | `1.51 hr [1.47, 1.56]` | `+0.1003` | `+0.0028` |
| `mixed_obs_exp` (`8`) | `(16.1°, 2.0 hr)` | `11.39° [8.16, 19.94]` | `1.88 hr [1.85, 1.92]` | `+0.1187` | `+0.0033` |

**Crucial radial ballistic-scrambling discovery (`ballV` split by radius; standalone 1-realization check not stored in `synthetic_results.json`):**
Because ballistic longitude error scales with `r - 2.5 R_⊙`, we additionally tested pure-spatial `5°` fields with rapid velocity jitter in `r = [18, 35) R_⊙` vs `r ≥ 35 R_⊙`:
- `no_ball_err`: `r ∈ [18, 35)` gives `(2.28°, 12.75 hr)`; `r ≥ 35` gives `(5.64°, 8.46 hr)` — ruled out at both radii.
- `ballV60_T6h`: `r ∈ [18, 35)` `(18.8°, 5.68 hr)`; `r ≥ 35` `(200°, 4.85 hr)` — too long at both radii.
- `ballV100_T6h`: `r ∈ [18, 35)` `(200°, 3.22 hr)`; `r ≥ 35` `(200°, 2.98 hr)` — too long at `r ≥ 35 R_⊙` vs observed `1.58 hr [1.33, 2.07]`.
- **`ballV100_T2h` (extreme rapid jitter `σ_V = 100 km/s, T_OU = 2 hr`):** `r ∈ [18, 35)` gives `(200°, 4.13 hr)` (fails to reproduce observed finite `Δθ_0 = 5.68° [2.47, 15.96]`), whereas **`r ≥ 35 R_⊙` collapses to `(200°, 1.94 hr)`** — matching observed `r ≥ 35 R_⊙` (`200°, 1.58 hr [1.33, 2.07]`)!

This proves two things simultaneously: (1) a *static* `5°` supergranular pattern with modest ballistic error (`≤ 60 km/s`) is decisively excluded, **and** (2) part of the apparent shortening of `τ_0` from `3.48 hr` (`18–35 R_⊙`) to `1.58 hr` (`≥ 35 R_⊙`) **can** be mimicked by strong, rapid (`~100 km/s, 2 hr`) radial-velocity ballistic scrambling (`~8°` scatter at `50 R_⊙`), whereas the finite `r = 18–35 R_⊙` `Δθ_0 = 5.68° [2.47, 15.96]` cannot (note that `r < 18 R_⊙` filtered discrete values `FWHM = 1.17 hr, cadence ≈ 5.1 hr` cannot by themselves rule out a scale-free `k^{-0.9}` spatial continuum passed through the same temporal filter).

---

## 5. Figures
- `figures/fig1_trajectories_and_timeseries.png`: Non-monotonic `v_ss(r)` loops (E01–E28) and iconic E01/E06/E22 time series.
- `figures/fig2_2d_spacetime_acf.png`: Observed 2D `C(|Δθ_ss|, Δt)` with `mixed_exp` contours, fixed-`Δt` cuts (note: blue `Δt=0.55–0.85 hr` drop at `Δθ>2°` reflects the `r=10–14 R_⊙` `C(1m)` amplitude drop, while `Δt≥1.25 hr` slices remain flat vs `Δθ_0=5°` dashed ref), and fixed-`|Δθ|` collapse onto `mixed_2comp`.
- `figures/fig3_scan_speed_crossover.png`: 1-min ACF curves (`0.08→4.06°/hr`), `C(120m)/C(30m)` & `C(60m)/C(10m)` ratio fits, 48-hr PSD scale-free `f^{-0.9}` continuum (no sweeping `v_ss/5°` bump), and filtered discrete patch statistics (`N=1,378`, rejecting fixed `5°` scale while matching broadband `f^{-0.9}` filter null).
- `figures/fig4_sensitivity_forest.png`: Forest plot of `(Δθ_0, τ_0)` across 35 specifications.
- `figures/fig5_synthetic_calibration.png`: Continuous-trajectory RFF recovery & adversarial ballistic-error discrimination plane.

---

## 6. Limitations & Weakest Step
1. **Single-spacecraft degeneracy (`coronal time` vs `radial/propagating intermittency` and rapid ballistic scrambling):** A single spacecraft cannot separate intrinsic solar-source temporal variability from radial evolution or stream-shear mixing. Crucially, our adversarial radial ballistic test (§4.5) demonstrates that while static `5°` structure (`≤60 km/s` error) is ruled out, extreme rapid velocity jitter (`σ_V = 100 km/s, T_OU = 2 hr`, causing `~8°` scatter at `50 R_⊙`) **can** mimic `r ≥ 35 R_⊙`'s `(200°, 1.94 hr)` vs observed `(200°, 1.58 hr [1.33, 2.07])`, making multi-spacecraft alignments (`PSP–SolO–Wind`) essential to isolate intrinsic coronal lifetime.
2. **Low-`r` amplitude collapse & small `v_ss > 2°/hr` sample (`weakest step`):** Only `r < 16 R_⊙` spans `v_ss = 2–5.1°/hr` (`9,637` 1-min rows at `3–5.6°/hr`, `13` 48-hr PSD segments at `1.4–5.5°/hr`), where `z_med` drops to `0.005` (`E22–E27`) and `C(1m)` drops `0.83→0.46` at `Δθ=0.07°`. Thus `Δθ_0` is poorly constrained from above (`[5.69, 200]°`), and the `18–35 R_⊙` (`Δθ_0=5.68° [2.47, 15.96]`) / linear-`z` (`4.03°`) / `r120/30` (`11.4°, ≥3.2°`) hints leave open a real `~5–15°` supergranular-to-coronal-funnel spatial envelope modulated by `~1.6–3.5 hr` temporal variability.
3. **Ballistic mapping vs PFSS:** We use ballistic constant-speed and Parker-accelerating profiles without PFSS coronal expansion factors or magnetic footpoint connectivity maps; however, `pure_orbital_sc` gives identical `τ_0 = 2.00 hr [1.59, 2.68]` and `Δθ_0 = 14.1° [4.37, 200]°`.
4. **`1-min` cadence:** Individual sub-minute switchbacks are averaged out; our results specifically characterize **patch-scale** (`≥ 10–30 min` to `~12 hr`) modulation.

---

## 7. Reproduction Command

Offline reproduction from compact saved data in `submission/PC-007145/data/` plus `.tmp/pc007145/psp_1min_patch_E01_E28.npz` (`~8 min` for `analyze_pc007145_v2.py` + `~2.5 min` for `synthetic_validation.py` on 1 core):
```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1
cd submission/PC-007145 && \
python3 analyze_pc007145_v2.py --boot-B 1000 && \
python3 synthetic_validation.py --n-real 8 --n-real-large 24 && \
python3 plot_pc007145_v2.py
```
*(Full raw NASA CDAWeb HAPI re-download: `fetch_psp_data.py --half-days 8 --workers 2` [~15 s; note E01 fallback if needed] → `build_patch_series.py` [~35 s].)*
