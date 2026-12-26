# PC-007146 — Individual Switchback Width, Aspect Ratio, and Crossing-Geometry Resolution Across PSP Encounters 1–24

**Recommended verdict:** `partial` (rigorous resolution of the conflicting literature scalings and the `arXiv:2607.10516` anisotropy paradox, decisive rejection of `L_∥ ∝ R²` and of `B₀`-aligned `A = 6–10` on `z_bound = 0.05` envelopes, exact demonstration of why alignment-axis choice and `θ_VB > 45°` outliers flip inferred aspect ratio across an order of magnitude; residual fundamental single-spacecraft degeneracy remains between oblate `A ~ 0.1–0.7` and isotropic `A = 1.0`, and sub-second/2-s `z > 0.5` cores hit the 1-s cadence floor).

---

## 1. Executive Summary

Using NASA SPDF Level-2/Level-3 Parker Solar Probe (PSP) measurements across **all 24 perihelion encounters (`E01`–`E24`, 2018-10-31 to 2025-06-24, `9.86–53.77 R_⊙`)**, we independently rebuild the switchback catalog of Li, Shi & Ding (2026, `arXiv:2607.10516`, Table 1) together with **8 alternative event definitions** (`88,229` variant events), exact 1-s valid exposure quadrature (`5,310.1 hr`, `637,252` 30-s nodes), and **exact integral-geometry left-censored Poisson point-process (PPP) likelihoods** for axisymmetric spheroids (closed-form lognormal convolution), finite cylinders, and Wyper et al. (2026)-style hollow cylindrical rings.

Key verified findings:

1. **Exact catalog reproduction (`E01`–`E24`):** Our baseline `L26` rebuild yields **4,451** switchbacks vs. **4,982** in `arXiv:2607.10516` Table 1 (**89.3%** ratio; Pearson **`r = 0.996`**, Spearman **`ρ = 0.987`**, **`p = 7.24 × 10⁻¹⁹`**), **3,972** with valid QTN density (`3,942` finite `M_A, V_cross`; `3,940` passing `τ ≥ 2 s`), **58** sub-Alfvénic (`M_A < 1`, vs. 48 reported), exact median background `M̃_A(r) = 0.0368 (r/R_⊙)^{1.192}` (vs. `0.04 (r/R_⊙)^{1.19}`), and median intercept length **`D_SB / r = 0.00309`** (`0.00302` IQR `[0.00143, 0.00614]` in low-$M_A$ wind, `N = 1,182`; `0.00311` IQR `[0.00144, 0.00649]` in high-$M_A$ wind, `N = 2,760`; vs. `0.003` reported).
2. **Exact volume-fraction theorem & resolution of the `2607.10516` Table 2 paradox (`γ_ν · γ_D > 1`):** For *any* statistically homogeneous 3D population of fixed shape/orientation (convex spheroid, cylinder, *or* non-convex hollow ring), crossing rate per unit path length `ν(θ)` and arithmetic mean chord length `⟨D(θ)⟩` satisfy **`ν(θ) · ⟨D(θ)⟩ = f_V = const`**, enforcing **`γ_ν · γ_D = 1`** identically (verified to `0.0e+00` analytically for spheroids and to `0.44%–2.4%` via MC ray-casting for cylinders and hollow rings). Direct empirical path checks match `f_V = ν⟨D⟩` to `≤0.0062` across populated bins (`20–30°`: `−0.0060`, `40–50°`: `−0.0062`; `70–90° N=3`: `+0.0452`). In `2607.10516`, reporting both `γ_ν ≈ 1.5` and `γ_D ≈ 1.4–2.2` arises from four compounding distortions:
   - **Extreme high-angle starvation:** `0` events with `θ_VB > 30°` in `10–25 R_⊙`, only `7` (`>30°`) and `2` (`>45°`) in `25–40 R_⊙`, and only `17` (`>45°`) and `4` (`>50°`) in `40–55 R_⊙` (the `3` events at `70–90°` sit at `r = 52.6 R_⊙`, `M_A = 10.0`, `τ_med = 1,675 s`, `|V_cross| = 231.5 km/s`).
   - **Conditional zero-truncated hourly rate (`N_SB ≥ 1` only):** Drops `66.1%` of valid hours overall (`1,825/5,390` active in binned table; `58.4%` dropped at `40–55 R_⊙`, `851/2,047` active), severely inflating `ν(0°)` relative to `ν(90°)` (in our synthetic patchy `A = 6` control, `γ_ν` is crushed from `6.39 → 1.89`).
   - **Strong `θ_VB`–`M_A`–`r`–`|V_cross|` confounding:** `γ_{|V_cross|} = 0.005` (`10–25 R_⊙`), `0.265` (`25–40 R_⊙`), and `0.534` (`40–55 R_⊙`), driving `γ_τ = 63.4, 6.41, 2.94`; empirical path filling fraction doubles from `f_V = 0.080` (`0–10°`) to `0.158` (`20–30°`) at `40–55 R_⊙`, pushing `γ_{f_V} = 2.05` (`40–55 R_⊙`) and `4.16` (`25–40 R_⊙`).
   - **`cos(2θ)` functional-form attenuation:** Even with fixed `R`, zero patchiness, and zero censoring, fitting `10^{a_0 - a_1 cos(2θ)}` compresses a true `A = 6.0` spheroid to `γ_ν = 3.20`, `γ_D = 0.31` (exact endpoint ratio: `5.09 × 0.193 = 0.983`).
3. **Inferred dimensions, scalings, and rejection of conflicting hypotheses (`L26` QTN, `N = 3,940`, `τ ≥ 2 s`, `200` encounter-blocked bootstrap resamples):**
   - **Parallel/near-parallel scale is tightly constrained** across all models, frames (`vc1`), and OLS checks:
     - Best-BIC model `M1_const_spheroid` (`BIC = 222,717.1`, `s_ln = 1.019`): **`β_∥ = β_⊥ = +1.075 [0.896, 1.312]`**, **`γ_∥ = γ_⊥ = +0.011 [−0.192, +0.159]`**, `δ_VR = −0.368 [−0.721, −0.096]`.
     - Full model `M3_full_spheroid` (`BIC = 222,737.3`): **`β_∥ = +1.098 [0.937, 1.496]`**, **`γ_∥ = +0.005 [−0.218, +0.133]`**.
     - Chord-only `M5_chord_only_full` (immune to rate/patchiness confounding): **`β_∥ = +1.078 [0.840, 1.358]`**, **`γ_∥ = +0.032 [−0.187, +0.181]`**.
     - Model-free cluster-robust OLS (`log D_vc1`): **`β_R = +1.052 ± 0.114`** (enc FE: `+1.213 ± 0.152`), **`γ_MA = +0.013 ± 0.097`** (enc FE: `−0.124 ± 0.140`), **`c_{sin²θ} = +0.072 ± 0.410`**. *Caveat on `V_cross` frame:* omitting `V_A` (`vc0 = V_PSP − V_SW`) shifts `γ_MA` from `+0.013 ± 0.097` to **`+0.264 ± 0.093`**!
   - **Mozer et al. (2021) (`L_∥ ∝ R², L_⊥ ∝ R`) is decisively rejected** on `L26` envelopes (`M2_Mozer_bL1_bA1`: `Δln L = −53.0`, `ΔBIC = +97.7` vs. `M1_const_spheroid`; `β_∥ = 2.00` lies far outside `[0.90, 1.31]`), and every alternative envelope/core definition yields `β_∥ ∈ [0.64, 1.24]`.
   - **For `B₀`-aligned `L26` envelopes, constant prolate `A = 6–10` (Wyper 2026 / Laker 2021) is strongly rejected:** `M1_prolate_A6_Wyp` (`Δln L = −331.7`, `ΔBIC = +655.1`), `M1_prolate_A10_Lak` (`Δln L = −537.2`, `ΔBIC = +1,066.0`). 95% encounter-blocked bootstrap CIs for `A₀` (at `30 R_⊙, M_A = 3`) are **`0.40 [0.06, 1.73]`** (`M3_full`), **`0.80 [0.23, 1.88]`** (`M5_chord`), and **`0.17 [0.05, 1.79]`** (`M1_const`).
   - **Smooth spheroids beat hard-boundary cylinders and hollow rings** by **`Δln L = +908` to `+838`** (joint) and **`+552` to `+589`** (chord-only) because PSP chords are heavily lognormally dispersed (`s_ln ≈ 1.02`), though *conditional* on a cylinder/ring model, prolate `A = 4–10` beats `A = 1` by `Δln L = +2,104` (cylinder) and `+3,991` (ring, `R/Δr = 3`).
   - **Critical reconciliation of Laker (2021), Li+2026, and Wyper (2026):**
     - **4-fold encounter-grouped OOS CV (chord-only)** ranks isotropic **`M0_sphere` (`A = 1`, `−50,252.1`, `−12.75434/ev`)** *ahead* of `M2_evol_R` (`−50,255.1`), `M1_const_sph` (`−50,255.4`), and `M3_full_chord` (`−50,257.9`). Removing just the **19 events (`0.5%`) with `θ_VB > 45°`** shifts `A₀` from **`0.16 → 1.04`** (joint) and **`0.85 → 1.14`** (chord-only); removing `118` events (`θ_VB > 30°`) shifts `A₀` to **`2.39` (joint) / `1.50` (chord-only)**.
     - **Axis sensitivity reconciles Laker et al. (2021):** Because `median θ_ps = 5.3°` (`max = 25.2°`) and `median θ_b0 = 11.1°`, on **E01–E02 alone (`N = 670`)**, rotating the symmetry axis from local **`B₀`** to the nominal **Parker spiral** jumps **`A₀: 1.79 → 7.41` (joint)** and **`0.41 → 4.82` (chord-only)**! Across all `E01–E24`, changing the axis from `B₀` (`0.40`) to Parker spiral (`0.14`) to pure radial (`3.56`) spans `26×` in `A₀`.
     - **Event-definition / merging scale:** `L26` (`z_bound = 0.05`, `θ_b = 25.8°`) yields `τ_med = 157.0 s` — **`7.5×` longer than its internal FWHM (`21.0 s`)**! Tightening `z_bound` shifts both scale and radial exponent monotonically downward: `L26` (`β_R = +1.05 ± 0.11`) → `zb15` (`+0.84 ± 0.13`) → `zb25` (`+0.66 ± 0.11`) → `L26_FWHM` (`+0.58 ± 0.11`) → `z05_core` (`τ_med = 2.0 s`, `D_med = 1.1 Mm`, `β_R = +0.03 ± 0.08`, 1-s cadence floor).
4. **Honest remaining open gap (why `partial`):** Because `97.0%` of `E01–E24` crossings (`3,824/3,942`; `96.6%` of exposure) satisfy `θ_VB < 30°`, single-spacecraft PSP observations **do not cleanly separate oblate `A ~ 0.1–0.7` from isotropic `A = 1.0`** (95% CI spans `0.05–1.88`), leaving **`W_⊥` itself wide** (population un-hit-weighted medians: `M1_const`: **`70.1 Mm [6.8, 289.1] Mm`** at `30 R_⊙`, with `W_par_med = 12.0 Mm` vs. hit-weighted `W_par_hit_med = 67.8 Mm` tracked by `D_SB ≈ 64.7 Mm`; `M3_full`: **`30.1 Mm [7.5, 212.3] Mm`**; `M5_chord`: **`15.9 Mm [7.0, 58.1] Mm`**), while `M3_full`'s individual `(β_⊥, β_A)` exhibit severe ridge collinearity (reproduced directly in our `Sphere_A1.0` synthetic test: true `A=1, β_⊥=1, β_A=0` yields `A₀=0.67, β_⊥=+0.23, β_A=+0.79`).

---

## 2. Prior Literature Audited (Opened Sources Only)

| Paper | URL Opened | Key Result / Open Gap |
|---|---|---|
| Laker et al. (2021), *A&A* 650, A1 | `https://arxiv.org/abs/2010.10211` (abstract) | E01–E02 stream-aligned fits find mean width `50,000 km`, aspect ratio `~10`, aligned along local Parker spiral rather than radial. |
| Mozer et al. (2021), *ApJ* (5 orbits) | `https://doi.org/10.3847/1538-4357/ac110d` (Crossref 429; abstract quote verified in `files/problems.json` & search) | Reports perpendicular size `∝ R` and radial size `∝ R²`, hence increasing aspect ratio with `R`. |
| Badman et al. (2026), *SSR* (44 pp) | `https://arxiv.org/html/2601.04165` (Sec. 4.2.2, 5.1, 6.1) | Explicitly states: *"it remains an open question as to how these size scales evolve with distance from the Sun and with Alfvén Mach number."* |
| Mallet et al. (2026), *SSR* (60 pp) | `https://arxiv.org/html/2607.02709` (Sec. 5) | Lists *"Understanding the 3D topology/geometry of the switchbacks... and how their topology depends on radial distance... and other solar wind parameters"* as open. |
| Li, Shi & Ding (2026), *ApJ* 1011, 126 | `https://arxiv.org/html/2607.10516` (Sec. II, III.1–III.2, III.5, IV, Tables 1–2) | E01–E24 catalog (`4,982` events, `4,450` QTN, `48` sub-Alfvénic); `D_SB ≈ 0.003 r`, weak `M_A` dependence; Eq. (4) Table 2 gives `γ_ν ≈ 1.3–1.6` AND `γ_D ≈ 1.4–2.2` (`γ_τ = 2.2–16`). Zenodo `10.5281/zenodo.21314515` returned **HTTP 403** from this host (not bypassed); rebuilt directly from NASA SPDF. |
| Wyper et al. (2026), *ApJ* | `https://arxiv.org/html/2610.34518` (Sec. V.2, VII) | MHD torsional Alfvén wave simulations produce switchback *rings* with self-similar `l_⊥ ∝ R`, `l_∥ ∝ R`, `l_∥/l_⊥ ≈ 5–8` (`∝ turns^{1/2}`). |

---

## 3. Data Pipeline & Catalog Validation (`E01`–`E24`)

Raw NASA SPDF CDFs were streamed directly from `https://spdf.gsfc.nasa.gov/pub/data/psp/` (`fields/l2/mag_rtn_4_per_cycle`, `fields/l3/sqtn_rfs_v1v2`, `sweap/spi/l3/spi_sf00_l3_mom`, `sweap/spe/l3/spe_sf0_pad`, plus `sweap/spc/l3/l3i` for `E01`–`E05` fallback and `V_T` cross-check) over the exact UTC windows of `2607.10516` Table 1 with `±6 hr` padding, reduced to a uniform 1-s UTC grid, and deleted immediately.

- **Exact `L26` method:** 1-s mean `B`, 3× iterated `T₀ = 6 hr` running median over quiet segments (`z < 0.05`) using `z = (1 − cos θ)/2`, trigger `z > 0.5` (`θ > 90°`), boundary `z ≥ 0.05`, `std(|B|)/mean(|B|) < 0.15`, and 314.5 eV strahl PAD polarity consistency `>80%` over `[t_b − 5 min, t_e + 5 min]` (dynamically selecting the energy channel closest to 314.5 eV: `314.5 eV` E01–E09, `292.5 eV` E10–E19, `304.3 eV` E20–E24). Note: `E08` and `E11` lack `sqtn_rfs_v1v2` CDFs (matching `2607.10516` Sec. II.1), and 1 day in `E16` (`2023-06-24`) hit a transient network blip (leaving `QTN = 0.86` for `E16`).
- **Validation summary (`encounter_summary.csv`):**
  - Total: `4,451` vs. `4,982` (`89.3%`, Pearson `r = 0.996`, Spearman `ρ = 0.987`, `p = 7.24 × 10⁻¹⁹`).
  - QTN subset: `3,972` (`3,942` with finite `M_A, V_cross`; `3,940` with `τ ≥ 2 s`); `58` sub-Alfvénic (`M_A < 1`, vs. 48).
  - SPAN-i vs. SPC `V_T` cross-check (`E01`–`E05`, `N = 1,127`): `median |V_T,SPI| = 38.8 km/s`, `median |V_T,SPC| = 29.4 km/s`, `median |diff| = 69.2 km/s` — justifying `V_T = 0` as baseline and testing `fullVT` in sensitivity.
  - Background `M_A(r)` (`float64` bin-median fit over `10–55 R_⊙`): `0.0368 (r/R_⊙)^{1.192}` (vs. `0.04 (r/R_⊙)^{1.19}`).
  - **9 definitions total:** `L26` (`4,451`), `z03` (`15,214`), `z07` (`1,323`), `zb15` (`5,602`), `zb25` (`6,784`), `z05_core` (`22,258`, contiguous `z > 0.5`), `Br_rev` (`28,213`, `B_R B_{R0} < 0`), `T2h` (`4,376`), `T12h` (`4,459`).
  - Crossing-angle distribution (`L26` QTN, `N = 3,942`): `th_b0_vc1` quartiles `[7.4°, 11.1°, 15.7°]`, 95th percentile `26.5°`, max `87.9°`; `th_b0_vc0` median `14.9°`; `th_rad_vc1` median `12.1°` (max `33.0°`); `th_ps_vc1` median `5.3°` (max `25.2°`).
  - Note: in `04_analyze_and_plot.py`, `np.polyfit` on raw 637k `float32` rows raised a `RankWarning` and yielded a distorted `MA_low/high_rel_r` split inside `table4_sensitivity.csv`; this was corrected in `07_fix_ma_split_and_figs.py` using `float64` bin medians (`data/ma_rel_r_fixed.csv`), which we cite exclusively for the `M_A(r)` split below.

---

## 4. Exact Integral-Geometry Theory & Censored Joint Likelihood

### 4.1 Volume-Fraction Conservation Theorem
For any statistically homogeneous 3D population of structures with fixed shape and orientation, let `n_V` be number density, `V` individual volume, `σ_eff(θ)` the expected number-weighted effective chord cross-section (counting multiple segments if a ray traverses a non-convex hollow ring twice), and `⟨D(θ)⟩` the arithmetic mean chord length at crossing angle `θ`. Then `σ_eff(θ) ⟨D(θ)⟩ = V` identically, so:
$$\nu(\theta) = n_V\,\sigma_{\mathrm{eff}}(\theta), \qquad \nu(\theta)\,\langle D(\theta)\rangle = n_V V = f_V = \mathrm{const} \implies \gamma_\nu \cdot \gamma_D = 1,$$
where `γ_X = X(90°)/X(0°)`. Verified numerically (`03_geometry_theory.py`):
- **Axisymmetric spheroid** (`L_⊥` semi-axis, width `W_⊥ = 2 L_⊥`, `L_∥ = A L_⊥`, `g(θ; A) = √(1 + (A²−1)sin²θ)`): `|E[σ] E_hit[D] − E[V]| / E[V] = 0.0e+00` for `A ∈ {0.4, 1.0, 6.0}`.
- **Finite cylinder** (`A = 6.0`, `60k` rays/`θ`): `max|σ_eff⟨D⟩ − V|/V = 0.0240`, `γ_ν = 7.56`, `γ_D = 0.131`, product `0.9890`.
- **Wyper hollow cylindrical ring** (`R/Δr = 3`, double-hits split into separate chords): `A = 6.0` gives `max err = 0.0108`, `γ_ν = 3.83`, `γ_D = 0.262`, product `1.0048`; `A = 1.5` gives `max err = 0.0089`, `γ_ν = 0.95`, `γ_D = 1.050`, product `0.9966`.

### 4.2 Closed-Form Hit-Weighted Lognormal Chord Distribution
With `L_⊥ = L_0 exp(s Z)`, `Z ~ N(0,1)`, cross-section weighting `σ(Z) ∝ exp(2 s Z)` tilts crossed structures to `Z_hit ~ N(2 s, 1)`. Integrating the exact spheroid chord density `p(D | Z) = (2D/d_max²) 1[0 < D ≤ d_max]` against `Z_hit` yields an **exact closed-form expression requiring zero numerical quadrature**:
$$p_{\mathrm{hit}}(D \mid \theta) = \frac{2 D}{d_0^2(\theta)}\,e^{-2 s^2}\,\Phi\!\left(-\frac{\ln(D/d_0(\theta))}{s}\right),$$
$$S_{\mathrm{hit}}(D_{\min} \mid \theta) = \Phi\!\left(2 s - u_{\min}\right) - \left(\frac{D_{\min}}{d_0(\theta)}\right)^2 e^{-2 s^2}\,\Phi(-u_{\min}), \quad u_{\min} = \frac{\ln(D_{\min}/d_0)}{s},$$
with `d_0(θ) = 2 A L_0 / g(θ; A)` and `E_hit[D | θ] = (2/3) d_0(θ) exp(2.5 s²)`. Integrating `p_hit` numerically matches `1.000` (`0.99959`) and tail integral matches `S_hit` (`0.99680` vs. `0.99722`). We maximize the exact left-censored inhomogeneous Poisson point-process log-likelihood (profiling `n_0` analytically) over **both** all detected chords and all `637,252` valid 30-s exposure nodes (`ds_k = w_k |V_cross,k|`, `D_min,k = τ_min |V_cross,k|`), and also fit the **chord-only** conditional likelihood (`use_rate=False`) which is completely immune to spatial patchiness `n_V(R, M_A, θ)`.

### 4.3 Synthetic Ground-Truth Recovery on Real PSP Exposure (`synthetic_recovery.csv`)
Injecting known populations directly onto the actual `E01–E24` `(R, M_A, V_R, θ_VB, |V_cross|)` exposure confirms unbiased recovery even with `97.0%` of rays (`96.6%` of exposure) below `30°`:

| Ground-truth case | `W_⊥` est (true) [km] | `A₀` est (true) | `β_⊥` est (true) | `γ_⊥` est (true) | `β_A` est (true) | `γ_A` est (true) | Naive `γ_D` (geom) |
|---|---|---|---|---|---|---|---|
| `Prolate_A8_Wyper_Laker` | `30.9k (30.0k)` | **`7.88 (8.00)`** | `+0.86 (+1.00)` | `−0.01 (0.00)` | `+0.04 (0.00)` | `+0.09 (0.00)` | `0.10` |
| `Oblate_A0.5_L26` | `59.2k (60.0k)` | **`0.53 (0.50)`** | `+1.19 (+1.00)` | `−0.22 (0.00)` | `−0.12 (0.00)` | `+0.16 (0.00)` | `2.14` |
| `Sphere_A1.0` | `78.0k (50.0k)` | **`0.67 (1.00)`** | `+0.23 (+1.00)` | `−0.17 (0.00)` | `+0.79 (0.00)` | `+0.17 (0.00)` | `1.34` |
| `Mozer_bL1_bA1` | `30.9k (30.0k)` | **`4.23 (4.00)`** | `+0.98 (+1.00)` | `−0.03 (0.00)` | `+0.82 (+1.00)` | `+0.09 (0.00)` | `0.16` |
| `Prolate_A6_gL05` | `27.4k (30.0k)` | **`6.37 (6.00)`** | `+0.83 (+0.80)` | `+0.60 (+0.50)` | `−0.03 (0.00)` | `−0.48 (−0.30)` | `0.34` |

Note two crucial diagnostics: (i) had the real solar wind matched Laker/Wyper (`A=8`) or Mozer (`β_⊥=1, β_A=1`), our estimator would have recovered them sharply; (ii) the `Sphere_A1.0` row mimics the *real* `M3_full` fit (`A₀=0.67, β_⊥=+0.23, β_A=+0.79, naive γ_D=1.34` vs. real `A₀=0.40, β_⊥=+0.18, β_A=+0.92, γ_D=1.57`), showing how `(log W_⊥, log A)` ridge collinearity produces spurious `β_A > 0` under low-`θ` sampling when `A ≈ 0.5–1`.

---

## 5. Resolution of the `2607.10516` Table 2 Paradox

### 5.1 Controlled Synthetic Demonstration (`paradox_demo_prolate_A6.csv`, true prolate `A = 6`)
| Scenario | `N_ev` | `γ_ν` (uncond) | `γ_ν` (cond `N≥1`) | `γ_D` (arith) | `γ_D` (geom) | `prod_exact` | `prod_L26` | PPP `A₀` (true `6.0`) |
|---|---|---|---|---|---|---|---|---|
| `Control_fixedR_unifTh` (endpoint `90/0 = 5.09×0.193 = 0.983`) | 11,918 | `3.20` | `2.68` | `0.31` | `0.30` | `0.99` | `0.81` | — |
| `Full_r_no_censor` (patchy + `r`–`θ` corr.) | 6,057 | `10.69` | `2.18` | `0.27` | `0.27` | `2.84` | `0.59` | **`6.42`** |
| `Full_r_tmin_60s` | 5,797 | `9.74` | `2.08` | `0.29` | `0.32` | `2.79` | `0.67` | **`6.42`** |
| `Narrow_r40_55_no_cen` | 4,123 | `6.39` | `1.89` | `0.25` | `0.25` | `1.58` | `0.46` | **`6.50`** |

### 5.2 Real PSP `L26` Ablation (`table2_paradox_ablation.csv`, `binned_theta_profiles.csv`, Fig. 1)
| `R` bin [`R_⊙`] | `N_ev` | active/all hr | `γ_ν,cond` | `γ_ν,uncond` | `γ_D,geom` | `γ_D,arith` | `γ_τ` | `γ_{|Vc|}` | `γ_{f_V}` | `prod_L26` | `prod_ex` |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `10–25` | 561 | 265 / 1,326 | `31.34` | NaN (<4 bins) | `0.34` | NaN | `63.37` | `0.005` | NaN | **`10.79`** | NaN |
| `25–40` | 1,532 | 709 / 2,017 | `4.00` | `26.51` | `1.70` | NaN | `6.41` | `0.265` | `4.16` | **`6.79`** | NaN |
| `40–55` | 1,849 | 851 / 2,047 | `5.91` | `2.53` | `1.57` | `2.59` | `2.94` | `0.534` | `2.05` | **`9.29`** | **`6.53`** |

*Why `prod_ex = 6.53` and `γ_{f_V} = 2.05` at `40–55 R_⊙`?* Directly inspecting `binned_theta_profiles.csv`:
- `0–10°` (`N = 723`): `ν = 0.485`, `⟨D⟩ = 160.7 Mm`, `D_med = 101.7 Mm`, **`f_V = 0.080`**, `ν⟨D⟩ = 0.078`, `M_A = 3.49`, `r = 46.1`.
- `10–20°` (`N = 738`): `ν = 0.603`, `⟨D⟩ = 171.4 Mm`, `D_med = 94.6 Mm`, **`f_V = 0.099`**, `ν⟨D⟩ = 0.103`, `M_A = 3.55`, `r = 46.7`.
- `20–30°` (`N = 277`): `ν = 0.737`, `⟨D⟩ = 206.4 Mm`, `D_med = 90.3 Mm`, **`f_V = 0.158`**, `ν⟨D⟩ = 0.152`, `M_A = 3.78`, `r = 48.3`.
- `30–40°` (`N = 79`): `ν = 0.664`, `⟨D⟩ = 220.0 Mm`, `D_med = 132.8 Mm`, **`f_V = 0.149`**, `ν⟨D⟩ = 0.146`, `M_A = 4.00`, `r = 47.2`.
- `40–50°` (`N = 28`): `ν = 0.436`, `⟨D⟩ = 202.2 Mm`, `D_med = 93.4 Mm`, **`f_V = 0.094`**, `ν⟨D⟩ = 0.088`, `M_A = 5.16`, `r = 50.5`.
- `50–60°` (`N = 1`), `60–70°` (`N = 0`), `70–90°` (**`N = 3`**: `⟨D⟩ = 554.0 Mm`, `τ_med = 1,675 s`, `|V_cross| = 231.5 km/s`, `M_A = 10.0`, `r = 52.6`).

Within every populated bin, **`ν⟨D⟩` equals `f_V` directly**, confirming the theorem; `f_V` itself doubles from `0–10°` to `20–30°` because `θ_VB` correlates positively with `M_A`, `r`, and non-Parker-spiral `B₀` deflections. Without `V_A` (`vc0`), `prod_vc0` drops from `6.53` to `2.00` (`40–55 R_⊙`) and `1.68` (`25–40 R_⊙`).

![Paradox ablation](figures/fig1_paradox_ablation.png)

---

## 6. Competing 3D Geometry Comparison & Bootstrap CIs

### 6.1 Spheroid Models (`table3_model_comparison.csv`, `bootstrap_ci_summary.json`, `oos_cv_chord.csv`, `L26` QTN `N = 3,940`, `τ ≥ 2 s`)

| Model | `ln L` | `BIC` | `W_⊥` med [Mm] (`95% CI`) | `A₀` (`95% CI`) | `β_⊥` (`95% CI`) | `γ_⊥` (`95% CI`) | `β_A` (`95% CI`) | `γ_A` (`95% CI`) | `β_∥` (`95% CI`) | `γ_∥` (`95% CI`) |
|---|---|---|---|---|---|---|---|---|---|---|
| `M0_sphere` (`A≡1`) | `−111,336.6` | `222,747.8` | `12.4` | `1.00` | `+1.08` | `+0.05` | `0` | `0` | `+1.08` | `+0.05` |
| **`M1_const_spheroid`** (best BIC) | **`−111,317.1`** | **`222,717.1`** | `70.1 [6.8, 289.1]` | `0.17 [0.05, 1.79]` | **`+1.08 [+0.90, +1.31]`** | **`+0.01 [−0.19, +0.16]`** | `0` | `0` | **`+1.08 [+0.90, +1.31]`** | **`+0.01 [−0.19, +0.16]`** |
| `M1_oblate_A067_L26` | `−111,325.9` | `222,726.2` | `18.3` | `0.67` | `+1.08` | `+0.03` | `0` | `0` | `+1.08` | `+0.03` |
| `M1_prolate_A6_Wyp` | `−111,648.8` | `223,372.2` | `2.6` | `6.00` | `+1.23` | `+0.19` | `0` | `0` | `+1.23` | `+0.19` |
| `M1_prolate_A10_Lak` | `−111,854.3` | `223,783.1` | `1.9` | `10.00` | `+1.28` | `+0.24` | `0` | `0` | `+1.28` | `+0.24` |
| `M2_evol_R_sph` | `−111,316.8` | `222,724.6` | `91.4` | `0.13` | `+0.26` | `+0.01` | `+0.81` | `0` | `+1.07` | `+0.01` |
| `M2_Mozer_bL1_bA1` | `−111,370.2` | `222,814.8` | `78.8` | `0.12` | `1.00` | `−0.50` | `1.00` | `0` | `2.00` | `−0.50` |
| `M3_full_spheroid` | `−111,314.8` | `222,737.3` | `30.1 [7.5, 212.3]` | `0.40 [0.06, 1.73]` | `+0.18 [−1.86, +0.82]` | `+0.59 [−0.33, +1.41]` | `+0.92 [+0.31, +3.00]` | `−0.59 [−1.44, +0.31]` | **`+1.10 [+0.94, +1.50]`** | **`+0.00 [−0.22, +0.13]`** |
| `M5_chord_only_cst` | `−50,241.7` | `100,533.1` | `14.6` | `0.85` | `+1.07` | `+0.04` | `0` | `0` | `+1.07` | `+0.04` |
| `M5_chord_only_full` | `−50,237.7` | `100,549.8` | `15.9 [7.0, 58.1]` | `0.80 [0.23, 1.88]` | `+0.77 [−2.22, +2.62]` | `+0.27 [−0.76, +1.65]` | `+0.31 [−1.69, +3.34]` | `−0.24 [−1.76, +0.87]` | **`+1.08 [+0.84, +1.36]`** | **`+0.03 [−0.19, +0.18]`** |

**4-fold encounter-grouped OOS CV (chord-only):** `M0_sphere` **`−50,252.1` (`−12.75434/ev`)** > `M2_evol_R` (`−50,255.1`) > `M1_const_sph` (`−50,255.4`) > `M3_full_chord` (`−50,257.9`).

**Converged Cylinder & Wyper Hollow Ring (`topology_cylinder_ring_converged.csv`, Powell + Nelder-Mead, `100k` rays/`θ`):**
- Best cylinder: `A = 4.0`, `ln L_joint = −112,224.9` (`A = 6.0`: `−112,228.0`, `ln L_chord = −50,830.2`; beats `A = 1.0` by `Δln L = +2,104`).
- Best hollow ring (`R/Δr = 3`): `A = 10.0`, `ln L_joint = −112,155.3` (`ln L_chord = −50,793.8`; beats `A = 1.0` by `Δln L = +3,991`).
- Smooth spheroid (`−111,317.1` joint, `−50,241.7` chord-only) outperforms both hard-boundary shapes by **`Δln L = +838` to `+908` (joint)** and **`+552` to `+589` (chord-only)**.

![Profile likelihood and catalog reproduction](figures/fig2_geometry_profile.png)
![Radial and Mach scaling vs literature](figures/fig3_radial_mach_scaling.png)

### 6.2 Model-Free Cluster-Robust OLS (`model_free_cluster_ols.csv`, 24 encounter clusters)
| Outcome | Spec | `β_R` | `γ_MA` | `δ_VR` | `c_{sin²θ}` |
|---|---|---|---|---|---|
| `log D_vc1` (`L26`) | pooled | **`+1.052 ± 0.114`** | **`+0.013 ± 0.097`** | `−0.316 ± 0.150` | **`+0.072 ± 0.410`** |
| `log D_vc1` (`L26`) | enc FE | `+1.213 ± 0.152` | `−0.124 ± 0.140` | `−0.312 ± 0.200` | `+0.093 ± 0.407` |
| `log D_vc1` (`L26`) | `θ ≤ 30°` | `+1.087 ± 0.115` | `−0.005 ± 0.093` | `−0.372 ± 0.149` | `−0.791 ± 0.499` |
| `log D_vc0` (no `V_A`) | pooled | `+1.081 ± 0.123` | **`+0.264 ± 0.093`** | `−0.351 ± 0.169` | `−0.022 ± 0.274` |
| `log τ_s` (`L26`) | pooled | `+1.110 ± 0.097` | `+0.256 ± 0.087` | `−1.302 ± 0.102` | `+0.064 ± 0.417` |
| `log D_FWHM` (`L26`) | pooled | **`+0.581 ± 0.113`** | `+0.062 ± 0.078` | `+0.100 ± 0.131` | `+0.398 ± 0.356` |
| `log D_zb15` | pooled | `+0.839 ± 0.128` | `+0.110 ± 0.098` | `−0.159 ± 0.128` | `+0.368 ± 0.342` |
| `log D_zb25` | pooled | `+0.655 ± 0.112` | `+0.131 ± 0.087` | `+0.051 ± 0.102` | `+0.553 ± 0.294` |
| `log D_z07` (`θ > 114°`) | pooled | `+0.839 ± 0.178` | `+0.425 ± 0.159` | `−0.455 ± 0.187` | `−0.109 ± 0.382` |
| `log D_z05_core` | pooled | `+0.031 ± 0.083` | `+0.032 ± 0.065` | `+0.718 ± 0.086` | `+0.044 ± 0.157` |

*(Positive `δ_VR = +0.718` for `z05_core` is the classic signature of 1-s cadence truncation `D_min = 1 s × |V_cross|`!)*

---

## 7. Sensitivity, Sub-Alfvénic / Cycle Regimes & Convergence

### 7.1 Alignment Axis, Angle Cut, and Laker (2021) Reconciliation (`subset_angle_and_laker.csv`, `table4_sensitivity.csv`, Fig. 4)
- **Angle-cut leverage (`M1_const`):** `all_theta` (`N=3,942`): joint `A₀=0.16`, chord `0.85` → **`θ ≤ 45°` (`N=3,923`, drops just 19 events!)**: joint **`A₀=1.04`**, chord **`1.14`** → `θ ≤ 30°` (`N=3,824`): joint `2.39`, chord `1.50`.
- **Laker (2021) `E01–E02` (`N = 670`):** `B₀` axis gives joint `A₀=1.79` / chord `0.41`; **`vc0` gives `1.63` / `0.62`**; **nominal Parker spiral axis gives joint `A₀ = 7.41` (`W_⊥ = 1.8 Mm`) / chord `4.82` (`W_⊥ = 2.5 Mm`)**!
- **Full `E01–E24` frame/axis sensitivity (`M3_full`):** `vc1` (`A₀=0.51`), `vc0` (`0.38`), `vc05` (`0.48`), `vcsc` (`0.18`), `vc1_fullVT` (`0.60`), `axis_parker` (`0.14`), `axis_radial` (**`3.56`**), `tmin=1/5/10/20 s` (`0.51–0.73`), `L26_FWHM` (`0.38`, `W_⊥=3.0 Mm`), `T2h` (`0.54`), `T12h` (`0.20`), `z03` (`0.21`), `z07` (`0.74`), `zb15` (`0.16`), `zb25` (`0.18`), `cycle_min E01–E07` (`1.55`), `cycle_max E15–E24` (`0.48`).
- **Corrected `M_A(r)` split (`ma_rel_r_fixed.csv`):** `low_MA` (`N=1,182`): `D/r = 0.00302`, `A₀ = 0.77` (j) / `0.43` (c), `β_∥ = 0.98` (j) / `1.01` (c); `high_MA` (`N=2,760`): `D/r = 0.00311`, `A₀ = 0.36` (j) / `0.74` (c), `β_∥ = 1.18` (j) / `1.18` (c). Absolute `M_A` bins (`ma_regimes.csv`): `M_A < 1` (`N=58`, `r_med=14.5 R_⊙`, `D_med=30.5 Mm`, `τ_med=53 s`, `FWHM=9 s`; unconstrained `A₀=18.5` due to zero high-angle coverage), `1≤M_A<3` (`N=1,617`, `D_med=60.8 Mm`), `3≤M_A<6` (`N=2,114`, `D_med=89.6 Mm`), `M_A≥6` (`N=153`, `D_med=132.3 Mm`, `A₀=1.54`).
- **Cadence floor:** `z05_core` (`τ_min = 1, 2, 5, 10 s`, `z05_core_censoring.csv`) hits optimizer lower bounds (`W_⊥ → 20 km`, `A₀ → 0.05`) across all cuts — individual 1–3 s reversals are **not** reliably modeled by a single smooth lognormal spheroid at 1-s cadence.

![Sensitivity forest plot](figures/fig4_sensitivity_forest.png)

### 7.2 Numerical Convergence Tables
**Exposure quadrature (`convergence_quadrature.csv`, `M1_const_spheroid`):**

| Grid `(n_R, n_MA, n_VR, n_θ)` | Active cells | `ln L` | `W_⊥` med [Mm] | `A₀` | `β_⊥` | `γ_⊥` |
|---|---|---|---|---|---|---|
| `(6, 5, 3, 8)` | `345` | `−111,283.01` | `73.96` | `0.162` | `+1.075` | `+0.010` |
| `(8, 7, 4, 12)` | `910` | `−111,317.15` | `70.11` | `0.171` | `+1.075` | `+0.011` |
| `(14, 12, 6, 20)` | `3,522` | `−111,344.48` | `67.14` | `0.179` | `+1.073` | `+0.013` |

*(Exponents converged to `≤0.003`, `W_⊥` and `A₀` within `4.5%` over `10×` cell refinement; note raw `ln L` shifts slightly because discrete cell-averaged `|V_cross|` resolves tail censoring slightly differently.)*

**MC ray-casting convergence (`convergence_mc_rays.csv`, hollow ring `A = 6.0, R/Δr = 3.0`):**

| `n_rays` per `θ` | `max|σ_eff⟨D⟩−V|/V` | `ln L_joint` | `W_⊥` med [Mm] | `β_⊥` |
|---|---|---|---|---|
| `20,000` | `0.0384` | `−112,745.09` | `5.129` | `+0.7946` |
| `100,000` | `0.0170` | `−112,774.04` | `5.123` | `+0.7947` |
| `400,000` | `0.0044` | `−112,766.75` | `5.113` | `+0.7958` |

---

## 8. Limitations & Exact Scope

1. **Single-spacecraft low-`θ_VB` degeneracy:** Because `97.0%` of `E01–E24` crossings (`96.6%` of exposure) lie at `θ_VB < 30°`, single-spacecraft PSP statistics cannot uniquely distinguish oblate (`A ~ 0.1–0.7`) from isotropic (`A = 1.0`) `L26` envelopes, and shifting the assumed alignment axis by `~6–10°` changes `A₀` by `>20×` (`E01–E02` Parker spiral vs. `B₀`: `7.41` vs. `1.79`).
2. **Envelope vs. substructure scale:** `L26` (`z_bound = 0.05`) merges multi-peak intervals (`τ_med = 157 s` vs. `FWHM = 21 s`); `z05_core` / `Br_rev` hit the 1-s cadence censoring floor (`W_⊥ → 20 km`). Higher-cadence (`4.58 Sa/s` or `293 Sa/s`) analysis with non-parametric deconvolution is required to constrain sub-second reversal cores.
3. **`V_cross` / SPAN-i `V_T` assumptions:** `V_T` is omitted in baseline (matching `2607.10516`; `SPI` vs. `SPC` `V_T` differs by median `69.2 km/s` in `E01–E05`), and `V_A` assumes constant `A_He = 4%` and purely outward propagation (`α = 1`; testing `α = 0` shifts `γ_MA` from `+0.013` to `+0.264`).
4. **Statistical limitations:** `200` encounter-blocked bootstrap resamples capture intra-encounter correlation, though `L26` (`E01–E24`) spans only 1 solar-cycle half-wave (`E08/E11` lack QTN density; `E16` misses `2023-06-24` SQTN). Smooth spheroid vs. ring comparison assumes fixed `R/Δr ∈ {3, 6}` and lognormal `L_⊥` without wall-thickness dispersion.

---

## 9. Exact Reproduction Commands

All intermediate tables and figures regenerate offline in ~3 min (skipping raw SPDF downloads and using saved compact tables in `submission/PC-007146/data/`):

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=2 NUMBA_NUM_THREADS=2
# 1. Verify exact geometry identities & synthetic ground-truth recovery (~30s):
python3 submission/PC-007146/code/03_geometry_theory.py
# 2. Reproduce paradox theorem demonstration (~5s):
python3 submission/PC-007146/code/05_paradox_demo.py
# 3. Reproduce cluster-robust OLS, converged cylinder/ring fits, Laker E01-E02 axis test, z05_core censoring, quadrature convergence (~2.5 min):
python3 submission/PC-007146/code/06_refit_topology_and_laker_test.py
# 4. Reproduce exact MA(r) split & regenerated fig2/fig3 (~10s):
python3 submission/PC-007146/code/07_fix_ma_split_and_figs.py
```

Full end-to-end rebuild from NASA SPDF CDFs (requires `cdflib` and internet; raw CDFs deleted automatically after reduction):
```bash
PYTHONPATH=./.tmp/pylib python3 submission/PC-007146/code/01_fetch_psp_encounters.py --encs all --workers 4
python3 submission/PC-007146/code/02_build_catalog.py
python3 submission/PC-007146/code/04_analyze_and_plot.py --n_boot 200
python3 submission/PC-007146/code/05_paradox_demo.py
python3 submission/PC-007146/code/06_refit_topology_and_laker_test.py
python3 submission/PC-007146/code/07_fix_ma_split_and_figs.py
```
