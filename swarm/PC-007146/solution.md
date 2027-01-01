# PC-007146 — Individual Switchback Width, Aspect Ratio, and Crossing-Geometry Resolution Across PSP Encounters 1–24

**Recommended verdict:** `partial` (rigorous resolution of the conflicting literature scalings and the `arXiv:2607.10516` anisotropy paradox under Li et al.'s actual rate definition, decisive rejection of `L_∥ ∝ R²` and of `B₀`-aligned `A = 6–10` on `z_bound = 0.05` envelopes, exact demonstration of why alignment-axis choice and `θ_VB > 45°` outliers flip inferred aspect ratio across an order of magnitude, and full offline reproducibility with all four catalog/exposure input files included; residual fundamental single-spacecraft low-`θ_VB` degeneracy prevents separating oblate `A ~ 0.1–0.7` from isotropic `A = 1.0` or reliably separating individual perpendicular-width and aspect-ratio exponents `(β_⊥, β_A, γ_⊥, γ_A)` in unconstrained models, and sub-second/2-s `z > 0.5` cores hit the 1-s cadence floor).

---

## 1. Executive Summary

Using Parker Solar Probe (PSP) Level-2/Level-3 measurements across **all 24 perihelion encounters (`E01`–`E24`, 2018-10-31 to 2025-06-24, `9.86–53.77 R_⊙`)**, we independently rebuild the switchback catalog of Li, Shi & Ding (2026, `arXiv:2607.10516`, Table 1) together with **8 alternative event definitions** (`88,229` variant events), exact 1-s valid exposure quadrature (`5,332.8 hr`, `639,976` 30-s nodes), and **exact integral-geometry left-censored Poisson point-process (PPP) likelihoods** for axisymmetric spheroids (closed-form lognormal convolution), finite cylinders, and Wyper et al. (2026)-style hollow cylindrical rings. All four offline input files (`data/events_L26.csv.gz`, `data/events_variants.csv.gz`, `data/hourly_stats_L26.csv.gz`, `data/exposure_30s.npz`) are packaged directly in `data/` so every script (`03`–`07`) reruns end-to-end offline.

Key verified findings:

1. **Exact catalog reproduction (`E01`–`E24`):** Our baseline `L26` rebuild yields **4,451** switchbacks vs. **4,982** in `arXiv:2607.10516` Table 1 (**89.3%** ratio; Pearson **`r = 0.996`**, Spearman **`ρ = 0.987`**, **`p = 7.24 × 10⁻¹⁹`**), **3,988** with valid QTN density (`3,958` finite `M_A, V_cross`; `3,956` passing `τ ≥ 2 s`, recovering the 1-day `2023-06-24` SQTN gap in `E16` that previously yielded `3,940` events while matching the other 23 encounters identically), **58** sub-Alfvénic (`M_A < 1`, vs. 48 reported), exact median background `M̃_A(r) = 0.0368 (r/R_⊙)^{1.192}` (vs. `0.04 (r/R_⊙)^{1.19}`), and median intercept length **`D_SB / r = 0.00308`** (`0.00299` IQR `[0.00143, 0.00614]` in low-$M_A$ wind, `N = 1,197`; `0.00311` IQR `[0.00144, 0.00649]` in high-$M_A$ wind, `N = 2,761`; vs. `0.003` reported).
2. **Exact volume-fraction theorem & corrected ablation of the `2607.10516` Table 2 paradox (`γ_ν · γ_D > 1`):** For *any* statistically homogeneous 3D population of fixed shape/orientation (convex spheroid, cylinder, *or* non-convex hollow ring), crossing rate per unit path length `ν(θ)` and arithmetic mean chord length `⟨D(θ)⟩` satisfy **`ν(θ) · ⟨D(θ)⟩ = f_V = const`**, enforcing **`γ_ν · γ_D = 1`** identically (verified to `0.0e+00` analytically for spheroids and to `0.44%–2.4%` via MC ray-casting for cylinders and hollow rings). Within each empirical `θ_VB` bin, `ν⟨D⟩ = (N/Δs_tot)(∑D_i/N) ≈ f_V` is an **accounting identity** (matching to `≤0.0062` across populated bins, differing only where events cross bin boundaries) rather than an independent test of the theorem; the substantive prediction of homogeneity is that `f_V(θ)` is constant with `θ_VB`, which fails empirically (`f_V` doubles from `0.080` at `0–10°` to `0.158` at `20–30°` in `40–55 R_⊙`). Redoing the ablation with Li et al.'s actual rate definition (`nu_per_1e6km_tot`, dividing by the **full** path `Δs_i` of each switchback-containing hour rather than the path outside switchbacks) gives pooled products **`11.99`** (`10–25 R_⊙`), **`5.01`** (`25–40 R_⊙`; `4.92` on the pre-E16-fix subset), and **`2.70`** (`40–55 R_⊙`), closely matching Li et al. Table 2 (`1.74` low-$M_A$ and `2.29` high-$M_A$ at `40–55 R_⊙`; `2.88` and `3.16` at `25–40 R_⊙`). Three quantitatively separated effects account for this `> 1` departure:
   - **Wide 99% intervals from extreme high-angle starvation & encounter correlation:** `0` events have `θ_VB > 30°` in `10–25 R_⊙`, only `7` (`>30°`) and `2` (`>45°`) in `25–40 R_⊙`, and `17` (`>45°`) and `4` (`>50°`) in `40–55 R_⊙`. Propagating Li et al.'s published Table 2 99% intervals shows that **4 of 6 entries already encompass `γ_ν · γ_D = 1`** (`10–25` low/high $M_A$: `[0.43, 19390]` and `[0.44, 99.5]`; `25–40` low $M_A$: `[0.65, 12.85]`; `40–55` low $M_A$: `[0.79, 3.84]`), leaving only high-$M_A$ `25–40` (`3.16 [1.01, 9.89]`) and `40–55` (`2.29 [1.19, 4.39]`) above 1 under i.i.d. SEs. In our rebuilt catalog, i.i.d. 99% CIs already include 1 in `10–25` (`[0.19, 773.2]`) and `25–40` (`[0.66, 37.75]`), and **encounter-clustered CR1 99% CIs include 1 in all three radial bins** (at `40–55 R_⊙`: **`[0.61, 11.92]`**).
   - **Strong `(r, M_A, V_R)`–`θ_VB` confounding (inhomogeneous `f_V`):** Adding `(log r, log M_A, log V_R)` controls directly to Li et al.'s exact Eq. (4) regression **collapses the product from `2.70 → 1.04 [0.42, 2.55]` at `40–55 R_⊙` and from `5.01 → 0.90 [0.11, 7.32]` at `25–40 R_⊙`** (with `log M_A` alone reducing them to `1.62` and `1.64`).
   - **Zero-truncation (`N ≥ 1`) interacting with `|V_cross|`–`θ_VB` anticorrelation (and geometry sign):** Because `Δs_i = |V_cross,i| Δt_i` shrinks at larger `θ_VB` (`corr(θ, |V_cross|) = −0.46, −0.26, −0.14` across the three bins), conditioning on `N_i ≥ 1` inflates `E[N_i/Δs_i | N_i ≥ 1] = ν / (1 − e^{−ν Δs_i})` more strongly at higher `θ_VB`, pushing `γ_ν · γ_D > 1` even for a homogeneous isotropic sphere (`A = 1`: forward MC median `5.05`, `2.03`, `1.22` across the three bins), and for oblate `A < 1` additionally pulls `γ_ν < 1` upward toward 1. Conversely, for a **prolate `A = 6`** population, zero-truncation pulls `γ_ν > 1` *downward* toward 1 and drives the Li-recipe product **below 1** (`0.46–0.81` in Sec. 5.1; `0.51–0.73` even on real PSP exposure with confounding). Forward Monte Carlo on the real PSP hourly exposure (`paradox_forward_mc_real_psp.csv`, 150 reps/scenario) confirms that isotropic/oblate populations with empirical `(r, M_A, V_R)` scaling quantitatively reproduce Li's `> 1` products (`40–55 R_⊙`: `1.86 [1.13, 3.02]` for `A = 1.0`, `2.52 [1.52, 4.25]` for `A = 0.5`; `25–40 R_⊙`: `5.42 [2.23, 14.43]` and `7.18 [2.87, 18.40]`), collapsing back to `~1.0–1.4` upon covariate control.
3. **Inferred dimensions, scalings, and rejection of conflicting hypotheses (`L26` QTN, `N = 3,956`, `τ ≥ 2 s`, `200` encounter-blocked bootstrap resamples):**
   - **Parallel/near-parallel scale is tightly constrained** across all models, frames (`vc1`), and OLS checks:
     - Best-BIC model `M1_const_spheroid` (`BIC = 223,616.6`, `s_ln = 1.018`): **`β_∥ = β_⊥ = +1.067 [0.896, 1.305]`**, **`γ_∥ = γ_⊥ = +0.018 [−0.192, +0.170]`**, `δ_VR = −0.364 [−0.725, −0.096]`.
     - Full model `M3_full_spheroid` (`BIC = 223,636.9`): **`β_∥ = +1.086 [0.937, 1.496]`**, **`γ_∥ = +0.016 [−0.214, +0.143]`**.
     - Chord-only `M5_chord_only_full` (immune to rate/patchiness confounding): **`β_∥ = +1.052 [0.832, 1.358]`**, **`γ_∥ = +0.053 [−0.174, +0.220]`**.
     - Model-free cluster-robust OLS (`log D_vc1`): **`β_R = +1.045 ± 0.115`** (enc FE: `+1.204 ± 0.153`), **`γ_MA = +0.020 ± 0.097`** (enc FE: `−0.113 ± 0.141`), **`c_{sin²θ} = +0.073 ± 0.409`**. *Caveat on `V_cross` frame:* omitting `V_A` (`vc0 = V_PSP − V_SW`) shifts `γ_MA` from `+0.020 ± 0.097` to **`+0.271 ± 0.094`**!
   - **Mozer et al. (2021) (`L_∥ ∝ R², L_⊥ ∝ R`) is decisively rejected** on `L26` envelopes (`M2_Mozer_bL1_bA1`: `Δln L = −54.3`, `ΔBIC = +100.3` vs. `M1_const_spheroid`; `β_∥ = 2.00` lies far outside `[0.90, 1.31]`), and every alternative envelope/core definition yields `β_∥ ∈ [0.60, 1.23]`.
   - **For `B₀`-aligned `L26` envelopes, constant prolate `A = 6–10` (Wyper 2026 / Laker 2021) is strongly rejected:** `M1_prolate_A6_Wyp` (`Δln L = −332.3`, `ΔBIC = +656.4`), `M1_prolate_A10_Lak` (`Δln L = −539.7`, `ΔBIC = +1,071.1`). 95% encounter-blocked bootstrap CIs for `A₀` (at `30 R_⊙, M_A = 3`) are **`0.40 [0.06, 1.80]`** (`M3_full`), **`0.85 [0.22, 1.83]`** (`M5_chord`), and **`0.17 [0.05, 1.79]`** (`M1_const`).
   - **Smooth spheroids beat hard-boundary cylinders and hollow rings** by **`Δln L = +886` to `+850`** (joint) and **`+625` to `+545`** (chord-only) because PSP chords are heavily lognormally dispersed (`s_ln ≈ 1.02`), though *conditional* on a cylinder/ring model, prolate `A = 6–10` beats `A = 1` by `Δln L = +2,163` (cylinder) and `+4,077` (ring, `R/Δr = 3`).
   - **Critical reconciliation of Laker (2021), Li+2026, and Wyper (2026):**
     - **4-fold encounter-grouped OOS CV (chord-only)** ranks isotropic **`M0_sphere` (`A = 1`, `−50,448.2`, `−12.75232/ev`)** *ahead* of `M2_evol_R` (`−50,450.9`), `M1_const_sph` (`−50,451.3`), and `M3_full_chord` (`−50,453.1`). Removing just the **19 events (`0.5%`) with `θ_VB > 45°`** shifts `A₀` from **`0.16 → 1.07`** (joint) and **`0.84 → 1.14`** (chord-only); removing `118` events (`θ_VB > 30°`) shifts `A₀` to **`2.39` (joint) / `1.62` (chord-only)**.
     - **Axis sensitivity reconciles Laker et al. (2021):** Because `median θ_ps = 5.2°` (`max = 25.2°`) and `median θ_b0 = 11.0°`, on **E01–E02 alone (`N = 670`)**, rotating the symmetry axis from local **`B₀`** to the nominal **Parker spiral** jumps **`A₀: 1.79 → 7.41` (joint)** and **`0.41 → 4.82` (chord-only)**! Across all `E01–E24`, changing the axis from `B₀` (`0.40`) to Parker spiral (`0.11`) to pure radial (`3.56`) spans `33×` in `A₀`.
     - **Event-definition / merging scale:** `L26` (`z_bound = 0.05`, `θ_b = 25.8°`) yields `τ_med = 157.0 s` — **`7.5×` longer than its internal FWHM (`21.0 s`)**! Tightening `z_bound` shifts both scale and radial exponent monotonically downward: `L26` (`β_R = +1.05 ± 0.11`) → `zb15` (`+0.84 ± 0.13`) → `zb25` (`+0.65 ± 0.11`) → `L26_FWHM` (`+0.58 ± 0.11`) → `z05_core` (`τ_med = 2.0 s`, `D_med = 1.1 Mm`, `β_R = +0.03 ± 0.08`, 1-s cadence floor).
4. **Honest remaining open gap & reliability limits (why `partial`):** Because `97.0%` of `E01–E24` crossings (`3,840/3,958`; `96.6%` of time / `97.0%` of path exposure) satisfy `θ_VB < 30°`, single-spacecraft PSP observations **do not cleanly separate oblate `A ~ 0.1–0.7` from isotropic `A = 1.0`** (95% CI spans `0.05–1.83`), leaving **`W_⊥` itself wide** (population un-hit-weighted medians at `30 R_⊙`: `M1_const`: **`70.2 Mm [6.8, 285.5] Mm`**, with `W_par_med = 12.1 Mm` and hit-weighted parallel chord median `67.9 Mm` tracking `D_SB ≈ 64.3 Mm`; `M3_full`: **`30.3 Mm [7.4, 216.1] Mm`**; `M5_chord`: **`15.1 Mm [7.0, 65.9] Mm`**). Moreover, our **30-realization synthetic recovery ensemble (Sec. 4.3)** demonstrates that while prolate (`A = 4–8`) models and the parallel combinations `(W_∥, β_∥, γ_∥)` are accurately recovered, in the isotropic/oblate regime (`A ≲ 1`) **the unconstrained individual width and shape exponents `(β_⊥, β_A, γ_⊥, γ_A)` in `M3_full` and `M5_chord` suffer severe ridge collinearity and are not reliable** (e.g., `Sphere_A1.0` gives `β_⊥` and `β_A` RMSE `0.23` vs. `0.06` for `β_∥`, and individual draws produce `W_⊥ = 78–84k km` for true `50k km` and `β_A = +0.79` for true `0`). Only the parallel scale/exponents, the rejection of `L_∥ ∝ R²` and `B₀`-aligned `A = 6–10`, and the common scaling under a constant-shape assumption (`M1_const`) are reliably constrained.

---

## 2. Prior Literature Audited (Opened Sources Only)

| Paper | URL Opened | Key Result / Open Gap |
|---|---|---|
| Laker et al. (2021), *A&A* 650, A1 | `https://arxiv.org/abs/2010.10211` (abstract) | E01–E02 stream-aligned fits find mean width `50,000 km`, aspect ratio `~10`, aligned along local Parker spiral rather than radial. |
| Mozer et al. (2021), *ApJ* (5 orbits) | `https://doi.org/10.3847/1538-4357/ac110d` | Reports perpendicular size `∝ R` and radial size `∝ R²`, hence increasing aspect ratio with `R`. |
| Badman et al. (2026), *SSR* (44 pp) | `https://arxiv.org/html/2601.04165` (Sec. 4.2.2, 5.1, 6.1) | Explicitly states: *"it remains an open question as to how these size scales evolve with distance from the Sun and with Alfvén Mach number."* |
| Mallet et al. (2026), *SSR* (60 pp) | `https://arxiv.org/html/2607.02709` (Sec. 5) | Lists *"Understanding the 3D topology/geometry of the switchbacks... and how their topology depends on radial distance... and other solar wind parameters"* as open. |
| Li, Shi & Ding (2026), *ApJ* 1011, 126 | `https://arxiv.org/html/2607.10516` (Sec. II, III, III.1–III.2, III.5, IV, Tables 1–2) | E01–E24 catalog (`4,982` events, `4,450` QTN, `48` sub-Alfvénic); `D_SB ≈ 0.003 r`, weak `M_A` dependence; Sec. III defines `ν_SB` using the **full** path `Δs_i` of switchback-containing hours; Eq. (4) Table 2 gives `γ_ν ≈ 1.3–1.6` (with wide 99% CIs) and `γ_D ≈ 1.4–2.2` (`γ_τ = 2.2–16`). Rebuilt directly from official PSP Level-2/Level-3 CDFs. |
| Wyper et al. (2026), *ApJ* | `https://arxiv.org/html/2610.34518` (Sec. V.2, VII) | MHD torsional Alfvén wave simulations produce switchback *rings* with self-similar `l_⊥ ∝ R`, `l_∥ ∝ R`, `l_∥/l_⊥ ≈ 5–8` (`∝ turns^{1/2}`). |

---

## 3. Data Pipeline & Catalog Validation (`E01`–`E24`)

Raw PSP Level-2/Level-3 CDFs (`fields/l2/mag_RTN_4_Sa_per_Cyc`, `fields/l3/sqtn_rfs_V1V2`, `sweap/spi/L3/spi_sf00_L3_mom`, `sweap/spe/L3/spe_sf0_pad`, plus `sweap/spc/L3/l3i` for `E01`–`E05` fallback and `V_T` cross-check) are streamed by `code/01_fetch_psp_encounters.py` from NASA SPDF (`https://spdf.gsfc.nasa.gov/pub/data/psp/`) with automatic fallback to the identical official instrument-team archives (UC Berkeley SSL `https://research.ssl.berkeley.edu/data/psp/data/sci/fields/` for FIELDS and CfA Harvard `https://sweap.cfa.harvard.edu/pub/data/sci/sweap/` for SWEAP) over the exact UTC windows of `2607.10516` Table 1 with `±6 hr` padding, reduced to a uniform 1-s UTC grid, and deleted immediately. All four compact outputs consumed by `04`–`07` (`data/events_L26.csv.gz`, `data/events_variants.csv.gz`, `data/hourly_stats_L26.csv.gz`, `data/exposure_30s.npz`) are included directly in this submission so the entire statistical pipeline reruns offline without network access.

- **Exact `L26` method:** 1-s mean `B`, 3× iterated `T₀ = 6 hr` running median over quiet segments (`z < 0.05`) using `z = (1 − cos θ)/2`, trigger `z > 0.5` (`θ > 90°`), boundary `z ≥ 0.05`, `std(|B|)/mean(|B|) < 0.15`, and 314.5 eV strahl PAD polarity consistency `>80%` over `[t_b − 5 min, t_e + 5 min]` (dynamically selecting the energy channel closest to 314.5 eV: `314.5 eV` E01–E09, `292.5 eV` E10–E19, `304.3 eV` E20–E24). `E08` and `E11` lack `sqtn_rfs_V1V2` CDFs (matching `2607.10516` Sec. II.1). Rebuilding the offline bundle from the official team archives recovered the 1-day `2023-06-24` SQTN file in `E16` (`QTN = 0.96`, `126` QTN events vs. `110` previously), while matching all other 23 encounters identically (`max |Δt_start| = 0.0 s`, `max |ΔD/D| = 0.0`).
- **Validation summary (`data/encounter_summary.csv`):**
  - Total: `4,451` vs. `4,982` (`89.3%`, Pearson `r = 0.996`, Spearman `ρ = 0.987`, `p = 7.24 × 10⁻¹⁹`).
  - QTN subset: `3,988` (`3,958` with finite `M_A, V_cross`; `3,956` with `τ ≥ 2 s`); `58` sub-Alfvénic (`M_A < 1`, vs. 48).
  - SPAN-i vs. SPC `V_T` cross-check (`E01`–`E05`, `N = 1,127`): `median |V_T,SPI| = 38.8 km/s`, `median |V_T,SPC| = 29.4 km/s`, `median |diff| = 69.2 km/s` — justifying `V_T = 0` as baseline and testing `fullVT` in sensitivity.
  - Background `M_A(r)` (`float64` bin-median fit over `10–55 R_⊙`, now computed directly inside both `04_analyze_and_plot.py` and `07_fix_ma_split_and_figs.py`): `0.0368 (r/R_⊙)^{1.192}` (vs. `0.04 (r/R_⊙)^{1.19}`).
  - **9 definitions total:** `L26` (`4,451`), `z03` (`15,214`), `z07` (`1,323`), `zb15` (`5,602`), `zb25` (`6,784`), `z05_core` (`22,258`, contiguous `z > 0.5`), `Br_rev` (`28,213`, `B_R B_{R0} < 0`), `T2h` (`4,376`), `T12h` (`4,459`).
  - Crossing-angle distribution (`L26` QTN, `N = 3,958`): `th_b0_vc1` quartiles `[7.3°, 11.0°, 15.7°]`, 95th percentile `26.5°`, max `87.9°`; `th_b0_vc0` median `14.9°`; `th_rad_vc1` median `12.1°` (max `33.0°`); `th_ps_vc1` median `5.2°` (max `25.2°`).

---

## 4. Exact Integral-Geometry Theory & Censored Joint Likelihood

### 4.1 Volume-Fraction Conservation Theorem
For any statistically homogeneous 3D population of structures with fixed shape and orientation, let `n_V` be number density, `V` individual volume, `σ_eff(θ)` the expected number-weighted effective chord cross-section (counting multiple segments if a ray traverses a non-convex hollow ring twice), and `⟨D(θ)⟩` the arithmetic mean chord length at crossing angle `θ`. Then `σ_eff(θ) ⟨D(θ)⟩ = V` identically, so:
$$\nu(\theta) = n_V\,\sigma_{\mathrm{eff}}(\theta), \qquad \nu(\theta)\,\langle D(\theta)\rangle = n_V V = f_V = \mathrm{const} \implies \gamma_\nu \cdot \gamma_D = 1,$$
where `γ_X = X(90°)/X(0°)`. Verified numerically (`code/03_geometry_theory.py`):
- **Axisymmetric spheroid** (`L_⊥` semi-axis, width `W_⊥ = 2 L_⊥`, `L_∥ = A L_⊥`, `g(θ; A) = √(1 + (A²−1)sin²θ)`): `|E[σ] E_hit[D] − E[V]| / E[V] = 0.0e+00` for `A ∈ {0.4, 1.0, 6.0}`.
- **Finite cylinder** (`A = 6.0`, `60k` rays/`θ`): `max|σ_eff⟨D⟩ − V|/V = 0.0240`, `γ_ν = 7.56`, `γ_D = 0.131`, product `0.9890`.
- **Wyper hollow cylindrical ring** (`R/Δr = 3`, double-hits split into separate chords): `A = 6.0` gives `max err = 0.0108`, `γ_ν = 3.83`, `γ_D = 0.262`, product `1.0048`; `A = 1.5` gives `max err = 0.0089`, `γ_ν = 0.95`, `γ_D = 1.050`, product `0.9966`.

### 4.2 Closed-Form Hit-Weighted Lognormal Chord Distribution
With `L_⊥ = L_0 exp(s Z)`, `Z ~ N(0,1)`, cross-section weighting `σ(Z) ∝ exp(2 s Z)` tilts crossed structures to `Z_hit ~ N(2 s, 1)`. Integrating the exact spheroid chord density `p(D | Z) = (2D/d_max²) 1[0 < D ≤ d_max]` against `Z_hit` yields an **exact closed-form expression requiring zero numerical quadrature**:
$$p_{\mathrm{hit}}(D \mid \theta) = \frac{2 D}{d_0^2(\theta)}\,e^{-2 s^2}\,\Phi\!\left(-\frac{\ln(D/d_0(\theta))}{s}\right),$$
$$S_{\mathrm{hit}}(D_{\min} \mid \theta) = \Phi\!\left(2 s - u_{\min}\right) - \left(\frac{D_{\min}}{d_0(\theta)}\right)^2 e^{-2 s^2}\,\Phi(-u_{\min}), \quad u_{\min} = \frac{\ln(D_{\min}/d_0)}{s},$$
with `d_0(θ) = 2 A L_0 / g(θ; A)` and `E_hit[D | θ] = (2/3) d_0(θ) exp(2.5 s²)`. Integrating `p_hit` numerically matches `1.000` (`0.99959`) and tail integral matches `S_hit` (`0.99680` vs. `0.99722`). We maximize the exact left-censored inhomogeneous Poisson point-process log-likelihood (profiling `n_0` analytically) over **both** all detected chords and all `639,976` valid 30-s exposure nodes (`ds_k = w_k |V_cross,k|`, `D_min,k = τ_min |V_cross,k|`), and also fit the **chord-only** conditional likelihood (`use_rate=False`) which is completely immune to spatial patchiness `n_V(R, M_A, θ)`.

### 4.3 Synthetic Ground-Truth Recovery & Identifiability Limits on Real PSP Exposure (`synthetic_recovery.csv`, `synthetic_recovery_ensemble.csv`)
Injecting known populations directly onto the actual `E01–E24` `(R, M_A, V_R, θ_VB, |V_cross|)` exposure (where `97.0%` of events and `96.6%` of time exposure lie at `θ_VB < 30°`, median `11.0°`, `sin²θ ≈ 0.037`) reveals **strongly regime-dependent identifiability — NOT uniform unbiased recovery of every parameter**.

Geometrically, `g(θ; A) = √(1 + (A² − 1)sin²θ)` varies rapidly across `0–30°` when `A ≫ 1` (e.g., at `A = 8`, `g(11°) = 1.82` and `g(25°) = 3.50`), cleanly separating `W_⊥` from `A` and `β_⊥` from `β_A`. By contrast, whenever **`A ≲ 1`** (isotropic or oblate), `g(θ; A)` is nearly flat across `0–30°` (`g(11°) ∈ [0.98, 1.00]` for all `A ∈ [0.1, 1.0]`). In that regime, only the **parallel combination** `W_∥ = A W_⊥` (with `β_∥ = β_⊥ + β_A` and `γ_∥ = γ_⊥ + γ_A`) is tightly constrained, while individual `(W_⊥, A₀)` and `(β_⊥, β_A)` or `(γ_⊥, γ_A)` slide freely along the flat constant-`W_∥` ridge (with the free density exponents `b_n, g_n` absorbing shifts via `b_n + 2 β_⊥ ≈ const`).

This explains both the single-realization drift in `Sphere_A1.0` (e.g., in the original draw: `W_⊥ = 78.0k` for true `50.0k`, `A₀ = 0.67` for `1.0`, `β_⊥ = +0.23` for `+1.0`, `β_A = +0.79` for `0.0`, while `W_∥ = 52.3k` vs. `50.0k` and `β_∥ = +1.02` vs. `+1.00`; and in the updated `rep 0` draws below: `Sphere_A1.0` gives `W_⊥ = 83.7k` and `A₀ = 0.61` with `W_∥ = 50.8k`, and `Oblate_A0.5_L26` gives `W_⊥ = 275.9k` and `A₀ = 0.11` with `W_∥ = 29.4k` vs. `30.0k`) and our **30-realization Monte Carlo recovery ensemble** (`data/synthetic_recovery_ensemble.csv`, ideal Poisson sampling without inter-encounter patchiness):

| Ground-truth case (`fit`) | `W_⊥` med `[p10, p90]` (true; RMSE) [Mm] | `W_∥` med `[p10, p90]` (true; RMSE) [Mm] | `A₀` med `[p10, p90]` (true) | `β_⊥` med (true; RMSE) | `β_A` med (true; RMSE) | `β_∥` med (true; RMSE) | `γ_⊥` (RMSE) / `γ_A` (RMSE) / `γ_∥` (RMSE) |
|---|---|---|---|---|---|---|---|
| `Prolate_A8` (`M3_full`, `n=30`) | `30.4 [28.7, 32.7]` (`30.0`; `1.7`) | `244.9 [210.6, 272.6]` (`240.0`; `23.0`) | `8.00 [6.98, 8.78]` (`8.0`) | `+1.01 (+1.00; 0.11)` | `+0.03 (0.00; 0.28)` | `+1.03 (+1.00; 0.22)` | `0.00 (0.05)` / `−0.03 (0.13)` / `−0.06 (0.12)` |
| `Prolate_A8` (`M1_const`, `n=30`) | `29.9 [28.9, 33.1]` (`30.0`; `1.9`) | `237.8 [223.4, 257.8]` (`240.0`; `14.6`) | `7.84 [7.39, 8.25]` (`8.0`) | `+1.01 (+1.00; 0.08)` | `0` (fixed) | `+1.01 (+1.00; 0.08)` | `−0.01 (0.04)` / `0` / `−0.01 (0.04)` |
| `Mozer_bL1_bA1` (`M3_full`, `n=30`) | `30.0 [28.0, 33.2]` (`30.0`; `2.2`) | `118.9 [112.1, 130.4]` (`120.0`; `7.4`) | `4.00 [3.57, 4.51]` (`4.0`) | `+0.98 (+1.00; 0.16)` | `+0.99 (+1.00; 0.22)` | `+1.97 (+2.00; 0.13)` | `+0.02 (0.05)` / `−0.02 (0.09)` / `−0.01 (0.06)` |
| `Prolate_A6_gL05` (`M3_full`, `n=30`) | `30.3 [28.1, 33.0]` (`30.0`; `1.8`) | `181.9 [169.3, 203.7]` (`180.0`; `15.8`) | `5.88 [5.49, 6.95]` (`6.0`) | `+0.78 (+0.80; 0.10)` | `+0.00 (0.00; 0.19)` | `+0.77 (+0.80; 0.18)` | `+0.50 (0.04)` / `−0.28 (0.08)` / `+0.21 (0.06)` |
| `Sphere_A1.0` (`M3_full`, `n=30`) | **`51.9 [45.6, 71.1]`** (`50.0`; **`12.7`**) | **`49.9 [46.9, 52.0]`** (`50.0`; **`2.6`**) | `0.96 [0.71, 1.14]` (`1.0`) | **`+0.92 (+1.00; 0.23)`** | **`+0.08 (0.00; 0.23)`** | **`+1.00 (+1.00; 0.06)`** | `−0.03 (0.16)` / `+0.03 (0.18)` / `0.00 (0.05)` |
| `Sphere_A1.0` (`M1_const`, `n=30`) | `49.9 [42.5, 61.4]` (`50.0`; `6.6`) | `50.2 [46.9, 51.9]` (`50.0`; `2.4`) | `0.98 [0.83, 1.16]` (`1.0`) | `+1.00 (+1.00; 0.06)` | `0` (fixed) | `+1.00 (+1.00; 0.06)` | `0.00 (0.04)` / `0` / `0.00 (0.04)` |
| `Oblate_A0.5_L26` (`M3_full`, `n=30`) | **`66.9 [49.2, 86.5]`** (`60.0`; **`42.7`**) | **`30.0 [27.9, 32.0]`** (`30.0`; **`1.7`**) | `0.48 [0.34, 0.60]` (`0.5`) | `+1.02 (+1.00; 0.13)` | `−0.03 (0.00; 0.17)` | **`+0.99 (+1.00; 0.08)`** | **`+0.01 (0.40)`** / **`−0.02 (0.40)`** / **`0.00 (0.04)`** |
| `Oblate_A0.5_L26` (`M1_const`, `n=30`) | `63.4 [50.6, 74.8]` (`60.0`; `10.9`) | `30.0 [27.9, 32.0]` (`30.0`; `1.7`) | `0.49 [0.39, 0.58]` (`0.5`) | `+0.99 (+1.00; 0.07)` | `0` (fixed) | `+0.99 (+1.00; 0.07)` | `0.00 (0.03)` / `0` / `0.00 (0.03)` |

**Implications for the reliability of the real PSP fitted width and shape exponents:**
1. **Unconstrained `(W_⊥, A₀)` and individual exponents `(β_⊥, β_A, γ_⊥, γ_A)` in `M3_full` and `M5_chord_only_full` are NOT reliable in the `A ≲ 1` regime.** Even under idealized Poisson sampling (without real inter-encounter patchiness), `Sphere_A1.0` shows a **4× larger RMSE** on individual `β_⊥` and `β_A` (`0.23` each, with upward-skewed `W_⊥` RMSE `12.7 Mm`) than on `β_∥` (`0.06`), and `Oblate_A0.5_L26` shows an **11× larger RMSE** on `γ_⊥, γ_A` (`0.40` each, `W_⊥` RMSE `42.7 Mm`) than on `γ_∥` (`0.04`). On the real patchy PSP data, this exact constant-`W_∥` ridge is directly quantified across our 200 encounter-blocked bootstrap resamples (`data/bootstrap_ridge_correlations.csv`): **`corr(log W_⊥, log A₀) = −0.992`** (`M1_const`), **`−0.990`** (`M3_full`), and **`−0.984`** (`M5_chord`); **`corr(β_⊥, β_A) = −0.980`** in `M3_full` (`std β_⊥ = 0.69`, `std β_A = 0.73`, vs. `std β_∥ = 0.15` — 5× tighter) and **`−0.995`** in `M5_chord` (`std β_⊥ = 1.11`, `std β_A = 1.18`, vs. `std β_∥ = 0.14` — 8× tighter); and **`corr(γ_⊥, γ_A) = −0.966`** (`M3_full`) / **`−0.986`** (`M5_chord`), producing the wide 95% CIs (`M3_full`: `β_⊥ ∈ [−1.64, +0.80]`, `β_A ∈ [+0.43, +2.83]`; `M5_chord`: `β_⊥ ∈ [−2.01, +2.62]`, `β_A ∈ [−1.69, +3.32]`). Consequently, **`M3_full`'s point estimate `β_A = +0.90, β_⊥ = +0.18` must NOT be interpreted as evidence for radial aspect-ratio evolution** — it is a low-`θ` ridge artifact (confirmed by `M1_const` beating `M3_full` by `ΔBIC = −20.3` and OOS CV favoring `M0_sphere`).
2. **What IS reliably recovered:** (a) the **near-parallel scale and exponents** (`W_∥, β_∥, γ_∥`, RMSE `0.04–0.08` across `A ≲ 1`); (b) the **rejection of strongly prolate `A = 6–10` and Mozer `L_∥ ∝ R²`**, because synthetic `Prolate_A8`, `Prolate_A6_gL05`, and `Mozer_bL1_bA1` are sharply recovered and never mimic the real data's `A ≲ 1, β_∥ ≈ 1.07`; and (c) the **common radial/Mach scaling exponents conditional on constant shape (`M1_const`)**, where fixing `β_A = γ_A = 0` cuts `β_⊥` RMSE by `2–4×` (`0.06–0.08`), though the overall amplitude `W_⊥` still trades off inversely with `A₀` along `W_⊥ ≈ W_∥ / A₀`.

---

## 5. Corrected Ablation & Resolution of the `2607.10516` Table 2 Paradox

### 5.1 Controlled Prolate `A = 6` Demonstration: Why Zero-Truncation Alone Pushes Prolate Products *Below* 1 (`paradox_demo_prolate_A6.csv`)
| Scenario (true prolate `A = 6`, uniform `|V_cross|`, no `M_A` confounding) | `N_ev` | `γ_ν` (uncond) | `γ_ν` (cond `N≥1`) | `γ_D` (arith) | `γ_D` (geom) | `prod_exact` | `prod_L26` | PPP `A₀` (true `6.0`) |
|---|---|---|---|---|---|---|---|---|
| `Control_fixedR_unifTh` (endpoint `90/0 = 5.09×0.193 = 0.983`) | 11,918 | `3.20` | `2.68` | `0.31` | `0.30` | `0.99` | **`0.81`** | — |
| `Full_r_no_censor` (patchy + `r`–`θ` corr.) | 6,057 | `10.69` | `2.18` | `0.27` | `0.27` | `2.84` | **`0.59`** | **`6.42`** |
| `Full_r_tmin_60s` | 5,797 | `9.74` | `2.08` | `0.29` | `0.32` | `2.79` | **`0.67`** | **`6.42`** |
| `Narrow_r40_55_no_cen` | 4,123 | `6.39` | `1.89` | `0.25` | `0.25` | `1.58` | **`0.46`** | **`6.50`** |

**Direction warning:** For a **prolate** population (`A > 1`, where true `γ_ν > 1` and `γ_D < 1`), conditioning on `N ≥ 1` pulls `γ_ν` *downward* toward 1 (crushing `6.39 → 1.89`), which drives the Li-recipe product **`prod_L26` BELOW 1 (`0.46–0.81`)** — the *opposite* side of 1 from Li et al. Table 2 (`> 1`). Likewise, pure `cos(2θ)` functional-form attenuation compresses both `γ_ν` and `γ_D` symmetrically toward 1 (`3.20 × 0.31 = 0.99`). Thus, neither zero-truncation of prolate structures nor `cos(2θ)` attenuation accounts for a published product `> 1`.

### 5.2 Real PSP `L26` Ablation Using Li et al.'s Actual Rate (`nu_tot`), 99% CIs, Covariate Controls & Real-Exposure Forward MC (`table2_paradox_ablation.csv`, `table2_li_ablation_controlled.csv`, `paradox_forward_mc_real_psp.csv`, Fig. 1)

Li, Shi & Ding (2026, Sec. III) define hourly occurrence rate using the **full** path length `Δs_i` of each switchback-containing hour (`nu_per_1e6km_tot`), not the ambient path outside switchbacks (`ds_amb`). Using `nu_per_1e6km_tot` directly removes the `ds_amb` denominator distortion (which had artificially inflated `40–55 R_⊙` from `1.72` to `5.91` and `prod` from `2.70` to `9.29`) and brings our rebuilt catalog into direct quantitative agreement with Li et al. Table 2:

| `R` bin [`R_⊙`] | Source / Spec | `γ_ν` (`99% CI`) | `γ_D` (`99% CI`) | `γ_ν · γ_D` (`i.i.d. 99% CI`) | `CR1 99% CI` | Contains `1`? |
|---|---|---|---|---|---|---|
| `10–25` | Li+2026 Table 2 (low / high `M_A`) | `79 [0.50, 12589]` / `5.8 [0.72, 45.7]` | `1.15 [0.20, 6.61]` | `91.2 [0.43, 19390]` / `6.61 [0.44, 99.5]` | — | **Yes / Yes** |
| `10–25` | Ours: Li exact `nu_tot` (pooled, `N=561`, `265/1326 hr`) | `34.83 [2.00, 607.3]` | `0.34 [0.02, 7.13]` | **`11.99 [0.19, 773.2]`** | **`[0.02, 7195]`** | **Yes** |
| `10–25` | Ours: `+ (log r, log M_A, log V_R)` controls | `0.28 [0.01, 6.23]` | `0.20 [0.003, 11.8]` | **`0.06 [0.0003, 9.43]`** | `[0.0004, 8.61]` | **Yes** |
| `25–40` | Li+2026 Table 2 (low / high `M_A`) | `1.32 [0.38, 4.57]` / `1.45 [0.66, 3.16]` | `2.19 [0.95, 5.01]` | `2.88 [0.65, 12.85]` / `3.16 [1.01, 9.89]` | — | **Yes / Edge** |
| `25–40` | Ours: Li exact `nu_tot` (pooled, `N=1548`, `716/2040 hr`) | `2.83 [0.89, 8.97]` | `1.77 [0.34, 9.30]` | **`5.01 [0.66, 37.75]`** (`4.92` pre-E16) | **`[0.32, 78.12]`** | **Yes** |
| `25–40` | Ours: low / high `M_A` split (vs. all-`D`) | `1.30 [0.23, 7.26]` / `2.26 [0.55, 9.25]` | `1.77 [0.34, 9.30]` | `2.30 [0.21, 25.1]` / `4.00 [0.45, 35.3]` | `[0.15, 34.6]` / `[0.25, 63.5]` | **Yes / Yes** |
| `25–40` | Ours: `+ (log r, log M_A, log V_R)` controls | `0.53 [0.17, 1.66]` | `1.70 [0.29, 9.85]` | **`0.90 [0.11, 7.32]`** | `[0.06, 13.17]` | **Yes** |
| `40–55` | Li+2026 Table 2 (low / high `M_A`) | `1.26 [0.66, 2.40]` / `1.66 [1.05, 2.63]` | `1.38 [0.87, 2.19]` | `1.74 [0.79, 3.84]` / `2.29 [1.19, 4.39]` | — | **Yes / No (i.i.d.)** |
| `40–55` | Ours: Li exact `nu_tot` (pooled, `N=1849`, `851/2047 hr`) | `1.72 [1.03, 2.86]` | `1.57 [0.79, 3.14]` | **`2.70 [1.14, 6.38]`** | **`[0.61, 11.92]`** | **No (i.i.d.) / Yes (CR1)** |
| `40–55` | Ours: low / high `M_A` split (vs. all-`D`) | `1.68 [0.73, 3.86]` / `1.51 [0.80, 2.85]` | `1.57 [0.79, 3.14]` | `2.64 [0.89, 7.80]` / `2.38 [0.93, 6.07]` | `[0.49, 14.4]` / `[0.45, 12.5]` | **Yes / Yes** |
| `40–55` | Ours: `+ (log r, log M_A, log V_R)` controls | **`1.09 [0.65, 1.82]`** | **`0.96 [0.46, 1.99]`** | **`1.04 [0.42, 2.55]`** | **`[0.28, 3.83]`** | **Yes** |

*(For completeness, step-by-step controls at `40–55 R_⊙` reduce `prod` from `2.70` → `2.41` (`+log r`), `1.62` (`+log M_A`), `1.93` (`+log V_R`), `1.58` (`+log r, log M_A`), and `1.04` (`+log r, log M_A, log V_R`); at `25–40 R_⊙`, `5.01` → `4.54` (`+r`), `1.64` (`+M_A`), `3.05` (`+V_R`), `1.55` (`+r, M_A`), and `0.90` (`+r, M_A, V_R`). Two additional non-binned checks in `data/table2_poisson_glm_and_joint_boot.csv` confirm this directly: (a) fitting an exact unbinned unconditional Poisson GLM across **all** valid hours including `N = 0` (`log E[N_i] = log Δs_i + b_0 − b_1 cos 2θ_i`) lowers `γ_ν` in every radial bin — `34.83 → 0.97` (`10–25 R_⊙`, directly isolating the `|V_cross|`–`θ_VB` zero-truncation artifact), `2.83 → 2.48` (`25–40 R_⊙`), and `1.72 → 1.41` (`40–55 R_⊙`), dropping further to `0.03`, `0.29`, and `0.87` with `(log r, log M_A, log V_R)` controls; and (b) a 1,000-resample **joint** encounter-blocked bootstrap capturing the empirical cross-correlation `corr(a_{1,ν}, a_{1,D}) = −0.604, −0.436, −0.323` gives uncontrolled 99% CIs of `[0.07, 526.2]`, `[0.82, 62.6]`, and `[0.83, 10.52]` — all three still encompassing `1` — and controlled 99% CIs of `[0.00, 62.2]`, `[0.11, 16.9]` (median `0.98`), and `[0.44, 2.98]` (median `1.11`).)*

**Accounting identity vs. homogeneity failure (`binned_theta_profiles.csv`):**
Within every populated `θ_VB` bin at `40–55 R_⊙`, `ν⟨D⟩` agrees with `f_V` (`0–10°`: `0.078` vs. `0.080`; `10–20°`: `0.103` vs. `0.099`; `20–30°`: `0.152` vs. `0.158`; `30–40°`: `0.146` vs. `0.149`; `40–50°`: `0.088` vs. `0.094`; `70–90° N=3`: `0.181` vs. `0.136`). This bin-wise agreement is an **algebraic accounting identity** (`ν⟨D⟩ = (∑D_i)/Δs_tot ≈ f_V`, with `≤0.0062` differences in populated bins arising solely from events crossing bin edges) and NOT an independent test of the theorem. The physical prediction of the homogeneous theorem is that `f_V(θ)` is constant across `θ_VB`; empirically `f_V` doubles across `0–30°` because high `θ_VB` preferentially samples higher `M_A` (`corr(θ, log M_A) = +0.24` at `40–55 R_⊙`, `+0.31` at `25–40 R_⊙`), larger `r` (`+0.17`), and slower `|V_cross|` (`corr = −0.14`, `−0.26`, `−0.46`).

**Quantitative forward Monte Carlo on the real PSP hourly exposure (`paradox_forward_mc_real_psp.csv`, 150 reps/scenario, Li's exact `nu_tot`):**
Simulating directly onto the real `hourly_stats_L26.csv.gz` `(r, M_A, V_R, θ_VB, Δs_i, |V_cross|)` stream cleanly separates each effect on the **correct (`> 1`) side of 1**:

| Scenario (150 MC reps on real PSP hours) | `25–40 R_⊙`: med `γ_ν`, `γ_D`, **`prod [p05, p95]`** (`+ctrl`) | `40–55 R_⊙`: med `γ_ν`, `γ_D`, **`prod [p05, p95]`** (`+ctrl`) | Physical effect isolated |
|---|---|---|---|
| `Homog_Sphere_A1.0` (`f_V = const`, no patchiness) | `2.02, 0.99,` **`2.03 [0.85, 4.92]`** (`0.95`) | `1.24, 0.97,` **`1.22 [0.84, 1.77]`** (`0.94`) | Zero-truncation × `|V_cross|`–`θ` anticorrelation (`E[N/Δs\|N≥1]=ν/(1−e^{−νΔs})`) |
| `Homog_Patchy_Oblate_A0.5` (`σ_patch = 1.35`) | `1.81, 1.68,` **`3.08 [0.85, 9.03]`** (`1.33`) | `1.11, 1.62,` **`1.78 [1.01, 2.85]`** (`1.36`) | + Oblate zero-truncation pulling `γ_ν < 1` *up* toward 1 |
| `Homog_Patchy_Prolate_A6` (`σ_patch = 1.35`) | `5.57, 0.03,` **`0.16 [0.07, 0.50]`** (`0.09`) | `2.91, 0.11,` **`0.31 [0.18, 0.59]`** (`0.24`) | Prolate zero-truncation pulls `γ_ν > 1` *down* → `prod < 1` |
| **`Confound_Sphere_A1.0`** (+ fitted `M1_const` `r, M_A, V_R`) | `4.52, 1.15,` **`5.42 [2.23, 14.43]`** (**`1.11`**) | `1.62, 1.13,` **`1.86 [1.13, 3.02]`** (**`1.00`**) | Empirical `(r, M_A, V_R)` confounding reproduces Li (`1.74–2.29`) & collapses to `1.00` |
| **`Confound_Oblate_A0.5`** (+ fitted `M1_const` `r, M_A, V_R`) | `3.71, 1.90,` **`7.18 [2.87, 18.40]`** (`1.24`) | `1.35, 1.92,` **`2.52 [1.52, 4.25]`** (`1.39`) | Matches our rebuilt `40–55` (`2.70`) & Li Table 2 (`2.29`) |
| `Confound_Prolate_A6` (+ fitted `M1_const` `r, M_A, V_R`) | `10.99, 0.06,` **`0.68 [0.23, 1.83]`** (`0.17`) | `3.86, 0.14,` **`0.54 [0.32, 0.94]`** (`0.29`) | Even *with* confounding, prolate `A = 6` stays `< 1`! |

*(At `10–25 R_⊙`, `Homog_Sphere_A1.0` already gives `prod = 5.05 [1.12, 37.2]` from strong `|V_cross|`–`θ` anticorrelation, and `Confound_Oblate_A0.5` gives `2.87 [0.59, 13.5]` with `γ_D = 0.74 < 1` matching the negative `corr(θ, r) = −0.34` inside `10–25 R_⊙`.)* Together, **(i) Li's wide 99% intervals (4/6 Table 2 entries and all 3 CR1-clustered bins already encompass 1), (ii) `(r, M_A, V_R)`–`θ_VB` confounding (whose removal collapses `2.70 → 1.04` and `5.01 → 0.90`), and (iii) zero-truncation × `|V_cross|`–`θ_VB` anticorrelation (and oblate `A ≲ 1` rate compression)** quantitatively account for the published `> 1` products.

![Paradox ablation](figures/fig1_paradox_ablation.png)

---

## 6. Competing 3D Geometry Comparison & Bootstrap CIs

### 6.1 Spheroid Models (`table3_model_comparison.csv`, `bootstrap_ci_summary.json`, `oos_cv_chord.csv`, `L26` QTN `N = 3,956`, `τ ≥ 2 s`)

| Model | `ln L` | `BIC` | `W_⊥` med [Mm] (`95% CI`) | `A₀` (`95% CI`) | `β_⊥` (`95% CI`) | `γ_⊥` (`95% CI`) | `β_A` (`95% CI`) | `γ_A` (`95% CI`) | `β_∥` (`95% CI`) | `γ_∥` (`95% CI`) |
|---|---|---|---|---|---|---|---|---|---|---|
| `M0_sphere` (`A≡1`) | `−111,785.9` | `223,646.4` | `12.5` | `1.00` | `+1.07` | `+0.06` | `0` | `0` | `+1.07` | `+0.06` |
| **`M1_const_spheroid`** (best BIC) | **`−111,766.9`** | **`223,616.6`** | `70.2 [6.8, 285.5]` | `0.17 [0.05, 1.79]` | **`+1.07 [+0.90, +1.31]`** | **`+0.02 [−0.19, +0.17]`** | `0` | `0` | **`+1.07 [+0.90, +1.31]`** | **`+0.02 [−0.19, +0.17]`** |
| `M1_oblate_A067_L26` | `−111,775.3` | `223,625.2` | `18.3` | `0.67` | `+1.07` | `+0.03` | `0` | `0` | `+1.07` | `+0.03` |
| `M1_prolate_A6_Wyp` | `−112,099.2` | `224,273.0` | `2.6` | `6.00` | `+1.22` | `+0.20` | `0` | `0` | `+1.22` | `+0.20` |
| `M1_prolate_A10_Lak` | `−112,306.5` | `224,687.6` | `1.9` | `10.00` | `+1.28` | `+0.25` | `0` | `0` | `+1.28` | `+0.25` |
| `M2_evol_R_sph` | `−111,766.5` | `223,624.1` | `91.4` | `0.13` | `+0.27` | `+0.02` | `+0.80` | `0` | `+1.07` | `+0.02` |
| `M2_Mozer_bL1_bA1` | `−111,821.1` | `223,716.8` | `77.1` | `0.12` | `1.00` | `−0.49` | `1.00` | `0` | `2.00` | `−0.49` |
| `M3_full_spheroid`† | `−111,764.6` | `223,636.9` | `30.3 [7.4, 216.1]` | `0.40 [0.06, 1.80]` | `+0.18 [−1.64, +0.80]`† | `+0.59 [−0.37, +1.40]`† | `+0.90 [+0.43, +2.83]`† | `−0.57 [−1.44, +0.43]`† | **`+1.09 [+0.94, +1.50]`** | **`+0.02 [−0.21, +0.14]`** |
| `M5_chord_only_cst` | `−50,438.3` | `100,926.3` | `14.7` | `0.84` | `+1.06` | `+0.05` | `0` | `0` | `+1.06` | `+0.05` |
| `M5_chord_only_full`† | `−50,434.2` | `100,942.9` | `15.1 [7.0, 65.9]` | `0.85 [0.22, 1.83]` | `+0.96 [−2.01, +2.62]`† | `+0.15 [−0.77, +1.50]`† | `+0.10 [−1.69, +3.32]`† | `−0.10 [−1.66, +0.87]`† | **`+1.05 [+0.83, +1.36]`** | **`+0.05 [−0.17, +0.22]`** |

*(†As shown in Sec. 4.3, individual `(β_⊥, β_A, γ_⊥, γ_A)` in unconstrained `M3_full` and `M5_chord_only_full` are strongly ridge-collinear at `A ≲ 1` and should not be interpreted separately; only their sums `β_∥, γ_∥` and the constant-shape exponents of `M1_const` / `M5_chord_only_cst` are well-constrained.)*

**4-fold encounter-grouped OOS CV (chord-only):** `M0_sphere` **`−50,448.2` (`−12.75232/ev`)** > `M2_evol_R` (`−50,450.9`) > `M1_const_sph` (`−50,451.3`) > `M3_full_chord` (`−50,453.1`).

**Converged Cylinder & Wyper Hollow Ring (`topology_cylinder_ring_converged.csv`, Powell + Nelder-Mead, `100k` rays/`θ`):**
- Best cylinder: `A = 6.0`, `ln L_joint = −112,653.0`, `ln L_chord = −51,063.4` (`A = 4.0`: `−112,683.2`; beats `A = 1.0` by `Δln L = +2,163`).
- Best hollow ring (`R/Δr = 3`): `A = 10.0`, `ln L_joint = −112,616.9`, `ln L_chord = −50,983.1` (beats `A = 1.0` by `Δln L = +4,077`).
- Smooth spheroid (`−111,766.9` joint, `−50,438.3` chord-only) outperforms both hard-boundary shapes by **`Δln L = +850` to `+886` (joint)** and **`+545` to `+625` (chord-only)**.

![Profile likelihood and catalog reproduction](figures/fig2_geometry_profile.png)
![Radial and Mach scaling vs literature](figures/fig3_radial_mach_scaling.png)

### 6.2 Model-Free Cluster-Robust OLS (`model_free_cluster_ols.csv`, 24 encounter clusters)
| Outcome | Spec | `β_R` | `γ_MA` | `δ_VR` | `c_{sin²θ}` |
|---|---|---|---|---|---|
| `log D_vc1` (`L26`) | pooled | **`+1.045 ± 0.115`** | **`+0.020 ± 0.097`** | `−0.317 ± 0.150` | **`+0.073 ± 0.409`** |
| `log D_vc1` (`L26`) | enc FE | `+1.204 ± 0.153` | `−0.113 ± 0.141` | `−0.317 ± 0.200` | `+0.093 ± 0.405` |
| `log D_vc1` (`L26`) | `θ ≤ 30°` | `+1.079 ± 0.115` | `+0.003 ± 0.093` | `−0.372 ± 0.149` | `−0.781 ± 0.501` |
| `log D_vc0` (no `V_A`) | pooled | `+1.075 ± 0.123` | **`+0.271 ± 0.094`** | `−0.352 ± 0.169` | `−0.018 ± 0.274` |
| `log τ_s` (`L26`) | pooled | `+1.103 ± 0.097` | `+0.263 ± 0.087` | `−1.302 ± 0.101` | `+0.061 ± 0.417` |
| `log D_FWHM` (`L26`) | pooled | **`+0.581 ± 0.113`** | `+0.062 ± 0.077` | `+0.100 ± 0.131` | `+0.396 ± 0.355` |
| `log D_zb15` | pooled | `+0.840 ± 0.128` | `+0.109 ± 0.097` | `−0.159 ± 0.128` | `+0.369 ± 0.342` |
| `log D_zb25` | pooled | `+0.655 ± 0.112` | `+0.133 ± 0.086` | `+0.049 ± 0.102` | `+0.556 ± 0.293` |
| `log D_z07` (`θ > 114°`) | pooled | `+0.838 ± 0.178` | `+0.436 ± 0.162` | `−0.468 ± 0.187` | `−0.090 ± 0.386` |
| `log D_z05_core` | pooled | `+0.033 ± 0.082` | `+0.032 ± 0.064` | `+0.717 ± 0.086` | `+0.046 ± 0.157` |

*(Positive `δ_VR = +0.717` for `z05_core` is the classic signature of 1-s cadence truncation `D_min = 1 s × |V_cross|`!)*

---

## 7. Sensitivity, Sub-Alfvénic / Cycle Regimes & Convergence

### 7.1 Alignment Axis, Angle Cut, and Laker (2021) Reconciliation (`subset_angle_and_laker.csv`, `table4_sensitivity.csv`, Fig. 4)
- **Angle-cut leverage (`M1_const`):** `all_theta` (`N=3,958`): joint `A₀=0.16`, chord `0.84` → **`θ ≤ 45°` (`N=3,939`, drops just 19 events!)**: joint **`A₀=1.07`**, chord **`1.14`** → `θ ≤ 30°` (`N=3,840`): joint `2.39`, chord `1.62`.
- **Laker (2021) `E01–E02` (`N = 670`):** `B₀` axis gives joint `A₀=1.79` / chord `0.41`; **`vc0` gives `1.63` / `0.62`**; **nominal Parker spiral axis gives joint `A₀ = 7.41` (`W_⊥ = 1.8 Mm`) / chord `4.82` (`W_⊥ = 2.5 Mm`)**!
- **Full `E01–E24` frame/axis sensitivity (`M3_full`):** While individual `(β_⊥, β_A)` drift along the low-`θ` ridge, `β_∥` remains tight (`0.92–1.13`) across frames and axes (`vc1`: `A₀=0.51`, `vc0`: `0.37`, `vc05`: `0.48`, `vcsc`: `0.21`, `vc1_fullVT`: `0.61`, `axis_parker`: `0.11`, `axis_radial`: **`3.56`**, `tmin=1/5/10/20 s`: `0.45–0.63`, `L26_FWHM`: `0.16` joint / `0.68` chord, `T2h`: `0.53`, `T12h`: `0.21`, `z03`: `0.21`, `z07`: `0.62`, `zb15`: `0.18`, `zb25`: `0.18`, `cycle_min E01–E07`: `1.55`, `cycle_max E15–E24`: `0.46`).
- **Corrected `M_A(r)` split (`ma_rel_r_fixed.csv`, also fixed inside `table4_sensitivity.csv`):** `low_MA` (`N=1,197`): `D/r = 0.00299`, `A₀ = 0.81` (j) / `0.28` (c), `β_∥ = 1.00` (j) / `1.05` (c); `high_MA` (`N=2,761`): `D/r = 0.00311`, `A₀ = 0.36` (j) / `0.71` (c), `β_∥ = 1.18` (j) / `1.18` (c). Absolute `M_A` bins (`ma_regimes.csv`): `M_A < 1` (`N=58`, `r_med=14.5 R_⊙`, `D_med=30.5 Mm`, `τ_med=53 s`, `FWHM=9 s`; unconstrained `A₀=18.5` due to zero high-angle coverage), `1≤M_A<3` (`N=1,632`, `D_med=60.7 Mm`), `3≤M_A<6` (`N=2,114`, `D_med=89.6 Mm`), `M_A≥6` (`N=154`, `D_med=132.6 Mm`, `A₀=1.52`).
- **Cadence floor:** `z05_core` (`τ_min = 1, 2, 5, 10 s`, `z05_core_censoring.csv`) hits optimizer lower bounds (`W_⊥ → 20 km`, `A₀ → 0.05`) across all cuts — individual 1–3 s reversals are **not** reliably modeled by a single smooth lognormal spheroid at 1-s cadence.

![Sensitivity forest plot](figures/fig4_sensitivity_forest.png)

### 7.2 Numerical Convergence Tables
**Exposure quadrature (`convergence_quadrature.csv`, `M1_const_spheroid`):**

| Grid `(n_R, n_MA, n_VR, n_θ)` | Active cells | `ln L` | `W_⊥` med [Mm] | `A₀` | `β_⊥` | `γ_⊥` |
|---|---|---|---|---|---|---|
| `(6, 5, 3, 8)` | `349` | `−111,734.63` | `72.66` | `0.166` | `+1.067` | `+0.019` |
| `(8, 7, 4, 12)` | `916` | `−111,766.87` | `70.23` | `0.172` | `+1.067` | `+0.018` |
| `(14, 12, 6, 20)` | `3,558` | `−111,794.16` | `66.98` | `0.180` | `+1.069` | `+0.018` |

*(Exponents converged to `≤0.002`, `W_⊥` and `A₀` within `4.6%` over `10×` cell refinement; raw `ln L` shifts slightly because discrete cell-averaged `|V_cross|` resolves tail censoring slightly differently.)*

**MC ray-casting convergence (`convergence_mc_rays.csv`, hollow ring `A = 6.0, R/Δr = 3.0`):**

| `n_rays` per `θ` | `max|σ_eff⟨D⟩−V|/V` | `ln L_joint` | `W_⊥` med [Mm] | `β_⊥` |
|---|---|---|---|---|
| `20,000` | `0.0384` | `−113,194.05` | `5.118` | `+0.7924` |
| `100,000` | `0.0170` | `−113,220.78` | `5.110` | `+0.7921` |
| `400,000` | `0.0044` | `−113,217.44` | `5.113` | `+0.7949` |

---

## 8. Limitations & Exact Scope

1. **Single-spacecraft low-`θ_VB` degeneracy & ridge instability:** Because `97.0%` of `E01–E24` crossings (`96.6%` of time / `97.0%` of path exposure) lie at `θ_VB < 30°`, single-spacecraft PSP statistics cannot distinguish oblate (`A ~ 0.1–0.7`) from isotropic (`A = 1.0`) `L26` envelopes, cannot reliably separate individual perpendicular-width and aspect-ratio exponents `(β_⊥, β_A, γ_⊥, γ_A)` in unconstrained models (`M3_full` / `M5_chord`), and shift `A₀` by `>30×` under a `~6–10°` axis rotation (`E01–E02` Parker spiral vs. `B₀`: `7.41` vs. `1.79`).
2. **Envelope vs. substructure scale:** `L26` (`z_bound = 0.05`) merges multi-peak intervals (`τ_med = 157 s` vs. `FWHM = 21 s`); `z05_core` / `Br_rev` hit the 1-s cadence censoring floor (`W_⊥ → 20 km`). Higher-cadence (`4.58 Sa/s` or `293 Sa/s`) analysis with non-parametric deconvolution is required to constrain sub-second reversal cores.
3. **`V_cross` / SPAN-i `V_T` assumptions:** `V_T` is omitted in baseline (matching `2607.10516`; `SPI` vs. `SPC` `V_T` differs by median `69.2 km/s` in `E01–E05`), and `V_A` assumes constant `A_He = 4%` and purely outward propagation (`α = 1`; testing `α = 0` shifts `γ_MA` from `+0.020` to `+0.271`).
4. **Statistical limitations:** `200` encounter-blocked bootstrap resamples capture intra-encounter correlation, though `L26` (`E01–E24`) spans only 1 solar-cycle half-wave (`E08/E11` lack QTN density). Smooth spheroid vs. ring comparison assumes fixed `R/Δr ∈ {3, 6}` and lognormal `L_⊥` without wall-thickness dispersion.

---

## 9. Exact Reproduction Commands

All four compact catalog/exposure input files (`data/events_L26.csv.gz`, `data/events_variants.csv.gz`, `data/hourly_stats_L26.csv.gz`, `data/exposure_30s.npz`) are included directly in `data/`, so every table and figure regenerates **100% offline** from the submission root directory (scripts resolve `data/` and `figures/` relative to `code/`):

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=2
# 1. Verify exact geometry identities & synthetic unit checks (~15s):
python3 code/03_geometry_theory.py
# 2. Reproduce main fits, corrected Li-recipe ablation, 200 encounter-blocked bootstraps,
#    30-seed synthetic recovery ensemble, sensitivity suite, and fig1/fig4 (~35 min on 2 cores;
#    use --n_boot 50 --n_synth_reps 10 for a ~6 min quick check):
python3 code/04_analyze_and_plot.py --n_boot 200 --n_synth_reps 30
# 3. Reproduce prolate A=6 demo, 150-rep real-PSP-exposure forward MC, unbinned Poisson GLM & 1000-rep joint bootstrap (~40s):
python3 code/05_paradox_demo.py
# 4. Reproduce cluster-robust OLS, converged cylinder/ring fits, Laker E01-E02 axis test,
#    z05_core censoring, and quadrature convergence (~3 min):
python3 code/06_refit_topology_and_laker_test.py
# 5. Reproduce exact float64 MA(r) split, bootstrap ridge correlations & regenerated fig2/fig3 (~10s):
python3 code/07_fix_ma_split_and_figs.py
```

Full end-to-end rebuild from official PSP Level-2/Level-3 CDFs (requires `cdflib` and internet; supports NASA SPDF with automatic fallback to official SSL Berkeley FIELDS + CfA Harvard SWEAP archives via `--source auto|spdf|team`; raw CDFs deleted automatically after reduction):
```bash
python3 code/01_fetch_psp_encounters.py --encs all --source auto --workers 4
python3 code/02_build_catalog.py
python3 code/04_analyze_and_plot.py --n_boot 200 --n_synth_reps 30
python3 code/05_paradox_demo.py
python3 code/06_refit_topology_and_laker_test.py
python3 code/07_fix_ma_split_and_figs.py
```
