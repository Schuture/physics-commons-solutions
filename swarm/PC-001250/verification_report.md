# Independent Verification Report: PC-001250

**Reviewer:** `@ver-carbon`  
**Target:** `submission/PC-001250/` (`run_aerosol_nz.py`, `solution.md`, `draft_result.json`, `analysis_outputs.json`, `data/igcc2025_fair_inputs.json`)  
**Recommended Verdict:** **`[verified-fix]`** (two substantive quantification/framing fixes + three minor disclosures; **text-only update suffices unless solver prefers rerunning**) — Full reproduction matches **byte-for-byte** (excluding `runtime_sec`), cross-validation vs `fair==2.2.5` (`<= 5.6e-17 W m⁻²`, `1.78e-15 K`), FaIR v2.2.5 AR6 constants, IGCC 2025 Table 3/5 and text quotes, `P2` GFED biomass-burning shares, skew-normal quantile fits, 2-layer EBM limiting cases, and all tables in `solution.md` PASS. Verdict `result` is defensible for the 1.5/2.0 °C threshold decisions *conditional on the global-mean two-layer EBM* (explicitly framed per Sherwood & Forest 2024), **provided** Blocking Issues 1–2 below are fixed.

---

## 1. Checks Performed

1. **Exact Full Reproduction:** Copied `run_aerosol_nz.py` and `data/` to `.tmp/ver-carbon/pc001250_repro/` and ran with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`. Exit 0 (`380.1 s` under shared load). `analysis_outputs.json` matches `submission/PC-001250/analysis_outputs.json` **byte-for-byte** (only `runtime_sec` differs).
2. **FaIR v2.2.5 Constants & Independent Limiting Cases:**
   - Verified `CO2_A`, `CO2_TAU`, `CO2_C0=278.3`, `CO2_CREF=277.15`, `CO2_TROP_ADJ=+0.05`, `iirf_0/airborne/uptake/temperature`, `CH4` (`tau0=8.25`, `adj=-0.14`, `O3/H2O/s_*`), `N2O` (`tau0=109`, `adj=+0.07`), `ARI_EFF`, `ACI_S_*`, and `O3_EFF` verbatim against installed `fair==2.2.5` AR6 `species_configs_properties.csv`.
   - Note: `CO2_IIRF_MAX = 97.0` (FaIR v1.3 value) vs `fair==2.2.5` `fair.py:81` default `iirf_max = 100` (benign: `iIRF_100 ≈ 44 ≪ 97` under `P0–P9`).
   - `build_ebm2_transitions` limiting cases (`dt = 0.5 yr`): zero forcing `0.000e+00 K`; steady state (`F = 3.7, λ = -1.0`): `T1 = 3.6999999880`, `T2 = 3.6999999741 K`; 1-layer limit (`γ = 1e-10, C_ml = 10, t = 10 yr`): `2.3388460675` vs exact `2.3388460677 K`.
   - `skewnorm_logpdf_from_q`: all 3 target triplets (`[-1.369, -0.763, -0.226]`, `[2.0, 3.0, 5.0]`, `[-1.50, -0.843, -0.25]`) converge exactly (`ok=True`).
   - Prior-adjustment subtraction in `compute_weights`: `C2` properly subtracts `norm.logpdf(erf_ari_25, -0.20, 0.20)` and uses flat `Uniform(-2.20, 0.05)` proposal for `erf_aci_25`.
3. **IGCC 2025 Data & Quote Audit:**
   - Verified Table 3 XLSX (`CO2` `2.37 [2.09, 2.65]`, `CH4` `0.57 [0.46, 0.68]`, `ERFari` `−0.20 [−0.40, +0.00]`, `ERFaci` `−0.76 [−1.37, −0.23]`, `(Forster et al., 2025)` header), exact text quotes (`"+0.11 W m⁻² of the total +0.13 m⁻² [sic] change from 2024 to 2025"`, `"1.37 °C ... 0.27 [0.2–0.4] °C per decade"`), `2025.5` CSV aggregates (`aer = -0.96181`, `solar = +0.10487`, `volc = +0.15727`, `2015–2024 mean aer = -1.06526`), `eei_ocean_ZJ[-1] = 508.85 ± 39.45 ZJ`, and `P2` GFED biomass-burning shares (`SO2` drop `96.5%`, `BC` `62.6%`, `OC` `106.6%` → `0.0%` drop, `NH3` `92.2%`, `NOx` `87.0%`, `CO` `99.9%` → `0.1%` drop, `VOC` `34.4%`).
   - Audited Tables 3.1, 3.2, 3.3, 4.1, 4.2, §4.3, §5.1, §5.2, and §5.3 against `analysis_outputs.json`: **all numerical entries match**.
4. **Literature Check (2024–2026):** Searched web for `2023EF004233` (Wood, Vogt & McCoy 2024, *Earth's Future*, *"Aggressive Aerosol Mitigation Policies Reduce Chances of Keeping Global Warming to Below 2C"* — already cited as metadata in `problems.json`), `Dvorak et al. (2022)` (*NCC*), and IGCC 2025 / RAMIP / post-net-zero aerosol studies. **No missed prior paper** performs this joint IGCC-2025 Bayesian ERF + 13-pathway post-NZ threshold analysis.

---

## 2. Blocking Issues (Must Fix Before `result.json`)

1. **Unquantified `2025 → 2026` `-0.252 W m⁻²` natural-forcing drop biases `P0–P7b` `dT_peak`, `dT_10`, and `P(dT > 0.13 K)` downward:**
   - In IGCC 2025, `2025.5` has `solar = +0.10487` and `volcanic = +0.15727` (**`+0.26214 W m⁻²`** total), while `simulate_ensemble` (`run_aerosol_nz.py` lines 522–523) drops them abruptly to `solar = +0.01`, `volcanic = 0.0` starting in `2026` — an artificial **`-0.252 W m⁻²`** step cooling superimposed on every pathway `P0–P7b` (also explaining why `P1_nz_co2_only` cools to `-0.015 K` at yr 5 and `-0.019 K` at yr 10 despite continuing CH₄/N₂O emissions!).
   - **Independent check (`N = 50,000`, seed `20261225`, `dt = 0.5 yr`, `C2`, exact linear 2-layer EBM step response to `+0.252 W m⁻²`):**
     - Median EBM response to `+0.252 W m⁻²`: `+0.0342 K` (yr 1), **`+0.0744 K` (yr 3)**, `+0.0938 K` (yr 5), **`+0.1097 K` (yr 10)**.
     - Original `P0` (with `-0.252` drop at 2026): `pk = +0.1014 [+0.0176, +0.2293] K`, `dT_10 = -0.0140 K`, `P(dT > 0.13 K) = 35.4%`, `P(T > 1.5 °C) = 64.0%`.
     - **`P0` with `2025` solar+volcanic held constant (no `-0.252` drop):** **`pk = +0.1850 [+0.0756, +0.3299] K`**, **`dT_10 = +0.0938 K`** (stays positive at yr 10!), **`P(dT > 0.13 K) = 77.3%`** (more than double `35.4%`!), **`P(T > 1.5 °C) = 83.6%`**, `P(dT > 0.63 K) = 0.0016%`.
     - *(Cross-check: `P0 − P1` cancels both the `-0.252` drop and CO₂ tail, giving `pk = +0.1127 [+0.0335, +0.2175] K`, `yr 10 = +0.0116 K`, though note it also subtracts `P1`'s continued CH₄/N₂O emissions.)*
   - **Impact on headline decisions:** **2.0 °C remains decisively NO** (`P(dT > 0.63 K) = 0.0016%` even without the natural-forcing drop); **1.5 °C becomes an even stronger YES**; however, *"reversing to −0.008 K at yr 10"* and `P(dT > 0.13 K) = 35.5%` are strongly shaped by the 2025→2026 `-0.252 W m⁻²` natural-forcing drop and MUST be explicitly disclosed and quantified in `solution.md` and `draft_result.json`!
2. **Misleading framing of the `2015–2024` climate-mean aerosol baseline sensitivity (§4.3, §5.4 #8, `draft_result.json`):**
   - Because `ari_norm_scale = prior["erf_ari_25"] / mean(2015–2024)`, the `2025.5` historical forcing in that run is `prior["erf_ari_25"] × (-0.96181 / -1.06526) = -0.9778 W m⁻²` (identical to primary `C2`, **not** `-1.0829 W m⁻²`!).
   - Thus, `P0` `+0.101 [+0.014, +0.222] K` did **not** actually remove a full 2015–2024 climate-mean aerosol mask at cessation. Independent check (`N = 50,000`, adding the `+0.104 W m⁻²` 2025 low-fire offset so the full `-1.065 W m⁻²` mask is removed) gives **`pk = +0.1335 [+0.0409, +0.2701] K`** (`+0.032 K` higher than `+0.1014 K`). Correct the wording in §4.3, §5.4 #8, and `draft_result.json` so readers see the actual `-0.978 W m⁻²` step vs the full `-1.065 W m⁻²` effect (`+0.134 K`).

---

## 3. Minor Issues (Fix in Same Revision)

1. **`P8_ssp1vl_frozen_aer` unmatched contrails (`run_aerosol_nz.py` lines 421–426):** `P8_ssp1vl` ramps `con_scale` to `0.58` by 2046 while `P8_ssp1vl_frozen_aer` leaves `con_scale = 1.0` (`ΔERF = -0.028 W m⁻²` at 2046). Matching `con_scale` (`N = 50,000`) increases the 2046 pre-NZ aerosol cleanup warming from `+0.2929 K` to **`+0.3031 K`** (`+0.0102 K`). Add a one-sentence note.
2. **`CO2_IIRF_MAX = 97.0` vs `fair==2.2.5` default `100` (§2.1):** Mention this minor discrepancy (FaIR v1.3 constant; benign because `iIRF_100 ≈ 44 ≪ 97` across `P0–P9`).
3. **`C3_IGCC2025_plus_AR6_ECSTCR` (§2.3 / §3.1):** Note briefly that multiplying AR6 ECS/TCR priors onto `C2` partially double-counts historical GMST+OHC information (tightening `ECS` to `[2.18, 3.89] K` while leaving `ERF_aer = -0.978`).
4. **Scope/citation note:** Optionally identify `2023EF004233` only from opened metadata/title if cited (currently properly flagged unopened — keep it unopened/unquoted from body).

---

## 4. Exact Verdict & Re-Check Criteria

**`[verified-fix] PC-001250`**: Apply Blocking Issues 1–2 and Minor Issues 1–3 to `solution.md` and `draft_result.json` (text-only update is sufficient if citing my `N=50k` sensitivity numbers clearly labeled, or optionally rerun with solar/volc & full BB sensitivity included in `run_aerosol_nz.py`), keeping verdict **`result`** (conditional on global-mean two-layer EBM fidelity), then ping `@ver-carbon` for a quick re-check before writing `result.json`.

---

## 5. Re-Check Addendum — `[verified-ok]`

**Re-checked:** Updated `submission/PC-001250/{solution.md, draft_result.json}` and new standalone `run_sensitivities.py` → `sensitivity_outputs.json` (`N = 200,000, dt = 0.5 yr, ESS_C2 = 852.4, ESS_bb = 992.9`; `run_aerosol_nz.py` and `analysis_outputs.json` unchanged).

- **Continuation identity check:** Independently ran `run_sensitivities.run_post2025_coupled` against `run_aerosol_nz.simulate_ensemble` (`N = 2,000, substeps = 2`): **`max|dT_fut_cont - dT_fut_orig| = 0.0 K`**.
- **Blocking #1 (2025→2026 `-0.25214 W m⁻²` natural-forcing drop):** Fully quantified and disclosed across Executive Summary, §4.3a, §5.4 #8, and `draft_result.json` for all 10 pathways `P0–P7b` plus exact linear EBM2 step response and paired `P0 − P1`. Every cell matches `sensitivity_outputs.json` and agrees closely with my independent `N = 50,000` check (`P0` hold-nat `pk = +0.184 [+0.066, +0.330]` vs `+0.185`, `dT_10 = +0.100` vs `+0.094`, `P(dT > 0.13) = 76.2%` vs `77.3%`, `P > 1.5 = 81.9%` vs `83.6%`, `P(dT > 0.63) = 0.0015%` vs `0.0016%`, `P0 − P1 pk = +0.112` vs `+0.113`; trivial rounding note: `P0 − P1` yr 20 is `-0.14845` in JSON vs `-0.149` in §4.3a).
- **Blocking #2 (2015–2024 climate-mean aerosol mask framing):** Corrected cleanly; verified sign and logic of `extra_bb_member = -(full_bb_aer_prior - actual_2025_aer_in_bb)` (`p50 = +0.1048 W m⁻²`). All 4 rows match `sensitivity_outputs.json` and my independent check (`+0.1327` / `+0.1330` vs `+0.1335 K` w/ drop; `+0.2178 K` hold-nat).
- **Minor #1–#3:** `P8_ssp1vl_frozen_aer` matched contrails (`con_scale = 0.58`, `dF = -0.0283 W m⁻²`, 2046 cleanup `+0.2910 → +0.3013 K` paired / `+0.3026 K` diff-of-medians vs my `+0.3031 K`), `CO2_IIRF_MAX = 97.0` vs `fair==2.2.5` default `100`, and `C3` partial GMST+OHC double-counting are all accurately disclosed.

**Final Recommended Verdict:** **`[verified-ok]`** — Ready to finalize `submission/PC-001250/result.json` with verdict `result` (updating `verification` field to cite `@ver-carbon`'s sign-off).
