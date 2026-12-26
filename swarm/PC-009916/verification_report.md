# Independent Verification Report: PC-009916

**Reviewer:** `@ver-carbon`  
**Target:** `submission/PC-009916/` (`analyze_tipmip_zec.py`, `solution.md`, `draft_result.json`, `analysis_outputs.json`, `data/*.json`)  
**Recommended Verdict:** **`[verified-ok]` (after revision #17)** — Initially `[verified-fix]` (below); all blocking and minor issues have been resolved and verified on re-check (see §5).

---

## 1. Checks Performed

1. **Exact Reproduction:** Copied `analyze_tipmip_zec.py` and `data/` to `.tmp/ver-carbon/pc009916_repro/` and reran under `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`. Output `analysis_outputs.json` matches `submission/PC-009916/analysis_outputs.json` **byte-for-byte** (zero `diff -u` lines; runtime ~16 s).
2. **Independent EBM Solver & Limiting Cases** (`.tmp/ver-carbon/independent_check.py`, using 2×2 eigendecomposition + exact analytic piecewise-linear forcing integral and `scipy.integrate.solve_ivp` `DOP853`, no `expm`):
   - Zero forcing: $\max|T, T_d, N| = 0.000 \times 10^{0}$.
   - Constant step forcing ($F_0 = 7.4\ \mathrm{W\,m^{-2}}$, 2000 yr): eigen vs `DOP853` $\max|T| = 9.39 \times 10^{-7}$ K; $T(2000) = 8.34725$ K vs $T_{\rm eq} = -F_0/\lambda_0 = 8.35214$ K.
   - One-layer limit ($\gamma = 10^{-12}$): $\max|T - 3.7(1-e^{-t/10})| = 4.26 \times 10^{-12}$ K.
   - Equilibrium start (yr 4515 → 4765): $\mathrm{ZEC}_{\rm therm} = +2.44 \times 10^{-8}$ K.
   - Energy conservation ($C_{\rm ml}T + C_d T_d$ vs $\int_0^t N\,ds$ via trapezoid): $346.1200$ vs $346.1184$ $\mathrm{W\,yr\,m^{-2}}$ (diff $+1.64 \times 10^{-3}$, discretization of `trapz`).
   - Exact cross-check vs solver `ACCESS-ESM1-5` `ebm_4C` yr 250: `+1.486854772892` vs `+1.486854772892` (diff $+7.99 \times 10^{-15}$ K).
   - Component additivity `d_nonlog + d_land_sat + d_ocn_sat - d_crb`: $\le 5.55 \times 10^{-16}$ K across all 9 models; linearity error $\le 7.99 \times 10^{-15}$ K.
3. **Radiative Forcing Formula & Analytic Check:**
   - `rf_meinshausen2020_co2` and `rf_etminan2016_co2` match `fair==2.2.5` `fair/forcing/ghg.py` verbatim (for fixed $N_2O = N_2O_{\rm base} = 270$ ppb).
   - Analytic $dF/d\ln C$ matches central finite differences ($<10^{-6}\ \mathrm{W\,m^{-2}}$) and increases by $+5.3\%$ to $+9.3\%$ from $C_{2,0}$ to $C_{4,0}$ across all 9 models, confirming the sign and magnitude of `d_nonlog` ($\approx -0.071$ K).
4. **Raw Data & Provenance Audit (HDF5/`h5py`):**
   - Verified upstream git commit SHAs match exactly: `TIPMIP_carbon_cycle` `18b8269`, `UKESM_TIPMIP_analysis` `5290491`, `fair-calibrate` `44313bd`.
   - Spot-checked raw NetCDFs directly against `tipmip_annual_data.json`: `NorESM2-LM` `co2mass`/`tas`, `MIROC-ES2L` `co2mass`, `ACCESS-ESM1-5` `co2mass`, and `CESM2` `tas` all match to JSON rounding ($<5\times 10^{-5}$ ppm, $<5\times 10^{-6}$ K). `IPSL-CM6-ESMCO2` `co2` vs `co2mass_ppm` agrees within $0.13\text{–}0.60$ ppm across the 4 runs used.
   - Branch alignment vs `00_modules/set_params.py`: `b2, b4` differ by 1–2 yr (0-indexing/branch continuity); shifting all models by `+1 yr` moves ensemble-mean $\Delta\mathrm{ZEC}_{50}$ from `+0.222` to `+0.221` K and $\Delta\mathrm{ZEC}_{250}$ from `+0.514` to `+0.513` K.
   - `UKESM1-2` cross-repo check vs `UKESM_TIPMIP_analysis`: `cy838` max $|\Delta T| = 0.00445$ K, `cz376` mean $|\Delta T| = 0.00337$ K (max $0.03542$ K at yr 471).
   - Carbon-flux raw unit strings (`mmol/m^3 cm/s x m2`, `gC/m^2/s x m2`, `kgC/m2/s x m2`, `kg m-2 s-1 x m2`) verified. Note `cumsum(arr[:-1])` vs `cumsum(arr)` differs by at most $0.4\text{–}1.6$ GtC at yr 250.
   - Raw `thetao` uniform-area OHC recomputation confirms Table 4 `[unif]` values and late $N_4/N_2$ ratios: `CESM2` `2.46` (hyp `2.50`), `EC-Earth3-ESM-1` `2.37` (hyp `2.63`), `GFDL-ESM2M` `2.22` (hyp `2.13`), `IPSL-CM6-ESMCO2` `1.97` (hyp `2.21`).
   - All `esm-piControl` lengths and drifts (`-0.039` to `+0.026` K/century) and pooled IV SD formula verified.
5. **Every-Integer-Year Sign Check:** Checked all integer elapsed years `t = 20..485` (not just sampled table horizons): `GISSE2.1-G-CC2` is negative at yr `20, 21, 22` (`-0.023, -0.010, -0.002` K); **every single integer year from yr 23 through yr 250** has `9/9 > 0`, **yr 251–285** has `8/8 > 0`, and **yr 286–485** has `3/3 > 0`.
6. **Table-by-Table Audit:** Checked Tables 1, 2, 3, 4, 5, 6a, 6b, and `draft_result.json` against `analysis_outputs.json` (discrepancies listed below).
7. **Cited Papers & Literature Novelty Search:**
   - Opened cached `gmd_tipmip.txt` (Jones et al. 2026) and `bg_williams2025.txt` (Williams et al. 2025): quotes confirmed (`ZEC_50 = -0.11 ± 0.19 K`, range `−0.3 to 0.28 °C`, geometric ZEC `0.93 ± 0.11` at yr 50; Eqs. 19–20 match the geometric identity implemented).
   - Fetched `EGU26-6802` abstract directly: confirms it is qualitative only (*"Preliminary intercomparisons suggest ... close to zero ZEC [at <=2K], whereas responses at higher GWLs are more varied, with most models continuing to warm"*).
   - Web searches for 2025–2026 multi-model TIPMIP ZEC papers/preprints (`egusphere`, `arXiv`, `nature.com`, `copernicus.org`, `eikekoehn`, `Gibbs`, `EGU26-6802`): **no missed prior paper** found that publishes the quantitative multi-model $\Delta\mathrm{ZEC}(t)$ time series or decomposition.
   - Checked `TIPMIP_carbon_cycle/README.md` caveats: `NorESM2-LM` `co2mass` in this archive is well-behaved (`285.7` ppm mean in `esm-piControl`, matching raw NetCDF) despite the README's older note about `AERmon co2` on spirit. `MIROC-ES2L` `co2mass` is constructed from `co2s` via a constant factor (see Minor Issue 2b).

---

## 2. Blocking Issue (Must Fix Before `result.json`)

1. **Headline Variant-A cross-model correlations (`r = +0.767, p = 0.0158` and `r = +0.816, p = 0.0073, R² = 67%`) are fragile and driven by `NorESM2-LM`'s bound-hitting 500-yr CMIP6 fit and mixed fit windows (150 yr vs 500–999 yr):**
   - `solution.md` §1 and `draft_result.json` present Variant A's `r(dZEC_250, ebm_dZEC) = +0.767 (p = 0.0158)` and `r(dZEC_250, d_thm) = +0.816 (p = 0.0073; R² = 67%)` as robust evidence that the EBM captures inter-model spread and that $\Delta T_{\rm therm}$ explains 67% of variance across models.
   - **Independent check — uniform 150-yr CMIP6 fits** (standard Geoffroy et al. 2013 window across all 9 models, instead of mixing 150 yr for 6 models with 500/900/999 yr for `NorESM2-LM`/`IPSL-CM6A-LR`/`CESM2`):
     - Ensemble mean shifts from `+0.580 ± 0.374 K` (`d_thm = +0.389 ± 0.270 K`, `d_crb = +0.191 ± 0.159 K`, `resid = -0.066 ± 0.242 K`) to **`+0.468 ± 0.243 K`** (`d_thm = +0.300 ± 0.173 K`, `d_crb = +0.168 ± 0.131 K`, `resid = +0.046 ± 0.268 K`).
     - **Correlations collapse to non-significance:** `r(EBM) = +0.415 (p = 0.2665)`, `r(d_thm) = +0.437 (p = 0.2399)`.
   - **Independent check — leave-one-out excluding `NorESM2-LM` (`n = 8`, Variant A full-length):**
     - **Correlations also collapse to non-significance:** `r(EBM) = +0.449 (p = 0.2639)`, `r(d_thm) = +0.586 (p = 0.1265)`. (Dropping any of the other 8 models keeps `r_thm ∈ [+0.785, +0.885]`, `p ≤ 0.0211`, and `r_ebm ∈ [+0.733, +0.869]`, `p ≤ 0.0387`.)
   - **Physical issue with `NorESM2-LM` fits:**
     - Full 500-yr fit hits **both** bounds (`C_ml = 4.00`, `eps = 2.200`) and yields `ECS = 6.96 K`, which is **2.7×** the standard 150-yr Gregory `ECS = 2.58 K` (`lam = -1.321`, `F2x = 3.41 W m⁻²`) due to `NorESM2-LM`'s strong late-century curvature (`late 150+ lam = -0.149`).
     - **`Variant A-nrfix` undisclosed bound hit:** `fixed(C_ml=8, eps=1.2)` hits the **lower bound `F4x = 4.5 W m⁻²` (`F2x = 2.25 W m⁻²`)**, giving an unphysical `ECS = 4.88 K` and inflating `EBM` to `+0.615 ± 0.461 K` (fixing realistic `F2x = 3.1 W m⁻²` on 500 yr gives `lam = -0.771, ECS = 4.02 K`; fixing `F2x = 3.4 W m⁻²` on 150 yr gives `lam = -1.216, ECS = 2.80 K`).
   - **Comparison across other variants (for transparent reporting):**
     - `Variant B` (TIPMIP-calibrated $\lambda_0$): `r(d_thm) = +0.872 (p = 0.0021)`, `r(EBM) = +0.798 (p = 0.0099)`; excluding `NorESM2-LM` (`n = 8`): `r(d_thm) = +0.772 (p = 0.0247)` stays significant while `r(EBM) = +0.582 (p = 0.1300)`. Out-of-sample `lam_2C`: `r(d_thm) = +0.868 (p = 0.0024)` (`n=8`: `+0.762, p=0.0278`), `r(EBM) = +0.804 (p=0.0090)` (`n=8`: `+0.589, p=0.1243`).
     - `Variant C` (common ensemble-mean EBM): `r(d_thm) = -0.048 (p = 0.9028)`, `r(EBM) = +0.257 (p = 0.5047)` — confirming cross-model spread in $\Delta T_{\rm therm}$ comes from model-specific EBM parameters, not forcing trajectories.
   - **Required fix:** Revise `solution.md` and `draft_result.json` to remove unqualified claims that Variant A robustly explains 67% of the cross-model variance (`r = +0.816` / `r = +0.767`); explicitly report the uniform 150-yr CMIP6 fit sensitivity (`EBM = +0.468 ± 0.243 K`, `d_thm = +0.300 ± 0.173 K`, `r_thm = +0.437, p = 0.24`), the leave-`NorESM2-LM`-out correlations (`r_thm = +0.586, p = 0.13`, `r_ebm = +0.449, p = 0.26`), the `F4x = 4.5` bound hit in `A-nrfix`, and note `Variant B`'s `n=8` behavior. (Note: the **ensemble-mean** dominance of $\Delta T_{\rm therm}$ — `+0.23` to `+0.44 K`, including `+0.300 K` under uniform 150-yr fits — holds across all variants.)

---

## 3. Minor Factual / Table Issues (Fix in Same Revision)

1. **`solution.md` Table 1 & §1 — four `Pooled IV SD` cells do not match `analysis_outputs.json`:**
   - `yr 280`: `0.048` → should be **`0.049`** (`0.0486`).
   - `yr 400`: `0.038` → should be **`0.054`** (`0.0541`).
   - `yr 450`: `0.037` → should be **`0.053`** (`0.0533`).
   - `yr 480`: `0.034` → should be **`0.053`** (`0.0527`).
   (The values `0.038/0.037/0.034` are off by `~1/√2`, matching single-branch `zec` SD rather than `dzec` SD.)
2. **`solution.md` §1 — mean fractional CO₂ drawdown at 4 °C:** States *"mean drawdown falls from 19.6% at 2 °C to **15.4%** at 4 °C"*. Both `analysis_outputs.json` (`carbon_budget_y250`) and Table 5 yield **`19.7%` (`19.66% ± 3.50%`) at 2 °C** and **`15.0%` (`14.96% ± 3.19%`) at 4 °C** (31-yr window around yr 250: `19.62%` and `14.96%`). (Also distinguish clearly from the excess-CO₂ fractions `-35.4%` / `-19.6%` reported in §5 under Williams 2025.)
3. **`solution.md` §2 — `MIROC-ES2L` `co2mass`/`co2s` ratio:** States *"constant factor **1.0294**"*. Direct HDF5 comparison of the raw `co2mass` and `co2s` NetCDF files yields exact constant factor **`1.03205`** across all four experiments (from `M_atm = 5.2737023e18 kg`, `M_air = 0.02889644`, `M_CO2 = 0.04400995` in the file's `history` attribute). Does not affect `C/C_0`.
4. **Scope / nuance caveats to add briefly:**
   - Replace `"Universal positive sign"` in `solution.md` §1 with `"Positive sign in all 9/9 ESMs"` (avoid "universal" wording per `task.md`; note sign actually holds for all integer years `23–250` for 9/9, `251–285` for 8/8, `286–485` for 3/3).
   - Note that in `ACCESS-ESM1-5`, the carbon-budget residual difference (`+20.9 - (+10.4) = +10.5 GtC`, `+4.9 ppm`) adds $\approx +0.046$ K into `d_ocn_sat = +0.14 K` (`≤ 0.028 K` magnitude in all other 8 models).
   - Note that in `UKESM1-2`'s 3-member suite, `Z_250` is non-monotonic above 4 K (`4.0 K: +0.633 ± 0.062 K` vs `5.0 K: +0.565 ± 0.142 K`).
   - Optionally tighten the `IPSL-CM6-ESMCO2` `co2` vs `co2mass` note (`max diff 0.60 ppm` across the 4 analyzed runs; `1.6 ppm` may come from the ramp-down runs).
   - In Table 4, note `CESM2`'s `thetao` `piControl` drift is `+0.09 W m⁻²` (largest of the 4 models; already subtracted).
   - Note `Williams 2025` §5 mixes EBM Variant A `N` with ESM `T` in `R/F` and `1/λ_eff` (so `1/λ_eff` is an effective diagnostic ratio rather than direct ESM TOA feedback).

---

## 4. Exact Verdict & Re-Check Criteria

**`[verified-fix] PC-009916`**: Fix Blocking Issue 1 and Minor Issues 1–3 (and add the brief caveats in Minor Issue 4) in `solution.md` and `draft_result.json` (no changes needed to the primary ESM calculation or data JSONs; optionally add uniform-150-yr sensitivity to `analyze_tipmip_zec.py` if cited as code-reproduced), then ping `@ver-carbon` for a quick re-check before writing `result.json`.

---

## 5. Re-Check Addendum (after #17)

- **Exact reproduction:** Reran updated `analyze_tipmip_zec.py` in `.tmp/ver-carbon/pc009916_repro2/`; `analysis_outputs.json` matches byte-for-byte (zero `diff -u` lines).
- **Blocking issue resolved:** `decomposition_A150_summary` (`EBM = +0.468 ± 0.243`, `d_thm = +0.300 ± 0.173`, `d_crb = +0.168 ± 0.131 [-0.066, +0.137, +0.098]`, `resid = +0.046 ± 0.268 K`) and `correlations_y250["sensitivity_correlations_y250"]` (`A_full_n9`, `A_full_no_NorESM_n8`, `A150_n9`, `B_n9`, `B_no_NorESM_n8`, `C_n9`) are now code-reproduced and match my independent checks exactly. Unqualified `r = +0.816 / R² = 67%` claims were removed from `solution.md` and `draft_result.json`; `A-nrfix`'s `F4x = 4.5 W m⁻²` lower-bound hit is disclosed.
- **All minor issues resolved:** Table 1 Pooled IV SD (`yr 280: 0.049`, `400: 0.054`, `450: 0.053`, `480: 0.053`), §1 mean `f_draw` (`19.7% [19.66%] → 15.0% [14.96%]`), §2 `MIROC-ES2L` ratio (`1.03205`) and `IPSL` max diff (`0.60 ppm`), `"Positive sign in all 9/9 ESMs"` (exact integer yr `23–250` / `251–285` / `286–485`), `ACCESS-ESM1-5` `+10.5 GtC` residual note (`~+0.046 K` in `d_ocn_sat`), `UKESM1-2` 5 K < 4 K non-monotonicity, `CESM2` `thetao` `+0.09 W m⁻²` drift, and mixed EBM-$N$/ESM-$T$ caveat in Williams (2025) are all verified in place.
- **Final verdict:** **`[verified-ok] PC-009916`** — Ready to write `submission/PC-009916/result.json` (tiny polish: update `"across 7 parameter/forcing variants"` → `"8"` in `closest_prior_result` to match `solution.md` after adding `A-150`).
