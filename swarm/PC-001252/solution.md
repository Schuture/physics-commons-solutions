# PC-001252: Carbon-Cycle Tipping and Warming as CO₂ Emissions Decline

**Verdict:** `partial`  
**Problem statement:** After net human CO₂ emissions reach zero, land and ocean carbon uptake gradually reduce atmospheric CO₂. Widespread vegetation dieback could release stored carbon, and abrupt changes in ocean circulation could alter oceanic CO₂ uptake or release. *How would these processes change atmospheric CO₂ and the resulting surface-temperature trajectory as emissions fall, especially along pathways with weaker mitigation? Target: contribution of these natural carbon-cycle changes under specified emissions histories.*

**Distinctness from PC-009916:** PC-009916 attributes the global warming-level dependence of the Zero Emissions Commitment ($\Delta\mathrm{ZEC} = \mathrm{ZEC}_{4^\circ\mathrm{C}} - \mathrm{ZEC}_{2^\circ\mathrm{C}}$) between thermal/heat-uptake and total carbon forcing. This work isolates specifically (i) **terrestrial vegetation dieback, soil carbon release, and overshoot hysteresis** (separating warming-driven post-cessation losses from CO₂-drawdown losses during negative emissions), (ii) **AMOC weakening/collapse and ocean carbon-pump / vertical-stratification changes**, and (iii) **counterfactual $\Delta\mathrm{CO}_2(t)$, $\Delta T_{\mathrm{CO}_2}(t)$, feedback amplification, and additional CDR budgets** across declining-, zero-, and negative-emissions pathways (`gwl2p0`, `gwl4p0`, `2dn`, `4→2`) and $\mathrm{ECS} \in \{2,3,4,5\}\,\mathrm{K}$.

---

## 1. Executive Summary of Main Quantitative Results

1. **Fundamental competing nonlinearity along weaker-mitigation pathways ($\Psi_{4^\circ\mathrm{C}/2^\circ\mathrm{C}}$):**
   - For a *fixed-size* exogenous carbon-cycle release $\delta C_{\mathrm{nat}}$ added as emissions stop, two nonlinearities compete: **rising ocean Revelle buffer factor** ($R: 9.50 \to 11.15 \to 14.47$ from 280 → 450 → 900 ppm, raising the 200-yr airborne fraction by **1.47×** at 4 °C vs 2 °C in the Millar/AR6 coupled IRF; equilibrium ocean-only $\mathrm{AF}_{\mathrm{eq}}$ rises **1.66×** from 450 to 900 ppm) amplifies **$\Delta\mathrm{CO}_2$**, while **logarithmic radiative forcing** ($\partial F/\partial C \propto 1/C_{\mathrm{bg}}$, scaling by $C_{2}/C_{4} = 0.576$ for 579 vs 1005 ppm) dilutes **$\Delta T/\Delta\mathrm{CO}_2$**.
   - **Exact net result (fixed pulse size):** Weak mitigation (`gwl4p0`) yields **+40% to +47% larger $\Delta\mathrm{CO}_2$** than `gwl2p0` (`veg_100PgC_50y`, $\mathrm{ECS}=3\,\mathrm{K}$: $t{+200}$ $\Delta\mathrm{CO}_2$ ratio $= 1.468$; compound 200+150 PgC peak $\Delta\mathrm{CO}_2$ ratio $= 1.396$, both peaking at pulse end yr 199), **but 17% to 24% smaller marginal warming $\Delta T/\delta C_{\mathrm{nat}}$ over the first 350 yr** ($\Psi_{\mathrm{eq}}(900/450)=0.828$; dynamic $\mathrm{ECS}=3\,\mathrm{K}$ $\Delta T_{4\mathrm{C}}/\Delta T_{2\mathrm{C}} = 0.763$ at $t{+100}$, $0.805$ at $t{+200}$, $0.833$ at $t{+349}$ on `veg_100PgC_50y`, and $0.826$ at year 349 on compound 350 PgC; ocean-only median-TIPMIP IRF check gives $0.671$ at $t{+200}$ on `veg_200PgC_100y`), narrowing to **12% to 14% smaller at 2,000-yr maxima** at $\mathrm{ECS}=3\,\mathrm{K}$ ($\Delta T_{4\mathrm{C}}/\Delta T_{2\mathrm{C}} = 0.864$ on `veg_100PgC_50y` and $0.878$ on compound 350 PgC).
   - **Why weaker mitigation still faces larger *total* tipping risk and damage:** Lower-mitigation pathways cross multiple tipping thresholds (Ritchie et al. 2026 Table 1: Amazon 3.5 °C [2.0–6.0 °C], boreal forest 4.0 °C [1.4–5.0 °C], AMOC 4.0 °C [1.4–8.0 °C]) and drive much larger *realized* post-cessation land losses in TIPMIP ESMs (e.g., GFDL-ESM2M −173.5 PgC in `4C` vs −5.8 PgC in `2C`; ACCESS-ESM1-5 −117.3 vs −10.1 PgC; NorESM2-LM −61.2 vs +63.3 PgC).

2. **AMOC weakening suppresses ocean carbon sink efficiency across TIPMIP Phase 1 (`n = 8` ESMs with AMOC):**
   - Using the **within-model 270-yr normalized efficiency ratio** $\eta_{\mathrm{ocn}}(4\mathrm{C})/\eta_{\mathrm{ocn}}(2\mathrm{C})$ (where $\eta_{\mathrm{ocn}} = \int \mathrm{fgco2}\,dt / \int (\mathrm{CO}_2 - \mathrm{CO}_{2,\mathrm{piC}})\,dt$ cancels baseline diffusivity and basin-geometry differences), stronger AMOC weakening from 2 °C to 4 °C tightly tracks stronger ocean sink suppression:
     - $\Delta\mathrm{AMOC}_{\mathrm{end}}(4\mathrm{C}-2\mathrm{C})/\mathrm{AMOC}_{\mathrm{piC}}$ vs $\eta_{4\mathrm{C}}/\eta_{2\mathrm{C}}$: **Pearson $r = +0.924$ ($p = 0.0011$), Spearman $\rho = +0.738$ ($p = 0.0366$), LOO $r \in [+0.723, +0.972]$**.
     - **Leave-GISS-out (`n = 7`):** $r = +0.723$ ($p = 0.0666$), $\rho = +0.607$ ($p = 0.148$).
     - **Partial correlations controlling for confounders (`df = 5`):** controlling for $\Delta\mathrm{CO}_{2}(4\mathrm{C})/\Delta\mathrm{CO}_{2}(2\mathrm{C})$ gives $r_p = +0.863$ ($p = 0.0124$); controlling for $\Delta T(4\mathrm{C})-\Delta T(2\mathrm{C})$ gives $r_p = +0.917$ ($p = 0.0036$). Log-CO₂-normalized $\eta_{\ln,4\mathrm{C}}/\eta_{\ln,2\mathrm{C}}$ gives $r = +0.898$ ($p = 0.0024$).
   - **Out-of-sample within-model `2C+2dn → 4C` prediction (`r_u`-sensitive range):** Because **9/9** `2C+2dn` fits hit the lower bound $r_u = 0.0000$, pre-branch `up2p0` rampup misfits at `4C` start are substantial in several models (`GISSE2.1-G-CC2`: `rmse4C = 144.4 ppm`; `GFDL-ESM2M`: `70.8 ppm`; `EC-Earth3`: `63.0 ppm`; `NorESM2-LM`: `57.6 ppm`; `MIROC`: `39.3 ppm`). At `r_u = 0.0000`, **GISSE2.1-G-CC2** (AMOC −77% at 4 °C yr 240–270, only recovering to −46% at end of `4dn`) shows **+131.8 PgC (+34.4%) suppressed uptake** (**+39.5 ppm CO₂, +0.151 K CO₂-driven warming**, $\mathrm{ECS}=3\,\mathrm{K}$, excluding dynamical AMOC cooling), vs `GFDL-ESM2M` **−61.7 PgC (−11.8%, −22.1 ppm, −0.064 K)**. Enforcing Millar's $r_u = 0.019\,\mathrm{yr/PgC}$ (directly computed in `analyze_carbon_tipping.py`) reduces `GISSE2.1-G-CC2`'s absolute 4C suppression to **+43.0 PgC (+14.6%, +14.2 ppm, +0.054 K)** while shifting all other 7 AMOC ESMs negative (**−14.7 to −168.0 PgC**, plus `MIROC-ES2L` −94.5 PgC; median **−41.3 PgC**). Thus `GISSE2.1-G-CC2`'s absolute suppression spans **`+43 to +132 PgC` (`+14 to +40 ppm`, `+0.05 to +0.15 K`)**, while remaining a clear relative outlier (`+84 to +137 PgC` above the 9-model median, `+84 to +140 PgC` above the other-7 AMOC median; `+194 to +211 PgC` above `GFDL-ESM2M`).
   - **Negative-emissions drawdown (`4dn`):** AMOC recovery overshoot (`+13%` to `+42%` above `piControl` in 7 recovering models) vs continued suppression in `GISSE2.1-G-CC2` (`−46%`) correlates with ocean CO₂ outgassing efficiency $\eta_{4\mathrm{dn}}$ ($r = -0.769$, $p = 0.0258$, though largely driven by `GISS`: LOO $r_{\max} = -0.284$).

3. **Post-cessation land carbon loss vs CO₂-drawdown starvation & `4→2` overshoot source:**
   - **Warning on `4dn` vegetation loss:** During active negative emissions (`gwl4p0-50y-dn2p0`), `cVeg` falls **−48.5% to −84.4%** across the 8 models with `cVeg` as CO₂ drops to 147–259 ppm and $\Delta T$ returns near 0 °C — **CO₂-starvation drawdown, NOT warming-driven dieback.**
   - **Zero-emissions `gwl4p0` (warming-driven loss):** **6/9 models** (raw) / **5/9 models** (`piControl`-drift-corrected; `MIROC-ES2L` flips from −23.0 to +13.2 PgC) have net cumulative land carbon *loss* (budget-consistent `F_land < 0`; raw / `piC`-drift-corrected): `GFDL-ESM2M` **−173.5 / −165.2 PgC** (dominated by `cSoil` −146.8 PgC, −9.5%), `ACCESS-ESM1-5` **−117.3 / −117.3 PgC** (inferred; `cVeg` −36.4, `cSoil` −41.4 PgC), `NorESM2-LM` **−61.2 / −31.1 PgC** (`cSoil` −85.2 PgC partly offset by `cVeg` +29.2 PgC), `MIROC-ES2L` **−23.0 / +13.2 PgC** (`cVeg` −57.8, `cSoil` +32.6 PgC), `EC-Earth3-ESM-1` **−12.1 / −11.5 PgC** (`cVeg` −48.3, `cSoil` +17.6, `cLitter` +20.3 PgC), and `GISSE2.1-G-CC2` **−11.7 / −11.3 PgC**. Propagated through each ESM's calibrated ocean-only IRF ($\mathrm{ECS}=3\,\mathrm{K}$, raw fluxes), post-cessation land losses add **+49.0 ppm / +0.187 K** (`GFDL-ESM2M`; drift-corr. +46.5 / +0.177 K), **+34.2 ppm / +0.173 K** (`ACCESS-ESM1-5`), and **+28.6 ppm / +0.074 K** (`NorESM2-LM`; drift-corr. +17.9 / +0.039 K), while `MIROC-ES2L` shifts from +9.8 / +0.026 K raw to −2.8 / −0.016 K drift-corrected (see §3.2 for `4→2` drift-corrected values).
   - **Striking `4→2` post-rampdown land carbon source (overshoot relaxation):** After negative emissions stop at 2 °C (`gwl4p0-50y-dn2p0-gwl2p0`), **6 of 9 models** (both raw and `piControl`-drift-corrected; all except `ACCESS-ESM1-5` +22.5 PgC over 500 yr, `GISSE2.1-G-CC2` +10.6 PgC [drift-corr. +11.0 PgC; calendar-day-weighted +3.5 PgC] over 300 yr, and `UKESM1-2` +4.4 PgC over 162 yr) turn into **persistent net land carbon sources (−41.8 to −212.9 PgC)** as atmospheric CO₂ rebounds (+1.8 to +42.7 ppm across the 8 models with `co2mass` in `4→2`, while `GISSE2.1-G-CC2` lacks `co2mass` in `4→2` with a budget-implied +14.9 ppm): `NorESM2-LM` **−212.9 PgC (+60.3 ppm, +0.344 K CO₂-driven warming out of +1.16 K total warming!)**, `IPSL-CM6-ESMCO2` **−119.7 PgC (+26.7 ppm, +0.232 K)**, `MIROC-ES2L` **−116.6 PgC (+30.9 ppm, +0.199 K)**, `CESM2` **−115.5 PgC (+29.4 ppm, +0.265 K out of +0.67 K total!)**, `EC-Earth3-ESM-1` **−75.5 PgC (+15.7 ppm, +0.154 K)**, and `GFDL-ESM2M` **−41.8 PgC (+8.5 ppm, +0.074 K)**. Note that naive end-state `cLand(4→2) − cLand(2C)` differences are **strongly confounded by cumulative-emissions/CO₂ mismatches** ($\Delta E_{\mathrm{cum}}$ ranges from **−351 PgC** in `GFDL` to **+487 PgC** in `NorESM2-LM`).

4. **Canonical tipping benchmarks, feedback amplification, and additional CDR (`ECS = 2–5 K`):**
   - **Compound tipping (200 PgC vegetation dieback over 100 yr + 150 PgC AMOC ocean release over 200 yr = 350 PgC):**
     - **Year-349 warming** ($t{+349}$, matching the 300–500 yr TIPMIP horizon with zero `iIRF100` cap hits across all ECS = 2–5 K; warming is still rising at year 349 except on `4→2` at `ECS = 2 K`, which reaches an early local maximum of **+0.366 K** at yr 202 before easing to **+0.352 K** at yr 349):
       - `2C`: peak $\Delta\mathrm{CO}_2 = +89.1\,\mathrm{ppm}$ (yr 199, $\mathrm{ECS}=3\,\mathrm{K}$); $\Delta T_{349}$ rises from **+0.362 K** ($\mathrm{ECS}=2$) → **+0.569 K** (3) → **+0.759 K** (4) → **+0.931 K** (5).
       - `4C`: peak $\Delta\mathrm{CO}_2 = +124.4\,\mathrm{ppm}$ (yr 199, $\mathrm{ECS}=3\,\mathrm{K}$); $\Delta T_{349}$ rises from **+0.264 K** (2) → **+0.470 K** (3) → **+0.671 K** (4) → **+0.855 K** (5).
       - `4→2`: peak $\Delta\mathrm{CO}_2 = +83.5\,\mathrm{ppm}$ (yr 199, $\mathrm{ECS}=3\,\mathrm{K}$); $\Delta T_{349}$ rises from **+0.352 K** (2; early local max **+0.366 K** at yr 202) → **+0.576 K** (3) → **+0.778 K** (4) → **+0.954 K** (5).
     - **Extended 2,000-year maxima (`0–2,000 yr`) and `2C` vs `4→2` ordering:** Extending to 2,000 yr shows that `4→2` slightly exceeds `2C` **only during the first few centuries** (while initially lower background CO₂ on `4→2`, 384 vs 579 ppm at ECS = 3 K, boosts logarithmic forcing). Over longer timescales `2C` overtakes `4→2` (crossover at **yr 256, 563, 532, and 487** for ECS = 2, 3, 4, 5 K) as `4→2` background CO₂ rebounds while `2C` declines toward similar CO₂ levels and retains more excess CO₂ via stronger cumulative-sink and $T\to C$ feedbacks. Consequently, **at the multi-century maximum, `2C` exceeds `4→2` across all ECS = 2–5 K**:
       - `2C` (all interior maxima, 0 cap hits): **+0.392 K** (yr 1481, ECS=2) → **+0.637 K** (yr 998, ECS=3) → **+0.879 K** (yr 971, ECS=4) → **+1.121 K** (yr 1017, ECS=5).
       - `4→2` (all interior maxima, 0 cap hits): **+0.381 K** (yr 1586, ECS=2) → **+0.621 K** (yr 809, ECS=3) → **+0.841 K** (yr 731, ECS=4) → **+1.047 K** (yr 740, ECS=5).
       - `4C` (0–2,000 yr maxima, with model-domain caveats): **+0.319 K** (yr 1523, ECS=2; hits `iIRF100 = 97 yr` cap at yr 781) → **+0.559 K** (yr 1599, ECS=3; interior local max within 2,000 yr, 0 cap hits) → **+0.807 K** (ECS=4, still rising at yr 2000) → **+1.089 K** (ECS=5, still rising at yr 2000; see §5.3 for FaIR multi-millennial $\alpha$-stretching beyond calibrated range).
   - **Secondary $T\to C$ feedback amplification** ($\Delta T_{\mathrm{fb}}/\Delta T_{\mathrm{nofb}}$ at $t{+200}$, properly aligned via `sim_nofb - base_nofb`): **1.14×–1.17×** (`2C`), **1.08×–1.13×** (`4C`), and **1.02×–1.10×** (`4→2`) across $\mathrm{ECS}=2\text{–}5\,\mathrm{K}$. During active negative emissions (`2dn`, where background CO₂ drops below 285 ppm to a minimum of 238 ppm at yr 257), the single-$\alpha$ FaIR/Millar IRF exhibits a notable structural inversion ($\Delta T_{\mathrm{fb}}/\Delta T_{\mathrm{nofb}} = 0.809$ for `veg_50PgC_50y`) because larger $\alpha$ retards *negative-pool* relaxation back to zero.
   - **Kaufhold et al. (2025) CLIMBER-X ECS=5 land-loss scale:** 240 PgC over 200 yr on `2C` gives **+60.5 ppm, +0.558 K** at $t{+200}$ (**+0.628 K** at yr 349; **+0.758 K** interior max at yr 963); 380 PgC over 200 yr on `4C` gives **+132.1 ppm, +0.760 K** at $t{+200}$ (**+0.905 K** at yr 349; **+1.181 K** at yr 2000, still rising).
   - **Extra CDR required over 200 yr to restore baseline:** Restoring CO₂ requires **0.92×–0.96×** the 350 PgC release (320–335 PgC = 1,174–1,227 GtCO₂), while restoring *surface temperature* (lagged thermal inertia) requires **0.97×–1.03×** (341–359 PgC = 1,248–1,315 GtCO₂); for a 200 PgC vegetation dieback, 170–185 PgC (CO₂) / 191–209 PgC (T).

---

## 2. Literature Context & Data Integrity Audit

### 2.1 Opened Sources vs. Unopened Search Context
Only sources opened directly were quoted or used for numerical benchmarks:
- **Jones et al. (2026)**, *Geosci. Model Dev.* 19, 6941–6966 (`10.5194/gmd-19-6941-2026`, opened PDF): defines TIPMIP Phase 1 protocol (`esm-up2p0`, `gwl2p0`, `gwl4p0`, `gwl2p0-50y-dn2p0`, `gwl4p0-50y-dn2p0`, `gwl4p0-50y-dn2p0-gwl2p0`), model-specific emissions rates $X$ (Table 4: 8.0–18.5 GtC/yr), and illustrative Fig. 4.
- **Kaufhold et al. (2025)**, *Environ. Res. Lett.* 20, 044027 (`10.1088/1748-9326/adb6be`, opened PDF): CLIMBER-X millennial runs (SSP1-2.6, SSP4-3.4, SSP2-4.5; ECS 2–5 °C). At ECS=5 °C vs 3 °C, peak warming more than doubles and ~50% of the extra warming arises from positive climate–carbon feedbacks (CO₂ and CH₄ comparable); by 3000 CE land stores +50 PgC (ECS=2 °C) vs **−240 PgC** (ECS=5 °C) in SSP1-2.6, and +150 vs **−380 PgC** in SSP2-4.5, with 61–94% permafrost area loss at ECS=5 °C.
- **Ritchie et al. (2026)**, *Environ. Res. Lett.* 21, 043001 (`10.1088/1748-9326/ae3cad`, opened PDF): overshoot tipping review; Table 1 gives central (min–max) thresholds & timescales: **Amazon rainforest** 3.5 °C (2.0–6.0 °C), 100 yr (50–200 yr); **boreal forest** 4.0 °C (1.4–5.0 °C), 100 yr (50–100 yr); **land permafrost** 1.5 °C (1.0–2.3 °C), 200 yr (100–300 yr); **AMOC** 4.0 °C (1.4–8.0 °C), 50 yr (15–300 yr); **subpolar gyre** 1.8 °C (1.1–3.8 °C), 10 yr (5–50 yr).
- **Sherwood & Forest (2024)**, *Atmos. Chem. Phys.* 24, 2679–2686 (`10.5194/acp-24-2679-2024`, opened PDF): notes ECS alone does not address carbon-cycle feedbacks or tipping risks under net-zero pathways.
- **TIPMIP postprocessed archive** (E. E. Köhn, README dated April 21, 2026; public repository [`https://github.com/eikekoehn/TIPMIP_carbon_cycle`](https://github.com/eikekoehn/TIPMIP_carbon_cycle), commit `18b82693cc622227256945ec11c6e76a0fa35cc8`, subdirectory `01_postprocessed_data/`, 9 ESMs, 7 branches, global time series, AMOC at 26.5°N > 300 m, and ocean vertical profiles; extracted compact JSON bundled at `data/tipmip_extracted_ts.json.gz`).
- *Standard parameterizations implemented directly (primary PDFs not re-opened):* Joos et al. (2013) 4-exponential CO₂ IRF weights/timescales (`a = [0.2173, 0.2240, 0.2824, 0.2763]`, `τ = [∞, 394.4, 36.54, 4.304]` yr; verified `iIRF_100(α=1) = 52.355 yr`), Millar et al. (2017) FaIR v1.0/1.3 (`r_0 = 35.0 yr`, `r_c = 0.019 yr/PgC`, `r_T = 4.165 yr/K`), Geoffroy et al. (2013) / IPCC AR6 Ch. 7 2-layer EBM (`F_2x = 3.93 W m⁻²`, `C_mix = 8.2`, `C_deep = 109 W yr m⁻² K⁻¹`, `γ = 0.70 W m⁻² K⁻¹`, `ε = 1.28`), Meinshausen et al. (2020) Table 3 CO₂ ERF check, and Weiss (1974) / Dickson & Millero (1987) / Dickson (1990) / Millero (1995) seawater carbonate constants.
- *Unopened 2025–2026 literature identified in searches (no full-text claims or numbers quoted):* Nian et al. (2026, `10.1038/s43247-026-03427-w`, cookie-gated), Gibbs et al. (2026, `10.1038/s41558-026-02776-w`, listed as settled single-model UKESM1.2 context in problem statement), Munday et al. (2025, `10.1038/s41558-025-02327-9`, listed in problem statement), Harteg et al. (2026, `10.5194/egusphere-2026-5162`, protocol remapping preprint).

### 2.2 Strict Unit Parsing, README Caveats & Carbon-Budget Closure Audit
All raw NetCDF variables were extracted with strict regex unit conversion (avoiding substring traps such as matching `gc/` inside `kgC/m2/s`, and properly scaling CESM2 `fgco2` `'mmol/m^3 cm/s x m2'` by $10^{-5}\times 12.011\times 10^{-15}\times 365\times 86400$ and CESM2 `nbp`/`cVeg`/`cSoil`/`cLand` `'gC/...'` by $10^{-15}$, and targeting `amoc_at_26p5` in `NorESM2-LM` `msftmz`). Every model × branch was audited via the global carbon budget residual $R_{\mathrm{nbp}} = \Delta C_{\mathrm{atm}} + \sum \mathrm{fgco2} + \sum \mathrm{nbp} - \sum E_{\mathrm{ant}}$ and $R_{\Delta c_{\mathrm{Land}}}$ (replacing $\sum \mathrm{nbp}$ with $\Delta c_{\mathrm{Land}}$):

| Model | `piC` CO₂ (ppm) [drift/c] | `piC` `fgco2` / `nbp` (PgC/yr) | `piC` AMOC (Sv) | `2C` $R_{\mathrm{nbp}}$ / $R_{\Delta L}$ | `4C` $R_{\mathrm{nbp}}$ / $R_{\Delta L}$ | `4dn` $R_{\mathrm{nbp}}$ / $R_{\Delta L}$ | `4→2` $R_{\mathrm{nbp}}$ / $R_{\Delta L}$ | Land flux used |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| ACCESS-ESM1-5 | 292.5 (+1.00) | −0.01 / −0.01 | 18.5 | NA / NA | NA / NA | NA / NA | NA / NA | inferred $E - \dot{C}_a - \mathrm{fgco2}$ |
| CESM2 | 289.0 (+0.56) | −0.01 / −0.02 | 18.0 | −6.5 / −1.6 | −10.7 / −1.9 | −9.0 / −9.9 | −8.6 / −0.3 | `nbp` |
| EC-Earth3-ESM-1 | 281.7 (−0.93) | +0.03 / +0.08 | 17.2 | +93.4 / +2.8 | +138.1 / +5.3 | +46.6 / +9.9 | +45.7 / +1.0 | $d(c_{\mathrm{Land}})/dt$ |
| GFDL-ESM2M | 286.6 (+0.20) | −0.02 / −0.02 | 23.3 | −5.7 / −0.4 | −5.9 / −4.0 | −28.3 / −19.2 | −15.6 / −2.1 | `nbp` |
| GISSE2.1-G-CC2 | 282.6 (+0.07) | +0.00 / −0.00 | 24.0 | +3.8 / NA | +0.6 / NA | +5.2 / NA | NA / NA | `nbp` |
| IPSL-CM6-ESMCO2 | 278.3 (−1.76) | +0.13 / −0.09 | 11.0 | −19.5 / −7.4 | −21.1 / −9.3 | −9.4 / +81.4 | −23.8 / −6.4 | `nbp` |
| MIROC-ES2L | 292.4 (−0.89) | +0.17 / −0.12 | NA | +9.4 / −3.7 | +8.0 / −2.6 | −32.2 / −339.9 | +13.9 / −10.4 | `nbp` |
| NorESM2-LM | 285.0 (−1.29) | +0.11 / −0.10 | 20.5 | −5.9 / +0.8 | −10.3 / +2.4 | −20.4 / −20.5 | −4.4 / +7.4 | `nbp` |
| UKESM1-2 | 284.5 (+0.10) | +0.01 / −0.01 | 14.0 | +2.4 / +2.2 | +5.3 / +3.7 | −9.0 / −2.6 | −1.5 / −1.6 | `nbp` |

**Explicitly documented dataset caveats (from `README.md` + budget audit):**
- **EC-Earth3-ESM-1:** `nbp` has a systematic positive offset (+46 to +138 PgC across branches), whereas $c_{\mathrm{Veg}}+c_{\mathrm{Soil}}+c_{\mathrm{Litter}}=c_{\mathrm{Land}}$ to <1 PgC and $R_{\Delta L}=+1.0$ to $+9.9$ PgC; therefore $d(c_{\mathrm{Land}})/dt$ is used as the budget-consistent land flux. README also flags `r1i1p1f1` vs `r3/r4` availability and 6 extra latitudes in `tas`.
- **MIROC-ES2L:** `nbp` closes all 4 branches to −32.2 to +13.9 PgC, while `cLand` diverges from `cum_nbp` by **−307.7 PgC in `4dn`** (`cLand` −1178.1 vs `cum_nbp` −870.4 PgC, with `cLand − cVeg − cSoil = −217.3 PgC`). README notes `co2mass` was constructed from `co2s`.
- **IPSL-CM6-ESMCO2:** `nbp` (with `sftlf` per README) closes `4dn` to −9.4 PgC vs +81.4 PgC with `cLand` (`90.8 PgC` discrepancy).
- **ACCESS-ESM1-5:** lacks `cLand` and `nbp` outside `piControl`, so land flux is inferred from $E_{\mathrm{ant}}-\dot{C}_{\mathrm{atm}}-\mathrm{fgco2}$; README notes `piControl` map slices start at year 271.
- **GISSE2.1-G-CC2:** lacks `cVeg` and `cLand` across all runs, and lacks `co2mass` and `msftyz` (AMOC) in `4→2` (so budget closure and CO₂-stitched IRF attribution are unavailable in `4→2`), **whereas `nbp`, `fgco2`, `cSoil`, `npp`, and `tas` are present over 300 yr in `4→2`** (`nbp` sums to `+10.6 PgC`, drift-corr. `+11.0 PgC`, included in §3.2); `vertical_profiles` lacks `o2`.
- **NorESM2-LM:** README warns `co2mass` construction and ~1-yr `piControl` shift (plus `AERmon` `co2` off on server), yet the extracted `co2mass` has `piControl = 285.0 ppm` and closes all 4 branches to −4.4 to −20.4 PgC; `so`/`thetao` profiles use density coordinates (`rho`) in `up2p0` and are excluded from depth-binned profiles. Fixed `thkcello` used in postprocessing.
- **CESM2:** AMOC is Eulerian + mesoscale bolus (no submesoscale).
- **UKESM1-2:** README notes 250-yr backward `piControl` shift, synthetic `fco2antt`, and `UKESM1-0-LL` `areacello`/`areacella`; budget closes to −9.0 to +5.3 PgC.
- **General:** coastal `sftlf`/`sftof` weighting is not uniformly applied in raw postprocessing, and `piControl` drifts (−0.12 to +0.08 PgC/yr in `nbp`; −0.02 to +0.17 PgC/yr in `fgco2`) are explicitly subtracted in drift-corrected diagnostics.

---

## 3. Terrestrial Carbon Release, Abruptness, and `4→2` Overshoot Hysteresis

### 3.1 Post-Cessation `gwl2p0`, `gwl4p0`, and CO₂-Drawdown `4dn`

| Model | `2C` ($N$) $\Delta V$ / $\Delta S$ / $F_L$ (PgC) | `4C` ($N$) $\Delta V$ / $\Delta S$ / $F_L$ (PgC) | `4C` $F_L$ drift-corr. | `4C` max 30-yr $\dot{V}$ (ratio) | `4C` max 50-yr $\dot{S}$ (ratio) | `4dn` $\Delta V$ (%) |
|---|---:|---:|---:|---:|---:|---:|
| ACCESS-ESM1-5 | (500) −4.6 / +14.4 / −10.1 | (500) −36.4 / −41.4 / **−117.3** | −117.3 | −0.58 PgC/y (7.9×) | −0.28 PgC/y (3.4×) | −51.7% |
| CESM2 | (300) +6.3 / +35.1 / +46.1 | (300) +8.9 / +22.3 / +29.0 | +35.0 | −0.28 (NA) | −0.05 (NA) | −84.4% |
| EC-Earth3-ESM-1 | (500) −64.7 / +31.4 / +38.5 | (500) −48.3 / +17.6 / −12.1 | −11.5 | −0.76 (7.9×) | −0.07 (NA) | −67.2% |
| GFDL-ESM2M | (270) −12.5 / +12.1 / −5.8 | (458) −24.9 / **−146.8** / **−173.5** | −165.2 | −0.72 (13.3×) | **−0.75 (2.3×)** | −69.2% |
| GISSE2.1-G-CC2 | (300) NA / −1.7 / −44.7 | (300) NA / +1.9 / −11.7 | −11.3 | NA | −0.04 (NA) | NA |
| IPSL-CM6-ESMCO2 | (300) −20.0 / +32.6 / +0.6 | (300) −9.0 / +34.6 / +13.8 | +41.8 | −0.33 (11.0×) | +0.02 (NA) | −73.5% |
| MIROC-ES2L | (300) −78.1 / +74.2 / −8.2 | (300) −57.8 / +32.6 / −23.0 | +13.2 | −0.52 (2.7×) | −0.07 (NA) | −56.0% |
| NorESM2-LM | (300) +25.1 / +25.7 / +63.3 | (300) +29.2 / **−85.2** / **−61.2** | −31.1 | −0.35 (NA) | −0.38 (1.3×) | −81.5% |
| UKESM1-2 | (501) −20.9 / +42.9 / +22.2 | (501) −10.3 / +13.7 / +5.1 | +11.9 | −0.22 (10.6×) | −0.09 (NA) | −48.5% |

Key physical patterns:
1. **No global abrupt collapse in TIPMIP `gwl4p0` comparable to 200+ PgC in 50 yr**, though localized/sustained losses are substantial: peak 30-yr vegetation loss rates reach −0.52 to −0.76 PgC/yr (`EC-Earth3` yr 88, `GFDL` yr 214, `ACCESS` yr 144, `MIROC` yr 118 — 2.7× to 13.3× faster than the branch mean, showing episodic/regional dieback pulses), while **soil carbon dominates the largest multi-century losses** (`GFDL-ESM2M`: −146.8 PgC, peaking at −0.75 PgC/yr in yr 58; `NorESM2-LM`: −85.2 PgC; `ACCESS-ESM1-5`: −41.4 PgC).
2. **Separating warming-driven loss from CO₂-drawdown starvation:** In `4dn`, `cVeg` plunges **−48.5% to −84.4%** as atmospheric CO₂ is drawn down to 147–259 ppm while $\Delta T$ drops back near pre-industrial (−0.61 to +0.13 °C). That rapid collapse is overwhelmingly **CO₂ fertilization reversal** under extreme negative emissions (−8.0 to −18.5 PgC/yr), **not** warming-driven forest dieback.

### 3.2 `4→2` Post-Rampdown Land Carbon Source & Confounded End-State Hysteresis

| Model | $N_{4\to2}$ | CO₂ start → end (ppm) | $\Delta T$ start → end (K) | `4→2` $F_L$ (PgC) | `4→2` $\Delta V$/$\Delta S$ (PgC) | Est. $\Delta E_{\mathrm{cum}}$ (`4→2`−`2C`) | $\Delta c_L$ (`4→2`−`2C`) | Land $\Delta\mathrm{CO}_2$ / $\Delta T_{\mathrm{CO}_2}$ (`4→2`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| ACCESS-ESM1-5 | 500 | 353.5→377.8 (+24.2) | +1.76→+1.49 (−0.27) | +22.5 | +20.9 / +29.3 | −336 | NA | −2.7 ppm / −0.054 K |
| CESM2 | 304 | 363.8→406.5 (+42.7) | +2.02→+2.70 (**+0.67**) | **−115.5** | −31.2 / −50.3 | −70 | −80.3 | **+29.4 ppm / +0.265 K** |
| EC-Earth3-ESM-1 | 300 | 372.1→387.4 (+15.3) | +2.07→+1.93 (−0.14) | **−75.5** | −5.8 / +11.5 | +50 | −1.9 | **+15.7 ppm / +0.154 K** |
| GFDL-ESM2M | 282 | 376.0→414.2 (+38.2) | +1.75→+1.93 (+0.18) | −41.8 | −37.1 / +8.8 | −351 | −219.1 | +8.5 ppm / +0.074 K |
| GISSE2.1-G-CC2 | 300 | NA* | +1.99→+2.01 (+0.02) | **+10.6** | NA / +1.4 | NA | NA | NA* |
| IPSL-CM6-ESMCO2 | 300 | 372.3→389.3 (+17.0) | +2.11→+1.91 (−0.20) | **−119.7** | −89.9 / −12.3 | +225 | +19.0 | **+26.7 ppm / +0.232 K** |
| MIROC-ES2L | 300 | 500.7→502.6 (+1.8) | +1.91→+1.89 (−0.03) | **−116.6** | −33.7 / −86.7 | +184 | −53.9 | **+30.9 ppm / +0.199 K** |
| NorESM2-LM | 300 | 567.1→580.5 (+13.4) | +1.99→+3.15 (**+1.16**) | **−212.9** | −105.5 / −57.8 | +487 | −12.6 | **+60.3 ppm / +0.344 K** |
| UKESM1-2 | 162 | 300.1→320.8 (+20.7) | +1.91→+1.50 (−0.41) | +4.4 | −1.6 / +5.9 | −280 | −94.8 | −1.3 ppm / −0.015 K |

*\*`GISSE2.1-G-CC2` lacks `co2mass` in `4→2`, so CO₂ start/end, $\Delta E_{\mathrm{cum}}$, and CO₂-stitched IRF land attribution cover the 8 models with `co2mass`; its `4→2` `nbp` (+10.6 PgC equal-month annualization; +11.0 PgC `piControl`-drift-corrected; +3.5 PgC calendar-day-weighted matching the repository's `global_integral_cumulated` file) and `fgco2` (−42.4 PgC) imply +14.9 ppm atmospheric CO₂ gain.*

In **6 of 9 models** (both raw and `piControl`-drift-corrected; the three net sinks are `ACCESS-ESM1-5` +22.5, `GISSE2.1-G-CC2` +10.6, and `UKESM1-2` +4.4 PgC), stopping negative emissions at 2 °C leaves the land biosphere as a **persistent multi-century net CO₂ source** (−42 to −213 PgC raw; −37 to −183 PgC drift-corrected; note `ACCESS` inferred `F_L` is positive early [+19.3 PgC yr 1–100] and turns weakly negative late [−6.3 PgC yr 301–499], explaining its slight −0.054 K thermal-lagged offset). Crucially, naive `cLand(4→2) − cLand(2C)` comparisons cannot isolate hysteresis cleanly because $\Delta E_{\mathrm{cum}}$ differs by **−351 to +487 PgC** (e.g., `GFDL` −219 PgC occurs alongside −351 PgC cumulative emissions and −101 ppm CO₂!). Yet `NorESM2-LM` ($\Delta E_{\mathrm{cum}} = +487$ PgC, $\Delta\mathrm{CO}_2 = +71.5$ ppm, yet $\Delta c_{\mathrm{Land}} = -12.6$ PgC and $\Delta c_{\mathrm{Soil}} = -84.8$ PgC) and `CESM2` ($\Delta E_{\mathrm{cum}} = -70$, $\Delta c_{\mathrm{Land}} = -80.3$ PgC) demonstrate genuine post-overshoot soil/vegetation disequilibrium. In `NorESM2-LM` (+1.16 K total rebound) and `CESM2` (+0.67 K), land carbon release explains **~30% (+0.344 K raw; +0.292 K / +51.1 ppm drift-corr.) and ~40% (+0.265 K raw; +0.251 K / +27.6 ppm drift-corr.)** of the post-rampdown warming via our CO₂-only counterfactual (with the remainder driven by delayed ocean heat release / AMOC recovery; `IPSL 4→2` shifts from +26.7 / +0.232 K raw to +19.6 / +0.175 K drift-corr., and `MIROC 4→2` from +30.9 / +0.199 K to +20.7 / +0.135 K drift-corr.; all computed directly in `analyze_carbon_tipping.py`).

![Post-cessation land carbon attribution and 4→2 hysteresis](fig2_land_attribution_hysteresis.png)

---

## 4. AMOC Weakening, Ocean Carbon Sink Suppression, and Vertical Stratification

### 4.1 AMOC Classification & Normalized 270-yr Ocean Sink Efficiency

Using fixed a priori thresholds on end-state `4C` vs `piControl` AMOC ($\le -40\%$ collapse/severe; $-40\%$ to $-15\%$ moderate; $> -15\%$ resilient/recovering):

| Model | Class | `piC` (Sv) | `2C`$_{270}$ (%) | `4C`$_{270}$ (%) | $\Delta$AMOC (`4C`−`2C`) | $\eta_{2\mathrm{C}}$ | $\eta_{4\mathrm{C}}$ | $\eta_{4\mathrm{C}}/\eta_{2\mathrm{C}}$ | `4dn` end (%) | `intpp` / `epc100` `4C` (%) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| GISSE2.1-G-CC2 | Collapse/severe | 24.0 | −7% | −77% | **−70%** | 0.00420 | 0.00119 | **0.283** | **−46%** | +2.1 / NA |
| CESM2 | Collapse/severe | 18.0 | −14% | −50% | −36% | 0.00340 | 0.00175 | 0.515 | +42% | NA / −7.5 |
| NorESM2-LM | Collapse/severe | 20.5 | −15% | −45% | −29% | 0.00367 | 0.00203 | 0.552 | +32% | −5.5 / NA |
| UKESM1-2 | Moderate | 14.0 | −16% | −36% | −20% | 0.00360 | 0.00221 | 0.614 | +37% | −5.3 / NA |
| EC-Earth3-ESM-1 | Moderate | 17.2 | −19% | −32% | −13% | 0.00401 | 0.00256 | 0.640 | +13% | +5.5 / NA |
| GFDL-ESM2M | Resilient | 23.3 | −1% | −17% | −17% | 0.00471 | 0.00266 | 0.564 | +32% | +4.5 / NA |
| ACCESS-ESM1-5 | Resilient | 18.5 | −7% | −13% | −7% | 0.00387 | 0.00212 | 0.547 | +37% | +12.1 / +8.0 |
| IPSL-CM6-ESMCO2 | Resilient | 11.0 | −7% | −3% | **+4%** | 0.00367 | 0.00249 | **0.679** | +22% | +4.7 / +3.3 |

*Units: $\eta$ in PgC/(ppm·yr), drift-corrected over matched yr 1–270. `MIROC-ES2L` lacks AMOC output. Classification uses full-branch end-state `4C` AMOC; `GFDL-ESM2M` recovers to **−9.2%** (`amoc_frac_end = -0.092`, yr 429–458, hence `Resilient`) although its displayed matched `4C`$_{270}$ anomaly is **−17%** (`-0.174`).*

### 4.2 Cross-Model Correlations, Leave-One-Out, and Out-of-Sample Ocean IRF Attribution

| Test (`n = 8` unless noted) | Pearson $r$ ($p$) | Spearman $\rho$ ($p$) | LOO $r$ range |
|---|---:|---:|---:|
| $\Delta\mathrm{AMOC}_{\mathrm{end}}(4\mathrm{C}-2\mathrm{C})$ vs $\eta_{4\mathrm{C}}/\eta_{2\mathrm{C}}$ | **+0.924 (0.0011)** | **+0.738 (0.0366)** | [+0.723, +0.972] |
| Same, **leave-GISS-out (`n = 7`)** | **+0.723 (0.0666)** | +0.607 (0.1482) | [+0.474, +0.920] |
| $\Delta\mathrm{AMOC}_{\mathrm{mean270}}(4\mathrm{C}-2\mathrm{C})$ vs $\eta_{4\mathrm{C}}/\eta_{2\mathrm{C}}$ | +0.897 (0.0026) | +0.619 (0.1017) | [+0.575, +0.944] |
| $\Delta\mathrm{AMOC}_{\mathrm{end}}$ vs $\eta_{\ln,4\mathrm{C}}/\eta_{\ln,2\mathrm{C}}$ | +0.898 (0.0024) | +0.714 (0.0465) | [+0.626, +0.946] |
| Partial $\Delta\mathrm{AMOC}_{\mathrm{end}}$ vs $\eta$ ratio, ctrl. $\Delta\mathrm{CO}_2(4\mathrm{C})/\Delta\mathrm{CO}_2(2\mathrm{C})$ | **+0.863 (0.0124)** | — | df = 5 |
| Partial $\Delta\mathrm{AMOC}_{\mathrm{end}}$ vs $\eta$ ratio, ctrl. $\Delta T(4\mathrm{C})-\Delta T(2\mathrm{C})$ | **+0.917 (0.0036)** | — | df = 5 |
| `4dn` $\mathrm{AMOC}_{\mathrm{end}}$ vs $\eta_{4\mathrm{dn}}$ (outgassing) | **−0.769 (0.0258)** | −0.452 (0.2604) | [−0.863, −0.284] |

*Exact finite-sample permutation tests confirm these small-sample p-values without Gaussian assumptions: for $\Delta\mathrm{AMOC}_{\mathrm{end}}$ vs $\eta_{4\mathrm{C}}/\eta_{2\mathrm{C}}$, exact two-sided $p = 0.0047$ (`n = 8`, $8! = 40{,}320$ permutations) and $p = 0.0720$ (leave-GISS-out `n = 7`, $7! = 5{,}040$; one-sided $p = 0.0375$).*

**Within-model ocean-only IRF calibration & out-of-sample `2C+2dn → 4C` test:** Fitting the 3-parameter state-dependent Joos/FaIR ocean-only IRF $(r_0, r_u, r_T)$ to each ESM's stitched `up2p0 + 2C + 4C + 2dn + 4dn (+ 4→2)` histories yields remarkably low CO₂ RMSEs (**2.4–16.8 ppm** in `2C`, **3.1–24.8 ppm** in `4C`, **4.9–23.5 ppm** in `4dn`; median parameters $r_0 = 59.86\,\mathrm{yr}$, $r_u = 0.0000\,\mathrm{yr/PgC}$, $r_T = 4.591\,\mathrm{yr/K}$, zero cap hits). *Collinearity note:* because $S_{\mathrm{ocn}}$ and $T$ co-vary strongly across TIPMIP pathways, $r_u$ hits its lower bound $0.0$ in 8/9 full fits — **except `GISSE2.1-G-CC2`**, which uniquely requires $r_u = 0.0201\,\mathrm{yr/PgC}$ ($r_0 = 54.36$, $r_T = 3.79$). Training strictly on `2C + 2dn` and predicting `4C` (yr 1–270), **all 9/9 OOS fits hit $r_u = 0.0000$**, creating substantial pre-branch `up2p0` rampup misfits at `4C` start (`GISSE2.1-G-CC2` `rmse4C = 144.4 ppm`, `GFDL-ESM2M` `70.8 ppm`, `EC-Earth3` `63.0 ppm`, `NorESM2-LM` `57.6 ppm`, `MIROC` `39.3 ppm`; `ACCESS`/`CESM2`/`IPSL`/`UKESM` `3.8–17.4 ppm`). Results therefore bracket $r_u$-sensitivity rather than providing a single unconfounded point estimate:
- **`GISSE2.1-G-CC2` (AMOC −77%):** at `r_u = 0.0000`, predicted 382.8 vs observed 251.0 PgC → **+131.8 PgC (+34.4%) suppressed uptake** (**+39.5 ppm, +0.151 K** CO₂-driven warming vs actual net `4C` warming +0.52 K; dynamical AMOC cooling not separated). Fixing Millar's `r_u = 0.019 yr/PgC` (computed directly in `analyze_carbon_tipping.py`) reduces this to **+43.0 PgC (+14.6%, +14.2 ppm, +0.054 K)** (`r_T = 0.62`, pre-branch `CO2` err −61.8 ppm), giving a `r_u`-sensitive range of **`+43 to +132 PgC` (`+14 to +40 ppm`, `+0.05 to +0.15 K`)**.
- **`GFDL-ESM2M` (AMOC −17% at yr 270, recovering to −9.2%):** at `r_u = 0.0000`, predicted 523.2 vs observed 585.0 PgC → **−61.7 PgC (−11.8% *stronger* uptake)** → **−22.1 ppm, −0.064 K** (at `r_u = 0.019`, −168.0 PgC).
- All other 7 models lie within **−12.5 to −0.4 PgC (−7.4% to −0.2%)** at `r_u = 0.0000`, and **−94.5 to −14.7 PgC** (`−70.8 to −14.7 PgC` among the 6 non-GISS/non-GFDL AMOC models; ensemble median **−41.3 PgC**) at `r_u = 0.019` — so `GISSE2.1-G-CC2` stays a strong relative outlier under both settings (`+137.3 PgC` vs 9-model median / `+139.6 PgC` vs other-7 AMOC median at `r_u = 0`, `+84.3 PgC` at `r_u = 0.019`; `+193.5` to `+211.0 PgC` vs `GFDL-ESM2M`). This is consistent in sign and order of magnitude with unopened Nian et al. (2026) announcement context.

### 4.3 Ocean Vertical Stratification (`4C` yr 240–270 minus `piControl`)
Six ESMs provide depth-resolved profiles (`dissic`, `o2`, `no3`, `thetao`, `so` in mmol m⁻³, °C, psu):
- **DIC (`dissic`):** surface (0–100 m) / deep (>2000 m) gains and deep-to-surface ratios are: `GFDL-ESM2M` +252.1 / +66.4 (0.264), `NorESM2-LM` +217.5 / +44.0 (0.203 — lowest ratio!), `GISSE2.1-G-CC2` +156.5 / +42.0 (0.268), `IPSL-CM6-ESMCO2` +87.7 / +33.5 (0.383), `CESM2` +84.0 / +37.9 (0.451), `EC-Earth3-ESM-1` +71.5 / +43.5 (0.609). *Within* `4C` (yr 270 minus start), surface DIC declines as CO₂ falls while deep DIC continues to rise, giving negative `in4C` ratios (−0.45 to −8.45).
- **Oxygen & deep heat:** all 4 models with `o2` show severe deep deoxygenation (`EC-Earth3` −41.5, `IPSL` −39.8, `GFDL` −30.3, `CESM2` −26.3 mmol m⁻³), while `CESM2` shows nearly zero deep warming (`thetao` +0.05 °C deep vs +3.78 °C surface, classic heat trapping above a collapsed AMOC; `GISSE2.1` +0.91 °C deep, `GFDL` +0.64 °C deep, `IPSL` +0.43 °C deep, `EC-Earth3` +0.26 °C deep).

![AMOC weakening vs ocean sink suppression and DIC depth profiles](fig1_amoc_ocean_efficiency.png)

---

## 5. Exact Carbonate Theory, Coupled Simulator, and Counterfactual Tipping Benchmarks

### 5.1 Governing Equations & Exact First-Order Scaling
1. **Aqueous seawater carbonate equilibrium** (Weiss 1974 $K_0$, Dickson & Millero 1987 $K_1, K_2$, Dickson 1990 $K_B$, Millero 1995 $K_W$, $S=35\,\mathrm{psu}$, $\mathrm{ALK}=2300\,\mu\mathrm{mol/kg}$): solves $\mathrm{TA}([\mathrm{H}^+],p\mathrm{CO}_2)=\mathrm{ALK}$ for $[\mathrm{H}^+]$ and computes exact $R=(\partial\ln p\mathrm{CO}_2/\partial\ln\mathrm{DIC})|_{\mathrm{ALK},T,S}$.
2. **State-dependent 4-box CO₂ IRF (Joos 2013 / FaIR v1.3 form):**
   $$\frac{dC_i}{dt} = a_i\bigl(E_{\mathrm{ant}}(t) + F_{\mathrm{nat}}(t)\bigr) - \frac{C_i}{\alpha(t)\tau_i}, \qquad \frac{dS_{\mathrm{sink}}}{dt} = \sum_{i=0}^{3}\frac{C_i}{\alpha(t)\tau_i},$$
   with $C(t)=C_0+\frac{1}{2.129450}\sum_i C_i$ and $\mathrm{iIRF}_{100}(\alpha) = \sum_{i=0}^3 a_i\alpha\tau_i(1-e^{-100/(\alpha\tau_i)}) = r_0 + r_u S_{\mathrm{sink}}(t) + r_T T(t)$ (capped strictly to $[2.5,97.0]\,\mathrm{yr}$; zero cap hits occur in any canonical run over years 0–349 or on `2C`, `4→2`, and $\mathrm{ECS}=3\text{–}5\,\mathrm{K}$ `4C` over years 0–2,000, while $\mathrm{ECS}=2\,\mathrm{K}$ on `4C` hits the 97-yr cap between year 781 on compound 350 PgC and year 1931 on 50 PgC).
3. **Geoffroy et al. (2013) / AR6 two-layer EBM:**
   $$C_{\mathrm{mix}}\frac{dT}{dt} = \frac{F_{2\times}}{\ln 2}\ln\!\left(\frac{C}{C_0}\right) - \lambda T - \varepsilon\gamma(T - T_{\mathrm{deep}}), \qquad C_{\mathrm{deep}}\frac{dT_{\mathrm{deep}}}{dt} = \gamma(T - T_{\mathrm{deep}}),$$
   with $\lambda = F_{2\times}/\mathrm{ECS}$.
4. **First-order competing-nonlinearity ratio:**
   $$\Delta T(t) \approx \frac{F_{2\times}}{\lambda_{\mathrm{eff}}(t)\ln 2}\cdot \frac{\mathrm{AF}(t;\,C_{\mathrm{bg}},T_{\mathrm{bg}})}{C_{\mathrm{bg}}(t)}\cdot \frac{\delta C_{\mathrm{nat}}}{2.129450}, \qquad \Psi(4\mathrm{C}/2\mathrm{C}) = \frac{C_{2\mathrm{C}}}{C_{4\mathrm{C}}}\cdot\frac{\mathrm{AF}(4\mathrm{C})}{\mathrm{AF}(2\mathrm{C})}.$$

### 5.2 Revelle Factor Table (Exact Carbonate Equilibrium)

| State (`pCO2`, `T_SST`) | pH | DIC (µmol/kg) | Revelle $R$ | Est. ocean $\mathrm{AF}_{\mathrm{eq}}$ | $\Psi_{\mathrm{eq}}$ rel. PI |
|---|---:|---:|---:|---:|---:|
| PI (280 ppm, 18.0 °C) | 8.164 | 1988.5 | **9.50** | 0.217 | 1.000 |
| PD (420 ppm, 19.0 °C) | 8.018 | 2061.0 | 10.93 | 0.316 | 0.970 |
| GWL2C (450 ppm, 19.5 °C) | 7.992 | 2070.1 | **11.15** | 0.335 | 0.958 |
| GWL2C (550 ppm, 19.5 °C) | 7.918 | 2106.1 | 12.14 | 0.397 | 0.930 |
| GWL4C (750 ppm, 21.0 °C) | 7.800 | 2147.8 | 13.45 | 0.494 | 0.848 |
| GWL4C (900 ppm, 21.0 °C) | 7.730 | 2176.1 | **14.47** | 0.554 | **0.793** |
| GWL4C (1100 ppm, 21.0 °C) | 7.651 | 2205.4 | 15.55 | 0.617 | 0.723 |
| IsoT (900 ppm, 18.0 °C) | 7.727 | 2193.2 | 15.29 | 0.566 | 0.810 |

From 450 → 900 ppm (`+1.5 °C` SST), $\mathrm{AF}_{\mathrm{eq}}$ jumps **1.655×**, while $450/900 = 0.500\times$ → **$\Psi_{\mathrm{eq}}(900/450) = 0.828$** (matching the dynamic coupled model's `0.763–0.826` remarkably closely!).

### 5.3 Canonical Tipping Benchmarks, Feedback Amplification, and Extra CDR

**Table A — Millar/AR6 coupled IRF (`r0=35.0, rc=0.019, rT=4.165`), `ECS = 3.0 K` (showing fixed-horizon $\Delta\mathrm{CO}_{2,200}$, $\Delta T_{200}$, $\Delta T_{349}$, and 0–2,000 yr interior maximum $\Delta T_{\max,2\mathrm{k}}$ with peak year):**

| Scenario | `2C` ($C_{\mathrm{bg}}=579$ ppm): $\Delta\mathrm{CO}_{2,200}$ / $\Delta T_{200}$ / $\Delta T_{349}$ / $\Delta T_{\max,2\mathrm{k}}$ [yr] | `4C` ($C_{\mathrm{bg}}=1005$ ppm): $\Delta\mathrm{CO}_{2,200}$ / $\Delta T_{200}$ / $\Delta T_{349}$ / $\Delta T_{\max,2\mathrm{k}}$ [yr] | `4→2` ($C_{\mathrm{bg}}=384$ ppm): $\Delta\mathrm{CO}_{2,200}$ / $\Delta T_{200}$ / $\Delta T_{349}$ / $\Delta T_{\max,2\mathrm{k}}$ [yr] | $\Delta T_{4\mathrm{C}}/\Delta T_{2\mathrm{C}}$ ($t{+200}$ / $\max_{2\mathrm{k}}$) |
|---|---:|---:|---:|---:|
| `veg_50PgC_50y` | +11.2 / +0.078 / +0.084 / +0.092 [807] | +16.6 / +0.063 / +0.070 / +0.079 [1142] | +10.0 / +0.078 / +0.084 / +0.093 [53]* | 0.808 / 0.863 |
| `veg_100PgC_50y` | +22.7 / +0.156 / +0.168 / +0.184 [834] | +33.2 / +0.126 / +0.140 / +0.159 [1184] | +20.2 / +0.155 / +0.168 / +0.185 [53]* | 0.805 / 0.864 |
| `veg_100PgC_100y` | +23.0 / +0.154 / +0.166 / +0.183 [848] | +33.6 / +0.124 / +0.139 / +0.159 [1198] | +21.1 / +0.157 / +0.167 / +0.178 [691] | 0.802 / 0.866 |
| `veg_200PgC_100y` (box) | +47.0 / +0.307 / +0.330 / +0.366 [903] | +67.9 / +0.245 / +0.275 / +0.318 [1304] | +43.1 / +0.313 / +0.333 / +0.356 [735] | 0.797 / 0.868 |
| `veg_200PgC_100y` (logistic) | +46.9 / +0.307 / +0.330 / +0.366 [903] | +67.7 / +0.245 / +0.275 / +0.318 [1304] | +43.0 / +0.313 / +0.333 / +0.356 [734] | 0.798 / 0.868 |
| `amoc_ocn_100PgC_200y` | +25.9 / +0.156 / +0.163 / +0.182 [876] | +36.4 / +0.121 / +0.135 / +0.158 [1222] | +24.7 / +0.163 / +0.166 / +0.177 [714] | 0.778 / 0.870 |
| `amoc_ocn_150PgC_200y` | +39.2 / +0.233 / +0.243 / +0.272 [902] | +54.7 / +0.181 / +0.202 / +0.237 [1272] | +37.4 / +0.244 / +0.248 / +0.266 [734] | 0.776 / 0.871 |
| `amoc_ocn_200PgC_200y` | +52.6 / +0.309 / +0.324 / +0.363 [929] | +73.2 / +0.240 / +0.268 / +0.317 [1331] | +50.3 / +0.324 / +0.330 / +0.354 [755] | 0.775 / 0.872 |
| `compound_100veg_100ocn` | +49.8 / +0.308 / +0.327 / +0.365 [916] | +70.5 / +0.242 / +0.271 / +0.317 [1319] | +46.7 / +0.318 / +0.331 / +0.355 [745] | 0.786 / 0.870 |
| `compound_200veg_150ocn` | **+88.8 / +0.534 / +0.569 / +0.637 [998]** | **+124.2 / +0.418 / +0.470 / +0.559 [1599]** | **+83.3 / +0.552 / +0.576 / +0.621 [809]** | **0.783 / 0.878** |

*\*Only the short 50-yr pulses on `4→2` achieve their global maximum immediately after pulse end (yr 53, barely exceeding `2C`'s late maximum by ~0.001 K). For all 100–200 yr and compound pulses, warming is still rising at year 349 (`2C`, `4C`, and `4→2` except minor early local maxima at yr 93–103 for 100-yr `4→2` pulses), and `2C` exceeds `4→2` at the multi-century maximum (yr 691–1599; zero `iIRF100` cap hits across all ECS = 3 K rows). Shape check: box vs logistic pulses agree to ≤0.2 ppm and ≤0.0002 K. Structural check with median TIPMIP ocean-only IRF [$r_0=59.86, r_u=0, r_T=4.591$]: `veg_200PgC_100y` gives +55.6/+0.361 (`2C`, $\Delta T_{349}=+0.377$, $\max_{2\mathrm{k}}=+0.378$ @ yr 428), +65.4/+0.243 (`4C`, $+0.268$, $+0.288$ @ yr 709), +50.5/+0.381 (`4→2`, $+0.377$, $+0.403$ @ yr 104); `amoc_ocn_150PgC_200y` gives +45.8/+0.273 (`2C`, $+0.282$, $+0.284$ @ yr 461), +53.3/+0.180 (`4C`, $+0.199$, $+0.216$ @ yr 726), +43.2/+0.294 (`4→2`, $+0.286$, $+0.295$ @ yr 204) — matching Millar/AR6 at `4C` $t{+200}$ to 0.001–0.002 K, with zero cap hits.*

**Table B — Compound 350 PgC tipping across ECS = 2–5 K (showing $\Delta\mathrm{CO}_{2,200}$, $\Delta T_{200}$ & aligned `nf - nf0` feedback amplification, year-349 warming $\Delta T_{349}$, and 0–2,000 yr maximum $\Delta T_{\max,2\mathrm{k}}$ [yr]):**

| ECS (K) | `2C`: $\Delta\mathrm{CO}_{2,200}$ / $\Delta T_{200}$ (amp) / $\Delta T_{349}$ / $\Delta T_{\max,2\mathrm{k}}$ [yr] | `4C`: $\Delta\mathrm{CO}_{2,200}$ / $\Delta T_{200}$ (amp) / $\Delta T_{349}$ / $\Delta T_{\max,2\mathrm{k}}$ [yr] | `4→2`: $\Delta\mathrm{CO}_{2,200}$ / $\Delta T_{200}$ (amp) / $\Delta T_{349}$ / $\Delta T_{\max,2\mathrm{k}}$ [yr] | `2C` > `4→2` crossover |
|---:|---:|---:|---:|---:|
| 2 | +97.4 / +0.354 (1.14×) / +0.362 / **+0.392 [1481]** | +142.8 / +0.241 (1.08×) / +0.264 / **+0.319 [1523]†** | +93.8 / +0.365 (1.02×) / +0.352‡ / **+0.381 [1586]** | yr 256 |
| 3 | +88.8 / +0.534 (1.153×) / +0.569 / **+0.637 [998]** | +124.2 / +0.418 (1.103×) / +0.470 / **+0.559 [1599]** | +83.3 / +0.552 (1.060×) / +0.576 / **+0.621 [809]** | yr 563 |
| 4 | +86.0 / +0.688 (1.16×) / +0.759 / **+0.879 [971]** | +118.7 / +0.582 (1.12×) / +0.671 / **+0.807 [2000]\*** | +80.1 / +0.721 (1.09×) / +0.778 / **+0.841 [731]** | yr 532 |
| 5 | **+84.7 / +0.821 (1.166×) / +0.931 / +1.121 [1017]** | **+116.2 / +0.724 (1.132×) / +0.855 / +1.089 [2000]\*** | **+78.3 / +0.865 (1.099×) / +0.954 / +1.047 [740]** | yr 487 |

*Notes on Table B: **‡** At ECS = 2 K on `4→2`, $\Delta T$ reaches an early local maximum of **+0.366 K** at yr 202 before dipping to **+0.352 K** at yr 349 and later rising to its global maximum of **+0.381 K** at yr 1586. **†** At ECS = 2 K on `4C`, `iIRF100` reaches its 97-yr upper cap at yr 781 (0 cap hits on `0–349` across all 12 rows, and 0 cap hits on `0–2,000` for all `2C`, `4→2`, and ECS = 3–5 `4C` runs). **\*** At ECS = 4–5 K on `4C`, $\Delta T$ is still rising at yr 2,000 (and even at ECS = 3 K on `4C`, after the local maximum of `+0.559 K` at yr 1599, extending past ~2,500 yr shows a secondary rise) because FaIR v1.3's single-$\alpha$ scaling stretches $\alpha \approx 15\text{–}46$ at high cumulative uptake ($\alpha\tau_1 \sim 10^4\,$yr), pushing the model outside its calibrated ~100–300 yr domain. Feedback decomposition isolates both mechanisms: without secondary ($T+C_{\mathrm{acc}}$) feedbacks, `4→2` remains above `2C` (`+0.521` at yr 202 vs `+0.468 K` at yr 483, ECS = 3 K) and `4C` peaks cleanly inside 800 yr (`+0.408 K` at yr 566, ECS = 3 K; `+0.759 K` at yr 769, ECS = 5 K); it is specifically the stronger combined ($T+C_{\mathrm{acc}}$) feedback amplification on `2C` (`1.36×` at peak vs `1.19×` on `4→2` at ECS = 3 K) that lifts `2C` above `4→2`, and on `4C` at ECS = 4–5 K drives multi-millennial $\alpha$-stretching. Note also that the `4C/2C` warming ratio rises with ECS (`0.730` → `0.918` at $t{+349}$; `0.815` → `0.972` at 0–2,000 yr maxima).*

*(Kaufhold et al. 2025 CLIMBER-X ECS=5 land-loss scale over 200 yr: 240 PgC on `2C` → **+60.5 ppm, +0.558 K** at $t{+200}$, **+0.628 K** at yr 349, **+0.758 K** interior max at yr 963; 380 PgC on `4C` → **+132.1 ppm, +0.760 K** at $t{+200}$, **+0.905 K** at yr 349, **+1.181 K** at yr 2000 [still rising]. Note in `2dn`, single-$\alpha$ scaling gives `amp = 0.809` on `veg_50PgC_50y` because $C_i<0$ below 285 ppm causes larger $\alpha$ to retard negative-pool relaxation — a structural limitation of single-$\alpha$ IRF formulations under extreme drawdown.)*

**Table C — Extra constant CDR over 200 yr to restore baseline CO₂ or $T$ at $t{+200}$:**

| Case | Pathway | ECS=3: restore CO₂ (PgC / GtCO₂ / ×) | ECS=3: restore $T$ (PgC / ×) | ECS=5: restore CO₂ (PgC / ×) | ECS=5: restore $T$ (PgC / ×) |
|---|---|---:|---:|---:|---:|
| 350 PgC compound | `2C` | 327.8 / 1201 / 0.94× | 346.8 / 0.99× | 327.4 / 0.94× | 352.9 / 1.01× |
| 350 PgC compound | `4C` | 334.9 / 1227 / 0.96× | 353.3 / 1.01× | 334.5 / 0.96× | 359.0 / 1.03× |
| 350 PgC compound | `4→2` | 320.4 / 1174 / 0.92× | 340.7 / 0.97× | 322.0 / 0.92× | 348.5 / 1.00× |
| 200 PgC veg | `2C` / `4C` / `4→2` | 177.8 / 184.9 / 170.4 (0.85–0.92×) | 196.8 / 203.3 / 190.7 (0.95–1.02×) | 177.4 / 184.5 / 172.0 | 202.9 / 209.0 / 198.5 |

![Revelle vs logarithmic forcing competition and compound tipping across ECS](fig3_competing_nonlinearity_ecs.png)

---

## 6. Numerical Verification & Convergence

1. **Exact analytical tests (linear limit, $\Delta t = 0.125$–$0.25$ yr):**
   - 2-layer EBM step $2\times\mathrm{CO}_2$ ($F_{2\times}=3.93\,\mathrm{W\,m^{-2}}$, $\mathrm{ECS}=3\,\mathrm{K}$): exact eigenvalue $T(200)=2.411127\,\mathrm{K}$; numerical error = **$3.11\times 10^{-15}\,\mathrm{K}$**.
   - Linear constant-$\alpha=1$ 4-box Joos IRF (100 PgC pulse on $[0,1]$): `max|RK4 − exact| = 6.25e-8 ppm`; cancellation-free `expm` vs exact `-expm1` analytical solution = **`6.25e-13 ppm`**.
   - Independent `scipy.integrate.solve_ivp(..., method="DOP853")` cross-check over the 2,000-yr compound 350 PgC trajectories: at $\mathrm{ECS}=3\,\mathrm{K}$, agrees with RK4 (`dt = 0.5 yr`) to $\le 1.18\times 10^{-11}\,\mathrm{K}$ at year 349 and $\le 2.36\times 10^{-11}\,\mathrm{K}$ at the 2,000-yr maxima (identical peak years `998`, `1599`, `809`); across all 12 $\mathrm{ECS}=2\text{–}5\,\mathrm{K}$ runs, agrees to $\le 8.04\times 10^{-11}\,\mathrm{K}$ at year 349 and $\le 7.32\times 10^{-10}\,\mathrm{K}$ at the 0–2,000 yr maxima (12/12 identical peak years).
2. **Nonlinear RK4 time-step convergence (300-yr overshoot + 200 PgC tipping pulse, vs $\Delta t = 0.0625\,\mathrm{yr}$ one step beyond):**

| $\Delta t$ (yr) | CO₂(300) (ppm) | $T(300)$ (K) | $L_\infty$ err CO₂ (ppm) | $L_\infty$ err $T$ (K) | Mass cons. err (PgC) |
|---:|---:|---:|---:|---:|---:|
| 1.000 | 353.59858 | 0.975487 | $4.29\times 10^{-2}$ | $8.88\times 10^{-5}$ | $1.14\times 10^{-13}$ |
| 0.500 (relied-upon) | 353.59858 | 0.975488 | $1.46\times 10^{-3}$ | $3.06\times 10^{-6}$ | $3.41\times 10^{-13}$ |
| 0.250 | 353.59858 | 0.975488 | $6.72\times 10^{-5}$ | $1.42\times 10^{-7}$ | $-1.14\times 10^{-13}$ |
| 0.125 | 353.59858 | 0.975488 | $3.42\times 10^{-6}$ | $7.28\times 10^{-9}$ | $-5.68\times 10^{-13}$ |
| 0.0625 (ref) | 353.59858 | 0.975488 | — | — | $2.73\times 10^{-12}$ |

Observed RK4 convergence order on $L_\infty(T)$: **4.43** (matching 4th-order expectation). Mass conservation holds to $\le 2.73\times 10^{-12}\,\mathrm{PgC}$. Over the full 2,000-yr compound trajectories across all 12 pathway$\times$ECS combinations ($\mathrm{ECS}=2\text{–}5\,\mathrm{K}$), RK4 `dt = 0.5` vs `dt = 0.125 yr` agrees to $L_\infty(\Delta T) \le 5.03\times 10^{-8}\,\mathrm{K}$ (including $1.70\times 10^{-8}\,\mathrm{K}$ across the $\mathrm{ECS}=2\,\mathrm{K}$ `4C` cap kink at yr 781), with identical peak years and invariant pathway threshold-crossing years across `dt = 0.5`–`0.0625 yr`.
3. **Radiative forcing formula check (logarithmic vs Meinshausen 2020 Table 3, $N_2O = 270\,\mathrm{ppb}$):** differs by −5.96% (450 ppm), −4.59% (570 ppm), −1.47% (900 ppm), and −0.04% (1100 ppm). Re-running the 2,000-yr compound 350 PgC trajectories at $\mathrm{ECS}=3\,\mathrm{K}$ with Meinshausen (2020) ERF preserves the exact ordering: `4→2` slightly leads at year 349 (`+0.560` vs `+0.558 K` on `2C`, `+0.506 K` on `4C`), while **`2C` exceeds `4→2` at the 2,000-yr maximum** (`+0.617 K` at yr 930 vs `+0.598 K` at yr 762, with `4C` at `+0.594 K` at yr 1342, ratio `0.962`).

---

## 7. Scope Limits, Weakest Step, and What Remains Open

- **Weakest step:** Separating the **causal** ocean-carbon impact of AMOC collapse from model-specific carbonate/thermal/biological differences and dynamical AMOC cooling in a single-member, non-hosing ensemble (`n = 8` ESMs with AMOC; leaving out `GISSE2.1-G-CC2` reduces $r$ from $+0.924$ [$p=0.0011$] to $+0.723$ [$p=0.0666$], and $r_u$–$r_T$ collinearity pushes $r_u$ to `0.0` in 8/9 full fits and **9/9** OOS `2C+2dn` fits, creating pre-branch `up2p0` misfits and making `GISSE2.1`'s absolute `4C` suppression span `+43 to +132 PgC` across $r_u \in [0, 0.019]$). Likewise, `4→2` vs `2C` end-state land-carbon comparisons are confounded by $\Delta E_{\mathrm{cum}} \in [-351,+487]\,\mathrm{PgC}$.
- **Still open:**
  1. Controlled paired AMOC-on vs AMOC-off (freshwater-hosing) experiments in multi-model emissions-driven CMIP6/TIPMIP ESMs to separate **dynamical AMOC cooling ($\Delta T_{\mathrm{dyn}}$)** from **CO₂-mediated warming ($\Delta T_{\mathrm{CO}_2}$)** globally and regionally.
  2. Regional dynamic-vegetation dieback (Amazon, boreal forest with interactive fire/pests/drought) and abrupt permafrost thaw + coupled $\mathrm{CH}_4$ feedbacks (not uniformly represented in TIPMIP Phase 1 ESMs; CH₄ feedback treated separately in PC-008682).
  3. Final coastal-mask (`sftlf`/`sftof`) and `co2mass` corrections noted in the TIPMIP repository README (`EC-Earth3-ESM-1` `nbp`, `MIROC-ES2L` `4dn` `cLand`–`nbp` gap, `IPSL` `sftlf`, `NorESM2-LM` `co2mass`/`piControl` alignment, `ACCESS` `cLand`/`nbp`, `GISS` missing `cVeg`/`cLand` and `4→2` `co2mass`/`AMOC`), plus multi-member ensembles to quantify internal variability.
  4. Replacing single-$\alpha$ IRF formulations with carbonate-explicit multi-pool ocean/land models, both under deep net-negative emissions ($C < C_0$, where $C_i < 0$ produces unphysical feedback-ratio inversion in `2dn`) and on multi-millennial high-CO₂ (`4C`) trajectories (where $\mathrm{iIRF}_{100} \to 97\,$yr causes $\alpha$-stretching beyond FaIR v1.3's calibrated ~100–300 yr horizon).

---

## 8. Reproduction Instructions

All outputs are reproducible on **1 CPU** (~93 s for analysis + ~3 s for figures) from the bundled compact extracted TIPMIP dataset (`data/tipmip_extracted_ts.json.gz`, 2.1 MB; no external network or raw archive required):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -u analyze_carbon_tipping.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -u make_figures.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -u verify_submission.py
```

To rebuild `data/tipmip_extracted_ts.json.gz` from scratch from the public TIPMIP postprocessed NetCDF archive ([`https://github.com/eikekoehn/TIPMIP_carbon_cycle`](https://github.com/eikekoehn/TIPMIP_carbon_cycle), commit `18b82693cc622227256945ec11c6e76a0fa35cc8`; verified to reproduce the bundled JSON identically):

```bash
git clone https://github.com/eikekoehn/TIPMIP_carbon_cycle.git tipmip_raw && \
git -C tipmip_raw checkout 18b82693cc622227256945ec11c6e76a0fa35cc8 && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -u analyze_carbon_tipping.py --rebuild-from-raw \
    --raw-root tipmip_raw/01_postprocessed_data && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -u make_figures.py
```
