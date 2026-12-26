# PC-001250 — Aerosol Effective Radiative Forcing and the Near-Term Temperature Response at Net-Zero CO₂ Emissions

## Executive Summary

We estimate both linked unknowns in PC-001250 using the **Indicators of Global Climate Change 2025 (IGCC 2025)** forcing, warming, concentration, and Earth-energy-uptake assessments (Forster et al., 2026, *ESSD* 18, 3889, opened in full text) coupled to a vectorized, pure-NumPy **FaIR-equivalent** climate emulator cross-validated directly against `fair==2.2.5` (to $\le 5.6 \times 10^{-17}\ \mathrm{W\ m^{-2}}$ for Meinshausen 2020 GHG forcing and $1.8 \times 10^{-15}\ \mathrm{K}$ for the exact two-layer matrix-exponential EBM step). We run a Bayesian importance-sampled ensemble ($N = 200{,}000$, $\Delta t = 0.5\ \mathrm{yr}$, $\mathrm{ESS} = 852$ in the primary constraint) across 13 explicit phase-out and CMIP7 post-net-zero pathways.

- **Part (i) — Present-day (1750–2025) anthropogenic aerosol ERF:**
  - *IGCC 2025 bottom-up assessment (Table 3 / CSV at 2025.5):* $\mathrm{ERF}_{\mathrm{aer}} = -0.96\ [-1.58,\ -0.40]\ \mathrm{W\ m^{-2}}$ (Table 3; CSV aggregates: $-0.962\ [-1.600,\ -0.389]\ \mathrm{W\ m^{-2}}$, with $\mathrm{ERF}_{\mathrm{ari}} = -0.199\ [-0.398,\ +0.002]$ and $\mathrm{ERF}_{\mathrm{aci}} = -0.763\ [-1.369,\ -0.226]\ \mathrm{W\ m^{-2}}$; 2015–2024 mean CSV: $-1.065\ \mathrm{W\ m^{-2}}$).
  - *Top-down Bayesian constraint, historical GMST + EEI + CO₂ only (`C1`, no aerosol prior):* $-0.991\ [-1.341,\ -0.603]\ \mathrm{W\ m^{-2}}$ ($\mathrm{ESS} = 1303$).
  - *Primary joint constraint (`C2`, IGCC 2025 GMST + EEI + CO₂ + ERFari/ERFaci priors):* **$-0.978\ [-1.256,\ -0.666]\ \mathrm{W\ m^{-2}}$** ($\mathrm{ERF}_{\mathrm{ari}} = -0.200\ [-0.375,\ -0.013]$, $\mathrm{ERF}_{\mathrm{aci}} = -0.783\ [-1.123,\ -0.430]\ \mathrm{W\ m^{-2}}$; $\mathrm{ECS} = 2.91\ [2.09,\ 4.65]\ \mathrm{K}$, $\mathrm{TCR} = 1.62\ [1.33,\ 2.00]\ \mathrm{K}$). Adding AR6 ECS/TCR (`C3`) leaves $\mathrm{ERF}_{\mathrm{aer}}$ unchanged at $-0.978\ [-1.257,\ -0.674]\ \mathrm{W\ m^{-2}}$.
  - *Structural caveat (Sherwood & Forest, 2024, *ACP* 24, 2679–2686):* Narrowing the 5–95% range from $1.21\ \mathrm{W\ m^{-2}}$ (CSV) to $0.59\ \mathrm{W\ m^{-2}}$ (`C2`) assumes fidelity of the global-mean two-layer EBM (no pattern effect, no time-varying feedback bias, no correlated structural ERF error); it does **not** resolve the underlying microphysical uncertainty in $\mathrm{ERF}_{\mathrm{aci}}$.
- **ERF$_{\mathrm{aer}}$–ECS tradeoff:** Within `C2`, aerosol forcing negatively correlates with constrained $\mathrm{ECS}$ ($r = -0.17$) and $\mathrm{TCR}$ ($r = -0.35$), and strongly governs the zero-all-emissions unmasking peak ($r = -0.78$; weighted OLS $\beta_{\mathrm{aer}} = -0.290\ \mathrm{K\ (W\ m^{-2})^{-1}}$, $R^2 = 0.614$; adding $\mathrm{ECS}$ raises $R^2$ to $0.646$, adding $\mathrm{TCR}$ to $0.683$). Across pinned-forcing tests (`PIN_-0.50`, `PIN_-0.96`, `PIN_-1.45`), stronger aerosol cooling forces higher constrained $\mathrm{ECS}$ ($2.53 \to 2.95 \to 3.16\ \mathrm{K}$) and $\mathrm{TCR}$ ($1.45 \to 1.62 \to 1.76\ \mathrm{K}$), amplifying the median zero-all unmasking peak super-linearly from **$-0.002\ \mathrm{K}$** to **$+0.098\ \mathrm{K}$** to **$+0.244\ \mathrm{K}$**. Because of compensating $\mathrm{ECS}/\mathrm{TCR}$ shifts, halving $\mathrm{ERF}_{\mathrm{aer}}$ uncertainty (`C4_narrow50_aer`) removes only **25.1%** of the $\Delta T_{\mathrm{peak}}$ variance ($\sigma: 0.0663 \to 0.0574\ \mathrm{K}$), and pinning $\mathrm{ERF}_{\mathrm{aer}}$ near $-0.96\ \mathrm{W\ m^{-2}}$ ($\sigma = 0.07$) removes **55.6%** ($\sigma \to 0.0442\ \mathrm{K}$, vs naive no-ECS-correlation $0.0412\ \mathrm{K}$, 61.4%).
- **Part (ii) — Post-net-zero / cessation $\Delta T$ and 1.5 °C / 2.0 °C threshold decision (`C2`, primary):**
  - *Abrupt zero-all-emissions cessation in 2025 (`P0_zero_all`):* Under the primary run (which transitions post-2025 natural forcing from IGCC 2025 single-year solar `+0.105` + volcanic `+0.157` to AR6 cycle-mean solar `+0.01` + volcanic `0.0`, a **`-0.252 W m⁻²` step drop**), `P0` reaches a transient warming peak **$\Delta T_{\mathrm{peak}} = +0.104\ [+0.013,\ +0.228]\ \mathrm{K}$** (66% range $[+0.046,\ +0.174]\ \mathrm{K}$) at **year 3** $[1, 5]$, reversing to **$-0.008\ [-0.156,\ +0.174]\ \mathrm{K}$** at yr 10, $-0.163\ \mathrm{K}$ at yr 20, $-0.238\ \mathrm{K}$ at yr 30, and **$-0.302\ [-0.456,\ -0.091]\ \mathrm{K}$** at yr 50. **Natural-forcing-drop sensitivity (Sec. 4.3):** holding 2025 solar+volcanic constant (removing that `-0.252 W m⁻²` drop) lifts `P0` to **$\Delta T_{\mathrm{peak}} = +0.184\ [+0.066,\ +0.330]\ \mathrm{K}$** at yr 4, **$\Delta T_{10} = +0.100\ [-0.061,\ +0.294]\ \mathrm{K}$** (staying positive past yr 10!), and $\Delta T_{50} = -0.177\ \mathrm{K}$. Removing the **full** 2015–2024 climate-mean aerosol mask (`-1.079 W m⁻²`, rather than only the 2025.5 low-fire `-0.974 W m⁻²`) raises `P0` to $+0.133\ [+0.028,\ +0.274]\ \mathrm{K}$ with the natural drop and **$+0.218\ [+0.089,\ +0.376]\ \mathrm{K}$** holding 2025 solar+volcanic constant.
  - **2.0 °C decision:** **Decisively NO** for zero-all-emissions cessation across all baseline variants: primary `P0` forced $P(T_{\mathrm{peak}} > 2.0\ ^\circ\mathrm{C}) = 0.05\%$ ($1.4\%$ with i.i.d. annual internal variability $\sigma = 0.10\ \mathrm{K}$; $P(\Delta T_{\mathrm{peak}} > 0.63\ \mathrm{K}) = 6.8 \times 10^{-8}$, where $0.63\ \mathrm{K} = 2.0 - 1.37\ ^\circ\mathrm{C}$ above IGCC 2025 human-induced warming); holding 2025 solar+volcanic constant gives $0.62\%$ forced ($5.75\%$ IV; $P(\Delta T_{\mathrm{peak}} > 0.63\ \mathrm{K}) = 0.0015\%$); even removing the full 2015–2024 mask *and* holding 2025 solar+volcanic gives $1.49\%$ forced ($P(\Delta T > 0.63\ \mathrm{K}) = 0.014\%$); pinned at $\mathrm{ERF}_{\mathrm{aer}} = -1.45\ \mathrm{W\ m^{-2}}$ (with natural drop) gives $1.9\%$ forced ($5.2 \times 10^{-6}$ $>0.63\ \mathrm{K}$). Substantial 2.0 °C crossing arises **only** when CO₂ stops while CH₄/N₂O/other GHGs persist at 2024 levels and aerosols are eliminated (`P3_nz_co2_zero_all_aer`: $+0.435\ [+0.216,\ +0.720]\ \mathrm{K}$ at yr 50, $P_{\mathrm{forced}} > 2.0\ ^\circ\mathrm{C} = 28.5\%$, $P(\Delta T_{\mathrm{peak}} > 0.63\ \mathrm{K}) = 12.1\%$ with drop; $+0.559\ \mathrm{K}$, $49.9\%$ forced, $35.1\%$ $>0.63\ \mathrm{K}$ holding 2025 solar+volcanic).
  - **1.5 °C decision:** **YES — within range of aerosol unmasking alone (and even stronger without the 2025→2026 natural-forcing drop), modulated by phase-out sequencing and baseline.** In primary `P0_zero_all`, forced peak reaches $1.54\ [1.37,\ 1.75]\ ^\circ\mathrm{C}$ ($P_{\mathrm{forced}} > 1.5\ ^\circ\mathrm{C} = 64.6\%$, $88.7\%$ with IV; $P(\Delta T_{\mathrm{peak}} > 0.13\ \mathrm{K}) = 35.5\%$). Holding 2025 solar+volcanic constant raises these to **$81.9\%$ forced ($96.3\%$ IV) and $P(\Delta T_{\mathrm{peak}} > 0.13\ \mathrm{K}) = 76.2\%$**. Slower phase-outs (`P5`: $+0.124\ \mathrm{K}$; `P6`: $+0.157\ \mathrm{K}$), fast-aerosol/slow-CH₄ (`P7a`: $+0.203\ \mathrm{K}$, $77.5\% > 0.13\ \mathrm{K}$), or aerosol-without-CH₄ (`P4`: $+0.204\ \mathrm{K}$, $81.6\% > 0.13\ \mathrm{K}$) push higher, whereas fast-CH₄ / slow-aerosol sequencing (`P7b`: $-0.003\ \mathrm{K}$, $3.9\% > 0.13\ \mathrm{K}$ with drop; $+0.066\ \mathrm{K}$, $19.2\% > 0.13\ \mathrm{K}$ holding 2025 natural forcing) substantially suppresses the unmasking peak. In CMIP7 `SSP1-Very Low` (net-zero CO₂ in 2046), **pre-net-zero** aerosol cleanup adds **$+0.294\ \mathrm{K}$** diff-of-medians ($+0.291\ \mathrm{K}$ paired; **$+0.301\ \mathrm{K}$ paired / $+0.303\ \mathrm{K}$ diff-of-medians** with matched contrails) relative to a frozen-aerosol counterfactual ($1.65$ vs $1.35\ ^\circ\mathrm{C}$ [$1.34\ ^\circ\mathrm{C}$ matched], jumping forced $P > 1.5\ ^\circ\mathrm{C}$ from $8.0\%$ [$6.9\%$ matched] to $82.0\%$), leaving no post-net-zero warming peak ($-0.009\ \mathrm{K}$).

---

## 1. Data Sources and Literature Status

All quantitative data are packaged in [igcc2025_fair_inputs.json](file://data/igcc2025_fair_inputs.json) (217 KB), assembled from two open GitHub repositories and verified against the opened IGCC 2025 paper/tables:

1. **IGCC 2025 full paper & tables (OPENED):** Forster, P. M., Walsh, T., Smith, C., et al. (2026), *Indicators of Global Climate Change 2025: annual update of key indicators of the state of the climate system and human influence*, *Earth Syst. Sci. Data* 18, 3889 (`doi:10.5194/essd-18-3889-2026`), plus Tables 3 and 5 XLSX downloads and companion repository `ClimateIndicator/data` commit `d9726573dccd9381652432b58b38f670af493c1c`.
   - *Key IGCC 2025 Table 3 values (1750–2025, $\mathrm{W\ m^{-2}}$):* CO₂ $2.37\ [2.09, 2.65]$, CH₄ $0.57\ [0.46, 0.68]$, N₂O $0.23\ [0.20, 0.26]$, halogenated GHGs $0.41\ [0.34, 0.49]$, ozone $0.48\ [0.24, 0.72]$, stratospheric H₂O $0.05\ [0.00, 0.11]$, $\mathrm{ERF}_{\mathrm{ari}}$ $-0.20\ [-0.40, +0.00]$, $\mathrm{ERF}_{\mathrm{aci}}$ $-0.76\ [-1.37, -0.23]$, land use $-0.19\ [-0.30, -0.05]$, light-absorbing particles on snow/ice $0.07\ [0.00, 0.16]$, contrails $0.07\ [0.02, 0.12]$, total anthropogenic $3.10\ [2.35, 3.83]$, solar (cycle-mean) $0.01\ [-0.06, 0.08]$.
   - *Exact CSV aggregates at `2025.5` (used in forcing histories):* $\mathrm{CO_2} = +2.37092\ [+2.08588, +2.65437]$, $\mathrm{CH_4} = +0.56959\ [+0.45508, +0.68321]$, $\mathrm{N_2O} = +0.23159\ [+0.19929, +0.26428]$, halogen $= +0.41254\ [+0.33647, +0.48782]$, O₃ $= +0.48235\ [+0.24152, +0.72354]$, $\mathrm{ERF}_{\mathrm{ari}} = -0.19850\ [-0.39777, +0.00192]$, $\mathrm{ERF}_{\mathrm{aci}} = -0.76330\ [-1.36879, -0.22570]$, total aerosol $= -0.96181\ [-1.60026, -0.38914]$, total anthropogenic $= +3.10355\ [+2.34604, +3.83474]$, single-year solar $= +0.10487\ [+0.01706, +0.19229]$, single-year volcanic $= +0.15727\ [+0.11762, +0.19683]$ $\mathrm{W\ m^{-2}}$. Mean 2015–2024 CSV aerosol ERF is $-1.06526\ \mathrm{W\ m^{-2}}$ ($\mathrm{ERF}_{\mathrm{ari}} = -0.22238$, $\mathrm{ERF}_{\mathrm{aci}} = -0.84288$).
   - *2024→2025 biomass-burning jump (Sec. 5 quote):* IGCC 2025 notes that *"the large reduction in biomass burning aerosol from 2024 to 2025 is the primary driver of this single year increase, contributing $+0.11\ \mathrm{W\ m^{-2}}$ of the total $+0.13\ \mathrm{m^{-2}}$ [sic: $\mathrm{W\ m^{-2}}$] change from 2024 to 2025"*, while declining non-biomass sulphur emissions since 2019 added *"around $+0.1\ \mathrm{W\ m^{-2}}$ over 2020 to 2025"*. (CSV total aerosol changed from $-1.0662$ in 2024.5 to $-0.96181\ \mathrm{W\ m^{-2}}$ in 2025.5.)
   - *Table 5 & warming/concentrations:* 2016–2025 observed GMST rel. 1850–1900 is $1.26\ [1.13, 1.36]\ ^\circ\mathrm{C}$ (floored-year CSV means: 1951–1980 $= 0.2577$, 1995–2014 $= 0.8383$, 2016–2025 $= 1.2560\ \mathrm{K}$); 2025 human-induced warming reached **$1.37\ ^\circ\mathrm{C}$** (increasing at $0.27\ [0.2\text{–}0.4]\ ^\circ\mathrm{C}$ per decade over 2016–2025). Observed 2025.5 concentrations (`ghg_concentrations.csv`): $\mathrm{CO_2} = 425.65\ \mathrm{ppm}$, $\mathrm{CH_4} = 1936.31\ \mathrm{ppb}$, $\mathrm{N_2O} = 339.36\ \mathrm{ppb}$.
   - *Earth energy uptake (1971–2024):* Ocean heat content $508.85 \pm 39.45\ \mathrm{ZJ}$ ($1\sigma$) at 2024.5 (from $0.0$ at 1971.5); linear extrapolation of non-ocean storage minus 1971.5 total ($1.541\ \mathrm{ZJ}$) yields our total Earth energy uptake target $554.5 \pm 66.0\ \mathrm{ZJ}$ ($1\sigma$, using a conservative $66\ \mathrm{ZJ}$ uncertainty matching `fair-calibrate`).
   - *Note on IGCC Table 3 wording:* The body text cites `Forster et al., 2024` for the 1750–2024 column ($-1.07\ [-1.90, -0.43]\ \mathrm{W\ m^{-2}}$), whereas the Table 3 XLSX header reads `(Forster et al., 2025)`.
2. **Climate sensitivity narrowing opinion (OPENED):** Sherwood, S. C. & Forest, C. E. (2024), *Opinion: Can uncertainty in climate sensitivity be narrowed further?*, *Atmos. Chem. Phys.* 24, 2679–2686 (`doi:10.5194/acp-24-2679-2024`). Directly cautions that studies claiming narrowed constraints from recent decades often omit pattern-effect biases, short-period aerosol forcing trend uncertainties, and internal variability — the exact structural caveat we attach to our top-down `C1`/`C2` aerosol ERF narrowing.
3. **FaIR v2.2.5 and `fair-calibrate` (OPENED source code & CSVs):** `fair==2.2.5` installed in `.local/` (source modules inspected for exact equations and AR6 constants) and `chrisroadmap/fair-calibrate` commit `44313bdc5b3916a274797402fe8d2b16190929f4` for historical 1750–2024 emissions (11 species), 2015 GFED biomass-burning shares, CMIP7 `SSP1-Very Low` / `SSP1-Low` scenarios (2021–2100, linearly interpolated across 5-/10-yr milestones, with `N2O` converted from $\mathrm{kt\ N_2O\ yr^{-1}}$ to $\mathrm{Mt\ N_2O\ yr^{-1}}$), and 48 CMIP6 `abrupt-4xCO2` two-layer EBM fits (46 strictly interior; 2 hit bounds).
4. **Unopened / anti-bot-gated references (NOT quoted from body text):** `doi:10.1038/s41558-022-01372-y` (Dvorak et al. 2022, Nature cookie-redirect page), `doi:10.1029/2023EF004233` (metadata only in `problems.json`), and `doi:10.1088/1748-9326/ac6ff6` (posing source listed in `problems.json`). Zenodo API endpoints returned HTTP `403` and were not bypassed.

---

## 2. Emulator Formulation, Cross-Validation, and Bayesian Setup

### 2.1 Coupled Model Equations ([run_aerosol_nz.py](file://run_aerosol_nz.py))

All simulations integrate 1750–2120 at step $\Delta t = 1/\mathrm{substeps}$ ($\Delta t = 0.5\ \mathrm{yr}$ primary):

- **CO₂ 4-box state-dependent impulse-response cycle:** `CO2_A = [0.2173, 0.2240, 0.2824, 0.2763]`, `CO2_TAU = [1e9, 394.4, 36.54, 4.304]` yr, $C_0 = 278.3\ \mathrm{ppm}$, $C_{\mathrm{ref}} = 277.15\ \mathrm{ppm}$, `CO2_PPM_PER_GTCO2_FAIR = 1e12 / (5.1352e18 * 44.009/28.97) * 1e6`. Airborne scaling uses the exact closed-form Leach et al. (2021) / FaIR v2.2.5 formula $\alpha = g_0 \exp(\min(\mathrm{iIRF}_{100}, 97.0)/g_1)$ with $g_0 = 0.010178288$, $g_1 = 11.41262243$, and $\mathrm{iIRF}_{100} = r_0 + r_u (G_{\mathrm{cum}} - G_{\mathrm{air}}) + r_T T_1 + r_a G_{\mathrm{air}}$ ($r_a = 0.000819$). *(Note: `CO2_IIRF_MAX = 97.0` follows FaIR v1.3 rather than `fair==2.2.5`'s default `100`; this is benign because `iIRF_100 ≈ 44 ≪ 97` across `P0`–`P9`.)*
- **CH₄ and N₂O 1-box cycles (FaIR AR6 `baseline_emissions = 0` convention):** $\tau_{\mathrm{CH_4},0} = 8.25\ \mathrm{yr}$ modulated interactively by CH₄ concentration, NOₓ, VOC, and mixed-layer temperature $T_1$; $\tau_{\mathrm{N_2O},0} = 109.0\ \mathrm{yr}$.
- **Radiative forcing:** Exact Meinshausen et al. (2020) Table 3 formulas for CO₂, CH₄ (tropospheric adjustment $-14\%$), and N₂O ($+7\%$). Historical 1750–2025 forcing uses IGCC 2025 `erf_best` series scaled by member-specific parameters (preserving observed volcanic, solar, and biomass-burning history). At end-2025, continuous handoff multipliers (`co2_scale_to_igcc`, `ch4_scale_to_igcc`, `n2o_scale_to_igcc`, `o3_prec_scale`, `h2o_scale`) stitch seamlessly into fully interactive 2026–2120 emissions-driven forcing: linear FaIR AR6 $\mathrm{ERF}_{\mathrm{ari}}$ efficiencies (`Sulfur`, `BC`, `OC`, `NH3`, `NOx`, `VOC`), logarithmic FaIR AR6 $\mathrm{ERF}_{\mathrm{aci}}$ (`Sulfur`, `BC`, `OC`, with log-normal shape sensitivity `aci_s_so2`), CH₄+precursor O₃, CH₄-linked stratospheric H₂O, BC-scaled snow/ice albedo, and pathway-prescribed halogen/contrail multipliers. Post-2025 solar is held at AR6 cycle-mean $+0.01\ \mathrm{W\ m^{-2}}$ and volcanic at $0.0\ \mathrm{W\ m^{-2}}$.
- **Two-layer Energy-Balance Model (exact $2\times 2$ matrix exponential):** Vectorized Sylvester/eigendecomposition step for piecewise-constant forcing over $\Delta t$, with Earth energy uptake tracked as $\Delta N = [C_{\mathrm{ml}}(T_1' - T_1) + C_{\mathrm{deep}}(T_2' - T_2)] \times 16.096\ \mathrm{ZJ\ (W\ m^{-2}\ yr)^{-1}}$ (using `A_EARTH = 5.10072e14 m^2`, `SEC_PER_YR = 365.25 * 86400`).

### 2.2 Machine-Precision Cross-Validation vs `fair==2.2.5`

| Check | Max absolute error |
|---|---:|
| Meinshausen (2020) CO₂ ERF | `0.0` W m⁻² |
| Meinshausen (2020) CH₄ ERF (unadjusted) | `5.55e-17` W m⁻² |
| Meinshausen (2020) N₂O ERF (unadjusted) | `5.55e-17` W m⁻² |
| 2-layer EBM matrix block `eb_matrix_d[1:, 1:]` vs `fair.EnergyBalanceModel` | `2.78e-17` |
| 2-layer EBM trajectory vs augmented 3×3 `scipy.linalg.expm` | `1.78e-15` K |

*Note:* `fair.ebm.forcing_vector_d` applies a `gamma_autocorrelation = 2 yr⁻¹` AR(1) forcing filter (~0.5 yr lag), whereas our emulator applies piecewise-constant forcing directly over $\Delta t$ (matching `eb_matrix_d[1:, 1:]` to machine precision).

### 2.3 Broad Prior & Bayesian Importance Sampling

From the 46 interior CMIP6 `abrupt-4xCO2` two-layer fits ($\lambda = -1.013 \pm 0.317\ \mathrm{W\ m^{-2}\ K^{-1}}$, $\gamma = 0.712 \pm 0.079$, $C_{\mathrm{ml}} = 6.631 \pm 0.937$, $C_{\mathrm{deep}} = 85.076 \pm 32.001\ \mathrm{W\ yr\ m^{-2}\ K^{-1}}$, $\varepsilon = 1.087 \pm 0.272$, $F_{2\times} = 3.587 \pm 0.403\ \mathrm{W\ m^{-2}}$, $\mathrm{ECS} = 3.867 \pm 1.174\ \mathrm{K}$), we draw $N = 200{,}000$ multivariate-normal samples on $[\lambda, \ln\gamma, \ln C_{\mathrm{ml}}, \ln C_{\mathrm{deep}}, \ln\varepsilon, F_{2\times}]$ with covariance broadened $1.25\times$ (+ ridge $0.02^2$). Prior 5–50–95% ranges:
- $\mathrm{ECS}$: $3.536\ [2.215,\ 7.947]\ \mathrm{K}$; $\mathrm{TCR}$: $1.936\ [1.421,\ 2.882]\ \mathrm{K}$
- $\mathrm{ERF}_{\mathrm{ari}}(2025) \sim \mathcal{N}(-0.20, 0.20^2)$: $-0.200\ [-0.529,\ +0.127]\ \mathrm{W\ m^{-2}}$
- $\mathrm{ERF}_{\mathrm{aci}}(2025) \sim \mathrm{Uniform}(-2.20, +0.05)$: $-1.078\ [-2.087,\ -0.062]\ \mathrm{W\ m^{-2}}$
- Forcing scale factors match IGCC 2025 5–95% ranges (`fs_co2` $\sigma=0.072$, `fs_ch4` $0.120$, `fs_n2o` $0.085$, `fs_o3` $0.300$, `fs_other` $0.200$); carbon-cycle priors: $r_0 \sim \mathcal{N}(26.0, 5.0^2)$, $r_T \sim \mathcal{N}(4.0, 2.0^2)$, $r_u \sim \mathcal{N}(0.00846, 0.0020^2)$, $\ln s_{\mathrm{SO_2}} \sim \mathcal{N}(\ln 0.0169, 0.50^2)$, `ch4_sT` $\sim \mathcal{N}(-0.0408, 0.015^2)$.

All likelihood modes (`C1`–`C4`, `PIN_*`) share the historical observational Gaussian likelihood:
- GMST (rel. 1850–1900): 1951–1980 $= 0.258 \pm 0.080\ \mathrm{K}$; 1995–2014 $= 0.838 \pm 0.065\ \mathrm{K}$; 2016–2025 $= 1.256 \pm 0.070\ \mathrm{K}$
- Total Earth energy uptake (1971–2024): $554.5 \pm 66.0\ \mathrm{ZJ}$
- Atmospheric CO₂ (2025): $425.65 \pm 3.0\ \mathrm{ppm}$

Mode-specific additions (with prior-adjustment subtraction for $\mathrm{ERF}_{\mathrm{ari}}$): `C1` adds no aerosol prior; `C2` (primary) adds $\mathrm{ERF}_{\mathrm{ari}} \sim \mathcal{N}(-0.199, 0.122^2)$ and skew-normal $\mathrm{ERF}_{\mathrm{aci}}$ matching IGCC 2025 $[-1.369, -0.763, -0.226]$; `C3` adds AR6 skew-normal $\mathrm{ECS}\ [2.0, 3.0, 5.0]\ \mathrm{K}$ and $\mathrm{TCR} \sim \mathcal{N}(1.8, (0.6/1.6449)^2)$ *(note: this partially double-counts historical GMST+OHC information already in `C2`, tightening ECS to $[2.18, 3.89]\ \mathrm{K}$ while leaving $\mathrm{ERF}_{\mathrm{aer}} = -0.978$ unchanged)*; `C4_narrow50_aer` halves both aerosol ERF SDs ($\sigma_{\mathrm{ari}} = 0.061$, $\sigma_{\mathrm{aci}} = 0.173$ centered at $-0.763$); `PIN_*` pins total $\mathrm{ERF}_{\mathrm{aer}}$ with $\sigma = 0.07\ \mathrm{W\ m^{-2}}$ at $-0.50$, $-0.96$, or $-1.45\ \mathrm{W\ m^{-2}}$.

**2025 posterior observational check (`C2` medians):** $\mathrm{CO_2} = 425.97\ \mathrm{ppm}$ (obs $425.65$), $\mathrm{N_2O} = 338.97\ \mathrm{ppb}$ (obs $339.36$), $\mathrm{CH_4} = 1761.8\ \mathrm{ppb}$ (obs $1936.3$ — **9.0% low**; see Sec. 5 caveats), $T_{2025} = 1.437\ \mathrm{K}$ (includes 2025 single-year solar $+0.105$ and volcanic/HTHH $+0.157\ \mathrm{W\ m^{-2}}$, vs IGCC 2025 human-induced $1.37\ ^\circ\mathrm{C}$), $\mathrm{OHC}_{1971\text{–}2024} = 517.5\ \mathrm{ZJ}$ (target $554.5\ \mathrm{ZJ}$, $0.56\sigma$ low).

---

## 3. Part (i): Aerosol ERF Estimate and the ERF$_{\mathrm{aer}}$–ECS–TCR Tradeoff

### 3.1 Posterior Constraints Across Modes ($N = 200{,}000$, $\Delta t = 0.5\ \mathrm{yr}$)

| Mode | ESS | $\mathrm{ERF}_{\mathrm{ari}}$ [p05, p95] | $\mathrm{ERF}_{\mathrm{aci}}$ [p05, p95] | $\mathrm{ERF}_{\mathrm{aer}}$ [p05, p95] | ECS [p05, p95] (K) | TCR [p05, p95] (K) | `P0` $\Delta T_{\mathrm{pk}}$ [p05, p95] (K) | $r(\mathrm{aer,ECS})$ | $r(\mathrm{aer,TCR})$ | $r(\mathrm{aer},\Delta T_{\mathrm{pk}})$ |
|---|---:|---|---|---|---|---|---|---:|---:|---:|
| `C1_GMST_OHC_only` | 1303 | $-0.183\ [-0.489,\ +0.136]$ | $-0.811\ [-1.371,\ -0.248]$ | $-0.991\ [-1.341,\ -0.603]$ | $2.89\ [2.05,\ 4.56]$ | $1.62\ [1.32,\ 2.01]$ | $+0.106\ [+0.004,\ +0.259]$ | $-0.19$ | $-0.39$ | $-0.83$ |
| `C2_IGCC2025_full` **(Primary)** | 852 | $-0.200\ [-0.375,\ -0.013]$ | $-0.783\ [-1.123,\ -0.430]$ | **$-0.978\ [-1.256,\ -0.666]$** | $2.91\ [2.09,\ 4.65]$ | $1.62\ [1.33,\ 2.00]$ | $+0.104\ [+0.013,\ +0.228]$ | $-0.17$ | $-0.35$ | $-0.78$ |
| `C3_IGCC2025_plus_AR6_ECSTCR` | 747 | $-0.201\ [-0.377,\ -0.016]$ | $-0.782\ [-1.123,\ -0.443]$ | $-0.978\ [-1.257,\ -0.674]$ | $2.86\ [2.18,\ 3.89]$ | $1.62\ [1.39,\ 1.92]$ | $+0.104\ [+0.017,\ +0.223]$ | $-0.17$ | $-0.31$ | $-0.78$ |
| `C4_narrow50_aer` | 367 | $-0.204\ [-0.291,\ -0.110]$ | $-0.785\ [-0.995,\ -0.524]$ | $-0.980\ [-1.193,\ -0.731]$ | $2.92\ [2.09,\ 4.53]$ | $1.63\ [1.35,\ 2.00]$ | $+0.109\ [+0.024,\ +0.215]$ | $-0.19$ | $-0.30$ | $-0.70$ |
| `PIN_-0.50` ($\sigma=0.07$)* | 97 | $-0.290\ [-0.522,\ -0.020]$ | $-0.237\ [-0.559,\ +0.002]$ | $-0.539\ [-0.660,\ -0.427]$ | $2.53\ [1.83,\ 3.66]$ | $1.45\ [1.22,\ 1.76]$ | $-0.002\ [-0.025,\ +0.041]$ | $-0.05$ | $-0.14$ | $-0.56$ |
| `PIN_-0.96` ($\sigma=0.07$) | 457 | $-0.195\ [-0.494,\ +0.105]$ | $-0.779\ [-1.075,\ -0.433]$ | $-0.964\ [-1.072,\ -0.852]$ | $2.95\ [2.10,\ 4.61]$ | $1.62\ [1.34,\ 2.00]$ | $+0.098\ [+0.046,\ +0.184]$ | $-0.06$ | $-0.13$ | $-0.42$ |
| `PIN_-1.45` ($\sigma=0.07$) | 207 | $-0.025\ [-0.291,\ +0.274]$ | $-1.369\ [-1.680,\ -1.073]$ | $-1.392\ [-1.517,\ -1.297]$ | $3.16\ [2.05,\ 5.06]$ | $1.76\ [1.43,\ 2.15]$ | $+0.244\ [+0.159,\ +0.365]$ | $-0.04$ | $-0.10$ | $-0.43$ |

*\*`PIN_-0.50` has $\mathrm{ESS} = 97$, so its extreme tails are noisier than `C1`–`C4`.*

Notice that **even without any aerosol prior (`C1`), historical GMST + EEI + CO₂ independently favors $\mathrm{ERF}_{\mathrm{aer}} = -0.991\ [-1.341,\ -0.603]\ \mathrm{W\ m^{-2}}$**, tightly aligned with the bottom-up IGCC 2025 best estimate ($-0.962\ \mathrm{W\ m^{-2}}$). Adding IGCC 2025 aerosol priors (`C2`) shifts the median by only $+0.013\ \mathrm{W\ m^{-2}}$ and compresses the 5–95% width from $0.737$ to $0.590\ \mathrm{W\ m^{-2}}$ (primarily via $\mathrm{ERF}_{\mathrm{ari}}$ and the negative $\mathrm{ERF}_{\mathrm{aci}}$ tail).

### 3.2 Does Narrowing $\mathrm{ERF}_{\mathrm{aer}}$ Narrow Post-NZ Warming? (Tradeoff Decomposition)

Weighted least-squares regression of `P0_zero_all` $\Delta T_{\mathrm{peak},50}$ under `C2` ($\sigma_{\Delta T_{\mathrm{pk}}} = 0.0663\ \mathrm{K}$):

- **$\mathrm{ERF}_{\mathrm{aer}}$ alone:** $\beta_{\mathrm{aer}} = -0.2898\ \mathrm{K\ (W\ m^{-2})^{-1}}$, $R^2 = 0.6141$
- **$\mathrm{ECS}$ alone:** $\beta_{\mathrm{ECS}} = +0.0225\ \mathrm{K\ K^{-1}}$, $R^2 = 0.0940$
- **$\mathrm{ERF}_{\mathrm{aer}} + \mathrm{ECS}$:** $\beta_{\mathrm{aer}} = -0.2787$, $\beta_{\mathrm{ECS}} = +0.0134$, $R^2 = 0.6464$
- **$\mathrm{ERF}_{\mathrm{aer}} + \mathrm{TCR}$:** $R^2 = 0.6829$ (transient response dominates over equilibrium sensitivity on 1–5 yr unmasking timescales!)

Effect of narrowing $\mathrm{ERF}_{\mathrm{aer}}$ on $\Delta T_{\mathrm{peak},50}$ spread under the historical warming constraint:
- **Naive variance removal (ignoring ECS/TCR covariance):** $\sigma = 0.0412\ \mathrm{K}$ (**61.4%** variance removed).
- **Jointly constrained `C4_narrow50_aer` (halving $\mathrm{ERF}_{\mathrm{aer}}$ SD):** $\sigma = 0.0574\ \mathrm{K}$ (**25.1%** variance removed; residual $\mathrm{TCR}$/$\mathrm{ECS}$/$\mathrm{CH_4}$/$\mathrm{O_3}$ spread persists).
- **Jointly constrained `PIN_-0.96` ($\sigma = 0.07\ \mathrm{W\ m^{-2}}$):** $\sigma = 0.0442\ \mathrm{K}$ (**55.6%** variance removed).

Thus, **narrowing $\mathrm{ERF}_{\mathrm{aer}}$ strongly reduces uncertainty in the *mean* unmasking magnitude** (pinning at $-0.54$ vs $-0.96$ vs $-1.39\ \mathrm{W\ m^{-2}}$ moves the median peak from $-0.002$ to $+0.098$ to $+0.244\ \mathrm{K}$, a super-linear $+0.287\ \mathrm{K\ (W\ m^{-2})^{-1}}$ slope amplified by the correlated rise in constrained $\mathrm{ECS}$ and $\mathrm{TCR}$!), while a ~44% residual variance floor remains from $\mathrm{TCR}$, $\mathrm{ECS}$, $\mathrm{O_3}$, $\mathrm{CH_4}$, and ocean heat-uptake dispersion.

### 3.3 `P0_zero_all` Threshold Probabilities Across Constraint Modes

| Mode | ESS | $\Delta T_{10}$ (p50) | $\Delta T_{50}$ (p50) | $\Delta T_{\mathrm{pk}}$ [p05, p95] @ yr | $P_{\mathrm{pk}}>1.5$ (f / IV) | $P_{\mathrm{pk}}>2.0$ (f / IV*) | $P(\Delta T_{\mathrm{pk}}>0.13)$ | $P(\Delta T_{\mathrm{pk}}>0.63)$ |
|---|---:|---:|---:|---|---|---|---:|---:|
| `C1_GMST_OHC_only` | 1303 | $-0.006$ | $-0.298$ | $+0.106\ [+0.004,\ +0.259]$ @ yr 3 | 64.0% / 87.4% | 0.16% / 2.40% | 38.5% | 0.0001% |
| `C2_IGCC2025_full` | 852 | $-0.008$ | $-0.302$ | $+0.104\ [+0.013,\ +0.228]$ @ yr 3 | 64.6% / 88.7% | 0.05% / 1.37% | 35.5% | 0.0000% |
| `C3_IGCC2025_plus_AR6_ECSTCR` | 747 | $-0.008$ | $-0.306$ | $+0.104\ [+0.017,\ +0.223]$ @ yr 3 | 66.1% / 89.7% | 0.03% / 1.13% | 34.6% | 0.0000% |
| `C4_narrow50_aer` | 367 | $-0.001$ | $-0.299$ | $+0.109\ [+0.024,\ +0.215]$ @ yr 3 | 68.6% / 91.6% | 0.01% / 0.83% | 34.9% | 0.0000% |
| `PIN_-0.50` | 97 | $-0.183$ | $-0.437$ | $-0.002\ [-0.025,\ +0.041]$ @ yr 1 | 5.2% / 35.1% | 0.00% / 0.00% | 0.0% | 0.0000% |
| `PIN_-0.96` | 457 | $-0.011$ | $-0.308$ | $+0.098\ [+0.046,\ +0.184]$ @ yr 3 | 66.3% / 93.3% | 0.00% / 0.35% | 25.5% | 0.0000% |
| `PIN_-1.45` | 207 | $+0.171$ | $-0.164$ | $+0.244\ [+0.159,\ +0.365]$ @ yr 5 | 98.8% / 99.9% | 1.86% / 18.26% | 98.4% | 0.0005% |

*\*`IV` columns evaluate $1 - \prod_{t=1}^{30} \Phi((\mathrm{thr} - T_t)/0.10)$ assuming i.i.d. annual Gaussian internal variability $\sigma = 0.10\ \mathrm{K}$ (no AR(1) autocorrelation) — a conservative upper bound on multi-year exceedance.*

---

## 4. Part (ii): Post-Net-Zero and Cessation Pathways (`C2_IGCC2025_full`, $N = 200{,}000$)

All abrupt/ramp pathways branch after 2025 ($t_0 = 2025$, $T_0 = 1.437\ [1.324,\ 1.555]\ ^\circ\mathrm{C}$). In `P0`, `P5`, `P6`, `P8`, and `P9`, halogenated GHGs decay exponentially ($\tau = 50\text{–}55\ \mathrm{yr}$ post-halt); in `P1`–`P4b` and `P7a`–`P7b`, halogens remain constant at 2025 forcing. `P8_ssp1vl` and `P9_ssp1l` follow CMIP7 interpolated emissions and report $\Delta T$ relative to each scenario's own net-zero CO₂ year ($t_0 = 2046$ and $2064$).

### 4.1 Temperature Trajectories (K, relative to $t_0$)

| Pathway | $t_0$ | $T_0$ (p50) | $\Delta T_5$ | $\Delta T_{10}$ [p05, p95] | $\Delta T_{20}$ | $\Delta T_{30}$ | $\Delta T_{50}$ [p05, p95] | $\Delta T_{\mathrm{pk},50}$ [p05, p95] (66% range) | $t_{\mathrm{pk}}$ (yr) |
|---|---:|---:|---:|---|---:|---:|---|---|---:|
| `P0_zero_all` | 2025 | 1.44 | $+0.089$ | $-0.008\ [-0.156,\ +0.174]$ | $-0.163$ | $-0.238$ | $-0.302\ [-0.456,\ -0.091]$ | $+0.104\ [+0.013,\ +0.228]$ ($[+0.046,\ +0.174]$) | 3 |
| `P1_nz_co2_only` | 2025 | 1.44 | $-0.015$ | $-0.019\ [-0.054,\ +0.033]$ | $-0.014$ | $-0.003$ | $+0.028\ [-0.047,\ +0.149]$ | $+0.028\ [-0.013,\ +0.149]$ ($[-0.005,\ +0.092]$) | 50 |
| `P2_nz_co2_zero_fossil_aer`* | 2025 | 1.44 | $+0.108$ | $+0.144\ [+0.031,\ +0.277]$ | $+0.186$ | $+0.219$ | $+0.276\ [+0.120,\ +0.482]$ | $+0.276\ [+0.120,\ +0.482]$ ($[+0.174,\ +0.397]$) | 50 |
| `P3_nz_co2_zero_all_aer` | 2025 | 1.44 | $+0.291$ | $+0.339\ [+0.157,\ +0.534]$ | $+0.365$ | $+0.386$ | $+0.435\ [+0.216,\ +0.720]$ | $+0.435\ [+0.216,\ +0.720]$ ($[+0.296,\ +0.594]$) | 50 |
| `P4_nz_co2_zero_aer_ch4` | 2025 | 1.44 | $+0.202$ | $+0.139\ [-0.027,\ +0.319]$ | $+0.042$ | $+0.018$ | $+0.040\ [-0.135,\ +0.276]$ | $+0.204\ [+0.077,\ +0.349]$ ($[+0.126,\ +0.287]$) | 4 |
| `P4b_nz_co2_zero_aer_ch4_o3` | 2025 | 1.44 | $+0.107$ | $+0.032\ [-0.119,\ +0.215]$ | $-0.076$ | $-0.105$ | $-0.097\ [-0.267,\ +0.137]$ | $+0.114\ [+0.016,\ +0.250]$ ($[+0.051,\ +0.189]$) | 4 |
| `P5_lin10_all` | 2025 | 1.44 | $+0.056$ | $+0.116\ [-0.014,\ +0.253]$ | $+0.002$ | $-0.109$ | $-0.195\ [-0.364,\ +0.031]$ | $+0.124\ [-0.003,\ +0.288]$ ($[+0.042,\ +0.219]$) | 11 |
| `P6_lin20_all` | 2025 | 1.44 | $+0.055$ | $+0.114\ [+0.034,\ +0.203]$ | $+0.152$ | $+0.056$ | $-0.075\ [-0.259,\ +0.173]$ | $+0.157\ [+0.035,\ +0.351]$ ($[+0.073,\ +0.267]$) | 21 |
| `P7a_nzco2_fast_aer10_slow_ch430` | 2025 | 1.44 | $+0.046$ | $+0.171\ [+0.048,\ +0.298]$ | $+0.140$ | $+0.034$ | $-0.068\ [-0.242,\ +0.167]$ | $+0.203\ [+0.055,\ +0.375]$ ($[+0.113,\ +0.303]$) | 13 |
| `P7b_nzco2_slow_aer30_fast_ch410` | 2025 | 1.44 | $-0.030$ | $-0.094\ [-0.153,\ -0.017]$ | $-0.215$ | $-0.144$ | $-0.107\ [-0.270,\ +0.114]$ | $-0.003\ [-0.018,\ +0.114]$ ($[-0.011,\ +0.016]$) | 1 |
| `P8_ssp1vl` | 2046 | 1.65 | $-0.044$ | $-0.077\ [-0.102,\ -0.043]$ | $-0.133$ | $-0.195$ | $-0.306\ [-0.392,\ -0.186]$ | $-0.009\ [-0.012,\ -0.005]$ ($[-0.011,\ -0.007]$) | 1 |
| `P8_ssp1vl_frozen_aer` | 2046 | 1.35 | $-0.051$ | $-0.102\ [-0.128,\ -0.075]$ | $-0.201$ | $-0.293$ | $-0.467\ [-0.577,\ -0.365]$ | $-0.010\ [-0.013,\ -0.007]$ ($[-0.012,\ -0.009]$) | 1 |
| `P9_ssp1l` | 2064 | 1.75 | $-0.007$ | $-0.019\ [-0.038,\ +0.013]$ | $-0.055$ | $-0.091$ | $-0.182\ [-0.257,\ -0.065]$ | $-0.001\ [-0.003,\ +0.013]$ ($[-0.003,\ +0.002]$) | 1 |

*\*`P2` retains 2015 GFED biomass-burning shares added on top of 1750 emissions (capped at 2024 levels): SO₂ drops 96.5% of excess above 1750, BC 62.6%, NH₃ 92.2%, NOₓ 87.0%, VOC 34.4%, while OC (`15.57 + 18.89 = 34.46 > 33.29 Mt/yr`, 106.6%) and CO (99.9%) remain effectively at 2024 levels (see Sec. 5).*

### 4.2 Threshold-Crossing Probabilities (50-yr Peak and Pure $\Delta T$ Above Human-Induced 1.37 °C)

| Pathway | $T_{\mathrm{pk}}$ p50 [p05, p95] (°C) | $P_{\mathrm{pk}}>1.5$ (f / IV) | $P_{\mathrm{pk}}>2.0$ (f / IV) | $P(\Delta T_{\mathrm{pk}}>0.13)$ | $P(\Delta T_{\mathrm{pk}}>0.25)$ | $P(\Delta T_{\mathrm{pk}}>0.50)$ | $P(\Delta T_{\mathrm{pk}}>0.63)$ |
|---|---|---:|---:|---:|---:|---:|---:|
| `P0_zero_all` | $1.54\ [1.37,\ 1.75]$ | 64.6% / 88.7% | 0.05% / 1.37% | 35.5% | 2.8% | 0.00% | 0.00% |
| `P1_nz_co2_only` | $1.47\ [1.33,\ 1.66]$ | 39.9% / 90.6% | 0.01% / 0.07% | 7.3% | 0.4% | 0.00% | 0.00% |
| `P2_nz_co2_zero_fossil_aer` | $1.72\ [1.47,\ 2.01]$ | 92.6% / 99.2% | 5.42% / 12.64% | 93.5% | 57.9% | 4.3% | 0.58% |
| `P3_nz_co2_zero_all_aer` | $1.88\ [1.56,\ 2.24]$ | 97.8% / 99.9% | 28.53% / 49.68% | 99.1% | 90.5% | 36.4% | 12.07% |
| `P4_nz_co2_zero_aer_ch4` | $1.64\ [1.43,\ 1.88]$ | 83.8% / 97.2% | 0.99% / 7.80% | 81.6% | 29.0% | 0.2% | 0.05% |
| `P4b_nz_co2_zero_aer_ch4_o3` | $1.55\ [1.37,\ 1.77]$ | 66.9% / 90.8% | 0.14% / 2.14% | 41.3% | 5.0% | 0.03% | 0.01% |
| `P5_lin10_all` | $1.56\ [1.36,\ 1.81]$ | 67.9% / 94.1% | 0.34% / 3.52% | 46.9% | 9.7% | 0.05% | 0.00% |
| `P6_lin20_all` | $1.60\ [1.39,\ 1.88]$ | 74.9% / 97.9% | 1.22% / 7.81% | 60.6% | 20.4% | 0.34% | 0.03% |
| `P7a_nzco2_fast_aer10_slow_ch430` | $1.64\ [1.41,\ 1.90]$ | 82.6% / 97.8% | 1.52% / 10.72% | 77.5% | 33.3% | 0.53% | 0.03% |
| `P7b_nzco2_slow_aer30_fast_ch410` | $1.44\ [1.31,\ 1.63]$ | 25.0% / 73.1% | 0.04% / 0.02%* | 3.9% | 0.5% | 0.02% | 0.00% |
| `P8_ssp1vl` ($t_0=2046$) | $1.64\ [1.40,\ 1.92]$ | 82.0% / 96.2% | 2.06% / 10.80% | 0.0% | 0.0% | 0.0% | 0.0% |
| `P8_ssp1vl_frozen_aer` ($t_0=2046$) | $1.34\ [1.21,\ 1.54]$ | 8.0% / 39.2% | 0.00% / 0.01% | 0.0% | 0.0% | 0.0% | 0.0% |
| `P9_ssp1l` ($t_0=2064$) | $1.75\ [1.48,\ 2.09]$ | 93.3% / 99.3% | 10.48% / 34.93% | 0.0% | 0.0% | 0.0% | 0.0% |

*\*In `P7b`, `P_peak_gt2p0_forced` (0.039%) is evaluated over 50 yr while `P_any_gt2p0_with_IV_30y` (0.021%) covers yr 1–30; the slight rise toward yr 50 under continuing N₂O/halogens explains why the 50-yr forced value slightly exceeds the 30-yr IV value.*

### 4.3 Natural-Forcing Step-Drop (`-0.252 W m⁻²`), 2015–2024 Climate-Mean Aerosol Mask, and `P8` Contrail Sensitivities ([run_sensitivities.py](file://run_sensitivities.py), $N = 200{,}000$, $\Delta t = 0.5\ \mathrm{yr}$)

#### (a) 2025 → 2026 `-0.252 W m⁻²` Natural-Forcing Step Drop

In IGCC 2025, `2025.5` has single-year `solar = +0.10487` and `volcanic = +0.15727` (`+0.26214 W m⁻²` total). Because `run_aerosol_nz.py` sets post-2025 natural forcing to AR6 cycle-mean solar (`+0.01`) and long-term mean volcanic (`0.0`), every pathway `P0`–`P7b` experiences an abrupt **`-0.25214 W m⁻²` step cooling at `2026`**. This explains why `P1_nz_co2_only` dips to `-0.015/-0.019 K` at yr 5–10 despite continuing CH₄/N₂O emissions, and why `P0` appears to reverse to `-0.008 K` by yr 10. The exact linear two-layer EBM median response to `+0.25214 W m⁻²` under `C2` is `+0.0336 K` (yr 1), **`+0.0727 K` (yr 3)**, `+0.0911 K` (yr 5), **`+0.1074 K` (yr 10)**, `+0.1133 K` (yr 20), `+0.1161 K` (yr 30), and `+0.1217 K` (yr 50).

Re-running post-2025 coupled trajectories with 2025 solar+volcanic held constant (no `-0.252 W m⁻²` drop):

| Pathway (hold 2025 sol+volc) | $\Delta T_{10}$ p50 | $\Delta T_{50}$ p50 | $\Delta T_{\mathrm{pk},50}$ [p05, p95] @ yr | $P_{\mathrm{pk}}>1.5$ (f) | $P_{\mathrm{pk}}>2.0$ (f) | $P(\Delta T_{\mathrm{pk}}>0.13)$ | $P(\Delta T_{\mathrm{pk}}>0.63)$ |
|---|---:|---:|---|---:|---:|---:|---:|
| `P0_zero_all` | $+0.100$ | $-0.177$ | **$+0.184\ [+0.066,\ +0.330]$** @ yr 4 | **81.9%** | 0.62% | **76.2%** | 0.0015% |
| `P1_nz_co2_only` | $+0.087$ | $+0.152$ | $+0.152\ [+0.067,\ +0.287]$ @ yr 50 | 78.8% | 0.19% | 63.5% | 0.0013% |
| `P2_nz_co2_zero_fossil_aer` | $+0.250$ | $+0.401$ | $+0.401\ [+0.225,\ +0.628]$ @ yr 50 | 98.7% | 19.03% | 99.8% | 4.83% |
| `P3_nz_co2_zero_all_aer` | $+0.448$ | $+0.559$ | $+0.559\ [+0.321,\ +0.864]$ @ yr 50 | 99.7% | **49.86%** | 100.0% | **35.07%** |
| `P4_nz_co2_zero_aer_ch4` | $+0.246$ | $+0.161$ | $+0.295\ [+0.150,\ +0.468]$ @ yr 5 | 95.1% | 5.04% | 97.3% | 0.27% |
| `P4b_nz_co2_zero_aer_ch4_o3` | $+0.139$ | $+0.027$ | $+0.199\ [+0.073,\ +0.362]$ @ yr 5 | 83.2% | 1.02% | 80.2% | 0.03% |
| `P5_lin10_all` | $+0.221$ | $-0.072$ | $+0.232\ [+0.087,\ +0.414]$ @ yr 11 | 87.7% | 2.45% | 85.8% | 0.06% |
| `P6_lin20_all` | $+0.222$ | $+0.050$ | $+0.271\ [+0.130,\ +0.485]$ @ yr 21 | 93.0% | 5.57% | 94.9% | 0.59% |
| `P7a_nzco2_fast_aer10_slow_ch430` | $+0.278$ | $+0.055$ | $+0.314\ [+0.151,\ +0.506]$ @ yr 13 | 95.5% | 7.31% | 97.4% | 0.63% |
| `P7b_nzco2_slow_aer30_fast_ch410` | $+0.014$ | $+0.018$ | $+0.066\ [+0.030,\ +0.256]$ @ yr 4 | 54.6% | 0.32% | 19.2% | 0.02% |

*(Cross-check: for `P0_zero_all` holding 2025 sol+volc constant, 66% $\Delta T_{\mathrm{pk}}$ range is $[+0.114,\ +0.268]\ \mathrm{K}$, $T_{\mathrm{pk}} = 1.621\ [1.420,\ 1.853]\ ^\circ\mathrm{C}$, $\Delta T_{10} = +0.100\ [-0.061,\ +0.294]\ \mathrm{K}$, $\Delta T_{50} = -0.177\ [-0.344,\ +0.053]\ \mathrm{K}$, $P_{\mathrm{pk}} > 1.5\ ^\circ\mathrm{C}$ IV $= 96.3\%$, and $P_{30\mathrm{y}} > 2.0\ ^\circ\mathrm{C}$ IV $= 5.75\%$. The paired difference `P0 − P1`, which cancels both the `-0.252 W m⁻²` drop and CO₂ tail while also subtracting `P1`'s continuing CH₄/N₂O/halogens, gives $+0.064$ (yr 1), $+0.110$ (yr 3), peak **$+0.112\ [+0.029,\ +0.215]\ \mathrm{K}$** at yr 4, $+0.013$ (yr 10), $-0.148$ (yr 20), and $-0.332\ \mathrm{K}$ (yr 50).)*

**Impact on decisions:** Removing the artificial `-0.252 W m⁻²` step drop leaves **2.0 °C decisively NO** for zero-all cessation ($P(\Delta T > 0.63\ \mathrm{K}) = 0.0015\%$), makes **1.5 °C an even stronger YES** ($81.9\%$ forced, $76.2\% > 0.13\ \mathrm{K}$ vs $35.5\%$), and shows that `P0` stays warm relative to `2025` past year 10 (`+0.100 K`).

#### (b) Exact 2015–2024 Climate-Mean Aerosol Mask Check ($\mathrm{ESS} = 993$)

*Correction to original framing:* In `run_aerosol_nz.py`, `aer_baseline="2015_2024"` divides the IGCC historical series by `mean(2015–2024)` (`-1.06526 W m⁻²`), so its **actual `2025.5` aerosol ERF removed at cessation is `-0.974 W m⁻²`** (posterior median, matching `C2`'s `-0.978 W m⁻²` because of the 2024→2025 low-fire spike), **not** `-1.079 W m⁻²`. To remove the **full** 2015–2024 climate-mean aerosol mask (`-1.079 W m⁻²` posterior median), an extra member-wise post-2025 step (`+0.105 W m⁻²` median; CSV offset `+0.10345 W m⁻²`) must be added:

| `P0_zero_all` 2015–2024 sensitivity ($\mathrm{ESS}=993$) | Actual step removed (p50) | $\Delta T_{\mathrm{pk},50}$ [p05, p95] | $\Delta T_{10}$ p50 | $P_{\mathrm{pk}}>1.5$ (f / IV) | $P_{\mathrm{pk}}>2.0$ (f / IV) | $P(\Delta T_{\mathrm{pk}}>0.13)$ | $P(\Delta T_{\mathrm{pk}}>0.63)$ |
|---|---:|---|---:|---:|---:|---:|---:|
| Orig `aer_baseline="2015_2024"` (w/ nat drop) | $-0.974\ \mathrm{W\ m^{-2}}$ | $+0.1011\ [+0.0145,\ +0.2217]$ | $-0.0080$ | 62.7% / 88.9% | 0.07% / 1.33% | 33.8% | 0.0000% |
| Full 2015–2024 mask (member extra, w/ nat drop) | $-1.079\ \mathrm{W\ m^{-2}}$ | **$+0.1327\ [+0.0283,\ +0.2739]$** | $+0.0346$ | 70.5% / — | 0.25% / — | **52.2%** | 0.0002% |
| Full 2015–2024 mask (fixed `+0.1035`, w/ nat drop) | $-1.078\ \mathrm{W\ m^{-2}}$ | $+0.1330\ [+0.0343,\ +0.2623]$ | $+0.0360$ | 71.4% / — | 0.20% / — | 51.7% | — |
| Full 2015–2024 mask (member extra, hold sol+volc) | $-1.079\ \mathrm{W\ m^{-2}}$ | **$+0.2178\ [+0.0885,\ +0.3757]$** | $+0.1429$ | 88.5% / 97.5% | 1.49% / 9.60% | **85.9%** | 0.0142% |

*(Cells marked `—` were not printed separately from `sensitivity_outputs.json`.)* Thus, the 2025 low-biomass-burning anomaly suppresses `P0` $\Delta T_{\mathrm{peak}}$ by $\approx 0.032\ \mathrm{K}$ relative to a full 2015–2024 climate-mean aerosol mask, and **even combining the full `-1.079 W m⁻²` mask with holding 2025 solar+volcanic constant keeps 2.0 °C decisively NO** ($1.49\%$ forced; $0.014\%$ $>0.63\ \mathrm{K}$).

#### (c) Matched Contrails in `P8_ssp1vl_frozen_aer`

In `run_aerosol_nz.py`, `P8_ssp1vl` ramps `con_scale` down to `0.58` by 2046 while `P8_ssp1vl_frozen_aer` holds `con_scale = 1.0` ($\Delta\mathrm{ERF}_{\mathrm{con}} = -0.0283\ \mathrm{W\ m^{-2}}$ at 2046). Matching `con_scale` lowers `P8_ssp1vl_frozen_aer` median $T_{2046}$ from $1.3532$ to $1.3443\ ^\circ\mathrm{C}$ (forced $P > 1.5\ ^\circ\mathrm{C}$: $7.96\% \to 6.85\%$, IV $39.2\% \to 34.8\%$), increasing the 2046 pre-net-zero aerosol cleanup warming from $+0.2910\ [+0.1617,\ +0.4247]\ \mathrm{K}$ paired ($+0.2937$ diff-of-medians) to **$+0.3013\ [+0.1712,\ +0.4372]\ \mathrm{K}$ paired ($+0.3026\ \mathrm{K}$ diff-of-medians)**.

### 4.4 Physical Interpretation of Pathway Contrasts

1. **Zero-all cessation (`P0`) peaks fast; yr-10 sign depends on natural-forcing baseline:** Removing all anthropogenic emissions produces an immediate aerosol unmasking warming peak (`+0.104 K` at yr 3 with the 2025→2026 `-0.252 W m⁻²` natural-forcing drop, reversing to `-0.008 K` at yr 10 and `-0.302 K` at yr 50; holding 2025 solar+volcanic constant, `+0.184 K` at yr 4, remaining `+0.100 K` at yr 10 before dropping to `-0.177 K` at yr 50).
2. **Slower synchronized phase-outs (`P5`, `P6`) raise the peak compared to abrupt cessation (`P0`):** Cumulative CO₂ emitted during a 10- or 20-yr ramp lifts the peak to $+0.124\ \mathrm{K}$ (yr 11) and $+0.157\ \mathrm{K}$ (yr 21), delaying cooling below $t_0$ until after yr 20 (`P5`) or yr 30–50 (`P6`).
3. **SLCP co-mitigation and sequencing dominate near-term risk:** Comparing `P3` (zero all aerosols only: $+0.435\ \mathrm{K}$ at yr 50), `P4` (+zero CH₄: peak $+0.204\ \mathrm{K}$ at yr 4, $+0.040\ \mathrm{K}$ at yr 50), `P4b` (+zero O₃ precursors: peak $+0.114\ \mathrm{K}$ at yr 4, $-0.097\ \mathrm{K}$ at yr 50), and `P0` (+zero N₂O/decaying halogens: peak $+0.104\ \mathrm{K}$, $-0.302\ \mathrm{K}$ at yr 50) shows CH₄ cutting ~$-0.23\ \mathrm{K}$ of the peak / ~$-0.40\ \mathrm{K}$ by yr 50, O₃ precursors cutting another ~$-0.09\ \mathrm{K}$ / ~$-0.14\ \mathrm{K}$, and N₂O/halogens driving the extra late drawdown. Sequencing fast aerosols before slow CH₄ (`P7a`: $+0.203\ \mathrm{K}$) vs fast CH₄ before slow aerosols (`P7b`: $-0.003\ \mathrm{K}$) swings forced $P > 1.5\ ^\circ\mathrm{C}$ from **82.6% to 25.0%**.
4. **In realistic net-zero pathways (`P8_ssp1vl`), unmasking occurs *before* net-zero CO₂:** By 2046, `SSP1-Very Low` already warms **$+0.294\ \mathrm{K}$** diff-of-medians ($+0.291\ \mathrm{K}$ paired; $+0.301\ \mathrm{K}$ paired with matched contrails) more than with aerosols frozen at 2024 levels ($1.647$ vs $1.353\ ^\circ\mathrm{C}$ [$1.344\ ^\circ\mathrm{C}$ matched]), jumping forced $P > 1.5\ ^\circ\mathrm{C}$ from $8.0\%$ ($6.9\%$ matched) to $82.0\%$ so post-2046 $\Delta T$ declines immediately.

---

## 5. Convergence Tests and Key Caveats

### 5.1 Ensemble-Size Convergence (Prefix Slices of Primary $N = 200{,}000$, $\Delta t = 0.5\ \mathrm{yr}$, `P0_zero_all`, `C2`)

| $N$ | ESS | $\mathrm{ERF}_{\mathrm{aer}}$ p50 | ECS p50 | $\Delta T_{10}$ p50 | $\Delta T_{50}$ p50 | $\Delta T_{\mathrm{pk}}$ p50 | $\Delta T_{\mathrm{pk}}$ p95 | $P_{\mathrm{pk}}>1.5$ (f) | $P_{\mathrm{pk}}>2.0$ (f) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2,000 | 8 | $-1.0935$ | $3.1026$ | $+0.0194$ | $-0.2790$ | $+0.1208$ | $+0.2149$ | 79.64% | 0.10% |
| 5,000 | 27 | $-0.9506$ | $2.9343$ | $-0.0156$ | $-0.2963$ | $+0.0945$ | $+0.2149$ | 58.88% | 0.04% |
| 10,000 | 51 | $-0.9505$ | $2.8198$ | $-0.0142$ | $-0.3026$ | $+0.0951$ | $+0.2408$ | 54.44% | 0.05% |
| 25,000 | 124 | $-0.9628$ | $2.8198$ | $-0.0071$ | $-0.3079$ | $+0.0996$ | $+0.2290$ | 61.07% | 0.06% |
| 50,000 | 208 | $-0.9805$ | $2.8733$ | $-0.0142$ | $-0.3060$ | $+0.0982$ | $+0.2317$ | 61.60% | 0.05% |
| 100,000 | 418 | $-0.9805$ | $2.9197$ | $-0.0078$ | $-0.2977$ | $+0.1032$ | $+0.2311$ | 63.10% | 0.05% |
| **200,000** | **852** | **$-0.9779$** | **$2.9092$** | **$-0.0078$** | **$-0.3019$** | **$+0.1045$** | **$+0.2283$** | **64.58%** | **0.05%** |

From $N = 100{,}000 \to 200{,}000$, $\mathrm{ERF}_{\mathrm{aer}}$ shifts by $0.0026\ \mathrm{W\ m^{-2}}$, $\Delta T_{\mathrm{pk}}$ p50 by $0.0012\ \mathrm{K}$, p95 by $0.0027\ \mathrm{K}$, $P > 1.5\ ^\circ\mathrm{C}$ by $1.48$ pp, and $P > 2.0\ ^\circ\mathrm{C}$ by $<0.01$ pp.

### 5.2 Seed Stability (5 Independent Seeds at $N = 50{,}000$, $\Delta t = 0.5\ \mathrm{yr}$)

| Seed | ESS | $\Delta T_{\mathrm{pk}}$ p50 (K) | $\Delta T_{\mathrm{pk}}$ p95 (K) | $P_{\mathrm{pk}}>1.5$ (f) |
|---:|---:|---:|---:|---:|
| 1011 | 185 | $+0.0923$ | $+0.2145$ | 61.91% |
| 1022 | 196 | $+0.0925$ | $+0.2261$ | 59.69% |
| 1033 | 206 | $+0.0998$ | $+0.2168$ | 61.82% |
| 1044 | 226 | $+0.1038$ | $+0.2283$ | 61.53% |
| 1055 | 198 | $+0.0920$ | $+0.2271$ | 54.07% |

Across the 5 seeds at $N = 50{,}000$, $\Delta T_{\mathrm{pk}}$ p50 has mean $+0.0961\ \mathrm{K}$, SD $0.0054\ \mathrm{K}$ (range $[+0.0920, +0.1038]\ \mathrm{K}$); scaling by $\sqrt{50/200} = 0.5$ indicates Monte Carlo SE $\approx 0.0027\ \mathrm{K}$ at $N = 200{,}000$ (and $\approx 1.7$ pp on $P > 1.5\ ^\circ\mathrm{C}$).

### 5.3 Time-Step Convergence ($N = 10{,}000$, seed 777, ref $\Delta t = 0.125\ \mathrm{yr}$)

| Substeps | $\Delta t$ (yr) | $\Delta T_{\mathrm{pk}}$ p50 (K) | $|\mathrm{err}|$ on p50 (K) | Max member $|\Delta T - \Delta T_{\mathrm{ref}}|$ (K) |
|---:|---:|---:|---:|---:|
| 1 | 1.000 | $+0.09447$ | $1.007 \times 10^{-2}$ | $2.617 \times 10^{-2}$ |
| **2 (primary)** | **0.500** | **$+0.09998$** | **$4.565 \times 10^{-3}$** | **$1.148 \times 10^{-2}$** |
| 4 | 0.250 | $+0.10293$ | $1.610 \times 10^{-3}$ | $3.874 \times 10^{-3}$ |
| 8 (ref) | 0.125 | $+0.10454$ | $0$ | $0$ |

Error shrinks by $2.2\times$ ($1.0 \to 0.5$) and $2.8\times$ ($0.5 \to 0.25$), consistent with first-order operator splitting between the explicit gas-cycle update and the exact two-layer matrix-exponential EBM step. At primary $\Delta t = 0.5\ \mathrm{yr}$, peak-median discretization bias is $\sim 0.005\ \mathrm{K}$ (i.e., the continuous-time limit of `P0` p50 is $\sim +0.109\ \mathrm{K}$, well within posterior uncertainty $[-0.09\text{ to }+0.12]$ and leaving every threshold conclusion unchanged).

### 5.4 Transparent Caveats and Limitations

1. **Structural climate-model limits (Sherwood & Forest, 2024):** A global-mean two-layer EBM omits spatial aerosol efficacy differences, historical SST pattern effects, cloud-feedback time variation, and three-layer deep-ocean modes. Top-down narrowing of $\mathrm{ERF}_{\mathrm{aer}}$ from $[-1.60, -0.39]$ to $[-1.26, -0.67]\ \mathrm{W\ m^{-2}}$ is therefore conditional on this emulator structure.
2. **Interactive CH₄ offset (−9.0%):** Under `C2`, interactive 2025 $\mathrm{CH_4}$ is $1761.8\ \mathrm{ppb}$ vs observed $1936.3\ \mathrm{ppb}$ (historical ERF is pinned to IGCC 2025 $+0.570\ \mathrm{W\ m^{-2}}$ and scaled continuously into 2026+ via `ch4_scale_to_igcc`, so absolute forcing continuity is exact, though post-2025 lifetime feedback operates around a slightly lower background burden).
3. **2025 solar/volcanic baseline offset:** Model $T_{2025} = 1.437\ ^\circ\mathrm{C}$ includes IGCC 2025 single-year solar ($+0.105$) and volcanic/HTHH ($+0.157\ \mathrm{W\ m^{-2}}$), vs human-induced $1.37\ ^\circ\mathrm{C}$. Both $P(T_{\mathrm{peak}} > 1.5/2.0\ ^\circ\mathrm{C})$ and pure-anomaly $P(\Delta T_{\mathrm{peak}} > 0.13/0.63\ \mathrm{K})$ are reported to separate forcing baseline from unmasking jump.
4. **Total Earth energy uptake mismatch (−0.56$\sigma$):** Posterior median $\mathrm{OHC}_{1971\text{–}2024} = 517.5\ \mathrm{ZJ}$ vs target $554.5 \pm 66.0\ \mathrm{ZJ}$, reflecting the CMIP6 two-layer prior's slightly conservative recent ocean heat uptake.
5. **Biomass-burning double-count cap in `P2`:** Using the 2015 GFED4.1s emission row (note IGCC 2025 flags 2017–2025 GFED as provisional) added onto 1750 emissions yields $e_{1750} + \mathrm{BB}_{2015} > e_{2024}$ for OC ($106.6\%$ of excess) and $99.9\%$ for CO; capping at $e_{2024}$ leaves OC cooling effectively intact in `P2_nz_co2_zero_fossil_aer`.
6. **Internal-variability exceedance bound:** `P_peak_gt1p5_with_IV` and `P_any_gt2p0_with_IV_30y` treat annual $\sigma = 0.10\ \mathrm{K}$ noise as i.i.d. across 30 years (ignoring AR(1) autocorrelation), making them conservative upper bounds on multi-year exceedance (single-year yr-10 IV probabilities are also archived in `analysis_outputs.json`).
7. **Tail noise in `PIN_-0.50`:** $\mathrm{ESS} = 97$ limits tail precision for that extreme diagnostic pin (primary modes `C1`–`C3` have $\mathrm{ESS} = 747\text{–}1303$).
8. **2025→2026 natural-forcing step drop (`-0.252 W m⁻²`) and 2015–2024 aerosol mask framing:** Primary `run_aerosol_nz.py` transitions post-2025 solar (`+0.105 → +0.01`) and volcanic (`+0.157 → 0.0`) instantaneously, imposing `-0.252 W m⁻²` cooling on `P0`–`P7b` (quantified in Sec. 4.3a: holding 2025 sol+volc shifts `P0` `+0.104 → +0.184 K` and `P(ΔT > 0.13 K)` `35.5% → 76.2%`). Likewise, `run_aerosol_nz.py`'s `aer_baseline="2015_2024"` run removes only `-0.974 W m⁻²` at 2025.5; removing the full `-1.079 W m⁻²` climate-mean mask adds `+0.032 K` (Sec. 4.3b).
9. **Unmatched contrails in `P8_ssp1vl_frozen_aer` & `CO2_IIRF_MAX` / `C3` notes:** `P8_ssp1vl_frozen_aer` holds `con_scale=1.0` vs `0.58` in `P8_ssp1vl` (`-0.028 W m⁻²`, shifting 2046 cleanup `+0.291 → +0.301 K` paired, Sec. 4.3c); `CO2_IIRF_MAX = 97.0` vs `fair==2.2.5` default `100` (benign, `iIRF_100 ≈ 44`); `C3` partially double-counts historical GMST+OHC via AR6 ECS/TCR priors.

---

## 6. Reproducibility & Files

**Files in `submission/PC-001250/`:**
- [run_aerosol_nz.py](file://run_aerosol_nz.py) (56 KB) — complete cross-validation, Bayesian sampling, 13-pathway simulations, sensitivity, and convergence suite (unchanged; 0-diff repro).
- [run_sensitivities.py](file://run_sensitivities.py) — standalone sensitivity suite (`N = 200,000`, `dt = 0.5 yr`) for the 2025→2026 `-0.252 W m⁻²` natural-forcing drop, full 2015–2024 climate-mean aerosol mask removal, and `P8` matched-contrails counterfactual.
- [igcc2025_fair_inputs.json](file://data/igcc2025_fair_inputs.json) (217 KB) — self-contained IGCC 2025, `fair-calibrate` historical/CMIP7 emissions, 2015 GFED shares, and 48 CMIP6 two-layer EBM fits.
- [analysis_outputs.json](file://analysis_outputs.json) (106 KB) & [sensitivity_outputs.json](file://sensitivity_outputs.json) (70 KB) — full numerical output dictionaries matching every table above.
- [solution.md](file://solution.md) — this report.

**Exact reproduction commands (1 CPU core):**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  PYTHONUSERBASE=.local \
  python3 -u submission/PC-001250/run_aerosol_nz.py   # ~265 s
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  PYTHONUSERBASE=.local \
  python3 -u submission/PC-001250/run_sensitivities.py  # ~315 s
```
