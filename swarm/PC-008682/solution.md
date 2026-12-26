# PC-008682: Long-Term Warming from the Natural Methane Feedback with a Responsive OH Sink (1750–3000 CE)

## 1. Executive Summary & Exact Scope

Using a transparent, zero-tuned, coupled global-mean CH₄–CO₂–climate emulator (`submission/PC-008682/ch4_co2_emulator.py`, RK4 with $\Delta t = 0.5\text{ yr}$), we quantify the additional global-mean surface warming ($\Delta T$) at both the temperature peak and year 3000 CE attributable to climate-sensitive natural methane emissions under RCMIP v5.1.0 **SSP1-2.6**, **SSP4-3.4**, and **SSP2-4.5** extended to 3000 CE across **ECS = 2.0–5.0 K**, explicitly comparing a constant CH₄ lifetime ($\tau = 9.5\text{ yr}$, CLIMBER-X baseline) against **10 responsive-lifetime parameterizations** spanning Holmes et al. (2013), Prather et al. (2012), Thornhill et al. (2021), FaIR v2 AR6, and Gromov et al. (2018) / Kleinen et al. (2021).

**Scope caveat (why this is `partial`, not a settled multi-model ESM answer):** All estimates come from a single 0D coupled box/IRF emulator (closed 4-box CO₂ cycle, 2-layer Geoffroy 2013 energy-balance model, global-mean OH lifetime parameterizations, and linearized natural CH₄ emission-temperature sensitivity $m$). Spatially resolved 3D ESM chemistry–climate couplings, interactive precipitation/inundation and peatland/permafrost hydrology, methane hydrates, open-system carbonate-sediment/silicate-weathering CO₂ drawdown after 2500 CE, and a tight multi-model observational constraint on $m$ remain outside this emulator's scope.

### Headline Quantitative Findings (feedback activated post-2015, matching MAGICC v7.6)

1. **Year-3000 and peak extra $\Delta T$ across ECS = 2–5 K (`L2_thornhill`: Holmes 2013 CH₄ + $T$/$q$ + NOₓ/CO/VOC + Thornhill 2021 CMIP6-mean BVOC/LNOₓ):**
   - **Under the MAGICC v7.6 / Sloughter et al. (2026) wetland prior** ($m \sim \mathcal{N}(30, 13^2)_+$ Tg CH₄ yr⁻¹ K⁻¹, $N=2000$ MC propagating Holmes/Prather/Thornhill/indirect-RE uncertainties):
     - **SSP1-2.6**: peak **0.018 [0.005, 0.030] K** (ECS=2) to **0.078 [0.020, 0.137] K** (ECS=5); year 3000 **0.005 [0.001, 0.010] K** (ECS=2) to **0.141 [0.036, 0.269] K** (ECS=5).
     - **SSP4-3.4**: peak **0.024 [0.006, 0.042] K** (ECS=2) to **0.104 [0.027, 0.244] K** (ECS=5); year 3000 **0.018 [0.005, 0.034] K** (ECS=2) to **0.197 [0.049, 0.388] K** (ECS=5).
     - **SSP2-4.5**: peak **0.066 [0.017, 0.115] K** (ECS=2) to **0.553 [0.142, 1.037] K** (ECS=5); year 3000 **0.071 [0.019, 0.126] K** (ECS=2) to **0.572 [0.147, 1.063] K** (ECS=5).
   - **Under the wide literature prior** ($m \sim \text{Uniform}[5, 75]$ Tg CH₄ yr⁻¹ K⁻¹, spanning Im 2025 / Zhang 2025 through Kleinen 2021 net natural):
     - **SSP2-4.5, ECS = 5 K**: peak **0.727 [0.151, 1.579] K**, year 3000 **0.750 [0.157, 1.609] K**.
     - At the Kleinen (2021) wetland slope $m = 52.6$ Tg CH₄ yr⁻¹ K⁻¹ (`L2_thornhill`, ECS = 5 K): peak / year-3000 extra $\Delta T$ = **0.144 / 0.279 K** (SSP1-2.6), **0.224 / 0.392 K** (SSP4-3.4), and **1.067 / 1.095 K** (SSP2-4.5). At the total net natural slope $m = 75$ Tg CH₄ yr⁻¹ K⁻¹: **0.231 / 0.440 K**, **0.427 / 0.605 K**, and **1.611 / 1.643 K** (reaching **2.217 K** under Gromov/Kleinen reactivity without direct $T$/$q$ OH acceleration).

2. **Responsive lifetime does NOT uniformly amplify natural-methane warming — competing OH terms nearly cancel or reverse depending on parameterization and scenario (at $m = 52.6$, ECS = 5 K, year-3000 vs `L0_const`):**
   - CH₄ self-feedback alone (`L1_ch4_only`, $s_{\text{CH}_4}=+0.31$, $f=1.34$) **amplifies** extra $\Delta T$ by **+9% (SSP1-2.6), +37% (SSP4-3.4), and +27% (SSP2-4.5)** (e.g. `0.903 → 1.150 K` in SSP2-4.5).
   - Direct temperature/water-vapor OH acceleration (`L1_holmes_cc`, $\gamma_T = -3.43\%\text{ K}^{-1}$) **strongly opposes** self-feedback: year-3000 extra $\Delta T$ shifts to **−6%** (`0.241 → 0.227 K`, SSP1-2.6), **+14%** (`0.274 → 0.312 K`, SSP4-3.4), and **+2%** (`0.903 → 0.920 K`, SSP2-4.5); under stronger `L1_holmes_t4` ($\gamma_T = -5.03\%\text{ K}^{-1}$), SSP2-4.5 drops **−7%** (`0.837 K`).
   - Collapsing anthropogenic NOₓ/CO/VOC precursors (`L2_holmes_prec`) lengthens baseline $\tau_{\text{OH}}$, raising year-3000 extra $\Delta T$ to **+10%** (`0.266 K`, SSP1-2.6), **+36%** (`0.371 K`, SSP4-3.4), and **+15%** (`1.038 K`, SSP2-4.5).
   - Adding CMIP6-mean BVOC (+2.8 % K⁻¹) and lightning NOₓ (−1.6 % K⁻¹) (`L2_thornhill`) yields **+16%** (`0.279 K`), **+43%** (`0.392 K`), and **+21%** (`1.095 K`).
   - Omitting direct $T$/$q$ OH acceleration (`L3_gromov`, Kleinen 2021 / Gromov 2018) lengthens $\tau_{\text{tot}}$ to **11.6 yr** (SSP4-3.4) and **12.0 yr** (SSP2-4.5), producing much larger amplification: **+30%** (`0.313 K`), **+82%** (`0.498 K`), and **+55%** (`1.398 K`).

3. **Testing the Kaufhold et al. (2025) CO₂-vs-CH₄ parity conjecture — ordering dependence & synergy (ECS 3 → 5 K attribution, $m = 52.6$):**
   - Under Kaufhold's **CO₂-first sequential ordering** (which assigns the entire nonlinear CO₂×CH₄ synergy to $\Delta T_{\text{CH}_4}$!), with explicit permafrost CO₂ (`PF50`, 50 PgC K⁻¹), the year-3000 $\Delta T_{\text{CH}_4}/\Delta T_{\text{CO}_2}$ feedback ratio in SSP2-4.5 is **0.593** (`L0_const`), **0.478** (`L2_holmes_prec`), **0.553** (`L2_thornhill`), and **0.986** (`L3_gromov`). **Crucial ordering caveat:** reversing the order (**CH₄-first**, holding CO₂ at its ECS = 3 K path) drops the ratio sharply to **0.230** (`L0_const`), **0.199** (`L2_holmes_prec`), **0.224** (`L2_thornhill`), and **0.330** (`L3_gromov`), with symmetric **Shapley ratios** of **0.388**, **0.324**, **0.369**, and **0.593** respectively (see §4.3 for full synergy magnitudes). Thus, "nearly equal" ($\sim 0.99$) holds **strictly** under Kaufhold's CO₂-first sequential protocol *and* Gromov/Kleinen reactivity (omitting direct $T$/$q$ OH acceleration); under symmetric Shapley allocation or full Holmes+Thornhill chemistry, CO₂ remains substantially larger than CH₄.
   - Without explicit permafrost CO₂ (`noPF`, AR6/FaIR v2 `r_T = 4 yr/K` only), total feedback share falls from **34–47%** (`PF50`) to **17–32%** (`noPF`), and CO₂-first $\Delta T_{\text{CH}_4}/\Delta T_{\text{CO}_2}$ ranges **0.86–1.67** in SSP2-4.5 (`1.28–2.54` in SSP4-3.4, `1.41–2.07` in SSP1-2.6).

4. **Regime shift in SSP4-3.4 peak timing:** Between `ECS = 4.5 K` (all peak in **2094 CE**) and `ECS = 5.0 K` at $m = 52.6$ Tg CH₄ yr⁻¹ K⁻¹, global warming switches from a ~2094 CE transient peak to a late-millennium peak under `L2_holmes_prec` (**2717 CE**), `L2_thornhill` (**2731 CE**), and `L3_gromov` (**2781 CE**), whereas `L2_holmes_t4_prec` and `L3_fair` remain at **2094 CE**. At $m = 75$ and `ECS = 5.0 K`, the peak shifts to **2767 CE** (`L2_holmes_prec`), **2784 CE** (`L2_thornhill`), and **2860 CE** (`L3_gromov`), creating the discontinuous jump visible in `fig2_deltaT_vs_ecs.png` (top-middle panel). The same transition occurs in SSP1-2.6 at `ECS = 5.0 K, m = 75` (peak year 2568 CE).

5. **Dominant uncertainty source:** Under the wide prior (`SSP2-4.5, ECS = 5 K`), Spearman rank correlation with year-3000 extra $\Delta T$ is dominated by the natural CH₄ sensitivity **$m$ ($\rho = +0.955$)**, far ahead of combined temperature–OH + BVOC + LNOₓ sensitivity ($\rho = +0.195$), BVOC ($\rho = +0.139$), $\tau_{\text{OH},2010}$ ($\rho = +0.129$), LNOₓ ($\rho = +0.124$), indirect O₃+H₂O forcing scale ($\rho = +0.094$), $\tau_{\text{Cl}}$ ($\rho = +0.088$), and $s_{\text{NO}_x}$ ($\rho = -0.072$).

---

## 2. Model Formulation & Exact Parameters

All data inputs are in `submission/PC-008682/data/rcmip_v510_ssp_1750_2500.csv.gz` (195 KB), extracted directly from RCMIP v5.1.0 annual means (`historical` 1750–2014 spliced to `ssp126`, `ssp434`, `ssp245` 2015–2500, linearly interpolated between anchor years). Extensions for 2501–3000 CE follow Meinshausen et al. (2020) and Kleinen et al. (2021): anthropogenic CO₂ and non-agricultural CH₄ = 0; agricultural CH₄, NOₓ, CO, VOC, N₂O concentration, and non-(CO₂, CH₄) ERF held constant at 2500 (= 2100 for ag CH₄: 69.2, 272.7, 122.1 Mt CH₄ yr⁻¹ for SSP1-2.6, SSP4-3.4, SSP2-4.5). Sensitivity to ramping agricultural CH₄ to 0 (over 2500–2750 or instantaneously at 2500) is tested in §5.

### 2.1 Coupled 10-State ODE System (1750–3000 CE)

1. **Interactive CH₄ mass balance:**
   $$\frac{dM}{dt} = E_{\text{anth}}(t) + E_{\text{nat}}(t, T) - \frac{M}{\tau_{\text{tot}}(M, T, E_{\text{prec}})}, \qquad \frac{1}{\tau_{\text{tot}}} = \frac{1}{\tau_{\text{OH}}} + \frac{1}{\tau_{\text{strat}}} + \frac{1}{\tau_{\text{soil}}} + \frac{1}{\tau_{\text{Cl}}}$$
   with $M$ in Tg CH₄, mixing ratio $C_{\text{CH}_4} = M / c_{\text{CH}_4}$, $c_{\text{CH}_4} = 2.75\text{ Tg ppb}^{-1}$ (Prather et al. 2012; uniform dry-air $2.844\text{ Tg ppb}^{-1}$ tested in §5), and 2010 sink lifetimes (Prather et al. 2012; Holmes et al. 2013 Sec. 5): $\tau_{\text{OH},2010} = 11.2 \pm 1.3\text{ yr}$, $\tau_{\text{strat}} = 120 \pm 24\text{ yr}$, $\tau_{\text{soil}} = 150 \pm 50\text{ yr}$, $\tau_{\text{Cl}} = 200 \pm 100\text{ yr}$, giving $\tau_{\text{tot},2010} = 9.150\text{ yr}$ (Holmes 2013 reports $9.14\text{ yr}$). Pre-industrial equilibrium closure sets $E_{\text{nat},0} = M_0/\tau_0 - E_{\text{anth},0}$ at 1750 ($C_{\text{CH}_4,0} = 731.41\text{ ppb}$).

2. **Lifetime parameterizations (all anchored to $\tau_{\text{OH},2010} = 11.2\text{ yr}$ at 2010 reference state $C_{\text{CH}_4}=1798\text{ ppb}$, $\Delta T = 0.90\text{ K}$, except `L0_const`):**
   - `L0_const`: fixed $\tau_{\text{tot}} = 9.5\text{ yr}$ (CLIMBER-X, Willeit et al. 2023 Sec. 2).
   - `L1_*` / `L2_*` (Holmes et al. 2013 Eq. 3, Table 2):
     $$\ln\!\left(\frac{\tau_{\text{OH}}}{\tau_{\text{OH},2010}}\right) = s_{\text{CH}_4}\ln\!\left(\frac{C_{\text{CH}_4}}{C_{\text{CH}_4,2010}}\right) + \gamma_T(T - T_{2010}) + s_{\text{NO}_x}\ln\!\left(\frac{E_{\text{NO}_x}+E_{\text{NO}_x}^{\text{nat}}}{E_{\text{NO}_x,2010}^{\text{tot}}}\right) + s_{\text{CO}}\ln\!\left(\frac{E_{\text{CO}}+E_{\text{CO}}^{\text{nat}}}{E_{\text{CO},2010}^{\text{tot}}}\right) + s_{\text{VOC}}\ln\!\left(\frac{E_{\text{VOC}}+E_{\text{VOC}}^{\text{nat}}}{E_{\text{VOC},2010}^{\text{tot}}}\right) + \Delta_{\text{bio}}(T)$$
     with $s_{\text{CH}_4} = 0.31 \pm 0.04$ (feedback factor $f = (1 - s_{\text{CH}_4}\tau_{\text{tot}}/\tau_{\text{OH}})^{-1} = 1.339$, matching Holmes 2013 $f = 1.34 \pm 0.06$), $\alpha_T = -3.0 \pm 0.8$ ($T_{\text{ref}} = 252\text{ K}$), $\alpha_q = -0.32 \pm 0.03$, $d\ln q/dT = 0.070\text{ K}^{-1}$ $\Rightarrow \gamma_T^{\text{CC}} = -0.0343\text{ K}^{-1}$ (`-3.43%/K`, matching Thornhill 2021 ACCMIP $-3.4 \pm 1.4\%\text{ K}^{-1}$); alternative `t4` uses Holmes Table 4 RCP8.5 total $\gamma_T = -0.0503\text{ K}^{-1}$ (`-5.03%/K`). Precursor sensitivities: $s_{\text{NO}_x}=-0.14\pm0.03$ (land; $-0.17$ incl. ship tested in §5), $s_{\text{CO}}=0.06\pm0.02$, $s_{\text{VOC}}=0.04\pm0.01$; natural backgrounds from Holmes (2013) Table 1: $32.8\text{ Mt NO}_x\text{ yr}^{-1}$ (10 TgN yr⁻¹), $400\text{ Mt CO yr}^{-1}$, $523\text{ Mt isoprene yr}^{-1}$. `L2_thornhill` adds CMIP6-mean BVOC ($+2.8 \pm 1.6\%\text{ K}^{-1}$) and lightning NOₓ ($-1.6 \pm 1.5\%\text{ K}^{-1}$) from Thornhill et al. (2021) Table 12 via $\ln(1 + 0.01 k \Delta T)$ inside $\ln(\tau_{\text{OH}}/\tau_{\text{OH},2010})$; note that because Table 12 quotes % K⁻¹ on *total* $\tau_{\text{CH}_4}$, placing them inside $\ln\tau_{\text{OH}}$ scales their realized effect on $\tau_{\text{tot}}$ by $\tau_{\text{tot}}/\tau_{\text{OH}} \approx 0.815$ at 2010. Note also that fixing the chemistry reference $T_{2010}=0.90\text{ K}$ across all ECS runs while simulated ECS = 3 K historical $T_{1750}(2010) = 0.734\text{ K}$ yields $\tau_{\text{OH}}(2010) = 11.354\text{ yr}$ ($\sim 1.4\%$ above $11.2\text{ yr}$).
   - `L3_fair`: FaIR v2 multiplicative factor (`OMS-NetZero/FAIR` `ch4_lifetime.py` & AR6 `species_configs_properties.csv`: `s_ch4 = 2.541e-4 ppb-1`, `s_nox = -2.565e-3`, `s_voc = 1.619e-3`, `s_n2o = -7.227e-4`, `s_T = -0.0408 K-1`).
   - `L3_gromov`: Kleinen et al. (2021) Eq. (1) / Gromov et al. (2018) EMAC power law $r_{\text{CH}_4} = 2.74\,(LN + 0.18\,RN)^{0.36}(M + 3.10\,RC)^{-0.48}$ (no explicit $T$/$q$ term), anchored to $\tau_{\text{OH},2010}$.

3. **Natural CH₄ emission feedback:** $E_{\text{nat}}(t, T) = \max(E_{\text{nat},0} + m\,(T - T_{2015}),\, 0)$ for $t > 2015$ (matching MAGICC v7.6 post-2015 switch in Sloughter et al. 2026); `start_year = 1750`, saturating `tanh(dT/5 K)*5 K`, and slow permafrost CH₄ (+15 Tg yr⁻¹ K⁻¹, $\tau=100\text{ yr}$) tested in §5. Literature range of $m$: Zhang et al. (2025) interannual $4.6\ [-0.4, 9.0]$ Tg CH₄ yr⁻¹ K⁻¹, Sloughter et al. (2026) MAGICC v7.6 $\mathcal{N}(30, 13^2)$ Mt K⁻¹, Zhang et al. (2017) fit $35.5$ Mt K⁻¹, Thornhill et al. (2021) Table 13 CMIP6 4×CO₂ UKESM1 $40$ / CESM2-WACCM $60$ Tg yr⁻¹ K⁻¹, Kleinen et al. (2021) wetland fits $37.4$ (1850–3000), $45.8$ (1850–2500), $52.6$ (1850–2300) Mt K⁻¹ (Sloughter 2026 Table A1), and total net natural $75$ Tg CH₄ yr⁻¹ K⁻¹ (1850–2200, Kleinen 2021 Sec. 3.1).

4. **Interactive CO₂ 4-box IRF + oxidized CH₄→CO₂:** Exact Leach et al. (2021) / FaIR v2 AR6 parameters (`a = [0.2173, 0.2240, 0.2824, 0.2763]`, `tau = [1e9, 394.4, 36.54, 4.304] yr`, `r_0=29.0 yr`, `r_a=8.19e-4 yr/GtCO2`, `r_u=8.46e-3 yr/GtCO2`, `r_T=4.0 yr/K`, `g_1=11.4126 yr`, `g_0=0.0101783`, `iirf_max=100 yr`, `7.8010 GtCO2/ppm = 2.1291 GtC/ppm`). Note that FaIR v2's closed-form log-linear $\alpha_{\text{CO}_2} = g_0 e^{\text{iirf}/g_1}$ approximates the exact 100-yr $\text{iIRF}_{100}$ integral to within $+4/-5\text{ yr}$ across the simulated range. Fossil CH₄ oxidation enters atmosphere as CO₂ (mass ratio $44.009/16.043$); extra natural CH₄ oxidation is OFF by default to avoid double-counting respired soil carbon (tested ON in §5). Optional slow permafrost CO₂ pool (`co2_pf_pgc_per_k = 50 PgC K-1`, $\tau=150\text{ yr}$) mimics CLIMBER-X's soil/permafrost carbon loss.

5. **Radiative forcing (zero double counting) & 2-layer EBM:** Meinshausen et al. (2020) CO₂ (+5% adjustment) and direct CH₄ (−14% adjustment) ERF (Etminan 2016 tested in §5), yielding $F_{2\times\text{CO}_2} = 3.934\text{ W m}^{-2}$. Background `rf_other = ERF_rcmip_tot - ERF_rcmip_CO2 - ERF_rcmip_CH4` already contains historical/SSP CH₄-induced tropospheric O₃ and stratospheric H₂O, so the AR6/FaIR v2 indirect CH₄ radiative efficiency ($1.75\times10^{-4} + 4.397\times10^{-5} - 2.27\times10^{-6} = 2.167\times10^{-4}\text{ W m}^{-2}\text{ ppb}^{-1}$) is applied *strictly* to the anomaly $(C_{\text{CH}_4} - C_{\text{CH}_4,\text{RCMIP}})$. Two-layer EBM uses Geoffroy et al. (2013) parameters ($C_1 = 7.3$, $C_2 = 106\text{ W yr m}^{-2}\text{ K}^{-1}$, $\gamma = 0.73\text{ W m}^{-2}\text{ K}^{-1}$, $\varepsilon = 1.0$; $\varepsilon = 1.28$ tested in §5), with $\lambda = F_{2\times\text{CO}_2}/\text{ECS}$. Temperature anomalies are rebased to 1850–1880 CE mean.

---

## 3. Multi-Benchmark Validation

### 3.1 Holmes et al. (2013) Table 4 & Analytical Perturbation Gain
- Exact feedback factor $f = 1.3392$ (Holmes 2013: $1.34 \pm 0.06$); $\tau_{\text{tot},2010} = 9.150\text{ yr}$ (Holmes/Prather: $9.14\text{ yr}$).
- Recomputing Holmes Table 4 RCP8.5 (2010→2100) multiplicatively yields **+16.06%** change in $\tau_{\text{CH}_4\times\text{OH}}$, within $0.3\sigma$ of Holmes's reported **+12.9 ± 10.8%**.
- Analytical steady-state perturbation gain test (`SSP2-4.5`, ECS=3, $m=1\text{ Tg yr}^{-1}\text{ K}^{-1}$ at year 3000): `L0_const` ODE gives $\Delta M/\Delta E_{\text{nat}} = 9.511\text{ yr}$ vs exact theory $\tau = 9.500\text{ yr}$; `L1_holmes_cc` gives $9.778\text{ yr}$ vs fixed-$T$ theory $f\tau_{\text{tot}} = 1.3594 \times 7.360 = 10.005\text{ yr}$ (the $-0.23\text{ yr}$ offset is the negative $T\to\text{OH}$ feedback acting on incremental warming).

### 3.2 RCMIP v5.1.0 Historical & Future Chemistry Check (`nat_ch4_fb = False`, ECS = 3.0 K)

| Scenario | Mode | $E_{\text{nat},0}$ (Tg/yr) | CO₂ 2014 / pk / 2500 (ppm) | CO₂ RMSE | CH₄ 2014 / pk / 2100 / 2500 (ppb) | CH₄ RMSE (ppb) | $\tau$ [2010, 2100, 2500] (yr) |
|---|---|---:|---|---:|---|---:|---|
| SSP1-2.6 | RCMIP target | — | 397.5 / 474.0 / 384.3 | — | 1831 / 1888 / 1056 / 864 | — | — |
| SSP1-2.6 | `L0_const` | 192.7 | 398.6 / 472.7 / 380.8 | 4.64 | 1866 / 1903 / 1122 / 905 | 43.7 | 9.50, 9.50, 9.50 |
| SSP1-2.6 | `L1_holmes_cc` | 251.3 | 399.0 / 473.3 / 380.8 | 4.52 | 2041 / 2085 / 1109 / 874 | 50.4 | 9.41, 7.92, 7.50 |
| SSP1-2.6 | `L2_holmes_prec` | 218.6 | 398.8 / 472.9 / 380.7 | 4.62 | 1912 / 1950 / 1081 / 870 | **20.0** | 9.27, 8.46, 8.32 |
| SSP1-2.6 | `L2_thornhill` | 220.9 | 398.8 / 472.9 / 380.8 | 4.60 | 1914 / 1956 / 1102 / 884 | **28.2** | 9.25, 8.55, 8.38 |
| SSP1-2.6 | `L3_fair` | 191.5 | 398.9 / 472.7 / 380.5 | 4.72 | 1846 / 1868 / 1021 / 804 | 56.0 | 9.23, 8.61, 8.49 |
| SSP1-2.6 | `L3_gromov` | 207.0 | 398.7 / 472.8 / 380.8 | 4.60 | 1853 / 1893 / 1130 / 899 | 41.0 | 9.15, 9.12, 8.95 |
| SSP4-3.4 | RCMIP target | — | 397.5 / 490.6 / 383.4 | — | 1831 / 2384 / 2336 / 1786 | — | — |
| SSP4-3.4 | `L0_const` | 192.7 | 398.6 / 484.2 / 365.8 | 15.01 | 1866 / 2094 / 2008 / 1608 | 195.2 | 9.50, 9.50, 9.50 |
| SSP4-3.4 | `L2_holmes_prec` | 218.6 | 398.8 / 484.7 / 366.2 | 14.69 | 1912 / 2275 / 2221 / 1766 | **54.0** | 9.27, 10.09, 9.88 |
| SSP4-3.4 | `L2_thornhill` | 220.9 | 398.8 / 484.8 / 366.3 | 14.65 | 1914 / 2315 / 2263 / 1794 | **36.3** | 9.25, 10.24, 10.00 |
| SSP4-3.4 | `L3_gromov` | 207.0 | 398.7 / 484.7 / 366.4 | 14.59 | 1853 / 2415 / 2386 / 1865 | 57.8 | 9.15, 11.09, 10.69 |
| SSP2-4.5 | RCMIP target | — | 397.5 / 643.7 / 579.2 | — | 1831 / 2046 / 1683 / 997 | — | — |
| SSP2-4.5 | `L0_const` | 192.7 | 398.6 / 638.6 / 592.0 | 5.50 | 1866 / 2010 / 1702 / 1088 | 66.2 | 9.50, 9.50, 9.50 |
| SSP2-4.5 | `L2_holmes_prec` | 218.6 | 398.8 / 638.6 / 591.7 | 5.42 | 1912 / 2072 / 1668 / 1021 | **25.0** | 9.27, 8.79, 8.24 |
| SSP2-4.5 | `L2_thornhill` | 220.9 | 398.8 / 638.9 / 592.0 | 5.47 | 1914 / 2090 / 1712 / 1060 | 47.7 | 9.25, 9.00, 8.50 |
| SSP2-4.5 | `L3_gromov` | 207.0 | 398.7 / 639.2 / 592.5 | 5.57 | 1853 / 2056 / 1774 / 1135 | 106.2 | 9.15, 9.62, 9.48 |

Notably, adding NOₓ/CO/VOC chemistry cuts SSP4-3.4 CH₄ RMSE from **195.2 ppb (`L0_const`) to 36.3 ppb (`L2_thornhill`) / 54.0 ppb (`L2_holmes_prec`)**, demonstrating that the emulator captures MAGICC7.0's NOₓ-collapse + CH₄-self-feedback lifetime lengthening with zero tuned parameters. (`L1_holmes_cc` omits historical NOₓ growth, yielding elevated $E_{\text{nat},0} = 251.3\text{ Tg/yr}$ and 2014 CH₄ = 2041 ppb; thus `L2_*` is far more accurate over the historical era.)

### 3.3 Sloughter et al. (2026) MAGICC v7.6 21st-Century Check (`L2_holmes_prec`, post-2015, $m=30$ Mt K⁻¹)
- **SSP1-2.6**: $\Delta E_{\text{nat}}(2050) = +22.9\text{ Mt yr}^{-1}$ (Sloughter Sec. 3.2: ">20 Mt yr⁻¹ by mid-century"), $\Delta\text{CH}_4(2100) = +96.9\text{ ppb}$, $\Delta T_{\text{pk}} = +0.034\text{ K}$, $\Delta T_{2100} = +0.040\text{ K}$.
- **SSP4-3.4**: $\Delta E_{\text{nat}}(2050) = +27.5\text{ Mt yr}^{-1}$, $\Delta T_{\text{pk}} = +0.046\text{ K}$, $\Delta T_{2100} = +0.052\text{ K}$.
- **SSP2-4.5**: $\Delta E_{\text{nat}}(2050) = +30.3\text{ Mt yr}^{-1}$, $\Delta\text{CH}_4(2100) = +218.6\text{ ppb}$, $\Delta T_{\text{pk}} = \Delta T_{2100} = +0.071\text{ K}$ ($+0.127\text{ K}$ at $m=52.6$). All match Sloughter et al. (2026) Conclusions ("a few hundredths to a tenth of a degree").

### 3.4 Kaufhold et al. (2025) CLIMBER-X Benchmark (`L0_const`, $\tau=9.5\text{ yr}$, $m=50$) & Kleinen et al. (2021)
- **CLIMBER-X comparison (peak / year-3000 $T_{1850}$, °C):**
  - SSP1-2.6: Kaufhold = **1.2 / 0.7** (ECS=2), **1.8 / 1.2** (ECS=3), **3.4 / 2.6** (ECS=5). Emulator `noPF` = 1.35/0.87, 1.87/1.36, 2.70/2.53; `PF50` = **1.37/0.92, 1.92/1.51, 3.22/3.15**.
  - SSP4-3.4: Kaufhold = **1.5 / –** (ECS=2), **2.3 / 1.8** (ECS=3), **4.6 / –** (ECS=5). Emulator `noPF` = 1.60/1.12, 2.22/1.74, 3.23/3.13; `PF50` = **1.64/1.18, 2.29/1.92, 3.88/3.86**.
  - SSP2-4.5: Kaufhold = **2.1 / 1.5** (ECS=2), **3.5 / 2.6** (ECS=3), **7.2 / 5.3** (ECS=5). Emulator `noPF` = 2.42/2.24, 3.70/3.60, 6.80/6.79; `PF50` = **2.54/2.41, 4.15/4.07, 8.58/8.58**.
  - **Physical cause of year-3000 SSP2-4.5 offset:** CLIMBER-X includes an open carbon cycle (marine carbonate-sediment dissolution + silicate rock weathering, Willeit et al. 2023 Sec. 3), producing lower CO₂ and $T$ after 2500 CE than our closed 4-box IRF ($\tau_0 = 10^9\text{ yr}$; RCMIP SSP2-4.5 ERF in 2500 is 4.66 W m⁻², implying equilibrium $\Delta T \approx 3.6\text{ K}$ at ECS = 3 K). Meanwhile, CLIMBER-X's permafrost carbon loss at ECS = 5 K accounts for why Kaufhold's SSP1-2.6 peak reaches 3.4 °C (matched closely by `PF50`: 3.22 °C, 150.5 PgC thawed vs `noPF` 2.70 °C).
- **Kleinen et al. (2021) comparison (`L3_gromov`, $m=75$, ECS=3):** $\Delta E_{\text{nat}}(2100)$ = **63.4** (SSP1-2.6), **103.5** (SSP4-3.4), **151.5** (SSP2-4.5) Tg yr⁻¹ (Kleinen Table 1 rise above 2000–2009: +76 / +148 Tg yr⁻¹ vs net natural baseline 220 Tg yr⁻¹, or +74 / +146 Tg yr⁻¹ vs wetland baseline 222 Tg yr⁻¹ for SSP1-2.6 and SSP2-4.5). Peak CH₄ = 1902 ppb (SSP1-2.6, ratio 1.01 vs RCMIP), 2944 ppb (SSP4-3.4, ratio 1.23), 2481 ppb (SSP2-4.5, ratio 1.21; Kleinen reports +50% in SSP2-4.5 at higher MPI-ESM warming/CO₂ fertilization without aerosols).

---

## 4. Main Results: Extra Warming from Natural CH₄ Across ECS, Pathways & Chemistry

Full 7-ECS × 11-mode × 3-SSP outputs live in `results_summary.json` and `main_results_table.csv`.

### 4.1 Deterministic Peak / Year-3000 Extra $\Delta T$ (K) at $m = 52.6\text{ Tg yr}^{-1}\text{ K}^{-1}$

| Scenario | ECS (K) | `L0_const` | `L1_holmes_cc` | `L2_holmes_prec` | `L2_thornhill` | `L3_gromov` | Peak yr (`L2_th`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| SSP1-2.6 | 2.0 | 0.026 / 0.009 | 0.030 / 0.006 | 0.031 / 0.009 | 0.032 / 0.009 | 0.033 / 0.011 | 2070 |
| SSP1-2.6 | 3.0 | 0.051 / 0.046 | 0.058 / 0.040 | 0.061 / 0.050 | 0.062 / 0.052 | 0.065 / 0.057 | 2071 |
| SSP1-2.6 | 4.0 | 0.082 / 0.121 | 0.088 / 0.112 | 0.093 / 0.134 | 0.096 / 0.140 | 0.106 / 0.154 | 2082 |
| SSP1-2.6 | 5.0 | 0.121 / 0.241 | 0.128 / 0.227 | 0.140 / 0.266 | 0.144 / 0.279 | 0.155 / 0.313 | 2083 |
| SSP4-3.4 | 2.0 | 0.032 / 0.021 | 0.041 / 0.026 | 0.043 / 0.033 | 0.044 / 0.034 | 0.047 / 0.040 | 2083 |
| SSP4-3.4 | 3.0 | 0.063 / 0.068 | 0.078 / 0.081 | 0.084 / 0.099 | 0.086 / 0.102 | 0.100 / 0.122 | 2093 |
| SSP4-3.4 | 4.0 | 0.103 / 0.150 | 0.126 / 0.175 | 0.136 / 0.211 | 0.140 / 0.220 | 0.155 / 0.271 | 2094 |
| SSP4-3.4 | 5.0 | 0.141 / 0.274 | 0.171 / 0.312 | 0.192 / 0.371 | 0.224 / 0.392 | 0.360 / 0.498 | **2731** |
| SSP2-4.5 | 2.0 | 0.094 / 0.103 | 0.106 / 0.113 | 0.117 / 0.128 | 0.120 / 0.131 | 0.130 / 0.142 | 2245 |
| SSP2-4.5 | 3.0 | 0.259 / 0.271 | 0.277 / 0.289 | 0.314 / 0.328 | 0.325 / 0.339 | 0.369 / 0.385 | 2550 |
| SSP2-4.5 | 4.0 | 0.513 / 0.537 | 0.536 / 0.561 | 0.606 / 0.634 | 0.634 / 0.664 | 0.762 / 0.798 | 2737 |
| SSP2-4.5 | 5.0 | 0.880 / 0.903 | 0.891 / 0.920 | 1.008 / 1.038 | 1.067 / 1.095 | 1.371 / 1.398 | 2939 |

![Time series at ECS = 5 K, m = 52.6 Tg/yr/K](fig1_timeseries_ecs5.png)

### 4.2 Probabilistic Monte Carlo Extra $\Delta T$ (`L2_thornhill`, $N=2000$ draws, median [5–95%])

| Scenario | ECS (K) | Sloughter prior $\mathcal{N}(30,13^2)_+$: pk / 3000 (K) | Wide prior $U[5,75]$: pk / 3000 (K) |
|---|---:|---|---|
| SSP1-2.6 | 2.0 | 0.018 [0.005, 0.030] / 0.005 [0.001, 0.010] | 0.023 [0.005, 0.044] / 0.007 [0.001, 0.015] |
| SSP1-2.6 | 3.0 | 0.035 [0.009, 0.059] / 0.028 [0.007, 0.051] | 0.044 [0.010, 0.086] / 0.036 [0.008, 0.076] |
| SSP1-2.6 | 4.0 | 0.053 [0.014, 0.092] / 0.072 [0.018, 0.135] | 0.068 [0.015, 0.139] / 0.095 [0.020, 0.209] |
| SSP1-2.6 | 5.0 | 0.078 [0.020, 0.137] / 0.141 [0.036, 0.269] | 0.101 [0.021, 0.222] / 0.188 [0.038, 0.426] |
| SSP4-3.4 | 2.0 | 0.024 [0.006, 0.042] / 0.018 [0.005, 0.034] | 0.031 [0.007, 0.061] / 0.024 [0.005, 0.050] |
| SSP4-3.4 | 3.0 | 0.047 [0.012, 0.084] / 0.053 [0.014, 0.101] | 0.061 [0.013, 0.125] / 0.070 [0.015, 0.152] |
| SSP4-3.4 | 4.0 | 0.076 [0.020, 0.135] / 0.113 [0.029, 0.217] | 0.098 [0.021, 0.198] / 0.150 [0.031, 0.333] |
| SSP4-3.4 | 5.0 | 0.104 [0.027, 0.244] / 0.197 [0.049, 0.388] | 0.138 [0.029, 0.447] / 0.263 [0.054, 0.600] |
| SSP2-4.5 | 2.0 | 0.066 [0.017, 0.115] / 0.071 [0.019, 0.126] | 0.085 [0.019, 0.169] / 0.092 [0.020, 0.188] |
| SSP2-4.5 | 3.0 | 0.174 [0.046, 0.311] / 0.181 [0.048, 0.326] | 0.226 [0.049, 0.470] / 0.236 [0.051, 0.492] |
| SSP2-4.5 | 4.0 | 0.335 [0.088, 0.612] / 0.351 [0.092, 0.639] | 0.439 [0.092, 0.934] / 0.459 [0.097, 0.976] |
| SSP2-4.5 | 5.0 | 0.553 [0.142, 1.037] / 0.572 [0.147, 1.063] | 0.727 [0.151, 1.579] / 0.750 [0.157, 1.609] |

![Peak and year-3000 extra warming vs ECS](fig2_deltaT_vs_ecs.png)

### 4.3 Full 11-Mode Chemistry Ablation (ECS = 5.0 K, $m = 52.6$) & CO₂ vs CH₄ Share (ECS 3 → 5 K)

At SSP2-4.5, ECS = 5 K, $m = 52.6$, year-3000 extra $\Delta T$ across all 11 modes is: `L1_holmes_t4` **0.837 K** ($\tau_{3000}=7.13$), `L1_t_only` **0.744 K** (7.84), `L0_const` **0.903 K** (9.50), `L1_holmes_cc` **0.920 K** (7.88), `L2_holmes_t4_prec` **0.944 K** (8.12), `L3_fair` **0.947 K** (8.30), `L2_holmes_prec` **1.038 K** (8.97), `L2_thornhill` **1.095 K** (9.51), `L1_ch4_only` **1.150 K** (9.90), `L2_thornhill_bvoc_only` **1.220 K** (10.61), `L3_gromov` **1.398 K** (12.02).

For Kaufhold-style ECS 3 → 5 K year-3000 attribution ($m=52.6$):
- **`PF50` (permafrost CO₂ = 50 PgC K⁻¹), SSP2-4.5 — full ordering decomposition:**

| Lifetime mode | CO₂-first ($\Delta T_{\text{CO}_2}$, $\Delta T_{\text{CH}_4}$) & ratio | CH₄-first ($\Delta T_{\text{CH}_4}$, $\Delta T_{\text{CO}_2}$) & ratio | Shapley ratio | 3→5 synergy (K) | ECS=5 2×2 synergy (K) |
|---|---|---|---:|---:|---:|
| `L0_const` | (1.180, 0.700 K) **0.593** | (0.351, 1.529 K) **0.230** | **0.388** | +0.348 | +0.739 |
| `L2_holmes_prec` | (1.188, 0.568 K) **0.478** | (0.292, 1.464 K) **0.199** | **0.324** | +0.276 | +0.796 |
| `L2_thornhill` | (1.200, 0.664 K) **0.553** | (0.342, 1.522 K) **0.224** | **0.369** | +0.322 | +0.853 |
| `L3_gromov` | (1.228, 1.211 K) **0.986** | (0.604, 1.834 K) **0.330** | **0.593** | +0.606 | +1.224 |

  Because CO₂-first sequential ordering places the entire nonlinear CO₂×CH₄ synergy (+0.276 to +0.606 K on 3→5; +0.739 to +1.224 K in the ECS = 5 2×2 factorial) inside $\Delta T_{\text{CH}_4}$, parity (`0.986`) occurs **only** under CO₂-first ordering *and* Gromov/Kleinen reactivity; reverse-order CH₄-first (`0.199–0.330`) and symmetric Shapley (`0.324–0.593`) always leave CO₂ larger than CH₄. Total `PF50` feedback shares (CO₂-first): SSP2-4.5 **39.5–46.6%** (total $\Delta T_{3\to5}$ = 4.44–5.24 K); SSP1-2.6 **38.0–42.4%** (CO₂-first ratio 0.719–1.064); SSP4-3.4 **34.2–41.5%** (CO₂-first ratio 0.541–1.093).
- **`noPF` (AR6/FaIR v2 `r_T=4` only):** SSP2-4.5 feedback share **24.8–32.0%**, CO₂-first ratio **0.859–1.669**.

---

## 5. Structural Sensitivity & Numerical Convergence

### 5.1 Structural Sensitivities (ECS = 5.0 K, `L2_holmes_prec`, $m = 52.6$, year-3000 extra $\Delta T$ in K)

| Perturbation | SSP1-2.6 | SSP4-3.4 | SSP2-4.5 |
|---|---:|---:|---:|
| Baseline (`L2_holmes_prec`, start 2015) | 0.266 | 0.371 | 1.038 |
| Saturating natural CH₄ ($T_{\text{sat}}=5\text{ K}$) | 0.260 | 0.350 | **0.765** (−26%) |
| Start year 1750 (uncalibrated to 2014 CH₄) | **0.616** | **0.672** | **1.342** |
| Agricultural CH₄ ramped to 0 (2500–2750) | 0.233 | **0.269** | 1.056 |
| Agricultural CH₄ = 0 at 2500 | 0.225 | 0.243 | 1.053 |
| Direct CH₄ ERF only (no O₃ / strat H₂O) | **0.182** | **0.225** | **0.669** (−36%) |
| Etminan (2016) instead of Meinshausen (2020) | 0.263 | 0.372 | 1.037 |
| EBM deep-ocean efficacy $\varepsilon=1.28$ | 0.280 | 0.375 | 0.994 |
| Extra permafrost CH₄ (+15 Tg yr⁻¹ K⁻¹, $\tau=100\text{ yr}$) | 0.363 | 0.498 | **1.357** |
| Oxidize extra natural CH₄ to net new CO₂ (double-count test) | 0.458 | 0.656 | **1.805** |
| Uniform dry-air $2.844\text{ Tg ppb}^{-1}$ (vs 2.75) | 0.259 | 0.356 | 1.003 |
| Combined land+ship $s_{\text{NO}_x}=-0.17$ (vs −0.14) | 0.281 | 0.391 | 1.076 |
| Explicit permafrost CO₂ (50 PgC K⁻¹) | 0.466 | 0.601 | **1.532** |
| High BVOC (CESM2-WACCM +5.48 % K⁻¹, no LNOₓ) | 0.336 | 0.487 | **1.407** |
| High LNOₓ (GISS-E2-1 −3.75 % K⁻¹, BVOC +2.08) | 0.248 | 0.338 | 0.907 |

### 5.2 Numerical Convergence (Stiffest Case: SSP2-4.5, ECS = 5.0 K, `L2_thornhill`, $m = 75$)

Fastest CO₂ box effective timescale at 1750 is $\alpha_{\text{CO}_2}\tau_3 \approx 0.556\text{ yr}$; therefore explicit RK4 requires $\Delta t < 2.785 \times 0.556 \approx 1.55\text{ yr}$. Accordingly, $\Delta t = 2.0\text{ yr}$ is linearly unstable for all three explicit solvers, while $\Delta t \le 1.0\text{ yr}$ converges at exact theoretical order ($O(\Delta t)$, $O(\Delta t^2)$, $O(\Delta t^4)$) down to $\Delta t = 0.0625\text{ yr}$ (one step finer than 0.125 yr; main runs use 0.5 yr). Reference (`rk4`, $\Delta t = 0.0625\text{ yr}$): $\Delta T_{\text{pk}} = 1.61094536\text{ K}$, $\Delta T_{3000} = 1.64277809\text{ K}$.

| Solver | $\Delta t$ (yr) | $|\text{err}(\Delta T_{\text{pk}})|$ (K) | $|\text{err}(\Delta T_{3000})|$ (K) | $\|T - T_{\text{ref}}\|_\infty$ (K) | $\|\text{CH}_4 - \text{CH}_{4,\text{ref}}\|_\infty$ (ppb) |
|---|---:|---:|---:|---:|---:|
| Euler | 2.0 | $1.61$ (unstable) | $2.70$ | $25.1$ | $2580$ |
| Euler | 1.0 | $6.88\times10^{-3}$ | $7.15\times10^{-3}$ | $2.32\times10^{-1}$ | $9.36$ |
| Euler | 0.5 | $3.37\times10^{-3}$ | $3.51\times10^{-3}$ | $1.08\times10^{-1}$ | $4.59$ |
| Euler | 0.25 | $1.67\times10^{-3}$ | $1.74\times10^{-3}$ | $5.21\times10^{-2}$ | $2.27$ |
| Euler | 0.125 | $8.31\times10^{-4}$ | $8.65\times10^{-4}$ | $2.56\times10^{-2}$ | $1.13$ |
| Euler | 0.0625 | $4.15\times10^{-4}$ | $4.32\times10^{-4}$ | $1.27\times10^{-2}$ | $5.64\times10^{-1}$ |
| RK2 | 1.0 | $1.22\times10^{-4}$ | $1.22\times10^{-4}$ | $1.63\times10^{-2}$ | $2.08\times10^{-1}$ |
| RK2 | 0.5 | $2.82\times10^{-5}$ | $2.84\times10^{-5}$ | $3.75\times10^{-3}$ | $4.87\times10^{-2}$ |
| RK2 | 0.25 | $6.78\times10^{-6}$ | $6.83\times10^{-6}$ | $9.02\times10^{-4}$ | $1.18\times10^{-2}$ |
| RK2 | 0.125 | $1.66\times10^{-6}$ | $1.67\times10^{-6}$ | $2.21\times10^{-4}$ | $2.89\times10^{-3}$ |
| RK2 | 0.0625 | $4.11\times10^{-7}$ | $4.13\times10^{-7}$ | $5.47\times10^{-5}$ | $7.18\times10^{-4}$ |
| **RK4** | 1.0 | $1.96\times10^{-7}$ | $1.99\times10^{-7}$ | $3.67\times10^{-5}$ | $6.48\times10^{-4}$ |
| **RK4** | **0.5 (main)** | **$9.61\times10^{-9}$** | **$8.62\times10^{-9}$** | **$2.09\times10^{-6}$** | **$3.75\times10^{-5}$** |
| **RK4** | 0.25 | $5.29\times10^{-10}$ | $1.76\times10^{-9}$ | $1.25\times10^{-7}$ | $2.25\times10^{-6}$ |
| **RK4** | 0.125 | $1.12\times10^{-9}$ | $2.37\times10^{-9}$ | $7.17\times10^{-9}$ | $1.30\times10^{-7}$ |
| **RK4** | 0.0625 | $1.16\times10^{-9}$* | $2.41\times10^{-9}$* | $0.00$ | $0.00$ |

*\*8-decimal JSON rounding floor of `ref_dT_pk` / `ref_dT_3000`; raw array diffs are identically `0.00`.*

**Monte Carlo convergence** (`SSP2-4.5, ECS = 5 K, Sloughter prior, L2_thornhill`, $\Delta t = 1.0\text{ yr}$ RK4; vectorized vs scalar cross-check max diff = **`0.000e+00 K`**; $\Delta t = 1.0$ vs $0.5\text{ yr}$ max diff = **`3.46e-5 K`**):
- $N = 250$: 3000 median **0.5692** [0.1221, 1.0718] K
- $N = 500$: **0.5512** [0.1335, 1.0640] K
- $N = 1000$: **0.5640** [0.1465, 1.0811] K
- **$N = 2000$ (main)**: **0.5717** [0.1472, 1.0631] K
- $N = 4000$ (2× beyond): **0.5591** [0.1405, 1.0622] K (quantiles converged to $\le 0.013\text{ K}$).

![Numerical convergence](fig3_convergence.png)

---

## 6. Closest Prior Results, Weakest Step & References

**Closest prior results (all opened directly during this session):**
- **Kaufhold et al. (2025)**, *Environ. Res. Lett.* 20, 044027 (`10.1088/1748-9326/adb6be`) — CLIMBER-X 1850–3000 CE under SSP1-2.6/4-3.4/2-4.5, ECS = 2–5 K, *constant* $\tau_{\text{CH}_4} = 9.5\text{ yr}$. Explicitly posed the responsive-lifetime question.
- **Kleinen et al. (2021)**, *Environ. Res. Lett.* 16, 094006 (`10.1088/1748-9326/ac1814`) — MPI-ESM 1850–3000 CE with prescribed CO₂/N₂O and Gromov (2018) reactivity (no explicit $T$/$q$ OH acceleration); ~75 Tg CH₄ yr⁻¹ K⁻¹ total net natural emissions.
- **Sloughter et al. (2026)**, *Geosci. Model Dev.* 19, 9063–9076 (`10.5194/gmd-19-9063-2026`) — MAGICC v7.6 linear wetland CH₄ feedback $m\sim\mathcal{N}(30, 13^2)$ Mt K⁻¹, mainly 2015–2100 AR6 C1–C3 scenarios.
- **Additional opened sources:** Willeit et al. (2023), *GMD* 16, 3501–3534 (CLIMBER-X carbon cycle, $\tau_{\text{CH}_4}=9.5\text{ yr}$); Holmes et al. (2013), *ACP* 13, 285–302 (Table 1 natural backgrounds, Table 2 OH sensitivities, Table 4 RCP8.5, $f=1.34\pm0.06$); Thornhill et al. (2021), *ACP* 21, 1105–1128 (Tables 12–13 CMIP6 BVOC/LNOₓ/wetland feedbacks, ACCMIP $-3.4\pm1.4\%\text{ K}^{-1}$); Zhang et al. (2025), *Biogeosciences* 22, 305–321 (16-model 2000–2020 wetland $\gamma = 4.6$ [-0.4, 9.0] Tg yr⁻¹ K⁻¹); Im et al. (2025), *Environ. Res.: Climate* 4, 015008 (GISS-E2.1 1995–2050); FaIR v2 AR6 defaults (`OMS-NetZero/FAIR` `species_configs_properties.csv`, `ch4_lifetime.py`, `ghg.py`, `energy_balance_model.py`); RCMIP v5.1.0 (`rcmip-emissions/concentrations/radiative-forcing-annual-means-v5-1-0.csv`).

**Weakest step:** Linearly extrapolating a constant, reversible temperature-sensitivity slope $m$ (from 21st-century or pre-2300 fits) up to 3000 CE and $\Delta T \approx 6\text{–}8\text{ K}$ without explicit tropical precipitation/inundation shifts, soil-carbon substrate depletion, permafrost thaw hydrology, or 3D OH photochemistry (where shifting emission locations and high-CH₄ nonlinearity can violate Holmes's log-linear extrapolation). In our sensitivity checks, post-2300 saturation cuts SSP2-4.5 ECS = 5 K warming by 26%, and $m$ alone carries Spearman $\rho = +0.955$.

## 7. Reproduction Command

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-008682/run_experiments.py
```

Runtime: ~219 s (single CPU process). Reproduces `results_summary.json`, `main_results_table.csv`, `fig1_timeseries_ecs5.png`, `fig2_deltaT_vs_ecs.png`, and `fig3_convergence.png` from `data/rcmip_v510_ssp_1750_2500.csv.gz` and `ch4_co2_emulator.py`.
