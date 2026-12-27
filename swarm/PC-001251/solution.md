# PC-001251: Non-CO₂ Forcing and Forcing Efficacy at the Last Glacial Maximum

**Verdict:** `partial` (rigorous offline radiative decomposition of the sole Pangeo GCS PMIP4/CMIP6 `lgm` archive with complete surface+TOA radiative fields, exact algebraic reconciliation of the 2.4×–3.8× land-ice/LGM efficacy literature, and Monte Carlo uncertainty/inversion propagation across seven forcing budgets; does **not** run new fixed-SST 3D AGCM single-factor experiments from scratch, which remain open).

---

## 1. Executive Summary & Headline Quantitative Claims

At the Last Glacial Maximum (LGM, ~21 ka), non-CO₂ boundary conditions (ice sheets, lowered sea level, vegetation, airborne mineral dust, CH₄, and N₂O) supplied roughly **65–75%** of total glacial radiative forcing across standard literature budgets, yet their **effective radiative forcing (ERF)** and **efficacy ($\varepsilon_i$)** relative to CO₂ remain coupled to forcing definitions and pattern effects. We obtain four reproducible, verified results:

1. **Exact kernel-free radiative decomposition of `MIROC-ES2L` (PMIP4/CMIP6 `lgm` vs. `piControl`, `r1i1p1f2`, `v20191002`):** Among all PMIP4 `lgm` models hosted on Pangeo GCS (`AWI-ESM-1-1-LR`, `INM-CM4-8`, `MIROC-ES2L`, `MPI-ESM1-2-LR`), `MIROC-ES2L` is the **only** model providing all seven radiative fluxes (`rsdt`, `rsut`, `rsutcs`, `rsds`, `rsus`, `rlut`, `rlutcs`) needed for an isotropic single-layer shortwave (SW) inversion (exact 6-permutation Shapley attribution, closure error $4.45 \times 10^{-16}\text{ W m}^{-2}$, clear-sky `piControl` validation error $3.20 \times 10^{-15}\text{ W m}^{-2}$). For `lgm` last 50 yr minus `piControl` last 200 yr ($\Delta T_{\mathrm{tas}} = -4.038\text{ K}$, $\Delta N_{\mathrm{TOA}} = +0.514\text{ W m}^{-2}$ calendar-weighted):
   - $\Delta\mathrm{SW}_{\mathrm{net}} = -4.722 = \Delta\mathrm{SW}_{\mathrm{alb}}(-2.629) + \Delta\mathrm{SW}_{r,\mathrm{scat}}(-1.389) + \Delta\mathrm{SW}_{t,\mathrm{trans}}(-0.732) + \Delta\mathrm{SW}_{\mathrm{orb}}(+0.028)\text{ W m}^{-2}$.
   - $\Delta\mathrm{LW}_{\mathrm{net}} = +5.236 = \Delta\mathrm{LW}_{\mathrm{cs}}(+4.938) + \Delta\mathrm{LW}_{\mathrm{CRE}}(+0.298)\text{ W m}^{-2}$, with $\Delta\mathrm{SW}_{\mathrm{CRE}} = +2.397\text{ W m}^{-2}$ (strong SW cloud masking of the bright glacial surface).
   - Over standard land-ice boxes (using the PI land mask `sftlf >= 50%`, 7.13% of global area), the **coupled** surface-albedo TOA response is $-1.261\text{ W m}^{-2}$ (`-1.167` narrow, `-1.327` wide): Laurentide/Cordillera $-0.963$, Fennoscandian $-0.179$, Greenland $-0.031$, Antarctica $-0.080$, Patagonia $-0.009\text{ W m}^{-2}$. Non-ice land contributes $-0.544$ (23.07% area), polar ocean/sea ice $-0.664$ (17.70%), tropical/subtropical ocean $-0.080$ (48.24%), and exposed-shelf proxy ocean boxes $-0.080\text{ W m}^{-2}$ net (Sunda–Sahul $-0.044$, Barents–Kara $-0.041$, Beringia $+0.005\text{ W m}^{-2}$; **caveat**: PI ocean mask mixes sea ice with shelf exposure in high latitudes). **Crucial distinction:** $\Delta\mathrm{SW}_{\mathrm{alb}}$ is a **coupled equilibrium response** (including fast/slow snow, sea-ice, and cloud-masking feedbacks), **not** a fixed-SST land-ice ERF.

2. **Discovery of a state-dependent energy-conservation offset in `MIROC-ES2L` `lgm`:** Although `MIROC-ES2L` underwent an 8,960-yr spin-up (Kageyama et al., 2021, Table 1) and is thermally stationary in the archived 100 yr (`lgm` $dT/dt = -0.022\text{ K century}^{-1}$, $dN_{\mathrm{TOA}}/dt = +0.048\text{ W m}^{-2}\text{ century}^{-1}$), its absolute global-mean energy balance shifts sharply relative to `piControl` (Gregorian calendar-weighted CSV means; turbulent fluxes `hfss`/`hfls` equal-month): `piControl` last 200 yr has $N_{\mathrm{TOA}} = +0.896$, $N_{\mathrm{SFC}} = +1.253$, atmospheric residual $\mathrm{ATM\_RES} = N_{\mathrm{TOA}} - N_{\mathrm{SFC}} = -0.357\text{ W m}^{-2}$; `lgm` last 50 yr has $N_{\mathrm{TOA}} = +1.412$, $N_{\mathrm{SFC}} = +2.047$, $\mathrm{ATM\_RES} = -0.634\text{ W m}^{-2}$ ($\Delta N_{\mathrm{TOA}} = +0.517$, $\Delta N_{\mathrm{SFC}} = +0.794$, $\Delta\mathrm{ATM\_RES} = -0.277\text{ W m}^{-2}$). Thus $\Delta N_{\mathrm{TOA}}$ cannot be assumed purely oceanic heat uptake. Relative to `MIROC-ES2L` `abrupt-4xCO2` Gregory-150 ($\mathrm{ECS} = 2.663\text{ K}$, $\mathrm{ERF}_{2\times} = 4.127\text{ W m}^{-2}$, $\lambda_{4\times} = -1.550\text{ W m}^{-2}\text{ K}^{-1}$), assuming $F_{\mathrm{LGM}} = -6.1\text{ W m}^{-2}$ gives $\varepsilon_{\mathrm{LGM}} = 0.946$ ($\Delta N_{\mathrm{TOA}}$-adjusted) vs. $1.026$ ($\Delta N = 0$); assuming $F_{\mathrm{LGM}} = -8.25\text{ W m}^{-2}$ gives $0.714$ vs. $0.759$. We also document that the archived CMIP6 `lgm` `r1i1p1f2` `v20191002` output (time origin `3200-01-16`, 100 yr) yields $\Delta T_{\mathrm{tas}} = -4.038\text{ K}$ (matching PI $14.993^\circ\text{C}$ vs. Ohgaito et al., 2021's $14.99^\circ\text{C}$), whereas Ohgaito et al. (2021, Sec. 4.2) report $-4.4^\circ\text{C}$ for LGM−PI.

3. **Exact algebraic reconciliation of Stap et al. (2019) ($\varepsilon_{\mathrm{LI}} = 0.45$), Zhu & Poulsen (2021) ($\varepsilon_{\mathrm{LIS}} = 1.1$), and Cooper et al. (2024) ($\varepsilon_{\mathrm{LGM}} = 1.7$):**
   - Stap et al. (2019, *ESD*) compute $\varepsilon_{\mathrm{LI}} = \frac{\omega}{1-\omega}\frac{\Delta R_{\mathrm{CO_2}}}{\Delta R_{\mathrm{LI}}} = \frac{0.46}{0.54}\frac{-2.04}{-3.88} = 0.448 \approx 0.45^{+0.34}_{-0.20}$.
   - Replacing only the forcing denominator with Zhu & Poulsen's (2021) CESM1.2 land-ice+elevation+sea-level $\mathrm{ERF}_\alpha = -3.2\text{ W m}^{-2}$ lifts $\varepsilon$ to $0.543$ ($\times 1.21$); replacing it with $\mathrm{ERF}_{\mathrm{fsst}} = -1.9\text{ W m}^{-2}$ lifts $\varepsilon$ to $0.915$ ($\times 2.04$!). Replacing $\Delta R_{\mathrm{CO_2}}$ with $\mathrm{ERF}_{\mathrm{GHG}} = -2.8\text{ W m}^{-2}$ and $\mathrm{ERF}_\alpha = -3.2\text{ W m}^{-2}$ yields $0.745$; substituting CESM1.2's slab-ocean ice-sheet cooling share $\omega_{\mathrm{SOM}} = 3.2/5.3 = 0.604$ and $\varepsilon_{\mathrm{GHG}} = 0.9$ yields $1.200$ (direct Table 1 ratio $(-3.2/-3.2)/(3.6/3.9) = 1.083 \approx 1.1 \pm 0.1$).
   - Under Cooper et al. (2024)'s LGM pattern effect $\Delta\lambda = \lambda_{2\times} - \lambda_{\mathrm{LGM}} \sim \mathcal{N}(-0.37, 0.23)\text{ W m}^{-2}\text{ K}^{-1}$, the analytical identity $\varepsilon_{\mathrm{LGM}} = \lambda_{2\times}/(\lambda_{2\times} - \Delta\lambda)$ gives median $1.30$ [95%: $0.95, 2.05$] at $\mathrm{ECS}=2.5\text{ K}$, $1.39$ [$0.94, 2.60$] at $3.0\text{ K}$, $1.48$ [$0.93, 3.48$] at $3.5\text{ K}$, and $1.58$ [$0.92, 4.65$] at $4.0\text{ K}$ (vs. Cooper et al.'s 5-AGCM bootstrap median $1.7$ [$1.5, 2.0$], mean $2.1$, SD $1.1$, elevated by small-$\lambda_{\mathrm{LGM}}$ behavior in CAM6).

4. **Seven-scenario Monte Carlo forcing-budget & agent-efficacy propagation ($N=200{,}000$, converged across $50\text{k}\text{–}400\text{k}$ and 4 seeds):**
   - Across `S1`–`S6`, median $F_{\mathrm{non\text{-}CO_2}}$ spans **$-3.80$ to $-6.15\text{ W m}^{-2}$** ($64.7\%\text{–}74.5\%$ of $F_{\mathrm{tot}} = -5.87$ to $-8.25\text{ W m}^{-2}$), shifting implied ECS (with Cooper et al., 2024 $\Delta\lambda$) from **$2.27\text{ K}$ (`S1`: Cooper24/WCRP20)** to **$2.51\text{ K}$ (`S2`: Zhu $\mathrm{ERF}_\alpha$ + Ohgaito dust)** to **$2.90\text{ K}$ (`S3`: Zhu $\mathrm{ERF}_{\mathrm{fsst}}$ + Ohgaito dust)** and **$2.93\text{ K}$ (`S5`: GHG+LIS only)** — demonstrating that unresolved forcing-definition and dust/vegetation choices shift inferred ECS by **$+0.65\text{ K}$** ($2.274\text{ to }2.925\text{ K}$), comparable to the pattern effect itself.
   - Fixing $\mathrm{ECS} = 3.0\text{ K}$ ($F_{2\times}=4.0\text{ W m}^{-2}$), $\varepsilon_{\mathrm{GHG}} = 0.9$ ($F_{\mathrm{GHG}}=-2.668\pm 0.212\text{ W m}^{-2}$), $\varepsilon_{\mathrm{LIS}} = 1.1$ ($F_{\mathrm{LIS}}=-3.20\text{ W m}^{-2}$, $\sigma_{\mathrm{LIS}}=0.20$ in `S2` or $0.70\text{ W m}^{-2}$ in `S1`), and $\varepsilon_{\mathrm{veg}} = 1.0$ ($F_{\mathrm{veg}} = -1.10\pm 0.50\text{ W m}^{-2}$) leaves a required dust effective forcing $\varepsilon_{\mathrm{dust}} F_{\mathrm{dust}} = -0.98 \pm 1.45\text{ W m}^{-2}$ (`S2` forcing + $\Delta T$ spreads) to $\pm 1.63\text{ W m}^{-2}$ (`S1` spreads; $\pm 1.33\text{ W m}^{-2}$ temperature-only) for $\Delta T = -6.0 \pm 1.0\text{ K}$ (central ratio $\varepsilon_{\mathrm{dust}} \approx 3.5$ if $F_{\mathrm{dust}} = -0.28\text{ W m}^{-2}$ from Ohgaito et al., 2018, though **within $0.48\sigma$ (`S2`) to $0.43\sigma$ (`S1`)** of $\varepsilon_{\mathrm{dust}}=1$). Under Tierney20's tighter $\Delta T = -6.1 \pm 0.2\text{ K}$ at Cooper et al.'s (2026) $\mathrm{ECS}=2.8\text{ K}$, forcing spread ($\pm 0.58$ to $\pm 0.94\text{ W m}^{-2}$) dominates over the $\pm 0.29\text{ W m}^{-2}$ temperature-only spread, giving $-1.69 \pm 0.65\text{ W m}^{-2}$ (`S2`) to $-1.69 \pm 0.98\text{ W m}^{-2}$ (`S1`) — a modest **$2.19\sigma$ (`S2`) to $1.44\sigma$ (`S1`)** tension with $-0.28\text{ W m}^{-2}$ at $\varepsilon_{\mathrm{dust}}=1$ (falling to $1.40\sigma\text{–}1.13\sigma$, $\pm 1.01\text{–}1.25\text{ W m}^{-2}$, if $F_{2\times}=4.0\pm 0.3\text{ W m}^{-2}$ and Zhu & Poulsen's $\pm 0.1$ efficacy uncertainties are also propagated; versus $+1.02 \pm 1.33\text{ W m}^{-2}$ [`S2`] / $\pm 1.52\text{ W m}^{-2}$ [`S1`] if $\Delta T = -4.5 \pm 0.9\text{ K}$).

---

## 2. Exact Problem Scope & Source Inventory

PC-001251 asks: *(i)* how large were the ERFs from LGM ice sheets, sea level, and mineral dust (TOA net radiation after rapid adjustments), and *(ii)* what are their global-mean temperature efficacies relative to CO₂ in a stated reference climate? Computing new multi-model fixed-SST 3D AGCM single-factor experiments from scratch is outside the offline scope of this study, so this solution is rated **`partial`**: it performs an exact radiative decomposition of the available PMIP4 coupled archive (`MIROC-ES2L`), verifies physical energy-closure caveats, reconciles every major published efficacy estimate algebraically, and propagates forcing/dust/vegetation uncertainty quantitatively.

### Primary sources consulted
| Short key | Paper / Data | Venue & DOI / URL | Role / Verified numbers used |
|---|---|---|---|
| Sherwood & Forest 2024 | *Opinion: Can uncertainty in climate sensitivity be narrowed further?* | *ACP* 24, 2679–2686, [10.5194/acp-24-2679-2024](https://acp.copernicus.org/articles/24/2679/2024/) | Posing paper; flags forcing adjustments & efficacies of ice sheets, sea level, dust, and vegetation |
| Cooper et al. 2024 | *LGM pattern effects reduce climate sensitivity estimates* | *Sci. Adv.*, [10.1126/sciadv.adk9461](https://pmc.ncbi.nlm.nih.gov/articles/PMC11023557/) | 5 AGCMs (`CAM4, CAM5, CAM6, GFDL-AM4, HadGEM3-GC3.1-LL`, 19 runs); $\Delta\lambda \sim \mathcal{N}(-0.37, 0.23)$; $\varepsilon_{\mathrm{LGM}}$ med $1.7$ [95%: $1.5, 2.0$], mean $2.1$, SD $1.1$; quotes WCRP20 prior below* |
| Cooper et al. 2026 | *Paleoclimate pattern effects help constrain climate sensitivity...* | *PNAS*, [10.1073/pnas.2511370123](https://eprints.whiterose.ac.uk/id/eprint/239923/1/cooper-et-al-2026-paleoclimate-pattern-effects-help-constrain-climate-sensitivity-and-21st-century-warming.pdf) | Combines LGM + Pliocene (modern ECS med $2.8^\circ\text{C}$, 66%: $2.4\text{–}3.4$, 90%: $2.1\text{–}4.0$); **note**: $\Delta F_{\mathrm{NonGHG}} = 1.7 \pm 1.0\text{ W m}^{-2}$ and $\Delta\lambda = -0.37 \pm 0.32$ are **Pliocene**, not LGM |
| Zhu & Poulsen 2021 | *LGM climate forcing and ocean dynamical feedback...* | *Clim. Past* 17, 253–267, [10.5194/cp-17-253-2021](https://doi.org/10.5194/cp-17-253-2021) | CESM1.2 Table 1 (`ATM` 30 yr, `SOM` 60 yr, `FCM` 900+ yr) ERF$_{\mathrm{fsst}}$, ERF$_\alpha$, $\varepsilon$ |
| Stap et al. 2019 | *Including efficacy of land ice changes in paleoclimate CS* | *ESD* 10, 333–345, [10.5194/esd-10-333-2019](https://doi.org/10.5194/esd-10-333-2019) | $\Delta R_{\mathrm{CO_2}}=-2.04$, $\Delta R_{\mathrm{LI}}=-3.88$, $\omega = 0.46\pm 0.14$ (range $0.20\text{–}0.68$)*, $\varepsilon_{\mathrm{LI}} = 0.45^{+0.34}_{-0.20}$ |
| Ohgaito et al. 2018 | *Effect of high dust amount on surface temperature during the LGM* | *Clim. Past* 14, 1565–1581, [10.5194/cp-14-1565-2018](https://doi.org/10.5194/cp-14-1565-2018) | MIROC-ESM Table 2 & 3 TOA ARI+ACI dust forcing: $-0.29$ (`LGM.a-PI.a`), $-0.27$ (`LGMglac.a-PI.a`); >80% of NH warming from snow ageing |
| Ohgaito et al. 2021 | *PMIP4 experiments using MIROC-ES2L Earth system model* | *GMD* 14, 1195–1217, [10.5194/gmd-14-1195-2021](https://doi.org/10.5194/gmd-14-1195-2021) | PI `tas` $= 14.99^\circ\text{C}$, LGM `tas` anomaly quoted as $-4.4^\circ\text{C}$ (Sec. 4.2); step-wise spin-up |
| Shi et al. 2023 | *Unraveling the complexities of the LGM climate...* | *Clim. Past* 19, 2157–2175, [10.5194/cp-19-2157-2023](https://doi.org/10.5194/cp-19-2157-2023) | AWI-ESM single-factor $\Delta T$: full $-4\text{ K}$, GHG $-2.05$, ice $-1.34$, orbital $-0.03$, GHG+ice $-3.32$, residual $-0.68\text{ K}$ (land–sea mask) |
| Kageyama et al. 2021 | *PMIP4 LGM intercomparison* | *Clim. Past* 17, 1065–1089, [10.5194/cp-17-1065-2021](https://doi.org/10.5194/cp-17-1065-2021) | `MIROC-ES2L` spin-up $8{,}960\text{ yr}$ (`6760` physical + `2200` ESM), ECS $2.7\text{ K}$ |
| Sherriff-Tadano et al. 2021 | *Impact of mid-glacial ice sheets on deep ocean circulation* | *Clim. Past* 17, 95–110, [10.5194/cp-17-95-2021](https://doi.org/10.5194/cp-17-95-2021) | MIS3/MIS5a context: Laurentide expansion cools globe $-1.1^\circ\text{C}$ (~40% of total) via AMOC/NADW |
| Takemura et al. 2009 | *Mineral dust radiative forcing at LGM (SPRINTARS)* | *ACP* 9, 3061–3073 (**abstract-level HTML only**) | DRF $\approx 0$ at tropopause ($-0.4\text{ W m}^{-2}$ sfc), indirect (INP) $-0.9\text{ W m}^{-2}$ |
| Meinshausen et al. 2020 | *The shared socio-economic pathway (SSP) greenhouse gas concentrations and their extensions to 2500 (Table 3)* | *GMD* 13, 3571–3605, [10.5194/gmd-13-3571-2020](https://doi.org/10.5194/gmd-13-3571-2020) | Analytical GHG SARF formulas (p. 3584) |
| `MIROC-ES2L` CMIP6 | `lgm` (100 yr), `piControl` (500 yr), `abrupt-4xCO2` (150 yr) | Pangeo GCS Zarr (`r1i1p1f2`, `v20191002`) | Monthly 2D climatologies & global-mean time series staged offline in `data/` |

*\*Secondary citations NOT opened directly (quoted strictly as reported inside consulted primary papers): WCRP20 (Sherwood et al., 2020) prior values (`-3.2` ice sheets, `-1.1` veg, `-1.0` dust, `-0.28` N₂O, `-0.57` CH₄; $\Delta F' \sim \mathcal{N}(-6.15, 2.0)$, $\Delta F_{2\times}\sim\mathcal{N}(4.0,0.3)$) and Tierney et al. (2020; `Tierney20`) LGM cooling ($\Delta T = -6.1 \pm 0.2\text{ K}$) are quoted via Cooper et al. (2024); Shakun (2017)'s 12-model $\omega = 0.46 \pm 0.14$ is quoted via Stap et al. (2019); Albani et al. (2018)'s `-3 to 0.1 W m^-2` dust ARI range is quoted via Ohgaito et al. (2018). Unopened papers (`Sagoo & Storelvmo 2017`, `Kok et al. 2023/2026`, `10.1029/2026gl123328`, `Hopcroft et al. 2015` [redirect mismatch]) are not cited for quantitative values.*

---

## 3. Compiled Primary-Source ERF and Efficacy Table

| Agent / Experiment | Source (opened) | Definition | Value ($\text{W m}^{-2}$) | Efficacy $\varepsilon$ vs. CO₂ |
|---|---|---|---|---|
| CO₂ (190 vs. 277.15 ppm) | Meinshausen 2020 Table 3 | SARF (×1.05 ERF) | $-1.970$ ($-2.069$) | $1.0$ (ref.) |
| CH₄ (375 vs. 731.41 ppb) | Meinshausen 2020 Table 3 | SARF | $-0.320$ | — |
| N₂O (200 vs. 273.87 ppb) | Meinshausen 2020 Table 3 | SARF | $-0.279$ | — |
| **GHG sum (CO₂+CH₄+N₂O)** | Meinshausen 2020 Table 3 | SARF (CO₂×1.05) | **$-2.569$ ($-2.668$)** | — |
| GHG (21 ka) | Zhu & Poulsen 2021 T1 (CESM1.2) | ERF$_{\mathrm{fsst}}$ / ERF$_\alpha$ | $-2.6\pm 0.2$ / $-2.8\pm 0.3$ | $0.9\pm 0.1$ |
| Land ice + elev + SL (`LIS`) | Zhu & Poulsen 2021 T1 (CESM1.2) | ERF$_{\mathrm{fsst}}$ / ERF$_\alpha$ | $-1.9\pm 0.2$ / $-3.2\pm 0.2$ | $1.1\pm 0.1$ |
| LGM combined (`GHG+LIS`) | Zhu & Poulsen 2021 T1 (CESM1.2) | ERF$_{\mathrm{fsst}}$ / ERF$_\alpha$ | $-4.4\pm 0.3$ / $-6.1\pm 0.3$ | $0.9\pm 0.1$ |
| `2×CO₂` ref. | Zhu & Poulsen 2021 T1 (CESM1.2) | ERF$_{\mathrm{fsst}}$ / ERF$_\alpha$ / kernel | $+3.7\pm 0.3$ / $+3.9\pm 0.3$ / $4.0$ | $1.0$ |
| Land ice (`R_LI`, 20–22 ka) | Stap et al. 2019 | Albedo RF | $-3.88$ ($\Delta R_{\mathrm{CO_2}}=-2.04$) | $0.45^{+0.34}_{-0.20}$ |
| Mineral dust (`LGM.a−PI.a`) | Ohgaito et al. 2018 T3 (MIROC-ESM) | Fixed-SST TOA ARI+ACI | $-0.29$ ($+0.07 - 0.36$) | — |
| Mineral dust (`LGMglac.a−PI.a`) | Ohgaito et al. 2018 T3 (MIROC-ESM) | Fixed-SST TOA ARI+ACI | $-0.27$ ($+0.12 - 0.39$) | — |
| Mineral dust (SPRINTARS) | Takemura et al. 2009 (abstract) | DRF + indirect INP | $-0.9$ ($\approx 0 - 0.9$) | — |
| Dust / Veg / LIS priors | Cooper et al. 2024 (citing WCRP20) | Prior central values | $-1.0$ / $-1.1$ / $-3.2$ | $\varepsilon_{\mathrm{LGM}} = 1.7$ [$1.5, 2.0$] |

*Note on surface vs. TOA dust forcing:* Ohgaito et al. (2018, Table 3) report **much stronger surface** cooling from dust (`LGM.a−PI.a`: ARI $-0.21$, ACI $-0.28$, net $-0.49$; `LGMglac.a−PI.a`: ARI $-0.30$, ACI $-0.42$, net $-0.72\text{ W m}^{-2}$) than TOA (`-0.29`, `-0.27`) because atmospheric LW absorption warms aloft, offsetting SW cooling. Moreover, $>80\%$ of NH warming in `LGMglac.a − LGM.a` comes from dust-induced **snow ageing** (albedo darkening), underscoring why dust efficacy is highly parameterization-dependent.

---

## 4. Original Analysis I: `MIROC-ES2L` Kernel-Free Radiative Decomposition

### 4.1 Method (Exact Isotropic Single-Layer SW Inversion + 6-Permutation Shapley)
On each illuminated monthly grid cell ($S = \mathrm{rsdt} > 1\text{ W m}^{-2}$, $D = \mathrm{rsds} > 10^{-3}\text{ W m}^{-2}$), with planetary albedo $A = \mathrm{rsut}/S$, surface transmissivity $Q = D/S$, and surface albedo $\alpha = \mathrm{rsus}/D$, the exact isotropic single-layer scattering model satisfies $A = r + \alpha t^2/(1 - \alpha r)$ and $Q = t/(1 - \alpha r)$, inverting analytically to:
$$r = \frac{A - \alpha Q^2}{1 - \alpha^2 Q^2}, \qquad t = Q(1 - \alpha r).$$
We partition $\Delta\mathrm{SW}_{\mathrm{net}} = (S_2 - S_1) - (R_2 - R_1)$ exactly via 6-permutation Shapley averaging over $(\alpha, r, t)$ evaluated at $S_m = \tfrac{1}{2}(S_1+S_2)$, plus the residual orbital term $(S_2 - S_1)\bigl[1 - \tfrac{1}{2}(A_1+A_2)\bigr]$. Note that $r$ and $t$ combine **clear-sky and cloud** effective scattering/absorption (not separated into cloud-only vs. aerosol-only). Calendar-day weights (`31,28,31,.../365`) and `areacella` weights are applied identically.

- **Exactness check:** Inversion residual $\overline{|R_{\mathrm{rec}} - R|} \approx 6.1 \times 10^{-15}$ (`piControl`) and $6.3 \times 10^{-15}\text{ W m}^{-2}$ (`lgm`); 4-term Shapley closure error $= 4.45 \times 10^{-16}\text{ W m}^{-2}$ (`lgm_last50 − pi_last200`) and $-1.52 \times 10^{-16}$ (`abrupt-4xCO2`).
- **Clear-sky validation (`piControl`, `rsdscs`/`rsuscs`):** Inversion error $= 3.20 \times 10^{-15}\text{ W m}^{-2}$; insolation-weighted global surface albedo is $0.1140$ (all-sky) vs. $0.1122$ (clear-sky), with area-weighted mean $|\alpha_{\mathrm{all}} - \alpha_{\mathrm{cs}}| = 0.0078$, confirming negligible clear/all-sky bias in the surface albedo proxy.

### 4.2 Global-Mean Decomposition, Window Stability, and `abrupt-4xCO2` Contrast

![MIROC-ES2L coupled dSW_alb map and zonal-mean Shapley SW/LW decomposition](fig1_miroc_aprp_decomp.png)

| Window pair | $\Delta T_{\mathrm{tas}}$ (K) | $\Delta N_{\mathrm{TOA}}$ | $\Delta\mathrm{SW}_{\mathrm{net}}$ | $\Delta\mathrm{SW}_{\mathrm{alb}}$ | $\Delta\mathrm{SW}_{r,\mathrm{scat}}$ | $\Delta\mathrm{SW}_{t,\mathrm{trans}}$ | $\Delta\mathrm{SW}_{\mathrm{orb}}$ | $\Delta\mathrm{LW}_{\mathrm{cs}}$ | $\Delta\mathrm{LW}_{\mathrm{CRE}}$ | $\Delta\mathrm{SW}_{\mathrm{CRE}}$ | $\Delta\mathrm{CLT}$ (%) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `lgm_all` / `pi_last200` | $-4.038$ | $+0.494$ | $-4.735$ | $-2.641$ | $-1.392$ | $-0.730$ | $+0.028$ | $+4.934$ | $+0.295$ | $+2.425$ | $-1.88$ |
| **`lgm_last50` / `pi_last200`** | **$-4.038$** | **$+0.514$** | **$-4.722$** | **$-2.629$** | **$-1.389$** | **$-0.732$** | **$+0.028$** | **$+4.938$** | **$+0.298$** | **$+2.397$** | **$-1.88$** |
| `lgm_last30` / `pi_last200` | $-4.045$ | $+0.498$ | $-4.756$ | $-2.639$ | $-1.413$ | $-0.733$ | $+0.028$ | $+4.955$ | $+0.299$ | $+2.384$ | $-1.86$ |
| `lgm_last50` / `pi_last100` | $-4.017$ | $+0.513$ | $-4.692$ | $-2.617$ | $-1.376$ | $-0.727$ | $+0.028$ | $+4.899$ | $+0.306$ | $+2.380$ | $-1.87$ |
| `lgm_last50` / `pi_first100` | $-4.058$ | $+0.511$ | $-4.765$ | $-2.644$ | $-1.436$ | $-0.714$ | $+0.028$ | $+4.976$ | $+0.301$ | $+2.386$ | $-1.86$ |

All radiative terms converge within a half-range of $\pm 0.04\text{ W m}^{-2}$ (full spread $\le 0.08\text{ W m}^{-2}$; $\pm 0.014\text{ W m}^{-2}$ half-range for $\Delta\mathrm{SW}_{\mathrm{alb}}$) across LGM and PI baseline windows (Fig. 3b). Per Kelvin of cooling, the coupled `lgm` surface-albedo response is $+0.651\text{ W m}^{-2}\text{ K}^{-1}$ — **2.9× larger** than `abrupt-4xCO2` last-30-yr ($\Delta T = +4.107\text{ K}$: $\Delta\mathrm{SW}_{\mathrm{alb}}/\Delta T = +0.224$, $\Delta\mathrm{SW}_r/\Delta T = +0.450$, $\Delta\mathrm{SW}_t/\Delta T = +0.108$, $\Delta\mathrm{SW}_{\mathrm{CRE}}/\Delta T = +0.200$, $\Delta\mathrm{LW}_{\mathrm{CRE}}/\Delta T = -0.526\text{ W m}^{-2}\text{ K}^{-1}$) because `lgm` includes prescribed continental ice sheets on top of snow/sea-ice feedback! Conversely, `lgm` $\Delta\mathrm{LW}_{\mathrm{CRE}}/\Delta T = -0.074\text{ W m}^{-2}\text{ K}^{-1}$ is markedly smaller in magnitude than `4×CO₂` ($-0.526$), while $\Delta\mathrm{SW}_{\mathrm{CRE}}/\Delta T = -0.594\text{ W m}^{-2}\text{ K}^{-1}$ flips sign relative to `4×CO₂` ($+0.200$) due to strong cloud masking over bright ice sheets and reduced cloud cover ($\Delta\mathrm{CLT} = -1.88\%$).

### 4.3 Regional Partition of Coupled $\Delta\mathrm{SW}_{\mathrm{alb}}$ (with Box-Width Sensitivity)
Because `MIROC-ES2L lgm` does not archive an LGM land-sea mask (`sftlf`) or sea-ice fraction (`siconc`), boxes use the **PI land mask (`sftlf >= 50%`)**. Box-width sensitivity shifts the borders of the **five land-ice boxes only** by $-3^\circ$ (`narrow`), $0^\circ$ (`standard`), and $+3^\circ$ (`wide`) — hence shelf and ocean boxes stay unchanged.

| Region (PI mask) | Area (%) | $\overline{\Delta\alpha}_{\mathrm{SW}}$ | `narrow` ($\text{W m}^{-2}$) | **`standard`** | `wide` | Interpretation |
|---|---:|---:|---:|---:|---:|---|
| Laurentide / Cordillera | 2.87 | $+0.356$ | $-0.907$ | **$-0.963$** | $-0.999$ | Dominant NH ice sheet + snow masking |
| Fennoscandian | 0.96 | $+0.269$ | $-0.148$ | **$-0.179$** | $-0.210$ | Secondary NH ice sheet |
| Greenland | 0.43 | $+0.110$ | $-0.032$ | **$-0.031$** | $-0.028$ | Already glaciated at PI |
| Antarctica (land) | 2.67 | $+0.040$ | $-0.080$ | **$-0.080$** | $-0.080$ | Minor margin/albedo shift |
| Patagonia | 0.21 | $+0.064$ | $-0.001$ | **$-0.009$** | $-0.010$ | Small SH ice cap |
| **Total land-ice boxes** | **7.13** | **$+0.203$** | **$-1.167$** | **$-1.261$** | **$-1.327$** | Coupled (NOT fixed-SST ERF!) |
| Non-ice land | 23.07 | $+0.027$ | $-0.637$ | **$-0.544$** | $-0.478$ | Snow cover + veg/soil + box spillover |
| Barents–Kara (PI ocean) | 0.42 | $+0.195$ | $-0.041$ | **$-0.041$** | $-0.041$ | Exposed shelf + sea ice mixed |
| Beringia (PI ocean) | 0.41 | $-0.013$ | $+0.005$ | **$+0.005$** | $+0.005$ | Exposed shelf vs. PI sea ice |
| Sunda–Sahul (PI ocean) | 3.02 | $+0.011$ | $-0.044$ | **$-0.044$** | $-0.044$ | Tropical exposed shelf (no sea ice!) |
| Polar ocean / sea ice | 17.70 | $+0.062$ | $-0.664$ | **$-0.664$** | $-0.664$ | Sea-ice expansion feedback |
| Trop./subtrop. ocean | 48.24 | $+0.001$ | $-0.080$ | **$-0.080$** | $-0.080$ | Mostly sea-ice fringe/cloud mask |
| **Global sum** | **100.00** | — | **$-2.629$** | **$-2.629$** | **$-2.629$** | Exact partition |

Note how `Sunda–Sahul` (tropical, zero sea ice) yields $-0.044\text{ W m}^{-2}$ (local $\overline{\Delta\alpha}=+0.011$), illustrating the modest direct albedo effect of low-latitude exposed shelves compared to ice sheets; by contrast, `Barents–Kara` mixes shelf exposure with glacial sea ice.

### 4.4 `MIROC-ES2L` Energy-Budget Offset, `tas` Discrepancy, and Implied Efficacy

![MIROC-ES2L energy balance offset, window stability, and Monte Carlo convergence](fig3_energy_and_convergence.png)

- **Energy-budget closure (`hfss`, `hfls` fetched separately as equal-month annual means; radiative CSVs use Gregorian calendar weights `365.2425 d/yr`):**
  - `piControl` last 200 yr: $N_{\mathrm{TOA}} = +0.896$, $N_{\mathrm{SFC}} = +1.253$, $\mathrm{ATM\_RES} = -0.357\text{ W m}^{-2}$ (full 500-yr annual $\sigma_N = 0.320$, drift $-0.001\text{ W m}^{-2}\text{ century}^{-1}$).
  - `lgm` last 50 yr: $N_{\mathrm{TOA}} = +1.412$, $N_{\mathrm{SFC}} = +2.047$, $\mathrm{ATM\_RES} = -0.634\text{ W m}^{-2}$ (full 100-yr annual $\sigma_N = 0.259$, drift $+0.048\text{ W m}^{-2}\text{ century}^{-1}$).
  - Difference (`lgm50 − pi200`): $\Delta N_{\mathrm{TOA}} = +0.517$ (vs. $+0.514$ using 365-day weights on climatologies), $\Delta N_{\mathrm{SFC}} = +0.794$, $\Delta\mathrm{ATM\_RES} = -0.277\text{ W m}^{-2}$. (Note: `lgm100 − pi200` gives $+0.496, +0.777, -0.281$.)
  - Because `lgm` is nearly drift-free after 8,960 yr of spin-up and $\mathrm{ATM\_RES}$ shifts by $-0.28\text{ W m}^{-2}$, the $+0.51\text{ W m}^{-2}$ $\Delta N_{\mathrm{TOA}}$ offset **cannot** be treated purely as ocean heat uptake — it reflects a state-dependent model energy-conservation residual (e.g., snow/ice/hydrology enthalpy or parameterized friction/runoff terms).
- **Implied `MIROC-ES2L` LGM efficacy relative to `abrupt-4xCO2` Gregory-150 ($\lambda_{4\times} = -1.550\text{ W m}^{-2}\text{ K}^{-1}$, `ECS = 2.663 K`, `ERF_2x = 4.127`; Gregory 21–150 gives $\lambda = -2.026$, $T_{\mathrm{eq}} = 5.01\text{ K}$):**

| Assumed $F_{\mathrm{LGM}}$ ($\text{W m}^{-2}$) | $\lambda_{\mathrm{LGM}}$ ($\Delta N$-adj.) | $\varepsilon_{\mathrm{LGM}}$ ($\Delta N$-adj.) | $\lambda_{\mathrm{LGM}}$ ($\Delta N=0$) | $\varepsilon_{\mathrm{LGM}}$ ($\Delta N=0$) |
|---|---:|---:|---:|---:|
| Zhu21 ERF$_\alpha$ ($-6.10$) | $-1.638$ | $0.946$ | $-1.510$ | $1.026$ |
| `noVegDust` ($-5.80$) | $-1.564$ | $0.991$ | $-1.436$ | $1.079$ |
| Cooper24 mean ($-8.25$) | $-2.170$ | $0.714$ | $-2.043$ | $0.759$ |
| Sherwood20 ($-8.43$) | $-2.215$ | $0.700$ | $-2.087$ | $0.743$ |
| GHG only ($-2.80$) | $-0.821$ | $1.889$ | $-0.693$ | $2.236$ |

- **Surface temperature check & Ohgaito et al. (2021) discrepancy:** Our `piControl` last-200-yr `tas` is $14.993^\circ\text{C}$ (matching Ohgaito et al., 2021's $14.99^\circ\text{C}$), and `lgm` all-100-yr `tas` is $10.955^\circ\text{C}$: $\Delta T_{\mathrm{tas}} = -4.038\text{ K}$ (`areacella`), $-4.039\text{ K}$ (`cos(lat)`), $-5.414\text{ K}$ (unweighted — confirms no weighting error), $\Delta T_{\mathrm{ts}} = -4.027\text{ K}$ (land $-6.352$, ocean $-3.037$, tropics $|\text{lat}|\le 30^\circ$ $-2.161\text{ K}$). Ohgaito et al. (2021, Sec. 4.2) quote $-4.4^\circ\text{C}$ (e.g., central Greenland $-11.1^\circ\text{C}$, East Antarctica $-6.0^\circ\text{C}$ vs. our archived single-cell checks in `dT_breakdown`: $-9.12^\circ\text{C}$ nearest to $72.5^\circ\text{N}, 38.5^\circ\text{W}$ [grid $71.2^\circ\text{N}, 320.6^\circ\text{E}$] and $-4.58^\circ\text{C}$ nearest to $75.0^\circ\text{S}, 100.0^\circ\text{E}$ [grid $73.9^\circ\text{S}, 101.25^\circ\text{E}$]). Thus the public Pangeo/CMIP6 `v20191002` 100-yr segment (`hours since 3200-01-16`) is $0.36\text{ K}$ warmer than the value quoted in Ohgaito et al. (2021); **using $-4.4\text{ K}$ would increase `MIROC-ES2L` $\varepsilon_{\mathrm{LGM}}$ by ~9%** (e.g., $1.026 \to 1.12$ at $F=-6.1$, $\Delta N=0$).

---

## 5. Original Analysis II: Efficacy Reconciliation & Seven-Scenario Monte Carlo Synthesis

![Stap-Zhu-Cooper reconciliation, LGM forcing budgets, and implied ECS](fig2_efficacy_and_scenarios.png)

### 5.1 Step-by-Step Reconciliation of `0.45` vs. `1.1` vs. `1.7`
1. **Stap et al. (2019) exact equation:** $\varepsilon_{\mathrm{LI}} = \frac{0.46}{1-0.46}\frac{-2.04}{-3.88} = 0.448$ (reported $0.45^{+0.34}_{-0.20}$).
2. **Forcing denominator effect (largest single factor):** Replacing $\Delta R_{\mathrm{LI}}=-3.88$ with Zhu & Poulsen's $\mathrm{ERF}_\alpha=-3.2$ raises $\varepsilon$ to $0.543$ ($\times 1.21$); replacing it with $\mathrm{ERF}_{\mathrm{fsst}}=-1.9$ raises $\varepsilon$ to $0.915$ ($\times 2.04$).
3. **GHG numerator & cooling-share effect:** Replacing $\Delta R_{\mathrm{CO_2}}=-2.04$ with $\mathrm{ERF}_{\mathrm{GHG}}=-2.8$ (keeping $\omega=0.46$, $\mathrm{ERF}_\alpha=-3.2$) raises $\varepsilon$ to $0.745$; substituting CESM1.2's slab-ocean ice-sheet cooling share $\omega_{\mathrm{SOM}}=3.2/5.3=0.604$ and $\varepsilon_{\mathrm{GHG}}=0.9$ gives $1.200$ (direct Table 1 ratio $(-3.2/-3.2)/(3.6/3.9) = 1.083 \approx 1.1\pm 0.1$).
4. **Pattern-effect / all-agent framing (Cooper et al., 2024):** Defining total LGM efficacy via $\varepsilon_{\mathrm{LGM}}=\lambda_{2\times}/(\lambda_{2\times}-\Delta\lambda)$ with $\Delta\lambda\sim\mathcal{N}(-0.37, 0.23)\text{ W m}^{-2}\text{ K}^{-1}$ gives:
   - $\mathrm{ECS}=2.5\text{ K}$ ($\lambda_{2\times}=-1.600$): med $1.302$ [68%: $1.097, 1.599$; 95%: $0.951, 2.055$]
   - $\mathrm{ECS}=3.0\text{ K}$ ($\lambda_{2\times}=-1.333$): med $1.385$ [68%: $1.119, 1.817$; 95%: $0.941, 2.602$]
   - $\mathrm{ECS}=3.5\text{ K}$ ($\lambda_{2\times}=-1.143$): med $1.479$ [68%: $1.141, 2.097$; 95%: $0.932, 3.482$]
   - $\mathrm{ECS}=4.0\text{ K}$ ($\lambda_{2\times}=-1.000$): med $1.582$ [68%: $1.162, 2.446$; 95%: $0.922, 4.652$] ($1.06\%$ draws with $\lambda_{\mathrm{LGM}}\ge -0.1$ excluded).
   Cooper et al. (2024)'s higher reported median ($1.7$ [$1.5, 2.0$]) arises from dividing by small individual-AGCM $\lambda_{\mathrm{LGM}}$ values (they explicitly note CAM6 becomes an outlier in the mean $2.1$).

### 5.2 Seven-Scenario Forcing Budget & Implied Efficacy ($N = 200{,}000$, `seed=42`)
Across all scenarios, `F_2x ~ N(4.0, 0.3)` and `d_lam ~ N(-0.37, 0.23)` (Cooper et al., 2024), with no historical-to-equilibrium feedback factor applied ($\zeta = 0$; this explains why `S1` gives `ECS_pat = 2.27 K` vs. Cooper et al.'s `2.4 K`). Scenarios `S2`–`S5` use exact Meinshausen et al. (2020) GHG forcing (`CO2_ERF = -2.069 ± 0.15`, `CH4+N2O = -0.599 ± 0.15`). Note: `p(lam_2x_pat >= -0.1) <= 2e-5` ($0.002\%$) across all 7 scenarios (`0.0` in `S1`/`S2`/`S2b`/`S4`/`S6`, `2e-5` in `S3`, `5e-6` in `S5`).

| Scenario | $F_{\mathrm{non\text{-}CO_2}}$ med [95%] | $F_{\mathrm{tot}}$ med [95%] | Non-CO₂ share (%) | $\mathrm{ECS}_{\varepsilon=1}$ med [95%] | $\mathrm{ECS}_{\mathrm{pat}}$ med [95%] | Implied $\varepsilon_{\mathrm{nonGHG}}$ @ 3 K | Implied $\varepsilon_{\mathrm{LIS}}$ @ 3 K |
|---|---:|---:|---:|---:|---:|---:|---:|
| `S1` Cooper24/WCRP20 | $-6.14$ [$-8.75, -3.54$] | $-8.24$ [$-10.86, -5.62$] | $74.5$ [$62.4, 81.1$] | $2.90$ [$1.76, 4.76$] | $2.27$ [$1.44, 3.89$] | $1.01$ [$0.46, 2.19$] | $1.02$ [$-0.06, 2.54$] |
| `S2` Zhu ERF$_\alpha$ + Ohg. dust | $-5.18$ [$-6.65, -3.70$] | $-7.25$ [$-8.75, -5.74$] | $71.5$ [$63.6, 77.1$] | $3.30$ [$2.09, 4.90$] | $2.51$ [$1.64, 4.12$] | $1.22$ [$0.62, 2.10$] | $1.32$ [$0.39, 2.30$] |
| `S2b` Zhu ERF$_\alpha$, no dust | $-4.90$ [$-5.99, -3.80$] | $-6.97$ [$-8.10, -5.83$] | $70.3$ [$64.1, 75.3$] | $3.43$ [$2.20, 4.95$] | $2.58$ [$1.70, 4.22$] | $1.30$ [$0.67, 2.11$] | $1.41$ [$0.53, 2.33$] |
| `S3` Zhu ERF$_{\mathrm{fsst}}$ + Ohg. dust | $-3.88$ [$-5.34, -2.41$] | $-5.95$ [$-7.44, -4.45$] | $65.2$ [$53.4, 72.8$] | $4.02$ [$2.49, 6.19$] | $2.90$ [$1.87, 5.11$] | $1.71$ [$0.82, 3.41$] | $2.22$ [$0.64, 3.99$] |
| `S4` Takemura dust + veg | $-5.80$ [$-8.06, -3.54$] | $-7.87$ [$-10.15, -5.58$] | $73.7$ [$62.7, 80.1$] | $3.04$ [$1.87, 4.84$] | $2.36$ [$1.51, 3.98$] | $1.08$ [$0.52, 2.12$] | $1.13$ [$0.09, 2.39$] |
| `S5` GHG + LIS only | $-3.80$ [$-4.29, -3.31$] | $-5.87$ [$-6.44, -5.30$] | $64.7$ [$60.3, 69.0$] | $4.07$ [$2.65, 5.70$] | $2.93$ [$1.93, 4.94$] | $1.75$ [$0.92, 2.63$] | $1.75$ [$0.92, 2.63$] |
| `S6` Tierney20 $\Delta T$ + S1 $F$ | $-6.15$ [$-8.76, -3.55$] | $-8.25$ [$-10.88, -5.64$] | $74.5$ [$62.5, 81.2$] | $2.96$ [$2.13, 4.44$] | $2.32$ [$1.63, 3.70$] | $1.03$ [$0.68, 2.02$] | $1.05$ [$0.33, 2.25$] |

*(Context: Shi et al. 2023 find in coupled AWI-ESM that $\Delta T_{\mathrm{LGM}}=-4\text{ K}$ partitions into GHG $-2.05$, ice sheets $-1.34$, orbital $-0.03$, GHG+ice $-3.32$, and land–sea mask residual $-0.68\text{ K}$ — highlighting non-additivity and exposed-shelf/ocean-circulation contributions absent from fixed-SST ice-sheet experiments!)*

### 5.3 Implied Dust Efficacy Sensitivity ($\varepsilon_{\mathrm{GHG}}=0.9$, $\varepsilon_{\mathrm{LIS}}=1.1$, $F_{\mathrm{LIS}}=-3.20$, $F_{\mathrm{GHG}}=-2.668$, $F_{2\times}=4.0$)

![Required dust effective forcing error-budget separation and variance shares](fig4_dust_uncertainty_budget.png)

Propagating independent Gaussian uncertainties for GHG ($\sigma_{\mathrm{CO_2}}=\sigma_{\mathrm{CH_4+N_2O}}=0.15\implies \sigma_{\mathrm{GHG}}=0.212\text{ W m}^{-2}$), land ice ($\sigma_{\mathrm{LIS}}=0.20$ in `S2`/Zhu21 vs. $0.70\text{ W m}^{-2}$ in `S1`/WCRP20), and vegetation ($\sigma_{\mathrm{veg}}=0.50\text{ W m}^{-2}$, or $0$ when $F_{\mathrm{veg}}=0$) contributes a forcing-only $1\sigma$ spread of $\pm 0.58\text{ W m}^{-2}$ (`S2`) or $\pm 0.94\text{ W m}^{-2}$ (`S1`) when vegetation is included ($\pm 0.29$ or $\pm 0.79\text{ W m}^{-2}$ when omitted). Below we report the combined ($\Delta T$ + forcing) $1\sigma$ uncertainty alongside the $\Delta T$-only component and the resulting distance ($z$-score) from Ohgaito et al.'s (2018) $F_{\mathrm{dust}}=-0.28\text{ W m}^{-2}$ at $\varepsilon_{\mathrm{dust}}=1$ (Fig. 4):

| Target $(\mathrm{ECS}, \Delta T_{\mathrm{LGM}}, F_{\mathrm{veg}})$ | Mean req. $\varepsilon_{\mathrm{dust}} F_{\mathrm{dust}}$ ($\text{W m}^{-2}$) | $\pm 1\sigma$ ($\Delta T$+F, `S2`) | $\pm 1\sigma$ ($\Delta T$+F, `S1`) | $\pm 1\sigma$ ($\Delta T$-only) | $\lvert z\rvert$ vs. $-0.28$ (`S2` / `S1`) | Central $\varepsilon_{\mathrm{dust}}$ @ $-0.28$ / $-0.90$ / $-1.00$ |
|---|---:|---:|---:|---:|---:|---:|
| ($3.0\text{ K}$, $-6.0\pm 1.0\text{ K}$, $-1.10\pm 0.50$) | $-0.979$ | $\pm 1.453$ | $\pm 1.630$ | $\pm 1.333$ | $0.48\sigma$ / $0.43\sigma$ | $+3.50$ / $+1.09$ / $+0.98$ |
| ($3.0\text{ K}$, $-6.0\pm 1.0\text{ K}$, $0.00$) | $-2.079$ | $\pm 1.365$ | $\pm 1.551$ | $\pm 1.333$ | $1.32\sigma$ / $1.16\sigma$ | $+7.42$ / $+2.31$ / $+2.08$ |
| ($2.8\text{ K}$, $-6.1\pm 0.2\text{ K}$, $-1.10\pm 0.50$) | $-1.693$ | $\pm 0.645$ | $\pm 0.980$ | $\pm 0.286$ | $2.19\sigma$ / $1.44\sigma$ | $+6.05$ / $+1.88$ / $+1.69$ |
| ($3.0\text{ K}$, $-4.5\pm 0.9\text{ K}$, $-1.10\pm 0.50$) | $+1.021$ | $\pm 1.332$ | $\pm 1.523$ | $\pm 1.200$ | $0.98\sigma$ / $0.85\sigma$ | $-3.65$ / $-1.13$ / $-1.02$ |

*Note on variance budget and additional parameter uncertainties:* Under independent Gaussian spreads, temperature uncertainty accounts for $84.2\%$ (`S2`) / $66.9\%$ (`S1`) of the variance at $\mathrm{ECS}=3.0\text{ K}, \Delta T=-6.0\pm 1.0\text{ K}$, so adding forcing spreads changes $1\sigma$ modestly ($\pm 1.33\to\pm 1.45\text{–}1.63\text{ W m}^{-2}$, one-sided $p=31.5\%\text{–}33.4\%$ above $-0.28\text{ W m}^{-2}$). By contrast, in the `ECS = 2.8 K, ΔT = -6.1 ± 0.2 K` row, forcing uncertainties dominate — contributing **$80.4\%$ of total variance under `S2`** (`F_veg` $60.0\%$, `F_LIS` $11.6\%$, `F_GHG` $8.8\%$; $\Delta T$ only $19.6\%$) and **$91.5\%$ under `S1`** (`F_LIS` $61.7\%$, `F_veg` $26.0\%$, `F_GHG` $3.8\%$; $\Delta T$ only $8.5\%$) — so Ohgaito et al.'s $-0.28\text{ W m}^{-2}$ at $\varepsilon_{\mathrm{dust}}=1$ sits **$2.19\sigma$ (`S2`, one-sided $p=1.43\%$) to $1.44\sigma$ (`S1`, $p=7.47\%$)** away rather than being strongly excluded. Propagating $F_{2\times} = 4.0\pm 0.3\text{ W m}^{-2}$ and Zhu & Poulsen's efficacy uncertainties ($\varepsilon_{\mathrm{GHG}}=0.9\pm 0.1$, $\varepsilon_{\mathrm{LIS}}=1.1\pm 0.1$) widens the `ECS = 2.8 K` spread further to $\pm 1.009\text{ W m}^{-2}$ (`S2`, $1.40\sigma$) and $\pm 1.252\text{ W m}^{-2}$ (`S1`, $1.13\sigma$), and the `ECS = 3.0 K, ΔT = -6.0 K` spread to $\pm 1.630\text{ W m}^{-2}$ (`S2`, $0.43\sigma$) and $\pm 1.791\text{ W m}^{-2}$ (`S1`, $0.39\sigma$). Using WCRP20's stronger $F_{\mathrm{GHG}} = -2.95 \pm 0.21\text{ W m}^{-2}$ (as in `S1`/`S6`) shifts the required dust residual upward by $+0.25\text{ W m}^{-2}$ at fixed $\Delta T$, giving $-0.73 \pm 1.63\text{ W m}^{-2}$ in `S1` ($\Delta T=-6.0\pm 1.0\text{ K}$) and $-0.86 \pm 0.98\text{ W m}^{-2}$ in `S6` (which uses Tierney20's $\Delta T=-6.1\pm 0.2\text{ K}$) at $\mathrm{ECS}=3.0\text{ K}$. All values (including variance shares and one-sided tail probabilities) are saved in `results/pc001251_results.json`.

*Convergence:* For `S1`, `ECS_pat` median stabilizes to $2.273, 2.268, 2.274, 2.271\text{ K}$ (95% CI $[1.44\text{–}1.45, 3.86\text{–}3.89]$) across $N = 50\text{k}, 100\text{k}, 200\text{k}, 400\text{k}$, and across four RNG seeds (`42, 123, 777, 2026`): `2.274, 2.270, 2.274, 2.273 K` ($\varepsilon_{\mathrm{LIS}}$: `1.017, 1.013, 1.012, 1.014`).

---

## 6. Verification, Limitations, and Weakest Step

- **Verification performed:**
  1. Single-layer SW inversion checked to machine precision (`6.1e-15`/`6.3e-15 W m^-2` all-sky; `3.2e-15 W m^-2` clear-sky `piControl`), 6-permutation Shapley closure `4.45e-16 W m^-2` (`lgm`) and `-1.52e-16` (`4xCO2`).
  2. Window stability across 5 `(LGM, PI)` window pairs (half-range $\le 0.04\text{ W m}^{-2}$, full spread $\le 0.08\text{ W m}^{-2}$, $\pm 0.014\text{ W m}^{-2}$ for $\Delta\mathrm{SW}_{\mathrm{alb}}$) and regional box-width sensitivity (`narrow`/`standard`/`wide`: `-1.167` to `-1.327 W m^-2`).
  3. Independent TOA-vs-surface energy-budget check using `hfss` and `hfls`, uncovering the `-0.277 W m^-2` atmospheric residual shift and preventing over-interpretation of $\Delta N_{\mathrm{TOA}} = +0.514\text{ W m}^{-2}$.
  4. Monte Carlo convergence over $N=50\text{k}\text{–}400\text{k}$ and 4 RNG seeds ($\le 0.007\text{ K}$, exact $0.0064\text{ K}$).
  5. Exact offline reproducibility of JSON outputs and all four PNG figures.
- **Weakest step / What remains open:** No new fixed-SST 3D AGCM single-factor simulations (ice-only, sea-level/shelf-only, vegetation-only, and dust-with-snow-ageing-only across multiple models) were run; consequently, **true multi-model fixed-SST ERFs** (especially for LGM dust ARI+ACI+INP+snow-ageing and vegetation) remain uncomputed from first principles, and our `MIROC-ES2L` $\Delta\mathrm{SW}_{\mathrm{alb}}$ (`-1.261 W m^-2` over PI-mask land-ice boxes) measures a **coupled response** rather than an ERF. Furthermore, the archived `MIROC-ES2L` `lgm` run lacks `sftlf_lgm`, `siconc_lgm`, `rsdscs_lgm`, and dust optical depth, and exhibits a $0.36\text{ K}$ $\Delta T$ mismatch relative to Ohgaito et al. (2021) plus a $+0.51\text{ W m}^{-2}$ $\Delta N_{\mathrm{TOA}}$ offset.

---

## 7. Exact Reproduction Command & Staged Artifacts

Run offline directly from this folder (1 CPU process, ~15 s total; uses the included `data/miroc_es2l_clims.npz` and companion files in `data/`):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u analyze_pc001251.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u make_figures.py
```
Optional upstream rebuild of all five files in `data/` from public Pangeo CMIP6 GCS (~2 min; requires only Python stdlib + `numpy` + `pandas`, using the bundled `fetch_cmip6_ts.py` helper in the same folder; streams `https://storage.googleapis.com/cmip6/pangeo-cmip6.csv` automatically unless a local `pangeo-cmip6.csv` is placed in the folder or passed as the second argument):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u fetch_miroc_es2l_aprp.py data [path/to/pangeo-cmip6.csv]
```
Staged files: `analyze_pc001251.py`, `make_figures.py`, `fetch_miroc_es2l_aprp.py`, `fetch_cmip6_ts.py` (standalone Pangeo GCS Zarr HTTP helper), `data/` (~31.7 MB: `miroc_es2l_clims.npz` [30.9 MB], `miroc_es2l_extra_checks.npz` [0.65 MB], `miroc_es2l_{lgm,pi,4x}_gm.csv`), `results/{pc001251_results.json, miroc_es2l_maps.npz}`, `fig1_miroc_aprp_decomp.png`, `fig2_efficacy_and_scenarios.png`, `fig3_energy_and_convergence.png`, `fig4_dust_uncertainty_budget.png`, `solution.md`, `result.json`, `verification_report.md`.
