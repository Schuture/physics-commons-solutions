# PC-016012 — Can Stratospheric Aerosol Injection Increase Net Antarctic Ice-Sheet Mass Loss?

**Short answer (proposed verdict: `result`, scoped to tested ESMs, scenarios, and ice-sheet response models):**
**Yes — within the tested 2-ESM, 3-scenario, 16-ice-sheet-model framework on SSP2-4.5, multi-objective four-latitude stratospheric aerosol injection (SAI) increases cumulative net grounded Antarctic ice-sheet (AIS) mass loss relative to the same SSP2-4.5 pathway without injection**, with high cross-model agreement across 2035–2169:

- **CESM2-WACCM6 `ARISE-SAI-1.5` vs `SSP2-4.5`** ($n=10$ paired members, 2035–2069; sustained post-2069 at 2060–2069 anomaly, obs-normalized SMB $= 2200\;\mathrm{Gt\,yr^{-1}}$): median $\Delta\mathrm{SLE}_{\mathrm{net}} = +3.89\;\mathrm{mm}$ at 2069 (16/16 LARMIP-2 models $>0$), $+16.10\;\mathrm{mm}$ at 2135 (15/16 $>0$, only `UA_UNN` $<0$) under two-stage Jourdain et al. (2020) `MeanAnt_med` calibration (`+3.12` / `+9.05 mm` under `PIGL_med`, `81%` / `62%` $>0$; `+3.85` / `+15.56 mm` under `hybrid`). Terminating SAI in 2070 leaves $+3.89\;\mathrm{mm}$ at 2069 and $+2.20\;\mathrm{mm}$ at 2135 (14/16 $>0$).
- **CESM2-WACCM6 `LOWER-0.5` vs `SSP2-4.5`** ($n=5$ paired members, stronger cooling target $\Delta T_{\mathrm{glob}} = -1.475\;\mathrm{K}$): $+6.63\;\mathrm{mm}$ at 2069 (16/16 $>0$) and $+26.89\;\mathrm{mm}$ at 2135 (16/16 $>0$) under `MeanAnt_med` (`+5.12` / `+18.69 mm` under `PIGL_med`).
- **UKESM1-0-LL `arise-sai-1p5` vs `ssp245`** ($n=5$ paired members, $\Delta T_{\mathrm{glob}} = -1.637\;\mathrm{K}$): $+10.90\;\mathrm{mm}$ at 2069 (16/16 $>0$) and $+47.70\;\mathrm{mm}$ at 2135 (16/16 $>0$) under `MeanAnt_med` (`+8.26` / `+35.65 mm` under `PIGL_med`). Even adding an aggressive `35%` (`100%`) surface-melt runoff offset to UKESM1's `P−E` keeps median $\Delta\mathrm{SLE}_{\mathrm{net}} = +8.46$ (`+3.94`) mm at 2069 and $+39.32$ (`+23.74`) mm at 2135.

**Sign convention used throughout:**
$$\Delta M_{\mathrm{net}}(t) \equiv M_{\mathrm{SAI}}(t) - M_{\mathrm{ref}}(t)\;[\mathrm{Gt}], \qquad \Delta\mathrm{SLE}_{\mathrm{net}}(t) \equiv -\frac{\Delta M_{\mathrm{net}}(t)}{361.8}\;[\mathrm{mm\;SLE}].$$
Thus **$\Delta\mathrm{SLE}_{\mathrm{net}} > 0$ ($\Delta M_{\mathrm{net}} < 0$) means SAI *increases* net grounded ice loss** (worse for sea level).

---

## 1. Exact Scope, Claim, and Assumptions

**Claim:** Combining unauthenticated open-access Earth System Model (ESM) outputs from two independent models (`CESM2-WACCM6` `ARISE-SAI-1.5` and `LOWER-0.5`; `UKESM1-0-LL` `arise-sai-1p5`, all paired against `SSP2-4.5` on 2035–2069), all 16 primary LARMIP-2 ice-sheet linear response functions (Levermann et al., 2020), exact two-stage ISMIP6 quadratic basal-melt calibration (Jourdain et al., 2020), an analytical two-lag sign-reversal theorem, and a conservative single-sector Robel–Schoof–Haseloff marine flowline ODE (plus a moving-grid 1D SIA+Schoof PDE):

1. **Direct ESM forcing asymmetry:** Across all three paired scenarios, four-latitude SAI cuts Antarctic net SMB at **$\approx 134\text{–}153\;\mathrm{Gt\,yr^{-1}\,K^{-1}}$ of global cooling** (`-134.31 Gt/yr` for `-0.879 K` in CESM2 `ARISE-1.5`; `-196.97 Gt/yr` for `-1.475 K` in CESM2 `LOWER-0.5`; `-224.84 Gt/yr` `P−E` for `-1.637 K` in UKESM1 `arise-sai-1p5`), while producing weak deep-shelf (`400–700 m`) thermal forcing cooling in the Amundsen Sea (`-0.004 ± 0.006 K` in CESM2 `ARISE-1.5`, `-0.026 ± 0.007 K` in CESM2 `LOWER-0.5`, `-0.100 ± 0.036 K` in UKESM1) and circumpolar Southern Ocean south of $65^\circ\mathrm{S}$ (`-0.027` to `-0.063 K`). Because surface cooling responds immediately while circumpolar subsurface cooling lags (and is muted by weakened Southern Annular Mode, `SAM = -1.13` to `-1.60 hPa`, and weaker westerlies, `U10 = -0.13` to `-0.18 m/s`), the ocean-to-air cooling ratio $\chi \equiv \Delta\mathrm{TF}_o / \Delta T_{a,\mathrm{AIS60}}$ stays at **`0.003–0.079` in the Amundsen shelf (`400–700 m`) and `0.023–0.050` circumpolar (`SO < 65°S, 400–700 m`)**.
2. **Net grounded AIS mass change on SSP2-4.5:** Under the calibrated two-stage ISMIP6 quadratic melt law, **every tested joint `ESM-member × 16-LARMIP-2` ensemble** (15 combinations, $n=80\text{–}160$ pairs each, spanning `MeanAnt_med`, `PIGL_med`, `PIGL_p95`, `hybrid`, and UKESM1 `35%`/`100%` runoff brackets) gives median $\Delta\mathrm{SLE}_{\mathrm{net}} > 0$ at both 2069 ($P[\Delta\mathrm{SLE}_{\mathrm{net}}>0]=0.80\text{–}1.00$) and 2135 ($P=0.69\text{–}1.00$).
3. **Why prior intuition diverges — sign-reversal conditions:**
   - **Analytical step-cooling law:** For step atmospheric cooling with net SMB rate loss $|\Delta S_{\mathrm{net}}|$ and lagged ocean/shelf discharge response ($\tau_o,\tau_s$), defining $\Pi \equiv (\chi\,\eta_b\,|\partial B/\partial\mathrm{TF}|)/|\partial S_{\mathrm{net}}/\partial T_a|$, SAI *never* saves ice unless **$\Pi > 1$ ($\chi > \chi_{\mathrm{crit}}$)**; even when $\Pi > 1$, cumulative net mass loss exceeds the no-SAI baseline until the crossover time $t_\times \approx \frac{\Pi}{\Pi-1}(\tau_o+\tau_s)$.
   - **LARMIP-2 threshold:** Across the 16 LARMIP-2 models, the implied 100-yr effective discharge-to-basal-melt ratio is $\eta_b = 0.111$ median (`[0.055, 0.221]` 5th–95th percentile; min `0.049` `GRIS_LSC`, max `0.255` `UA_UNN`). This yields continental uniform $\chi_{\mathrm{crit}} = 0.307$ (`MeanAnt_med`; `p83=0.176`, `p95=0.154`) and `0.093` (`PIGL_med`) — above the simulated `ARISE-1.5` deep-shelf $\chi$ values (`0.003–0.079` Amundsen, `0.023–0.050` circumpolar).
   - **Pathway, timing, and coastal surface melt:** In the idealized single-sector nonlinear Schoof ODE, `SSP2-4.5` low-melt regimes mirror the sign reversal (`χ = 0` increases loss; `χ ≥ 0.25` saves ice), whereas a **high-melt `SSP5-8.5` regime with strong grounded coastal surface-melt sensitivity** (`surf_melt_sens = 0.015 · ΔT_a²`, *without* triggering shelf hydrofracture collapse since `shelf_alive = 1.0` across all 120 runs) flips the sign so SAI saves ice **even at $\chi = 0$** — especially when deployed early ($t_0 = 2035$ vs $2070$) before grounding-line retreat accelerates.
   - **Two methodological traps explaining apparent sign flips:** (i) using *uncalibrated* raw ESM `refTF` (`3.9–4.6 °C`) in quadratic melt laws inflates cold-cavity melt sensitivity by `~5–9×` and produces spurious net savings (e.g., CESM2 raw `MeanAnt_med` `2135 = -49.56 mm`, raw `PIGL_med` `-905.77 mm` vs two-stage `+16.10` / `+9.05 mm`); (ii) applying uniform linear LARMIP-2 $\beta = 7\text{–}16\;\mathrm{m\,yr^{-1}\,K^{-1}}$ everywhere ignores low sensitivity in cold Weddell/Ross cavities and flips the 2135 sign to `-6.75` to `-46.82 mm`.

**What is NOT claimed:** Results do not cover interactive two-way coupled ice-sheet–ESM runs, eddy-resolving ice-shelf cavity dynamics, high-latitude/single-hemisphere/tropical-only direct ESM SAI outputs (beyond the parameterized Moore 2024 `G6sulfur`-like sensitivity test), post-2069 coupled ESM evolution, continental 3D hydrofracture/marine-ice-cliff instability, or basal-melt changes driven by wind-induced upwelling beyond what coarse (~1°) `CESM2-WACCM6` and `UKESM1-0-LL` resolve. No claim is generalized beyond the tested models, scenarios, and parameter ranges.

---

## 2. Literature Context and Open Data Sources

### 2.1 Literature actually opened/read vs abstract-only citations

| Source | Status | Exact facts used |
|---|---|---|
| Futerman et al. (2025), *ESD* 16:939 ([xml](https://esd.copernicus.org/articles/16/939/2025/esd-16-939-2025.xml)) | **Opened & read** | Poses the tipping-element question; labels AIS+SRM verbatim `"Worse-No) Overall: unknown (???)"`. |
| Moore et al. (2024), *Earth's Future* 12(6), e2024EF004424 ([pdf](https://lacris.ulapland.fi/ws/portalfiles/portal/40331746/Earth_s_Future_-_2024_-_Moore_-_Multi_Model_Simulation_of_Solar_Geoengineering_Indicates_Avoidable_Destabilization_of_the-1.pdf)) | **Opened & read** | 6-ESM `G6sulfur`/`G6solar` vs `SSP585`/`SSP245`: 0 occurrences of `"snowfall"`, `"accumulation"`, or `"surface mass balance"`. States verbatim that 300–600 m at 66°S *"cool by a few tenths of degree by 2090 in all ESM under G6sulfur"*. Cites Rignot & Jacobs (2002) (`0.1°C` → `1 m/yr`) and McCusker et al. (2015) (`+0.5°C` tropical SAI vs `−0.5°C` solar dimming in Amundsen 200–500 m). |
| Jourdain et al. (2020), *TC* 14:3111 ([xml](https://tc.copernicus.org/articles/14/3111/2020/tc-14-3111-2020.xml)) | **Opened & read** | Table 1 constants ($\rho_i=918$, $\rho_{sw}=1028\;\mathrm{kg\,m^{-3}}$, $L_f=3.34\times10^5\;\mathrm{J\,kg^{-1}}$, $c_{pw}=3974\;\mathrm{J\,kg^{-1}\,K^{-1}}$); Table 2 nonlocal $\gamma_0$ (`MeanAnt`: `9620/14500/21000`, `PIGL`: `88000/159000/471000 m/yr`); basal melt `1325 ± 175 Gt/yr` (Rignot); two-stage $\delta T_{\mathrm{sector}}$ calibration. |
| Levermann et al. (2020), *ESD* 11:35–76 ([xml](https://esd.copernicus.org/articles/11/35/2020/esd-11-35-2020.xml)) + [GitHub `ALevermann/larmip2020`](https://github.com/ALevermann/larmip2020) (`5899fad89dbda7e25ed53eb4ad820cb7318caa9a`) | **Opened & cloned** | 16 primary ice-sheet models (`BM02/BM04/BM08` + `BISI_LBL_1KM`, 240 `RF_*.dat` files saved locally), 5 regions (`R1=EAIS, R2=Ross, R3=Amundsen, R4=Weddell, R5=Peninsula`), exact convolution `SL[t] = sum_{tp=0}^{t-1} M[tp]*RF[t-tp]` [m SLE]. |
| Seroussi et al. (2020), *TC* 14:3033 ([xml](https://tc.copernicus.org/articles/14/3033/2020/tc-14-3033-2020.xml)) | **Opened & read** | ISMIP6-Antarctica benchmark context (`−7.8` to `30.0 cm SLE` under RCP8.5 to 2100). |
| Goddard et al. (2023) `10.1029/2023JD039434`; Sutter et al. (2023) `10.1038/s41558-023-01738-w`; Zhao et al. (2025) `10.1029/2025EF006736`; Adhikari et al. (2026) `10.1029/2024JF007855` | **Abstract/metadata only** (OpenAlex; full PDFs 403/503, not bypassed) | Qualitative positioning only — no unread PDF numbers are quoted here. |

*(Inaccessible endpoints encountered and not bypassed: Zenodo API 403, NOAA PDF 403, eScholarship PDF 403, Nature 503, ESGF LLNL 429 / DKRZ timeout.)*

### 2.2 Open climate-model datasets extracted (unauthenticated AWS S3 HTTP 200)

All raw NetCDF files were streamed/reduced locally and immediately deleted; compact JSON summaries live in [data/](file://data/) (`3.7 MB` total).

1. **NCAR `CESM2-WACCM6`** (`https://ncar-cesm2-arise.s3.us-east-2.amazonaws.com/`):
   - `ARISE-SAI-1.5` vs `CESM2-WACCM-SSP245`, **10 paired members (`001–010`)**, 2035–2069 (`SSP2-4.5` extends to 2099 for `001–005`).
   - `LOWER-0.5` vs `CESM2-WACCM-SSP245`, **5 paired members (`001–005`)**, 2035–2069 land/atm (subset: `QICE, QICE_MELT, SNOW, QRUNOFF_ICE, TREFHT, PRECSL, PRECSC, PRECL, PRECC, PSL, U10`), plus 3D ocean sampled at 8 sparse years (`2050, 2053, 2056, 2059, 2062, 2065, 2068, 2069`, 4 mo/yr). Note raw `LOWER-0.5` files start in Dec (`13` monthly records; index `0` skipped to preserve calendar alignment).
   - **POP2 `SALT` CF scaling:** Raw POP2 `SALT` is stored in `kg/kg` with CF `scale_factor = 1000.0` (`0.03473 kg/kg → 34.73 psu`). All ocean extraction scripts ([extract_cesm2_ocean.py](file://extract_cesm2_ocean.py), [extract_cesm2_lower05_ocn3d.py](file://extract_cesm2_lower05_ocn3d.py)) and downstream `_s_psu()` converters apply this factor; rounding of pre-patch `SALT` in `data/` leaves `≤0.0003 K` uncertainty in $T_f$.
   - **CLM5 land-ice SMB closure check:** `max |QICE − (QICE_FRZ − QICE_MELT)| = 1.0 × 10⁻⁴ Gt/yr` across all `ARISE-SAI-1.5` members (`closure_check` in [results_summary.json](file://results_summary.json)). Note `cam.PRECSL` integrates *all ocean + land* south of $60^\circ\mathrm{S}$ (`ref = 14,947 Gt/yr`) and is used only for atmospheric diagnostics, never for grounded SMB.
2. **Met Office `UKESM1-0-LL`** (`https://met-office-ukesm1-arise.s3.eu-west-2.amazonaws.com/`):
   - `arise-sai-1p5` vs `ssp245`, **5 paired members (`r1i1p1f2, r2i1p1f2, r3i1p1f2, r4i1p1f2, r8i1p1f2`)**, 2035–2069 (`tas, prsn, pr, evspsbl, psl, tauu, snm, sbl`), plus 3D ocean `thetao, so` (`2050, 2052, 2055, 2058, 2060, 2062, 2064, 2066, 2068, 2069`, 4 mo/yr).
   - Because `UKESM1` lacks a direct land-ice runoff/SMB variable analogous to CLM5 `QICE`, we compute land-only `P−E = pr − evspsbl` (`AIS_60_land`) and bracket avoided surface-melt runoff via `0%`, `35%`, and `100%` of `−Δsnm` (`Δsnm = −106.45 Gt/yr`).

---

## 3. Direct Paired ESM Forcing Anomalies (`SAI − SSP2-4.5`, 2050–2069)

### 3.1 Atmosphere, surface mass balance, and circulation

![ESM forcing decomposition](file://fig1_esm_forcing_decomp.png)

| Metric (`SAI − SSP2-4.5`, mean ± SE) | `CESM2 ARISE-1.5` ($n=10$) | `CESM2 LOWER-0.5` ($n=5$) | `UKESM1 arise-sai-1p5` ($n=5$) |
|---|---:|---:|---:|
| $\Delta T_{\mathrm{glob}}$ [K] | $-0.879 \pm 0.023$ | $-1.475 \pm 0.020$ | $-1.637 \pm 0.040$ |
| $\Delta T_{\mathrm{SO40}}$ [K] | $-0.845 \pm 0.029$ | $-1.362 \pm 0.016$ | $-1.039 \pm 0.063$ |
| $\Delta T_{\mathrm{AIS60}}$ (land for UKESM1) [K] | $-1.191 \pm 0.058$ | $-1.942 \pm 0.028$ | $-1.258 \pm 0.100$ |
| Polar amp. ($\Delta T_{\mathrm{AIS60}}/\Delta T_{\mathrm{glob}}$) | `1.36×` | `1.32×` | `0.77×` (buffered) |
| Net SMB (`clm.QICE` or `P−E`) [Gt/yr] | **$-134.31 \pm 11.91$** (`ref 3274.0`, `-4.10%`) | **$-196.97 \pm 17.65$** (`ref 3281.5`, `-6.00%`) | **$-224.84 \pm 21.99$** (`ref 2512.5`, `-8.93%`) |
| Snowfall (`SNOW` / `prsn`) [Gt/yr] | $-195.36 \pm 11.25$ (`ref 3610.3`, `-5.41%`) | $-287.70 \pm 18.54$ (`ref 3618.2`, `-7.95%`) | $-237.91 \pm 22.03$ (`ref 2870.8`, `-8.27%`) |
| Rainfall / `QRUNOFF_ICE` [Gt/yr] | $-50.57 \pm 1.58$ / $-80.41 \pm 3.61$ | — / $-116.73 \pm 6.35$ | `pr`: $-251.42 \pm 21.94$ (`evspsbl`: $-26.58$) |
| `QICE_MELT` / `snm` [Gt/yr] | $-21.16 \pm 1.50$ (`-32.20%`) | $-35.51 \pm 2.26$ (`-53.56%`) | `snm`: $-106.45 \pm 9.18$ (`-35.00%`) |
| `QICE_FRZ` / `QSNOMELT_ICE` [Gt/yr] | $-155.47 \pm 11.86$ / $-218.30 \pm 7.14$ | — / — | `sbl`: $-16.72 \pm 1.36$ |
| `PDD` ($\sigma=3.5$) `AIS_60` / `AP_Bell` | $-48.69 \pm 2.20$ / $-59.47 \pm 3.90$ | $-77.16 \pm 1.99$ / $-105.92 \pm 7.11$ | — |
| `SAM` [hPa] (DJF) | $-1.127 \pm 0.149$ (`-1.015 ± 0.259`) | $-1.595 \pm 0.206$ (`-1.632 ± 0.227`) | $-1.523 \pm 0.245$ |
| `ASL` mean [hPa] | $+0.512 \pm 0.198$ | $+0.468 \pm 0.305$ | — |
| `U10` 50–65°S / Amundsen shelf [m/s] | $-0.127 \pm 0.015$ / $-0.111 \pm 0.020$ | $-0.177 \pm 0.022$ / $-0.179 \pm 0.031$ | `tauu`: $-0.008$ / $-0.004$ $\mathrm{N\,m^{-2}}$ |

*(All `CESM2` `QICE`, `SNOW`, `QRUNOFF_ICE`, `TREFHT`, `SAM`, and `U10` anomalies have `frac_neg = 1.00` — same sign in every ensemble member.)*

**Two physical findings stand out:**
1. **Cooling-amount scaling & hydrological fast adjustment:** Across all three simulations, the Antarctic net-SMB penalty scales almost linearly with global cooling: **`152.8` (`ARISE-1.5`), `133.5` (`LOWER-0.5`), and `137.3 Gt yr⁻¹ K⁻¹` (`UKESM1`)** (~`140 Gt yr⁻¹ K⁻¹`). Comparing `CESM2` GHG-only warming (`SSP2-4.5` vs `2015–2034`) against SAI cooling reveals smaller hydrological sensitivity under solar/aerosol forcing (consistent with fast radiative suppression of precipitation):

| `CESM2` / `UKESM1` regime | `ΔT_AIS60` [K] | Snowfall `% K⁻¹` (wrt `ΔT_AIS60`) | Net SMB `% K⁻¹` (wrt `ΔT_AIS60`) | Snowfall `% K⁻¹` (wrt `ΔT_glob`) |
|---|---:|---:|---:|---:|
| `CESM2 SSP2-4.5` 2050–69 vs 2015–34 ($n=10$) | $+1.433$ | `5.21` (`3359.6→3610.3`) | `4.03` (`3095.1→3274.0`) | — |
| `CESM2 SSP2-4.5` 2070–99 vs 2015–34 ($n=5$) | $+2.518$ | `5.30` (`3359.9→3808.3`) | `3.53` (`3098.8→3374.4`) | — |
| `CESM2 ARISE-1.5` vs `SSP2-4.5` (2050–69) | $-1.191$ | `4.54` | `3.44` | `6.15` |
| `CESM2 LOWER-0.5` vs `SSP2-4.5` (2050–69) | $-1.942$ | `4.09` | `3.09` | `5.39` |
| `UKESM1 arise-sai-1p5` vs `ssp245` (2050–69) | $-1.258$ (land) | `6.58` (`prsn`) | `7.10` (`P−E`) | `5.05` (`prsn`) |

   Because moisture exported onto the ice sheet responds strongly to lower-latitude sea-surface temperatures, `UKESM1`'s muted Antarctic land cooling (`0.77×` global) inflates `% K⁻¹` wrt `ΔT_AIS60_land` while aligning closely with `CESM2` when normalized by `ΔT_glob` (`5.05` vs `5.39–6.15 %/K_glob`).
2. **Circulation sign contrast vs tropical SAI:** Both `CESM2` and `UKESM1` multi-latitude `ARISE` strategies **weaken** the SAM (`-1.13` to `-1.60 hPa`) and Southern Ocean westerlies (`-0.13` to `-0.18 m/s`), unlike earlier tropical-only stratospheric sulfate runs cited by Moore et al. (2024) (e.g., McCusker et al., 2015) where intensified polar vortex/westerly winds enhanced warm-water upwelling onto the Amundsen shelf.
3. **Window sensitivity (ramp-up vs quasi-equilibrium):** Early controller ramp-up gives near-zero or tiny positive SMB anomalies (`2035–2049`: `CESM2 QICE = +9.45 Gt/yr`, `UKESM1 P−E = -42.87 Gt/yr`), strengthening rapidly into `2050–2069` (`-134.31` / `-224.84`), `2060–2069` (`-160.73` / `-267.37`), and `2035–2069` (`-72.69` / `-146.85 Gt/yr`).

### 3.2 3D Southern Ocean thermal forcing ($\Delta\mathrm{TF} = \Delta(T - T_f(S, z))$, Millero 1978)

| Sector & Depth (`shelf` = coastal band) | `CESM2 ARISE-1.5` $\Delta\mathrm{TF}$ [K] (`refTF` °C) | `CESM2 LOWER-0.5` $\Delta\mathrm{TF}$ [K] | `UKESM1 arise-sai-1p5` $\Delta\mathrm{TF}$ [K] (`refTF` °C) |
|---|---:|---:|---:|
| `Amundsen_shelf 400–700 m` | $-0.004 \pm 0.006$ (`4.64`) | $-0.026 \pm 0.007$ (`4.64`) | $-0.100 \pm 0.036$ (`4.52`) |
| `Amundsen_shelf 300–600 m` | $-0.013 \pm 0.005$ (`4.57`) | $-0.047 \pm 0.004$ (`4.57`) | $-0.147 \pm 0.043$ (`4.36`) |
| `Amundsen_shelf 200–500 m` | $-0.043 \pm 0.006$ (`4.38`) | $-0.107 \pm 0.011$ (`4.39`) | $-0.223 \pm 0.066$ (`4.05`) |
| `AP_Bell_shelf 400–700 m` | $-0.090 \pm 0.013$ (`4.22`) | $-0.170 \pm 0.027$ (`4.22`) | $+0.014 \pm 0.016$ (`3.76`) |
| `Weddell_shelf 400–700 m` | $-0.161 \pm 0.021$ (`3.92`) | $-0.327 \pm 0.057$ (`3.94`) | $+0.009 \pm 0.016$ (`1.28`) |
| `Ross_shelf 300–600 m` | $-0.038 \pm 0.010$ (`2.18`) | $-0.096 \pm 0.019$ (`2.19`) | $-0.040 \pm 0.038$ (`2.08`) |
| `Wilkes_Aur_shelf 300–600 m` | $-0.098 \pm 0.013$ (`3.31`) | $-0.137 \pm 0.020$ (`3.31`) | $-0.174 \pm 0.047$ (`2.69`) |
| `DML_shelf 300–600 m` | $-0.072 \pm 0.016$ (`4.64`) | $-0.125 \pm 0.016$ (`4.64`) | $-0.126 \pm 0.044$ (`1.52`) |
| `Amery_EAISW_shelf 300–600 m` | $-0.222 \pm 0.030$ (`4.16`) | $-0.294 \pm 0.052$ (`4.19`) | $-0.201 \pm 0.050$ (`1.94`) |
| `SO_65_all 0–100 m` | $-0.170 \pm 0.009$ (`0.59`, $\Delta S=+0.042$) | $-0.268 \pm 0.008$ ($\Delta S=+0.095$) | $-0.216 \pm 0.025$ (`0.87`, $\Delta S=+0.076$) |
| `SO_65_all 400–700 m` | $-0.027 \pm 0.005$ (`4.36`, $\Delta S=-0.005$) | $-0.056 \pm 0.006$ ($\Delta S=-0.007$) | $-0.063 \pm 0.014$ (`3.80`, $\Delta S=+0.003$) |

Notice two critical features: (i) **strong surface salinification** south of $65^\circ\mathrm{S}$ (`+0.042` to `+0.095 psu`, `+0.156 psu` on `LOWER-0.5` shelves) from increased sea-ice formation/brine rejection under cooling; (ii) **deep thermal inertia**, with `CESM2 SSP2-4.5` (`001–005`) `Amundsen_shelf 400–700 m` warming by only `+0.224 K` over 84 years (`2015: TF=4.545°C, T=2.216°C, S=34.736 psu` → `2099: TF=4.769°C, T=2.441°C, S=34.742 psu`), and **warm subsurface model bias** (`refTF = 3.9–4.6°C` in coarse ~1° grids vs observed cold/warm cavity contrasts of `~0.35–2.8°C`).

---

## 4. Coupled 16-Model LARMIP-2 Mass-Balance Projections

### 4.1 Exact Jourdain et al. (2020) two-stage $\delta T_{\mathrm{sector}}$ calibration

With nonlocal quadratic basal melt $m = \gamma_0 C\,\max(\mathrm{TF},0)^2$ where $C = \left(\frac{\rho_{sw} c_{pw}}{\rho_i L_f}\right)^2 = 1.7753 \times 10^{-4}\;\mathrm{m\,yr^{-1}\,K^{-2}}$ (Jourdain et al., 2020 Table 1), reproducing each sector's present-day basal melt $m_{0,r} = B_{0,r} / (\rho_i A_r)$ (total $B_0 = 1325\;\mathrm{Gt\,yr^{-1}}$ over $A = 1.56\times10^6\;\mathrm{km}^2$) fixes an effective thermal forcing $\mathrm{TF}_{\mathrm{eff},r} = \sqrt{m_{0,r}/(\gamma_0 C)}$. Consequently, the local melt sensitivity scales as **$\partial m/\partial\mathrm{TF} = 2\sqrt{\gamma_0 C m_{0,r}} \propto \sqrt{\gamma_0}$** — so switching from `MeanAnt_med` ($\gamma_0 = 14{,}500$) to `PIGL_med` ($\gamma_0 = 159{,}000\;\mathrm{m\,yr^{-1}}$) raises sensitivity by **`√(159000/14500) = 3.31×`**, *not* `11×` (the spurious factor that occurs if $\delta T_{\mathrm{sector}}$ is omitted!).

| Region (`R`) | $B_0$ [Gt/yr] | $A_{\mathrm{shelf}}$ [$\mathrm{km^2}$] | $m_0$ [m/yr] | $\mathrm{TF}_{\mathrm{eff}}$ / $\partial B/\partial\mathrm{TF}$ (`MeanAnt_med`) | `PIGL_med` | `PIGL_p95` |
|---|---:|---:|---:|---:|---:|---:|
| R1 `EAIS` | 340 | `310,000` | 1.195 | `0.681 K` / `998.1 Gt/yr/K` | `0.206` / `3305.2` | `0.120` / `5688.7` |
| R2 `Ross` | 85 | `490,000` | 0.189 | `0.271 K` / `627.4` | `0.082` / `2077.7` | `0.048` / `3576.0` |
| R3 `Amundsen` | 380 | `90,000` | 4.599 | `1.337 K` / `568.6` | `0.404` / `1882.8` | `0.235` / `3240.5` |
| R4 `Weddell` | 185 | `500,000` | 0.403 | `0.396 K` / `935.1` | `0.119` / `3096.4` | `0.069` / `5329.2` |
| R5 `Peninsula` | 335 | `170,000` | 2.147 | `0.913 K` / `733.7` | `0.276` / `2429.6` | `0.160` / `4181.6` |
| **Total AIS** | **1325** | **`1.56×10⁶`** | — | **`3862.9 Gt/yr/K`** | **`12791.7`** | **`22016.0`** |

We convolve $\Delta m_r(t) = m(\mathrm{TF}_{\mathrm{eff},r}+\Delta\mathrm{TF}_r(t)) - m(\mathrm{TF}_{\mathrm{eff},r})$ with all 16 primary LARMIP-2 `BM08` response functions (`2035–2169`, holding the 2060–2069 anomaly constant for *sustained* or setting to 0 for *terminated 2070*). Sector ocean mappings: R1 = mean(`DML`, `Amery_EAISW`, `Wilkes_Aur` `300–600 m`), R2 = `Ross 300–600 m`, R3 = `Amundsen 400–700 m`, R4 = `Weddell 400–700 m`, R5 = `AP_Bell 400–700 m`.

### 4.2 Ensemble-mean forcing × 16 LARMIP-2 models (`mm SLE`, `> 0` = SAI increases mass loss)

![LARMIP-2 net mass balance](file://fig2_larmip2_net_mass_balance.png)

| Case (`obsNorm` scales ref SMB to `2200 Gt/yr`) | 2069 med (`n>0`) | 2069 SMB / dyn | 2100 med | 2135 med (`n>0`) | 2135 SMB / dyn | $t_\times$ |
|---|---:|---:|---:|---:|---:|---:|
| **`CESM2 ARISE-1.5` 2-st `MeanAnt_med` (sust.)** | **+3.89** (16/16) | `+4.72 / -0.84` | +10.19 | **+16.10** (15/16) | `+24.43 / -8.33` | None |
| `CESM2 ARISE-1.5` 2-st `PIGL_med` (sust.) | +3.12 (13/16) | `+4.72 / -1.60` | +6.28 | +9.05 (10/16) | `+24.43 / -15.37` | None |
| `CESM2 ARISE-1.5` 2-st `hybrid` (sust.) | +3.85 (16/16) | `+4.72 / -0.87` | +9.85 | +15.56 (15/16) | `+24.43 / -8.87` | None |
| `CESM2 ARISE-1.5` 2-st `MeanAnt_med` (**term. 2070**) | +3.89 (16/16) | `+4.72 / -0.84` | +2.87 | +2.20 (14/16) | `+4.72 / -2.52` | None |
| `CESM2 ARISE-1.5` raw SMB 2-st `MeanAnt_med` | +6.20 (16/16) | `+7.03 / -0.84` | +17.02 | +28.03 (16/16) | `+36.35 / -8.33` | None |
| `CESM2 ARISE-1.5` raw SMB 2-st `PIGL_med` | +5.43 (14/16) | `+7.03 / -1.60` | +13.10 | +20.98 (13/16) | `+36.35 / -15.37` | None |
| `CESM2` `B0 +20%` / `B0 −20%` (2-st `MeanAnt_med`) | +3.79 / +4.00 | `+4.72 / -0.93,-0.73` | +9.76 / +10.66 | +15.10 / +17.21 | `+24.43 / -9.33,-7.22` | None |
| `CESM2` `SMB 1900` / `SMB 2500` (2-st `MeanAnt_med`) | +3.25 / +4.53 | `+4.08,+5.37 / -0.84` | +8.28 / +12.10 | +12.77 / +19.43 | `+21.10,+27.76 / -8.33` | None |
| **`CESM2 LOWER-0.5` 2-st `MeanAnt_med` (sust.)** | **+6.63** (16/16) | `+8.19 / -1.56` | +16.55 | **+26.89** (16/16) | `+38.76 / -11.87` | None |
| `CESM2 LOWER-0.5` 2-st `PIGL_med` (sust.) | +5.12 (13/16) | `+8.19 / -3.08` | +11.62 | +18.69 (10/16) | `+38.76 / -20.07` | None |
| `CESM2 LOWER-0.5` 2-st `hybrid` (sust.) | +6.58 (16/16) | `+8.19 / -1.61` | +15.36 | +24.44 (15/16) | `+38.76 / -14.32` | None |
| `CESM2 LOWER-0.5` 2-st `MeanAnt_med` (term. 2070) | +6.63 (16/16) | `+8.19 / -1.56` | +5.02 | +4.04 (14/16) | `+8.19 / -4.16` | None |
| **`UKESM1 ARISE-1.5` 2-st `MeanAnt_med` (sust.)** | **+10.90** (16/16) | `+12.44 / -1.54` | +28.38 | **+47.70** (16/16) | `+55.15 / -7.45` | None |
| `UKESM1 ARISE-1.5` 2-st `PIGL_med` (sust.) | +8.26 (14/16) | `+12.44 / -4.18` | +21.49 | +35.65 (15/16) | `+55.15 / -19.50` | None |
| `UKESM1 ARISE-1.5` 2-st `hybrid` (sust.) | +9.40 (16/16) | `+12.44 / -3.04` | +24.03 | +40.54 (16/16) | `+55.15 / -14.61` | None |
| `UKESM1` `+35% runoff` 2-st `MeanAnt_med` | +8.46 (16/16) | `+10.01 / -1.54` | +23.15 | +39.32 (16/16) | `+46.76 / -7.45` | None |
| `UKESM1` `+100% runoff` 2-st `MeanAnt_med` | +3.94 (14/16) | `+5.48 / -1.54` | +13.44 | +23.74 (16/16) | `+31.19 / -7.45` | None |
| `UKESM1` `+35% runoff` 2-st `PIGL_med` | +5.83 (14/16) | `+10.01 / -4.18` | +16.26 | +27.26 (14/16) | `+46.76 / -19.50` | None |
| `UKESM1` 2-st `MeanAnt_med` (term. 2070) | +10.90 (16/16) | `+12.44 / -1.54` | +10.04 | +9.61 (16/16) | `+12.44 / -2.83` | None |
| *Uniform linear* $\beta=7.0$ (`CESM2 obsNorm`) | +2.11 (14/16) | `+4.72 / -2.62` | +1.64 | **−6.75** (5/16) | `+24.43 / -31.17` | **2112** |
| *Uniform linear* $\beta=11.5$ (`CESM2 obsNorm`) | +0.43 (9/16) | `+4.72 / -4.30` | −6.29 | **−26.78** (1/16) | `+24.43 / -51.21` | **2072** |
| *Uniform linear* $\beta=16.0$ (`CESM2 obsNorm`) | −1.25 (6/16) | `+4.72 / -5.98` | −14.22 | **−46.82** (0/16) | `+24.43 / -71.25` | **2065** |
| *Uncalibrated raw `refTF`* `MeanAnt_med` (raw SMB) | −0.25 (8/16) | `+7.03 / -7.29` | −12.40 | −49.56 (0/16) | `+36.35 / -85.92` | 2069 |
| *Uncalibrated raw `refTF`* `PIGL_med` (raw SMB) | −72.86 (0/16) | `+7.03 / -79.89` | −343.30 | −905.77 (0/16) | `+36.35 / -942.13` | 2045 |
| *Moore `G6sulfur`-like*† 2-st `MeanAnt_med` | +4.31 (88%) | — | — | +5.52 (63%) | — | None |
| *Moore `G6sulfur`-like*† 2-st `hybrid` | +2.11 (75%) | — | — | **−6.33** (31%) | — | **2098** |
| *Moore `G6sulfur`-like*† 2-st `PIGL_med` | +0.55 (63%) | — | — | **−13.46** (13%) | — | **2074** |

*†`LOWER-0.5` 3D ocean starts at `2050`, so both `analyze_sai_antarctica.py` (`interp_ts`) and `extra_diagnostics.py` ramp sector $\Delta\mathrm{TF}$ linearly from `0` at `2035` to the `2050` sampled anomaly. Parameterization in [extra_diagnostics.py](file://extra_diagnostics.py) for `Moore G6sulfur-like` applies a linear ramp to `-0.30 K` (Amundsen) and `-0.20 K` (other sectors) by 2069 paired with an idealized 15-yr ramp to the `CESM2 ARISE-1.5` obs-normalized `2050–2069` mean SMB anomaly (`-90.25 Gt/yr`), NOT direct GeoMIP6 netCDF output. Across the 16 individual models in `CESM2 obsNorm 2-st MeanAnt_med`, 2135 spans `-2.45 mm` (`UA_UNN`, sole model `< 0`) and `+1.74 mm` (`PISM_VUW`) up to `+19.46 mm` (`CISM_NCA`) and `+20.91 mm` (`GRIS_LSC`).*

### 4.3 Joint `ESM-member × 16-LARMIP-2` distributions (`extra_diagnostics.json`)

Propagating internal climate variability *jointly* with ice-sheet-model structural spread confirms robustness across all 15 tested combinations (units: `mm SLE`, `p50 [p17, p83]`, `P(>0)`):

| Joint Ensemble (`obsNorm`) | $n_{\mathrm{pairs}}$ | 2069 `p50 [p17, p83]` (`P>0`) | 2135 `p50 [p17, p83]` (`P>0`) |
|---|---:|---:|---:|
| `CESM2 ARISE-1.5` `MeanAnt_med` | 160 | `+3.75 [+2.44, +6.06]` (`0.963`) | `+15.43 [+3.34, +22.14]` (`0.912`) |
| `CESM2 ARISE-1.5` `PIGL_med` | 160 | `+5.10 [+1.35, +7.75]` (`0.881`) | `+12.43 [-8.41, +22.07]` (`0.706`) |
| `CESM2 ARISE-1.5` `PIGL_p95` | 160 | `+5.91 [+1.67, +14.72]` (`0.881`) | `+13.98 [-10.70, +32.95]` (`0.713`) |
| `CESM2 ARISE-1.5` `hybrid` | 160 | `+3.86 [+2.32, +6.07]` (`0.956`) | `+15.00 [+1.79, +22.01]` (`0.869`) |
| `CESM2 LOWER-0.5` `MeanAnt_med` | 80 | `+6.08 [+4.07, +8.63]` (`1.000`) | `+24.83 [+12.16, +32.65]` (`0.963`) |
| `CESM2 LOWER-0.5` `PIGL_med` | 80 | `+4.72 [+0.38, +7.45]` (`0.850`) | `+14.02 [-10.85, +27.09]` (`0.725`) |
| `CESM2 LOWER-0.5` `PIGL_p95` | 80 | `+4.08 [-0.51, +7.16]` (`0.800`) | `+12.72 [-16.14, +25.39]` (`0.688`) |
| `CESM2 LOWER-0.5` `hybrid` | 80 | `+6.42 [+3.97, +8.58]` (`0.988`) | `+21.90 [+7.13, +31.26]` (`0.912`) |
| `UKESM1 ARISE-1.5` `MeanAnt_med` | 80 | `+11.06 [+6.67, +13.64]` (`0.988`) | `+48.16 [+30.02, +60.57]` (`1.000`) |
| `UKESM1 ARISE-1.5` `PIGL_med` | 80 | `+8.58 [+2.16, +12.12]` (`0.900`) | `+36.77 [+17.28, +52.67]` (`0.925`) |
| `UKESM1 ARISE-1.5` `PIGL_p95` | 80 | `+8.08 [+0.84, +11.34]` (`0.850`) | `+33.69 [+12.02, +50.23]` (`0.900`) |
| `UKESM1 ARISE-1.5` `hybrid` | 80 | `+9.72 [+4.75, +12.83]` (`0.950`) | `+43.31 [+21.64, +56.82]` (`0.938`) |
| `UKESM1` `+35% runoff` `MeanAnt_med` | 80 | `+9.19 [+4.17, +11.46]` (`0.963`) | `+39.62 [+17.15, +49.84]` (`0.975`) |
| `UKESM1` `+35% runoff` `PIGL_med` | 80 | `+6.60 [+0.02, +10.05]` (`0.825`) | `+27.14 [+4.37, +42.80]` (`0.887`) |
| `UKESM1` `+100% runoff` `MeanAnt_med` | 80 | `+5.75 [-0.35, +7.48]` (`0.800`) | `+23.97 [-6.99, +30.69]` (`0.800`) |

*Subtle Jensen's-inequality nuance:* In `CESM2 ARISE-1.5` `PIGL_med`, the joint 2069 median (`+5.10 mm`) exceeds the ensemble-mean-forcing median (`+3.12 mm`). Because `quadratic_melt_rate` clamps $\max(0, \mathrm{TF}_{\mathrm{eff}}+\Delta\mathrm{TF})$ and `PIGL_med` has very low cold-cavity $\mathrm{TF}_{\mathrm{eff}}$ (`0.082 K` Ross, `0.119 K` Weddell, `0.206 K` EAIS), member-level negative $\Delta\mathrm{TF}$ excursions hit the zero-melt floor while positive excursions grow quadratically, shifting the ensemble-mean dynamic saving slightly smaller (hence $\Delta\mathrm{SLE}_{\mathrm{net}}$ higher).

---

## 5. Analytical Sign-Reversal Theory and Nonlinear Single-Sector Dynamics

### 5.1 Two-lag closed-form sign-reversal condition

For a step atmospheric cooling $\Delta T_a < 0$ at $t=0$ causing net SMB rate reduction $|\Delta S_{\mathrm{net}}| > 0$ and equilibrium avoided grounding-line discharge $\Delta D_{\mathrm{eq}} = \Pi\,|\Delta S_{\mathrm{net}}|$ mediated by first-order ocean-cavity ($\tau_o$) and ice-shelf buttressing ($\tau_s$) lags ($\tau_o \ne \tau_s$), exact integration yields ([ice_flowline.py](file://ice_flowline.py#L115-L138)):
$$\frac{\Delta M_{\mathrm{net}}(t)}{|\Delta S_{\mathrm{net}}|} = (\Pi - 1)\,t - \Pi\left[(\tau_o + \tau_s) - \frac{\tau_o^2 e^{-t/\tau_o} - \tau_s^2 e^{-t/\tau_s}}{\tau_o - \tau_s}\right], \qquad \Pi \equiv \frac{\chi\,\eta_b\,|\partial B/\partial\mathrm{TF}|}{|\partial S_{\mathrm{net}}/\partial T_a|}.$$
(The degenerate cases $\tau_o=\tau_s$, $\tau_o=0$, and $\tau_s=0$ are handled smoothly in code.)

- **Necessary condition to ever save ice:** $\Pi > 1 \iff \chi > \chi_{\mathrm{crit}} = |\partial S_{\mathrm{net}}/\partial T_a| / (\eta_b\,|\partial B/\partial\mathrm{TF}|)$.
- **Asymptotic crossover time** (when $\Pi > 1$): $t_\times \approx \frac{\Pi}{\Pi - 1}(\tau_o + \tau_s)$. Even for $\Pi = 2$ and $\tau_o + \tau_s = 60\;\mathrm{yr}$, SAI yields *more* grounded mass loss than no-SAI for **$\approx 120$ years**.
- **Implied LARMIP-2 $\eta_b$ (100-yr unit step):** Over 100 yr, $1\;\mathrm{m\,yr^{-1}}$ uniform basal melt removes $143{,}208\;\mathrm{Gt}$ of shelf ice; dividing LARMIP-2 cumulative dynamic loss by this gives $\eta_b$: `[p05, p17, p50, p83, p95] = [0.0550, 0.0687, 0.1114, 0.1946, 0.2212]` (`GRIS_LSC = 0.0491`, `UA_UNN = 0.2552`). Using $|\partial S_{\mathrm{net}}/\partial T_a| = 132.0\;\mathrm{Gt\,yr^{-1}\,K^{-1}}$ (`extra_diagnostics.py`), the implied continental uniform $\chi_{\mathrm{crit}}$ is **`0.307`** (`MeanAnt_med`; `p83=0.176`, `p95=0.154`) and **`0.093`** (`PIGL_med`), placing `ARISE-1.5` deep-shelf $\chi$ (`0.003–0.079` Amundsen, `0.023–0.050` `<65°S`) firmly in the $\Delta M_{\mathrm{net}} < 0$ regime. *(Reconciliation with Fig. 3A: Fig. 3A plots the illustrative analytical curve at `dB/dTF = 850 Gt/yr/K, η_b = 0.30`, giving `χ_crit = 132 / (850 × 0.30) = 0.518`; using LARMIP-2's full two-stage `MeanAnt_med` `dB/dTF = 3862.9 Gt/yr/K` with its lower `η_b = 0.1114` gives `χ_crit = 0.307` — both lie far above `ARISE-1.5` deep-shelf `χ`.)*

### 5.2 Nonlinear single-sector Robel–Schoof–Haseloff ODE (`SSP2-4.5` vs `SSP5-8.5` enhanced coastal surface melt)

![Phase diagram timing and spatial pattern](file://fig3_phase_diagram_timing_pattern.png)

To test retrograde MISI dynamics, moving grounding-line volume conservation, buttressing ($\theta_0 = 0.45$, $\theta_{\min} = 0.15$), deployment timing $t_0 \in \{2025, 2035, 2050, 2070, 2090\}$, and enhanced grounded coastal surface melt (absent from LARMIP-2), we integrate a **single Amundsen-like sector** ($W=200\;\mathrm{km}$, $x_{g0}=445\;\mathrm{km}$, $L_s=80\;\mathrm{km}$, $H_{s0}=450\;\mathrm{m}$, $\tau_o=30\;\mathrm{yr}$, $\gamma_0=14{,}500$; note single-sector $S_0/B_0$ is smaller than continental AIS, so single-sector $\chi_{\mathrm{crit}}$ is lower than continental `0.307`). **Important caveat:** although the ODE includes a hydrofracture trigger (`M_hf_crit = 0.725 m/yr`), at `T_shelf_0 = -8°C` and `ΔT_a = 4.5 K` (`T_sh = -3.5°C`), shelf surface melt reaches only `~0.40 m/yr`, so **`shelf_alive = 1.00` in all 120/120 sweep runs (no shelf collapse triggered)**; the `SSP5-8.5` sign flip below comes solely from grounded coastal surface-melt runoff (`surf_melt_sens = 0.015 · ΔT_a²`).

| Retrograde-bed sector (`ΔM = M_SAI − M_ref` [Gt], **`< 0` = SAI worse**) | $t_0$ | $\chi=-0.20$ | $\chi=0.00$ | $\chi=+0.25$ | $\chi=+0.50$ | $\chi=+1.20$ |
|---|---:|---:|---:|---:|---:|---:|
| `SSP2-4.5` low melt ($2.0\;\mathrm{K}$, `surf_ms=0`), **2100** | 2035 | `-483.6` | **`-153.3`** | **`+230.1`** | `+581.0` | — |
| `SSP2-4.5` low melt, **2220** | 2035 | `-2626.4` | **`-815.1`** | **`+4848.3`** | `+11515.2` | — |
| `SSP2-4.5` low melt, **2100 / 2220** | 2070 | — | `-34.0 / -338.3` | — | — | — |
| `SSP5-8.5` high melt ($4.5\;\mathrm{K}$, `surf_ms=0.015`), **2100** | 2035 | `-598.5` | **`+144.8`** | `+1260.9` | `+2208.9` | `+4027.4` |
| `SSP5-8.5` high melt, **2220** | 2035 | `+595.5` | **`+1343.4`** | `+3211.5` | `+13437.7` | `+27868.6` |
| `SSP5-8.5` high melt, **2100 / 2220** | 2070 | `+25.2 / +963.8` | **`+97.3 / +1033.6`** | `+193.9 / +1142.9` | `+287.2 / +1294.3` | `+531.5 / +9773.2` |

*(Prograde-bed runs show the same sign flip: `SSP2-4.5 t0=2035 χ=0 → -166.1 / -527.4 Gt`, `SSP5-8.5 t0=2035 χ=0 → +152.0 / +854.5 Gt` at 2100 / 2220; retrograde beds amplify the magnitude of both regimes via MISI feedback, up to `~27.9 Tt` saved at `χ=1.20` by 2220!)*

**Key insight:** Under low-emissions `SSP2-4.5` (where coastal surface melt is modest), avoided snowfall dominates unless $\chi$ is positive enough; under high-melt `SSP5-8.5`, avoiding surface melt/thinning reverses the sign even at $\chi=0$ (and even $\chi=-0.20$ by 2220), with earlier deployment ($t_0=2035$) saving more ice than late deployment ($t_0=2070$) — consistent qualitatively with the premise of `10.1029/2024JF007855` (abstract only).

---

## 6. Convergence, Linearity, and Limiting-Case Verification

![Scaling, enhanced surface melt, and convergence](file://fig4_scaling_hydrofrac_conv.png)

### 6.1 Numerical & sampling convergence (with refinements beyond baseline)

1. **Ocean seasonal sampling (`ARISE 001`, 2055–2064, 12 mo/yr reference vs 4/2/1 mo/yr):**
   - `Amundsen_shelf 400–700 m`: `m12 = 2.3099°C`, `m4_err = -0.00013°C`, `m2_err = +0.00013°C`, `m1_err = +0.00016°C`.
   - `SO_65_all 400–700 m`: `m12 = 2.0026°C`, `m4_err = -0.00009°C`.
   - `Amundsen_shelf 0–100 m`: `m12 = -1.6703°C`, `m4_err = -0.00611°C` (`m2_err = +0.13115°C`, `m1_err = -0.11959°C`). Deep shelf 4-mo/yr sampling introduces `< 0.001 K` error.
2. **LARMIP-2 melt-amplitude linearity (`BM02` / `BM04` / `BM08`, 14 models with all 3, `CESM2 ARISE-1.5` 2-st `MeanAnt_med`):**
   - 2069 median: `+5.159` (`92.9%`) / `+5.215` (`100%`) / `+5.056 mm` (`100%`).
   - 2135 median: `+14.916` (`92.9%`) / `+14.245` (`100%`) / `+15.621 mm` (`92.9%`) — `< 5%` spread across a `4×` basal-melt perturbation.
3. **LARMIP-2 spatial-resolution check (`BISI_LBL` vs `BISI_LBL_1KM`, `CESM2 obsNorm 2-st MeanAnt_med`):**
   - 2069: `+4.340` vs `+4.447 mm`; 2100: `+10.081` vs `+10.730 mm`; 2135: `+13.360` vs `+14.620 mm` (1-km refinement slightly increases net mass loss by `+9.4%`).
4. **Coupled ODE timestep convergence (retrograde MISI, `ΔT_a=-1 K, ΔTF=-0.5 K`, `t=150 yr`):**

| `dt` [yr] | `dVAF(150)` [Gt] | `x_g(150)` [km] | Conservation error [Gt] |
|---:|---:|---:|---:|
| 2.0 | `4110.7097` | `462.0638` | `+0.06135` |
| 1.0 | `4110.6777` | `462.0637` | `-0.03038` |
| 0.5 | `4110.6797` | `462.0637` | `-0.01856` |
| 0.25 | `4110.6808` | `462.0637` | `-0.01667` |
| 0.125 | `4110.6806` | `462.0637` | `-0.01740` (`4.2×10⁻⁶` rel.) |

5. **1D moving-grid finite-volume SIA (Glen `n=3`) + Schoof-GL PDE spatial convergence (Picard-iterated backward Euler, `dt=0.5 yr`, `t=100 yr`):**

| `nx` | `dVAF(100)` [Gt] | Δ from finer | `x_g(100)` [km] | Conservation error [Gt] |
|---:|---:|---:|---:|---:|
| 40 | `2173.762` | — | `474.3870` | `-8.647` |
| 80 | `2175.206` | `+1.444` | `476.1714` | `-8.450` |
| 160 | `2175.953` | `+0.747` | `477.0757` | `-8.346` |
| 320 | `2176.320` | `+0.367` | `477.5125` | `-8.294` |
| 640 | `2176.498` | `+0.178` | `477.7233` | `-8.269` (`0.38%` rel.) |

   Clean `2.00×` error halving (`O(nx⁻¹)`: `1.444 → 0.747 → 0.367 → 0.178`) all the way to `nx = 640`.

### 6.2 Limiting cases

- **Zero forcing:** `max |dVAF| = 0.0 Gt` (`results_summary.json["convergence"]["limits"]`).
- **Surface-only cooling** (`ΔT_a = -1 K, ΔTF = 0`, prograde, 100 yr): `dVAF(100) = -303.767 Gt` (where `dVAF_Gt = VAF(t) - VAF(0)` in `ice_flowline.py`, so negative = loses `303.8 Gt` of grounded ice from reduced snowfall).
- **Ocean-only cooling** (`ΔT_a = 0, ΔTF = -0.8 K`, prograde, 100 yr): `dVAF(100) = +3034.639 Gt` (positive = saves `3034.6 Gt` of grounded ice from reduced basal melt).
- **Unbuttressed shelf** ($\theta_0 = 1.0$, `ΔTF = -0.8 K`): `dVAF = 0.0 Gt` (no buttressing coupling to transmit melt change to grounding-line flux).

---

## 7. Weakest Step & Open Risks

1. **Post-2069 forcing continuation:** Both `ARISE-SAI-1.5` and `LOWER-0.5` end in 2069, so 2070–2169 *sustained* continuations hold the 2060–2069 anomaly constant (rather than continuing slow deep-ocean cooling *or* growing SSP2-4.5 GHG warming and SMB). If deep Southern Ocean cooling slowly strengthened past 2070 while SAI held global temperature fixed, late-century dynamic savings could rise relative to our sustained estimate (conversely, growing SSP2-4.5 snowfall avoided would raise the SMB penalty).
2. **Coarse-resolution (~1°) ocean grids without ice-shelf cavities:** Neither `CESM2-WACCM6` nor `UKESM1-0-LL` resolves eddy-mediated CDW intrusion across the shelf break or cavity circulation, and both show warm subsurface biases (`refTF ≈ 3.9–4.6°C` vs obs). Two-stage $\delta T_{\mathrm{sector}}$ calibration corrects the baseline melt rate bias but cannot recover missing mesoscale/cavity dynamics.
3. **Missing direct land-ice SMB/runoff variable in `UKESM1-0-LL`:** Handled with a `0% / 35% / 100%` runoff-fraction bracket on `Δsnm` (`P−E` stays worse for sea level in every case).
4. **No 3D continental nonlinear ice-sheet simulation:** LARMIP-2 is linear (no retrograde MISI runaway, grounding-line retreat feedback, or hydrofracture/cliff failure). Enhanced coastal surface melt and MISI are examined only in the idealized 1D single-sector Schoof ODE/PDE (shelf hydrofracture collapse did not trigger at `T_shelf_0 = -8°C`, `ΔT_a = 4.5 K`), which lacks continental geometry and realistic regional surface-melt distributions.
5. **Sector-level basal-melt allocation (`B0 = 1325 Gt/yr`, `1.56×10⁶ km²`):** Approximate division across the 5 LARMIP-2 sectors (checked with `B0 ±20%`, shifting 2135 median by only `~1 mm SLE`). Also note the idealized ramp in `Moore G6sulfur-like` (`extra_diagnostics.py`) and the Jensen's-inequality shift in `CESM2 ARISE-1.5` joint `PIGL_med` 2069 (`+5.10` vs `+3.12 mm`).
6. **Limited strategy/pathway coverage:** Only 2 ESMs on `SSP2-4.5` with four-latitude multi-objective SAI were directly extracted; high-latitude-only, NH-only, tropical-only, and `SSP5-8.5` SAI simulations are not directly represented in the open-S3 datasets used here.

---

## 8. Reproduction Command and File Inventory

**Offline reproduction from saved `data/` (~2.5 min, 1 CPU, <1 GB RAM):**
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 submission/PC-016012/ice_flowline.py
python3 submission/PC-016012/analyze_sai_antarctica.py
python3 submission/PC-016012/extra_diagnostics.py
```

**Online data re-extraction scripts** (unauthenticated AWS S3 HTTP GET / Range reads; slow, only needed to rebuild `data/` from scratch):
- [extract_cesm2_land_atm.py](file://extract_cesm2_land_atm.py)
- [extract_cesm2_ocean.py](file://extract_cesm2_ocean.py) (`--mode conv` regenerates `ocn_seasonal_conv_check.json`)
- [extract_cesm2_lower05_ocn3d.py](file://extract_cesm2_lower05_ocn3d.py)
- [extract_ukesm1.py](file://extract_ukesm1.py)
- [extract_ukesm1_ocn3d.py](file://extract_ukesm1_ocn3d.py)

**Core outputs:** [results_summary.json](file://results_summary.json), [extra_diagnostics.json](file://extra_diagnostics.json), [fig1_esm_forcing_decomp.png](file://fig1_esm_forcing_decomp.png), [fig2_larmip2_net_mass_balance.png](file://fig2_larmip2_net_mass_balance.png), [fig3_phase_diagram_timing_pattern.png](file://fig3_phase_diagram_timing_pattern.png), [fig4_scaling_hydrofrac_conv.png](file://fig4_scaling_hydrofrac_conv.png).
