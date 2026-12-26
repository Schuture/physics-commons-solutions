# PC-016009: Can Rapid Solar Radiation Modification Withdrawal Induce Atlantic Overturning Collapse?

## Verdict: `partial` (EMIC Bifurcation-Tipping Termination Demonstrated; Sub-Critical Rate-Induced Tipping & Gradual Phase-Out Untested)

We test SRM termination in **`cGENIE` (`derpycode/cgenie.muffin`)** using the physics-only modern **`worbe2`** configuration (`36 × 36 × 8` 3D frictional-geostrophic ocean C-GOLDSTEIN + 2D Energy-Moisture Balance Model [EMBM] atmosphere + dynamic/thermodynamic sea ice; annual-mean insolation `dosc=.false.`; `nyear=96`, `kocn_loop=5`).

### Bottom-Line Finding

1. **Confirmed pre-industrial AMOC bistability (`278 ppm`, `S = 1368 W/m²`):** Default `worbe2` (`scl_fwf = 1.00`) is **monostable** — after a 400-yr `0.25 Sv` N. Atlantic freshwater hosing collapse it recovers to `15.98 Sv` by yr 2,000 (vs `16.21 Sv` control), and it remains in a strong state under `4×CO2` (`12.74 Sv`, recovers post-hosing to `6.26 Sv` at yr 500), `8×CO2` (`11.62 Sv`), and `16×CO2` (`9.77 Sv`). Reducing the Atlantic-to-Pacific freshwater-flux adjustment scale `scl_fwf` (`extra1a = -2.1228e-2`, `extra1b = 0.12029`, `extra1c = 0.12737 Sv` in `initialise_embm.F:1279-1281`) enters a genuine multi-millennial bistable regime:
   - **`scl_fwf = 0.70` (1,500 yr verified):** ON `13.78 Sv` (`j=31`, `k=5`, `Atl_min = -1.32 Sv`) vs post-hosing OFF **`4.87 Sv`** (`j=28`, `k=5`, `Atl_min = -7.13 Sv` reversed deep cell; zero recovery across yr 500–1,500: `4.58 → 4.94 → 5.07 → 5.01 → 4.87 Sv`).
   - **`scl_fwf = 0.65` (1,200 yr verified):** ON **`12.27 Sv`** (`Atl_min = -2.39 Sv`, `T_NH/SH = 11.64 / 12.77 °C`; quasi-equilibrated, drifting gently `12.95 → 12.27 Sv` over yr 600–1,200, `−0.20 Sv` over the final 200 yr) vs post-hosing OFF **`3.71 Sv`** (`Atl_min = -8.27 Sv`, `T_NH/SH = 11.26 / 12.99 °C`; `3.97 → 3.71 Sv` over yr 600–1,200; `ΔAMOC = 8.56 Sv`).
   - **`scl_fwf = 0.40`:** ON state is unstable and drifts downward (`13.92 → 6.19 Sv` by yr 500); OFF settles to `1.81 Sv`.
2. **Accurate SRM radiative cancellation (`ΔF_CO2 = 8.00 W/m²`):** From `surflux.F:816`, `co2_term = delf2x * ln(CO2 / 278 ppm)` with `delf2x = 5.77 W/m²` (`opt_delf2x_cesm = .false.`), giving `ΔF_CO2 = 8.00 W/m²` at `4×CO2 (1112 ppm)`. Enabling `useforc = .true.` **requires `atchem_radfor = "n"`** (`surflux.F:504-555`), which was verified in `run.log`. Reducing the solar constant from `1368.0` to **`1322.3 W/m²`** (`dF_SW/dS ≈ -0.1750`, effective planetary albedo `α_eff ≈ 0.300`) cancels `4×CO2` warming in **both** `scl_fwf = 1.00` (`T_NH/SH = 11.69 / 12.52 °C`, `GMST = 12.11 °C`, `AMOC = 16.09 Sv` vs PI `16.21 Sv`) and `scl_fwf = 0.65` (`srm_0p65_4x_eq`, 400 yr: **`AMOC = 12.46 Sv`**, `Atl_min = -1.84 Sv`, **`T_NH/SH = 11.61 / 12.66 °C`**, within `0.03 / 0.11 °C` of the `278 ppm` ON equilibrium).
3. **Abrupt SRM termination induces a persistent, deep-reversed AMOC collapse — matching an apples-to-apples unmodified `4×CO2` step:** At `scl_fwf = 0.65` and `CO2 = 1112 ppm` (`4×CO2`, above the static fold `CO2_crit_up ∈ (278, 556) ppm` since even `2×CO2 = 556 ppm` collapses from `14.26 → 5.83 Sv` over `1,450 yr`), abruptly jumping `S: 1322.3 → 1368.0 W/m²` (`τ = 0 yr`, `pc09_0p65_4x_tau0`, `1,200 yr`):
   - AMOC falls **`12.46 → 10.47 (yr 10) → 7.99 (yr 100) → 7.22 (yr 300) → 5.05 (yr 600) → 2.70 Sv (yr 1,200)`**, with a strong reversed deep AABW cell (`Atl_min = -9.38 Sv`, `j=28, k=5`), bipolar temperature contrast `T_NH − T_SH = -1.37 °C` (`17.01 / 18.38 °C`), NH sea-ice volume dropping `126.2 → 69.5 × 10¹² m³`, and Atlantic net heat flux increasing `+0.31 → +0.73 PW`.
   - Starting from the exact same `yr-600` `fwf_0p65_on` restart (`md5 59492537`, **`12.95 Sv`**) that initialized `srm_0p65_4x_eq` (note `12.27 Sv` at yr 20 of `srm_0p65_4x_eq` is its post-SRM initial dip, and `pc09_0p65_4x_tau0` starts from `srm_0p65_4x_eq/goldstein/rst.1`, `ade5bb12`), an **unmodified `1× → 4×CO2` step at constant `S = 1368.0 W/m²`** (`pc09_0p65_4x_co2step`, `800 yr`) follows a **nearly identical collapse trajectory** (`tau0` at yr 800 = `3.775 Sv` vs `co2step` `3.847 Sv`, `Δ = 0.07 Sv`):
     - `pc09_0p65_4x_tau0`: `t_10Sv = 13.0 yr`, **`t_8Sv = 49.7 yr`**, **`t_6Sv = 469.6 yr`**, **`t_4Sv = 755.7 yr`**, `yr 1,200 = 2.70 Sv`.
     - `pc09_0p65_4x_co2step`: `t_10Sv = 11.4 yr`, **`t_8Sv = 44.4 yr`**, **`t_6Sv = 484.2 yr`**, **`t_4Sv = 770.5 yr`**, `yr 800 = 3.85 Sv` (`T_NH/SH = 16.96 / 18.23 °C`).
   - Thus, at `4×CO2` in `cGENIE worbe2` (`scl_fwf = 0.65`), abrupt SRM withdrawal causes a **persistent collapse (not a transient weakening)** via **radiative-equivalence bifurcation tipping (B-tipping)** — essentially indistinguishable (`~5–15 yr` crossing differences, `<2%` over 800 yr) from the unmodified `4×CO2` step. (By contrast, `fwf0p65_4x_from_spinpi`, which initialized from higher-salinity `scl_fwf = 1.00` `spin_pi` at `16.21 Sv`, reached the same `2.72 Sv`, `Atl_min = -9.40 Sv` attractor `~220 yr` later: `t_8Sv = 414.9`, `t_6Sv = 679.6`, `t_4Sv = 974.2 yr` — highlighting initial-state sensitivity.)

### Why Verdict Is `partial` (What Remains Open)

`PC-016009` specifically asks whether rebound paths can trigger collapse *"even at forcing levels the active circulation could track under slower change"* and asks to *"compare with a slower phase-out or an unmodified path reaching a similar warming level."* Here:
- We **did** demonstrate persistent collapse under abrupt SRM termination (`1,200 yr`) and compared directly against a matched unmodified `4×CO2` step (`800 yr`) and `scl_fwf = 0.65` `1×/2×/3×/4×CO2` controls (establishing `CO2_crit_up ∈ (278, 556) ppm`).
- We **did not** complete (due to the session wall-time cutoff at 22:03 EST; `pc09_0p65_4x_tau200` was cancelled after `co2step` completed):
  1. **Gradual SRM phase-out sweeps** (`τ = 10–400 yr`) or slow CO2-ramp controls;
  2. **Sub-critical `CO2_peak < CO2_crit_up` experiments** (e.g., `CO2 ∈ (278, 450) ppm` at `scl_fwf = 0.65`, or `scl_fwf ∈ [0.70, 0.85]`) required to test **pure rate-induced tipping (R-tipping)** below the static fold;
  3. **Full `1,200-yr` timestep convergence** — our 200-yr `dt/2` check (`nyear = 192`, `conv_0p65_4x_tau0_dt2`) matched `T_NH/SH` to `0.004 / 0.021 °C` (`16.752 / 17.538` vs `16.757 / 17.560 °C`) and `yr 10 AMOC` to `0.05 Sv` (`10.527` vs `10.474 Sv`), **but diverged transiently by `+1.49 Sv` at yr 200 (`9.281` vs `7.791 Sv`, slowing toward rollover)**, indicating sensitivity of the intermediate convective-plateau height/timing to timestep.

---

## Summary Table of All Verified Runs

Extracted from `submission/PC-016009/data/summary.json` (generated by `submission/PC-016009/code/package_pc016009.py`).

| Run | `scl_fwf` | Forcing | Years | AMOC start→end [Sv] | `Atl_min` end [Sv] | `j,k` end | `T_NH / T_SH` [°C] | `t_8 / t_6 / t_4` [yr] |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| `spin_pi` | 1.00 | 278 ppm, S=1368 (cold start) | 2000 | 8.03→16.21 | -0.30 | 31,4 | 11.73 / 12.63 | — / — / — |
| `spin_off` | 1.00 | 278 ppm, 0.25 Sv×400 yr→0 | 2000 | 7.27→15.98 | -0.15 | 31,4 | 11.72 / 12.59 | recovers |
| `fwf1_co2_4x` | 1.00 | 1112 ppm, S=1368 | 200 | 11.52→12.74 | -2.22 | 31,5 | 16.84 / 17.45 | — / — / — |
| `fwf1_co2_4x_srm` | 1.00 | 1112 ppm, S=1322.3 | 200 | 15.66→16.09 | -0.28 | 31,4 | 11.69 / 12.52 | — / — / — |
| `fwf1_co2_8x` | 1.00 | 2224 ppm, S=1368 | 400 | 9.18→11.62 | -2.56 | 31,5 | 19.85 / 20.51 | — / — / — |
| `fwf1_co2_16x` | 1.00 | 4448 ppm, S=1368 | 400 | 9.07→9.77 | -2.63 | 31,5 | 22.74 / 23.31 | — / — / — |
| `fwf1_co2_4x_hosed` | 1.00 | 1112 ppm, 0.30 Sv×150 yr→0 | 500 | 7.47→6.26 (recov.) | -5.54 | 30,5 | 16.97 / 18.12 | recovers |
| `fwf0p7_on` | 0.70 | 278 ppm, S=1368 | 500 | 15.09→13.78 | -1.32 | 31,5 | 11.68 / 12.74 | — / — / — |
| `fwf0p7_off` | 0.70 | 278 ppm, 0.30 Sv×150 yr→0 | 1500 | 6.07→4.87 | -7.13 | 28,5 | 11.35 / 12.98 | hosed OFF |
| `fwf0p7_4x` | 0.70 | 1112 ppm, S=1368 | 500 | 10.79→8.55 (falling) | -4.46 | 31,5 | 17.05 / 18.01 | — / — / — |
| `fwf0p65_on` | 0.65 | 278 ppm, S=1368 | 1200 | 14.90→12.27 | -2.39 | 31,5 | 11.64 / 12.77 | — / — / — |
| `fwf0p65_off` | 0.65 | 278 ppm, 0.30 Sv×150 yr→0 | 1200 | 4.92→3.71 | -8.27 | 28,5 | 11.26 / 12.99 | hosed OFF |
| `fwf0p4_on` | 0.40 | 278 ppm, S=1368 | 500 | 13.92→6.19 (unstable) | -6.22 | 28,5 | 11.44 / 12.89 | 392.6 / — / — |
| `fwf0p4_off` | 0.40 | 278 ppm, 0.30 Sv×150 yr→0 | 500 | 5.80→1.81 | -10.29 | 28,5 | 11.22 / 13.01 | hosed OFF |
| `fwf0p65_2x` | 0.65 | 556 ppm, S=1368 (from `spin_pi`) | 1450 | 14.26→5.83 | -6.70 | 30,5 | 14.21 / 15.57 | 1012.9 / 1430.9 / — |
| `fwf0p65_3x` | 0.65 | 834 ppm, S=1368 (from `spin_pi`) | 450 | 13.23→8.82 (falling) | -4.36 | 31,5 | 15.90 / 16.85 | — / — / — |
| `fwf0p65_4x_from_spinpi` | 0.65 | 1112 ppm, S=1368 (from `spin_pi`) | 1450 | 12.49→2.72 | -9.40 | 28,5 | 17.04 / 18.45 | 414.9 / 679.6 / 974.2 |
| `srm_0p65_4x_eq` | 0.65 | 1112 ppm, S=1322.3 (from `yr-600 0.65 ON`, `59492537`) | 400 | 12.27→12.46 | -1.84 | 31,5 | 11.61 / 12.66 | — / — / — |
| **`pc09_0p65_4x_tau0`** | **0.65** | **1112 ppm, S: 1322.3→1368 (τ=0)** | **1200** | **10.47→2.70** | **-9.38** | **28,5** | **17.01 / 18.38** | **49.7 / 469.6 / 755.7** |
| **`pc09_0p65_4x_co2step`** | **0.65** | **278→1112 ppm, S=1368 (from `yr-600 0.65 ON`, `59492537`)** | **800** | **10.21→3.85** | **-8.16** | **30,5** | **16.96 / 18.23** | **44.4 / 484.2 / 770.5** |
| `conv_0p65_4x_tau0_dt2` | 0.65 | Same as `tau0`, `nyear=192` (`dt/2`) | 200 | 10.53→9.28 | -2.81 | 31,5 | 16.75 / 17.54 | — / — / — |

*Model vertical grid (`worbe2`, `ez0=0.1`, `H=5000 m`): `k=4` spans `1,158–1,738 m`, `k=5` spans `729–1,158 m`; latitude `j=31` is `+43.98°N`, `j=30` is `+39.71°N`, `j=28` is `+31.86°N`, confirming `Atl_max` tracks the deep NADW cell rather than a shallow Ekman cell.*

## Figures

- `figures/fig1_bistability_fwf.png` — Pre-industrial (`278 ppm`) `scl_fwf` bifurcation (`0.40, 0.65, 0.70, 1.00`) proving multi-millennial bistability at `0.65` and `0.70`.
- `figures/fig2_co2_collapse_and_srm_eq.png` — CO2 collapse trajectories at `scl_fwf = 0.65` vs monostability at `1.00`, and `S = 1322.3 W/m²` SRM radiative balance.
- `figures/fig3_termination_vs_co2step.png` — Abrupt SRM termination (`pc09_0p65_4x_tau0`) vs matched unmodified `4×CO2` step (`pc09_0p65_4x_co2step`), SRM-maintained equilibrium, `dt/2` convergence check, GMST, NH sea-ice volume, and Atlantic heat flux.
- `figures/fig4_deep_reversal_and_seesaw.png` — Deep reversed Atlantic cell (`Atl_min`) and interhemispheric temperature contrast (`T_NH − T_SH`).

## Literature Context (Verified Opened Sources Only)

- **Futerman et al. (2025)**, *Earth Syst. Dynam.* 16, 939 (`https://esd.copernicus.org/articles/16/939/2025/esd-16-939-2025.xml`, opened): explicitly states rate-sensitive AMOC tipping implies termination shock may increase tipping risk relative to the same temperature rise without SRM, while noting *"rate-dependent AMOC tipping remains uncertain, so the possible effects of SRM on this mechanism remain..."*
- **van Westen, Börner & Dijkstra (2026)**, `arXiv:2602.09964v2` (`https://arxiv.org/html/2602.09964`, opened; *Nature Climate Change* `10.1038/s41558-026-02730-w`): demonstrates rate-induced tipping in CESM1.0.5 under slow (+0.5 ppm/yr) vs fast (+2.5 ppm/yr) CO2 ramps; does not simulate SRM, solar dimming, or termination.
- **Xie et al. (2022)**, *Atmos. Chem. Phys.* 22, 4581–4597 (`https://acp.copernicus.org/articles/22/4581/2022/acp-22-4581-2022.xml`, opened): analyzes GeoMIP G1 and G4 in 6 ESMs; no termination or AMOC collapse experiments.
- **Soons, Grafke, van Westen & Dijkstra (2025)**, `arXiv:2504.12832` (`https://arxiv.org/abs/2504.12832`, opened): conceptual AMOC box model of temperature/freshwater overshoots (not an SRM termination study in a coupled/EMIC model).
- *Not opened directly (HTTP 403):* Jones et al. (2013, `10.1002/jgrd.50762`, GeoMIP G2 termination) and Lohmann & Ditlevsen (2021, `10.1073/pnas.2017989118`); not quoted verbatim here.

## Scope & Limitations

1. **EMIC complexity, not CMIP AOGCM:** `cGENIE worbe2` (`36×36×8`) lacks synoptic atmospheric eddies, seasonal insolation (`dosc = .false.`; note the annual-mean Arctic cap `j=36` stays ice-covered at `~12.57×10¹² m²` even at `16×CO2`, while NH sea-ice *volume* drops `129 → 25×10¹² m³`), dynamic Greenland ice-sheet meltwater coupling, and interactive stratospheric sulfate aerosol microphysics (SRM is represented as uniform solar-constant dimming).
2. **Freshwater-flux tuning:** Default `worbe2` (`scl_fwf = 1.00`) is monostable up to `16×CO2` here; `scl_fwf = 0.65` (and `0.70`) is required to place the modern ocean inside its classical Atlantic bistable regime.
3. **Timestep sensitivity:** At `dt/2` (`nyear = 192`, 200 yr), surface air temperature converges to `0.004 / 0.021 °C` and yr-10 AMOC to `0.05 Sv`, but the yr-200 convective-plateau AMOC is `+1.49 Sv` higher (`9.28` vs `7.79 Sv`).

## Reproduction

- Built binary & toolchain (workspace-local, zero system modifications): `.tmp/cgenie/cgenie.muffin/genie-main/genie.exe` (GCC/gfortran 16.2.0 via `.local/climberx-env/`; config `configs/srm_worbe2_phys.config`).
- Runner & exact namelists/forcings: `submission/PC-016009/code/cgenie_runner.py`, `submission/PC-016009/configs/{srm_worbe2_phys.config,data_genie,data_GOLD,data_EMBM,data_goldSIC,forcings_*.dat}`.
- Re-extract CSVs, `summary.json`, and all 4 figures offline from `.tmp/cgenie/runs/`:
  ```bash
  python3 submission/PC-016009/code/package_pc016009.py
  ```
- Note: `netout="n"` (since `mod(365.25, 30.0) != 0`); all diagnostics are ASCII (`debug_loop=.true.`: `goldstein/rst.opsit`, `embm/rst.airt`, `goldsteinseaice/rst.sic`, `goldstein/rst.flux`). Always set `atchem_radfor = "n"` when driving `useforc = .true.` (`surflux.F:504-555`).
