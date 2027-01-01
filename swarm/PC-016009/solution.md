# PC-016009: Can Rapid Solar Radiation Modification Withdrawal Induce Atlantic Overturning Collapse?

## Verdict: `partial` (Persistent Deep-Reversed Collapse Under Both Abrupt and Gradual 4×CO2 SRM Withdrawal Demonstrated; Sub-Critical Rate-Induced Tipping Remains Open)

We test solar radiation modification (SRM) termination in **`cGENIE` (`derpycode/cgenie.muffin`, commit `41e7e3d0cf194c76eb06b51cf2e1c1ef34bbf3de`)** using the physics-only modern **`worbe2`** configuration (`36 × 36 × 8` 3D frictional-geostrophic ocean C-GOLDSTEIN + 2D Energy-Moisture Balance Model [EMBM] atmosphere + dynamic/thermodynamic sea ice; annual-mean insolation `dosc=.false.`; base `nyear=96`, `kocn_loop=5`).

### Bottom-Line Findings

1. **Freshwater-flux regime and multi-millennial baseline behavior (`278 ppm`, `S = 1368 W/m²`):** Default `worbe2` (`scl_fwf = 1.00`) is **monostable** — after a 400-yr `0.25 Sv` N. Atlantic freshwater hosing collapse it recovers to `15.98 Sv` by yr 2,000 (vs `16.21 Sv` control), and it remains in a strong state under `4×CO2` (`12.74 Sv`, recovering post-hosing to `6.26 Sv` at yr 500), `8×CO2` (`11.62 Sv`), and `16×CO2` (`9.77 Sv`). Reducing the Atlantic-to-Pacific freshwater-flux adjustment scale `scl_fwf` (`extra1a = -2.1228e-2`, `extra1b = 0.12029`, `extra1c = 0.12737 Sv` in `initialise_embm.F:1279-1281`) enters a persistent-OFF regime:
   - **`scl_fwf = 0.70` (extended to 1,800 yr ON vs 1,500 yr OFF):** Confirmed genuine pre-industrial bistability — the extended ON run (`fwf0p7_on_long`, 1,800 yr) settles smoothly toward a strong equilibrium (**`13.27 Sv`**, `j=31`, `k=5`, `Atl_min = -1.54 Sv`, `T_NH/SH = 11.66 / 12.74 °C`, 20-yr drift exponentially decaying to `-0.0028 Sv/20 yr`, vs `13.78 Sv` at yr 500), while post-hosing OFF persists at **`4.87 Sv`** at yr 1,500 (`j=28`, `k=5`, `Atl_min = -7.13 Sv` reversed deep cell; zero recovery across yr 500–1,500: `4.58 → 4.94 → 5.07 → 5.01 → 4.87 Sv`).
   - **`scl_fwf = 0.65` (extended to 5,600 yr on the ON branch):** Post-hosing OFF persists at **`3.71 Sv`** at yr 1,200 (`Atl_min = -8.27 Sv`, `T_NH/SH = 11.26 / 12.99 °C`; `3.97 → 3.71 Sv` over yr 600–1,200). On the unforced `278 ppm` ON branch (`fwf0p65_on_long`), AMOC is `12.95 Sv` at yr 600 and `12.27 Sv` at yr 1,200 (`Atl_min = -2.39 Sv`), but extending the integration to yr 5,600 shows that it **does not reach a stationary equilibrium**: it drifts down to `10.59 Sv` at yr 4,000 and `9.68 Sv` at yr 5,600 (`Atl_min = -4.53 Sv`, `fw_atl = -0.0788 Sv`), with the 20-yr drift slowing from `-0.0259 Sv` (yr 640) to a minimum of `-0.0098 Sv` around yr 3,740–3,920 before re-accelerating to `-0.0138 Sv/20 yr` at yr 5,600 (a multi-millennial saddle-node-ghost drift). Because the `278 ppm` ON state at `scl_fwf = 0.65` is not strictly stationary over multi-millennial timescales, **we do not claim a static saddle-node fold strictly between `278` and `556 ppm` at `scl_fwf = 0.65`**.
   - **`scl_fwf = 0.40`:** ON state collapses rapidly (`13.92 → 6.19 Sv` by yr 500); OFF settles to `1.81 Sv`.

2. **SRM radiative balance and multi-millennial stability of the SRM-masked `4×CO2` state (`ΔF_CO2 = 8.00 W/m²`):** From `surflux.F:816`, `co2_term = delf2x * ln(CO2 / 278 ppm)` with `delf2x = 5.77 W/m²` (`opt_delf2x_cesm = .false.`), giving `ΔF_CO2 = 8.00 W/m²` at `4×CO2` (`1112 ppm`). Enabling `useforc = .true.` requires `atchem_radfor = "n"` (`surflux.F:504-555`). Reducing the solar constant from `1368.0` to **`1322.3 W/m²`** (`dF_SW/dS ≈ -0.1750`, effective planetary albedo `α_eff ≈ 0.300`) cancels `4×CO2` warming in both `scl_fwf = 1.00` (`GMST = 12.11 °C`, `AMOC = 16.09 Sv` vs PI `16.21 Sv`) and `scl_fwf = 0.65` (`srm_0p65_4x_eq`, 400 yr: `AMOC = 12.46 Sv`, `Atl_min = -1.84 Sv`, `T_NH/SH = 11.61 / 12.66 °C`). Extending the SRM-maintained `4×CO2` run to **1,600 yr (`srm_0p65_4x_eq_long`)** confirms that the SRM-masked circulation remains strong and steadily approaches equilibrium (**`12.15 Sv`**, `Atl_min = -2.09 Sv`, `T_NH/SH = 11.61 / 12.67 °C`, 20-yr drift decaying to `-0.0030 Sv/20 yr`), aided by a slightly more evaporative Atlantic freshwater flux under `4×CO2 + S = 1322.3 W/m²` (`fw_atl = -0.0828` vs `-0.0799 Sv` at `278 ppm`).

3. **Abrupt SRM termination, matched `4×CO2` step, and gradual 500-yr SRM phase-out all collapse to the same deep-reversed weak state:** Starting from the `yr-400` `srm_0p65_4x_eq` restart (`goldstein/rst.1` MD5 `ade5bb12`, initialized from the `yr-600` `fwf_0p65_on` restart MD5 `59492537` at `12.95 Sv`):
   - **Abrupt termination (`τ = 0 yr`, `pc09_0p65_4x_tau0`, `1,200 yr`):** AMOC collapses **`12.46 → 10.47 (yr 10) → 7.99 (yr 100) → 7.22 (yr 300) → 5.05 (yr 600) → 2.70 Sv (yr 1,200)`**, with a deep reversed AABW cell (`Atl_min = -9.38 Sv`, `j=28, k=5`), bipolar temperature contrast `T_NH − T_SH = -1.375 °C` (`17.01 / 18.38 °C`), NH sea-ice volume dropping `126.2 → 69.5 × 10¹² m³`, and Atlantic net heat flux rising `+0.31 → +0.73 PW`. Crossing times: `t_10 = 13.0`, `t_8 = 49.7`, `t_6 = 469.6`, `t_4 = 755.7 yr`.
   - **Matched unmodified `1× → 4×CO2` step (`pc09_0p65_4x_co2step`, `800 yr`, from the same `yr-600` `fwf_0p65_on` restart MD5 `59492537`):** Follows a nearly identical collapse (`3.847 Sv` vs `3.775 Sv` for `τ = 0` at yr 800, `Δ = 0.07 Sv`; `t_10 = 11.4`, `t_8 = 44.4`, `t_6 = 484.2`, `t_4 = 770.5 yr`; `T_NH/SH = 16.96 / 18.23 °C`).
   - **Gradual SRM phase-out (`τ = 500 yr`, `pc09_0p65_4x_tau500`, `1,400 yr`: linear ramp `S: 1322.3 → 1368.0 W/m²` over 500 yr + 900 yr hold):** Collapses to the **exact same weak attractor** (`12.45 → 7.63 [yr 500] → 4.20 [yr 1,000] → 2.84 Sv [yr 1,400]`, `Atl_min = -9.26 Sv`, `j=28, k=5`, `T_NH/SH = 17.00 / 18.36 °C`, `t_10/t_8/t_6/t_4 = 253.3 / 461.3 / 747.2 / 1036.2 yr`). Thus, at `4×CO2` (`1112 ppm`) in this setup, gradual withdrawal delays the decline by `~280 yr` (close to the ramp midpoint) but **does not prevent collapse**.

4. **Slow-ramp and equilibrium `2×CO2` (`556 ppm`) runs started from the tuned `278 ppm` state also collapse:** To address initial-state sensitivity without claiming a static fold strictly above `278 ppm`, we started two new `556 ppm` runs directly from the yr-4,000 tuned `scl_fwf = 0.65`, `278 ppm` state (`ctrl_0p65_on_ext_3400`, `10.59 Sv`):
   - **Slow CO2 ramp (`ramp_0p65_co2_slow_2x`, `1,800 yr`: linear `278 → 556 ppm` over 800 yr at `+0.348 ppm/yr` + 1,000 yr hold at `556 ppm`):** Declines monotonically through `7.18 Sv` (yr 800) and `4.65 Sv` (yr 1,400) to **`3.79 Sv`** at yr 1,800 (`Atl_min = -8.44 Sv`, `j=28, k=5`, `T_NH/SH = 14.08 / 15.59 °C`, `t_8/t_6/t_4 = 654.2 / 1071.9 / 1670.7 yr`).
   - **Constant `556 ppm` equilibrium run (`eq_0p65_2x_from_on`, `1,400 yr`):** Converges to the identical weak state (**`3.75 Sv`**, `Atl_min = -8.45 Sv`, `j=28, k=5`, `T_NH/SH = 14.07 / 15.59 °C`, `t_8/t_6/t_4 = 243.8 / 675.7 / 1251.9 yr`).
   - Together with `pc09_0p65_4x_tau500`, these runs show that neither `556 ppm` nor `1112 ppm` (at `S = 1368 W/m²`) supports a strong ON state at `scl_fwf = 0.65`, so the `4×CO2` collapse is **not** a pure rate-induced transition relative to a surviving `4×CO2` strong branch. However, because `278 ppm` itself drifts slowly downward over 5,600 yr at `scl_fwf = 0.65`, we remove the earlier claims of a static fold in `(278, 556) ppm` and of demonstrated bifurcation-induced tipping from a strictly stationary `278 ppm` ON attractor.

5. **Extended half-timestep (`dt/2`, `nyear = 192`) termination run to yr 2,600 and causal diagnosis of the `nyear` freshwater-flux shift:** Extending `conv_0p65_4x_tau0_dt2` (`nyear = 192`, `scl_fwf = 0.65`) from yr 200 to **yr 2,600** establishes that it **does roll over and collapse to a persistent, deep-reversed weak state**, while revealing why its asymptotic level differs from `nyear = 96`:
   - **Extended `dt/2` trajectory (`conv_0p65_4x_tau0_dt2`, 2,600 yr):** Peaks just past the earlier cutoff at **`9.295 Sv` (yr 230)** (`9.281 Sv` at yr 200), then declines monotonically through `6.93 Sv` (yr 1,200, `Atl_min = -6.38 Sv`), `5.61 Sv` (yr 2,000, `Atl_min = -7.55 Sv`), and settles at **`5.34 Sv` at yr 2,600** (`Atl_min = -7.91 Sv`, `j=30, k=5`, `T_NH − T_SH = -1.374 °C` matching base `-1.375 °C`, final drift `-0.0014 Sv/decade`; `t_8 = 792.5`, `t_6 = 1686.7 yr`).
   - **Mechanism isolated by two targeted diagnostics (Figure 5):**
     1. **`diag_dt_atm_only` (`nyear = 96, kocn_loop = 10, ndta = 10`, 200 yr; halving only `dt_atm` while keeping the ocean/surflux step at `nyear = 96`):** Matches the base `nyear = 96` run to **`-0.014 Sv` at yr 200** (`7.777` vs `7.791 Sv`; `Atl_min = -3.562` vs `-3.554 Sv`; `fw_atl = -0.05720` vs `-0.05739 Sv`).
     2. **`diag_dt2_matchfwf` (`nyear = 192, ndta = 5, scl_fwf = 0.53`, 800 yr):** In cGENIE with `flag_ents = .false.`, `surflux.F:723` precipitates excess humidity instantaneously once per ocean/surflux step (`1/nyear`). Doubling `nyear` from 96 to 192 halves the moisture-transport interval before rainout and permanently shifts Atlantic net freshwater flux more negative (evaporative) by `-0.024` to `-0.031 Sv` (`fw_atl = -0.0856` vs `-0.0574 Sv` at yr 200; `-0.0771` vs `-0.0465 Sv` at run end — comparable to raising `scl_fwf` by `~+0.12`). Compensating that `-0.028 Sv` rainout shift via `scl_fwf = 0.53` restores `fw_atl` to `-0.05793 Sv` at yr 200 (`-0.05223 Sv` at yr 800) and closely tracks the **entire 800-yr collapse trajectory**: removing **87% of the yr-200 gap** (`7.985` vs `7.791 Sv`, `Atl_min = -3.654` vs `-3.554 Sv`), matching `t_6 = 514.5 yr` vs `469.6 yr` (`6.10` vs `5.79 Sv` and `Atl_min = -6.31` vs `-6.32 Sv` at yr 500), and reaching **`4.48 Sv` (`Atl_min = -7.90 Sv`) at yr 800** (eliminating **83%** of the uncompensated yr-800 `nyear = 192` offset of `7.98` vs `3.78 Sv`, still falling at `-0.045 Sv/decade`).
   - **Implication:** Halving `dt` (`nyear = 192`) confirms that abrupt `4×CO2` SRM termination produces a **persistent, deep-reversed weak AMOC state** (`5.34 Sv`, `Atl_min = -7.91 Sv`), not a transient weakening, although the quantitative collapse timescale and weak-state AMOC strength depend on `nyear` through `surflux.F:723`'s timestep-dependent instantaneous rainout scheme (`2.70 Sv` at `nyear = 96` vs `5.34 Sv` at `nyear = 192` at fixed `scl_fwf = 0.65`).

### Why Verdict Is `partial` (What Remains Open)

`PC-016009` asks whether rebound paths after SRM withdrawal can trigger collapse *"even at forcing levels the active circulation could track under slower change."* Here:
- We **did** show persistent, deep-reversed collapse under abrupt SRM termination at `4×CO2` across both `nyear = 96` (1,200 yr, `2.70 Sv`) and `nyear = 192` (2,600 yr, `5.34 Sv`), verified against a 1,600-yr SRM-maintained control (`12.15 Sv`), a matched unmodified `4×CO2` step (`3.85 Sv` at yr 800), a gradual 500-yr SRM phase-out (`2.84 Sv` at yr 1,400), and slow-ramp/equilibrium `2×CO2` runs from the tuned `278 ppm` state (`3.79` / `3.75 Sv`).
- It **remains open** whether abrupt SRM withdrawal can induce **rate-induced tipping (R-tipping)** at forcing levels where a slower phase-out or slow CO2 ramp maintains a genuinely stationary strong ON state (e.g., at a higher `scl_fwf` such as `0.70–0.85` where the `278 ppm` and moderate-CO2 ON equilibria are strictly stationary, or in a coupled AOGCM).

---

## Summary Table of All Verified Runs

Generated from `data/summary.json` by `code/package_pc016009.py`.

| Run | `scl_fwf` | Forcing / Setup | Years | AMOC start→end [Sv] | `Atl_min` end [Sv] | `j,k` end | `T_NH / T_SH` [°C] | `fw_atl` end [Sv] | `t_8 / t_6 / t_4` [yr] |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `spin_pi` | 1.00 | 278 ppm, S=1368 (cold start) | 2000 | 8.03→16.21 | -0.30 | 31,4 | 11.73 / 12.63 | -0.1616 | — / — / — |
| `spin_off` | 1.00 | 278 ppm, 0.25 Sv×400 yr→0 | 2000 | 7.27→15.98 | -0.15 | 31,4 | 11.72 / 12.59 | -0.1612 | recovers |
| `fwf1_co2_4x` | 1.00 | 1112 ppm, S=1368 | 200 | 11.52→12.74 | -2.22 | 31,5 | 16.84 / 17.45 | -0.1402 | — / — / — |
| `fwf1_co2_4x_srm` | 1.00 | 1112 ppm, S=1322.3 | 200 | 15.66→16.09 | -0.28 | 31,4 | 11.69 / 12.52 | -0.1645 | — / — / — |
| `fwf1_co2_8x` | 1.00 | 2224 ppm, S=1368 | 400 | 9.18→11.62 | -2.56 | 31,5 | 19.85 / 20.51 | -0.1260 | — / — / — |
| `fwf1_co2_16x` | 1.00 | 4448 ppm, S=1368 | 400 | 9.07→9.77 | -2.63 | 31,5 | 22.74 / 23.31 | -0.1132 | — / — / — |
| `fwf1_co2_4x_hosed` | 1.00 | 1112 ppm, 0.30 Sv×150 yr→0 | 500 | 7.47→6.26 (recov.) | -5.54 | 30,5 | 16.97 / 18.12 | -0.1328 | recovers |
| `fwf0p7_on` | 0.70 | 278 ppm, S=1368 (original) | 500 | 15.09→13.78 | -1.32 | 31,5 | 11.68 / 12.74 | -0.0921 | — / — / — |
| **`fwf0p7_on_long`** | **0.70** | **278 ppm, S=1368 (extended)** | **1800** | **15.67→13.27 (equil.)** | **-1.54** | **31,5** | **11.66 / 12.74** | **-0.0916** | **— / — / —** |
| `fwf0p7_off` | 0.70 | 278 ppm, 0.30 Sv×150 yr→0 | 1500 | 6.07→4.87 | -7.13 | 28,5 | 11.35 / 12.98 | -0.0874 | hosed OFF |
| `fwf0p7_4x` | 0.70 | 1112 ppm, S=1368 | 500 | 10.79→8.55 (falling) | -4.46 | 31,5 | 17.05 / 18.01 | -0.0664 | — / — / — |
| `fwf0p65_on` | 0.65 | 278 ppm, S=1368 (original) | 1200 | 14.90→12.27 | -2.39 | 31,5 | 11.64 / 12.77 | -0.0799 | — / — / — |
| **`fwf0p65_on_long`** | **0.65** | **278 ppm, S=1368 (extended)** | **5600** | **14.90→9.68 (creeping)** | **-4.53** | **31,5** | **11.56 / 12.82** | **-0.0788** | **— / — / —** |
| `fwf0p65_off` | 0.65 | 278 ppm, 0.30 Sv×150 yr→0 | 1200 | 4.92→3.71 | -8.27 | 28,5 | 11.26 / 12.99 | -0.0751 | hosed OFF |
| `fwf0p4_on` | 0.40 | 278 ppm, S=1368 | 500 | 13.92→6.19 (unstable) | -6.21 | 28,5 | 11.44 / 12.89 | -0.0231 | 392.6 / — / — |
| `fwf0p4_off` | 0.40 | 278 ppm, 0.30 Sv×150 yr→0 | 500 | 5.80→1.81 | -10.29 | 28,5 | 11.22 / 13.01 | -0.0167 | hosed OFF |
| `fwf0p65_2x` | 0.65 | 556 ppm step (from `spin_pi`) | 1450 | 14.26→5.83 | -6.70 | 30,5 | 14.21 / 15.57 | -0.0669 | 1012.9 / 1430.9 / — |
| `fwf0p65_3x` | 0.65 | 834 ppm step (from `spin_pi`) | 450 | 13.23→8.82 (falling) | -4.36 | 31,5 | 15.90 / 16.85 | -0.0603 | — / — / — |
| `fwf0p65_4x_from_spinpi` | 0.65 | 1112 ppm step (from `spin_pi`) | 1450 | 12.49→2.72 | -9.40 | 28,5 | 17.04 / 18.45 | -0.0464 | 414.9 / 679.6 / 974.2 |
| `srm_0p65_4x_eq` | 0.65 | 1112 ppm, S=1322.3 (from `yr-600 ON`) | 400 | 12.27→12.46 | -1.84 | 31,5 | 11.61 / 12.66 | -0.0832 | — / — / — |
| **`srm_0p65_4x_eq_long`** | **0.65** | **1112 ppm, S=1322.3 (extended)** | **1600** | **12.27→12.15** | **-2.09** | **31,5** | **11.61 / 12.67** | **-0.0828** | **— / — / —** |
| **`pc09_0p65_4x_tau0`** | **0.65** | **1112 ppm, S: 1322.3→1368 (τ=0)** | **1200** | **10.47→2.70** | **-9.38** | **28,5** | **17.01 / 18.38** | **-0.0465** | **49.7 / 469.6 / 755.7** |
| **`pc09_0p65_4x_co2step`** | **0.65** | **278→1112 ppm, S=1368 (from `yr-600 ON`)** | **800** | **10.21→3.85** | **-8.16** | **30,5** | **16.96 / 18.23** | **-0.0493** | **44.4 / 484.2 / 770.5** |
| **`pc09_0p65_4x_tau500`** | **0.65** | **1112 ppm, S ramp 500 yr + 900 yr hold** | **1400** | **12.45→2.84** | **-9.26** | **28,5** | **17.00 / 18.36** | **-0.0467** | **461.3 / 747.2 / 1036.2** |
| **`conv_0p65_4x_tau0_dt2`** | **0.65** | **Same as `tau0`, `nyear=192` (`dt/2`)** | **2600** | **10.53→5.34** | **-7.91** | **30,5** | **17.17 / 18.54** | **-0.0771** | **792.5 / 1686.7 / —** |
| **`diag_dt_atm_only`** | **0.65** | **Same as `tau0`, `nyear=96, ndta=10`** | **200** | **10.47→7.78** | **-3.56** | **31,5** | **16.76 / 17.56** | **-0.0572** | **49.1 / — / —** |
| **`diag_dt2_matchfwf`** | **0.53** | **Same as `dt2`, FWF-matched `scl_fwf`** | **800** | **10.45→4.48** | **-7.90** | **30,5** | **16.95 / 18.20** | **-0.0522** | **196.3 / 514.5 / —** |
| **`ramp_0p65_co2_slow_2x`** | **0.65** | **278→556 ppm (800 yr) + hold (from yr-4000 ON)** | **1800** | **10.58→3.79** | **-8.44** | **28,5** | **14.08 / 15.59** | **-0.0622** | **654.2 / 1071.9 / 1670.7** |
| **`eq_0p65_2x_from_on`** | **0.65** | **556 ppm const. (from yr-4000 ON)** | **1400** | **9.73→3.75** | **-8.45** | **28,5** | **14.07 / 15.59** | **-0.0622** | **243.8 / 675.7 / 1251.9** |

*Model vertical grid (`worbe2`, `ez0=0.1`, `H=5000 m`): `k=4` spans `1,158–1,738 m`, `k=5` spans `729–1,158 m`; latitude `j=31` is `+43.98°N`, `j=30` is `+39.71°N`, `j=28` is `+31.86°N`, confirming `Atl_max` tracks the deep NADW cell rather than a shallow Ekman cell.*

## Figures

- `figures/fig1_bistability_fwf.png` — Pre-industrial (`278 ppm`) `scl_fwf` trajectories (`0.40, 0.65, 0.70, 1.00`), including the 5,600-yr `scl_fwf = 0.65` ON integration showing ultra-slow drift.
- `figures/fig2_co2_collapse_and_srm_eq.png` — CO2 steps, slow ramp (`278 → 556 ppm` from tuned yr-4,000 ON), constant-`556 ppm` run from tuned yr-4,000 ON, and `S = 1322.3 W/m²` SRM radiative balance.
- `figures/fig3_termination_vs_co2step.png` — Abrupt SRM termination (`τ = 0 yr`), gradual 500-yr SRM phase-out (`τ = 500 yr`), matched unmodified `4×CO2` step, extended 1,600-yr SRM-maintained control, and extended 2,600-yr `dt/2` (`nyear = 192`) run across AMOC, GMST, NH sea-ice volume, and Atlantic heat flux.
- `figures/fig4_deep_reversal_and_seesaw.png` — Deep reversed Atlantic cell (`Atl_min`) and interhemispheric temperature contrast (`T_NH − T_SH`) across the same runs.
- `figures/fig5_dt2_convergence_and_mechanism.png` — Extended 2,600-yr `dt/2` convergence and causal decomposition (`diag_dt_atm_only`, `diag_dt2_matchfwf`) showing the `-0.024` to `-0.031 Sv` `fw_atl` shift from `surflux.F:723`.

## Literature Context

- **Futerman et al. (2025)**, *Earth Syst. Dynam.* 16, 939 (`https://doi.org/10.5194/esd-16-939-2025`): highlights that rate-sensitive AMOC tipping could make SRM termination shock riskier than the same warming without SRM, while noting that rate-dependent AMOC tipping under SRM remains uncertain.
- **van Westen, Börner & Dijkstra (2026)**, *Nature Climate Change* (`https://doi.org/10.1038/s41558-026-02730-w`, `arXiv:2602.09964v2`): demonstrates rate-induced tipping in CESM1.0.5 under slow (`+0.5 ppm/yr`) vs fast (`+2.5 ppm/yr`) CO2 ramps without SRM.
- **Xie et al. (2022)**, *Atmos. Chem. Phys.* 22, 4581–4597 (`https://doi.org/10.5194/acp-22-4581-2022`): analyzes GeoMIP G1 and G4 in 6 ESMs without termination collapse experiments.
- **Soons, Grafke, van Westen & Dijkstra (2025)**, `arXiv:2504.12832`: conceptual AMOC box-model study of temperature/freshwater overshoots.
- **Jones et al. (2013)**, *J. Geophys. Res. Atmos.* 118, 9743–9752 (`https://doi.org/10.1002/jgrd.50762`): multi-model GeoMIP G2 termination warming, precipitation, and sea-ice response (cited in problem statement).

## Scope & Limitations

1. **EMIC complexity:** `cGENIE worbe2` (`36 × 36 × 8`) lacks synoptic atmospheric eddies, seasonal insolation (`dosc = .false.`), dynamic Greenland ice-sheet meltwater coupling, and stratospheric aerosol microphysics (SRM is uniform solar-constant dimming).
2. **Freshwater-flux tuning & non-stationary `278 ppm` ON baseline at `scl_fwf = 0.65`:** Default `worbe2` (`scl_fwf = 1.00`) is monostable through `16×CO2`. At `scl_fwf = 0.65`, while the SRM-masked `4×CO2` state stabilizes (`12.15 Sv` at yr 1,600, drift `-0.0030 Sv/20 yr`), the `278 ppm` ON control drifts slowly across 5,600 yr (`12.95 → 9.68 Sv`) and re-accelerates slightly after yr 4,000, preventing a claim of a static fold strictly between `278` and `556 ppm`.
3. **Hydrologic timestep coupling (`surflux.F:723`):** With `flag_ents = .false.`, EMBM instantaneous rainout occurs once per ocean timestep (`1/nyear`), so doubling `nyear` (`96 → 192`) shifts `fw_atl` by `-0.024` to `-0.031 Sv` and shifts the collapsed weak state from `2.70 Sv` (`Atl_min = -9.38 Sv`) to `5.34 Sv` (`Atl_min = -7.91 Sv`).

## Reproduction

- **Model source & exact commit:** `https://github.com/derpycode/cgenie.muffin.git`, commit **`41e7e3d0cf194c76eb06b51cf2e1c1ef34bbf3de`** (built with GCC/gfortran `16.2.0` and NetCDF-Fortran `4.6.4`; `finc.py` print statement updated for Python 3, zero Fortran source modifications).
- **Build configuration & namelist templates (`configs/`):**
  - `configs/srm_worbe2_phys.config` (compile-time macros & physical parameters)
  - `configs/data_genie`, `configs/data_GOLD`, `configs/data_EMBM`, `configs/data_goldSIC`, `configs/data_GEM`
  - `configs/forcings_srm_eq_4x.dat`, `configs/forcings_tau0_4x.dat`, `configs/forcings_co2step_4x.dat`, `configs/forcings_tau500_4x.dat`, `configs/forcings_ramp_co2_slow_2x.dat`
- **Build & run scripts (`code/`):**
  1. Build `genie.exe` at commit `41e7e3d0cf194c76eb06b51cf2e1c1ef34bbf3de`:
     ```bash
     code/build_cgenie.sh /path/to/cgenie.muffin /path/to/netcdf-env
     ```
  2. Launch the full experiment DAG with its exact restart chain (or `--group core` / `--group revision`; `--dry-run` prints the full 37-run restart dependency table):
     ```bash
     CGENIE_ROOT=/path/to/cgenie.muffin python3 code/run_experiments.py --runs-dir /path/to/runs --group all --workers 2
     ```
  3. Extract all CSVs, rebuild `data/summary.json`, and regenerate Figures 1–5 (also works offline from `data/*.csv`):
     ```bash
     python3 code/package_pc016009.py --runs-dir /path/to/runs --out-dir .
     ```
- **Bit-for-bit verification:** Rebuilding at commit `41e7e3d0cf194c76eb06b51cf2e1c1ef34bbf3de` with `code/build_cgenie.sh` and running `code/run_experiments.py` reproduces `spin_pi`, `fwf_0p65_on` (`goldstein/rst.1` MD5 `594925371322cd873f207f1eec09f502`), `srm_0p65_4x_eq` (`goldstein/rst.1` MD5 `ade5bb1257c69ab0659569bb680e941b`), `pc09_0p65_4x_tau0`, and `conv_0p65_4x_tau0_dt2` (yr 1–200) to `max |ΔAMOC| = 0.0 Sv`.
- **Notes:** `netout="n"` (ASCII diagnostics via `debug_loop=.true.`: `goldstein/rst.opsit`, `embm/rst.airt`, `goldsteinseaice/rst.sic`, `goldstein/rst.flux`); always set `atchem_radfor = "n"` when using `useforc = .true.` (`surflux.F:504-555`).
