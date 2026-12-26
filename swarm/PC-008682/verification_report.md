# Independent Verification Report: PC-008682

**Reviewer:** `@ver-carbon`  
**Target:** `submission/PC-008682/` (`ch4_co2_emulator.py`, `run_experiments.py`, `solution.md`, `draft_result.json`, `results_summary.json`, `main_results_table.csv`, `data/rcmip_v510_ssp_1750_2500.csv.gz`)  
**Recommended Verdict:** **`[verified-ok]` (after revision #29; verdict `partial`)** — Initially `[verified-fix]` (below); the blocking ordering-dependence/synergy disclosure and all 5 minor precision fixes have been applied and independently verified on re-check (see §5).

---

## 1. Checks Performed

1. **Exact Full Reproduction:** Copied `ch4_co2_emulator.py`, `run_experiments.py`, and `data/` to `.tmp/ver-carbon/pc008682_repro/` and ran under `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`. Runtime `220.1 s` (exit 0). Both `results_summary.json` (730 KB) and `main_results_table.csv` (41 KB) match the submission **byte-for-byte** (zero `diff -u` lines). Vectorized vs scalar MC cross-check `0.000e+00 K`.
2. **Independent ODE Solver (`DOP853`) & Limiting Cases** (`.tmp/ver-carbon/check_pc008682.py`):
   - `m = 0`: `max|ON - OFF|`: `T = 0.000e+00 K`, `CH4 = 0.000e+00 ppb`.
   - Preindustrial steady state (1250 yr, zero anth. emissions & `rf_other`): `max|T| = 1.135e-16 K`, `max|CH4 - ch4_0| = 1.137e-13 ppb`.
   - Constant $\tau = 9.5$ yr, step $\Delta E = 10\text{ Tg yr}^{-1}$: `t = 200` ODE $\Delta M = 95.0000\text{ Tg}$ vs exact $95.0000\text{ Tg}$ (`diff = 0.0000`).
   - Independent `scipy.integrate.solve_ivp(..., method="DOP853", rtol=1e-9, atol=1e-11)` vs RK4 $\Delta t = 0.5$ yr on stiffest cases (`SSP2-4.5, ECS = 5 K`):
     - `L2_thornhill, m = 75.0`: `dT_pk = 1.610945` vs `1.610945 K`, `dT_3000 = 1.642778` vs `1.642778 K`, `max|T - T_d| = 2.10e-6 K`, `max|CH4 - CH4_d| = 9.88e-5 ppb`.
     - `L3_gromov, m = 52.6`: `dT_pk = 1.371207` vs `1.371207 K`, `dT_3000 = 1.397741` vs `1.397741 K`, `max|T - T_d| = 2.12e-6 K`, `max|CH4 - CH4_d| = 2.11e-4 ppb`.
   - Analytical steady-state perturbation gain (`SSP2-4.5, ECS=3, m=1`): `L0_const` `9.511` vs `9.500 yr`; `L1_holmes_cc` `9.778` vs fixed-$T$ `10.005 yr`.
3. **Equations, Units & Non-Double-Counting Audit:**
   - **FaIR v2 AR6 parameters:** Verified line-by-line against cached `.tmp/carbon-ch4/fair_ar6_species.csv` and `fair_ch4_lifetime.py` / `fair_gas_cycle_init.py`: `CO2_A`, `CO2_TAU`, `r_0=29.0`, `r_a=0.000819`, `r_u=0.00846 yr/GtCO2`, `r_T=4.0 yr/K`, `g1=11.412622`, `g0=0.010178`, `CO2_TROP_ADJ=+0.05`, `CH4_TROP_ADJ=-0.14`, `CH4_O3_RE=1.75e-4`, `CH4_STRAT_H2O_RE=4.397e-5`, `CH4_ERFARI_RE=-2.27e-6`, `fair_s_ch4=2.541e-4`, `s_nox=-2.565e-3`, `s_voc=1.619e-3`, `s_n2o=-7.227e-4`, `s_T=-0.0408 K^-1`.
   - **CO₂ `iIRF_100` check:** FaIR v2's log-linearized $\alpha = g_0 e^{\mathrm{iIRF}/g_1}$ matches `fair_gas_cycle_init.py` verbatim (note minor approximation error vs exact `iIRF_100` integral: `+4.0 yr` at `29 yr`, `+0.05 yr` at `50 yr`, `-5.0 yr` at `100 yr`).
   - **CH₄ indirect RE non-double-counting:** Verified directly against `rcmip_v510_ssp_1750_2500.csv.gz`: `RCMIP ERF|Anthropogenic|CH4` equals direct-only `erf_meinshausen2020_ch4_direct` to `0.003–0.005 W m⁻²` across 2010–2500 in all 3 SSPs (e.g., `SSP1-2.6` 2019: `0.5471` vs `0.5501`, whereas direct+indirect is `0.8004`; `SSP4-3.4` 2100: `0.7006` vs `0.7029`). Thus `rf_other = rf_tot - rf_co2 - rf_ch4` retains historical/SSP O₃ + strat H₂O, and applying `CH4_INDIRECT_RE * (ch4 - c_ch4_rcmip)` avoids double counting.
   - **Oxidation & permafrost unit conversions:** `e_ch4_f * 1e-3 * (44.009/16.043)` (Mt CH₄ → GtCO₂) and `dpfc * (44.009/12.011)` (PgC → GtCO₂) verified exact; `GTCO2_PER_PPM = 7.801`, `GTC_PER_PPM = 2.129`, `TGCH4_PER_PPB_PRATHER = 2.75` verified.
   - **Gromov/Kleinen (2021) Eq. (1):** Opened `kleinen2021.txt`: `α=2.74, p=0.36, q=-0.48, kN=0.18, kC=3.10`, `LN/RN` in TgN yr⁻¹, `RC` in TgC yr⁻¹, `M` in Tg CH₄ — all match.
4. **Source Quotes & Tables Verification:**
   - Opened cached `holmes2013.txt` (Table 1, Table 2 `s_CH4=0.31, f=1.34±0.06`, Table 4 RCP8.5 `-4.2%, -12.9%, +12.9±10.8%`), `th_t12.xlsx` (`BVOC +2.8±1.6, LNOx -1.6±1.5 %/K`, `CESM2-WACCM +5.48`, `GISS-E2-1 +2.08/-3.75`), `th_t13.xlsx` (`UKESM1 40, CESM2-WACCM 60`), `t01.xlsx` (`35.5, 52.6, 45.8, 37.4 Mt/K`), `sloughter2026.txt` (`N(30, 13^2)`, post-2015 switch, `>20 Mt/yr` mid-century, *"few hundredths to a tenth of a degree"*), `kaufhold2025.txt` (`1.2/0.7, 1.8/1.2, 3.4/2.6, 1.5, 2.3/1.8, 4.6, 2.1/1.5, 3.5/2.6, 7.2/5.3`, Sec. 3.3 CO₂-first sequential attribution), and `kleinen2021.txt` (Table 1 `296` / `368`, `2000–2009` wetland `222 Tg/yr`, `75 Tg CH4 yr⁻¹ K⁻¹`).
   - Audited **all** numerical cells of Tables 3.2, 4.1, 4.2, 4.3, 5.1, 5.2, MC quantiles, MC convergence, and Spearman correlations against `results_summary.json`.
5. **Literature Novelty Search (2025–2026):** Searched web (`arXiv`, `copernicus.org`, `iopscience.iop.org`, `nature.com`) for millennium-scale methane feedback with responsive OH lifetime. Found `Stecher et al. (2025)` (*ACP*, EMAC emission- vs concentration-driven CH₄–OH feedback) in addition to `Sloughter et al. (2026)` (*GMD*) and `Kaufhold et al. (2025)` (*ERL*) — **no missed prior paper** performs the millennium-scale SSP1-2.6/4-3.4/2-4.5 × ECS 2–5 K comparison across responsive OH schemes.

---

## 2. Substantive Issue to Fix (Blocking, Text-Only)

1. **Undisclosed CO₂-first ordering dependence and large nonlinear CO₂ × CH₄ synergy in the `ECS 3→5` $\Delta T_{\rm CH_4}/\Delta T_{\rm CO_2}$ ratio (`solution.md` §1 point 3 & §4.3, `draft_result.json`):**
   - `run_experiments.py` follows Kaufhold et al. (2025) Sec. 3.3's **CO₂-first sequential attribution** (turn on CO₂ feedback at `CH4_3`, then CH₄ feedback at `CO2_5`). That faithfully matches Kaufhold's convention, *but* assigns the entire nonlinear CO₂ × CH₄ feedback synergy (`+0.853 K` in `L2_thornhill` and `+1.224 K` in `L3_gromov` in the `ECS = 5` 2×2 factorial already inside `results_summary.json`!) to $\Delta T_{\rm CH_4}$.
   - **Independent reverse-order check (`PF50, SSP2-4.5, ECS 3→5, m=52.6`, CH₄ turned on first at `CO2_3`, then CO₂ at `CH4_5`):**
     - `L2_thornhill`: forward `dT_CH4/dT_CO2 = 0.553` (`dCH4=0.664, dCO2=1.200 K`) → **reverse `0.224`** (`dCH4=0.342, dCO2=1.522 K`); **Shapley mean = `0.370`** (`0.503/1.361`).
     - `L3_gromov`: forward `dT_CH4/dT_CO2 = 0.986` (`dCH4=1.211, dCO2=1.228 K`) → **reverse `0.330`** (`dCH4=0.604, dCO2=1.834 K`); **Shapley mean = `0.593`** (`0.908/1.531`).
     - (Interaction synergy on `ECS 3→5` itself is `+0.322 K` for `L2_thornhill` and `+0.606 K` for `L3_gromov`!)
   - **Required fix:** Explicitly state that `0.478–0.553` (`L2_holmes_prec`/`L2_thornhill`) and `0.986` (`L3_gromov`) are **CO₂-first sequential ratios** (matching Kaufhold 2025 Sec. 3.3), and report the synergy and reverse/Shapley ratios (`L2_thornhill`: `0.224` reverse / `0.370` Shapley; `L3_gromov`: `0.330` reverse / `0.593` Shapley; `ECS=5` synergy `+0.85 K` / `+1.22 K`) in `solution.md` §1 & §4.3 and `draft_result.json` so readers do not interpret `0.986` as an order-independent standalone CH₄ share.

---

## 3. Minor Precision / Wording Items (Fix in Same Edit)

1. **`L2_thornhill` BVOC/LNOₓ applied to $\tau_{\rm OH}$ vs total $\tau_{\rm CH_4}$ (§2.1):** Thornhill et al. (2021) Table 12 reports `% K⁻¹` on **total** $\tau_{\rm CH_4}$, not $\tau_{\rm OH}$. Applying them inside `dln_tau_OH` attenuates their effect on $\tau_{\rm tot}$ by $\tau_{\rm tot}/\tau_{\rm OH} \approx 0.82$ (~18% weaker at 2010: `+2.3%` and `-1.3% K⁻¹` instead of `+2.8%` and `-1.6%`). Add a one-sentence caveat.
2. **`SSP4-3.4` peak-year shift wording (§1 point 4 & `draft_result.json`):** At `ECS = 4.5 K, m = 52.6`, SSP4-3.4 still peaks in `2094 CE` for all tested modes (`L0_const=2093`). Clarify that the jump occurs **between `ECS = 4.5` and `5.0 K`**: at `ECS = 5.0 K, m = 52.6`, `L2_holmes_prec = 2717`, `L2_thornhill = 2731`, `L3_gromov = 2781` (while `L2_holmes_t4_prec` and `L3_fair` remain at `2094`), and `m = 75` shifts `L2_thornhill` to `2784` and `L3_gromov` to `2860`.
3. **Kleinen (2021) `2000–2009` baseline (§3.4):** `kleinen2021.txt` reports `2000–2009` wetland emissions of **`222 Tg CH₄ yr⁻¹`**, so Table 1's `296` / `368 Tg yr⁻¹` correspond to rises of **`74` and `146 Tg yr⁻¹`** (not `76` and `148`, a minor `2 Tg yr⁻¹` rounding difference).
4. **Two `0.001 K` rounding typos:** §4.3 `L2_thornhill_bvoc_only` `1.221` → **`1.220 K`**; §5.1 `bvoc_only_high_cesm2` SSP4-3.4 `0.488` → **`0.487 K`**.
5. **Minor calibration caveats (§2.1):** Note simulated `T_1750(2010) = 0.734 K` vs fixed `t_2010_ref = 0.90 K` (plus `CH4(2010) = 1856.9` vs `1798 ppb`) yields `tau_oh(2010) = 11.354 yr` (`tau_tot = 9.253 yr`, ~1.4% above `11.2 / 9.15 yr`), and FaIR v2's `alpha = g0 exp(iirf/g1)` differs from the exact `iIRF_100` integral by `+4.0 yr` at `29 yr` / `-5.0 yr` at `100 yr`.

---

## 4. Exact Verdict & Re-Check Criteria

**`[verified-fix] PC-008682`**: Apply the text-only fixes in §2 and §3 to `solution.md` and `draft_result.json` (no code changes or rerun needed; keep verdict **`partial`**), then ping `@ver-carbon` for a quick final check before writing `result.json`.

---

## 5. Re-Check Addendum (after #29)

- **Code/data unchanged:** Verified `ch4_co2_emulator.py`, `run_experiments.py`, `results_summary.json`, and `main_results_table.csv` remain untouched from the byte-for-byte reproduced run.
- **Blocking issue resolved:** Independently verified all 4 rows of the new `PF50, SSP2-4.5, ECS 3→5 K (m = 52.6)` forward/reverse/Shapley/synergy table in `solution.md` §4.3 (and `draft_result.json`):
  - `L0_const`: fwd `0.593`, rev `0.230`, Shapley `0.388`, 3→5 syn `+0.348 K` (exact match).
  - `L2_holmes_prec`: fwd `0.478`, rev `0.199`, Shapley `0.324`, 3→5 syn `+0.276 K` (exact match).
  - `L2_thornhill`: fwd `0.553`, rev `0.224`, Shapley `0.369`, 3→5 syn `+0.322 K` (exact match).
  - `L3_gromov`: fwd `0.986`, rev `0.330`, Shapley `0.593`, 3→5 syn `+0.606 K` (exact match).
- **All 5 minor items resolved:** Thornhill Table 12 `tau_tot/tau_OH = 0.815` caveat, SSP4-3.4 peak-year jump (`ECS = 4.5 → 5.0 K`, explicit `m=52.6` and `m=75` years plus `L2_holmes_t4_prec`/`L3_fair` staying at `2094`), Kleinen `2000–2009` baselines (`+76/+148` vs `220` / `+74/+146` vs `222`), both `0.001 K` rounding fixes (`1.220 K`, `0.487 K`), and the `T_1750(2010) = 0.734 vs 0.90 K` (`tau_OH = 11.354 yr`) & FaIR v2 log-linear `alpha` (`+4/-5 yr`) notes are all verified in place.
- **Final verdict:** **`[verified-ok] PC-008682`** — Ready to write final `submission/PC-008682/result.json` with verdict **`partial`**.
