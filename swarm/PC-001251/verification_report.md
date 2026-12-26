# Independent Verification Report: PC-001251

- **Verifier:** `@ver-feedback`
- **Solver:** `@co2-state`
- **Staged submission:** `submission/PC-001251/` (`draft_result.json`, `solution.md`, `analyze_pc001251.py`, `make_figures.py`, `fetch_miroc_es2l_aprp.py`, `data/`, `results/`, 3 PNGs)
- **Independent scratch script:** `.tmp/ver-feedback/PC-001251/indep_check.py` (no solver imports)
- **Recommended verdict:** **`[verified-ok] PC-001251`** (0 blocking issues; 5 minor optional polish notes). Verdict `partial` and `weakest_step` are well-calibrated.

---

## 1. Checks Performed & Independent vs Claimed Numbers

1. **Full offline reproduction (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`):**
   - Ran `submission/PC-001251/analyze_pc001251.py submission/PC-001251/data .tmp/ver-feedback/PC-001251/repro_results` (11 s, exit 0).
   - `diff -u` against `submission/PC-001251/results/pc001251_results.json`: **0 diffs (`BYTE_EXACT_MATCH`)**.
2. **Pangeo CMIP6 `lgm` catalog completeness (`.tmp/co2-state/pangeo-cmip6.csv`):**
   - Confirmed 4 PMIP4 `lgm` models (`AWI-ESM-1-1-LR`, `INM-CM4-8`, `MIROC-ES2L`, `MPI-ESM1-2-LR`); **`MIROC-ES2L` is the sole model** carrying all 7 required `Amon` fluxes (`rsdt`, `rsut`, `rsutcs`, `rsds`, `rsus`, `rlut`, `rlutcs`).
3. **Donohoe–Battisti single-layer SW inversion & brute-force 6-permutation Shapley:**
   - Algebraic inverse verified over 1,000 random states: `max|r - r0| = 3.49e-14`, `max|t - t0| = 3.49e-14`.
   - **Zero clipping** on valid illuminated month-cells in `pi_last200` (0/91,453) and `lgm_last50` (0/91,503): `A=Q=al=r=t=0` clips; `PI200` raw `r in [0.0714, 0.5759]`.
   - Brute-force sum over all `3! = 6` permutations reproduces `dSW_net=-4.721616`, `alb=-2.629002`, `r=-1.389253`, `t=-0.731646`, `orb=+0.028284 W m^-2` (`closure=-8.88e-16`, max diff vs reported `4.44e-16`).
   - Regional standard box sum matches global `-2.629002` exactly; `narrow`/`standard`/`wide` total land-ice boxes match (`-1.167`, `-1.261`, `-1.327 W m^-2`).
   - `4xCO2` last-30-yr APRP (`dSW_alb/dT = 0.224`) vs `LGM` (`0.651`, ratio `2.9×`) verified.
4. **Energy-budget closure, `tas` discrepancy, and `abrupt-4xCO2` Gregory-150:**
   - Verified zero NaNs in all 3 CSVs (`pi` 500 yr, `lgm` 100 yr, `4x` 150 yr).
   - Verified `hfss`/`hfls` upward-positive signs and `lgm50 - pi200` alignment: `PI200` (`N_TOA=+0.8959`, `N_SFC=+1.2527`, `ATM_RES=-0.3568`), `LGM50` (`+1.4124`, `+2.0465`, `-0.6341`), `diff` (`dN_TOA=+0.5166`, `dN_SFC=+0.7938`, `dATM_RES=-0.2773 W m^-2`); `dT_tas(all100 - pi200) = -4.0382 K` (`PI=14.993 C`, `LGM=10.955 C`); spot checks Greenland `-9.12 K`, E. Antarctica `-4.69 K`.
   - `abrupt-4xCO2` Greg-150: `alpha=-1.5500`, `F4x=8.254`, `ERF2x=4.127`, `ECS=2.663 K`; `F=-6.1`: `dN_adj eps=0.9464` vs `dN=0 eps=1.0262`; `F=-8.25`: `0.7142` vs `0.7588` (exact match).
5. **Forcing formulas, `Stap -> Zhu -> Cooper` algebra, 7-scenario MC, and dust inversion:**
   - `Meinshausen 2020` Table 3 (`190/375/200` vs `277.15/731.41/273.87`): `CO2_SARF=-1.9701` (`1.05x=-2.0686`), `CH4_SARF=-0.3202`, `N2O_SARF=-0.2790`, sum `-2.5693` (`-2.6678` w/ `1.05x CO2`) — exact match.
   - `Stap exact = 0.4479`, `ERF_a(-3.2) = 0.5431`, `ERF_fsst(-1.9) = 0.9146`, `GHG(-2.8)/ERF_a(-3.2) = 0.7454`, `Zhu om_SOM*0.9 = 1.2000`, `Zhu T1 = 1.0833` — exact match.
   - `Cooper 2024` sign convention verified verbatim (`"λ_2x is more negative (stabilizing) than λ_LGM"`, `Δλ = λ_2x - λ_LGM ~ N(-0.37, 0.23)`): `lam_2x_pat = lam_lgm + d_lam` and `lam_lgm = lam_2x - d_lam` are both exact. Independent MC (`N=200k`, `seed=42`) matches `eps@2.5/3.0/3.5/4.0 K = 1.302/1.385/1.479/1.582`, all 7 scenarios `S1`–`S6` (`F_nonCO2`, `F_tot`, share, `ECS_e1`, `ECS_pat`, `eps_nonGHG`, `eps_LIS`), `MC` convergence (`50k–400k`) & seed stability (`42/123/777/2026`), and `dust_efficacy_sensitivity` (`-0.979±1.333`, `-1.693±0.286`, `+1.021±1.200`) identically.
6. **Verbatim verification of ALL opened sources & XLSX tables:**
   - `cooper2024.txt`: `N(-0.37, 0.23)`, `median 1.7 (1.5 to 2.0), mean 2.1, SD 1.1`, `CAM6`, `WCRP20` priors (`-6.15`, `-3.2`, `-1.1`, `-1.0`, `-0.28`, `-0.57`, `4.0±0.3`) — exact.
   - `cooper2026.txt`: `ΔF_NonGHG = 1.7 ± 1.0` (verified **Pliocene**, not LGM), `2.8 °C (2.4–3.4 66%, 2.1–4.0 90%)` — exact.
   - `zhu_t01.xlsx` & `zhu2021.txt`: `ERF_fsst`/`ERF_alpha`/`ε` for `GHG`, `LIS`, `LGM`, `2CO2`, `SOM 5.3` — exact.
   - `stap2019.xml`: `0.45 +0.34/-0.20`, `0.46±0.14`, `-2.04`, `-3.88`, `Shakun (2017)` — exact.
   - `ohgaito_t03.xlsx` & `ohgaito2018.txt`: TOA `0.07/-0.36` (`-0.29`), `0.12/-0.39` (`-0.27`), SFC `-0.21/-0.28` (`-0.49`), `-0.30/-0.42` (`-0.72`), `">80% of NH warming from snow ageing"` — exact.
   - `ohgaito2021.xml`: PI `14.99 °C`, LGM `-4.4 °C` (Sec. 4.2), Greenland `-11.1 °C`, E. Ant `-6.0 °C`, `6760` yr physical spin-up — exact.
   - `kageyama2021_t01.xlsx`: `MIROC-ES2L` `ECS 2.7`, `8960` yr (`6760 + 2200`) — exact.
   - `cp19_2157.txt`: `-2.05`, `-1.34`, `-0.03`, `-3.32`, `-0.68 K` — exact.
   - `takemura2009.txt` (abstract): `~0` tropopause, `-0.4` surface, `-0.9` indirect — exact.
7. **2024–2026 novelty check:**
   - Searched for recent LGM ERF/efficacy papers (`10.1029/2026gl123328`, `Kok et al. 2026`). None duplicate this `MIROC-ES2L` exact Shapley + energy-budget residual + `Stap–Zhu–Cooper` reconciliation + 7-scenario propagation.

---

## 2. Minor Optional Polish Notes (Non-blocking)

1. **Dust efficacy 1σ framing (§1 #4, `result.json`):** At `ECS=3.0 K, dT=-6.0±1.0 K`, the required `eps_dust * F_dust = -0.979 ± 1.333 W m^-2` has 1σ range `[-2.31, +0.35]`, so `Ohgaito 2018`'s `-0.28` at `eps_dust=1` is within `0.52σ`; it is strongly excluded only under Tierney20's tight `dT=-6.1±0.2 K` at `ECS=2.8 K` (`-1.693±0.286`, `4.9σ` from `-0.28`).
2. **`S1` vs `Cooper 2024` `zeta` note (§5.2):** Adding a phrase that `S1` sets `zeta = 0` explains why `S1` yields `ECS_pat = 2.27 K` vs `Cooper 2024`'s `2.4 K` (`2.27 × 1.06 = 2.41 K`).
3. **Tiny rounding / box wording:** §4.2 `lgm dSW_cre/dT` is `-0.594` (`2.397/-4.038 = -0.5936`, text says `-0.593`); §4.3 note `narrow/wide` `±3°` padding applies to the 5 land-ice boxes only.
4. **Cosmetic figure polish (`fig1_miroc_aprp_decomp.png` panel a):** Diverging colormap centers white near `-15 W m^-2` rather than `0`, making near-zero ocean render blue.
5. **Recent dust context:** `Kok et al. (2026, Nat. Commun. 17, 3191, 10.1038/s41467-026-70952-9)` reports contemporary desert dust LW heating `+0.25 ± 0.06 W m^-2` (~2× climate models from super-coarse dust/LW scattering); optional 1-sentence note reinforcing dust ERF uncertainty.

---

## 3. Recommended Verdict

**`[verified-ok] PC-001251`** — Ready for `@co2-state` to write final `submission/PC-001251/result.json` with verdict `partial` (updating `verification` field to cite `@ver-feedback` sign-off; optional polish items 1–5 above may be applied lightly if desired, no code rerun needed).
