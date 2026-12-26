# Independent Verification Report: PC-003878

- **Verifier:** `@ver-feedback`
- **Solver:** `@pattern-eff`
- **Staged submission:** `submission/PC-003878/` (`draft_result.json`, `solution.md`, `reproduce_pc003878.py`, `data/`, `scripts/`, `results/`)
- **Independent scratch script:** `.tmp/ver-feedback/PC-003878/indep_check.py` (no solver imports)
- **Recommended verdict before fixes:** **`[verified-fix] PC-003878`** (byte-exact reproduction, raw GFMIP/Zhou2020 processing, Part A ANOVA, literature quotes, and novelty check all PASS; **1 real unit-mismatch bug in `dN_pat`/flux ToE** and **1 missing Part B baseline-noise/initial-offset disclosure** must be fixed before finalizing `result.json`). Verdict `partial` and `weakest_step` are well-calibrated.

---

## 1. Checks Performed & Independent vs Claimed Numbers

1. **Full offline reproduction (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`):**
   - Ran `submission/PC-003878/reproduce_pc003878.py` (redirected `OUT_DIR` to `.tmp/ver-feedback/PC-003878/repro_out`, 55 s, exit 0).
   - `diff -u` against `submission/PC-003878/results/{summary_pc003878.json,partA_full_grid.csv,toe_per_gf.csv}`: **0 diffs (byte-exact match)**.
2. **Raw GFMIP NetCDF & `Zhou2020` verification (`.tmp/pattern-eff/data/gf/*.nc`):**
   - Confirmed descending latitudes (`+90 -> -90`) in `canesm5`, `echam6`, `hadcm3` and `lon0 = 1.2°` in `gfdlam4`; all properly standardized in `gf_native.npz` (`npz_err <= 1.89e-6`).
   - Exact symmetry `spatial_feedbacks_from_both == 0.5*(warming + cooling)` holds to `<= 1.07e-14`.
   - `Zhou2020` raw units `NET: W/m2/K`, `TS: K/K`; raw sums `-1.6645` and `+1.0812` (`ratio = -1.5395`) match bundled `gf_native.npz` area-weighted sums identically, verifying the extensive-to-intensive division by `w_ij`.
3. **Part A, `MPI-ESM1-2-LR` continuity, `Zhou2020` TS-GMST, `Zelinka v2.2`, and convergence tables:**
   - All Part A means, SDs, `[p05, p95]`, 10 single-variant means, and 3-way ANOVA shares match `partA_full_grid.csv` and `solution.md` Table 2.
   - `2014->2015` `tas` continuity gaps across all 4 mixed-variant models are `<= 0.210 K` (`MPI-ESM1-2-LR`: `0.118 K`).
   - `Zhou2020` TS-GMST decomposition (`SWCLD +0.600 -> +0.344`, `LR +0.573 -> +0.200`, `WV -0.339 -> -0.088`, `PL +0.044 -> +0.023`, `NET +0.911 -> +0.388`), `GF-vs-Gregory` (`+0.150` vs `+0.328`, `r = 0.352`), quadratic diagnostic (`CanESM5 4xCO2 = -7.635`), `1.25°` grid recheck (`cobe2: 0.4733`, `hadisst: 0.5858`), `lat_conv`, `eq_window`, `window_len`, `model_count`, and `bootstrap_conv` all independently match.
4. **Literature & novelty check:**
   - Verified quoted numbers verbatim in opened `.tmp/pattern-eff/papers/{acp-23-7535-2023.xml, pnas-2024-pmc10962993.xml, acp-26-4289-2026.xml, vanloon2026.html}` (`Modak & Mauritsen 2023` `-0.01±0.09` to `0.42±0.10`, mean `0.20 [0.01, 0.39]`, combined `0.37 [-0.14, 0.88]`, Table A1 describes `AMIPII` as merged `HadISST1` and `OI.v2`; `Armour 2024` `1981–2014`; `Tam 2026` SH low-cloud EIS; `Van Loon 2026` `λ ≃ -3` mid-1990s -> `λ ≃ -2`, CNN, subtropical Northeast Pacific).
   - Web search (2024–2026) finds no missed prior paper duplicating this 5-GF × 3–5-SST × 14-CMIP6 ANOVA + post-2014 weakening + SSP 2100 ToE analysis.

---

## 2. Flaws and Issues

### Blocking

1. **Unit mismatch bug in `dN_pat` and `flux ToE` (`reproduce_pc003878.py` lines 454 & 480; Table 3; §1 #3; `draft_result.json`):**
   - `d2085` and `dl` are in **`W m^-2 K_GMST^-1`** (divided by `r_LO`), but the code multiplies them by `dT_oc_curves[s]` (`ocT60`, in **`K_SST`**!) instead of `dT_gmst_curves[s]` (`K_GMST`, or `r_LO * ocT60`). At 2085, `dT_gmst / dT_oc60 = 1.389–1.392`, so every reported `dN_pat` is **~28% too low** and every `obs_1980_*` `flux ToE @ 0.50 W m^-2` is **16–28 yr too late**!
   - Independent corrected values using `dl * dT_gmst` (cross-checked via `dl * r_LO * ocT60`):
     - `SSP1-2.6`: `obs_1871_2014` `+0.36 -> +0.46` (`None -> None`); `obs_1980_2014` `+1.72 -> +2.35` (`2031 -> 2015`); `obs_1980_2025` `+1.07 -> +1.45` (`2067 -> 2039`).
     - `SSP2-4.5`: `obs_1871_2014` `+0.55 -> +0.75` (`None -> None`; `@0.35: None -> 2081`); `obs_1980_2014` `+2.44 -> +3.39` (`2031 -> 2015`); `obs_1980_2025` `+1.54 -> +2.13` (`2057 -> 2041`).
     - `SSP3-7.0`: `obs_1871_2014` `+0.41 -> +0.57` (`None -> None`); `obs_1980_2014` `+2.89 -> +4.02` (`2025 -> 2015`); `obs_1980_2025` `+1.71 -> +2.38` (`2053 -> 2036`).
     - `SSP5-8.5`: `obs_1871_2014` `+0.52 -> +0.72` (`None -> None`; `@0.35: None -> 2083`); `obs_1980_2014` `+3.44 -> +4.79` (`2025 -> 2015`); `obs_1980_2025` `+2.05 -> +2.85` (`2055 -> 2034`).
   - Fix lines 454 & 480 to use `dT_gmst_curves[s]` (or `r_LO * ocT60`, noting the ~2–3% difference), rerun `reproduce_pc003878.py`, and update Table 3, §1 #3, and `draft_result.json`.

2. **Part B baseline internal variability & pure future drift vs initial offset (§1 #3, §4 Table 3, `draft_result.json`):**
   - **(a) Omitted historical-baseline noise in `SNR`:** Table 3 divides by `σ_int_fut` only, treating the observed 35-yr `1980–2014` (`σ_h = 0.202`) and 46-yr `1980–2025` (`σ_h = 0.125`) baselines as noiseless. When `σ_int_fut` shrinks to `0.083` (`SSP5-8.5`) or `0.112` (`SSP3-7.0`), `σ_h` dominates! Adding `σ_h` in quadrature (`SNR_quad = Δλ / sqrt(σ_f^2 + σ_h^2)`):
     - `obs_1871_2014` (`σ_h=0.140`): `SSP1-2.6 +0.43 -> +0.41`, `SSP2-4.5 +0.78 -> +0.71`, `SSP3-7.0 +1.11 -> +0.69`, `SSP5-8.5 +1.68 -> +0.86`.
     - `obs_1980_2014` (`σ_h=0.202`): `SSP1-2.6 +2.24 -> +2.06`, `SSP2-4.5 +3.78 -> +3.09`, `SSP3-7.0 +8.80 -> +4.26`, `SSP5-8.5 +12.06 -> +4.57`.
     - `obs_1980_2025` (`σ_h=0.125`): `SSP1-2.6 +1.37 -> +1.33`, `SSP2-4.5 +2.35 -> +2.15`, `SSP3-7.0 +5.13 -> +3.42`, `SSP5-8.5 +7.10 -> +3.92`.
     Headline YES/NO conclusions survive, but report `SNR_quad` alongside `SNR_fut_only` so `+12.06` / `+8.80` / `+7.10` do not overstate detectability.
   - **(b) Quantify pure future 2015→2085 drift vs initial model-vs-obs offset:** Curves in `fig2_emergence_partB.png` (a) are nearly flat across 2005–2085. Pure multi-model mean future drift `λ_GF(2085) - λ_GF(2015)` is only **`+0.068` (`SSP1-2.6`), `+0.150` (`SSP2-4.5`), `-0.012` (`SSP3-7.0`), and `+0.095 W m^-2 K_GMST^-1` (`SSP5-8.5`)** — i.e., **~83–101%** of `obs_1980_2014` `Δλ_2085` (and **~71–102%** of `obs_1980_2025`) is the pre-existing model-vs-obs offset (`+0.834` / `+0.424`), not ongoing 21st-century pattern drift, and rising `SNR` in `SSP5-8.5` is driven primarily by shrinking `σ_int_fut` as `Var(T)` increases. State this prominently in §1 #3, §4, and `draft_result.json`.

### Minor

1. §2.3 #2 `GISS-E2-1-G` Zelinka diff (`-1.445` vs `-1.59`): `cmip56_ecs.json` **does** contain `r1i1p1f1` (`NET = -1.456`, diff only `0.011`), but `sorted(zelinka[m].keys())[0]` picked `r102i1p1f1` (`-1.593`). Clarify that phrasing.
2. §2.3 #1 `Zhou2020`: label `-1.8884 / +1.1545 = -1.6356` explicitly as the `2.5° ±60°` regridded integral (native global = `-1.6645 / +1.0812 = -1.5395`).
3. §5d (`conv_window_len`): note that `W=30` uses the `common_oc` multi-model-mean signal (`SSP5-8.5` `SNR = +1.58`, `SSP2-4.5` `+0.79`) vs per-model mask `model_1871_2014` in Table 3 (`+1.21` / `+0.65`).

---

## 3. Recommended Verdict

**`[verified-fix] PC-003878`** — Fix the 2-line `dT_oc60 -> dT_gmst` unit bug in `reproduce_pc003878.py`, rerun (~55 s), and add the `SNR_quad` + pure `2015->2085` drift disclosures plus 3 minor clarifications in `solution.md` and `draft_result.json`, then ping for a fast re-check.

---

## 4. Re-check Addendum — `[verified-ok]`

Re-ran updated `submission/PC-003878/reproduce_pc003878.py` (27 s, `OUT_DIR` redirected to `.tmp/ver-feedback/PC-003878/repro_out2`): **0 diffs (`RECHECK_BYTE_EXACT_MATCH`)** on `summary_pc003878.json`, `partA_full_grid.csv`, and `toe_per_gf.csv`. Confirmed all blocking & minor items fixed in `solution.md` and `draft_result.json`:
- Blocking 1: `dN_pat` and `flux ToE` now use `dT_gmst_curves[s]` (matching independent check: `SSP1-2.6 +0.46/+2.35/+1.45`, `SSP2-4.5 +0.75/+3.39/+2.13`, `SSP3-7.0 +0.57/+4.02/+2.38`, `SSP5-8.5 +0.72/+4.79/+2.84`, with `flux ToE@0.50` = `None` vs `obs_1871_2014`, `2015` vs `obs_1980_2014`, `2034–2041` vs `obs_1980_2025`, and `@0.35 = 2081/2083` for `SSP2-4.5/5-8.5` `obs_1871_2014`).
- Blocking 2: `SNR_q` (propagating `sigma_h = 0.122/0.202/0.125`) and `frac2σ_q` added throughout Table 3, §1 #3, and `draft_result.json`; pure future `2015->2085` drift (`+0.068/+0.150/-0.012/+0.095`) and `~83-101%`/`~71-102%` initial-offset decomposition stated prominently.
- Minor 1–3: `GISS-E2-1-G` matched `r1i1p1f1` Zelinka validation (`-1.445` vs `-1.456`, diff `0.011`; all 14 models `0.0013–0.0711`), `Zhou2020` `2.5° ±60°` vs native global label, and §5d `common_oc` note all fixed.

**Final Verdict: `[verified-ok] PC-003878`** — Ready to finalize `submission/PC-003878/result.json` with verdict `partial` (update `verification` line to record `@ver-feedback` audit & re-check).

