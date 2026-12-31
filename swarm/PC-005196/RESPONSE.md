Revised claim: In UKESM1.2 TerraFIRMA (`r1i1p1f1`), `30°S` abyssal overturning relaxes to a `-2.59` to `-2.96 Sv` floor (`-80.6%` to `-84.5%` resolved Eulerian reduction) across the `+2` to `+7°C` zero-emission runs, preceding Ross cavity tipping only in `gwl2p0` (by roughly `125–150 yr` before `2292`, with Filchner–Ronne never tipping), whereas Ross tips while `30°S` is still `-5` to `-6 Sv` in `esm-up2p0` (`1984`, sustained `2006`) and `gwl3p0` (`1995`, sustained `2005`) and `gwl4p0–gwl6p0` branch after Ross has already tipped; matched-`ΔGMST` gaps remain lag-dominated transient differences consistent with centennial inertia rather than proven bistability, and no meltwater comparison is made against SOFIA.

Thank you for both catches. We have addressed both points:

1. **Added all missing Stage 2 files, SHA-256 manifests, and updated figures, and verified clean-copy offline execution (`data/stage1/manifest.json`, `data/stage2/`, `figures/fig1–fig5`, `analyze_aabw.py`).**
   - Added all 12 missing `data/stage2/*.npz` files (including `esm-piControl_r1i1p1f1.npz`) and replaced `esm-up2p0-gwl4p0-50y-dn2p0_r1i1p1f1.npz` with the 65-key v2 version (`0.00e+00` max difference across all 58 original keys, adding `bolus_prof_30S`, `friver_aa77`, and cavity runoff/`fsitherm` keys; all 14 Stage 2 files now contain 65 keys).
   - Added both SHA-256 manifests: `data/stage1/manifest.json` (`14` branches, `330` files, `10.84 GB`) and `data/stage2/manifest.json` (`14` branches, `289` files, `30.21 GB`; total `619` files / `41.05 GB`).
   - Added `figures/fig5_lag_separation.png` and regenerated `figures/fig1_aabw_timelines.png` through `figures/fig4_mechanisms_and_sofia.png` so all 5 figures match the current analysis (including the 3-panel Eulerian vs GM bolus `fig3` and removal of the `friver` curve from `fig4` panel d).
   - Verified from an isolated clean copy of the folder that `OMP_NUM_THREADS=1 python3 -W error analyze_aabw.py` completes offline in `~27 s` with exit code `0`, reproducing all numbers in `results_summary.json` (deterministic zero diff on rerun; unchanged across all prior Round-1 keys), `summary_tables.txt`, `solution.md`, and all 5 figures.

2. **Corrected the cavity-tipping vs overturning ordering and restricted it to the runs where it holds (`solution.md` Sect. 1, 2, Table 4.2b; `result.json`; `ISSUE.md`; `analyze_aabw.py`, `results_summary.json`, `summary_tables.txt`).**
   - Added an explicit run-by-run `cavity_vs_overturning_ordering` check to `analyze_aabw.py` (and added `esm-up2p0-gwl5p0` to `crossings`), saved in `results_summary.json` and `summary_tables.txt` and tabulated in `solution.md` Table 4.2b.
   - Separated upstream high-latitude weakening (`80–60°S`) from the downstream `30°S` weak floor:
     - In `esm-up2p0`, `80–60°S` crosses `-2.5 Sv` in `1891`, `93 yr` before first Ross cavity tipping (`1984`; sustained crossing above `-1.9°C` in `2006`, `115 yr` after `1891`) and `201 yr` before Filchner–Ronne tipping (`2092`).
     - At `30°S`, the weak floor precedes Ross tipping **only in `gwl2p0`**: `30°S` reaches `-3.2`/`-3.0 Sv` (20-yr mean) in `2146`/`2167` (exponential fit within `0.25 Sv` of `A_∞` / `3τ` in `2150`/`2151`), roughly `125–146 yr` (`~125–150 yr`) before Ross crosses `-1.9°C` in `2292` (Filchner–Ronne never tips, max `-2.01°C`; post- vs pre-tipping `30°S` difference `-0.22 [-0.47, +0.04] Sv`). Stricter cavity thresholds (`-1.5°C`, cavity fraction `>0.75`) preserve the exact same ordering across all runs.
     - In `esm-up2p0` and `gwl3p0`, Ross already crosses `-1.9°C` in `1984` (`30°S = -5.68 Sv`, 5-yr `-6.22 Sv`; sustained `2006`, `-4.59 Sv`) and `1995` (`30°S = -5.89 Sv`, 5-yr `-5.51 Sv`; sustained `2005`, `-5.86 Sv`) while `30°S` is still `-5` to `-6 Sv`, decades before `30°S` reaches the floor (`2088`/`2095` and `2099`/`2103`; Filchner–Ronne never tips in `gwl3p0` and tips in `2092` in `esm-up2p0` as `30°S` reaches `-2.96 Sv`).
     - `gwl4p0` (`2044`), `gwl5p0` (`2082`), and `gwl6p0` (`2137`) all branch off `esm-up2p0` after Ross has already tipped (starting `T_rc = +1.54`, `+2.34`, `+2.86°C`); Filchner–Ronne tips in `2143` in `gwl4p0` (`32–56 yr` after 20-yr `30°S` reaches `-3.0`/`-3.2 Sv`), in `2094` in `gwl5p0` (`12 yr` after branching at `-2.92 Sv`), and before branching in `gwl6p0` (`T_fc = +1.43°C`).

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck
