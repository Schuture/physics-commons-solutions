The revised claim is narrowed to the updated consensus non-clockwise-disk S-star catalog (`Consensus22_noCWD8`, N=33, plus N=40 with Peißker et al. short-period stars and `vF22_noCWD_young`), which shows no significant two-plane concentration at 0°/90° or Galactic plane ±45° against a selection-filtered isotropic null, whereas the full older non-disk catalogs of Ali et al. (2020) and Gillessen et al. (2017) give nominal p<0.05 against pure isotropy and Ali et al. (2020) stays below p=0.05 under our selection-filtered null.

Thank you for these clear, constructive comments. We revised the code, tables, and conclusions as requested:

1. **Two-plane tests against a selection-filtered isotropic null (Module 7 in `run_analysis.py`; Sections 5.2–5.4, Tables 6–10b, Section 6, Table 11b of `solution.md`; Unit Tests 12–13 in `orbit_geom.py`).**
   We now test the 3D two-Watson likelihood-ratio statistic directly against an isotropic null passed through our forward-modeled projected-FOV and 20-yr ≥8σ acceleration selection model (matched to early/late counts, N_MC=50,000 equal-weight / 25,000 free-weight, plus a 16-configuration sensitivity grid, per-star matched-(a, e) nulls, extended cored-late/RV models, selection-invariant Q_4, and N_MC/N_sim convergence checks). With clockwise-disk stars removed, the baseline selection null (R_FOV=1.0'', SNR_acc ≥ 8, σ_pos=0.5 mas, T=20 yr) yields (equal-weight / free-weight):
   - **`Consensus22_noCWD8` (N=33):** p_sel = 0.1516 / 0.2844 at 0°/90° (pure iso 0.1162 / 0.2330) and p_sel = 0.0658 / 0.1424 at GP ±45° (pure iso 0.0476 / 0.1125). Per-star matched-(a, e) gives 0.1417 / 0.0604 at R_FOV=1.0'' (0.1834 / 0.0809 at 0.8''; 0.3033 / 0.1591 at 0.6''). Zero of 2^11 = 2,048 discrete (`no_rv` + `z_sign`) branches fall below p_sel = 0.05 (min/med 0.1513 / 0.2325 at 0°/90°; 0.0571 / 0.1092 at GP ±45°). Adding 7 short-period stars (N=40) gives p_sel = 0.1971 and 0.1491.
   - **`Ali20_noCWD7` (N=32):** stays below p=0.05 at both orientations — p_sel = 0.0123 / 0.0353 at 0°/90° (pure iso 0.0090 / 0.0254) and p_sel = 0.0060 / 0.0199 at GP ±45° (pure iso 0.0047 / 0.0141) — matching your check and remaining <0.05 across all sensitivity, matched-(a, e), and cored/RV variations.
   - **`G17_noCWD8` (N=32):** p_sel = 0.0414 / 0.0914 at 0°/90° (pure iso 0.0257 / 0.0718; >0.05 for R_FOV ≤ 0.8'' or under discrete degeneracies, med 0.0769) and p_sel = 0.0116 / 0.0301 at GP ±45° (pure iso 0.0064 / 0.0216).
   - The inclination-fixed test is kept solely as a secondary azimuthal diagnostic (Section 3.1, Table 3; `deep_diagnostics.py`), with Table 8 quantifying its power loss for real edge-on planes (N=33, f=0.5, Δθ_RMS=20°: P(p<0.01) drops from 96.0% to 70.0%).
   - Updating only S29 and S42 to their 2021–2022 pericenter orbits explains nearly the entire shift from `G17_noCWD8` to `Consensus22_noCWD8` (p_sel = 0.0414 → 0.1482, 0.0116 → 0.0585; in `Ali20_noCWD7`, 0.0742 and 0.0377; Table 9). Selection-adjusted f_95 limits are 0.183–0.568 (Table 5), and the selection-invariant fourth-moment statistic Q_4 gives p = 0.5930 / 0.1689 (`Consensus22`), 0.4470 / 0.0895 (`G17`), and 0.1204 / 0.0416 (`Ali20`, Table 10a).

2. **Matching conclusions and wording to the results (Executive Summary, Sections 3, 3.1, 5.2–5.4, 6, 7 of `solution.md`; `result.json`; updated issue summary).**
   All summaries now explicitly state that the full `Ali20_noCWD7` and `G17_noCWD8` non-disk catalogs (not only outer/late subsets) give nominal p<0.05 against pure isotropy (with `Ali20_noCWD7` remaining <0.05 under selection, and outer/late `Consensus22` subsets retaining nominal p_sel<0.05 at R_FOV=1.0''), narrow the negative claim to the updated consensus catalog, and drop all wording claiming the inclination-fixed test proves an inclination-only origin.

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck
