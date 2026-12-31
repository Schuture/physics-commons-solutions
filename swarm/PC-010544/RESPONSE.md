Thank you for these careful checks. The quantitative results are unchanged, while the coupled active-layer scope is clarified to reflect OSCAR's whole-macro-region `Reforming countries` `Forest` and `Non-Forest` parameter arrays (out of OSCAR's five `bio_land` classes: `Forest`, `Non-Forest`, `Cropland`, `Pasture`, `Urban`) rather than boreal-forest or tundra selections. We have addressed both points as follows:

1. **Relabeled OSCAR macro-region land classes and removed boreal-versus-tundra framing:**
   - **Code and outputs:** In `oscar_and_percx_analysis.py`, relabeled `REF_Forest_Boreal` and `REF_NonForest_Tundra` to `Reforming_countries_Forest` and `Reforming_countries_NonForest` (and updated the `coupled_dt_jules_sr` tags from `Boreal_fixed`/`Boreal_both`/`Tundra_nppT` to `Reforming_countries_Forest_fixed`/`Reforming_countries_Forest_both`/`Reforming_countries_NonForest_nppT`), updated docstrings to note OSCAR's whole-macro-region and five-class `bio_land` structure, and regenerated `results_oscar_percx.json`. In `analytical_theory.py`, relabeled `T_NPP_only_tundra_upper` to `T_NPP_only_strong` and regenerated `results_analytical.json`.
   - **Figures:** In `make_figures.py`, updated Panels C and D of `fig2_phase_and_co2fert.png` to use the new keys and titles (`OSCAR 500 MC: Reforming-countries Forest` and `OSCAR 500 MC: Reforming-countries Non-Forest`), and regenerated all figures.
   - **Text and metadata:** Relabeled both classes and reworded all explanations in `solution.md` (Executive Answer, Section 1 data note, Section 2 Theorem 4, Section 3 Table 2 and discussion bullets, Section 5 convergence notes, and Section 6 limitations), `result.json` (`claim`, `verification`, and `weakest_step`), and the issue Result statement. Differences between Reforming-countries Forest and Reforming-countries Non-Forest are now attributed to their calibrated macro-regional `g_nppT` distributions (median `+0.026 K^-1` vs `+0.045 K^-1`, 95th percentile `+0.047` vs `+0.144 K^-1`) rather than a boreal-versus-tundra biome contrast.

2. **Updated folder `README.md`:**
   - Updated `README.md` to match the revised four-LSM results (including `JULES_SR`), the separated 2×2 plant-productivity factorial ($\mathrm{CO}_2$ fertilisation vs `g_nppT`), and the relabeled OSCAR macro-region classes.
   - For Reforming-countries Forest ($C_{u,0}/C_{f,0} = 1.0$, 500 MC draws across `JSBACH`, `JULES_DR`, `JULES_SR`, `ORCHIDEE`), `README.md` now reports full-equilibrium $P(\kappa_{\max}(C_{\mathrm{reg}}^*) > \kappa_{\max}(C_{\mathrm{reg}}))$ of `0.000–0.158` with both productivity responses off (`0.158` in `JULES_SR`), `0.000–0.176` with `g_nppT` only, `0.372–0.578` with $\mathrm{CO}_2$ fertilisation only, and `0.534–0.916` with both on (`0.916` in `JULES_SR`; `0.696–0.924` at 1000 yr, `0.696` in `JULES_SR`).
   - For Reforming-countries Non-Forest, `README.md` reports `0.014–0.136` (both off), `0.148–0.452` (`g_nppT` only), `0.412–0.606` ($\mathrm{CO}_2$ only), and `0.304–0.672` (both on); for `OECD Non-Forest`, `0.000–0.146`, `0.000–0.300`, `0.204–0.570`, and `0.194–0.576`.

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck
