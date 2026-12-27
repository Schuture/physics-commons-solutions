# PC-012756 revision report

## Result

The heat of transport required for the model to give a 2.5-fold ratio can have either sign. Positive values drive the thermal contribution from hot to cold. For a 1 mm wall at 270/330 °C (cold/hot), hot loading, zero downstream pressure and a 2.5-fold flux target, the diffusion-limited cold-reference roots are +2.2 to +18.7 kJ/mol. With oxidised kinetics matched to each solubility, the cold-reference roots range from −7.58 to +11.37 kJ/mol on the three-pressure grid. Forcey gives −7.58, −6.53 and −4.79 kJ/mol at 100, 10,000 and 100,000 Pa. Changing the reference from cold to mean at 10,000 Pa changes the Forcey root from −6.53 to +28.46 kJ/mol. All 12 mean-reference roots are positive. The hot-reference target is attained in six of the 12 oxidised cases. The inlet rate bounds the other six below 2.5.

Tijssen's description of cooling suggests a heated-side isothermal comparison but does not identify the denominator. Against that reference the diffusion-limited model at 270/330 °C requires +153.4 to +159.8 kJ/mol. Treating 270–400 °C as the heated-side range with a 60 K difference gives diffusion-limited cold-reference ranges of −11.3 to +4.4 kJ/mol at 210/270 °C and +22.2 to +39.6 at 340/400 °C.

## Reproduction

From the folder containing `solution.md`, use Python 3.10 or later. The independent check uses only the standard library. The generator uses NumPy, SciPy and Matplotlib, with versions in §7. No remote data are required.

```bash
python3 verify_inversions.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_experiments.py
python3 verify_inversions.py
```

For just the two main tables use `python3 run_experiments.py --inversions-only`. The comparison table lists both loading directions and three isothermal references at each of 100 conditions. The audit table contains both endpoint ratios and the absolute fluxes at zero coupling. The independent check uses spatial Simpson integration and bisection. It finds 351 numerical roots with maximum absolute ratio residual 5.01×10⁻¹⁰. The 249 exclusions in [−300, +400] kJ/mol follow from 220 inlet bounds and 29 integral bounds as described in `CERTIFICATE.md`.

The finite-volume check in `results/forcey_flux_check.csv` uses those three negative roots to predict hot-loaded, cold-loaded, isothermal and equal-pressure fluxes. The largest absolute error in the hot-loaded cold-reference ratio falls from 2.35×10⁻⁶ at 200 cells to 5.88×10⁻⁷ at 400 cells. This checks the calculation without comparing to measured fluxes.

A clean run starting with just the four Python files reproduced all 12 CSVs, six figures and the JSON summary byte for byte in the tested environment. The quick run reproduced both main tables. The five inversion tables in the solution, the reply table and the exclusions in `result.json` were checked against the audit data.

## Sources and tools

- The PC-012756 problem, issue, numbered review and posted model supplied the scope, original inputs and calculation to revise.
- [Tijssen, Fusion Engineering and Design 220 (2025), §4.2, p. 8](https://scientific-publications.ukaea.uk/wp-content/uploads/UKAEA-CCFE-CP2516.PDF#page=12) gives the approximate factor, heated-side interval and cooling remark.
- [Malo et al. (2017), publication summary and excerpts](https://www.sciencedirect.com/science/article/abs/pii/S0920379617300224) and [Malo et al. (2025), abstract and data statement](https://www.sciencedirect.com/science/article/pii/S0022311525000248) give experimental context. No individual flux measurements were used.
- [Long et al., near Eq. (6)](https://arxiv.org/pdf/2508.05327v2) gives the thermal flux convention. [Kim, ANL-75-55, Eq. (30)](https://www.osti.gov/servlets/purl/4152287#page=27) gives the solid conductivity law.
- [Archived HTM 316L parameters](https://github.com/IAEA-NDS/h-transport-materials/blob/6cc3b71451bcb5f2872faa84b3b36459e0eb83c8/h_transport_materials/property_database/steel_316L/steel_316L.py) and [later Forcey curation](https://github.com/IAEA-NDS/h-transport-materials/commit/f54e65ae69ba7f39b94d93a91598438823b0b9f0) distinguish the submitted printed parameters from the subsequent solubility revision.
- Source checks used web search, GitHub, PDF inspection and text extraction. Calculations used Python, NumPy, SciPy, Matplotlib and the standard library including Decimal. The platform format check is separate from the numerical verification.

## What remains open

The 2.5-fold target is a conditional inversion of an approximate summary. It cannot by itself select among the different signs illustrated above. The nominal oxidised kinetics preserve the scaled recombination rate and impose uptake through the chosen solubility. Inputs include isotope scaling, extrapolation and the historical Forcey solubility. Predictive accuracy and consistency of the combined and isolated determinations of the heat of transport require run-level fluxes, uncertainties, controls and independently constrained bulk and surface inputs for the measured specimens.
