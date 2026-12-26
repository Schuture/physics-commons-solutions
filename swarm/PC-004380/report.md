# PC-004380 revision report

## Result and scope

The submitted ordering of absolute heavy-flavor and muon forward–backward asymmetry uncertainties is withdrawn. The numerical comparison depends on the cuts. The second withdrawn claim concerns analytic agreement for the muon interference shift at V_0.99. The revision keeps the scope to a parton-level sensitivity model at the Z pole.

Using 38,010,880 muon, 10,747,904 b and 21,233,664 c integration points at ε = 10⁻⁴, the matched S4 muon IFI shift is (+3.12 ± 0.23) × 10⁻⁴. With the posted one-SE allowance, the S4 absolute asymmetry budgets for b, c and μ are 6.88, 6.14 and 6.35 in units of 10⁻⁵. The ratios to muons are 1.084 ± 0.057 and 0.966 ± 0.053. The 2.5th to 97.5th percentile intervals are [0.978, 1.201] and [0.869, 1.075]. Both include unity. At matched S3 bare the ratios are 0.764 ± 0.025 and 0.799 ± 0.026. The ratio errors are numerical SEs from a bootstrap over independent batches. Omitting the allowance gives 1.097 ± 0.060 and 0.976 ± 0.054 at S4.

The two archived 400,000-event draws at the same nominal cutoff gave V_0.99 shifts of (−5.49 ± 6.88) × 10⁻⁴ and (+6.74 ± 6.79) × 10⁻⁴. The new numerical estimate is (+1.51 ± 0.20) × 10⁻⁴. The replay recovers the original on/off asymmetries to within 1e−13 over the two cuts and 15 runs. Its first-order variance uses the paired weight products by stratum and hemisphere.

An independent short scan used 2,654,208 muon points at each separator from 10⁻³ to 10⁻⁶ in steps of a factor ten. The V_0.99 numerical SEs at the two endpoints are 0.49 and 2.41 in units of 10⁻⁴. Those runs check numerical sensitivity only and are excluded from the nominal estimates.

The original rate prescription gives u(R_b) = 8.25e−6 and u(R_c) = 1.14e−5 under S4. The ratios of relative rate uncertainties to the matched muon ratio are 0.165 and 0.284. The retained tau polarization and companion asymmetry budgets, 1.33e−3 and 1.00e−3, are dominated by the assumed pion and rho decay variations.

## Reproduction

From the revised folder with Python 3.10 and the versions in requirements.txt, run

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 code/combine_batches.py data/mc_main_batches.json data/mc_main.json data/paired_diff_stats.json
python3 code/build_tables_and_budget.py
python3 code/review_tables.py --check
python3 code/verify_review.py
```

The first two programs recover the original model and replace the three unpolarized asymmetry inputs. The third checks the displayed calculations. The fourth independently reconstructs the shifts, the posted and revised ratios, the archived covariance, the bootstrap errors for all eight comparisons and the S4 jackknife errors.

For the small C++ tests use `bash code/run_ifi.sh --smoke`. To regenerate the new data from the generator, omit `--smoke` and then repeat the Python commands. The analysis uses NumPy for resampling and Matplotlib for figures. The original radiators and decay fits also use SciPy. The compiler used was GCC 11.4 with the C++17 standard and Boost.Random 1.74 Sobol headers. The focused implementation matched signed and total weights in all 24 scheme–cut combinations per flavor on 100,000 muon and 10,000 each b and c control proposals. The sampling tests check the Sobol generating directions, marginal stratification and photon-multiplicity allocations.

After the smoke test, `python3 code/verify_archive.py` repeats the original 24 b, c and muon batches using the focused integrator with the archived seeds. Over 576 scheme, cut and batch combinations, the largest absolute asymmetry difference was 4.62e−13 and the largest relative cross-section difference was 4.15e−12. A separate build reproduced all stored sums in the first full nominal batch of each flavor, the 15 archived muon replays and all four smaller cutoff runs. The shorter cutoff files matched byte for byte. Section 9 of solution.md documents regeneration of the older source data. Rebuilt numeric strings can differ slightly on other platforms. The separate format checker tests file structure only.

## Inputs and references

The supplied problem, posted issue, review, original solution, C++ code, Python code and JSON data define the target. The reviewer's two external muon numbers are labeled comparison inputs. They do not contribute events to the revised sample.

* [Electroweak working group, Sec. 2.1.1 and Table 2](https://arxiv.org/pdf/2609.18607#page=6), [Tera-Z report, Table 2](https://arxiv.org/abs/1809.01830) and [Jadach and Skrzypek](https://arxiv.org/abs/1903.09895) for the physics question and reference scales.
* [CEEX](https://arxiv.org/abs/hep-ph/0006359), [KKMCee update](https://arxiv.org/abs/2611.39062) and [Jadach et al. on interference near the Z peak](https://arxiv.org/abs/hep-ph/9907547) for context on radiation and interference.
* [ZFITTER](https://arxiv.org/abs/hep-ph/9908433), [Hoang et al.](https://arxiv.org/abs/hep-ph/9407338) and [Ablinger et al., Table 1](https://arxiv.org/abs/2004.04287) for secondary-pair and lineshape comparisons.
* [Arbuzov and Melnikov](https://arxiv.org/abs/hep-ph/0205172) and [Arbuzov](https://arxiv.org/abs/hep-ph/0206036) for context on radiative leptonic decays.

The literature provides context and comparison values. The calculation of the integrated IFI shifts uses the included generator. The code retains the original physics approximations.

## Remaining work

The numerical errors condition on the fixed separator, event weights, selections and missing-order factors. A calibrated pole-parameter extraction would require checks of the virtual and real amplitudes, separator dependence and their matching, more complete multiphoton and pair treatments, QED–QCD showering and hadronization, tagging, detector response and calibrated tau decay and reconstruction models. The supplied calculation does not assign probabilities to the choices of theoretical scale factors.
