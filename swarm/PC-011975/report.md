# PC-011975 revision report

## Result

This is a partial result for short, fixed catalogs. The revised fits support signal masking and conditional misattribution. They also show a reduction in precision when the noise is held at the GR-only fit in the heavy-binary experiment. With both sources free, the 30σ −1PN local significances at 2, 5 and 10 days are 21.04, 25.31 and 26.13 compared with 29.41, 29.95 and 28.91 for the fit with free noise. The corresponding displacements from the joint fit are 0.05, 0.17 and 0.25 fixed-PSD widths. The two-day 50σ ringdown result changes from 49.34 to 37.32 with a signed error of −0.13 widths relative to truth. These examples agree with spectral reweighting as discussed in §9 of Duque and Gair. The earlier claims of large systematic displacement with both binaries free and a failure of that argument are withdrawn.

Injecting an 8σ ringdown shift on #1 and testing the GR neighbour #2 gives 13/40 (32.5%) flags above $|z|=3$ after best-fit subtraction and 35/40 (87.5%) when refitting all ordinary parameters but allowing a deviation only on #2. These are conditional misattributions in the same 40 noise draws.

The four original-PSD replays separate optimization error from the change of weights. At the previous spectra, the 30σ −1PN multi-start z values are 19.07, 23.96 and 25.73 and the two-day 50σ ringdown value is 36.67. The largest apparent displacement from truth in the original five-step results disappears at higher likelihood. The joint neighbour flag count includes a threshold crossing on a higher-likelihood sky solution for seed 9818. All 80 test classifications are unchanged with direct finite-difference widths.

The 420 experiment C trials included the injected catalog as a starting point in each of the 110 fits, alongside displaced and GR-based starts. At least three trials reproduce each peak within 0.0001 log units. One selected GR fit with 40 spline coefficients stopped at score 0.0004415, slightly above 0.0004. Two other trials satisfy the tolerance at the same peak. Direct re-evaluation of all 420 log objectives differed by less than 4.12 × 10⁻⁸. The maximum change in z using independently differentiated waveforms was below 0.00193 over 88 experiment C fits and 0.00036 over 80 neighbour tests.

## Reproduction

Use the submitted folder with Python 3.10.19 and the versions in `requirements.txt`. Run `bash reproduce.sh review` to regenerate the reviewed fits, diagnostic replay, checks and figures, or `bash reproduce.sh verify` to verify saved data and redraw figures. Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 verify.py --full-fd` for all 168 independent width checks. Run `python3 tables.py` to compare the revised tables with the JSON files. See `README.md` for an individual-case replay and the archived exploratory calculations. The platform command `python3 check.py submission` checks format only.

I repeated the entire 40-draw neighbour test and the four experiment C configurations highlighted in the review in a separate copy. The reruns reproduced the numerical records byte for byte. To repeat this check, preserve the original JSON files for comparison, then run the following commands in the copy.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python3 relocation.py --amps 8
python3 experiment_c.py --only 2d_dphi_m2_K12_30sig 5d_dphi_m2_K12_30sig 10d_dphi_m2_K12_30sig 2d_df_220_K12_50sig
```

## Sources and tools

* Supplied problem, platform issue, review, simulation code, submitted data, figures and earlier analysis for PC-011975. No external signals or catalogs were added.
* [Berti et al., Black hole spectroscopy](https://arxiv.org/html/2505.23895v3), for the question of testing GR after global extraction.
* [Duque and Gair, Deglobalising the fit](https://arxiv.org/html/2610.27069v2), especially §§5–9 on local masking, post-processing and the different role of fitted noise.
* Python with NumPy, SciPy, Numba and Matplotlib for the simulations, maximization, cross-checks and figures. The literature links were checked using web browsing.

## What remains open

These are local fits with known source counts and conditional Fisher errors. They use loud synthetic binaries and stationary noise. The repeated neighbour test is conditional on a deviation elsewhere. The noise experiment has one realization per duration. The archived importance samples and short chains have limited effective sample sizes. Robust coverage, attribution and power for a realistic mission-length catalog with uncertain source membership, waveform errors, evolving detector response, noise uncertainty and transient contamination remain open.
