# Revision report for PC-011971

## Main result

The former second-overtone reference could change substantially as the fit start moved, even when two resolutions agreed. I repeated the amplitude test at each specified reference start, order and resolution. For the nonspinning mass-ratio endpoints 1 and 15, the three-mode target at peak-to-end SNR 100 gives 6.16–10.19 and 5.82–9.06 remnant masses after the peak with the lower-order reference family. With the higher-order family it gives 7.16–12.18 and 6.13–15.66. The implied physical trend is unresolved. For 0178 the higher-order references give peak magnitudes of 102.39–110.60 and starts of 22.12–22.81, or 21.06–21.73 if the target includes 320. Sections 3–5 of `solution.md` give the other spins, the SNR dependence and checks.

These are conditional ranges over discrete fits to the same waveform. The 10% fractional half-range threshold only flags magnitude variation. There is residual phase drift, and a loss of statistical precision can lead to a pass. The remnant and residual tests do not depend on the chosen reference. The standalone overtone helper now uses the finer spin steps already used by the fits. The old coarse steps could converge to another root, as documented at spin 0.95 in `results/spectrum_check.json`. A separate correction ensures that the optional mirror mode follows its negative-real-frequency branch even when the zero-spin grid node rounds slightly negative.

## Reproduction

From the replacement folder, use the offline commands in Section 6 of `solution.md`. For the two requests alone, run `python3 reference_scan.py` then `python3 verify_revision.py --reference-only` with BLAS threads set to one. The supplied results permit a shorter check with `python3 verify_revision.py` and `python3 make_tables.py --check`. For a finer spin mesh and root check run `python3 verify_spectrum.py`. The QR check uses the saved frequencies but fits the peak-referred coefficient directly. The scalar persistence test uses the archived curves. A second offline calculation from the waveforms reproduced the six reference and spectrum files and the full default nonlinear map byte for byte. The independent checks covered 3,724 linear fits, 136,656 magnitude crossings, 17,082 complex-distance crossings and 4,128 map entries. All 15 numerical tables matched the saved outputs. These checks assess reproducibility and numerical consistency. The external `python3 check.py submission` returned “format ok” and checks format only.

## Sources and tools

* The supplied problem, platform issue, review and submitted analysis, including the original waveforms, code and catalog. All 73 strain archives are supplied locally. The [SXS CaltechDATA](https://data.caltech.edu/) record numbers and filenames for the 33 systems are in `data/catalog_summary.json`. No additional simulation downloads are needed.
* [Ringdown review](https://arxiv.org/html/2505.23895v3) for the stability question and [Coleman and Finch](https://arxiv.org/abs/2512.08098) for high-overtone amplitude correlations.
* The three comparisons in the problem record are [Crescimbeni et al.](https://arxiv.org/abs/2511.02915) on mismatch, [Völkel and Dhani](https://arxiv.org/abs/2507.22122) on linearized bias and [Kuntz](https://arxiv.org/abs/2611.05472) on the point-particle limit.
* [Dyer, Moore and Staelens](https://arxiv.org/html/2612.31193v1), Eqs. 1–7, for the ancillary direct-wave comparison.
* Local Python 3.10.19, NumPy 2.2.6 and SciPy 1.15.3 for the fits, mpmath 1.3.0 in the frequency code, Matplotlib 3.10.8 for plots and the supplied format checker. The bundled Kerr solver and reader derive from the submitted files.

## Still open

These results do not independently determine excitation amplitudes or establish simultaneous unbiased recovery of all modes. Precession, large eccentricity and tails, joint higher multipoles including quadratic modes, and calibration across detector spectra remain outside this comparison.
