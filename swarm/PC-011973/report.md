# PC-011973 revision report

## Finding

This partial result estimates distances and single-mode omission biases for linear Schwarzschild test-particle strain with an extrapolated symmetric mass ratio of 1/4. The distance statistic uses an isolated shifted power law on the interval from envelope crossover to 850M, with a specified finite noise covariance. Its SNR is independent of arbitrary orbital phase. The physical interpretation depends on the assumed time gate, noise model and effective tail fit.

The posted cryogenic ET capture number 0.137 Mpc changes to 0.10494 Mpc on correcting the polarization alone. The respective eccentric distances for target eccentricities 0.95 and 0.9 are 0.02398 and 0.01839 Mpc under this single change. With the Martel source and refined analysis the three sampled maxima are 0.11475, 0.02451 and 0.01910 Mpc, each at 30 detector-frame solar masses. The production circular (2,2) flux is 1.70870 × 10⁻⁴, 0.140% above Martel’s Table I. The e=0.9 strain peak falls by 19.77% while the modulus 200M after the peak rises by 2.22%. Sections 2–4 separate the source, response, sampling and mass changes.

The original general safety statement for ringdown SNRs between 100 and 300 is withdrawn. One must specify the detector-frame mass, noise, window, measured parameters and injection. The two-parameter spin and mass chart for the radial mode is retained only for comparability. At a start time of 50M, D400 at the ET-D distance maximum of 52 detector-frame solar masses gives 590–591 in that convention and about 141 for a Schwarzschild mass fit with spin fixed. The corresponding LISA case at 350,000 gives about 58 and 35. The fitted SNR is the norm of the full injection on that time interval. At 150,000 solar masses in LISA the 50M-start thresholds are 2,090–2,103 for capture and 2,738–2,740 for e=0.9.

## Reproduction

From the folder containing the solution, run `bash repro.sh` to rebuild waveforms, source controls, detector and sampling scans, and model comparisons. `bash repro.sh --analysis` starts from the supplied numerical waveforms and source checks. Run `bash repro.sh --verify` for a smaller replay of the saved numbers. Run `python3 tables.py --check` to check the displayed numerical tables against the saved JSON. The option `--write` refreshes those tables. Small changes in floating point behavior can affect the last digits and the historical simplex optimizer.

The checks used GCC 11.4, Python 3.10.19, NumPy 2.2.6 and SciPy 1.15.3. I checked the reference against the paper PDF using text extraction and the original equations. The supplied detector curves, original initial conditions and frozen historical fit parameters are data inputs. No external service is required. The platform checker checks only the package format.

## Checks performed

The calculations were run in stages, resuming from saved waveforms after interruptions. A separate generation reproduced the strain samples exactly for all four radial runs, the quasicircular orbit and e=0.2 before that repeat ended. The full catalogue was refit against its summary. Replaying the historical controls and Bayesian examples from a separate copy reproduced every saved value. The package checks in a clean copy verified all 76 bias sequences, recomputed three fine-grid thresholds and seven distances, and checked the displayed numerical tables. The maximum change on the last midpoint doubling across the 50 cases at the ranked masses was 0.9623%. The maximum difference between endpoint and midpoint grids in the nine additional comparisons at 28,160 samples was 2.22%. Neither diagnostic measures uncertainty in the extrapolated tail model.

## Material consulted

- The platform problem, issue, original code, data and review. The ground-based spectral densities in `data/psds` are the supplied files.
- [Martel, equations (1.1)–(1.2), Appendix A and Table I](https://arxiv.org/pdf/gr-qc/0311017) for the distributional source and circular flux. The reference values use the frequency-domain column at orbital radius 7.9456M.
- [De Amicis, Albanesi and Carullo](https://arxiv.org/abs/2406.17018) on the eccentric tail and trajectory history, and [De Amicis et al.](https://arxiv.org/abs/2412.06887) on nonlinear head-on extraction.
- [Black hole spectroscopy review](https://arxiv.org/abs/2505.23895) and [Völkel and Dhani](https://arxiv.org/abs/2507.22122) for the context and prior toy-tail calculation.
- [Berti, Cardoso and Will, Table VIII](https://arxiv.org/pdf/gr-qc/0512160#page=41) for the frequency and quality-factor fits, shifted here to agree with the Schwarzschild values at zero spin.
- [Robson, Cornish and Liu](https://arxiv.org/pdf/1803.01944) for the analytic LISA sensitivity and [Branchesi et al.](https://arxiv.org/pdf/2303.15923) for ET configurations.

## Remaining questions

The projection and evidence tests use prescribed signals and illustrative priors. Identification in noisy data needs a calibrated comparison with realistic competing ringdown, merger and background models. The low-frequency continuation, early-time extrapolation, eccentricity proxy and finite trajectory start are sources of modeling uncertainty. Spin, nonlinear comparable-mass signals, coherent multimode or full waveform fitting, and event rates remain open.
