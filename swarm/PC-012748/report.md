# PC-012748 revision report

## Main result

For the stated low-dose Fe–9Cr mean-field model (573 K, 1 Hz, 1 μs on, 200 s, 4.2 × 10⁻⁸ dpa/s mean, fixed dislocation density 1.5 × 10¹⁵ m⁻²), the end-of-cycle pulsed/continuous ratio of clustered vacancy volume is 8.171 × 10⁻⁶ without He, 7.684 with 8.8 appm He/dpa and 2.30 eV He₁V₁ binding, and 0.769 with the same He source at 0.873 eV. The reversal at 200 s is specific to the stronger binding in this comparison. The earlier weak-binding 1.492 was for 1000 s.

The original macro-step residual for bare vacancy clusters was below the solver tolerance. Replaying the original time-step rule with every cycle resolved gives 7.943 × 10⁻⁶ for the He-free 200 s swelling proxy and 2.903 × 10⁻⁶ and 2.946 × 10⁻⁶ for the 1000 s bare cluster number ratios at the two binding energies. At equal dose the He-free ratio exceeds one shortly after the final burst. Small clusters dissociate, the source is off through the gap and mobile species reach sinks. At 200 s He-free recombination accounts for 0.628% of pulsed and 0.432% of continuous vacancy losses.

The pulsed mixed population disagrees with He et al. (2024), who report no net pulsed V–He accumulation at 573 and 773 K at any frequency studied, but accumulation under steady irradiation. The revised solution compares the gas and damage sources, survival scales, counting rules and simulation volumes. Even a stricter count in the 573 K, 2.30 eV comparison leaves the pulsed density larger. The reason for the disagreement remains unresolved.

The revised 1000 s LSODA comparison gives bare cluster count ratios of 2.989 × 10⁻⁶ to this precision for both binding energies, and swelling ratios of 26.73 and 1.508 respectively. A separate SciPy BDF implementation agrees on the swelling proxy within a relative 1.76 × 10⁻⁶ over 55 samples. This includes individual later cycles started from saved states. Time tolerance tests cover the full 200 s history. The largest relative change in the swelling ratio was 4.77 × 10⁻⁷ when tightening the tolerances and 3.55 × 10⁻⁷ when changing the size grid at fixed tolerances. These tests retain the cap of eight He atoms. The solution describes a rare pure-He overflow channel in the inherited model that omits an interstitial, and bounds the direct missing inventory using the mixed tail count.

At 573 K and 2.30 eV with 200 s exposure, the ratio of mixed cluster concentrations decreases from 4047 at 0.1 Hz to 83.24 at 5 Hz. The spacing series varies shot intensity along with separation at fixed mean rate and pulse width. The result describes the five sampled rates.

## How to reproduce

Use the directory containing solution.md. Run `python3 run_suite.py check` for the saved-data tests, `python3 analyze_results.py` to print the tables and `python3 run_suite.py all` to regenerate the simulations serially and repeat the checks. `python3 plot_phase.py` reproduces the figure. The README and data guide describe the diagnostic and archival files. The saved-data test covers 15 numerical cases, 273 stored states, 17 derived tables, 25 original-controller runs and the BDF comparison. The maximum normalized injection or inventory residual over the stored states is 1.87 × 10⁻¹². The three primary calculations were run from zero with every source switch resolved. The archived exploratory scans are excluded from these checks.

In a separate build, the 25 TR-BDF2 diagnostic rows matched the posted file byte for byte. I repeated the primary trajectories from the empty state, replacing a checkpointed weak-binding run with the uninterrupted calculation. In a clean copy, I regenerated the three loose-tolerance trajectories, the BDF comparison, the derived tables and the figure. The resulting data directory matched the submitted one byte for byte. The separate reduced stochastic smoke tests also reproduced their six outputs. The other historical screens were excluded from this rerun.

The separate platform command `python3 check.py submission` checks the format only.

## Sources and tools

- The supplied Commons problem, posted issue, three review points and original submission, including C++ rates and the original CSVs.
- [He et al., J. Nucl. Mater. 601, 155325 (2024)](https://www.osti.gov/servlets/purl/2901375), in particular Secs. 2–3, Tables 1–4, Figs. 4, 8 and 11, Appendix B and Fig. B.13.
- [Marian and Hoang (2012), abstract](https://www.sciencedirect.com/science/article/abs/pii/S002231151200308X), the tungsten calculation cited as reference 45 in He et al. This is why the comparison leaves their He₁V₁ binding input unassigned.
- [Fu and Willaime, C. R. Physique 9 (2008)](https://doi.org/10.1016/j.crhy.2007.09.018), Table 2, reaction 3, for the α-Fe binding input. The small-interstitial inputs are treated as assumptions. The comparison with [Fu et al., Nature Materials 4 (2005)](https://doi.org/10.1038/nmat1286) does not justify attributing the model's 0.83 eV dimer energy directly to that paper.
- [ORNL Xolotl Fe network](https://github.com/ORNL-Fusion/xolotl/blob/17ef8b5decedee18d8f7e7f7418c36dbdc59ef65/xolotl/core/include/xolotl/core/network/impl/FeReaction.tpp#L106-L116) for the alternative binding prescription.
- [Nordlund et al., Nature Communications 9, 1084 (2018)](https://www.osti.gov/servlets/purl/1427709), Eq. 7 and Table 1, for the illustrative damage efficiency.
- Source inspection and PDF text extraction, g++ (C++17), Python 3, NumPy, SciPy LSODA and BDF, Matplotlib and the provided format checker. The revised issue and response are files prepared for posting.

## Open questions

This is a partial result for one homogenized model. The computed volume is a proxy that counts even a single He–vacancy pair. It has no direct mechanical calibration. There is no matched stochastic validation of the sign. Substantial fluence (the 0.01–1 dpa sweep), a joint exploration of width, intensity and spacing, spatial cascade interactions, evolving sinks and global uncertainty quantification remain open. The earlier exploratory scans are separate from the revised evidence.
