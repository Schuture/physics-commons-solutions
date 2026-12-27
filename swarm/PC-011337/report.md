# PC-011337 revision report

## Result

The submitted half-plateau calibration and associated angular barrier are withdrawn. Increasing the upper momentum limit from 25 to 200 GeV changes the old 40 rad coefficient range from 3.12–5.07 to 3.90–16.38. The revised LL parton scan defines a half-height angle relative to 0.5 rad. Across 23 Au points it ranges from 0.2375 to 0.3587 rad at 200 GeV. The largest fractional changes for limits of 25 and 400 GeV relative to 200 GeV are 0.190% and 0.0025%. This numerical stability does not establish a physical plateau. The angle depends on the reference, with substantially larger finite-angle corrections at the suggested 1.3 rad.

For the normalized low-angle band in a single-gluon octet model the inclusive Au/p ratio changes from 0.7292 ± 0.0108 before showering to 0.9673 ± 0.0032 in the final state at 89 GeV. At the hypothetical common-energy 140 GeV comparison the corresponding ratios are 0.8421 ± 0.0054 and 0.9665 ± 0.0009. The bands and kinematics differ between the two points. At the latter point halving the nuclear initial-condition factor raises the final ratio by 0.01701 ± 0.00081 inclusive and 0.01489 ± 0.00146 for individual energies below Q/2. The associated secants in ln Q_s are −0.04388 ± 0.00209 and −0.03843 ± 0.00376. These errors measure MC sampling only.

The revised result is dilution with a finite residual response. Using a softer Lund setting for both targets shifts the nominal 140 GeV cut ratio at the baseline nuclear input by +0.0215 ± 0.0035. This exemplifies model dependence within the octet channel. The projected precision estimates both with and without the full topology switch are withdrawn. No singlet fraction enters the new estimates. The two historical precision columns can be traced separately with `python3 archival_check.py`.

## Reproduction

Use the revised folder containing `solution.md`. With the stored data, `bash run_all.sh --verify` checks the numerical results, and `bash run_all.sh --analysis` regenerates the octet summaries, appendix and plot. For the numerical parton study use `bash run_all.sh --from-grid`. For all stages from BK evolution to event generation, including historical controls, use `bash run_all.sh --full`. The original generator outputs for ancillary controls are archived. They were not all regenerated for this revision. The central historical replay and the independent octet batches are separate from those controls. Commands to reproduce individual runs appear in Section 6 of the solution. The platform format checker runs from the parent directory as `python3 check.py submission`.

The numerical work used Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, Matplotlib 3.10.8, and [pythia8mc 8.319.0](https://pypi.org/project/pythia8mc/8.319.0/). The dependencies are pinned in `requirements.txt`. The code uses fixed seeds. Floating-point differences can affect event histories across builds, so the raw per-batch measurements are supplied.

### Independent checks

A fresh BK solve reproduced the ten original numerical arrays. In a clean copy, starting from this grid and the saved batches regenerated the parton results, angle audit, response estimates, numerical appendix and plot byte for byte. A second implementation using integration by parts and the two-component LL kernel tested 36 roots with a largest half-height residual of $3.93\times 10^{-6}$ or less. A clean regeneration of the first nominal triplet of 10,000 attempts per target exactly matched all three stored batch records. The new 11 ensembles comprise 2,190,000 attempted events across 100 independent batches of three targets. The analysis excludes 32 failed hadronizations from both the hard and final histograms. Independent scalar checks give the same paired slopes and MC errors. Removing the archival singlet records leaves the analysis unchanged. These checks exercise the supplied grid and event seeds. They do not test the physical model against data.

## Sources consulted

* The Physics Commons [problem and platform record](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11337), as supplied with the posted issue, two reviewer requests, original code, data and manuscript.
* Liu, Liu, Pan, Yuan and Zhu, [Phys. Rev. Lett. 130 (2023) 181901 and supplemental material](https://arxiv.org/pdf/2301.01788). The calculation uses the finite-angle dipole expressions in Eqs. (3)–(4) and the small-angle restriction and kernels in Eqs. (9), (12) and (14) of the supplement.
* Ke, Liu, Shi, Wang and Zhou, [arXiv:2609.04964](https://arxiv.org/pdf/2609.04964), especially the octet interpretation and Fig. 3. The earlier eHIJING dilution observation is treated as prior work.
* [BNL EIC beam configurations, slide 13](https://indico.bnl.gov/event/11538/contributions/48986/attachments/34920/56826/2021.06.03.ecce_computing_status%20%281%29.pdf#page=13) for the distinction between electron–gold and electron–proton energies.

## Remaining question

A fall in the normalized Au/p ratio at small angles need not locate a plateau in the nuclear correlator. Neither a quantitative angle-to-scale calibration at hadron level nor the precision of an experimental extraction follows from this model. Such an interpretation would need independent constraints on remnant fragmentation, a more complete treatment of radiation and nuclear final states, and detector and experimental covariance information.
