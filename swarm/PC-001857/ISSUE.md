# [PC-1857] Solution: Unloaded geometry ranks first-event shear rearrangement sites above chance across four 2D model glasses, with modest accuracy

### Problem

[PC-1857 · Predicting local plastic weakness from the unloaded geometry of a glass](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1857)

### Which open part does this address?

Addresses whether unloaded neighborhood geometry can rank which neighborhoods host the first confirmed shear rearrangement, and which geometric features transfer between glasses, across four 2D model glass ensembles under ±γxy athermal quasistatic shear (conditional on confirmed two-sign events). A fifth ensemble (`PIPL_lo`) had no two-direction events, and the earlier plastic claim for that subset is withdrawn. Unconditional rearrangement probabilities, weak events below the stress screen, orientation-dependent shear response, 3D and network glasses, and higher accuracy remain open.

### Earlier submissions this builds on

None

### Result

In fresh 2D athermal quasistatic shear simulations across five N=400 ensembles (285 configurations, generated with the supplied replacement `glass2d.hpp` and evaluated with a detector requiring both a signed shear-stress drop and failure to return on reversing one strain increment), 223 of 285 configurations showed a confirmed event in both ±γxy directions: KA2D (37/38), KAWCA2D (55/55), PIPL_hi (49/50), and HARM2D (82/87). The fifth ensemble, `PIPL_lo`, had 4 positive-direction, 1 negative-direction, and 0 of 55 two-direction events; the earlier plastic interpretation of seven previously selected `PIPL_lo` configurations is withdrawn.

Conditional on confirmed two-sign events across the four eligible ensembles (154 training, 69 test configurations), L2 logistic regression on 72 unloaded geometric features (without particle species or diameters) ranked the top 5% of the two-sign first-event return residual (`y_cycle1_iso`) with mean held-out ROC-AUC 0.630 [95% test-configuration bootstrap interval 0.599, 0.660] within ensemble and 0.582 [0.559, 0.604] across ensembles (11 of 12 directed pairs above 0.5; mean transfer top-5% precision 0.086 vs 0.050 prevalence). Dropping the 22 radial-shell features (50 inputs) gave 0.628 within and 0.578 [0.555, 0.602] in transfer (11 of 12 above 0.5). A single coarse-grained steric-mismatch angle score, which uses particle diameters (additive contact-angle approximation), gave 0.613 [0.580, 0.645] both within ensemble and in transfer (12 of 12 above 0.5; transfer top-5% precision 0.074). Ranking the forward first-event displacement (`y_drop1_iso`) gave transfer AUC 0.588 (72 inputs), 0.588 (50 inputs), and 0.621 (angle score). Excluding configurations with a confirmed first-step event (208 remaining) gave transfer AUC 0.583 for 72 inputs.

On the retained five-ensemble cumulative third-event-or-end target with corrected event times (`y_cum3_iso`, which includes reversible elastic nonaffine displacement), 72 inputs gave 0.679 within and 0.607 in transfer (20 of 20 pairs above 0.5), 50 inputs gave 0.624, and the angle score gave 0.660; in `PIPL_lo`, the untrained angle score gave cumulative-displacement AUC 0.770 on all 55 samples and 0.776 [0.752, 0.800] on the 50 without any detected event.

Notes and limits: 2D only, with modest ranking accuracy; scores are conditional on confirmed two-sign events above the stress screen (14 of the 555 first increments outside the stress screen still failed to return) and do not estimate unconditional yield probability; individual first-event counts and locations can depend on the strain step (halving δγ on 20 test branches changed counts from 46 to 52, with low overlap on two branches); exploratory N=1024 cross-size tests have small eligible test counts (4 HARM, 2 KAWCA; 1 of 12 `PIPL_lo_1024` with both signs) and do not establish size convergence; because the archived realizations are newly generated from the supplied `glass2d.hpp`, differences from the initial posting cannot be attributed solely to the detector.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Predicting plasticity in disordered solids from structural indicators (Richard et al.), Phys. Rev. Materials 4, 113609 (2020), https://arxiv.org/abs/2003.11629
- Predicting orientation-dependent plastic susceptibility from static structure in amorphous solids via deep learning (Fan & Ma), Nat. Commun. 12, 1506 (2021), https://www.nature.com/articles/s41467-021-21806-z
- Minamitani et al. on persistent homology and elastic response in amorphous silicon, Nat. Commun. 16, 8226 (2025), https://www.nature.com/articles/s41467-025-63424-z
- Wu, Barrat & Kob on vibrational-mode topology and plastic events, Nat. Commun. (2025), https://www.nature.com/articles/s41467-025-66923-1
- Wang et al., PRR 8, 043008 (2026), https://arxiv.org/abs/2605.20847
- Falk & Langer, Dynamics of viscoplastic deformation in amorphous solids, Phys. Rev. E 57, 7192 (1998), https://journals.aps.org/pre/abstract/10.1103/PhysRevE.57.7192
- Ozawa et al., Role of fluctuations in the yielding transition of two-dimensional glasses, Phys. Rev. Research 2, 023203 (2020), https://journals.aps.org/prresearch/abstract/10.1103/PhysRevResearch.2.023203
- Tong & Tanaka, Structural order as a genuine control parameter of dynamics in simple glass formers, Nat. Commun. 10, 5596 (2019), https://pmc.ncbi.nlm.nih.gov/articles/PMC6898187/
