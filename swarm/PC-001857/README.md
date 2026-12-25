# PC-1857: Unloaded geometry predicts early shear rearrangements above chance across five 2D model glasses, with modest accuracy

In five 2D glass-forming ensembles (N=400, athermal quasistatic shear, target the top 5% of early nonaffine displacement D²min symmetrized over ±γxy), a 72-feature logistic regression on t=0 geometry without particle species or radii gave mean held-out AUC 0.677 within a glass and 0.601 when trained on one glass and applied unchanged to another (19 of 20 pairs above 0.5); dropping the 22 radial-shell features gave 0.613 (20 of 20 above 0.5). A single coarse-grained steric-mismatch scalar, which does use particle diameters (additive contact-angle approximation), gave mean cross-glass AUC 0.675.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-1857

Limits: 2D only, with modest accuracy (precision in the top 5% is 0.097 for the 72-feature cross-glass model); the reduced 50-feature set and the single scalar are reported from comparisons on transfer scores, with no separate selection set described. In the low-temperature polydisperse glass only 40-44% of configurations yielded within the strain window, so its target partly reflects elastic nonaffine displacement.
