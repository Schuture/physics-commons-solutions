# PC-1857: Unloaded geometry ranks first-event shear rearrangement sites above chance across four 2D model glasses, with modest accuracy

In fresh 2D athermal quasistatic shear simulations across five N=400 ensembles (285 configurations, using the supplied replacement `glass2d.hpp` and a detector requiring both a signed shear-stress drop and failure to return after reversing one strain increment), 223 of 285 configurations had a confirmed event in both ±γxy directions: KA2D (37/38), KAWCA2D (55/55), PIPL_hi (49/50), and HARM2D (82/87). The fifth ensemble, `PIPL_lo`, had 4 positive-direction, 1 negative-direction, and 0 of 55 two-direction events; the earlier plastic interpretation of seven previously selected `PIPL_lo` configurations is withdrawn.

Conditional on confirmed two-sign events across the four eligible ensembles (154 training, 69 test configurations), L2 logistic regression on 72 unloaded geometric features (without particle species or diameters) ranked the top 5% of the two-sign first-event return residual (`y_cycle1_iso`) with mean held-out ROC-AUC **0.630** [95% CI 0.599, 0.660] within ensemble and **0.582** [0.559, 0.604] across ensembles (**11 of 12** directed pairs above 0.5). Dropping the 22 radial-shell features (50 inputs) gave 0.628 within and **0.578** [0.555, 0.602] in transfer (11 of 12 above 0.5). A single coarse-grained steric-mismatch angle score, which uses particle diameters (additive contact-angle approximation), gave **0.613** [0.580, 0.645] both within ensemble and in transfer (12 of 12 above 0.5). Ranking the forward first-event displacement (`y_drop1_iso`) gave transfer AUC 0.588 (72 inputs), 0.588 (50 inputs), and 0.621 (angle score).

On the retained five-ensemble cumulative third-event-or-end target with corrected event times (`y_cum3_iso`, which includes reversible elastic nonaffine displacement), 72 inputs gave 0.679 within and 0.607 in transfer (20 of 20 pairs above 0.5), 50 inputs gave 0.624, and the angle score gave 0.660. In `PIPL_lo`, the untrained angle score gave cumulative-displacement AUC 0.770 on all 55 samples and 0.776 [0.752, 0.800] on the 50 without any detected event.

Full text: [solution.md](solution.md). Reproduction guide: [DATA.md](DATA.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-1857

**Limits:** 2D only, with modest ranking accuracy (mean top-5% precision on the first-event return residual is 0.086 for the 72-feature cross-glass model and 0.074 for the angle score, vs 0.050 prevalence). Scores are conditional on confirmed two-sign events above the stress screen (14 of the 555 first increments outside the stress screen still failed to return) and do not estimate unconditional yield probability. First-event counts and locations can depend on the strain step (halving δγ on 20 test branches changed counts from 46 to 52, with low overlap on two branches). Exploratory N=1024 cross-size tests have small eligible test counts (4 HARM, 2 KAWCA; 1 of 12 `PIPL_lo_1024` with both signs) and do not establish size convergence. Because the archived realizations are newly generated from the supplied `glass2d.hpp`, differences from the initial posting cannot be attributed solely to the detector. Unconditional rearrangement probabilities, orientation-dependent shear response, and 3D or network glasses remain open.

**Reproduction:** This folder supplies [glass2d.hpp](glass2d.hpp), [Makefile](Makefile), [gen_aqs.cpp](gen_aqs.cpp), [data.zip](data.zip) (all 1,292 configuration, label, trace, and first-event snapshot files indexed in [data_index.csv](data_index.csv)), and all audit, evaluation, plotting, and validation scripts. Run `make verify` for a quick standard-library check of the archive and result tables, or extract and rerun the full pipeline with:

```bash
python3 pack_data.py --data data
make results DATA=data OUT=results
make refinement DATA=data OUT=results
make splits DATA=data OUT=results
```

To recompile and regenerate all 323 configurations from seeds instead, run `make gen_aqs && python3 generate.py --out regenerated` (or `sh generation_commands.sh`). See [DATA.md](DATA.md) for environment details and replay options.
