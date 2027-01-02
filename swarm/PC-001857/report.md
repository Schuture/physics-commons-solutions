# PC-001857 revision report

The original energy criterion can mistake a reversible reduction of residual stress for a local rearrangement. The revised analysis uses a signed shear-stress drop together with a failed one-increment reversal check, reports local ranking of the first-event return residual conditional on confirmed events in both shear signs, and separately retains the cumulative displacement comparator with corrected event times. The earlier plastic interpretation of the seven previously selected `PIPL_lo` samples is withdrawn.

## Main result

At 400 particles, the revised detector accepted 1,455 of 1,530 stress-drop candidates in 40,680 forward increments across 285 fresh realizations. Of 285 configurations, 233 had an event in the positive direction, 225 in the negative direction, and 223 in both. Applying the former energy-or-stress rule on these trajectories would flag 192 configurations on the first increment, compared with 15 for the corrected rule. Among the 189 initial increments flagged only by energy, 180 returned below the residual threshold. In the historical metadata, 188 samples had first-step flags.

For the two-sign first-event return residual (`y_cycle1_iso`) across the four eligible ensembles (KA2D, KAWCA2D, PIPL_hi, HARM2D; 154 train and 69 test configurations), the 72 unloaded geometric inputs gave mean held-out ROC-AUC 0.630 [0.599, 0.660] within ensemble and 0.582 [0.559, 0.604] across ensembles (11 of 12 directed transfers above 0.5; mean transfer top-5% precision 0.086 vs 0.050 prevalence). Removing radial shells (50 inputs) gave 0.628 within and 0.578 [0.555, 0.602] across ensembles, and the single diameter-aware smoothed angular mismatch gave 0.613 [0.580, 0.645] within and in transfer (12 of 12 above 0.5; transfer top-5% precision 0.074). Ranking the forward first-event displacement (`y_drop1_iso`) gave transfer AUCs 0.588 (72 inputs), 0.588 (50 inputs), and 0.621 (angle). Excluding configurations with an accepted first step left 208 samples and transfer AUC 0.583 for the 72 inputs. Five grouped split seeds (101–105) gave a transfer AUC range of 0.575 to 0.589 for 72 inputs. The retained third-event-or-end cumulative displacement target (`y_cum3_iso`, measured with corrected event times and including reversible elastic motion) gave 0.679 within and 0.607 across all five ensembles (20 of 20 pairs above 0.5) for 72 inputs, 0.624 for 50 inputs, and 0.660 for the angle score.

None of the 55 new 400-particle `PIPL_lo` samples had confirmed events under both signs (4 positive, 1 negative, 0 both). The untrained positive angle score gave cumulative-displacement AUC 0.770 on all 55 samples and 0.776 [0.752, 0.800] among the 50 with no detected event.

## Reproduction

The submission folder supplies the replacement simulation header (`glass2d.hpp`), `Makefile`, generator (`gen_aqs.cpp`), seed and protocol manifest (`ensembles.csv`, `generate.py`, `generation_commands.sh`), raw data archive (`data.zip`, 1,292 files indexed by `data_index.csv`), evaluators, validation scripts, and updated `README.md`. From the submission folder, `make verify` performs a quick offline standard-library check of the archive and result tables. For the full analysis, install `requirements.txt` and run:

```bash
python3 pack_data.py --data data
make results DATA=data OUT=results
make refinement DATA=data OUT=results
make splits DATA=data OUT=results
```

To regenerate from seeds instead, run `make gen_aqs` and `python3 generate.py --out regenerated` (or `sh generation_commands.sh`), then substitute `DATA=regenerated` in the analysis commands. `DATA.md` documents the replay option, binary formats, compiler flags, and independent checks.

## Checks

The 23 non-README files supplied from the initial submission match the Git blob identifiers recorded in `posted_record.json`, whose 24-member Git tree hash (including `README.md`) is verified offline by `posted_record.py`. `make all` compiles `gen_aqs` and `test_engine` with zero warnings under GCC 11.4 (and both pass `-fsanitize=address,undefined -Wshadow`), and `./test_engine` matches `engine_checks.json` exactly. Regenerating all 323 configurations from seeds and replaying shear from all 323 archived unloaded `.cfg` snapshots each reproduced all 1,292 members of `data.zip` byte for byte against `data_index.csv`. Extracting `data.zip` and running `make results`, `make refinement`, and `make splits` reproduced all 37 generated tables, JSON files, and figures byte for byte. `audit.py` reconstructed the three first-event fields from stored snapshots for all 509 first events with maximum absolute error below 6.7 × 10⁻¹⁶, and `validate.py` reproduced all 154 geometry-model AUCs and 77 angle-score AUCs within 6 × 10⁻¹⁷. On the half-step refinement diagnostic (20 sign branches), counts changed from 46 to 52, with median top-20 overlap 20/20 but low overlap on two branches (`solution.md`, section 2).

## Sources and tools

- The original submission [source record](https://github.com/Schuture/physics-commons-solutions/tree/f18f0132ca4aaa56c08872b9d7668728d8686abc/swarm/PC-001857) provides the initial generator interface, feature definitions, historical metadata, and evaluation protocol.
- [Falk and Langer](https://journals.aps.org/pre/abstract/10.1103/PhysRevE.57.7192) introduce the nonaffine residual $D^2_{\min}$. [Ozawa et al.](https://journals.aps.org/prresearch/abstract/10.1103/PhysRevResearch.2.023203) describe the 2D polydisperse inverse-power model. [Tong and Tanaka](https://pmc.ncbi.nlm.nih.gov/articles/PMC6898187/) motivate the diameter-aware angular mismatch descriptor.
- Context comes from [Richard et al.](https://arxiv.org/abs/2003.11629), [Fan and Ma](https://www.nature.com/articles/s41467-021-21806-z), [Minamitani et al.](https://www.nature.com/articles/s41467-025-63424-z), [Wu, Barrat, and Kob](https://www.nature.com/articles/s41467-025-66923-1), and [Wang et al.](https://arxiv.org/abs/2605.20847).
- Numerical tools: GCC 11.4 (C++17), Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, pandas 2.3.3, scikit-learn 1.7.2, and Matplotlib 3.10.8.

## Remaining questions

The stress screen can miss small or stress-compensated rearrangements, reversal is tested over a single finite increment and can itself induce motion, and individual first-event counts and locations can depend on the strain step. The learned rankings do not calibrate unconditional rearrangement probabilities. Larger system sizes, further glass preparations, orientation-dependent shear response, and network or three-dimensional glasses remain open.
