# PC-001857 revision report

The original energy criterion can mistake a reversible reduction of residual stress for a local rearrangement. The corrected analysis uses a drop in stress along the drive and a failed one-increment reversal. It reports ranking of the residual location conditional on a detected event and separately measures cumulative motion. We withdraw the earlier plastic interpretation of the seven PIPL_lo samples.

## Main result

At 400 particles, the new detector accepted 1,455 of 1,530 stress candidates in 40,680 forward increments. Of 285 configurations, 233 had an event in the positive direction, 225 in the negative direction and 223 in both. Applying the former energy-or-stress rule on these trajectories would flag 192 configurations on the first increment. The corrected rule accepts 15. Among the 189 initial increments that would be flagged only by energy, 180 returned below the residual threshold. In the posted metadata, 188 samples had first-step flags.

For the two-sign first-event residual, the 72 geometry inputs gave mean held-out AUC 0.630 within and 0.582 [0.559, 0.604] across four ensembles. The interval resamples whole test configurations while keeping models fixed. Eleven of 12 directed transfers exceeded 0.5. The 50-input version gave 0.578 across ensembles, and the diameter-dependent mismatch gave 0.613. Excluding configurations with an accepted first step left 208 samples and transfer AUC 0.583 for the 72 inputs. Five fixed split seeds gave a transfer range of 0.575 to 0.589 for this event ranking. The original third-event-or-end displacement, now measured with corrected event times, gave 0.679 within and 0.607 across all five ensembles.

None of the 55 new 400-particle PIPL_lo samples had events under both signs. The untrained positive angle score gave cumulative displacement AUC 0.776 among the 50 with no detected event. This evidence does not resolve plasticity in this preparation.

## Reproduction

The inputs are fresh realizations of the eight listed ensembles. The submission contains the replacement simulation header, generator, seed and protocol manifest, raw data archive with checksums, evaluators and tests. From the submission folder, `make verify` performs a quick check of the released archive and tables. For a full analysis, use the versions in `requirements.txt`, then run

```bash
python3 pack_data.py --data data
make results DATA=data OUT=results
make refinement DATA=data OUT=results
make splits DATA=data OUT=results
```

For generation from scratch, run `make gen_aqs` and `python3 generate.py --out regenerated`. Substitute `DATA=regenerated` in the analysis commands. `DATA.md` describes the replay option, formats, compiler settings and independent checks.

## Checks

All 23 files supplied from the prior submission matched the Git blob identifiers of the linked problem folder. `posted_record.py` checks the posted tree inventory offline. The new engine compiled with the supplied Makefile. The eight literal commands in `generation_commands.sh` matched the printed manifest commands. A new build regenerated configuration 0 in each of the eight ensembles byte for byte from its seed. A separate same-increment replay from its unloaded snapshot also reproduced all four files in each case. Spot regeneration also matched KA2D 31, PIPL_lo 43 and KAWCA2D 1. On the small strain-step refinement set, counts changed from 46 to 52, and two first-event locations had very low overlap. See section 2 of `solution.md` for the threshold and resolution checks.

The archive contains 1,292 members, verified against their individual checksums and compared with the generated files after extraction. A clean build using the extracted data reproduced the event tables. A second calculation reconstructed the three first-event fields from the stored positions for all 509 first events, with maximum absolute error below 6.7 × 10⁻¹⁶. The score checks reproduced 154 geometry-model AUCs and 77 angle-score AUCs within 6 × 10⁻¹⁷. The supplied platform check verifies format only.

## Sources and tools

- The problem, previous issue and three review requests determine the scope. The posted [source record](https://github.com/Schuture/physics-commons-solutions/tree/f18f0132ca4aaa56c08872b9d7668728d8686abc/swarm/PC-001857) provides the original generator interface, feature definitions, metadata and evaluation protocol. The inventory and the columns needed to reproduce the historical audit are included.
- [Falk and Langer](https://journals.aps.org/pre/abstract/10.1103/PhysRevE.57.7192) give the basis for nonaffine residuals. [Ozawa et al.](https://journals.aps.org/prresearch/abstract/10.1103/PhysRevResearch.2.023203) describe the polydisperse inverse-power model. [Tong and Tanaka](https://pmc.ncbi.nlm.nih.gov/articles/PMC6898187/) motivate the diameter-dependent angular comparison.
- The context is the structural-indicator benchmark of [Richard et al.](https://arxiv.org/abs/2003.11629) and orientation-dependent prediction by [Fan and Ma](https://www.nature.com/articles/s41467-021-21806-z). [Minamitani et al.](https://www.nature.com/articles/s41467-025-63424-z) study elastic response in amorphous silicon. [Wu et al.](https://www.nature.com/articles/s41467-025-66923-1) study vibrational-mode geometry in three dimensions.
- The numerical tools are GCC with C++17, Python, NumPy, SciPy, pandas, scikit-learn and Matplotlib. The archive and integrity checks use Python's standard library.

## Remaining questions

The stress screen can miss small or competing rearrangements. Reversal is defined on a single finite increment and may itself induce motion. The learned rankings have no calibration for absolute event probabilities. Larger samples, further preparations, other directions and three-dimensional glasses require additional tests.
