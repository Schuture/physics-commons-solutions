# PC-005025 revision report

## Result

This is a partial answer for the submitted lossy 2D TM square grids with normalized dipole power. Both review points were confirmed.

The earlier finite-penalty gap was an internal diagnostic. At design sides 3, 4, 5, 6 and 8, the posted upper values exceed the relaxation optimum by approximately 0.0001684, 0.0003527, 0.0002630, 0.0002419 and 0.0001287. The revised sparse solver eliminates the non-design field exactly at the level of lifted moments. It gives checked dual upper bounds with relative excess below 0.00000366 at sides 2, 3, 4, 5, 6, 8 and 12. Independently checked lower and upper witnesses enclose the SDP optimum within absolute width 0.000000015 at each of those sizes.

Clarabel was run on two exactly reduced formulations. Its polarization formulation retains one dense PSD cone. Its design-field formulation splits into multiple blocks with merging disabled. The original 32.7–71.9× time and 5.4–30.9× total RSS factors compared against an uncompressed model with different errors. They have been withdrawn as evidence of a general advantage.

The main timing comparison calibrates only the final sparse barrier parameter against pilot errors for sides 3 through 6. A separate tighter-gradient sweep covers side 2. The measured excesses match within 1.2% of each other. The following ratios divide the reduced polarization Clarabel median by the calibrated sparse median. A ratio below one favors Clarabel.

| Design side | CPU ratio | Peak RSS ratio |
| ---: | ---: | ---: |
| 2 | 0.25 | 1.03 |
| 3 | 0.59 | 1.04 |
| 4 | 0.83 | 1.19 |
| 5 | 2.54 | 2.15 |
| 6 | 7.93 | 5.76 |

Both times include construction, elimination, optimization and a common upper-bound check in fresh single-thread processes. The solution reports wall seconds, CPU seconds, peak resident memory in MiB and the separate cost of reference generation. The matched-error timings exclude calibration. The fixed schedule is also reported so that success on these instances can be checked without tuning to reference errors.

A secondary comparison uses the active chordal formulation in field coordinates. The same error-based calibration matched its achieved excess within 4.2% at sides 3, 4, 5 and 6. At side 6 this model used 36.608 CPU seconds and 683.5 MiB compared with 1.206 CPU seconds and 76.8 MiB for the sparse method calibrated to it. These are medians of three post-pilot runs. The polarization model is the faster reduced Clarabel baseline.

At side 8 a single additional polarization Clarabel run used 202.355 CPU seconds and 3,583.2 MiB. A fixed sparse run used 5.006 CPU seconds and 77.2 MiB. Both met the common accuracy target with excesses bounded by 1.539e-6 and 8.471e-7 respectively. A single calibrated sparse run used 5.571 CPU seconds and 77.7 MiB, with excess at most 1.535e-6 and mismatch below 0.28% of the Clarabel excess. Single measurements are excluded from the median ratios.

## Reproduction

From this folder use the standard-library verifier with integer enclosures. The first command checks just side 5. The second checks all seven sizes.

```sh
python3 -I -S -B portable.py --N 5
python3 -I -S -B portable.py
```

For the original numerical environment, install the pinned packages and run the following in a copy of the submission folder.

```sh
python3 -m pip install -r requirements.txt
python3 -B replay.py --compact
python3 -B analyze_and_plot.py --check
make test
```

The replay reconstructs the field-coordinate dual certificates with 192-bit Arb balls and checks the saved polarization moments separately. The analyzer checks the generated tables against the per-process logs. The C kernel and the equivalence of the formulations are tested by `validation.py`. The study commands for new optimizer runs, separate pilot calibration and repeated measurements are in `README.md`. See `CERTIFICATES.md` for the independent proof checks. Timing and peak memory are empirical observations subject to machine and scheduling variation.

## Verification results

In a clean copy, both independent checks accepted all seven reference brackets and the upper witnesses from 97 solver records. This count includes repeated outputs and the nominal 1e-4 sensitivity runs. One of those sensitivity runs at side 6 had a valid upper bound outside the accuracy target. The separate failed default-merge field run had no certificate and was excluded. The replays distinguish feasibility from closeness to the optimum.

Fresh runs at side 5 reproduced the saved reference multipliers and endpoints, fixed sparse output and both reduced Clarabel results. Recomputing the six polarization-calibrated and four field-calibrated sparse runs from their pilots reproduced all stages, multipliers and upper endpoints. The five vacuum pilot points were reproduced as well. The legacy run at side 5 reproduced the old center power of 2.6493402155 and upper estimate of 2.6492260342. Four invalid witnesses or endpoints were rejected. The generated tables, JSON summaries, symbolic counts and plot matched the included files.

## Inputs and tools

* The supplied Physics Commons problem, posted issue, reviewer requests and original solution, code and numerical archive determine the family of instances and the claims under review.
* [Gertler et al., Many Physical Design Problems are Sparse QCQPs](https://arxiv.org/pdf/2303.17691) provides the local formulation and the context for a chordal comparison.
* [Clarabel chordal decomposition](https://clarabel.org/stable/user_guide_chordal/) documents the options used for the reduced conic models. The logs record which cones actually split.
* [Python-FLINT complex ball matrices](https://python-flint.readthedocs.io/en/latest/acb_mat.html) documents the high-precision matrix operations used for the dense reference check.
* Local tools include CPython 3.10.19, GCC, Make, NumPy 2.2.6, SciPy 1.15.3, Clarabel 0.11.1, python-flint 0.9.0, Matplotlib 3.10.8 and Ruff. The independent integer verifier uses Python's standard library.

## Scope left open

Reference construction and verification of primal moments use dense arrays. The upper certificates can be checked independently, but the sparse iteration has no established low-memory rule for stopping at a specified true objective error on new instances. The comparison covers a small range of sizes, and the factor fronts grow. No extrapolation is made to very large systems, lossless or high-contrast media, or full-vector 3D Maxwell. The gap from the SDP to the best physical binary design is separate from numerical error.
