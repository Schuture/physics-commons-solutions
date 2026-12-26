# PC-002220 revision report

## Result and scope

The counts do not exclude small ice-0 nuclei. In the archived mW and ML-mW configurations, 1/160 and 0/182 had four or more connected joint ring and orientational labels anywhere. The held 20-, 30- and 40-site ice-0 inserts in liquid produced just 8/270 and 9/270 hits. The largest recovered groups on those inserts had two and three sites. The test also misses sites on ice 0 attached to cubic ice. The revised claim is about observed labels, and the reported shooting fractions are conditional upper-boundary hits from selected starts. The inference of equal sensitivity of the coordinate to different polymorphs is withdrawn.

The mixed-five definition now applies to all regions. The concentration outside the ice-I core and shell uses the total less both core and shell hits. In the small sets of held ice-I controls where the detected core overlaps the insert and qualifies for the shell calculation, the mean shell-to-outside ratios are 0.921 and 0.907. The earlier enhancement claim is withdrawn.

The retrospective replay recovers 78 mW trial records from the first 6 retained crossings and 201 ML-mW records including ancestors. The stage means use 69 and 107 segments respectively, with 446 and 296 eligible frames. The corrected stage means range from 1.040 to 1.085 in the mW subset and from 0.944 to 1.112 in the ML-mW sample. They are 1.040 at mW S5 and 1.082 at ML-mW S7. These measurements apply to the specified subsamples. The replays match retained trial descriptors, and the reported tables exclude every unrecovered historical ratio.

## Verification

All 279 replayed segments matched the available historical trial fields. Recounting their 185 successful endpoints matched the full-precision final observations. For the 81 successes also in the snapshot archive, all 18 numerical descriptors matched at the archived precision. Two endpoints had a field sensitive to rounding. Independent Python reconstructions agreed with the C++ counts on 246 control and bath frames and 14 stage examples. The finite-list standard error of 0.026 for ML-mW S7 concerns the random draw of 10 of 148 eligible segments. It does not cover uncertainty among trajectories.

## Reproduction

From the submitted folder, run the following with one thread.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 analyze_ice0.py
python3 export_and_analyze.py
python3 controls.py new-recount
g++ -O3 -std=c++17 -ffp-contract=off -fno-math-errno -fopenmp water_ice0.cpp -o new-recount/engine
python3 crossings.py new-recount/engine
python3 reference.py
python3 reference.py --controls-only
```

The first Python command uses local CSVs and the Python standard library. The second regenerates all three figures along with the numbers. The third builds the control program for a coordinate-level recount. The crossing check uses the compiled engine. The last two commands independently reconstruct the masks from coordinates. README.md includes the longer MD commands, compiler options, a self-test and a data dictionary. AUDIT.md explains the archive projection, an explicit nonidentifiability example for the old summaries, and the sampling and weighting of the new observations. All input data and code for the reported numerical summaries are in the submission. In a separate copy the analysis, plotting, default reference and crossing checks produced identical data tables, JSON and PNG files. Running `python3 verify_tables.py` compared all 33 numerical table rows in solution.md to the corresponding CSV entries with no differences. The standalone fraction calculation in AUDIT.md also reproduces both highlighted trial means from the integer counts. The platform format check, `python3 check.py submission` from the parent directory, reports “format ok”. It checks the presence and format of the submission only.

## Sources and tools

* The problem, original issue, two review requests and posted files for [Physics Commons PC-2220](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2220). The original C++ engine, CSVs and analysis were the primary source. See data/archive_manifest.json for file identities.
* [Leoni, Shi, Tanaka and Russo (2019)](https://arxiv.org/abs/1907.05465) for the ice-0 and ice-I context and the [orientational threshold](https://arxiv.org/pdf/1907.05465).
* [Piaggi et al. (2022)](https://arxiv.org/abs/2203.01376) for the scope of the SCAN-based seeded result.
* [Molinero and Moore](https://arxiv.org/abs/0809.2811) for mW. [Chan et al. (2019), Table 3](https://www.nature.com/articles/s41467-018-08222-6/tables/3) for ML-mW parameters and [Table 5](https://www.nature.com/articles/s41467-018-08222-6/tables/5) for the model melting temperatures.
* [GenIce2 ice0.py](https://raw.githubusercontent.com/genice-dev/genice2/main/genice2/lattices/ice0.py) for the lattice dimensions and positions included in controls/ice0.cell.
* GNU C++ 11.4 with OpenMP, Python 3.10, NumPy, SciPy and Matplotlib. Coordinate arithmetic uses Å. The replay compiler flags disable floating-point contraction. Chaotic MD can depend on the compiler and math library. The saved counts and coordinates allow checks without repeating the dynamics.

## Still open

These data do not measure a fraction of complete reactive paths or a frequency of ice-0 layers. Classifier calibration in liquid at the relevant sizes, sensitivity of the sampling coordinate to missed channels, trajectory weighting, and a product-basin test for ice I would all matter. Short-window shooting comparisons do not resolve the effect of genuine ice-0 order on commitment. There is no extrapolation to other water models.
