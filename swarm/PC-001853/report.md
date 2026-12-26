# PC-001853 revision report

## Main result

The claim is partial. In the primary N = 1,000 sample the ratio of local activity onset rates with and without a recently active neighbour rises from 1.51 ± 0.10 at T = 0.300 to 43.69 ± 7.24 at T = 0.095. The comparison is conditional on a site being inactive in the preceding slice. The raw share of onsets without a nearby mark rises from 0.020 to 0.794. Both facts are consistent because almost all inactive site-time at T = 0.095 has no active neighbour.

The earlier inference about annihilation of a continuing excitation has been withdrawn. A permanent displacement can give a one-slice mark. In the synthetic example, none of the three steps returns, and the actual analyzer counts switches in 1/1 isolated and 2/2 neighbouring exposures. The experiment is a check of the detector, separate from the liquid data.

The original rate table is unchanged. The recalculation for T ≤ 0.150 gives pooled per-slice switch-off probabilities 0.816–0.872 for the primary indicator and 0.958–1.000 for bond breaking at threshold 0.70, width 20. Excluding the bond row with only three active exposures gives 0.958–0.975. Filtering all rows by at least 10 switches in each class keeps 129/154 and gives a descriptive ratio range of 0.7669–1.3756. The old low examples had 3 and 8 unfacilitated switches.

## Reproduction

[The platform text](issue.md), [analysis](solution.md) and [reply](RESPONSE.md) accompany the code and measurements. Run these commands from this folder.

```bash
python3 audit_rates.py
python3 seed_check.py --verbose
python3 verify_tables.py
python3 fit_scales.py
python3 plot_rates.py
bash run_all.sh --fixture
bash run_all.sh --quick
```

The audit recovers the integer number of current active marks from each rounded density and the known schedule. It uses transition balance to obtain the preceding active exposure. The class split in the aggregate audit uses the recorded ratio and is a consistency calculation. The separate per-seed file contains direct C++ counts from selected reruns and permits a check of the rate estimates and jackknife errors without using that inversion. To regenerate the saved seed sample at one temperature, use `bash run_all.sh --recount 0.300`. Omit the temperature to replay the selected sample. Full molecular dynamics and export use `bash run_all.sh`. Outputs go to a separate work directory. Floating-point trajectories can be hardware and compiler dependent.

The archived online bond columns in `relaxation_times.csv` predate the cutoff correction. I separated the fixed-radius cage used for scattering from the diameter-scaled list used for bonds in `sim_2d_swap.cpp`. The four T = 0.300 relaxation seeds in Block 2 of `run_all.sh` reproduce the archived scattering crossing at 5.780532958963517 and the final value −0.0000535495. I use the scattering fit only for the temperature scale. The bond results in the revised claim use `control_cb_esh.cpp`.

## Sources and tools

I used the supplied problem and platform record, numbered review, original simulation and analysis sources, rate tables and figures. I checked three papers linked by the problem.

- [Keys et al., Phys. Rev. X 1, 021013 (2011), pp. 13–14](https://arxiv.org/pdf/1107.3628) discuss the distinction between an excitation and an intermittent change in state.
- [Chacko et al., Phys. Rev. Lett. 127, 048002 (2021)](https://arxiv.org/pdf/2103.01852) discuss longer-range elastic facilitation.
- [Scalliet, Guiselin and Berthier, Phys. Rev. X 12, 041028 (2022), §§III.2 and VI](https://arxiv.org/html/2207.00491v3) give the reference temperature scales and earlier observations of sparse relaxation and growth.

The code was tested with Bash, GCC 11.4.0 in C++17 mode, Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and Matplotlib 3.10.8. The probability and saved seed checks require only the Python standard library.

## Verification and limits

The 19 distinct trajectories in the rate recount check 37 of 154 rows, including both extrema and both examples singled out in review. All four pairs of fractions agree with the aggregate reconstruction. At T = 0.150 the five displacement runs give 19,033/23,326 pooled switch-offs for the primary definition. The three independently recounted bond runs at T = 0.150 give 243/251 and 610/639 switch-offs, or 853/890 pooled. The rate exporter reproduces every archived field for these 37 rows. The full 154-row audit uses the distributed data.

The original rate tables are unchanged. In a clean copy, all 35 numerical rows in the five solution tables matched the data. Figure 1 regenerated identically. The permanent-step test and the independent event-mask check passed. Recompiling all three C++ programs with `bash run_all.sh --recount 0.300` and replaying the three main seeds reproduced all 11 selected rows at that temperature. The three-temperature smoke test passed. Its activity and control logs agree byte for byte with the original smoke-test logs. The change to the cage used for online scattering leaves those mobility counts unchanged. The full simulation campaign was not repeated.

The cold simulations sample early relaxation and the estimate at 0.085 is especially unstable. Smoothing and persistence introduce forward lookahead in the primary indicator. Neighbour conditioning leaves open shared local propensities and distant elastic triggering. No conclusion is drawn about constrained state loss, the trend at the operational glass temperature near 0.070, or a 3D liquid.
