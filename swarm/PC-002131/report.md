# PC-002131 revision report

## Main result

Mean observed inter-event interval (IEI) binning can yield reproducible effective exponents near 3/2 and 2 over specified finite ranges. This is a partial result for one stationary subcritical branching population, with Poisson offspring and immigration in the local scans, an exponential filter, white Gaussian measurement noise and one marked maximum per excursion above cutoff. The revised title and claim are in [the solution](solution.md), [issue text](issue.md) and [result record](result.json). [The response](RESPONSE.md) addresses all three requests.

* At m = 0.9998, h = 0.5, filter time 5, noise ratio 1.3 and cutoff 2.85, four of five reviewer records and five of five fresh records pass the original strict screen at one rounded IEI. Each of the ten meets both marginal targets at all five widths between 0.90 and 1.10 IEIs. Only one meets the strict screen throughout. At 240 million samples the fresh means are 1.629, 2.049 and 1.935 for the size, duration and conditional-size slopes. At this length four of five fresh records pass the strict screen at all three widths 0.9, 1 and 1.1 IEIs, with the same count for exact and rounded widths. The lower-cutoff size fit differs substantially from fits over short bounded intervals.
* At m = 0.999, noise ratio 1.5 and cutoff 2.5, the original table contains three drive values. The short-window pair is stable on all seven tested widths from 0.8 to 1.2 IEIs on 5/5 fresh records at h = 0.1 and 0/5 each at h = 0.5 and 5. The nearby scans vary branching ratio, drive, cutoff and width together. All fresh seeds met the marginal targets on both fitting ranges at 38/279 settings at one IEI, 25/279 over five nearby widths and 16/279 over seven. Only two settings passed the strict screen on every fresh seed at one IEI, both at the reviewer parameters with cutoff 2.80 or 2.85.
* A separate fixed comparison at m = 0.9995, noise ratio 1.3 and drives 0.4, 0.5 and 0.6 gives 14/15 records meeting the original marginal targets on both supports at every one of seven cutoffs and five widths. The single miss has a duration estimate of 2.2022. Repeated binnings of a path are dependent.
* The calibration uses uncapped size counts and the same duration range for the conditional-size slope. Rounding the six lineage deviations outward gives ranges of [1.35,1.65], [1.70,2.30] and [1.55,2.45] with both KS distances strictly below 0.10. It admits 6/6 lineage, 4/5 raw-spike and 2/143 original core rows. The duration comparison favors the lognormal even on a true lineage (z = −74.5). It is only descriptive.
* The fixed-width capacity bound follows from the gap between peaks. The [derivations](DERIVATIONS.md) also give the discrete renewal analysis and support-matched population projections. The drive exponents below unit normalized drive are credited to the ABBM literature.

## Reproduction and verification

Run these commands from the solution folder. The audit and the table check only use Python's standard library (Python 3.10 or newer). The analysis also needs the numerical packages listed in [requirements.txt](requirements.txt). Simulation uses a C++17 compiler.

```sh
bash run_all.sh --audit
python3 verify_tables.py
bash run_all.sh --analysis
```

Use `bash run_all.sh --replay` for the five reviewer records and three historical neighboring records. The `--review` option regenerates the new simulations and controls. The `--all` option regenerates the historical grid too. See [the data guide](data/README.md) for seeds, supports and the file map. For this revision the original 214 summary rows and 37 PMFs were retained. The 11 controls and the relevant original trajectories were rerun. The unrelated historical grid was not simulated afresh.

The numerical checks compare the original recording procedure with the new extraction at 75 reviewer binnings, reconstruct the historical control columns and check the population duration calculation and sensitivity grid. The original driver reproduced all 120 saved replay rows byte for byte. Independent SciPy fits to the stored counts for 12,210 scan and 1,665 replication rows differed from the C++ fits by less than 2.6 × 10⁻⁷. The comparison includes both pairs of exponents and KS distances, the conditional-size slope and matching missing values. For each quantity used in the screens, even the closest finite estimate to any boundary has more clearance than the largest observed refit difference for that quantity.

Rebuilding from the 45 primary files in a separate directory reproduced the 32 derived files byte for byte, including all seven figures. The independent audit passed, including the 960 sensitivity rows and all 540 length and rounding comparisons. The table check found zero discrepancies in 507 numeric entries at the displayed precision. It checks the manuscript against the data. The histogram refits check the fitted numbers themselves.

## Sources consulted

The primary record was the supplied problem, posted issue, three review requests, original solution, C++ and Python sources, result files and data. Literature and mathematical reference checks used web search and direct reading.

* [Colaiori, Exactly solvable model of avalanches dynamics for Barkhausen crackling noise](https://arxiv.org/pdf/0902.3173), especially §§2.4.4, 4.1 and 4.3, for ABBM and its drive normalization.
* [Pakes (1971)](https://doi.org/10.1017/S1446788700010375) and [Zubkov (1972)](https://doi.org/10.1137/1117018) for critical branching with immigration and life periods. [Karamata theory](https://encyclopediaofmath.org/wiki/Karamata_theory) for the Tauberian step.
* The three related results in the problem record are [Villegas et al.](https://arxiv.org/abs/1902.10465), [Pausch](https://arxiv.org/abs/2109.10292) and [Pinheiro Neto, Spitzner and Priesemann](https://arxiv.org/abs/1910.09984). They concern excursion area, temporal binning and sampling or overlap.
* Computation used the supplied simulator and purpose-written C++ and Python drivers, g++ 11.4, Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, pandas 2.3.3, Matplotlib 3.10.8, Bash and gzip. Ruff was used for formatting and static checks of the table verification program. Simulation and numerical work were pinned to one CPU core.

## What remains open

The fits are support-dependent projections with finite tolerances. They do not establish asymptotic criticality. A full filtered, noisy joint law, the asymptotic mean-size exponent in the diffusive level-crossing regime and the coupled limit of growing width and branching ratio remain open here. No general conclusion is drawn for colored noise, changing drive or multi-channel arrays.
