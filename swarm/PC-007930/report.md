# PC-007930 revision report

## Result

This is a partial result for the two-dimensional thermal Eshelby elastoplastic model with fixed preparation R = 0.08 and barrier exponent 1.5. At zero temperature and rate 0.03 the width is 0.13562–0.13834 and plastic participation is 0.29412–0.30194 for L = 64–512, with a residual 6% decrease in stress drop. At rate 0.003 and L = 128, 256, 512 the spacing rises from 22.2 to 31.8 to 51.6 while participation falls from 0.142 to 0.124 to 0.109. Retaining the measured sizes avoids assigning limiting values or rate powers to these data.

In the zero-drive propagation scan, the mean stress just before each sample's largest quasistatic avalanche decreases from 0.79400 at L = 16 to 0.67074 at L = 384. A fit to the ten mean durations gives an effective size exponent 0.3947 ± 0.0118, which includes the shift in the starting stress. The L = 64 temperature control is separate.

The deformation temperature changes the stress drop, strain width and spatial localization differently. At rate 0.001, L = 64, going from T = 0 to 0.01 broadens the drop and lowers participation. With the original end strains participation falls from 0.16072 to 0.13093. With both records ending at strain 1.15 it falls from 0.16072 to 0.14053. In the separate 25-run sweep the trend reverses between T = 0.02 and 0.10. Common final-strain checks also show that the absolute values at high temperature are sensitive to the record length. These measurements and their uncertainties are in Sections 5.1–5.4 of the solution.

## How to reproduce

Run these commands in the directory containing `solution.md`. The analysis uses Python 3.9 or newer, NumPy and SciPy. Compiled runs additionally use Bash and GCC. Matplotlib is needed only to redraw the two plots.

```bash
bash reproduce.sh --analysis
bash reproduce.sh
python3 plot_sizes.py
```

The first command recalculates the tabulated summaries, checks the per-run replay data, independently refits the time dependence and compares the nine EPM tables and the particle table with the text. The second also compiles both C programs and repeats five EPM points. Use `bash reproduce.sh --review` for the longer reruns of the tabulated startup comparisons, AQS-trigger replays and final-strain checks. `README.md` documents the inputs and the optional production rebuild. Elapsed times are excluded from numerical comparisons. The format checker tests file presence and JSON syntax only.

## Verification

The compiled spot checks used GCC 11.4.0 with `-O3 -march=native`. The analysis used Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and Matplotlib 3.10.8. The five default EPM comparisons passed. The independent calculation from the archived summaries recovered an amplitude of 2.084597, an exponent of 0.394682 and a chi-squared of 7.481902 for eight degrees of freedom. It also verified 156 grid rows and the relation between drop width and time under constant drive. The ten tables matched the manuscript. Starting without any derived files, the analysis and plotting commands reproduced the two JSON summaries, grid CSV and both figures byte for byte.

Fresh simulations reproduced all 32 driven grid rows tabulated in Sections 5.2–5.3, the 11 temperature-sweep rows and all 17 zero-drive replay summaries. These checks compared all printed fields except elapsed CPU time. The 60 starting stresses at L = 64 in the size scan range from 0.66658 to 0.77921. For the separate temperature control the code checks that each of the 40 starting stresses and strains recurs at all seven temperatures. A repeat of the replay checks reproduced all 722 individual rows byte for byte. Eleven additional ensembles extended the strain records, and rerunning the full extension script reproduced their numerical summaries. The original particle ensembles were reanalyzed from the supplied files. The full production rebuild was not run.

## Sources and tools

The problem statement, platform issue, two reviewer requests, original C programs, commands and archived EPM and particle summaries supplied with PC-007930 are the primary materials. The numerical values come from those simulations and the same-seed reruns. I checked the arXiv titles and abstracts linked below against the platform record for the scope comparison.

- [Singh, Ozawa and Berthier, Brittle yielding of amorphous solids at finite shear rates](https://arxiv.org/abs/1912.06416) for the athermal particle comparison.
- [Rossi et al., Finite-disorder critical point in the yielding transition of elasto-plastic models](https://arxiv.org/abs/2204.10683) for the AQS model.
- [Parley and Sollich, Ductile and brittle yielding of athermal amorphous solids](https://arxiv.org/abs/2310.07843) for the mean-field setting.
- [Wan and Berthier, Thermal softening of the yield stress in glasses with different stability](https://arxiv.org/abs/2610.16424) for the distinction between peak softening and the subsequent drop.
- [Richard et al., Bridging necking and shear-banding mediated tensile failure in glasses](https://arxiv.org/abs/2212.10102) to distinguish tensile failure from simple shear.

## Limitations

The original recording windows and the extended runs share seeds. They should not be counted as independent ensembles. Six samples contribute to each largest driven grid point and to the largest size in the replay fit. The between-size fit errors are nominal errors based on the printed standard errors. Propagation at matched starting stress, the large-size slow-drive behavior and the dependence of any crossover size on temperature and rate remain open. The limited two-dimensional particle results do not establish the localization crossover in atomistic or three-dimensional glasses.
