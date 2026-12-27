# Analysis inputs

* `lattice_lags.json` contains the 33 run identifiers, settings, run diagnostics and all 237 printed lags from `lattice_runs` in the posted PC-013896 `matching_summary.json` (original SHA-256 `d3a39896cea1f5427d9e3353360f6b39c1fb524ca0ff96a9d40629f7fde7df7f`). Fields derived by selecting lags, rescaling and fitting were omitted. Names ending in `.log` identify records. They are not paths to required files. These inputs allow a reanalysis at the precision of the reported lag tables. The original submission supplies neither those full time histories nor enough seed and startup information for a bitwise rerun of the historical simulations.
* `bonanno_ancillary.csv` contains selected rows from the [logarithmic](https://arxiv.org/src/2308.01287v3/anc/sphaleron_rate_2p1QCD_vs_T_ans_log.dat) and [power-law](https://arxiv.org/src/2308.01287v3/anc/sphaleron_rate_2p1QCD_vs_T_ans_pow.dat) tables of C. Bonanno, F. D'Angelo, M. D'Elia, L. Maio and M. Naviglio, [*Sphaleron Rate of Nf=2+1 QCD*, Phys. Rev. Lett. 132, 051903 (2024)](https://doi.org/10.1103/PhysRevLett.132.051903), [arXiv:2308.01287v3](https://arxiv.org/abs/2308.01287v3). The first column is the **integer temperature in MeV**. The four remaining columns are the value and quoted error of each dimensionless fit. We joined on temperature, keeping 200–10000 MeV in 10 MeV increments and also 365 MeV. These rows are correlated fit evaluations. The five lattice measurements in Table II are separate inputs in `match_and_analyze.py`.

For checking the extraction, the original ancillary files (including their line endings) have SHA-256 digests `7c002cc8fa3daebb96fbf5d63df84272eeefe54303f9d8b371d7ae2938feddfc` (log) and `5efc656f16258320187dadf35883b7b57915302a0dd27afc9b6ee0493032458f` (power).

The [Lattice 2023 poster](https://indico.fnal.gov/event/57249/contributions/270661/attachments/169511/227503/PosterLattice2023.pdf) by M. Barroso, G. D. Moore and J. H. Weber supplies the preliminary parameters of Eq. (7). We evaluate its continuum term using our own fixed-three-flavor running. No points were digitized from its Fig. 4. Table III of [Moore and Tassler](https://arxiv.org/pdf/1011.1167) supplies the Hamiltonian comparison values. The pure-gauge reference, used only as a check, is Table 2 of [Barroso Mancha and Moore](https://arxiv.org/pdf/2210.05507), at fixed temporal extent 10.

## Optional source audit

With local copies of the original posted summary and the two unmodified ancillary files linked above, run the following command from the revised folder, replacing the arguments with the corresponding file and directory. Either option may be used separately.

```sh
python3 inputs/audit_sources.py --original ORIGINAL_SUMMARY_JSON --ancillary DIRECTORY_OF_DAT_FILES
```

The audit compares digests and the individual numeric records, including all settings and lag entries retained from the historical summary and both curves and their errors at 982 temperatures. The ordinary reproduction commands in the solution work offline without these external copies.

## Independent check at fixed conductivity

The files in `spacing/` contain new simulations at $s=\sigma_c/(N_cg^2T)=0.10$. They are separate from the historical fit. For each size $N_s=9,12,15$ and chain index $j$ starting at 1, `run_spacing.py` sets the seed option to $13896000+100N_s+j$. The C++ program uses a single `mt19937_64` stream with seed `2654435761 * seed + 1`. Each CSV stores the cooled Chern–Simons number relative to the start of its measurement window. Each matching text log retains the C++ summary apart from the wall time. The `max_gauss_ham` field is unused in the unprojected `bodeker` mode.

With $A=18/N_s$ we set $ag^2T=A/3$, $\sigma_c a=0.1 A$, and the measurement evolution step $\delta t/a=0.075/A$. The thermalization time from cold links and Gaussian electric fields is $60/A$ in lattice units, or six damping times. Thermalization and the gap between the two windows use steps of $\min(0.04,\delta t/a)$. The gap is about 10 lattice time units, rounded to an integer number of steps. It has different lengths in $N_cg^2T$ units across spacings. We group both windows before estimating sampling errors.

Each window has 16 intervals of 20 evolution steps. Snapshots undergo Wilson cooling with the exponential update (`cool_fast=0`), depth $1.6875/A^2$ in lattice units and maximum flow step 0.046875. We use a single Simpson panel, the improved magnetic field and the four-point electric field. This choice matches the bare smoothing depth in units of $(N_cg^2T)^{-2}$ across the three new spacings. The depth at $A=1.5$ is 0.75, compared with 1.50 for the original pilot. It is a new comparison with common settings across sizes.

`analyze_spacing.py` checks all six lags in every history against the corresponding C++ summary. The C++ errors describe the two windows within one chain. For the reported errors, we instead use the sample standard deviation of the independent chain means divided by the square root of their count. `spacing_chains.json` includes the input settings, per-window squared displacements and chain means. `spacing_check.csv` reports all lags, bare and rescaled rates and errors, and the minimum and maximum mean after omitting one chain at a time. The lag estimates from a given chain are correlated. The new histories enter only the sensitivity analysis. Their primary central values provide the three additional normalization scenarios described in Section 2.3. The 23-run fit is unchanged.

## Paired cooling check at the pilot spacing

`pilot_depth_N12_chain*.csv` and the corresponding logs repeat the $A=1.5$ seeds, with only the cooling depth changed from 0.75 to 1.50. Cooling acts on a copy of each gauge configuration. The uncooled evolution and random stream stay fixed. The analysis checks that both sets have identical printed electric and plaquette diagnostics per chain. `paired_cooling.csv` gives the mean at each depth and the mean and standard error of the within-chain differences (deeper minus shallower) at each lag. The deeper measurements reuse the same chains, so they are excluded from the count of independent chains and from the matched-depth spacing comparison. The simulation command in Section 6 regenerates both depths.
