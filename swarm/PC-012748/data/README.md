# Reading the data

## Revised results

All quantities use SI units except eV, dpa, appm/dpa and radii in nm. The model starts empty. `pulsed=1` denotes rectangular bursts and `pulsed=0` the matched continuous source. The energy labels `dft` and `xol` in filenames and tags denote **only** the 2.30 and 0.872868 eV He₁V₁ prescriptions. `noHe` switches off the He source. The grid dimensions are the caps on I, V, He in mixed clusters and V in mixed clusters, in that order. There are also eight pure He species.

| File | Contents |
|---|---|
| [exp1_benchmark.csv](exp1_benchmark.csv) | Paired end-of-cycle concentrations, inventories, loss counters and metadata. Time and temperature are explicit. |
| [ratios.csv](ratios.csv) | Pulsed values divided by the steady values named in `reference`. Each pair has equal dose and mean rate. |
| [history.csv](history.csv) | Additional checkpoints at 1 Hz. Each steady reference is integrated from zero. |
| [phase.csv](phase.csv), [phase_ratios.csv](phase_ratios.csv) | Pulse 200 at 573 K, sampled at and after its trailing edge. Compare with continuous irradiation for 200 s, even for the earlier samples. |
| [exp7_convergence_ablations.csv](exp7_convergence_ablations.csv), [sensitivity.csv](sensitivity.csv) | Three 573 K, 200 s cases, their tolerance checks and a change in the number of explicit sizes at fixed tolerance. |
| [cluster_counts.csv](cluster_counts.csv) | Inclusive mixed count, components, strict counts and density times two illustrative volumes. `strict_explicit` requires both He and V multiplicities ≥ 2. `strict_upper` assigns the whole mixed tail to this class. |
| [spacing.csv](spacing.csv) | 573 K, 2.30 eV frequency series at fixed duration and mean rate. All rows use the same tolerances, so the 1 Hz reference here is the looser tolerance check. `f_HV_pc` is frequency times the mixed number ratio. |
| [rates.csv](rates.csv) | Assumed source and isolated kinetic scales. `shot_*` uses 1 Hz. Lifetimes are seconds. The arc-dpa example uses 15.5 keV damage energy. |
| `dist_T*_1Hz_*.csv` | 2.30 eV cluster distributions at the last recorded cycle (1000 s at 573 K, 200 s at 373 and 773 K). Use the state files for other times, bindings and the control. |
| [states/](states/) | All explicit bins, tails and cumulative counters at the saved times. These are inputs to the summaries. |

`cycle` gives the corresponding number of shots, also for the steady comparison. `delay_s` is blank for a steady source and zero at pulse end. A full gap is `1/f − tau_p`. The dose is the integrated nominal displacement rate. `n_exact` is the number of pulses integrated without cycle extrapolation, including the shot preceding a phase sample in the LSODA tables. `n_steps` is the cumulative internal step count reported by the integrator, which may have advanced beyond an interpolated output time. The time origin resets at source switches. Each endpoint is carried to the next segment without rounding. The published state columns have 15 significant digits.

`C_I1`, `C_V1` and `C_He1` are monomers. `N_Icl` and `N_Vcl` count bare clusters of size at least two. `N_HV` counts every cluster containing both He and V. `M_Vcl` and `M_V_HV` count their vacancy contents. `swelling` is the sum of `sw_bare` and `sw_HV` and is dimensionless. `f_tail_*` are fractions of the relevant constituent inventory in each tail (vacancies for mixed clusters). `R_IV`, `S_*`, `Inj_*` and `TM` count recombinations, sink losses, injections and trap mutations per cubic metre. `cons_*` are absolute balance residuals divided by the injected inventory plus any created pairs, with a denominator floor of 1 m⁻³. `recomb_pct` uses cumulative recombination plus vacancy sink losses as denominator.

In distribution files, types 0, 1, 2, 3 are I, V, He and mixed clusters. Types 10, 11 and 12 are I, V and mixed tails with **mean** constituent sizes and a radius placeholder of zero. Bins below the integration absolute tolerance are omitted from these displays. Raw states retain signed numerical traces. `min_y` tracks the smallest sampled component to date, including the initial state. At 773 K the residual bare cluster population can be below absolute tolerance. Where either the bare count or its vacancy inventory is that small, its separate summaries and ratios are blank. Full signed sums are retained for balances and total volume. Blank ratios also occur for zero denominators. The field `tail_HV_per_injected_I` divides the mixed tail count by the injected interstitial inventory (see §5.2). A blank is never evidence of physical absence.

## Diagnostic runs

[controller_checks.csv](controller_checks.csv) contains TR-BDF2 replays at the original settings and with changes to cycle stepping or tolerances. [controller_ratios.csv](controller_ratios.csv) pairs the tags. Rows marked **REJECT_MACRO** reproduce the initial error. Do not use them as physical estimates. `cycles` and `tight` resolve every cycle. For a partial final gap the historical counter records 199 full cycles plus the last shot implicit in `t_end` and the integrated dose. In these inputs a negative `Eb_He1V1` requests the formula. Only the continuous `cycles_c` rows are used for both macro and original-tolerance comparisons.

[bdf_check.csv](bdf_check.csv) uses separately implemented Python rates and SciPy BDF. The `initial` column identifies the zero state or the saved LSODA checkpoint used to start a **single** later cycle. Relative errors use the LSODA value as denominator and are omitted for concentrations ≤ 1 m⁻³ or unresolved. BDF trace values are stored as numerical diagnostics.

## Historical files excluded from the revised estimates

The earlier temperature screen (`exp3_T_freq.csv`), shot-parameter screen (`exp4_scaling_collapse.csv`), overlap and heating experiments (`exp5_overlap_spikes.csv`), [other legacy rows](screening/) and [short stochastic tests](scd_checks.txt) are retained for provenance. They used the earlier solver settings or a different reduced model. Some used cycle extrapolation. Their trace concentrations, high-dose tail results and apparent scaling trends have not been validated for this revision. The revised tables and checks never import these rows. [Reproduction instructions](../README.md) separate the two workflows.
