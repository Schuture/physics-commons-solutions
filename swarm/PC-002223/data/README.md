# Reading the archived data

Run the commands in [Section 9](../solution.md#9-reproduction) from the directory above this one. The quick analysis needs only these files. All NPZ members are numeric arrays and can be loaded with `numpy.load(path, allow_pickle=False)`.

## Lattice simulations

The R prefixes here identify input settings. `production_4regimes` is the original data key. Neither gives an independently established mechanism.

| File | Contents |
|---|---|
| `lattice_results.json` | First-passage summaries and core profiles, shooting bins, conditional cluster profiles, box sizes, neighbor criteria and chemical-potential scans |
| `lattice_paths.npz` | Per-launch reference sums and the successful final excursions for the production runs |
| `committor_*.csv` | One row per starting configuration. `a_tgt` is the restraint center. `c0,a0` are measured counts. The response is `toB / (toA + toB)`. `undec` counts unresolved shots |
| `umbrella_windows.npz` | Sparse counts used by WHAM, one array per simulated setting |
| `lattice_analysis.json` | Regressions (OLS, categorical-$c_0$, overlapping $a_0\le25$, binomial logit, within-window lag-1 residual autocorrelations), the R1 minus R0 contrasts and shared coordinates, threshold comparisons and launch resampling under `cutoff_audit` |

In `lattice_paths.npz`, each setting has two arrays. Launch IDs start at zero.

* `<setting>_reference` has columns `launch, c, sum(stride), sum(stride*a)` for $0\le c\le25$. A stride counts attempted moves. All launches contribute through stopping. The histogram retains $a<300$. Divide the pooled fourth column by the pooled third column at each $c$ to recover the reference mean.
* `<setting>_paths` has columns `launch, c, a` in observation order, including the preceding frame and first observed product frame. Timeouts have no successful excursion. The original loop averages successful launches with ID below 40. The all-successes estimate uses every recorded excursion. The shell excess pools retained excursion frames below the product boundary.

In the sensitivity summaries, `n_loop` counts successes in the first 40 launches. When the design uses at most 40 launches, this equals `n_done` exactly. Every success has a preceding frame and a product frame.

The original `J_rate` uses the number of successes divided by box volume and total follow-up in sweeps, including the time limit for censored launches. This assumes a constant hazard. The reported path durations use a fixed conversion from frame count despite the change in observation stride. The lattice `R_seq` uses changes over a stride to attribute core growth to move types. These summaries are retained for comparison with the original data. They do not provide the equilibrium flux ratio or individual edge currents of the finite chains.

The fields `eq_*` refer to the stopped-path reference. `rho_sol` averages the occupied fraction at sampled $c=0$ frames. No bulk equilibrium measurement is encoded. Under `us_wham_c0` the profile zero is the first sampled disordered count at $c=0$. Window columns in the archive are `target_c, target_a, k_c, k_a, observed_c, observed_a, block_count`. Each window has 2500 recorded blocks including repeats after rejection. These counts need not represent independent samples.

## Finite chains and solution parameters

`master_eq_fields.npz` contains single-precision arrays `<setting>_F` and `<setting>_q` indexed by core then shell. They are for plotting. The solves use double precision. Free energies and chemical potentials in the chain are in thermal units.

In `master_eq_results.json` the NaCl inputs retain physical units. The two `nacl_mapping` entries have a matched result, a `mobility_sensitivity` table at shell cutoff 80 ($A=\{(0,0)\}$), a `mobility_sensitivity_slice` boundary check ($A=\{c=0\}$) and a `matched_cutoff_scan`. The field `class` records the historical algorithm. `R2_conditions_met` lists all active R2 tests even when `R3_test` takes priority. Check `legacy_basin_candidate.at_wall` for a counted endpoint. `has_amorphous_basin` requires a two-sided minimum after the peak and uses the same height and drop requirements. Both tests examine only the pure disordered slice. `separable_boundary_check` compares whole-slice $A=\{c=0\}$ against singleton $A=\{(0,0)\}$ on `R0a_fake_2step_separable` ($B=\{c\ge52\}$) across four shell mobilities and on a matched-mobility barrierless separable chain (`matched_mobility_barrierless`).

`urea_mapping` reports an ideal-solution calculation with illustrative wetting parameters. The historical key `polymorph_inversion` contains a separate model example. Its `unstable_interior` flag selects points with an unfavorable bulk amorphous term and interior core maxima.
