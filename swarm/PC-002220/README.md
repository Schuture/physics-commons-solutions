# PC-002220 · Ice-0 labels in mW and ML-mW snapshots — the counts do not exclude small ice-0 nuclei

**The counts do not exclude small ice-0 nuclei.** The original joint ring and orientational label has low sensitivity to finite ice-0 inserts. We do not assume equal sensitivity to other polymorphs. The archive contains truncated, correlated forward-flux configurations and short-window shooting results. Neither the fraction of trajectories reaching ice I through ice 0 nor the effect of an ordered layer on commitment is determined.

[Solution](solution.md) · [Revised issue](issue.md) · [Review reply](RESPONSE.md) · [Audit](AUDIT.md)

Run commands from the directory containing this file, with one thread. The supplied tables and measurements are local. No network, GPU or simulation software is needed to regenerate the numerical summaries.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 analyze_ice0.py
python3 export_and_analyze.py
python3 verify_tables.py
python3 reference.py
```

The first Python command uses the standard library. The [table check](verify_tables.py) compares all 33 printed numerical rows of solution.md against the generated CSVs. The plotting script requires Matplotlib and NumPy. The independent coordinate check uses NumPy and SciPy 1.15 or newer. The simulation and coordinate recount commands use a C++17 compiler with OpenMP.

## Source data and derived tables

* The top-level CSVs in [data](data) retain the posted measurements after removing the invalid enrichment columns and retired mixed-site counts. The `path` entries are historical configuration keys within each model. The original archive contained configuration keys and measurements without the underlying coordinates. [AUDIT.md](AUDIT.md) covers the two truncated rows, identifiers and data projection. There is no dependency on a previous working directory.
* [Control records](data/controls/seed_frames.csv) give one row per held or released frame, plus the original liquid baths. [The coordinates](data/controls/xyz.zip) are lossless text XYZ files in the engine format. In each file the header gives N and three box lengths in Å, followed by one position per line. The first `n` sites form the tracked target. The next `m` sites form the optional Ic support.
* [Replay files](data/replay) give raw per-frame region counts, segment statistics, background counts, and one example configuration per stage and model (`example_s1.xyz`–`example_s6.xyz` for mW and `example_s1.xyz`–`example_s8.xyz` for ML-mW). The stage, zero-based trial and zero-based observation uniquely identify a frame within a model. Each model’s `crossings.zip` contains terminal coordinates for every successful replayed segment at full precision. Names such as `s3_trial62.xyz` use the trial index. The [crossing table](data/tables/crossing_match.csv) links them to archived keys that use the index among successes. The replay files are kept separate from historical CSVs. No historical ratio is filled from a different trial.
* [Derived tables](data/tables) are regenerated from the local files. The [JSON summary](data/summary_pc002220.json) and [result](result.json) are rebuilt by `analyze_ice0.py`. The plots use these data. All three PNG filenames are retained for compatibility. Figure 1 now shows finite-seed recall, Figure 2 the recomputed shell ratios, and Figure 3 individual shooting-window outcomes.

### Reading the counts

`iso5` always means at least one shortest five-ring without either exact signature. The status of neighbors does not disqualify a mixed site. `ring` means either exact multiset of six shortest ring lengths given in Section 1 of solution.md, `qt08` adds a local tetrahedrality threshold of 0.80, and the regional `q12` fields mean the **joint** flag `I0_Q12`. `Qmax` is the largest orientational component, and `c0` the largest joint component anywhere. Suffixes `_core`, `_shell`, and `_outside` partition the sites and each motif. A frame ratio with no reference hits is undefined. `nan` in an engine CSV marks a missing estimate. Defined zero values are retained.

In the control table, `hit_Q` counts target sites passing the orientational test, `hit_Qmax` its overlap with the global largest component, and `hit_I0Q` target sites passing the joint test. `hit_Ic` and `hit_Ih` are the individual ice-I labels. `cc_*` sizes use only target sites. `bonds` and `kept` count original and surviving within-target contacts. The analogous counts across the attachment are `cross` and `kept_cross`, while `contacts` allows new cross contacts. The high-retention columns in the derived tables use at least 96% of original target bonds. `box_Q_ge_first` counts inserts at or beyond the first milestone and `target_Q_ge_first` restricts connectivity to the target sites.

## Recheck the configurations

Use new output directories for these commands. A remeasurement of stored coordinates is much faster than repeating MD. The independent Python check in the first command block uses all six plain baths, the first replicate of each 30-site control in both states, and the stage examples. It reconstructs the Ice-I correlations using the degree-three Legendre addition theorem and the orientational flags with SciPy. Its diagnostic `no_exact_neighbor_subset` column is for comparison with the old veto only. It never enters the revised ratios.

```bash
python3 controls.py work-recount
g++ -O3 -std=c++17 -ffp-contract=off -fno-math-errno -fopenmp water_ice0.cpp -o work-recount/engine
work-recount/engine --mode selftest --threads 1 --cfg work-recount/ice0_ideal.xyz
python3 crossings.py work-recount/engine
python3 reference.py --controls-only
```

`crossings.py` reloads each success at full precision and checks the final observation. For an archived snapshot key it also repeats the original six-significant-figure XYZ formatting and checks every retained descriptor. The last command checks every stored control and writes [the independent counts](data/tables/control_mask_check.csv). Use `python3 reference.py --all` to check the controls and the stage examples together, and `python3 reference.py --diagnostics` to regenerate the [depth breakdown](data/tables/seed_depth.csv) and [threshold sweep](data/tables/seed_threshold_sweep.csv) from the stored control coordinates. The self-test checks the regional counting arithmetic, a zero numerator, an absent reference, segment merges, ideal crystals and the existing numerical engine tests.

## Regenerate the molecular dynamics

The following longer, single-thread commands use full-precision intermediate coordinates. If interrupted, the replay can resume from a local source checkpoint or a finished branch by repeating the same command. The internal binary restart files are specific to the executable and work directory. Use a new directory if changing the code, compiler or crossing restriction. A changed compiler or math library may change chaotic trajectories. The replay checks the archived parent draw, stopping event and retained descriptors and fails on disagreement.

```bash
python3 controls.py work-seeds --simulate
python3 replay.py work-replay --model mW --all
python3 replay.py work-replay --model ML-mW --all
diff -r work-replay/result_mw data/replay/mw
diff -r work-replay/result_mlmw data/replay/mlmw
```

The two comparisons use the same floating-point environment and archive compression library. Only the final result directories enter the analysis. The larger work directories contain branch restart files.

`controls.py --simulate` reads the [ice-0 coordinates](controls/ice0.cell), runs [the control protocol](controls/seeds.cpp), and compares the regenerated CSV with the delivered one. The lattice data are from [GenIce2, ice0.py](https://raw.githubusercontent.com/genice-dev/genice2/main/genice2/lattices/ice0.py). The temporary control and replay directories are independent.

The retrospective replay uses the settings in [replay.cpp](replay/replay.cpp) and trial selection in [replay.py](replay.py). It reproduces first crossings only through the last required root. The low boundary is one and the sampling interval is 100 steps of 5 fs. The model, stage milestones, temperatures and seeds are given in solution.md. Initial liquid preparation is the same as for the controls, with the source RNG seed set to the archived run seed plus 1000003. For a stage numbered s ≥ 2 and trial j starting at zero, the RNG seed is the run seed plus 100000007 times (s − 1) plus 7919 times (j + 1). The first draw selects among the actual previous successes. [The cutoff check](AUDIT.md) explains why the last listed crossing and the upper cutoff on the detected ice-I core are kept separate. The source, branches and controls call the same structural routines in the engine.

`--plan-only` prints the number of draws, the replay workload and the ancestor count included in that workload before MD. The delivered replay uses `--all` for both primary runs (roughly 20 minutes per model on one core), recovering every retained stage record including trials without a geometrically eligible observation. Optional shorter subsampling flags (`--depth D` for nested random samples, or `--all --through-root R` for early crossings) are also supported; the [smaller ML-mW samples](data/tables/sampling_sensitivity.csv) illustrate depths 2–10 drawn from the same census archive. See AUDIT.md for the replay design. For a new forward-flux calculation, `water_ice0.cpp` also accepts `--mode ffs --audit 1` with the usual run settings to save per-frame counts directly.

The historical shooting outcomes, cutoff comparisons and other archived descriptors are inputs to the statistical recount. No original snapshot files or undocumented shooting seeds are assumed to be available. The claims on these tables are confined to recounts.
