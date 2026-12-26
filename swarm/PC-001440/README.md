# Reproducing the fixed-inventory Fe–H searches

Read [solution.md](solution.md) for the definitions and [WORKS.md](WORKS.md) for every work, its spread and its H allocation. Paths below are relative to the folder containing this file.

## 1. Check the archived calculations offline

Use Python 3.10 or later with NumPy. The first command reads the NPZ, CSV and JSON records. It checks the trial screen, number of starts, matching PACE/NQC-PACE inputs, minima, H and Fe bookkeeping, works, spreads, partitions, shift table, signs and saved results of the energy check. It does not invoke LAMMPS. Keep Python assertions enabled.

```sh
python3 verify.py
```

With SciPy installed, `python3 verify.py --seeds` also regenerates every random initial H array. For that check use the versions in [environment.yml](environment.yml). To rebuild the tables from the saved structures and energies, followed by the plots, run

```sh
python3 tabulate.py
python3 render_tables.py
python3 generate_figures.py
python3 verify.py
```

The table builder uses NumPy and SciPy. Figures use Matplotlib (tested with 3.10.8). The plots of published electronic-structure results use [dft_context.csv](data/dft_context.csv), a transcription of two values from the text and approximate readings from the published curves, with the coverage mapping in Table I of [Azócar Guzmán and Janisch](https://arxiv.org/pdf/2403.04741). The DFT values are taken from that publication.

## 2. Check the energy model directly

The numerical run used the single-process, CPU conda-forge LAMMPS build in [environment.yml](environment.yml) with the Python module, ML-PACE and MANYBODY. Install that environment with a conda-compatible manager on Linux x86-64. The binaries must support both `pair_style pace` and `pair_style eam/fs`. To inspect just the revised PACE checks, use the first `recheck_energies.py` invocation. The second invocation of this script checks every selected H-bearing structure and every corresponding clean reference. It evaluates the archived coordinates with a fresh LAMMPS instance per model, `run 0` and a 2 Å neighbor skin, separate from the optimizer. The optional `--save` flag on the full check rewrites [single_points.csv](data/single_points.csv).

```sh
conda env create -f environment.yml
conda activate feh-pace
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python download_potentials.py
python validate_stgb.py
python recheck_energies.py --pots pace --labels G0 G2 G5
python audit_starts.py
python audit_starts.py --all
python check_clean.py
python recheck_energies.py
```

[download_potentials.py](download_potentials.py) lists all four pinned URLs and SHA-256 hashes. It fetches the two ACE and two EAM files into a directory called `.tmp` beside this folder. It checks existing files too. No weights are included. The separate script [audit_starts.py](audit_starts.py) checks every pre-refinement random relaxation in the three PACE cases and the eight PACE and NQC-PACE facet pairs. The [review subset](data/review_single_points.csv) and [all random end states](data/all_random_single_points.csv) include rejected trials. [check_clean.py](check_clean.py) continues the one high-force clean reference, verifies its final energy with a fresh LAMMPS instance, and records the change in clean work in [clean_kumar_G6_check.csv](data/clean_kumar_G6_check.csv). It leaves the original search inputs in place. `validate_stgb.py` compares the recalculated bulk entries with [bulk_cache.json](data/bulk_cache.json).

## 3. Regenerate the relaxations

Use an empty destination for the replay so the archived trials remain available for comparison. For instance, with the above environment active, run the following from this folder. Either execute the short subset or proceed directly to the whole calculation. The full run resumes completed keys, including those in the subset.

```sh
mkdir ../replay
mkdir ../replay/data
cp *.py ../replay/
cp data/bulk_cache.json data/search_inputs.json data/posted_*.csv data/gb_site_dEQ.csv data/dft_context.csv ../replay/data/
cd ../replay
python download_potentials.py
python prepare_cells.py --pots pace --labels F112 F210 G0 G2 G5
python run_plan.py --pots pace nqc --labels F112 F210 G0 G2 G5
python continue_relaxations.py --pots pace nqc --labels F112 F210 G0 G2 G5
python refine_splits_and_large.py --pots pace nqc --labels F112 F210 G0 G2 G5
python recheck_energies.py --pots pace nqc --labels F112 F210 G0 G2 G5
```

For the full calculation use the same replay directory and execute

```sh
python prepare_cells.py
python posted_cut.py
python run_plan.py
python continue_relaxations.py
python refine_splits_and_large.py
python tabulate.py
python render_tables.py
python recheck_energies.py --save
python audit_starts.py --save
python audit_starts.py --all --save
python check_clean.py
python verify.py --seeds
```

Use `python generate_figures.py` with Matplotlib available. On different platforms tiny differences in forces, ranking of symmetry-related voids and the trajectory of a local optimizer can lead to different basins. The archived starts, final coordinates, energies and selection indices allow one to separate replay of the original run from a new search.

## 4. File and sampling conventions

* `G0` through `G6` follow Section 1. `B4` and `B5` enlarge `G4` and `G5`. `F112`, for example, denotes the separate (112) facet test. `data/cells` stores relaxed Fe arrays, a three-component orthorhombic box, the cut coordinate `z` and clean energies `eG`, `eL`, `eU` or `eF`. The PACE clean cells are also used for NQC-PACE. Coordinates are in Å and energies in eV. Only x and y are periodic.
* The [search inputs](data/search_inputs.json) fix translations from the original clean-cell search. The first two components are fractions of the small lateral cell, and the gap is in Å. [Grain definitions](general_gb_study.py) and [facet definitions](validate_stgb.py) specify integer lattice vectors and repeats. No additional optimization over clean-boundary translations or Fe counts is included in the H search.
* Every row in [run_plan.csv](data/run_plan.csv) identifies one independently seeded pool. For example `G0_pace_L7` denotes the lower product with seven H. `G` means the intact slab, `L` the lower half with its top face exposed, `U` the upper half with its bottom face exposed and `F` a single-H facet. A zero-H product uses the corresponding clean state. A given product and H count can be shared by different partition tests.
* `data/pools/<key>.npz` contains one row per random start. `start` holds H only. Prepend the clean Fe positions for the appropriate branch. `final` holds all atoms, Fe followed by H. `energy`, `fmax`, `evals` and `steps` are total energy, maximum absolute Cartesian force component (eV/Å), evaluation count and iteration count. When a trajectory is continued, `retry_index` and `before_*` identify its first result. The first pass has a 140-iteration cap. Above the force target it is followed by up to 350 additional iterations. For G6 the additional pass resets the search history every 40 iterations except in the 35-H intact test. Trial indices are zero-based.
* [search.py](search.py) supplies the start distribution. NumPy's generator takes the integer tuple (144021, cell class, label number, potential index, branch index, H count, trial). Classes are indexed in `FGB` order and branches in `FGLU` order. The model indices for PACE, NQC-PACE, Wen and Kumar are 0, 0, 2 and 3. PACE and NQC-PACE therefore use identical starting arrays for the same key apart from the model name. Each random trial begins with clean Fe. The source code fixes the void sampling, variable exclusion distances and continuous lateral adsorption proposals.
* `data/refined/<key>.npz` holds both Fe and H in `start` and `final`. `source` and `index` identify the seed. `own` is the best accepted random seed after the first pass, `other` its counterpart from the other ACE potential, and `mirror` or `mirror_other` a reflected configuration of a symmetry-related equally loaded face. `void` is the original boundary void recipe. When the initial candidates miss a lower posted intact energy by more than 0.0001 eV, `void_cg` also follows the original conjugate-gradient path before tightening. For the [eight replayed cuts](data/posted_cut_check.csv), `posted_cut.py` checks the earlier conjugate-gradient cleavage recipe and the number of Fe on each side. `posted_cut` adds the recovered products only if the original recipe has the same Fe counts as the clean cut. Index −1 denotes a void seed. A negative index on `posted_cut` encodes the original total H count with a minus sign. `valid` and `pick` give the screen and selected candidate. Cross-model starts are always re-relaxed under the target potential.
* The refinement pass allows 350 iterations, resetting the search history at 40-iteration intervals for G6 with Kumar. If the best random seed is still above 0.0001 eV/Å, up to five 40-iteration restarts are followed, if necessary, by up to four unpreconditioned Cartesian L-BFGS-B passes of at most 300 iterations each. The latter vary the coordinate scale and stored history if the line search stalls. The target and acceptance ceiling stay at 0.00005 and 0.0001 eV/Å respectively. When present, `reset_count` and `cartesian_evals` record additional restarts and Cartesian evaluations. All decisions use the force and geometry of the actual resulting state.
* [multistart_trials.csv](data/multistart_trials.csv) includes every accepted and rejected end state. The column `h_zmin_A` through `h_zmax_A` gives the H height range relative to the original cut in G or the outermost Fe on the exposed face for products, positive toward vacuum. `toward_remote` counts H past the midpoint between the cut and an outermost Fe plane (G) or past the slab midplane toward its remote face (L, U, F). It is a diagnostic. [endpoint_stats.csv](data/endpoint_stats.csv) records component spreads and the selected source.
* [start_dependence.csv](data/start_dependence.csv) uses random prefix minima before tightening. An entry is blank if a prefix has no admissible result for an endpoint. [review_check.csv](data/review_check.csv) isolates the three challenges and [change_from_posted.csv](data/change_from_posted.csv) carries the comparison to all 108 posted works. In both files positive energy decreases mean the new energy is lower. The column `W_with_posted_products_new_G_Jm2` combines the older product energy at the posted split with the new intact energy for sensitivity analysis. These older rounded sums alone do not verify the Fe assignment. The two posted energy columns use the clean **intact** reference. `surface_increment_eV` in the new work tables instead subtracts the two **clean products**. The product distribution is descriptive and can include combinations energetically less favorable than the selected result.
* [surface_search.csv](data/surface_search.csv) contains separate facet results, selected H coordinates, hit counts within 1 meV, energies and split-sample estimates. [decomposition.csv](data/decomposition.csv) uses the loaded endpoints themselves. [site_comparison.csv](data/site_comparison.csv) separately compares the historical single-H GB probes to the corrected isolated-facet shifts. The entry for the untested (21,20,0) surface is blank.
* Files prefixed `posted_` preserve the old numbers strictly for comparison. The [site probes](data/gb_site_dEQ.csv), [timing log](data/timing_scaling.csv) and clean large-cell entries marked `posted` are from the original study. Optional `python reference_checks.py sites` and `python reference_checks.py large` rerun the associated calculations at the archived shifts. Timing is machine dependent. The four H-loaded large cases include newly rebuilt clean references. The consolidated JSON and seven checkpoint files are outputs of `tabulate.py`.
