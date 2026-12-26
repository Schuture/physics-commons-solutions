# Reproduction report for PC-002462

## Main result

For SXS:BBH:3994 Lev3 the difference between the NR and linear news amplitudes, divided by the NR amplitude, is 32.3%, 34.9%, 36.2% at $u=400$ and 37.4%, 40.1%, 41.4% at $u=480$ for matched degrees 2, 3 and 4. The spread measures order dependence at Lev3. Lev2 remains close at these checkpoints. Lev1 gives 9.9–17.4% at 400 and −29.5 to −8.0% at 480. We do not infer the continuum value. In the linear calculation alone, the degree-2 estimate from the 24 nominal SXS extraction radii is 7.9% and 10.5% below a larger-radius cubic control at these times. Direct propagation of the linear field to null infinity gives losses of 7.85% and 10.48%. The NR resolution, radius selection, grid, source width and time-window variations are recorded separately.

## Offline reproduction

Run the commands from the directory containing `solution.md`. The core scripts use Python, NumPy and SciPy. They require neither network access nor the full catalog. A single CPU suffices.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 verify.py
python3 compare_orders.py --print-only
python3 identifiability.py
```

- `verify.py` checks the supplied signed observer data and NR samples, independently recomputes all 24 primary comparisons at three resolutions in a Chebyshev basis, checks the centered smoothing, the integral of the curvature mode and the common regression time domain, and compares regenerated tables to the supplied JSON and CSV. It also calls `verify_tables.py`, which compares the printed values in the solution and exterior tables to the data at the displayed precision. These checks validate numerical consistency and leave the physical interpretation open.
- `compare_orders.py` without `--print-only` rewrites `comparison.csv`, `results_headon_sep.json` and `results_extrap_audit.json`. For each order the CSV gives the two scaled amplitudes, their difference, excess as a percentage of NR, the linear loss relative to the cubic control, the peak normalization and the Lev2 and Lev1 results. The JSON field `delta_excess_pp` gives the signed change in percentage points from the baseline. For the fixed-grid width test, subtract the `fine` shift from each of `narrow` and `wide`.
- `identifiability.py` supplies a separately runnable example for [the mass-ratio argument](identifiability.md). The reported percentages for this fit use a different denominator from the headline residual.
- `python3 audit_previous.py` runs the three earlier single-observer calculations and compares the superseded point estimates with the new controls. It does not write to the revised result tables.
- `python3 exterior_control.py` regenerates `results_exterior.json` from the full observer histories and the matched comparison. See [the exterior calculation](exterior_control.md) for the equations, the tests with three extraction surfaces and an analytic flat-space check.
- `python3 plot_orders.py` recreates the figure using Matplotlib.

## Rebuild the numerical inputs

```bash
python3 linear_scan.py --check
python3 prepare_nr.py --fetch --check
```

The first command repeats six small 1+1-dimensional evolutions, each with simultaneous observers. The second requires curl, h5py and access to public CaltechDATA. It checks the raw files against the sizes and catalog MD5 values in `nr_sources.json`, rotates each quadrupole, takes the strain derivative before trimming and checks the delivered series and metadata. The raw subset totals about 315 MB. Remove `--check` to regenerate the corresponding NPZ and metadata. Then rerun `python3 compare_orders.py` and `python3 exterior_control.py`.

- `nr_samples.npz` keys start with the four-digit SXS identifier and level, e.g. `3994_Lev3_`. The suffix `u` denotes native retarded times in remnant units, `norm` the order-2 quadrupolar norm, `N2`, `N3`, `N4` the complex $(2,0)$ news by extrapolation order and `P4_N2`, `P4_N3`, `P4_N4` the Lev3 curvature mode. The optional `outer` field is the outermost finite-radius product. `nr_metadata.json` stores the clock, frame, radii and peak normalizations. The metadata field `ref_eccentricity` is left as supplied.
- `rwz_samples.npz` stores common retarded time `tau`, the radius labels and signed finite-radius news per unit symmetric mass ratio. Configuration prefixes refer to `CONFIG` in `linear_scan.py`. Suffixes `r` and `x` are actual areal and tortoise radii. The first 24 rows of each `news` array are the nominal near observers. For `base` these are followed by the 14 control observers and then 24 observers using the alternative tortoise-coordinate convention. The `history_*` arrays retain the full news history from initial data for the exterior evolution. The arrays contain no fitted NR amplitude scale.

### Independent check of the two equal-mass inputs

After `python3 prepare_nr.py --fetch --check`, `python3 verify_reader.py` reads the full strain modes with the SXS Collaboration's [reference decoder](https://github.com/sxs-collaboration/sxs/blob/v2024.0.25/sxs/waveforms/format_handlers/rotating_paired_diff_multishuffle_bzip2.py). This optional check uses `sxs==2024.0.25`, `quaternionic==1.0.13` and `spherical==1.0.14`. Use a separate Python environment for these extra packages. For both runs the separation is along $+x$, so we project onto the collision-axis quadrupole with $\sqrt{3/8}(N_{2,-2}+N_{22})-N_{20}/2$ in the catalog frame. The test covers all orders at Lev1, Lev2 and Lev3 for 3994 and at Lev3 for 3991. It recovers the peak-aligned epochs and gives fractional RMS differences below $10^{-12}$ for the tabulated times in the tested environment. This checks decoding and rotation, leaving simulation and extraction errors unchanged.

### Optional survey rebuild

The following commands also require h5py and curl. Downloads are cached in `.tmp/PC-002462/data` beside this folder, or under the directory selected by `PC2462_DATA`. The larger rebuild reuses overlapping files.

```bash
python3 download_data.py --sxs --cce
python3 analyze_tails.py
python3 run_cce_and_checks.py --rebuild
python3 verify.py
```

`sxs_catalog.json` pins the included 34 simulations and raw files. The broader SXS rebuild uses about 477 MB of inputs, including much of the focused subset. `cce_catalog.json` pins 30 members of six CCE archives by size and ZIP CRC. The reader uses byte ranges to obtain the required members, about 380 MB uncompressed. A server without byte-range support may prevent this optional rebuild. The included survey tables suffice for offline checks.

`results_summary.csv` is derived from `results_sxs.json`. Blank time cells indicate missing windows. The fields `amp_over_dL20` and `amp_over_dN20` are ratios to measured numerical differences without a statistical noise model. The mass-weighted spin field `chi_eff` uses the reference $z$ components. The reference eccentricity is not an eccentricity at merger. The optional survey fits and filters are descriptive. The survey resolution comparisons use each level’s own peak, the highest level’s mass and rotation, and interpolation to the finest time grid. The matched-order comparison instead uses each level’s mass, rotation and native samples. In `results_cce.json`, `dR20_amp` and `dL20_amp` are RMS differences of magnitudes. Divide each by its case's `N_pk` for §5. The worldtube comparison uses the larger tube's time origin, and each resolution uses its own peak.

## Sources and tools

- [De Amicis et al. (2025), arXiv:2412.06887](https://arxiv.org/pdf/2412.06887) for the prior comparison, the run parameters in Table I, the conventions and Figs. 1, 4 and 5. [De Amicis, Albanesi & Carullo (2024)](https://arxiv.org/abs/2406.17018) discuss the sourced transient.
- [Martel & Poisson (2005)](https://arxiv.org/pdf/gr-qc/0502028) for the linear equation and normalization. [Boyle (2016)](https://arxiv.org/pdf/1509.00862) gives the frame transformations. [Ma et al. (2025)](https://arxiv.org/abs/2412.06906) discuss Cauchy-characteristic matching in tail measurements.
- SXS Collaboration [3994](https://data.caltech.edu/records/s1ca2-tjt44), [3991](https://data.caltech.edu/records/f1236-gxx66), [3997](https://data.caltech.edu/records/2pacq-ntj07), [3998](https://data.caltech.edu/records/vab76-w7k42), [3873](https://data.caltech.edu/records/2tbr3-wtz58), [1136](https://data.caltech.edu/records/zb64f-jw828), [2527](https://data.caltech.edu/records/6a82g-wdk64), [3885](https://data.caltech.edu/records/48gad-0a648) and [3889](https://data.caltech.edu/records/y5z8n-zsn07) are the sources of the derived samples. The additional records come from the [SXS catalog index](https://github.com/sxs-collaboration/sxscatalogdata) and the [SXS BBH CCE catalog](https://data.caltech.edu/records/dg36q-8nm21). The public [scri extrapolation code](https://github.com/moble/scri/blob/v2022.9.0/scri/extrapolation.py) describes the NR procedure.
- The distributed calculation extends the original SXS reader, numerical Zerilli and QNM modules. The tested versions are Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, h5py 3.16.0 and Matplotlib 3.10.8. The revised issue and analysis supersede the [earlier submission](https://github.com/Schuture/physics-commons-solutions/tree/a72d0ae3e262ee91ffdec7ea4e7ed892bfbc7382/swarm/PC-002462).

## Verification performed

The catalog subset passed the checksum and reconstruction checks, and all six numerical linear evolutions reproduced the archived observer samples. The 34 SXS and six CCE survey entries were rebuilt from the pinned inputs. In a clean offline copy, the matched comparison, order audit, exterior results and figure regenerated byte for byte. The table check covers 257 numerical entries. The historical replay recovers the superseded 25.209% at 400. With the revised RMS window fixed, the switch from the larger-radius control to matched order 2 increases the result by 5.80 percentage points at 400.

## Open questions

The nonlinear source, trajectory, background, initial data and extraction contributions have not been separated. The three mass ratios alone do not bound a quadratic coefficient. The head-on measurements describe a finite-time transient in a specified approximate rest frame. Reliable limits or measurements versus plunge eccentricity and progenitor spin, and the effect of full remnant-frame fixing in recoiling cases, remain open here.
