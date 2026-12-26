# PC-003908 · Revision report

## Result and scope

The analysis measures the projection of a single harmonic eigenvector onto a specified plane-wave subspace. It locates clusters in the residual displacement field and selects local-Hessian modes to fit part of that field. **The number of participating physical quasilocalized vibrations remains unresolved.** A planted defect may split into several fitted atoms. Plane waves and the elastic fields of defects overlap. Normalizing the selection threshold by the residual can yield large counts even when very little weight remains after projection.

* **Size dependence.** The original low-temperature PIPL size means give peak slopes of 0.837, 0.889 and 0.738 for connected components, separated peaks and orthogonal matching pursuit (OMP). The corresponding half-frequency slopes are 0.760, 0.870 and 0.800. These are empirical residual-normalized counts. Their growth does not establish the proposed square-root law for effective oscillator participation.
* **Synthetic tests.** For the original low- and high-temperature PIPL and binary KA backgrounds, the OMP Spearman correlations with planted Eshelby count are 0.478, 0.247 and 0.102. One planted defect gives 6.40, 5.87 and 6.07 atoms on average. The per-trial means of the fraction of residual fitted are 42.10%, 33.24% and 33.65%. The old 53.2–58.4% was attributed to the wrong test. It was reported for real eigenmodes, whose individual ratios are unavailable in that record.
* **Replacement real-mode data.** Two Git directory manifests and an example of information lost in aggregation are in `posted/`. The original real-mode rows and generator header were absent. The replacement uses a new compatible header, explicitly specified finite preparation protocols and stored minimized coordinates. It covers 125 configurations, 10,422 distinct sampled modes and 1,395 primary peak modes. The new real-mode mean residual fits range from 53.21% to 58.56% across eight ensembles. The low-temperature PIPL OMP slopes are 0.733 at the reference peak and 0.766 at half frequency. The paired configuration-bootstrap interval for their difference is [−0.0698, 0.0005]. Only five configurations enter the largest size.

## How to reproduce

Run from the directory containing `solution.md`. The tested environment used Python 3.10.19 with NumPy, SciPy, pandas and Matplotlib as pinned in `requirements.txt`. Compilation used g++ 11.4, C++17 and `-ffp-contract=off`. The small verification paths use the shipped tables and coordinates. No network is needed for the numerical work once the dependencies are available.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 audit_posted.py --outdir history
python3 summarize_and_plot.py --outdir results
python3 verify.py --tables results
python3 verify_windows.py --tables_only
python3 inspect_mode.py --figure example.png --fields example.npz
python3 verify_physics.py --outdir physics
```

`verify_physics.py` compares C++ and Python all-pairs results for all 125 structures. The maximum absolute Hessian entry difference was below $3.5\times10^{-12}$ and the relaxed moduli agreed to within $8.6\times10^{-13}$. Eight direct mode checks included explicit refits with each selected atom omitted. The largest weight discrepancy was below $5.6\times10^{-14}$.

The original aggregation code read all eight new tables and reproduced the point estimates in all 75 frequency windows. The new code uses more bootstrap draws for intervals. Running `python3 verify_windows.py --outdir all_windows` repeats the low-temperature PIPL comparison without subsampling. A single spectral interval, all-pairs Python Hessian, direct plane-wave QR and dense OMP reproduced the raw counts on 1,036 sampled modes and added 110 modes. The uncapped OMP slopes are 0.736 at the peak and 0.767 at half frequency.

`python3 reproduce.py --work replay --run_synth` rebuilds the mode tables from the bundled coordinates. `python3 reproduce.py --work fresh --source fresh --run_synth` regenerates configurations from seeds before analysis. Use different empty work directories. `README.md` documents the smaller smoke test, data keys, outputs and compiler commands. The replay from stored coordinates reproduced the 125 Hessian and bulk-response file pairs, all 37 ensemble output CSVs and all 1,395 decompressed peak records byte for byte. Run `python3 verify.py --modes replay/analysis --tables replay/summary --compare_release` for a comparison with exact count and index checks and tolerances for floating-point differences. The historical comparisons and rerun summaries were also rebuilt from their input tables and checked in a clean copy. Both figures and the C++ energy checks matched.

The platform format check is `python3 check.py submission` from the enclosing directory. That check only tests the submission format.

## Sources consulted

* The supplied problem statement, platform issue, three review requests and submitted source and data files. The [original materials at the linked revision](https://github.com/Schuture/physics-commons-solutions/tree/f15a219a1e15b50afbf24ba0cb9a681bf030c235/swarm/PC-003908) and [repository listing](https://api.github.com/repos/Schuture/physics-commons-solutions/git/trees/f15a219a1e15b50afbf24ba0cb9a681bf030c235?recursive=1) supplied the provenance check. GitHub metadata and Git object IDs were used to verify the historical input files.
* Moriel, Lerner and Bouchbinder, [arXiv:2304.03661](https://arxiv.org/pdf/2304.03661#page=5), [Phys. Rev. Research 6, 023053 (2024)](https://journals.aps.org/prresearch/pdf/10.1103/PhysRevResearch.6.023053#page=6), for the scaling argument near Fig. 4c and the distinction between oscillator participation and a particle-based measure.
* [Mahajan et al., arXiv:2409.13169](https://arxiv.org/html/2409.13169v2) for the cluster comparison. [Mizuno and Minamitani](https://arxiv.org/abs/2601.19118), [DOI 10.1063/5.0359559](https://doi.org/10.1063/5.0359559), for the distinction from ensemble transverse spectral weights. [Lerner and Bouchbinder, arXiv:2210.10326](https://arxiv.org/abs/2210.10326) for hybridization in individual modes.
* Numerical tools included the SciPy dense and sparse eigensolvers, sparse factorizations, spatial neighbor searches and rank statistics. An independent all-pairs Python implementation checks the replacement C++ engine. The table, selection and plot checks are included with the solution.

## Remaining limitations

There is no independent oscillator identity or coupling measurement for each atomistic mode. A substantial part of the residual remains unexplained. Frequency windows and projected weights depend on the finite box, the wave basis and the fitting choices. Large systems inherit the 1024 reference. These data do not establish equilibration, a thermodynamic size law, identification in the rare low-frequency tail or behavior in three dimensions.
