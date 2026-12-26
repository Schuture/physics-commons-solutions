# Periodic Einstein–scalar initial data (PC-003789)

[Solution](solution.md) · [Revised issue text](issue.md) · [Reply to review](RESPONSE.md) · [Result](result.json)

The solver takes the prescribed scalar gradient, normal momentum, potential values, conformal metric and TT tensor on a periodic grid. It supports prescribed mean curvature (CTT) and fixed positive conformal factor (CTTK). The branch diagnostic is local. Section 4 distinguishes necessary conditions on conformally flat data with restricted geometry from an existence construction that allows large TT shear.

## Reproduction

Run the following from the directory containing this README, with Python 3, NumPy, SciPy and SymPy installed. The scripts write their JSON files to `data/`.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 verify_symbolic.py
python3 run_1d_analysis.py
python3 verify_fold_bvp.py
python3 run_3d_experiments.py
```

The first three commands reproduce the review corrections and the independent fold check. Then run `python3 verify_revision.py` to test the analytic derivatives, fold, paired solutions, boundary-value comparison and integral identity against numerical tolerances. To redraw [Figure 1](data/fold.png), run `python3 plot_fold.py` after the 1D script. The figure is optional and uses Matplotlib. The 3D benchmarks take longer. Floating-point residuals near roundoff and runtime measurements vary with the numerical libraries and machine.

## Locating the checks

- **Fold in §3.3.** `run_1d_analysis.py` calls `fold_1d.py`. In `data/results_1d.json`, look under `test_1c`. The rows in `periodic_noncf_fold_convergence` report a corrected Schur zero at each spatial resolution. At N = 128 this gives λ_c ≈ **0.15468827**, ψ_max ≈ **0.881574**, lowest fixed-W eigenvalue ≈ **+51.4035**, and a Schur eigenvalue within 10⁻⁸ of zero. The `sampled_max` field records a separate continuation sample. The `turning_check` field checks the branch slope and curvature. The `periodic_noncf_fold_step_check` rows vary the continuation step at fixed N. The `matched_pair_example` rows solve both branches at λ = 0.152.
- **Grid values for direct checks.** The N = 128 spatial row includes `fields_at_fold` with ψ, W, the coupled null vector (u, v) and the lowest fixed-W eigenfunction e. The two matched states each include ψ and W. The N = 96 CMC row includes ψ and B = (4/3) W′. All arrays use xⱼ = 2πj/N, j = 0, …, N−1. `verify_revision.py` applies FFTs to these arrays and checks the field and mode equations without continuation.
- **Independent estimate.** `verify_fold_bvp.py` solves the equations, a coupled null mode and the fixed-W eigenproblem simultaneously by adaptive boundary-value collocation. The three tolerance levels are in `data/fold_bvp.json`. The finest gives λ_c ≈ 0.154688270416.
- **Flat CMC Hamiltonian balance in §4, Level 2.** `verify_symbolic.py` checks the local identity including the divergence in `data/symbolic_checks.json` under `flat_cmc_balance`. The 1D script records the two sides and all four terms on the right of (6) in `test_1b.ex1_sign_changing_cmc_cf[*].flat_cmc_balance`. The integrals are divided by the coordinate volume.
- **3D examples in §§2 and 4.1.** `solver_3d.py` implements the numerical operators and constraint solvers. `run_3d_experiments.py` specifies all inputs for the limiting cases, the non-flat example and the conformally flat example with constant momentum. It reports the physical ADM checks in `data/results_3d.json`.
