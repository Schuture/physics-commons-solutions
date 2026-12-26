# Periodic Einstein–scalar initial data (PC-003789)

[Solution](solution.md) · [Revised issue text](issue.md) · [Reply to review](RESPONSE.md) · [Result](result.json) · [Revision report](report.md)

The solver takes the prescribed scalar gradient, normal momentum, potential values, conformal metric and TT tensor on a periodic grid. It supports prescribed mean curvature (CTT) and fixed positive conformal factor (CTTK). The branch diagnostic is local. Section 4 distinguishes necessary conditions on conformally flat data with restricted geometry from an existence construction that allows large TT shear.

## Reproduction

Use Python 3 with NumPy, SciPy and SymPy. To reproduce both review corrections, run these commands from the directory containing this README.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 verify_symbolic.py
python3 run_1d_analysis.py
python3 verify_fold_bvp.py
python3 verify_revision.py
```

The first three scripts write JSON files to `data/`. The fourth checks the saved fields and eigenfunctions, derivatives, step and resolution studies, paired solutions, boundary-value comparison and integral identity. It can also run directly on the included data.

Run `python3 run_3d_experiments.py` to regenerate the longer 3D benchmarks. To redraw [Figure 1](data/fold.png), run `python3 plot_fold.py` after the 1D script. The figure is optional and uses Matplotlib. Residuals near roundoff, iteration counts and timings can vary with numerical libraries and hardware.

## Locating the checks

- **Fold in §3.3.** `run_1d_analysis.py` calls `fold_1d.py`. In `data/results_1d.json`, look under `test_1c`. The rows in `periodic_noncf_fold_convergence` report a corrected Schur zero at each spatial resolution. At N = 128 this gives λ_c ≈ **0.15468827**, ψ_max ≈ **0.881574**, lowest fixed-W eigenvalue ≈ **+51.4035**, and a Schur eigenvalue within 10⁻⁸ of zero. The `sampled_max` field records a separate continuation sample. The `turning_check` field checks the branch slope and curvature. The `midpoint_residuals` field reports the constraints halfway between collocation nodes. The `periodic_noncf_fold_step_check` rows vary the continuation step at fixed N. The `matched_pair_example` rows solve both branches at λ = 0.152.
- **Grid values for direct checks.** The N = 128 spatial row includes `fields_at_fold` with ψ, W, the coupled null vector (u, v) and the lowest fixed-W eigenfunction e. The two matched states each include ψ and W. The N = 96 CMC row includes ψ and B = (4/3) W′. All arrays use xⱼ = 2πj/N, j = 0, …, N−1. `verify_revision.py` applies FFTs to these arrays and checks the field and mode equations without continuation.
- **Independent estimate.** `verify_fold_bvp.py` solves the equations, a coupled null mode and the fixed-W eigenproblem simultaneously by adaptive boundary-value collocation. The three tolerance levels are in `data/fold_bvp.json`. The finest gives λ_c ≈ 0.154688270416.
- **Flat CMC Hamiltonian balance in §4, Level 2.** `verify_symbolic.py` checks the local identity including the divergence in `data/symbolic_checks.json` under `flat_cmc_balance`. The 1D script records the two sides and all four terms on the right of (6) in `test_1b.ex1_sign_changing_cmc_cf[*].flat_cmc_balance`. The integrals are divided by the coordinate volume.
- **3D examples in §§2 and 4.1.** `solver_3d.py` implements the numerical operators and constraint solvers. `run_3d_experiments.py` specifies all inputs for the limiting cases, the non-flat example and the conformally flat example with constant momentum. It reports the physical ADM checks in `data/results_3d.json`.

## Using prescribed 3D fields

The function `run_3d_b` in [run_3d_experiments.py](run_3d_experiments.py) shows both solver calls. On an odd `SpectralTorus3D` grid, supply scalar arrays of shape `(N,N,N)` for Π and V(φ), and `dphi` of shape `(3,N,N,N)` for the coordinate derivatives of φ. The conformal metric and contravariant TT tensor have shape `(3,3,N,N,N)`. Build the metric coefficients with `build_metric_geometry`. A TT tensor can be passed directly, or obtained from a symmetric seed using `project_tt_tensor`.

Use `solve_noncf_ctt` with a prescribed K array or `solve_noncf_cttk` with a positive ψ array and the sign of K. Check `max_res` and `history` for convergence. A returned iterate can also indicate that the iteration limit or a failed line search stopped the solve. Pass the returned `psi`, `K` and `A_bar_up` to `compute_physical_constraints_spectral` with the same geometry and matter inputs. Its `gamma` and `K_dn` are the physical spatial metric and extrinsic curvature. Check `H_max` and `M_max` under grid refinement as in §2.4.
