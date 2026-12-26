# PC-003788 revision report

## Main result

The retained result is a cross-gauge comparison of a geodesic redshift observable. It assumes the same physical initial slice, congruence, tags and frames, and a regular map to the emitters. The four-gauge 2D-inhomogeneous study gives a shell-2 filtered-power spread of 0.00644% at $N=128$ and a factor of 4.857 between the synchronous and radiation slice TT diagnostics. The raw nonlinear fit output is a statistic of the redshift after processing through a free-wave template. All reported bins and the corresponding misfits are in Sections 5.3 and 5.5.

The second-order recovery claim is withdrawn. The B1 chart N rays at $\epsilon=0.05$ give $3.824079\times10^{-6}$ against $2.360743\times10^{-6}$. The relative error of +61.99% persists at $\epsilon=0.01$. The reduced scalar and tensor evolution, the affine endpoint calculation, and the actual emitter proper-time check in Section 5.2 locate an important part of that error. Free propagation also fails to match this driven time history. The former forecasts based on nonlinear template power were removed.

## Reproduction

Use the directory containing `solution.md`. The numerical checks use Python 3.10, NumPy 2.2.6, SciPy 1.15.3, SymPy 1.14 and GCC. Keep BLAS and OpenMP single-threaded. No network access is needed for reproduction.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
make verify
python3 code/review_metrics.py
python3 code/sky_audit.py
python3 code/b1_response.py
python3 code/symbolic_audit.py
make
python3 code/benchB_dpw.py 0.05
python3 code/benchB_dpw.py 0.01
python3 code/benchB_dpw.py 0.01 --case B2
```

`make verify` compares the archived shell summary to the original 2D and 3D JSON, integrates the two-mode ODE, checks the fixed-affine integral and amplitude scaling, re-fits the compact skies, tests angular leakage and reports conditional thermal transfer factors. `CHECKS.md` gives the analytical checks and the distinction between mean and pooled residuals. The B1 reference comes from the time derivative of the specified perturbative tensor. The original snapshot metric derivative is a separate finite-difference comparison.

`solution.md` Section 6 gives the original numerical suites. The baseline simulation data in `conv2d_results.json`, `full3d_results.json`, `ko_quad_checks.json` and `opt_dist_S2.json` were carried over for audit. New compact sky files store arrays, with no pickled objects, and are identified by the case names in `sky_audit.json`. Numerical replays write into scratch space by default. The format checker evaluates structure only.

## Sources and tools

- The supplied problem, issue, numbered review, submitted scripts, C sources and archived results.
- [Domènech, Pi & Wang, Observable Gravitational Wave Strain at Second Order](https://arxiv.org/html/2512.15704v3), in particular Eqs. (10), (11) and (13), for the distinction between the isolated tensor response and the entire signal.
- [Ota, Macpherson & Coulton](https://arxiv.org/abs/2111.09163) for the importance of comparing physical hypersurfaces. [Kou et al.](https://arxiv.org/abs/2112.07626) for the preheating context.
- [Benedix et al.](https://arxiv.org/html/2611.24581v2) and [Ugail](https://arxiv.org/abs/2608.06383) for the other diagnostic approaches listed with the problem.
- Local C compilation, numerical integration, FFTs, spherical harmonics, least squares, symbolic algebra and JSON checks. The arXiv links above were consulted for context. The benchmark and comparison numbers come from the accompanying code and data.

## Still open

A physical stochastic GW spectrum would require separation of waves from motion and other redshift terms, demonstrated weak-field agreement with the driven tensor, reliable physical distances and sampling convergence, and a subsequent free-propagation regime. No nonlinear GW fraction is supplied to the present-day transfer. Nonzero-separation observer correlations and crossing congruences remain outside the demonstrated domain.
