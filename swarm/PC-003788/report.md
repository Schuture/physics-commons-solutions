# PC-003788 revision report

## Main result

The retained result is a cross-gauge comparison of a geodesic redshift observable. It assumes the same physical initial slice, congruence, tags and frames, and a regular map to the emitters. The four-gauge 2D-inhomogeneous study gives a shell-2 filtered-power spread of 0.00644% at $N=128$ and a factor of 4.857 between the synchronous and radiation slice TT diagnostics. The raw nonlinear fit output is a statistic of the redshift after processing through a free-wave template. Sections 5.3 and 5.5 list all retained bins and their misfits for the original $N=128$ and 3D runs.

The second-order recovery claim is withdrawn. The B1 chart N rays at $\epsilon=0.05$ give $3.824079\times10^{-6}$ against $2.360743\times10^{-6}$. The relative error of +61.99% persists at $\epsilon=0.01$. The chart N test with both step sizes halved and a $16^2$ sky still gives +61.97%. The reduced scalar and tensor evolution, the affine endpoint calculation, and the actual emitter proper-time check in Section 5.2 locate an important part of that error. Fitting the modified matrices to the finer rays leaves a +10.96% error with the endpoint correction and a −11.51% error when free radiation-era damping is also included. Free propagation fails to match this driven time history. The former forecasts based on nonlinear template power were removed.

A separate replay of the synchronous $N=128$ sky reproduces the arithmetic mean misfits of 0.195, 0.359 and 0.750. Taking the ratio of the pooled norms over each shell gives 0.091, 0.192 and 0.715. Section 3.3 defines both. The bin-1 template value exceeds the full slice TT sum in all four gauges, by factors of 2.84 to 4.73. The slice sum itself is gauge dependent. A separate synthetic example shows how a scalar quadrupole passes the finite eight-azimuth filter.

At $\epsilon=0.01$ with the B2 scalar metric and the tensor set to zero, $P_1=1.612882\times10^{-10}$ and $T_1=1.119013\times10^{-6}$. This is a controlled change to the ray metric. It does not decompose the nonlinear simulations. The old B2 chart S run had 716 failed solves. A consistent finite-difference shooting step gave zero failures. The reproduction commands are in `data/B2_shooting.txt`.

The synchronous $N=128$ test at fixed integration steps and fixed background length changes $T_2$ by −43.58% when going from 12 to 16 angles in each coordinate. With 20 angles per coordinate the change relative to 12 is −44.01%. At $N=64$ in 1+log, halving the integration steps alone at angular order 12 changes $T_2$ by −0.00434%. The angular change from 12 to 20 with those finer steps gives −42.96%. The quoted gauge spreads test fixed sampling only.

The original $32^3$ synchronous sky has a mean relative misfit of 0.59851, a pooled misfit of 0.99864 and $T_1=0.02192$. At fixed ray steps and length, the $12^2$, $16^2$ and $20^2$ skies give $T_1=0.00078691$, $0.00081288$ and $0.00081260$, respectively. This comparison is limited to one evolution and $4^3$ receivers.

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
python3 code/benchB_dpw.py 0.05 --charts NS
python3 code/benchB_dpw.py 0.05 --q 12 --dtau 0.06 --dlam 0.03
python3 code/benchB_dpw.py 0.05 --q 16 --dtau 0.06 --dlam 0.03
python3 code/benchB_dpw.py 0.01 --charts NS
python3 code/benchB_dpw.py 0.01 --case B2
python3 code/benchB_dpw.py 0.01 --case B2 --charts NS --consistent-shoot
python3 code/benchB_dpw.py 0.01 --case scalar
python3 code/test_exact_benchmarks.py
python3 code/test_opt_dist_S2.py
python3 code/replay_sky.py 2d128_sync --quad 12 16 20
python3 code/replay_sky.py 2d64_log --quad 12 12fine
python3 code/replay_sky.py 3d32_sync --quad 8 12 16 20
python3 code/sky_audit.py --work
```

`make verify` compares the archived shell summary to the original 2D and 3D JSON, integrates the two-mode ODE, checks the fixed-affine integral and amplitude scaling, re-fits the compact skies, cross-checks every saved fit with direct Fourier sums and QR, tests angular leakage and reports conditional thermal transfer factors. `CHECKS.md` gives the analytical checks and the distinction between mean and pooled residuals. The B1 reference comes from the time derivative of the specified perturbative tensor. The original snapshot metric derivative is a separate finite-difference comparison.

I reanalyzed all archived gauge results and reran the N = 128 synchronous, N = 64 1+log and 32³ synchronous examples, plus the prescribed flat and radiation controls. The other nonlinear gauge and grid combinations rely on the original runs. `solution.md` Section 6 gives the full numerical suites. The baseline simulation data in `conv2d_results.json`, `full3d_results.json`, `ko_quad_checks.json` and `opt_dist_S2.json` were carried over for audit. New compact sky files store arrays, with no pickled objects, and are identified by the case names in `sky_audit.json`. Numerical replays write into scratch space by default. The revised solution and data guide give the commands for individual checks. The format checker evaluates structure only.

A clean build passed `make verify` and the symbolic audit. The 22 compact skies passed both numerical fits. Two fresh chart N ray traces at $\epsilon=0.05$ reproduced the archived baseline and finer-sky values. The negative control `python3 code/benchB_dpw.py 0.01 --case B2 --charts S` reproduced 716 failed emitter solves and exited with status 2 without archiving an incomplete sky.

## Sources and tools

- The supplied problem, issue, numbered review, submitted scripts, C sources and archived results.
- [Domènech, Pi & Wang, Observable Gravitational Wave Strain at Second Order](https://arxiv.org/html/2512.15704v3), in particular Eqs. (10), (11) and (13), for the distinction between the isolated tensor response and the entire signal.
- [Ota, Macpherson & Coulton](https://arxiv.org/abs/2111.09163) for the importance of comparing physical hypersurfaces. [Kou et al.](https://arxiv.org/abs/2112.07626) for the preheating context.
- [Benedix et al.](https://arxiv.org/html/2611.24581v2) and [Ugail](https://arxiv.org/abs/2608.06383) for the other diagnostic approaches listed with the problem.
- Local C compilation, numerical integration, FFTs, spherical harmonics, least squares, symbolic algebra and JSON checks. The arXiv links above were consulted for context. The benchmark and comparison numbers come from the accompanying code and data.

## Still open

A physical stochastic GW spectrum would require separation of waves from motion and other redshift terms, demonstrated weak-field agreement with the driven tensor, reliable physical distances and sampling convergence, and a subsequent free-propagation regime. No nonlinear GW fraction is supplied to the present-day transfer. Nonzero-separation observer correlations and crossing congruences remain outside the demonstrated domain.
