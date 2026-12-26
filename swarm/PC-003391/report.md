# Revision report for PC-003391

## Main result

The shell shift in the earlier submission, including every term containing a left–right difference, follows from Endo, Mura and Tsuji, Eq. (112). The flavor identity in their Eq. (49) leaves the chiral structure in Eqs. (80)–(83) free. The revised issue is in [issue.md](issue.md).

The partial result beyond that identification is in [solution.md](solution.md) §§2–3. With the spin block and prescribed kernels specified there, transposition of the star inverse constrains the phase-odd part of its second-order retarded and advanced coefficients to be antisymmetric. Equation (5a) evaluates the allowed off-diagonal component. The derivation and the polynomial check in [derive_cpv_sympy.py](derive_cpv_sympy.py) supply independent ways to check the vanishing diagonal components. The statistical propagator obeys a different equation. For prescribed bath kernels the integrated phase-odd mass and bath terms sum to the divergence of the first-order current. The local numerical example concerns a change of occupation weight at fixed kernels.

I withdrew the reported range at 11.5 GeV and the extrapolation to zero regulator. In the original scalar diffusion comparison with direct sampling at all 246 active sites of a 1,161-point wall, changing the momentum inputs from (28, 16) to (48, 24) changes the sign of the `complex_re` comparison. The respective values are +14.32% and −6.63% with the original integration endpoint. A separate flux collocation calculation at a common endpoint changes the finite-difference comparisons by less than 0.004 percentage points each. These are diagnostics of the sampling problem. The comparison also changes dispersions, projections and weights.

## Reproduction

Run these commands from the directory containing the Python files. The calculation uses one CPU thread. No online data or external input files are required.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B derive_cpv_sympy.py
python3 -B local_current.py
python3 -B htl_transport_bvp.py
python3 -B verify_revision.py
```

The first three commands regenerate `sympy_verification.json`, `local_current.json` and `numerical_results.json`. The last one checks the saved records and independent numerical controls. To run just the sign diagnostic use `python3 -B htl_transport_bvp.py --case 1161 28 16 --case 1161 48 24`. This leaves the full record unchanged. Section 6 of the solution lists dependency versions. The separate platform format check is `python3 check.py submission` in the parent directory. It does not evaluate the physics.

In a clean copy without the three generated records, the commands above regenerated all three files byte for byte. The symbolic and numerical controls passed. The largest banded-equation residual relative to the maximum source was $2.316\times 10^{-13}$. This checks the linear solves only. The table entries agree with the saved records to the displayed precision. The platform checker returned `format ok`.

## Materials and sources

I used the supplied problem, issue, review and original submission and checked the following primary sources against the revised conventions.

- [M. Endo, Y. Mura and T. Tsuji, *Systematic derivation of the Boltzmann equation for electroweak baryogenesis*](https://arxiv.org/html/2607.28321v1), especially §§3.1–3.4, 5.3.2 and Appendix A. The [PDF](https://arxiv.org/pdf/2607.28321) uses (5.43) for HTML Eq. (112).
- [K. Ning, *CP-violating currents from resummed mass mixing in electroweak baryogenesis*](https://arxiv.org/html/2611.38991v1#S4), especially the local current and continuity equation in §4.
- [M. Postma, J. van de Vis and G. White, *Resummation and cancellation of the VIA source in electroweak baryogenesis*](https://arxiv.org/abs/2206.01120), for the distinction between the canceled insertion source and the phase force.

Tools used for verification include Python, SymPy for exact polynomial and Taylor calculations, NumPy for quadrature, SciPy for root finding, banded and collocation solves and adaptive quadrature, and Ruff for Python formatting and lint checks.

## What remains open

The analysis does not isolate an independent thermal mixing source in the electroweak plasma. That requires matching the statistical and collision response, including any relevant coherence, to the dispersive force for the same transported charge. Quantifying its effect ahead of the wall also requires a controlled comparison at fixed dispersion and with consistent reaction and boundary data. No density shift or uncertainty interval for that physical question is inferred here.
