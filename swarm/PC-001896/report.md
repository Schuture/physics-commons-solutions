# Revision report for PC-001896

## Result

The revision addresses the plasmon kernel for one even-frequency, isotropic channel of a single-valley 3D parabolic band at fixed RPA screening. Both the triangle pair and the crossed box lower the projected one-loop eigenvalue in the eight-point bare-line sweep at $T=0.01E_F$. The finite-grid comparison uses two observables. One is the sum of the three first variations divided in magnitude by the reference eigenvalue, $R_V$. The other is the percentage drop $D$ after diagonalizing the truncated kernel including the pinned crossed self-energy. They are different when the eigenvector or the propagator changes appreciably.

I reproduced the original shared angular change at $r_s^*=0.25$ from 31.8% to 39.0%. The new box panels end at the external radii. Each angular rule subtracts the forward pole and restores its analytic integral. Section 3.1 of the solution and tests 8 and 9 in `verify_signs_and_limits.py` explain and check why simply increasing the original angular order on coincident nodes is unsafe. An independent integration in log momentum transfer at $k=k'=1$ gives 14.278 and 70.540 for the first even-frequency box at $r_s^*=2,6$, using the uniform Matsubara sum through the nominal cutoff 60. The earlier dumps used the nearest momentum node. The full calculation also corrects the external Coulomb factors and treats the two momentum assignments separately. The tables distinguish these changes from angular refinement.

On the refined internal grids the reductions range from 9.49% to 70.38%. The maximum changes on increasing only the crossed polar order from 24 to 48 per leg are 0.01698% in the projected crossed term relative to order 48, 0.003588 percentage points in $D$ and 0.00004446 in $R_V$. At $r_s^*=2$, $D=61.91\%$ and $R_V=1.2301$. At $r_s^*=6$, $D=70.38\%$ and $R_V=2.1751$. These are finite-cutoff results. For example, on the base grid at $r_s^*=6$, appending internal frequency panels to 240 changes $D$ from 70.57% to 64.53%.

## Reproduction

Use the directory containing `solution.md` as the working directory. The scripts use one linear algebra thread. No external data or network access are needed.

* `bash run_suite.sh --quick` replays the compressed matrix archive, regenerates and checks the tabulated eigenvalues and shifts, reruns selected logarithmic-transfer tests and verifies analytic identities.
* `bash run_suite.sh --full` builds the C++17 programs and recomputes the data, archive and figure. The standalone original solver is used only for comparison. The revised drivers and numeric settings are described in `NUMERICS.md`.
* `python3 validate.py` checks matched sweeps, compares analytic shifts with finite differences of eigenvalues and audits the reported numbers against `result.json`. The separate platform checker checks format only.

## Verification

I ran the numerical stages separately, assembled the six grid configurations and replayed the resulting archive with `bash run_suite.sh --quick`. All ten numerical tables, the result statement and the reply agree with the underlying data to the printed precision. The finite-difference check of the three eigenvalue variations gave a maximum discrepancy below $7.5\times10^{-9}\lambda_0$. The external 12-to-15 momentum comparison moves the crossed projection by up to 11.74% relative to the latter and the reduction by up to 1.34 percentage points. These changes are larger than the angular differences.

A separate clean-copy check rebuilt `probe.cpp` and regenerated `legacy_slices.dat`, `probe.dat`, `stress.dat`, `one_loop.dat` and the figure byte for byte. The independent on-shell check also reproduced the uniform Matsubara result and the 64-node and extended-cutoff rows. The format checker returned `valid: true` with `format ok`. It does not evaluate the physics.

## Sources and tools

The problem, platform issue, review and previous source package establish the scope, old settings and comparison values. The historical discussion uses the publisher records and abstracts of [Grabowski and Sham (1984)](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.29.6132) and [Takada (1992)](https://www.jstage.jst.go.jp/article/jpsj1946/61/11/61_11_3849/_article/-char/en), along with the [1988 erratum](https://doi.org/10.1103/PhysRevB.37.3726) and its [author-posted text](https://www.researchgate.net/publication/13340416_Erratum_Superconductivity_from_nonphonon_interactions). [In ’t Veld et al.](https://arxiv.org/abs/2612.13500) supply context for eigenvalue perturbation theory. The numerical results were computed from the equations in the package. I used web literature search, Bash, g++ 11.4.0 with C++17, Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and Matplotlib 3.10.8.

## Remaining work

The limiting errors include the external momentum and frequency representation, the internal Matsubara compression, finite cutoffs and the diagram truncation. The calculation holds the screening fixed and omits polarization-vertex effects. The large projected correction at the higher $r_s^*$ points undermines a quantitative transition-temperature inference there. The old long-range temperature extrapolation, scaling rule and subsidiary interaction-model comparisons are withdrawn. Material-specific multiband inputs, tests of competing gap symmetries, cooperative exciton–phonon pairing and spin- and orbital-fluctuation channels remain open.
