# Reproduction and proof dependencies

**Status.** The two sign scripts in the next section are part of the **computer-assisted proof**. `identities.py` supplies redundant exact algebra checks. Other tests are **numerical** unless explicitly designated exact. No sampling conclusion is inferred from fitting a curve, the legacy replay, or any small instance.

Run from the job root. This run used Python 3.12.16 with NumPy 2.4.6, SciPy 1.17.1, mpmath 1.3.0, SymPy 1.14.0 and g++ 11.4.0 on x86-64. All new source is included. Use the ordinary interpreter with assertions enabled, no `-O`. No network is used by these programs.

```bash
mkdir -p .tmp
(cd submission/code && sha256sum -c SHA256SUMS)
bash submission/code/replay.sh
```

This runs the proof computations and diagnostics, placing new output under `.tmp/recheck`. It compares the exact and sign output, ignoring the elapsed-time field, and displays differences in numerical logs, which can be sensitive to platform and library versions. Use at most 13 OpenMP threads for this command. The legacy comparison is separate.

## Computer-assisted proof

```bash
./files/python submission/code/exact_sign.py
./files/python submission/code/identities.py
g++ -O3 -std=c++17 -fopenmp -ffp-contract=off -fno-fast-math -fno-math-errno -march=native submission/code/certify.cpp -o .tmp/certify
OMP_NUM_THREADS=13 .tmp/certify
```

* `exact_sign.py` reconstructs C5 from the two rational derivatives, checks integer coefficients after subtraction, and checks the F1 polynomial table and the second slope derivative. The C5 row gives **637, 47, 4, 63180258621935104, 2265159627984863232** for length, degree, minimum, maximum and sum. The F1 table has 42 slots and one negative entry, treated by the explicit inequality in F1. See `exact_sign.txt`. Trust here includes integer polynomial arithmetic in Python and SymPy. `identities.py` re-expands W8's atom and logarithm expressions, the analytic end substitution, the critical-face and W8a coefficients, and T7's seven limiting divergence entries and pivot over exact symbols. See `identities.txt`.
* `certify.cpp` is the global W8 check. Read `app_cert.tex` alongside the code. The proof includes domain coverage, algebra, omitted terms and tails, corner derivatives, and a separate analytic argument on $a/q\le2^{-68}$. No finite grid substitutes for that last region. The code uses binary64 interval endpoints and Taylor models with interval coefficients, not the original rounded scalar coefficients. It assumes ordinary IEEE x86-64 operation, round to nearest, correctly rounded square root and no reassociation, extended temporaries, fused contraction or flush to zero. Keep the compile flags. The algorithm checks the environment and flags and splits on unresolved tests. The result is conditional on correct compiler, hardware, runtime and implementation of these finite steps in the usual sense of computer-assisted proof. There is no claim of a formally verified executable.
* `certify.txt` records **512** derivative boxes and ordinary groups with **36803, 46524, 41068** accepting leaves. Require zero failed boxes, a strictly negative largest upper bound in each group, `PASS` and successful process exit. Printed upper bounds are hexadecimal binary floats. The two derivative bounds are below $-0.035$ and $-0.025$. Elapsed times are cumulative and irrelevant to verification. The run uses box coverage by recursive subdivision, so counts differ from the archived implementation.

## Diagnostics

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
for t in audit sector rectangles trial small_fock clicks transfer edge precision
do
    ./files/python "submission/code/$t.py"
done
```

The output for each script is in its same-name text file.

* `audit.py` independently checks referee proofs 1–4 and check 7. The finite I4 check uses rational bounds at $m=512$ with integer ceiling errors below $2^{-128}$ per sector and a Chernoff tail. Its bound $e_U>1.99$ and the scalar singleton comparisons are **computer-assisted**. The rest is **numerical**. It computes the density moments, spin-zero ratio, derivative growth and beta lower-tail exponent. The last four rows of pairs of lines use 64 digits with extra precision for variation of the unreduced action. The two block determinants, the W7 gap and the F14 slope are positive at all four points, with maximum identity residual below $10^{-41}$. Proofs for all sizes or points are in the text.
* `sector.py` calculates normalized spin distributions and weighted projections using integer transfers, Legendre inversion and exact fractions through $m=512$. The setting is $m=n,\ h=m/2$, with $k=m$ in the strict region and $k=m/2$ on the curve. The display and analytic comparisons are **numerical**. At 512, $m\mathbb E|L-L_0|^2$ is 1.56766 versus the limit 1.53960, the scaled critical second moment is 1.07792 versus 1.02680, and the full-filling spin-zero ratio is 0.78367 versus $\pi/4$. No leading constant for the column with degree two is assumed.
* `rectangles.py` uses seeded complex matrices in three modes. It compares norm and sesquilinear evaluation obtained by harmonic reduction against the direct matrix formulas. The color trace is calculated a second way by expanding each site's color polynomial for a general complex two by two matrix. Six count pairs include $(2,4)$ and $(4,2)$. Maximum error in the displayed metrics was below $10^{-14}$.
* `trial.py` uses 65-digit quadrature of the site trace independently of Taylor models. It recovers physical parameters by solving the stationarity equation and prints both alternatives times $D/(at^2ev^2)$. These are signed values without further division by a chart ratio. At $(10^{-4},0.24,0.999)$ in $(a,q/a,v)$ they are about $-0.0008292462,-0.0006283114$. There are examples at which only the first is negative.
* `small_fock.py` checks the determinant formula by repeated-index hafnians, recursing by matching the first photon. It uses 72 digits for a fixed four-mode circuit with phases and rotations, $k=2,4$ and $\nu=1/4$. All 16 mask probabilities are printed. Through 28 photons the missing masses are $3.2768\cdot10^{-11}$ and $4.25984\cdot10^{-10}$, matching the exact pair-law tails to better than $10^{-61}$.
* `clicks.py` generates independent complex Gaussian QR frames with phase correction and explicit seeds. It computes the **full** click law for each U by subset differences of vacuum-containment determinants. It integrates proposal coins through a pair cutoff (64, 108 or 190 at means 1, 2 or 4), rejecting the omitted pairs. The last column upper bounds that proposal tail before normalization using the successive pair ratios. It caps the unnormalized score at $M=m$, includes the exact timeout probability for the listed trial cap with vacuum fallback, sums over totals, normalizes within each circuit and averages TV over circuits. The independent reference is C1 through the same cutoff. Compare `clicks.txt` for counts, means, empirical standard errors, maximum timeouts and tails. The $m=k=12,\nu=1$ average is 0.1379063 with standard error 0.0006312 (512 frames). This tests the determinant proposal alone even when the theorem's finite plan selector would use fallback. The quarter-filling row is outside that proposal's proved range. The script uses five workers. For a smoke test add `--quick`. The full informative sampler with existential constants is not a numerical deliverable.

## Older computation, numerical comparison only

The legacy source in the supplied material matches [the pinned public file](https://github.com/Schuture/physics-commons-solutions/blob/275b912ae8ae748c3d1e3f2d6c4f5df27365a2e1/swarm/PC-009841/spin_bound.cpp), git object `b2da52293cae5a35633f80b8fa5f5f674aa3ac23`, SHA-256 `84f25189a959ad9a7e0704384b7f248fc0f5f9217aebf364095a6736d869b339`. The new verifier adapts the real expressions and traversal of this source. The arithmetic, rounding proof and new output are distinguished above. To repeat the old comparison separately, with the supplied inputs available, use

```bash
g++ -O3 -std=c++17 -fopenmp -ffp-contract=off -fno-fast-math -fno-math-errno files/material/material/run/spin_bound.cpp -o .tmp/spin_bound
OMP_NUM_THREADS=6 .tmp/spin_bound
```

`spin_replay.txt` records the 118549 old leaves. The old code and any later stress test are unnecessary for the revised theorem.

## Additional transfer diagnostic (numerical)

`transfer.py` checks the differential of a fitted root in two ways and probes the finite-size count slope. Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ./files/python submission/code/transfer.py`. It uses four workers for the larger points and can use about 12 GB in aggregate at 1920 modes.

The physical pair is $(0.1,1)$ in filling and occupation. Scalar $q,z$ are rounded from `audit.py`. Draw independent labeled sites from this target. Reject a draw only when the solution of the three squared-length equations has a component below $10^{-6}$, resampling with a cap. Use two orthogonal active lists, one inactive direction, and a conditional Haar completion on the remaining space. The masks are planted, with no slope, residual-angle or inverse-norm filter. At 40 and 60 modes (seeds 941 and 961), differentiate with respect to all $m^2$ orthonormal skew directions and separately contract by the complex-linear traces and antilinear bilinear forms. The latter also computes the moving-frame terms by differentiating the QR coefficients in rank-one directions. The reported trace residual is the maximum discrepancy for the four unorthogonalized columns after division by $m^2$. The two methods for the moving centers are checked separately, with tolerance $10^{-9}$. The finite differences use an independent Newton refinement at offset $4\cdot10^{-6}$ and test the field and count derivative.

The larger rows of `transfer.txt` give size, number of feasible draws, median attempts, median real pivot, median absolute error in the total center from its empirical target, median absolute third center, median norm of the change if frame coefficients are frozen, median alignment slope and number of nonpositive slopes. Seeds are $20270101+100m+i$ for $i$ starting at zero. At 120 and 1920 modes the median slopes were about $-0.026$ and $0.107$, versus a positive $0.11663$ limit. A nonpositive local derivative on an unaligned planted instance is a different event from failure of any algorithmic acceptance test.

## Spectral check on the physical joint law (numerical)

Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ./files/python submission/code/edge.py`. The `full` row computes all 256 mask probabilities for each circuit at eight modes and returns that circuit's conditional mean of each statistic. The `tilted` rows use the proved identity in `app_edge.tex`, `sec:edgecheck`. They draw totals from the pair law, conditional mask sizes from a hypergeometric law, and the tilted compression spectrum using independent beta variates and a QR frame. This test applies at full readout. It does not draw a pattern conditioned on the input unitary. L1 and L2 are the largest and second largest squared singular values, with zero padding and vacuum included. The standard errors in `edge.txt` refer to the sample means across frames or draws. The two median columns concern medians of conditional means on the first row and of individual draws on the others, so only the mean columns are compared. Each row uses sixteen batches with consecutive seeds starting at the listed base. The first three means agree to within 1.22 combined empirical standard errors across methods. The last row gives 0.0599667 and 0.0509886 against the F4 limit of 0.0602418 and upper edge 0.0539041.


## Input precision check (numerical)

Run `./files/python submission/code/precision.py`. With 90 decimal digits, deterministic pseudo-Gaussian seed 71461542, $\nu=\sqrt2$, $\tau=2^{-15}$ and $B=120$, the test computes input precision, mean trace distance, translated Gaussian mean separation divided by $\sigma$, the finite polar expansion against Hermitian diagonalization and the trace distance of the two pure circuit states from the determinant overlap. See `precision.txt`. At the three sizes the polar Frobenius discrepancies are below $1.2\cdot10^{-14}$ in units of $2^{-120}$. The circuit errors are below 0.17 of the Lipschitz bound. The inequalities for the proof follow from the analytic estimates in `app_access.tex`.

