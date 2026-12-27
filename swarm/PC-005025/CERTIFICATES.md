# How to check the SDP witnesses

Run from this folder with Python 3.10 or later. A single size is enough to inspect one comparison.

```sh
python3 -I -S -B portable.py --N 5
python3 -I -S -B portable.py
```

These commands use only the standard library. They load the saved points, reconstruct the physical problem in Section 1 of [the solution](solution.md), and check both sides of the SDP optimum. They do not read the derived tables. The tests use integer inequalities, including for the accuracy decisions. Only the printed diagnostics are rounded. Failed or inconclusive inequalities raise an exception. The largest check uses dense arrays and can take considerably longer than the small ones.

The other implementation, `replay.py`, uses python-flint, SciPy and NumPy. Its upper check works with the sparse field equations. It certifies the reported upper endpoints by rounding up from a scalar Schur complement. The independent check below uses the full background inverse, polarization variables and direct pivots of the **entire** augmented slack at the saved upper endpoint.

## 1. Inputs and arithmetic

In `data/study`, `reference_NN_1.json` contains a real multiplier vector `y` and the two endpoints `cert.lower`, `cert.upper`. The corresponding NPZ contains an array called `T` of complex second moments. Other worker JSON files with an upper certificate each contain their own `y` and `cert.upper`. A failed run has no certificate. Read each real number as its exact binary64 value, including the real and imaginary components of the NPZ. The verifier checks that each is representable on its integer lattice. Grid indices use row-major order with zero origin. The design consists of the rows and columns $3,\ldots,N+2$.

In `portable.py`, write $q=2^{448}$. An integer triple $(a,b,r)$ represents $(a+ib+e)/q$ with $\lVert e\rVert_1=|\operatorname{Re} e|+|\operatorname{Im} e|\le r$. For a midpoint $z=a+ib$ the following rules give enclosures.

* Addition and subtraction add the radii. Conjugation and projection onto a component preserve the radius. Halving rounds both components down and adds one unit to the ceiling of the halved radius.
* For multiplication of midpoints $z,w$ with radii $r,t$, round each component of $zw/q$ down. Use radius $2+\lceil(\lVert z\rVert_1 t+\lVert w\rVert_1 r+rt)/q\rceil$. This follows by expanding the product and using submultiplicativity.
* For inversion let $d=\max(|a|,|b|)>r$. The modulus of $1/(z+e)-1/z$ is at most $r/(d(d-r))$. Round the components of $q^2/z$ down and use radius $2+\lceil 2 q^2 r/(d(d-r))\rceil$. One factor of two bounds the complex 1-norm by twice the modulus. The two extra units cover both rounding errors.
* Compute $\pi=16\arctan(1/5)-4\arctan(1/239)$. Each term of an alternating arctangent series is floored in absolute value to lattice units. The radius pays one unit per term, plus one for the tail beginning with the first term smaller than a unit. Division by five in the wave number and susceptibility uses the same reciprocal rule.

## 2. Reconstructing the background

The verifier builds the full five-point $L_b$. In grid order its half-bandwidth is $N+6$. It factors $L_b=B\Delta B^T$ using unit lower triangular $B$, checking each reciprocal and retaining the band. The transpose is ordinary. For $G=L_b^{-1}$ we have $B^T G=\Delta^{-1} B^{-1}$. Therefore for $j\ge i$,
$$
 G_{ij}=\mathbf 1_{i=j}/\Delta_{ii}-\sum_{k>i} B_{ki}G_{kj}.
$$
Process rows from the bottom, filling the diagonal after the off-diagonal entries and using symmetry. This also checks that the inverse exists. Set $P=\operatorname{Im}G_{oo}$ and require $P>0$. As in Section 3.2, form
$$
 K_z=I-sG_{DD},\qquad h_z=sG_{Do},\qquad c_z=i\overline{G_{oD}}^T/P.
$$
In these coordinates the normalized objective is $1+\operatorname{Re}(c_z^\dagger \eta)$ for first moment $\eta$.

## 3. Checking the endpoints

For $m=N^2$, let $d_j=y_j-\mathrm{i}\, y_{m+j}$, where $\mathrm{i}=\sqrt{-1}$. The verifier checks strict positivity of
$$
 \begin{pmatrix}
 \operatorname{Herm}(\operatorname{diag}(d) K_z) &
 -(d\odot h_z+c_z)/2\\
 -(d\odot h_z+c_z)^\dagger/2 & U-1
 \end{pmatrix}.
$$
On a feasible moment matrix its trace pairing is exactly $U$ minus the power. In particular, the last pivot must be positive even if the raw solver cost was infeasible. Each reference upper endpoint gets the same check.

For a lower endpoint, require that the second moment $T$ is exactly Hermitian. Recover
$$
 \eta_i=\overline{(K_z T)_{ii}/h_{z,i}}
$$
after checking that every divisor excludes zero. This formula defines the exact mean, so all lifted design equalities hold. Verify $T-\eta\eta^\dagger\succ0$ and bound the objective from below. The maximum of that lower bound and 1 must cover the claimed endpoint. The value 1 is feasible by vacuum, $z=0$.

For both Hermitian matrices, a pivot enclosure must contain zero in its imaginary component and have strictly positive real lower bound. Elimination uses the real pivot and the conjugate-transposed column in the Schur update. The exact pivots are real by Hermitian symmetry. The completed checks imply the inequalities in Section 5.3 by weak duality.

## 4. Auditing the comparisons

The script compares the archived `d_cert` values as numerical scalars with the new brackets. It checks that the five failures exceed the threshold even at the reference upper endpoint. For all new successful comparisons (including the dense Newton baseline and its matched-barrier-floor sensitivity check `newton_floor`) it tests the target at the lower endpoint. It also checks the fixed sparse excess cap, verifies that dense Newton's upper bound is strictly tighter than both sparse and Clarabel at every tested size, checks the achieved-error mismatch for calibrated runs and checks the loose Clarabel counterexample. The old finite-penalty status flags, measured time and memory play no role in these tests.

The script also reports the comparison medians and their ratios from the individual measurements: fixed sparse versus dense Newton at all sizes ($N=2$–$12$), polarization Clarabel (repetitions 2 through 4, excluding the pilot) versus calibrated sparse (repetitions 1 through 3) at $N=2$–$8$, and field Clarabel versus calibrated sparse at $N=3$–$6$. For the full table and summary check use `python3 -B analyze_and_plot.py --check` as described in [README.md](README.md). Timings are observations. Reproducing the arithmetic from saved logs and repeating a wall-clock experiment are different tests.
