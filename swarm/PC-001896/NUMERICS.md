# Numerical implementation and data dictionary

Run `bash run_suite.sh --quick` from this folder to re-diagonalize the stored matrices, repeat two independent on-shell calculations, and check internal consistency. Run `bash run_suite.sh --full` to rebuild the archive and the tables from the interaction. No download is required. The shell script sets the linear algebra libraries to one thread.

## Inputs

`plasmon_vc_v3.cpp` supplies the original grid construction, the tabulation of $q^2 W$, and the one-shot normal self-energy. Its standalone executable is a **legacy diagnostic** for `legacy_test.py` only. The revised solver is `revised.cpp` with `crossed.hpp`. Its two stages are invoked as

```text
revised outer output.bin nt 0  T k_compact freq loop
revised cross output.bin nc nr T k_compact freq loop
```

`nt` is the number of ordinary cosine nodes multiplying the analytic triangle. `nc` counts polar nodes **per leg** of the box, excluding the analytic subtraction weight. `nr` counts radial nodes per split panel. `freq=0` uses the external frequencies specified in the solution. `k_compact=1` selects the four-panel grid. `k_compact=0` selects panels bounded by $0,0.85k_\mu,k_\mu,1.15k_\mu,1.8k_\mu,4.5$, where $k_\mu=\sqrt{\mu}$. Changing the external momenta also moves the breaks of the internal box integral.

| Grid | $T/E_F$ | $n_k$ | $n_\omega$ | `loop` | $n_l$ | `n_m0` | `n_m` | `m_grow` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `base` | 0.01 | 12 | 12 | 0 | 20 | 1 | 3 | 5.5 |
| `fine` | 0.01 | 12 | 12 | 1 | 25 | 3 | 4 | 3.5 |
| `wide` | 0.01 | 15 | 12 | 0 | 20 | 1 | 3 | 5.5 |
| `warm` | 0.02 | 12 | 12 | 0 | 20 | 1 | 3 | 5.5 |
| `tri` | 0.01 | 12 | 12 | 0 | 20 | 1 | 3 | 5.5 |
| `tail` | 0.01 | 12 | 12 | 0 | 20 | 1 | 3 | 5.5 |

The `base` run tests 12, 24 and 48 polar nodes with `nr=4` and varies only the box radial order from 4 to 6 at 24 polar nodes. The `fine` run repeats the 24 and 48 polar-node calculations with the refined internal frequency and triangle radial grids. The other runs use 24 polar nodes and `nr=4`.

The `tri` control doubles `nt` from 12 to 24 and reuses the base box at `nc=24`. The `tail` control appends contributions from the original internal frequency cutoff $M=\max(60,|\omega_{\rm pole,2}|+20)$ up to 240. The commands `outer-tail` and `cross-tail` apply a 12-node log-Gauss rule on each of the two intervals $M<|\omega_m|<240$ for the triangle, crossed self-energy and box. The assembly adds these increments to the base matrices without changing any grid point in the original interval. The one-loop reference is unchanged. For both controls, arrays identical to those of the base grid are read from the `base_` archive keys.

The internal frequency count depends on the external pair. `n_m0` is a half-width in units of $2\pi T$ for the exact cells, and `n_m` is a Gauss order on continuous panels. `build_internal_m_grid` takes the shift $\omega-\omega'$ for the triangle and $\omega+\omega'$ for the box, marks the shifted window as discrete when the shift in units of $2\pi T$ is within 0.05 of an integer, and inserts panel boundaries around the indicated poles otherwise. The real-frequency-axis spectrum is never continued from imaginary frequencies.

## Triangle calculation

For transfer length $l$ the two denominators have the form $a+u\hat k\cdot\hat l$ and $b+v\hat k'\cdot\hat l$, where $a=\mu-k^2-l^2+i\omega_m$, $b=\mu-k'^2-l^2+i(\omega_m+\omega'-\omega)$, $u=2kl$, $v=2k'l$, $c=\hat k\cdot\hat k'$. Choose $r_a^2=a^2-u^2$ with $\operatorname{sgn}\operatorname{Im}r_a=\operatorname{sgn}\operatorname{Im}a$ and likewise for $r_b$. `Omega` uses
$$
\int\frac{d\Omega_l}{(a+u\hat k\cdot\hat l)(b+v\hat k'\cdot\hat l)}
=\frac{4\pi}{r_a r_b}\frac{\log(z+s)}s,\qquad
z=\frac{ab-uvc}{r_a r_b},\quad s^2=z^2-1.
$$
For equal signs of the imaginary parts, combine the two denominators with a Feynman parameter $x$ and integrate over the sphere. This leaves $4\pi$ times the integral from 0 to 1 of the inverse quadratic
$r_a^2x^2+2(ab-uvc)x(1-x)+r_b^2(1-x)^2$.
Substitution $t=x/(1-x)$ gives the logarithm above on continuation from $z=1$. For opposite signs one can first reverse the sign of an entire denominator, including its direction term. This flips one $r$ and leaves $z$ unchanged. Choose the root $s$ with the same real-part sign as $z$ to avoid subtractive loss. For $|z-1|<10^{-4}$ use the expansion $1-h/3+2h^2/15-2h^3/35$, $h=z-1$. At $c=1$ partial fractions give
$$
\frac{2\pi}{ub-va}\left[\log\frac{a+u}{a-u}-\log\frac{b+v}{b-v}\right]
$$
with the coincident-denominator limit $4\pi/(a^2-u^2)$. The repeated-root branch of the legacy comparison integral uses $\int_0^1 (x-r)^{-2}dx=-1/[r(1-r)]$, correcting the former sign. The solver samples both formulations against `I_Omega_exact` in the original driver. `verify_signs_and_limits.py` tests the formulas separately by adaptive quadrature. The derivative check in that script only differentiates a scalar free propagator at fixed transfer. It does not establish a Ward identity for a self-consistent interacting solution.

## Crossed calculation

For each $p,k$ the vectors of angular weights for all eight $r$ and all tabulated transfers include the forward correction in Section 3.2 of the solution. They are divided by $8\pi\alpha r$ during the contraction. `Leg` builds an orthonormal basis by picking the vector of largest residual norm, projecting it out and repeating. The stopping criterion is a residual 2-norm below $2\times10^{-7}L(k,p)$ for each input vector. Linear interpolation on the transfer grid commutes with this basis change.

The azimuthal propagator depends on frequency through $y=|\omega_m-\omega-\omega'|$. `Transfer` projects it on the two leg bases at equally spaced $\log y$ with spacing 0.16. For each requested $y$ the real and imaginary parts are evaluated by eight-point Lagrange interpolation, with complex conjugation for a negative signed frequency. This step is independent of $r$. Both momentum assignments are contracted with their corresponding interaction weights. The stopping criterion for the leg basis concerns the input vectors only. Three separate tests assess the effect on the interaction.

1. `direct_checks.dat` compares selected entries with a direct sum on **identical** $p,\theta,\omega_m$ grids and identical transfer tables, bypassing the leg bases and the propagator interpolation. Each `i,j` is a zero-based matrix index with momentum varying fastest. `diff` is accelerated minus direct.
2. `stress.dat` gives direct 48- and 96-node contractions for the six index pairs containing the largest weighted or unweighted base changes from 24 to 48 at each density. `Vtab` interpolates the angular weights on the transfer table. `Vdirect` applies the same formula at each requested transfer, bypassing that table. Both omit the leg basis and azimuthal interpolation. The pair selection is checked against the full archived matrices in `validate.py`.
3. `point_check.dat` evaluates the forward-sensitive low-frequency box with an independent log-transfer rule and direct screening, including a check of the uniform Matsubara sum. Its `exact=1` row uses all positive and negative frequencies in the rounded number of cells per side through the nominal cutoff. On such a row `n_exact` and `n_high` arguments are ignored. For the other rows `n_exact` gives the number of exact frequencies per sign and `n_high` the order on each tail panel with successive boundary ratio three.

`probe.dat` uses the production weights directly. Here `loop=2` selects the original driver's uniform Matsubara sum. For $k=1$ the probe adds that point as a radial break. `legacy_slices.dat` instead retains the old, unsplit internal grid. `nm` in that file counts the zero-shift internal grid only.

### Forward subtraction test

Test 8 of `verify_signs_and_limits.py` applies the two-leg rule including the corner to
$$
\frac{1+q_1^2(1-c_1)+q_2^2(1-c_2)+q_1^2q_2^2 g(c_1)g(c_2)}
     {q_1^2 q_2^2}.
$$
For both $g(c)=c(1-c)$ and $g(c)=c^2$, the exact angular mean is $L_1L_2+L_1+L_2+1/9$. The rule restores the pole for a constant multiplier. For a smooth term, it can still have a finite-order residual. For example, with $g(c)=c^2$, the endpoint correction adds $(k-p)^2[L-\sum_i w_i/q_i^2]$ to the ordinary quadrature of $c^2$ on that leg. The test checks this contribution on both legs and checks the decrease of the total error from $9.71\times10^{-7}$ to $1.12\times10^{-9}$ at orders 24 and 48. It uses $p=1-10^{-7}$, $k=1$ and $k'=1$ or $1.03$. With $g(1)=0$ this particular correction vanishes.

## Archive and tables

`analyze.py` reads each binary block as native double precision, checks matrix symmetry, and stores upper triangles in `kernels.npz` in NumPy `triu_indices` order. The archive uses no pickled objects. Each key begins with a grid name. Densities are indexed by `rs` in ascending order. `wk` includes $k^2/(2\pi^2)$ and `ww` includes both frequency signs. One can inspect the keys and a matrix, for example, with

```python
import numpy as np
from analyze import symmetric
with np.load("kernels.npz", allow_pickle=False) as z:
    n = len(z["base_k"]) * len(z["base_w"])
    box = symmetric(z["base_24_4_c5"], n)  # r=2, 24 angles, order 4 in p
    print(box[5, 5])
```

* `all_results.dat` selects the corrected momentum assignments and product-integrated external averages for each named calculation. `angular_convergence.dat` also includes the `raw` external cutoff and `momentum=copy` controls. The latter recreates only the old copying operation on a newly integrated box. `legacy_test.dat` is the actual former solver test.
* `dlam_tri`, `dlam_cr` and `dlam_sig2` are signed shifts. `lam_vc_vert` diagonalizes with both interaction corrections and unmodified reference lines. `lam_vc_full` additionally includes the pinned self-energy. `red_pct` refers to the latter. `overlap` is the absolute inner product of the normalized symmetrized modes. `gap0` and `gap2` are spacings of the largest two **eigenvalues**, not excitation gaps.
* `matrix_changes.dat` compares adjacent angular orders. With $S=\operatorname{diag}(s_i)$ for the bare reference, `rel_Frobenius` is $\|S(V_c^{\rm lo}-V_c^{\rm hi})S\|_F/\|S V_c^{\rm hi}S\|_F$. `max_abs_V` is the largest unweighted absolute matrix change.
* `one_loop.dat` tests only $\lambda_0$ by evaluating $W$ directly. `restore=1` includes product integration. The two `nw=20` rows per density use four low frequencies and 16 log-Gauss points, first through 30 and then through 60. For 21 and 42 radial nodes, there are respectively three and six nodes per panel on the seven panels with breaks at $k_\mu$, $k_\mu\pm0.04$, $k_\mu\pm0.18$ and $1.8 k_\mu$.
* The two `*_vc.dat` files use the nearest radial node on both external legs. `Delta0` and `DeltaVC` are the eigenvectors divided by their respective symmetrizing weights and normalized to one at the first frequency there. They are linearized modes.

`validate.py` checks the archived eigensystems and tests the perturbative shift formulas by symmetric differences of newly computed eigenvalues at correction strengths $\pm10^{-4}$. As an independent normalization check it solves the original matrix $-V_{ij}b_j|G_j|^2$ with SciPy’s nonsymmetric eigensolver. With left and right leading modes normalized by $l^\top r=1$, the derivative is $l^\top (\delta M)r$. It compares both eigenvalues and each signed projection to the symmetrized calculation. It checks all ten numerical tables in `solution.md`, the summary table in `README.md` (and `ISSUE.md`/`RESPONSE.md` when present), and the claim and machine-readable sweep in `result.json`. Numerical tolerances in the tests guard against regressions. They are not physical uncertainty estimates.

## Repeating a single check

To inspect the bare-reference angular orders and momentum-copy control, use the following column selection from the directory containing the data.

```bash
awk 'NR==1 {sub(/^# /,"")} NR==1 || ($1=="fine" && $5=="g0") {print $1,$2,$3,$4,$5,$6,$7,$16,$21,$22}' angular_convergence.dat
```

The fields are the grid, $n_c$, $n_r$, external prescription, reference, momentum assignment, $r_s^*$, signed crossed shift, reduction in percent and $R_V$. Change `fine` to `base` to include the 12-node run and the order-six radial test.

To recalculate the two on-shell points without the matrix archive or the C++ program, run `python3 point_check.py --quick`. The full `python3 point_check.py` includes the uniform-frequency check and the cutoff scan. The small C++ point and legacy tests can be run separately with

```bash
g++ -O3 -std=c++17 -fno-math-errno -ffp-contract=off probe.cpp -o probe
./probe --legacy
./probe
./probe --stress
```

For the former shared-order eigensystem comparison only, use

```bash
g++ -O3 -std=c++17 -fno-math-errno -ffp-contract=off plasmon_vc_v3.cpp -o legacy
python3 legacy_test.py --exe ./legacy
```

This last command writes `legacy_test.dat` at the five-decimal precision of the earlier run.
