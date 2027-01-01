# Numerical reproduction

All commands run from the original run root, using only local code. The tested environment was Python 3.12.16, NumPy 2.4.6, SciPy 1.17.1 and mpmath 1.3.0. No network, GPU or data files are needed. Keep assertions enabled.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
./files/python -BW error submission/code/optical.py
./files/python -BW error submission/code/pupil.py
./files/python -BW error submission/code/allocation.py
./files/python -BW error submission/code/receiver.py
./files/python -BW error submission/code/rings.py
./files/python -BW error submission/code/ring_integral.py
./files/python -BW error submission/code/airy_gram.py
./files/python -BW error submission/code/airy_gram.py --exact 6 0 1024
```

The text files under `output/` give full outputs, named after the scripts. The fraction printed by the last command is in `exact.txt`. For the two longer exploratory tables (`airy_large.txt` and `ring_profiles.txt`) use

```sh
./files/python -B submission/code/airy_gram.py --degrees 20 40 80 120 160 240
./files/python -B submission/code/rings.py --profiles 20 50 100 --shifts
```

## Scope of each check

| Script | Arithmetic and purpose | Selected observed results |
|---|---|---|
| `optical.py` | Exact integers and fractions for the signed shift and the product identity, Gram–Schmidt on a hypergeometric law compared to polynomial multiplication. Floating-point quadrature of the rotated packets, taper grid, normalized leading sums and odd-degree assignments. | 9,776 product coefficients through total degree 16. At degree 1024 the rescaled central sum is 1.2523972, and at 1025 it is 2.5035816. |
| `pupil.py` | 105-digit numerical checks of the scaled finite Fourier block and unpadded synthesis. An independent radial Bessel series with integrated monomials checks the kernel and a row of the block. The common phase is removed. | 18 cases at widths $1/4$ and $10^{-16}$, maximum printed $\lambda\lVert v\rVert$ below 1.002. The last column is the maximum absolute error at four radii times $\sqrt{j+1}/\Delta^2$. |
| `allocation.py` | Floating-point lower and upper objectives of (S54), evaluated in rescaled variables. | 54 optimizations, including widths as small as $2^{-5130}$. All relative gaps below $10^{-7}$ in this run. |
| `receiver.py` | Direct numerical evaluation of the discrete Fourier fields on reproducible random complex amplitudes with conjugate symmetry. Subtracts integer-grid intensities and compares with the predicted folded complex cross terms. Separately constructs the real leading matrices. | Eight tests, three groups each, degree 36 through 901. Largest cross-term discrepancy below $1.3\,10^{-14}$ and all tested least singular values above 0.21. This checks the configured phase and overlap algebra. The proof treats the actual field tails and finite-sample risk. |
| `rings.py` | Exact rational jets from two independent recurrences, triangular Lommel conversion, simple bulk proxy plus exact ring pivots. Numerical independent sampling at Bessel zeros. | Jets through 35, 98 rational Gram tests and 34 sharp last pivots. Normalized pure angular ring energy at 128 is 0.4544941. The optional profiles use high-precision elimination on the **unweighted** bulk proxy, only a polynomial comparison. The angular-shift experiment includes nonzero remainders. |
| `ring_integral.py` | Direct 60-digit numerical integration of the Hankel transform at three positive zeros of $J_1$, compared to the finite Lommel expansion including its phase, for all 13 displayed degree/order pairs in the script. | 39 cases, largest absolute discrepancy below $10^{-50}$. |
| `airy_gram.py` | Exact Jacobi and Lommel transformation, exact line projections checked by Rodrigues, optional exact elimination, otherwise floating-point QR in a Jacobi basis. | 81 exact projection checks, 52 QR comparisons with exact fractions. The small exact command gives `12819998341042445504/6203129642304309`. |

## Using the two variational computations

For `allocation.py` each variable is written as the smaller of its two individual bounds times a nonnegative scalar $t_e$. Call the resulting rescaled objective coefficients $w_e$ and constraints $\sum_e f_{ie}t_e^2\le1$. Every positive vector $v$ gives the upper objective
$$
 \frac12\left(\sum_i v_i+\sum_e\frac{w_e^2}{\sum_i v_i f_{ie}}\right)
$$
by completing squares. The program minimizes this with L-BFGS-B and a rescaling iteration. It rescales the corresponding primal candidate to satisfy both families of inequalities. The reported gap compares these two values. It uses logarithms and negligible terms may underflow. This diagnostic is numerical. The midpoint column gives $\log_2(L^{-2}/W_{m,h})$ at $h=m-2\lfloor m/4\rfloor$.

For `airy_gram.py --exact M H D` choose an integer $D\ge4$ so $\Delta=1/D$. The returned number is the minimum with the normalized leading coefficient in (S56) of
$$
 \mathcal B_0(P)^2+D\sum_\ell t_\ell^2/(\ell+2),
$$
using (S98) and (S111). This fixes one concrete comparison form. Its value is within absolute factors of $r_{m,h}^2$. The tables divide it by $m^3\Delta^{-2/3}$. To estimate the individual cost use $(m+1)^2W_{m,h}^2$ divided by this minimum. For all widths these matrices give a polynomial bracket for the full camera count. The much larger Gaussian variational formula (S103) is an analytic threshold characterization. No numerical evaluation of that optimization is claimed.

All checks concern finite instances. None supplies asymptotic constants or replaces the analytical estimates.

