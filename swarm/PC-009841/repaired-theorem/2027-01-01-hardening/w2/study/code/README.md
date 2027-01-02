# Reproducing the W2 checks

Run in the **run root** containing `files/` and `submission/`. All test inputs are synthetic. Python 3.12.16 with NumPy 2.4.6, SymPy and mpmath from `./files/python` suffices. The floating-point matrix scripts set one BLAS thread. Timings are wall-clock seconds on this CPU job. They are illustrative, include the language and implementation overheads, and can vary. Run the scripts with assertions enabled. All output goes to stdout except for the optional paper transplant.

```bash
./files/python -B submission/code/bench.py
./files/python -B submission/code/exact_marker.py --max-m 256
./files/python -B submission/code/complex_exact.py --full
./files/python -B submission/code/markers.py
./files/python -B submission/code/site_check.py
./files/python -B submission/code/matched.py
./files/python -B submission/code/eight_scaling.py --sizes 4 8 12 16 24 32 40 48
./files/python -B submission/code/eight_scaling.py --sizes 64
./files/python -B submission/code/compact.py
./files/python -B submission/code/compact.py --no-small --sizes 40 48 56 64 --delta 0
./files/python -B submission/code/check_identities.py --full
./files/python -B submission/code/closed_grid.py --max-m 4096
./files/python -B submission/code/closed_score.py --full
./files/python -B submission/code/strip_witness.py
./files/python -B submission/code/band_witness.py
./files/python -B submission/code/quadrature.py
./files/python -B submission/code/budget.py
./files/python -B submission/code/audit_labels.py
python3 check.py submission
```

For a quick run use `--max-m 32` on the integer marker, `--sizes 4 8 16` for the eight-marker timings and `--max-m 128` on the closed grid. Output files named below preserve the observations. There is no reliance on a random timing threshold.

## Contractions

- **`bench.py` → `bench.csv`**. One-marker numerical specialization of `eq:w2det`. Two dense complex quadratic exponentials with linear terms are paired degree by degree through $D=2\lfloor\log_2 m\rfloor$. A sorted tuple represents a mode multi-index in the direct calculation. The formal calculation uses trace powers and the log-series derivative recurrence, with one cross-pair marker. Median of five power runs after a warm-up, and one direct run up to 350,000 indices. About 3 seconds total. Direct checks through $m=12$ have maximum scaled error below $2\times10^{-17}$. At $m=256,D=16$ one marker run took 0.353 s. The index count there is the exact binomial size of the hypothetical direct calculation, with direct time left blank (NA). No attempt was made to allocate that array.
- **`exact_marker.py` → `exact_marker.csv`**. One-marker integer version, about 57 seconds total. All coefficient comparisons use arbitrary-precision integers. The linear data are integers divided by $S=256$, the quadratic data integers divided by $S^2$. At integer data store $C_d=d!$ times the coefficient, restoring the factor $S^{-2d}$ only for the floating-point comparison. With $A=VH$, the recurrence for $C_d$ multiplies $C_{d-k}$ by $(d-1)!/(d-k)!$ and $(\operatorname{tr} A^k+k b^TA^{k-1}Vb)/2$. This follows by differentiating the ordinary exponential of the trace-log. The two-color swap makes the halving exact. The direct method stores multi-factorials times the ordinary monomial coefficients. Both routes agree in all seven overlapping cases. In the permutation tests reversing halves fixes one linear vector and negates the other, fixing both quadratics. Odd contractions vanish with nonzero summands. At 256 modes the power route used 197 bits in its largest matrix entry and 241 in its largest tracked scalar, taking 36.74 s. The dot column bounds running products and sums by absolute values. The deliberately loose envelope uses $B=8(2m)^2 S^2(D+1)^3$ and $B^{D+1}$, since each matrix-power entry is bounded by $(2m S^2)^k$ and the recurrence after division by $B^d$ sums a geometric majorant with ratio at most $(D+1)2m S^2/B$. These examples illustrate bit growth for this specialization only.
- **`markers.py` → `markers.csv`**. The full eight markers of `eq:w2H`–`eq:w2extract`. Six numerical examples use random complex non-coordinate subspaces and nonsymmetric count pairs in both orders, plus equal and zero counts. For comparison the reference builds occupation arrays in an explicit basis and projects onto the lowering kernel by solving the row Gram system. The same outer scalar factors are omitted on both sides. The sparse dictionaries omit identically zero arrays without a floating threshold. Maximum scaled error $2.17\times10^{-16}$ in about 0.35 s total. Times in `markers.csv` are cumulative.
- **`site_check.py` → `site_check.txt`**. Numerical local traces including displacement, tested against truncated Fock matrices at three truncations. Maximum absolute error $1.25\times10^{-15}$ or less at cuts 48 and 72. The two-site example uses two clicked modes, no matched subspace, the full subset sum, all bidegrees, and a 24-point phase average. It includes the dimension factor and equal and unequal residual counts, compared with explicit sector multiplication. Maximum absolute difference $7.64\times10^{-15}$ or less in 17.66 s total. Fourier aliasing and Fock truncation are numerical approximations.
- **`eight_scaling.py` → `eight_scaling.csv`**. Full eight-marker numerical timings with $B=m/2$ and $r+s=2\lfloor\log_2 m\rfloor$. A complex isometry hides a basis in which the input is diagonal and the quadratic and linear measurement factors separate over modes. Only dense ambient matrices are passed to the marker routine. The independent reference convolves four counts, namely the residual two source orders and the numbers of common input and measurement contractions. For $l=r-i=s-j$ the input polynomial is $D^l X/l!$, so another $q$ lowerings give $(l+q)!/l!$ times the reduced polynomial. The measurement lowerings contribute $q!$ after dividing the local choices by the local factorials. For $B\le4$ the occupation-array projector also checks the reference. The reference times exploit this special separability. They are not a general direct enumeration benchmark. The power-slots column counts the largest sparse power array and RSS is the cumulative process high-water mark on Linux. A process address-space limit of 14 GiB protects the larger cases. The first eight sizes took about 236 seconds together. The separate `eight64.csv` run ($m=64$, $r=s=6$) took 713.71 s in the marker method, with 888 peak power slots, a 9,344 MiB process peak and absolute discrepancies below $4.0\times10^{-16}$.

### Five markers and extensive counts

**`compact.py` → `compact.csv`, `compact_big.csv`** uses the same synthetic family and the option `fold=True` in `markers.py`. It projects each key into five coordinates before the power loops. The marker bounds are tailored to the largest retained left and right source orders. The reference remains the four-count factored calculation, with unreachable orders pruned from its arrays. Every source order in that reference increases monotonically. The initial 34 cases compare all truncations through the full bidegree, including the empty truncations, with direct occupation projection. The maximum absolute discrepancy was $1.17\times10^{-16}$ or smaller.

In the scaling runs $r=m/2$, $s=r$ or $r\pm2$, and $d=2\lfloor\log_4 m\rfloor$. The direct column gives the hypothetical count of all source monomials of total degree through $d$ on $2B$ variables, without the input sector. The box columns give the dense lengths per entry. The peak columns count sparse keys at the largest matrix power by slot count. The scaled error divides the largest absolute discrepancy by the largest absolute reference value. The five-marker box is smaller here. Sparse storage may actually retain more intermediate keys because of the merged cutoffs. Through 16 modes the script also runs the eight-marker implementation. The 21 scaling cases through 32 modes and all small cases took about 47 seconds together. The large run uses only equal counts and took about 1,045 seconds. At $m=64$, $r=s=32$ and $d=6$, four bidegrees were retained. The five-marker box at the target maxima used 25,872 slots per matrix entry, compared with 1,183,744 for the eight-marker layout. The sparse algorithm had 322 peak matrix-power keys and used 2,535 MiB peak RSS. It took 818.22 seconds. The maximum absolute error was $1.59\times10^{-22}$ or less on a maximum reference of $2.45\times10^{-8}$. The address-space limit is 12 GiB. All results are numerical.

### Exact complex contractions and rounding

**`complex_exact.py --full` → `complex_exact.csv`** tests dyadic complex measurement and input coefficients on non-coordinate subspaces, for seven cases in four and eight modes. A Walsh sign matrix times complex phases gives the isometry. The reference uses Gaussian rational arithmetic in an explicit basis and computes the harmonic projection by $I-P(DP)^{-1}D$, solving the lower system by elimination. It applies the projector to only one side. This is independent of the marker formulas and the finite sum with coefficients $a_l$. Both routes omit the common outer dimension and sector factors. Stress cases multiply the quadratic by 64 and the linear term by 8. They test the algebra with large coefficients, outside the physical bounds when appropriate.

In exact mode take a common entry denominator $d=4096$, let $R$ be the power bound and $L=\operatorname{lcm}(1,\ldots,R)$. A matrix power of order $l$ has denominator dividing $d^{2l}$ and the corresponding linear term before halving has denominator dividing $d^{2l+1}$. The entire log thus has denominator dividing $D=2L d^{2R+1}$ and the scalar exponential denominator divides $D^R R!$. The code uses Gaussian integers up to these final common factors. Both the five- and eight-marker contractions matched every reference coefficient exactly. In fixed-point mode the five-marker algorithm rounds complex products by components, then divisions and weighted extraction terms, to nearest on the indicated grid. Additions are exact. The table reports the maximum numerator length recorded during the power loops and a separate product statistic before rescaling. It excludes final rational extraction scratch. Errors are maxima of absolute real and imaginary component errors, compared with $2^{-m^2}$ using **exact rational** comparisons. The last digits in the CSV are rounded for display.

| Fractional bits | Cases meeting the target out of 7 | Largest absolute component error |
|---|---:|---:|
| 16 | 3 | $6.79\times10^{-4}$ |
| 32 | 5 | $3.73\times10^{-10}$ |
| 64 | 7 | $2.17\times10^{-20}$ |
| 128 | 7 | $2.50\times10^{-39}$ |
| 256 | 7 | $3.46\times10^{-78}$ |

Allow about 55 seconds total. These are finite test cases. The W11b analytic proof handles general signed products, site data, primitive evaluation and the final accuracy promise.

### Matched vacuum projector

**`matched.py` → `matched.csv`** uses six numerical examples with 6 or 7 modes, three matched columns $F$, complex non-coordinate $E$ of dimension 2 or 3, and one further unused direction. The common click direction $M$ lies in the matched space. The examples have synthetic displacement and packet parameters. They test the conditional algebra with all corrections and bidegrees retained. No asymptotic acceptance or alignment is inferred.

In each inclusion-exclusion term let $C$ equal the diagonal matrix of the chosen local $\gamma$'s, $e=e^{i\xi}$ and $g=\sqrt a$. Use
$$
 D=(I-ae C)^{-1},\quad L=D-DF(F^\dagger DF)^{-1}F^\dagger D,
 \qquad o=ge(C\bar\zeta_2-\bar h_1),\quad c=g(C\zeta_1-h_2).
$$
For $Z\in E$ and $Y\in\bar E$ put $b=Fd$. Multiplying the local factors of `eq:w2one` including displacement weight gives exponent
$$
 \bar\zeta_2^TC\zeta_1+(Y+o)^T D(Z+c)-Y^TZ+
 (Y+o)^TDFd-d^\dagger F^\dagger D(Z+c)-d^\dagger F^\dagger DFd .
$$
Here $Y^TF=0$. The Hermitian part of $D$ is positive. Completing the square in the three complex coordinates $d$ replaces $D$ by $L$ in the first line and multiplies the scalar by $1/\det(F^\dagger DF)$. The code compares the integrand to the individual local kernels and the integral to a direct trace using $\Gamma(I-FF^\dagger)$, at random sources. Then the eight-marker routine takes the integrated Gaussian.

The reference builds the actual outgoing occupation amplitudes by multiplying $(\zeta_{\ell}+\sqrt a(Ez)_{\ell})^{p_\ell}/\sqrt{p_\ell!}$ with the exact support mask at the tested input orders. The prefactor from $h$ is one on $E$. It contracts with the compressed pair powers in an explicit basis of $E$. Both methods omit the same overall count normalization. The last three output totals through 24 and the difference of 12- and 24-point phase sums are diagnostics for truncation and aliasing. The measured discrepancies between the order-24 results were below $1.54\times10^{-16}$ absolute and $6.26\times10^{-13}$ relative. The local and integrated kernel checks had maximum absolute discrepancy below $2.23\times10^{-14}$. Cumulative time 32.56 s. All these checks are numerical.

## Further tests

- **`check_identities.py --full` → `identities.txt`**. All comparisons use integers or exact fractions, about 8.7 s total. There are 280 cases of the flat recurrence, 15 rectangular cases of harmonic decomposition, reconstruction and full color trace, and 10 equal-count cases. The latter compare projection to an independent rational occupation Gram system on small cases and verify weighted spin projection identities for all retained degrees tested.
- **`closed_grid.py` → `closed_grid.csv`**. Symbolic differentiation and simplification verify the curvature numerator, center identity and beta relation. For $k=h=m/2,\nu=2,n=m$, the script computes exact rational spin laws by the transfer-support formula and Legendre integration. Rodrigues' formula gives $(2J+1)(-1)^{b-J}(b!)^2/[(b-J)!(b+J+1)!]$ for the contribution of $u^b$ when $b\ge J$. It checks this against triangular inversion for $m\le64$. It verifies the normalizations, projection moments, D1's finite operator estimate and the sign of the exact mean-square residual. The tests use small diagnostic degrees up to 16 and $J_0=\lfloor m^{2/3}\rfloor$, independent of the sufficient analytical choices in D1–D2. Only display conversion and timings use floats. For $m=1024$ the grid took about 9 s and the degree-16 central supremum was $6.00\times10^{-21}$ while the global sector mean square was 0.147. At 4,096 modes degree 16 the central supremum was $1.70\times10^{-26}$ and the global mean square 0.226. The largest spin fraction used 17,048 bits for its numerator or denominator. The times reset at each size. About 714 s total, including 630 s for the largest mode count.
- **`quadrature.py` → `quadrature.csv`**. Exact rational moment tests of the interpolatory rule through degree 112, then a numerical one-site coefficient test of W11a in one axis. The two signed site terms have the form $C\exp(a e T/(1-a e))/(1-a e)-\exp(a e U)$, $e=\exp(i\xi)$. Expanding them gives the independent coefficient formula in the code. Integrate over 64 short arcs with the radius-eight margin, using 115 decimal digits and binary64. At degree 64 the two absolute errors are about $1.5\times10^{-98}$ and 0.026. High orders show severe cancellation in binary64. About 9 s. The full product-rule proof is analytic.
- **`budget.py` → `budget.json`**. An integer implementation of the choices in WORK, including one mean and circuit input budget, fallback cutoff and a synthetic propagation example. Instantaneous on these inputs. Use `--a 2 --C 100 --xi 1/16` to vary the power and hypothetical margins. The example assumes a single upper majorant $C$ and loss lower bound $1/C$ after all changes of constants. **No numeric choice here certifies those inequalities for any physical point.** The reported mixed exponents use $1/\log 2<2$. The bit example takes artificial operation counts and is independent of the exponent illustration.
- **`audit_labels.py`**. Checks the 47 source verdicts, 23 added mathematical verdicts, new label inventory and all 32 edit groups against the source and result file. Takes less than one second. The separate supplied checker validates format only.

### The finite closed scores and fallback

**`closed_score.py --full` → `closed_score.txt`** uses four dyadic circuits, $m=4,8$, $k=3,4,5,6$, including two odd active counts. It also repeats the calculation on componentwise dyadic perturbations at the stated fallback precision. Products of a Walsh isometry with unit phases give exact Gaussian rational inputs. The chosen three-mode support has positive exact joint probability at the tested number $n=6$ or $8$. Every marked determinant coefficient through order $j$ for $j=0,\ldots,n$ is checked against the direct occupation sum. For the trace-log scalar exponential with coefficients $Z_n$ the code uses $n Z_n=\sum_{l=1}^n\operatorname{tr}(M^l)Z_{n-l}/2$, by differentiation. Sector weights before the common scalar are the multi-factorials times squares of the coefficient magnitudes. The occupation Gram systems use the single-site convolution rule of D. At degree zero and one the scores equal the containment ratio, and at full degree the exact positive-support score is recovered.

For $\tau=1/512$ the program enumerates through the exact exponential-moment cutoff. It sets the known missing mass aside at vacuum. Every unnormalized cumulative mass is $a+b\sqrt{(1+v)^{-k}}$ with rational $a,b$. After multiplying through by the positive total mass, every threshold comparison is the sign of an expression of this form. The code counts exactly how many dyadic uniforms lie in each output interval by binary search, including equality cases. It compares the resulting law with the ideal truncated distribution and then charges the true omitted tail. The last two integer columns give upper bounds on these two terms rounded up to units of $2^{-80}$. The largest sum was below $9.61\times10^{-5}$, inside the $3\tau$ allowance. The largest pair coefficient numerator used 306 bits before restoring denominators. Total time about 11.2 s. This checks the implementation on finite examples, independently of the asymptotic success of the spin tests.

### Finite tilt witness example

**`strip_witness.py` reads `strip_witness.csv`.** This illustrates D3's macroscopic search on the single triple $a=b=1/2,r=1$ through the endpoint $x=1$. A row represents $[j/M,(j+1)/M]$ and two dyadics $w=e^{\sigma/2},t$. The verifier uses exact fractions and checks every endpoint of a partition of $[1/4,1]$. In D3's notation, for $x=i/M$ it checks
$$
 w^{4i}(2t)^{4M} \exp(M I_{1/2}(x)) /
 [Q(t,\sigma)^M\exp(2M I_1(x))] > (1+2^{-26})^{2M}.
$$
This is the exponential of $2M$ times the witness on the left. In particular $\exp(M\operatorname{Ent}(c/M,y/M))=(c+y)^{c+y}/(c^c y^y)$ for integer $c,y$, using $0^0=1$ by continuity. The concavity proof at the end of D3 gives the bound throughout each subinterval. Result in 0.03 s — 22 intervals verified with gap above $2^{-27}$. The maximum denominator of a spin endpoint before reduction was 128. To generate candidate rows, run `./files/python -B submission/code/strip_witness.py --generate`. This takes about 0.17 s and uses numerical bisection for proposals only. This example checks neither other triples nor the small-spin regime. The proof of the sampler uses C5 as stated.

### Informative band examples

**`band_witness.py` → `band_witness.csv`** uses $\alpha=1/4$, $\nu=1$, $m=2^d$ with $d=6,8,\ldots,16$ and $\epsilon=\delta=2^{-d^3}$. All computations use integers and rationals, in about 0.17 s total. The least even $n$ above $k+2\sqrt m\log m+10$ is certified by a positive series for $\log 2$. For the C1 reference, the conditional probability of at most $n-2$ clicks is

$$
1-\frac{\binom m n+(n-1)\binom m{n-1}}{\binom{m+n-1}n}.
$$

The excluded cases have either distinct sites or exactly one doubly occupied site. The script multiplies by the exact count mass $\binom{K+N-1}N 2^{-K-N}$ with $K=k/2,N=n/2$, verifies the event mass exceeds the target, and finds its base-two log floor by comparing integers. The last column is for the full occupation table in that one sector, after checking the exponential-moment fallback would include it. This checks the band support obstruction when the band rule is used. The examples make no assumption about the size switch at any promised power.

### One-command comparison on this workstation

`./files/python -B submission/code/regression.py basic eight spin linear` reruns the captured Python results serially and compares printed fields except timing, process memory and platform comments. Select just `basic` for a shorter check of the smaller runs. The extended command includes both 64-mode examples and the 4,096-mode exact grid, and takes roughly 50 minutes serially. On a different processor, BLAS or package version the comparison can report last-digit differences even when all individual assertions pass. See the individual commands and error thresholds in that case. The two witness scripts, label audit, TeX builds and Lean checks are separate. All 15 selected outputs matched on this workstation on rerunning the four groups. See [regression.log](regression.log) for timings. The groups ran in overlapping processes with one thread each, and each group's own examples ran serially.

## Optional Lean checks

The three Lean 4.35.0 files use the prebuilt local Mathlib environment. Use a fresh directory under `.tmp`.

```bash
source $LEAN_ENV/scripts/env.sh
export LEAN_NUM_THREADS=2
mkdir -p .tmp
cp -a $LEAN_ENV/template .tmp/lean-w2
cp submission/code/{Polar,Slots,Five}.lean .tmp/lean-w2/
(cd .tmp/lean-w2 && lake env lean -j 2 Polar.lean && lake env lean -j 2 Slots.lean && lake env lean -j 2 Five.lean)
```

Allow roughly 10 to 15 seconds per file. `Polar.lean` proves the normalized polar-product real-part inequality in D1. `Slots.lean` proves a weighted binomial inequality, its consequence for the sum over correction subsets and its consequence for the occupation array. The code compares $x^k$ with $x^i$ for $i\le k$ and bounds a complete weighted binomial by an exponential. `Five.lean` proves equality of the merged and full coefficient sums for every finite family of weighted terms satisfying the slot balances from the differential pairing. The only dependencies listed by `#print axioms` for all four final theorems are `propext`, `Classical.choice` and `Quot.sound`. See `Polar.log`, `Slots.log` and `Five.log`. These certificates cover only the indicated finite inequalities.

## LaTeX and paper copy

All compilation here used local cached Tectonic resources. Set `XDG_CACHE_HOME` to an available **local** Tectonic cache parent, keeping it inside the run directory. In this run the cache was copied to `.tmp/Tectonic`. The `-C` flag uses cached files only.

```bash
export XDG_CACHE_HOME="$PWD/.tmp"
mkdir -p .tmp/tex
tectonic -C --keep-logs --outdir .tmp/tex submission/writeup.tex
./files/python -B submission/code/transplant.py --name w2-review
(cd .tmp/w2-review && tectonic -C --keep-logs main.tex)
```

The transplant creates a **new** scratch directory, checks all 258 original labels are present exactly once in the replacement, and prints the new labels. Give each run a fresh `--name`. The script has no network actions. Allow a few seconds per build. Underfull text warnings are harmless. The authoritative source for the paper copy is the local TeX archive, not the archived PDF.

