# Independent checks for W4

Run at the root containing `files/` and `submission/`. Commands below write new outputs in `.tmp/replay/`, leaving the submitted outputs unchanged. All paths are local. No repair script, remote service, private input file outside this tree or user-installed package is needed. I used `./files/python` with Python 3.12.16, NumPy 2.4.6, SciPy 1.17.1, SymPy 1.14.0 and mpmath 1.3.0. Use normal Python with assertions enabled. Timings are approximate elapsed times on the assigned node.

Of these scripts **only the C5 integer coefficient check enters the asymptotic proof**. Its complete algorithm is also in B.3 of `writeup.tex`. The finite calculations illustrate and test identities, constants and rates. Extrapolation from them is unnecessary.

## Short replay

```bash
mkdir -p .tmp/replay
export TMPDIR="$PWD/.tmp" PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
P=./files/python
D=submission/code
O=.tmp/replay
$P "$D/c5_grid.py" "$O/c5.csv" > "$O/c5_grid.txt"
$P "$D/symbolic.py" "$O/c5.csv" > "$O/symbolic.txt"
$P "$D/finite_spin.py" > "$O/finite_spin.txt"
$P "$D/plane_tail.py" > "$O/plane_tail.txt"
$P "$D/fock_markers.py" > "$O/fock_markers.txt"
$P "$D/sampler_check.py" > "$O/sampler_check.txt"
$P "$D/click_experiment.py" --quick > "$O/pilot.csv"
$P "$D/sector_limits.py" > "$O/pilot_limits.txt"
$P "$D/high_order.py" "$O/pilot_limits.txt" > "$O/pilot_high.txt"
$P "$D/joint_bound.py" > "$O/pilot_joint.txt"
for f in c5.csv c5_grid.txt symbolic.txt finite_spin.txt plane_tail.txt sampler_check.txt; do
  cmp "$D/$f" "$O/$f" || exit 1
done
```

Approximate short runtimes in the order above are 0.4, 2.4, 20, 13, 6, 5.7, 7, 6, 0.8 and 26 seconds. Numerical last digits can depend on the math libraries. `--quick` uses only two circuits per setting. Sector defaults go to 1024 and joint defaults to 128.

## Full tables

Use the same shell variables and thread limits. The main click and whole-law runs use four Python workers each. The extra density-two click run uses two workers. Each of the sector runs uses one process. The whole list may be run sequentially.

```bash
$P "$D/click_experiment.py" > "$O/click.csv"
$P "$D/click_experiment.py" --dense > "$O/dense.csv"
$P "$D/sector_limits.py" 16 64 256 512 1024 4096 8192 > "$O/sector_main.txt"
$P "$D/sector_limits.py" half84 half336 half1344 half5376 two60 two240 two960 two1920 > "$O/sector_extra.txt"
$P "$D/sector_limits.py" 14400 > "$O/sector_large.txt"
$P "$D/high_order.py" "$O/sector_main.txt" "$O/sector_extra.txt" "$O/sector_large.txt" > "$O/high_order.txt"
$P "$D/joint_bound.py" 4 8 12 14 16 32 64 128 256 512 > "$O/joint_bound.txt"
$P "$D/tables.py" "$O" > "$O/tables.txt"
```

Timings for the full tasks in order were about 7 min 5 s, 7 min 37 s, 23 min 27 s, 3 min 23 s, 115 min 9 s, 1 s, 47 min 27 s and under 1 s. Progress appears on stderr. The `high_order.py` comparison of constants can also be run by supplying the three saved sector tables in `submission/code`.

## What the checks measure
`tables.py` reduces these saved data to the displayed TV and scaled-error statistics in `tables.txt`. Run with no argument for the submitted outputs.

### Integer proof and algebra

* `c5_grid.py` uses only the Python standard library. It differentiates the positive-site sum as a rational function of the two boost eigenvalues, evaluates both cleared sides at positive nodes, and interpolates by tensor Newton differences on $1,\ldots,51$ in each coordinate. The degree bound 50 in B.3 suffices. In `c5.csv` the column `B_degree` refers to the variable called $d$ in the second verifier. Zero coefficients are omitted. There are 637 positive entries of total degree at most 47, with minimum 4, maximum 63180258621935104 and sum 2265159627984863232. The low-order terms are separately asserted.
* `symbolic.py` derives the two numerator factorizations by exact differentiation and cancellation, builds the polynomials over $\mathbb Z$ with SymPy, then compares **every** coefficient to the first verifier. It also checks the C3 radial adjoint at the evaluation point, the B.3/C.4 curvature identities and the C8 transfer difference and degree-two slope. No saved output serves as an input to the grid calculation.

### Finite unitary and spin algebra

* `finite_spin.py` uses the unnormalized two-color monomial basis with its factorial inner product. It constructs $FE$ by moving one color to the other and back, then the Lagrange projectors at $J(J+1)$ within fixed combined occupations. It checks all spin weights of the input and the identity for 15 pairs $(n,h)$, with $n=2,4,6,8$ and $1\le h\le6,4,3,2$ respectively. Where $2\le h\le n$, it independently projects the positive mask onto the diagonal lift basis at every degree. The spin traces, cross terms, polynomial projection, exact transfer expansion and first two moments are tested.
* The same program directly integrates two output rows of a Haar unitary, for 32 triples of counts and dimensions. It compares 4,142 within-block entries of the compressed twirl, the conditional subtraction and all degree variances. In the rows $u,v$, let $c$ be a combined multiindex and $|b|=|d|=t$. Column phases force equality of the unbarred and barred combined indices. The integral of $u^{c-b}v^b\overline{u^{c-d}v^d}$ is
  \[
   \sum_{e\le b,d}\frac{(-1)^{t-|e|}(t-|e|)!
    \prod_i\binom{b_i}{e_i}\binom{d_i}{e_i} e_i!(c_i-e_i)!}
    {(m-1)_t(m)_{|c|-|e|}}.
  \]
  Conditional on $u$, the uniform unit vector in the orthogonal complement has moment given by the permanent of the repeated projector $I-uu^*$ divided by $(m-1)_t$. This follows by complex Gaussian pairing and dividing by the radial gamma moment. Choose $e_i$ delta pairs per index. Pair the remaining rank-one factors in $(t-|e|)!$ ways and integrate the remaining powers of $u$ by the same sphere moment. This test is independent of Schur averaging.
* `plane_tail.py` uses the monomial projectors for six rational Takagi lists including repeated and zero values. It compares the squared norms to containment, verifies the geometric coefficient comparisons, and checks the finite C9 tilt and length-one split at five boosts. This is a check of the finite algebra only.
* `fock_markers.py` raises an explicit pair polynomial on a rational four-mode unitary, for $k=1,\dots,4$ and $n=0,2,\ldots,16$. It checks the unmarked and single-site second-marker coefficients against the determinant by 2,304 exact equalities. It compares the numerical evaluator in `click_experiment.py` with the same direct calculation (largest absolute discrepancy $3.331\cdot10^{-15}$), and checks the $-8/7$ degree-two example and $229/210$ C10 lower bound.

* `sampler_check.py` uses four-mode exact tables with two rational circuits, three choices of $(k,\nu)$, and three estimators (clipped determinant, clipped degree two and the identically zero table). C10 is tested by summing success laws at every stopping time through 32 trials, with the true tail retained as a separate atom. For S3 use the finite joint law that transfers the tail to vacuum as a test distribution. The program multiplies the two conditional kernel matrices, tests stationarity, reversibility, error propagation through two updates on a subprobability and the posterior total bound, including zero fibers. This is a finite probability calculation with no use of the optical premise of S1.

### Numerical whole-mask experiment

`click.csv` contains means, empirical standard errors (sample standard deviation divided by the square root of the number of circuits), minima and maxima across independent complex Gaussian QR Haar draws with diagonal phase correction. The seed is 4973201 with the batch and parameter keys in the script. Compare $k=m,\nu=1$ (strict) with $k=m/2,\nu=2$ (equality), both at mean total $m$. The $m=2,4,6,8,10,12,14$ settings use respectively 4096, 4096, 3072, 2048, 1024, 640 and 384 draws **per** profile. The separate `dense.csv` run pairs $k=m,\nu=2$ with the same circuits as the full-filling $\nu=1$ profile at each size.

For each $U$ the reference mass of $(S,2N)$ is $b_N\binom{2N-1}{h-1}/D_{2N}(m)$ for $1\le h=|S|\le 2N$. Treat vacuum separately. Put $q=\nu/(1+\nu)$, $D=D_S$, $A=qDD^*$ and $g(z)=\det(I-zA)^{-1/2}$. All-count containment equals $(1-q)^{k/2}g(1)$. Boolean Möbius inversion over all masks gives the exact formula for the mask law. A separate coefficient recurrence $2t g_t=\sum_{i=1}^t\mathrm{tr}(A^i)g_{t-i}$ with $g_0=1$, then inversion at each total through $m^2$, gives the joint law on the retained range. The true remaining total mass is computed by the regularized incomplete beta function, and added in full to joint $\ell^1$ errors. The approximate laws put zero there. `diagnostic` combines mass errors, negative leakage and consistency with all-count inversion. All such formulas are evaluated in floating point.

The determinant score times reference uses the positive-composition multiplicity times $(1-q)^{k/2}g_N/D_{2N}(h)$ with $g_N=[z^N]g(z)$ including $q^N$ here. For `deg2`, use D.1, equation `eq:w4degree2`. The coefficient of $W_2=\sum_i\binom{x_i}2$ times the unnormalized weights comes from
\[
 g(z)\sum_i \big(N_i(z)^2+\tfrac12 qz F_i(z)\overline{F_i}(z)\big),\qquad
 N_i=[zA(I-zA)^{-1}]_{ii},\quad F_i=[(I-zA)^{-1}D]_{ii}.
\]
The bar conjugates coefficients. This follows by Takagi diagonalization at real small $z>0$ and pairing the two creations with two annihilations. Two pairings give the squared ordinary contraction and the remaining one gives the squared anomalous contraction. Equality of power series follows. The code convolves the two real parts or the two imaginary parts by FFT with zero padding, truncates, then multiplies by $g$ by direct convolution. `fock_markers.py` tests both implementations.

The diagnostic forces a single degree at every size and skips the adaptive finite test. It clips the score to $[0,m]$ and uses $R=\lfloor 2m\log(2^{19})\rfloor-1$ for an illustrative timeout. The probability of exhausting the cap is integrated exactly as $(1-Z/m)^R$ in the mathematical formula and added to vacuum. No proposal or photon Monte Carlo is used. `det` and `deg2` name the two trials. `Z` sums the clipped masses. `raw_L1` and `clipped_L1` precede normalization, `neg_mass` and `cap_change` measure the changes needed for permissible scores, `joint_TV` and `mask_TV` follow normalization and timeout, and `central_L1` sums over all masks at $n=m$, divided by its true count probability. `joint_ref_TV` assigns the reference tail to a disjoint rejection symbol. Small-size errors need not decrease with $m$.

### Larger sector limits

`sector_limits.py` builds the three finite distributions by integers or fractions. In particular, for $l>0$ transfers and exactly $q$ nonzero transfer sites the contribution before normalizing the mask is
\[
 \binom hq\binom{l-1}{q-1}\binom{n+q-1}{h+l-1}^{\!2}.
\]
Choose the sites and a positive vector of transfer orders. Each positive-order site contributes $z^i/(1-z)^{i+1}$ to one copy and each unused site $z/(1-z)$. This gives the squared binomial. Expand in ordinary powers and use the shifted Legendre integral. The least common multiple through $2n+1$ clears all denominators, because $\operatorname{ord}_p((d+J+1)!/(d!J!))$ has summands at most one for each $p^a\le2n+1$. Projection uses rational orthogonal elimination in $J(J+1)$. Final sums and integral diagnostics use 55 decimal digits, then print 12 significant digits.

* Default sectors have $n=m,h=m/2$ and $k=m$ or $m/2$ with offsets $0,\pm\lfloor\sqrt m/2\rfloor$ in the latter case. `half` and `two` select densities $1/2,2$ and the exact corresponding $h$. See the `INT` and `CRIT` rows for $k$.
* `SPIN` compares $p_M$ with its small-$x$ leading prefactor times the **full** saddle exponential, the ellipse expression and $p_h$. The first column of ratios is $3m e^{m I_M}p_M/(2J+1)$ at unit density. The ellipse comparison is undefined at $J=0$ (printed `nan`). The macro row also tests extrapolation of the formula. Only use the ranges asserted in B.2.
* `INT` compares second moments, $m$ times the squared residual at degree zero, and the corresponding $m^2,m^3$ scalings at degrees two and four. `high_order.py` derives the low transfers symbolically for the Supplement, checks the odd term, and evaluates leading constants separately with SymPy. `CRIT` compares each scaled value with the integrals evaluated at the finite $\ell_m=\sqrt m\,\theta$. These are comparisons with limiting functions. `pi0_ratio` tests the exceptional bounded-spin prefactor by dividing the spin-zero weight by the extrapolated even half-normal mass, with limit $\pi/4$.
 
### Certified finite upper bounds for the whole-law experiment

`joint_bound.py` treats even $m$ at $k=m,\nu=1$. All integers between the vertical separators in `joint_bound.txt` are divided by $2^{160}$. The three final scaled diagnostics are floating point. The limiting constants for the exact analytic expressions in the same column order are 1.2408065, 6.7329554 and 7.0216305, derived in the Supplement. The fixed 80-bit grid provides finite enclosures only. The finite bounds use C1, C7, P0, C8's exact transfer difference and the clipping inequality of D.3. They use no asymptotic estimates.

1. Set $S=2^{80}$. Floor each retained reference $(n,h)$ mass to multiples of $1/S$, retaining the largest first. Vacuum has zero error. Subtract its downward grid mass as well, leaving any fractional remainder in the bound. The `omitted` column accounts for the remainder of the probability law, including the cutoff, any skipped cells, and flooring. An omitted unit costs at most two for the raw determinant error and one for its clip loss by the unit means. The optional degree-two estimator is set to zero on omitted cells, at cost one per unit. On the discarded fractional part of a retained cell its selected bound is itself at most one.
2. At each spin approximate $p_I/p_m$ downwards by throwing away less than $1/S$. Upper bound $\mathbb E L^2$ by the resulting mask average plus $1/S$, and lower bound $\mathbb E T^2$ by the flat average. For $h>1$ let $Q=Y^2-aY+b$ be flat-monic orthogonal. By P0 the multiplier giving $\mathbb E L_2^2$ against the flat average is $1+\lambda Q$, with $\lambda=4n^2(h-1)/(h(h+1)\mathbb E_h Q^2)$. In a negative term add the corresponding unweighted flat moment divided by $S$ to the floored moment before multiplying. This gives a lower bound. Use $L=T=L_2$ at $h=1$.
3. Subtract, take an upward square root using `isqrt` and one added grid unit for positive inputs, and bound clip excess by the appropriate second moment divided by $4m$. For degree two, taking the positive part only contracts error against $L$. One may use $\mathbb E L^2$ for the second moment bound by orthogonal projection. At either optimization (raw or with cap) choose zero if its bound is better. These are two choices of a sector rule. The vacuum gives both rules positive mass. The raw determinant and clip columns are **added**. Each degree-two column stands on its own. For a bound on Haar-mean TV after rejection double the chosen unnormalized error bound and add the C10 timeout term.

### Typesetting

`embed.py` prepares `.tmp/w4-embedded` for testing, retaining the shared S1 block and figure PDFs. It checks preservation of all 59 original A–D labels and lists new ones. For a local Tectonic bundle already cached at `$HOME/.cache/Tectonic`, a cache-only replay takes seconds.

```bash
$P "$D/embed.py" --front
mkdir -p .tmp/cache .tmp/build .tmp/embedded_build
test -d .tmp/cache/Tectonic || cp -R "$HOME/.cache/Tectonic" .tmp/cache/
export HOME="$PWD/.tmp" XDG_CACHE_HOME="$PWD/.tmp/cache" TECTONIC_CACHE_DIR="$PWD/.tmp/cache/Tectonic"
tectonic -C --keep-logs -k -o .tmp/build submission/writeup.tex
tectonic -C --keep-logs -k -o .tmp/embedded_build .tmp/w4-embedded/main.tex
```

Use the standalone file for the full W4 statement, hypotheses and Supplement. The integration test inserts A–D. With `--front` it also applies the suggested main, guide and status edits in `paper_changes.md` to the test copy. Omit this flag to keep the original front matter.

## Deterministic 14-mode certificate

```bash
./files/python submission/code/exact_masks.py > .tmp/replay/exact_masks.txt
```

This additional calculation (three workers, 35 s) gives certified finite TV intervals for **one fixed, non-Haar circuit** in all three parameter settings in `exact_masks.txt`. Its purpose is to check the numerical determinant experiment at the largest size. It certifies the diagnostic with cap $m$, cutoff $m^2$ and timeout to vacuum. It does not test the adaptive selection of plans or the mean over Haar. The interval endpoints use integer arithmetic and fractions only. The final comparison lines use floating point. The optional argument `6` runs a smaller smoke test.

Use $m=14$, $H(x)=I-2xx^\top/(x^\top x)$, $v=(1,\ldots,m)^\top$, $w_j=(-1)^j$ for $j=0,\ldots,m-1$. Take $U=H(v)H(w)\operatorname{diag}(i^j)$. The real part before column phases is stored as an integer matrix divided by $T=(v^\top v)(w^\top w)$. The pair matrix is $B/L$ for an integer real symmetric matrix $B$ and $L=T^2$. With $B_S$ its restriction, set
\[
 P(z)=\det(I-4zB_S^\top B_S)=\sum_j c_jz^j,\qquad d=4L^2/q,\qquad V=(1+\nu)^{-k/2}.
\]
Both means used give integral $d$. Newton's identities compute the coefficients by $j c_j=-\sum_{s=1}^j c_{j-s}\operatorname{tr}[(4B_S^\top B_S)^s]$ by equating the logarithmic derivative. The coefficient $u_t=[z^t]P(z)^{-1/2}$ satisfies
\[
 2t u_t=-\sum_{j=1}^{\min(t,|S|)}(2t-j)c_j u_{t-j}
\]
by differentiation. It is integral, since $1-P$ has all coefficients divisible by four and $(1-x)^{-1/2}=\sum 4^{-j}\binom{2j}j x^j$. All divisions are checked. Containment at total $2t$ is $V u_t/d^t$. Invert on masks before rounding, verifying nonnegativity and the known full coefficient at every count. The determinant trial mass uses $V u_t/d^t$ times the ratio of positive to weak composition counts on $S$, clipped at $m$ times the reference mass. The all-count containment probability squared is $V^2/P(1/d)$, so the floor on a dyadic grid can be taken exactly by integer square root. The trial count $R$ is fixed by enclosing $\log 2$ with the series and tail bound from D.5.

Here are the error allowances in `decimal_ball`, with $s=2^{128}$ grid units per one. The true retained joint table and unnormalized clipped table are approximated downwards by replacing $V$ by $\lfloor sV\rfloor/s$, then rounding each entry down. Each table loses at most $b/s$ in $\ell^1$, $b=(1+m^2/2)2^m+m(1+\lfloor1/V\rfloor)$. The first term pays one unit per cell, the second uses total mass at most $m$ and homogeneity in $V$. Write $A$ for the sum of rounded clipped masses in grid units. The TV change of the conditional success distribution is at most $b/A$ by the normalization inequality of D.2. Compute timeout from $A/s$ and round down on this same grid. The additional error is at most $1/s+Rb/(ms)$ by the derivative of $(1-Z/m)^R$. Write $q_{\rm err}$ for the sum of these bounds.

* For the joint comparison use one minus overlap with the retained true law. The target tail never contributes to overlap. The change in overlap is bounded by $q_{\rm err}+b/s$, by TV for the two output probabilities and the $\ell^1$ bound for the target subprobability.
* For the mask comparison, Möbius inversion of the all-count rounded containment table introduces at most $2^{|S|}/s$ per mask, giving $3^m/s$ in $\ell^1$. Take half the resulting $\ell^1$ difference, with allowance $q_{\rm err}+3^m/(2s)$.

The program encloses both results by endpoints rounded outward to 18 decimal places. The `click_experiment.py` evaluator is called at the same unitary only after the two enclosures have been calculated.
