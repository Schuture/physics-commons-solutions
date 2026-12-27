# A second calculation of the shorter enclosure

**computer-assisted (certified), scope.** Run `python3 alternate/recheck.py --workers 8` from `submission/`. The input consists of the six certificate files named in `recheck.py`. The bounds checked here are
$$
\begin{aligned}
 [0.5,0.57]\times[0.5,3]&\longrightarrow
 (0.51784,0.51881)\times(1.406,1.421) &&\text{without scanning},\\
 &\longrightarrow(0.518,0.51845)\times(1.4105,1.4152)
 &&\text{with scanning},\\
 &\qquad 1.437 < b/a < 1.477 .
\end{aligned}
$$
The arrows describe implications for a CFT satisfying the hypotheses of §1 in [the proof](../NOTES.md). All three requested rungs follow already from this subset. The main checker handles the strongest bounds.

**computer-assisted (certified), optional refinement.** The command `python3 alternate/recheck.py --workers 8 --refined` also uses `mid.jsonl`, `close.jsonl` and this directory's `magnitudes.jsonl`. Its targets in the same starting window are
$$
\begin{aligned}
 (s,e)&\in(0.51811,0.518208)\times(1.41223,1.41316),\\
 1.445&<b/a<1.469,\\
 1.05085&<a<1.053,\qquad 1.52<b<1.545 .
\end{aligned}
$$
The sign convention is $a>0$. The parameter $L$ is at most 23.

**proved (relation to the main check).** This directory uses the same crossing convention, state-tail inequality and mathematical argument of §§1–6. It has its own implementation of the block construction, derivative tables, interval operations, polynomial transformations, sign tests and geometry. It imports neither the other proof code nor the numerical search. Both implementations use Python and FLINT. This path uses only integer and rational operations on the proof data, with fixed-point enclosures and no Arb functions. It uses a clock to report elapsed time. Require normal exit and a final `ALTERNATE VERIFIED` line.

## 1. Block and derivative calculation

**proved.** In `equations.py` the angular basis at level $n$ is $\eta^j$, $0\le j\le n+\ell$ with the parity of $n+\ell$. For the primary use Rodrigues' formula,
$$
 [\eta^{\ell-2h}] P_\ell(\eta)=
 2^{-\ell}(-1)^h {\ell\choose h}{2\ell-2h\choose\ell}.
$$
The angular operator $\mathcal J=(\eta^2-1)\partial_\eta^2+2\eta\partial_\eta$ sends $\eta^j$ to $j(j+1)\eta^j-j(j-1)\eta^{j-2}$. Clear (6) with $U_0 V W_0^2$ and form four polynomials in $r$ with polynomial coefficients in $\eta$. Their multipliers are $D_0-\mathcal C$, $r\partial_r$, $\partial_\eta$ and $q$. Move all terms of strictly positive radial order to the right and call the result at level $n$ the source $S_n$. Solve from large $j$ to small,
$$
 [n(2\Delta+n-3)+j(j+1)-\ell(\ell+1)]\,Y_{nj}
 = [\eta^j] S_n +(j+2)(j+1)Y_{n,j+2}.
$$
Here $Y_{nj}$ are the coefficients in ordinary powers of $\eta$. This solves the long-multiplet equation in the rational function field before taking endpoint limits. In `raw_levels` each term is multiplied by the $D_n$ of §4 and both the step in the common denominator and the division by the linear diagonal factor are checked by remainder. All levels are finally rescaled to $D_N$. A vanishing divisor at an isolated parameter value in this choice of coordinates has no effect on the rational identity. The shortening argument in §4 is in the physical spin basis. The additional cancellation tests at $x=0$ are identities in the ordinary power basis.

**proved.** For the $J^b$ moments use $[\mathcal J^b \eta^j]_{\eta=1}$. Inserting this in the triangular solution gives the same moment as diagonalizing $\mathcal J$ and using $P_i(1)=1$. The alternating sum has the sign $(-1)^{\ell+n}$ included at this step. Every power of $R$ is kept as $a+b\sqrt 2$, by iterating $(a,b)\mapsto(3a-4b,3b-2a)$. For the derivatives solve the differential equation for $(1-X)^p\exp(v g(X)/\sqrt 2)$ described in §7, and combine the two factors at $v=(E\pm m)/\sqrt 2$. For the moment of order $2k$, interpolate the degree-at-most-$k$ polynomial in $J$ from its Fourier values at $j=0,\ldots,k$. The bound on degree is in §3. Each coefficient contains a factor $\sqrt 2$ precisely when the energy power is odd, with rational coefficients. These steps are exact over $\mathbb Q(\sqrt2)$ up to the conversion in `dyadic.quad`.

## 2. Integer enclosure rules

**proved.** Set $B=2^{448}$ and $D=2^{1024}$. Let $l=\lfloor D\sqrt 2\rfloor$ by integer square root, checking $l^2<2D^2<(l+1)^2$. To enclose $B(a+b\sqrt 2)$ use the integer $\lfloor B(a+bl/D)\rfloor$ with radius 2, checking $B|b|\le D$. Ordinary rationals can be rounded down with radius 1. The `Approx` representation $(M\pm r)/B$ uses a uniform componentwise integer radius. In a product of matrices with centers $M,N$, radii $r,s$ and contracted dimension $d$, round $MN/B$ down componentwise. The new radius
$$
 1+\left\lceil d(\max |M|\,s+r(\max |N|+s))/B\right\rceil
$$
suffices by the triangle inequality. Signs of centers are arbitrary. Here maxima are entrywise. The operation `repack` changes shape in row-major order.

**proved.** In `Jet`, an integer polynomial $p$ and a nonnegative integer $r$ stand for $(p+[-r,r])/B$ on $[-1,1]^2$. The error may depend on the point. For a product $(p,r)(q,s)$ bound the nonpolynomial part, before division, by $(\|q\|_1+s)r+\|p\|_1s$, where the norm is the sum of absolute coefficients. Add the absolute value of every product discarded above the total degree, set here to one more than the certificate's `t`. Round each retained coefficient of $pq/B$ down, charging one unit per coefficient and rounding the accumulated radius divided by $B$ up. Division by a positive integer uses the same rounding rule. Additions and multiplication by integers are exact on centers. In the matrix times polynomial operation (`Approx.apply`), the unscaled error for output $i$ is bounded by
$$
 \sum_j |M_{ij}|r_j + r_M\sum_j(\|p_j\|_1+r_j).
$$
This too is divided by $B$, rounding up and adding one per retained coefficient. These rules allow any number of Horner steps and matrix products.

**proved.** For the light prefactor use
$$
 k=\log(1/(4R))=2\operatorname{atanh}\big((16\sqrt2-15)/41\big).
$$
The argument $u$ lies between zero and $1/5$. The code encloses $Bu$ using $l$, evaluates $2\sum_{i=0}^{109} u^{2i+1}/(2i+1)$ with positive integer interval operations, and adds one unit to the upper end. Indeed $B\,2(1/5)^{221}/(1-1/25)<1$. It checks that $|(e-s) k|\le1$ on the tile (and $|e k|\le1$ for the individual coefficient bounds), then uses Horner's rule for the degree-106 exponential series. The absolute remainder is at most $3/107!<1/B$. All bounds are checked with integers. In particular the transcendental factor is enclosed at every point of each rectangle.

## 3. Positivity and geometry

**proved.** `row.py` combines the tables as in (3) and (7). For the residue use $P_0=P_1=0$ and $P_i=q P_{i-1}+(i-1)4^{-(i-2)}$ for $i\ge2$. These are the polynomial parts of $q^i/(q-1/4)^2$ by long division. Applying this linear operation to a divisible polynomial gives exactly the quotient. The state tail uses homogeneous Bernstein controls with positive binomial factors retained. Label the powers of the complements by $i,j$. The coefficient of each monomial is
$$
 K^{a+2b}{a+2b\choose i}{\lfloor L/2\rfloor-b\choose j},
$$
by expanding $u^{L-a-2b}v^b$ to bidegree $(L,\lfloor L/2\rfloor)$ with the two sums of complementary coordinates equal to 1.

**proved (optional magnitude test).** Write $c=m/n>0$ in lowest terms. For Eq. (8) check the specified strict sign of $I$ and use the light matrix $Z$ of Eq. (7) with the replacement
$$
  Z\ \mapsto\ m^2 Z + n^2 I\,D_N(s)D_N(e)\exp(k e) e_i e_i^t .
$$
This is $m^2$ times the normalized shift in Eq. (8). In particular the sign requested of $I$ has no effect on the sign *used* in this shift. The interval contains no shortening point. The four additional rows each cover the entire scanned box and slope interval of the shorter proof. They are excluded from both frame calculations, so no dimensional bound rests on a magnitude assumption. `magnitude_cover` requires exactly one of each of the four indicated signs and coordinates, at the indicated threshold.

**proved.** `control.py` converts an external monomial $X^i$ to controls on $X=2u-1$ by homogenizing $(u-v)^i(u+v)^{t-i}$, where $u+v=1$, then dividing each coefficient by the corresponding binomial. Clear the common denominator using the least common multiple of the binomials at degree $t$. In two variables use its square and scale the error by the same factor. Each control has an absolute error from the last column. With a stored doubled off-diagonal use the two lower diagonal endpoints and the upper bound on absolute off-diagonal to test strict definiteness. Subdivide by integer versions of de Casteljau's algorithm, rescaling each child by $2^t$. For the exchanged-dimension half-line use the substitutions in §5 multiplied by $2^n$ for homogeneous degree $n$. These linear transformations have nonnegative entries, so every error column is multiplied by the same matrix as the centers. The maps for a dimension shift of $5/2$ and for a finite interval in the single-correlator light check also have nonnegative entries.

**proved.** `recheck.py` builds a global grid of every rectangle endpoint and both output boxes. Each closed cell outside the interior of the output is covered as part of at least one full-exclusion cell, including the edges of the output. The only permitted wedge forms in this subset are closed finite intervals of slopes and closed half-lines including the vertical. On each cell the code joins overlapping slope intervals, starting at the left ray. To exclude the outside of an open ratio interval, repeat the ray check on the reflected coordinates for the upper bound. Both rays include the vertical. Missing wedges mean an unrestricted quadratic form. All intervals, coordinates and comparisons are rational. The check for the unscanned result uses only unrestricted rows.

**computer-assisted (certified), diagnostics.** Run `python3 alternate/sanity.py` for exact tests on the angular operator, the short scalar, three algebraic specializations of the exponential, 56 signed magnitude shifts, 375 rational product evaluations, tensor Bernstein conversion and homogeneous substitutions. Negative controls involve determinants, polynomial signs, a missing exterior ray layer, a missing edge row, missing magnitude and refinement data, and a gap of $10^{-15}$ in the slope line. This test is optional.

**Computer-assisted (certified), isolated replay.** From the parent directory run the following commands with a new directory name.

~~~sh
python3 export_checker.py --integer integer
(cd integer && python3 alternate/recheck.py --workers 6)
python3 export_checker.py --integer --compare integer
~~~

Only five modules in this directory and six files of integer functionals are copied. In [the isolated run](../logs/integer-clean.log) all 168 rows passed, with 6,729 groups of sign checks on a global grid of 43 by 49 cells. The timing was 699.345 seconds. No saved calculation is read by the proof.

## 4. Small couplings to additional scalars

**Proved (method).** [The two results in §16](../stability/README.md) have their own driver, `stability.py` in this directory. It uses this independent arithmetic and block construction through $L=23$. It forms the usual state tails, regular spectrum, identity, light combination and projective constraints. It then reads the scalar numerators before any translation to $\Delta=3$. In the notation of §16, $A$ consists of the coefficients of $N$ starting at degree one. For $B$ use $16N(0)$ for the even terms, and `pole_forms` above for the odd terms. The scalar matrix convention doubles the off-diagonal entry, which never receives an identity shift.

**Proved.** To check the first result, `Extra` adds $2500 I d(z)/3$ to the diagonals of $A$ and $2000 I d(0)/3$ to those of $B$. For the second it adds $1200 I d(z)$ to $A$ and uses an unshifted $B$ when testing the two parts separately. In the variant with two intervals the upper test adds $1200 I D(z)$ to the odd numerator. The lower one adds
$$
 I d(z)\,\max(0,2q_{\min}-g)^2/g
$$
to that same numerator, precisely $1200 I c d(z)$ in §16. The two tests are joined at $g=0.501$. The denominator product at $N=K-1$ in §4 has $N\ge22$, and cancelling the factor $z$ and dividing by the new constant term gives the lower bound $H$ in the first result by omitting factors at least one. The separate rational comparisons in the table of sufficient conditions can be run with `python3 stability/weight.py` from the parent directory.

**Proved.** For dimension endpoints $a/10^9,b/10^9$ and polynomial degree $n$, put $l=a-5\cdot10^8$, $h=b-5\cdot10^8$. Column $i$ of `row.between` is the coefficient vector of
$$
 10^{9(n-i)}(l+ht)^i(1+t)^{n-i}.
$$
It is nonnegative and transforms the interval remainders as well as the centers. This implements the substitution on the entire half-open interval including its left endpoint. The global grid and slope checks are repeated separately for the two results, with different input boxes.
