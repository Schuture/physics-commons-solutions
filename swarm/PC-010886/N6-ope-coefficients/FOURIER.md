# Four files for a complete N6 bound

**Computer-assisted (certified).** In a unitary 3D CFT take the normalization and hypotheses of the first branch of [NOTES.md](NOTES.md), with $.5005\le x=\Delta_\sigma\le1.1$. Thus in particular this contains the original N1 starting window. No initial estimate of the even scalar dimension or OPE coefficients is needed. This proof gives
$$
 .5095\le x\le .526,\quad 1.26\le y=\Delta_\epsilon\le1.48,\qquad
 .963<t=\lambda_{\sigma\sigma\epsilon}<1.197,\quad
 .395<u=\lambda_{\epsilon\epsilon\epsilon}<2.82 .
$$
The occurrence of $\epsilon$ follows and we orient it by $t>0$. The lower bound on $t$ beats $\sqrt{43/50}$ since $.963^2>.86$, and $1.197<6/5$. Both numerical estimates in the question fit well inside. The full verifier gives much tighter intervals.

**Computer-assisted (certified).** Copy these four files, retaining the subdirectory for the last one. They total 62,514 bytes. There are no dependencies outside the Python standard library.

* [fourier.py](fourier.py)
* [level2.py](level2.py)
* [level2.json](level2.json)
* [certificates/outer.json](certificates/outer.json)

~~~sh
python3 -B -S fourier.py
~~~

**Computer-assisted (certified).** I ran exactly this proof in a clean directory with those four files on one logical CPU. It took 37.43 seconds including interpreter startup. See [the output](fourier.log) and [time and file sizes](fourier_timing.log). No results of [verify.py](verify.py) or of an earlier submission are assumed. The 61 single-correlator integer vectors are shared with the main proof. Their rectangle geometry comes from [Physics Commons #6652, Theorem 1](https://github.com/bochencs/pc10886-3d-ising-bootstrap-wider-window-n2/blob/05927cfa4ac309f3e62061de8c3c47c4a863c18a/PROOF.md). For the present proof the block computation, state jets and checks of those vectors are independent of the main implementation.

**Proved, assumptions.** We use the unitary three-dimensional radial CFT axioms, a unique identity, reflection positivity, OPE convergence, the $\mathbb Z_2$ parity, exactly one relevant odd scalar $\sigma$, at most one relevant even scalar, a stress tensor at dimension three in the Ward direction, and every other even spin-two primary of dimension at least $11/2$. No other spinning gaps or central charge bounds are needed. Relevance means nonidentity and dimension below three. Scalar two-point coefficients are one. For the definition of the radial frame and the justification of crossing and signs see [NOTES.md](NOTES.md), “Crossing and the radial frame”. Here the mixed part needs only that section and the elementary derivation in [LEVEL2.md](LEVEL2.md).

## Localization in the single correlator

**Proved.** For four identical scalars use $A=\rho(z)$, $B=\rho(\bar z)$, $z=4A/(1+A)^2$, and write the contribution of one exchanged primary with the common angular normalization as
$$
 G=4^D(AB)^{(D-\ell)/2}\sum_{i,j\ge0} v_{ij} A^i B^j .
$$
Only even $\ell$ occur. At level $n=i+j-\ell$ only $n$ even is needed. In fact the two identical-pair sources have even state spins. The Casimir equation at level one has no forcing term and its only possible zero divisor on physical spins would have odd spin. At all subsequent odd levels the forcing remains zero by the even increments in the equation below and the divisors are nonzero. In this expansion $v_{ij}=v_{ji}$. On the leading diagonal $i+j=\ell$ the coefficient is $4^{-\ell}\binom{2i}{i}\binom{2j}{j}$ by the Fourier expansion of $P_\ell$.

**Proved.** Use [Hogervorst, Osborn and Rychkov, (2.3)–(2.7)](https://arxiv.org/pdf/1305.1321v3) on $G$ directly. With
$$
 p=(D-\ell)/2+i,\qquad q=(D-\ell)/2+j,\qquad
 g=p(p-1)+q(q-1)-\frac{D(D-3)+\ell(\ell+1)}2,
$$
the equation, multiplied by $(A-B)(1-AB)$ and with the overall power stripped, is that the sum over $i,j$ of $v_{ij}A^i B^j$ times the following multiplier vanishes.
$$
 (A-B)(1-AB)\left(g-\frac{2p A^2}{1-A^2}
                          -\frac{2q B^2}{1-B^2}\right)
 + p B(1-A^2)-q A(1-B^2). \tag{1}
$$
For example $z\partial_z=A(1+A)\partial_A/(1-A)$, so the one-variable part on a power $A^p$ gives $p(p-1)-2p A^2/(1-A^2)$. In the mixed derivative part one uses
$z-\bar z=4(A-B)(1-AB)/[(1+A)^2(1+B)^2]$.

**Proved.** For fixed $m=\ell+n$ the angular polynomial has spins $h$ from $\max(0,\ell-n)$ through $m$ in steps of two. Write $B_{n,h}$ for the coefficient multiplying $r^n P_h$ in the normalized radial series. For each $h$, its contribution to $v_{m-j,j}$ is
$$
 B_{n,h}\,4^{-h}\binom{2t}{t}\binom{2(h-t)}{h-t},
 \quad t=j-(m-h)/2,\qquad 0\le t\le h .
$$
This follows from the Legendre generating function. In (1) the pivot at $A^{i+1}B^j$ on the half $i\ge j$ is $g-q$, affine in $D$. Its double is the difference
$$
 n(2D+n-3)+(i-j)(i-j+1)-\ell(\ell+1).
$$
The same-degree term in this equation at $(i+1,j-1)$ is already known when we increase $j$. Thus `solution` can solve by integer arithmetic at large positive $D$. It explicitly checks the residual on the whole diagonal, including its mirror image. It next subtracts Fourier polynomials of successively smaller Legendre spins and requires zero remainder when it reaches the spin support limit.

### Why interpolation proves the whole dimension range

**Proved.** For each initial $\ell=0,2,\ldots,18$ set $K=20$ and form the trial polynomial
$$
 Q_\ell(D)=\prod_{n=2,4,\ldots,20}
 (2D+2(\ell+n-1))(2D+n-3)
 \prod_{\substack{n=2,4,\ldots,20\\n\le\ell}}(2D+2(n-\ell-2)).
$$
The second product is separate from the first. This is only a choice of polynomial to try. No theorem about the actual denominators is needed. The script sets $d=\deg Q_\ell$ and multiplies the leading data by
$$ 4^{\ell+2K}\big((2(\ell+K)+2)!\big)^2\,Q_\ell(D). $$
The constant part is convenient for making the divisions exact. Each remainder is checked. Interpolate the resulting scaled angular coefficients on $D=200,\ldots,200+d$ at degree $d$, and **also** check the interpolating polynomial at $201+d$ by independently solving there. Integer interpolation represents the polynomial with one more factor $d!$, after which a positive common gcd is removed.

**Proved.** Reconstruct $v_{ij}$ linearly from these scaled polynomials. The leading data then equal the prescribed polynomial multiple identically by degree. Every coefficient of the cleared equation through total degree $\ell+K+1$ is a polynomial of degree at most $d+1$, because $p,q,g$ in (1) are affine in $D$. It vanishes at $d+2$ distinct integers. This proves the residual identically zero. Spin support is built into the reconstruction.

For physical $D$, divide out the common positive multiplier. The allowed spin components of the radial solution are unique since at each positive even level the diagonal Casimir divisors in the Legendre basis are $n(2D+n-3)+h(h+1)-\ell(\ell+1)$. This follows from the leading radial operator in [Hogervorst and Rychkov (3.6)–(3.12)](https://arxiv.org/pdf/1303.1111v2). The scalar case is positive for $D>1/2$. For $\ell>0$ and $D\ge\ell+1$, the minimum for $n\le\ell$ is $2n(D-\ell+n-2)>0$. When $n>\ell$, even $h=0$ has a positive divisor. This argument avoids reliance on the nonvanishing of Fourier pivots at physical $D$ outside the allowed spin support. The only denominator endpoint to handle separately is $D=1/2$ for a scalar. A null Laplacian precludes nonzero coupling to two identical scalars as shown in [NOTES.md](NOTES.md), “Primary ranges and stronger certificates”.

### Taylor coefficients and signs

**Proved.** The coordinates are $a=2z-1$, $b=2\bar z-1$, $r_*=3-2\sqrt2$. For a state of energy $E$ and spin $J$ the angular expansion uses frequencies $m=J-2j$ with the positive binomial weights above. The two legs have $t'=E+m,E-m$, respectively. For
$$
 f(a)=(1-a)^h\left(\rho((1+a)/2)/r_*\right)^{t'/2}
$$
the equation in `leg` is
$$
 (1-a^2)f'(a)=[-h(1+a)+(t'/\sqrt2)\sqrt{1-a}]f(a),\qquad f(0)=1.
$$
Use $8^i[a^i]\sqrt{1-a}=-2^i\binom{2i}i/(2i-1)$. The coefficient at $i$ is kept in units of $1/(8^i i!)$ until conversion to $1/(8^L L!)$. Here $L=13$. Sum over frequencies, then interpolate the coefficients of odd total order $\le L$ in $E,J,h$ over $\{0,\ldots,L\}^3$. The polynomial degree in the three variables together is at most $L$ by the Legendre moment argument in [NOTES.md](NOTES.md), “Exact individual block inputs”. For instance the moment of even order $s$ is an $s$th derivative of $P_J(\cosh w)$ at zero, of degree at most $s$ in $J$. Odd moments vanish. The resulting integer Taylor tables have common positive scale $4^L 8^{2L}(L!)^5$.

**Computer-assisted (certified).** Each of the 61 columns in `outer.json` is applied to the single crossing difference, divided by two. It uses $h=x$ and odd total orders. For the high-energy test `high` takes exact Bernstein controls in $x$, then lower bounds on the coefficients of $E^aJ^b$ from outward rounding of $\sqrt2$ at 420 bits. The monomials are nonnegative. In addition to checking strict positivity on the identity it checks the following regions.

* For $J=0,2,\ldots,18$ take $E=20+6s/(1-s)$, $0\le s<1$, and clear $(1-s)^{13}$.
* For all $J\ge20$ take $E=20+1/2+R$, $J=20+vR$, $R\ge0$, $v\in[0,1]$. Test each coefficient of $R^k$ with degree-$k$ controls in $v$.

**Computer-assisted (certified).** For the finite primary sums `moments` uses
$$ \sum_{n,h} B_{n,h}\,r_*^n (D+n)^a h^b $$
with the common multiplier already described. After contraction and the external control transform, `cleared` takes lower bounds on coefficients of $D^i$, again valid because $D\ge0$. Use Bernstein controls in $D$ from $3$ to $20$ at spin zero, from $11/2$ to $20$ at spin two, and from $\ell+1$ to $20$ at larger even spins below 20. Additionally check the distinguished scalar over its whole tile interval and spin two at 3. The code uses `level2.control` for the transformations and `curve` for the convex-hull tests, with exact midpoint subdivision. The control scaling is a positive factorial times a power of a common denominator. A successful subdivision covers the whole closed interval.

**Proved.** Any state left outside these finite sums has $E\ge20$ and $E\ge J+1/2$. This holds for all ungrouped families and for every level above 20 in a grouped family. Thus strict positivity on the identity and nonnegativity elsewhere contradict crossing on each excluded tile. The stress-tensor test here allows arbitrary nonnegative strength. The `cover` function checks containment of every closed cell of the common $18$ by $23$ grid in one tile or the retained rectangle. It checks coverage of the top edge at $y=3$ by exclusions alone, which also rules out no appearing relevant even scalar. There is no initial lower bound on $t^2$.

## Mixed step and checks

**Computer-assisted (certified).** At this point the input to [LEVEL2.md](LEVEL2.md) has been proved and the gap $11/2$ implies the gap 5 required there. `level2.verify` proves both intervals using exactly the four witnesses and derivation in that file. Alternatively, add [all_odd.py](all_odd.py) and [all_odd.json](all_odd.json) and run `python3 -B -S fourier.py --all-odd`. This gives $.963<t<1.197$ and $.05<u<3.85$ even with arbitrary extra odd scalar primaries, with no isolated unequal-pair block terms. See [ALL_ODD.md](ALL_ODD.md) and [the output](fourier_all.log).

**Computer-assisted (certified) checks.** [test_fourier.py](test_fourier.py) compares 153,664 state entries, 25,740 cleared radial polynomial coefficients and 301,840 finite Taylor components with the main construction. It includes all ten initial spins, all powers and both radical components. It also checks rejection of six modified steps. **Numerical.** The same script checks 244 state evaluations using a direct square-root series. See [test_fourier.log](test_fourier.log). The actual four-file proof uses none of the comparison code.

## Additional polynomial checks at the highest orders

**Computer-assisted (certified) checks.** The following are independent substitutions into the differential equation. They check the block inputs for the main proof and are optional. They do not use the functional data. Run without Python optimization flags.

~~~sh
python3 -B -S test_long_equal.py
python3 -B -S test_long_mixed.py --workers 3
~~~

**Computer-assisted (certified).** For every even spin 0 through 48, [test_long_equal.py](test_long_equal.py) takes $K=52$. It compares the full equal-pair numerator polynomials from `radial.levels` to `solution` above, including the normalization and allowed spins. The factors are checked with the same formulas for $Q_\ell$ with 20 replaced by 52. It uses $d+2$ points starting at $D=2000$, making the same polynomial identity argument as before. All 1,005,550 value checks passed, verifying 990,600 numerator coefficients. See [test_long_equal.log](test_long_equal.log).

**Proved, method.** For unequal pairs [test_long_mixed.py](test_long_mixed.py) uses a different test. Use $z_0=(y-x)^2$ as the second polynomial variable. In the alternating order, as derived under the Fourier point checks in [NOTES.md](NOTES.md), (1) has the extra term inside the large parentheses
$$ -z_0\sum_{k\ge1} k(-1)^k(A^k+B^k). $$
Indeed the two external parameters have zero sum and product $-z_0/4$, giving a term $z_0 A/(1+A)^2$ from the first variable and likewise from the second. This is a direct check on the signs and external dependence of the reflected-order recurrence.

Write $T_{n,h}$ for the cleared reflected-order polynomials in `radial.levels` with the common factor $C\prod(2D+c)$, whose degree in $D$ is $d$. Let $J=\ell+K$, $N=J+1$, $m=i+j=\ell+n$. Construct the alternating-order Fourier polynomials $v_{ij}$ times the common positive integer scale $4^J$ and the same clearing factor. Specifically sum over $h$ the products of $(-1)^m4^{J-h}T_{n,h}$ with the two binomial coefficients in the angular expansion above. Here $(-1)^m=(-1)^h$ on the spin support. The test checks the leading term and the support before testing the equation.

Put $v_{ij}=0$ for absent indices. Define
$$
 E_{ij}=\sum_{k\ge2,\ k\text{ even}} (2p-2k)v_{i-k,j},\qquad
 S_{ij}=\sum_{k\ge1} k(-1)^k v_{i-k,j}.
$$
The updates are $E_{ij}=E_{i-2,j}+(2p-4)v_{i-2,j}$ and $S_{ij}=-v_{i-1,j}-2S_{i-1,j}-S_{i-2,j}$. The second follows by multiplying the generating function by $(1+A)^2$. Form
$$
 U_{ij}=4g v_{ij}-4(E_{ij}+E_{ji})-4z_0(S_{ij}+S_{ji}).
$$
Here $4g=(4n+2)D+p_0(p_0-2)+q_0(q_0-2)-2\ell(\ell+1)$, with $p_0=2i-\ell$ and $q_0=2j-\ell$. Put $M_m[i]=U_{ij}-4qv_{ij}$ and $P_m[i]=U_{ij}+4pv_{ij}$. By symmetry the coefficient of $A^a B^{m+1-a}$ in four times the equation is
$$
 M_m[a-1]-M_m[m-a]+P_{m-2}[m-1-a]-P_{m-2}[a-2].
$$
The program requires it to vanish for every $0\le a\le m+1$, from $n=0$ through $K$.

**Proved, integer substitution.** Each test here is a polynomial identity even though it uses a single large integer. Let $H$ be one plus the largest absolute coefficient of any $T_{n,h}$. Then each coefficient of $v$ has magnitude at most $V=N4^J H$, by at most $N$ summands and the binomial theorem. For the actual ranges the sums of absolute coefficients of $2p,2q$ are at most $3N$ and that of $4g$ is at most $40N^2$. These follow by $0\le i,j,\ell,n\le J$ and $|p_0|,|q_0|\le 2J$. Hence the coefficients of $E$ have magnitude at most $3N^2 V$, those of $S$ at most $N^2 V$ and those of $U$ at most $72N^2 V$. The residual coefficients are bounded by
$$
 4\cdot72N^2 V + 8\cdot3N V <512 N^3 4^J H.
$$
Use a power $B_0=2^b$ larger than this bound with $b$ divisible by eight. The script packs signed coefficients by adding a midpoint per byte group, then exactly subtracting the total bias. The substitutions $D=B_0$, $z_0=B_0^{d+2}$ separate the monomials since every term in the residual has $D$ degree at most $d+1$. If the resulting integer vanishes, its lowest coefficient is divisible by $B_0$ and therefore zero. Divide by $B_0$ and iterate. This proves equality coefficient by coefficient, including for negative coefficients.

**Computer-assisted (certified).** I ran all 49 spins $0\le\ell\le48$, with $K=\min(52,55-\ell+\mathbf{1}_{\ell\in\{32,33\}})$. The 44,841,663 input numerator coefficients gave 59,950 zero residual polynomials. Three altered small examples failed as expected. See [test_long_mixed.log](test_long_mixed.log). These checks concern the finite block inputs. The continuum and tail signs are proved separately in the verifier.

## Replacing the spin-two gap by 5

**Computer-assisted (certified).** Run `python3 -B -S five.py` with [five.json](five.json), [fourier.py](fourier.py), [level2.py](level2.py), [level2.json](level2.json), [all_odd.py](all_odd.py) and [all_odd.json](all_odd.json). The hypotheses for this version are the ones at the top, with $.5005\le x\le1$ and a next even spin-two dimension of at least 5. It also checks an implication allowing additional relevant odd scalars. No previous rectangle or statement about $t,u$ is used. See [five.log](five.log).

**Computer-assisted (certified).** In [five.py](five.py) the initial localization is proved with 66 new order-13 integer vectors. The checker performs all the tests in `signs` and checks the spin-two polynomial on the additional closed interval $[5,11/2]$ with the same positive denominator and Bernstein tests. The common grid has $21\times23$ cells, and there is a separate top-edge cover. Thus it proves occurrence of $\epsilon$ and the same dimension rectangle. This step in isolation uses only the identical $\sigma$ product. It works with no stress input, allowing any spin-two multiplicity at 3, as long as that product has no spin two strictly between 3 and 5.

**Computer-assisted (certified).** For the mixed steps use the stress primary in the Ward direction and require the gap 5 in both identical-pair products. With arbitrary extra odd scalars the proof from [ALL_ODD.md](ALL_ODD.md) gives $.963<t<1.197$, $.05<u<3.85$. When $\sigma$ is the only relevant odd scalar, the [LEVEL2.md](LEVEL2.md) proof gives $.963<t<1.197$, $.395<u<2.82$.

**Heuristic.** I tried reevaluating the initial 61 witnesses with a lowered cut. Several failed the new signs. A new search and subdivisions gave the 66 successful rows. The corresponding search with the same derivative order was inconclusive on part of the strip $1<x\le1.1$. See the [additional search record](search/two_levels/README.md).

**Computer-assisted (certified) checks.** [test_five.py](test_five.py) reruns the 66 exclusions with the other sign implementation, explicitly checking the cover at $x\ge.58$ too. **Numerical.** It also checks 264 state evaluations. See [the output](test_five.log).

### Extension through 1.1 with the weaker gap

**Computer-assisted (certified).** The 12 further witnesses [five_high.json](five_high.json) exclude every $1\le x\le 1.1$, $1/2\le y\le3$, with no assumptions on spin two except no dimension in $(3,5)$ in $\sigma\times\sigma$. As before at most one dimension of a relevant nonidentity scalar can appear in that product. The top edge covers absence. Run either of the following in a fresh Python process.

~~~sh
python3 -B -S five_high.py
python3 -B -S five_high.py --fourier
~~~

**Computer-assisted (certified).** The first version uses the main sign code with the extra spin-two check on $[5,11/2]$. It took 9.67 seconds, see [five_high.log](five_high.log). The second uses only the Fourier approach and took 100.24 seconds, see [five_high_fourier.log](five_high_fourier.log). It imports [five.py](five.py) for the additional spin-two check and the previously named [fourier.py](fourier.py) and [level2.py](level2.py). The changes in the Fourier proof above are $L=21$, $K=30$, $D=2000,\ldots,2001+d$ for the interpolation proof, fixed spins through 28, and all high-energy substitutions with 20 replaced by 30. The trial $Q_\ell$ uses products through level 30. The same argument applies at every one of these orders. The retained low rectangle is disjoint from the high strip, so the grid of $2\times 6$ cells is completely excluded.

**Proved from the certified calculations.** Taken together, `five.py` and `five_high.py` give the same conclusions for $[.5005,1.1]$ with gap 5 as `five.py` does up to 1. Furthermore their two single-correlator exclusions for $x\ge.58$ give a way to extend the sharp OPE bounds of the no-stress branch of [NOTES.md](NOTES.md) to $x\le1.1$ assuming just the open gap $(3,5)$ in $\sigma\times\sigma$. This last implication uses the original scalar relevance hypotheses of N1 and the main no-stress proof below $.58$.
