# Allowing small couplings to extra relevant scalars

**Computer-assisted (certified).** Keep the unitary CFT, normalization, charges and full spinning sectors of [§1](../NOTES.md). Choose a unit-normalized odd scalar primary $\sigma$ and an even one $\epsilon$ with dimensions $s,e$ in the input box below. They need not be the lowest in their sectors. The [second result](#primary-couplings) needs only a sum of squared **primary** couplings if $\sigma$ is a lowest odd scalar. The first calculation permits other scalar primaries **anywhere** at $\Delta\ge 1/2$, subject to a smallness condition on just the additional relevant ones. For example, suppose all extra nonidentity scalar primaries below 3 have $\Delta\ge3/4$ and
$$
 \sum_{\text{extra even}}
   (|\lambda_{\sigma\sigma\mathcal O}|^2+|\lambda_{\epsilon\epsilon\mathcal O}|^2)
 +\sum_{\text{extra odd}}|\lambda_{\sigma\epsilon\mathcal O}|^2
 \le 0.001.
$$
Then the following enclosures hold, with the sign of $\epsilon$ chosen to make $a=\lambda_{\sigma\sigma\epsilon}>0$ and with $b=\lambda_{\epsilon\epsilon\epsilon}$,
$$
\begin{aligned}
 [0.5,0.5625]\times[0.5,3]
 &\longrightarrow (0.5176625,0.5192325)\times(1.406,1.421)
       &&\text{without a direction scan},\\
 &\longrightarrow (0.51793,0.51864)\times(1.409,1.417)
       &&\text{with the scan},\\
 &\qquad 1.437<b/a<1.477.
\end{aligned}
$$
Here $a\ne0$ is a conclusion. The scanned width in $s$ is $0.00071$. No condition is imposed on the couplings of other scalars from $\Delta=3$ upward. For degeneracies use orthonormal bases including the chosen external fields. Each sum omits the vacuum and those two fields, and includes only dimensions strictly below 3. The choice of basis in the orthogonal complement has no effect on the sums.

**Computer-assisted (certified), general version.** Write $w_{\mathcal O}$ for one summand in the preceding sums. Replace the example's two conditions on the extra scalars by
$$
  \sum_{\text{extra}}\omega(\Delta,q) w_{\mathcal O}\le 10^{-3}.
$$
In the even sector $q=0$. In the odd sector use $q=(e-s)^2$. Put $R=3-2\sqrt{2}$, $z=\Delta-1/2$, and define
$$
\begin{aligned}
 H(z)&=\prod_{i=0}^{21}\left(1+\frac{z}{i+1/2}\right)
        \prod_{i=1}^{10}(1+z/i),\\
 \omega(\Delta,q)&=(4R)^\Delta
 \left(\frac56+\frac{2(q-1/4)^2}{3zH(z)}\right) \quad(z>0),\\
 \omega(1/2,q)&=(4R)^{1/2}\frac56 .
\end{aligned}
$$
The exceptional value uses shortening, as explained below. This version needs no lower limit on the extra dimensions beyond unitarity. Equivalently, in any theory violating the enclosure within the input box, the extra relevant scalars necessarily carry total weighted squared coupling **above** $10^{-3}$.

## How to verify

**Computer-assisted (certified).** Run from the parent directory with the main verifier's Python and python-flint dependencies.

~~~sh
python3 stability/enclose.py --workers 6
~~~

Require normal exit and `STABILITY VERIFIED 139 rows 6444 groups, weight at most 1/1000` followed by a timing. This command checks the complete proof of the first weighted enclosure. The calculation uses 22 rows from the short calculation, selected in [reuse.json](reuse.json), and 117 additional integer vectors in [additional.jsonl](additional.jsonl). It recomputes all signs, including the infinite tails, and checks the two covers and the projective intervals. No prior conclusion or saved log is required. The run with six workers is in [stability.log](../logs/stability.log).

## Uniform estimate at a scalar pole

**Proved.** For each row the applied identity $I$ is strictly positive. The two distinguished scalars are checked by (7) of the main proof and the same unrestricted matrix or projective tests as before. Every omitted descendant term in every sector still has the required sign. The sole change to the argument is the possibility of negative **retained** contributions from the extra scalars.

Suppress the factor $(4R)^\Delta$. As in §§3–5, the retained scalar contribution per unit squared coupling is $N(z)/D(z)$, where $D=D_{K-1}$ in the variable $z$. In the even sector this is a matrix acting on the two couplings. For a pure $\sigma$ row it is just the entry acting on $\lambda_{\sigma\sigma\mathcal O}$, the other coupling being irrelevant. Write
$$
 D(z)=z\,d(z),\qquad
 N(z)=z A(z)+(q-1/4)^2 B.
$$
The constant-in-$z$ term can be divided as indicated by the exact check in §4. Thus $B$ is obtained by polynomial division in $q$ before evaluation, also at $q=1/4$. For the even channel simply take $B=16N(0)$. The function $d$ has positive constant term. Since $K-1\ge22$, its product representation in §4 gives $d(z)\ge H(z)d(0)$ on $z\ge0$. The verifier checks the product identity for each order.

With $C=1000$ the new inequalities required are
$$
 A(z)+\tfrac56 C I\,d(z)\,\mathbf1\succ0,\qquad
 B+\tfrac23 C I\,d(0)\,\mathbf1\succ0,\qquad
 0\le z<5/2.
$$
Here $\mathbf1$ is the identity matrix, or $1$ for a scalar test. For the first inequality substitute $z=(5/2)t/(1+t)$ and clear $(1+t)^n$ at degree $n=\deg d+L$. The coefficient multiplying the original $z^j$ row in the $t^i$ row is $\binom{n-j}{i-j}(5/2)^j$ for $j\le i$. Apply the usual half-line and external box tests. In the second inequality only the external variables remain. The shifts never change a doubled off-diagonal entry.

For $z>0$, after restoring the exponential, the two inequalities give the strict lower bound $-CI\omega(\Delta,q)$ on each eigenvalue of the retained block. For $z=0$, §4 shows that a nonzero coupling requires $q=1/4$. The spin-zero level-two state is null, and at fixed $q=1/4$ the short block is obtained by the limit $A(0)/d(0)$. The first inequality therefore proves the lower bound there too. Pure rows omit the odd sector and use the even bound on just one squared coupling.

Now sum (4) with the extras included. Either the additional couplings used by this row all vanish and the identity suffices for a contradiction, or the applied crossing sum is strictly greater than
$$
 I\left(1-C\sum_{\text{extra}}\omega(\Delta,q)w_{\mathcal O}\right)\ge0.
$$
A sum of nonnegative margins with at least one positive term is positive. Convergence for this argument follows from §2 and the weighted hypothesis. Thus all the exclusions with their corresponding directions still hold.

## Simpler sufficient conditions

**Proved.** Write $B_{20}=(\Delta-2q)^2/(6\Delta z)$ for $z>0$ and $B_{20}=0$ for a short scalar. In terms of the actual level-two coefficients of (1), another sufficient condition is
$$
 \sum_{\text{extra}} (1+B_{20}) w_{\mathcal O}\le 10^{-3}.
$$
Indeed $H(z)\ge 2\Delta$ and $(q-1/4)^2\le2(q-\Delta/2)^2+z^2/2$, so
$$
 \frac{\omega}{(4R)^\Delta}
 \le \frac56+\frac{(q-1/4)^2}{3\Delta z}
 \le \frac56+B_{20}+\frac{z}{6\Delta}\le1+B_{20}.
$$
The short case is immediate. This explains the need to pay attention to couplings of states near the free scalar bound.

**Computer-assisted (certified).** The following are separate sufficient bounds involving only primary couplings, using the sum without any weights from the opening example.

| Lower bound on all additional relevant dimensions | Allowed sum of squared primary couplings |
| --- | --- |
| $0.51$ | $1/52000$ |
| $0.55$ | $1/8100$ |
| $0.60$ | $1/3140$ |
| $0.75$ | $1/1000$ |
| $1$ | $1/610$ |
| $1.5$ | $1/480$ |
| $2$ | $1/400$ |
| $2.5$ | $1/330$ |

**Proved with computer-assisted (certified) inputs.** On each mixed rectangle the checker verifies $q\le5/4$, so $(q-1/4)^2\le1$. Pure rows need only $q=0$ since odd couplings are absent. Use the formula for $\omega$ with $(q-1/4)^2$ replaced by $1$ for all coupled extra scalars in that row. This upper bound decreases with $\Delta$. The file `weight.py` checks all the endpoint inequalities with $4R<0.6863$ by taking positive integer powers clearing the rational exponent. It also tests the preceding inequality on 2,550 rational pairs.

**Numerical (search).** The optimizer was given additional samples of the two matrix and two scalar inequalities at the dimension corners, with varying trial values of the multiplier. Some of the original functionals allowed very little extra weight. The search required new rows, increasing the order in some cells, and subdivision of three regions. The discrete constraints and the multiplier used in the search need not equal those used by the verifier. Each trial is checked again as an integer vector. The search code and its inputs are [stability_search.py](../search/stability_search.py) and [stability.jsonl](../search/stability.jsonl).

**Computer-assisted (certified), additional point checks.** The command `python3 stability/audit.py --workers 4` uses the independent physical calculation of §7 at the centers and corners. For every row it also evaluates the new scalar inequality directly, before any polynomial denominator is introduced, at $\Delta=0.500001,0.75,1,2,2.999$. The odd scalar at the shortening point is tested at $(s,e)=(1/2,1)$. This passed for 20 pure and 119 mixed functionals, as recorded in [stability-audit.log](../logs/stability-audit.log).

## Primary couplings

**Computer-assisted (certified).** Keep the same setup and definitions of the summands $w_{\mathcal O}$. On $[0.5,0.54]\times[0.5,3]$, both of the dimension enclosures above and the ratio enclosure follow if $\sigma$ is a lowest odd scalar and the sum of $w_{\mathcal O}$ over all extra relevant scalars is at most $0.001$. This permits even scalars of any dimension above or at the scalar unitarity bound, including below $e$. It permits any degeneracy at either external dimension, counting the other members among the extras.

**Computer-assisted (certified), general version.** In full generality, remove the ordering condition on $\sigma$ and use the adjusted sum $\sum \Omega w_{\mathcal O}\le 0.001$ with
$$
 \Omega =
 \begin{cases}
  \max(1,B_{20}/200)&\text{for extra odd scalars with }1/2<\Delta<\min(s,0.501),\\
  1&\text{otherwise}.
 \end{cases}
$$
For example, the unweighted condition suffices if there is no extra odd scalar in that open interval. In particular, another odd scalar at exactly $1/2$ does not cause any difficulty.

**Proved with computer-assisted (certified) inputs.** Here the tests use $(4R)^\Delta\le (4R)^{1/2}<5/6$, equivalent for the strict inequality to $(12-25/36)^2<128$. Each new row uses all the original sign tests for the identity, light combination, regular spectrum and infinite state tails. For the extra contributions it proves positivity of two additional polynomials per active charge. Continue to use $z=\Delta-1/2$, $N=zA+(q-1/4)^2B$, $D=z d$ from the preceding derivation in this document.

* For every even sector test require $N(0)\succ0$ and $A+1200 I d\,\mathbf 1\succ0$ on $[0,5/2)$. This gives $N/D\succ-1200 I\,\mathbf 1$ for $z>0$. At $z=0$ identical pairs do not couple.
* For mixed tiles with $s_{\min}<0.501$ or $e_{\min}-s_{\max}\le 1/2$, the odd test requires $B>0$ and $A+1200 I d>0$ on the same interval. This implies $N/D>-1200 I$ throughout $z>0$. In a coupled short case we get the same inequality for $A(0)/d(0)$.
* For the other mixed tiles a nonzero odd coupling requires $\Delta>1/2$, by the strict difference lower bound. Write $g=501/1000$ and $q_{\min}=(e_{\min}-s_{\max})^2$. The test for $z\in[0.001,5/2)$ is $N+1200 I D>0$. For $z\in[0,0.001)$ use
$$
 N+1200 I c d>0,\qquad
 c=\frac{\max(0,2q_{\min}-g)^2}{1200 g}.
$$
If $q_{\min}\le g/2$ then $c=0$. Otherwise $2q-\Delta\ge 2q_{\min}-g>0$ and $\Delta\le g$, so in either case
$$
 c\le\frac{(2q-\Delta)^2}{1200\Delta}=\frac{zB_{20}}{200}
 \qquad(0<z<0.001).
$$
Dividing by $D$ in this last test gives the lower bound $-1200 I B_{20}/200$. Throughout this interval $\Delta<\min(s,0.501)$ since the whole tile has $s\ge g$. Hence $N/D>-1200 I\Omega$ in both intervals. The regular sector covers dimension 3 and above in all cases.

After multiplication by $(4R)^\Delta$, each additional scalar with nonzero relevant coupling costs strictly less than $1000 I\Omega w_{\mathcal O}$. Summation and contradiction work as above. This proves the modified statement. The special case follows from the empty correction interval for coupled extra odd scalars when $\sigma$ is a lowest odd scalar.

**Computer-assisted (certified), verification.** Run from the parent directory.

~~~sh
python3 stability/primaries.py --workers 8
python3 stability/audit.py --primary --workers 4
~~~

The first command checks the entire proof and must exit normally with `PRIMARY WEIGHT VERIFIED 132 rows 6822 groups` and the stated bound. [The log](../logs/primaries.log) gives all rows. There are 14 reused rows in [primary-reuse.json](primary-reuse.json) and 118 further integer vectors in [primary.jsonl](primary.jsonl). Their numerical reconstruction is in [the search directory](../search/README.md). The check uses 447 cells for the frame without direction scanning, 571 for the scanned frame and 7 for the two exterior projective rays on the surviving rectangle. For an interval $[l,h)$ substitute $z=l+(h-l)t/(1+t)$. At degree $n$, translation by $l$ uses $\binom ji l^{j-i}$ in row $i$, column $j$ for $i\le j$. The second matrix has $\binom{n-j}{i-j}(h-l)^j$ for $j\le i$. Each matrix is zero elsewhere. The 150 rational monomial tests use all three required intervals, and 1,000 samples test the inequality for $c$.

**Computer-assisted (certified), finite comparisons.** The second command checks each external center and its four corners by the independent physical calculation. At the centers the six extra dimensions are $0.500001,0.501,0.75,1,2,2.999$. The short odd scalar is also checked at $(s,e)=(1/2,1)$. [The log](../logs/primary-audit.log) gives a list of 48 exact failures of a possible simplification. On each listed tile at its external center and $\Delta=0.500001$, the odd contribution retained through level $K-1$, stripped of $(4R)^\Delta$ and with $1200 I$ added, has a strictly negative rational upper endpoint. With the correction above, the test passes. This concerns the sign of the retained sum and does not give a counterexample to an island.

## Independent verification

**Computer-assisted (certified).** An independent implementation of both enclosures uses only fixed-point integer intervals and rational operations. It builds the block recurrence in ordinary angular powers. It uses no Arb operations and reads the same integer data independently. Run `python3 alternate/stability.py --workers 8` from the parent directory. See [the derivation](../alternate/README.md#4-small-couplings-to-additional-scalars) and [the output](../logs/alternate-stability.log).

The 139 and 132 records include 14 reused rows common to both lists, each checked under the respective inequalities. The global partitions have 35 by 47 and 36 by 40 cells. The run checked 6,444 and 6,822 groups of inequalities in 1,231.339 seconds. For the independent rational consequences of the first result use `python3 stability/weight.py`. The optional command `python3 stability/compare.py --integer` compares the saved outputs by row name, group counts and other cross-checks. It does not check signs.

## Two refinements

**Computer-assisted (certified), first refinement.** In the first result it suffices to require the unweighted sum to be at most $0.001$ if additional relevant even scalars have dimension at least $0.50125$ and additional relevant odd scalars have dimension at least $0.51$. This is an alternative sufficient condition. Verify with `python3 stability/enclose.py --workers 6` and then `python3 stability/floors.py --workers 4`.

**Proved with computer-assisted (certified) inputs.** For every one of the 139 rows the latter command tests $N+1205 I D\mathbf1\succ0$ on $[1/800,5/2)$ for $z$ in the even channel, and on $[1/100,5/2)$ for $z$ in each active odd channel. The denominator is strictly positive. The linear change on a finite interval is the one described above. It suffices to bound the multiplier by $1205\sqrt{4R}<1000$, equivalent to $(12-(1000/1205)^2)^2<128$. Thus the physical contribution of each additional coupled scalar costs less than $1000 Iw$. The identity, light, regular and state-tail signs from the first calculation apply unchanged. See [the 258 checks](../logs/floors.log). One may also use the smaller of this unweighted cost and the earlier $1000 I\omega w$ wherever both bounds apply.

**Computer-assisted (certified), second refinement.** The result on primary couplings alone extends to the full input $[0.5,0.5625]\times[0.5,3]$ for $\sigma$ a lowest odd scalar. This requires only the sum of extra squared couplings, with no lower limit on the dimensions of the extra even scalars beyond unitarity. The first calculation is unnecessary for this result. Run the following two commands.

~~~sh
python3 stability/primaries.py --workers 8
python3 extension/strip.py --workers 8
~~~

**Proved with computer-assisted (certified) inputs.** The second command rules out $[0.54,0.5625]\times[0.5,3]$ in its entirety. It reads the six pure rows numbered 5, 6, 13, 14, 19 and 34 in `certificates/wide.jsonl` and 39 new mixed rows in [strip.jsonl](../extension/strip.jsonl). No row restricts an OPE direction or magnitude. The mixed tests use the same proof as for primary couplings above, with $g=0.54$ in place of $0.501$, and $1/4$ in place of $1/200$. All the new rectangles have $s\ge0.54$. In 35 of the 39 mixed tests $e_{\min}-s_{\max}>1/2$, so a nonzero short odd coupling is impossible. For $0<z<0.04$ test $N+1200 I c d(z)>0$ with
$$
 c=\frac{\max(0,2q_{\min}-g)^2}{24g}
 \le\frac{(2q-\Delta)^2}{24\Delta}=z B_{20}/4 .
$$
For $0.04\le z<5/2$ use $N+1200 I D>0$. The remaining four mixed tests use the separate regular and residue tests. In particular this works even without an ordering hypothesis, under the sum condition with extra weights $\max(1,B_{20}/4)$ for odd scalars strictly between $1/2$ and $\min(s,0.54)$. In the smaller box this sufficient condition implies the earlier one, which remains sharper there. When $\sigma$ is a lowest odd scalar there are no correction terms.

**Computer-assisted (certified), output.** The [strip run](../logs/strip.log) gives 83 closed cells and 2,250 groups on 45 rows. An independent finite check in physical units takes the external centers and corners, and six extra scalar dimensions per center. Run `python3 extension/audit_strip.py --workers 4`. All 45 rows passed. The [output](../logs/strip-points.log) also shows 26 shifted odd tests at $\Delta=0.500001$ whose upper endpoints are negative if the correction is removed. All 39 new vectors were reconstructed, see [the search](../search/README.md) and [its output](../logs/strip-replay.log).

**Computer-assisted (certified), isolation.** Use `python3 export_checker.py --extended clean16` for just the 32 proof inputs for this entire section. This includes the separate integer implementations. `python3 export_checker.py --stability original16` instead exports the 27 files before the two refinements. Use a new output directory in each case. See [the main verifier guide](../README.md) for dependencies.

**Computer-assisted (certified), independent refinements.** The separate proof uses the substitutions of [the integer supplement](../alternate/README.md#4-small-couplings-to-additional-scalars). After `python3 alternate/stability.py --workers 8`, run

~~~sh
python3 extension/integer_floors.py --workers 6
python3 extension/integer.py --workers 8
~~~

The first builds only the unshifted scalar tables, adds the term $1205 I D$ to each diagonal coefficient, then uses the homogeneous map with the two lower endpoints. It verifies the multiplier using $1205(2\sqrt{2}-2)<1000$. The second starts again from the rows, constructs a global grid of 95 cells, and includes the additional low and high scalar interval tests. Here the constant multiplying $I d$ in the low test is $50\max(0,2q_{\min}-g)^2/g$. The [first run](../logs/floors-integer.log) took 40.215 seconds and the [second](../logs/strip-integer.log) took 250.976 seconds. Require `INTEGER FLOOR BOUNDS VERIFIED` and `INTEGER STRIP VERIFIED`, respectively.
