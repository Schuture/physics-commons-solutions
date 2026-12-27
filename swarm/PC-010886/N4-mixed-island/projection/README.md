# Correlations of dimensions and OPE coefficients

**Computer-assisted (certified), full result.** Under the hypotheses of [the main proof](../NOTES.md) the projected outer region has **12 sides**. Its area is below **26.2541%** of the final dimension rectangle. The joint calculation uses 9 additional integer functionals. The [exact data](polygon.json) give rational inequalities, vertices and witnesses. The references to $r$ below use $r=\lambda_{\epsilon\epsilon\epsilon}/\lambda_{\sigma\sigma\epsilon}$. Two consequences for linear forms are
$$
\begin{aligned}
 -3.25072239682&\le e-9s\le -3.2507113481,\\
 0.33857219077&\le s-0.156e+0.028r\le 0.33857264216.
\end{aligned}
$$
The corresponding interval for $a=\lambda_{\sigma\sigma\epsilon}$ is
$$
 1.05184295094\le a\le 1.05186280189.
$$

Run the following from `submission/`, using a new path for the log. The first command verifies the main rectangle and OPE bounds before checking the joint implications. The second checks that regenerating the projection and all the witness data gives exactly the supplied file.

```sh
python3 verify.py --workers 8 --extras > run.log
python3 projection/export.py run.log --out projection/polygon.json --compare
python3 projection/audit_polygon.py projection/polygon.json
python3 projection/corollaries.py --log run.log
python3 projection/weights.py
python3 projection/challenge.py
```

The first command is also included in `verify_all.py`, with extra comparisons and the weight calculations turned on. The corresponding outputs are `logs/full.log`, `logs/export.log` and `logs/polygon.log`. The [interactive illustration](../coverage.html) can also show sections at fixed $r$ and at fixed dimensions.

**Computer-assisted (certified), consequences.** Eleven short rational combinations give $1.05184295<a<1.05186281$, $1.53239<b<1.53247783$ and four narrower intervals for combinations of $s,e,a,b$ and $r$. The normalized four-dimensional volume of the joint polytope in the initial $s,e,r,u$ coordinates is below $1.1074\%$. Converting to physical $(s,e,a,b)$ gives less than $1.523\%$ of the product of the refined intervals. See §9 for the definition and proof. These tests are integrated in the main checker. The fourth command repeats the calculation from the recorded inequalities with only the Python standard library.

**Computer-assisted (certified), auxiliary tests.** The fifth command regenerates the positive integer multipliers in the proof of the consequences. For a target slope it takes an optimizing vertex, solves for nonnegative weights on active constraints and rounds the weights to multiples of $10^{-7}$. The main proof checks the residual directly, so no optimality assumption enters. The sixth command tests all vertices, compares the normalization at 625 points, and weakens each joint inequality to a tautology in turn, requiring detection. The outputs are in `logs/corollaries.log`, `logs/weights.log` and `logs/challenge.log`.

**Computer-assisted (certified), shorter example.** This supplement uses the same hypotheses as the [main proof](../NOTES.md). Run `python3 quick.py` from the parent directory, followed by `python3 projection/enclose.py --quick --workers 2`. The first gives the short enclosure of §9, with width $0.00071$ in $s$. The second uses seven more integer functionals, also of order 15. It gives a **hexagon of area at most 35.61% of the short rectangle**. In particular
$$
 -3.25316456048\le e-9s\le -3.24903440383.
$$
The exact polygon is specified by the algorithm below and the seven rows in `quick.jsonl`. This is a demonstration on the order-15 problem. The full main proof already gives a smaller rectangle.

## Half-spaces

**Proved.** Put $r=b/a$ and $u=1/a^2$. Use the previously certified closed ranges of $s,e,r,u$, where the range of $u$ is $[A_+^{-2},A_-^{-2}]$ for $a$ in $[A_-,A_+]$. Denote by $X$ the coordinates on this box mapped affinely to $[-1,1]^4$. All directions and magnitudes entering this step are conclusions of earlier covers.

For each new functional, verify every regular multiplet and both state-tail inequalities, including both signs in the odd sector, on the entire dimension rectangle. The procedure is the same as §§3–5 of the main proof. Write $x,y,z$ for the entries of (7) in the main proof with the middle one doubled, and $I_*$ for the identity multiplied by $D_N(s)D_N(e)/(4R)^e$. Divide the crossing equation by $a^2$ and multiply by this same positive factor. Dropping the nonnegative high-energy contributions of the light operators and all other multiplets gives
$$
 F=x+yr+zr^2+I_*u \le 0.
$$
The separate sign tests on the identity and light matrix are omitted. This inference uses every regular and state-tail sign.

**Computer-assisted (certified).** For any positive rational scale $h$ and integer vector $g$, find $c$ such that $c+g\cdot X < hF$. The checker chooses $h,g$ by rounding a scaled central gradient. This choice need only satisfy $h>0$. Use Bernstein controls of degrees $(t,t,2,1)$ on the box. For $r\in[l,H]$ use pairs
$$
 (r_1,r_2)=(l,l),(l,H),(H,H).
$$
For each pair and each endpoint $w$ of $u$, the corresponding controls in the last two directions are
$$
 x+\frac{r_1+r_2}{2}y+r_1r_2 z+wI_* .
$$
This follows by expansion of a quadratic at the endpoints and an affine function in the last variable. Convert the first two directions as in §5. For a degree $n$ direction the controls of an affine function equal its values at $2i/n-1$. Subtract the controls of $g\cdot X$ from those of $hF$. The integer $c$ in `halfspaces.py` is one below the floor of the smallest lower endpoint of the resulting balls. By the Bernstein convex combination this gives the required inequality everywhere, hence $c+g\cdot X<0$. As in §5, any errors in the constant coefficients may be chosen pointwise.

## Projection

**Proved.** Intersect the weak half-space closures with the cube. Use also the bounds $0<p\le b\le q$ proved earlier. Since $b^2u=r^2$, and $m=(l+H)/2$,
$$
 p^2u\le (l+H)r-lH,\qquad 2mr-m^2\le q^2u .
$$
The first follows from $(r-l)(r-H)\le0$, the second from $(r-m)^2\ge0$.

The intersection is a bounded polytope. Its vertices occur among intersections of four independent active planes. Indeed, at smaller rank one can perturb slightly in both directions in the common kernel and still satisfy all other inequalities. Every point lies in the convex hull of the vertices. One can see this by following such a perturbation to both endpoints of the maximal segment. The rank increases at each endpoint because a newly active normal is non-orthogonal to that direction. Continue to rank four. Linear projection thus takes the polytope to the convex hull of the projected vertices.

**Computer-assisted (certified).** The code in `hull.py` solves all these systems exactly, checks the active equations and all inequalities, and takes a planar convex hull in physical $(s,e)$ coordinates. It checks every edge against every projected point and uses the signed triangle area formula. Bounds on linear forms are evaluated at all vertices with outward decimal rounding. The reference values are tested for strict inclusion, which is separate from validity of the cuts. The commands `python3 projection/testhull.py` and `python3 projection/testplane.py` check four small projected areas, 441 instances of the magnitude implications and 7,500 rational evaluations against the lower affine functions. An additional 54 checks exercise the outward inverse square roots.

**Numerical.** The additional order-15 run took 27.879 seconds on two workers. See `../logs/projection-quick.log`. To reproduce the numerical search run `python3 search/project_search.py --quick --compare --out .tmp/new-cuts.jsonl` from the parent directory with a new output name, following the environment instructions in the [search notes](../search/README.md). This reproduced the same seven integer rows locally. The support points used for proposing functionals do not enter verification.

## Checking the projection a second way

**Proved.** The module `eliminate.py` uses Fourier–Motzkin elimination, first of $u$, then of $r$, in the normalized coordinates. For a variable $z$ to be eliminated, retain all inequalities with zero coefficient of $z$. Combine every pair with opposite signs of that coefficient by positive multipliers that cancel it. The resulting inequalities are necessary. They are sufficient as well, since each lower bound is then at most each upper bound. Both bounds exist because of the original cube. One can discard a combination that holds strictly on the entire remaining cube, remove exact duplicates and divide out positive common factors. The interval limits on the remaining variables are retained. Exact clipping of the square by these inequalities must give the same counterclockwise polygon as the four-dimensional computation, up to cyclic shift.

**Computer-assisted (certified).** Both calculations retain explicit witnesses. A row of the array `constraints` in the polygon file is $(c,g_1,g_2,g_3,g_4)$ and means $c+g\cdot X\le0$. The first eight rows constrain the four coordinates to $[-1,1]$, the next rows come from the verified functionals, and the last two are the implications from the magnitude of $b$. The arrays `vertices` and `polygon` use physical coordinates written as exact rational strings. The edge equations in `edge_proofs` use normalized coordinates. Each weight refers to a zero-based index in `constraints`. A nonnegative combination gives exactly the listed edge equation with the last two coefficients zero. Thus the inequalities on the edges follow without having to trust the completeness of the vertex enumeration. Each polygon vertex is the projection of a feasible point of this polytope, which proves the reverse inclusion for its projection by convexity. Such a lift need not correspond to a CFT.

**Proved.** To check a bound $d\cdot v\le h$ in the physical variables $v=(s,e,r,u)$, write $v_i=m_i+w_i X_i$ using centers and half-widths. Certify the row $(d\cdot m-h,w_1 d_1,\ldots,w_4 d_4)$ by a nonnegative linear combination of the original constraints. This is done for each reported linear form and its negative in `bands`. The indexed vertices attain the bounds on this polytope. In particular, if $0<u_-\le u\le u_+$, the reported endpoints $p'/10^{11},q'/10^{11}$ for $a$ are computed by integer square roots. The inequalities $(p')^2u_+\le 10^{22}\le (q')^2u_-$ are checked explicitly by `hull.py` and independently by `audit_polygon.py`. To find the weights, `export.py` tries sets of four independent equalities at an optimizing vertex. For verification one just checks the weighted sums.

**Computer-assisted (certified).** The main calculation checks the signs, obtains the half-spaces and computes the projection using both methods. Then `export.py` can reconstruct the polygon file from this output. The separate script `audit_polygon.py` verifies the witnesses with Python's standard library alone. It checks positivity of weights, all edge equations, a lift for every vertex of the polygon, all upper and lower witnesses, counterclockwise order and area. It also checks strict inclusion of the reference. This last script checks linear algebra conditional on the input constraints. The functional signs require the previous calculation.

For the smaller example, after the two commands at the top of this page, the following commands use the supplied verifier log. They run from the parent directory.

```sh
python3 projection/eliminate.py
python3 projection/export.py --quick logs/projection-quick.log \
  --out projection/quick-polygon.json --compare
python3 projection/audit_polygon.py projection/quick-polygon.json
```

The logs of these checks are `logs/eliminate.log`, `logs/export-quick.log` and `logs/polygon-quick.log`. Removing `--compare` rewrites the indicated JSON file.

## Exact sections at other inputs

**Computer-assisted (certified), conditional on the inequalities above.** Run the following from `submission/` to calculate sections through the *closed polytope*. No new functional search is needed. With `--log replay/full.log` the program uses a fresh proof log. By default it uses the saved polygon data. The examples and tests are recorded in [sections.log](../logs/sections.log).

```sh
python3 projection/section.py --s 0.518148806 --e 1.41262528
python3 projection/section.py --s 0.518148782 0.518148830 --e 1.41262499 1.41262557
python3 projection/section.py --ratio 153244304/105185373 --a 1.05185373
python3 projection/test_section.py
```

Each of `--s`, `--e`, `--ratio` (for $b/a$) and `--a` accepts a point or two endpoints in increasing order. Supply decimal numbers or fractions. Omit an option to allow that coordinate its full range. Use `--digits 15` for additional decimal places or `--exact` for rational extremes using $a^2$ and $b^2$. An empty section excludes the supplied box within the hypotheses of §1 of the main proof. A nonempty one supplies necessary bounds only. Intersect these with all of the strict bounds, including (J). For instance, the lower bound on $b$ from the closed polytope alone is slightly weaker than §6's $b>1.53239$.

**Computer-assisted (certified), examples.** If the dimensions are *exactly* the displayed reference decimals, and separately if they are in the small closed rectangle of the second command, the following inclusive bounds hold. These inputs illustrate the calculation. They are **not** assumed in the island proof.

| Quantity | Fixed dimensions | Small dimension rectangle |
| --- | --- | --- |
| $r$ | [1.45689031687, 1.45690641667] | [1.45688784484, 1.45690888925] |
| $a$ | [1.05184893158, 1.05185543237] | [1.05184879432, 1.05185560789] |
| $b$ | [1.53242852404, 1.53245492876] | [1.53242612381, 1.53245727383] |

**Proved (method).** Substitute fixed coordinates and add the endpoint inequalities on the others. An interval $[a_1,a_2]$ with $a_1>0$ translates to $[1/a_2^2,1/a_1^2]$ for $u$. In the remaining $d$ coordinates enumerate feasible intersections of $d$ independent equalities by integer determinants. The boundedness and rank argument above applies even when the section is lower dimensional. For $d=0$ just test the given point. Linear extrema and the range of $1/u$ follow immediately.

For $b^2=r^2/u$, positivity of $r,u$ rules out an interior extremum in a two-dimensional projection to $(r,u)$. Along a segment $(r+td,u+tg)$ the only possible isolated interior critical point is $t=(rg-2ud)/(dg)$ if $dg\ne0$. Test every pair of projected vertices and the vertices themselves. The program additionally checks the resulting lower and upper bounds $l,h$ using just affine certificates and convexity. Writing $r_*$ for the minimizing ratio, check on every vertex
$$
 2r_*r-r_*^2\ge l u,\qquad r^2\le h u.
$$
The first inequality extends by linearity, and $(r-r_*)^2\ge0$. The second extends because squaring is convex. This proves both bounds on the full section even without relying on the critical-point search. Convert to decimals by outward integer square roots and explicitly compare the squares at the two ends.

**Computer-assisted (certified), tests.** On the triangle with vertices $(1,1),(2,4),(2,1)$ the minimum is $8/9$ at $(4/3,2)$ inside an edge. There are also tests for points, segments, empty sections and every vertex and edge midpoint of the projected polygon. On 170 pairs of dimensions, the result agrees with direct polygon membership. The 42 nonempty sections have 172 vertices in total.
