# Joint bounds on the ratio and norm

**Computer-assisted (certified).** Put $t=\lambda_{\sigma\sigma\epsilon}>0$, $u=\lambda_{\epsilon\epsilon\epsilon}$, $R=u/t$, $\theta=\arctan R$ in radians, $S=t^2+u^2$ and $N=\sqrt S$. These are the polar variables used around [Kos, Poland, Simmons-Duffin and Vichi, (2.5)–(2.7)](https://arxiv.org/pdf/1603.04436v1). Use the two branches of [NOTES.md](NOTES.md), with *all* of their respective assumptions. All intervals below have strict endpoints.

| Variable | N1 branch starting at $x\in[1/2,1.1]$ | No stress input, $x\in[1/2,.58]$ |
|---|---|---|
| $R$ | $(1.4567214457,1.4571017096)$ | $(1.45660075003,1.45719444469)$ |
| $\theta$ | $(.9692066668,.9693284452)$ | $(.9691680054,.9693581368)$ |
| $S$ | $(3.45424540218,3.45533336895)$ | $(3.45390301466,3.4555686655)$ |
| $N$ | $(1.8585600345,1.8588527024)$ | $(1.8584679213,1.8589159921)$ |

**Numerical comparison.** The ratio $1.456889(50)$ in [Kos et al., (3.3)](https://arxiv.org/pdf/1603.04436v1) lies inside both ratio intervals, even including the stated error on each side. The same is true for the ratio and norm from the two OPE estimates in [Chang et al., Table 1](https://arxiv.org/pdf/2411.15300v2), including the full product of their quoted uncertainties. The latter checks just take the four corners by monotonicity for positive couplings. None of these estimates is an input.

## Verification

**Computer-assisted (certified).** Use `python3 -B -S polar.py --workers 8` in the submitted directory. It includes both full spectral proofs in `verify.py` and checks eight extra inequalities, sharing tables with the final simultaneous step. For an optional independent rerun of just the final low-polynomial calculations associated with the eight new inequalities, use `--part controls`. This latter mode assumes the preceding spectral and OPE bounds. `--part convert` only checks the conversions and comparisons conditional on $R,S$. See [polar.json](polar.json) for the additional witnesses. [test_polar.py](test_polar.py) tests the polynomial map with 66 rational point checks and tests rejection of six changes to simple examples of weights.

**Computer-assisted (certified), reproduction.** In a fresh directory with the spectral data rebuilt from the archive, the full polar proof took 3,380.29 seconds on eight logical CPUs. All 861 obligations after the four coarse checks passed, along with the axis, affine and polar tests. The final polar inequalities used 10 previously verified spectral rows on the first branch and 9 on the second. See [the full log](polar.log) and [process timing](polar_timing.log). The independent [polynomial controls and angle checks](test_polar.log) also passed.

**Proved.** For a feasible solution let $g_j$ be the lower polynomial constructed by `envelope.lower_controls` on the same domain and with the same normalization as in [NOTES.md](NOTES.md), section “Final use of the low polynomials together”. The verified spectral signs give $g_j\le0$. Each referenced polynomial uses a previously verified mixed row in that branch. Choose sign $s=-1$ for a lower endpoint and $s=1$ for an upper endpoint $b$. Verify that the polynomial
$$
 P+\sum_j w_j g_j
$$
has all Bernstein controls strictly positive, where $w_j$ are positive rationals. In the ratio test $P=s(bt-u)$, and in the squared norm test $P=s(b-t^2-u^2)$. Then $P>0$. This proves the ratio endpoints since $t>0$ and gives the squared norm endpoints directly.

The controls for the ratio polynomial are its values at the affine control coordinates of each axis. A quadratic monomial $t^2$ on $[a,b]$ has degree-two controls $(a^2,ab,b^2)$, by expanding $[a(1-z)+bz]^2$. The same holds in $u$. These determine the controls of the sum by repeating across all other coordinates. The product order agrees with `envelope.coordinates`, including the inverse-charge axis in the first branch. The grids are integers in units of $10^{-20}$ and weights are integers in units of $10^{-22}$. `polar.certify` clears these factors and the rational denominator of each corresponding control of $P$.

**Proved.** The radial endpoints are rounded outward by integer square roots after multiplying by $10^{20}$. For the angle, $1<R<3$ and
$$
 \arctan R=\arctan(1/2)+\arctan(1/3)+\arctan\frac{R-1}{R+1}.
$$
The first two terms add to $\pi/4$ by the tangent addition formula, with both summands positive and less than $\pi/4$. The remaining term is between zero and $\pi/4$. For a rational argument $0\le z\le1/2$, take the partial sums of $\sum_{j\ge0}(-1)^j z^{2j+1}/(2j+1)$ with 40 and 41 terms. They bound the value from below and above by the alternating-series bound, or by integrating the finite geometric expansion of $1/(1+z^2)$. Evaluate at the lower and upper ratio endpoints, using monotonicity, and round outward to ten decimal places.

**Heuristic.** [polar_search.py](search/polar_search.py) tested linearized directions first. [polar_find.py](search/polar_find.py) then sought nonnegative combination weights on the exact grids. It iterated a trial ratio for the linear conditions and used the full quadratic for the norm condition. The result is checked without rerunning the optimization.
