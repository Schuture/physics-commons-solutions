# N6 with only two descendant levels

**Computer-assisted (certified).** On the entire closed #6652 rectangle
\[
  .5095\le x\le .526,\qquad 1.26\le y\le 1.48,
\]
this calculation proves
\[
 .963<t<1.197, \qquad .395<u_0<2.82.
\]
Here \(x,y\) are the dimensions of \(\sigma,\epsilon\), and \(t=\lambda_{\sigma\sigma\epsilon}>0\), \(u_0=\lambda_{\epsilon\epsilon\epsilon}\). The first interval improves both ends of [#4312, Theorem 3](https://github.com/xiaohuang-6/pc-10886-3d-ising-bootstrap-lambda-sse/blob/5da13683f99632b9cb051e06a761bdc562a4d6ac/proof.md), since \(.963^2>.86\) and \(1.197<1.2\). Run `python3 -B -S level2.py` with only `level2.json` beside it. The stronger estimates in `NOTES.md` are independent of this calculation.

**Proved, conditional on the spectrum and rectangle.** Use the unitary 3D CFT hypotheses, normalization and \(\mathbb Z_2\) parity in `NOTES.md`. The only relevant odd and even scalar primaries are \(\sigma\) and \(\epsilon\). Assume one even stress tensor at 3 with the Ward direction \((x,y)\), and no other even spin-two primary below **5**. Other spins obey only unitarity. No stress magnitude is assumed. For the original N1 hypotheses the gap is at least \(11/2\), and the rectangle and presence of the even scalar follow from [#6652, Theorem 1](https://github.com/bochencs/pc10886-3d-ising-bootstrap-wider-window-n2/blob/05927cfa4ac309f3e62061de8c3c47c4a863c18a/PROOF.md). The corresponding localization is also checked in `verify.py --part short`. This last localization uses the stronger gap. The result here with gap 5 takes both dimension intervals as hypotheses.

## Block data from two- and three-point functions

**Proved.** Use the crossing equations, radial frame and convergence argument at the beginning of `NOTES.md`. Only four types of terms are kept out of the high-state signs below.

1. Identity, with amplitudes \((1,1)\).
2. The stress **primary** with amplitudes proportional to \((x,y)\).
3. The even scalar through level two, with primary amplitudes \((t,u_0)\).
4. The odd scalar through level two, with primary amplitude \(t\).

Here the energies and spins on a scalar at level \(n\) are \(D+n\) and \(j=n,n-2,\ldots\). With the leading factor \((4r)^D\) removed, the weights multiplying \(r^nP_j(\eta)\) are as follows. Let \(\delta\) be the difference of dimensions in a pair and put \(z=\delta^2\) for this table only.

| \((n,j)\) | \(B_{nj}\) |
|---|---|
| \((0,0)\) | \(1\) |
| \((1,1)\) | \(2z/D\) |
| \((2,0)\) | \((D-2z)^2/[3D(2D-1)]\) |
| \((2,2)\) | \(4(D+z)^2/[3D(D+1)]\) |

**Proved.** To check this directly, expand the overlap of a translated scalar with a pair in its three-point function. After division by the leading primary term, it is
\[
 (1-2s\eta+s^2)^{-(D+\delta)/2}
 (1+2s\eta+s^2)^{-(D-\delta)/2}
 =1+2s\delta\eta+s^2[-D+2(D+\delta^2)\eta^2]+O(s^3).
\]
Here \(s\) is the product of radii and \(\eta\) is the scalar product of the two unit directions. The coefficient in the translated-state norm is given by the same formula at \(\delta=D\), by the two-point function. Each of the listed angular representations occurs once, by separating the trace of the symmetric second derivative. The pair amplitude squared for each projection is consequently the squared overlap divided by that norm coefficient, with exactly the same Legendre normalization on both sides. This gives the table using \(3\eta^2=1+2P_2(\eta)\). For the cross product of identical pairs take \(\delta=0\) for each, so again this same quotient multiplies the product of the primary amplitudes. See also the projection argument in `ELEMENTARY.md`. Reversing the inner pair multiplies a term by \((-1)^j\) at the spin of the state. The code uses \((D,z)=(y,0)\) in the even sector and \((x,(y-x)^2)\) in the odd sector. It multiplies the table by the positive denominator \(Q(D)=3D(2D-1)(D+1)\).

## Full high-energy signs

**Proved.** The even sector has only even state spins. The two-scalar sources have zero overlap with level one of the stress tensor. One can see this in the three-point function of a pair at \(\pm r n\) with a stress insertion at a fixed nonzero position \(q\). Its tensor structure is the traceless square of
\[
 (q-rn)/|q-rn|^2-(q+rn)/|q+rn|^2 ,
\]
the unique structure obtained by conformally sending the scalar points to zero and infinity and transforming back. The powers of the two distances to \(q\) are equal. After stripping the scalar primary powers of distances, the expansion has only even relative powers in \(r\). This holds for every position and component of the stress insertion. The first-order projections vanish since derivatives of a translated stress insertion span that level. Hence every remaining stress state with nonzero weight has energy at least 5.

**Proved.** The following table gives lower bounds on the energies \(E\) of all remaining contributing states of spin \(J\). All entries include their endpoints.

| Spin | Even sector | Odd sector |
|---|---|---|
| 0 | 3 | 3 |
| 1 | absent | 2 |
| 2 | 5 | 3 |
| 3 | absent | \(7/2\) |
| \(J\ge4\) | \(J+1/2\) for even \(J\) | \(J+1/2\) |

For a descendant of a spinning primary, the inequality \(J\le\ell+n\) gives \(E\ge J+1\). At even spin two we need the stronger estimate in the table. Apart from the stress term any even spin-two primary has energy at least 5. So does any primary at higher even spin. Even scalar primaries other than \(\epsilon\) need at least two derivatives to reach spin two. In the \(\epsilon\) module, level three has odd spins and all levels from four on have energy greater than 5. In the \(\sigma\) module, omitted levels start at three and can already have spin three. All other scalar modules have primary energy at least 3. These arguments fill the table using unitarity and the stated spectrum.

**Computer-assisted (certified).** For each functional the high-state check is as in `ELEMENTARY.md` with degree \(L=11\), fixed spins below 4 and the thresholds just given. Specifically, `powers` uses the displayed logarithmic derivative recurrence there, with scaling \(8^n n!\) for coefficient \(n\). After multiplication by the prefactor, each coefficient is rescaled to \(8^L L!\). The Fourier sum in `sampled` has common extra factor \(4^L\). The recovered state polynomials have total degree at most \(L\) in \(E,J,h\) by the moment argument in `NOTES.md`. Thus the interpolation at integers \(0,\ldots,L\) on each axis is exact and contributes the common factor \((L!)^3\).

The code takes Bernstein controls in the prefactor exponent \(h=x,(x+y)/2,y\) and brackets \(\sqrt2\) by adjacent dyadics with denominator \(2^{420}\). This is done coefficient by coefficient for the monomials \(E^aJ^b\). For fixed spins the ray substitution is \(E=E_{\min}+6v/(1-v)\) with the positive factor \((1-v)^L\). For \(J\ge4\) substitute \(E=9/2+R\), \(J=4+vR\). Take the controls in \(v\in[0,1]\) of each coefficient of \(R^k\), using degree \(k\). All the monomial conversion weights after bracketing are nonnegative. Both signs of \((-1)^J\) are checked for the odd tail. Each control interval must give a nonnegative odd-sector value or a positive semidefinite even-sector form. For the latter test, bound the cross coefficient in absolute value, bound each diagonal from below and use the determinant test. All scales agree across the three entries. The code allows exact subdivision in the final interval variable. This proves every omitted contribution nonnegative.

## The last signs

**Computer-assisted (certified).** In `grid` each state has the extra common factor \(2^L\) for the substitution of \(2h\) and its own factor \((3-2\sqrt2)^n\). The stress test needs only the leading state. The four cleared scalar weights in the table have total degree at most 5 in \(x,y\), so tensor interpolation on \(1,\ldots,L+6\) in `coefficients` suffices. The identity and stress tests have degree at most \(L\) and \(L+2\), respectively. The common positive scale from this interpolation is \(((L+5)!)^2\).

As in `ELEMENTARY.md`, clear \(Q(x)Q(y)\) in the low scalar and identity sum. Use the degree-17 lower and degree-16 upper Taylor bounds in `exps` for \((4r_*)^D\), with the same rational logarithm enclosure as there. Their common scale is inserted on the identity as well. For each coefficient enclose both endpoint polynomials, which suffices by linearity at fixed dimensions. The degree in either dimension is bounded by \(L+5+17\), since the scalar denominator multiplier and exponential are in different variables for each scalar term. Use Bernstein controls at this degree. The stress test just uses degree \(L+2\) on the Ward contraction.

The remaining sum is \(I+Xt^2+Ytu_0+Zu_0^2\), with the odd scalar included in \(X\). The final tests in `isolated` are the four lower and upper tests of `NOTES.md`. The variables here have been multiplied by 1000, so the identity gets another factor \(10^6\). The two single-correlator signs are proved first. For either proposed endpoint of \(u_0\), the mixed tests prove positivity on the entire closed \(t\) interval at that endpoint, convexity in \(u_0\) and the sign of the outward slope. This excludes both entire closed unwanted ranges. The contradiction is with the differentiated crossing sum being zero. The log is `level2.log`.

**Computer-assisted (certified) checks.** Run `python3 -B -S test_level2.py` from the full submission. It verifies the two radical components of 69,120 state polynomial entries against the main verifier, including the common normalization. It compares 144 entries of the low polynomials to direct sums before interpolation and checks 192 rational values of the energy-ray maps. The scalar table is checked 96 times against both the Casimir recurrence and the overlap calculation, including at \(D=1/2+2^{-120}\). **Numerical.** There is also a separate 31-point high-precision exponential check. These tests are supplementary. The exact inequalities come from the polynomial calculation in `level2.py`.

## Explicit positivity margins

**Computer-assisted (certified).** For a quantitative check on the last signs run `python3 -B -S margins.py`. Divide each of the four functionals by its largest absolute integer entry. The following numbers are **lower bounds in units of $10^{-20}$**, rounded down. The middle column is for the identity plus the isolated scalar terms with their physical radial factors, before multiplication by the scalar denominators. The last column is the stress contraction in the direction $(x,y)$ with its positive leading factor $(4r_*)^3$ removed. See [margins.log](margins.log).

| Test | Identity and scalar sum | Stress contraction |
|---|---:|---:|
| `slo` | 262052081709282 | 2313728282591149 |
| `sup` | 455488556945508 | 196522706965342 |
| `elo` | 441735802379314 | 165775820165868 |
| `eup` | 1623695158537588 | 49916180253618 |

**Proved.** The ranges in this table are all $(x,y)$ in the stated rectangle. For the lower $t$ test take $0\le t\le.963$, for the upper take $t\ge1.197$. For the mixed tests take $.963\le t\le1.197$, and $u_0\le .395$ or $u_0\ge 2.82$ respectively. By the convexity and slope arguments, it suffices to minimize the control at the indicated mixed endpoint. For a quadratic $as^2+bs+c$ this gives $c-b^2/(4a)$ when $a>0$ and the vertex is interior, and otherwise the smaller endpoint value. Use the smaller of the two values on $t^2$ for the lower single test, and the value at $1.197^2$ for the upper single test, where the slope is nonnegative. Every Bernstein polynomial is bounded below by its smallest control.

**Proved.** In the formulas for [margins.py](margins.py), write $M$ for the largest absolute entry and
$$
 U=M 4^L 8^{2L}(L!)^5 2^L ((L+5)!)^2 2^{420},
 \qquad V_n=(8000^n n!)^2 .
$$
These collect the Taylor, sampling, interpolation, dyadic and control scales derived above. Divide the stress lower control by $U V_{L+2}$. Divide the low-sum control by
$$ U V_{L+5+17} 10^6\, 2^{64\cdot17}17!\ Q(.526) Q(1.48). $$
This last division is valid since the scaled control minimum is positive and $Q(D)=3D(2D-1)(D+1)$ increases for $D>1/2$.

**Computer-assisted (certified) point checks.** [test_margins.py](test_margins.py) makes 115 independent interval comparisons at the corners and an interior point by the two-variable Fourier method. **Numerical.** It also makes 20 comparisons of the stress contraction via a square-root series. See [test_margins.log](test_margins.log). In developing this diagnostic a corner attained the lower stress estimate to the available decimal precision. Thus the decimal check uses the displayed rounded lower bound and a separate absolute tolerance for agreement with the interval evaluation. The inequality against the unrounded estimate is checked by exact rational comparisons.
