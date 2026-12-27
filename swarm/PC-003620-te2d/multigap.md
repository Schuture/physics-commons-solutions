# Prescribing several complete gaps in one medium

**Proved, computer assisted through the one-polygon result.** Any fixed number of test energies within a short interval can be put in distinct complete gaps of optimal order. Even their separation can be of order \(\delta^{4/3}\), with a sufficiently large constant depending on the number. We can also let the number grow proportionally to \(\log(1/\delta)\) by allowing a small increase in the width exponent. The key is an asymmetry between testing the polygon on a larger circle and testing it on a smaller one. On the smaller circle we prove power decay of the interaction as a function of the separation in units of the gap width. On the larger circle we instead prove a bound uniform in the polygon size. This allows a geometric choice of polygon sizes. We use the corrected weights for both polarizations. All statements through §6 are **proved**.

## 1. The result

Put
\[
  A=1+\delta/2,\qquad B=10^{800},\qquad 0<\delta\le\exp(-10^{14}).
\]
Let \(N\) be the least integer \(\equiv1\bmod4\) above or equal to \((10^9/\delta)^{2/3}\), and \(h=\pi/N\).

**Theorem M.** Fix \(E_*>0\) and take \(m\ge1\), \(B^m\le N^{10^{-6}}\). Let
\[
 \begin{split}
       &(1+10^{-8})E_*\ge\lambda_0>\cdots>\lambda_{m-1}\ge E_* ,\\
       &|\lambda_i/\lambda_j-1|\ge B^{8000m}h^2\qquad (i\ne j).
 \end{split}                                                        \tag{M1}
\]
A single admissible real trigonometric dielectric has \(m\) distinct complete gaps containing respectively
\[
             \lambda_i\big(1-10^{-21}B^{-2i}\delta^{4/3},
                         \ 1+10^{-21}B^{-2i}\delta^{4/3}\big).
                                                                    \tag{M2}
\]
Its square period has side at most \(10^{26}B^{2m}\delta^{-4/3}\) in **each** of the corresponding midgap wavelength units. The gaps are also distinct for each individual polarization. One may for example prescribe the points
\(\lambda_i/E_*=1+2(m-1-i) B^{8000m}h^2\). These stay in the specified interval since \(B^{8000m}\le N^{.008}\) and \(m\le\log N\).

For fixed \(m\) this proves the optimal exponent for the width of the narrowest of \(m\) prescribed distinct common gaps under (M1), by (1) of [NOTES.md](NOTES.md). In terms of gap counts, taking \(m=\lfloor10^{-6}\log N/\log B\rfloor\) gives at least that many complete gaps in one octave, each of width
\[
                          \ge 10^{-22}\delta^{(4/3)(1+10^{-6})}.
\]
This follows from (M2) using \(N\le2(10^9/\delta)^{2/3}\). The midpoints are within a factor \(1+O(\delta)\) of the prescribed points by (3) of NOTES.md. Any smaller positive number in place of \(10^{-6}\) in this last exponent works with the same decrease in the coefficient of \(\log N/\log B\) for sufficiently small contrast. In particular the number at this slightly reduced width need not stay bounded as contrast decreases.

## 2. One polygon tested at another energy

We first use \(n\equiv1\bmod4,\ \log n\ge10^{12}\) for a **source** polygon's size, with
\[
           h_s=\pi/n,\qquad r=\sqrt{1+.259 h_s^2}.
\]
Take the polynomial \(P\) of [lower.md](lower.md) at this size, on a square reciprocal grid of mesh \(\gamma_s\le10^{-12}h_s^2\), using the same rounding, opposite pairing and arbitrary signs. Lemma L there holds with this smaller mesh too. In fact (7), (11), the angular errors and all rounding bounds in its proof use only the upper bound on \(\gamma_s\). The low-momentum label set in a fiber is still finite. We work with the scalar convolution \(\mathcal T_P\). The TE unit-vector compression has no larger norm, also between scalar Fourier weights.

Let \(a>0\) be a **test** radius near 1 and \(b>0\) a ratio of angular steps. Write
\[
 \begin{split}
  &|a^2-1|\le10^{-7},\qquad
           D=\sqrt{|a^2-1|}/h_s\ge 10^{5000},\\
  &J_{a,b}(p)=1+\frac{\big||p|^2-a^2\big|}{a^2 b^2 h_s^2},\qquad
                   W_{a,b}=J_{a,b}^{-1/2}.
 \end{split}
\]
We will prove, in every reciprocal translate,
\[
 \|W_{a,b}\mathcal T_P W_{a,b}\|\le
 \begin{cases}
      10^{120} b^{5/4},& a>1,\quad b\ge1,\\
      10^{120} D^{-1/1000},& a<1,\quad 0<b\le1 .
 \end{cases}                                                       \tag{M3}
\]
The distinction is essential for our construction. The strongest coefficients have short lags and shift radii close to 2. If \(a<1\), these shifts become too long to join two points near the test circle. The proof counts the remaining shifts with tolerances that depend on \(a\), including when \(a\to1\).

### 2.1. Finite compressions

Let \(\Pi_T\) select \(\big||p|^2-a^2\big|\le T h_s^2\) for any \(T\ge1\). Our claims are
\[
 \begin{split}
    \|\Pi_T\mathcal T_P\Pi_U\|
               &\le10^{70}(TU)^{1/4}(1+\log(2TU)),\\
    \|\Pi_T\mathcal T_P\Pi_U\|
               &\le10^{70}D^{-.02}
                    \qquad(a<1,\ 1\le T,U\le D^{.01}).
 \end{split}                                                       \tag{M4}
\]
The estimates are independent of \(n\) except through \(D\).

Here is the deduction of (M3). Use dyadic windows \(T=1,2,4,\ldots\) by taking \(\Pi_1\) then \(\Pi_T-\Pi_{T/2}\). The weight on this window costs at most \(\min(1,2b/\sqrt T)\). For \(b\ge1\),
\[
 \sum_T \min(1,2b/\sqrt T)T^{1/4}(1+\log(2T))
                        \le10^4\sqrt b(1+\log b)
\]
by summing on either side of \(T=b^2\), since \(\sum_{j\ge0}(j+1)2^{-j/4}<50\). Square this bound and use \((1+\log b)^2\le100 b^{1/4}\). For \(b\le1\) the sum of the weights alone is at most 10. Use the second estimate of (M4) on the small pairs and the first for the tail where either width is \(>D^{.01}\). In that tail the sum for the large index costs at most \(10^4 D^{-.002}\), by \(1+\log(2T)\le 100 T^{.05}\) and geometric summation. The other index costs at most \(10^4\) in the same sum without restriction. These absolute norm sums prove (M3).

### 2.2. Coarse counts

Use \(l=0,\ldots,n-1\) for the shorter lag in \(P\). There are \(2n\) shifts at each lag, ideal radius \(2rX,\ X=\cos(l h_s/2)\), with equally spaced angles \(j h_s+l h_s/2\). Their coefficient moduli are at most \(2/(1+l)\) by (2),(4) of [angles.md](angles.md). Include separately the constant of modulus \(\le1/n\).

Call a shift at a row \(p\) a hit if \(\big||p-q|^2-a^2\big|\le U h_s^2\). As in (4)–(5) of lower.md, on writing \(P_0=|p|\), the number at fixed lag when \(P_0\ge .5\) is at most
\[
                       100\sqrt{U/X},                            \tag{M5}
\]
and the **total absolute** row sum for any \(p\) is at most \(10^5\sqrt U\log n\). Indeed for \(U h_s^2\ge .01\) the total number per lag suffices. Otherwise a hit requires \(P_0\le4\), and the squared tolerance for the ideal shifts can be taken as \(2U h_s^2\). The cosine estimate gives \(2+10\sqrt{U/(P_0 X)}\) for \(P_0>0\). For \(P_0\ge.5\) this gives (M5) and the total by \(X\ge(n-l)/n\). For \(P_0<.5\), contributing radii lie in \([.4,1.6]\) and within \(P_0+3U h_s^2\) of \(a\). Thus \(l\ge n/3\) and at most \(1+12U h_s+4P_0/h_s\) lags occur, using the derivative of \(2r\cos(l h_s/2)\). Bound the counts by the smaller of \(2n\) and the cosine estimate, using \(2n\) alone for \(P_0=0\). The part \(1+12U h_s\) of the lag bound times \(2n\) and \(6/n\) costs at most \(200\sqrt U\), and the remaining part times the cosine estimate and \(6/n\) costs at most \(10^4\sqrt U\) since \(X\ge.19\). For \(P_0\ge.5\) and \(0<v\le.5\) the cost of \(X\le v\) alone is at most \(10^4\sqrt{Uv}\), since \(n-l\le vn\) there and \(l\ge n/2\).

When \(\max(T,U)\ge n^{.01}\) the first line of (M4) follows from the total row bound in both directions, by the square root of the product of the two bounds as in lower.md §2. In this case \(\log n\le100\log(2TU)\). The second line is irrelevant here since \(D<n\).

### 2.3. When the width reaches the source circle

Suppose \(V_0=\max(T,U)<n^{.01}\) and \(V_0\ge10^{-12}D^2\). Then both the input and output satisfy
\[
          \big||p|^2-1\big|\le (V_0+D^2)h_s^2<n^{1/20}h_s^2 .
\]
Although (M5) alone can leave a logarithm of \(n\), in this range we can keep the shared terms as a matrix. At each row choose the nearest angular vertex \(j\) and its label \(p=v_j+\xi\), as in lower.md §3. Use all shared contributions in this row, including the constant. This part of the matrix has norm at most two. Indeed embed the column vector on all labels with \(|\xi|\le .500001 h_s\), with multiplicity at most two, then use the shared angular matrices of norm \(\le.6\) at fixed \(\xi\), and select just the chosen label on each row. There is no boundary error since a shared step preserves \(\xi\).

For the remaining hits use (9) of lower.md with \(R=V_0+D^2\) and \(Z=10^4R\). That estimate with the smaller value of \(R\) follows from the same proof using the upper bound \((2R+1)h_s^2\) on the difference of squared lengths. In particular every lag of a remaining contribution satisfies \(l\le2Z\) or \(n-l\le600R\). This **lag restriction** works also for bounding column sums, irrespective of which output labels were selected. Both momenta have length at least \(.5\). Use (M5) in each direction. The first range costs at most \(10^5\sqrt U(1+\log(2Z))\) per row and the second at most \(10^5\sqrt U\) by the tail sum in §2.2, with \(T\) replacing \(U\) in column bounds. Since \(R\le(1+10^{12})V_0\), this proves (M4) in this range. The second line there requires \(V_0<10^{-12}D^2\).


## 3. Counts away from the source circle

It remains to take \(T,U<10^{-12}D^2\). In a row with \(\big||p|^2-a^2\big|\le T h_s^2\), set
\[
  \Delta=D h_s,\qquad
  u=h_s/2,\qquad \phi=ul,\quad X=\cos\phi,\quad
  z=r/P_0,\qquad c=\frac{P_0^2-a^2}{4rP_0} .
\]
We have \(P_0\in[.999,1.001]\),
\[
          .99\Delta^2\le |z^2-1|\le1.01\Delta^2,\qquad
          |c|\le 10^{-12}\Delta^2,\qquad
                         \Delta^2\le10^{-7}.
\]
The sign of \(z-1\) is the sign of \(1-a\). Let \(\theta\in[0,\pi]\) be the angle of the ideal shift from \(p\), reduced using reflection. Put \(y=\theta/u\). For **all** lags the possible \(y\)'s lie on two translates of \(\mathbb Z\), with multiplicity at most two for a fixed \(l,y\), since the shift angle in these units is \(2j+l\) and \(2\pi/u=4n\). In particular \(y-l\) lies on the same translates. By the squared length calculation in §2.2 a hit requires
\[
          |\cos\theta-zX-c/X|\le U h_s^2/X.                      \tag{M6}
\]
Indeed the ideal squared length minus \(a^2\) is \(4rP_0 X(zX+c/X-\cos\theta)\).

We prove a row bound of \(10^{50}\sqrt U(1+\log(2U))\), and the corresponding column bound by interchanging \(T,U\) and reversing the shifts. This will give the first line of (M4). We also prepare a stronger estimate for \(a<1\).

### 3.1. Short lags

When \(0\le l\le D/2\) the case \(z>1\) is impossible in (M6). In fact \(\phi\le\Delta/4\) and \(zX\ge 1+.4\Delta^2\). When \(z<1\), put
\[
             f(\phi)=\arccos(zX+c/X).
\]
Then every hit has
\[
    |y-f(ul)/u|\le 20U/D,\qquad
     \frac{l}{100D}\le f'(ul)\le\frac{10l}{D}.                     \tag{M7}
\]
Indeed the cosine arguments throughout the error interval in (M6) lie in \([1-2\Delta^2,1-.3\Delta^2]\), with sine at least \(\Delta/2\) and at most \(2\Delta\). Use \(f'=(z-c/X^2)\sin\phi/\sin f\).

For \(l=0\) use (M5). For a dyadic range \(M\le l<2M\), \(M\ge1\), clipped to \(l\le D/2\), the cost after weighting by \(2/(1+l)\) is bounded by both
\[
     10^5(1+U/D),\qquad
     \frac{10^9}{M}\big(1+(M^2+U)/D\big)(1+U/M).
                                                                    \tag{M8}
\]
The first uses the tolerance in (M7) at each \(l\). For the second, all \(y\)'s lie in a range of length at most \((20M^2+40U)/D\) by (M7). For each \(y\) the allowed \(l\)'s span at most \(4000U/M\) by the derivative lower bound, since \(f(ul)/u\) has derivative \(f'(ul)\) in \(l\). Count on the translated grids and include multiplicity. Sum the first bound for \(M<\sqrt U\), at cost \(\le10^7\sqrt U(1+\log(2U))\). For \(M\ge\sqrt U\) use the second, which is at most
\[
          2\cdot10^9(1/M+M/D+U/M^2+U/D).
\]
The first three sums are at most 6 together by geometric summation. The last costs \(\le 4\sqrt U\) since there are at most \(1+\log_2(D/\sqrt U)\) terms.

On \(D/2<l<16D\), (M5) and harmonic summation cost at most \(10^5\sqrt U\). The part with \(l>n/2\) also costs at most \(10^5\sqrt U\) by (M5) and the sum over \(n-l\) as in §2.2.

### 3.2. Longer lags and differences of grid angles

First take \(16D\le l\le n/2\). To give a bound used again in §4, we allow \(l>n/2\) as well when \(T,U\le D^{.01}\) and \(X\ge D^{-.08}\). In both cases
\[
       |c|/X^4\le10^{-10}\Delta^2,\qquad
                     U h_s^2/X\le10^{-10}\Delta^2.
\]
In the second case use \(|c|\le T h_s^2\) and \(h_s^2=\Delta^2/D^2\). The same \(f\) as in (M7) is defined. We have
\[
 \begin{split}
       |y-f(ul)/u|&\le 100 U/(X l),\\
     10^{-3}X D^2/l\ \le\
       \big|f(ul)/u-l\big|&\le 10^3 D^2/l,\\
     10^{-3}D^2/l^2\ \le\
               |f'(ul)-1|&\le10^3 D^2/l^2 .
 \end{split}                                                       \tag{M9}
\]
Indeed \(\sin\phi\ge2\phi/\pi,\ \phi\ge8\Delta\). Along the entire cosine interval between \(X\) and the endpoints in (M6), the sine is between \(\phi/2\) and \(2\phi\), by bounding the difference of the squared cosines by \(3\Delta^2\). The distance of \(zX+c/X\) from \(X\) is between \(.4\Delta^2 X\) and \(\Delta^2 X\). This gives the first two lines, keeping \(X\) in the lower bound since it can be small. The derivative estimate in either range follows from
\[
    \big((f')^2-1\big)\sin^2 f
      = z^2-1+(4-2/X^2)zc+c^2/X^4,                              \tag{M10}
\]
by substitution of \(f'\) from §3.1. Here \(0\le f'\le3\), the sign of \(f'-1\) is fixed, and \(\Delta^2/\phi^2=4D^2/l^2\).

Consider \(M\le l<2M\) within these longer lags and let \(V\) bound \(U/X\) there. For \(l\le n/2\) we can take \(V=2U\), for the extra range of §4 we can take \(V=D^{.09}\). In both cases \(V\le 10^{-10}D^2\). By (M9) the translated integer \(y-l\) varies over an interval of length \(\le 4000 D^2/M\). For each choice of that number the allowed \(l\)'s span at most \(10^6 V M/D^2\) by the last line of (M9) and the bound on \(|y-f(ul)/u|\). Thus the total coefficient cost here is at most
\[
     \frac{10^{13}}{M}(1+D^2/M)(1+VM/D^2)
      =10^{13}\left(\frac1M+\frac{D^2}{M^2}
                                   +\frac{V}{D^2}+\frac{V}{M}\right).
                                                                    \tag{M11}
\]

For clarity, the constant term \(V/D^2\) in this sum does not cost a logarithm of \(n\). For \(l\le n/2\) the middle line of (M9) and the small error imply
\[
             10^{-4}D^2/l\le|y-l|\le 10^4D^2/l .
\]
Past \(l=10^5 D^2\), at most one value of \(y-l\) per grid translate is therefore possible. Each nonzero value restricts \(l\) to a range with endpoint ratio at most \(10^8\), hence at most 30 dyadic intervals. Zero is excluded. The part with \(l>n/2\) needs at most two dyadic intervals. Consequently over the full range there are at most \(100+4\log_2 D\) occupied intervals, using dyadic ranges from any fixed starting value \(\ge16D\).

For \(16D\le l\le n/2\), sum (M11) with \(V=2U\). The geometric terms give at most \(10^{14}(1+U/D)\), the remaining term at most \(10^{16}(1+\sqrt U)\) by \(U\le D^2\). Combining with §3.1 and the constant in \(P\) proves the required row estimate.



## 4. Power saving for the smaller test radius

Take \(a<1,\ T,U\le D^{.01}\), so \(z>1\). By §3.1 we can assume \(l>D/2\). Discard \(X<D^{-.08}\) with cost at most \(10^4 D^{-.035}\) by §2.2. For \(l\ge D^{1.04}\) use (M11) from that starting value, with \(V=D^{.09}\) over the whole remaining interval, since now \(U/X\le D^{.09}\) even for \(l>n/2\). The bound is at most
\[
 10^{13}\left(2D^{-1.04}+2D^{-.08}+
       (100+4\log_2 D) D^{-1.91}+2D^{-.95}\right)
                         \le 10^{17}D^{-.08}.                    \tag{M12}
\]
It remains to gain a power for \(D/2< l< D^{1.04}\), where a single hit can occur at nearly every tested scale. We use curvature in the inverse relation between the two angles.

Let \(\zeta=a/r<1\), and define
\[
               F(y)=\frac1u\arccos(\zeta\cos(uy)).
\]
By (M6), \(|P_0-a|\le 2T h_s^2\) and \(X\ge D^{-.08}\),
\[
    |\zeta\cos\theta-X|\le 10D^{.09} h_s^2,\qquad
          |l-F(y)|\le 10^3 D^{-.91}=:\tau .                      \tag{M13}
\]
Indeed \(\sin\phi\ge 2\phi/\pi\ge \Delta/(2\pi)\) since \(l>D/2\), so throughout the relevant cosine segment the sine is at least \(\Delta/10\) by the squared cosine error. In particular \(\cos\theta\ge D^{-.08}/2\), and \(0\le y\le 2D^{1.04}\) since \(\zeta<1\) and the cosine is positive, giving \(y\le F(y)\).

Between any two hits in this range,
\[
         10^{-6}D^{-1.20}
           \ \le\
         F''(y)=\frac{u\zeta(1-\zeta^2)\cos(uy)}
                         {(1-\zeta^2\cos^2(uy))^{3/2}}
           \ \le\ 10/D.                                         \tag{M14}
\]
In fact \(.99\Delta^2\le1-\zeta^2\le2\Delta^2\), \(\zeta>.99\), the cosine lower bound persists and the root of the denominator base is at most \(3D^{.04}\Delta\) from the bound on \(y\). It is at least \(\sqrt{1-\zeta^2}\). Substitution gives (M14).

On each of the two translated grids in \(y\), divide the range \([0,2D^{1.04}]\) into intervals of length \(\le D^{1/4}\), using at most \(4D^{.79}\) intervals. Any triangle of hits \((y,l)\) in such an interval on this grid has area at most
\[
             2D^{1/4}(10 D^{-1}D^{1/2}+\tau)<1/2
\]
by subtracting the tangent at the first hit, using (M13),(M14). Hence the hits are collinear by the integer determinant after translating the grid. No vertical line contains two different hits by \(2\tau<1\). Subtract the affine line of these points from \(F\). Where the difference has modulus at most \(\tau\) between the first and last hit, the set is a union of at most two intervals, each of length at most
\(4\sqrt{\tau/(10^{-6}D^{-1.20})}\) by the positive second derivative, comparing the midpoint with the endpoints. There are therefore at most \(10^6 D^{.145}\) points per interval of the division, including the case of fewer than three points. With the two translates, the multiplicity two and the coefficient bound \(4/D\), the cost is at most \(10^9 D^{-.065}\). The constant of \(P\) costs at most \(1/n\le1/D\). These estimates and their versions with row and column exchanged prove (M4), and hence (M3).

## 5. Controlling the bounded product at several radii

The same modification \(P\mapsto Q\) as in (2) of [product.md](product.md) works at all the required radii. Here assume
\[
                  n^{-2.01}\le\gamma_s\le 10^{-12}h_s^2 .
\]
Use at most \(\log n\) test radii \(a\) with \(|a^2-1|\le10^{-7}\), now allowing \(a=1\). There is a choice of signs with
\[
 \begin{split}
      &\|Q\|_\infty\le 2\cdot10^6\sqrt n,\\
      &\|W'_a\mathcal T_{Q-P} W'_a\|\le n^{-1/10000}
       \quad\text{on every translate, at all the radii},\\
      & W'_a(p)=\big(1+h_s^{-2}\big||p|^2-a^2\big|\big)^{-1/2}.
 \end{split}                                                       \tag{M15}
\]
We give the details to justify simultaneous use despite normalization at the different energies.

The mesh in product.md §2 still has at most \(n^{12}\) points since the side is at most \(2\pi n^{2.01}\). The rank bound in (13) there still holds, using \((1+8n/\gamma_s)^2\le n^8\). To verify the one- and three-shift bounds (6) there for \((W'_a)^{-2}\), write \(y\) for the variable called \(a\) in that proof. The individual-lag argument applies with the same \(100\sqrt T\) bound since our short lags have radius above 1.9 and, in the thin case \(Th_s^2<.01\), a hit requires the base point of length at least \(1/2\). The second exclusion on the first shift becomes \(|y^2-a^2|< n^{-.02}\). Its count is at most \(100 n^{.99}\) by the same cosine argument. Together with the first exclusion the \(200 n^{.99}\) bound there holds. As before \(y\le6\) at any remaining hit.

Use \(a^2\) in place of 1 in the left side of (7) of product.md, keeping its tolerance \(20 n^{-1.99}\), since the rounding and short-lag errors are unchanged. The new functions for (9) there are
\[
 \begin{split}
  F(X)&=(a^2-y^2)/(8yX)-2X/y,\\
  P(X)&=-256X^4+32(y^2+a^2)X^2-(a^2-y^2)^2,\\
  Q_1(X)&=1024(a^2-4)X^6+64(a^2+12)(y^2-a^2)X^4\\
     &\hspace{6mm}+(-48y^4-32y^2a^2+80a^4)X^2+(y^2-a^2)^3 .
 \end{split}                                                       \tag{M16}
\]
Indeed use the displayed expressions in terms of \(F,F',F''\) in that proof with \(y\) in place of its \(a\). Both leading coefficients still have modulus above 100, and the bounds on \(P,Q_1\) there are unchanged. The bound \(|X|\ge .01 n^{-.02}\) follows from \(|y^2-a^2|\ge n^{-.02}\) exactly as before. Hence the discard counts, derivative and area bounds in that proof give its full (6) with these new weights.

Consequently (16) of product.md, conditional on the block functions in the first event there, gives expectation at most \(n^{-1/4000}\) at each new radius. Markov at \(n^{-1/8000}\) and a union bound cost at most \((\log n)n^{-1/8000}<.01\). Combining with the two amplitude events gives a simultaneous choice of signs. Removing the large momentum cutoff costs at most \(200(\log n)/n\) as in §5 there, since \(W'_a\le 5/n^2\) for \(|p|>n\). Translating the grid costs a factor at most two, since the change in \((W'_a)^{-2}\) is bounded by \(10^{-10}(1+|p|)\le (W'_a)^{-2}/2\). This gives (M15).

## 6. Assembly

Return to the notation of Theorem M. Let \(N_j\) be the least integer \(\equiv1\bmod4\) with \(N_j\ge NB^j\), and define
\[
 \begin{split}
       h_j&=\pi/N_j,\qquad s_j=\sqrt{A\lambda_j},\qquad
        \gamma=10^{-12}\min_j s_j h_j^2,\\
       \rho(x)&=1-\sum_{j=0}^{m-1}h_j^2 Q_j(s_j x),\qquad
                           \varepsilon=A\rho .
 \end{split}                                                       \tag{M17}
\]
At index \(j\) use the source construction with \(n=N_j\), mesh \(\gamma_s=\gamma/s_j\), and the test radii \(s_i/s_j\) in (M15). The lower mesh requirement holds because
\[
       NB^j\le N_j\le2 NB^j,\qquad
       \gamma/s_j\ge10^{-13}N^{-2}B^{-2m}\ge N^{-2.01} .
\]
All rescaled polynomials therefore have common square period \(2\pi/\gamma\). They satisfy
\[
     \|\rho-1\|_\infty\le2\cdot10^6\pi^2\sum_j N_j^{-3/2}
                    \le .03\delta\le\delta/(2+\delta)
\]
by the geometric progression and choice of \(N\). This proves admissibility.

Test at \(\lambda_i\), in the coordinates \(s_i x\). The free circle has radius 1, \(d=(|p|^2-1)/h_i^2,\ J=1+|d|\). The main term of the parallel pencil at energy 1 after division by \(h_i^2\) is \(d+U(P_i)\), with \(U\) the TM convolution or the TE compression. It has weighted lower bound \(10^{-5}\) by Lemma L as in §2. We estimate all errors in norm between \(J^{-1/2}\) on each side.

For source \(j\), change the momentum labels by the factor \(a=s_i/s_j\) to its own coordinates. This maps the entire reciprocal translate bijectively to the one at that scale. The weights become exactly \(W_{a,b}\), \(b=h_i/h_j=N_j/N_i\). The coefficient multiplying the source interaction is \(b^{-2}\). The unit-vector factors of the TE compression are preserved by this dilation, using the same convention at zero. We have \(W_{a,b}\le 2\max(1,b)W'_a\). Thus by (M15) the nonlinear errors summed over **all** \(j\), including the main term, cost at most
\[
                   16m B^{2m} N^{-1/10000}<10^{-20}.
\]
For \(j\ne i\), the parameter \(D\) of §2 is at least \(B^{4000m}\) by (M1). There are two cases for the linear terms.
* If \(j>i\), then \(a>1\), \(b\ge B^{j-i}/2\). The first estimate of (M3) gives total cost at most \(10^{120}\sum_{k\ge1}(B^k/2)^{-3/4}<10^{-20}\).
* If \(j<i\), then \(a<1,\ b\le1\). The other estimate of (M3) gives total cost at most \(4\cdot10^{120}m B^{2m}B^{-4m}<10^{-20}\).

It follows that the parallel pencil has weighted lower bound at least \(9\cdot10^{-6}\). In TE the perpendicular block has diagonal \(-h_i^{-2}I\) and the perturbation of the full scaled pencil has norm at most \(.03\delta/h_i^2\). Elimination therefore costs at most \(2\delta^2/h_i^2<10^{-20}\) even before weighting. Here \(\delta\le 10^9(2/N)^{3/2}\) and \(N_i\le 2N^{1+10^{-6}}\). The inverse and triangular estimates of §3 of NOTES.md now give a lower bound \(10^{-6} h_i^2\) for the unscaled pencil in the coordinates \(s_i x\) in both polarizations. Thus the normalized open interval about 1 of radius \(5\cdot10^{-7}h_i^2\) is free of both spectra. This implies (M2) using \(N_i\le4(10^9/\delta)^{2/3}B^i\).

By (1) of NOTES.md every gap has relative width \(\le2^{170}\delta^{4/3}\), whereas
\[
            B^{8000m}h^2>2^{180}\delta^{4/3}.
\]
Consequently no such gap can contain two of the test energies, since that would force relative width at least \(2|\lambda_i-\lambda_j|/(\lambda_i+\lambda_j)\). The gap endpoints and positivity follow as in §2 there. Since the actual midpoints obey \(\lambda_{\rm mid}\le2\lambda_i\), the side in the specified units, \(\sqrt{\lambda_{\rm mid}}/\gamma\), satisfies the bound of Theorem M by (M17).

## 7. Checks and limitations

**Numerical.** [multigap.py](scripts/multigap.py) tests the shift counts near two different radii, both angular regimes, the first and second derivatives, grid triangles, dyadic sums and weighted compressions for both polarizations. It also checks the changes to the triple estimate including the polynomial identities, and the parameter balances ([output](output/multigap.txt)). These checks include moderate parameters where a count with the asymptotic power and unit prefactor need not hold. In particular the sampled ratio of weighted three-shift count to \(n^2\) can exceed one.

**Limitations.** A direct superposition with equal polygon sizes has no small factor from \(b^{-2}\) in the first case of §6. In that direction a single short lag can connect two points exactly on the test circle, even for a large separation in units of the width. The proof uses unequal sizes and does not give matching upper and lower powers for the number of gaps as a function of a small width threshold. Its main new conclusion is simultaneous prescription of arbitrarily many fixed test energies at the optimal width exponent, including clusters on that power scale.

