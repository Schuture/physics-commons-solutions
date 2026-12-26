# XXXVIII. A spatial bound on the ground amplitudes

**Proved.** Use \(P(d)\) of XXXVII. For all spin sizes and circumference \(n\), set
\[
  p(q)=\sum_{j\in B}P_{ij}\cos(q(x(i)-x(j))),\qquad q=2\pi k/n
\]
with any fixed \(i\in A\), \(x(i)\) its site. Then
\[
 \boxed{\quad
    1-p(q)\le20\,|2\sin(q/2)|^{2/3},\qquad
    P(d)\le \frac{800}{b\,d^{5/3}}\quad(1\le d\le n/2,\ d\text{ odd}) .
        \quad}                                                \tag{XXXVIII.1}
\]
In particular the mean number of pairs leaving an interval of \(l\le n/2\) sites is \(O(b l^{1/3})\) with an absolute implied constant. These are estimates on **amplitudes** at a Néel configuration, distinct from the squared ground coefficients. There is no assumption of a thermodynamic gap.

Use the physical weight space in the signed basis and let \(y\) be the unit positive ground vector at weight zero. Put \(H'=H_n-E_0(n)\) in these coordinates. Take the vector \(a\) with coefficients \(\prod_x \binom b{r_x}^{1/2}\) at site down occupations \(r_x\). This is the all-ones bra on strand words restricted to symmetrized vectors. It has norm \(2^{bn/2}\) and \(\langle a,y\rangle\ge1\) by positivity. In physical coordinates it is proportional to a product of alternating fully polarized spins on the first Cartesian axis. In the next formulas we may use its weight-zero component since the ket and all matrices preserve that weight.

## XXXVIII.1 A field estimate with product ends

For all \(u>0\) and real bond fields \(\beta_x\), let \(D=\sum_x\beta_x(S_x^z+S_{x+1}^z)\). Then
\[
   \frac{\langle a,e^{-u(H'-D)}y\rangle}{\langle a,y\rangle}
                     \le \exp\left(\frac u2\sum_x\beta_x^2\right).
                                                               \tag{XXXVIII.2}
\]
Here is the boundary detail of reflection positivity. Use the full \(a\) at both ends with \(e^{-T H'}a\) in place of \(y\). Subtract the quadratic cost in the exponent on the interval of length \(u\). The maximum of the resulting matrix element over the fields is attained at zero. Indeed repeat the maximizing argument in XXVIII.2 with these fields applied on that interval only. On the other interval take zero fields, and concatenate the two ordered-integral expansions before Cauchy–Schwarz. Through any pair of opposite bonds the two boundary products are time-reversed mirrors up to an overall phase, which cancels between ends. Thus the one-side expressions used instead of traces in that argument are matrix elements between the identical half-products, and their products with conjugates give exactly the reflected matrix elements with the two cut fields deleted. Interior fields are copied with sign reversed on the reflected half. All full matrix elements are nonnegative by the signed coordinates. Growth of the quadratic term at infinity and selection of a maximizer with the fewest nonzero fields give the same contradiction. As \(T\to\infty\), \(e^{-T H'}a\to y\langle y,a\rangle\) by simplicity, proving (XXXVIII.2).

## XXXVIII.2 A discrete interpolation

Write \(\delta=2|\sin(q/2)|\), \(f_x=\cos(qx)\), \(Y=\sum_x f_x S_x^z\). It suffices to consider \(0<\delta\le1/4\), since \(|p|\le1\) and \(p(0)=1\). Take
\[
       r=\delta^{-2/3},\qquad s=\frac r{r-1}\le2,\qquad u=r/b .
\]
We will show
\[
       \log\frac{\langle a,e^Y y\rangle}{\langle a,y\rangle}
                           \le .8\,bn\,\delta^{2/3}.           \tag{XXXVIII.3}
\]

For a positive integer \(h\) use a probability on weight-zero words \(z_0,\ldots,z_h\) in the site basis. Give them the product of \(a(z_0), y(z_h)\) and the consecutive entries of \(D_h=e^{-u H'/h}\), divided by \(\langle a,y\rangle\). The entries are nonnegative and \(D_h y=y\), so this normalizes exactly. For the diagonal values \(Y_j=Y(z_j)\),
\[
 Y_0=\frac1h\sum_{j=0}^{h-1}Y_j+
            \sum_{j=0}^{h-1}\frac{h-j-1}{h}(Y_j-Y_{j+1}).
\]
Apply Hölder to the two exponentials with powers \(s,r\), respectively.

For the first sum the log contribution tends as \(h\to\infty\) to
\[
       \frac1s\log\frac{\langle a,\exp(-uH'+sY)y\rangle}
                              {\langle a,y\rangle}
           \le \frac{s n}{16u\cos^2(q/2)}.
\]
The product limit is that of \((e^{sY/h}D_h)^h\), by the same fixed-matrix expansion as in XII. Apply (XXXVIII.2) at
\(\beta_x=(s/u)\cos(q(x+1/2))/(2\cos(q/2))\), using \(\sum_x\cos^2(q(x+1/2))=n/2\).

The second sum conjugates each \(D_h\) by \(e^{vY}\) with \(v=r(h-j-1)/h\). At every \(0\le v\le r\) the Hermitian part of \(-e^{vY}H'e^{-vY}\) has largest eigenvalue at most
\[
  S(S+1)\sum_x\big(\cosh(v(f_x-f_{x+1}))-1\big)
                \le .3\,S(S+1)n r^2\delta^2.                 \tag{XXXVIII.4}
\]
Indeed only the transverse exchanges change in the Hermitian part, each multiplied by the corresponding hyperbolic cosine, and their norms are bounded as in XXIV. Use \(H'\ge0,\ |v(f_x-f_{x+1})|\le r\delta\le1,\ \cosh z-1\le .6 z^2\) on this interval by the series, and \(\sum(f_x-f_{x+1})^2=n\delta^2/2\). For a generator whose Hermitian part is bounded above by \(c\), the exponential at time \(t\ge0\) has norm at most \(e^{ct}\) by differentiating a squared norm. Thus this second log contribution after Hölder is at most
\[
            \frac1r\left(\frac{bn}2\log 2+
                         .3\,u S(S+1)n r^2\delta^2\right),
\]
using the norm of \(a\) and the lower bound on the denominator. The sum of the two bounds divided by \(bn\delta^{2/3}\) is at most
\[
        2/(16(1-1/64))+(\log 2)/2+.3\cdot 3/4<.8
\]
since \(S(S+1)\le 3b^2/4\). This proves (XXXVIII.3).

## XXXVIII.3 Passage to pair lengths

Under the probability with site weights \(a(z)y(z)/\langle a,y\rangle\), one may sample \(M\) of (XXXVII.1), then give each pair an independent equally likely orientation of its two \(z\) components \(+1/2,-1/2\). This is the all-ones strand contraction and every pair product has the same total coefficient sum. Therefore
\[
 \log\frac{\langle a,e^Y y\rangle}{\langle a,y\rangle}
   \ \ge\ \sum_{ij}P_{ij}\log\cosh((f_{x(i)}-f_{x(j)})/2)
   \ \ge\ \frac{bn}{24}(1-p(q)).
\]
The first inequality is concavity of the logarithm, the second uses \(\log\cosh z\ge z^2/3\) on \([-1,1]\), from \(\cosh z\ge1+z^2/2\) and \(\log(1+y)\ge y/(1+y)\). For the sum of squares use the reflection symmetry of \(P\), which gives the cosine eigenvalue \(p(q)\) from either sublattice, and \(\sum_x f_x^2=n/2\). Together with (XXXVIII.3) this proves the first estimate of (XXXVIII.1).

For \(d\ge3\) choose \(k=\lfloor n/(2d)\rfloor\), so \(\pi/(2d)\le q\le\pi/d\). The odd displacements in \([d/2,d]\) on one side include at least \(d/4\) sites. Their contributions to \(1-p(q)\) are at least \(bP(d)(1-\cos(\pi/4))\) per site by XXXVII.2. This gives the second bound, using \(80\pi^{2/3}/(1-\cos(\pi/4))<800\). The case \(d=1\) is immediate. Finally the number of site pairs at distance \(d\) straddling the interval is at most \(2\min(l,d)\). Multiply by \(b^2 P(d)\), sum and compare to the integrals of \(x^{-2/3}\) below \(l\) and \(l x^{-5/3}\) above \(l\).

**Numerical.** `diagnostics/boundary_tilt.py` checks the field inequality, the discrete split, tilted generator norms and scalar margins. `diagnostics/boundary_checks.py` tests a different approach via positivity of the spectral expansion of a correlation with a product on the left and a ground state on the right. Negative weights and negative log curvature occur numerically. Neither positivity nor log convexity is used here.

