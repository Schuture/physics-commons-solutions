# XXV. A trace estimate for a positive matrix with stable symbol

**Proved.** This begins a second argument, independent of the large-spin estimates. Our eventual goal here is an unconditional **one-length gap criterion** for the bilinear rings, and convergence even when no gap assumption is made. We need a quantitative version of the reduction to adjacent occupations in XIII.1 that controls trace sums. The setting is related to the relative spectral gap bound of [BG, Theorem 2, (7)] but here no radius strictly larger than one is required.

Let \(D\) be a real symmetric positive semidefinite matrix on words of \(m\ge1\) bits with nonnegative entries. Assume it preserves occupation (number of ones) and its symbol
\[
                     \sum_{A,B} D_{AB} x^A y^{B^c}
\]
is stable, with the convention of XIII.1. Write \(t_j=\operatorname{tr} D_j\) for its trace restricted to occupation \(j\), and \(\lambda_j=\|D_j\|\), setting these to zero on nonexistent slices. Then
\[
    \boxed{t_j-\lambda_j\le
                  6m\,t_j^{3/4}(t_{j-1}+t_{j+1})^{1/4}.}      \tag{XXV.1}
\]
This bound has a polynomial cost in the bit count, even for exponentially large matrices.

## XXV.1 A one-bit inequality

Write \(D^{(i)}\) for the submatrix fixing the first bit to \(i\) on both sides, \(i=0,1\). These two matrices satisfy the same conditions on \(m-1\) bits, by coefficient extraction. It suffices to show
\[
 \|D^{(0)}_j\|+\|D^{(1)}_{j-1}\|-\lambda_j
                 \le 6\,t_j^{3/4}(t_{j-1}+t_{j+1})^{1/4}.    \tag{XXV.2}
\]
In fact the analogous bound at successive fixed prefixes telescopes down to singleton blocks. At each depth the traces \(t_j\), adjusted for the prefix occupation, sum to the original \(t_j\) and likewise for both neighbors. Hölder proves (XXV.1).

The case \(t_j=0\) or \(j\) extreme is immediate. Otherwise we may take \(t_j=1\) by scaling. Put \(\epsilon=t_{j-1}+t_{j+1}\). We may also suppose \(D_j\) is strictly positive entrywise, taking a limit. To see this, on both sides multiply \(D\) by \(P_\delta\) and \(P_\delta^T\), respectively, where \(P_\delta\) is a fixed sufficiently large number of cycles through all pairs of bits of the gates \((1-\delta)1+\delta\,\mathrm{Swap}\), \(0<\delta<1/2\). These have stable symbol, since after removing a positive scalar each gate is the exponential of a multiple of the averaging projection minus the identity (equivalently its quadratic symbol has just one positive Hessian eigenvalue). For clarity, the symbol is the convex combination of \((x+u)(y+v)\) and \((x+v)(y+u)\), with Hessian eigenvalues \(2,0,-2\delta,-2(1-\delta)\). Every permutation has a word of length \(\le m\) in pair swaps, so \(m\) cycles suffice for strictly positive entries on each slice. The congruence preserves all the hypotheses and converges to \(D\) as \(\delta\downarrow0\).

Factor \(D_j=W^T W\), write \(W=(W_0,W_1)\) by the first bit in the input, and put \(X=W_0 W_0^T,\ Y=W_1 W_1^T\). Thus the three norms on the left of (XXV.2) are \(\|X\|,\|Y\|,\|X+Y\|\). For \(d>0\), choose a unit top vector \(r\) of \(X+dY\) and set
\[
  \lambda=\|X+dY\|,\quad p=r^TXr,\quad h=r^TYr,\quad
  z=\|(X-p)r\|^2,\quad
  u=W_0^Tr/\sqrt p,\quad v=W_1^Tr/\sqrt h .
\]
These choices are well-defined with \(p,h>0\), and \(u,v\) can be taken strictly positive. Indeed \((W_0,\sqrt d\, W_1)^Tr/\sqrt\lambda\) is a unit top vector of \(D_j\) tilted by \(\sqrt d\) on the bit-one rows and columns. Strict positivity and simplicity follow by taking absolute values as in XII.2. The one-dimensional top eigenspace of \(X+dY\) follows by the same correspondence. In particular \(p,h\) vary continuously, since every cluster point of top unit vectors remains a top vector, unique up to sign.

## XXV.2 Two-dimensional compression

The two vectors \(u,v\), viewed as multiaffine polynomials on the remaining \(m-1\) bits, have
\[
                          u(x)+s v(x)\quad\text{stable}.      \tag{XXV.3}
\]
Indeed the full tilt on every occupation has stable symbol by positive rescaling (on the complemented input use inverse rescaling and a positive scalar). Its normalized powers applied to a monomial on slice \(j\) converge to a nonzero multiple of the positive top vector on that slice, by positive semidefiniteness and simplicity. Stability follows by contraction and limits as in XIII.1. The top vector has components \(\sqrt{p/\lambda}\,u,\sqrt{dh/\lambda}\,v\). Rescale the first variable to obtain (XXV.3).

Use the isometry on one auxiliary bit taking 0 to \(v\) and 1 to \(u\). Its symbol is (XXV.3) and the symbol of its transpose is also stable, by complementing all variables, inverting and using reality (multiply by the full monomial). Compress \(D\) by this isometry on the remaining bits, keeping the first bit free. The resulting two-bit matrix is positive semidefinite, nonnegative, occupation preserving since the isometry shifts every occupation by \(j-1\), and stable by contraction. Write \(a,b'\) for the diagonal entries on \(01,10\) and \(c\) for the off-diagonal entry there. Let \(P,Q\) denote the entries on \(00,11\), at most \(t_{j-1},t_{j+1}\) respectively. Then by the minor in XIII.1,
\[
          0\le a b'-c^2\le 2\sqrt{P Q a b'}\le\epsilon ,
\]
using \(a,b'\le1\). On the other hand \((Y-h)r=-(X-p)r/d\), so
\[
 \begin{split}
 a&=p+z/p,\qquad b'=h+z/(d^2 h),\qquad
 c=\sqrt{ph}-z/(d\sqrt{ph}),\\
 a b'-c^2&=\frac{z(p+dh)^2}{d^2 p h}.
 \end{split}
\]
These follow by taking the inner products of \(W_0u=Xr/\sqrt p,\ W_1v=Yr/\sqrt h\). We have proved
\[
                  z\le d\epsilon/4,\qquad
                 \|(Y-h)r\|^2\le\epsilon/(4d).               \tag{XXV.4}
\]

## XXV.3 Following the top eigenspace

For \(0<d\le1\), \(p(d)\) is within \(\sqrt\epsilon/2\) of the spectrum of \(X\), by expansion in eigenvectors. It tends to \(\|X\|\) as \(d\downarrow0\), since \(p+dh=\|X+dY\|\) and \(h\le1\). Thus the entire interval from \(p(1)\) to \(\|X\|\) lies within that distance of the spectrum. If \(0<\epsilon\le1\) set \(a_0=\epsilon^{1/4}\). There are at most \(1/a_0\) eigenvalues \(\ge a_0\) since \(\operatorname{tr} X\le1\). The smaller eigenvalues cover length at most \(a_0+\sqrt\epsilon/2\) on the nonnegative line, and the others cover at most \(\sqrt\epsilon/a_0\). Hence \(\|X\|-p(1)\le3\epsilon^{1/4}\). The same bound holds at zero by the finiteness of the spectrum, and above one trivially. The second half of (XXV.4) on \(d\ge1\) gives \(\|Y\|-h(1)\le3\epsilon^{1/4}\) by the reciprocal parameter. Adding proves (XXV.2).

The numerical tests of the compression, variances and norm estimates are in `diagnostics/purity_checks.py`.
