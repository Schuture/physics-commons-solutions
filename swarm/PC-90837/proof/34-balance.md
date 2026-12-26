# XXXIV. Pair identities at the roots of a winding amplitude

**Proved.** Work in XXXIII.3 with \(q=2\pi k/n\ne0,\pi\bmod 2\pi\). Write \(f(t_1,\ldots,t_M)\) for the amplitude of the ground vector, and \(F(t)=f((s_{x(i)} qx(i)/2+t)_i)\) in this section only. Let \(t_1^*,\ldots,t_M^*\) be the simple roots of \(F\) modulo \(\pi\), using one period and real representatives. For each pair \(i\ne j\) of strands **there are unit complex numbers** \(v^{ij}_1,\ldots,v^{ij}_M\) of sum zero giving
\[
 \frac{f_{ij}}{f_i}(t_\ell^*)
  =\frac2M\sum_{a\ne\ell}d^{ij}_{\ell a}\cot(t_\ell^*-t_a^*),
 \qquad d^{ij}_{\ell a}=1-\Re(v^{ij}_\ell\overline{v^{ij}_a}).
                                                               \tag{XXXIV.1}
\]
All multivariate derivatives are evaluated on the indicated line. The coefficients are symmetric in \(\ell,a\), lie in \([0,2]\), and each row sums to \(M\). The Hamiltonian imposes
\[
 \sum_{i\sim j}\left[
           c_{ij}^2\frac{f_{ij}}{f_i}+2c_{ij}s_{ij}
                           \right](t_\ell^*)=0,               \tag{XXXIV.2}
\]
summing over adjacent strand pairs counted once with \(i\) even. Here \(c_{ij},s_{ij}\) are cosine and sine at \(2t\pm q/2\) with the sign given by the displacement from \(j\) to \(i\), up to a common change of both trigonometric signs on the wrap.

Indeed \(f_i=F'/M\) for every strand on the line. This follows by the transitivity argument in XXIII.4 without any closing rotation. Translation by two, reversal \(x\mapsto n-1-x\) followed by negation of angles, and strand permutations act up to a sign on the amplitude with independent offsets, by singlet invariance and scalar action of the lattice symmetries. The sign is always positive since the uniform specialization is not identically zero. Now (XXXIV.2) follows from (XXXIII.1) and the ground equation at the root.

For (XXXIV.1), form
\[
                   \Delta_{ij}=f_i f_j-f f_{ij}.
\]
This is nonnegative at every real configuration by the two-variable test in XIX.2, applied after changing the two offsets to their tangents (or by the co-sign test at a zero as in XXXIII.2). It is independent of the two angles. Hence on the line it is a real trigonometric polynomial with even frequencies of absolute value at most \(2(M-2)\). Its value at each root is \(F'(t_\ell^*)^2/M^2\). We can write \(\Delta_{ij}(t)=|A(t)|^2\) with \(A=e^{-i(M-2)t}p(e^{2it})\) and \(p\) of degree at most \(M-2\). In fact, with \(h\) the largest Laurent exponent in \(z=e^{2it}\), multiply the Laurent polynomial by \(z^h\). Its nonzero roots pair into conjugate reciprocals, with roots on the circle of even multiplicity by nonnegativity. Taking one of each pair gives a degree \(h\) polynomial whose squared modulus agrees on the circle up to a positive constant, which can be absorbed into the square.

The rational function \(A/F\) of \(z\) vanishes at 0 and infinity since \(F\) has both extreme frequencies \(\pm M\). Its residues in the angle coordinate are \(v_\ell/M\) with \(|v_\ell|=1\) by the values of \(\Delta_{ij}\) above. Subtracting \(\frac1M\sum_\ell v_\ell\cot(t-t_\ell^*)\) leaves a constant by cancellation at all poles. Evaluation at the two ends \(z=0,\infty\) shows the constant and \(\sum_\ell v_\ell\) both vanish. Likewise \(F'/F=\sum_\ell\cot(t-t_\ell^*)\), by the sine factorization of \(F\). On the real axis off the roots,
\[
             \frac{f_{ij}}{F}
             =\left(\frac{F'}{M F}\right)^2
                         -\left|\frac A F\right|^2 .
\]
Comparing coefficients of \((t-t_\ell^*)^{-1}\) gives (XXXIV.1).

**Numerical.** `diagnostics/root_balance.py` checks the first derivatives, the angular identities for both types of neighboring pair, and the energy equation off the poles. Some spectral factors have nearly multiple roots, hence reconstruction errors larger than the energy residuals. The phase choices in (XXXIV.1) need not be unique.

**Open estimate.** Equations (XXXIV.1)–(XXXIV.2) concern the locations of the roots. I have no bound on the joint distribution of locations and masses in (XXI.8) strong enough to give a positive lower bound for every fixed integer spin.


## XXXIV.1 An identity at the centre of a winding and a failed positivity test

**Proved.** Assume \(bk\) is even and \(q\ne 0,\pi\bmod 2\pi\), so \(f\ne0\) at \(t=0\) on the displayed line. Put \(D=-\nabla^2\log|f|\) in the individual strand angles there. Then
\[
 \begin{split}
  D_{ii}&=1,\qquad D_{ij}>0\ (i\ne j),\\
  D\big((-1)^{x(i)}\big)_i&=0,\qquad
  D\big(e^{iqx(i)}\big)_i=2\big(e^{iqx(i)}\big)_i,\\
  D_{ij}&=\frac{P(1)+\sin^2(q/2)}{\cos^2(q/2)}
                                      \qquad(i\sim j).
 \end{split}
\]
Here \(P(1)\) is the one-pair coefficient of XXXVII. The first derivatives vanish since they are equal and the uniform specialization is even at that point by (XXI.6) and reciprocity. Hence the diagonal entries are 1 and off-diagonals strictly positive by the order classification of XXXIII.3 and the two-variable argument for (XXXIII.2).

In detail, originally strictly fewer than \(N\) spinors are parallel to any line. Indeed on either sublattice the successive lines have step \(q\) up to sign modulo \(\pi\). If it has order at least three, use the resulting count on both sublattices. If the order is two, the lines from the two sublattices are disjoint since \(q\) times an odd integer cannot equal \(\pi\bmod 2\pi\). Varying one angle \(i\) alone to make \(f=0\) thus still gives at most \(N\) parallel spinors. All derivatives there have the same strict sign, and the two-angle determinant is independent of the angle changed.

The first null vector is the infinitesimal common rotation. To see the second eigenvalue, write the real spinor on each strand as \((\cos u_i,\sin u_i)\) with \(u_i=-s_{x(i)}t_i+(1-s_{x(i)})\pi/4\). Simultaneous infinitesimal multiplication by a traceless real symmetric matrix \(A\) leaves the contraction with the singlet unchanged by the spin generators. The resulting identity divided by \(f\) is
\[
     \sum_i [w_i^T A w_i + (w_i^T A w_i^\perp)
                                     \partial_{u_i}\log|f|]=0 ,
\]
where \(w_i\) is that spinor as a column and \(w_i^\perp\) its derivative. Differentiate at the point with vanishing gradient. Since the derivative of the first term is \(2w_i^T A w_i^\perp\), the negative log Hessian in \(u\) has eigenvector with entries \(w_i^T A w_i^\perp\) and eigenvalue 2. Transform back to \(t\), using diagonal and off-diagonal \(A\) to obtain the two real Fourier modes. Finally use (XXXIII.1) and the ground eigenvalue at that point and at the untwisted Néel point. Neighboring edges have identical \(D_{ij}\) by translation and reflection, so \(\cos^2(q/2)(1+D_{ij})=1+P(1)\).

**Refuted.** These angular Hessians need not be positive semidefinite, even for the first winding at integer spin. At \(n=4,\ k=1\), \(D_{ij}=1+2P(1)>1\) at neighbors while the diagonal is 1. The \(2\times2\) principal minor is negative. The same obstruction works at all the indicated windings with \(\cos q\le0\). **Numerical.** `diagnostics/winding_ward.py` checks the identities and explores the Fourier eigenvalues after grouping strands into sites.

