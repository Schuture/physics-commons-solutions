# Slowly modulated planar and axial media with small squared-mean errors

**Theorem 32 (proved).** Use the units and conventions of [NOTES.md](NOTES.md), in either three-dimensional problem. Take \(0<\delta\le1/2\) and an arbitrary unit vector \(e\). Write
\[
 \begin{split}
 Y&=\log(2/\delta),\quad h=(10^4Y)^{-1},\quad A=10^5/h=10^9Y,\\
 q_z&=q\cdot e,\qquad q^\flat=q-q_z e,\qquad
 Z^2=\sum_{\substack{|q|\le 3\\ |q_z|>h,\ |q^\flat|>h}} |v_q|^2 .
 \end{split}
\]
Then
\[
                w\le A^{200}Y^{100}\big(\delta^2+\delta^{3/2} Z\big).
                                                                  \tag{E32}
\]
Thus the square upper bound up to logarithms holds if the squared power outside the union of a slab and a tube, at frequencies of length at most three, is \(O(\delta)\). All power in the slab and the tube is unrestricted. In particular these two components can be a planar structure and a perpendicular one-dimensional structure, both modulated by functions in all variables with bandwidth \(h\), with arbitrary additional error of root mean square at most \(K\sqrt\delta\) on the same period cell. More generally only the support and power condition on the **total** profile is used. All conclusions allow the axis, period cell and profiles to depend on the contrast and the putative gap. The result also gives a bound involving the size of a long axis of an arbitrary linear deformation of an interface pattern. See [SKEW.md](SKEW.md).

**Idea.** Test the gap on a belt with both axial and planar momentum of order one. On the free sphere each transfer in the slab or tube changes the squared axial momentum by very little. After logarithmically many steps one is still inside a wider belt. There the transfers close to a diameter must be among the exceptional ones. These exceptional transfers can jump anywhere, including into a region where the interaction estimate in Theorem 11 loses a power. To handle them we make a single correction using the *free* radial energy on the output side. The correction is made only at the end of the iteration. Thus no estimate on how the wave propagates after such a jump is needed. All arguments in §§1–4 are **proved**.

## 1. The belt

We use the angular estimates of [CURVED.md](CURVED.md) C.1–C.7 and their dependencies, and adapt the short iteration in [PATCH.md](PATCH.md) J.2. Suppose (E32) fails. Take
\[
  t=w/256,\quad b=h^2/1000,\quad l=A^{-12},\quad r=10\delta,
                      \quad N=\lceil4Y\rceil .
\]
By \(w\le4\delta\) this implies \(\delta<4 A^{-200},\ Y>100,\ \delta^2<t\le\delta/64\). As in C.1 and J.2, retain the shell \(\big||p|^2-1\big|\le b,\ p\in k+\Gamma^*\), where \(k\) is in a reciprocal cell \(\mathcal B\). Integrate with
\[
      \mathcal A=\mathbb E_{\rm rot}\,\mathbb E_{|s|\le l}
                         \int_{\mathcal B}dk\,r^{-3}\int_{|y|\le r}dy .
\]
Here the first two expectations are rotation of the angular partition and a uniform shift on the ball. The weights \(r^{-3}\) on the last integral have total mass \(4\pi/3\). Set
\[
  F_p^0=|p+s|^2-1,\qquad H=F^0+2(p+s)\cdot y-\delta\mathcal V(s),
        \qquad D=H_{\rm cells},\qquad R=(|D|+t)^{-1/2}.
\]
Scalar momentum functions represent diagonal matrices. The potential is compressed into the shell in the frames at \(p+s\) for Maxwell, and the cell operation drops transfers between different angular cells of C.2. These cells are on unshifted directions, each of chordal diameter at most \(2 A^{-2}\). In particular the sign and orientation of \(e\) are independent of the rotation. We have
\[
                      \|Hv\|\ge 4t\|v\|,\qquad \|H-F^0\|\le30\delta .
                                                                  \tag{E33}
\]
The first is the same exterior and frame comparison as M.1 of [MULTISCALE.md](MULTISCALE.md), now with \(4t=w/64\), and the second uses \(|p+s|\le1.01\).

Give a label \(p\) the value \(g(p)=(p\cdot e)^2\). Let \(P_0\) select whole cells containing a label of value in \([.36,.44]\), and \(P\) whole cells containing a label of value in \([.2,.6]\). Empty cells are irrelevant. On one cell, differences of \(g\) are at most \(2b+5A^{-2}<h/10\). This follows by writing \(g(p)=|p|^2 g(\widehat p)\) and using the diameter bound. In particular all labels in \(P\) have values in \([.19,.61]\). The integrated number of reference states there satisfies
\[
        \mathcal A\,\operatorname{tr}P_0\mathbf1_{|D|<t/3}
                              \ \ge\ 10^{-6}t .                      \tag{E34}
\]
Indeed apply (S4) of [SECTORS.md](SECTORS.md) in the selected cells just as in J.2. The count of contributing labels includes every one with \(\big||p+s|^2-1\big|\le\delta\) and \(.61\le\widehat{p+s}\cdot e\le.65\), by \(l+\delta<10^{-4}\) and the shell condition. Unfolding in \(k\), this includes a fraction \(.04/2\) of the corresponding full radial shell. The per-cell crossing estimate of (S4) counts these labels regardless of the remaining labels in the cells.

Split the potential entries in \(\mathcal V(s)\) according to the transfer \(q=p-p'\). Let \(U\) retain just the exceptional transfers \(|q_z|>h,\ |q^\flat|>h\). Necessarily \(|q|\le3\), and every such transfer crosses cells since two labels in the same cell have distance at most \(2b+3A^{-2}<h\). Define
\[
            H_1=H+\delta U,\qquad X=R(H_1-D)R.
\]
No bound on \(\|U\|\) uniform in the lattice will be used. For every remaining transfer, the absolute change of \(g\) is at most \(3h\). For \(|q_z|\le h\) use a difference of squares. For \(|q^\flat|\le h\) use \(g(p)=|p|^2-|p^\flat|^2\) to bound it by \(2b+2.02h\). Moreover **none** of the remaining transfers with both labels in \(P\) have \(\big||q|-2\big|<h\). In fact then
\[
 |p+p'|^2=2|p|^2+2|p'|^2-|q|^2\le4b+4h .
\]
The two components of \(q=2p-(p+p')\) must satisfy \(|q_z|,|q^\flat|>.7\), by the bounds on \(g\).

Consequently
\[
        \mathcal A n(P X P)\le A^{62}Y^{80}\delta^2,\qquad
                 n(B)=\sum_j\min(1,\sigma_j(B)^2).                  \tag{E35}
\]
For \(0<|q|<h\) the matrix before the compression is precisely the slow interaction of C.7, with integrated \(n\) at most \(A^{60}Y^{80}\delta^2\). For the fast part we can delete the entire annulus of radius \(h\) about length 2 before compression. Apply (C3) with only the remaining selected transfers away from length 2, costing at most \(A^{12}Y^6\delta^2\) in integrated squared Hilbert–Schmidt norm, as in J.3. Restriction of the selected entries here depends on \(q\) only. Compression by \(P\) cannot increase singular values, and \(n(B+C)\le2n(B)+2n(C)\) by (M8). This proves (E35).

## 2. A radial weight on the output

Set \(Q=\delta/(|F^0|+\delta)\). We claim
\[
                     \mathcal A\|\delta Q U R\|_{\rm HS}^2
                               \le A^{10}Y^6\delta^3 Z^2 .          \tag{E36}
\]
Here the uncompressed output can lie anywhere in the shell. For each fixed \(s\) use the radial sets \(\Pi_L\) for \(|F^0|\) of S.3, starting at \(L=\delta\), then \(L=2\delta,4\delta,\ldots\) to cover the retained labels. We need at most \(4Y\) of them. At fixed \(s\), use (S5) for the average in \(y\) and (S7) for the label volume. These hold with \(p+s\) in place of \(p\), as in M.1 and (C3). Explicitly,
\[
 \left\|\Pi_J\left(r^{-3}\int_{|y|\le r} R^2\,dy\right)\Pi_J\right\|
                 \le A^4Y/J,\quad
          \int_{\mathcal B}\|\Pi_L U\Pi_J\|_{\rm HS}^2 dk
                 \le (4\pi/h)L J Z^2 .
\]
The second estimate uses \(|q|\ge h\), also at tangency. The projections are fixed in \(y\). Taking \(\|Q\Pi_L\|\le2\delta/L\), we obtain
\[
   \mathcal A\|\delta Q\Pi_L U\Pi_J R\|_{\rm HS}^2
       \le(16\pi/h) A^4 Y \frac{\delta^4}{L} Z^2 .
\]
Now \(L\ge\delta\), so summing by the triangle inequality over both labels proves (E36). It is the extra factor of \(\delta\) in (E36) that permits squared-mean errors of order \(\delta\).

## 3. A local count with exceptional transfers

For \(a>0\) write \(r_a(B)\) for the number of singular values greater than \(a\). We prove
\[
 \operatorname{tr}P_0\mathbf1_{|D|<t/3}
      \le(N+1)\left[r_{1/16}(P X P)
                         +r_{\sqrt t/1000}(\delta Q U R P)\right]. \tag{E37}
\]
At fixed parameters set \(E=\mathbf1_{|D|<t}\), \(T=\mathbf1_{|D|\ge t} (|D|+t)/D\), zero on \(E\). We have \(\|T\|\le2\). Starting with \(f_0\) in the space on the left, take
\[
                         f_{j+1}=-T X f_j .
\]
These operations preserve the support within \(P\) through step \(N+1\). Indeed a step moves across at most one remaining transfer and within the two endpoint cells. Even counting up to \(5h\) per step and starting with an extra \(h/10\), the total change is below .01, since \(N=\lceil4Y\rceil\). Thus \(Xf_j=P X P f_j\) for \(0\le j\le N\). This is a statement about the matrix entries, independent of any norm estimates.

For \(0\le j\le N\), impose on each \(f_j\) orthogonality to both sets of right singular vectors counted in (E37). The total codimension on \(f_0\) is at most the right side there. If (E37) fails there is therefore such a unit \(f_0\). We have
\[
 \|X f_j\|\le \|f_j\|/16,\quad
 \|\delta Q U R f_j\|\le\sqrt t\,\|f_j\|/1000,\quad
 \|f_j\|\le8^{-j}.
\]
Set \(v=R\sum_{j=0}^N f_j\). The first component \(R f_0\) is orthogonal to all later ones, so \(\|v\|\ge\sqrt{3/(4t)}\). As in (J5), \(DRT=R^{-1}(I-E)\) gives
\[
 H_1 v=D R f_0+R^{-1}E X\sum_{j=0}^{N-1} f_j+R^{-1}X f_N .
\]
Using \(\|R^{-1}\|\le2,\ \|R^{-1}E\|\le\sqrt{2t},\ 8^{-N}<\delta<\sqrt t\), the norm is less than \(\sqrt t\). The second set of constraints gives
\[
                          \|\delta Q U v\|\le\sqrt t/800 .
\]

## 4. Correction and conclusion

Use the diagonal matrix \(J=\mathbf1_{|F^0|>\delta}/F^0\), zero on the other labels. Pointwise \(|I-F^0J|\le2Q,\ \delta |J|\le2Q\). Form
\[
         v_*=v+\delta J U v,\qquad
         H v_*=H_1 v-\delta(I-F^0J)U v+\delta(H-F^0) J U v .
\]
Crucially \(H-F^0\) uses the original bounded potential. It follows that
\[
   \|v_*-v\|\le2\|\delta Q U v\|/\delta,\qquad
   \|H v_*-H_1 v\|\le62\|\delta Q U v\| .
\]
Thus \(\|v_*\|\ge .8/\sqrt t\) by \(t\le\delta/64\), and \(\|H v_*\|<1.1\sqrt t\). This contradicts (E33), proving (E37).

The two counts in (E37) are bounded by \(256 n(P X P)\) and \(10^6\|\delta Q U R\|_{\rm HS}^2/t\). Integrate, use (E34)–(E36) and \(N+1\le6Y\) to obtain
\[
                   t\le A^{70}Y^{82}
                                  \big(\delta^2+\delta^3 Z^2/t\big).
\]
Under failure of (E32) one has \(t\ge\delta^{3/2} Z\), whence this inequality contradicts \(w=256t\) and the same failure assumption. This proves Theorem 32.

## 5. Checks and limits

**Numerical.** [slab_escape.py](scripts/slab_escape.py) checks drift, exclusion of near-diameter transfers in the belt, radial weights, the summed volume estimate, the constrained recurrence and the output correction. The tests use enlarged displacements and finite matrices. In the four path calculations, with 24 or 28 steps and with and without a large singular value from the exceptional transfers, the corrected residual divided by \(t\) times the norm of the corrected vector was below .153. See [output](output/slab_escape.txt). The underlying angular and radial tests are in C.8 of CURVED.md and S.7 of SECTORS.md.

**Limit.** When there are many transfers moving both axial and transverse momentum, (E36) can give only the power \(3/2\) in the width bound. Repeating the free correction without further control of those transfers would require estimates in the very region the belt argument avoids.
