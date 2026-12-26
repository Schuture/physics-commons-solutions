# Sparsity of the frequencies that can reverse a wave

**Proved.** In particular, on the separable scalar class of [Theorem 3](NOTES.md), suppose on **each of two axes** the occupied positive frequencies in \([.7,2.1]\) are contained in a list of at most \(N\) points. Use mid-gap units. There is no restriction on either axis outside this interval, nor on the third axis. Then
\[
                         w\le 10^{26}(1+N)^2\delta^4 Y^2,
                  \qquad Y=\log(2/\delta),\quad 0<\delta\le1/2 .     \tag{R58}
\]
Thus, for instance, \(N\le\delta^{-1+\alpha}\) for \(0<\alpha<1\) gives a **strict power improvement** over the square bound, even with arbitrary slow frequencies. For a lower example of order \(\delta^2/Y\) on three axes, at least two axes must each have order \(\delta^{-1}Y^{-3/2}\) or more distinct frequencies in the specified interval, in the sense of a positive lower constant for small \(\delta\). The estimate also holds in scalar 2D. Below we allow clusters, error in squared mean, and tests using sums of more than one frequency.

The proof counts deep gaps on the line jointly in energy and momentum. Keeping both propagation directions and eliminating all other momenta exactly gives nonlinear self-adjoint matrices. Their two-variable integral can still be bounded using orthogonality on a larger space. When summing over energy intervals, each interaction path that changes direction has a step between opposite signs. Counting just this step saves a factor equal to the number of intervals. The dependence on \(N\) in (R58) uses this saving. The proof uses the method of [SECTORS §S.1](SECTORS.md), with the changes below, and the elementary residual tests of [NOTES §2](NOTES.md). All mathematical statements through §5 are **proved**.

## 1. The estimate on one axis

**Theorem 58.** Let \(U\) be any real periodic function on the line with \(|U|\le1\), and put
\[
 d(E)=\operatorname{dist}(E,\sigma(-\partial^2-\delta U)),\quad
 I=[.2,.8],\qquad 10^4\delta\le s\le10^{-4},\quad 0<t\le\delta.
\]
Let \(\mathcal Q\) be its Fourier support, with 0 adjoined, and \(\mathcal Q_r\) all sums of at most \(r\) elements of \(\mathcal Q\), with \(r\ge1\) integral. For \(E\in I\) require
\[
                 \operatorname{dist}(2\sqrt E,\mathcal Q_r)>70s.
\]
Call this set \(G\). Then
\[
     t\,|\{E\in G:d(E)>t\}|
      \le 10^{11}\log^2(3/t)\delta^2 (2\delta/s)^{2r}.              \tag{R59}
\]
For \(r=1\), one may replace \(\mathcal Q_1\) in defining \(G\) by **any** subset \(\mathcal A\) of it if one replaces \((2\delta/s)^2\) by
\[
           (2\delta/s)^2+\beta^2,\qquad
           \beta^2=\sum_{q\in[.7,2.1]\setminus\mathcal A}
                                       |\widehat U(q)|^2 .         \tag{R60}
\]
The measure in (R59) is ordinary Lebesgue measure in energy. A distance to the empty set means infinity.

Use consecutive bins with centres \(c=.4+js\) in \([.4,1]\), assigning each \(E\in I\) to a nearest centre to \(\sqrt E\), breaking ties in order. Thus \(|\sqrt E-c|\le s/2\). Call a bin relevant if it contains some \(E\in G\). For such a bin no point of the set tested in defining \(G\) is within \(64s\) of \(2c\).

For \(k\) in one reciprocal interval, use labels \(p\in k+\Gamma^*\), where \(\Gamma\) is the line period lattice. Keep the two finite sets
\[
   P_+:\ |p-c|\le32s,\qquad P_-:\ |p+c|\le32s
\]
and denote their union by \(P\), their complement by \(O\). We use the same letters for coordinate projections and their ranges. In these coordinates \(U_{ij}\) denotes the block of multiplication with entries \(\widehat U(p-p')\). Consider the affine operator for \(|x|\le s,\ |y|\le2s\),
\[
                  H=\operatorname{diag}(p^2-c^2+2px-y)-\delta U .
\]
This is the full additive fibre shifted to momentum \(k+x\) and energy \(E=c^2+y+x^2\). All energies assigned to this bin and \(|x|\le s\) give points of this rectangle. Below we use measure \(dk\) on a reciprocal interval without normalization. Its integral of a sum over translated labels is the integral over the line.

The exterior inverse \(R_O=H_{OO}^{-1}\) exists throughout the rectangle. Write the effective matrix as
\[
   S=H_{PP}-\delta^2 U_{PO} R_O U_{OP}
              =\begin{pmatrix}D_+&B\\ B^*&D_-\end{pmatrix},\qquad
                 L=P+\delta R_O U_{OP} .
\]
Here \(P\) in \(L\) denotes insertion of the inner vector. We have \(P L=I,\ HL=P S,\ S=L^* H L\). In particular \(L^* H' L=S'\) on differentiating with respect to either parameter, since \(L'\) is exterior. The vectors \(L u\) belong to the full free operator domain, as follows from the equation for the exterior inverse and boundedness of \(U\).

Here and in the proof use power series in \(x/s,y/(2s)\), and bound their sums of coefficient norms, writing a subscript \(\Sigma\) for that bound in operator norm (or in Hilbert–Schmidt norm where indicated). Products obey the usual convolution bound. For the free exterior inverse \(R_0\), expand about \(p^2-c^2\). On the exterior
\[
 \frac{2(|p|+1)s}{|p^2-c^2|}\le\frac{2}{32}\frac{|p|+1}{|p|+c}<.23,
 \qquad \|R_0\|_\Sigma\le .11/s,\qquad
          \|p R_0\|_\Sigma\le .05/s .
\]
For the norm claims, sum the two separate suprema \(2s/32s\) and \(2s/(.4\cdot32s)\) in the geometric ratio, then use prefactors \(1/(.4\cdot32s)\) and \(1/(32s)\). The factor \(p\) is the diagonal multiplier. Now \(R_O=R_0\sum_{j\ge0}(\delta U_{OO}R_0)^j\), so
\[
  \|R_O\|_\Sigma\le .12/s,\quad
  \|p R_O\|_\Sigma\le .06/s,\qquad
  \|O L\|_\Sigma+\|p O L\|_\Sigma\le\delta/s.                       \tag{R61}
\]
These convergences hold on a slightly larger rectangle. The differentiations above hold in the graph norm as well, since \(p^2 R_0\) has finite coefficient sum by the same estimates.

If \(d(E)>t\), \(S\) has no eigenvalue in \([-t,t]\) for any \(k,x\) with \(y=E-c^2-x^2\) in the rectangle. Indeed a unit eigenvector would lift by \(L\) to a vector with residual at most \(t\) and norm at least one. Truncate it first in the free graph norm and apply the cell cutoff in NOTES §2 to the additive operator. This implication uses no error in energy.

## 2. A joint average after elimination

Let \(\phi(u)=\mathbf1_{|u|\le1}/(|u|+t)\). All eigenvalues of \(D_\pm\) on the rectangle have modulus below 1 by (R61), the shell width and \(c\le1\). For any matrix \(C(x,y)\) from \(P_-\) to \(P_+\) with sum of Hilbert–Schmidt coefficient norms \(b_C\), we claim
\[
    \int_{-s}^s\!\int_{-2s}^{2s}
      \|\phi(D_+)^{1/2} C(x,y)\phi(D_-)^{1/2}\|_{\rm HS}^2\,dy\,dx
                        \le 8\log^2(3/t)\, b_C^2 .                 \tag{R62}
\]

It suffices to prove this for a constant matrix. For each monomial multiply by its bounded scalar factor, then use the integral \(L^2\) triangle inequality. As in SECTORS S.1, begin with simple spectra off null sets. Add arbitrarily small constant Hermitian perturbations on the two separate inner blocks if necessary. This leaves the formulas for \(L\) unchanged, with the same perturbations in \(H\) and \(D_\pm\). The discriminants are now real analytic and can be made nonzero at the origin. Their zero sets have measure zero, for example by first using the one-dimensional isolated zero property at \(x=0\) in \(y\) and then on almost every horizontal line. Empty matrices contribute zero.

Take fixed eigenvalue targets \(u,v\) in the two blocks. Consider a finite list of distinct parameter preimages with simple eigenvalues at the targets. Write \(f_i,g_i\) for their respective unit eigenvectors and set
\[
        z_i=f_i\otimes\bar g_i,\qquad
        h_i=L_i f_i\otimes\overline{L_i g_i},\qquad
        \Delta=2(p\otimes I-I\otimes p) .
\]
Here \(L_i\) is evaluated at that preimage and applied to vectors inserted in the appropriate inner block. Take \(Z,H_1\) to be the matrices with columns \(z_i,h_i\). Restricted to \(P_+\otimes\overline{P_-}\), \(\Delta\) is at least \(1.5 I\) and at most \(5 I\). On the full space it has both signs.

For the matrix \(H_1^*\Delta H_1\), all off-diagonal entries vanish. Indeed \(L_i f_i\) solves the restriction of \(H\) to \(P_+\oplus O\) with right side \(u P_+ L_i f_i\), and likewise \(L_i g_i\) in \(P_-\oplus O\) with \(v\). Subtract the two equations at indices \(i,j\) after cross pairing in each space. Each row of pairings with \(2p,-I\) annihilates the difference of the two parameter vectors. Conjugate the second row and take the determinant, giving zero. On the diagonal the entry is the negative of the eigenvalue Jacobian determinant by \(S'=L^*H'L\). The minus sign arises because the energy coefficient is \(-I\).

We justify control of the exterior despite the indefinite full \(\Delta\). Decompose the columns of \(H_1\) in the four tensor sectors given by inner or exterior on each side. The inner-inner columns give \(Z\). Each other sector matrix has norm at most \(2(\delta/s)\|Z\|\), also after applying either \(p\otimes I\) or \(I\otimes p\). Indeed expand \(L\) on each factor by (R61). A fixed tensor coefficient acts on \(Z\) from the left and the products of scalar monomials give a diagonal contraction on the right, even though every column uses its own parameter. On inner factors \(\|pP\|\le2\). The sectors are mutually orthogonal and reduce \(\Delta\). Consequently
\[
      \|H_1^*\Delta H_1-Z^*\Delta Z\|
                       \le48(\delta/s)^2\|Z\|^2<.1\|Z\|^2           \tag{R63}
\]
for a nonempty list. In particular using one column shows the diagonal entries \(J_i\) are positive and at least 1. These are the absolute Jacobians. Now use (R63) with every column multiplied by \(J_i^{-1/2}\), which is valid by the identical expansion with rescaled \(Z\). The full Gram matrix is then the identity. Thus \(\|Z\operatorname{diag}(J_i^{-1/2})\|^2\le 1/(1.5-.1)<1\).

This proves \(\sum_i|\langle f_i,C g_i\rangle|^2/J_i\le\|C\|_{\rm HS}^2\) for the fixed targets and constant matrix, by acting with the adjoint of the last matrix on the vector of entries. The same bound holds summing all simple preimages by taking finite subsets. The nonvanishing Jacobian permits the local changes of variable as in S.1, using countably many local inverse sets and taking successive differences. Integration in the targets costs at most \(\|\phi\|_1^2\le4\log^2(3/t)\). Finally let the constant perturbations go to zero by finite matrix continuity, since all spectra of interest stay inside \((-1,1)\). This proves (R62).

## 3. Charging a change of sign on each path

Write \(b_B\) for the coefficient sum for \(B\) as in (R62), depending on \(k,c\). We claim
\[
   \left(\sum_{c\ \mathrm{relevant}}\int b_B^2\,dk\right)^{1/2}
         \le 200\sqrt s\,\delta\left(\beta+(2\delta/s)^r\right),     \tag{R64}
\]
using \(\beta=0\) except in (R60).

The expansion of \(B\) consists of the direct term \(-\delta U_{+-}\) and, for \(n\ge1\), terms
\[
          -\delta^{n+1} U_{+O} R_0 (U_{OO}R_0)^{n-1}U_{O-} .
\]
In a relevant bin, products with \(n+1\le r\) vanish, since connecting the two inner sets would require a sum within \(64s\) of \(2c\). In (R60) the direct term may remain but only with the coefficients in the definition of \(\beta\), since \(2c\pm64s\) are in \([.7,2.1]\). These support statements can be checked after inserting finite cutoffs on intermediate momenta and passing to a strong limit.

For each of the \(n\) intermediate positions specify a sign and a dyadic scale \(L=32s\,2^j,\ j\ge1\), where
\[
                L/2<\big||p|-c\big|\le L .
\]
Assign zero the positive sign. The terminal inner positions have scales \(32s\). At any intermediate position the inverse has coefficient sum at most \(8/L\), by the proof of (R61) with prefactor \(2/(.4L)\). Scales and signs just insert projections on the diagonal inverses.

Moving from the positive inner end to the negative inner end in the matrix indices, choose the first change of sign. At its two incident positions, of scales \(L_1,L_2\), take the Hilbert–Schmidt norm of the corresponding block of \(U\), and operator norm at all other occurrences. For any fixed transfer \(q=p-p'\) at this change, \(p\) is within \(L_1\) of \(c\), \(p'\) within \(L_2\) of \(-c\). Necessarily \(|q-2c|\le L_1+L_2\), so the number of possible bins is at most \(5\max(L_1,L_2)/s\). In each such bin unfolding \(k\) puts \(p\) in a set of length at most \(2\min(L_1,L_2)\). Summing the squared entries therefore costs at most
\[
                      (10L_1 L_2/s)\sum_q|\widehat U(q)|^2
                                 \le 10L_1L_2/s .
\]
For the direct term in (R60) replace the last power bound 1 by \(\beta^2\).

Use the triangle inequality in the sum of coefficient norms and then in the outer \(L^2(k,c)\). The square root of the displayed cost is \(32\sqrt{10s}\) times the two factors \(2^{j/2}\) at the incident positions, where inner indices mean \(j=0\). We may charge this factor at **all** intermediate positions. The sum over the two signs and scales of each inverse, with this charge, costs
\[
                 \sum_{j\ge1}\frac{16}{32s}2^{-j/2}<2/s .
\]
This proves absolute convergence of the bounds, and gives for \(n\ge r\) a total at most \(32\sqrt{10s}\,\delta\sum_{n\ge r}(2\delta/s)^n\). Projection decompositions converge to the original inverses since the operator norm estimates are summable. Adding the direct term when applicable proves (R64).

## 4. Integrated crossing count

Write \(D=D_+\oplus D_-\) and \(X=(|D|+t)^{-1/2}(S-D)(|D|+t)^{-1/2}\). At any \(E\) in the set on the left of (R59), \(S\) avoids \([-t,t]\). Then
\[
                N_D(-t/3,t/3)\le8\|X\|_{\rm HS}^2 .                \tag{R65}
\]
This is the argument of SECTORS S.6 with a single rank cut. Congruence of \(S\mp t\) by \((|D|+t)^{-1/2}\) preserves inertia. Discard the part of \(X\) with absolute eigenvalues above \(1/2\), of rank at most \(4\|X\|_{\rm HS}^2\). Each negative or nonpositive count changes by at most this rank by intersecting subspaces with the kernel of the discarded part. The remaining perturbation has norm at most \(1/2\). Testing on the eigenspaces of \(D\) below \(t/3\) for the minus shift and above \(-t/3\) for the plus shift proves (R65) since the original shifted counts agree.

For every \(E\) assigned to \(c\), at \(y=E-c^2-x^2\), the count integrated over \(k\) and \(-s\le x\le s\) is at least \(ts/100\). Indeed on \(D_+\) the derivative along this curve is the restriction of \(L^*2(p+x)L\), between \(.6 I\) and \(3 I\) by (R61). The ordered eigenvalues thus have these secant bounds by the finite variational principle. At \(x=-s\) all modes \(p\in P_+\) with \(p\le\sqrt E+s/4\) span a subspace strictly below \(-t/3\), since \(p-s\le\sqrt E-3s/4\) and the perturbation of the diagonal has norm at most \(\delta+.12\delta^2/s\). At \(x=s\) the modes with \(p\ge\sqrt E-s/4\) span one strictly above \(t/3\). Thus at least the number of modes with \(|p-\sqrt E|\le s/4\) cross the whole interval. Each contributes length at least \(2t/9\), and integrating their number over \(k\) gives \(s/2\).

Finally integrate (R65) in \(E,x,k\), summed over bins, with unit Jacobian from \(E\) to \(y\). For the upper bound extend to the whole rectangle of each relevant bin. Use (R62) on the two orientations and (R64), obtaining
\[
   \frac{ts}{100}\,|\{E\in G:d(E)>t\}|
       \le 8\cdot2\cdot 8\log^2(3/t)\,200^2s\,\delta^2
                      \big(\beta+(2\delta/s)^r\big)^2 .
\]
The coefficient after using the two-square inequality and cancelling \(s/100\) is less than \(10^{11}\). This proves Theorem 58.

## 5. Consequence for separable media

**Theorem 59.** In scalar 2D or 3D use a separable profile as in [Theorem 3](NOTES.md), in mid-gap units. Select two axes. For each of their one-dimensional profiles take \(G_i\) as in Theorem 58 with common \(s,r\) satisfying its conditions. In the error variant (R60) take \(\beta\) the larger of the two errors. Assume
\[
                   |I\setminus G_i|\le .1\quad(i=1,2).
\]
With \(\beta=0\) outside the error variant, one has
\[
            w\le 1.6\cdot10^{16}(r+1)^2Y^2\delta^2
                            \left(\beta^2+(2\delta/s)^{2r}\right).   \tag{R66}
\]
If using an approximating separable \(V_0\) in place of \(V\), impose these hypotheses in the units of the actual gap and add \(4\delta\|V-V_0\|_\infty\).

Shift constants so all summands have modulus at most one, as in ENERGY E.2. This does not alter the relevant frequency sets since zero is adjoined. In dimension three take the bottom \(e_3\in[-\delta,\delta]\) of the third additive spectrum, using the free lower bound and cut-off constants. In 2D put \(e_3=0\). Set \(S_0=1-e_3\) and take
\[
                t=2\cdot10^{15}(r+1)^2Y^2\delta^2
                            \left(\beta^2+(2\delta/s)^{2r}\right).
\]
If \(t>\delta\) use \(w\le4\delta\). Otherwise \(\log(3/t)\le4(r+1)Y\) since \(t\ge\delta^{2r+2}\). By (R59) on each axis the set of energies in \(G_i\) at distance above \(t\) has measure below .001. For \(E\in[.3,.7]\) both \(E,S_0-E\) lie in \(I\). The combined exclusions have measure at most .202, leaving a choice with both distances at most \(t\). Products of approximate eigenvectors as in NOTES §5 give additive distance at most \(2t\) at energy 1. Apply (4) there, including the possible profile error, proving (R66).

For (R58) take \(s=10^{-4}/(1+N),\ r=1\). The complement of each \(G_i\) has length at most \(140s N<.1\), since \(2\sqrt E\) has derivative at least one and all relevant frequencies are in the stated range. If \(\delta\le10^{-4}s\), (R66) gives (R58) with the displayed constant. Indeed \(1.6\cdot10^{16}\cdot4\cdot4\cdot10^8=2.56\cdot10^{25}\). For larger \(\delta\), (R58) follows immediately from Theorem 3, since \((1+N)\delta>10^{-8}\). The same argument allows \(N\) intervals of radius \(s\) covering the occupied frequencies in the indicated range, with \(142sN\) for the excluded length.

## 6. Tests and limitations

**Numerical.** [line_windows.py](scripts/line_windows.py) solves a test with six simple joint preimages, including three exterior indices, with maximum discrepancy below \(2\cdot10^{-11}\) in the determinant orthogonality and Jacobian test. The squared frame estimate, off-diagonal correction, lifting and inertia bounds were checked. Two-variable quadrature using 32 and 80 points in each variable gave ratios about .285 and .284 to the bound with the actual energy integral of the weight. The largest sampled ratio for the integrated window count to \(10L_1L_2/s\) was .2. The script also tests the inverse series constants, crossing margins and multistep parameter choices. See the energy and separation checks in NOTES §6 and [EVOLUTION](EVOLUTION.md) for products of spectral points. These finite tests do not assert a gap.

**Limitation.** The obstruction loses effectiveness once most reversals in the relevant energy interval can be achieved to accuracy of order \(\delta\) by single transfers. Neither the possible necessity of finer coverage nor the sharp number of occupied modes needed for the near-square lower bound follows from this proof.
