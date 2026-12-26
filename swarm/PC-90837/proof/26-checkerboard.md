# XXVI. A finite checkerboard with a stable spatial symbol

**Proved.** Here we construct the matrices to which XXV applies in the space direction. This is a second transfer construction. The one in XII suffices for the large-spin proof and the forward doubling argument. Here we need additional information on the sector traces. For the idea of exchanging twists and symmetry insertions compare [Gr, (16) and Fig. 1]. Both the time and space comparisons below concern **finite matrices**.

## XXVI.1 The gates in time

Keep \(S\) fixed, \(b=2S\). Use even \(n\), and \(J\) pairs of layers in time with duration \(\tau\) per pair. The rotation on the closing bond will be about \(z\). Denote this Hamiltonian by \(H_{n,\phi}\), so \(H_{n,0}=H_n\). On every bond take the gate
\[
       U_e(\tau)=e^{-\tau b^2/4}\,
        \Pi\left(\bigotimes_{a=1}^b(1+c B_{a,a})\right)\Pi
               \big|_{\rm sym},\qquad c=b\tau/2,              \tag{XXVI.1}
\]
where \(B_{a,a}=2\Pi_{\rm singlet}\) between the two strands of the same index \(a\), and \(\Pi\) projects symmetrically at both sites. Use the physical spin basis. On the closing bond conjugate by \(e^{-i\phi S^z_0}\), placing its adjoint on the left. A rotation on any other bond can likewise be put at its second endpoint. The gates intertwine changes of local frame. More explicitly, each untwisted gate commutes with a simultaneous proper rotation of its two sites, so conjugating by the product of \(z\)-rotations, adjoint on the left, adds the difference of endpoint angles to the angle on each bond. They are periodic in each bond angle with period \(2\pi\) by conjugation.

Each gate is positive definite at \(\tau\ge0\) and is the identity at zero. Its derivative at zero is minus the indicated bond interaction. Indeed \(B=\tfrac12-2\mathbf s_i\cdot\mathbf s_j\) for the individual spin-\(1/2\) operators \(\mathbf s\), and \(\Pi\mathbf s_i\Pi\) restricts to \(\mathbf S_x/b\) at its site. Thus the scalar in (XXVI.1) cancels the scalar term in the derivative. Put \(A\) equal to the product on bonds starting at even sites, and \(B_o\) to the product on bonds starting at odd sites, using the prescribed angles. In this section write
\[
 \begin{split}
 L_{n,\phi}(\tau)&=-\tau^{-1}\log(A^{1/2} B_o A^{1/2}),\\
 Z^J(n,T;\phi)&=\operatorname{tr}(A B_o)^J
                  =\operatorname{Tr}\exp[-T L_{n,\phi}(\tau)],
                 \qquad T=J\tau .                            \tag{XXVI.2}
 \end{split}
\]
Use positive square roots and the self-adjoint logarithm. In the first equation define \(L_{n,\phi}(0)=H_{n,\phi}\). The \(T\) used here is inverse temperature.

## XXVI.2 Turning the network

For every \(J,\tau>0\) there is a **single** real symmetric positive semidefinite nonnegative matrix \(K\) on \(m=2Jb\) bits, independent of \(n,\phi\), preserving occupation and with stable symbol, such that
\[
    Z^J(n,T;\phi)=\sum_{j=0}^m e^{i\phi(j-m/2)}
                           \operatorname{tr}(K^{n/2})_j .     \tag{XXVI.3}
\]
The displayed traces restrict to occupation \(j\).

To verify this, in the time contraction use all strand words in the Marshall basis. Thus each \(B_{a,a}\) becomes \(\psi\psi^T\), \(\psi=|01\rangle+|10\rangle\), and the on-site symmetrizers are unchanged. Each intermediate physical space may be replaced by the full strand space because of the projections in (XXVI.1). On a single pair, for output bits \(a',b'\) and input bits \(d',e'\), group the entry into a new matrix with row \((a',1-d')\) and column \((1-b',e')\). The identity term becomes \(\psi\psi^T\) in the new grouping. The term with \(c\) becomes \(c\) times the identity. Therefore the realigned matrix for one pair is
\[
 R=\psi\psi^T+c\,1,\qquad
 R^{1/2}=\sqrt c\,1+
                   \tfrac12(\sqrt{c+2}-\sqrt c)\psi\psi^T .
\]
Both matrices are nonnegative, occupation preserving and stable in symbol, by the same two-bit computation as in XIII.1. The symmetrizers on the two words at one site become row or column symmetrizers on the two groups of \(b\) bits. Complementing all bits of one group does not change its symmetrizer. Thus an untwisted realigned gate including the scalar has form \(C C^T\), with
\[
        C=e^{-\tau b^2/8}\,(\Pi_b\otimes\Pi_b)
                              (R^{1/2})^{\otimes b}
\]
using paired strands, where \(\Pi_b\) is one group symmetrizer. This matrix and its transpose also have stable symbol and the same positivity and occupation properties.

For the wiring, index layers by \(l\bmod 2J\), the gates in layer \(l\) starting at sites of parity \(l\). Use the \(b\) bits at the cut after each such layer as coordinate group \(l\) of the space transfer. The row of a gate groups its left endpoint's output and complemented input in groups \(l,l-1\) respectively. The column uses the right endpoint's complemented output and input in \(l,l-1\). This matches the row of the next spatial step, since at that endpoint the complementary layers are active, so after layer \(l\) the same bits enter layer \(l+1\), and before layer \(l\) they exit layer \(l-1\). Layers of a fixed parity cover the \(2J\) groups once. Thus the transfer alternates \(E E^T,F F^T\) where \(E,F\) are products of the \(C\)'s in these two groupings. Products with disjoint indices or contracted by ordinary matrix multiplication preserve the asserted symbol properties. Relabelling groups on both sides does so as well.

The rotation on the last bond introduces \(e^{i\phi(e'-b')}\) per right-endpoint strand, using the output and input from above. The phase depends only on the two total site occupations and commutes through the symmetrizers. Its exponent in units of \(\phi\) is the number of ones in the corresponding column minus \(b\), per gate. It therefore gives the factor in (XXVI.3) at the spatial trace, commuting with every matrix just used. Now cyclically move one factor at the trace to obtain
\(K=E^T F F^T E\).
This proves (XXVI.3), including positive semidefiniteness. In particular
\[
 \begin{split}
 \epsilon&=1-\int_0^{2\pi}
      \frac{ Z^J(n,T;\phi)}{Z^J(n,T;0)}\,\frac{d\phi}{2\pi}
      =\frac{\sum_{j\ne m/2}\operatorname{tr}(K^{n/2})_j}
                   {\operatorname{tr}K^{n/2}}\in[0,1],\\
 1-\frac{\|K^{n/2}\|}{\operatorname{tr}K^{n/2}}
     &\le\epsilon+6m\,\epsilon^{1/4}.                         \tag{XXVI.4}
 \end{split}
\]
For the second line apply (XXV.1) to \(K^{n/2}\) at \(m/2\), and bound the full norm below by the sector norm. If the last right side is \(o(1)\) as sizes vary, then
\[
 2\log Z^J(n,T;0)-\log Z^J(2n,T;0)=o(1)                      \tag{XXVI.5}
\]
by the lower bound \(\operatorname{tr}K^n\ge\|K^{n/2}\|^2\) and the upper bound \(\operatorname{tr}K^n\le(\operatorname{tr}K^{n/2})^2\). The numerical tests are in `diagnostics/checkerboard_checks.py`.

