# XXXIII. The first two levels at any nontrivial flux

**Proved.** Here is an all-spin statement for an even ring of any size \(n\ge4\). It is independent of the asymptotic argument. Use \(b=2S,\ M=nb=2N\), \(x=0,\ldots,n-1\), and
\[
 K=\sum_x J_x\,\mathbf S_x\cdot R_y(\alpha_x)\mathbf S_{x+1},
 \qquad J_x>0,\qquad \phi=\sum_x\alpha_x .
\]
Let \(D_0\le D_1\le D_2\) be the first three eigenvalues with multiplicities. If \(\phi\ne0\bmod 2\pi\), then

* \(D_1<D_2\),
* the real two-dimensional space at \(D_0,D_1\) is killed by \(\sum_x S_x^y\), and every nonzero real vector in it is in the **interior** of the real stable locus of XIX.1,
* in the uniform case \(J_x=J,\ \alpha_x=\phi/n\), translation has signs \(+1,-1\) with one real line of each sign on that plane.

In particular on \(0<\phi<2\pi\) in the uniform case the full gap is the absolute difference of two real analytic branches, the lowest energies in the two translation sectors. Indeed in each sector this level is simple, and analytic by the resolvent integral on a local isolating circle. This result allows a crossing **between** the two branches. It sharpens the conclusions at \(\phi=\pi\) in XXIII, including removing the exceptions to (XXIII.5). We will also prove a result for the zero-flux plane associated to XXI.

## XXXIII.1 Real product zeros

Use the same signed strand basis and definition of admissibility as XIX. For a real admissible vector \(v\) use physical spinors to set
\[
 f(t)=\big\langle {\rm N\acute eel}\big|
            \prod_i \exp(-i s_{x(i)}t_i\sigma_i^y)\big|v\big\rangle ,
 \qquad s_x=(-1)^x,
\]
with an independent coordinate \(t_i\) for each strand. The local bras are \((\cos t_i,-\sin t_i)\) and \((-\sin t_j,\cos t_j)\) for even and odd sites respectively. Thus the signed variables are \(\tan t_i\) and \(-\cot t_j\). All upper arguments give a nonzero value. At any real zero, the first nonzero homogeneous term \(P\) of degree \(r\) is multiaffine with coefficients of one weak sign, and has the forbidden-pair property of XIX.2 on the union of the supports of its monomials. We call strands in this union used. The zero has the same order \(r\) on the diagonal line through it, varying all the angles equally. These facts follow exactly as in XIX.2, now with \(\partial_i^2 f=-f\).

Assume first that \(v\) is a physical eigenvector of \(K\) or belongs to a real orbit \(v(h)=e^{-hK}v\) admissible for both signs of sufficiently small \(h\). In particular any nonzero physical image at strictly positive heat time from admissible data qualifies, by XIII.1 and the real rotations of XXIII.2.

**Proved local rule.** At a zero of order \(r\ge2\) call an adjacent strand pair active when the two bra spinors have nonzero pairing with the unnormalized singlet for its rotated bond, equivalently when they are not parallel after transport to a common frame along that bond. Inactive means zero pairing. For every active pair, no monomial of \(P\) contains both endpoints.

In fact the pairing is, up to sign, \(c_{ij}=\cos(t_i+t_j+\beta_{ij})\) for a fixed signed half-angle shift, with the even endpoint taken first. Use \(s_{ij}\) for the sine with the same argument. The rotated \(B_{ij}\) in the matrix element gives
\[
       c_{ij}^2(f-f_{ij})-c_{ij}s_{ij}(f_i+f_j),              \tag{XXXIII.1}
\]
where subscripts on \(f\) are angle derivatives. This follows by shifting one angle in (XXI.10). The sum with coefficients \(J_x\) represents a scalar minus \(2K\). For an eigenvector, the degree \(r-2\) term therefore gives \(\sum J_x c_{ij}^2\partial_i\partial_jP=0\) at the original angles for the coefficients \(c_{ij}\). For the orbit version use the contour integral of XXII.1 on the diagonal line \(t+u{\bf1}\). The derivative in \(h\) has no terms in \(u\) below degree \(r-2\) by (XXXIII.1). The vanishing residue there forces its degree \(r-2\) term to be zero, giving the same equation evaluated at \({\bf1}\). The common coefficient sign proves the local rule in either case.

Two ways of changing the angles will be useful. Expand about a real point using the exact basis
\[
        \prod_{i\in X}\sin\delta_i\prod_{i\notin X}\cos\delta_i ,
                 \qquad X\subseteq\{1,\ldots,M\}.
\]
The coefficient of this basis element is \(\partial_X f\) there, and the smallest size of a set with nonzero coefficient is the order of vanishing.

1. **Adding an unused strand.** If \(i\) is unused, change only its angle, by \(\delta\). All coefficients through degree \(r-1\) remain zero and no degree \(r\) coefficient uses \(i\). The remaining degree \(r\) coefficients are \(a_X\cos\delta+b_X\sin\delta\) with some \(a_X\ne0\). Whenever nonzero as a vector they have one weak sign by the leading form argument. Hence they are proportional as functions of \(\delta\), since two independent linear forms on the circle can have opposite signs. Choose a common zero. Now the order is exactly \(r+1\), since the derivative in \(i\) of each previously nonzero form is nonzero there. Every previously used strand remains used, and \(i\) is used too. This works also at \(r=1\). Iterating reaches full support.
2. **Moving a used pair.** Suppose there is full support at order \(r\ge2\) and \(i,j\) is an active pair. Change just these two angles by small increments with tangents \(x,y\). Every coefficient with at most \(r-2\) outside indices vanishes identically in those increments by the local rule and the order assumption. In particular the new point has order at least \(r-1\). For sets of \(r-1\) outside indices, the coefficients, divided by the common product of the two cosines, are
\[
                        A_X x+B_X y+C_X xy .
\]
There is a nonzero \(A_X\) and a nonzero \(B_{X'}\) because both endpoints are used. For all small \(x,y\) the expressions have a common weak sign. By scaling to zero their linear parts have this property too and so are proportional. Choose one expression with both \(A,B\ne0\). Along \(y=-Ax/(B+Cx)\) it changes sign across the curve, so all others must vanish on that curve. Hence the order stays at least \(r\). For small enough \(x\ne0\) it is exactly \(r\) with full support by persistence of a finite list of nonzero degree \(r\) coefficients. Both coordinates have moved. All previously active pairs remain active, and each formerly inactive pair incident to \(i\) or \(j\) becomes active.

Consequently at a multiple zero with full support **all** adjacent pairs must be inactive. Indeed if there were an active edge, the second procedure would allow activation of all edges in finitely many moves by connectivity. With all edges active, the forbidden-pair property of XIX.2 contradicts full support for a form of degree at least two.

When \(\phi\ne0\bmod 2\pi\), inactivity of all edges is impossible. Transport a real spinor line along the cycle, using one strand per site. Its return map is a real planar rotation through \(\pm\phi/2\) up to overall sign, with no invariant real line. Thus there are no multiple zeros, by the first procedure. Also every simple zero uses **every** strand, since even one unused strand would allow a multiple zero.

## XXXIII.2 Interior and spectral order

**Proved.** A real admissible vector with only simple real product zeros is interior in the real stable locus. For clarity define the real-linear functional on vectors
\[
              {\cal L}(v)=v_{\rm signed}(i,\ldots,i)\in\mathbb C .
\]
It is nonzero on every admissible vector. Multiplying \(f(t)\) by \(e^{i\sum t_i}\) yields a multiaffine polynomial \(p(z)\) in \(z_i=e^{2it_i}\), and \(p(0)\) is a fixed nonzero factor times \({\cal L}(v)\), by the two half-plane parametrizations above. For real \(t\) the function of \(u\)
\[
                         e^{iMu} f(t+u{\bf1})
\]
is a degree \(M\) polynomial in \(e^{2iu}\) with both endpoint coefficients nonzero by this observation and reality. Its roots lie on the circle by admissibility and conjugation, and are simple by the diagonal-line property. Thus every sufficiently small real perturbation of the vector retains \(M\) simple real zeros of \(f(t+u{\bf1})\) modulo \(\pi\), uniformly in real \(t\). Indeed the simple sign changes persist in a neighborhood of each \(t\) and vector, and the torus of \(t\)'s is compact.

It follows for the perturbed vector that \(p(z)\) has no zero with all radii \(|z_i|\) equal and strictly less than one. This implies nonvanishing on the entire open polydisk. Otherwise minimize the maximum radius among zeros and, at that minimum, maximize the number of coordinates attaining the maximum. The minimum is positive as \(p(0)\ne0\). If a coordinate is unsaturated, the restriction in that coordinate must vanish identically. Indeed a simple affine zero would persist in the smaller disk after a small shrinkage of all saturated coordinates. But identically zero allows increasing the number of saturated coordinates. This proves the assertion. The inverse fractional-linear changes give stability as required.

Consider a real eigenspace of \(K\) for nontrivial flux. Its admissible vectors are relatively closed in its punctured space by the nonzero stable limit property. They are also relatively open by XXXIII.1 and the preceding argument. Thus if the eigenspace contains one, all its nonzero real vectors qualify, using connectedness in dimensions at least two and sign symmetry in dimension one. Moreover one can adjoin **every** lower eigenspace. Indeed for an admissible eigenvector \(v\) of energy \(D\) and arbitrary real eigencomponents \(w_j\) of energies \(D_j<D\), the vector
\[
                   v+\sum_j e^{-h(D-D_j)}w_j
\]
is admissible for large enough positive \(h\) by interiority. Apply the heat times \(e^{hD}\), obtaining \(v+\sum_jw_j\). Passage to a limit includes the lower span by itself. On the resulting space \({\cal L}\) is injective over the reals, hence its dimension is at most two.

The ground eigenspace contains an admissible vector by applying heat to a basis word with nonzero ground projection and taking a scaled large-time limit. The word may be symmetrically projected at the start by XIII.1. If the ground level is simple, let \(v\) be its real unit vector. Rotate one strand by \(J=-i\sigma^y\), then symmetrically project at the sites. The result is stable or zero, orthogonal to \(v\) by skew symmetry and nonzero since its \({\cal L}\) value is \(\pm i{\cal L}(v)\) by direct multiplication. A scaled large-time limit now supplies an admissible eigenvector above the ground. The dimension bound forces this to be the simple second level. If the ground was degenerate the same bound already proves that its multiplicity is two. Every nonzero real vector in this plane is admissible also under the heat in either time direction, since the plane is invariant. Therefore XXXIII.1 and the interior assertion apply to every such vector.

Global \(y\)-rotations preserve the plane and leave \({\cal L}\) unchanged, since its physical test bras are \((1,\pm i)\) with equal counts of both signs. Injectivity gives the zero-charge conclusion. In the uniform case translation takes \({\cal L}\) to its conjugate, giving precisely the two signs.

**Proved strict inequalities.** For any real basis of the plane with amplitudes \(f,g\) and every real \(t\), 
\[
    W_i=f g_i-g f_i\ne0,\qquad
    f_i f_j-f f_{ij}>0\quad(i\ne j).                           \tag{XXXIII.2}
\]
Indeed a zero determinant would give a nonzero combination vanishing with derivative in \(i\) zero, impossible. All the \(W_i\) have the same sign, by the leading form of the vanishing combination at that point, and this sign is constant by continuity. The second expression is independent of the angles \(t_i,t_j\) by \(\partial_i^2 f=\partial_j^2 f=-f\). Choose \(t_i\) at a zero of \(f\) with all other angles fixed. The two first derivatives have strictly equal sign. In particular along the uniform variation of XXIII.4 the sum of the \(W_i\)'s proves (XXIII.5) for all real \(u\).


## XXXIII.3 Untwisted classification and strict interlacing

**Proved.** At zero twist let \(F,G_\pm,H\) be as in XXI and \(R=G_- -G_+\). Use their real product amplitudes in the notation of XXXIII.1.

* For \(F\), at any real configuration and for \(r\ge2\), a zero has order at least \(r\) **if and only if** at least \(N+r\) physical bra spinors are parallel as real lines. If no more than \(N\) are parallel, any zero is simple and uses all strands.
* For the plane of \(F,R\), if no more than \(N\) are parallel then every nonzero real combination has only a simple zero with all strands used whenever it vanishes there.
* For the polynomials of (XXI.6) at \(q\ne0,\pi\bmod 2\pi\), every root of \(P_q\) is simple and carries **strictly positive** mass in (XXI.7). The roots of \(Q_q\) strictly interlace those of \(P_q\) on the circle.

To prove this, observe that \(G_+/F\) is strictly lower half-plane valued for upper arguments, by complementation, inversion and XXI.1. Hence \(R/F\) is strictly upper, and every nonzero combination on this plane is admissible. It stays so for the heat of either sign. If the initial zero is multiple, or is simple with an unused strand, add unused strands by XXXIII.1 until there is full support. The resulting multiple zero requires **all** spinors parallel. The order there is exactly \(N\) for \(F\), since one needs exactly \(N\) reversals in that common axis in a nonzero singlet coefficient, and the derivatives evaluate all these coefficients up to signs. For a combination with nonzero \(R\) component it is exactly \(N-1\). Indeed \(S^y_{\rm tot} R=0\) by the spin-one ladder in XXI.1, so we may take the common real direction to be up along \(z\) by a rotation around \(y\). The \(G_+\) component has \(N-1\) down strands with some nonzero coefficient and there is no lower degree.

If the starting order was \(r\), reaching order \(r'\) took \(r'-r\) changes of single angles. Thus at least \(2N-r'+r\) spinors were originally parallel. This proves the claimed necessities. For the converse for \(F\), fewer than \(r\) reversals among \(N+r\) parallel strands leave more than \(N\) still parallel, forcing zero overlap by the singlet property.

Now take \(t_i=s_{x(i)}qx(i)/2+t\). On either sublattice stepping two sites changes the physical spinor line by angle \(q\) up to sign convention, which is nontrivial modulo \(\pi\). No line occurs on more than half the strands of either sublattice. Thus the preceding regularity applies at every \(t\). The amplitudes of \(F,R\) equal, respectively,
\[
  2^{-N}e^{i\pi kS-iMt}P_q(e^{4it}),\qquad
  2^{-N}e^{i\pi kS-iMt}(\pm i)Q_q(e^{4it}).
\]
The first is XXI.4. The second uses the same common \(x\)-rotation, since \(S^x_{\rm tot} R=-H,\ S^x_{\rm tot} H=-R\) by XXI.1. Every linear combination has simple zeros along this line and the two functions have no common zero, since their values and first derivatives would otherwise admit a common vanishing linear combination. Thus the representation (XXI.7) has a pole with positive mass at each root. Strict interlacing follows directly, since on the circle the imaginary part of the kernel sum decreases strictly from \(+\infty\) to \(-\infty\) between successive poles, by differentiation of the cotangents. The exceptional cases \(P_0,P_\pi\) are exactly as stated at the end of XXI.

**Numerical.** See `diagnostics/strict_twist.py`, `diagnostics/root_balance.py` and `diagnostics/weights_checks.py`. The tests include the two translation signs, zero charge, the determinant on real configurations, adding an unused strand, and the winding polynomials. They do not test a uniform lower bound as \(n\) grows.

