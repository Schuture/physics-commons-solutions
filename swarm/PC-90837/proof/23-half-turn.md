# XXIII. The parity splitting for a ring closed with a half-turn

**Proved.** This finite result is independent of the asymptotic comparison. Use a **spatial** half-turn on an even ring, as distinct from the insertion in the trace in XIII. Denote the Hamiltonian with \(\mathbf S_{n-1}\cdot R_y(\pi)\mathbf S_0\) on the closing bond by \(K\). Use \(b=2S,\ N=nb/2\), the down occupation \(d_x=S-S^z_x\) and \(d=\sum_x d_x\). Let \(e_p\) be the lowest level of \(K\) in parity \(d=p\bmod 2,\ p=0,1\). These levels exist since the closing bond changes \(d\) only by \(0,\pm2\). Then

* each \(e_p\) is simple within its sector, with vector killed by \(Y=\sum_x S_x^y\),
* the first two levels of \(K\), **with multiplicity**, are \(e_0,e_1\) in some order. In particular its full spacing is \(|e_0-e_1|\),
* for half-odd-integer spin \(e_0=e_1\). For integer spin with a doubling seed (XX.1), on each even \(n\ge n_0\) we have
\[
         e_{1-p}-e_p\ge(\log 2)/(2t_0),
                   \qquad p=S\bmod 2 .                       \tag{XXIII.1}
\]
Thus (XXIII.1) applies for all sufficiently large integer spins at the sizes specified by XII. We do not prove an ordering at every spin and size. Below we also give a test that distinguishes the two eigenvectors at *any* integer spin and even size.

## XXIII.1 The two real vectors

Use first the Marshall sign \((-1)^{\sum_{x\ {\rm even}}d_x}\) as in XIX. In that basis the regular one-unit transfers have negative matrix elements. The closing bond has diagonal \(-S^z_{n-1} S^z_0\) and positive double-creation and double-annihilation matrix elements, since its physical transverse part is \(-(S^+_{n-1}S^+_0+S^-_{n-1}S^-_0)/2\). Make the additional diagonal basis change \(i^d\), which on a fixed parity is real up to an overall phase. This makes every move negative. At fixed \(d\) regular bonds already connect all configurations by XII.2. For \(d\ge2\) one can put a unit at both ends and then annihilate, since the remaining \(d-2\) units fit into the remaining capacity. This connects each parity completely. Simplicity and strict positivity after the two changes follow as in XII.2. In just the real Marshall basis take the two vectors \(f_p\) to have coefficient signs \((-1)^{(d-p)/2}\).

The operator \(Y^2\) commutes with parity and with \(K\), so both vectors are eigenvectors of \(Y^2\). Pair strands into singlets across consecutive sites. Use alternating counts \(b-k,k,b-k,k,\ldots\) of pairs on the bonds with \(k\) on the closing bond, and rotate one end of every closing singlet through \(\pi\) about \(y\). Project symmetrically at each site. The product is killed by \(Y\) since each pair is, and the projections commute with \(Y\). In the Marshall basis the ordinary pairs have one down spin with common coefficient sign. Each closing pair is, up to overall sign, \(00-11\), the two bits denoting its down occupation. Thus in the resulting parity \(N-k\bmod 2\) the signs agree with those of \(f_p\) up to one overall sign. There is no cancellation under projection, and the overlap is nonzero. Use \(k=0,1\) to cover both parities. Consequently both \(f_p\) are killed by \(Y\).

## XXIII.2 An inequality for two parity blocks

In the real Marshall basis, the symmetrically embedded heat \(D\) of \(K\) has stable symbol for all positive times as in XIII.1. For the closing bond simply conjugate each strand heat by the single-strand real rotation about \(y\), which preserves stability of the symbol on the corresponding output variable and on the complemented input variable. For the latter the same real fractional-linear argument as in XIX.1 applies, since reversing the two basis labels on both sides of a planar rotation preserves determinant one. This argument also works for rotations through angles other than \(\pi\).

Keep two strands free and fix all outside occupations identically in input and output as in XIII.1. In the ordered odd pair states \(10,01\) write the block entries as \(A,B\) on the diagonal and \(C\) off diagonal. In the even pair states \(00,11\) use \(P,Q,R\) analogously. Here \(C\ge0,\ R\le0\) by the phases in XXIII.1. This sign convention persists on symmetrically embedded words, and the diagonal entries are strictly positive. The stable polynomial on the two free strands is
\[
   A xv+B yu+C(xu+yv)+Puv+Qxy+R(1+xyuv).
\]
We claim
\[
 \begin{split}
 |\sqrt{AB}-\sqrt{PQ}| &\le C-R,\\
 \max(AB-C^2,PQ-R^2)&\le 4\sqrt{ABPQ}.                       \tag{XXIII.2}
 \end{split}
\]
Use \(u=-a r,\ v=a,\ r=\sqrt{A/B},\ a^2 r=\sqrt{Q/P}\). For real \(u,v\) the two-variable test in \(x,y\) gives
\[
  (Av+Cu)(Bu+Cv)\ \ge\ (Puv+R)(Q+Ruv).
\]
The left side is \(-a^2r(\sqrt{AB}-C)^2\) and the right side \(-a^2r(\sqrt{PQ}-R)^2\). Positivity of the heat gives \(C\le\sqrt{AB},\ -R\le\sqrt{PQ}\). For the other direction replace \(y,v\) by \(-1/y,-1/v\) and multiply by \(-yv\), preserving stability and sending the six entries to \(Q,P,-R,B,A,-C\), respectively. This proves the first bound. Thus \(\sqrt{AB}-C\le2\sqrt{PQ}\) and \(\sqrt{PQ}+R\le2\sqrt{AB}\), which proves the second.

The graph of fixed-parity words under arbitrary two-bit toggles is connected. For the sector \(p\) choose a pair of such words where the ratio of the embedded second vector to the first differs. As in XIII.1 the corresponding principal minor at time \(t\) is at least \(\eta\exp[-t(e_p+e_{p,2})]\) for some \(\eta>0\), where \(e_{p,2}\) is the second level in that sector. By (XXIII.2) it is at most \(4\exp[-t(e_p+e_{1-p})]\) by bounding each diagonal by the corresponding heat norm. Thus \(e_{p,2}\ge e_{1-p}\) for both parities. This proves the assertion on the full spacing.

## XXIII.3 Translation

Let \(T\) move each site one step forward, through the closing bond from \(n-1\) to 0, and \(T'=e^{-i\pi S^y_0}T\). This commutes with \(K\) by moving the twist and rotating the spin at site 0. It changes the parity by \(b\bmod 2\) since the rotation sends a basis vector of occupation \(j\) to \((-1)^j\) times that of occupation \(b-j\). Thus for half-odd-integer spin the two levels coincide.

For integer spin the additional sign of the Marshall change under translation is \((-1)^d\), unchanged by complementing at site 0. The change of the \(i^d\) factor under that complement is \(i^{b-2j}=(-1)^{S+j}\). Hence after these changes \(T'\) is a permutation times \((-1)^{p+S}\) in parity \(p\). By strict positivity its eigenvalue on \(f_p\) is
\[
                         (-1)^{p+S}.                          \tag{XXIII.3}
\]
To deduce (XXIII.1) vary the closing twist continuously from 0 to \(\pi\). By (XX.6) the ground level stays simple along the path with the asserted gap bound. The ground vector has \(Y=0\), since this conserved discrete charge is zero at the start and the ground projector varies continuously. Continuity follows, for example, by integrating the resolvent on a small isolating circle locally along the path. At twist \(\phi\) the translation \(e^{+i\phi S^y_0}T\) still commutes with the Hamiltonian, and its \(n\)-th power on the ground state is 1 by the charge. Its ground eigenvalue is therefore constant. At the start it is \(+1\) by the Marshall sign and \(N\) even. Now (XXIII.3) and the spacing formula prove (XXIII.1).

## XXIII.4 A test with coherent states

**Proved.** Take \(q=(2k+1)\pi/n\), and write
\[
  a_p(u)=\langle {\rm N\acute eel}|
             \prod_x e^{-i(qx+s_x u)S^y_x}| f_p\rangle ,
                    \quad s_x=(-1)^x ,
\]
in physical notation, with up at even sites in the bra. At integer spin the test is
\[
 \begin{array}{ll}
 a_p(0)\ne0,\quad a'_p(0)=0  & (p=S\bmod 2),\\
 a_p(0)=0,\quad a'_p(0)\ne0  & (p\ne S\bmod 2).
 \end{array}                                                  \tag{XXIII.4}
\]
Indeed \(f_p\) is admissible by extracting one column in its own parity from the heat of XXIII.2 and taking the normalized large-time limit. In the overlap, pass \(T'\) from the ket to the bra. This translates the angles, with the wrap contributing \(\pi-nq\), a multiple of \(2\pi\), which acts trivially at integer spin. Discard a common rotation by \(Y=0\). Translation of the bra reverses the Néel pattern, which is a common half-turn about \(y\) up to \((-1)^N=1\). Thus \(a_p(-u)=(-1)^{p+S}a_p(u)\). For independent strand variables \(v_i\) in place of the common \(u\), the same symmetry permutes the variables while negating them. Simplicity at any zero at 0 follows by XXI.4 with the closing bond also included. On that bond the cosine squared of (XXI.10) is computed with the additional \(\pi\) in the physical angle at site 0, hence at zero is again \(\cos^2(q/2)\ne0\). This proves (XXIII.4).

We give a stronger statement about the two functions at arbitrary spin parity. For any \(u\) with both \(\cos(q/2+u)\) and \(\cos(q/2-u)\) nonzero,
\[
                    a_0 a'_1-a_1 a'_0\ne0 .                  \tag{XXIII.5}
\]
First, every real nonzero linear combination of \(f_0,f_1\) is admissible. Start with \(f_0\) and apply \(1+cJ\) to one strand, where \(J=-i\sigma^y\) on that strand in physical notation. This is a scalar times a rotation for any real \(c\). The flipped part has nonzero projection on \(f_1\). In fact after the Marshall and \(i^d\) phases, the two off-diagonal entries of \(J\) have the same nonzero phase, so there is no cancellation by positivity. Apply the symmetrized heat for time \(t\) and choose \(c\) a real multiple of \(e^{t(e_1-e_0)}\). The parity limits as in XXI.1 give every combination with a nonzero \(f_0\) coefficient, and \(f_1\) itself is already admissible. These combinations remain admissible under evolution for **either** sign of time since they stay in this real span.

For transitivity in the \(v_i\)'s at a general uniform \(u\), use \(T'^2\) and reflection \(x\mapsto n-1-x\). The first is a symmetry within each parity. As above it acts in the overlap by translating the variables by two up to an overall sign, including any signs from \(2\pi\) rotations. The reflection also preserves \(K\) and each parity. It negates \(s_x\) and sends \(qx\) to \(q(n-1)-qx\). Drop the common angular shift as before and use the common rotation by \(\pi\) around \(z\), which negates all \(y\)-angles and acts by a scalar sign at fixed parity and on the bra. Reversal of the Néel pattern again contributes just a common rotation and sign. Thus reflection acts by permuting the \(v_i\)'s up to a sign. In each case that sign for the whole overlap must be \(+\), since by XIX.1 its uniform specialization at a strictly upper argument is nonzero. The same symmetries therefore apply to every combination. Together with strand permutations they give transitivity.

Any zero at the stated \(u\) of a nonzero combination of the two vectors is simple on this uniform line. Use XXII.1, now with the heat varying in the indicated real span, and (XXI.10). On all bonds the required mixed derivatives have nonzero prefactors by the cosine conditions. Transitivity and the leading-polynomial argument of XIX.2 apply exactly as before. A zero determinant in (XXIII.5) would give a nonzero combination violating this simplicity. In particular the functions have no common zero there. The tests in `diagnostics/seam_sector_checks.py` include both (XXIII.2) and the determinant in (XXIII.5).

