# Testing just one angular patch

**Theorem 17 (proved).** In either 3D problem use the variables in [NOTES.md](NOTES.md). Fix \(0<\delta\le1/2,\ 0<\alpha\le .01,\ Y=\log(2/\delta)\) and set
\[
  \beta=\alpha/(10^4Y),\quad h=10^{-12}\beta^2,\quad
  b=h^2/1000,\quad A=10^5/h,\quad B=A^{100000}.
\]
For unit directions use \(d(u,v)=\min(|u-v|,|u+v|)\), the chordal distance up to sign. Write \(\widehat p=p/|p|\) for a direction. Let \(\mathcal S=\{p:||p|^2-1|\le b\}\). A transfer \(q\) is occupied when \(v_q\ne0\). Suppose there is a unit vector \(e\) such that
\[
 \left.
 \begin{array}{c}
 p,p-q\in\mathcal S,\quad d(\widehat p,e)<2\alpha,\quad q\ \text{occupied}
 \end{array}
 \right\}
 \quad\Longrightarrow\quad d(\widehat p,\widehat{p-q})\le\beta.       \tag{J1}
\]
There is no requirement on steps starting and ending outside that double cap. Let \(\mathcal Q\) be the occupied \(Q\) with \(\big||Q|-2\big|<2h,\ d(\widehat Q,e)\le2\alpha\). We have either of the following bounds under the indicated **additional** assumption.

1. If \(\sum_{\mathcal Q}|v_Q|^2\le\delta\), then
\[
                      w\le A^{200}Y^{100}\delta^2 .                \tag{J2}
\]
2. If for every \(Q\in\mathcal Q\) and occupied \(0<|q|<2h\)
\[
              |\widehat q\cdot\widehat Q|\ge\beta ,
\]
then
\[
                      w\le B^{1000}Y^{120}\delta^2 .               \tag{J3}
\]

Since \(A=10^{25}Y^2/\alpha^2\), both are square bounds up to logarithms for fixed \(\alpha\). The log power in (J3) is particularly large. In both cases there is **no assumption on backscattering outside the double cap**, subject only to (J1). The proof gives a general way of limiting the well-controlled part of the reference matrix to sites accessible by short paths. A path need only be followed for \(O(\log(1/\delta))\) steps. All statements through J.4 are **proved**.

## J.1. Examples

The following three sets of occupied transfers can be used freely for (J1)
\[
   |q|\le\beta/4,\qquad \big||q|-2\big|\le\beta^2/100,\qquad
        \big||q|^2-2|e\cdot q|\big|>10\alpha|q|+4b .                 \tag{J4}
\]
All \(|q|>2+2b\) are also harmless. For the first set use the unit-direction Lipschitz estimate on the shell. For the second, with \(p'=p-q\), use
\[
      |p+p'|^2=2|p|^2+2|p'|^2-|q|^2\le4b+4\big||q|-2\big|.
\]
For the third, \(\big||q|^2-2p\cdot q\big|\le2b\), and \(p\) in the stated angular patch is within \(2\alpha+b\) of \(e\) or \(-e\). This rules out the incidence. Two consequences are useful for the examples below.

* In (J2) one can use **arbitrary** slow structure below \(\beta/4\) with any bounded profile supported in the near-2 annulus in (J4) away from this one double cap, together with further harmonics in the third set. Missing the cap need only hold in the narrower \(2h\) annulus. All amplitude restrictions here are imposed just on the total profile.
* In (J3) one can take any slow support in \(|q|\le\beta/4\) on \(N\) lines, together with **arbitrary** bounded fast structure in the whole near-2 annulus in (J4). There is no directional or power restriction on the latter. One may additionally use \(m\) pairs of arbitrary frequencies, and frequencies of length \(>2+2b\). Take \(\alpha=1/[1000(1+m+N)]\). Choose \(e\) away from the belts \(|e\cdot u|\le 5\alpha\) for the slow unit axes \(u\). For each of the extra nonzero pairs exclude also \(|e\cdot\widehat q|\le5\alpha\) and \(\big||e\cdot\widehat q|-|q|/2\big|\le10\alpha\). By uniform spherical height the excluded fraction is at most \(5N\alpha+25m\alpha<1\). An extra frequency of length \(\ge\beta/4\) now satisfies the third inequality of (J4), and one shorter than that always obeys the first. The angle condition for the slow frequencies follows by the triangle inequality. One can thicken the original slow axes to double caps of chordal radius \(\alpha\) in this example.

These examples allow the full annulus of interest to have order-one power distributed among very many frequencies, even if the slow frequencies are on multiple scales and violate the bound of Theorem 1. In (J3) the slow axes can meet the backscattering directions perpendicularly outside the selected patch, which is prohibited by Theorem 13.

## J.2. A local count

Use the setup in C.1–C.6 of [CURVED.md](CURVED.md) with parameters \(h,b,A,Y\), except take \(t=w/256\). Suppose the claimed bound fails. Then \(w\le4\delta,\ \delta<4A^{-200},\ Y>100,\ \delta^2<t\le\delta/64\). In case 2 we also have \(t>B^{999}Y^{120}\delta^2\). The shell is \(\mathcal S\), the displacements have radii \(l=A^{-12}\), \(r=10\delta\), the full matrix \(H\) is (M2) in [MULTISCALE.md](MULTISCALE.md) and the reference \(D\) is its angular block diagonal. All cells have diameter \(\le2 A^{-2}\). By M.1 the full matrix has no spectrum in \((-4t,4t)\) using (4) and the stated failure. We use
\[
     R=(|D|+t)^{-1/2},\qquad X=R(H-D)R,\qquad
                    N=\lceil4Y\rceil .
\]
Below \(N\) is the path length parameter, independent of the example's number of directions.

Let \(P_0\) be the sum of projections on cells meeting \(d(\widehat p,e)\le\alpha/4\), and \(P\) the sum over cells meeting \(d(\widehat p,e)\le\alpha\). Both commute with \(D\). Let \(\operatorname{rank}_{>a}(M)\) count singular values greater than \(a\). We claim
\[
 \operatorname{tr}P_0{\bf1}_{(-t/3,t/3)}(D)
                     \le (N+1)\operatorname{rank}_{>1/16}(P X P).    \tag{J5}
\]
In particular, no weighted estimate on the far part of the operator is needed.

To prove (J5), set \(E={\bf1}_{|D|<t}\) and \(Z={\bf1}_{|D|\ge t} (|D|+t)/D\) with zero on the low subspace, so that \(\|Z\|\le2\). For \(f=f_0\) in the subspace on the left, define \(f_{j+1}=-Z X f_j\). Through step \(N\), \(X f_j=P X P f_j\). Indeed each step of the cell path uses at most one occupied transfer and spreads within cells by at most \(4 A^{-2}\). The triangle inequality for \(d\), (J1), and
\[
          \alpha/4+2 A^{-2}+(N+1)(\beta+4 A^{-2})<\alpha
\]
show that every cell reached in these steps is included in \(P\). This accounts also for multiplication by functions of \(D\) before and after a transfer.

Require each \(f_j,\ 0\le j\le N\), to be orthogonal to the right singular vectors of \(P X P\) above \(1/16\). These are linear constraints on \(f\) of total codimension at most the right side of (J5). If (J5) fails there is a unit \(f\) meeting them. Then \(\|f_j\|\le 8^{-j}\). For \(v=R\sum_{j=0}^N f_j\) we have \(\|v\|\ge\sqrt{3/(4t)}\) by the low component, and
\[
 H v=D R f+R^{-1}E X\sum_{j=0}^{N-1} f_j + R^{-1}X f_N .
\]
This uses \(DRZ=R^{-1}(1-E)\). Since \(\|R^{-1}\|\le2,\ \|R^{-1}E\|\le\sqrt{2t}\), the norm is at most
\[
           \sqrt t/3+\sqrt{2t}/14+2\cdot 8^{-N}/16<\sqrt t .
\]
This contradicts the exclusion for \(H\). In particular the rank removal did not need to preserve any angular supports.

The integrated left side of (J5) is at least \(10^{-6}\alpha^2 t\) in the measure \(\mathcal A\) of C.6. Indeed use (S4) in [SECTORS.md](SECTORS.md) with the changes of M.1 only in the selected cells. It counts all modes with \(||p+s|^2-1|\le\delta\) in those cells. This includes the modes in that radial shell with \(\widehat{p+s}\) within \(\alpha/8\) of \(e\), since \(l\ll\alpha\). By the area \(\pi(\alpha/8)^2\) their fraction in the unfolded radius shell is \( \alpha^2/256\). This suffices, including after rotation.

## J.3. Transfers on the patch

Write \(n(M)=\sum_j\min(1,\sigma_j(M)^2)\). Compression cannot increase it, and \(\operatorname{rank}_{>a}(M)\le a^{-2}n(M)\) for \(0<a\le1\). For case 1 use the C.7 bound \(A^{60}Y^{80}\delta^2\) for the integrated \(n\) of the slow part of \(X\). In the remaining part delete transfers with \(||q|-2|<h\) outside \(\mathcal Q\). This deletion changes nothing after compression by \(P\). Indeed for \(||q|-2|<2h\), \(p,p'=p-q\in\mathcal S\) we have \(|p+p'|\le4\sqrt h\) by J.1, hence \(|\widehat p-\widehat q|\le10\sqrt h\), and all directions in \(P\) obey \(d(\widehat p,e)\le \alpha+2A^{-2}\). For the remaining fast transfers use (C3) with \(B_0=0,\ Z_0^2\le\delta\) to bound the integrated \(n\) by \(2A^{12}Y^6\delta^2\). Thus the right side of (J5) integrates to at most \(A^{65}Y^{81}\delta^2\) using (M8). This contradicts the lower bound in J.2 under failure of (J2).

For case 2 use [CONES.md](CONES.md) F.1–F.7 with **its** angular parameter equal to \(\beta\). Thus the constants \(A,B,h,b\) agree. Split \(V=U+V_m+\sum_\nu V_\nu\) there, and keep from the last sum only the pieces whose centres \(e_\nu\) satisfy \(d(e_\nu,e)\le 3\alpha/2\). Write
\[
              M=\delta\sum_{\nu\ {\rm kept}}\mathcal V_\nu(s).
\]
As just seen this deletion has no effect on the compressed matrix, by the support radius \(\beta/10^5\) of each angular piece. Each kept piece satisfies the angle hypothesis throughout its occupied support and at its centre, which is chosen among occupied directions. No other pieces enter its proof of (F5). The low part \(U\) and the intermediate \(V_m\) are unchanged, so (F3) applies as well. In particular with \(H_s=F-\delta\mathcal U(s),\ R_s=(|H_s|+t)^{-1/2}\) we have, using \(J_1=R(H_s-D)R\),
\[
 \begin{split}
 \mathcal A n(J_1)&\le A^{60}Y^{80}\delta^2,
      \qquad \mathcal A n(\delta R\mathcal V_m(s)R)\le A^{12}Y^6\delta^2,\\
 R_s M R_s&=M_1+M_2,\qquad \|M_2\|\le A^{-2},\quad
       \mathcal A\|M_1\|_{\rm HS}^2\le B^{501}Y^{20}\delta^2 .
 \end{split}                                                        \tag{J6}
\]
The last two estimates sum (F5) over at most \(A^2\) pieces. In applying F.3–F.7 use the same allowed enlargement of the period cell. Neither shell condition is affected, since this introduces only zero coefficients at new frequencies.

## J.4. Returning to the angular weights

We give the weight comparison in the direction needed for (J5). The estimate (S19) in the proof of (M9), with all projections the identity, gives
\[
  R_s R^{-1}=K_1+K_2,\qquad \|K_1\|\le16\sqrt Y,\qquad
             \operatorname{rank} K_2\le1280Y^2 n(J_1).
\]
Here take the adjoint of that estimate and apply the bound on the large part of \(J_1\) used in M.3. We also need the reverse
\[
       R_s^{-1}R=L_1+L_2,\quad \|L_1\|\le40\sqrt Y,\qquad
                 \operatorname{rank} L_2\le 2000 Y^2 n(J_1).         \tag{J7}
\]
Indeed use the exact identity
\[
 R_s^{-1}R=\frac{|H_s|+t}{H_s+it}\,
                  (R_s R^{-1})\,[R(D+it)R+J_1].
\]
The first factor has norm at most \(\sqrt2\), and \(R(D+it)R\) has norm at most one. Remove the part of \(J_1\) above \(1/8\) in modulus, of rank at most \(64 n(J_1)\). The ranks of the two removed terms in the product add, giving (J7).

Consequently \(R M R\) equals \(L_1^* M_1 L_1\) up to a matrix of rank at most \(4000Y^2 n(J_1)\) and a matrix of norm at most \(1600Y A^{-2}<1/128\). The integrated squared Hilbert–Schmidt norm of \(L_1^*M_1L_1\) is bounded by \(40^4Y^2 B^{501}Y^{20}\delta^2\). Since
\[
                  P X P=P[J_1-\delta R\mathcal V_m(s)R-R M R]P ,
\]
use the singular value cutoff \(1/128\) on each of the three estimated parts before compression. Their remaining norms and the extra \(1/128\) add to less than \(1/16\). The integrated right side of (J5) is then at most \(B^{510}Y^{85}\delta^2\), by (J6), rank subadditivity and \(N+1\le6Y\). All rank bounds are pointwise in terms of measurable counts or norms. They require no measurable choices of exceptional subspaces. This contradicts the lower bound in J.2 under failure of (J3), proving Theorem 17.

## J.5. Tests and restriction

**Numerical.** local_patch.py tests the recurrence for (J5), including a removed singular direction and a strongly coupled exterior, tests (J7) using indefinite matrices with low-rank additions, and samples the geometry in J.1 and J.2. The largest observed corrected residual divided by \(\sqrt t\) was below .14, and the largest relative matrix identity error was below \(2\cdot10^{-12}\). The script uses enlarged shell parameters in the geometric test. The other numerical tests used here are the ones for C.1–C.7, (M9) and (F5).

**Limitation.** Transfers of intermediate length can take the path out of a good patch in a single step. Their weighted count cost on the initial step alone is insufficient for the argument above, because the next correction may reach an uncontrolled part of the reference. Hypothesis (J1) addresses this issue.
