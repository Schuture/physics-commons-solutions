# Shorter periods for the common gap

**Proved, computer assisted.** The square period in the common construction can be shortened by a strictly positive power of contrast, while keeping the optimal power of the width with no logarithm. This is a quantitative two-polarization extension of the shorter-period argument proposed for TM in the supplied `wg3-lower2d/warp.md` and `warp_angular.md`. We rederive the variable-spacing estimates used here. The additional difficulty is that the small-offset angular inverse must survive the four modified modes and the TE averaging. We compare the factored matrices including those modes, using their small mass on the exceptional arcs. This chapter is optional for (1) of [NOTES.md](NOTES.md).

## 1. Statement and the angular grid (proved)

**Theorem W.** Let \(\beta=10^{-400}\), \(0<\delta\le\exp(-10^{411})\), and use \(N,h=\pi/N\) as in (2) of NOTES.md. One smooth scalar dielectric with \(1\le\varepsilon\le1+\delta\) has a complete gap containing \(1/(1+\delta/2)\), with
\[
 \begin{split}
              w&\ge10^{-6}h^2\ge10^{-20}\delta^{4/3},\\
    \text{square period side in midgap wavelengths}
       &=\sqrt{\lambda_{\rm mid}}\,h^{-2+\beta}
                                   \le10^{12}\delta^{-(4-2\beta)/3}.
 \end{split}                                                      \tag{W1}
\]
The exponent gain is qualitative in size. We give explicit bounds to ensure that the several small powers in the proof can be used simultaneously. The last inequalities follow from \(N\le2(10^8/\delta)^{2/3}\) and the midpoint bounds of NOTES.md.

Use the notation of [angles.md](angles.md), in particular \(A=.30,\ \kappa=.259\), Fourier lists \(t,t^{\rm M},t^{\rm E}\) and coefficients \(g_l,\widetilde g_l\). Put
\[
 \begin{gathered}
   L=\log N,\quad B=h^{-\beta},\quad \gamma=h^2 B,\quad
           \Gamma=\gamma\mathbb Z^2,\qquad \nu=10^5\beta,\quad
   d_0=h^{.00004},\quad \Delta=h^{.00002},\\
         H=hB^2,\qquad R=B^{400},\qquad Z=B^{450}.
 \end{gathered}
\]
The following comparisons will be used freely:
\[
     L\ge10^{410},\qquad 10^{1000}L^{10000}\le B,\qquad
                  B^{10000}\le h^{-.000001}.                    \tag{W2}
\]
For the middle one take logs at the lower bound on \(L\), then use \(\beta>10000/L\). For the last use \(10000\beta<10^{-6}\).

Take the set \(\mathcal C\) of directions of the nonzero integer vectors of length at most \(B^2\), counting each direction once. It is invariant under a half-turn and has at most \(9B^4\) members. Distances on the angle circle between distinct members are at least \(B^{-4}\) by the integer determinant, including the trivial antipodal case. Write \(s(t)\) for the distance of a real angle \(t\) to this set. In this chapter \(a(t)\) denotes a spacing function. Define
\[
 \begin{split}
  b(s)&=\max(1,(\Delta/\max(s,d_0))^\nu),\qquad a_0(t)=b(s(t)),\\
  c_0&=\Delta^{-1}\int_0^\Delta (b(s)-1)\,ds\le\nu/(1-\nu),\\
  a(t)&=a_0(t)-2c_0\sin^2(\pi s(t)/\Delta){\bf1}_{s(t)\le\Delta}.
 \end{split}
\]
Each half of each \(\Delta\)-neighborhood has integral of \(a\) equal to its length. Thus there is an increasing lift \(f\) with derivative \(a\), equal to the identity outside the neighborhoods. It fixes the centers, and \(f(t+\pi)=f(t)+\pi\). Directly,
\[
 \begin{gathered}
    1-3\nu\le a(t)\le B^2,\qquad |\log(a/a_0)|\le4\nu,\\
    \operatorname{Lip}(\log a)\le20\nu/d_0,\qquad
                             |f(t)-t|\le 3\nu\Delta .             \tag{W3}
 \end{gathered}
\]
Here \(b(0)=(\Delta/d_0)^\nu=B^2\). For the displacement bound use that the positive and negative terms in \(a-1\) each have integral in modulus \(c_0\Delta\) on each half. The Lipschitz bound follows on the smooth pieces by differentiation, using continuity.

At \(t_j=jh\) put \(a_j=a(t_j),\ h_j=h a_j\). We can choose \(v_j\in\Gamma,\ v_{j+N}=-v_j\) so that
\[
 \left||v_j|-\sqrt{1+\kappa h_j^2}\right|\le5h_j^2/B,
                \qquad |\arg v_j-f(t_j)|\le2 h^{1.9999}.         \tag{W4}
\]
Here and below differences of angles are understood on the circle as appropriate. If \(s(t_j)\le d_0\) use nearest rounding, since \(a_j\ge B^2/2\). Otherwise take a rectangle about the target with half-widths \(4h^2/B,\ h^{1.9999}\) radially and transversely. Scale the two axes by dividing by these widths. The transformed lattice has no nonzero dual vector of length at most 2, using integer dot products for duality. Otherwise a nonzero integer vector \(m\) would satisfy
\[
                  |m_{\rm rad}|\le B^2/2,\qquad
                  |m_{\rm tan}|\le 2B h^{.0001}.
\]
Then \(|m|\le B^2\), but the target angle \(f(t_j)\) has distance at least \((1-3\nu)d_0\) from every center, impossible by the transverse component and (W2).

To see that this gives a lattice point, complete a shortest transformed vector \(u\) to a basis \(u,v\) as in (A2) of [area.md](area.md), reducing the parallel part of \(v\) to length at most \(|u|/2\). The perpendicular component has length \(q\ge\sqrt3 |v|/2\) since \(|v|\ge |u|\), and a dual vector has length \(1/q\). Thus \(|u|\le |v|<1/\sqrt3\). Rounding in that basis costs less than one in norm. Undo the scaling. The transverse error enters the radius only quadratically, giving (W4). Make the choices on a semicircle and reflect.

## 2. Angular comparison (proved)

For an offset \(\xi\ne0\), take \(t_*=f^{-1}(\arg\xi-\pi/2)\) and set \(x=|\xi|/(h a_*)\), \(a_*=a(t_*)\). At zero take \(x=0\). Use the new angular diagonal
\[
                  D_j=\frac{|v_j+\xi|^2-1}{h_j^2}.               \tag{W5}
\]
We claim Lemma A of angles.md with this \(x,D\), with the same \(10^{-4}\) lower bound, using the same lists and the same two localizations. The nonshared interactions in that claim are normalized as in the lemma, and will be checked in §5. We may take no phases when checking the one-offset hypotheses.

Recall the inputs to angles.md §§4–7. They require the regular spectral table with positive dimension \(N+1\), the extra trial-space comparison at the half step, and the estimates at the modified joins for \(x\le10^{-5}\), including for their comparison lists \(v^0\) on the negative side. The regular estimate for \(x\ge2\cdot10^{-6}\) also uses small weighted norm of matrices with entries bounded by \(3/N\). We verify all of these.

### 2.1. Margins for the undeformed comparisons

For the usual diagonal \(D^0_j=\kappa+x^2+(2rx/h)\sin(t_j-t_*)\), \(r=\sqrt{1+\kappa h^2}\), the regular spectral table applies with endpoint margins at least \(10^{-25}\). Indeed for \(x\le.04\) enlarge both ends by that amount in the proof of (10) of angles.md. The lower bound \(.039\) used there can be replaced by .038. For \(x\ge.04\) the endpoint values of \(T\) in that calculation lie between \(-7\) and 140, by the integer check and \(A=.30\). Moving the endpoint by \(10^{-25}\) changes \(T\) by less than \(10^{-20}\) and \(F\) by less than \(10^{-10}\). For example \(|\partial_z T|\le4000\), and \(|S|,|S'|\le10^6\) for \(|T|\le141\) by the series (bound \(S'\) by \(\cosh \sqrt{|T|}\) termwise). This leaves room in the \(1.0001\) check and the approximation errors, and the same concavity argument applies. The shift of the list in the TE reference is a diagonal unitary conjugation.

For \(x\le10^{-5}\) the two modified comparisons and their associated lists \(v^0\) from angles.md §2 also have endpoint margins at least \(10^{-25}\) on the required intervals \([-.0409,u]\), \(u=.230,.220\), respectively. In fact (9) there continues to hold at \(u+10^{-10}\), as checked by [warped_junction.py](scripts/warped_junction.py) using exactly the rational procedure there ([output](output/warped_junction.txt)). The fixed-point and tail estimates (8) remain valid with \(p\ge .328,\ n\ge.260\), \(R_{\rm fp}\le1.2b_{\rm hop}\), where the subscripts refer to the fixed point and hopping in that file. The negative sites give form at most \(-.041+x^2\). This proves the margins also for \(v^0\) by the ordering and the negative sites. The same statements hold for the diagonal \(\kappa+\lambda\sin(t_j-t_*)\) with \(0\le\lambda h\le10^{-6}\), by the identical proof with hopping \(\lambda/2\) and the \(x^2\) term removed.

### 2.2. Offsets \(x\ge h^{.01}\)

Let \(m=\operatorname{dist}_\pi(t_j,t_*)/h\) with distance now modulo \(\pi\). We have
\[
 \begin{array}{ll}
      |D_j-D^0_j|\le B^{-1/2}, &m\le h^{-.04},\\
      |D_j|,\ |D^0_j|\ge h^{-.02},\quad
                   \operatorname{sgn}D_j=\operatorname{sgn}D^0_j,
                                                    &m>h^{-.04}.
 \end{array}                                                      \tag{W6}
\]
For the first case \(a_j/a_*\) differs from 1 by at most \(40mh/d_0\) by (W3). Integrating the derivative, and using the sine remainder from the nearest translate of \(t_*\), gives
\[
 \big|\sin(f(t_j)-f(t_*))-a_*\sin(t_j-t_*)\big|
      \le 50a_*(mh)^2/d_0+10a_*^3(mh)^3 .
\]
The radial term in (W5) is within \(12/B\) of \(\kappa\) by (W4). The offset square is \(x^2 a_*^2/a_j^2\), and the cross term is
\[
             \frac{2x a_*|v_j|}{h a_j^2}
            \big(\sin(f(t_j)-f(t_*))+e_j\big),\qquad
                           |e_j|\le2h^{1.9999}.
\]
Use \(x\le.500001\), \(\big||v_j|-r\big|\le2H^2\). The error beyond \(12/B\) is at most
\(10^4 B^8((1+m)^2 h/d_0+(1+m)^3h^2+h^{.9999})\), sufficient by (W2). For the second case the absolute sine after applying \(f\) is at least \(2(1-3\nu)mh/\pi\) by (W3) and the half-turn property. Its sign agrees with the reference. The magnitude of the cross term is at least \(.5xm/B^4\), while the remaining terms have sum of moduli at most \(3B^4\). These give (W6).

For each of the required angular spectra subtract any point of the respective closed interval and eliminate the second set of (W6). For both diagonals the eliminated block has inverse norm at most \(2h^{.02}\), since the interaction norm is at most .60. Thus the Schur complements differ by at most \(B^{-1/2}+4h^{.02}\). The inverse of the reference Schur complement is a compression of the full inverse, hence of norm at most \(10^{25}\). This proves the exclusion. Interpolating the two diagonals preserves every bound, so the dimensions agree.

For the trial comparison of angles.md §5 take \(\arg\xi\) in its choice of the two lists to be \(t_*+\pi/2\). Through the first four levels beyond the central pair, all its estimates with error \(10^{-8}\) hold for the actual means and half splittings. Indeed the original sine errors there are bounded by \(10^5h^2\) by Taylor for arguments of size at most \(10h\), and (W6) contributes at most \(4 B^{-1/2}\) in comparisons of levels. The later levels still exceed 6.6 by the same monotonicity for \(D^0\) and (W6), since they are on the positive-sine side and the fifth level is at least \(.00899+18\cdot.4699\) before allowing the small errors. The table of diagonal costs and the five-group matrix test therefore apply unchanged. For the small weighted norm in angles.md §7 it suffices to use
\[
           N^{-1}\sum_j(1+|D_j|)^{-1}
             \le (8+8h^{-.04})/N+2h^{.02}
\]
by (W6). This completes the angular checks at these offsets.


## 3. Small offsets including the modified angular modes (proved)

Suppose \(0<x<h^{.01}\). With \(C=2|\xi|/h^2\) set
\[
                 y(t)= C\,\frac{\sin(f(t)-f(t_*))}{a(t)^2}.
\]
The diagonal \(D_j\) differs from \(\kappa+y(t_j)\) by at most \(B^{-1/2}\). Indeed the radial term has the same bound \(12/B\) for its error, while the remaining error is bounded by \(4B^4 h^{.02}+10 C(H^2+h^{1.9999})\), with \(Ch\le 2B^2 h^{.01}\). At \(\xi=0\) only the radial error is needed, so the result follows directly from §2.1. For positive \(x\) in this range we prove the exclusion from \([-.0409,u]\) for the two modified lists and their comparisons \(v^0\), with the same positive and negative counts as in §2.1. This suffices since \(h^{.01}<2\cdot10^{-6}\).

### 3.1. A factorization

For M keep the angular basis used in angles.md §1. For E remove the phase change that sends \(G(t)\) to \(G(t_{\cdot+1})\) in the regular comparison. In each case the matrix of the selected list now has the form
\[
                   G+C_f,\qquad G=G(t),\qquad \|C_f\|\le1 ,
\]
where \(C_f\) is supported on at most 12 angular Fourier modes. Here \(G(t)\) refers to the original list, as distinct from an angular function sampled at an argument \(t\). The support assertion follows directly from (3),(4) of angles.md and the sign pattern of \(v^0\). Each mode is a unit vector with entries of modulus \(1/\sqrt{2N}\). Thus for any set \(E\) of vertex indices
\[
       \|C_f{\bf1}_E\|,\ \|{\bf1}_E C_f\|\le\sqrt{12\,\#E/(2N)}. \tag{W7}
\]
This estimate will let us treat the correction without changing the estimates on the singular angular kernel.

Let \(R_\pi\) be translation by \(N\) indices, \(\mathcal J=G R_\pi/A\), \(P=(I+\mathcal J)/2,\ Q=I-P\). Both factors of \(\mathcal J\) after scaling are commuting self-adjoint involutions, so \(P,Q\) are projections. For an angular function \(Y\) odd under the half turn, write it also for the sampled diagonal. Put
\[
 z\in[-.2999,u-\kappa],\quad
 V_\pm(Y)=Y-z\pm A R_\pi,\quad T(Y)=V_+(Y)^{-1},\quad
                 M(Y)=V_-(Y)T(Y).
\]
Anticommutation gives \((Y\pm A R_\pi)^2=Y^2+A^2\), so \(\|V_\pm(Y)^{-1}\|\le10^4\). We have
\[
     B_Y:=(Y+G+C_f-z)T(Y)=P+Q M(Y)+C_f T(Y).                     \tag{W8}
\]
On a pair \(t,t+\pi\) the matrices for \(T,M\) at \(w=Y(t)\) are
\[
 \begin{split}
 \mathcal T_0(w)&=\frac1{w^2+A^2-z^2}
             \begin{pmatrix}w+z&A\\A&-w+z\end{pmatrix},\\
 \mathcal M(w)&=I+\frac{2A}{w^2+A^2-z^2}
             \begin{pmatrix}-A&w-z\\-w-z&-A\end{pmatrix}.
 \end{split}
\]
The inverse of \(\mathcal M\) reverses both off-diagonal signs. In particular \(\|\mathcal M^{\pm1}\|\le 10^5\) also follows from \(V_\mp V_\pm^{-1}=I\mp 2A R_\pi V_\pm^{-1}\). Each of the three matrix functions \(\mathcal T_0,\mathcal M,\mathcal M^{-1}\) has derivative with respect to \(\log |w|\), on either half-line, of norm at most
\[
                      10^{12}\min(|w|,|w|^{-1}).
\]
This follows by differentiation with \(A^2-z^2\ge 5\cdot10^{-5}\), using the constant lower bound on the denominator up to \(|w|=1\), and \(w^2\) above 1.

We will specify \(Y_*(t)=\lambda\sin(t-t_*)\) with \(0<\lambda\le C\), and prove for \(U=M(y)M(Y_*)^{-1}\) that
\[
 \begin{split}
    &\|[\mathcal J,U]\|\le10^{-100},\\
    &\|C_f(T(y)-T(Y_*))\|+\|(U-I)C_f\|\le10^{-100}.              \tag{W9}
 \end{split}
\]
First see why this gives the desired conclusion. We have \(\|U^{\pm1}\|\le10^{10}\), \(\|QUP\|\le\|[\mathcal J,U]\|/2\). Writing \(J_0=P+Q U\),
\[
 \begin{split}
 J_0(P+QU^{-1})-I&=QUP(I-U^{-1}),\\
 B_y-J_0 B_{Y_*}
     &= QUP(M(Y_*)-I)+C_f(T(y)-T(Y_*))
                                     -Q(U-I)C_f T(Y_*).
 \end{split}                                                       \tag{W10}
\]
Thus \(J_0\) has inverse norm at most \(10^{11}\). The inverse of \(B_{Y_*}\) has norm at most \(10^{12}\) by §2.1, since it equals
\[
          I+(A R_\pi-G-C_f)(Y_*+G+C_f-z)^{-1}
\]
and \(\lambda h\le10^{-6}\). Here we used the actual \(10^{-10}\) upper-end margin in the modified comparison of §2.1 and at least \(10^{-5}\) at the negative end. The second error in (W10) has norm \(<10^{-90}\). Consequently \(B_y^{-1}\) has norm at most \(10^{24}\), and \((y+G+C_f-z)^{-1}\) at most \(10^{28}\). Replacing \(\kappa+y\) by the actual diagonal now preserves exclusion. The count follows by continuity in the offset along a ray from zero. This calculation includes the two comparisons \(v^0\) and is why the modified lists can be used even at very small offsets.

### 3.2. Choice of the reference

Write \(r_t=\operatorname{dist}_\pi(t,t_*),\ D_*=s(t_*),\ b_*(r)=b(\max(D_*,r))\). For \(r_t>0\),
\[
   \left|\log\left(
      \frac{\sin(f(t)-f(t_*))}{\sin(t-t_*)\, b_*(r_t)}
       \right)\right|\le 100\nu .                               \tag{W11}
\]
To see this use the nearer translate modulo \(\pi\). For \(r_t\ge2\Delta\) use (W3) and \(\sin r_t\ge2 r_t/\pi\). For shorter distances the replacement of the two sines by their arguments gives logarithmic error \(\le10 B^4\Delta^2\le\nu\). Average \(a_0\) over the intervening interval of length \(r_t\), with (W3) costing at most \(4\nu\) to replace \(a\). If \(D_*\ge2r_t\), distances to the centers lie within factors \(1/2,3/2\) of \(D_*\). Otherwise a single center \(c\) suffices since \(6\Delta\) is less than half the center spacing. Distances are at most \(2\max(r_t,D_*)\), giving \(a_0/b_*(r_t)\ge2^{-\nu}\). The integral of the positive excess above 1 is at most
\[
    \int_{-2r_t}^{2r_t}\left((2r_t/|s|)^\nu-1\right)\,ds
                          =4r_t\nu/(1-\nu),
\]
by measuring distance from \(c\). This proves (W11).

Choose \(\lambda\) so that
\[
 r_*=\min(1,1/\lambda),\qquad
             \lambda b_*(r_*)=C,\qquad
        Y_0(t)=Y_*(t)\, b_*(r_*)/b_*(r_t) .
\]
The left side of the middle equation is continuous and ranges from zero to infinity. At nonzero \(r_t\) the ratio of \(Y_0\) and \(Y_*\) has logarithm bounded in modulus by \(\nu|\log(r_t/r_*)|\). For each matrix function in §3.1, replacing \(Y_*\) by \(Y_0\) therefore costs at most \(10^{14}\nu\) uniformly. Indeed if \(\lambda\ge1\), \(|Y_*|\) lies between \((2/\pi)r_t/r_*\) and \(r_t/r_*\). At intermediate magnitudes the minimum of magnitude and reciprocal is at most \(2\exp(-(1-\nu)|\log(r_t/r_*)|)\). If \(\lambda<1\) there is no change at \(r_t\ge1\), and at \(r_t<1\) all intermediate magnitudes are \(\le r_t\). Apply the derivative bound, with \(r_t=0\) immediate.

By (W11),(W3) at the nonzero points
\[
 \left|\log\left(\frac{y(t)}{Y_0(t)}
                       \left(\frac{a_0(t)}{b_*(r_t)}\right)^2
           \right)\right|\le110\nu .                           \tag{W12}
\]
Outside the \(\Delta\)-neighborhoods, \(a_0=1\) and \(\max(D_*,r_t)\ge\Delta/2\) by the triangle inequality, so \(|\log b_*(r_t)|\le\nu\). Consequently \(T(y)-T(Y_*)\) and \(U-I\) have norm at most \(10^{22}\nu\) there by the derivative estimates, applied pairwise. The fraction of vertices in the neighborhoods is at most \(100 B^4\Delta\) by spacing, and the set is invariant by \(R_\pi\). Thus (W7) proves the second line of (W9).

### 3.3. Commutator estimate

Let \(\tau=10^{-160}\). For each center \(c\) put
\[
    D_c=\operatorname{dist}_\pi(c,t_*),\qquad
                    l_c=\min(D_c,\Delta).
\]
For \(l_c>d_0\) and \(s=\operatorname{dist}_{2\pi}(t,c)\le l_c\), define
\[
 \begin{split}
  w_c&=Y_*(c)b_*(r_*)/b(l_c),\qquad
              v_c(s)=(\max(s,d_0)/l_c)^{2\nu},\\
  T_c(t)&=\big(\mathcal M(w_c v_c(s))-\mathcal M(w_c)\big)
                                           \mathcal M(Y_*(c))^{-1}.
 \end{split}
\]
Extend by zero, including when \(l_c\le d_0\). This function is bounded by \(2\cdot10^{10}\) and each entry is \(10^{18}\nu\)-Lipschitz in \(\log\max(s,d_0)\), by the derivative bound and vanishing at \(l_c\).

The two entries in the first row of \(\sum_c T_c(t)\) approximate the row coefficients of \(U-I\), as a diagonal times identity plus a diagonal times \(R_\pi\), with absolute error at most \(10^{35}\tau\). Here is the verification.

1. In \(\big(\mathcal M(y(t))-\mathcal M(Y_*(t))\big)\mathcal M(Y_*(t))^{-1}\) replace the subtracted matrix by \(\mathcal M(Y_0(t))\), at cost \(\le10^{19}\nu\).
2. For \(c\) nearest \(t\), suppose \(s=s(t)\ge\tau l_c\) or \(l_c\le d_0\). The arguments \(s,\max(r_t,D_*)\), clipped to \([d_0,\Delta]\), are within a factor \(3/\tau\) of each other. Indeed \(s\le r_t+D_*\) and \(\max(r_t,D_*)\le s+D_c\), using half-turn symmetry, with the upper clip when \(D_c>\Delta\). By (W12) the first difference in step 1 after replacement is bounded by \(10^{12}\nu(110+2\log(3/\tau))\), including the case of a sine zero. The Lipschitz estimate from \(l_c\) gives \(|(T_c(t))_{ij}|\le 10^{18}\nu\log(1/\tau)\) when nonzero. This proves the approximation here.
3. For \(s<\tau l_c,\ l_c>d_0\), \(Y_*(t)/Y_*(c)\) differs from 1 by at most \(2\tau\) since \(|\sin(c-t_*)|\ge2D_c/\pi\). Also \(|r_t-D_c|\le s,\ D_*\le D_c\), so the log ratio of \(b_*(r_t)\) to \(b(l_c)\) is at most \(2\nu\tau\) in modulus. Thus \(Y_0(t)/w_c\) has log of modulus at most \(5\tau\) in absolute value. Since \((b(l_c)/a_0(t))^2=v_c(s)\), (W12) gives logarithmic error at most \(10\tau\) between \(y(t)\) and \(w_c v_c(s)\). The bounds on all matrix functions and their derivatives prove the assertion. All other terms \(T_{c'}(t)\) vanish there.

It remains to commute \(\mathcal J\) with one diagonal coefficient at a time, since \(\mathcal J\) commutes with \(R_\pi\). The uniform approximation error costs at most \(4\cdot10^{35}\tau\) in total. Enlarge each center neighborhood to radius \(d_1=h^{.00001}\). They are disjoint by (W2). Discard from each commutator all entries except pairs in the same enlarged neighborhood. The squared Frobenius cost is at most
\[
                      10^{26}B^4 \Delta/d_1.
\]
In fact one index is in a support of radius at most \(\Delta\), with at most \(40B^4\Delta/h\) choices. The other has circular index distance at least \(d_1/(2h)\), and the off-diagonal entries of \(\mathcal J\) are bounded by the reciprocal of this distance, by angles.md (2). Use the squared reciprocal tail and the bound on \(T_c\).

For one remaining block unwrap about \(c\) with center at real index \(i_0\). Set \(u_i=d_0/h+|i-i_0|\). The absolute commutator entries at \(i\ne j\) are bounded by
\[
            2\cdot10^{18}\nu\,\frac{|\log(u_i/u_j)|}{|i-j|}.
\]
Indeed replacing the cutoff maximum by the sum costs a factor at most two in the log-Lipschitz constant. The kernel after the prefactor maps \(u_i^{-1/2}\) to at most \(10^4\) times itself. For comparable \(u_j/u_i\in[1/2,2]\), use \(|\log(u_i/u_j)|\le2|i-j|/u_i\) and at most \(6u_i\) indices. For \(u_j/u_i\in[2^k,2^{k+1}]\), \(k\ge1\), use \(|i-j|\ge u_j/2\) and \(\le 6\cdot2^k u_i\) choices. For the reciprocal ratio in that range use \(|i-j|\ge u_i/2\) and \(\le 4\cdot2^{-k}u_i\) choices when nonempty since \(u_j\ge1\). Each group costs at most \(32(k+1)2^{-k/2}\) after dividing by \(u_i^{-1/2}\). Symmetry and weighted Cauchy–Schwarz as in [lower.md](lower.md) §2 give the same norm bound. Take the maximum over the disjoint blocks. With the discarded terms and the approximation errors this is sufficient for (W9), since \(\nu=10^{-395}\) and (W2) holds. This completes the small-offset argument and the angular claim.


## 4. Polynomial and a row estimate (proved)

Use the signs of lower.md §1 and form
\[
    P(X)=\widetilde g_N+
       \sum_{\{j,k\}} a_j a_k\widetilde g_{k-j}\eta_j\eta_k
                                  e^{i(v_j+v_k)\cdot X}.          \tag{W13}
\]
The sum includes repeated pairs and excludes antipodal pairs as there. This is real since the \(a_j\)'s agree on antipodes. Write \(\bar d(p)=(|p|^2-1)/h^2,\ J(p)=1+|\bar d(p)|\). For all \(p\) and \(T\ge1\),
\[
    \sum_{q:\,|\bar d(p-q)|\le T}|\text{coefficient at }q|
                                  \le B^{20}\sqrt T              \tag{W14}
\]
with all multiplicities retained. Here the simple circular count at each fixed lag needs modification.

The angles \(\theta_i=\arg v_i\) have consecutive spacings between \(.9h\) and \(2H\) by (W3)–(W4). Repeated pairs and the constant cost at most \(3B^4\). For shorter separations \(m\le l<2m,\ l<N\) in one dyadic group, each coefficient is bounded by \(2B^4/m\). Let \(T'=T+B^4\). If \(T'h^2\ge10^{-4}\), then \(Th^2\ge .00005\), and (W14) follows by summing the entire list at cost at most \(10B^4 NL\). Otherwise only \(|p|\le4\) matters. For a first endpoint \(i\), put \(r_i=|p-v_i|\). The other endpoint satisfies
\[
         |r_i^2-2 r_i\cos(\theta_k-\arg(p-v_i))|\le 20T'h^2,
\]
using \(\big||v_k|-1\big|\le H^2\). For \(r_i>0\) there are at most \(100(1+\sqrt{T'/r_i})\) possible \(k\)'s by angular spacing and the cosine bound of lower.md §2. For \(r_i<.1\) we may use \(2000(1+T'h/r_i)\) instead. Indeed if \(10T'h^2/r_i<.1\), the inverse cosine has derivative in modulus less than 2 in the relevant range. Otherwise the full count suffices. For every \(i\) use also the bound \(4m\).

After dropping the nearest index, \(\sum_i r_i^{-1/2}\le 10^3 N\) and \(\sum_i r_i^{-1}\le10^3 N L\). In fact the distances of different vertices are at least \(.5h\) by the angular spacing. In a disk of radius \(z\le1/4\) all their unit directions are within distance \(4z\) of the first direction by normalization, giving count at most \(1+20z/h\) by the chord formula. Sorting the distances gives the two sums, with the outside portion bounded directly. Thus for \(m\ge1/(100H)\) we can use the square-root count for every first index except the nearest, costing before multiplication by \(2B^4/m\) at most \(4m+2\cdot10^5 N\sqrt{T'}\).

For \(m<1/(100H)\) a contributing \(q=v_i+v_k\) satisfies
\[
    ||q|-2|\le 10m^2 H^2,\qquad |\arg q-\theta_i|\le4mH .
\]
This follows from the angle separation \(\le4mH\) and unit-length errors. Then \(|p|>1/2\) and the cosine of the angle from \(p\) to \(q\) lies in an interval of length at most \(200(T'h^2+m^2 H^2)\) by the squared distance test, replacing \(|q|\) by 2. By the cosine bound followed by the \(4mH\) enlargement, there are at most \(10^4(\sqrt{T'}+m B^2)\) candidate first endpoints. If \(m\le\sqrt{T'}\), take \(4m\) choices per endpoint. If \(m>\sqrt{T'}\), take at most \(500\sqrt{T'}\) when \(r_i\ge.1\), and at most \(2000(1+T'h/r_i)\) when \(r_i<.1\) with \(4m\) for the nearest. The sum of the extra reciprocal terms is at most \(10^7 T' L\).

After multiplication by \(2B^4/m\), each of the above group bounds is thus at most \(10^{10}B^6 L\sqrt{T'}\). There are at most \(3L\) groups and \(\sqrt{T'}\le 2B^2\sqrt T\), giving (W14) by (W2). By exactly the integration and weighted Cauchy–Schwarz of lower.md §2 the physical weighted interaction, even with absolute values taken before collecting terms, has norm at most \(2B^{20}R^{-1/4}\) with inputs \(|\bar d|>R\).

## 5. The lift and the actual momentum estimates (proved)

Use all offsets \(\xi\in k_0+\Gamma\) with \(x\le.500001\) as defined in §2, with all vertex labels \(j\). They are a finite set and \(|\xi|\le H\). Call \(p=v_j+\xi\) low when \(|\bar d(p)|\le R\). The following two comparisons are useful:
\[
 \operatorname{Lip}(x)\le h^{-1.001},\qquad
         \left|x-\frac{|\xi|}{h_j}\right|\le h^{.01}
                   \quad(p\text{ low},\ |\xi|\le H).              \tag{W15}
\]
The first follows since \(1/a(f^{-1}(\cdot))\) has Lipschitz constant at most \(40/d_0\) by (W3). Compare the radii first, then multiply the angular distance by the smaller radius, at most \(\pi/2\) times the distance of the points. For the second assertion, if \(|\xi|\le h^{1.02}\) use the lower bound for \(a\). In all cases, in the frame with axis \(e=(\cos f(t_j),\sin f(t_j))\),
\[
       |\xi_\parallel|\le 5R h^2
\]
by the low condition, the bound on \(|\xi|\), (W4), and expanding \(|p|^2\). For \(|\xi|>h^{1.02}\) it follows that \(|\sin(f(t_j)-f(t_*))|\le5R h^{.98}\). Thus \(\operatorname{dist}_\pi(t_j,t_*)\le 10R h^{.98}\), and (W3) gives \(|a_j/a_*-1|\le h^{.97}\). This proves (W15) since \(|\xi|/h\le B^2\).

From (W3),(W4) the adjacent angular spacings at \(j\) are within relative error \(h^{.99}\) of \(h_j\). Choosing the nearest vertex in angle to any low \(p\), we have \(|p-v_j|\le (1+h^{.99})^2 h_j/2+3R h^2\) by the radial bounds. This is less than \(H\) and by (W15) gives \(x\le.5000005\). Conversely, at any qualifying low label the angle between \(p\) and \(v_j\) is at most \(.51h_j\) by (W15) and the perpendicular component, as in lower.md §3. This is strictly less than both adjacent spacings, so there are at most two such labels per low momentum.

For a shift \(q=v_{j+i}+v_{j+l}\) with \(i,l\ne0\) represented in \((-N,N]\), suppose \(p,p'=p-q\) are low. Write \(m<N\) for the shorter index distance of \(i,l\). Replace the three vectors \(p,v_{j+i},v_{j+l}\) in the squared-distance difference by their unit directions, at cost at most \(100Rh^2\). The factorization in lower.md §3.1 bounds
\[
 \left|\cos\frac{\theta_{j+i}-\theta_{j+l}}2\,
        \sin\frac{\theta_{j+i}-\arg p}2\,
        \sin\frac{\theta_{j+l}-\arg p}2\right|
                              \le 20 R h^2 .
\]
For the two sines use the lower bounds \(.1|i|h,.1|l|h\). Indeed on either path the distance from the angle of \(p\) to the first neighbor on that side is at least \(.4h\), and the remaining spacings are at least \(.9h\). If the cosine has modulus at least \(1/4\) then \(|i|,|l|\le Z\). Otherwise \(m\ge N/2\) since \(\theta_k\) differs from \(t_k\) by at most \(4\nu\Delta\). Then the larger index modulus is \(\ge N/4\), and the cosine has modulus at least \(.9(N-m)/N\) by antipodal symmetry and spacing. Consequently for any omitted large indices we have
\[
              N-m\le10^5R,\qquad \min(|i|,|l|)\le10^5R.           \tag{W16}
\]

For \(|i|,|l|\le Z\) use the assignment
\[
          j'=j+N+i+l,\qquad
          \xi'=\xi+v_j+v_{j+i+l}-v_{j+i}-v_{j+l}.
\]
For \(|n|\le2Z\) expand along the preceding frame with \(u=h_j\). We have
\[
 \begin{split}
   |a_{j+n}/a_j-1|&\le h^{.99},\\
   (v_{j+n})_\parallel&=1+(\kappa-n^2)u^2/2+e_1u^2,\qquad
                                               |e_1|\le20/B,\\
   (v_{j+n})_\perp&=nu+e_2,\qquad |e_2|\le h^{1.99}.              \tag{W17}
 \end{split}
\]
For the first line use (W3). The angular difference from the frame differs from \(nu\) by at most
\(100(2Z)^2 H h/d_0+2 h^{1.9999}\le h^{1.995}\) by integration and (W4). The sine and cosine remainders and the change in the quadratic term use, respectively,
\((10 ZH)^3<h^2,\ (10 ZH)^4<h^2/B^2\) and \(10 ZH h^{1.995}<h^2/B^2\). This proves (W17) by (W2),(W4). Hence by cancellation
\[
                 |\xi'-\xi|\le h^{1.98},\qquad
                       |x(\xi')-x(\xi)|\le h^{.97}.              \tag{W18}
\]

Let \(b=\xi_\perp/u\). We have
\[
 \left|D_j(\xi)+D_{j'}(\xi')-
              \left(2\kappa-i^2-l^2+b^2+(b-i-l)^2\right)\right|
                                             \le 200/B .         \tag{W19}
\]
In fact first use \(u^2\) as denominator for both physical energies. In their sum the terms \(2\xi_\parallel\) and \(-2\xi_\parallel\) cancel. The errors \(e_1\) in (W17) cost at most \(160/B\) after doubling for the linear terms of the two squares. The remaining errors are bounded by
\[
        \frac{2(10Rh^2+10Z^2 H^2)^2+100 ZH h^{1.99}}{u^2}
                                                        \le 1/B.
\]
Changing the second denominator costs at most \(10R h^{.99}\) by (W17) and the low condition. This proves (W19). We have \(\big||b|-x\big|\le h^{.01}+10Rh\) by (W15) and the longitudinal bound, also for small \(|\xi|\). Replace \(b\) by signed \(x\), reflecting both indices if \(b<0\). This is one reflection per row. It changes the parentheses in (W19) by at most \(20 Z(h^{.01}+10Rh)\). Thus (5) of angles.md holds with its \(10^{-5}\) error, by (W2).

For clarity we now give the comparison to the physical matrix. On the lift let \(\mathfrak a\) multiply by \(a_j\), and \(\mathcal G\) be the direct sum of sign-conjugated \(G(t^{\rm M})\)'s at fixed offsets, with the exact unit-vector compression for TE. Use
\[
    \mathcal B=J^{-1/2}
          (\bar d+\mathfrak a\mathcal G\mathfrak a+\mathcal B_1)
                                                          J^{-1/2},
\]
where \(\bar d,J\) are evaluated on the physical momentum of each label. In \(\mathcal B_1\) include the terms of the preceding assignment with \(|i|,|l|\le Z,\ i-l\) odd, low endpoints and both labels present. Use the exact signed physical coefficients in (W13), also with unit-vector factor in TE. The reverse assignment uses \(-l,-i\). After dividing on the two sides by \(\mathfrak a\), the magnitude bound for each such pair is
\[
      \frac{a_{j+i}a_{j+l}}{a_j a_{j'}}|\widetilde g_{i-l}|
                                 \le .191/|i-l|
\]
by (W17) and the strict small-angle bound \(2A/\pi<.19099\), as in lower.md. Thus the normalized central matrix has exactly the diagonal (W5), the preceding allowable edges, and the required shared angular interaction up to the following TE error. Replacing the physical unit vectors by \((\cos t_j,\sin t_j)\) costs at most \(10(\nu\Delta+H)\) in norm for \(\mathcal G\), by (W3),(W4), \(|\xi|\le H\) and the compression argument of (8) of lower.md. This gives the prescribed \(G(t^{\rm E})\) blocks.

On each localization of Lemma A use its version proved in §§2–3 above. After the TE error and returning to \(J\)-weights the lower bound is \(9\cdot10^{-5}\), since
\[
                  a_j^2(1+|D_j|)=a_j^2+|\bar d|\ge .99 J .
\]
The remaining comparisons of lower.md §§4–5 apply with these explicit changes.

1. The cutoff commutator in (12) there costs at most \(10^7 h^{.97} B^{20}\sqrt R\), by (W18),(W14). Thus the patched lower bound (13) there holds.
2. Embed with \(w(x(\xi))\) as in its (14), using (W15) and the multiplicity bound. In (15) there the high-output contribution is now bounded by \(2 B^4/\sqrt R\). On the low outputs the shared terms with distinct momenta still agree, since the factor at the other vertex equals that at its antipode. The shared diagonal assigned to the constant differs by at most \(3B^4/N\) in a row, since the physical constant is \(\widetilde g_N\) while the lifted one includes \(a_j^2\). Other coincident frequencies, if any, are treated separately by their pair labels. The cost of cutoff differences on the assigned edges is at most \(4\cdot10^6 h^{.97}B^{20}\sqrt R\), using (W18) even if the new offset is outside the lift.
3. The omitted rows of nonshared terms cost at most \(10^{13}B^4 Z^2/N\) in absolute row sum. For short indices of even difference use \(.6B^4/N\) per pair, and for the rest use (W16) and \(2B^4/N\) per pair. The column sum is at most \(2 B^{20}\sqrt R\) by (W14) and multiplicity. The square root of their product suffices in norm.

All errors in each of these three steps together are below \(10^{-6}\) by (W2). Use the high-input bound after (W14) on both sides in the final step of lower.md. We obtain for \(U=U_{\rm E},U_{\rm M}\) on every fiber
\[
 \|J^{-1/2}(\bar d+U(P))J^{-1/2}v\|\ge10^{-5}\|v\|.               \tag{W20}
\]


## 6. A product on the remaining regular vertices (proved)

Lemma P of [product.md](product.md) holds with the new \(P\) and \(\Gamma\). We give the modifications in detail. Use block length \(b=\lceil L^2\rceil\) in that proof, denoting it by \(b\) since \(B\) has a different meaning here. Call a vertex exceptional when \(s(t_j)\le\Delta\). In the block functions \(H_a\) use only pairs with neither endpoint exceptional, with the same original coefficients \(g_l\). This still uses \(a_j=a_k=1\) on each pair in the product. Leave all other terms of (W13) in \(P_{\rm out}\), including the correction of the coefficients on product pairs. Use (2) of product.md to define \(Q\).

The sign symmetry used for conditioning is preserved. Within a block the same flip of all even-index signs reverses every retained term. All estimates for the first event of (3) of product.md hold as written since the moment and gradient bounds use only the list of absolute coefficients and distinctness of sign pairs. For the second event, the constant and repeated pairs now cost at most \(3 B^4\), and for its zero-diagonal matrix \(C\) we use
\[
         \|C\|\le20B^4 L,\qquad \operatorname{tr}C^2\le3N/L^{3/2}.
                                                                    \tag{W21}
\]
For the first use the same absolute sum over all lags. For the second the nonexceptional part contributes at most \(N/L^{3/2}\) by (4) there, since we may restrict its count to nonexceptional pairs. Pairs touching exceptional vertices use disjoint matrix positions from this part, because the exceptional set is antipodally symmetric. At each exceptional vertex the incident sum of squares before multiplication by \(a_j a_k\) is at most 100 by (2),(4) of angles.md. There are at most \(100 N B^4\Delta\) such vertices. With at most \(B^8\) from the extra squared factors and at most 2 from merging the four lifts as there, their trace contribution is bounded by \(10^5 N B^{12}\Delta\), proving (W21) by (W2).

At \(|\alpha|=50L/\sqrt N\), (5) of product.md now has exponent at most \(10^4\sqrt L\le L\), and the gradient bound becomes \(100B^4 NL\). The same mesh needs at most \(N^{12}\) points since \(\gamma\) has increased. This proves (3) there with the same probabilities.

For (6) of product.md restrict each single lag \(1\le l<b\) to starting indices with both vertices nonexceptional. Each such shift \(q_{j,l}=v_j+v_{j+l}\) has length differing from \(2r\cos(lh/2)\) by at most
\[
               20h^2/B+20 b h\,h^{1.9999}<.001h^2 .
\]
Indeed (W4) with \(a_j=a_{j+l}=1\) bounds radial errors and for the angle errors use the derivative of cosine on \([0,bh]\). Its argument differs from \((j+l/2)h\) by at most \(10 h^{1.9999}\), by comparison to the ideal vector of length \(>1.9\). These directions are separated by at least \(.9h\). Thus the one-lag count for \(J\le T\) is still \(\le100\sqrt T\). For \(Th^2<.01\), replace the length by the ideal length with unchanged direction at cost \(<Th^2\) in the squared-distance test. Then use the cosine interval as in (5) of lower.md with the new spacing. For larger \(T\) the full count suffices.

For the triple estimate, the exclusions on the first index and the last-index tail bound follow exactly as there. In particular for the first exclusion the distance to the ideal shift is still \(<N^{-.01}\). In counting hits at \(T=N^{.01}\), approximate the **last two** shifts by radius-2 vectors at their ideal angles. The sum of the two errors is at most
\[
                    200 L^4/N^2+100 h^{1.9999}.
\]
This is less than \(T/N^2\) by (W2), so (7) there holds with the same bound \(20N^{-1.99}\) by using length below 2 at a hit. The half sums and half differences still lie on the ideal grid of step \(h/2\). Thus (8)–(9) there, the grid triangle argument and hence both estimates (6) apply with no further changes.

Consequently (10)–(16) of product.md hold unchanged. The matrix ranks are bounded as before since \(\gamma\) has increased and the individual shifts still have length at most 3. Each class still uses at most one copy of each shift label at a specified lag. In particular the expectation of the weighted error with cutoff is \(\le N^{-1/4000}\) conditional on the block functions after removing their common random signs and imposing the first event of (3). By Markov and the same union bound, for some sign list
\[
       \|Q\|_\infty\le2\cdot10^6\sqrt N,\qquad
       \|W\mathcal T_{Q-P}W\|\le N^{-1/8000}
\]
with \(W={\bf1}_{|p|\le N}J^{-1/2}\) on \(\Gamma\). The cost of removing the cutoff is at most \(200B^4 L/N\) by \(\|P\|_\infty\le10B^4 NL\). For \(k_0\in[0,\gamma)^2\) the ratio of the squared weights satisfies
\[
 \frac{J(p)}{J(p+k_0)}\le
    1+\frac{4B(1+|p+k_0|)}{J(p+k_0)}\le20 B
\]
by translating the squared norm. Therefore the norm of the error on every fiber is at most
\(20B(N^{-1/8000}+200B^4 L/N)<10^{-8}\) by (W2). This proves the two bounds of Lemma P. Now (W20) and §3 of NOTES.md, applied to \(\varepsilon=(1+\delta/2)(1-h^2 Q)\), give the asserted common gap. Formula (2) of NOTES.md with the new \(\gamma\) gives the period in (W1).

## 7. Checks and limits

**Proved, integer check.** The added junction margin uses [warped_junction.py](scripts/warped_junction.py) and its [output](output/warped_junction.txt), as detailed in §2.1. Only Theorem W and its use for the shorter lattice threshold in [lattice.md](lattice.md) need this additional check.

**Numerical.** [warped.py](scripts/warped.py) and its [output](output/warped.txt) test lattice covering, the shape and its interval averages, factorization, the logarithmic kernel bound, the two finite-rank errors, the trial and Schur comparisons, and (W14)–(W19) including reverse assignments. They also test the product geometry, weight comparison and orders of small parameters. These include synthetic vertices with high-precision local calculations for \(N=10^{200}+1\). A first trial of the transverse error test at \(N=10^{40}\) with cutoff \(d_0=h^{.08}\) failed a bound of \(h^{1.98}\). The proof uses the much slower variation in (W3). Testing (W10) exposed a missing \(QUP\) in the initial inverse calculation, included here. The inverses near \(z=-.2999\) can be very poorly conditioned, so tests for their algebraic identities also use relative residuals. Sampled larger slopes \(\nu=.01,.035\) entered the interval which the angular comparison has to exclude. We make no assertion of stability under arbitrary changes of spacing.

**Open.** The lattice argument in [lattice.md](lattice.md) extends the square construction to arbitrary sufficiently large prescribed lattices. There is still a power difference from the general area constraint in [area.md](area.md).

