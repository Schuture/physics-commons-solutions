# Angular matrices for the two polarizations

**Proved, with integer certificates.** Two changes per angular junction suffice to keep the needed gap for both polarizations. The changes are small in each physical Fourier coefficient, yet can change individual eigenvalues by order one in the angular problem. We use separate comparisons near and away from the origin of the offset plane. All statements and estimates in §§1–7 are **proved**, with the specified finite parts checked by integer arithmetic. Section 8 gives numerical tests and an obstruction to a direct use of the original angular lemma.

## 1. Matrices and statement

Let \(N\equiv1\bmod4,\ \log N\ge10^8,\ h=\pi/N,\ A=.3,\ \kappa=.259,\ r=\sqrt{1+\kappa h^2}\), and use indices modulo \(2N\). Set
\[
 e_j=(\cos(jh),\sin(jh)),\qquad
 t_m=A(-1)^m\operatorname{sgn}\cos(mh),\qquad K=(N-1)/2 .
\]
For a real list \(v\), write \(G(v)\) for the Hermitian circulant with eigenvalue \(v_m\) on the vector with entries \(\exp(\mathrm i mjh)\). The unmodified matrix has
\[
 G(t)_{j,k+N}=g_{k-j},\qquad
 g_l=
 \begin{cases}
 A\sin(\pi l/2)/(N\sin(lh/2)),& l\ \text{odd},\\
 0,&l\ \text{even}.
 \end{cases}                                                    \tag{1}
\]
Indeed the factor \((-1)^m\) translates by \(N\), and the inverse Fourier coefficients of the cosine sign follow by summing the geometric progression on \([-K,K]\) and subtracting the complementary sum. In particular \(g_N=A/N\), \(G(t)^2=A^2 I\), and \(G(t)\) has \(N+1\) positive and \(N-1\) negative eigenvalues. For \(1\le l<N\),
\[
 |g_l|\le A/l,\qquad |g_l|\le (.191/l)(1+.7(l/N)^2).              \tag{2}
\]
Use \(\sin(lh/2)\ge l/N\), then \(\sin v\ge v(1-v^2/6)\) and \(\pi^2/(24-\pi^2)<.7\).

Use the following modified lists and coefficients.
\[
 \begin{split}
 t^{\rm M}_m&=t_m-A\,{\bf1}_{\{K-1,K+1,-K+1,-K-1\}}(m),\\
 t^{\rm E}_m&=(t^{\rm M}_{m-1}+t^{\rm M}_{m+1})/2,\qquad
 \widetilde g_{k-j}=G(t^{\rm M})_{j,k+N}.
 \end{split}                                                     \tag{3}
\]
Here and throughout this file M labels TM, E labels TE. Both lists are even in \(m\). Consequently \(\widetilde g_l\) is real and even in \(l\). Direct Fourier inversion gives
\[
 |\widetilde g_l-g_l|\le .6/N,\qquad
 G(t^{\rm E})_{j,k+N}=-\cos((k-j)h)\,\widetilde g_{k-j}.           \tag{4}
\]
The second identity is why a *single* list of chord weights works.

For \(\xi\in\mathbb R^2\) and phases \(|\eta_j|=1\) set
\[
 x=|\xi|/h,\quad D_j=(|r e_j+\xi|^2-1)/h^2,\quad
 M(v)=D+\operatorname{diag}(\eta)G(v)\operatorname{diag}(\eta)^* .
\]
Use \(0\le x\le .500001\). On any finite direct sum of such spaces, let \(d_a\) and \(x_a\) denote the corresponding \(D_j\) and \(x\) in coordinate \(a\). Let \(B=B^*\) be specified row by row by any subset of unordered pairs
\[
 \mathcal I=\{\{i,l\}\subset\mathbb Z\setminus\{0\}:i-l\text{ odd}\}.
\]
For each pair used in row \(a\) allow one contribution to a column \(b\), satisfying
\[
 |B^{i,l}_{ab}|\le .191/|i-l|,\qquad
 |d_a+d_b-2\kappa-2(x_a-i)(x_a-l)|\le10^{-5}.                   \tag{5}
\]
Contributions may add in one entry. There is no phase hypothesis on \(B\).

**Lemma A (local stability, proved).** Let \(\mathcal M\) be the direct sum of \(M(t^{\rm M})\), or the direct sum of \(M(t^{\rm E})\), and \(J_*=\operatorname{diag}(1+|d_a|)\). In each of the following localizations,
\[
 \left\|J_*^{-1/2}(\mathcal M+B)J_*^{-1/2}z\right\|
                 \ \ge\ 10^{-4}\|z\|.                           \tag{6}
\]
* All offsets have \(0\le x\le10^{-5}\).
* All offsets have \(2\cdot10^{-6}\le x\le .500001\) and lie in a common regular box for each of the two signs of [the chord certificate](chords.md). The boxes for the two signs can differ. For each sign they cover \([0,.500002]\) with overlaps at least \(2\cdot10^{-6}\) between consecutive boxes, at most 50 boxes and no triple intersection.

Only the result about regular boxes in §3 and the comparison inequalities for them in §§4–6 use the angular estimates of §§A–C in the supplied `wg3-lower2d/angle.md`. The arguments are included here to make the dependence checkable.

## 2. Modified junctions at very small offsets

The phases commute with \(D\) and can be removed in each block for this calculation. In angular Fourier coordinates \(D\) has constant diagonal \(\kappa+x^2\) and nearest-neighbor hopping of modulus \(b=rx/h\), by expanding \(D_j\). A twist from the direction of \(\xi\) is harmless in the following argument.

In \(t\) there are two joins of equal consecutive positive values. In the coordinate \(m=K+s\) they are at \(s=0,1\) and their reflections under \(m\mapsto-m\). Other sites alternate. The local lists from (3), with reflection at the second join, are as follows.
\[
 \begin{array}{c|rrrrrrrr}
 s&-3&-2&-1&0&1&2&3&4\\ \hline
 t&-.3&.3&-.3&.3&.3&-.3&.3&-.3\\
 t^{\rm M}&-.3&.3&-.6&.3&0&-.3&.3&-.3\\
 t^{\rm E}&.3&-.45&.3&-.3&0&.15&-.3&.3
 \end{array}
\]
Call zero entries positive sites for the purpose of labeling. Each modified list has \(N-1\) isolated negative sites, and \(N+1\) positive sites with two adjacent pairs. In the E case, away from the joins the signs are those of \(-t\), and one of the two negatives at each join of \(-t\) becomes a positive site. For each list define \(v^0\) by replacing the negative sites by \(-A\) and the positive sites by \(A\), so \(M(v)\le M(v^0)\) for \(v=t^{\rm M},t^{\rm E}\), respectively. The negative coordinate space in the angular Fourier basis has form \(<-.0409 I\) even for \(M(v^0)\), since \(x\le10^{-5}\) and negative sites are never neighbors.

We prove that \(M(v)\) has a positive subspace of dimension \(N+1\) with form \(>u I\), where \(u=.230\) for M and \(u=.220\) for E. It suffices to subtract \(u+x^2\). Write
\[
 a=\kappa-u,\qquad p=.30+a,\qquad n=.30-a .
\]
Eliminate each negative coordinate of diagonal \(-(n+v')\) by completing the square. The Schur form on positive sites acquires
\[
              \frac{b^2}{n+v'} |z_j+\zeta z_k|^2                 \tag{7}
\]
between its two positive neighbors for a phase \(|\zeta|=1\). Here \(v'=0,.30,.15\) for negative entries \(-.30,-.60,-.45\), respectively. The extra direct edges of modulus \(b\) are exactly those between adjacent positive sites at the two joins. Positivity of this Schur form suffices by choosing the eliminated coordinates at the maximizing values.

Drop one nonnegative term (7) halfway down each of the two long alternating paths from one join to the other. Each resulting arm from a central pair has at least \(\lfloor N/8\rfloor\) ordinary links beyond the first two links. Indeed the starting sites of the joins are separated in each direction by at least \(N-2\), each link spans two sites, and the cuts can be taken at the nearest such link to the respective midpoint. All sites beyond a central pair have positive diagonal \(p\) on these arms. Eliminating an arm from the free end, if its outer part supplies additional diagonal \(y\) on the next site, the diagonal supplied across (7) to the preceding site is
\[
             F_{v'}(y)=\frac{b^2}{n+v'+b^2/(p+y)}.               \tag{8}
\]
This follows by minimizing in the next variable with cost \(p+y\) in addition to (7), independent of \(\zeta\).

For \(b>0\), the positive fixed point \(R\) of \(F_0\) satisfies
\[
 b^2=R(p+R)n/p,\qquad R\le 1.2 b,\qquad
 0\le R-F_0(y)\le (R-y)R/(p+R)\quad(0\le y\le R).
\]
Subtract the two fractions in (8) and use \(n(p+y)+b^2\ge b^2\). Thus each ordinary tail starting at zero supplies at least \(z=.999 R\), since \(b\le4\cdot10^{-6} N\) and
\[
 (R/(p+R))^{\lfloor N/8\rfloor}
       \le \exp[-\lfloor N/8\rfloor p/(p+R)]<.001 .
\]
This lower bound on the supplied diagonal holds also at \(b=0\), \(R=0\). The functions (8) are increasing. The two required products of diagonal entries of a central pair therefore have the lower bounds
\[
 \begin{array}{ll}
 {\rm M}: &(p+F_{.30}(z))(a+z)>b^2,\\
 {\rm E}: &(a+F_0(F_{.15}(z)))(a+.15+z)>b^2 . 
 \end{array}                                                    \tag{9}
\]
For E, the leftward path from site 1 first sees site 0 of value \(-.30\) and then, after the positive site \(-1\), site \(-2\) of value \(-.45\). This accounts for the order of the composition.

For an exact verification of (9), express \(b^2\) as above, clear the positive denominators and subtract the right side after multiplying by the same denominators. The resulting polynomials in \(R\) are printed as ascending rational coefficients by [junction_certificate.py](scripts/junction_certificate.py), with [output](output/junction_certificate.txt). The E polynomial has positive coefficients. For the M polynomial \(P\), both \(P(1+t)\) and \((1+t)^4 P(t/(1+t))\) have positive coefficients. These identities follow by multiplication, with the code verifying positivity by the binomial formula. This proves (9) for the whole half-line. The remaining \(2\)-by-\(2\) forms are positive definite, giving the stated subspace. Together with the negative space this proves invertibility of both \(M(v)\) and the upper comparison \(M(v^0)\), with the claimed dimensions. The argument is uniform even when the hopping parameter increases with \(N\).

## 3. Unmodified reference away from the origin

Here the reference on the M side is \(M(t)\). On the E side use \(M(t_{\cdot+1})\), unitarily equivalent by a diagonal change of phase in the vertex basis. We give details for \(M(t)\). In the table, for each applicable row \(sM(t)\) has all positive eigenvalues \(>u\), and \(M(t)\) is nonsingular with \(N+1\) positive eigenvalues.

| \(s\) | Closed range of \(x\) | \(u\) |
|---|---|---|
| \(+\) | \(0,.2501\) | .2200 |
| \(+\) | \(.2499,.4001\) | .1850 |
| \(+\) | \(.3999,.50001\) | .1809 |
| \(+\) | \(.4969,.50001\) | .1812 |
| \(-\) | \(0,.0901\) | .0409 |
| \(-\) | \(.0899,.2001\) | .0650 |
| \(-\) | \(.1999,.3001\) | .1200 |
| \(-\) | \(.2999,.4001\) | .1600 |
| \(-\) | \(.3999,.50001\) | .1800 |

At zero the claim follows from (1). At \(x>0\) use the same hopping representation as in §2. Remove the phase of the hopping, leaving a unit-modulus twist. The list \(t\) is \(N\)-periodic, alternating \(A,-A,\ldots,A\) in one period up to cyclic permutation. At an energy \(\kappa+x^2-z\), the two transfer matrices \(T_\pm\) have top row \(((-z\mp A)/b,-1)\) and bottom row \((1,0)\). Set \(w=\sqrt{A^2-z^2}\), using positive imaginary part if \(z>A\), and \(\alpha=\operatorname{arsinh}(w/(2b))\) with the branch through zero. The one-period trace is
\[
 \begin{split}
 \Delta&=\operatorname{tr}(T_+(T_-T_+)^{(N-1)/2})\\
 &=(-1)^{(N-1)/2}
 \left(-\frac{z\sinh(N\alpha)}{b\sinh\alpha}
       -\frac{A\cosh(N\alpha)}{b\cosh\alpha}\right).
 \end{split}                                                     \tag{10}
\]
Use the continuous value at \(w=0\). The determinant of \(T_-T_+\) is one and its trace is \(-2\cosh(2\alpha)\). Thus the two expressions for (10) satisfy the same order-two recurrence in \((N-1)/2\) at fixed \(b,z\), with equal initial values at 0 and 1 by multiplication. If \(|\Delta|>2\) the eigenvalues of the two-period transfer avoid the unit circle, excluding every twist.

Take the two applicable signs in the table and let
\(\kappa+x^2-u_+\le z\le\kappa+x^2+u_-\). For \(0<x\le.04\) one has \(z\ge.039\). If \(z\le A\), the terms reinforce each other and
\[
 |\Delta|/2\ge \pi z/(2rx)>1
\]
by \(\sinh(N\alpha)\ge N\sinh\alpha\). If \(z>A\), then \(z\le.2999+x^2\), so \(|w|\le.78 x\), \(0<-i\alpha\le .4h\). The cosine term reinforces the first, and \(\sin(-iN\alpha)\ge(-iN\alpha)/2\) gives \(|\Delta|/2\ge\pi z/(4rx)>1\).

For \(.04\le x\le.50001\) use
\[
 T=\pi^2(A^2-z^2)/(4x^2),\quad S(T)=\sum_{j=0}^\infty T^j/(2j+1)!,
 \qquad F=\frac{\pi z}{2x} S(T).
\]
The first half-quotient \(z\sinh(N\alpha)/w\) differs from \(F\) by \(<10^{-8}\). Indeed \(|w|\le1,\ |\Re (\pi w/(2x))|\le12\), and
\[
 |N\alpha-\pi w/(2x)|\le 10^5 h^2|w|.
\]
Use \(|\operatorname{arsinh}v-v|\le2|v|^3\) on the two axes up to modulus .1 by integrating the derivative, together with \(r-1\le h^2\). The derivative of \(\sinh\) on the intervening segment has modulus \(<10^6\). The other half-quotient is nonnegative for real \(\alpha\) and has modulus \(<10h\) for imaginary \(\alpha\).

On \(T>-\pi^2\), \(S\) is positive increasing and \(\log S\) is concave. To see this solve \(v''=Tv,\ v(0)=0,\ v'(0)=1\) on \([0,1]\). Then \(v(1)=S(T)\), and \(v\) is positive on \((0,1]\) by the sine or hyperbolic sine expression. Differentiating the equation for \(m=v'/v\) gives
\[
       (v^2 m_T)'=v^2,\qquad (v^2 m_{TT})'=-2v^2 m_T^2.
\]
There is no boundary term at 0 by the convergent power series for \(v\), which also justifies integration of these derivatives of \(m\) to compute the derivatives of \(\log S\). Hence \(\log F\) is concave in \(z^2\), so it suffices to check \(T\ge-7\) and \(F>1.0001\) at the two endpoints.

[primary.py](scripts/primary.py) verifies this by integers ([output](output/primary.txt)). On each closed interval \([l,r']\) of length \(10^{-5}\) in \(x\), for the endpoint function \(z(x)\) it uses \(z(l)/r'\) for the lower ratio bound and \(A^2-z(r')^2\) for the lower numerator in \(T\). Use \(r'\) in the denominator for a nonnegative numerator and \(l\) otherwise, with the corresponding lower or upper \(\pi\) bound. Round \(T\) down in units \(10^{-7}\) and use the partial series through \(j=7\), a lower bound by positivity or the alternating remainder at \(T\ge-7\). The inequalities \(3.141592<\pi<3.141593\) are checked there using the arctangent series and the tangent addition formula for \(4\arctan(1/5)-\arctan(1/239)=\pi/4\). This proves (10) excludes the required energies. The inertia is constant along each ray from the origin by the gap at zero energy.

## 4. One-sided diagonal bounds

We now specify the functions \(m(y)\) used for a comparison at \(y=sD_j\), first for a general inverse estimate. Suppose
\[
       L=Y+H,\quad Y=sD-cI,\quad H=H^*,\quad \|H\|\le A_0,\quad
                 L^{-1}\le I/u .
\]
For \(\tau>0,\ \theta=\tau/(1+\tau),\ v=y-c\), set
\[
 m(y)=\max\left(0,
 \frac{v+(1+1/\tau)A_0^2/u-u(1-\theta/4)}
      {v^2-uv+A_0^2/\tau+\theta u^2/4}\right).                    \tag{11}
\]
Then \(L^{-1}\le m(sD)\). In fact, for real diagonal \(Q\),
\[
 L^{-1}=2Q-QLQ+(I-QL)L^{-1}(I-LQ).
\]
Use \(I/u\) on the right. The terms linear in \(H\) after multiplication by \(u\) are
\(-R H Q-Q H R\), \(R=I-(Y-u/2)Q\), bounded above by \(\tau R^2+(A_0^2/\tau)Q^2\) by the square inequality. Using also \(H^2\le A_0^2 I\), the resulting bound per coordinate at \(Q_{jj}=q\) is
\[
 2q-vq^2+u^{-1}\big[(1-vq)^2+
      (1+1/\tau)A_0^2q^2+\tau(1-(v-u/2)q)^2\big].
\]
The minimizing \(q\) equals \(v-u(1-\theta/2)\) divided by the denominator of (11). This proves the formula by substitution and clipping negative values. The denominator is \(>.08\) for all parameters below.

For a regular box take \(L=sM(t)\) (or the phase change in §3), \(A_0=.30,\ c=0,\ \tau=.36\) for \(+\) and \(.92\) for \(-\), and the applicable \(u\) of §3 specified by the certificate. Some regular plus boxes use the separate bound of §5 instead.

On the origin box \(0\le x\le10^{-5}\), use
\[
 \begin{array}{c|c|c|c|c|c}
    & L & A_0 & c & u &\tau\\ \hline
  +\ {\rm M}& M(t^{\rm M}) & .450&.150&.230&.35\\
  +\ {\rm E}& M(t^{\rm E}) & .375&.075&.220&.35\\
  -\ \text{either}&-M(v^0)&.300&0&.0409&.92 .
 \end{array}                                                     \tag{12}
\]
The first two bounds on \(H\) follow by translating the ranges \([-.6,.3]\), \([-.45,.3]\) of the multipliers by \(c\). The inverse hypotheses follow from §2. The choice in the last row is legitimate since \(-M(v)\ge-M(v^0)\) and the two have identical inertia. In particular any positive subspace remaining after subtracting a diagonal cost from \(-M(v^0)\) still works for \(-M(v)\). This avoids using a large norm bound on the negative side near the narrow gap of size .041.

For every such choice, if \(C\) is nonnegative diagonal and \(C m(sD)<I\), the positive dimension of \(L\) is preserved under \(L\mapsto L-C\). Indeed \(C^{1/2} L^{-1}C^{1/2}<I\) excludes a kernel of \(L-t'C\) for \(0\le t'\le1\) by multiplying any kernel equation by \(C^{1/2}L^{-1}\) or using the determinant. The positive dimension is constant by continuity.

## 5. A trial subspace near the half step

For some regular boxes with \(s=+\), \(.4699\le x\le.50001\), use the following \(m(y)\) in place of (11). Take the maximum of zero and every applicable entry, with \(d(y)\) the distance to \([.00899,.00991]\).

| Closed range of \(y\) | Entry |
|---|---|
| \([-.292,.30991]\) | \(1/(\sqrt{.19098^2+d(y)^2}-.04701)\) |
| \([.30899,.91]\) | \(1/(y-.113)\) |
| \([.91,1.55]\) | \(1/(y-.53)\) |
| \([1.55,3.1]\) | \(1/(y-.91)\) |
| \([3.1,6.6]\) | \(1/(y-1.41)\) |
| \([6.6,\infty)\) | \(1/(y-1.05)\) |

We need the conclusion at the end of §4 about \(M(t)-C\). Remove the phases. The two vertex parities decouple by (1). In each parity choose \(j\) with \(jh=\arg\xi+\pi/2+h/2+\alpha\bmod 2\pi,\ |\alpha|\le h\), and take two lists
\[
 j_n=j-2n,\qquad k_n=j+N-1+2n,\qquad 0\le n\le m_0=(N-1)/4 .
\]
These are distinct, the cross distances ranging from \(N-1\) to \(2N-2\). Their \(D\) entries are
\[
 \kappa+x^2+(2rx/h)\sin((2n-1/2)h\mp\alpha).
\]
At \(n=0\) call the two energies \(T\pm t'\) in either order, \(t'\ge0\). Then
\[
 T=\kappa+x^2-(2rx/h)\sin(h/2)\cos\alpha\in[.00899,.00991],
 \qquad t'\le2x+10^{-8}.
\]
The mean differs from \(.009+(x-.5)^2\) by \(<10^{-8}\). At \(1\le n\le4\) the entries are \(T+4nx\pm t'\) within \(10^{-8}\) by the sine and cosine remainders. Both lists increase up to the last term since the largest argument is at most \(\pi/2\).

Retain all coordinates at \(n\ge1\) and a single central unit vector, as follows.

* When \(t'\le.30\), keep the top eigenvector of the central pair in \(M(t)\). Its eigenvalue is at least \(T+\sqrt{.19098^2+(t')^2}\), by \(g_1>.19098\), \(g_N>0\). Both central \(y\)'s are in the first row of the table and have \(d(y)\le t'\), so \(Cm(D)<I\) leaves the form \(>.056\) on this vector. The energies at level 1, at 2 and 3, and from 4 on are respectively in \([1.55,3.1],[3.1,6.6],[6.6,\infty)\). The corresponding bounds on \(D-C\) from below are \(.91,1.41,1.05\).
* When \(t'>.30\), keep the coordinate with \(y=T+t'\ge.30899\). It has \(D-C>.113\). The entries at level 1 exceed .91 and at all later levels exceed 1.55 by the bound on \(t'\). Hence \(D-C\) there is at least .53 at 1 and .91 thereafter.

Use five groups \(0,1,2,3,\{n\ge4\}\). After including the central diagonal block of \(G(t)\) in the central lower bound (or dropping its positive diagonal for the single coordinate), the remaining block norms are at most the entries of
\[
 W=10^{-4}\begin{pmatrix}
 1&1911&637&383&579\\
 1911&637&383&273&498\\
 637&383&273&213&443\\
 383&273&213&174&403\\
 579&498&443&403&3001
 \end{pmatrix}.
\]
For \(n,l\le3,\ n+l\ne0\) the cross-list norm is \(|g_{2(n+l)-1}|\le.191/(2(n+l)-1)\) by the small-angle sine bound and \(2A/\pi<.191\). The within-list norm is at most \(2A/N\) because the separation on a list is \(\le N/2\). The last diagonal block costs at most \(A\). From \(n\le3\) to the last block the within-list part costs at most \(2A/\sqrt N\). The cross-list part has squared norm \(\sum_{l=4}^{m_0}|g_{2(n+l)-1}|^2\) by disjoint supports of the two rows. By (2), \((1+.7u^2)^2\le1+2u^2\) for \(0\le u\le1\), and a reciprocal-square integral with first term, this is at most
\[
 .191^2\left(1/v^2+1/(2v)+2/N\right),\qquad v=2n+7 .
\]
Taking square roots and adding \(2A/\sqrt N\) gives the last column bounds.

The lower bounds on the form are thus given by \(\operatorname{diag}(a)-W\) on the vector of the five group norms, with \(10^4a\) equal, respectively, to
\[
 (560,9100,14100,14100,10500),\qquad(1130,5300,9100,9100,9100).
\]
These matrices are positive definite. Multiplying their \(10^4\) multiples by
\[
 (471922,111167,26642,16982,46440)^T,\qquad
 (14176,6450,1553,1055,2219)^T
\]
respectively gives strictly positive entries by integer arithmetic. Conjugate on both sides by the diagonal of that positive vector to obtain positive diagonals exceeding the absolute sums off diagonal. The two trial spaces together have dimension \(2(1+2m_0)=N+1\). This proves the required comparison.

## 6. Combining the two comparisons

Here is the precise input from [chords.md](chords.md). On each box for one sign \(s\) there is a fixed \(m\) as above and a nonnegative function \(f\) positive wherever \(m>0\). Uniformly for \(x\) in that box, \(y\) real, and all \(|e_{il}|\le10^{-5}\), it satisfies
\[
 \begin{split}
   m(y)\left(\sum_{\{i,l\}\in\mathcal I}
       \frac{.191}{|i-l|} f\big(s(2\kappa+2(x-i)(x-l))-y+e_{il}\big)
      +.0002(1+|y|)f(y)\right)
   \le .9999 f(y).
 \end{split}                                                     \tag{13}
\]
In the origin case use (12), using the first regular minus box for its last row. In a regular localization initially replace \(\mathcal M\) by its reference in §3. Denote by \(\mathcal R\) this regular reference or the actual \(\mathcal M\) in the origin case. We prove a weighted lower bound .0002 for \(\mathcal R+B\).

For each sign separately set \(m_a=m(s d_a)\), \(f_a=f(s d_a)\) and \(K'=|B|_{\rm ent}+.0002 J_*\), with entrywise moduli. By (5), (13),
\[
             m_a\sum_b K'_{ab} f_b\le .9999 f_a .
\]
The matrix \(m^{1/2} K' m^{1/2}\), writing \(m\) for the nonnegative diagonal, has norm at most .9999. On the support of \(m\) test on the positive vector \(f_a/\sqrt{m_a}\), taking the largest ratio to that vector in any eigenvector estimate. Other rows and columns vanish. By continuity in this finite-dimensional setting we may replace \(m\) by \(m'=m+\nu I\) for sufficiently small \(\nu>0\), retaining norm \(<1\). Thus \(v=(I-m'K')^{-1}\mathbf1\) exists and is positive by the geometric series, since \(m'K'\) is similar to the corresponding symmetric matrix.

Define \(C_s\) with diagonal \((K'v)_a/v_a\). Then \(C_s m<I\) and
\[
                     \pm B+.0002 J_*\le C_s .
\]
The order bound follows by using \(2|z_a z_b|\le(v_b/v_a)|z_a|^2+(v_a/v_b)|z_b|^2\) in the form. By §§4–5, \(s\mathcal R-C_s\) has at least the positive dimension of \(s\mathcal R\), including the case where the negative sign uses an upper comparison for \(\mathcal R\). On this positive space \(s(\mathcal R+B)>.0002J_*\) in form sense. Taking the images by \(J_*^{1/2}\) gives complementary dimension bounds for eigenvalues of the weighted matrix above .0002 and below \(-.0002\). This proves the weighted bound, since any space of dimension exceeding the number of eigenvalues above a threshold meets the spectral space at or below it.

## 7. Restoring the modified lists away from zero

For M the difference from the regular reference comes from four modes in (3). For E, \(t^{\rm E}\) differs from \(t_{\cdot+1}\) by the average of the two translates of the correction in (3), together with \((t_{\cdot-1}-t_{\cdot+1})/2\). The last difference vanishes except at the four sites of the two joins. Thus in either case the entries of each matrix difference in vertex coordinates have modulus at most \(3/N\).

For \(x\ge2\cdot10^{-6}\),
\[
                 \sum_{j=0}^{2N-1}\frac1{1+|D_j|}
                   \le 100(1+x^{-1}\log N).                          \tag{14}
\]
In fact \(D_j=\kappa+x^2+2b\cos(jh-\arg\xi)\). The distance \(v\le\pi/2\) in angle to the nearer cosine zero gives \(|\cos|\ge2v/\pi\). Use \(1+|D_j|\ge .48+4xv/(\pi h)\). At most eight points have \(v\) in any one interval \([nh,(n+1)h)\), by spacing. Sum the harmonic bound. By Cauchy–Schwarz the weighted norm of the difference is therefore at most \(300(1+x^{-1}\log N)/N<10^{-6}\). This deduction is uniform in the phases, offsets, and number of blocks. Together with §6 this proves (6).

## 8. Literal substitution and checks

**Refuted (angular lemma with the unmodified TE weights).** Substituting \(-\cos(lh)g_l\) for \(g_l\) in the reference angular gap assertion fails. Its Fourier list \((t_{m-1}+t_{m+1})/2\) equals \(-t_m\) except for the four sites of the joins, where it is zero. At \(x=0\) the matrix thus has \(N-3\) negative eigenvalues after adding \(\kappa\). At \(x=10^{-5}\) it has \(N-1\), by the same estimate (14) relative to \(M(t_{\cdot+1})\) and §6 with \(B=0\). The whole interpolation between the two matrices at this latter offset stays invertible by the weighted norm bound. Continuous variation of the offset from zero therefore forces a zero eigenvalue for the unmodified TE angular problem. This refutes that transfer of the proof. The argument by itself does not determine the spectrum of the original medium with all nonshared chords present.

**Numerical.** [angular_test.py](scripts/angular_test.py) tests the two lists, the translation bound, (7)–(9), (11)–(12), (14) and the change in count, including finite-matrix comparisons for \(N=41,81,129\), all well below theorem size. See the [log](output/angular_test.txt). The first version of one diagnostic discarded imaginary parts even for the shifted regular comparison. It now keeps the complex circulant and checks its diagonal unitary equivalence. The proof and integer checks use the exact equivalence. [polygon_algebra.py](scripts/polygon_algebra.py) and [pair_bounds.py](scripts/pair_bounds.py), from the supplied seed, test (10), the regular inverse estimate, hyperbola tails, the trial space and its costs ([first](output/polygon_algebra.txt), [second](output/pair_bounds.txt)). Only the integer checks explicitly invoked in the proof are used for certification.

**Numerical example of the crossing.** [levels.py](scripts/levels.py) takes \(N=81\), positive real phases and \(\xi=(bh^2/r,0)\) with \(b=0,.0025,\ldots,.4\). It tracks the ordered eigenvalues numbered \(N-3\) through \(N\), starting at one, and checks the Fourier basis change. In unmodified TE, numbers \(N-2,N-1\) first become negative on this grid at \(b=.2175\). In both corrected problems number \(N-1\) stays below \(-.04\) and number \(N\) stays above .22 on the grid. These are [angular eigenvalues](output/levels.txt) alone. Passing from this effect to spectral points for unmodified physical dielectrics is a separate issue addressed for two variants in [raw.md](raw.md).

