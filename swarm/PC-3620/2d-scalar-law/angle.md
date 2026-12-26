# Angular matrix and the comparison for additional chords

**Proved, with an integer certificate.** This part concerns finite matrices. It gives the gap of the angular matrix, and a stability criterion which takes account of the signed inverse on *both* sides of its gap. The certificate works with absolute values of the additional chord coefficients. There is no phase or cancellation assumption on those coefficients.

## A. The angular matrix (proved)

Use the following hypotheses for the angular argument. The final [range extension](range17.md) §1 checks the same proof for the slightly larger bound \(h\le1.04\cdot10^{-12}\).
\[
 A=3/10,\quad \kappa=259/1000,\quad N\equiv1\bmod4,\quad h=\pi/N\le10^{-14},
 \qquad r=\sqrt{1+\kappa h^2}.
\]
Use indices modulo \(2N\). Let \(e_j=(\cos(jh),\sin(jh))\), \(v_j^*=r e_j\), and
\[
 g_l=
 \begin{cases}
 \displaystyle\frac{A\sin(\pi l/2)}{N\sin(lh/2)},& l\text{ odd},\\
 0,&l\text{ even}.
 \end{cases}\qquad G_{j,k+N}=g_{k-j}.
\]
In particular \(G_{jj}=g_N=A/N\). This real symmetric matrix has discrete Fourier multiplier
\(A(-1)^m\operatorname{sgn}\cos(mh)\).
Indeed the positive half of the cosine sign consists of the \(N\) consecutive indices centered on zero. Summing the two geometric progressions for its sign gives \(g_l\) on inversion after removing the factor \((-1)^m\). Thus \(G^2=A^2 I\).

For a planar offset \(\xi\), set \(x=|\xi|/h\), let \(|\eta_j|=1\), and set
\[
 D_{jj}=\frac{|v_j^*+\xi|^2-1}{h^2},\qquad
 M=D+\operatorname{diag}(\eta)G\operatorname{diag}(\eta)^*.
\]
The following table states one-sided gaps of \(M\). In a row with sign \(s\), **every positive eigenvalue of \(sM\) is greater than \(u\)**. Also \(M\) is nonsingular. Intervals include both endpoints. These bounds are used only up to \(x=.50001\).

| \(s\) | interval in \(x\) | \(u\) |
|---|---|---|
| + | \(0,.2501\) | .2200 |
| + | \(.2499,.4001\) | .1850 |
| + | \(.3999,.50001\) | .1809 |
| + | \(.4969,.50001\) | .1812 |
| − | \(0,.0901\) | .0409 |
| − | \(.0899,.2001\) | .0650 |
| − | \(.1999,.3001\) | .1200 |
| − | \(.2999,.4001\) | .1600 |
| − | \(.3999,.50001\) | .1800 |

### A.1 Discriminant

Conjugate the vertex phases away. At \(x=0\) the claim follows directly from \(G^2=A^2 I\). For \(x>0\), take the discrete Fourier transform in the vertex label. In these coordinates, after subtracting \(\kappa+x^2\), the diagonal is the multiplier just found and the hopping to either neighbor has modulus \(b=rx/h\). A linear phase change makes the hopping real, with a unit-modulus twist after \(2N\) steps. The multiplier is \(N\)-periodic and in each period alternates \(A,-A,A,\ldots,A\), up to cyclic permutation. Here \(N\equiv1\bmod4\) gives the double **positive** value across the join.

At energy \(-z\) for this subtracted matrix, let \(T_\pm\) have top row \(((-z\mp A)/b,-1)\) and bottom row \((1,0)\). Put \(2b\sinh\alpha=\sqrt{A^2-z^2}\), where for \(z>A\) we take \(\alpha=i\arcsin(\sqrt{z^2-A^2}/(2b))\) in the range used below. The trace of a period transfer is
\[
 \Delta=\operatorname{tr}(T_+(T_-T_+)^{(N-1)/2})
 =(-1)^{(N-1)/2}\left\{
   -\frac{z\sinh(N\alpha)}{b\sinh\alpha}
   -\frac{A\cosh(N\alpha)}{b\cosh\alpha}\right\}.                 \tag{A1}
\]
Use continuous limits at zero. In fact the trace of \(T_-T_+\) is \(-2\cosh(2\alpha)\) and its determinant is one. Both expressions satisfy the resulting second order recurrence in \((N-1)/2\) and agree at 0 and 1 (with \(b,z\) held fixed). If \(|\Delta|>2\), the transfer over two periods has no eigenvalue of modulus one. This excludes every twist.

To exclude the energy interval between \(-u_-\) and \(u_+\) for \(M\), let \(z\) run from \(\kappa+x^2-u_+\) to \(\kappa+x^2+u_-\), using any applicable rows. For \(0<x\le.04\), \(z\ge .039\). If \(z\le A\), the two terms in (A1) have the same sign within the braces and \(\sinh(N\alpha)\ge N\sinh\alpha\), so \(|\Delta|/2\ge\pi z/(2rx)>1\). For \(z>A\), \(z\le .2999+x^2\) gives \(\sqrt{z^2-A^2}\le.78x\). Thus \(0<-i\alpha\le .4h\), the cosine term helps, and \(\sin(-i N\alpha)\ge (-i N\alpha)/2\). This gives \(|\Delta|/2\ge\pi z/(4rx)>1\).

### A.2 Uniform check away from \(x=0\)

For \(x\ge .04\), put
\[
 T=\frac{\pi^2(A^2-z^2)}{4x^2},\qquad
 S(T)=\sum_{j\ge0}\frac{T^j}{(2j+1)!},\qquad
 F(z,x)=\frac{\pi z}{2x}S(T).
\]
The endpoint bounds below give \(T\ge-7\) everywhere, since \(T\) decreases in \(z>0\). The first quotient in (A1), with positive sign and divided by two, differs from \(F\) by \(<10^{-8}\), uniformly here. To see this, write \(w=\sqrt{A^2-z^2}\), so \(|w|\le1\) and \(|\Re(\pi w/(2x))|\le12\). Since \(1\le r\le1+h^2\), and \(|\operatorname{arsinh} v-v|\le2|v|^3\) for real or imaginary \(v\) of modulus at most \(1/10\) (integrate the derivative),
\[
 |N\alpha-\pi w/(2x)|\le 10^5 h^2|w|.
\]
The first half-quotient is \(z\sinh(N\alpha)/w\). The derivative of \(\sinh\) along the comparison segment has modulus \(<10^6\), which proves the estimate including the limit at \(w=0\). The second half-quotient is nonnegative for real \(\alpha\), and has modulus \(<10h\) for imaginary \(\alpha\).

The minimum of \(F\) on the \(z\)-interval is at an endpoint. Here is a proof to avoid assumptions about where band extrema occur. For \(T>-\pi^2\), solve \(v''=Tv\), \(v(0)=0\), \(v'(0)=1\) on \([0,1]\). Then \(v(1)=S(T)\), \(v>0\) on \((0,1]\) by the elementary sine or hyperbolic sine formula. For \(m=v'/v\), differentiating the Riccati equation twice in \(T\) gives
\((v^2 m_{TT})'=-2v^2 m_T^2\). The boundary term at 0 vanishes by the convergent power series. Hence \(\log S(T)\) is concave by integrating \(m_{TT}\) from 0 to 1. In the same way \((v^2m_T)'=v^2\) gives monotonicity of \(S\). Thus \(\log F\) is concave as a function of \(z^2\).

**Exact finite verification.** [primary.py](scripts/primary.py) checks the two endpoint families in the table, starting at \(x=.04\), on closed intervals of length \(10^{-5}\). Its [output](output/primary.txt) gives the minimum of the lower bounds in each row. For each interval \([a,b]\) it uses \(z(a)\) to bound the prefactor from below and \(z(b)\) to bound \(A^2-z^2\) from below. To bound \(T\) from below use \(b\) in the denominator if the numerator is nonnegative, \(a\) otherwise, with the corresponding bound on \(\pi\). Round \(T\) down to a multiple of \(10^{-7}\). At this lower value \(\ge-7\), the partial sum through \(j=7\) bounds \(S\) from below by positivity or the alternating remainder. The code compares the rational lower bound on \(F\) to \(1.0001\) by integer arithmetic. The only bounds used on \(\pi\) are \(3.141592<\pi<3.141593\), also checked there by the arctangent series. The identity for this check follows by taking the tangent of \(4\arctan(1/5)-\arctan(1/239)\), an angle in \((0,\pi/2)\). This proves \(|\Delta|>2\) and the table.

## B. One-sided inverse domination (proved)

Let \(s\in\{1,-1\}\), \(L=sM=Y+J\), where \(Y=sD\) and \(J^2=A^2 I\). For a row of the table, \(L^{-1}\le I/u\) as quadratic forms. Choose \(\tau=.36\) for \(s=1\) and \(\tau=.92\) for \(s=-1\), and put \(\theta=\tau/(1+\tau)\). Define
\[
 m(y)=\max\left(0,\frac{y+(1+1/\tau)A^2/u-u(1-\theta/4)}
               {y^2-yu+A^2/\tau+\theta u^2/4}\right).
                                                               \tag{A2}
\]
Then
\[
                   s M^{-1}\le m(sD),\qquad 0\le m(y)\le 50 .
                                                               \tag{A3}
\]
In particular \(m(y)=0\) for \(y\le-6\). For any real diagonal \(Q\),
\[
 L^{-1}=2Q-QLQ+(I-QL)L^{-1}(I-LQ).
\]
Use the bound \(I/u\) in the last term, and \(J^2=A^2I\). The terms linear in \(J\), multiplied by \(u\), are \(-R J Q-Q J R\) with \(R=I-(Y-u/2)Q\). By the square inequality these are bounded above by \(\tau R^2+(A^2/\tau)Q^2\). This gives a diagonal bound, at \(y\) and \(Q_{jj}=q\), of
\[
 2q-yq^2+u^{-1}\left[(1-yq)^2+(1+1/\tau)A^2 q^2+
                   \tau(1-(y-u/2)q)^2\right].
\]
The coefficient of \(q^2\) is \((1+\tau)/u\) times the denominator in (A2), which is \(>.08\) before this multiplication. The minimizing \(q\) is \((y-u(1-\theta/2))\) divided by that denominator. Substitution and increasing negative values to zero give (A2). Taking \(q=0\) gives the stated upper bound.

### B.1 A stronger positive comparison near \(x=1/2\) (proved)

In the range \(.4699\le x\le.50001\) we will use a different \(m\) for the plus sign in some intervals. Here is precisely the property we need. Given a nonnegative diagonal \(C\) with \(C m(D)<I\), **\(M-C\) has a positive subspace of dimension \(N+1\)**. This is the positive dimension of \(M\). Indeed it is constant by the gap along the segment of offsets from 0, and at 0 it follows from \(G^2=A^2I\), \(\operatorname{tr}G=2A\) and \(\kappa<A\). This property suffices for the inertia argument, with no inverse bound needed for the new \(m\).

The function \(m\) is the maximum of zero and the following candidates wherever their ranges apply, including both endpoints. In the first row \(d(y)\) means distance to \([.00899,.00991]\).

| range of \(y\) | candidate |
|---|---|
| \([-.292,.30991]\) | \(\displaystyle 1/(\sqrt{.19098^2+d(y)^2}-.04701)\) |
| \([.30899,.91]\) | \(1/(y-.113)\) |
| \([.91,1.55]\) | \(1/(y-.53)\) |
| \([1.55,3.1]\) | \(1/(y-.91)\) |
| \([3.1,6.6]\) | \(1/(y-1.41)\) |
| \([6.6,\infty)\) | \(1/(y-1.05)\) |

Call this choice **(A3p)**. It satisfies \(0\le m<7\). The idea is to keep one vector in a central pair and to keep all the positive outer levels on both sides. One allocates some of each outer level's energy to controlling the interactions with the central pair. The denominator of each candidate gives an upper bound on \(C_{jj}\) in its range.

**Levels.** Conjugate away the phases. The two parities are independent since \(G_{jk}=0\) when \(j-k\) is odd. In each parity choose \(j\) such that
\[
 jh=\arg\xi+\pi/2+h/2+\alpha\pmod{2\pi},\qquad |\alpha|\le h .
\]
Use indices \(j_n=j-2n,\ k_n=j+N-1+2n,\ 0\le n\le m_0=(N-1)/4\), in that parity, all distinct modulo \(2N\) as the distances between the two lists are from \(N-1\) to \(2N-2\). Their diagonal entries of \(D\) are
\[
           \kappa+x^2+(2rx/h)\sin((2n-1/2)h\mp\alpha)
\]
respectively. Write the central two as \(T\pm t\) in some order with \(t\ge0\). Then
\[
 \begin{split}
  T&=\kappa+x^2-(2rx/h)\sin(h/2)\cos\alpha\in[.00899,.00991],\\
  t&\le 2x+10^{-8}.
 \end{split}
\]
Indeed \(T\) differs from \(.009+(x-.5)^2\) by \(<10^{-8}\) by the sine and cosine remainders. At \(1\le n\le4\) the two entries equal \(T+4nx\pm t\) within \(10^{-8}\) by the same remainders. For each list the entries increase through \(m_0\) since the largest sine argument is at most \(\pi/2\).

Retain both coordinates at \(n\ge1\), and just one unit vector at 0.

* For \(t\le .30\) take the top eigenvector of the central pair in \(M\). Its eigenvalue is at least \(T+\sqrt{.19098^2+t^2}\), since \(g_1> .19098\) and \(g_N>0\). Both central energies \(y\) lie in the first range with \(d(y)\le t\). Thus the quadratic form of the central pair in \(M-C\) on this vector is \(>.056\). The values of \(D\) at levels 1, at 2 and 3, and at all later levels belong respectively to \([1.55,3.1],[3.1,6.6],[6.6,\infty)\). The lower bounds on \(D-C\) there are \(.91,1.41,1.05\).
* For \(t>.30\) retain the coordinate of energy \(T+t\ge .30899\). The central bound for \(M-C\) is \(>.113\). At 1 we have \(D>.91\), and at \(n\ge2\), \(D>1.55\), using the bound for \(t\) above. Thus \(D-C\) is at least .53 at 1 and .91 thereafter.

**Interactions.** Group the retained coordinates at \(0,1,2,3\) and \(n\ge4\) into five blocks. Put
\[
 W=10^{-4}
 \begin{pmatrix}
 1&1911&637&383&579\\
 1911&637&383&273&498\\
 637&383&273&213&443\\
 383&273&213&174&403\\
 579&498&443&403&3001
 \end{pmatrix}.
\]
After counting the central block of \(G\) in the central estimate, the other block norms of \(G\) are at most the entries of \(W\). Indeed, for \(0\le n,l\le3\), \(n+l\ne0\), the part joining the two different lists has norm \(|g_{2(n+l)-1}|\le.191/(2(n+l)-1)\), and the part within the lists has norm \(\le2A/N\). The final diagonal block costs at most \(A\). For a row block \(0\le n\le3\) against all \(l\ge4\), the within-list norm is at most \(2A/\sqrt N\), by bounding each entry by \(2A/N\) using \(|l-n|\le m_0\). The other part has squared norm
\(\sum_{l=4}^{m_0}|g_{2(n+l)-1}|^2\), since its two rows have disjoint support. Using the coefficient bound \(.191(1+.7(q/N)^2)/q\) for \(1\le q<N\) proved in [polygon.md](polygon.md) §2 by the sine remainder, this is at most
\[
 .191^2\left(\frac{1}{p^2}+\frac{1}{2p}+\frac{2}{N}\right),
 \qquad p=2n+7.
\]
Use the first term plus the integral for the reciprocal odd squares, and \((1+.7v^2)^2\le1+2v^2\) on \([0,1]\). Taking the square root and adding the other part costs less than
\(.191\sqrt{1/p^2+1/(2p)}+.00001\), within the last column of \(W\).

Consequently \(M-C\) on the trial subspace is bounded below in quadratic form by applying \(\operatorname{diag}(a)-W\) to the vector of the five block norms. In the two cases the vectors \(10^4a\) are
\[
 (560,9100,14100,14100,10500),\qquad (1130,5300,9100,9100,9100).
\]
These symmetric matrices with nonpositive off-diagonals are positive definite. Multiplication by
\[
 (471922,111167,26642,16982,46440)^T,\qquad
 (14176,6450,1553,1055,2219)^T
\]
respectively gives strictly positive entries by integer multiplication. Conjugating on both sides by the diagonal of the respective vector thus gives strict diagonal dominance with positive diagonal. This proves the claim, since \(2(1+2m_0)=N+1\). The argument uses only the indicated bounds on the diagonal levels and \(G\), a fact used in the variable-spacing variant.


## C. Stability in offset intervals (proved, using the chord certificate)

Consider any **finite** direct sum \(\mathcal M\) of matrices \(M\) for the same \(N\) and different offsets, including possible multiplicities. Index its coordinates by \(a\), write \(x_a=|\xi_a|/h\) and \(d_a=D_{aa}\). Suppose \(B=B^*\) is an additional matrix with the following row description. Row \(a\) is a sum of contributions indexed by a subset of
\[
 \mathcal I=\{\{i,j\}: i,j\in\mathbb Z\setminus\{0\},\quad i-j\text{ odd}\}.
\]
There is at most one contribution for each unordered pair. A contribution to column \(b\) satisfies
\[
 |\text{coefficient}|\le \frac{.191}{|i-j|},\qquad
 \left|d_b+d_a-2\kappa-2(x_a-i)(x_a-j)\right|\le10^{-5}.
                                                               \tag{A4}
\]
The assignment of pairs may change from row to row. Phases are unrestricted. More generally (A4) may use a number \(x'_a\) in place of \(x_a\), provided it is in the same two comparison intervals specified below.

The [chord certificate](chord_certificate.md) proves the following statement for each sign \(s\). There is a list of at most 50 closed intervals covering \([0,.500002]\) with overlaps of at least \(2\cdot10^{-6}\) between successive intervals. The overlap in \(x^2\) has length at least \(1.05\cdot10^{-7}\), and no three intervals within one list have a common point. On each interval the function \(m\) is given either by (A2) using an applicable row of the table, or by (A3p) in the indicated range for \(s=1\). With this choice there is one function \(f\ge0\), strictly positive wherever \(m>0\), such that for every \(x\) in that interval, all \(y\in\mathbb R\), and any errors \(|e_{ij}|\le10^{-5}\),
\[
 \begin{split}
 t_{ij}&=s(2\kappa+2(x-i)(x-j))-y+e_{ij},\qquad
 b_s(y)=a_s+.00205|y|,\\
 a_+&=.01705,\qquad a_-=.00305,\\
 m(y)&\left[\sum_{\mathcal I}\frac{.191}{|i-j|} f(t_{ij})
                       +b_s(y) f(y)\right] \le .9999 f(y).
 \end{split}
 \tag{A5}
\]

Suppose the \(x_a\) of the direct sum all belong to a single such interval for each sign, and likewise the \(x'_a\) if used. Put \(J_*=\operatorname{diag}(1+|d_a|)\) with the ideal diagonal entries \(d_a\), and \(D_{*,s}=(a_s-\sigma)I+\sigma J_*\). We claim the following **weighted** form of stability, valid with either \(\sigma=.00005\) for \(-.003\le E\le.017\), or \(\sigma=.00205\) for \(-.001\le E\le.015\).
\[
 \operatorname{dist}\big(0,\sigma(J_*^{-1/2}(\mathcal M+B-E)J_*^{-1/2})\big)
                                                        >\sigma.
                                                               \tag{A6}
\]
For the rest of this section \(\sigma\) without an argument denotes that positive constant. Fix \(s\), and use \(m_a=m(s d_a)\). Let \(K\) be the matrix of entrywise moduli of \(B\), and \(K'=K+D_{*,s}\). For \(f_a=f(s d_a)\), (A4) and (A5) give, using \(D_{*,s}\le b_s(sD)\) entrywise and the uniformity in \(x\) of (A5),
\[
               m_a\sum_b K'_{ab} f_b\le .9999 f_a .
\]
On the support of \(m\), the symmetric nonnegative matrix \(m^{1/2} K' m^{1/2}\) therefore sends the positive vector \(f_a/\sqrt{m_a}\) to at most .9999 times that vector. Its norm is at most .9999 by rescaling the rows and columns with this vector (use the largest ratio to bound any eigenvalue). The other rows and columns vanish.

Here are details of the inertia argument because the two bounds use different diagonal matrices. In this finite-dimensional calculation we can replace \(m\) by \(m'=m+\nu I\) for some \(\nu>0\) and retain strict inequality by continuity. Hence the nonnegative matrix \(m'K'\) has spectral radius less than one and \(v=(I-m'K')^{-1}\mathbf1\) is positive, by the geometric series. Set \(C_s=\operatorname{diag}((K'v)_a/v_a)\). The inequality \(2|z_a z_b|\le (v_b/v_a)|z_a|^2+(v_a/v_b)|z_b|^2\) gives \(\pm B+D_{*,s}\le C_s\). Also \(C_s m<I\). For (A2) this gives, by (A3),
\[
 C_s^{1/2}(s\mathcal M^{-1}) C_s^{1/2} < I.
\]
Consequently \(s\mathcal M-t C_s\) is invertible throughout \(0\le t\le 1\) by factoring the determinant. For (A3p), §B.1 gives the required positive subspace directly in each block. Hence \(\mathcal M-C_+\) has at least the positive dimension of \(\mathcal M\), and \(\mathcal M+C_-\) at least its negative dimension. Since
\[
 \mathcal M-C_+\le\mathcal M+B-D_{*,+}
       \le\mathcal M+B+D_{*,-}\le\mathcal M+C_- ,
\]
a positive subspace of the leftmost matrix and a negative subspace of the rightmost matrix supply complementary dimension bounds. More explicitly, on the former \(\mathcal M+B-E>\sigma J_*\) and on the latter \(\mathcal M+B-E<-\sigma J_*\) as quadratic forms. Taking their images under \(J_*^{1/2}\) proves (A6) by dimension, since any subspace of larger dimension than the number of eigenvalues above a threshold contains a nonzero vector in the complementary spectral subspace. The same conclusion holds if \(E\) is a diagonal matrix with entries anywhere in the indicated interval for that \(\sigma\). This argument saves a loss in converting an unweighted bound to a weighted one.

**Numerical checks.** [pair_bounds.py](scripts/pair_bounds.py) tests (A3p), including the two small matrix checks, its geometry and finite angular positive dimensions. See the [output](output/pair_bounds.txt). [polygon_algebra.py](scripts/polygon_algebra.py) checks the Fourier and discriminant identities, the inverse domination on small angular matrices, and a finite-matrix version of the inertia argument. See its [output](output/polygon_algebra.txt). [refinement.py](scripts/refinement.py) additionally tests the energy weights in (A6), with [output](output/refinement.txt). [parity.py](scripts/parity.py) tests the angular entries with fourth roots of unity, with [output](output/parity.txt).
