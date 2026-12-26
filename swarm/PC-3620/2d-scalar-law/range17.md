# Extension to contrast \(10^{-17}\)

**Proved, using the same two finite checks.** For \(10^{-20}<\delta\le10^{-17}\) we get
\[
       w\ \ge\ .0044\,\delta^{4/3}/\ell^{2/3},
                     \qquad \ell=\log(1/\delta).                \tag{R1}
\]
This is also \(>1.35\cdot10^{-4}\delta^{4/3}\). This chapter is optional for the asymptotic result. It gives the changes to [annulus.md](annulus.md) and [polygon.md](polygon.md) on the indicated range. We give the numerical inequalities since the bounds in the earlier chapters with the old weights would be insufficient.

The changes are to shift the desired energy to the middle of the certified interval, increase the weight for momenta very close to the circle, keep that weight in counting the reverse shifts, and use a nearly isometric embedding. Two further savings come from using the **difference** of the two energies in measuring how far the squared offsets move and the **sum** of those same energies in bounding the product of the indices.

## 1. Parameters and angular margin (proved)

Use the \(N\), square lattice, rounding and polynomial \(P\) of [annulus.md](annulus.md), so \(N\) is the least integer congruent to 1 modulo 4 with \(N\ge N_0=(8.5\sqrt\ell/\delta)^{2/3}\). Put
\[
 \begin{gathered}
  L=\log N,\quad h=\pi/N,\quad R=6250000,\quad Q_0=300000,\\
  S_0=250000,\quad D_{\max}=10^{14},\qquad
  J=3+|d|,\quad .00310\le E\le .01090,\\
                         -\delta V=h^2(P-.007).
 \end{gathered}
\]
We retain \(d=(|p|^2-1)/h^2\). By insertion of the endpoints,
\[
 \begin{gathered}
  28.7\le L\le\min(34,.74\ell),\quad N\le1.00001N_0,\quad
  h<1.04\cdot10^{-12},\\
  Rh<6.6\cdot10^{-6},\quad (R+3)^2h^2<4.3\cdot10^{-11},
             \quad D_{\max}h^2<1.1\cdot10^{-10}.
 \end{gathered}
\]
For the amplitude use (P4) with .975 in place of .916. Indeed \(2(.00005)^2 N/.18^2>14L\), the fine mesh has at most \(N^{12}\) points and \(2|a|\|B\|<.0001\) for the stated choice of tilt with .975. The final mesh has at most \(N^{5.13}\) points since \(2\log(10^8/\pi^2+1)<1.13\cdot28.7\). We have \(.975^2/(4\cdot .0452)>5.25\). The union and interpolation estimates give \(\|P-.007\|_\infty\le .99\sqrt{NL}\), including the new constant, and \(.99\pi^2\sqrt{.74}<8.5\). This proves admissibility.

Use [angle.md](angle.md) through \(h=1.04\cdot10^{-12}\). In (A1) the error \(10^{11}h^2\) is still \(<10^{-8}\), and \(10h\) is negligible compared with the verified excess .0001. The Taylor errors for the first five levels in (A3p) are \(<10^4h^2<10^{-8}\), and \(2A/\sqrt N<10^{-6}\) still fits the allowance .00001 in the last column of the block estimate. All other estimates there apply directly, with \(x\le .50001\).

In (A6) use \(J_*=3+|D|\), with \(D\) the ideal diagonal, and \(\sigma=.00205\). Use \(D_{*,s}=(a_s-3\sigma)I+\sigma J_*\), the very same diagonal cost as in (A5). The last inertia argument applies because
\[
           3\sigma-a_-=.00310,\qquad a_+-3\sigma=.01090 .
\]
Thus the compressed lifted operators in §4 of [polygon.md](polygon.md) still have lower bound .00204 after changing to actual energies by (P9).

## 2. Estimates for high inputs (proved)

Use the counting conventions of (H3)–(H6), with \(J'=3+|d(p-q)|\) and \(\sqrt R=2500\). In particular \(J'\le T\le T_*=10^{-6}/h^2\) gives \(|d'_*|\le T\) for the ideal shift. We use \(C=J^{-1/2}\mathcal T_P J^{-1/2}\) also with absolute coefficients throughout this section.

### 2.1 General estimates

(P5) and (P7) still hold. In the proof of (P5) use \(.207 NL\) for the full list and \(.52 L\) for the sum in the split at \(N/2\). Indeed
\[
 \begin{aligned}
 .382(1+L/2+.175)+.3/N&<.207 L,\\
 2^{-1/4}(1+L/2)+2&<.52 L,\\
 .3/N+.6(1+L/2)+4.5\cdot.3\sqrt2\cdot.52 L&<2 L.
 \end{aligned}
\]
In (P7a) use \((.21+.245\sqrt T)L\), since \(.207+.245\sqrt{.00002}<.21\) and \(2.85\cdot.191(1+L/2+3/16)/\sqrt2+4.6\cdot.22<.245 L\). On the annulus \(.99\le|p|\le1.01\), we get, through \(X=D_{\max}+3\),
\[
 \sum_{J'\ge X}\frac{|\text{coefficient at }q|}{J'}
 \ \le\
 \begin{cases}
     .30 L & 0<X\le3,\\
     .62 L/\sqrt X & 3<X<62500,\\
     .50 L/\sqrt X & X\ge62500 .
 \end{cases}                                                  \tag{R2}
\]
In the integral from \(\max(X,3)\) against \(dT/T^2\), use (P7a) with \(T-3\), then (P5) from \(10^{-4}/h^2\) on. At 3 the coefficient of \(L\) is at most
\(.21/3+.245\pi/(2\sqrt3)+400h<.30\)
by integration of \(\sqrt{T-3}/T^2\). In the other cases use \(.21/\sqrt X+.49+400h\sqrt X\) for the coefficient of \(L/\sqrt X\). Consequently on the annulus the norm with \(J\ge X\) at one end is at most \(.5L/X^{1/4}\), by (P8), including \(X\le3\) since \(.30\cdot3^{1/4}<.5\).

We prove two stronger bounds with different restrictions on \(p\), writing \(D_p=|d(p)|\):
\[
 \begin{array}{ll}
 \displaystyle\sum_{J'\ge R}\frac{|\text{coefficient at }q|}{J'}
       \le 2.6/\sqrt R & (J(p)\le S_0),\\[5pt]
 \displaystyle\sum_{J'\le\min(S_0,.04D_p)}\frac{|\text{coefficient at }q|}{J'}
       \le .80 & (R/4\le D_p\le D_{\max}).
 \end{array}                                                 \tag{R3}
\]
For either, write \(a=|p|\), so \(|a-1|\le1.1\cdot10^{-10}\). There is no constant shift to count. The part beyond \(T_*\) in the first integral costs \(4L/\sqrt{T_*}<.0004/\sqrt R\). For \(l>N/4\) use §2.1 of [annulus.md](annulus.md), whose cosine bound is unchanged by the new bound on \(|a-1|\). Through \(T_*\) the integral costs
\[
       .17(2/X+10^5 h\cdot 2L)+.0001/X+2\cdot4.6\cdot .0022/\sqrt X,
\]
which is \(<.03/\sqrt R\) for \(X=R\) and \(<.126\) for \(X=3\). The formula bounds an integral up to any specified maximum with the terminal count divided by that maximum as well, by integrating the same increasing majorant past that maximum.

### 2.2 First row bound in (R3)

Let \(J(p)\le S_0\). Use the notation \(b_s(w)\) from §2.3 of [annulus.md](annulus.md), with \(s=l^2\). For \(l\le\sqrt R\), the formulas at \(w=0\) and the derivative in \(s\) there give
\[
                   -.55 R\le b_s(0)\le .05 R .
\]
Indeed \(b_0(0)=-d(p)+2\kappa+2(a-r)^2/h^2\), and \(-.501\le\partial_s b_s(0)\le-.499\). Thus \(R\le J'\le T_*\) forces \(b=b_s(w)\ge R-5\), since \(b_s\) increases on the half-circle. Also \(J'\ge b\), and on this energy range
\[
      \partial_w b_s(w)=2\sqrt{a r_l(b-b_s(0))}\cos(hw/2)
                           \ge 2.6\sqrt b.
\]
Use \(ar_l\ge1.999,\ \cos(hw/2)\ge.999\) from the formula for \(b-b_s(0)\), and \(b_s(0)/b\le.051\). The \(w\)'s are spaced by 1 on either side. Bound the first term of \(1/J'\) by \(1/R\) on each side, and subsequent terms by integrating \(1/b\) over the preceding unit intervals in \(w\), starting at the first hit. This costs at most
\[
                    2/R+4/(2.6\sqrt{R-5})<1.56/\sqrt R
\]
per lag. The sum over \(l\le\sqrt R\) costs at most \(1.56\cdot.1911(1+\tfrac12\log\sqrt R)/\sqrt R<1.465/\sqrt R\).

For \(\sqrt R<l\le4\sqrt R\) use the count \(2+2.01\sqrt T\) as in §2.2 there. The integral costs at most \(4.03\cdot.1911(1/\sqrt R+\tfrac12\log4)/\sqrt R<.535/\sqrt R\) by the first term plus integral on odd lags. For \(4\sqrt R<l\le N/4\), in the same proof use
\[
          .12-.501 S_0/(16R)-(1/8+S_0/(16R))/3.68>.083
\]
in the bound for \(1-\cos\alpha\) after division by \(l^2h^2\). This still gives \(|\sin\alpha|\ge .39lh\) because \(.083\cdot1.89>.39^2\). The \(2/R\) part of the integrated estimate costs \(2\cdot.207 L/R<.006/\sqrt R\), and the other part still costs \(<.52/\sqrt R\) by the displayed sum in that proof. Adding these estimates, the longest lags and the integral tail proves the first line of (R3).


### 2.3 Reverse row bound in (R3)

In this subsection abbreviate \(D_p\) to \(D\) and put \(S_1=\min(S_0,.04D)\). We have \(1250\le\sqrt D\le10^7\). Use §2.3 of [annulus.md](annulus.md) with the changes below.

**Small lags.** For \(l\le\sqrt D\), we have \(h\sqrt D\le1.04\cdot10^{-5}\). The same \(b_s(w)\) estimates hold for \(0\le s\le D,\ w\le\sqrt D\). In fact \(|b_0(0)+d(p)|\le .0001D\), the derivative in \(s\) is between \(-.501\) and \(-.499\), and the increase from \(w=0\) lies between \(1.999w^2\) and \(2.001w^2\) by the displayed formulas and the sine and cosine remainders. Thus \(J'\le S_1\) requires \(d(p)>0\) and \(.69\sqrt D\le w\le .88\sqrt D\), on which \(\partial_w b_s\ge2.7\sqrt D\). For \(J'\le900\) the stronger bounds \(.70\sqrt D\le w\le.87\sqrt D,\ \partial_w b_s\ge2.75\sqrt D\) hold since \(900/D\le .000576\).

First use just the hits with \(J'\le900\). At the smallest hitting \(w_0\) on one side choose \(l_0\) as in that proof, so
\[
                  J'\ge2.999+.249|l^2-l_0^2|.
\]
For \(l_0\) and \(l=1\) together the sum of \(1/(lJ')\) is at most \(1/3\), since \(1/9+1/(2.999+8\cdot.249)<1/3\) if \(l_0\ne1\). On other odd lags \(l\ge3\), sum using \(|l^2-l_0^2|\ge2l\). The total including the first terms is at most
\[
   \frac13+\frac1{3(2.999+3\cdot.498)}
       +\frac{\log(1+2.999/(3\cdot.498))}{2\cdot2.999}<.592
\]
by the first term and half-integral on odd integers. At \(w=w_0+j,\ j\ge1\), a hit requires \(l^2\ge (2.75\sqrt D\,j-1800)/.501\ge2.6\sqrt D\,j\). The energies there for distinct lags are separated by at least \(1.9\sqrt{2.6\sqrt D\,j}>108\) using the derivative in \(s\) and rounding. Thus \(\sum 1/J'\le1/3+2(1+\log(10^7))/108<.651\) for each \(j\). Using \(j\le.17\sqrt D\) and both sides, the cost through 900 is at most
\[
                  2\cdot.1911\left(.592+.651\cdot2\sqrt{.17/2.6}\right)<.354 .
\]
For \(900<J'\le S_1\), use the derivative in \(w\) for each lag separately. At \(900\le T\le S_1\) there are at most \(2+1.5T/\sqrt D\) choices with \(J'\le T\) by the \(2.7\sqrt D\) derivative bound on each side. Integrate from 900 including the terminal term. The cost is at most
\[
       .1911(1+\tfrac12\log(10^7))
           \left(\frac2{900}+\frac{1.5(1+\log(S_0/900))}{1250}\right)<.019.
\]

**Intermediate lags.** For \(\sqrt D<l\le N/4\), at \(J'\le S_1\) use (H6) with the same \(\cos\alpha>.923,\ |\alpha|<.4\) by (H5) and \(1.70\le\chi\le2.001\). Now the absolute last term is between \(.659D\) and \(1.05D\), by \(|d'_*|\le.04D\). Thus the signed angular distances \(u,v\) in units of \(h\), ordered by \(|u|\le |v|\), satisfy
\[
       .32D\le |uv|\le.61D,\qquad .4Dh\le|u|\le.79\sqrt D
\]
using the same lower sine bounds \(.486|u|h,.486|v|h\) and \(|v|h<.8\). The distance \(b\) to the nearer ideal vertex lies between \(.99|u|h\) and \(2\sqrt D h\), by its formula in that proof and \(|u|h\le .79\sqrt D h\). At \(3\le T\le S_1\) the cosine interval there for the second endpoint lies within \([-.053,.053]\) by \(b\ge.39Dh^2\). Hence the count is at most \(2+1.03T/|u|\) by the spacing \(2h\). Integration from 3 and the terminal term give \(\sum 1/J'\le 2/3+15/|u|\).

The possible signed \(u\)'s have unit spacing. For \(|u|\ge1\) use \(|g_l|\le .20/\sqrt D\). For \(|u|<1\) use \(1/l\le4|u|/D\) by the product lower bound. The total is at most
\[
   \frac{.20}{\sqrt D}\left(\frac{2(1.58\sqrt D+2)}{3}
                +30(1+\log(10^7))\right)
                      +2\cdot.20\cdot4\cdot16/D<.294 .
\]
Adding \(.354+.019+.294+.126<.80\) gives the second line of (R3).

### 2.4 Two norm consequences

As in (H2), (P7) outside the annulus costs at most \(8L\sqrt{10h}<.0009\). For inputs with \(|d|\ge D_{\max}\) on the annulus the cost by (R2) is at most \(.5 L/D_{\max}^{1/4}<.0054\). At \(R\le |d|\le D_{\max}\), outputs with \(J\le S_0\) use both bounds in (R3), since \(.04R=S_0\). The others use (R2) on both sides. Combining squared bounds as in (H2) gives
\[
    \|C F_R\|\le .0009+
       \sqrt{.0054^2+.80\cdot2.6/\sqrt R+(.5L)^2/\sqrt{S_0 R}}
                                             <.0341.           \tag{R4}
\]
We also need a moment bound for the low-to-low matrix \(C\), including for the symmetric lifted selection as in §4 of the polygon proof. Restricted to low coordinates on both sides,
\[
                    \|C(J/(R+3))^2\|\le.16 .                   \tag{R5}
\]
On inputs with \(|d|\ge R/4\) use (R2) for the sum over inputs, and over outputs use (R3) through \(J=62500\), (R2) above. Below this input restriction, \(J/(R+3)\le.251\). Integrate the bound \(.5 L/X^{1/4}\) for \(J\ge X\) as in §4 of [polygon.md](polygon.md) with upper limit \(R/4+3\). The two bounds add to at most
\[
          \sqrt{(.5L/1250)(.80+.5L/250)}
                 +.251^2(8/7)\cdot .5 L/\sqrt{1250}<.16 .
\]


## 3. More precise offset errors (proved)

Use §3 of [polygon.md](polygon.md), with \(X_*=.500001\) as there. We give details of the changed tolerances. The nearest distance in units of \(h\) is at most .5000005 by the radial error \(\le(R+1)h^2\), the angular term of squared distance at most \(|p|r h^2/4\), and rounding. The angle \(\theta\) relative to any qualifying label direction satisfies \(|\theta|\le .50001h\) as there. The two alternatives remain valid. Indeed \(1000Rh<.0066,\ 1200Rh<.008\) give the sine bounds \(.249|i|h,\ .249|l|h\) and \(|\cos\beta|\ge.999\) in the first case. In the other case they give the same \(.249 n h,\ .999,\ .499(N-m)h\) lower bounds and \(300Rh\) upper bound on \(|\cos\beta|\). In particular
\[
      2.001+4.01\cdot .501\cdot300Rh<2.1\cdot8\cdot.499\cdot.249\cdot.999 ,
\]
so \((N-m)n\le2.1S\le3R\), using \(S=\max(J(p),J(p'))\). Here \(1+\log(2001R)\le L\). In the first case (H7) applies with \(S\le R+3\) since \(1.9999\le\chi\le 2.0001\) in (H6) for these angles and \(|d|,|d'|\le S-3\). In particular \(|il|\le4.1S\).

### 3.1 Squared displacement

In the notation of (P11) the proof in §3 of [annulus.md](annulus.md) first gives \(|\Delta|\le4.3 S^2h^2+5\cdot10^{-6}h<10^{-8}\), with \(|u+u'|\le 2X_*+4.1 r S h+4\gamma/h<1.001\). Write \(d,d'\) for the actual energies. Using this estimate and (P9) in the identity with \(D-D'+\Delta\) before (P11) gives
\[
         |\Delta|\le .501 |il| h^2 (|d-d'|+.00003)
                                  +5\cdot10^{-6}h .
\]
Here the projection of the perpendicular rounding error inside the identity costs at most \(8r\gamma/h^2\) after division by \(h/(2r)\), and \(\cos\omega\ge.999\).

Order \(|i|\le |l|\). If \(|l|\ge100\), its sine bound improves to \(.497 |l|h\) from \(|\theta|\le.50001h\). Since \(8\cdot.999\cdot.249\cdot.497>.989\), (H6) yields
\[
                 |il|\le1.012(|d+d'|+.0001 S+.521).
\]
The error .521 includes the constant term \(\chi\kappa\) and shift rounding. Use \(|d+d'||d-d'|\le S^2\) in the preceding bound for \(\Delta\). If \(|l|<100\), use \(|il|\le10^4\). In both cases
\[
          |\Delta|\le(.53 S^2+2\cdot10^9)h^2+5\cdot10^{-6}h .   \tag{R6}
\]
For instance in the first case expansion gives at most \(.51 S^2+2 S\) for the coefficient of \(h^2\). In the second use \(.501\cdot10^4\cdot2.001 S\le.02S^2+2\cdot10^9\).

### 3.2 Energy error

For the pairs with \(|i|,|l|\le Q_0\), use
\[
             |t|\le |i|+|l|\le Q_0+|il|/Q_0\le1.001Q_0,
                          \qquad t=i+l ,
\]
by multiplying the two nonnegative deficits from \(Q_0\). In the proof of (A4) in §3.1 of [polygon.md](polygon.md), the ideal projection error, including its factor \(2r/h\), is now at most
\[
       2 r^2 |il| (1/24+1/8)(1.001 Q_0 h)^2
                                    \le1.39 R Q_0^2 h^2.
\]
The term involving \(e_j-e_{j+t}\) there costs at most
\[
      r t^2 S h^2+\tfrac r3 |t|^3 h^2\cdot .501+2|t|h^2
                                    \le1.02 R Q_0^2 h^2
\]
by \(Q_0/R=.048\). Replacing \(|u|^2+|u+z|^2\) by \(2(\Im u)^2\) costs at most \(2S^2 h^2+|\Delta|\). Including the \(r^2-1\) term and shift rounding, this gives a total
\[
                8.01\cdot10^{-6}+2.6R Q_0^2 h^2<10^{-5}.
\]
The coefficient estimate of (A4) still holds since \(|i-l|h\le1.001Q_0h<10^{-6}\). Use the same reflection and \(x'=|\Im u|\), with \(x^2-(x')^2\le S^2h^2<10^{-10}\). Thus the same intervals and integer checks apply.

### 3.3 Compressions

To use (R6) on a matrix of weighted absolute entries as in (P12), the part involving \(S^2\) costs at most \(.53(R+3)^2 h^2\cdot.32\) by (R5) on both sides. The resulting norm bound is
\[
     e_0=(.53(R+3)^2\cdot.32+2\cdot10^9\cdot4L)h^2
                          +5\cdot10^{-6}h\cdot4L<7.6\cdot10^{-12}.
\]
The commutator with the cutoff vector costs \(2.25\cdot10^7 e_0<.000172\). Since \(.00204-.000172>.00186\), (P12) holds with .00186 here.

## 4. Nearly isometric embedding and conclusion (proved)

Use (P13) with the cutoff changed to
\[
 w(x)=
   \begin{cases}
    1& x\le .499999,\\
    \cos\!\left(\pi(x-.499999)/(4\cdot10^{-6})\right)
                          & .499999<x<.500001,\\
    0& x\ge .500001 .
   \end{cases}
\]
As a function of \(x^2\) it is \(10^6\)-Lipschitz. For a low momentum \(p\) use signed angular distances \(\theta\) from polygon directions, represented in \([-\pi,\pi)\). At \(y=|\theta|/h\), the squared cutoffs \(w(y)^2\) sum to one by the grid of directions and \(w(y)^2+w(1-y)^2=1\) for \(0\le y\le1\). The indices with either \(w(x)\) or \(w(y)\) nonzero number at most two, since they have \(y\le.50001\). Here \(x=|p-v_j|/h\). For these,
\[
   |x^2-y^2|
         \le (R+3)^2h^2+4h^2+5\cdot10^{-6}h<5\cdot10^{-11}
\]
by expanding the squared distance to \(v_j^*\) as
\((|p|-r)^2+2|p|r(1-\cos\theta)\)
and rounding. In detail, \(\big||p|-r\big|\le .501(R+1)h^2\), \(\big||p|r-1\big|\le (R+1)h^2\), and the cosine remainder after division by \(h^2\) costs at most \(h^2\). Thus the sum of squared cutoffs changes by at most .0002. We have
\[
                       .999\|f\|\le\|\mathcal E f\|\le1.001\|f\| .
\]

In (P14) the missing high labels cost at most \(.301/\sqrt R\) by this upper bound and \(A=.30\). The new variation bound is \(10^6\sqrt2 e_0\). The second alternative costs \(\sqrt{7.5}L R^{3/4}h<.000013\). For the omitted large indices in the first alternative we have \(n\le 4.2R/Q_0,\ n/|l|<.001\), with \(|i-l|h<.007\) after ordering the smaller index first. Therefore the coefficient bound \(.2/|l|\) and (P15) hold, since the cosine in the derivative proof there still exceeds .999. Use the restriction of \(l\) to a single parity for fixed \(i\). The spacing in output energies is then at least \(1.7n\), so in (P15) the reciprocal sum bound improves to \(1/3+1.3L/n\) by \(2(1+\log(2001R))/1.7<1.3L\).

Let \(F=1+\log(4.2R/Q_0)\). The two sums in the estimate for the omitted indices, using parity in the second as in §3 of [annulus.md](annulus.md), cost at most
\[
       \frac{.4}{Q_0}\left(\frac{4.2R}{3Q_0}+1.3LF\right)<.000362,
                   \qquad \frac{1.1F}{Q_0}<.0000201.
\]
Thus their norm cost is at most \(2\sqrt{2\cdot.000362\cdot.0000201}<.000242\), with the same factor of two for possible repeated auxiliary labels in reverse. All the errors in (P14) add to less than .00039. This proves the lower bound on the physical low compression
\[
               (.999\cdot.00186-.00039)/1.001>.00146 .
\]
On high coordinates the diagonal has modulus at least .999. Use (R4) in §5.2 of [polygon.md](polygon.md). The high inverse costs at most \(1.04\), and the full weighted inverse costs at most
\[
                (1+1.04\cdot.0341)^2/(.00146-1.04\cdot.0341^2)<5000 .
\]
Thus throughout the specified \(E\)-interval the ordinary operator \(-\Delta+h^2P\) excludes \(1+h^2E\). With the constant shift defining \(V\), \(-\Delta-\delta V\) has spectral distance at least \(.0039h^2\) from 1. Formula (2) in [NOTES.md](NOTES.md) gives a gap containing 1 of relative width at least \(.0078 h^2/(1+\delta)\ge .00779h^2\). This proves (R1) since \(.00779\pi^2/(1.00001^2\cdot8.5^{4/3})>.0044\).

**Numerical.** [range17.py](scripts/range17.py) tests the constants, the small polygon rows, the shift of the angular margin, and high-precision local terms at the indicated scales, including the partition, (R6), the energy error in (A4) and the derivative in the forward count. See the [output](output/range17.txt). One intermediate test using .085 in the lower bound for the cosine difference in §2.2 failed at the larger value of \(S_0/R\). The smaller value .083 suffices.

