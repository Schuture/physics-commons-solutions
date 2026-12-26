# Refinement for the interval through \(10^{-20}\)

**Proved, using the same two integer verifications.** For the additional contrasts
\(e^{-56}<\delta\le10^{-20}\) we obtain
\[
                 w\ge .009\,\delta^{4/3}/\ell^{2/3},
              \qquad \ell=\log(1/\delta).                     \tag{H1}
\]
This gives \(w\ge 1.35\cdot 10^{-4}\delta^{4/3}\) here too. The proof refines the large-energy bound in [polygon.md](polygon.md). At a fixed angular midpoint of a chord the energy varies with its squared index separation. Using this for small separations, and counting instead by one of the endpoints for larger separations, substantially lowers the required cutoff. This part may be skipped for the estimates at \(0<\delta\le e^{-56}\).

## 1. Parameters (proved)

Use [polygon.md](polygon.md) with the following parameters instead of (P2), retaining its notation and the same \(E\)-interval as in §6 there. Let \(N\) be the least integer congruent to 1 modulo 4 with \(N\ge N_0=(8.5\sqrt\ell/\delta)^{2/3}\). Set
\[
 \begin{gathered}
    h=\pi/N,\quad L=\log N,\quad R=2.5\cdot10^8,\quad Q_0=80\sqrt R,\\
    S_0=10^6,\quad D_{\max}=10^{16},\quad - .001\le E\le .015 .
 \end{gathered}
\]
As in (P2), by the endpoint values at \(\ell=20\log10,56\),
\[
 N\le 1.00001N_0,\quad
 33.4\le L\le\min(41,.73\ell),\quad h<10^{-14},\quad
          Rh<2.5\cdot10^{-6},\quad D_{\max}h^2\le10^{-12}.
\]
The period is unchanged in terms of \(h\). In the amplitude argument of (P4), the trace concentration still has failure probability below \(e^{-14L}\) at each point since \(2(.00005)^2N/.18^2>14L\). Use .955 instead of .916 in the conditional sign estimate. The condition on \(2|a|\|B\|\) there holds with .0001 since \(L\ge33.4\). On the final mesh there are at most \(N^{4.97}\) points since \(2\log(10^8/\pi^2+1)<.97\cdot33.4\), and \(.955^2/(4\cdot .0452)>5.04\). Interpolating gives \(\|P\|_\infty\le .965\sqrt{NL}\). Even \(.97\pi^2\sqrt{.73}<8.5\).

The angular argument of [angle.md](angle.md) applies. In particular in (A1) the error from \(N\alpha\) costs \(<10^5\cdot10^6 h^2<10^{-8}\), and in (A3p) the term \(2A/\sqrt N\) is below \(10^{-7}\). None of the chord boxes change.

## 2. A sharper annular norm bound (proved)

Let \(\mathcal T_P\) denote convolution by the Fourier coefficients of (P3), put \(C=J^{-1/2}\mathcal T_P J^{-1/2}\) as in (P8) and let \(F_R\) project onto \(|d|>R\). We prove
\[
                             \|C F_R\|\le .029 .                \tag{H2}
\]
All the bounds below hold with the absolute values of the coefficients and with multiplicities.

**General estimates.** In (P5) use \(.205 NL\) in place of \(.2 NL\) for the full list and \(.51 L\) in place of \(.48 L\) in the split at \(N/2\). Indeed
\[
 \begin{split}
  .382(1+L/2+.175)+.3/N&<.205 L,\\
  2^{-1/4}(1+L/2)+2&<.51 L,\\
   .3/N+.6(1+L/2)+4.5\cdot.3\sqrt2\cdot .51 L &< 2L.
 \end{split}
\]
Thus (P5) and (P7) hold. For \(.99\le|p|\le1.01\), use \(.21+.24\sqrt T\) times \(L\) in (P7a), since \(.205+.24\sqrt{.00002}<.21\) and
\(2.85\cdot.191(1+L/2+3/16)/\sqrt2+4.6\cdot .22<.24 L\).
By the same integrations, for \(1\le X\le D_{\max}\),
\[
 \sum_{J(p-q)\ge X} \frac{|\text{coefficient at }q|}{J(p-q)}
     \le\frac{L}{\sqrt X}
     \begin{cases}
       .59,& X=1,\\
       .70,&1<X<4096,\\
       .49,&4096\le X .
     \end{cases}                                               \tag{H3}
\]
Here \(.21+.24\pi/2+400h<.59\), and \(.21/\sqrt X+.48+400h\sqrt X<.70\) (below .49 for \(X\ge4096\)). In particular the last norm estimate on the annulus in §2.2 of [polygon.md](polygon.md) holds with \(.65 L/X^{1/4}\) through \(D_{\max}\), using \(\sqrt{.70\cdot.59}<.65\). This includes \(0<X<1\) by using the estimate at 1.

The two improved row bounds needed here are
\[
 \begin{array}{ll}
 \displaystyle\sum_{J(p-q)\ge R}\frac{|\text{coefficient at }q|}{J(p-q)}
       \le5.8/\sqrt R & (J(p)\le S_0),\\[6pt]
 \displaystyle\sum_{J(p-q)\le S_0}\frac{|\text{coefficient at }q|}{J(p-q)}
       \le 2.1 & (R\le |d(p)|\le D_{\max}).
 \end{array}                                                   \tag{H4}
\]
The constant shift cannot contribute. Before proving them, see how they give (H2). First remove the part with either momentum outside the annulus, costing at most \(8 L\sqrt{10h}<.00011\) by (P7) as in (P8). On the annulus, inputs of \(|d|\ge D_{\max}\) cost at most
\(\sqrt{.49\cdot.59}L/D_{\max}^{1/4}<.0023\)
by (H3) and the weighted row and column argument of (P8). On the remaining inputs to \(C F_R\), the squared norm into outputs with \(J>S_0\) is at most \(.49^2 L^2/\sqrt{S_0 R}\) by (H3). Into \(J\le S_0\) it is at most \(2.1\cdot5.8/\sqrt R\) by (H4), using the reverse shift on the columns. Squared upper bounds add for the two output restrictions by orthogonality, then for the two input restrictions by Cauchy–Schwarz. This gives
\[
          .00011+\sqrt{.0023^2+.49^2 L^2/\sqrt{S_0 R}
                             +2.1\cdot5.8/\sqrt R}<.029 .
\]

### 2.1 Counting conventions and the longest index separations

Use \(a=|p|\), so \(|a-1|\le10^{-12}\) for both lines of (H4). The ideal shift \(q^*\) for lag \(l\) (\(1\le l<N\) odd) has length \(r_l=2r\cos(lh/2)\) as in (P6), and angle \((j+l/2)h\). Write \(J'=J(p-q)\), \(d'_*=d(p-q^*)\). If \(J'\le T\le T_*:=10^{-6}/h^2\), the rounding error in energy is \(<10^{-5}\), so
\[
 |d'_*|\le T,\qquad
 \cos\alpha=\frac{r_l}{2a}+\frac{(d(p)-d'_*)h^2}{2ar_l},        \tag{H5}
\]
where \(\alpha\in[-\pi,\pi]\) is the angle of the ideal shift relative to \(p\). Take one representative at the wrap. On either half-circle the allowed cosines are in an interval of length \(Th^2/(a r_l)\).

To bound a sum weighted by \(1/J'\) for \(J'\ge X\), integrate the count with \(J'\le T\) against \(dT/T^2\) from \(X\), as for (P7). Here and below one includes the weights \(|g_l|\) in the count or multiplies by them afterwards. The part of the integral beyond \(T_*\), on the full list, costs \(4L/\sqrt{T_*}<.0001/\sqrt R\). For a sum restricted to \(J'\le T_1\) one may instead integrate up to \(T_1\) and add the count at \(T_1\) divided by \(T_1\). This last convention is used for some counts below.

For \(l>N/4\), \(\sum |g_l|\le .17\) by the sharper coefficient bound after (P5), since the sum of the reciprocal odd indices in this range is at most \((\log 4)/2+10^{-10}\) by integral comparison. Where also \(r_l\ge10^{-4}\), (H5) gives \(|\cos\alpha|<.93\), so \(|\sin\alpha|>.3\) on the indicated intervals. The count at this lag is at most \(2+10^5 h T\) using the spacing \(h\). For \(r_l<10^{-4}\), use the count \(2+4.6\sqrt{T/r_l}\) by (P6). In this last range \(\sum |g_l|<.00005,\ \sum |g_l|/\sqrt{r_l}<.0022\), since \(r_l\ge4k/N,\ k=(N-l)/2<N/40000\) and \(|g_l|\le.43/N\). Thus with \(X=R\) or \(1\) the integral from \(X\) to \(T_*\) for the whole range \(l>N/4\) is bounded by
\[
          .17(2/X+10^5 h\cdot 2L)+.0001/X
                             +2\cdot4.6\cdot .0022/\sqrt X .
\]
This is below \(.025/\sqrt R\) at \(X=R\) and .37 at \(X=1\).

### 2.2 The first line of (H4)

Take \(J(p)\le S_0\). For \(l\le 4\sqrt R\) the count per lag is bounded by \(2+2.01\sqrt T\), since \(a r_l>1.999\), and for \(l\le N/4\) by \(2+2.2\sqrt T\), since \(a r_l>1.84\). Indeed the angle interval on a monotone half-circle has length \(b<.03\) and the cosine difference is at least \(.499 b^2\) as in (P7a). On the smaller lag range use \(|g_l|\le .1911/l\). Its cost in the integral is at most
\[
         4.03\cdot .1911(1+\tfrac12\log(4\sqrt R))/\sqrt R
                              <5.04/\sqrt R.
\]
For \(4\sqrt R<l\le N/4\) and \(R\le T\le\min(l^2/8,T_*)\), we have \(|\sin\alpha|\ge .39 l h\) on the cosine intervals. Indeed by (H5),
\[
  1-\cos\alpha
    \ge .12 l^2 h^2-.501 S_0 h^2-(T+S_0)h^2/3.68
    \ge .085 l^2 h^2 .
\]
Use \(1-\cos(lh/2)\ge .12 l^2h^2\) by the Taylor remainder and \(|r/a-1|\le .501 S_0 h^2\). Also \(\cos\alpha>.89\) by (H5). The count here is consequently at most \(2+3T/l\) by the angle spacing. At larger \(T\) through \(T_*\) use \(2+2.2\sqrt T\). Integration gives at this lag
\[
                 2/R+\frac{3\log(l^2/(8R))+12.5}{l}.
\]
The first term summed with \(|g_l|\) costs at most \(2\cdot.205 L/R<.002/\sqrt R\) by the general coefficient sum. With \(|g_l|\le.20/l\), sum the other term over the odd \(l>4\sqrt R\) by the first term and half the integral of the decreasing bound starting at \(4\sqrt R\). The result is at most
\[
 .20\left(\frac{3\log2+12.5}{16R}
             +\frac{3\log2+6+12.5}{8\sqrt R}\right)<.52/\sqrt R.
\]
Adding §2.1 proves the first line of (H4).


### 2.3 The second line of (H4)

Write \(D=|d(p)|\in[R,D_{\max}]\). By (H3) the contribution with \(J'\ge4096\) costs at most \(.49 L/64<.315\). It remains to count hits at \(J'\le4096\). For \(l>N/4\) we already have a bound \(.37+.0001/\sqrt R\) from §2.1.

**Small lags.** Suppose \(l\le\sqrt D\). Put \(w=|\alpha|/h\). On each side of the direction of \(p\), the possible \(w\)'s lie on a single shifted grid of step 1, the **same for all lags**, since \(l\) is odd. Write the ideal output energy as a function of \(s=l^2,w\),
\[
 b_s(w)=b_s(0)+2a r_l(1-\cos(hw))/h^2,\qquad
 b_s(0)=\big((r_l-a)^2-1\big)/h^2 .
\]
Here \(l=\sqrt s\) may be real for differentiation. We have
\[
 b_0(0)=-d(p)+2\kappa+2(a-r)^2/h^2,\qquad
 \partial_s b_s(w)=-\frac{r(r_l-a\cos(hw))}{2}
                                  \frac{\sin(lh/2)}{lh/2}.
\]
The quotient at 0 is 1. The first expression differs from \(-d(p)\) by \(<.0001 D\), using \(Dh^2\le10^{-12}\). For \(0\le s\le D,\ 0\le w\le\sqrt D\), the derivative is between \(-.501\) and \(-.499\) by \(h\sqrt D\le10^{-6}\). On this range \(1.999 w^2\le b_s(w)-b_s(0)\le 2.001 w^2\) by the cosine remainder. Since \(b_s\) is increasing in \(w\) on \([0,\pi/h]\), a hit requires \(d(p)>0\) and
\[
          .70\sqrt D\le w\le .87\sqrt D .
\]
In this narrower interval \(\partial_w b_s(w)=2a r_l\sin(hw)/h\ge2.75\sqrt D\) throughout \(0\le s\le D\).

Fix one side with hits. For its smallest hitting \(w_0\) choose a hitting \(l_0\) with minimum \(|b_{l_0^2}(w_0)|\). For any other hitting lag at \(w_0\), by the choice of \(l_0\), the derivative bound and the rounding error,
\[
      J'\ge .249 |l^2-l_0^2| .
\]
Thus the sum with weights \(1/(l J')\) at \(w_0\) is at most \(1.56\). The contribution of \(l_0\) and of \(l=1\), together, is at most 1. Indeed if \(l_0\ne1\) use \(1/3+1/(8\cdot .249)<1\). For all other odd \(l\ge3\) use \(|l^2-l_0^2|\ge2l\) and \(\sum_{l\ge3,\ l\ {\rm odd}} l^{-2}\le 1/9+1/6\).

At \(w=w_0+j\) for integer \(j\ge1\), a hit requires
\[
           l^2\ge (2.75\sqrt D\,j-8192)/.501
                              \ge 4.4\sqrt D\,j.
\]
Indeed both ideal energies are within 4096 of zero, and the change in \(w\) has to be compensated by an increase in \(s\). At this \(w\), the actual hitting energies for distinct \(l\)'s are separated by at least \(1.9\sqrt{4.4\sqrt D\,j}>490\), by the derivative in \(s\), odd spacing and rounding. Hence \(\sum 1/J'\le1+2(1+\log\sqrt D)/490<1.1\), ordering by increasing modulus as in (P15). Summing over \(j\le .17\sqrt D\), using both sides of the direction and \(|g_l|\le .1911/l\), the total on the small lags is at most
\[
             2\cdot.1911\left(1.56+1.1\cdot2\sqrt{.17/4.4}\right)<.77 .
\]

**Intermediate lags.** Suppose \(\sqrt D<l\le N/4\), write \(\beta=lh/2\). By (H5), \(\cos\alpha>.923,\ |\alpha|<.4\). Denote by \(u h,v h\) the two endpoint angles relative to \(p\), namely \(\alpha\pm\beta\) ordered by \(|u|\le|v|\). Thus \(|u-v|=l\) and both angles have modulus below .8. Write \(\chi=4r\cos^2\beta/(a+r)\). There is an exact identity
\[
 d'_*=(1-\chi)d(p)+\kappa\chi+
       \frac{8ra}{h^2}\cos\beta\sin(uh/2)\sin(vh/2) .            \tag{H6}
\]
This follows by expanding \(d'_*-d(p)=4r\cos\beta(r\cos\beta-a\cos\alpha)/h^2\).
Since \(1.70\le\chi\le2.001\), the absolute last term of (H6) lies between \(.69D\) and \(1.01D\), using \(|d'_*|\le4096\). Also \(|\sin(uh/2)|\ge .486|u|h\) and similarly for \(v\). Thus
\[
         .34D\le |uv|\le .59D,\qquad
                         .425Dh\le |u|\le .77\sqrt D .
\]
Fix a first endpoint with the smaller angular distance \(|u|h\), allowing both choices for ties. The distance \(b\) from \(p\) to its ideal vertex satisfies
\[
        .99|u|h\le b\le 2\sqrt D h ,
\]
by \(b^2=(a-r)^2+2ar(1-\cos(uh))\). At \(1\le T\le4096\) the condition \(J'\le T\) puts the cosine of the second endpoint direction relative to this difference vector in
\[
       \frac{b^2+(\kappa+[-T,T])h^2}{2br}.
\]
This interval lies within \([-.001,.001]\) by \(b\ge .4Dh^2\), and has length at most \(Th^2/(br)\). The second endpoint has spacing \(2h\) because the index parity is prescribed. Thus its count is at most \(2+1.02 T/|u|\). Integrating up to 4096 and adding the boundary count as in §2.1 gives \(\sum 1/J'\le2+10/|u|\).

There are at most \(1.54\sqrt D+2\) possible first endpoints, with signed \(u\)'s of unit spacing. On \(|u|\ge1\) use \(|g_l|\le .20/\sqrt D\). On \(|u|<1\), with at most two endpoints, use \(1/l\le 3|u|/D\) from \(|uv|\ge .34D\). Consequently the sum over intermediate lags is at most
\[
 \frac{.20}{\sqrt D}
     \big(2(1.54\sqrt D+2)+20(1+\log\sqrt D)\big)
                         +2\cdot.20\cdot3\cdot12/D<.63 .
\]
Since \(.315+.37+.0001+.77+.63<2.1\), this completes (H4) and proves (H2).

## 3. Lifting and conclusion (proved)

Here are the other changes to the estimates in [polygon.md](polygon.md) §§3–6. The nearest label, multiplicity, and two alternatives of §3 and the improved bound for the second alternative still follow as in §6 there. All use \(1000Rh<.003,\ 1200Rh<.004,\ (R+1)^2h^2<10^{-10}\), with \(1+\log(2001R)\le L\). In the first alternative strengthen the index product estimate at \(S=\max(J(p),J(p'))\):
\[
                          |il|\le4.1 S.                        \tag{H7}
\]
Here \(i,l\) are now the **two increments** in (P10), not the separation used in §2 above. Apply (H6) with \(\beta=(i-l)h/2,\ uh=ih-\theta,\ vh=lh-\theta\), where \(\theta\) is the angle of \(p\) relative to the label. Now \(1.999\le\chi\le 2.0001\), so the absolute last term is at most
\(S-1+10^{-5}+1.0001(S-1)+2.0001\kappa\le2.01 S\).
Use the two sine lower bounds \(.249 |i|h,.249|l|h\) and \(ra\cos\beta\ge .999\) to give (H7).

Keep (P11), strengthening the second line by replacing 11 there by 4.3. Indeed \(|z_0|\le4.1r S h\) in its proof, and thus
\[
 |\Delta|\le\frac{4.1 r S h}{.999}
               \left(\frac{h}{2r}(2S+|\Delta|)+4\gamma/h\right)
                            +4.004\gamma/h .
\]
This implies \(|\Delta|\le 4.3 S^2 h^2+5\cdot10^{-6}h\), still with \(|u+u'|<1.001\). The rest of §3.1 is unchanged, using \(Q_0/R<.006\) and \(8.01\cdot10^{-6}+40 R Q_0^2 h^2<10^{-5}\) for the estimates of (A4).

In the compression estimate of §4 use the same (A6) margin .00205 as for (P16), giving .00204 after rounding. To estimate the change in squared offsets use (H3) and the integrated bound of that section, now with
\[
     2\cdot .65\cdot (8/7)L/R^{1/4}<.49,\qquad
     e_0=4.3(R+1)^2 h^2\cdot.49+5\cdot10^{-6}h\cdot4L
                              <1.32\cdot10^{-11}.
\]
The commutator costs \(2.25\cdot10^7 e_0<.00030\). This gives (P12) with .00173.

For (P14), the second alternative costs \(\sqrt{7.5}LRh/R^{1/4}<.000003\). In §5.1, use (H7) to restrict \(n\le4.2R/Q_0\). In particular \(n/|l|\le4.2/80^2<.001,\ |i-l|h<.004\). The two estimates of (P15) still hold. Put \(H_1=1+\log(4.2 R/Q_0)\). The two sums after (P15) are now bounded by
\[
 \frac{.4}{Q_0}\left(4.2 R/Q_0+3L H_1\right)<.00057,
           \qquad 1.1 H_1/Q_0<7\cdot10^{-6}.
\]
In the second sum use the opposite parity of \(l\) to \(i\), so on each half-line \(\sum_{|l|>Q_0}l^{-2}\le Q_0^{-2}+1/(2Q_0)\) over that parity. Use \(.2/|l|\) for the coefficient, \(J(p')\ge .4n|l|\), and both signs of \(i,l\). As before the reverse sums cost an additional factor two. Hence the omitted large indices cost \(2\sqrt{2\cdot .00057\cdot 7\cdot10^{-6}}<.00018\) in norm. Including the other errors gives
\[
           A\sqrt{2/R}+4\cdot10^6\sqrt2\,e_0+.000003+.00018<.00030 .
\]
This is (P14) with .00030.

Thus the lower bound on the low compression is at least \((.00173-.00030)/\sqrt2>.001\). Use (H2) on the high inputs. Their diagonal still has modulus at least .999. In the Schur complement step of §5.2, the high inverse costs at most \(1.05\) and the full weighted inverse at most
\[
             (1+1.05\cdot .029)^2/(.001-1.05\cdot .029^2)<10^4 .
\]
In particular the weighted lower bound is \(10^{-4}\) throughout the energy interval. The same scalar conversion with \(b=1+.007h^2\) as in (P16) gives \(w\ge .01599h^2\). With the chosen \(N\) this proves (H1), since
\(.01599\pi^2/(1.00001^2\cdot8.5^{4/3})>.009\).

**Numerical.** [annulus.py](scripts/annulus.py) tests the constants, the signed midpoint grid and sums in the two directions, (H6), and local energy and derivative estimates at the full scales with high precision. See [output](output/annulus.txt). The small polygons use scaled-down cutoffs to sample both directions of the interactions. The new row estimates do not require any additional finite certificate.

