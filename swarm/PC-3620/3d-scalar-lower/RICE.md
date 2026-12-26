# A ramp centered in each cell and an estimate of level crossings

**Summary [proved].** Smooth additive media suffice for a lower coefficient .0076 in front of \(\delta^2/\log(2/\delta)\) up to contrast .133, for .0083 up to .11 and for .0085 up to .105. The period parameter is \(P=300n\). The nominal gaps have a common symmetry in their separate energy cells. Dropping the matching conditions across vertical lines gives a sharp upper bound on a reference moment. To count high excursions we also need concentration in short intervals under an exponential tilt. The pair interactions in the density can be expanded using auxiliary random edges. Isolated sites give enough decay of a characteristic function, and stationarity relates the second moment of the slope at a level to the mean curvature beyond it. No assumption about independent samples of the trajectory is needed.

## 1. Parameters [proved]

For each row take \(0<\delta\le d_0,\ L=\log(2/\delta)\) and
\[
 n=\lceil A L/\delta^2\rceil,\quad P=300n,\qquad
                 W_3(\delta)\ge b\,\delta^2/L .                          \tag{I1}
\]
The cubic cell has side between \(P/8\) and \(P/4\) actual midpoint wavelengths.

| \(d_0\) | \(A\) | \(b\) |
|---:|---:|---:|
| .133 | 63.5 | .0076 |
| .11 | 59.8 | .0083 |
| .105 | 58.7 | .0085 |

Use the orbits of [NOTES.md](NOTES.md) §§2–3 and the adjustment with fixed momentum areas in [ACTION.md](ACTION.md) §3. Before adjustment take
\[
 \ell_i=.042+.286(i-1)/n,\qquad
       a_i=(i-1+\ell_i/2)/n,\quad b_i=(i-\ell_i/2)/n,
                     \qquad 1\le i\le n.
\]
Use the same symbols after adjustment, specifying when nominal edges are meant. We have \(n>9500\) and (J6) holds. Indeed consecutive positive endpoints have separation at least \(.042/(2n)\) in momentum, and the first momentum is \(\sqrt{.021/n}\). By (J7) each endpoint changes by less than \(.0105/n\) in energy.

Put \(\Gamma=.588,\ \Lambda=1-1/(2n)\). The threefold sum of the closed allowed energy sets, as in (4) of NOTES.md, misses the open interval of center \(\Lambda\) and radius
\[
         \frac1{2n}\left(\Gamma-2\sqrt3\pi/300
                                -3\pi^2/(2\cdot300^2 n)\right).          \tag{I2}
\]
In fact, for indices summing to \(n-1\), the nominal finite upper endpoints sum to at most
\((n-1+(3\cdot.042+.286)/2)/n\). For indices summing to \(n\), lower endpoints, including 0, sum to at least \((n-(3\cdot.042+.286)/2)/n\). Their nominal sum is at most 1 in both calculations. Thus the sum of the square roots used for (J7) is at most \(\sqrt3\), and both bounds on the pertinent endpoint sums extend by monotonicity of the adjusted endpoints in the index, proving (I2).

## 2. Moment estimates [proved]

Use uniform initial linear phase. Write \(q=W\) for the trace at any given spatial point, \(m=\mathbb E W\), and write \(V\) for the variance proxy in [MOMENTUM.md](MOMENTUM.md) §2. Its (M1) applies to the adjusted grid without change. Thus
\[
 \mathbb E e^{t W}\le e^{mt+Vt^2/2},\qquad
 \mathbb E e^{-t W}\le e^{Vt^2/2}\quad(t\ge0),\qquad
                       \mathbb E W^2\le V+m^2.                            \tag{I3}
\]
The last bound follows by expansion at zero in the first one. We will use
\[
 0\le m\le.695\log(n/.021)/n,\qquad
       nV\le .558612+1.11/n+nm^2+(4.1\pi/300)m.                         \tag{I4}
\]

**Vertical strips.** On the nominal grid, first multiply the energies by \(n\) and use the reference function \(u=v_0\) of [ENERGY.md](ENERGY.md) §2 in these coordinates. Thus the nominal \(nV\) is \(4\int u/(\pi n)\). Let \(U\) be the harmonic Poisson extension of \(u\) to the upper half-plane. It has Dirichlet integral \(\int u\) by integration by parts, since its inward derivative equals \(-1\) in the open gaps and its trace is zero elsewhere. To justify this and the integrations below one can first integrate above height \(\epsilon>0\). On compact intervals the derivatives at the bottom have at most inverse-square-root singularities, by the Cauchy representation and product for \(H_0\) in (E3). More explicitly the normal derivative is \(\operatorname{Re}H_0-1\) and the tangential derivative is \(\operatorname{Im}H_0\). At infinity \(U=O(1/|z|)\), \(\nabla U=O(1/|z|^2)\), by the compact support in the Poisson formula.

On each strip \(i-1<x<i,\ y>0\), take the periodic comparison solution \(F_i\) extended harmonically, as in (Q6) of [ASYMPTOTIC.md](ASYMPTOTIC.md) with cosine centered at \(i-1/2\) and denominator \(\sin(\pi\ell_i/2)\). The harmonic formula and its proof apply to any denominator between 0 and 1. Its normal derivative on the sides is zero by symmetry and its derivatives decay exponentially at the top by that formula. On the bottom it has inward derivative \(-1\) in the nominal gap and trace zero on the rest. Its energy in the strip is \(G_i=-\log\sin(\pi\ell_i/2)/\pi\), again by integration by parts and the mean in (Q6). In particular,
\[
     \int_{i-1}^i u=\int_{\text{strip }i}\nabla U\cdot\nabla F_i.
\]
Summing and using Cauchy-Schwarz gives \(\int u\le\sum G_i\), since the sum of the strip energies for \(U\) is at most \(\int u\). Thus the nominal \(nV\) is at most the left Riemann sum of
\(-4\pi^{-2}\log\sin(\pi(.042+.286 x)/2)\) on \([0,1]\). This decreasing function has integral below .558612 by (D5) of [RAMP.md](RAMP.md), and value below 1.11 at 0.

For the mean bound use the proof of (M7). All nominal gaps are contained in centered gaps of length .958 on the unit grid after multiplication by \(n\). Thus the same maximum principle bounds \(u\) by \(\operatorname{arcosh}(1/\sin(.042\pi/2))/\pi\). Integrate from .021 to \(n\) with weight \(2/(\pi n x)\) as in (M7) to obtain the bound with .695. Under the area-preserving adjustment the mean is fixed and the increase in \(V\) is at most \(m^2+4(2h+h^2)m\) with \(h=\pi/(600n)\), by (M3) and the last calculation in §3 of MOMENTUM.md, which only uses the upper endpoint bound 1 for the initial grid. This proves (I4).

## 3. Concentration under tilt [proved]

For \(\sigma=1,-1\) set \(S=\sigma n W\). In this section let \(0\le t\le.08\) and use the probability normalized after multiplication by \(e^{tS}\). Write \(\phi(\tau)=\mathbb E_t e^{\mathrm i\tau S}\). We prove
\[
       \frac1{2\pi}\int_{-1000}^{1000}|\phi(\tau)|\,d\tau
                                               \le 2.28/\sqrt n .        \tag{I5}
\]

### 3.1 Auxiliary edges

Use the scaled roots \(x_i=n\mu_i\) and endpoints \(A_i=n a_i, B_i=n b_i\). Write \(g_i=B_i-A_i\), \(u_i=(2x_i-A_i-B_i)/g_i\). By (8) in NOTES.md, relative to product arcsine law \(d\nu(u)=du/(\pi\sqrt{1-u^2})\), the tilted density is a product of one-site factors
\[
  \frac{e^{-2\sigma t x_i}}{\sqrt{x_i}}
          \prod_{j\ne i}\frac1{\sqrt{(x_i-A_j)(x_i-B_j)}}
\]
times \(\prod_{i<j}(x_j-x_i)\), up to normalization. Select even indices \(i\ge50\) and condition on all unselected roots.

For every selected pair \(i<j\) let \(M_{ab}\), \(a,b\in\{-,+\}\), be the values of \(x_j-x_i\) at the four corners of the two intervals in increasing endpoint order. Put
\[
 w=\sqrt{M_{--}M_{++}/(M_{-+}M_{+-})},\qquad
                       k=(w-1)/(w+1)\in(0,1).
\]
In fact the numerator inside the square root exceeds the denominator by \(g_i g_j\). The matrix \(M_{ab}/(1+kab)\), reading signs as \(\pm1\), has rank one by this choice. Write it as \(A_a B_b\) with positive entries, local to this pair. For the first site interpolate \(A_-,A_+\) affinely to a function \(A(x_i)\), and interpolate \(-A_-,A_+\) affinely to \(A(x_i) f(x_i)\), with \(|f|\le1\). Likewise obtain \(B(x_j)\), \(g(x_j)\) on the second site. Bilinear interpolation yields
\[
 x_j-x_i=A(x_i)B(x_j)\{(1-k)+k(1+f(x_i)g(x_j))\}.
\]
Here \(A(x_i)\) is a positive multiple of \(z_j-x_i\) for some \(z_j\in[A_j,B_j]\). Indeed the ratio \(A_-/A_+\) is the geometric mean of the ratios \(M_{-b}/M_{+b}\), and so lies between the values at the two endpoints for \((z_j-A_i)/(z_j-B_i)\). The analogous statement for \(B(x_j)\) uses \(x_j-z_i\).

Expand the braces using an inactive edge for the first term and an active edge for the second term. Conditionally on all roots, the edges are independent, and each edge is inactive with probability at least \((1-k)/(1+k)=1/w\). Consequently the set of isolated sites (all incident edges inactive) contains, in a coupling, the isolated sites from **independent** edges with inactive probabilities exactly \(1/w\). Use independent uniform variables after drawing the roots to see this. In the other direction, conditioning on the choices of terms, the isolated sites have independent coordinates, independent also of the remaining coordinates. Each such coordinate has density with respect to arcsine law proportional to
\[
  G_i(x)=\frac{e^{-2\sigma t x}}{\sqrt x}\prod_{j\ne i}
               \frac{|x-z_j|}{\sqrt{(x-A_j)(x-B_j)}} ,                  \tag{I6}
\]
where unselected neighbors have \(z_j=x_j\) and other neighbors use the affine factor. The values \(z_j\) in this formula can depend on \(i\).

### 3.2 Numerical bounds in the edge argument

Split the selected sites into ten bins \(j=0,\ldots,9\) according to \(j/10\le(i-1)/n<(j+1)/10\). In bin \(j\),
\[
   g_i\ge g_j^*=.936-.0286(j+1),\qquad
   g_i\le.98 .
\]
The ratio of largest to smallest \(G_i\) is at most \(R_j\), and the independent-edge isolation probability is at least \(p_j\), in this table.

|\(j\)|0|1|2|3|4|5|6|7|8|9|
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| \(R_j\) |61.7|24|14.7|10.5|8.1|6.5|5.5|4.7|4.1|3.6|
| \(p_j\) |.64|.66|.68|.69|.71|.73|.74|.76|.77|.79|

For verification, given a neighbor at distance \(d\) in indices, enclose both intervals in the nominal centered cells with common gap length \(r=.981-.0286j\) if \(d\le40\), and .98 otherwise. This works by the .0105 endpoint error and \(.286\cdot40/9500<.00121\). The cross ratio under the square root in \(w\) increases on enlarging intervals, giving \(w\le(1-r^2/d^2)^{-1/2}\) in the first case and likewise with .98 in the second. The oscillation ratio of the factor with \(z_j\) in (I6) is at most the corresponding \(w\), also for an unselected neighbor. Indeed the absolute log derivative is at most half the difference of the endpoint reciprocals, which integrates to \(\log w\). There are at most two neighbors per distance, and selected neighbors have even distances. Thus valid upper and lower bounds, respectively, are
\[
  1.19 e^{.026}\prod_{d=1}^{40}(1-r^2/d^2)^{-1},\qquad
        e^{-.013}\prod_{d=1}^{20}(1-r^2/(2d)^2).
\]
Here \(e^{.16}\sqrt{50/49}<1.19\), and for the remainders use \(-\log(1-z)\le z/(1-z)\) and the integral comparison for inverse squares. Substitution gives the table, also using the alternating series for \(e^{-x}\) through orders 8 and 9 or its reciprocal. There are at least \(c_j n\) selected sites per bin for \(c_0=.047,\ c_j=.049\) for the other bins, by parity and \(n\ge9500\).

### 3.3 Taking the characteristic function

Let \(r_j(\tau)\le1\) be any upper bound for the absolute characteristic functions of the terms \(-\sigma g_i u_i\) under (I6) in bin \(j\). Condition on the edges, then use the coupling. This bounds \(|\phi|\) by the expectation of the product of \(r_j\)'s over isolated sites for the independent edge experiment. For nonnegative factors depending on independent variables, if each variable occurs in at most two factors, the expectation of the product is at most the product of the square-mean norms. Indeed apply Cauchy-Schwarz in a single variable, replacing each factor involving it by its square-mean norm in that variable, then proceed inductively. Apply this to the per-site factors, equal to 1 when the site is not isolated and \(r_j\) otherwise. Taking also \(1-x\le e^{-x}\) gives
\[
       |\phi(\tau)|\le \exp\left(-\tfrac n2
                 \sum_{j=0}^9 c_j p_j(1-r_j(\tau)^2)\right).             \tag{I7}
\]

For a probability density \(f\) relative to \(\nu\) of oscillation ratio \(\le R\), one has
\[
           \operatorname{Var}_f u\ge 16R/(\pi^2(R+1)^2).
\]
In fact if \(0<a\le f\le b\), the chord for the reciprocal gives \(\int 1/f\,d\nu\le (a+b-1)/(ab)\le(a+b)^2/(4ab)\le(R+1)^2/(4R)\). For every real \(m_*\), \(\int|u-m_*|\,d\nu\ge\int|u|\,d\nu=2/\pi\) by symmetry and convexity. Cauchy-Schwarz with the two reciprocal weights proves the variance bound. For independent copies \(u,u'\) under \(f\), the squared absolute characteristic function is the expectation of \(\cos(\tau g_i(u-u'))\). Using \(1-\cos y=2\sin^2(y/2)\) yields, for \(0\le\tau\le1\),
\[
 1-r_j(\tau)^2\ge \tau^2(1-\tau^2/6)^2(g_j^*)^2
                                  \frac{16R_j}{\pi^2(R_j+1)^2}
\]
when taking the actual suprema. With weights \(c_j p_j\), the sum of the last two factors starting from \((g_j^*)^2\) is greater than .03229 by the table.

For \(\tau\ge1\) split off arcsine measure of mass \(1/R_j\), using the density lower bound. Its characteristic function at argument \(x\) is
\[
        J(x)=\pi^{-1}\int_0^\pi\cos(x\cos u)\,du .
\]
We have \(|J(x)|\le.95\) for \(x\ge.65\), and \(\le.82\) for \(x\ge1.3\). To see this, integrating the derivative of \(\sin u\sin(x\cos u)\) gives \(J''+J'/x+J=0\), so \(J^2+(J')^2\) decreases. At .65 and 1.3 the bounds on the square root follow from the alternating series
\(J(x)=\sum_{j\ge0}(-1)^j(x/2)^{2j}/(j!)^2\) and its derivative through degrees 8 and 9 respectively (the series also follows from the differential equation). Since \(g_i\ge.65\), one may take \(r_j\le1-.05/R_j\) for \(\tau\ge1\), and \(r_j\le1-.18/R_j\) for \(\tau\ge2\).

Thus (I7) gives the bounds below, using only bins 5–9 for the last two lines.
\[
\begin{array}{c|c}
 \tau & |\phi(\tau)|\text{ at most}\\ \hline
 [0,.25] & e^{-.0155 n\tau^2}\\
 [.25,.4]& e^{-.015 n\tau^2}\\
 [.4,1]&e^{-.011 n\tau^2}\\
 [1,2]& e^{-.0013 n}\\
 [2,1000]&e^{-.0044 n}
\end{array}
\]
For example \(.245\cdot.73\cdot1.9\cdot.05/(2\cdot6.5)>.0013\). Integrating the first line on the entire half-line gives a contribution after multiplication by \(\sqrt n/\pi\) of \(1/(2\sqrt{.0155\pi})\). In the remaining lines multiply lengths by the upper bounds at the left endpoints. Including \(\sqrt n\), these terms decrease for \(n\ge9500\). At 9500 the sum of all contributions is below 2.267. This proves (I5).

## 4. Counting excursions [proved]

Use \(0<y<1/3,\ .558\le v\le.568\), and put
\[
 u=y\delta,\qquad t=u/v,\qquad w_+=n(u+m),\qquad w_-=nu,\qquad
                     D=\exp(-ntu/2)/\sqrt n .
\]
Assume \(0<t\le .08,\ n t u\ge30,\ nV\le v,\ m/u\le .022\). These hold with the choices in §5. With \(S=\sigma nW\) as in §3, let \(w=w_+\) or \(w_-\) according to the sign. Now \(\mathbb E\) again means the original expectation. By (I3),
\(\mathbb E e^{t(S-w)}\le D\sqrt n\).

Take the nonnegative kernel
\[
    K(x)=\frac{375}{\pi}\left(\frac{\sin(250x)}{250x}\right)^4,
                     \qquad a=\int_{-.1}^{.1} K(x)dx>.9999.
\]
It has integral 1 and Fourier transform supported on \([-1000,1000]\), bounded in modulus by 1. For instance, squaring the sinc corresponds to a triangle by convolution of two intervals, giving integral \(2\pi/3\) for the fourth power of \(\sin x/x\) by Parseval. The omitted tails cost at most \(1/(\pi\cdot25^3)\). Thus (I5) and Fourier inversion give \(\mathbb E_t K(S-z)\le 2.28/\sqrt n\) at every \(z\).

Use the function
\[
             k(s)=K(s-w+.1)\mathbf1_{[w-.2,w]}(s),\qquad
             H(s)=\int_{-\infty}^s k(z)dz .
\]
It reaches \(a\) at \(w\). We have
\[
 \begin{split}
   \mathbb E k(S)&\le 2.32 D,\\
   \mathbb E[H(S)(S/n)^j]&\le
       \mathbb E[\mathbf1_{S\ge w-.2}(S/n)^j]\le(2.36D/t)P_j,\quad j=0,1,2,\\
 P_0&=1,\quad P_1=w/n+1/(nt),\quad
               P_2=(w/n)^2+2(w/n)/(nt)+2/(nt)^2 .                       \tag{I8}
 \end{split}
\]
For the first inequality undo the tilt at cost \(D\sqrt n\, e^{.2t}\) and apply the smoothed density bound. For the tail, at \(S\ge w-.2>0\) integrate against \(K(S-z)\) on \(|z-S|\le .1\), dividing by \(a\). The cost of undoing the tilt inside this integral is at most \(D\sqrt n\,e^{.1t-t(z-w)}\). Bound \((S/n)^j\) by \(((z+.1)/n)^j\) there, then enlarge to \(z\ge w-.3\) and use the smoothed density bound. Putting \(l=z-w+.3\ge0\), the polynomial is bounded by \(((w+l)/n)^j\). Integration with \(t e^{-tl}\,dl\) gives the displayed \(P_j\), and \(2.28e^{.4t}/a<2.36\). This argument also bounds the tail moment with \((S/n-m)\) on the plus side by using \(P_1-m\), since \(S/n-m\ge u-.2/n>0\) there.

For spatial derivatives along the orbit, (T10) in [TILT.md](TILT.md) gives
\[
  W''=-2(T-W^2),\qquad T=\sum_i(a_i^2+b_i^2-2\mu_i^2),\qquad
                        \mathbb E(T-W^2)=0 .
\]
The last equality follows from stationarity. Since \(2b_nW\pm T\) decrease in all the roots, the correlation argument in MOMENTUM.md §4 gives
\[
        \sigma\operatorname{Cov}(H(S),T)
               \le 2b_n\mathbb E[H(S)(S/n-\sigma m)] .
\]
Differentiate \(H(S)S'\) along the orbit and use stationarity once more. The continuous distribution of \(S\) follows by conditioning on all but one root. The slopes are bounded at fixed \(n\) and \(H\) is Lipschitz, so the two derivative discontinuities have no effect on differentiating the expectation. It follows that
\[
 \begin{split}
 \mathbb E[k(S)(S')^2]
 &=2\sigma n\operatorname{Cov}(H(S),T-W^2)\\
 &\le n\mathbb E\!\left[ H(S)\big(4b_n(S/n-\sigma m)+
                         2((S/n)^2+\mathbb E W^2)\big)\right]\\
 &\le 4.4 n u\cdot2.36 D/t.                                             \tag{I9}
 \end{split}
\]
Indeed \(4b_n<4.01\), \(P_1-\sigma m\le u(1+.022+.034)\), \(P_2\le u^2(1.022^2+.070+.003)\) by \(ntu\ge30\). Also \(\mathbb EW^2\le .035u^2\) by (I3) and \(nu^2\ge30v\), and \(u\le.133/3<.0444\). Thus the coefficient after applying (I8) is at most
\[
   4.01(1+.022+.034)+2\cdot.0444(1.022^2+.070+.003+.035)<4.4.
\]

The maximum of \(H(S)\) over the period is at most its average plus half its total variation. For the derivative use \(k(S)S'\) almost everywhere, with the same exceptional levels of measure zero in the joint phase and spatial average. In expectation the variation costs at most \(P\sqrt{\mathbb E k(S)\cdot\mathbb E[k(S)(S')^2]}\). Use the union bound over both signs. By (I8)–(I9) we get
\[
 \Pr\{\max q\ge u+m\text{ or }\min q\le-u\}
 \le \left(\frac{2\cdot2.36}{a t\sqrt n}
      +\frac P a\sqrt{4.4v\cdot 2.36\cdot2.32}\right)e^{-ntu/2}
 \le 3.8 P e^{-ntu/2}.                                                  \tag{I10}
\]
Here \(t\sqrt n\ge\sqrt{30/v}\), \(P=300n\), and the coefficient on \(P\) in the parentheses is below 3.72. Using the distribution on short intervals in (I8) removes a factor of order \(\sqrt L\) in the period prefactor.

## 5. Parameters and tensor sum [proved]

For the three rows of §1 put
\[
 \begin{split}
 L_0&=\log(2/d_0),\quad N=A L_0/d_0^2,\quad B=A+d_0^2/L_0,\quad
 M=.695\log(N/.021)/N,\\
 v&=.558612+1.11/N+NM^2+4.1\pi M/300,\\
 y&=1/3-1/(6N)-(1+d_0)M/(2d_0),\\
 G&=.588-2\sqrt3\pi/300-15/(300^2 N).
 \end{split}
\]
As in (M10), \(n\in[A L/\delta^2,B L/\delta^2]\) and (I4) gives \(nV\le v,\ m/\delta\le M/d_0\). Indeed \(\log^2(x/.021)/x\) decreases for \(x\ge N\). In the bound on \(m/\delta\), substitution of \(A L/\delta^2\) for \(n\) leaves a constant times \(e^{-L}(2+\log(A L/(4\cdot.021))/L)\), decreasing on the range.

In all rows \(N>9500,\ M/d_0<.0071,\ .329<y<1/3,\ .558<v<.568,\ y d_0/v<.08\). Thus \(m/u\le.022\). The table gives lower bounds by substitution, in the same order as §1.
 
| row | \(A L_0 y^2/v\) | \(e^{A L_0y^2/(2v)}/(300(N+1))\) | \(G/((1+d_0)B)\) |
|---:|---:|---:|---:|
| 1 | 32.9 | 4.80 | .007667 |
| 2 | 33.4 | 4.26 | .008311 |
| 3 | 33.4 | 3.82 | .008505 |

The elementary bounds on \(\pi\), log and exponential in ASYMPTOTIC.md §3 and MOMENTUM.md §5 suffice for these checks. For instance one may extract powers of 2, retain 30 terms of the odd series for log on \([1,2]\) with geometric tail, and sum the positive series for the exponential at argument divided by 32 through order 18 with the next term doubled as a tail bound, then take the 32nd power. In particular \(ntu\ge30\) and the last expression in (I10) is less than 1. To see the latter, take the upper bound \(3.8\cdot300 B L e^{2L-A Ly^2/(2v)}/4\), which decreases since \(2+1/L_0<A y^2/(2v)\), and use the middle column at \(L_0\).

Choose a successful phase, so \(\|q-m/2\|_\infty\le y\delta+m/2\). Put
\[
 \lambda_*=\Lambda-3m/2,\qquad
            \rho=1-\sum_{j=1}^3(q(x_j)-m/2)/\lambda_* .
\]
We have \(.98<\lambda_*\le1\) and \(3(y\delta+m/2)\le\delta\lambda_*\) from the definitions. The pencil at \(\lambda_*\) is the tensor sum shifted by \(\Lambda\), with spectral distance at least \(G/(2n)\) by (I2). As in NOTES.md §6 and MOMENTUM.md §5, there is a gap containing the interval of radius \(G/(2n(1+\delta))\) about \(\lambda_*\), with the required cell bounds and relative width at least \(G/(n(1+d_0))\). This proves (I1).

## 6. Checks and limitations

**Numerical.** Run scripts/rice.py and scripts/rice_bounds.py with their .out files from submission. The first tests the strip and mean bounds through 300 gaps, closure with preservation of areas for 1–16 gaps, the two-by-two factorization, the product inequality on graphs, the one-site estimates, the differentiated level identity with two gaps and the smoothing kernel. The second tests the bin constants, the characteristic estimates including the power series, the derivative coefficient and all endpoint checks. The third row gives only 3.83 in the middle column, so a proposed upper prefactor of 3.85 would not suffice. The tested bound in (I10) is 3.8.

**Dependencies [proved as used].** The period, moment, correlation, comparison-function and curvature identities used are specified above. The graph expansion, smoothing and level estimates are derived here. No additional published theorem is invoked.

**Limitations [heuristic].** Isolation of a fraction of sites is sufficient here to obtain an upper bound on concentration over a range of Fourier arguments. The loss in replacing the conditional weights by their full oscillation ratios can be considerable. This proof still uses the period length in the estimate of total variation, and does not remove the logarithm.
