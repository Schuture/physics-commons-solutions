# 10. A fixed-contrast loss coefficient for bulk scalar waves

**Proved.** In (8.1) take the scalar equation, $\alpha=\bar I$, $V=I-\alpha$, $m^2=1+\lambda\alpha$. Fix any $\lambda\in(-1,\infty)\setminus\{0\}$ and any unit direction $n$. Use the unweighted space of Section 8.2 and put $p=mk n$, $z=k^2+i\delta$. We study the coherent response
$$
 \begin{split}
 G_\delta(k)&=\langle 1,[(D+p)^2-z w]^{-1}1\rangle,\\
 \mathcal A_\delta(k)&=\frac{-\operatorname{Im} G_\delta(k)^{-1}}{2mk},\qquad \delta>0 .
 \end{split}
 \tag{10.1}
$$
The square of a vector operator means its dot product with itself. This fixes the incoming momentum at the **mean-medium shell**. The numerator is the dissipative part of the inverse coherent propagator, equivalently of the self-energy with the free detuning subtracted in the limit. The denominator uses the slope of the free dispersion function in momentum. Thus this is a measure of extinction in a forced plane-wave experiment. We make no identification with the imaginary part of a shifted complex dispersion root or with a pointwise rate of decay in space.

The outgoing limit $\mathcal A=\lim_{\delta\downarrow0}\mathcal A_\delta$ exists as a positive measure on a sufficiently small open positive frequency interval. With $s_d=|\mathbb S^{d-1}|$,
$$
 \boxed{\displaystyle
 \lim_{\kappa\downarrow0}
 \kappa^{-d-5}\int \phi(x)\mathcal A(\kappa x)\,dx
  =\frac{\pi s_d}{4(2\pi)^d}\lambda^4 m^{d-3}\sigma^2
                  \int \phi(x)x^{d+5}\,dx,\qquad \sigma^2>0 .}
 \tag{10.2}
$$
Here $\phi$ is any smooth test compactly supported in $(0,\infty)$ and the integral on the left means $\kappa^{-1}\int\phi(k/\kappa)\,d\mathcal A(k)$. The coefficient $\sigma^2$ is the zero-frequency covariance sum in (10.9) below, independent of contrast. In particular **every sufficiently low proportional bin** $[c\kappa,C\kappa]$, for fixed $0<c<C$, has positive mass of order $\kappa^{d+6}$. Approximation of the bin by smooth upper and lower tests gives the corresponding asymptotic. This argument uses a real-frequency average after taking the infinite-volume limit, without any series truncation in contrast.

## 10.1 Exact elimination

Let $P$ be the frequency cutoff $|D|\le \rho$ with $0<\rho<K/3$, $P_0$ the projection onto constants, $Q=P-P_0$, $J=1-P$. Then $VP$ has frequencies $|D|\ge K-\rho$, in particular $PVP=0$. To see this apply the support assertion of Section 8.2 to a low vector and multiply its lift by $V$. The transform of the product is the convolution with a compactly supported distribution, giving the indicated gap. One can also test against band limited vectors and move a smooth cutoff to $V$ as in Section 9.2. The cutoff annihilates the entire fluctuation at low frequencies, **including** zero, by the exact linear-statistic identity.

On $J$ the high inverse and its compression
$$
 R_J=[J((D+p)^2-z w)J]^{-1},\qquad B_\delta(k)=PVJ R_J JVP
$$
are bounded analytic functions near $k=\delta=0$ by a geometric series relative to $D^2$. For complex $k$ keep the same polynomial expressions for $p,z$ in these formulas. Write $B(k)=B_0(k)$, so $B(\bar k)=B(k)^*$. There is a strict lower bound
$$
                  B(0)\ge b P,\qquad b>0 .
 \tag{10.3}
$$
Indeed $V^2=\alpha(1-\alpha)+(1-2\alpha)V$, so $\|Vg\|^2=\alpha(1-\alpha)\|g\|^2$ for $Pg=g$. Also $\|T_h(Vg)-Vg\|\le C\sqrt{|h|}\|g\|$ for $|h|\le1$, writing $T_h$ for translations on functions. For $g$ alone use the bounded frequency, and for the changed indicator use that in each cell its support of change has volume at most $C|h|$, with the supremum bound on $g$ from Section 9.1. Convolution by an approximate identity with a smooth compact frequency cutoff at $L$ therefore changes $Vg$ by at most $C L^{-1/2}\|g\|$. Thus at least a fixed positive fraction of its squared norm lies below a fixed large $L$, proving (10.3) by the high multiplier $|D|^{-2}$.

Eliminating $J$ and then $Q$ gives
$$
 \begin{split}
 S_\delta &= Q[D^2+2mk n\cdot D -i\delta m^2-\lambda^2 z^2 B_\delta(k)]Q ,\\
 -G_\delta^{-1}
 &= i\delta m^2 +\lambda^2 z^2\langle 1,B_\delta(k)1\rangle
       +\lambda^4 z^4 L_\delta(k),\\
 L_\delta(k)&=\langle1,B_\delta(k)Q S_\delta^{-1}Q B_\delta(k)1\rangle .
 \end{split}
 \tag{10.4}
$$
Inverses of compressions always act on the respective subspace. At real $k$ existence for $\delta>0$ follows from strict dissipativity, preserved after elimination by evaluating the form on the vector with the eliminated equation solved. In particular $\mathcal A_\delta\ge0$. For complex $k$ use the right side for continuation. There is no conjugation of $k$ in the two $B$ factors of (10.4).

## 10.2 Passing to the outgoing distribution

Let $\zeta=x+iy$, $k=\kappa\zeta$, with $x$ in a compact subinterval of $(0,\infty)$ containing the test support in its interior, and $0\le y\le y_0<\min x/4$. For sufficiently small $\kappa$ and $0\le\delta\le\kappa^2$ we have on $Q$
$$
 -\operatorname{Im}(S_\delta/k)\ \ge\
 c\left(yD^2/\kappa +\kappa^3 y+\delta/\kappa\right),\qquad
 \|S_\delta^{-1}\|\le C/(\kappa^4 y+\delta)
 \quad(y+\delta>0).
 \tag{10.5}
$$
Here imaginary part is the Hermitian imaginary part. Division by $k$ makes the transport term real, $-\operatorname{Im}(1/k)=\kappa y/|k|^2$, and $\operatorname{Im} k^3\ge c\kappa^3 y$. Use (10.3) and
$\|\operatorname{Im}(k^3(B(k)-B(0)))\|\le C\kappa^4 y$, by the real-axis adjoint symmetry and the derivative bound. The extra error in $z^2 B_\delta/k$ is $O(\kappa\delta+\delta^2/\kappa+\kappa^3\delta)$, absorbed by $\delta m^2\operatorname{Re}(1/k)$. This proves the first inequality. The same norm lower bound for the operator and its adjoint gives the inverse assertion.

For a scalar analytic expression $F(\zeta)$ smooth up to $y=0$, integrate using
$$
 \int\phi(x)F(x)\,dx=2i\iint_{y>0}
             \partial_{\bar\zeta}\widetilde\phi(\zeta)\,F(\zeta)\,dx\,dy,\quad
 \widetilde\phi=\chi(y)\sum_{j=0}^{M}\frac{(iy)^j}{j!}\phi^{(j)}(x).
 \tag{10.6}
$$
Take $\chi$ supported below $y_0$, equal to one near zero, $M\ge5$. The identity follows by integrating $\partial_{\bar\zeta}(\widetilde\phi F)$, and $|\partial_{\bar\zeta}\widetilde\phi|\le C y^M$. Apply it to the analytic right side of (10.4) divided by $2mk$ for $\delta>0$. By (10.5) we can take $\delta\downarrow0$ on the right by dominated convergence. This proves the distribution limit for every test in each such bin, hence locally on the interval by covering with scaled copies of, e.g., $(1,2)$. Positivity gives a locally finite measure (on compact sets bound any test by its supremum times one nonnegative cutoff). The first two terms in (10.4) are then real on the axis. For (10.2) it suffices to compute the boundary imaginary part of $L_0$ to error $o(\kappa^{d-2})$ against smooth tests, since the remaining prefactor on the axis is $\lambda^4 k^7/(2m)$.

## 10.3 A rapidly local source and a positive spectral density

For complex $k$ near zero put
$$
 \begin{split}
 r_k(q)&=\theta_h(q)/(|q|^2+2mk n\cdot q),\\
 F_k&=V r_k(D)V1+\lambda k^2 V r_k(D)V r_k(D)V1,\\
 Y(k)&=Q B(k)1= Q F_k+O(|k|^4)\quad\text{in }L^2(\Omega).
 \end{split}
 \tag{10.7}
$$
The smooth real cutoff $\theta_h$ vanishes for $|q|\le\rho$ and equals one for $|q|\ge K-\rho$. Expand the high inverse about its free mean-medium part. In its first two terms every free inverse has an adjacent $VP$ on the right or $PV$ on the left, so the replacement by the smooth symbol is exact, also at complex $k$. The next remainder has two factors $\lambda k^2$.

The kernels of $r_k$ are uniformly integrable with rapidly decaying tails by the dyadic proof of (9.3), using order $-2$. Thus $F_k$ is uniformly bounded. Its restriction to a fixed cell in $L^1$ is continuous in all labels, with a rapidly decreasing uniform modulus for agreement on large boxes. This holds for $V$ by Section 1 and the volume of symmetric differences. Multiplication of two such bounded fields preserves it. Convolution preserves it by integrating the absolute kernel over nearby cells and bounding the remote tail. Equivalently, if labels agree to distance $l$, split the convolution at distance $l/2$, applying the local $L^1$ bounds after integrating the output on the cell.

Write $F_{k,j}(\xi,x)=F_k(S_j\xi,x)$ on the anchored cube, $0\le x_i<1$, and
$$
 b_j(q,k)=\int_{[0,1)^d}e^{-iq\cdot x}
            [F_{k,j}(\xi,x)-\mathbb E_\xi F_{k,j}(\xi,x)]\,dx .
$$
For $|q|\le\rho$, the cross spectral measure of $Q F_{\bar k},Q F_k$ under translations has density $h(q,k)/(2\pi)^d$ where
$$
 h(q,k)=\sum_{j\in\mathbb Z^d}e^{-iq\cdot j}
             \mathbb E_\xi[\overline{b_0(q,\bar k)}\, b_j(q,k)] .
 \tag{10.8}
$$
The periodic mean has only reciprocal frequencies and $Q$ removes the constant. For the rest, take the translation correlation in the uniform observation position, integrate its Fourier transform cell by cell in the two spatial arguments, and the phase is $e^{-iq\cdot(j+x'-x)}$, giving (10.8). This calculation is justified even in absolute integral over displacement for the correlation. For cells separated by $|j|$ approximate the centered inputs by conditional expectations on neighborhoods of radii $|j|/3$, then use independence and the rapidly small $L^1$ errors together with uniform boundedness. The same estimate gives convergence with any number of $q$ derivatives. The sum is analytic in $k$, uniformly smooth in $q$ and real for real $k$. With $F_k$ on both sides, instead of $F_{\bar k},F_k$, the norm spectral density is uniformly bounded by the same argument.

We claim
$$
 \sigma^2=h(0,0)=
 \sum_j\operatorname{Cov}_\xi\left(\int_{Q_0}F_0,\int_{Q_j}F_0\right)>0 .
 \tag{10.9}
$$
At $k=0$ the field is real. By the variance observation in Section 6.2 it suffices to find two periodic choices with different averages. For constant labels in each family, $c=0$ by (1.2), and the average becomes the torus energy $\int V(-\Delta)^{-1}V$ with mean zero inverse. The filter does nothing to its nonzero Fourier modes. The periodic Green function $G$ has $-\Delta G=\delta_0-1$, is analytic away from the origin and equals $\Phi$ plus a smooth analytic term near it. Indeed construct it by the nonzero Fourier coefficients $|2\pi j|^{-2}$. After subtracting $\Phi$ locally at the source and a quadratic with Laplacian one, the remaining distribution is harmonic, hence analytic. For this last fact convolve locally by radial approximate identities. Each regularization is harmonic, so a second radial smoothing of fixed smaller radius leaves it unchanged. Taking the first smoothing away proves smoothness and harmonic analyticity follows as in Section 6.2.

The self-ball terms are invariant by translation. For distinct disjoint balls the double integral of $G(x-y)$ is $f^2$ times its value at the center difference plus a constant independent of the centers, by subtracting a quadratic and applying the harmonic mean-value property twice. Vary the common half-separation $s$ in one family within $[a,2a]$. In the resulting formula the term for the two partners contains $2f^2 G(2sv)$ and all other center-dependent terms extend analytically through $s=0$, by the separation from other families. If the formula were constant on the allowed interval it would be constant by real analyticity down to $s=0$ on the positive side. This contradicts the singularity of $\Phi$. Here the *formula in center values* is continued, without requiring overlapping inclusions to have that energy. This proves (10.9).

## 10.4 Bounding the all-orders remainder and taking the boundary value

At $\delta=0$ compare $S_0^{-1}$ on $Q$ to the diagonal multiplier
$$
 R=[Q(D^2+2mk n\cdot D-\lambda^2 k^4)Q]^{-1}.
$$
The last term is a convenient strictly positive shift in the squared radius, chosen only for this comparison. Write $q_1=n\cdot q$, $q_\perp=q-q_1 n$. For $0<y\le y_0$,
$$
 |\,|q|^2+2mk q_1-\lambda^2 k^4\,|
           \ge c y ( |q|^2+\kappa |q_1|+\kappa^4).
 \tag{10.10}
$$
As in (10.5) first divide by $k$ and use the imaginary part to control the first and last terms. Then the triangle inequality controls $\kappa |q_1|$. By (10.7)–(10.8),
$$
 \|R Y(k)\|^2+\|R^*Y(\bar k)\|^2\le C y^{-2} J_d(\kappa),\qquad
 J_2=\kappa^{-3},\quad J_3=\kappa^{-1}|\log\kappa| .
 \tag{10.11}
$$
In fact the squared inverse without $y^{-2}$ integrates in $q_1$ to at most $C/(\kappa(|q_\perp|^2+\kappa^4))$ by extending to the whole line. The remaining bounded transverse integral gives these orders. The $O(\kappa^4)$ vector errors cost at most $C/y$ each in norm after applying $R$ or $R^*$.

Let $T=R^{-1}-S_0$, so $\|T\|\le C\kappa^4$. Use
$S_0^{-1}=R+RTR+RT S_0^{-1}TR$. Equations (10.5) and (10.11) show
$$
 L_0(k)=
 \int_{|q|\le\rho}\frac{h(q,k)}{|q|^2+2mk q_1-\lambda^2 k^4}
                  \frac{dq}{(2\pi)^d}
   +O\!\left(\kappa^4 y^{-3}J_d+\kappa^4 y^{-1}\sqrt{J_d}\right).
 \tag{10.12}
$$
Here the last error is from replacing the sources in the first term. Both errors give $o(\kappa^{d-2})$ under (10.6). This is where it matters to use two resolved sources, instead of just the worst inverse norm in the entire correction.

For real positive $k$ the denominator $a(q,k)$ in (10.12) has derivative at any root
$$
           \partial_k a= -|q|^2/k-3\lambda^2 k^3 <0 .
$$
Hence the boundary imaginary part of the displayed integral is the integral with $\pi\delta_{\rm D}(a)$ replacing $1/a$, where $\delta_{\rm D}$ denotes the Dirac distribution. To verify the boundary prescription, first use $k=\kappa(x+i\eta)$, $\eta>0$, and let $\eta\downarrow0$ in distributions of $x$. This agrees with (10.6) by applying that formula to the translated analytic function and using (10.10). For each fixed $\kappa$ on the compact support the roots are simple with derivative bounded away from zero. In finitely many neighborhoods factor out $k-k_*(q)$ with a real nonvanishing analytic factor on the axis. Subtract the numerator at that root after division by the factor. The residual is regular and real on the axis, and the remaining imaginary part is the elementary Poisson kernel with the indicated sign. Smooth real cutoffs and uniform local derivative bounds justify integration over $q$ as well. Away from roots the limit is real.

The sphere is centered at $-mk n$ with radius $\sqrt{m^2 k^2+\lambda^2 k^4}$, entirely within the low cutoff for small $k$. In polar coordinates about this center the delta integral gives
$$
       \frac{\pi s_d}{2(2\pi)^d}(mk)^{d-2}
                         [\sigma^2+o(1)] .
$$
Use the continuity in (10.8) and multiply by the prefactor following (10.6). This proves (10.2).

**Numerical.** [Small tests](../data/check_cone.txt) include exact binary projection toy matrices for (10.3)–(10.5), the inverse identity, forced near-shell cases of (10.10), the integrated bounds in (10.11) and a Lorentzian check of the surface factor. The operator estimates and limits above are analytic.
