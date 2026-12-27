# A plane separator with a family of spherical predictors

**Proved with a computer-assisted (certified) scalar estimate.** For $p$ from the logarithmic limits,
\[
                         p<1.4999979 . \tag{MIR}
\]
Here we use [V1](variation.md), the additional [four-point input, B1](bootstrap/input.md), [finite.md](finite.md) and [profiles.md](profiles.md). The proof does not require a conformal block expansion. The idea is to measure the error of an attempted linear prediction from the other side of a **plane**. The plane requires only one mirror estimate for the probability of escape. We use the conformal transformation back to a sphere for the prediction norm and the mixed fourth cumulants. Put $D=21/10^7$ and argue by contradiction for $0<\delta=3/2-p\le D$. Strict positivity of $\delta$ already follows from [O1](onesided.md).

## Y1. Error of a positive predictor

Here is the finite calculation with the normalizations explicit. Let $Z\ge0$ be supported outside $T$ and let $P=\sum_i b_i P_i$ be supported on $T$ with $b_i\ge0$. Each $P_i$ is an average of tests $V=a_l\mathbf 1_l$ at single sites $l$ with $a_l>0$. The averaging measure is a probability, so it need not coincide with $P_i$. Let $g>0$ be the unit for covariances. Write $G_g=G/g$,
\[
 u_i=G_g(P_i,Z),\quad w_i=G_g(P_i,P),\qquad
 U_i=J(P_i,Z,Z,Z)/g^2,\quad V_i=J(P_i,P,P,P)/g^2 .
\]
Use any upper bounds $e_i$ for $a_l^2/g$ times the probability that the two-vacuum component at $l$ in a graph missing an arbitrary subset of $T$ exits $T$, uniformly within the average defining $P_i$. The probability is zero at an absent site. Then
\[
 \frac{G(Z,Z)-G_{-T}(Z,Z)}{g}\ge
        2G_g(P,Z)-G_g(P,P)-2\sum_i b_i h_i , \tag{Y1}
\]
where $h_i$ can be initialized to $u_i$ and updated any finite number of times by
\[
 h_i\ \longleftarrow\ \min\left(u_i,
   \sqrt{\sqrt{e_i\,\min(u_i,h_i+w_i/2)\,U_i}
              +\tfrac13\sqrt{e_i w_i V_i}}\right). \tag{Y2}
\]
All arguments inside this operation can be replaced by upper bounds.

Indeed minimize the quadratic on $Z-tP$ over these subgraphs, $0\le t\le1$, as for (O2). At a minimizing Gram matrix $K$, put $r_l=[K(V,Z-tP)]_+/g$, $z_l=K(V,Z)/g$. Then $0\le r_l\le z_l\le G_g(V,Z)$ and $z_l\le r_l+t G_g(V,P)$. By the proof of (O2), using (F2) in the minimizing graph and retaining $z_l$ in the first product,
\[
 r_l^2\le
    \sqrt{e_i z_l J(V,Z,Z,Z)/g^2}+
          t^2\sqrt{e_i G_g(V,P) J(V,P,P,P)/g^2}.
\]
In detail, square the signed row using the mean of the loss from erasing the two-vacuum component. On confinement the loss is nonpositive by minimality. On escape the loss is at most the sum of the two unmixed losses with coefficients $1,t^2$. Cauchy–Schwarz on the escape event, (F2) and monotonicity of $J$ give the display, since a single multiplier $a_l$ occurs in each of the two arguments $K(V,Z)$ and $J(V,Z,Z,Z)$ and the remaining square goes in $e_i$.

Average over $l$ and uniform $t$. If $h_i$ bounds the average of $r_l$, then the average of $z_l$ is at most $\min(u_i,h_i+w_i/2)$. Cauchy–Schwarz on the first product and then on $r_l$ gives (Y2), with $1/3$ from integrating $t^2$ separately in the second product. A measurable minimizer can be chosen among finitely many graphs. The derivative of the minimum divided by $g$ is $-2K(P,Z-tP)/g$ almost everywhere, bounded below in the integral by using the positive parts. The endpoint at 1 is at most $G_g(Z-P,Z-P)$. This proves (Y1).

## Y2. Conjugating the separator

Use continuum units for length, a lattice of mesh $1/R$, and $g=g_R$. In the original continuum coordinates put $B_t=e^{pt/2}\pi_{e^t}$ for spherical probability $\pi$, and use $G$ for the limiting kernel $|x-y|^{-p}$. Thus
\[
 G(B_t,B_s)=K_p(s-t),\qquad
 K_p(s)=\tfrac12\int_{-1}^1[2(\cosh s-v)]^{-p/2}\,dv.
\]
Write $Z$ for a fixed positive combination of $B_t$ at negative log radii, $\bar Z$ for the same combination with $t$ replaced by $-t$, and $P=\sum_i b_i B_{t_i}$ with $t_i>0$. Use $A(s)=G(B_s,Z)$ and $B(s)=G(B_s,P)$.

Take
\[
 m(x)=(x-e_1)/|x-e_1|^2+e_1/2,\qquad a(x)=|x-e_1|^{-2}.
\]
Send tests to the image points with additional weight $a(x)^{p/2}$. All two-point energies and mixed $J$'s are unchanged in the limit by (B1), since distances are multiplied by $\sqrt{a(x)a(y)}$. Reflection in the plane of first coordinate zero now exchanges the images of $Z,\bar Z$ with these weights. Indeed $m(Ix)$ is the reflected point for $Ix=x/|x|^2$ and $a(Ix)=|x|^2 a(x)$. The first coordinate of $m(x)$ is $(|x|^2-1)a(x)/2$.

First replace each original sphere by a smooth radial average on a sufficiently thin band keeping its coefficient, and round the transformed points in lattice units by the nearest-site rule. Use reflection-symmetric rounding, which is unambiguous almost everywhere. In particular $P_i$ for (Y1) is the image of the smoothed $B_{t_i}$ with multiplier $e^{pt/2}a(x)^{p/2}$ at log radius $t$ in the band. All image supports are compact and off the plane. At fixed bandwidth the convergence of mixed $J/g_R^2$ follows by (B1) on independent samples as in B2. For domination, each scaled pair at distinct continuum positions is at most $C|x-y|^{-p_+}$ on the compact supports by (A1+) including rounding, with $p_+<3/2$. The Wick bound gives a sum of products at disjoint pairs, integrable against the bounded densities. This works in either set of coordinates. The same argument gives convergence of all two-point energies.

Take as $T$ the closed positive half-space including the plane, and apply (Y1) to the image of $Z$. Its loss equals that upon deleting the plane alone by nearest-neighbour separation. Work in symmetric free boxes and pass by exhaustion. In any minimizing graph (F7) bounds the probability of exit by $2g(2s)$ where $s$ is the lattice distance to the plane. Using (V1) and compactness, the normalized upper bounds on escape after shrinking the bandwidth can thus be taken as
\[
         e_i=2(2\sinh t_i)^{-p}. \tag{Y3}
\]
Indeed the squared multiplier is $e^{pt}a(x)^p$ and the limit of $2s/R$ is $(e^{2t}-1)a(x)$.

Apply (F4) to the **sum** of the transformed tests $Z+\bar Z$ with the plane as separator. Its loss is twice the preceding loss plus twice the mixed energy. Its squared prediction in units of $g_R$ has upper limit at most $4A(0)^2/K_p(0)$ as the bandwidth tends to zero. Here are details for this bound, including the unbounded part of the plane. Restrict first to a disk of fixed large radius $M$ in scaled units. Take a sequence of nonnegative predictors normalized to be probabilities and a subsequential weak limit there. The numerator divided by $g_R$ converges by uniform convergence off the supports. The energy divided by $g_R$ has liminf bounded below by its continuum value as in (P4), by truncating the energy kernel. Pull the limiting measure back to the unit sphere using the inverse test transformation. Its mass is some $m_0>0$. The energy is at least $m_0^2 K_p(0)$ by (P4) and the numerator is $2m_0 A(0)$ with the smoothed $A$. For the exterior plane annuli of radii $l=2^j M$ the numerator against a probability is at most $C g_{\lfloor l R\rfloor}$ and the energy is at least $c g_{\lfloor l R\rfloor}$ by axial comparison. Use the sum bound after (F4), obtaining a total additional cost at most $C\sum_{j\ge0}(2^j M)^{-1}$ in scaled units. One may first exhaust the graph at fixed $R$ by using a finite plane cut together with the outer layer of a large cube, whose prediction cost tends to zero by the same argument. The two individual losses and the mixed loss then converge to the plane-deletion quantities by free exhaustion.

Consequently, retaining (Y2) with $u_i=A(t_i),w_i=B(t_i)$ and upper bounds for the limiting $U_i,V_i$ specified below,
\[
 G(Z,\bar Z)-\frac{2 A(0)^2}{K_p(0)}
                 +2G(Z,P)-G(P,P)\ \le\ 2\sum_i b_i h_i . \tag{Y4}
\]
All limiting tests in this display are unsmoothed. For $J$ only upper limits are needed and they can be computed before transforming by $m$.

## Y3. Fourth cumulants

Use (F6) with neighbourhoods of radius $\lfloor\tau R\rfloor$ for $\tau=10^{-24}$. By (V1), (A1+) and ordinary shell summation the denominator in units $4\pi R^3 g_R^2$ tends to $\tau^{2\delta}/(2\delta)$. In detail the limit holds off zero by (V1) and the contribution of relative distances at most $b$ is $O(b^{3-2p_+})$ as $b\downarrow0$. Thus as in (U4), with $H_X$ the potential of a smoothed test $X$, we can use for $U_i$ the limit as smoothing is removed of
\[
  12\delta\,\tau^{-2\delta}
   \int_0^\infty r^2 H_{B_{t_i}}(r)H_Z(r)
             \left(\sup_{|u-r|\le\tau,\,u\ge0}H_Z(u)\right)^2 dr .
\]
For $V_i$ replace $Z$ by $P$. Rounding a smooth probability instead of using Riemann weights gives the same row limits because of the integrable bounds in U1. The tails at infinity use the uniform $C/r$ row bound. 

For the small neighbourhood supremum take a sphere of radius $u\in[.2,5]$. Where the original distance is at least $10^{-18}$, any change of size $\tau$ increases its inverse power by a factor at most $(1-10^{-6})^{-3/2}<1.000002$. The remaining points, if present, have distance $\le2\cdot10^{-18}$ at the new observation point. For a uniform sphere the radial distance density at an observation radius $r$ is $d/(2ru)$ for $|r-u|<d<r+u$ by integrating the cosine. Here $r\ge u/2$, so the contribution from that part after moving is bounded by $2\sqrt{2\cdot10^{-18}}/u^2<8\cdot10^{-8}$. In this case the original potential is at least $11^{-3/2}$. The supremum therefore costs a factor at most $1.00001$, also for mixtures. Convergence of smoothed spherical potentials to these potentials is uniform on compact sets by the same distance density bound.

Write $K=K_{3/2}$ and use $A_*,B_*$ for the analogous sums with $K$. For real $s$ we have
\[
      K(s)-2D\le K_p(s)\le
                   (2e^{|s|/2})^D K(s).
\]
In the integral for $K_p$, the normalized distance is at most $2e^{|s|/2}$. Below distance 1 the deficit is bounded using the distance density $d/2$ and $1-d^\delta\le D(-\log d)$, giving at most $(D/2)\int_0^1(-\log d)d^{-1/2}\,dd=2D$.
After substituting $r=e^s$ the integrand of the radial bound for $U_i$ is
$e^{2\delta s}K_p(s-t_i) A(s)^3$.
The corresponding formula for $V_i$ uses $B^3$. For $|s|\le16$ either integrand is at most its starred counterpart (without the exponential) times
$\exp(D(6+4\cdot16))<1.00015$, since the log radii have absolute value at most 1.55. For $|s|>16$ the bound $K(s)\le\sqrt2 e^{-3|s|/4}$ gives a tail of at most
\[
      8\int_{16}^\infty \exp(-3(s-1.55)+D(6+4s))\,ds<10^{-12}.
\]
Here and in the code each of $Z,P$ has sum of coefficients at most 1 in the $B_t$ basis. Define
\[
 I_i(W)=10^{-12}+\int_{-16}^{16}K(s-t_i) W(s)^3\,ds.
\]
Since $\tau^{-2D}\le 1.00024$ and
$1.00024\cdot1.00001^2\cdot1.00015<1.001$, in (Y2) we may use
\[
                 U_i\le12D\cdot1.001\, I_i(A_*),\qquad
                 V_i\le12D\cdot1.001\, I_i(B_*).\tag{Y5}
\]

## Y4. Simultaneous addition of the predictors

**Computer-assisted (certified).** [mirror.py](tests/mirror.py), [output](tests/mirror.txt), gives the preliminary exclusion with the smaller cutoff $D=17/10^7$. It uses the following inputs. In the arrays the first coordinate is $1000$ times the log radius and the second $1000$ times the weight. The three entries of $Z$ are $(-840,560),(-1056,331),(-1271,109)$. The 18 predictor entries are given in the file. For the integral in (Y5) it uses upper rectangles of width $1/2000$. In a grid cell the largest value of each shifted $K$ is attained at the nearer endpoint by monotonicity in absolute distance. All shifts are grid points. For $r=\exp(-|s|/2)$,
\[
                K(s)=\frac{2r^{3/2}}{\sqrt{1+r^2}+\sqrt{1-r^2}} .
\]
Bound $r$ by starting at 1 and multiplying outward-rounded integer intervals by the bounds from the third and fourth Taylor polynomials for $\exp(-1/4000)$. The displayed formula then uses directed integer square roots. For nonintegral-test entries the distances of log radii are below 4, so $K_p\le1.00001 K$ and $K_p\ge K-2D$. For (Y3), $e_i\le2.00002(2t_i+t_i^3/3+t_i^5/60)^{-3/2}$ by the positive series and $(2\sinh t_i)^\delta\le e^{1.55D}$ when $t_i>0$ and $2\sinh t_i\ge1$.

After twelve substitutions in (Y2), the left of (Y4) is at least $0.050561151$ and the right is at most $0.050130560$. This contradiction gives $p<1.4999983$. The finite positive-residual version used in (Y2) is also checked in [erasure.py](tests/erasure.py), [output](tests/erasure.txt).

## Y5. Adding the predictors successively

**Proved.** There is a stronger version of (Y1)–(Y2). Fix the order of predictors. Let
\[
 P_{[i]}(t)=\sum_{j<i}b_jP_j+t b_i P_i,\qquad
  w_i^*=\int_0^1G_g(P_i,P_{[i]}(t))\,dt,\qquad
  V_i^*=\int_0^1 J(P_i,P_{[i]}(t),P_{[i]}(t),P_{[i]}(t))/g^2\,dt.
\]
In (Y1) and (Y4) one may instead initialize $h_i=u_i$ and update
\[
 h_i\ \longleftarrow\
 \min\left(u_i,\sqrt{\sqrt{e_i\min(u_i,h_i+w_i^*)U_i}
                          +\sqrt{e_i w_i^* V_i^*}}\right).             \tag{Y6}
\]
In fact, minimize as in Y1, now on the signed test $Z-P_{[i]}(t)$ on segment $i$. Consecutive minima have equal values at the common endpoint even if the minimizing deletion is different. The derivative on that segment uses $b_iP_i$ only, and integrating its lower bound uses just the residuals for this $i$. For a sample $V$ for $P_i$ put $r_l=[K(V,Z-P_{[i]}(t))]_+/g$. The bound for $r_l^2$ in Y1 now uses $P_{[i]}(t)$ throughout its second square root, with no external factor $t^2$. The mean of $z_l$ is at most $u_i$ and is also at most $h_i+w_i^*$. Apply Cauchy–Schwarz separately to each square root on the joint probability space of the sample and the time $t$, and use $\mathbb E r_l\le(\mathbb E r_l^2)^{1/2}$. This proves (Y6). The endpoint upper bound on the quadratic uses the final $P$ exactly as before. The limiting argument of Y2 is unchanged since all time-dependent expressions before taking square roots are polynomials of bounded degree in $t$ with converging coefficients, or bounded above term by term as in Y3.

**Computer-assisted (certified).** Use $D=21/10^7$. In [order_bound.py](tests/order_bound.py), [output](tests/order_bound.txt), the six entries of $Z$ and 23 of $P$ have first coordinate $1000$ times the log radius and second coordinate $10000$ times the weight. The order is increasing log radius. All supports, mass bounds and shifts meet Y3 and Y4. The K tabulation, escape bound and the upper two-point bound are shared with [mirror.py](tests/mirror.py). The lower bound $K-2D$ is reset explicitly. The entry $w_i^*$ uses the preceding rows plus half of the new one. To bound $V_i^*$, for each upper rectangle in Y4 let $y$ bound the preceding sum of the weighted kernels and $u$ the new summand, before scaling by the common denominator. The normalized integrand in (Y5) uses the current kernel times the cube of their sum with weight $t$ on the new term. Use the exact identity
\[
          4\int_0^1(y+t u)^3\,dt=4y^3+6y^2u+4yu^2+u^3 .
\]
Thus, as in (Y5), the integral bound for $V_i^*$ uses a single additive $10^{-12}$ for the tails. The other integral for $U_i$ uses $Z$ unaltered. The scalar bounds in Y3 still hold at this larger $D$, as does the escape estimate since $\exp(1.55D)<1.00001$. After twelve substitutions in (Y6), the left side of (Y4) is at least $0.049740385$, the right side at most $0.049468258$. This contradiction proves (MIR).

**Numerical.** The original search in [ordered.py](tests/explore/ordered.py), [output](tests/explore/ordered.txt), tested both orders with a discretization in time. The reverse order gave no strict separation there. The finer [ordered2.py](tests/explore/ordered2.py), [output](tests/explore/ordered2.txt), suggested the final weights. The proof integrates in time by the polynomial identity above. [erasure.py](tests/erasure.py), [output](tests/erasure.txt), checks the pointwise residual bound, (Y6) and the integrated comparison on each segment in two orders by exact arithmetic on small graphs.
