# From the lattice to radial profiles

**Proved.** This part is qualitative until P4. We detail the input to the quantitative argument so that no existence assumption on exponents or continuum limits is implicit. In particular, no claim of unique conformal limit is used.

## P1. Mass on a plane

Write $|x|$ for Euclidean norm, $Q_r$ for the max-norm cube of radius $r$ and $g(r)=G(\lfloor r\rfloor e_1)$. Here $G(x)=\langle\sigma_0\sigma_x\rangle$ is at the critical point on $\mathbb Z^3$, with unit nearest-neighbour interactions and free exhaustion. The critical Gibbs state is unique by [Aizenman, Duminil-Copin and Sidoravicius, Corollary 1.5 and Proposition B.1](https://arxiv.org/pdf/1311.1937). Use the following classical inputs as stated in [Duminil-Copin and Panis (DP), (1.6), (1.7)](https://arxiv.org/pdf/2404.05700) and [Aizenman and Duminil-Copin, Proposition 5.1 (5.3) and Theorem 5.6 (5.24)](https://arxiv.org/pdf/1912.07973v4):
\[
 \frac{c}{r^2}\le g(r)\le\frac{C}{r},\qquad
 g(\|x\|_1)\le G(x)\le g(\|x\|_\infty),\qquad
 \frac{\chi_L}{\chi_r}\le C(L/r)^2 \quad (1\le r\le L), \tag{P1}
\]
where $\chi_r=\sum_{Q_r}G(x)$ and $g$ is nonincreasing. In particular $g(r)\le C A_r$ with $A_r=\chi_r/r^3$, by using the inner cube $Q_{r/3}$.

We recall the argument of [Huang (H), Theorem 3.2](https://hexagonmath.org/pdf/2612.02399v2). For dyadic $r$ let $P_r=\sum_{l\le r}\chi_l/l$, over powers of two starting at 1. This is comparable to the sum of $G$ on the square $S_r=Q_r\cap\{x_1=0\}$. Indeed summing over square rings gives the upper bound by (P1). In reverse, each site in the expanded $P_r$ has weight at most $C/(1+|x|)$ so $P_r\le C\sum_{j=0}^r (1+j)g(j)$, controlled by the square sum since the ring at $i$ has at least $1+i$ sites of value at least $g(2i)$. Pair any nonnegative weights on $S_l$ with the all-ones vector on $S_{2l}$. The latter has variance at most $Cl^2 P_l$ and row at least $c P_l$ on $S_l$ by translation and (P1). Thus every probability on $S_l$ has energy $G(\lambda,\lambda)\ge c P_l/l^2$.

Take $U$ to be the sum of the two spins at $\pm(R/2)e_1$ for dyadic $R\ge2$. Apply (F4) with the separator $S_m\cup\partial Q_m$ for a much larger dyadic $m$, using the inside vertex boundary. The loss is $2g(R)$. The surface contribution to squared prediction is at most $C A_m$. Indeed the covariance with $U$ there is at most $C A_m$ and every probability on the surface has energy at least $c A_m$ by pairing with the all-ones vector in $Q_{2m}$. Partition the plane into $S_R$ and $S_l\setminus S_{l/2}$ for dyadic $l>R$. On the piece indexed by $l$, including $l=R$, the row against $U$ is at most $C A_l$. All finite-set estimates pass by free exhaustion, since the finite spin Gram matrices remain positive definite in the limit by finite energy. Sum the bounds for squared prediction on the pieces and let $m\to\infty$. Then
\[
 \frac{g(R)}{A_R}\le C\sum_{l\ge R}
  \frac{A_l}{A_R}\frac{\chi_l}{lP_l}
 \le C'\sum_{j\ge0}\min\left(2^{-j},\frac{\chi_R}{RP_R}\right)
 \le C''\sqrt{\frac{\chi_R}{RP_R}} .
\]
For each dyadic $r\ge2$ choose $R\ge r$ with $\chi_R/R$ within a factor $4/3$ of the dyadic tail infimum, positive by (P1). Then $\chi_{2R}\ge 3\chi_R/2$, so $g(R)\ge c A_R$ by the mass in the outer shell. Hence $P_r\le P_R\le C\chi_r/r$. Since $P_r-P_{r/2}=\chi_r/r$, iteration, dyadic rounding and (P1) give, for some $\alpha_0>0$,
\[
 c(L/r)^{1+\alpha_0}\le\chi_L/\chi_r\le C(L/r)^2,\qquad
 G(x)\asymp A_{|x|}\asymp g(|x|)\quad(|x|\ge1). \tag{P2}
\]
For the last comparisons take a fixed multiple $M$ with $\chi_{Mr}\ge 2\chi_{3r}$ and use the shell beyond $3r$ to lower bound $g(3r)$.

## P2. Compactness and rotation of pairs

We use the rotation principle of [Qiu, Theorem A, Theorem 4.3 and Corollary 4.4](https://arxiv.org/pdf/2611.35889v1). Here are details of a spatial proof using the complex angle of that paper, to state exactly the needed convergence and its scope.

Through any sequence of integer $R\to\infty$ one can take a subsequence with
\[
  G(x)/g(R)\longrightarrow k(|x|/R)
  \quad\text{locally uniformly off the origin in scaled coordinates}. \tag{P3}
\]
This notation means that the difference tends to zero. The continuous profile satisfies $k(1)=1$ and is strictly positive. In lattice Riemann sums the convergence is also locally integrable in three dimensions. Indeed (P2) gives upper bounds $C t^{-2+\alpha_0}$ for $t\le1$ (replace $t=0$ by $1/R$), $C/t$ for $t\ge1$, and a uniform positive lower bound on each compact subinterval. The same argument on a coordinate plane gives local integrability there.

For the proof, let $v$ be a coordinate unit vector or a signed sum of two different ones, with either orientation, and let $\theta$ be reflection in $v\cdot x=0$. We have reflection positivity for spin polynomials on the closed half-space. Indeed in symmetric finite boxes condition on the spins on the mirror and use independence and reflection of the two sides. For a coordinate bond mirror the crossing factors are $\cosh(\beta_c)(1+\tanh(\beta_c)\sigma_x\sigma_{\theta x})$, and expansion gives a nonnegative sum of squares. Take free exhaustion. Planes translated to $v\cdot x=m$ with integer $m$ are site mirrors, also for diagonal $v$.

On the span of spins on the nonnegative side use the semidefinite pairing $\langle X\,\theta Y\rangle$ and let $T$ shift by $v$. Translation invariance gives symmetry, and $T$ is positive by the mirror one half step behind the original one, a site mirror for the diagonal. The sequence of norms of $T^j X$ is bounded and log convex by Cauchy–Schwarz, hence nonincreasing, including the null case. Thus $T$ descends to a positive self-adjoint contraction on the Hilbert completion.

For $x\cdot v\ge c_0 R$ write $x=w+mv$ with $0\le w\cdot v<|v|^2$, so $G(x)$ is the pairing of $\sigma_0$ with $T^m\sigma_w$. The squared norm of $T^j\sigma_w$ is $G(w-\theta w+2jv)$. For $j$ a positive fixed fraction of $R$ it is $O(g(R))$ by (P2), also for $w=0$. Put $\lfloor m/4\rfloor$ powers on each end (or a fixed positive multiple of $R$ less than $m/4$) and use $\sup_{0\le t\le1}(1-t)t^{\lfloor m/2\rfloor}\le C/m$. It follows that a step by $v$ changes the pair by $O(g(R)/R)$. In a neighbourhood of any nonzero scaled point there is a basis of the lattice with this property. Use a signed dominant coordinate and add each other coordinate with a sign making its projection nonnegative at the centre. The three projections remain positive nearby. This proves local equicontinuity on the mesh, and extraction gives a continuous density $K(x)$ away from zero.

Moreover $K(tn+y)$, $n=v/|v|$ and $y\perp n$, extends holomorphically to $\Re t>0$ with modulus at most
$C\max(1,(\Re t)^{-2+\alpha_0})$. Take $w/R\to y$ on the lattice plane $w\cdot v=0$, replace $T^m$ by $T^{Rt/|v|}$ in the spectral integral and divide by $g(R)$. Splitting off real powers at both ends as above gives this bound locally for large $R$, uniformly in $w$, by (P2). Noninteger real times agree with the mesh limit by the same difference bound since $1-t^\epsilon\le1-t$ for $0\le t,\epsilon\le1$. Normal families and uniqueness of continuation give the extension and continuous dependence on the real transverse displacement. At $y=0$ one has a positive spectral measure, hence derivatives with alternating signs by local uniform analytic convergence.

To see radiality fix $z\ne0$ and average
$K(e^u\cos\phi,e^u\sin\phi,z)$ against a Gaussian density $\gamma(u-a)$ of arbitrary positive variance. The average is $\pi/2$-periodic by lattice symmetry. In a frame with first axis rotated by $0$ or $-\pi/4$, write $\theta'$ for the angle relative to that axis. In each open quadrant put $s=\pm\sin\theta'$, $c=\pm\cos\theta'$ with signs chosen for positivity. Symmetry in both axes permits these signs. Substitute $w=u+\log s$. The resulting integral is
\[
 \int_{\mathbb R}\gamma(w-a-\log s)
    K(e^w c/s,\ e^w,\ z)_{\text{in that frame}}\,dw .
\]
In the vertical strip over the quadrant both $s$ and $c/s$ have positive real parts, using
$|\Re\cot(x+iy)|=|\sin 2x|/(\cosh 2y-\cos 2x)$.
Take the principal logarithm. The analytic bound just proved gives local normal domination of the integral, so these strips glue by agreement on their real overlaps to an entire function. For each real part there is a choice of frame with $|\sin(2\Re\theta')|\ge 1/\sqrt2$. In that frame $|s|\asymp e^{|\Im\phi|}$ and $\Re(c/s)\gtrsim e^{-2|\Im\phi|}$. Since $|\Im\log s|\le\pi/2$, integrating the bound against the shifted Gaussian costs at most $C_{a,\gamma}e^{2|\Im\phi|}$ (the real shift supplies one compensating exponential inside the negative power). Contour translation thus kills every nonzero Fourier mode, whose frequency is at least four. Let the variance decrease to zero and then use continuity also at $z=0$ off the origin. Rotating around each axis gives (P3).

## P3. Spectral shape

Write
\[
 F(t)=t k(t),\quad H(t)=\int_0^t F(s)\,ds,\qquad
 C(s,t)=\frac{H(s+t)-H(|s-t|)}{2st},\quad c=C(1,1).
\]
Here $C(s,t)$ is the potential at radius $t$ of probability $\pi_s$ uniform on the sphere of radius $s$ for the kernel $k$, by polar integration. Its value at $t=0$ is $k(s)$. The formula is continuous on positive radii even across $s=t$ by (P2).

**Claim.** $F$ is completely monotone and log convex. For $D>0$ consider the transverse smear
\[
 L_D(t)=\int_{\mathbb R^2} e^{-|u|^2/D} k(\sqrt{t^2+|u|^2})\,du
       =2\pi e^{t^2/D}\int_t^\infty e^{-r^2/D}F(r)\,dr.
\]
Its alternating derivatives are nonnegative, since the Gaussian in the transverse variable is an autocorrelation. More explicitly, first take the autocorrelation of a compact continuous function. Use the spectral powers above with the same plane spin sum at each end, with Riemann weights $R^{-2}$ times that function, so the spectral measure is positive. The uniform complex bounds give convergence of derivatives at positive times. Approximate a Gaussian in $L^1$ by compact cutoffs, using again the bounds uniform in transverse displacement. For each of these positive spectral integrals $-L'_D$ is log convex by Cauchy–Schwarz on the differentiated measure, a property preserved by these limits. Now $L_D=O(\sqrt D)$ on compact subsets of $t>0$ for $D\ge1$, by (P2), and $L_D'=2t L_D/D-2\pi F$. Thus $-L'_D\to 2\pi F$ there with all derivatives by induction in this identity. This proves the claim. Compare H Lemma 5.4, where monotonicity suffices.

## P4. Explicit profile bounds

On the unit sphere the minimal energy of a probability for the kernel $k$ is $c$. The corresponding statement for a closed radial band $T=[1-h,1+h]$ has the lower bound
\[
 e(T)=\min_{s,t\in T} C(s,t). \tag{P4}
\]
Here are the details for discrete predictors. Take normalized probability measures on the scaled lattice band and a weak limit $\lambda$. By (P3) their energy divided by $g(R)$ has liminf at least the $k$-energy of $\lambda$. To include atoms, note that for arbitrarily small $t$ the minimum scaled pair at separation $\le t$ is at least $k(2t)-o(1)$ by (P1) and (P3) and $k(2t)\to\infty$ since $F$ is nonincreasing. One may truncate the kernel at any fixed height first. The continuous kernel is positive semidefinite on smooth densities by the integrable convergence. Rotational averaging cannot increase their energy by this positivity, giving (P4) by integration over the radii. For a measure of finite energy mollify by nonnegative smooth radial probabilities of radii tending to zero. The mollified energies converge by domination. Indeed (P2) gives $k(r/2)\le C k(r)$ and the average of $k$ on the ball of radius $r$ is at most $C k(r)$ by summation on dyadic shells with the relative power in (P2). They bound the mollified kernel by $C k$ both inside and outside twice the mollifier width, for scaled copies of one bounded bump. Apply the result to the slightly enlarged bands and pass to the limit. Infinite energy requires no argument.

Take $f$ a spin at the centre, $l$ a spin at radius $t>1$, and separate them by a lattice shell of vanishing relative width at radius 1 (width two in lattice units suffices). Apply (F4) to $x f+y l$ for $x,y>0$. To obtain the *spherical* rather than the maximal row for the second term, take $l$ instead to be an average on a smooth radial probability in a small band about $t$, then let that band shrink after (P3). Indeed for a fixed smooth density each rescaled row converges uniformly on the separating band by local integrability. The loss is at least the mixed part since the deletion disconnects the supports. Thus
\[
 2xy k(t)\le (x+y C(1,t))^2/c.
\]
Optimize $x/y$ and let $t\to\infty$. Here $C(1,t)/k(t)\to1$, because $k$ is decreasing and convex with $|k'(u)|\le 2k(u/2)/u\le C k(u)/u$ by (P2). It follows that $c\le 2$. The same argument at every radius, and convexity of $F$, give
\[
 1\le C(t,t)/k(t)\le 2,\qquad
 1\le C(s,t)/k(t)\le 1+(s/t)^2\quad(0\le s\le t). \tag{P5}
\]
For the latter inequality, $C(s,t)/k(t)$ is the symmetric average of $F$ on $[t-s,t+s]$ divided by $F(t)$. Its Taylor series for $s<t$ has nonnegative even coefficients by P3 and the right half-plane analyticity in P2. At $s=t$ the sum follows by continuity and monotone convergence. Every nonconstant term is reduced by at least a factor $(s/t)^2$ upon shrinking the radius.

The tangent line to $\log F$ at $t$ gives $2\ge\sinh(q)/q$ with $q=-t F'(t)/F(t)$, so $q<11/5$ (sum the first four terms of the series). In particular $k(t)\le t^{-16/5}$ for $0<t\le1$. Also $H(t)\le H(2t)\le4t F(t)$, so $H(t)t^{-1/4}$ is nondecreasing. Hence
\[
 H(t)\le 2c(t/2)^{1/4}\quad(0<t\le2),\qquad
 k(t)\le 4\cdot 2^{-1/4} t^{-7/4}\quad(0<t\le1),\qquad
 k(t)\le t^{-1}\quad(t\ge1). \tag{P6}
\]
For the middle bound use $tF(t)\le H(t)$. All the numerical inequalities in this section refer to the normalization $k(1)=1$.

