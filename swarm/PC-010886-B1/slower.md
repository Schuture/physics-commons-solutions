# Excluding slow decay by a maximum principle in four positions

**Proved.** We show that
\[
 \frac{g(R)}{g(r)}\le C (R/r)^{-1-10^{-130}}\quad(1\le r\le R). \tag{L1}
\]
The exponent is deliberately conservative. The point is to get a definite number without assuming scale invariance. The qualitative idea that Coulomb covariance is incompatible with a nonvanishing fourth cumulant occurs in [Wang, Lemma 4.2 and Theorem A](https://hexagonmath.org/pdf/2612.02303v2), [Hübner, Theorem 1.1](https://hexagonmath.org/pdf/2612.02410v2), and [Huang, Lemma 5.4](https://hexagonmath.org/pdf/2612.02399v2). Here we work with near-Coulomb covariance. We will need neither continuation of higher moments to other geometries nor estimates of capacity near a line. A barrier selects a direction of the Laplacian which can actually be tested by lattice reflection positivity.

## L1. What very little change of $F$ would imply

Use [profiles.md](profiles.md) and set
\[
 T=10^{12},\qquad q=10^{-116},\qquad
 a_0=10^{-32},\qquad b_0=e^{T+4}.
\]
Suppose a limiting profile satisfies $F(a_0)/F(b_0)\le 1+q$. Then $1-q\le F\le 1+q$ throughout the window by monotonicity and $F(1)=1$. For $r/2,r$ in the window, complete monotonicity and the Taylor formula at $r$ with nonnegative remainder toward the left give
\[
 |F^{(n)}(r)|\le 2q\, n!(2/r)^n\quad (n\ge1).
\]
In dimension three $\Delta k=F''/r$ and $\Delta^2 k=F^{(4)}/r$ away from the origin. In particular
\[
 |\Delta k(r)|\le16q/r^3,\qquad |\Delta^2 k(r)|\le768q/r^5. \tag{L2}
\]

Take a further subsequential limit of $J/g(R)^2$ as a distribution in four distinct points in $\mathbb R^3$. Concretely one can take the step functions with points rounded down on the mesh. On compact subsets off coincidences these are locally bounded by (F1) and (P3). Weak limits on all such sets exist after extraction by a countable exhaustion and weak compactness in $L^2$ on each set. Convolve separately in each point with the same nonnegative smooth radial probability density of support radius $10^{-36}$, writing $J_0$ for the resulting smooth function wherever the supports are disjoint. The mollifier stays at that fixed absolute size. Define
\[
 j(X)=T^{-1}\int_0^T e^{2t}J_0(e^t X)\,dt,\qquad
 X=(x_1,x_2,x_3,x_4).
\]
Use the geometry
\[
 r_{ij}=|x_i-x_j|,\quad d_i=\min_{j\ne i}r_{ij},\quad m=\min_i d_i,\quad
 y_i=x_i-\bar x,\quad s^2=\sum_i |y_i|^2,\quad
 \Psi=\prod_{i<j} r_{ij}^{-1/3}.
\]
Here $\bar x$ is the centroid. In the compact region modulo translations
\[
  1/2\le s\le2,\qquad m\ge10^{-26}s, \tag{L3}
\]
we have
\[
 0\le j\le 2\min_{ij|kl}(r_{ij}r_{kl})^{-1}\le 2\Psi,\qquad
 j(X/s)/s^2\ge j(X)-4\Psi/T . \tag{L4}
\]
In fact the pointwise upper bound follows from (F1) at each $t$, even for $-1\le t\le T+1$, since the distances are changed by at most $2\cdot10^{-36}$, and $r_{ij}\le\sqrt2 s$. The last inequality in the first bound uses the geometric mean of the three products. The scale change only translates the averaging interval by $-\log s$. Translation invariance in the spatial arguments follows from lattice translation invariance, by testing against smooth bumps and translating by a nearest lattice displacement before passing to the limit.

### A lower test at a regular tetrahedron

For a regular tetrahedron $X_*$ of side 1 centred at zero, $j(X_*)>1/100$. We verify this by (F9). At each fixed $t$ measure lengths in units $M=e^t R$ and correlations in units $g(R)e^{-t}$, with $J$ in the square of that unit. Use the lattice ball of radius $M/2$ and its uniform probability $\mu$. On this ball, for all choices of the four marks in the mollifier supports, the rescaled rows $a_i$ are bounded away from zero. Uniformly for large $R$ they satisfy
\[
 \sum_i a_i(u)^{-2}\le 4\cdot .64.
\]
Indeed the squared distance sum to the original vertices from $u/M$ is $4(|u/M|^2+3/8)\le 4\cdot .625$, and every distance lies strictly between $.1$ and $1.2$ up to the small perturbations. Use (P3) and the assumed window. Set $w(u)=\mu(u)/\prod_i a_i(u)$ in (F9), which is homogeneous in the stated units. The left side is one. For a pairing, cancelling the row factors leaves the product of two expressions such as
$a_i(u)^{-1}a_j(v)^{-1}+a_j(u)^{-1}a_i(v)^{-1}$.
By Cauchy–Schwarz on each and the arithmetic-geometric mean at each site, the product is at most $(4\cdot .64)^2/4$.

The mean of the rescaled squared kernel against $\mu\otimes\mu$ has upper limit at most $25$. To see this use $B(\lfloor M\rfloor)$ divided by the ball cardinality and the square of the unit. The cardinality is asymptotic to $\pi M^3/6$. Above relative radius $\epsilon=10^{-24}$ the normalized radial integral is bounded by $\int_\epsilon^1 F(e^t r)^2 dr\le (1+q)^2$. Below it the bound in [faster.md](faster.md), (U1), contributes at most $\epsilon\,10^{18} F(e^t\epsilon)^2$ in the limit. Together the estimate is $24(1+q)^2(1+10^{-6})<25$. Thus each scaled $J$ has lower limit at least $1/(2\cdot4\cdot .64^2\cdot25)>1/100$. The uniformity over the mollifier supports permits passing to the convolution. Integrating in $t$ proves the lower test.

### The directional estimate

Call $i$ exposed if some unit normal parallel to a coordinate axis or a signed face diagonal gives
\[
 n\cdot (x_i-x_j)\ge d_i/64\quad (j\ne i).
\]
At any such index in (L3),
\[
              |\Delta_i j(X)|\le 10^{11}\sqrt q\, d_i^{-3}m^{-1}. \tag{L5}
\]
Here $\Delta_i$ is the three-dimensional Laplacian in the $i$th position. Use the plane halfway across the projected gap. At scale $e^t$ each point on one side is separated from every reflected point from that same side by at least $e^t d_i/128$, including the supports of the mollifiers. The distances in (L2) and their halves remain in the window.

For clarity, apply Cauchy–Schwarz in the reflection form first on the lattice. Choose the nearest parallel site mirror, with error $O(1/R)$ in continuum coordinates. The derivative in the convolution uses a signed linear test, the Laplacian of the mollifier. The other factor is a product of three spins smeared with nonnegative mollifiers. For spin sums normalized by $1/\sqrt{g(R)}$ the first squared norm converges to the integral of $\Delta^2 k$ between the reflected supports, by (P3), change of variables and integration by parts on the two tests. It is at most $768q(128/d_i)^5 e^{-5t}$ by (L2). For the other squared norm Wick domination from F1 gives at most
\[
        15(256/d_i)(256/m)^2 e^{-3t}
\]
in the upper limit. Every pairing has at least one cross-plane pair. All cross-plane distances are at least $e^t d_i/128$ and same-side distances are at least $e^t m/2$. The first and second squared norm estimates need no joint convergence of a six-point function. For the subtracted pairing products of the four-point function use $|\Delta k|\le16q/r^3$ on the pair with the derivative and $k\le(1+q)/r$ on the other pair. The definition of $J$ contributes a factor $1/2$. Multiplication by $e^{4t}$ for the normalizing factor and the chain rule cancels the scale, giving (L5). All limiting operations here can be taken at fixed $X,t$ and fixed mollifier. Differentiation of the final average is valid by smoothness on the compact integration interval.

## L2. Geometry of the four positions

**Lemma.** At least two indices are exposed. Thus one can choose an exposed $i$ with $w_i=|y_i|^2/s^2\le1/2$.

Suppose three indices are not exposed. In this triple label the closest pair $A,B$ at distance $d$ and let $u=|C-A|$ be the distance to the third from $A$. If $u\le6d$, all their $d_i$ are at most $7d$. Put $b=d/(3\sqrt3)$. If in some unnormalized axial or face-diagonal projection the three scalar values have both consecutive gaps at least $b$, the fourth point cannot hide both ends. One end has gap at least $b/\sqrt2$ in unit projection, sufficient since $1/(3\sqrt6)>7/64$. Otherwise, in every coordinate with range at least $3b$, one value is an outlier and the other two differ by less than $b$. Two such coordinates with different outliers can be combined with signs making the first outlier high and the other low. Each gap to the remaining point is at least $2b-b=b$. If all such coordinates have the same outlier, the other pair differs by less than $3b$ in every coordinate, impossible. There is at least one such coordinate.

If $u>6d$, take a signed coordinate with projection of $C-A$ at least $u/\sqrt3$. If the projected $AB$ gap is less than $d/4$, add a different signed coordinate with $AB$ gap at least $d/\sqrt3$ and sign chosen for nonnegative projection of $C-A$. Thus after normalization the two near points have gap at least $\min(1/4,(1/\sqrt3-1/4)/\sqrt2)d$. The gap to $C$ is at least $(u/\sqrt3-2d)/\sqrt2$. These suffice for the respective $d_i/64$, and again one end is preserved. Finally $\sum w_i=1$. This proves the lemma.


## L3. A barrier and its Laplacian

Set
\[
 a=9/20,\quad p=13/20,\quad
 \Theta=s^{-p}\sum_{|S|=3}\ \prod_{j<k\in S} r_{jk}^{-a},
 \qquad H_*=\Psi+10^{-5}\Theta,\qquad
 W(s)=1+10^{-6}(s-1)^2.
\]
Both terms in $H_*$ have degree $-2$. On the region (L3) maximize $j/(W H_*)$. Denote the maximum by $\lambda$. The tetrahedron test gives $\lambda>1/200$ since there $\Psi=1$ and $\Theta\le4$. The following estimates hold at any maximum.

**Distances at contact.** Relabel so that $r_{12}=m$, $u=r_{13}\le v=r_{14}$. Then $v\ge .4s$ since $\sum_{j<k}r_{jk}^2=4s^2$ and the diameter is at most $2v$. Also $r_{23}\ge u/2$ since it is at least $m$ and at least $u-m$. Hence
\[
 \lambda W H_*=j\le10/(su),\quad
 \Psi\ge 1/(2su),\quad
 \Theta\ge s^{-p}(2mu^2)^{-a}.
\]
For the middle inequality use the three distances at most $\sqrt2 s$ to vertex 4 and the product at most $2u^3$ in the other triple. In particular
\[
 (m/s)^a\ge (\lambda\,10^{-5}/15)(u/s)^{1-2a},
 \qquad m/s>10^{-26},\qquad m d_i \Psi>5\cdot 10^{-40}\quad\text{for every }i .
 \tag{L6}
\]
Indeed $u\ge m$ gives $(m/s)^{3a-1}\ge \lambda 10^{-5}/15$. Also $m d_i\Psi\ge m^2/(2su)$ and the first inequality to power $2/a$ gives a lower bound for $m^2/(su)$ of
$(\lambda 10^{-5}/15)^{40/9}(u/s)^{-5/9}>10^{-39}$, since $u/s\le\sqrt2$.

The maximum cannot be on the faces $s=1/2,2$. Indeed (L4) and homogeneity would give $\lambda H_*\ge\lambda W(s) H_*-4\Psi/T$, impossible since $\lambda(W(s)-1)>4/T$. Thus the maximum is interior. Spatial translations do not constrain the test in a single variable.

**Curvature at contact.** For any $i$ with $w=w_i\le1/2$ we will show
\[
        -\Delta_i(W H_*)\ \ge\ 10^{-4}\Psi/d_i^2 . \tag{L7}
\]
Put $v_j=(x_i-x_j)/r_{ij}^2$ for $j\ne i$. Direct differentiation gives
\[
 A=-\Delta_i\Psi/\Psi
  =\tfrac19\sum_{j<k,\ j,k\ne i}|v_j-v_k|^2
  =\tfrac19\sum_{j<k,\ j,k\ne i}\frac{r_{jk}^2}{r_{ij}^2 r_{ik}^2}.
\]
In the last sum the numerators total $(3-4w)s^2\ge s^2$, while $r_{ij}\le\sqrt2s$. Thus $A\ge1/(36s^2)$, and also $A\ge1/(900d_i^2)$. For the latter, if $d_i\ge s/5$ use the first bound. Otherwise compare the nearest vector $v_j$ to one with $r_{ik}\ge s/\sqrt3$, which exists since $\sum_{j\ne i}r_{ij}^2=(1+4w)s^2$. Their difference has length at least $(1-\sqrt3/5)/d_i$.

Now $\nabla_i s=y_i/s$, $\Delta_i s=(9/4-w)/s$, and $|\nabla_i\log\Psi|\le1/d_i$. The factor $W$ changes the normalized negative Laplacian by at most $2\cdot10^{-5}/s^2+8\cdot10^{-6}/(s d_i)<.01 A$ using both bounds on $A$. Therefore $-\Delta_i(W\Psi)\ge .99 A W\Psi$.

For a term $Z$ of $W\Theta$ put $\ell=p-s W'/W$. Then $|\ell-p|\le4\cdot10^{-6}$ and $|s\ell'|\le 2\cdot10^{-5}$. Let $I$ consist of the two other vertices in this term's triple if $i$ is in the triple, or be empty otherwise. Writing $V=\sum_{j\in I}v_j$ gives
\[
 -s^2\Delta_i Z/Z =
  s^2\left(a\sum_{j\in I}|v_j|^2-a^2|V|^2\right)
  -2a\ell\, y_i\cdot V+\ell(9/4-(2+\ell)w)+s\ell' w .
\]
Use $|V|^2\le2\sum|v_j|^2$ and minimize the resulting quadratic in $V$. The lower bound is
\[
 \ell\,[9/4-(2+\ell/(1-2a))w]+s\ell'w .
\]
It exceeds $.075$ for $w\le1/4$, and is at least $-1.31$ for $w\le1/2$.

If $1/4<w\le1/2$, every triple has diameter at least $s/4$. For the triple omitting $i$ this follows from the numerator sum in $A$. For any triple containing $i$ of diameter $b$ we have $s/2<|y_i|\le(2b+\sqrt2s)/4$. Thus $u\ge s/8$ and $j\le80/s^2$. Since $\Psi\ge (s/m)^{1/3}/(2s^2)$, (L4) at contact gives $(s/m)^{1/3}\le32000$. In each triple the two largest edges are at least $s/4$ and $s/8$. Hence
\[
 \Theta/\Psi\le8\cdot32^a(s/m)^{a-1/3}\le 8\cdot32^a\,32000^{7/20}<1600 .
\]
The negative part in $-\Delta_i(10^{-5}W\Theta)$ can therefore cost at most $1.31\cdot .016\cdot 36\,A W\Psi$. The remaining coefficient is greater than $1/5$. Together with the easier case $w\le1/4$ this proves (L7).

## L4. Contradiction and iteration

Choose $i$ given by L2. At the maximum of the quotient, $j-\lambda W H_*$ has a local maximum and hence $\Delta_i j\le\lambda \Delta_i(W H_*)$. By (L5)–(L7) this requires
\[
  10^{11}\sqrt q\ge\lambda\,10^{-4}m d_i\Psi
      > (1/200)\,10^{-4}\cdot 5\cdot10^{-40}.
\]
This is false for $q=10^{-116}$. The numerical margins and the geometry are tested in [tests/lower.py](tests/lower.py). These estimates are insensitive to translations and require no separation of the points from the origin.

We have proved $F(a_0)/F(b_0)>1+q$ for every profile. With $K=b_0/a_0$, (P3) gives $g(Kr)/g(r)\le K^{-1}/(1+q/2)$ for all sufficiently large real $r$. Otherwise take a profile at scales $\lfloor r/a_0\rfloor$ on a violating sequence. Iterate, using monotonicity to round ratios and absorbing an initial finite range in the prefactor. Since $\log(1+q/2)/\log K>10^{-130}$, (L1) follows.

