# A stronger lower bound on the anomalous dimension

**Proved.** With the normalization of [profiles.md](profiles.md),
\[
        g(R)/g(r)\le C(R/r)^{-1-10^{-11}}\qquad (1\le r\le R). \tag{S1}
\]
This uses no uniqueness of a scaling limit. It strengthens the first version in [slower.md](slower.md). The idea of excluding an exactly Coulomb kernel by testing against the fourth cumulant is due to [Wang, Lemma 4.2 and Theorem A](https://hexagonmath.org/pdf/2612.02303v2), [Hübner, Theorem 1.1](https://hexagonmath.org/pdf/2612.02410v2), and [Huang, Lemma 5.4](https://hexagonmath.org/pdf/2612.02399v2). Here a centered cubic observable in the reflection form controls the Laplacian even when two of the three spins are very close together. A logarithmic correction to a homogeneous barrier prevents escape of the maximum to a triple collision.

## S1. A nearly flat window

Use (P3) and suppose a limiting profile satisfies
\[
       F(a_0)\le(1+q)F(b_0),\qquad T=60\,000\,000,\quad
       q=.000612,\quad a_0=e^{-15000},\quad b_0=e^{T+6}. \tag{S2}
\]
We have $1/(1+q)\le F\le1+q$ throughout the window since $F(1)=1$. Complete monotonicity from P3 gives $\Delta k=F''/r\ge0$ and $\Delta^2 k=F^{(4)}/r\ge0$ away from zero. In addition,
\[
 \int_{a_0}^{b_0}(u-a_0)^3 F^{(4)}(u)\,du\le6q
\]
by Taylor's formula from $b_0$ to $a_0$, since all the terms in the difference are nonnegative. In particular at radii $d\ge e^{-12010}$ with $e^T d\le b_0$, even if the argument $e^t d$ is shifted by up to $2e^{-14000}$ in either direction, we have
\[
 \frac1T\int_0^T e^{5t}\Delta^2 k(e^t d+\mathrm{shift})\,dt
               \le\frac{6.01q}{T d^5}. \tag{S3}
\]
Use monotonicity to replace $d$ by $.9999d$, substitute $u=e^t(.9999d)$, then use $u-a_0\ge .9999u$.

As in L1 of [slower.md](slower.md), take a weak local limit of $J/g(R)^2$ along a further subsequence, with points measured in lattice units of length $R$. This is possible by (F1) and (P3) on an exhaustion off the coincidence sets. Convolve separately in each argument with a fixed smooth nonnegative radial probability density supported on the ball of radius $e^{-14000}$, calling the result $J_0$. The smooth function is translation invariant on configurations with disjoint supports, by testing lattice translation invariance on the approximating bumps. Write
\[
 \begin{split}
 j(X)&=\frac1T\int_0^T e^{2t}J_0(e^tX)\,dt,\qquad X=(x_1,x_2,x_3,x_4),\\
 r_{ij}&=|x_i-x_j|,\qquad D=\max r_{ij},\quad m=\min_{i<j}r_{ij},
 \quad d_i=\min_{j\ne i} r_{ij},\\
 y_i&=x_i-\bar x,\qquad s^2=\sum_i |y_i|^2=\tfrac14\sum_{i<j}r_{ij}^2,\qquad
 M=\max_{ij|kl} r_{ij}r_{kl},\qquad \Psi=\prod_{i<j}r_{ij}^{-1/3}.
 \end{split}
\]
Here $\bar x$ is the centroid. Use the compact set modulo translations
\[
      \tfrac12\le s\le2,\qquad m\ge e^{-12000}s.
\]
On this set, since $D\le\sqrt2 s$ and $M\Psi\ge1$, we have
\[
      0\le j(X)\le1.002/M,\qquad
      j(X/s)/s^2\ge j(X)-1.002/(TM). \tag{S4}
\]
Indeed (F1) bounds the integrand by any pairing product in the scaled units. The perturbation of distances is less than $.0001$ in relative terms, even on $[-1,T+1]$. The scale change translates the integration interval by $-\log s$.

## S2. A test at the regular tetrahedron

Let $X_*$ be the regular tetrahedron of side one with centroid zero. Then
\[
    j(X_*)\ \ge\ \frac{.999^2}{8\cdot1.002^2\cdot1.504}. \tag{S5}
\]
Here are the details including the normalization of the three-dimensional test measure. Let $a=\sqrt{3/8}$ be the circumradius, $b(u)=|u|^2+a^2$ and
\[
 d\mu(u)=\frac{4a^3}{\pi^2 b(u)^3}\,du.
\]
Under $P(u)=(2au/b(u),(|u|^2-a^2)/b(u))$ this is uniform probability on the unit sphere in $\mathbb R^4$. Indeed the metric factor is $2a/b(u)$ and the area is $2\pi^2$. One has
\[
 |P(u)-P(v)|^2=\frac{4a^2|u-v|^2}{b(u)b(v)},\qquad
 \iint \frac{b(u)b(v)}{|u-v|^2}\,d\mu(u)d\mu(v)=4a^2=\tfrac32.
\]
For the second identity the angle has density $(2/\pi)\sin^2\theta$ on $[0,\pi]$, so the mean inverse squared chord is one. Restrict to $|u|\le20$ and remove the four balls of radius $.001$ at the vertices, **without** renormalizing. The remaining mass is at least $.999$, using the radial tail bound $16a^3/(3\pi\cdot20^3)$ and a density bound of 2 for the holes.

Fix $t$. In (F9) use units $L=e^tR$ for length, $g(R)e^{-t}$ for a pair, and its square for $J$. The inequality is homogeneous in these units. Let $\mu_L$ be the Riemann weights of the restricted density on the mesh of size $1/L$. The four rescaled rows $a_i(u)$ from the vertices, including arbitrary shifts in the mollifier supports, satisfy
\[
    \sum_i a_i(u)^{-2}\le 4\cdot1.002\, b(u)
\]
on the support for large $R$. This follows from (P3), (S2) and $\sum_i|u-x_i|^2=4b(u)$ for the original vertices. Use $w(u)=\mu_L(u)/\prod_i a_i(u)$. The unsquared left side in (F9) is the mass. After cancellation the two row brackets for any pairing are of the form
$a_i(u)^{-1}a_j(v)^{-1}+a_j(u)^{-1}a_i(v)^{-1}$
and the same for $k,l$. By Cauchy–Schwarz on each, followed by the arithmetic-geometric mean at each site, their product is at most $4\cdot1.002^2 b(u)b(v)$.

The integral of the squared rescaled pair against $b\mu_L\otimes b\mu_L$ has limsup at most $1.504$. Above distance $\epsilon=10^{-60}$ use (P3) and the chord integral to get at most $1.5(1+q)^2$. The density of $b\mu$ is bounded by 1 and its restricted mass by 401. For the smaller distances, including the diagonal, (U1) of [faster.md](faster.md) bounds the contribution in the limit by
\[
  401\cdot4\pi\cdot 10^{18}\epsilon F(e^t\epsilon)^2.
\]
This follows by summing the lattice bubble at radius $\lfloor\epsilon L\rfloor$ for each first point and dividing by $L^3(g(R)e^{-t})^2$. Even $10^{48}$ in place of $10^{18}$ suffices here. Summing the two pairings proves (S5), first as a uniform lower limit over the shifts, then for the convolution and the integral in $t$.

## S3. Centering in the reflection form

Take a unit vector $n$ along a signed coordinate or signed face diagonal. Suppose $i$ has projected gap at least $G>0$ over the other points. Put the mirror at distance $2G/3$ behind $x_i$. Of the other marks designate one by $l$, the other two by $j,k$, using these letters also as indices. Let $U>0$ be such that

* $x_l$ is at distance at least $U$ from each of $x_j,x_k$,
* both $x_j,x_k$ are at distance at least $U/2$ from the mirror.

In our applications $G,U\ge e^{-12005}$ and $G\le D$. We claim
\[
          -\Delta_i j(X)\le
                   \frac{2.35\sqrt{q/T}}{G^3 U}. \tag{S6}
\]
The function $j(X)$ and an index $j$ are distinguished by their arguments.

Use a lattice site mirror parallel to the stated plane at the scale $e^t$, with position error $O(1/R)$ in (P3) coordinates. Reflection is denoted by primes. In this paragraph use ordinary unscaled spins and write $C_{ab}=\langle \sigma_a\sigma_b\rangle$ to avoid confusing a pair with the gap. In the positive reflection form take the cubic observable
\[
           V=\sigma_l(\sigma_j\sigma_k-C_{jk}).
\]
Its squared norm is exactly
\[
 C_{ll'}\operatorname{Cov}(\sigma_j\sigma_k,\sigma_{j'}\sigma_{k'})
       +\partial_{K_{ll'}}\operatorname{Cov}(\sigma_j\sigma_k,\sigma_{j'}\sigma_{k'}).
\]
This follows by differentiating both the moment and the product of means, allowing an extra ferromagnetic bond starting at zero. The covariance is the sum of two crossed pair products minus $2J$. The derivative of $J$ is nonnegative by (F3) and its consequence in [finite.md](finite.md). The derivative of each pair $C_{ab}$ is bounded by $C_{al}C_{bl'}+C_{al'}C_{bl}$ by (F1). All these identities and inequalities can be taken first in finite symmetric graphs and passed through the moment formulas to the limit.

Now normalize each spin by $1/\sqrt{g(R)}$. The squared norm of the normalized cubic has upper limit at most
\[
              \frac{15\cdot1.001^3}{G U^2}e^{-3t}.
\]
Indeed the two terms from the covariance times $C_{ll'}$ and eight terms from the derivative are products of three pairs. In each there is one cross-plane factor at separation at least $2G/3$, and the other two lengths are at least $U$, before the common scaling by $e^t$. For the derivative use the undifferentiated cross-plane factor for the $2G/3$ bound. Reflection across a plane can only increase a distance between points on the same side. The factor $1.001$ per pair allows for the mollifiers and (S2). This bound also applies to the average of the centered cubics using independent mollifiers on the three marks, by the triangle inequality in the reflection seminorm.

On the other side take the normalized linear spin test with coefficient the Laplacian of the mollifier. The squared norm converges to the integral of $\Delta^2 k$ between the reflected supports by (P3) and integration by parts. Their central separation is $4e^tG/3$. By (S3) the average of this limiting norm squared with factor $e^{5t}$ is bounded by $6.01 q/(T(4G/3)^5)$. These applications of reflection positivity can be read by reflecting the test on one side to pair it with the other in the common half-space. Lattice coefficients for all tests are Riemann weights, or integrals over the individual mesh cells.

In $-2\Delta_i J_0$ the differentiated four-spin moment minus the differentiated $il,jk$ product is precisely the expression estimated by the centered reflection argument. The remaining two subtracted pairing products have nonnegative Laplacians by $\Delta k\ge0$ after taking the limit. For the signed test the weak limit suffices because derivatives are placed on smooth functions. For each fixed $X,t$ all used separations and the reflected distances are inside the window after scaling, including the shifts. No convergence of an unsmeared six-point function is needed. The chain rule for $j$ gives $e^{4t}$, split as $e^{5t/2}e^{3t/2}$. Cauchy–Schwarz in the reflection form and then in $t$ proves (S6) since
\[
      \tfrac12\sqrt{6.01(3/4)^5\cdot15\cdot1.001^3}<2.35 .
\]

## S4. A barrier and the contact

For each $i$ let $u_i$ be the diameter of the three points other than $i$, and set
\[
 \begin{split}
 P_i&=\left(\prod_{j\ne i}r_{ij}\right)^{1/3},\qquad
 w_i=\log(P_i/(3u_i)),\\
 \phi(w)&=\begin{cases}0&w\le0,\\
 w- (1-e^{-w})-\tfrac12(1-e^{-w})^2&w>0,\end{cases}\\
 R_*&=1+.0015\sum_i\phi(w_i),\qquad
 W=1+10^{-6}(s-1)^2,\qquad B=W R_*\Psi .
 \end{split}
\]
Here $\phi$ is $C^2$. At most one $w_i$ is nonnegative, since that would imply $u_i\le D/3$ and $d_i\ge D-u_i$. In this case $u_i$ is constant in the variable $x_i$ in which we will differentiate. If all $w_i<0$, $R_*$ is locally constant.

Let $\lambda$ be the maximum of $j/B$ on the compact set in S1. Then $\lambda>.081$ by (S5), since $\Psi=R_*=1$ at the tetrahedron. At a maximizing configuration
\[
           R_*\le13,\qquad M\Psi\le13.
\]
This follows from (S4). The faces $s=1/2,2$ are excluded by comparison with $X/s$ in (S4), using homogeneity of $R_*\Psi$ and $\lambda 10^{-6}/4>1.002/T$.

To exclude the other boundary, take $r_{12}=m$, $r_{13}=u\le v=r_{14}$. Then $v\ge D/2$, $M\ge uv/2$ since $r_{23}\ge\max(m,u-m)$, and $\Psi\ge(8mu^2v^3)^{-1/3}$ by triangle inequalities. Hence $u/m\le52^3<150000$. If $m=e^{-12000}s$, then $u_4\le2u$, $P_4\ge v-u$, $D\ge\sqrt{2/3}s$ give $w_4>11000$ and $R_*>13$, impossible. The maximum is therefore interior. Translation invariance permits varying any single point. In the chosen variable we will have
\[
                -\Delta_i j\ge \lambda(-\Delta_i B). \tag{S7}
\]

### Identities for the curvature

Use $v_j=(x_i-x_j)/r_{ij}^2$ for $j\ne i$ and put $V=(\sum_{j\ne i}v_j)/3=\nabla_i\log P_i$. Then
\[
 A=-\Delta_i\Psi/\Psi
   =\tfrac19\sum_{j<k,\ j,k\ne i}|v_j-v_k|^2
   =\tfrac19\sum_{j<k,\ j,k\ne i}\frac{r_{jk}^2}{r_{ij}^2 r_{ik}^2}.
\]
In particular $A\ge u_i^2/(6D^4)$ since the sum of squared lengths in the triple is at least $3u_i^2/2$. Use $i$ for which the correction is active if there is one, including $w_i=0$. With primes denoting derivatives in $w_i$, and both derivatives zero in the inactive case,
\[
 \begin{split}
 \frac{-\Delta_i(R_*\Psi)}{\Psi}
       &=(R_*-R_*')A+(R_*'-R_*'')|V|^2,\\
 \left|\nabla_i(R_*\Psi)\right|&=(R_*-R_*')\Psi |V|.
 \end{split} \tag{S8}
\]
This follows from $\Delta_i\log P_i=A+|V|^2$. The possible cost from differentiating $W$, after division by $\Psi$, is bounded **above** by
\[
           10^{-6}R_*D^{-2}(34+11.4D/d_i). \tag{S9}
\]
Indeed $\nabla_i s=y_i/s$, $\Delta_i s=(9/4-|y_i|^2/s^2)/s$, so $|\nabla_i W|\le 2\cdot10^{-6}$ and $\Delta_i W\le4.25\cdot10^{-6}$. Use $D\le2\sqrt2$ and $|V|\le1/d_i$.

## S5. Selecting the derivative

We show there exist $i,n,G,U$ as in S3 at the contact with
\[
                 G^3 U(-\Delta_i B)>.000095 . \tag{S10}
\]
The gaps, $G,U$ and the Laplacian refer to the original scale. In the comparisons below we write lengths in units of $D$, thus putting $D=1$ and multiplying Laplacians of the degree $-2$ barriers by $D^4$. For $W$ this means using (S9) with its $D^{-2}$ factor, **without** rescaling the argument of $W$.

Let $h$ be the largest top gap in the 18 unit projections along signed axes and signed face diagonals. A vector has projection at least $\sqrt{2/3}$ times its length along one of these normals. To see this, bound all projections by one, order the absolute coordinates $x\ge y\ge z$, and use $x\le1$, $x+y\le\sqrt2$. For $x\le1/\sqrt2$ the squared length is at most $3/2$. Otherwise maximize $x^2+2(\sqrt2-x)^2$ at an endpoint. For any point $i$ one has
\[
             h\ge .816-u_i. \tag{S11}
\]
If the diameter does not use $i$, this is automatic. Otherwise project that diameter favouring $i$. When $h\ge1/6$ take $i$ giving the maximum gap, $G=h$, write $r=u_i$ and use
\[
                   U=\min(2h/3,r/2).
\]
One can take $l$ to be an endpoint of a diameter of the remaining triple which is at least $r/2$ from the third vertex. All three are at least $h/3$ from the mirror. If some $w_i\ge0$, its index is the maximizing one since (S11) gives a gap greater than $u_i$ at that point and any other point has a partner at distance at most $u_i$.

### S5a. No active logarithm and $h\ge 1/6$

Here $r>1/4$ since $P_i\ge 1-r$ if $r<1$. Thus (S9) costs less than $.011 A$, giving $-\Delta_i B\ge.989\Psi A$. We have
\[
                       \Psi A\ge 2.38r/9 .
\]
In fact if the triple has sides $r,rx,ry$, use $r_{ij}\le1$ and $(1+x^2+y^2)/(xy)^{1/3}\ge(3/2)4^{1/3}$ by minimizing in $xy$ after $x^2+y^2\ge2xy$.

If $h\le.18$ then $d_i\le .86$. For the proof let $d=d_i>.86$. The three unit directions from the other points towards $i$ have pairwise dot products at least $1-1/(2d^2)$ by the cosine rule. The nearest point to zero in their convex hull has length at least $\sqrt{1-1/(3d^2)}$ by expanding the square of a convex combination. Its unit direction has dot product at least this large with each of the three directions by the projection inequality. Choose a lattice normal making dot product at least $\sqrt{2/3}$ with this unit direction. Decomposing parallel and orthogonal parts, the three differences project to at least
$\sqrt{2/3}\sqrt{d^2-1/3}-1/3>.18$, a contradiction. The small $d_i$ improves the bound on $\Psi A$ by the factor
\[
          .86^{-1/3}(1+(.86^{-2}-1)/3)>1.17.
\]
Indeed in $A$ the two terms with $d_i$ in their denominator contain at least a third of the numerator sum, by the triangle inequality.

Now $h\le.18$ implies $r\ge.636$, so the lower bound in (S10) follows from
\[
       .989\cdot2.38\cdot .636\cdot 1.17\cdot(1/6)^3/(9\cdot9)>.000095 .
\]
For $h\ge.18,\ r\ge.636$ use $h^3U\ge.18^3\cdot.12$ and omit the $1.17$. For $1/4\le r\le.636$ use (S11) in $rh^3\min(2h/3,r/2)$. The minimum of the resulting bound is attained at an endpoint since its logarithm is concave. Both endpoints work.

### S5b. Active logarithm

Here $r\le 1/3$, $d_i\ge 1-r$, $h\ge .816-r$, $U=r/2$, $\Psi\ge1/r$ and $1-r\le |V|\le1/(1-r)$. For the last lower bound project the vectors $v_j$ along a diameter ending at $i$. With $z=e^{-w_i}=3r/P_i$ we have
\[
 R_*-R_*'\ge.998,\qquad R_*'-R_*''=.0015(1-z)(1-3z).
\]
When $R_*\le1.01$ the cost (S9) is below $.00006$. On any of the five intervals $[a,b]$ with successive endpoints
\[
                   0,\quad .04,\quad .06,\quad .1,\quad .14,\quad 1/3
\]
put $z_b=3b/(1-b)$. A lower bound for $G^3 U(-\Delta_i B)$ is
\[
 \frac{(.816-b)^3}{2}\left(\frac{.998a^2}{6}-.00006+
 \begin{cases}
 .0015(1-z_b)(1-3z_b)(1-b)^2 & b\le .1,\\
 -.0005/(1-b)^2 & b>.1 .
 \end{cases}\right)
\]
Indeed $z\le z_b$, and $(1-z)(1-3z)\ge-1/3$ on $[0,1]$. Each bound exceeds $.000095$, the smallest being $7725501633/78125000000000$. If $R_*>1.01$, then $w_i>6$, $z<1/360$, $r<.001$. Now (S9) is below $.0006$ by $R_*\le13$. It suffices to use
\[
       \tfrac12(.815)^3
       \left(.0015(1-1/360)(1-3/360)(.999)^2-.0006\right)>.000095 .
\]

### S5c. The case of two pairs

Suppose $h<1/6$. The logarithmic term is inactive by (S11). We give the details of the geometry since a gap in a general oblique projection would not suffice for the lattice reflection.

Choose the coordinate $x$ with largest range $L\ge1/\sqrt3$. Split the four points into the first two and the last two along $x$. Their within-pair projected distances are at most $h$ and the gap between the pairs is at least $L-2h$. Write the centred positions as
\[
 \tfrac12(A+B+C),\quad \tfrac12(A-B-C),\quad
 \tfrac12(-A+B-C),\quad\tfrac12(-A-B+C),
\]
where $A$ is the difference of pair midpoints. Thus $|A_x|\ge L-h>(1+\sqrt2)h$, and $|B_x|+|C_x|\le h$. In any one projection, the larger of the two end gaps equals the sum of the two smallest among the three absolute projections of $A,B,C$. This follows by ordering the absolute projections. The possible sign triples above have even parity, and a change of parity just reflects the four scalar positions. In each unnormalized projection $x\pm y$, at least one of $|A_x\pm A_y|$ is large, but we need both. Since $|B_x|+|C_x|\le h$, one first uses the axis $y$ as follows.

* If $|A_y|\le h$, both $|A_x\pm A_y|>\sqrt2 h$, so both $|B_x\pm B_y|+|C_x\pm C_y|\le\sqrt2 h$. This implies $|B_y|+|C_y|\le\sqrt2 h$ by averaging.
* If $|A_y|>h$, the $y$-axis condition itself gives $|B_y|+|C_y|\le h$.

The same holds for the third axis. Thus if $t$ is the larger of the two Euclidean within-pair distances, we obtain
\[
             t\le\sqrt5 h<.373 .
\]
Also $t^{1/3}\ge.22$. Indeed for $t\le.1$ the cross distances are at least $1-2t$, so $M\ge.8^2$, and $\Psi\ge t^{-2/3}$, whence $t^{2/3}\ge.081\cdot.8^2/1.002$. The assertion for larger $t$ is immediate.

Orient $x$ so the pair with distance $t$ comes last. Use the $x$ projection if its gap within this pair is at least $.28t$. Otherwise some transverse coordinate has gap at least $t\sqrt{(1-.28^2)/2}$. Add this coordinate with the sign that helps the midpoint separation and normalize. The within-pair gap is then at least $.28t$. Let $i$ be the leader of this pair and $l$ its partner. Take $G=.28t$, $U=.17$. The midpoint separation in the projection is at least $(L-h)/\sqrt2$. For the proposed mirror the signed distance behind it of either member of the other pair, multiplied by two, is at least
\[
         \sqrt2(L-h)-t-G/3>.17 .
\]
Indeed $i$ is at least $G/2$ beyond its own midpoint. This bound exceeds $2G/3$, so there is gap at least $G$ from $i$ to both. The distance from $l$ to each of them is at least $L-2h>.17$. This verifies S3 and its lower size requirements, restoring the factor $D$ for those requirements.

The midpoint vector has length at least $1-t$ by a diameter crossing between the pairs. Therefore the two squared distances from $l$ to the other pair sum to at least $2(1-1.5t)^2$. In $A$ they have denominators at most $t^2$ apart from the factor 9. With $d_i\ge .28t$, (S9) costs less than $.011 A$. Hence
\[
 G^3U(-\Delta_i B)\ \ge\
 \frac{.989\cdot2\cdot .28^3\cdot .17}{9}\,t^{1/3}(1-1.5t)^2 >.000095 .
\]
The last shape factor exceeds $.13$ on $[.22^3,.373]$ by log concavity and the endpoints. This completes (S10).

## S6. Contradiction

Equations (S6), (S7) and (S10) require
\[
                 2.35^2 q/T\ge (.081\cdot .000095)^2 ,
\]
which is false. Thus (S2) is impossible. Put $K=b_0/a_0$. For all sufficiently large real $r$, (P3) gives
\[
        g(Kr)/g(r)\le K^{-1}/(1+.99 q).
\]
Otherwise take a profile on a violating sequence at scales $\lfloor r/a_0\rfloor$, contradicting the strict inequality now known for $F(a_0)/F(b_0)$. Iterate and use monotonicity for rounding as in L4. Since $\log(1+.99 q)/(T+15006)>10^{-11}$, this proves (S1).

**Computer-assisted (certified arithmetic for the displayed constants and small cases).** [sharper.py](tests/sharper.py) and [output](tests/sharper.txt) check the scalar margins by fractions and elementary bounds. [centered.py](tests/centered.py) and [output](tests/centered.txt) check the centered derivative identity, its upper bound and signed reflection tests on finite graphs with rational weights. The inequalities in the proof do not depend on any computer search.

**Numerical.** [contact.py](tests/contact.py) and [output](tests/contact.txt) test the selected projections, analytic and finite-difference Laplacians, chord integral and averaged kernel derivative. The floating-point checks are separate from the proofs.
