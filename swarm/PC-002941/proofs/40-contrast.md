# 40. A general fixed-contrast consequence

**Proved.** Under the non-uniform-discreteness hypothesis of Section 38 for a **binary** medium, for all $\lambda\in(-1,\infty)\setminus\{0\}$ outside an at most countable set, the following holds for Lebesgue-a.e. $0<|p|<K/2$:
$$
 \boxed{\displaystyle
 \operatorname{supp}\operatorname{tr}\mathcal L_{p,\lambda}
 \ \cap\
 \left[\min\!\left(|p|^2,\frac{|p|^2}{1+\lambda}\right),
       \max\!\left(|p|^2,\frac{|p|^2}{1+\lambda}\right)\right]
                           \ \ne\ \varnothing .}              \tag{40.1}
$$
Equivalently, **every open window containing the closed segment between the two pure-phase energies** sees strictly positive loss in the inverse coherent response. The same statement holds with the quantifiers exchanged, allowing a countable exceptional set of contrasts depending on the fixed generic $p$. Formula (40.8) supplies increasing-quality lower tests at the actual contrast. The proof does not locate a point of the support within this segment. The support may meet the segment at an endpoint. In particular (40.1) alone is not a claim of a finite linewidth of an undriven propagating mode. The fixed-contrast transmission and line-shape theorems earlier in these notes give more information for their particular laws.

We derive the result from analytic continuation in **two** variables. Keeping track of the exact interval in (40.1) requires an additional contour argument beyond the local continuation of 4O.

## 40.1 Changing energy and contrast together

Use $P,Q,H,J,B$ of Section 38, so $0\le J\le1$ on $Q$. Work at fixed nonzero $p$. Let
$$
     v=\log(1+\lambda),\qquad
       z=e^{x-v/2},\qquad
     F(x,v)=\operatorname{tr}\big[
         z B^*(H-e^{x-v/2}(1-J)-e^{x+v/2}J)^{-1}B\big].
                                                               \tag{40.2}
$$
Complex variables are used also for $x,v$. For $y=\operatorname{Im}x>0$ small and $|\operatorname{Im}v|<2y$ the inverse exists, since the two exponentials have positive imaginary parts. On each smaller wedge $|\operatorname{Im}v|\le (2-\epsilon)y$, with $\operatorname{Re}v$ bounded,
$$
                         |F(x,v)|\le C_\epsilon /y .           \tag{40.3}
$$
Indeed the negative imaginary part of the operator being inverted is bounded below by $c_\epsilon |z| y$, by adding the bounds on $1-J$ and $J$. This also bounds the adjoint from below in norm, giving surjectivity by closed range and zero orthogonal complement. Analyticity follows by the local geometric series. Write $F_+$ for this function, $F_-(x,v)=\overline{F_+(\bar x,\bar v)}$ for its reflection on the opposite wedge.

For real $v$ the boundary imaginary part of $F$ in $x$ is a positive measure. With $D_v=C_\lambda B$ from (38.4) and $\nu_v(dt)=\operatorname{tr} D_v^*\Pi_{H_\lambda}(dt)D_v$, its pairing with a test $\varphi$ is
$$
          \pi\int_{t>0} \varphi(\log t+v/2)\,\nu_v(dt).
                                                               \tag{40.4}
$$
Indeed $F$ integrates $z/(t-z)$ against $\nu_v$. At $t>0$ and $x=u+i y$ its imaginary part is
$\sin y/(2(\cosh(u-v/2-\log t)-\cos y))$.
This is an approximate identity of mass tending to $\pi$ by rescaling its central region by $y$ and bounding its tails by $C y/(u-v/2-\log t)^2$. At $t=0$ the fraction $z/(t-z)$ is real. Dominated convergence for the tested expression proves (40.4). Thus for $v\ne0$ a zero-loss window in (38.1) is exactly a vanishing interval of this boundary measure after the indicated change of variables, by (38.4).

## 40.2 Accumulation implies an open region of continuation

Suppose the boundary measure is zero on a common open interval $U$ in the real $x$ variable for a sequence of distinct real $v$ tending to $v_0$. Then $F_+$ and $F_-$ glue analytically across a complex neighborhood of each compact segment of $U\times\{v_0\}$. Here is the justification, also covering the flat case of Section 38.3.

As in O3 every tested pairing in $x$ is smooth in $v$. In that proof use the shifted harmonic identity before taking the boundary limit, since our bound is now $C/y$. The interior coefficients obey
$$
              |[h^n]F(x,v_0+h)|\le C C_0^n y^{-n-1}          \tag{40.5}
$$
by (40.3) and a Cauchy circle of radius $y$ in $v$. This estimate at all nearby real centers allows as many derivatives in the harmonic test as needed by increasing its order. Each derivative is the corresponding boundary distribution by the primitive argument in O3. All tested derivatives vanish at $v_0$ by the assumed accumulation. Reflect the Taylor coefficients with **real** boundary values using O3, now without the minus sign. Estimate (4O.7) with the power $n+1$ gives convergent Taylor series in a bidisk. This proves the gluing. The same holds if all the tested derivatives were known to vanish directly.

In particular, if every test of Section 38.3 vanishes through all orders on an energy interval at zero contrast, (38.3)–(38.5) give flatness of the boundary tests in (40.4) at $v_0=0$. For precision divide (38.4) by $\pi\lambda^2 E^2$ on a compact subinterval and use the tests $\varphi(\log E+v/2)$. The errors of each fixed finite expansion in Section 38.3 are uniform for this family of tests by the finite derivative bounds in (10.6). This proves the asserted flatness. The continuation gives zero inverse loss throughout compact interior subintervals for small contrasts. This conclusion works also for a general bounded real $I$ on an admissible contrast neighborhood, using the local wedge $|\operatorname{Im}\lambda|<c y$ for $z=e^x$ and the positive lower bound on the weight in place of the wider wedge above.

## 40.3 Propagation along a real arc

Here is the geometric implication of the two wedges. Let $x_0$ be real. Suppose the two functions have a common analytic continuation across a neighborhood of
$$
      [x_0-R,x_0+R]\times\{v_0\},\qquad R>|v_0|/2 .
$$
Then they also have a common analytic continuation across a neighborhood of $(x_0,0)$.

To prove it use the real analytic function on this segment
$$
   f(x)=\frac{\sqrt{R^2+b^2}-\sqrt{(x-x_0)^2+b^2}}
                 {\sqrt{R^2+b^2}-b},
$$
where $b>0$ here is a small smoothing parameter. We have $f(x_0)=1$, $f(x_0\pm R)=0$, and $|v_0|\sup|f'|<2$ by choosing $b$ sufficiently small. The function is analytic on a thin complex rectangle around the segment. Consider the curves
$$
                          v=v_0+\tau f(x)                     \tag{40.6}
$$
with real $\tau$ between zero and $-v_0$. On the rectangle with small enough height, at every nonreal $x$ and for each such real $\tau$,
$|\operatorname{Im}(\tau f(x))|\le(2-\epsilon)|\operatorname{Im} x|$
for some $\epsilon>0$. Integrate $f'$ on the vertical segment from the real axis and use the strict bound with compactness.

Use the positively oriented boundary $\Gamma$ of a thin rectangle on that real segment, the two vertical sides through its endpoints. The compositions $F_\pm(x,v_0+\tau f(x))$ above and below therefore define a holomorphic integrand near the contour for $\tau$ in a complex neighborhood of the full real parameter path. Indeed near the two real crossings of the contour we use the assumed continuation at $v_0$, since $f$ vanishes at the endpoints. Elsewhere the strict wedge inclusion suffices by compactness. The prescriptions agree by analytic continuation. For $w$ inside $\Gamma$ form
$$
       \frac1{2\pi i}\int_\Gamma
                  \frac{F_\pm(x,v_0+\tau f(x))}{x-w}\,dx .    \tag{40.7}
$$
This is analytic in $w,\tau$ there. Near $\tau=0$ it equals the actual continued composition by the Cauchy formula, choosing the rectangle thin enough inside the initial continuation. For each **fixed nonreal** $w$ in the rectangle the composition on its own side is analytic in $\tau$ near the entire path by strict wedge inclusion. Hence it still equals (40.7) at every real $\tau$ on the path, by the one-variable identity. At $\tau=-v_0$ and $w=x_0$, the transformation $(w,\tau)\mapsto(w,v_0+\tau f(w))$ is locally invertible since $f(x_0)=1$. Thus (40.7) supplies an analytic continuation at $(x_0,0)$. To check agreement as a germ, for $w$ in a small upper disk strictly above $x_0$ equality holds also for complex $\tau$ near the endpoint by the identity just proved. The holomorphic functions then agree in the connected upper wedge of a small bidisk about $(x_0,0)$ by uniqueness, and likewise below. This proves the geometric implication. No assumption about analyticity up to the edges of the complex wedges is used.

## 40.4 The exceptional set and a lower test

Fix $p$ for which (38.2) holds and put $x_0=\log |p|^2$. In the real $x$ coordinate of (40.2) the pure-phase segment of (40.1) is exactly $[x_0-|v|/2,x_0+|v|/2]$. If (40.1) fails, compactness gives vanishing of the measure (40.4) on $(x_0-L,x_0+L)$ for some rational $L>|v|/2$. For each fixed $L$ and integer $n\ge1$, the set of such $v\ne0$ with $|v|\le2L-1/n$ is finite. Otherwise there is an accumulation point $v_0$ in that compact range. Section 40.2 gives a common continuation at $v_0$ over a segment of radius $R$ strictly between $|v_0|/2$ and $L$. Section 40.3 brings the continuation to $(x_0,0)$. Therefore for all sufficiently small nonzero contrasts, the inverse loss would vanish in a **common** open energy interval about $|p|^2$ by (40.4) and continuity of the change of variables. This contradicts (38.2). This proves the countability assertion at fixed $p$.

The stronger order of quantifiers in (40.1) follows by a measure argument. For each $L,n$ and a given $v$ in the compact range, take the set of good momenta of (38.2) for which the vanishing condition on the interval of radius $L$ holds. These sets are measurable by the resolvent tests and countable smooth cutoffs, and lie in a ball of finite volume. Every momentum belongs to only finitely many sets by what was just proved. Thus only countably many can have positive volume: from infinitely many distinct sets of volume at least $1/l$ one could choose a sequence with limsup of volume at least $1/l$ in the sense that the set of points in infinitely many has at least that volume, by continuity from above of the decreasing tail unions. Take the countable union over $l,L,n$. This proves (40.1).

For an explicit lower test on any bounded open interval $U$ containing the closed segment, with $\inf U=E_->0$, let $0\le f\le1$ be Lipschitz on $[0,1]$, zero outside $\{(1+t)^{-1}:t\in U\}$ and positive on the image of the segment. Use $T=(1+H_\lambda)^{-1}$, $D_v=C_\lambda B$, and form
$$
 \begin{split}
   P_m(x)&=\sum_{j=0}^m f(j/m){m\choose j} x^j(1-x)^{m-j}
                                -\operatorname{Lip}(f)/(2\sqrt m),\\
  \operatorname{tr}\mathcal L_{p,\lambda}(U)
           &\ge \pi\lambda^2 E_-^2\,
                         \operatorname{tr} D_v^* P_m(T)D_v .   \tag{40.8}
 \end{split}
$$
The sum before subtraction is an expectation of $f$ at the fraction of successes in $m$ independent trials of probability $x$. That fraction has mean $x$ and variance $\le1/(4m)$, so $P_m\le f$ and $P_m\to f$ uniformly. This proves the bound by (38.4); outside $U$ the polynomial can only make the bound smaller. If (40.1) holds, the right side is strictly positive for all sufficiently large $m$. Each test uses only the bounded inverse at **negative** energy and a polynomial. This gives a convergent lower-bound procedure, with no uniform degree or numerical lower bound claimed for arbitrary laws.

**Numerical.** [check_arc.py](../scripts/check_arc.py) tests the complex wedge with noncommuting matrices, the deformation and Cauchy integral on known moving singularities, and the one-sided polynomial bound. See [its output](../data/check_arc.txt). Countability of the exception uses the analytic argument, independently of those checks.
