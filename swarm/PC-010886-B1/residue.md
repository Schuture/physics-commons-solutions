# Strictness of the plane atom bound

**Proved with the inputs of the scaling and pole arguments.** The limiting fraction $h_*$ in [the axial equivalent](axial.md) satisfies
\[
                    \tfrac12<h_*<1 .                                  \tag{W5}
\]
In fact $h_*\le1-4I$ with $I$ from (M8) of [massive.md](massive.md) for the limiting plane law. This upper bound follows immediately from $1/m\le1/4$ for $m\ge4$. The point here is strictness on the **lower** side. There is no effective constant for this improvement in this proof.

Write $G=G_\beta$, $\xi=\xi(\beta)$ and $A=g_R$, where $R$ is the first dyadic crossing on the disordered side with threshold sufficiently small for [R2](response.md), as in I1. In particular $R\asymp\xi$, $H(0)\asymp A\xi^2$. Use Euclidean distances in the geometry of the rays below and the usual max norm in cubes. Take the limit $\beta\uparrow\beta_c$ at each fixed scaled distance **before** taking large scaled distances.

## W5. The quantity to be bounded below

Let $P$ be the plane of axial coordinate zero. Put
\[
  L(n)=\sum_{u\in\mathbb Z^2}
       (G-G_{-P})((n,0),(n,u)).
\]
By the proof of (W1) in [layers.md](layers.md), keeping the two diagonal losses instead of dropping them, for $n\ge1$ we have
\[
            L(n)+H(2n)\le 2 H(n)^2/H(0).                             \tag{W6}
\]
Indeed take equal coefficients on the two planes at $\pm n$. Divide by twice the area of the test square and pass to the limit by summability and transverse translation invariance on the graph with the entire central plane deleted. This yields precisely (W6).

For $n=\lfloor s\xi\rfloor$, [V11](axial.md) gives the limit $D(s)$ of $H(n)/H(0)$, where for some $b>0$
\[
         D(s)=h_* e^{-s}+O(e^{-(1+b)s})
\]
by the gap of (V16). If $h_*=1/2$, (W6) gives
\[
           \limsup_{\beta\uparrow\beta_c}L(n)/H(0)
                         \le C e^{-(2+b)s}.                            \tag{W7}
\]
We will prove for every $\epsilon>0$ and all sufficiently large $s$ that
\[
           \liminf_{\beta\uparrow\beta_c}L(n)/H(0)
                       \ge c_\epsilon e^{-(2+\epsilon)s}.             \tag{W8}
\]
This contradicts (W7) with $\epsilon<b$. The use of the spectral gap here is important. A polynomial loss in the lower bound is harmless.

## W6. Start the loss at the back and extend one end

Use coordinates in units of $\xi$, with lattice sites rounded to the nearest available site. Write $e=(1,0,0)$ and $u=(0,1,0)$. Use $|z|$ for scaled Euclidean length in this proof. We detail the uniformities in the argument. At any fixed $c_0>0$,
\[
        G(z)\asymp_{c_0} A e^{-|z|}/(1+|z|),
                  \qquad c_0\le |z|\le D_0 .                         \tag{W9}
\]
The constants are independent of the finite upper cutoff $D_0$, with the required closeness to criticality depending on it. This is (O5) of [tilt.md](tilt.md) and I2, or follows directly from the radial spectral integral in V11. All uses below have finite cutoffs at fixed $s$. A cube of fixed small radius $d$ in scaled units has
\[
      m(a\mid Q_d(z))\le C\,G(a-z)/\sqrt{g_{\lfloor d\xi\rfloor}}       \tag{W10}
\]
if $a$ is outside a fixed enlargement, by [N13](path.md) in the full graph. Here $d$ has an upper constraint by $R/\xi$ and the enlargement factor, and the constant is independent of small $d$ by (A1) and the proof there. Equivalently use the cut at the small radius in the proof of (N13), whose local estimates down to this radius follow from I2. One can apply (N13) at radius a fixed multiple of $d\xi$ and compare $g$ at the two radii. For clarity, when taking $d$ small in the tube argument, the separation from $a$ is bounded below in scaled units. One can then use (N13) just at a single fixed sufficiently small scaled radius $d_1$ larger than $d$. From a ghost wired to the small cube cut at the boundary of the $d_1$ cube by (K5), deleting the ghost. The first hit costs at most $C\sqrt{g_{\lfloor d_1\xi\rfloor}/g_{\lfloor d\xi\rfloor}}$ by [G5](ghost.md) with separately wired sets, for $d_1/d$ large. The other factor is bounded by the $d_1$ cube pin mean at $a$. Thus the constant stays uniform as $d$ decreases. For a larger cube use a cover by small cubes and sum the bounds, by (K5) with the pin ghost as the initial vertex, removing that ghost. This is the same pin comparison as in V2 of [receding.md](receding.md).

Fix a small $h>0$ and start with the two marks
\[
                x=h(e+u),\qquad y=h(e-u).
\]
Reduce all bonds internal to the cube of radius $h/8$ centred at $-h e$ by $\epsilon_0/v_R$ with a sufficiently small fixed $\epsilon_0>0$. Write $\Delta(a,q)$ for the original pair minus this new pair. We have
\[
                         \Delta(x,y)\ge c_h A.                        \tag{W11}
\]
Indeed along the interpolation each derivative in one of those bonds is at least $c\, g_{\lfloor h\xi\rfloor}d_{\lfloor h\xi\rfloor}$ by [E1](energy.md) and [R2](response.md) with the two spins and a bond. Choose the threshold of the crossing and $\epsilon_0$ so that all arrays satisfy (A2) at scale $R$, then choose $h$ small enough to make the relative error less than half. The separations in units $h\xi$ stay bounded above and below. There are at least $c(h\xi)^3$ such bonds. This proves (W11) by (A1). For any two marks on the positive side,
\[
                (G-G_{-P})(a,q)\ge \Delta(a,q)
\]
by deletion, since the changed bonds lie strictly on the other side.

Use (M3) of [moving.md](moving.md) throughout, increasing just the indicated couplings to their original values. For a fixed mark $a$ and a moving mark $q$,
\[
        \Delta(a,q)=\int G'(j,q)\,d\lambda_a,\qquad
        d\lambda_{a,q}=G'(j,q)\,d\lambda_a .
\]
Here $G'$ is the pair in the interpolation graph with the component $D$ at $a$ removed, $j$ an end of a changed bond, and $\lambda_a$ is independent of $q$. In particular
\[
        \lambda_{a,q}(D\cap B\ne\varnothing)
                       \le m(a\mid B)m(q\mid B)                       \tag{W12}
\]
by (M4). The integrals can be used in the infinite graph by free exhaustion. For fixed parameters there are finitely many changed bonds. Marked components are tight by (F7) at fixed marks, and every fixed deletion has convergent rows. The first line of (M4) passes for finite target sets. Hits of an exterior by this connected component can be tested on its finite inner boundary when $a$ is inside.

We record the following local use of (M5) to handle hits **at the moving end**. Suppose $q$ is $x$ or $y$ and $\Delta(a,q)\ge c_* U$, with $U=A$ when $a$ is the other starting mark, and $U=A e^{-|a|}/(1+|a|)$ when $a$ is distant. Consider a straight segment of bounded scaled length from $q$ with fixed positive clearance from $a$ and the changed cube. In the distant case take $|a|$ large compared to the fixed segment. After omitting at most $c_* U/4$ of the mass, $D$ misses a tube of fixed positive radius about the segment, including its ends. Here and below the radius can depend on the segment length and $c_*$.

Here are details verifying that the argument in M3 applies. Use $m$ in lattice units a sufficiently small fixed multiple of $\xi$ about $q$, so that the band of (M5) is intact and $a,j$ are exterior. In (PZ1)–(PZ6) of [perforated.md](perforated.md) use the full **disordered** row as reference for the loss defining $K_m$ and for the numbers $a_s$ in (PZ5). The proof at scales $\le 20m$ is unchanged. The full row is comparable to the critical one there by I2, the strip translation estimate uses only translation invariance and the same upper powers, and the pin estimates follow by increasing to critical. In particular cutting to the intact band costs at most $C g_m$, so $K_m$ is bounded before the random deletion. The hypotheses of (M5) hold by (W9), with $u$ there equal to $U$. Discarding mass $C U/T$ permits $K_m$ after deletion to be bounded by $T$. For any cube of small scaled radius $d$ covering the segment at distance at least $m$ in lattice units from $q$, (W12) and (W10) cost at most $C U A/g_{\lfloor d\xi\rfloor}$. If closer, on the retained set replace $G'(j,q)$ by $C T^P G'(j,V_m(q))$ as in (M8) using (PZ4). Drop the restriction on $K_m$ and use (W12) with the moving end averaged over that band, now separated from the cube. The same bound holds up to $C T^P$. A cover needs at most $C/d$ cubes, so the cost is at most $C T^P U d^{p_- -1}$ by (A1+). Choose $T$ and then $d$, using $p_->1$. Along a retained tube the row from $j$ is comparable between its two ends, by a chain of (N13) cubes inside it using the first line there. Only fixed lengths are used in this local assertion.

Fix a small angle parameter $\theta>0$ and put
\[
          X=s(e+\theta u),\qquad
          Y=s(e-\theta u)+w,\qquad w\perp e,\quad |w|\le1 ,
\]
using the same axial rounding $n$ for both. We first get
\[
                \Delta(y,X)\ge c A e^{-|X|}/(1+|X|).                  \tag{W13}
\]
Start with (W11), moving $x$ and keeping $y$ fixed. Discard components leaving a large cube of fixed scaled radius $B$ around zero. By (W12) with its boundary, (W10) and (W9) this costs at most $C(1+B)^2 e^{-cB} A$. Choose $B$ large so that this is at most $c_h A/4$. Now move from $x$ a large fixed distance $b_0$ along the unit vector $v_+=(e+\theta u)/\sqrt{1+\theta^2}$ to $z=x+b_0 v_+$. Use the preceding bounded tube assertion with this length, keeping at least half the original mass. For $b_0$ sufficiently large depending on $B$, uniformly on the retained set,
\[
           G'(z,X)\ge c_B A e^{-|X|}/(1+|X|).
\]
Indeed all damage is in the $B$ cube, so the loss is at most the product of the two full pin means there by (PZ2), bounded by $C_B A e^{-|X|}/(1+|X|)$ independently of $b_0$ by (W9)–(W10). The original pair by (W9) is at least $c e^{b_0} A e^{-|X|}/(1+|X|)$ for large $s$. Choose $b_0$ before choosing the tube radius. Apply the last line of (N13) in a small intact cube about $z$ to concatenate the two rows from $j$ and $X$ there, paying a denominator at most $C A$. Integration proves (W13).


## W7. The second leg

Start afresh with fixed mark $a=X$, moving end $q=y$, and
$U=A e^{-|X|}/(1+|X|)$. We have $\Delta(X,y)\ge c_*U$ by (W13) and symmetry. We prove for every fixed $\eta>0$, uniformly over the indicated transverse perturbations $w$, that
\[
                \Delta(X,Y)\ge c_{\theta,\eta}\,
                       U e^{-(1+\eta)|Y|}.                            \tag{W14}
\]
The reason for choosing **different** directions is that the cost in (W12) then decays exponentially along the second ray, relative to $U$.

Let $v_-=(e-\theta u)/\sqrt{1+\theta^2}$. Use the straight segment from $y$ to $Y$, with direction $v_-+O(1/s)$. Fix a large constant width $W\ge1$, to be specified. At distances $l$ from $y$ beyond a sufficiently large fixed $l_0$ cover its $W$-neighbourhood by cubes of a fixed small radius admissible in (W10), with at most $C_W$ centres per unit increment in $l$. Each centre $z$ satisfies
\[
       |X-z|+|z|-|X|\ge (1-v_+\cdot v_-)l-C_W
                    =\frac{2\theta^2}{1+\theta^2}l-C_W .
\]
Indeed $z=l v_-+O_W(1)$, and one may project $X-z$ onto $v_+$. Also $|X-z|\ge c_\theta |X|$ for large $s$, by the angle between the two rays. For this use $0<\theta<1$. By (W9)–(W12), a hit has mass at most
\[
              C_{\theta,W} U\exp[-2\theta^2 l/(1+\theta^2)] .
\]
Here $y$ has bounded length and the factor $(1+|X|)/(1+|X-z|)$ is bounded depending on $\theta$. Summing and choosing $l_0$ sufficiently large after $W,\theta$ loses at most $c_* U/4$. Increase $l_0$ so this whole part of the tube misses the altered cube. For the segment up to $l_0$ apply the bounded tube argument of W6, losing at most a further $c_* U/4$. Thus on at least half the original mass, the row $G'(j,\cdot)$ at $z_0$, the point of the segment at distance $l_0$ from $y$, is at least a fixed multiple of $G'(j,y)$, and there is a full width-$W$ tube from $z_0$ to $Y$, with the end caps included. All these estimates concern the measure with moving end still at $y$.

We give the choice of $W$ and the cost of continuing from $z_0$ to $Y$. Subdivide the remaining segment into equal steps of length $l$ between $D$ and $2D$ before rounding, where $D$ is a sufficiently large fixed number depending on $\eta$. This is possible once $s$ is large. Take $W=100D$. Consecutive points $z',z''$ have
\[
                  G'(z',z'')\ge c A\,e^{-l}/(1+l)
\]
with $c$ independent of $D$. In fact the graph contains the cube of max radius $20D$ about $z'$ intact. Deletion down to its interior costs at most the product of pin means on its boundary by (PZ2). The boundary cover and (W9)–(W10) give an upper bound $C(1+D)^4 A e^{-30D}$ since either point is at distance at least $17D$ from every covering centre for large $\xi$. This is smaller than half the full lower bound in (W9) for large $D$. These uses require only a cutoff depending on $D$, and rounding has bounded multiplicative cost. The last line of (N13) at $z'$ with marks $j,z''$ therefore gives
\[
          G'(j,z'')\ge \frac{c'}{1+l}e^{-l}G'(j,z').
\]
The small intact cube in this application has a fixed scaled radius, independent of $D$, so $c'$ is independent of $D$. Choose $D$ large enough that $c'/(1+l)\ge e^{-\eta l}$ throughout the indicated range. This choice precedes $l_0$ and the short-tube radius. Multiplying the step bounds and using $|Y-y|\le |Y|+O(1)$ proves (W14) on integrating the retained rows. For every fixed $s$ the number of steps is bounded independently of the lattice spacing. The constants in the step bounds used to choose $D$ are uniform in $s$.

## W8. Plane integration

For at least $c\xi^2$ different transverse displacements the construction works with the **same** $X$ and some $w$ of length at most one. The estimates are uniform by the distance margins used above. Since $|X|,|Y|=s\sqrt{1+\theta^2}+O(1)$, transverse translation invariance and $H(0)\asymp A\xi^2$ give
\[
    \liminf_{\beta\uparrow\beta_c}\frac{L(\lfloor s\xi\rfloor)}{H(0)}
          \ge \frac{c_{\theta,\eta}}{1+s}
                       e^{-(2+\eta)\sqrt{1+\theta^2}s}.
\]
Choose $\theta,\eta>0$ small so that $(2+\eta)\sqrt{1+\theta^2}<2+\epsilon$ and absorb the linear denominator in the exponential slack. This proves (W8) and therefore (W5).

**Numerical.** [residue.py](tests/residue.py), [output](tests/residue.txt), tests (W6) by transfer matrices on cylinders with square transverse section. The free boundary vector has half the transverse interaction weight in the transfer exponent, and the vector at infinity is the top eigenvector. The script also checks the geometric projection used in W7. [pin.py](tests/pin.py) checks the integrands used in (M3)–(M4), and [holes.py](tests/holes.py) checks finite projection and two-visit estimates used in (PZ4) and (N13). The scale-uniform parts of those estimates are analytical. The small-cylinder computations do not establish a uniform improvement of the factor $1/2$.


## W9. A uniform plane inequality

**Proved.** There are constants $c_0>0$ and $\beta_0<\beta_c$ such that throughout $\beta_0<\beta<\beta_c$,
\[
 \begin{aligned}
      (1/2+c_0)e^{-n/\xi}H(0)&\le H(n),\\
      H(0)H(n+m)&\le(2-c_0)H(n)H(m)
                                     \qquad (n,m\ge0).
 \end{aligned}
\]
Indeed $h_\beta(0)\to h_*$ by (V16) and V11, so the first bound follows from the atom, reducing $c_0$ if necessary. The plane measure is supported on $[0,e^{-1/\xi}]$, giving $H(n+m)\le e^{-n/\xi}H(m)$ and the second assertion after reducing the constant again. For a fixed $\beta$ the best upper constant over $m,n$ equals the reciprocal of that atom's weight, by taking $n=m\to\infty$. Thus these best upper constants converge to $1/h_*\in(1,2)$. The [cylinder tests](tests/layers.py) include the finite-separation ratios and pole weights.

