# Transport of a loss to a distant pair

**Proved.** This is the second main step for $Y>p$. It is deterministic. Its purpose is to get a **relative** loss on going through an annulus, even when earlier deletions have already made the correlation very small. The starting loss is for two marks averaged **in** the annulus, possibly on the deleted set. We use the projections and notation of [perforated.md](perforated.md), the pinning estimates of [ghost.md](ghost.md) and (A4). The ideas of leaving tubes for disjoint connections and changing endpoints are also used by [Goel, §§5, 7–8, in particular Proposition 5.5 and Lemmas 8.5–8.7](https://hexagonmath.org/pdf/2612.03280v1). Here we use them for a measure integrated over the interactions that change.

Given $\delta>0,M<\infty$, suppose $A_0$ is an arbitrary finite set and at a large dyadic radius $r$,
\[
   (G-G_{F-A_0})(V_r,V_r)\ge\delta g_r,\qquad
           \mathcal K_r(F-A_0)\le M .\tag{M1}
\]
There exist constants $L>1,c,h>0,B_*<\infty$, depending only on these bounds and the lattice inputs, with $h<1/L$, such that the following holds. Let
\[
 A=A_0\cap\{r/L\le|z|\le Lr\},\qquad
 H=F-\mathcal U,\qquad \mathcal U\subset Q_{\lfloor hr\rfloor}.
\]
For $|v|\le1$ and $|b|\ge B_*r$,
\[
               G_{H-A}(v,b)\le(1-c)G_H(v,b).\tag{M2}
\]
The threshold on $r$ has the same permitted dependences. All estimates pass through free exhaustion. One can first hold every geometric parameter and mark fixed, take large finite boxes and let them increase. Values conditioned on finite pins converge by finite marginal convergence. Exterior deletions and pins used below for upper bounds can be taken in the box with the same uniform estimates.

## M1. Two bounds for the integrated derivative

Let $J_t$, $0\le t\le1$, be a monotone linear increase on a finite set of bonds in a zero-field graph with all other bonds fixed. Denote by $H_1$ the upper graph. Keep sites whose bonds are removed as isolated spins for the interpolation. Between distinct points this makes no difference, and upper bounds using losses from zero rows remain valid. Denote by $\Delta(a,q)$ the increase of the pair, with $a$ called the fixed mark. Use $\mu_J^{ai}$ as in (G2). Define a measure on $t$, oriented changed bonds $ij$ and a component $D$ by
\[
     d\lambda_{a,q}=\dot K_{ij}\,dt\,d\mu_{J_t}^{ai}(D)\,G_{J_t-D}(j,q).
     \tag{M3}
\]
Sum over **both** orientations of each unordered bond. Its mass is $\Delta(a,q)$ by (F1), or the first derivative in the field of the bond formula following (F3). Write $G'=G_{J_t-D}$, $G_t=G_{J_t}$. We claim that
\[
 \begin{split}
 \lambda_{a,q}(D\cap P\ne\varnothing)&\le m_{H_1}(a\mid P)m_{H_1}(q\mid P),\\
 \int (G_t-G')(U,U)\,d\lambda_{a,q}
      &\le G_{H_1}(a,U)G_{H_1}(q,U)
               \qquad(U\ge0).
 \end{split}\tag{M4}
\]
They extend to nonnegative combinations in either mark.

For the first bound place a positive field $k$ on $P$ and zero elsewhere, writing $m_t,m'$ and $K_t^{\rm tr},K'^{\rm tr}$ for the field means and covariances on $J_t,J_t-D$. Differentiate the bond identity after (F3) in the field at $q$. The derivative of $K_t^{\rm tr}(a,q)$ in $t$ is the integral over orientations and $D$ as in (M3) but with the last pair replaced by
\[
       r_{J_t}(D;k)^2
       \big[K'^{\rm tr}(j,q)+2m'(j)(m'(q)-m_t(q))\big] .
\]
This is at most $r_{J_t}(D;k)^2 G'(j,q)$ by (I2) and Griffiths. The ratio is at most one and tends to zero on a hit as $k\to\infty$, by comparing the leading exponentials of the two finite sums. Thus the increase of the pinned truncated pair is at most the mass of misses. Subtract this from the increase of the zero-field pair. At $t=0$ the zero-field pair is at least the pinned truncated one. At $t=1$ the pinned nontruncated pair dominates the zero-field one. This proves the first bound, without requiring monotonicity in $t$ of the pinned covariance.

For the second, the derivative formula for the fourth cumulant $J(a,q,U,U)$ after (F3) contains exactly the left side after integration plus nonnegative terms. The final value is at most the right side by (F1) and symmetry. This proves (M4).

In particular for a band $E_m(z)$ suppose $K_m(z,J_t)\le K_0$ throughout, and
\[
  \sup_{w\in E_m(z)}G_{H_1}(a,w)\le C u,\quad
  \sup_{w\in E_m(z)}G_{H_1}(q,w)\le C g_m,\quad
             G_{H_1}(a,q)\le C u.
\]
Summing the second bound of (M4) over the grid in $K_m$ gives
\[
               \int K_m(z,J_t-D)\,d\lambda_{a,q}
                    \le C(1+K_0)u .\tag{M5}
\]
Indeed there are at most $C(m/s)^3$ grid cubes at side $s$ and the residual power $\alpha$ is positive. The loss kernel for $K_m$ always uses the same full-lattice reference. This fact permits its decomposition as the initial loss plus the integrand in (M4).

## M2. Recovering two intact neighbourhoods

First do the construction with $\mathcal U=\varnothing$. Truncate $A_0$ to $A$ with $L$ sufficiently large. On $V_r,V_r$ the extra cost of deleting $Q_{\lfloor r/L\rfloor}$ is at most $C g_r^2/g_{\lfloor r/L\rfloor}$ and of deleting the exterior of $Q_{\lfloor Lr\rfloor}$ at most $C g_{\lfloor Lr\rfloor}$, by (PZ2), (G5) and (A2), also in graphs with other holes. Thus
\[
                   (G-G_{F-A})(V_r,V_r)\ge(3\delta/4) g_r .
\]
We will restore small neighbourhoods of two marks while keeping a positive loss.

In this paragraph let $x,y$ be sampled independently from $V_r$. Discard pairs closer than $\kappa r$ with $\kappa$ small fixed. Their expected contribution is at most $C\kappa^{3-p_+}g_r$ by summation. For a dyadic $s=\rho r$ with $\rho$ small fixed after $\kappa$, use the grid cubes $B$ of side $s$ containing $x$. Write $z_B$ for a chosen corner and $m=16s$. Take $\rho$ so small that $y$ lies beyond all the bands $E_m(z_B)$ in use, at distance at least $\kappa r/2$ from the bands and their centres. Restore the vertices of $A$ in $Q_{3s}(z_B)$ and then do the same around the cell of $y$. We bound the cost at $x,y$ averaged over the original marks. The proof works for either restoration, even with the other one already made.

For the first restoration, all changed bonds have both ends in $Q_m(z_B)$. Bounding missing sites by zero rows gives
\[
 \begin{split}
  \mathbb E_x\,[K_m(z_B,F-A_0)-1]
       &\le C M (r/s)^\alpha g_r/g_s,\\
  \mathbb E_x (G-G_{F-A_0})(x,V_m(z_B))
       &\le C M (r/s)^\alpha g_r .
 \end{split}\tag{M6}
\]
For the first line each cell has probability at most $C(s/r)^3$. At each dyadic side $w\le m$ each small cube in the band occurs for at most a constant number of the centres, lies within $Q_{32r}$ and its loss is at most a constant times that on its enlargement by entrywise positivity. Compare $(s/r)^3(w/m)^{3+\alpha}$ with $(w/r)^{3+\alpha}$. For the second inequality majorize the average on each cell by $C(s/r)^3$ times the corresponding average with $x$ uniform on the **whole** cell. Both that measure and $V_m(z_B)$ have bounded density relative to $V_{B^*}$, with a fixed constant. Use the side $s$ term of $\mathcal K_r$. This proves both estimates even at partial cells.

Ignore cells with $K_m(z_B,F-A_0)>2$. By (M6) and the separated pair upper bound the cost in the expectation is $O_\kappa(M \rho^{p_--\alpha}g_r)$. Else apply (M5) to the restoration, using $a=x,q=y,u=g_r$ and interchanging the roles of the two row bounds in its hypotheses. Indeed on this band the $x$ row costs $C g_m$ and the $y$ row $C_\kappa g_r$, and all graphs dominate $F-A_0$. The part with $K_m(z_B,J_t-D)>T$ costs at most $C_\kappa g_r/T$. On the remaining part the row in (M3) obeys by (PZ4)
\[
      G'(j,y)\le C_\kappa T^P (g_r/g_s)\, G'(j,V_m(z_B)).
\]
Drop the restriction after this replacement. Integration in (M3) then gives the gain at $x,V_m(z_B)$, bounded above by its loss from $F$ to $F-A_0$. This comparison only uses distinct sites. Thus the average restoration cost, including the discarded cells, is at most
\[
             C_\kappa g_r\big[T^{-1}+ (1+T^P)M \rho^{p_--\alpha}\big].
\]
The same argument with marks exchanged bounds the second cost. Fix $\kappa$, next $T$ large and finally $\rho$ small, in that order. The expected loss left on separated pairs is at least $\delta g_r/2$. Therefore there are two separated sites with the loss at least this large and intact neighbourhoods of radius $s$ around both.


### Moving to the two sides of the annulus

Take the two new sites
\[
       I=\lfloor r/(4L)\rfloor e_1,\qquad O=\lfloor 4Lr\rfloor e_1 .
\]
Move $x$ to $I$ along a polygonal path avoiding $y$ and then $y$ to $O$ along a path avoiding $I$. The paths can be chosen with a uniformly bounded number of segments, total length $O(r)$ and clearance at least $c_0r$ from the respective stationary mark. After rescaling this follows by compactness, using two segments with intermediate point off the lines through the obstacle, and using the same intermediate point under small perturbations. Clear the remaining holes of $A$ within distance $\zeta r$ of both paths for a small fixed $\zeta$. This costs at most $C_{\rho,L}\zeta^{p_--1}g_r$ on the original pair. Indeed the newly restored sites are at distance at least $s$ from either original mark, and fit in at most $C_L/\zeta$ cubes of radius $C\zeta r$ about them. Take $\zeta\ll\rho$. Apply (PZ2) to one cube at a time, using the single-site estimate of (G5) at both ends, also with other deletions present. Each costs at most $C_{\rho,L} g_r^2/g_{\lceil\zeta r\rceil}$.

Let $A'\subset A$ be the resulting holes. For sufficiently small $\zeta$ there remains a loss at least $\delta g_r/4$. Interpolate the incident bonds from zero to full strength. Every changed bond stays outside the paths by at least $\zeta r-1$. The bond derivative of the pair is a covariance to which the third line of (A4) applies at every position along the move. Subdivide to steps with $K$-fold cubes inside the cleared region and avoiding the stationary mark, as in [energy.md](energy.md). The bounded number of steps costs just a fixed factor. Integrating yields
\[
                   G(I,O)-G_{F-A'}(I,O)\ge c_1 g_r .
\]
Now introduce the inner holes $\mathcal U$. Their effect on $G(I,O)$ is at most $C_L g_r^2/g_{\lfloor hr\rfloor}$ by (PZ2) and (G5), while they can only decrease the other pair. For all sufficiently small $h$ we thus have
\[
                 G_H(I,O)-G_{H-A'}(I,O)\ge(c_1/2)g_r.
                 \tag{M7}
\]

## M3. Keeping the other component out of a passage

For the rest of the proof use (M3) to restore $A'$ in $H$. Every changed bond is at radii in $[r/L-1,Lr+1]$. We will move $O$ out and then move $I$ in. The two choices of $(a,q,u)$ will be $(I,O,g_r)$ and $(b,I,g_{|b|})$. In each use suppose the mass of $\lambda_{a,q}$ is at least $c_2u$, with fixed $c_2>0$. We detail the control of a tube travelled by $q$. It is the **other** marked component $D$ in (M3) that has to miss this tube.

Take a radial segment starting at $q$, going outward on the positive first axis for $O$ or inward along that axis for $I$. Its length is at most $C_2r$ with $C_2$ fixed. In the first case it stays beyond the changed bonds, in the second below them. Suppose that the segment has clearance at least $c_3r$ from all changed bonds and from the old holes, for fixed $c_3>0$. In the second use we require $|b|$ much larger than $Lr$. For either choice we can discard mass at most $c_2u/4$ so that $D$ stays outside a tube of radius $\lambda r$ about the segment, where $\lambda>0$ is a fixed small constant.

In fact take $m$ a fixed small fraction of $r$ rounded to an integer so the band $E_m(q)$ has an intact neighbourhood throughout the interpolation, is separated from every changed bond by at least $8m$, and its distance to $a$ is comparable to $r$ or $|b|$ respectively. By (M5) we may discard mass at most $C u/T$ and have $K_m(q,J_t-D)\le T$ on what remains. Cover the tube by $C/\lambda$ cubes $P$ of radius $2\lceil\lambda r\rceil$ centred on the segment up to rounding. For centres at distance at least $m$ from $q$, the first line of (M4) and (G5) bound the mass of a hit of $P$ by
\[
                 C u g_r/g_{\lceil\lambda r\rceil}.
\]
For a closer centre, on the retained configurations (PZ4) gives $G'(j,q)\le C T^P G'(j,V_m(q))$ since $G'(q,V_m(q))\le C g_m$ and $j$ is an endpoint of a changed bond. In this formula the exponent $P$ is the one of (PZ4). Drop the restriction on $K_m$ after the replacement and use (M4) with the second mark $V_m(q)$. All those sites are separated from the small cube by at least $m/2$. This gives the same bound on hits up to the extra factor $C T^P$. The sum costs at most $C T^P\lambda^{p_--1}u$. Choose $T$ first and then $\lambda$ to get the claimed discard. This use of (M5) avoids imposing a small hit bound on a pin containing the endpoint itself.

On the remaining mass all internal bonds in the tube, with a one-site margin removed, are intact for $G'$. By the **first** line of (A4), for a cube $Z$ of side a sufficiently small fixed fraction of $r$ at the terminal point of the segment,
\[
                G'(j,z)\asymp G'(j,q)\qquad (z\in Z).
                \tag{M8}
\]
Use a bounded chain of overlapping comparison cubes down the axis and within $Z$, chosen small enough for the required clearance. The constants and fraction may depend on the fixed segment and tube parameters. One can further shrink $Z$ by a fixed factor. Terms with $j\in D$ have zero mass.

### Moving $O$ to $b$

Start with (M7). By (M4), discarding $D$ that reaches outside $Q_{\lfloor L_1r\rfloor}$ costs $C g_{\lfloor L_1r\rfloor}$ by (A2), for $L_1$ much larger than $4L$. Take $L_1$ sufficiently large so this is at most $c_1 g_r/8$. In the first use of the passage just described, go to $D_1 L_1 r e_1$ with large fixed $D_1$. Use integer factors and take $|b|\ge 10D_1 L_1r$. For the retained configurations the graph for $G'$ agrees with $F$ outside $Q_{L_1r}$, allowing changes to its incident bonds. By (PZ2) and (G5), for $z$ in the end cube
\[
           G'(b,z)\ge G(b,z)-C g_{|b|}g_{D_1 L_1r}/g_{L_1r}
                           \ge c g_{|b|}.
\]
Here $D_1$ is chosen large **before** the tube width. Its upper comparison follows from $G$. By (PZ3) on $Z$ and (M8) we have
\[
                   G'(j,b)\ge c\,G'(j,O)g_{|b|}/g_r .
\]
Integrate in (M3) on the retained configurations, then use positivity on the rest. The resulting measure with $q=b$ has mass
\[
             G_H(I,b)-G_{H-A'}(I,b)\ge c_4 g_{|b|}.
             \tag{M9}
\]

### Moving $I$ to $v$

Start a new use of (M3) for (M9) with $a=b,q=I$. Choose $\theta>0$ sufficiently small in terms of $L,c_4$. By (M4) and (G5) the cost of discarding $D$ that hits $Q_{\lfloor\theta r\rfloor}$ is at most
$C_L g_{|b|}g_r/g_{\lfloor\theta r\rfloor}\le c_4 g_{|b|}/4$.
Write $t_0=\lfloor\theta r/2\rfloor$. Throughout the retained configurations the graph for $G'$ contains all of $H$ inside $Q_{t_0}$. We need a bound that does not lose a further factor depending on how small the row from $v$ has become.

Choose $d=\lfloor\theta' r\rfloor$ with $0<\theta'\ll\theta$ and afterwards $h\ll\theta'$. Write $w=G_H(v,d e_1)$. On the whole layer $\partial Q_d$ and its neighbourhood of thickness $d/10$,
\[
                       G_H(v,z)\asymp w.
\]
Indeed use (A4) around this intact band with a bounded number of steps. One can move along its six faces, with comparison cubes of size a small fixed fraction of $d$. On $\partial Q_l$ for $l\ge d$ the pair floor in $H$ is $c g_l$ by (PZ2), since the cost of the inner holes is at most $C g_l^2/g_{\lfloor hr\rfloor}$. Thus for $|z|\ge 3d$, (PZ2) across $\partial Q_d$ gives
\[
                       G_H(v,z)\le C w g_{|z|}/g_d .\tag{M10}
\]
In fact the two predictor norms are at most $Cw/\sqrt{g_d}$ and $C g_{|z|}/\sqrt{g_d}$ by the floor. In particular (M10) holds at $b$. For $z$ within $d/10$ of $d e_1$, deleting $\partial Q_{t_0}$ from $H$ costs at most $Cw g_{t_0}/g_d$ on the pair $v,z$. Use the same two projections, now at $t_0$, with (M10) on that layer and $G_H(z,z')\le C g_{t_0}$ there. Thus
\[
                        G'(v,z)\asymp w
                 \qquad (|z-d e_1|\le d/10)
\]
by choosing $\theta'/\theta$ small enough. All constants in this choice are independent of $h$ when $h/\theta'$ is sufficiently small. The case $w=0$ already gives (M2).

In the second passage take the segment from $I$ to $d e_1$. There is the required clearance, with $h$ taken small enough as above. On at least half the mass in (M9), both the inner miss and (M8) hold. Use (PZ3) on a terminal cube of side a fixed fraction of $r$ within distance $d/10$, obtaining
\[
                   G'(j,v)\ge c\, G'(j,I)w/g_d .
\]
We used that its side and $d$ have a fixed ratio up to constants. Integrate and use (M10). This proves
\[
            G_H(v,b)-G_{H-A'}(v,b)
                  \ge c\,w g_{|b|}/g_d \ge c' G_H(v,b) .
\]
By $A'\subseteq A$ and Griffiths we obtain (M2). The size threshold on $r$ permits all integer roundings. The construction chose all constants with uniformity as $h$ decreases and as $|b|/r$ increases beyond a fixed bound. In particular the losses at different annuli can be multiplied.

**Computer-assisted (certified for the finite examples).** [Integrated derivative tests](tests/pin.py) and [output](tests/pin.txt) check the mass in (M3), both integrand identities and their inequalities in (M4) on all choices of marks and the tested graphs. The integral estimates follow in the proof by the fundamental theorem of calculus. [Projection tests](tests/holes.py) give separate numerical checks of the row inequalities.

