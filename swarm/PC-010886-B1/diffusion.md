# Two uniform axial prefactor bounds near criticality

**Proved.** With $R,A,\mu,H$ as in [front.md](front.md), uniformly for $n\ge R$ in the disordered phase sufficiently close to criticality,
\[
 \boxed{\begin{aligned}
      G(ne_1)&\asymp A (R/n)e^{-\mu n},\\
      G(n,u)&\le C A(R/n)\exp[-\mu n-c\min(|u|^2/(nR),|u|/R)],\\
      \sum_u u_i^2 G(n,u)&\asymp nR\,H(n)
                            \qquad (i=1,2).
 \end{aligned}}                                                       \tag{U9}
\]
In addition $R(\rho_\beta(1,w)-\mu)\asymp\min(|w|^2,|w|)$ uniformly for all $w\in\mathbb R^2$. Here transverse norms in conclusions can be Euclidean. We can replace $R$ by $\xi$ in (U9), with $A=g_{\lfloor\xi\rfloor}$ and changed constants. This first gives a two-sided estimate for the axial prefactor. The [subsequent argument](axial.md) obtains the leading equivalent uniformly in a cone by a separate renewal calculation.

We use [the variance upper bound and exponential tails](spread.md), [the comparison behind a plane](front.md) and [the signed first moment](bias.md). The path argument is useful because a path conditioned only to end on some plane can be observed at intermediate planes, leaving a problem with damage confined to the past. The first hit on a plane need not be the last one.

## U5. The stopped process

Write $P_m(u)=G(m,u)/H(m)$ for the probability on a plane. We continue using max distances. Fix terminal separation $n$. First choose $Y$ on $\mathbb Z^2$ with law $P_n$. Given $Y$, use the parity path from 0 to $(n,Y)$ in [N15](path.md). A prefix through the first visit to the plane at $j$ ($0<j<n$) has last site $w=(j,W_j)$ and tested edge set $\Delta$. Write $J$ for the graph with the tested edges removed, rooted and translated at $w$ as in (U1). No such edge has an end ahead of the plane, since all queries came from strictly behind it. Write $q(\gamma)$ for its coefficient in (N15). For every transverse site $u$ we have
\[
 \Pr(\gamma,Y=u)=
       q(\gamma)\,G_J(0,(n-j,u-W_j))/H(n).                              \tag{U10}
\]
We use also $j=0$ with empty prefix and $W_0=0$.

For precision one can obtain this process by free exhaustion. For each fixed terminal the normalized mass of paths visiting distance $d$ from 0 tends uniformly to zero as $d\to\infty$ by (N14), or (F7) with a vacuum added and the disordered exponential bound. For any finite prefix the coefficient $q$ is a fixed product times a ratio of partition functions on deleting finitely many edges, with the corresponding $\cosh$ factors by high-temperature expansion. This has a limit by local moment convergence. The endpoint laws also converge in total variation by domination by $G/H(n)$ after normalization in the limit. Thus masses of finite paths give the law above, including simultaneous observation at multiple planes. The same first-hit prefixes may be used when the terminal is changed to **any** site strictly ahead. They involve no edge at such a terminal. Formula (N15) summed over them therefore gives
\[
            \sum_\gamma q(\gamma)\,G_{F-\Delta}(w,z)= G(0,z)
                          \qquad(z_1>j)                                \tag{U11}
\]
where $F$ denotes the full graph in original coordinates. Conditional continuations use the same rule in the graph left by the prefix. If the deleted edges disconnect a proposed endpoint the corresponding summand is zero.

We need two estimates for prefixes. Set $m=n-j\ge L_0 R$, $b_\gamma$ the pin at radius $R$ for $J$. Partition the $j$-plane into transverse squares of side $R$, represented by points $v$ of $R\mathbb Z^2$ at their lower corners. For the square represented by $v$ take $z_v=(j+R,v)$. By (U1) and the forward comparison through (N13),
\[
             G_{F-\Delta}(w,z_v)\asymp b_\gamma\sqrt A .
\]
Consequently for any collection $\mathcal E$ of first-hit prefixes,
\[
  \Pr(\mathcal E,\ W_j\text{ in square }v)
   \le C\frac {H(m)}{A H(n)}
         \sum_{\gamma\in\mathcal E:\ W_j\text{ in square }v}
                        q(\gamma)G_{F-\Delta}(w,z_v).                  \tag{U12}
\]
The same inequality applies for paths begun in a previously damaged graph below a plane, with $H(n)$ in the denominator replaced by the initial plane mass. The comparison at $w$ still uses a completely intact forward side. In particular, for $h\ge 4R$ and $n-j-h\ge L_0 R$, condition on the prefix at $j$ and use coordinates relative to $w$. In the conditional law the denominator is at least $c b_\gamma H(m)/\sqrt A$. In (U12) at the **next** hit, use (U11) in that graph with new terminal $(h+R,v)$, and bound its row by $C b_\gamma G(h+R,v)/\sqrt A$ by (U1). This proves
\[
  \Pr(W_{j+h}-W_j\text{ in square }v\mid \gamma)
       \le C e^{\mu h}G(h+R,v)/A,                                    \tag{U13}
\]
using (W2). Here squares need not align with the earlier ones.

## U6. A cone estimate

For the prefix at $j$ let $K_j$ be the least positive integer $K$ meeting the condition of (U6) in coordinates relative to $w$. For some sufficiently small fixed $\kappa>0$,
\[
                         \Pr(K_j>k)\le C e^{-ck}
                     \qquad (n-j\ge L_0 R,\ k\ge1).                   \tag{U14}
\]
Indeed a violation beyond $kR$ requires a path visit to a site at distance at least $kR-1$ from $w$ whose axial backward distance is at most $\kappa$ times its distance to $w$ plus two. This is because each tested edge has one endpoint on the path. Use (U12) and translate the partition of possible visits with $v$. In the dyadic range $dR\le\|\cdot-(j,v)\|_\infty<2dR$, $d$ above a fixed threshold depending on $\kappa$, use $O(d^3)$ cubes $P$ of radius $\lfloor aR\rfloor$ covering the possible sites. Their centres have form $z=(j,v)+s$ with the same list of offsets $s$ for every $v$, with
\[
              dR/2\le \|s\|_\infty\le 3dR,\qquad |s_1|\le 4\kappa dR .
\]
Choose $a>0$ small and fixed so (N13) applies at these cubes for exterior sites at distance at least $R$ from their centres. The initial $d$ can be $k/4$ for large $k$. By (N14), (U11), the sum on the right of (U12) for a visit to $P$ is bounded by
\[
 \begin{cases}
 C A^{-1}G(z)G(z_v-z),& \|z\|_\infty\ge R,\\
 G(z_v),& \|z\|_\infty<R .
 \end{cases}
\]
In the first case use (N13) at both ends for the pin to $P$. In the second discard the visit condition. These are upper bounds because the specified prefixes are disjoint also with terminal $z_v$.

By (I5), $G(z_v-z)\le C A e^{-c d}$ with $c$ independent of small $\kappa$. For each offset, sum $G(z)$ in the first case over $v$. By (N9), averaging in disjoint squares of side comparable with $R$ around the retained $z$'s gives at most $C H(|j+s_1|)/R^2$. We may use (N9) down to distance $R/2$ by I2. In the second case there are only boundedly many $v$ per offset, $G(z_v)\le C A e^{-c d}$ and $j\le(1+4\kappa d)R$. By (W2) both cases after summation cost at most
\[
                        C A e^{-\mu j}e^{-cd+C\kappa d}.
\]
Taking $\kappa$ small beats the second exponential loss. Multiply by the factor in (U12), sum in the offsets and dyadic ranges and obtain (U14).

It follows from (U6), (U1), (U10), (U14) that
\[
   M_j=\mathbb E[Y\mid\text{prefix through first visit at }j],
       \qquad \mathbb E|M_j-W_j|^2\le C R^2 .                          \tag{U15}
\]
Indeed the pointwise conditional bias is at most $C (1+K_j)^D R$. The exponential tail is only used to integrate this polynomial. For $j=0$ the estimate holds by symmetry.

## U7. Nondegenerate increments

We first record the spreading at a large but **fixed** number of length units,
\[
             \limsup_{t\downarrow0}
            e^{\mu BR} G(BR e_1)/A \le C/B \qquad(B\ge4\ \text{integer}).  \tag{U16}
\]
The constant $C$ is independent of $B$. By the radiality used at the end of [N9](directional.md), for fixed $B$ the values at $(BR,u)$ with $|u|\le\sqrt B R$ differ by $o_B(A)$ from the corresponding axial correlations at the Euclidean distances, rounded. The radiality is subsequential on compact sets separated from zero, uniform by the derivative estimates there. These distances are between $BR$ and $(B+1)R$, so the axial values are at least $c G(BR e_1)$ by (N9) with fixed displacement bound one. For fixed $B$ the error is negligible relative to $G(BR e_1)$ by I2. Summing on the disk and using (W2) proves (U16). This argument uses no uniformity of the radial approximation in $B$.

Take a large fixed number $D_0$. By (U13), the conditional probability of $\|W_{j+BR}-W_j\|_\infty\le D_0 R$ is bounded by $C(1+D_0)^2 e^{\mu BR}G(BR e_1)/A$ by axial comparison. Choose $B$ fixed sufficiently large and then $t$ sufficiently small that this is at most $1/2$. Use (U15) at both ends, choosing $D_0$ first so large that
\[
          \|M_{j+BR}-M_j\|_{L^2}\ge D_0 R/\sqrt 2-2 C^{1/2}R\ge R .
\]
All constants here are independent of the number of earlier steps and total length. The observations are nested, so martingale increments on successive disjoint steps are orthogonal. Stop at the largest multiple of $BR$ at most $n-L_0R$. The second moment of $Y$ is at least the sum of these squared norms, since projection onto the last observed information can only reduce that moment. We obtain $\mathbb E|Y|^2\ge c nR$ for $n\ge2(B+L_0)R$. For the bounded range $R\le n\le2(B+L_0)R$ use I2 on a transverse annulus of radii $R,2R$ and (W2). Symmetry gives the lower bound separately in each coordinate. The upper bound and fourth moment at most $C(nR)^2$ follow from [Z4](spread.md). This proves the last line of (U9).

## U8. From moments to small disks

By the second and fourth moment estimates, for $V$ of law $P_m$, $m\ge R$, there are $a,c>0$ such that
\[
        \Pr(|V_1|> a\sqrt{mR})\ge c.
\]
Indeed use Cauchy–Schwarz on the complement of the indicated small interval after taking $a^2$ less than half the second moment lower constant. By symmetry this gives at least $c/2$ in each tail. Hence for any translated square of radius $a\sqrt{mR}$ its complement has probability at least $c/2$.

This conclusion transfers uniformly to the conditional law in (U10) when $m=n-j\ge L_1 R$ for a fixed $L_1$. To see this, use (U5) with $L$ large, then require $m\ge 2(L+4)R$ and take $L_1$ also at least $L_0$. For any square of radius $a_1\sqrt{mR}$, $a_1=a/2$, its complement in coordinates relative to $W_j$ has sum of the undamaged row at separation $m-LR$ at least $(c/2)H(m-LR)$. The second line of (U5) leaves at least $(c/4)H(m-LR)$ for the damaged row from $z$, by taking $L$ large independently of $m$. Its first line and (U1) now give
\[
        \Pr(Y\text{ in square}\mid\gamma)\le 1-c_1
\]
for some fixed $c_1>0$. In addition (U1) and (Z1) bound the conditional second moment about $W_j$ by $C m R$.

For $D>4(1+a_1)$ and any $m$ in $[L_1R,n]$ put $Q_n(v)=\Pr(\|Y\|_\infty\le v)$. We obtain
\[
 Q_n(a_1\sqrt{mR})\le (1-c_1)Q_n(D\sqrt{mR})+C/D^2.                  \tag{U17}
\]
Condition on the hit at $n-m$. If $\|W_{n-m}\|_\infty\le (D/2)\sqrt{mR}$, the probability in the larger square is at least $1-C/D^2$ by the second moment. Otherwise the probability in the smaller one is at most $C/D^2$. Both give the stated comparison after averaging.

For every $\epsilon>0$ this implies, with constants depending on $\epsilon$,
\[
           Q_n(\delta\sqrt{nR})\le\epsilon
                                   \qquad(n\ge B_\epsilon R).         \tag{U18}
\]
First choose $D$ such that $C/(c_1 D^2)\le\epsilon/2$, then choose a fixed number $l$ with $(1-c_1)^l\le\epsilon/2$. Apply (U17) starting at $m=n$ and then at successive floors of $m a_1^2/D^2$ using the previous integer for $m$. The larger square at each new step lies inside the previous smaller one. The final $m$ remains at least a fixed positive fraction of $n$ for $n$ sufficiently large, since $l$ is fixed. Take $B_\epsilon$ large enough to keep all these values at least $L_1 R$. This proves (U18).

## U9. Pointwise bounds

Set $S_m=P_m(0)=\max_u P_m(u)$ by axial comparison. The transverse mirrors give
\[
                   P_m(u)\le C/(1+\|u\|_\infty)^2.                   \tag{U19}
\]
Indeed orient the largest transverse coordinate positively, of size $d$, and orient the second to be nonnegative. Each of the two decrements $(1,0),(1,1)$ in these transverse coordinates can be used up to $\lfloor d/8\rfloor$ times in succession without decreasing the row. Their dot products with the current transverse vector stay above half their squared lengths for $d$ large. The reflection proof in (N9) only uses these dot product conditions. The resulting parallelogram gives at least $c d^2$ terms at least this large.

The plane cut in (Z3) at integer distance $m=\lfloor n/2\rfloor$ gives, by the very same argument and (W2),
\[
            P_n(u)\le C(P_m*P_{n-m})(u)\qquad(n\ge 10R).               \tag{U20}
\]
For $u=0$ the second factor can be bounded by $C P_m$ by axial monotonicity and (W2). Split the sum over the first factor at $\delta\sqrt{mR}$ using (U18) inside and (U19) outside. Thus
\[
             S_n\le C\epsilon S_m+C_\delta/(mR)
                     \qquad(m\ge B_\epsilon R).
\]
Take $\epsilon$ small enough that the coefficient of $mR S_m$ in the recurrence for $nR S_n$ is at most $1/2$. At the bounded scales $R\le n\le (2 B_\epsilon+10)R$ use (W2) and the critical upper bound $C A$. Iteration gives $S_n\le C/(nR)$ at all these temperatures. Multiplying by $H(n)$ proves the first line of (U9) together with the lower bound of (Z1).

For general $u$ in (U20), at least one displacement in each summand has norm at least $\|u\|_\infty/2$. Use the tail estimate in Z4 on that factor and the maximum bound on the other, proving the second line of (U9). For $R\le n<10R$ use (I5), (A1) and $\mu R\asymp1$ directly.

## U10. The directional quadratic bound

For completeness use the one-coordinate tilt of (Z2) in [spread.md](spread.md). The variance lower bound and $\cosh u\ge1+u^2/2$ give $M_j(\lambda)\ge c(1+j\lambda^2)$. Choosing $j=\lceil D/\lambda^2\rceil$ with $D$ a large constant and invoking the **upper** bound of (Z2) yields $h(\lambda)\ge c'\lambda^2$ at small nonzero tilts.

Let $F(w)=R(\rho_\beta(1,w)-\mu)$ and $F^*(\lambda)=\sup_w(\lambda\cdot w-F(w))$, now using vectors in the transverse plane. Along either coordinate and for small $\lambda$, $F^*(\lambda)$ is the scalar rate $h(|\lambda|)$. Indeed in a plane at $jR$ one term gives the lower bound on the rate at each fixed $w$ by the definition of the mass. On $\|u\|\le C_0 jR$ the upper bound (N7) and the polynomial number of terms for fixed $R$ give the converse. Outside that region choose $C_0$ sufficiently large and use (I5) to make the discarded sum exponentially small at small tilts. The rate is nonnegative. By reflection symmetry in each coordinate and convexity, $F^*(\lambda)\ge c|\lambda|^2$ for all sufficiently small vector tilts, since taking the larger coordinate alone can only reduce it. Convexity and $F^*(0)=0$ give a linear lower bound outside this disk, allowing $+\infty$. Taking the dual again gives $F(w)\le C |w|^2$ for small $w$. Here the equality with the second dual just uses a supporting plane at each $w$ of the finite continuous convex function $F$. For larger $w$ use the norm triangle inequality and $\mu R\asymp1$. Together with (Z1) this gives the claimed two-sided directional estimate.

**Computer-assisted (certified for the finite examples).** [front.py](tests/front.py) with [output](tests/front.txt) enumerates parity configurations on a ladder with 18 sites. It checks the change of terminal at a cut and the conditional variance identity along the first-hit filtration. A preliminary equality between the last observed second moment and the terminal one is **refuted** by the printed positive leftover variance. The first visit to the last plane can precede the endpoint. The proof uses only the inequality in the correct direction. Additional checks include small rational product laws for the tail, shift and convolution steps, and the scalar recurrence. See also [spread.py](tests/spread.py) and [spine.py](tests/spine.py). The infinite-volume and uniform estimates rely on the arguments above.

## U11. A matching lower bound throughout the transverse plane

**Proved.** In the second line of (U9) we also have, with $v=\|u\|_\infty$,
\[
               G(n,u)\ge c A(R/n)
          \exp[-\mu n-C\min(v^2/(nR),v/R)] .                           \tag{U21}
\]
This gives another proof of the last directional assertion, by taking rates at fixed $\beta$.

First, for some fixed small $\delta>0$,
\[
              G(m,u)\asymp A(R/m)e^{-\mu m}
                       \quad(m\ge R,\ \|u\|_\infty\le\delta\sqrt{mR}).
                                                                         \tag{U22}
\]
Indeed a fixed fraction of the mass of $P_m$ lies between radii $a\sqrt{mR},D\sqrt{mR}$ for some $0<a<D$ by U8 and the second moment bound. Some entry there is at least $c/(mR)$. Order the transverse coordinates after reflection as $x\ge y\ge0$ and likewise order a target $z\ge w\ge0$ with $z\le x/5$. If $y\ge w$, decrease $y$ to $w$. Otherwise use the decrement $(1,-1)$ to increase $y$ to $w$ and then decrease the first coordinate to $z$. All decrements have the dot product property used for (U19), including the single-coordinate steps. This proves the lower estimate by transverse reflection with $\delta=a/5$, using $H(m)\asymp R^2 A e^{-\mu m}$.

For the remaining argument the following immediate consequence of (PZ3) is useful. For a nonempty finite set $B$ and $0<l\le G(z,y)\le C_0 l$ throughout $z\in B$,
\[
                G(x,y)\ge \frac{l}{2C_0\chi}
                                  \sum_{z\in B}G(x,z).                   \tag{U23}
\]
Use the counting measure on $B$ as $\pi$. The unsquared expression on the left of (PZ3) is at least $l\sum_B G(x,z)$. On the right bound the last factor in the double sum by $C_0 l$ and sum the middle row. In particular there is no ratio between an upper and a lower estimate for the **accumulated** row from $x$ at the preceding step.

For $v\le\epsilon n$ with $\epsilon>0$ sufficiently small, choose the smallest power of two $k$ satisfying
\[
             k\ge \max\big(1,16v^2/(\delta^2 nR)\big),
                   \qquad m=n/k .
\]
For $k=1$ use (U22). Otherwise $m\ge 64R$ by choosing $\epsilon$ sufficiently small and $v/k\le(\delta/4)\sqrt{mR}$. At the positions $(i m,i u/k)$ for $1\le i< k$ use sets $B_i$ of all lattice sites within axial distance $R$ and transverse max distance $(\delta/8)\sqrt{mR}$ of those positions. Their cardinalities are at least $c m R^2$, allowing the real centres. Include also the initial and final singleton sets $B_0,B_k$. Every entry between successive sets is comparable, with constants independent of $k,i$, to
\[
                            l_* = A (R/m)e^{-\mu m}
\]
by (U22), since the axial separations differ from $m$ by at most $2R$ and the transverse displacements are at most $(\delta/2)\sqrt{mR}$. Starting with the lower bound at $B_1$, use (U23) to proceed from $B_i$ to $B_{i+1}$, taking $x=0$. Each step contributes a factor at least
\[
                c l_* mR^2/\chi\ \ge\ c' e^{-\mu m}
\]
by (X3). It follows that $G(n,u)\ge c_2^k A(R/m)e^{-\mu n}$ for some $0<c_2<1$. Since $k\le 2+32v^2/(\delta^2 nR)$, this gives (U21). If $v>\epsilon n$, $1+\|(n,u)\|_\infty/R$ is bounded by a constant times $\min(v^2/(nR),v/R)$ since $n\ge R$. Now (N10) and the resulting linear bound on the cost $d$ give (U21) directly.

**Computer-assisted (certified for finite cases).** [slab_join.py](tests/slab_join.py) with [output](tests/slab_join.txt) checks the transverse decrements, the segment scales and the two estimates in (U23) for finite cylinders, using integer transfer matrices and rational arithmetic.
