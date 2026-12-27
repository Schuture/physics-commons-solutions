# Bounding the transverse mean after deletions

**Proved.** In the setting of [front.md](front.md), suppose additionally that for a fixed $0<\kappa<1/10$ and an integer $K\ge1$, every site incident to a change belongs to
\[
       Q_{KR}\ \cup\ \{x:x_1\le-\kappa\|x\|_\infty\}.
\]
Then for some fixed finite $D$,
\[
 \left|\sum_{u\in\mathbb Z^2}
            u\, G_J(0,(n,u))\right|
             \le C(1+K)^D\,R\, b\,H(n)/\sqrt A
                       \qquad(n\ge L_0 R).                           \tag{U6}
\]
Constants may depend on $\kappa$. The cancellations in the first moment are important here. Bounding the sum with $|u|$ inside would lose a factor growing with $n$.

## U3. A signed insertion on a box

Take an integer $k$ sufficiently large. Use a box $B_0$ bounded in max norm by $4kR$ with its forward face at coordinate $\ell R$,
\[
                   \ell=\lceil C_0\log(2+k)\rceil ,
\]
where $C_0$ is large. In the application below $B_0=Q_{3kR}\cap\{x_1\le\ell R\}$. Write $B_1$ for its enlargement by $\ell R$ on all faces. For a bounded real function $f$ of the spins on $\partial B_0$ and $n\ge (2\ell+10)R$, in the full disordered law,
\[
 \left|\sum_u u\,\langle f\sigma_{(n,u)}\rangle\right|
              \le C k^D R\, \|f\|_\infty\, H(n)/\sqrt A.               \tag{U7}
\]
We use the following form of [R5](response.md). Between a set covered by $m$ cubes of radius $R$ and a second set at distance $l\ge C R$ from those cubes, the absolute log cross ratio of any two assignments on each is at most $C m e^{-cl/R}$, also with arbitrary additional fields or common pins and on subgraphs. Indeed (R5) bounds the separately wired pair for each small cube by the exponential, even in the full lattice. The argument for [G5](ghost.md) bounds the log cross ratio at arbitrary fields by four times the inverse hyperbolic tangent of this pair. Use Griffiths for weakened couplings and add the costs one cube at a time with the other assignments held fixed. One can partition overlapping sets first. Positive weights on assignments in one set may be used in place of a fixed assignment by averaging the cross-multiplied inequalities. In particular the density on the second set after such a reweighting is between $e^{-d}$ and $e^d$ if $d$ is the log bound, and a conditional expectation of a function bounded by $B$ changes by at most $B(e^d-1)$.

Predict $f$ on $S=\partial B_1$ by the Markov property. We claim the prediction is a difference of increasing functions supported on $S$ each bounded by $C\|f\|_\infty$ in absolute value. Put $T=\partial B_0$. The log cross ratio between $T,S$ is bounded by one for large $C_0$, covering by $O(k^3)$ cubes as above. Write $p_\tau(a)$ for the law on $T$ given $\tau$ on $S$. If $\tau'\ge\tau$, then $p_{\tau'}(a)/p_\tau(a)$ is increasing in the assignment $a$. This follows by flipping sites in $\tau$ one at a time, using monotonicity of the odds given $a$ and the other fixed spins. Thus with $L(\tau)=p_\tau(+)/\Pr(\sigma_T=+)$,
\[
 \left|\sum_a f(a)(p_{\tau'}(a)-p_\tau(a))\right|
       \le 2\|f\|_\infty\left(\frac{L(\tau')}{L(\tau)}-1\right)
       \le 2e\|f\|_\infty (L(\tau')-L(\tau)).
\]
The first inequality uses twice the sum of positive differences. Since $e^{-1}\le L\le e$, adding and subtracting $2e\|f\|_\infty L$ gives the claim.

For any increasing $F$ on $S$ the row $C_F(y)=\langle F\sigma_y\rangle$ is nonnegative by association. It satisfies
\[
             \left|\sum_u u_i C_F((n,u))\right|
                \le C kR\sum_u C_F((n,u))\qquad(i=1,2).
\]
Reflect about an integer plane $u_i=d$ just beyond the corresponding maximum of $S$. On the side containing $S$, $C_F(y)\ge C_F(\bar y)$ with $\bar y$ the other image. Indeed condition on the agreeing and disagreeing pairs in a symmetric exhaustion as in [N7](directional.md). Given also the agreeing signs and fixed-plane spins, the remaining signs on the side of $S$ have zero-field ferromagnetic interactions, and $F$ is increasing in those signs. The difference pairs $F$ with twice the corresponding sign on disagreement and with zero otherwise. Association gives its sign. Pair terms in the first moment across this plane, and then use the mirror just beyond the minimum as well. Absolute convergence follows, for example, by conditioning on $S$ to obtain
\[
       0\le C_F(y)\le \|F\|_\infty m(y\mid S).
\]
Cover $S$ by $O(k^3)$ cubes of radius a small fixed fraction of $R$. Subadditivity of pin responses and (N13) in the full graph give
\[
   \sum_u m((n,u)\mid S)
      \le \frac C{\sqrt A}\sum_{z\text{ centres}} H(n-z_1)
      \le \frac{C k^3}{\sqrt A}e^{2\ell R\mu} H(n).
\]
This is polynomial in $k$ times $H(n)/\sqrt A$ by (W2) and $\mu R\asymp1$. This proves (U7). It explains the use of boxes extending much farther backwards than forwards. Taking all side lengths comparable in both directions would have an exponential cost for this argument.

## U4. Restoring regions far behind the plane

Let $J_k$ retain precisely those changes of $J$ with both endpoints in $Q_{kR}$. Take $k\ge K+2$ and above a fixed large threshold. All of $J_k,J_{2k},J$ have the same $b$ since they coincide in the closed $R$-cube. Write $U$ for the set of endpoints of bonds on which $J_k,J_{2k}$ differ. For $x\in U$,
\[
       kR\le\|x\|_\infty\le2kR,\qquad x_1\le-\kappa kR .
\]
This uses nearest neighbours and integer radii. Take $B_0=Q_{3kR}\cap\{x_1\le\ell R\}$ and $T=\partial B_0$ as above. All the changes are internal to the strict interior. For $I=J_k$ or $J_{2k}$ set
\[
   f_I(\tau)=
      \frac{\Pr_I(\sigma_T=\tau)}{\Pr(\sigma_T=\tau)}
       \,\langle\sigma_0\mid\sigma_T=\tau\rangle_I .
\]
Here and below unmarked probabilities are for the undamaged model. For $y$ exterior to $B_0$ the row $G_I(0,y)$ equals $\langle f_I\sigma_y\rangle$ by conditioning.

Uniformly,
\[
             \|f_I\|_\infty\le C b,\qquad
             \|f_{J_{2k}}-f_{J_k}\|_\infty\le C b e^{-ck}.             \tag{U8}
\]
Indeed (i) all changes in $I$ are at distance at least $\ell R$ from $T$ for large $k$. Condition on the endpoints of changed edges. Their reweighting in the full graph costs a bounded factor for the density on $T$ by the log bound above. (ii) The difference from $J_k$ to $J_{2k}$ reweights only $U$, which is at distance at least $\kappa kR$ from $T$. Thus the ratio between the corresponding $T$ laws is $1+O(e^{-ck})$, absorbing $O(k^3)$ into the exponential. (iii) With $\tau$ held fixed, the density on $S_R$ changes by a relative $O(e^{-ck})$ for the same reason. Inside $S_R$ the conditional mean is unchanged as a function of the assignment there, and is bounded by $b$ by monotonicity. These give (U8). No bound on the change of likelihood of a particular microscopic spin configuration in the damaged region is needed.

By (U7) and (U8), when $n\ge(2\ell+10)R$ we have (U6) for $J_k$ with $k$ in place of $K$, and for the **difference** of the rows of $J_{2k}$ and $J_k$ with bound $C e^{-ck} R b H(n)/\sqrt A$.

Here are the details for shorter $n\ge L_0 R$. By (U1) and [Z1](spread.md), the absolute first moment for $J_k$ is bounded by $C b H(n)\sqrt{nR}/\sqrt A$, which suffices. For the difference the loss inequality (PZ2) down to deletion of $U$ gives
\[
  0\le G_{J_k}(0,y)-G_{J_{2k}}(0,y)
        \le m_{J_k}(0\mid U)\,m_{J_k}(y\mid U)
        \le C b\sqrt A\, e^{-c k-c\|y\|_\infty/R}.
\]
In the first factor cut the pin at $S_R$ as in (U3), paying $b$ and then the wired pair between $S_R$ and $U$, bounded by (R5). In the second factor the distance from $y$ to $U$ is at least $c_\kappa(kR+\|y\|_\infty)$ by the cone. Condition on a shell of radius $R$ about $y$ and use the bounded conditional mean $C\sqrt A$ and the exponentially small change of this shell law on pinning $U$, by (R5). Sum with weight $|u|$ for $y=(n,u)$, paying at most $C R^3 b\sqrt A e^{-ck}$. This gives the same difference bound after decreasing $c$, since $H(n)\ge c R^2 A e^{-\mu n}$ and $n/R\le 2\ell+10$.

Start with $k$ the maximum of $K+2$ and the fixed threshold and add the differences on successive doubles. This proves (U6) since all the changes are eventually retained.

**Computer-assisted (certified for finite examples).** [front.py](tests/front.py) with [output](tests/front.txt) checks the conditional likelihood and increasing decomposition inequalities for an odd three-spin test, the sign of reflected pairings, and the cone separation on samples. The conditional likelihood tests use integer weights and rational division.
