# The derivative of the mass and the size of a current cluster joining two marks

**Proved.** In the notation of [directional.md](directional.md), put $\mu(t)=1/\xi(\beta_c-t)$ and $\rho(t,v)=\rho_{\beta_c-t}(v)$. In the disordered phase,
\[
 \boxed{\displaystyle
 \lim_{t\downarrow0}\sup_{|v|=1}
      \left|\frac{t\,\partial_t\rho(t,v)}{\rho(t,v)}-\nu\right|=0,
 \qquad
 \frac{t\,\partial_\beta\log G_\beta(x)}{|x|\mu(t)}
       \longrightarrow \nu
 \quad\left(\beta=\beta_c-t,\ t\downarrow0,\ |x|\mu(t)\to\infty\right) .}
 \tag{BR1}
\]
Norms in these limits are Euclidean. The second limit is joint, in particular with no upper restriction on $|x|$. For the first limit the proof gives both one-sided derivatives independently. To name the ordinary derivative at each fixed subcritical coupling one can use [D'Alimonte and Gassmann, Theorem 1.2 and Corollary 1.4](https://arxiv.org/pdf/2610.23843v1), on analyticity in the open subcritical interval. Their two-colour Potts coupling is $2\beta$ since $2\,1_{\{\sigma_i=\sigma_j\}}=1+\sigma_i\sigma_j$. Their subtracted equality probability is $G_\beta/2$. Thus the masses and the critical points after this change of variable agree. No uniformity of the radii of analyticity near criticality is assumed.

The new estimate needed for differentiating is a **one-sided** bound on curvature. For $\beta=\beta_c-t$, let $R=R(t)$ be the dyadic crossing of [I1](field.md), $A=g_R$, $U=R^3 A$. Distances below use the max norm. Let $D=\|x-y\|_\infty\ge 100R$ and write $G(x,y)=G_\beta(y-x)$. Then
\[
 \begin{split}
   \frac{\sum_z G(x,z)G(z,y)}{G(x,y)}
   =\mathbb E^{xy,0}|C_{xy}| &\asymp (D/R) U,\\
    \partial_{\log\beta}^2\log G(x,y)&\ge -C (D/R) v_R^2 .
 \end{split} \tag{BR2}
\]
Here $C_{xy}$ is the component of $x$ in two currents with sources $xy,\varnothing$ as in [F1](finite.md). It contains $y$. In this file $C,c$ without subscripts may also denote constants. We use the estimates near criticality and [W7](mass_response.md). The proof of (BR2) does not use regular variation, the annular interpolation in W4 or the analytic continuation of the mass.

## BR1. A bound on the number of cells reached by a single current

Partition into disjoint lattice cubes of side $R$ (in sites) in a fixed grid. Let $T$ be the component of $x$ in a single current with sources $xy$. Let $L_T$ be the number of grid cells meeting $T$. We claim
\[
                       \mathbb E^{xy} L_T\le C D/R .                   \tag{BR3}
\]
Work at first in large free boxes. Add to the occupied edges of this current an independent Bernoulli sample of density $1-e^{-\beta}$. The resulting edge set has free FK law conditioned on $x\leftrightarrow y$. Indeed, for a prescribed open set, on each edge in it the even and odd choices have the same summed weight $\cosh\beta-e^{-\beta}=\sinh\beta$, and outside it the weight is $e^{-\beta}$. For open set $O$ on $V$ vertices with $k$ components there are $2^{|O|-V+k}$ feasible parity assignments by spanning trees if the marks connect, and zero otherwise. This gives precisely the FK weights with the stated restriction.

In the FK law, the probability that $x,y$ connect and their cluster meets at least $l$ grid cells is at most
\[
                                C A e^{-cl}.                         \tag{BR4}
\]
Here and below the free boxes can be taken to contain $Q_R(x),Q_R(y)$. To see (BR4), use cells of side $mR$ grouping the first cells, with $m$ a sufficiently large fixed integer as in [T2](clusters.md). There are at least $l/m^3$ larger cells in a connected set containing the cell of $x$. Take a connected subset of size $j=\lceil l/m^3\rceil$ containing it. There are at most $6^{2j}$ possibilities by traversals of spanning trees. For each such cell whose centre is farther than $8mR$ from both marks, visiting it requires an ordinary open crossing from the cube of radius $mR$ to radius $5mR$ about its centre (round the centres to lattice points). Apart from a bounded number, the cells meet this distance requirement. Greedily select at least $c_0 j-C_0$ with disjoint enlarged cubes, with $c_0,C_0$ absolute. The crossing probabilities are uniformly small, even given exterior edges, by (T2). Choose $m$ large enough to beat the counting factor. The two arms from the marks to radius $\lfloor R/4\rfloor$ are also required. They lie in two further disjoint regions and each costs at most $C\sqrt A$ by wiring its boundary and (A2). Use successive conditioning, allowing also a missing portion of the graph at the box boundary by FK comparison. This gives (BR4), including bounded $j$ by the arm bound alone.

The probability of $x\leftrightarrow y$ tends to $G(x,y)\ge c A\exp(-C D/R)$ by (N10) and I2. Divide and sum the minimum of one and the resulting exponential estimate. This gives (BR3). All marked component assertions can be passed from free boxes with fixed $x,y,t$. A component reaching a distant boundary has mass going to zero by (F7). For any particular finite component its weight uses a ratio of partition functions with finitely many sites deleted, which converges by local moment convergence. Indeed the ratio is an expectation of the exponential of the negative of the removed interactions in the full law, with the fair-spin normalization. The same holds for two currents, and independently adding a vacuum and conditioning on $T$ is justified by first keeping $T$ in a fixed box.

## BR2. Adding a vacuum

Given $T$, the exterior of the single current is a vacuum on $F-T$ where $F$ denotes the original graph. Add an independent vacuum on $F$. Write $C_{xy}$ for the resulting marked component. For $z$ off $T$,
\[
 \Pr(z\in C_{xy}\mid T)\le
       \Pr_F^{0,0}(z\leftrightarrow T)
             \le m_F(z\mid T)^2 .                                    \tag{BR5}
\]
Indeed the first event is that $z$ reaches $T$ in the two vacua on the different graphs. Apply the miss comparison (F5), then [G4](ghost.md). For $d=\operatorname{dist}(z,T)\ge R$ the pin mean is at most
$C\sqrt A e^{-c d/R}$. At bounded $d/R$ condition on the shell about $z$ of radius $\lfloor R/4\rfloor$ and apply (A2). For larger $d/R$ also use [R5](response.md) to compare this shell law, given the pin, to its zero-field law. The unpinned mean is zero. Consequently the expected number of sites of $C_{xy}$ at distance at least $R$ from $T$ is at most $C U\mathbb E L_T$, by summing the exponential over translates about all cells hit by $T$.

Near $T$ there may be no useful pointwise bound given $T$. Instead for a cell $B$ let $W_B=|B\cap C_{xy}|$. In cells at distance at least $2R$ from both endpoints, (F1) gives
\[
 \begin{aligned}
 \mathbb E W_B^2 &\le
   \frac{2}{G(x,y)}\sum_{u,v\in B}G(x,u)G(u,v)G(v,y)
                 \le C U\,\mathbb E W_B .
 \end{aligned}
\]
Use (N9) to replace $G(v,y)$ by at most $C G(u,y)$, the row sum bound and the first visit identity in (F1). In the bounded number of other cells $\sum_B\mathbb E W_B\le C U$ by the same first identity, (N9) at the far endpoint and the local row sum. Write $H=\mathbb E |C_{xy}|=\sum_z G(x,z)G(z,y)/G(x,y)$, finite by exponential decay for fixed $t>0$. At most $C L_T$ cells are within $R$ of $T$. For the contribution in them use Cauchy–Schwarz jointly in the sample and the cell index. Together with (BR5),
\[
               H\le C U\mathbb E L_T + C\sqrt{U H\,\mathbb E L_T}.
\]
This proves the upper bound of (BR2). For the reverse, take every integer radius between $D/3$ and $2D/3$ about $x$. By (N11) and (N9), summing $G(x,z)G(z,y)$ on the layer gives at least $c R^2 A G(x,y)$ since each representative has at least $c R^2$ sites in its rectangle. Add over the layers.

## BR3. How many bonds may be affected by deleting the component

Write $N_k$ for the number of sites within distance $k$ of $C_{xy}$. We have
\[
 \mathbb E N_k\le C\frac DR
 \begin{cases}
        U/g_k,&1\le k\le R,\\
        k^3,& k\ge R .
 \end{cases}                                                         \tag{BR6}
\]
Use at first $k\le a_0R$ for a sufficiently small fixed $a_0$. Put $P=Q_k(z)$ and $m_a=m_F(a\mid P)$. In the infinite disordered model
\[
      G(x,y)\Pr^{xy,0}(C_{xy}\cap P\ne\varnothing)\le m_x m_y .         \tag{BR7}
\]
In fact in finite volume use (F3) with $H_0(\Sigma)=e^{h\cdot\Sigma}/\Phi(h)^2$, where the field $h$ equals a large positive constant on $P$ and is zero elsewhere. The left side of (F3) is the truncated spin pair with the field present. On the right the factor is $(\Phi_{F-C_{xy}}(h)/\Phi_F(h))^2\le1$ by Griffiths, and tends to zero whenever the component intersects $P$. At infinite field the truncated pair is at least $G(x,y)-m_x m_y$ by (K1). This proves (BR7) and passes by exhaustion.

When $\|x-z\|_\infty\ge C_0 k$, $m_x\le C G(x,z)/\sqrt{g_k}$. At distance at least $R$ use (W7). At distance between $C_0 k$ and $R$ use the critical single-site bound in (G5) followed by I2. Use the same bounds at $y$. Sum (BR7) over $z$ outside the two exceptional regions and apply the first line of (BR2). The exceptional regions cost at most $C k^3$, allowed by (A1). This proves (BR6) in the first range. At larger $k$ cover a cube of radius $k$ by $O((k/R)^3)$ translates of $Q_{\lfloor a_0R\rfloor}$ with the constant depending on $a_0$. The neighbourhood of any set is its sum with the cube, so the same covering estimate applies to neighbourhood cardinalities. This completes (BR6).

## BR4. A bound on the variance lost on deletion

For a finite edge set $I$ write, in a free graph $F$,
\[
 V_I(F)=\beta\sum_{b\in I}\langle B_b\rangle_F+
              \beta^2\sum_{b,c\in I}\operatorname{Cov}_F(B_b,B_c).
\]
A term requiring an absent vertex is zero. In a finite graph this is the variance of the total multiplicity on $I$ in one vacuum. Indeed replace $\beta$ by $\beta e^s$ on $I$ and differentiate $\log Z$ twice at $s=0$ using currents, then spins. In the full infinite lattice $F$ we will show
\[
   \mathbb E^{xy,0}\big[V_I(F)-V_I(F-C_{xy})\big]
                     \le C (D/R) v_R^2                                \tag{BR8}
\]
uniformly in $I$. It is essential to subtract the variances before estimating the near pairs of bonds.

First take a fixed finite deletion set $S$. For $b$ based at $z$, let $k$ be the largest dyadic integer at most $1+\operatorname{dist}(z,S)$. For $k\le R$ the loss in the row indexed by $b$, including its single mean term, is at most
\[
                         C\sum_{k\le l\le R} l^3 d_l^2,                \tag{BR9}
\]
summed on dyadic scales. Here are details. For $k$ above a fixed constant the laws have identical internal interactions in $Q_{k/2}(z)$. For $c$ within distance $k/8$ of $z$ (of its base point), condition on the shell of this cube. Both conditional laws are identical given that shell. The sum of the absolute differences of the averages of the conditional covariances is at most $C v_k d_k$ by (A2), integrating against the product of the two shell laws. Each conditional mean has oscillation at most $C d_k$ using a smaller conditioning cube, so the two covariances of conditional means together cost $C k^3 d_k^2$ after summation. The single mean loss is at most $C d_k\le C' v_k d_k$. The same bounds at bounded $k$ follow from boundedness, even if a bond was removed. For all farther $c$ we need only the original covariance, since the other one is nonnegative. Sum (R6) of [response.md](response.md) over their dyadic distances. The part above $R$ is at most $C R^3d_R^2$, which proves (BR9).


For $k>R$ the corresponding row bound is
\[
                        C R^3 d_R^2 e^{-c_1 k/R}.                    \tag{BR10}
\]
For $k$ within a fixed multiple of $R$ apply the preceding argument at scale $R$. For $k/R$ large the full and deleted laws on $Q_{k/4}(z)$ have total variation distance at most $C e^{-c_2 k/R}$. To verify this version of (R5), the relevant cross ratio is for assignments on $Q_{k/4}$ and $\partial Q_{k/2}$ in the full graph. Its extreme bound uses the probability of a connection after wiring these two sets separately. A path must cross the annulus, so the proof of (R5) applies, starting for instance in cells meeting the layer of radius $3k/8$. Up to the first reach of radius $7k/16$ or $5k/16$ it must visit at least $c k/(mR)$ cells with enlarged cubes avoiding both wired sets. The number of starting cells is polynomial in $k/R$, absorbed in the exponential. Hence the same exponential bound for the ratio error follows. Given the outer assignments the internal Gibbs laws are the same with or without the deletion. Taking mixtures gives the total variation bound.

For $c$ within $R/8$ use the near calculation for (BR9) with shell at $R/2$. Couple the two shell laws to disagree only with probability at most the total variation bound. The conditional covariance difference summed in (A2) vanishes on agreement. For the covariance of conditional means use the formula with two independent shell assignments, half the mean of the product of the two differences. The product has absolute value at most $C d_R^2$ and the two versions agree if both coupled draws agree. Thus this part, including the single mean, now costs at most $C R^3d_R^2 e^{-c_2 k/R}$. For $c$ at distance between $R/8$ and $k/8$ use disjoint cubes of radius $\lfloor R/64\rfloor$ about the bases of $b,c$, with conditionally independent interiors. The same coupling applied to the **joint** shell laws gives an error $C d_R^2 e^{-c_2 k/R}$ per bond. The factor $(k/R)^3$ from counting can be absorbed in the exponential. For $c$ farther away sum (R6) in the original law as before, now starting at $k/8$. This proves (BR10).

Apply these bounds with $S=C_{xy}$. Each scale $k$ has at most $3N_{2k}$ base-oriented bonds. Above $R$, (BR6) and (BR10) give a total of order at most $(D/R)R^6 d_R^2$. At and below $R$, after interchanging the two dyadic sums, (BR6) and (BR9) give at most
\[
 C\frac DR\, U\sum_{l\le R}l^3d_l^2\sum_{k\le l}\frac1{g_k}
 \le C'\frac DR\sum_{l\le R}
          v_R^2(l/R)^{2\ell-3+q_-}
 \le C''\frac DR\,v_R^2 .
\]
Here the inner sum is at most $C/g_l$ by (A1), and $2\ell-3+q_->0$ already for $q_-=1$. This proves (BR8), including the case where $\sum_l l^3d_l^2$ is bounded.

## BR5. Conditional variance and the rate

In a finite free graph $F$ change $\beta$ to $\beta e^s$ only on $I$. The logarithm of the spin pair is the logarithm of the total weight on current pairs with sources $xy,\varnothing$ minus twice the logarithm of the vacuum weight. Thus at zero,
\[
 \begin{aligned}
 \partial_s^2\log G_F(x,y)
  &=\operatorname{Var}^{xy,0}\!\Big(\sum_{b\in I}(n_b+n_b')\Big)
       -2 V_I(F)\\
  &\ge 2\mathbb E^{xy,0} V_I(F-C_{xy})-2 V_I(F).                       \tag{BR11}
 \end{aligned}
\]
Reveal the component and all counts on it. The two exterior currents are independent vacua and edges on the cut are vacant. Dropping the variance of the conditional mean gives the inequality.

First exhaust at fixed finite $I$. There is convergence on the right by the component tightness already explained, boundedness of the row sums at fixed $I$ and free limits at any fixed deletion. The derivatives on the left are combinations of spin moments with finitely many marks. Then increase $I$ to all edges, using (BR8) on the right. To justify the left side, for fixed $x,y$ one may differentiate twice in the homogeneous coupling by summing the first two derivatives in the individual edges. Indeed the second derivative of the pair is a sum of third cumulants of $\sigma_x\sigma_y,B_b,B_c$. For diameter $n\gg D+R$ one of the three groups is separated from both others by at least $c n$. Subtract the three means and apply (R5) to that group and the union of the other two, using a cube centred on the isolated group. For $\sigma_x\sigma_y$ one can use the version just proved with a larger inner cube and the same annulus argument, taking $n\gg D+R$. The estimates also hold on free boxes by exactly the same wiring proof. Hence the tails are bounded by a polynomial times an exponential, uniformly on a sufficiently small compact coupling interval about each disordered $\beta$ in question, where $R$ stays comparable to its value at $\beta$. First derivatives satisfy the analogous bound. Integration and local convergence, as in R4, give the claimed differentiation, and taking the log is legitimate by positivity. This proves the second assertion of (BR2).


For $|s|\le1/2$ let
\[
 \beta_s=\beta e^{-st/\beta},\qquad t_s=\beta_c-\beta_s,\qquad
     f_{t,x}(s)=\frac{\log G_{\beta_s}(x)-\log G_\beta(x)}
                         {|x|\mu(t)} .
\]
Then $t_s/t=1+s+O(t)$ uniformly. The radii $R(t_s)$ are comparable to $R(t)$ by (A1) and the first crossing, and $v_{R(t_s)}\asymp 1/t$. Thus $f_{t,x}''(s)\ge-C$ by (BR2) for $|x|\mu(t)$ sufficiently large, with an absolute constant independent of the direction. Moreover
\[
        f_{t,x}(s)\ \longrightarrow\ 1-(1+s)^\nu
       \quad (t\downarrow0,\ |x|\mu(t)\to\infty).
\]
This uses (N8), regular variation of $\mu$ by [the scaling supplement](scaling/README.md), and bounded log ratio of $g_{R(t_s)}$ to $g_R$. Monotonicity of $\mu$ permits the $o(1)$ in the scale ratio. For any fixed $0<h<1/2$ the derivative at zero lies between
\[
 \frac{f_{t,x}(0)-f_{t,x}(-h)}{h}-Ch/2,\qquad
 \frac{f_{t,x}(h)-f_{t,x}(0)}{h}+Ch/2 .
\]
Take the joint limit and then let $h\downarrow0$. Since $\partial_s\beta_s|_0=-t$, this proves the second assertion of (BR1).

For the first, take $x=\lfloor n v\rfloor$ with $|v|=1$ fixed and send $n\to\infty$ first at fixed $t$. The function
\[
     \frac{\rho(t,v)-\rho(t_s,v)}{\mu(t)}+\tfrac C2 s^2
\]
is convex as a pointwise limit of convex functions. Both one-sided derivatives exist and satisfy the same secant bounds. By (N8) the uncorrected functions converge for each $s$ to $1-(1+s)^\nu$ uniformly in $v$ as $t\downarrow0$. The same squeeze proves the convergence for both derivatives, with $\mu(t)/\rho(t,v)\to1$ uniformly. Composing with $s\mapsto t_s$ has derivative $t$ at zero. This finishes (BR1).

**Computer-assisted (certified for finite examples).** [bridges.py](tests/bridges.py), [output](tests/bridges.txt), checks the exact conditional FK completion for every edge configuration, (BR5), (BR7), the first equality in (BR2) and (BR11) for every nonempty choice of $I$ and all distinct marks of two small graphs. In (BR11) after dividing by $\beta$ the expression to check is affine in $\beta$ with rational coefficients at $e^\beta=5/4$. It is checked at both ends of a rational enclosure obtained by the positive series for $2\operatorname{arctanh}(1/9)$ with a geometric tail. This is a check of finite identities and one-sided inequalities only.

