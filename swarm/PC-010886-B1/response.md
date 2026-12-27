# Bond correlations, specific heat and susceptibility derivatives

**Proved with the extra checked input (A7).** Let $T>0$ be small and $R=R(T)$ the dyadic radius of [I1](field.md). Write
\[
 \mathcal S(R)=\sum_{\substack{1\le r\le R\\r\text{ dyadic}}} r^3 d_r^2 .
\]
Put $u(\beta)=\langle B_0\rangle_\beta$ for one fixed unit bond, with the plus state on the ordered side. In the disordered phase the derivative $u'$ is the specific heat up to a conventional factor ($3\beta^2$ for the physical specific heat per site). Write $\chi_q(\beta)=\sum_x \|x\|_\infty^q G_\beta(x)$ here only, for fixed $q\ge0$, taking $0^0=1$. Then
\[
 \begin{split}
 u'(\beta_c-T)&\asymp\mathcal S(R),\\
 |u(\beta_c\pm T)-u(\beta_c)|&\asymp T\mathcal S(R),\\
 \chi_q(\beta_c-T)&\asymp_q R^q U_R,\qquad
 \chi_q'(\beta_c-T)\asymp_q R^q U_R/T .
 \end{split}\tag{R1}
\]
In particular $u'(\beta_c-T)=T^{-\alpha+o(1)}$, with $\alpha=\max(2-3/Y,0)$, and the energy increments on both sides are $T^{1-\alpha+o(1)}$. The formula retains the susceptibility sum even at $2Y=3$. We give a spatial estimate which also bounds the **relative error** in replacing a short-distance covariance by its critical value.

The closest prior claim is [Goel, Theorem 1.1](https://hexagonmath.org/pdf/2612.04100v2) on the specific heat and energy increments, including the ordered-phase specific heat, and on bond covariances up to $T^{-\nu+\epsilon}$. The present comparison is to the same lattice sum at the first crossing and uses that the input to [periodic cooling](cooling.md) is stable for inhomogeneous couplings. It also gives a scale for the derivative of $\chi$, without differentiating an estimate of its order of magnitude.

## R1. An interior estimate for even observables

Take any array of couplings within $\eta_0/v_R$ of $\beta_c$ and work without a magnetic field. The hypothesis is needed only in the cubes specified in the argument. The law may have arbitrary boundary conditions beyond them. Let the following marked objects have positions at pairwise distances between $c_* r$ and $C_* r$ for fixed positive constants. For a bond use its initial point in positive coordinate orientation. Take $r$ large enough for the objects to be disjoint. Consider any of the entries below.
\[
 \begin{array}{c|c|c}
 \text{objects}&F\text{ (statistic)}&\lambda_r\text{ (unit)}\\ \hline
 m\text{ spins, }m\text{ even and fixed}
   &\langle \prod_{i=1}^m \sigma_{x_i}\rangle &g_r^{m/2}\\
 b,b'\text{ bonds}&\operatorname{Cov}(B_b,B_{b'})&d_r^2\\
 x,y\text{ spins and }b\text{ bond}&
       \operatorname{Cov}(\sigma_x\sigma_y,B_b)&g_r d_r
 \end{array}
\]
For $r\le cR$ with the chart of radius $R$ about the first mark available, one has
\[
                   |F-F_c|\le C\lambda_r (r/R)^k .\tag{R2}
\]
Here $F_c$ is the infinite critical statistic and $1<k<\ell$ is as in the [certificate for (A2) and (A7)](cert/README.md). The constants may depend on the separation constants and the number of marks. For the last two rows (E1) gives $F_c\asymp\lambda_r$, hence comparability throughout a fixed fraction of the window. For the first row use Wick and Griffiths with the spin powers and axial comparison.

We give the proof. First fix the interactions. For $a$ a sufficiently large fixed multiple of $r$ enclosing all marks, take an outer radius $j$ with $Ba\le j\le R$ as in (A7). Conditional on an arbitrary assignment on the outer shell, the mean of any even observable inside equals its mean conditional on the orbit of that assignment in the free cube, since reversing the assignment globally reverses all interior spins. Conditional on the inner shell its value in expectation is a function of the inner orbit alone. Thus (A7) shows that if this function is bounded in absolute value by $H$, its expectation with any two exterior laws differs by at most $2B(a/j)^k H$. Indeed each conditional inner-orbit probability differs from its free marginal by at most $B(a/j)^k$ times the marginal.

Use a separate small cube of radius comparable with $r$ about each object strictly inside the inner shell. Conditional on the complement of their strict interiors the objects are independent. By (A2), spin means are bounded by $C\sqrt{g_r}$, and any bond mean after subtracting any one reference mean for its small cube is bounded by $C d_r$. This includes a reference which is a mixture of conditional means with the same internal couplings. Thus the inner-shell bound for an even product of spins and centred bonds is the product of these factors. For the covariance rows one applies this to the two factors separately and their product, first subtracting the chosen reference from each bond. This proves an exterior error at most $C\lambda_r(r/j)^k$ for the statistic. It also applies directly to expectations of the centred products
\[
       (X-\langle X\rangle)(Y-\langle Y\rangle)
\]
with $(X,Y)=(B_b,B_{b'})$ or $(\sigma_x\sigma_y,B_b)$, where the subtracted means are held fixed and come from the current law.

## R2. Interpolation

For the comparison to the critical law, it suffices to alter only bonds in $Q_{\lfloor R/2\rfloor}$, about the first mark, leaving the exterior critical. Work initially in a large finite unpinned graph with ordinary critical interactions elsewhere. At the end use the exterior estimate with $j=\lfloor R/2\rfloor$ to recover the desired law and pass to the free exhaustion for the critical reference. The derivative of a spin product expectation with respect to $J_e$ is the covariance with $B_e$. The derivative of a covariance is the third cumulant
\[
 \partial_{J_e}\operatorname{Cov}(X,Y)
    =\operatorname{Cov}\big((X-\langle X\rangle)(Y-\langle Y\rangle),B_e\big). \tag{R3}
\]
Write $T_0$ for the inside observable on the right or for the spin product in the first row. We bound the sum of absolute values of the derivatives.

**Far bonds.** At distance comparable with $l\gg r$ condition on the exteriors of two disjoint cubes of radii comparable to $l$, one enclosing the original marks and one about $e$. Take the minimum ratio $l/r$ large enough for (A7) in the first cube and use radii less than $R$. By the preceding exterior estimate the conditional means have oscillations bounded by $C\lambda_r(r/l)^k$ and $C d_l$. The two conditional variables are independent, giving a covariance bounded by the product of these oscillations. Summing over dyadic groups gives at most
\[
              C\lambda_r \sum_{l\lesssim R}(r/l)^k v_l
                 \le C'\lambda_r (r/R)^k v_R . \tag{R4}
\]
This uses $k<\ell$ in (A1).

**Bonds within a fixed multiple of $r$.** At distance at least a small fixed fraction of $r$ from all objects, use disjoint cubes and (A2) at scale comparable to $r$. Centre $B_e$ as well as the original bond variables in (R3). Each summand costs at most $C\lambda_r d_r$, so the total costs $C\lambda_r v_r$.

If $e$ is close to a spin, group by dyadic distance $l$ to it, counting distance plus one. Use disjoint cubes of radii comparable to $l$ about that spin and $e$, and comparable to $r$ about the other objects. The resulting bound per bond is
\[
                 C\lambda_r\sqrt{g_l/g_r}\,d_l .
\]
For the last row this follows also by expanding the subtraction of the spin-pair mean, whose magnitude is at most $C g_r$. At bounded $l$ use the absolute bound two on the entire possibly overlapping spin and centred bond, conditioning only at the other objects. As in (C4), $\sum_{l\lesssim r}\sqrt{g_l/g_r}\,v_l\le C v_r$.

It remains to handle $e$ close to an original bond, say $Y=B_b$. Take a cube of radius $j_0$ comparable to $r$ about that bond disjoint from the small cubes for $X$. Include in this case all $e$ within a sufficiently small fixed fraction of $r$ of $b$, so they are inside the half cube. Condition on the complement of the strict interiors. Use bars for conditional means and a subscript $0$ for subtraction of the unconditional mean. By conditional independence the expression in (R3) is
\[
       \mathbb E\big[(\overline{X}_0)
          \big(\operatorname{Cov}^{\rm cond}(Y,B_e)
                         +\overline{Y}_0\,\overline{B_e}_0\big)\big].
\]
Here $|\overline{X}_0|\le C\lambda_r/d_r$. In the first term one may subtract a fixed reference conditional covariance for each $e$ since $\mathbb E\overline{X}_0=0$. The sum of the absolute differences is at most $C d_{j_0} v_{j_0}$ by the last line of (A2). In the second term the two centred means are each bounded by $C d_r$ by smaller conditioning cubes. Thus the total is at most $C\lambda_r v_r$, including the derivative in the original bond itself.

These near terms fit in (R4) by (A1). Interpolate along a line segment of changes of size at most $\eta_0/v_R$ in each bond. Together with the exterior comparison this proves (R2). In contrast with estimating the two derivatives of bond means separately, the calculation uses a sum of oscillations. This is needed even when the specific heat has a finite analytic contribution.


## R3. Disordered mixing between sets

At $\beta_c-T$ in zero field, for $V\subset Q_R(x)$ and $D$ outside $Q_l(x)$ with $l\ge C_0 R$, the joint probability of any two events on the respective sets divided by the product of the two probabilities differs from one by at most
\[
                              C e^{-c l/R}. \tag{R5}
\]
Only positive denominators are considered. We need this for finite sets. The proof uses (T2) of [clusters.md](clusters.md) and the extremal-ratio argument of [Goel, magnetic paper §3.3](https://hexagonmath.org/pdf/2612.03270v3).

In a finite free exhaustion contract $V,D$ separately to vertices. The probability $g$ of their connection is at most $C e^{-c l/R}$. Indeed we can wire the full inner cube and the full exterior to increase this probability. A connection requires a path through the intervening annulus made of ordinary open edges. Use the $mR$-cubes of T2 with $m$ fixed there. Start a connected list of visited cubes at a cube meeting $Q_R(x)$, following the path until it reaches distance $l/2$. There are a bounded number of starting cubes. A connected subset of order $l/(mR)$ is needed before the path can reach that distance. Apart from a bounded number near $x$, each of these cubes must have the crossing in (T2), and their enlarged regions avoid the two contracted sets for $l/R$ large. The disjoint selection and the count in T2 apply unchanged, proving the claim. This use of wiring permits arbitrary identifications outside each selected region.

For assignments $\sigma,\tau$ on the two sets write $p(\sigma,\tau)$ for their joint mass. For $\tau\ge\tau'$ the ratio $p(\sigma,\tau)/p(\sigma,\tau')$ is increasing in $\sigma$. To see this flip the changed sites of $\tau'$ one at a time and use that each conditional plus odds increases in the other fixed spins by spin monotonicity. The range of the logarithm of this ratio is thus bounded by the log cross ratio at the two extreme assignments on each set, using the same argument on the other set. That cross ratio is $((1+g)/(1-g))^2$ by conditioning both sets to be internally constant, that is, contracting each one without prescribing its sign. For incomparable assignments compare both to plus. Every absolute log cross ratio is thus at most $4\log((1+g)/(1-g))$. Apply the corresponding multiplicative bounds to $p(\sigma,\tau)p(\sigma',\tau')$ and sum over $\sigma',\tau'$. This proves (R5) first for assignments, then for events by summation and passage to the limit. Empty sets are trivial. It follows in particular that a covariance of bounded functions on the two sets is bounded by (R5) times the product of their oscillations, by subtracting constants.

## R4. Two derivatives in the disordered model

Let $e$ be a bond at distance $n$ from a fixed bond $b$, taking distances of initial points and $n\ge1$. For $r=n\wedge R$,
\[
          0\le \operatorname{Cov}(B_b,B_e)
                         \le C d_r^2 e^{-c n/R}. \tag{R6}
\]
For $n\le C_0' R$ this follows by conditioning on disjoint small cubes, using (A2) and changing constants at bounded distances. For larger $n$ their conditional means are functions on two distant shells with oscillations at most $C d_R$. Apply (R5). Positivity is by Griffiths. The matching lower bound $c d_n^2$ for large $n\le c' R$ follows by (R2) and (E1).

In zero field below $\beta_c$ we can differentiate $u$ and $\chi_q$ by summing covariances with all bonds. Here is a justification applicable to both. In free boxes the derivatives are the stated finite sums. By (F1) each spin-pair covariance with $B_e$ is bounded by
\[
 G_\beta(x,a) G_\beta(y,b')+G_\beta(x,b')G_\beta(y,a),
                 \qquad e=\{a,b'\}.
\]
On compact subintervals below $\beta_c$ use the upper endpoint and exponential decay [Duminil-Copin and Tassion, Theorem 2.1](https://arxiv.org/pdf/1502.03050). This majorant is summable also over $y$ with any fixed polynomial weight for fixed $x$. The infinite-volume local moments are continuous there, since any limit along converging couplings satisfies the same finite-set Gibbs specifications and the state is unique. Integrate the finite derivative identities and pass to the limit by dominated convergence. The continuous limiting sums give the derivatives.

For $u'$ sum (R6) and the lower bound over annuli. The upper tail beyond $R$ is at most $C R^3d_R^2$. For the lower bound, omitting the finitely many dyadic scales between $c'R$ and $R$ loses at most a constant factor by (A1). The finitely many bounded scales may be absorbed in a fixed larger annulus. This proves the first assertion of (R1). For $\chi_q$ itself use the estimate at scale $cR$ in I2 and (I5) above that scale. We describe the derivative estimate in detail.

Consider $x=0,y$ and the initial point of $e$. Let $n$ be a dyadic scale for their diameter and $s$ a dyadic scale for the closest pair distance, using distances plus one. Put $r=n\wedge R$, $a=s\wedge R$. Then
\[
 0\le\operatorname{Cov}(\sigma_x\sigma_y,B_e)
  \le C e^{-c n/R}
 \begin{cases}
     g_a d_r, &\text{if the two spins are closest},\\
     \sqrt{g_a g_r}\,d_a, &\text{if a spin and the bond are closest}.
 \end{cases} \tag{R7}
\]
The isolated mark has distance at least a fixed fraction of $n$ from both others, up to bounded rounding. Take disjoint small cubes at the two scales $a,r$ and bound means and oscillations as before. When the isolated mark is the bond, the product of the two conditional spin means is bounded by $C g_a$ and the bond mean has oscillation at most $C d_r$. For $n\gg R$ use (R5) between the bond cube and both other cubes as one set. When the isolated mark is a spin, write the covariance as the expectation of that spin times the product of the other spin and the centred bond. The latter product after conditioning costs $C\sqrt{g_a}d_a$. The isolated spin has mean zero, so (R5) applies again. At bounded $s$ we may keep both nearby observables as ordinary bounded variables instead of conditioning on small cubes. At bounded $n$ use the trivial bound.

There are at most $C n^3s^3$ choices of $y,e$ at these scales. The sum of $s^3$ times the cases in (R7), without the exponential, over $s\lesssim n$ is at most $C n^3 g_r d_r$. Up to $r$ this follows from (A1) and $\ell>q_+/2$ as in (C4). Above $R$ sum $s^3$ geometrically. Thus
\[
 \chi_q'(\beta_c-T)
     \le C_q\sum_{n\ {\rm dyadic}}e^{-c n/R} n^{6+q}g_{n\wedge R}d_{n\wedge R}
        \le C'_q R^q U_R v_R.
\]
Here $U_n v_n$ grows at least as a fixed positive relative power by (A1). For a lower bound take two disjoint cubes of side comparable to $cR$, separated from each other and zero by distances comparable to $cR$, with $c$ small and fixed. Take $y$ in one and $e$ in the other. By (R2) and (E1) every term before weighting is at least $c_1 g_R d_R$. This proves the derivative claim since $T v_R$ is bounded above and below.

## R5. Energy increments on the two sides

For an upper bound in absolute value vary only the interactions in $Q_{\lfloor R/2\rfloor}$ about $b$, starting at criticality, in a large finite graph. At every intermediate point each covariance of $B_b$ with a bond being varied is at most $C d_{1+n}^2$ in absolute value at separation $n$, by disjoint conditioning and (A2) as in the short-distance part of (R6). The derivative therefore costs at most $C\mathcal S(R)$. Any difference between the final exterior law and the homogeneous one with the desired boundary costs at most $C d_R$ in the mean by (A2). This is at most $C' T\mathcal S(R)$ by $T v_R\ge\epsilon$. Take the critical limit to get the upper bound.

For a lower bound work on a large finite box varying all interactions from criticality, with plus boundary on the ordered side and free on the disordered side. All derivatives of the central energy in these interactions are nonnegative, including in the positive boundary fields by the ghost representation. Keep only distances from a large fixed constant up to $cR$. For all intermediate couplings the lower bound from (R2), (E1) holds uniformly in those boxes, so their sum gives a derivative at least $c'\mathcal S(R)$. Integrate and pass to the limit using critical uniqueness. This proves (R1).

By (X2) the terms of $\mathcal S(R)$ have logarithmic exponent $2Y-3$. For $2Y>3$ relative growth gives $\mathcal S(R)\asymp R^3 d_R^2$ and for $2Y<3$ it is bounded. At $2Y=3$ summing the bounds by any arbitrarily small positive power gives $\log\mathcal S(R)=o(\log R)$. Since $T=R^{-Y+o(1)}$, these are the claimed exponents in every case.

**Computer-assisted (certified for the finite cases).** The [conditional tests](tests/joint.py), [output](tests/joint.txt), check (R3), the decomposition for two nearby bonds, conditioning by sign orbits and all the cross ratios on two graphs. The displayed decimals are **numerical**.

