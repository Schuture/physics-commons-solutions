# Quantitative packing estimates, I. Static fields and local information

**Proved.** These estimates will give polynomial rates for the physical packings, including [identical rigid balls](tetrahedra.md). The next part gives the [Maxwell estimate and the complete quantitative construction](power-packing.md). Numerical tests of the kernels, cancellation, locality and constants are in [power_static.py](../code/power_static.py) and [its output](../data/power_static.log).

We use one notation for the models of [Theorem P](packing-poisson.md), [Theorem R](radii.md) and [Theorem T](tetrahedra.md). The names P, R, T without operator arguments denote the models. The parameters $m\ge3$, $S=10^4m$, $R=4mS$ are as in Theorem P, and in model R the rational $\xi\in(0,1]$ is fixed. All microscopic lengths in this part are relative to the parent pitch, set to one. Define
$$
 v_*=\begin{cases}1/96&{\rm P},\\ \xi/256&{\rm R},\\10^{-9}&{\rm T},\end{cases}
 \qquad
 b_*=\frac{2^{-16m}v_*^m}{60R^3[16(2mS)^3]^{m-1}} .
$$
Let $D_0$ be the largest power of two at most
$\min(\delta,2^{-40},2^{-m-10}b_*)$.
Set
$$
 D=D_0/6,\qquad \beta=1\ \text{in P and R},\qquad
 \beta=10^{-50}D_0^2\ \text{in T}.                                  \tag{Q1}
$$
This is an alternative small-contrast choice, dispensing with the interpolation nodes of (P7). For every fixed $m$ and fixed $\xi$ where used, $D$ is between $\delta/12$ and $\delta/6$ at all sufficiently small allowances. Above the explicit smallness threshold it can be much smaller than the allowance. The original results also give a way to retain comparable contrasts there.

## 1. Auxiliary laws at a finite stage

For defining effective scalars only, stop the homogeneous Poisson parent construction of (P2) at any stage $n\ge0$. Use a retained anchor only if each of its $m$ targets has a parent within two, then assign the nearest. Ignore other anchors. Use exactly (P3) for P and R and (T1) for T, now allowing a common **bias** $s\in[-1,1]$ in place of a sign. These are probability laws with the same proper marginals. For every $s$ this is a stationary isotropic material $e=1+D B$, $0\le B\le1$. We use $B$ also for multiplication by the indicator or weighted indicator at the origin. Use the whole independent marked Poisson input space for all biases, with extra independent uniforms attached from the beginning. The group sample can be obtained by first choosing the plus law with probability $(1+s)/2$ and the minus law otherwise. All selection rules commute with translations and rotations in law.

Let $c_s$ be the effective scalar as in (24). It depends also on $n$ and the other parameters. In this section all bounds hold uniformly in the stopping stage. The space and convergence arguments of [Theorem P, Sections 3–4 and 9](packing-poisson.md) apply to this input. In particular $1\le c_s\le1+D$ and $c_s$ is computable to arbitrary absolute accuracy at each rational $s$. To recall why, the primal and dual upper tests on a cube (21), in expectation, are bounded below by $c_s$ and $1/c_s$ respectively in any unit direction, and approach those values from above. Finite families of piecewise polynomial trials admit arbitrarily accurate one-sided integral bounds by clipping the input Poisson counts, then doing outward box integration. Here there are only finitely many stages, and the additional distance cutoff at two has a null boundary by the continuous locations. The two bounds enclose the desired number. Their convergence supplies a terminating precision test. Also $c_s$ is continuous on the entire interval. For any sequence of biases tending to a fixed bias the coupled material at zero converges almost surely, as the point is affected by at most one threshold uniform. The expectation at every fixed trial gradient and curl therefore converges by dominated convergence. Taking infima gives upper semicontinuity for both $c_s$ and $1/c_s$.

We will prove
$$
                       c_+-c_-\ \ge\ \tfrac12 b_*(D\beta^3)^m .       \tag{Q2}
$$
Here the subscripts mean the two extreme biases. For all three models the coefficients below order $m$ in (P4) agree. The proof using (P5)–(P6) gives a lower bound $b_* \beta^{3m}$ for the order-$m$ difference, with $\beta$ held fixed while expanding. Indeed there is only one change to the leading-order argument in P, R or T. Conditional on the anchor and its direction, it suffices in the very first layer to have one proposal within $1/16$ of each target with no other within $1+1/16$. These events use disjoint inputs, each with probability at least $2^{-16}$ by (P2). They ensure that the anchor is usable. Thus its intensity contribution is at least $2^{-16m}/(20R^3)$. The volume factors and signs from the three earlier proofs are unchanged. Their product per visit is bounded below by $v_*\beta^3$ before the trace and distance estimate.

For P and R, the remaining absolute difference at order $j$ is bounded by two using (P4). In T the order-$m$ coefficient is exceptionally small because the particles are exceptionally small. An unweighted tail estimate of this kind would lose the asserted power. We prove a better estimate next.

## 2. A projection with a finite spatial kernel

Use the stationary orthogonal projection $P$ onto gradients as in (P4). It commutes with translations because the gradient space and its orthogonal complement are invariant. Denote by $T_r$ averaging translations over the Euclidean ball of radius $r$, with normalized Lebesgue measure $\nu_r$. The averaging is a self-adjoint contraction by symmetry and unitarity. Write
$$
      P=P_r^{\rm near}+P_r^{\rm far},\qquad
      P_r^{\rm near}=P(I-T_r^2),\qquad P_r^{\rm far}=P T_r^2.           \tag{Q3}
$$
Both are contractions, since $0\le T_r^2\le I$ and $P$ commutes with $T_r$.

The near part is a strong limit of convolutions with smooth kernels supported within $2r+\epsilon$ for arbitrarily small $\epsilon>0$. The following details include the potential bounds we use later. Let
$$
 N(x)=(4\pi |x|)^{-1},\qquad G_r=N*(\delta_0-\nu_r*\nu_r).
$$
This distribution is zero outside radius $2r$ by the harmonic mean value identity applied twice. The first derivative is integrable, with $\|\nabla G_r\|_1\le 6r$. Indeed on that ball the first term costs $2r$ by integrating $1/(4\pi|x|^2)$, and the shifted first derivatives of $N$ in the second term cost at most $4r$ each in the same norm. Moreover $-\Delta G_r=\delta_0-\nu_r*\nu_r$ by the Newton identity (integrate on a punctured ball to obtain the delta). Convolution against $-\nabla\nabla^T G_r$ on smooth stationary variables is exactly $P_r^{\rm near}$. It kills stationary curls and constants, and on gradients gives $I-T_r^2$ by the Laplacian formula. Integration by parts justifies both statements using the compactly supported first derivative. To make this bounded-operator assertion precise, first convolve also with a smooth approximate identity supported within $\epsilon$. The two bounded operators agree on the dense sum of constants, smooth gradients and smooth curls from the proof of (24). Removing the smoothing gives strong convergence.

In particular for $u$ in the stationary gradient space, $(I-T_r^2)u$ is the gradient of $-\sum_j(\partial_j G_r)*u_j$. For $u$ in the stationary curl space it is the curl of $\operatorname{curl}(G_r*u)$, by $\operatorname{curl}\operatorname{curl}=\nabla\operatorname{div}-\Delta$. The potentials have $L^2$ norm at most $12r\|u\|_2$ by integration against the first derivative. These are mean-square identities for the indicated derivatives, proved by smoothing as above. Ordinary spatial versions hold locally almost surely, by smoothing the fields along translation orbits and using Fubini and convergence in $L^2$ of probability times any bounded spatial region.

## 3. The higher orders for T

Let $\chi$ indicate the union of all **potential** tetrahedron balls including those that might be hidden by the visibility decisions. Thus $B=\chi B=B\chi$ and $B$ here is the actual occupied indicator. Any ball of radius $1/8$ meets at most one potential tetrahedron by the separation of parents. Its volume fraction in $\chi$ is at most
$4v\beta^3/[(4\pi/3)(1/8)^3]\le\beta^3$, where $v=4\pi 10^{-9}/3$. For $r=1/8$ this implies
$$
 \|\chi p\|_2\le\beta^{3/2}|p|\quad(p\ \text{constant}),\qquad
 \|T_r\chi\|\le\beta^{3/2},\qquad
 \|\chi P^{\rm far}_r\chi\|\le\beta^3 .
$$
The first follows by stationarity and the second by pointwise Cauchy–Schwarz inside the ball, then expectation using stationarity. For the last, use $(T_r\chi)^*P(T_r\chi)$.

In $B(PB)^{j-1}$ split each projector by (Q3). Any word with fewer than $m-1$ far parts has identical expected matrix on constants for the two laws. To see this, approximate each near part by the smooth compact kernels in Section 2 with $\epsilon<1/8$. Approximate each far part using the integrable heat kernels for $P$ in Theorem P, Section 4, followed by $T_r^2$. All the approximants are uniformly bounded in operator norm and converge strongly. At fixed approximation parameters integrate the resulting finite products by Fubini. Consecutive visits to potential tetrahedra linked by a near part must be to the **same parent**, since their spatial separation is below $3/8$ and distinct parents have separation at least one, with their arrangements within $4\beta$. Thus fewer than $m$ parents can be visited in the entire word. Conditional on the potential arrangements these products of visibility bits have exactly the same expectations for both biases. Pass to the strong limit.

Any remaining word has at least $m-1$ far factors between multiplications by $B$. Insert $\chi$ on both sides of every such factor and at both constant endpoints. The two endpoint norms contribute $\beta^3$ together. Hence the absolute value of the expected normalized trace of each word is at most $\beta^{3m}$. This proves the bound $2^j\beta^{3m}$ on the coefficient difference at order $j\ge m$, accounting for both signs. It also holds in P and R by $\beta=1$. The absolute tail after order $m$ is at most
$$
       (D\beta^3)^m\, 2^{m+1} D/(1-2D) < (D\beta^3)^m b_*/2.
$$
This proves (Q2). In particular the interaction responsible for the separation uses the static longitudinal projection including its local part. Replacing the whole operator by point dipoles at every order would need a separate justification.

## 4. Quantitative approximation by local information

Let the auxiliary law at stage $n$ have its material at zero determined by raw input within distance $H\ge1$. One may take $H\ge10R+5\cdot 2^{6n}$ by (P2) and the group range. Let $\mathcal F_l$ denote the raw data in radius $l$, and define on stationary random variables
$$
 \|u\|_{\mathcal X}
     =\|u\|_2+
        \sup_{l\ge H}\frac lH
        \|u-\mathbb E[u\mid\mathcal F_l]\|_2 .
$$
Only the data at the origin enter this definition, with translation supplying the random field elsewhere. The space of finite norm is complete, since an $L^2$ limit of a Cauchy sequence satisfies each of the bounds on its differences by continuity of conditional expectation in $L^2$. Multiplication by $B$ has norm at most one, using $B\in\mathcal F_H$ and $|B|\le1$.

We claim
$$
 \|T_r(u-\mathbb E u)\|_2\le40(H/r)\|u\|_{\mathcal X}\quad(r\ge H),
 \qquad
 \|Pu\|_{\mathcal X}\le 512\|u\|_{\mathcal X}.                         \tag{Q4}
$$
For a centered variable determined by data within radius $l$, two translates at distance greater than $2l$ are independent. Averaging over radius $r$ therefore gains a factor at most $\min(1,(2l/r)^{3/2})$ in $L^2$. Expand the squared norm into an integral over pairs, bound the covariance by the variance, and use that for each first point the eligible volume fraction is at most $(2l/r)^3$. Decompose $u-\mathbb E u$ into its centered conditional expectation at $H$ and the increments of conditional expectations at $2^jH$, $j\ge1$. The increment norm is at most $2^{1-j}\|u\|_{\mathcal X}$ by orthogonality to the previous approximation and its error bound. The series converges in $L^2$. For $v=r/H\ge1$, sum
$$
 \sum_{j\ge0}2^{1-j}\min(1,(2^{j+1}/v)^{3/2})\le 40/v .
$$
Indeed the terms through $\lfloor\log_2 v\rfloor$ are bounded in sum by $2^{5/2}/((1-2^{-1/2})v)$ and the rest by $4/v$. This proves the first bound in (Q4).

For $l\ge8H$ approximate $Pu$ by $P^{\rm near}_{l/8}\mathbb E[u\mid\mathcal F_{l/2}]$. It is $\mathcal F_l$-measurable by the compact kernel approximation and closedness of this subspace in $L^2$. For example the convolution of the local variable with any such smooth kernel is a limit of weighted averages of translates with the stated raw support, by strong continuity. The near-part error costs $2H/l$ and the omitted far part $320H/l$ times the norm in $\mathcal X$, the latter by the first bound since $P$ kills the mean. For smaller $l\ge H$ use zero as the approximation. Conditional expectation is the best $L^2$ approximation. Including the $L^2$ norm proves (Q4). In particular this proof controls a projection which itself is not determined by any finite neighborhood.

## 5. The expected block tests with a rate

Let $U\ge 2^{100}$ be an integer, $H=U^2$ an allowed dependence radius for the stopped law. On a cube of side $b=U^{36}-2$ in microscopic units, we have
$$
        \mathbb E A_{\rm cube}\le(c_s+U^{-12})I,\qquad
        \mathbb E B_{\rm cube}\le(c_s^{-1}+U^{-12})I.                 \tag{Q5}
$$
Here the tests are (21). We include estimates with considerable slack.

For $|p|=1$ the minimizing gradient $g$ on the stationary space satisfies $g=-D P B(p+g)$. By (Q1) and (Q4) its Neumann series converges even in $\mathcal X$, with $\|g\|_{\mathcal X}\le 1$. The centered flux $s'=(1+D B)(p+g)-c_s p$ lies in the stationary curl space with norm $\|s'\|_{\mathcal X}\le 6$. For the dual trial at input $p$ use $s'/c_s$. Both minimizing derivatives $u$ have norm $\|u\|_{\mathcal X}\le 6$. In (Q3) take $r=U^{18}$. Then $u_r=(I-T_r^2)u$ differs from $u$ by at most $240U^{-16}$ in $L^2$ by (Q4), and it has the potential of Section 2 of norm at most $72r$. The mean stationary energy of $p+u_r$ is at most the minimum plus $2(240U^{-16})^2$ by orthogonality of the minimizer to derivative variations in the appropriate weighted inner product. The same estimate works for the reciprocal weight.

Cut off the potential to the block, taking the cutoff zero within $r/2$ of the faces and one beyond distance $r$, with gradient norm $\le 2/r$. On the boundary region of fraction at most $6r/b$, the expected energy density of this trial is bounded by $2(1+6+144)^2<10^5$ using stationarity, the potential bound, and the weak product rule. Its interior energy is the stationary one. For full detail, one can smooth the potential and its derivative together by convolution along translations first. The estimates on the two norms persist, and their square-integrable local limits follow from stationarity. The trial after multiplication by the cutoff is admissible by smoothing inside the cube or using the derivative closures in (21). The cost of cutoff and the stationary error together are at most $6\cdot10^5r/b+2(240 U^{-16})^2<U^{-12}$ for the stipulated $U$. This proves (Q5) in every direction. In particular no qualitative rate for stochastic homogenization is assumed here.
