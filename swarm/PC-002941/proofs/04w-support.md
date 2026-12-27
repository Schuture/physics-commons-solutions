# 4W. Support of the flat chart and the all-energy result

**Proved.** In fact the support argument in 4B applies also to the **flat** position-volume law of 4U. In either version of the chart the support of the limiting $(X,Y)$ is exactly the entire box of sequences with $\widehat Y=0$ on $(-1,1)$. This holds also in almost every ergodic component. In each such component the Lyapunov exponent is strictly positive for Lebesgue-almost every $E>0$ at each fixed allowed nonzero strength. Almost surely the spectrum contains the entire small-scattering band (C1) of 4T, so the eigenvalues in that band are dense for both priors.

This section addresses the hard faces of the free-mode constraint. In particular the flat law has a determinant in its density, and no log-concavity of that law is assumed. The only special frequency fact used in the proof below is density of the phases $e^{ih}$ for integer $h$. It is useful here that the cutoff in angular units is exactly one.

## W1. Uniform control of the distance to the hard faces

Write $r=1/8$ and $\Delta_j=r-|Y_j|$. Uniformly in every sufficiently large period $n$, with either prior,
$$
                  \mathbb P(\Delta_j\le t)\le C t .            \tag{4W.1}
$$
In the proof, integrals in $Y$ are in the Euclidean subspace $H_n$. Its dimension is $d$, and the domain there is the polytope $P=H_n\cap[-r,r]^n$. Every coordinate has projected gradient of norm $\sqrt{d/n}$ by the cyclic symmetry of the orthogonal projection. Write $f(X,Y)$ for the normalized joint density on the product domain. The ambient $Y$ gradient of $\log f$ in the interior has bounded components by the argument of S2, valid for either prior. The same estimates hold up to the faces by the smooth formulas. The divergence theorem on $P$ for the radial field $Y f$, followed by integration in $X$, gives
$$
       r\sum_{i,\pm}\int_{Y_i=\pm r}
                   f\,\frac{dS\,dX}{\sqrt{d/n}}
                 =d+\mathbb E[Y\cdot\nabla_Y\log f]\le C n .
$$
The integration is over actual faces. Distinct coordinate faces have disjoint relative interiors, since two different coordinate forms on $H_n$ are not proportional for large $n$ (test two consecutive complex Fourier modes in the free range). Thus by cyclic symmetry the sum for either sign at any single site is bounded independently of $n$.

There is a real direction $v\in H_n$ with $v_j=1$ and $\sum |v_i|\le C$. Take the periodization of a rapidly decreasing real sequence with smooth nonnegative nonzero Fourier transform supported in $1<|t|<\pi$, translate to $j$, and divide by its central value, which tends to a positive number. Integrating the directional derivative of $\phi(Y_j) f$ for a smooth scalar test gives
$$
             |\mathbb E\phi'(Y_j)|\le C\|\phi\|_\infty .
$$
Indeed each boundary contribution is bounded by the preceding face bound times $|v_i|$, and the log derivative term has the same sum bound. Use a primitive of a smooth nonnegative majorant of an interval indicator to bound its probability by a constant times its length. This proves (4W.1) and passes to weak limits by open intervals.

Consequently almost surely every $\Delta_j>0$ and for all sufficiently large dyadic $R$,
$$
 \min_{|j|\le R}\Delta_j\ge R^{-17/16},\qquad
       \#\{ |j|\le R:\Delta_j<R^{-1/2}\}\le R^{9/16}.           \tag{4W.2}
$$
Use (4W.1), the union bound for the first assertion and the expectation of the count divided by the threshold for the second. Both failure probabilities are $O(R^{-1/16})$, summable on the dyadic sequence.

## W2. A deterministic lemma at the two edges

Fix a real sequence $Y$ with $|Y_j|<r$, (4W.2) and $\widehat Y=0$ in $(-1,1)$. Suppose a real sequence $b$, of at most polynomial growth, has Fourier support in $[-1,1]$ on the frequency circle, and satisfies
$$
                 \sum_j (r|b_j|-b_jY_j)<\infty .              \tag{4W.3}
$$
Then $b\in\ell^1$. We prove this assertion, including the role of frequencies exactly at $\pm1$. Simply declaring the two supports disjoint would fail there.

Put
$$
 B(i,R)=\sum_{|j-i|\le R}|b_j|,\qquad
 D(i,R)=\sup_{h\ge0,\ h\in\mathbb Z} 2^{-2h} B(i,2^h R).
$$
By (4W.2)–(4W.3), $B(0,R)\le C(1+R)^{17/16}$ for all $R$, so $D$ is finite. We claim there is a fixed $C_2$ such that for every center $i$ and every dyadic $R\ge C_2$,
$$
             D(i,R/2)\le \max\{C_2,\,2^{-7/8}D(i,R)\}.         \tag{4W.4}
$$

Suppose this fails for arbitrarily large $C_2$. Take the corresponding sequence of centers and scales. Write $D=D(i,R)$, which tends to infinity since $D(i,R/2)=\max\{B(i,R/2),D/4\}$ and $B(i,R/2)\le D$. We have $B(i,R/2)>2^{-7/8}D$. Pass to a vague subsequential limit
$$
       \nu_R=D^{-1}\sum_j |b_j|\delta_{(j-i)/R}
                        \ \longrightarrow\ \nu .
$$
Indeed $\nu_R([-u,u])\le C(1+u)^2$ by the definition, which gives local compactness by diagonal extraction and convergence also on Schwartz functions. In particular
$$
        \nu([-1/2,1/2])\ge2^{-7/8},\qquad
                         \nu((-1,1))\le1.                     \tag{4W.5}
$$
For each fixed integer $h$ use also the measures with coefficients $b_jY_{j+h}$ in place of $|b_j|$, denoted by $\mu_{h,R}$. Any limits are bounded in total variation by $r\nu$, and $\mu_{0,R}\to r\nu$ by (4W.3).

We next show that $\nu$ is constant times Lebesgue measure. Take smooth frequency cutoffs isolating a small neighborhood of $+1$ for $b$ and of $-1$ for $Y$, one on smaller neighborhoods. Denote the filtered sequences by $b_+,Y_-$, and take the conjugate cutoffs at the opposite edges. Use neighborhoods of radius less than $1/10$. Let $\lambda_R$ be the scaled measure with complex coefficients $b_{+,j}Y_{-,j}$, with the same scale $D$. These measures have the same polynomial variation bound up to constants by the absolute summability of the filters with all moments. For example at shift $m$ of the $b$ sequence the bound is $C(1+u+|m|/R)^2$. Pass to a further subsequence with limit $\lambda$. Its Fourier support on the real line lies in $(-\infty,0]$. In fact $\widehat b_+$ is supported just to the left of $+1$, including the endpoint, and $\widehat Y_-$ just to the left of $-1$. The coefficient product therefore has support in $[-1/5,0]$ on the circle. After scaling, the translated copies outside this arc escape all compact real frequency sets. The support rule follows by convolution of distributions on the compact circle, equivalently testing their tensor product against a test of the sum of the two frequencies.

For all integer $h$ one has in the limit
$$
                   \mu_h=2\operatorname{Re}(e^{-ih}\lambda).
                                                               \tag{4W.6}
$$
Here the real part means as a complex measure. To check, test first on Schwartz functions with compact Fourier support $[-M,M]$. The sequence obtained by sampling the test at $(j-i)/R$ has circle spectrum in $[-M/R,M/R]$ for large $R$, by Fourier inversion. Only the indicated two edge products and their conjugates can reach these frequencies. In $Y_{-,j+h}$ we can replace the translation by the scalar $e^{-ih}$ with vanishing error. Indeed the difference has multiplier $e^{iht}-e^{-ih}$. Multiply it also by a smooth cutoff equal to one for $|t+1|\le 2(M+1)/R$ and zero beyond twice that radius. The discarded part cannot pair with the test after multiplication by $b_+$ by the one-sided supports. The remaining multiplier has Fourier coefficients bounded by $C_{h,M,k}R^{-2}(1+|j|/R)^{-k}$ for each $k$, by rescaling and integration by parts. Thus the changed $Y_-$ is bounded by $C_{h,M}/R$ in supremum norm. The polynomial variation bound for scaled $|b_+|$ proves convergence of the error to zero. This proves (4W.6), first for these tests, then for all Schwartz tests by smooth frequency truncation. It also proves existence of the indicated limits on the same subsequence.

Since $2\operatorname{Re}\lambda=r\nu$ and $\mu_h\le r\nu$ for all $h$, testing against any nonnegative test shows that the real part of the corresponding complex number is maximal among all its rotations. Here the integer phases are dense on the circle. Thus $\lambda$ is real, so its one-sided Fourier support reduces to $\{0\}$. For the phase fact one uses the irrationality of $\pi$ and arbitrarily small nontrivial differences modulo $2\pi$ by partitioning the circle. For completeness, if $\pi=a/b$ with positive integers, $f(x)=x^m(a-bx)^m/m!$ has integer derivatives at $0,\pi$ by expansion and reflection. For $F=f-f''+f^{(4)}-\cdots$ the integral of $f\sin x$ from zero to $\pi$ is $F(0)+F(\pi)$ by differentiation, a positive integer tending to zero, impossible.

A distribution supported at one point is a finite sum of derivatives of the point mass. Indeed on a fixed compact neighborhood use its finite test-derivative order $k$ from continuity, subtract the Taylor jet through order $k$ localized at the point and multiply the remainder by cutoffs shrinking onto the point. Derivatives through order $k$ then tend uniformly to zero by Taylor's formula. Hence $\nu$ has polynomial density. The quadratic mass bound and nonnegativity on the whole real line force a constant. This contradicts (4W.5), since the inner interval then has half the mass of the outer. This proves (4W.4).

To finish, if $b$ is not summable then $D(0,R)$ eventually exceeds $C_2$ and (4W.4) gives $D(0,R)\ge c R^{7/8}$ for large dyadic $R$. For $|i|\le R$, $D(i,R)\le C R^{17/16}$ by the origin bound, with the same constant at all such centers. Iterating (4W.4) down to a fixed scale gives
$$
                     |b_i|\le C(1+R^{17/16-7/8}).
$$
By the second part of (4W.2), the sites where $\Delta_i<R^{-1/2}$ therefore contribute at most $C R^{3/4}$ to $B(0,R)$. The others contribute at most $C R^{1/2}$ by (4W.3). This gives $D(0,R)\le C R^{3/4}$, a contradiction. The lemma is proved.

## W3. Feasible changes in a typical configuration

We first record a pairing fact. If $b\in\ell^1$ has spectral support $[-1,1]$ or a subset, and $Y$ is bounded with its spectrum outside $(-1,1)$, then
$$
                             \sum b_jY_j=0 .                   \tag{4W.7}
$$
Split $b$ by smooth multipliers into an interior part and parts near the two edges. Modulate the two edge parts a distance $\tau$ into the interval. They still belong to $\ell^1$, now with spectrum strictly inside the gap. The pairing is zero by inserting a smooth even frequency cutoff supported in the gap and equal to one on both shifted parts and the interior part, moving it onto $Y$ by absolute summability. Let $\tau\downarrow0$ by dominated convergence. This proves (4W.7).

Let $Y$ be as in W2, $Y^0$ any allowed target with $|Y^0_j|\le r$ and spectrum outside $(-1,1)$. For a finite set $J$ and any prescribed positive tolerance, we claim one can add a real rapidly decreasing $v$ whose smooth transform is supported strictly outside $[-1,1]$ so that $Y+v$ is strictly inside the box everywhere and within tolerance of $Y^0$ on $J$. Use the Banach space
$$
               \{v:\ v_j/\Delta_j\to0\},\qquad
               \|v\|=\sup_j |v_j|/\Delta_j .
$$
It contains all rapidly decreasing sequences by (4W.2). The set of $v$ satisfying the strict requirements is open, convex and nonempty, since at infinity there is automatic slack relative to $\Delta_j$ and changes on $J$ alone can meet the requirements. More specifically on $J$ require $|(Y+v)_j-(1-\theta)Y^0_j|<\delta$, with $\theta>0$ small and $0<\delta<r\theta$ so the condition implies the original tolerance and strict box constraints.

If this open set misses the stated linear subspace of rapid changes, separation by a continuous linear functional gives a nonzero real $b$ with $\sum |b_j|\Delta_j<\infty$, annihilating that subspace and with $\sum b_jv_j\le0$ throughout the open set. Here the dual representation follows by the isometry to $c_0$, testing on signed finite sequences and using density of finite sequences. The separation is the usual Hahn–Banach separation of an open convex set from a subspace, also obtained by quotienting by its closure and applying Hahn–Banach to the gauge of the translated open set. The annihilation gives spectral support in $[-1,1]$ by testing on all smooth transforms outside, and the weighted sum gives polynomial growth by (4W.2).

Take the supremum over the feasible changes on $J$ and on arbitrary additional finite sets, leaving all other coordinates unchanged. It follows that
$$
 \sum_{j\notin J}(r|b_j|-b_jY_j)+
   \sum_{j\in J}\big(\delta |b_j|+b_j((1-\theta)Y_j^0-Y_j)\big)
                       \le0 .                                  \tag{4W.8}
$$
Thus (4W.3) holds and W2 gives $b\in\ell^1$. Now (4W.7) removes the pairing with $Y$ from (4W.8) and replaces the sum against $Y^0$ over $J$ by minus the sum off $J$. The remaining expression is at least $\delta\sum_{j\in J}|b_j|+r\theta\sum_{j\notin J}|b_j|>0$. This contradiction proves the claim. In fact a **countable** set of such changes suffices independent of $Y$. Choose a dense subset of the rapid subspace in the norm $\sup_j(1+|j|)^3|v_j|$, possible by its inclusion after multiplication by the weight in a separable $c_0$ space. By (4W.2) convergence of these changes implies convergence in the displayed Banach norm for each such $Y$.

## W4. Support inside invariant events

Take a fixed rapidly decreasing change $v$ as in W3 and optionally a finite real change $u$ of $X$. Write $T$ for addition of $(u,v)$ and $A$ for the event that the result lies in the allowed boxes. Under the limiting law $\mathbb P$,
$$
           T_*(\mathbf1_A\mathbb P)
              \le e^{C(\|u\|_1+\|v\|_1)}\mathbb P .             \tag{4W.9}
$$
In finite periods use the periodized changes. They belong to the linear constraint space for $Y$ by discrete sampling of the transform. For a feasible addition the joining segment stays in the boxes. The logarithmic density ratio has the displayed bound by the bounded ambient gradients of $V_\alpha$, giving (4W.9) in the period by translation of volume. To pass to the limit test against a bounded nonnegative continuous cylinder function, extended continuously to the enlarged coordinate ranges. Check the feasibility condition first in any fixed centered block. Face equalities have probability zero by (4W.1), its proof for arbitrary intervals, and (4S.5). The probability of a failure at more distant sites in a centered fundamental period is bounded by a constant times the $\ell^1$ tail of the changes, uniformly for larger periods, by the same individual coordinate bounds and periodization. The limit law has this tail bound too. Thus the inequality passes to the limit, and continuous tests give the measure comparison.

Every invariant event $B$ for the cell shift satisfies $\mathbf1_B(T\omega)=\mathbf1_B(\omega)$ almost surely on $A$. In fact approximate its indicator in $L^1$ by a continuous cylinder function and translate the function arbitrarily far. The original approximation error stays the same by invariance, and the shifted-sample error restricted to $A$ costs at most the fixed density ratio in (4W.9). The difference of the two cylinder functions themselves tends uniformly to zero by decay of the change. This proves the assertion by taking the approximation error to zero.

Let $O$ be any open cylinder neighborhood of any allowed pair of target sequences. Almost every sample can be sent into $O$ by one of countably many feasible changes, by W3 and finite rational changes of interior $X$ coordinates. For any invariant $B$ of positive probability at least one such change therefore works on a positive-probability subset of $B$. Its images are in $B\cap O$ up to null sets by the preceding paragraph. Inequality (4W.9) gives $\mathbb P(B\cap O)>0$. Using a countable base proves full support, also conditionally on the invariant events.

We include details of the last interpretation to specify the almost sure assertion without a hidden ergodicity assumption. On the compact sequence space take conditional expectations of a countable uniformly dense rational vector space of real continuous functions containing one and closed under shifts, given the invariant sigma field. For almost every sample these values extend to a positive normalized functional, hence a probability law $\mathbb P_\omega$ by integration representation on compact metric spaces. Equivalently take conditional masses on a nested countable sequence of finite Borel partitions with mesh going to zero. On the common set of consistency the distributions on representatives at each mesh give convergent integrals of all continuous functions by uniform continuity, producing the same law. The conditional integration identities extend to Borel tests by monotone approximation. It is invariant almost surely by the conditional identities on shifted tests, and has the claimed support by the preceding paragraph, testing the invariant event where the conditional probability of a given cylinder is zero.

For ergodicity of these laws, the shift averages of each continuous test converge in $L^2(\mathbb P)$ to its invariant conditional expectation. Indeed in the orthogonal complement of the invariant vectors the differences $f-f\circ\mathrm{shift}$ span a dense space by orthogonality, and averages of those differences telescope. Choose a common subsequence of lengths with summable squared errors for each test in the countable dense family by diagonal choice. Each invariant conditional mean of these tests is constant $\mathbb P_\omega$-a.s. for almost every $\omega$ by applying the conditional integration identities to its first and second powers. The summable errors also hold after conditioning for almost every $\omega$. Hence along that subsequence the averages converge in $L^2(\mathbb P_\omega)$ to constants on a dense set. Applying the same orthogonal decomposition there gives ergodicity. The almost sure growth proof in 3.1 works in each component by the maximal estimate of F1. For clarity the continuous-observation law follows as well by approximating a centered test in $L^2$ by bounded differences $f-f\circ\mathrm{shift}$ and applying that maximal estimate to the absolute errors using approximants of summable $L^1$ errors.

## W5. Consequences for waves

Every component just obtained has the same compact support. Repeat the actual-cell argument of S3 for (3.5), (3.8) and (3.9), now in that component. It contains the constant $Y=0$ and arbitrary $X$ sequences together, so the entire proof of 4B applies. This proves the asserted positivity almost everywhere in energy at every fixed nonzero strength, with the exceptional energy set allowed to depend on the component. By integration of conditional probabilities, at Lebesgue-almost every energy the almost sure log exponent in the original law is positive for that strength. The product limits and transmission comparison are measurable by the finite-product formulas. The compact-frequency result (4U.2) is stronger in the small-scattering regime. Finally a typical sample sees arbitrarily long segments approximating the constant $Y=0$ and constant separation background, by the continuous-observation law for the countable neighborhoods. The Weyl sequence in C5 and pure point conclusion of 4V give the asserted density of eigenvalues.

**Numerical.** [check_support.py](../scripts/check_support.py) checks the marginal estimate on small sections, the one-sided frequency and translation estimates using pairs of Fourier packets near the two edges, and the exponents of (4W.4). Linear programs on periods $64,128,256$ test feasibility with the target zero on five sites and with a decaying bound on the changes. See [output](../data/check_support.txt). An initial trial bound on the largest phase gap proportional to the inverse number of shifts with a small constant failed at $10^4$ shifts. The proof uses only density, and the test reports the actual gaps.
