# A response test for devices outside the named noise families

**Theorem 13. Proved.** For independent photons there is also a way to read a phase boundary from the transfer function. It applies even to dense or sparse crosstalk matrices with no regularity in mode order. The test asks how large a set of coefficient vectors could be consistent with practically indistinguishable outputs. We use the radius of a smallest enclosing ball in the **requested loss**. We give an oracle lower bound and a matching procedure with polynomial losses in the count and arbitrarily small slack in the risk. For finite output dimension the procedure can learn the response using paid point probes. This is an exposure criterion. Computational optimization over general channels could be expensive.

## 1. Set up the diagnostic

Use the image, dimensions, support and tolerance of THEORY. A fixed, arbitrary quantum channel takes the input point projector at $\Delta u$ to a state $\rho_u$ on a separable Hilbert space. Assume independent channel uses. The channel could include any random optics, sky, blur or processing, with no need for a perturbation bound. It must be the same trace-preserving channel for all commands, including any internal flags or failure outcomes. A fixed output distribution on discrete ports is included by using diagonal states.

* In the optical model allow arbitrary collective measurements with independent erasure probability $1-\eta$. Set $z=0$.
* Alternatively use the one-photon measurement class and clocks in DETECTION with $z=d_0$ for P, $z=(1-\eta)d_0$ for H. The detector converses allow any adaptive finite-outcome one-photon POVMs as there. For blind calibration in all models, downstream projective tests of any specified output vector versus its complement must be available.

Write $X_u=\eta\rho_u$, $X_\mu=\int X_u\,d\mu(u)$. One can use arbitrary $0<\eta\le1$ and $0\le d_0\le1$. The common known incident flux convention of the earlier theorems is retained. Let $s$ be the resolution parameter of the test. Use a single probe grid on the range
$$
                 e^{-b L}\le s\le1/2,\quad L=m\log(m/\Delta)         \tag{G1}
$$
for any fixed $b\ge1$. Take $H=\lceil(10b+20)m\rceil$ and fix a set of $N\le C_b m^{2d}$ points $u_i$ forming a Euclidean net of mesh $c/H^2$ in the ball, for sufficiently small constant $c$ as in §2. The set can consist of lattice points in the ball, since rounding coordinates toward zero stays inside. Write $B=N^{-1}\sum_i X_{u_i}$. Define
$$
 D_s(T)=\sup_{K=K^*}
 \left\{|\operatorname{tr}KT|:
       \operatorname{tr}BK^2\le1,\quad (s+\sqrt z)\|K\|_{\rm op}\le1\right\}.       \tag{G2}
$$
The input $T$ is Hermitian trace class. One can use all bounded $K$, or just the compact ones by strong finite compression and convergence on trace-class pairings including $K^2$. The second constraint accounts both for the small probability of ever seeing a rare output and for port noise.

For a bounded set $S$ of coefficient vectors let $\operatorname{rad}(S)=\min_y\sup_{x\in S}\|x-y\|_2$. Compute
$$
 \mathcal A(s)=\sup_{\nu}\operatorname{rad}
       \{\beta_\mu:D_s(X_\mu-X_\nu)\le s\}.                        \tag{G3}
$$
Here $\mu,\nu$ can be all probability measures on the ball. As in the other lower bounds, atoms do not change the risk over densities, by continuity and approximation at each fixed budget. Project estimates to a bounded ball first. The model map is continuous in trace norm by input continuity. Coupling via the full optical states at all incident arrivals gives continuity even with adaptive settings and dark counts, conditioning on the number of arrivals in P. The feasible images in (G3) have compact joint target and state range by weak compactness on the ball and uniform finite approximations to the continuous integrands. Thus radii exist. The diagnostic is nondecreasing in $s$.

### Theorem and how to read a phase

Let $0<\xi\le1/4$. For sufficiently large $m$, uniformly in (G1) and all these channels:

1. **Converse.** Even with the response and all parameters given, at $n\le c\,\xi^3 s^{-2}$ the minimax MSE is at least
   $$
                         (1-\xi)\mathcal A(s)^2.                    \tag{G4}
   $$
2. **Oracle attainment.** With response and parameters given, $s^{-2}$ times a polynomial in $m,1+\log(1/s),1/\xi$ suffices for MSE at most
   $$
                             \mathcal A(s)^2+\xi.                   \tag{G5}
   $$
   This uses only one-photon measurements even in the optical model. The exposure multiplier is independent of output dimension.
3. **Blind attainment.** With finite output dimension $p$, a *single procedure* not given the channel, $z$ or $\eta$ attains (G5) at $s^{-2}$ times a polynomial in $p,m,1+\log(1/s),1/\xi$, including probes. The settings are applied to the same downstream system on probes and scene. There is no uncharged data-dependent design step.

Consequently for $s=e^{-\alpha L/2}$, fixed $0<\alpha\le2b$, if $\liminf\mathcal A(s)>\tau$ then the lower log exponent is at least $\alpha$. If $\limsup\mathcal A(s)<\tau$ then the upper log exponent is at most $\alpha$, also with unknown response and charged calibration for $p$ polynomial in $m$. So a crossing with strict margins away from its limiting location determines the log cost, including for channels changing with $m,\Delta$. A coherent rotation of any size leaves the diagnostic unchanged by conjugation.

**Precision and limit.** Equations (G4)–(G5) give the risk profile to vanishing additive error after a polynomial horizontal change of scale, since $\mathcal A(s)^2$ is at most polynomial in $m$. An exact plateau at the target risk without a margin is not resolved by this interpretation. We make no assumption that an arbitrary channel is even identifiable. In the explicit phase laws of A1–A9 the risk threshold is fixed with no such qualification.

## 2. Two finite approximations

On Hermitian differences the trace norm contracts through any positive trace-preserving map by decomposition into positive and negative parts. The degree-$H$ Taylor approximation to $X_u$ has uniform trace norm error
$$
 \delta_H\le(2\Delta)^{H+1}/(H+1)!\le a^{(H+1)/2}
        \le e^{-(5b+10)L},\qquad a=\Delta/m.                     \tag{G6}
$$
Use the real-line derivative argument of DETECTION on the input projector, then the channel. In particular $\delta_H/s^2$ is smaller than any inverse polynomial in $m$.

By (R2) of REGISTRATION every scalar polynomial of degree $\le H$ obeys $\sup |P|\le2\max_i |P(u_i)|$ for the stated mesh. Choose $c$ so that the gradient estimate times the mesh is at most half the supremum. Thus evaluation at $u$ is a linear combination of grid evaluations with absolute coefficient sum at most 2, by extending the evaluation functional in the sup norm on $\mathbb R^N$. We will use continuous polynomial weights instead at only polynomial loss. Let $P(u)$ now be the vector of monomials to degree $H$, $V$ the matrix with rows $P(u_i)^\top$. It has full column rank. The weights
$$
 \theta(u)=V(V^\top V)^{-1}P(u)
$$
have least Euclidean norm among representations, hence $\|\theta(u)\|_2\le2$ and $\|\theta(u)\|_1\le 2\sqrt N$. They reproduce constants. Thus $\sum\theta_i(u)X_{u_i}$ approximates $X_u$ in trace norm within $(1+2\sqrt N)\delta_H$. Likewise for $M_u=\alpha_0(X_u+zI)$ in finite dimension with constant $0<\alpha_0\le1$, since the constant term cancels exactly.

The norming estimate applied to the real Taylor polynomial on any positive bounded observable $G$ gives
$$
 \operatorname{tr}G X_u\le 2N\operatorname{tr}GB+3\delta_H\|G\| .
                                                                      \tag{G7}
$$
In particular every test $K$ in (G2) has $\sup_u\operatorname{tr}X_u K^2\le 2N+1$. This is the relevance of the grid average to the worst-case problem. All probes remain inside the true support.

## 3. Dimension-free oracle lower bound

Let two feasible images for the same center in (G3) have difference $T$ in their $X$'s. Then $D_s(T)\le 2s$. With $V=B^{1/2}$ there is a decomposition
$$
 T=VY^*+YV^*+E,\qquad \|Y\|_{\rm HS}\le 2s,\qquad
       \|E\|_1\le 2s(s+\sqrt z),\qquad E=E^* .                     \tag{G8}
$$
Indeed the first constraint norm in (G2) is $\|KV\|_{\rm HS}$. Map $K$ to $(KV,(s+\sqrt z)K)$ with maximum of Hilbert–Schmidt and operator norm, on a finite leading block of test matrices. Extend the bounded real functional $\operatorname{tr}KT$ by Hahn–Banach. The dual sum norm is at most $2s$, and the first term is $\operatorname{Re}\operatorname{tr} Z^*KV$ with $\|Z\|_{\rm HS}\le 2s$, so $Y=Z/2$ suffices there. On increasing finite blocks take weak Hilbert–Schmidt subsequences of both bounded sequences $Y,E$. The trace norm bound passes to the limit by testing against finite-rank contractions (use the spectral expansion of the compact Hermitian limit). The identity holds on each fixed block, hence for the full operators.

Mix **each** feasible object with the same grid law in fraction $\lambda=\xi/8$. Their target set is translated and scaled by $1-\lambda$. The observed contrast becomes $(1-\lambda)T$ and each new $\widetilde X$ dominates $\lambda B$. Compare outcome laws to a single reference, the likewise mixed center. Independent calibration counts can always be simulated at the oracle. We claim the variation bound
$$
      C\{ns^2/\lambda+\sqrt{ns^2/\lambda}\} .                      \tag{G9}
$$

* If $z\le s^2$, then $\|E\|_1\le4s^2$. Use (8)–(9) of THEORY with the remainder rule in SHARP §3. The mixed reference, including its common erasure mass $1-\eta$, dominates the factor $\sqrt{\lambda}V$ in the detected block. Its partner has norm at most $2s/\sqrt{\lambda}$. The trace-norm error $O(s^2)$ changes the one-copy comparison by $O(s^2/\lambda)$ as in that rule. This proves (G9). For P condition on the number of incident arrivals in the simulated stream of mean $n$ and average. All classical readouts can be simulated by the oracle.
* Suppose $z>s^2$. We can take both parts of (G8) trace free. Put $A=VY^*+YV^*$ and $\gamma=\operatorname{tr}A=-\operatorname{tr}E$. Replace $A$ by $A-\gamma B/\eta$ and $E$ by $E+\gamma B/\eta$. Since $|\gamma|\le2\sqrt{\eta}\|Y\|_{\rm HS}$ and $|\gamma|\le\|E\|_1$, the partner norm increases at most twofold and the trace norm of the second part is at most $8s\sqrt z$. For a POVM let $p_i$ be reference signal probabilities conditional on detection, and $a_i,b_i$ the differences from the new $A,E$, scaled by $1-\lambda$. Cauchy–Schwarz on each effect and summation give
  $$
   \sum_i a_i^2/(\eta p_i)\le C s^2/\lambda,\quad
   \sum_i b_i^2\le C s^2 z,\qquad \sum_i a_i=\sum_i b_i=0.         \tag{G10}
  $$
  Here $p_i=0$ implies $a_i=0$ by factorization. In P use (G10) with denominator $\eta p_i+d_0$ for relative entropy per unit exposure as in DETECTION. In H write $x_i$ for the dark-only counts. The reference likelihood is $1-\eta+\sum_i\eta p_i x_i/d_0$. For the $a$ part divide its squared likelihood contrast $(\sum_i a_i x_i/d_0)^2$ by the second term of the reference, using Cauchy–Schwarz with weights $\eta p_i x_i/d_0$ and then expectation. The result is at most the first sum in (G10), taking zero if that denominator vanishes. For the $b$ part divide instead by $1-\eta$. The dark-only expectation is $\sum b_i^2/[(1-\eta)d_0]\le C s^2$ since the coefficients sum to zero. This controls chi-square per gate by twice the sum of the bounds. Chain rule and the binary relative entropy inequality of DETECTION prove (G9), including adaptation.

Take the constant in (G4) small enough that (G9) is at most $\xi/8$. Restrict estimates for this comparison to the smallest enclosing ball of the mixed target set by Euclidean projection, which cannot increase loss on the set. If its radius is $r$, the squared errors are bounded by $4r^2$. Under the common reference outcome law the worst expected squared error is at least $r^2$ by Jensen and the definition of radius. Replacing this law by each corresponding true law costs at most $\xi r^2/2$. The resulting lower bound is $(1-\xi/2)(1-\lambda)^2$ times the original squared radius, at least $1-\xi$ times it. Taking the supremum over centers proves (G4).

## 4. Oracle attainment without any output dimension factor

Let $\mathcal S$ be the real span of the $X_{u_i}$, of dimension $q\le N$. Choose $q$ tests $K_j$ satisfying (G2) such that
$$
        D_s(T)\le 2q\max_j|\operatorname{tr}K_jT|\quad(T\in\mathcal S).
$$
For instance take the determinant of evaluations on any fixed basis of $\mathcal S$. Its supremum in modulus over choices of tests is finite and positive by the norm constraints and separation of points. Choose tests with absolute determinant at least half the supremum. Replacing one row shows by Cramer's rule that every other test is a combination with all coefficients at most 2 in modulus on this span.

Each $\operatorname{tr}K_j X_\mu$ can be estimated to rms error $\le s/P_0$ with $s^{-2}$ times a polynomial in $P_0,N,1+\log(1/s)$ incident photons. Spectral measurement with zero on erasures gives second moment bounded by (G7) in the optical case. One may round the spectrum to get finite outcomes. Here is a construction also for the two dark readouts.

For $K=K_j$ use levels $0,\pm M,\pm M/2,\ldots,\pm M/2^h$, $M=\|K\|$ and $h$ the smallest nonnegative integer with $M/2^h\le1$. Omit $K=0$. By spectral calculus split every value randomly between its bracketing levels, preserving the mean. This defines a finite POVM before the dark counts. Its second moment operator is at most $4K^2+I$ by direct checking between successive levels, including the interval adjacent to zero. The sum of squared labels is at most $8M^2/3$. Read each nonzero label as a binary setting against its complement on a separate allocation. Use the estimator of DETECTION §1 for the **unnormalized** signal probability, with variance times incident budget at that setting at most $C(\eta p_i+z)$. Divide the budget equally among the $O(1+\log(1/s))$ settings. Thus the variance of the weighted sum times budget is at most
$$
 C(1+\log(1/s))\{4\operatorname{tr}X_\mu K^2+1+z M^2\}
         \le C'(1+\log(1/s))(N+1).
$$
This proves the assertion including integer rounding in H.

The norm of the coefficient target is at most $B_m=C m^{(d+1)/2}$ by applying (R2) of REGISTRATION to every projection onto a unit direction. Using Chebyshev and a union bound, choose $P_0$ polynomial in $m,1/\xi$ so that with probability $\ge1-\xi/(4B_m^2)$ all measured expectations have errors at most $s/(16q)$. Consider the set of all images compatible with the observed values within these errors. It contains the truth on the good event. For any two such images approximate their $X$ difference by the interpolant in $\mathcal S$, costing at most $2(1+2\sqrt N)\delta_H/s$ in $D_s$. The determinant inequality and (G6) thus imply $D_s$ distance at most $s$ between them. Their entire compatible set of targets has radius at most $\mathcal A(s)$, by centering (G3) on any one compatible image. Take the center of its smallest enclosing ball, zero if empty, always projecting inside radius $B_m$ about zero. The bad event costs at most $\xi$, proving (G5). These choices are measurable since one can always use finitely many outcomes per setting, or discrete Poisson totals. The argument optimizes a sum of squared errors. It avoids a dimension factor in the *risk* that might change the specified decision problem.

## 5. Blind attainment by successive basis choices

For finite output dimension $p$, the binary indicator of a positive projection in the optical experiment, the isolated first-port indicator in H and the first count per exposure in P all have mean
$$
 \langle v,M_u v\rangle,\qquad M_u=\alpha_0(X_u+z I),\quad
 \alpha_0=
 \begin{cases}
  e^{-2d_0}&\text{H},\\
  1&\text{P or optical}.
 \end{cases}                                                     \tag{G11}
$$
Here $v$ is any chosen unit vector for the test. The variance times incident exposure is at most this same mean. We have $1/8\le\alpha_0\le1$, but its value need not be supplied. Write $J=N^{-1}\sum_i M_{u_i}=\alpha_0(B+z I)$ and let $M_\mu$ be the scene matrix. By (G7) each point and scene satisfies
$$
              0\le M_u, M_\mu\le (2N+3)(J+s^2 I).
$$
Every measurement below is on the downstream state with the same gain and dark process. To measure $J$, use uniform independent grid commands per gate or equal deterministic Poisson subexposures on the grid, pooling the outcomes. We first build a basis in which the noise scales of individual entries are controlled even in very dark subspaces.

For $A>0$ on this space put
$$
 d_A(E)=\sup_{\operatorname{tr}AK^2\le1,\ K=K^*}
             |\operatorname{tr}KE|
       =\left(\sum_{i,j}\frac{2|E_{ij}|^2}{a_i+a_j}\right)^{1/2}   \tag{G12}
$$
in an eigenbasis of $A$ with eigenvalues $a_i$. This follows by weighted Cauchy–Schwarz with equality. Suppose $0\le M\le Q A$ and the binary measurements (G11) are available with mean $\langle v,Mv\rangle$. Then at a cost of at most $C p^6(1+Q)(1+\epsilon^{-2})/\gamma$ one obtains $\widehat M$ with $d_A(\widehat M-M)\le\epsilon$ except with probability $\le\gamma$ for $0<\gamma<1$. Measure on eigenbasis vectors and normalized pairwise sums and differences, also with a relative factor $i_{\rm imag}$. Differences divided by two give both parts of the off-diagonal entries with an appropriate sign. On $n_0$ incident photons per setting each squared entry error has expectation at most $C Q(a_i+a_j)/n_0$. Apply Markov to (G12) squared and sum the settings. This even gives $p^4$ dependence. The looser displayed bound covers rounding. All matrices here are Hermitian and estimates need not be positive.

### Learn a scale matrix

Use decreasing levels $t_0=1,t_1,\dots,t_k=s^2$ halving until the last level where the ratio is between $1/2$ and 1. Begin with $A_0=2I$, which satisfies
$$
          (J+t_i I)/2\le A_i\le2(J+t_i I)                       \tag{G13}
$$
at $i=0$ since $J\le2I$. Given $A_{i-1}$ satisfying (G13), estimate $J$ in this basis by (G12) with $Q=2$ and error $\sqrt{t_i}/8$. Set $A_i=\widehat J+t_i I$. For each unit vector $x$, the quadratic form error is at most
$$
 \tfrac18\sqrt{t_i}\sqrt{x^*A_{i-1}x}
       \le\tfrac14 x^*(J+t_iI)x
$$
by using the projector onto $x$ in (G12) and consecutive scale comparability. This proves (G13) by induction on successful estimates. If an estimated $A_i$ has a smallest eigenvalue below $t_i/2$, stop and output zero. This is a failure only outside the good event. The last scale $A=A_k$ is available at a cost bounded by $s^{-2}$ times a polynomial in the stated parameters, since $k=O(1+\log(1/s))$. No precision parameter of the unknown response enters the design.

Relate the two distances using (G13). For all image differences $T=X_\mu-X_\nu$,
$$
 d_A(\alpha_0 T)\le 8 D_s(T),\qquad
 D_s(T)\le16\sqrt p\,d_A(\alpha_0 T).                             \tag{G14}
$$
Indeed $\operatorname{tr}AK^2\le1$ implies $\operatorname{tr}BK^2\le16$ and $(s+\sqrt z)\|K\|\le8$. Conversely for (G2), $\operatorname{tr}AK^2\le2(1+p)\le4p$ and $\alpha_0\ge1/8$.

### Estimate the full response family and the scene

Take $\epsilon=s/(1000\sqrt p)$. To allow for any $p$, interpolate the response on a possibly finer grid obtained by using $H'=H+\lceil 4\log(2p)\rceil$ in §2, of size $N'\le C(H')^{2d}$. Keep the original $J$ for (G13). For this finer grid, $(1+2\sqrt{N'})\delta_{H'}\sqrt2/s\le\epsilon/2$ by (G6) for sufficiently large $m$, uniformly in $p$. On the event (G13), $d_A(E)\le\sqrt2\|E\|_1/s$. By (G12) with $Q=4N+6$, estimate all $N'$ grid matrices of (G11) and the scene within $\epsilon/(4\sqrt{N'})$ in $d_A$. Take the polynomial interpolant $\widehat M(u)$ of the grid estimates using the least-norm weights of §2. The simultaneous errors obey
$$
 \sup_u d_A(\widehat M(u)-M_u)\le\epsilon,\qquad
 d_A(\widehat M_{\rm scene}-M_\mu)\le\epsilon .
$$
Choose $\gamma=\xi/[4 B_m^2(k+N'+1)]$ in every call of (G12) (increasing $B_m$ to at least 1). Conditional failure bounds and the union bound give the required success probability. Summing the predetermined allocations gives at most $s^{-2}$ times the stated polynomial, including the scale search, every reference and the scene.

Finally take as compatible all images $\nu$ with
$$
 d_A\left(\widehat M_{\rm scene}-\int\widehat M(u)\,d\nu(u)\right)
             \le 2\epsilon .
$$
This includes the truth on success. Any two compatible images have true $M$ distance at most $6\epsilon$, hence $D_s$ distance between their $X$'s less than $s$ by (G14). Finish by the same enclosing-ball decision as in §4. This proves blind attainment. In the diagonal special case of access only to classical labels, one can keep the initial basis and estimate diagonals alone. Indeed $K$ in (G2) can then be pinched to its diagonal, decreasing both constraints. This version needs the ability to route any individual label against its complement before dark counts, or to read all labels with Poisson counts in P.

### Evaluating the diagnostic on calibration data

For finite dimension the blind procedure supplies an empirical test as well. With the same accuracy, replace $X_\mu$ by $\int\widehat M\,d\mu$ and the norm by $d_A$ in (G3), calling the resulting function of distance $\widehat{\mathcal A}$. For the single calibration design at scale $s$,
$$
 \widehat{\mathcal A}(s/(32\sqrt p))\le\mathcal A(s)
              \le\widehat{\mathcal A}(9s)
$$
on success. The first inclusion uses (G14) with the two errors $\epsilon$, the second uses the other side. For margins separated by polynomial factors this gives a device-specific test including uncertainty in $A$. There is no promise of cheap calibration far below the target probability scale.

The empirically defined sets can be specified by finitely many real variables. Each joint matrix and target pair is a convex average in dimension at most $p^2+\binom{m+d}{d}$ of polynomial evaluations on the ball. It is a combination of at most one more than this number of points. For finite combinations, eliminate one affine dependence at a time while keeping weights nonnegative. The resulting bounded-length set is compact and thus contains all limits, including all integral averages. This also gives a finite real-quantifier formulation for testing an enclosing radius (a center must contain every compatible vector), using (G12) and polynomial inequalities. One can use rational or algebraic grids, algebraic matrix operations and strict tolerances with rational outward approximations. Even without efficient optimization, testing a single directional width is often useful. A diameter larger than twice the target radius obstructs smaller balls, and a diameter at most the target radius suffices. The full theorem uses the exact Euclidean radius to avoid that constant-factor ambiguity.

**Relation to the other results.** Reconstructing a transfer curve in unweighted Euclidean error alone need not preserve the dark-port advantage. The adaptive basis choice in (G13) addresses precisely that issue. The result concerns a common linear channel. It does not give a free calibration for setting-dependent or time-varying optics. In particular it does not replace the explicit finite required counts and tolerances in the two laboratory proposals.

## 6. General consequence for one-photon versus joint measurements

Fix any sequence of independent-photon optical channels, one at each $m,\Delta_m$ (or along any diverging-order subsequence), with arbitrary efficiencies and output dimensions. Let the **oracle** know each channel. Except for at most countably many positive risk tolerances $\tau$, the normalized optimal log counts for one-photon and joint measurements have the same **liminf** and the same **limsup**, allowing $+\infty$. For polynomial output dimension even paying to learn the response in §5 suffices at this precision, in the sense of one simultaneous procedure whose risk at each budget and channel can be compared with that channel's oracle. For the dark models the same statement compares the one-photon optimum to the procedure with calibration. No assertion about joint quantum memories is made in the latter comparison.

Here are precise quantifiers. For each positive integer $b$ use the grid from (G1) and define the two nonincreasing functions of $0<\alpha<2b$
$$
 A_-(\alpha)=\liminf_{m\to\infty}\mathcal A(e^{-\alpha L/2}),\qquad
 A_+(\alpha)=\limsup_{m\to\infty}\mathcal A(e^{-\alpha L/2}).
$$
For $A_-$ take the lower endpoint $\sup\{\alpha:A_-(\alpha)>\tau\}$ and the upper endpoint $\inf\{\alpha:A_-(\alpha)<\tau\}$, using 0 and $2b$ for the respective empty sets. The normalized log-count liminf clipped to $[0,2b]$ is between these two endpoints by (G4)–(G5). Indeed a strict lower margin holds eventually for the first bound, and a strict upper margin along a subsequence suffices for the second. With $A_+$ the same endpoints bracket the clipped limsup by exchanging the roles of eventual and subsequential bounds. Whenever the endpoints differ, the relevant function is constant at $\tau$ on an open interval. Disjoint such intervals each contain a rational, hence there are only countably many exceptional values over both functions and all $b$.

To use a single procedure also across vertical tolerances and budgets, take $\xi=m^{-1}$ for large $m$. For a budget $n$ and a fixed grid choice $b$, take the largest affordable dyadic count level $s^{-2}=2^j$ in (G1) using the deterministic polynomial upper allocation of §4 or §5 with this $\xi$. Use zero or another bounded fallback below the smallest level. This costs only a factor two in count granularity and gives the stated upper inequalities by approaching any strict comparison exponent from above. To handle all fixed positive integers $b$ with the same **blind** procedure in finite dimensions one can instead set $b=m$, use the corresponding grid and define $A_\pm$ with this single moving grid on all $\alpha>0$. The proof of (G6) improves with $H$, and its grid size is still polynomial. The entire endpoint argument works with this grid for oracle and calibrated procedures together. The countable exceptional set can depend on the sequence of channels. This is a leading-exponent equivalence. It does not preclude a strict collective improvement in the actual counts, or a change between observation models with different correlations.

**Why pairs can behave differently.** In Theorem 8 the independently prepared inputs to a general measurement are *pairs*. Their dependence on the unknown image is quadratic. Moreover one-pair effects in the joint experiment may be entangled. The grid mixing argument proving (G4) uses linearity in the unknown image and the freedom to choose all observables of an individual input. It does not imply an exponent equivalence between individual and pair analysis in that experiment.
