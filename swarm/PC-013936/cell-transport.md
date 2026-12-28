# From the periodic spectral cells to a random transport process

**Status.** Proved for the following auxiliary process. The input probabilities are the actual initial cell probabilities in [cell-law.md](cell-law.md). The evolution is a specified deterministic height rule. The theorem derives the continuum variational principle in this process, including the infinite spatial volume, unbounded velocities and the ordered edge limit. Equating its transport of probabilities with unitary quantum evolution in the unmeasured gas would be an additional physical hypothesis.

## Statement

Use cells of length \(\ell\) in microscopic units. Independently sample the exact signed rapidity sets of the BEC in these periodic cells, including any zero rapidity. Here “signed” includes both positive and negative rapidities, and the measures are nonnegative. Spread each cell's empirical measure **uniformly in space in that cell**. For scale \(L\), use Euler space \(\xi=x_{\rm micro}/L\), time \(t=t_{\rm micro}/L\). The initial measure on this plane of position and rapidity is
\[
 d\varrho(\xi,k)=d\xi\,d\mu_j(k)\quad(\xi\text{ in cell }j),\qquad
 \mu_j=\ell^{-1}\sum_{i\text{ in }j}\delta_{k_i}.
\]
Use both infinite half-lines of cells. Take \(\ell\to\infty,\ L/\ell\to\infty\) together, for instance integer \(\ell\) and \(L=M\ell\) with integer \(M\to\infty\). For a point \(x,t\) use relative preimages \(s_k\) in physical Euler space measured from a chosen origin, with the origin set to zero in the following equations:
\[
 \begin{split}
 Y^0_k(z)&=z+\int K(k,q)I_z(\xi)\,d\varrho(\xi,q),\\
 Y(k)&=x-v(k)t+\int K(k,q) I_{s_q}(\xi)\,d\varrho(\xi,q),\qquad
 s_k=(Y^0_k)^{-1}(Y(k)).
 \end{split}                                                           \tag{T1}
\]
Here \(I_z={\bf1}_{0<\xi<z}-{\bf1}_{z<\xi<0}\). Use the least solution among bounded corrections to \(x-vt\). The existence proof is below. The transported count in microscopic units on \([0,X]\) in Euler coordinates is
\[
 Q_L(X,t)=L\int\big(I_{s_k(X,t)}(\xi)-I_{s_k(0,t)}(\xi)\big)\,d\varrho(\xi,k).
\]
Then at every real field, for any fixed \(X,t>0\),
\[
 \lim \frac1L\log{\mathbb E}\,e^{\lambda Q_L(X,t)}
         ={\cal F}(X,t;\lambda).                                       \tag{T2}
\]
There is a stronger statement for the boundary scale. Choose the cells to have boundaries at both ends of the counted interval and write \(X_L\) for its Euler length. One may take lengths commensurate with the cells, or match the two tilings by a single cell of length in \([\ell,3\ell]\) in the middle. With \(\mathfrak F_L(X,t)=\log{\mathbb E}e^{\lambda Q_L(X,t)}\),
\[
 \lim \frac{\mathfrak F_L(X_L,1)-\mathfrak F_L(X_L,0)}{2L}=g(\lambda)
 \quad \text{for any }X_L\to\infty .                                   \tag{T3}
\]
The same holds taking \(X_L\to\infty\) **first**, at fixed \(L,\ell\), and then taking the cell and time scaling limit. Thus in (T3) the microscopic time is \(L\) and the microscopic length is \(LX_L\). No bound on a bulk \(o(LX_L)\) error is invoked. All conclusions concern this process, whose finite random counts after transport may be nonintegral.

## 1. Fast atoms in one cell

We first prove a uniform bound missing from weak convergence of a single cell. For \(s>0\) and \(R\ge0\) there is a finite \(C_s\) such that for all cell lengths \(\ell\ge1\),
\[
 \ell^{-1}\log {\mathbb E} e^{s N_{>R}}\le\frac{C_s}{(1+R)^2},\qquad
 N_{>R}=\#\{i:|k_i|>R\}.                                               \tag{T4}
\]
Constants can be uniform in the cell density parameter on a fixed compact positive interval. First fix a number cutoff \(N/\ell\le B_0\), \(N\) the number of atoms. Inserting one more positive Bethe number together with its partner, staying below the cutoff, multiplies (I3) by at most
\[
 C_{B_0}e^{-\mu(k_{\rm new})}.
\]
Here \(k_{\rm new}\) is the added positive root. To verify this bound, the determinant ratios after stripping the diagonal are bounded above and below by constants by §1 of [cell-law.md](cell-law.md). The possible zero-mode diagonal ratio between the two sets is bounded too. For the old positive roots let \(\Delta_i\) be old minus updated rapidity. Subtract the quantum-number equations (I2), with \(\ell\) as the length. Their secant system has the form
\[
 (1+\ell^{-1}\textstyle\sum_j D^+_{ij}+d_i)\Delta_i
       -\ell^{-1}\textstyle\sum_j D^-_{ij}\Delta_j
     =\ell^{-1}[\theta(k_i-k_{\rm new})+\theta(k_i+k_{\rm new})],
\]
where \(k_i\) is the updated root, \(d_i\ge0\) the zero-mode contribution and \(D^\pm\) are the averages of \(K^\pm\) on the segment of old and updated vectors. Since \(0\le D^-\le D^+\), the minimum and maximum principle gives \(0\le\Delta_i\le 2\pi/\ell\). By the counting functions both old and updated rapidities at the same quantum number \(I\) lie in
\([2\pi I/(\ell(1+C B_0)),2\pi I/\ell]\),
using the uniform derivative bound on the scattering phase. Hence \(D^-_{ij}\le C_{B_0} k_i\) by smoothness and vanishing of \(K^-(0,q)\). Substitution gives \(\Delta_i\le C_{B_0} k_i/\ell\). The change of the sum of old drives is bounded since \(|k\mu'(k)|\le4\). This proves the insertion bound.

For an added root above \(R\ge1\) necessarily \(I>\ell R/(2\pi)\), and its weight factor is bounded by \(C_{B_0}(\ell/I)^4\). Summing over such numbers gives at most \(C_{B_0}\ell/R^3\). To estimate the factorial moment of order \(j\) of the number of positive roots above \(R\) on the cutoff event, remove the \(j\) distinguished pairs, then reinsert them in the specified order. The lower bound in terms of \(I\) holds throughout these insertions. Summing (I3) first over the remaining sets therefore bounds this moment by \((C_{B_0}\ell/R^3)^j\). Summing the factorial expansion for \(e^{sN_{>R}}-1\) on this event gives a bound \(e^{C_{B_0,s}\ell/R^3}-1\).

For \(N>B_0\ell\) use the exact conditional mean \({\mathbb E}[\sum k_i^2\mid N]=cN(N-1)/\ell\). This follows from the periodic Hamiltonian quadratic form on the constant orbital, zero kinetic energy and contact probability density \(1/\ell\) for each unordered pair. Thus the remaining contribution to the expectation of \(e^{s N_{>R}}-1\) is at most
\[
 \frac{c}{\ell R^2}{\mathbb E}\,[e^{sN}N(N-1){\bf1}_{N>B_0\ell}]
 \le C_s\ell e^{-\ell}/R^2
\]
for sufficiently large \(B_0\), by inserting \(e^{N-B_0\ell}\) and using the Poisson generating function. Combine the two bounds. For \(R<1\) use the Poisson law alone. This proves (T4).

## 2. Spatial large deviations with unbounded velocities

Use the weight
\[
 \omega(\xi,k)=(1+|\xi|/(1+|k|))^{-4}
\]
and the topology of weak convergence of the **finite** measures \(\omega\varrho\). Consider a constant density parameter, or two different constant parameters on either side of the origin, with a cell boundary there. The spatial laws satisfy a good large-deviation principle at speed \(L\) with rate
\[
 {\cal I}_{\rm space}(\varrho)
    =\int_{\mathbb R} I_{\xi}(\mu_\xi)\,d\xi
    \quad\text{if } d\varrho=d\xi\,d\mu_\xi,\qquad +\infty\ \text{otherwise}. \tag{T5}
\]
Here \(I_{\xi}\) is (I1) for the positive restriction at the local reservoir, infinite unless the full measure is even and has no atom at zero. It equals (6) for the density in the measure \(dk/(2\pi)\). The zero mode of a finite cell has mass at most \(1/\ell\) per unit length, so [the cell theorem](cell-law.md) applies also to the full rapidity measure by reflection and this deterministic bound.

Here are details for the noncompact spaces and the increasing number of cells. Assume cell widths in Euler units are at most one, as is eventually true. For each \(s>0\) the total mass \(\|\omega\varrho\|\) has log exponential moment at parameter \(Ls\) bounded by \(C_s L\). The same bound for mass outside squares of growing radius has coefficient tending to zero. Indeed, in a cell at distance \(r\ge1\) split off \(|k|>r^{2/3}\) and apply (T4). For lower rapidities \(\omega\le C(1+r)^{-4/3}\), so use the Poisson exponential moment. Cauchy–Schwarz and independence give a summed bound of order the integral of the summable spatial majorant \(C_s(1+r)^{-4/3}\) times \(L\). On bounded spatial intervals the rapidity tail follows from (T4). These estimates also hold for any arrangement of the two reservoir parameters. They give almost sure finiteness and exponential tightness. For the latter impose a mass bound and successive bounds \(1/j\) on masses off compact squares chosen by exponential Markov with \(s\) large enough for rate \(A+j\) at step \(j\). The closed tight bounded set is compact, and \(A\) is arbitrary.

For a continuous compactly supported test \(F(\xi,k)\) paired with \(\varrho\), the limiting log moment divided by \(L\) is
\[
 \int \Lambda_\xi(F(\xi,\cdot))\,d\xi,\qquad
 \Lambda_\xi(f)=\sup_\mu\{\mu(f)-I_\xi(\mu)\}.
\]
Indeed take the cell average of the test in space, use the cell Laplace principle and sum. The convergence is uniform on compact sets of bounded tests in the sup norm. To see equicontinuity, the cell log moments per unit length are convex and uniformly bounded in absolute value on sup balls by the Poisson law and Jensen's inequality, hence uniformly Lipschitz on smaller balls by one-dimensional secants. The family needed is precompact by continuity. This also proves the asserted Riemann convergence for the two reservoirs separately.

The dual over such tests is (T5). We give the justification. The one-cell rate is lower semicontinuous and convex in the measure, by goodness and convexity of relative entropy in the perspective \(h\,{\cal D}(\rho/h\Vert n)\) with \(h=1+K\rho\) affine. Extend it by infinity off its domain. Convex separation of its closed epigraph gives its dual representation with bounded continuous tests in the weak topology. Compactly supported tests suffice since truncations of a bounded test outside a large compact set converge uniformly in integration on each rate sublevel, and only a fixed sublevel matters on a sup ball. The latter follows from the Poisson mass bound \(I_\xi(\mu)\ge b\|\mu\|-d_\xi(e^b-1)\) for every \(b>0\). We can take a countable dense family of these compactly supported tests together with zero. A finite spatial dual forces the spatial marginal locally to be absolutely continuous. Otherwise a nonnegative test of arbitrarily large height, equal to this height on a compact subset of positive mass with null spatial projection, can be supported in an arbitrarily small spatial neighborhood there, with the cost controlled by the Poisson bound on \(\Lambda_\xi\). Disintegrate in \(d\xi\). On bounded spatial intervals take pointwise maxima of the first finitely many dual expressions including zero. A measurable selection among these tests can be approximated by continuous spatial combinations in \(L^1\) of \(d\xi\) plus the spatial marginal, using bounded continuous approximations of its finitely many indicator functions. Use the uniform Lipschitz bound on \(\Lambda_\xi\). Monotone convergence over the maxima and intervals proves the dual equality. The exponential Markov argument by finite covers as in [cell-law.md](cell-law.md), now using exponential tightness in the weighted topology, gives the closed-set upper bound.

For the lower bound, take a finite-rate target. Outside a large bounded spatial interval the weighted mass of the target and the expected weighted mass of the sample are both small, uniformly in the scaling, by the tail estimates for the latter. Restrict to bounded spatial intervals with edges aligned to cells, discarding boundary cells if needed. Approximate the target there by spatial averages over a finite partition respecting the reservoir boundary. The total rate cannot increase by Jensen's inequality. Weak convergence as the partition is refined follows by testing, first on compact rapidity ranges and then by the finite total mass on the spatial interval. For a fixed such approximation constrain each cell wholly in a block to a weak neighborhood of the block average. For any prescribed finite set of bounded continuous tests on the weighted space the neighborhoods and partition can be chosen to give the required accuracies. On compact rapidity sets use uniform continuity in space, and control the tails by including the constant test and a rapidity cutoff in the cell neighborhoods. There are only finitely many block values. The cell lower estimates multiply by independence, giving a cost per \(L\) at most the sum of the block rates times their widths, up to arbitrary tolerance. Cells meeting the finitely many endpoints have total expected mass tending to zero. They and the exterior may be constrained to have small weighted mass at probability bounded away from zero by Markov's inequality, independently of the other cells. This proves the open-set lower bound. The dual representation and exponential tightness give goodness.

## 3. Height solutions, a priori estimates and continuity

The estimates below apply both to the samples and to finite-rate profiles. In either case \(Y^0_k(z)\) is continuous in \(z,k\), strictly increasing in \(z\) with lower slope one, and onto. Rectangles bounded in space and unrestricted in rapidity have finite mass. For the samples this follows directly from the construction. For finite rate it follows also from (T5). Graphs of continuous functions \(\xi=s_k\) have zero mass since the joint measure has a density in the limit, and since samples are spread uniformly in each cell with fixed discrete rapidities.

Set \(\kappa=2/c\), \(b_0=1/(2\kappa)\), and introduce for \(0<\delta\le1\)
\[
 \begin{split}
 U_\delta&=\sup_{n=0,1,\dots}
 \big[\varrho\{n-1\le|\xi|\le(1+\delta)(n+1)\}-b_0 n\big]_+,\\
 A&=2t(1+1/\delta),\qquad
 V_A=\varrho\{|\xi|\le A(1+|k|)\}\le(1+A)^4\|\omega\varrho\|.
 \end{split}
\]
For every prescribed \(s>0\) choose \(\delta\) sufficiently small. Then
\[
 {\mathbb P}\{U_\delta>r\}\le C_s\exp[L(C_s-s r)] .                     \tag{T6}
\]
In fact the shell mass is bounded by the mass of whole cells meeting it, with \(L\) times this mass Poisson of mean at most \(L d_{\max}(2\delta n+C)\). Choose \(2\delta d_{\max}(e^s-1)<s b_0/2\) and sum the resulting geometric bound. For a finite-rate profile use the integrated Poisson dual bound of §2 on each shell to see that \(U_\delta\) is finite for a suitable \(\delta\).

For a bounded-correction solution let \(D=\sup_k(|s_k|-2t|k|)_+\), finite since \(|s_k|\le |Y(k)|\). Subtract \(Y^0_k(s_k)\) in (T1) to get
\[
 s_k=x-v(k)t+\int K(k,q)\big(I_{s_q}(\xi)-I_{s_k}(\xi)\big)\,d\varrho(\xi,q).
 \tag{T7}
\]
Approach the supremum defining \(D>0\). For \(s_k>0\) only \(s_q>s_k\) contributes to an increase and the contributing positions satisfy \(D-1\le|\xi|\le D+2t|q|\) once the supremum is approached to within 1. For \(s_k<0\) use the opposite sign. Positions with \(|\xi|\le(1+\delta)D\) in this set are covered by the shell \(n=\lfloor D\rfloor\). The others satisfy \(|\xi|\le A|q|\). It follows that
\[
 D\le |x|+\kappa(b_0D+U_\delta+V_A),\qquad
 D\le2(|x|+\kappa U_\delta+\kappa V_A).                                 \tag{T8}
\]
In particular this bound has an arbitrarily fast exponential tail as the threshold increases, by choosing \(\delta\) for each desired rate.

For existence take \(D_0\) larger than the final right side in (T8) and use the lower and upper trial functions \(Y^0_k(\pm(D_0+2t|k|))\). The same shell argument at these trials shows that the increasing update in (T1) maps the order interval into itself. After one update the corrections to \(x-vt\) are bounded, since the cone \(|\xi|\le D_0+2t|k|\) has finite mass. Iterate from below. The increasing limit is a solution by dominated convergence on that cone. For clarity the updates after the first have equicontinuous corrections by smoothness of \(K\); thus the limiting graph is continuous and has zero measure, justifying convergence of the indicators. Every bounded-correction solution was bracketed by (T8), so the limit is the least such solution, independent of the chosen barriers. The construction is measurable by iteration. Using common barriers proves ordering in \(x\). At \(t=0\) the unique solution is \(s_k=x\): any bounded range of \(s\) has a spatial marginal of finite mass without atoms, so at an approximating maximum or minimum of \(s_k\) the integral in (T7) cannot increase the supremum or decrease the infimum, respectively. Translation of the origin changes \(Y^0,Y\) by the same rapidity-dependent constant (and physical coordinates by the translation), preserving this least-solution rule and (T7).

At a finite-rate limit the solution is unique. Indeed transform the density \(d\mu_\xi=\rho(\xi,k)\,dk/(2\pi)\) into the even filling \(m=\rho/(1+K\rho)\), and take \(f_k(Y^0_k(\xi))=m(\xi,k)\). For almost every \(k\), \(Y^0_k\) is absolutely continuous on compact intervals with derivative \(1+K\rho\), and has Lipschitz inverse. Changing variables identifies its cost with (9) and (T1) with (8). The relaxed uniqueness proof in §2 of [interval.md](interval.md) applies.

Consider any sequence of samples or finite-rate measures converging in the weighted weak topology to such a finite-rate measure, with uniformly bounded \(D\) at the observation points. Then the counts divided by \(L\), or the individual signed transfers in Euler units, converge to the limiting ones. Indeed \(Y^0\) converges locally uniformly by weak convergence, continuity of the limiting spatial marginal and the uniform kernel bounds. More explicitly one can first restrict to compact rapidities, use a finite grid in \(z,k\) and monotonicity in \(z\), then discard tails using tightness on bounded spatial intervals. The \(Y\)'s have locally uniformly convergent subsequences by (T1) and the bounded mass on the common cone. The inverses then give local uniform convergence of the \(s_k\)'s. The graph of the limiting \(s_k\) has zero measure. On compact sets the difference of the varying indicators from the limiting ones lies in arbitrarily narrow neighborhoods of that graph; weak convergence bounds the mass of those neighborhoods. Outside compacts the common cone ensures that the weight is bounded below, so tightness controls the error. This passes (T1) and the signed counts to the limit. Uniqueness identifies every subsequence.

## 4. Applying the Laplace principle

Let \(Z\) denote any one of the signed integrals of \(I_{s_k}\) in Euler units, at fixed observation points. Its absolute value is bounded by the mass of the cone \(|\xi|\le D+2t|k|\). For each \(s>0\) we have
\[
 {\mathbb P}\{|Z|>r\}\le C_s e^{L(C_s-sr)}                              \tag{T9}
\]
with constants independent of \(L\) for cell widths at most one. Indeed the part with \(|\xi|>2D\) is contained in \(|\xi|\le4t|k|\) with the exponential moments of §2. For the rest split off \(D>\epsilon r\), controlled by (T8) at any desired rate. For \(D\le\epsilon r\), the total mass inside \(2\epsilon r\) is bounded by a Poisson variable divided by \(L\), with mean before division at most \(Ld_{\max}(4\epsilon r+C)\). Use exponential Markov first with a parameter sufficiently larger than \(s\), then \(\epsilon\) sufficiently small. The same argument bounds the sup correction to \(x-vt\) by (T1). All estimates also hold for finitely many fixed observations, by a union bound. They imply that contributions of arbitrarily large \(|Z|\) to fixed exponential moments are negligible at speed \(L\) by integration of the tail.

We spell out the application of (T5) since there is no appeal to continuity on arbitrary profiles. For the upper bound restrict to bounded observations, bounded \(D\), and a compact set of initial measures. For any fixed desired exponential error these restrictions are legitimate by (T9), (T8), exponential tightness and Cauchy–Schwarz. Partition the bounded range of the scalar observable into short intervals. Take the closure in the compact set of the initial profiles yielding a value in each interval under the restrictions. Every finite-rate point of that closure has its value in the closed interval by the final paragraph of §3. Apply the closed-set upper bound to these finitely many sets and shrink the interval lengths. For the lower bound take a finite-rate point. Choose a bound on \(D\) with exceptional probability of strictly larger exponential cost. A sufficiently small neighborhood of the point, restricted to this bound, gives values arbitrarily close to the limiting observable by the same sequential continuity. Apply the open-set lower bound before subtracting the exceptional probability. This proves the supremum formula of the Laplace principle.

For the count that supremum is at most (16) by the change of variables of §3. It is at least (16) by the saturating profiles of §4 of [interval.md](interval.md), which have finite rate and belong to the weighted space: their densities have a uniform fourth-power rapidity envelope and \(\int \omega(\xi,k)d\xi=O(1+|k|)\). This proves (T2). The same reasoning applied to a transfer at a step in density gives (34), with its diagonal value \(g\) attained by the regular trial in [memory.md](memory.md).

## 5. Two distant edges before or during the time limit

Use \(t=1\). By §3 the initial count at aligned ends is exactly the sum of the interval cell numbers. Weighting by its exponential and dividing by its mean exponential changes the independent Poisson number law **exactly** to parameter \(d e^\lambda\) for the inside cells and leaves every conditional rapidity law unchanged. Moreover
\[
 Q_L(X_L,1)-Q_L(X_L,0)=L(Z_{\rm left}+Z_{\rm right})
\]
where the two inward transfers are evaluated by (T1) in coordinates based at the respective ends. At the left end this is minus the integral of \(I_{s_k(0,1)}\); at the right end use simultaneous reflection of position and rapidity, with the origin moved there. This follows by subtracting the initial signed heights in the count and using translation of (T1). Reflection preserves the equation and the counting orientation after changing the inward direction. A minor point for the least-solution convention is addressed just below. Both reference inputs therefore have density step \(d,d e^\lambda\).

Reflection reverses the order of possible solutions. Thus for the reflected right edge use the **greatest** solution in its inward coordinates, obtained by iteration from above, to represent the original least solution exactly. All bounds, continuity at finite-rate points and Laplace estimates hold verbatim for this choice. This distinction has no effect on the limiting solution.

If \(X_L\to\infty\) jointly with \(L\), the pair of measures in the two reference frames is exponentially equivalent in the weighted weak topology to two independent infinite density steps. To construct the coupling use the actual inputs up to distance \(X_L/3\) from each end, keeping only whole cells there, and fill the remainder independently. The copied cells are disjoint, with the correct step laws. The weighted total variation errors are bounded by sums of exterior weighted masses. For any fixed error threshold their probabilities have arbitrarily large exponential rate by §2, first choosing the moment parameter and then taking \(X_L\) large. Consequently the joint input has the sum rate (T5). This follows also directly by applying the upper bound on closed neighborhoods and the lower bound on interior balls, using goodness and subtracting the coupling error. Independence gives the sum rate for the comparison pair by rectangle lower bounds and finite covers of compact sets for the upper bounds. Apply §4 in the two frames. Both powers of the initial count have already canceled, and the two identical diagonal transfer suprema give (T3).

Finally hold \(L,\ell\) fixed, and separate the ends. The same coupling gives convergence of the actual **transfers** to the independent pair in probability. To check this without any continuum continuity assumption on discrete samples, take a large fixed \(H\) bounding the sup corrections to \(-v\) in all four height equations, with high probability by §4. On that event \(|s_k|\le H+2|k|\) for every solution in this correction bound. In each input only finitely many cell atoms can contribute inside this cone almost surely. Indeed the mass of the slightly enlarged cone with \(H\) increased by the maximal cell width has finite expectation by (T4), and each cell atom meeting the original cone contributes its full spread mass \(1/L\) in the enlargement. In particular the probability of any such atom beyond the coupled region tends to zero by the uniform tail estimate, also for the actual inputs as \(X_L\) changes. On the event of no such atom and the correction bound, the fixed-point equations for the coupled and actual inputs **agree throughout this bounded set of trial \(Y\)**. To see it, the indicator for each contributing position \(\xi\) can be evaluated by comparing \(Y(k)\) to \(Y^0_k(\xi)\), and \(Y^0_k(\xi)\) uses only the common input between 0 and \(\xi\). The least solutions are therefore equal, since each is a solution for the other input. The same holds for the greatest solutions on the reflected side. Their signed counts coincide. Taking \(H\) large proves convergence in probability in this coupling. At fixed \(L,\ell\), (T9) with a larger moment parameter gives uniform integrability of the exponentials (for fixed finite cell width enlarge the harmless constants). The normalized generating function thus converges to the product of two independent single-edge generating functions. Applying §4 to each in the cell and time scaling limit proves the ordered version of (T3).

The construction supplies one precise sufficient dynamical hypothesis for the quantum prediction. Agreement of the quantum and sampled **boundary log ratios up to \(o(L)\)** would suffice. Exact initial probabilities, or even a fixed-ratio hydrodynamic result with an error only small compared with the interval length, do not by themselves give that dynamical estimate.
