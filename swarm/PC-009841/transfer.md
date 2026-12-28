# Weight accuracy after selection of the fitted field

**Proved analytically, using the sign certificate in twocopy.md.** At any positive critical point $\alpha(3+\rho)=2$ there is a neighborhood in which the full lossless threshold law has a polynomial sampler to any fixed TV and Haar tolerances. Here we prove the part on the **strictly positive information** side, $\beta>1$. The constants can depend on the fixed point on that side. In particular this gives an open set of fixed parameters where exponential separation from the averaged distribution and efficient generation hold simultaneously.

We prove the following more precise evaluation statement. For every fixed $B>0$ there is a worst-case polynomial randomized algorithm for a nonnegative weight on the supplied mask such that
\[
                   \mathbb E_{U,\mathrm{coins}}
                         \sum_S|\widehat P_U(S)-P_U(S)|\le m^{-B}
                                                                    \tag{1}
\]
for all large sizes. Active counts can have bounded rounding errors. Apply [growth.md](growth.md) with $B=12$ to obtain the sampler. Our proof of (1) will use a coarse spectral initialization to limit multiplicities and a finer initialization to obtain the requisite accuracy in empirical law. It does not suppose that a fitted root makes the remaining network conditionally Haar.

Use $v$ for the scalar on the grid of [alignment.md](alignment.md), playing the role of $a$ in [packet.md](packet.md). Use the field coordinates $w=\sqrt d A$, with the corresponding rescaling of $M$, in the change of variables only. Let $F_v$ be (1) of alignment.md in these scaled coordinates, $J$ its real Jacobian. In the rest of the file a **record** always satisfies the conditions in Section 1 of packet.md with small fixed tolerances, including (3) there with a fixed constant. We shall make the tolerances on the empirical data and on $|v-a|$ as small as necessary. The ultimate width on the grid can be any sufficiently small **fixed** positive number, as in Section 4 of alignment.md.

## 1. Two initializations can be used together

Call one choice of prefix $f$ and fixed number $j$ of refinements in [efficient.md](efficient.md) a pilot, using its output field in the $w$ scale. For every $\epsilon>0$ we can choose a fixed pilot $(f_0,j_0)$ with $f_0\beta>1$ such that for all $f_0<f<1$ and sufficiently large fixed $j$ depending on $f$,
\[
    \limsup_m\mathbb E\min_{\pm}
                  \|w(f,j)\pm w(f_0,j_0)\|_m^2<\epsilon .         \tag{2}
\]
Here $\|w\|_m=\|w\|/\sqrt m$, the expectation is on the true mask, and prefixes are nested. In particular, after fixing the first pilot we can obtain arbitrarily small errors in the empirical law and the residual using the second. Ties and failures at initialization can use bounded-norm fallbacks as in that file.

To prove this, use the **same** auxiliary pilot measurements of heterodyne fraction $g\in(0,1-f)$ outside both prefixes, with a common unread block of asymptotic fraction $1-f-g$. Generate threshold bits through the larger prefix only. This jointly realizes both auxiliary experiments of Sections 2–4 of efficient.md by restriction. The conditional expectations of the heterodyne coordinates on the common unread block are projections onto nested data spaces. Thus the expected squared difference, per such coordinate, tends to $Q_*(f,g)-Q_*(f_0,g)$ by (2) of iteration.md and permutation symmetry. By (11) of efficient.md and the triangle inequality in root mean square, the two auxiliary iterates, with their respective linear warm-ups and refinements, have a limiting upper bound on this block equal to the sum of
\[
  \sqrt{Q_*(f,g)-Q_*(f_0,g)},\qquad
           \sqrt{Q_*(h,g)-q_{t,j_h}(h,g)}\quad(h=f,f_0)
\]
in root mean square. The last quantities are the respective scalar gaps in (11) there after $t$ warm-up steps.

The same expected squared distance per site holds in the size limit on the **whole** vector. Here are details to exclude a factor $1/(1-f-g)$ in this inference. For polynomial updates and fixed depths interlace the two lists of products in Section 3 of iteration.md, using the two prefix types and the additional heterodyne and unread types. Introduce independent noises at each query as there. Every adjoint-query residual is orthogonal in the limit to all forward residuals, since the Gaussian integration by parts works with any preceding residual and the update uses only its own previous field. The converse step uses the same centered input filters. Thus the joint field coordinates each have the form $a_t W+Z_t$, with jointly circular residuals independent of base variables and site type on the positive channel interval. This includes sites in the prefix difference, where the shorter algorithm ignores the label. Consequently the difference of the whole and common-block squared-distance averages has limiting mean **zero** for every parameter on that interval. Polynomial continuation applies to this difference, with the update centering constants from the respective scalar recursions. Interpolation in the independent noise scale then gives the same zero limit at noise zero. The argument needs no inversion of a degenerate joint limiting Gram matrix. For the ideal updates, approximate both trajectories in mean squared normalized norm by polynomials as in Section 4 of efficient.md. For each fixed pair of fractions and $g$ this also works on the common block, taking approximation errors to zero before changing fractions. This proves the equality of limits in the required bound.

Now take $t\to\infty$ and then $g\downarrow0$. The fields from the data alone agree with the auxiliary ones up to respective signs with vanishing error by (10) of efficient.md and propagation through fixed refinements. The data-only marginal is the true prefix law. Their normalized norms are bounded for fixed specifications, so convergence in probability in that comparison suffices for the upper bound on the limsup of the expected minimum squared distance, by truncation. By continuity of $Q_*$ at $g=0$ for these supercritical prefixes and monotonicity in $f$, the first square root can be made uniformly small by $f_0$ near one. The other two can be made small by choosing the respective refinement depths after their fractions. This proves (2).

We will use (2) with high fixed probability by Markov. The simultaneous conclusion with the slack required by field.md and alignment.md transfers to failure smaller than every inverse polynomial by (13) of [field.md](field.md). In detail, intersect the event before amplification with closeness of the two pilots and the finite-list regularity conditions of Section 7 there for **both** fixed pilots. By the choices in (2) and by that proof its probability can be kept above $0.95$. The gap event on new data holds for each specification with the same type of failure bound. The perturbation proof there applies to both, allowing separate signs throughout. Use fixed margins in the distance comparison. Thus this use of two pilots does not require rates of convergence in the auxiliary iteration theorem.

## 2. The integration formula

At fixed $v,S$, sum over the regular roots of $F_v(w)=0$ with the stated record restrictions. In this file the symbols $Y$ and $w'$ in a conditioning argument are as in Section 2 of field.md, with $B=M_v(w)-cw$ in scaled coordinates and $L$ the input multiplier of $H_v$. Let $\rho_v(w;0)$ denote the Lebesgue density at zero of $F_v(w)$ for fixed $w$ and Haar $U$. For nonnegative measurable $G$ supported on these records,
\[
       \int dU\sum_{w} G(U,w)
         =\int dw\,\rho_v(w;0)
                \int d\pi_w\int dV\,|\det_{\mathbb R}J|G(U,w).
                                                                    \tag{3}
\]
In the right hand side condition on $w'=w$. The probability $\pi_w$ draws the constrained input $Y$ and the additional image column from Section 2 of field.md. The remaining $V$ is an independent Haar completion prior to the determinant weight. A record restriction on these variables is included in $G$. Use zero on either side outside the indicated regular region.

We justify the density and disintegration **at** zero. At fixed $w$, first draw $Y=U^\dagger B$ uniformly on its sphere. On the region in question the three squared length fractions in the active real and imaginary and inactive sectors are in a compact subinterval of $(0,1)$, and the cosine of the angle of the two active lists is in the interior of $(-1,1)$, by (4) of field.md and continuity in $v$. They are smooth coordinates (two independent fractions and the cosine) together with frame variables. They determine
\[
            \operatorname{Re}B^\dagger w'/m,\quad
                      \|w'\|^2/m,\quad \operatorname{Im} B^\dagger w'/m
\]
by a nonsingular smooth map. Its first two rows use the Vandermonde system with the three distinct multipliers, and the last uses the active cross product with the difference of their multipliers. The conditional perpendicular component of $w'$ is uniform on the sphere in $B^\perp$ with radius bounded below by a fixed multiple of $\sqrt m$. Its direction is a free sphere coordinate because the remaining Haar map sends the input perpendicular direction there. These coordinates give a submersion to $w'$ with smooth density, and fixing them leaves exactly the conditional laws just described. Given $Y,w'$ one can reveal the third image uniformly and complete the isometry by invariance. This remains true as a choice of smooth local conditional law at the specified point. The frame orientations may be parametrized in local charts. Applying ordinary changes of variables on the incidence manifold gives (3). Equivalently insert a normalized approximate delta at $F_v=0$ times $|\det J|$ and take its radius to zero, first on continuous tests in relatively compact charts with $J$ invertible. Integration in $w$ gives the root sum by the inverse function theorem. Integration in $U$ gives the right hand side by the above coordinates. A partition of unity and exhaustion give the measure identity, hence the nonnegative version. We count a root once for each grid value at which it occurs.

Let $\mathcal L(V)=\sum_i\log\max(s_i(J),\kappa_0)$ with real singular values $s_i$ and a sufficiently small fixed $\kappa_0>0$. Put $M_0=\mathbb E_V\mathcal L$. Uniformly on the records we have
\[
 \begin{split}
    |\det J|&\le e^{\mathcal L},\qquad
    \Pr_V(|\mathcal L-M_0|\ge t)\le C e^{-c t^2},\\
    |M_0|&\le \epsilon_0 m                                      \tag{4}
 \end{split}
\]
for any desired $\epsilon_0>0$ by taking the empirical and scalar tolerances small enough. Equality in the determinant bound holds if $\|J^{-1}\|\le 1/\kappa_0$. Indeed by the squared singular value perturbation inequality (the sum of squared changes of the singular values is at most the squared Frobenius change of the matrix), $\mathcal L$ is $O(\sqrt m)$-Lipschitz in Frobenius distance. Use Haar concentration as in stability.md. For the mean, the conditional matrices differ from a complementary block and a bounded block by bounded rank. The complementary multiplier and the compression of $D$ satisfy Section 4 of stability.md, with vanishing trace errors as the tolerances tend to zero. Section 5 there gives the limiting singular law, with log integral zero and a fixed limiting lower spectral bound for the singular values. Choose $\kappa_0$ below that bound. The clipped log is bounded and continuous on the common compact interval. This proves (4) by subsequences. In particular $e^{\mathcal L-M_0}$ has bounded moments of every fixed order.


We shall use one global bound for the records. For any $\eta>0$, by making the fixed tolerances small enough, at every grid point
\[
           \sum_S\int dw\,\rho_v(w;0)\int_{\rm records}
                      d\pi_w\, e^{M_0}W_*\le e^{\eta m}.          \tag{5}
\]
To see the exponent, first use the independent bit probability $P_{\rm ind}(S)$ with vacuum parameter $d$ in place of $e^{M_0}W_*$. As in Section 5 of field.md, the bit-weighted volume for $w$ is at most
$(\pi\mathrm e q)^m e^{m(-\phi(-\log\gamma)+o(1))}$, where errors here can be made arbitrarily small at large size by the fixed tolerances. At fixed $w$ the density from (3) satisfies
\[
   \rho_v(w;0)
    \le (\pi\mathrm e r_0)^{-m}
       \exp\left[m\left(\left\langle\log\frac{z C_{\rm cov}+\tau}{z+\tau}
                                  \right\rangle+o(1)\right)\right],
                 \qquad r_0=q\gamma/(z+\tau).
\]
Indeed the Dirichlet density of the fractions gives the displayed log average by (4) and Section 5 of field.md. Independently, the cosine density proportional to $(1-u^2)^{(k-3)/2}$ is polynomially bounded by Stirling. Changes of the three scalar coordinates to the real and imaginary parallel coordinates and the perpendicular squared radius cost at most a polynomial by the interior bounds. For a squared radius $R^2$ the Lebesgue element in the complex $(m-1)$-dimensional complement per unit squared radius and unit normalized sphere measure is $\pi^{m-1}(R^2)^{m-2}/(m-2)!$. Its reciprocal gives the remaining factor since $R^2/m$ is arbitrarily close to $r_0$. This is a density estimate, with no loss from a vanishing tube width. Combining these terms gives $-\mathcal I$ in the normalized log by (10) of field.md.

Finally $\log(W_*/P_{\rm ind}(S))/m=\mathcal I+o(1)$. At the target law, write $t=1-a$, use (2) and (8) of packet.md and cancel $-\mu+a\mathbb E |M|^2=-\ell$ against the amplitude term in the log, since at each site it is $t|A|^2+\log P_i-\log t$ in the sum defining $\Phi$ after the $a|M|^2$ term, also at vacuum. The resulting expression is
\[
       -\tfrac\alpha2\log(1+s)+ f(x)-x\log a-\log t
                                            +\phi(-\log\gamma).
\]
It equals $\mathcal I$ by (1) of entropy.md, $D(1-z,x)=-x\log a-(1-z)\log t$, and $K'(z)=-\log\gamma$. All required log tests are continuous with at most quadratic growth. Together with (4) this proves (5).

## 3. A moment for changing the measure

In addition to $P^{\rm win}$ from packetspin.md define $P^{\rm pin}$ by retaining in (6) of packet.md just the **total** equal to the sum of the nearest even integers to $mx$ and $m\mu$, including every split of that total. We have, for some fixed $h>0$ and $C$,
\[
    \mathbb E_V P^{\rm pin}\ge m^{-C} W_*,\qquad
    \mathbb E_V (P^{\rm win}+P^{\rm pin})^{1+h}
                                     \le m^C W_*^{1+h}.           \tag{6}
\]
The lower bound is exactly the proof of (11) of packet.md. The pinned total can fall outside the evaluator window. For the upper bound, the estimates of radial.md apply also to that total. Its density is arbitrarily close to $\rho$ by the record conditions. The local estimates there do not require a condition on the total. The outer exponential loss in Section 3 there persists with sufficiently small fixed slack on its density, by the same compactness contradiction with tolerances tending to zero.

For details, in the local region write
\[
           D_m^2=m\{(r/m-x)^2+(L/m-\mu)^2+\sin^2\theta\}.
\]
For the vector integrand $u(V)$ of (5)–(6) of packet.md including all prefactors, let $Y=\|u(V)\|^2/W_*$. By radial.md $\mathbb E_V Y\le m^C e^{-cD_m^2}$. When $D_m^2\le c' m$ for sufficiently small fixed $c'$, we also have
\[
                       \mathbb E_V Y^2\le m^C e^{C D_m^2}.       \tag{7}
\]
We give the argument since a tail bound in unweighted mean alone would not suffice for (3). Take the **same** packet on both sides in (2) of packetspin.md, $s=r$, using the original $v$ of this record as number parameter and trial (10) of packet.md. The log of the prefactor for $Y$ is bounded above by $O(\log m+D_m^2)$ by the stationary derivatives in packet.md and bounded Hessian on the local range. The total squared perturbation of the map data from the central values, up to the common phase, is $O(D_m^2)$. Thus the errors in (9) of packetspin.md are now at most
\[
        C(\log m+D_m^2)+C\sqrt m\,D_m(|\sigma|+|\delta|).
\]
This follows by precisely the small and large site split there. The number discrepancy in the transform costs the same linear error. For $J\le c_0 m$ the bound on the measurement term in (5) there persists with the factor $e^{C D_m^2}$ by Young's inequality and a small loss in the strict gap (3) there. The dimension and input bounds use the common density $r/m$ in place of $x$, so they also persist with arbitrarily small slack by decreasing $c'$. Beyond $c_0m$ the finite strict gaps in (6) there persist by continuity of the input rates on the closed count range, including end spins, and the finite trial tilts in the measurement estimates. Here $c_0$ can be chosen after fixing the point, then $c'$ decreased as necessary. Summing (4) there proves (7).

By interpolation, $\mathbb E Y^{1+h}\le(\mathbb E Y)^{1-h}(\mathbb E Y^2)^h\le m^{C'}$ for sufficiently small fixed $h>0$. On the rest of the local range use the exponential first-moment loss with $D_m^2>c'm$ and the uniform bound $Y\le e^{C m}$ from bounded column norms and the coherent expansion. For the outer range of radial.md apply the same interpolation with the crude bound directly to the squared norm **after** the angle integral, using (1) there and the physical sector bound one before division by $W_*$. Here $|\log W_*|=O(m)$ throughout. Decrease $h$ if necessary. Minkowski in $L^{2(1+h)}(dV)$ on the vector integrals and polynomially many sums proves (6).

Given any arbitrarily large fixed $A_1$, choose the accuracy of packetspin.md sufficiently high, and clip its nonnegative estimate $\widetilde P$ also at $m^{C_1}W_*$ for a sufficiently large fixed $C_1$. By (6) this costs at most $m^{-A_1}W_*$ in mean absolute error after increasing $C_1$. The clipped error has $(1+h)$-moment bounded by $m^{C_2}W_*^{1+h}$ for some fixed power. Therefore for **any** desired fixed $A_2$ we may achieve
\[
    \mathbb E_{V,\mathrm{coins}}|\det J|\,|\widetilde P-P^{\rm win}|
                                  \le m^{-A_2}e^{M_0}W_*.        \tag{8}
\]
Indeed on $\mathcal L-M_0\le\log m$ pay a factor $m$ and use the mean bound. The complement costs less than every inverse power by (4), (6) and Hölder, even with the exponential of the centered log. Likewise, on a completion event of probability at most $e^{-c_1 m}$ the same left side restricted to that event is bounded by
\[
                         e^{-c_2 m}e^{M_0}W_*                    \tag{9}
\]
for all large sizes, where $c_2>0$ depends on $h,c_1$ and can be chosen independently of the polynomial powers. Use Hölder with exponents $1+h$ for the error and $2(1+h)/h$ for each of the centered exponential and the indicator. These estimates also hold for a real output clipped further to the physical range.


## 4. Controlling the number of roots that are charged

Fix constants in the following order. At these physical parameters fix a bound on $\|J^{-1}\|$ and a sparse compression tolerance as in (5) and Section 4 of field.md, giving local uniqueness in a ball of some fixed radius $b$ in normalized norm at a root satisfying those bounds. On each record these bounds hold with conditional probability $1-e^{-c_3m}$ in $V$ for sufficiently small record tolerances. Indeed, after the third image is given, its required properties for the proof of (5) are supplied by the record. They are small mass on sparse coordinate sets, and approximations to the finite compression entries from their limits, which follow by joint empirical convergence with second moments and bounded derivatives. In particular the third direction is asymptotically independent of the other two in that computation. The remaining probability estimates are precisely on the complementary Haar isometry. Changing $v$ a sufficiently small fixed amount preserves the same bounds with slack by the proof in Sections 2–4 of field.md. The trace and variance limits, all finite Gram entries and the two determinants there are continuous at the specified data. Take $\kappa_0$ in (4) small enough for equality on this event.

Choose the coarse pilot in Section 1 so that the later fine root can be required within $b/20$ of it up to sign, with slack for amplification. This uses (2) with sufficiently small fixed $\epsilon$, and the arbitrarily small movement from the fine pilot to the root by Section 7 of field.md and Section 4 of alignment.md. Require also the top eigenvalue and gap tests for this coarse pilot with fixed positive margins as in field.md. Define the **inner test** to be distance at most $b/10$ up to sign and these spectral tests, with margins chosen for successful actual computations. Define the **outer test** with distance $b/4$ and weaker positive margins. A fixed Frobenius neighborhood of any completion passing the inner test passes the outer one. The radius can be chosen uniformly, because the string is fixed, the spectral line and the normalizations vary Lipschitzly on the gap event up to sign, and the number of refinement steps is fixed with Lipschitz maps. For the spectral assertion one can apply the residual bound on the orthogonal complement of the perturbed top line using the gap and the operator norm perturbation. The completion distance is exactly the corresponding Frobenius change of the full circuit.

Choose $c_1>0$ small enough for the following dichotomy. If the conditional probability of the inner test in $V$ is at least $e^{-c_1m}$, then the probability of failing the outer test is at most $e^{-c_4m}$ for some $c_4>0$. Indeed the distance to the inner event is 1-Lipschitz. By Haar concentration its mean must be below half the fixed neighborhood radius for $c_1$ small enough, and another application proves the assertion. Call these records common and the others rare. Neither their classification nor the sparse compression test has to be computed.

For every common record, restrict the conditional integral to the outer test and the stated conditional stability bounds. Then
\[
       \mathbb E_V\mathbf1_{\rm restricted}|\det J|P_U(S)
                                 \ge m^{-C_3} e^{M_0} W_* .      \tag{10}
\]
To see this take also $\mathcal L-M_0\ge-\log m$ and use $P_U(S)\ge P^{\rm pin}$. All excluded sets have total probability smaller than every inverse power, so their contribution to the unweighted pinned mean is negligible by (6). Use (4) with equality for the remaining determinant. Critically, at any fixed $S,U,v$ there are at most **two** roots in this restricted integral, since each is within $b/4$ of one of the two signed pilot values and admits uniqueness within radius $b$. This uses the bound on the averaged derivative on the segment from the first root, proved in Section 4 of field.md. Thus by (3), (10) and normalization of the physical law,
\[
        \sum_S\int dw\,\rho_v(w;0)\int_{\rm common}
                           d\pi_w\, e^{M_0}W_*\le 2m^{C_3}.      \tag{11}
\]
The exponent here depends only on fixed bounds in the pinned calculation. By (8), (11) gives any desired inverse polynomial accuracy after integration on the common records. For rare records use (9) on the inner test, then (5) with $\eta<c_2/2$. This gives exponentially small total error there. The order is legitimate. The fixed exponent $h$ in (6), the stability constants and $b$, then the coarse pilot and $c_1$, hence $c_2$, can all be set before making the final empirical and scalar tolerances as small as required for (5). The fine pilot is chosen last. This is the reason for (2).

## 5. The weight algorithm

Use the fixed coarse and fine pilots above. On the prescribed scalar grid use the damped Newton algorithm of field.md starting at the fine pilot. Retain a point only with very small residual, bounded normalized field norm, bounded inverse, passing the inner test with slack, empirical and parameter checks, and the alignment check of packet.md. Use the first point passing the checks. Evaluate the clipped estimate of Section 3 there with new independent coins. If no point qualifies, return zero.

All checks can use nested margins. The empirical checks at fixed positive tolerances use finitely many bounded Lipschitz tests and second moments. For example truncate the bounded tests outside a large box, whose complement has small mass by second moments, and take a fixed finite net on the box, using piecewise linear rational approximations. Compare the second moments separately. The target test values need only fixed precision. The joint test on the extra column can use finitely many phase choices with a sufficiently fine fixed mesh, since the limiting law is circular in that coordinate. Use fixed lower bounds on the basis pivots. Such checks can be made with a stricter tolerance on successful true data and a looser one on all accepted data. For alignment use constants times $1/m$ with an interior margin as in alignment.md. Sections 1 and 4 here, field.md and alignment.md give success under the true experiment outside probability smaller than every inverse power. The cost of returning zero on failure, integrated with the true mass, is at most that probability.

For clarity, an accepted numerical point even on atypical data corresponds to an **exact** eligible root. Take the residual cutoff $2^{-m^{C_4}}$ with sufficiently large fixed exponent and use enough guard bits to certify twice this upper bound on the exact data. Local first derivatives have a uniform Lipschitz constant in ordinary Euclidean norm. Given the fixed inverse cutoff, the map $y\mapsto y-J(w)^{-1}F_v(y)$ is a contraction on the ball of radius twice the inverse bound times the exact residual about the numerical point $w$, mapping that ball into itself for large size. Thus the exact root exists there and is regular. The accepted record tests imply all required properties at that root with the looser constants. The finite matched basis and the additional column can be evaluated to the same exponential precision on these margins. The accepted computation therefore agrees to negligible error with the evaluation at this root, in expected absolute error including coins, by Section 5 of packetcost.md. This includes clipping, since $W_*$ and its derivatives on the indicated bounded ranges are at most $e^{\operatorname{poly}(m)}$. The exponential precision can be made sufficient even after summing over all $2^m$ masks. The same argument applies to sufficiently small perturbations of the input entries. Uncertain tests can use either branch between the two margins, working with estimates to smaller error than the slack. No evaluation randomness is used for selecting a root.

At accepted points upper bound the mean absolute error against $P^{\rm win}$ by **summing** over all eligible regular roots passing the inner test, separately at each grid value. This removes any dependence of selection on the completion, since all summands are nonnegative. Formula (3) and Section 4 now give an arbitrarily large inverse power in total, even after the polynomial grid size. The loss from replacing the full probability by $P^{\rm win}$ is smaller than every inverse power summed over the masks for every circuit by (6) of packet.md. This proves (1) and the sampler claim.

The proof gives existence of fixed polynomial bounds at each fixed point in this open region. Several constants, including the empirical margins, the fixed initialization depths and the size for switching from finite enumeration, are specified by strict asymptotic inequalities. It gives no claim of practical cost. For the extension to all fixed $\beta>1$, see [theorem, §§3–5](theorem.md). Use [localize, §4](localize.md) and [curvature, §§4–5](curvature.md) for the windowed versions of the two conditional probabilities and [subspace, §4](subspace.md) for the rotation bounds after fixing the support plane.

