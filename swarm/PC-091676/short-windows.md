# Shorter cells and sensitivity of direct scattering

**Status: proof.** This strengthens the sufficient window scale in [proof.md](proof.md). It is independent of the central limit calculation, except for the elementary active-variable argument explained again below. The mechanism is useful for interpreting spectroscopy. Random errors in the total population to the left of a cut displace the local coordinate map by order \(\sqrt N\). Nearby cuts largely share this displacement. One can condition on the state at the first cut and count *new* crossings at the second, avoiding that large error in a cell.

## Statement

Use the hypotheses, symbols and probabilities of the main theorem. Put \(b=\log N\) for this supplement (unrelated to a norming constant). For \(\ell/b^4\to\infty\) one can replace the error in both (5) and (6) of the main theorem by
\[
 C R_\ell,\qquad R_\ell=\sqrt\ell\, b^2 + b^4 +\ell N^{-1/10} b^2.         \tag{S1}
\]
Thus the measured DOS and intensity converge even in cells just above a polylogarithmic length. For fixed tests and fixed spectral resolution, divide the bound by \(\ell\) for a mean, then allow the spatial averaging error as in the main proof. The estimate also holds for the circle tests in [fluctuations.md](fluctuations.md). We are not claiming that logarithmic factors are needed.

At the observation time one may even corrupt the measured field on the cell in \(L^1\) by at most \(\exp[-C_0 b^4]\) for a sufficiently large fixed \(C_0\) depending on the data, probability exponent and test compact, retaining the spectral estimate. For the intensity estimate take the same bound in \(L^2\) as well. This is a worst-case sufficient condition with unspecified constants. It demonstrates that a loss of precision proportional to the cell length in *digits* is avoidable at the level of these observables. It does not estimate a practical noise threshold or stability of forward time evolution. Practical sensitivities are tested separately.

## 1. An empirical coordinate with a maximum principle

Use physical lengths in this part. Write \(y_i=L(Y_i+v_i T)\). We keep the microscopic randomization out of the coordinates. With the prescribed high probability all separations are at least \(N^{-d}\) for sufficiently large fixed \(d\). Replace each pole by a unit charge uniform on a circle of radius \(r=N^{-2d-10}\). Write \(G^r(z,z_i)\) for its potential. This replaces \(|z-z_i|\) by \(\max(r,|z-z_i|)\) in the logarithm. Write \(G^r_{ij}=G^r(z_i,z_j)\), including \(G^r_{ii}=\log(2\eta_i/r)\). These are also the mutual energies. By §1 of the proof the matrix is positive definite. Strictness follows since zero energy gives zero gradient of the potential and hence zero charges by the distributional Laplacian and disjointness.

At the physical cut \(x\) minimize over \(0\le u_i\le1\)
\[
 \tfrac12 (u-\tfrac12)^t G^r (u-\tfrac12)-\sum_i \eta_i(x-y_i)u_i.
\]
This has a unique minimizer. Define
\[
 H_i^x=x-\eta_i^{-1}\sum_j G^r_{ij}(u_j^x-1/2).
\]
The box optimality conditions are \(u_i^x=1\) for \(H_i^x>y_i\), \(u_i^x=0\) for \(H_i^x<y_i\), with either endpoint or an intermediate value allowed at equality. In this supplement \(H_i^x\) is an empirical coordinate, while \(H(y,z)\) without a subscript is still the continuum cumulative.

Here are two comparisons, valid also on any sublist. Each circle potential of a combination of charges bounded by 1 varies from its central value on its own disk by at most \(\epsilon_N=C N^{-8}\) for the sum: the self logarithm is constant there, all other logarithms have gradients \(O(N^d)\) or smaller, and there are at most \(N\) terms. By “potential” of a vector \(a\) we mean \(G^r a(z)=\sum_i G^r(z,z_i)a_i\).

* If \((\widetilde H,\widetilde u)\) obeys the same threshold conditions, with residual
\[
 r_i'=\widetilde H_i-x+\eta_i^{-1}\sum_jG^r_{ij}(\widetilde u_j-1/2),
\]
then
\[
 \|G^r(\widetilde u-u^x)\|_{\infty,\mathbb H}
  +\|\widetilde H-H^x\|_\infty\le C(\|r'\|_\infty+\epsilon_N).           \tag{S2}
\]
Indeed at positive differences monotonicity implies \(\widetilde H_i\ge H_i^x\), bounding the potential there from above by \(\eta_i r_i'\). At negative differences it is bounded from below the same way. These bounds extend with \(\epsilon_N\) to the corresponding circles. A positive maximum of the potential is bounded by the maximum on positive charges, by subharmonicity off them and zero boundary data and decay. Use the opposite comparison for a negative minimum. Substitution gives the coordinate bound.
* If \(x'\ge x\), then at every \(z\in\mathbb H\),
\[
 -\epsilon_N\le G^r(u^{x'}-u^x)(z)\le \eta(x'-x)+\epsilon_N.            \tag{S3}
\]
Indeed on positive charges the central upper bound is \(\eta_i(x'-x)\), and on negative ones the lower bound is \(\eta_i(x'-x)\ge0\). Subtract the harmonic barrier \(\eta(x'-x)\) for the upper bound, enlarging \(\epsilon_N\) to absorb \(r(x'-x)\) for our \(O(N)\) distances. At infinity the upper limit after subtraction is at most zero. This proves (S3).

At any fixed deterministic cut the trial coordinates \(Lh(x/L,T,z_i)\) with the corresponding indicators have residual \(O(\sqrt N b)\) with high probability by the concentration estimates of §4 of the main proof. Thus
\[
 \max_i|H_i^x-Lh(x/L,T,z_i)|\le C\sqrt N b.                              \tag{S4}
\]
The bounded diagonal cost is \(O(b)\). Also, removing any \(k\) labels changes the coordinates on the rest by \(O(k b+\epsilon_N)\), by using the restricted minimizer as a trial in (S2). More precisely extend the reduced solution to a point \(z\) by \(x-\eta^{-1}G^r(u_{\rm reduced}-1/2)(z)\), using the remaining charges only. The same bound applies at deleted spectral points, since (S2) controls the potential everywhere and the removed charges each cost \(O(b)\) there.

## 2. Counting labels near the threshold

For each prescribed cut, with high probability
\[
 \#\{i:|H_i^x-y_i|\le t\}\le C(t+b^2),\qquad t\ge0.                    \tag{S5}
\]
To see this, choose \(k=\lceil b\rceil\), remove any fixed set of \(k\) indices and condition on the remaining samples. On the separation event, if the removed indices all qualified, each of their marks must lie within \(t+C k b\) of the reduced coordinate evaluated at *its own* spectral point. This latter test before conditioning on separation is independent over the removed indices given the rest. If the rest is not separated the event of interest is empty. By bounded \(H_y\) and compact spectral area the probability per index is at most \(C(t+k b)/N\), since the joint density of \((z_i,y_i)\) is
\[
 H_y(y_i/L-v(z_i)T,z_i)/N .
\]
There is no division by a small spectral marginal here. Hence, writing \(Z\) for the count, \(\mathbb E[1_{\rm sep}\binom{Z}{k}]\le [C(t+k b)]^k/k!\). The probability of \(Z\ge m\ge2k\) on separation is at most \([2C(t+k b)/m]^k\). Choose the constant in (S5) large enough for any desired polynomial probability and take dyadic \(t\) from 1 to \(O(N)\). This also proves that only \(O(b^2)\) labels can have fractional occupancy. These arguments use separation only by bounding an event intersected with it, never by treating separated samples as independent.

## 3. Column, scalar and mass estimates at a cut

For \(z\) in a fixed compact and outside the small disks put
\(g_x(z)=G^r u^x(z)\), \(g_{\rm all}=G^r\boldsymbol 1\).
With high probability for each fixed probe, the logs of the two column norms and corresponding diagonal moduli of \(D_x\) (the dressing matrix at the cut) are respectively
\[
 -g_x+O(b^4),\qquad -(g_{\rm all}-g_x)+O(b^4),                            \tag{S6}
\]
and the cumulative intensity is \(4\sum_i\eta_i u_i^x+O(b^3)\).

Here are the details of the changes to §§4–7 of the proof. Use the reference assignment \(1_{H_i^x>y_i}\). Rounding the fractional labels, dropping the diagonal and including the bounded log radii cost \(O(b^3)\) in the bracket of the expansion of (14), by (S5). Thus the bracket is \(2\eta_i(H_i^x-y_i)+O(b^3)\). Any tie at an endpoint is also covered by (S5). The sum of absolute margins over \(k\) indices is at least \(c k^2\) when \(k\ge C b^2\), again by (S5). The circle lower bound on cross energy costs \(O(k b)\). This gives the negative quadratic bound above \(C b^3\) flips and maximum log gain \(O(b^6)\), with entropy loss \(O(b^4)\) as in (16). These statements remain true after deleting any one vector from the exterior product while keeping the reference assignment, or shifting the point by \(\pm b^3\) for the secant argument.

For the phase bound call labels with \(|H_i^x-y_i|\le b^5\) active. There are \(O(b^5)\) of them. The maximizing assignment is within \(C b^3\) changes of the reference, so the bracket at the maximum differs from the reference bracket by at most \(O(b^4)\) per index. Outside the active set the maximum must therefore agree with the reference, and changing any \(k\ge1\) inactive indices alone loses \(c k b^5\) in log weight, by expanding at the maximum and using the circle bound once more. Hold the inactive phases fixed. After factoring the maximizing monomial on the active labels the constant coefficient has norm at least half the maximum term norm by the sum over inactive changes. The phase argument (17) on \(O(b^5)\) variables loses at most \(O(b^{7/2})\) with high probability. The estimates include all one-vector deletions by a union bound.

Now (9) and the determinant give the norm estimates (18) with loss \(O(b^4)\). The probe cost per change is \(O(b)\) and rounding the fractional labels in \(g_x\) costs \(O(b^3)\). For the scalar estimate choose any index with \(|H_j^x-y_j|\le C_0 b^3\), using only macroscopic samples. Then the two scaled columns in (20) have log norm ratio \(O(b^4)\), and the same polynomial small-value proof applies with loss \(O(b^4)\). If none exists, take \(C_0\) large and use the no-change dominant term estimate following (20), now with loss at least \(c k b^3\) on changed assignments. This proves (S6). For a fixed probe the probability of hitting a small disk is negligible by choosing \(d\) large as before. Finally (22) has error \(O(b^6)\), so secants with steps \(\pm b^3\) give the claimed cumulative intensity. All these cut estimates allow polynomially many fixed cuts and probes, by raising the probability exponent.

## 4. Conditioning on the first cut

Write \(x=LA, x'=LB\), \(h_A=h(A,T,\cdot)\), \(h_B=h(B,T,\cdot)\), \(\delta F=F_B-F_A\). Let
\[
 D_i=L(h_B-h_A)(z_i)\in(0,\ell],\quad
 \widetilde H_i=H_i^x+D_i,\quad \widetilde u_i=1_{y_i<\widetilde H_i}.
\]
We claim that, for the weight \(w(z_i)=\eta_i\), for 1 and for the truncated Green probes \(w(\cdot)=G^r(z,\cdot)\) uniformly on any fixed compact in the half-plane,
\[
 \sum_i w(z_i)(\widetilde u_i-u_i^x)=L\int w\,\delta F\,dA+O(R_\ell).   \tag{S7}
\]
The estimates below allow a polynomial net of probes, since \(|w|\le Cb\). Use mesh \(r N^{-4}\) with Lipschitz constant \(O(1/r)\) to extend to all probes at negligible additional cost.

First consider the spectral region \(m-F_A\ge\tau=N^{-1/5}\). Condition on the spectrum and the minimizer at \(x\). Given these, the marks of all indices with \(u_i^x=0\) are independent with their conditional laws restricted to \(y_i\ge H_i^x\). Indeed, partition the indices according to the two endpoint sets and the fractional set. Conditional on the marks in the fractional set, its linear equality conditions uniquely determine the fractional coordinates for that partition by positive definiteness. The remaining conditions are separate one-sided restrictions on each remaining mark. This proves the assertion by conditioning first on the partition and fractional marks and using that the fractional marks are determined by the equality conditions and the minimizer. Endpoint ties have conditional probability zero. The fractional set contributes \(O(b^3)\) at our accuracy, and a label already at 1 stays there in this trial.

Thus the new indicators at the initially empty labels are conditionally independent Bernoulli variables with parameters
\[
 P_i=\frac{H(a_i+D_i/L,z_i)-H(a_i,z_i)}
             {m(z_i)-H(a_i,z_i)},\qquad a_i=H_i^x/L-v_i T .
\]
Here \(v_i=v(z_i)\) and \(a_i\) is a local symbol. By (S4) the denominators are at least \(\tau/2\) with high probability. Replacing \(a_i\) by \(h_A(z_i)-v_i T\) changes each parameter by at most
\(C(\ell/N) b/(\sqrt N\,\tau^2)\).
For the numerator use the Lipschitz bound on \(H_y\) integrated over the increment, and for the denominator use boundedness of \(H_y\). The new parameters are the deterministic functions
\(P_i^0=\delta F(z_i)/(m-F_A)(z_i)\le C\ell/(N\tau)\).
Replacing the indicator \(1_{u_i^x=0}\) in the conditional mean by \(1_{y_i\ge Lh_A(z_i)}\) now costs at most \(C\sqrt N b\) changes by (S4) and the original count estimate in §4 of the proof. The weighted sum of the replacements therefore costs
\[
 O\big(\ell b^2/(\sqrt N\,\tau^2)\big).
\]
The resulting sum of independent terms has precisely the expectation on the right of (S7) restricted to this region. Hoeffding with the above bound on \(P_i^0\) gives deviation \(O(\ell b^2/(\sqrt N\tau))\) with high probability. In particular the unweighted sum of the original conditional means is \(O(\ell)\) with high probability. Conditional Bernstein then gives additional fluctuations \(O(\sqrt\ell\,b^2+b^3)\) in the weighted count, since each weight costs \(O(b)\). In this last conditioning only the bound on the sum of the conditional means is needed. Thus no independence after imposing extraneous good events has been assumed.

On the remaining region \(m-F_A<\tau\), the supremum of \(H_y\) on \([h_A-vT,\infty)\) at fixed spectrum is \(O(\sqrt\tau)\). Indeed this nonnegative Lipschitz function has integral less than \(\tau\) there and any height forces a triangle of area at least a constant times its square to its right. The same bound holds extending left by \(O(b/\sqrt N)\). The integral on the right of (S7) on this region is at most \(C b\ell\sqrt\tau\) in magnitude. For the actual count repeat the deletion argument of (S5) with the additional restriction (S4). For each deleted crossing, its reduced threshold at its spectral point must be within \(C\sqrt N b\) of \(Lh_A\), and its mark must lie between the reduced threshold minus \(C b^2\) and that threshold plus \(\ell+C b^2\). These necessary tests depend only on the remaining sample and that one deleted pair. Their probabilities, for spectra in this region, are bounded by \(C\sqrt\tau(\ell+b^2)/N\) by the joint density used in (S5). The identical binomial moment estimate gives at most \(C[\sqrt\tau(\ell+b^2)+b]\) such labels with high probability. This includes fractional labels when the interval touches the mark. After weighting, all errors are covered by (S1), proving (S7).

By (3) of the proof the residual of \((\widetilde H,\widetilde u)\) at \(x'\) is now \(O(R_\ell)\) uniformly in the sample indices. Indeed the coordinate change contributes \(D_i-\ell=-LK\delta F(z_i)\), canceled by the potential of the increment in (S7) divided by \(\eta_i\). Untruncating the integral kernel costs \(O(Lr^2)\) by bounded density. Apply (S2) to obtain, uniformly on each fixed probe compact,
\[
 G^r(u^{x'}-u^x)(z)=L G\delta F(z)+O(R_\ell).                          \tag{S8}
\]
This also gives \(\sum_i\eta_i(u_i^{x'}-u_i^x)=L\int\eta\delta F\,dA+O(R_\ell)\). To see it integrate (S8) against \(-\Delta\phi/(2\pi)\) for a smooth compactly supported function agreeing with \(\eta\) in a neighborhood of all supporting circles. The Laplacian of the potential gives each circle average of \(\phi\), exactly \(\eta_i\).

Equations (S6),(S8) now imply the conclusion by (12),(21) and the log integrability argument of §6 of the proof. Indeed \(R_\ell=o(\ell)\), the two leading exponents remain separated by order \(\ell\), and the cell intensity follows by subtracting the two cumulative estimates.

## 5. Worst-case measurement error

Here is the stability argument. At a fixed probe in the compact write \(T(c,d)\) for the fundamental matrix between physical positions \(c\le d\) multiplied by \(e^{iz(d-c)}\). Its norm is at most 1 by the same argument as (13). Apply (S6) on a deterministic mesh of the cell including the endpoints and with spacings at most one, using \(O(N)\) cuts. For mesh points,
\[
 \log\|T(c,d)\|\le -(g_d-g_c)+C b^4 .
\]
In fact the matrix version of (12) is \(D_d\operatorname{diag}(1,e^{2iz(d-c)})D_c^{-1}\). The first row of the inverse has norm equal to the norm of the second column of \(D_c\) divided by the determinant modulus, and vice versa. The two rank-one terms therefore cost exponents \(-(g_d-g_c)\) and \(-2\eta(d-c)+(g_d-g_c)\), up to \(O(b^4)\), and (S3) applies. Also by (S6) and the gap proved in §4 above, \(\log|a_{AB}|\ge-(g_{x'}-g_x)-C b^4\).

Insert an arbitrary field error of \(L^1\) norm \(\epsilon\) into the ordered Duhamel series for the normalized matrix. A term with \(k\) insertions has \(k+1\) free subintervals. Inside each take the largest mesh subinterval and use the contraction bound on the two leftover pieces (or the whole piece if it contains no mesh interval). The gaps between the mesh subintervals have total length at most \(2(k+1)\). By (S3) the sum of the retained increments of \(g\) is at least \(g_{x'}-g_x-O(k+1)\). Hence the relative error in the scalar coefficient is bounded by
\[
 e^{C' b^4}\big(\exp(\epsilon e^{C' b^4})-1\big).
\]
Here the inserted off-diagonal perturbation has norm equal to the modulus of the complex field error, giving the usual \(\epsilon^k/k!\) from the ordered integral. Choosing \(C_0\) large makes the relative bound negligible. The same fixed-probe good event works for every allowed perturbation. The exceptional-area argument for logs applies simultaneously, because (13) holds for every integrable focusing field and the same set of probes is good. For intensity apply Cauchy–Schwarz and the total intensity bound from (11). This completes the proof of (S1) and the sensitivity assertion.
