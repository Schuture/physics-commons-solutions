# Every growing cell and the local fluctuation law

**Status: proof.** This supplement removes the lower power and logarithmic restrictions on cell length for convergence in probability and for the mesoscopic Gaussian limit. It also supplies condition (P5) in [readout.md](readout.md) for every growing length. The cost of this stronger scale range is that we use convergence in probability, without the earlier arbitrarily high polynomial probability claims at the new scales.

## 1. Statement

Use the hypotheses of [the main proof](proof.md). Allow the base macroscopic coordinates \((X_N,T_N)\) to converge to \((X,T)\). For **any**
\[
                         n\longrightarrow\infty,\qquad n/L\to0
\]
take a fixed finite list of physical windows \([LX_N+n a,LX_N+n b]\), \(a<b\), at times \(LT_N+n\tau\). Each measurement is either integrated intensity, with weight \(\psi=4\eta\), or a sum of a smooth compact spectral test or the two-circle test of [fluctuations.md](fluctuations.md) over the cut-field zeros. Subtract the exact continuum cell prediction, using the corresponding endpoints and time in (3) of the main proof, and divide by \(\sqrt n\). The joint limit is centered Gaussian. Write
\[
 p=H_y(h-vT,\cdot),\quad \mathcal D\psi=\eta(I+Kp)^{-1}(\psi/\eta).
\]
With coefficients evaluated at the limiting base point, the covariance with a second window of parameters \((a',b',\tau',\chi)\) is
\[
 \int f(z)(\mathcal D\psi)(z)(\mathcal D\chi)(z)\,
 |[a-s(z)\tau,b-s(z)\tau]\cap [a'-s(z)\tau',b'-s(z)\tau']|\,dA(z).     \tag{M1}
\]
Here \(s\) without a label is the kinetic speed. In particular the measured DOS and intensity per length converge in probability to the prescribed kinetic values for *every* diverging mesoscopic length. The variance formula describes the limiting distribution. It does not require a Gaussian model for the microscopic field.

For \(n\ge N^{5/6}\) this follows directly from [fluctuations.md](fluctuations.md), §§1 and 5, since \(N^{2/5}\log N=o(\sqrt n)\). The Taylor argument there works unchanged with moving base points. Condition (P5) in this range, including macroscopic windows, follows by the fixed-probe estimates there or §3 of [readout.md](readout.md). For the rest take \(n\le N^{5/6}\). It is important that the estimates below allow \(n\) to grow arbitrarily slowly relative to \(N\).

## 2. Conditioning at a common point to the left

Take as an anchor the point \((x_0,t_0)=(LX_N-A n,LT_N)\), with fixed \(A>0\) large enough as specified below. Denote its continuum quantities with a subscript 0 in this proof only. At the anchor use the finite maximizing signs \(s_i\), margins \(d_i\), raw log ratios \(\lambda_i\) and marked process of [local-law.md](local-law.md), §2. In particular \(\rho_N(z,\lambda)\) below uses the anchor coordinates in (L6). We need only the finite factorial estimate (L9) and the exponential bound on large-margin violations in §3 there.

Put \(R=\log(2+n)\). Condition on the spectral list, signs, the indices with \(d_i\le R\) and their distances. Phases are irrelevant for the sign process. For the other indices consider drawing distances independently on \(d_i>R\) from the densities proportional to
\[
                 \rho_N(z_i,H_i+s_i d_i),\qquad
                 H_i=\sum_{j\ne i}s_jG(z_i,z_j).                         \tag{M2}
\]
**Replacement lemma.** The expected total variation distance between the true conditional law and this product is \(O(e^{-cR})\), uniformly in \(N\).

To prove it, the true density is the product further restricted by (L2), by the unit Jacobian in (L7). The total variation distance is bounded by the sum over remaining indices of the expected one-variable conditional distances given *all other* distances. Indeed telescope by replacing one conditional marginal at a time in the chain rule for the joint law, with the prefixes still drawn from the true law. Convexity bounds the distance for each prefix by the mean distance given all remaining variables as well. For fixed others the one-coordinate distance is just the probability under (M2) of violating a test involving that coordinate, since the true law is its restriction. Upon integrating against the true law of the others this probability is multiplied by the integral of its *unnormalized* density over the allowed values. This is at most the full integral over \(d_i>R\), so the product is bounded by the unnormalized integral over the violating values. The statement includes only configurations of the others feasible among themselves.

More explicitly one can now sum over all signs and integrate the others in their original raw coordinates translated by \(-s_iG(\cdot,z_i)\), exactly as for a distinguished label in (L11). Feasibility of the others is precisely reduced maximization, including with those translations, so each reduced input is counted only once for each proposed distinguished sign. Drop the partition into small and large margins on the other indices. The resulting bound is the integral of the probability of a violation involving a distinguished mark with \(d_i>R\), against intensity bounded by \(C\,dA\,dd\) per sign, using \(N\rho_N\le C\). The reduced process obeys (L9) uniformly in the distinguished point even with the translations. The last assertion of §3 of the local-law proof gives \(O(e^{-cR})\). This proves the lemma. In particular one may couple the replaced and true joint data to agree with probability tending to one. Small-margin labels have expected count \(O(R)\) by (L9). Their possible contribution to bounded weighted counts is negligible on the fluctuation scale.

## 3. Deterministic thresholds in the conditional sample

Index the finite set of endpoints by \(j\) and denote their spatial offsets by \(a_j\) and time offsets by \(\tau_j\). Use continuum subscripts \(j\) for the corresponding true macroscopic parameters. Set
\[
 y(z)=h_0(z)-v(z)t_0/L,\quad
 D_j(z)=2\eta L\,[h_j(z)-h_0(z)-v(z)n\tau_j/L],\quad
 \delta_j F=F_j-F_0 .
\]
In this supplement \(F_0,h_0\) at the anchor include evolution to \(t_0\). The original pushforward cumulative is always denoted \(H\). Since \(h_X\) has a uniform positive lower bound on the compact and \(h_T,v\) are bounded there, choose \(A\) so that \(c n\le D_j\le C n\) for all endpoints and all spectra for large \(N\). Then
\[
 D_j= 2\eta n (A+a_j-v\tau_j)-2 L G\delta_j F,\qquad
 \delta_j F=H(y+D_j/(2\eta L),\cdot)-H(y,\cdot).                         \tag{M3}
\]
The trial crossings from the anchor will use only negative signs. For a deterministic threshold \(c' n\le D(z)\le C' n\) define
\[
 W_i(D)=1_{s_i=-1,\ d_i<D(z_i)},\qquad
 \delta_D=H(y+D/(2\eta L),\cdot)-H(y,\cdot),\qquad
 q(z)=m(z)-F_0(z).
\]
We detail the accuracy of the independent conditional probabilities. Write \(b=\log(2+n)\), \(\gamma=(\log N)^2/\sqrt N\), \(\epsilon=(\log N)^6/N\). Work first with \(q\ge\epsilon\). Let \(B_i=1_{s_i=-1,d_i>R}\). For these labels in the product law write \(P_i(D)\) for the conditional probability of crossing. For zero masks the product \(B_iP_i\) is zero. Uniformly over any fixed-polynomial number in \(n\) of choices of thresholds and deterministic weights \(|w|\le C b^C\), the following bounds hold:
\[
 \sum_{q_i\ge\epsilon} w(z_i) B_i P_i(D)
     = L\int w\delta_D\,dA+O_{\Pr}(n^{0.41}),\qquad
 \sum_{q_i\ge\epsilon} B_i P_i(D)^2=o_{\Pr}(n) .                        \tag{M4}
\]
The second assertion is needed only for a fixed finite list. Contributions to actual crossing sums from \(q_i<\epsilon\) and from \(d_i\le R\), with any of the allowed weights, are \(O_{\Pr}(n^{0.41})\) simultaneously. The bound for small \(q_i\) applies also to the replaced sample by the coupling. Here \(q_i=q(z_i)\).

**Proof of (M4).** By (15) and concentration of the reference Green sums in §4 of the main proof, with probability tending to one
\[
 \max_i |X_N-A n/L-v_i T_N-H_i/(2\eta_i L)-y(z_i)|\le C\gamma.           \tag{M5}
\]
Indeed at most \(C\sqrt N\log N\) signs differ and each entry is \(O(\log N)\). At every fixed spectrum the derivative \(H_y\) is nonnegative Lipschitz, so
\[
 H_y(u,z)\le C\sqrt{m(z)-H(u,z)}
\]
by the triangle of mass forced to its right. In particular \(\sqrt{m-H}\) is uniformly Lipschitz in its first argument (differentiate on the positive set). For \(q_i\ge\epsilon\) every perturbation of \(y(z_i)\) by \(O(\gamma+R/N)\) has remaining mass comparable to \(q_i\).

Integrate (M2) using (L6). For sign minus, \(P_i\) is a ratio of an increment of \(H\) from distance \(R\) to \(D\) to its remaining mass at \(R\), both averaged over the radial variable. The arguments are the left expression before subtracting \(y\) in (M5), plus \((d-\log|\zeta|)/(2\eta_i L)\). Consequently
\[
 P_i^0=\delta_D(z_i)/q_i\le Cn/(N\sqrt{q_i}),\qquad
 |P_i-P_i^0|\le C\left(\frac{n\gamma}{N q_i}
                              +\frac{R}{N\sqrt{q_i}}\right).              \tag{M6}
\]
Indeed an argument shift by \(C\gamma\) changes the increment by at most \(C\gamma n/N\) by Lipschitz continuity of \(H_y\), and changes the remaining mass by at most \(C\gamma\sqrt{q_i}\). Trimming the interval at \(R\) costs at most \(CR\sqrt{q_i}/N\) in the numerator. This proves (M6).

Compare \(B_i\) to the independent mask \(B_i^0=1_{Y_i\ge y(z_i)}\), where \(Y_i\) is the pushed-forward launch position. On (M5) a mismatch implies \(|Y_i-y(z_i)|\le C\gamma\). For \(q_i\ge\epsilon\), the spectral area densities of \(B_i^0\) and of this possible mismatch are respectively \(q/M\) and at most \(C\gamma\sqrt q\), by the same triangle argument. Thus
\[
 \sum_{q_i\ge\epsilon}\frac{B_i}{q_i}=O_{\Pr}(N),\qquad
 \sum_{q_i\ge\epsilon}\frac{|B_i-B_i^0|}{\sqrt{q_i}}=O_{\Pr}(N\gamma)
\]
by Markov on these independent envelopes. The absolute sum of the changes from \(B_iP_i\) to \(B_i^0 P_i^0\) is therefore \(O_{\Pr}(n\gamma+R)\) without weights, uniformly in \(D\). Also the sum of \(B_i(P_i^0)^2\) is \(O_{\Pr}(n^2/N)\), proving the second part of (M4) by (M6) and boundedness of probabilities. The original masks in this argument refer to the actual launch data. The resulting bounds on conditional means concern only the conditioning variables, whose law is unchanged by replacement.

The independent sum with \(B_i^0 P_i^0\) has exactly the desired expectation restricted to \(q\ge\epsilon\). Its unweighted summands are bounded by \(Cn/\sqrt N\), and their summed second moments by \(Cn^2/N\) integrating against \(q/M\). Thus Bernstein and a polynomial union bound give error \(O_{\Pr}(b^{C'} n/\sqrt N)\) including the weights. On the omitted spectra, \(\delta_D\le C n\sqrt\epsilon/N\), so the omitted mean is at most \(C b^C n\sqrt\epsilon\). For actual crossings with small \(q\), impose (M5) and distinguish one index as in (L9). On that event the density in (L6) at its necessary real coordinate for sign minus and \(0\le d_i\le C'n\) is at most \(C\sqrt\epsilon/N\). Indeed the argument of \(H_y\) lies at or to the right of \(y-C\gamma\) there. Integrating with the other signs forced by reduced maximization bounds the expected restricted count by \(Cn\sqrt\epsilon\). This argument does not condition the original independent marks on a good event. It merely uses an upper bound on the integrand on that event. Markov and the bound for the low margins prove the omitted-count assertion. All the stated errors fit \(O_{\Pr}(n^{0.41})\), since
\[
 n(\log N)^3/\sqrt N\le C n^{2/5} b^3
\]
for \(N\ge n^{6/5}\) sufficiently large, and every fixed log power is absorbed in the exponent slack. This proves (M4).

For any bounded deterministic weights \(w_j\) at the endpoints, define
\[
 Z_j(w_j)=\sum_i w_j(z_i) W_i(D_j)-L\int w_j\delta_j F\,dA.
\]
By conditional independence above \(R\), (M4), and \(W_i(D_j)W_i(D_k)=W_i(\min(D_j,D_k))\), the joint law of \(Z_j/\sqrt n\) is asymptotically Gaussian with limiting covariance obtained from
\[
 \frac L n\int w_j w_k\,\delta_{\min(D_j,D_k)}\,dA.                   \tag{M7}
\]
Here weights may depend on \(N\) as long as they are uniformly bounded and the covariance converges. The product-of-means correction is negligible by (M4) and Cauchy–Schwarz. For clarity, apply the independent triangular-array CLT conditionally along any subsequence on which the scaled conditional covariances converge almost surely and the scaled mean errors vanish. Such a subsubsequence always exists by convergence in probability. Each summand is uniformly bounded before scaling, so Lindeberg holds. Zero limiting variances give convergence to zero by the conditional second moment. Bounded characteristic functions then give the unconditional claim, including the coupled replacement error. The remaining task is the change in the sign boundary induced by the crossings themselves.

## 4. Linear response of the maximizing signs

Work at one endpoint \(j\) and set \(D=D_j\). Truncate \(G\) at distance \(n^{-b_*}\) in the denominator as in [fluctuations.md](fluctuations.md), writing \(G_n\), where the fixed \(b_*\) can be taken as large as needed. It is bounded by \(C b\) on the fixed compacts and has Lipschitz constant \(O(n^{b_*})\) in the probe. Use the signed measure
\[
 \nu=\sum_i W_i(D)\delta_{z_i}-L\delta_j F\,dA,\qquad
 \Xi=G_n\nu,\qquad p_j=H_y(y+D/(2\eta L),\cdot),\qquad
 \Delta=-2(I+G(p_j/\eta))^{-1}\Xi.                                      \tag{M8}
\]
The notation \(G(p_j/\eta)\) in the operator means multiplication first, then integration. Its identity-plus inverse is uniformly bounded on continuous functions on the support, by conjugation with multiplication by \(\eta\) and §2 of the main proof. Let \(r=n^{-1/32}\). We claim
\[
 \|\Xi\|_\infty+\|\Delta\|_\infty=O_{\Pr}(\sqrt n\, b^2),\qquad
 \sup_{|z-z'|\le 2r}|\Delta(z)-\Delta(z')|
           =O_{\Pr}(n^{15/32}b^2).                                      \tag{M9}
\]
For \(\Xi\) the norm bound holds on any fixed probe compact. Use (M4) for a net of probes with mesh \(n^{-b_*-6}\), including all pair differences of kernels and their squares. For the conditional centered high-margin sum, the conditional variance is bounded by the sum of conditional probabilities times the squared weight. For one probe this is at most \(C n b^2+O_{\Pr}(n^{0.41})\). For two probes within \(3r\) it is at most \(C n r^2 b^2+O_{\Pr}(n^{0.41})\). Indeed \(L\delta_j F\le Cn\) and the area integral of the squared increment of the truncated kernel is \(O(r^2 b^2)\), by integrating the trivial bound on a disk of radius \(6r\) and the squared gradient bound \(C(1+1/|z-w|)^2\) outside it, with a factor \(r^2\). Conditional Bernstein and a union bound on the net give (M9) for \(\Xi\), including the omitted counts and mean errors in (M4). Here and below conditional concentration is invoked on events bounding the conditional parameters, and the failure probabilities of those bounds are then added. Interpolation on the net is harmless since the total crossing count is \(O_{\Pr}(n)\) by (L9) or (M4). Inversion gives the sup bound on \(\Delta\). The difference between \(\Delta\) and \(-2\Xi\) is a potential of a density bounded by \(C\|\Delta\|_\infty\) whose Lipschitz constant on the compact is bounded by the same expression by integrability of the inverse distance. This proves the modulus claim.

For the weights 1, any fixed finite list of bounded deterministic tests, and \(w=G_n(z,\cdot)\) uniformly on each spectral probe compact, the change in the trial crossings obeys
\[
 \sum_i w(z_i)[W_i(D+\Delta)-W_i(D)]
       =\int w\,\frac{p_j}{2\eta}\Delta\,dA+O_{\Pr}(n^{0.48}).          \tag{M10}
\]
This estimate also holds for \(\Delta\pm n^{0.49}\) in place of \(\Delta\). Here are details controlling the dependence on the data. Partition \(S\) by squares of side \(r\) and bracket the shifts on each square with constants on a mesh of spacing \(1/n\) within \(\pm 2\sqrt n\,b^3\). These ranges suffice with probability tending to one by (M9). For all such constant shifts, the difference between the two weighted crossing counts *within the square* and their integrated continuum increment multiplied by \(L\) is \(O_{\Pr}(n^{0.41})\) simultaneously. In fact use (M4) with square indicators included in the weights, and the same estimates for absolute weights. The conditional variance of the centered difference is bounded by \(C b^2\) times the conditional expected count in the entire possible shift interval, \(O_{\Pr}(\sqrt n\,b^3)\) by (M4) at the two extremes and boundedness of \(H_y\). Conditional Bernstein for this polynomial family gives errors smaller than \(n^{0.41}\) with probability tending to one. No squarewise independence is needed. For an arbitrary shift satisfying the modulus estimate, bound the extra random discrepancy by the absolute-weight count between its brackets, with endpoints expanded by a further mesh step for ties. The extra deterministic integral from this operation, summed over all squares, is at most \(O_{\Pr}(n^{15/32} b^3)\) by (M9). There are \(O(n^{1/16})\) squares, and \(0.41+1/16<0.48\). The Taylor remainder in the integrated prediction costs \(O_{\Pr}(b^7 n/L)\) by the uniform Lipschitz bound on \(H_y\). The probe net extends as before, since all eligible labels have \(d_i\le C n\) and their number is \(O_{\Pr}(n)\). This proves (M10), in particular giving
\[
 \#\{i:s_i=-1,\ |d_i-D(z_i)-\Delta(z_i)|\le n^{0.49}\}
                        =O_{\Pr}(n^{0.49}) .                             \tag{M11}
\]
For inclusion of ties one may use \(2n^{0.49}\) in (M10), by the identical proof.

The corrected trial sign is \(s_i'=s_i+2W_i(D+\Delta)\). Let \(s_i^j\) denote the true maximizing sign at endpoint \(j\). We claim
\[
                    \#\{i:s_i'\ne s_i^j\}=O_{\Pr}(n^{0.49}).             \tag{M12}
\]
By (P3) in [readout.md](readout.md), used with \(n\) in place of cell length, both change sets are contained with probability tending to one among labels with \(d_i\le C n^2\), and the actual change set has size \(O_{\Pr}(n)\). Those labels are mutually separated by \(n^{-b_*}\) with probability tending to one for large \(b_*\), as observed there. In the log-weight expansion at the endpoint about the corrected trial assignment, the single-change bracket at any such label is
\[
 \begin{split}
 \lambda_i+2\eta_i n(A+a_j-v_i\tau_j)-\sum_{k\ne i}s_k'G_{ik}
   &=s_i d_i+D(z_i)+\Delta(z_i)+O_{\Pr}(n^{0.48}).
 \end{split}                                                            \tag{M13}
\]
The error is uniform. Indeed (M3) cancels the deterministic mean, leaving \(-2\Xi-G[(p_j/\eta)\Delta]=\Delta\) by (M8),(M10). Omitting the truncated self term costs \(O(b)\), and untruncating on bounded densities costs at most \(C n^{-2b_*}\) times their sup bound. Here the densities after taking the continuum increment are \(O_{\Pr}(n)\), independently of \(N\).

Except for the error, the bracket has the sign selected by the trial, with arbitrary choice at zero, since \(D+\Delta\ge c n/2\) with probability tending to one. Replacing the trial signs by the true ones must have nonnegative log gain. If \(k\) signs differ this bounds the sum of the absolute main terms of (M13) on those indices by \(k\,O_{\Pr}(n^{0.48}+b)\). In fact the quadratic cross term costs at most \(Ckb\) by the small-circle energy bound applied to the differing labels. Thus for \(k>0\), with probability tending to one at least half the differing indices have main terms of magnitude below \(n^{0.49}\). Positive anchor signs cannot contribute to those. Equation (M11) proves (M12).

## 5. The gap, field readout and covariance

First, (M8)–(M12) show for each endpoint
\[
 \sum_i \frac{s_i^j-s_i}{2}G_n(z,z_i)
                     =L G\delta_j F(z)+O_{\Pr}(\sqrt n\, b^2)
\]
uniformly on compact probe sets. The error in the potential applied to the correction in (M10) is covered by boundedness of the operator on bounded densities and (M9). Again the kernel truncation on continuum increments costs only \(O(n^{1-2b_*})\). There are \(O_{\Pr}(n)\) changed points by (P3). Outside disks of radius \(n^{-b_*}\) around them the truncation changes nothing. Their total area and their intersection lengths with the fixed circles are smaller than any specified inverse power with probability tending to one by choosing \(b_*\) sufficiently large. Subtract two endpoints of one interval at the same time. Since \(h_X\) has a positive lower bound on every specified probe compact, (21) of the main proof now gives **(P5)**. This proof of the gap used only §§1–2 of [readout.md](readout.md), without invoking a transmission lower bound.

Thus by (P2),(P6) each field measurement equals the signed change of the corresponding test sum of first-channel labels up to \(O_{\Pr}(\log n)\). For an individual endpoint relative to the anchor, the signed sum for \(\psi\) minus \(L\int\psi\delta_j F\) is by (M10),(M12)
\[
 Z_j(\psi)+\int\psi\,\frac{p_j}{2\eta}\Delta\,dA+o_{\Pr}(\sqrt n)
                =Z_j(\mathcal D_j\psi)+o_{\Pr}(\sqrt n).                \tag{M14}
\]
Here \(\mathcal D_j\psi=(I+G(p_j/\eta))^{-1}\psi\), the same as the conjugated formula in §1 at that endpoint. To verify the last equality move the identity-plus operator onto \(\Delta\) in the integral with weight \(p_j/\eta\) by symmetry. Using (M8), the correction becomes \(-\int G_n[(p_j/\eta)\mathcal D_j\psi]d\nu\). Untruncating costs \(O_{\Pr}(n^{1-2b_*})\) by bounded density and total variation \(O_{\Pr}(n)\) of \(\nu\). This gives (M14).

In (M7) the endpoint weights in (M14) converge uniformly to \(\mathcal D\psi\), by continuity of the inverse operator and the Lipschitz dependence of \(p\) on space-time. Moreover
\[
 (L/n)\delta_j F \to f(z)(A+a_j-s(z)\tau_j)
\]
uniformly on the support by §2 of the main proof. For the smaller threshold the limiting expression uses the smaller of the two right endpoints \(A+a_j-s\tau_j\) and \(A+a_k-s\tau_k\). They are positive by the choice of anchor and \(h_T+s h_X=v\). This is the overlap length of intervals starting at zero. Subtracting the left endpoint contribution for each measured cell turns the overlap into (M1), as the common shift by \(A\) cancels. This proves the asserted joint convergence.

### Consequence for the infinite stationary field

The same centered CLT (M1) holds for growing cells and ballistic offsets in the stationary process of [local-law.md](local-law.md), using its constant local state for the mean. Indeed take a launch exactly flat at that state on a neighborhood of zero with smooth compact tapers. For each fixed physical list of windows and times, (L4) gives convergence in law of these measurements. For intensity this is immediate. For scattering, uniform field convergence implies locally uniform convergence of the entire transmission coefficient by the integral equation. It is not identically zero by the high imaginary-parameter Volterra estimate in [fluctuations.md](fluctuations.md). Hence compactly supported continuous zero sums converge by the argument principle on a covering by disks with zero-free boundaries, including the continuous circle weights. For any sequence of increasing physical scales choose \(N\) along a diagonal large enough that the laws of the finitely many centered scaled observables differ by a distance tending to zero in a metric for weak convergence. The continuum correction to constant-state centering divided by \(\sqrt n\) is \(O(n^{3/2}/L)\) by Lipschitz continuity and can likewise be made negligible. The preceding theorem applies since there is no lower restriction on \(n\) in terms of \(N\). This proves the consequence without interchanging two uncontrolled limits.
