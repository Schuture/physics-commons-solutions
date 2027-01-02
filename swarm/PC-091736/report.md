**proved**

# How fast must starlight arrive for quantum superresolution?

**Proved.** The referee's rate law holds. The least coherent group at the first calibrated rate is always **two or three photons**, even allowing arbitrary classical tracking. For diffusion it is always two. For the \(5/3\) law, it is two for \(j=2,3,6,7\) whenever present, and three for every other target. In particular the fourth moment at three stations **can** use pairs with feedback under diffusion and **requires** triples for the \(5/3\) law.

The main proofs are in [proofs.pdf](proofs.pdf) and [proofs.tex](proofs.tex). I also derive the order for **every fixed group size at every rate**, including the least group for full information order below calibration. A single bound of six suffices independently of the number of stations. All mathematical statements below marked proved have analytic proofs independent of computation.

## Exact scope and rates

**Proved, Theorems 1–3.** I use the original uniform array, weak-light tagged arrivals, known centroid and support, Legendre density near zero and one set of independent Gaussian station paths with uniform starts. The theorems apply to every fixed \(m\ge3\), \(2\le j\le2m-2\), and in fact every fixed \(1\le\alpha<2\). Estimation is scalar, with the mean and all the specified derivatives imposed on the whole experiment. The comparison is per incident photon with the long-time lower and upper limits taken before the source shrinks. The proof charges pilots, rejected cells, thinning and all failures. The constants can depend on the array, the exponent and fixed prefactor bounds. No constants uniform in \(m\) are claimed.

Write
\[
 \lambda=R\tau,\quad d=\delta^2,\quad k=\lfloor j/2\rfloor,\quad h=\lceil k/2\rceil,\quad o=j-2k,
 \qquad L=\min(1,1/\lambda),\quad r=L^\alpha.
\]
Let \(H(D)=\int_0^L (D+s^\alpha)^{-1}\,ds\). Then
\[
 A_j\asymp \delta^{2j}/d^k,\qquad
 I_j^{[\min(m,6)]}\asymp I_j\asymp
 \delta^{2j}\lambda(\lambda L)^o H(d^k+d^h r+d r^2).
\]
Here \(A_j\) is the order with all tag phases supplied. The photon cost is the reciprocal. The integral is \(\log(1+L/D)\) for diffusion, and comparable to \(\min(L/D,D^{-2/5})\) at \(5/3\).

For \(\lambda\asymp\delta^{-b}\), the result equals calibrated order at and above \(b=2k/\alpha\). Below that line put \(e=\min(2k,2h+\alpha\max(b,0),2+2\alpha\max(b,0))\). The power is \(\delta^{2j-b-o\min(b,0)}\) multiplied by \(\log(1/\delta)\) for diffusion or by \(\delta^{-2e/5}\) for \(5/3\). This covers every transition, including ties. The extra \(\lambda\) at low rate for odd coefficients arises because even a fully phase-connected pair has zero odd tangent at the nominal source.

**Proved, Theorem 2.** The following are necessary and sufficient rate scales for recovery of \(A_j\).

| Allowed photons in one measurement | First \(R\tau\) in order |
|---|---|
| 1 | \(d^{-(1+\alpha)k/\alpha}\) |
| 2 | \(\max\{d^{-k/\alpha},d^{-(1+\alpha)\lfloor k/2\rfloor/\alpha}\}\) |
| 3 or more, including unrestricted | \(d^{-k/\alpha}\) |

Every fixed positive lower prefactor suffices. A little-oh shortfall in rate forces a vanishing ratio to calibrated information. Hence at unrestricted onset \(q_*=2\) exactly when \((1+\alpha)\lfloor k/2\rfloor\le k\) and \(q_*=3\) otherwise. This criterion uses the same integer on every compact positive prefactor band. In the three-station fourth-moment test write \(G_2(c,C)=\liminf_{\delta\to0}\inf_{c\le u\le C}\underline I_4^{[2]}(\delta,u\delta^{-4/\alpha})/\delta^4\), where the underline denotes the long-time lower limit. It is positive for diffusion on every band. At \(5/3\) the pair ratio is \(\asymp d^{1/4}\), giving \(G_2(c,C)=0\) on every band.

**Proved, Theorem 3 and §12.** At \(\lambda\ge1\) put \(v=\lambda^{-\alpha/(1+\alpha)}\). The complete laws for singleton and pair measurements are
\[
 I_j^{[1]}\asymp\frac{\delta^{2j}}{d^k+v},\qquad
 I_j^{[2]}\asymp\delta^{2j}\lambda H(d^k+d^h v+d v^2).
\]
For \(\lambda\le1\), \(I_j^{[1]}\asymp\delta^{2j}\lambda^{1+o}\), and pairs achieve the full law. In diffusion pairs achieve the full law for every rate. The main threshold proofs need only the simpler exclusion in §7.

**Proved, §12.** At the first calibrated rate set \(\xi_*=k/(1+\alpha)\). The optimal fractions of calibrated information for the two restricted receivers have orders
\[
 \frac{I_j^{[1]}}{A_j}\asymp d^{k-\xi_*},\qquad
 \frac{I_j^{[2]}}{A_j}\asymp d^{\max(0,\lfloor k/2\rfloor-\xi_*,\,k-1-2\xi_*)}.
\]
For instance with \(k=5,\alpha=5/3\), the simpler exclusion gives \(O(d^{1/8})\) for pairs. The precise fraction is of order \(d^{1/4}\).

## Full rate law at every group size

**Proved, Theorems 4–5 and §§9, 12–14.** A single bound covering **all** rates and **all** targets, with separate optimization for each, is exactly two for diffusion and \(\min(m,6)\) for \(1<\alpha<2\). For a given target \(\min(k+1,6)\) suffices. **Corollary 15** gives the exact minimum across all rates for that target. At \(5/3\) the answers for \(k=1,2,\ldots,8\) in order are \(2,3,4,5,6,5,4,5\), followed by six for every \(k\ge9\). The nonmonotonicity comes from the integer degrees on the two sides of a divided difference.

For \(\lambda\ge1\) write \(v=\lambda^{-\alpha/(1+\alpha)}\). On the nonnegative integers define
\[
 T_1(a)=d^a+v,\qquad
 T_2(a)=d^a+d^{\lceil a/2\rceil}v+d v^2+r,\qquad
 T_3(a)=d^a+r.
\]
For \(q\ge2\) put \(i=\min(3,\lfloor q/2\rfloor)\), \(i'=\min(3,\lceil q/2\rceil)\). Then the closed law is
\[
 D_k^{[q]}=d\min_{a+b'=k-1}T_i(a)T_{i'}(b'),\qquad
 I_j^{[q]}\asymp\delta^{2j}\lambda H(D_k^{[q]}).
\]
Only \(k\) integer splits are needed. For \(\lambda<1\) every \(q\ge2\) achieves full order. The singleton law is given above. These results include adaptive choices using the full classical history.

**Proved example.** For exponent \(5/3\), take the tenth moment on at least six stations. The same table holds for the eleventh moment where present. As the rate increases, the minimum group size for the full drifting order first rises, then falls. Use \(\zeta=5b/6\) for \(\lambda\asymp\delta^{-b}\).

| Rate exponent \(\zeta\) | Least photons per joint measurement for full order |
|---|---|
| \(\zeta\le0\) | 2 |
| \(0<\zeta\le8/5\) | 4 |
| \(8/5<\zeta<8/3\) | 6 |
| \(8/3\le\zeta<3\) | 4 |
| \(3\le\zeta<16/3\) | 3 |
| \(16/3\le\zeta<40/3\) | 2 |
| \(\zeta\ge40/3\) | 1 |

For instance at \(\zeta=2\), groups of five achieve only order \(d^{1/10}\) times the unrestricted information. At the calibrated onset \(\zeta=5\) three suffice. [The exponent calculator](code/split_law.py) gives the result for any allowed \(j\), rational \(b\) and rational \(\alpha\).

[![Least measurement size for each of the first twelve degrees and both adjacent target moments under 5/3 drift](phase_diagram.png)](phase_diagram.svg)

**Computer-assisted illustration of Theorem 5.** The dashed line is the first calibrated rate. The plotted intervals use [exact rational boundaries](code/phase_diagram.txt). The two columns on the left refer to \(k\) and the target moment \(j\).

## How the group-size comparison works

**Proved, §§6–10.** The exclusion argument factors the likelihood in the order in which groups are actually measured. A smooth partition of unity on the tracking scale exposes independent Gaussian coefficients while leaving the rest of the path available to a better-informed receiver. A spatial power on one photon of a pair can be generated from degrees at most \(\lceil k/2\rceil\) by a single shared phase derivative. A weighted identity works even when the other photon lies far outside the selected time interval. Integration by parts moves that derivative to the prior and the other groups. The two possible orders in each product of scores are martingale transforms. This bounds the derivative of the entire marginalized transcript, including information extracted for phase tracking.

The attaining strategy spends a fixed fraction of arrivals on single-photon phase readout. It estimates each station phase relative to one station, then measures groups with much smaller internal gaps. The residual common error has squared size of order at most \(v\). A skew pair suppresses its linear leakage through source degree \(\lceil k/2\rceil-1\). A three-slot contrast suppresses one and two common phase insertions through the required higher orders. At the threshold, the remaining terms are at most the calibrated noise. Reusing the phase estimate across many groups requires a second variance estimate for the conditional mean. The derivative of the pilots themselves is included by replacing one pilot at a time under the derivative integral. A random time dilation and local Gaussian phase simulation equalize the within-cell law and cancel the slow cross-cell correlations.

For the six-slot construction, two slots carry the shortest gap. Four witnesses implement a polarized quadratic correction on each member of that pair. Multiplying by the unknown station field leaves a low-degree part and a cubic residual. A single arbitrary residual cancels against the pair contrast through the requisite source degrees. Two residuals incur an additional source difference by antisymmetry. The short-group information comparison with the pilots still present gives the weighted nuisance inverse.

For the uniform exclusion, Newton's identities express a power on one group member using one shared phase derivative. Of several smooth phase perturbations, one has no partner in its transition region. This gives an upper bound against arbitrary feedback. The threshold and uniform results have proofs that are independent of the subsequent all-rate comparison.

**Proved, §§12–14.** For the closed form, I first compare the full adaptive experiment to a fixed matrix of weighted spatial modes on \(q\) slots. The weights reflect the ordinary source degrees and the variances of the phase shifts shared by the group, shared by the short pair, or acting on individual witnesses. The converse localizes the phase variables and bounds rare outcomes in the presence of the rest of the transcript. The proof handles correlations from steps that touch multiple time intervals. For the lower bound, the random attenuation after pilot readout has a bounded inverse on observables in the weighted matrix norm.

The last step evaluates this comparison. Divide \(k+1\) stations into two sets of sizes \(a+1,b'+1\). On the two sets take one-, two- or three-slot contrasts. Divide their product by the difference of the leading two station coordinates and antisymmetrize. This removes one degree from every source polynomial, giving the factor \(d\) in the split law. For the reverse inequality, identities for symmetric powers express the same single-slot signal through the modes supplied by the unavoidable phase errors. This part includes distinct identities for three, four and five photons.


## Audit of the supplied work

**Proved unless marked numerical.** I began with the pair and sector normalization, covariance, charge identities and full-record arguments before deriving the new group bounds. The supplied material already contains the candidate full law and the singleton mechanism. I credit those ideas to that material. I found no counterexample or essential gap in those arguments under the stated assumptions. The general minimum was left open there.

| Supplied step | Status and independent check | Proof location |
|---|---|---|
| S1 pair | Correct. The per-arrival factor is \(1/9\). After eliminating the fourth moment the logarithm survives with coefficient \(2/29025\) at unit rate. The derivative for moment 3 is zero. | §11.1 |
| S2 unequal triple | Correct. The sector weight is \(2/9\), giving \(2/27\) per input for normalized sector information. With sorted powers \(x\le y\), the denominators for 3 and 4 are \(d+x\) and \(d^2+x+dy\). | §11.2 |
| S3 bridge | Correct for disclosed unwrapped midpoint phases. The conditional variance lies between half the smaller gap and that gap. The bound misses the dilute odd penalty. | §11.3 |
| S4 covariance | Correct for the specified contrasts. The leading powers are \(-2/3\) and \(-1/3\). Four dilations also cancel the possible \(-1\) term after tag averaging. | §§5, 11.4 |
| Derivation §2 | Correct. Dual power basis, Gram comparison, finite Gaussian derivative inequality and scalar SLD information hold uniformly in small size. | §§2, 4 |
| Derivation §3 | Correct. Dual Fourier testing on disjoint intervals works for arbitrary spacings and count. Uniform resets are hidden. Further disclosure of residual nonreset shifts increases available information. | §3 |
| Derivation §4 | Correct. The optional third slot supplies a second distinct exterior power. Polarization of the shared charges controls the product of the two smallest powers. Coloring bounds cross terms before disclosure. | §4 |
| Derivation §5 | Correct. The inverse powers on exterior gaps have exponent \(\alpha-1<1\). One active exterior edge still costs \(O(\lambda)\) when dilute. The finite-time estimate does not depend on a uniform lower bound on reset probability. | §4 |
| Derivation §6 | Correct. The low-column skew identities handle an arbitrary inserted station function. The spectral second moment of the inverse attenuation is controlled by splitting the correction at coincident first times. | §6 |
| Derivation §7 | Correct. In the supplied selection scheme the dilation Jacobian cancels its reciprocal in the weights. Here independent thinning makes the base law identical. Both scaled inverses are controlled at the actual positive size. The covariance proof here also handles growing numbers of pilots. | §§2, 5, 6, 8 |
| Singleton note | Correct. The diagonal term is absent in integration by parts. Outcomes in either chronological order are allowed in the martingale estimate. Sampling products implements the pair-plus-single mean with controlled variance. | §§6–7 |
| Original programs | **Numerical.** Reran the design sanity checks, three optical programs and title screen. Matched the displayed results with independent methods, supplemented by higher-dimensional checks. | [Reproduction guide](code/README.md) |

**Proved, design milestones.** B1 and B2 are the exchange and triangle checks in §11. B3 and B4 follow from the arbitrary-grid covariance and reset proof in §3 and the segment calculation in §4. B5 and B6 hold with the invariant sector measurement and thinned configuration law in §§5–6, taking \(M=4\), \(W_m=8m\) and weights \(4,-6,4,-1\). In the low-order covariance expansion of §5, the odd powers vanish on the real rows and the even powers on the imaginary rows before weighting. All three potentially nonsummable coefficients vanish after weighting. B7 is the singleton bound in §7 and the classical product construction in §6. In particular a pair combined with one singleton suffices for moment three on every rate band. B8 is the \(m=3,j=4\) comparison in Theorem 2.

## Weakest step and scope limits

**Proved, most sensitive step of the requested result.** The adaptive exclusion in §7 differentiates at a fixed transcript, with a parameter-independent reference kernel at every node, then applies martingale orthogonality conditional on the hidden shifts in the actual order of interrogation. A calculation on one averaged pair would miss phase learning. The weighted identity keeps the support count local even when the partner is chosen far away.

**Proved, most sensitive additional step.** For the stronger pair law in §12, a second direct integration by parts would put two derivatives on a single likelihood and can lead to a singular score. I instead bound the posterior contribution of a rare outcome by a local polynomial inequality and derivatives of the other probability amplitudes. The delicate summation is across measurements joining two different cells. A positive product majorant for these links controls both posterior cross terms and the total normalization after adaptive choices. In particular the virtual factors in the last summation are normalized successively at the actual history. The extension in §13 also needs a separate small set of phase variables for each candidate tag. Conditioning on all but one such set inside a block and summing separately for each tag avoids a factor growing with the number of pilots. The steps I would most want independently reviewed are the posterior cross term in §12 and the joint treatment of arbitrary remote grouping and local shifts in §13. The requested onset proof is independent of these two sections.

For attainment, the important uniformity check is §5's dual bound on all interval moments. Merely bounding each entry of the cross covariance would leave constants growing with the number of pilots. The proof bounds the operator norm after whitening using the smooth test function for a whole cell. The measured field model is ideal. There is no inference here about finite bandwidth, detector dead time, constants for growing arrays or minimum memory lifetime.

## Literature and reproducibility

**Literature assessment.** Closest on drift is [Sirotin et al., arXiv:2611.05868v1, Theorem S4.1, Eqs. S5.9 and S7.2, §S9](https://arxiv.org/pdf/2611.05868). It gives binary exchange optimality in the twirled experiment, differential Gaussian degradation, tagged exponential averaging and a separate tracking model. Theorem S5.1 concerns PPT measurements on a two-photon state. Here the upper bound allows the entire record and all shape derivatives. [Liu et al., arXiv:2610.06786v1, Theorems 1–2](https://arxiv.org/pdf/2610.06786) treat the incident-photon threshold for common-window closure and compare three-photon joint readout with adaptive singletons at weak visibility. In this experiment visibilities tend to one, and photons in one time interval can be split between coherent groups. [Zhang et al., arXiv:2606.27276v2, Table I](https://arxiv.org/pdf/2606.27276) give the calibrated moment hierarchy and a restriction on telescope pairs. All stations remain accessible to each photon here.

I found no external equivalence in the sources checked. [LITERATURE.md](LITERATURE.md) gives the extended primary-source comparison, including Guo, Madhav, Wu, the SPIE precursor and additional related work. Direct Scholar and OpenAlex requests were rate-limited. The 6,959-ID listing scan and other ranked searches can miss relevant material. I make no claim of exhaustive priority.

**Numerical checks.** I recomputed the 120-dimensional, all-distinct sector at five stations with all seven derivative columns. The 190- and 265-digit runs agreed on all 70 overlapping efficient-information entries at the displayed precision. The integration over pilot readouts retains the derivative of the tracking distribution. A two-group covariance calculation matched at 130, 230 and 300 digits. The divided-difference readouts for moments 10 and 11 agreed at 200 and 265 digits on all 120 displayed real values. The pilot checks include limiting examples with clustered pilot times. The proofs cover distinct tags, without assuming simultaneous arrivals. The adaptive tree test deliberately included a diagonal term in a negative control, which broke the fixed-transcript identity in all four cases. The calculations test finite examples. They do not certify asymptotic powers.

**Computer-assisted checks.** Besides the formalized algebra, exact polynomial elimination verified the proposed spatial bound on 720 finite examples up to \(k=15\). Evaluation on rational rate bands agreed with the all-rate maximum in Corollary 15 for all 127 rational exponents in \((1,2)\) with reduced denominator at most 20 and \(k=1,\ldots,96\). The general claims have independent analytic proofs.

**Reproduction.** Run the commands in [code/README.md](code/README.md) from the project root with the supplied Python 3.12 environment. The optical tests use mpmath and SymPy. The transcript-tree check compares the actual six-tag likelihood to its integration-by-parts decomposition, including a negative control. Checks of the split formula use integer polynomial elimination, direct enumeration of small labelled grids, rational exponents and symbolic identities. [Lean instructions](lean/README.md) reproduce the finite algebra proofs, including the two charge cancellations for any degree under the stated grid hypotheses and the four- and five-slot polynomial identities. Build the paper with `tectonic submission/proofs.tex` and run `python3 check.py submission` for the format check. The checker does not verify the mathematical claims.

**Next step, open beyond the requested result.** Determine the memory lifetime or finite tag precision needed to retain these orders. Some of the information below calibration comes from gaps far shorter than a typical interarrival time. A quantitative loss law for unresolved tags would help distinguish the ideal predictions from accessible measurements.
