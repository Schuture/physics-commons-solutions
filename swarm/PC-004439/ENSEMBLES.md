# Two-layer chains with selected disorder laws

**Proved for the ensembles below.** There is another way to obtain infinite-time localization with the exact two layers in the question. All kicks can be equal, and all the fields and bonds can fluctuate independently with order-one variance in bands separated from zero. Here we specify the supports of the disorder very carefully. One version uses independent choices from fixed, position-dependent lists. There is also an absolutely continuous independent version with a finite random exceptional region, and a stationary version with exponentially mixing, correlated disorder. The probability construction uses the *no-activation* case of the diagram estimates in [INTERVALS](INTERVALS.md) and a local lemma. No probability of successful diagonalization of a resonant block is assumed. This appendix does not use BOOTSTRAP or either of the added pulse trains.

## 1. Results — **proved**

Use NOTES §1 and all open intervals of \(\mathbb Z\). Fix \(J_{\max}<\infty\), take \(0<\gamma<\gamma_0\) and \(0<2g\le\gamma^3\) with uniform kick. We use \(T=\log(1/\gamma)\). The following examples specify the parameter freedom. Choose two disjoint closed field intervals of positive length inside \((0,\pi/2)\), separated by a positive distance, and two such bond intervals inside \((0,\min(J_{\max},\pi/2))\). Endpoints can be varied on any compact set preserving these conditions. One can instead take just a single deterministic bond value, even \(J=g\). More generally use fixed finite lists of bands. The smallness threshold can depend on their number, field density bounds and the bound on bond angles. Use the same bands at all sites.

**Theorem D.** The following laws and lists exist.

1. There are deterministic lists \(H_{x,a}\) at sites and \(K_{e,b}\) at bonds, one entry in each specified band. For **every** selection
\[
                  h_x=H_{x,a(x)},\qquad J_e=K_{e,b(e)},           \tag{D7}
\]
   the kicked Ising chain in every finite volume and on the line has a complete diagonalizing automorphism \(\mathcal W\), uniformly exponentially local in both directions. Here uniformity includes the site, the volume, and all the choices from these lists. Its commuting invariant involutions \(Q_x=\mathcal W(Z_x)\) have trace zero for any nonempty product on distinct sites and satisfy
\[
          \sup_x\|Q_x-Z_x\|\le C\gamma^{\beta/2},\qquad
          \inf_x\inf_{t\in\mathbb Z} C_x(t)\ge1-C\gamma^\beta .   \tag{D8}
\]
   The averages of every quasi-local observable converge in operator norm to \(\mathcal W\mathcal D\mathcal W^{-1}\) applied to it, with \(\mathcal D\) the usual diagonal projection. In particular the sign of the limiting average of \(Z_x\) is exactly \(Q_x\). The physical period on every interval of length \(l\) has simple spectrum with minimum chord spacing at least \(\gamma^{p l}\), where \(p>0\) is fixed below. All assertions hold in particular for fully independent choices with arbitrary probabilities.
2. The lists can instead be sampled from a specified stationary, exponentially mixing law. With a single entry per list this gives a **stationary correlated** disorder law. For example take reference law \(\mu\) with independent uniform fields on the circle and any iid bounded bonds, or a deterministic common bond. The law \(\nu\) constructed below satisfies (D8) almost surely, and for every set \(I\) of \(m\) positions, including site and outgoing bond variables there, its marginal obeys
\[
                 \nu_I\le e^{C\gamma^c m}\mu_I .                  \tag{D9}
\]
   For \(d\ge1\) the total variation distance of the joint law of the two half-lines \(x\le0,\ x\ge d\) from the product of their marginals is at most \(C e^{-cT d}\). This also holds for the full random lists, relative in (D9) to the corresponding product reference law. At fixed sufficiently small \(\gamma\), the law on any finite window can be taken continuous in total variation in the common kick \(g\) in the indicated range, with the bands and reference law fixed.
3. The lists of part 1 can be fixed so that the following also holds. With independent choices at every site and bond add independent displacements to their entries, of the form
\[
          h_x=H_{x,a(x)}+u_x v_x,\qquad
          J_x=K_{x,b(x)}+u_x v'_x,\qquad
                     u_x=e^{-T^2(1+|x|)} ,                       \tag{D10}
\]
   where bond \(x\) joins \(x,x+1\). Use densities on \([-1,1]\) bounded by a fixed \(M_1\ge1\) for the normalized displacements, for instance uniform on \([-1,1]\) or on intervals of length \(>1/M_1\) contained therein. For the deterministic bond option leave the bonds unchanged throughout. The probabilities and densities may depend on position and the densities may also depend on the choice at that support. Then almost surely, with the thermodynamic limit first,
\[
 T_x=\lim_{N\to\infty} N^{-1}\sum_{t<N}\alpha^t(Z_x)
 \ \text{exists in operator norm},\qquad
                 \mathcal M_x=\tau(T_x^2)>0
                     \quad\text{for every }x .                    \tag{D11}
\]
   The \(T_x\)'s commute. There is an automorphism, exponentially local in both directions, mapping the original \(Z_x\) to exactly conserved involutions \({\rm sgn}(T_x)\) for **all but finitely many** \(x\). Those involutions satisfy the bound in (D8) at their sites, after enlarging the finite exceptional set, and the same trace identities. The conclusion holds for each of the indicated laws using the same lists.

The two-band version of part 3 has absolutely continuous independent fields and bonds. With each choice probability bounded below by a positive constant, the variances have a positive lower bound independent of \(x\). Every bond and field can be separated from zero and from \(\pi/2\). But the support intervals about the individual entries shrink as \(|x|\to\infty\). There is no uniform upper density bound in this version. Part 1 has discrete choices. In both versions with independence the lists depend on the target coupling and kick and need not be translation invariant. Part 2 with one entry per site allows homogeneous continuous disorder at the cost of correlations. The result gives families for every sufficiently small kick and for continuous ranges of the other specified parameters. Section 6 gives one way to keep the lists fixed while changing a common kick on a Cantor set. The assertions do not prove the general claim for product uniform angles.

## 2. Local exclusions — **proved using the empty history in INTERVALS**

Start with the product measure on a vector at each site \(x\). Include independent uniforms for each field band there, independent bond values for the outgoing bond in each of its bands, and an auxiliary independent \(\lambda_x\) uniform on \([1,2]\). The physical intervals are allowed to use the entries of any one list at their position but only bonds internal to the interval. The single-entry version can use any bounded field density on a bounded support, for example uniform on \([-\pi,\pi]\), and any bounded bond law. Write \(\mu\) for this starting measure. We construct an event \(A_I\) on each nonempty finite interval \(I\), depending only on these vectors on \(I\), such that
\[
                       \mu(A_I)\le e^{-d_0T |I|}                   \tag{D12}
\]
for a fixed \(d_0>0\). The auxiliary variables just smooth the dependence on the global kick in the law of part 2. They never enter the spin dynamics.

Use the diagram construction of INTERVALS §§2–6 with **no** active spots, no treatments and no metaspins at any time. Thus only the singleton case of (I25) enters. Keep all the spatial scales, weights and empty-history diagram and triad sets as there. DHH denotes [De Roeck, Hannani and Huveneers, arXiv:2612.37679v1](https://arxiv.org/pdf/2612.37679v1). The spatial results being used are the order and factorial bounds in (I11)–(I12), and the pruning, integration-box and counting results specified at the start of INTERVALS §6, in this one history. We do not need its last probability recursion or DHH's level assumption.

For triads \(t\) with leftmost site \(x\) require the following stronger passing conditions. In the type I test following (I15) use \(\lambda_x\varepsilon^{|g_{\rm cen}|}\) as lower bound, with \(g_{\rm cen}\) the center diagram, and in the non-crowded type II test use \(B(t)/(4\lambda_x)\) as upper bound. For fixed auxiliary variables these changes cost a fixed factor in (I27), and at most \(2^{1/19}\) extra in (I30). Indeed the former uses only smallness of one of six chords, and Markov's inequality in the latter uses power \(1/19\). All bounds assuming success in (I19)–(I21) continue to hold, and \(N(t)\) just imposes the stronger preceding tests. They are still local. The singleton two-point argument in (I25) and integration of the six groups work for fixed bonds and fixed auxiliary variables. The estimates are uniform in both.

Fix a selection of entries on \(I\). Include as exclusions at scale \(k\) failures for any triad of domain **exactly** \(I\), on the event of success of all tests at earlier scales on domains contained in \(I\). Test four possible boundary conventions, according to whether there is an ambient neighbor beyond each end. These tests are functions of the data in \(I\) alone. To see this, the initial labels on domains contained in \(I\) use the padding of (I4). The presence of an ambient neighbor beyond a site at the end of \(I\) determines whether that site's padded kick can occur. Thereafter, all eliminated centers have both neighbors of each active site in their domains when present, as in INTERVALS §3.2. A bare bond using an exterior site therefore cannot contribute. Concatenations never reduce domains and each denominator of a retained triad is computed in a truncation within that domain, by (I13). With no spatial decisions there is no other dependence. Equivalently compute on \(I\) with one extra site on each side having an ambient neighbor and use only the tests with domains inside \(I\). This proves the locality for every selection with no restriction on the length of the actual ambient chain.

By (I27)–(I30) and the count there, the sum of the failure probabilities over the classes meeting a given site, on their preceding events, is at most \(\gamma^{d_1 L_k}\), with \(d_1>0\), decreasing \(\gamma_0\) for the modified constants. The fixed-history class and probability bounds do not require \(\lambda_x\) to be constant as a function of \(x\), since class-equivalent triads have the same domain. By (I11) a relevant \(L_k\) is at least \(|I|/(8K)\). Summing the geometric-scale tail, the four conventions and at most \(C^{|I|}\) choices of entries gives (D12) for these exclusions, with an appropriately small constant. If every such exclusion is absent then every finite physical chain passes every test by induction in \(k\). The earlier conditions for a tested domain follow from the earlier global successes, so the first violation would have been included.

We include one more exclusion on \(I\). For each selection, on **complete success on \(I\)** of the empty history for the ordinary free boundary, exclude spacings less than \(\lambda_{\min I}\gamma^{p |I|}\) in its physical spectrum. Use
\[
                 p=\frac{s_*}{2\cdot 10^4 K^2}
\]
as in BOOTSTRAP §3.1. To prove (D12) also for this part, use the finite diagonalizer and real phases \(D(\sigma)\) from (T8). Only the singleton energies, bare bonds and the integrated extracted diagonal terms occur. If \(\sigma,\sigma'\) differ at \(y\), their phase difference is \(\pm 2h_y\) plus a term with two-point quotient at most \(C\delta\) in that field on the complete success set. Indeed the bare bonds are fixed and (I20) sums at \(y\) for all extractions. These estimates apply to the same fixed labels on both samples without sorting any spectrum. Thus on any interval of \(h_y\) of length one the change in the difference lies between one and three times the distance in absolute value, with upper bound less than \(\pi\). For two such real differences each within chord \(2\gamma^{p|I|}\) of zero, their distance is at most \(2\pi\gamma^{p|I|}\), by the circle chord inequality. The bounded field density therefore gives probability at most \(C\gamma^{p|I|}\) for this pair on the success set, including equality of the eigenvalues. The argument bounds the intersection and uses no division by the probability of success. Sum over at most \(4^{|I|}\) pairs and all selections. This proves (D12) for the union, reducing \(d_0\).

### 2.1. Deterministic conclusions on avoidance

When no \(A_I\) occurs, (I33)–(I34) hold in all finite intervals with no exceptional set. Both actions of the finite-volume diagonalizers have uniform exponential locality by the endpoint estimate of INTERVALS §8.1. In particular they have interval approximants to distance \(s\) with error at most \(C\|O\|e^{-Ts/(8K)}\) on an initial interval, for both actions, with a possible factor two when using normalized partial trace. Equations (T7)–(T8) hold with \(\mathcal R=\varnothing\). The period is simple by the last exclusion. The estimate (B30) is now deterministic for every sufficiently large dyadic \(r\) and every center. Indeed (T11) uses no exceptional segments, the initial diagonal layer has only one crossing bond per boundary, and the comparison of the two finite means after (T11) uses only the available spacing bound and \(5p<1/(10^5K)\) as in BOOTSTRAP §8.1. In particular for \(\|O\|\le1\) supported within radius \(r/10\) of the center, the error in comparing the means on the box of radius \(r\) to the infinite means on the line at the **same averaging length**, uniformly over all lengths including infinity, is at most
\[
                             2e^{-Tr/(4\cdot10^4 K)}.             \tag{D13}
\]
Here the infinite means on the line mean the averages in the infinite system, with \(N=\infty\) understood as their norm limit. Their existence follows by the proof of (B30). All statements are simultaneous over selections, since the estimates were deterministic.

Take a subsequence along centered doubling boxes giving convergence of the diagonalizing conjugations on the dense family of local Pauli strings, in both directions, as in INTERVALS §8.2. Uniform exponential locality gives precompactness and the two limits are inverse trace-preserving maps. By (D13) and finite simplicity we have \(E=\mathcal W\mathcal D\mathcal W^{-1}\), by the proof of (B2). The closeness in (I34) passes to the limit. In particular in the diagonal frame, \(\mathcal D\mathcal W^{-1}(Z_x)\) is within \(C\gamma^{\beta/2}<1/4\) of \(Z_x\) by contractivity. Its sign equals that \(Z_x\) pointwise. This proves all the assertions of part 1 subject to obtaining the lists.

## 3. Constructing and comparing the laws — **proved**

Here are the details of the probability argument. The finite conditioning bounds are the asymmetric Lovász local lemma in the form of Moser and Tardos, [arXiv:0903.0544v3](https://arxiv.org/pdf/0903.0544v3), Theorem 1.1, and the conditional estimate in Haeupler, Saha and Srinivasan, [arXiv:1001.1231v5](https://arxiv.org/pdf/1001.1231v5), Theorem 2.1 Eq. (3). We include the elementary proofs for this application. For the infinite-volume law I use a swap of two samples across bonds on which even mixed assignments are safe.

Put \(b_0=d_0 T\), \(x_I=e^{-b_0|I|/2}\), and \(\eta=2\sum_{l\ge1}l e^{-b_0 l/2}\). For large \(T\), by \(-\log(1-x)\le 2x\) for \(0\le x\le1/2\),
\[
         x_I\prod_{J\ne I:\ J\cap I\ne\emptyset}(1-x_J)
                    \ge x_I e^{-\eta |I|}\ge e^{-b_0|I|}.
\]
Condition the product measure on the avoidance of any finite collection \(\mathcal C\) of the interval events. The normalizing probability is positive, and the conditional probability of any \(A_I\) not in the collection is at most \(x_I\). To prove this, use induction on the size of the collection, starting with (D12). Positivity at a new size follows by removing one event and applying the previous bound. For the conditional estimate first remove from the conditioning all intervals meeting \(I\). The remaining conditioning is independent of \(A_I\). Restoring the removed exclusions costs at most the product of the inverses of their \(1-x_J\)'s by the induction bound on adding them one by one. This proves the assertion. The same removal argument for an arbitrary event on \(m\) positions bounds its conditional probability by its product-measure probability times \(e^{\eta m}\).

Let \(\nu_B\) be the law conditioned on avoiding all \(A_I\) contained in a finite interval \(B\), with the rest of the line left free. Take two independent samples, from \(\nu_B,\nu_{B'}\) where \(B\subseteq B'\), allowing equality. For \(I\subseteq B'\) call \(I\) dangerous if some choice, at each site, of the **entire local data vector** of the first or the second sample realizes \(A_I\). This property is invariant under swapping any set of sites between the samples. For any disjoint family of these intervals of total length \(l\), the probability they are all dangerous is bounded by
\[
                           (2 e^{2\eta-b_0})^l .                  \tag{D14}
\]
Use the conditional probability bound on the two samples on their union. Before conditioning, each prescribed mixed choice of vectors has exactly the original product law, and there are \(2^l\) choices. Independence on disjoint intervals gives (D14).

A bond is safe for a swap if it is crossed by no dangerous interval. For \(m\) successive candidate bonds the probability that none is safe is at most
\[
                              C e^{-c T m}.                       \tag{D15}
\]
Indeed in that case dangerous intervals cover at least \(m\) sites. A subfamily of disjoint ones meeting this stretch has total length at least \(m/2\). To see this, take a minimal subcover of the sites of the stretch to be covered. No three remaining intervals have a point in common since then one is contained in the union of two others. In spatial order of their left endpoints there are no containments, so every second one is disjoint. Use the longer of the two disjoint families. Bound the maximum \(V\) of the disjoint lengths using \(t=b_0/4\). As in (L4), expand \(e^{tV}\) over subfamilies of a maximizing family and bound by summing over every disjoint subfamily. Apply (D14) and drop disjointness. There are at most \(m+l\) intervals of length \(l\) meeting the \(m\) left sites of the bonds. This gives
\[
   \mathbb E e^{tV}\le
     \exp\left(\sum_{l\ge1}(m+l)e^{tl}(2 e^{2\eta-b_0})^l\right)
                                \le e^{tm/4}
\]
for large \(T\). Markov proves (D15).

For a test interval \(I_0\subset B\) at distance \(\ge m\) from both endpoints of \(B\), find a safe bond among the first \(m\) on each side, starting with the bonds just leaving \(I_0\). When both exist swap all sites between these bonds. Every exclusion intersecting the swapped sites either lies wholly between the bonds and is common to both laws, or crosses a safe bond and is automatically avoided after recombination. All other exclusions are unchanged. The swap is an involution because the dangerous intervals are invariant under it. On the successful event this transformation preserves the joint conditioned measure. To verify this, partition by the chosen bonds, use invariance of the unconditioned product under the corresponding fixed swap and the invariance just proved of the joint avoidance indicator there. The two normalizations are constants. Thus the marginal laws on \(I_0\) have total variation distance at most \(2C e^{-cTm}\) by (D15).

Taking expanding boxes gives a limit in total variation on every fixed finite interval. The limits are consistent, hence define a probability law on the line by the countable product extension theorem. Equivalently, take a weakly convergent subsequence on the compact product of the coordinate ranges and use the already determined finite marginals. The bound implies the same law for every exhaustion by intervals since two boxes can be compared via a larger common box. Thus the law is stationary. Every \(A_I\) has probability zero by convergence on its finite set in total variation. The one-sided domination gives (D9). For two bounded intervals separated by \(d\) bonds, take now two samples *from the same* finite-box law. Swap the whole right part at the first safe bond in the gap. This also preserves the conditioned law by the same argument. On success the joint test of the left and right intervals in one sample becomes the test of the left from one and the right from the other. Consequently the joint law has distance at most \(C e^{-c T d}\) from the product in total variation. Pass first to the limit on finite intervals, then to half-lines by approximation of events in the two measures by cylinder sets. For the latter, the events approximable in measure for the sum of the two measures form a monotone class containing the cylinder algebra. This proves part 2 except for continuity. It also proves existence of deterministic lists by taking any sample outside the countable union of the null events.

For continuity at a fixed \(g\), first truncate the list of scales used to define each \(A_I\) in a fixed finite box. For the gap exclusion replace complete success by success through the cutoff. The error probability under \(\mu\) tends to zero uniformly in \(g\) by the scale-tail estimate in §2 applied to all subintervals. At finite cutoff the tests are almost surely locally stable as \(g\) changes, as we now justify. With the empty history, at any fixed finite scale only finitely many coefficients are needed to compute all tests with bounded domains. Initially this holds by the finite label sets. Going back through one step from any bounded order, the number of appended triads is bounded by their order lower bound \(\beta L_i\). The constituent orders are bounded since they add with at most the specified reduction on a crowded center, and those centers always have order \(<L_{i+1}\). The extracted diagrams in denominators have orders bounded by the current scale. Hence induction back to zero gives finitely many trees. Their profiles vary continuously in sup norm in \(g\) wherever the required previous denominators are nonzero, by multiplication, integration and (I5). A test needing a previous success has just those nonzero denominators. In evaluating type II one also requires the current type I. All coefficients on these domains are functions of the physical data alone, since the auxiliary variables determine passing conditions only. Equality at a required comparison has probability zero by conditioning on the physical variables and using the continuous \(\lambda_x\) at that comparison. This applies to the gap exclusion as well by continuity of finite spectra and the independent multiplier. Thus the finite-cutoff indicators converge almost surely along any sequence of kicks tending to the chosen one. Dominated convergence gives convergence in probability for the events, and the scale tail removes the cutoff. The normalizations of the conditioned laws on the fixed box are bounded below uniformly by the finite product of \(1-x_I\). This proves local total variation continuity for those laws and, using the uniform estimate (D15) for the limit, for part 2.

## 4. Independent densities and all but finitely many spins — **proved**

We first work jointly with a random array from part 2, independent uniform choices from the lists, and independent uniform \(v,v'\) on \([-1,1]\). Call this the joint law. A superscript \(0\) denotes the period with the same selection before the displacements. In particular \(T_j^0\) is its limiting time average. The baseline estimates of §2.1 hold on a common full-measure event. We will pass to a **fixed** array in §4.4. No conditional density estimate uniform in the tiny displacements is needed.

### 4.1. Bounds under the joint law

For unconditioned finite-box inequalities on the displaced chain or the original selection, start with the original product law of the arrays, conditioning also on the selection and normalized displacements. Then the fields have independent bounded densities, independent of bonds, with common bounds on support and density independent of the position. This is because the continuous list entries were drawn before shifting. The same facts hold on each free box for the baseline. Thus (P5) of CURVATURE for \(A=Z_j\), simplicity by (W10)–(W11), and (P10) apply. Changing the array law costs \(e^{\eta l}\) on \(l\) sites by (D9). In particular in either version on any interval of length \(l\) containing \(j\), for a fixed \(C_1<\infty\) independent of small \(\gamma\),
\[
 \begin{split}
 \mathbb E\sup_{N,N'\ge N_0}
     \|S_{I,N}(Z_j)-S_{I,N'}(Z_j)\|^2&\le C_1^l/N_0,\\
 \mathbb E|\tau_I(U_I Z_j)|^{-1/4}&\le C_1^l ,
 \end{split}                                                       \tag{D16}
\]
and the finite spectra are simple almost surely. Here \(S_{I,N}\) is the mean in the physical box, with \(\infty\) allowed. The expectations are for the joint law and one cannot at this stage omit the randomness of the lists.

Write \(\kappa=1/(8K)\), \(b=\kappa/10^6\) and \(N_s=\lceil e^{20bTs}\rceil\). For any fixed pair of intervals of lengths at most \(10^4 s\), using the same or different versions, the mean comparison through \(N_s\) extends to all \(N\) with added error \(2e^{-bTs}\) except with probability at most \(e^{-10 bTs}\), for \(T,s\) large. This is exactly the proof of (D1) with (D16) in place of (P5), since \(2C_1^{10^4 s}e^{-18bTs}\le e^{-10bTs}\) after increasing \(T\). Arbitrary dependence of the two boxes and of the comparison event on the disorder is allowed.

For deterministic early-time comparisons we record the following consequence of (T7)–(T8) in any baseline volume of length \(l\). For an operator of norm at most one on an interval \(I\), its baseline orbit at integer time \(t\) has an approximation within distance \(a\) of \(I\) with error
\[
                          C l(1+|t|)e^{-\kappa T a/5}             \tag{D17}
\]
for \(a\ge20\). Use three buffers of width \(\lfloor a/3\rfloor\) as in (T11), with no exceptional sites and only singleton partition energies. No restriction on the original size of \(I\) is used. The constants are uniform, and a contraction can be used for the approximation by taking the normalized partial trace at cost of an additional factor two.

### 4.2. Convergence in centered boxes

Let \(D_s=[-s,s]\) with dyadic \(s\). In \(D_s\) the displaced period equals \(F U^0_{D_s}\), where \(F\) is the extra diagonal rotation from all displacements conjugated by the transverse layer. Truncating it to terms with site or bond index \(|x|\le s/20\) costs at most \(C e^{-T^2 s/20}\) by geometric summation. Its truncated support lies within distance \(s/20+1\) of the origin. Relative to the product of the displaced period in \(D_s\) and the displaced outside periods in \(D_{2s}\), adding the two bonds gives left boundary insertions \(G\) supported on the boundary pairs, also by conjugating those rotations by the transverse layer. Use (D17) with \(a=\lfloor s/3\rfloor\) on \(Z_j\) for \(|j|\le s/10\) and on the truncated \(F\). The approximations have supports disjoint from \(G\). Thus the two commutators with \(G\) after \(t\) baseline steps have norm at most
\[
                       C s(1+t)e^{-\kappa T s/20}.
\]
As in (B19)–(B20), place the first insertion into the orbit by (D6), bounding the commutator by the one for the baseline spin plus twice the sum of the commutator bounds for \(F\) through that time. Then telescope the boundary insertions over \(t\) steps. The two displaced orbits on \(D_s,D_{2s}\) differ by at most
\[
                    C s(1+t)^3 e^{-\kappa T s/20}\le e^{-2bTs}
                                \quad(0\le t\le N_s)               \tag{D18}
\]
for all sufficiently large \(s,T\). This argument allows \(F\) to make a very large change near the origin.

By (D16) and the comparison following it, except with probability at most \(C s e^{-10bTs}\), all spins \(|j|\le s/10\) have means differing by at most \(3e^{-bTs}\) between the two boxes, uniformly in length including infinity. Also by (D16), except with probability at most \(C s C_1^{2s+1}e^{-bTs/8}\), they satisfy
\[
                |\tau_{D_s}(U_{D_s}Z_j)|\ge e^{-bTs/2}.
\]
These bounds are at most \(e^{-cT s}\) with \(c>0\) after increasing \(T\). Sum over doublings. Almost surely for all sufficiently large \(s\), simultaneously for \(|j|\le s/10\), the infinite-chain means are within \(6e^{-bTs}\) of the means on \(D_s\). Indeed the same Cauchy criterion as in (D3) applies, with the finite-time limit the true physical one. The infinite-chain norm limits \(T_j\) exist, are invariant, and commute by finite simplicity on the same centered boxes. The finite infinite-time mean has tracial norm at least the displayed trace by Cauchy–Schwarz and invariance of the pairing. This proves (D11) for the joint law.

### 4.3. Comparison far from the origin

The centered-box conclusion alone does not show that distant spins have barely changed. For large \(|j|\) take \(r\) the largest dyadic radius at most \(|j|/100\), put \(I=[j-r,j+r]\) and take \(s\) the **first** dyadic radius at least \(10|j|\). Then \(s\le4000 r\) and \(|D_s|\le10^4r\).

In \(I\) the two versions of the period differ in norm by at most \(C e^{-T^2(|j|-r)}\). Thus their orbits of \(Z_j\) differ by at most \(C t e^{-T^2(|j|-r)}\). This permits a second comparison between the displaced chain in \(I\) and in \(D_s\). Use (D17) on the baseline orbit in \(I\) to distance \(\lfloor r/3\rfloor\). Its approximation commutes with the boundary insertions restoring the bonds to the rest of \(D_s\). The displaced orbit in \(I\) has the same commutator estimate up to twice its orbit difference just bounded. By telescoping as in (D18), both early-time comparisons through \(N_r\) thus cost at most \(e^{-2bTr}\) apiece. No estimate on dynamics in the complement of \(I\) is used.

Apply (D16) to both comparisons. For each \(j\) the failure cost is at most \(2 e^{-10 bTr}\), summable over \(j\) since \(r>|j|/200\). At the endpoints of the chain of comparisons use (D13) on \(I\) and the almost sure bound in §4.2 on \(D_s\). Almost surely, for all sufficiently large \(|j|\),
\[
                          \|T_j-T_j^0\|\le C e^{-c T |j|} .        \tag{D19}
\]
Here and in §4.2 the eventual estimates use only local tests with failure probability at most \(C e^{-c T r}\) at the respective radius. The deterministic statements about baseline localization hold for every avoiding array.

### 4.4. Freezing the array

For each of the centered tests at scale \(s\) and the two comparisons in §4.3 at site \(j\) and scale \(r\), the event uses only the data in \(D_{2s}\) or \(D_s\), respectively. By Markov applied to the failure probability conditional on the array, we can replace the exponents \(c\) in the bounds \(C e^{-c T s}\) or \(C e^{-c T r}\) by \(c/2\) at cost of a further summable probability over arrays. Consequently for almost every fixed array those conditional bounds hold eventually for reference choices and jitters. The conditional simplicity assertion in all finite boxes also holds for almost every array by Fubini. Fix any such array also having the avoidance property.

On each set of \(l\) sites the probability of a failure under the now allowed choices and jitters is bounded by its conditional probability times \(C_2^l\), where \(C_2\) uses only the list sizes and \(M_1\). This follows by a density ratio to uniform choices and normalized uniform displacements on each support. The bound holds even for deterministic choices. Since \(l\le10^4 r\) or \(l\le5s\), the conditional bounds still sum for \(T\) large. Simplicity passes by the same absolute continuity. This proves (D11) and (D19) with one fixed array for all the laws in part 3. The probability-one set of remaining choices need not be the same for the different laws. This argument is why a bound on the actual physical field density uniform over all sites is unnecessary.

### 4.5. One simultaneous change of basis

Write \(P_i=\operatorname{sgn}T_i^0\) and \(P'_i=\operatorname{sgn}T_i\) for \(|i|>m_0\), with \(m_0\) sufficiently large after the random onsets. By (D8), contractivity and (D19), both arguments of the sign are within \(1/4\) of \(Z_i\). As in CURVATURE §6 the sign is Lipschitz there with constant 16, so \(\|P_i-P'_i\|\le C e^{-c T |i|}\), and enlarge \(m_0\) until the sum of these distances is below \(1/8\). For \(m>m_0\) let
\[
      D_m=2^{-|A_m|}\sum_{F\subseteq A_m} P'_F P_F,\qquad
                     A_m=\{i:m_0<|i|\le m\},
\]
temporarily using \(D_m\) for an operator. Products within each family commute. Adding one new index \(i\) changes the contraction by at most \(\|P'_i-P_i\|/2\), since the new pair of factors can be placed together between \(P'_F\) and \(P_F\). Each partial operator intertwines the spins on its index set by toggling a subset index. Its limit \(D\) exists, is within \(1/16\) of one, and intertwines every retained pair. The polar unitary \(S\) of \(D\) has the same intertwining property.

In fact \(S\) has exponential tails about the origin. Truncate the index set at \(m=\lfloor s/10\rfloor\) and replace each sign in the average by the sign of the corresponding infinite-time mean in the box \([-s,s]\), \(s\) dyadic. By (D13) and §4.2 this costs at most \(C s e^{-c T s}\) for large \(s\), using telescoping products and the sign bound. Dropping the remaining indices cost at most another \(C e^{-c' T s}\). For large \(s\) the approximant is within \(1/8\) of one. On this ball the polar factor is Lipschitz. For example use \(D(D^*D)^{-1/2}\) and the binomial series about 1, where \(\|D^*D-1\|\le 17/64\), the absolute coefficients are at most one and the series of derivative majorants converges. This gives local unitary approximants with exponential accuracy.

The requested automorphism is \({\rm Ad}_S\circ\mathcal W\) with \({\rm Ad}_S(O)=S O S^*\) and \(\mathcal W\) from the baseline. Conjugation by \(S\) or its inverse is uniformly exponentially local. At distance \(d\) for an operator initially on an interval, take a local approximant to \(S\) in radius at most \(d/2\) and at least \(d/4\) for large \(d\). If disjoint it commutes with the operator, and otherwise its whole support is within the \(d\)-enlargement. Combine the two conjugations by splitting the allowed distance in half, absorbing finite initial distances into a sample-dependent constant. The automorphism maps \(Z_i\) to \(P'_i\) on the retained sites, so the trace identities and exact commutation follow. The small error (D19) and (D8), enlarging \(m_0\) once more, prove the claimed closeness. This does not identify the whole invariant algebra of the displaced system.

## 5. Checks and scope

**Numerical.** verify_ensembles.py tests the conditioning and domination inequalities on a finite product space, including two-replica swaps, their measure preservation, the disjoint-interval estimate and the approximation of the limiting marginal. It also checks finite spin label slopes, the conjugated displacement, sign estimates, polar alignment, randomized threshold stability and exponent balances. The construction and all asymptotic statements are analytical. For the early- and late-time comparisons see also verify_shield.py, verify_propagation.py and verify_curvature.py.

**Limitations.** The distributions are chosen to exploit the summable probability cost of *individual* diagram exclusions. Under product iid disorder one must handle actual occurrences of these events, which is a different step. In particular, domination of each finite marginal by (D9) cannot be used in reverse to transfer the almost sure conclusion to the reference product law. Nor does bounded variance imply a uniform upper density in (D10). These restrictions concern the law of the spatial disorder. The time dynamics of the entire appendix uses precisely the two layers of NOTES.

## 6. Fixed supports for a continuum of kicks — **proved**

In part 1 of Theorem D one can keep the lists fixed while varying \(g\) on a **set of positive Hausdorff dimension**, and replace each entry by a set of positive dimension as well. This strengthens the simultaneous quantifier in that part. It has a different cost from the density version in part 3. No interval of common kicks is asserted.

**Theorem D′.** For every sufficiently small \(\gamma>0\) there is a compact Cantor set \(C_g\subset[\gamma^3/8,\gamma^3/4]\) of positive Hausdorff dimension and one fixed collection of position-dependent compact sets \(H_{x,a},K_{e,b}\), each in the interior of its indicated band and of positive dimension, such that all conclusions of part 1 hold **uniformly for every choice** of one element of a field set at each site, one element of a bond set at each edge, and one common \(g\in C_g\). The elements can in particular be sampled independently with non-atomic laws, with order-one variances in the two-band example using both bands with fixed positive probabilities. The dimensions can depend on position. Alternatively use just \(J_e=g\) everywhere with the same conclusion for field choices and kicks. This includes a single field ensemble working on a positive-dimensional portion of that ray. The construction still uses (I11)–(I12) and the combinatorics listed in INTERVALS §6 on the empty history.

### 6.1. How fine a net suffices

Take \(z=g/\gamma^3\). Measure differences of the inputs inside a given test domain in the maximum norm on the field and bond entries and on \(z\). Suppose two inputs have distance \(\Delta\) and **both** have passed the ordinary tests at all earlier steps for the relevant subdomains with the empty history. Constants in the following comparison are independent of the scale. The normalizations \(B(t)\) and the diagram lists are identical since the tests are performed at the same \(\gamma\) and with the same boundary conventions.

For a triad at scale \(k\) and one of its products \(P_i\) of (I14), one has
\[
 \begin{split}
      |P_i'-P_i|&\le C_K L_k \Delta,\\
      \|a'(t)-a(t)\|_\infty&\le B(t)\gamma^{-C_* L_k}\Delta
                    \quad\text{if both current type I tests pass}.   \tag{D20}
 \end{split}
\]
Here primes denote the second input. To see this use the two-point induction (I19)–(I21) with \(\Delta\) for the distance and no treatment steps. At (I4), \(2\gamma^3 z\) varies by at most \(2\gamma^3\Delta\), and the on-site rotation of the axis by the changed field costs at most \(2\gamma^3 z\Delta\) since \(|b(s)|\le1/2\). Thus each initial perturbation quotient is at most \(3\gamma^{|I|}\), absorbed in (I19) by small \(\varepsilon\). In a test domain of length at most \(8K L_k\), the total change from bare fields and bonds in \(D_{uv}\) is at most \(C_K L_k\Delta\). The extracted terms cost \(C_K L_k\delta\Delta\) by summing (I20) over sites. The latter estimate during induction follows from the preceding (I19) exactly as there, without needing a designated varying site. This proves the first line of (D20) by the chord bound and the product rule for three contractions. For the second, in (I21) replace \((k+2)^2\) by \(C_K L_k\). All changes in the product of coefficients use the inductive quotients with the same distance and the same factor \(B(t)\). The extra \(C_K L_k\) is absorbed by increasing \(c_3\) by a fixed constant, since \(L_k\le 2^{L_k}\). The product estimate for concatenations just below (I21) completes the induction with \(b\beta/2\ge c_3+1\) there. There are no re-expressions or moving frames due to treatments. If necessary choose \(s_*\) in \(\varepsilon=\gamma^{s_*}\) still smaller at the outset to retain (I20) for the increased constants. This proves (D20) with fixed \(C_*\). The argument never requires testing the intervening segment.

Use stricter comparisons at net points. Require \(P_i\ge 2\varepsilon^{|g_{\rm cen}|}\) in type I and \(\|a(t)\|_\infty\le B(t)/8\) in type II for non-crowded centers. In defining exclusions at that scale require only the **ordinary** earlier successes. The probability bounds in §2 still apply, since the constant changes are those used there with \(\lambda_x=2\) and the earlier conditions are those of INTERVALS. For the physical spacing exclusion require minimum chord at least \(2\gamma^{p l}\) on complete ordinary success in an interval of length \(l\). Thus before union over the nets the failure probabilities can be bounded by \(\gamma^{d_1 L_k}\) for all tested triads on a prescribed domain at step \(k\) and \(\gamma^{d_1 l}\) for the spacing exclusion, decreasing \(d_1>0\). Each bound is uniform in the chosen kicks and bond values and in fixed translations of the product field bands within the designated ranges.

Choose \(B_*>0\) so large that for all sufficiently small \(\gamma\), at precision \(\Delta\le\gamma^{B_* L_k}\), (D20) transfers the stricter type I condition to the ordinary one, and then the stricter type II to the ordinary one. This is possible by \(|g_{\rm cen}|<2L_k\) and \(B_*>C_*+1+2s_*\), increasing \(B_*\) if needed. For the spacing exclusion use precision \(\Delta\le\gamma^{B_* l}\). The physical period changes by at most \(3l\Delta\) by telescoping, so the stronger spacing gives the ordinary spacing by disjoint-disk matching on linear interpolation of the parameters. Take \(B_*>p+1\) as well.

### 6.2. Supports and simultaneous selection

For \(m\ge\log 4\) use
\[
        C(m)=\left\{(1-r)\sum_{j\ge0}a_j r^j:
                   a_j\in\{0,1\},\ r=e^{-m}\right\}.
\]
The set is compact, and has an \(\epsilon\)-net in itself of cardinality at most \(2\epsilon^{-\log 2/m}\) for \(0<\epsilon<1\), by truncating after \(\lceil\log(1/\epsilon)/m\rceil\) digits. It has dimension \(\log 2/m\). Indeed the net argument gives the upper bound, and the probability law of independent fair digits assigns mass at most \(4 l^{\log 2/m}\) to an interval of length \(0<l<1\). For \(r^j\le l<r^{j-1}\) such an interval can meet at most four level-\(j\) cylinders, since the minimum gap between them is at least \((1-2r)r^{j-1}\). Each cylinder has mass \(2^{-j}\). Sum the mass bound over any cover for the dimension lower bound. In particular the law is non-atomic.

Take \(z\) in an affine copy of \(C(m_0)\) inside \([1/8,1/4]\). For each field support at \(x\) and bond support with left end \(x\) take offsets in a positive multiple of \(C(m_0(1+|x|)^2)\), with multiplier at most one so small that translates of a fixed inner subband remain in the desired band. Draw independent base entries uniformly in these inner subbands. The final sets will be translates of the indicated offset sets by the selected entries. For \(J_e=g\) use no bond offsets or lists. In all cases the sum of the dimensions paid for \(z\) and all the offset sets, even allowing the fixed number of choices per support, is at most \(C/m_0\) by summability, with \(C\) independent of \(\gamma\). Take \(m_0\) large enough that \(B_* C/m_0<d_1/4\). The constants of §6.1 can be fixed before \(m_0\) since the inner subbands are fixed.

On \(I\) choose the bands and net points of the offsets on \(I\) and of the common \(z\), all at precision \(\epsilon=\gamma^{B_* L_k}\) for the scale-\(k\) tests. Include every stricter exclusion of §6.1 for these choices and the four boundary conventions. At this scale \(|I|\le8K L_k\) if a test occurs. The number of joint choices is at most
\[
                       C_2^{|I|+1}\gamma^{-d_1 L_k/4}
\]
by the net bounds. At each such choice use the probability estimate of §6.1 on the independent base entries. The spacing test uses the same argument with \(|I|\) in place of \(L_k\). These are countably many local exclusions only on the base entries. Summing the bounds over all \(k\) with \(L_k\ge |I|/(8K)\), adding the spacing bound and making \(\gamma\) smaller gives (D12) with some \(d_0>0\). Thus §3 gives a collection of base entries avoiding every exclusion. Position dependence here affects stationarity, which is unnecessary for this selection. The proof of convergence in total variation on each fixed window and avoidance in the limiting law used only the uniform probability bounds and independence before conditioning.

For these entries prove success of the ordinary tests by induction at once for **all** selections. Given any scale-\(k\) configuration on a domain, select nearby net values for the relevant offsets and for \(z\), extending them to an allowed global configuration with that common \(z\). All earlier ordinary tests have passed for both configurations by induction. The net input must therefore pass the stronger current tests. Equation (D20) transfers them to the input under consideration. This proves complete ordinary success for all choices. The spacing net now applies because complete ordinary success has just been proved also at its distinct net points. This yields the spacing bound in part 1. All the deterministic conclusions of §2.1 follow uniformly. This proves Theorem D′.

**Numerical.** verify_cantor.py checks the cylinder estimates, net sizes and aggregate cost, simultaneous profile, chord, product and spacing perturbations, and exponent margins. The checks of the periodic inverse and the selection argument are also in verify_periodic.py, verify_sensitivity.py and verify_ensembles.py. The finite examples do not approximate a localization threshold.

**Scope.** This strengthens the claim about varying \(g\) at fixed lists in §1 only on the stated Cantor set. The allowed disorder supports need not have the same dimension at different sites. These singular continuous laws are distinct from the density version of Theorem D.
