**Proved for the specified disorder families.** At fixed finite frequency I obtain a complete set of independent, commuting, quasi-local conserved spins for the original two-layer chain with iid fields uniform on \([-\pi,\pi]\), small uniform kick \(g>0\) and iid \(J=\lambda u e^{-Y}\), where \(u\) is uniform on \([1,2]\), independent of \(Y\), and \(\Pr(Y\ge y)=\exp(-[\log(1+y)]^\delta)\) for \(y\ge0,\ 0<\lambda,\delta<1\). For each fixed kick in a small open interval the result holds almost surely. Almost surely on one sample it also holds throughout that interval outside a set of Hausdorff dimension at most zero. Every conserved spin can be given positive overlap with its own \(Z_j\). All quasi-local observables have operator-norm Cesàro limits after the thermodynamic limit. There are **no exact cuts**, but the bond density is unbounded at zero. A separate proof gives strict memory at every site under the weaker bond-tail condition (ED1), which is implied for instance by \(\Pr(|J|\le C e^{-y})\ge c y^{-\alpha}\), \(0<\alpha<1\). For arbitrary bounded bonds independent of the fields I prove high-probability, volume-uniform memory at a tagged site through \(\exp(g^{-1/8})\) directly and \(\exp(\exp(t\sqrt{\log t}))\), \(t=\log(1/g)\), using spatial lemmas of De Roeck, Hannani and Huveneers. I give all-time spectral criteria and prove an unconditional all-time theorem for a variant with an additional smooth disordered pulse. The ordinary unmodified weak ray \(J=g\) at infinite time remains open here.

# Spin memory in a weakly kicked Ising chain

Status labels apply to whole sections, including their intermediate assertions, unless another label is given. The linked appendices are parts of these notes. The probability statements concern quenched samples. All infinite-line results take volume to infinity before the stroboscopic time limit. I use “open” for ranges of the indicated strengths and distribution parameters. The proof for the example does not give an open ball in the space of arbitrary additive changes to all bonds. Raising every bond above a positive floor removes its key hypothesis.

### Shortest routes through the proofs

* **Every-site memory without a level assumption.** Read §1 and §1.1 here for a direct proof including the logarithmic refinement (ED1). Section 1.2 gives the simultaneous exception bound (ED5) for memory alone. Alternatively, [INPUTS §§1–2 and §4](INPUTS.md) prove the requested strict memory for the bond model under (P1), including the example in result.json. That alternative integrates the variation of finite spectral projections to control the spin mean uniformly in averaging length. A trace bound that decays more slowly than the sum of future errors proves strict positivity. This route needs neither the cluster induction nor a level-statistics assumption. [CURVATURE](CURVATURE.md) gives an independent estimate using spectral curvature and covers more variants.
* **Complete phase at fixed parameters.** Read [MASS §§1–7.2](MASS.md), with [INPUTS §§1–3](INPUTS.md) for all the elementary inputs to this claim. The joint estimate (A38) tracks the smallest field-velocity difference and the number of nearly indistinguishable levels. It tolerates unresolved pieces in the induction. A conditional analytic estimate as the weak bonds are restored controls cancellations between product levels. The resulting spacings suffice to follow every label. A final partition by successful components gives \(\tau(Z_j Q_j)>0\) at **all** sites. The tracial projection formula in §1 gives \({\cal M}_j\ge|\tau(Z_j Q_j)|^2>0\). No spatial diagram bounds are needed. MASS §§8–9 extend the proof to weak interaction at finite kick and to additional finite-range pulses scaled across weak bonds. MASS §10 relaxes the tail requirement beyond every fixed exponent in (A31), using varying exponents in the induction.
* **Same disorder sample across kicks in result.json.** Read [UNIFORM §§1–5](UNIFORM.md). The uniform-kick slice at the start of §4 allows the exact parameter \(v=\tan(g/2)\). Use the polynomial identities through (Z29), the size choices in §4.3 and the passage in §5, skipping §4.1 and the treatment of approximation errors. The rare large-interval failures and the short-interval tests for all histories use different resolutions. This gives a sufficiently small total degree for a dimension-zero exceptional set. Sections 6–7 and the several-parameter version are strengthenings beyond result.json.
* **Independent conserved spins.** [CURVATURE §§5–6](CURVATURE.md) and §2 here already give density \(1-O(tg^{1/8})\). For the larger \(1-O(g^{1.03})\) set in the uniform example, use [RESONANCE §§B–D](RESONANCE.md) and [SPECTRUM §§1,4](SPECTRUM.md). The stronger density under (P1) uses [LABELS](LABELS.md), in particular its finite-interval inputs (J23) from [LONG_TIME](LONG_TIME.md) and the proof of (B12) in [BOOTSTRAP §3.2](BOOTSTRAP.md). Only that argument from BOOTSTRAP is needed, with the original field tests. [CENTER](CENTER.md) proves centrality and the assertions on averaging for the selected algebra. The new labeling preserves all spins of a successful initial component even if their axes rotate substantially.
* **Simultaneous variation under (P1).** [PARAMETERS](PARAMETERS.md) uses (Q3) of [RATES](RATES.md), (M3) of [RANK](RANK.md) for finite linear combinations, and the explicit finite tests there and in LABELS §5. The proof uses exact rational tests on successively more accurate unitary approximants and controls the difference to the physical evolution. The exceptional-set statement concerns single draws across the parameter continuum. For every individual parameter fixed in advance, the probability of failure is zero.
* **Ordinary disorder.** The proof of (2)–(5) in §2 below is independent of the infinite-time results and of the spatial diagram construction. For the longer window use [LONG_TIME](LONG_TIME.md). The physical all-size test is (I1)–(I2) in [INTERVALS](INTERVALS.md), weakened to a single threshold per length in LONG_TIME. A different test appears in §3 here. For ordinary disorder with a modified drive start with [SMOOTH §§1–2](SMOOTH.md) for the actual hypotheses.

### Results by disorder law and drive

| Main claim | Assumptions beyond §1 | Proof and status |
|---|---|---|
| Positive memory at every site, conserved spins at high density, and operator-norm convergence of the spin averages | A lower bound on the probability of very weak bonds **or** of very weak local kicks | [CURVATURE, Theorem P](CURVATURE.md), **proved** |
| The first row for a single sample simultaneously outside a set of Hausdorff dimension zero in the kick, or codimension at least one in several parameters | The iid power-tail example \(J=\lambda\exp(1-v^{-1/\alpha})\), \(v\) uniform on \((0,1)\), with the same primitive randomness throughout (Z1)–(Z2) | [PARAMETERS, Theorem Z](PARAMETERS.md), **proved** |
| Independent conserved spins at lower density \(1-Ce^{-ct\log t}\) with exact dephasing on their transformed algebra | (P1) on bonds, also the vanishing fraction of modified bonds in (J22) | [LABELS](LABELS.md) and [CENTER](CENTER.md), **proved using the DHH spatial lemmas for the density** |
| Complete diagonalization with every conserved spin having positive overlap at its own site | Independent bonds with (A31), including (A30) from result.json | [MASS](MASS.md), **proved without spatial diagrams** |
| The complete phase simultaneously in the kick except on a set of Hausdorff dimension at most zero, with smooth restrictions of the projection and the local inverse of the difference operator | A single realization of (A30) as in (Z20). Also joint variation outside a set of codimension at least one | [UNIFORM](UNIFORM.md), **proved** |
| An exact time-independent Hamiltonian for the step, with an expansion in the kick to all orders on each local algebra outside a small set near zero | Original two layers in (A30). For the spin means (P1) suffices. The qualification on the expansion is (L22) | [LOGARITHM](LOGARITHM.md), **proved** |
| Complete conserved family, all powers of the local difference equation and positive memory on every local matrix algebra | (P1) with \(0<\alpha_0<1\), a smooth additional sequence (F31) of independent small rotations | [TRAIN](TRAIN.md), **proved without spatial diagrams** |
| Complete conserved family and operator-norm Cesàro projection for all observables | A stronger tail as in (W1) | [WEAK_LINKS, Theorem W](WEAK_LINKS.md), **proved** |
| Simple singular continuous residual spectrum, mean-square dephasing, entanglement growth and propagation at the scale \(\exp((\log\log N)^\delta)\) in the exponent sense of (PA1)–(PA3) | Original two layers, (A30) at a fixed uniform small positive kick | [PATHS](PATHS.md) and [JETS](JETS.md), **proved** |
| Singular continuous spectral measures off the conserved part, common returns, matching exponents for entropy growth, mean-square dephasing and spin propagation | The iid weak-bond mixture (N1), uniform kick | [MOTION](MOTION.md) and [PROFILES](PROFILES.md), **proved** |
| Positive memory at every site and extensive independent integrals with every kick and Ising bond bounded away from zero at fixed parameters | Independent, position-dependent fields, exponentially small on designated intervals | [CORRIDORS, Theorem F](CORRIDORS.md), **proved**, also a pair-kick variant |
| Complete uniform diagonalization for all choices from lists of independent field and bond values, or a stationary correlated law. All but finitely many conserved spins and positive memory at all sites for a continuous independent version | Original two layers, position-dependent lists as in (D7) or (D10), or the conditioned law of (D9) | [ENSEMBLES, Theorems D and D′](ENSEMBLES.md), **proved using the no-activation case of the DHH lemmas** |
| Complete family, entire invariant algebra, memory at every site, finite-interval spacing and velocity bound | Uniform kick, iid bounded-density fields and bonds with (B1), additional weak pulses with independent controls in §2 of the proof | [BOOTSTRAP, Theorem B](BOOTSTRAP.md), **proved using DHH geometric and counting lemmas** |
| Same results with independent angles, allowing all positive rotations | (B1) with the countable train of \(X,Z,ZZ\) rotations specified by (J1) and §1.1 | [INDEPENDENT, Theorem J](INDEPENDENT.md), **proved using the same DHH lemmas** |
| Complete family, positive memory of every local operator, and sharp all-time loss \(\sin g+O(g^{1+1/50})\) for arbitrary bounded bonds | Two original layers plus a smooth train of global Ising layers, with iid spatial profiles allowed and train smaller than every power of the kick | [SMOOTH, Theorem G](SMOOTH.md), **proved with the same DHH lemmas** |
| Memory at every time through \(\exp(g^{-1/8})\) with high probability for a tagged site | Arbitrary bounded bond angles | §2 below, **proved** |
| Leading mean loss \(\sin g+O(g^{1.02}+1/N)\) and a sample-dependent estimate for averages of length \(N\le\exp(g^{-1/500})\) | Uniform field angles and uniform kick | [RESONANCE, (A1)–(A3)](RESONANCE.md), **proved** |
| An infinite-time test on reciprocal pairs of an auxiliary matrix at fixed resolutions | Hypothesis H, uniform tagged field | §3 below, **proved as an implication** |
| Exact localized conserved spins and a two-sided quasi-local automorphism | Bounded bonds and the physical interval spacing and velocity condition S | [INTERVALS, (I1)–(I3)](INTERVALS.md), **proved as an implication** |
| Longer unconditional window \(\exp(\exp(t\sqrt{\log t}))\) with \(t=\log(1/g)\), and infinite time under a polynomial probability test | Bounded bonds and small kicks as in (T1), including \(J=g\) | [LONG_TIME, (T1)–(T5)](LONG_TIME.md), **proved**, with the indicated conditional strengthening |

For the first two rows, see §1 below for conventions and WEAK_LINKS §1 for the models, with the tail changed to (P1). CURVATURE uses the definitions of the partitions and the elementary coefficient estimates in WEAK_LINKS, with its own thresholds. Its all-time proof needs no hypothesis on level statistics. Its small-kick error estimates also use §2 below or RESONANCE. In particular (W7) gives the leading loss with no time restriction under (P1) in the uniform-kick case. Robustness here includes changes preserving the specified lower tail. The argument does not cover adding a perturbation that makes every bond uniformly strong. There are no exact cuts in the continuous bond example (W2).

[LOGARITHM](LOGARITHM.md) gives the effective time-independent Hamiltonian directly as an interaction in physical spin coordinates. Its lift is close to the undriven Hamiltonian in disorder-averaged interaction norms. The quenched expansion (L23) has a quadratic leading loss with a coefficient of infinite expectation. The linear mean loss (W7) requires a separate estimate near resonances.

[RESPONSE](RESPONSE.md) strengthens Theorems B and J to strict memory for every nonzero strictly local observable simultaneously. It also excludes strictly local nonscalar conserved operators in the original two-layer drive when the kick and bond angles have nonzero double-angle sines. For that drive the extension to every local observable would be false by a telescoping example.

[ENSEMBLES §6](ENSEMBLES.md) gives fixed, independent non-atomic disorder supports working for every realization and every kick in a positive-dimensional Cantor set, including an option with \(J=g\).

[RANK](RANK.md) strengthens the all-time assertions to positive definiteness for finite linear combinations and gives a positive density of independent conserved signs even without taking the kick small.

[RATES](RATES.md) proves almost sure error \(O_j(1/N)\) for the scalar memory average in Theorem P. It also proves the operator-norm rate \(O_O(1/N)\) for local observables under the open-chain polynomial test of LONG_TIME and in Theorems B, J, G and parts 1–2 of Theorem D. It gives quasi-local solutions of the corresponding difference equations. Its projection variation bound (Q3) is a second proof of the estimate behind (P5) for spin generators. In (Q7) it gives a uniform stability estimate of order \(\delta\log(e/\delta)\) in the norm \(\delta\) of a finite-period change, with a factor exponential in volume.

[SPECTRUM](SPECTRUM.md) proves an operator estimate for the modulus of the spin mean. After dephasing, the leading loss in mean absolute value is \(2g/\pi\). The annulus condition (26) is verified under the disorder assumption of Theorem P, or under the polynomial interval test of LONG_TIME. Equation (V37) gives an unconditional finite-resolution result for ordinary bonds, including the ray \(J=g\).

[OPTIMAL](OPTIMAL.md) gives the sharper estimate (OP1) for the whole averaged spin. The operator obtained by kicking just the tagged site approximates it with \(O(g^{1.03})\) expected norm error, uniform over averaging lengths in the same ranges. For (A30), the expected distance of \(Z_j\) to the nearest conserved involution and the expected distance to the whole invariant algebra are both asymptotic to \((8/\pi)g\log(1/g)\). It gives the order-\(g\) difference and a larger correction common to the two distances.

[PEAKS](PEAKS.md) proves the sharp maximal loss, an unconditional obstruction to uniform polarization at every site and a Poisson-integral fluctuation law.

[PATHS](PATHS.md) treats residual dynamics in the example of result.json. It distinguishes every ordered transition by using derivatives in the joining angles when a change of spectators cancels the field derivatives. Equation (PA4) gives the leading time variance about the **positive** memory, and (PA5)–(PA6) give the mean spin commutator profile and leading entropies through order two. The leading laws hold in disorder probability and almost surely along a specified subsequence. The exponent bounds hold almost surely for all sufficiently large windows. [JETS](JETS.md) proves the fixed-degree product separation (JT1) and hence the Gaussian limit for the normalized residual spin correlation, the position profile in time probability and the leading entropy rates for periodic pure product inputs for every Rényi order from one to infinity.

[PROFILES](PROFILES.md) sharpens MOTION for (N1). It gives a normal limit for the normalized residual spin correlation over times, a spatial profile for the squared commutator, and the leading entropy per site for every Rényi order from one to infinity with periodic pure product input. The leading laws at arbitrary observation times are in probability over the disorder. A deterministic subsequence of window lengths gives almost sure versions. A nonzero-frequency Fourier line of the single-site entanglement signal is unnecessary for localization in this example.

[PULSES](PULSES.md) extends the first two theorems to arbitrary small finite-range time-dependent pulses with suitable weak-link probabilities. It permits independent extra interactions, gives a near-borderline tail (U12) and proves (U3) at ordinary disorder without any tail condition.

[TRAIN](TRAIN.md) proves complete localization and strict memory on the whole local algebra for the single-logarithm weak-bond law with an additional independent smooth pulse. Its velocity induction combines a short-interval measurement with the ability to leave one interval unresolved at an intermediate stage. The counting argument does not require the DHH lemmas.

[LOOPS](LOOPS.md) combines complete diagonalization with strict memory on every finite matrix algebra for an additional pulse family, with the single-logarithm disorder law (V1), exponent below one half.

[CONTROLS](CONTROLS.md) treats a weak additional pulse sequence. It obtains an abelian invariant algebra and positive memory for **every** nonzero strictly local operator simultaneously, while excluding strictly local nonscalar integrals.

[REPLICAS](REPLICAS.md) gives equivalent or sufficient spacing tests on two correlated copies, using just eigenvalue lists. It verifies the uniform-amplitude test at two solvable limits. Equation (R7) shows how to use a test only on field derivatives.

[PROPAGATION](PROPAGATION.md) gives the finite-box comparison that transfers exponential-time bounds on the spread of an observable to estimates at all averaging times. It is used in CORRIDORS and LONG_TIME.

The LABELS, ENSEMBLES, BOOTSTRAP, INDEPENDENT and SMOOTH rows and the last two rows use the spatial and counting results of De Roeck, Hannani and Huveneers [arXiv:2612.37679v1](https://arxiv.org/pdf/2612.37679v1) detailed in INTERVALS §§3 and 6–7. The other rows have proofs independent of that preprint. The modulus law and transfer estimates in SPECTRUM specify separately where they use LONG_TIME or SMOOTH. [CLUSTERS](CLUSTERS.md) proves a level estimate through logarithmic lengths and [LANDSCAPES](LANDSCAPES.md) proves the version of the spatial probability argument needed in LONG_TIME.

**Prior work and status.** I read Bo Chen's static [PC-663 contribution #1916](https://github.com/OpenRSI-Foundation/physics-commons/issues/1916) at [commit dd5b23e](https://github.com/bochencs/pc0663-heisenberg-mbl-prethermal-memory/blob/dd5b23ecf8503edce39fa899702db238e760146d/PROOF.md) and [DelicateNorman's review #1929](https://github.com/OpenRSI-Foundation/physics-commons/issues/1929). I checked the signed-direction probability estimate, the grouping of close levels and the quadratic comparison with a scalar time filter. RESONANCE adapts those ideas to this unitary, with a separate matrix argument for the exterior of a resonant region. [Source comparisons](sources/COMPARISON.md) give the theorem and equation numbers for the nearby static MBL and periodic-drive results, including prethermal heating bounds, and specify what I checked.

**Refuted estimates in a static comparison.** [STATIC](STATIC.md) gives exact finite counterexamples to the ordered perturbation estimate (L1), the summed overlap bound (L3) and the clean-region transition bound (K13) with the normalization after (K15) in [Azodi and Rabitz](https://iopscience.iop.org/article/10.1088/1367-2630/adedae/pdf). This leaves the static phase question open.

## 1. Model and limits — **proved**

On any finite open interval \(\Lambda\) of the line set
\[
 U_\Lambda=e^{-i V_0} e^{-iD_0},\quad
 V_0=\sum_{x\in\Lambda}g_x X_x,\quad
 D_0=\sum_{x\in\Lambda}h_x Z_x+\sum_{x,x+1\in\Lambda}J_xZ_x Z_{x+1}.
\]
The Pauli matrices have eigenvalues \(\pm1\). The independent \(h_x\) have densities bounded by \(M\) and support in \([-H,H]\), with fixed finite \(H,M\). The bounded bonds and kicks are fixed independently of the fields or can be conditioned on independently of them, with \(|g_x|\le g\). One example has independent uniform fields on \([-\pi,\pi]\), independent uniform bonds on \([-J,J]\), \(0<J<1\), and uniform kick \(0<g<g_0\). One can vary both distribution parameters and the kicks. Unit period is a convention. Both layers can have duration \(1/2\) with twice the indicated local strengths. At zero kick every \(Z_x\) is conserved. There is no smallness restriction on \(J\) in the proof.

Write \(\alpha(A)=U^\dagger A U\), let \(\tau_\Lambda=2^{-|\Lambda|}\operatorname{Tr}\), and use the full tracial state, with no fixed magnetization restriction. Define
\[
 C_{\Lambda,j}(n)=\tau_\Lambda\!\left(\alpha^n(Z_j)Z_j\right),\quad
 C_j(n)=\lim_{\Lambda\uparrow\mathbb Z}C_{\Lambda,j}(n),\quad
 {\cal M}_j=\lim_{N\to\infty}\frac1N\sum_{n=0}^{N-1} C_j(n).
\]
These are sample quantities. Positive \({\cal M}_j\) is memory at the site. We distinguish this from \(\mathbb E{\cal M}_j>0\) and specify probabilities when asserting memory. For a state obtained from the trace by the density \(1+\epsilon Z_j\), \(|\epsilon|\le1\), the mean of the measured spin is \(\epsilon C_j(n)\). This gives an operational test for loss of a local bias.

Each step in either time direction enlarges support by at most one site on each side, since the diagonal gates commute. Thus the thermodynamic limit stabilizes for each \(n\). In the completion of local operators for the inner product \(\tau(A^\dagger B)\), \(\alpha\) is unitary. Its invariant subspace has orthogonal complement the closure of the range of \(1-\alpha\), by taking adjoints. The averages of \(\alpha^n\) vanish on that range by telescoping, hence on its closure by contraction. Thus \({\cal M}_j\) exists and is the squared norm of the invariant projection of \(Z_j\). In particular it belongs to \([0,1]\). The same holds in finite volume. The following identity works in either case:
\[
 2(1-C_j(n))=\|\alpha^n(Z_j)-Z_j\|_{2,\tau}^2
 \le \|\alpha^n(Z_j)-Z_j\|^2.                                      \tag{1}
\]
Here and below an operator norm has no subscript. The trace of a product of Hermitian matrices is real by cyclicity.

### 1.1. A direct infinite-time memory theorem — **proved**

Here is a self-contained route to the spin conclusion. It works even at a tail close to \(1/y\) in the **negative logarithm** of the coupling. The subsequent sections address other conclusions, including long times without such a tail.

Keep the two-layer model, field assumptions and independent bounded bonds of §1, with \(\cos g_x\ge c_0>0\). Kicks may be deterministic or fixed by independent data. Fix \(J_0>0\), and choose \(\sigma=1\) or 2. Assume for some \(c>3\), uniformly for every bond and all sufficiently large \(y\),
\[
 \Pr(|J_e|\le J_0 e^{-y})\ \ge\
    \frac{\sigma\log 2}{y}
          \big(\log\log y+c\log\log\log y\big).                      \tag{ED1}
\]
All logs here are natural. **Then almost surely \({\cal M}_j>0\) at every site.** For \(\sigma=2\) each spin mean even converges in operator norm. For \(\sigma=1\) the spatial approximation below is in tracial Hilbert norm. Both (A30) and (P1) imply (ED1) with \(\sigma=2\). Thus this proof alone gives an open range of fixed nonzero kicks and iid bond strengths with memory. The condition is sufficient, with no necessity claim about the phase. For example, with \(U_e\) independent uniform on \((0,1)\), take
\[
      J_e=\lambda\exp(1-U_e^{-1/\alpha}),\quad
         0<\lambda,\alpha<1,\qquad 0<g_x=g<\pi/2.
\]
All these parameters vary on open intervals. The probability at \(J_0=\lambda\) is \((1+y)^{-\alpha}\), so (ED1) holds at \(\sigma=2\). The same conclusion holds if one independently uses this law with any fixed positive probability at each bond and an ordinary bounded law otherwise.

These examples have a useful check against a trivial local conservation law. For nonzero \(\sin(2g_x)\) and \(\sin(2J_e)\) everywhere, no nonscalar strictly local operator is fixed. In fact writing the kick and diagonal layers as \(K_{\rm kick}\) and \(D_{\rm gate}\), a fixed operator \(O\) satisfies \(K_{\rm kick}^\dagger O K_{\rm kick}=D_{\rm gate} O D_{\rm gate}^\dagger\). The left side does not involve the site just outside the left endpoint \(x\) of the support interval. Comparing the two exterior sign sectors on the right forces \(O\) to commute with \(e^{2iJ_{x-1}Z_x}\), hence with \(Z_x\). Then the right side commutes with \(Z_x\), forcing \(O\) to commute also with \(K_{\rm kick}Z_x K_{\rm kick}^\dagger\). These two spin axes generate the site matrix algebra. Removing that site and iterating proves the assertion. Both sine conditions hold almost surely in the continuous example and in (A30) at the specified positive kicks. The tracial-bias test above uses the full infinite-temperature state. It imposes no energy or magnetization constraint on the kicked chain.

**First, an integrated estimate in a field.** In dimension \(D\), for any unitary \(V\) and Hermitian contraction \(A\), put \(U(x)=V e^{-ixA}\) and \(S_N=N^{-1}\sum_{l<N}U^{-l}AU^l\), including \(S_\infty\) by finite-dimensional averaging. Let \(\|\cdot\|_*\) be \(\|\cdot\|_{2,\tau}\) for \(\sigma=1\) and operator norm for \(\sigma=2\). For \(x\) with the density and support bounds above,
\[
  \mathbb E_x\sup_{N,N'\ge L}\|S_N-S_{N'}\|_*^2
                                  \le C_{H,M} D^\sigma/L .           \tag{ED2}
\]
This is the normalized version of the curvature argument in [CURVATURE §2](CURVATURE.md). Here is the argument in brief. First take \(V\) simple so that only finitely many collisions occur on the compact interval, by analyticity of the discriminant. Away from collisions write eigenvalues as \(e^{-i\phi_i}\) with angles locally ordered in an interval of length \(2\pi\). In the instantaneous eigenbasis,
\[
 \phi_i'=A_{ii},\qquad \phi_i''=\sum_{j\ne i}
                     \cot((\phi_i-\phi_j)/2)|A_{ij}|^2 .
\]
Indeed differentiating the eigenvalue equation gives the first formula and \(\langle j|i'\rangle=-i_{\rm im} z_j A_{ji}/(z_i-z_j)\) for \(z_i=e^{-i_{\rm im}\phi_i}\), \(i_{\rm im}^2=-1\). Differentiate the first formula and take the two real parts to obtain the second.

Sum \(f(\phi_j-\phi_i)\) over \(i<j\) to form \(F\), with \(f(u)=u(2\pi-u)/2\) on \([0,2\pi]\) extended periodically. The sum is independent of the cut. One has \(|F'|\le\pi D^2\). With \(\Delta=\phi_j-\phi_i\) in each pair, the difference of its angle-gradient entries is \(2\pi(j-i)-D\Delta\). Hence
\[
 F''=\sum_{i<j}\big([2\pi(j-i)-D\Delta]\cot(\Delta/2)|A_{ij}|^2
                            -(\phi_j'-\phi_i')^2\big)
           \ge 2\pi\sum_{i<j}|\cot(\Delta/2)|\,|A_{ij}|^2-D^2 .
\]
Use \(\Delta\cot(\Delta/2)\le2\) for \(\Delta\le\pi\) and the complementary angle and index difference \(D-(j-i)\) otherwise. The total negative cost is bounded by \(D\,{\rm Tr}(A^2)\).

At a collision \(F'\) jumps only upwards. The slopes of a colliding cluster as a multiset are the eigenvalues \(v_i\) of \(A\) compressed to its eigenspace. Indeed the root displacements under an increment \(u\) are \(O(|u|)\) by normality. On any subsequence with convergent orthonormal eigenvectors and scaled displacements, project the equation for \(U(x)(1-i_{\rm im}uA+O(u^2))\) to this eigenspace and divide out \(u\). This gives the claimed multiset with a full eigenbasis. Terms between clusters therefore have equal left and right derivatives. Within a cluster the first-order term is \(\pi|u|\sum_{i<j}|v_i-v_j|\). The interval derivatives have limits at the collision by the lower bound on \(F''\) and the bound on \(F'\), so these secant slopes determine the jump. Integrating the displayed inequality on the simple intervals now bounds the integral of \(\sum_{i\ne j}|A_{ij}|^2/|z_i-z_j|\) by \(C_H D^2\), using \(2/|z_i-z_j|\le1+|\cot(\Delta/2)|\). The off-diagonal geometric mean has modulus squared at most \(2/(L|z_i-z_j|)\) for \(N\ge L\). This bounds the integrated squared unnormalized Hilbert–Schmidt norm of \(S_N-S_\infty\) even with the supremum inside. Divide by \(D\) for the normalized trace, or dominate the operator norm directly. The triangle inequality gives (ED2). For arbitrary \(V\) approximate by simple unitaries, first with a finite maximum over finite \(N,N'\), then take increasing maxima and include infinity by continuity of the finite-dimensional limit.

**Second, successive cuts.** For large integers \(m\) write \(v=\log m,\ y_m=\exp(m/v),\ K=\sigma\log2\). Delete the bonds in (ED1) at \(y=y_m\), giving finite nested components almost surely. Let \(B_m\) contain \(j\). Almost surely eventually
\[
            |B_m|\le n_m=\left\lfloor(1-6/v)y_m/K\right\rfloor .   \tag{ED3}
\]
In fact for independent cut probabilities at least \(p\), the chance of more than \(n\) sites is bounded by \((1+np)(1-p)^n\). Couple to independent cuts at probability \(p\) and sum over the two independent counts of uncut bonds before the first cuts, with \(k+1\) decompositions of \(k\) failures. At the right side of (ED1), \(n_m p=v+(c-1)\log v+O(1)\). The failure probability is at most \(C/(m v^{c-2})\), summable.

On length success compare the free period on \(B_m\) with its product at the preceding cuts. Their distance is at most \(J_0 n_m e^{-y_{m-1}}\), with \(y_{m-1}\ge(1-2/v)y_m\) eventually by differentiating \(m/\log m\). Both have the required right twist \(e^{-ih_j Z_j}\). At \(L=\lceil e^{(1-4/v)y_m}\rceil\) the averages up through \(L\) differ by at most \(L J_0 n_m e^{-y_{m-1}}\) by telescoping. For either system (ED2), conditionally on the bonds and other fields, gives mean squared deviation after \(L\) from its own \(L\)-mean bounded by \(C e^{-2y_m/v}\), since \(D^\sigma\le e^{(1-6/v)y_m}\). By Markov and summability the two systems' means therefore differ by at most \(3 e^{-y_m/(2v)}\) in \(\|\cdot\|_*\) eventually almost surely, **uniformly over \(1\le N\le\infty\)**. The product mean is the preceding component mean tensored with identities.

These estimates telescope with tail \(O(e^{-y_m/(2v)})\) after scale \(m\), since the increments of \(y_m/\log m\) tend to infinity. At any finite \(N\) the limiting mean is the physical one by finite propagation. Zero bonds, if present, need never be restored. By uniform convergence the limiting value at infinity is the limit as \(N\to\infty\) of the physical means in \(\|\cdot\|_*\). Call it \(T_j\). The free mean on \(B_m\) approximates \(T_j\) within the same tail, establishing the spatial approximation and respecting the required order of limits.

**Third, the limit cannot vanish.** Infinitely often \(B_m\) is much shorter than \(y_m/v\). To see this use \(m=2^i\), \(l_i=\lfloor y_m/(v i^{1/3})\rfloor\). Require a cut at distances between \(l_i/2\) and \(l_i\) on each side. These trials are independent for large \(i\) since the annuli are disjoint. By (ED1) and \(1-(1-p)^k\ge1-e^{-kp}\) their probabilities are at least \(c' i^{-2/3}\). Thus they occur infinitely often by the product bound on failure, giving \(|B_m|\le2l_i+1\).

For the normalized finite trace \(b_B=\tau_B(U_B Z_j)\), conditionally on the bonds,
\[
                   \mathbb E_h |b_B|^{-1/4}\le C^{|B|}.            \tag{ED4}
\]
Indeed this Fourier sum has all-plus coefficient of modulus \(2^{-|B|}\prod_{x\in B}|\cos g_x|\). Starting with this coefficient release fields one by one, keeping the all-plus frequency on the still unreleased sites. Each step has form \(A e^{-ih}+B' e^{ih}\) with preceding coefficient \(A\). For \(0<w<1/2\) a modulus below \(w|A|\) forces \(|B'|\ge |A|/2\) and confines \(e^{2ih}\) to a disk of radius \(2w\) about a specified point. This costs probability at most \(C_H M w\) by chord length and bounded support. Thus each conditional negative fourth-root moment of the ratio is bounded by a constant by tail integration. Iteration proves (ED4).

On the short occurrences above, Markov and (ED4) imply \(|b_{B_m}|>e^{-y_m/(4v)}\) eventually, since the failure bound \(C^{2l_i+1} e^{-y_m/(16v)}\) is summable. This trace pairs the conserved period with the spin, so its magnitude is at most the tracial Hilbert norm of the finite spin mean at infinity. It exceeds the tail to \(T_j\) for large such \(m\). Consequently \(\mathcal M_j=\|T_j\|_{2,\tau}^2>0\). Intersect over the countably many \(j\).

**Proved limitation of this cutoff estimate.** For iid bonds with cut probability asymptotic to \(K'\log\log y/y\), \(K'>0\), the component length divided by \(y\) has almost sure limsup \(1/K'\). For the upper bound use the same \(y_m\), length \(B y_m\) with \(B>1/K'\), summability of \((1+np)(1-p)^n\) and \(y_{m+1}/y_m\to1\). For the lower bound take \(u_i=i^{3i}\) and \(0<B<1/K'\). On one side the chance of **no** cut at threshold \(u_i\) in the disjoint annulus of distances \((B u_{i-1},B u_i]\) is \(i^{-BK'+o(1)}\), by the independent product formula. This happens infinitely often. The probability of any such cut at smaller distances is \(O(i^{-3}\log i)\), summable. This gives the lower bound by a countable choice of \(B\). Thus (ED3) at the required volume cost cannot hold at all large scales when \(K'<K\). This concerns this estimate alone and says nothing about heating.

**Numerical.** See verify_edge.py, verify_boundary.py and verify_curvature.py with their saved outputs for the two-sided length formula, scale margins, angular curvature, geometric averages and trace bounds. The finite-time theorem in §2 is independent of (ED1).

### 1.2. A quantitative exception bound for the same sample — **proved**

Take the hypotheses of §1.1, now with uniform \(g_x=g\in(0,\pi/2)\) and the same disorder sample throughout. For fixed \(J_0>0\) put
\[
 K_0=\liminf_{y\to\infty}\frac{y}{\log\log y}
                      \inf_e\Pr(|J_e|\le J_0e^{-y}).
\]
If \(K_0>\sigma\log2\), almost surely the convergence in \(\|\cdot\|_*\) and strict positivity in §1.1 hold simultaneously at every site and all kicks except a set of Hausdorff dimension at most
\[
                         \frac{2\log 2}{K_0+(2-\sigma)\log 2}.      \tag{ED5}
\]
Use zero for \(K_0=\infty\). In particular the dimension-zero memory statement applies even to laws lighter at weak bonds than (P1), for instance with tail asymptotic to \((\log\log y)^2/y\). Here is a proof that uses a single finite test for all late times. Complete diagonalization in result.json has a separate proof.

Fix \(\sigma\log2<k_0<K_0\). With \(y_m\) of §1.1 the lengths are eventually at most \(y_m/k_0\) at a fixed site almost surely. Indeed use the geometric estimate there with a tail coefficient strictly between \(k_0\) and \(K_0\). The resulting probabilities are \(m^{-1-\epsilon_0}\) or smaller for some \(\epsilon_0>0\). Condition on such bond data. Use small \(\epsilon>0\), \(L=\lceil\exp((1-2\epsilon)y_m)\rceil\). For each of the two periods on the new component (free and preceding product), write \(\mathcal A\) for its action by Heisenberg conjugation and \(T\) for its finite spin mean at infinity. Test
\[
 \left\|\big(L-(L-1)\mathcal A\big)^{-1}Z_j-T\right\|_{\rm HS}^2
                              \le D^{2-\sigma} e^{-2\epsilon y_m},    \tag{ED6}
\]
with unnormalized Hilbert–Schmidt norm. On any nonconstant phase ratio \(z\) the squared modulus of the resolvent factor equals \((1+L(L-1)|1-z|^2)^{-1}\). It is at most \(2/(L|1-z|)\) for \(L\ge2\), and at least one fifth of \(\min(1,4/(L^2|1-z|^2))\), by splitting at \(L|1-z|=2\). Thus this test bounds \(\|S_N-T\|_*\) by \(\sqrt5\,e^{-\epsilon y_m}\) simultaneously for \(N\ge L\). At each fixed kick the integrated estimate preceding (ED2) and Markov give probability of failure at most
\[
       C\exp[-(1-\sigma(\log2)/k_0-4\epsilon)y_m].
\]
Both periods are simple almost surely at a fixed kick by INPUTS §1, which also covers vanishing bonds. Thus on almost every section of the varying field the discriminant is nonzero somewhere, which suffices for the curvature proof even if the zero field value itself gives a collision.

To count exceptional intervals work on a compact kick interval in \(v=\tan(g/2)\) coordinates. Period entries are rational with common denominator of degree \(2n\) for \(n\) spins, with numerators of degree at most \(2n\). Thus the \(D^2\)-dimensional matrix \(\mathcal A\) has common denominator and degrees \(\le4n\). As in (Z10) of PARAMETERS the value at zero of the rational expression
\[
                    u(1-(1-u)\mathcal A)^{-1}Z_j
\]
by continuous extension is \(T\), by its action on eigenvalue ratios. At simple spectrum the determinant denominator has order \(D\) at zero since the fixed subspace has dimension \(D\). Its coefficient at that order, after clearing the common entry denominator, is nonzero as a polynomial in \(v\) almost surely. At \(v=0\) the bare spectrum is simple by varying a differing field in each pair. Exclude its finitely many zeros, over all steps a countable set. Division of the order-\(D\) coefficients in the adjugate formula now gives rational entries of \(T\) with common denominator and degrees \(O(nD^2)\). The same bound holds for the resolvent in (ED6), so the squared test uses a polynomial sign of degree \(O(nD^2)\) after clearing denominators, or constant truth. This argument works on almost every field sample for the fixed bond data, with no approximation in \(g\).

By integration of the fixed-kick estimate and Markov, almost surely eventually the total length of the two failure sets at step \(m\) is \(\le e^{-a_0 y_m}\), \(a_0=1-\sigma(\log 2)/k_0-5\epsilon>0\). They have at most \(\exp[(2(\log2)/k_0+o(1))y_m]\) components by the degree bound. For \(0<d<1\) the summed \(d\)-powers of interval lengths are at most the number to power \(1-d\) times total length to power \(d\) by concavity. The sums over \(m\) converge when \((1-d)2(\log2)/k_0<d a_0\). Dropping finitely many steps at a time covers the limsup with arbitrarily small mesh and cost. Points have zero cost and the parameter change is bi-Lipschitz.

Outside this limsup all averaging lengths at each late step compare to within \(C e^{-\epsilon y_m}\), by (ED6) above \(L\) and the short comparison \(LJ_0 n e^{-y_{m-1}}\) through \(L\). Telescope as in §1.1. The short-component trace argument is simultaneous on compact kick intervals because \(b_B(g)=(\cos g)^{|B|}b_B(0)\), and the short occurrences have length \(o(y_m)\). Thus the lower bound there exceeds the new tail. Take countable exhaustions of kick intervals and sites, and let \(\epsilon\downarrow0,\ k_0\uparrow K_0\) along sequences. The physical failure set is contained in each corresponding exceptional set, giving (ED5).

**Numerical.** The last calculations in verify_edge.py check both bounds on the resolvent factor, the rational pencil and trace identity, and the dimension exponent.

## 2. Unconditional theorem — **proved**

The following tradeoff will be useful. Choose \(a,d,c>0\), \(b>1+\sqrt 3\), satisfying
\[
 a<d,\qquad 3a\log_2 b<c<1-a-d.                                  \tag{2}
\]
Let \(t=\log(1/g)\), \(R=\lfloor g^{-a}\rfloor\). There are constants \(C,g_0,\xi>0\), depending only on these choices and \(M,H\), such that for \(0<g<g_0\) and any tagged \(j\), in any volume, except on a set of probability at most
\[
 C(1+t)g^{d-a},                                                     \tag{3}
\]
there is a Hermitian involution \(Q_j\) supported in \(B=\Lambda\cap[j-R,j+R]\) obeying
\[
 \|Q_j-Z_j\|\le Cg^{1-a-d},\qquad
 \|[U_\Lambda,Q_j]\|\le e^{-2\xi t R}.                            \tag{4}
\]
The event and the operator depend only on data in \(B\). The same statement in infinite volume uses \(\|\alpha(Q_j)-Q_j\|\). Consequently
\[
 \sup_{0\le n\le \exp(\xi tR)}(1-C_{\Lambda,j}(n))
       \le C g^{2(1-a-d)}                                           \tag{5}
\]
on that event, including the infinite-chain version. Indeed the spin difference in (1) is bounded by twice the first error in (4) plus \(n\) times the second. The disorder mean of the supremum is bounded by the right side of (5) plus twice (3). This also controls any stroboscopic average within the window.

For instance \(a=1/8,d=1/4,c=61/100,b=3\) satisfy (2). One may take \(\xi=1/400\) in this example for sufficiently small \(g\). In particular the time in the summary follows, since \(tR/g^{-a}\) tends to infinity. More generally every
\[
             0<a<\frac{1}{2+3\log_2(1+\sqrt3)}
\]
is available by choosing \(b\) just above \(1+\sqrt3\), then \(d\) just above \(a\). These are sufficient exponents only.

### 2.1. Interactions and spatial weights — **proved**

Work on the box \(B\) with free ends. All suprema below include all field values in the supporting cube, even bad samples. The labels of an interaction are a nonempty interval \(I\subset B\) and a flip set \(F\subset I\). A term is
\[
              v_{I,F}(s)X_F,\qquad X_F=\prod_{x\in F} X_x ,
\]
where a function means diagonal multiplication in the spin basis \(s\in\{\pm1\}^B\). It may depend on spins in \(I^+\), the interval plus its two nearest neighbors clipped to \(B\), and on **all fields** in \(B\). This last allowance is important for differentiating the construction. The interval \(I\) is called its core here. For two terms the product coefficient is \(v(s)w(s^F)\), where \(s^F\) flips the signs in \(F\), and the flip set becomes \(F\triangle G\). Cores at distance greater than one commute, even if their diagonal neighborhoods overlap.

Put \(\lambda=\log b,\ \rho=g^d,\ m(I,F)=2|I|-|F|\), and denote the supremum of a coefficient by \(|v|_0\) and the maximum of the suprema of its first field derivatives by \(|v|_1\). Use
\[
 |V|_\kappa=\sum_{I,F}
 \big[e^{\kappa m(I,F)}|v_{I,F}|_0+
       \rho e^{(\kappa-\lambda)m(I,F)} |v_{I,F}|_1\big],
       \qquad \kappa\ge\lambda .                                   \tag{6}
\]
The norm is on a specified decomposition. All estimates construct such decompositions. It dominates the operator norm. With \(F,G\) in \(I,J\) respectively,
\[
 m(I\cup J,F\triangle G)=m(I,F)+m(J,G)-2(|I\cap J|-|F\cap G|).
\]
Thus products whose cores have connected union can be charged to the product of their costs in (6). This holds for arbitrarily many factors by the same identity on sets, with the product rule on derivatives. One can temporarily use arbitrary nonempty sets as cores for this calculation. If the union is connected, it is an interval and the coefficient has the required spin dependence. Adjoint preserves the cost. We use Hermitian terms by taking Hermitian parts when appropriate. Diagonal projection \(P\) retains \(F=\varnothing\), and \(1-P\) retains \(F\ne\varnothing\), so neither increases (6).

### 2.2. A regularized inverse with a fixed loss of decay — **proved**

At a step write \(D=D_0+W\) with \(W\) real diagonal, \(|W|_\kappa\le\rho/4\). Set \(\kappa'=\kappa-3\lambda\ge\lambda\). Given a Hermitian \(V\), we construct a Hermitian \(A\), globally \(C^1\) in the fields, satisfying
\[
 |A|_{\kappa'}\le C_1\rho^{-1}|V|_\kappa.                          \tag{7}
\]
On samples for which every \(I,F\ne\varnothing,s\) satisfies
\[
 |1-e^{-i\Delta_F D(s)}|\ge\eta_{I,F},\quad
 \eta_{I,F}=\rho b^{-m(I,F)},\qquad
 \Delta_F D(s)=D(s)-D(s^F),                                        \tag{8}
\]
we also have the exact relation
\[
             A-e^{-iD}Ae^{iD}=(1-P)V.                              \tag{9}
\]

For \(\eta=\eta_{I,F}\) define a periodic \(C^3\) function
\[
 f_\eta(x)=\frac{1-e^{ix}}{\eta^2}\,
 p\left(\frac{2-2\cos x}{\eta^2}\right),\qquad
 p(u)=
 \begin{cases} 1/u & u\ge1,\\
 \sum_{j=0}^3(1-u)^j & 0\le u<1.
 \end{cases}
\]
The derivatives through order three match at 1. It equals \(1/(1-e^{-ix})\) outside the cutoff and \(f_\eta(-x)=\overline{f_\eta(x)}\). We use
\[
                \|f_\eta^{(j)}\|_\infty\le C\eta^{-1-j},
                   \qquad 0\le j\le3 .                             \tag{10}
\]
Indeed, inside the cutoff the numerator is at most \(\eta\) and its positive-order derivatives at most one, while the first inner derivative of the argument of \(p\) is at most \(2/\eta\) and derivatives of orders two and three at most \(2/\eta^2\). Outside, differentiate the reciprocal directly. Here all \(\eta\le1\).

For a term with \(F\ne\varnothing\), multiply its coefficient by \(f_\eta(\Delta_F D(s))\). Sum these terms to get \(A\). This proves (9) on (8), including the sign since the flip coefficient of \(e^{-iD}Ae^{iD}\) picks up \(e^{-i\Delta_F D}\). The symmetry of \(f_\eta\) preserves Hermiticity.

To prove locality of this multiplier, let \(I_{pq}\) extend \(I\) by \(p\) sites on the left and \(q\) on the right, ranging from zero to the available space. Set
\[
 x_{pq}=\Delta_F\left(D_0+\sum_{J\subseteq I_{pq}} W_J\right),\qquad
 y_{pq}=f_\eta(x_{pq}).
\]
Although \(D_0\) is written in full, its difference uses only \(I^+\). The double backward differences \(z_{pq}=y_{pq}-y_{p-1,q}-y_{p,q-1}+y_{p-1,q-1}\), with negative indices treated as zero, sum to the full multiplier. The piece \(z_{pq}\) depends on spins only in \(I_{pq}^+\). We claim
\[
 \begin{split}
 \sum_{p,q}e^{2\kappa'(p+q)} |z_{pq}|_0
       &\le C\eta^{-1}(1+\rho/\eta)^2,\\
 \sum_{p,q}e^{2(\kappa'-\lambda)(p+q)} |z_{pq}|_1
       &\le C\eta^{-2}(1+\rho/\eta)^2 .                            \tag{11}
 \end{split}
\]

Here are details for the mixed terms, where separately discarding the localization at one end could lose half the decay. Omit \(J\) with \(\Delta_F W_J=0\) identically. Each remaining \(J\) meets \(I^+\). Assign its difference to the smallest extension \((u,v)\) containing \(J\). Then \(u+v\le |J|\). Write
\[
 H^i_{uv}=\sum_{J\text{ assigned to }(u,v)} 2|W_J|_i,\qquad
 L^i_u=\sum_v H^i_{uv},\quad R^i_v=\sum_u H^i_{uv},\qquad i=0,1.
\]
With weights \(e^{2(\kappa'-i\lambda)(u+v)}\) the sum of \(H^i\) is at most \(2|W|_\kappa/\rho^i\), and the marginals obey the same estimate with their one-sided weights.

For \(p,q>0\) write the four inputs as \(x,x+l,x+r,x+l+r+w\) in the order \((p-1,q-1),(p,q-1),(p-1,q),(p,q)\). We have \(|l|_i\le L_p^i,\ |r|_i\le R_q^i,\ |w|_i\le H^i_{pq}\). The difference is the sum of
\[
 w\int_0^1 f_\eta'(x+l+r+s w)\,ds,\qquad
 lr\int_0^1\!\!\int_0^1 f_\eta''(x+s l+u r)\,ds\,du .
\]
Each argument has first field derivatives bounded by \(2+2|W|_\kappa/\rho\le3\), since every diagonal term enters with a coefficient in \([0,1]\). Thus the value bound is
\(C(\eta^{-2}H^0_{pq}+\eta^{-3} L^0_p R^0_q)\).
The derivative bound is
\[
 C\left[
 \eta^{-3}H^0_{pq}+\eta^{-2}H^1_{pq}
 +\eta^{-4}L^0_pR^0_q
 +\eta^{-3}(L^1_pR^0_q+L^0_pR^1_q)\right].
\]
On an axis only the first integral is needed with a single increment bounded by the corresponding marginal. At the origin use (10) and the derivative bound on \(x_{00}\). Summing gives (11), since the weights for products factor and \(|W|_\kappa\le\rho/4\).

The output cost index is \(m(I,F)+2(p+q)\). Since \(\eta=\rho e^{-\lambda m}\), the two right sides of (11) are bounded by \(C\rho^{-1} e^{3\lambda m}\) and \(C\rho^{-2} e^{4\lambda m}\). Multiplication by the input coefficient and (6) now give (7). In particular the derivative hitting the multiplier carries the factor \(\rho e^{(\kappa'-\lambda)m}\), which cancels one extra exponential and one power of \(\rho^{-1}\). The derivative hitting the input coefficient uses the value estimate. This explains the two different weights in (6).

### 2.3. A quadratic step using only a near-identity logarithm — **proved**

Define, **on the whole field cube**, the updates
\[
 D'=D+PV,\qquad
 V'=i\log\left(e^{iA}e^{-iV}e^{-i(A-(1-P)V)}e^{iPV}\right).          \tag{12}
\]
The logarithm is the power series at the identity. When (8) holds, (9) gives exactly
\[
 e^{iA} e^{-iV} e^{-iD}e^{-iA}= e^{-iV'}e^{-iD'}.                   \tag{13}
\]
No logarithm of the many-body diagonal phase is taken. On bad samples (12) is an auxiliary recursion and need not conjugate the original drive. This permits probability bounds at later steps without differentiating a choice of good regions.

Write \(v=|V|_{\kappa'}\), \(z=|A|_{\kappa'}\). For \(z+v\) sufficiently small,
\[
                         |V'|_{\kappa'}\le C_2 v(z+v).              \tag{14}
\]
We give the connected-support and convergence arguments. Expand (12) as a power series in scalar variables marking each \(A\) or \(V\) term, using the same mark each time a term occurs. For total degree \(n\) the sum of the product-cost majorants is bounded by the degree \(n\) part of
\[
 \sum_{\ell\ge1}\frac{(e^{2z+3v}-1)^\ell}{\ell}.
\]
This follows by termwise absolute values, using the product estimate from (6) with set cores. The scalar series converges when \(2z+3v<\log 2\). Thus all regroupings are justified, also for first derivatives, and the matrix series has the principal logarithm near 1. The constant and degree-one terms vanish by expansion. All pure \(A\) terms vanish by setting \(V=0\). The majorant restricted to degrees at least two and monomials containing \(v\) is bounded by \(C_2v(z+v)\) near zero, by differentiating the scalar series with respect to \(v\) and integrating back.

For any monomial whose union of cores is disconnected, set to zero all marks outside the monomial. Terms in distinct components commute, including their diagonal projections, because cores in distinct components have distance at least two. The product inside the logarithm factors into commuting products on the separate components. Their logarithms add as series near zero, since exponentiation of the sum gives the product and the logarithm there is its local inverse. Hence the mixed monomial is zero. The surviving monomials have interval cores and coefficients depending on spins in their one-site enlargements. The logarithm times \(i\) is Hermitian for real marks, since its argument is unitary. Regrouping by core and flip, or taking Hermitian parts, gives (14).

### 2.4. Iteration and probability — **proved**

Put \(K=\lceil\log_2 R\rceil,\ \kappa_k=ct-3k\lambda\), with \(t=\log(1/g)\) large. Define
\[
 u=1-a-d-c>0,\qquad \gamma=c-3a\log_2 b>0 .
\]
Then \(\kappa_K\ge\gamma t-3\lambda\). Use (12) for \(0\le k<K\), with \(D_k=D_0+W_k\), \(W_0=0\). Let \(v_k=|V_k|_{\kappa_k}\). By (7) and (14), with a fixed \(C_3\ge1\) large enough,
\[
 v_0\le3g^{1-a-c},\qquad
 |A_k|_{\kappa_{k+1}}\le C_1 v_k/\rho,\qquad
 v_{k+1}\le C_3 v_k^2/\rho.                                        \tag{15}
\]
Indeed \(|B|\le 2R+1\) and the initial cost index of each flip is one. If \(x_0=C_3 v_0/\rho\), then \(x_0\le3C_3g^u\) and \(v_k\le (\rho/C_3)x_0^{2^k}\). Thus for all sufficiently small \(g\) the series in (12) stay in their domain and
\[
             |W_k|_{\kappa_k}\le \sum_{l<k} v_l\le2v_0\le\rho/4 .
\]
This proves (15) by induction, independently of all gap events. In particular all diagonal corrections and all their restrictions are globally differentiable with first field derivatives at most \(1/4\) in supremum norm.

We next show that (8) holds at once for \(D_0,\ldots,D_K\) with the probability in (3). Choose \(\varepsilon>0\) so small that
\[
                       q=2^{1+2\varepsilon}\frac{1+b}{b^2}<1 .
\]
For \(r=|I|\) put \(l=\lfloor\varepsilon r\rfloor\). In \(\Delta_F D_k\) retain \(D_0\) and only \(W_{k,J}\) with \(J\) contained in \(I\) extended by \(l\) on both sides, clipped at the box ends. An omitted term that contributes must meet \(I^+\) and has \(|J|\ge l+1\). Thus the gap argument changes by at most
\[
 2 |W_k|_{\kappa_k} e^{-2\kappa_k(l+1)}
             \le \rho b^{-2r}\le \eta_{I,F} .                      \tag{16}
\]
Here \(\kappa_K\ge \lambda/\varepsilon\) for sufficiently small \(g\). Since \(e^{-ix}\) is 1-Lipschitz for real \(x\), a violation of (8) implies a truncated chord at most \(2\eta_{I,F}\).

For fixed \(I,F\ne\varnothing\) and a fixed spin pattern on the enlarged interval plus its nearest neighbors, vary \(h_x\) at any \(x\in F\), fixing all other fields. The derivative of the truncated gap argument has the form \(2s_x+\delta\), \(|\delta|\le 1/2\). Its sign is fixed and its absolute value is between 1 and 3. In the interval \([-H,H]\) the image has length at most \(6H\). The forbidden chords correspond to intervals of total length at most \(C_H\eta_{I,F}\) in this image, by \(|1-e^{-iy}|=2|\sin(y/2)|\). Monotonicity, the density bound and independence therefore give probability at most \(C_{M,H}\eta_{I,F}\). There is no conditioning on success of any previous step.

There are at most \(2^{r+2l+2}\) relevant spin patterns. Despite the possible dependence of all coefficients on distant **fields**, there is no dependence of the truncated argument on distant **spin signs**. The sum over flip sets and patterns at fixed \(I\) costs at most
\[
 C_{M,H}2^{r+2l+2} \rho \sum_{F\subseteq I} b^{-2r+|F|}
 \le 4 C_{M,H} \rho q^r .
\]
Summing the geometric series, taking at most \(|B|\) intervals of each length and \(K+1\) stages gives (3). The use of the empty flip in the upper sum is purely a bound on a positive numerical sum.

### 2.5. Exact finite-box diagonalization and cutting the box back in — **proved**

On this good event put \(P_B=e^{iA_{K-1}}\cdots e^{iA_0}\). Equation (13) gives
\(P_B U_B P_B^\dagger=e^{-iV_K}e^{-iD_K}\).
We first record two different estimates. With \(\alpha_*=\sum_k |A_k|_{\kappa_{k+1}}\), \(k<K\), one has
\[
 \alpha_*\le C x_0,\qquad
 \sum_{k<K}\|A_k\|
   \le C e^{-ct}\sum_{k<K} b^{3(k+1)} x_0^{2^k}
   \le C g^{1-a-d}.                                                \tag{17}
\]
The extra factor in the second estimate uses \(m\ge1\). The ratio of successive terms in the last sum is at most \(b^3 x_0\), eventually less than \(1/2\). Also
\[
 \|V_K\|\le v_K\le(\rho/C_3)x_0^{2^K}
                      \le \exp[-(u-o(1))tR].                      \tag{18}
\]
All little-oh terms in this proof tend to zero as \(g\downarrow0\), uniformly in the ambient volume.

For (4) one could keep the residual (18). Here is a strengthening that makes the box conservation exact. The diagonal unitary \(e^{-iD_K}\) has least chord gap at least \(\Delta=\rho b^{-2|B|}\), by the last check with \(I=B\). The perturbed unitary differs in norm by \(\delta\le v_K\ll\Delta\). Every perturbed eigenvalue is within \(\delta\) of an original one, by expanding its unit eigenvector in the diagonal basis. The converse follows by interchanging the two normal matrices. Hence there is a bijective pairing for \(2\delta<\Delta\). For each paired eigenvector the norm of the component off its designated basis vector is at most \(\delta/(\Delta-\delta)\), by the eigenvalue equation. Choose its phase with nonnegative overlap. The unitary \(S\) of these columns then satisfies
\[
 \|S-1\|\le \|S-1\|_{\rm Frobenius}
     \le 4\sqrt{2^{|B|}}\,\delta/\Delta
     \le \exp[-(u-o(1))tR].                                       \tag{19}
\]
The last inequality uses \(|B|\le 2R+1\) and \(R\to\infty\).

Let \(Q_j=P_B^\dagger S Z_j S^\dagger P_B\). It commutes with \(U_B\), is a Hermitian involution and satisfies the first estimate in (4) by (17)–(19). All the spins in this same box can be simultaneously dressed by this same unitary to obtain commuting involutions. This exact finite-box assertion does not alone justify exchanging the two limits.

Write \(U_\Lambda=(U_B\otimes U_{\Lambda\setminus B})E\), where \(E\) is the product of the diagonal gates across the boundary. This factorization uses the stated order of the two layers. Only boundaries at distance \(R\) from \(j\) can carry a crossing gate. Expand \(P_B^\dagger Z_j P_B\) in successive nested commutators with the \(A_k\). For a word to be nonzero, each new core must meet the one-site enlargement of the union of earlier cores and \(\{j\}\), starting at the inside of the commutator. Indeed a more distant core commutes with all factors so far. That union remains an interval. To fail to commute with \(E\), a flip at a boundary site is necessary, so a **core** must reach it. In particular
\[
                         \sum_{\rm word} m(I,F)\ge R .
\]
The absolute norm of a word of degree \(r\) is at most \(2^r\) times the product of the coefficient norms before the exponential-series factorials. Charging all terms at weight \(\kappa_K\) gives
\[
 \|[P_B^\dagger Z_j P_B,E]\|
       \le 2 e^{-\kappa_K R}\big(\exp(2\alpha_*)-1\big).           \tag{20}
\]
For clarity, summing the majorants within each rotation gives its scalar exponential, and multiplying these exponentials gives \(\exp(2\alpha_*)\). The zeroth word commutes. The correction from \(S\) adds at most \(4\|S-1\|\). This proves (4) with any fixed \(2\xi<\min(u,\gamma)\) and sufficiently small \(g\). A box cut by a physical end simply lacks a gate there. On the infinite line, exactly the same estimate follows by working in any finite volume containing the box and its immediate neighbors. This completes the proof of (5).

### 2.6. Extensivity and scope — **proved**

One may partition the infinite line into disjoint boxes of length \(2R+1\) and use the same construction independently in each, with the same estimates simultaneously for all central sites. For example, retaining the sites at distance at least \(R/2\) from the ends gives at least \(R\) mutually commuting spins per good box with leakage bounded by (19) and (20) with \(R/2\) in the boundary exponent. Distinct boxes have disjoint supports. If the disorder is iid and the drive uniform, the good-box fraction tends almost surely to its probability. One elementary proof applies the variance bound \(1/(4m)\) to the mean of \(m\) independent indicators along square subsequences, sums the deviation probabilities and fills in between consecutive squares by boundedness. This gives an extensive family of **approximately** conserved spins. Every single-site bound (5) uses a box centered at that site, avoiding the loss of a fraction of sites or of time in this simultaneous construction.

## 3. An infinite-time criterion from a local field twist — **proved, conditional where stated**

Here is a second result which uses the exponential time scale above. The extra hypothesis concerns **counts of eigenvalues of an explicit matrix in annuli**. It uses no eigenvectors, dynamics or labeling of quasienergy branches. Only nonzero distances from the unit circle enter the annuli. We first prove the reduction unconditionally.

In this section take \(h_j\) uniform on \([-\pi,\pi]\). Condition on all other parameters unless they are explicitly averaged. Let \(D=2^{|\Lambda|}=2m\) now denote a dimension, let \(Z=Z_j\), and order the basis with the tagged spin first. In terms of \(w=e^{ih_j}\) the unitary continues to
\[
 U(w)=\begin{pmatrix} c_0 A/w&-i s_0 w B\\-i s_0 A/w&c_0 w B\end{pmatrix},
 \quad c_0=\cos(g_j)>0,\qquad s_0=\sin(g_j).                       \tag{21}
\]
Here \(A,B\) are the unitary evolutions of the remaining sites with the tagged spin pinned up or down, including its bond fields on its neighbors. Neither depends on \(h_j\) or \(g_j\). For uniform independent \(z\) on the unit circle form the matrix
\[
 T(z)=\frac1{c_0}
 \begin{pmatrix}1&-i s_0\\i s_0&1\end{pmatrix}\otimes{\bf1}_m
 \ \cdot\ \operatorname{diag}(z^{-1} A,z B^\dagger).               \tag{22}
\]
The tensor product is taken before the block multiplication. Let \(\mu_\Lambda\) be the probability law of \(r=|\log|w||\) for a uniformly chosen eigenvalue \(w\) of \(T(z)\), counting algebraic multiplicity and averaging over \(z\) and all environmental disorder. We always use centered growing intervals when taking a limit of this law. No existence of a limiting law is required.

**Proved, unconditional.** The following three bounds relate the transfer spectrum to the drive:
\[
 \begin{split}
 \int r\,d\mu_\Lambda &= -\log c_0 ,                               \tag{23}\\
 \sqrt{\mathbb E{\cal M}_j}&\ge
     \lim_{s\downarrow0}\ \limsup_{\Lambda\uparrow\mathbb Z}
                                   \mu_\Lambda([0,s]),              \tag{24}\\
 \mu_\Lambda([e^{-\xi tR},\infty)) &\le
    C\left[(1+t)g^{d-a}+g^{1-a-d}+e^{-\xi tR}\right]=:E_g .          \tag{25}
 \end{split}
\]
We condition on fixed kicks for (23), or average its right side as well. Equation (25) uses (2)–(4). Notice the double limit in (24). There is no lower bound assumption on the number of eigenvalues **exactly** on the circle in a large finite system.

### 3.1. Physical meaning and a checkable hypothesis

**Hypothesis H (unproved in the following ordinary-disorder example).** For an open parameter range, for instance iid fields uniform on \([-\pi,\pi]\), iid bonds uniform on \([-J,J]\) for \(J_1<J<J_2\), \(0<J_1<J_2<\infty\), and uniform \(0<g<g_0\), suppose that there are constants \(A_0<\infty,\ p>0\), independent of \(g,J\), with
\[
 \limsup_{\Lambda\uparrow\mathbb Z}
     \mu_\Lambda\{e^{-2x}\le r\le e^{-x}\}
       \le A_0\, (g^{-a}/x)^p,\qquad x\ge g^{-a}.                  \tag{26}
\]
One can use any \(a\) allowed in (2). It suffices to check (26) on the sequence \(x=2^k\xi tR,\ k=0,1,\ldots\) for sufficiently small \(g\). The left side counts reciprocally paired levels with a small nonzero radial separation. In fact \(T^\dagger ZT=Z\), by multiplication in (22), so the spectrum is invariant under \(w\mapsto1/\bar w\). The pair separation is \(2\sinh r\). Thus (26) is a limited-attraction hypothesis for those pairs, distinct from ordinary level-spacing assumptions on the physical unitary. A stronger, finite-volume version imposes the same bound on each box. Both tests can be formulated using only characteristic polynomials. As with an all-size spacing hypothesis, testing finitely many sizes cannot verify the required asymptotic control.

**Proved assuming H.** On that open range for sufficiently small \(g\),
\[
 \mathbb E{\cal M}_j\ \ge\
 \left[1-E_g-\frac{A_0}{1-2^{-p}}
                \left(\frac{g^{-a}}{\xi t R}\right)^p\right]_+^2
 = 1-O\big(E_g+t^{-p}\big).                                        \tag{27}
\]
In particular this gives strictly positive thermodynamic-first memory and probability tending to one as \(g\downarrow0\) that a fixed site has \({\cal M}_j\ge1/2\). For each individual realization the same invariant projection as in Section 1 gives
\(\sup_n(1-C_j(n))\le2(1-{\cal M}_j)\) by applying (1) to the component orthogonal to the invariant subspace. The mean of this supremum is therefore small as well.

To prove (27), cover the region between the thresholds \(e^{-\xi tR}\) and \(e^{-2^N\xi tR}\) by \(N\) annuli. For each fixed \(N\), (25) and the sum of the first \(N\) bounds in (26) control the limsup of the complementary mass to \([0,e^{-2^N\xi tR}]\). Only after this step sum the geometric majorant to infinity and take \(N\to\infty\) in (24). The probability assertion follows from \(0\le {\cal M}_j\le1\). More generally any summed limsup bound on those annuli strictly below \(1-E_g\) suffices for positive mean memory.

**Proved, necessary condition for loss of memory.** If \(\mathbb E{\cal M}_j=0\), (24) and (25) require at least \(1-E_g\) of the transfer mass to lie at nonzero radii below \(e^{-\xi tR}\), in the sense
\[
 \lim_{s\downarrow0}\liminf_{\Lambda\uparrow\mathbb Z}
         \mu_\Lambda\{s<r<e^{-\xi tR}\}\ge1-E_g.                  \tag{28}
\]
A sequence of pairs whose distances simply go to zero as the box grows would contribute to the right side of (24), so it cannot by itself do this. Equation (28) is an obstruction to a particular spectral scenario for heating. It is not a proof against heating in the absence of (26).

### 3.2. A determinant identity — **proved**

For real \(s\ge0\), \(U(e^{ih_j-s})=U(e^{ih_j}) e^{sZ}\). Define
\[
 F_\Lambda(s)=\frac1D\,\mathbb E\sum_{\lambda\in{\rm spec}(U e^{sZ})}
                                   \log_+|\lambda| ,
 \quad \log_+ u=\max(0,\log u),
\]
where the expectation includes \(h_j\). Then
\[
      \frac{2F_\Lambda(s)}s=\int(1-r/s)_+\,d\mu_\Lambda(r),
                        \qquad s>0.                               \tag{29}
\]
To see this, \(p_z(w)=w^m\det(z-U(w))\) is the determinant of the pencil
\[
     \begin{pmatrix}zw-c_0A&i s_0 w B\\i s_0 A& z-c_0wB\end{pmatrix}.
\]
Its leading coefficient is \((-c_0z)^m\det B\) and its constant coefficient \((-c_0z)^m\det A\). Both are nonzero. Multiplying by the inverse of the matrix multiplying \(w\) gives \(w{\bf1}-T_1\), where
\[
 T_1=\operatorname{diag}({\bf1},B^\dagger)
 \left[\frac1{c_0}
 \begin{pmatrix}1&-i s_0\\i s_0&1\end{pmatrix}\otimes{\bf1}_m\right]
 \operatorname{diag}(z^{-1} A,z{\bf1}).
\]
Cyclically moving the invertible first factor to the end gives the similar matrix (22). In particular the determinant counts eigenvalues with multiplicities.

Use the circle average of \(\log|R_0e^{i\theta}-u|\), which is \(\log\max(R_0,|u|)\) for \(R_0>0\). This follows by factoring out the larger modulus and integrating the power series for the real part of the logarithm. At equality pass to the limit, as \(\log|1-q e^{i\theta}|\) for \(1/2<q<1\) is dominated in absolute value by a constant plus \(|\log|\theta||\) on \([-\pi,\pi]\). Averaging \(D^{-1}\log|p_z(e^{ih_j-s})|\) first over \(z\), then over the field, gives \(-s/2+F_\Lambda(s)\). The positive part of the integrand is bounded for fixed volume and \(s\) and the first integral is finite, justifying the opposite order too. Averaging first over the field, using the reciprocal pairs, gives instead
\[
       \tfrac12\log c_0+\tfrac12\int(r-s)_+\,d\mu_\Lambda(r).
\]
At zero \(F_\Lambda(0)=0\), which gives (23), and subtraction yields (29).

### 3.3. The thermodynamic-first inequality — **proved**

Write \(B_n=n^{-1}\sum_{k=0}^{n-1}\alpha^k(Z)\). For every \(n\ge1,s>0\),
\[
 \frac{2F_\Lambda(s)}{s}
   \le \mathbb E\,\tau_\Lambda |B_n| + ns\,e^{2ns}
   \le (\mathbb E\,\tau_\Lambda B_n^2)^{1/2}+ ns\,e^{2ns}.          \tag{30}
\]
Here is a proof uniform in dimension. Write \(Y=(Ue^{sZ})^n\), \(h=ns\). For any invertible matrix the product of its \(k\) largest eigenvalue moduli is bounded by the product of its \(k\) largest singular values. Indeed these are the spectral radius and operator norm on the \(k\)-th exterior power, by triangularization and singular value decomposition respectively. Maximizing over \(k\), including zero, gives the corresponding inequality for sums of positive logarithms. Since \(|\det Y|=1\), twice the sum of positive singular-value logarithms is the sum of their absolute values.

The product \(U^{-n}Y\) is the ordered product of \(e^{s\alpha^k(Z)}\) from \(k=n-1\) down to zero. It agrees with \(e^{h B_n}\) through first order. The two remainders give a norm error at most \(2(e^h-1-h)\le h^2 e^h\) by the exponential series. All singular values on both sides lie in \([e^{-h},e^h]\), by bounding norms and inverse norms. Corresponding ordered singular values differ by at most the norm error, by minimizing the maximal length of images of unit vectors over subspaces of fixed dimension. Thus their logarithms differ by at most \(h^2 e^{2h}\). Dividing their absolute sum by \(Dh\), averaging and using trace Cauchy–Schwarz proves (30).

For fixed \(n\) the second moment in (30) stabilizes as the box grows. For any fixed \(0<\eta<1\), (29) bounds \((1-\eta)\mu_\Lambda([0,\eta s])\) from above by the left side of (30). Take the limsup in volume, then \(s\downarrow0\), then \(n\to\infty\) using Section 1 and bounded convergence, then \(\eta\downarrow0\). This proves (24) without interchanging time and volume limits.

### 3.4. How the finite-time theorem constrains reciprocal pairs — **proved**

Use the event of (4) and abbreviate \(Q=Q_j\), \(\delta=\|[U,Q]\|\), \(\epsilon=\|Z-Q\|\). The block diagonal matrix \(V=(U+QUQ)/2\) commutes with \(Q\) and is within \(\delta/2\) of \(U\). Its polar unitary \(U_*\) still commutes with \(Q\) and is within \(\delta\) of \(U\), since the singular values of \(V\) differ from 1 by at most \(\delta/2\). Thus
\[
 \|Ue^{sZ}-U_*e^{sQ}\|\le e^s\delta+\epsilon\sinh(s)=:\ell.
\]
We used \(e^{sQ}=\cosh(s){\bf1}+Q\sinh(s)\). The second matrix is normal, with half its eigenvalues at radius \(e^s\) and half at \(e^{-s}\), since \(Q\) is a conjugate of \(Z\). Every eigenvalue along the straight line perturbation stays within \(\ell\) of this spectrum, by the normal resolvent bound or the unit eigenvector equation. For \(s=e^{-\xi t R}\), \(\delta\le s^2\), so \(\ell<s/4\) for sufficiently small \(g\). The two neighborhoods stay disjoint and on opposite sides of the unit circle, with their eigenvalue counts fixed by continuity. In particular
\[
 \frac{2}{Ds}\sum_{\lambda\in{\rm spec}(Ue^{sZ})}\log_+|\lambda|
   \ge s^{-1}\log(e^s-\ell)\ge1-C(\delta/s+\epsilon).
\]
On the bad set keep the lower bound zero. Averaging and applying (29) proves (25), since the integral of the tent in (29) is at most \(\mu_\Lambda([0,s))\).

### 3.5. Checks on the content of the hypothesis

**Proved, special case.** For commuting \(A,B\), diagonalize them together. Each two-dimensional transfer problem has, after an overall phase, determinant one and trace \(2\cos\phi/c_0\) with \(\phi\) uniform under the \(z\) integration. Thus \(r=0\) for \(|\cos\phi|\le c_0\) and otherwise \(r=\operatorname{arcosh}(|\cos\phi|/c_0)\). For \(0<v\le1\), the event \(0<r\le v\) forces \(|\cos\phi|\) into an interval of length at most \(C v^2\). The density there is \(2/(\pi\sqrt{1-u^2})\) for \(0<u<1\), which gives mass at most \(C'v\). This verifies (26) even with much smaller bounds in that case. The case includes a frozen environment. This special-case calculation does not cover the interacting, globally kicked ensemble. See [SPECTRUM §3](SPECTRUM.md) for the heavy-tail result in that case and a finite-resolution estimate at ordinary disorder.

**Proved, comparison.** If the stronger bound \(\mu_\Lambda(0<r\le v)\le C v^\nu\) holds uniformly, then (23) alone gives \(\mu_\Lambda(r>0)\le C v^\nu+(-\log c_0)/v\). Taking \(v=g^{2/(1+\nu)}\) and using (24) gives \(\mathbb E{\cal M}_j\ge1-O(g^{2\nu/(1+\nu)})\). In contrast, simply substituting \(v=e^{-\xi tR}\) in this Markov argument gives no useful estimate from (23). The normal form is what permits the much weaker logarithmic scale in (26).

**Heuristic, limitation.** Paired eigenvalues can bifurcate off the unit circle in arbitrarily close pairs. Suppressing their macroscopic concentration in extremely narrow annuli is a real extra assumption. It could fail in a thermalizing chain. No claim is made that ordinary level repulsion or limited attraction of real quasienergies implies (26).

## 4. What the arguments leave open

**Proved scope and refuted strengthenings.** The law in result.json has \(\Pr(J\le2\lambda e^{-y})\ge\exp(-[\log(1+y)]^\delta)\). It implies (P1). The distinct power-tail example (Z1) has
\(\Pr(J\le\lambda e^{-y})=(1+y)^{-\alpha}\) for \(y\ge0\). For comparison, a density bounded by \(M_J\) gives \(\Pr(|J|\le e^{-y})\le2M_J e^{-y}\), insufficient for (P1). Any common positive lower bound on the magnitudes makes that tail eventually zero. Under (J22) the fraction changed can tend to zero faster than every fixed power of the kick. Recovering the unchanged law by taking that fraction to zero at fixed kick is unsupported. Even in the localized example, requiring signs uniformly close to the original spins at **all** sites is too strong. [PEAKS §2](PEAKS.md) and [SPECTRUM (V39)](SPECTRUM.md) quantify the obstruction from single-spin resonances. Also \(O-\alpha(O)\) has zero mean by telescoping, and can be a nonzero strictly local operator for these two layers. [RESPONSE](RESPONSE.md) gives the corresponding counterexample and explains the difference for its additional pulses.

**Unresolved steps and unsuccessful approaches.** These limitations describe the arguments here. They do not rule out other proofs.

* A direct discriminant estimate on a length-\(R\) component uses degree of order \(4^R\) and controls only a much smaller spacing than \(e^{-C R}\). It gives the complete-basis argument in WEAK_LINKS under (W1). The curvature and projection variation estimates avoid this loss for spin means, but control the varied generators. They do not directly bound every matrix element of an arbitrary local observable across a vanishing spacing. The attempt to obtain a complete basis under (P1) by recursively separating child spectra leaves the case of one child with unresolved velocities. Counting all such children at each step loses the required probability estimate. MASS overcomes this issue for the intermediate law (A31) with its joint estimate (A38). The proof uses both the inequalities in (A37) and the availability of cuts in (A39). Their range does not extend to the power law in (Z1). Under that power law LABELS retains the joint labels of a high-probability initial component, with the exclusions (J20).
* At ordinary disorder, the one-direction resonance argument discards configurations with two independent small gaps in the same region. Its small error in the leading average is insufficient for an infinite sequence of spatial scales. In the diagram expansion, the last error of (T10) grows with the comparison radius at fixed kick. The two-point estimate (I25) is conditional on earlier tests. It does not by itself bound the probability of a failed treatment on arbitrarily large intervals. [CLUSTERS](CLUSTERS.md) verifies the needed estimates only through logarithmic lengths at the treatment thresholds. The exact unmodified chain needs an additional all-size argument to justify that route.
* For the last step of the unconditioned spectral induction in the modified drive, two eigenstates can have nearly identical single-site expectations. Measuring only those expectations would leave an uncontrolled matrix element on a region containing more than one spin. BOOTSTRAP, INDEPENDENT, SMOOTH and TRAIN supply independent directions through extra pulses. Dropping the pulses removes those directions and invalidates that step. No passage from a sequence of different period operators to an infinite-time conclusion for the limit is assumed.
* The first radial moment in (23) alone gives poor control close to zero. Equations (25), (28) and (V37) locate a concentration on very small scales. Those bounds alone permit weight at small nonzero radii when the kick is fixed. The uniform all-scale control in (V34) uses the weak bonds. The ordinary interacting annulus hypothesis (26) remains unproved without additional conditions.

**Numerical checks and reproduction.** From the parent of this directory run

    python3 -B submission/reproduce.py
    python3 check.py submission

The first command runs every offline verification script serially and compares its output to the matching saved .out file. All pseudorandom numerical inputs are generated from fixed seeds in the scripts. The arithmetic uses Python, NumPy and SciPy. The recorded environment and sources are in [the report](report.md) and [source comparisons](sources/COMPARISON.md). The second command checks file format only. None of the analytical bounds depends on these floating-point tests or a fit of small-volume data.
