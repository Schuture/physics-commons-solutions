# Complete diagonalization with a single logarithm in the bond tail for a pulse variant

**Proved.** I give a second pulse variant, with full diagonalization and the conclusion of CONTROLS for every strictly local probe. The physical drive has bounded local strength and range two. The proof compares the means of *all* operators of a child interval at each join, using a quantitative supply of angle variations and the curvature estimate. It avoids any lower bound on the minimum level spacing at a join. It uses a more restricted range of the power in (P1), still with a single logarithm. The two-layer proof with a complete family in WEAK_LINKS uses two logarithms. This variant has a prescribed sequence of short pulses and their inverses, additional to the two original layers.

## 1. Ensemble and theorem — **proved**

Use the original diagonal and transverse factors of NOTES §1 with \(0<g_x=g<1\), independent uniform \(h_x\) on \([-\pi,\pi]\), and
\[
 J_e=\lambda A_e,\quad 0<\lambda<1,\quad A_e=e^{-Y_e},
 \qquad \Pr\{Y_e>y\}=y^{-\alpha}\quad(y\ge1),
 \qquad 0<\alpha<1/2,                                              \tag{V1}
\]
iid on edges and independent of the fields. Multiplying the \(A_e\)'s by the constant \(e\) as in (Z1) of PARAMETERS also works, with the corresponding change of fixed constants. Use an additional pulse as in §2 after the kick. It has strength parameter \(0<\zeta<1/100\) and independent angle factors uniform on \([-1,1]\), sampled once for the entire evolution. In particular frequency is fixed. All these scalar ranges are open.

Take any exponents
\[
  2<p<\rho<1/\alpha,\qquad
       \kappa=(1+2\alpha)\rho-2-p>0 .                             \tag{V2}
\]
These exist since \((1+2\alpha)/\alpha-2=1/\alpha>2\), by taking \(\rho\) sufficiently close to \(1/\alpha\) after choosing \(p\).

**Theorem V.** Almost surely, on the infinite line there is a trace-preserving automorphism \(\mathcal W\) for which
1. The operators \(\mathcal W(Z_j)\) are a complete family of independent commuting conserved Hermitian involutions. For every quasi-local observable \(O\) the stroboscopic Cesàro average converges in operator norm to
   \[
                   E(O)=\mathcal W\mathcal D\mathcal W^{-1}(O),     \tag{V3}
   \]
   where \(\mathcal D\) deletes off-diagonal matrix elements in the original spin basis. Thus the invariant algebra is exactly the image of the diagonal algebra. Each nonempty finite product of distinct conserved spins has zero trace.
2. For each fixed finite interval \(I\), the images of \(O\) supported in \(I\) under both conjugations \(\mathcal W^{\pm1}\) admit approximants within distance \(r\) of \(I\), with errors at most
   \[
                         C |I|\,\|O\| e^{-c r^p}                   \tag{V4}
   \]
   for all sufficiently large \(r\). For prescribed \(I,r\) the estimates fail with probability at most \(C|I|(1+r)^{-\kappa}\). For every fixed \(I\) the means \(E(O)\) also have tails \(C_I\|O\|e^{-c r^p}\) after a possibly random onset.
3. Simultaneously every nonzero strictly local \(O\) has positive thermodynamic-first memory (N2), and no strictly local nonscalar operator commutes with all invariant observables.
4. At small \(g\) with \(g/2<\zeta<2g\), \(\mathcal W\) can be chosen so that
   \[
       \|\mathcal W(Z_j)-Z_j\|\le Cg^{5/8}                         \tag{V5}
   \]
   except on a set of sites of upper density at most
   \(C[(1+\log(1/g))g^{1/4-a}+g^{a\kappa}]\) almost surely, \(a=1/512\). The same bound holds for the probability of exception at a prescribed site. Density refers to centered intervals. Consequently at the other sites \(1-C_j(n)\le C' g^{5/4}\) for all integer times by NOTES (1).

The theorem concerns this specific family of temporal profiles. In particular an error independently added to every inverse pulse need not preserve the hypothesis. The implementation and the reason for making these choices are given next.

## 2. Finite-range implementation and a basis of variations — **proved**

Work at all lengths \(m=1,2,\ldots\) in increasing order. At length \(m\), use \(m\) rounds, covering each interval \(I\) of length \(m\) once. In a round the intervals with left endpoints in one residue class modulo \(m\) run identical lists with independent amplitudes in parallel. Take the residues in increasing order from zero, or use a uniform cyclic offset chosen independently for each \(m\) to make the ensemble translation invariant. These choices can be conditioned on.

For each nonidentity Pauli string \(P\) on \(I\), choose the path of quarter turns of CONTROLS §2 from the first-site \(Z\) to \(P\), in Heisenberg conjugation. It has \(L\le2m\) one-site or neighboring-pair steps, and each nontrivial turn uses an axis anticommuting with the Pauli at that step. Use the reverse of the reduction there as needed. Put
\[
  \epsilon_m=\zeta e^{-16m},\qquad
    \delta_I=\epsilon_m^{16m}\min_{e\ {\rm internal\ to}\ I} A_e   \tag{V6}
\]
with minimum 1 for \(m=1\). For each \(\sigma\in\{\pm1\}^L\) replace the angles \(\pi/4\) in this path by \(\sigma_i\epsilon_m\), keeping the signed axes. Denote the resulting product in physical time order by \(C_\sigma\). One loop applies \(C_\sigma\), then the rotation \(\exp(-i\vartheta Z_{\rm first})\), then its frame is undone by \(C_\sigma^*\). The resulting **complete** loop unitary is
\[
       \exp(-i\vartheta A_\sigma),\qquad
           A_\sigma=C_\sigma^* Z_{\rm first} C_\sigma,\qquad
           \vartheta=\delta_I\xi,\quad \xi\sim{\rm Unif}[-1,1].
                                                                    \tag{V7}
\]
Use separate independent \(\xi\)'s at every occurrence, including different Pauli strings and intervals, independent of the other disorder. Use any fixed ordering of the list in a block. The length \(m\) list per block has at most \(4^m2^{2m}=16^m\) loops, each of at most \(4m+1\) elementary rotations.

One can allocate \(e^{-8m}\) units of pulse time to each elementary operation. The total time used is bounded by \(\sum_{m\ge1}m(4m+1)(16 e^{-8})^m<1\). Indeed \(16 e^{-8}<1/100\) and the sum is at most \(5\sum m^2/100^m<1\). Idle time completes the pulse interval. In each elementary slot use profile \(2\sin^2(\pi u)\) in normalized time \(u\in[0,1]\), times the required angle divided by the slot duration. Each site participates in at most one generator at a time and the per-site norm is bounded by \(2\zeta e^{-8m}\). Thus the generator is continuous even at accumulation and satisfies (U2) with \(r=2,\ c_0=\cos 1>1/2\) since \(2(1+2)^4\,2\zeta e^{-8}\le1/64\). One can rescale stages to fit unit physical period as before. Large blocks specify a control list. Every term of the Hamiltonian throughout the pulse acts on at most two adjacent sites.

The signed sum satisfies, up to a sign fixed by the choices of axes,
\[
       2^{-L}\sum_\sigma\Big(\prod_i\sigma_i\Big) A_\sigma
                                           =(\sin(2\epsilon_m))^L P .
                                                                    \tag{V8}
\]
For a Pauli \(S\) anticommuting with \(Q\), the odd part of \(e^{i\sigma\epsilon Q}S e^{-i\sigma\epsilon Q}\) in \(\sigma\) is \(\sigma i\sin(2\epsilon)QS\). At \(\epsilon=\pi/4\) it is the entire conjugation. Successively summing the signs applies the odd parts in the order of that path. This proves (V8), also valid for the empty path. In particular a coefficient sum at most \(\epsilon_m^{-2m}\) recovers \(P\) from the \(A_\sigma\)'s since \(\sin(2\epsilon_m)\ge\epsilon_m\).

### 2.1. Finite components and restorations

On any finite component \(B\) use the two original free layers and all **complete** lists on \(I\subseteq B\), omitting every loop whose assigned \(I\) is not contained, even if some of its elementary gates are inside \(B\). This is a choice of finite-volume approximants. All terms remain bounded as above. For any fixed time their action on observables converges as boundaries recede to the same infinite-chain dynamics as the restriction by individual Hamiltonian terms. For example use the nested commutator estimate (U9) uniform under deletions. At fixed degree only finitely many spatial supports within the corresponding radius can occur. At each fixed tuple of times every term on them eventually agrees, and the bounded multiple integrals therefore converge by dominated convergence. Apply the summable degree bound and isometry for compositions. This argument applies as well when cuts are placed in the chain by the thresholds below, because every fixed finite set eventually contains no cuts.

At a cut delete all loops on intervals crossing it together with the bare bond. This gives exactly the above factorization over components. Restore a cut on an edge of height \(y=Y_e\) between two children to make a single parent \(B\). On \(B\) write \(U^0\) for the old product and \(U\) for the restored period. Then
\[
                         \|U-U^0\|\le C e^{-y} .                   \tag{V9}
\]
This is an estimate at complete periods. By (V7) the norm distance of each restored loop from one is at most \(\epsilon_m^{16m}e^{-y}\). Sum over at most \(m16^m\) loops of any length crossing the edge and include the bond at cost \(\lambda e^{-y}\). The same estimate holds for the changes in products of any corresponding suffix of **complete** loops. Only these product estimates are needed. In particular the frame rotations themselves need no factor of \(A_e\). Conditional on all data except the fields, every free period here has simple spectrum almost surely by (U5) and (W10)–(W11). It suffices to intersect these events over countably many finite intervals.

### 2.2. Left generators in a child

Fix an old child \(I\) of length \(m\). Consider the slots of its length-\(m\) list. Vary the angle \(\vartheta_l\) in one of these loops. We have
\[
 U^0(\vartheta_l)=e^{-i\vartheta_l B^0_l} U^0(0),\qquad
 U(\vartheta_l)=e^{-i\vartheta_l B_l} U(0),\qquad
           \|B_l-B^0_l\|\le 2C e^{-y}.                            \tag{V10}
\]
Here the generators are the conjugates of that slot's \(A_\sigma\) by the product of later loops, independent of \(\vartheta_l\), and are Hermitian involutions. The last inequality uses the suffix version of (V9). The generator \(B^0_l\) acts on \(I\) only. The only later loops in the old child are the remaining loops in this same list, by increasing length. Consequently
\[
                       \|B^0_l-A_\sigma\|\le 2\,16^m\delta_I .
\]
Replace \(A_\sigma\) by \(B^0_l\) on the left of (V8), dividing by the coefficient on the right. This gives a linear map from the Pauli basis to approximations of the same matrices, using the identity unchanged. A Pauli expansion of a contraction has coefficient sum at most \(4^m\) by the normalized trace formula. Thus the norm of this map minus the identity, for matrix operator norm, is at most \(2\cdot64^m\epsilon_m^{14m}<1/2\). Its inverse has norm at most 2 by the geometric series. Every operator \(O\) on \(I\) consequently has an **exact** representation by the identity and the \(B_l^0\)'s, with coefficient sum at most
\[
                 2\cdot4^m\epsilon_m^{-2m}\|O\|
                            \le e^{C_\zeta m^2}\|O\|.              \tag{V11}
\]
The constant \(C_\zeta\) can be taken to be \(C(1+\log(1/\zeta))\).

## 3. Nested intervals with separated restorations — **proved**

At dyadic \(R\) cut every edge for which \(Y_e\ge R^\rho\). The probability that the component at a given site has length greater than \(R\) is at most \(C\exp(-c R^{1-\alpha\rho})\) by independence and (V1). In the transition from \(R/2\) to \(R\), restore the needed edges in each parent **one by one in increasing \(Y_e\)**, with ties a null event. The quantitative condition we use is that each restored height \(y\) exceeds every already present height in its two children by at least
\[
                                  a_R=R^p .
\]
On the length test this fails with probability at most \(C R^{-\kappa}\) for the parent of a prescribed site. In fact a violating pair must occur in the radius-\(R\) neighborhood and have both heights at least \((R/2)^\rho/2\) since \(p<\rho\). For a specified pair the first height test costs at most \(C R^{-\alpha\rho}\), and the density of the second above that threshold is at most \(C R^{-(1+\alpha)\rho}\). Use an interval of width \(2R^p\) and sum over at most \(C R^2\) pairs to get the claim. The statement is for sufficiently large \(R\). These estimates are summable on dyadic scales.

On the tests at a parent each child \(I\) about to participate in a join of height \(y\) satisfies
\[
                  \log(1/\delta_I)
                           \le y-a_R+C_\zeta R^2,                 \tag{V12}
\]
by (V6). For a singleton this holds too since \((R/2)^\rho>R^p\) eventually. The saving \(a_R\) over the height is what allows the use of random angles even though most of the pulse rotations are extremely small.

## 4. Comparison of whole child algebras — **proved**

Use \(S_N^U(O)=N^{-1}\sum_{j<N}U^{-j}O U^j\), including the finite-dimensional limit for \(N=\infty\). Conditional on the marks and the round schedules, fix a tested parent and a join as in §3. For either child \(I\) we obtain
\[
        \sup_{1\le N\le\infty}
          \|(S_N^U-S_N^{U^0})(O)\|\le e^{-a_R/8}\|O\|
                     \qquad\text{for all }O\text{ on } I,          \tag{V13}
\]
for all sufficiently large \(R\), except with conditional probability at most \(C16^R e^{-a_R/4}\). We can use the joint assertion over all at most \(R\) joins and children, at additional cost at most \(2R\). No prior test on any of their actual spectra or angle variables is conditioned on here.

Fix one slot of §2.2 and condition on everything but its \(\vartheta_l\). Apply (P5) to the adjoint periods, which have precisely the prescribed form with generators \(-B_l,-B_l^0\). For a given operator the norms of the differences of its positive and negative time means from its own infinite mean are identical at each \(N\). Indeed conjugation by the \((N-1)\)-st power reverses the averaging interval and preserves the limiting mean. The late-time bound in either system for this slot's corresponding observable, denoted \(B_*\), therefore reads
\[
 \mathbb E_{\vartheta_l}\sup_{N\ge N_0}
              \|S_N(B_*)-S_\infty(B_*)\|^2
       \le C\,4^R/(\delta_I N_0),\quad
                   N_0=\lceil\exp(y-a_R/3)\rceil .
\]
Here the dependence on the density \(1/(2\delta_I)\) is linear by (P8), with the support contained in \([-1,1]\). By (V12) the right side is at most \(C\exp(-2a_R/3+C'_\zeta R^2)\). Thus each difference is uniformly at most \(e^{-a_R/6}/8\) except with probability \(O(e^{-a_R/4})\) by Markov and \(p>2\).

For \(N\le N_0\) compare the two periods on the **same** operator \(B^0_l\), at cost \(C N_0 e^{-y}\le 2C e^{-a_R/3}\) by (V9). For \(N>N_0\) compare at \(N_0\) and use the late-time bounds relative to each system's infinite mean, replacing \(B^0_l\) by \(B_l\) twice in the new system for an additional cost \(4C e^{-y}\) by (V10). Thus on success the supremum of the difference for \(B^0_l\) is at most \(e^{-a_R/6}\). Take the union over the slots and apply (V11), which is a pointwise statement at the sample itself. This proves (V13) since \(C_\zeta R^2\le a_R/24\) eventually.

### 4.1. From the means to a near-identity matching

Choose any eigenbasis in each child. Each child rank-one eigenprojection \(P\), extended by the identity on the other child, is fixed by \(U^0\) and has distance at most \(e^{-a_R/8}\) from its new diagonal part, by (V13) at infinity and simplicity of the new spectrum. Take a product \(Q=P_1P_2\) of such projections from the two children, now rank one in the parent. The product of their two new diagonal parts is a diagonal contraction within \(2e^{-a_R/8}\) of \(Q\). By contractivity of projection onto the new diagonal, \(Q\) differs from its own new diagonal part by at most \(4e^{-a_R/8}\). Hence some new eigenvector has squared overlap at least \(1-4e^{-a_R/8}\) with the old product column. Distinct columns must use distinct new eigenvectors since this exceeds \(1/2\). Selecting the phase by positive overlap costs Euclidean distance at most \(\sqrt{8e^{-a_R/8}}\) per column. The Hilbert–Schmidt norm bounds the operator norm distance between the new basis and the old product by
\[
                         2^{R/2}\sqrt{8 e^{-a_R/8}}
                                  \le e^{-a_R/20}.
\]
The matching uses no inverse many-body spacing. Telescope the changes for at most \(R\) restorations in that parent, with identity extensions on the uninvolved tensor factors. At the scale-\(R\) component \(B\) the total distance of its basis from the grouped product of the scale-\(R/2\) bases is thus at most
\[
                                    e^{-a_R/24}.                    \tag{V14}
\]

## 5. Infinite system, all observables and small kicks — **proved**

At a chosen starting dyadic scale diagonalize each component. On a successful parent at each later sufficiently large scale match as in §4.1. On a bad parent take an arbitrary eigenbasis. Almost surely every fixed site belongs only to successful parents at all sufficiently large scales, by the summable bounds in §§3–4. As in WEAK_LINKS §3.2, let \(\mathcal W_R\) conjugate by the product of the component basis matrices. These are the changes of basis with the eigenvectors as columns. In the difference of the two conjugations at adjacent scales on \(O\) supported on \(I\), only parents meeting \(I\) are needed, also for the inverse. This gives an upper bound \(2|I|\|O\|e^{-a_R/24}\) whenever all those parents are good at \(R\). Summing the estimates and taking the norm limit in both directions gives the automorphism and its inverse precisely as in (W15). Keeping the last dyadic \(R\le r\) gives (V4), since the last components extend at most \(R\) off \(I\) on the length test. The sum of tail failure probabilities is \(O(|I| r^{-\kappa})\).

For a fixed local \(O\), eventually its whole support is in one child at every later transition. During restorations involving this child or its successors, (V13) applies to the original \(O\) itself regardless of other tensor factors. Other restorations have no effect on its means. Thus the uniform-in-\(N\) difference of the physical means at consecutive scales is bounded by \(R e^{-a_R/8}\|O\|\). The same reasoning as (P12) gives norm convergence of the physical Cesàro means after the thermodynamic limit and, eventually for every \(O\) supported on \(I\),
\[
                \|E(O)-E_R(O)\|\le C\|O\|e^{-a_{2R}/10},           \tag{V15}
\]
where \(E_R\) is the mean in the scale-\(R\) component. This gives the additional tail assertion. Since the component spectrum is simple, for this \(O\),
\[
                       E_R(O)=\mathcal W_R\mathcal D\mathcal W_R^{-1}(O).
\]
Pass to the limit and extend to the whole algebra by contractivity and density. The invariant elements are exactly the range of \(E\) by telescoping and invariance of fixed elements under every average. This proves (V3), including the algebraic and trace statements. This proof does not need a uniform separation estimate on all the eigenphases to get convergence of the averages.

### 5.1. No strictly local probe is lost

We give the details that change in CONTROLS §4. Given a fixed interval of \(l\) sites choose **any** interval \(J\) containing it of length \(m\ge3l\), and use the word \(R(\vartheta)\) consisting of all loops assigned to this \(J\). At all its angles zero the unitary is the identity and its derivatives, after multiplication by \(i\), are exactly the \(A_\sigma\)'s, spanning the traceless matrices by (V8). One can choose a basis subset of these derivatives, so the injectivity argument proving (N4) applies. The entries of the word are Laurent polynomials of absolute degree at most one per effective angle, by (V7) and \(A_\sigma^2=1\).

For (N8), some earlier loops in the ordering may cross the boundary of \(J\). **Evaluate their central angles at zero** in the determinant polynomial before extracting the exterior field coefficient. Every such loop then equals the identity. Only finitely many angles are involved, since their assigned intervals have length at most \(m\) and meet \(J\). The preceding gates now act separately on \(J\) and on the exterior, except for the original diagonal layer which is handled exactly as in (N8). Gates at the same time on disjoint intervals can be placed first. The remaining later loops can act across the boundary. The compression estimate (N9) follows from (U5) for the physical pulse with some of its lists deleted and some central angles zero, which still satisfies (U2).

Consequently the witness determinant from (N7) has a coefficient of size \(\ge e^{-C_J n}\) on a component of length \(n\), using the above evaluations, a Fourier coefficient in exterior fields and then one in the selected word. Each evaluated angle is uniform on its own interval containing zero after conditioning on the marks. Use the evaluation estimate of (W11) when restoring those finitely many variables in the negative moment argument. The other angles of the selected word have fixed positive conditional widths depending on \(J\) and its marks, as required for (N10). In particular the constants from these angles do not grow with \(n\). The determinant inequality using (M5) and the simultaneous lower bound of CONTROLS §4.3 now apply, with \(e^{-a_R/10}\) as the lower bound for the normalized local probes since \(p>1\). Equation (V15) transfers it to the physical means. This proves strict positivity in (N2), and the argument with \([A,B]\) of CONTROLS §5 excludes strictly local nonscalar operators in the commutant.

### 5.2. Polarization

For \(g/2<\zeta<2g\), start the hierarchy at the largest dyadic \(R_0\le\lfloor g^{-a}\rfloor,\ a=1/512\). On components of length \(\le R_0\), choose the near-identity eigenbasis from PULSES §4 when its tests succeed. That proof uses only the finite-component inputs of (U1) and independence of the longitudinal fields, with \(r=2\). Their per-site perturbation bound is at most \(g\) since \(2\zeta e^{-8}\le4g e^{-8}<g\). The modifications in selecting whole loops at the component boundary preserve this bound and can be conditioned on. The estimates on the total basis rotation in PULSES §4 therefore give operator distance \(O(g^{5/8})\) from one, except with conditional probability \(C(1+\log(1/g)) g^{1/4-a}\). At larger scales all thresholds in §§3–4 apply for small enough \(g\), since constants multiplying \(R^2\) there are \(O(1+\log(1/g))\) and \(R_0^{p-2}/(1+\log(1/g))\to\infty\). Equation (V14) and summation give (V5) at every site passing all tests. The probability estimate follows from the union bound over scales. For (V4) with this choice of starting scale constants for small \(r\) can depend on \(g\).

For the density estimate, the length and close-height failures at \(j\) are majorized by events depending only on heights within distance \(R+1\), by §3. On success of these tests the remaining failures at a scale depend on fields and angles in that component. Condition on the heights and all round offsets for these latter events. The uniform probability estimates still hold and tests at sites more than \(2R+2\) apart concern disjoint variables. Sum the indicators over scales on a centered interval of \(N\) sites. Up to \(R\le\sqrt N\) the standard deviation is at most \(C N^{3/4}\) by the triangle inequality over dyadic scales as in PULSES §6. For \(R>\sqrt N\) the expected sum divided by \(N\) is \(O(N^{-\kappa/2})\) for fixed \(g\) and large \(N\). Both bounds suffice on dyadic radii, using Chebyshev for the first part and Markov for the second, then interpolating by monotonicity. This proves the upper density claim with a fixed factor allowed in the constant. The construction uses decisions for entire parents based on the stated tests. In particular their occurrence does not require knowledge of eigenbasis choices in other parents.

## 6. Checks and limitations

**Numerical.** verify_loops.py checks (V8), the cost and perturbation of the spanning map (V11), the left-generator identity, the positive versus negative mean comparison, product-projection matching, phase alignment, the duration budget, the Pareto separation estimate and the late-time and spanning exponents. The finite matrix tests deliberately use much larger frame angles to resolve the signed differences. For exponents near \(1/2\) in (V1) the asymptotic scale required by \(p>2\) can exceed ordinary floating-point range. The tests use ratios on logarithmic scales. See also verify_tangents.py, verify_rank.py, verify_pulses.py and verify_curvature.py for the referenced inequalities.

**Scope.** Unlike a model of strictly frozen projectors, this variant excludes every strictly local nonscalar integral. It uses weak effective crossing gates at complete periods, and the independent central angle variations supply good control of all operators on a child. It does not prove completeness for the bare two-layer model with the same single-log tail. It also does not remove the weak-coupling tail by replacing it with bounded-density disorder.
