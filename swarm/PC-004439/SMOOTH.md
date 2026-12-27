# Smooth global layers with independent spatial disorder

**Proved for the variant specified here.** One can add a smooth pulse smaller in every fixed \(C^k\) norm than every power of the original uniform kick and get an unconditional all-time result, including for the original **bond strengths** on the weak ray or for strong bonds bounded away from zero. All added layers can be synchronous across space. The added drive uses \(X,Z,ZZ\) alone, in a prescribed countable sequence per period. It uses no reversals or equality constraints on the rotation angles. Its random waveforms can have product law across sites and bonds. We also allow a separate arbitrary weak finite-range perturbation. These are exact assertions for nonzero extra pulses. The unmodified two-layer drive is a singular limit of this proof.

This is an extension of [INDEPENDENT](INDEPENDENT.md) and [BOOTSTRAP](BOOTSTRAP.md). It uses the geometric and counting lemmas of De Roeck, Hannani and Huveneers in [INTERVALS](INTERVALS.md) with the same modifications for a periodic generator. I give the changes in full below. Besides the simple spatial law, the points requiring new checks are the strong diagonal interaction under restriction, the number of unwanted rotations in global layers, and the stability of the proof when even the smallest gates crossing the selected blocks are nonzero.

## 1. Result — **proved**

Let \(0<\gamma<1\), \(T=\log(1/\gamma)\). Take independent \(h_x\) uniform modulo \(2\pi\), realized on \([-\pi,\pi]\), any independent \(J_e\) with \(|J_e|\le J_{\max}\) for fixed \(J_{\max}\), and
\[
                 \gamma^3/2000 < g <\gamma^3/1000 .
\]
The fields, bonds and new disorder are mutually independent. Deterministic bonds including \(J_e=g\) are allowed, as are iid bonds uniform in an open interval contained in \((0,J_{\max})\). The period on a free interval is
\[
 U=P\,D_{\rm add}\,
          e^{-ig\sum_x X_x}
          e^{-i(\sum_x h_x Z_x+\sum_e J_e Z_eZ_{e+1})}.            \tag{G1}
\]
Keep each physical term only when its support interval is contained in the volume. The two right factors take time \(1/4\) each. \(D_{\rm add}\) can be the identity. More generally it is generated in the next quarter period by arbitrary deterministic bounded piecewise continuous Hermitian terms \(B_I(s)\) on intervals \(I\) of length at most a fixed \(r_*\), one profile per interval, independent of \(h\), with
\[
                      \sup_{I,s}\|B_I(s)\|<\gamma^{r_*+30}.
\]
The strict bound gives an open ball for this part of the drive. The remaining quarter period contains the pulse \(P\) of §2. In particular the only non-diagonal axes need be transverse on-site axes. The undriven diagonal layer has exact single-spin integrals. Our period is one in physical time, even as the perturbation parameters vary.

**Theorem G.** For all sufficiently small \(\gamma\) the following statements hold.

1. Almost surely in the infinite chain there is an automorphism \(\mathcal W\) as in Theorem B, exponentially local in both directions with site-dependent onset. The \(Q_x=\mathcal W(Z_x)\) are independent commuting conserved involutions, in the sense of (B2)–(B3). In particular every nonempty finite product of distinct ones has zero trace. They give the entire invariant algebra. The estimate (B3) on their closeness and the spin correlations holds, including the site probability bound on the correlations uniformly in volume.
2. In the thermodynamic limit the stroboscopic averages of every quasi-local observable \(O\) converge in operator norm to \(E(O)=\mathcal W\mathcal D\mathcal W^{-1}(O)\). Simultaneously for every **nonzero strictly local** \(O\),
\[
             \lim_{N\to\infty}\frac1N\sum_{t=0}^{N-1}
                       \tau(O^*\alpha^t(O))=\|E(O)\|_{2,\tau}^2>0 .
                                                                    \tag{G2}
\]
   No strictly local nonscalar observable commutes with this invariant algebra.
3. The leading spin loss, including its averaging-time dependence, is unchanged from the one-resonance formula. Use \(L_N\) for (G1) and \(F_N,A_j\) as defined in [RESONANCE §A](RESONANCE.md) from the two original layers. With the Cesàro limits included at infinity,
\[
 \mathbb E \sup_{1\le N\le\infty}|L_N-F_N|\le Cg^{1+1/50},
 \qquad \mathbb E\mathcal M_j=1-\sin g+O(g^{1+1/50}).              \tag{G3}
\]
   The estimates are uniform in the tagged site and finite volume and apply to the thermodynamic-first limit. Equations (E1) and (E2) of [PEAKS](PEAKS.md) hold here with no upper limit on the observation time \(Q\) in (E2), in particular
\[
               \mathbb E\sup_{t\ge0}(1-C_j(t))
                            =2\sin g+O(g^{1+1/600}).
\]
4. The finite interval spacing and derivative estimate (B5) holds at all lengths, with \(m_B\) of (B4) using \(h_x\) and the normalized scalar angles of §2, with constants uniform for the allowed choices. This is proved as part of the argument.

The constants and smallness threshold may depend on \(r_*,J_{\max}\). The word unconditional refers to the absence of any level-statistics hypothesis. We still specify a disorder law and the sequence of layers. A pulse with a fixed finite number of layers, an arbitrary change to the waveform inside \(P\), and passing to \(P=1\) at fixed \(g\) are outside the claim. The schedule is deliberately inefficient.

## 2. Pulse and parameter ranges — **proved**

For integer
\[
 M\ge\max(M_0,\lceil\sqrt T\rceil),\qquad
              Q=\lceil M^{.41}\rceil,\qquad L=\lceil M^{.88}\rceil
\]
in increasing order, use \(M^{40}\) repetitions, called panels. Here \(M_0\) is a sufficiently large fixed integer. Each panel has three consecutive parts \(F^-,G,F^+\). All panels use new independent variables. A layer means a simultaneous rotation at **every** site of type \(X\) or \(Z\), or at **every** bond of type \(ZZ\). A \(Z+ZZ\) layer does both commuting sets of diagonal rotations. Within one layer every individual rotation commutes with all the others. Rotation angles are \(w u\) with positive \(w\in[w_0/2,2w_0]\) for the nominal width \(w_0\) below. Use independent \(u\)'s uniform on \([1,2]\), or any of the interval laws of (J1), independent of all marks. The ratios \(w/w_0\) are deterministic and may vary arbitrarily in this range. No variable \(u\) is ever used twice.

The following marks determine the widths. Each indicated rare class has probability \(M^{-2}\), or any prescribed value between \(M^{-2}/2\) and \(2M^{-2}\). Marks are independent across physical supports and across the three drawings below. In particular the two rare choices for a bond in \(G\) are two outcomes of a *single* categorical drawing. Write
\[
       \delta_M=\gamma^{10^9M},\qquad \rho_M=\gamma^{10^6M},
       \qquad w_F=\gamma^{100Q^{1.04}},\qquad w_G=\gamma^{100M^{.04}} .
\]

* Draw one mark per bond for the two \(F\) parts. Each part consists of \(10^4\,16^Q\) trials. A trial begins with a \(Z\) layer followed by \(100Q\) pairs of layers \(X,\ Z+ZZ\). All nominal widths are \(w_F\), except that on a marked bond the \(ZZ\) rotations in these two parts have nominal width \(\delta_M\). Use duration \(\gamma^{20Q}\) per layer, the same for all sites.
* Draw a class per bond for \(G\). It consists of two lists separated by a single \(Z\) layer. Each list has \(100(L+1)^6\) trials. A trial begins with a \(Z\) layer of nominal width \(\rho_M\) and continues with \(10L\) pairs of layers \(X,\ ZZ\). The \(X\) and \(ZZ\) rotations have nominal width \(w_G\) except that a bond in one of the two rare classes has width \(\gamma^M\) or \(\delta_M\), respectively.
* For the separating \(Z\) layer draw one mark per site. The nominal width is \(\gamma^M\) on a marked site and \(\delta_M\) elsewhere. Use duration \(\gamma^{20 M^{.02}}\) per layer throughout \(G\).

Thus, for choices of parameters constant across space, the whole time profiles at individual sites are iid, as are those at the bonds. Both collections are independent. The widths are correlated in time within a panel at a given support. Even with all positive angles there is no exact separation supplied by the marks.

Use each layer's integrated Hamiltonian times a unit-integral smooth bump on its time slot. For example on normalized time \(0<s<1\) use a constant times \(\exp[-1/(s(1-s))]\), extended by zero, and divide by the slot duration under rescaling. The normalized bump has maximum less than 10 by integrating on \([1/3,2/3]\). The initial diagonal and kick layers can use the same convention. Use zeros in any remaining time. The sum of the durations fits in the indicated quarter period for small \(\gamma\). Indeed the layer counts at \(M\), with repetitions included, are at most \(e^{C Q}\) for the \(F\)'s and a fixed polynomial in \(M\) for the \(G\)'s. The corresponding duration bounds give convergent sums tending to zero. For instance with \(T\) large each summand including its count is bounded by \(e^{-10 T M^{.02}}\), which is summable by comparison with \(M^{-2}\) after increasing \(T\). The sum of absolute rotation angles on a site or edge from index \(M\) on is at most \(C\gamma^{40M^{.04}}\) by the same argument, reserving part of each exponent for summation. In a finite box of length \(n\) this gives, for any suffix \(S\) after a whole panel or its final \(F^+\),
\[
                         \|S-1\|\le C n \gamma^{40 M^{.04}}.       \tag{G4}
\]

The sup norms of derivatives of fixed order \(k\) of the profiles in \(P\) are bounded on these slots by
\[
 C_k\left(
  \gamma^{100 Q^{1.04}-20(k+1)Q}
       +\gamma^{100 M^{.04}-20(k+1)M^{.02}}\right).
\]
This uses \(M_0\) sufficiently large that the rare widths and the two kinds of \(Z\) width in \(G\) do not exceed the respective ordinary width. For each \(k\) these bounds tend to zero as \(M\to\infty\). The function and all its derivatives extend by zero at accumulation, by integrating the next derivative up to the endpoint, or by the mean value theorem. Since \(M\ge\sqrt T\), the suprema over \(M\) are smaller than every fixed power of \(g\) as \(\gamma\downarrow0\). In particular the period can be \(C^\infty\) in time, taking \(D_{\rm add}=1\) or a compatible smooth profile. On the line these estimates refer to local interaction profiles and their per-site absolute sums. The terms have finite range throughout. The extra schedule can also be kept fixed in an open interval of \(\gamma\) on which the lower integer cutoff is constant.

## 3. Strong bonds, restriction and the induction — **proved using the cited DHH lemmas**

Work with (B4) on physical free boxes using *all* the \(u\)'s and fields of that box. Widths are summable at every support and the count of entries with width at least \(z>0\) is at most \(Cn/z\) as in INDEPENDENT §5.1. Conditional on the marks the generators obey (B7) with the same conventions there and are constant on their own parameter lines. The proof of simplicity by (U5) and (W10)–(W11) applies also with cut bonds and missing terms. Indeed after the initial diagonal, the physical weak generator including the extra stage has uniformly small strength with fixed range. All weak terms are independent of \(h\). Products of countably many rotations and their coordinate variations converge in finite volume by the summability just proved. The fixed-time dynamics on the line is the norm limit on local operators by (U9), also valid for each bounded deterministic extra profile.

### 3.1. Input profiles and endpoint convention

Use the gauge of (I4) with \(q(s)\) the unit-integral initial profile, bounded by 40, and \(|b(s)|\le1\). Keep all initial bonds in the strong diagonal part, as in INTERVALS. Assign **each** weak interaction with physical interval \(I\) to \(I\) enlarged by one site on both sides, clipped to the ambient chain. Use this also for the weak diagonal terms. Expand in matrix units on the padded interval, combining terms with the same interval and label. The identity on the padding is diagonal. Only a bounded number of physical intervals give the same assigned interval, since only the two endpoints can have distinct preimages and each has at most two choices. On a site, the initial kick has norm at most \(40g\) and field quotient at most \(80g\) after the gauge. There are at most three kicks on a single padded support. The added terms are smaller, since \(B_I\) starts below \(\gamma^{r_*+30}\), and the slot strengths in §2 are below \(\gamma^{20}\) for small \(\gamma\). A field quotient for the gauge costs at most twice the term norm, and a slot derivative satisfies the same strength bound without the factor \(u\). These give (I4)'s bound \(\gamma^{|\text{assigned interval}|}\) for the initial profiles and their individual coordinate quotients.

Every initial active site has both available neighbors in its domain. The induction of INTERVALS §3.2 thus puts every surviving bare bond used by a center in that center's domain. No bond is needed in an increment of (I13). The diagram counts are for a subset of the DHH initial labels, now allowing all the active subsets consistent with the padding, and all other geometric arguments are unchanged. In (I22) retain precisely those weak terms whose padding is contained in the restriction. In physical variables this means **omitting all weak terms touching an endpoint which has lost a neighbor of the ambient chain**. Indeed these and only these fail the padding test among physical terms inside the restriction. The proof of (I22) then applies verbatim after this initial restriction since the concatenation and re-expression rules are unchanged. In §4.4 of INTERVALS use \(40J_{\max}\) in place of \(2J_{\max}\), increasing a fixed polynomial bound. The Lipschitz constant for the strong bonds in the tested variables is still zero.

For (I17) use (B4) with this endpoint convention. Omitted coordinates need not be tested. A retained coordinate has its physical support and, for a slot, also its whole assigned interval inside the test box. All summation bounds per coordinate and (I24) hold using one site of its physical support. A diagram that depends on the slot must contain that support. This proves the dependency requirement for the comparisons on a single variable. The count \(C|B|/\eta\) at width threshold \(\eta=\varepsilon^{a L_i}\) is valid with the marks fixed. Integration of the \(u\)'s is conditional on all marks, which are separate independent data for purposes of spatial locality. Consequently (I25) with power 6 and (I31) hold by INDEPENDENT §5.1 and BOOTSTRAP §3. The omitted coordinates are never needed to get a velocity on a frozen sector. The same arguments, including the use of same-history accumulation points in (B12), apply in the presence of the optional fixed profile. The individual line integrations involve countably many variables in a finite box.

### 3.2. Bounding the extra tests without a recursive endpoint loss

Keep the constants \(p,b\) as in BOOTSTRAP, decreasing \(b\) if necessary. We induct on (B5) for the **unmodified** free boxes only. Assume it up to lengths \(<n\). For any length \(v<n\) we can bound failures at \(\gamma^{pv}\) for all four endpoint versions. In the versions omitting endpoints, split into sectors of the frozen spins. In each sector, up to a scalar, the period on the interior is exactly (G1) on \(v'\) sites, \(v-2\le v'\le v\), with shifts of the exterior-neighbor fields by the signed boundary bonds. This includes \(D_{\rm add}\), since all its terms touching a frozen site were omitted. Conditional on the exterior and boundary bonds, the shifted fields are still product uniform on the circle. The remaining controls are the same in law. The derivatives in the interior variables are identical and the required threshold is no larger than \(\gamma^{p v'}\). Cross-sector pairs have a derivative difference of magnitude two at a frozen field. They incur a small-gap probability at most \(C\gamma^{p v}\) per pair, since that field rotates their ratio uniformly. This handles empty interiors as well.

It follows that the union of these failures at any length \(v<n\) has probability at most
\[
         C\gamma^{b(1+\log\max(1,v-2))}+C4^v\gamma^{p v}.           \tag{G5}
\]
Here \(b\le p/200\). For all sufficiently large \(v,T\) this is bounded by \(\gamma^{.99 b(1+\log v)}\), and for all \(v\ge1\) by \(\gamma^{b'(1+\log v)}\) for fixed \(b'>0\) and large \(T\). We used the original exponent \(b\) from the hypothesis for the interior. A loss in the exponent can be made on the auxiliary endpoint estimate at every step without any iteration of that loss. These events depend only on data assigned to physical supports within the interval, so disjoint intervals give independent events.

Use this union in defining bad proper subintervals in BOOTSTRAP §4. Equation (B13) still holds as a little-oh estimate at exponent \(b\), since \(3\cdot .36\cdot .99>1\). The shorter witnesses in (B14)–(B15) need just \(b'>0\). Thus we can make the same selection of at most two sites with the same estimates on the remaining cut segments and all their subintervals. As before \(r_0=\lceil n^{.38}\rceil\) and \(H=\lceil n^{.40}\rceil\). In the physical cut periods delete every term crossing the cut, with **no further omissions**. These periods are products of ordinary physical open chains. The endpoint convention of §3.1 is only for the auxiliary tests during the spatial construction on such chains.

### 3.3. Locality and comparison events

Equations (T7) and (T8) hold with the surviving diagonal bonds included. Those bonds can be omitted outside a unit buffer in the diagonal step giving (B18), by commutativity as in (T11). In the one-period lemma of BOOTSTRAP §5.1 the added terms have per-site sum bounded by a constant in weight \(e^{T |I|}\), now with the actual physical intervals. This follows from the bounds above, also for the optional terms of range \(r_*\). The endpoint integration proof gives the same exponential truncation, including for suffixes. To localize a cut in \(D_{\rm add}\), scale the crossing terms by \(v\in[0,1]\) and differentiate the propagator. The left generator is their time integral after conjugation by the respective later evolutions. This follows by differentiating the evolution equation with respect to \(v\). The crossing terms have bounded total integrated norm and fixed range, so the same truncation proof applies, with constants uniform for \(v\in[0,1]\). The initial bare layers enlarge an interval by at most one. These arguments work also for a bounded number of simultaneous cuts and for the reverse actions of the unitaries.

Consequently we have (B16), (B22) and the single-restoration version with the same choices of widths as in INDEPENDENT §5.1. For (B17) in the distant case we will use a set of \(e^{O(Q)}\) coordinates in a chosen \(F^+\) on the indicated \(8H\) sites, where \(M=\lfloor pn/10^9\rfloor\). There \(Q=O(n^{.41})=o(n^{.86})\), so (B21) absorbs the count at distance \(d\ge n^{.86}\). We can include those coordinates from every panel of the specified index and every such block in that estimate. The version for (B16) still uses the width cutoff of INDEPENDENT §5.1. No conditioning on successful spatial events is used in the averaging bounds.

## 4. Finding the required rotations in the global layers — **proved**

At the inductive step let
\[
                          M=\lfloor pn/10^9\rfloor .
\]
By CLUSTERS (C1) it suffices to prove this step for \(n>c_1 T\), since (G1) has a field-independent factor after the initial diagonal, at distance at most \(n\gamma\) from one. Use (C1) conditionally on all nonfield inputs, with arbitrary diagonal bonds. Thus \(T\le C n\), \(M\) is an available index for all large \(n,T\), and \(Q^{2.04}=O(n^{.8364})=o(n^{.86})\). These inequalities hold with a fixed lower threshold on \(n\) independent of \(T\). They are the only reason for using a starting estimate on an interval growing with \(T\) instead of just fixed sizes.

### 4.1. Selecting spatial regions

For a standalone interval \(I\) of length \(q\le Q\), ask that its two boundary bonds, when present, be marked in \(F\), and the inside be unmarked. We will use \(q=8H\) and \(q=32H\), which are both available eventually. A second selection is used for the test of (J14). Prescribe two disjoint blocks \(A,B\) of length \(q=8H\) in spatial order with facing endpoints \(a,b\) and \(l=b-a+1\le L\). Require the following marks.
* Both blocks pass the standalone prescription for \(F\).
* In \(G\) use width \(\delta_M\) on the outer boundary bonds of the hull, if present, and the bonds \((a-1,a)\), \((b,b+1)\) just inside the two blocks. Use width \(\gamma^M\) on the first and last bond of \([a,b]\), counted once if \(l=2\). Use the ordinary width on the remaining bonds in the hull.
* For the separating layer in \(G\), mark just site \(a\) among sites of the hull.

There are at most eleven required rare classes and at most \(4Q+4L+20\) ordinary requirements for either selection. In a given panel their probability is at least
\[
        (1/(2M^2))^{11}(1-4/M^2)^{4Q+4L+20}\ge M^{-24}
\]
eventually. The probability of missing a prescription in every panel of this index is at most \(e^{-M^{16}}\). We require all polynomially many prescriptions in our box and choose the first successful panel for each. The resulting failure probability is \(o(\gamma^{b(1+\log n)})\) since \(T\le C n\). These choices use only the marks. They neither restrict the normalized angle samples nor require independence between successes for different regions.

### 4.2. The differential on one block

On \(q\le Q\) sites with the standalone prescription, consider \(V\), the restriction of either \(F\) to that block, dropping the boundary bonds. In the notation of (J3), except with probability at most \(e^{-cTQ^2}\), the left differential has
\[
          \|\mathcal L_V^* B\|_2\ \ge\ e^{-C T Q^{2.04}}|B|_2        \tag{G6}
\]
on the traceless Hermitian space of the block. The notation \(|B|_2\) means normalized Hilbert–Schmidt norm, and \(\|\cdot\|_2\) on the left is the Euclidean norm in the controls.

Here is the change needed in proving (J3). At each trial take the initial \(Z\) coordinate at the first site. Given all later trials, any normalized test functional, transported through their known orthogonal action, has modulus at least \(2^{-q}\) on some Pauli. There is a path to that Pauli using at most \(15q\) quarter turns by INDEPENDENT §2, since at most fourteen moves are needed on each consecutive pair. Each selected rotation can be placed in its own layer pair, in the prescribed order. Initially set all other angles of the trial to zero for this evaluation. The initial \(Z\) layer commutes with the chosen probe. Now condition on the *actual* angles of all unselected rotations of that trial. Their total absolute value is at most \(C Q^2 w_F\). Inserting them even at the quarter-turn evaluation changes the transported axis in operator norm by at most \(2C Q^2 w_F\), by telescoping unitary factors. The resulting normalized Hilbert–Schmidt norm change is no greater. Thus the evaluation still has modulus at least \(2^{-q-1}\) for large \(T\).

Apply (J4) only to the selected angles. Conditional on the data just used, the log inverse-eighth-moment bound is at most \(3000 T Q^{2.04}\) for large \(T\). Indeed \(15q\) variables cost at most \(\log(2C)+100T Q^{1.04}\) each, plus the initial log cost \((q+1)\log(2)/8\). The same bound holds if no move was needed. At threshold \(\gamma^{10^6 Q^{2.04}}\), reverse exposure of the \(10^4\,16^Q\) trials therefore gives probability at most \(\exp(-10^5 T Q^{2.04}\cdot10^4\,16^Q)\) of missing a fixed unit functional. The sphere net of radius half this threshold has cardinality at most
\[
                  (1+4\gamma^{-10^6 Q^{2.04}})^{4^q}.
\]
As in the proof of (J3), use this net and then multiply the surviving test by its width at least \(w_F/2\). This proves (G6). It also gives the linear representation of a contraction by the identity and the scaled left generators of \(V\), with coefficient sum at most \(e^{C T Q^{2.04}}\), by singular values as after (J4).

In the full period consider the standalone interval in \(F^+\). For the moment drop its crossing gates in that part only. They have total absolute angle at most \(e^{C Q}\delta_M\). The restricted representation, now embedded, gives \(S O S^*\) for a contraction \(O\) on the block, with the suffix of (G4). Restoring the gates perturbs each generator by at most twice the sum of those angles. Thus the **actual** linear combination using the original coefficients gives \(S O S^*\) with error at most
\[
             2 e^{C Q+C T Q^{2.04}}\delta_M\le\gamma^{10^8 M}.      \tag{G7}
\]
The coefficients are the same in any periods with the same retained block in \(F^+\). The estimate holds separately in each period, including one with a cut at a boundary of the block. The bound \(Q^{2.04}=o(M)\) is used here. Neither the combinatorics nor the construction depends on any marked rotation being exactly zero.

A detail about the suffix is important. In (B23) and (B27) we need an error exponentially small in \(H\). Equation (G4) alone may be too weak for this. There the desired physical contraction, up to a factor two, is already localized to distance \(2H\) from the selected site by (T7) with error \(e^{-c T H}\). Choose the interval of length \(8H\) with at least one further \(H\) of buffer on each side where the volume permits. Before using (G7), conjugate the localized operator by \(S^*\) and truncate to that interval, with error \(C e^{-c T H}\) by the one-period bound in §3.3. A normalized partial trace gives a contraction with at most twice the available approximation error. For (B27) use the same truncated operator for both versions. Indeed the change of the suffix by the remote cut has a left relative unitary localized near the cut, so the inverse conjugations of the original operator differ by \(C e^{-c T d}\) by commutation with the local approximant of that unitary. Apply (G7) in each version. This proves the buffered representation at the required accuracy with common coefficients.

### 4.3. A test between facing endpoints

Work in a panel chosen for two blocks as in §4.1. Use the left generators from the initial \(Z\) probe layers of \(G\) at site \(a+1\). We show that in the full period they approximate
\[
                 S V^+ (X_a X_b)V^{+*} S^*,                       \tag{G8}
\]
where \(V^+\) is the product of the two restrictions of \(F^+\) to the selected blocks. The error is at most \(\gamma^{.9 M}\) and the coefficient sum at most \(\gamma^{-2\cdot10^6 M}\), except with probability \(e^{-c T M}\). This uses the degree-three Majorana calculation of INDEPENDENT §3. The following verification addresses the changes due to global layers.

First isolate \([a,b]\) within \(G\) by omitting the two width-\(\delta_M\) boundary bonds. Within this interval ignore all the initial \(Z\) probe layers to construct the two ideal lists, and consider just the separating rotation at \(a\). The log moment bound in (J6) is obtained as follows. For a unit functional in \(\mathcal K\) in that proof, with all later trials of the list fixed, use the at most \(6l\) adjacent swaps for reaching a prescribed triple, one in each of the available \(10L\) layer pairs. At most six use the two slow \(ZZ\) bonds, because each of three moving indices crosses a given bond at most once. Every \(X\) is fast, including at the contacts. The unselected rotations inside the trial have total angle at most \(C L^2 w_G\). As in §4.2 conditioning on them preserves a lower bound
\[
                     \tfrac12\binom{2l}{3}^{-1/2}
\]
at the selected evaluation, since \(C L^2 w_G\) is eventually smaller than any fixed inverse power of \(L\). Thus (J4) on the chosen variables costs in log units at most
\[
                      6 T M+600 T l M^{.04}+C l+C\log(L+1)
                                        \le 20 T M.
\]
In particular \(l M^{.04}=O(M^{.92})\). The \(100(L+1)^6\) trials suffice for (J5) by the very same sphere net, with dimension at most \(\binom{2L}{3}\). As in (J7) require the absolute sine of twice the separating angle at \(a\) to be at least \(\gamma^{2M}\), costing \(O(\gamma^M)\).

Form the two combinations giving the mixed term (J7), subtracting the degree-three component with the second list. The coefficient sum before rescaling is at most \(2\gamma^{-2002 M}\). As in that equation the resulting ideal operator is the second ideal list's conjugate of \(X_a X_b\). Deleting its two slow bonds leaves only rotations commuting with \(X_a X_b\), even with the fast \(X\) rotations at the endpoints. Thus the operator differs from \(X_a X_b\) by at most \(C(L+1)^{9}\gamma^M\). Reinsert the probe rotations and the other separating rotations inside the interval, and restore the two omitted boundary bonds. The total change to any one unscaled axis propagated through the lists and separator is at most \(C(L+1)^{9}(\rho_M+\delta_M)\), before multiplication by the coefficients. All gates outside the interval were immaterial in the decoupled description. Rescale the axes using their actual widths, losing at most \(2/\rho_M\) in the coefficient sum. Apply the \(F^+\) restrictions and suffix. Dropping and then restoring the crossing bonds of these restrictions costs at most \(C e^{C Q}\delta_M\) per axis. These errors obey the asserted bounds for (G8), since
\[
  (L+1)^9\gamma^M+
  C e^{C Q}(L+1)^9\gamma^{-2002M}(\rho_M+\delta_M)
                                                 =o(\gamma^{.9M}).
\]
All estimates concern prescribed blocks and choices by marks only.

### 4.4. Preserving an omitted period

In the same panel make a second comparison period \(\widehat U\). Drop the \(F\)-layer bonds crossing the two blocks in both \(F\)'s. Drop the \(\gamma^M\) and \(\delta_M\) bonds throughout \(G\) in this panel, and all its probe and separating \(Z\) layers. These changes on a box of length \(n\) cost
\[
               \|\widehat U-U\|
                \le C e^{C Q}\delta_M + C n (L+1)^9\gamma^M
                \le\gamma^{.95 M}                                  \tag{G9}
\]
for large \(n,T\). The upper bound uses that the only crossing bonds being dropped in the \(F\)'s are at the specified boundaries. In the omitted panel the action on each chosen block between the two restricted \(F\)'s is a fixed unitary \(W_0\) independent of all the \(F\) angles, since the crossing bonds in \(G\) have been deleted. It need not be the identity. Thus, with the other variables fixed, the dependence of the omitted period on the four \(F\) lists of the two blocks is entirely through their products \(V^+ W_0 V^-\) on the respective blocks.

Apply INDEPENDENT §4 to these products, replacing \(V^-\) there by \(W_0 V^-\). Its left differential has undergone an orthogonal conjugation by \(W_0\), so (G6) is unchanged. Explicitly the rotation lift (J12) now changes \(V^-\) to \(W_0^* R(t)^* W_0 V^-\). This preserves the product exactly. Use (G6) and replace the cost \(Tq^2\) in the chart proof by \(T Q^{2.04}\). Indeed the coordinate count is at most \(e^{C Q}\), each coordinate derivative and second derivative has the same constant bound, and a face layer of thickness \(e^{-C_1 T Q^{2.04}}\) has measure at most \(C e^{C Q-C_1 T Q^{2.04}}\). Thus all matrix inverse and flow bounds in §4.1 there hold with this replacement. The common bad event costs at most \(C e^{-c T Q^2}\). For each fixed allowed rule for \(D\) in (J10), and fixed two test Paulis, the change of variables of §4.2 there bounds the probability of (J10) off the common bad event by
\[
                           e^{C T Q^{2.04}}\gamma^{M/16}.          \tag{G10}
\]
Here the first threshold is still \(e^{-C_0 q}\) for the actual block length. All uses of (G10) are before conditioning on any event involving eigenvectors. The new common product condition permits the rule formed from the two ordered eigenstates of the omitted period and the exact suffix \(S\).

## 5. Finishing the unconditional interval bound — **proved**

Run the induction of INDEPENDENT §5 with the changes of §§3–4 above. We detail the conclusions to keep track of where absolute accuracy is needed.

* The \(F^+\) estimates on the standalone blocks are simultaneous except for probability \(C n^C e^{-c T Q^2}\) and the mask failure probability. For each pair with the same exterior label of (B22), use the two-region alternative in BOOTSTRAP §6.2. Its lower bound before localization is \(e^{-C H}\), and the localization loss is \(e^{-c T H}\). Use the buffered form of (G7), which incurs another \(C e^{-c T H}\) error. These errors preserve at least half of the lower bound for sufficiently large \(T\). The identity has zero difference and zero transition. With (B12) and (B22) for the other pairs this gives (B23) with lower bound \(e^{-C T Q^{2.04}}\). In particular \(s=\gamma^{M/100}\) is permissible. Sum (B24)–(B25) over the at most \(2 C n/s\) possible coordinates of width at least \(s/2\), as in (J13). It follows that the full period has spacing
\[
                                  \xi=\gamma^{M/10}
\]
  except for the preceding failures and an additional cost at most \(e^{-c T M}\). The argument used only the one-parameter rotations for \(h,u\).
* At distance \(d\ge n^{.86}\), apply (B17) and the buffered version of (G7) to obtain (B27). Indeed the comparison errors through the coefficient sum cost at most \(e^{C T Q^{2.04}-c T d}\), smaller than \(e^{-c' T H}\) eventually. Thus the comparison with the singly restored period, summing the squared differences on a Pauli basis, proves the product approximation exactly as in BOOTSTRAP §7.1. This permits a distinguishing projection on a single block for the derivative test of any such pair sharing the exterior label.
* For that projection, or the joint projection of a pair sharing the label with centers at distance \(\le16H\), or the single-center case, INDEPENDENT §5.3 gives a physical contraction up to a factor two on a block of length \(8H\) or \(32H\) with difference at least \(1/3\). The standalone representation (G7) suffices with (G4) since here one needs only a constant accuracy. The surviving difference divided by the coefficient bound exceeds \(\gamma^{pn}\) for large \(n,T\). Pairs with different exterior labels already have the derivative by (B22).
* For the remaining case (J14) the required blocks with \(H\) buffers have \(q=8H\le Q\) and \(l\le n^{.86}+2q+1\le L\) eventually. Use the two-block selection. The physical distinction on the union and the marginal tests in INDEPENDENT §5.3 apply. As there, a single marginal trace-norm difference at least \(1/100\) allows the standalone test. Otherwise use the omitted period of §4.4. By (G9) and the full spacing bound, its rank-one spectral projections match the full ones to error at most \(\gamma^{.8 M}\). The joint test survives with difference at least \(1/4\) and the marginal differences are at most \(1/50\) with the suffix \(S\), by (G4). These bounds concern the omitted eigenstates. Expanding in the rotated block bases as in §5.3 there gives the first witness of (J10). Equations (G8), (G10) can be used simultaneously on all such blocks and omitted ordered pairs, with total additional failure probability at most
\[
         C n^C(e^{-c T Q^2}+e^{-c T M})
              +C n^C 4^n\,4^{2q}e^{C T Q^{2.04}}\gamma^{M/16}.
\]
  The last term is at most \(e^{-c' T M}\) for sufficiently large \(n,T\) since \(Q^{2.04}=o(M)\). Crucially the first term is charged without an eigenpair count. We conclude that the omitted expectation difference on (G8) is at least \(\gamma^{M/2}\). The projection error and then the operator approximation error in (G8) leave at least \(\gamma^{M/2}/4\) for the actual combination of generators. Dividing by its coefficient sum gives a velocity difference at least \(\gamma^{(2\cdot10^6+1/2)M}/4>\gamma^{pn}\). The use of the exact suffix here avoids an error larger than the final threshold.

This proves (B5) by the probability sum of BOOTSTRAP §7.4, since each additional cost above is \(o(\gamma^{b(1+\log n)})\). The extra mask cost also has this property for \(T\le n/c_1\) at large \(n\), as required. All length thresholds can first be met for \(n\ge n_*\), independently of \(T\) in this range for \(T\) sufficiently large. Increase \(T_0\) so \(n_*\le c_1 T_0\). The use of (C1) for every smaller length and up to \(c_1 T\) starts the induction. No assumption on a probability in a larger box was made.

## 6. Infinite volume and all local observables — **proved**

With (B5) valid on all intervals, (G5) gives the input to LANDSCAPES at every treatment size. The conclusions of BOOTSTRAP §8, including (B30), apply. The only change to the propagation argument there is the presence of \(D_{\rm nn}\) in (T8), which cannot cross the second buffer when meeting the first retained interval. The one-period comparison of §3.3 uses only fixed-range terms, so for large radii \(r\) each boundary generator is approximable at distance \(\lfloor r/10\rfloor\) with error at most \(C e^{-Tr/100}\) as required. Indeed the weak terms start within \(r_*+1\) of the cut and their suffix actions have the endpoint estimate in weight \(e^{T|J\setminus I|}\). Strong initial bonds add at most one unit of range. This proves the limits, completeness, polarization and locality in parts 1 and 2 of Theorem G, except for the simultaneous strict assertion (G2).

For (G2) use the argument of [RESPONSE](RESPONSE.md), with the following change to the proof of (Y9). Write \(D_q=[-q,q]\), \(q\) a dyadic radius, \(A_q^X=X-U_q X U_q^*\) there for a fixed local Hermitian \(X\). Write \(L_0=T/(10^4 K)\) for the constant called \(L\) in RESPONSE. Equations (Y2)–(Y7) and (Y10)–(Y11) apply by the same one-period and (B30) estimates. For the coordinate sections include the marks among the other data held fixed. Almost surely the mask and standalone differential conclusions of §4 hold on \(D_{2q}\) for \(M=\lceil q^{5/2}\rceil\) and all sufficiently large dyadic \(q\). Indeed \(Q\ge 4q+1\) eventually and the failure probabilities are summable. Order the disjoint spatial rotations within the last \(F^+\) layer arbitrarily.

Let \(S_{q,r}\) be the suffix after the chosen panel in \(D_r\). Let \(O_q\) be the normalized partial trace onto \(D_{2q}\) of
\[
                     S_{q,256q}^* A_q^X S_{q,256q}.
\]
This truncation costs at most \(C_X e^{-Tq/100}\) by the weighted endpoint estimate, since the initial operator is supported in \(D_q\). Put \(B_{q,r}=S_{q,r}O_q S_{q,r}^*\). Then
\[
                     \|B_{q,256q}-A_{256q}^X\|
                                \le C_X e^{-Tq/100}.
\]
For the second error here compare the two physical one-period conjugations of \(X\) by the boundary estimates at \(D_q\), as in (Y8). Uniformly for \(r\ge256q\), \(B_{q,r}\) satisfies (Y6), since its initial support is \(D_{2q}\), its initial norm is at most \(2\|X\|\), and the suffixes agree away from their boundary cuts as in §3.3. Hence the limiting responses for \(B_{q,r}\) converge as \(q\to\infty\) to the right side of (Y7) by (Y4)–(Y6) at \(r=256q\), using \(256 L_0/1000<T/100\).

It remains to account for the fact that (G7) is approximate. Let \(C_{q,r}\) be the same real linear combination of the actual left generators and the identity as in (G7) for \(O_q\), for all \(r\ge256q\). The coefficient sum is bounded by \(C_X e^{C T M^{.8364}}\). With \(r_1\) the first dyadic radius at least \(M^{.93}\), we have \(r_1\ge256q\) eventually. At \(r_1\) the responses of \(B_{q,r_1}\) and \(C_{q,r_1}\) differ by at most
\[
                 C_{X,O} e^{L_0 r_1/1000}\gamma^{10^8 M}
\]
by (Y2), (Y4), (G7). Beyond this radius the (Y6) response-tail errors sum to at most
\[
        C_{X,O} (1+e^{C T M^{.8364}})e^{-L_0 r_1/10}.
\]
For this use (Y6) on \(B_{q,r}\) and separately on each elementary generator before multiplying by the coefficients. The bounds are uniform since all the generator supports are inside \(D_{2q}\) and the suffix estimates are uniform. Both errors vanish. Thus the right side of (Y7) is still in the closed real span of the coordinate responses. The rank and cylinder argument (Y10)–(Y13) proves (G2) and the statement about the commutant.

## 7. Sharp loss including infinite time — **proved**

For a fixed site use clipped dyadic boxes centered there in any volume. Take \(r\) the largest dyadic radius at most \(T/10\). Compare the means of \(Z_j\) in that box to the full means by summing (B30) over doublings, allowing the box sequence to stop when the ambient volume is exhausted. In detail, at each doubling with smaller radius \(s\) and a nonempty added part, the box lengths are between \(s\) and \(4s+1\). Use (B5) on both boxes, the nontermination estimate and half-coverage estimates of LANDSCAPES on all segments in the shorter box of length \(\ge\lfloor s/10\rfloor\). These events fail with probability at most
\[
                         C s^2 \gamma^{c(1+\log s)}
\]
after reducing \(c>0\). A clipped side with no added sites needs no boundary estimate. On a side being extended, all buffers used before (B30) are present. Thus (B30) applies at \(s\) with the same error and with no further exceptional events. The sum of the failure probabilities from \(r\) is \(o(g^m)\) for every fixed \(m\) as \(T\to\infty\). The summed norm error is also \(o(g^m)\) by \(r\ge T/20\). This is uniform in the finite volume and works directly for the infinite-chain means by part 2.

Now in the box of radius \(r\) remove the whole new pulse and \(D_{\rm add}\). The two periods have distance at most \(C(2r+1)\gamma^{30}\) by integration and §2. They are both of the form \(V e^{-ih_j Z_j}\), with \(V\) independent of \(h_j\). Apply (P9) with \(N_0=\lceil e^{12T}\rceil\). The expected supremum over **all** averaging times of the norm difference of the means is at most
\[
            C(2r+1)e^{-18T} + C 2^{2r+1}e^{-6T}
                                      =o(g^{1+1/50}).
\]
The choice of a logarithmic box makes the dimension factor harmless. The remaining period is the original two-layer model entirely within distance \(r<\lfloor g^{-1/500}\rfloor\) of the tagged site. Apply the all-time short-box version of (A1). The nearest neighbors, when present, are unchanged in the comparison function \(F_N\). This proves (G3), including its equality for the limiting mean by \(\mathbb E A_j=\sin g\).

For the instantaneous estimate (E1) up to \(g^{-4/3}\), telescope periods against the original orbit. That orbit at step \(l\) has support of length at most \(2l+1\). At each replacement, integrating the commutator with this observable over the extra pulse and optional profile costs at most \(C(2l+1)\gamma^{30}\). Indeed the norm of the commutator is bounded by twice the sum of the norms meeting the fixed support in the integral formula for the conjugation. Thus the total error is at most \(C(1+g^{-8/3})\gamma^{30}=o(g^{1+1/50})\). Use (E1) on the original chain. The simultaneous recurrence lower bound in PEAKS §3 now applies unchanged, and the upper bound \(P_{j,\infty}\le2(1-\mathcal M_j)\) uses only the tracial unitary evolution. With (G3) these prove (E2) at every stated horizon.

## 8. Checks and limitations

**Numerical.** verify_smooth.py checks the bump, timing estimates, sector restriction including noncommuting terms, selected-angle paths among simultaneous layers, omission errors, reconstruction of observables, an omitted product with nontrivial intervening action, response estimates, short-box comparisons and exponent budgets. It uses small matrices and test angles permitting numerical resolution. Its supporting checks include verify_channels.py, verify_charts.py, verify_padding.py and verify_response.py. The argument is independent of the floating-point tests.

**Scope.** The extra smooth pulse uses new quenched randomness on every temporal scale in the stated schedule. Even a superpolynomial smallness estimate on its strength gives no right to interchange the infinite-time limit with removal of that pulse. For example the averaging map on a degenerate finite matrix can change discontinuously when the degeneracy is split. The interval probability bound here uses the nonzero widths quantitatively. It remains to obtain such a result on the ordinary ray without the additional time dependence.
