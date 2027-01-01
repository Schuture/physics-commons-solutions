# Scanning with one fixed macroscopic window length

**Status. Proof.** There is another reduction of the input data for the transport theorem. Choose *one* length \(W>0\) in slow units, as small as desired but fixed as \(L\to\infty\). Take translated cuts of just that length. It suffices to observe the right lower bounds for their spectra near the occupied bands, together with the same upper bound on total energy. The anchor in [prefix.md](prefix.md) is no longer fixed. This is a distinct regime from the two lengths tending to zero in slow units in [two-lengths.md](two-lengths.md).

## 1. Statement

Assume the target class of [transfer.md §1](transfer.md). Write
\[
     \Phi_U=G F_0(U),\quad V=Gm,\quad
     \gamma(A,B)=\eta(B-A)-\Phi_B+\Phi_A\ge c\eta(B-A),\qquad A<B .
\]
As before the gap holds on the whole open upper half-plane. Let \(\mathcal A\) be a fixed countable dense set of slow positions closed under shifts by \(W\) and \(-W\), for example \(\mathbb Q+W\mathbb Z\). Let \(O\Subset\mathbb H\) be open and contain \(S\). Assume the same upper bound on total scaled energy as (Y1). For every \(A\in\mathcal A\) and nonnegative smooth test \(\psi\) compactly supported in \(O\), suppose
\[
  \liminf_{L\to\infty} \frac1L
         \sum_{a_{A,A+W}(w)=0}\psi(w)
        \ \ge\ \int\psi(z)[F_0(A+W,z)-F_0(A,z)]\,dA(z).               \tag{W1}
\]
All sums count multiplicities. Here \(a_{AB}\) is the usual scalar transmission on the physical interval \([LA,LB]\).

**Theorem.** These data imply (R2) and hence the entire transport conclusion of [transfer.md](transfer.md). It suffices to impose (W1) on starts whose windows meet the spatial support. No exact support condition on the fields, microscopic randomness, extra input length or convergence rate is required. The same applies to hypotheses in probability by using a countable determining family for nonnegative tests and taking subsequences.

The issue is that scalar logs need not be additive on touching intervals. The proof joins through an overlap. To do so it needs information about **both** scalar projections of a shorter section, even though only one is measured as the window advances.

## 2. Sliding data and the energy budget

For any start \(A\in\mathcal A\), tile the line by \(A+jW\), \(j\in\mathbb Z\), and its intervals. On each interval the mass inequality (E4) of [edges.md](edges.md), with a test \(4\eta\) times a smooth cutoff supported in \(O\) and one on \(S\), gives the prescribed lower bound on its limiting energy. Finitely many such bounds exhaust the total energy, so each interval's scaled energy converges to the prescribed value and the remaining energy outside that finite union is \(o(L)\). In particular **every** measured window has the correct limiting energy. Summing from the left along this tiling shows that for every \(A\in\mathcal A\),
\[
               L^{-1}\int_{-\infty}^{LA}|q^{(L)}|^2
                      \longrightarrow 4\int\eta F_0(A)\,dA .
\]
In this display the integral on the left uses physical \(dx\). The same convergence follows at all fixed cuts by monotonicity. As in §9 of the transfer proof, a limiting negative scalar log dominates \(\Phi_{A+W}-\Phi_A\) with nonnegative superharmonic remainder, by (W1). The interval energy budget (R5) exhausts the horizontal log integral above \(S\), so the remainder vanishes. Consequently
\[
                  L^{-1}\log |S(A,A+W)_{11}|
                         \longrightarrow\gamma(A,A+W)                \tag{W2}
\]
locally in spectral \(L^1\), for the *unnormalized* transfer \(S(A,B)\). As usual we can pass to simultaneous a.e. limits at countably many cuts.

## 3. A consequence of known prefix logs on part of the record

Fix \(a\in\mathcal A\) strictly left of the target and \(C\in\mathcal A\), \(C>a\). Assume
\[
          L^{-1}\log|S(a,U)_{11}|\to\gamma(a,U)
                         \qquad (a<U\le C,\ U\in\mathcal A).           \tag{W3}
\]
On this section we claim for \(a<A<C,\ A\in\mathcal A\),
\[
   L^{-1}\log\|S(a,A)\|\to\gamma(a,A),\qquad
   L^{-1}\log|S(A,C)_{11}|\to\gamma(A,C).                              \tag{W4}
\]

To see this, truncate the field to \([La,LC]\). Use §§2–5 of [prefix.md](prefix.md) **only on this record** with \(V_C=\Phi_C\) replacing \(V\). Here the scalar losses are already known to be \(\lambda_U=\Phi_U\). The only possible discrepancy is \(p_U<\Phi_U\). In that case the uniform gap in a spatial neighborhood forces all target increments there to vanish by §3 of that proof. Its argument uses just the known prefix potentials, compact spectral support, bounded total record energy and a uniform gap in the scalar projection at dense cuts. It does not need vacuum at \(C\). We spell out the boundary point in applying §4. Equality holds on the closure in \([a,C]\) of points of positive spatial density in \((a,C)\). On initial or terminal empty portions use \(p_a=0\), \(p_C\le\Phi_C\), and monotonicity. If the entire section is empty this gives \(p=0\). Section 5 then gives the other column. Thus the left and right norm losses are \(\Phi_U,V_C-\Phi_U\) throughout this section. By (Y7) within the section we get the first part of (W4).

For clarity here is the needed scalar step for the second part, a spatial version of §5 in [transfer.md](transfer.md). At \(A\) let \(\lambda\) be any limiting negative log of \(|r_2(A)|=|a_{AC}|\) for the right column of the truncated field. Write
\[
                 e=\lambda-(V_C-\Phi_A)\ge0 .
\]
The energy limit of §2 and (R5) give \(e=0\) a.e. above \(S\). Let \(l_*\) be the limit of the negative log of \(|l_2(A)|\), at least \(\Phi_A\), allowing the locally divergent alternative as in the transfer proof. For every observed cut \(U\in[a,C]\) the limiting scaled log of the norm of the second row of \(S(U,A)\) is subharmonic and equals
\[
          \max\{B_U-l_*,\ V_C-B_U-\lambda\},\qquad
                     B_U=\eta(A-U)+\Phi_U .
\]
Indeed apply the row to the two unit initial columns at \(U\). Their determinant has zero limiting loss. The two resulting numbers give the lower bound on the row norm, and the inverse two-column matrix gives the upper bound differing by \(o(1)\) in scaled log, exactly as for (R11). The formula also holds for \(U>A\), using backward transfer.

For \(U>A+e/(2c\eta)\) the second branch strictly wins, since \(B_U\le\Phi_A-c\eta(U-A)\). Thus by strict-branch locality in §3 of the transfer proof the absolutely continuous density of \(-\Delta\lambda/(2\pi)\) is at least \(F_0(C,z)-F_0(U,z)\) there. Use all observed \(U\) simultaneously, passing down to the threshold by density. If the threshold is beyond \(C\), the zero lower bound suffices. Boundedness of \(f_0\) and the positive minimum spectral height on \(S\) give
\[
                 -\Delta\lambda/(2\pi)
                    \ \ge\ [F_0(C)-F_0(A)-C_1 e]\,dA
\]
for some constant \(C_1\), since the singular part is nonnegative. Then \((-\Delta+2\pi C_1)e\ge0\) distributionally. Mollification on inner half-planes and the strong minimum principle, starting from the upper strip of zeros, give \(e=0\). This proves (W4).

## 4. Advancing through an overlap

Choose \(a\) sufficiently far left that \([a,a+W]\) is strictly before the target. Initially take \(C=a+W\). By §2 the energy there is \(o(L)\), so (W3) holds by (R5). Fix a step bound \(h=cW/4\) with \(c\le1\). We can advance (W3) to any \(C'\in\mathcal A\cap(C,C+h]\). Indeed for \(B\in\mathcal A\cap(C,C']\), put \(A=B-W\). Then \(a<A<C<B\). The determinant-one overlap identity (U8) of [two-lengths.md](two-lengths.md) gives
\[
 S(a,B)_{11} S(A,C)_{11}
       =S(a,C)_{11} S(A,B)_{11}+S(C,B)_{12} S(a,A)_{21}.                \tag{W5}
\]
By (W2)–(W4) the first summand has scaled log tending to \(\gamma(a,C)+\gamma(A,B)\). The second has upper limit at most \(\eta(B-C)+\gamma(a,A)\), using the known **norm** on the possibly very long historical part. The difference of these bounds is
\[
             2\gamma(A,C)+\gamma(C,B)-\eta(B-C)
                  \ \ge\ 2c\eta(W-h)-\eta h>0 .
\]
This gap prevents cancellation. Divide out the known scalar of the overlap in (W4). By additivity of \(\gamma\) we obtain (W3) at \(B\). The argument uses a.e. convergence on further subsequences and gives local \(L^1\) by (R5) and compactness, including for every new cut.

Advance in finitely many such steps, for instance choosing increments between \(h/2\) and \(h\) by density, through a right margin past the support. We now have the fixed-end scan of (Y1) by taking the distributional Laplacian, and the energy bound. Apply the theorem in [prefix.md](prefix.md). This finishes the proof.

**Limit of the argument.** The number of steps is fixed before taking the large-\(L\) limit. Sending \(W\) to zero together with \(1/L\) is a different question. No conclusion about a single sparsely sampled mesoscopic length follows from this proof.

