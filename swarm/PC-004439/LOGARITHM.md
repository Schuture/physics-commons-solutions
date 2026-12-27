# An exact time-independent Hamiltonian and the small-kick limit

**Proved.** In the two-layer example (A30) the stroboscopic step is exactly the time-one map of a time-independent quasi-local Hamiltonian in the original spin coordinates, with a choice of branches close to the bare Hamiltonian in disorder-averaged interaction norms. The lift can involve order-one changes on rare intervals. Almost surely as \(g\) decreases to zero, outside a set of kicks of very small length near zero, the local generator, both basis maps and the projection have asymptotic power series to **all orders**. For the spin means and memory the expansion already holds under (P1). In particular, the leading memory loss in a fixed sample is quadratic along such kicks. Its disorder average is linear. The estimates below give a quantitative distinction between the two statements.

## 1. The statements — **proved**

Use (A30) with \(0<\lambda,\delta<1\), independent uniform fields on \([-\pi,\pi]\), and uniform sufficiently small \(g>0\). The unperturbed interaction \(\Phi^0\) consists of \(h_i Z_i\) and \(J_i Z_i Z_{i+1}\). Write \(D\) for the formal sum of this interaction. For any interaction on finite intervals write
\[
  w_{i,q}(\Phi)=\sum_{B\ni i}(1+|B|)^q\|\Phi_B\|,\qquad q\ge0 .
\]
An interaction here means a collection of self-adjoint matrices supported on the indicated intervals. The dynamics is the limit of the finite-volume Hamiltonian dynamics obtained by keeping terms whose indicated intervals lie in the volume.

**Theorem L20.** At each fixed kick almost surely, and with probability one simultaneously outside a sample-dependent set of kicks of Hausdorff dimension at most zero, there is an interaction \(\Phi^g\) such that
\[
 \begin{split}
 &\sup_i w_{i,0}(\Phi^g)\le C,\qquad
       \sup_i \mathbb E\, w_{i,q}(\Phi^g-\Phi^0)\le g^{1-o(1)}
                       \quad\text{for every fixed }q,\\
 &\alpha^H_1=\alpha_g,\qquad
   {\cal L}_g O=\left.\frac{d}{ds}\alpha^H_s O\right|_{s=0}
                        =i\sum_{B}[\Phi_B^g,O]
                      \quad\text{for all local }O .                 \tag{L20}
 \end{split}
\]
Expectations concern fixed \(g\). Here \(\alpha^H_s\) is a strongly continuous group in the spin algebra. Its fixed algebra equals the stroboscopic fixed algebra in MASS. Relative to the undriven system there is a price for choosing a lift near the original fields, even modulo an additive scalar. For this construction,
\[
 \begin{split}
    \mathbb E \|({\cal L}_g-{\cal L}_0) Z_i\| &\ \ge c g\log(1/g),\\
   c g\log(1/g)\ \le\ \mathbb E\|T_i(g)-Z_i\|
                                     &\ \le g^{1-o(1)},\qquad
                          T_i(g)=E_g(Z_i).                          \tag{L21}
 \end{split}
\]
The first line pertains to the stated choice of branches. No minimization over all Hamiltonians is claimed. The second line is intrinsic.

More precisely, in addition to a nearest-neighbor part and interactions on **disjoint** finite intervals of random sizes, the interaction of (L20) has a remainder whose per-site norm sum from scales \(R\ge r\) is at most \(C\exp[-\exp(c(\log r)^{k_1})]\), using \(k_1\) from MASS §6. Each term at scale \(R\) has length \(\le R\). The lengths of disjoint intervals at a fixed site have tails decreasing faster than every inverse power for each \(g\). I make no assertion of a deterministic uniform-in-space exponential norm bound including these intervals.

**Theorem L22.** Use the same primitive sample for all kicks. One can choose the interaction, basis maps \(\mathcal W_g^{\pm1}\) and \(E_g\) above so that almost surely there is a measurable set \(\mathcal X\) and a deterministic \(\epsilon>0\) satisfying, for all sufficiently small \(x>0\),
\[
          |\mathcal X\cap(0,x)|\le \exp[-(\log(1/x))^{1+\epsilon}]. \tag{L22}
\]
Here \(|\cdot|\) denotes Lebesgue length. As \(g\downarrow0,\ g\notin\mathcal X\), each of the maps
\[
         {\cal L}_g,\qquad \mathcal W_g^{\pm1},\qquad E_g
\]
has an asymptotic power series on every local algebra. For each \(m\) the coefficients through order \(m\) are local and the remainder on its unit ball is \(O_{\omega,m,I}(g^{m+1})\) in operator norm, where \(\omega\) denotes the sample and \(I\) the fixed input interval. The same statements hold almost surely along any prescribed sequence \(g_l\downarrow0\) with \(\log(1/g_l)\ge l^\kappa\) eventually for some \(\kappa>0\). They also hold in probability with respect to the sample for arbitrary \(g\downarrow0\), with remainder \(O_{\Pr}(g^{m+1})\). The exceptional set for these expansions can be larger than the dimension-zero set in the existence statement.

In particular, at every site, for the same kicks and limiting convention,
\[
  1-{\cal M}_i(g)=\frac{g^2}{4}
    \sum_{a,b=\pm1}\frac{1}{\sin^2(h_i+a J_{i-1}+b J_i)}
                              +O_{\omega,i}(g^4).                   \tag{L23}
\]
For the bond model of (P1) with uniform fields and uniform kick, both the expansion of \(T_i(g)\) to all orders and (L23) still hold, as does the second line of (L21). In that model \(T_i(g)\) denotes the norm limit (P2). The leading coefficient in (L23) has infinite expectation. The sharp **mean** assertion (W7), with leading loss \(\sin g\), follows from the separate argument of RESONANCE and CURVATURE §5. It cannot be inferred by termwise integration of (L23).

## 2. A box estimate with scale-dependent cutoffs — **proved**

We give details about the dependence of the constants in NOTES §2, to get both the averaged interaction estimate and a sufficiently small exceptional set at zero. Write \(t=\log(1/g)\). Take the first dyadic \(R_0\ge\exp(t^{\eta})\), where
\[
 \frac1\chi<\eta<\beta<\sigma<1,\qquad
 0<\zeta<\beta-\eta,\qquad \eta>1/2 .
\]
Here \(\chi>1\) is from MASS, using the parameters of UNIFORM. In the (P1)-only assertion just require \(1/2<\eta<\beta<\sigma<1\). For the analysis on any box of length \(n\le R_0\) use
\[
   w=t^\beta,\qquad \rho=e^{-t+w},\qquad
   \log b=t^\zeta,\qquad
   K=\lceil\log_2 R_0\rceil,\qquad
   \kappa_k=w/3-3k\log b .                                         \tag{L24}
\]
In this section \(b\) is the base of the geometric cutoff in NOTES. In particular \(\kappa_K\ge w/4\) eventually. All probability bounds on a box are conditional on the nonfield data used to select it.

Equations (6)–(15) in NOTES hold with the same absolute constants for these choices. In fact (10) is uniform for \(0<\eta_{I,F}\le1\). The sums in (11) use only the full norm of \(W\) and \(\kappa_k\ge4\log b\) before a step. The cancellation of the factors \(b^{3m}\) and \(b^{4m}\) in (7) is exact. The scalar majorant in (14) has no dependence on the weights. Accordingly, with \(v_k,x_0,W_k\) as in (15),
\[
  v_0\le n g e^{w/3},\quad x_0=C_3v_0/\rho\le e^{-w/2},\quad
  v_k\le(\rho/C_3)x_0^{2^k},\quad |W_k|_{\kappa_k}\le2v_0.
                                                                    \tag{L25}
\]
In particular \(2v_0<\rho/4\) eventually, and the sum of the weighted costs of all the \(A_k\) is \(O(x_0)\). These assertions hold throughout the field cube.

Call the tests (8) through the last step the box test. In (16) take \(l=\lfloor r/8\rfloor,\ r=|I|\). Its required bound holds since \(\kappa_K\gg\log b\), and the derivative estimate is unchanged. For each length the failure probability at one step is at most \(C n\rho q^r\), with \(q=2^{5/4}(1+b)/b^2<1/2\) eventually. Hence
\[
 \begin{split}
 \Pr(\text{box failure}) &\le C(K+1)n\rho\le e^{-t+2w},\\
 \Pr(\text{any failure with }r>t/40)
                           &\le \exp[-c t^{1+\zeta}].               \tag{L26}
 \end{split}
\]
On success there is an exact unitary \(W_B=P_B^* S\) of eigenvectors as in NOTES §2.5. The minimal gap of the last diagonal unitary before the last matching is at least \(\rho b^{-2n}\). From (L25),
\[
   \|V_K\|\le(\rho/C_3)e^{-wR_0/2},\qquad
                    \|S-1\|\le e^{-wR_0/3}                         \tag{L27}
\]
eventually by (19), since \(w\gg\log b\). Choose the diagonal real lift \(d_B\) of the actual matched angles nearest to \(D_K\), entry by entry. Its difference from \(D_K\) is \(\le 2v_K\) by the chord bound. Put \(H_B=W_B d_B W_B^*\). Thus
\[
  \|W_B-1\|\le C e^{-w/2},\qquad
  \|H_B-D_B^0\|\le C n\|W_B-1\|+C v_0=o(1),                       \tag{L28}
\]
where \(D_B^0\) is the bare Hamiltonian on the free interval. Each column has all spin expectations close to its signs, giving the required on-site overlaps in MASS §7.

### 2.1. An averaged bound on the rotations

In (L28) the first moment of the rotation on success satisfies the stronger
\[
      \mathbb E\,{\bf1}_{\rm success}\|W_B-1\|\le g^{1-o(1)} .      \tag{L29}
\]
Here and below \(g^{p-o(1)}\) in an upper bound permits a factor \(\exp(o(t))\) multiplying \(g^p\).

For nonempty \(F\), let \(r(F)\) be the length of its interval hull. At a successful sample the **whole** coefficient at that flip is
\[
 (A_k)_F(s)=\frac{(V_k)_F(s)}
                  {1-\exp[-i\Delta_F D_k(s)]}.                    \tag{L30}
\]
This follows by (9) on the entire matrix. Its numerator has absolute value at most \(\|V_k\|\le v_k\), since it is a matrix entry. For any fixed \(F\) the denominator, minimized over configurations, is at least \(\eta_F=\rho b^{-(2r(F)-|F|)}\) on success by (8) with the hull. Its probability of being \(\le u\), for \(\eta_F\le u\le1\), is at most \(C\exp(C r(F))u\). Indeed truncate as in (16), losing at most \(\eta_F\), and sum the one-field estimate over \(2^{r+2l+2}\) signs. Thus the expectation of the maximum reciprocal times the success indicator is bounded by \(C\exp(Cr(F))(1+\log(1/\eta_F))\), by integrating its tail up to \(1/\eta_F\).

Split \(A_k\) at \(r(F)=M=\lceil 12t/w\rceil\). For shorter hulls including equality the sum of these bounds times \(v_k\) is \(\le v_k\exp(o(t))\), since \(n\le R_0,\ M=O(t^{1-\beta})\), at most \(n 2^r\) flip sets have hull length \(r\), and \(\log(1/\eta_F)\le t+2M\log b\). For longer hulls every term in the decomposition (7) has cost index at least \(M\). Their total norm over all steps is \(\le C e^{-\kappa_K M}x_0\le Cg^3\). Summing, using \(\sum v_k\le2v_0\), (L27) and telescoping the unitaries proves (L29). The expectation of the second error in (L28) on success is therefore also \(\le g^{1-o(1)}\).

## 3. Lifting the phases in the thermodynamic limit — **proved**

Use the components and successful maximal intervals in MASS §§6–7 and UNIFORM §5. Since \(\delta\) is fixed here, take the original marks \(Y(\delta)\) throughout UNIFORM, whose estimates just need a common lower tail and marks independent of \(g\). To fix a measurable choice independent of an auxiliary random variable, **always use offset 1** in the physical gap test of (Z23). Its gap threshold is at most that of every successful offset, and all loss estimates hold for the worst permitted offset. At fixed \(g\) the probability bounds of MASS still apply. The starting scale \(R_0\) need not be constant on a kick bin. The conclusion about eventual success is independent of that starting choice.

Call the maximal intervals of MASS §7.2 leaves and use their assigned scales \(S_B\). Above them use the actual coalescing component partitions, with repeated components allowed. If a component above a leaf at scale \(R>S_B\) contains a second leaf, the latter's assigned scale must be \(<R\). Indeed otherwise it would contain or equal the component by nesting, contradicting disjointness. Every child in this component at \(R/2\) is thus covered by whole leaves with assigned scales \(\le R/2\). In particular there is a well-defined finite construction from the leaves to this parent. All parents so used pass the tests of MASS and have length \(\le R\). Every fixed interval is eventually contained in one such component.

On a leaf at \(R_0\) passing the box test use (L28). On every other leaf use any orthonormal eigenbasis satisfying the label test of MASS §7, with principal angles, so \(\|H_B\|\le\pi\). This convention uses only the gap and determinant tests on the ancestors and the box test at the leaf. Measurability follows from the countable selections by length, spectral separation, overlap and box tests. For example sort simple roots by principal angle, project the first nonorthogonal coordinate to fix the phases, and try permutations in a predetermined order where a labeling is required. At finite levels with (L28) use the phases prescribed there.

Given a parent \(B\) above the leaves at scale \(R\), write \(H^0=\sum H_C\) on its immediate children. In this paragraph the superscript 0 refers to the child product. Put \(W^0=\bigotimes W_C\). Pair the eigenvectors of the parent with columns of \(W^0\) as in (W14), with overlap real nonnegative, giving \(W_B\). Lift each angle to the nearest representative to the assigned sum of old angles. If \(\Delta_R=C R e^{-y_R}\) bounds the period change, the lift differs from that sum by at most \(2\Delta_R\). Consequently
\[
 \begin{split}
     H_B&=W_B W^{0*}H^0 W^0 W_B^*+W_B d'_B W_B^*,\\
     \|d'_B\|&\le 2\Delta_R,\qquad
     \|H_B-H^0\|\le 2\Delta_R+2\|H^0\|\|W_B-W^0\|
                                          \le e^{-y_R/3}.          \tag{L31}
 \end{split}
\]
Here \(d'_B\) is diagonal. In the last bound \(\|H^0\|\le C|B|\) by the bound on the leaf lifts and summing the shifts over the tree, using at most \(|B|\) nodes at each scale. The basis cost is at most \(C 2^{R/2}\Delta_R/\xi_R\) as in (A47). The required inequalities hold for all \(R>R_0\) after decreasing \(g_*\). The argument applies even at a single child with no change, in which case the last difference is zero.

This direct prescription of column phases gives both basis limits as in (W15). At each site the assignments have positive overlap at the leaf with a margin larger than the cost of every later matching combined. On inputs in a fixed \(I\), at large \(R\) both directions use only the successful components containing \(I\), and later errors are summable as in MASS. Thus the full conclusions at fixed \(g\) on the abelian diagonal algebra and the projection apply to these bases. For \(Q_i=\mathcal W_g(Z_i)\) one could prefer other successful assignments on leaves where the box test fails. Nothing in (L20) requires their closeness to \(Z_i\).

### 3.1. The physical interaction and its group

On a leaf with (L28) enter the bare terms within it and \(H_B-D_B^0\) on the whole leaf. On all other leaves enter \(H_B\) on the leaf. On parents enter the physical difference \(H_B-H^0\) of (L31) on the parent. Add terms if their indicated intervals coincide. The leaf bound in (L28), the disjointness at each scale, and summability in (L31) prove the uniform bound of (L20). Summation of (L31) gives the asserted tail of the remainder. For instance \(y_R=\exp[(\log(R+2))^{k_1}]\) increases at least geometrically under doubling for large \(R\). The leaf-size tail at one site follows from (A50).

The finite interaction sums inside a used component, through its assigned scale, telescope to \(H_B\). Any later nonzero difference meeting this component is on a strictly larger ancestor. Thus, once \(O\) is in this component, the evolution \(e^{is H_B}Oe^{-is H_B}\) differs from that for the interaction restricted to **any** larger volume containing \(B\) by at most
\[
                      2|s|\,\|O\|\sum_{R'>R} e^{-y_{R'}/3}.         \tag{L32}
\]
Here \(R\) is the scale used at \(B\), including the case of a leaf. To see this, delete all later ancestors crossing out of \(B\), using the integral difference formula for the two unitary groups. At most one such interval occurs at each scale. The remaining Hamiltonian splits over \(B\) and its complement. There is no smallness assumption on the sum in the exterior.

Equation (L32) proves norm convergence locally uniformly on bounded \(s\)-intervals. Extension by isometry from local inputs gives strong continuity, the group property and inverses by taking limits of compositions. For local \(O\) the finite commutator series defining its first generator converges absolutely by (L20)'s uniform bound. Integrate the finite first derivative and pass to the limit on this converging sequence of commutators to get the asserted generator in (L20). At \(s=1\) the finite component dynamics is exactly that of its free Floquet period, so the limit is the true physical step. Every \(Q_i\) is fixed for every real \(s\), since its matching approximants are diagonal for the corresponding lifts. Hence the fixed algebra at the stroboscopic time, generated by the \(Q_i\), is pointwise fixed throughout, giving equality of fixed algebras. Equivalently, for the Heisenberg evolution \(\alpha^{\rm drive}_s\) of the original periodic drive the maps \(\alpha^H_{-s}\circ\alpha^{\rm drive}_s\) are periodic. Use \(\alpha^{\rm drive}_{s+1}=\alpha_g\circ\alpha^{\rm drive}_s\).

### 3.2. Expected size of the change

Fix \(i\). For an initial-scale leaf the expectation of the norm error on box success is bounded by (L28)–(L29) applied to the component of \(i\), with factor \((1+R_0)^q=\exp(o(t))\) allowed. The conditional estimate is applied **before** restricting to the event of selection as a leaf. For an initial-scale failure of the box test the principal lift costs \(\le\pi\), the missing internal bare terms have bounded per-site norms, and (L26) with the same weight suffices. For a later leaf the cost with weight, including internal bare terms, is bounded by \(C(1+S_B)^q\). The probability that \(i\) belongs to such a leaf at scale \(S>R_0\) is bounded by \(C S\exp[-c(\log (S/2))^\chi]\) by (A50). The weighted sum over dyadic \(S\) is at most \(C_q\exp[-c' t^{\eta\chi}]\), smaller than every power of \(g\). Each missing bare bond between leaves was cut at \(R_0\), and has norm at most \(2e^{-y_{2R_0}}\). Finally the weighted sum of all (L31) is smaller than every power of \(g\) by the same summation as in (L32). This proves the first line of (L20).

For the estimate on \(T_i-Z_i\), the pinching at a leaf with (L28) costs at most \(4\|W_B-1\|\) by inserting and removing both conjugations around diagonal deletion. Later matching errors are smaller than every power of \(g\) by (A47). On the remaining events use the trivial bound 2. For (P1) one only needs the initial component of \(i\) and (P11)–(P12) for the later comparisons. The length and comparison failures there are bounded by \(C\exp[-c R_0^{\theta}]\) with the \(\theta>0\) of CURVATURE, and the summed errors are again smaller than every power of \(g\). This proves the upper bound in (L21) in both cases.

## 4. Near zero on one sample — **proved**

Here is the exceptional-set estimate. At the tagged sites \(|i|\le R_0\) require initial scale leaves, the box tests there and the later good comparisons. For (P1) require the length, comparison, simplicity and initial box tests, without leaves. Simplicity in (P1) can be required at every scale, including the direct comparison products, at a cost of zero probability at fixed parameters. We also discard failure of the almost sure fixed-parameter global conclusions used above, using their measurable success events.

Separate these requirements into the following events.
1. In \([-3R_0,3R_0]\) require, for every flip set of hull length \(r\le t/40\) in a free box of length \(\le R_0\) there, and all spin signs, that the **bare** chord exceeds \(4\rho\). A one-field estimate as in NOTES §2 costs at most \(C R_0^3 4^{t/40+2}\rho\), allowing for all boxes and hull positions. This is summable even when requiring the event throughout the bin \(l\le t\le l+1\) by taking the largest bounds for \(R_0,r,\rho\) in the bin. Thus almost surely it holds for all sufficiently small kicks. On this event (L25) implies that there are no failures of (8) for \(r\le t/40\).
2. Also require for all the same locations that the bare chord exceeds \(2e^{-t^\sigma}\) for every flip set of hull length \(\le t^{1-\beta}\log(t+2)\). Its failure probability over the bin is bounded by
\[
           C\exp[O(l^\eta+l^{1-\beta}\log(l+2))-l^\sigma] ,
\]
again summable. These bounds use only the two values of the neighboring signs beyond the hull on each side, with an absent spin simply omitted. For any fixed support and all sufficiently small \(g\), that support and any fixed finite enlargement lie in one initial component, since the heights at each fixed edge are finite.
3. The remaining failures have probability \(\le C e^{-c t^{1+\epsilon_0}}\) at fixed \(g\), for some \(\epsilon_0>0\). Use (L26) for the longer hulls and (A50) for the later leaves, or the comparison and length tails of CURVATURE. The cost of the union over the site window is \(\le 3R_0\) as a factor. Here \(\eta\chi>1\) in the full proof and \(\zeta>0\). The global exceptional events of probability zero add nothing.

The first two exclusions have a sample-dependent onset, uniform in each bin as shown. For the third, integrate the failure indicator over \(g\) in each bin and apply Markov's inequality. Almost surely the length of excluded kicks in the bin is at most \(\exp[-c l^{1+\epsilon_0}/2]\) eventually, by summability. Sum over bins, decreasing \(\epsilon_0\) to any fixed \(\epsilon\) strictly between zero and \(\epsilon_0\). This gives (L22). For any sequence in the theorem, the probabilities in item 3 are summable along the sequence and items 1 and 2 hold eventually as well. The estimates at fixed \(g\) also give the probability version. In that version, containment of a fixed finite enlargement has probability tending to one by almost sure eventual containment.

## 5. Local coefficients to arbitrary order — **proved**

Work on the box successes just described. A coefficient of order at most \(m\) in the following argument may be computed by arithmetic in powers of \(g\) modulo \(g^{m+1}\). The prescription contains no cutoff. Start with \(D_0=D_B^0,\ V_0=g\sum X_i\), solve (L30) formally with zero diagonal part, and use (12) of NOTES to update. Use formal exponentials and the series of the logarithm at 1. Each quotient in (L30) uses a nonzero constant denominator for the nonempty flip, almost surely by the one-field argument on the countably many finite intervals. Each step doubles the minimum degree of \(V_k\), by the cancellation of all pure \(A_k\) terms and all constant and linear terms in the update. The prescription thus stops at a fixed step depending only on \(m\). Use the products \(P_B\) in NOTES §2.5 through those steps without the final \(S\), obtaining the formal basis \(P_B^*\) and the formal lift \(P_B^* D_k P_B\). For adjoints in power series \(g\) is real.

### 5.1. Locality of the coefficients

Every coefficient of any fixed degree in \(V_k,A_k,D_k-D_0\) is a sum of terms of bounded range for the finitely many steps needed at that degree. Each term depends only on the disorder on a bounded enlargement of its support. These bounds depend on the degree. To see this inductively, products in the logarithm involve at most the degree many inputs of positive degree. Mark their support terms separately as in NOTES §2.3. A monomial vanishes when the supports of the marked terms split into two disjoint noninteracting sets, by factorization into commuting products and additivity of the formal logarithm. Each resulting connected list has bounded hull. Restricting to a flip coefficient or a diagonal keeps the same support. In (L30) the bare difference involves only the flipped sites and their neighbors. Each nonconstant factor in the expansion of the denominator comes from a diagonal correction whose support meets the flip set, since otherwise it gives zero in the difference. At most the degree many such factors occur. This proves both assertions by induction, starting with single-site flips.

Conjugation of a local observable uses nested commutators, so only bounded neighborhoods of its support enter at fixed degree. The same calculation for the formal Hamiltonian gives bounded-range interactions at each order by starting the nested commutators at its individual diagonal terms. In the commutator with a fixed input only terms reaching that input contribute. The two maps for the basis on observables, the generator and the pinching (composition of the two maps with diagonal deletion between them) thus have coefficients independent of the box once it contains a fixed finite enlargement. This reasoning also bounds the number of term choices on a whole \(n\)-site box by a fixed power of \(n\) at any fixed degree, since the number of factors and the range are bounded. In particular on the events of item 2 of §4, all coefficients used on the whole box have norm \(\le \exp(o(t))\) at fixed degrees. The individual denominators cost at most \(e^{t^\sigma}\) each. The estimate for the basis product itself, before conjugation, allows disconnected terms and still uses only boundedly many factors at fixed degree.

### 5.2. Comparison to the exact matrices

The formal calculation is useful only with a remainder uniform for the growing initial boxes. Fix an integer \(m\ge1\), and split the actual flip matrices at hull length
\[
                      M_m=\lceil 8(m+3)t/w\rceil .
\]
This is eventually within the length in item 2 of §4. All the \(A_k\) terms with longer hulls cost at most \(C e^{-\kappa_K M_m}x_0\le Cg^{2(m+3)}\) in norm summed over \(k\), by (7), (L25) and the cost index. For the remaining \(F\) the exact denominators in (L30) have modulus at least \(e^{-t^\sigma}\) by (L25) and item 2. There are at most \(n 2^{M_m+1}=\exp(o(t))\) such \(F\). This gives
\[
          \|A_k\|\le e^{o(t)}\|V_k\|+C g^{2(m+3)}.                 \tag{L33}
\]
The inequality is for the operator norm of the **whole** matrix. There is one term per flip, with norm the maximum over its input signs. No sum over all exterior signs occurs.

For any fixed number of steps, the errors in \(D_k,V_k,A_k\) from evaluating their degree-\(m\) polynomials are at most \(g^{m+1-o(1)}\). Here is an induction. The initial assertion for \(D_0,V_0\) is exact. By §5.1 the polynomial \(A_k\) has no entries of hull length \(>M_m\) eventually. On the remaining flips, changing the actual \(D_k,V_k\) to the polynomial values changes the quotient by at most \(e^{o(t)}\) times the input error, since the denominators are \(\ge e^{-t^\sigma}/2\) in modulus also at the polynomial values. The scalar remainder of the formal quotient is at most \(g^{m+1-o(1)}\) uniformly in its entries. Indeed the nonconstant polynomial in the exponent is \(O(g e^{o(t)})\), so truncate the exponential and the geometric series around the nonzero constant denominator at degree \(m\), with inverse costs \(e^{O_m(t^\sigma)}\). Discarding the finitely many products of total degree \(>m\) in the result obeys the same bound. Sum over the short flips as for (L33) and use the long-hull bound on the remainder. This proves the assertion for \(A_k\). The update (12) now preserves the error by the norm-convergent matrix series at zero for its inputs, all of size \(O(g e^{o(t)})\) except the diagonal added in \(D_{k+1}\). More explicitly, exponential and logarithm on the small balls here are uniformly Lipschitz by telescoping powers, their degree tails are \(O_m((g e^{o(t)})^{m+1})\), and diagonal deletion is contractive. This completes the induction.

Once \(2^k>m\), this gives \(\|V_k\|\le g^{m+1-o(1)}\). For all remaining steps use
\[
 \|V_{j+1}\|\le C\|V_j\|(\|A_j\|+\|V_j\|)
\]
by the same norm majorant as (14). The second factor with its constant is \(<1/2\) eventually by (L25). Therefore the remaining diagonal shifts cost \(g^{m+1-o(1)}\), and the rotations do too by (L33), since \(K=O(t^\eta)\). The final corrections (L27) are smaller than every power. The product estimate and \(\|D_B^0\|\le C n=\exp(o(t))\) give this same remainder for the lift and both basis maps, and contractivity gives it for the pinching. One may either multiply their degree-\(m\) polynomials and discard higher orders, or expand the finitely many factors directly, using §5.1.

On a fixed support the passage beyond the initial component costs less than every power by (L31), (A47), and for the spin-only case by (P12). The locality argument of §5.1 makes the coefficients on this support ultimately constant as the free box grows. Applying the result at degree \(m+1\) absorbs the \(e^{o(t)}\) loss at degree \(m\), because the coefficient of degree \(m+1\) is eventually a fixed local map. Intersect over the countably many supports and degrees. This proves the expansions in Theorem L22, with finite-dimensional norm equivalence or direct uniformity on each local unit ball. In the probability version each fixed finite collection of these local coefficients is bounded in probability since it is almost surely finite.

## 6. The first coefficients and the cost of the branches — **proved**

On a finite box let \(\Delta_i=D_B^0(s)-D_B^0(s^i)\). At an interior site it equals \(2s_i(h_i+J_{i-1}s_{i-1}+J_i s_{i+1})\). Write the first homological rotation as \(g A\), so that
\[
       A_{s,s^j}=\frac1{1-e^{-i\Delta_j}},\qquad
       (H_1)_{s,s^j}=\frac{i\Delta_j}{1-e^{-i\Delta_j}} .           \tag{L34}
\]
No other entries occur at first order. Indeed the first basis term is \(-ig A\), the diagonal has no linear correction and \(H_1=-i[A,D_B^0]\). The linear coefficient in \(T_i\) is \(-i[A,Z_i]\), since the first-order change under the inner conjugation in the pinching has zero diagonal. Thus only the flip at \(i\) contributes. The memory loss is \(\|T_i-Z_i\|_{2,\tau}^2\) by the orthogonal projection formula of NOTES §1. The squared tracial norm of the linear coefficient is the average of \(4/|1-e^{-i\Delta_i}|^2\) over the signs. This gives (L23). The cubic coefficient vanishes. In the formal equations changing \(g\) to \(-g\) amounts to conjugating all the matrices by the product of the \(Z_j\) in the box, which leaves the scalar formula unchanged. Every odd coefficient therefore vanishes.

To prove the lower bounds (L21) we give a fixed-\(g\) error estimate. In the use of (L33) with \(m=2\) require bare chords on its short hulls at least \(2g^{.1}\). Failure costs \(g^{.1-o(1)}\) by the same one-field union as in item 2 of §4. The other costs in (L26), (A50), or (P11)–(P12), are smaller. On success \(\|A_0\|\le g^{.9-o(1)}\) since \(A_0=gA\), and \(\|V_1\|\le g^{1.9-o(1)}\) by the norm majorant. The sum of \(\|V_k\|\) from \(k=1\) is at most \(2\|V_1\|\) as above. Replace the short-inverse cost in (L33) by \(g^{-.1}\exp(o(t))\) to bound the sum of the later rotations by \(g^{1.8-o(1)}\). Consequently the linear formulas for \(T_i\) and the generator on \(Z_i\) have errors at most \(g^{1.8-o(1)}\), by expanding the first conjugation, using \(\|D_B^0\|\le C n\), and noting \(PV_0=0\). For initial components of one or two sites the formula uses the actual neighbor terms present. Restoring an omitted neighbor of the tagged site changes the first coefficients by a negligible amount. In detail its coupling is at most \(2e^{-y_{2R_0}}\), or \(C e^{-(2R_0)^b}\) for the cuts of CURVATURE, where \(b>1\) now denotes its cut exponent. The denominators are at least \(2g^{.1}\) before this change and at least \(g^{.1}\) after, so the error is bounded by \(C g^{-.2}\) times the omitted strength. In the (P1) case only the spin formula is used.

Condition on the bonds. Choose the two neighbor signs so their field shift \(u\) is nonnegative. For (A30) we may take \(u=|J_{i-1}-J_i|\le 2\). On the event \(h_i+u=\pi-v\), \(g^{.05}\le v\le1/2\), the two linear coefficients in (L21) have operator norms at least \(c/v\) by taking the indicated matrix entry in (L34) and its commutator. The whole interval for \(h_i\) is in \([-\pi,\pi]\). For general bounded bonds use reduction modulo \(\pi\) in the spin estimate. The density of the uniform field supplies a constant multiple of \(dv\). Integration of \(cg/v\) gives the claimed lower bounds after subtracting at most \(C g^{.95}g^{.1-o(1)}\) for discarded samples and \(g^{1.8-o(1)}\) for the error. This subtraction uses the specified lower function capped at \(C g^{.95}\) and requires no conditional independence of discarded samples. This proves (L21). The companion [OPTIMAL](OPTIMAL.md) sharpens the assertion about \(\|T_i(g)-Z_i\|\) to an asymptotic equivalent in expectation for the law (A30). In particular the upper bound in (L20) cannot be replaced by \(O(g)\) for this choice, by the commutator bound \(2w_{i,0}(\Phi^g-\Phi^0)\).

**Numerical.** The tree test in verify_logarithm.py checks lifted angles outside the first phase zone, transport of the old Hamiltonian, the difference and flow bounds, and exponentiation. An independent matrix-series computation of (9), (12) and (L30) tests the order doubling, locality at first order, the fourth-order remainders for the lift, conserved spin and projection, and (L23), (L34). The same script tests scale inequalities on logarithmic axes and the reciprocal estimates. The small-box estimates also use the checks in verify_kam.py. The saved outputs have no role in proving convergence.

**Scope.** An asymptotic series on the complement of (L22)'s small-length set is weaker than analyticity at \(g=0\). The choice of branches on failed leaves is part of the result. The construction concerns the original step at the end of a period. It allows nontrivial periodic evolution within the period, and neither the generator nor its lifts have been asserted to be unique.
