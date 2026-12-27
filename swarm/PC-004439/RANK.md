# No finite linear cancellation of memories

**Proved.** Strict positivity at each site can be strengthened to positive definiteness on every finite set of longitudinal spin probes. The coefficients of a linear combination may even be chosen after seeing the disorder. I also prove positive density of independent conserved involutions under (P1) in the original model without a small-kick limit.

## 1. Results — **proved**

Under Theorem P or W, almost surely for every nonzero finitely supported complex vector \(a\), and \(O=\sum_j a_j Z_j\),
\[
 \lim_{N\to\infty}\frac1N\sum_{l<N}
                 \tau(O^* \alpha_{\rm dyn}^{\,l}(O))
                  =\left\|\sum_j a_j T_j\right\|_{2,\tau}^{\,2}>0. \tag{M1}
\]
The same holds in the pulse extension under (U2)–(U4) with (P1) or (W1), and also under the weaker tails in PULSES §6. In particular there is one invariant quasi-local observable per site, all commuting and linearly independent. No uniform positive lower bound on the smallest eigenvalue of the memory matrix as the number of sites grows is claimed.

In the original bond version with iid pairs \((A_e,J_e)\), absolutely continuous \(J_e\) and deterministic kicks, one can take
\[
                  O=\sum_j a_j Z_j+\sum_e b_e Z_{e_-}Z_{e_+}       \tag{M2}
\]
with any nonzero finite coefficient vector, using the corresponding norm time averages on the right of (M1). Here \(e_-,e_+\) are the two endpoints. In particular this holds for the open family in (Z1) of PARAMETERS. The additional time averages commute with one another and the \(T_j\)'s and have operator-norm tails \(\le C e^{-c r^b}\) outside distance \(r\) for all sufficiently large \(r\) almost surely, with \(b\) as in CURVATURE. For this last tail claim use (P1) with the original power \(\alpha<1\), which also follows from (W1).

In either original version of Theorem P, even at arbitrary fixed \(g_{\max}<\pi/2\), there is a set of **positive lower density** on which one can take independent conserved Hermitian involutions \(S_j\) with \(\tau(S_j Z_j)\ge c_*>0\). Here independence has the product trace meaning of (P4). There is a single automorphism taking \(Z_j\) to \(S_j\) on this set, with both conjugations having tails \(C|I|\|O\|e^{-c r^b}\) on local observables on \(I\) for all \(r\) beyond a fixed deterministic radius. Section 4 gives the condition for this conclusion also with additional pulses. The sharper near-one density and near-polarization statements (P3)–(P4) still use small kicks.

## 2. A finite-dimensional test on a whole space of probes — **proved**

Let \(B\) be a finite interval of \(n\) spins containing a fixed finite set of \(m\) sites \(I\), not necessarily an interval. In the site version we use one fixed sector of the external walls. Write \(D=2^n\), \(L=2^m\), and \(U\) for the period on \(B\). The following is uniform in \(B\) and the positions. Let \(\mathcal D_I\) be the full \(L\)-dimensional space of diagonal matrices on \(I\), embedded by identities, and let \(\Pi_U\) be time averaging under the finite period. For constants depending on \(m\), the parameter and density bounds, there is \(q_m>0\) with
\[
 \Pr\left\{\inf_{\substack{O\in\mathcal D_I\\\|O\|_{2,\tau}=1}}
                      \|\Pi_U O\|_{2,\tau}\le w\right\}
                         \le C_m^n w^{q_m},\qquad w>0.             \tag{M3}
\]
This statement is finite dimensional. In taking the thermodynamic limit we will apply it to subspaces where there is a separate estimate on convergence of the time averages.

Order the sites with the sites of \(I\) last. The tensor argument (W10) and the order-preserving matrix operation in (U5) work in this order too. For (U5) the terms still have their original spatial intervals. Comparing two spin labels equal off an interval still means comparing their restrictions in the induced ordering. Thus triangular projection on one term preserves its physical support even in this permutation. Write \(E_k\) for the indicator of the \(k\)-th sign string on \(I\) in the chosen order. In the first \(L\) full spin labels the exterior of \(I\) is fixed and each of these strings occurs once.

Let \(e_p(U)\) be the elementary symmetric polynomial of degree \(p\) in the eigenvalues. For \(O\in\mathcal D_I\) define
\[
        F_p(O)=i\frac{d}{ds}e_p(Ue^{-isO})\Big|_{s=0},
          \qquad F=(F_p(E_k))_{1\le p,k\le L}.
\]
By the principal-minor formula, valid in any orthonormal basis, in the spin basis and in an eigenbasis respectively,
\[
\begin{split}
 F_p(O)&=\sum_{|S|=p}\det U_{S,S}\sum_{i\in S} O_{ii},\\
       &=\sum_{|S|=p}\prod_{i\in S}z_i
                           \sum_{i\in S}\langle\psi_i,O\psi_i\rangle .
                                                                    \tag{M4}
\end{split}
\]
For the second identity differentiate the determinant of the selected submatrix at a diagonal unitary, where only diagonal derivatives contribute. This works with any degeneracies. In particular
\[
       |F_p(O)|\le p\binom Dp\sqrt D\,\|\Pi_U O\|_{2,\tau}.        \tag{M5}
\]
Each diagonal expectation is preserved by averaging and bounded by the unnormalized Hilbert–Schmidt norm of the result.

In the first line of (M4) apply the substitution by decreasing powers in WEAK_LINKS §2.1, including the free phases there. The maximum possible weight in row \(p\) comes only from \(S=[1,p]\), and the vector of coefficients at that weight is \(b_p\) times the row \(({\bf 1}_{k\le p})_{k=1}^L\), times a common monomial in the free phases. Here \(b_p\) denotes the leading principal minor including the nonfield diagonal factors. Thus the coefficient at the sum of the maximum row weights in \(\det F\) has modulus \(\prod_{p=1}^L |b_p|\), by the unit triangular determinant. It is a single Fourier monomial in the free phases. This gives a coefficient of modulus at least \(\bar c^{n d}\), \(d=L(L+1)/2\), with \(\bar c=\cos g_{\max}\) in the original model or \(c_0e^{-2h_*}\) in (U5). In the additional-gate version (W19), evaluate the extra angles at zero before taking field coefficients as in WEAK_LINKS §7. The maximum absolute degree of the determinant in any angle is \(\le d\) by (M4) and multilinearity in rows.

The one-angle bound of (W11) with fixed degree \(d\) gives a negative moment at exponent \(1/(4d)\), relative to the indicated nonzero coefficient or evaluation. Indeed the sublevel power is \(1/(2d)\), so integration of the tail after taking the negative \(1/(4d)\) power costs at most a fixed factor \(C_d\). As in (P10) restore one angle at a time, using independence and at most \(C n\) variables, to obtain
\[
               \mathbb E|\det F|^{-1/(4d)}\le C_m^n.
\]
The expectation can be conditional on marks, kicks, bonds, sector and fixed pulse data, leaving the field variables and any (W19) gate angles random. For \(O=\sum_k o_k E_k\) of normalized tracial norm one the vector \(o\) has Euclidean norm \(\sqrt L\). Thus (M5) bounds the least singular value of \(F\) by \(C_m^n \|\Pi_U O\|_{2,\tau}\). The other singular values are at most \(C_m^n\) by the same bound on each entry. Multiply the singular values, minimize over \(O\) and apply the negative moment bound. This proves (M3).

## 3. Passage to the infinite chain — **proved**

Under (P1), the fixed set \(I\) is eventually inside one component at all large dyadic scales, almost surely. All individual \(T_{j,R}\) for \(j\in I\) then use that component. On its length test \(n\le R\), (M3) implies with summable failure probability a lower bound \(e^{-R^b/10}\) on the finite-box ratio for every \(O\in\mathcal D_I\). In the wall version impose this in every boundary sector and average the squared norms over sectors. The diagonal tracial norm on \(I\) is independent of the sector. The test uses the original field law conditional on the component choices.

For \(O=\sum_{j\in I} a_j Z_j\) with \(\sum |a_j|^2=1\), the total further norm change of the mean is at most \(2\sqrt m\,e^{-(2R)^b/10}\) by (P12). For all sufficiently large \(R\) this is less than half the finite lower bound. This proves (M1), simultaneously for all vectors, by a countable intersection over finite \(I\). The same reasoning applies to (W1), which implies (P1). The construction (P11)–(P12) can always be used for the means there.

For the borderline version (U12), the errors at and above scale \(R\) are given by the same construction with \(R^b\) replaced by \(AR\). On the left of (M3) choose \(w=e^{-AR/10}\). Now use only component lengths \(n\le\epsilon_m R\), for \(\epsilon_m>0\) so small that \(\epsilon_m\log C_m<q_m A/20\). The probabilities of violating (M3)'s target on this length event are summable. Almost surely the length event itself occurs infinitely often. Indeed by the missing-cut bound of PULSES §6 with \(\epsilon_m R\) in place of the tested length, the failure probability tends to zero, since \(\epsilon_m R\Pr(A_e\le e^{-2AR})\to\infty\) uniformly in \(e\). For each starting scale, the union of later successes has probability one. The comparison estimates of (P12) already hold from any sufficiently large \(R\) onward by the ordinary length tests. Thus even this subsequence suffices to conclude strict positivity.

To include the bond probes in (M2), the only additional issue is convergence of the means. Fix one bond \(e\). Force it to be present at all scales when defining the components. This does not change any sufficiently large scale almost surely. Their length bound still follows by using the other independent marks. The two periods in a comparison near \(e\) now have the form \(V\exp(-i J_e Z_{e_-}Z_{e_+})\) with \(V\)'s independent of \(J_e\). All restores use other couplings, so the telescoping estimate is independent of this variable. Its law need not have bounded density globally. Condition on the event that its density at the sampled value is at most \(l\), using any fixed integer \(l\) for which this has positive probability. The conditional density is bounded, with a constant depending on \(l\). Since the mark at this one bond is unused, these choices of components and all other data stay independent of the varied angle. Apply (P9)–(P12) under that law. The comparison estimate with the same exponents holds for all sufficiently large \(R\), since the constant is fixed. The union over \(l\) has probability one by absolute continuity. Thus for every fixed edge the means converge in norm with the required tails, and agree with the comparison means using the original components for every sufficiently large scale. The limits commute by simultaneous diagonalization of the approximants at those scales. Apply (M3) on any fixed \(I\) containing the probes, and use Cauchy–Schwarz on the finitely many coefficients in (M2) just as before, since the distinct Pauli strings are orthonormal. This proves the claim.

## 4. A positive density of signs without a weak-kick threshold — **proved**

For the bond version use independent marks of (P1). The following proof also works with (W19), or with (U1)–(U4) under (P1) if the probability of simultaneous cuts on the two edges of a prescribed site at scale \(R\) is bounded below by \(c R^{-C}\) uniformly for large \(R\). The independent-mark channel example of PULSES §1 has this property by requiring small marks on the union of the two finite lists. The site version uses its independent wall marks.

Choose a sufficiently large but fixed dyadic \(R_*\). Start candidates in the bond version at sites isolated by cuts on both sides at \(R_*\). The single-site period is \(V e^{-i h_j Z_j}\), with \(|V_{++}|=|V_{--}|\ge \bar c>0\) by the on-site rotation or (U5). Thus
\[
        |\tau(U Z_j)|= |V_{++}|\,|\sin(h_j-h_*)|
\]
for a shift \(h_*\) determined by the phases of the two diagonal entries, independent of \(h_j\). Except with conditional probability at most \(1/2\), this is at least a fixed \(d_0>0\), by the density and support bounds. Here and below one may choose \(d_0<1/2\). Keep candidates passing this test. A traceless single-spin time mean has eigenvalues \(\pm t_j\) with \(t_j=\|T_{j,R_*}\|_{2,\tau}\ge d_0\) by the trace bound. In the site version start instead at wall sites, where \(T_{j,R_*}=Z_j\) exactly.

The almost sure lower density of the candidates is at least \(c R_*^{-C}\), with constants independent of \(R_*\). Indeed count the isolation or wall events first by finite dependence of the marks. Condition on all nonfield data to count the single-field tests on the selected set, with conditional mean at least half its size and independent tests. In both counts the variance is \(O_{R_*}(N)\) for \(N\) sites so the square-radius summation and interpolation in CURVATURE §5 apply to the lower bound as well.

Require length and comparison success (P11) at every later scale. The excluded set has upper density at most \(C e^{-c R_*^\theta}\) by the same two-family variance argument as (P3), also for finite dependence range of the marks. Choose \(R_*\) large enough for positive remaining density and for \(2e_{2R_*}<d_0/4\). At sites kept through any step the spectrum of \(T_{j,R}\) stays at least \(d_0/2\) from zero. The sign map on Hermitian contractions with this separation has a Lipschitz bound \(C_{d_0}\). Integrate the resolvent on the rectangle with real part from \(d_0/4\) to 2 and imaginary part from \(-1\) to 1 to obtain the positive projection, then use the resolvent identity and a factor of two for the sign.

Initially use individual on-site unitaries from \(Z_j\) to the signs of the candidate means, possible because the two eigenvalues have opposite signs. In the wall version no rotation is needed. At subsequent scales use the simultaneous polar alignment of CURVATURE §6, with cost at most \(C_{d_0} R e_R<1\) by increasing \(R_*\). The convergence and tail proofs there apply verbatim to these later scales. The resulting \(S_j={\rm sgn}\,T_j\) at retained sites have the asserted independence. At the first scale \(\tau({\rm sgn}\,T_{j,R_*}\,Z_j)=t_j\ge d_0\) by the mean projection formula. The sign changes by at most \(2C_{d_0} e_{2R_*}<d_0/2\) on increasing \(R_*\) once more. This proves the claim with \(c_*=d_0/2\).

**Numerical.** verify_rank.py tests (M4) in both bases, the singular-value and determinant lower-bound mechanism, the nonvanishing leading coefficient by Fourier projection, and the single-site sign tests. In its coefficient test it uses the smaller probe space of the \(m\) spins and prefix sizes \(1,2,4,\ldots,2^{m-1}\). The row vectors of cumulative spin labels then have determinant of magnitude \(2^{m(m-1)/2}\) since the last \(k\) columns sum to zero at prefix size \(2^k\) and the others sum to \(2^k\). The argument with the entire diagonal space above includes these probes.

**Unresolved.** The uniform bound (M3) on a fixed local diagonal space does not itself give norm convergence of the time averages for every member of that space under (P1). The proof in §3 uses the generator-specific estimate (P5) for the chosen probes. Complete diagonalization in WEAK_LINKS requires the stronger hypothesis (W1) or its PULSES §6 variant.
