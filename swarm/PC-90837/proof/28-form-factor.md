# XXVIII. A local matrix element and a low-temperature estimate

**Proved.** To make the error bound in (XXVII.2) independent of an unknown onset scale, we give two estimates at each finite size. The first quantitatively controls the triplet weight in the local correlation of [W, Corollary 2]. The second uses the reflection with fields from XIII in the partition function.

## XXVIII.1 The local weight

With \(b=2S\), let \(\Omega\) be a normalized ground state, \(G\) a normalized lowest vector at magnetization \(-1\). Then
\[
               |\langle G,S^-_x\Omega\rangle|\ge1/n
                         \quad(0\le x<n).                    \tag{XXVIII.1}
\]
Write \(F,G\) for the real positive normalized strand vectors for these states in the signed basis, with down-strand variables as in XXI.1. That argument proves \(G+sF\) is stable in all variables including \(s\). Indeed \(G/F\) has strictly positive imaginary part at strictly upper arguments. Normalizing either vector by a positive scalar does not affect stability.

For a set \(A\) of \(nb/2\) strands and \(B'\) of \(nb/2+1\) strands we use
\[
 \sqrt{F_A G_{B'}}\ \le\ \sum_{i\in B'\setminus A}
                 \sqrt{F_{B'-i}G_{A+i}} .                     \tag{XXVIII.2}
\]
This is [A, Lemma 26, (3)] for the coefficients of \(G+sF\), exchanging the variable \(s\). Here is a short verification. Extract the intersection monomial and set variables outside the union to zero. Put \(t\) on \(A\setminus B'\) and arbitrary \(c_i>0\) on \(B'\setminus A\). The resulting ratio \(G(t)/F(t)\) of the specialized polynomials is nondecreasing on \(t>0\). Stability gives a ratio in the closed upper half-plane at upper \(t\), since its negative cannot be a zero in the \(s\) upper half-plane and its denominator is stable. At a positive real argument the derivative is therefore nonnegative by approaching from above. The values at 0 and infinity, from the extreme coefficients, give
\[
     \frac{G_{B'}}{\sum_{i\in B'\setminus A} F_{B'-i}/c_i}
         \le \frac{\sum_{i\in B'\setminus A}G_{A+i}c_i}{F_A}.
\]
This also holds by equality if \(A\subset B'\). Taking \(c_i=\sqrt{F_{B'-i}/G_{A+i}}\) proves (XXVIII.2).

Apply Cauchy–Schwarz to the sum with at most \(nb\) terms, square (XXVIII.2), multiply by \(F_A G_{B'}\), and sum over both sets. We get
\[
  1\le nb\sum_i w_i^2,\qquad w_i=\sum_{A:\,i\notin A}F_A G_{A+i}.
\]
All \(w_i\) agree. The normalized signed vectors in each slice are invariant under translations and site symmetrization by uniqueness and positivity, since the sign change under translation is constant in a slice. Thus \(w_i\ge1/(nb)\). The physical lowering at site \(x\) is a sum of \(b\) such elementary moves with the same sign, proving (XXVIII.1). With the choice \(X=S_x^x/S\), where the superscript denotes the first spin component, it follows that
\[
 (bn)^{-2} e^{-r\gamma_n}\le C_0(n;r)\le e^{-r\gamma_n}
                        \qquad (r\ge0).                       \tag{XXVIII.3}
\]
Use the spectral expansion as in XVII.1, retaining just \(G\) below. Here \(2S=b\) in the transverse matrix element. One can equivalently use any Cartesian component by isotropy.

## XXVIII.2 Gaussian domination of the charge

For every real \(h\), \(t>0\) we have
\[
 \frac{\operatorname{Tr}\exp[-t(H_n-h\sum S^z_x)]}{Z(n,t)}
                              \le e^{nt h^2/8}.              \tag{XXVIII.4}
\]
Use the bond fields \(b_i\) of XIII.1, including \(b_i^2/2\), and maximize the heat trace over the fields. It is continuous and tends to zero at infinity by the quadratic term. Take a maximizer with fewest nonzero fields. Cut at any nonzero field and its opposite bond and identify the two halves by the time-reversed reflection as in XIII.1. For a cut edge the Hamiltonian plus \(S(S+1)\) on this edge is
\[
        \tfrac12\sum_a(L_a\otimes1-1\otimes\bar R_a)^2 ,
 \qquad L_a=S^a-b_i 1_{a=z}/2,\quad R_a=S^a+b_i 1_{a=z}/2 .
\]
Here \(S^a\) denotes the component at the retained endpoint in the half-space coordinates and the scalar acts times identity. Include the unmixed squares in the respective half Hamiltonians and split constants equally. Thus the full operator has form \(U\otimes1+1\otimes\bar V-\sum_j L_j\otimes\bar R_j\), with \(j\) now including the cut and component.

Its heat trace squared is at most the product of the two heat traces obtained by using just the left data \(U,L_j\) or just the right data \(V,R_j\) in both slots. Indeed expand in the mixed terms in an ordered integral. A list \(j_1,\ldots,j_k\) with intervals \(t_0,\ldots,t_k\ge0\) totaling \(t\) contributes the product of
\(\operatorname{Tr}(e^{-t_0 U} L_{j_1}e^{-t_1 U}\cdots L_{j_k}e^{-t_k U})\)
and the conjugate of its right analogue. This follows by iterating the integral equation for the exponential in the perturbation, whose remainder tends to zero in norm by the factor \(t^k/k!\) at fixed size and parameters. Apply Cauchy–Schwarz to the series of integrals. In each reflected operator the scalar shifts cancel in the differences on both cut edges and internal fields are copied with sign reversed. As in XIII.1 both traces must maximize, contradicting the decrease of the mean field count. The maximum is therefore attained at zero. Taking every bond field \(h/2\) gives (XXVIII.4).

At charge \(j\in\mathbb Z\) the share of the heat trace is at most \(e^{-2t j^2/n}\), by keeping this sector in (XXVIII.4) and taking \(h=4j/n\). Thus with \(a=2 e^{-2t/n}/(1-e^{-2t/n})\),
\[
   1-\frac{1}{R_n(t)}\le a+6nb\, a^{1/4},\qquad
                   R_n(t)=e^{tE_0(n)}Z(n,t).                \tag{XXVIII.5}
\]
Indeed the total off-centre share is at most \(a\), and (XXV.1) applies to the signed stranded heat with \(nb\) bits at middle occupation by XIII.1. In particular for \(b\le n,\ t\ge50 n\log n\), (XXVIII.5) gives \(R_n(t)\le2\) since \(a\le4 n^{-100}\). This estimate is uniform even when the spacing is only of order \(1/n\).

The tests in `diagnostics/formfactor_checks.py` check the exchange and local matrix elements, the reflection inequality and the moment bound.
