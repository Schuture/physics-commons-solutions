# VII. A block step with two variable affine coefficients

**Proved in VII–X.** The step below is an adaptation of the blocked density method in [C4, §5, Appendices B–D] and [C3, §§3–5]. We give the details of the estimates we need. The differences include complex weights, weaker spatial symmetry, arbitrary analytic scalar histories of Section VI, a finite range polynomial change of Gaussian variables, and a prescribed scalar coupling which is the same in a comparison. A positivity or correlation inequality for a complex Gibbs measure is never assumed.

Use the class of Section IV. In the following statements the fixed caps on the canonical data and on the two-component affine input can be taken as large as desired subject to choosing \(H\) afterwards. The estimates controlling their diagonal linear responses have constants independent of those caps. All position norms include the simultaneous bulk and period conventions of IV.2. Use the order-eight error norm for individual bounds and order seven for differences.

## VII.1 Step lemma

Let \(d_b=b'-b\) be prescribed. Integration against (VI.1) gives an exact representation (IV.7) at the next layer. The new scalar \(v'\) is independent of period. Use \(P\) for the harmonic extension and \(P_4\) for the quartic list. The following are the bounds for sufficiently large \(L\), then \(P_0\) and \(H\).

* The quartic list has the form \(P_4'=T_4 P_4+F_4\), where \(\|T_4\|\le C/L^2\). The map depends on the free data but not on \(b\), \(a\), the error or the covering factor. The source \(F_4\) is bounded by \(C_L\).
* The quadratic output and its affine part have the form
\[
 \begin{split}
 I_2'&=T_2 I_2+F_2(P_4,a,d_b),\\
 a'&=a+\alpha(P_4)-d_b(1,1)+e .
 \end{split}                                                  \tag{VII.1}
\]
Here \(\|T_2\|\le C/L\) on compensated lists. \(F_2,\alpha\) depend also on the free data. They are bounded on bounded sets with constants \(C_L\). The map \(\alpha\) and the triangular maps for the polynomials are independent of the geometric cutoffs and of the precise coupling except for the displayed \(d_b\). All these maps are Lipschitz on bounded sets in the coefficient norms and the one-step free estimates of VI. In particular \(\alpha\) does not depend on \(I_2,a,d_b\).
* The new regular error and the covering factor obey (IV.8) and (IV.9) with the primed scales. The affine error \(e\) tends uniformly to zero as the minimum allowed coupling increases.
* For two ordinary steps with common \(b,b'\) and thresholds, let \(\epsilon_h\) bound the free data differences, including the exponential moments and differences in VI, and put
\[
 u=\|P_{4,2}-P_{4,1}\|_\sigma+\|I_{2,2}-I_{2,1}\|_\sigma+
    |a_2-a_1|+g^{-3}\|f_2-f_1\|_{7,A}
        + w_j^{-1}\|k_2-k_1\|_A+\epsilon_h .
\]
One may use \(\epsilon_h=C_L\rho_0^h\) after \(h\ge1\) steps of the two histories in VI. Then
\[
 \begin{split}
 |e_2-e_1|&\le o_H(1)u,\\
 (g')^{-3}\|f_2'-f_1'\|_{7,A}
   &\le (C/L+o_H(1))g^{-3}\|f_2-f_1\|_{7,A}
                +C_L\,{\rm poly}(R,p)\epsilon_h+o_H(1)u,\\
 w_{j-1}^{-1}\|k_2'-k_1'\|_A&\le o_H(1)u .
 \end{split}                                                  \tag{VII.2}
\]
In the second line the polynomial history loss can be avoided by measuring the isolated error response more sharply. Below we will use the bounded version with a small additional weight depending on the layer if a polynomial loss occurs. For the first rectangular step we need individual bounds and continuity only. The construction of the bulk parameters is continuous along finite runs with fixed \(H_j\), including variations of \(b,b'\) and of the inputs given in V. No sign condition is imposed on \(f\) or the covering weights.

We first establish the exact expansion and its bounds, then specify the maps in VII.1 by Taylor extraction. The symbols \(o_H(1)\) are uniform for \(H_j\ge H\), with \(L\) and the caps fixed. The more precise comparison on histories needed in using (VII.2) is given in X.

## VII.2 Energy rows

In addition to the already truncated \(\ell_s,\ell'_s\), truncate the maps \(\mathcal M,\mathcal N\) of VI to range \(r\) in block units. Denote the truncated maps by \(\mathcal M_s,\mathcal N_s\). The rows \(X_s,X_s'\) are (IV.1) with those truncated lifts. Truncation errors in the identities (VI.6) have row and column sums at most \(C_L e^{-c_L r}\), also with one free difference (times \(\epsilon_h\)). All residuals used below are defined by the actual finite formulas, so have range \(O_L(r)\). Use
\[
 X=X_s q,\quad X'=X_s' V,\quad Y=V-\widehat m,\quad
 \zeta=(\sqrt{c_0}\operatorname{clip}_{t'}d' V,\ m'\ell'_s d' V),
 \quad(\nu,w)=\mathcal M_s\zeta .
\]
The clip retains direction and reduces length to at most the indicated threshold. The notation \(w\) here denotes a shift, not the period. The bounds of VI give
\[
 |\zeta|+|w|\le Ct,\qquad |\nu|\le Ct/L                     \tag{VII.3}
\]
entrywise. The following identity is obtained by expanding the squares, with the edge index understood to include both channels.
\[
 E(q)+\tfrac12\|Y\|^2-E'(V)=\sum F_e+\sum B_Z+\sum C_E+
       \langle w,m-\widehat m\rangle+U+
       \tfrac12\|\mathcal N_s\zeta\|^2+Z_0,                  \tag{VII.4}
\]
where
\[
\begin{split}
 F_e&=S_t(r_e)+\tfrac12 m_e|X_{2,e}|^2-\nu_e\cdot X_e
                                               +\tfrac12|\nu_e|^2,\\
 B_Z&=\tfrac12|Y_Z-w_Z|^2,\\
 C_E&=\zeta_E\cdot X'_E-\tfrac12|\zeta_E|^2
              -S_{t'}(r'_E)-\tfrac12m'_E|X'_{2,E}|^2,\\
 U&=\langle\zeta,\mathcal M_s^*(X,V-Qq)-X'\rangle,\\
 Z_0&=\tfrac12\langle\zeta,(1-\mathcal M_s^*\mathcal M_s-
                              \mathcal N_s^*\mathcal N_s)\zeta\rangle .
\end{split}
\]
In \(U,Z_0\), write one row per left index. Their uniform bounds per row are \(C_L e^{-c_L r}\) by (VI.6), even without small angles. In masks without an outgoing flag we use the smooth extension obtained by replacing \(\zeta\) by \(X'\), \(m'\) by one, and deleting the outgoing direct clipping. These formulas agree on the actual good mask and are used for derivatives on graph domains through \(4t'\). There is no differentiation of a moving outgoing mask.

The following local lower estimates are useful. Insert smooth partition functions \(G_e\) equal to one through \(r_e\le t/4\) and zero from \(t/2\) on. Insert \(G_Z\) with plateaus \(|Y_Z|\le W t\) and \(|Y_Z|\ge2W t\), for a sufficiently large fixed \(W\). They are between zero and one and smooth functions of squared length divided by the squared scale. Expand \(1=G+(1-G)\) for every such position. Call a choice of a complement a primary. Also declare every edge in \(D(V)\) at scale \(t'\) an outgoing primary. The full list before the expansion of the defaults \(G\) is called a pattern. Under a pattern every true bad input edge is a primary. Later we will need the same assertions when only **nearby** defaults are retained.

On edges with both input masks good \(F_e=\tfrac12|X_e-\nu_e|^2\). If \(r_e\ge t/4\) its direct row alone contributes at least \(c t r_e\), also in the clipped case, by (VII.3) and a choice of large \(L\). A deleted second channel can cost at most \(Ct |X_{2,e}|/L\). Summed over deleted rows in a region and allowing their witnesses, one has
\[
 \sum_{e:\,m_e=0}|X_{2,e}|\le C\sum_{f:\,r_f>t}r_f .
 \tag{VII.5}
\]
Indeed the contribution of bad input chords follows by the uniform column bound. The other chords cost at most \(Ct\) per deleted row. For each witness \(f\) with \(r_f>t e^{\operatorname{dist}(e,f)/R_*}\) use \(t<r_f e^{-\operatorname{dist}(e,f)/R_*}\) and sum. All reads stay within the fixed truncation and mask windows. The loss is absorbable in the direct reserve. \(C_E\) is zero on a good edge, and at least \((c_0/2-d_0)t' r'_E\) on a bad one. The term \(B_Z\) gives \(c W^2t^2\) whenever the observation complement is supported, by (VII.3).

For the possibly signed row \(w_Z\cdot(m_Z-\widehat m_Z)\) use the refinement of (VI.2)
\[
 |m_Z-\widehat m_Z|\le C_L t^2+
                  (C/L)\sum_{e\subset Z:\,r_e>t}r_e .        \tag{VII.6}
\]
On a path the good portion has total length at most \(C_Lt\). The square of the chord of its endpoints is at most \(C_Lt^2\) plus four times the sum of the bad chord lengths, by truncating the total chord bound at two. Average the paths as for (VI.2). The last cost is absorbable by choosing \(L\) large. The other is \(C_Lt^3\) after multiplication by \(w\). All these estimates apply on the supports of the corresponding differentiated cutoffs, where the same weak inequalities hold. They hold for both inputs to a comparison, so for the convex interpolation of the real energy sums as well.

## VII.3 Assignment to neighborhoods

We give the details of localization to specify which assertions survive taking subproducts. Use fine distances for the rest of VII, embedding coarse positions at their centers. Rows and tests so far read a neighborhood of radius \(C_L r\). The additional finite matrix polynomials in VIII have range at most \(C_L r^2\). Choose a length \(D=C_L^* R\) such that the joint range of any fixed successive chain of the local operations below, excluding recorded long labels, is below \(D/100\). For use in (IV.11) this length can be taken with **absolute** multiple of \(R\) independent of \(L\). Indeed powers through \(r\) are applied only to the fine operator \(A\) below, of range at most \(2r+O(LM)\), and to matrices of similar range. The constant \(O(LM)\) is less than \(r\) for \(H\) large. The other composite reads are \(O_L(r)\). Thus we fix \(C_L^*\) to be one sufficiently large numerical constant and then increase \(H\). Long products are recorded as successive hops. This separation permits the projection bound of IV.2.

Group primaries into components by intersection of their \(50D\) balls. We refer to the associated union of balls as a core. Freeze the fine spins within \(3D\) of any primary, retaining their original Haar integration. The tags are always independent with their original probabilities. The following choices apply within each core.

1. Rows \(F,B\) at distances \(\le 2.5D\) are left unexpanded. They involve only frozen sites. All \(C_E\) which can be nonzero belong to this collection of near rows. Assign to the core also the mean-normalization, \(\mathcal N_s,U,Z_0\) rows within \(2.5D\). A nonzero \(C_E\) uses the actual outgoing status. If there is no outgoing primary near a row, \(C_E=0\) and the smooth extension is used.
2. All remaining \(F,B\) rows are called selected. They include every row touching a nonfrozen spin. On the pattern, \(F\) there is a full square and \(B\) uses the normalized-mean branch. Use the affine Gaussian calculation of VIII on these rows. The factors arising from selected rows, other local rows, scalar determinants and chart Jacobians within \(8D\) of primaries are compulsory factors of the core. The long determinant paths of VIII are kept separately. Residual Gaussian rows can have either sign and are counted with their small estimates.
3. Every primary complement and every default profile through \(14D\) belongs to the core, as does the angular chart restriction at nonfrozen positions through that distance. Retain the original product of these profiles. Outside, the profiles will be expanded around one, as detailed in VIII–IX. Between \(8D\) and \(14D\) a numerical row can be optional even though its protecting defaults are retained. The mask radius and all local windows fit in the unused margins. Thus conditions for a retained near square or shift use only compulsory profiles. In particular any deleted input channel or bad chord in (VII.5) is within the unexpanded part and has all its witnesses there. An observation primary in that part where the fallback is possible is left measurable.
4. The old covering labels must supply exactly the bad edges among the **input edge primaries**, and no others. Impose this test at those primaries, on frozen spins, as well as the original exclusions. This is exact since all other bad edges are forbidden by the complete product of defaults. An old covering label has a complete record including the inventory tests and touches a core. Old regular terms and any long paths are handled separately, as described below. Every noncore read is given a \(20D\) halo for the location of nearby holes, local statuses, and sector choices. Core eligibility reads lie inside the \(50D\) footprints. A further primary joining that component is excluded by intersection of the footprints. Disjoint components cannot affect each other's tests. These conventions also specify negative tests, for example that no removed column occurs in a finite matrix product.

The distances are fixed geometric choices, independent of the field. The case of no unfrozen spins uses empty Gaussian matrices. Counting positions in the assignments costs \(C_L R^2\) per primary. Equations (VII.3)–(VII.6) give, for the sum of near rows in 1 multiplied by \(b\), the lower bound
\[
                          c_L p^2 n_c                          \tag{VII.7}
\]
on the compulsory profile supports in a core of \(n_c\) primaries. Here \(C_L R^2 b(t^3+e^{-c_L r})=o(1)\). For regions without outgoing flags and the extended output graph, one uses the same bound, enlarging the constants in (VII.3) by a fixed factor because all relevant outgoing chords are \(<4t'\). A core whose only primaries are outgoing ones uses the actual flags. No bound has been asserted for an arbitrary selected subset of near rows. It is the whole compulsory product that has the reserve (VII.7).
