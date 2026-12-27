This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

The revised result is restricted to $t=1$ and gives conditional anisotropic estimates, a spectral gap assuming ordinary mixing, and projective contraction for nearby blocks under additional uniform assumptions.

1. I withdraw the billiard estimates for $1<t\le2$, the perturbative spectral interval and the associated measures. As you point out, the invariant stable Jacobian and the Jacobian on a cone-stable test graph need not agree. Section 2 of `solution.md` gives the actual factor in (2.2) and illustrates the discrepancy on a tilted graph. The multiplier bounds and preservation of the completion needed for a nonconstant weight were not established. Theorem 5.4 and §6 now treat only the unweighted operator, including the extension from smooth inputs and identification of its powers. I removed the perturbation argument and revised `issue.md`, `README.md`, `result.json` and the open questions in §10.

2. I withdraw the sufficiency claim for the original (G2) and (G3). Section 4 now uses a fixed finite cover of base balls and explicit assumptions (A) and (G3+). They include distortion, weighted cell perimeters, extensions with controlled overlap, and matched and unmatched estimates before cutting by $D$. I have not established these hypotheses for a billiard table.

   Section 5.3 proves the additional bound for $E_j=A_j\cap F_j^{-1}D$. In normalized units,
   $$
   \sum_j w_j P(E_j)\le\sum_j w_j P(A_j)+C_*\ell_n P(D).
   $$
   Here $w_j$ bounds the leaf Jacobian and $\ell_n$ bounds the branch Lipschitz constants. Change of variables and disjoint target images charge the new boundary only once. Step (1a), equation (6.4), bisects each resulting set by perimeter without enumerating its components. Section 5.2 also shows how to pass from open to measurable test sets.

   In (1c) the two pulled-back domains can differ. Equation (5.7) bounds their summed weighted symmetric difference using smoothing and both image measures. Equations (6.6)–(6.10) compare the common parts with identical cuts. The differences and unmatched pieces cost $O(\varepsilon^{\xi(1/p-\beta)})$ times the strong stable norm. For the example in (4.1) the exponent is $1/25$, enough for $\gamma=1/25$. The slice multiplier is used only on full-ball cells in (1b). Sections 7–8 replace the box-mixing assumption with uniform estimates for mixed blocks and continuity near a mixing reference with a shared invariant probability. The cone now includes that mass in its normalization.

   For the fold in Example 3.5, §5.3 gives the summed bound $8+4\operatorname{Per}(D)$ over all layers. For the shrinking squares, `verify_estimates.py` gives a weighted perimeter ratio of $7/8$ and a weighted mismatch area of half the displacement times the target perimeter for 1, 8, 32 and 128 components. A fresh run reproduced the original data byte for byte and all four tables in §9. These checks illustrate the estimates without certifying the hypotheses.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck
