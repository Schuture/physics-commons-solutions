This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

BMW’s $-1.33(19)\times10^{-11}$ is the only continuum-extrapolated input here for the leading disconnected shift, and this partial result leaves the sign discrepancy and the physical continuum, infinite-volume value open.

1. I corrected the classification in `issue.md`, `README.md`, `result.json` and `solution.md` (Executive Summary item 5 and Sections 2, 4.4 and 6.1). Mainz 2019, Sec. IV.4.3, fits the difference with and without disconnected diagrams as a function of $m_K^2-m_\pi^2$. Its mass fit gives $-1.0(3)\times10^{-11}$. Mainz assigns 50% uncertainty because the data do not support a precise continuum extrapolation of this term, giving $-1.0(5)\times10^{-11}$. BMW linearizes the pole integral and extrapolates in $a^2$. The illustrative mean $-1.29(18)\times10^{-11}$ ($\chi^2/\mathrm{dof}=0.38/1$) combines one continuum-extrapolated and one non-extrapolated input. Sections 4.1–4.2 also show how the finite change differs from the requested derivative by the quadratic term.

2. I limited the conclusions to the stated checks (Executive Summary items 1–2 and Sections 1, 2 and 6.2). The 24ID imaginary decay-amplitude ratio $-2.88(1.43)\%$ is only $2.02\sigma$ from zero. The 24D on-shell form-factor ratio $+1.45(25)\%$ is a different observable. Their nominal $2.99\sigma$ separation assumes zero covariance and leaves kinematic, pion-mass and lattice-spacing effects open. I withdrew the ETMC rows based on reused neutral traces. In `verify_wick_signs.py` a separate calculation now contracts charged operators using explicit flavor matrices and both current positions. The maximum relative difference across 24 component comparisons was $3.1\times10^{-15}$ on the toy Wilson lattice. This tests the stated isospin identity only. It does not verify ETMC’s implementation.

3. I reran `verify_pheno_and_systematics.py` and updated `pheno_and_systematics.json`, Executive Summary item 4 and Section 5.2. Every $C_7$ prediction and its error now use 135 MeV. Table I of arXiv:2608.31024 already uses the rescaled insertion. The Lin total prediction is $+2.12(20)\%$ versus the reconstructed 24D isospin-symmetric sum $+0.22(26)\%$, a nominal $5.79\sigma$ tension. The conditional connected and disconnected predictions are $+0.94(17)\%$ and $+1.18(11)\%$ ($+2.48\sigma$ and $+5.82\sigma$). The Mainz total gives $-0.25(28)\%$ ($-1.23\sigma$). The raw 24D form-factor ratio is separate from these slope predictions. The comparisons neglect correlations and additional systematic uncertainties.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck
