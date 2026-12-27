This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

In the reduced four-point system without $X_0$, no single valid dual functional at finite truncation gives a finite upper bound on $x^2=8\pi GM^2/g_{\rm YM}^2$ for nonempty data when $c_{\rm EFT}/g_{\rm YM}^2$ is independent of $x$.

1. I restricted the Result in `issue.md`, the README, `result.json`, Section 1 and the Corollary in Section 4 of `solution.md`. In gap units the condition holds for coefficients fixed in absolute units at fixed $M,g_{\rm YM}^2$ or in units of $g_{\rm YM}^2$. Fixing $g^{(2)}/(8\pi G)$ is explicitly excluded. It can give $c_{\rm EFT}/g_{\rm YM}^2=A+B x^2$, so knowing only $c_G\ge0$ for the poles leaves the sign of $c_G+B$ undetermined.

   I checked the example in the review. For $SO(32)$ in $D=10$, fixing both $g^{(1)}/g_{\rm YM}^2$ and $g^{(2)}/(8\pi G)$ to heterotic values through order four gives a conditional upper bound. Section 4.1 uses a subset of the $k\ge1$ four-gluon rules, with $k\ge2$ and $k+r\le4$. The displayed integer combination has $c_G=0$, $B<0$ and gives $x^2\le A/(-B)$ with $0.41361044<A/(-B)<0.41361045$, consistent with the reported $0.41$. The rational checks in `fixed_ratio_certificate.py` and `fixed_ratio_certificate.json` cover every allowed spin and all $m^2\ge1$ in gap units. The independent read-only check `audit_fixed_ratio.py` uses only the Python standard library. No optimality is claimed.

2. Section 8, item 4 withdraws the separate sign argument. The inequality $2h_K+h_X\ge0$ does not imply $h_K\ge0$, and starting at $c_G=0$ cannot exclude $c_G<0$.

   Section 4.2 proves a combined sign for the proposed $W_{gh}^o=2h_K+h_X$ and full singlet off-diagonal $S_{12}=-h_X$, assuming unchanged $gg,hh$ diagonals and no extra pole. The color identity gives $h_D=(n_V/2)W_1+W_a+W_{a'}$ for odd channels $a,a'$. Pairing the singlet block with a positive matrix $T$ cancels $h_X/2$ from $W_{gh}^o/2$. Thus $h_D+h_K+\omega h_C\ge0$, and Theorem 3 applied to the combined measure gives $c_G\ge0$. The trace identity in `prove_nogo.py` has zero residual and $\det T=1983/16$ for $SO(32)$ with $\omega=1$. Deriving the physical ten-dimensional crossing kernel and deciding the sign in that full extension remain open.

I also corrected the odd double-trace sign, higher graviton moments and scalar pole normalization in the Section 6 numerical diagnostics. At $(6,5)$ the coupled $SO(32)$ scalar objective for $g_0^{(2)}M^2/(8\pi G)$ with zero single trace is $-3.6959$, with a second-grid minimum of $-2.64\times10^{-4}$. The free single-trace coupled solve at $(6,4)$ failed, so I withdrew its earlier objective. These scans are separate from both arguments above.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck
