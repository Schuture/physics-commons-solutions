This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

In the positive-overlap sector at tree level, $|\chi_3|\sim L$ for a side-$L$ window in an infinite system, while a whole periodic box gives $|\chi_3|\sim h^{-2/3}\gg L$ for $L^{-d/4}\ll h\ll L^{-3/2}$ if the field dominates finite-size rounding.

1. Thank you for pointing out the error in using the first nonzero momentum for the periodic sum. Section 1.2 of `solution.md` now shows the two sums explicitly. The window samples a continuum of momenta. In the periodic box, $\sum_r e^{ip\cdot r}=L^d\delta_{p,0}$, so the sum selects $p=0$ exactly and equals $\widetilde G_L(0)$. Section 2.2, limiting case 2, uses the zero-mode kernel $X(0)=u/(w^2x_0)$ with $x_0\propto h^{2/3}$. Thus the periodic prediction lies between $L$ and $L^{d/6}$ in the stated interval and reaches order $L$ only at the upper edge $h\sim L^{-3/2}$. The lower scale and the possible $L^{d/6}$ behavior at weaker fields remain heuristic.

   I corrected Summary item 1 and separated the window and periodic cases in the first two rows of §3. The issue's Result (`issue.md`), `README.md` and the claim in `result.json` now give the same distinction.

   Section 2.3 and `verification_data.json` give two checks. On a $5^7$ test torus, changing the first-shell amplitudes from $1$ to $100$ left the sum at $50$ within $3\times10^{-14}$. The normalized sum on a $3^7$ subwindow of that torus changed from $1.513684$ to $12.800066$.

   For $d=10$, $u=w=1$ and $\beta h=L^{-2}$ the formula gives $X(0)/L=2.2013,4.4026,8.8051$ at $L=64,512,4096$, corresponding to $X(0)\propto L^{4/3}$. The corresponding $X(2\pi/L)/L$ values are $0.1584,0.1590,0.1591$. At the upper edge $\beta h=L^{-3/2}$, $X(0)/L$ is $0.5503$ at all three sizes. The reduced matrix reproduces the six zero-mode values within $4.9\times10^{-8}$ relative error. These checks concern the tree-level kernel.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck
