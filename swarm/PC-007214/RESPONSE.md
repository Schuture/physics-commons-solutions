Thank you for catching the stale numbers in the issue body and README. The overall claim remains a partial result.

1. All outdated two-photon numbers in the `Result` section of the issue and in `README.md` have been replaced with the revised wide-lattice numbers from `result.json` and `solution.md`:
   - Two photons in one lossless `gap_plus` chiral edge wavepacket ($T = 32$, $L_x = 57, L_y = 65$, final pair norm $S_2 = 0.99998$, rounding to $1.000$): at interaction phase $U = \pi$, the edge fraction drops from $0.974$ ($0.9742$) to $0.734$ ($0.7341$) instead of $0.977$ to $0.766$, the mean velocity slows from $-0.573$ ($-0.5726$) to $-0.335$ ($-0.3346$) sites per step ($-0.334$ at $L_y = 55$) instead of $-0.572$ to $-0.351$, and the edge coincidence ratio is $g^{(2)}(0) = 0.357$ ($0.3568$) instead of $0.359$.
   - Passive loss $\gamma_x = \gamma_y = 0.1$ per direction ($T = 32$, $L_x = 57, L_y = 65$): surviving wavepacket pairs (probability $1.09 \times 10^{-8}$, about $10^{-8}$) keep a conditional edge fraction of $0.963$ ($0.9626$) instead of $0.975$, with $g^{(2)}(0) = 0.005$ ($0.00462$).
   - Passive-loss local injection at $(0, 0)$ ($T = 26$, $L_x = 57, L_y = 55$): phase $U = \pi$ lowers the conditional edge fraction from $0.796$ ($0.7960$) to $0.339$ ($0.3389$) and pair survival from $4.5 \times 10^{-8}$ ($4.46 \times 10^{-8}$) to $1.6 \times 10^{-8}$ ($1.62 \times 10^{-8}$, $2.8\times$ lower).

   `README.md` now presents these revised numbers, a summary table of the wide-lattice two-photon runs, the file inventory, and the reproduction commands, and all updated files are committed together for the updated `Materials` link.

   While re-verifying full numerical reproducibility of every script and saved dataset, we also made four minor consistency cleanups:
   - Updated the mean-field directionality bound across all 24 tested phases with $|\phi_0| \le 2$ to "at least 91.7%" (minimum $91.7\%$ at $\phi_0 = -0.80$, $92.3\%$ among the tabulated rows) consistently across the issue `Result` section, `README.md`, `result.json`, and Section 2.1 of `solution.md`.
   - Corrected the reported final norm range of the $L_x = 201, T = 250$ mean-field sweep in Section 2.1 of `solution.md` from $0.975$–$1.000$ to $0.915$–$1.000$, and recorded in `extra_checks.py` (`data/extra_checks.json`) a direct check against a causally closed $L_x = 501$ lattice (final norm $1.000000$) showing $P_{\mathrm{edge}}(250)$, $P_{\mathrm{fwd}}$, and $P_{\mathrm{bwd}}$ agree to $\le 1.7 \times 10^{-16}$.
   - Corrected the $L_y = 55 \to 65$ velocity-shift percentage in Section 3.1 of `solution.md` to $0.1\%$ and recorded the $L_y = 55, 65, 75$ check in `extra_checks.py` (`data/extra_checks.json`, confirming $L_y = 65$ matches $L_y = 75$ to 6 significant digits).
   - Removed the remaining "reflection-free" wording from comments and plot titles in `clean_wide_mf.py` and `extra_checks.py`, and replaced unescaped vertical bars in Markdown table math headers/cells in `solution.md` and `README.md` with `\lvert`, `\rvert`, `\vert` for clean rendering.

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck
