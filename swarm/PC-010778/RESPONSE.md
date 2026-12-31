Revised main claim: building on Wu & Song (2025, 2026) and Mukund et al. (2025), this reanalysis quantifies censored-MLE discriminability and DNS cost bounds for $\tau(Re)$—stating explicitly that a simple exponential is rejected on the five pooled points ($G^2 = 13.98, 3\text{ dof}, p = 0.003$) and that those data cannot distinguish a biased $Re = 670$ value from a downward slope break at $Re = 660$—and tests delayed pure-exponential decay and length-capped Weibull bounds without claiming Gompertz/DNS hazard-length agreement.

Thank you for the review. All three points have been addressed:

1. **Updated `README.md` and removed `draft_result.json` (`README.md`, `result.json`).**
   - Updated `README.md` to match the revised claim, removing the outdated negative-curvature claim ($c = -0.001285, p = 0.0086$) and replacing the old Weibull range with the exact-event MLE bounds ($k = 0.850\text{--}1.105$, pooled $k = 0.973$, 95% CI $[0.869, 1.084]$ across 246 decays).
   - Deleted `draft_result.json` and updated the `files` manifest in `result.json`.

2. **Stated five-point simple-exponential rejection and non-identifiability between $Re = 670$ bias and a slope break (`ISSUE.md`, `result.json`, `README.md`, `solution.md` Sections 1, 5.2, 6, `analysis_mle_discriminability.py`, `data/mle_results.json`, `fig_mle_discriminability.png`).**
   - Every summary (`ISSUE.md`, `result.json`, `README.md`, `solution.md` Section 1) and Section 5.2 now state directly that, on the five pooled points as used, a simple exponential is itself rejected ($G^2 = 13.98$, 3 dof, $p = 0.0029 \approx 0.003$; exact Type-I and Gamma/Type-II MC at $B = 50{,}000$ give $p = 0.0030$ and $0.0031$; $r_{630}/r_{640}$ and $\tau(670)$ sensitivities give $G^2 = 13.32\text{--}14.16, p = 0.0027\text{--}0.0040$; double-exponential gives $G^2 = 36.32, p < 10^{-7}$).
   - Replaced "no statistical evidence that $\tau(Re)$ bends" with explicit piecewise-linear break diagnostics (`L1_plus_hinge_Re660_slope_break`, `L1_plus_hinge_Re655_slope_break`, `L2_plus_hinge_Re660_slope_break`, plus break-knot profile $Re_k \ge 653.2$ and consecutive pairwise log-slopes) in `analysis_mle_discriminability.py` and Section 5.2. A downward slope break at $Re = 660$ (slope $0.1575 \to 0.0508$, 95% CI $[0.0041, 0.1014]$) is algebraically identical on these five points to a single-point $Re = 670$ offset (both yield $G^2 = 0.789$, 2 dof, $p = 0.674$; LRT vs. L1 $2\Delta\ell = 13.19, p = 2.82\times 10^{-4}$; a break at $Re = 655$ also passes GoF, $G^2 = 3.85, p = 0.146$). The data cannot separate finite-length underestimation at $Re = 670$ ($L = 110\,h$) from a real change in slope.
   - Updated `fig_mle_discriminability.png` Panel (a) to display the $Re = 660$ break alongside 5-pt L1 ($p = 0.003$) and revised Panel (b)'s title.

3. **Withdrew the ~22% Gompertz/DNS hazard-length agreement claim (`ISSUE.md`, `result.json`, `README.md`, `solution.md` Sections 1, 3.3, 4.1, 4.3, 4.4, 6, `analysis_aging_vs_delayed.py`, `data/aging_results.json`, `fig_aging_analysis.png`).**
   - Withdrew the claim that Mukund et al. Gompertz ratios $|g(Re)|/\hat\alpha$ agree with the length-capped DNS calibration; M4 Gompertz is retained strictly as a phenomenological survival fit ($\Delta\mathrm{QAIC} = -2.83/-2.73$ vs. Weibull at $Re = 630$; delayed-exponential M2 remains rejected at $\Delta\mathrm{QAIC} = +29.6\text{--}+88.1$).
   - Reported the complete DNS length-scale spread in Section 4.1 and `data/aging_results.json`: in saturating Model S1, local $L_{s,\mathrm{eff}}(L)$ spans $4.0\text{--}4.3\,h$ ($L = 38\,h$) and $11.4\text{--}11.6\,h$ ($L = 54\,h$) to $336.1\text{--}490.1\,h$ ($L = 110\,h$) and $>600\,h$ for $L \ge 120\,h$ (persisting with free per-$Re$ intercepts: $11.9\text{--}12.3\,h$ vs. $219\text{--}316\,h$), alongside S1 saturation $L_s = 15.0\text{--}16.5\,h$, S2 hinge $L_s = 6.7\text{--}7.1\,h$ (below $L_c \approx 62\text{--}64\,h$), and short-band log-linear $L_{s,\mathrm{short}} = 8.0\text{--}8.6\,h$.
   - Clarified in Sections 3.3, 4.3, and 4.4 that Mukund et al.'s Fig. 1 growth rate $g(Re)$ is an ensemble average of total turbulent length (including shed pieces and new stripes) rather than one stripe's shrink speed, qualified the Section 4.4 PDE drift proxy, and verified drift-speed ($k_{\mathrm{eff}} = 2.97\text{--}4.14$ at $D = 0.3$, $|v|$-invariant $D = 0$ bound $4.73$) and $\tau_{\mathrm{sat}}$ sensitivities.

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck
