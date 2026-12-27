Revised main claim: building on Wu & Song (2025, 2026) and Mukund et al. (2025), this reanalysis quantifies censored-MLE discriminability and DNS cost bounds for τ(Re), tests delayed pure-exponential decay on undamped stripes while bounding Weibull k on length-capped curves, and drops the negative-curvature finding because the 5-point data provide no evidence that τ(Re) bends downward.

Thank you for the review. Both points have been addressed:

1. **Negative-curvature claim dropped and replaced with an overdispersion and subset audit (`ISSUE.md`, `result.json`, `solution.md` Sections 1, 5.2, 6, `analysis_mle_discriminability.py`, `data/mle_results.json`, `fig_mle_discriminability.png`).**
   - Removed the negative-curvature finding (c = -0.001285, p = 0.0086) from `ISSUE.md`, `result.json`, and `solution.md` Section 1, and updated `fig_mle_discriminability.png` Panels (a)–(b) to show the 4-point saturated fits, 4-point curvature profile (p = 0.43), and overdispersion-adjusted 5-point profile.
   - Added reproducible diagnostics (`wu_song_2026_overdispersion_and_subsets` in `data/mle_results.json`) and revised `solution.md` Section 5.2 explaining why the 5-point log-quadratic fit is not evidence of bending:
     - L4 fails goodness-of-fit ($G^2=7.082$, $\mathrm{dof}=2$, $p_{\mathrm{GoF}}=0.0290$), invalidating the unit-dispersion $\chi^2_1$ test ($p=0.0086$).
     - Allowing for extra scatter ($\hat\phi_D=3.541$) yields nonsignificant $F$-tests: quasi-likelihood $F_{1,2}=1.947$ ($p=0.298$; Pearson $p=0.290$; WLS $p=0.265\text{--}0.270$; $p_F=0.239\text{--}0.373$ across $r_{630}/r_{640}$ sensitivity; quasi-$t_2$ 95% CI $[-0.00486,+0.00229]$). Both QAIC (9.95 vs. 10.00) and $\mathrm{AICc}_{n=5}$ (4048.2 vs. 4061.3) favour L1 over L4.
     - The three Wu & Song (2026) points alone ($Re=655,660,670$) fit simple exponential without significant deviation ($G^2=2.641$, $\mathrm{dof}=1$, $p=0.104$; exact Type-I censored MC $p=0.103$; L2 minus L1 $\Delta\mathrm{AIC}=+0.267$).
     - Leave-one-out and 3-parameter checks confirm the scatter comes uniquely from the potentially undersaturated $Re=670$ ($L=110\,h, r=22$) point: smooth curvature ($G^2=7.08, p=0.029$) and a WS25/WS26 shift ($G^2=7.38, p=0.025$) both fail GoF, whereas a single-point $Re=670$ offset restores fit (`L1 + delta_670`: $G^2=0.789, p_{\mathrm{GoF}}=0.674$), matching Wu & Song's caution.
   - Re-parameterized L3/L5 via $u=1/(Re_c-Re_{\mathrm{ref}})\ge 0$, fixed the Section 5.1 identity ($T^*/p^*=\tau+T^*\simeq\tau+\sqrt{2 t_0 \tau}+t_0$), and upgraded Section 5.3 to a KKT-verified exact KL-optimal design solver ($1.81\times 10^6$ standalone / $7.25\times 10^6$ Vuong at $Re_{\max}\ge 670$; $\ge 3.61\times 10^7$ / $1.44\times 10^8$ at $Re_{\max}\ge 770$).

2. **Published conclusions separated from new additions, and Section 4.3 attribution corrected (`ISSUE.md`, `result.json`, `solution.md` Sections 1, 4.2, 4.3, 5.2, `analysis_aging_vs_delayed.py`).**
   - `ISSUE.md` (`Result`), `result.json` (`claim`), and `solution.md` (Section 1 and openings of Sections 4.2, 4.3, 5.2) now explicitly separate already-published conclusions (Wu & Song 2025, 2026 on approximately exponential length-capped curves and non-discriminability of $\tau(Re)$; Mukund et al. 2025 on aging of undamped stripes) from our added formal tests, bounds, and stochastic models.
   - Corrected `solution.md` Section 4.3 (and `result.json`) so the $Re=620$ ($14.2\pm 1.7\,h$) and $Re=630$ ($14.1\pm 2.1\,h$) hazard-length scales are accurately identified as two Reynolds numbers from the same Mukund et al. (2025) laboratory experiment, compared against the independent Xu & Song (2022) + Wu & Song (2026) DNS calibration ($L_{s,\mathrm{eff}}=11.6\,h$ at $L=54\,h$; global S1 $L_s=15.0\,h$). Added overdispersion-adjusted QAIC in Section 4.3 (delayed-exponential remains rejected at $\Delta\mathrm{QAIC}=+29.6\text{--}+88.1$; Gompertz vs. Weibull at $Re=630$ moderates to $-2.8$) and exact individual event-time extraction in Section 4.2 (matching all six published MLEs to $0.001\text{--}0.20\%$; $k=0.850\text{--}1.105$, pooled $k=0.973$, 95% CI $[0.869,1.084]$).
   - Removed stale `draft_result.json` and updated `reproduce.sh` to run directly on the bundled dataset.

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck
