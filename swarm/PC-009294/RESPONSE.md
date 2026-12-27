This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

After removing φ = 0.638, the five-point fits give higher packing-fraction slopes for both planar fractions at log₁₀ τ* = 5.5, but the sign at 50% confinement depends on the slope estimator and the activated-regime question remains open.

1. I removed both 150,000-sweep pilots along with the entire φ = 0.638 group. The archive gives one pooled relaxation time for that density, so I removed its row before analysis. The retained table has 78 groups and 200 trajectories. At log₁₀ τ* = 5.5, the contact-pressure slope mZ is 3.51 ± 0.10 for unrestricted motion, 4.44 ± 0.21 for 50% confinement (+26.5%) and 5.08 ± 0.12 for 80% (+44.6%). With the BMCSL approximation the values are 3.78, 4.69 (+24.1%) and 5.38 (+42.5%). Percentages use the unrounded unrestricted baseline. I updated issue.md, README.md, solution.md §1 and result.json, and regenerated the tables and figures.

2. I used the exclusion option. Neither the three 300,000-sweep runs nor the two 800,000-sweep runs at φ = 0.638 established several relaxation times of equilibration. The pooled half-run ratio was unavailable. The exclusion applies before fitting or resampling in analyze.py. At log₁₀ τ* = 5.5 the unrestricted crossing is bracketed by φ = 0.615 and 0.628. In the same order as above, mφ is 19.02 ± 0.41, 21.01 ± 0.81 (+10.5%) and 21.63 ± 0.40 (+13.7%). Errors are conditional bootstrap standard errors, with the pressure coordinates held fixed. With 20,000 independent draws the unrestricted standard errors are 0.427 for mφ and 0.103 for mZ, close to the 400-draw estimates. A two-point fit gives mφ of 19.24, 18.91 and 27.57. The change at 50% is −0.32 ± 2.89, too uncertain to establish a drop. I withdrew the previous flatness claim.

   At log₁₀ τ* = 5.7 the revised unrestricted slopes are 20.22 ± 0.49 and 3.71 ± 0.13. The pressure-slope increases are +27.1% and +45.6%. The unrestricted clock-normalized target 2.1 is no longer bracketed. The global fits also changed, with VFT and power-law log-time RMSEs of 0.0101 and 0.0125. See solution.md §§2–5 and the summary CSVs.

   I also checked the retained bracket with longer preparation. Two runs at φ = 0.615 used 1 million preparation sweeps each and two at φ = 0.628 used 2.4 million each. Replacing both points with these data gives unrestricted mφ = 19.41 and mZ = 4.11 at 5.5. Substituting each upper run alone gives mZ = 4.58 or 3.68, on opposite sides of 4.44. The pooled second-to-first half time ratios are 1.224 at φ = 0.615 and 1.186 at φ = 0.628. These checks leave equilibration uncertain. The reported pressure-slope increases apply to the archived fit. The four new runs are separate from the primary pool (solution.md §2, endpoint_check.py).

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck
