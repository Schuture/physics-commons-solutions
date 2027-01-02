Thank you for the careful follow-up review. The main claim is unchanged in scope, with all combined-channel (LPT plus late kick) closure fractions now explicitly paired with their pass criteria and corrected to report the true overall passing range across all scans.

1. **Combined-channel pass criterion stated everywhere and contrasted with Channel 3** (`ISSUE.md` Result, `result.json`, `solution.md` Executive Summary item 5, Master Quantitative Viability Table, §3 Theorem 4b & Table 3.3, §4 Figs. 2 and 5 captions, §5.1, `run_all_experiments.py`, `results/summary.json`, `results/convergence.json`, `figures/fig2_viability_maps_4channels.png`, `figures/fig5_ch3_ch4_joint_closure_scans.png`):
   - Every Channel 4 kick-box closure fraction now explicitly states the un-retuned kick-box pass criterion used in `run_all_experiments.py`: $|a_f - 60.27| \le 2.0\,R_E$, $|e_f - 0.0549| \le 0.015$, $|i_f - 5.145| \le 1.0^\circ$, and SPA-corrected $(J_2^{\rm FF}, C_{22}^{\rm FF})$ within $1\sigma$.
   - We added the explicit $1\sigma$ $(J_2^{\rm FF}, C_{22}^{\rm FF})$ test to `c4_joint_ok` for the `33x33` baseline scan in `run_all_experiments.py` (all 1089 cells already satisfied $1\sigma$, keeping $16.71\%$, `182/1089`), stored the pass criterion metadata in `results/summary.json` and `results/convergence.json`, and computed the baseline `33x33` fraction under Channel 3's tighter retuned tolerances ($|a_f - 60.27| \le 0.5\,R_E$, $|e_f - 0.0549| \le 0.005$, $i_f \ge 4.5^\circ$, $1\sigma$ $J_2^{\rm FF}, C_{22}^{\rm FF}$), which gives $5.51\%$ (`60/1089`; all 182 baseline passing cells already have $a_f \in [60.17, 60.42]\,R_E$ and $i_f \in [4.86^\circ, 5.24^\circ]$, so the $3\times$ drop reflects the $3\times$ narrower eccentricity band).
   - Fig. 2d now labels the $e_f = 0.040$, $0.0549$, and $0.070$ contours (contour labels and legend) and displays both the Channel 4 criterion ($16.71\%$) and the Channel 3 tolerance comparison ($5.51\%$). Fig. 5 displays the Channel 4 criterion on the panels (b)–(d) colorbars and states both Channel 3 and Channel 4 criteria in a figure footer and in `solution.md` captions.

2. **Corrected combined-channel closure range across scans** (`ISSUE.md` Result, `result.json`, `solution.md` Executive Summary item 5, Master Quantitative Viability Table, §3 Theorem 4b, `results/summary.json`):
   - Replaced the inaccurate `13.3–18.6%` headline range with the true overall passing range across all Channel 4 scans in `results/summary.json`, **$2.60\text{--}32.90\%$**, attributing each sub-range to its scan:
     - $13.33\text{--}17.58\%$ across live cells of the three 2D `13x7` Escape Hatch B maps (`11x15` kick boxes; Scans 4A: $13.94\text{--}17.58\%$, 4B: $13.94\text{--}16.97\%$, 4C: $13.33\text{--}17.58\%$, Figs. 5b–d);
     - $18.61\%$ in Escape Hatch A Regime I ($\tau_0 = 0.05\text{--}0.14\,$s, $t_{\rm turn} = 550\,$Myr, `231`-pt boxes);
     - $2.60\%$ at the Regime I onset boundary ($\tau_0 = 0.067\,$s, fixed $t_{\rm turn} = 250\,$Myr, $e_{\rm LPT} = 0.05$; $16.02\text{--}17.32\%$ for $\tau_0 \ge 0.068\,$s);
     - $17.75\text{--}32.90\%$ in Escape Hatch A Regime II ($\tau_0 = 0.02\text{--}0.03\,$s, $e_{\rm LPT} = 0.005\text{--}0.02$: $19.91\%/22.94\%$ at $0.02\,$s, $17.75\%/32.90\%$ at $0.03\,$s, where $32.90\%$ combines $14.72\%$ post-$t_{\rm turn}$ and $18.18\%$ pre-$t_{\rm turn}$ passes because no-kick $e_f = 0.0412$ already lies inside $0.0549 \pm 0.015$); and
     - $14.29\text{--}15.15\%$ in Escape Hatch B Regime II for $e_{\rm LPT} \le 0.008$ ($21.65\text{--}26.41\%$ total / $7.36\text{--}12.12\%$ post-$t_{\rm turn}$ at $e_{\rm LPT} = 0.010\text{--}0.012$; $3.90\%$ total / $0.0\%$ post-$t_{\rm turn}$ at $e_{\rm LPT} = 0.015$).

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck
