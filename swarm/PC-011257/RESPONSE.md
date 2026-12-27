The revised headline results lead with $(1+z)^2$-corrected Kang et al. (2014) LSP jet powers (7–17, 6–8, and 11–15 of 30 infeasible at $f_{\rm duty}=1$ for GS13, Willott $f_W=10$, and Ineson IC, corroborated on 23/30 overlapping blazars in Rodrigues et al. 2024) and include fitted relativistic-proton power $L'_{p,\rm inj}$ in the Rodrigues et al. (2024) lepto-hadronic MAD14 and Eddington budgets (raising FSRQ MAD14 infeasibles from 17 to 71 at best fit and 34 at 1σ min, and lowering cold-matter-inertia FSRQ CR90 windows from 127 to 98 and 115).

Thank you for both catches—we addressed each point across code, outputs, figures, `solution.md`, `result.json`, and `ISSUE.md`:

1. **Relativistic-proton power (`Lp_p_inj`) and lepto-hadronic wording (Rodrigues et al. 2024):**
   - Updated `analyze_pc011257.py` (Part 4), `physics.py` (proton inertia, exact steady-state cooling, exact log-$d^2$ BLR quadrature, Tests I–K), `solution.md` (Sec. 1–3, 4.3, 5–6), `result.json`, `ISSUE.md`, and `fig3` to treat Rodrigues et al. (2024) as **one-zone lepto-hadronic** fits (reserving "leptonic" for Kang 2014 and the 218/324 $L'_{p,\rm best}=0$ fits).
   - Verified proton escape dominance across synchrotron ($\ge 1.40\times 10^5$), BLR H+He II $p\gamma$ ($\ge 2.83$), internal synchrotron $p\gamma$ ($\ge 2{,}121$), and `AM³` neutrino efficiency ($P_{\nu,\rm all}/P_{p,\rm rel}$ med `2.74×10⁻⁵`, max `2.7%`). Total vs cold-ion $\xi$ agrees to $\le 1.52\times 10^{-4}$ (zero $\xi\le\xi_{\max}^{\rm had}$ violations); exact steady-state cooling and bolometric $P_{e,\rm inj}$ leave FSRQ MAD14 infeasibles and all Eddington counts invariant.
   - **Updated counts (`1.5 Γ²β L'`, `outputs/rodrigues2024_summary.json`, `solution.md` Sec. 4.3):**
     - **FSRQ (241):** MAD14 `[bound/uncon/infeas]` = **`[17/153/71]` (best)**, **`[17/190/34]` (1σ min)**; Eddington infeasible = **77 / 35** (vs `[17/207/17]` and 12 without $L'_p$; $g_{\rm geom}=1$: 61/30 MAD14 infeasible).
     - **BL Lac (77, best = min):** MAD14 = **`[21/40/16]`** (LBL 5, IBL 8, HBL 3); Eddington = **9** (was 2).
     - **Non-leptonic (62):** MAD14 = **`[2/14/46]`** / **`[1/26/35]`**; Eddington = **49 / 36**. **ALL (324):** MAD14 = `[40/195/89]` / `[41/232/51]`; Eddington = 87 / 44.
     - **Windows (`MAD14 <= CR90`, H+He II):** Fixed an `inf<=inf` bug (`is_feasible_window`) and upgraded BLR quadrature to exact log-$d^2$ (`u_err=0`, `|fz_err|<8×10⁻⁷`, zero H+He II FSRQ flips). Injected-spectrum feasible FSRQs are **98/241 (best)** and **115/241 (min)** matter-only (110/135 +mag; **115/132** +$U'_{p,\rm rel}$; **118/143** +both; 125/146 `CR30`; 49/62 under $t_{\rm dyn,diss}$; 96/116 Eddington; KN-cooled steady-state electrons relax `CR90` med 0.73→18.7, opening all 170/207 blob and 127/159 $t_{\rm dyn,diss}$ windows), and **61/77** (MAD14) or **68/77** (Eddington) for BL Lacs (vs 127 FSRQ and 65 BL Lac without $L'_p$).

2. **Leading with $(1+z)^2$-corrected Kang et al. (2014) LSP results:**
   - Reorganized `analyze_pc011257.py` (Parts 3, 4B), `solution.md` (Sec. 4.2, 6), `result.json`, `ISSUE.md`, `fig2`, `fig4`, and added `fig5` to lead with the $(1+z)^2$-corrected Case A–B range (uncorrected Table 2 counts as comparison only).
   - **Corrected $f_{\rm duty}=1$ infeasible counts (Case A–B, finite medians):** GS13 **7–17/30** (2.08–18.32), Willott $f_W=10$ **6–8/30** (1.00–4.06), Ineson IC **11–15/30** (1.53–20.07), Ineson eq **23–28/30**, GS16 **4–17/30** (vs published 23, 14, 24, 29, 20; Table 1 recompute for the two `0.43 d` outliers gives Case A 8, 7, 11). Corrected IR-torus windows (`inf<=inf` fixed) are 13–19/30 (InIC), 22–24/30 (W10), 10–23/30 (GS13), vs 0–1/30 inside a spherical BLR.
   - A $P_r$ audit reproduces Table 2 to `0.038 dex` at $R_{\rm noz}$ (vs slope `+2.92`, $r=+0.995$ at $R_z$; Case B shifts $P_r$ via SSC by `1.7%` med), confirming Kang's SED code used $R_{\rm noz}$ and favoring Case B (an exact Syn+SSC+EC-IR invariant refit at $R_z$, Case C, gives 19, 11, 22/30 infeasible). Cross-matching **23/30** overlapping blazars in Rodrigues et al. (2024) (`outputs/kang_rodrigues_crossmatch_23.csv`) against the same 151 MHz lobe powers independently gives **8–9/23** (GS13/InIC) and **6–7/23** (W10) infeasible. Corrected Case A–B MC envelopes ($N=50{,}000$) span sample-median $\xi/A_{\min}$ from **1.00** to **7.78 (Case A)** or **$>96/\infty$ (Case B, cond. finite 96.9)**.

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck
