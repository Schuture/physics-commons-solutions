Revised claim: We withdraw the WallGo runaway classification at (m_s, λ_hs, λ_s) = (100 GeV, 0.87, 1.0) (BM4), establish instead a guess-independent steady deflagration/hybrid with v_w = 0.7097 ± 0.0125 at N=11 (`truncationOption="NONE"`; 0.7095–0.7133 with `"AUTO"`), make γ_eq = 51.19 explicitly conditional on entering BM4's negative-pressure detonation branch (v_w > v_J), and confirm that (100 GeV, 0.88, 1.0) (BM5) remains runaway through N=11 (asymptotic) and N=21 (Debye).

1. Thank you for catching the initial-guess sign flip at BM4 = (100 GeV, 0.87, 1.0) (T_n = 58.98 GeV, v_J = 0.75170). We reproduced your exact N=7, M=30 observation (guess 2.72 → RUNAWAY, P(0.74) = −1.79×10⁶ GeV⁴; guesses 3.5/5.0 → v_w = 0.75104/0.75107, P(0.74) = +4.75×10⁵/+4.33×10⁵ GeV⁴) and traced its mechanism in WallGo 1.1.2:
   - `EOM.wallPressure()` calls `_updateGrid()` once from the initial wall-width guess and holds that spatial grid fixed. At N=7 (6 p_z Chebyshev modes), the p_z tail is unconverged (`[0.873, 1.0, 0.686, 0.599, 0.555, 0.562]` at guess 2.72 vs `[..., 0.548, 0.528]` at guess 3.5). Because `truncationOption="AUTO"` fits a slope to only the last `(N−1)//3 = 2` modes, the small grid shift flips the slope sign and discontinuously zeroes modes 4–5 for guesses ≤ 2.72, dropping P_out from +1.15×10⁷ to +9.10×10⁶ GeV⁴ and flipping P(v_J) from +1.35×10⁶ to −7.32×10⁵ GeV⁴. The v_w ≈ 0.75105 root for guesses ≥ 3.5 at N=7 (`AUTO`) is itself a bracketed discontinuity artifact, since interior `brentq` evaluations interpolate wall widths to ~2.16 and re-trigger truncation. Tighter tolerances alone (`pressRelErrTol=1e-3`, `forceImproveConvergence=True`) or M=50 do not remove this N=7 `AUTO` jump.
   - Disabling discontinuous truncation (`truncationOption="NONE"`) or raising N eliminates the sign flip and shows monotonic upward convergence of P_out(v_J) (+8.24×10⁶ → +1.15×10⁷ → +1.29×10⁷ → +1.35×10⁷ GeV⁴ for N=5, 7, 9, 11, M=30, `NONE`). At N=9 and N=11, P(0.74) and P(v_J) are strictly positive across all guesses (2.0, 2.72, 3.5, 5.0), all truncation options (`AUTO`, `NONE`, `THIRD`), and M=30/40 (within 0.9%):
     - N=7 (`NONE`): v_w = 0.7354–0.7357 ± 0.0193 across guesses 2.0–5.0.
     - N=9: v_w = 0.72930–0.72937 ± 0.0150 (`AUTO`; 0.72942–0.72947 at `errTol=2e-4`) and 0.7175–0.7178 ± 0.0155 (`NONE`).
     - N=11: v_w = 0.70966–0.70975 ± 0.0125 (`NONE`, 0.013% spread, wall widths L_h T_n = 2.16, L_s T_n = 1.60) and 0.70945–0.71332 (`AUTO`).
     - BM4 also stays a steady hybrid with Liouville thermal masses ON (v_w = 0.7300–0.7302 at N=11, `AUTO`) and with WallGo's shipped Debye tables (v_w = 0.7357 ± 0.0114 at N=11, M=30; P(v_J) = +2.02×10⁶/+2.44×10⁶ GeV⁴ at N=21, M=18, `trE = 2.2%–4.3%`).
   - On BM5 = (100 GeV, 0.88, 1.0), WallGo remains `RUNAWAY` across N=5–11 (asymptotic, all guesses 2.0–5.0, `AUTO` and `NONE`) and N=21 (Debye, P(v_J) = −1.55×10⁶ GeV⁴, −5.8% of ΔV_eff); we explicitly flag that under asymptotic screening P(v_J) narrows to −7.13×10⁵ GeV⁴ (−2.7% of ΔV_eff) at N=11 (`NONE`).
   - Because BM4 retains a negative-pressure detonation branch (P = −1.13×10⁷ to −1.62×10⁷ GeV⁴ at N=11 for v_w = 0.78–0.99) and violates WKB (L_w T_n = 2.72), γ_eq = 51.19 is now stated explicitly as conditional on entering that branch.

Updated: `solution.md` (Secs. 1, 4.1, 4.3, 5, 6), `result.json`, `results_summary_pc012165.json`, `ISSUE.md`, `wallgo_driver.py`, and added `verify_bm4_convergence.py`.

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck
