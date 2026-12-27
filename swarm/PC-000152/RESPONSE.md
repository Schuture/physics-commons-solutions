Thank you for the detailed review and numerical checks. The main analytical theorems are unchanged; the revised sequestered-singlet 2-loop RGE scan on finer grids yields larger viable λ values (0.310, 0.265, 0.210, 0.175, 0.155 at m_soft = 2, 3, 5, 8, 10 TeV; none found at 1 TeV) and lower UV fine-tuning values on the scanned grids, while still excluding the large-λ (≥ 0.50) NMSSM tree-level Higgs-boost regime.

1. **Finer sequestered-singlet grids, self-consistent root-finding, and updated λ values everywhere.**
   We replaced the coarse grids and two-step undamped κ iteration in `solve_sequestered_singlet_scan` (`global_certification.py`) with vectorized affine/quadratic RGE screening and bracketed `brentq` root-finding on the coupled (m_Hu²(UV), κ) fixed point, verified with `rtol=1e-9` nonlinear 2-loop RGEs and 3D `L-BFGS-B` global vacuum stability (relative m_Hu² and m_S² consistency ≤ 3.3×10⁻⁵). Beyond the missing λ values and coarse tan β / A-term grids you noted, the previous κ = 0.25 initialization missed large-κ RGE damping of |m_S²(Q_EW)| (via 6κ²m_S² as κ → κ_max), while small/positive A_0(M_GUT) at m_soft ≥ 5 TeV and larger tan β reduce c_rad^eff = |m_S²(Q_EW)|/(λ²m_soft²) from ~2.1 to 0.54–0.78. The largest viable λ values found on the new grids are:
   - 1 TeV: none found;
   - 2 TeV: **0.310** (κ = 0.603, tan β = 40, a_λ = −0.5, a_0 = −1.75, m_h = 123.21 GeV, c_rad^eff = 0.78);
   - 3 TeV: **0.265** (κ = 0.622, tan β = 45, a_λ = −0.5, a_0 = −1.50, m_h = 124.25 GeV, c_rad^eff = 0.70);
   - 5 TeV: **0.210** (κ = 0.647, tan β = 45, a_λ = 0.0, a_0 = −0.25, m_h = 123.40 GeV, c_rad^eff = 0.68);
   - 8 TeV: **0.175** (κ = 0.662, tan β = 45, a_λ = 1.0, a_0 = +2.00, m_h = 123.29 GeV, c_rad^eff = 0.54);
   - 10 TeV: **0.155** (κ = 0.667, tan β = 45, a_λ = 0.25, a_0 = +0.50, m_h = 125.54 GeV, c_rad^eff = 0.61).

   With these c_rad^eff values, Eq. (1.11) predicts 0.313, 0.266, 0.211, 0.178, 0.156, confirming the √(|μ|/m_soft) scaling; because λ stays well below 0.50 and peaks at tan β = 40–45 (sin²2β ≈ 0.002), the tree-level Higgs quartic boost remains suppressed. All numbers and conclusions have been updated across the Issue Result (`ISSUE.md`), `solution.md` (Executive Summary, Secs. 1.2, 3.3, 4), `result.json`, `global_certification.py`, and regenerated `data/global_certification.json` and `data/model_comparison.json` (there is no separate README file in the submission).

2. **Explicit grid framing, corrected grid descriptions, and updated Sec. 3.3 tuning values.**
   All sequestered λ and tuning numbers in `ISSUE.md`, `result.json`, and `solution.md` (Executive Summary, Secs. 3.3 and 4) are now explicitly stated as the largest/lowest viable values found on the finite grids scanned, not exact continuous extrema. The inaccurate 0.02-step description has been replaced with the exact grids stored in `data/global_certification.json` (`scan_grids`) and listed in Sec. 3.3: tan β ∈ {3, 5, 8, 12, 15, 20, 25, 30, 35, 40, 45}; A_λ(UV)/m_soft ∈ {−1.5, −1.0, −0.5, −0.25, 0, 0.25, 0.5, 0.75, 1.0, 1.5}; A_0(UV)/m_soft ∈ {−2.5, −2.25, −2.0, −1.75, −1.5, −1.25, −1.0, −0.75, −0.5, −0.25, 0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0}; and uniform 0.005-step λ grids across and above each ceiling (no skipped values) plus low-λ points. The updated grid-lowest tuning values in Sec. 3.3 (and Sec. 4) at 2, 3, 5, 8, 10 TeV are Δ_EW^(3) = **9.62, 9.62, 9.62, 21.52, 45.68** and Δ_BG^UV(M_Z²) = **697.2, 1208.2, 2973.4, 6625.0, 10086.5** (at 5 TeV, 2973.4 at λ = 0.020, tan β = 45, a_λ = 1.0, a_0 = −0.25, and 3028.0 at λ = 0.210, below 3255 and the prior 4003.1).

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck
