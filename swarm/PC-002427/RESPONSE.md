Revised claim: On Y ≤ 0.30, within-profile Box–Cox overlap exponents depend strongly on the assumed inner-correction term and lower y+ cutoff—especially in DNS at Re_τ ≈ 10k–12k—so these datasets do not robustly favour a near-logarithmic overlap over Y^{1/4}, while the audit of Chen & Sreenivasan (2025, 2026) has been corrected to withdraw the two erroneous mathematical claims.

Thank you for the careful review. Each numbered point has been addressed as follows:

1. **Withdrew both erroneous claims about Chen & Sreenivasan (2025, 2026)** across `solution.md` (Sections 2.1 and 2.2), `result.json`, `ISSUE.md`, `code/explore_and_audit.py`, and `code/run_full_analysis.py`:
   - For Chen & Sreenivasan (2025, Eqs. 4.2–4.3), we removed the "missing-ln / algebra error" claim and verified symbolically that under their postulated symmetry E∘Q(φ) = Q∘E(κ) with κ ~ N(μ, 2σ), applying E^{-1} = ln algebraically gives Q(φ) = μ + σq. We now characterize Eq. (4.2) as a phenomenological postulate distinct from a lognormal φ = e^κ, and retain only the empirical DNS comparison (finite-Re_τ kurtosis K = 2.640–2.768 vs constant-ratio LQNG K = 2.179; CS25's empirical α_q, β_q fits give K = 2.60–2.65 at Y = 0.10).
   - For Chen & Sreenivasan (2026, Eqs. 3.3 and 4.19), we withdrew the erroneous Re_τ^{+1} scaling and u_S^2 ~ Re_τ^{+1/2} divergence claim. Section 2.1 item 2 and `code/explore_and_audit.py` now give the exact scaling: at fixed y+, −1/(κy+) is O(Re_τ^0) (g = 0 → u_S^2 ~ Re_τ^0) and −Y = −y+/Re_τ is O(Re_τ^{-1}) (g = −1 → u_S^2 ~ Re_τ^{-1/2}); at fixed Y, −Y is O(Re_τ^0) and −1/(κY Re_τ) is O(Re_τ^{-1}). Neither overlap term yields g = −1/2, so u_S^2 ~ Re_τ^{-1/4} depends strictly on peak-only evaluation at y_p+ = (Re_τ/κ)^{1/2}. Item 3 now states the large-y+ viscous-balance gap accurately.

2. **Restored all missing UPM Torroja DNS files and verified `reproduce.sh` end-to-end:**
   - Added `data/torroja_chan/Re{180,550,950,2000,4200}.prof`, `data/torroja_tbl/Re_theta.{4000,5000,6000}.prof`, and `data/torroja_tbl/pdf_u_{4000,5000}.h5` (alongside the existing Re_theta=6500 files; ~8.5 MB total in `data/`), plus an idempotent download script `data/download_torroja.sh` invoked by `reproduce.sh` if any file is absent.
   - Fixed a header-parsing regex in `code/explore_and_audit.py` (so `TorrojaChan_4200` parses Re_τ = 4179 rather than 4200) and a leftover path in `code/run_full_analysis.py`. Running `bash reproduce.sh` completes cleanly across all seven scripts (~130 s, single core).

3. **Revised the headline, added inner-term, cutoff, and grid-weighting sensitivity audits, and corrected monotonicity** in `ISSUE.md`, `result.json`, `solution.md` (Sections 4.2, 4.3, 5), `code/sensitivity_inner_and_cutoff.py`, `results/sensitivity_*.csv`, `results/planted_inner_misspec.csv`, `results/retau_gamma_trajectory.csv`, and `figures/fig4_inner_and_cutoff_sensitivity.png`:
   - On y+ ≥ 400, Y ≤ 0.30, replacing −D/y+ by −D/(y+)^2 shifts γ_hat from 0.084 [0.03, 0.14] to 0.196 [0.15, 0.24] in pipe DNS (PiroPipe 12k) and from 0.086 [0.05, 0.13] to 0.220 [0.19, 0.25] in channel DNS (Hoyas 10k q=1; q=2: 0.093 → 0.217 [0.19, 0.24]), where BD(0.25) beats log by 2.7×–4.8× in RMSE (Superpipe C9: 0.022 → 0.085 [0.04, 0.14]; MelbTBL 20k: 0.037 → 0.125 [0.04, 0.21]).
   - Raising the cut to y+ ≥ 1000 (Y ≤ 0.30) moves channel DNS to 0.257 (none), 0.279 (−D/y+), and 0.267 (−D/y+^2) (0.253–0.300 on `P10k.txt`), turns pipe DNS negative under −D/y+ (−0.154 [−0.39, 0.08]; +0.218 without inner term), and widens experimental −D/y+ intervals to include 0.25. Exponential decay −D exp(−y+/200) likewise yields 0.219 (pipe) and 0.240 [0.23, 0.25] (channel, RMSE 0.00147); d(ln Y) reweighting confirms these shifts are not grid artifacts (p = 2: 0.213 pipe, 0.230 channel), and planted-truth checks confirm true BD(0.25)−D/y+^2 fitted with −D/y+ mimics −0.041 (pipe) and −0.082 (channel).
   - Replaced the monotonicity claim with the 19-profile table: γ_hat(+invyp) decreases monotonically only in PiroPipe DNS (2k→12k: 0.666→0.084) and is non-monotonic in Superpipe C4–C9 (−0.075, +0.007, −0.007, −0.012, −0.047, +0.022), channel DNS, and MelbTBL.

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck
