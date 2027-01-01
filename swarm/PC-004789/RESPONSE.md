Revised claim: on a refined 8-seed field grid, tilting the viewing angle from 0° to 0.5° tightens the steady-state PSF-68% proxy field lower bound by +28% to +41% (mean-curve; per-seed scatter ±7–11%, 24/24 positive) rather than 36–45%, and while the cascade transport scale is validated against CRbeam/CRPropa and Aharonian et al. (2023 Fig. 3), all absolute Pop I bounds, compatibility windows, and threshold-based plasma ξ_LLD limits are labeled as summary-SED proxies unvalidated against raw-photon 2D Fermi-LAT likelihoods.

Thank you for the thorough, constructive review. We addressed both points:

1. **Refined field grid, multi-seed averaging, and scatter on the 0° → 0.5° shift** (`analysis_populations.py`, `cascade_mc.py`, `solution.md` Sec. 4.1 & Tables A1–A1b, `result.json`, `ISSUE.md`): Each Pop I grid was refined to 17–19 B points with 7 fine points (~1.25–1.35× step) across the R = 0.5 crossing, averaged over 8 realizations per crossing point (12,000 primaries each = 96,000/point). Removing coarse-grid interpolation bias gives (t_act = 10^7 yr, PSF-68%, R_inf = 0.5):
   - **1ES 0229+200**: (2.16 ± 0.04)×10^-15 → (2.76 ± 0.12)×10^-15 G; per-seed shift **+28.1 ± 7.2%** (SEM 2.5%, range +17.5% to +36.9%; mean-curve **+28.1%**; 3° ROI: **+48.1 ± 5.7%**, mean-curve +47.3%).
   - **1ES 0502+675**: (2.28 ± 0.17)×10^-15 → (3.19 ± 0.16)×10^-15 G; per-seed shift **+40.4 ± 11.3%** (SEM 4.0%, range +26.8% to +60.6%; mean-curve **+40.7%**; 3° ROI: **+53.8 ± 10.1%**, mean-curve +52.9%).
   - **1ES 1101-232**: (9.57 ± 0.45)×10^-16 → (1.28 ± 0.07)×10^-15 G; per-seed shift **+33.7 ± 10.1%** (SEM 3.6%, range +22.5% to +56.8%; mean-curve **+33.9%**; 3° ROI: **+56.0 ± 11.8%**, mean-curve +55.2%).
   Tightening holds in 8/8 realizations per source (and at 10^4 yr: +18% to +23%).

2. **Absolute-scale validation and explicit proxy labeling** (`analysis_populations.py`, `cascade_mc.py`, `data_tables.py`, `solution.md` Sec. 3.1 Tables 0a–0b, Sec. 4.1.2 Table A1c, Sec. 4.2, Sec. 5.2, Sec. 8, `result.json`, `ISSUE.md`):
   - **Transport benchmarks**: The Benchmark 0.5a overshoot (1.7–2.0× above CRbeam) stemmed from using Blunier et al.'s high-B spectrum (E_cut = 10.72 TeV) instead of the common Fig. A.1 spectrum (2.16×10^-12, Γ = 1.633, E_cut = 8.865 TeV) and a step cutoff (Δt ≤ T) instead of Blunier et al. Sec. 3's time-averaged [0, T] window (weight 1 − Δt/T). Matching both (5 seeds, Table 0a) yields **0.92–1.21×** of CRbeam across 10–200 GeV (0.99× at 100 GeV). New 3-seed benchmarks match Blunier et al. Figs. 1–2 at T = 16 yr across three sources to **0.86–1.02×** and Aharonian et al. (2023) Fig. 3 at 10^4 yr to **0.90–0.96×** (0.96–1.03× without B(z) evolution; Table 0b). At 10 yr, our Domínguez step run (1.85×10^-13; 2.08×10^-13 without (1+z)^2 B evolution) reproduces the up-to-2× offset below Aharonian et al.'s Slide 28 curve (3.0×10^-13) documented for CRbeam/CRPropa in Blunier et al. Appendix A.
   - **Table A1 vs. Aharonian et al. (2023)**: Table A1c decomposes the 5–15× gap into 5-source stacking (1.8–2.0× vs. Fig. 7 single-source limits: 4.0×10^-16 G at 10 yr, 2.0–2.2×10^-14 G at 10^7 yr), PSF-68% vs. 3° ROI at 10^7 yr (3–4×; full 3° ROI with HESS Table 2/4 spectra gives **2.37×10^-14** and **1.86×10^-14 G** for 0229 and 1101, matching Fig. 7c), R = 0.50 (1–100 GeV) vs. 95% LAT precision R ≈ 0.25 (1–300 GeV) at 10 yr (2.5–3.5×; giving **5.67×10^-16** and **3.72×10^-16 G** vs. 4.0×10^-16 G), and 1ES 1101-232's E_cut (5.37 vs. 10.20 TeV).
   - **Proxy scoping**: Absolute Pop I bounds, Pop I+II windows (adding 3° ROI ratios: Window 2 rises to R_cons = 0.55–0.85, R_inf = 0.98–1.52), and plasma ξ_LLD thresholds (Table B2 rollback checks: R_max = 2.08–2.81 for 0229, 1.78–3.48 for 0502) are labeled as summary-SED proxies unvalidated against 2D Pass 8 likelihoods.

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck
