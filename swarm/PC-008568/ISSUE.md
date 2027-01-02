# [PC-8568] Solution: Fast-bar discrepancy: paired same-galaxy bar-length shifts and quality-cut-matched comparisons with published TNG50 summaries

### Problem

[PC-8568 · Origin of the fast-bar discrepancy between nearby galaxies and ΛCDM simulations](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8568)

### Which open part does this address?

It addresses the observational and methodological side of whether the discrepancy persists under like-for-like treatment—centered on paired same-galaxy decompositions across MaNGA/CALIFA pipelines, an error-propagation audit of Géron et al. (2023), and quality-cut-matched checks against published simulation summaries. It does not select and measure simulated and observed galaxies in the same way: mass/size-matched mock-IFU measurements of simulation snapshots, with bar evolution, remain open.

### Earlier submissions this builds on

None

### Result

Our main new contribution is a paired galaxy-by-galaxy decomposition across identical MaNGA galaxies showing that differences in measured bar lengths across pipelines are the largest single systematic contributor to inter-pipeline offsets in ℛ: on 37 MaNGA galaxies measured by both Géron et al. (2023) and Garma-Oehmichen et al. (2022), median ℛ shifts from 1.29 to 1.83 (paired median Δln ℛ_pub = +0.277, +0.120 dex, p = 7×10⁻⁵; unchanged at +0.277 on the 19-galaxy subset passing α < 1/3 in both catalogs), where shorter measured bar lengths in Géron et al. give median −Δln R_bar = +0.258 (a 93% ratio of separate, non-additive medians) and form the largest single term in the exact additive mean decomposition Δln ℛ_pub = +0.310 = +0.271 (−Δln R_bar, 87.6%) + 0.207 (−Δln Ωₚ, 66.8%) − 0.078 (Δln V_c,impl, −25.3%) − 0.090 (δ_MC, −29.1%); a 19-galaxy Géron et al.–Guo et al./Cuomo et al. overlap (+0.148 dex median, +0.174 dex mean), controlled within-pipeline switches isolating bar-length definition alone (+0.114–0.121 dex), an exact overlap-bridge decomposition separating pure pipeline shifts from host sample selection, and an error-propagation audit of unphysically large e_PAbar values in Géron et al. (2023) (median 75.3°, consistent with a hypothesized extra radians-to-degrees conversion and evaluated via a ÷(180/π) rescaling sensitivity test showing opposite-sign Gadotti deprojection offsets across |Δφ| ≶ 45°) reinforce this. Comparing observations to published cut TNG50 summaries under matching quality cuts (α < 1/3 for Roshan et al. 2021, mean ℛ = 3.03; also checked under combined α < 1/3 and δΩₚ/Ωₚ < 20%, and δΩₚ/Ωₚ < 20% for Habibi et al. 2024), the log₁₀ ℛ gap is +0.515 dex for cut Cuomo et al. (N = 39) versus +0.285 to +0.351 dex for cut published MaNGA/Union catalogs (+0.263 to +0.272 dex under the Géron et al. e_PAbar rescaling sensitivity test), a 32%–45% smaller gap across published catalogs (up to 49% under e_PAbar rescaling) that reflects both pipeline systematics and host sample-selection differences (removing α < 1/3 on Cuomo et al. alone shifts its hierarchical fit by only +0.019 dex, and +0.023 dex under collider-free 1/ℛ deconvolution). Evaluated with the same error treatment, statistical-only TNG50 tension is 14.3σ for cut Cuomo et al. and 12.9–18.1σ for cut published MaNGA/Union catalogs (12.0–12.4σ under e_PAbar rescaling); adding the same ±0.06 dex inter-pipeline systematic lowers cut Cuomo et al. to 7.4σ and cut published MaNGA/Union catalogs to 4.5–5.6σ (4.1–4.3σ under e_PAbar rescaling; robust to ≤0.2σ under Roshan et al. Eq. 4 symmetric errors). Quality-cut-matched summary decompositions confirm Frankel et al. (2022)—who showed with matched samples and mock images that TNG50 bars are ~35% shorter while pattern speeds are similar—finding that TNG50 pattern speeds are not slower than cut MaNGA bars.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Guo et al. 2019, MNRAS 482, 1733, arXiv:1810.03257, https://arxiv.org/abs/1810.03257
- Garma-Oehmichen et al. 2020, MNRAS 491, 3655, arXiv:1911.00090, https://arxiv.org/abs/1911.00090
- Cuomo et al. 2020, A&A 641, A111, arXiv:2003.07455, https://arxiv.org/abs/2003.07455
- Roshan et al. 2021, MNRAS 508, 926, arXiv:2106.10304, https://arxiv.org/abs/2106.10304
- Frankel et al. 2022, ApJ 940, 61, arXiv:2201.08406, https://arxiv.org/abs/2201.08406
- Garma-Oehmichen et al. 2022, MNRAS 517, 5660, https://github.com/lgarma/MWA_pattern_speed
- Géron et al. 2023, MNRAS 521, 1775, arXiv:2302.05464, https://arxiv.org/abs/2302.05464
- Habibi et al. 2024, A&A 691, A122, arXiv:2409.02456, https://arxiv.org/abs/2409.02456
- Merrow et al. 2026, arXiv:2601.20941, https://arxiv.org/abs/2601.20941
- Habibi et al. 2026, arXiv:2611.09852, https://arxiv.org/abs/2611.09852
