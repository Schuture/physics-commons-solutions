# PC-675: Helium-4 λ-point refit: paired-reading split in 10⁻⁷ ≤ t < 10⁻⁶, auxiliary-figure rule-outs, r-dependent offset sensitivity, and c₁-explicit a_c⁻ constraint

**Claim:** Partial diagnostic result (the earlier 1.28σ headline, 13 μK cross-calibration mismatch claim, and fixed-r EPS offset-tension conclusions are withdrawn).

Full analysis: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-675

## Summary of Revised Findings

On 190 points reconstructed from the PV-WAVE vector-EPS figures of Lipa et al. (*Phys. Rev. B* **68**, 174518, 2003; `arXiv:cond-mat/0310163`, Δ = 0.5300):

1. **Confirmation of D. Z. Liu (2026, Zenodo 23440122 / 24050416):** Restoring omitted near-linear RG correction terms reduces tension against α_CB = −0.01525 from 11.06σ to 4.80σ (2 near-linear terms) / 4.51σ (3 near-linear unconstrained; 4.29σ with bootstrap uncertainty) / 4.80σ (3 near-linear natural priors; Laplace ln B = −8.76 to −9.18; 4.59σ vs Hasenbusch 2025 −0.015154(68)), with dropping only the 36 points in [10⁻⁷, 10⁻⁶) cutting tension to 2.23σ (2.08σ vs −0.01515) and t ≥ 10⁻⁶ (N = 132) giving α = −0.01485 ± 0.00077 (0.39σ).
2. **Uncertainty-ranked paired-reading split in [10⁻⁷, 10⁻⁶) (new beyond Liu 2026):** Pairing neighbouring Fig. 18(b) readings ranked by quoted uncertainty exposes a +0.1128% ± 0.0234% (+4.82σ) raw heat-capacity split (+0.1229% ± 0.0234%, +5.25σ in Eq. 9 residuals; 14/14 positive for σ < 0.3%, p = 1.22×10⁻⁴) restricted to [10⁻⁷, 10⁻⁶) and statistically zero in 2.18–13 μK (−0.0015% ± 0.0135%, −0.11σ), with a 1-parameter step changepoint 95% CI of 2.65–4.87 μK rejecting a 13 μK onset at 4.30σ (Δχ² = +18.47). The apparent 13 μK x-axis onset was a Fig. 18(b) 1-PS grid-quantization artifact (14.3 nK/PS at 13 μK).
3. **Strong pair-correlation (r) sensitivity, joint-(α, r) profile LR, & raw-table caveat:** Offset-model tensions depend strongly on the assumed pair correlation r and cannot be extrapolated from fixed-r EPS fits to the raw flight table (`LPE_Cp_040803.TXT` in EPAPS `E-PRBMDO-68-041341` / Zenodo 24050416 `codedata.zip`). On EPS across r ∈ [0, 0.84] against α = −0.01515, anti-symmetric removal on [10⁻⁷, 10⁻⁶) + u_92 spans 4.60σ → 2.46σ (3.44–3.90σ for r ∈ [0.4, 0.6]; exact joint-(α, r) scale-profiled Bartlett LR gives 3.25σ at r = 0.626→0.668, REML 3.33σ) and a constant <13 μK step + u_92 spans 5.05σ → 1.65σ (3.17–3.90σ for r ∈ [0.4, 0.6]; joint-(α, r) Bartlett LR gives 3.53σ at r = 0.439→0.536, REML 3.70σ), matching the review check on the raw table (~2.6–4.3σ and ~1.75–4.7σ over r ∈ [0, 0.84], ~2.9–3.6σ at best-fitting r ≈ 0.4–0.6, and 2.58σ / 1.74σ at the legacy script's naive r_emp = 0.84). Pushing r to 0.84 inflates difference-mode χ² by 1/(1−r) = 6.25× (χ²/dof = 1.86–2.43 on EPS, −2 ln L penalty +55 to +129). At likelihood-preferred r ≈ 0.4–0.6, reducing tension below 2σ still requires an unverified net downward shift of the pair mean at t < 10⁻⁶ (joint-(α, r) LR: 1.46σ without u_92, 0.57σ with u_92).
4. **Auxiliary-figure rule-outs & c₁-explicit a_c⁻ condition:** Auxiliary figures rule out smooth wide-range HRT calibration curvature (Figs. 4 & 9), heater self-heating (Fig. 5), B⁺ = B⁻ (Fig. 15), and surface C_p (Fig. 18a). On t ≥ 10⁻⁶ at α = −0.01515, assuming c₁ = 0 or a physically natural regular-background slope |c₁| ≤ 100–500 J mol⁻¹ K⁻¹ (cf. Lipa et al. Sec. I.C's wide-range estimate c₁ ≈ 2 J mol⁻¹ K⁻¹) with higher-order RG terms above t^(2Δ−α) truncated requires a_c⁻ = −0.052 ± 0.005 and rejects a_c⁻ = −0.025 by Δχ² = +132 to +140 (>5σ holds for all |c₁| ≤ 9,166 J mol⁻¹ K⁻¹ and >3σ for |c₁| ≤ 12,306 J mol⁻¹ K⁻¹); adding a single subleading RG operator (t^Δ₂, t^(1+Δ), t^(3Δ)) at c₁ = 0 yields −0.050 ± 0.008–0.011 (Δχ² = +5.7 to +10.6, 2.3–3.1σ), while leaving c₁ completely unconstrained widens this to a_c⁻ = −0.052 ± 0.016 (raw ±0.015) with Δχ²(−0.025) = +3.2 only via a 163× cancellation at c₁ = +1.58×10⁴ J mol⁻¹ K⁻¹ (a_01 = +54.6, b_c⁻ = −13.7).

## Limits & Reproduction

Automated retrieval of the deposited 3-column raw table from `journals.aps.org` and `zenodo.org` (including `/api/records/24050416/files/codedata.zip/content`) remained blocked by HTTP 403 anti-bot challenges in our compute environment (not bypassed). The upgraded `refit_raw_epaps.py` fixes the Table II rounding bias in `r_emp`, scans r ∈ [0, 0.84] with exact Gaussian profile-likelihood r_MLE, and runs the c₁-assumption audit directly on any 3-column raw table:

```bash
python3 analysis_constraints_and_checks.py
python3 run_full_audit.py
python3 refit_raw_epaps.py --self-test
# Or on the raw EPAPS table directly:
python3 refit_raw_epaps.py path/to/LPE_Cp_040803.TXT
```
