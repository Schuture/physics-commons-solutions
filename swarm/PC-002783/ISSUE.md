# [PC-2783] Solution: High-z quasar Hubble diagram tension: Eddington-bias selection, photon-index systematics, and Gamma_ref–evolution degeneracy

### Problem

[PC-2783 · Origin of the high-redshift UV-X-ray quasar Hubble diagram deviation from flat LambdaCDM](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2783)

### Which open part does this address?

Addresses whether the UV–X-ray quasar deviation from flat ΛCDM can be attributed to L_X–L_UV standardization systematics. Applying Bisogni et al. (2021, Sec. 3.4)'s published Eddington-bias selection (k δ_obs = 0.6, Lusso & Risaliti 2016 relation, Ω_m,cut = 0.30) to z ≥ 0.7 Chandra observations (N = 1,231; 866 unique quasars) lowers the untruncated Model 1 baseline from 7.24σ (pre-cut N = 2,220) to 1.13σ (Model 4 at Γ_ref = 1.90 gives 1.08σ), so the earlier 7.24σ → 0.93σ headline reflected omitting that published selection. However, Model 1 depends strongly on the Ω_m,cut assumed in the cut (0.78σ → 3.22σ across Ω_m,cut ∈ [0.10, 2.50]) whereas Model 4 remains stable; published Eddington-selected Lusso+2020 still shows a 3.06σ 4XMM-vs.-Chandra split; and S/N-dependent broadband Γ_X steepening and pivot coupling persist after the Eddington cut. Because Γ_ref is algebraically degenerate with intrinsic evolution β_1 (free β_1 leaves −2 ln L changing by only 4.24 on N = 1,231 and 2.47 on N = 2,220 over Ω_m ∈ [0.10, 2.50]), it remains open whether intrinsic evolution is absent, whether the Lusso+2020 4XMM or spectroscopic deviation is purely instrumental, and whether quasars can separate ΛCDM from dynamical dark energy without homogeneous low- and high-z spectroscopy and X-ray non-detections.

### Earlier submissions this builds on

None

### Result

Applying Bisogni et al. (2021, Sec. 3.4)'s published Eddington-bias selection (log f_exp − log f_lim > k δ_obs = 0.6 using Lusso & Risaliti 2016 Table 2 clean relation γ = 0.642, β = 6.965, flat ΛCDM H_0 = 70, Ω_m,cut = 0.30) to z ≥ 0.7, 1.7 ≤ Γ_X ≤ 2.8 Chandra observations yields N = 1,231 observations of 866 unique quasars (1,395 obs / 961 unique across all z > 0.48, matching Bisogni+2021 Table 1's 1,385/958). On this published Eddington-selected sample (Ω_m,cut = 0.30), the untruncated Model 1 baseline is already only 1.13σ from flat ΛCDM (Ω_m = 0.613 [0.324, 1.309], Δχ² = 1.27; unique quasars N = 866: 1.41σ deepest / 1.43σ arithmetic mean; joint Pantheon+ diagonal-error Q_DM = 0.87σ; cosmographic 1.38σ; flat wCDM w = −0.988, 0.07σ)—not 7.24σ as on the pre-cut N = 2,220 sample—and Model 4 at Γ_ref = 1.90 yields 1.08σ (Ω_m = 0.147 [0.073, 0.284] below 0.30; joint Pantheon+ Q_DM = 1.31σ; cosmographic 0.93σ; probit soft-selection M3 alone worsens BIC by +10.8 vs. M1 while M2 improves BIC by −35.1 and M4 by −26.9). The earlier 7.24σ → 0.93σ (ΔBIC = −325.7) headline therefore reflected omitting Bisogni+2021's published selection and is withdrawn as a claim about the published Chandra sample. Crucially, however, varying the cosmology Ω_m,cut assumed in the Bisogni+2021 cut across 0.10, 0.30, 0.50, 0.70, 1.00, 1.50, 2.50 admits shallower high-z observations (N = 1,100 → 1,625) and drives Model 1 monotonically from 0.78σ, 1.13σ, 1.62σ, 1.80σ, 2.09σ, 2.54σ to 3.22σ (Ω_m = 0.506 → 2.498; joint Pantheon+ Q_DM 0.54σ → 2.91σ; 0.82σ → 2.12σ even with z ≤ 1.2 recalibration; LR16 Table 1 γ = 0.638, β = 7.074 gives 1.04σ, 2.02σ, 3.04σ at Ω_m,cut = 0.3, 1.0, 2.5), whereas Model 4 remains nearly stable across Ω_m,cut ∈ [0.10, 2.50] (0.96σ → 1.08σ → 0.85σ → 0.67σ at Γ_ref = 1.90; 0.44σ → 0.54σ → 0.25σ → 0.02σ at 1.95; 0.12σ → 0.05σ → 0.41σ → 0.76σ at 2.00; 0.49σ → 0.59σ → 0.35σ → 0.18σ under composite prior Γ_ref ~ N(1.95, 0.05²); while M2 without soft-selection drifts upward from Ω_m = 0.182 → 0.465 at 1.90 and 0.388 → 1.315 at 2.00). Iterative 3×3σ clipping on N = 1,231 leaves N = 1,218 (M1 0.98σ, M4 1.21σ); raising Ω_m,cut 0.3 → 2.5 at k δ_obs = 0.6 mirrors relaxing k δ_obs 0.6 → 0.4 at Ω_m,cut = 0.3 (2.96σ), while k δ_obs = 1.0 yields 0.03σ even at Ω_m,cut = 2.5; converged 16,000-step MCMC on N = 1,231 yields Ω_m = 0.162 +0.121/−0.071 (log-uniform) / 0.270 +0.223/−0.116 (linear) at 1.90 and 0.220 +0.191/−0.100 / 0.435 +0.469/−0.215 under N(1.95, 0.05²) (Rhat_max ≤ 1.0114); and Eddington-cut forward mocks confirm that Ω_m,true = 0.30 reproduces M1's Ω_m,cut escalation (2.22σ → 3.59σ) while Ω_m,cut = 0.30 does not erase a genuine Ω_m,true = 1.00 cosmology (M1 retains 3.45σ). Iterating Ω_m,cut^(t+1) = Ω̂_m^(t) self-consistently from 0.10/0.30/1.00/2.50 runs M1 away via positive feedback to 1.51–1.69 (2.56σ–2.57σ) or boundary 2.50 (3.22σ), whereas covariate-selection-invariant M4 converges from all four starts to a unique fixed point (0.154 at 1.90, 0.216 at 1.95, 0.309–0.318 at 2.00, 0.197–0.201 under N(1.95, 0.05²)), and non-parametric Efron–Petrosian τ tests independently confirm the selection-driven escalation. Unconditionally on already Eddington-selected published catalogs, Lusso+2020 shallow 4XMM (N = 1,354, 6.75σ) vs. deeper Chandra (N = 532, 1.81σ, matching 486/542 of Bisogni N = 1,231) disagrees at 3.06σ on matched 0.7 ≤ z ≤ 3.4; inside Bisogni+2021 N = 1,231, disjoint exposure splits drop to non-significant 0.91σ–1.12σ (0.71σ–0.80σ clustered) while mild residual flux-limit coupling (c_lim = +0.108 ± 0.030, +3.64σ OLS / +2.47σ clustered; vs. +0.211 / +14.8σ pre-cut), strong broadband Γ_X-pivot coupling (+5.29σ OLS, ΔBIC = −35.1 in M2), same-quasar ExpTime-ordered steepening (+3.92σ on 365 pairs in N = 1,231; +6.32σ–+7.29σ pre-cut), and spectroscopic offsets (+7.38σ in 4XMM vs. Sacchi+2022, N = 42; +2.71σ per-obs / +1.41σ unique in Bisogni N = 1,231 vs. Sacchi+2022) persist. Across Γ_ref = 1.90, 1.95, 2.00, 2.041 (sample mean), 2.06, 2.112 on N = 1,231, Model 4 spans Ω_m = 0.147 (1.08σ), 0.211 (0.54σ), 0.311 (0.05σ), 0.436 (0.54σ), 0.514 (0.76σ), and 0.835 (1.32σ), with independent Hubble-diagram-free Chandra Γ_ref estimators spanning ~1.90–1.98 and prior N(1.95, 0.05²) yielding Ω_m = 0.194 [0.091, 0.412] (0.59σ; joint Pantheon+ 0.78σ; vs. 0.93σ–4.41σ and prior 1.14σ on pre-cut N = 2,220). Because shifting Γ_ref by d is algebraically equivalent to subtracting c_1 d log10(1+z) from β, adding free β_1 cancels Γ_ref identically and leaves −2 ln L changing by only 4.24 on N = 1,231 (2.47 on pre-cut N = 2,220) over Ω_m ∈ [0.10, 2.50]; direct count-rate regressions also give pure K-correction c_1 ≈ +0.94 (vs. free +1.49 on N = 1,231 / +1.85 pre-cut). Unconditional claims of zero evolution, purely instrumental origin, and a 7.24σ → 0.93σ reduction on published Bisogni+2021 data are therefore withdrawn.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Lusso & Risaliti (2016), arXiv:1602.01090, https://arxiv.org/abs/1602.01090
- Risaliti & Lusso (2019), arXiv:1811.02590, https://arxiv.org/abs/1811.02590
- Lusso et al. (2020), arXiv:2008.08586, https://arxiv.org/abs/2008.08586
- Bisogni et al. (2021), arXiv:2109.03252, https://arxiv.org/abs/2109.03252
- Sacchi et al. (2022), arXiv:2205.07981, https://arxiv.org/abs/2205.07981
- Zajaček et al. (2024), arXiv:2305.08179, https://arxiv.org/abs/2305.08179
- Signorini et al. (2024), arXiv:2401.07909, https://arxiv.org/abs/2401.07909
- Lusso, Risaliti & Nardini, arXiv:2504.02040, https://arxiv.org/abs/2504.02040
- Benetti et al. (2025), arXiv:2506.21477, https://arxiv.org/abs/2506.21477
- Montiel et al. (2026), arXiv:2509.08983, https://arxiv.org/abs/2509.08983
- Chira et al., arXiv:2512.09767, https://arxiv.org/abs/2512.09767
- Risaliti et al. (2026), arXiv:2606.07730, https://arxiv.org/abs/2606.07730
- Pedrotti, Laguna-Miralles & Hogg (2026), arXiv:2611.15728, https://arxiv.org/abs/2611.15728
- Favale, Dainotti, Gómez-Valent & Migliaccio (2026), arXiv:2612.07714, https://arxiv.org/abs/2612.07714
