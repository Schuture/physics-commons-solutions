# [PC-5496] Solution: Relaxation-time choice for PIB channel-flow pressure drop: single-time versus multimode mFENE-CR tests on 10 digitized curves

### Problem

[PC-5496 · Physical criterion for selecting the characteristic polymer relaxation time in mixed shear-extensional channel flows](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5496)

### Which open part does this address?

It addresses whether a rheometry-based relaxation-time choice predicts pressure drop across contraction and contraction–expansion geometries, and whether more than one mode is needed. A validated selection rule remains open: on identical converged pressure-drop points, single-time λ_N1 outperforms or ties the SAOS-fitted 3-mode mFENE-CR model while missing capillary-breakup onset and steady axisymmetric ΔP > 1, neither single-time nor 3-mode mFENE-CR passes every geometry under a uniform threshold, and full 3D finite-polymer-concentration viscoelastic simulations and high-Weissenberg sharp-corner resolution are still missing.

### Earlier submissions this builds on

None

### Result

In zero-ΔP-tuned mFENE-CR tests against 10 digitized pressure-drop curves (2 PIB fluids) from Hu et al., scoring all four models on the identical 59 converged points (9 datasets, rhs_rel < 5×10⁻³) shared by λ_z, 0.33λ_z, λ_N1 and an SAOS-fitted 3-mode Prony spectrum gives pooled reduced χ² of 29.66, 4.16, 2.34 and 4.11, respectively (dataset-mean RMSE 0.1932, 0.0953, 0.0721 and 0.1008); excluding the Fluid 2 axisymmetric contraction–expansion set (57 points, 8 datasets), pooled reduced χ² is 16.00, 3.44, 2.03 and 2.03 (mean RMSE 0.0654 for λ_N1 vs 0.0752 for the 3-mode fit). On the 75 converged points (all 10 datasets) shared pairwise by λ_N1 and the 3-mode fit, pooled reduced χ² is 6.85 versus 7.60 (3.34 vs 3.35 without Fluid 2 axisymmetric); with unconverged runs included across all 90 points, it is 326.61, 9.13, 15.48 and 38.08. Thus on pressure drop alone, single-time λ_N1 does better than or ties the 3-mode fit, and no tested model passes all geometries under a uniform threshold (χ²_red ≤ 3 and RMSE ≤ 0.10: 5/9 for λ_N1 and 6/9 for 3-mode on the 9 shared datasets, 5/10 for both on the 10 pairwise datasets). Any case for multiple modes rests on the three unfitted rheological tests not used in the SAOS fit (Fluid 1 capillary-breakup onset and Fluid 1/2 high-shear Ψ₁), with the two SAOS sets reported separately as fit quality (log₁₀-RMSE 0.139/0.022 for the 3-mode fit vs 0.215/0.289 for 1-mode Prony-1). Within shear-viscosity-matched mFENE-CR under moderate tolerances (capillary-breakup onset within 25% of 2.80 s⁻¹, high-shear Ψ₁ log₁₀-RMSE ≤ 0.20), the 3-mode fit passes 3/3 unfitted tests (CaBER onset 2.53 s⁻¹, Ψ₁ 0.149/0.093; unfitted worst-case log₁₀-error 0.149), whereas fixed single-time mFENE-CR models (λ_z, 0.33λ_z, λ_N1) pass 1/3 each, SAOS-fitted 1-mode Prony-1 passes 2/3 (missing CaBER onset at 11.96 s⁻¹), and parameter-free θ-Zimm 4 and 8 pass 1/3 (θ-Zimm 8 misses Fluid 1 Ψ₁ at 0.201 vs 0.20); recomputing the threshold-free unfitted worst-case log₁₀-error over all single constant mFENE-CR times at fixed measured η_p gives ≥0.222 on the two Fluid 1 unfitted tests (and identically over all three unfitted tests for independent λ₁, λ₂) and ≥0.321 under a consistent c·λ_z scaling across both fluids (freeing η_p away from measured 0.804 Pa·s drops it to 0.083 at 0.44 Pa·s by violating zero-shear polymer viscosity by 45%). Single-time FENE-P(λ_z) is excluded from the shear-viscosity-matched mFENE-CR comparison because it mismatches steady shear viscosity (RMSE 0.080 Pa·s vs Carreau 0.026 Pa·s on Fluid 1; 0.120 Pa·s vs Carreau on Fluid 2, shifting even the pure-viscous smooth 4:1 baseline by −5.2% and −7.0%), fits SAOS poorly (0.820/0.960), and fails pressure drop on identical converged points (pooled χ²_red 38.69 on 49 shared points vs 2.32 for λ_N1 and 2.27 for 3-mode; 56.30 on 52 shared points vs 2.21 and 2.89; 208.81 across its 9 simulated datasets / 81 points); on the three unfitted rheological tests alone, FENE-P(λ_z) passes 2/3 (CaBER 2.27 s⁻¹, Fluid 1 Ψ₁ 0.196) and misses Fluid 2 Ψ₁ narrowly (0.208 against the 0.20 cutoff; worst-case 0.208), so its failure on that set depends on the chosen cutoff (passing 3/3 at ≥0.21). Under a stricter Ψ₁ tolerance (log₁₀-RMSE ≤ 0.10), no model passes 3/3: the 3-mode mFENE-CR fit passes 2/3 and fails Fluid 1 Ψ₁ (1.38× mean, 1.87× max), while FENE-P(λ_z) passes 1/3. Analytically, for the continuous Zimm Eq. (D1) and equal-modulus discrete θ-Zimm and Rouse spectra computed, zero-shear λ_N1,0/λ_z is bounded below by 0.33, 0.460 and 0.658, respectively (whereas general unconstrained linear mode superposition can yield λ_z/λ_N1,0 ≈ 10).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Hu, Hwang, Boyko & Stone (2026), arXiv:2607.10973v3, https://arxiv.org/abs/2607.10973
- Mahapatra, Ruangkriengsin, Stone & Boyko (2025), arXiv:2409.08150, https://arxiv.org/abs/2409.08150
- Kedem, Mahapatra & Boyko (2026), arXiv:2510.07166, Phys. Rev. Fluids 11, 043303, https://arxiv.org/abs/2510.07166
