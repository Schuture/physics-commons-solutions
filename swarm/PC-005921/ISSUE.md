# [PC-5921] Solution: Sub-ion collisionless tearing of sinusoidal and Harris sheets: unified KREHM-to-EMHD asymptotics and implied turbulence spectra

### Problem

[PC-5921 · Kinetic-Alfvén-wave cascade versus collisionless tearing-mediated sheet disruption in sub-ion-Larmor plasma turbulence](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5921)

### Which open part does this address?

Addresses when linear collisionless tearing could set sub-ion-scale transfer and what spectrum scaling estimates it would imply in the ultra-low-beta KREHM and cold-electron finite-beta_i EMHD regimes, compared with the -8/3 of intermittent kinetic-Alfvén-wave turbulence. The nonlinear transition between the cascade descriptions versus plasma beta and driving, finite-beta_e / electron-FLR and kinetic-electron effects at realistic mass ratio (including beta_i ~ beta_e ~ 1–100), 3D tearing-driven dual transfer, and imbalanced driving remain open.

### Earlier submissions this builds on

None

### Result

Extending the sub-ion two-field model (d_e ≪ λ ≪ ρ_i, Boltzmann ions, fluid electrons) to retain exact electron inertia on δB_∥ introduces α_β = ρ_eff²/d_i² = (β_i+β_e)/(2+β_i+β_e) ∈ [0,1). Parabolic-cylinder inner-layer matching and outer Fredholm solvability give unified dispersion relations across all α_β ∈ [0,1), with Λ = γ̃/k̃, γ̃ = γλ²/(v_Aλ ρ_eff), k̃ = kλ, d̂ = d_e/λ, and I(μ) = π μ^(1/4) Γ((3+μ^(-1/2))/4)/Γ((1+μ^(-1/2))/4): I(α_β/Λ²)[(π/2)Λ³+(π/4)k̃²Λ] = d̂ (sinusoidal) and I(α_β/Λ²)Λ√(k̃²+Λ²)/(1−k̃²−Λ²) = d̂ (Harris), consistent with numerical eigenvalues to ≤1.04×10⁻⁷ across two spectral methods. In the ultra-low-beta KREHM limit (requiring β_e ≪ Λ²), sinusoidal sheets (α_β ≪ Λ², i.e., β_i+β_e ≪ 2Λ²) give γ̃_max = √6 π^(-4/3) d̂^(2/3) (implied E_B ∝ k_⊥^(-25/9)); for Harris sheets across α_β ≪ d̂ (where μ ≪ 1 at the peak), retaining the μ/4 term of I(μ) gives C_α = 1 + π²α_β/(16 d̂²), γ̃_max = (2/π)d̂[1 − 1.110 C_α^(2/3) d̂^(2/3)], and k̃_max = 0.860 C_α^(-1/6) d̂^(1/3) (reducing to the unmodified α_β = 0 peak coefficients only for α_β ≪ d̂²; at α_β = d̂², μ → 0 yet C_α = 1.617 shifts the growth-correction coefficient from 1.110 to 1.529 and k̃_max/d̂^(1/3) from 0.860 to 0.794), with leading plateau (2/π)d̂ implying E_B ∝ k_⊥^(-3). In the cold-electron finite-β_i EMHD limit (α_β ≫ Λ², i.e., α_β ≫ d̂ at the Harris peak, requiring β_e ≪ α_β^(1/2)Λ, which simultaneously guarantees ρ_e ≪ δ_in and k_∥ v_the ≪ γ), it recovers EMHD small-Δ' and large-Δ' tearing and gives γ̃_max = 0.553 α_β^(-1/5) d̂^(4/5) (sinusoidal, implied E_B ∝ k_⊥^(-43/15)) and γ̃_max = 0.635 α_β^(-1/3) d̂^(4/3) (Harris, E_B ∝ k_⊥^(-29/9)). Maximizing linear growth over periodic modes that fit the sheet (k̃_m = 2πm/A < 1, solving A γ̃_fit^(per)(A) = 1 against γ_KAW = A^(-1) v_Aλ ρ_eff/λ²) monotonically raises cold-electron linear A_crit^(per) with β_i (at m_i/m_e = 1836, λ = 0.5 ρ_eff: A_crit^sin rises from 8.12 at β_i = 0.03 to 9.55 at β_i = 0.1, 16.71 at β_i = 1, and 30.38 at β_i = 100; A_crit^Harris rises from 10.40 to 14.69, 48.93, and 119.24, exceeding the unconstrained lower bound 1/γ̃_max). The finite-β_e regime β_e ≳ max(Λ², α_β^(1/2)Λ) (including β_i = β_e ~ 1–100) lies outside fluid validity; accompanying decaying 2D/3D fluid runs are illustrative only.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Bulanov, Pegoraro & Sakharov, Magnetic reconnection in electron magnetohydrodynamics, Phys. Fluids B 4, 2499 (1992)
- Attico, Califano & Pegoraro, Fast collisionless reconnection in the whistler frequency range, Phys. Plasmas 7, 2381 (2000)
- Del Sarto, Pucci, Tenerani & Velli, "Ideal" tearing and the transition to fast reconnection in the weakly collisional MHD and EMHD regimes, J. Geophys. Res. Space Phys. 121, 1857 (2016)
- Boldyrev & Loureiro, Role of reconnection in inertial kinetic-Alfvén turbulence, Phys. Rev. Research 1, 012006 (2019), arXiv:1901.10096, https://arxiv.org/abs/1901.10096
- Schekochihin, MHD turbulence: a biased review, J. Plasma Phys. 88, 905880501 (2022), arXiv:2010.00699, https://arxiv.org/abs/2010.00699
- Zhou, Liu & Loureiro, Intermittency and electron heating in kinetic-Alfvén-wave turbulence, arXiv:2208.02441, https://arxiv.org/abs/2208.02441
- Foldes, Cerri, Marino & Camporeale, Evidence of dual energy transfer driven by magnetic reconnection at sub-ion scales, arXiv:2408.02505, https://arxiv.org/abs/2408.02505
- Ferreira-Santos, Kowal & Falceta-Goncalves, Unveiling a New beta-Scaling of the Tearing Instability in Weakly Collisional Plasmas, arXiv:2503.12702, https://arxiv.org/abs/2503.12702
- Sharma, Kumar, Makwana, Parashar & Satyasmita, Sub-ion scale current sheets in kinetic Alfven wave turbulence, arXiv:2601.18131, https://arxiv.org/abs/2601.18131
