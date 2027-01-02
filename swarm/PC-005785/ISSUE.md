# [PC-5785] Solution: Electron–ion heating in hot accretion flows: linear semirelativistic Vlasov–Maxwell cascade and anisotropy-driven exchange estimates

### Problem

[PC-5785 · Electron and ion heating and equilibration in jet-producing radiatively inefficient accretion flows](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5785)

### Which open part does this address?

Addresses both the direct heating partition and collisionless equilibration as functions of magnetization σ_i and β_i, using linear and quasilinear theory. Nonlinear saturation, thermalization of reversible growing-wave work, nonlinear compressive slow-mode cascades, reconnection, nonthermal particles, imbalanced turbulence and the oblique wave power that decides whether low-β_i magnetized flows equilibrate on the inflow time remain open and call for 3D relativistic PIC simulations.

### Earlier submissions this builds on

None

### Result

In a balanced, critically balanced Alfvénic cascade with linear semirelativistic Vlasov–Maxwell damping (Howes 2010 cascade constants), Q_i/Q_e = 2.019 at the reference state β_i=10, T_i/T_e=1, θ_i=1/96, θ_e=19.13, compared with 2.109 from Gorbunov et al. (2025) Eq. (8) evaluated using the modeled Maxwell–Jüttner enthalpy gyroradius ratio ρ_i/ρ_e = √(μ (T_i/T_e) h_i/h_e) = 4.96 (an Eq. (8) estimate rather than a simultaneous PIC state) and 8.63 from the nonrelativistic Howes formula. Across the 114-point (β_i, σ_i, T_i/T_e) grid (β_i∈[0.03,30], σ_i∈[10⁻⁵,5], θ_i≤0.30, T_i/T_e∈[1,10]), a repaired 5-parameter Howes-anchored prescription (dropping the c_v(1−M)² term and restoring exact Howes c_2=1.6/τ so Q_i/Q_e ≡ 1 holds identically at M=0, T_i=T_e for all β_i and v_A/c and Howes 2010 Eq. 3 holds identically at M=1 for all T_i/T_e≥1) achieves RMS(|Δf_e|)=0.0309 (max 0.131; 12-point OOS RMS 0.0481). For the least-damped, δB_∥-dominated aperiodic compressive slow mode (generalizing Eq. 190 of Schekochihin et al. 2009: ω/(k_∥ v_ti) = −0.0532i at θ_e=10⁻³ and −0.0460i at θ_e=19.13 for β_i=10, T_i/T_e=1), the low-frequency electron transit-time-damping share rises from 0.023 to 0.160 (≤0.066 at T_i/T_e=10), remaining ion-dominated. Quiescent Balescu–Lenard exchange is 0.977–0.992 of the Coulomb rate (ln Λ=20). In a marginal-stability shear-work closure (f_B=0.3, α(H/R)²=0.016, η_rad=0.1, ln Λ=20) using exact relativistic anisotropic ion kinetic energy u_i^rel = n m_i c²⟨γ_i−1⟩ (reducing rates by up to 21.8% on the lower-threshold branch and 23.7% on 30° oblique EMIC relative to half the pressure trace), ν_aniso/ν_Coul scales as ṁ⁻¹. Selecting the lower-threshold branch (EMIC_∥ vs Mirror at γ_crit=3×10⁻³Ω_ci, with each channel evaluated at 1.15× its own critical anisotropy A_crit; audited to also grow faster at common A_i=1.15 A_low in 54/56 states, with EMIC_∥ overtaking Mirror at 2/56 β_i=5 boundary states including (5,0.01,3) at A_i=0.331636) and separating conditional total growing-wave work (requiring thermalization of reversible sloshing/Boltzmann compression work) from linear resonant electron heating: across the 36 σ_i≥10⁻² states (21 EMIC_∥ + 15 Mirror), lower-threshold conditional work beats Stepney–Guilbert Coulomb in 36/36 Sgr A* states (ṁ=10⁻⁸; 33.85–6.17×10⁷×, 1/36 <10²×) and 35/36 M87* states (ṁ=10⁻⁶; 0.3385–6.17×10⁵×, 1/36 <1× at β_i=0.5, σ_i=10⁻², T_i/T_e=30 and 8/36 <10²×), whereas linear resonant heating is identically zero in all 17 T_i/T_e≥3 EMIC_∥ states (19/21 EMIC_∥ below Coulomb) but beats Coulomb in all 15/15 Mirror states (2.06×10³–4.56×10⁷× Sgr A*; 20.6–4.56×10⁵× M87*, 2/15 <10²×; 17/36 overall resonantly above Coulomb). At σ_i=10⁻⁴ (20 states), lower-threshold conditional work drops below Coulomb in 5/20 Sgr A* and 14/20 M87* states (resonant: 11/20 Sgr A*, 15/20 M87*, 11/20 zero). Relative to inflow at T_i/T_e≥10, the lower-threshold branch stays strictly sub-inflow under both conditional work (ν/Ω_in ≤ 0.142) and resonant heating (≤ 0.080 in Mirror; 0 in EMIC_∥). Evaluated at 1.15 A_{obl30}, the 30° oblique EMIC channel beats Coulomb in all 36/36 σ_i≥10⁻² states under both conditional work (1.62×10³–4.96×10⁸× Sgr A*; 16.2–4.96×10⁶× M87*) and resonant heating (1.39×10³–4.58×10⁸× Sgr A*; 13.9–4.58×10⁶× M87*), reaching ν/Ω_in = 0.851–1.133 (conditional work) and 0.642–0.935 (resonant) at β_i≤1.5, σ_i=0.1–0.5, T_i/T_e=10.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Gorbunov, E. A., Bacchini, F., Zhdankin, V., Werner, G. R., Begelman, M. C., & Uzdensky, D. A., ApJL 982, L28, arXiv:2410.02872, https://arxiv.org/abs/2410.02872
- Howes, G. G., MNRAS 409, L104, arXiv:1009.4212, https://arxiv.org/abs/1009.4212
- Kawazura, Y., Schekochihin, A. A., Barnes, M., et al., PRX 10, 041050, arXiv:2004.04922, https://arxiv.org/abs/2004.04922
- Satapathy, K., Psaltis, D., & Özel, F., ApJ 969, 100, arXiv:2402.14089, https://arxiv.org/abs/2402.14089
- Schekochihin, A. A., Cowley, S. C., Dorland, W., Hammett, G. W., Howes, G. G., Quataert, E., & Tatsuno, T., ApJS 182, 310, arXiv:0704.0044, https://arxiv.org/abs/0704.0044
- Adkins, T., Meyrand, R., & Squire, J., Turbulent heating in collisionless low-beta plasmas: imbalance, Landau damping, and electron-ion energy partition, arXiv:2504.16177, https://arxiv.org/abs/2504.16177
- Sironi, L., & Narayan, R., ApJ 800, 88, arXiv:1411.5685, https://arxiv.org/abs/1411.5685
- Sironi, L., ApJ 800, 89, arXiv:1411.6014, https://arxiv.org/abs/1411.6014
- Stepney, S., & Guilbert, P. W., MNRAS 204, 1269 (1983)
