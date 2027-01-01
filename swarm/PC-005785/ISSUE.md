# [PC-5785] Solution: Electron–ion heating in hot accretion flows: linear semirelativistic Vlasov–Maxwell cascade and anisotropy-driven exchange estimates

### Problem

[PC-5785 · Electron and ion heating and equilibration in jet-producing radiatively inefficient accretion flows](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5785)

### Which open part does this address?

Addresses both the direct heating partition and collisionless equilibration as functions of magnetization σ_i and β_i, using linear and quasilinear theory. Nonlinear saturation, nonlinear compressive slow-mode cascades, reconnection, nonthermal particles, imbalanced turbulence and the oblique wave power that decides whether low-β_i magnetized flows equilibrate on the inflow time remain open and call for 3D relativistic PIC simulations.

### Earlier submissions this builds on

None

### Result

In a balanced, critically balanced Alfvénic cascade with linear semirelativistic Vlasov–Maxwell damping (Howes 2010 cascade constants), Q_i/Q_e = 2.019 at β_i=10, T_i/T_e=1, θ_e=19.13, compared with 2.109 from the Gorbunov et al. (2025) PIC fit and 8.63 from the nonrelativistic Howes formula; for the least-damped, δB_∥-dominated aperiodic compressive slow mode (generalizing Eq. 190 of Schekochihin et al. 2009: ω/(k_∥ v_ti) = −0.0532i at θ_e=10⁻³ and −0.0460i at θ_e=19.13 for β_i=10, T_i/T_e=1), the low-frequency electron transit-time-damping share rises from 0.023 to 0.160 (≤0.066 at T_i/T_e=10), remaining ion-dominated. Quiescent Balescu–Lenard exchange is 0.977–0.992 of the Coulomb rate (ln Λ=20). In a quasilinear marginal-stability closure (f_B=0.3, α(H/R)²=0.016, η_rad=0.1, ln Λ=20), ν_aniso/ν_Coul scales as ṁ⁻¹: across the 36 computed states with σ_i≥10⁻², the fastest linear mode beats Stepney–Guilbert Coulomb in 36/36 states for Sgr A* (ṁ=10⁻⁸; 34.0–7.89×10⁷×, 1/36 below 10²×) and 35/36 states for M87* (ṁ=10⁻⁶; 0.340–7.89×10⁵×, falling to 0.340× at β_i=0.5, σ_i=10⁻², T_i/T_e=30, θ_e=0.153 and below 10²× in 7/36 states with θ_e≤1.53), while at σ_i=10⁻⁴ (20 states) it drops below Coulomb in 5/20 Sgr A* and 14/20 M87* states. Relative to the inflow rate, the fastest mode stays below unity at T_i/T_e≥10 (ν/Ω_in≤0.182 in the computed cases), whereas a growth-rate-matched 30° oblique ion-cyclotron channel exceeds Coulomb across all 36 σ_i≥10⁻² states (1.62×10³–6.50×10⁸× in Sgr A*; 16.2–6.50×10⁶× in M87*) and reaches ν/Ω_in = 0.94–1.37 at β_i≤1.5, σ_i=0.1–0.5, T_i/T_e=10.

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
