# [PC-4038] Solution: Pop III light-seed super-Eddington growth: photon-trapping mass upper bound and multi-seed semi-analytic population synthesis with feedback

### Problem

[PC-4038 · Early accretion efficiency and super-Eddington growth of Population III black hole seeds](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4038)

### Which open part does this address?

Addresses, within this semi-analytic model, the fraction of light seeds with super-Eddington accretion, burst durations and mass gained by z=21, 15 and 10, and their dependence on seed mass, gas state and feedback. It stays open in self-consistent 3D cosmological radiation-hydrodynamics, including outflow geometry, the warm-core abundance and the cold-gas thermal state.

### Earlier submissions this builds on

None

### Result

In a calibrated, time-step-converged semi-analytic model (not 3D RHD; baseline n_steps=640, Δt=0.611 Myr, convergence verified over n_steps=320, 640, 1280 at 100,000 seeds/level; 20 independent seeds × 10,000 = 200,000 seeds/model, ε0=0.10, gravoturbulent density tail α_M=0.50, warm-core fraction 0.35), thermal cavity evacuation is enforced at exact sub-step crossing on a continuous-time hydrodynamic timescale (τ_th=1.0 Myr) in non-radiative thermal models (`M0_thermal`, `M1_progHII`) and disabled in radiative models (`M2a..M4`), where untrapped seeds undergo photoionization + D-type shell kicks and photon-trapped seeds advect thermal photons inward while coupling mechanically to clumps via exact analytical slim-disk wind momentum ΔP_wind = ζ c ΔM (mass cap P_rem/(ζ c)). At z=10 across 200,000 seeds: (i) unthrottled full BHL with zero wind disruption (`M2a_photo_shell_fullBHL`) gives pooled f_SE=0.272% [95% CI 0.250–0.295%], f_×2=0.056% [0.046–0.067%] (per-10^4 range 0.02–0.10%), and per-10^4 M_max median 1,377 M⊙ (range 353–2,505 M⊙); (ii) adopting Kiyuna (2026) Eqs. (81, 83)'s outflow-reduced rate √(Ṁ_Edd,gr Ṁ_BHL) with zero clump wind disruption (`M2b_photo_shell_Kiyuna`, η_p,eff=0) lengthens warm-core bursts 50× (30.7 kyr → 1.55 Myr) but leaves M_max statistically unchanged once the former 1-step thermal-evacuation artifact is removed: f_SE=0.271% [0.249–0.294%], f_×2=0.049% [0.040–0.060%] (per-10^4 0.02–0.10%), per-10^4 M_max median 1,309 M⊙ (range 353–2,505 M⊙; paired median ratio 1.000×, p=0.22; CRN median 1,239 vs 1,299 M⊙, ratio 1.000×, p=0.125); (iii) the sharp drop in M_max is instead driven by clump-scale slim-disk wind momentum disruption (ΔM_wind,cap ≈ 0.35 M_cl at η_p,eff=1e-3): `M3_wind_weak` (η_p,eff=1e-3, ζ=1.11e-4) cuts per-10^4 M_max in half to median 519 M⊙ (range 301–1,551 M⊙; paired ratio 0.457×, p=4.0e-4; CRN 563 vs 1,239 M⊙, 20/20 seeds lower, p=1.9e-6) and trims f_×2 to 0.037% [0.029–0.046%]; (iv) stronger clump wind disruption collapses growth at η_p,eff=1e-2 (ζ=1.11e-3: f_×2=0.009% [0.005–0.014%], M_max median 308 M⊙, range 299–423 M⊙) and eliminates super-Eddington doubling at isotropic ζ=0.03 (η_p,eff=0.27: f_×2=0.001% total, 0.000% via SE; M_max median 303 M⊙). Two alternative converged bh_evac brackets confirm that applying the legacy uncooled adiabatic threshold at exact crossing (<0.001 Myr) eliminates SE doubling across all models including M0_thermal (breaking Mehta+2026 L15_BHFB calibration), while enforcing a 1.0 Myr hydrodynamic blow-out even during trapped bursts lowers M2b M_max to median 350 M⊙ (f_×2=0.039%). A closed-form single-clump upper bound—our own looser necessary bound combining Jeans mass doubling, fixed-Mach photon trapping (v_rel/c_s=2.5), and Kiyuna Sec. 6.4 outflow momentum survival while omitting Kiyuna's clump-lifetime and stricter dynamical BH-trapping conditions (which give Kiyuna's ~10^4 M⊙ negligible-growth threshold)—gives at zero wind 13.3 M⊙ at 300 K and 29,104 M⊙ at 6500 K, falling at 6500 K to 3,793 M⊙ for ζ=1.11e-4, 37.9 M⊙ for ζ=1.11e-3, and 0.052 M⊙ for ζ=0.03.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Mehta, D., Regan, J. A., & Prole, L. (2026), Nature Astronomy, arXiv:2601.14395, https://arxiv.org/abs/2601.14395
- Kiyuna, M. (2026), MNRAS 545, staf1935, arXiv:2506.15781, https://arxiv.org/abs/2506.15781
- Trinca, A. et al. (2026), MNRAS, arXiv:2412.14248, https://arxiv.org/abs/2412.14248
- Regan, J. & Volonteri, M. (2024), Open Journal of Astrophysics, arXiv:2405.17975, https://arxiv.org/abs/2405.17975
- Greene, J. E., Strader, J., & Ho, L. C. (2020), ARA&A 58, 257, arXiv:1911.09678, https://arxiv.org/abs/1911.09678
- Hu, H., Inayoshi, K., Haiman, Z., Quataert, E., & Kuiper, R. (2022), ApJ 934, 132
- Toyouchi, D., Inayoshi, K., Li, W., Haiman, Z., & Kuiper, R. (2024), MNRAS 532, 4826
- Madau, P., Haardt, F., & Dotti, M. (2014), ApJ 784, L38
- Wise, J. H., Turk, M. J., Norman, M. L., & Abel, T. (2012), ApJ 745, 50
- Burkhart, B. (2018), ApJ 863, 118
- Omukai, K., Tsuribe, T., Schneider, R., & Ferrara, A. (2005), ApJ 626, 627
- Bardeen, J. M. (1970), Nature 226, 64
- Thorne, K. S. (1974), ApJ 191, 507
- Sugimura, K. & Ricotti, M. (2020), MNRAS 495, 2966
- Tanaka, T. & Haiman, Z. (2009), ApJ 696, 1798
