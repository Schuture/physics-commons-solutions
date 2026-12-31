# [PC-1308] Solution: Reduced 4-ODE model of flux-rope coalescence, tested on 2D resistive, Hall-MHD and 10-moment simulations (no PIC)

### Problem

[PC-1308 · Coupling local collisionless reconnection to global flux-rope coalescence](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1308)

### Which open part does this address?

Addresses how local rate, island convergence, flux pileup and rebound couple in 2D fluid and 10-moment models with the local rate supplied as input (or Sweet–Parker resistive closure), establishing the exact local-to-global decomposition, window-dependent apparent scaling, 10-moment heating suppression, and an explicit test of where a 4-ODE model does and does not improve on simple interpolation and amplitude-shifted references (showing gain on resistive $S_\lambda$-dependent pileup and rebound at fixed `pert=0.10`, while exposing peak-rate, fixed-amplitude timing, and multi-amplitude scaling limitations). Still open: kinetic PIC validation, prediction of the local rate, local $B_{m,\rm up}/n_X$ and amplitude/impact-energy coupling for $B_{m,\max}$, $E_R^{\rm pk}$, and rebound, ion pressure-tensor heating in the reduced model, resolved large-$\Lambda$ and higher-$S$ runs, guide field, other beta, and 3D.

### Earlier submissions this builds on

None

### Result

For 2D Fadeev island coalescence (eps=0.4, n_b=0.2, beta_0=1, no guide field), a 4-ODE model for separation, velocity, reconnected flux and sheet thickness is calibrated (6 scalars) on 3 pert=0.10 runs (q256_hmhd_L2p5, q512_hmhd_L10, q512_res_S500; flagging grid-broadened q256_hmhd_L10 at delta/dx=1.07, verifying q512_res_S500 against q768_res_S500 to <1.5%, and noting q512_hmhd_L10 has delta/dx=1.30 < 2). In Mode A, each run's measured local rate R_act is supplied uniformly to all runs including resistive (with hybrid Mode A-SP and leakage-free blind Mode B using Sweet–Parker 1.25/sqrt(S vAm) for resistive runs reported separately). Withdrawing "resolved" for marginal q512_res_S1e3 (delta/dx=1.26) and extending S=1000 to q1024_res_S1e3 (delta/dx=2.18; 5–6.7x smaller increments from q512: E_R^pk 0.411→0.329→0.246→0.231, rebound 0.00→0.094→0.419→0.484 lambda), we compare against both a pert-blind reference Ref-Base (log-Lambda interpolation of Hall training runs; copy of q512_res_S500 for resistive) and a leakage-free amplitude-aware reference Ref-LinShift (shifting the pert=0.10 training trajectory by -ln(pert/0.10)/(gamma_tr t_A) with exact geometric phi_0(pert)/phi_0(0.10) scaling). On the two fixed-amplitude pert=0.10 held-out runs [q512_hmhd_L5, q1024_res_S1e3], Ref-Base has the lower RMSE than Mode A on peak time (0.029 vs 0.045 t_A; although Mode A is closer on q512_hmhd_L5 alone, 0.004 vs 0.040 t_A), 1.0 t_A mean rate (0.019 vs 0.023; on q512_hmhd_L5 alone 0.001 vs 0.021), peak rate (0.054 vs 0.106), and 1.5 t_A mean rate (0.025 vs Mode A 0.029; Mode A-SP/B achieve 0.018); Mode A beats Ref-Base on pert=0.10 only on peak pileup (0.077 vs 0.097 B_0) and resistive rebound (0.062 vs 0.259 lambda; Mode A-SP/B 0.157), both from q1024_res_S1e3. On clean3_best [q512_hmhd_L5, q256_hmhd_L5_p005, q1024_res_S1e3] (t_pk 0.037 vs 0.144 t_A, 1.0 t_A mean 0.020 vs 0.068, pileup 0.065 vs 0.081 B_0, rebound 0.051 vs 0.211 lambda; Ref-Base wins on peak rate 0.057 vs 0.200 and 1.5 t_A mean 0.022 vs 0.036) and on the Hall-only subset [q512_hmhd_L5, q256_hmhd_L5_p005] (t_pk 0.003 vs 0.176 t_A, 1.0 t_A mean 0.018 vs 0.081; Ref-Base wins on pileup 0.021 vs 0.028, 1.5 t_A mean 0.015 vs 0.032, and peak rate 0.052 vs 0.240; rebound untested), the gain over Ref-Base in t_pk and 1.0 t_A mean rate comes from q256_hmhd_L5_p005, whose amplitude Ref-Base cannot take as input. Extending to 7 changed-amplitude runs (6 new runs spanning pert in {0.02, 0.05, 0.20} at HMHD Lambda=5, 2.5 and resistive S=500, plus resolution checks q512_hmhd_L5_p005 at delta/dx=2.12 within <=1.0% of q256, q768_res_S500_p005 at delta/dx=2.24 within <=0.5% of q512, and q768_res_S500_p020 at delta/dx=2.27 within <=0.6% of q512), Mode A does not robustly beat Ref-LinShift: with full pre-collision training rate gamma_tr=0.237, Ref-LinShift already beats Mode A on clean3_best in t_pk (0.025 vs 0.037), 1.0 t_A mean (0.020 vs 0.020), 1.5 t_A mean (0.024 vs 0.036), and peak rate (0.057 vs 0.200); with late pre-collision gamma_tr=0.186, Ref-LinShift outperforms Mode A on all 6 metrics across the 7 changed-amplitude runs (t_pk 0.056 vs 0.085 t_A, 1.0 t_A mean 0.010 vs 0.016, 1.5 t_A mean 0.011 vs 0.020, pileup 0.093 vs 0.119 B_0, peak rate 0.083 vs 0.234, rebound 0.265 vs 0.308 lambda), and the 4-ODE predicts the wrong sign for amplitude trends in pileup, peak rate, and resistive rebound (q512_res_S500 rebound rises 0.000→0.118→0.809 lambda across pert=0.05, 0.10, 0.20 in PDE vs 0.106→0.107→0.000 lambda in Mode A). In the Hall-MHD sweep, the fitted exponent of mean global rate versus Lambda shifts continuously with averaging window from -0.823 (0.8 t_A) to -0.003 (2.5 t_A) on q256 Lambda in [2.5, 20] (upper values under-resolved) and from -0.846 to +0.003 on best-resolved Lambda in [2.5, 10].

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Ng et al. (2015), arXiv:1511.00741v1, https://arxiv.org/abs/1511.00741v1
- Stanier et al. (2017), arXiv:1611.05933v1, https://arxiv.org/abs/1611.05933v1
- Cassak et al. (2017), arXiv:1708.03449, https://arxiv.org/abs/1708.03449
- Ji et al. (2022), arXiv:2202.09004, https://arxiv.org/abs/2202.09004
- Liu et al. (2025), arXiv:2406.00875, https://arxiv.org/abs/2406.00875
- Huang (2026), arXiv:2604.18787v2, https://arxiv.org/abs/2604.18787v2
- Makwana et al. (2018), doi:10.1063/1.5037774, https://doi.org/10.1063/1.5037774
