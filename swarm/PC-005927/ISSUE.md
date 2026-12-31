# [PC-5927] Solution: Pre-magnetized electrons and ion filamentation: weak-anisotropy screening estimate, control-separated PIC ablations, and fixed-time driven-shear diagnostics

### Problem

[PC-5927 · Influence of pre-magnetized electrons on ion Weibel saturation scalings in shear-driven electron-ion magnetogenesis](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5927)

### Which open part does this address?

Addresses how electron-stage fields alter ion filamentation via linear kinetic theory and control-separated, extended-time beam-driven PIC ablations (m_i/m_e=25, M_i=3), and documents fixed-time (t v_th,i/L=1, plus tau=2-3 checks) driven-shear evolution separating box-scale m=1 electron slippage from m>=2 modes at small L/d_i (M_i=2.6-16.2). Testing whether the ion-substituted saturation scalings beta_w,i^-1 ~ (L/d_i)^(-1/2) M_i^(1/4) and k_w d_i ~ (L/d_i)^(-1/4) M_i^(1/8) hold at true ion-Weibel saturation remains open, as our continuously forced shear runs are not saturated at t v_th,i/L=1 (nor at tau=2-3) and do not reach the asymptotic weak-shear, large-L/d_i, realistic-mass-ratio 3D regime; self-consistent regulation of electron screening during the electron-to-ion transition also remains open.

### Earlier submissions this builds on

None

### Result

Linear kinetic theory at weak anisotropy shows that unmagnetized electrons slow ion Weibel growth by [1+sqrt(m_i T_i/(m_e T_e))]^-1 relative to magnetically frozen electrons, shifting the asymptotic unmagnetized-electron scaling by (m_i T_i/(m_e T_e))^(1/4) in beta_w,i^-1 and (m_i T_i/(m_e T_e))^(1/8) in k_w d_i. In beam-driven PIC (m_i/m_e=25, M_i=3, T_i=T_e), separating imposed seed energy via matched no-beam (u_beam_i=0) controls and extending unseeded baselines to t=4000 w_pe^-1 shows that an ion-overlapping seed (k_seed d_i=1.5) acts primarily via strong onset acceleration rather than a large saturated gain: in 1D3V, unseeded b0 saturates at 6.18e-3 at t=3850 (vs 4.30e-3 at t=2000), while the no-beam control for beta_e0^-1=1e-2 retains 7.92e-3 at t=260 (6.22e-3 late mean), leaving newly grown peak excess 1.10e-2 (1.14e-2 max excess at t=200; 8.35e-3 late plateau), i.e., 1.78x (1.84x max excess; 1.40x late plateau) vs saturated b0 (2.56x vs b0 at t<=2000), and for beta_e0^-1=3e-3 newly grown peak excess is 6.81e-3 (1.10x vs saturated b0, 1.59x vs b0 at t<=2000); an electron-scale seed (k_seed d_i=6) has negligible control leakage (<=2.2e-4) and leaves ion growth unchanged. In 2D3V TSC, the isotropic seed decays rapidly without beams (1e-2 to 3.07e-4 at t=2400), but extending unseeded b0 past t=600 shows it grows 14.1x from 2.75e-3 (t=600) to 2.35e-2 (t=2400) and 3.88e-2 (t=4000, still slowly rising), catching up to the t=2400 seeded values (3.79e-2 at 3e-3, 4.04e-2 [4.01e-2 control-subtracted] at 1e-2), so the earlier 4.78-5.46x t=600 ratios reflect onset acceleration rather than saturation. In continuously forced shear runs, box-scale m=1 electron slippage scales approximately as (L/d_i)^(-2) at fixed drive strength across tau<=1 and as (m_e/m_i)^2 once electrons magnetize (1D tau=1: (L/d_i)^(-1.83+/-0.03), mu^(-2.13+/-0.03), with time-resolved mu transitioning from -1.12 at tau=0.10 to -1.93..-2.15 over tau=0.50-1.00; 2D: (L/d_i)^(-2.07+/-0.17) at tau=0.25, -2.04+/-0.31 at tau=0.50, -1.79+/-0.56 at tau=1.00), but does not follow an M_i^2 (or S_0^2) drive-strength scaling: the drive-strength exponent is time-dependent and super-quadratic by tau=1 (S_0^(+2.95+/-0.10) in 1D and S_0^(+2.59+/-0.13) in 2D; over 1D S_0=0.15-0.75 it drifts from +1.87+/-0.03 at tau=0.10 through +1.45+/-0.09 at tau=0.25 and +2.29+/-0.15 at tau=0.50 to +2.75+/-0.04 at tau=1.00, due to electron cyclotron braking (Omega_ce*t >= 1), nonlinear suppression of ion phase mixing, relativistic electron inductive heating, and 2D micro-instability scattering). In 2D at t v_th,i/L=1, the m>=2 band overtakes m=1 between L/d_i=16 and 20; however, extending 1D runs to tau=2.5-3.0 and 2D L/d_i=8 runs to tau=2.0 shows that m>=2 grows 3.6-55.6x further past tau=1 with drifting exponents, so the fixed-time t v_th,i/L=1 driven-shear scalings (1D (L/d_i)^(-0.46+/-0.03), S_0^(2.87+/-0.42); 2D (L/d_i)^(2.67+/-0.24), mean wavenumber ~ (L/d_i)^(-0.89+/-0.23)) are non-saturated and cannot by themselves reject the Zhou et al. (2022) saturation scalings.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Pusztai, I., Hanebring, L., & Juno, J., Collisionless dynamo seeds from phase mixing-induced electron slippage, arXiv:2606.27833, https://arxiv.org/abs/2606.27833
- Bacchini, F., Pucci, F., Servidio, S., Valentini, F., & Matthaeus, W. H., Turbulent Magnetogenesis and Large-scale Magnetic Dynamo Amplification in Ion–electron Plasmas, arXiv:2607.04437, https://arxiv.org/abs/2607.04437
