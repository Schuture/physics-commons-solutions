# [PC-4848] Solution: Ion-acoustic instability thresholds and a conditional heating-based estimate for anomalous reconnection drag (electrostatic Vlasov–Poisson)

### Problem

[PC-4848 · Role of ion acoustic waves in anomalous reconnection dissipation across ion-to-electron temperature regimes](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4848)

### Which open part does this address?

Addresses which ion temperature, charge, velocity distribution and drift allow linear ion-acoustic growth, and estimates when the waves mainly heat ions rather than supply appreciable reconnection electric field. Nonlinear persistence, the saturation heating level in 3D, and self-consistent electromagnetic reconnection at realistic c/v_Ai, m_i/m_e and L/d_i remain open.

### Earlier submissions this builds on

None

### Result

For unmagnetized electrostatic Vlasov–Poisson plasmas, numerical linear thresholds (m_i/m_e=1836) give u_d,crit/v_te=1.337 for H+ versus 0.0189 for Ar18+ at T_i/T_e=1; for cold+hot H+ ions with T_h=T_e, any real marginal root satisfies the drift-screened necessary condition theta_c,eff(u_d) < 0.285 (no universal static theta_c,eff(0) iff cutoff), with u_d,crit/v_te falling to 0.468 at f_c=0.01 and 0.147 at f_c=0.05 for T_c/T_e=0.001; at T_i/T_e=0.1, u_d,crit/c_s0 is 2.75 (Maxwellian electrons), 6.31 (kappa=2.5), 1.82 (3D flat-top, p=5) and 7.06 (1D flat-top, p=5). A momentum–thermal-energy balance identity gives a conditional estimate—not an exact bound—for mean anomalous field over reconnection field (with no explicit c/v_Ai dependence and scaling as d_i/L_dr) that requires Delta P_w,x=0, negligible bulk ion drift energy, a heating cap Delta T_i/(Z T_e0) (e.g. ~0.10–0.25 when T_e ~ T_e0, though strong-drive 1D runs with electron heating reach ~0.45), and a lower scale on v_ph,eff/c_s0 of at least ~1.0–1.6 for single-species oblique-mode estimates (neither closure is established: weak-drive 1D runs give 0.82, 0.64 and 0.42 due to unquenched growing-wave ion sloshing equipartition when Delta P_w,x > 0, and the magnetotail cold-ion branch has linear phase speed ~0.32 c_s0 at f_c=0.1, T_c=0.01 Z T_e). With consistent densities for Li et al.'s Harris setup (E_ref=0.2 v_Ai0 B_0/c, L_dr=8 d_i0, d=2, alpha_sat=0.10), the conditional estimate is 0.0365–0.0504 at n_0 (0.0419 at exact 2D oblique-cone 1.045 c_s0, 0.0504 at 1D 0.868 c_s0) and 0.0815–0.1128 at n_b=0.2 n_0 (0.0936 at 2D oblique-cone, 0.1128 at 1D; halving for d=1), consistent in order of magnitude with small-to-modest averaged drag rather than quantitatively explaining their near-zero PIC value. Matching each regime's exact Part 1 1D and d-dimensional oblique-cone phase speed gives 0.0557 (3D, 1.28 c_s0) / 0.0813 (1D, 0.88 c_s0) (sensitivity 0.037–0.166) for in-plane drive with theta=0.02, beta_e=0.2, L_dr=10 d_i, 0.00024–0.00034 (sensitivity 0.00016–0.00057) at L_dr=10^3 d_i, and 0.0442 (3D narrow cone, 0.350 c_s0) / 0.0484 (1D, 0.320 c_s0) (sensitivity 0.0044–0.121) for magnetotail cold-ion X-point stagnation (f_c=0.1, T_c=0.01 Z T_e, beta_e=0.2, delta=2 d_e).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- H. Ji, J. Yoo, W. Fox, M. Yamada, M. Argall, J. Egedal, Y.-H. Liu and R. Wilder, Laboratory Study of Collisionless Magnetic Reconnection, Space Sci. Rev. 219, 76 (2023), https://arxiv.org/html/2307.07109
- Z. Liu, R. White, M. Francisquez, L. M. Milanese and N. F. Loureiro, A two-dimensional numerical study of ion-acoustic turbulence, J. Plasma Phys. 90(1), 965900101 (2024), https://arxiv.org/html/2309.05563
- D. Li, Z. Liu and N. F. Loureiro, Role of ion acoustic instability in magnetic reconnection, J. Plasma Phys. 92, E20; arXiv:2505.08983, https://arxiv.org/html/2505.08983
- R. Nakamura et al., Outstanding questions and future research of magnetic reconnection, Space Sci. Rev. 221, 17 (2025), https://arxiv.org/html/2407.09670
- Velocity-space signatures of energy transfer for ion-acoustic instabilities, A&A (2026), https://doi.org/10.1051/0004-6361/202558111
- T. Kalin, Computational evidence for Continuity and spatial averaging in ion-acoustic reconnection diagnostics, Zenodo 23782239 (2026)
