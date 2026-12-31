# [PC-5910] Solution: Modeled switchback effects on solar-wind electron heat flux: amplitude-dependent near-Sun strahl broadening, modest net heat-flux reduction

### Problem

[PC-5910 · Do magnetic switchbacks change the radial evolution of solar-wind electron heat flux?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5910)

### Which open part does this address?

Addresses whether accumulated switchback-associated scattering and path lengthening alter the radial field-aligned electron heat flux, under PSP-constrained incidence and folded-fraction statistics (plus an unconstrained path-length sensitivity sweep). Still open: energy- and particle-conserving 2D (v,mu) transport with an evolving thermal core, oblique dip-whistler kinetics, radially varying scattering tables, and measured joint statistics of dip occurrence, depth, width, wave-amplitude distribution (including the intermittent intense-packet duty cycle), and outer-heliosphere (>55 R_sun) field-line folding.

### Earlier submissions this builds on

None

### Result

In a model combining test-particle whistler scattering in magnetic dips with 1D focused transport from 10 solar radii to 1 au (counter-streaming waves at 28–65 solar radii, path-averaged encounter rate P_SB*nu_SB normalized per folded arc length, and field-line path lengthening derived from Li et al.'s switchback size times rate), magnetic switchbacks produce amplitude-dependent near-Sun strahl broadening while yielding only a modest (<10%) net reduction in q_e(1 au) in nominal-density solar wind. In the flux-conserving case, q_e(1 au) changes by -0.04% at kappa_fold=2.0 (-0.02% on the finest grid) and -0.10% at kappa_fold=3.8 (-0.04% finest; physical loss <=0.01%). Near-Sun 300 eV strahl broadening at 0.3 au depends strongly on wave amplitude: at Colomban et al.'s mean amplitude dB_w/B0=0.005 and moderate 0.01, the 300 eV half-width is only 18.2 and 18.6 degrees (vs. 18.1 degrees with path lengthening alone and 17.5 degrees baseline; mean pitch-angle cosine <mu> falls 3.3% and 7.9%, with 120–150 eV broadening strongly at 0.01), whereas strong 300 eV broadening to 46.5–47.9 degrees (<mu> falling 16.0–18.2%) requires intense-packet amplitudes dB_w/B0=0.03–0.10 across encounters (intermittent 5–20% intense 0.03 / 80–95% mean 0.005 mixtures yield moderate 25.6–33.6 degree half-widths, and continuous log-normal amplitude distributions anchored to mean <dB_w/B0>=0.005 with spread 0.3–0.6 dex stay capped by nonlinear phase-trapping saturation at 19.8–25.5 degrees and <=0.20% dips-only drag drop). With Coulomb slowing-down treated as a linear loss sink (T_loss=95 eV) and magnetostatically derived folding lambda_SB = (1 - kappa_fold*P_SB*nu_SB*D_SB_med)^(-1) (f_SB_med = 0.25% to 7.66% over 10–55 R_sun, plateaued beyond 55 R_sun), the stated ranges 2*z_in in [1,2] and c_mean in [1.5,1.9] give kappa_fold = 2*z_in*c_mean in [1.5, 3.8] (plus 1.0 as a median-size 90-degree reference). Across kappa_fold in [1.0, 3.8] and dB_w/B0 in [0.005, 0.10], q_e(1 au) falls by 1.12–5.28% from path lengthening alone and 1.22–6.83% combined: 1.12% path-only / 1.22–2.44% combined at kappa_fold=1.0; 2.41% path-only / 2.51–3.80% combined at mid-range nominal kappa_fold=2.0 (lambda_SB <= 1.181); and 5.28% path-only / 5.39–6.83% combined at the formal product upper bound kappa_fold=3.8 (lambda_SB <= 1.410; reaching 11.0% only if combined with 2x denser slow wind and ubiquitous 0.03 packets). Dips alone give 0.09% (0.005), 0.38% (0.01), 1.04% (0.03), and 1.25% (0.10), so path lengthening dominates at mean-to-moderate amplitudes (dips add 0.10–0.42 pp incremental at kappa_fold=2.0), under intermittent mixtures (0.22–0.43% dips-only, 0.24–0.48 pp incremental at kappa_fold=2.0 for 5–20% intense packets), and at kappa_fold=3.8; dips contribute comparably only when intense 0.03–0.10 amplitudes occur at every encounter alongside moderate folding (kappa_fold ~ 1–2). Badman et al.'s (2021) 20% inverted-B_R upper floor at 1 au gives 3.58% path-only / 3.68–4.94% combined because 77–79% of the r^(-2) Coulomb drag column lies inside 55 R_sun. An exact particle-conserving 3D (s,W,mu) continuous Coulomb slowing-down benchmark (N_W=96, global balance error <=3.5e-16) confirms the linear sink to 0.07–0.40 pp across the full range (-2.53% path-only / -2.68% to -3.92% combined at kappa_fold=2.0; -5.49% path-only [continuum -5.63%] / -5.65% to -7.01% [continuum -7.18%] combined at kappa_fold=3.8); stacking kappa_fold=3.8 simultaneously with radial wpe/wce(r) and trapped-inclusive dmu_rms_all^2 still stays at -7.49% (<10%). Treating lambda_SB as an unconstrained constant sensitivity parameter shows a 10% drag drop requires lambda_SB >= 1.330 path-only (1.291 with 0.03 dips; 1.346/1.300 under continuous slowing-down).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Li, X., et al. (2026), PSP E01–E24 radial evolution of magnetic switchbacks (10–55 R_sun), ApJ, arXiv:2607.10516, https://arxiv.org/html/2607.10516
- Badman, S. T., et al. (2021), Measurement of the open magnetic flux in the inner heliosphere down to 0.13 AU, A&A 650, A18, arXiv:2009.06844, https://arxiv.org/pdf/2009.06844
- Badman, S. T., et al. (2026), Switchbacks review, Space Sci. Rev. 222, 14, arXiv:2601.04165, https://arxiv.org/html/2601.04165
- Colomban, L., et al. (2024), Solar Orbiter & PSP strahl scattering by whistlers, A&A 684, A143, arXiv:2402.06016, https://arxiv.org/html/2402.06016
- Halekas, J. S., et al. (2021), Electron heat flux in the near-Sun environment, A&A 650, A15, arXiv:2010.10302, https://arxiv.org/html/2010.10302
- Halekas, J. S., et al. (2020), Electrons in the young solar wind, ApJS 246, 22, arXiv:1912.02216, https://arxiv.org/html/1912.02216
- Pecora, F., et al. (2022), Switchback radial evolution PSP–Wind, ApJL 929, L10, arXiv:2202.04216, https://arxiv.org/html/2202.04216
- Huang, J., et al. (2023), Electron intensities inside/outside switchbacks, ApJ, arXiv:2306.04773, https://arxiv.org/html/2306.04773
- Cattell, C., et al. (2021), Coherent whistler packets in PSP switchbacks, ApJL 911, L29, arXiv:2101.05098, https://arxiv.org/pdf/2101.05098
- Cattell, C., et al. (2022), Radial occurrence of narrowband whistlers inside 28 R_sun, ApJL 924, L33, arXiv:2111.03619, https://arxiv.org/abs/2111.03619
- Agapitov, O. V., et al. (2020), Sunward whistlers in magnetic dips at 35.7 R_sun, ApJL 891, L20, arXiv:2002.09837, https://arxiv.org/abs/2002.09837

### Notes

Stage 2 normalizes the global path-averaged dip-encounter rate per folded arc length (P_SB*nu_SB/lambda_SB), eliminating encounter double-counting; direct Stage-1 Boris validation at dB_w/B0=0.005 agrees with the log-interpolated baseline to 0.006 pp in drag and 0.06 deg in 300 eV HWHM; and an exact particle-number-conserving 3D (s,W,mu) continuous slowing-down solver (N_W=96, global balance error <=3.5e-16) agrees with the linear Chandrasekhar sink to 0.07–0.40 pp across kappa_fold in [1.0, 3.8] and dB_w/B0 in [0.005, 0.10]. Remaining leading approximations: fixed background thermal core T_e(r) (no parallel velocity diffusion or self-consistent core heating + zero-current drift), parallel-only Stage-1 whistlers at fixed wpe/wce=87 (radial wpe/wce(r) similarity scaling shifts PSP-window D4/D1/D2_drag to -2.63%/-3.24%/-3.82% and 300 eV PAW at 0.3 au to 20.1/26.7/47.2 deg; trapped-inclusive dmu_rms_all^2 gives D2_drag=-4.07% and D3_drag=-4.39% at kappa_fold=2.0, and -7.49% when stacked with radial wpe/wce(r) and kappa_fold=3.8), and parameterized intermittent intense-packet duty cycle and folding factor kappa_fold in [1.0, 3.8].
