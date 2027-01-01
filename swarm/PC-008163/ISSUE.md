# [PC-8163] Solution: Model-dependent limits on supermassive-star fractions in Little Red Dots, and which observables separate them from black holes

### Problem

[PC-8163 · What powers the rest-optical light of JWST Little Red Dots?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8163)

### Which open part does this address?

It addresses whether both routes can contribute to the LRD population and whether continuum, Balmer and X-ray observables can distinguish them. It does not settle whether a minority of LRDs are live pre-collapse supermassive stars, or how many black-hole engines descend from such stars.

### Earlier submissions this builds on

None

### Result

Assuming a dust-free thermal rest-optical continuum, 1D/spherical physics models (Feautrier radiative transfer, Balmer/Bowen photon budgets, 3D Monte Carlo Thomson and X-ray transfer, and Planck18 GR/remnant bounds), and explicit empirical/structural priors (BH* empirical L_BB ~ N(43.95, 0.48), T_eff from Sun+26/de Graaff+26, L_Ha/L_BB ~ N(-1.18, 0.25) and 60% O I 8446 rate from de Graaff+26, FWHM ~ N(3.30, 0.22) from Spec62; SMS structural T_eff, GR ceilings, and t_det from Lu 2026 and Nandal & Loeb 2025; latent log10 b2 ~ U(0,2); host XRB floor 0.1% from Lehmer+16/21), a hierarchical mixture analysis of 62 deduplicated broad-line LRDs (`Spec62`, matched width scatter sigma_f = 0.22) rules out pure radiative supermassive-star populations (ln BF = +29 to +497) while giving a model-dependent range of 95% upper limits on Fe-enriched H-burning supermassive stars (`SMS-Fe`): using empirical L_BB + FWHM, 0.101-0.363 across dynamical line-width scales alpha_v = FWHM/v_esc = 0.8-1.5 with self-consistent photospheric electron scattering (0.169 at alpha_v = 1.0, rigid GR, 7000 K; pure no-scattering gives 0.090-0.353 at sigma_f = 0.22, or 0.073-0.583 at narrow sigma_f = 0.15), widening to 0.315-0.398 (rigid GR) and 0.464-0.502 (differential-rotation GR, +0.25 dex) if an external tau_e = 1-2 or thick-reflection electron-scattering shell operates (matching L_BB-only GR bounds of 0.379 rigid / 0.485 diff-rot; first-principles wind modeling shows a tau_e = 2 wind is optically thin to optical absorption [tau_eff,5500 <= 0.025] and viable at 7000 K but shortens lifetime via mass-loss evaporation, tightening the fiducial Soltan remnant cap from 0.40 to 0.153 at 7000 K and to 0.013-0.046 at 4662-5000 K). Avoiding applying the empirical LRD Halpha-L_BB relation to stars, fixed-ratio SMS Balmer-continuum calibrations (L_Ha/L_BB = 0.035 or 0.020) give 0.157-0.339, and strictly non-circular observable-space (L_Ha, FWHM) likelihoods marginalized over latent (L_BB, T_eff) give 0.151-0.296 (rigid GR) to 0.336 (diff-rot GR + tau_e = 2) under radiative Case-B Halpha production (widening to 0.410-0.640 at the 100%-photon thermodynamic ceiling + tau_e = 2, and 0.932 only if +0.30 dex non-radiative mechanical heating is also invoked). Freeing all four BH* parameters via profile likelihood confirms these bounds (0.110-0.350 empirical L_BB+FWHM; 0.178-0.380 non-circular radiative Case B; Jeffreys prior 0.063-0.394), every leave-one-survey-out subset of Spec62 rejects pure SMS-Fe (ln BF = +18 to +102), relaxing dust-free A_V = 0 to SMC/Calzetti dust A_V = 2.0-2.5 mag (required to redden 7000 K SMS-Fe to 4500-5100 K) tightens diff-rot + tau_e = 2 f_95 from 0.464 to 0.215-0.237 (confirming A_V = 0 is conservative), and real per-object Chandra limits for the 21 observed sources shift bounds by <=0.0001. For rapidly accreting Pop III supermassive stars (`SMS-Acc`), Spec62 gives 0.055-0.088 under marginalized (L_Ha, FWHM) inference (0.061-0.189 under empirical L_BB; L_BB-only 0.198), while cosmological remnant demographics independently cap them at <=0.011 (fiducial) to <=0.036 (conservative). No synthetic 146-object ensemble values are claimed as observational star-fraction limits. In physics-coupled classification tests deriving T_BB, D_B, scattering-broadened FWHM, spherical X-ray transfer, and Bowen O I 8446 directly from Modules 1-4 (conditional on the stated priors), spherical dense BH* X-ray transfer alone (0.002 bits at Z=0.1, <=0.018 bits across Z=0.01-1.0 Zsun; 0.069 bits for thin-to-full shells; 0.027-0.042 bits under assumed 5-8% external partial covering), Balmer break alone (0.144 bits fiducial / 0.070 bits cooled 5700 K; 0.122/0.062 bits under stochastic host-UV dilution), L_BB alone (0.058 bits), and external-scattering FWHM alone (0.002 bits) do not separate black holes from Fe-enriched stars, whereas optical color temperature T_BB (within <=0.023 bits of line-blanketed T_eff), Balmer-continuum energetics, and Bowen O I 8446 together give 0.995 bits without O I / 0.997 bits with O I (fiducial) or 0.612 bits without O I / 0.682 bits with O I (optimistic cooled 5700 K + diff-rot GR + external tau_e = 2 scattering + mechanical Halpha/O I allowances; sweeping T_eff from 7.0 to 4.7 kK confirms no radiative sweet spot exists: S_6 >= 0.949 bits Case B, >= 0.660 bits at 100%-photon thermodynamic max + diff-rot GR + tau_e = 2).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- de Graaff et al. (2026), MNRAS, doi:10.1093/mnras/stag1567, arXiv:2511.21820, https://arxiv.org/abs/2511.21820
- Sun, Naidu et al. (2026), arXiv:2609.09274, https://arxiv.org/abs/2609.09274
- Lu (2026), arXiv:2609.22507, https://arxiv.org/abs/2609.22507
- Nandal & Loeb (2025), arXiv:2507.12618, https://arxiv.org/abs/2507.12618
- Inayoshi & Ho (2026), Nature Astronomy, doi:10.1038/s41550-026-02934-2, arXiv:2512.03130, https://arxiv.org/abs/2512.03130
- Naidu et al. (2026), Nature, doi:10.1038/s41586-026-10846-4, arXiv:2503.16596, https://arxiv.org/abs/2503.16596
- de Graaff et al. (2025/2026), arXiv:2503.16600, https://arxiv.org/abs/2503.16600
- Juodžbalis et al. (2026), Nature, doi:10.1038/s41586-026-10579-4, arXiv:2508.21748, https://arxiv.org/abs/2508.21748
- Zou et al. (2026), arXiv:2611.37914, https://arxiv.org/abs/2611.37914
- Kocevski et al. (2024), arXiv:2404.03576, https://arxiv.org/abs/2404.03576
- Akins et al. (2024), arXiv:2406.10341, https://arxiv.org/abs/2406.10341
- Yue et al. (2024), arXiv:2404.13290, https://arxiv.org/abs/2404.13290
- Sacchi et al. (2025), arXiv:2505.09669, https://arxiv.org/abs/2505.09669
- Taylor et al. (2024), arXiv:2409.06772, https://arxiv.org/abs/2409.06772
- Taylor et al. (2026), arXiv:2610.37564, https://arxiv.org/abs/2610.37564
- Lyon et al. (2026), arXiv:2611.26710, https://arxiv.org/abs/2611.26710
- Modelevsky, Sari & Quataert (2026), arXiv:2612.09829, https://arxiv.org/abs/2612.09829
- Duras et al. (2020), A&A, 636, A73, https://arxiv.org/abs/2001.09984
- Lehmer et al. (2021), ApJ, 907, 17, https://arxiv.org/abs/2012.04657
- Lamers & Cassinelli (1999), Introduction to Stellar Winds, Cambridge University Press
