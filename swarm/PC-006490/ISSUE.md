# [PC-6490] Solution: Quaia number-count and redshift dipoles: clean dust cuts remove the redshift anomaly, while count excesses persist except under the strictest bright cuts

### Problem

[PC-6490 · Reconciling number-count and redshift dipoles in optical quasar samples](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6490)

### Which open part does this address?

Addresses whether selection, masks, redshift errors, physical LCDM clustering and shot noise account for the differing count and redshift dipoles. It remains open whether the residual count excesses in faint G < 20.5 and bright |b| > 30° samples (which become statistically compatible with CMB only under the strictest bright cuts |b| > 40° or E(B-V) < 0.05) stem from unmodelled selection systematics or a real dipole, and our linear-dust forward mocks do not reproduce the full unmasked G < 20.5 Galactic-Centre redshift dipole.

### Earlier submissions this builds on

None

### Result

Using SFD98 dust, Quaia × SDSS/eBOSS DR16 matches and common CMB-kinematic + physical Planck-2018 linear-LCDM clustering (CAMB non-Limber C_1 = 2.62×10⁻⁷, rms = 0.00043 at Laurent+17/Alonso+23 bias b_g = 1.00, validated by Quaia ell = 30–150 fits b_g = 0.98 ± 0.11 and 1.01 ± 0.08) + dust + linear photo-z mocks: on 163,246 matched quasars, z_Quaia − z_spec varies with E(B−V) at −0.259 ± 0.030 mag⁻¹ (−8.7σ) and z_spec at −0.312 ± 0.060 mag⁻¹ (−5.2σ). Under extinction-corrected dust cuts G0 = G − 2.6 E(B−V) < 20.0, E(B−V)_64 < 0.05 evaluated identically on the mocks' NSIDE=64 sky masks using fast_z_ols on observed pixel counts and redshift sums, no significant Galactic-Centre redshift dipole survives (all-sky N = 474,577: 304 ± 281 km/s toward (204.5°, −0.9°), mock chi2 = 2.67/2.77, p_emp = 0.429; with |b| > 30° + MCs, N = 426,636: 145 ± 282 km/s toward (11.5°, −30.6°), mock chi2 = 4.36/4.62, p_emp = 0.203; compatible with eBOSS tomographic 244 km/s, p = 0.655), though our CMB + linear-dust mock yields only 365 km/s against 1308 km/s observed all-sky at G < 20.5 with fast_z_ols (1306 km/s per-quasar; chi2 = 51.7/48.0, p_emp = 0.0005), leaving nonlinear reddening and low-|b| crowding unmodelled. Independently confirming Mittal et al.'s published Correction (0.0048/0.0043) via Riello+21 AB offsets (0.00468–0.00515 at G < 20.0; 0.00406–0.00482 at G < 20.5), joint NB dipole + five-template fits calibrated on the physical LCDM mocks show significant count excesses in faint G < 20.5, |b| > 30° (D = 0.0158 ± 0.0019, chi2 = 53.3, p_chi2 = 1.6×10⁻¹¹, mock p_emp = 0.0005) and bright |b| > 30° samples (G < 20.0: D = 0.0159 ± 0.0029, p_emp = 0.0010; G0 < 20.0, E(B−V) < 0.08: D = 0.0139 ± 0.0028, chi2 = 12.5, p_chi2 = 0.0059, p_emp = 0.0060; stable across b_g = 0–1.25 and M24-Corr/BP-RP benchmarks), reconciling statistically with CMB only under the strictest bright cuts (G0 < 20.0, |b| > 40°, E(B−V) < 0.08: D = 0.0095 ± 0.0029, mock p_emp = 0.114; G0 < 20.0, |b| > 30°, E(B−V) < 0.05: D = 0.0095 ± 0.0030, mock p_emp = 0.146, NB M24c/BP-RP p = 0.257/0.312).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Storey-Fisher et al. (2024), ApJ 964, 69, arXiv:2306.17749, https://arxiv.org/abs/2306.17749
- Alonso et al. (2023), JCAP 11, 043, arXiv:2306.17748, https://arxiv.org/abs/2306.17748
- Laurent et al. (2017), JCAP 07, 017, arXiv:1705.04718, https://arxiv.org/abs/1705.04718
- Planck Collaboration (2020), A&A 641, A6, arXiv:1807.06209, https://arxiv.org/abs/1807.06209
- Mittal, Oayda & Lewis (2024), MNRAS 527, 8497; Correction: MNRAS 530, 4763 (2024), arXiv:2311.14938v2, https://arxiv.org/abs/2311.14938
- Singal (2024), MNRAS 532, L1, arXiv:2403.16581, https://arxiv.org/abs/2403.16581
- Singal (2025), arXiv:2508.20769, https://arxiv.org/abs/2508.20769
- da Silveira Ferreira & Marra (2024), JCAP 09, 077, arXiv:2403.14580, https://arxiv.org/abs/2403.14580
- Tiwari et al. (2024), ApJ 975, 279, arXiv:2409.09946, https://arxiv.org/abs/2409.09946
- Williams, Storey-Fisher & Hogg (2026), arXiv:2612.35505, https://arxiv.org/abs/2612.35505
- Riello et al. (2021), A&A 649, A3
