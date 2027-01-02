# [PC-104] Solution: CDM/WDM analysis of 167 satellite hosts: subset tensions, unmeasured disk disruption, and WDM limit (> 4.87 keV MW-only; > 5.47 keV joint)

### Problem

[PC-104 · Abundance of faint dwarf satellites around nearby galaxies](https://openrsi.foundation/openrsi-physics/#commons/p/PC-104)

### Which open part does this address?

Tests whether one parametric CDM galaxy-formation model reproduces satellite abundances across the Milky Way and external MW-mass and dwarf hosts, diagnoses where and why subset likelihood tensions arise, evaluates dwarf-host extreme-value and tail-probability look-elsewhere statistics, and bounds warm dark matter suppression. Resolving the MW-versus-external likelihood tension (especially at log M* ~ 5.7-6.75), measuring baryonic-disk disruption independently of intra-survey host-mass scaling, explaining the ~3x satellite rate drop in massive LMC-mass dwarf hosts alongside dwarf-host overdispersion and rich low-mass hosts such as DDO 161, constraining the reionization threshold below 10^8 Msun, and baryon-independent tests of dark subhalos remain open.

### Earlier submissions this builds on

None

### Result

In a parametric subhalo-to-galaxy forward model (surviving subhalo mass function, host-mass-dependent disk survival, reionization occupation, scattered double-power-law SHMR, Gamma-Poisson host scatter) applied to MW, ELVES, SAGA DR3, and ELVES-Dwarf II (167 hosts), survey-summed bin posterior-predictive chi^2 checks pass (p = 0.33, 0.25, 0.22, 0.097), **but exact host-level MAP refits reveal substantial cross-subset likelihood tensions**: forcing shared parameters costs Delta(-2 ln L_data) = 32.96 (Delta(-2 ln P) = 33.20) for MW vs all external data, 26.28 (26.71) for MW vs ELVES+SAGA, and 30.68 (30.53) for MW+ELVES+SAGA vs ELVES-Dwarf (while ELVES and SAGA alone agree: 4.75 / 4.67). External-only fits give a tight two-sided log(M_50/Msun) = 9.37 (95% CI 9.22-9.53; ELVES+SAGA alone gives 9.10, 95% CI 9.00-9.20) vs the joint limit < 8.03, predicting only 5.4 detected MW satellites, driven by a flat SMF in ELVES [6.0, 6.75) (dropping it cuts MW vs ELVES+SAGA to 5.18) and confirmed ELVES-Dwarf [5.7, 6.5). Baryonic-disk disruption is **not** reliably measured: MW+ELVES+SAGA hits the prior floor f_disk = 0.15 and disfavors 0.67 by 17.75 in -2 ln P (absorbing declining N_sat/(M_vir*cov) across host mass in SAGA and ELVES), while ELVES-Dwarf alone also peaks at 0.15 and varies by only 1.73 over [0.15, 0.67] (MCMC 95% CI 0.16-0.91); decoupling f_disk from the intra-MW-mass slope cuts MW+ELVES+SAGA vs ELVES-Dwarf tension to 11.38 and shifts joint f_disk to MAP 1.00 (MCMC 0.91, 95% CI 0.72-1.00). Thus the baseline joint ELVES-Dwarf total overprediction (29 conf vs 50.9 +/- 11.8, p = 0.019) depends on this compromise (dropping to 41.7 MAP / 44.8 MCMC with decoupled f_disk), whereas a joint-fit-independent internal ELVES-Dwarf test confirms a 2.94x (2.98x Psat/C-wt) lower rate per unit M_vir*f_area in the 9 massive LMC-mass hosts [9.2, 10.0) vs [7.0, 9.2) (NB LRT p = 0.043 / 0.0135) and genuine dwarf-host overdispersion (r_MLE = 0.985, p = 0.0063 on all 39; r_MLE = 0.575, p = 0.0044 on the 28 lower-mass hosts). For DDO 161 and NGC 4214, exact host-specific tail-probability look-elsewhere controls at the single-rate confirmed total (sum = 30.0) show that raw P(max_39 >= 4) = 64.6% (Poisson) is driven by the 11 massive hosts with log M* >= 9.2 (0.923 of 0.979 expected hosts with N >= 4, though observed with at most 2), while across the 28 lower-mass external hosts P(max_28,lo >= 4) is 5.42% (Poisson) to 28.58% (r = 0.985), and the survey-wide probability of any host being as extreme in its own tail as DDO 161 is 1.48% (Poisson), 6.49% (r = 2.50), and 18.46% (r = 0.985) at sum = 30.0 (3.21% / 12.44% / 28.39% at sum = 36.15 wt; for >= 2 hosts as extreme as NGC 4214: 0.81% / 7.44% / 22.74%, and 0.17% / 2.18% / 10.09% jointly). Thus DDO 161 and NGC 4214 are **not** jointly expected order statistics under Poisson or mild-scatter single-rate models: NGC 4214 alone is mild (12.7-59.9%), while accommodating DDO 161 (and the pair) requires strong dwarf-host overdispersion (r ~ 1, which falls to r_LOO = 1.66, p = 0.071 excluding DDO 161) and/or a separate lower-mass normalization. Warm dark matter suppression is not preferred in any subset: the subset-consistent frequentist bound is MW-only m_WDM > 4.87 keV (1-sided 95% CL; > 4.34 keV 2-sided; external-only > 2.18 keV), while the baseline joint bound > 5.47 keV (5.09 keV with decoupled MW-mass f_disk or A_orph = 1.8 orphans) is model-dependent because +0.48 keV of the +0.60 keV gain comes directly from pinning f_disk near 0.67.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Kim, Peter & Hargis (2018), PRL 121, 211302, arXiv:1711.06267, https://arxiv.org/abs/1711.06267
- Drlica-Wagner et al. (2020), ApJ 893, 47, arXiv:1912.03302, https://arxiv.org/abs/1912.03302
- Nadler et al. (2021), PRL 126, 091101, arXiv:2008.00022, https://arxiv.org/abs/2008.00022
- Carlsten et al. (2022), ApJ 933, 47, arXiv:2203.00014, https://arxiv.org/abs/2203.00014
- Mao et al. (2024), arXiv:2404.14498, https://arxiv.org/abs/2404.14498
- Li et al. (2026), arXiv:2609.00283, https://arxiv.org/abs/2609.00283
- Liu, Gong & Liao (2026), ApJ, arXiv:2512.01361, https://arxiv.org/abs/2512.01361
- Santos-Santos, Frenk & Navarro (2026), arXiv:2604.09539, https://arxiv.org/abs/2604.09539
- Lovell et al. (2026), arXiv:2603.23600, https://arxiv.org/abs/2603.23600
- Tortora et al. (2026), arXiv:2606.21117, https://arxiv.org/abs/2606.21117
