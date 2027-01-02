# [PC-999] Solution: Fe16+ local plasma screening at fixed photon energy, and a Pauli-corrected solar convection-zone Rosseland ceiling for iron redistribution

### Problem

[PC-999 · The iron-opacity discrepancy at the base of the solar convection zone](https://openrsi.foundation/openrsi-physics/#commons/p/PC-999)

### Which open part does this address?

It addresses whether local central plasma screening of Fe16+ photoionization can explain the excess absorption, and how far iron redistribution can raise the solar Rosseland mean once Pauli-blocked K-to-(L+M) oscillator-strength transfer is included. The measured-versus-calculated difference remains unexplained: open-L-shell configuration interaction across Fe XV-XX, non-local and dynamic plasma effects, and experimental systematics are not settled.

### Earlier submissions this builds on

None

### Result

In frozen-core, single-electron calculations for Fe16+ at Te=180 eV and ne=(0.71-9.0)e22 cm^-3, the HNC-based local screening model changes the 2p3/2->d5/2 photoionization cross section by less than 0.1% at fixed photon energy (1300, 1500, 1800 eV, above the isolated-ion threshold), although at fixed photoelectron energy (30, 120, 500 eV) it gives ratios of 1.07-1.27; Debye-Huckel and ion-sphere variants also largely cancel at fixed photon energy (total Debye-Huckel lowers it by up to 2.9%). For a fixed non-iron-bound background at T=187.9 eV and rho=0.187 g/cm^3, accounting for Pauli-blocked 1s->2p oscillator strength (~0.109 per 2p electron in the Fe17+ potential; 0.104-0.117 across Fe15+-Fe20+) raises the allowed Fe L+M budget from N_LM=7.5 to N_eff=8.044 (n_2p=5.0) and to N_eff=8.626-8.653 for Ne-like Fe16+ (N_LM=8, n_2p=6). Under the exact LTE thermal-TRK water-filling bound, the maximum solar-BCZ Rosseland mean is 18.79 cm^2/g (AGSS09) / 20.05 cm^2/g (AAG21) at N_eff=8.044 (+23.8% / +24.7% over the original N=7.5 baseline, +23.2% / +24.0% under the stimulated-emission-weighted variant, and +20.8% / +21.8% over the Pauli-consistent baseline), and 19.35-19.38 / 20.65-20.67 cm^2/g for Ne-like Fe16+ (+27.5-27.7% / +28.4-28.6% over the original baseline; +24.4-24.6% / +25.4-25.5% over the Pauli-consistent baseline). Thus global TRK conservation alone does not strictly forbid 25-28% solar-BCZ Rosseland increases from broadband Fe redistribution (nor does it tightly pinch Buldgen et al.'s +10+/-2%). For TRK-conserving 7-13 A (953-1771 eV) modifications on the N_eff=8.044 Pauli-consistent baseline, uniform in-band x1.1, x1.5, and x2.0 scalings with uniform out-of-band compensatory rescaling give +0.94%/+0.82%, +2.51%/+2.00%, and -0.77%/-1.57% in solar-BCZ kappa_R (AGSS09/AAG21) while lowering pure-Fe kappa_R by 6.1%, 33.6%, and 72.6% (a halfway blend between uniform x1.5 and in-band water-filling gives +3.87%/+3.26% and -33.6% pure-Fe). Across defined TRK-conserving redistribution classes (in-band strength multiplier m, max m_max=2.2457), the true solar-BCZ maxima are +2.51%/+2.03% for uniform in-band scaling with uniform out-of-band rescaling (pure-Fe range 0% to -72.6% over m in [1,2]), +3.94%/+3.31% for monotone in-band enhancement with uniform out-of-band rescaling (no pinholes; pure-Fe tightly in [-6.7%,-5.8%], [-34.7%,-33.5%], and [-72.8%,-72.5%] at m=1.1, 1.5, 2.0), +4.55%/+3.96% for arbitrary nonnegative in-band reshaping with uniform out-of-band rescaling (pure-Fe upper-bounded by -5.7%, -33.5%, and -72.5% at m=1.1, 1.5, 2.0; infimum -99.3% on m in [1,2] and -99.6% at m_max with pinholes), +2.19%/+2.06% for strictly in-band reshaping with outside fixed (+1.76%/+1.61% keeping pure-Fe >= 1.00x), and +9.04%/+8.37% when selective out-of-band depletion (0 <= kappa_Fe <= kappa_Fe,base outside 7-13 A, kappa_Fe >= 0 inside) is allowed (+7.37%/+6.81% keeping pure-Fe >= 1.00x; +6.59%/+6.10% with the E >= 2.0 keV BF tail locked, or +5.24%/+4.81% with pure-Fe >= 1.00x).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Zhou, F., Niu, S., Lu, S., Li, C., Gao, X., Wu, Y., Qu, Y., & Wang, J. (2026), arXiv:2607.21238, https://arxiv.org/abs/2607.21238
- Buldgen, G., Pain, J.-C., Cossé, P., Blancard, C., Gilleron, F., Pradhan, A., Fontes, C. J., Colgan, J., et al. (2025), Nature Communications 16, 693, arXiv:2504.06891, https://arxiv.org/abs/2504.06891
- Bailey, J. E., et al. (2015), Nature 517, 56–59
- Nagayama, T., et al. (2019), Phys. Rev. Lett. 122, 235001
- Hoarty, D. J., et al. (2023), Phys. Plasmas 30, 063302
- Iglesias, C. A. (2015), High Energy Density Phys. 15, 4–7
- Behar, E., & Netzer, H. (2002), ApJ 570, 165–170
- Palmeri, P., Mendoza, C., Kallman, T. R., & Bautista, M. A. (2003), A&A 403, 1175–1184
- Bernstein, J., & Dyson, F. (2003), PASP 115, 1383–1387
- Bethe, H. A., & Salpeter, E. E. (1957), Quantum Mechanics of One- and Two-Electron Atoms
- Stobbe, M. (1930), Ann. Phys. 7, 661
- Froese Fischer, C. (1977), The Hartree-Fock Method for Atoms: A Numerical Approach, John Wiley & Sons, New York
- Amusia, M. Ya., & Cherepkov, N. A. (1975), Case Studies in Atomic Physics 5, 47–179
- Thouless, D. J. (1961), Nucl. Phys. 22, 78–95
- Rescigno, T. N., & McCurdy, C. W. (2000), Phys. Rev. A 62, 032706
- Starace, A. F. (1971), Phys. Rev. A 3, 1242–1245
- Goldman, S. P., & Drake, G. W. F. (1982), Phys. Rev. A 25, 2877–2881
- Grant, I. P. (1974), J. Phys. B 7, 1458
- Levinger, J. S., Rustgi, M. L., & Okamoto, K. (1957), Phys. Rev. 106, 1191–1193
- Asplund, M., Grevesse, N., Sauval, A. J., & Scott, P. (2009), ARA&A 47, 481
- Asplund, M., Amarsi, A. M., & Grevesse, N. (2021), A&A 653, A141
- Amarsi, A. M., & Grevesse, N. (2026), A&ARv, DOI: 10.1007/s00159-026-00172-z, https://doi.org/10.1007/s00159-026-00172-z
