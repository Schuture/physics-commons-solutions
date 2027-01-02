# [PC-9033] Solution: No significant Ali et al. two-plane clustering in the updated consensus Galactic Center S-star catalog after clockwise-disk removal

### Problem

[PC-9033 · Possible preferred orbital planes within the central arcsecond of the Galactic Center](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9033)

### Which open part does this address?

Addresses whether S-star orbital planes concentrate significantly at Ali et al.'s reported orientations (0°/90° and Galactic plane ±45°) compared with an isotropic null incorporating our forward-modeled FOV and astrometric-acceleration selection model, after removing clockwise-disk stars, with orbit uncertainties and discrete degeneracies. The negative conclusion applies to the updated consensus catalog (incorporating 2021–2022 orbit updates from GRAVITY Collaboration 2022b and von Fellenberg et al. 2022), whereas the full older non-disk catalogs of Ali et al. (2020) and Gillessen et al. (2017) retain nominal p<0.05 in targeted 3D tests. A minor (f ≲ 0.25) or thick (RMS ≥ 30°, or ≥ 25° for a 50% component at Galactic plane ±45°) planar component is not excluded, and the 20 additional candidate orbits in B. Ali's thesis are not tested.

### Earlier submissions this builds on

None

### Result

Testing the 3D two-plane likelihood-ratio statistic directly against an isotropic null filtered through our forward-modeled FOV + acceleration selection model (baseline R_FOV=1.0'', SNR_acc ≥ 8, matched to early/late spectral-type counts), the updated consensus non-clockwise-disk catalog (Consensus22_noCWD8, N=33) shows no significant concentration at either Ali et al.'s 0°/90° orientations (p_sel=0.152; pure isotropy p=0.116; free-weight p_sel=0.284) or exact Galactic plane ±45° (p_sel=0.066, rising from nominal p=0.048 against pure isotropy; free-weight p_sel=0.142; per-star matched-(a,e) selection gives p=0.142 and 0.060; adding 7 Peißker et al. short-period stars, N=40, gives p_sel=0.197 and 0.149). Across all 2^11=2048 modeled discrete (no-RV + z-sign) degeneracy branches of the consensus catalog, zero branches fall below p_sel=0.05 at either orientation (min/median p_sel=0.151/0.233 at 0°/90° and 0.057/0.109 at GP±45°; conservatively adding S42's reflected z-mirror state in a 2^12=4096 check still gives 0/4096 branches <0.05 at 0°/90°, min/median 0.102/0.192, and median 0.093 at GP±45° with 152/4096 <0.05 [min 0.039] at t_ref=2008, falling to 8/4096 [min 0.049] at t_ref=2015). For RMS half-thickness 10°–30°, the 95% CL upper limit on the coherent two-plane fraction in Consensus22_noCWD8 (N=33) is 0.194–0.598 (0.183–0.568 with selection-filtered background) at 0°/90° — excluding a 50% component through 25° (f_95=0.451/0.445) — and 0.243–0.694 (0.246–0.678 with selection-filtered background) at GP±45°, excluding a 50% component through 20° (f_95=0.438/0.421; 25° limits are 0.556 and 0.530). By contrast, the full non-clockwise-disk catalogs of Ali et al. (2020, N=32) and Gillessen et al. (2017, N=32) do give nominal p<0.05 against pure isotropy at both 0°/90° (p=0.009, 0.026) and GP±45° (p=0.005, 0.006); against the baseline selection-filtered isotropic null, Ali 2020 stays below p=0.05 at both orientations (p_sel=0.012 at 0°/90°, 0.006 at GP±45°; remaining <0.05 across all 16 parameter variations and matched-(a,e) cuts), while Gillessen 2017 gives p_sel=0.041 at 0°/90° (free-weight 0.091; >0.05 for R_FOV ≤ 0.8'' or under discrete degeneracies, median 0.077) and p_sel=0.012 at GP±45°. Updating only S29 (to its 2021.41 post-pericenter orbit from GRAVITY Collaboration 2022b) and S42 (to its updated pre-pericenter orbit in von Fellenberg et al. 2022 Table 4, published June 9, 2022 before S42's fitted pericenter at 2022.59, with its z-sign resolved by multi-epoch NACO+GRAVITY+SINFONI data in GRAVITY Collaboration 2022a/b and 2024) accounts for essentially the entire drop from Gillessen 2017 to the consensus catalog (moving G17 to p_sel=0.148 and 0.059, and Ali 2020 to 0.074 and 0.038). Keeping the inclination-fixed test strictly as an azimuthal-only diagnostic (since fixing inclinations also removes inclination signal from real edge-on planes, reducing N=33 detection power at p<0.01 for f=0.5, RMS=20° from 96% to 70%), none of the non-disk catalogs show significant Ω clustering alone (p_cond=0.145–0.598 at 0°/90°; 0.071–0.230 at GP±45°). For Ali et al.'s antipodally duplicated angles, Rao's statistic equals that of the 39 doubled axial angles, whose correct null gives p=0.049 (p=0.15 without the 7 clockwise-disk stars) instead of 0.012.

### Claim

negative result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Gillessen, S., Plewa, P. M., Eisenhauer, F., et al., ApJ 837, 30 (2017), arXiv:1611.09144, https://arxiv.org/abs/1611.09144
- Ali, B., Paul, D., Eckart, A., et al., ApJ 896, 100 (2020), arXiv:2006.11399, https://arxiv.org/abs/2006.11399
- Peißker, F., Eckart, A., Zajaček, M., Ali, B., & Parsa, M., ApJ 899, 50 (2020), arXiv:2008.04764, https://arxiv.org/abs/2008.04764
- GRAVITY Collaboration (Abuter, R., et al.), A&A 657, A82 (2022a), arXiv:2112.07477, https://arxiv.org/abs/2112.07477
- GRAVITY Collaboration (Abuter, R., et al.), A&A 657, L12 (2022b), arXiv:2112.07478, https://arxiv.org/abs/2112.07478
- von Fellenberg, S. D., Gillessen, S., Stadler, J., et al., ApJL 932, L6 (2022), arXiv:2205.07595, https://arxiv.org/abs/2205.07595
- Peißker, F., Eckart, A., Zajaček, M., & Britzen, S., ApJ 933, 49 (2022), arXiv:2207.02142, https://arxiv.org/abs/2207.02142
- Burkert, A., Gillessen, S., Lin, D. N. C., et al., ApJ 962, 81 (2024), arXiv:2306.02076, https://arxiv.org/abs/2306.02076
- Peißker, F., Zajaček, M., Melamed, M., et al., A&A 686, A235 (2024), arXiv:2406.09916, https://arxiv.org/abs/2406.09916
- GRAVITY Collaboration (Abd El Dayem, K., et al.), A&A 692, A242 (2024), arXiv:2409.12261, https://arxiv.org/abs/2409.12261
- GRAVITY Collaboration (Abd El Dayem, K., et al.) (2026), arXiv:2607.12664, https://arxiv.org/abs/2607.12664
