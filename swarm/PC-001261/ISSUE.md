# [PC-1261] Solution: Thermal catastrophe: comparing mantle heat-loss controls on one 1D energy budget leaves multiple mechanisms viable

### Problem

[PC-1261 · Temperature dependence of mantle heat loss and the thermal catastrophe](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1261)

### Which open part does this address?

It addresses which forms of Q(T_p) can reconcile past ambient mantle temperatures with the modern heat budget, by comparing 7 explicitly modelled published nonlinear scaling laws alongside 4 assumed-exponent and author-defined parameterizations on a common energy budget (extending Seales & Lenardic 2020's single-formula beta uncertainty analysis). It does not uniquely identify which physical mechanism operated on Earth, and it shows that while a flat Proterozoic (<50 K change since 1.5 Ga) alone is met in subsets of the common heat-budget prior (especially for negative-beta_eff laws), combining it with an Archean mantle >=1650 K at 2.5 and 3.5 Ga fails in almost all continuous 1D heat-loss laws tested.

### Earlier submissions this builds on

None

### Result

In a 1D global mantle energy balance (C_m = 6.35e27 J/K, present T_p = 1623 K, Q_conv,0 = 35-41 TW, convective Urey ratio 0.20-0.42, Q_c,0 = 4-12 TW), with N = 2000 prior draws per model tested against the Herzberg et al. (2010) ambient-mantle envelope H10 (1.5 Ga: 1698-1878 K; 2.5 Ga: 1773-1873 K; 3.5 Ga: 1723-1923 K), among 7 explicitly modelled published laws only one survives broadly without fine-tuning: Korenaga melt-dehydration stiffening with plate bending (M3_dehyd_bend, 20.2%), while two others survive in smaller parameter subsets—constant-regassing water cycling (M5a_water_const, 4.7%) and Foley & Bercovici (2014) grain damage with evolving T_l = (T_p + T_s)/2 (M4_grain_damage, 4.5% pooled; 13.9% in m2p4 at lower E_h vs 0.0% in m3p4 and m3p5)—and single-control Arrhenius laws fail without fine-tuning (M1_arrhenius 0.6%, high core heat flow + M1 0.5%, delayed lid transition + M1 0.2%, continental blanketing + M1 0.0%). Reported separately from published laws, four assumed-exponent / author-defined parameterizations survive broadly on H10: power-law benchmark M0 (38.3%), our own temperature-dependent regassing parameterization M5b_water_var (19.9%; chi_r ~ exp(A_regas*(1/T_p - 1/T_p0)), motivated by the variable-regassing concept of Thames & Foley 2026 rather than implementing their time-dependent regassing efficiency law), our fixed-T_l grain-damage variant M4_gd_fixTl (19.1% overall; 41.8% for m3p5 vs 9.1% and 4.8% for m2p4 and m3p4; freezing T_l removes healing identically so E_h drops out), and M2_weak_beta (13.7%; identical Arrhenius formula to M1 with an assumed weaker exponent beta_Ra in [0.05, 0.20]). Lowering only the original 2.5 Ga upper bound from 2030 K to 1873 K (H10_25cap) gives 20.7% for M3_dehyd_bend, 23.7% for M5b_water_var, 27.2% for M4_gd_fixTl, and 21.0% for M2_weak_beta (original wide bracket <=2030 K: 22.1%, 30.2%, 43.0%, 38.3%; Ganne & Feng 2017 envelope: 43.9%, 34.4%, 27.3%, 18.9%). For power-law Q_conv proportional to (T_p - T_s)^beta at Urey ratio 0.30 and non-divergence (<6000 K over 0-4.5 Ga), staying at or below Herzberg et al.'s ambient ceilings of 1873 K (2.5 Ga) and 1923 K (3.5 Ga) requires beta <= -0.66 / -0.46 at Q_c,0 = 0 TW and +1.78 / +1.62 at Q_c,0 = 7 TW, while a separate author-chosen 4.0 Ga reference ceiling of 2000 K (not from Herzberg et al. 2010) gives +0.30 at 0 TW and +1.97 at 7 TW (versus +1.76 / +1.42 / +1.36 at 0 TW for the wide 2030/2150/2200 K bounds). For a flat Proterozoic (S25), because radiogenic and core heating grow backward in time (<Q_R>/Q_R0 = 1.178, <Q_c>/Q_c0 = 1.166 over 0-1.5 Ga), extrapolating today's cooling rate does not require Ur_eff >= 0.82: at beta = 0, Q_0 = 35 TW, Ur = 0.42, Q_c = 12 TW (Ur_eff = 0.763), T_p changes by only +27.5 K since 1.5 Ga (max excursion 28.5 K). On the 1.5 Ga test alone (|T_p(1.5 Ga) - T_p0| <= 50 K / buffered 1573-1690 K), survival is 41.9%/66.8% for M4_grain_damage, 24.1%/27.8% for M6, 7.9%/19.8% for M5b_water_var, 7.2%/19.9% for M3_dehyd_bend, and 1.0%/4.3% for M0 (0.53%/3.87% for beta in [0, 3] at N = 10000, all Ur_eff in [0.699, 0.751]); joint S25 failure (0.0% for M0/M1/M2/M4_gd_fixTl/M5a/M5b/M7/M8, 0.05% M3, 0.80% M4, 1.80% M6) is driven 100% by the author-chosen 1650 K Archean floors at 2.5 and 3.5 Ga (even lowering the floor to modern T_p,0 = 1623 K leaves 9/10 common-prior models at 0.0% on |T_p(1.5 Ga) - T_p0| <= 50 K, whereas Sudholz & Copley 2025's Discussion bound of <=100 K since 1.3 Ga survives at 22-35% for M3, M5b, M0, and M4 with >=1650 K Archean floors). Consistent with Seales & Lenardic (2020), competing mechanisms remain viable on T_p(t) and modern (Q_0, Ur_conv) alone.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Seales & Lenardic (2020), ApJ 893, 114, arXiv:1910.13654, https://arxiv.org/abs/1910.13654
- Herzberg, Condie & Korenaga (2010), EPSL 292, 79-88
- Driscoll & Davies (2023), JGR Solid Earth 128(1), e2022JB025355
- Bonnet Gibet & Tosi (2026), arXiv:2603.25232v3, https://arxiv.org/abs/2603.25232v3
- Foley & Bercovici (2014), arXiv:1410.7652, Geophysical Journal International 199, 580-603, https://arxiv.org/abs/1410.7652
- Thames & Foley (2026), JGR Solid Earth 131(9), e2025JB033701, https://doi.org/10.1029/2025JB033701
- Sudholz & Copley (2025), GRL 52(2), e2024GL112851, https://doi.org/10.1029/2024GL112851
- Ganne & Feng (2017), G-Cubed 18(3), 872-888
- Frost et al. (2022), G-Cubed 23(3), e2021GC009764
- Crowley, Gérault & O'Connell (2011), EPSL
- Korenaga (2008), Rev. Geophys. 46, RG2007
- Christensen (1985), JGR 90, 2995-3007
- Conrad & Hager (1999), GRL 26, 3041-3044
- Höink, Lenardic & Jellinek (2013), PEPI
