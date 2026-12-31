# [PC-8978] Solution: Kinetic model: surface merging and cancellation alone give opposite solar-cycle phases in quiet-Sun network flux

### Problem

[PC-8978 · Coupled local and global dynamo model for quiet-Sun network magnetism](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8978)

### Which open part does this address?

It addresses the coupled predictive mechanism and the separation of surface merging/cancellation from dynamical dynamo quenching. Still open: fixing encounter and source rates independently to predict Φ_c without calibration, replacing the 1D active-region flux-cut proxy with a full-disk 2D spatial (120 G, ≥80 px) magnetogram simulation, self-consistently reproducing the full MDI-to-HMI crossover shift (about 3.2×10^19 to 1.1×10^19 Mx), deriving q from 3D stratified MHD, constraining the photospheric encounter kernel exponent p, and calibrating directly on raw MDI/HMI magnetograms.

### Earlier submissions this builds on

None

### Result

In a signed-flux-conserving bipolar Smoluchowski model driven by SILSO V2.0 sunspot numbers (1996.04–2026.87, tested with both raw monthly and 13-month smoothed forcing), baseline parameters (K0, source rates, fragmentation rate) were calibrated to target the quiet-Sun flux scale, HMI crossover (about 1.1×10^19 Mx), and antiphase drop, so the baseline Φ_c = 9.92×10^18 Mx is a calibrated fit rather than an independent prediction; however, the opposite-phase sign reversal at q=0 (no dynamo quenching) persists across a factor-of-3 change in K0 or both source rates together (Φ_c = 5.64×10^18 to 1.60×10^19 Mx, obeying exact K0×S scaling invariance). For a like-for-like comparison with Jin et al. (2026, ApJS 283, 33) HMI Table 1 monthly quiet-region flux ratios (2.40× Cycle 24, 2.91× Cycle 25 extreme months, which apply a 120 G, ≥80 pixel active-region mask leaving quiet-region structures up to 4.2×10^20 Mx) and Section 5's antiphase drop (d_min = −20.6% to −23.5% below minimum, corresponding to max-normalized r_Jin = 25.9% to 30.8%, with r_Jin = 30% equal to d_min = −23.08%), we exclude elements above 4.2×10^20 Mx from quiet-Sun totals (a conservative upper-envelope proxy for the 2D spatial mask, which in synthetic HMI tests masks compact kG tubes at 0.67–1.23×10^20 Mx while letting dispersed multi-knot enhanced-network lanes survive into 1–4.2×10^20 Mx; elements >4.2×10^20 Mx supply only 3.9% of weak-network scavenging, and dynamically truncating S_AR ≤ 4.2×10^20 Mx agrees within Δq ≈ 0.01–0.02). Under raw monthly SILSO (2010.04–2025.06, p=0.5), the 4.2×10^20 Mx cut moves the matched AR/SSD ratio from 0.83–0.84 (uncut) to 0.996 (Cycle 24) and 1.050 (Cycle 25) and lowers required quenching from q = 0.206/0.139 to q = 0.134 (Cycle 24; q_eff = 6.7%, 85.2% surface of d_min / 82.1% of r_Jin) and q = 0.050 (Cycle 25; q_eff = 3.0%, 94.3% / 92.7% surface). Under 13-month smoothed forcing (p=0.5), the baseline 371-month 15%-quantile run (ratio 0.875) has AR-excluded flux ratio 2.23× (uncut 2.41×), q=0 d_min = −16.25% (r_Jin = 19.41%), +602.3% in-phase rise, and q = 0.293 (70% surface / 30% quenching) for r_Jin = 30%, while matching Table 1 extremes with Φ ≤ 4.2×10^20 Mx shifts the matched ratio from 1.13/1.23 to 1.381/1.592 and lowers q from 0.225/0.145 to 0.134 (Cycle 24, 87.2% surface) and 0.029 (Cycle 25, 97.2% surface). Because a flux cut is only a proxy for the observational mask, the attribution varies with the cutoff: under raw monthly forcing, 3.0×10^20 Mx gives ratios 1.11/1.21 and q = 0.087/0.000 (90.4%/100% surface; smoothed 0.074/0.000), 2.0×10^20 Mx and smooth transition masks over [1.0, 4.2]×10^20 Mx give q = 0.000–0.015 (98–100% surface), and at 1.0×10^20 Mx the Table 1 ratios are not reached up to source ratio 2.5 (max 1.96×/2.08× raw, 1.81×/1.90× smoothed). With the 4.2×10^20 Mx cut, effective suppression q_eff is invariant to b_sat = 0.4–100, causal AR-dispersal lags tau_AR = 0–6 months preserve q = 0.120–0.138 (85–89% surface) in Cycle 24 and q = 0.014–0.050 (94–99% surface) in Cycle 25, five AR dispersal source spectra (mu_AR = 19.6–20.6 and power-law S_AR ~ Phi^-1.9) collapse tightly onto q = 0.101–0.134 (85–89% surface) in Cycle 24 and 0.015–0.050 (94–98% surface) in Cycle 25 (with all five failing to reach Table 1 at 1.0×10^20 Mx), while the kernel exponent p shifts the HMI-matched surface share from 42.5–46.8% (q = 0.47–0.53) at p=0.0, to 56.7–64.2% (q = 0.30–0.40) at the empirically measured 2D supergranular kernel p_2D ≈ 0.28–0.30 (K0 ≈ 1.14–1.36×10^-4 day^-1, uncalibrated 2D-to-PDE Φ_c = 7.7–8.7×10^18 Mx; reconciling with the direct 2D HMI pipeline's 51–59% surface, q ≈ 0.31–0.35, where zero clumps exceed 4.2×10^20 Mx or trigger the 120 G, 80 px mask), to 85.2–94.3% at p=0.5, while p=1.0 caps flux ratios at ≤1.49×/1.58×.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Jin, Wang, Song & Zhao (2011), ApJ, arXiv:1102.3728, https://arxiv.org/abs/1102.3728
- Karak & Brandenburg (2015), ApJ, arXiv:1505.06632, https://arxiv.org/abs/1505.06632
- Noble, Parnell & Neukirch (2026), Solar Physics, arXiv:2607.15859, https://arxiv.org/abs/2607.15859
- Jin et al. (2026), ApJS 283, 33, https://doi.org/10.3847/1538-4365/ae3bda
- Song et al. (2026), ApJ, https://doi.org/10.3847/1538-4357/aea84f
- Jiang et al. (2026), RAA 27, 012001, https://doi.org/10.1088/1674-4527/ae8426
- SILSO World Data Center, monthly sunspot number V2.0, https://www.sidc.be/SILSO/INFO/snmtotcsv.php
