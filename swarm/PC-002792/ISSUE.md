# [PC-2792] Solution: Planck CMB Betti-number anomalies under mask-floor, discrete-tail, 2-point-spectrum and pipeline tests (temperature only)

### Problem

[PC-2792 · Persistent-homology Betti-number loop and component anomalies in Planck CMB excursion sets](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2792)

### Which open part does this address?

Addresses how much of the reported Planck temperature b0 and b1 deviations are accounted for by mask topology, mask-preprocessing order, discrete low-count tails, large-angle (ℓ≤30) variance deficits, hemispheric normalization, noise, and component-separation differences, while identifying the residual excesses that remain open: the N_side=32 loop count on Pranav (2022)'s degrade-then-smooth mask, the PR3 NILC local Southern loop count, the residual PR3 SMICA/Commander Northern b0 excess, end-to-end foreground-plus-noise simulation tests, and the physical origin of the underlying ℓ≤30 variance deficits.

### Earlier submissions this builds on

None

### Result

Against 20,000 isotropic Gaussian ΛCDM skies at N_side=32, ν=-2.5, on Pranav (2022, Appendix A.2)'s degrade-then-smooth mask (t=0.9, mask-island floor 18) PR3 SMICA, SMICA-noSZ, Commander, PR3 SEVEM and PR4 SEVEM all yield b1=27 (9 interior + 18 floor) with z=+3.09 and empirical upper-tail p=0.82% (independent 20,000-sky check: z=+3.12, p=0.69%), weakening to p=2.99% (2.31% independent check) when conditioned on the observed low map RMS; on the smooth-then-degrade mask (differing by 18 boundary pixels, floor 16), absorbing one Galactic-edge trough at (l=332°, b=-13°) gives b1=24, z=+2.57, p=2.21% (7.14% low-RMS conditioned). Joint 56-bin multi-scale look-elsewhere p against ΛCDM is 2.80% (SMICA), 13.35% (Commander) and 21.40-48.40% (SMICA-noSZ, PR3/PR4 SEVEM, NILC) on degrade-then-smooth (5.00%, 10.45% and 34.65-47.10% on smooth-then-degrade). Hemispherical global-normalization amplification restores Southern global b1(-2.5) ~15x for SMICA/Commander/SEVEM upon variance-asymmetry conditioning (to p=1.55-2.34%), whereas PR3 NILC retains an unexplained local Southern excess of S_loc=14 (z=+4.03, p=0.10%) on smooth-then-degrade and S_loc=15 (z=+4.07, p=0.08%) on degrade-then-smooth. Under beam-consistent Gaussian models of the measured Northern spectrum at N_side=128, Northern b0(0.5) drops to z=+1.45-1.82 (7-bin LEE 35.8-50.4%) in SMICA-noSZ, NILC, PR3 SEVEM and PR4 SEVEM, while PR3 SMICA (340, z=+2.32-2.66) and Commander (341, z=+2.36-2.71) retain a +18 North-only residual.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- See solution.md
