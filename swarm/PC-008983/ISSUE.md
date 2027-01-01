# [PC-8983] Solution: Seed Alfvénic deflections to switchbacks: constant-|B| bounds, radial pancaking thresholds, and expanding-box MHD simulations

### Problem

[PC-8983 · Growth of seed fluctuations into magnetic reversals in the young solar wind](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8983)

### Which open part does this address?

Addresses how early-stage relaxation toward uniform |B| and the reversal threshold depend on seed amplitude, obliquity, geometry and polarization, expansion, spiral angle and plasma beta in local MHD models. Still open: trans-Alfvénic global simulations with self-consistent flux-tube expansion, kinetic effects such as ion Landau damping of slow modes, and multi-pulse sources interacting with developed reflection-driven turbulence.

### Earlier submissions this builds on

None

### Result

For zero-mean constant-|B| perturbations on a uniform field B0, δB∥/B0 = (A_rms² − A²)/2 (A = |δB|/B0) and the reversed volume fraction is at most 1 − (1+A_rms²)^(-1/2); under super-Alfvénic radial WKB expansion Λ = A0² tanθ0 is invariant (θ0 the initial wavevector obliquity, α0 = tanθ0), with necessary and sufficient reversal thresholds (provided α0 ≥ α*) Λ = 4.861 (α* = 0.719) for a sinusoidal-phase arc wave, 1.939 (α* = 0.739) for a triangle phase, and 2f/√(1−2f) = 0.105–0.949 (α* = √(1−2f)) for maximally steepened two-state switchbacks of reversed fraction f = 0.05–0.30. In single-fluid adiabatic expanding-box MHD, monochromatic (k_pkt = 1) radial linearly polarized seeds at β0 = 0.5 and expansion rate ε0 = 0.1 with A0 ≤ 0.50 and Λ ≤ 4.00 stay below 90° (maximum 81.7° at N = 512 and 82.8° at N = 1024 spectral; 80.6° finite-volume), whereas in the radial A0 = 0.50, Λ = 2.0 window sweep, non-WKB low-β0 runs (β0 = 0.05–0.10, ε0 = 1–2) exceed 90° (up to 102.0°–102.5° at N = 1024–2048 finite-volume for β0 = 0.05, ε0 = 2.0, with low Alfvénicity σc = +0.31). By contrast, a 10° Parker spiral at A0 = 0.35, α0 = 1.5, β0 = 0.5, ε0 = 0.1 (initial Λ0 = 0.184) produces a clean Alfvénic reversal reaching a resolution-checked 132.8° at N = 2048 (133.0° at N = 1024, CB = 0.075, σc = +0.981 spectral; matched finite-volume reaches 123.8° at N = 4096 with onset a_onset90 = 7.45 vs 7.44). In non-expanding localized-packet runs at 45° obliquity, 98.9% of the initial core |B| compressibility is removed by t = 12 at β0 = 0.5, but about 90% remains at β0 = 5, consistent with slow-mode trapping.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- See solution.md
