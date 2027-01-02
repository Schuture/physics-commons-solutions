# [PC-14724] Solution: Test electrons in Hall-MHD turbulence: trapped vs open energy gain across amplitude and gyroradius in 2.5D and 3D

### Problem

[PC-14724 · Contribution of magnetic trapping to turbulent electron energization](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14724)

### Which open part does this address?

Addresses how the trapped/untrapped split of net energy gain depends on turbulence amplitude and electron gyroradius, and provides time-controlled statistical diagnostics of entry and escape (showing that after normalizing local current density by instantaneous J_rms(t) and stratifying by event time, no robust excess current density at escape over entry remains across the baseline regimes). Self-consistent electron kinetic feedback (including trapped-electron whistlers), compressible or hybrid-PIC effects, higher-resolution driven steady-state turbulence, and the physical causes of trapping and escape remain open.

### Earlier submissions this builds on

None

### Result

For relativistic test electrons (v0 = 10 v_A, c/v_A = 100) in decaying incompressible resistive Hall-MHD turbulence with guide field B0 = 1, mirror-bounce trapped intervals at δB0 = 0.30 and Ω_ce0 τ_A = 400 take a fraction 0.030 of the time and carry 0.158 (95% CI 0.130–0.192) of the net energy gain in 2.5D (128², 16384 electrons; three 4096-electron seeds give 0.155, 0.045, 0.170), and in 3D (64³, 4096 electrons) take 0.132 of the time and carry 0.213 (0.14–0.29) of the gain. In 3D the trapped share of net gain is 0.012, 0.192, 0.265 and 0.459 at δB0 = 0.06, 0.15, 0.30 and 0.60 (wide intervals at low amplitude), and it depends non-monotonically on gyroradius at fixed resistivity and strongly on resistivity. In decaying 2.5D turbulence the trapped share also varies substantially across time windows and realizations (three seeds give 0.139, 0.084, 0.184 in post-peak [2.2, 5.2] and 0.010, 0.122, 0.028 in late [4.5, 7.5]), showing that global magnetic-energy decay can accompany either large or small trapped shares; additional initial-Alfvén-ratio and spectral-band comparisons over [1.5, 4.5] at similar b_rms ≈ 0.31 likewise yield larger shares in the decaying-E_b runs than in the growing-E_b runs (0.231 resistive / 0.393 without resistive field vs 0.009 / 0.025, and 0.117 / 0.303 vs 0.039 / 0.196 when J_rms ≈ 2.1 and resistive dK/K0 = 0.021 are matched, with overlapping CIs without resistive field), though because initial velocity, field, and spectral band vary together, these comparisons neither isolate current-sheet scattering as the driver nor rule out a contribution from magnetic-energy evolution.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Trotta, Franci, Burgess & Hellinger, ApJ 894, 136 (2020), arXiv:1910.11935, https://arxiv.org/abs/1910.11935
- Mora, Bacchini & Keppens, A&A 706, A32 (2026), arXiv:2510.18742, https://arxiv.org/abs/2510.18742
- Wang et al., JGR Space Physics (2026), arXiv:2605.29244, https://arxiv.org/abs/2605.29244
- Svenningsson, Pusztai, Steinvall & Fülöp (2026), arXiv:2611.32922, https://arxiv.org/abs/2611.32922
- Verscharen et al., Space Sci. Rev. 222:51 (2026), doi:10.1007/s11214-026-01303-9, https://doi.org/10.1007/s11214-026-01303-9
