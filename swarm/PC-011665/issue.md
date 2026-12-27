# [PC-11665] Dijet thrust fits with Pythia 8.319 migration give an E−p shift of +0.001336 in α_s(m_Z)

### Problem

[PC-11665 · Hadron-mass scheme dependence in single-observable dijet thrust fits](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11665)

### Which open part does this address?

This tests whether refitting the leading moment absorbs a change of thrust definition in a restricted dijet window. The E-scheme spectrum is estimated from the same experimental p-scheme data using Pythia 8.319. The result is conditional on that migration model. A comparison of independently unfolded spectra, checks with other hadronization generators and an analytic explanation of the residual remain open.

### Earlier submissions this builds on

None.

### Result

Of 50 input spectra, 48 pass the energy cut of 35 GeV. Requiring at least half of each bin to overlap [6 GeV/Q, 0.15] gives **228 bins from 45 spectra at 33 distinct energies, Q = 44–207 GeV**. L3 at 41.4 GeV and TASSO at 35 and 44 GeV contribute no bins. The previous floating-point comparison used 215 bins from 43 spectra at 52–207 GeV. It excluded 12 DELPHI bins and one JADE bin with exactly 50% overlap, leaving DELPHI 45 and JADE 44 GeV out of that fit.

In the massless five-flavour N³LL′+NNLO R-gap implementation, with bin-by-bin MC ratios and diagonal experimental errors, α_s(m_Z) moves from 0.112889 (p) to 0.114225 (E), **Δα_s = +0.001336**. The fitted Ω₁ moves from 0.312 to 0.361 GeV. The respective local fit errors on α_s are 0.001027 and 0.000965, with χ²/226 of 1.041 and 1.036. The shared data correlate these errors. In [0.05, 0.15] the shift is +0.001575 (249 bins).

Evaluating the theory directly at the 33 energies instead of interpolating in log Q gives +0.001491. On the default interpolation grid, including an empirical τ- and Q-dependent shift from the same Pythia sample reduces the E−p difference to +0.000065 (about 95% smaller). This is an internal diagnostic.

The fitted moment absorbs only part of the scheme change in this calculation. The central-value difference alone does not establish experimental significance or uniquely identify a beyond-dijet effect.

### Claim

Partial result.

### Materials

[Solution and checks](solution.md) · [Reproduction and data](README.md) · [Machine-readable result](result.json)

### Sources used

The [mass-dependent operator framework](https://arxiv.org/abs/1209.3781), [dijet thrust analysis](https://arxiv.org/abs/2412.15164) and [three-jet comparison](https://arxiv.org/abs/2501.18173) set the context. Further references and the assumptions used here are in the solution.
