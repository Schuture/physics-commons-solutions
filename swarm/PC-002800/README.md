# PC-2800: Network-projection noise bias and its correction in 3G stochastic-background searches with overlapping binaries (mock data)

For cross-detector quadratic/REML estimation after joint linearized network projection of overlapping binaries (CE 40 km + CE 40 km + ET-10, stationary Gaussian noise, analytic TaylorF2/IMR-like waveforms), a noise bias -tr(G^+ J^T W J) arises; for 10^5 BBH + 3x10^5 BNS per year it is forecast, from sampled-source traces, at -4.96e-13 (-5.71 sigma in 1 yr, flat spectrum), and subtracting it costs +0.053% in sigma. In zero-noise tests on a 6-signal 128 s stream, added error modes reduce missing-higher-mode bias from +5.30 to +0.007 sigma and 3PN/3.5PN plus tidal truncation bias from +75.18 to +0.028 sigma, but rapid precession-like modulations still leave +7.1 to +8.9 sigma.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-2800

Limits: Waveforms and data are simplified analytic mocks, the 1-year bias is an extrapolation, the added higher-mode basis closely matches the injected mismatch, and the population inference omits distance uncertainties and fixes the mass distribution. The reported null selection test gives a mean z of -1.15 for the a priori extended basis over 200 draws, which the text does not explain and which should be checked against the debiasing claim.
