# PC-11572: 2D IPL12 glasses: demixed localized-mode spectra show no detected shape difference across N, but per-particle weight rises

Numerically, for 2D polydisperse IPL12 glasses (rho=1.0, parent T=0.20, shear-stable minima, N=256 to 4096) analysed with the same pseudoharmonic-mode demixing at all sizes, two-sample KS tests on frequencies in [0.25,0.55] detect no shape difference between N<=512 and N=4096 (KS=0.142, p=0.68; exponents 2.24 and 2.42±0.49). In the same window the integrated weight per particle rises from (5.34±0.89)e-4 at N=256 to (9.77±1.60)e-4 at N=4096; a fit a+b ln N gives b=(1.57±0.54)e-4.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-11572

Limits: One model, mainly one poorly annealed parent temperature, and only 8 configurations at N=4096; a KS non-rejection does not establish equal shapes, and the wider window [0.25,0.70] extends above the lowest transverse acoustic frequency at N=512. In that wider window the weight is not monotonic (2.12e-3 at N=2048, 1.80e-3 at N=4096) and the N=4096 exponent is 1.61±0.31; the independent cubic-mode check stops at N=2048 and shows a weaker upward trend (about 2.2 sigma), so logarithmic growth is not established.
