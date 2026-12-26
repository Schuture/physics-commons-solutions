# PC-15697: Lorentzian-broadened helical EDQNM closure for wave-to-slow-mode transfer in rotating turbulence without a condensate, tested against DNS

For rotating Navier–Stokes turbulence in a 2π-periodic cube with only k_z≠0 modes forced, a Lorentzian-broadened helical EDQNM3 equation (slow polarization kept, wave polarization dropped, additive triad damping with a phenomenological rotation-suppressed eddy rate, λ=0.36, no fitted constants) using the DNS wave spectrum gives transferred fractions P_{W→S}/ε of 0.69–1.29 times DNS (0.61–1.16 with no slow-mode input) on 8 steady runs (Ro=0.025–0.20, k_f=8 and 12). A closed version using no DNS spectra gives 0.74–1.09 times DNS on 7 steady k_f=8 runs, but 2.48 times DNS (condensate runaway) on an eighth k_f=8 run with weak slow-mode friction (α_S=0.5).

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-15697

Limits: The damping interpolation is phenomenological and overestimates one forced mode's decorrelation rate about threefold at Ro=0.025; the closed model matches the DNS peak k_perp in only 3 of 7 runs (one peak at 13 versus 9), and its 2D and vertical channels err by up to -53% and +68%. DNS are at moderate resolution (64^3–96^3) with hyperviscosity; going from 64^3 to 96^3 changed the 2D transfer by about 12% in the one case checked.
