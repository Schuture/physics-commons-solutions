# PC-982: Slightly eccentric equatorial Kerr inspirals: 1PA phase quadratures, flux-accuracy targets and a resonance drift formula

For slightly eccentric equatorial Kerr inspirals to O(e^2), 1PA phase corrections are reduced to quadratures and sensitivity kernels with the 1PA flux and frequency corrections as inputs; for a 1-yr inspiral (ε=1e-5, M=1e6 M_sun, ending at p_ISCO+0.5), keeping the GW phase error below 0.1 rad requires a relative circular second-order flux accuracy of 10.1% at a=-0.9 and 0.74% at a=+0.9, based on numerically computed 0PA fluxes. For a single transient resonance harmonic family with sweep rate α≠0, the phase-averaged O(εη²) action-gradient drift is <ΔJ_i> = Σ_{s>0} (2π/|sα|) Re[g_{i,s,j} g*_{j,s}], checked numerically to a relative 5.4e-5 in a test case.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-982

Limits: No strong-field Kerr second-order fluxes are computed; full 1PA phase integration is benchmarked only for Schwarzschild circular orbits, and the ISCO pole orders are supported numerically at sampled spins, with the coefficient given analytically only at a=0. The strong-field flux grid is truncated at l_max=5, and the horizon-backreaction phase (-0.088 rad at a=+0.9) omits two mass and spin correction terms (about -0.004 rad there).
