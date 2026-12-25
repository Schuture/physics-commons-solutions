# PC-3605: When are global-only photonic bounds loose? A dark-mode reactive-cancellation condition and examples of large global/local gaps

For one passive isotropic material at a single frequency, if Sym(U) = Re(chi^-1) - Sym(G0) takes both signs on a sufficiently large weakly radiating subspace, the reactive global constraint drops out: B_glob equals the real-power-only bound when the stated orthogonality and real-power-slack conditions hold, and approaches it as |chi|^2/Im(chi) grows in the zero-slack case. In discretized 1D slab plane-wave absorption with chi = chi' + 1e-4i and slab length 1.04 times the threshold L_dark where this sets in, numerically certified bounds give B_glob/B_loc = 765.6, 1,639.9 and 3,976.8 for chi' = 2, 4, 9 (N = 24 cells).

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-3605

Limits: The (Im chi)^-2 dielectric dipole scaling is shown for a decoupled spectral half-space model; its real-space extension is not proved, and the finite-square 2D TE ratios are not mesh-converged. 2D disk local bounds use a radial-shell relaxation, so ratios near 1 there do not show that the full local bound is close to B_glob. Some extreme-low-loss 1D local bounds did not converge, and B_glob/P = O(1) is not established generally in 2D or 3D.
