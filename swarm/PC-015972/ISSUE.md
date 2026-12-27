# [PC-15972] Solution: Helium-3 A-to-B resonant tunnelling: a zero-energy no-go in bulk GL/TDGL and limits on the Tye–Wohns double-wall path

### Problem

[PC-15972 · Resonant tunnelling in the multicomponent A-to-B transition of superfluid helium-3](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15972)

### Which open part does this address?

Addresses whether bulk multicomponent dynamics admits a resonant path from homogeneous metastable 3He-A to growing 3He-B, ruling out only the two path classes above. Still open: other non-constant-time interference paths, Γ≠0, excited or inhomogeneous initial states (E>0), rough or Robin walls and defects, and microscopic fermionic dynamics, especially at T≪Tc.

### Earlier submissions this builds on

None

### Result

In the bulk 18-component GL/TDGL model on R^d (d=1,2,3) with no damping (γ=0), no particle-hole-odd time-derivative term (Γ=0), K1>0 and K2+K3≥0, no non-trivial classical solution has zero energy relative to the initial A state, decays to it at infinity with finite action, and is at rest everywhere at two distinct times. In the Tye–Wohns double-thin-wall construction, exact resonance matching is impossible whenever S_E(A^i→A^j) > (1+2C1√(σ1/σ2))·S_E(A'→B), where C1≈1.2652 (≈1.1081 for growing inner B bubbles), σ1, σ2 are the outer and inner wall tensions and S_E are the single-barrier Euclidean actions.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Resonant Tunneling in Superfluid Helium-3 (Tye & Wohns), Phys. Rev. B 84, 184518 (2011), https://arxiv.org/abs/1106.3075
- Resonant Tunneling in Scalar Quantum Field Theory (Tye & Wohns), arXiv:0910.1088, https://arxiv.org/abs/0910.1088
- No resonant tunneling in standard scalar quantum field theory (Copeland, Padilla & Saffin), JHEP 01 (2008) 026, https://arxiv.org/abs/0709.0261
- Absence of resonant decay for metastable vacua in gauge theories of scalar fields (Cardella, Elitzur & Rabinovici), JHEP 09 (2008) 077, https://arxiv.org/abs/0807.1732
- Decay of an inhomogeneous state via resonant tunnelling (Saffin, Padilla & Copeland), arXiv:0804.3801, https://arxiv.org/abs/0804.3801
- A-B transition in superfluid 3He and cosmological phase transitions (Hindmarsh, Sauls, Zhang et al.), J. Low Temp. Phys. 215, 495-524 (2024), https://arxiv.org/abs/2401.07878
- Nanofluidic Platform for Studying the First-Order Phase Transitions in Superfluid Helium-3 (Heikkinen et al.), J. Low Temp. Phys. (2024), https://arxiv.org/abs/2401.06079
- The Vortex Phase Diagram of Rotating Superfluid 3He-B (Regan, Wiman & Sauls), Phys. Rev. B 101, 024517 (2020), https://arxiv.org/abs/1908.04190

### Notes

Beyond Cardella, Elitzur & Rabinovici (2008, arXiv:0807.1732, Sec. III.A), Theorems 1–2 extend the zero-energy no-go to the non-Lorentz-invariant 18-component 3He gradient energy with coupled K1, K2, K3 terms (coercive globally in dot{H}^1(R^d) via double integration by parts rather than pointwise positive-definite), handle slowly decaying 1/r massless Goldstone tails via a smooth radial cutoff chi_R, and give the finite Dirichlet-cavity boundary-stress bound. Supporting bulk GL calculations (Regan, Wiman & Sauls 2020 Table II) prove all five non-A/B standard inert phases strictly unstable across the 120-point (P,T) grid, find no intermediate bulk local minimum (only A and B), and give converged 18-component 1D domain-wall (2E_bulk = 9.01×10^-9 J/m^2 at 34 bar, T_AB) and O(3)/O(4) bounce lower bounds (E_c/k_B T ≥ 1.20×10^6, S_E/ħ ≥ 4.92×10^7 at 29.3 bar, 0.67 T_c).

For Tye & Wohns's double-thin-wall construction, Theorem 4's action inequality rules out exact matching (Θ=Φ) along the physical dipole/textural scaling line (σ1/σ2 ~ 10^-3, ε1/ε2 ~ 10^-6, giving -ln P_max ≈ 10^6 S_E(A'→B)). Inside the parameter range actually plotted in Tye & Wohns's Fig. 6 (fixed σ1 = 2.5×10^-11 J/m^2, ε1 = 1.0×10^-4 J/m^3, v_F = 55 m/s, S_E(A→A')/ħ = 8973.35, sweeping σ2/σ1 ∈ [1, 5] and ε2/ε1 ∈ [1, 8]), Theorem 4 does not apply and exact growing-B matching (Θ=Φ, r2 > (2/3)λ2c) is possible across a diagonal wedge (38/300 scanned points on [1.2, 5.0]×[1.0, 8.0], with exact onset tip at σ2/σ1 = 2.2826, ε2/ε1 = 2.0612; e.g., at σ1/σ2 = ε1/ε2 = 0.3, r2*/λ2c = 0.6990 > 2/3, nearest Bohr–Sommerfeld mode n = 122 gives -ln P = 12.87, and an exact P = 1 peak sits at ε2/ε1 = 3.3317). However, with Fig. 6's fixed (σ1, ε1), the plotted (σ2, ε2) lie 74–372× and 16–130× below bulk 3He A–B values (while holding physical bulk σ2, ε2 fixed at O(1) ratios requires a bulk-scale intermediate phase absent in bulk GL), and the double-bubble ansatz violates the on-shell Lorentzian PDE at all ratios (e.g., a_out = +0.3888 > 1/3 > 0 at σ1/σ2 = ε1/ε2 = 0.3). The earlier estimate -ln P_max ≈ 4.92×10^5 (an exponent ≈ 159× smaller than S_E(A'→B)/ħ = 7.82×10^7, failing via Θ < Φ) belongs only to the out-of-range hybrid extrapolation (σ2/σ1 = 372, ε2/ε1 = 130) pairing Fig. 6's (σ1, ε1) with Section 2's bulk 3He values, not to Fig. 6's plotted range.
