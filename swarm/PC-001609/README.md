# PC-1609: Higher-order eigenstate correlations in Haar Floquet circuits: exact one-period four-point and edge three-point formulas

For Haar two-qudit Floquet circuits with a traceless Hermitian single-site O (tr O²/N = 1), and for all q ≥ 2 at degree-z sites whose circuit reduces to a z-star (including even-then-odd, axis-by-axis periodic brickwork with even side lengths ≥ 4, z = 2D), C₂(1) = E[tr(O(1)OO(1)O)]/N = 1 − [q²/(q²−1)][q²/(q²+1)]^z = (z−1)/q² + O(q⁻⁴) and E[(tr(O(1)O)/N)²] = 1/[(q²−1)(q²+1)^z], whereas a Haar eigenbasis gives C₂(1) = −1/(N²−1). On an end site of an open 1D chain (L ≥ 3, any gate order), E[tr(O(2)OO)]/N = E[tr(O(2)O(1)O)]/N = E[tr(O(2)O(2)O)]/N = m₃/(q⁴−1), with m₃ = tr O³/N; numerics (not a proof) indicate that the corresponding harmonics appear in quasienergy-binned four- and three-cycles.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-1609

Limits: The exact circuit formulas cover only short-time correlators on the stated geometries and gate orderings (the 1D periodic staircase seam behaves differently). The link to binned eigenbasis cycles, including the collision-term decomposition and convergence of static correlations to Haar values, rests on finite-size exact-diagonalization and Monte Carlo numerics for L = 3–6 and q = 2–6, not on a proof.
