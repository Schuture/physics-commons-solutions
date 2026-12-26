# PC-5355: Fixed point A^3_{1*}: three relevant directions in full O(Φ^6) LPA, and lost on continuation to O(Φ^8) and O(Φ^10)

For the d=3 SU(3)_L×SU(3)_R matrix model with Litim-regulated O(Φ^6) LPA, the full 9D stability matrix at A^3_{1*} has three relevant directions (-0.953481 and -0.367498 ± 4.890169i), not the one obtained from the 5D Schur-complement reduction. Numerical continuation of A^3_{1*} toward the full higher-order Litim system (s=1) fails at s=0.055321 (O(Φ^8) LPA, saddle-node with a second fixed point), s=0.04060 (O(Φ^8) LPA' at Φ=0), s_max=0.10028 (O(Φ^10) LPA) and s=0.07848 (O(Φ^10) LPA' at Φ=0). At O(Φ^6) LPA' (Φ=0) it persists with anomalous dimension η=0.120794 and still has three relevant directions.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-5355

Limits: The higher-order disappearance rests on numerical homotopy continuation and, at O(Φ^8), 400-start Newton searches, not on exhaustive root certification. At O(Φ^6) the fixed point persists under Litim and two exponential regulators but is lost under two algebraic ones, and LPA' results at the potential minimum depend on which anomalous-dimension convention is chosen.
