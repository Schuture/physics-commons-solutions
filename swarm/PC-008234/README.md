# PC-8234: Semi-ergodic tri-unitary qubit circuit with late-time revivals at t = kL and linear operator entanglement growth up to t = L_A/2

For an explicit non-Clifford tri-unitary family (U controlled on the middle qubit, J = 0 instance with entries in Z[i]/5; periodic L in 4Z; M_0 non-ergodic, M_+ = 0, M_- eigenvalues {3/5, 0, 0}), C_XX(t) = 2^-L Tr[X_0(t)X_0] tends to 1/3 as L → ∞ at t = kL (half-layer units) for each fixed k ≥ 2, liminf over L of its infinite-T average over t = kL is at least 1/3, and it vanishes when t is not a multiple of L/2. For X adjacent to the cut, L_A ≤ L/2 even and m ≤ L_A/4, the operator entanglement obeys S_op(2m) ≥ (0.22/3)m − 0.22 (in nats).

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-8234

Limits: The signal appears only as revivals, and C_XX(t) can be estimated by classical Monte Carlo in O(t) time per sample, so linear S_op here does not imply that the correlator is classically hard. Half-chain saturation is mostly about 0.45–0.48 L_A at the tested sizes but has finite-size exceptions (0.35 L_A at L = 12, t = 2L), and about 70–77% of the saturated entropy comes from classical conserved odd-site bits.
