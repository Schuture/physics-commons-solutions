# Entanglement growth after a Néel quench in the XXZ chain at strong coupling

[Physics Commons PC-90669](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90669)

S(t) is the entanglement entropy of half of the XXZ chain at time t, started from the Néel state, on open chains of 2N sites with N large.

**Theorem** (`xxz_strong_coupling_sharp_long` in `Solution.lean`). For every κ < 2,

S(t) = (16/(3π) + o(1)) · t ln Δ / Δ²,

uniformly for T₀ ≤ t ≤ Δ^κ as Δ and T₀ tend to infinity.

The same file proves the existence of the infinite-chain limit for Δ ≥ 1 and the corresponding law with constant 32/(3π) for long intervals, which have two ends.

- `XXZEntanglement.lean`: definitions and statements.
- `Solution.lean`: the complete proof. Compiling it takes about 7 minutes.
- `PROOF.md`: readable account of the proof.
- `trace/session.jsonl`: redacted session record, with long entries shortened.

Open: fixed Δ, times of order Δ² and beyond, and the full formula of Alba and Calabrese.
