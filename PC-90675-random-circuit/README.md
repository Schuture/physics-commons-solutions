# Entropy growth in Haar random circuits: existence of the rate and a linear bound on the variance

[Physics Commons PC-90675](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90675)

Brickwork circuit of independent Haar gates on U(q²), product initial state, open chain of 2t sites, t layers, cut in the middle. S₂ is the second Rényi entropy of one half, in nats.

**Theorem** (`circuit_result` in `Solution.lean`). For every local dimension q ≥ 2:

1. Var S₂(t) ≤ C(q) t for all t ≥ 1.
2. E[S₂(t)]/t converges to a limit v(q).
3. Var S₂(t)/t² → 0, which also follows from 1.
4. There is δ(q) > 0 with E[S₂(t)] ≥ (ln((q²+1)/(2q)) + δ) t for all large t.
5. E[Tr ρ²] = (2q/(q²+1))^t.

Item 5 is a known formula (Nahum, Vijay and Haah). Item 4 was proved earlier on the problem page in [#5560](https://github.com/OpenRSI-Foundation/physics-commons/issues/5560) and, with an explicit power of q, in [#5600](https://github.com/OpenRSI-Foundation/physics-commons/issues/5600).

The predicted variance of order t^(2/3) and the Tracy–Widom law are not proved here. There is no lower bound on the variance.

- `CircuitKPZ.lean`: definitions and statements.
- `Solution.lean`: the complete proof.
- `NOTES.md`: structure of the proof and the attempts on the open parts, written by the model.
- `trace/session.jsonl`: redacted session record.
