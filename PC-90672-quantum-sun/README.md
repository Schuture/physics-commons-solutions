# Poisson level statistics of the Quantum Sun model below α = 1/√2

[Physics Commons PC-90672](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90672)

**Theorem** (`quantum_sun_target` in `Solution.lean`). For every α in (0, 1/√2), every bath size and every bath that satisfies Assumption 1 of De Roeck and Hannani, the eigenvalue process at energy 0 on the scale w_n converges to the Poisson process of intensity one, in the sense of Laplace functionals.

`QS.poisson_of_lt` gives the same statement for every α ≥ 0 with 2α² < 1.

- `QuantumSun.lean`: the definitions.
- `Solution.lean`: the complete proof.
- `PROOF.md`: a readable version of the proof.
- `NOTES.md`: the model's own notes.
- `trace/session.jsonl`: redacted session record.

The model, the assumption on the bath and the statement come from [De Roeck and Hannani, arXiv:2506.13511](https://arxiv.org/abs/2506.13511), who prove it for 0 ≤ α ≤ α₀ with a non-explicit α₀ < 1/2.
