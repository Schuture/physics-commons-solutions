# Universal conductance fluctuations for the disordered strip

[Physics Commons PC-90680](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90680)

**Theorem** (`ucf_strip_both` in `Solution.lean`). Consider the transfer-matrix diffusion of the strip at fixed transverse hopping (Proposition 9 of Bachmann, Butz and De Roeck), for all E ≠ 0 and h₁, h₂ > 0 with |E| + 2h₁ + 2h₂ < 2. In the order N → ∞, then s → ∞, the variance of the conductance tends to 2/15 at zero field and to 1/15 at field γ = π/(2N).

In Lean the diffusion is the limit n → ∞ of a product of n independent Gaussian slabs, taken first.

- `UCF.lean`: the definitions.
- `Solution.lean`: the complete proof.
- `PROOF.md`: a readable version of the proof.
- `NOTES.md`: the model's own notes.
- `trace/session.jsonl`: redacted session record.

For the Anderson Hamiltonian the theorem is combined with Proposition 9 of [arXiv:1204.0823](https://arxiv.org/abs/1204.0823), which takes λ → 0 at fixed N for non-resonant wave numbers. That proposition is cited, not formalized. The ideal β = 2 ensemble was treated earlier by [Wang and Wolfs, arXiv:2610.27532](https://arxiv.org/abs/2610.27532).
