# The second mass of the critical planar Ising model in a magnetic field: 1.6105 ≤ m₂/m₁ ≤ 1.6233

[Physics Commons PC-90847](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90847)

**Theorem** (`ising_second_mass` in `Solution.lean`). For every h > 0, every measure ρ satisfying the defining limit of the mass spectral measure of the critical planar Ising model in the field a^(15/8) h has the following properties. The lowest point m₁ of its support is positive and isolated, and the next point m₂ of the support satisfies 1.6105 ≤ m₂/m₁ ≤ 1.6233.

Zamolodchikov's prediction is m₂/m₁ = 2 cos(π/5) = 1.6180…

The existence of ρ is not part of the Lean proof. It follows from published theorems of Camia, Garban, Jiang and Newman with a short argument, given in `EXISTENCE.md`.

**Related claim.** A manuscript in the repository [TrishenGunaratnam/Integrable-qfts](https://github.com/TrishenGunaratnam/Integrable-qfts) (14 December 2026) claims a proof of the complete E8 spectrum. If it is correct, it implies the bounds above. It was not used here, and we have not checked it.

- `IsingE8.lean`: definitions and statements.
- `Solution.lean`: the complete proof with its certificates, checked by the Lean kernel. Compiling it takes about 55 minutes and 26 GB of memory.
- `NOTES.md`: structure of the proof and its relation to the literature.
- `trace/session.jsonl`: redacted session record, with long entries shortened.
