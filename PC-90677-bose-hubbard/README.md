# Condensation in the 3D Bose–Hubbard model at unit filling

[Physics Commons PC-90677](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90677)

**Theorem** (`bose_unit_filling` in `Solution.lean`). There is r₀ such that for t/U > r₀ the three-dimensional Bose–Hubbard model with exactly L³ bosons on L³ sites has a condensate density bounded below uniformly in large L, in the ground state and in the canonical Gibbs state at all sufficiently low temperatures. The ground-state part holds with r₀ = 10368.

A stronger theorem was published earlier by Misaki: [cubic-bose-hubbard-bec-lean](https://github.com/takkyu2/cubic-bose-hubbard-bec-lean). For the ground state see also [Canli](https://github.com/arhancanli/physics-papers/tree/main/bose-hubbard-transition). The proof here is independent of both.

- `BoseHubbard.lean`: the definitions.
- `Solution.lean`: the complete proof.
- `PROOF-ground-state.md`: a readable version of the ground-state proof.
- `NOTES.md`: the model's own notes, including the positive-temperature proof and abandoned routes.
- `trace/session.jsonl`: redacted session record.
