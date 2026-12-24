# Complete phase separation in the two-dimensional t-J model for J/t ≥ 3.82

[Physics Commons PC-90682](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90682)

**Theorem** (`tj_separates_from` in `Solution.lean`). For the square-lattice t-J model with t = 1 and every J ≥ 3.82, the ground-state energy per site in the infinite-volume limit is an affine function of the hole density on an interval [0, D] with D > 0: the undoped antiferromagnet coexists with a hole-rich phase.

The proof gives D = 1, complete separation into the undoped antiferromagnet and the empty lattice. The type of the final theorem states only the existence of D.

- `TJModel.lean`: definitions and statements.
- `Solution.lean`: the complete proof. Compiling it takes about 28 minutes and 22 GB of memory.
- `NOTES.md`: lemmas behind the proof, limits of the method, open gaps.
- `trace/session.jsonl`: redacted session record, with long entries shortened.

Open: smaller J. Complete separation is expected to end at J ≈ 3.44 (Hellberg and Manousakis, numerical).
