# Efimov's geometric law for finite-range resonant potentials

[Physics Commons PC-90671](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90671)

**Theorem** (`efimov_law` in `Solution.lean`). Let V be smooth, radial, nonpositive, compactly supported and exactly critical. For three identical bosons with this pair potential, in the sector of total angular momentum zero, every min-max level E_n is negative and E_{n+1}/E_n → e^{−2π/s₀}, where s₀ = 1.00624… is the positive solution of s cosh(πs/2) = (8/√3) sinh(πs/6).

It follows that E_n → 0 and that the levels are eventually strictly increasing.

- `Efimov.lean`: the definitions (Hamiltonian as a quadratic form, sector, min-max levels, critical potentials).
- `Solution.lean`: the complete proof.
- `NOTES.md`: structure of the proof, written by the model.
- `PAPER-PROOFS.md`: working paper proofs of the analytic modules.
- `trace/session.jsonl`: redacted session record.

The passage from min-max levels to eigenvalues of the self-adjoint operator uses the standard min-max theorem and the fact that smooth compactly supported functions are a form core. These two facts are quoted, not formalized.
