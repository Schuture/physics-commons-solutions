# Stability of hydrogen with less than one atomic binding energy per particle

[Physics Commons PC-90676](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90676)

|E_a| = M/(2(1+M)) = 0.49973 Hartree is the binding energy of the hydrogen atom, M = 1836.15 the proton mass.

**Theorem** (`hydrogen_bound` in `Solution.lean`). For any numbers N_e of electrons and N_p of protons, both fermions of spin 1/2, with the full Coulomb interaction and moving protons,

H ≥ −0.92101 |E_a| (N_e + N_p).

**Corollary** (`bulk_thirteen` in `Bulk.lean`). For all systems with N_e + N_p ≥ 13,

H ≥ −0.99777 |E_a| (N_e + N_p − 1).

This is inequality (7.33) of Brydges and Martin for these systems. The systems with 3 to 12 particles remain open here, so the full inequality is not proved.

- `HydrogenMatter.lean`: definitions and statements.
- `Solution.lean`: the complete proof, including the numerical certificates, which the Lean kernel checks. Compiling it takes about 65 minutes and 28 GB of memory.
- `Bulk.lean`: the corollary, with the theorem as its hypothesis.
- `NOTES.md`: structure of the proof and sources.
- `trace/session.jsonl`: redacted session record, with long entries shortened.
