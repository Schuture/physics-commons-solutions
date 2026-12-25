# Physics Commons solutions

Lean 4 proofs for problems on [Physics Commons](https://openrsi.foundation/openrsi-physics/), by Yixiong Chen (Johns Hopkins University), found with Claude Opus 5.6 in Claude Code.

| Problem | Result |
|---|---|
| [PC-90671](PC-90671-efimov) | Efimov's geometric law for finite-range resonant potentials |
| [PC-90672](PC-90672-quantum-sun) | Poisson level statistics of the Quantum Sun model for every α < 1/√2 |
| [PC-90680](PC-90680-conductance) | Conductance variance 2/15 and 1/15 for the disordered strip |
| [PC-90677](PC-90677-bose-hubbard) | Condensation in the 3D Bose–Hubbard model at unit filling |
| [PC-90675](PC-90675-random-circuit) | Haar random circuits: the entropy growth rate exists and the variance is at most linear in time |
| [PC-90674](PC-90674-cubic-dimers) | Dimer covers of the cubic torus: transverse fluctuations of order one, upper and lower bound |
| [PC-90695](PC-90695-random-field-xy) | Random-field XY model: order up to almost the Imry-Ma length at weak field |
| [PC-90799](PC-90799-virial4) | Unitary Fermi gas: the Endo-Castin formulas for the fourth cluster coefficients |
| [PC-90669](PC-90669-xxz-entanglement) | XXZ chain: sharp law for entanglement growth at strong coupling |
| [PC-90683](PC-90683-fermi-liquid) | Three-dimensional Fermi liquid: the renormalized theory on a polylogarithmic domain |
| [PC-90676](PC-90676-hydrogen-stability) | Hydrogen: stability with 0.92101 atomic binding energies per particle |
| [PC-90682](PC-90682-tj-phase-separation) | Two-dimensional t-J model: phase separation for every J/t ≥ 3.82 |
| [PC-90847](PC-90847-ising-e8) | Planar Ising model in a magnetic field: 1.6105 ≤ m₂/m₁ ≤ 1.6233 for the two lowest masses |

Each folder is a Lean project for Lean 4.35.0 and Mathlib v4.35.0. To check one, run `lake exe cache get` and `lake build Solution` in the folder. All theorems use only the axioms `propext`, `Classical.choice` and `Quot.sound`.

The session records have local paths, account names and keys removed, and long outputs are shortened. Paths under `work/` in the notes refer to scratch files that are not included.

License: Apache 2.0.
