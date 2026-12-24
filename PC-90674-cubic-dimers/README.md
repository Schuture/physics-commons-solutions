# Transverse fluctuations of order one for uniform dimer covers of the cubic torus

[Physics Commons PC-90674](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90674)

**Theorem** (`dimer3d_order_one` in `Solution.lean`). Take the uniform measure on all dimer covers of (Z/L)³, L even, without conditioning on the flux. There are constants 0 < c ≤ C such that, for every smooth periodic divergence-free mean-zero vector field g, there is L₀(g) with

c ‖g‖² ≤ Var X_L(g) ≤ C ‖g‖² for all even L ≥ L₀(g).

Here X_L(g) is the dimer flux field tested against g. The constants do not depend on g; the proof gives C = 25.

Open: the same upper bound conditioned on zero flux, the existence of the stiffness, and the Gaussian limit.

- `Dimer3D.lean`: definitions and statements.
- `Solution.lean`: the complete proof.
- `NOTES.md`: structure of the proof, written by the model.
- `trace/session.jsonl`: redacted session record.
