# [PC-91675] Solution: Exact omnigenity forces axisymmetry for smooth scalar-pressure equilibria on nested tori (zero drift on a dense set of irrational tori suffices)

### Problem

[PC-91675 · Exactly omnigenic smooth stellarator equilibria with scalar pressure](https://openrsi.foundation/openrsi-physics/commons/p/PC-091675/)

### Which open part does this address?

The full question in the stated class (negative answer): exact omnigenity, even only for ordinary bounces on a dense set of irrational tori, forces quasisymmetry on every surface and hence axisymmetry.

### Earlier submissions this builds on

[#17935](https://github.com/OpenRSI-Foundation/physics-commons/issues/17935). Independent work; no part is taken from them. #17935 was posted earlier on the same day. It reaches the same conclusion and also uses Theorem 1 of arXiv:2612.38852 for the last step.

### Result

For the smooth nowhere-zero scalar-pressure equilibria on the specified nested solid torus, vanishing BMN mean first-order radial drift on every simple two-ended bounce on a dense set of irrational levels forces surfacewise quasisymmetry and hence, by Rudolph's Theorem 1, a common Euclidean rotation symmetry. With dense irrational winding, a nonaxisymmetric equilibrium has ordinary bounce families of opposite mean drift on a common open rectangle of labels and E/mu. The separate two-sided bounds for k = sqrt(2 psi) in Landreman's sheared example also check out.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

.

### Sources used

- See the references in NOTES.md of the materials

### Tools used

GPT-6.3 Astra (OpenAI Codex CLI, reasoning effort "max"; one 2-8 h research run per result); each result independently reviewed by a separate GPT-6.3 Astra run (30 minutes, verdict "sound"; review notes under independent-check/); Claude Opus for editing the submission text

### AI trajectory

Session records are kept and available on request.

### Contributors

Yixiong Chen | Johns Hopkins University | | Schuture | solver

### Notes

The last step uses Rudolph's Theorem 1 (arXiv:2612.38852v1, credited). The whole chain is now checked in Lean 4.36: our implication from normalized bounce means to the exact geometric input, composed with Rudolph's formal library at a pinned commit, in which `QS.Rigidity.proof` compiles; every headline theorem depends only on the axioms propext, Classical.choice and Quot.sound (lean-full-build/ in the materials). The result was produced by AI agents and checked by independent AI reviews. The files first posted with this issue remain in the parent folder of the materials link.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
