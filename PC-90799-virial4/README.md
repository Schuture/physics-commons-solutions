# The Endo–Castin formulas for the fourth cluster coefficients of the unitary Fermi gas

[Physics Commons PC-90799](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90799)

Two species of fermions with mass ratio α = m↑/m↓, contact interaction of infinite scattering length between the species, in a harmonic trap of frequency ω (ω stands for ħω/k_BT).

**Theorem** (`virial4_full` in `Solution.lean`). For every ω > 0:

1. B₃,₁(ω) = I₃,₁(ω) for 0 < α ≤ 9/2;
2. B₂,₂(ω) = I₂,₂(ω) + 1/(32 cosh ω cosh³(ω/2)) for 5/68 < α < 68/5.

Here B are the cluster coefficients of the trapped contact Hamiltonians and I is the integral of Endo and Castin over the logarithmic derivative of the determinants of their operators M(iS). The theorem includes that all partition functions involved are finite, that the determinants with cutoff are positive and their logarithmic derivatives converge, and that the integral over S and the sum over channels converge absolutely.

- `Virial4.lean`: definitions and statements (quadratic forms, min-max values, partition functions, kernels, determinants).
- `Solution.lean`: the complete proof, one file of 160,000 lines. Compiling it takes about 45 minutes and 21 GB of memory.
- `PROOF.md`: guide to the proof. `POSITIVITY.md`: the lower bound for 2+2 particles up to mass ratio 68/5, which uses a numerical certificate checked by the kernel.
- `trace/session.jsonl`: redacted session record, with long entries shortened.

**Open.** The formula for B₃,₁ at 9/2 < α < 13.384, and the one for B₂,₂ at 68/5 ≤ α < 13.607 and the mirror image of this range.

**Conventions.** The logarithmic derivative is read with a cutoff: 0 < x ≤ X for 3+1, and |x| ≤ X, u + cosh x ≥ exp(−2X) for 2+2; the limit X → ∞ is taken at each S.

The words "pinned", "corrected" and "patched" in comments of `Solution.lean` refer to an earlier version of the definitions in which three integrals of the quadratic form lacked parentheses. `Virial4.lean` in this folder has them.
