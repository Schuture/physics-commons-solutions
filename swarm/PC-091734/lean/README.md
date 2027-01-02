# Finite lemmas in Lean 4

These files use Mathlib in the supplied read-only toolchain (Lean 4.35.0). From the run root, with the shared environment installed, run

```bash
source <lean-env>/scripts/env.sh
mkdir -p .tmp/leancheck
cp -r <lean-env>/template/. .tmp/leancheck/
cp submission/lean/*.lean .tmp/leancheck/
cd .tmp/leancheck
lake env lean -DwarningAsError=true BlockBound.lean
lake env lean -DwarningAsError=true PairedLevels.lean
lake env lean -DwarningAsError=true NoiseBound.lean
```

* `BlockBound.lean` proves the stopped-tree suffix estimate by induction with a different finite history type at each cut, assuming the per-fiber inequalities for the squared norms. It also proves the noncommutative local expansions in both dyadic arguments.
* `PairedLevels.lean` proves the two static chain equations in real coordinates, the squared norm of the unnormalized target, a bound on the squared norm of the correction vector, and the near-bin lower bound for the squared rate.
* `NoiseBound.lean` proves the two noncommutative inverse differentiation identities from the Leibniz rule, the endpoint separation for the additional scalar potential, centering and summation by parts for a finite record, and an absorption inequality used in the noise bound.

The Hilbert-space reductions, evolution equations, analysis and time bounds in the paper are handwritten mathematics. None of the files formalizes the full theorem. The build does not need to compile the unrelated template examples.
