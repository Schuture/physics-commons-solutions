# Two supporting inequalities in Lean

**[Formally proved]** `Solution.lean` uses Mathlib in Lean 4.35.0.

* `DiskPhoton.overlap_stable` bounds the inverse of the two-coordinate system occurring after the opposite phase choices. It covers complex unknowns and real coefficients with the stated signs. Conjugating one coordinate and changing signs gives the receiver's form.
* `DiskPhoton.packet_risk` bounds the sum of the squared risks when an involutive bit flip, or any permutation reversing the target sign, gives total variation at most $1/2$. The intermediate `pair_risk` works by the overlap of two probability measures. These are finite-outcome statements. The continuous and optical arguments are in the written proof.

From the run root use a fresh directory under `.tmp` and the supplied read-only Mathlib installation.

```sh
source <lean-env>/scripts/env.sh
project=$(mktemp -d .tmp/lean-repro.XXXXXX)
cp -R <lean-env>/template/. "$project/"
cp submission/lean/Solution.lean "$project/"
cd "$project"
lake env lean -j 4 Solution.lean
```

Both printed dependency lists contain `propext`, `Classical.choice` and `Quot.sound`. There are no admitted proofs. This does not formalize the asymptotic disk theorems.
