# Finite lemmas

**Proved in Lean 4.35.0 with Mathlib.** `Finite.lean` proves `Threshold.fiber` (S3's finite normalization inequality using an arbitrary probability vector that rescales to the estimated mass, including the zero case), `Threshold.factor` and `Threshold.endRow` (the factorization and cross-multiplied negative polynomial bound for the reference row in `sec:verythin`). The last uses $v=b(2+b)$ and $0\le b\le1/2$, including the endpoints. These three lemmas do not formalize the entire analytic or interval proof.

From the root on the supplied machine

```bash
source $LEAN_ENV/scripts/env.sh
mkdir -p .tmp
cp -a $LEAN_ENV/template .tmp/check-lean
cp submission/lean/Finite.lean .tmp/check-lean/
(cd .tmp/check-lean && lake env lean Finite.lean)
```

Use a fresh destination for the template. The checked run printed `check.txt`, with only the usual `propext`, `Classical.choice` and `Quot.sound` axioms. The build uses the shared dependency cache. No admitted lemmas or custom axioms are used.
