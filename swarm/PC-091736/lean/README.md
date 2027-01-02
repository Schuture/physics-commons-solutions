# Finite identities in Lean 4

Run from the root in the supplied read-only environment.

```bash
source <lean-env>/scripts/env.sh
mkdir -p .tmp
cp -r <lean-env>/template .tmp/contrast-build
cp submission/lean/Contrasts.lean .tmp/contrast-build/Solution.lean
(cd .tmp/contrast-build && lake env lean Solution.lean)
```

Use a fresh destination when copying the template. There are no admitted goals. The statements at the end print subsets of the standard dependencies `propext`, `Classical.choice`, and `Quot.sound`.

**Proved under explicit algebraic hypotheses.** `Grid` describes the coordinate element, low-degree projection and coefficient functional on a commutative algebra. For the application use functions on the stations with pointwise multiplication, interpolation in the distinct station coordinates and extraction of degree p. Existence of those maps by the Vandermonde basis is explained in proofs.tex. `factor` writes the three-slot formula for signs (1,-1,0) as a product. `pure_low`, `response`, `one_charge` and `two_charges` verify its exact moment identities. The last two are the full sum over one and two inserted station functions. The file also checks the pair splitting with a weighted second charge, the third-slot square identity, cubic dilation cancellation and elementary threshold arithmetic. It does not formalize the stochastic, operator or information arguments.

**Proved finite algebra.** The ArrayContrast.Split namespace additionally proves the cubic correction, the three- and four-slot identities and the five-slot formula of §14 after clearing the product of the three witness factors, in any commutative ring. It includes the unique surviving split and a balancing inequality. The checks use ordinary algebraic normalization and integer arithmetic.
