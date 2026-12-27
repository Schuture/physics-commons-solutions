# Additional check for the positive expansion

**Computer-assisted (certified).** This check is separate from the [original statement list](../README.md). It uses the **same** NERV-WMY beta-v1 proof data and the native toolchain of [how.md](../how.md). It supplies the continuum input for the [quantitative bootstrap](../../bootstrap/input.md), the [upper bound on the decay exponent](../../mirror.md), the [regular variation supplement](../../scaling/README.md) and the [conditional pure-power argument](../../powers/README.md). The short route to B1 in [NOTES.md](../../NOTES.md) is independent of this additional check. Run from the directory containing submission.

~~~sh
bash submission/cert/replay.sh native
bash submission/cert/four/replay.sh
bash submission/cert/four/compare.sh
~~~

Also checked with Lean 4.33.1.

~~~sh
bash submission/cert/replay.sh port
B1_VERSION=4.33.1 bash submission/cert/four/replay.sh
for f in raw.txt readable.txt deps.txt replacement.txt direct.log; do
    cmp submission/cert/four/output/$f .tmp/b1-replay/check-4.33.1/four/$f
done
~~~

These five files were byte-identical on the two runs, including the [4.33.1 log](output/port.log).

The [additional replay](replay.sh) uses [Extend.lean](Extend.lean) appended in place of the main function in [Direct.lean](../Direct.lean). It builds one additional proof term. At the end of the proof of CubicInput.direct, the original construction has produced a fixed scaling law and discards all except the diagonal lattice consequence. See CLMX/Conclusion.lean, theorem direct, in the [source archive](https://github.com/NERV-WMY/ising-cubic-critical-lean/releases/download/beta-v1/critical-derivation.tar.gz) and compare [the proof with the new ending](output/replacement.txt). The new term keeps the intermediate data by handing them to an arbitrary continuation. The transformation changes the result type throughout the eliminations, then the final application uses the fixed-set hypothesis, the full-to-subsequential theorem on CubicInput.spacing and the membership proof. The choice of bound variables in this syntactic transformation need not be trusted. The whole **new** proof term, including the changed result type, was submitted to the kernel after its dependencies. The [log](output/direct.log) gives 200,256 accepted kernel submissions, no additional axioms and no regenerated recursor differences.

The [comparison](compare.sh) reuses the standard comparison routine and [Dictionary.lean](Dictionary.lean). It checks the definitions of the ordinary mathematical constants in the added [raw interface](output/raw.txt), with [5,384 native matches and no mismatches](output/compare.log). The type of the new theorem uses a subset of the constants of items 2 and 8. The [unexpanded constants](output/opaque.txt) are specific to the field theory, including proofs used as implicit arguments. Their construction is part of the kernel check. The dictionary argument uses no interpretation of those predicates or of a normalization test. Only the fact that the normalization is a single common real factor at each mesh matters. The count of native matches is for the scan in this folder, which includes the list of definitions from the original check. The two counts are not additive.

## The implication used

**Proved by inspection and ordinary logic.** Here the numbers are from the [additional readable dump](output/readable.txt). The underlying critical state is the one identified in [the original guide](../README.md), including original items 12, 13, 48, 123–127, 156 and 186–199.

1. Item 1 holds for every predicate on the critical state. It therefore permits introducing a normalization test $p_0$, a law $\mu$ and a set $G$ satisfying the three displayed premises of its continuation, with the mesh fixed to item 8. For instance use as predicate the existence of just those data. The three premises are exactly those of item 2 at that mesh. Thus there is a real $\Delta$ with the scale covariance predicate for $\mu$.
2. Item 4 gives a kernel $K$ satisfying the predicate in item 15. By that definition $K_k$ is smooth on the injective tuples for each $k$. The order of differentiability is the infinite natural number in WithTop ENat. No integral representation of the other fields in item 15 is needed. Item 3 gives the conformal covariance of **that same kernel**, explicitly item 12. Item 5 gives a strictly positive value of the two-point kernel at some distinct points. The square radius in item 14 is Euclidean and the point in items 16–17 has three real coordinates. Item 12 uses all orthogonal matrices, including reflections.
3. Items 6, 8–11 give exactly [equation (B1)](../../bootstrap/input.md). The numerator of item 10 is the critical moment of the tuple and the denominator is the $k$th power of one and the same real function at the mesh. Item 6 requires coordinatewise injectivity in the limiting tuple. This condition is stronger than having distinct points and is enforced in the hand proof.

The analytic passage to a sphere-reflection Hilbert space and the proof of the expansion are separate mathematical arguments. They do not require any assertion about the discreteness of the field spectrum.
