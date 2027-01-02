# Small verified lemmas

These five Lean 4.35.0 files compile separately. They establish selected lemmas used by the proof, and do not formalize the full reduction or any literature claim.

* `Contacts.lean` uses `Std` alone and finite case analysis by the kernel. With the dot product represented by $4h=2\,\mathrm{Swap}-I$ and an unnormalized two-spin singlet, it verifies every entry of the compressed cycle, all vanishing first-order links, their squares and the two orderings of the mixed products for equal and opposite endpoints. Divide a sandwich by two to normalize the singlet. The three printed lemmas need no axioms.
* `Transport.lean` treats arbitrary noncommuting group-valued hops. Edges follow parent and depth data of a rooted forest, with inverse hops on reversal. For any finite walk the product telescopes, so two walks sharing endpoints agree and every closed walk is trivial. This applies to the interior forest in Section 6, with multiplication ordered along a path. The printed theorems use `propext`.
* `Estimates.lean` proves the four-corner polynomial identity in the sampler gap proof, positivity of its two-coordinate deletion block, the single-edge flow energy identity, and the two branches of the exponent identity in Section 14. The real-number calculations use the standard Mathlib axioms `propext`, `Classical.choice` and `Quot.sound`.

* `Private.lean` proves cancellation of single uses of the outgoing hopping, a quadratic bound on the virtual term, and the compression estimate in Section 7 in an arbitrary normed ring. For the first two results $P$ is the private charge projection, $J$ the hopping with outgoing term $L$ deleted and $Q$ the virtual projection. For the last, the two contractions have complementary parts bounded by $t$ and the error is bounded by $\|K\|t^2+2\|D\|t+\|PDP\|$. The physical identification and the hypotheses on these operators are proved on paper.
* `Band.lean` proves the norm estimates of Lemma 6 after scaling the gap to one. Given the graph equation, $\|Y\|\le 2b$, the metric bounds and the smallness hypotheses, the first and second order errors are at most $4b^2$ and $12tb^2$. Existence of the graph and the metric bounds are proved on paper. Both this file and `Private.lean` use at most the same three standard axioms as `Estimates.lean`.

From the run root, using the supplied read-only dependencies and a new local project directory, run

```bash
source <lean-env>/scripts/env.sh
root="$PWD"
mkdir -p .tmp
cp -a <lean-env>/template .tmp/lean-replay
cd .tmp/lean-replay
export LEAN_NUM_THREADS=3
for file in Contacts Transport Estimates Private Band
do
    lake env lean -j 3 "$root/submission/lean/$file.lean" || exit 1
done
```

Each run should exit zero and print the dependencies of the indicated theorems. The files contain no admitted statements or native decision procedure.

