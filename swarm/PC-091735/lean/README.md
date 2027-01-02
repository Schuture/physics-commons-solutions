# Finite lemmas checked in Lean 4.35.0

**Computer-assisted.** `CutLemmas.lean` is a single Mathlib file. From the run root, with the supplied read-only environment, run

```sh
source <lean-env>/scripts/env.sh
mkdir -p .tmp
cp -r <lean-env>/template .tmp/recheck-cuts
(cd .tmp/recheck-cuts && lake env lean -j 2 ../../submission/lean/CutLemmas.lean)
```

The final five lines print the dependencies recorded in `check.txt`. There are no extra axioms or proof placeholders. The results have the following scope.

* `sum_dif` inverts the mixed differences of an arbitrary real function on the subsets of a finite set. For a word whose nonzero shifts are indexed by the set, take the function to be the diagonal generator evaluated after that subset of shifts.
* `both_ends` verifies the forward and backward expansion of the squared phase increment in the quadratic remainder lemma. `move_singleton` verifies the exceptional singleton correction.
* `localization` is the doubled sum-of-squares localization identity in any associative ring. Only the partition identity and commutation of the sum with the tested element are assumed.
* `filter_transfer` proves the weighted spectral inequality used with the Chebyshev filter. The inputs are squared filter values, probability weights, energies relative to the cutoff, a pointwise amplification and cap, and the lower bound on the filtered mean energy. The conclusion bounds the mass of the low band.
* `gaussian_trace` checks the expected quadratic contraction against arbitrary signed matrices. It works for any finite weighted array with the specified identity covariance. It checks the algebra after taking second moments.

The norm estimates, Gaussian law, entropy bounds, and the spin-glass theorems are proved in the text. They are outside the formalization.
