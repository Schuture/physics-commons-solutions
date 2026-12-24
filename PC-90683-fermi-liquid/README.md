# Three-dimensional fermions down to temperature exp(−c g^(−1/a)): the renormalized theory on a polylogarithmic domain

[Physics Commons PC-90683](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90683)

Spin-1/2 fermions in three dimensions with spherical Fermi surface, local quartic interaction g, momentum cutoff and a counterterm that keeps the Fermi surface fixed.

1. `polylog_periodic` (`PolylogPeriodic.lean`). There are a natural number a and T₀ > 0 such that for all 0 < T ≤ T₀ the renormalized theory exists and is analytic in g for |g| < 1/|log T|^a: counterterm, infinite-volume limits of all correlation functions along periodic boxes, vertex function without pole, dressed two-point function and Fermi-surface condition. The counterterm, the self-energy and its first derivatives in frequency and momentum are bounded by constants that depend neither on T nor on g.
2. `power_criterion_third` (`PowerCriterionThird.lean`). For every p > 1/3 the same holds for |g| < T^p with sharp boxes, and the second derivatives of the self-energy are bounded uniformly as well.
3. `renormalized_quarter` (`RenormalizedQuarter.lean`). For every p > 1/4 the renormalized theory exists for |g| < T^p with sharp boxes.
4. `LinearDomain.lean`: without a counterterm, all correlation functions are analytic for |g| < cT.

The exponent a in 1 is large (the proof gives a ≥ 176) and was not optimised. The definitions for periodic boxes are in `PolylogPeriodic.lean`; they differ from `FermiLiquid.lean` only in the propagator inside the finite box.

Open: a = 1, that is |g| < c/|log T|, and second derivatives on the polylogarithmic domain.

Each file compiles alone with `FermiLiquid.lean`; the longest takes about 12 minutes. `NOTES.md` describes the proofs. `trace/session.jsonl` is the redacted session record, with long entries shortened.
