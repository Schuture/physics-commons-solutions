# Notes: universal conductance fluctuations of the strip

Status labels: **[Lean]** proved in Lean (no `sorry`, axioms `propext`, `Classical.choice`, `Quot.sound` only),
**[paper]** derived on paper only, **[conjectured]** not proved.

## Main result

**[Lean]** `UCF.StripLimits`: for all admissible `(E, h1, h2)`
`lim_{s→∞} lim_{N→∞} lim_{n→∞} Var(g) = 2/15` for the strip at zero field and `1/15` for the strip with field.
The existence of the limit over `N` at every fixed `s > 0` is part of the proof.
Names in the development: `Wire.strip_both_aux`, `Wire.strip_orthogonal_aux`, `Wire.strip_unitary_aux`, `Wire.strip_profile_aux`.

Official checker on this directory (2026-12-23 07:11 EST):

    {"valid": true, "level": "A", "milestone": "L4", "score": 100.0, "message": "kernel accepted ucf_strip_both; 372.92s; built-in frozen records (local ledger unavailable); sampled peaks (bytes) workspace=861544350, artifact=43798768, process-tree RSS=10164310016", "records_version": "91af7acf2cb8"}

## Idea of the proof

State variable: `Q = 1 - 2 (1 + M M*)^{-1}`, a `2N x 2N` Hermitian matrix, `‖Q‖ ≤ 1`, block off-diagonal, `Q = 0` for the empty wire.
Flux conservation gives `g = N - (1/2) Re Tr Q^2 = N - Tr R R*`, where `R` is the lower left block of `Q`; put `T = 1 - Q^2`.
The observables are traces of *words* in the letter `Q` and in diagonal matrices ("decorations").

1. The expected change of `Tr(word)` in one slab of strength `τ` is `τ² E[L Tr(word)] + O(τ³)`, with
   `L Tr(word) = N · G(normalised traces) + error of order 1`, `G` quadratic and closed on words with no more letters `Q`.
2. Fourth central moments of all trace words are bounded uniformly in `N` (discrete Gronwall argument in the number of slabs).
   So normalised traces satisfy a law of large numbers with variance `O(N^{-2})`.
3. One ultrafilter below `atTop.curry atTop` on pairs `(N, n)` handles both limits. The limits `φ_t(word)` solve `φ' = G(φ)`, whose
   solution is unique, so they do not depend on the ultrafilter.
4. Key point: `f_{a,b} = Tr(a R b R*)` (up to the position of the star) has a generator that is a *product of two such
   functionals* up to `O(1)` terms with small variance. Hence the covariance `c(a,b;d,e) = lim Cov(f_{a,b}, f_{d,e})` solves a
   closed linear equation `c' = c(𝒦a,b;d,e) + c(a,𝒦b;d,e) + c(a,b;𝒦d,e) + c(a,b;d,𝒦e) + γ(a,b;d,e)`, `𝒦a = w (κ_t(a) - 2 w̄ a)`,
   whose source `γ` (carré du champ) only involves the law of large numbers. No fluctuation hierarchy is needed.
   The limiting variance at length `s` is `c_s(1,1;1,1)`.
5. As `s → ∞` the backward solution of `p' = -𝒦p` becomes constant in the channel, and so does the relevant part of
   `γ`. With `θ` = inverse of `lim (1/N) Tr T`, the variance becomes `(4/β) ∫ x^4 (2/15) dx/x = 2/(15β)`.

## Statements proved in Lean, by module

`Solution.lean` is the concatenation of these modules, each in a section `ModX`. All rows are **[Lean]**.

| Module | Content |
| --- | --- |
| Core, Cov, CovBound | the structure `Gen N r w X` (linear, flux conserving, covariance of the entries, sign symmetry, time reversal for `r = 1`); exact covariance contractions and bounds |
| Flow | flux conservation of the wire, `g = N - (1/2) Re Tr Q²` (`conductance_eq`), expansion of `Q` along one slab with explicit remainder |
| NoiseMoments, Jets, Engine, WordObs | Gaussian moments, calculus of third order jets, `EV_step`: one slab changes an expectation by `τ² E[gen F] + O(τ³)` |
| Words, Contract, ContractSum, Gener, GenerBound | `LW_eq`: generator on a trace word = `N·GG` + `errW`; `errW_norm_le`: `errW` is bounded in terms of the number of letters |
| Fourth, FourthStep, FourthStep2, GenV4, FM | `FM`: fourth central moments of normalised trace words are bounded uniformly in `N`, in `j ≤ n`, and in the word, for `n ≥ n0(N)` |
| Scale | reduction to weights `≤ 1`; `strip_bounded_aux : UCF.StripBounded` |
| UltraLim | limits of discrete evolutions along an ultrafilter, Gronwall uniqueness for families, iterated limits |
| TDefs, TGen, StateFacts, LimDefs | exact action of `GG` on words in `T`; inequalities (positivity, Cauchy-Schwarz) for admissible `Q`; limit objects |
| LLN1 to LLN5 | `Model.limState`: the limits of the normalised traces lie in the closure of the state set and solve the limiting equation; `Model.phi_indep`: independence of the ultrafilter |
| LimSys2 | `LimState.sys2`: the equations and inequalities for `φ(dT)`, `φ(dTeT)`, `φ(T³)`, `φ(wT³)`, `φ(wRTwTR*)` |
| JM, ErrVar | `errW_var`: the variance of the generator error is `≤ C/N`; `cross_bound`: second moments of the entries that link time reversed channels |
| Gamma | exact carré du champ of `f_{a,b}`, its limit, bounds, and `γ(1,1;1,1) = 2(1+r) φ(wRTwTR*)` |
| Cv, CvLW, CvLin, CovDer, CovLim, CovSys | algebra of covariances, one time step, `Model.sys3`: the limiting covariance solves the closed linear equation; `Sys3.unique` |
| AnaDefs, AnaFlow, AnaMain | `Ana.main`: every solution of the limit system satisfies `|c_s(1,1;1,1) - 2/(15β)| ≤ ε` for `s ≥ S0(ε)` |
| RiemannAngle, GenStrip | channel averages converge to `(1/2π)∫`; both strip ensembles satisfy `Gen` with `w = 1/|v|`, `r = 1` at zero field and `r = 0` in the field |
| Final | assembly |

## Not done

- **[paper]** `IdealFormula` (hence `IdealLimit`, `IdealBounded`). Sketch only: the generator of `g` is `-(1/N) g² + O(1)`, and
  `g/(1+(s-t)g/N)` removes the leading drift, which leads to `F(s) = (4/β) ∫_0^s ((1+t)/(1+s))^4 (τ2-τ3)(t) dt`. Not formalised, and the
  remainder terms were not written out. The covariance of the ideal ensemble (variances `1/(N+1)` and `2/(N+1)` in `b`,
  independent diagonal entries of `a`) differs from the structure `Gen`, so the Lean development does not cover it as it stands.
- No rate of convergence is claimed, in `N` or in `s`, and no closed formula for the profile `F(s)` of the strip.

## Approaches that failed or were corrected

- No strategy had to be abandoned.
- First guess for the time reversed part of the carré du champ had the factors `1 ± Q` in the wrong order. A numerical test found it, and the
  corrected identity `γ(a,b;a',b') = γ⁰(a,b;a',b') + r γ⁰(a,b;b',a')` is the one proved in Lean.
- A single long `nlinarith`-style proof of the fourth moment step exceeded the heartbeat limit; it was split into scalar lemmas.
- Numerical scripts (random matrices, identities to about `1e-17`) were used only to find and test identities. Nothing in the proof depends on them.
