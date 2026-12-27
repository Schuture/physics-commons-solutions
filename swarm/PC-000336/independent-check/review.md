Verdict: sound

## Summary

The claim is proved by the material as an **existence theorem for specially designed packings**. For every integer m ≥ 3, and along a sequence of contrasts D → 0, the material constructs a stationary, mixing random packing of disjoint identical balls (permittivity 1+D in vacuum, permeability 1, lossless) and proves that the full vector Maxwell operator almost surely has an occupied frequency interval with pure point spectrum and exponentially localized fields. I found no wrong or unjustified step on the proof chain, and no fatal or fixable error. "No periodic backbone" is true of the particle positions: almost surely no nonempty subset of the centres is periodic, there is no bounded-displacement matching to a periodic set, and mixing rules out Bragg peaks. It must not be read as "a generic disordered packing localizes". The probability law of the packing hides a long-range, gap-engineered template in its m-body correlations, and the localization comes entirely from the complete gap of that homogenized template. The material says this openly. The proof is a written one, not machine-checked, and parts of it were checked only by reading (last section).

## First wrong or unjustified step

None found.

## What is actually proved (claim as restated after review)

Sources: `proof/pairs.md` (Theorem J), `proof/cores.md` (C), `proof/jitter.md` (C′), `proof/thin.md` (C″).

Fix integers m ≥ 3, q ≥ 0, M ≥ 1 and put β = 20 + 1/M. For every sufficiently small allowance δ there are a D in [δ/12, δ/6] and a packing law, designed for that D, such that:

1. The law is stationary and mixing. All balls are identical and disjoint. Almost surely the centres contain no nonempty periodic subset and have no bounded-displacement matching to a periodic set.
2. Given the parent locations, grouping and orientations, any 2m−1 sphere displacements are independent and uniform. The design is visible only from order 2m on.
3. Almost surely an explicit interval J, of relative width Θ(δ^{β(m+q)}), lies in the Maxwell spectrum, and the spectrum in J is pure point with exponentially decaying eigenfields. Decay lengths are O(δ^{−β(m+q)}) wavelengths. The interval has many modes: the mean mode count in J is asymptotic to that of vacuum.

The verbatim claim needs only the qualitative part (J with any m ≥ 3). The width is that of the constructed window, not of the best possible one.

### Is there a hidden periodic backbone?

| Question | Answer |
|:--|:--|
| Is there a periodic subset of centres, or a lattice the centres stay close to? | No. The parents come from Poisson inputs and the displacements have continuous laws, so even three centres in arithmetic progression have probability zero. |
| Are there Bragg peaks or a preferred phase? | No. A uniform random phase plus infinitely many independent layers makes the phase decorrelate, so the law is mixing. |
| Is the *law* free of a template? | **No.** The m-body correlation of each group is biased by s = 𝔰(Φ₀(anchor)). Here 𝔰 encodes a designed dielectric pattern and Φ₀ is a random map with strain ≤ 12U^{−400}. |
| Is that template periodic? | In T and J it is a very slowly strained periodic crystal. In N, C, C′ and C″ it is a random word in eight arrays with a common gap, provably not close to any weakly strained periodic scalar (N2), but still built on a reference grid with common reflecting layers. |
| Are correlations short-range? | No. They decay like r^{−2+o(1)} in the C family. |

So the result covers engineered, correlated packings. It proves no localization for independent or hard-sphere-equilibrium packings. For finite-range laws the material claims only a finite-size, finite-time variant (`proof/finite-range.md`) and says itself that this does not prove infinite-volume localization.

## Mechanism, and why it closes

1. Longitudinal static dipole interactions make the effective scalar permittivity depend on the bias s first at order D^m, with a coefficient bounded away from zero.
2. The microscopic pitch h is a free parameter. It is taken as a huge power smaller than the template, so homogenization errors (below about U^{−5} in frequency) are far below the gap half-width d (about U^{−103/200}).
3. The homogenized template is a crystal, or a word of arrays, of contrast ρ ~ D^m with a complete Maxwell gap.
4. The physical packing deviates from it only on rare regions (J), or in large zero-bias cores between gapped walls (C family). A multiscale analysis with a Wegner bound from the independent displacements gives localization of all states in the window.

The existence of a complete gap at arbitrarily small contrast has two supports: the written proof in Parts I–III, which adapts Krutikov's construction, and Krutikov's own public Lean theorem PC-3620 (not recompiled here). The exponents rest on Parts I–III and their sharpened versions only.

## Issues found

| # | Severity | Where | Issue |
|:--|:--|:--|:--|
| 1 | cosmetic (scope) | claim title | "No periodic backbone" needs the qualifier above: the law contains a hidden gap-engineered template with long-range correlations. |
| 2 | cosmetic (scope) | pairs.md §1, jitter.md §3 | The law is designed for one contrast. D = D₀/6 with D₀ a power of two, so the theorem gives a sequence D → 0 with a different packing for each D. It does not say that one fixed packing localizes for all small D. |
| 3 | cosmetic (scope) | jitter.md (DC3), §3 | The onset is astronomically small. My evaluation of the cap in C′ is D ≤ 10^{−4149} for m = 3; J and C have D < 10^{−32} by the material's own statement. The task says constants do not matter. |
| 4 | cosmetic | shorter.md §2 | "Sufficiently small fixed ν" is a real condition. In a sub-review test the trace reserve in the gradient channel near the Brewster angle was negative at ν = 10^{−2} and positive at 10^{−3}. The text fixes ν first, so the proof is fine. |
| 5 | cosmetic | power-layers.md, power-channels.md, power.md | D₀ means an absolute integer in Parts I–II and the contrast allowance in Part III (flagged in the text). |
| 6 | cosmetic | power.md §2 | A display is missing a backslash ("qquad"). |
| 7 | cosmetic | localization.md (15) | The commutator bound ‖[T,φ]‖ ≤ 1/π is used but not displayed. |

Fatal: none. Fixable: none.

## What was rechecked, and how

**Rerun of the author's scripts.** 20 scripts belonging to the packing proof (pairs, poisson, power_packing, power_static, jitter, cores, thin, rate, density, implant, inertia, power_medium, power_layers, power_channels, caps, sharp_layers, words, tetra, weighted, collars), run as `python3 code/<name>.py` in a copy under `.tmp/mat`. All exit 0 and every output is byte-identical to the shipped `data/<name>.log`. These are small-case tests, not certificates of the theorems.

**My own scripts** (copies with outputs in `submission/checks/`, all pass):

| Script | Result |
|:--|:--|
| `check_groups.py` | Signed trace (−1)^{m−1}(2+(−2)^{m−1}) = 0, 6, 6, 18, 30, … for m = 2, 3, 4, 5, 6: it vanishes at m = 2, which is why m ≥ 3 is needed. Mixed derivative of (DC4) is 50.7 (m = 3) and 130.9 (m = 4), against the required 2^{−4m²}. |
| `check_response.py` | (J8): near pair .17567 > .175, all others .06074 < .061, net 1.12e−14 > 1e−14. (Q8) constant 136.3 ≤ 200. (CA1), (CA7), (CA11), (TA2), (TA3) close. |
| `check_params.py` | All exponent conditions for β = 20 + 1/M hold exactly for M = 1, 2, 3, 5, 10, 50, and also for the base exponent 200. |
| `check_layer_algebra.py` | Identities (A8), (A9), H = diag(I,−I) and LN = P+Q−tI hold symbolically. |
| `check_barriers.py` | For all p in [−1/4, 3], both polarizations and ρ = .1 to .01, some barrier word has log\|λ\| ≥ .0035ρ². The minimum is near the Brewster angle, where one pair alone fails (0), as the text says. |
| `check_horizontal.py` | (B14): growth 1 + .78ξ, against the required 1 + ξ/2. All-orders identity and basis claim (LA1)–(LA3) exact for j = 0 to 4. |
| `check_jitter_law.py` | Exact rational model of (DC2) with two groups and fully correlated mean-zero bias: all (2m−1)-point marginals equal the independent law and the 2m-point law differs. With non-centred bias this fails at order m, so the exact centring in (DC6) is needed, and it is there. |
| `check_onset.py` | Cap of issue 3; strain sum of the M phase layers ≤ 12U^{−400}; (M3) constant. |

**Attempts to break the argument, none successful:** m = 2 (excluded correctly); grazing, Brewster and normal incidence; longitudinal (gradient) kernel in the localization proof; degenerate eigenvalues in the Wegner bound; polarization-dependent sign of the response to a displacement; unbounded range of the Poisson construction; discrete spectrum of the odometer strings (random integer shifts restore mixing); non-centred bias.

**Read by hand, no error found:** Theorems P, Q, J, I, O, N, M, C, C′, C″ and D″ in the parts the claim uses; the trace bound and the pure-point argument of Theorem L; the reductions in Parts I–III.

**Second pass on the least trusted step.** I re-derived by hand, line by line, the layer lemma (`power-layers.md`, (A2)–(A10)), its all-orders version (`all-orders.md`, (LA1)–(LA5)) and the reflector estimates (`caps.md`, (LB2)–(LB6)). Points that decide the exponent:
- Part I: every needed operator is available at grade j with q ≤ (j+1)/2 control leaves, so q − 3l ≤ 2 holds in each column and the corrections have size η^l e^{1−3l} = O(ρ^{2+l}). The columns beyond 220 cost ρ^{221} against the required h^{10} ~ ρ^{200}.
- All orders: q ≤ 2k+1 at length ≤ 2r+1+2k gives η^l e^{1−2l} = O(ρ^{2+αl}), which is o(e). The columns beyond 26/α cost ρ^{26} against ρ^{24}.
- Caps: the trace reserve is of order s² because the maximizing matrix is symmetric, the constant C₁ does not depend on K, and the real-cone argument removes all vertical resonances with |p| ≤ 2c₀ρ in both polarizations.

No error was found.

**Three parallel sub-reviews** (automated agents I launched, scripts in `.tmp/agent_gap`, `.tmp/agent_loc`, `.tmp/agent_exp`). I read their reports but did not repeat all their checks. None found a fatal or fixable error.
- Deterministic gap (Parts I–III): power law closes, with excluded length Z g L² ~ ρ and residual h^{10} ≪ g.
- Localization theorem (localization.md, twist.md, collars.md): the induction closes. It needs a probability exponent above 94.5 and uses 100.
- Sharpened exponents (all-orders.md, shorter.md, caps.md): identities exact for j ≤ 8; about 5,200 barrier tests without an uncovered direction.

**Cited sources opened** (through a fetching agent):
- Figotin–Klein, CMP 184 (1997): the background is assumed periodic with a spectral gap, the perturbation is of alloy type, and localization is near the gap edges. It also needs a lower coverage bound for the perturbation, and the edge theorem needs a thin-tail condition on the marks. The material states these restrictions correctly and does not use the theorem as an input for the packing.
- PC-3620 README and commit page (commit `abc83be`, 15 December 2026, before the freeze date): it claims a Lean proof of `bcc_arbitrarily_small_contrast_at_high_bands`, a complete gap for permittivities in [1, c] with c < 1+δ, at high bands on the bcc lattice, in a transverse Fourier variational model. This matches the citation in packing.md §1, which adds the translation to the Maxwell spectrum.

**Prior literature** (five web searches, freeze date 2026-12-24): no earlier rigorous localization result for sphere packings without a periodic background was found, and no public PC-336 solution. The nearest rigorous result is Figotin–Klein (periodic background). The dielectric-particle results found are numerical (Yamilov et al.: no localization for the dielectric spheres tested; Grynko–Förstner: evidence for irregular high-index particles). A search cannot prove absence.

## What was not checked

- The proof is not machine-checked, and there is no end-to-end numerical test of the layer lemma (A4), of a full gap, or of a localized packing. The parameters are far out of numerical reach.
- Checked by hand only, with no numerical or machine test: the column inductions (A10) and (LA5) as a whole, derivative-loss accounting, the shell count at the new scales, and the perturbation argument in caps.md §3.
- The PC-3620 Lean source was not compiled or read. The packing chain does not need it once Parts I–III are accepted.
- Not read: drive, local-inverse, three, finite-range beyond its statement, and the notes on crystals, numerics and low frequencies (for example examples, fractional, spectral-average, edges, bloch-tail, flat, blocks, winding, grid, energy, pulse, beam, velocity, front, threshold, rayleigh). The packet and independent-displacement notes were read only in part, and twist and random-counts only by a sub-review. The extra statements that rest on these notes (pulse tests, low-frequency density bounds) are outside this verdict.
- The material also claims an error in one step of Figotin–Klein's acoustic paper (`refs/sign.md`). I did not check that; the packing proof does not use it.
- `cert/*` and `sim/*` were not rerun. They concern higher-contrast crystals and are not used by the packing proof.
