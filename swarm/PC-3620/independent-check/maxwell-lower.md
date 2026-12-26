Verdict: sound

# Review of the claim W_M(δ) ≥ c δ⁴/log(1/δ), 0 < δ ≤ 1/2

## Summary

The claim is proved by `files/material/NOTES.md`, §§1–9. I read those sections line by line, re-derived the algebra, recomputed every parameter inequality and tested each main step with my own code. I found no wrong or unjustified step. The proof has four parts. (i) A periodic one-dimensional finite-gap potential W = w₀' + w₀² has all its bands below 3/2 within .151q of the grid qℤ, with ‖W‖∞ ≲ (q log(1/q))^{1/2}. (ii) The auxiliary operator (curl + w×)(curl − w×) acts on all vector fields and splits exactly into 3×3 blocks with eigenvalues 0, s, s, where s = e₁+e₂+e₃. Because 1/q is a half-integer, s stays at least q/25 from 1. This treats both polarizations at once and needs no divergence constraint. (iii) The low-frequency Schur complement of the auxiliary operator is reproduced, up to a bounded congruence and an error of .0023q, by curl curl − 𝓔 with a real symmetric tensor 𝓔. (iv) 𝓔 differs from a scalar by at most (δ/1024)², so scalar products of layers with 1 ≤ ε ≤ 1+δ realize it, and a compactness argument keeps the exclusion uniformly in quasi-momentum. The scale is set by (q log(1/q))^{1/2} ≲ δ², which gives relative width q/1000 ≳ δ⁴/log(1/δ). The proved bound is 10⁻⁶⁹ δ⁴/(400 + log(1/δ)), so c = 1.7·10⁻⁷² works in the form stated in the claim.

**First wrong or unjustified step:** none found in §§1–9.

**Scope:** the verdict covers this claim only. The supplements (`FLATTEN`, `TRIAD`, `MOMENTS`, `INDEX`, `LATTICE`, `BINARY`, `OBSTRUCTION`, `POLARIZATION`, `DETERMINANT`, `MIXED`, `SELECTIVE`, `BASE`) claim stronger, different or earlier results. I did not review them, and §§1–9 do not use them.

## The Maxwell construction, step by step

| Step | What I did | Result |
|---|---|---|
| Block splitting, §6.1 | By hand: component j uses the partner basis in coordinate j, so curl − w× acts as v ↦ k×v. Numerically at O(1) amplitude, dimension 1029, on all vector fields | Spectrum equals {0} ∪ {e₁+e₂+e₃, each twice} to 1.5·10⁻¹³ |
| Divergence constraint | The auxiliary operator, the Schur complements and the electric equation all live on the full space H_curl. Longitudinal fields have symbol −1 and stay invertible. For λ ≠ 0 a magnetic eigenfield H gives E = 𝓔⁻¹ curl H ≠ 0 solving curl curl E = λ𝓔E | Correct. No constraint is dropped |
| Expansion (36) | By hand (w is a gradient, so curl w = 0), and numerically | Exact in computer algebra for arbitrary profiles w_j(x_j) and arbitrary fields |
| Congruence (37)–(38) | Expanded all second-order terms by hand using TA = −A, GAU = −ZAU and T(I+∇div) = −Δ−1 | Exact cancellation. In the Fourier model ‖E₁‖ ≈ 3.3 η³, where η is the amplitude of w. On random matrices that satisfy only the abstract relations the defect is also third order, and dropping R₂ leaves a second-order defect |
| First-order operator (39) | By hand: the second derivatives cancel, and K_m = g_m(e_m wᵀ − w e_mᵀ) with g_m = Σ_{j≠m} w_j' | Exact in computer algebra, including that K_m is skew and independent of x_m, which the later steps need |
| Skew synthesis (41)–(43) | By hand for both roles of each axial mode | 𝒲₁ = −ΣK_m∂_m with no multiplication term, exact in computer algebra |
| Filter (45) | Evaluated the kernel cost in closed form at the largest value (32) allows | 2.3·10⁻⁶, against the bound of 10⁻⁴ used |
| Rotational second-order term | Recomputed the weighted averages (2/5 on the axes, 3/5 on the diagonals) and 𝒲₂ = α²t²(11/15 + Tℓ) | Exact in computer algebra |
| Errors (42), (48), (49), cubic parity | By hand. The odd coordinate sum of all 14 shifts excludes three-shift returns. The worst sampled ratio in (42) is 1.04 against the claimed 1000 | Correct |
| Whole matching step | My own finite Fourier model with three different profiles and all 14 shifts | Defect .01–.06 η², against 1.1–2.1 η² without the skew synthesis. It falls as .030, .016, .010 η² for α²/η = .04, .02, .01, as the α²‖V‖ term predicts. No growth when the period doubles (low dimension 108 to 813). Over 16 quasi-momenta it stays between .038 and .056 η². These include a zone corner, a face, points near zero, modes exactly on |p| = 1 and |p| = 2, and nine random points. Over 16 further random profiles, including one or two active axes and very unequal amplitudes, it stays below .017 η², with η now the largest axis amplitude. Four short hill-climbing searches for the worst profile and quasi-momentum (53 trials) found at most .018 η² (`adversarial.py`). One run with oversized Y (sup 3.45, against .04 in the proof) gave .33 η², as the α²t²y² term in (48) predicts |
| Both polarizations at a tuned resonance | Chose k₃ so that e₁+e₂+e₃ = 1 exactly | The tensor problem has two near-zero levels, .003 and .016 η². Without the synthesis the second is .19 η² |
| Parameters (31)–(32), (47), §8.3 | Recomputed with 60 digits for log(1/δ) from log 2 to 10¹⁵ | All hold. Total error ≤ .00226q, below the q/250 used |
| Dependence on λ, end of §8.3 | Computed the change of the reduced operator for λ−1 = ±10⁻² and ±10⁻⁴ at four quasi-momenta | change is 1.002 times the shift in λ, against the factor 20 used |
| Layers (50) | By hand: (1−ρ_jS)e_j is curl-free and its product with ε is divergence-free. Checked the range of ε | Effective tensor is exactly c₀𝓔_c. (ε−1)/δ lies in [.487, .513] |
| Limit and gap, §§9.1–9.2 | Read the div-curl argument, the compactness in quasi-momentum and the existence of spectrum on both sides | Correct |
| Layered scalar medium against its tensor limit, §9.2 | My own finite elements on a 2D-periodic cell with four boxes, layer directions that differ between boxes (axes or 45°), generic quasi-momentum and larger contrast (ρ from .35 to .6) | Both polarizations converge. Over the five lowest levels the deviation falls from .059 to .0045 (H₃) and from .18 to .0049 (E₃) as n goes from 1 to 8. At n = 16 it is .0021 and .0007 over the three lowest. A deliberately wrong limit is off by .22 |

## The one-dimensional lemma (§§2–5)

* **Finite-gap equations (7)–(12):** re-derived. E F = P holds to 4·10⁻¹⁵ by quadrature with four gaps.
* **Root interaction (14)–(16):** all stated decimal sums recomputed, and certified with interval arithmetic for every N (also the thin margins in §4.2). The column and row sums are bounded by .923 < .95. Actual norms are .18 to .22 for N = 6 to 200, and stay there with endpoint errors at the edge of (6) and tilts of oscillation .05. The tightest margin is −.15 + 3(.048) = −.006 < 0 in the box argument. It holds.
* **Frequencies and right inverse (17)–(24):** (23) agrees with finite differences to 5·10⁻⁸ relative. The sup norm of the right inverse is 8.8 to 9.7 for N = 6 to 200, against the claimed 10⁹, with no growth in N. This uniformity matters because it allows exact periodicity with L ~ N.
* **Concentration (25):** the positive correlation argument is valid because the Vandermonde weight is log-supermodular. By quadrature with four gaps the worst log-moment ratio is .033 against 1.25. Averages along long orbits with 20, 40 and 100 gaps give a variance ratio of at most .057 against 2.5, with no growth in N, and reproduce the mean E F/P = 1 to within .5%.
* **Small w₀ (27)–(30):** the Riccati equations and the comparison w_s − ρ_s < w₀ < w_s + ρ_s were re-derived and checked on orbits. For N = 20 to 160, sup|W|/√q stays between 2.6 and 3.0.
* **End to end:** I built periodic potentials with 4, 6 and 12 gaps and computed their Floquet spectra with plane waves (cutoff |p| ≤ 7), using no finite-gap theory. No eigenvalue lies inside any prescribed gap, to within 10⁻⁷q, and no band extends further from qℤ than the adjusted endpoints allow (.1607q in both for N = 6). All triple sums stay .020q to .040q from 1. My periods are short (300 to 700), so the endpoints move by .011q to .021q instead of the .001q in (6), and the margin q/25 is not guaranteed for these examples.
* **At the tolerance used in the proof:** with 4 and 6 gaps and periods 8000 and 9000 the endpoints move by .0005q and .0004q, within (6). Transfer matrices over the full period put every gap edge at the predicted place to 2·10⁻⁴q. The largest band distance is .1503q, so the guaranteed margin for triple sums is .049q, above the q/25 in (5). With 10 gaps and period 12000 the motion is .0011q, just over the tolerance, and the margin is still .0466q.
* **Derivatives in (3):** on sampled orbits w₀ and its first three derivatives stay below 2.6 √q B^{3/2}, against the claimed 10⁴.
* **A false alarm, resolved:** my first run used cutoff |p| ≤ 3.2 and showed an excess of .005q for N = 6. It vanished at the higher cutoff, so it was my truncation error and not a defect of the lemma (`orbit_low_cutoff.txt`).

## Issues found

| Severity | Issue |
|---|---|
| fatal | None |
| fixable | None in §§1–9 |
| cosmetic | The headline in `result.json` and `NOTES.md` mixes the reviewed bound with stronger supplementary results that have separate proofs. Only (1) should be cited on the strength of this review |
| cosmetic | Constants are extremely small, and the layered medium has no lower bound on feature size. The notes say so |
| cosmetic | Several estimates are only sketched, for example the constants in (38) and (48), and some margins are thin. Those I recomputed are correct |

## Sources and prior claims

* K. Pankrashkin, *Spectral theory of differential operators* (2022): I opened the PDF. Theorems 1.61, 2.25, 2.32, 2.33, 3.11, 5.1 and 5.2 say what the notes use them for.
* I searched the web, arXiv, Zenodo and GitHub and found no earlier claim of a δ⁴/log(1/δ) width, and no published rigorous lower bound on the width as a power of δ. `files/problem.md` mentions two weaker precedents: the heuristic scaling of Maiwald et al. (arXiv:1909.09521) and an unrefereed δ¹⁶ bound from an earlier attempt. I did not see the files behind the second.
* Closest: the GitHub repository `user8485720/maxwell-bethe-sommerfeld`, whose README states Lean proofs of complete 3D Maxwell gaps at arbitrarily small contrast. I saw no width estimate there. It is consistent with the claim.
* `bochencs/pc1936-photonic-bandgap-contrast-bounds-lean` gives contrast thresholds for fixed lattices and low bands. There is no conflict, since the gap here lies at a very high band index.

## How to repeat the checks

Run `python3 submission/scripts/<name>.py`. Outputs are in `submission/output/`.

* `symbolic.py`, `congruence.py`: exact operator identities and the abstract congruence
* `params.py`: parameter inequalities
* `maxwell.py 1e-5 1e-2 40 4`, `maxwell2.py 2 1e-5 1e-2 50 30`: matching step. `maxwell_profiles.py` takes the profile from the variables `SEED` and `AMP`
* `reson.py 1e-5 1e-2 50 edge`: tuned resonance (run from the scripts directory)
* `split.py`: block splitting
* `lambda_dep.py 0,0,0`: dependence on λ (run from the scripts directory)
* `momentum.py`, `endpoint.py`: formulas (17) and (21)
* `layers_fem.py 128 1,2,4,8`: layered medium against its tensor limit
* `intervals.py`: certified decimal constants
* `filter.py`: cost of the filter in (45)
* `misc.py`: layers, (42), 𝒲₂, (12), (25)
* `grid.py 100`, `tilt.py`, `orbit.py 3 700 0 7`, `longperiod.py 3 9000`, `supn.py 80 400`, `ricc.py 40`, `derivs.py 12 40 100`, `ergodic.py 40 800`: one-dimensional lemma

I also reran all 44 supplied scripts. All exited with code 0 and all 44 outputs are byte-identical to the recorded ones. The proof of the claim does not depend on them.

## What I did not check

* The supplements listed under Scope, beyond confirming that §§1–9 do not use them.
* A formal certificate. Only the decimal constants of §§3.1 and 4.2 are certified by interval arithmetic and only the operator identities by computer algebra. My other numerics use enlarged parameters, because the real ones (q below 10⁻⁶⁸) are out of reach. They test the algebra and the scaling, not the theorem itself.
* The final scalar medium in three dimensions at the true parameters. My finite-element test of §9.2 is a two-dimensional case (fields independent of x₃) at larger contrast.
* The proofs inside the cited lecture notes and the two GitHub repositories. For those I read statements and READMEs only.
