# Report on PC-90837

**Partial.** I submit a mathematical proof of milestone 1, for a cofinite set of positive integer spins defined in (XIIa.1). Its infinitude is an analytic conclusion. The central result (XII.6) is the positive lower bound \(c S^2 e^{-\pi S}\) on the even-ring liminf for all sufficiently large integer spins. Section XV gives this bound for the infimum over all even lengths as well. Section XXXI gives a finite, positive limiting coefficient for the liminf along integer spins tending to infinity. LVII identifies its ratio to the corresponding classical square-lattice transfer mass coefficient as \(e^{-\pi}/\sqrt2\). I have no numerical value for the onset or the absolute gap coefficient. I have no proof of milestone 2.

## Reading the submission

All references to filenames here are relative to `submission/`. Start with `NOTES.md`, including its definition of the set of spins. The files in `proof/` and `proof/reference/` are the detailed sections of that text. The dependencies for the lower bound alone are I–X including IVa, reference A–G, XI, XII and XIIa. Reading XII.1–2 first explains why two finite tori suffice. XI.2 gives an alternative for milestone 1 with a weaker estimate, using the cited ordinary square estimates of [C3] in place of A–G. Neither route requires a numerical spectral certificate for any spin.

The parity step is (I.3). On the real parameters of the deformed coherent-state integral, integer powers allow a local plaquette assignment of the entire phase of the original vertical overlaps. A half-odd-integer power can miss a sign even on a finite configuration, as demonstrated in I.2. The leading Hessian calculation uses the actual exchange heat. The comparison tunes two real parameters to match the coefficients of the two affine second variations. It only compares log ratios after removing the bulk terms. The passage from a small ratio defect to a uniform gap uses power sums of the **full** Boltzmann spectrum and a spatial moment representation.

**Review priorities.** I would check the reassembly and contraction estimates of IX–X and the trajectory comparison (XI.7) first. The issues are the cost of changing a Gaussian substitution in an integral with hard tests and keeping a single set of norm constants for all depths. I have included details on these estimates, the geometric assignments, and the order of parameter choices. For the precise polynomial factor \(S^2\), the two-loop coefficient calculation in B is also important. The proof is neither formalized nor independently reviewed. Finite examples cannot establish the analytic uniformity.

**Proved separately.** For an alternative entry point independent of the scale comparison, XII.2 and XIII.1 give finite-volume simplicity, the full triplet spacing and the \(2/n\) lower bound. XIX gives the strict finite twist sign. XXIX proves an explicit convergence estimate for the gap at every spin. LV proves the short-ring angular law \(n\delta_n(j)\to 2j(j+1)\) for fixed \(j\) when \(S\to\infty\) and \((\log n)^2/S\to0\), including both parities. XXX, XXXII, XXXV, XXXVI and LI give independently checkable obstructions with restricted scopes. None is a counterexample to the conjecture.

## Reproduction

From the directory containing the original `check.py`, run the following. The second command is sufficient to rerun only the four exact arithmetic checks.

```sh
python3 check.py submission
python3 -B -S submission/reproduce.py --exact
python3 -B submission/reproduce.py
```

The format checker accepts the `partial` verdict and prints L0 and score 0. It does not judge the proof. I used Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and mpmath 1.3.0. The exact checks use Python integers and rational arithmetic with site packages disabled. The full script runs serially and limits the common linear algebra thread pools to one. Each diagnostic contains its inputs or generates them locally. Each `diagnostics/name.py` has the captured standard output `diagnostics/name.txt`. See `reproduction.txt` for the full run and `certificates.txt` for the arithmetic subset. The numerical checks use tolerances and some exploratory scripts only print their results. Last digits can vary on another system. The runner requires exact matching for the four arithmetic outputs. The run here reproduced all 84 outputs.

**Computer-assisted (certified).** For the negative examples in XXX, `helix_exact.py` checks (XXX.1), `helix_certificate.py` the two polynomial discriminants, and `helix_exponential.py` the five disk estimates for the untruncated exponentials. The latter two use the path sums and polynomial conversions in `helix_powers.py`, `helix_heat.py` and `helix_trace.py`. No floating-point zero finder occurs in the certificate. The bounds on the analytic tail and the winding argument are in XXX.2. Separately `pinned_exact.py` evaluates the formulas of B on four small squares with an independent pinning, as a check on the written calculation.

**Numerical.** The following are starting points in the diagnostic directory. The remaining exploratory runs, their output and the finite inequalities they test are included as well.

| Proof step | Scripts, omitting `.py` |
|---|---|
| Exact trace, Hessian and complex contour | `trace_checks`, `uv_checks`, `contour_checks`, `endpoint_checks`, `full_contour` |
| Local subtractions and Gaussian integration | `prism_checks`, `free_checks`, `lift_checks`, `step_checks`, `assembly_checks` |
| Contraction, affine adjustment and classical reference | `contraction_checks`, `isolated_checks`, `shadow_checks`, `even_checks`, `reference_checks`, `two_loop_checks`, `laplace_checks`, `replacement_checks`, `stiffness_checks`, `mixing_checks` |
| Passage to the gap and asymptotic scaling | `doubling_checks`, `explicit_set`, `sectors_checks`, `twist_checks`, `size_checks`, `source_checks`, `block_transfer`, `limit_checks`, `prefactor_checks`, `finite_scaling`, `rotor`, `angular_heat`, `charged_scaling`, `mass_ratio` |
| Other finite-ring arguments | `polarization_checks`, `triplet_checks`, `strict_twist`, `root_balance`, `sector_curve`, `matching_checks`, `pinching`, `current_rate`, `renewal` |

## Sources and tools

The full bibliography in `SOURCES.md` gives the URLs, locations within each source, versions and what I checked, including other papers used for the supplementary results. I searched arXiv, journal records, Zenodo, GitHub, Hexagon and Physics Commons, with 25 December 2026 as the cutoff for results. I used web search and direct source downloads, extracted and inspected PDF text and selected printed formulas, and used Python and shell tools for the tests. Seven source identifiers with checksums are in `source_versions.txt`. The optional command `python3 -B submission/source_versions.py --fetch` checks them online. The theorem and certificate checks do not require the network.

The closest result by spin I found for this Hamiltonian was [Yuan, Li, Jiang and Ye, Theorem 1.1](https://github.com/yuand17/Computer-Assisted-Proof-of-Spin-2-Haldane-Conjecture/blob/060ed850fb1cf0687dbc50a6eb8571140ea6b46d/paper/spin2-en.pdf) at spin two. I read [Physics Commons 87](https://openrsi.foundation/openrsi-physics/tasks/frontier-haldane-s2/) and [solution 785](https://github.com/OpenRSI-Foundation/physics-commons/issues/785) and did not rerun the earlier certificates. The finite methods use ideas of [OpenAI, Proposition 3.1 and Lemmas 4.1–4.2](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-periodic-spin-one-Haldane-gap-September-24-2026/paper.pdf), [Tasaki, Lemma 2.1](https://haltasaki.github.io/writings/AI/OpenAI_Haldane_CT.pdf), the spin-two proof and the [arbitrary-spin working note, Theorem 1, Corollary 2 and Theorem 3](https://github.com/LionSR/CertifiedGaps/pull/191). For the classical construction the major sources are [OpenAI on O(3), §§3–8 and 12–13](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-canonical-massive-continuum-limit-of-the-two-dimensional-O3-model-October-4-2026/massive-continuum-o3.pdf), [OpenAI on O(4), §§5–8 and appendices](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/paper.pdf) and the [community derivation, Proposition 3 and Lemmas 7–13](https://github.com/bauerscr/nlsm/blob/e8c60a558511f29101acd4f5fd1baaa4c28f3a97/o3decay.tex). I make no priority claim.

## What remains open here

The reduction for general fixed spin still needs an estimate that separates integer spins quantitatively. The strict twist sign permits the magnitude to be small. The sufficient tail estimate of LII is stronger than the unconditional result in XL. The obstruction of XVIII rules out a spin comparison uniform over positive inhomogeneous couplings and leaves the homogeneous question open. The numerical and computer-assisted portions do not settle these issues. The full objective and any infinite-chain identification remain outside the conclusions of this submission.

