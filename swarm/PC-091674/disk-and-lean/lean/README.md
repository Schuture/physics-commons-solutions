# Lean formalization

This directory contains a Lean 4 formalization of the slit results of this submission, as written up in the manuscript
*Photon cost of sub-Rayleigh images: matching limits for quantum receivers and cameras* by the submitter and Liang He.
Labels such as thm:sharp, lem:test or (S:inverse) refer to that manuscript; `GUIDE.md` states every formalized result in words,
and `theorems.json` gives for each of the 336 statements its Lean name, its place in the manuscript and its hypotheses.

## Versions

| component | version |
| --- | --- |
| Lean | `leanprover/lean4:v4.35.0` (`lean-toolchain`) |
| Mathlib | v4.35.0, commit `56a005855ea17e0b0958f73ec801ae140b0a1679` |
| PhysLean (Lake package `Physlib`) | commit `4a0b4acf65e13854b5c99a167749d295f849c958` |

The remaining dependencies (batteries, aesop, Qq, proofwidgets, plausible, LeanSearchClient, importGraph, Cli) are pinned in `lake-manifest.json`. No PhysLean content is used beyond Mathlib. PhysLean only supplies the prebuilt package set.

## Building

`lakefile.toml` and `lake-manifest.json` refer to a prebuilt PhysLean checkout through the placeholder `$LEAN_ENV`. Prepare a directory with

```
$LEAN_ENV/PhysLean                                          PhysLean at the commit above, with `lake build` done
$LEAN_ENV/elan/toolchains/leanprover--lean4---v4.35.0/bin   lean and lake
```

and `bwrap` (bubblewrap) on `PATH`, then run

```bash
LEAN_ENV=/path/to/lean-env ./build.sh            # builds in ./.build
cd .build && lake env lean Audit.lean             # optional: prints the axioms of every exported theorem
```

`build.sh` copies the project to the build directory, substitutes `$LEAN_ENV`, writes `comparator.json` from `theorems.json` and runs

```bash
lake build ImgDefs ImgProofs ImgChallenge ImgSolution
lake comparator --config=comparator.json
```

The comparator checks that each of the 336 statements of `ImgChallenge.lean` is proved in `ImgSolution.lean` with the same type and that the proofs use only the axioms `propext`, `Classical.choice` and `Quot.sound`. `ImgChallenge.lean` contains the statements with `sorry` as proof. No other file contains `sorry`, `admit` or an `axiom` declaration. A clean build with the comparator takes about 20 minutes on 8 cores.

## Layout

| path | content |
| --- | --- |
| `ImgDefs/`, `ImgDefs.lean` | definitions: sources, pupil space, operator measurements, camera density, Gram form, receiver (60 files) |
| `ImgProofs/`, `ImgProofs.lean` | proofs (323 files) |
| `ImgChallenge.lean` | the 336 public statements |
| `ImgSolution.lean` | the same statements, proved from `ImgProofs` |
| `theorems.json` | one entry per statement: Lean name, paper location, and the hypotheses it takes (`conditional_on`) |
| `Audit.lean` | `#print axioms` for every public statement |
| `build.sh` | build and comparator check |
| `GUIDE.md` | detailed guide: the concrete model, proof routes, and an index of all 336 statements in words |

In total 388 `.lean` files with about 34,500 lines. All public names are in namespace `Img`. The width Δ of the paper is `δ` in Lean.

## Model

The definitions fix the experiment before any bound is proved. A source is a probability measure on [−1,1] (the density class is also available, and the two give the same thresholds). One photon from position Δu has pupil state exp(−iΔtu) on the slit. `quantumCount` is the least n for which some operator-valued measurement on n photons (any measurable outcome space, joint over all photons) and some estimator meet the worst-case total squared error τ² on the Legendre coefficients β₁,…,β_m. `classCount` is the same for an ideal camera that records every position with density sinc²(x−Δu)/π. Bias is allowed and the higher coefficients are arbitrary. These match Eqs. (1)–(2) of the Letter and S1 of the Supplemental Material.

## Status

**Kernel-checked.** All 336 statements are kernel-checked and pass the comparator with the standard axioms only.

**Slit results, from the optical model.** The following statements take no hypotheses beyond the parameter domains of the paper (0 < τ ≤ 1/10, 0 < Δ ≤ 1/4, m ≥ 1 where finite bounds are stated).

| paper result | Lean statement | status |
| --- | --- | --- |
| thresholds, (S:state) and the risk | `class_minimum`, `quantum_minimum`, `quantum_density`, `observation_event`, `quantum_iff` | stronger: densities and all probability measures give the same thresholds |
| Lemma lem:test | `testing`, `density_le_cam`, `full_test` | faithful (finite, dominated and binary-reduction versions) |
| Theorem thm:sharp, both orders | `slit_photon_counts`, `main_slit` | faithful: two-sided, uniform in Δ |
| r_m in (S:rm), (S:law) | `radius_attained`, `last_minimizer`, `slit_radius_bounds` | stronger: m/24 ≤ r_m ≤ 24m/√Δ for every m ≥ 1 |
| (S:Qexplicit), (S:Dexplicit) | `slit_explicit` | faithful: strict lower bounds and the exact ceilings for every m ≥ 1 |
| Theorem thm:log, all three laws | `slit_log`, `slit_precision` | faithful: coefficients 1, 2, 1 |
| (S:inverse), equal-exposure factor 2 | `slit_inverse`, `main_slit`, `lambert_spec`, `lambert_unique` | faithful: uniform additive errors, ratio tends to 2 |
| Theorem thm:ports, (S:ports), (S:reduce) | `quantum_receiver`, `operator_ports`, `exact_port_risk`, `exact_calibration` | faithful: the specified network with m+1 counters, risk bound at every n ≥ 1 |
| Theorem thm:labels | `operator_label_pair`, `operator_labels` | stronger: every estimator, every number of photons, arbitrary real Δ |
| (S:program) | `balanced_feasible`, `program_minimum` | faithful |

Two intermediate steps are formalized in a slightly different form than printed. For (S:N1) the formal proof uses the sufficient bounds 0.10 on the correction mass and 0.112 on its first moment, weaker than the printed 0.09 and 0.10, which the Supplement derives by a finer numerical estimate. At odd m the receiver calibration in Lean is the ideal product calibration of Sec. S3: the top square added by the recursion is bounded as error rather than included in the inverse, and the bound used is the absolute envelope 2^(k−j) h_k² instead of the exact 2(−1)^(k−1−j) h_k². Both options are covered by the Supplement and give the same rate.

**Packaging.** Three slit statements are spread over several declarations rather than stated once: the testing lemma for two arbitrary probability laws (finite, dominated and binary-reduction versions are proved separately), the simultaneous existence of the two largest orders in (S:inverse) along widths varying with n (follows from `slit_log` and `slit_inverse`), and the odd-order decoder above.

**Statements with hypotheses.** 68 statements take explicit additional hypotheses, listed verbatim in `theorems.json`; 268 take none. A hypothesis is always a quantified premise of the theorem that uses it, never an axiom. They are of three kinds.

- 52 are abstract interfaces for alternative proof routes of the slit results (for example `CholeskyControl`, `CameraSection`, `SlitNetwork`, `PupilLU`, `ModeSeries`). The main slit statements above are proved directly and do not use them.
- 12 concern the noise models of Theorem thm:noise. The sharp noise penalty (S:noise) is proved only under `BandDesign.lower/upper`, which express the second comparison of the band estimate with constants that are not shown to be uniform. The readout, rotation and Poisson-control models used there are close to but not identical with the measurement classes of Sec. S5 (the joint readout allows some non-positive rules, the rotations are finite laws on the first 6m+1 modes, and adaptive Poisson schemes have no private randomness).
- 4 concern the circular pupil of Sec. S6 (`DiskInputs`, `DiskFactors`, `DiskHyp`). They reduce thm:disk and the camera cost to the optical inputs (packet estimates, accessible network, Airy Gram radii, camera score bounds), which are premises. The scalar clauses of thm:disk, Theorem thm:diskangle, the scalar law in (S:diskcam1) and (S:diskGaussian) are not formalized.

In short: the slit results are formalized from the optical model with the standard axioms. The noise and disk results are formalized only as reductions under the stated hypotheses. The fixed-order laws at Δ → 0, the unrotated-sorter penalty (thm:sorter) and the exact rational budgets of Sec. S4 are not part of this formalization.
