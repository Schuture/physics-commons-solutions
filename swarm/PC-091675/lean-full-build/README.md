# OmnigenityLean

Lean 4 formalisation of this submission, as written up in the manuscript *Exact omnigenity forces axisymmetry for smooth nested magnetohydrostatic equilibria*.

The package proves, with no hypothesis beyond those of the theorem, that a smooth nested scalar-pressure equilibrium with dense irrational winding whose zeroth-order guiding-centre trajectories all have zero mean first-order radial drift has a circular magnetic axis and a rotation symmetry of the domain, the field and every flux surface. The final geometric step is Rudolph's Theorem 1 (arXiv:2612.38852), taken from his formal library [finn-rudolph/quasisymmetry-lean](https://github.com/finn-rudolph/quasisymmetry-lean) as the proved proposition `QS.Rigidity.proof`. That library is a Lake dependency pinned by commit; none of its sources are copied here. Its proofs and Lean code are AI-generated, as its README states.

## Main theorems

All in `src/Closed.lean`:

| Theorem | Hypothesis on orbits |
| --- | --- |
| `Verification.axisymmetry` | `Omnigenous`: every complete zeroth-order trajectory on every regular level has zero long-time mean of the radial drift, plus `DenseIrrational` |
| `Verification.physical` | zero mean drift on closed zeroth-order motions, plus density of levels without closed field lines |
| `Verification.all_bounces` | zero normalised mean on every ordinary bounce of every level, plus density of levels without closed field lines |
| `Verification.angular` | the same test in torus coordinates, with the winding in turns |
| `Verification.complete` | the dense bounce condition `Drift.DenseMeans` |

Each concludes `Conclusion U Γ B p s`, the circle and rotation conclusion of `QS.Rigidity`, from `QS.IsNestedEquilibrium U Γ B p s` and `Drift.PressureOn (U \ Γ) p s`. The key intermediate result is `Drift.filling` (`src/Means.lean`), which derives `QS.IsQuasisymmetricFilling U Γ B p s` from the dense bounce condition; the surface theorem is `Angles.one_phase` / `Angles.family` (`src/Ordinary.lean`, Mathlib only). `src/Endpoint.lean` and `src/Reduction.lean` keep the earlier conditional interfaces (`Drift.axisymmetry` with `QS.Rigidity` as an explicit argument, and a reduction to the two positive-rank axis theorems), and `src/Paper.lean` compares the formal input with Definitions 1 and 2 of Rudolph's paper.

## Pins

| Component | Revision |
| --- | --- |
| Lean | `leanprover/lean4:v4.36.0` (commit `611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9`) |
| quasisymmetry-lean | `0cf8fd578b51f12e71214f2035cbcd991de359fc` (25 December 2026, Apache-2.0) |
| Mathlib | `fc4f59e577feb1a4956671bc04ac18aaaf8cd842` (the pin of quasisymmetry-lean) |

The other packages (batteries, aesop, Qq, plausible, ProofWidgets, LeanSearchClient, importGraph, Cli) are pinned in `lake-manifest.json` exactly as in the upstream manifest.

## Axiom report

`CheckAxioms.lean` prints the axioms of the five headline theorems, of `QS.Rigidity.proof` and of the main intermediate theorems. Our runs (`logs/axioms.txt` via Lake, `logs/direct-compile.txt` via `scripts/check_local.sh`) give, for every one of the 19 declarations,

```
depends on axioms: [propext, Classical.choice, Quot.sound]
```

The local sources contain no `sorry`, `admit`, `native_decide` or `axiom` (`grep -rn "sorry\|admit\|native_decide\|^axiom" src` is empty), and the same grep over the upstream `QS` sources at the pinned commit is empty. The declarations of `Closed`, `Exact`, `Means`, `Ordinary` and `Paper` were also re-checked by the Lean kernel with `leanchecker` (`logs/leanchecker.txt`).

## Building

```bash
lake exe cache get        # Mathlib binaries
lake build                # builds quasisymmetry-lean, then the 60 local modules
lake env lean CheckAxioms.lean
```

**Cost.** Building quasisymmetry-lean from source is expensive. Several of its axis-computation modules need hundreds of gigabytes of memory each (the largest peaked at about 400 GB on our machines, consistent with the 383 GB and 338 GB jobs reported in the upstream README), and our complete upstream build took about 31 hours of wall time on a 24-core, 460 GB node, with the three largest modules built one at a time. Once the upstream library is built, our layer is cheap: `lake build` of this package against the compiled upstream tree took 3.5 minutes with a peak of 5.6 GB, and `CheckAxioms.lean` runs in seconds. A reader who already has (or downloads) compiled oleans of quasisymmetry-lean at the pinned commit can check our part quickly; place that checkout at `.lake/packages/quasisymmetry` (with its dependencies at `.lake/packages/<name>`) before running `lake build`.

`scripts/check_local.sh <built quasisymmetry-lean checkout> <empty dir>` is an alternative that bypasses Lake for our layer: it compiles the 60 modules with `lean` in dependency order (`scripts/topo_order.py`) against the upstream build and checks the axiom report. On our machine it took about 8 minutes (`logs/direct-compile.txt`).

## Interval and symbolic certificates

`certificates/` contains the Python checks used in the paper.

* `sheared.py` proves the two-signed drift bounds in Landreman's sheared equilibrium (Theorem 3.6) with 160-bit Arb ball arithmetic on 6,400 boxes, in two independent formulations.
* `recheck_sheared.py` is an independent 192-bit recomputation in different coordinates (17,920 boxes).
* `equilibrium.py` checks the exact identities of the axisymmetric example and the all-orbit drift primitive with SymPy.

```bash
python3 -m venv venv && venv/bin/pip install -r certificates/requirements.txt
for c in equilibrium sheared recheck_sheared; do venv/bin/python -I certificates/$c.py | diff - certificates/$c.expected.txt; done
```

Elapsed-time lines in the outputs may differ.

## Provenance

The proofs and the Lean code of this package were developed with AI assistance (GPT-6.3 Astra through the Codex agent), and reviewed independently with GPT-6.3 Astra and Claude. Rudolph's library, on which `QS.Rigidity.proof` rests, is itself AI-generated.
