# Verification record

## What is checked

The [written proof](../NOTES.md) uses [Rudolph's Theorem 1](https://arxiv.org/pdf/2612.38852v1) once for the step from a quasisymmetric filling to rotations. The new implication **to** that exact input is also a Lean theorem. The proof files in this directory are original to this submission. Read the following in order to see the hypotheses, the unconditional result and the interface to the external theorem.

| File | What to look for |
| --- | --- |
| [Radial.lean](Radial.lean) | The spatial drift `radial` is the radial component of [BMN (9)](https://doi.org/10.1088/1361-6544/acf26a) divided by $\mu/e$. The proof derives (3) including the perpendicular projection. |
| [FieldTime.lean](FieldTime.lean), [Lifted.lean](Lifted.lean) | `Follows` specifies $x'=B/\lvert B\rvert^2$. `NoReturn` says no such line on the surface returns to its initial point at any positive time. Irrational winding gives this property. |
| [Means.lean](Means.lean) and [output](Means.txt) | `mean` is the normalized time average. `ZeroMeans` tests every interval with the two simple endpoints and strict interior inequality. `DenseMeans` asks for these tests on a dense set of labels with no closed lines. `well_defined` proves integrability of both terms and strict positivity of the denominator. |
| [Equilibrium.lean](Equilibrium.lean) and [output](Equilibrium.txt) | `PressureOn` requires that equal labels have equal pressure. `regular` constructs the regular band off the axis. `charts` constructs the Boozer charts. `all_surfaces` also applies on a band with no axis. |
| [Means.lean](Means.lean) | **`Drift.filling`** takes [`QS.IsNestedEquilibrium`](https://github.com/finn-rudolph/quasisymmetry-lean/blob/0cf8fd578b51f12e71214f2035cbcd991de359fc/QS/Defs/NestedEquilibrium.lean), `PressureOn` and `DenseMeans`. It proves [`QS.IsQuasisymmetricFilling`](https://github.com/finn-rudolph/quasisymmetry-lean/blob/0cf8fd578b51f12e71214f2035cbcd991de359fc/QS/Defs/QuasisymmetricFilling.lean) for the same domain, axis, field, pressure and label. No rigidity theorem is an input to this proof. |
| [Endpoint.lean](Endpoint.lean) and [output](Endpoint.txt) | **`Drift.axisymmetry`** takes the additional argument `rigidity : QS.Rigidity`. It concludes a circle and rotation symmetry of the domain, field and all tori. `Drift.witness` is the contrapositive, with an actual ordinary bounce of nonzero mean. `Drift.by_rank_cases` uses just two upstream statements in place of the whole theorem. |

In this formulation $p$ in Lean stands for $\mathcal P=\mu_0p$ in the notes. The density condition uses closure in the real line, restricted to attained labels. Every level in the question with irrational rotational transform passes the nonclosure test. This can also be seen in §2 by lifting the linear flow, whose direction is independent of the positive time parametrization. The correspondence of physical zeroth-order orbits with the two legs of a tested interval, the energy substitution and the common factors removed from the mean are explained in §2. These modelling identifications, the extra results in §7 and the [alternative geometric deduction](../geometry.md) have written proofs.

All local Lean theorem reports list only `propext`, `Classical.choice`, `Quot.sound` or a subset. This checks for extra axioms in proofs. **The assumptions in a theorem's type still have to be supplied.** For example `Drift.axisymmetry` explicitly requires `QS.Rigidity`, whose complete proof was outside this local replay.

## The standalone surface theorem

[Ordinary.lean](Ordinary.lean) and [its output](Ordinary.txt) give **`Angles.one_phase`** and **`Angles.family`** using Mathlib alone. In particular one can check the main new orbit argument without any part of the external geometry library. In these two theorems the angles have period one. The real two-vector $X$ is the winding and $Y$ is independent of $X$. The strength is a positive smooth periodic function of two real variables, analytic along $u\mapsto z+uX$. The condition on $X$ is that no positive multiple lies in $\mathbb Z^2$. `Bounce.Tests` and `Bounce.kernel` expand to (4) with $g= Df[Y]$. The result is a real analytic profile of one coprime integer phase. In a continuous family with smooth individual members and tests on a dense set, the conclusion at every label is a smooth profile. The argument permits the integers to vary.

| Part of the proof | Files in this directory |
| --- | --- |
| Concrete torus, irrational flow, transverse rectangles and derivatives | `Torus`, `Winding`, `Jets`, `Concrete` |
| Abstract flow used internally | `Surface` defines the data. `Concrete` constructs them, including continuity of every time derivative on the maximum set. |
| Integrating a sum over a fixed segment | `Abel`, `Window`, `Segment`, `Bounce` |
| Critical levels and the continuous section of maxima | `Critical`, `Surface`, `Crossings`, `Maxima`, `Section`, `Peaks` |
| Moving endpoints, gap distributions and first return | `Gap`, `Between`, `Deficit`, `Lap` |
| Analytic inverse, powers and continuity within an order stratum | `Powers`, `Composed`, `Factor`, `Root`, `Inversion`, `Orders`, `SurfacePeriod` |
| Fixed contact orders and the return of all coefficients after two circuits | `Contact`, `Cycle`, `Return`, `Lap` |
| Period on a dense line and all points | `Periodic`, `SurfacePeriod` |
| One integer phase and passage to limits | `Directions`, `Primitive`, `Angular`, `OnePhase`, `Ordinary` |

The proof in Lean needs only finitely many open connected components of the maximum set and a component that maps back into itself. It uses the direct period argument at the end of §5. Lean's real square root and reciprocal are total, so the integration kernel is zero on the excluded side of a turning level. The Abel proof verifies absolute integrability for the integral interchange. [Duration.lean](Duration.lean) proves the singular integrals for a single ordinary bounce are well defined. No inference relies on treating a divergent physical integral as zero.

For the spatial application, [Current.lean](Current.lean) first proves current tangency using a transverse section to the levels. `Equilibrium` invokes the upstream smooth commuting-frame construction and normalization of its periods. `FieldTime` uses the upstream magnetic-time analyticity theorem and a scalar analytic primitive. `Physical` converts the spatial integral to the angular test. `Band` uses smooth local chart families, applies `Angles.family` and supplies the exact radians convention and coprimality used upstream. The arguments in §2 by closed forms and in §8 by interior estimates give written proofs of the analytic inputs.

## Replaying the Lean checks

Use Bash, Git, Python 3.10 or later, and Lean 4.36.0 with Lake. The run used the release toolchain, commit `611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9`, on x86-64 Linux. The upstream toolchain file pins this version and its Lake manifest pins Mathlib to `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`. The [nine package revisions](packages.txt) include Mathlib.

Run the following from the parent of `submission`. Use a fresh working directory. The small checkout from the [December 25 revision](https://github.com/finn-rudolph/quasisymmetry-lean/tree/0cf8fd578b51f12e71214f2035cbcd991de359fc) serves as the Lake project for both modes. The helper checks the Git tree against the expected value before fetching the pinned packages with shallow Git fetches. If the toolchain is installed through Elan, allow it to use the pinned release in the checkout.

```bash
set -euo pipefail
replay="$PWD/submission/replay"
work="$PWD/.tmp/reproduce"
mkdir -p "$work/qs"
export TMPDIR="$work"
export LEAN_NUM_THREADS=2
revision=0cf8fd578b51f12e71214f2035cbcd991de359fc
curl -fLsS "https://codeload.github.com/finn-rudolph/quasisymmetry-lean/tar.gz/$revision" \
  -o "$work/source.tar.gz"
tar -xzf "$work/source.tar.gz" -C "$work/qs" --strip-components=1
cd "$work/qs"
python3 -B "$replay/packages.py" . > "$work/packages.txt"
diff -u "$replay/packages.txt" "$work/packages.txt"
lean --version
```

For the standalone surface theorem, continue with the following.

```bash
lake exe cache get $(python3 -B "$replay/lean_inputs.py" . --orbit-cache)
bash "$replay/check-lean.sh" . "$work/orbit" orbit
```

For the full **local** replay, use the following after setup. This includes the standalone result, the spatial proof and the reduced verification of the geometry. It does not require running the standalone command first.

```bash
lake exe cache get $(python3 -B "$replay/lean_inputs.py" . --mathlib)
lake build $(python3 -B "$replay/lean_inputs.py" . --targets)
bash "$replay/check-lean.sh" . "$work/local"
diff -u "$replay/lean-inputs.txt" "$work/local/lean-inputs.txt"
```

[lean-inputs.txt](lean-inputs.txt) records the Git tree, hashes of all local proofs, and imported-module counts. The upstream source verification ignores only the top-level `.git` and `.lake` directories. The tree ID was `c249a4ee31818a3a18850ef9f2bf52d330b28fba`. There were 1,190 selected upstream QS modules. This run built the targets in stages using two or three Lean threads and Mathlib cache files. The replay script recompiles the submitted proofs in dependency order, writes one transcript per file and checks the axiom lists. Use an empty output directory for a fresh run.

[Reduction.lean](Reduction.lean) gives the exact coverage of the original geometry. In `Replay.rigidityReduction`, the hypotheses left are `QS.RankOneCircle` and `QS.DefiniteCircle`. The other route uses only `Replay.auxiliary`, `Replay.regularOrCircle` and `Replay.fromCircle` from this file. Its circle theorem for the remaining case is external. The [upstream build report](https://github.com/finn-rudolph/quasisymmetry-lean/blob/0cf8fd578b51f12e71214f2035cbcd991de359fc/README.md) describes single jobs over 300 GiB for the original proof. The present run had 32 GB. No large-memory build was attempted.

On a machine equipped for the original full proof, after the local run, the remaining formal application can be checked as follows. This last block is supplied for independent verification and was not run here.

```bash
lake exe cache get
lake build QS.Proofs.Rigidity
LEAN_PATH="$work/local" lake env lean --stdin <<'LEAN'
import Endpoint
import QS.Proofs.Rigidity
open QS
theorem complete {U Γ : Set E3} {B : E3 → E3} {p s : E3 → ℝ}
    (h : IsNestedEquilibrium U Γ B p s)
    (law : Drift.PressureOn (U \ Γ) p s)
    (av : Drift.DenseMeans (U \ Γ) B s) : Drift.Rotation U Γ B s :=
  Drift.axisymmetry QS.Rigidity.proof h law av
#print axioms complete
LEAN
```

## Exact algebra checks

[Zhang's article](https://arxiv.org/pdf/2612.23286v1) supplies 38 ancillary certificates. I checked the source hash and its internal checksum list and reran all 38. [The results](zhang.tsv) identify each check. The paper's reference environment used CPython 3.12.4. I used CPython 3.10.19 on Linux with the three package versions pinned by the author. These checks cover algebraic statements specified by the author, leaving the rest of the theorem as a paper result.

The [interval proof of opposite drifts](sheared.py) in [the application](../application.md) uses Arb in python-flint with real and complex balls. It checks 6,400 boxes each with two formulas. It covers a continuum of labels, energy ratios and starting angles. The [expected output](sheared.txt) lists all inequalities and the relevant counts.

The short [Cartesian calculation](equilibrium.py) for the axisymmetric example and the all-orbit identity uses only SymPy. All three checks can share an environment. Starting from the parent of `submission`, with assertions enabled, use the following.

```bash
set -euo pipefail
replay="$PWD/submission/replay"
work="$PWD/.tmp/algebra"
mkdir -p "$work/src"
export TMPDIR="$work"
unset PYTHONOPTIMIZE
curl -fLsS https://arxiv.org/src/2612.23286v1 -o "$work/zhang.tar.gz"
cd "$work"
echo "46305529dcfd5f56ebb8c9c4b4613236f1d9f813657f8124e3ee2de28334f077  zhang.tar.gz" | sha256sum --check
tar -xzf zhang.tar.gz -C src
python3 -m venv env
env/bin/python -m pip install --no-cache-dir -r src/anc/certificates/requirements.txt
env/bin/python -B "$replay/equilibrium.py" > equilibrium.txt
diff -u "$replay/equilibrium.txt" equilibrium.txt
env/bin/python -B "$replay/sheared.py" > sheared.txt
diff -u "$replay/sheared.txt" sheared.txt
cd src/anc/certificates
sha256sum --quiet --check SHA256SUMS.txt
"$work/env/bin/python" -B run_all.py
```

The expected closing status is `PASS 38/38 certificates`. Timings in the TSV are incidental. The independent example check emits the eleven lines in [equilibrium.txt](equilibrium.txt). None of the conclusions use floating-point tolerances.
