# Exact omnigenity on nested magnetic tori

## Result

**No.** For the nested smooth scalar-pressure equilibria in the question, zero mean first-order radial drift on every orbit forces rotation symmetry. In fact it suffices to test ordinary trapped bounces on a dense set of irrational surfaces. The proof allows unequal wells, changes of bounce family, degenerate extrema, flat pressure regions and intervening rational tori. The axis is a circle and a single rotation group preserves the domain, vector field, pressure and surfaces.

**Status.** This is a theorem by reduction to [Finn Rudolph, Theorem 1](https://arxiv.org/pdf/2612.38852v1). The new reduction is proved in writing and checked in Lean from the normalized bounce means. The rotation theorem is a cited external result. I checked its hypotheses and recompiled the subset described below. I did not replay its entire formal proof. A second route uses a smaller geometric conclusion from [Guangjian Zhang, Theorem A](https://arxiv.org/pdf/2612.23286v1). These recent preprints warrant independent scrutiny.

The most useful step is to work with a fixed segment of a field line whose two ends are above a cutoff. At every regular energy below the cutoff, sum the drift integrals for *all* the intervening bounces before inverting the Abel integral. The distribution of field strength below the cutoff is then locally unchanged by a transverse shift. This controls critical heights without continuing any well across a transition. At the global maximum, the two missing widths from each gap have positive leading coefficients, which fixes their orders of contact. After two cycles of returns to the maximum set all coefficients recur. Analyticity along a single line now yields a period. Irrational winding converts that period to one integer phase on the torus. A closure argument reaches every remaining torus, precisely the input of the rotation theorem.

**Further proved consequences.** The all-orbit condition holds exactly when the filling has rotation symmetry and the meridional component of the field never vanishes off the axis. Every nonaxisymmetric case has trapped drifts of both signs on a common open range of surface labels and energy-to-moment ratios. Equation (11) gives a quantitative test using two strength profiles.

**Computer-assisted prediction.** For the sheared example of [Landreman, §3, Eq. (3.27)](https://arxiv.org/pdf/2609.26742v3) with $\lambda=1$, let $k=\sqrt{2\psi}$ and $f_0=1/(2\sqrt{1+\sqrt{2}})$. For every $0<k\le 1/50$ and $1/1000\le E/\mu-f_0\le 1/500$ two families of ordinary bounces have opposite signs and $1/10<|(e/\mu)\langle D_k\rangle|<1/2$. The proof uses 6,400 boxes with each of two interval calculations, including the turning-point checks. It does not depend on either rotation theorem. The transform is proved nonconstant analytically. A separate local asymptotic law in (A2) explains the drift scale.

## Files and reproduction

Paths below start at the run directory. All research artifacts are in `submission/`. The same report and progress log are also at the run root.

* `submission/proof.pdf` is the 19-page manuscript. The sources are `submission/NOTES.md` for the theorem, proofs and limitations, `submission/geometry.md` for the second geometric route and `submission/application.md` for the quantitative example. The initial strategy and its update are in §1. The verdict and principal risk are in `submission/result.json`.
* `submission/replay/README.md` gives the pinned revisions and complete reproduction instructions. For the main proof read `Ordinary.lean`, `Means.lean` and `Endpoint.lean` and the transcripts of the same names in that directory. Each imported local proof also has a transcript.
* `submission/typeset/build.py` renders the three Markdown files using Pandoc 3.9, Tectonic 0.15.0 and the included TeX and TikZ sources. Run `python3 -B submission/typeset/build.py` with both commands on the path. Typesetting is optional.

The following commands check the artifact hashes, the supplied format and both local computational examples. Use a fresh Python environment. The original run used CPython 3.10.19 on x86-64 Linux.

```bash
set -euo pipefail
mkdir -p .tmp
export TMPDIR="$PWD/.tmp"
(cd submission && sha256sum --quiet --check SHA256SUMS)
python3 check.py submission
python3 -m venv .tmp/drift-check
py=.tmp/drift-check/bin/python
"$py" -m pip install --no-cache-dir -r submission/replay/requirements.txt
for check in equilibrium sheared
do
    "$py" -B "submission/replay/$check.py" > ".tmp/$check.txt"
    diff -u "submission/replay/$check.txt" ".tmp/$check.txt"
done
```

The original format checker returned

```json
{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: proved"}
```

This validates the submission format only. The proofs and certificates establish the mathematical claims.

## Verification boundary

* **Machine-checked.** The fresh local Lean 4.36.0 replay passed all 45 submitted proof files. The reports use only `propext`, `Classical.choice` and `Quot.sound` or a subset. `Angles.one_phase` and `Angles.family` use Mathlib alone. `Drift.filling` proves the implication from a nested Euclidean equilibrium, pressure on levels and the dense normalized means to `QS.IsQuasisymmetricFilling`. This includes the projected spatial velocity, positive finite bounce duration, straightening, analyticity along the field and limiting surfaces. No rigidity theorem occurs among its hypotheses.
* **Written proofs.** The identification of physical zeroth-order bounces with the normalized integrals is in §2. The extra conclusions of §7, the independent local proof of analyticity in §8, and the two appendices are presented as mathematical arguments. The Landreman interval inequalities in Appendix II use python-flint 0.9.0 and Arb. The Cartesian identities in the elementary axisymmetric example were checked with SymPy 1.12.
* **External geometry.** The local application `Drift.axisymmetry` takes `QS.Rigidity` explicitly. I checked the [formal statement](https://github.com/finn-rudolph/quasisymmetry-lean/blob/0cf8fd578b51f12e71214f2035cbcd991de359fc/QS/Statements/Rigidity.lean), its definitions and proof entry points at the December 25 revision. The build covered 1,190 upstream modules. The remaining hypotheses of `Drift.by_rank_cases` are the two positive-rank circle results. The [upstream build record](https://github.com/finn-rudolph/quasisymmetry-lean/blob/0cf8fd578b51f12e71214f2035cbcd991de359fc/README.md) reports individual jobs using 383 and 338 GiB. This run allowed 32 GB. The preprint describes an AI-generated proof and the author disclaims a complete personal check.
* **Alternative verification.** The recompiled subset supplies the inner action, a split by rank, the zero-rank circle case and propagation from a circle. Appendix I verifies the hypotheses of Zhang's Theorem A in the remaining case. I checked the [source archive](https://arxiv.org/src/2612.23286v1) and internal hashes, then reran all 38 ancillary algebra certificates with the author's package versions. All passed. The output is summarized in `submission/replay/zhang.tsv`. These checks leave the analytic part of the circle theorem as a citation. The two proofs share geometric inputs.

## Literature and tools

I used the supplied screening and audit notes to locate candidate 1 and checked the source statements themselves. The literature cutoff was December 25, 2026. Searches covered omnigenity and spelling variants, quasisymmetry, rigidity, changes of well and near-axis drift. I used web search, arXiv, DataCite, public GitHub sources, PDF text extraction, Git, Lake, Lean, Python, SymPy, Arb, Pandoc, Tectonic and PyMuPDF.

* [Burby, MacKay and Naik, Nonlinearity 36 (2023)](https://doi.org/10.1088/1361-6544/acf26a), Eq. (9), §1 and Appendix C, give the first-order convention and orbit question. I used the [published velocity](https://wrap.warwick.ac.uk/id/eprint/194230/2/Burby_2023_Nonlinearity_36_5884.pdf#page=6) and [definition](https://wrap.warwick.ac.uk/id/eprint/194230/2/Burby_2023_Nonlinearity_36_5884.pdf#page=7).
* [Cary and Shasharina](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.78.674) (abstract), [Parra et al., §§2 and 4](https://arxiv.org/pdf/1410.5618v2) and [Plunk, Landreman and Helander, §§4 and 7](https://arxiv.org/pdf/1909.08919v1) give context on nonanalytic strengths, unequal wells and the near-axis curvature condition.
* [Landreman, §§3–4 and Appendix C](https://arxiv.org/pdf/2609.26742v3) supplies the sheared example and discusses the open problem. [Li, Definition 1.1](https://arxiv.org/pdf/2612.27180v1) treats strong quasisymmetry with additional axis hypotheses. [Rudolph](https://arxiv.org/pdf/2612.38852v1) permits separate angle choices on each surface. [Zhang, Definition 1.1](https://arxiv.org/pdf/2612.23286v1) requires a global symmetry generator and flux function, which Appendix I constructs on the needed inner region.
* Chiba's December 24 abstracts for [the first shell result](https://api.datacite.org/dois/10.5281/zenodo.25574479) and [the second](https://api.datacite.org/dois/10.5281/zenodo.25586361) describe applications for real-analytic data. Zenodo denied access to the full papers. I used the DataCite abstracts only to delimit the comparison. No proof relies on them. The new reduction works with smooth transverse dependence and uses analyticity only along field lines.

## Remaining questions

The stated existence question is resolved by the reduction. A separate full replay of the large geometric proof would be valuable. The two-segment test bounds drift from profile data. A bound from a prescribed spatial distance to rotation symmetry remains open. Natural first cases have uniform longitudinal analytic radii and controlled leading orders at maxima. The argument does not decide the corresponding smooth shell problem without an axis, finite regularity, rational plateaus or anisotropic pressure. No confinement time for finite-width particle trajectories is inferred.
