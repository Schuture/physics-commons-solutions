# Verifying the mixed scalar island

The [report](report.md) summarizes the results. The [proof](NOTES.md) and its [PDF version](NOTES.pdf) give the hypotheses, sign conventions, tail argument and verification details. The [interactive map](coverage.html) is an offline illustration. Open it in a browser and select a cell to see the certificate rows covering it.

## Commands

Run from this directory on Linux with Python 3.10 and `python-flint` 0.9.0. Install the dependency if needed using `python3 -m pip install -r requirements.txt`. The proofs need no floating-point optimizer, downloaded block tables or network connection. To compare the supplied files against the bundled checksums, run `sha256sum --quiet --check SHA256SUMS` from this directory.

| Goal | Command |
| --- | --- |
| All three requested rungs, including rigorous OPE direction coverage and width 0.00045 | `python3 verify.py --core --direct --workers 8` |
| Full [result.json](result.json), including the joint inequalities, multiplicities and Ward bound | `python3 verify.py --workers 8` |
| Full result plus the spectral bounds, weaker scalar hypotheses and extra checks | `python3 verify_all.py --workers 8 --out replay` |
| Compare fresh output to the displayed numbers and data lists | `python3 audit_bundle.py replay` |
| Weighted sum over extra relevant scalars, [§16](stability/README.md) | `python3 stability/enclose.py --workers 6` |
| Sum of squared primary couplings when $\sigma$ is a lowest odd scalar, [§16](stability/README.md#primary-couplings) | `python3 stability/primaries.py --workers 8` |
| Refine the extra scalar thresholds to 0.50125 and 0.51 after `stability/enclose.py` | `python3 stability/floors.py --workers 4` |
| Enlarge the initial window to 0.5625 after `stability/primaries.py` | `python3 extension/strip.py --workers 8` |
| Independent fixed-point implementation of the shorter proof | `python3 alternate/recheck.py --workers 6` |
| Independent fixed-point calculation of the first two §16 enclosures | `python3 alternate/stability.py --workers 8` |
| Independent scalar thresholds and strip after the integer calculation | `python3 extension/integer_floors.py --workers 6` then `python3 extension/integer.py --workers 8` |
| Compare the saved auxiliary outputs and record lists | `python3 audit_index.py --integer` |
| Independent finite test of all 56 spectral bounds | `python3 audit_spectrum.py --workers 4` |
| Independent integer proof of the state tails for §§1–15 | `python3 audit_tail.py` |
| Two samples for every regular spin of each main row | `python3 audit_spins.py --workers 4` |
| Additional integer tail checks for §16 | `python3 audit_tail.py --stability` then `python3 audit_tail.py --strip` |
| Sixteen quick normalization and rejection tests | `python3 regression.py --workers 6` |
| Independent check of the full cover and its prerequisites, without block evaluation | `python3 audit_cover.py` |

Choose one proof according to the goal. On this machine the short eight-worker check took 66.130 seconds in a clean copy, and the combined check of §§1–15 took 68 minutes 45 seconds. The combined run includes the full run and §§11–15. The §16 checks are separate. Each refinement uses its indicated prerequisite. See [the four commands for §16](stability/README.md#two-refinements). Use a new output directory for `--out`. A proof must exit normally and print its final `VERIFIED` line. For the combined run require `ALL VERIFIED`. The audit commands are optional consistency tests. Neither the map nor the saved logs certify functional signs.

To isolate the trusted inputs, run `python3 export_checker.py clean`. The new `clean/` directory can run the full combined proof. For the six modules and six data files needed by the shorter command, use `python3 export_checker.py --core small` instead. Use `--integer` to isolate the separate integer checker with the same six data files, or `--extended` for §16 including both refinements. Section 9 gives the complete steps to compare a fresh run with this directory.

## Conditional bounds

The [section calculator](projection/README.md#exact-sections-at-other-inputs) evaluates the joint inequalities at a chosen point or box. For example, `python3 projection/section.py --s 0.518148806 --e 1.41262528` prints rationally rounded intervals for the two OPE coefficients and their ratio at the reference dimensions. Use `--log replay/full.log` to take the inequalities from a new calculation.

## Dependency guide

| Claim or operation | Code to inspect | Data |
| --- | --- | --- |
| Kinematic Taylor series for one radial state, Eqs. (2)–(3) | [basis.py](basis.py) | Generated from the indicated order $L$ |
| Sign on all states above $K$, including both signs under reversal | `state_tail` in [basis.py](basis.py), `Proof.base` in [certify.py](certify.py) | $L,K$ and the integer coefficients |
| Finite descendant levels through shortening, Eq. (6) | [radial.py](radial.py), `moments` in [basis.py](basis.py), [sharing.py](sharing.py) | Exact divisions performed at verification time |
| Positive matrices on a box times a half-line | [tiles.py](tiles.py), [positive.py](positive.py) | Each rectangle and its expansion order $t$ |
| Identity, light exchanges and the magnitude shifts, Eqs. (7)–(9) | [certify.py](certify.py) | `wedge`, `ope` and `ends` when present |
| Independent covers, intermediate bounds and projective scan | [verify.py](verify.py) | [certificates/](certificates/), exact lists `FILES` and `MAGNITUDES` |
| Joint inequalities and their dimension projection | [extras.py](extras.py), [projection/](projection/README.md) | [full.jsonl](projection/full.jsonl) |
| Simplicity even if the hypothesis counts dimensions | [multiplicity.py](multiplicity.py) | [multiplicity.jsonl](multiplicity.jsonl) |
| Central charge and nearby spectral weights | [ward.py](ward.py), [windows.py](windows.py), [mass.py](mass.py) | `certificates/ward.jsonl` and `certificates/windows.jsonl` |

The geometry code uses dimensions in units of $10^{-9}$. Each row of a data file is one complete JSON object. A name such as `directions#2` refers to the second line of `certificates/directions.jsonl`. The last three rows of the guide are unnecessary for the short proof of all requested rungs.

## Reading the proof

* Sections 1–4 derive the mixed equations and show why positivity of individual radial states is sufficient at high energy. This includes all spins, the cases at shortening and the alternating sign of descendants.
* Sections 5–6 explain the integer certificates, the positivity tests on unbounded intervals, continuous coverage of the dimension and direction variables, and why the bounds on OPE magnitudes do not rely on circular assumptions.
* Sections 7–10 describe the independent checks, comparisons, reproduction commands and failures. A second implementation is documented in [alternate/](alternate/README.md).
* Sections 11–16 give additional results and limitations. See [projection/](projection/README.md) for the joint inequalities and [threshold/](threshold/README.md) for the weaker scalar assumptions. See [stability/](stability/README.md) for the separate results on additional relevant scalars of small total coupling.

The [numerical search](search/README.md) is optional. Its input lists contain the regions, scales and numerical settings. Verification starts with the integer vectors and recomputes the signs independently of the search.
