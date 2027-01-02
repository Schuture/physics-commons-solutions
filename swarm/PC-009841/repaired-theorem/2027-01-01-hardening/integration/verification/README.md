# Verification materials

These local checks supplement the manuscript and the supplied study and referee records. Appendix R gives the mathematical dependencies. The author and expert review comments remain open. No check in this directory constitutes a general verification of the asymptotic proof.

All commands below start at the original workspace root. Use ordinary Python without optimization so assertions remain active. The optical examples use the supplied Python and numerical libraries. The source and W8 record comparisons use Python 3.10 or later. The PDF checks use PyMuPDF. The archive comparison also uses Poppler and standard Unix comparison tools.

## Source and PDF

```bash
export SOURCE_DATE_EPOCH=1798797748
mkdir -p .tmp/tex
(cd submission/paper && tectonic --only-cached --keep-logs --keep-intermediates --outdir ../../.tmp/tex main.tex)
python3 submission/verification/check_paper.py .tmp/tex
python3 submission/verification/check_pdf.py
python3 submission/verification/check_style.py
bash submission/verification/build_archive.sh
python3 check.py submission
```

* `check_paper.py` compares the main theorem and preamble, all original labels and cited keys, both classes of comments, bibliography, source ZIP, numerical records, tables and figures. It checks the numbered change and issue inventories against `CHANGES.md`. The optional TeX output directory enables the final-pass checks of the auxiliary labels, bibliography, section order and warnings. See `paper.txt` and `bibliography.blg`.
* `check_pdf.py` checks text extents, unresolved markers and link rectangles and destinations, leaving all external addresses unopened. See `pdf.txt`.
* `check_style.py` reproduces the APS control message independently with a single journal citation and then a single book citation. Each citation resolves. See `style.txt` for the result.
* `build_archive.sh` extracts the source-only ZIP to an empty local directory, typesets the document with the offline cache, and compares the text with layout, bibliography log, and PDF bytes. `check_rebuild.py` compares RGB renderings of every page at 144 dpi, link positions and destinations, and the guide and review links. See `archive.txt` for the initial layout check and `rebuild.txt` for the full comparison.
* `SOURCE_DATE_EPOCH=1798797748` reproduces the original PDF timestamp of January 1, 2027 at 10:02:28 UTC and the date in the title block. The byte comparison uses the same Tectonic 0.15.0 and cached resources as the original build. Omit this setting to typeset a new revision with its own date.

## Exact and numerical checks

```bash
./files/python -B submission/verification/check_signs.py
python3 submission/verification/check_gaps.py
python3 submission/verification/check_finite.py
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
./files/python -B submission/verification/paired/paired.py
```

| Output | What is checked |
|---|---|
| `signs.txt` | The w4 C5 rational grid and a separate symbolic expansion agree coefficientwise. The F1 check reconstructs the matrix printed in E, the dominance terms, derivative and slope signs. |
| `gaps.txt` | Exact rational probabilities, class rows, characteristic coefficients, endpoint signs and ordering on the entire support for the three eight-mode gaps in D. Derived from the w6 certification and polynomial calculations. |
| `finite.txt` | Exact rational comparisons on the 28 and 21 cases in S, the two-mode cutoff, dyadic mesh and TV, nearest even ties in J and the tied top-line example in S. |
| `paired.txt` | The w5 referee's independent complex-step calculation with the original conditional-record generator. Compares the same planted completions before a reset to dark and under a true toggle. The data describe planted records, not samples from the optical output. |

## W8

```bash
python3 submission/verification/check_w8.py
python3 submission/verification/check_cells.py
```

`w8/` contains losslessly compressed copies of the four Arb and four MPFR leaf tables from the w3 archive. `check_w8.py` uses exact scaled integers, verifies the common geometry, modes and panel counts, cancels signed vertices, checks strict stored bounds and rejects equality, then checks the printed ceilings and strict improvements. `check_cells.py` uses the referee's independent compressed-cell partition and detects overlaps and omissions without signed vertices. Their outputs are `w8.txt` and `cells.txt`. These checks operate on recorded bounds.

The supplied w3 analyses and independent adversarial review also cover complete Arb and MPFR searches, interval replays and the earlier binary64 comparison. The interval implementation is archived separately. The additional local MPFR check here reevaluates the real bounds on every saved MPFR leaf. It uses the accompanying code, with both nonnegative clamps from Appendix O and stricter sign tests at the two replacement sites applied to temporary source copies. It verifies the mode, number of panels and stored upper endpoints. It leaves the archived sources untouched. This is a fixed-box recomputation and uses the same optical expressions. The independent record checks also account for the geometry and strict comparisons. The analytic endpoint and the derivation of those expressions remain mathematical inputs.

```bash
python3 submission/verification/replay_mpfr.py files/ws/w3/code --jobs 3
```

The source directory argument is the one containing `replay.cpp` and its headers. Use `--prefix` for the MPFR and GMP installation if it differs from the system Python prefix. The wrapper compiles only with local g++ and OpenMP, using three workers in the example. For bounded command durations append `--part` with one of `0`, `1`, `2a`, `2b`, `2c`, `2d`, `3`. These seven disjoint checks cover the same input. The four consecutive parts of group 2 contain 4,466, 4,466, 4,466 and 4,464 full rows. Their panel counts are checked separately. `mpfr.txt` records the successful parts and aggregate results.

## Lean

```bash
bash submission/verification/check_lean.sh
```

The script uses the installed Lean 4.35.0 with the existing Mathlib object files. It accepts an explicit `LEAN_PATH` or a `MATHLIB_PACKAGES` directory and uses one Lean worker. The two w1 files `Freeze` and `Tags`, three w2 files `Five`, `Polar` and `Slots`, `W3` and `W6` were checked locally. See `lean.txt` for the output including all 26 printed axiom reports. These finite implications assume their input hypotheses. Appendix R distinguishes them from the three earlier formal checks described in the underlying manuscript.

## Appendix S

For a clean build of the packaged numerical materials, use `bash submission/verification/check_numerical_package.sh` from this workspace. It builds the native libraries in an empty directory, checks the archived observations and endpoints, regenerates all six tables and five figures and compares them byte for byte with the TeX inputs. See `numerical_package.txt` for the result.

The commands use the native libraries built by the numerical wrapper. Set `PYTHON` to a matching interpreter when moving the files.

```bash
export PYTHON="$PWD/files/python"
wrapper=submission/numerical/code/run.sh
mkdir -p .tmp
bash "$wrapper" checks.py > .tmp/finite-numerics.json
cmp .tmp/finite-numerics.json submission/numerical/data/checks.json
bash "$wrapper" ../../verification/check_examples.py
bash "$wrapper" ../../verification/check_steps.py
bash "$wrapper" ../../verification/check_batch.py
bash "$wrapper" audit.py
bash "$wrapper" top_audit.py --saved --jobs 2
```

* `checks.py` reproduces the archived small-system tests including reference, spin, projection, chain, fallback and online checks. The first continuation charge uses the common rational S1 constant in D. The resulting JSON matched byte for byte.
* `examples.txt` checks all 21 end-to-end examples against the original recorded samples and exercises rejection of changed digests and stopping counts on temporary data.
* `steps.txt` uses the w7 referee's explicit online transition enumeration and compares an analytic pair of tied eigenlines with the implemented projection.
* `batch.txt` checks the stated TV allowances for separately evaluated full coefficient rows versus batched evaluation on six critical circuits. It uses the numerical weights and ideal categorical draws in Appendix S.
* `numerical_audit.txt` and `numerical_replay.txt` give the archive and saved-input checks. The latter replays the 42 top tables and stopped observations with all 84 intervals. The comparison conditions on those saved observations. The full timing and trajectory sweeps were not repeated during manuscript preparation.
* `../numerical/README.md` documents the data, input conventions, reproduction of all plots and tables, individual examples and experiment settings.
