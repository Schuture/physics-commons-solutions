# Reproducing the W8 sign check

Run commands from the workspace root with Bash. The new proofs use `code/` and `writeup.tex` only. The two optional archive comparisons and the paper preview need the original local inputs. Results in `outputs/` are read-only reference data. New binaries, run logs and leaf files go under `.tmp/`. The build can download public numerical packages. All proof data stay local. The end-to-end `--full` check took 13 minutes 18 seconds in a clean copy with local archives of the two pinned public packages.

For a single command use `bash submission/code/check_certificate.sh --full`. It checks the recorded data and exact identities, builds both arithmetic backends, runs both searches and requires byte-for-byte reproduction. Omit `--full` for just the quick checks. The sections below give individual commands and assume the variables in the first block have been set.

## Quick checks on the supplied data

```bash
set -euo pipefail
S="$PWD/submission/code"
W="$PWD/.tmp/w3"
A="$S/outputs"
B="$A/mpfr"
mkdir -p "$W"
export TMPDIR="$W" OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
(cd "$S" && sha256sum -c SHA256SUMS)
(cd "$A" && sha256sum -c signs.sha256)
(cd "$B" && sha256sum -c signs.sha256)
python3 "$S/audit.py" "$A" | diff -u "$A/audit.txt" -
python3 "$S/audit.py" "$B" | diff -u "$B/audit.txt" -
python3 "$S/test_audit.py" | diff -u "$A/test_audit.txt" -
python3 "$S/budgets.py" | diff -u "$A/budgets.txt" -
python3 "$S/compare.py" | diff -u "$A/compare.txt" -
./files/python "$S/algebra.py" | diff -u "$A/algebra.txt" -
./files/python "$S/approach.py" | diff -u "$A/approach.txt" -
```

The audits take about six seconds per backend here. `audit.py` parses the hexadecimal strings directly into rational numbers. It checks every recorded margin, depth and panel count range, and tests that the signed vertex array of all the leaves equals that of the target. The proof of the test is in `w3:outcome`. The volume check alone would miss a balanced gap and overlap. `test_audit.py` includes this failure case. The audit establishes the tiling and properties of the numerical records. To certify the *calculation* behind every bound, run the search or the detached replay below.

`compare.py` recomputes maxima, counts and comparisons between the three runs, with outward rounding for the displayed decimals. `budgets.py` checks 68 rational estimates including all four integrated tails, the endpoint changes and some old allowances. `algebra.py` checks 138 identities or selected assignments with exact symbolic coefficients, reading explicit right-hand sides from the current source. It uses a limited parser and does not verify C++ semantics. `approach.py` checks 17 local coefficients for the W8a companion. These scripts require seconds on the supplied system. Only the last two need SymPy.

## Full adaptive search

```bash
bash "$S/build.sh"
bash "$S/run.sh" "$W/arb-new"
(cd "$W/arb-new" && sha256sum -c "$A/signs.sha256")
bash "$S/build_mpfr.sh"
W3_EXE="$W/verify_mpfr" bash "$S/run.sh" "$W/mpfr-new"
(cd "$W/mpfr-new" && sha256sum -c "$B/signs.sha256")
python3 "$S/environment.py"
python3 "$S/timings.py" "$W/arb-new" "$W/mpfr-new"
```

`run.sh` runs groups 0, 1, 2, 3 in order, parallelizing inside groups. It aborts on failure, runs the audit, then hashes the four leaf files, four group summaries and audit output. `OMP_NUM_THREADS=1` selects the serial version. `OMP_DYNAMIC=false` is set in the scripts. Time and progress lines go to `groupN.log` and are excluded from the deterministic sign hashes. The optional arguments `STRIDE OFFSET` of `verify` are intended for development. A partial file cannot serve as a full certificate.

| Run | Group 0 seconds | Group 1 | Group 2 | Group 3 | Total wall seconds before audit |
|---|---:|---:|---:|---:|---:|
| Arb, 8 workers | 57.8246 | 32.6126 | 189.698 | 2.37143 | 282.50663 |
| MPFR, 8 workers | 93.8712 | 52.7148 | 299.185 | 3.4155 | 449.1865 |

The supplied `outputs/timings.txt` and `outputs/environment.txt` record these runs and library hashes. The timings reflect this shared machine and will vary. Different versions can produce different valid enclosures. The mathematical stopping tests, rational audit and complete domain matter if reproducing on another stack. A claim of byte-for-byte agreement additionally requires matching hashes.

### Build FLINT itself

```bash
JOBS=8 bash "$S/from_source.sh"
```

This optional variant uses the SHA256-pinned FLINT source archive, local GMP/MPFR and GNU Make. It builds the headers and library together with `--disable-debug` and a prefix under `.tmp/w3/native-proof`. It then builds the verifier against this installation, runs the complete Arb search and checks the recorded hashes. No Python wheel is needed. The local test took 408 seconds including 287 seconds for the four sweeps. All nine hashes agreed. `outputs/native.txt` records the times, the locally built library hash and the sign-file comparisons. A rebuild need not give the same library hash.

## Recheck fixed boxes directly

`replay.cpp` is a second driver that reads leaf endpoints and mesh factors directly. It uses the same inclusion functions as the search. It does not use `verify.cpp`, its initial population, split selection or search. It checks hexadecimal round trips, reported panel counts, bound choices and that recomputed upper endpoints are at most the archived ones. To check the worst leaf in group 2 alone, then all the bounds in both runs, use

```bash
"$W/replay" 2 "$A/group2.tsv" 17580
python3 "$S/test_replay.py" | diff -u "$A/test_replay.txt" -
bash "$S/replay.sh" "$A" "$W/replay"
bash "$S/replay.sh" "$B" "$W/replay_mpfr"
bash "$S/replay.sh" "$A" "$W/replay_mpfr" | diff -u "$A/cross_replay.txt" -
```

The last command takes the Arb leaf files as input to the MPFR checker. This cross-check took 371 seconds with eight workers and the ordinary build. Every recorded Arb endpoint is certified again by MPFR. `compare.py` also checks that all 33,935 distinct bound entries are strictly tighter on the MPFR run, counting the two partials separately.

The ten negative controls in `test_replay.py` use each ordinary maximum and each partial-derivative maximum on both backends. They check the original record, then lower its bound by one binary64 step. The sign still passes but the recomputed endpoint must reject this overstatement of the certified margin.

For an optional compiler check, rebuild just the two replay programs with undefined-behavior instrumentation and extra library assertions before running the same commands.

```bash
W3_REPLAY_ONLY=1 W3_SANITIZE=1 bash "$S/build.sh"
W3_REPLAY_ONLY=1 W3_SANITIZE=1 bash "$S/build_mpfr.sh"
```

These options instrument our compiled C++ code. The prebuilt numerical libraries retain their original builds. No replay imports or runs the old program.

I ran the instrumented detached checker with five workers. Arb took 328 seconds and MPFR took 577 seconds including the Python audits, with other single-worker checks sharing the allocation. The outputs are `outputs/replay.txt` and `outputs/mpfr/replay.txt`.

## Single-worker tests and formal checks

```bash
python3 "$S/repeat.py" arb "$W/arb-repeat" --jobs 4
python3 "$S/repeat.py" mpfr "$W/mpfr-repeat" --jobs 5
bash "$S/lean.sh" | diff -u "$A/lean.txt" -
```

`repeat.py` uses single-worker invocations of the same executable. Group 2 is partitioned into two batches for Arb and three for MPFR by interleaved root indices. A full binary tree has sum of $2^{-d}$ over its leaves equal to one. This determines the root boundaries when reassembling each batch in input order. The script recomputes the audit and compares the leaf files and summaries with the parallel run byte for byte. Pass `--reuse` to assemble precomputed batches in the named directory. The batches and groups may be evaluated independently. `--jobs` controls the number of concurrent processes, each running one worker. See `outputs/repeat.txt`. Every leaf, summary and audit was identical to the eight-worker results on the corresponding backend. Allow roughly 10 to 15 minutes per backend for these repeats with the listed parallelism.

`lean.sh` copies the provided read-only template to a fresh temporary directory and uses Lean 4.35.0 with Mathlib v4.35.0 (commit `56a005855ea17e0b0958f73ec801ae140b0a1679`). The run took about 51 seconds. On a matching installation one can run `lake env lean -j1 W3.lean` in a Mathlib project. `W3.counts_equal` and `W3.tiling` prove the signed-vertex test including closures. `W3.pointwise` proves the small-$q$ comparison given the three change bounds and domain conditions, using the explicit reference polynomial, the scalar logarithm tangent and the reference range. `W3.final_error` and `W3.corner_value` verify the last arithmetic inequality and the canceled corner identity. See the hypotheses in the source. The file does not encode the raw leaf data, optical derivation, perturbation budgets or C++ execution. The listed axioms are `propext`, `Classical.choice` and `Quot.sound`.

## Source guide and proof records

* `balls.hpp` uses FLINT Arb at 128-bit precision and its nonnegative `mag` bounds. `mpfr_intervals.hpp` supplies the alternative 160-bit endpoint operations using directed MPFR rounding.
* `models.hpp` implements second degree models on four normalized coordinates, convolution, composition with analytic remainders and panel averaging. `dual.hpp` propagates both first partial derivatives on the corner. See `sec:arith` and `w3:tails` in the write-up.
* `optics.hpp` builds the two preliminary exponential integrals, the optical scalars, tangent and measurement. `bounds.hpp` combines complete alternatives and special-region bounds. The formula tables `tab:w8-outside` and `tab:w8-row` and `../expression_map.md` trace these operations. The ordinary bounds need hold only on physical points. The derivative bounds hold on the entire extended corner.
* `verify.cpp` implements the initial boxes, adaptive subdivision, strict tests and output in root order. An unresolved box at depth 22 or a work-limit violation fails the run. The returned maxima are for the scaled majorants or the two partial derivatives. They give no parameter-uniform unscaled spin margin.
* Each `groupN.tsv` is a whitespace-separated table without a header. A row contains the group, depth from the initial box, mode, accepted panel count, mesh factor, three successive low/high pairs and two enclosures' upper endpoints. The last two endpoints coincide for ordinary groups. For group 3 they are the partials in $K,v$. All noninteger numerical columns are exact hexadecimal dyadics. The first two coordinates are $(a,K)$ in groups 0 and 3, $(q,H)$ in groups 1 and 2. The third is $s=\sqrt{1-v}$ for ordinary groups and $v$ for group 3.
* F denotes the direct outside logs, D the divided difference, S the extracted $q$ bound and C the corner. R marks an irregular minus root, U a shortened first prefactor, T the exact tangent increment and J its Jensen upper bound. A missing final suffix uses the first optical alternative. `audit.txt` gives the counts by mode and the exact worst leaf in each group.
* In `groupN.txt` the `panels` count includes only accepted leaves, counting shared integration segments once. `attempted` counts final row evaluations including unsuccessful attempts and `preliminary` counts completed preliminary panels. `kept` counts retained segment losses across all attempts. Both runs passed on 33,671 ordinary leaves and 132 corner boxes. All 5,686,959 accepted panels are included.

## Platform, dependencies and trust assumptions

The tested environment was Ubuntu 22.04.5, x86-64, AMD EPYC 7302, eight allocated logical CPUs, glibc 2.35, GNU C++ 11.4.0 with OpenMP. The scripts use `-O3 -std=c++17 -fopenmp -fno-fast-math -ffp-contract=off -fno-strict-aliasing` with warnings enabled. The audit used Python 3.10.19. The supplied `./files/python` is Python 3.12.16 with SymPy 1.14.0. Tectonic 0.15.0 was used offline for the documents.

The tested Arb build uses the bundled FLINT 3.6.0 library in a locally installed [python-flint 0.9.0 wheel](https://pypi.org/project/python-flint/0.9.0/) and the matching [FLINT source](https://github.com/flintlib/flint/releases/download/v3.6.0/flint-3.6.0.tar.gz) for headers. C++ calls the Arb C API directly. `build.sh` verifies the downloaded archive and wheel hashes. It needs Bash, a C/C++ toolchain, curl, tar, sha256sum, Python with venv/pip and the installed GMP/MPFR development headers. The wheel hash is for the tested Linux x86-64 ABI. The supplied Conda prefix supplies headers through `$CONDA_PREFIX`, with the active `python3` prefix as a fallback. Set `DEPS_PREFIX` to a prefix with `include/gmp.h`, `include/mpfr.h` and `lib/` if needed. The tested headers correspond to GMP 6.3.0 and MPFR 4.2.2. For an offline system with FLINT installed, `FLINT_PREFIX=/path/to/prefix bash "$S/build.sh"` bypasses both downloads and uses `prefix/include/flint` and `prefix/lib`. The MPFR-only build uses the development prefix directly and needs neither FLINT nor the network.

The proof trusts correct compilation, execution, thread-local support, integer and library arithmetic, and compatible headers and linked libraries. FLINT balls enclose the true value using arbitrary-precision midpoints and outward radii. `mag` operations here are upper bounds. Arb tests for strict comparisons require separated enclosures. The independent arithmetic backend uses `MPFR_RNDD` on all lower endpoints, `MPFR_RNDU` on upper endpoints and nonnegative errors, MPFR's public custom memory interface with fixed limb storage and explicit status checks. Inexact rounding is allowed. NaN, range, overflow, underflow and division-by-zero statuses abort at the status checks. MPFR and GMP versions agree across the two builds, with different linked binaries documented by SHA256.

Finite binary64 values for endpoints and panel partitions are imported as exact dyadics. A mesh or branch heuristic can affect speed, never the validity of a chosen bound. The program tests an outgoing ceiling by reimporting it and checking its direction against the rigorous upper endpoint. Host transcendental functions and changing the machine floating-point rounding mode are unnecessary. The independent backends share the analytic reduction and polynomial-model rules. The cross-check cannot detect a mathematical error common to both. The source is short enough to check each rule against the proof.

## Optional historical comparison and typesetting

These commands use the supplied private source tree. Only the last two commands produce the paper preview and they keep the copy local.

```bash
./files/python "$S/algebra.py" --legacy files/repair/code/certify.cpp | diff -u "$A/algebra_legacy.txt" -
python3 "$S/legacy.py" | diff -u "$A/legacy.txt" -
mkdir -p "$W/pdf"
tectonic --only-cached --outdir "$W/pdf" submission/writeup.tex
preview=$(python3 "$S/preview_paper.py")
(cd "$preview" && tectonic --only-cached main.tex)
```

`algebra.py --legacy` adds checks of selected archived assignments to give 200 tests in total. `legacy.py` verifies the archived SHA256 and modifies only a temporary copy to log actual accepted boxes and branches. This replay used the older compiler options, including `-march=native`, and needs its IEEE binary64 and x86 rounding assumptions. The old executable took 258.59 seconds including its two derivative sweeps, plus about 20 seconds for compilation, parsing and tiling. It compares all archived hexadecimal maxima and counters, with times excluded. The raw trace in `.tmp/w3/legacy` can be regenerated. Its order is scheduler-dependent. The sorted audit and counts are deterministic.

`preview_paper.py` applies the seven edits in `../paper_changes.md` to a new private temporary copy, leaving the source paper intact. The offline TeX commands need a populated Tectonic package cache. No TeX engine or manuscript access is needed for the independent numerical proof.
