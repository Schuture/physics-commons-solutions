# Search and provenance

**Computer-assisted (certified).** The mathematical reproduction command is `python3 -B -S verify.py --workers 8` in the parent directory. No code, data or logs from this directory are loaded by that verifier. Integer vectors are the witnesses. Their construction is irrelevant to their validity.

## Reconstruct the submitted numbers

**Data check.** From the parent directory run

```sh
python3 -B -S search/rebuild.py
python3 -B -S inspect_rows.py --table
python3 -B -S compare.py
```

[rebuild.py](rebuild.py) reconstructs the 70 main JSON files from [search.zip](search.zip) according to [index.json](index.json). The paths in the index are literal JSON indexing operations in the archived `.tmp/work` directory. For example, for a saved entry containing a box, mode, test arguments and row, the last index 3 takes that row. When a frame is supplied explicitly it replaces only the four dimension coordinates, keeping the order parameters and all vector components. For the separate two-level proof the four vectors are extracted from their respective candidate files. The rebuilding script compares the results structurally with all corresponding JSON files used by the central proof and its two-level check. Key order and whitespace need not be identical. See [index.log](index.log) for the file-by-file source counts and [rebuild.log](rebuild.log) for the reconstruction check.

To check fresh files, choose a new destination such as `../reconstructed`. Run

```sh
python3 -B -S search/rebuild.py --output ../reconstructed
cp *.py ../reconstructed/
(cd ../reconstructed && python3 -B -S verify.py --workers 8)
```

The verifier fixes the intended inequalities, opens the rebuilt data, proves coverage and checks the signs again. [../row_index.tsv](../row_index.tsv) lists the parameter choices and box arguments for each use of each row in logical order. The test arguments depend on earlier bounds and are reconstructed by [../verify.py](../verify.py). Single test invocations are conditional on those earlier bounds. The actual verification includes checking them all.

## Experimental archive

**Heuristic.** The archive contains the scripts, candidate integer arrays, diagnostics, rejected trials, and console outputs from the search. It includes many intermediate versions, including search-side checkers. These are research records. The delivered checker in the parent directory is the one that rederives and checks all statements in the proof. `bundle.py` creates the supplementary ZIP from the research tree, using fixed archive times. Cached matrices, bytecode, temporary scratch files, environments and third-party publications are omitted. The proof is independent of these files.

If you want to reproduce the searches, start with an empty working location. From the parent directory run

```sh
python3 -B -S search/unpack.py ../experiments
cd ../experiments/.tmp/work
source setup.sh
```

This creates a fresh tree with the relative paths used in the experiments. The production and research code intentionally live in different directories. The setup uses single-threaded BLAS for each numerical process and places the early block code in `../searchbase` and the current working directory on the module path. Use ordinary Python **with** its installed packages for optimization. The versions used here are recorded in [versions.log](versions.log). Search scripts can overwrite their own candidate files. Use a fresh tree or change the stem or tag for new trials. Some scripts accept Python expressions as arguments, so use trusted inputs only.

The small search can be repeated with

```sh
python3 -B -u initial.py 'stem="repeat"'
cmp initial.json repeat.json
```

I obtained a byte-identical file on repeating this calculation on the search machine. The saved repeat is `repro0.json` and its output is `repro0.log`. Numerical optimization, especially at higher orders, can depend on BLAS rounding, details of conic solvers and choices among near ties. The archived vectors make it possible to reproduce the **bounds** exactly across machines.

## How candidates were found

**Heuristic.** The search uses the crossing functionals and rational rectangles described in [../NOTES.md](../NOTES.md). At a trial derivative order it forms approximate constraint matrices using radial polynomials and moment transforms. It preconditions the columns and looks for a strict separating vector on a subset of constraints. It adds failed scalar or matrix constraints to the active set. The even sector needs inequalities on the diagonals and determinant of a symmetric two by two matrix. These can be supplied as a three-dimensional second-order cone using the sum and difference of diagonals and the cross coefficient. The search can also use separating directions at a bad eigenvector. The candidate is mapped back to integer coefficients, rescaled by a positive constant and then tested on the entire box. Search-time fits, cuts, and precision changes have no standing as certificates. Numerical failures do not show an exclusion to be impossible.

| Research files in `.tmp/work` | Purpose |
|---|---|
| `blocks.py`, `numeric.py`, `hunt.py`, `initial.py` | Initial low-order system and four coarse OPE vectors |
| `stronger.py`, `localize.py`, `fullleg.py`, `narrow.py`, `finishframe.py`, `strips.py` | Single-correlator exclusions |
| `mixed.py`, `mixed_scan.py`, `active.py`, `refined.py`, `dense.py` | Mixed problem and active constraints |
| `ipm.py`, `socp.py`, `structured.py`, `square.py` | Numerical linear and cone solvers, factorizations and residual correction |
| `s6pack.py`, `ngrun8.py`, `eight.py`, `lean.py` | Test lists, gap choices and batches |
| `accurate.py`, `complete.py`, `complete_use.py`, `pointstart.py` | High-precision setup of the search change of basis |
| `memsolve.py`, `movegap.py`, `precision.py`, `precision_more.py` | Later in-memory runs, changing the spin-two range, increased numerical precision |
| `rotate12.py`, `branch12.py`, `moved12.py`, `refined12.py`, `preserve.py` | Improved basis, new thresholds and compensated QR products for the order-47 search |
| `span12.py`, `collect12.py`, `solve12.py`, `bands12.py`, `aggregate12.py` | Search for affine inequalities using more than one low polynomial |
| `pressure.py`, `save8*.py`, `higher*.py`, `line9.py`, `retest10.py` | Ward tests, support planes, endpoint adjustment and assembly |
| `small11.py`, `few2.py`, `fullsmall.py`, `../low2/assemble.py` | Search for the separate two-level proof |

The tile coordinates from Physics Commons #6652 were stored in `n2rects.json`. To avoid fetching a prior publication for the search, the call to `audit_n2.load` in the entry point of `localize.py` can be replaced by using these saved coordinates directly. This reproduces the two steps from the working directory.

```sh
python3 -B -u - <<'PY'
import json, localize
boxes=json.load(open('n2rects.json'))
localize.run('outer',boxes,[(13,20,'highs',1),(13,20,'clarabel',2),(11,16,'clarabel',1)],8)
PY
python3 -B -u fullleg.py
```

The original 61 prior tiles are checked separately by the optional script in [../references](../references/SOURCES.md). The new proof independently checks the entire required union.

**Heuristic.** At high orders I used persistent numerical processes. The lines beginning with `input ` in `mem43.log` and the `mplus` logs give the exact option strings used, including the endpoint lists. The order of commands matters for changes of gap in a persistent process. The following are example recipes for repeating numerical work in a fresh tree, after sourcing `setup.sh`. They can take far longer than verifying the proof. Use one recipe at a time.

```sh
python3 -B -u pointstart.py 'L=43,jobs=3'
sed -n 's/^input //p' mem43.log | python3 -B -u memsolve.py 'L=43,jobs=2'
```

```sh
python3 -B -u precision.py start 'L=47,jobs=3'
sed -n 's/^input //p' mplus47.log | python3 -B -u precision_more.py 'L=47,jobs=4'
```

One high-order run starts a second group of four processes with the no-gap spin-two lower limit in the same job. Its output is in `ngplus47.log`. Close the interactive processes when done and allow forked calculations to finish.

The high-order choices are described by six integers in each certificate row. The ordinary convention in these late searches was even and odd energy cuts at order plus three, last radial levels at order plus five, and spin tail at order plus eleven. The templates specify every exception in the actual data. The solver worked in approximate coordinates near the known numerical island, with `accurate.py` centered at $x=.51815,y=1.412625$. Both dimension intervals in the theorem are obtained by the proof itself.

**Heuristic.** Auxiliary scripts in `../focus47` work from this same directory. For example `calibrate.py` bisects candidate OPE thresholds using just the isolated terms. `balance.py` and `findplane.py` can add a small rational multiple of an earlier functional to help a failed stress sign. `rescue.py` tries a second direction. A candidate passing the isolated tests still needs all the continuum and state signs. The file containing the final array, including any linear combination, is always indexed literally. The search-side logs with a `_pass` file refer to particular runs, sometimes on subsets of a candidate file. The definitive decision is the independent replay in `../verify.py`.

## Last combinations

**Heuristic.** The multipliers in `chart12.json` and `ngchart12.json` come from a small dual linear program. On each final input box I computed matrices of lower Bernstein controls for the previous mixed rows covering the dimension pair. The weights multiply controls in the same coordinate system. The two sides of an affine band are optimized independently. In an exploratory step, `span12.py` varies the normal to the band while fixing one component and minimizing its width. The chosen rounded directions are specified in `aggregate12.py`. Neither this exploratory optimization nor optimality of the weights is required for the bounds.

**Reproduction aids.** To repeat that small optimization, use a freshly unpacked tree and the setup above, from its `.tmp/work`. This recipe writes new copies of the two weight files in that tree. It builds the intermediate grids in `linear12/` and can take many minutes.

```sh
cp chart12.json expected-chart12.json
cp ngchart12.json expected-ngchart12.json
python3 -B -S -u collect12.py 3 47 43 41 39 37 35 33 31 29 27 25 23 21 19 17 15 13 11
python3 -B -u aggregate12.py
cmp expected-chart12.json chart12.json
cmp expected-ngchart12.json ngchart12.json
```

The floating-point optimizer may choose different multipliers on a different installation. [project_only.py](../project_only.py) uses only the delivered certificate and Python's standard library to recompute the final inequalities given the preceding stages. The complete replay in [verify.py](../verify.py) checks those stages too. No serialized intermediate table is used there.

**Reproduction aids.** After unpacking, the data projection can also be recovered with `build_index.py` by passing the path to the unpacked `.tmp/work` directory followed by a new output path. It finds each delivered vector in the stored raw arrays, then records the selected pointers. The independent check `rebuild.py` takes that projection in the reverse direction. Only the proof verifier needs to be run for acceptance.

## Replication and additional searches

**Reproduction checks.** I repeated the archive extraction, the small search and both multiplier searches on this machine. The initial four functionals and both final weight files matched byte for byte. For the repeated run see [repeat.log](repeat.log), [repeat_collect.log](repeat_collect.log) and [repeat_aggregate.log](repeat_aggregate.log). I also regenerated `index.json` from the unpacked research tree and compared it to the supplied index. I ran the main proof on a clean reconstruction using the fresh `--output` command above. See [the independent proof log](../verify.log).

**Heuristic.** Additional data files for the supplements are kept outside the ZIP. The two sets of mixed rows in [all_odd.json](../all_odd.json) and [relaxed.json](../relaxed.json) come from the individual trials in [two_levels](two_levels/README.md). From the submitted directory the following two commands check their assembly without optimizing anything.

~~~sh
python3 -B -S search/two_levels/choose.py
python3 -B -S search/two_levels/assemble.py
~~~

**Heuristic.** [polar.json](../polar.json) contains additional ratio and norm weights. [polar_search.py](polar_search.py) explored linear directions. [polar_find.py](polar_find.py) constructs and compares the weights used in the proof. To repeat the latter optimization, take the previous `collect12.py` output tree, with `setup.sh` sourced. In the following command `here` must be the absolute path to the submitted directory and the current working directory must still be the extracted `.tmp/work`.

~~~sh
python3 -B -u "$here/search/polar_find.py"
~~~

See [polar_find.log](polar_find.log). The independent certificate proofs are in [POLAR.md](../POLAR.md) and [ALL_ODD.md](../ALL_ODD.md).


**Heuristic.** The extra projection in [relaxed_project.json](../relaxed_project.json) was found by [combine.py](two_levels/combine.py). The extra localization data [five.json](../five.json) and [five_high.json](../five_high.json) can be assembled and compared using `python3 -B -S search/two_levels/join_five.py` and `python3 -B -S search/two_levels/join_high.py` in the parent proof directory. See [the supplementary search instructions](two_levels/README.md).

**Reproduction.** The smaller [quick-proof.zip](../quick-proof.zip) is a separate standalone proof bundle. From the submitted directory, `python3 -B -S search/make_quick.py` verifies its contents, including the generated [quick note](../QUICK.md) which collects the relevant analytic arguments in one place. The optional `--write` regenerates the note and the bundle. See [make_quick.log](make_quick.log) and [the proof run after extraction](../quick_archive.log).

## Isolating the proof code

**Reproduction.** [proof_tree.py](proof_tree.py) inventories all local Python imports starting at `verify.py` and checks the JSON format for nonintegral number tokens and duplicate keys. The default proof uses 24 Python files and 69 JSON files. The 70th JSON rebuilt from the archive is `level2.json` for the independent short derivation. The code inventory uses `sys.stdlib_module_names` from Python 3.10 or later. To copy the main proof only, use the following in the submitted directory, choosing an output path that does not yet exist.

~~~sh
python3 -B -S search/proof_tree.py --output ../standalone
cd ../standalone
python3 -B -S verify.py --workers 8
~~~

The option `--polar` also copies the extended checker and its extra input. With `--compare PATH` instead of `--output PATH` compare the code bytewise and the JSON as parsed data. I used this to compare against the two original clean runs. See [proof_tree.log](proof_tree.log). [standalone.log](standalone.log) records running both short branches from the isolated main proof files. The inventory itself is a file check, without implications for positivity.

**Reproduction.** [final_comparison.log](final_comparison.log) records reconstruction from the archive, from the initial numerical workspace, and from a new unpacking. It also checks the supplemental assemblies and comparisons against both main replays. I repeated the extra multiplier search as well, see [combine_repeat.log](two_levels/combine_repeat.log). From the proof directory run `python3 -B -S search/make_report.py` to compare the report with its source, and `python3 -B -S search/validate_delivery.py` for consistency checks of the reported endpoints, replay logs, local links, syntax and archives. The report program supports `--root` to include the top-level copy and `--write` to regenerate the selected copies. These file checks are separate from the proof.

**Additional portability check.** I also used the system CPython 3.10.12, without site imports or a Python search path, on the small exported proof and on the four-file proof from [quick-proof.zip](../quick-proof.zip). The main exported tree used `verify.py --part short --workers 4` and the small archive used `fourier.py`. See [the output](distribution.log).

**Additional portability check.** I used the same isolated main tree and the system CPython 3.10.12 on the no-stress branch with `verify.py --part nogap-short --workers 8`. All 304 obligations passed. See [the no-stress output](distribution_nogap.log).

**Numerical and type diagnostics.** The separate command `python3 -B -S diagnostics/divisions.py` from the proof directory instruments true division in memory. It uses small examples and the planning of both branches. All 28 source locations in the 24 local checker modules were exercised. The 1,246 observed results were rational numbers or file paths, including the nested file path construction. See [the output](../diagnostics/divisions.log). This tests implementation behavior on the selected inputs. The arithmetic arguments for the full calculation are in [NOTES.md](../NOTES.md).
