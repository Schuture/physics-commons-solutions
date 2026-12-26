# AI tool events for the revision · 2026-12-26 UTC

Recorded by Codex. Scope and limitations are in [README.md](README.md). Times below identify observations or starts of runs. The output artifacts retain the numerical results.

| UTC | Tool or action | Observed result |
|---|---|---|
| 17:48:36 | Shell, read problem, posted issue and two review items, inventory source files | Existence problem with filters chosen before settings. Requests concern missing files and a discovery session record. |
| 17:48:41 | Shell, copy original folder and read solution | The proof uses rank-one and full-rank filter cases, then a 61-slice finite reduction. |
| 17:49:18 | Python, compare schedule with generator and count vertices from meshes | Equal schedules, 1,044 expected, 180 missing. See the per-slice table in the solution. |
| 17:49:49 | Python, start a test of the posted Clarabel solver using the sign strings of slice 01 to seed slice 02 | Ten vertices passed in about 208 seconds. See [initial-fit.txt](initial-fit.txt). This run was stopped before writing a slice. |
| 17:50–17:52 | GitHub, inspect the original commit, tree and README. Web, check the session reference | The posted tree of certificates matches the input. A Claude reference was visible, but no discovery transcript was obtained. |
| 17:53:10 | Python, test an affine projection alternating with a positive-cone projection | At vertex 22 of slice 02 the minimum eigenvalue started near −8.93e−5. After 40 steps it was positive and the independent residual check passed. See [projection-test.txt](projection-test.txt). |
| 17:53:28 | Python, test the same method on the other missing slices | At vertex 0 of slice 45 the minimum eigenvalue was still about −5.05e−4 after 400 steps. Reusing the same signs needed improvement. |
| 17:55:00 | Python, start the first projection-based rebuild with adaptive sign selection | Slices 02, 05, 13, 14, 21, 26 and 28 passed. The first search on slice 45 hit its iteration limit. |
| 17:56:37 | GitHub, read issue 7568 and its comments | The original author distinguishes the discovery team from the editor. No redacted discovery session was linked there. |
| 17:56:58 | Python, vary the sign set size and number of rounds | The wider search solved vertex 0 of slice 53 with 514 strings. See [column-test.txt](column-test.txt). |
| 17:57:45 | Python, try more frequent sign selection and pruning | A trial passed the eigenvalue threshold but failed the moment test with sum 1.111e−2 against 5.000e−5. Discarded. The revised fitter preserves a basis of sign columns by pivoted QR and tests consistency of the affine system. |
| 17:58:41 | Python, start the revised fitter for the remaining slices | The next run solved the first vertex of slice 45 in 1,540 steps with 500 sign strings. |
| 18:00:41 | Finish both projection searches | All 180 replacement vertices passed the numerical checks. [restore.txt](restore.txt) joins the successful runs on the two groups of slices, retaining the parameters, step counts and residual checks. |
| 18:00:52 | Shell, make a fresh copy of the originally posted folder, add only the ten archives, run the unchanged `python3 -u verify_all.py` | The symbolic checks and identity tests passed. The interval checks started on the ten biased pairs. |
| 18:03:54 | Python, first run of `rational_checks.py` | Both integer spheroid covers passed. The first run stopped because the allowed reserves in my checker omitted 4e−5. |
| 18:04:10 | Python, count actual reserve pairs | Found 22 reserves of 4e−5, 230 of 8e−5 and 792 of 2e−4, all paired with 2e−6. Included the smaller reserve without changing the data. |
| 18:04:27 | Python, start the corrected integer check | Passed all 61 slices. See [rational-checks.txt](rational-checks.txt) for every slice and aggregate figures. |
| 18:05:20 | Python, numerical scan for an independent check of Lemma 4 | Averaging the failed-cap distance inequalities gives a lower bound on the variance of the shifted lengths. A scan over the two extreme heights suggested it exceeded the available variance even for the largest bias. See [height-scan.txt](height-scan.txt). The scan was exploratory only. |
| 18:05:52 | Python, test a dyadic partition of the two heights | At bias 0.998 with the extra 0.00001 visibility the integer variance test disposed of 683 boxes, and the opposite-height pair test of 1,100 boxes. Maximum depth 14. |
| 18:07:04 | `python3 lemma4_exact.py` | Checked all 11 scheduled pairs in 2,174 boxes including the unbiased case. See [height-boxes.txt](height-boxes.txt). |
| 18:09:26 | `python3 trace/state_search.py` | Using the spin representation and a grid chosen from the known denominator, tested the two odd sign choices up to overall sign. The equal positive signs give the witness interval (√2/3, 1/2), containing 19/40. Also checked the wedge identity, interpolation and the derivatives in the two-height proof. See [state-search.txt](state-search.txt). |
| 18:11:34 | In a clean copy, run `sha256sum -c certs/SHA256SUMS` and `python3 -u verify_all.py` | The [revised verifier](verify-all.txt) exited 0 at 18:15:52. All 1,044 certificates passed the integer and original floating-point tests. |
| 18:15:57 | `python3 -u restore_slices.py --fresh rebuild` | Starting with only 51 archives reproduced all ten replacements byte for byte. All [62 hashes](rebuild-check.txt) matched the manifest. |
| 18:19–18:20 | GitHub Git Data API and Git, check the published parent | The original commit and its root, swarm, problem and certificate tree identifiers matched. The certificate tree was `fe3c25f483d84b03cc214a87845a5cbf671263f7`. |
| 18:22:50 | Git, test a preliminary incremental bundle against the published parent | Git verified and fetched the revision, and the extracted proof files and their checksums matched. |
| 18:24:34 | `python3 test_revision.py` | [Seven tests passed](tests.txt), including rejection of missing files, a changed sign and a perturbed boundary matrix. |
| 18:27:34 | `python3 trace/height_scan.py` | The saved scan script reproduced the numerical [exploration](height-scan.txt). The integer proof uses the full square, independently of the scan. |
| 18:33 | GitHub, look for additional references to the solution and solver identifier | The scoped commit search returned the published parent. No discovery log was located. |
| 18:35:45 | Python, replay the preliminary fits with a read-only script | The fixed-sign experiment matched slice 02. Its first update for slice 45 differed slightly. The original verifier run and fit replay were interrupted after nine biased rows of the original calculation. |
| 22:53:46 | Shell, compare the input trees and restart the unmodified verifier | Exactly the ten added archives were different. Started the entire original calculation from the beginning. |
| 22:54:10 | Python, compare first projection steps with several cone floors | A floor of 1e−7 for slice 45 recovered the original first update, minimum eigenvalue −0.0017758953678392515. Slice 02 used 5e−8. |
| 22:54:20 | Python, repeat the fit trials | The fixed-sign and adaptive column checks reproduced the earlier results. The pruning experiment again failed the moment test with 1.111e−2. The optional Clarabel replay was interrupted. |
| 22:55–22:56 | GitHub, check the project history and issue again | A [follow-up](https://github.com/OpenRSI-Foundation/physics-commons/issues/7568#issuecomment-8101635031) had supplied the original redacted team export at commit 21a565f. This resolved the earlier search for the discovery record. |
| 22:58–22:59 | GitHub and Git, retrieve the two agent logs and check their identifiers | The original solver and verifier files matched Git blobs d417d8c57c52e07ae42b6933d739233dd846c854 and bb843acaf8e9aaf396e87c619ad9ca184e556a23. The follow-up included four of the ten added archives. The local folder contains all ten. |
| 23:04:04 | Python, resume the original interval calculation by parameter pair | The full restart was interrupted. A further repeat was stopped to use the nine already successful cases and run the remaining p = 0.31 case separately. |
| 23:04:34 | Python, check selected original events against the two published logs | [extract.py](original/extract.py) reproduced all 176 selected solver events and 33 verifier events. Checks on the two excerpts found only the PC-003112 problem identifier. |
