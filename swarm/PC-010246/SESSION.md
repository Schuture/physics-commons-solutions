# PC-010246 · Session records

## What survives from the original runs

The [issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/7807) identifies an Antigravity agent team for the mathematics and a separate editing step. The [original submission](https://github.com/Schuture/physics-commons-solutions/tree/bd9a6655b6cf9950e1d1d3ad79672a7fe2e561ba/swarm/PC-010246) pins the material below at commit `bd9a6655b6cf9950e1d1d3ad79672a7fe2e561ba`. The attached [verbatim excerpts](records/published-bd9a6655b6cf.txt) preserve the source order within each file.

- [Search list, result.json lines 7–21](https://github.com/Schuture/physics-commons-solutions/blob/bd9a6655b6cf9950e1d1d3ad79672a7fe2e561ba/swarm/PC-010246/result.json#L7-L21). These 13 query strings include searches on strong positive recurrence, entropic continuity and Siegel linearization. The list contains no timestamps or search results.
- [Numerical command and output, solution.md lines 742–752](https://github.com/Schuture/physics-commons-solutions/blob/bd9a6655b6cf9950e1d1d3ad79672a7fe2e561ba/swarm/PC-010246/solution.md?plain=1#L742-L752). These are the original command and three output lines as recorded at submission, including the original relative path. The [corresponding script](https://github.com/Schuture/physics-commons-solutions/blob/bd9a6655b6cf9950e1d1d3ad79672a7fe2e561ba/swarm/PC-010246/verify_constants.py) tests examples and constants.
- [Verification summary and limitations, result.json lines 22–23](https://github.com/Schuture/physics-commons-solutions/blob/bd9a6655b6cf9950e1d1d3ad79672a7fe2e561ba/swarm/PC-010246/result.json#L22-L23). This is the submitter's summary of the proof audit. It refers to exchanges by number without recording those exchanges.

The supplied files and the pinned problem directory do not include the original discovery conversation or the full tool logs of the proof and audit. The query list and numerical output document only fragments of that work. They cannot establish the sequence in which the argument was found. The [review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/7807#issuecomment-8078568180) remains partly open. The missing evidence is a redacted excerpt showing discovery and audit of the original proof, including the exchanges numbered 39, 45, 47 and 48 if available.

## Recorded work on the revision

These are excerpts of actual tool use, with shell inputs, outputs, start times in UTC and shell exit statuses. They begin with the posted proof in hand. The two links identify fixed copies distributed with this revision. The filenames contain the first 16 hex digits of the SHA-256 digests in the [manifest](records/SHA256SUMS).

### [Part 1. Radius, arithmetic, entropy and pressure](records/revision-f3bda6fa27a3c1b2.txt)

| UTC on 2026-12-26 | Lines | What the commands show |
| --- | --- | --- |
| 18:05–18:09 | 1–133 | The submitted numerical checks passed. A separate test at $q=2$ gives $0.11803399$ from the submitted quotient and $0.23606798$ from the actual distance. The same command tests both radii. The next edit repairs Steps 1–2. |
| 18:14–18:15 | 135–235 | Comparison with the source using intrinsic unstable distance and the change to the length estimate in Lemma 6. |
| 18:22–18:25 | 237–333 | Git tree check, periodic tests of the maximal inequality and the argument passing from convergence of lifts to strong positive recurrence. |
| 18:28–18:29 | 335–433 | Rational Fourier bounds and the test for a measurable transfer in Step 3. |

### [Part 2. Fixed grid, derivative estimates and final checks](records/revision-0f9d73c81646b8c9.txt)

| UTC on 2026-12-27 | Lines | What the commands show |
| --- | --- | --- |
| 00:34–00:35 | 1–81 | Starting from the [submitted derivative expansion](https://github.com/Schuture/physics-commons-solutions/blob/bd9a6655b6cf9950e1d1d3ad79672a7fe2e561ba/swarm/PC-010246/solution.md?plain=1#L234-L270), applying Cauchy directly to the derivative saves a factor of $r$. The grid test varies the Taylor order $r=L_g+k$. At $k=9$ the bound $1/16384$ misses the target $1/20000$. At $k=10$ it falls to $1/65536$. |
| 00:35–00:37 | 83–237 | The resulting edit to Lemmas 2 and 4 and Section 5, and exact tests of grid area, Taylor error and the count by last red depth. |
| 00:39–00:40 | 239–342 | Checking theorem locations and the hypothesis for an explicit ASIP rate. A line break and an integral symbol disrupted a literal search. The next command displays the passage. |
| 00:40–00:41 | 344–end | Tests in non-isometric linear charts, the first-intersection estimate for $\eta$, checks against the manuscript, and the final run with file digests. |

The excerpts omit account details, machine-specific paths, unrelated activity and some setup and editing commands. Relative names identify the inputs to the recorded commands. Each entry begins in the same base directory with numerical libraries limited to one thread. Some commands refer to intermediate files. Use [Section 8](solution.md#8-reproducible-checks-and-records) for the final check.

## Checking the records

The [four-file inventory](records/published-tree.json) can be compared with the [fixed Git tree](https://api.github.com/repos/Schuture/physics-commons-solutions/git/trees/960caee75ff27e129cb3d1575b89b426735dc500). It adds the public README to the three supplied files. The verifier also compares the manuscript and numerical script to the hashes recorded at the end of Part 2.

From the directory containing this document, run

```sh
python3 verify_records.py
```

To check the verbatim excerpts and the Git blob identifiers, also run `python3 verify_records.py --original DIRECTORY`, with `DIRECTORY` the folder containing the original files at the linked commit. These checks establish file integrity and the scope of the source snapshot. They do not authenticate any session beyond the material shown.
