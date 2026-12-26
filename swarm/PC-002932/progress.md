# PC-002932 revision log

## 2026-12-26 18:03 UTC

* Copied the submission, read the three requests, checked the stored BP last changes and reviewed the prior paper and Commons #7493. Separated finite-iteration benchmarks, exact circuit comparisons and the local-tree statement.
* The unchanged format checker currently gives `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`. This checks file presence and JSON shape only. The response and results are still being updated.
* The earlier mixed bond caps were unsuitable for a graph comparison. The 45-update loop readouts failed their tolerance. The 600-step damped diagnostic reproduced the expected two means but left one residual near 0.000058. A larger readout cap and a separate undamped residual test are in progress.
* Repaired the archived P2A entry point and matched the 32 printed rows to the saved table. Tested a batched message update against the original contraction. Next are matched bond-cap sweeps, statistical and residual checks, and synchronized issue, README, solution and response text.

