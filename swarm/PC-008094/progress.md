# PC-008094 revision log

## 2026-12-26, 18:08 UTC

- Read the platform record, requests and original files. Reproduced the original numerical JSON byte for byte. Both the mixing code and the shell calculation had held the residual field at fixed unevolved charges.
- Added shared running, a separate gluon coefficient, the benchmark-specific Higgs angles, and both medium prescriptions. The B3 vacuum, peak with fixed ALP, peak with both in medium, and conservative ratios are 1.063, 1.079, 0.749 and 1.256. Added the published shift-breaking luminosity rescaling and drafted the issue text and reply.
- Best format check so far was `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`. It checks only file structure.
- The earlier inference from derivative emission alone fails once the residual coupling and the additional channel are accounted for. The two luminosity normalizations differ, so adding their numerical ratios would be unjustified.
- Next steps are to finish the revised solution and claim, compare the full rerun with the baseline, and check the numerical results with an independent implementation.
