## 2026-12-26 18:14 UTC

Copied the posted folder, read both requests and traced the cutoff and uncertainty calculations. Recomputed the 23-point scan from the supplied BK grid. The old 40 rad coefficient range grew from 3.12–5.07 to 3.90–16.38 when the upper momentum limit changed from 25 to 200 GeV. Extending only the integration interval with the old 30 GeV interpolation table would have cut off the tail. I instead recomputed the Hankel transform to 420 GeV and used a finite reference angle. For 0.5 rad the maximum 25-to-200 GeV change was 0.190%. The proposed 1.3 rad reference was stable against the cutoff but gave large finite-angle corrections in some cases.

The format checker returned `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`. This checks the presence and syntax of the drafts only. A fresh BK solve and independent octet samples are running. Next are paired Monte Carlo errors for the response to halving the nuclear initial condition, comparisons within the octet model and replacement of the earlier precision projections.

## Segment 2, 2026-12-26 19:33 EST

All 23 finite-angle calculations were repeated with a fresh BK solution. Its ten original arrays were unchanged. A second integration method gave a maximum half-height residual of 3.93e-6 or less in 36 checks. The 89 and nominal 140 GeV samples were saved and have passed independent scalar checks of each band, paired errors and slopes. The inclusive and cut shifts at 140 GeV are 0.01701 ± 0.00081 and 0.01489 ± 0.00146. The analysis now counts and excludes failed hadronizations from both profiles. The 89 GeV run had 23, 5 and 4 such events out of 60,000 attempts per sample.

The format checker still reports `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`. An interrupted supplementary run left partial results. Batch checkpoints now allow resumption. The remaining work is to finish the historical block replay, the two Lund settings and auxiliary points, then verify the combined tables, figures and documentation in a clean copy.

## Segment 2, 2026-12-26 20:17 EST

The two archived 10,000-event comparisons were replayed in their original order. Conditional errors on the facility shifts are 0.00688 inclusive and 0.00976 for the individual-energy cut. Those runs reused hard samples, so their errors do not replace the new independent-pool errors. The old topology switch and both precision forecasts are withdrawn. The standalone historical audit reproduces the withdrawn columns for comparison.

All 11 new ensembles are saved. The single-core runs used 30 batches at the nominal point, 12 at the 89 GeV benchmark, eight per Lund variation and six per supplementary point. Longer generator invocations were interrupted, so generation resumed from completed triplets with unchanged seeds. Smaller auxiliary ensembles kept the whole kinematic scan feasible. The 100 triplets account for 2,190,000 attempts and 32 rejected hadronizations. The softer Lund setting shifts the nominal cut ratio by +0.0215 ± 0.0035. This is a specific model comparison with no probability attached.

The best format-check output remains `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`. The independent checks passed on the 23-point angular scan and all paired MC estimates. Removing all singlet records left the analysis unchanged. Starting from the supplied grid and batches in a separate copy reproduced all five generated numerical and graphical outputs byte for byte. The first nominal event triplet also regenerated exactly. The remaining physical question requires external constraints on the fragmentation model, radiation and detector effects. No further precision forecast is attempted.
