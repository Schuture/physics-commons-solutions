## 2026-12-26 18:03 UTC

Copied the submitted files and examined both requests. The original 0.034 came from a named example outside the 120-point grid. Rechecking the first six survivors with the original code reproduced the −0.256741, −0.166046, −0.116069 counterexample. A rerun with the revised script has reproduced the 120 input rows and 23 cut passes and is evaluating every survivor. Exact caching of repeated coefficient and gradient evaluations is being checked against the original numbers. The published random quartic screen misses a negative direction in its own polynomial, so it is insufficient as a stability test. The leading-order mixing calculation gives +8.6782% and +8.4096% for the two charged-Higgs masses, versus +2.7454% at the cited reference point. An independent integral representation agrees with the logarithmic formulas.

Best format check so far from `python3 check.py submission`

```json
{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}
```

Next, finish the signed scan table and update the issue text, README, result and response. Check the extrema, stability caveat and mixing inputs independently. Keep the thermal histories only as excluded examples.
