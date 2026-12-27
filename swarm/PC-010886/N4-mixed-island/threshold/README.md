# Two weaker scalar assumptions

**Computer-assisted (certified).** In each variant the only nonidentity scalar dimensions *strictly below* a threshold $G$ are one odd and one even dimension, both present. Additional primaries of either charge are allowed at every dimension from $G$ upward. The spinning assumptions are unchanged. See §14 of [the proof](../NOTES.md) for the precise input boxes, conclusions and multiplicity argument.

## Checking the proofs

Run from the parent directory with Python and python-flint. No numerical solver or data from the order-49 refinement are needed.

```sh
python3 threshold/enclose.py --ope --workers 8
python3 threshold/enclose.py --lower --ope --workers 8
python3 threshold/audit_gap.py
python3 threshold/audit_gap.py --lower
```

The first command is for $G=29/10$, the second for $G=11/4$. Each is a standalone proof. The optional `--ope` includes the four individual OPE inequalities. The ratio scan, the coverage without the scan and the two proofs about multiplicities always run. All records are checked against the relevant box, with units of $10^{-9}$ as in the main verifier.

| Object | $G=29/10$ | $G=11/4$ |
|---|---|---|
| Dimension bounds and ratio | `enclose.py` | `lower_bounds.py` |
| Exclusion rows including wedges | `gap.jsonl` | `lower.jsonl` |
| Magnitudes | `threshold-magnitudes.jsonl` | `lower-magnitudes.jsonl` |
| Additional rows for multiplicities | `extra.jsonl` | `lower-extra.jsonl` |

**Proved.** The change to the scalar table is a translation of an exact polynomial identity. The two variables $s,e$ of the light terms are untouched. Cells below the scalar unitarity bound are never needed. No restriction is put on multiplicities from $G$ upward. In particular, a scalar at the threshold has to pass the regular sign tests. File `multiple.py` implements the two additional crossing tests and the inequalities used to prove simplicity of the two light dimensions.

**Computer-assisted (certified), checks.** The last two commands above check the scalar translation by reconstructing finite moments independently at $G$, $3$ and $13/3$. They use both mixed orderings and the equal-dimension block. They are supplementary point checks. The continuum proof is the polynomial one in `enclose.py`. See also [search documentation](../search/README.md) for rebuilding the numerical proposals.

**Computer-assisted (certified), additional finite tests.** Run `python3 audit_points.py --variants --workers 2` from the parent directory to test every one of the 405 dimension, ratio and magnitude rows using the physical normalization and a separate block calculation. See §7 and `logs/points-variants.log`.
