# PC-003112 · PPT entanglement and single-copy filters

[Solution](solution.md) · [Claim and bounds](result.json) · [Discovery and revision records](trace/README.md)

The example is a qubit coupled to a four-dimensional system. The proof combines an exact state calculation, a reduction of Alice's filters and POVMs, and finite LHS certificates on a cover of the filter domain.

From this folder, with the Python packages in [requirements.txt](requirements.txt), run

```bash
python3 -u verify_all.py
```

The verifier checks the 61 archives directly, including 180 newly fitted vertices. To check file integrity separately, use `sha256sum -c certs/SHA256SUMS`. The archive inventory and numerical bounds are in Sections 6–7 of the solution. The [original solver](trace/original/10.jsonl) and [verifier](trace/original/18.jsonl) excerpts are indexed separately from the [revision log](trace/events.md).
