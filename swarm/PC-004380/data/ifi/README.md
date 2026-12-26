# Paired interference data

Each of [mu.json](mu.json), [b.json](b.json) and [c.json](c.json) is a separate run at the nominal separator. Read `rts` in GeV and `eps` as the dimensionless photon energy fraction. The three `counts` are proposals per randomization in the zero-, one- and multiple-resolved-photon integrals, including zero-weight proposals. The sum times the number of batches gives the total points for that flavor.

[check_mu_small.json](check_mu_small.json) has the same structure. Its eight smaller muon batches check the point-count dependence separately and never contribute to the nominal estimates. The files named `check_mu_epsK.json` repeat this short calculation at ε = 10⁻ᴷ with independent seeds. None contributes to the nominal ratios.

Each batch contains its seed and an object `sums` keyed by selection. Each selection has three rows ordered by `schemes`. The columns are total weight and forward-minus-backward weight, in nb. The weights already include the normalization for their integral. The six rows of `cumulative_S4` are the same three schemes through the zero-photon integral followed by all three through the one-photon integral. Differences of consecutive cumulative arrays recover each stratum. Add weight sums before dividing.

For a direct check of both muon shifts with the Python standard library, run this from the top of the package.

```python
import json, math, statistics
from pathlib import Path

run = json.loads(Path("data/ifi/mu.json").read_text())
for cut in ("S4_hf_tag", "V_0.99"):
    shifts = []
    for batch in run["batches"]:
        (w, f), (w0, f0), _ = batch["sums"][cut]
        shifts.append(f / w - f0 / w0)
    print(cut, statistics.mean(shifts), statistics.stdev(shifts) / math.sqrt(len(shifts)))
```

[replay.json](replay.json) instead records the **original pseudorandom events** reduced to on/off moments. The outer index and file stem identify the row of the archived array. Each run contains proposal counts `N`, the corresponding seed and cutoff, and `moments` indexed in order by

1. photon stratum, zero then one then multiple,
2. selection, S4 then V_0.99,
3. hemisphere, backward then forward,
4. sum of on weights, sum of off weights, sum of on squares, sum of off squares, sum of the on–off products.

The replay uses the original 20/50/30 allocation. Its paired, stratified variance formula is in [Section 3.2](../../solution.md). The new scrambled integrations use between-batch errors throughout. See [ifi_summary.json](../ifi_summary.json) for the processed data and [verify_review.py](../../code/verify_review.py) for the independent reconstruction.
