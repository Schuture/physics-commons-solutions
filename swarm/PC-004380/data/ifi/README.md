# Paired interference data

Each of [mu.json](mu.json), [b.json](b.json) and [c.json](c.json) is a separate scrambled-Sobol run at the nominal separator $\epsilon = 10^{-4}$ using the corrected interference kernel in [code/qed_mc.cpp](../../code/qed_mc.cpp). Read `rts` in GeV, `m_f` as the simulated final-state fermion mass in GeV, and `eps` as the dimensionless soft-photon energy fraction. The three `counts` are proposals per randomization in the zero-, one- and multiple-resolved-photon strata, including rejected proposals.

Diagnostic runs (all excluded from the nominal budgets and ratios):
- [check_mu_small.json](check_mu_small.json): 8 smaller muon batches at $\epsilon = 10^{-4}$ checking point-count stability.
- `check_mu_epsK.json` ($K=3,5,6$), [check_b_eps3.json](check_b_eps3.json), [check_c_eps3.json](check_c_eps3.json): independent cutoff scans.
- [check_b_m_mu.json](check_b_m_mu.json) and [check_c_m_mu.json](check_c_m_mu.json): independent mass-independence checks lowering $m_b$ or $m_c$ to $m_\mu = 0.1056583755$ GeV with all other couplings and cuts unchanged.

Each batch contains its seed and an object `sums` keyed by selection (`S0_incl`, `S1_had_loose`, `S2_lep_med`, `S3_tight_bare`, `S3_tight_dress05`, `S4_hf_tag`, `S4b_hf_isoveto`, `V_0.99`). Each selection has three rows ordered by `schemes` (`CEEX2`, `CEEX2_noIFI`, `CEEX2_noFSR`). The columns are total weight and forward-minus-backward weight, in nb. The six rows of `cumulative_S4` are the same three schemes through the zero-photon stratum followed by all three through the one-photon stratum.

For a direct check of the nominal shifts with the Python standard library, run this from the top of the package:

```python
import json, math, statistics
from pathlib import Path

for f in ("mu", "b", "c"):
    run = json.loads(Path(f"data/ifi/{f}.json").read_text())
    for cut in ("S0_incl", "S4_hf_tag", "V_0.99"):
        shifts = []
        for batch in run["batches"]:
            (w, s), (w0, s0), _ = batch["sums"][cut]
            shifts.append(s / w - s0 / w0)
        print(f, cut, f"{statistics.mean(shifts)*1e4:+.2f} +- {statistics.stdev(shifts)/math.sqrt(len(shifts))*1e4:.2f} (1e-4)")
```

[replay.json](replay.json) records the regenerated pseudorandom events from `mc_conv.json` and `mc_main_batches.json` reduced to on/off moments (stratum, selection `S4`/`V_0.99`, hemisphere `B`/`F`, and sums `on, off, on2, off2, on*off`) using the 20/50/30 allocation. Its paired, stratified variance formula is in [Section 3.2](../../solution.md). See [ifi_summary.json](../ifi_summary.json) for the processed audit and [verify_review.py](../../code/verify_review.py) for the independent reconstruction.
