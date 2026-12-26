# PC-001853 · Relative suppression of unfacilitated activity onset rates on cooling a 2D glass former

### Problem

[Suppression of unfacilitated mobility changes on approaching the glass transition](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1853)

### Which open part does this address?

How does the rate of a new persistent displacement at a previously inactive site depend on recent nearby activity as the liquid cools? The comparison is local and conditional. A site with no detected active neighbour may still experience stress from a distant event.

### Result

In a swap-prepared 2D polydisperse soft-sphere liquid, the ratio of onset rates with and without prior nearby activity rises from **1.51 ± 0.10 at T = 0.300** to **43.69 ± 7.24 at T = 0.095**. The primary indicator uses cage-relative displacement above 0.20, a slice of length 10, radius 2.5, and one preceding slice at N = 1000. Errors are leave-one-seed-out jackknife standard errors. Inherent-structure displacements, scaled bond breaking and coarse-grained cells also show increases over the ranges with usable counts.

The measured fraction of onsets with no detected active neighbour rises from 0.020 to 0.794 over the same interval. Such sites account for an increasing share of the opportunities for onset. Each slice tests motion afresh. A switch-off means the activity criterion was not met again. Whether loss of a persistent excitation is constrained remains open.

### Claim

**Partial result.** The lowest temperatures sample early relaxation. The estimate at T = 0.085 is too uncertain to extend the conclusion. The trend down to the reference glass temperature near 0.070 and the causal contribution of distant stress remain open.

### Materials

- [Revised platform post](issue.md) and [solution, methods and limitations](solution.md)
- [Original rate table](data/main_rates.csv) and [switch-off probabilities and count mask](data/slice_diagnostics.csv)
- [Direct counts for selected seeds](data/seed_counts.csv) and [run schedule](protocol.csv)
- [Response to review](RESPONSE.md) and [verification report](report.md)

### Reproduce the revision

Run from this folder. The first three commands use only Python 3's standard library.

```bash
python3 audit_rates.py
python3 seed_check.py
python3 verify_tables.py
bash run_all.sh --fixture
```

The first command checks every saved switch-off probability and the row selection. The second checks counts, rates and jackknife errors for the directly rerun subset. The third compares every displayed table with its source data. The last compiles the C++17 analyzer and tests a trajectory with three permanent steps. [Section 6](solution.md#6-reproduction) gives the figure, fit and molecular dynamics commands.

The optional `bash run_all.sh --quick` is a smoke test with one shortened run per temperature. Its output can contain `nan` for single-seed errors or zero denominators. Its counts are separate from the reported measurements.

### Reading the data

The archival name `R_plus` denotes the onset-rate ratio. `R_minus` denotes the ratio of **switch-off probabilities**. In the unfiltered files, `b_*` counts onsets and `d_*` counts mark switch-offs. Suffixes `unf` and `fac` mean without and with nearby activity, respectively. The count mask `keep` in `slice_diagnostics.csv` applies only to the switch-off ratio. Its range over the 129 rows with at least 10 switches in each class is 0.7669–1.3756. Blank probabilities have no exposure or no unique class split. Full details and the denominator correction are in [§4](solution.md#4-switch-off-diagnostic).
