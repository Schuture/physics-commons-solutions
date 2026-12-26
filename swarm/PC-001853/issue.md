# [PC-1853] Relative suppression of unfacilitated activity onset rates on cooling a 2D glass former

### Problem

[PC-1853 · Suppression of unfacilitated mobility changes on approaching the glass transition](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1853)

### Which open part does this address?

For previously inactive sites, we compare the rate of a new persistent displacement in the absence and presence of recent nearby activity. The rate ratio addresses local violations over a finite temperature range. The behaviour down to the operational glass temperature, loss of a continuing excitation and causal triggering by distant stress remain open.

### Earlier submissions this builds on

None.

### Result

In a 2D swap-prepared polydisperse soft-sphere liquid with 1,000 particles, the ratio of onset rates with and without a recently active neighbour rises from **1.51 ± 0.10 at T = 0.300** to **43.69 ± 7.24 at T = 0.095**. The primary indicator uses a persistent cage-relative displacement above 0.20, window 10, radius 2.5 and one prior slice. Errors are seed jackknife standard errors. The raw fraction of onsets without nearby activity rises from 0.020 to 0.794 as the fraction of previously inactive sites without a marked neighbour rises from 0.030 to 0.994. Inherent structures, bond breaking and coarse-grained cells give the same direction of change over intervals with usable counts.

A mark switches off if the next slice fails its own activity test, even when the earlier displacement persists. These data therefore leave the kinetics of excitation loss unresolved. At low temperatures the runs cover early relaxation only. The estimate at T = 0.085 has large uncertainty and the reference glass temperature is about 0.070.

### Claim

Partial result.

### Materials

[Solution and tables](solution.md) · [Code and reproduction](README.md) · [Per-slice probabilities](data/slice_diagnostics.csv)

### Sources used

- [Keys et al., Phys. Rev. X 1, 021013 (2011)](https://arxiv.org/abs/1107.3628)
- [Chacko et al., Phys. Rev. Lett. 127, 048002 (2021)](https://arxiv.org/abs/2103.01852)
- [Scalliet, Guiselin and Berthier, Phys. Rev. X 12, 041028 (2022)](https://arxiv.org/abs/2207.00491)
