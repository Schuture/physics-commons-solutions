# [PC-011975] Masking and false attribution after GR-only extraction in short LISA simulations

### Problem

[Can a GR-only LISA global fit precede unbiased a-posteriori tests of general relativity?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11975)

### Which open part does this address?

We compare subtraction of a fitted GR neighbour with refitting the correlated sources, and separately test the effect of retaining a GR-only noise estimate. These are fixed catalogs of loud, overlapping binaries with analytic aligned-spin waveforms and a TDI-1.5 response. Population-level calibration for realistic LISA global fits remains open.

### Earlier submissions this builds on

None.

### Result

In a five-day three-binary cluster, the linear masking ratio for a ringdown-frequency shift is 0.514. In the corresponding two-binary example at 50 s separation it is 0.746 despite a normalized waveform overlap of −0.012. At the three sampled separations of 500, 5,000 and 50,000 s, the five individual ratios round to at least 0.983. These local ratios screen for masking. They do not establish coverage.

Injecting an 8σ ringdown shift on #1 and testing the GR neighbour #2 gives 13/40 (32.5%) flags above $|z|=3$ after best-fit subtraction and 35/40 (87.5%) when refitting all ordinary parameters but allowing a deviation only on #2. These are conditional misattributions in the same 40 noise draws.

In a separate two-binary experiment, both sources are refit on the original data. For a 30σ −1PN injection, fixing a GR-only noise spectrum with 12 spline coefficients gives local significances of 21.04, 25.31 and 26.13 for 2, 5 and 10 days, compared with 29.41, 29.95 and 28.91 when refitting the noise too. The reduction mainly reflects wider errors. The centres differ by 0.05, 0.17 and 0.25 fixed-spectrum widths, respectively. The two-day 50σ ringdown example changes from 49.34 to 37.32. These single draws are consistent with spectral reweighting. They cannot measure systematic bias.

### Claim

Partial result. Calibration with uncertain source counts, realistic population draws, waveform errors and mission-length nonstationary data remains open.

### Materials

[Full analysis](solution.md), [code and reproduction instructions](README.md), [review response](RESPONSE.md) and [machine-readable result](result.json).

### Sources

[Berti et al., Black hole spectroscopy](https://arxiv.org/abs/2505.23895) and [Duque and Gair, Deglobalising the fit](https://arxiv.org/abs/2610.27069).
