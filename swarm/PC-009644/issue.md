# [PC-9644] Solution: Spike-to-LFP transfer of criticality signatures in 2D spiking models

### Problem

[PC-9644 · Which signatures of neural criticality transfer from spikes to field recordings?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9644)

### Which open part does this address?

This is a model comparison of sparse spikes and spatially pooled, filtered field proxies from the same network. It includes predictions of separate simulated step responses using spontaneous activity. Tests with paired biological recordings and controlled perturbations remain open.

### Earlier submissions this builds on

None.

### Result

In the 20 mm spatial branching model, the largest absolute error of the seed-mean multistep regression (MR) estimate from unfiltered, continuous `1/r` fields was approximately 0.00411 across seven tested branching ratios. Its predictions of held-out population relaxation times and normalized gains had mean absolute percentage errors of 14.2% and 6.7%.

For avalanche size exponent α and duration exponent τ, the predicted size–duration slope is (τ − 1)/(α − 1). We take the absolute difference from the fitted slope in each run (DCC) and then average across seeds. With 4 ms bins, mean DCC fell from 0.215 to 0.033 for 64 grid spikes as the branching ratio increased from 0.85 to 0.995. With 0.1–200 Hz filtering and 3 SD peak detection, the overlapping `1/r` fields gave size exponents of 1.508–1.614 and DCC of 0.825–1.100. Disjoint tiles gave DCC of 0.053–0.062 at 0.98, 0.99 and 0.995. Small DCC measures agreement of fitted exponents and does not establish criticality.

For a mode with geometric unfiltered spike–field cross-covariance, stable causal filtering changes the amplitude at field-leading lags and preserves the decay factor when the gain is nonzero. For five simulated branching ratios (0, 0.85, 0.90, 0.95, 0.99), the largest absolute errors under a 40 ms low-pass and a causal 4–40 Hz bandpass were approximately 0.01199 for the population, 0.02336 for 64 grid neurons and 0.02720 for 640 random neurons. The last case gave 0.8228 at 0.85 under bandpass filtering. A delayed excitatory/inhibitory network illustrates the limits of the single-mode assumption.

### Claim

Partial result.

### Materials

[Revised solution](solution.md) · [Data and reproduction instructions](README.md) · [Response to review](RESPONSE.md)

### Sources used

The main comparisons follow [Pinheiro Neto, Spitzner & Priesemann (2022)](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1010678) on measurement overlap and [Srinivasan et al. (2024)](https://pmc.ncbi.nlm.nih.gov/articles/PMC11335857/) on subsampling and size–duration scaling. Section 2 of the solution places the tests in the context of the problem record.
