# [PC-3234] Tests of a scaled α-loss peak in public Roskilde spectra

### Problem

[PC-3234 · Existence and temperature regime of an underlying universal linear-response spectrum in supercooled liquids](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3234)

### Which open part does this address?

Which **measured** peaks and flanks resemble a given shape, and at what sampled temperatures? The data include dielectric, shear, bulk and high-pressure dielectric responses. Separating self and cross correlations dynamically and extending the comparison to light scattering, ionic liquids and inorganic network liquids remain open here.

### Result

In 12 DC704 dielectric scans spanning the full interval from 0.8 decade below the peak to 1.5 decades above it at frequencies up to 100 kHz, the fitted generalized-gamma parameter β averages 0.5290 (sample SD 0.0047). These scans cover 215.4–231.6 K and log₁₀(νₘₐₓ/Hz) from −1.15 to 3.39. Coverage determines the upper endpoint. The higher-temperature fits are sensitive to the frequency cutoff, leaving the liquid's behavior unresolved.

Of 991 survey records, 535 pass quality control. Allowing fitted offsets in frequency and amplitude, a fixed GG(2, 0.5) shape meets a per-entry median log₁₀ RMSE tolerance of 0.025 for 9/27 ambient dielectric entries excluding monoalcohols before rounding and 0/8 hydrogen-bonded or monoalcohol shear-modulus entries excluding mixtures. The earlier 10/27 included one borderline entry after rounding. Requiring full coverage at or below 100 kHz gives 8/27 dielectric entries. DC704, DC705 and triphenylethylene meet that tolerance throughout their retained temperature series. Using only measured peak normalization gives 4/27 by the median criterion. Glycerol and 1,2,6-hexanetriol generally have larger fitted β on warming.

### Relation to prior work

[Nielsen et al. (2009), Fig. 6 and §V.B](https://arxiv.org/pdf/0811.1116#page=19) already identified DC704's nearly constant minimum slope near −1/2 and a general tendency toward −1/2 on cooling. The added comparisons quantify peak-and-flank fit errors, absolute frequency coverage and the dependence on response representation.

### Claim

Partial result. See the [solution](solution.md), [data sources](SOURCES.md) and [reproduction instructions](README.md).
