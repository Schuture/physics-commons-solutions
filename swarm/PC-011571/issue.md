# [PC-011571] Finite-band exponents for weighted harmonic spectra in unpinned 2D IPL-10 glasses

### Problem

[Low-frequency exponent of strongly mixed quasi-localized vibrations in two-dimensional glasses](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11571)

### Which open part does this address?

We compare ways of assigning local weight to the original mixed harmonic modes at fixed density and finite size. Whether a low-frequency power law exists, its exponent and any preparation dependence remain open when system size tends to infinity at fixed density and preparation before frequency tends to zero.

### Earlier submissions this builds on

None.

### Result

In the original ensembles of 80, 64 and 40 unpinned IPL-10 glasses at density 1 and N = 4000, the fitted density exponents on [ω_T1, 0.60] span **1.77–2.29, 2.10–2.54 and 2.53–2.87** at preparation temperatures T_p = 0.50, 0.14 and 0.08, respectively. Each range shows the spread across the cage-relative, plane-wave complement and raw dipole weights on the same modes. Each filter’s point estimate increases as T_p decreases. The 95% configuration-bootstrap intervals overlap at the two lower temperatures for every filter. Approximate 95% intervals for the 0.08 minus 0.14 differences all include zero.

A smaller check using the first 20 seeds per preparation gives 0.08 minus 0.14 contrasts of +1.26, +1.17 and +1.42, with resampled intervals above zero. For 0.14 minus 0.50, it gives −0.07, −0.01 and −0.05, with all three intervals including zero. The ordering is sensitive to sample selection. The rerun uses the original seed sequences.

**Continuum Debye subtraction gives the opposite ordering on the same original samples**, 3.62, 2.86 and 1.56. These estimates come from slopes of log cumulative excess against log frequency, minus one, on a broader grid. They depend on which positive residuals enter the fit. Wang, Szamel and Flenner found a roughly quadratic total excess up to about the boson peak across stabilities with a changing amplitude. The excess can contain acoustic corrections, and each filter can pass different amounts of local motion and sound.

The fitted bond eigenvalue density indices α = 3.203, 3.326 and 4.249 use lower cuts 0.624545, 0.564455 and 0.365670. For the same 20 regenerated minima per temperature, the associated normalized displacement responses have median Rayleigh frequencies 0.542, 0.588 and 0.953. At the coldest preparation 382 of 401 responses lie above 0.60. The indices describe different frequency distributions and are not estimates of a common local frequency exponent.

The comparisons establish neither a monotonic stability dependence nor a low-frequency exponent for the local component.

### Claim

Partial result.

### Materials

See `solution.md` for the estimates, uncertainties, frequency check and reproduction instructions.

### Key sources

- Wang, Szamel and Flenner, [Phys. Rev. Lett. 127, 248001 (2021)](https://doi.org/10.1103/PhysRevLett.127.248001), [arXiv:2107.01505](https://arxiv.org/abs/2107.01505) and [Erratum, Phys. Rev. Lett. 129, 019901 (2022)](https://doi.org/10.1103/PhysRevLett.129.019901).
- Giannini, Richard, Manning and Lerner, [Phys. Rev. E 104, 044905 (2021)](https://arxiv.org/abs/2106.16231).
