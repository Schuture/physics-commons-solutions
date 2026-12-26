# [PC-2131] Mean-interval binning can give effective exponents near (3/2, 2) in a noisy single channel

### Problem

[PC-2131 · Threshold and bin-width bias in measured neuronal avalanche exponents](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2131)

### Which open part does this address?

In a stationary subcritical branching population with immigration, how do cutoff, bin width and drive affect the size and duration measured from one filtered, noisy recording? The [solution](solution.md) identifies local regions where binning at the mean observed inter-event interval (IEI) gives repeatable effective marginal exponents, and cases where counting one peak per excursion strongly changes both slopes relative to true immigrant lineages.

### Result

At m = 0.9998, h = 0.5, filter time 5, noise ratio 1.3 and standardized cutoff 2.85, the mean size and duration slopes from S ≥ 3 and D ≥ 2 are 1.628 and 2.044 on the five reviewer records, and 1.628 and 2.048 on five fresh records. All ten are within 10% of both targets at each of five tested widths between 0.9 and 1.1 IEIs. With the original additional KS and conditional-slope requirements, 4/5 reviewer records and 5/5 fresh records pass at one rounded IEI. Only one passes at all five widths. Restricting the size fit to 3–50 changes the fresh mean to 1.717 at one IEI.

A separate check at m = 0.9995 and noise ratio 1.3, spanning three drives, gives 14/15 records within both marginal targets across seven cutoffs and five widths. This holds on the same records with and without upper limits of 50 peaks and 30 bins. At m = 0.999 and noise ratio 1.5 the stability of short-window estimates depends strongly on drive and cutoff. The in-sample screen calibrated on six true lineages, with both KS distances below 0.10, admits 6/6 lineages, 4/5 raw-spike controls and 2/143 original core rows.

For fixed integer width w in samples, D ≤ S ≤ floor((wD + 1)/2). The measured conditional mean size therefore has asymptotic log-growth exponent one along unbounded duration support. The finite-range estimates are compatible with this constraint.

For comparison, the uncollapsed critical excursions below unit normalized drive have the known ABBM exponents [reviewed by Colaiori](https://arxiv.org/abs/0902.3173). The discrete derivation and the comparison with counting excursion maxima are given separately.

### Claim

Partial result. The full observed joint law and the joint limit of changing width and branching ratio remain open here. See [result.json](result.json), [derivations and sources](DERIVATIONS.md) and [data and reproduction guide](data/README.md).
