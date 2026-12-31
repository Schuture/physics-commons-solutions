# [PC-14743] Solution: Approximate GWTC-5 bounds on the primordial fraction of detected black-hole binaries, using PE-prior-reweighted QMC summary posteriors, bridge sampling, and surrogate models

### Problem

[PC-14743 · Primordial contribution to stellar-mass binary black-hole detections](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14743)

### Which open part does this address?

Addresses the fraction of the detected catalog attributable to primordial binaries and its dependence on the assumed stellar and primordial populations. Whether such a population exists stays open; a firmer bound needs full event posteriors, calibrated injection campaigns, flexible stellar foregrounds including third-generation mergers, and better primordial spin and merger-rate models.

### Earlier submissions this builds on

None

### Result

For 257 GWTC-5.0 binary black holes, using summary-level GWOSC posteriors divided by the standard LVK parameter-estimation prior (uniform detector-frame component masses, uniform-in-comoving-volume and source-frame-time redshift prior, and isotropic uniform-magnitude spin prior up to a_max = 0.99), a semi-analytic selection function evaluated with a horizon-bounded 4D scrambled Sobol QMC pool (N_sel = 16,384), prior-consistent chi_eff QMC event reconstruction (N_s = 512), collapsed joint PBH+ABH MCMC with Meng–Wong optimal bridge sampling, and log-normal primordial mass functions (width 0.6), all four zero-spin core models disfavor a primordial population (-2.15 ≤ ln B ≤ -1.85; 95% upper limits on the detected primordial fraction 0.131–0.153 across PL+2P and remnant-linked pop1+2g, early two-body and halo-enhanced evolution), whereas accretion-spun-up primordial surrogates (cutoff redshift 15) are inconclusive and foreground-dependent: mildly positive on single-spin PL+2P (ln B = +0.99 early two-body, +0.83 halo-enhanced; 95% limits 0.141 / 0.177) and weakly negative/inconclusive on hierarchical pop1+2g (ln B = -0.18 / -0.04; 95% limits 0.187 / 0.141). Across four independent (event, selection, MCMC) random seeds on pop1+2g (early two-body), including seeds (42, 2026) and (5, 5), the Monte Carlo spread is reduced from 1.67/3.51 nats to 0.23/0.21 nats: zero-spin yields ln B = -2.24 to -2.01 (f_det,95 = 0.121–0.139) and accretion-spin yields ln B = -0.34 to -0.13 (f_det,95 = 0.135–0.187). Extreme parameter sweeps—narrow width 0.3 (ln B = +8.19 on PL+2P, +4.19 on pop1+2g) and strong accretion cutoff redshift 10 (ln B = +13.89 on PL+2P, collapsing to +0.79 on pop1+2g)—continue to diagnose astrophysical foreground misfit. Implied 95% f_PBH bounds (pop1+2g, zero-spin, width 0.6) span 3.4×10^-4 to 2.28×10^-3 (early two-body) and 2.7×10^-4 to 1.89×10^-3 (halo-enhanced) across peak masses 3–80 M_sun; QMC quadrature converges within 0.05 nats from N_s = 256 to 2,048, and all systematic sensitivities (PE prior, shape, boost, GW231123, GWTC6_ext, O1_O4a, and a_max = 1.00) are updated consistently across solution.md, README.md, and result.json.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- See solution.md
