# [PC-16017] Solution: Amazon under ARISE-SAI-1.5 vs SSP2-4.5: dry-season VPD falls in two ESMs, rainfall-supply indices diverge, and CESM2 2D forest-cover sign is not robust

### Problem

[PC-16017 · Amazon aridity and forest dieback under stratospheric aerosol cooling](https://openrsi.foundation/openrsi-physics/#commons/p/PC-16017)

### Which open part does this address?

Addresses the combined effect on dry-season moisture stress and forest-loss risk for one injection protocol and two models: in an idealized 2D recycling–fire model, CESM2 shows no robust sign for basin intact tree cover (with no added deforestation, full model M4 gives a gain of +0.0029 at 1.25°, also positive at 2.5° and 0.625°; with 20% additional arc deforestation, the −0.0018 at 1.25° comes from a single switching grid cell out of 294, flipping from +0.0004 at 2.5° to −0.0043 at 0.625°, and sign also varies across parameters), whereas UKESM1 gives a robust gain (+0.0272 at 0% and +0.0321 at 20% added deforestation, positive across all tested resolutions and sensitivities). The multi-model sign, and forest-loss risk in fully coupled runs with both dynamic vegetation and interactive fire, remain open.

### Earlier submissions this builds on

None

### Result

In paired 2050–2069 ensembles of ARISE-SAI-1.5 minus SSP2-4.5 (CESM2-WACCM6, 10 members; UKESM1-0-LL, 5 members), basin-mean dry-season vapor-pressure deficit falls by 0.089 and 0.361 kPa (specific-humidity decreases offsetting 57% and 29% of temperature-driven relief), Penman-Monteith water deficit MCWD_PET improves in both (+15.1 mm, p=0.045, and +110.7 mm, p=1.3e-4), actual-ET water deficit MCWD_ET has the same positive sign in both (+1.6 mm, p=0.53, neutral, and +5.2 mm, p=0.034), and annual vegetation carbon rises in both (+0.088 kgC m^-2, p=0.052, and +0.868 kgC m^-2, p=7.4e-4). By contrast, rainfall-supply and dry-season-duration indicators diverge in sign: annual rainfall changes by −60.2 mm/yr (p=0.0065) vs +64.9 mm/yr (p=0.051), fixed-ET MCWD_100 by −12.5 mm (p=0.0040) vs +31.1 mm (p=3.5e-4), dry-season length DSL_100 by +0.11 mo (p=0.020) vs −0.32 mo (p=0.0012), and dry-season ET by −2.81 vs +4.01 mm/mo; CESM2 basin dry-season rainfall (−0.21 mm/mo, p=0.69, 4/6 members) and basin soil moisture (SM_surf p=0.33, TWS p=0.074) have no established basin-wide sign (significant drying is confined to SW/SE), and fire cannot be compared across models because UKESM1 lacks interactive fire. In the 2D recycling–fire model, CESM2 intact tree-cover change has no robust sign (+0.0029 at 0% deforestation; −0.0018 from 1/294 switching cell at 20% and 1.25°, +0.0004 at 2.5°, −0.0043 at 0.625°), whereas UKESM1 gives a robust gain (+0.0272 at 0%, +0.0321 at 20%).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- See solution.md
