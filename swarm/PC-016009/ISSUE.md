# [PC-16009] Solution: In a tuned cGENIE setup, both abrupt and gradual 4×CO2 SRM withdrawal collapse the AMOC to a persistent weak state, matching an unmodified 4×CO2 step

### Problem

[PC-16009 · Can rapid solar radiation modification withdrawal induce Atlantic overturning collapse?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-16009)

### Which open part does this address?

Addresses whether abrupt SRM withdrawal induces persistent rather than transient AMOC weakening (verified across both `nyear=96` and extended 2,600-yr `nyear=192` half-timestep integrations), and compares it with an SRM-maintained control (1,600 yr), a gradual 500-yr SRM phase-out, an unmodified 4×CO2 step, and slow-ramp/equilibrium 2×CO2 runs from the tuned 278 ppm state. It remains open whether withdrawal can trigger rate-induced collapse at forcing levels that a genuinely stationary strong circulation tracks under slower change.

### Earlier submissions this builds on

None

### Result

In the cGENIE (`derpycode/cgenie.muffin`, commit `41e7e3d0cf194c76eb06b51cf2e1c1ef34bbf3de`, `worbe2`) intermediate-complexity model with freshwater-flux scaling tuned to `0.65`, maintaining solar dimming at 1112 ppm CO2 (`S = 1322.3 W/m²`) sustains a strong AMOC through 1,600 years (`12.46 Sv` at yr 400 to `12.15 Sv` at yr 1,600, `Atl_min = -2.09 Sv`), whereas abruptly ending dimming (`S: 1322.3 -> 1368.0 W/m²`) collapses the AMOC to a persistent, deep-reversed weak state (`2.70 Sv`, `Atl_min = -9.38 Sv`, `T_NH − T_SH = -1.375 °C` at yr 1,200). A matched unmodified 278 to 1112 ppm CO2 step (`3.85 Sv` vs `3.78 Sv` at yr 800) and a gradual 500-yr solar phase-out (`2.84 Sv`, `Atl_min = -9.26 Sv` at yr 1,400) collapse to the same weak attractor; slow-ramp (`+0.348 ppm/yr` over 800 yr + 1,000 yr hold) and constant 556 ppm runs from the yr-4,000 tuned 278 ppm state likewise collapse (`3.79` and `3.75 Sv`, `Atl_min = -8.44/-8.45 Sv`), while the unforced 278 ppm control drifts slowly to `9.68 Sv` by yr 5,600 (so no static fold strictly between 278 and 556 ppm is claimed). Extending the half-timestep (`nyear=192`) abrupt termination run to 2,600 years confirms persistent deep-reversed collapse (peaking at `9.295 Sv` at yr 230 and settling at `5.34 Sv`, `Atl_min = -7.91 Sv`, `T_NH − T_SH = -1.374 °C`), with diagnostics tracing the higher weak-state level to a `-0.024` to `-0.031 Sv` Atlantic freshwater-flux shift from `surflux.F:723`'s `1/nyear` instantaneous rainout cadence rather than atmospheric integration error.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- See solution.md
