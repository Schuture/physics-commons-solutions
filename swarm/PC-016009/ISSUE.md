# [PC-16009] Solution: In a tuned cGENIE setup, tested abrupt and gradual 4×CO2 SRM withdrawal paths induce persistent AMOC weakening similar to an unmodified 4×CO2 step

### Problem

[PC-16009 · Can rapid solar radiation modification withdrawal induce Atlantic overturning collapse?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-16009)

### Which open part does this address?

Addresses whether abrupt SRM withdrawal induces persistent rather than transient AMOC weakening along tested paths (verified across both `nyear=96` and extended 2,600-yr `nyear=192` half-timestep integrations), and compares it with an SRM-maintained control (1,600 yr), a gradual 500-yr SRM phase-out, an unmodified 4×CO2 step, and slow-ramp and constant-556 ppm 2×CO2 runs started from the drifting yr-4,000 278 ppm control. It remains open whether a strong branch exists at 2× or 4× CO2, whether the weak endpoints share a single attractor, and whether withdrawal can trigger rate-induced collapse at forcing levels that a genuinely stationary strong circulation tracks under slower change.

### Earlier submissions this builds on

None

### Result

In the cGENIE (`derpycode/cgenie.muffin`, commit `41e7e3d0cf194c76eb06b51cf2e1c1ef34bbf3de`, `worbe2`) intermediate-complexity model with freshwater-flux scaling tuned to `0.65`, maintaining solar dimming at 1112 ppm CO2 (`S = 1322.3 W/m²`) sustains a strong AMOC through 1,600 years (`12.46 Sv` at yr 400 to `12.15 Sv` at yr 1,600, `Atl_min = -2.09 Sv`), whereas abruptly ending dimming (`S: 1322.3 -> 1368.0 W/m²`) induces persistent, deep-reversed AMOC weakening along the tested path (`2.70 Sv`, `Atl_min = -9.38 Sv`, `T_NH − T_SH = -1.375 °C` at yr 1,200, final-decade drift `-0.014 Sv/decade`). A matched unmodified 278 to 1112 ppm CO2 step (`3.85 Sv` vs `3.77 Sv` at yr 800, drift `-0.050 Sv/decade`) and a gradual 500-yr solar phase-out (`2.84 Sv`, `Atl_min = -9.26 Sv` at yr 1,400, drift `-0.018 Sv/decade`) likewise weaken persistently to similar deep-reversed weak endpoints; slow-ramp (`+0.348 ppm/yr` over 800 yr + 1,000 yr hold) and constant 556 ppm runs started from the drifting yr-4,000 278 ppm control also weaken persistently to similar weak endpoints (`3.79` and `3.75 Sv`, `Atl_min = -8.44/-8.45 Sv`, drift `-0.015 Sv/decade`), while the unforced 278 ppm control drifts slowly to `9.68 Sv` by yr 5,600. Because the 2×CO2 runs start from a drifting control (and the 4×CO2 runs descend from its yr-600 state) and no stability analysis was performed, these results are restricted to persistent weakening along the tested paths and do not establish a shared weak attractor, a static fold strictly between 278 and 556 ppm, or the absence of a strong branch at 2× or 4× CO2. Extending the half-timestep (`nyear=192`) abrupt termination run to 2,600 years confirms persistent, deep-reversed weakening along that path (reaching a rebound peak of `9.295 Sv` at yr 230 and settling near `5.34 Sv`, final-decade drift `-0.0014 Sv/decade`, `Atl_min = -7.91 Sv`, `T_NH − T_SH = -1.374 °C`); doubling `nyear` simultaneously changes ocean, sea-ice, atmospheric, and surface-flux stepping while shifting Atlantic net freshwater flux by `-0.024` to `-0.033 Sv` over yr 10–1,200 (`-0.028 Sv` at yr 200; `-0.031 Sv` between run ends), and while halving `dt_atm` alone has negligible effect (`-0.014 Sv` at yr 200) and compensating the freshwater shift via `scl_fwf = 0.53` narrows the yr-800 AMOC gap by 83% (`4.48` vs `3.77 Sv`), we present `surflux.F:723`'s `1/nyear` instantaneous rainout cadence as a hypothesis rather than an independently isolated cause.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- See solution.md
