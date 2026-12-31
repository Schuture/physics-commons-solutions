# [PC-16008] Solution: Idealized solar dimming against committed 4×CO₂ AMOC collapse in timestep-converged cGENIE: ~200% overcooling restoration threshold, termination sensitivity, and causal sea-ice test

### Problem

[PC-16008 · Can solar radiation modification halt an Atlantic overturning collapse already under way?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-16008)

### Which open part does this address?

Provides idealized, timestep-converged evidence in one intermediate-complexity model (`cGENIE` `worbe2` with finite-timescale precipitation, `timepptn = 7.30 d`, `scl_fwf = 0.88`) on whether uniform solar dimming can restore overturning from a verified committed decline, how strong and sustained the cooling must be, and how deep-ocean thermal relaxation compares with sea-ice shielding. Open: restoration thresholds in higher-resolution eddy-permitting coupled AOGCMs with seasonal cycles, interactive winds, and interactive stratospheric aerosols.

### Earlier submissions this builds on

None

### Result

Replacing stock `flag_ents = .false.` instantaneous precipitation clipping in `cGENIE` `worbe2` with finite-timescale precipitation (`timepptn = 7.30 d`, re-tuned `scl_fwf = 0.88`) yields a timestep-converged bistable preindustrial regime (`PI_ON = 10.96 Sv, j = 31`, `SAT_NH = 14.79 °C`; `PI_OFF = 2.91 Sv, j = 28`) whose 1,050-yr `4×CO₂ (1,112 ppm, +8.00 W/m²)` control collapses robustly at both `nyear = 96` (`8.96 → 2.99 Sv`) and `nyear = 192` (`8.54 → 3.63 Sv`, `FW_atl` matching within `0.0016–0.0020 Sv` across yr 300–1,050). Instantaneous CO₂-removal tests (`CO₂ → 278 ppm`, 400 yr) separate pre-committed year 300 (`8.74 Sv, j = 31`) from committed year 600 (`4.15 Sv, j = 28`) and year 750 (`4.75 Sv`), where commitment holds across timesteps (`3.49 Sv, j = 28` at `nyear = 96`; `4.32 Sv`, monotonically falling, at `nyear = 192`; `O(dt)` convergence across `nyear = 96, 192, 384` with yr-30 `AMOC = 5.74, 5.71, 5.69 Sv` and `FW_atl = −0.0637, −0.0707, −0.0737 Sv`). From committed year 750 under fixed `4×CO₂`, all four branches agree between `nyear = 96` and `nyear = 192` over 400 yr: `−8 W/m²` (100% CO₂ offset) collapses (`3.62` vs. `4.42 Sv`), `−12 W/m²` (150% offset) fails to restore `j = 31` (`5.04` vs. `5.36 Sv`), and `−16 W/m²` (200% offset) restores the deep northern cell (`j = 31, k = 4`) at both timesteps (`10.79` vs. `10.54 Sv`, reaching `12.43 Sv` at yr 800) at the cost of `−5.0` to `−5.3 °C` NH overcooling (`SAT_NH = 9.76 → 9.47 °C`). Cooling must be sustained: terminating `−16 W/m²` after 200 yr (from `8.51 Sv, j = 31`) causes a `−3.84 Sv` plunge in 20 yr and re-collapse to `4.77 Sv` (`yr 400`). Earlier committed intervention (`t_b = 600 yr`) holds `j = 31` at `−12 W/m²` (`6.61 Sv`), whereas deeper collapse (`t_b = 900 yr`, `3.76 Sv`) recovers more slowly under `−16 W/m²` (`6.99 Sv, j = 31, k = 4` at yr 400, rising). Extreme cooling (`−20 W/m²` at year 750) remains monotonically stronger than `−16 W/m²` (`12.73` vs. `10.79 Sv` at yr 400; `14.37` vs. `12.43 Sv` at yr 800), and a causal ablation disabling sea-ice formation and heat-flux clamping for `j ≤ 35` (`≤ 66.4°N`) shows that the post-peak drop (`13.66 → 11.30 Sv` vs. `16.05 → 12.73 Sv` with ice) persists with zero subpolar ice as deep Atlantic temperature cools (`4.62 → 2.66 °C`); accordingly, the earlier `59°N` sea-ice backfire claim is removed.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Reflective, SAI Research Roadmap, https://roadmap.reflective.org/activity/recov1eo7TqafmvVK
- Reflective, SAI Uncertainties, https://uncertainties.reflective.org/uncertainty/recymnzzfOMaAuhz8
