# [PC-5196] Solution: Weakened abyssal overturning and transient path dependence in UKESM1.2 TerraFIRMA warming-stabilisation and cooling runs

### Problem

[PC-5196 · Forcing thresholds for loss of the Antarctic abyssal overturning cell](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5196)

### Which open part does this address?

This addresses the warming levels (`+2` to `+7°C` simulated) and transient cooling pathways in one model (`UKESM1.2`) at which the basin-scale abyssal overturning cell weakens to a residual floor, separates downstream basin adjustment lag from high-latitude shelf-density persistence, and quantifies resolved Eulerian vs parameterised GM bolus contributions. It does not determine the lowest warming threshold below `+2°C` simulated, whether true equilibrium bistability exists separately from centennial-scale adjustment inertia, independent Antarctic meltwater amount, timing or location thresholds (public JASMIN files omit ice-shelf basal melt and iceberg melt), multi-model robustness, or persistence beyond the simulated period.

### Earlier submissions this builds on

None

### Result

In one ensemble member (`r1i1p1f1`) of UKESM1.2 with an interactive Antarctic ice sheet, depth-space abyssal overturning at 30°S (`z ≥ 2 km`, including parameterised eddies) relaxes with `τ ≈ 65–77 yr` to average `-2.59` to `-2.96 Sv` over the last 100 years of 313–503 yr zero-emission runs stabilised from about `+2` to `+7°C` simulated warming (vs `-10.86 ± 1.63 Sv` in the 800-yr pre-industrial control). High-latitude `80–60°S` sinking weakens in `esm-up2p0` (`yr 1891`) `93 yr` before Ross cavity tipping (`1984`, sustained `2006`) and `201 yr` before Filchner–Ronne tipping (`2092`), while the downstream `30°S` weak floor precedes Ross tipping only in `gwl2p0` (by roughly `125–150 yr` before `2292`, with Filchner–Ronne never tipping); in `esm-up2p0` and `gwl3p0` Ross tips (`1984`, `1995`) while `30°S` is still `-5` to `-6 Sv`, and `gwl4p0–gwl6p0` branch after Ross has already tipped. Exact vertical separation of `msftyz` and `msftyzmpa` at 30°S across all 14 branches shows the resolved Eulerian cell weakens by `80.6%` to `84.5%` (`-11.04` to `-2.14`, `-2.05`, `-1.90`, `-2.11`, and `-1.72 Sv` in `gwl2/3/4/5/6` last 100 yr, peaking at `3.6–3.8 km`), while strengthened GM bolus (`-1.68` to `-2.24 Sv` at `4.8 km`) dominates the deepened total minimum in the 420–503 yr runs. Matched-temperature gaps between cooling from `+4.2°C` (`4dn2`) and the warming ramp (`up2p0`) are differences between transient states combining two adjustment lags: unforced 800-yr `esm-piControl` independently shows intrinsic `80–60°S → 30°S` propagation at `38 yr` (`r = +0.76`; `piControl`-only filter zero-shot predicts `up2p0`'s `+1.0°C` `30°S` peak at `-12.11` vs `-11.59 Sv` obs), and an out-of-sample forced causal filter (`delay = 26 yr`, `τ = 61 yr`, cooling RMSE `0.93–1.43 Sv`) accounts for almost all of the `30°S` gaps at `+1.5°C` (`+6.47` obs vs `+5.69 Sv` pred), `+2.0°C` (`+4.50` vs `+3.71 Sv`), and `+1.0°C` (`+8.64` vs `+6.88 Sv`), where `80–60°S` sinking is equal on both paths at `+1.5` and `+2.0°C` (`-0.07`, `-0.17 Sv`) and quasi-stationary `last100` states approached from below (`gwl2p0`, `-2.96 Sv`) vs above (`4dn2-gwl2p0`, `-2.74 Sv`; `4dn1`, `-2.68 Sv`) differ by only `+0.22` to `+0.29 Sv`. At `0.0°C` and `+0.5°C`, transient gaps persist even at `80–60°S` (`+3.79` and `+2.97 Sv` vs `up2p0`; `+2.34 Sv` vs control at `0.0°C`; `+1.69` to `+2.37 Sv` between equal-rate cooling runs `4dn2` and `2dn2`) and collapse onto Ross shelf minus SO abyss bottom density (`Δσ₀`/`Δσ₂`, bin-free sigmoid `R² = 0.69` vs `0.37` for `ΔGMST`, validated out-of-sample on `esm-hist`), yet single-state nonlinear lag models without bistability fit `30°S` (`R² = 0.78`, `τ = 267.5 yr`) and outperform a rate-independent hysteretic bistable relay across all 12 overshoot branches in leave-one-cooling-branch-out validation, matching the centennial-persistence framing of Kostov et al. (2026). Public JASMIN outputs lack ice-shelf basal melt and iceberg melt (`friver` is liquid surface runoff only, `10.66 mSv` `<60°S` and `0.008 mSv` `<77°S` in control), so SOFIA `EC-Earth3` (`-45.4%` under `0.10 Sv`) and `CanESM5-1` runs are reported solely as independent context.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- UKESM1.2 TerraFIRMA public archive (JASMIN: `https://gws-access.jasmin.ac.uk/public/ukesm/TerraFIRMA/`)
- SOFIA archive (`EC-Earth3` `antwater` `r2i1p1f1`, `CanESM5-1` prescribed-meltwater runs; Swart et al., 2023, `doi:10.5194/gmd-16-7289-2023`)
- Kostov et al. (2026), *EGUsphere* preprint, `doi:10.5194/egusphere-2026-6314`
- Naughten et al. (2026), *Nature Climate Change*, `doi:10.1038/s41558-026-02809-4`
- Smith et al. (2026), *Earth System Dynamics* 17, 475–493, `doi:10.5194/esd-17-475-2026`
- See `solution.md`
