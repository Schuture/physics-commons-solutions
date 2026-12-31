# PC-003876: Earth's Dipole Response to Rapid Freezing After Inner-Core Nucleation

Full-3D Boussinesq rotating-shell MHD dynamo simulations (`dynamo.c`, zero hyperdiffusivity, $E=10^{-3}$, $Pm=5$, $Pr=1$, $\eta=0.35$, $Ra_0=150$) probing the geomagnetic dipole response to finite-duration inner-core buoyancy pulses from the archived stationary dipolar state `data/base_E3_Ra150.bin`.

## Main Results (15 Primary $L=24$ Pulses + Matched-Control $L=31$ Checks)

- **Muted burst dipole amplification vs. core magnetic surge:** Across 15 volumetric thermal pulses spanning $A = \Delta Q / Q_0 \in [3, 48]$ and $\tau_p/\tau_\mathrm{adv} \in [0.5, 8.0]$ ($I = A\,\tau_p/\tau_\mathrm{adv} \in [1.5, 96]$), internal magnetic energy surges `1.53–5.10x`, while the CMB axial dipole $|g_1^0|/|g_1^0|_\mathrm{ctrl}$ rises only `1.03–1.13x` during the pulse window.
- **Buoyancy-impulse control of CMB dipolarity:** Minimum CMB dipolarity (Lowes power, $\ell \le 12$) collapses onto buoyancy impulse $I$: $\min f_{\mathrm{dip},\ell\le 12} \approx 0.792\,I^{-0.191}$ (log–lin $R^2 = 0.937$, log–log $R^2 = 0.907$), crossing $0.50$ at $I_c = 11.2$ (95% bootstrap CI `[9.65, 13.98]`) on $L=24$. Matched-control $L=31$ checks shift $\min f_{\mathrm{dip},\ell\le 12}$ by `-0.027` at $I=6$ and `+0.028` at $I=12$ (`Ic ~ 15.2` under the $I=12$ offset).
- **Delayed axial-dipole sag through true minima and recovery:**
  - At **$I=12$** (`A=12, tp=1.0`), matched-control runs establish true interior sag minima and strong recovery on both grids: `0.481` at `t=0.642` (recovering to `0.603` at `t=0.90`) on $L=31$, vs. `0.384` at `t=0.719` (recovering to `0.542` at `t=1.20`) on $L=24$ (true-minimum offset `+0.097`).
  - At **$I=6$** (`A=6, tp=1.0`), `L=24` reaches `0.715` at `t=0.656` (recovering to `0.860` at `t=1.20`), and `L=31` forms a matching trough `0.714` at `t=0.645` (rebounding to `0.729` at `t=0.771`, with raw $|g_1^0|$ bottoming at `0.566` at `t=0.561` and a secondary control-phase dip to `0.711` at `t=0.90`).
  - Across all 15 extended $L=24$ pulses, 14 reach interior sag minima before turning back up (down to `0.293–0.482` for $I=24\text{–}48$, unconverged $L=24$ values), while `p_A12_tp8p0` ($I=96$) is still declining at `t=1.70` (`0.172x`, `Emag = 57.3`, reported as a value at `t=1.70` rather than a minimum). No run reversed polarity.

## Reproducing All Numbers and Figures

```bash
# Compile dynamo.c, run 5 analytical selftests, verify Earth scaling,
# and regenerate all tables, fits, and figures directly from data/:
bash reproduce.sh

# Regenerate data/base_E3_Ra150.bin and all CSV time series from scratch:
bash run_all_commands.sh
```

See `solution.md` for full details, `data/pulse_grid_summary.csv`, `data/grid_convergence_summary.csv`, `data/fit_stats.json`, and `data/run_commands.json`.
