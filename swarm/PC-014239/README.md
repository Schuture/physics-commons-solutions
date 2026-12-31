# PC-014239 — Local Quasilinear Modelling of SMBI and Gas-Puff Cold Pulses: Inconclusive EAST SMBI, Unestablished ADITYA-U Agreement, HL-2A Shortfall

**Verdict:** `partial` (quantitative 1D local quasilinear tests of **EAST SMBI `#75609`**, **ADITYA-U gas puff `#36136`**, and **HL-2A gas puff `#37075`** using `QLKNN-hyper-10D` and a charge-conserving 4-field collisional reactive fluid ITG/TEM model; **pellet injection is not quantitatively simulated**).

---

## Summary of Findings

Within 1D cylindrical coupled $(T_e, T_i)$ enthalpy-conserving energy transport driven by **QLKNN-hyper-10D** (van de Plassche et al., *Phys. Plasmas* **27**, 022310, 2020; `arXiv:1911.05617`) and a charge-conserving **4-field collisional reactive fluid ITG/TEM model** (Nordman, Weiland & Jarmén, *Nucl. Fusion* **30**, 983, 1990), with assumed Ohmic ion profiles ($T_i/T_e(0)=0.50$, $A_{Ti}/A_{Te}=0.45$ on EAST):

1. **EAST SMBI `#75609` (Liu et al. 2018, `arXiv:1810.05352`) — inconclusive and reconstruction-dependent (agreement not established):**
   - Against the measured core $T_e(\rho=0.08)$ `[28, 35] ms` mean of **`+2.87%`** (range `[+2.37%, +3.47%]`, peak `+3.61%` at `39–40 ms`), the five discrete Fig. 3 radii under-constrain the mid-radius density gradient across $\rho\in(0.28, 0.49)$ right across `QLKNN10D`'s sharp TEM threshold cliff ($A_{n,\rm crit}\approx 5.0$).
   - **Matching Fig. 3's $a/L_n$ directly (`directAn`: $R/L_n=4.01$ at $\rho=0.436$, $4.19$ at $\rho=0.49$)** gives only **`+0.465%` at `20.5 ms`**, mean **`-0.41%`** over `28–35 ms` at `n_picard=25` (`+0.546%` at `21.75 ms`, mean **`-0.23%`** at `n_picard=60`; `+0.11%` was only the unconverged `n_picard=6` run; LFS `1.058×` geometric mapping: `+0.457%`, mean `-0.39%`; `FluidITGTEM`: `+0.00%`, mean `-5.77%`).
   - **Integrating smooth Fig. 3 $a/L_n$ (`Int_aLn_ne`, matching all 5 $a/L_n$ knots and $n_e(\rho\le 0.72)$ within `0.7–2.6%`)** gives **`+0.54%` at `22.25 ms`**, mean **`-0.04%`** (`N_r=90, dt=0.10 ms`: `+0.551%`, mean `-0.040%`; `FluidITGTEM`: `+0.00%`, mean `-5.44%`; 48-sample LHS: `TEM43>0` in `0/48`, `[28, 35] ms` mean $>+1\%$ in `0/48`, median `-1.69%`).
   - By contrast, **5-knot PCHIP of $n_e$ alone (`PCHIP_ne`)** over-steepens $R/L_n(0.49)$ to `5.26` (paper `4.19`) and $R/L_n(0.436)$ to `5.54` (paper `4.01`), crossing the TEM cliff to give `+2.13%` at `26.0 ms`, mean `+1.92%` (`n_picard=25`; `FluidITGTEM`: `+3.00%` at `56.5 ms`, mean `+1.05%`), while an **exact joint $(n_e, a/L_n)$ cubic Hermite spline (`Herm_lnne`: `+2.49%`, mean `+2.35%`)** relies on a Mean-Value-Theorem interior bulge ($R/L_n=5.22$ at $\rho=0.40$) that collapses to **`+0.70%` (mean `+0.09%`)** under a `±1.0%` shift in $n_e(0.28, 0.49)$. A continuous curvature-penalized homotopy confirms smooth profiles fitting $n_e(\rho\le 0.72)$ within `1.69%` and $R/L_n(\rho\le 0.49)$ within `0.022` span `[28, 35] ms` means from **`+2.39%` to `-0.33%`** (`QLKNN10D`, `p=25`) and **`+2.14%` to `-4.62%`** (`FluidITGTEM`, `p=25`).
   - Regardless of reconstruction, local `QLKNN10D` fails to reproduce EAST Fig. 5's prompt `1.9–5.5×` core DBS fluctuation spike at $\rho\le 0.24$ (local $\gamma_{\rm core}=0.00$).

2. **ADITYA-U Gas Puff `#36136` (Alageshan et al. 2026, `arXiv:2602.19676`) — timing and amplitude agreement not established:**
   - **Time dependence is assumed rather than measured:** Alageshan et al. (2026) report static before/after radial profiles (Fig. 1c–d) and a `~1 ms` central line-averaged density rise (Fig. 1b), while the exponential `0.5 ms` rise, `8 ms` decay, linear-in-time profile interpolation, and `25%` edge $T_e$ drop (`6 ms` decay) are modeling choices in our code (not measured density evolution). Normalized collisionality is $\nu^*=1.42\text{–}2.85$ on $\rho\in[0.25, 0.81]$ (`100%` above `QLKNN10D`'s $\nu^*=1.0$ ceiling).
   - **Timing depends on both fixed Ohmic power and assumed synchronous propagation:** Holding the Ohmic heating power fixed (`fixed-P`) under assumed synchronous waveforms puts the core peak at `3.70 ms` (`+2.88%`, `QLKNN10D` clamped at $\nu^*=1$) and `3.50 ms` (`+1.92%`, `FluidITGTEM` full $\nu^*$; `3.30–3.90 ms` across 7 synchronous parameter variations, vs. measured `3–4 ms`). However, with the **same assumed waveforms and a frozen current density** (`frozen-j0`, $P_{\rm ohm}=\eta j_0^2\propto T_e^{-3/2}$, treated in `solution.md` as the physical short-timescale limit), peaks shift outside `3–4 ms` to **`4.90 ms` (`+2.31%`, `QLKNN10D`; fine grid `N_r=90, dt=0.05 ms`: `4.85 ms`, `+2.29%`)** and **`6.20 ms` (`+2.35%`, `FluidITGTEM`)**, and across all 7 synchronous waveforms **`0/14` runs fall in `3–4 ms`** (`4.10–5.80 ms` `QLKNN10D`, `4.70–8.20 ms` `FluidITGTEM`). Solving the **coupled 1D Spitzer resistive current-diffusion PDE** ($\mu_0\partial_t(\sigma_\parallel E_\phi) = r^{-1}\partial_r(r\partial_r E_\phi)$ at constant $I_p$, resolving ADITYA-U's `2.3 ms` outer resistive layer) reproduces the prompt edge $V_{\rm loop}$ spike (`1.54–1.60×` at `1 ms`), but inward current expulsion into the non-stiff inner core drives a monotonic rise (`+19.6%–+23.4%` at `14 ms`) with **no `3–4 ms` peak**. Relaxing synchronous propagation likewise shifts peaks outside `3–4 ms`: causal finite-speed fronts ($v_n=15\text{–}200\,\text{m/s}$) peak late at `4.00–6.00 ms` (`fixed-P`, vanishing for $v_n\le 50\,\text{m/s}$) and `5.70–8.80 ms` (`frozen-j0`), while 1D diffusive gas puffs ($D_n=0.8\text{–}3.0\,\text{m}^2/\text{s}$) peak early at `1.60–2.80 ms` (`fixed-P`) and `1.60–3.00 ms` (`frozen-j0`).
   - **Large amplitude shortfall & $\chi_{\rm bg}$ trade-off:** The modelled **`+1.92%–+2.88%`** (`fixed-P`) / **`+2.31%–+2.35%`** (`frozen-j0`) on-axis rise is well below (`4–6×` smaller than) the roughly **`10–13%`** central chord-averaged $\langle T_e\rangle$ modulation read from Fig. 1(b) of Alageshan et al. (2026); evaluating the modelled core chord average over $\rho\in[0, 0.35]$ or an SXR-emissivity-weighted average lowers the modelled rise further to **`+0.00%–+1.51%`**. Lowering $\chi_{\rm bg}$ from `0.50` to `0.05 m^2/s` (`aditya_chibg_audit.py`, `fig6_aditya_chibg_tradeoff.png`) reveals a strict trade-off: `fixed-P` rises to `+8.37%` (`QLKNN10D`) / `+6.07%` (`FluidITGTEM`) only by delaying peaks to `8.10–9.20 ms` (already `4.70–5.20 ms` at `chi_bg=0.30`), while `frozen-j0` stays capped at `+3.07%–+3.36%` (`7.20–7.60 ms`); even a GTC-calibrated `-84%` outer-TEM proxy, sawtooth-clamped (`chi_saw=2–10 m^2/s`) 1D current diffusion, or scanning unmeasured background parameters ($B_T\in\{1.2, 1.5\}\,\text{T}, Z_{\rm eff}\in[1.2, 3.0], T_i/T_e\in[0.20, 0.50], q_{95}\in[3.2, 5.2]$; `aditya_param_sensitivity.csv`, `0/32` in window) fails to enter the `(3–4 ms, 10–13%)` target window.

3. **HL-2A Gas Puff `#37075` (Shi et al. 2024, `arXiv:2311.05357`, `ad1093`) — shortfall:**
   - Core $n_e(\rho, t)$ is unmeasured. On a smoothed $T_e$ fit ($P_{\rm ohm0}=0.244\text{–}0.299\,\text{MW}$, `TEM43=0.00`), scanned assumed density pulses yield only **`+0.96%–+1.39%`** at $\rho=0.09$ (`2.75–4.50 ms`), far below and ~3× earlier than the measured **`+15.6–18%` at `14 ms`**.

4. **Still open:** Cryogenic/impurity **pellet** cold-pulse simulations (no public time-resolved low-$n_e$ Ohmic pellet cold-pulse dataset located), continuous measured $n_e(r,t)$ for EAST/ADITYA-U/HL-2A, self-consistent $T_i$, $q$, and current-profile/sawtooth evolution, full TGLF-SAT1/2 or global nonlinear gyrokinetic transport-timescale runs, and whether turbulence spreading is required.

---

## Headline Quantitative Summary

| Discharge | Input Density Evolution | Local Model / Setup | Modelled Core $\Delta T_e$ | Modelled $t_{\rm peak}$ | Experimental Target | Status |
|---|---|---|---|---|---|---|
| **EAST `#75609`** (SMBI) | 5-knot Fig. 3 $a/L_n$ (`directAn`, $p=25$/$60$) | QLKNN10D (Fluid) | `+0.465%` / `+0.546%`, mean `-0.41%` / `-0.23%` (Fluid `0.00%`, `-5.77%`) | `20.5` / `21.8 ms` | `[28,35]` ms mean `+2.87%` (peak `+3.61%`) | **Inconclusive / reconstruction-dependent** |
| **EAST `#75609`** (SMBI) | Smooth int. Fig. 3 $a/L_n$ (`Int_aLn_ne`, $p=25$) | QLKNN10D (Fluid) | `+0.54%`, mean `-0.04%` (Fluid `0.00%`, `-5.44%`; LHS `0/48 > 1%`) | `22.25 ms` | `[28,35]` ms mean `+2.87%` | **Inconclusive / reconstruction-dependent** |
| **EAST `#75609`** (SMBI) | Over-steepened PCHIP / Joint Hermite ($p=25$) | QLKNN10D (Fluid) | `+2.13%` / `+2.49%`, mean `+1.92%` / `+2.35%` (collapses to `+0.70%` under `±1%` $n_e$ shift) | `26.0 ms` (`41.5–56.5 ms` Fluid) | `[28,35]` ms mean `+2.87%` | **Inconclusive / reconstruction-dependent** |
| **ADITYA-U `#36136`** (gas puff) | Assumed synchronous $f(t)$, **fixed $P_{\rm ohm}$** | QLKNN10D / Fluid | `+2.88%` / `+1.92%` (`+0.00–1.29%` chord-avg) | `3.70` / `3.50 ms` (`3.30–3.90 ms` 7 waveforms) | `~10–13%` chord $\langle T_e\rangle$ @ `3–4 ms` | **Timing & amplitude not established** |
| **ADITYA-U `#36136`** (gas puff) | Assumed synchronous $f(t)$, **frozen-$j_0$** | QLKNN10D / Fluid | `+2.31%` / `+2.35%` (`+0.93–1.51%` chord-avg) | **`4.90` / `6.20 ms`** (`4.10–8.20 ms` 7 waveforms) | `~10–13%` chord $\langle T_e\rangle$ @ `3–4 ms` | **Timing & amplitude not established** |
| **ADITYA-U `#36136`** (gas puff) | Assumed sync + **1D current diffusion** (`const-Ip`) | QLKNN10D / Fluid | `+23.4%` / `+19.6%` at `14 ms` (no turnover) | `> 14 ms` (no `3–4 ms` peak) | `~10–13%` chord $\langle T_e\rangle$ @ `3–4 ms` | **Timing & amplitude not established** |
| **ADITYA-U `#36136`** (gas puff) | Causal front / 1D diffusive puff | QLKNN10D / Fluid | `+0.00–2.58%` (causal) / `+0.01–4.20%` (diffusive) | `4.00–8.80 ms` (causal) / `1.60–3.00 ms` (diff.) | `~10–13%` chord $\langle T_e\rangle$ @ `3–4 ms` | **Timing & amplitude not established** |
| **HL-2A `#37075`** (gas puff) | Scanned assumed pulse (smoothed $T_e$ fit) | QLKNN10D | `+0.96%–+1.39%` at $\rho=0.09$ | `2.75–4.50 ms` | `+15.6–18%` @ `14 ms` | **Shortfall** |

---

## Folder Contents

- `solution.md`: full technical writeup, tables, verification checks, and caveats.
- `result.json`: structured summary of verdict, claim, verification, and open questions.
- `qlknn_model.py`, `qlknn10d_weights.npz`, `qlknn10d_meta.json`: pure-NumPy `QLKNN-hyper-10D` and charge-conserving `FluidITGTEM` models.
- `extract_data.py`, `data/`: programmatic data extraction from `arXiv:1810.05352`, `arXiv:2311.05357`, and `arXiv:2602.19676`.
- `simulate_cold_pulse.py`: baseline 1D enthalpy-conserving coupled $(T_e, T_i)$ transport simulations, ablations, density threshold scan, LHS uncertainty, and convergence study.
- `supplement_checks.py`: Spitzer resistive skin times, C-Mod LBO benchmark, `frozen-j0` tests, ADITYA-U radial-split & fixed-$P$ / frozen-$j_0$ synchronous waveform + chord-average scans, EAST density-reconstruction audit & `Int_aLn_ne` LHS, HL-2A smoothed-profile check, and `figures/fig1–fig4`.
- `extended_checks.py`: EAST continuous curvature-penalized homotopy Pareto frontier, LFS geometric factor & `N_r=90` fine-grid check, $\rho=0.21$ ECE validation, time-resolved FTC audit, ADITYA-U causal-front & 1D diffusive puff propagation audits, ADITYA-U `frozen-j0` causal fronts, fine-grid convergence, coupled 1D Spitzer resistive current-diffusion audit, and `figures/fig5_pareto_and_causal.png`.
- `aditya_chibg_audit.py`: ADITYA-U $\chi_{\rm bg}\in[0.05, 0.50]\,\text{m}^2/\text{s}$ amplitude-vs-timing trade-off scan, GTC-calibrated `-84%` outer-TEM suppression proxy, sawtooth-clamped / $V_{\rm loop}$-driven 1D current diffusion, unmeasured plasma-parameter sensitivity ($B_T, Z_{\rm eff}, T_i/T_e, q_{95}$), and `figures/fig6_aditya_chibg_tradeoff.png`.
- `results/`, `figures/`: all reproducible CSV/JSON/NPZ outputs and publication figures.

---

## Reproduction

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -u simulate_cold_pulse.py && python3 -u supplement_checks.py && python3 -u extended_checks.py && python3 -u aditya_chibg_audit.py
```
