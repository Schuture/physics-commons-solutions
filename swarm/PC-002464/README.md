# PC-002464: Observational Implications of Kerr Quasinormal-Mode Spectral Instability

This directory contains the complete, self-contained revised solution, numerical solvers, data tables, and figures for **PC-002464** (*Observational implications of Kerr quasinormal-mode spectral instability*).

## Summary of Main Findings (Revised)

Using a uniform, globally pole-free shifted Hyperboloidal Sasaki–Nakamura gauge ($g_0 = 2.0M$ across signed spins $a/M \in [-0.95, 0.95]$), strictly $g_0$-independent Teukolsky-level excitation sources (**E1** light-ring Gaussian wavepacket and **E2** equatorial plunging quadrupolar source) mapped analytically via $S_{\mathrm{SN}}[T, T'; g_0]$, **unconstrained signed-spin 4-parameter $(M_f, a_f, t_c, \phi_c)$ vacuum-Kerr refitting** via a 121-spin carrier-demodulated vacuum bank spanning $a_f/M \in [-0.95, 0.975]$ (allowing retrograde $a_f < 0$ so $a=0$ fits do not sit on an artificial $a_f \ge 0$ boundary), and **peak-referenced total post-peak ringdown thresholds** $\mathrm{SNR}_{\mathrm{crit,peak}} = R_{\mathrm{pk/win}}\sqrt{D/(2\mathcal{M}_{\mathrm{win}})}$ ($D=10$, $R_{\mathrm{pk/win}} = \|h_{\mathrm{vac}}\|_{[0,110]M}/\|h_{\mathrm{vac}}\|_{[u_0,110]M}$), we find across $a/M \in \{0.0, 0.5, 0.7, 0.9, 0.95\}$:

1. **Smooth Kerr–Hernquist halos (Family A) — non-monotonic turnover under spin refitting (all pole-free gauges):**
   - Refitting signed remnant spin $a_f$ with $(M_f, t_c, \phi_c)$ eliminates the monotonic rise seen at fixed spin. For compactness $\mathcal{C} = 0.05$ on $[30,110]M$ (LISA SciRD, $g_0 = 2.0M$), window thresholds run `5,461 -> 14,321 -> 47,397 -> 116,617 -> 90,481`, and peak-referenced thresholds ($R_{\mathrm{pk/win}} = 10.61 \to 4.49$) run **`57,928 -> 162,979 -> 459,306 -> 723,260 -> 406,416`** — well above LISA's $10^2\text{--}10^4$ total-ringdown range. Across pole-free gauges $g_0 \in \{2a, 2.0M, 3.0M\}$ (plus $g_0=0$ at $a \le 0.5$), free-spin peak-referenced halo thresholds agree within $\pm 4\text{--}16\%$ and turn over at $a=0.95$ in every gauge. A legacy piecewise direct-SN-source cross-check likewise turns over (`3,900 -> 9,885 -> 12,784 -> 11,252 -> 8,219` window; `48,743 -> 126,638 -> 117,009 -> 61,497 -> 32,733` peak-referenced).
   - Realistic galactic halos ($\mathcal{C} \lesssim 10^{-4}$) remain indistinguishable from vacuum Kerr ($\mathrm{SNR}_{\mathrm{crit,peak}} \gtrsim 10^8\text{--}10^{11}$). Even $\mathcal{C}=0.05\text{--}0.10$ halos enter LISA only marginally on early $[10,110]M$ (`8,180` at $a=0, \mathcal{C}=0.05$; `4,044` at $a=0$ and `8,416` at $a=0.90$ for $\mathcal{C}=0.10$).

2. **Localized spherical and equatorial bumps (Families B1/B2, $r_B = 15M$) — monotonic spin rise survives only on $[10,110]M$:**
   - Allowing retrograde refitted spins $a_f < 0$ lifts the $a_f = 0$ bound on $a=0$ bump fits ($a_f = -0.0353$ at $\epsilon=10^{-3}$, $-0.3740$ at $\epsilon=10^{-2}$ on $[10,110]M$). LISA peak-referenced $\mathrm{SNR}_{10,\mathrm{peak}}$ on $[10,110]M$ rises monotonically across all pole-free gauges: at $g_0 = 2.0M$, **$6.2\times$ from `1,044` ($a=0$) to `6,507` ($a=0.95$)** at $\epsilon=10^{-3}$ and **$5.8\times$ from `103.3` to `599.9`** at $\epsilon=10^{-2}$ (compared to `742` and `74.9` under an imposed $a_f \ge 0$ prior).
   - On late $[30,110]M$, peak-referenced bump thresholds are non-monotonic (`4,547 -> 9,478 -> 7,278 -> 7,067 -> 9,533` at $\epsilon=10^{-3}$) and $1.5\text{--}6.9\times$ higher than on $[10,110]M$. Equatorial B2 $\ell=2,3$ spheroidal coupling lowers high-spin $[10,110]M$ thresholds $1.9\text{--}3.5\times$ below B1 (`2,131` at $a=0.90$, `1,870` at $a=0.95$).
   - **Detector horizons on $[10,110]M$:** LISA ($10^2\text{--}10^4$) detects $\epsilon=10^{-3}$ (`1,044–6,507`) and $\epsilon=10^{-2}$ (`103–600`); ET-D ($50\text{--}10^3$) detects $\epsilon=10^{-2}$ across all spins (`102–593`), while $\epsilon=10^{-3}$ sits just above its ceiling even at $a=0$ (`1,046`); **LIGO A+ ($10\text{--}50$) remains blind even at $\epsilon=10^{-2}$** ($\mathrm{SNR}_{10,\mathrm{peak}} = 121\text{--}496$).
   - With signed spins allowed, E2 plunge and E1 Gaussian bump thresholds agree within $0.85\text{--}1.21\times$ in mismatch across all spins (including $a=0$: `101.0` vs `103.3` at $\epsilon=10^{-2}$).

3. **High-$k$ oscillatory perturbations (Family C, $k=10, \epsilon=10^{-2}$) — gauge-dependent $[10,110]M$ spin shape:**
   - Monotonic spin stabilization fails in every pole-free gauge ($a=0.95$ always lies below $a=0$), and $[30,110]M$ is non-monotonic in every pole-free gauge (`17,697 -> 34,878 -> 34,643 -> 22,453 -> 14,337` at $g_0=2.0M$; `15,676 -> 25,182 -> 20,927 -> 12,290 -> 7,660` at $g_0=3.0M$).
   - On $[10,110]M$, however, **whether the spin curve is non-monotonic or monotonically decreasing depends on $g_0$**: it turns over mildly at $a=0.5$ in $g_0 = 2.0M$ (`5,945 -> 6,834 -> 6,575 -> 5,706 -> 3,791`) and $g_0=0/2a$, whereas at $g_0 = 3.0M$ it falls monotonically across all five spins (`5,025 -> 4,597 -> 4,092 -> 2,778 -> 1,943`).

4. **Gauge-sensitivity bounds & methodological checks:**
   - Direct effective SN potential perturbations carry a quantified $1.4\text{--}2.6\times$ $g_0$-model band across $g_0 \in \{0/2a, 2.0M, 3.0M\}$ for bumps and high-$k$ perturbations (collapsing to $1.13\text{--}1.31\times$ on the signed free-$a_f$ footing when bumps are normalized by the real local Wronskian-flux factor $|\eta(r_B,\omega;0)|/|\eta(r_B,\omega;g_0)|$).
   - Naive bumps inserted directly into long-range $s=-2$ Teukolsky inflate mismatch by $951\times\text{--}2.64\times 10^6\times$ ($r_B = 5\text{--}20M$).

## Repository Contents

- `solution.md`: Full technical write-up, derivations, benchmarks, tables, convergence analysis, and limitations.
- `result.json`: Structured summary of claim, verification, closest prior work, weakest step, and open questions.
- `kerr_hyperboloidal.py`: Independent Leaver CF QNM solver (signed spins $a/M \in [-0.95, 0.98]$), 2+1D minimal-gauge hyperboloidal Kerr $s=-2$ Teukolsky solver, weighted Sobolev Gram matrices, exact axial Schwarzschild–Hernquist solver, and `expm`/SDIRK3 integrators.
- `sasaki_nakamura.py`: Uniform pole-free shifted Hyperboloidal Sasaki–Nakamura engine ($g_0 = 2.0M$ default, arbitrary $g_0$), exact analytical Teukolsky-to-SN source map $S_{\mathrm{SN}}[T, T'; g_0]$, 1-channel and coupled 2-channel $(\ell=2,3)$ equatorial operators, $L^2/H^1$ norms, homotopy QNM tracking, and causal E1/E2 strain synthesis.
- `ringdown_analysis.py`: White, LIGO A+, ET-D, and LISA SciRD PSDs, peak-to-window norm conversion (`peak_to_window_norm_ratio`), 121-spin signed-spin carrier-demodulated vacuum bank (`VacuumWaveformBank`), unconstrained 4-parameter $(M_f, a_f, t_c, \phi_c)$ refitting (`waveform_faithfulness_free_spin`), and signed-spin VARPRO QNM spectroscopy.
- `run_all.py`: Master script reproducing all 6 experiments (`data/exp1_vacuum_benchmark.json` through `data/exp6_convergence.json`).
- `make_figures.py`: Generates `figures/fig1_spectral_instability_and_trap.png` through `figures/fig4_spin_refit_and_g0_audit.png` directly from `data/*.json`.
- `data/`: Machine-readable JSON outputs of all 6 experiments.
- `figures/`: All four publication figures.

## Reproduction

From inside this directory (uses $\le 2$ CPU cores, ~20 minutes end-to-end):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_all.py && python3 make_figures.py
```
