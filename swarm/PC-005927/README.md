# PC-005927: Influence of Pre-Magnetized Electrons on Ion Weibel Saturation Scalings in Shear-Driven Electron–Ion Magnetogenesis

**Verdict:** `partial`

This folder contains the analytical dispersion verification, C++/OpenMP 1D3V/2D3V electromagnetic PIC code (`pic2d_fast.cpp`), analysis scripts, summary data, and figures for **PC-005927**. See [solution.md](solution.md) for the complete derivations, tables, convergence checks, and limitations.

## Summary of Revised Findings

1. **Exact weak-anisotropy electron-screening theorem ($\Delta_i \ll 1$):**
   Unmagnetized kinetic electrons suppress the linear ion Weibel growth rate by return-current Landau damping by a factor $[1 + \sqrt{m_i T_i / (m_e T_e)}]^{-1}$ relative to magnetically frozen electrons ($f_e = 0$), verified numerically via `theory_check.py` at $\Delta_i = 0.05$, $T_i = T_e$ (ratios $5.87, 10.74, 20.46, 42.68$ at $\mu \equiv m_i/m_e = 25, 100, 400, 1836$ vs. $1 + \sqrt{\mu} = 6.00, 11.00, 21.00, 43.85$). In the Zhou et al. (2022) asymptotic framework, unmagnetized electrons shift the predicted ion-stage scalings by $\mu^{+1/4}(T_i/T_e)^{1/4}$ in $\beta_{w,i}^{-1}$ and $\mu^{+1/8}(T_i/T_e)^{1/8}$ in $k_w d_i$, whereas pre-magnetizing electrons ($f_e \to 0$) removes this slowdown.

2. **Control-separated, extended-time beam-driven PIC ablations ($m_i/m_e = 25, M_i = 3.0, T_i = T_e$):**
   Separating the persisting imposed seed with matched no-beam (`u_beam_i = 0`) controls and extending unseeded baselines to $t = 4000\,\omega_{pe}^{-1}$ shows that an ion-overlapping pre-magnetized seed ($k_{\rm seed} d_i = 1.50$) acts primarily via **onset acceleration**, with only modest newly grown enhancement in 1D and no demonstrated saturated enhancement in 2D:
   - **1D3V (`data/rev_1d_beam_controls.csv`):** Unseeded `b0` saturates at $\beta_i^{-1} = 6.18\times 10^{-3}$ at $t = 3850$ ($5.98\times 10^{-3}$ mean over $t\in[3500,4000]$, vs. $4.30\times 10^{-3}$ at $t = 2000$). Matched no-beam controls retain $7.92\times 10^{-3}$ at $t = 260$ ($6.22\times 10^{-3}$ late mean) for $\beta_{e,0}^{-1} = 10^{-2}$ and $2.23\times 10^{-3}$ for $\beta_{e,0}^{-1} = 3\times 10^{-3}$. Subtracting the matched control yields newly grown peak excesses of $6.81\times 10^{-3}$ ($1.10\times$ saturated `b0`; $1.59\times$ `b0` at $t\le 2000$; late plateau $5.06\times 10^{-3}$) for $\beta_{e,0}^{-1} = 3\times 10^{-3}$, and $1.10\times 10^{-2}$ at $t = 260$ ($1.14\times 10^{-2}$ max excess at $t = 200$; $8.35\times 10^{-3}$ late plateau) for $\beta_{e,0}^{-1} = 10^{-2}$ — i.e., **$1.78\times$** ($1.84\times$ max excess; $1.40\times$ late plateau) vs. saturated `b0` ($2.56\times$ vs. `b0` at $t\le 2000$). A purely electron-scale seed ($k_{\rm seed} d_i = 6.0$) has negligible control leakage ($\le 2.2\times 10^{-4}$) and leaves ion growth unchanged.
   - **2D3V TSC (`data/rev_2d_beam_extended.csv`):** The isotropic 2D seed decays rapidly without beams (`ctrl_b1e-2`: $10^{-2} \to 5.35\times 10^{-4}$ at $t = 600 \to 3.07\times 10^{-4}$ at $t = 2400$). Extending unseeded `b0` past $t = 600$ shows it grows $14.1\times$ from $2.75\times 10^{-3}$ ($t = 600$) to $2.35\times 10^{-2}$ ($t = 2400$) and $3.88\times 10^{-2}$ ($t = 4000$, still slowly rising), catching up to the $t = 2400$ seeded values ($3.79\times 10^{-2}$ for $\beta_{e,0}^{-1} = 3\times 10^{-3}$, peaking at $3.84\times 10^{-2}$ at $t = 2280$; $4.04\times 10^{-2}$ [$4.01\times 10^{-2}$ control-subtracted] for $10^{-2}$; ratios $0.98\text{–}1.04\times$ vs. `b0` at $t = 4000$). The early $t = 600$ ratios therefore reflect onset acceleration rather than a converged saturated gain.

3. **Driven-shear diagnostics ($m=1$ slippage vs. $m\ge 2$ band; non-saturation past $\tau = 1$):**
   - **$m=1$ electron slippage (`data/summary.json`, `data/rev2_m1_slippage_scan.csv`, `figures/fig5_m1_slippage_drive.png`):** At fixed drive strength, box-scale $m=1$ slippage scales approximately as $(L/d_i)^{-2}$ across $\tau \equiv t v_{{\rm th},i}/L \le 1$ and as $\mu^{-2}$ once electrons magnetize ($\tau \in [0.5, 1.0]$): 1D $\tau = 1$ fits give $(L/d_i)^{-1.83\pm 0.03}$ (time-resolved $L/d_i\in[8,32]$: $-2.15$ to $-1.75$ over $\tau = 0.10\text{–}1.00$) and $\mu^{-2.13\pm 0.03}$ (time-resolved $\mu\in[16,100]$: $-1.12$ at $\tau=0.10$ and $-1.45$ at $\tau=0.25$, transitioning to $-1.93, -2.05, -2.15$ over $\tau = 0.50\text{–}1.00$); 2D fits give $(L/d_i)^{-2.07\pm 0.17}$ at $\tau = 0.25$, $-2.04\pm 0.31$ at $\tau = 0.50$, and $-1.79\pm 0.56$ at $\tau = 1.00$. Its drive-strength scaling does **not** follow $M_i^2$ (or $S_0^2$): at $\tau = 1$, $\beta_{m=1}^{-1} \propto S_0^{+2.95\pm 0.10}$ in 1D and $S_0^{+2.59\pm 0.13}$ in 2D (`+3.45 +/- 0.58` and `+4.35 +/- 1.37` vs. $M_{i,\max}$), and time-resolved checks over 1D $S_0 \in [0.15, 0.75]$ show the $S_0$ exponent evolving from $+1.87\pm 0.03$ ($\tau = 0.10$) $\to +1.45\pm 0.09$ ($\tau = 0.25$) $\to +2.29\pm 0.15$ ($\tau = 0.50$) $\to +2.67\pm 0.03$ ($\tau = 0.75$) $\to +2.75\pm 0.04$ ($\tau = 1.00$; $+3.17\pm 0.16$ at $\tau = 2.0$), due to electron cyclotron braking ($\Omega_{ce} t \gtrsim 1$, verified against an exact 1D linearized relativistic Vlasov–Maxwell Volterra solver), nonlinear suppression of ion phase mixing, relativistic electron inductive heating ($\langle\gamma_e\rangle$), and 2D micro-instability scattering (confirmed non-relativistically at $v_{{\rm th},e} = 0.125$).
   - **Non-saturation of fixed-time driven-shear runs (`data/rev_shear_extended.csv`, `figures/fig4_shear_nonsaturation.png`):** In 2D at $\tau = 1$, $m\ge 2$ overtakes $m=1$ between $L/d_i = 16$ and $20$ ($(2,0) = 0.1163 > (1,0) = 0.0742$). However, extending 1D runs to $\tau = 2.5\text{–}3.0$ and 2D $L/d_i = 8$ runs to $\tau = 2.0$ shows that under continuous forcing neither $m=1$ nor $m\ge 2$ saturates by $\tau = 1$ ($m\ge 2$ grows $3.6\text{–}55.6\times$ between $\tau = 1$ and $\tau = 2$ while the 1D $S_0$ exponent drifts from $+2.78\pm 0.39$ at $\tau = 1.0$ to $+3.69\pm 0.37$ at $\tau = 2.5$). Consequently, the fixed-time $\tau = 1$ driven-shear scalings are **non-saturated** and **cannot by themselves test or reject the Zhou et al. (2022) ion-substituted saturation scalings** $\beta_{w,i}^{-1} \sim (L/d_i)^{-1/2} M_i^{1/4}$ and $k_w d_i \sim (L/d_i)^{-1/4} M_i^{1/8}$, which remain open.

## Code Validation (`data/validation.json`)

- Relativistic electromagnetic 1D3V/2D3V PIC (`pic2d_fast.cpp`: Yee FDTD, Boris pusher, Esirkepov TSC deposition).
- Discrete Gauss error $\le 3.8\times 10^{-15}$ (1D TSC, 2D TSC, 2D CIC); force-free energy drift $\le 1.3\times 10^{-4}$ in 1D ($t = 4000$) and $2.9\times 10^{-3} \to 1.60\times 10^{-2}$ in 2D TSC ($t = 600 \to 4000$).
- Linear pair-Weibel growth-rate error $1.48\%$ vs. exact Fried–Conte dispersion; Zhou et al. (2022) pair-plasma benchmark slope $-0.77\pm 0.24$ ($R^2 = 0.84$).

## Repository Layout

- `solution.md` — Full report with derivations, tables, figures, and scope/limitations.
- `result.json` — Structured claim, open questions, verification summary, and references.
- `pic2d_fast.cpp` — Charge-conserving C++/OpenMP 1D3V/2D3V PIC solver.
- `theory_check.py`, `validate.py` — Exact Fried–Conte linear kinetic dispersion solvers.
- `analyze_all.py`, `analyze_revision.py`, `analyze_slippage_check.py` — Data aggregation and figure-generation scripts.
- `reproduce.sh` and `scripts/` — End-to-end simulation and analysis reproduction scripts (`run_exp1_ext.sh`, `run_batch2.sh`, `run_batch3.sh`, `run_revision.sh`, `run_slippage_check.sh`).
- `data/` — Compact CSV/JSON tables (`summary.json`, `validation.json`, `revision_summary.json`, `rev_extra_checks.json`, `rev2_m1_slippage_summary.json`, `rev2_m1_slippage_scan.csv`, and scan CSVs).
- `figures/` — Publication figures (`fig1`–`fig5`).

## Reproduction

Run from inside this folder (designed for 2 CPU cores):

```bash
bash reproduce.sh             # fast: compile, run theory_check.py, re-analyze cached runs if present
bash reproduce.sh --slippage  # re-run time-resolved m=1 slippage checks (~24 min) + fig5/rev2 data
bash reproduce.sh --revision  # re-run control-separated beam, extended shear, and slippage suites
bash reproduce.sh --full      # re-run both original and revision suites from scratch
```
