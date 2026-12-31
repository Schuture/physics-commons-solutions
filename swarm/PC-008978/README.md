# PC-008978 — Coupled Local and Global Dynamo Model for Quiet-Sun Network Magnetism

Signed-flux-conserving bipolar Smoluchowski kinetic PDE and 2D supergranular advection–diffusion particle model (with fixed synthetic SDO/HMI and SOHO/MDI dual-threshold clumping pipelines) for solar-cycle phase reversals in quiet-Sun magnetic network elements.

## Key Results (Active-Region-Excluded HMI Comparison)

- **Spontaneous opposite cycle phases at $q = 0$ (no dynamical SSD quenching); calibrated $\Phi_c$:** Baseline parameters ($K_0 = 1.2\times 10^{-4}\text{ day}^{-1}$, $F_{\rm SSD} = 4.0\times 10^{22}$ Mx/day, $F_{\rm AR} = 3.5\times 10^{22}$ Mx/day, $\nu_{f0} = 0.40\text{ day}^{-1}$) are calibrated to target the quiet-Sun flux scale, SDO/HMI crossover ($\approx 1.1\times 10^{19}$ Mx), and antiphase drop, so the baseline $\Phi_c = 9.92\times 10^{18}$ Mx is a calibrated fit rather than an independent prediction. By exact $K_0 S$ scaling invariance, varying $K_0$ or both source rates together by $3\times$ shifts $\Phi_c$ from $5.64\times 10^{18}$ to $1.60\times 10^{19}$ Mx while the opposite-phase sign reversal persists everywhere ($\min r \le -0.993$, $\max r = +1.000$).
- **Three-way mechanism from exact Jacobian linearization:** Same-polarity merge sweep-up and opposite-polarity cancellation contribute equally to direct scavenging at $3\times 10^{18}$ Mx ($-247.5$ each vs $+38.8$ fragmentation and $+5.5\text{ day}^{-1}$ cancellation residual); cancellation sets the realistic quiet-Sun flux scale and doubles the $q = 0$ antiphase drop ($-8.4\% \to -16.2\%$).
- **Like-for-like Jin et al. (2026) Table 1 & Section 5 matching ($\Phi \le 4.2\times 10^{20}$ Mx):**
  - Jin et al. (2026, *ApJS* 283, 33) mask active regions at 120 G and $\ge 80$ HMI pixels, leaving quiet-region structures up to $4.2\times 10^{20}$ Mx with monthly visible-hemisphere flux ratios of $2.40\times$ (Cycle 24) and $2.91\times$ (Cycle 25) and antiphase drops of $d_{\min} = -20.6\%$ to $-23.5\%$ relative to solar minimum ($r_{\rm Jin} = 25.9\%$ to $30.8\%$ relative to solar maximum; exact $r_{\rm Jin} = 30.0\% \equiv d_{\min} = -23.08\%$).
  - On the baseline 13-month smoothed 371-month 15%-quantile run ($F_{\rm AR}/F_{\rm SSD} = 0.875$, $\Phi \le 4.2\times 10^{20}$ Mx), $q = 0$ gives $F_{\rm QR} = [0.79, 1.76]\times 10^{23}$ Mx ($2.23\times$; uncut $2.41\times$), $d_{\min} = -16.25\%$ ($r_{\rm Jin} = 19.41\%$), and $+602.3\%$ in-phase rise; reaching $r_{\rm Jin} = 30.0\%$ requires $q = 0.293$ ($q_{\rm eff} = 15.4\%$; $70\%$ surface / $30\%$ quenching of $d_{\min}$, $65\%/35\%$ of $r_{\rm Jin}$).
  - Matching Table 1 extreme months over 2010.04–2025.06 under **raw monthly SILSO** with our primary $\Phi \le 4.2\times 10^{20}$ Mx cut selects $F_{\rm AR}/F_{\rm SSD} = 0.996$ (C24) and $1.050$ (C25), giving **$q = 0.134$ (C24; $85.2\%$ surface / $14.8\%$ quenching of $d_{\min}$, $q_{\rm eff} = 6.7\%$)** and **$q = 0.050$ (C25; $94.3\%$ surface / $5.7\%$ quenching, $q_{\rm eff} = 3.0\%$)** — down from $q = 0.206 / 0.139$ without active-region exclusion. Dynamically truncating $S_{\rm AR} \le 4.2\times 10^{20}$ Mx gives nearly identical results ($q = 0.152 / 0.047$, $86.9\% / 94.7\%$ surface).
  - Matching Table 1 under **13-month smoothed SILSO** ($\Phi \le 4.2\times 10^{20}$ Mx) selects $F_{\rm AR}/F_{\rm SSD} = 1.381$ (C24) and $1.592$ (C25), giving **$q = 0.134$ (C24, $87.2\%$ surface)** and **$q = 0.029$ (C25, $97.2\%$ surface)**.
  - **Active-region cut sensitivity (raw monthly, $p = 0.5$):** $\Phi_{\rm cut} = 3.0\times 10^{20}$ Mx gives $F_{\rm AR}/F_{\rm SSD} = 1.11 / 1.21$ and $q = 0.087 / 0.000$ ($90.4\% / 100\%$ surface); $2.0\times 10^{20}$ Mx and smooth transition masks across $[10^{20}, 4.2\times 10^{20}]$ Mx give $q = 0.000\text{--}0.015$ ($98\text{--}100\%$ surface); at $1.0\times 10^{20}$ Mx, Table 1's $2.40\times$/$2.91\times$ ratios are not reached up to $F_{\rm AR}/F_{\rm SSD} = 2.5$ (max $1.96\times$/$2.08\times$).
  - **Robustness under $\Phi \le 4.2\times 10^{20}$ Mx:** Effective suppression $q_{\rm eff}$ is invariant to $b_{\rm sat} = 0.4\text{--}100$ to $0.01\%$; causal AR-dispersal lags $\tau_{\rm AR} = 0\text{--}6$ months keep the split nearly invariant ($q = 0.120\text{--}0.138$ [$85\text{--}89\%$ surface] C24, $q = 0.014\text{--}0.050$ [$94\text{--}99\%$ surface] C25); across five AR dispersal source spectra ($\mu_{\rm AR} = 19.6\text{--}20.6$ and power-law $S_{\rm AR}\propto \Phi^{-1.9}$), the AR-excluded match collapses onto $q = 0.101\text{--}0.134$ ($85\text{--}89\%$ surface) in C24 and $0.015\text{--}0.050$ ($94\text{--}98\%$ surface) in C25 (while all five fail to reach Table 1 at $1.0\times 10^{20}$ Mx); across kernel exponents $p$, the surface share spans $42.5\text{--}46.8\%$ ($q = 0.47\text{--}0.53$) at $p = 0.0$, $56.7\text{--}64.2\%$ ($q = 0.30\text{--}0.40$) at the empirically measured 2D non-geminate kernel $p_{\rm 2D} \approx 0.28\text{--}0.30$ (reconciling with the direct 2D HMI pipeline's $51\text{--}59\%$ surface, $q \approx 0.31\text{--}0.35$, where zero clumps trigger the 120 G, 80 px mask), and $85.2\text{--}94.3\%$ at $p = 0.5$ (while $p = 1.0$ caps ratios at $\le 1.58\times$).
- **Double-power-law slopes & resolution-shift diagnosis:** Power-law sources ($S_{\rm SSD}\propto\Phi^{-1.75}$, $S_{\rm AR}\propto\Phi^{-1.9}$, $q = 0$) reproduce Noble et al. (2026)'s nearly cycle-invariant small-scale slope ($-1.71 \to -1.76$ at $3\times 10^{18}$ Mx) and high-flux flattening ($-13.82 \to -2.48$ at $3\times 10^{20}$ Mx). In 2D synthetic magnetograms, sparse simulations (~143 elem./$200''\times 200''$) do not shift MDI $\Phi_c$ upward ($1.46 \to 1.35\times 10^{19}$ Mx), whereas dense 450-element lane/unipolar-rosette blending yields partial upward shifts (`MDI/HMI_pre = 1.06–1.61×`, `MDI/true = 2.45–4.33×`).

## Repository Contents

- `solution.md`: Complete technical write-up, derivations, tables, and limitations.
- `result.json`: Structured summary, claim status (`partial`), and verification record.
- `code/`:
  - `01_smoluchowski_model.py`: Coupled bipolar Smoluchowski PDE, RK4/CN8 cross-checks, HMI attribution grids, and active-region cut sensitivity ladder.
  - `02_supergranule_2d_synth.py`: 2D supergranular particle simulation and synthetic HMI/MDI dual-threshold clumping pipeline.
  - `03_make_figures.py`: Generates all 5 figures in `figures/` from saved CSV/NPZ outputs.
  - `04_analytical_and_powerlaw_check.py`: Exact analytical Jacobian linearization, $K_0 S$ scaling check, fixed-step RK4 order test, and power-law DPL tests.
  - `05_resolution_shift_test.py`: Controlled 450-element spatial clustering test (HMI Mod-L, HMI pre-2016, MDI) and interior Jacobian FD verification.
  - `06_robustness_checks.py`: Physical $K_0$ scale, $b_{\rm sat}$ invariance, AR-excluded `kernel_p` & 2D-to-PDE bridge, causal $\tau_{\rm AR}$ lag invariance, Jin+2026 extractor check, and literal 2D `(120 G, 80 px)` mask proxy diagnostic.
  - `07_ar_mask_and_source_checks.py`: Exact analytical Gaussian `(120 G, 80 px)` mask threshold, direct $N=40\to 80\to 160$ grid convergence at the AR-excluded HMI match, 5-source AR dispersal spectrum sensitivity across active-region cuts, and non-circular 2D literal `(120 G, 80 px)` masking on PDE Cycle 25 spectra.
  - `08_2d_mask_survival_pde.py`: Direct 2D `(120 G, 80 px)` survival curves $P_{\rm QR}^{\rm 2D}(\Phi)$ fed into the 371-month PDE (`raw_monthly` and `smoothed_13mo`) plus full-spectrum 2D Jin+2026 extraction of $\Phi_c^{\rm 2D}$ and $d_{\min}^{\rm 2D}$.
- `data/`: Input SILSO V2.0 table (`SN_m_tot_V2.0.csv`) and all generated CSV/NPZ/JSON outputs.
- `figures/`: `fig1_cycle23_25_and_phase.png` through `fig5_analytical_decomposition.png`.

## Offline Reproduction

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python3 code/01_smoluchowski_model.py
python3 code/04_analytical_and_powerlaw_check.py
python3 code/05_resolution_shift_test.py
python3 code/02_supergranule_2d_synth.py
python3 code/06_robustness_checks.py
python3 code/07_ar_mask_and_source_checks.py
python3 code/08_2d_mask_survival_pde.py
python3 code/03_make_figures.py
```
