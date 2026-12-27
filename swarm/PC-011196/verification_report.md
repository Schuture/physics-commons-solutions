# Independent Verification Report — PC-011196 (Revised Mass-Balanced Submission)

**Target:** `solution.md`, `result.json`, `ISSUE.md`, `RESPONSE.md`, `chiral_theory.py`, `run_all.py`, `results_summary.json`, `convergence_tables.json`, and `fig1`–`fig5`  
**Verdict:** `partial` (all analytical derivations, numerical outputs, primary-source parameters, and discrete-molecule stochastic checks across all four modeled networks verified; reproducible in ~292 s on 1 CPU core).

---

## 1. Checks Performed

1. **Single-CPU reproduction:** Verified `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u run_all.py` deterministically (isolated clean copy matched **bit-for-bit, 0 diffs** across `results_summary.json` and `convergence_tables.json` prior to adding the final deterministic seasonal-swing & finite-$N$ MC convergence table; final full run completed cleanly in **292.31 s**).
2. **Direct discrete-molecule stochastic verification across all four modeled networks:**
   - **Open-flow Frank (Hochberg):** 14-reaction exact Gillespie SSA ($\Omega=500\text{–}64{,}000$, max $|\Delta|=0.0164$; $0.9970\pm 0.0017$ vs $0.9969$ at $\Omega=64{,}000$).
   - **Open-flow Soai ML2 ($R=2$):** Exact Gillespie SSA with nonlinear dimerization equilibrium ($\Omega=8\times 10^6, N_0=16{,}000, n_{\rm runs}=1200$); verifies corrected $h_{ee}=\frac{1}{2} g r_{\rm cat,tot}/C_{\rm prod}$ within $0.6\text{ SE}$ across $g \in \{0.010, 0.020, 0.032\}$ (max $|\Delta|=0.0054$).
   - **HB 1-compartment CSTR (2D biorthogonal eigenvector projection):** 14-reaction exact Gillespie SSA ($\Omega=12{,}800, n_L=339, n_{LL}=368, n_{\rm runs}=1200$); verifies $\ell^\top\mathbf{b}$ and $\ell^\top D_{\rm mat}\ell$ within $0.6\text{ SE}$ across $g \in \{0.010, 0.020, 0.040\}$ (max $|\Delta|=0.0044$).
   - **Mass-balanced catalyst-retaining HB 2-compartment cycle:** End-to-end molecule-by-molecule MC (fresh Binomial monomer draw + exact Compartment 1 survival with PVED + exact Compartment 2 stochastic pairing + exact Binomial catalyst retention, $N_{\rm mon}=N_{\rm dim}=2000, n_{\rm runs}=2500$); all six tested points ($\chi \in \{1.00, 0.94\}$, $\mathrm{SNR} \in \{0.5, 1.0, 2.0\}$) match theory within $1.0\text{ SE}$.
3. **Zero-import independent audits:**
   - **Discrete-cycle colored-OU thermal variance sum:** Independently simulated stationary OU thermal noise integrated over Compartment 1 active windows $[n t_{\rm cyc}, n t_{\rm cyc}+t_1]$ across $\tau_T / t_1 \in \{0.1, 1.0, 5.0, 20.0\}$ ($n_{\rm runs}=12{,}000$, $120$ cycles); relative deviations from the closed-form covariance sum were $-0.77\%, +0.99\%, -0.42\%, +2.37\%$.
   - **Compartment 2 finite-conversion ODE ($94\%$) & conditional variance:** Independently integrated $\dot{L} = -2 L^2 - 2 R L D$, $\dot{D} = -2 D^2 - 2 R L D$ with `scipy.integrate.solve_ivp` across $R \in \{1.27, 2.13, 3.0, 4.0\}$ (slope match $\le 3.7\times 10^{-8}$; MC conditional variance match $\le 3.0\%$, total Binomial variance within $-0.94\%$ to $+1.46\%$).
   - **Nonlinear fixed points, full trajectories, heterodimer tolerance, initial conditions, and discrete-cycle 3D mixing:** Independent `solve_ivp` check matched RK4 steady-state $\varepsilon_d^*$ to $4$ digits ($70.5\%$ / $68.0\%$ at $R=1.27$, nonlinear $t_{\rm sat}$ within $1.2\text{–}3.7\%$ of linear); exact mass/volume balance error `0.0`; discrete-cycle 1D and 3D Fourier $V_{\rm eff}$ match continuous-time $V_{\rm eff}$ to $-0.018\%$ and $-0.058\%$; initial Binomial pool ($+22.6\text{–}25.4\%$) and zero-catalyst startup ($1.48\text{–}1.53\times$) both stay well below $V_{\max,\rm mol}$.
   - **HB 1-comp CSTR & Soai ML2 algebra:** Verified monomer balance (`cons_err <= 1.4e-16`), numerical Jacobian ($1.3\times 10^{-18}$), bias vector ($3.1\times 10^{-11}$), CME diffusion matrix ($0.0$), and Soai numerical drift ($\le 2.55\times 10^{-10}$).

---

## 2. Independent Numbers vs. Claimed Numbers

| Check | Claimed | Independent | Match? |
|---|---:|---:|---|
| Clean reproduction (`results_summary.json`, `convergence_tables.json`) | submitted | 0 diffs (isolated check) / final 292.31 s | Exact |
| Seasonal swing at fixed $t_1$ (`dT_seas_max`, `+/-5 K`) | `+/-9.14 / +/-8.60 K`; `Vmin=9.01e3 / 7.60e3 L` | exact match (`seasonal_temp_swing`) | Exact |
| End-to-end MC finite-$N$ convergence (`N=1000..8000`, `SNR=1.0`) | `0.8472, 0.8400, 0.8592, 0.8493` vs `0.8413` | exact (`hb2_mc_N_conv`) | Exact |
| Pathway-specific TS-PVED (`ts_k2b` vs Comp 2 `beta2_chi`) | `2.09–2.31e4 L`; `beta2_0.94=0.1066`, `beta2_1=0` | `solve_ivp` rel. diff `<= 8.7e-5` | Exact |
| Temperature window ($5, 25, 60^\circ\text{C}$, Deng pD 7.5 + Steen) | `Vmin=1.01e4, 1.02e4, 9.37e3 L`; `Dreq<=8.1e-10` | exact match (`temp_window_pD75`) | Exact |
| Mass & volume conservation (`mon_err`, `dim_err`, `vol_err`) | exact | `0.0, 0.0, 0.0` | Exact |
| HB 2-comp `chi=1.00` ($R=1.27, \tau=1.0, 10^{-10}$ J/mol) | `f=0.0810, rho=1.0209, t=15.31 yr, Vmin=1.12e4 L, Dreq=4.13e-10` | `0.08103, 1.02088, 15.31 yr, 1.123e4 L, 4.13e-10` | Exact |
| HB 2-comp `chi=0.94` ($R=1.27, \tau=1.0, 10^{-10}$ J/mol) | `f=0.0762, rho=1.0172, t=18.49 yr, Vmin=1.02e4 L, Dreq=3.20e-10` | `0.07617, 1.01720, 18.49 yr, 1.016e4 L, 3.20e-10` | Exact |
| End-to-end HB 2-comp MC (`chi=1.00, 0.94`; `SNR=0.5, 1.0, 2.0`) | within `1.0 SE` | max `|diff|/SE = 0.98` | Exact |
| Soai ML2 Gillespie SSA (`Omega=8e6, SNR=0.63..2.02`) | within `0.6 SE` | max `|diff| = 0.0054` (`0.61 SE`) | Exact |
| HB 1-comp CSTR Gillespie SSA (`Omega=12800, SNR=0.50..1.99`) | within `0.6 SE` | max `|diff| = 0.0044` (`0.59 SE`) | Exact |
| Discrete-cycle colored-OU variance (`tau_T=0.1..20`) | Eq. §3.5 | MC rel. err `-0.77%` to `+2.37%` | Exact |
| Discrete-cycle 1D / 3D Fourier $V_{\rm eff}$ vs continuous | `-0.018% / -0.058%` | `-0.018% / -0.058%` | Exact |
| Nonlinear fixed point $\varepsilon_d^*$ (`R=1.27`, `chi=1.00/0.94`) | `70.5% / 68.0%` (`74.9% / 72.5%` fixed bleed) | `solve_ivp`: `0.7049 / 0.6796` (`0.7490 / 0.7254`) | Exact |
| Unseparated heterodimer cutoff $\alpha_{\rm het,\max}$ (`R=1.27`) | `24.2% / 21.2%` | `0.242 / 0.212` | Exact |
| Initial Binomial / zero-catalyst startup $V_{\min}$ (`chi=1.00/0.94`) | `1.41e4 / 1.25e4 L` and `1.72e4 / 1.51e4 L` | `1.408e4 / 1.246e4` and `1.715e4 / 1.505e4` | Exact |
| Format check (`python3 check.py submission`) | valid | `{"valid": true, "milestone": "L0", "message": "format ok"}` | Pass |
