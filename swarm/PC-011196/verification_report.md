# Verification Report — PC-011196 (Revised Submission)

**Target:** `solution.md`, `README.md`, `result.json`, `ISSUE.md`, `RESPONSE.md`, `chiral_theory.py`, `run_all.py`, `results_summary.json`, `convergence_tables.json`, and `fig1`–`fig5`  
**Verdict:** `partial` (all analytical derivations, numerical outputs, primary-source parameters, Yu 2024 racemization audit, and discrete-molecule stochastic checks across all four modeled networks verified; reproducible in ~315 s on 1 CPU core).

---

## 1. Checks Performed

1. **Single-CPU deterministic reproduction & regression check:** Verified `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u run_all.py` cleanly (~315 s solo on 1 CPU core), with **0 numerical differences** (tolerance `1e-12`) across all analytical/deterministic keys in `results_summary.json`, and verified **bit-for-bit identical** `results_summary.json` (excluding `runtime_s`), `convergence_tables.json`, and SHA-256 identical `fig1`–`fig5` PNGs in an isolated clean-copy run.
2. **Numerical overflow, colored-OU racemization damping, & RNG bias fixes:**
   - Replaced the overflow-prone `decay2 * math.expm1(rate_exp * t1)` expression in `chiral_theory.py` (`hb_2comp_exact_cycle`) with the exact algebraic identity `var_eps_m_unit = 1.0 / (C_mon * p_surv)` (verified to `< 1e-15` relative precision and overflow-free at arbitrarily large $k_{\rm rac} t_1$).
   - Included the exact Compartment 1 racemization damping kernel $e^{-2 k_{\rm rac}(t_1-s)}$ inside the discrete-cycle colored-OU covariance sum (`var_S_norm` -> `snr_th_LL_at_Vmin`) in `chiral_theory.py`, eliminating an `8.1%–21.1%` underestimate of `SNR_LL` at $k_{\rm rac}=1.0\text{–}2.5\times 10^{-6}\text{ s}^{-1}$ (verified to `< 1e-9` vs `dblquad` and `-0.27%` / `-0.60%` vs direct OU-SDE MC; sediment-Ala rows unaffected at `0.00%`).
   - Caught and eliminated a `-5` to `-8 sigma` negative bias in Numba 0.61.2's legacy `np.random.binomial` on the second trinomial count (`N - nL`) by passing `np.random.default_rng(seed)` (`rng.binomial`) into the Numba MC kernels (`_hb2_mc_pairing_check`, `_hb2_mc_full_cycle`, `_hb2_mc_full_cycle_krac`).
3. **Direct discrete-molecule stochastic verification across all four modeled networks (including nonzero monomer racemization):**
   - **Open-flow Frank (Hochberg):** 14-reaction exact Gillespie SSA ($\Omega=500\text{–}64{,}000$, max $|\Delta|=0.0164$; $0.9970\pm 0.0017$ vs $0.9969$ at $\Omega=64{,}000$).
   - **Open-flow Soai ML2 ($R=2$):** Exact Gillespie SSA with nonlinear dimerization equilibrium ($\Omega=8\times 10^6, N_0=16{,}000, n_{\rm runs}=1200$); verifies $h_{ee}=\frac{1}{2} g r_{\rm cat,tot}/C_{\rm prod}$ within $0.6\text{ SE}$ across $g \in \{0.010, 0.020, 0.032\}$ (max $|\Delta|=0.0054$).
   - **HB 1-compartment CSTR (2D biorthogonal eigenvector projection):** 14-reaction exact Gillespie SSA ($\Omega=12{,}800, n_L=339, n_{LL}=368, n_{\rm runs}=1200$); verifies $\ell^\top\mathbf{b}$ and $\ell^\top D_{\rm mat}\ell$ within $0.6\text{ SE}$ across $g \in \{0.010, 0.020, 0.040\}$ (max $|\Delta|=0.0044$).
   - **Mass-balanced catalyst-retaining HB 2-compartment cycle ($k_{\rm rac}=0$):** End-to-end molecule-by-molecule MC ($N_{\rm mon}=N_{\rm dim}=2000, n_{\rm runs}=2500$); all six tested points ($\chi \in \{1.00, 0.94\}$, $\mathrm{SNR} \in \{0.5, 1.0, 2.0\}$) match theory within $0.85\text{ SE}$, and finite-$N$ convergence monotonically approaches exact `0.8413` (`0.8420 +/- 0.0094` at $N_{\rm mol}=8000$).
   - **Mass-balanced HB 2-compartment cycle WITH Compartment 1 monomer racemization ($k_{\rm rac}>0$, exact 2-state CTMC survival/flip draw):**
     - Amplifying partially suppressed regime ($k_{\rm rac}=1.0\times 10^{-6}\text{ s}^{-1}$, $\chi=0.94$, $R=1.27$, $\rho=1.0102$, $N_{\rm mon}=N_{\rm dim}=2000$, $450$ cycles, $n_{\rm runs}=2000$): $\mathrm{SNR}=0.5, 1.0, 2.0$ give $0.6935\pm 0.0103$, $0.8490\pm 0.0080$, $0.9805\pm 0.0031$ vs $0.6915, 0.8413, 0.9772$ (all within $1.05\text{ SE}$), with finite-$N$ convergence across $N_{\rm mol}=1000\text{–}8000$ (`0.8473 +/- 0.0093` at $N_{\rm mol}=8000$).
     - Non-amplifying decay at Yu et al. (2024)'s measured $k_{\rm rac,cat}=1.514\times 10^{-5}\text{ s}^{-1}$ ($N_{\rm mon}=N_{\rm dim}=4000$, $\varepsilon_0=0.20$, $25$ cycles, $n_{\rm runs}=2000$, $g=0$): $\langle\varepsilon_{25}\rangle = 0.0673$ vs linear $0.20\rho^{25}=0.0677$ at $\chi=1.00$ ($\rho=0.9576$) and $0.0709$ vs $0.0707$ at $\chi=0.94$ ($\rho=0.9592$).
     - Mechanistic reversible Compartment 1 Gillespie SSA (`L/D + PL <-> pyr + PM` from `pyr(0)=PM(0)=0`, $K_{\rm rac}=1.0$, $N=2000$, $25$ cycles, $n_{\rm runs}=600$, $\varepsilon_0=0.20$): decays without a sink ($0.1137\pm 0.0016$ vs exact nonlinear ODE $0.1124$ at $\chi=1.00$; $0.1101\pm 0.0016$ vs $0.1109$ at $\chi=0.94$) and amplifies with an in-situ `pyr` sink $k_{\rm rem}=6.0\times 10^{-5}\text{ s}^{-1}$ ($0.2414\pm 0.0019$ vs $0.2420$; $0.2268\pm 0.0017$ vs $0.2271$; all within $0.80\text{ SE}$).
4. **Yu et al. (2024) catalyst-system racemization & summary-consistency audits:**
   - Verified directly from `PMC10873602` (Yu et al. 2024, Table 1, Table 2, text p. 4 following Fig. 4, & Fig. 7) that `L-Ala` ee falls $100\%\to 52\%$ in 6 h with `100 mM LL-PP` ($k_{\rm rac,cat}=1.514\times 10^{-5}\text{ s}^{-1}$), that Fig. 7 (circles) likewise shows ee erosion in `100 mM L-Ala + 100 mM PL + 100 mM LL-PP` without initially added `pyr`/`PM`, and that `LD-Pro-Val` retains $\sim 80\%$ of `LL-Pro-Val` catalytic activity (Table 1 entry 23 vs entry 21, far above our $21\text{–}24\%$ unseparated cutoff at $R=1.27$).
   - Verified analytically and numerically that $R=1.27$ does not amplify at $k_{\rm rac,cat}=1.514\times 10^{-5}\text{ s}^{-1}$ for any $\tau_{\rm eff} > 0$ ($\rho=0.9576$ / $0.9592$ at $\tau_{\rm eff}=1.0$; $\rho_{\rm raw,\max}=0.5247$ / $0.5114$ as $\tau_{\rm eff}\to\infty$), nor after deconvolving constant $k_{\rm rac,cat}$ from Yu 2024 Table 2's 6 h data ($\rho=0.9715$ / $0.9719$). Moreover, a mechanistic reversible Compartment 1 ODE starting from `pyr(0) = PM(0) = 0` with zero direct aldimine racemization confirms that *in-situ* `pyr + PM` buildup prevents amplification for all $K_{\rm rac} < 2.37$ ($\chi=1.00$) or $< 2.70$ ($\chi=0.94$), giving $\rho = 0.9777 / 0.9771$ at $K_{\rm rac} = 1.0$ and requiring an *in-situ* sink $k_{\rm rem} \ge 2.77\text{–}3.33\times 10^{-5}\text{ s}^{-1}$.
   - Removed stale `draft_result.json`, added updated `README.md`, updated `ISSUE.md` (including `### Notes`), and audited all text/JSON/figure files to confirm zero stale Round 0 figures (`1.71e4`, `1.35 yr`, `6.2e-9`, `1.38e6–2.31e6`, `12.3-fold`).
5. **Additional verified physics & algebra checks:** Discrete-cycle colored-OU variance sum (`-0.77%` to `+2.37%`), Compartment 2 finite-conversion ODE (`<= 3.7e-8`) and conditional variance (`<= 3.8%`), nonlinear fixed points and trajectories (`70.5% / 68.0%`, within `1.2–3.7%` of linear $t_{\rm sat}$), discrete-cycle 1D/3D Fourier $V_{\rm eff}$ (`-0.018% / -0.058%`), HB 1-comp CSTR mass conservation (`<= 1.4e-16`), and pathway-specific TS-PVED audit (`solve_ivp` diff `<= 8.7e-5`).

---

## 2. Key Audited Numbers

| Check | Value | Source / Audit | Match? |
|---|---:|---|---|
| Yu (2024) measured `k_rac,cat`, `R=1.27`, `chi=1.00 / 0.94` | `rho = 0.9576 / 0.9592` (no amp) | `yu_racemization_audit` + MC decay | Exact |
| `tau_eff -> inf` upper bound (`R=1.27`, `chi=1.00 / 0.94`) | `rho_raw_max = 0.5247 / 0.5114` | Analytical `Fp_max = 0.2311` | Exact |
| Table 2 6 h deconvolution (`R=1.27`, `chi=1.00 / 0.94`) | `rho = 0.9715 / 0.9719` (no amp) | Matrix-exp coupled ODE `fsolve` | Exact |
| Reversible Comp 1 ODE (`pyr(0)=PM(0)=0`, `R=1.27`) | `K_rac_crit = 2.37 / 2.70`; `K=1`: `rho=0.978/0.977`, `k_rem>=2.77-3.33e-5` (dual `1.29-1.52e-5`) | `solve_ivp` + `brentq` (`reversible_comp1_ode`) | Exact |
| Reversible Comp 1 Gillespie SSA (`K=1`, 25 cyc, `ee0=0.20`) | No sink `0.1137/0.1101` vs `0.1124/0.1109`; sink `6e-5`: `0.2414/0.2268` vs `0.2420/0.2271` | Exact molecule SSA (`<= 0.80 SE` vs NL ODE) | Exact |
| Yu (2024) Table 1 `LD-Pro-Val` heterodimer activity | `alpha_het = 79.5%–81.0%` (`>> 21.2%–24.2%` cutoff) | `yu_table1_ld_pro_val` | Exact |
| Monomer racemization cutoffs (`R=1.27`, `dim=sedAla`) | `3.01e-6 / 2.66e-6 s^-1` (`5.02x / 5.68x`) | `brentq` root of `rho - 1 = 0` | Exact |
| MC with `k_rac = 1.0e-6 s^-1` (`chi=0.94`, `SNR=0.5, 1, 2`) | `0.6935, 0.8490, 0.9805` vs `0.6915, 0.8413, 0.9772` | Exact 2-state CTMC molecule MC (`<= 1.05 SE`, `Generator.binomial`) | Exact |
| MC decay at `k_rac = 1.514e-5 s^-1` (25 cyc, `ee0=0.20`) | `0.0673 / 0.0709` vs `0.0677 / 0.0707` | Exact 2-state CTMC molecule MC (`Generator.binomial`) | Exact |
| Suppressed-`k_rac` HB 2-comp `chi=1.00` (`R=1.27, 1e-10`) | `f=0.0810, rho=1.0209, 15.31 yr, 1.12e4 L, 4.13e-10` | `comp2_cases` + MC (`<= 1.0 SE`) | Exact |
| Suppressed-`k_rac` HB 2-comp `chi=0.94` (`R=1.27, 1e-10`) | `f=0.0762, rho=1.0172, 18.49 yr, 1.02e4 L, 3.20e-10` | `comp2_cases` + MC (`<= 1.0 SE`) | Exact |
| Soai ML2 (`R=2..10`, `1e-10 J/mol`, `10 mL` floor) | `Vmin=5.52e6–9.24e6 L`; `2.35e-6–3.04e-6 J/mol` | `soai_ml2` + Gillespie SSA (`<= 0.6 SE`) | Exact |
| Format check (`python3 check.py submission`) | valid | `{"valid": true, "milestone": "L0", "message": "format ok"}` | Pass |
