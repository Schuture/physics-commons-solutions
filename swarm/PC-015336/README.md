# PC-015336: Nonequilibrium Survival of the Fourth Proton Factorial-Cumulant Dip

Self-contained code, data, figures, and full write-up ([solution.md](solution.md)) analyzing how slow critical fluctuations of the conserved baryon ($n$) and energy ($\epsilon$) densities followed by maximum-entropy particlization (`arXiv:2508.19237v2`, Eqs. (32) and (45)) modify the sign, amplitude, and freeze-out $\mu_B$ position of the equilibrium negative dip and positive peak of $\widehat{\Delta}\omega_{4p}$ for direct Boltzmann protons.

## Summary of Main Results (with Bjorken Expansion Dilution in Model II)

All results below use exact Eq. (32c) of `arXiv:2508.19237v2`, the 3D Ising-mapped QCD equation of state ($T_c = 89.9271\text{ MeV}$, $\alpha_1 = 16.6141^\circ$), and the 433-species Boltzmann HRG baseline (`tf_pdg2020.dat`). At the benchmark mapping $(w=1, \rho=1, \Delta T_f=4\text{ MeV})$, the equilibrium baseline has a negative dip of **$-0.5586$ at $\mu_B = 475\text{ MeV}$** and a positive peak of **$+18.2926$ at $\mu_B = 555\text{ MeV}$** ($+1.0927$ at $620\text{ MeV}$).

### 1. Non-conserved relaxation (`Model Ia`, `Model Ib`, and `Model II` Model A)
- **Model Ia (2D coupled $(\delta\epsilon,\delta n)$ isotropic relaxation, $z=3$, HRG isentrope, $\tau_0 = 0.05\text{--}2.0\text{ fm}$):** The pre-peak dip always survives, deepens up to $5.13\times$ (**$-0.5912\text{ to }-2.8631$**), and shifts right to **$475\text{--}555\text{ MeV}$**; the peak shifts right to **$555\text{--}620\text{ MeV}$** with non-monotonic amplification (**$+30.15\text{ to }+210.82$**, $1.65\text{--}11.52\times$).
- **Model Ib (2D coupled slow specific-entropy $m=s/n$ and fast pressure $p$, $\tau_p = 0.2\text{--}0.5\text{ fm}$):** The pre-peak dip deepens up to $22.5\text{--}23\times$ (**$-1.2506@490\text{ to }-12.9378@560\text{ MeV}$**), while the peak shifts right to **$570\text{--}610\text{ MeV}$** at **$+110.49\text{ to }+188.22$** ($6.04\text{--}10.29\times$).
- **Model II Model A control (non-conserved, $D_0 = 1.0\text{ fm}$, $\Delta\eta = 1.0$):** A negative pre-peak dip survives even on the identical Bjorken-diluted target (**$-0.1311$ at $480\text{ MeV}$**, peak **$+26.26$ at $570\text{ MeV}$**; per-volume target gives $-0.5749@490\text{ MeV}$, peak $+40.81@570\text{ MeV}$).
- Non-conserved memory also creates a dip in the equilibrium no-dip case $\Delta T_f = 6\text{ MeV}$ ($+0.107@430 \to -0.066@450$ in Ia, $-0.548@480$ in Ib).

### 2. Conserved 1+1D Bjorken Model H with expansion dilution (`Model II`, $u_{\rm crit}$ / `v_dual` projection)
Evolving the freeze-out-normalized conserved rapidity density $\tilde{\psi}(\tau,\eta) = (\tau/\tau_f)\delta\psi(\tau,\eta)$ toward Bjorken-diluted equilibrium cumulants $\tilde{c}_k^{\rm eq}(\tau) = (\tau/\tau_f)c_k^{\rm eq}(T,\mu)$ ($k=2,3,4$) with exact conservation $\Gamma_H(0)=0$ yields:
- **Benchmark ($w=1, \rho=1, \Delta T_f=4\text{ MeV}$, $D_0 = 0.5\text{--}4.0\text{ fm}$ at $\Delta\eta = 1.0$, plus $\Delta\eta = 0.5, 2.0$ at $D_0 = 1.0\text{ fm}$, HRG isentrope and const-$\mu$, with or without Ornstein–Zernike factor):**
  - **Negative dip absent across the entire scan $\mu_B \in [300, 650]\text{ MeV}$:** strictly positive everywhere, with pre-peak minima **$+0.074\text{ to }+0.292$** and global minima **$+0.074\text{ to }+0.277$** ($+0.903$ at $\mu_B = 475\text{ MeV}$ for $D_0=1.0\text{ fm}, \Delta\eta=1.0$, where $R_{234} = (0.432, 0.010, 0.069)$). (As shown in Sec. 3 below, removal of the $440\text{--}475\text{ MeV}$ equilibrium dip holds across all conserved 1+1D realizations, while strict positivity at $555\text{--}620\text{ MeV}$ is specific to this $u_{\rm crit}$ projection.)
  - **Main peak stays at $550\text{--}570\text{ MeV}$ with suppressed height:** **$+7.24\text{ to }+8.48$** on the HRG isentrope (**$+7.24\text{ to }+8.52$** including const-$\mu$; $0.40\text{--}0.47\times$ equilibrium).
  - **Values at $\mu_B = 555\text{ MeV}$:** **$+7.14\text{ to }+8.37$** on the HRG isentrope (**$+7.09\text{ to }+8.42$** including const-$\mu$; $+7.904$ at $D_0=1.0\text{ fm}, \Delta\eta=1.0$, where $R_{234} = (0.564, 0.055, -0.031)$).
  - **No post-peak negative trough:** remains positive above the peak (at $610\text{ MeV}$: **$+0.587$** for $D_0=0.5\text{ fm}$, **$+1.258$** for $D_0=1.0\text{ fm}$, **$+3.507$** for $D_0=2.0\text{ fm}$, **$+5.520$** for $D_0=4.0\text{ fm}$, and **$+6.993$** for $D_0=1.0\text{ fm}, \Delta\eta=0.5$).
  - **Subdominant shoulder at $\mu_B = 620\text{ MeV}$:** **$+0.33\text{ to }+6.82$** ($+0.332$ for $D_0=0.5$, $+2.139$ for $D_0=1.0$, $+4.016$ for $D_0=2.0$, $+4.533$ for $D_0=4.0$ at refined $\Delta k=1.0$, $+6.815$ for $D_0=1.0,\Delta\eta=0.5$, and $+1.763$ for $D_0=1.0,\Delta\eta=2.0$), always below the main $550\text{--}570\text{ MeV}$ peak.
- **Additional $(w, \rho, \Delta T_f)$ mappings ($D_0 = 1.0\text{ fm}, \Delta\eta = 1.0$):**
  - **Globally stable, full backreacted $(w=20, \rho=0.5, \Delta T_f=4\text{ MeV})$:** **strictly positive across the entire scan** (min **$+0.010$ at $300\text{ MeV}$**, **$+0.053$ at $580\text{ MeV}$**, peak **$+0.158$ at $530\text{ MeV}$**; no surviving dip).
  - **$(5, 0.5, 4)$ and $(5, 1, 4)$:** strictly positive for $(5, 0.5, 4)$ (min $+0.018@410\text{ MeV}$, peak $+1.29@550\text{ MeV}$); pre-peak dip removed for $(5, 1, 4)$ ($+0.077@300\text{ MeV}$, peak $+0.684@520\text{ MeV}$, tiny post-peak undershoot $-0.090@600\text{ MeV}$).
  - **$(1, 0.5, 4)$:** among the mappings with an equilibrium dip, **the only case retaining a shallow pre-peak negative dip** — its $530\text{ MeV}$ equilibrium dip ($-0.139$) turns positive ($+0.527$ at $(17,16,100)$, $+0.528$ on the scan grid), while stronger suppression of the positive $-6\widehat{\Delta}H_3\bar H_3$ term ($R_3 = 0.141$) relative to the negative $\Delta H_2$ terms ($R_2 = 0.407$) produces a shallow left-shifted pre-peak dip (**$-0.107$ at $500\text{ MeV}$**, peak $+13.13$ at $570\text{ MeV}$).
  - **No-dip equilibrium controls:** $(1, 1, 6)$ stays strictly positive ($+0.228@310\text{ MeV}$, global min $+0.185@650\text{ MeV}$, peak $+2.80@530\text{ MeV}$); $(20, 2, 4)$ shows a weak negative conservation-lag excursion (global min $-0.132@570\text{ MeV}$, $-0.078\text{ to }-0.083$ at $600\text{ MeV}$, positive max $+0.015@430\text{ MeV}$).

### 3. Projection and 2D-coupling scope (`solution.md` Sec. 5.4, `fig5_projection_2d_check.png`)
- **Strict positivity across $555\text{--}620\text{ MeV}$ is specific to the $u_{\rm crit}$ (`v_dual`) projection.**
- Comparing single-mode `v_dual` against (i) pure Ising ordering-field evolution (`h_proj`), (ii) exact coordinate-invariant 2D coupled $(\delta\epsilon, \delta n)$ isotropic conserved 1+1D Model H (`2D_sing` and `2D_tot_loc`), and (iii) exact 2D coupled conserved hydrodynamic $m/p$ (`2D_hydro_mp`, slow conserved $m=s/n$ at $\Gamma_H$ and fast pressure $p$ at $\tau_p = 0.2\text{ fm}$) confirms that **removal of the $440\text{--}475\text{ MeV}$ equilibrium dip ($+0.28\text{ to }+1.07$) and strong suppression at $555\text{ MeV}$ are robust across all five conserved 1+1D realizations**.
- In `v_dual`, a $3.68^\circ$ tilt between $u_{\rm crit}$ and the pure Ising $h$-field leaves $+8.29$ of bare $h^4$ static in the orthogonal `crit^3 perp^1` remainder at $555\text{ MeV}$; eliminating that static leakage (`h_proj`, `2D_sing`, `2D_tot_loc`, `2D_hydro_mp`) drives $\widehat{\Delta}\omega_{4p}$ negative across **$555\text{--}590\text{ MeV}$** (right-shifted dip **$-1.45\text{ to }-3.99$**; $-3.38$ at $570\text{ MeV}$ in `2D_hydro_mp`) before peaking near **$620\text{ MeV}$** ($+8.36, +69.3, +28.9, +38.5$ at $D_0 = 1\text{ fm}$). On globally stable full-backreacted $(20, 0.5, 4)$, `2D_hydro_mp` likewise remains strictly positive ($+0.081\text{ to }+0.310$).

### 4. Key Verification Highlights (`solution.md` Sec. 5)
- **Bjorken ideal-gas dilution checks:** At $\mu_B = 475\text{ MeV}$, 433-species HRG baryon density $n_B$ on its own isentrope yields $R_{234} = (1.0044, 1.0087, 1.0089)$ with $\tau/\tau_f$ (vs $(2.6259, 5.9206, 7.4751)$ without dilution), and an exact $1/\tau$ Boltzmann ideal gas gives $(1, 1, 1)$ to $10^{-15}$ (`cons_err_k0 = 0.0`).
- **Independent solvers:** `scipy.integrate.solve_ivp('Radau')` agrees with the Bjorken-diluted Model II ODE stepper to $<10^{-5}$; compiled C++ 1+1D conserved stochastic Langevin PDE (`stoch_check.cpp`, $N_{\rm ens} = 50{,}000$) matches exact discrete-box pure diffusion to $<1\%$ (`max_cons <= 6.8e-15`) and confirms the HRG ideal-gas dilution check; exact 1D nonlinear Fokker–Planck PDE quantifies non-conserved mean-$\langle M\rangle$ lag across $h(\tau)=0$.
- **Scope:** Full 3+1D coupled conserved $(\delta\epsilon, \delta n, \mathbf{g})$ hydrodynamics with non-Gaussian loop feedback, resonance feed-down decays, quantum statistics, and lattice-QCD regular pressure remain open.

## Files

- `solution.md` — Complete technical report, derivations, tables, convergence studies, and discussion.
- `result.json` — Structured claim, verification summary, and caveats.
- `ising_eos.py`, `tf_pdg2020.dat` — Exact degree-4 Taylor-jet 3D Ising-mapped EoS, Bessel-exact 433-species Boltzmann HRG, and maximum-entropy freeze-out (Eqs. (32) and (45)).
- `solve_pc015336.py` — Dynamical solvers (Models Ia, Ib, Bjorken-diluted Model II single-mode `v_dual`, `h_proj`, exact 2D coupled `2D_sing`/`2D_tot_loc`/`2D_hydro_mp`, and 1D nonlinear Fokker–Planck PDE).
- `finish_pc015336.py` — Complete reproducible runner generating `pc015336_results.json`, `traj_475.csv`, `traj_555.csv`, convergence tables, C++ stochastic cross-checks, and extended diagnostics.
- `stoch_check.cpp`, `traj_475.csv`, `traj_555.csv` — Independent C++ 1+1D conserved stochastic Langevin PDE cross-check with Bjorken-diluted couplings.
- `make_figures.py`, `pc015336_results.json`, `fig1_model_I_w4p.png` – `fig5_projection_2d_check.png` — Data and figure generation scripts.

## Reproduction

Run on 1 CPU core (~35 min for all scans, baseline audit, convergence tables, extended 2D/Radau checks, and C++ stochastic cross-checks; ~5 s for figures):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 finish_pc015336.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 make_figures.py
```
