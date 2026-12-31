# PC-015422: Magnetized Boundary-Layer Wind from the Earth–Protolunar Disk

Reproducible code, data, and analysis for **PC-015422** (*Angular-momentum loss through a magnetized wind from the Earth–protolunar disk boundary layer*), evaluating a steady, axisymmetric 1D polytropic Weber–Davis / Sakurai flux-tube ($B_r \propto r^{-s}$, $s\in[2,3]$) and Matt & Pudritz (2008) dipolar/quadrupolar sub-Keplerian boundary-layer (BL) wind coupled to Stewart M-ANEOS forsterite vapor thermodynamics, multi-species chemical-equilibrium ionization and non-ideal MHD (Ohmic, Hall, ambipolar) diffusivities, a thermodynamically consistent polytropic-enthalpy BL power budget ($E_{\rm lift} = h_0 v_{K0}^2 = \frac{\Theta_0}{\gamma-1}v_{K0}^2$), and an adaptive Filippov sliding-mode Earth–disk angular-momentum integrator.

## Reproduction

Run inside this directory (`numpy`, `scipy`, `pandas`, `matplotlib`):

```bash
python3 -u run_all.py && python3 -u make_figures.py
```

Optional direct exact-Weber–Davis-coupled ODE cross-check (bypasses the algebraic lever-arm scaling):

```bash
python3 -u verify_exact_wd_ode.py
```

## Summary of Main Results

All headline floors, temperature thresholds, and critical fields are **conditional on the assumed boundary-layer radius $R_{\rm BL}$, proto-Earth moment of inertia $I_\oplus$, and impact-case initial state $(L_0, M_{D0}, r_{D0})$** (see `solution.md` §2.5, §4.2–§4.5).

### 1. Failure of $B_{p,0} \le 8\text{ kG}$ Shear-Amplified Fields ($\alpha=0.05$, $\gamma=1.15$, $T_{\rm BL}=10\text{ kK}$, $f_w=0.5$, $\epsilon_w=1.0$)
- Under the consistent strict-enthalpy BL power budget at nominal radii ($R_{\rm BL}=1.15, 1.30, 1.50\,R_\oplus$) and nominal inflated-body inertias $I_\oplus = I_{\rm frac}M_\oplus R_{\rm BL}^2$ ($1.36, 1.44, 1.94, 2.72\,I_{\oplus,\rm pres}$; actual initial spin periods $P_{\oplus,0}=8.33, 3.28, 5.05, 6.22\text{ h}$):
  - **Ćuk–Stewart** ($L_0=2.2\,L_{\rm EM}, 1.15\,R_\oplus, 1.44\,I_{\oplus,\rm pres}$): $8\text{ kG}$ removes **$0.0278\,L_{\rm EM}$** ($1.3\%$ of $L_{\rm tot}$), of which **$0.0196\,L_{\rm EM}$** is unmagnetized mass loss ($B=10^{-3}\text{ G}$) and only **$0.0082\,L_{\rm EM}$** ($0.37\%$) is magnetic torque boost.
  - **Half-Earths** ($2.3\,L_{\rm EM}, 1.30\,R_\oplus, 1.94\,I_{\oplus,\rm pres}$): **$0.0327\,L_{\rm EM}$** ($1.4\%$).
  - **Synestia** (1D BL proxy, $2.7\,L_{\rm EM}, 1.50\,R_\oplus, 2.72\,I_{\oplus,\rm pres}$): **$0.0491\,L_{\rm EM}$** ($1.8\%$).
  - **Canonical** ($1.0\,L_{\rm EM}, 1.15\,R_\oplus, 1.36\,I_{\oplus,\rm pres}$): **$0.0000\,L_{\rm EM}$** (below the launching barrier).
- Crediting $4{,}000\text{ K}$ inflow enthalpy raises the $8\text{ kG}$ removal only to **$0.0339\text{–}0.0585\,L_{\rm EM}$** (real $\Gamma_{\rm ad}=1.20$ vapor credit) or **$0.0370\text{–}0.0633\,L_{\rm EM}$** (polytropic credit); EOS-derived $T_{\rm BL}$ + $1{,}600\text{ K}$ freeze-out gives **$0.0349\text{–}0.0590\,L_{\rm EM}$**.
- Lowering inertia to **present-Earth $I_\oplus = 1.0\,I_{\oplus,\rm pres}$** ($P_{\oplus,0}=2.28, 2.60, 2.64\text{ h}$) reduces $8\text{ kG}$ removal further to **$0.0194, 0.0185, 0.0004\,L_{\rm EM}$** (`0.0031 L_EM` for synestia at $1.2\,I_{\oplus,\rm pres}$; `0.0225 L_EM` for canonical) because faster spin lowers $L_{\rm BL}\propto(\Omega_K-\Omega_\oplus)^2$.

### 2. Self-Quenching Floor $L_{\rm floor}(R_{\rm BL}, I_\oplus)$ & Temperature Thresholds ($\gamma=1.15$ and $\gamma=1.20$, $\mu=28$)
- **Nominal radii & nominal $I_\oplus = I_{\rm frac}M_\oplus R_{\rm BL}^2$** ($T_{\rm BL}=10\text{ kK}, \gamma=1.15$):
  - Ćuk–Stewart ($1.15\,R_\oplus, 1.44\,I_{\oplus,\rm pres}$): **$L_{\rm floor}=1.172\,L_{\rm EM}$** (1 MG RK4: `1.171`), $T_{\rm BL,crit}=11.7\text{ kK}$ ($14.9\text{ kK}$ at $\gamma=1.20$).
  - Half-Earths ($1.30\,R_\oplus, 1.94\,I_{\oplus,\rm pres}$): **$1.405\,L_{\rm EM}$** (1 MG RK4: `1.404`), $T_{\rm BL,crit}=13.8\text{ kK}$ ($17.6\text{ kK}$ at $\gamma=1.20$).
  - Synestia ($1.50\,R_\oplus, 2.72\,I_{\oplus,\rm pres}$): **$1.409\,L_{\rm EM}$** (1 MG RK4: `1.408`), $T_{\rm BL,crit}=13.3\text{ kK}$ ($17.0\text{ kK}$ at $\gamma=1.20$).
- **Dependence on $R_{\rm BL}\in[1.00, 1.75]\,R_\oplus$** (with $I_\oplus=I_{\rm frac}M_\oplus R_{\rm BL}^2$, `rbl_dependence.csv`): Ćuk–Stewart drops across `1.268, 1.172, 1.065, 0.911, 0.731 L_EM` ($T_{\rm BL,crit}=13.1\text{–}8.3\text{ kK}$, crossing $1\,L_{\rm EM}$ at $1.39\,R_\oplus$; at $1.50\text{–}1.75\,R_\oplus$ reaching $1\,L_{\rm EM}$ still requires $B_{p,\rm crit}=73.7\text{–}61.7\text{ kG}$ monopole / $167.2\text{–}146.9\text{ kG}$ dipole). Half-Earths (`1.624–1.022 L_EM`) and Synestia (`1.827–1.169 L_EM`) remain $>1\,L_{\rm EM}$ across $1.00\text{–}1.75\,R_\oplus$.
- **Dependence on $I_\oplus / I_{\oplus,\rm pres}\in[1.0, I_{\rm nom}/I_{\oplus,\rm pres}]$** (`inertia_dependence.csv`, compared against Lock & Stewart 2017 `arXiv:1705.07858`, where heated/oblate and stratified planets span $\sim 1.18\text{–}1.6\,I_{\oplus,\rm pres}$, up to $\sim 2.1\,I_{\oplus,\rm pres}$ for hot unstratified $S=6.5$ bodies):
  - At nominal radii and $\gamma=1.15, 10\text{ kK}$, $L_{\rm floor}$ crosses $1.0\,L_{\rm EM}$ at $I_\oplus/I_{\oplus,\rm pres} = 1.163$ (CS), $1.017$ (HE), and $1.254$ (Synestia).
  - Using **present-Earth inertia ($1.0\,I_{\oplus,\rm pres}$)** lowers the 1 MG RK4 end values to **$0.898, 0.992, 0.929\,L_{\rm EM}$** ($T_{\rm BL,crit}=8.7, 9.9, 8.7\text{ kK}$; `synestia` starts at the $0.98\,\Omega_K$ breakup cap at $2.465\,L_{\rm EM}$ rather than $2.7\,L_{\rm EM}$), yet reaching $1.0\,L_{\rm EM}$ at $\alpha=0.05$ still requires **$B_{p,\rm crit}=134.8, 129.9, 149.5\text{ kG}$** (`133.3 kG` for synestia at $1.2\,I_{\oplus,\rm pres}$) for split-monopole and **$267.3\text{–}825.1\text{ kG}$** for a dipole (scaling as $\alpha^{1/2}$, `alpha_scaling_present_earth.csv`). At M-ANEOS pure-vapor $\gamma=1.20, 10\text{ kK}$ (`1.077, 1.146, 1.057 L_EM`), or at compact present-Earth ($R_{\rm BL}=1.00\,R_\oplus, I_\oplus=1.0\,I_{\oplus,\rm pres}$: `1.190, 1.491, 1.640 L_EM`), all three scenarios stay above $1.0\,L_{\rm EM}$.
  - Under a **Lock & Stewart (2017)-calibrated two-zone differentiated inertia** $I_{\rm LS}(R_{\rm BL}) = I_{\oplus,\rm pres}[0.5 + 0.5(R_{\rm BL}/R_\oplus)^2]$ (`ls_twozone_rbl.csv`, matching Lock & Stewart 2017 within $3.6\%$ across $1.00\text{–}1.80\,R_\oplus$), nominal-radius floors are `0.999, 1.144, 1.103 L_EM` ($P_{\oplus,0}=2.65, 3.50, 3.71\text{ h}$), $1\,L_{\rm EM}$ crossovers move to `1.15, 1.47, 1.63 R_E` ($\gamma=1.15$) and `1.36, 1.75, 1.91 R_E` ($\gamma=1.20$), yet across $1.00\text{–}1.75\,R_\oplus$, $8\text{ kG}$ removes only `0.019–0.064 L_EM` and reaching $1\,L_{\rm EM}$ at $\alpha=0.05$ still needs `65.7–128.4 kG` monopole (`131.3–262.3 kG` dipole) at $\gamma=1.15$ or `84.6–288.7 kG` monopole at $\gamma=1.05$.

### 3. Near-Isothermal Escape Hatch ($\gamma=1.05$, $T_{\rm BL}=10\text{ kK}$, $\alpha=0.05$, Strict Enthalpy Cap)
- **Nominal radii & inertias:** Split-monopole $B_{p,\rm crit} = \mathbf{159.0\text{ kG}}$ (Ćuk–Stewart, $1.15\,R_\oplus, 1.44\,I_{\oplus,\rm pres}$), **$153.0\text{ kG}$** (Half-Earths, $1.30\,R_\oplus, 1.94\,I_{\oplus,\rm pres}$), and **$136.0\text{ kG}$** (Synestia, $1.50\,R_\oplus, 2.72\,I_{\oplus,\rm pres}$) — or **$132.1\text{–}154.2\text{ kG}$** (real-vapor $4\text{ kK}$ inflow credit) / **$119.9\text{–}139.8\text{ kG}$** (polytropic $4\text{ kK}$ inflow credit). Dipolar raises $B_{p,\rm crit}$ to **$495.7\text{–}585.4\text{ kG}$**, super-radial $s=3$ to **$568.4\text{–}654.0\text{ kG}$**, and quadrupolar to **$6.56\text{–}8.13\text{ MG}$**.
- **At present-Earth inertia ($1.0\,I_{\oplus,\rm pres}$):** Split-monopole $B_{p,\rm crit}$ rises to **$172.7, 166.8, 192.9\text{ kG}$** (`171.6 kG` for synestia at $1.2\,I_{\oplus,\rm pres}$). Replacing the fixed-$f=0.1$ Matt & Pudritz (2008) dipolar fit with the spin-dependent Matt et al. (2012, `arXiv:1206.2354` Eqs. 6–7) scaling raises dipolar $B_{p,\rm crit}$ by **$1.31\text{–}3.11\times$** across all inertias (`765–846 kG` nominal $\gamma=1.05$, `536–2,497 kG` at $1.0\,I_{\oplus,\rm pres}, \gamma=1.15$, `1,023–4,796 kG` at $1.0\,I_{\oplus,\rm pres}, \gamma=1.05$), confirming that MP08 dipolar critical fields are conservative lower bounds.

### 4. Non-Ideal MHD Streamline Decoupling & Toroidal Tower Bound
- Across 108 Weber–Davis streamlines (`77` converged), only **`23/77` (`30%`)** remain coupled ($\mathrm{Re}_{M,\rm eff}\ge 10$) to $r_A$, and in all 23 coupled solutions Hall and ambipolar diffusivities exceed Ohmic ($\eta_H/\eta_O\in[3.95, 4.34\times 10^3]$, $\eta_A/\eta_O\in[1.38, 2.65\times 10^6]$).
- A purely toroidal $B_\phi=8\text{ kG}$ field exerts zero net torque; even for $B_p/B_\phi=1$ across $4\pi R_{\rm BL} H_{\rm BL}$ ($R_{\rm BL}=1.15\,R_\oplus, H_{\rm BL}=0.25\,R_{\rm BL}$), $\Delta L_{200\rm hr}=0.0131\,L_{\rm EM}$ ($\Delta L_{1\rm yr}=0.0575\,L_{\rm EM}$ at $B_p/B_\phi=0.1$).

## Scope

Results apply strictly to steady axisymmetric 1D sub-Keplerian boundary-layer winds; Keplerian Blandford–Payne hot-disk winds, 3D unsteady non-ideal MHD, toroidal magnetic-tower eruptions, and self-consistent wind heating remain open.

## Files

- `solution.md`: full methods, literature comparison, verification benchmarks, results, and open questions.
- `result.json`, `ISSUE.md`, `RESPONSE.md`: structured claim summary, platform issue text, and review reply.
- `eos_vapor.py`, `forsterite_vapor_cache.npz`: Stewart M-ANEOS forsterite vapor EOS interpolator.
- `ionization_nimhd.py`: multi-species chemical-equilibrium ionization/dissociation, polar-SiO scattering, and Ohmic/Hall/ambipolar diffusivities.
- `weber_davis.py`: exact trans-magnetosonic 1D Weber–Davis and flux-tube ($B_r\propto r^{-s}$) solver.
- `disk_wind_evolution.py`: coupled Earth–disk angular-momentum integrator with consistent enthalpy power cap and Filippov sliding mode.
- `run_all.py`, `make_figures.py`, `verify_exact_wd_ode.py`: end-to-end driver, figure generator, and exact-WD ODE verifier.
- `results.json`, `*.csv`, `fig1`–`fig5`: all generated tables, diagnostics, and figures (`inertia_dependence.csv`, `initial_state_sensitivity.csv`, `ls_twozone_rbl.csv`, `alpha_scaling_present_earth.csv`, and `fig5_inertia_dependence.png` document the moment-of-inertia, two-zone Lock & Stewart, and initial-state sweeps).
