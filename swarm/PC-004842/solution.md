# PC-004842: Self-Consistent Core Toroidal Rotation in the 15 MA ITER Baseline Plasma

**Candidate verdict:** `partial` (verified, converged 4-channel coupled 1D transport modeling + exact vector-graphics reconciliation of `arXiv:2511.03336` and `arXiv:2512.23682` + empirical bounds from 2026 DIII-D/AUG/EM-gyrokinetic studies; **not** a first-principles global nonlinear gyrokinetic residual-stress $\Pi_{\rm res}$ prediction for ITER, which requires $\sim 6\times 10^4$ GPU node-hours per run).

---

## 1. Executive Summary & Reconciliation Verdict

We address the open discrepancy between reduced ITER rotation predictions (Chrystal/Luda reaching $v_{\rm tor}\approx 120\,\mathrm{km/s}$ and `arXiv:2512.23682` TGYRO) and fixed-profile global electrostatic (ES) gyrokinetics (`arXiv:2511.03336` Sec. 8, reporting almost no change in fluxes when replacing QLK $\Pr=1$ rotation by Chrystal/Luda). Combining exact vector-graphics extraction from both primary papers, parameter bounds from three 2026 papers (`2607.15484v2`, `2603.04709v2`, `2608.02763v1`), and a verified, $C^\infty$-regularized 4-channel steady-state 1D solver $(T_i, T_e, n_e, \Omega_\phi)$ (`169/169` scan cases converged to residual $\le 10^{-10}$, energy conservation $\sim 10^{-11}$):

1. **Vector-graphics audit uncovers a major discrepancy inside `arXiv:2512.23682` (`Section5_Rotation.tex` vs its own PDFs):**
   - The text describes *"rigid shifts"* of $\Omega_{\rm rot,0} = 0, 10, 20, 30\,\mathrm{krad/s}$ with $|R\,\partial\Omega_\phi/\partial r|\lesssim (3\text{--}5)\times 10^4\,\mathrm{s}^{-1}$ and a $P_{\rm sep}$ variation of *$\lesssim 20\%$*.
   - Direct vector extraction of `Rotation_frequency_profiles_nozero.pdf` shows the plotted profiles are **multiplicatively scaled** (`r20/r10 = 2.000`, `r30/r10 = 3.000` everywhere; $\Omega(0.9)/\Omega(0)=0.158$, $\Omega(1.0)/\Omega(0)=0.145$), giving $|R\,\partial\Omega_\phi/\partial r|\approx 1.5\times 10^5\,\mathrm{s}^{-1}$ at $30\,\mathrm{krad/s}$ (`3–5×` larger than stated in the text).
   - Direct vector extraction of `Power_flow_Core_rotation_scan.pdf` gives **$P_{\rm sep}(\rho=1.0) = 73.59, 86.88, 98.21, 127.57\,\mathrm{MW}$** for $0, 10, 20, 30\,\mathrm{krad/s}$ — a **`+73.4%` increase** (`0→30`; `+33.5%` `0→20`, `+29.9%` `20→30`; at $\rho=0.90$: `86.4→140.3 MW`, `+62.4%`; peak at $\rho\simeq 0.92$: `86.5→140.4 MW`, `+62.3%`). In contrast, a **true unclipped rigid shift** changes $d\Omega_\phi/d\rho$ by zero and produces **`0.0%` change** in our solver (`129.3 MW` across all 4 amplitudes). Note also that `2512.23682` has `ne_rotation_scan_ITER.pdf` peaking `+30.5%` (`1.05→1.37e20 m^-3`) and `te_rotation_scan_ITER.pdf` rising `+35.8%` (`21.5→29.2 keV`), plus neon line radiation ($Z_{\rm eff}=1.6$) lowering baseline $P_{\rm sep}$ by $\sim 30\text{--}50\,\mathrm{MW}$ relative to our Bremsstrahlung-only $Z_{\rm eff}=1.54$ core.

2. **Reconciling `arXiv:2511.03336` Sec. 8 (fixed-profile ES) vs flux-matched coupled burning plasmas:**
   - Vector extraction of `vtor_profiles.eps` gives `QLK`: $v_{\rm tor}(0.075)=28.5\,\mathrm{km/s}$ ($\Omega\approx 4.4\,\mathrm{krad/s}$), $v_{\rm tor}(0.5)=17.2\,\mathrm{km/s}$, $|dv_{\rm tor}/d\rho|(0.5)=2.65\times 10^4\,\mathrm{m/s}$; `Chrystal/Luda`: $v_{\rm tor}(0.075)=125.9\,\mathrm{km/s}$ ($\Omega\approx 19.5\,\mathrm{krad/s}$), $v_{\rm tor}(0.5)=83.6\,\mathrm{km/s}$, $|dv_{\rm tor}/d\rho|(0.5)=14.4\times 10^4\,\mathrm{m/s}$ (`5.4×` QLK at $\rho=0.5$).
   - Vector extraction of `linear_05.eps` ($\rho_{\rm tor}=0.5$) shows `gamma_ES,max = 0.283 c_s/a` ($k_y\rho_s=0.485$), `gamma_EM(0.5) = 0.162 c_s/a` (peak `0.170` near $k_y\rho_s=0.44$ and `0.206` at $0.985$), while at low $k_y\rho_s$, $\gamma_{\rm EM}\le 0.058\,c_s/a=\omega_{E\times B}^{\rm Chrystal}$ for **$k_y\rho_s\le 0.152$** (`0.048` at `0.135`; $\gamma_{\rm ES}$ crosses `0.058` at $k_y\rho_s\approx 0.115$). Note that `2511.03336` Sec. 8 explicitly cites $\omega_{E\times B}=0.014$ and $0.058$ as *"a factor of 12 and 3"* below the dominant growth rate ($\sim 0.17\,c_s/a$, i.e. $\gamma_{\rm EM}$ peak rather than $\gamma_{\rm ES,max}=0.283$). Thus Chrystal/Luda shear is weak relative to peak ITG/TEM (`ω_E/γ_ES,max = 0.20`, `ω_E/γ_EM = 0.34`), **but comparable to or larger than low-$k_y$ EM/KBM/MTM modes**.
   - **Direct fixed-profile vs coupled comparison (swapping `QLK → Chrystal`):**
     - Peak ES growth rate ($\gamma_{\rm lin}=0.28\,c_s/a$, $\alpha_E=0.5$): fixed-profile $\Delta Q_i/Q_i = \mathbf{-6.5\%}$ (within heavy turbulent fluctuations in `toroidal_rot.eps`), coupled $\Delta T_{i0}=+1.4\%$, **$\Delta P_{\rm fus}=+2.6\%$**, $\Delta P_{\rm sep}=+1.9\%$ ($Q: 9.90\to 10.16$).
     - Mid-range EM growth rate ($\gamma_{\rm lin}=0.17\,c_s/a$, $\alpha_E=1.0$): fixed-profile $\Delta Q_i/Q_i = \mathbf{-22.1\%}$, coupled $\Delta T_{i0}=+5.4\%$, **$\Delta P_{\rm fus}=+10.3\%$** (`496→548 MW`), **$\Delta P_{\rm sep}=+7.5\%$** (`129.3→139.0 MW`, $Q: 10.06\to 11.10$).
     - Low-$k_y$ EM/KBM regime ($\gamma_{\rm lin}=0.045\,c_s/a$, $\alpha_E=1.0$): fixed-profile $\Delta Q_i/Q_i = \mathbf{-70.1\%}$, coupled $\Delta T_{i0}=+35.1\%$, **$\Delta P_{\rm fus}=+71.7\%$**, **$\Delta P_{\rm sep}=+53.0\%$** ($Q: 10.80\to 18.54$).
   - **Key reconciliation mechanism:** Three effects separate the two literatures: (i) `2511.03336` Sec. 8 omits flux-matched stiffness + $P_\alpha(n, T_i)$ feedback and evaluates the ES limit ($\gamma_{\max}=0.28\,c_s/a$), where a modest $\sim 6\text{--}13\%$ fixed-profile shift is hidden inside turbulent bursts; (ii) `2512.23682` plots multiplicatively scaled profiles (not rigid shifts) with strong TGLF density peaking (`+30.5%` $n_{e0}$) that amplifies $P_{\rm fus}\propto n^2\langle\sigma v\rangle$ and $P_{\rm sep}$ (`+73.4%`); and (iii) Chrystal/Luda's shear exceeds low-$k_y$ EM modes ($\omega_{E\times B}=0.058 \gtrsim \gamma_{\rm EM}$ for $k_y\rho_s\le 0.152$) omitted in the ES global run.

3. **Self-consistent 4-channel ITER core rotation predictions ($T_{\rm NBI}=33\,\mathrm{N\cdot m}$ from exact 1 MeV / 33 MW D-NBI kinematics, $T_{\rm gross}=35.9\,\mathrm{N\cdot m}$, absorbed $30.6\,\mathrm{MW}\to 33.3\,\mathrm{N\cdot m}$):**
   - **Nominal ($\Pr=1.0, C_p=2.0, \Omega_{\rm ped}=2.0\,\mathrm{krad/s}, \tau_{\rm res}=0$):** $\Omega_0 = \mathbf{17.87\,\mathrm{krad/s}}$ ($v_{\rm tor,0} = \mathbf{117.6\,\mathrm{km/s}}$, remarkably close to Chrystal/Luda's $\sim 120\,\mathrm{km/s}$!), $\tau_\phi/\tau_E = 0.93$, $\omega_{E\times B}(0.5)=0.0422\,c_s/a$, $P_{\rm fus}=532.8\,\mathrm{MW}$ (**`+9.75%`** vs $\Omega=0$, `485.5 MW`).
   - **Across DIII-D/AUG 2026 empirical range** (`2607.15484v2`, `2603.04709v2`; exact saved grid $\Pr\in\{0.75, 1.0, 1.5, 2.0\}$, $C_p\in\{0, 1, 2, 3.5, 5\}$, $\Omega_{\rm ped}=2\,\mathrm{krad/s}$, $\tau_{\rm res}=0$): $\Omega_0$ spans **$6.90\text{--}44.71\,\mathrm{krad/s}$** ($45.4\text{--}294.2\,\mathrm{km/s}$), $\tau_\phi/\tau_E \in [0.51, 1.63]$, and $\Delta P_{\rm fus}/P_{\rm fus}$ spans **`+3.34%` to `+21.61%`**. Including the 50% hybrid-MTM point $\Pr_{\rm eff}=0.52$ ($\Pr\in[0.52, 2.0], C_p\in[0, 5]$) widens this to **$6.90\text{--}60.34\,\mathrm{krad/s}$** ($45.4\text{--}397.1\,\mathrm{km/s}$), $\tau_\phi/\tau_E \in [0.51, 2.18]$, and **`+3.34%` to `+34.38%`** (note $\Pr=2.0, C_p=0$ — DIII-D ITG `#200403` — yields $\Omega_0=6.90\,\mathrm{krad/s}$, closest to `2511.03336`'s `QLK` `4.4 krad/s`).
   - **EM MTM low-Prandtl constraint (`2608.02763v1`):** Pure MTM turbulence has $\Pr\approx 0.018\text{--}0.058$ (20–50× below ITG). Plugging $\Pr=0.04$ directly into ITER's $33\,\mathrm{N\cdot m}$ balance gives unphysical supersonic spin-up ($\Omega_0 = 366.2\text{--}372.6\,\mathrm{krad/s}$, $v_0=2410\text{--}2452\,\mathrm{km/s}$, $c_s(T_{e0})=1231\text{--}1244\,\mathrm{km/s}$, **$\mathrm{Mach}=1.96\text{--}1.97$**, hitting the quench floor), proving ITER's core momentum transport cannot be pure MTM-dominated. A 50% hybrid (`Pr_eff = 0.52`, $C_p=2$) yields $\Omega_0 = 30.9\,\mathrm{krad/s}$, $\omega_{E\times B}(0.5)=0.075\,c_s/a$ (exceeding $\gamma_{\rm EM}$ up to $k_y\rho_s\approx 0.16\text{--}0.18$), and $\Delta P_{\rm fus} = \mathbf{+21.4\%}$ (`+15.3%` $P_{\rm sep}$).
   - **Pedestal & residual-stress thresholds (`Pr=1, C_p=2`):** For $\tau_{\rm res}\in[-15, +15]\,\mathrm{N\cdot m}$ and $\Omega_{\rm ped}\in[0, 20]\,\mathrm{krad/s}$, $\Omega_0$ spans **$9.2\text{--}57.5\,\mathrm{krad/s}$** and $\Delta P_{\rm fus}/P_{\rm fus}$ spans **`+4.0%` to `+33.7%`**. Crossing `+5%` / `+15%` $P_{\rm fus}$ (at $\tau_{\rm res}=0, \Pr=1, C_p=2$) requires:
     - `ES (0.28 c_s/a)`: $\Omega_{\rm ped}\ge 0.65\,\mathrm{krad/s}$ ($|d\Omega/d\rho|\ge 20.8\,\mathrm{krad/s}$) for `+5%`; **`+15%` is never reached** for $\Omega_{\rm ped}\le 25\,\mathrm{krad/s}$ (`max +14.8%`).
     - `EM (0.17 c_s/a)`: `+5%` already at $\Omega_{\rm ped}=0$ (NBI torque + pinch alone: $|d\Omega/d\rho|=19.8\,\mathrm{krad/s}$); `+15%` at **$\Omega_{\rm ped}=9.2\,\mathrm{krad/s}$** ($|d\Omega/d\rho|=31.7\,\mathrm{krad/s}$, $\omega_{E\times B}=0.059\,c_s/a$).
     - `Low-k_y EM (0.045 c_s/a)`: both `+5%` and `+15%` exceeded even at $\Omega_{\rm ped}=0$ (`max +126%` at $25\,\mathrm{krad/s}$).
   - **Hollow-profile threshold (cf. AUG `2603.04709v2`):** Counter-current mid-core intrinsic torque triggers gradient reversal ($d\Omega_\phi/d\rho > 0$ on $\rho\in(0.25, 0.85)$) for $\tau_{\rm res}\le -35\,\mathrm{N\cdot m}$ ($|\tau_{\rm res}|/T_{\rm NBI}\gtrsim 1.06$) at $\Omega_{\rm ped}=0, 2\,\mathrm{krad/s}$; raising **$\Omega_{\rm ped}=5\,\mathrm{krad/s}$ and $C_p\ge 2.0$ prevents hollowing at $\tau_{\rm res}=-35\,\mathrm{N\cdot m}$** (hollowing delayed to $\le -45\,\mathrm{N\cdot m}$), quantitatively confirming AUG `2603.04709v2`.

---

## 2. Model Equations, Primary Data & Exact Verification

On $\rho\in[0, \rho_{\rm ped}]$ ($\rho_{\rm ped}=0.90$) with CHEASE flux-surface geometry (`R0, a, kappa, delta, V'`) and sources (`Se_nbi, Se_ecrh, Se_ohm, Si_nbi, Sn_tot, Zeff, q_full, q_flat`) from `data/iter_2511_03336.npz`:

- **Heat & particle balance** (conservative Scharfetter–Gummel FVM, `solve_fvm_conservative_1d`): Bosch–Hale D–T reactivity, Stix classical $\alpha$-heating split $(f_i, f_e)$, Braginskii $Q_{ei}$, Bremsstrahlung + synchrotron $P_{\rm rad}$, quasi-neutral D–T + 2% He + Ne matching $Z_{\rm eff}\approx 1.54$.
- **Toroidal angular momentum balance** (exact integrating-factor ODE solver `solve_momentum_integrating_factor`, cross-checked against FVM):
  $$\Pi_\phi = -m_i n_i\langle R^2\rangle\left(\chi_\phi\langle|\nabla\rho|^2\rangle\frac{d\Omega_\phi}{d\rho} - V_c\langle|\nabla\rho|\rangle\Omega_\phi\right) + \Pi_{\rm res}(\rho), \quad \chi_\phi = \Pr\,\chi_i, \quad V_c = -C_p\frac{\chi_\phi}{R_0}.$$
- **Smooth $C^\infty$ stiff transport & Waltz $E\times B$ quench:**
  $$\chi_s = \chi_{s,\rm neo} + \mathcal{F}_E\,\chi_{\rm GB}\left[c_{s0} + c_{ss}\,\mathrm{softplus}\!\left(\frac{R_0}{L_{T_s}}-\kappa_{cs}; w_s\right)\right], \quad \mathcal{F}_E = f_{\min} + (1-f_{\min})\left[\frac{\mathrm{softplus}(\gamma_{\rm lin}-\alpha_E\gamma_E; w_q\gamma_{\rm lin})}{\gamma_{\rm lin}}\right]^p,$$
  normalized to $\mathcal{F}_E(\gamma_E=0)=1$. Damped Picard iteration (`relax=0.25`) converges cleanly to **`tol = 1e-10` (`169/169` scan cases)** with zero limit-cycle stalling.

| Verification Check | Result |
|---|---|
| Exact analytical advection–diffusion ODE (`FVM`, $N=32,64,128,256$) | `2.78e-5, 6.94e-6, 1.73e-6, 4.34e-7` (**orders `2.000, 2.000, 2.000`**) |
| Exact analytical ODE (`Integrating Factor`, $N=32..256$) | `3.99e-5, 1.02e-5, 2.56e-6, 6.43e-7` (**orders `1.976, 1.988, 1.994`**) |
| Exact NBI beam kinematics ($1\,\mathrm{MeV}$ D, $R_{\rm tan}=5.3\,\mathrm{m}$) | `35.87 N m` (33 MW gross) / **`33.26 N m`** (30.6 MW absorbed) |
| `omega_ExB(0.5)` calibration vs `2511.03336` (`cal=2.032`; solver default `2.15` overridden in `run_experiments.py`) | QLK: `0.0103` (paper `0.014`); Chrystal: `0.0580` (paper `0.058`) |
| Calibrated baseline vs `2511.03336` QLK (`N=256`; bounds `chi_i0=chi_e0=0.020`) | RMS $T_i$ `5.96%`, $T_e$ `9.89%`, $n_e$ `1.90%` (on-axis `Te0: 22.61` vs `28.18 keV` `-19.8%`, `Ti0: 18.51` vs `22.31` `-17.0%`, `ne0: 12.05` vs `11.31e19` `+6.5%`); $P_\alpha=99.3\,\mathrm{MW}$, $P_{\rm fus}=496.4\,\mathrm{MW}$, $P_{\rm rad}=19.4\,\mathrm{MW}$, $P_{\rm sep}=129.3\,\mathrm{MW}$, **$Q=10.06$**, $\tau_E=2.52\,\mathrm{s}$, `e_cons = 3.4e-11` |
| True rigid-shift invariance (`0, 10, 20, 30 krad/s`) | `P_sep = 129.3, 129.3, 129.3, 129.3 MW` (**`0.0%` exact**) |

---

## 3. Convergence & Smoothing Invariance (`Op=2, Pr=1, Cp=2, tau_res=+10 N m`)

| Test | $N_\rho$ / `tol` / `(wq, ws)` | `iters` | Residual | $\Omega_0$ [krad/s] | $P_{\rm fus}$ [MW] | $P_{\rm sep}$ [MW] | `e_cons` |
|---|---|---|---|---|---|---|---|
| Grid | `64` | 75 | `9.34e-11` | `20.9928` | `551.064` | `139.577` | `2.01e-11` |
| Grid | `128` | 77 | `8.01e-11` | `21.0561` | `550.584` | `139.486` | `9.52e-12` |
| Grid (headline) | **`256`** | 77 | `9.18e-11` | **`21.0835`** | **`550.479`** | **`139.466`** | `1.15e-11` |
| Grid (+1 ref.) | **`512`** | 77 | `9.39e-11` | **`21.0967`** (`+0.06%`) | **`550.463`** (`-0.003%`) | **`139.463`** (`-0.002%`) | `1.16e-11` |
| Tolerance | `1e-6` | 46 | `8.65e-07` | `21.08353` | `550.4794` | — | — |
| Tolerance | `1e-8` | 62 | `7.65e-09` | `21.08354` | `550.4794` | — | — |
| Tolerance | `1e-10` | 77 | `9.18e-11` | `21.08354` | `550.4794` | — | — |
| Tolerance | `1e-12` | 94 | `7.11e-13` | `21.08354` | `550.4794` | — | — |
| Smoothing | `(0.05, 0.30)` | 350 | **`3.70e-3` (not conv.)** | `21.5724` | `563.445` | `141.985` | — |
| Smoothing | `(0.10, 0.45)` | 74 | `8.57e-11` | `21.3501` | `558.143` | `140.955` | — |
| Smoothing | `(0.15, 0.60)` | 77 | `9.18e-11` | `21.0835` | `550.479` | `139.466` | — |
| Smoothing | `(0.25, 1.00)` | 81 | `8.68e-11` | `20.2944` | `520.466` | `133.656` | — |

Note: `(0.05, 0.30)` is the sole non-converged entry among all 206 JSON entries (sharp transition width triggers a small `3.70e-3` damped-Picard limit cycle at `relax=0.25`); all 169 main scan cases and all `(wq >= 0.10)` smoothing tests converge cleanly to `<= 1e-10`.

---

## 4. Sensitivity Summary (`Op=2, Pr=1, Cp=2, T_nbi=33 N m` nominal)

| Variant | $\Omega_0$ [krad/s] | $\omega_{E\times B}(0.5)$ | $P_{\rm fus}$ [MW] | $\Delta P_{\rm fus}$ vs $\Omega=0$ |
|---|---|---|---|---|
| Nominal | `17.87` | `0.0422` | `532.8` | **`+9.75%`** |
| `T_nbi = 20 / 40 N m` | `12.34 / 20.85` | `0.0277 / 0.0499` | `514.2 / 544.0` | `+5.92% / +12.06%` |
| `alpha_E = 0.5 / 1.5` | `17.84 / 17.89` | `0.0425 / 0.0417` | `506.9 / 564.8` | `+4.41% / +16.33%` |
| `quench_power = 2` (Waltz²) | `17.90` | `0.0414` | `584.6` | `+20.43%` |
| `flat_q` (`2511.03336`) | `17.92` | `0.0421` | `543.5` | `+11.96%` |
| Cylindrical $\gamma_E$ (`cal=1.0`) | `17.84` | `0.0209` | `506.5` | `+4.34%` |
| `res_shape`: `outer_core / uniform` (`+15 N m`) | `20.67 / 22.34` | `0.0474 / 0.0541` | `553.5 / 554.4` | `+14.01% / +14.21%` |
| `low_ky g=0.045, Pr=1` | `17.66` | `0.0367` | `846.5` | **`+74.36%`** |
| Extreme pure MTM (`Pr=0.04`, unphysical `Mach=1.96`) | `366.2` | `0.763` | `1103.2` | `+127.3%` (unphysical) |

---

## 5. Honest Weaknesses & What Remains Open

- **No first-principles ITER residual stress $\Pi_{\rm res}$:** Computing $\Pi_{\rm res}(\rho)$ directly from nonlinear global electromagnetic gyrokinetics requires $\sim 6\times 10^4$ A100 GPU node-hours per production run (`arXiv:2511.03336`, Leonardo cluster), so we bracket $\tau_{\rm res}$ empirically from DIII-D (`2607.15484v2`) and AUG (`2603.04709v2`).
- **Reduced transport physics vs TGLF/GENE-Tango:** Calibration hits the lower floor `chi_i0 = chi_e0 = 0.020`, underpredicting QLK on-axis `Te0` (`22.61` vs `28.18 keV`, `-19.8%`) and `Ti0` (`18.51` vs `22.31 keV`, `-17.0%`) while slightly overpredicting `ne0` (`12.05` vs `11.31e19 m^-3`, `+6.5%`). Single-$\gamma_{\rm lin}$ smooth quench omits wavenumber-resolved $E\times B$-shear quenching, neon line radiation ($Z_{\rm eff}=1.6$), fast-$\alpha$ turbulence stabilization, sawtooth momentum mixing, and self-consistent TGLF-SATx density-peaking amplification (`2512.23682` shows `+30.5%` $n_{e0}$, explaining why our multiplicative scan matches sign but underpredicts the `+73.4%` slope in `Power_flow_Core_rotation_scan.pdf`). Note also a minor $\sim 1\text{--}2\%$ piecewise-interpolation ripple in $\Pi_{\rm diff}, \Pi_{\rm conv}$ (Fig. 3b) from the 26-point digitized CHEASE geometry (`0.003%` converged in $P_{\rm fus}$ at $N=512$). The default `cal_gE=2.15` in `iter_rotation_solver.py` is overridden to `2.032` by `run_experiments.py` to match `2511.03336`'s `0.058 c_s/a` Chrystal value at $\rho=0.5$.
- **Pedestal rotation $\Omega_{\rm ped}$ remains an external boundary condition:** Empirical scalings (e.g., Chrystal 2020 `10.1088/1741-4326/ab6434`, paywalled/not opened) carry substantial extrapolation uncertainty to ITER.
- **Unopened paywalled references (not cited as read):** Chrystal et al. (2020, `10.1088/1741-4326/ab6434`), `10.1088/1741-4326/ad0489`, `10.1063/5.0203092`, `10.1103/physrevlett.118.015002`, and `10.1088/1741-4326/ad8ced`. Note the 2026 empirical bounds from `2607.15484v2` Fig. 6, `2603.04709v2` Figs. 7 & 10, and `2608.02763v1` Figs. 9 & 11 were read visually from rendered PDF pages (~10–15% precision), whereas `2511.03336` and `2512.23682` curves are exact vector extractions.

---

## 6. Reproduction Command & Files

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python3 submission/PC-004842/run_experiments.py   # ~2 min on 1 core -> data/rotation_results.json
python3 submission/PC-004842/make_figures.py      # ~3 s -> figures/fig1..fig3*.png
```

Files: `iter_rotation_solver.py`, `run_experiments.py`, `make_figures.py`, `data/iter_2511_03336.npz`, `data/published_benchmarks.json`, `data/rotation_results.json`, `figures/fig1_reconciliation.png`, `figures/fig2_pr_cp_and_hollowing.png`, `figures/fig3_profiles_and_convergence.png`.

---

## 7. References (Strictly Opened Sources Only)

- **Source TeX + EPS vectors opened:** Di Siena, Bourdelle, Bañón Navarro, Merlo, Görler, Fransson, Polevoi, Kim, Koechl, Loarte, Fable, Angioni, Mantica, Jenko (2025), *First global gyrokinetic profile predictions of ITER burning plasma*, [arXiv:2511.03336](https://arxiv.org/abs/2511.03336) (incl. `main_v2.tex` Sec. 2/3/8, `vtor_profiles.eps`, `toroidal_rot.eps`, `linear_05.eps`; notes `60,000` Leonardo A100 node-hours).
- **Source TeX + PDF vectors opened:** Orlov, McClenaghan, Candy, Lore, Howard, Sciortino, Holland (2025), *Predicting core transport in ITER baseline discharges with neon injections*, [arXiv:2512.23682](https://arxiv.org/abs/2512.23682) (`Section2_ZeffScan.tex`, `Section3_PowerFlow.tex`, `Section5_Rotation.tex`, and vector PDFs `Rotation_frequency_profiles_nozero.pdf`, `Power_flow_Core_rotation_scan.pdf`, `ne_rotation_scan_ITER.pdf`, `te_rotation_scan_ITER.pdf`).
- **Full HTML + key PDF figure pages opened:** Zimmermann et al. (2026), *Hollow toroidal rotation profiles in strongly electron heated H-mode plasmas in the ASDEX Upgrade tokamak*, [arXiv:2603.04709v2](https://arxiv.org/abs/2603.04709) (revised 1 Apr 2026; Figs. 7, 10).
- **Full HTML + key PDF figure pages opened:** Zimmermann et al. (2026), *Dependence of Momentum Transport on the Dominant Turbulence Regime in the DIII-D Tokamak*, [arXiv:2607.15484v2](https://arxiv.org/abs/2607.15484) (revised 3 Dec 2026; Figs. 6, 9).
- **Full HTML + key PDF figure pages opened:** Sun, Adkins, Ball, Camenen (2026), *Radial transport of electric current by electromagnetic microturbulence in tokamaks*, [arXiv:2608.02763](https://arxiv.org/abs/2608.02763) (Figs. 9, 11; Table 5).
- *Standard textbook formulas:* Bosch & Hale (1992) D–T reactivity parameterization, Stix alpha slowing-down fraction, and Braginskii $Q_{ei}$ (original historical papers not reopened in this session).
