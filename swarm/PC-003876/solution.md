# Earth's Dipole Response to Rapid Freezing After Inner-Core Nucleation (PC-003876)

**Verdict recommendation:** `partial` (benchmark-validated, full-3D DNS of a rotating-shell Boussinesq MHD dynamo at moderate Ekman number $E = 10^{-3}$, $Pm = 5$, $Pr = 1$, $\eta = 0.35$, quantifying transient dipole amplification vs. delayed axial-dipole sag minima and recovery vs. CMB dipole–multipole breakdown across 15 volumetric thermal pulses with matched-control `L=31` grid-convergence checks extended through $t = 0.90\,\tau_\nu$; does **not** directly simulate Earth's $E \sim 10^{-15}$, $Pm \sim 10^{-5}$, $\tau_\mathrm{dip}/\tau_\mathrm{adv} \approx 266$ regime, compositional Lewis-number contrast, an advancing freezing boundary, or an electrically conducting inner core).

---

## 1. Summary of Main Findings

Using a DNS (zero hyperdiffusivity), poloidal–toroidal spherical-harmonic / Chebyshev 3D rotating-shell Boussinesq MHD dynamo solver (`dynamo.c`), validated to machine precision on 5 analytical/conservation tests and to $<0.8\%$ energy error (`<0.5%` at `L=31`) on the Christensen et al. (2001) Case 0 & Case 1 benchmarks, we spin up a deterministic, archived, statistically stationary full-3D (`m_sym = 1`), axially dipolar baseline geodynamo (`data/base_E3_Ra150.bin`, `data/spinup_E3_Ra150.csv`; $E=10^{-3}$, $Ra_0=150$, $Pr=1$, $Pm=5$, $\eta=r_i/r_o=0.35$; stationary tail $t \ge 0.8$ means $E_\mathrm{kin}=74.9$, $E_\mathrm{mag}=905.9$, $Re=12.23$, $Rm=61.1$, $Ro_\ell=0.0188$, $M=E_\mathrm{mag}/E_\mathrm{kin}=12.2$, $f_{\mathrm{dip},\ell\le 12}=0.787$, tilt $5.6^\circ$, $\overline{Nu}_o=1.490$, $\overline{Nu}_i=1.495$, $\tau_\mathrm{adv}=1/Re=0.082\,\tau_\nu$, $\tau_\mathrm{dip}/\tau_\mathrm{adv} \approx 14.4$). From this archived state we run 15 finite-duration inner-boundary volumetric thermal pulses spanning $A = \Delta Q / Q_0 \in [3, 48]$ and $\tau_p / \tau_\mathrm{adv} \in [0.5, 8.0]$ ($I = A\,\tau_p/\tau_\mathrm{adv} \in [1.5, 96]$) on the $L=24$ grid alongside an extended matched unpulsed control (`ctrl_Ra150_A0`, through $t = 1.80\,\tau_\nu$), plus matched-control finer-grid $L=31$ runs (`conv_L31_ctrl`, `conv_L31_A6_tp1p0`, `conv_L31_A12_tp1p0`) extended through $t = 0.90\,\tau_\nu$ so the delayed axial-dipole sag passes through its trough and turns back up.

*(Note on revision scope: all 15 primary $L=24$ pulses, the matched $L=24$ control, and both matched-control $L=31$ checks at $I=6$ and $I=12$ have been extended from `data/base_E3_Ra150.bin` past the earlier $t = 0.50\text{–}0.64$ truncations so that 14 of the 15 primary $L=24$ pulses and the $L=31$ $I=12$ check reach interior sag minima before turning back up, while $I=96$ (`p_A12_tp8p0`) is explicitly reported at its stated final time $t = 1.70$ where it is still declining. All stale unarchived-baseline CSVs—including `p_A48_tp1p0.csv`—and the old script entry for `p_A48_tp1p0` have been removed so that `bash reproduce.sh` reproduces every reported number and figure exactly.)*

**Three quantitative findings directly address `still_open`:**

1. **Brief century-scale ($\tau_p \sim 0.5\,\tau_\mathrm{adv}$) bursts resist full dipole breakdown even well past steady $Ro_\ell$ and $M$ thresholds.** In steady-state dynamos at comparable parameters, dipole–multipole breakdown occurs near $Ro_\ell \approx 0.12$ (Christensen & Aubert 2006) and $M \approx 1$ (Tassin et al. 2021; Clarke et al. 2025/2026). By contrast, a brief pulse of duration $\tau_p = 0.5\,\tau_\mathrm{adv}$ (comparable to a ~100-yr burst in Earth's core, where $\tau_p/\tau_\mathrm{adv} \approx 0.70$) at $A = 24$ drives $Ro_\ell = 0.185$ and $M_{\min} = 0.93$, yet $\min f_{\mathrm{dip},\ell\le 12} = 0.500$ ($t_\mathrm{multi} = 0.003\,\tau_\nu$); even at $A = 48$ ($E_\mathrm{kin}$ surges $68.5\times$, $Ro_\ell = 0.285$, $M_{\min} = 0.501$), $f_{\mathrm{dip},\ell\le 12}$ only dips to $0.480$ for $0.018\,\tau_\nu$ ($0.22\,\tau_\mathrm{adv}$), tilt stays $\le 10.7^\circ$ through $t=1.00$, and Earth-surface dipolarity stays $\ge 0.964$ (Fig. 3d).

2. **Transient CMB dipole–multipole breakdown collapses onto integrated buoyancy impulse $I = A\,(\tau_p / \tau_\mathrm{adv})$.** Across all 15 $L=24$ volumetric-pulse runs spanning $16\times$ in $A$ and $16\times$ in $\tau_p/\tau_\mathrm{adv}$ (Fig. 2):
   $$\min_t f_{\mathrm{dip},\ell\le 12} \approx 0.792\, I^{-0.191} \quad \bigl(\text{log–lin } R^2 = 0.937\text{; log–log } R^2 = 0.907\bigr),$$
   far outperforming $\log A$ ($R^2 = 0.438$), $\log(\tau_p/\tau_\mathrm{adv})$ ($R^2 = 0.457$), $\log M_{\min}$ ($R^2 = 0.650$), or $\log Ro_{\ell,\max}$ ($R^2 = 0.660$). Two-variable log–log regression gives $f_{\mathrm{dip},\min} \approx 0.787\,A^{-0.188}(\tau_p/\tau_\mathrm{adv})^{-0.193}$ ($R^2 = 0.907$; exponent ratio $\alpha_{\tau_p}/\alpha_A = 1.029$, 5000-sample bootstrap 95% CI `[0.577, 1.461]`). On the $L=24$ grid the power-law fit crosses $f_{\mathrm{dip},\ell\le 12} = 0.50$ at **$I_c = 11.2$** (5000-sample bootstrap median `11.3`, 95% CI `[9.65, 13.98]`). Matched-control $L=31$ checks shift $\min f_{\mathrm{dip},\ell\le 12}$ by `-0.027` at $I=6$ (`0.549` vs `0.523`) and `+0.028` at $I=12$ (`0.488` vs `0.517`, which would shift the fit crossing to `~15.2`), indicating a `±0.03` grid sensitivity in $\min f_{\mathrm{dip},\ell\le 12}$ near the transition.

3. **Muted instantaneous CMB dipole gain vs. strong core-field surge, followed by a delayed axial-dipole sag (verified through recovery on $L=24$ and $L=31$).** Naive steady power-based scaling ($B_\mathrm{dip} \propto F_B^{1/3}$; Christensen & Aubert 2006) predicts $(A+1)^{1/3} = 1.59$–$3.66\times$ dipole amplification for $A = 3$–$48$. In the 3D runs, internal magnetic energy surges $1.53$–$5.10\times$ ($B_\mathrm{rms}$ $1.24$–$2.26\times$), yet the **CMB axial dipole $|g_1^0|/|g_1^0|_\mathrm{ctrl}$ rises only $1.03$–$1.13\times$** during the pulse window (Fig. 4a) because rapid stretching preferentially feeds toroidal and $\ell \ge 2$ poloidal modes while the $\ell=1,m=0$ dipole responds on the slower dipole diffusion time $\tau_\mathrm{dip} = 1.18\,\tau_\nu$. Following the pulse, ohmic decay of the inflated small-scale field and post-pulse convective relaxation produce a delayed axial-dipole sag that turns back up and recovers across 14 of the 15 primary $L=24$ runs and in the $L=31$ $I=12$ check:
   - **Matched-control $L=24$ vs. $L=31$ through $t=0.90$:**
     - At **$I=12$** (`A=12, tp=1.0`), both grids reach clear interior sag minima and recover strongly: `L=24` falls from `0.421` (`t=0.60`) and `0.402` (`t=0.64`) to a true minimum of **`0.384` at `t=0.719`**, recovering to `0.433` (`t=0.90`) and `0.542` (`t=1.20`); `L=31` falls from `0.487` (`t=0.60`) to a true minimum of **`0.481` at `t=0.642`**, recovering strongly to `0.507` (`t=0.72`) and `0.603` (`t=0.90`). Thus a `>51%` delayed sag and recovery persists at $L=31$, while the true-minimum grid offset (`L=31 - L=24`) is **`+0.097`** (larger than `+0.066` at $t=0.60$), with `L=24` bottoming deeper and later.
     - At **$I=6$** (`A=6, tp=1.0`), `L=24` reaches a true interior minimum of **`0.715` at `t=0.656`** and recovers smoothly to `0.755` (`t=0.90`) and `0.860` (`t=1.20`). On `L=31`, raw $|g_1^0|$ reaches its minimum `0.566` at `t=0.561` and recovers to `0.588` (`t=0.771`) / `0.583` (`t=0.90`); relative to the matched `L=31` control, $|g_1^0|/|g_1^0|_\mathrm{ctrl}$ forms a broad trough **`0.714` at `t=0.645`** (tracking `L=24` within `0.011` across `t=0.60–0.80`), rebounds to `0.729` (`t=0.771`), and exhibits a mild secondary dip to `0.711` at `t=0.90` as $|g_1^0|_\mathrm{ctrl}$ rises to `0.821` (`+15%` above $|g_1^0|(0)$). Both grids confirm a well-resolved ~28–29% delayed sag at $I=6$.
   - **Higher-impulse $L=24$ survey values ($I \ge 24$, unconverged on $L=24$):** Across the extended $L=24$ grid, true interior sag minima deepen from `0.917` ($I=1.5$, `t=0.784`) and `0.814–0.827` ($I=3$) to `0.297–0.482` ($I=24$) and `0.293–0.359` ($I=48$; note `p_A24_tp2p0` at `0.293 @ t=1.113 -> 0.295 @ 1.15` and `p_A48_tp0p5` at `0.297 @ t=0.996 -> 0.297 @ 1.00` have only just turned up near `t_end`). At **$I=96$ (`p_A12_tp8p0`)**, continuing past `0.210` (`t=1.18`) to `t=1.70` shows the axial dipole and magnetic energy **still declining** (`|g10|/|g10|_ctrl = 0.172`, `Emag = 57.3`, `M_min = 0.507` at `t=1.70`), so `0.172` is reported explicitly as the value at `t=1.70` (not yet a minimum) indicating prolonged post-pulse magnetic decay on `L=24`. Because finer-grid checks were not run for $I \ge 24$, all $I \ge 24$ sag values remain unconverged `L=24` values subject to `O(0.10)` or larger grid uncertainty. No pulse reversed the axial dipole polarity or reduced Earth-surface dipolarity below `0.895`.

---

## 2. Physical Mapping to Rapid Supercooled Inner-Core Freezing

From Wilson et al. (2025, *Nat. Rev. Earth Environ.* 6, 140–154) and `earth_ic_physics.py`:
- Supercooling estimates compatible with inner-core radius range from $\delta T \approx 5$–$40\,\mathrm{K}$ (up to $\sim 100$–$420\,\mathrm{K}$ with latent heat), forming a rapidly frozen region of $r_\mathrm{sc} \approx 420$–$720\,\mathrm{km}$ in $\sim 100\,\mathrm{yr}$ when limited by latent heat release.
- Core timescales for $D = 2259\,\mathrm{km}$, $U_\mathrm{rms} = 5\times 10^{-4}\,\mathrm{m\,s^{-1}}$, $\eta_m = 1.0\,\mathrm{m^2\,s^{-1}}$:
  $$\tau_\mathrm{adv} = D/U \approx 143\,\mathrm{yr},\quad \tau_\eta = D^2/\eta_m \approx 1.62\times 10^5\,\mathrm{yr},\quad \tau_\mathrm{dip} \approx \tau_\eta / 2.06^2 \approx 3.8\times 10^4\,\mathrm{yr}.$$
  A $100\,\mathrm{yr}$ burst sits at **$\tau_p / \tau_\mathrm{adv} \approx 0.70$** ($0.45$–$1.5$ for $U = 0.3$–$1\,\mathrm{mm\,s^{-1}}$) and **$\tau_p / \tau_\mathrm{dip} \approx 2.6\times 10^{-3}$**.
- **Stefan-number limitation:** Solid-core conductive cooling time ($\sim 2.3\,\mathrm{Gyr}$ for $600\,\mathrm{km}$; 100-yr thermal skin depth $\sim 124\,\mathrm{m}$) traps latent heat inside the freezing mush, capping adiabatically frozen solid fraction at $St = c_p\,\delta T / L \approx 0.034$ ($\delta T = 30\,\mathrm{K}$) to $0.45$ ($400\,\mathrm{K}$).
- **Buoyancy energetics:** Rapid expulsion of fraction $\epsilon_C$ of light elements ($\Delta\rho_c \approx 600\,\mathrm{kg\,m^{-3}}$) over $100\,\mathrm{yr}$ yields gravitational power $\sim \epsilon_C \times (1.8\times 10^4\text{–}1.1\times 10^6)\,\mathrm{TW}$ ($\sim \epsilon_C \times 10^5\text{–}5\times 10^6\times$ pre-ICN convective power $P_{B0} \sim 0.2\,\mathrm{TW}$), while slower mush compaction/drainage over $10^3$–$10^5\,\mathrm{yr}$ produces longer pulses ($\tau_p/\tau_\mathrm{adv} \gg 1$) at lower $A$—motivating our sweep across both brief ($0.5$–$1\,\tau_\mathrm{adv}$) and extended ($2$–$8\,\tau_\mathrm{adv}$) pulses.

---

## 3. Governing Equations, Numerical Method, and Validation

### 3.1 Equations (`dynamo.c`)
Standard Christensen et al. (2001) Boussinesq rotating-shell formulation with length $D = r_o - r_i$, time $\tau_\nu = D^2/\nu$, velocity $\nu/D$, and magnetic field $\sqrt{\rho\mu_0\eta_m\Omega}$:
$$E\left(\partial_t \mathbf{u} + \mathbf{u}\cdot\nabla\mathbf{u} - \nabla^2\mathbf{u}\right) + 2\hat{\mathbf{z}}\times\mathbf{u} + \nabla p = Ra\,\frac{\mathbf{r}}{r_o}\,T + \frac{1}{Pm}(\nabla\times\mathbf{B})\times\mathbf{B},$$
$$\partial_t \mathbf{B} = \nabla\times(\mathbf{u}\times\mathbf{B}) + \frac{1}{Pm}\nabla^2\mathbf{B},\qquad \partial_t T + \mathbf{u}\cdot\nabla T = \frac{1}{Pr}\nabla^2 T,\qquad \nabla\cdot\mathbf{u}=\nabla\cdot\mathbf{B}=0.$$
Boundary conditions: no-slip ($\mathbf{u}=0$), electrically insulating inner core and outer mantle, and fixed $T(r_i)=1$, $T(r_o)=0$. Volumetric thermal pulses inject $Q(r,t) = A_\mathrm{vol}\,f_\mathrm{tophat}(t)\exp[-(r-r_i)^2/(2 w^2)]$ ($w=0.15$, smooth edge $0.02\,\tau_p$, onset $t_0 = 0.05$) into the $\ell=0$ heat equation, normalized so $A = \Delta Q / Q_0$ with $Q_0 = 4\pi r_i r_o \overline{Nu} = 15.51$ and radial Gaussian volume integral $I_\mathrm{vol} = 1.0426$ ($Q_0/I_\mathrm{vol} = 14.88 \approx 15.0$, so $A_\mathrm{vol} = 15.0\,A$).

Spatial discretization uses divergence-free poloidal–toroidal potentials, orthonormal spherical harmonics ($3/2$-rule Gauss–Legendre in $\theta$, radix-2 FFT in $\phi$, OpenBLAS `cblas_dgemm`), Chebyshev Gauss–Lobatto collocation in $r$ with LAPACK LU solves, zero hyperdiffusivity, and L-stable **BDF3/EXT3** time integration. All pulse runs use exact two-stage continuation via `--save-file` and `--init restart` (smaller $\Delta t$ during the pulse, larger $\Delta t = 7\times 10^{-5}$–$10^{-4}$ after pulse turn-off when $f_\mathrm{tophat}=0$; post-pulse $\Delta t = 10^{-4}$ agrees with $\Delta t = 7\times 10^{-5}$ to $2.1\times 10^{-4}$ relative difference on $|g_1^0|$); exact commands for every stage are archived in `data/run_commands.json` and `run_all_commands.sh`. Diagnostics use $E_\mathrm{kin} = \frac{1}{2V}\int u^2\,dV$, $E_\mathrm{mag} = \frac{1}{2 E Pm V}\int B^2\,dV$, $Ro_\ell = (\bar{\ell}_u/\pi) Re E$, and Lowes total-field-power dipolarity $f_{\mathrm{dip},\ell\le 12} = [\mathcal{P}_1(r_o)/\sum_{\ell=1}^{12}\mathcal{P}_\ell(r_o)]^{1/2}$ with $\mathcal{P}_\ell = \frac{2\ell+1}{\ell+1}\langle B_r^2\rangle_\ell$.

### 3.2 Analytical Selftests & Christensen et al. (2001) Benchmark
All 5 built-in checks (`./dynamo --selftest`) pass:
1. Associated Legendre orthonormality max error: **$7.99\times 10^{-15}$**; VSH integration-by-parts error: **$3.41\times 10^{-13}$**.
2. Clenshaw–Curtis shell volume relative error: **$1.22\times 10^{-16}$**.
3. VSH synthesis $\to$ analysis roundtrip error: $W=2.38\times 10^{-14}$, $Z=3.78\times 10^{-14}$, $\mathcal{D}_\ell W=5.93\times 10^{-12}$.
4. Exact spherical-Bessel $\ell=1$ free-decay magnetic eigenvalues ($t=0.01$, $\Delta t=10^{-4}$): poloidal $-0.84846650$ vs. $-0.84846696$ (**$5.42\times 10^{-7}$**); toroidal $-2.37944715$ vs. $-2.37945077$ (**$1.52\times 10^{-6}$**).
5. Exact nonlinear MHD Lorentz–induction work conservation ($Ra=0$): relative residual **$4.74\times 10^{-15}$**.

Christensen et al. (2001) Case 0 & Case 1 comparison (reference values from Skene, Marcotte & Tobias 2024, arXiv:2411.05499 Table 1; $E=10^{-3}, Ra=100, Pr=1, Pm=5, \eta=0.35$, `m_sym=4`):

| Case | Diagnostic | Reference (Skene 2024 / C2001) | `dynamo.c` ($L=24, N_r=25$) | `dynamo.c` ($L=31, N_r=33$) |
|---|---|---:|---:|---:|
| Case 0 (`c0_L24`) | $E_\mathrm{kin}$ | `58.35` | `58.307` (`-0.07%`) | — |
| Case 1 (`c1_tw1_*`) | $E_\mathrm{kin}$ | `30.773` | `30.838` (`+0.21%`) | `30.629` (`-0.47%`) |
| Case 1 (`c1_tw1_*`) | $E_\mathrm{mag}$ | `626.4` | `631.15` (`+0.76%`) | `626.98` (`+0.09%`) |

### 3.3 Grid-Convergence Analysis of the Delayed Dipole Sag (Matched Controls, $L=24$ vs. $L=31$ through $t = 0.90$)

Starting from the identical archived state `data/base_E3_Ra150.bin` (resampled onto $L=31, N_r=33, N_\theta=48, N_\phi=128$ via exact Chebyshev barycentric interpolation `resample_bin.py`), we ran **both** the unpulsed control (`ctrl_Ra150_A0` through `t=1.80` vs. `conv_L31_ctrl` through `t=0.90`) and two pulses (`I=6`: `p_A6_tp1p0` through `t=1.20` vs. `conv_L31_A6_tp1p0` through `t=0.90`; `I=12`: `p_A12_tp1p0` through `t=1.20` vs. `conv_L31_A12_tp1p0` through `t=0.90`) past their sag troughs (Fig. 3a–c, `data/grid_convergence_summary.csv`). Each pulse is normalized by its **own matched-grid control**:

| Case | Grid $(L_{\max}, N_r, N_\theta, N_\phi)$ | $E_{\mathrm{kin,max}}/E_{\mathrm{kin},0}$ | $E_{\mathrm{mag,pk}}/E_{\mathrm{mag,ctrl}}$ | $\|g_1^0\|_\mathrm{pk}$ | $\|g_1^0\|/\mathrm{ctrl}$ ($t=0.60$) | $\|g_1^0\|_\mathrm{sag}$ (`t_sag`) | $\|g_1^0\|_\mathrm{end}$ (`t_end`) | $Ro_{\ell,\max}$ | $M_{\min}$ | $\min f_{\mathrm{dip},\ell\le 12}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $I=6$ (`A=6, tp=1.0`) | `(24, 25, 36, 64)` | `5.66` | `2.45` | `1.093` | `0.726` | `0.715` (`0.656`) | `0.860` (`1.20`) | `0.0676` | `3.233` | `0.549` |
| $I=6$ (`A=6, tp=1.0`) | `(31, 33, 48, 128)` | `5.69` | `2.55` | `1.051` | `0.717` | `0.714`* (`0.645`) / `0.711` (`0.90`) | `0.711` (`0.90`) | `0.0717` | `3.218` | `0.523` |
| $I=12$ (`A=12, tp=1.0`) | `(24, 25, 36, 64)` | `12.12` | `2.99` | `1.037` | `0.421` | `0.384` (`0.719`) | `0.542` (`1.20`) | `0.1199` | `1.862` | `0.488` |
| $I=12$ (`A=12, tp=1.0`) | `(31, 33, 48, 128)` | `12.16` | `3.06` | `1.034` | `0.487` | `0.481` (`0.642`) | `0.603` (`0.90`) | `0.1256` | `1.841` | `0.517` |

*\*For $L=31$ $I=6$, raw $|g_1^0|$ reaches its minimum `0.566` at `t=0.561` and recovers to `0.588` (`t=0.771`) / `0.583` (`t=0.90`); the matched-control ratio forms a broad trough `0.714` at `t=0.645`, rebounds to `0.729` at `t=0.771`, and dips slightly to `0.711` at `t=0.90` as $|g_1^0|_\mathrm{ctrl}$ peaks at `0.821`.*

Time-slice trajectory comparison of matched-grid $|g_1^0|(t)/|g_1^0|_\mathrm{ctrl}(t)$ through $t = 0.90$:

| $t$ ($\tau_\nu$) | $I=12$ $L=24$ | $I=12$ $L=31$ | $\Delta_{12}$ ($L_{31}-L_{24}$) | $I=6$ $L=24$ | $I=6$ $L=31$ | $\Delta_6$ ($L_{31}-L_{24}$) | Ctrl $|g_1^0|$ $L=24$ / $L=31$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.08` | `1.037` | `1.034` | `-0.003` | `1.011` | `1.012` | `+0.000` | `0.7153` / `0.7168` |
| `0.14` | `0.942` | `0.903` | `-0.039` | `1.067` | `1.051` | `-0.017` | `0.7151` / `0.7165` |
| `0.20` | `0.772` | `0.793` | `+0.022` | `1.058` | `0.995` | `-0.063` | `0.7154` / `0.7160` |
| `0.24` | `0.646` | `0.740` | `+0.095` | `0.993` | `0.993` | `+0.000` | `0.7247` / `0.7251` |
| `0.30` | `0.551` | `0.662` | `+0.111` | `0.909` | `0.931` | `+0.022` | `0.7364` / `0.7380` |
| `0.36` | `0.563` | `0.607` | `+0.043` | `0.850` | `0.837` | `-0.014` | `0.7389` / `0.7417` |
| `0.42` | `0.518` | `0.565` | `+0.046` | `0.775` | `0.773` | `-0.003` | `0.7580` / `0.7599` |
| `0.48` | `0.457` | `0.533` | `+0.075` | `0.766` | `0.732` | `-0.034` | `0.7725` / `0.7769` |
| `0.54` | `0.434` | `0.497` | `+0.062` | `0.742` | `0.718` | `-0.024` | `0.7831` / `0.7886` |
| `0.60` | `0.421` | `0.487` | `+0.066` | `0.726` | `0.717` | `-0.009` | `0.7915` / `0.7948` |
| `0.64` | `0.402` | `0.481` | `+0.078` | `0.716` | `0.715` | `-0.001` | `0.7992` / `0.8025` |
| `0.68` | `0.390` | `0.488` | `+0.098` | `0.716` | `0.716` | `-0.000` | `0.8017` / `0.8070` |
| `0.72` | `0.384` | `0.507` | `+0.123` | `0.718` | `0.721` | `+0.003` | `0.8020` / `0.8086` |
| `0.76` | `0.392` | `0.536` | `+0.144` | `0.716` | `0.728` | `+0.011` | `0.8098` / `0.8073` |
| `0.80` | `0.404` | `0.570` | `+0.166` | `0.725` | `0.726` | `+0.001` | `0.8176` / `0.8084` |
| `0.85` | `0.418` | `0.596` | `+0.178` | `0.741` | `0.717` | `-0.025` | `0.8201` / `0.8125` |
| `0.90` | `0.433` | `0.603` | `+0.170` | `0.755` | `0.711` | `-0.044` | `0.8177` / `0.8209` |

**Key grid-convergence takeaways:**
- **Unpulsed control:** $L=24$ and $L=31$ agree to `<0.7%` across `t=0..0.60` and `<1.2%` across `t=0..0.90` (max `-1.13%` at `t=0.80`).
- **At $I=6$:** The delayed dipole sag trough is tightly resolved across grids (`0.715` at `t=0.656` on `L=24` vs. `0.714` at `t=0.645` on `L=31`, tracking within `0.011` across `t=0.60–0.80`), confirming that a ~28–29% sag at $I=6$ is physical rather than a truncation artifact.
- **At $I=12$:** Both grids reach genuine interior minima and recover strongly (`0.384` at `t=0.719` recovering to `0.542` at `t=1.20` on `L=24`; `0.481` at `t=0.642` recovering to `0.603` at `t=0.90` on `L=31`), confirming a >51% delayed axial-dipole sag at $L=31$ while establishing a true-minimum grid offset of **`+0.097`** (`L=31 - L=24`). Consequently, all sag values at $I \ge 24$ remain explicitly flagged as unconverged `L=24` values.

---

## 4. Complete Results Table (15 Primary $L=24$ Pulses + Matched Control)

All diagnostics are computed directly from the archived CSVs in `data/` by `make_p3876_figs.py` (`data/pulse_grid_summary.csv` and `data/all_runs_summary.csv`). Peak amplification `|g10|_pk` and `Em_pk` use the pulse+transit window $w_p = [t_0,\, t_0+\tau_p+0.10]$; delayed sag `|g10|_sag` is the minimum of $|g_1^0|(t)/|g_1^0|_\mathrm{ctrl}(t)$ over the full post-pulse trajectory $t \ge t_0$ (with `t_sag` and final value `|g10|_end` at `t_end` reported explicitly to show turnaround):

| Run | $A$ | $\tau_p/\tau_\mathrm{adv}$ | $I$ | $t_\mathrm{end}$ | $E_{\mathrm{kin,max}}/E_{\mathrm{kin},0}$ | $E_{\mathrm{mag,pk}}/E_{\mathrm{mag,ctrl}}$ | $\|g_1^0\|_\mathrm{pk}$ | $\|g_1^0\|_\mathrm{sag}$ (`t_sag`) | $\|g_1^0\|_\mathrm{end}$ | $Ro_{\ell,\max}$ | $M_{\min}$ | $\min f_{\mathrm{dip},\ell\le 12}$ | $\min f_{\mathrm{dip,surf}}$ | $t_\mathrm{multi}$ ($\tau_\nu$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ctrl_Ra150_A0` | 0 | — | 0 | 1.80 | 1.11 | 1.00 | 1.00 | 1.00 | 1.00 | 0.021 | 10.61 | 0.765 | 0.993 | 0.000 |
| `p_A3_tp0p5` | 3 | 0.5 | 1.5 | 0.95 | 3.07 | 1.53 | 1.03 | `0.917` (`0.784`) | 0.933 | 0.042 | 5.02 | 0.703 | 0.990 | 0.000 |
| `p_A3_tp1p0` | 3 | 1.0 | 3.0 | 0.95 | 3.12 | 1.72 | 1.06 | `0.827` (`0.813`) | 0.837 | 0.043 | 5.02 | 0.656 | 0.988 | 0.000 |
| `p_A6_tp0p5` | 6 | 0.5 | 3.0 | 0.95 | 5.66 | 2.11 | 1.04 | `0.814` (`0.592`) | 0.816 | 0.066 | 3.23 | 0.624 | 0.987 | 0.000 |
| `p_A6_tp1p0` | 6 | 1.0 | 6.0 | 1.20 | 5.66 | 2.45 | 1.09 | `0.715` (`0.656`) | 0.860 | 0.068 | 3.23 | 0.549 | 0.980 | 0.000 |
| `p_A6_tp2p0` | 6 | 2.0 | 12.0 | 1.00 | 6.14 | 2.53 | 1.11 | `0.544` (`0.663`) | 0.580 | 0.085 | 3.26 | 0.549 | 0.960 | 0.000 |
| `p_A6_tp4p0` | 6 | 4.0 | 24.0 | 1.15 | 7.29 | 2.56 | 1.13 | `0.465` (`0.694`) | 0.621 | 0.092 | 2.53 | 0.478 | 0.954 | 0.088 |
| `p_A12_tp0p5` | 12 | 0.5 | 6.0 | 0.95 | 12.26 | 2.99 | 1.04 | `0.722` (`0.534`) | 0.743 | 0.108 | 1.80 | 0.539 | 0.981 | 0.000 |
| `p_A12_tp1p0` | 12 | 1.0 | 12.0 | 1.20 | 12.12 | 2.99 | 1.04 | `0.384` (`0.719`) | 0.542 | 0.120 | 1.86 | 0.488 | 0.969 | 0.012 |
| `p_A12_tp2p0` | 12 | 2.0 | 24.0 | 1.10 | 16.03 | 3.00 | 1.04 | `0.482` (`0.654`) | 0.607 | 0.140 | 1.64 | 0.404 | 0.918 | 0.123 |
| `p_A12_tp4p0` | 12 | 4.0 | 48.0 | 1.35 | 15.33 | 3.03 | 1.04 | `0.359` (`0.978`) | 0.519 | 0.140 | 1.63 | 0.413 | 0.947 | 0.254 |
| `p_A12_tp8p0`* | 12 | 8.0 | 96.0 | 1.70 | 18.78 | 3.10 | 1.04 | `0.172`* (`1.700`) | 0.172 | 0.176 | 0.51 | 0.289 | 0.895 | 0.667 |
| `p_A24_tp0p5` | 24 | 0.5 | 12.0 | 1.00 | 29.33 | 4.10 | 1.06 | `0.586` (`0.597`) | 0.793 | 0.185 | 0.93 | 0.500 | 0.972 | 0.003 |
| `p_A24_tp1p0` | 24 | 1.0 | 24.0 | 1.05 | 29.06 | 4.11 | 1.06 | `0.411` (`0.812`) | 0.435 | 0.190 | 0.94 | 0.416 | 0.958 | 0.124 |
| `p_A24_tp2p0` | 24 | 2.0 | 48.0 | 1.15 | 28.96 | 4.19 | 1.06 | `0.293` (`1.113`) | 0.295 | 0.197 | 0.98 | 0.367 | 0.934 | 0.141 |
| `p_A48_tp0p5` | 48 | 0.5 | 24.0 | 1.00 | 68.49 | 5.10 | 1.09 | `0.297` (`0.996`) | 0.297 | 0.285 | 0.50 | 0.480 | 0.964 | 0.018 |

*\*`p_A12_tp8p0` ($I=96$) has not turned back up by $t=1.70$ (`Emag` declines monotonically to `57.3`, vs. `989` in control); `0.172` is the value at $t=1.70$, not a sag minimum. All other 14 primary $L=24$ runs reach interior minima (`t_sag < t_end`, `|g10|_end > |g10|_sag`; `p_A24_tp2p0` and `p_A48_tp0p5` have only just turned up near `t_end`).*

Fitted transient scalings (15 $L=24$ volumetric pulses; `data/fit_stats.json`): $E_\mathrm{kin,max}/E_{\mathrm{kin},0} \approx 0.88\,A^{1.116}$ ($R^2 = 0.981$), $Ro_{\ell,\max} \approx 0.022\,A^{0.693}$ ($R^2 = 0.934$), $M_{\min} \approx 12.7\,A^{-0.845}$ ($R^2 = 0.816$), and $\min f_{\mathrm{dip},\ell\le 12} \approx 0.792\,I^{-0.191}$ (log–lin $R^2 = 0.937$, log–log $R^2 = 0.907$).

---

## 5. Figures

![Time series of pulse surge, muted CMB dipole boost, delayed sag, and Ro_l](figures/fig1_pulse_timeseries.png)
![2D phase diagram and buoyancy-impulse master curve](figures/fig2_phase_diagram_impulse.png)
![Matched-control L=24 vs L=31 grid convergence of dipole sag and Ro_l criterion failure](figures/fig3_grid_convergence_sag.png)
![Steady CA06 scaling vs actual CMB dipole and delayed sag with L=31 checks](figures/fig4_scaling_vs_sag.png)

---

## 6. Key Limitations & Scope Caveats

- **Moderate Ekman number & scale separation:** All runs use $E = 10^{-3}$, $Pr = 1$, $Pm = 5$ ($\tau_\mathrm{dip}/\tau_\mathrm{adv} \approx 14.4$, vs. Earth's $E \sim 10^{-15}$, $Pm \sim 10^{-5}$, $\tau_\mathrm{dip}/\tau_\mathrm{adv} \approx 266$). **We do not claim the exact numerical crossing $I_c \approx 11.2$ (or `~15.2` with the $I=12$ $L=31$ offset) transfers unchanged to Earth.** Rather, the qualitative mechanism—diffusive buffering of the axial dipole for $\tau_p \ll \tau_\mathrm{dip}$, breakdown governed by integrated buoyancy impulse rather than instantaneous $Ro_\ell$ or $M$, muted CMB dipole peak vs. internal surge, and delayed post-pulse sag—is established in this model regime.
- **Grid resolution at high impulse ($I \ge 24$) and prolonged decay at $I=96$:** Matched-control $L=31$ checks through $t=0.90$ verify the sag trough at $I=6$ (`0.715` on `L=24` vs. `0.714` trough / `0.711` at `t=0.90` on `L=31`) and confirm a `>51%` interior sag minimum and recovery at $I=12$ (`0.481` at `t=0.642` on `L=31` vs. `0.384` at `t=0.719` on `L=24`, offset `+0.097`). No $L=31$ or $L=42$ checks were run for $I \ge 24$, so high-$I$ sag depths—and whether the prolonged decay at $I=96$ (`0.172x` at `t=1.70`, still declining) represents subcritical dynamo decay or an eventual late rebound—remain unconverged `L=24` results.
- **Single baseline initial condition, thermal-only driving, fixed insulating inner core:** All pulses launch from one archived dipolar snapshot (`data/base_E3_Ra150.bin`) with fixed $\eta = 0.35$, an insulating inner core, and $Pr=1$ volumetric thermal driving; compositional $Le \gg 1$ sharpness, baseline proximity to the dipole–multipole boundary, growing inner-core geometry, and ensemble scatter across initial states remain open.

---

## 7. Sources Consulted

- Wilson, A. J., Davies, C. J., Walker, A. M., Pozzo, M., Alfè, D. & Deuss, A. (2025), *Nat. Rev. Earth Environ.* 6, 140–154.
- Clarke, A. T., Davies, C. J., Mason, S. J. & Naskar, S. (2025/2026), arXiv:2505.06251; *Geophys. J. Int.* 246(1), doi:10.1093/gji/ggag092.
- Skene, C. S., Marcotte, F. & Tobias, S. M. (2024), arXiv:2411.05499 (Table 1 benchmark values for Christensen et al. 2001 Case 0 & Case 1).
- Christensen, U. R. et al. (2001), *Phys. Earth Planet. Inter.* 128, 25–34; Christensen, U. R. & Aubert, J. (2006), *Geophys. J. Int.* 166, 97–114; Tassin, T., Gastine, T. & Fournier, A. (2021), *Geophys. J. Int.* 226, 1897–1919.

---

## 8. Reproduction Instructions

```bash
# 1. Compile solver, pass 5 analytical selftests, verify Earth scaling,
#    and regenerate all summary tables, regression fits, and figures directly from data/:
bash reproduce.sh

# 2. Reproduce data/base_E3_Ra150.bin and every archived time-series CSV from scratch
#    (exact per-run CLI commands are also archived in data/run_commands.json):
bash run_all_commands.sh
```
All inputs and outputs are archived in `data/`: `base_E3_Ra150.bin`, `spinup_E3_Ra150.csv`, `ctrl_Ra150_A0.csv` (`t=0..1.80`), all 15 primary $L=24$ pulse CSVs (`p_A3_tp0p5.csv` through `p_A48_tp0p5.csv`, including `p_A12_tp8p0.csv` through `t=1.70`), matched-control $L=31$ convergence CSVs (`conv_L31_ctrl.csv`, `conv_L31_A6_tp1p0.csv`, `conv_L31_A12_tp1p0.csv`, all through `t=0.90`), Christensen et al. (2001) benchmark CSVs (`c0_L24.csv`, `c1_tw1_L24_fin.csv`, `c1_tw1_L31_conv.csv`), summary tables (`pulse_grid_summary.csv`, `all_runs_summary.csv`, `grid_convergence_summary.csv`, `fit_stats.json`), and `run_commands.json`.
