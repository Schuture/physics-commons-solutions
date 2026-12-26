# Earth's Dipole Response to Rapid Freezing After Inner-Core Nucleation (PC-003876)

**Verdict recommendation:** `partial` (rigorous, benchmark-validated, full-3D nonlinear Boussinesq MHD dynamo phase diagram at moderate Ekman number $E = 10^{-3}$, $Pm = 5$, $\eta = 0.35$, quantifying transient dipole amplification vs. delayed sag vs. dipole–multipole breakdown; does **not** directly simulate Earth's $E \sim 10^{-15}$, $Pm \sim 10^{-5}$, $\tau_\mathrm{dip}/\tau_\mathrm{adv} \approx 266$ regime, an advancing freezing boundary, or an electrically conducting inner core).

---

## 1. Summary of Main Findings

Using a newly written, DNS (zero hyperdiffusivity), poloidal–toroidal spherical-harmonic / Chebyshev 3D rotating-shell Boussinesq MHD dynamo solver (`dynamo.c`), validated to machine precision on analytical/conservation tests and to $<0.8\%$ energy error on the Christensen et al. (2001) Case 0 & Case 1 benchmarks, we hit a statistically stationary, full-3D (`m_sym = 1`), axially dipolar baseline geodynamo ($E=10^{-3}$, $Ra_0=150$, $Pr=1$, $Pm=5$, $\eta=r_i/r_o=0.35$; mean $Re=11.8$, $Rm=59.0$, $Ro_\ell=0.0215$, $M=E_\mathrm{mag}/E_\mathrm{kin}=12.6$, $f_{\mathrm{dip},\ell\le 12}=0.778$, tilt $6.6^\circ$, $\tau_\mathrm{adv}=1/Re \approx 0.085\,\tau_\nu$, $\tau_\mathrm{dip}/\tau_\mathrm{adv} \approx 13.9$) with finite-duration inner-boundary buoyancy pulses spanning $A = \Delta Q / Q_0 \in [3, 48]$ and $\tau_p / \tau_\mathrm{adv} \in [0.5, 8.0]$ (plus matched unpulsed control, steady-state references $Ra \in \{350, 550, 800\}$, pure compositional pulse at $Pr_C = 4$, and ICB boundary-$T$ jump control).

**Four quantitative findings directly answer `still_open`:**

1. **Steady dipole–multipole criteria fail for century-scale ($\tau_p \sim \tau_\mathrm{adv}$) bursts.** In steady-state runs at the same parameters, dipole dominance breaks down between $Ra=350$ ($Ro_\ell = 0.094$, $M = 1.31$, $f_{\mathrm{dip},\ell\le 12} = 0.529$) and $Ra=550$ ($Ro_\ell = 0.164$, $M = 0.51$, $f_{\mathrm{dip},\ell\le 12} = 0.354$), matching Christensen & Aubert (2006) ($Ro_\ell \approx 0.12$) and Tassin et al. (2021) ($M \approx 1$). In sharp contrast, a brief pulse of duration $\tau_p = 0.5\,\tau_\mathrm{adv}$ (comparable to a ~100-yr burst in Earth's core, where $\tau_p / \tau_\mathrm{adv} \approx 0.70$) at $A = 24$ drives $Ro_\ell = 0.182$ and $M = 0.687$, yet $f_{\mathrm{dip},\ell\le 12}$ never falls below $0.546$; even at $A = 48$ ($E_\mathrm{kin}$ surges $76.2\times$, $Ro_\ell = 0.287$, $M = 0.352$), $f_{\mathrm{dip},\ell\le 12}$ only dips to $0.466$ for $0.018\,\tau_\nu$ ($0.21\,\tau_\mathrm{adv}$), tilt stays $\le 7.0^\circ$, and Earth-surface dipolarity stays $\ge 0.976$.

2. **Transient CMB dipole–multipole breakdown collapses onto total buoyancy impulse $I = A\,(\tau_p / \tau_\mathrm{adv})$.** Across 16 primary 3D volumetric-pulse runs spanning $16\times$ in $A$ and $16\times$ in $\tau_p/\tau_\mathrm{adv}$ (Fig. 2b):
   $$\min_t f_{\mathrm{dip},\ell\le 12} \approx 0.79\, I^{-0.177} \quad \bigl(R^2 = 0.936\text{ for }\log I\text{ vs. linear }f_{\mathrm{dip},\min}\text{; log–log }R^2 = 0.913\bigr),$$
   far outperforming $\log A$ ($R^2 = 0.513$), $\log(\tau_p/\tau_\mathrm{adv})$ ($R^2 = 0.363$), $\log M_{\min}$ ($R^2 = 0.584$), or $\log Ro_{\ell,\max}$ ($R^2 = 0.701$). Two-variable regression yields $f_{\mathrm{dip},\min} \approx 0.806\,A^{-0.185}(\tau_p/\tau_\mathrm{adv})^{-0.168}$ ($R^2 = 0.916$ in log–log space; exponent ratio $\alpha_{\tau_p}/\alpha_A = 0.907$, B=5000 bootstrap `[0.754, 1.068]`). Iso-impulse slices agree tightly across $4$–$8\times$ trades in $A$ vs. $\tau_p$: at $I = 24$, $(A,\tau_p/\tau_\mathrm{adv}) = (6,4), (24,1), (48,0.5)$ yield $\min f_\mathrm{dip} = 0.497, 0.478, 0.466$; at $I = 48$, $(12,4), (24,2), (48,1)$ yield $0.372, 0.383, 0.359$. The power-law fit $0.790\,I^{-0.177}$ crosses $f_{\mathrm{dip},\ell\le 12} = 0.50$ at **$I_c = 13.3$** (5000-sample bootstrap: **`13.51 [12.36, 14.85]`**; discrete $L=24$ bracket $12$–$24$, with the additive `+0.045–0.058` $L=31/42$ resolution shift raising the crossing to **`~22.8–26.8`**) in this $E=10^{-3}, Pm=5$ baseline.

3. **Muted instantaneous CMB dipole gain vs. strong core-field surge, followed by a large delayed post-pulse dipole sag (not amplification).** Naive application of steady power-based scaling ($B_\mathrm{dip} \propto F_B^{1/3}$; Christensen & Aubert 2006) predicts $(A+1)^{1/3} = 1.59$–$3.66\times$ dipole amplification for $A = 3$–$48$. In the 3D runs, volume-mean internal magnetic field $B_\mathrm{rms} \propto E_\mathrm{mag}^{1/2}$ does surge strongly ($1.27$–$2.54\times$, $E_\mathrm{mag,max}/E_\mathrm{mag,ctrl} = 1.60$–$6.47\times$), but the **CMB axial dipole $|g_1^0|$ rises only $1.05$–$1.16\times$** during the pulse window (Fig. 4a) because rapid stretching preferentially feeds toroidal and higher-degree ($\ell \ge 2$) poloidal modes while the $\ell=1,m=0$ dipole responds on the slower dipole diffusion timescale $\tau_\mathrm{dip} = 1.18\,\tau_\nu$. Only weak bursts ($I \le 3$) yield a mild net dipole boost with negligible sag ($\min |g_1^0|/|g_1^0|_\mathrm{ctrl} = 0.94$–$1.00$). For $I \ge 6$, **rapid ohmic decay of the inflated small-scale field and post-pulse convective drop trigger a large delayed axial-dipole sag** ($3$–$10\,\tau_\mathrm{adv}$ after pulse onset): down to $0.81$–$0.83\times$ at $I = 6$, $0.48$–$0.77\times$ at $I = 12$, $0.45$–$0.73\times$ at $I = 24$, $0.33$–$0.39\times$ at $I = 48$, and $0.19\times$ at $I = 96$ (`p_A12_tp8p0`). No pulse at $Ra_0=150$ reversed the dipole polarity or reduced Earth-surface ($r_\mathrm{CMB}/r_s = 0.546$) dipolarity below $0.924$.

4. **Compositional vs. thermal diffusivity contrast deepens and prolongs disruption.** Replacing the thermal pulse ($Pr = 1$) with a pure compositional pulse ($Pr_C = 4$, `comp_bc = fixflux`, $q_{iC}=0$) of identical buoyancy impulse increases peak kinetic energy $1.79\times$ ($E_\mathrm{kin,max}/E_{\mathrm{kin},0} = 30.4$ vs. $17.0$) and peak $Ro_\ell$ $1.64\times$ ($0.219$ vs. $0.134$) because slower chemical diffusion keeps plumes sharper and less thermally smeared. At $\tau_p = 1.0\,\tau_\mathrm{adv}$, magnetic shielding still holds $\min f_\mathrm{dip} = 0.502$ (vs. $0.498$ thermal), but at $\tau_p = 2.0\,\tau_\mathrm{adv}$, the compositional pulse drives a deeper dip ($0.408$ vs. $0.445$), a $64\%$ longer multipolar excursion ($t_\mathrm{multi} = 0.164$ vs. $0.100\,\tau_\nu$), and a deeper dipole sag ($0.33\times$ vs. $0.48\times$). An ICB boundary temperature-jump control (`bc_A12_tp1p0_Tjump`, $\Delta T = 5.0$, $\tau_p = 1.0\,\tau_\mathrm{adv}$) reproduces the same behavior ($E_\mathrm{kin}$ $30.0\times$, $E_\mathrm{mag}$ $3.97\times$, $|g_1^0|_\mathrm{pk}=1.09\times$, $|g_1^0|_\mathrm{sag}=0.52\times$, $\min f_\mathrm{dip}=0.481$, $t_\mathrm{multi}=0.032$). (An extreme $Pr_C = 10$ attempt at $N_r=25$ blew up from an unresolved compositional boundary layer and is excluded.)

---

## 2. Physical Mapping to Rapid Supercooled Inner-Core Freezing

From Wilson et al. (2025, *Nat. Rev. Earth Environ.* 6, 140–154; full text read via `nree2025.pdf`):
- Supercooling estimates compatible with inner-core radius range from $\delta T \approx 5$–$40\,\mathrm{K}$ (up to $\sim 100\,\mathrm{K}$ or $\le 420\,\mathrm{K}$ with latent heat), forming a rapidly frozen region of $r_\mathrm{sc} \approx 420$–$720\,\mathrm{km}$ in $\sim 100\,\mathrm{yr}$ when limited by latent heat release.
- Core timescales (PREM/typical values; `earth_ic_physics.py`): for $D = 2259\,\mathrm{km}$, $U_\mathrm{rms} = 5\times 10^{-4}\,\mathrm{m\,s^{-1}}$, $\eta_m = 1.0\,\mathrm{m^2\,s^{-1}}$,
  $$\tau_\mathrm{adv} = D/U \approx 143\,\mathrm{yr},\quad \tau_\eta = D^2/\eta_m \approx 1.62\times 10^5\,\mathrm{yr},\quad \tau_\mathrm{dip} \approx \tau_\eta / 2.06^2 \approx 3.8\times 10^4\,\mathrm{yr}.$$
  A $100\,\mathrm{yr}$ burst therefore sits at **$\tau_p / \tau_\mathrm{adv} \approx 0.70$** ($0.45$–$1.5$ for $U = 0.3$–$1\,\mathrm{mm\,s^{-1}}$), **$\tau_p / \tau_\mathrm{dip} \approx 2.6\times 10^{-3}$**, and $\tau_p / \tau_\eta \approx 6.2\times 10^{-4}$.
- **Stefan-number limitation on instantaneous latent heat:** Conductive cooling time of a $600\,\mathrm{km}$ solid inner core ($\kappa_T \approx 4.8\times 10^{-6}\,\mathrm{m^2\,s^{-1}}$) is $\sim 2.3\,\mathrm{Gyr}$ (thermal skin depth in $100\,\mathrm{yr}$ is only $\sim 124\,\mathrm{m}$). Latent heat warms the freezing mush back toward $T_m$, capping the adiabatically frozen solid fraction at the Stefan number $St = c_p\,\delta T / L \approx 0.034$ ($\delta T = 30\,\mathrm{K}$), $0.11$ ($100\,\mathrm{K}$), or $0.45$ ($400\,\mathrm{K}$) for $c_p = 840\,\mathrm{J\,kg^{-1}\,K^{-1}}$, $L = 0.75\,\mathrm{MJ\,kg^{-1}}$.
- **Energetics of rapid compositional expulsion vs. mush drainage:** If fraction $\epsilon_C$ of light elements ($\Delta\rho_c \approx 600\,\mathrm{kg\,m^{-3}}$) is expelled over $100\,\mathrm{yr}$ from $St\,V_\mathrm{sc}$ ($r_\mathrm{sc} = 420$–$720\,\mathrm{km}$), gravitational power reaches $\sim \epsilon_C \times (1.8\times 10^4\text{–}1.1\times 10^6)\,\mathrm{TW}$, or $\epsilon_C \times 10^5\text{–}5\times 10^6\times$ a pre-ICN convective power $P_{B0} \sim 0.2\,\mathrm{TW}$. Even $\epsilon_C \sim 10^{-3}$–$10^{-2}$ yields $I = A\,(\tau_p/\tau_\mathrm{adv}) \gg I_c$, whereas slower mush compaction/drainage over $10^3$–$10^5\,\mathrm{yr}$ produces longer pulses ($\tau_p / \tau_\mathrm{adv} \gg 1$) at lower $A \sim 1$–$10^3$ — directly motivating our sweep over both brief ($0.5$–$1\,\tau_\mathrm{adv}$) and extended ($2$–$8\,\tau_\mathrm{adv}$) pulses.

---

## 3. Governing Equations, Numerical Method, and Validation

### 3.1 Equations (`dynamo.c`)
Standard Christensen et al. (2001) Boussinesq rotating-shell formulation with length $D = r_o - r_i$, time $\tau_\nu = D^2/\nu$, velocity $\nu/D$, and magnetic field $\sqrt{\rho\mu_0\eta_m\Omega}$:
$$E\left(\partial_t \mathbf{u} + \mathbf{u}\cdot\nabla\mathbf{u} - \nabla^2\mathbf{u}\right) + 2\hat{\mathbf{z}}\times\mathbf{u} + \nabla p = Ra\,\frac{\mathbf{r}}{r_o}\,T + Ra_C\,\frac{\mathbf{r}}{r_o}\,C + \frac{1}{Pm}(\nabla\times\mathbf{B})\times\mathbf{B},$$
$$\partial_t \mathbf{B} = \nabla\times(\mathbf{u}\times\mathbf{B}) + \frac{1}{Pm}\nabla^2\mathbf{B},\qquad \partial_t T + \mathbf{u}\cdot\nabla T = \frac{1}{Pr}\nabla^2 T,\qquad \nabla\cdot\mathbf{u}=\nabla\cdot\mathbf{B}=0,$$
with optional compositional field $C$ obeying $\partial_t C + \mathbf{u}\cdot\nabla C = Pr_C^{-1}\nabla^2 C$. Boundary conditions: no-slip ($\mathbf{u}=0$), electrically insulating inner core and outer mantle (exact potential-field matching on poloidal $G_{\ell m}$, toroidal $H_{\ell m}=0$), and fixed $T(r_i)=1$, $T(r_o)=0$. Volumetric pulses inject $Q(r,t) = A_\mathrm{vol}\,f_\mathrm{tophat}(t)\exp[-(r-r_i)^2/(2 w^2)]$ ($w=0.15$, smooth edge $0.02\,\tau_p$) into the $\ell=0$ heat equation (or $C$ equation for `comp_*`), normalized so $A = \Delta Q / Q_0$ with $Q_0 = 4\pi r_i r_o \overline{Nu} = 15.58$ ($A_\mathrm{vol} = 15.0$ per unit $A$).

Spatial discretization uses divergence-free poloidal–toroidal potentials ($\mathbf{u} = \nabla\times\nabla\times(W\mathbf{r}) + \nabla\times(Z\mathbf{r})$, similarly $G,H$ for $\mathbf{B}$), orthonormal spherical harmonics (exact $3/2$-rule Gauss–Legendre quadrature in $\theta$, paired-row radix-2 FFT in $\phi$, OpenBLAS `cblas_dgemm`), and Chebyshev Gauss–Lobatto collocation in $r$ with boundary-bordering LAPACK LU solves and zero hyperdiffusivity. Time integration uses L-stable **BDF3/EXT3** (imaginary-axis stability limit $|\omega\Delta t| \le 0.633$, stiff $(-1000)$ damping $|r|=0.073$). Energies are $E_\mathrm{kin} = \frac{1}{2V}\int u^2\,dV$ and $E_\mathrm{mag} = \frac{1}{2 E Pm V}\int B^2\,dV$; $Ro_\ell = (\bar{\ell}_u/\pi) Re E$; $f_{\mathrm{dip},\ell\le 12} = [\mathcal{P}_1(r_o)/\sum_{\ell=1}^{12}\mathcal{P}_\ell(r_o)]^{1/2}$ using the **Lowes total-field-power** spectrum $\mathcal{P}_\ell = \frac{2\ell+1}{\ell+1}\langle B_r^2\rangle_\ell$ (weighting higher $\ell$ slightly more strongly than Christensen & Aubert 2006's RMS radial-field $B_r$ ratio).

### 3.2 Analytical Selftests & Christensen et al. (2001) Benchmark
All 5 built-in checks (`./dynamo --selftest`) pass:
1. Associated Legendre orthonormality max error: **$7.99\times 10^{-15}$**; VSH integration-by-parts error: **$3.41\times 10^{-13}$**.
2. Clenshaw–Curtis shell volume relative error: **$1.22\times 10^{-16}$**.
3. VSH synthesis $\to$ analysis roundtrip error: $W=2.38\times 10^{-14}$, $Z=3.78\times 10^{-14}$, $\mathcal{D}_\ell W=5.93\times 10^{-12}$.
4. Exact spherical-Bessel $\ell=1$ free-decay magnetic eigenvalues ($t=0.01$, $\Delta t=10^{-4}$, $B_0=10^{-6}$): poloidal $-0.84846650$ vs. $-0.84846696$ (**$5.42\times 10^{-7}$**); toroidal $-2.37944716$ vs. $-2.37945077$ (**$1.52\times 10^{-6}$**, matching independent Python BDF3 to 7 digits).
5. Exact nonlinear MHD Lorentz–induction work conservation ($Ra=0$, random 3D $\mathbf{u},\mathbf{B}$): $dK_\mathrm{nl} = -2.85006796\times 10^6$, $dM_\mathrm{nl} = +2.85006796\times 10^6$, relative residual **$4.74\times 10^{-15}$**.

Comparison against Christensen et al. (2001) Case 0 & Case 1 (reference values from Skene, Marcotte & Tobias 2024, arXiv:2411.05499 Table 1, full text read; $E=10^{-3}, Ra=100, Pr=1, Pm=5, \eta=0.35$, $m$-symmetry 4):

| Case | Diagnostic | Reference (Skene 2024 / C2001) | `dynamo.c` ($L=24, N_r=25$) | Rel. diff |
|---|---|---|---|---|
| Case 0 (`TW0`) | $E_\mathrm{kin}$ | `58.35` | `58.307` | `-0.07%` |
| Case 0 (`TW0`) | drift $\omega_4$ | `+0.182` | `+0.1788` | `-1.8%` |
| Case 1 (`TW1`) | $E_\mathrm{kin}$ | `30.773` | `30.838` | `+0.21%` |
| Case 1 (`TW1`) | $E_\mathrm{mag}$ | `626.4` | `631.15` | `+0.76%` |
| Case 1 (`TW1`) | drift $\omega_4$ | `-3.10` | `-3.026` | `-2.4%` |

### 3.3 Resolution, Timestep, and Baseline-Proximity Checks (Batch 4)

Benchmark refinement at $L=31, N_r=33, N_\theta=48, N_\phi=128$ (interpolated from `c1_tw1_L24_fin.bin` via exact Chebyshev barycentric interpolation `resample_bin.py`, run `t=0.50`, $\Delta t=10^{-4}$) tightens Case 1 agreement to sub-percent precision: **$E_\mathrm{kin} = 30.629$** (`-0.47%` vs. `30.773`), **$E_\mathrm{mag} = 626.98$** (`+0.09%` vs. `626.4`), **$\omega_4 = -3.081$** (`-0.60%` vs. `-3.10`).

Convergence suite on the near-transition pulse `p_A12_tp1p0` ($A=12$, $\tau_p=1.0\,\tau_\mathrm{adv}$, peak/dip window $t \in [0.05, 0.25]$; `L=42` run to $t=0.177$, past all peak/minimum diagnostics):

| Grid $(L_{\max}, N_r, N_\theta, N_\phi)$ | $\Delta t$ | $E_{\mathrm{kin,max}}$ | $E_{\mathrm{mag,max}}$ | $Ro_{\ell,\max}$ | $M_{\min}$ | $\min f_{\mathrm{dip},\ell\le 12}$ | $\max |g_1^0|$ |
|---|---|---:|---:|---:|---:|---:|---:|
| `(24, 25, 36, 64)` | `4e-5` | `1181.40` | `2858.09` | `0.1337` | `1.3636` | `0.4982` | `0.7648` |
| `(24, 25, 36, 64)` | `2e-5` | `1181.40` | `2858.09` | `0.1337` | `1.3636` | `0.4982` | `0.7648` |
| `(31, 33, 48, 128)` | `4e-5` | `1145.90` | `2880.53` | `0.1298` | `1.3623` | `0.5557` | `0.7618` |
| `(42, 41, 64, 128)` | `3e-5` | `1132.56` | `2726.11` | `0.1255` | `1.3681` | `0.5428` | `0.7630` |

- **Timestep error** (`dt=4e-5` vs `2e-5`): **0.000%** across all 6 metrics (BDF3/EXT3 converged to 6+ digits).
- **Spatial error** (`L=31` vs finer `L=42`): $E_{\mathrm{kin,max}}$ `1.16%`, $M_{\min}$ `0.43%`, $|g_1^0|_{\max}$ `0.16%`, $Ro_{\ell,\max}$ `3.3%`, $\min f_\mathrm{dip}$ `2.3%`, $E_{\mathrm{mag,max}}$ `5.4%`. Relative to `L=24`, `L=31/42` shifts $\min f_{\mathrm{dip},\ell\le 12}$ **upward** by `+0.045–0.058` (making `L=24` slightly conservative on dipole shielding and raising the fit crossing from $I_c = 13.3$ to `~22.8–26.8` (showing significant resolution sensitivity in the exact $I_c$ value)). Note also `L=24` vs `L=31` slightly shifts the `t=0.20` trajectory via chaotic dispersion once $t > t_0 + 2\,\tau_\mathrm{adv}$.

**Pre-ICN baseline proximity check (`Ra_0 = 220` vs `150`):** Starting from `base_E3_Ra220.bin` ($\tau_\mathrm{adv} = 0.058\,\tau_\nu$, $Ro_\ell = 0.0335$, $f_\mathrm{dip} = 0.701$), an `A=12, tau_p = 1.0 tau_adv` pulse (`r220_A12_tp1p0` vs control `r220_A0_tp1p0`: `Ek_max=174`, `fdip_min=0.645`, `g10_min=0.537`) drives `Ek_max=2163` (`12.5x` control), `Em_max=3041`, `Rol_max=0.187`, `M_min=1.015`, **`fdip_min = 0.429`** (vs. `0.498` at `Ra_0=150`), and **`g10_min = 0.359`** (vs. `0.414` at `Ra_0=150`), while still keeping Earth-surface dipolarity `>= 0.972` with zero polarity reversal. Thus, a pre-ICN dynamo closer to the dipole–multipole boundary suffers stronger transient dip and sag for the same normalized pulse.

---

## 4. Complete Results Table

Full grid summary (`data/pulse_grid_summary.csv` and `data/all_runs_summary.csv`). **Diagnostic windows:** in `pulse_grid_summary.csv` (and the table below), `|g10|_pk` and `Em_pk` are evaluated over the pulse+transit window $w_p = [t_0,\, t_0+\tau_p+0.10]$ and `|g10|_sag` over $w_s = [t_0,\, \min(t_\mathrm{end}, t_0+\tau_p+0.45)]$, normalized by matched `ctrl_Ra150_A0` at identical $t$. By contrast, `all_runs_summary.csv` evaluates `g10_amp_min`/`g10_amp_max` over the full post-pulse run $t \ge t_0$: late chaotic drift after $t > 0.7$ shifts `g10_amp_min` slightly lower (`0.502` vs. `0.584` on `p_A12_tp1p0`, `0.271` vs. `0.326` on `p_A12_tp4p0`, `0.320` vs. `0.349` on `p_A48_tp1p0`) and pushes `g10_amp_max` up to `1.12–1.20` (matching `ctrl`'s own `+14.7%` drift):

| Run | $A$ | $\tau_p/\tau_\mathrm{adv}$ | $I=A\tau_p/\tau_\mathrm{adv}$ | $E_{\mathrm{kin,max}}/E_{\mathrm{kin},0}$ | $E_{\mathrm{mag,pk}}/E_{\mathrm{mag,ctrl}}$ | $\|g_1^0\|_\mathrm{pk}$ | $\|g_1^0\|_\mathrm{sag}$ | $Ro_{\ell,\max}$ | $M_{\min}$ | $\min f_{\mathrm{dip},\ell\le 12}$ | $\min f_{\mathrm{dip,surf}}$ | $t_\mathrm{multi}$ ($\tau_\nu$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ctrl_Ra150_A0` | 0 | — | 0 | 1.21 | 1.00 | 1.00 | 1.00 | 0.023 | 9.64 | 0.746 | 0.990 | 0.000 |
| `p_A3_tp0p5` | 3 | 0.5 | 1.5 | 3.56 | 1.60 | 1.05 | 0.96 | 0.046 | 4.22 | 0.681 | 0.988 | 0.000 |
| `p_A3_tp1p0` | 3 | 1.0 | 3.0 | 3.55 | 1.80 | 1.08 | 1.00 | 0.046 | 4.23 | 0.667 | 0.984 | 0.000 |
| `p_A6_tp0p5` | 6 | 0.5 | 3.0 | 6.99 | 2.16 | 1.05 | 0.94 | 0.070 | 2.55 | 0.622 | 0.986 | 0.000 |
| `p_A6_tp1p0` | 6 | 1.0 | 6.0 | 6.97 | 2.75 | 1.08 | 0.81 | 0.070 | 2.56 | 0.595 | 0.980 | 0.000 |
| `p_A6_tp2p0` | 6 | 2.0 | 12.0 | 7.38 | 2.86 | 1.09 | 0.62 | 0.079 | 2.59 | 0.569 | 0.976 | 0.000 |
| `p_A6_tp4p0` | 6 | 4.0 | 24.0 | 9.14 | 2.85 | 1.11 | 0.45 | 0.099 | 2.23 | 0.497 | 0.975 | 0.010 |
| `p_A12_tp0p5` | 12 | 0.5 | 6.0 | 16.35 | 2.96 | 1.07 | 0.83 | 0.114 | 1.35 | 0.550 | 0.982 | 0.000 |
| `p_A12_tp1p0` | 12 | 1.0 | 12.0 | 16.99 | 3.73 | 1.07 | 0.58 | 0.134 | 1.36 | 0.498 | 0.961 | 0.008 |
| `p_A12_tp2p0` | 12 | 2.0 | 24.0 | 16.99 | 3.74 | 1.07 | 0.48 | 0.142 | 1.40 | 0.445 | 0.952 | 0.100 |
| `p_A12_tp4p0` | 12 | 4.0 | 48.0 | 19.29 | 3.65 | 1.07 | 0.33 | 0.148 | 1.54 | 0.372 | 0.933 | 0.292 |
| `p_A12_tp8p0` | 12 | 8.0 | 96.0 | 22.94 | 3.63 | 1.08 | 0.19 | 0.168 | 0.55 | 0.349 | 0.924 | 0.628 |
| `p_A24_tp0p5` | 24 | 0.5 | 12.0 | 35.03 | 3.66 | 1.12 | 0.77 | 0.182 | 0.69 | 0.546 | 0.981 | 0.000 |
| `p_A24_tp1p0` | 24 | 1.0 | 24.0 | 34.90 | 4.17 | 1.12 | 0.73 | 0.198 | 0.70 | 0.478 | 0.981 | 0.030 |
| `p_A24_tp2p0` | 24 | 2.0 | 48.0 | 34.42 | 4.35 | 1.12 | 0.39 | 0.204 | 0.74 | 0.383 | 0.934 | 0.210 |
| `p_A48_tp0p5` | 48 | 0.5 | 24.0 | 76.23 | 5.46 | 1.16 | 0.67 | 0.287 | 0.35 | 0.466 | 0.976 | 0.018 |
| `p_A48_tp1p0` | 48 | 1.0 | 48.0 | 75.23 | 6.47 | 1.16 | 0.35 | 0.290 | 0.36 | 0.359 | 0.942 | 0.102 |
| `comp_A12_tp1p0_PrC4` | 12 | 1.0 | 12.0 | 30.44 | 3.30 | 1.09 | 0.55 | 0.219 | 0.84 | 0.502 | 0.968 | 0.000 |
| `comp_A12_tp2p0_PrC4` | 12 | 2.0 | 24.0 | 30.24 | 3.26 | 1.09 | 0.33 | 0.216 | 0.85 | 0.408 | 0.957 | 0.164 |
| `bc_A12_tp1p0_Tjump` | $\Delta T=5$ | 1.0 | — | 29.96 | 3.97 | 1.09 | 0.52 | 0.182 | 0.96 | 0.481 | 0.973 | 0.032 |
| `steady_E3_Ra350` | steady | $\infty$ | $\infty$ | 9.49 | — | — | — | 0.094 | 1.31 | 0.487 (mean 0.529) | 0.945 | 0.053 |
| `steady_E3_Ra550` | steady | $\infty$ | $\infty$ | 21.32 | — | — | — | 0.164 | 0.51 | 0.308 (mean 0.354) | 0.896 | 0.984 |
| `steady_E3_Ra800` | steady | $\infty$ | $\infty$ | 35.97 | — | — | — | 0.210 | 0.58 | 0.180 (mean 0.228) | 0.751 | 1.079 |

Fitted transient scalings (16 volumetric pulses): $E_\mathrm{kin,max}/E_{\mathrm{kin},0} \approx 1.09\,A^{1.105}$ ($R^2 = 0.987$, i.e. $U_\max \propto A^{0.55}$), $E_\mathrm{mag,max}/E_{\mathrm{mag},0} \approx 1.16\,A^{0.417}(\tau_p/\tau_\mathrm{adv})^{0.099}$ ($R^2 = 0.955$), $Ro_{\ell,\max} \approx 0.024\,A^{0.661}$ ($R^2 = 0.949$), $M_{\min} \approx 11.7\,A^{-0.898}$ ($R^2 = 0.920$), and $\min f_{\mathrm{dip},\ell\le 12} \approx 0.79\,I^{-0.177}$ ($R^2 = 0.936$).

## 5. Figures

![Time series of pulse surge, muted CMB dipole boost, delayed sag, and Ro_l](figures/fig1_pulse_timeseries.png)
![2D phase diagram and buoyancy-impulse master curve](figures/fig2_phase_diagram_impulse.png)
![Compositional vs thermal pulse and failure of steady Ro_l criterion](figures/fig3_comp_and_rol_failure.png)
![Steady CA06 scaling vs actual CMB dipole and delayed sag](figures/fig4_scaling_vs_sag.png)

## 6. Key Limitations & Scope Caveats

- **Moderate Ekman number & scale separation:** All runs use $E = 10^{-3}$, $Pr = 1$ (or $Pr_C = 4$), $Pm = 5$ ($\tau_\mathrm{dip}/\tau_\mathrm{adv} \approx 13.9$, vs. Earth's $E \sim 10^{-15}$, $Pm \sim 10^{-5}$, $\tau_\mathrm{dip}/\tau_\mathrm{adv} \approx 266$). Consequently, **we do not claim the exact numerical value $I_c \approx 13.3$ (`~22.8–26.8` after $L=31/42$ shift) transfers unchanged to Earth.** Rather, the *qualitative mechanism* — diffusive shielding of the axial dipole for $\tau_p \ll \tau_\mathrm{dip}$ (expected to be **even stronger** in Earth, where $\tau_p/\tau_\mathrm{dip} \approx 2.6\times 10^{-3}$ vs. $0.036$–$0.072$ here!), breakdown scaling with integrated buoyancy impulse rather than instantaneous $Ro_\ell$ or $M$, muted peak CMB dipole gain vs. core-field surge, and delayed post-pulse dipole sag — is expected to persist, though Earth's turbulent force balance (MAC vs. viscous-modified here) and higher $Rm \sim 10^3$ could permit faster polarity reversals or lower $I_c$.
- **Fixed inner-core radius & insulating inner core:** Our shell fixes $\eta = 0.35$ (modern inner core) rather than growing from $r_i \to 0$ to $r_\mathrm{sc} \approx 420$–$720\,\mathrm{km}$ ($\eta \approx 0.12$–$0.21$), and uses an insulating inner core (an electrically conducting inner core adds additional magnetic inertia, further buffering short pulses).
- **Single baseline initial condition:** All primary runs launch from one dipolar snapshot (`base_E3_Ra150.bin`); ensemble scatter across initial phases/tilts and chaotic drift after $t > 0.6\,\tau_\nu$ are partly controlled by comparison against `ctrl_Ra150_A0` (Batch 4 checks `Ra=220` proximity).
- **Boussinesq, non-mushy driving:** No density stratification, moving solidification front, or dendritic mush compaction. At Earth's Lewis number ($\kappa_T/\kappa_C \sim 10^3$), compositional sharpness exceeds our $Pr_C = 4$ case.
- **Unresolved extreme $Pr_C = 10$:** `comp_A12_tp1p0_PrC10` blew up at $N_r = 25$ and is excluded.

## 7. Sources Opened & Prior Art Checked

- **Full-text read:** Wilson, A. J., Davies, C. J., Walker, A. M., Pozzo, M., Alfè, D. & Deuss, A. (2025), *Nat. Rev. Earth Environ.* 6, 140–154 (`nree2025.pdf`, §"Freezing of supercooled Fe liquids" and §"Palaeomagnetic evidence of inner core growth", pp. 145–150); Clarke, A. T., Davies, C. J., Mason, S. J. & Naskar, S. (2025/2026), arXiv:2505.06251 / *GJI* 246(1), doi:10.1093/gji/ggag092 (steady-state dipole–multipole transition paths down to $E \sim 10^{-6}$, citing Christensen & Aubert 2006 $Ro_\ell \sim 0.12$ and Tassin et al. 2021 $M \sim 1$); Skene, C. S., Marcotte, F. & Tobias, S. M. (2024), arXiv:2411.05499 (Table 1 benchmark values for Christensen et al. 2001 Case 0 & Case 1).
- **Abstract/search-summary only (gated/timed out):** Wilson et al. (2025), *Nat. Commun.* s41467-025-62841-4 (Springer cookie gate; establishes Fe–C lowers supercooling to ~250–400 K); IPGP seminar page on ICN paleomagnetic signature (timed out).
- No 2024–2026 published study was found quantifying the 3D MHD dynamo response to a finite-duration century-scaled inner-boundary buoyancy pulse across $(A, \tau_p/\tau_\mathrm{adv})$ and $Pr_C/Pr_T$.

## 8. Reproduction Command

```bash
gcc -O3 -march=native -std=gnu11 -o dynamo submission/PC-003876/dynamo.c -lopenblas -lm
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 ./dynamo --selftest
# Regenerate figures & summary tables from archived data CSVs:
bash submission/PC-003876/reproduce.sh
```
*(Full 3D MHD sweeps take ~1.5 hr wall time on 4 single-thread CPU cores. `data/` archives full time-series CSVs for 4 representative primary pulses [`p_A12_tp1p0`, `p_A12_tp4p0`, `p_A24_tp1p0`, `p_A48_tp1p0`] plus `ctrl_Ra150_A0`, `comp_A12_tp1p0_PrC4`, `comp_A12_tp2p0_PrC4`, `bc_A12_tp1p0_Tjump`, `conv_*`, `r220_*`, `c0_L24`, `c1_tw1_L24_fin`, and `c1_tw1_L31_conv`, alongside complete summary CSVs covering all 24 runs; `make_p3876_figs.py` reads the full set from `./.tmp/dynamo/p3876/`.)*
