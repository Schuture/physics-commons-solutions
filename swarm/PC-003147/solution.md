# PC-003147: Nonlinear Saturation Mechanisms and Two-Channel Quasilinear Closures for Kinetic Ballooning and Microtearing Turbulence

**Candidate verdict:** `partial` (explicit, verified reduced-model progress and extracted nonlinear gyrokinetic benchmark analysis; **not** a validated multi-code nonlinear gyrokinetic MTM+KBM saturation rule, because no public nonlinear MTM gyrokinetic flux database exists as of 2026-12-26).

---

## 1. Summary of Main Results

1. **Exact vector-graphics extraction & benchmark audit of Najlaoui et al. (2025) (`hal-05226098v1`, JET #75225 high-$\beta$, low-$\hat{s}$ KBM core):**
   - Extracted Figs. 10–11 directly from PDF vector paths (`pymupdf`, tick residuals $<1.1\times 10^{-4}$). All four printed Eq. (11) RMS relative errors match to rounding: extracted `Gamma_i=66.96%`, `Gamma_e=45.57%`, `Q_i=75.92%`, `Q_e=64.74%` vs printed `67.0%`, `45.6%`, `75.9%`, `64.7%`.
   - **Data-audit findings:** (i) Table III lists 14 cases, while Figs. 10–11 plot **$N=13$ points** (7 unsheared, 6 sheared; Case 14 absent); (ii) one sheared point (`Q_i=8.013`, `Q_e=4.773`) has exact `Q_i(A_||)=Q_e(A_||)=0` in GKW and is absent from Fig. 11 `A_||` markers; (iii) the 5 green `GKW-QL` crosses in Fig. 10 have **transposed axes** (`x = GKW-QL`, `y = GKW`, verified to $<0.001$), revealing that even with exact GKW linear eigenmodes, TGLF SAT2 hits `Q_i` to **6.64%** RMS and `Q_e(phi)` to **21.25%** RMS, yet misses **50.50%** RMS on total `Q_e` because it misses magnetic flutter `Q_e(A_||)`.
   - **Regime separation & quadratic flutter scaling:** Across the 13 points, the GKW flutter fraction $Q_e(A_\parallel)/Q_e$ shifts from **29.4–41.6%** in the 5 high-flux unsheared runs ($\gamma_{EN}=0$) to **55.2–62.7%** in 5 of the 6 sheared runs ($\gamma_{EN}=0.05$). In Fig. 13 ($k_\theta\rho_s\in[0.40,1.01]$), $Q_e(\phi)$ decays steeply (slope $-2.14$ to $-4.63$) while $Q_e(A_\parallel)$ forms a flat high-$k_\theta$ tail (slope $-0.25$ to $-0.85$; ~13% of Case 12's flutter lies above $k_\theta\rho_s=1.0$). For the 3 unsheared $R/L_{T_i}=4.2$ cases (3, 1, 4), $Q_e(A_\parallel)/Q_e(\phi)=0.297\,(R/L_{T_e})-0.035$ ($R^2=0.9959$).
   - **Strict LOO-CV two-channel closure on JET #75225 ($N=13$):** Baseline TGLF has `64.74%` total `Q_e` error and **`100.39%` flutter error** (while `Q_e(phi)` error is only `31.35%`). Adding a separate flutter channel:
     - `M1` (`Q_e(A_||) = 0.935 Q_e(phi)_TGLF`, 1 param): LOO-CV total `Q_e` **53.63%**, flutter **73.15%** ($\Delta\mathrm{BIC}=-4.9$).
     - `M2` (`(0.465 + 0.977 I_sh) Q_e(phi)_TGLF`, 2 params): LOO-CV total `Q_e` **46.91%**, flutter **63.81%** ($\Delta\mathrm{BIC}=-7.9$; bootstrap 95% CI `cE ∈ [-0.33, +1.61]` spans zero due to high leverage — disclosed honestly).
     - `M4` (`(0.006 + 0.015 I_sh) Q_e(phi)_TGLF^3.284`, 3 params): LOO-CV total `Q_e` **27.98%**, flutter **39.29%** ($\Delta\mathrm{BIC}=-19.7$, caution: $k=3$ on $N=13$).
     - **`M3-hybrid`** (`0.094 [Q_e(phi)_GKW]^2.19`, **2 params, no shear flag**): LOO-CV total `Q_e` drops from `64.74%` to **20.99%** (full **14.01%**), flutter from `100.39%` to **37.50%** (full **25.04%**), $\Delta\mathrm{BIC}=-34.7$. **Leverage disclosure:** Dropping Case 12 ($Q_e=28.58$, $N=12$) shifts `M3-h` from `c_0=0.094, alpha=2.19` to **`c_0=0.0021, alpha=4.22`** and predicts Case 12 out-of-sample at `63.36` (`+121.7%`), though superlinear scaling still beats `M1-h` on $N=12$ (`17.03%` vs `24.68%`, $\Delta\mathrm{BIC}=-6.42$). By contrast, `M4` without Case 12 stays closer in prediction (`38.00`, `+33.0%`). Also note 1 low-flux unsheared point (`Q_e=0.255`, `Q_e(A_||)=-0.118`) has negative flutter (`-46.3%`). The qualitative superlinear flutter scaling is robust, while the specific "quadratic" exponent $\alpha\approx 2.19$ leans heavily on Case 12.
     - Checking JET #75225 $\rho=0.15$ ($q=1.1$, $\beta_{\rm tot}=3.2\%$, estimated $\beta_e\approx 1.37\%$) against Zhang et al. (2026, `arXiv:2607.11789v2`) gives $q^2\beta_e\approx 0.0165$ ($1.18\times$ CBC $C_{\rm nl}\approx 0.014$; using $\beta_{\rm tot}$ gives $0.0387$), placing it right at/above the non-zonal transition threshold.

2. **First-principles 5-field 8-moment Grad–Braginskii EM drift-fluid spectral DNS (`em_drift_fluid_5f.py`, 85 runs, 52 converged):**
   - Double-periodic sheared slab $B_{0y}(x)=s_0\sin(k_0 x)$ evolving $(\Omega, \psi, n, T_e, q_\parallel)$ with a strictly positive-definite $2\times 2$ Braginskii $Z=1$ Onsager collision matrix ($\det R = \frac{0.51}{3.16}\hat{\mu}^2\nu^2>0$, exact steady recovery $\eta=0.51\hat{\mu}\nu, \alpha_T=0.71, \chi_\parallel=3.16/(\hat{\mu}\nu)$, Wiedemann–Franz `1.6116`) and dynamic heat-flux inertia $m_q=2.5\hat{\mu}$ (needed to capture time-dependent thermal-force tearing-parity MTM modes at $\Delta'<0$ where static Braginskii is stable).
   - **Exact verification (incl. Galilean Ohm's-law fix):** Following independent audit (`#60`), the inductive advection term $-\hat{\beta} v_{E0}\partial_y\psi$ was restored in Ohm's law for `VE != 0` in both `rhs()` and `linear_eigenmodes()`, and all 12 `VE != 0` runs were re-executed. Ideal free-energy drift $-1.36\times 10^{-12}$ at $\Delta t=0.0025$; uniform `vE0=2.0` Galilean invariance relative error **`4.1e-16`–`2.1e-15`** across all 5 fields (`psi = 5.14e-16`); forced/collisional/viscous midpoint power-balance relative residual **`1.06e-3`** over `dt=0.001` (exact instantaneous termwise budget verified separately); linear matrix eigenmode vs RK4 DNS growth rate relative error **$6.33\times 10^{-10}$** (`MTM_pure`: `psi_rat=1.000`, `phi_rat=2.2e-13`, `bx/phi=33.7`) and **$4.70\times 10^{-13}$** (`KBM_pure`: `phi_rat=1.000`, `psi_rat=1.8e-14`, `bx/phi=0.085`); `alpha_T=0.0` removes the tearing instability (`gam=0.002`, `psi_rat=7e-12`).
   - **Zonal turn-offs reveal distinct mode-specific saturation brakes (with block-SE significance):**
     - **Pure MTM ($\kappa_B=0$, stationary; `full`: `Qe_es=3.32±0.68, Qe_em=3.78±0.64, Qe_tot=7.10, ff=53.2%, pb=+14.8%`):** Removing zonal temperature flattening (`no_zf_Te`) produces the only statistically significant flutter surge: $Q_e^{\rm em}$ rises **+85%** (`3.78±0.64 → 7.01±1.12`, **`+2.50σ`**, `Qe_tot +2.29σ`, `ff: 53.2% → 71.5%`, `pb=+4.3%`). Removing zonal density (`no_zf_n`) significantly suppresses `Qe_tot` (`7.10 → 4.35`, **`-3.34σ`**, `Qe_es -2.38σ`). By contrast, `no_zf_psi` (`Qe_em +27%`, `4.80±0.75`, `ff: 61.6%`) is **`+1.03σ`**, and `no_zf_phi` (`Qe_es +96%`, `6.50±2.31`, `Qe_em +21%`, `ff: 41.3%`) is **`+1.32σ`** on `Qe_es` (`+0.44σ` on `Qe_em`) — consistent in sign with zonal-flow/$A_\parallel$ braking but within $\sim 1.3\sigma$ over this averaging window. Positive `pb=+14.8%..+32.8%` in `64×32` runs reflects slow secular zonal-energy growth, whereas `128×64` settles to `pb=+3.1%` (`Qe_es=1.82±0.63`, `ff=71.0%` vs `52.3%` at `96×48`).
     - **KBM-dominated (`KBM2`, $\kappa_B=0.06$) and Hybrid (`HYB2`, $\kappa_B=0.025$):** Removing zonal flows (`no_zf_phi`) or all zonal modes triggers **energy runaway** ($t\approx 26.5\text{–}31$), while removing zonal magnetic fields (`no_zf_psi`) **unquenches subdominant MTM flutter** (`HYB2 full`: `Qe_es=1789±1682 [h1=3636, h2=1.56], Qe_em=0.00, pb=-18.9%` vs `HYB2 no_zf_psi`: `Qe_es=42±35 [h1=82.3, h2=3.0], Qe_em=1.74±1.18, ff=4.0%, r_MR=0.72, pb=-205.1%`; `KBM2 full`: `Qe_es=2.66±1.34, Qe_em=0.00, pb=-276.9%` vs `KBM2 no_zf_psi`: `Qe_es=0.43±0.51, Qe_em=0.02±0.01, ff=4.3%, pb=-10,008%`). Because these KBM2/HYB2 runs are extreme post-burst decaying transients, they are reported strictly as qualitative mechanism evidence, never as stationary flux fits.
   - **Equilibrium $E\times B$ shear scan (`VE`, post-Ohm's-law fix):** On `MTM` ($\kappa_B=0$), equilibrium shear produces a **non-monotonic** total-flux and flutter-fraction response: `VE=0.0` (`Qe_es=3.32±0.68, Qe_em=3.78±0.64, Qe_tot=7.10, ff=53.2%`), `VE=0.6` (`gE=0.075`: `Qe_es=2.52±0.31, Qe_em=4.02±0.60, Qe_tot=6.54 [-7.9%], ff=61.4%`), `VE=1.4` (`gE=0.175`: `Qe_es=3.21±0.35, Qe_em=4.87±1.10, Qe_tot=8.07 [+13.7%], ff=60.3%`), and `VE=2.5` (`gE=0.312`: `Qe_es=4.72±1.47, Qe_em=2.97±0.48, Qe_tot=7.68 [+8.3%], ff=38.6%`). (Before restoring $-\hat{\beta} v_{E0}\partial_y\psi$, the buggy `VE` scan overstated destabilization as `+46–62%` with flat `ff`.) With the Galilean-invariant Ohm's law, moderate shear (`VE=0.6–1.4`) **enhances flutter fraction `53.2% → 60.3–61.4%`** (same direction as JET `#75225`, though modest in total flux `+14%` peak vs Sun+26), while strong shear (`VE=2.5`) suppresses flutter `-21%` and raises `Qe_es +42%`. All 5 `HYB2` `VE` runs remain KBM-dominated with `Qe_em=0.00` (transients `pb=-4.7%..-653%`).
   - **Opposite role of $r_{\rm MR}$ in MTM vs ITG/KBM:** In the MTM $\hat{\beta}$ scan (`0.5→1.0→2.0→4.0`), the RMS Maxwell-to-Reynolds stress ratio rises linearly at low $\hat{\beta}$ (`0.5→1.0`: local log-slope **0.989**, consistent with `arXiv:2607.11789v2` Eq. 36) before saturating (`1.93→3.83→4.93→5.36`), while `ff` climbs from **17.6% to 78.8%** and $Q_e^{\rm es}$ plunges from `36.35` to `0.89`. Thus, strong Maxwell stress stabilizes $E\times B$ transport in MTM turbulence, opposite to the destabilizing non-zonal transition it drives in ITG/KBM turbulence.
   - **Out-of-sample two-channel QL closure on the 18 converged DNS points:**
     - `QL1` (single dominant mode, TGLF-analog): `Qe_em` LOO-CV **114.48%** (fails because dominant $w_{Q_e^{\rm em},\phi}$ varies $130\times$ across $\hat{\beta}\in[0.5,4]$ while actual flutter falls), `Qe_tot` LOO-CV **99.05%**.
     - `QL2` (Giacomin-style single $Q_0\Lambda_{\rm all}^\alpha$): `Qe_tot` LOO-CV **88.76%** (`alpha=0.08`, reflecting mixed regimes where Giacomin's single-regime $\alpha\simeq 2.5$ for pure STEP hybrid-KBM does not transfer directly across MTM+KBM).
     - `QL3` (separate MTM $\gamma/\langle k_\perp^2\rangle_\psi\cdot w_{Q_e^{\rm em},b_x}$, ungated): `Qe_em` LOO-CV **59.17%**.
     - **`QL4` (mode-specific + KBM-competition gate $C_M \Lambda_{M,\rm em}^{a_M} e^{-c_K \gamma_K/\gamma_M}$, 3 params):** `Qe_em` full **26.86%**, **LOO-CV 33.23%** (`a_M=1.16, c_K=3.62`), a **$3.4\times$ reduction** over `QL1`. **Gate disclosure:** Across the 18 runs, $r_k = \gamma_K/\gamma_M$ clusters tightly at `[0.84, 0.98]` ($\exp(-3.62 r_k)\in[0.029, 0.047]$) for all MTM runs vs `[1.49, 10.0]` ($\exp\in[0, 0.0045]$) for all KBM/HYB runs, so the exponential gate acts primarily as a binary regime switch (`QL5` MTM-only already gets `30.46%` vs `33.23%`). Moreover, 6 of the 18 `dns_ql_db` runs have strongly negative `pb` (`C_HYB_ES -408%`, `C_HYB_hb0.5 -85%`, `C_HYB_hb4.0 -230%`, `C_HYB_kB0.06 -213%`, `C_KBM_hb4.0 -218%`, and `C_MTM_aT0.0` `Qe=0, pb=-193%`).
     - **`QL5` (MTM-only stationary subset, $N=13$):** `Qe_em` **LOO-CV 30.46%** (`C_M=0.294, a_M=0.796`; `Qe_em` holdout errors: `-5.0%` at `kTe=6.5`, `+2.4%` at `nu=12`, `+43%` at `hb=4.0`). By contrast, `Qe_es` (`a_E=0.0057, b_beta=2.51`) hits `17.06%` full RMS **but `77.97%` LOO-CV**, with large holdout errors (`-72%` at `hb4`, `-71%` at `kTe6.5`, `-83%` at `nu12`; total `Qe` holdout errors `18.8%`, `30.4%`, `43.7%`) dominated by single high-leverage point `C_MTM_hb0.5` (`Qe_es=36.35`).

---

## 2. Exact Model Equations & Verification Summary

In gyroBohm units ($x,y/\rho_s$, $t\,c_s/L_\perp$, $z/(qR_0)$), with $\hat{\beta}=\frac{\beta_e}{2}(qR_0/L_\perp)^2$, $\hat{\mu}=\frac{m_e}{m_i}(qR_0/L_\perp)^2$, $B_{0y}(x)=s_0\sin(k_0 x)$, $\nabla_\parallel f = B_{0y}\partial_y f - \hat{\beta}[\psi, f]$, $b_x = +\hat{\beta}\partial_y\psi$, $\Omega=\nabla_\perp^2\phi$, $j_\parallel=-\nabla_\perp^2\psi$:

$$\partial_t \Omega + [\phi,\Omega] = \nabla_\parallel j_\parallel - \kappa_B \partial_y(n+T_e) - \mathcal{D}\Omega,$$
$$\hat{\beta}\partial_t\psi + \hat{\mu}(\partial_t j_\parallel + [\phi,j_\parallel]) = \nabla_\parallel(n+T_e-\phi) - (\kappa_n+\kappa_{Te})b_x - (r_{11}j_\parallel + r_{12}q_\parallel) - \mathcal{D}_\psi(\hat{\beta}+\hat{\mu}k^2)\psi,$$
$$\partial_t n + [\phi,n] + \kappa_n\partial_y\phi = \nabla_\parallel j_\parallel + \kappa_B\partial_y(\phi-n-T_e) - \mathcal{D}n,$$
$$\tfrac{3}{2}(\partial_t T_e + [\phi,T_e] + \kappa_{Te}\partial_y\phi) = \nabla_\parallel(j_\parallel - q_\parallel) + \kappa_B\partial_y(\phi-n-T_e) - \mathcal{D}T_e,$$
$$m_q(\partial_t q_\parallel + [\phi,q_\parallel]) = -\nabla_\parallel T_e + \kappa_{Te}b_x - (r_{12}j_\parallel + r_{22}q_\parallel) - m_q\mathcal{D}q_\parallel,$$

with $r_{22}=\hat{\mu}\nu/3.16$, $r_{12}=\alpha_T r_{22}$, $r_{11}=(0.51+\alpha_T^2/3.16)\hat{\mu}\nu$, $m_q=2.5\hat{\mu}$, $\mathcal{D}=D_2 k^2 + \nu_4 k^4$. Free energy $\mathcal{E}=\frac{1}{2}\langle |\nabla\phi|^2+\hat{\beta}|\nabla\psi|^2+\hat{\mu}j_\parallel^2+n^2+\frac{3}{2}T_e^2+m_q q_\parallel^2\rangle$ obeys $d\mathcal{E}/dt = \kappa_n(\Gamma^{\rm es}+\Gamma^{\rm em}) + \kappa_{Te}(Q_e^{\rm es}+Q_e^{\rm em,cond}+Q_e^{\rm em,conv}) - \mathcal{D}_{\rm coll} - \mathcal{D}_{\rm hyp}$ (`verify_linear_and_ideal.py`).

| Check | Result |
|---|---|
| Ideal free-energy drift (`dt = 0.02, 0.01, 0.005, 0.0025`, $T=0.2$) | `-1.45e-8`, `-2.72e-9`, `-5.11e-11`, **`-1.36e-12`** |
| Forced midpoint power-balance residual (`dt=0.001`, `verification_checks.json`) | `dE/dt=0.03245` vs `rhs_mid=0.03241` (**`rel_residual = 1.06e-3`**) |
| Uniform `vE0=2.0` Galilean invariance (post-fix `w, psi, n, Te, q`) | `4.1e-16`, **`5.1e-16`**, `4.9e-16`, `4.8e-16`, `2.1e-15` |
| Braginskii $Z=1$ steady limit (`eta_eff`, `aT_eff`, `chi_eff`, `WF`) | `0.1530`, `0.7100`, `10.5333`, `1.6116` (exact; `det(R)=0.01453>0`) |
| `MTM_pure` eigenmode vs RK4 DNS (`ky=0.375`, `psi_rat=1.00`, `phi_rat=2.2e-13`) | `0.3219222270` vs `0.3219222268` (`rel_err = 6.33e-10`) |
| `KBM_pure` eigenmode vs RK4 DNS (`ky=0.375`, `phi_rat=1.00`, `psi_rat=1.8e-14`) | `0.5522312037` vs `0.5522312037` (`rel_err = 4.70e-13`) |
| Thermal-force check (`aT = 0.0 / 0.71 / 1.5`) | `gam = +0.0020 (no tear) / +0.3387 / +0.6247` |

---

## 3. Najlaoui et al. (2025) Two-Channel Closure Benchmark ($N=13$)

| Model | $k$ | `Qe_tot` Full / LOO (%) | `Qe(A_||)` Full / LOO (%) | AICc | BIC | Fitted Parameters |
|---|---|---|---|---|---|---|
| Baseline TGLF (SAT2, Table IV) | 0 | 64.74 / 64.74 | 100.39 / 100.39 | 51.97 | 51.97 | — |
| TGLF `phi` only (`A_||=0`) | 0 | 63.75 / 63.75 | 100.00 / 100.00 | 51.56 | 51.56 | — |
| `M1`: $c_0 Q_e^\phi$ (TGLF) | 1 | 48.59 / 53.63 | 63.77 / 73.15 | 46.87 | 47.07 | `[0.935]` |
| `M2`: $(c_0+c_E I_{\rm sh})Q_e^\phi$ (TGLF) | 2 | 39.22 / 46.91 | 49.46 / 63.81 | 44.14 | 44.07 | `[0.465, 0.977]` |
| `M3`: $c_0 (Q_e^\phi)^\alpha$ (TGLF) | 2 | 42.26 / 60.25 | 55.20 / 90.61 | 46.07 | 46.00 | `[0.095, 2.277]` |
| `M4`: $(c_0+c_E I_{\rm sh})(Q_e^\phi)^\alpha$ (TGLF) | 3 | 22.57 / **27.98** | 26.94 / **39.29** | 33.24 | 32.27 | `[0.006, 0.015, 3.284]` |
| `M1-h`: $c_0 Q_e^\phi$ (GKW $\phi$) | 1 | 24.44 / 30.12 | 43.68 / 53.83 | 29.00 | 29.21 | `[1.079]` |
| `M2-h`: $(c_0+c_E I_{\rm sh})Q_e^\phi$ (GKW $\phi$) | 2 | 17.50 / 22.56 | 31.28 / 40.32 | 23.16 | 23.09 | `[0.580, 0.767]` |
| **`M3-h`: $c_0 (Q_e^\phi)^\alpha$ (GKW $\phi$)** | 2 | **14.01 / 20.99** | **25.04 / 37.50** | **17.37** | **17.30** | `[0.094, 2.190]` |

Additional metrics: `Q_i` 1-parameter scale factor `c = 0.575` cuts `Q_i` RMS from `75.92%` to **`28.65%` LOO-CV**. Cross-regime `M1` transfer (`train uns → test sh`: `56.85%`; `train sh → test uns`: `91.30%`) highlights that unsheared and sheared flutter ratios differ sharply.

---

## 4. DNS Convergence Table (`MTM_ref`, $\kappa_B=0, \hat{\beta}=2, \nu=6, \kappa_{Te}=5, D_2=0.22$)

| Run | $Q_e^{\rm es} \pm \mathrm{SE}$ (`h1, h2`) | $Q_e^{\rm em} \pm \mathrm{SE}$ (`h1, h2`) | `ff` (%) | `r_MR` | `flat_T` | Power bal. | Wall (s) |
|---|---|---|---|---|---|---|---|
| `64×32` (base) | `3.32 ± 0.68` (`2.12, 4.48`) | `3.78 ± 0.64` (`4.40, 3.17`) | 53.2 | 4.93 | 0.31 | +14.8% | 59.3 |
| `96×48` (headline) | `4.01 ± 0.23` (`4.21, 3.82`) | **`4.40 ± 1.06`** (`2.56, 6.17`) | 52.3 | 4.52 | 0.32 | +20.5% | 89.8 |
| **`128×64` (+1 ref.)** | `1.82 ± 0.63` (`2.63, 1.04`) | **`4.46 ± 0.60`** (`4.33, 4.59`) | 71.0 | 5.36 | 0.38 | **+3.1%** | 162.2 |
| `64×32`, `dt/2, cfl/2` | `4.05 ± 1.26` (`2.35, 5.71`) | `4.17 ± 0.36` (`4.39, 3.96`) | 50.7 | 4.26 | 0.34 | +18.1% | 95.8 |
| `64×32`, `nu4=2e-3` | `3.29 ± 1.10` (`1.53, 5.00`) | `4.60 ± 0.64` (`5.13, 4.07`) | 58.3 | 4.93 | 0.35 | +20.1% | 47.7 |
| `L=12π` (`48×24`) | `1.18 ± 0.43` (`0.51, 1.83`) | `3.00 ± 0.45` (`2.30, 3.68`) | 71.7 | 5.65 | 0.40 | +10.9% | 29.2 |
| `L=24π` (`96×48`) | `3.47 ± 1.02` (`2.07, 4.82`) | `4.13 ± 0.73` (`4.31, 3.96`) | 54.4 | 4.48 | 0.30 | +20.9% | 80.4 |
| `64×32`, `seed=2` | `4.40 ± 1.83` (`1.25, 7.46`) | `4.00 ± 0.79` (`5.25, 2.78`) | 47.6 | 4.78 | 0.31 | +32.8% | 41.5 |

`Qe_em` converges to **`3.78–4.60`** (`128×64` is `+1.4%` above `96×48`, with `h1=4.33, h2=4.59` and `pb=+3.1%`), `r_MR` to `4.26–5.36`, and `flat_T` to `0.30–0.38`. Chaotic intermittent variance is larger in `Qe_es` (`1.82±0.63` at `128×64` vs `4.01±0.23` at `96×48`) and in `L=12π` (under-sized box); `192×96` hit the 240 s/CFL cap at `t=26.9` and is not claimed as converged.

---

## 5. Honest Weaknesses & What Remains Open

- **No public nonlinear MTM gyrokinetic flux database exists** (Zenodo `8170749` and `7638832` are linear-only; `24787984` SAT3 is ITG/TEM; STEP/MAST-U data are request-only; Hamed et al. 2025 PDF was blocked/not opened). Thus the empirical closure fits on Najlaoui 2025 ($N=13$, single JET shot, only 5 cases mapped to Table III) **cannot** establish cross-tokamak or pedestal/ST-MTM universality.
- **Fluid-vs-gyrokinetic gap:** Our 2D double-periodic sheared-slab 5-field Grad–Braginskii model lacks 3D toroidal ballooning geometry, $\delta B_\parallel$, trapped particles, kinetic Landau damping, and ion temperature gradient ($T_i$) dynamics. Its `KBM2`/`HYB2` runs exhibit post-burst transient decay (`pb < -100%`) rather than stationary KBM turbulence, and equilibrium shear did not reproduce JET #75225's jump in `ff` (29–42% → 55–63%).
- **Small-$N$ overfitting & transient sensitivity:** `M4` has $k=3$ on $N=13$; `M2` bootstrap `cE` 95% CI `[-0.33, +1.61]` includes zero; dropping Case 12 shifts `M3-h` exponent from `2.19` to `4.22` (`pred_C12=+121.7%`); `QL4`'s exponential gate clusters near-binarily (`[0.84, 0.98]` vs `[1.49, 10.0]`); 6/18 `dns_ql_db` runs have `pb=-85%..-408%`; and `QL5` `Qe_es` LOO-CV jumps `17.06%→77.97%` (`-71%..-83%` holdout errors) from single low-$\hat{\beta}$ point `C_MTM_hb0.5`.
- **Still open:** Deriving and validating a unified, first-principles, mode-specific quasilinear closure (including $\delta B_\parallel$, kinetic $\sigma_\parallel(\omega/\nu_{ei})$, zonal-field regulation, and $E\times B$-shear coupling to subdominant MTMs) across **multiple independent nonlinear gyrokinetic benchmarks** spanning core KBMs, JET/DIII-D pedestals, and spherical-tokamak MTMs (MAST-U, NSTX, STEP).

---

## 6. Reproduction Command & Files

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python3 submission/PC-003147/verify_linear_and_ideal.py   # ~5 s: conservation, power balance, linear vs RK4
python3 submission/PC-003147/analyze_closures.py          # ~2 s: Najlaoui 2025 LOO-CV (uses data/najlaoui2025_extracted.json)
python3 submission/PC-003147/run_experiments.py           # ~24 min on 2 cores: 56-run suite (checkpoints to data/)
python3 submission/PC-003147/run_kbm_hyb_supp.py          # ~11 min on 2 cores: 25-run KBM2/HYB2 supplement
python3 submission/PC-003147/run_mtm_conv.py              # ~3.5 min on 2 cores: 4-run MTM convergence finisher
python3 submission/PC-003147/evaluate_dns_closures.py     # ~2 s: summary JSON & closure LOO-CV
python3 submission/PC-003147/make_figures.py              # ~3 s: figures/fig1..fig3*.png
```

Figures: `figures/fig1_najlaoui_closure.png`, `figures/fig2_dns_turnoffs_shear.png`, `figures/fig3_convergence_and_rmr.png`.  
Data: `data/najlaoui2025_extracted.json`, `data/najlaoui_closure_results.json`, `data/verification_checks.json`, `data/dns_experiments.json`, `data/dns_analysis_summary.json`.

---

## 7. References (Strictly Opened Sources Only)

- **Full PDF opened:** Najlaoui, Camenen, Bourdelle, Loarte (2025), *Verifying turbulence model reduction in high $\beta$ tokamak plasmas*, PPCF 67, 045016, `10.1088/1361-6587/adbc1d`, [HAL hal-05226098v1](https://hal.science/hal-05226098v1).
- **Full HTML opened:** Giacomin et al. (2025), *A quasi-linear model of electromagnetic turbulent transport and its application to flux-driven transport predictions for STEP*, JPP 91, E16, [arXiv:2404.17453v2](https://arxiv.org/abs/2404.17453).
- **Full HTML opened:** Zhang, Adkins, Barnes, Dudkovskaia, Hardman, Ivanov, Kennedy, Schekochihin (2026), *Zonal-flow generation and saturation of electromagnetic ion-scale turbulence in tokamaks*, [arXiv:2607.11789v2](https://arxiv.org/abs/2607.11789) (revised 8 Dec 2026).
- **Full HTML opened:** Sar, De Pascuale, Dudding, Staebler (2026), *A machine learning framework for developing quasilinear saturation rules for tokamak turbulent transport*, [arXiv:2604.00462v2](https://arxiv.org/abs/2604.00462) (revised 1 Dec 2026).
- **Full HTML opened:** Patel et al. (2026), [arXiv:2609.13451v1](https://arxiv.org/abs/2609.13451); Kennedy et al. (2026), [arXiv:2611.00218v1](https://arxiv.org/abs/2611.00218).
- **Abstract opened only:** Sun, Ivanov, Ball, Brunner, Patel (2026), *Destabilization of temperature-gradient-driven plasma turbulence by equilibrium $\vec{E}\times\vec{B}$ flow shear*, [arXiv:2607.11784v2](https://arxiv.org/abs/2607.11784).
- **Metadata/abstract only (full PDF NOT opened):** Hamed, Hatch, Pueschel, Jitsuk (2025), PoP 32, 092303 (`10.1063/5.0274287`; OSTI 2997739 XML read; TU/e PDF returned HTML challenge and was skipped). Zenodo API metadata checked for `8170749`, `7638832`, `7706684`, `24787984`, `24984992`.
- *Classical textbook closure:* Standard 8-moment Grad / Braginskii $Z=1$ parallel friction coefficients (`0.51`, `0.71`, `3.16`); original historical papers were not reopened in this session.
