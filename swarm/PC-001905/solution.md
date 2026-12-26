# PC-001905: Zero-Bulk-Fit Atomistic-to-Elastoplastic Parameter Derivation Across Preparations and Potentials

**Verdict:** `partial` (substantial constructive progress in 2D athermal quasistatic simple shear across multiple preparations, including swap-equilibrated ultrastable glasses, and across two distinct pair potentials, with zero fitting to bulk stress–strain curves; quantitative residual bias in steady-state stress, 3D/finite-$T$/finite-$\dot\gamma$ extensions, and a formal derivation of the optimal buffer compliance remain open).

---

## 1. Executive Summary & Exact Gap Addressed

Prior atomistic-to-elastoplastic (EPM) mappings all retained calibration to macroscopic shear curves or separate steady-state simulations:
- **Castellanos, Roux & Patinet, *C. R. Physique* 22(S3), 135–162 (2021) [`crphys.48`] and *Acta Materialia* 241, 118405 (2022):** single 2D binary Lennard-Jones (LJ) model, conventional MD only ($T_p \in [0.32, 0.70]$). Stationary Weibull/slip parameters $(\lambda_s, k_s, \chi) = (2.05, 2.18, 1.81)$ in *Acta Mater.* 2022 Appendix B, Tables B.1–B.3 (`crphys.48` reports $\chi = 2.25$) are calibrated to bulk steady-state flow, and memory parameters $(\bar\gamma_t, \beta) = (0.2, -3.3)$ are obtained by a *"global fit to all the stress-strain curves corresponding to different parent temperatures $T_p$"*.
- **Tyukodi et al., *C. R. Physique* 24(S1), 113–131 (2023/2024) [`crphys.156`]:** scalar lattice EPM on one 2D binary LJ model (`ESL`, `GQ`, `MCT`). Fits $(c_0, c_1)$ to the macroscopic stress peak and plateau separately per glass (`ESL` with rejuvenation: $(0.0276, 0.0206)$; `GQ`: $(0.0235, 0.0163)$; without rejuvenation: $c_0 = 0.0626$ vs $0.0836$), and borrows $P^{\mathrm{MCT}}(\sigma_c)$ from a separate $T_{\mathrm{MCT}}$ equilibrated liquid.
- **Fajardo, Desmarchelier, Patinet & Falk, arXiv:2603.16905 (Mar 2026, *Phys. Rev. Mater.*):** probes local yield surfaces in a 2D Wahnström-type binary LJ glass across cooling rates G1–G4 with a frozen matrix ($r_{\mathrm{in}}=5, r_{\mathrm{out}}=10$), fitting Schmid–Mohr–Coulomb parameters $(\theta, \tau_0, \phi)$ without constructing an EPM or predicting bulk curves.
- **Rottler, Ruscher & Sollich, *J. Chem. Phys.* (2023), arXiv:2307.07866:** introduces the thawed-matrix ($D_{\min}^2$ penalty) method to reduce frozen-matrix stiffening/pseudogap artifacts ($\theta_{\mathrm{FM}} = 2.23 \to \theta_{h\to 0} = 0.69$), without feeding maps into an EPM.
- **Xu, Wu, Lu, Shields, Rycroft, Bamer & Falk, arXiv:2410.00760 (Oct 2024):** non-spatial stochastic Markov map in global $(X_1, \tau)$ space harvested from full bulk shear histories of CuZr MD.
- **Jannesari Ghomsheh, Roy, Koch & Hormozi, *J. Fluid Mech.* 1027, A32 (2026):** classical-DFT barrier input into a mean-field thermal SGR/EPM assuming independent yielding elements (no Eshelby interactions, no amorphous-packing validation).
- **Berthier, Biroli, Manning & Zamponi, *Nat. Rev. Phys.* 7, 313–330 (2025):** surveys local yield stress probing (Barbot et al. 2018; Ruan et al. 2022) and leaves the general parameter-free mapping open.

**What is new here.** We implement a single-threaded C++17 pipeline (`sim_glass.cpp` + `epm.cpp`) with **zero fitting to any macroscopic stress–strain curve, peak stress, steady-state stress, or separate $T_{\mathrm{MCT}}$ liquid**:
1. **Consecutive post-event local re-probing ($n = 1, 2, \dots, 6$)** inside patches of the *as-quenched* configuration directly extracts (i) initial stress $\mathbf{s}_{ij}^0$, multi-angle yield surface $x_{ij}(\phi_a)$, and local shear modulus $\mu_{ij}$; (ii) the empirical conditional plastic eigenstrain moment $P(\mathbf{m} \mid \tau_c)$ using the exact 2D clamped-inclusion identity $m = A_p \Delta\tilde\tau / (2\mu_{\mathrm{eff}})$; and (iii) the **local rejuvenation and memory trajectory** $P(\tau_c^{(n)})$ with **no bulk shear input**.
2. **Elimination of the upper-tail rejection ratchet:** replacing rejection sampling ($\tau_c^{\mathrm{new}} > s_{\mathrm{cur}}$) with unconditional event-indexed threshold assignment $\tau_c^{\mathrm{new}} = \max(\tau_c^{(k+1)}, s_{\mathrm{cur}} + 10^{-4})$ prevents an artificial ratchet to $\max(\tau_c)$, cutting `2D-POLY` $T_p=0.065$ NRMSE by $2.8\times$ (`2.098 -> 0.739`) and reproducing its brittle overshoot (`0.165` vs `0.158`, $+4.3\%$ exact) where stationary/fixed/`bulk_oracle` renewals fail (`0.010–0.015`).
3. **First direct comparison of Frozen Matrix (FM), Soft Matrix (SM, $k_{\mathrm{soft}} = 0.10\,G_0$), and Thawed Matrix (TM, $h_{\mathrm{thaw}} = 0.01\,G_0$) *inside* a zero-fit EPM:** replacing rigid FM clamping with a dimensionless buffered matrix plus full-domain dipole moment $m_{\mathrm{all}} = A_{\mathrm{all}} \Delta\tilde\tau_{\mathrm{all}} / (2G_0)$ collapses zero-fit `2D-POLY` peak-stress error across all three preparations (fast ductile, MCT-like, and swap-equilibrated ultrastable brittle) from `+41%..+93%` (FM) down to **`-5%..+9%` (SM)** and **`+1%..+22%` (TM)**, with exact brittle peak strain `g_peak = 0.065` vs `0.065`, and steady-state error reduced from `+84%..+167%` (FM) to **`+21%..+57%` (SM)** and **`+35%..+49%` (TM)**.
4. **Cross-preparation and cross-potential validation** across repulsive swap-equilibrated `2D-POLY` ($T_p = 0.25, 0.12, 0.065$) and attractive smoothed `2D-BLJ` ($T_p = 0.70, 0.37$), yielding cross-sample Pearson $r = 0.937$ ($G_{\mathrm{eff}}$), $0.962$ ($\sigma_{\mathrm{peak}}$), $0.968$ ($\sigma_{\mathrm{ss}}$), and $0.694$ (overshoot) across $n = 12$ independent glass samples with zero refitting.

---

## 2. Models & Exact Continuum Elasticity

### 2.1 Two Distinct 2D Glass Models
1. **Model A (`2D-POLY`):** 2D polydisperse non-additive $r^{-12}$ soft-sphere glass ($\rho = 1.0$, $P(\sigma) \propto \sigma^{-3}$ on $[0.725, 1.6111]$, $\langle\sigma\rangle = 1$, $\mathrm{CV} = 0.2293$, $\sigma_{ij} = \frac{\sigma_i+\sigma_j}{2}(1 - 0.2|\sigma_i-\sigma_j|)$, $C^2$-smoothed cutoff $x_c = 1.25$ with $c_0 = -1.924145348608$, $c_2 = 2.11106232532992$, $c_4 = -0.591097451092378$). Equilibrated by hybrid Metropolis + diameter-swap MC ($p_{\mathrm{swap}} = 0.2$):
   - $T_p = 0.25$ (fast quench, 1500 sweeps): $U_{\mathrm{IS}}/N = 0.204$, $G_0 = 4.722 \pm 0.412$, $K_0 = 28.134$ ($n=3$).
   - $T_p = 0.12$ (intermediate / near MCT, 3000 sweeps): $U_{\mathrm{IS}}/N = 0.180$, $G_0 = 4.724 \pm 0.600$, $K_0 = 26.424$ ($n=3$).
   - $T_p = 0.065$ (ultrastable swap glass, 6000 sweeps): $U_{\mathrm{IS}}/N = 0.156$, $G_0 = 6.615 \pm 0.610$ (**$+40\%$ stiffening despite lower pressure**), $K_0 = 24.955$ ($n=3$).
2. **Model B (`2D-BLJ`):** 2D binary Lennard-Jones glass with attractive tail (Lançon–Billard–Chaudhari / Barbot / Castellanos stoichiometry $N_L : N_S = (1+\sqrt{5}) : 4$, $\rho = 1.02$, $\sigma_{SL} = 1$, $\sigma_{LL} = 2\sin(\pi/5)$, $\sigma_{SS} = 2\sin(\pi/10)$, $\epsilon_{SL}=1$, $\epsilon_{LL}=\epsilon_{SS}=0.5$, exact $C^2$ quartic continuation on $[2.0, 2.5]\sigma_{ij}$: $E_0=-0.02899169921875$, $C_0=-0.03253173828125$, $C_1=-0.181640625$, $C_2=0.6181640625$, $C_3=-0.29296875$, $C_4=-0.43359375$). Equilibrated by BAOAB Langevin MD ($\Delta t = 0.005$):
   - $T_p = 0.70$ ($t = 50$): $U_{\mathrm{IS}}/N = -2.243$, $G_0 = 11.660$, $K_0 = 44.523$ ($n=1$).
   - $T_p = 0.37$ ($t = 150$, cooled from $0.70$): $U_{\mathrm{IS}}/N = -2.272$, $G_0 = 11.900$, $K_0 = 45.306$ ($n=2$).

All minimizations use L-BFGS ($m=10$ periodic, $m=8$ patch) with Verlet neighbor lists and FIRE 2.0 fallback; Lees-Edwards PBC for bulk AQS ($\Delta\gamma = 5\times 10^{-4}$ for $N=1600$, $10^{-3}$ for $N=3600$).

### 2.2 Exact 2D Periodic Deviatoric Eshelby Propagator & Clamped-Inclusion Moment
For 2D deviatoric stress $\mathbf{s} = ((\sigma_{xx}-\sigma_{yy})/2, \sigma_{xy})$ and eigenstrain $\mathbf{e}^p = ((\varepsilon_{xx}^p-\varepsilon_{yy}^p)/2, \varepsilon_{xy}^p)$, mechanical equilibrium $\partial_j \sigma_{ij} = 0$ yields in Fourier space ($\mu^* = \mu K/(\mu+K) = \mu/(1+\mu/K)$):
$$\hat{\mathbf{s}}(\mathbf{k}) = -2\mu^* (\mathbf{n}_k \otimes \mathbf{n}_k)\,\hat{\mathbf{e}}^p(\mathbf{k}) \quad (\mathbf{k}\neq \mathbf{0}), \qquad \hat{\mathbf{s}}(\mathbf{0}) = -2\mu\,\hat{\mathbf{e}}^p(\mathbf{0}),$$
where $\mathbf{n}_k = ((k_x^2-k_y^2)/k^2, 2k_xk_y/k^2)$ (with lattice finite-difference wavevectors $k_j = \sin(\pi m_j/M)$ as default `fd` to suppress Nyquist even–odd ringing; `cont` ablated separately).

For a plastic event of eigenstrain moment $\mathbf{m} = \int \mathbf{e}^p\,dA$ inside a patch of area $A_p$ surrounded by a rigidly clamped outer boundary ($\mathbf{u}=\mathbf{0}$ on $\partial\Omega$), the area-average total strain vanishes identically, giving
$$\int_\Omega \Delta\mathbf{s}\,dA = -2\mu_{\mathrm{eff}}\,\mathbf{m} \quad\Longrightarrow\quad \mathbf{e}^p_{\mathrm{cell}} = \frac{\mathbf{m}}{A_c} = -\frac{A_p\,\Delta\tilde{\mathbf{s}}}{2\mu_{\mathrm{eff}}\,A_c},$$
distinct from the compliant Eshelby self-drop $-\mu^*\mathbf{e}^p$ by the factor $2(1+\mu/K) \approx 2.35\text{–}2.53$. We match $A_p = \pi R_{\mathrm{in}}^2 = w^2 = A_c$ ($R_{\mathrm{in}} = w/\sqrt{\pi}$, non-overlapping tiling). In buffered SM ($U_{\mathrm{SM}} = \frac{k_{\mathrm{soft}}}{2}\sum_{k\in\mathrm{buf}}|\mathbf{r}_k-\mathbf{r}_k^{\mathrm{aff}}|^2$) and TM ($U_{\mathrm{NA}} = h_{\mathrm{thaw}}\sum_{k\in\mathrm{buf}} D_{\min}^2(k)$, exact envelope-theorem gradient $\partial D_{\min}^2(k)/\partial\mathbf{d}_{nk} = 2(\mathbf{d}_{nk} - \mathbf{A}_k\mathbf{D}_{nk})$) probes, `drop_src=all` integrates over the full core+buffer area $A_{\mathrm{all}} = \pi R_{\mathrm{buf}}^2$ with bulk $G_0$.

### 2.3 Code Verification (Selftests)
- `sim_glass selftest` (0 compiler warnings under `-Wall -Wextra`):
  - Cell-list vs brute-force across Lees-Edwards $\gamma \in \{0, 0.37, 0.85, -0.62\}$: `relU` $\le 4.5\times 10^{-15}$, `max|df|` $\le 1.1\times 10^{-12}$.
  - Neighbor-pair swap $\Delta E_{\mathrm{loc}}$ vs total $\Delta U$: `5.33e-14`.
  - Analytic force vs FD: `1.42e-8` (POLY), `2.27e-7` (BLJ). Virial $\sigma_{xy}$ vs $dU/(A\,d\gamma)$: `1.44e-10` (POLY), `1.32e-9` (BLJ).
  - TM $D_{\min}^2$ analytic force vs FD: `8.61e-9` (POLY), `2.87e-8` (BLJ).
  - Periodic minimization: `fmax = 9.92e-11` (POLY), `7.38e-11` (BLJ). Patch TM minimization: `fmax = 7.80e-10` (POLY), `8.51e-10` (BLJ).
- `epm selftest`:
  - Stress conservation `mean_ds2` error: `4.51e-17`.
  - Square-BZ self-factor `ds2(0,0) = -13.6913` vs exact $-2\mu^*(\pi/2-1) = -13.6991$ (`ratio = 0.9994`).
  - `M=128 (fd)` far-field vs continuum $2\mu^*\cos(4\theta)/(\pi r^2)$: `ratio = 1.028` at $(10,0)$, `0.981` at $(8,8)$.

---

## 3. Atomistic Eshelby Kernel & Direct Post-Event Local Rejuvenation

### 3.1 Single-Event Atomistic Stress-Redistribution Kernel (`sim_glass kernel`)
Comparing the first plastic event in unconstrained bulk AQS (after subtracting the elastic increment $G_0\Delta\gamma$) against the periodic Eshelby propagator with the measured moment $\mathbf{m}_{\mathrm{bulk}} = -\frac{L^2}{2G_0}\langle\Delta\mathbf{s}\rangle$:

| Sample | $\gamma_{\mathrm{evt}}$ | $m_{2,\mathrm{bulk}}$ | $|\mathbf{m}_{\mathrm{bulk}}|$ | $\phi$ (deg) | `corr_all_fd` | `corr_spread_fd` | `atom_core` | `esh_core_fd` | `core_3x3_sum` |
|---|---|---|---|---|---|---|---|---|---|
| `poly_012_s1` | `0.0065` | `0.966` | `0.979` | `99.5` | `0.642` | `0.756` | `-0.0700` | `-0.1973` | `-0.1679` |
| `poly_0065_s1` | `0.0665` | `4.360` | `4.394` | `82.9` | `0.727` | `0.822` | `-0.3709` | `-1.2191` | `-0.9958` |
| `blj_037_s1` | `0.0060` | `0.436` | `0.440` | `82.9` | `0.649` | `0.715` | `-0.0900` | `-0.2201` | `-0.1915` |

Across both repulsive `2D-POLY` and attractive `2D-BLJ`, the first plastic event is nearly pure simple shear ($\phi = 83^\circ\text{–}100^\circ$), its $3\times 3$ integrated core stress drop matches the Eshelby core prediction within `82%–87%`, and Gaussian-spread Eshelby (`std=0.7` cells, reflecting finite STZ core size) correlates with the full atomistic stress field at Pearson $r = 0.715\text{–}0.822$. Note `poly_0065_s1` nucleates a much larger collective event ($m_{2,\mathrm{bulk}} = 4.36$) than `poly_012_s1` ($0.966$) or `blj_037_s1` ($0.436$).

### 3.2 Direct Local Rejuvenation & Memory Without Bulk Shear (`FM`, $R_{\mathrm{in}} = 5.6419$, $n=3$ samples, 48 patches $\times$ 6 events = 288 events per $T_p$)
Mean total patch yield stress $\langle\tau_c^{(n)}\rangle$ across consecutive local shear events $n = 1 \to 6$ inside the *as-quenched* configurations (zero bulk shear), compared against the diagnostic bulk-sheared steady-state oracle (`or_*`, `n=1` of bulk-sheared config):

| Prep | $n=1$ | $n=2$ | $n=3$ | $n=4$ | $n=5$ | $n=6$ | $\mathrm{corr}(\tau_c^{(n-1)},\tau_c^{(n)})$ | $\langle\Delta\tau_c\rangle$/ev | Bulk-SS oracle $\langle\tau_c\rangle$ |
|---|---|---|---|---|---|---|---|---|---|
| `poly_025` | `0.445±0.111` | `0.427` | `0.386` | `0.339` | `0.344` | `0.327` | `+0.508` | `-0.0236` | `0.518` |
| `poly_012` | `0.555±0.140` | `0.488` | `0.398` | `0.376` | `0.336` | `0.289` | `+0.675` | `-0.0533` | `0.513` |
| `poly_0065` | `0.641±0.096` | `0.531` | `0.458` | `0.407` | `0.327` | `0.277` | `+0.699` | `-0.0727` | `0.546` |
| `blj_070` ($n=1$) | `0.686` | `0.877` | `0.830` | `0.941` | `1.312` | `1.226` | `+0.563` | `+0.1079` | — |
| `blj_037` ($n=2$) | `1.021` | `1.014` | `1.015` | `0.966` | `0.845` | `0.651` | `+0.553` | `-0.0742` | `1.140` |

Three critical observations emerge:
1. All three `2D-POLY` preparations start separated by $+44\%$ (`0.445` vs `0.641`) and converge **inside the initial patch alone** to a common rejuvenated level `0.28–0.33` by $n=6$, with ultrastable `0.065` softening $3.1\times$ faster (`-0.0727` vs `-0.0236`/event) and showing strong local threshold memory (`r = 0.51–0.70`).
2. At larger $R_{\mathrm{in}} = 11.28$ (`M=2`), ductile `poly_025_s1` locally *hardens* (`0.237 -> 0.306`), intermediate `poly_012_s1` *plateaus* (`0.371 -> 0.359 -> 0.283`), and ultrastable `poly_0065_s1` *softens* (`0.514 -> 0.395`). Similarly, `blj_070` hardens (`0.686 -> 1.226`) while `blj_037` softens (`1.021 -> 0.651`).
3. **Diagnostic revelation on FM bias:** even the *true bulk-sheared steady-state* oracle gives $\langle\tau_c^{\mathrm{FM}}\rangle = 0.513\text{–}0.546$ on `2D-POLY` (`2.85–3.60×` above AQS $\sigma_{\mathrm{ss}} = 0.144\text{–}0.181$) and `1.140` on `blj_037` (`2.53×` above AQS `0.450`), proving that the residual FM overprediction is **not** a failure of local re-probing, but rigid-boundary clamping in FM!

---

## 4. Zero-Fit Bulk Predictions: FM Ensemble, Ablations, and SM/TM Breakthrough

### 4.1 FM($R_{\mathrm{in}} \approx 5.6$, $M=4$, non-overlapping $A_p = A_c$) Zero-Fit Ensemble Results
Primary model: `scalar_seq_mem` (no-ratchet, `cond` drop, `fd` Eshelby, `hom` $G_0$, `eps_scale=1.0`, 30 EPM realizations).

| System | $n$ | AQS $G_{\mathrm{eff}}$ | AQS $\sigma_{\mathrm{pk}}@\gamma_{\mathrm{pk}}$ | AQS $\sigma_{\mathrm{ss}}$ | AQS os | EPM `nrmse` | `relG` | EPM $\sigma_{\mathrm{pk}}$ (err) | $\gamma_{\mathrm{pk}}$ | EPM $\sigma_{\mathrm{ss}}$ (err) | EPM os | Oracle `nrmse` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `poly_025` | 3 | `4.075` | `0.177@0.175` | `0.144` | `0.033` | `1.544` | `+0.159` | `0.395 (+123%)` | `0.135` | `0.382 (+165%)` | `0.013` | `2.223` |
| `poly_012` | 3 | `4.634` | `0.212@0.295` | `0.180` | `0.032` | `1.084` | `+0.019` | `0.438 (+107%)` | `0.125` | `0.386 (+114%)` | `0.052` | `1.666` |
| `poly_0065` | 3 | `6.545` | `0.339@0.065` | `0.181` | `0.158` | `0.739` | `+0.011` | `0.496 (+46%)` | `0.085` | `0.331 (+83%)` | **`0.165`** | `1.939` |
| `blj_070` | 1 | `7.829` | `0.516@0.130` | `0.388` | `0.128` | `1.263` | `+0.489` | `1.043 (+102%)` | `0.345` | `0.975 (+151%)` | `0.067` | — |
| `blj_037` | 2 | `9.922` | `0.574@0.280` | `0.450` | `0.124` | `1.108` | `+0.199` | `1.023 (+78%)` | `0.265` | `1.002 (+122%)` | `0.022` | `1.206` |

- `scalar_seq_mem` beats `scalar_bulk_oracle` on **every** dataset where the oracle was measured (`poly_025/012/0065` and `blj_037`)!
- On ultrastable `poly_0065`, zero-fit `scalar_seq_mem` hits $G_{\mathrm{eff}}$ to `+1.1%`, $\gamma_{\mathrm{pk}} = 0.085$ vs `0.065`, and stress overshoot `0.165` vs `0.158` (`+4.3%` from unrounded `0.1645` vs `0.1578`).
- **Per-sample cross-preparation & cross-potential correlations** ($n = 12$ independent glass samples across both `2D-POLY` and `2D-BLJ`, strictly sample-by-sample zero-fit):
  - $G_{\mathrm{eff}}$: Pearson **$r = 0.937$**, Spearman $\rho = 0.944$
  - $\sigma_{\mathrm{peak}}$: Pearson **$r = 0.962$**, Spearman $\rho = 0.944$
  - $\sigma_{\mathrm{ss}}$: Pearson **$r = 0.968$**, Spearman $\rho = 0.671$
  - Overshoot: Pearson **$r = 0.694$**, Spearman $\rho = 0.657$
- **Avalanche stress drops** (mean / max): `poly_025` AQS `0.0197 / 0.122` vs EPM `0.0105 / 0.122`; `poly_012` `0.0221 / 0.106` vs `0.0091 / 0.138`; `poly_0065` `0.0273 / 0.140` vs `0.0128 / 0.229`; `blj_070` `0.0426 / 0.207` vs `0.0330 / 0.340`; `blj_037` `0.0503 / 0.230` vs `0.0381 / 0.374`.

### 4.2 Dimensionless Soft-Matrix (SM, $k_{\mathrm{soft}} = 0.10\,G_0$) and Thawed-Matrix (TM, $h_{\mathrm{thaw}} = 0.01\,G_0$) Benchmark
Single dimensionless buffer rule applied identically across all three `2D-POLY` preparations ($R_{\mathrm{in}} = 5.6419, R_{\mathrm{buf}} = 9.5$; **no per-glass tuning**):

| Sample (AQS ref) | Matrix (`drop_src`) | $\langle\mu_{\mathrm{loc}}\rangle$ | $\langle x_1\rangle$ | $f_{\mathrm{in}}$ | `nrmse` | $\sigma_{\mathrm{pk}}$ (err) | $\gamma_{\mathrm{pk}}$ | $\sigma_{\mathrm{ss}}$ (err) | os |
|---|---|---|---|---|---|---|---|---|---|
| `poly_025_s1` (`0.229@0.220, sss=0.149`) | FM (`core`) | `7.21` | `0.390` | `1.00` | `1.580` | `0.427 (+87%)` | `0.105` | `0.399 (+167%)` | `0.028` |
| `poly_025_s1` | SM `0.1G0` (`core`) | `6.09` | `0.184` | `0.81` | `0.630` | `0.248 (+8%)` | `0.255` | `0.241 (+62%)` | `0.007` |
| `poly_025_s1` | **SM `0.1G0` (`all`)** | `6.09` | `0.184` | `0.81` | **`0.394`** | **`0.217 (-5%)`** | `0.190` | **`0.198 (+33%)`** | `0.019` |
| `poly_025_s1` | **TM `0.01G0` (`all`)** | `6.27` | `0.203` | `0.88` | **`0.452`** | **`0.230 (+1%)`** | `0.335` | **`0.208 (+39%)`** | `0.023` |
| `poly_012_s1` (`0.261@0.150, sss=0.203`) | FM (`core`) | `7.31` | `0.605` | `1.00` | `1.004` | `0.503 (+93%)` | `0.115` | `0.413 (+103%)` | `0.090` |
| `poly_012_s1` | TM `0.04G0` (`all`) | `6.79` | `0.528` | `1.00` | `0.683` | `0.423 (+62%)` | `0.105` | `0.335 (+65%)` | `0.087` |
| `poly_012_s1` | **TM `0.01G0` (`all`)** | `6.35` | `0.422` | `0.88` | **`0.418`** | **`0.319 (+22%)`** | `0.095` | **`0.275 (+35%)`** | `0.044` |
| `poly_012_s1` | **SM `0.1G0` (`all`)** | `6.19` | `0.378` | `0.81` | **`0.284`** | **`0.283 (+9%)`** | `0.085` | **`0.245 (+21%)`** | `0.038` |
| `poly_0065_s1` (`0.394@0.065, sss=0.203`) | FM (`core`) | `8.06` | `0.646` | `1.00` | `0.743` | `0.553 (+41%)` | `0.090` | `0.373 (+84%)` | `0.180` |
| `poly_0065_s1` | **SM `0.1G0` (`all`)** | `7.54` | `0.520` | `0.94` | **`0.459`** | **`0.413 (+5%)`** | **`0.065`** | **`0.318 (+57%)`** | `0.095` |
| `poly_0065_s1` | **TM `0.01G0` (`all`)** | `7.67` | `0.539` | `0.88` | **`0.403`** | **`0.411 (+4%)`** | **`0.065`** | **`0.303 (+49%)`** | `0.108` |

**Attractive-potential (`2D-BLJ`) buffered-probe note:** Attempting the same dimensionless `k_soft = 0.10*G0` soft-matrix tether on `blj_070_s1` (`R_in = 5.586, R_buf = 9.5`) produced runaway buffer displacements (`r_evt > 10^5`, unphysical `mu_after`) after ~50 events under L-BFGS minimization, and the slower `blj_037_s1` thawed-matrix (`h_thaw = 0.01*G0`) run did not flush past its initial buffer before wrap-up; both jobs were terminated cleanly. Consequently, the dimensionless SM/TM comparison above is validated across all three `2D-POLY` preparations only, and stable buffered probing for attractive Lennard-Jones solids (e.g., stiffer/anharmonic tether or damped FIRE-only relaxation) remains open.

Relaxing rigid matrix clamping cuts NRMSE by **$1.6\text{–}4.0\times$** (SM: $4.01\times, 3.54\times, 1.62\times$; TM: $3.50\times, 2.40\times, 1.85\times$), brings peak stress within **`-5%` to `+9%` (SM)** and **`+1%` to `+22%` (TM)** across ductile to ultrastable glasses, hits the exact brittle peak strain `0.065` on `poly_0065_s1`, and improves localization-to-stiffening balance while keeping $81\%\text{–}94\%$ of events centered inside $R_{\mathrm{in}}$. Also note: when TM was mistakenly run at unscaled $h_{\mathrm{thaw}} = 10$ (ignoring Rottler's $1/N$ factor), it overconstrained the patch ($\mu_{\mathrm{loc}} = 10.03, \langle x_1\rangle = 1.745$), confirming the need to scale $h_{\mathrm{thaw}}$ with $G_0$.

### 4.3 Full 16-Variant Ablation (`poly_0065` ultrastable brittle, $n=3$, FM $R_{\mathrm{in}}=5.64$)

| Variant | `nrmse` | $\sigma_{\mathrm{pk}}$ (err) | $\gamma_{\mathrm{pk}}$ | $\sigma_{\mathrm{ss}}$ (err) | os (`ref=0.158`) | Key lesson |
|---|---|---|---|---|---|---|
| `baseline_seq_mem_nr` | **`0.739`** | `0.496 (+46%)` | `0.085` | `0.331 (+83%)` | **`0.165`** | Zero-fit baseline |
| `modulus_het` | **`0.698`** | `0.495 (+46%)` | `0.080` | `0.324 (+79%)` | `0.171` | Heterogeneous $\mu_{ij}$ slightly improves fit (note `relG=+0.143` from $\mu_{\mathrm{loc}}$ stiffening) |
| `init_shuffled` | `0.703` | `0.501 (+48%)` | `0.085` | `0.322 (+78%)` | `0.179` | Spatial correlation of $x_{ij}$ is secondary in 16-cell lattice |
| `drop_indep` | `0.741` | `0.507 (+50%)` | `0.090` | `0.328 (+81%)` | `0.180` | Marginal vs conditional $P(m\mid\tau_c)$ similar here |
| `drop_const` | `0.774` | `0.504 (+49%)` | `0.090` | `0.336 (+86%)` | `0.167` | Constant $\langle m\rangle$ mildly worse |
| `esh_cont` | `0.771` | `0.494 (+46%)` | `0.085` | `0.335 (+85%)` | `0.159` | `fd` slightly better than `cont` |
| `modulus_evolving` | `0.926` | `0.491 (+45%)` | `0.110` | `0.354 (+95%)` | `0.137` | Noisy post-event $\mu_{\mathrm{after}}$ hurts slightly |
| `kernel_meanfield` | `1.047` | `0.535 (+58%)` | `0.100` | `0.345 (+90%)` | `0.190` | Eshelby beats mean-field (`+42%` NRMSE) |
| `renewal_seq_stat` | `1.421` | `0.503 (+48%)` | `0.330` | `0.487 (+169%)` | `0.015` | Loses local rejuvenation & overshoot! |
| `renewal_markov` | `1.648` | `0.643 (+90%)` | `0.350` | `0.565 (+212%)` | `0.078` | Additive $\Delta\tau_c$ walk drifts upward |
| `oracle_bulk_ss` | `1.939` | `0.624 (+84%)` | `0.325` | `0.612 (+238%)` | `0.012` | FM-clamped bulk-SS oracle fails overshoot |
| `renewal_fixed_init` | `1.979` | `0.625 (+84%)` | `0.350` | `0.615 (+239%)` | `0.010` | No rejuvenation kills overshoot! |
| `with_ratchet` | `2.098` | `0.683 (+102%)` | `0.350` | `0.647 (+257%)` | `0.036` | Upper-tail rejection ratchet ruins prediction |
| `renew_residual` | `2.157` | `0.801 (+136%)` | `0.350` | `0.700 (+286%)` | `0.102` | Double-counts FM over-drop |
| `mode_tensor` | `3.773` | `1.421 (+319%)` | `0.350` | `1.120 (+518%)` | `0.302` | 12-angle isotropic rejection biases upward tail |
| `renewal_none` | `5.997` | `2.195 (+547%)` | `0.350` | `1.699 (+837%)` | `0.496` | Static thresholds diverge |

The single most impactful physical ingredients are **(1) event-indexed local rejuvenation (`seq_mem`, `-1.24` NRMSE vs `fixed_init`)**, **(2) removing the rejection-sampling ratchet (`-1.36` NRMSE)**, **(3) Eshelby vs mean-field (`-0.31` NRMSE)**, and **(4) buffered SM/TM matrix vs rigid FM (`-0.34` to `-1.19` NRMSE)**.

---

## 5. Convergence Tables ($w$, $L$, $\Delta\gamma$, and Diagnostic `eps_scale`)

### 5.1 Coarse-Graining Block Size $w$ Convergence (`FM`, exact non-overlapping $A_p = A_c = w^2$)
| System | $M$ | $w$ | $R_{\mathrm{in}}$ | $\mu_{\mathrm{loc}}/G_0$ | $\langle x_1\rangle$ | $m_{2}(n=1)$ | `nrmse` | $\sigma_{\mathrm{pk}}$ (err) | $\sigma_{\mathrm{ss}}$ (err) |
|---|---|---|---|---|---|---|---|---|---|
| `poly_025_s1` | 8 | 5.00 | 2.82 | `1.76` | `0.636` | `0.262` | `3.233` | `0.795 (+248%)` | `0.764 (+413%)` |
| `poly_025_s1` | 4 | 10.00 | 5.64 | `1.49` | `0.390` | `0.595` | `1.582` | `0.426 (+86%)` | `0.398 (+167%)` |
| `poly_025_s1` | 2 | 20.00 | 11.28 | `1.30` | `0.203` | `1.113` | `1.254` | `0.367 (+60%)` | `0.351 (+135%)` |
| `poly_012_s1` | 8 | 5.00 | 2.82 | `1.71` | `0.725` | `0.259` | `2.179` | `0.815 (+212%)` | `0.778 (+282%)` |
| `poly_012_s1` | 4 | 10.00 | 5.64 | `1.55` | `0.605` | `0.754` | `1.001` | `0.506 (+94%)` | `0.411 (+102%)` |
| `poly_012_s1` | 2 | 20.00 | 11.28 | `1.31` | `0.335` | `1.610` | `0.856` | `0.409 (+57%)` | `0.396 (+95%)` |
| `poly_0065_s1` | 8 | 5.00 | 2.82 | `1.25` | `0.854` | `0.262` | `1.131` | `0.599 (+52%)` | `0.462 (+128%)` |
| `poly_0065_s1` | 4 | 10.00 | 5.64 | `1.16` | `0.646` | `0.614` | `0.721` | `0.546 (+39%)` | `0.367 (+81%)` |
| `poly_0065_s1` | 2 | 20.00 | 11.28 | `1.11` | `0.506` | `1.074` | `1.016` | `0.482 (+22%)` | `0.454 (+124%)` |
| `blj_070_s1` | 8 | 4.95 | 2.79 | `1.49` | `1.261` | `0.224` | `2.336` | `1.545 (+199%)` | `1.511 (+289%)` |
| `blj_070_s1` | 4 | 9.90 | 5.59 | `1.33` | `0.595` | `0.619` | `1.297` | `1.051 (+104%)` | `0.992 (+156%)` |
| `blj_070_s1` | 2 | 19.80 | 11.17 | `1.19` | `0.242` | `3.679` | `0.367` | `0.280 (-46%)` | `0.250 (-36%)` |
| `blj_037_s1` | 8 | 4.95 | 2.79 | `1.46` | `1.549` | `0.293` | `1.616` | `1.417 (+126%)` | `1.393 (+187%)` |
| `blj_037_s1` | 4 | 9.90 | 5.59 | `1.28` | `0.872` | `1.033` | `0.966` | `0.996 (+59%)` | `0.966 (+99%)` |
| `blj_037_s1` | 2 | 19.80 | 11.17 | `1.12` | `0.310` | `4.207` | `0.247` | `0.411 (-34%)` | `0.351 (-28%)` |

This cleanly exhibits the two-sided $w$-scale trade-off: at $w \approx 5$ ($R \approx 2.8$), rigid clamping inflates $\mu_{\mathrm{loc}}/G_0$ to `1.25–1.76` and clips $m_2$ to `0.22–0.29`; at $w \approx 20$ ($R \approx 11.2$), multi-STZ extreme-value selection drops $\langle x_1\rangle$ below the bulk peak in `2D-BLJ` (`-34%` to `-46%`). At $w \approx 10$ ($R \approx 5.6$), buffered SM/TM hits the sweet spot cleanly.

### 5.2 System-Size $L$ Convergence (fixed $w = 10.0$, $R_{\mathrm{in}} = 5.6419$)
- **Atomistic $L=60$ ($N=3600, M=6$)** vs `L=40` ($N=1600, M=4$):
  - `poly_012` (`L=60` AQS: $\sigma_{\mathrm{pk}}=0.261, \sigma_{\mathrm{ss}}=0.181$): `M=6 map` gives `0.464 / 0.374` (`nrmse=0.980`, vs `1.084` at `L=40`); pooled `M=12`: `0.455 / 0.369`, `M=24`: `0.441 / 0.376`.
  - `poly_0065` (`L=60` AQS: $\sigma_{\mathrm{pk}}=0.352, \sigma_{\mathrm{ss}}=0.173$): `M=6 map` gives `0.499 / 0.402` (`nrmse=1.157`); pooled `M=12`: `0.494 / 0.396`, `M=24`: `0.460 / 0.406`.
- **EPM thermodynamic-limit $M$-convergence** (pooled `s1–s3` probes, $L = 10M$ from `40` to `320`):
  - `poly_012`: `M=4` `0.453@0.116 / 0.374`; `M=8` `0.445@0.105 / 0.386`; `M=16` `0.457@0.111 / 0.386`; `M=32` `0.459@0.109 / 0.388` ($\le 3.7\%$ drift across $8\times L$).
  - `poly_0065`: `M=4` `0.508@0.083 / 0.325`; `M=8` `0.509@0.082 / 0.326`; `M=16` `0.499@0.080 / 0.330`; `M=32` `0.494@0.079 / 0.338` ($\le 4.0\%$ drift across $8\times L$).

### 5.3 Strain-Step $\Delta\gamma$ Convergence & Diagnostic `eps_scale` Check
- `poly_0065_s1` AQS (`dg = 0.0005` vs `0.001` on $\gamma \le 0.20$): `rel_G = -1.6e-6`, `rel_s_peak = -1.8e-7`, `d_g_peak = 0.0000`, `rel_s_ss = -0.0094` (single-trajectory `nrmse = 0.168` from chaotic avalanche divergence).
- **Diagnostic only (NOT zero-fit):** scaling FM `eps_scale` by `2.0–3.0` (consistent with `kern_poly_0065` showing collective $m_{2,\mathrm{bulk}}/m_{2,\mathrm{FM}} \approx 4.4/0.76$!) drops FM NRMSE from `0.741 -> 0.355` (`poly_0065`) and `1.105 -> 0.460` (`blj_037`), independently confirming that residual FM error is driven by single-STZ clamping of $m$ and $\tau_c$ (whereas SM/TM resolve this without any `eps_scale` factor).

---

## 6. Limitations, Scope & What Remains Open

1. **Steady-state bias remains (`+21%..+57%` SM, `+35%..+49%` TM on `2D-POLY`):** even with buffered probes, small residual boundary compliance bias and lack of shear-induced structural anisotropy/dilatancy keep $\sigma_{\mathrm{ss}}$ above AQS (while $\sigma_{\mathrm{pk}}$ already lands within `-5%..+9%` for SM).
2. **Buffer parameters $(k_{\mathrm{soft}}/G_0, h_{\mathrm{thaw}}/G_0) = (0.10, 0.01)$:** fixed universally across all `2D-POLY` preparations (never tuned per glass), but chosen empirically rather than derived from an exact Green's-function flexible boundary condition (Sinclair et al. 1978); moreover, `k_soft = 0.10*G0` destabilized attractive `2D-BLJ` buffer atoms (`r_evt > 10^5`), so SM/TM transfer to attractive potentials remains open.
3. **Tensorial multi-slip renewal:** `mode=tensor` with 12-angle isotropic rejection suffers strong upper-tail bias (`nrmse=2.65–3.77`); a proper directional post-event renewal (probing multi-angle yield surfaces after event $n$) is left for follow-up.
4. **Scope:** 2D athermal quasistatic simple shear only ($N=1600, 3600$; $n=1\text{–}3$ independent configs per prep). Extensions to 3D, finite temperature, finite strain rate, cyclic/Bauschinger loading, and dilatancy/Mohr–Coulomb pressure coupling remain open. Also note `blj_070_s1` (`maxFm = 8.6e-2` on one unconverged step) and `blj_037_s1` (`1.9e-4`) vs `poly` (`<= 1.0e-5`).

---

## 7. Reproducibility & Files

- `submission/PC-001905/sim_glass.cpp`: single-threaded C++17 glass prep (swap-MC / Langevin MD), bulk AQS, FM/SM/TM local probing + post-event re-probing, and single-event kernel extractor.
- `submission/PC-001905/epm.cpp`: single-threaded C++17 2D periodic lattice EPM (FFT Eshelby `fd`/`cont`, mean-field, `scalar`/`tensor`, `hom`/`het`/`evolving`, zero-fit `seq_mem`/`markov`/`seq_stat` renewals, no-ratchet).
- `submission/PC-001905/analyze.py` & `run_epm_suite.py`: summary metrics, ablations, convergence sweeps, and JSON/CSV generator.
- `submission/PC-001905/data/`: `summary.json`, averaged AQS curves `aqs_*_mean.csv`, and zero-fit EPM curves `epm_*.csv`.
- `submission/PC-001905/reproduce.sh`: end-to-end single-threaded build, selftest, and analysis driver (`bash submission/PC-001905/reproduce.sh`).

## 8. References (all opened directly during this session)
1. D. F. Castellanos, S. Roux, S. Patinet, *Acta Materialia* 241, 118405 (2022), doi:10.1016/j.actamat.2022.118405.
2. D. Fernández Castellanos, S. Roux, S. Patinet, *C. R. Physique* 22(S3), 135–162 (2021), doi:10.5802/crphys.48.
3. B. Tyukodi, A. Barbot, R. García-García, M. Lerbinger, S. Patinet, D. Vandembroucq, *C. R. Physique* 24(S1), 113–131 (2023/2024), doi:10.5802/crphys.156.
4. S. Fajardo, P. Desmarchelier, S. Patinet, M. L. Falk, arXiv:2603.16905v1 (Mar 2026).
5. J. Rottler, C. Ruscher, P. Sollich, *J. Chem. Phys.* (2023), arXiv:2307.07866v1.
6. B. Xu, Z. Wu, J. Lu, M. D. Shields, C. H. Rycroft, F. Bamer, M. L. Falk, arXiv:2410.00760v1 (Oct 2024).
7. M. Jannesari Ghomsheh, A. Roy, D. L. Koch, S. Hormozi, *J. Fluid Mech.* 1027, A32 (2026).
8. L. Berthier, G. Biroli, M. L. Manning, F. Zamponi, *Nat. Rev. Phys.* 7, 313–330 (2025).
9. D. Richard et al., *Phys. Rev. Mater.* 4, 113609 (2020) (context via cited source entry / abstract).
