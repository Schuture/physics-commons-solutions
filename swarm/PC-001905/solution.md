# PC-001905: Zero-Bulk-Fit Atomistic-to-Elastoplastic Parameter Derivation Across Preparations and Potentials

**Verdict:** `partial` (constructive zero-bulk-fit pipeline in 2D athermal quasistatic simple shear across multiple preparations, including swap-equilibrated ultrastable glasses, and across two distinct pair potentials; large frozen-matrix overprediction, residual steady-state bias under buffered boundaries, empirical buffer compliance ratios, unstable buffered probing of attractive 2D-BLJ, tensorial multi-slip renewal, and 3D/finite-$T$/finite-$\dot\gamma$ extensions remain open).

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

**What is shown here (and its limits).** We implement a fully reproducible, single-threaded C++17 pipeline (`sim_glass.cpp` + `epm.cpp`) with **zero numerical parameter fitted to macroscopic stress–strain curves, peak/steady-state stresses, or separate $T_{\mathrm{MCT}}$ liquid configurations**:
1. **Consecutive post-event local re-probing ($n = 1, 2, \dots, 6$)** inside patches of the *as-quenched* configuration directly extracts (i) initial stress $\mathbf{s}_{ij}^0$, multi-angle yield surface $x_{ij}(\phi_a)$, and local shear modulus $\mu_{ij}$; (ii) the empirical conditional plastic eigenstrain moment $P(\mathbf{m} \mid \tau_c)$ using the 2D clamped-inclusion identity $m = A_p \Delta\tilde\tau / (2\mu_{\mathrm{eff}})$; and (iii) the **local rejuvenation and memory trajectory** $P(\tau_c^{(n)})$ with **no bulk shear input**.
2. **Elimination of the upper-tail rejection ratchet:** replacing rejection sampling ($\tau_c^{\mathrm{new}} > s_{\mathrm{cur}}$) with unconditional event-indexed threshold assignment $\tau_c^{\mathrm{new}} = \max(\tau_c^{(k+1)}, s_{\mathrm{cur}} + 10^{-4})$ prevents an artificial ratchet to $\max(\tau_c)$, cutting ultrastable `2D-POLY` $T_p=0.065$ FM NRMSE by $2.1\times$ (`2.692 -> 1.261`) and preserving a substantial stress overshoot (`0.070` vs AQS `0.162`, compared with `0.010–0.016` for stationary/fixed/oracle renewals).
3. **Frozen-matrix (FM) ensemble performance and honest baseline comparison ($n = 12$ `N = 1600` samples across 5 preparation groups and two pair potentials):** across preparation averages (`poly_025/012/0065` with $n=3$ each, `blj_070` with $n=1$, `blj_037` with $n=2$), the zero-fit FM EPM (`scalar_seq_mem`) outperforms the sample-matched bulk-sheared steady-state FM oracle (measured on all 12 `N = 1600` samples across all 5 preparation groups: `3+3+3+1+2`, plus both `N = 3600` size-check samples) on every group (`nrmse_ss = 1.443/1.042/1.261/1.263/1.150` vs `2.328/1.701/2.357/1.348/1.350`, and on 12/12 individual samples; margin is smallest on `blj_070`, where local hardening causes `scalar_fixed_init` to outperform both), but still overpredicts peak stress by `+48%` to `+123%` and steady-state stress by `+112%` to `+157%`. Moreover, per-sample cross-sample correlations across the 12 samples are **not** evidence of predictive skill beyond whole-box linear elasticity: the EPM's initial elastic slope is simply the input whole-box $G_0$ (`max|pred G_eff - G0| = 8.9e-10`), $G_0$ alone matches or exceeds the FM EPM's 12-sample Pearson correlations (`r = 0.976` vs `0.957` for $\sigma_{\mathrm{peak}}$, `0.965` vs `0.953` for $\sigma_{\mathrm{ss}}$, `0.519` vs `0.393` for overshoot), and within the nine `2D-POLY` samples steady-state correlation drops to `r = 0.455` (vs `0.638` for $G_0$).
4. **Separated effects of buffered boundaries vs. stress-drop rule on `2D-POLY` (seed 1 across all three preparations):** keeping the **same core stress-drop rule** (`drop_src=core`) used for FM, replacing rigid FM clamping (peak error `+48%` to `+96%`, steady-state error `+99%` to `+199%`, NRMSE `0.992–1.720`) with a buffered matrix at empirically fixed dimensionless stiffness ratios cuts NRMSE by `2.57–3.31×` for soft matrix (`SM`, $k_{\mathrm{soft}} = 0.10\,G_0$, peak error `-2%` to `+15%`, steady-state `+32%` to `+74%`) and `1.31–1.98×` for thawed matrix (`TM`, $h_{\mathrm{thaw}} = 0.01\,G_0$, peak error `+5%` to `+35%`, steady-state `+68%` to `+97%`). Additionally changing the stress-drop rule to the full core+buffer domain (`drop_src=all`, $m_{\mathrm{all}} = A_{\mathrm{all}}\Delta\tilde\tau_{\mathrm{all}}/(2G_0)$) further reduces NRMSE (`3.96–6.28×` vs FM for SM, `1.93–2.91×` for TM) and steady-state overprediction (`+4%` to `+45%` for SM, `+44%` to `+68%` for TM), while shifting peak-stress errors to `-13%` to `-8%` (SM, mild underprediction) and `-0.4%` to `+18%` (TM, hitting the exact brittle peak strain $\gamma_{\mathrm{pk}} = 0.075$ on `poly_0065_s1`).

---

## 2. Models & Exact Continuum Elasticity

### 2.1 Two Distinct 2D Glass Models
1. **Model A (`2D-POLY`):** 2D polydisperse non-additive $r^{-12}$ soft-sphere glass ($\rho = 1.0$, $P(\sigma) \propto \sigma^{-3}$ on $[0.725, 1.6111]$, $\langle\sigma\rangle = 1$, $\mathrm{CV} = 0.2293$, $\sigma_{ij} = \frac{\sigma_i+\sigma_j}{2}(1 - 0.2|\sigma_i-\sigma_j|)$, $C^2$-smoothed cutoff $x_c = 1.25$ with $c_0 = -1.924145348608$, $c_2 = 2.11106232532992$, $c_4 = -0.591097451092378$). Equilibrated by hybrid Metropolis + diameter-swap MC ($p_{\mathrm{swap}} = 0.2$, `seed = 1, 2, 3`):
   - $T_p = 0.25$ (fast quench, 1500 sweeps): $U_{\mathrm{IS}}/N = 0.203$, $G_0 = 4.838 \pm 0.499$ (`5.182, 5.067, 4.265`), $K_0 = 28.049$ ($n=3$).
   - $T_p = 0.12$ (intermediate / near MCT, 3000 sweeps): $U_{\mathrm{IS}}/N = 0.180$, $G_0 = 5.052 \pm 0.818$ (`5.693, 5.331, 4.131`), $K_0 = 26.426$ ($n=3$).
   - $T_p = 0.065$ (ultrastable swap glass, 6000 sweeps): $U_{\mathrm{IS}}/N = 0.156$, $G_0 = 6.676 \pm 0.666$ (`7.127, 6.990, 5.911`, **$+38\%$ stiffening despite lower pressure**), $K_0 = 24.982$ ($n=3$).
2. **Model B (`2D-BLJ`):** 2D binary Lennard-Jones glass with attractive tail (Lançon–Billard–Chaudhari / Barbot / Castellanos stoichiometry $N_L : N_S = (1+\sqrt{5}) : 4$, $\rho = 1.02$, $\sigma_{SL} = 1$, $\sigma_{LL} = 2\sin(\pi/5)$, $\sigma_{SS} = 2\sin(\pi/10)$, $\epsilon_{SL}=1$, $\epsilon_{LL}=\epsilon_{SS}=0.5$, exact $C^2$ quartic continuation on $[2.0, 2.5]\sigma_{ij}$: $E_0=-0.02899169921875$, $C_0=-0.03253173828125$, $C_1=-0.181640625$, $C_2=0.6181640625$, $C_3=-0.29296875$, $C_4=-0.43359375$). Equilibrated by BAOAB Langevin MD ($\Delta t = 0.005$):
   - $T_p = 0.70$ ($t = 50$, `seed = 1`): $U_{\mathrm{IS}}/N = -2.243$, $G_0 = 11.660$, $K_0 = 44.523$ ($n=1$).
   - $T_p = 0.37$ ($t = 150$, cooled from $T_{\mathrm{start}}=0.70$, `seed = 1, 2`): $U_{\mathrm{IS}}/N = -2.272$, $G_0 = 11.900 \pm 0.682$ (`12.383, 11.418`), $K_0 = 45.306$ ($n=2$).

All minimizations use L-BFGS ($m=10$ periodic, $m=8$ patch) with Verlet neighbor lists and FIRE 2.0 fallback; Lees-Edwards PBC for bulk AQS ($\Delta\gamma = 5\times 10^{-4}$ to $\gamma_{\max} = 0.35$ for all twelve $N=1600$ samples; $\Delta\gamma = 10^{-3}$ to $\gamma_{\max} = 0.30$ for the two $N=3600$ size checks).

### 2.2 Exact 2D Periodic Deviatoric Eshelby Propagator & Clamped-Inclusion Moment
For 2D deviatoric stress $\mathbf{s} = ((\sigma_{xx}-\sigma_{yy})/2, \sigma_{xy})$ and eigenstrain $\mathbf{e}^p = ((\varepsilon_{xx}^p-\varepsilon_{yy}^p)/2, \varepsilon_{xy}^p)$, mechanical equilibrium $\partial_j \sigma_{ij} = 0$ yields in Fourier space ($\mu^* = \mu K/(\mu+K) = \mu/(1+\mu/K)$):
$$\hat{\mathbf{s}}(\mathbf{k}) = -2\mu^* (\mathbf{n}_k \otimes \mathbf{n}_k)\,\hat{\mathbf{e}}^p(\mathbf{k}) \quad (\mathbf{k}\neq \mathbf{0}), \qquad \hat{\mathbf{s}}(\mathbf{0}) = -2\mu\,\hat{\mathbf{e}}^p(\mathbf{0}),$$
where $\mathbf{n}_k = ((k_x^2-k_y^2)/k^2, 2k_xk_y/k^2)$ (with lattice finite-difference wavevectors $k_j = \sin(\pi m_j/M)$ as default `fd` to suppress Nyquist even–odd ringing; `cont` ablated separately).

For a plastic event of eigenstrain moment $\mathbf{m} = \int \mathbf{e}^p\,dA$ inside a patch of area $A_p$ surrounded by a rigidly clamped outer boundary ($\mathbf{u}=\mathbf{0}$ on $\partial\Omega$), the area-average total strain vanishes identically, giving
$$\int_\Omega \Delta\mathbf{s}\,dA = -2\mu_{\mathrm{eff}}\,\mathbf{m} \quad\Longrightarrow\quad \mathbf{e}^p_{\mathrm{cell}} = \frac{\mathbf{m}}{A_c} = -\frac{A_p\,\Delta\tilde{\mathbf{s}}}{2\mu_{\mathrm{eff}}\,A_c},$$
distinct from the compliant Eshelby self-drop $-\mu^*\mathbf{e}^p$ by the factor $2(1+\mu/K) \approx 2.35\text{–}2.53$. We match $A_p = \pi R_{\mathrm{in}}^2 = w^2 = A_c$ ($R_{\mathrm{in}} = w/\sqrt{\pi}$, non-overlapping tiling). In buffered SM ($U_{\mathrm{SM}} = \frac{k_{\mathrm{soft}}}{2}\sum_{k\in\mathrm{buf}}|\mathbf{r}_k-\mathbf{r}_k^{\mathrm{aff}}|^2$) and TM ($U_{\mathrm{NA}} = h_{\mathrm{thaw}}\sum_{k\in\mathrm{buf}} D_{\min}^2(k)$, exact envelope-theorem gradient $\partial D_{\min}^2(k)/\partial\mathbf{d}_{nk} = 2(\mathbf{d}_{nk} - \mathbf{A}_k\mathbf{D}_{nk})$) probes, we evaluate **both** `drop_src=core` (the same clamped-core formula above, isolating the buffered boundary effect) and `drop_src=all` (integrating over the full core+buffer area $A_{\mathrm{all}} = \pi R_{\mathrm{buf}}^2$ with bulk $G_0$, $m_{\mathrm{all}} = A_{\mathrm{all}}\Delta\tilde\tau_{\mathrm{all}}/(2G_0)$).

### 2.3 Code Verification (Selftests)
- `sim_glass selftest` (0 compiler warnings under `g++ -O3 -std=c++17 -Wall -Wextra`):
  - Cell-list vs brute-force across Lees-Edwards $\gamma \in \{0, 0.37, 0.85, -0.62\}$: `relU` $\le 4.5\times 10^{-15}$, `max|df|` $\le 1.1\times 10^{-12}$.
  - Neighbor-pair swap $\Delta E_{\mathrm{loc}}$ vs total $\Delta U$: `1.78e-14`.
  - Analytic force vs FD: `1.42e-8` (POLY), `2.27e-7` (BLJ). Virial $\sigma_{xy}$ vs $dU/(A\,d\gamma)$: `7.30e-11` (POLY), `1.32e-9` (BLJ).
  - TM $D_{\min}^2$ analytic force vs FD: `8.73e-9` (POLY), `2.87e-8` (BLJ).
  - Periodic minimization: `fmax = 9.28e-11` (POLY), `7.38e-11` (BLJ). Patch TM minimization: `fmax = 8.32e-10` (POLY), `9.77e-10` (BLJ).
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
| `poly_012_s1` | `0.0320` | `0.549` | `0.549` | `90.8` | `0.762` | `0.566` | `-0.0804` | `-0.1318` | `-0.1037` |
| `poly_0065_s1` | `0.0385` | `0.650` | `0.768` | `122.2` | `0.633` | `0.705` | `-0.0618` | `-0.1855` | `-0.1803` |
| `blj_037_s1` | `0.0060` | `0.436` | `0.440` | `82.9` | `0.649` | `0.715` | `-0.0900` | `-0.2201` | `-0.1915` |

Across both repulsive `2D-POLY` and attractive `2D-BLJ`, the first plastic event is predominantly simple shear ($\phi = 83^\circ\text{–}122^\circ$), its $3\times 3$ integrated core stress drop matches the Eshelby core prediction within `79%–97%`, and the Eshelby propagator correlates with the atomistic stress redistribution field at Pearson $r = 0.633\text{–}0.762$ (`fd`) and $0.566\text{–}0.715$ (`spread_fd`).

### 3.2 Direct Local Rejuvenation & Memory Without Bulk Shear (`FM`, $R_{\mathrm{in}} \approx 5.6$, 16 patches/sample $\times$ 6 events)
Mean total patch yield stress $\langle\tau_c^{(n)}\rangle$ across consecutive local shear events $n = 1 \to 6$ inside the *as-quenched* configurations (zero bulk shear), compared against the sample-matched diagnostic bulk-sheared steady-state oracle (`or_*`, `n=1` of each sample's bulk-sheared steady-state configuration at $\gamma = 0.35$, covering all 12 `N = 1600` samples across all 5 groups):

| Prep | $n$ ($n_{\mathrm{or}}$) | $n=1$ | $n=2$ | $n=3$ | $n=4$ | $n=5$ | $n=6$ | $\mathrm{corr}(\tau_c^{(n-1)},\tau_c^{(n)})$ | $\langle\Delta\tau_c\rangle$/ev | Bulk-SS oracle $\langle\tau_c\rangle$ |
|---|---|---|---|---|---|---|---|---|---|---|
| `poly_025` | 3 (3) | `0.479±0.119` | `0.434` | `0.378` | `0.343` | `0.349` | `0.324` | `+0.637` | `-0.0311` | `0.549` |
| `poly_012` | 3 (3) | `0.531±0.126` | `0.460` | `0.384` | `0.375` | `0.319` | `0.282` | `+0.612` | `-0.0498` | `0.528` |
| `poly_0065` | 3 (3) | `0.642±0.103` | `0.527` | `0.455` | `0.410` | `0.354` | `0.311` | `+0.709` | `-0.0661` | `0.600` |
| `blj_070` | 1 (1) | `0.686±0.285` | `0.877` | `0.830` | `0.941` | `1.312` | `1.226` | `+0.563` | `+0.1200` | `1.037` |
| `blj_037` | 2 (2) | `1.021±0.305` | `1.014` | `1.015` | `0.966` | `0.845` | `0.651` | `+0.553` | `+0.0001` | `1.168` |

Three observations follow directly from the as-quenched probes:
1. All three `2D-POLY` preparations start separated by $+34\%$ (`0.479` vs `0.642`) and converge **inside the initial patch alone** to `0.28–0.32` by $n=6$, with ultrastable `0.065` softening $2.1\times$ faster (`-0.0661` vs `-0.0311`/event) and exhibiting strong threshold memory (`r = 0.61–0.71`). At larger $R_{\mathrm{in}} = 11.28$ (`M=2`, seed 1), all three soften monotonically (`poly_025_s1`: `0.331 -> 0.253`; `poly_012_s1`: `0.418 -> 0.326`; `poly_0065_s1`: `0.546 -> 0.347`).
2. In `2D-BLJ`, poorly annealed `blj_070` locally hardens (`0.686 -> 1.226`, `+0.120`/event) whereas better annealed `blj_037` softens by $n=5\text{–}6$ (`1.021 -> 0.651`).
3. **Diagnostic finding on FM bias:** even the *true bulk-sheared steady-state* oracle (sample-matched across all 12 `N = 1600` samples) gives $\langle\tau_c^{\mathrm{FM}}\rangle = 0.528\text{–}0.600$ on `2D-POLY` (`3.0–3.6×` above AQS $\sigma_{\mathrm{ss}} = 0.153\text{–}0.177$), `1.037` on `blj_070` (`2.67×` above AQS `0.388`), and `1.168` on `blj_037` (`2.62×` above AQS `0.445`), showing that the large FM overprediction is driven primarily by rigid-boundary clamping rather than failure of local re-probing.

---

## 4. Zero-Fit Bulk Predictions: FM Ensemble, Baselines, Buffered Error Separation, and Ablations

### 4.1 FM($R_{\mathrm{in}} \approx 5.6$, $M=4$, non-overlapping $A_p = A_c$) Zero-Fit Ensemble & $G_0$ Baselines
Primary model: `scalar_seq_mem` (no-ratchet, `cond` drop, `drop_src=core`, `fd` Eshelby, `hom` $G_0$, `eps_scale=1.0`, 30 EPM realizations, $\gamma_{\max} = 0.35$, steady-state window $\gamma \ge 0.20$).

| System | $n$ ($n_{\mathrm{or}}$) | AQS $G_{\mathrm{eff}}$ | AQS $\sigma_{\mathrm{pk}}@\gamma_{\mathrm{pk}}$ | AQS $\sigma_{\mathrm{ss}}$ | AQS os | EPM `nrmse` | `relG` | EPM $\sigma_{\mathrm{pk}}$ (err) | $\gamma_{\mathrm{pk}}$ | EPM $\sigma_{\mathrm{ss}}$ (err) | EPM os | Oracle `nrmse` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `poly_025` | 3 (3) | `4.517` | `0.182@0.350` | `0.153` | `0.029` | `1.443` | `+0.071` | `0.406 (+123%)` | `0.205` | `0.393 (+157%)` | `0.013` | `2.328` |
| `poly_012` | 3 (3) | `5.086` | `0.208@0.210` | `0.177` | `0.030` | `1.042` | `-0.007` | `0.404 (+94%)` | `0.115` | `0.376 (+112%)` | `0.027` | `1.701` |
| `poly_0065` | 3 (3) | `6.615` | `0.338@0.075` | `0.176` | `0.162` | `1.261` | `+0.009` | `0.501 (+48%)` | `0.085` | `0.430 (+144%)` | `0.070` | `2.357` |
| `blj_070` | 1 (1) | `7.829` | `0.516@0.130` | `0.388` | `0.128` | `1.263` | `+0.489` | `1.043 (+102%)` | `0.345` | `0.975 (+151%)` | `0.067` | `1.348` |
| `blj_037` | 2 (2) | `9.922` | `0.559@0.290` | `0.445` | `0.113` | `1.150` | `+0.199` | `1.027 (+84%)` | `0.345` | `1.007 (+126%)` | `0.020` | `1.350` |

- `scalar_seq_mem` beats the sample-matched `scalar_bulk_oracle` across all `5` `N = 1600` preparation groups (`12` of `12` samples: `3+3+3+1+2` oracle probes; also on `12/12` individual samples in `data/summary.json`, and on `2/2` `N = 3600` size-check samples in Section 5.2), and reproduces a pronounced brittle stress peak at $\gamma_{\mathrm{pk}} = 0.085$ (vs AQS `0.075`) with overshoot `0.070` (vs `0.010–0.016` without local rejuvenation), while still overpredicting peak stress by `+48%` to `+123%` and steady-state stress by `+112%` to `+157%`. On `blj_070` ($n=1$), the NRMSE margin over the oracle is modest (`1.263` vs `1.348`, peak `+102%` vs `+101%`, steady state `+151%` vs `+156%`), and `scalar_fixed_init` (`0.596`) outperforms both because poorly annealed `blj_070` locally hardens under FM re-probing.
- **Avalanche stress drops** (pooled across all samples in each group, mean / max): `poly_025` AQS `0.0190 / 0.119` vs EPM `0.0115 / 0.152`; `poly_012` `0.0182 / 0.125` vs `0.0102 / 0.160`; `poly_0065` `0.0324 / 0.173` vs `0.0131 / 0.298`; `blj_070` `0.0426 / 0.207` vs `0.0330 / 0.340`; `blj_037` `0.0462 / 0.230` vs `0.0396 / 0.322`.

**Qualification of per-sample cross-sample correlations vs. whole-box $G_0$ baseline:**
In the homogeneous-modulus EPM, the predicted initial elastic slope `G_eff` is identical to the input whole-box shear modulus $G_0$ (`max|pred G_eff - G0| = 8.9e-10` across all 12 samples), so `G_eff` is an input rather than a mesoscopic prediction. Furthermore, comparing sample-by-sample FM EPM predictions against a trivial baseline that correlates AQS observables with whole-box $G_0$ alone shows that cross-sample correlations across the 12 samples are dominated by the scale jump between potentials and preparation stiffening, and **do not** demonstrate predictive skill beyond $G_0$:

| Subset | Metric | EPM Pearson $r$ | EPM Spearman $\rho$ | $G_0$-only Pearson $r$ | $G_0$-only Spearman $\rho$ |
|---|---|---|---|---|---|
| **All samples ($n=12$)** | $G_{\mathrm{eff}}$ *(input $G_0$)* | `+0.943` | `+0.979` | `+0.943` | `+0.979` |
| All samples ($n=12$) | $\sigma_{\mathrm{peak}}$ | `+0.957` | `+0.965` | `+0.976` | `+0.972` |
| All samples ($n=12$) | $\sigma_{\mathrm{ss}}$ | `+0.953` | `+0.804` | `+0.965` | `+0.818` |
| All samples ($n=12$) | Overshoot | `+0.393` | `+0.552` | `+0.519` | `+0.755` |
| **Within `2D-POLY` ($n=9$)** | $G_{\mathrm{eff}}$ *(input $G_0$)* | `+0.984` | `+0.967` | `+0.984` | `+0.967` |
| Within `2D-POLY` ($n=9$) | $\sigma_{\mathrm{peak}}$ | `+0.965` | `+0.933` | `+0.925` | `+0.950` |
| Within `2D-POLY` ($n=9$) | $\sigma_{\mathrm{ss}}$ | `+0.455` | `+0.583` | `+0.638` | `+0.583` |
| Within `2D-POLY` ($n=9$) | Overshoot | `+0.427` | `+0.550` | `+0.880` | `+0.783` |
| **Within `2D-BLJ` ($n=3$)** | $G_{\mathrm{eff}}$ *(input $G_0$)* | `+0.806` | `+0.500` | `+0.806` | `+0.500` |
| Within `2D-BLJ` ($n=3$) | $\sigma_{\mathrm{peak}}$ | `-0.197` | `+0.500` | `+0.930` | `+0.500` |
| Within `2D-BLJ` ($n=3$) | $\sigma_{\mathrm{ss}}$ | `-0.506` | `-0.500` | `+0.915` | `+0.500` |
| Within `2D-BLJ` ($n=3$) | Overshoot | `+0.850` | `+1.000` | `+0.989` | `+1.000` |

Accordingly, we do **not** use cross-sample correlations as supporting evidence of EPM predictive power; the quantitative assessment rests on absolute curve errors (NRMSE, $\sigma_{\mathrm{peak}}$, $\gamma_{\mathrm{peak}}$, $\sigma_{\mathrm{ss}}$, overshoot) and controlled ablations.

### 4.2 Buffered Boundaries (SM, $k_{\mathrm{soft}} = 0.10\,G_0$; TM, $h_{\mathrm{thaw}} = 0.01\,G_0$): Separating Boundary Effect (`core`) vs. Stress-Drop Rule (`all`)
Single dimensionless buffer rule applied identically across all three `2D-POLY` seed-1 preparations ($R_{\mathrm{in}} = 5.6419, R_{\mathrm{buf}} = 9.5$; **no per-glass tuning**; exact stiffness values computed from each sample's measured $G_0$):
- `poly_025_s1` ($G_0 = 5.1820$): $k_{\mathrm{soft}} = 0.518204$, $h_{\mathrm{thaw}} = 0.051820$.
- `poly_012_s1` ($G_0 = 5.6934$): $k_{\mathrm{soft}} = 0.569339$, $h_{\mathrm{thaw}} = 0.056934$ (plus stiffness check $h_{\mathrm{thaw}} = 0.04\,G_0 = 0.227736$).
- `poly_0065_s1` ($G_0 = 7.1267$): $k_{\mathrm{soft}} = 0.712668$, $h_{\mathrm{thaw}} = 0.071267$.

Both `drop_src=core` (the same clamped-core dipole rule used for FM, isolating the effect of relaxing the boundary) and `drop_src=all` (the full core+buffer dipole rule $m_{\mathrm{all}} = A_{\mathrm{all}}\Delta\tilde\tau_{\mathrm{all}}/(2G_0)$) are reported side by side:

| Sample (AQS ref) | Matrix (`drop_src`) | Stiffness | $\langle\mu_{\mathrm{loc}}\rangle$ | $\langle x_1\rangle$ | $f_{\mathrm{in}}$ | `nrmse` | $\sigma_{\mathrm{pk}}$ (err) | $\gamma_{\mathrm{pk}}$ | $\sigma_{\mathrm{ss}}$ (err) | os |
|---|---|---|---|---|---|---|---|---|---|---|
| `poly_025_s1` (`0.229@0.350, sss=0.177`) | FM (`core`) | — | `7.05` | `0.420` | `1.00` | `1.341` | `0.450 (+96.2%)` | `0.350` | `0.426 (+141.3%)` | `0.023` |
| `poly_025_s1` | SM `0.10G0` (`core`) | `k=0.5182` | `5.91` | `0.233` | `0.88` | `0.405` | `0.263 (+14.6%)` | `0.075` | `0.233 (+31.8%)` | `0.030` |
| `poly_025_s1` | SM `0.10G0` (`all`) | `k=0.5182` | `5.91` | `0.233` | `0.88` | `0.214` | `0.211 (-8.0%)` | `0.080` | `0.183 (+3.7%)` | `0.028` |
| `poly_025_s1` | TM `0.01G0` (`core`) | `h=0.0518` | `6.12` | `0.268` | `1.00` | `0.676` | `0.310 (+35.3%)` | `0.175` | `0.297 (+68.3%)` | `0.013` |
| `poly_025_s1` | TM `0.01G0` (`all`) | `h=0.0518` | `6.12` | `0.268` | `1.00` | `0.461` | `0.270 (+17.6%)` | `0.270` | `0.254 (+43.7%)` | `0.016` |
| `poly_012_s1` (`0.287@0.210, sss=0.195`) | FM (`core`) | — | `6.98` | `0.494` | `1.00` | `0.992` | `0.452 (+57.7%)` | `0.090` | `0.389 (+99.1%)` | `0.063` |
| `poly_012_s1` | SM `0.10G0` (`core`) | `k=0.5693` | `6.03` | `0.302` | `1.00` | `0.377` | `0.292 (+1.7%)` | `0.065` | `0.262 (+34.1%)` | `0.030` |
| `poly_012_s1` | SM `0.10G0` (`all`) | `k=0.5693` | `6.03` | `0.302` | `1.00` | `0.195` | `0.250 (-12.9%)` | `0.085` | `0.204 (+4.3%)` | `0.046` |
| `poly_012_s1` | TM `0.01G0` (`core`) | `h=0.0569` | `6.23` | `0.338` | `1.00` | `0.756` | `0.372 (+29.8%)` | `0.250` | `0.357 (+82.5%)` | `0.016` |
| `poly_012_s1` | TM `0.01G0` (`all`) | `h=0.0569` | `6.23` | `0.338` | `1.00` | `0.514` | `0.310 (+7.9%)` | `0.265` | `0.298 (+52.2%)` | `0.012` |
| `poly_012_s1` | TM `0.04G0` (`core`) | `h=0.2277` | `6.67` | `0.399` | `1.00` | `0.739` | `0.385 (+34.4%)` | `0.075` | `0.339 (+73.4%)` | `0.047` |
| `poly_012_s1` | TM `0.04G0` (`all`) | `h=0.2277` | `6.67` | `0.399` | `1.00` | `0.609` | `0.368 (+28.2%)` | `0.075` | `0.306 (+56.5%)` | `0.062` |
| `poly_0065_s1` (`0.406@0.075, sss=0.187`) | FM (`core`) | — | `8.01` | `0.636` | `1.00` | `1.720` | `0.599 (+47.6%)` | `0.350` | `0.561 (+199.4%)` | `0.038` |
| `poly_0065_s1` | SM `0.10G0` (`core`) | `k=0.7127` | `7.49` | `0.461` | `0.81` | `0.670` | `0.396 (-2.4%)` | `0.065` | `0.326 (+73.9%)` | `0.070` |
| `poly_0065_s1` | SM `0.10G0` (`all`) | `k=0.7127` | `7.49` | `0.461` | `0.81` | `0.435` | `0.368 (-9.3%)` | `0.060` | `0.272 (+45.1%)` | `0.096` |
| `poly_0065_s1` | TM `0.01G0` (`core`) | `h=0.0713` | `7.62` | `0.482` | `1.00` | `0.867` | `0.428 (+5.5%)` | `0.070` | `0.368 (+96.5%)` | `0.060` |
| `poly_0065_s1` | TM `0.01G0` (`all`) | `h=0.0713` | `7.62` | `0.482` | `1.00` | `0.650` | `0.404 (-0.4%)` | `0.075` | `0.315 (+68.2%)` | `0.089` |

**Summary of the two distinct contributions (ranges across the 3 `2D-POLY` seed-1 preparations):**

| Configuration | Boundary | Stress-drop rule | Peak-stress error | Steady-state error | NRMSE (reduction vs FM) |
|---|---|---|---|---|---|
| FM | Rigid (`R_in=5.64`) | `core` | `+48%` to `+96%` | `+99%` to `+199%` | `0.992–1.720` (`1.00×`) |
| SM `0.10*G0` | Soft buffer | `core` *(boundary only)* | **`-2%` to `+15%`** | **`+32%` to `+74%`** | `0.377–0.670` (`2.57–3.31×`) |
| SM `0.10*G0` | Soft buffer | `all` *(boundary + drop rule)* | **`-13%` to `-8%`** | **`+4%` to `+45%`** | `0.195–0.435` (`3.96–6.28×`) |
| TM `0.01*G0` | Thawed buffer | `core` *(boundary only)* | **`+5%` to `+35%`** | **`+68%` to `+97%`** | `0.676–0.867` (`1.31–1.98×`) |
| TM `0.01*G0` | Thawed buffer | `all` *(boundary + drop rule)* | **`-0.4%` to `+18%`** | **`+44%` to `+68%`** | `0.461–0.650` (`1.93–2.91×`) |

Physically, the buffered boundary alone (`drop_src=core`) accounts for the majority of the peak-stress correction (lowering $\langle\mu_{\mathrm{loc}}\rangle$ and $\langle x_1\rangle$ by relaxing rigid clamping while keeping `81%–100%` of initial events centered inside $R_{\mathrm{in}}$). Because part of the event's elastic relaxation spills into the compliant buffer, `drop_src=core` still underestimates the plastic dipole moment $m$ and leaves `+32%..+74%` (SM) and `+68%..+97%` (TM) steady-state overprediction. Switching to the full-domain moment `drop_src=all` captures this buffer relaxation and cuts steady-state error further by ~25–30 percentage points, while pulling SM peak stresses slightly below AQS (`-8%` to `-13%`) and bringing TM peak stresses to `-0.4%` to `+18%`.

**Attractive-potential (`2D-BLJ`) buffered-probe note:** Attempting the same dimensionless `k_soft = 0.10*G0` soft-matrix tether on attractive `2D-BLJ` (`blj_070_s1`, `R_in = 5.586, R_buf = 9.5`) produced runaway buffer displacements (`r_evt > 10^5`) under L-BFGS minimization, and thawed-matrix probing of `blj_037_s1` was not completed. Buffered probing is therefore validated only on repulsive `2D-POLY` (`n=1` sample per preparation); stable buffered probing of attractive Lennard-Jones solids remains open.

### 4.3 Full 16-Variant Ablation (`poly_0065` ultrastable brittle, $n=3$, FM $R_{\mathrm{in}}=5.64$)

| Variant | `nrmse` | $\sigma_{\mathrm{pk}}$ (err) | $\gamma_{\mathrm{pk}}$ | $\sigma_{\mathrm{ss}}$ (err) | os (`ref=0.162`) | Key lesson |
|---|---|---|---|---|---|---|
| `baseline_seq_mem_nr` | `1.261` | `0.501 (+48%)` | `0.085` | `0.430 (+144%)` | `0.070` | Zero-fit FM baseline |
| `modulus_het` | `1.224` | `0.503 (+49%)` | `0.075` | `0.422 (+139%)` | `0.082` | Heterogeneous $\mu_{ij}$ slightly improves fit (`relG=+0.130` from $\mu_{\mathrm{loc}}$ stiffening) |
| `init_shuffled` | `1.234` | `0.512 (+51%)` | `0.085` | `0.425 (+141%)` | `0.087` | Spatial correlation of $x_{ij}$ is secondary in 16-cell lattice |
| `drop_indep` | `1.239` | `0.496 (+47%)` | `0.090` | `0.423 (+140%)` | `0.073` | Marginal vs conditional $P(m\mid\tau_c)$ similar here |
| `drop_const` | `1.251` | `0.494 (+46%)` | `0.085` | `0.427 (+142%)` | `0.067` | Constant $\langle m\rangle$ nearly identical |
| `esh_cont` | `1.282` | `0.500 (+48%)` | `0.085` | `0.434 (+147%)` | `0.065` | `fd` marginally better than `cont` |
| `kernel_meanfield` | `1.420` | `0.533 (+58%)` | `0.105` | `0.442 (+151%)` | `0.092` | Eshelby beats mean-field (`+13%` NRMSE) |
| `modulus_evolving` | `1.432` | `0.504 (+49%)` | `0.105` | `0.470 (+167%)` | `0.033` | Noisy post-event $\mu_{\mathrm{after}}$ hurts |
| `renewal_seq_stat` | `1.629` | `0.529 (+56%)` | `0.340` | `0.513 (+192%)` | `0.016` | Loses local rejuvenation & overshoot |
| `renewal_markov` | `1.630` | `0.591 (+75%)` | `0.350` | `0.535 (+204%)` | `0.056` | Additive $\Delta\tau_c$ walk drifts upward |
| `renewal_fixed_init` | `2.115` | `0.628 (+86%)` | `0.300` | `0.618 (+251%)` | `0.010` | No rejuvenation kills overshoot |
| `renew_residual` | `2.242` | `0.738 (+118%)` | `0.320` | `0.682 (+288%)` | `0.055` | Double-counts FM over-drop |
| `oracle_bulk_ss` | `2.357` | `0.700 (+107%)` | `0.330` | `0.685 (+289%)` | `0.015` | FM-clamped bulk-SS oracle ($n_{\mathrm{or}}=3$) fails overshoot |
| `with_ratchet` | `2.692` | `0.801 (+137%)` | `0.345` | `0.778 (+342%)` | `0.023` | Upper-tail rejection ratchet ruins prediction |
| `mode_tensor` | `3.766` | `1.347 (+298%)` | `0.350` | `1.072 (+509%)` | `0.275` | 12-angle isotropic rejection biases upward tail |
| `renewal_none` | `6.336` | `2.228 (+558%)` | `0.350` | `1.727 (+881%)` | `0.501` | Static thresholds diverge |

The dominant physical ingredients are **(1) removing the rejection-sampling ratchet (`-1.43` NRMSE)**, **(2) event-indexed local rejuvenation (`seq_mem`, `-0.85` NRMSE vs `fixed_init`)**, **(3) buffered SM/TM matrix vs rigid FM (`-0.62` to `-1.05` NRMSE for SM `core` and `-0.24` to `-0.85` for TM `core`; `-0.80` to `-1.29` for SM `all` and `-0.48` to `-1.07` for TM `all` on seed 1)**, and **(4) Eshelby vs mean-field (`-0.16` NRMSE)**.

---

## 5. Convergence Tables ($w$, $L$, $\Delta\gamma$, and Diagnostic `eps_scale`)

### 5.1 Coarse-Graining Block Size $w$ Convergence (`FM`, exact non-overlapping $A_p = A_c = w^2$, seed 1)
| System | $M$ | $w$ | $R_{\mathrm{in}}$ | $\mu_{\mathrm{loc}}/G_0$ | $\langle x_1\rangle$ | $m_{2}(n=1)$ | `nrmse` | $\sigma_{\mathrm{pk}}$ (err) | $\sigma_{\mathrm{ss}}$ (err) |
|---|---|---|---|---|---|---|---|---|---|
| `poly_025_s1` | 8 | 5.00 | 2.82 | `1.60` | `0.640` | `0.268` | `2.227` | `0.661 (+189%)` | `0.637 (+261%)` |
| `poly_025_s1` | 4 | 10.00 | 5.64 | `1.36` | `0.420` | `0.745` | `1.318` | `0.443 (+93%)` | `0.421 (+138%)` |
| `poly_025_s1` | 2 | 20.00 | 11.28 | `1.20` | `0.217` | `1.344` | `0.804` | `0.335 (+46%)` | `0.325 (+84%)` |
| `poly_012_s1` | 8 | 5.00 | 2.82 | `1.45` | `0.728` | `0.270` | `1.976` | `0.661 (+130%)` | `0.643 (+229%)` |
| `poly_012_s1` | 4 | 10.00 | 5.64 | `1.23` | `0.494` | `0.872` | `0.988` | `0.452 (+57%)` | `0.387 (+98%)` |
| `poly_012_s1` | 2 | 20.00 | 11.28 | `1.10` | `0.381` | `2.171` | `0.801` | `0.377 (+31%)` | `0.363 (+86%)` |
| `poly_0065_s1` | 8 | 5.00 | 2.82 | `1.20` | `0.801` | `0.190` | `2.163` | `0.695 (+71%)` | `0.643 (+243%)` |
| `poly_0065_s1` | 4 | 10.00 | 5.64 | `1.12` | `0.636` | `0.736` | `1.778` | `0.590 (+45%)` | `0.569 (+204%)` |
| `poly_0065_s1` | 2 | 20.00 | 11.28 | `1.05` | `0.476` | `2.278` | `1.115` | `0.456 (+12%)` | `0.423 (+126%)` |
| `blj_070_s1` | 8 | 4.95 | 2.79 | `1.49` | `1.165` | `0.224` | `2.304` | `1.514 (+194%)` | `1.488 (+283%)` |
| `blj_070_s1` | 4 | 9.90 | 5.59 | `1.33` | `0.595` | `0.619` | `1.297` | `1.051 (+104%)` | `0.992 (+156%)` |
| `blj_070_s1` | 2 | 19.80 | 11.17 | `1.19` | `0.242` | `3.679` | `0.367` | `0.280 (-46%)` | `0.250 (-36%)` |
| `blj_037_s1` | 8 | 4.95 | 2.79 | `1.46` | `1.436` | `0.293` | `1.528` | `1.390 (+122%)` | `1.342 (+177%)` |
| `blj_037_s1` | 4 | 9.90 | 5.59 | `1.28` | `0.872` | `1.033` | `0.966` | `0.996 (+59%)` | `0.966 (+99%)` |
| `blj_037_s1` | 2 | 19.80 | 11.17 | `1.12` | `0.310` | `4.207` | `0.247` | `0.411 (-34%)` | `0.351 (-28%)` |

This exhibits the two-sided $w$-scale trade-off: at $w \approx 5$ ($R \approx 2.8$), rigid clamping inflates $\mu_{\mathrm{loc}}/G_0$ to `1.20–1.60` and clips $m_2$ to `0.19–0.29`; at $w \approx 20$ ($R \approx 11.2$), multi-STZ extreme-value selection drops $\langle x_1\rangle$ below the bulk peak in `2D-BLJ` (`-34%` to `-46%`). At $w \approx 10$ ($R \approx 5.6$), buffered SM/TM mitigates rigid clamping without losing single-cell spatial resolution.

### 5.2 System-Size $L$ Convergence (fixed $w = 10.0$, $R_{\mathrm{in}} = 5.6419$)
- **Atomistic $L=60$ ($N=3600, M=6$)** vs `L=40` ($N=1600, M=4$):
  - `poly_012` (`L=60` AQS: $\sigma_{\mathrm{pk}}=0.261, \sigma_{\mathrm{ss}}=0.179$): `M=6 map` gives `0.464 / 0.374` (`nrmse=0.999`, vs `1.042` at `L=40`, and vs `1.830` for the matched `L=60` bulk-SS oracle with $\langle\tau_c\rangle=0.537$); pooled `M=12`: `0.455 / 0.368`, `M=24`: `0.446 / 0.375`.
  - `poly_0065` (`L=60` AQS: $\sigma_{\mathrm{pk}}=0.376, \sigma_{\mathrm{ss}}=0.170$): `M=6 map` gives `0.499 / 0.402` (`nrmse=1.184`, vs `1.261` at `L=40`, and vs `2.319` for the matched `L=60` bulk-SS oracle with $\langle\tau_c\rangle=0.620$); pooled `M=12`: `0.494 / 0.396`, `M=24`: `0.482 / 0.407`.
- **EPM thermodynamic-limit $M$-convergence** (pooled `s1–s3` probes, $L = 10M$ from `40` to `320`):
  - `poly_012`: `M=4` `0.437@0.101 / 0.369`; `M=8` `0.433@0.104 / 0.375`; `M=16` `0.435@0.102 / 0.377`; `M=32` `0.433@0.099 / 0.380` ($\le 3.2\%$ drift across $8\times L$).
  - `poly_0065`: `M=4` `0.508@0.082 / 0.428`; `M=8` `0.511@0.082 / 0.433`; `M=16` `0.501@0.081 / 0.438`; `M=32` `0.496@0.080 / 0.443` ($\le 3.5\%$ drift across $8\times L$).

### 5.3 Strain-Step $\Delta\gamma$ Convergence & Diagnostic `eps_scale` Check
- `poly_0065_s1` AQS (`dg = 0.0005` vs `0.001` on $\gamma \le 0.20$): `rel_G = -3.1e-7`, `rel_s_peak = -8.4e-7`, `d_g_peak = 0.0000`, `rel_s_ss = -0.147` (single-trajectory post-yield `nrmse = 0.271` from chaotic avalanche divergence after the brittle stress drop).
- **Diagnostic only (NOT zero-fit):** uniformly scaling FM `eps_scale` by `2.0–3.0` drops FM NRMSE from `1.048 -> 0.664` (`poly_012`), `1.243 -> 0.674` (`poly_0065`), and `1.156 -> 0.470` (`blj_037`), consistent with rigid clamping suppressing single-patch dipole relaxation $m$ and inflating $\tau_c$.

---

## 6. Limitations, Scope & What Remains Open

1. **Large FM overprediction & residual buffered steady-state bias:** frozen-matrix EPM overpredicts peak stress by `+48%..+123%` and steady-state stress by `+112%..+157%`, and per-sample cross-sample correlations do not exceed the whole-box $G_0$ baseline. Even with buffered boundaries on `2D-POLY` seed 1, steady-state stress remains overpredicted by `+32%..+74%` (`SM core`), `+4%..+45%` (`SM all`), `+68%..+97%` (`TM core`), and `+44%..+68%` (`TM all`).
2. **Buffer parameters $(k_{\mathrm{soft}}/G_0, h_{\mathrm{thaw}}/G_0) = (0.10, 0.01)$ and `drop_src` choice:** fixed identically across the three `2D-POLY` seed-1 preparations (no per-glass tuning), but chosen empirically rather than derived from an exact Green's-function flexible boundary condition (Sinclair et al. 1978); furthermore, switching `drop_src` from `core` to `all` shifts SM peak stress from `-2%..+15%` to slight underprediction (`-13%..-8%`), and `k_soft = 0.10*G0` destabilized attractive `2D-BLJ` buffer atoms (`r_evt > 10^5`).
3. **Sample size & attractive-potential buffered probing:** buffered SM/TM probes were run on one sample per `2D-POLY` preparation (`n=3` total) and remain open for attractive `2D-BLJ` solids.
4. **Tensorial multi-slip renewal:** `mode=tensor` with 12-angle isotropic rejection suffers strong upper-tail bias (`nrmse = 1.651–3.766`); unbiased directional post-event renewal remains open.
5. **Scope:** 2D athermal quasistatic simple shear only ($N=1600, 3600$; $n=1\text{–}3$ independent configs per prep). Extensions to 3D, finite temperature, finite strain rate, cyclic/Bauschinger loading, and dilatancy/Mohr–Coulomb pressure coupling remain open. Note AQS force-residual maxima: `poly` $\le 1.0\times 10^{-5}$, `blj_037` $5.7\times 10^{-4}$, `blj_070_s1` $8.6\times 10^{-2}$ (one unconverged step).

---

## 7. Reproducibility & Files

All reported numbers, tables, baselines, and error separations are generated directly by the code and scripts in this folder (no external paths):
- `sim_glass.cpp`: single-threaded C++17 glass preparation (swap-MC / Langevin MD), bulk AQS, FM/SM/TM local probing + consecutive post-event re-probing, and single-event kernel extractor.
- `epm.cpp`: single-threaded C++17 2D periodic lattice EPM (FFT Eshelby `fd`/`cont`, mean-field, `scalar`/`tensor`, `hom`/`het`/`evolving`, zero-fit `seq_mem`/`markov`/`seq_stat` renewals, no-ratchet).
- `analyze.py` & `run_epm_suite.py`: summary metrics, $G_0$-only baselines, within-potential correlations, buffered `core`/`all` error separation, ablations, convergence sweeps, and JSON/CSV generator.
- `data/raw/`: complete set of generated configurations (`.cfg`, including all 12 `N=1600` and 2 `N=3600` steady-state `_ss.cfg` snapshots), AQS curves (`aqs_*.dat`, `dr_*.dat`), FM/SM/TM/oracle probe files (`pr_*_{s,q}.dat`, `or_*_{s,q}.dat` covering all 12 `N=1600` samples across all 5 preparation groups plus both `N=3600` checks), and kernels (`kern_*.dat`) for all 12 `N=1600` samples, $w$-convergence (`M=8, 2`), `dg`-check, and `L=60` (`N=3600`) checks (151 files, 4.2 MB).
- `data/`: `summary.json`, averaged AQS curves `aqs_*_mean.csv`, FM EPM curves `epm_*.csv` (including `epm_*_scalar_bulk_oracle.csv` for all 5 preparation groups), and buffered SM/TM curves for both `core` and `all` stress-drop rules (`epm_poly_*_s1_{sm_01G,tm_001G}_{core,all}.csv`) (32 CSVs total).
- `reproduce.sh`: portable end-to-end driver. Running `bash reproduce.sh` compiles both binaries, runs both selftests, and regenerates `data/summary.json` and all 32 CSVs from `data/raw/` in ~2 minutes. Running `bash reproduce.sh --from-scratch` regenerates all 151 raw configurations, AQS curves, FM/SM/TM probes (computing exact $k_{\mathrm{soft}} = 0.10\,G_0$, $h_{\mathrm{thaw}} = 0.01\,G_0$, and $0.04\,G_0$ from each sample's measured $G_0$), all 14 steady-state oracle probes (`12` at `N=1600` plus `2` at `N=3600`), kernels, and convergence runs from scratch via `sim_glass`.
- `README.md`: concise summary of the revised results, baselines, oracle coverage, error separation, and limitations matching `solution.md` and `data/summary.json`.

## 8. References
1. D. F. Castellanos, S. Roux, S. Patinet, *Acta Materialia* 241, 118405 (2022), doi:10.1016/j.actamat.2022.118405.
2. D. Fernández Castellanos, S. Roux, S. Patinet, *C. R. Physique* 22(S3), 135–162 (2021), doi:10.5802/crphys.48.
3. B. Tyukodi, A. Barbot, R. García-García, M. Lerbinger, S. Patinet, D. Vandembroucq, *C. R. Physique* 24(S1), 113–131 (2023/2024), doi:10.5802/crphys.156.
4. S. Fajardo, P. Desmarchelier, S. Patinet, M. L. Falk, arXiv:2603.16905v1 (Mar 2026).
5. J. Rottler, C. Ruscher, P. Sollich, *J. Chem. Phys.* (2023), arXiv:2307.07866v1.
6. B. Xu, Z. Wu, J. Lu, M. D. Shields, C. H. Rycroft, F. Bamer, M. L. Falk, arXiv:2410.00760v1 (Oct 2024).
7. M. Jannesari Ghomsheh, A. Roy, D. L. Koch, S. Hormozi, *J. Fluid Mech.* 1027, A32 (2026).
8. L. Berthier, G. Biroli, M. L. Manning, F. Zamponi, *Nat. Rev. Phys.* 7, 313–330 (2025).
9. D. Richard et al., *Phys. Rev. Mater.* 4, 113609 (2020).
