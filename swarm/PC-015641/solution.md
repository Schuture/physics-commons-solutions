# PC-015641: Removing the Condensation Barrier in 3D SU(2)-Higgs Lattice Bubble Sampling

## 1. Executive Summary

We construct, validate, and benchmark a **gauge-invariant, exact-detailed-balance Markov-chain expanded-ensemble sampler** ([su2higgs_v6.cpp](file://su2higgs_v6.cpp)) for sampling localized critical bubbles in the 3D SU(2)-Higgs lattice theory at large volume—up to **$60^3 = 216{,}000$ sites**, matching the coarsest production volume used at $x = 0.0152473$, $a g_3^2 = 0.5455087$ in Gould, Güyer & Rummukainen (`arXiv:2205.07238`, Table 1).

Across **26 completed single-core production runs** at the coexistence benchmark $\beta_G = 8.0$, $x_n = 0.018301$, $\beta_{H,c} = 0.3450806$, $\beta_R = 0.00027240$ (mapped to `2205.07238`'s $x = 0.0152473$ via `hep-lat/9510020` and `hep-lat/9709053`), comparing five algorithmic variants yields a clean, quantitatively verified hierarchy:

1. **Purely local 4-window Expanded-Ensemble MUCA (`EE-loc4`) achieves $O(V^0)$ sweeps and $O(V^1)$ wall time across $15.63\times$ in volume ($L = 24 \to 60$) for the `~26 e-fold` canonical bubble-entry ladder:** Using four fixed physical spherical shells ($r = [1.5,2.5] \to [2.8,3.8] \to [4.2,5.2] \to [5.5,6.8]$) built *once* on $L=20, 24$ and transferred directly to $L = 32, 40, 48, 60$ with **zero rebuild, zero retuning, and fixed `nswaps = 10`**, the ensemble round-trip time across the ladder (fixed-table biased partition ratio $\Delta\tilde{F}_{0\to 3} = -\ln(Z_3[W_3]/Z_0[W_0]) = 90.3 \pm 0.4$; true canonical entry barrier traversed at $L=24\text{–}60$: **`+26.0` to `+27.2 e-folds`**, while full-core $L=24$ bubbles sit at **`+93` to `+106 e-folds`**) stays flat:
   - $\tau_{\rm ERT} = 379.7\ (L=24),\ 409.8\ (L=32),\ 444.4\ (L=40),\ 555.6\ (L=48),\ 416.7\ (L=60)$ sweeps — weighted power-law fit **$\tau_{\rm ERT}(V) \propto V^{+0.088 \pm 0.052}$** sweeps (**$\tau_{\rm ERT}^{\rm wall}(V) \propto V^{+1.032 \pm 0.044}$** CPU wall seconds).
   - Adjacent swap acceptances remain $V$-independent across all five boxes: `0↔1`: $0.20\text{–}0.28$, `1↔2`: $0.13\text{–}0.30$, `2↔3`: $0.11\text{–}0.41$, with overall `acc_sw = 11.3%–14.2%` and `acc_sh = 39.0%–40.9%`.
   - For the fixed weight tables $W_0\text{–}W_3$, the biased partition ratios $\Delta\tilde{F}_{i\to i+1} = -(\eta_{i+1}-\eta_i)-\ln(v_{i+1}/v_i) = -\ln(Z_{i+1}[W_{i+1}]/Z_i[W_i])$ remain $V$-invariant across all 8 `EE-loc4` runs ($L = 24 \to 60$): $\Delta\tilde{F}_{0\to 1} = 35.85 \pm 0.16$ ($35.52$ at $L=60$ due to a $0.73\sigma$, $\sim 23\%$ bulk-tail clip disclosed in Sec. 6), $\Delta\tilde{F}_{1\to 2} = 11.83 \pm 0.09$, $\Delta\tilde{F}_{2\to 3} = 42.63 \pm 0.36$, total **$\Delta\tilde{F}_{0\to 3} = 90.31 \pm 0.36$**. The corresponding true canonical free energies $F_{\rm can}(\text{ens}=i) - F_{\rm can}(\text{ens}=0)$ (from `W_tot` and `1/m`) are equally $V$-invariant: `ens=1`: $+6.2\text{–}6.9$, `ens=2`: $+19.1\text{–}19.9$, `ens=3 (O_3 < 6)`: **`+26.0` to `+27.2 e-folds`**.
   - On $L = 24$, `eeloc4_L24_flat3` robustly resolves full-core broken-phase 3D spherical bubbles ($\mathcal{O}_3\in[10.5,12.5]$, $F_{\rm can}-F_0 \approx 93\text{–}106\ e$-folds, up to $112.9$ at $\mathcal{O}_3\in[12.0,12.5)$, `ert = 8`, $\tau_{\rm ERT}=3750$ sw, `rt = 2`; [bub_loc4_L24.txt](file://bub_loc4_L24.txt): smoothed $|\Phi_s|^2$ drops smoothly from **$14.14$ at $r=0$ to $0.75$ at $r=11a$**), and its exact Horvitz–Thompson (`1/m`) free energy minus the translational entropy $\ln(24^3) = 9.53$ matches independent high-$q$ low-$k$ Fourier MUCA (`lk_L24_q130`) across $M = 11{,}800\text{–}18{,}800$ with **$\chi^2/\mathrm{dof} = 2.69/6 = 0.45$** (zero extra shift) and **$1.26/5 = 0.25$** (with fitted residual shift $+1.58$). Because full-core $\mathcal{O}_3\ge 10.5$ sampling is not yet completed on $L=40\text{–}60$, the scope corresponds to a strong **`partial`** result (Sec. 6).

2. **Global $\bar{R}^2$ MUCA (`global`, standard baseline) collapses onto the homogeneous supersaturated bulk at fixed $M$ for $L \ge 20$:** Even given its *exact* optimal bulk weight function, $\max_{x_0}\mathcal{O}_{r=3}(x_0)$ at $M \in [16\mathrm{k}, 18\mathrm{k})$ falls monotonically from $10.45$ ($L=16$, slab) to $8.17$ ($L=20$), $7.30$ ($L=24$), $6.83$ ($L=28$), $6.50$ ($L=32$), and **$5.60$ ($L=40$, $Q_{k_1} = 0.087$)** — indistinguishable from Gaussian bulk noise ($F_{\rm bulk}(16\mathrm{k}) = 40.73$ vs. $F_{\rm bub}(16\mathrm{k}) = 52.65\text{–}53.85$ on $L=24$, a **$12\ e$-fold ($1.6\times 10^5\times$)** suppression). On $L=24$, extending $\bar{R}^2$ up to $M = 50{,}000$ (`gl_L24_hiM`) locates the true bulk-to-droplet condensation cliff at $M_{\rm cond} \approx 27\mathrm{k}\text{–}35\mathrm{k}$ ($\bar{R}^2 \approx 5.0\text{–}5.6$).

3. **Translation-invariant low-$k$ Fourier MUCA ($Q_{k_1}$) excels at intermediate $L=20\text{–}28$, then collapses as $V^{-1/2}$:** Requiring no auxiliary center $x_0$ and no subensembles, $Q_{k_1}$ resolves compact 3D bubbles on $L=20, 24, 28$ (`rt = 5, 6, 5` in 25k sweeps; at $L=24$ with $q_{\rm hi}=1.35$, it agrees with `EE-loc4` up to $\ln V$). However, because bulk Fourier noise scales as $\sigma_{\rm sym} \propto V^{-1/2}$ while a fixed-size bubble contributes $Q_{k_1} \propto V^{-1}$, the signal-to-noise ratio **$\mathrm{SNR} \propto V^{-1/2} \to 0$**: observed `SNR(M ∈ [6k,9k])` peaks at $13.34$ ($L=24$) and drops to $12.34$ ($L=28$), $9.14$ ($L=32$), and **$6.67$ ($L=40$)** (`SNR(M>14k)`: $19.95 \to 14.53 \to 10.19$; `ml_bub`: $9.70 \to 9.22 \to 8.91 \to 8.54 \to 7.46$), extrapolating to $\sim 3.6$ at $L=60$.

4. **Hybrid subvolume-to-global (`EE-glob3`) validates exactness on $L=16, 20$, but suffers a bubble-vs-bulk overlap bottleneck:** Exact HT (`1/m`) canonical reweighting agrees with `global` on $L=16$ ($\chi^2/\mathrm{dof} = 25.21/22 = 1.15$, `raw`; $4.14/22 = 0.19$, `smeared1`) and $L=20$ ($\chi^2/\mathrm{dof} = 7.88/18 = 0.44$ across $33.4\ e$-folds), yet terminating in full-volume $\bar{R}^2$ causes `2↔3` swap acceptance to collapse from $0.127/0.790$ ($L=16$, slab) to **$0.001/0.009$ ($L=20$, compact bubble vs. diffuse bulk)** — directly motivating `EE-loc4`.

5. **1-step gauge-covariant smearing (`smeared1`, `2205.07238` Eq. `eq:smoothing`) is a net negative ablation in `EE-glob3`:** It cuts the symmetric-phase UV background by **$-62\%$** ($3.081 \pm 0.008 \to 1.158 \pm 0.008$) while shifting the broken phase modestly ($15.61 \pm 0.77 \to 13.25 \pm 0.75$), yet costs **$1.46\times$ wall time per sweep** ($7.77$ vs. $5.32$ ms/sw on $L=16$) and degrades `1↔2` swap acceptance $20\text{–}40\times$ ($0.001\text{–}0.002$ vs. $0.043$, giving `rt = 0, ert = 0` in 30k sweeps vs. `rt = 1, ert = 7` for `raw`).

All figures and JSON tables are generated reproducibly by [build_summary_and_plots.py](file://build_summary_and_plots.py) into [scaling_results.json](file://scaling_results.json) and `fig1_scaling.png`–`fig5_lowk_snr_and_df.png`.

---

## 2. Algorithm, Gauge Invariance, and Exact Detailed Balance

### 2.1 Lattice Action and Observables

Following Kajantie, Laine, Rummukainen & Shaposhnikov (`hep-lat/9510020`, Eq. `\nr{lagrangian}`), the 3D SU(2)-Higgs lattice action is
$$S[U, \Phi] = \beta_G \sum_{x,\,i<j}\!\left(1 - \frac{1}{2}\operatorname{Tr} P_{ij}(x)\right) - \beta_H \sum_{x,\,i} \frac{1}{2}\operatorname{Tr}\!\left[\Phi^\dagger(x) U_i(x) \Phi(x+\hat{\imath})\right] + \sum_x R^2(x) + \beta_R \sum_x \bigl(R^2(x) - 1\bigr)^2,$$
where $U_i(x) \in \mathrm{SU}(2)$ and $\Phi(x)$ is represented as a scaled quaternion ($R^2(x) = \frac{1}{2}\operatorname{Tr}[\Phi^\dagger(x)\Phi(x)] = \sum_{a=0}^3 \phi_a^2(x)$), with global average $\bar{R}^2 = \frac{1}{V}\sum_x R^2(x)$ and volume-integrated excess $M = V(\bar{R}^2 - \rho_S)$.

We implement strictly local SU(2) gauge-invariant observables $\rho(x)$ in three modes:
- **`raw`:** $\rho(x) = R^2(x)$.
- **`smeared1`:** 1-step gauge-covariant smoothing (`2205.07238` Eq. `eq:smoothing`),
  $$\Phi_s(x) = \frac{1}{4}\Phi(x) + \frac{1}{8}\sum_{i=1}^3\bigl[U_i(x)\Phi(x+\hat{\imath}) + U_i^\dagger(x-\hat{\imath})\Phi(x-\hat{\imath})\bigr], \qquad \rho_s(x) = \frac{1}{2}\operatorname{Tr}[\Phi_s^\dagger(x)\Phi_s(x)].$$
- **`lowk`:** Translation- and gauge-invariant fundamental Fourier magnitude of $\rho(x)$,
  $$Q_{k_1} = \frac{1}{V}\sqrt{\sum_{d=1}^{3}\left|\sum_x \rho(x)\, e^{i 2\pi x_d / L}\right|^2}.$$

For subvolume ensembles $i = 0,\dots,N_{\rm ens}-1$ centered at an auxiliary lattice site $x_0 \in \mathbb{Z}_L^3$, the window observable is the spherically tapered average
$$\mathcal{O}_i(U,\Phi; x_0) = \frac{\sum_{\delta} w_i(\delta)\,\rho(x_0 + \delta)}{\sum_{\delta} w_i(\delta)}, \qquad w_i(\delta) = \begin{cases} 1, & |\delta| \le r_{{\rm in},i}, \\ \frac{1}{2}\!\left[1 + \cos\!\left(\frac{\pi(|\delta|-r_{{\rm in},i})}{r_{{\rm out},i}-r_{{\rm in},i}}\right)\right], & r_{{\rm in},i} < |\delta| < r_{{\rm out},i}, \\ 0, & |\delta| \ge r_{{\rm out},i}, \end{cases}$$
stored sparsely via `nz_rel/nz_w` for $O(|w_i|)$ incremental updates.

### 2.2 Joint Target Distribution and Exact Detailed-Balance Moves

We sample the extended state $(U, \Phi, I, x_0)$ from the joint target distribution
$$\pi(U, \Phi, I, x_0) \propto \exp\!\Bigl(-S[U,\Phi] - W_I\bigl(\mathcal{O}_I(U,\Phi; x_0)\bigr) - \eta_I\Bigr)\,\mathbf{1}_I(U, \Phi; x_0),$$
where $\mathbf{1}_I = \mathbf{1}\bigl[\mathcal{O}_I \in [o_{{\rm lo},I}, o_{{\rm hi},I}] \wedge \bar{R}^2 \in [\bar{R}^2_{{\rm lo},I}, \bar{R}^2_{{\rm hi},I}]\bigr]$ and $W_I$ is a piecewise-linear spline table (`WeightTable`). Each Monte Carlo sweep combines:
1. **Gauge updates:** 1 Kennedy–Pendleton SU(2) heatbath + 1 microcanonical overrelaxation sweep (checkerboarded in `raw`/`lowk` modes; serialized in `smeared1` mode because $\rho_s$ couples nearest-neighbor links).
2. **Higgs updates:** 1 Metropolis-corrected heatbath/Gaussian radial+angular sweep + 1 overrelaxation sweep, each accepting with $\min(1, e^{-\Delta W_I})$ when staying inside $\mathbf{1}_I$.
3. **Shift moves (`nshifts` local + 1 global uniform proposal):** Propose $x_0' = x_0 + \Delta x$ (with $\Delta x \in \{-1,0,1\}^3$ or uniform on $\mathbb{Z}_L^3$), accept with $\min(1, e^{-[W_I(\mathcal{O}_I(x_0')) - W_I(\mathcal{O}_I(x_0))]})\,\mathbf{1}_I(x_0')$. This keeps $x_0$ ergodic over all $V$ sites and tracks moving bubbles with zero pinning bias.
4. **Ensemble swap moves (`nswaps` symmetric $\pm 1$ proposals):** Propose $j = I \pm 1$ with equal probability $\frac{1}{2}$, accept with $\min(1, e^{-[W_j(\mathcal{O}_j(x_0))+\eta_j - W_I(\mathcal{O}_I(x_0))-\eta_I]})\,\mathbf{1}_j(x_0)$. Both `nshifts` and `nswaps` loops are strictly state-independent (never branch on `cur_ens`), preserving exact detailed balance.

### 2.3 Exact Horvitz–Thompson (`1/m`) Canonical Reweighting

Define the multiplicity $m(U,\Phi,x_0) = \sum_{j=0}^{N_{\rm ens}-1} \mathbf{1}_j(U,\Phi; x_0)$. For any gauge-invariant observable $f(U,\Phi)$, the exact unbiased canonical expectation (implemented in [analyze_ee.py](file://analyze_ee.py) with 10-block jackknife errors) is
$$\mathbb{E}_{\rm can}[f] = \frac{\mathbb{E}_\pi\!\left[f(U,\Phi)\,e^{W_I(\mathcal{O}_I)+\eta_I}\,/\,m(U,\Phi,x_0)\right]}{\mathbb{E}_\pi\!\left[e^{W_I(\mathcal{O}_I)+\eta_I}\,/\,m(U,\Phi,x_0)\right]}.$$
Note an essential statistical-mechanics identity for purely local ensembles (`EE-loc4`): for symmetric configurations, $x_0$ ranges uniformly over all $V$ sites ($Z_0 \propto V$), whereas for a single compact bubble localized at $y_0$, only $v_c = O(1)$ positions of $x_0$ satisfy $\mathbf{1}_i(x_0)$ — **specifically because `rbar_hi(0)` excludes bubble configurations from `ens=0`, forcing $m(x_0) = 0$ on the $V - v_c$ background sites** (removing `rbar_hi(0)`, as suggested in Sec. 6 item 2, restores $m(x_0) \ge 1$ on all $V$ sites and eliminates the $\ln(V/v_c)$ shift). Under the present `rbar_hi(0)` setup, $F_{\rm loc4}(M) = -\ln P_{\rm loc4}(M)$ equals the translation-invariant bubble free energy $F_{\rm bub}(M)$ **shifted by $+\ln(V/v_c)$**.

### 2.4 Algorithmic Refinements (`su2higgs_v2` → `su2higgs_v6`)

- **Marsaglia polar RNG & sparse window indices (`v2`):** Exact Ziggurat-free Gaussian generation and `nz_rel/nz_w` incremental updates; built-in Wang–Landau + damped Berg–Neuhaus MUCA Stage A builder with gentle unvisited-bin attraction (`dw = -0.35`, no cliff).
- **Single-fire Stage B overlap jump (`v5`):** Fixed a double-fire bug in `v4` where both $i=1$ and $i=2$ could overwrite $\eta_2$ in a single Stage B iteration; replaced with a per-index `jumped` guard using the median raw overlap $(W_i - W_{i+1})$ plus $\ln(\text{overlap fraction})$, and added `--initens`.
- **Pure-gauge pre-thermalization `--pgtherm` (`v6`):** Initializing cold gauge links $U = I$ with $\beta_H > 1/3$ (any supercooled run at $\beta_G = 8.0$) causes $\Phi$ to diverge into the broken phase on sweep 1 before $U$ thermalizes to $\langle P\rangle \approx 0.87$. Running 40 pure-gauge sweeps at $\beta_H = 0$ prior to initializing $\Phi$ keeps the system cleanly in the metastable symmetric phase (`rbar: 3.105 → 3.124` at $\beta_H = 0.345824$).

---

## 3. Continuum-Lattice Mapping and Validation Gates

### 3.1 Exact 7-Digit Parameter Match

Applying Moore's $O(a)$ renormalization factors at $\beta_G = 8.0$ (`hep-lat/9709053`: $Z_g = 0.91658$, $Z_m = 0.96845$) maps `2205.07238`'s strongest benchmark $(x = 0.0152473,\ a g_3^2 = 0.5455087)$ directly to `hep-lat/9510020`'s exact simulated point:
$$\beta_G = 8.0, \qquad x_n = 0.018301, \qquad \beta_{H,c} = 0.3450806(17), \qquad \beta_R = \frac{x_n \beta_H^2}{\beta_G} = 0.00027240,$$
corresponding to $m_H^* = 35$ GeV, continuum $y_c = 0.071998(79)$, $\Delta\langle\phi^\dagger\phi\rangle_c = 4.9635(54)$, $y_c - y_p = 0.03741(47)$, and surface tension $\sigma/(T_c^*)^3 = 0.0917(25)$ (`hep-lat/9510020` `table:sigma`).

### 3.2 Unit, Strong-Coupling, Detailed-Balance, and Literature Gates (All Passed)

- **Local SU(2) gauge invariance** (`test_unit.py`, [su2higgs.cpp](file://su2higgs.cpp), $L=8, 12$, `raw`/`smeared1`/`lowk`): plaquette $\Delta P \le 1.7\times 10^{-17}$, hopping $\le 3.5\times 10^{-17}$, action $\Delta S \le 1.4\times 10^{-16}$, observables $\le 1.8\times 10^{-15}$; incremental update drift after 10 sweeps $\le 2.1\times 10^{-14}$; quaternion/staple identities $\le 2.2\times 10^{-16}$.
- **Strong-coupling pure-gauge check** ($\beta_G = 0.5, \beta_H = 0, L = 8$, 15k sweeps, `.tmp/PC-015641/pg_big.csv`): $\langle P\rangle_{\rm MC} = 0.123741 \pm 0.000115$ vs. analytic $u(0.5) + 2u(0.5)^5 = 0.123776$ ($z = -0.30$).
- **High-statistics detailed-balance stress tests** ($L = 6, \beta_G = 8.0, \beta_H = 0.340, \beta_R = 0.0003$, 30k measured sweeps each in `.tmp/PC-015641/hc_*.csv`, 10-block jackknife):
  - `CANON` ($W = 0$): $\langle\bar{R}^2\rangle = 2.885378 \pm 0.003066$.
  - Analytic mass shift ($c = 0.08$, $\Phi \to \Phi/\sqrt{1.08}$): biased raw mean $2.348237 \pm 0.000631$ vs. exact rescaled canonical $2.537467/1.08 = 2.349506 \pm 0.000779$ ($z = -1.31$).
  - Strong 2-ens HT `raw` (unweighted mean $2.80057$): $2.881256 \pm 0.007599$ ($z = -0.50$).
  - Strong 2-ens HT `smeared1` (unweighted mean $3.24630$): $2.888524 \pm 0.004035$ ($z = +0.62$).
  - `CANON` HB-only (no OR): $2.883759 \pm 0.004757$ ($z = -0.28$).
- **Direct reproduction of `hep-lat/9510020` `m35_b8_Rhg.eps` Curve 3 ($8^2 \times 24$, $\beta_G = 8.0, x_n = 0.01830, \beta_H = 0.3450806$):** Our rectangular run (`g8x24_prod.csv`, 40k sweeps) gives $\rho_S = 3.24$, $\rho_B = 16.55$, $\Delta R^2 = 13.31$, equal-area shift $\delta = -0.0440$, and average slab barrier $\Delta F = 6.22$ ($\sigma_{\rm eff} = 0.0486$), matching published Curve 3 ($\Delta F_{\rm avg} = 6.39$, $\sigma_{\rm eff} = 0.0499$, $\delta = -0.0429$, $r_{\rm dip} = 6.75$ vs. $6.92$). Cubic benchmarks:
  - $L=8$ (`g8_prod`): $\delta = -0.0541$, $\rho_S = 3.24$, $\rho_B = 16.13$, $\Delta F = 2.73$ ($\sigma_{\rm eff} = 0.0214$).
  - $L=10$ (`g10_prod`): $\delta = -0.0278$, $\rho_S = 3.24$, $\rho_B = 16.55$, $\Delta F = 5.10$ ($\sigma_{\rm eff} = 0.0255$).
  - $L=12$ (`g12_prod`): $\delta = +0.0710$, $\rho_S = 3.24$, $\rho_B = 16.55$, $\Delta F = 7.52$ ($\sigma_{\rm eff} = 0.0261$).
  (Smaller $\sigma_{\rm eff}$ on cubes vs. $8^2\times 24$ reflects strong interface-interface overlap across $L_z/2 = 4a\text{–}6a$.)
- **Exact canonical HT reweighting cross-checks** (Fig. 2, `scaling_results.json`):
  - $L=16$ full range $[2.75, 7.45]$ ($18.6\ e$-folds): `gl_L16` vs. `eer_L16_eq` (`raw` HT): **$\chi^2/\mathrm{dof} = 25.21/22 = 1.15$**; `gl_L16` vs. `eesm_L16_prod` (`smeared1` HT): **$\chi^2/\mathrm{dof} = 4.14/22 = 0.19$**. (Separate high-ESS checks: `eer_L16_prod` on $[2.75, 4.95]$: $6.13/8 = 0.77$; `eer_L16_bal` on $[3.80, 7.45]$: $18.61/17 = 1.09$.)
  - $L=20$ full range $[2.95, 5.30]$ ($33.4\ e$-folds): `gl_L20_true` vs. `eer_L20_prod` (`raw` HT): **$\chi^2/\mathrm{dof} = 7.88/18 = 0.44$**.
  - $L=24$ compact 3D bubble branch ($M \ge 11{,}000$, $\sim 54\ e$-folds): `lk_L24_q130` vs. `eeloc4_L24_flat3` $-\ln(24^3)$: **$\chi^2/\mathrm{dof} = 2.69/6 = 0.45$** (zero extra shift), or **$1.26/5 = 0.25$** (with fitted shift $+1.58$).

![Exact HT canonical reweighting cross-checks on L=16 and L=20](file://fig2_reweight_check.png)

---

## 4. Full Volume-Scaling and Ablation Results

All 26 production runs in [scaling_results.json](file://scaling_results.json) executed single-threaded (`OMP_NUM_THREADS=1`, `nor=1`, `nhiggs=1`, `meas=2`, `passive=20` or `40` at $L=60$) at $\beta_G=8.0$, $x_n=0.018301$, $\beta_H=0.3450806$, $\beta_R=0.00027240$. Round-trip thresholds for `rt` are $M \in [600, 16{,}000]$; `ert` counts full ensemble round trips `0 ↔ N_ens−1`.

### 4.1 Complete Scaling Benchmark Table

| Run | Method | $L$ | $V=L^3$ | Sweeps | Wall [s] | ms/sw | `rt` | `ert` | $\tau_{\rm RT}$ [sw] | $\tau_{\rm ERT}$ [sw] | $\tau_{\rm ERT}$ [s] | `acc_sw` | `ml_{16-18k}` | `lk_{16-18k}` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `gl_L16` | `global` | 16 | 4,096 | 30k | 196.8 | 6.56 | 9 | 0 | 3,333 | — | — | — | 10.45 | 0.547 |
| `gl_L20_true` | `global` | 20 | 8,000 | 30k | 295.9 | 9.86 | 5 | 0 | 6,000 | — | — | — | 8.17 | 0.365 |
| `gl_L24_exact` | `global` | 24 | 13,824 | 30k | 572.1 | 19.07 | 7 | 0 | 4,286 | — | — | — | 7.30 | 0.303 |
| `gl_L28_exact` | `global` | 28 | 21,952 | 25k | 723.7 | 28.95 | 7 | 0 | 3,571 | — | — | — | 6.83 | 0.254 |
| `gl_L32_exact` | `global` | 32 | 32,768 | 20k | 785.7 | 39.28 | 8 | 0 | 2,500 | — | — | — | 6.50 | 0.193 |
| `gl_L40_exact` | `global` | 40 | 64,000 | 15k | 1,222.3 | 81.49 | 13 | 0 | 1,154 | — | — | — | **5.60** | **0.087** |
| `lk_L16` | `lowk` ($q_{\rm hi}=1.20$) | 16 | 4,096 | 30k | 209.0 | 6.97 | 1 | 0 | 30,000 | — | — | — | 10.91* | 0.828* |
| `lk_L20` | `lowk` ($q_{\rm hi}=0.80$) | 20 | 8,000 | 25k | 362.6 | 14.50 | 5 | 0 | 5,000 | — | — | — | 9.70* | 0.755* |
| `lk_L24_q80` | `lowk` ($q_{\rm hi}=0.80$) | 24 | 13,824 | 25k | 428.8 | 17.15 | 6 | 0 | 4,167 | — | — | — | 9.69 | 0.755 |
| `lk_L24_q130` | `lowk` ($q_{\rm hi}=1.35$) | 24 | 13,824 | 25k | 500.9 | 20.04 | 6 | 0 | 4,167 | — | — | — | **10.97** | **0.915** |
| `lk_L28_q62` | `lowk` ($q_{\rm hi}=0.62$) | 28 | 21,952 | 25k | 783.3 | 31.33 | 5 | 0 | 5,000 | — | — | — | 8.91* | 0.575* |
| `lk_L32_q50` | `lowk` ($q_{\rm hi}=0.50$) | 32 | 32,768 | 20k | 907.5 | 45.38 | 10 | 0 | 2,000 | — | — | — | 8.48 | 0.461 |
| `lk_L40_q34` | `lowk` ($q_{\rm hi}=0.34$) | 40 | 64,000 | 20k | 1,724.8 | 86.24 | 6 | 0 | 3,333 | — | — | — | **7.46*** | **0.261*** |
| `eer_L16_eq` | `ee_glob3` | 16 | 4,096 | 30k | 159.7 | 5.32 | 1 | 7 | 30,000 | 4,285.7 | 22.8 | 0.095 | 10.40 | 0.500 |
| `eer_L20_prod` | `ee_glob3` | 20 | 8,000 | 30k | 321.4 | 10.71 | 2 | 2 | 15,000 | 15,000.0 | 160.7 | 0.032 | 8.23 | 0.374 |
| `eesm_L16_prod` | `ee_sm1` | 16 | 4,096 | 30k | 233.1 | 7.77 | 0 | 0 | — | — | — | 0.045 | 8.08 | 0.524 |
| `eesm_L16_bal` | `ee_sm1` | 16 | 4,096 | 30k | 234.5 | 7.82 | 0 | 0 | — | — | — | 0.015 | — | — |
| `eeloc4_L24_prod` | `ee_loc4` | 24 | 13,824 | 30k | 545.5 | 18.18 | 0 | 49 | — | 612.2 | 11.1 | 0.117 | — | — |
| `eeloc4_L24_eq` | `ee_loc4` | 24 | 13,824 | 30k | 463.5 | 15.45 | 2 | 61 | 15,000 | 491.8 | 7.6 | 0.121 | 11.48† | 0.656† |
| `eeloc4_L24_gold` | `ee_loc4` | 24 | 13,824 | 30k | 599.8 | 19.99 | 1 | **79** | 30,000 | **379.7** | **7.6** | **0.137** | — | — |
| `eeloc4_L24_flat3` | `ee_loc4` | 24 | 13,824 | 30k | 569.6 | 18.99 | 2 | 8 | 15,000 | 3,750.0 | 71.2 | 0.023 | **16.03**† | **1.081**† |
| `eeloc4_L32_prod` | `ee_loc4` | 32 | 32,768 | 25k | 984.2 | 39.37 | 0 | 51 | — | 490.2 | 19.3 | 0.124 | — | — |
| `eeloc4_L32_gold` | `ee_loc4` | 32 | 32,768 | 25k | 1,160.3 | 46.41 | 0 | **61** | — | **409.8** | **19.0** | **0.142** | — | — |
| `eeloc4_L40_prod` | `ee_loc4` | 40 | 64,000 | 20k | 1,528.0 | 76.40 | 0 | **45** | — | **444.4** | **34.0** | **0.123** | — | — |
| `eeloc4_L48_prod` | `ee_loc4` | 48 | 110,592 | 15k | 2,061.3 | 137.42 | 0 | **27** | — | **555.6** | **76.3** | **0.117** | — | — |
| `eeloc4_L60_prod` | `ee_loc4` | 60 | 216,000 | 10k | 2,928.9 | 292.89 | 0 | **24** | — | **416.7** | **122.0** | **0.113** | — | — |

\* Mean over $M > 14{,}000$ (few/no samples in exact $[16\mathrm{k}, 18\mathrm{k})$ or reporting `ml_hi`/`obs_hi_mean` from `scaling_results.json`).  
† Mean over ensemble $i=3$ ($r=[5.5, 6.8]$; `eeloc4_L24_eq` max `ml = 18.97, lk = 1.28`; `eeloc4_L24_flat3` `ml = 16.03, lk = 1.081`).

**Key scaling warning (why naive $\bar{R}^2$ `rt` misleads):** Notice `gl_L40_exact` appears to "speed up" (`tau_rt = 6000 → 1154` sweeps from $L=20 \to 40$)! That is strictly an artifact of sampling the *homogeneous bulk*: at fixed $M=16{,}000$, $\delta\bar{R}^2 = M/V$ shrinks as $1/V$, driving $F_{\rm bulk}(M) \to 0$ and `ml_1618` straight down to $5.60$ (`lk_1618 = 0.087`). Comparing `tau_rt` without checking `maxloc`/`lowk` misses the condensation barrier entirely.

![Volume scaling of round-trip times in sweeps and CPU wall seconds](file://fig1_scaling.png)

### 4.2 Biased Partition-Ratio Invariance ($\Delta\tilde{F}_{i\to i+1}$), True Canonical Barriers, & Power-Law Fits (`EE-loc4`)

For `EE-loc4` ($r = [1.5,2.5] \to [2.8,3.8] \to [4.2,5.2] \to [5.5,6.8]$, `nswaps = 10`, zero rebuild/retuning from $L=24 \to 60$), the quantity $\Delta\tilde{F}_{i\to i+1} = -(\eta_{i+1}-\eta_i) - \ln(v_{i+1}/v_i) = -\ln(Z_{i+1}[W_{i+1}]/Z_i[W_i])$ is the **biased partition ratio** of the fixed weight tables $W_0\text{–}W_3$. Under a constant shift $(W_j \to W_j + C,\ \eta_j \to \eta_j - C)$ (which leaves the Markov chain unchanged), $\Delta\tilde{F}_{j-1\to j}$ shifts by $+C$, so $\Delta\tilde{F}_{0\to 3} = 90.31 \pm 0.36$ is **not** the physical canonical barrier traversed by $\tau_{\rm ERT}$; rather, because $W_0\text{–}W_3$ are held fixed, its flatness across $15.63\times$ in volume tests exact $V$-invariance of the local ladder:

| Run | $L$ | $V$ | `visits` | `ov 0↔1` | `ov 1↔2` | `ov 2↔3` | $\Delta\tilde{F}_{0\to 1}$ | $\Delta\tilde{F}_{1\to 2}$ | $\Delta\tilde{F}_{2\to 3}$ | Total $\Delta\tilde{F}_{0\to 3}$ |
|---|---:|---:|---|---|---|---|---:|---:|---:|---:|
| `eeloc4_L24_prod` | 24 | 13,824 | `13918,9185,6164,733` | `0.209/0.245` | `0.236/0.184` | `0.095/0.408` | 36.020 | 11.971 | 42.569 | 90.560 |
| `eeloc4_L24_eq` | 24 | 13,824 | `10526,8601,8002,2871` | `0.235/0.220` | `0.258/0.163` | `0.132/0.276` | 36.002 | 11.772 | 41.825 | 89.599 |
| `eeloc4_L24_gold` | 24 | 13,824 | `6588,7800,11236,4376` | `0.254/0.200` | `0.299/0.130` | `0.206/0.275` | 35.751 | 11.715 | 42.543 | 90.009 |
| `eeloc4_L32_prod` | 32 | 32,768 | `9899,7509,6297,1295` | `0.199/0.244` | `0.241/0.170` | `0.160/0.377` | 35.880 | 11.748 | 42.706 | 90.334 |
| `eeloc4_L32_gold` | 32 | 32,768 | `5243,6771,7630,5356` | `0.283/0.198` | `0.276/0.151` | `0.271/0.205` | 35.824 | 11.751 | 42.704 | 90.279 |
| `eeloc4_L40_prod` | 40 | 64,000 | `7268,6409,5229,1094` | `0.233/0.225` | `0.265/0.175` | `0.145/0.371` | 35.926 | 11.903 | 42.864 | 90.694 |
| `eeloc4_L48_prod` | 48 | 110,592 | `5278,4893,3971,858` | `0.235/0.228` | `0.250/0.187` | `0.137/0.302` | 35.876 | 11.909 | 42.832 | 90.617 |
| `eeloc4_L60_prod` | 60 | 216,000 | `2788,3697,3161,354` | `0.251/0.214` | `0.237/0.171` | `0.114/0.410` | 35.518 | 11.857 | 42.989 | 90.364 |

**True canonical free-energy barriers** computed directly via Horvitz–Thompson reweighting (`W_tot` and `1/m`, $F_{\rm can}(A) - F_0 = -\ln[Z_{\rm can}(A)/Z_{\rm can}(\text{ens}=0)]$) separate the **bubble-entry region** actually traversed by `tau_ert` from the **full-core bubble** regime:

| Run | $L$ | $F_{\rm can}(1)-F_0$ | $F_{\rm can}(2)-F_0$ | $F_{\rm can}(3,\,\mathcal{O}_3<6)-F_0$ | $\max\mathcal{O}_3$ / $\max\text{ml}$ | $n(\mathcal{O}_3\ge 10)$ | $F_{\rm can}(\mathcal{O}_3\in[10.5,12.5])-F_0$ |
|---|---:|---:|---:|---:|---|---:|---|
| `eeloc4_L24_gold` | 24 | 6.72 | 19.52 | **25.98** | `12.32` / `17.69` | 23 | `96.38` ($n=16$, grazed) |
| `eeloc4_L24_flat3` | 24 | 6.85 | 19.74 | **27.20** | `12.50` / `21.01` | **10,227** | **`92.95`** ($n=8625$, $M_{\rm med}=19{,}168$, $\text{ml}_{\rm med}=17.08$) |
| `eeloc4_L32_gold` | 32 | 6.81 | 19.86 | **26.26** | `11.97` / `17.13` | 17 | `97.59` ($n=14$, grazed) |
| `eeloc4_L40_prod` | 40 | 6.72 | 19.92 | **26.70** | `8.07` / `12.99` | 0 | — |
| `eeloc4_L48_prod` | 48 | 6.53 | 19.86 | **26.45** | `7.91` / `10.74` | 0 | — |
| `eeloc4_L60_prod` | 60 | 6.24 | 19.14 | **25.99** | `6.85` / `8.69` | 0 | — |

In `eeloc4_L24_flat3`, canonical $F_{\rm can}(\mathcal{O}_3) - F_0$ rises monotonically from `27.20` ($\mathcal{O}_3\in[5.0,5.5)$) through **`92.96`** ($[10.5,11.0)$), **`99.31`** ($[11.0,11.5)$), **`105.84`** ($[11.5,12.0)$), to **`112.86`** ($[12.0,12.5)$); subtracting $\ln(24^3) = 9.53$ gives **`+83.4` to `+96.3 e-folds`** for $\mathcal{O}_3\in[10.5,12.0)$ (`+103.3` at $[12.0,12.5)$). Thus the $O(V^0)$ `tau_ert = 380–556 sw` scaling across $L=24\to 60$ strictly demonstrates volume-independent traversal of the **`~26 e-fold` canonical entry barrier** ($\mathcal{O}_3 < 6$), while full-core bubbles (`~93–106 e-folds`) are robustly resolved only in `eeloc4_L24_flat3` (`ert = 8`, $\tau_{\rm ERT} = 3750$ sw, `rt = 2`).

Weighted log-log fits across the five primary runs (`L24_gold`, `L32_gold`, `L40_prod`, `L48_prod`, `L60_prod`):
$$\tau_{\rm ERT}(V) = 166.6\,V^{+0.088 \pm 0.052}\ \text{sweeps}, \qquad \tau_{\rm ERT}^{\rm wall}(V) = 4.07\times 10^{-4}\,V^{+1.032 \pm 0.044}\ \text{s}.$$

![Low-k SNR collapse and EE-loc4 fixed-table biased partition-ratio invariance across L=24 to L=60](file://fig5_lowk_snr_and_df.png)

### 4.3 `smeared1` Covariant Smoothing Ablation ($L=16$)

| Run | Mode | Wall [s] | ms/sw | `acc_sw` | `ov 0↔1` | `ov 1↔2` | `ov 2↔3` | `rt` / `ert` | $\chi^2/\mathrm{dof}$ vs. `gl_L16` |
|---|---|---:|---:|---:|---|---|---|---|---|
| `eer_L16_eq` | `raw` | **159.7** | **5.32** | **0.095** | `0.192/0.307` | **`0.043/0.285`** | `0.127/0.790` | **1 / 7** | `25.21/22 = 1.15` |
| `eesm_L16_prod` | `smeared1` | 233.1 | 7.77 | 0.045 | `0.133/0.345` | `0.002/1.000` | `0.113/0.944` | 0 / 0 | `4.14/22 = 0.19` |
| `eesm_L16_bal` | `smeared1` | 234.5 | 7.82 | 0.015 | `0.000/1.000` | `0.001/0.562` | `0.093/0.930` | 0 / 0 | — |

Even though 1-step covariant smoothing reduces the symmetric-phase UV background by $-62\%$ ($3.081 \to 1.158$) while leaving the broken phase near $13.25$ (vs. $15.61$), blurring the sharp bubble wall across the shell gap $r_{\rm out}=3.8$ to $r_{\rm in}=4.2$ crushes `1↔2` acceptance ($0.001\text{–}0.002$, even after widening `ens=1` to $M \le 8000$ in `eesm_L16_bal`), while serializing the gauge update adds $1.46\times$ wall overhead. Raw $|\Phi|^2$ decisively wins on both sweeps and wall time.

---

## 5. Condensation Physics, Window Transfer, and Supercooled Exploratory Run

### 5.1 Finite-Size Slab Shortcut in Window Weight Transfer ($L=16 \to L=20$)

Transferring local weights directly from $L=16$ revealed a striking finite-size effect:
- $W_0$ ($r=[1.5,2.5]$): **0.00 $e$-fold** shift $L=16 \to L=20$ (histogram 100% flat).
- $W_1$ ($r=[2.8,3.8]$): **$-5.53\ e$-fold** shift over $\mathcal{O}_1 \in [4.2, 11.0]$ (diameter $7.6$ vs. $L=16$ periodic image).
- $W_2$ ($r=[4.2,5.2]$): **$-19.47\ e$-fold** shift over $\mathcal{O}_2 \in [5.2, 12.0]$ (diameter $10.4$ bridges across $L=16$ into a periodic slab!).

Once $W_1, W_2$ were refined on $L=20$ and $W_3$ ($r=[5.5,6.8]$) was built on $L=24$ (edge-to-edge gap $10.4a$), **all four window weights transferred with $\le 0.4\ e$-fold shift** all the way from $L=24 \to 60$.

### 5.2 Four-Way Variational Branch Hierarchy on $L=24$ and Bubble Profile

Figure 3 shows the canonical free-energy hierarchy $F(M) = -\ln P_{\rm can}(M)$ at $L=24$:
$$F_{\rm bulk}(M) < F_{Q_{k_1}\le 0.80}(M) < F_{Q_{k_1}\le 1.35}(M) \approx F_{\rm loc4}(M) - \ln(24^3).$$
At $M = 16{,}000$, `gl_L24_exact` sits at $F_{\rm bulk} = 40.73$ (`ml = 7.0`), `lk_L24_q80` at $49.63$ (`ml = 9.2`), `lk_L24_q130` at **$52.65$** (`ml = 10.2–11.1`), and `eeloc4_L24_flat3 − ln(24^3)` at **$53.85 \pm 2.14$** (`ml = 16.03`), agreeing cleanly with the thin-wall spherical estimate $\sigma_{\rm lat}\cdot 4\pi R^2 = 0.0917\cdot 4\pi R^2 \approx 50.2$ (with $R = [3M/(4\pi\cdot 13.31)]^{1/3} = 6.60a$). Extending `global` $\bar{R}^2$ up to $M = 50{,}000$ (`gl_L24_hiM`) places the true bulk-to-droplet condensation cliff on $L=24$ at $M_{\rm cond} \approx 27\mathrm{k}\text{–}35\mathrm{k}$ ($\bar{R}^2 \approx 5.0\text{–}5.6$).

![Four-way condensation branch hierarchy and maxloc bifurcation on L=24](file://fig3_condensation_3way.png)

![Resolved full-core 3D electroweak bubble snapshot and radial profile](file://fig4_bubble_profile.png)

### 5.3 Analytic $V^{-1/2}$ Collapse of Low-$k$ Fourier Mode $Q_{k_1}$

| $L$ | $V=L^3$ | $\mu_{\rm sym}$ | $\sigma_{\rm sym}$ | $\sqrt{V}\,\sigma_{\rm sym}$ | $\mathrm{SNR}(M\in[6\mathrm{k},9\mathrm{k}])$ | $\mathrm{SNR}(M>14\mathrm{k})$ | `ml_bub` ($M>14\mathrm{k}$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | 4,096 | 0.1116 | 0.0649 | 4.16 | 7.67 | 11.03 | 10.91 |
| 20 | 8,000 | 0.0782 | 0.0482 | 4.31 | 11.93 | 14.02 | 9.70 |
| 24 | 13,824 | 0.0627 | 0.0339 | 3.99 | **13.34** | **19.88** | 9.22 |
| 28 | 21,952 | 0.0508 | 0.0263 | 3.89 | 12.34 | 19.95 | 8.91 |
| 32 | 32,768 | 0.0455 | 0.0266 | 4.81 | 9.14 | 14.53 | 8.54 |
| 40 | 64,000 | 0.0379 | 0.0219 | 5.55 | **6.67** | **10.19** | **7.46** |

Between $L=24$ and $L=40$, $(24/40)^{3/2} = 0.465$ predicts `SNR(M∈[6k,9k])` $= 6.20$ vs. observed **$6.67$**, confirming the $V^{-1/2}$ collapse (and showing why `ml_bub` drops steadily toward the bulk floor).

### 5.4 Exploratory Supercooled Critical-Bubble Run (`y_c - y = 0.050` bare)

Using `hep-lat/9510020` Eq. (326) ($dy/d\beta_H = -\beta_G^2/(8\beta_H^2) - x_n\beta_G/4 = -67.22$), shifting $\beta_H = 0.3450806 \to 0.345824$ ($\beta_R = 0.00027359$) probes bare $\Delta y = -0.050$ on $L=24$ with `--pgtherm 40`. `lk_sc_L24_v6` (`Wspan = 19.88`, `25k` sweeps, `rt = 0`, `up = 1`) maps a clear **turning-over critical-bubble free-energy peak** at **$M_{\rm crit} \approx 12{,}450$, $F_{\rm crit} = 10.68 \pm 1.10$** (`scaling_results.json`), turning down cleanly to $5.29 \pm 1.00$ at $M = 21{,}266$ (`maxloc = 8.65`). Note that this bare $\beta_G = 8.0$ value is **not** an apples-to-apples comparison to `2205.07238`'s continuum $O(a)$-improved fit $S(0.0152473, y_c - 0.050) = 46.9$ (which uses $Z_m, Z_g$, larger $L=60\text{–}80$, and continuum extrapolation $a \to 0$); it serves strictly as a proof of principle that the sampler resolves supercooled saddle-point turnover.

---

## 6. Honest Limitations, Bugs Caught & Fixed, and Open Next Steps

1. **Ensemble round trips (`tau_ert`, `~26 e-fold` canonical entry barrier) vs. full-core bubble round trips (`~93–106 e-fold`, `rt_M` / `rt_{O_3>=11.5}`):** On `EE-loc4`, the primary $O(V^0)$ scaling result is measured via **`tau_ert` (`0 ↔ 3` across the `~26 e-fold` canonical entry barrier $\mathcal{O}_3 < 6$, biased table ratio $\Delta\tilde{F}_{0\to 3} = 90.31 \pm 0.36$, `ert = 24–79`)**. At $L=40, 48, 60$, using the un-refined $\eta_3 = -88.3/-88.8$ left only $5\text{–}10\%$ of sweeps in `ens=3` (e.g., $L=60$: $354$ sweeps, $\max \mathcal{O}_3 = 6.85$, $\max\text{ml} = 8.69$, zero $\mathcal{O}_3\ge 10$), and `W_loc24_3` (`[1.01, 90.15]`, span `89.14`) retained a **`~5.6 e-fold` tilt** relative to `W_loc24_3_flat` (`[0.00, 94.77]`, span `94.77`), favoring $\mathcal{O}_3 \in [5, 7]$ over $[10, 12.5]$. Full-core bubbles ($\mathcal{O}_3\in[10.5,12.5]$, $F_{\rm can}-F_0\approx 93\text{–}106$) are robustly resolved only in `eeloc4_L24_flat3` (`n=8625`, `ml = 16.03`, `lk = 1.081`, `rt = 2`, `ert = 8`, $\tau_{\rm ERT}=3750$ sw; overshooting $\eta_3$ to `visits[3] = 26330`), and only grazed in `L24_gold` (`23/2186`) and `L32_gold` (`17/2702`). Equalizing $\eta_3$ and applying the `flat3` table at $L=40\text{–}60$ is the natural next step to test $O(V^0)$ scaling into the full-core bubble regime.
2. **Bulk-noise clipping of `rbar_hi(0)` at $L=60$:** From unclipped `gl_L24_exact` ($\rho_S = 3.0820$, $\chi_M = 37.51$), bulk Gaussian fluctuations scale as $\sigma_M = \sqrt{\chi_M V} \approx 2{,}846$ at $L=60$ ($V = 216{,}000$), so `rbar_hi(0) = 3.091574` ($M_{\rm cut} = 2{,}077$, $+0.73\sigma$) clips **$\sim 23\%$** of the symmetric bulk tail — explaining why $\Delta\tilde{F}_{0\to 1}$ shifted slightly from $35.90$ ($L=24\text{–}48$) to $35.52$ ($L=60$) and $F_{\rm can}(1)-F_0$ shifted from $6.72\text{–}6.85$ to $6.24$. For $L \ge 60$ production, removing `rbar_hi` on `ens=0..2` avoids clipping (note that doing so also makes $m(x_0) \ge 1$ on all $V$ sites for bubble configs, removing the $\ln(V/v_c)$ shift described in Sec. 2.3).
3. **Horvitz–Thompson (`1/m`) rare-tail variance:** When an ensemble is under-visited or covers a large $W$ span, `1/m` HT can exhibit low effective sample size in tail bins (`L16_eer_eq_min_ess = 3.02` at $\bar{R}^2 \approx 3.63$, driving the single $z = +3.01$ bin in `eer_L16_eq`). Using full MBAR or Rao–Blackwellizing `m` over translations $x_0$ would reduce tail variance substantially.
4. **Bugs caught and fixed during development:**
   - Initial `gl_L20_opt` inherited `lk_L20`'s `W(M)` (which differed by $4.6\ e$-folds from the bulk branch at $M=10{,}200$), causing an artificial `rt = 0`; caught via bin-by-bin $F(M)$ comparison and replaced by `gl_L20_true` (`rt = 5`).
   - `gl_L24` initially had `init_cold(1.72)` outside `o_lo=2.9715` (`acc_h = 0`); fixed in `gl_L24_exact` (`o_lo = 2.90`, `acc_h = 0.9968`).
   - `su2higgs_v4` Stage B double-jump bug overwrote $\eta_2$ twice in one iteration; fixed in `su2higgs_v5`.
   - `init_cold` with $U = I$ and supercooled $\beta_H > 1/3$ triggered sweep-1 runaway to the broken phase; fixed in `su2higgs_v6` with `--pgtherm 40`.
   - `su2higgs_v6` supports $\beta_R > 0$ only (noted for any future sextic/BSM extension).
   - Host Zenodo API (`6539259`/`6548608`) returned HTTP 403; parameters were reconstructed cleanly from arXiv TeX (`hep-lat/9510020`, `hep-lat/9709053`, `2205.07238`).
5. **Scope not completed here (why this supports a strong `partial` verdict):** Full-core bubble $O(V^0)$ scaling ($\mathcal{O}_3\in[10.5,12.5]$) is not yet run on $L=40\text{–}60$; single gauge coupling/Higgs mass ($x_n = 0.018301$, $\beta_G = 8.0$); no continuum limit $a \to 0$, no `2205.07238` multi-volume/multi-$a$ supercooled nucleation-rate extrapolation $-\ln(\Gamma/T^4)$, no Langevin dynamical prefactor $A_{\rm dyn}$, and no supercooled `EE-loc4` production chain (our `eeloc4_sc_L24` runs diagnosed the `2↔3` shift at $\beta_H = 0.345824$, reaching `ov 2↔3 = 0.006/0.016`, without full `0↔3` balance). Accordingly, the validated deliverable is a strong **`partial`** result: exact detailed-balance sampler (`su2higgs_v6.cpp`) + `~26 e-fold` canonical entry-barrier $O(V^0)$ scaling to $60^3$ + `L=24` full-core bubble validation (`~93–106 e-folds`) + quantitative 5-method comparison.

---

## 7. File Inventory & Reproducibility

**In `submission/PC-015641/`:**
- [su2higgs_v6.cpp](file://su2higgs_v6.cpp) — Final production C++17 sampler (`g++ -O3 -std=c++17 -march=native -fopenmp su2higgs_v6.cpp -o su2higgs_v6`).
- [su2higgs.cpp](file://su2higgs.cpp), [test_unit.py](file://test_unit.py) — Baseline code and strict unit/gauge/detailed-balance tests.
- [analyze_ee.py](file://analyze_ee.py), [run_scaling.py](file://run_scaling.py), [transfer_weights.py](file://transfer_weights.py), [pilot_muca.py](file://pilot_muca.py), [make_plots.py](file://make_plots.py) — Analysis, config generation, weight transfer, and pilot helpers.
- [build_summary_and_plots.py](file://build_summary_and_plots.py) — Rebuilds [scaling_results.json](file://scaling_results.json) and `fig1`–`fig5` directly from `.tmp/PC-015641/`.
- [bub_loc4_L24.txt](file://bub_loc4_L24.txt), [bub_L20_crit.txt](file://bub_L20_crit.txt) — Saved 3D bubble slices and radial profiles.
- [fig1_scaling.png](file://fig1_scaling.png), [fig2_reweight_check.png](file://fig2_reweight_check.png), [fig3_condensation_3way.png](file://fig3_condensation_3way.png), [fig4_bubble_profile.png](file://fig4_bubble_profile.png), [fig5_lowk_snr_and_df.png](file://fig5_lowk_snr_and_df.png).

**In `.tmp/PC-015641/`:** All raw CSVs, `.log` files, converged weight tables (`W_eer_L20_0.txt`, `W_eer_L20_1.txt`, `W_eer_L20_2f.txt`, `W_loc24_3.txt`, `W_loc24_3_flat.txt`, etc.), `.cfg` files, compiled binaries, downloaded arXiv sources (`src/`), and archived intermediate sources (`archive/su2higgs_v2..v5.cpp`). Note: `submission/PC-015641/result.json` is intentionally not written yet pending independent verification.
