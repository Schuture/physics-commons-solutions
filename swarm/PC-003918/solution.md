# Failure-Time Precursors vs. Scale-Free Avalanches in 2D Random Fuse and Spring Networks (PC-003918)

## 1. Summary & Main Answer

**Yes — individual bond-failure histories carry substantial, statistically robust, and system-size-growing information about remaining life $t_f - t$ on unseen disorder realizations, even when avalanche sizes are strictly scale-free ($\tau \approx 2.76$ in 2D fuse networks; $\tau \approx 2.68$ in 2D central-force spring networks).** However, the information is sharply partitioned across feature families, resolving an apparent tension between Cipelletti, Martens & Ramos (`arXiv:1909.11961v1`), Hiemer et al. (`arXiv:2208.06923v1`), and Verano-Espitia et al. (`arXiv:2507.00661v2`):

1. **Large gain over `(load, elapsed time)` (`BASE_LT`):** Across five sizes of the canonical 2D alternating-diamond random fuse network (RFN; $L=16, 24, 32, 48, 64$, $4{,}050$ realizations, $452{,}147$ non-final avalanches, Weibull shape $k=1.0$, $T=0.05$, $I = 0.85 \langle I_p(L) \rangle$), verified power-law avalanches coexist with strong remaining-life predictability. Causal individual bond-failure histories without macroscopic voltage/conductance (`HIST_NO_V`) outperform `BASE_LT` by $\Delta R^2_{\log} = +0.111\pm 0.012$ ($L=16$) to $+0.170\pm 0.039$ ($L=64$, $4.4\sigma$; $+0.133\pm 0.014$ at $L=32$, $9.4\sigma$). On a pooled multi-load ensemble ($L=32$, $I/\langle I_p\rangle \in \{0.60,0.70,0.80,0.85\}$, $2{,}305$ samples, $431{,}502$ events), `HIST_NO_V` beats `BASE_LT` ($0.4458$) by $\Delta R^2_{\log} = +0.0893\pm 0.0064$ ($14.0\sigma$; `sMAE_B = +0.0955`).
2. **Avalanche-size histories surge with $L$ and overtake total damage count:** Contrary to `arXiv:2208.06923v1` (which concluded RFMs are "too brittle" for avalanche precursors), in the scale-free creep regime `AVAL_ONLY` (avalanche-size statistics *without* `n_broken`, space, or $G$) grows nearly **3×** with system size: $\Delta R^2_{\log} = +0.045\pm 0.007$ ($L=16$) $\to +0.066\pm 0.008$ ($L=24$) $\to +0.057\pm 0.007$ ($L=32$) $\to +0.100\pm 0.012$ ($L=48$) $\to +0.129\pm 0.029$ ($L=64$), surpassing `COUNT` ($+0.086\pm 0.013$) at $L=64$. As a single feature, running mean avalanche size `s_mean` jumps from $+0.0480$ ($L=32$) to $+0.0880$ ($L=48$) to $+0.1369$ ($L=64$), tracked by Gini–Kolkata gap `s_kg_gap` ($+0.0508 \to +0.0868 \to +0.1286$) and Gini `s_gini` ($+0.0500 \to +0.0854 \to +0.1259$), while `n_broken` falls ($+0.1008 \to +0.0912 \to +0.0758$).
3. **Genuine spatial damage localization grows with $L$:** `SPACE_ONLY` beats coordinate-shuffled controls (same damage count, randomized bond coordinates per sample) by an excess $\Delta R^2_{\log} = +0.0067$ ($L=16$), $+0.0131$ ($L=24$), $+0.0105$ ($L=32$), $+0.0387$ ($L=48$), and $+0.0396$ ($L=64$), and up to $+0.0667$ in Lognormal($\sigma=1.5$) RFN at $L=48$ and $+0.0939$ in narrower Weibull $k=4.0$ RFN ($L=32$). Pure scale-free localization ratios combined with count (`COUNT+SPACE_NORM`) show the same growing excess ($+0.0003 \to +0.0030 \to +0.0030 \to +0.0148 \to +0.0260$).
4. **Event timing & rank persistence vanish for i.i.d. disorder ($\eta=0$):** `TIMING` (inter-event times, $t_1$, multiplier $r_j$, rates, waiting-time slope) yields zero gain over `BASE_LT` across all sizes ($-0.013$ to $+0.007$ in RFN, $\eta=0$). Early-event rank persistence $\rho(t_j, t_f)$ stays near zero through $j=50$ at $\eta=0$ ($-0.029, -0.038, -0.007, +0.010, -0.006$ at $L=32$), whereas adding a sample-to-sample strength shift $\eta=0.05$ restores positive rank persistence ($+0.065, +0.100, +0.207, +0.278$ at $j=10,20,50,100$), confirming the finite-dimensional analog of Verano-Espitia et al. (`arXiv:2507.00661v2`). By contrast, in mean-field democratic fiber bundle models (DFBM, $N=2048$, identical thresholds/$T$/load), `TIMING` alone jumps to $+0.3774$ ($\eta=0$) and $+0.3613$ ($\eta=0.05$) because event rates directly track global load sharing $F/n_{\text{alive}}$.
5. **Global conductance $G(t)$ (or stiffness $K_{\text{eff}}(t)$) dominates and nearly summarizes all tested scalar features:** Static global conductance/voltage (`MACRO_V_STAT`) gives $\Delta R^2_{\log} = +0.147\pm 0.012$ ($L=16$) to $+0.235\pm 0.024$ ($L=64$, $9.7\sigma$; AUROC for $t_f-t \le 0.5\,t_{\text{med}}$ rises to $0.769$ vs `BASE_LT` $0.526$). Because $G(t)$ is a nonlocal Green's-function integral over all broken bond positions, it strictly beats `COUNT` by a widening margin ($+0.053 \to +0.149$ from $L=16$ to $L=64$) and beats `HIST_NO_V` by $\sim 0.05$–$0.065$. Adding all tested individual bond-history scalars on top of `MACRO_V` produces negligible gain at fixed load ($\Delta R^2_V = -0.011$ to $-0.005$ in FSS; $+0.0101\pm 0.0067$ under fixed $I/I_p^{\text{sample}}$) and only a small, statistically detectable $+0.0041\pm 0.0014$ ($2.9\sigma$) gain on the $2{,}305$-sample multi-load ensemble (and $+0.0044\pm 0.0009$ in DFBM). At half-life checkpoint $t_{0.5}$, nonlinear `HGB(MACRO_V)` rises $0.242 \to 0.309 \to 0.387$ across $L=32,48,64$ while residual correlation with true sample peak strength $I_p$ drops $+0.423 \to +0.382 \to +0.232$.
6. **Generalizes to Lognormal disorder, fixed-$I/I_p^{\text{sample}}$ control, and 2D triangular central-force spring networks (vector elasticity):** At $L=32$ spring network ($k=1.0, T=0.05, F=0.80\langle F_p\rangle$, $234/250$ surviving, `max_res = 4.31e-15`), avalanches follow $\hat{\tau}=2.676\pm 0.023$ ($\mathrm{KS}=0.0051$, $z_{\text{exp}}=+11.5$, $s_{\max}=72$), `TIMING` is zero ($0.0172$ vs `BASE_LT = 0.0213`), `AVAL_ONLY` ($0.1034$) and `SPACE_ONLY` ($0.1141$, shuffle excess $+0.0297$) both exceed `COUNT` ($0.0921$), and `HIST_NO_V` ($0.1426$) recovers $98\%$ of global stiffness `K_eff` ($0.1455$).

---

## 2. Literature Context (Opened Sources)

- **`arXiv:1909.11961v1`** (Cipelletti, Martens & Ramos, *Soft Matter* **16**, 82–93, 2020; PDF opened): Sec. 3 notes failure-time precursors in fuse and spring networks "have only poorly been addressed" and conjectures that their connection to self-organized criticality / scale-free avalanches might preclude micro-fracture precursors.
- **`arXiv:2005.03514v1`** (Biswas, Castellanos & Zaiser, *Sci. Rep.* **10**, 2020; PDF opened): Random Forest creep forecasting on 2D mesoscale elastoplastic damage acoustic emissions (not a fuse or spring network).
- **`arXiv:2208.06923v1`** (Hiemer, Moretti, Zapperi & Zaiser, *Forces in Mechanics*, 2022; PDF read in full): Closest prior RFM study. Uses specialized anisotropic networks ($L^2$ vertical + $C<L$ horizontal cross-links, RFN vs shuffled HFN), KMC Arrhenius activation, Random Forests on `{t, V, total damage, max line damage}` (Set 1) and `{t, V, total damage, max crack size}` (Set 2) against univariate static/dynamic mean/median baselines. Does *not* verify scale-free avalanche distributions (concludes "RFMs are too brittle – there are not enough events to calculate a sensible time dependent event rate"), omits event-timing/waiting-time/rank-persistence/avalanche-size/clustering features from RFM, and finds global voltage dominates.
- **`arXiv:2507.00661v2`** (Verano-Espitia, Mäkinen, Alava & Weiss, *Phys. Rev. E*, Dec 2025 v2; PDF opened): Paper creep experiments + mean-field DFBM with sample-to-sample scale perturbation $\eta_k \sim \mathcal{N}(0, \sigma_\eta^2)$. Reports lognormal $t_j$ and rank persistence $t_f \sim t_j^{\theta_j}$ when $\sigma_\eta > 1/\sqrt{N}$, vanishing as $\sigma_\eta \to 0$. Not a finite-dimensional network; no spatial damage localization or scale-free avalanche verification.
- **`arXiv:2603.16419v2`** (Verano-Espitia, Mäkinen, Alava & Weiss, Mar 2026; PDF opened): Online Bayesian inference of evolving barriers from AE event times on the 39 paper experiments from `2507.00661`. No finite-dimensional fuse/spring network or spatial features.
- **Abstract-only checked via arXiv abs/API:** `arXiv:1711.05802v1` (Moretti et al. 2018, hierarchical RFN generic scale invariance), `arXiv:2402.14747v1` (Kanuri, Roy & Biswas 2024, Gini/Kolkata indices in mean-field FBM), `arXiv:2409.01766v2` (Verano-Espitia et al., *PRE* **110**, 064133, 2024, effective temperature from quenched disorder), `arXiv:2508.13367` (Hiemer et al. 2025, mean-field thermal FBM lifetime asymptotics), `arXiv:2603.24081v1` (Lei & Sornette, Mar 2026, primary-creep duration vs $t_f$), `arXiv:2611.27581v1` (Chouzouris & Dias, Nov 2026, quasistatic RFM process-zone vs Bazant SEL lengthscales).

---

## 3. Models, Numerical Solvers, and Verification

### 3.1 2D Alternating-Diamond RFN (`rfm_sim.cpp`, `rfm_fast.cpp`)
- **Lattice:** $L$ columns (periodic in $x$) $\times$ $(L+1)$ rows ($y=0,\dots,L$), $N_b = 2L^2$ unit-conductance bonds at $\pm 45^\circ$, $N_{\text{int}} = L(L-1)$ interior nodes. Bottom busbar $y=0$ grounded ($V=0$), top busbar $y=L$ at $V(t) = I_{\text{load}}/G(t)$ enforcing constant external current $I_{\text{load}} = f \langle I_p(L) \rangle$ calibrated from an independent 200-sample batch (seed offset `900000000 + L*100000`, disjoint from all run seeds). Note: realistic constant $I_{\text{load}}$ does *not* leak the sample's own $I_p$; `--sample-ip 1` is included separately as a strength-controlled diagnostic.
- **Disorder:** Weibull CDF $1 - \exp(-(\theta/\theta_0)^k)$ with $\theta_0 = \text{scale}/\Gamma(1+1/k)$ so $\langle \theta \rangle = 1$ (default `scale=1`, or `scale ~ N(1, eta^2)` clamped $\ge 0.2$ for the $\eta=0.05$ bridge), Lognormal($\sigma=1.5$, mean $1$), and $k=100$ uniform-threshold limit.
- **Creep dynamics:** Exact Bortz–Kalos–Lebowitz KMC. At each step, if any surviving backbone bond has $|I_e| \ge \theta_e$, all overloaded bonds break simultaneously in cascade waves until stability or top-to-bottom disconnection (`G <= 1e-10` or BFS failure). Otherwise, each surviving bond fails at rate $\nu_e = \exp(-(\theta_e - |I_e|)/T)$ (log-shifted to prevent overflow/underflow at low $T$), drawing $\Delta t \sim \mathrm{Exp}(\sum_e \nu_e)$. Avalanche size $s = 1 + n_{\text{cascade}}$ counts the triggering bond plus ensuing athermal failures; the final catastrophic failure avalanche is excluded from $P(s)$ statistics.
- **Exact linear solvers:**
  - `rfm_sim.cpp` ($L\le 32$): Exact Fourier-space real-symmetric tridiagonal Green's function $G_0$ (`max |A0 G0 - I| = 3.89e-16` at $L=6$, `8.67e-16` at $L=8$, `1.36e-15` at $L=12$) + exact incremental SPD rank-1 inverse update $A_k^{-1} = A_{k-1}^{-1} + w_k w_k^T$ with topological bridge/dead-island BFS handling. Verified against dense Cholesky: `max_ierr = 3.52e-15`, `max_res = 3.73e-15` ($L=12$).
  - `rfm_fast.cpp` ($L=48, 64$): Interleaved cylinder ordering ($x \mapsto p(x)$ giving exact periodic bandwidth `kd = L + 2`) + LAPACK `dpbtrf`/`dpbtrs` refactorized every $K_{\text{reb}}$ removals + cache-resident rank-1 Woodbury update. Verified against dense Cholesky (forcing refactor every 5 steps, run for $L \le 12$): `max_ierr = 1.55e-15` ($L=12$), `max_res = 2.55e-15` ($L=16$). Across all production RFN runs, `max_res <= 1.13e-13` (`<= 7.44e-15` at $L=64$).

### 3.2 Mean-Field Control (`--model dfbm` in `rfm_sim.cpp`/`rfm_fast.cpp`)
Equal-load-sharing Democratic Fiber Bundle Model with identical fiber count $N = 2L^2 = 2048$, threshold distribution, $T=0.05$, load fraction $0.85 \langle F_p\rangle$, and KMC Arrhenius rule ($\sigma = F/n_{\text{alive}}$). Here $G = 2\,n_{\text{alive}}/N = 2(1 - n_{\text{broken}}/N)$, so global conductance is strictly affine in `n_broken` (zero spatial localization).

### 3.3 2D Triangular Central-Force Spring Network (`spring_sim.cpp`)
Small-strain linearized central-force triangular lattice ($k_{\text{el}}=1$, rest length $1$, periodic in $x$, bottom clamped $u=0$, top pulled uniformly $u_x=0, u_y=\Delta$ at constant tensile force $F = 0.80\langle F_p\rangle$). Only positive tensile extensions $e_b > 0$ reduce barriers: $\nu_b = \exp(-(\theta_b - \max(0, e_b))/T)$; instantaneous rupture at $e_b \ge \theta_b$. Interleaved bandwidth `kd = 2L + 5`, `dpbtrf` pivot guard $L_{jj} < 10^{-5}$ for rigidity loss, normalized $G = 2 K_{\text{eff}}/K_0$ (`K_0 = 1.5` exact). Selftest ($L=8$, refactor every 5 steps): `max_res = 1.76e-15`, $K_{\text{eff}} = -8.73\times 10^{-15}$ at failure. Production runs ($L=16,24,32$): `max_res <= 5.63e-15`.

*(Minor implementation note: in `analyze_v2.py`, `G_1d` divides intact row bonds by `2L` rather than `3L` for the triangular spring lattice; since `n_layer ~ 13 << 48 = 2L` at $L=24$ it never clips, and tree/spatial features remain unaffected.)*

### 3.4 Strictly Causal Features & Leak-Free Evaluation (`analyze_v2.py`, `deep_diag.py`, `fit_powerlaw.py`)
- **Power-law verification:** Discrete Hurwitz-zeta MLE $\hat{\tau}$ with $s_{\min}$ minimizing the exact two-sided discrete KS distance $\max_v \max(|F_{\text{emp}}(v)-F_{\text{mod}}(v)|, |F_{\text{emp}}(v-1)-F_{\text{mod}}(v-1)|)$, Vuong log-likelihood ratio tests vs. discrete exponential ($z_{\text{exp}}$) and discrete-interval lognormal ($z_{\text{ln}}$), and exponentially truncated power-law cutoff $s_c(L)$.
- **Target & split:** Predict remaining log-life $y = \ln(t_f - t)$ right after each non-final thermal event $j$ (so $t_f - t > 0$ strictly) using **5-fold `GroupKFold` grouped by `sample_id`** (zero sample overlap between train and test), weighted equally per sample (`1/n_events_i`). We also evaluate **strictly causal calendar-time checkpoints $t_q$** ($q \in \{0.1, 0.25, 0.5, 0.75\}$ quantiles of full-dataset $t_f$ defining a global scalar timestamp grid — zero sample-level feature leakage — taking the last event $\le t_q$ for every surviving sample $t_f > t_q$), **horizon AUROC** ($t_f - t \le 0.5\,t_{\text{med}}$; note `deep_diag.py:127` fits `LogisticRegression` unweighted, whereas headline `auroc_from_reg = 0.769` comes from sample-weighted HGB regression), and Hiemer et al.'s linear-space error score $s_{\text{ML}} = 1 - e_{\text{ML}}/e_{\text{dynmed}}$.
- **Regularization:** To prevent overfitting on correlated event rows (an unregularized depth-6 HGB diagnostic on 375 samples dropped from `MACRO_V = 0.3224` to `FULL = 0.1903`!), all primary HGB models in `analyze_v2.py` (`fss_L*_hgb.json`) use strong sample-scale regularization: `max_iter=100, max_depth=3, lr=0.05, l2=40.0, min_samples_leaf=max(200, int(0.8*n_samples))`. `deep_diag.py:eval_fast_hgb` (used in `sweeps_controls.json`, `multiload_L32.json`, and `spring_summary.json`) uses `max(120, int(0.7*n_samples))`, while `eval_oracle_ceiling` (`diag_fss.json`, `oracle_matched.json`) uses `max_iter=120, max_depth=4, l2=20.0, min_samples_leaf=max(120, int(0.7*n_samples))`, which lifts `MACRO_V` by `+0.0090/+0.0151/+0.0614` at `L=32/48/64` relative to `analyze_v2.py`; therefore `fig4(b)` compares all four bars strictly inside `oracle_matched.json` (matched hyperparameters). Paired sample-level bootstrap ($800$–$1{,}000$ resamples) provides standard errors on $\Delta R^2_B$ and $\Delta R^2_V$.
- **Feature families (all strictly causal up to event $j$):**
  - `BASE_LT` (3): `I_load, t, log_t`.
  - `COUNT` (3 + 3): `n_ev, n_broken, damage_frac`.
  - `TIMING` (3 + 16): `log_t1, log_t_over_t1, log_dt_last/mean/min/max/over_mean, ldt_mean/std, dt_cv, log_rj, log_rj_j, log_rate5/10, log_rate_ratio5, dt_slope_logj`.
  - `AVAL_ONLY` (3 + 12): `log_s_last, log_s_max, s_mean, s_std, s_gt1/ge3/ge10_frac, s_r5_mean, s_r10_mean, log_s_r5_max, s_gini, s_kg_gap` (Gini–Kolkata gap $k-g$ inspired by `2402.14747`).
  - `SPACE_ONLY` (3 + 20, no `n_broken` explicitly, no $G$): exact periodic-wrapped DSU crack clusters (`max_cl_size, max_cl_dx_frac, max_cl_dx_lig, max_cl_dy_frac, second_cl_size, n_clusters, cl_suscept`), fracture-mechanics compliance proxy `sum_cl_dx2_L2` $= \sum_c (\Delta x_c/L)^2$, 1D series-layer conductance loss `G1d_log_loss`, `max_layer_frac, max_layer2_frac`, plus 9 scale-free localization ratios `SPACE_NORM` (`max_cl_loc_ratio, max_cl_aspect, layer_ipr_norm, layer_ent_norm, max_col_frac, max_box_frac, nn_frac, r5_dist_L, trig_in_maxcl`).
  - `HIST_NO_V`: `BASE_LT + COUNT + TIMING + AVAL + SPACE` (no $G, V$).
  - `MACRO_V_STAT` (10): `BASE_LT + {G, V, dG, frac_dG, V_ratio, log_V_ratio, log_dG}`.
  - `MACRO_V` (13): `MACRO_V_STAT + {log1p_dVdt_last, log1p_dVdt_5, log1p_dVdt_10}`.
  - `FULL` (64): union of all features.

---

## 4. Results

### 4.1 Verified Scale-Free Avalanches Across $L=16$–$64$ (`fss_avalanche_pl.json`)
Main 2D diamond RFN regime: Weibull $k=1.0$, $T=0.05$, $I = 0.85 \langle I_p(L)\rangle$, $\eta=0$. (Note: `n_ok` below counts `imm_fail==0 & ev_count>1`; $L=32$ has $1{,}120$ non-immediate failures of which $8$ had exactly $1$ thermal event and $0$ non-final avalanches, leaving $1{,}112$ multi-event trajectories in `sweeps_controls.json`.)

| $L$ | $n_{\text{ok}}/n$ | $n_{\text{aval}}$ | $f_{s>1}$ | $s_{\max}$ | $n_{\ge 30}$ | $s_{\min}$ | $\hat{\tau}\pm\text{SE}$ | KS | Decades | $z_{\text{exp}}$ | $z_{\text{ln}}$ | $s_c(L)$ | $\hat{\tau}_{\text{early}}$ | $\hat{\tau}_{\text{late}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | 851/1000 | 28,135 | 0.146 | 34 | 1 | 1 | 3.107±0.015 | 0.0084 | 1.53 | +20.4 | −5.6 | (∞) | 3.102±0.019 | 2.844±0.150 |
| 24 | 885/1000 | 57,088 | 0.150 | 74 | 21 | 2 | 2.779±0.020 | 0.0100 | 1.57 | +12.9 | −3.5 | 37.1 | 2.864±0.026 | 2.451±0.058 |
| 32 | 1120/1200 | 122,506 | 0.150 | 74 | 55 | 2 | 2.786±0.014 | 0.0054 | 1.57 | +22.0 | −4.6 | 64.6 | 2.855±0.017 | 2.435±0.043 |
| 48 | 580/600 | 139,731 | 0.143 | 92 | 88 | 3 | 2.766±0.020 | 0.0053 | 1.49 | +14.9 | −2.5 | 79.9 | 2.878±0.017 | 2.428±0.042 |
| 64 | 246/250 | 104,687 | 0.141 | 126 | 80 | 3 | 2.757±0.023 | 0.0043 | 1.62 | +12.9 | −1.6 | 162.6 | 2.891±0.020 | 2.293±0.066 |

Key checks (see `fig1_avalanches_fss.png`): (i) integrated exponent converges tightly to $\hat{\tau} \approx 2.76 \pm 0.02$ (classic 2D RFN integrated value $\approx 2.75$); (ii) discrete KS falls monotonically to `0.0043` at $L=64$; (iii) exponential is rejected at $z_{\text{exp}} = +12.9$ to $+22.0$, while the modest finite-size lognormal preference shrinks monotonically ($z_{\text{ln}}: -5.6 \to -4.6 \to -2.5 \to -1.6$) as the truncated-PL cutoff grows $s_c(L): 37.1 \to 64.6 \to 79.9 \to 162.6$ ($\propto L^{1.36}$ on $L=24\text{--}64$; observed $s_{\max}: 34 \to 126$); (iv) in the late approach to failure ($t/t_f \ge 0.9$), the exponent softens from $\approx 2.88$ (early) to $2.45 \to 2.29$. Immediate-failure fraction falls steeply with $L$ (`14.9% -> 11.5% -> 6.7% -> 3.3% -> 1.6%`).

![Avalanche FSS](figures/fig1_avalanches_fss.png)

### 4.2 Finite-Size Scaling of Remaining-Life Predictability (`fss_L*_hgb.json`, `diag_fss.json`)
Out-of-sample $R^2_{\log}$ (5-fold `GroupKFold`, strongly regularized HGB; paired bootstrap SE in parentheses for $\Delta R^2_B = R^2 - R^2_{\text{BASE\_LT}}$):

| Feature set | $L=16$ | $L=24$ | $L=32$ | $L=48$ | $L=64$ |
|---|---:|---:|---:|---:|---:|
| `BASE_LT` | 0.1438 | 0.1031 | 0.0890 | 0.0131 | 0.0233 |
| `TIMING` ($\eta=0$) | 0.1476 (+0.004±0.004) | 0.1105 (+0.007±0.005) | 0.0916 (+0.003±0.005) | 0.0004 (−0.013±0.005) | 0.0214 (−0.002±0.016) |
| `COUNT` | 0.2377 (+0.094±0.011) | 0.2302 (+0.127±0.013) | 0.1996 (+0.111±0.013) | 0.1157 (+0.103±0.013) | 0.1096 (+0.086±0.013) |
| `AVAL_ONLY` | 0.1885 (+0.045±0.007) | 0.1690 (+0.066±0.008) | 0.1458 (+0.057±0.007) | 0.1130 (+0.100±0.012) | **0.1519 (+0.129±0.029)** |
| `AVAL` (`+COUNT`) | 0.2514 (+0.108±0.011) | 0.2458 (+0.143±0.013) | 0.2166 (+0.128±0.013) | 0.1472 (+0.134±0.015) | **0.1954 (+0.172±0.029)** |
| `SPACE_ONLY` | 0.2351 (+0.091±0.012) | 0.2266 (+0.123±0.014) | 0.2017 (+0.113±0.013) | 0.1269 (+0.114±0.016) | 0.1249 (+0.102±0.034) |
| `SPACE_ONLY − shuffled` | +0.0067 | +0.0131 | +0.0105 | **+0.0387** | **+0.0396** |
| `COUNT+SPACE_NORM − shuf.` | +0.0003 | +0.0030 | +0.0030 | +0.0148 | **+0.0260** |
| `HIST_NO_V` | 0.2549 (+0.111±0.012) | 0.2484 (+0.145±0.014) | 0.2218 (+0.133±0.014) | 0.1604 (+0.147±0.018) | **0.1934 (+0.170±0.039)** |
| `MACRO_V_STAT` ($G, V$) | 0.2908 (+0.147±0.012) | 0.2937 (+0.191±0.016) | 0.2753 (+0.186±0.015) | 0.2125 (+0.199±0.019) | **0.2582 (+0.235±0.024)** |
| `MACRO_V` ($+dV/dt$) | 0.3012 (+0.157±0.012) | 0.3014 (+0.198±0.016) | 0.2754 (+0.186±0.015) | 0.2133 (+0.200±0.018) | 0.2474 (+0.224±0.023) |
| `FULL` ($\Delta R^2_V$ vs `MV`) | 0.2912 (−0.010±0.003) | 0.2964 (−0.005±0.003) | 0.2708 (−0.005±0.004) | 0.2022 (−0.011±0.007) | 0.2388 (−0.009±0.023) |
| Mean $N_{\text{th}}$ / $N_{\text{brok}}$ | 34.8 / 145.3 | 66.0 / 293.8 | 111.2 / 492.7 | 241.9 / 1042.0 | 426.6 / 1788.7 |
| $\rho(I_p, \ln t_f)$ | 0.843 | 0.812 | 0.801 | 0.773 | 0.766 |

*(At `L=64`, `MACRO_V_STAT=0.2582` exceeds `MACRO_V=0.2474` by `+0.0108±0.0041` because noisy finite-difference `dV/dt` adds variance at `n=246`.)* An interactive (unarchived stdout-only) Random Forest cross-check at $L=32$ reproduced the same hierarchy (`BASE_LT=0.0877`, `TIMING=0.0942`, `AVAL_ONLY=0.1483`, `SPACE_ONLY=0.1952`, `COUNT=0.2173`, `HIST_NO_V=0.2193`, `MACRO_V_STAT=0.2806`, `MACRO_V=0.2840`, `FULL=0.2727`; not archived in `results/` — all headline claims rely solely on archived JSONs).

**Single-feature `dR2_B` scan (`diag_fss.json`)** isolates the physical mechanism (see `fig2_fss_predictability.png`):
- `G` / `log_V_ratio` / `frac_dG`: `+0.1790` ($L=32$) $\to +0.1901$ ($L=48$) $\to +0.2136$ ($L=64$).
- `s_mean`: `+0.0480` $\to +0.0880$ $\to$ **`+0.1369`**; `s_kg_gap`: `+0.0508` $\to +0.0868$ $\to$ **`+0.1286`**; `s_gini`: `+0.0500` $\to +0.0854$ $\to$ **`+0.1259`**; `s_std`: `+0.0466` $\to +0.0830$ $\to$ **`+0.1175`**.
- `cl_suscept`: `+0.0916` $\to +0.1102$ $\to +0.0976$; `G1d_log_loss`: `+0.1019` $\to +0.0947$ $\to +0.0812$; `n_broken`: `+0.1008` $\to +0.0912$ $\to +0.0758$.

**Oracle ceiling, surviving-sample checkpoints, and AUROC (`diag_fss.json`, `fig4`):**
- Adding the sample's hidden $T=0$ peak strength $I_p$ under strictly matched hyperparameters (`oracle_matched.json`: `max_iter=120, max_depth=4, l2=20, min_samples_leaf=max(120, int(0.7*n))`) gives `ORACLE_Ip_V_d = 0.4844` ($L=32$), `0.4244` ($L=48$), `0.4652` ($L=64$), vs. `MACRO_V = 0.2844, 0.2284, 0.3088`, `HIST_NO_V = 0.2228, 0.1632, 0.2010`, and `BASE_LT = 0.0889, 0.0126, 0.0236`. Thus `MACRO_V` captures **`49.4% -> 52.4% -> 64.6%`** (and `HIST_NO_V` captures `33.9% -> 36.6% -> 40.2%`) of oracle-accessible variance above `BASE_LT`.
- At the half-life calendar-time checkpoint $t_{0.5}$ (all surviving samples $t_f > t_{0.5}$), `fss_L{32,48,64}_hgb.json` `MACRO_V` rises `0.244` ($L=32, n=556$) $\to$ `0.311` ($L=48, n=290$) $\to$ `0.393` ($L=64, n=123$). In the dedicated nonlinear-residual diagnostic (`nl_resid_q50.json`, `max_iter=60, l2=20`), `OOF_R2(MACRO_V)` is `0.242 -> 0.309 -> 0.387` while residual Spearman correlation with $I_p$ drops `+0.423 (p=1.5e-25) -> +0.382 (p=1.6e-11) -> +0.232 (p=0.0098)`. All remaining single-feature correlations against the nonlinear `HGB(MACRO_V)` residual at $t_{0.5}$ are modest ($|\rho| \le 0.19$, uncorrected $p \ge 0.034$: `layer_ent_norm=+0.088`, `layer_ipr_norm=-0.085` at $L=32$; `max_box_frac=-0.124` at $L=48$; `n_clusters=-0.191, max_col_frac=-0.191, s_std=-0.176` at $L=64$).
- **Imminent-failure AUROC** ($t_f - t \le 0.5\,t_{\text{med}}$, from negative predicted $\ln(t_f-t)$): at $L=64$, `BASE_LT=0.526`, `COUNT=0.683`, `SPACE_ONLY=0.686`, `AVAL_ONLY=0.687`, `HIST_NO_V=0.720`, `MACRO_V=0.769` (`logreg`: `0.783`, `SPACE_ONLY`: `0.745`, `BASE_LT`: `0.506`). Linear-space Hiemer score $s_{\text{ML}}$ vs. dynamic median (`e_dm/tf = 3.672, 2.197, 2.108`) gives `BASE_LT = +0.784, +0.625, +0.641` because predicting $\exp(\widehat{\ln(t_f-t)})$ strongly improves on the outlier-sensitive dynamic median even before adding damage features (`MACRO_V` reaches `+0.683` at $L=64$); hence log-space $R^2_{\log}$, `sMAE_log`, and threshold-free AUROC provide far sharper discrimination.

![FSS Predictability](figures/fig2_fss_predictability.png)

### 4.3 Multi-Load Pooled Benchmark (`multiload_L32.json`)
Pooling $L=32$ Weibull $k=1.0, T=0.05$ across $f \in \{0.60, 0.70, 0.80, 0.85\}$ (`2,305` unseen realizations, `431,502` events, `std(y_log)=1.534`; unbalanced load counts `400/400/393/1112`, comment `# Subsample 350` in `deep_diag.py` not applied) directly tests predictive gain over a `(load, t)` baseline:
- `BASE_LT`: $0.4458$; `TIMING`: $0.4466$ ($+0.0009\pm 0.0017$); `SPACE_NORM`: $0.4888$ ($+0.0430\pm 0.0045$); `AVAL_ONLY`: $0.4915$ ($+0.0458\pm 0.0040$); `COUNT`: $0.4997$ ($+0.0539\pm 0.0049$); `SPACE_ONLY`: $0.5148$ ($+0.0690\pm 0.0058$); `AVAL`: $0.5243$ ($+0.0786\pm 0.0057$); `HIST_NO_V`: $0.5351$ ($+0.0893\pm 0.0064$, $14.0\sigma$); `MACRO_V_STAT`: $0.5658$ ($+0.1201\pm 0.0064$); `MACRO_V`: $0.5725$ ($+0.1267\pm 0.0062$); **`FULL`: `0.5766` ($+0.1308\pm 0.0067$; $\Delta R^2_V = +0.0041\pm 0.0014$, $2.9\sigma$ over `MACRO_V`)**.

### 4.4 Parameter Sweeps, Disorder Generality, and Mechanism Controls (`sweeps_controls.json`)

| Case ($L=32$ unless noted) | $n_{\text{ok}}/n$ | $f_{s>1}$ | $s_{\max}$ | $\hat{\tau}$ | `BASE` | `CNT` | `TIM` | `AVL` | `SPC` (`S-Sh`) | `HIST` | `MVst` | `MV` | `FULL` | $\rho(I_p,t_f)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `load_f0.60` | 400/400 | 0.047 | 19 | 4.55 | 0.077 | 0.164 | 0.089 | 0.159 | 0.155 (+0.020) | 0.212 | 0.331 | 0.364 | 0.358 | +0.695 |
| `load_f0.70` | 400/400 | 0.078 | 49 | 3.38 | 0.021 | 0.116 | −0.004 | 0.160 | 0.121 (+0.042) | 0.209 | 0.299 | 0.323 | 0.313 | +0.757 |
| `load_f0.80` | 393/400 | 0.121 | 56 | 2.92 | 0.057 | 0.161 | 0.044 | 0.179 | 0.179 (+0.047) | 0.228 | 0.275 | 0.280 | 0.274 | +0.826 |
| `load_f0.85` (main) | 1112/1200 | 0.150 | 74 | 2.79 | 0.089 | 0.200 | 0.091 | 0.146 | 0.202 (+0.011) | 0.223 | 0.275 | 0.275 | 0.269 | +0.801 |
| `temp_T0.01` | 368/400 | 0.106 | 47 | 2.91 | 0.246 | 0.342 | 0.259 | 0.323 | 0.338 (+0.032) | 0.365 | 0.385 | 0.410 | 0.402 | +0.857 |
| `temp_T0.02` | 368/400 | 0.117 | 52 | 2.87 | 0.178 | 0.279 | 0.185 | 0.246 | 0.270 (+0.020) | 0.298 | 0.327 | 0.354 | 0.352 | +0.845 |
| `temp_T0.10` | 368/400 | 0.173 | 67 | 2.61 | 0.083 | 0.160 | 0.098 | 0.128 | 0.162 (+0.036) | 0.176 | 0.190 | 0.213 | 0.206 | +0.738 |
| `temp_T0.20` | 367/400 | 0.189 | 88 | 2.52 | 0.013 | 0.135 | 0.009 | 0.044 | 0.139 (+0.030) | 0.140 | 0.168 | 0.170 | 0.156 | +0.685 |
| `dis_wk0.5` | 333/400 | 0.138 | 85 | 2.55 | 0.070 | 0.149 | 0.058 | 0.086 | 0.115 (−0.003) | 0.115 | 0.170 | 0.171 | 0.144 | +0.751 |
| `dis_wk2.0` | 395/400 | 0.133 | 45 | 3.25 | 0.015 | 0.152 | 0.004 | 0.138 | 0.186 (+0.054) | 0.210 | 0.252 | 0.257 | 0.257 | +0.734 |
| `dis_wk4.0` | 397/400 | 0.097 | 22 | 3.66 | 0.008 | 0.139 | 0.006 | 0.159 | 0.211 (+0.094) | 0.221 | 0.241 | 0.251 | 0.247 | +0.621 |
| `dis_wk100.0` (unif.) | 0/400 | — | — | — | — | — | — | — | — | — | — | — | — | — |
| `ln1.5_L32` | 466/500 | 0.178 | 107 | 2.59 | 0.015 | 0.125 | 0.016 | 0.091 | 0.119 (+0.019) | 0.135 | 0.188 | 0.189 | 0.183 | +0.732 |
| `ln1.5_L48` | 196/200 | 0.171 | 107 | 2.57 | 0.034 | 0.136 | 0.002 | 0.129 | 0.157 (+0.067) | 0.157 | 0.210 | 0.217 | 0.199 | +0.626 |
| `ctrl_sampleIp` | 500/500 | 0.159 | 76 | 2.66 | 0.027 | 0.059 | 0.033 | 0.071 | 0.065 (+0.008) | 0.091 | 0.100 | 0.110 | 0.120 | −0.177 |
| `ctrl_eta0.05` | 466/500 | 0.136 | 97 | 2.82 | 0.130 | 0.295 | 0.116 | 0.203 | 0.299 (+0.022) | 0.307 | 0.357 | 0.356 | 0.345 | +0.836 |
| `dfbm_eta0` | 500/500 | 0.065 | 41 | 3.29 | 0.248 | 0.762 | 0.626 | 0.522 | n/a | 0.808 | 0.761 | 0.815 | 0.820 | +0.927 |
| `dfbm_eta0.05` | 499/500 | 0.075 | 78 | 3.16 | 0.011 | 0.765 | 0.372 | 0.427 | n/a | 0.801 | 0.765 | 0.815 | 0.820 | +0.983 |

Notable physical insights (see `fig3_mechanisms_sweeps.png`):
- **Temperature trend:** Total `R2_log(MACRO_V)` falls monotonically with $T$ (`0.410 -> 0.170`) because thermal fluctuations weaken the link to static quenched peak strength (`rho(Ip, tf): 0.857 -> 0.685`), opposite in sign to `2208.06923` (whose very low event counts at low $T$ starved the model). Meanwhile, avalanche fraction rises (`0.106 -> 0.189`) and $\hat{\tau}$ softens (`2.91 -> 2.52`).
- **Disorder trend & uniform limit:** Narrowing disorder ($k: 0.5 \to 4.0$) sharpens crack localization (`S-Sh: -0.003 -> +0.094`) and makes `HIST_NO_V` close the gap with `MACRO_V_STAT` (`0.221` vs `0.241` at $k=4.0$). At $k=100$ (uniform thresholds), every single realization fails on its very first thermal bond break (`mean_nth = 1.00`, `0/400` multi-event samples — exact brittle nucleation limit, zero precursory information).
- **Lognormal($\sigma=1.5$) replication:** At $L=32 \to 48$ ($\hat{\tau}=2.59 \to 2.57$, $s_{\max}=107$), `AVAL_ONLY` rises `0.091 -> 0.129` and spatial shuffle excess jumps `+0.019 -> +0.067` (3.5×), replicating every FSS feature of Weibull $k=1.0$.
- **Strength control (`I = 0.85 I_p^sample`):** Even after completely removing static peak-strength variation (`rho(Ip, tf) = -0.177`), `AVAL_ONLY` (`0.071`) beats `COUNT` (`0.059`) and `SPACE_ONLY` (`0.065`), `HIST_NO_V` (`0.091`) recovers $91\%$ of `MACRO_V_STAT` (`0.100`), and `FULL` (`0.120`) edges `MACRO_V` (`0.110`, $+0.010\pm 0.007$).
- **Rank persistence bridge to `2507.00661` (`rank_persistence_extended.json`):** At $L=32$ RFN, $\eta=0$ gives $\rho(t_j, t_f) = [-0.029, -0.038, -0.007, +0.010, -0.006, +0.140]$ for $j=[1,5,10,20,50,100]$ (null through $j=50$), whereas $\eta=0.05$ switches on rank persistence: $[-0.027, +0.010, +0.065, +0.100, +0.207, +0.278]$. In Weibull-$k=1$ DFBM, single-event noise ($\mathrm{std}(\ln t_1) = 1.26$) masks $j=1\text{--}50$ even at $\eta=0.05$, though $\eta=0.05$ inflates $\mathrm{std}(\ln t_f)$ from $0.608$ to $1.483$ and raises $j=200$ from $+0.307$ to $+0.450$.
- **DFBM vs. 2D RFN:** In DFBM, `COUNT = MVst` ($0.762$ vs $0.761$) identically, `TIMING` scores $+0.36$–$0.38$ above `BASE_LT`, and `MACRO_V` reaches $0.815$ ($R^2_{\log}$). Spatial stress redistribution in 2D RFN both suppresses `TIMING` and breaks the equivalence between `COUNT` and global conductance $G(t)$.

![Sweeps and Controls](figures/fig3_mechanisms_sweeps.png)

### 4.5 2D Triangular Central-Force Spring Network (`spring_summary.json`)
Vector-elasticity check ($k=1.0, T=0.05, F = 0.80\langle F_p(L)\rangle$, `max_res <= 5.63e-15`):

| $L$ | $n_{\text{ok}}/n$ | $f_{s>1}$ | $s_{\max}$ | $n_{\ge 30}$ | $\hat{\tau}\pm\text{SE}$ (KS, $z_{\text{exp}}$) | `BASE` | `CNT` | `TIM` | `AVL` | `SPC` (`S-Sh`) | `HIST` | `K_eff` | `MV` | `FULL` |
|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | 264/300 | 0.153 | 41 | 3 | 2.781±0.042 (0.0099, +6.5) | 0.046 | 0.134 | 0.032 | 0.104 | 0.152 (+0.066) | 0.173 | 0.176 | 0.197 | 0.196 |
| 24 | 240/250 | 0.159 | 59 | 8 | 2.980±0.016 (0.0123, +17.7) | 0.018 | 0.122 | −0.017 | 0.059 | 0.118 (+0.012) | 0.110 | 0.177 | 0.184 | 0.146 |
| 32 | 234/250 | 0.152 | 72 | 23 | 2.676±0.023 (0.0051, +11.5) | 0.021 | 0.092 | 0.017 | **0.103** | **0.114 (+0.030)** | **0.143** | **0.145** | 0.148 | 0.149 |

At $L=32$ ($\hat{\tau}=2.676\pm 0.023$, $\mathrm{KS}=0.0051$, $s_c=60.2$), every RFN conclusion replicates identically: `TIMING` is null ($0.0172$ vs $0.0213$), `AVAL_ONLY` ($+0.0821\pm 0.0212$) and `SPACE_ONLY` ($+0.0928$, shuffle excess $+0.0297$) both exceed `COUNT` ($+0.0707\pm 0.0213$), and `HIST_NO_V` ($0.1426$, $+0.1213\pm 0.0282$) recovers $98\%$ of global stiffness `K_eff` ($0.1455$).

![Checkpoints, Oracle, and Spring Network](figures/fig4_checkpoints_oracle_spring.png)

---

## 5. Limitations & Open Questions

1. **Avalanche scaling range & lognormal comparison:** Non-final avalanches at $L=64$ span 1.62 decades (`[3, 126]`, $s_c=162.6$, `n>=30=80`) with `KS=0.0043` and $z_{\text{exp}}=+12.9$, while finite-size curvature leaves a shrinking preference for lognormal ($z_{\text{ln}}=-4.6 \to -2.5 \to -1.6$). Larger $L \ge 128$ (and 3D networks) remain to verify asymptotic $L\to\infty$ behavior of both $s_c(L)$ and the rising `AVAL_ONLY` / `SPACE − shuf` curves.
2. **Feature-representation ceiling vs. `G(t)`:** We evaluated 64 physically motivated causal scalar features with regularized HGB/RF; end-to-end graph neural networks or sequence transformers acting on the full broken-bond graph $\{(t_k, b_k)\}$ were not tested (though $G(t)$ itself is already an exact PDE functional of the broken-bond graph, leaving residual correlation $\rho(I_p, \text{res}) = +0.232$ at $L=64$ driven by the *unbroken* threshold landscape ahead of the crack).
3. **Architecture & constitutive rules:** Hierarchical RFNs (`1711.05802`), beam/bond-bending networks, thermal-fatigue or power-law barrier exponents $E \propto (\theta - I)^{3/2}$, and experimental acoustic-emission/DIC datasets remain open.
4. **Weakest numerical step:** `L=64` RFN (`n=246`) and `L=32` spring (`n=234`) have wider bootstrap SEs ($\sim 0.02$–$0.039$) than `L=32` RFN (`n=1112`, SE $\sim 0.007$–$0.015$). The `L=64` calibration used `iload=11.1941` from the independent 200-sample benchmark calibration (`Ip_mean = 13.1695`). The `L=32` RFN `temp_T0.10` point shows a modest dip in `MACRO_V_STAT` ($0.190$) relative to $T=0.05$ ($0.275$) and $T=0.20$ ($0.168$), consistent with `n=368` sampling noise ($\mathrm{SE}\approx 0.020$).

---

## 6. Exact Reproduction

```bash
# Fast check (~10 s, 1 CPU core): compiles all 3 C++ solvers, passes machine-precision selftests, regenerates 4 figures
bash submission/PC-003918/run_all.sh --fast

# Full end-to-end reproduction (~45 min, 1 CPU core): runs all FSS, sweep, control, DFBM, and spring simulations + analyses + figures
bash submission/PC-003918/run_all.sh
```
All simulation binaries enforce single-threaded execution (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1`) and use fixed deterministic `xoshiro256**` seeds. Compact outputs reside in `submission/PC-003918/results/` (497 KB, 15 JSONs; note `oracle_matched.json`, `rank_persistence_extended.json`, and `nl_resid_q50.json` are archived supplementary diagnostic JSONs not auto-regenerated by `run_all.sh` full mode) and `submission/PC-003918/figures/` (813 KB, 4 PNGs); total submission size is 1.57 MB (1.61 MB decimal; 1.4 MB allocated).
