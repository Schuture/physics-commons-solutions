# PC-003905: Is the initial plastic strain-threshold exponent 2/3 in isotropic structural glasses?

## 1. Verdict and Scope

**Verdict: `result` (conjecture refuted in the tested fixed-$\gamma=0$, constant-volume quenched 2D glasses; non-universality across spatial dimension, annealing depth, and residual-stress ensemble)**

Using exact Lees-Edwards athermal quasistatic shear (AQS) simulations (`aqs_x1.c`, 6,055 total first-event measurements across 5 production ensembles, 42 data files, 0 failed searches), we test the conjectured universal small-threshold pseudogap $p(x)\propto x^{\theta}$ with $\theta=2/3$ (extreme-value scaling $\langle x_1(N)\rangle \sim N^{-3/5}=N^{-0.600}$, Weibull shape $k=1+\theta=5/3=1.667$) against the mean-field elastoplastic prediction $\theta=1/2$ ($\langle x_1\rangle \sim N^{-2/3}=N^{-0.667}$, $k=3/2=1.500$) and free-$\theta$ / crossover models.

Within the fixed-$\gamma=0$, constant-volume quenched ensembles studied here, **$\theta = 2/3$ is NOT universal** across interactions, dimensions, and annealing histories:

- **2D repulsive $C^2$ IPL ($r^{-12}$, $T_p=0.50$, $N=64\text{--}4096$, $M=1755$):** Both $\theta=2/3$ and $\theta=1/2$ are **strongly refuted** on the main range $N=128\text{--}2048$ ($M=1220$, held-out $N=4096$): WLS mean $\alpha=-0.6875\pm0.0250$ ($z_{2/3}=-3.51$, $z_{1/2}=-0.84$), joint EVT-Weibull $\hat\theta=0.3639\pm0.0258$ ($p_{2/3}=2.1\times10^{-29}$, $p_{1/2}=2.25\times10^{-7}$, $\Delta\ell_{2/3-1/2}=-49.98$), shape-only pooled MLE (free $\lambda_N$) $\hat\theta_{\mathrm{shape}}=0.3287\pm0.0296$ ($\sigma_0$-adjusted $0.3806$, $p_{2/3}=3.13\times10^{-27}$, $p_{1/2}=1.88\times10^{-8}$), collapsed KS $p=0.691$ (free) vs $1.4\times10^{-9}$ ($2/3$) and $0.00826$ ($1/2$). Held-out $N=4096$ ($M=35$): $\langle x_1\rangle=(2.046\pm0.331)\times10^{-3}$ vs free $2.235\times10^{-3}$ ($z=-0.57$), $2/3$: $3.291\times10^{-3}$ ($z=-3.76$), $1/2$: $2.693\times10^{-3}$ ($z=-1.96$).
- **2D repulsive $C^1$ Harmonic spheres ($T_p=0.05$, $N=64\text{--}8192$, $M=1805$):** WLS mean $\alpha=-0.6195\pm0.0226$ ($\theta_{\mathrm{FSS}}=0.614\pm0.059$, $z_{2/3}=-0.86$) does **not** reject $\theta=2/3$ by mean scaling alone; rejection rests on the direct Weibull shape and joint EVT MLE on $N=128\text{--}4096$ ($M=1285$, held-out $N=8192$): $\hat\theta_{\mathrm{joint}}=0.3282\pm0.0234$ ($p_{2/3}=1.26\times10^{-43}$, $p_{1/2}=7.4\times10^{-13}$), $\hat\theta_{\mathrm{shape}}=0.2230\pm0.0266$ ($\sigma_0$-adjusted $0.2526$, $p_{2/3}=7.16\times10^{-54}$; note collapsed KS $p=8.2\times10^{-4}$ because $k$ drifts $1.12\to1.28\text{--}1.40$ across $N$). On the upper range $N=512\text{--}8192$ ($M=555$): $\alpha=-0.6384\pm0.0448$, $\hat\theta_{\mathrm{joint}}=0.3328\pm0.0387$ ($p_{2/3}=2.1\times10^{-16}$, $p_{1/2}=2.5\times10^{-5}$), $\hat\theta_{\mathrm{shape}}=0.2769\pm0.0425$. Held-out $N=8192$ ($M=20$): $(1.094\pm0.204)\times10^{-3}$ vs $2/3$: $1.533\times10^{-3}$ ($z=-2.15$). Independent `p-3243` `seed=9999, M=40` checks show balanced initial-IS basin-split sensitivity (`k=1.454` at `ftol=1e-8, h0=4e-4` vs `1.787` at `ftol=1e-11, h0=2e-4`, 9 up / 9 down with 17/18 initial `e_is` diffs; large `M=40` shape variance).
- **2D attractive $C^2$ 65:35 Kob-Andersen LJ ($T_p=1.00$, $N=128\text{--}512$, $M=290$):** Joint EVT rejects both $\theta=2/3$ and $\theta=1/2$ across $N=128\text{--}512$: $\hat\theta_{\mathrm{joint}}=0.3758\pm0.0589$ ($p_{2/3}=2.2\times10^{-6}$, $p_{1/2}=0.038$), $\hat\theta_{\mathrm{shape}}=0.3534\pm0.0630$ ($p_{2/3}=2.4\times10^{-6}$, $p_{1/2}=0.023$). Per-$N$ $k_{\mathrm{MLE}}$ drifts upward mildly ($1.265\to1.406\to1.557$) across the modest $N$ span, so we flag this as a caveat rather than a standalone refutation.
- **3D repulsive $C^2$ IPL ($r^{-12}$, $T_p=0.50$, $N=64\text{--}2048$, $M=930$):** Exhibits a **significantly larger** exponent than 2D IPL ($\approx 3.0\sigma$ higher in $\hat\theta_{\mathrm{shape}}$). On main range $N=256\text{--}1024$ ($M=350$, held-out $N=2048$): $\alpha=-0.5478\pm0.0698$, $\hat\theta_{\mathrm{joint}}=0.5603\pm0.0606$ ($p_{2/3}=0.0838$, $p_{1/2}=0.315$), $\hat\theta_{\mathrm{shape}}=0.5292\pm0.0634$ ($\sigma_0$-adjusted $0.5722$, $p_{2/3}=0.0337$, $p_{1/2}=0.644$). Including $N=2048$ ($M=380$): $\alpha=-0.5782\pm0.0532$, $\hat\theta_{\mathrm{shape}}=0.5291\pm0.0610$ ($p_{2/3}=0.027$, $p_{1/2}=0.63$). Consistent with $\theta=1/2$, mildly below $\theta=2/3$ (and consistent with the 3D force-shifted KA-LJ scaling $\alpha=-0.66\pm0.02$ in `arXiv:1908.08820v3`).
- **Deeply annealed 2D IPL ($T_p=0.08$, Swap MC `mc=2000`, $N=128\text{--}1024$, $M=530$):** Pure Weibull fails catastrophically ($k_{\mathrm{MLE}}$ plunges from $2.782\to2.430\to2.315\to1.674$ with $N$; $\mathrm{KS\ coll\ }p=0.00108$). A two-term crossover cumulative hazard $F(x)=a x^{1+\theta}+b x^{1+\theta_2}$ improves log-likelihood by $2\Delta\ell=79.7$ ($\Delta\mathrm{BIC}=-73.2$ at fixed $\theta=1/3$, $-71.0$ at $1/2$, $-66.5$ at $2/3$, $-67.2$ free $\hat\theta=0.2654, \hat\theta_2=2.912$). Soft-spot hazard is depleted by $F_{T_p=0.50}(x)/F_{T_p=0.08}(x)=9.89\pm0.56$ across $x\in[0.012,0.025]$ ($\sim 12\times$ prefactor drop at $\theta=1/3$). Right-censored small-$x$ EVT MLE at $x\le0.030$ ($n=105/530$) gives $\hat\theta=0.372\pm0.128$ ($2\Delta\ell_{2/3}=4.65$, $p=0.031$; $2\Delta\ell_{1/2}=0.94$, $2\Delta\ell_{1/3}=0.09$), confirming the crossover mechanism of `arXiv:1806.09134v2` while still favoring $\theta\approx1/3\text{--}0.4$ over $2/3$ below the crossover.

**Crucial ensemble-definition caveat:** Relaxing the finite-$N$ residual shear stress $\sigma_0\sim N^{-1/2}$ to $\sigma_{xy}=0$ (shear-stabilized ensemble, `val_zerosig_2d_ipl_N256`, $M=180$, $\mathrm{SD}(\sigma_0)=1.126\times10^{-5}$) triggers plastic events in **66.1%** of $N=256$ configurations, raises $\langle x_1\rangle$ by $+14.6\%$ ($1.755\times10^{-2}\to2.011\times10^{-2}$, paired Wilcoxon $p=0.00911$), and shifts Weibull shape upward from $k=1.352$ to $k=1.557$ ($\theta_k=0.557\pm0.090$). This closely parallels `arXiv:2104.09181v2` (Krishnan, Ramola & Karmakar 2022), which reported $\theta\approx0.4\to0.45$ between unstrained and shear-stabilized ensembles. Linear $\sigma_0$ regression alone does *not* restore $2/3$ in our fixed-$\gamma=0$ suites ($\theta_{\mathrm{shape}}$ rises only $0.329\to0.381$ in 2D IPL, $0.223\to0.253$ in 2D Harmonic, $0.529\to0.572$ in 3D IPL), so our refutation applies cleanly to the standard fixed-$\gamma=0$ constant-volume quenched ensemble; large-$N$ shear-stabilized ($\sigma_{xy}=0$) FSS remains an explicit open question.

---

## 2. Prior Art and Novelty Check

All eleven cited arXiv preprints below were downloaded and read directly in full HTML (`.tmp/papers_3905/`). One additional bibliographic reference listed in the problem sources (`doi:10.1016/j.jmps.2021.104671`, Ruan, Patinet & Falk, JMPS 2022) was **not** opened and is not quoted.

1. **`arXiv:2610.09619v1`** (Suda, Lerner & Bouchbinder, Oct 2026 — *not* `already_solved`): Studies the anharmonic Hamiltonian mean-field oscillator model $H=\frac12\sum k_i x_i^2+\frac{1}{4!}\sum x_i^4+\sum_{i<j} J_{ij} x_i x_j - f(t)\sum x_i$, proving $p(f_c)\sim f_c^{2/3}$, $\langle f_c\rangle\sim N^{-3/5}$, $p(\Delta U_c)\sim(\Delta U_c)^{1/4}$, and $\langle\Delta U_c\rangle\sim N^{-4/5}$. It explicitly states that while these predictions apply to the mean-field model and are proposed for finite-D glasses, *"they have been neither comprehensively tested nor verified so far."*
2. **`arXiv:1912.10930v2`** / PRE 101, 032130 (Kapteijns, Richard & Lerner, 2020): Derives Eq. (38), *"relative deformation thresholds should follow $p(x)\sim x^{2/3}$, i.e. we predict that $\theta=2/3$, independent of spatial dimension, microscopic details, or glass preparation protocol,"* from cubic nonlinear quasilocalized excitations (NQEs) with $\mathcal{D}(\omega)\sim\omega^4$ and $x\sim\omega^3$.
3. **`arXiv:1806.09134v2`** / PRE 98, 063001 (Lerner, Procaccia, Rainone & Singh, 2018): Introduces the 2D polydisperse $r^{-12}$ soft-sphere model used in our Suites 1 & 4 and proposes the two-term crossover model Eq. (5) $P(x)=c\frac53 x^{2/3}+(1-c)5x^4$, noting explicitly that *"this choice [$\theta=2/3$ which implies $\alpha=-3/5=0.6$] is arbitrary and not relevant to the discussion that follows."*
4. **`arXiv:1509.04907v1`** / PRE 92, 062302 (Hentschel, Jaiswal, Procaccia & Sastry, 2015): Reviews quenched-at-$\gamma=0$ plasticity onset, noting $\eta\approx0.6$ ($\beta\approx-0.62$) in 2D *"without any claim for universality"* alongside scaling Eq. (4) with $\alpha=1/3, \beta=-2/3$ ($\theta=1/2$).
5. **`arXiv:1908.08820v3`** / PNAS 117, 86 (Shang, Guan & Barrat, 2020): Measures first-event/avalanche strain in 2D golden-ratio binary LJ ($N_L:N_S=(1+\sqrt{5})/4$) and 3D 80:20 force-shifted KA-LJ, fitting $\langle\epsilon_\gamma\rangle|_{\gamma=0}\sim N^{-0.66\pm0.02}$ in 3D across thermal histories (matching Lin & Wyart 2016, $\theta\approx1/2$).
6. **`arXiv:1908.01081v4`** / Soft Matter 16, 8940 (Ruscher & Rottler, 2020): Using the frozen-matrix method in 2D binary LJ, reports $\theta=0.61$ (residual stresses) and $\theta=0.65$ (yield strains).
7. **`arXiv:2104.09181v2`** / Soft Matter 18, 3395 (Krishnan, Ramola & Karmakar, 2022): Measures $\Delta\gamma_1$ directly and reports that $\theta$ *"seems to increase from $\theta\approx0.4$ to $\theta\approx0.45$ between the unstrained and shear-stabilized ensembles"* (with $D(\omega_{\min})\sim\omega_{\min}^5$ in shear-stabilized vs $\omega_{\min}^4$ in unstrained ensembles). Our 2D fixed-$\gamma=0$ vs $\sigma_{xy}=0$ results closely corroborate this distinction.
8. **`arXiv:2303.12887v1`** / PRE 108, 044124 (Richard, Kapteijns & Lerner, 2023): Uses nonlinear mode searches to isolate low-energy QLEs without phonon hybridization.
9. **`arXiv:2306.04917v2`** (Sreekumari et al., Oct 2025): Uses the soft-matrix local yield-stress method and reports Weibull fits with shape $\beta=1+\theta$ referencing $1.5$ (poorly aged) and $1.85$ (well aged, $\theta=0.85$).
10. **`arXiv:2307.07866v1`** (Rottler, Ruscher & Sollich, 2023): Thawed-matrix method for local mechanical properties.
11. **`arXiv:2401.09385v1`** / Nat. Rev. Phys. (Berthier, Biroli, Manning & Zamponi, 2025): Reviews yielding and plasticity in amorphous solids, framing the pseudogap exponent $\theta$ as an open problem.

Web searches for 2024–2026 finite-D plasticity-onset studies confirmed no paper settles PC-003905 beyond `arXiv:2610.09619v1` and `arXiv:2306.04917v2`.

---

## 3. Simulation Method and Exact Code Verification

All simulations were performed in single-threaded C (`gcc -O3 -march=native -DDIM={2,3} aqs_x1.c -lm`, `OMP_NUM_THREADS=1`).

### 3.1 Models and Preparation Protocols

| Suite | `DIM` | `pot` | Potential & Cutoff | $\rho$ | Composition / Polydispersity | Preparation |
|---|---|---|---|---|---|---|
| `2d_ipl_Tp050` | 2 | `0` | IPL $(r/\sigma_{ij})^{-12}+c_0+c_2x^2+c_4x^4$, $C^2$ at $r_c=1.25\sigma_{ij}$ ($c_0=-28x_c^{-12}, c_2=48x_c^{-14}, c_4=-21x_c^{-16}$) | $1.00$ | $P(\sigma)\propto\sigma^{-3}$, $\sigma_{\min}/\sigma_{\max}=0.45$, non-add $\epsilon=0.20$ | Swap+disp MC, $T_p=0.50$, 200 sweeps |
| `2d_harm_Tp005` | 2 | `3` | Harmonic $u=\frac12(1-r/\sigma_{ij})^2\Theta(\sigma_{ij}-r)$, $C^1$ | $1.25$ | Same $P(\sigma)$, additive $\epsilon=0.00$ | Swap+disp MC, $T_p=0.05$, 200 sweeps |
| `3d_ipl_Tp050` | 3 | `0` | Same $C^2$ IPL $r^{-12}$, $r_c=1.25\sigma_{ij}$ | $1.00$ | Same $P(\sigma)$, non-add $\epsilon=0.20$ | Swap+disp MC, $T_p=0.50$, 200 sweeps |
| `2d_ipl_Tp008` | 2 | `0` | Same $C^2$ IPL $r^{-12}$, $r_c=1.25\sigma_{ij}$ | $1.00$ | Same $P(\sigma)$, non-add $\epsilon=0.20$ | Swap+disp MC, $T_p=0.08$, 2000 sweeps |
| `2d_ljsm_Tp100` | 2 | `1` | KA-LJ $C^2$-smooth at $r_c=2.5\sigma_{ij}$ ($\sigma_{AA}=1,\sigma_{AB}=0.8,\sigma_{BB}=0.88$; $\varepsilon_{AA}=1,\varepsilon_{AB}=1.5,\varepsilon_{BB}=0.5$) | $1.20$ | Binary 65:35 | Langevin NVT MD, $T_p=1.00$, $dt=0.005$, 1500 steps (`md=1`) |

*(Note: when `md=1` for `pot=1`, the header still prints the unused default `mc=400 swap=1 nonadd=0.200`, which `aqs_x1.c` ignores because `if (p.use_md) run_langevin_md(...)` and `pot==1` uses `ka_sig`/`ka_eps` directly.)*

### 3.2 Minimization, Lees-Edwards AQS, and First-Event Pinpointing

- **Minimization:** Preallocated L-BFGS (`lbfgs_m` history) with gradient/force-floor safeguard and FIRE2 fallback to $\max_i|\mathbf{F}_i|<\mathrm{ftol}=10^{-8}$ (`1e-10` in `val_eig_2d_ipl_N256`). Across all **42 `.dat` files (6,055 rows)**, **6,055/6,055 rows have `found=1`**; `FIRE_FB=0` on 34/42 files, with 1–8 fallback calls on the remaining 8 files (`2d_harm_Tp005_N512`: 2, `N1024`: 6; `2d_ipl_Tp050_N1024`: 3, `N2048`: 3, `N4096`: 8; `val_eig`: 1; `val_h4_2d_harm`: 6; `val_zerosig`: 2).
- **AQS continuation:** Exact Lees-Edwards PBC with Verlet neighbor lists, non-affine predictor extrapolation, and initial strain step scaled as $h_0/\langle x_1\rangle\approx 0.025$ ($\propto N^{-0.6}$), specifically: `2d_ipl_Tp050`: $h_0=4.5\times10^{-4}(N/256)^{-0.6}$; `2d_harm_Tp005`: $4.0\times10^{-4}(N/256)^{-0.6}$; `3d_ipl_Tp050`: $1.0\times10^{-3}(N/256)^{-0.6}$; `2d_ipl_Tp008`: $2.5\times10^{-3}, 1.6\times10^{-3}, 1.1\times10^{-3}, 7.0\times10^{-4}$; `2d_ljsm_Tp100`: $1.0\times10^{-3}, 7.0\times10^{-4}, 4.5\times10^{-4}$.
- **Multi-trigger & bisection:** Events trigger on dissipated work (`work_tol=1e-6`), displacement jumps (`dr_max`), or periodic return-to-$\gamma_k$ irreversibility checks (`check_every=6`, `back_dr=1e-4`, `back_dU=1e-8`). Elastic turning points $d\sigma/d\gamma=0$ are intentionally *not* used as bisection triggers. After bracketing down to `bw_rel=1e-2` (or `hmin=h0/20`), the system is unloaded to $\gamma_{\mathrm{lo}}$ (`d_back`, `dU_back`) and all the way to $\gamma=g_{\mathrm{off}}$ (`irrev0_dr`, `irrev0_dU`). Audit of all 6,055 rows: **6,038/6,055 (99.72%)** satisfy `d_back > 1e-4`; the remaining 17 rows (0.28%; all with `dU_back <= 1e-13`) are `0` in `2d_ipl_Tp050`, `0` in `3d_ipl_Tp050`, `0` in `2d_ljsm_Tp100`, `14/1805` in `2d_harm_Tp005`, `1/530` in `2d_ipl_Tp008`, `1/80` in `bothdirs`, and `1/180` in `val_zerosig`. Independent robustness checks (`p-3243`) confirm that **dropping all 17 rows leaves fits unchanged** (`2d_harm`: `0.338 / 0.235`; `2d_ipl_Tp008`: `1.545 / 1.563`), and **left-truncating at $x>2h_{\min}$ / $4h_{\min}$** leaves $\hat\theta_{\mathrm{shape}}$ unchanged (`2d_ipl`: `0.322 / 0.319` vs `0.329`; `2d_harm`: `0.229 / 0.230` vs `0.223`), ruling out bottom-edge resolution bias. (Minor code hygiene note: when `g_lo==0`, `irrev0_dU` stores unsigned `dU_back` rather than signed `U0-U`; `analyze_x1.py` and `master_report.py` gate solely on `irrev0_dr > 1e-4`.)

### 3.3 Analytical vs Finite-Difference Self-Tests (`reproduce.sh`)

| Model | `grad_fd_err` | `sxy_fd_err` | `cell_f_err` | `hess_fd_err` | `tau_fd_err` | `kap_fd_err` | `quench_fmax` |
|---|---|---|---|---|---|---|---|
| 2D `pot=0` IPL | `1.321e-09` | `2.023e-10` | `1.915e-15` | `5.328e-08` | `7.335e-06` | `3.189e-09` | `9.607e-13` |
| 2D `pot=3` Harm | `2.270e-11` | `2.601e-13` | `3.383e-17` | `1.744e-09` | `6.770e-06` | `2.832e-11` | `9.797e-13` |
| 3D `pot=0` IPL | `8.689e-07` | `1.624e-10` | `0.000e+00` | `3.573e-08` | `1.750e-04` | `9.055e-10` | `9.729e-13` |

---

## 4. Statistical Framework

Implemented in `analyze_x1.py` and `master_report.py`:

- **Per-$N$ Weibull MLE:** $p(x)=(k/\lambda)(x/\lambda)^{k-1}\exp[-(x/\lambda)^k]$, $\hat\theta_k=\hat k-1$, Fisher SE $\mathrm{SE}(\hat k)=\sqrt{6/\pi^2}\,\hat k/\sqrt{M}$; bootstrap SEs (2000 resamples) for $\ln\langle x_1\rangle$, $\ln\mathrm{med}$, $\ln q_{10}$, $\ln q_{90}$.
- **WLS power-law FSS:** $\ln y(N)=c+\alpha\ln N$ with $\theta_{\mathrm{FSS}}=-1/\alpha-1$, $\chi^2/\mathrm{dof}$ goodness of fit, and $z$-scores vs $\alpha=-3/5$ ($\theta=2/3$) and $\alpha=-2/3$ ($\theta=1/2$).
- **Joint EVT-Weibull MLE:** $x_1(N)\sim\mathrm{Weibull}(k=1+\theta,\lambda_N=A N^{-1/(1+\theta)})$ across fit sizes, comparing free $\theta$ vs fixed $2/3$ and $1/2$ via LRT ($2\Delta\ell$, 1 dof), AIC/BIC, collapsed KS tests, and **held-out prediction on the largest simulated $N$**.
- **Shape-only pooled MLE:** Free $\lambda_N$ at each $N$ with shared $k=1+\theta$ (tests pseudogap shape independently of the FSS power law), plus linear log-space residual-stress adjustment $x_{\mathrm{adj}}=x\exp(-\hat\beta \sigma_0)$ fitted per $N$.
- **Crossover cumulative hazard** (generalizing `arXiv:1806.09134v2` Eq. 5): $F(x)=ax^{1+\theta}+bx^{1+\theta_2}$, $S_N(x)=\exp(-NF(x))$, plus **right-censored small-$x$ EVT MLE** using exact survival $\exp(-NF(x_c))$ for $x>x_c$.

---

## 5. Production Results

### 5.1 Main-Range Fits, Hypothesis Tests, and Held-Out Largest $N$

| Suite (Main $N$, Held-out, $M_{\mathrm{main}}$) | WLS $\langle x_1\rangle$ $\alpha$ ($z_{2/3}$, $z_{1/2}$) | Joint EVT $\hat\theta$ ($p_{2/3}$, $p_{1/2}$, $\Delta\ell_{2/3-1/2}$) | Shape-only $\hat\theta_{\mathrm{shape}}$ ($\sigma_0$-adj, $p_{2/3}$, $p_{1/2}$) | Coll. KS $p$ (free / $2/3$ / $1/2$) | Held-out $N$: obs vs free / $2/3$ / $1/2$ ($z$) |
|---|---|---|---|---|---|
| `2d_ipl_Tp050` ($128..2048$, hold `4096`, 1220) | $-0.6875\pm0.0250$ ($-3.51$, $-0.84$) | $0.3639\pm0.0258$ ($2.1\times10^{-29}$, $2.25\times10^{-7}$, $-49.98$) | $0.3287\pm0.0296$ ($0.3806$, $3.1\times10^{-27}$, $1.9\times10^{-8}$) | $0.691$ / $1.4\times10^{-9}$ / $0.0083$ | `4096`: $2.046\pm0.331$ vs $2.235$ ($-0.57$) / $3.291$ ($-3.76$) / $2.693$ ($-1.96$) $\times10^{-3}$ |
| `2d_harm_Tp005` ($128..4096$, hold `8192`, 1285) | $-0.6195\pm0.0226$ ($-0.86$, $+2.09$) | $0.3282\pm0.0234$ ($1.3\times10^{-43}$, $7.4\times10^{-13}$, $-70.20$) | $0.2230\pm0.0266$ ($0.2526$, $7.2\times10^{-54}$, $3.7\times10^{-23}$) | $8.2\times10^{-4}$ / $6.6\times10^{-20}$ / $2.2\times10^{-10}$ | `8192`: $1.094\pm0.204$ vs $0.904$ ($+0.93$) / $1.533$ ($-2.15$) / $1.206$ ($-0.55$) $\times10^{-3}$ |
| `3d_ipl_Tp050` ($256..1024$, hold `2048`, 350) | $-0.5478\pm0.0698$ ($+0.75$, $+1.70$) | $0.5603\pm0.0606$ ($0.084$, $0.315$, $-0.99$) | $0.5292\pm0.0634$ ($0.5722$, $0.034$, $0.644$) | $0.755$ / $0.392$ / $0.784$ | `2048`: $5.824\pm0.717$ vs $5.624$ ($+0.28$) / $6.082$ ($-0.36$) / $5.364$ ($+0.64$) $\times10^{-3}$ |
| `2d_ljsm_Tp100` ($128..256$, hold `512`, 240) | $-0.5745\pm0.1359$ ($+0.19$, $+0.68$) | $0.3369\pm0.0661$ ($2.2\times10^{-6}$, $0.016$, $-8.33$) | $0.3191\pm0.0674$ ($0.4017$, $1.2\times10^{-6}$, $0.0094$) | $0.809$ / $0.0035$ / $0.172$ | `512`: $1.166\pm0.104$ vs $1.060$ ($+1.02$) / $1.301$ ($-1.30$) / $1.180$ ($-0.14$) $\times10^{-2}$ |
| `2d_ipl_Tp008` ($128..512$, hold `1024`, 480) | $-0.4338\pm0.0365$ ($+4.55$, $+6.37$) | Pure Weibull **fails**: $1.524\pm0.089$ | $1.537\pm0.097$ (see §5.4 crossover) | $0.0011$ / $1.5\times10^{-11}$ / $1\times10^{-12}$ | `1024`: $2.749\pm0.231$ vs $3.105$ ($-1.54$) / $2.185$ ($+2.44$) / $1.978$ ($+3.34$) $\times10^{-2}$ |

*Note on `2d_harm_Tp005` mean-FSS vs Weibull-shape tension:* WLS mean scaling gives $\theta_{\mathrm{FSS}}=0.614\pm0.059$ ($z_{2/3}=-0.86$), which alone does not reject $\theta=2/3$; the strong rejection comes from the direct Weibull shape ($\hat\theta_{\mathrm{shape}}=0.2230\pm0.0266$) and joint EVT likelihood ($\hat\theta=0.3282\pm0.0234$), while collapsed KS fails ($p=8.2\times10^{-4}$) due to $k$ drifting from $1.12$ at $N=256$ to $1.28\text{--}1.40$ at $N\ge1024$. Independent quadratic $\sigma_0$ and $\sigma_0+e_{\mathrm{IS}}$ adjustments (`p-3243`) confirm all three suites remain stable: $\hat\theta_{\mathrm{shape}}=0.378 / 0.387$ (`2d_ipl_Tp050`), $0.251 / 0.269$ (`2d_harm_Tp005`), and $0.573 / 0.572$ (`3d_ipl_Tp050`).

### 5.2 Fit-Range Sensitivity (Including Held-Out $N$ and Large-$N$ Tails)

| Subset | $M$ | WLS $\alpha$ ($\chi^2/\mathrm{dof}$, $p$) | Joint $\hat\theta$ ($p_{2/3}$, $p_{1/2}$) | Shape-only $\hat\theta_{\mathrm{shape}}$ ($p_{2/3}$, $p_{1/2}$) |
|---|---|---|---|---|
| `2d_ipl_Tp050` $64..4096$ | 1755 | $-0.6741\pm0.0175$ ($7.69/5$, $0.174$) | $0.3580\pm0.0197$ ($6.8\times10^{-51}$, $1.7\times10^{-12}$) | $0.2884\pm0.0240$ ($1.7\times10^{-49}$, $2\times10^{-17}$) |
| `2d_ipl_Tp050` $128..4096$ | 1255 | $-0.6983\pm0.0232$ ($5.50/4$, $0.240$) | $0.3575\pm0.0246$ ($2.8\times10^{-33}$, $1.4\times10^{-8}$) | $0.3249\pm0.0290$ ($7.5\times10^{-29}$, $4.6\times10^{-9}$) |
| `2d_ipl_Tp050` $256..4096$ | 855 | $-0.6982\pm0.0334$ ($5.38/3$, $0.146$) | $0.3443\pm0.0308$ ($2.5\times10^{-23}$, $8.4\times10^{-7}$) | $0.3235\pm0.0348$ ($1.0\times10^{-20}$, $8.5\times10^{-7}$) |
| `2d_ipl_Tp050` $512..4096$ | 505 | $-0.7707\pm0.0561$ ($2.78/2$, $0.249$) | $0.2972\pm0.0396$ ($1.0\times10^{-18}$, $6.9\times10^{-7}$) | $0.3037\pm0.0441$ ($8.6\times10^{-15}$, $1.7\times10^{-5}$) |
| `2d_harm_Tp005` $128..8192$ | 1305 | $-0.6275\pm0.0212$ ($3.50/5$, $0.624$) | $0.3341\pm0.0227$ ($1.3\times10^{-44}$, $9.3\times10^{-13}$) | $0.2239\pm0.0264$ ($2.0\times10^{-54}$, $2.5\times10^{-23}$) |
| `2d_harm_Tp005` $512..8192$ | 555 | $-0.6384\pm0.0448$ ($2.50/3$, $0.475$) | $0.3328\pm0.0387$ ($2.1\times10^{-16}$, $2.5\times10^{-5}$) | $0.2769\pm0.0425$ ($1.1\times10^{-17}$, $4.7\times10^{-7}$) |
| `2d_harm_Tp005` $1024..8192$ | 315 | $-0.6756\pm0.0688$ ($2.08/2$, $0.353$) | $0.3789\pm0.0552$ ($6.0\times10^{-7}$, $0.031$) | $0.3629\pm0.0596$ ($1.2\times10^{-6}$, $0.025$) |
| `3d_ipl_Tp050` $64..2048$ | 930 | $-0.5024\pm0.0240$ ($3.59/4$, $0.464$) | $0.5433\pm0.0325$ ($1.9\times10^{-4}$, $0.18$) | $0.4072\pm0.0360$ ($4.7\times10^{-12}$, $0.011$) |
| `3d_ipl_Tp050` $256..2048$ | 380 | $-0.5782\pm0.0532$ ($0.45/2$, $0.798$) | $0.5637\pm0.0560$ ($0.070$, $0.25$) | $0.5291\pm0.0610$ ($0.027$, $0.63$) |
| `3d_ipl_Tp050` $512..2048$ | 200 | $-0.6201\pm0.0936$ ($0.14/1$, $0.709$) | $0.5672\pm0.0804$ ($0.22$, $0.40$) | $0.5595\pm0.0853$ ($0.22$, $0.48$) |
| `2d_ljsm_Tp100` $128..512$ | 290 | $-0.6339\pm0.0781$ ($0.30/1$, $0.585$) | $0.3758\pm0.0589$ ($2.2\times10^{-6}$, $0.038$) | $0.3534\pm0.0630$ ($2.4\times10^{-6}$, $0.023$) |

### 5.3 Complete Per-$N$ Tables

**`2d_ipl_Tp050`** ($N=64$ excluded from main fit because $\langle e_{\mathrm{IS}}\rangle=0.289$ vs plateau $0.248\text{--}0.255$):

| $N$ | $M$ | $\langle e_{\mathrm{IS}}\rangle$ | $\mathrm{SD}(\sigma_0)$ | $\rho(\sigma_0,x_1)$ ($p$) | $\langle x_1\rangle\pm\mathrm{SE}$ | $\mathrm{med}(x_1)$ | $k_{\mathrm{MLE}}\pm\mathrm{SE}$ | $k_{\mathrm{adj}}$ | KS ($f/2/3/1/2$) | `irr0` | $\mathrm{med}\,\Delta U$ | `N*PR` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 64 | 500 | 0.28902 | 0.1555 | $-0.322$ ($1.5\times10^{-13}$) | $4.025\times10^{-2}\pm1.46\times10^{-3}$ | $3.266\times10^{-2}$ | $1.204\pm0.042$ | 1.315 | 0.772 / $2.8\times10^{-8}$ / $3.3\times10^{-4}$ | 0.540 | $8.46\times10^{-2}$ | 22.5 |
| 128 | 400 | 0.27237 | 0.0959 | $-0.242$ ($9.2\times10^{-7}$) | $2.709\times10^{-2}\pm1.01\times10^{-3}$ | $2.221\times10^{-2}$ | $1.328\pm0.052$ | 1.387 | 0.375 / 0.011 / 0.23 | 0.522 | $6.06\times10^{-2}$ | 31.7 |
| 256 | 350 | 0.25541 | 0.0664 | $-0.126$ ($0.019$) | $1.621\times10^{-2}\pm6.47\times10^{-4}$ | $1.398\times10^{-2}$ | $1.355\pm0.056$ | 1.389 | 0.863 / 0.013 / 0.36 | 0.560 | $4.55\times10^{-2}$ | 48.0 |
| 512 | 240 | 0.25153 | 0.0511 | $-0.292$ ($4.4\times10^{-6}$) | $1.066\times10^{-2}\pm5.58\times10^{-4}$ | $8.387\times10^{-3}$ | $1.315\pm0.066$ | 1.405 | 0.201 / $6.6\times10^{-4}$ / 0.02 | 0.504 | $1.59\times10^{-2}$ | 58.0 |
| 1024 | 150 | 0.24774 | 0.0315 | $-0.144$ ($0.079$) | $7.058\times10^{-3}\pm4.72\times10^{-4}$ | $5.411\times10^{-3}$ | $1.236\pm0.079$ | 1.268 | 0.951 / 0.0024 / 0.065 | 0.593 | $1.67\times10^{-2}$ | 82.5 |
| 2048 | 80 | 0.25084 | 0.0208 | $+0.069$ ($0.54$) | $3.641\times10^{-3}\pm2.89\times10^{-4}$ | $3.138\times10^{-3}$ | $1.469\pm0.128$ | 1.480 | 0.493 / 0.35 / 0.47 | 0.662 | $2.17\times10^{-2}$ | 94.4 |
| 4096 | 35 | 0.24865 | 0.0128 | $+0.179$ ($0.30$) | $2.046\times10^{-3}\pm3.31\times10^{-4}$ | $1.476\times10^{-3}$ | $1.224\pm0.161$ | 1.282 | 0.824 / 0.054 / 0.21 | 0.857 | $1.50\times10^{-1}$ | 193.7 |

Event-class stratification (`N=128..2048`): `irr0`: $\alpha=-0.686\pm0.036$, $\theta_{\mathrm{shape}}=0.251\pm0.038$; `rev0`: $\alpha=-0.689\pm0.034$, $\theta_{\mathrm{shape}}=0.451\pm0.047$; `dU>1e-2`: $\alpha=-0.678\pm0.032$, $\theta_{\mathrm{shape}}=0.397\pm0.039$. All subclasses stay well below $\theta=2/3$.

Ultra-small-$x$ and crossover checks (`p-3243`): In `2d_ipl_Tp050`, a two-term crossover hazard improves likelihood by only $2\Delta\ell=0.99$ (no crossover detected). Observed vs expected counts at $x\le0.002$ ($x\le0.001$) are $130 / 119.3$ ($46 / 50.5$) for $\theta=0.358$ vs $60.4$ ($19.9$) for $\theta=2/3$. Local tail estimates are noisier: right-censored `RC(x<=0.002, n=130)` gives $0.628\pm0.137$, per-$N$ bottom 10% shape-only gives $0.422\pm0.125$ ($p_{2/3}=0.063$), and `q10` WLS gives $\alpha=-0.528\pm0.073$.

**`2d_harm_Tp005`**:

| $N$ | $M$ | $\langle e_{\mathrm{IS}}\rangle$ | $\mathrm{SD}(\sigma_0)$ | $\rho(\sigma_0,x_1)$ ($p$) | $\langle x_1\rangle\pm\mathrm{SE}$ | $\mathrm{med}(x_1)$ | $k_{\mathrm{MLE}}\pm\mathrm{SE}$ | $k_{\mathrm{adj}}$ | KS ($f/2/3/1/2$) | `irr0` | $\mathrm{med}\,\Delta U$ | `N*PR` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 64 | 500 | 0.00859 | 0.0039 | $-0.142$ ($0.0015$) | $2.917\times10^{-2}\pm1.09\times10^{-3}$ | $2.297\times10^{-2}$ | $1.119\pm0.039$ | 1.138 | 0.298 / $1\times10^{-11}$ / $5\times10^{-7}$ | 0.486 | $5.08\times10^{-4}$ | 21.1 |
| 128 | 400 | 0.00842 | 0.0028 | $-0.235$ ($2\times10^{-6}$) | $1.812\times10^{-2}\pm7.57\times10^{-4}$ | $1.353\times10^{-2}$ | $1.257\pm0.049$ | 1.343 | 0.309 / $1.8\times10^{-8}$ / $1.7\times10^{-4}$ | 0.490 | $4.70\times10^{-4}$ | 28.2 |
| 256 | 350 | 0.00823 | 0.0018 | $-0.061$ ($0.26$) | $1.111\times10^{-2}\pm5.19\times10^{-4}$ | $8.250\times10^{-3}$ | $1.117\pm0.047$ | 1.122 | 0.941 / $3.4\times10^{-8}$ / $5.7\times10^{-5}$ | 0.540 | $2.80\times10^{-4}$ | 41.5 |
| 512 | 240 | 0.00799 | 0.0013 | $-0.001$ ($0.99$) | $7.434\times10^{-3}\pm3.94\times10^{-4}$ | $5.525\times10^{-3}$ | $1.178\pm0.059$ | 1.178 | 0.697 / $4.2\times10^{-5}$ / 0.0059 | 0.554 | $1.54\times10^{-4}$ | 48.7 |
| 1024 | 160 | 0.00776 | 0.0008 | $-0.189$ ($0.017$) | $4.874\times10^{-3}\pm2.83\times10^{-4}$ | $4.195\times10^{-3}$ | $1.395\pm0.086$ | 1.447 | 0.659 / 0.013 / 0.21 | 0.450 | $4.44\times10^{-5}$ | 51.9 |
| 2048 | 90 | 0.00789 | 0.0006 | $+0.192$ ($0.070$) | $3.433\times10^{-3}\pm2.65\times10^{-4}$ | $3.015\times10^{-3}$ | $1.376\pm0.113$ | 1.375 | 0.991 / 0.21 / 0.73 | 0.467 | $2.52\times10^{-5}$ | 67.6 |
| 4096 | 45 | 0.00771 | 0.0004 | $-0.063$ ($0.68$) | $1.913\times10^{-3}\pm2.38\times10^{-4}$ | $1.682\times10^{-3}$ | $1.278\pm0.149$ | 1.268 | 0.938 / 0.20 / 0.46 | 0.444 | $1.10\times10^{-5}$ | 81.4 |
| 8192 | 20 | 0.00764 | 0.0003 | $+0.549$ ($0.012$) | $1.094\times10^{-3}\pm2.04\times10^{-4}$ | $6.281\times10^{-4}$ | $1.287\pm0.224$ | 1.474 | 0.463 / 0.064 / 0.17 | 0.650 | $1.23\times10^{-5}$ | 61.3 |

Notice why the collapsed KS test fails on `N=128..4096` (`p=0.000823`): $k_{\mathrm{MLE}}$ drifts mildly from $1.12$ at $N=256$ to $1.28\text{--}1.40$ at $N\ge1024$ as `frac(dU>1e-2)` drops from $0.224$ to $0.000$ ($N\ge2048$). Subclasses on `N=128..4096`: `irr0` $\theta_{\mathrm{shape}}=0.087\pm0.033$, `rev0` $0.449\pm0.044$ (both well below $2/3$).

**`3d_ipl_Tp050`** ($N=64, 128$ excluded from main fit due to finite-size $\langle e_{\mathrm{IS}}\rangle=0.328, 0.295$ vs plateau $0.251\text{--}0.281$):

| $N$ | $M$ | $\langle e_{\mathrm{IS}}\rangle$ | $\mathrm{SD}(\sigma_0)$ | $\rho(\sigma_0,x_1)$ ($p$) | $\langle x_1\rangle\pm\mathrm{SE}$ | $\mathrm{med}(x_1)$ | $k_{\mathrm{MLE}}\pm\mathrm{SE}$ | $k_{\mathrm{adj}}$ | KS ($f/2/3/1/2$) | `irr0` | $\mathrm{med}\,\Delta U$ | `N*PR` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 64 | 300 | 0.32775 | 0.1041 | $-0.095$ ($0.099$) | $3.820\times10^{-2}\pm1.67\times10^{-3}$ | $3.081\times10^{-2}$ | $1.309\pm0.059$ | 1.323 | 0.643 / 0.0016 / 0.12 | 0.553 | $4.50\times10^{-2}$ | 15.3 |
| 128 | 250 | 0.29535 | 0.0684 | $-0.148$ ($0.020$) | $2.623\times10^{-2}\pm1.24\times10^{-3}$ | $2.226\times10^{-2}$ | $1.368\pm0.067$ | 1.388 | 0.990 / 0.019 / 0.41 | 0.564 | $3.49\times10^{-2}$ | 19.8 |
| 256 | 180 | 0.28148 | 0.0447 | $-0.151$ ($0.043$) | $2.027\times10^{-2}\pm1.03\times10^{-3}$ | $1.769\times10^{-2}$ | $1.497\pm0.087$ | 1.552 | 0.993 / 0.57 / 0.99 | 0.539 | $2.34\times10^{-2}$ | 28.7 |
| 512 | 110 | 0.25616 | 0.0305 | $-0.140$ ($0.15$) | $1.404\times10^{-2}\pm8.64\times10^{-4}$ | $1.258\times10^{-2}$ | $1.608\pm0.120$ | 1.660 | 0.769 / 0.69 / 0.70 | 0.373 | $2.62\times10^{-3}$ | 19.7 |
| 1024 | 60 | 0.27065 | 0.0203 | $+0.022$ ($0.87$) | $9.425\times10^{-3}\pm8.46\times10^{-4}$ | $7.509\times10^{-3}$ | $1.492\pm0.150$ | 1.491 | 0.745 / 0.51 / 0.77 | 0.450 | $2.48\times10^{-3}$ | 14.4 |
| 2048 | 30 | 0.25069 | 0.0137 | $+0.200$ ($0.29$) | $5.824\times10^{-3}\pm7.17\times10^{-4}$ | $5.026\times10^{-3}$ | $1.528\pm0.218$ | 1.447 | 0.730 / 0.81 / 0.71 | 0.333 | $6.98\times10^{-4}$ | 20.5 |

In 3D, median $N\cdot\mathrm{PR}$ stays tightly localized at $14\text{--}29$, whereas in 2D it grows steadily with system size ($22.5\to193.7$ in 2D IPL, $21.1\to81.4$ in 2D Harmonic, $35.6\to59.2$ in 2D KA-LJ), reflecting the slower $r^{-2}$ vs $r^{-3}$ Eshelby far-field decay. Subclasses (`N=256..1024`): `irr0` $\theta_{\mathrm{shape}}=0.453\pm0.089$, `rev0` $0.608\pm0.091$.

**`2d_ljsm_Tp100`** (attractive 2D 65:35 KA-LJ smooth):

| $N$ | $M$ | $\langle e_{\mathrm{IS}}\rangle$ | $\mathrm{SD}(\sigma_0)$ | $\rho(\sigma_0,x_1)$ ($p$) | $\langle x_1\rangle\pm\mathrm{SE}$ | $\mathrm{med}(x_1)$ | $k_{\mathrm{MLE}}\pm\mathrm{SE}$ | $k_{\mathrm{adj}}$ | KS ($f/2/3/1/2$) | `irr0` | $\mathrm{med}\,\Delta U$ | `N*PR` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 128 | 140 | $-2.96792$ | 0.3792 | $-0.256$ ($0.0023$) | $2.843\times10^{-2}\pm1.88\times10^{-3}$ | $2.306\times10^{-2}$ | $1.265\pm0.083$ | 1.352 | 0.910 / 0.0029 / 0.063 | 0.671 | 0.955 | 35.6 |
| 256 | 100 | $-2.97754$ | 0.2722 | $-0.254$ ($0.011$) | $1.909\times10^{-2}\pm1.32\times10^{-3}$ | $1.680\times10^{-2}$ | $1.406\pm0.110$ | 1.478 | 0.932 / 0.71 / 0.99 | 0.650 | 0.488 | 50.1 |
| 512 | 50 | $-2.97384$ | 0.1657 | $-0.125$ ($0.39$) | $1.166\times10^{-2}\pm1.04\times10^{-3}$ | $1.063\times10^{-2}$ | $1.557\pm0.172$ | 1.430 | 0.872 / 0.86 / 0.88 | 0.640 | 0.286 | 59.2 |

*(Caveat: $k_{\mathrm{MLE}}$ drifts upward across $N=128\to512$, while $k_{\mathrm{adj}}$ stays flatter at $1.35\text{--}1.48$.)*

### 5.4 Deeply Annealed 2D IPL (`2d_ipl_Tp008`, Crossover Regime)

| $N$ | $M$ | $\langle e_{\mathrm{IS}}\rangle$ | $\mathrm{SD}(\sigma_0)$ | $\rho(\sigma_0,x_1)$ ($p$) | $\langle x_1\rangle\pm\mathrm{SE}$ | $\mathrm{med}(x_1)$ | $k_{\mathrm{MLE}}\pm\mathrm{SE}$ | $k_{\mathrm{adj}}$ | KS ($f/2/3/1/2$) | `irr0` | $\mathrm{med}\,\Delta U$ | `N*PR` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 128 | 200 | 0.19857 | 0.0791 | $-0.475$ ($1.1\times10^{-12}$) | $7.313\times10^{-2}\pm1.98\times10^{-3}$ | $7.511\times10^{-2}$ | $2.782\pm0.153$ | 2.981 | 0.158 / $5.1\times10^{-8}$ / $5.1\times10^{-10}$ | 0.120 | $4.53\times10^{-2}$ | 40.5 |
| 256 | 180 | 0.19062 | 0.0500 | $-0.227$ ($0.0022$) | $5.331\times10^{-2}\pm1.73\times10^{-3}$ | $5.620\times10^{-2}$ | $2.430\pm0.141$ | 2.514 | 0.009 / $5.6\times10^{-6}$ / $3.8\times10^{-7}$ | 0.094 | $1.64\times10^{-2}$ | 56.6 |
| 512 | 100 | 0.18623 | 0.0362 | $-0.243$ ($0.015$) | $4.036\times10^{-2}\pm1.83\times10^{-3}$ | $4.208\times10^{-2}$ | $2.315\pm0.181$ | 2.362 | 0.571 / 0.012 / 0.0032 | 0.150 | $2.80\times10^{-2}$ | 62.7 |
| 1024 | 50 | 0.18309 | 0.0255 | $-0.028$ ($0.85$) | $2.749\times10^{-2}\pm2.31\times10^{-3}$ | $2.653\times10^{-2}$ | $1.674\pm0.185$ | 1.660 | 0.796 / 0.80 / 0.65 | 0.260 | $3.84\times10^{-3}$ | 58.6 |

- **Crossover hazard fit ($N=128..1024$, $M=530$):** Pure Weibull $\mathrm{BIC}=-2440.37$ ($\hat\theta=1.412\pm0.078$). Two-term $F(x)=ax^{1+\theta}+bx^{1+\theta_2}$:
  - Free: $a=0.0532$, $b=105.7$, $\hat\theta=0.2654$, $\hat\theta_2=2.912$, $\ell=1266.32$, $\mathrm{BIC}=-2507.55$ ($\Delta\mathrm{BIC}=-67.17$, $2\Delta\ell=79.72$).
  - Fixed $\theta=1/3$: $a=0.0691$, $b=122.4$, $\hat\theta_2=2.987$, $\ell=1266.21$, $\mathrm{BIC}=-2513.61$ ($\Delta\mathrm{BIC}=-73.24$).
  - Fixed $\theta=1/2$: $a=0.1293$, $b=176.9$, $\hat\theta_2=3.180$, $\ell=1265.10$, $\mathrm{BIC}=-2511.38$ ($\Delta\mathrm{BIC}=-71.01$).
  - Fixed $\theta=2/3$: $a=0.2373$, $b=260.3$, $\hat\theta_2=3.391$, $\ell=1262.83$, $\mathrm{BIC}=-2506.84$ ($\Delta\mathrm{BIC}=-66.47$).
- **Right-censored small-$x$ EVT MLE:**
  - $x\le0.025$ ($n=86/530$): $\hat\theta=0.391\pm0.145$ ($2\Delta\ell_{1/3}=0.16$, $2\Delta\ell_{1/2}=0.54$, $2\Delta\ell_{2/3}=3.22$, $p_{2/3}=0.073$).
  - $x\le0.030$ ($n=105/530$): $\hat\theta=0.372\pm0.128$ ($2\Delta\ell_{1/3}=0.09$, $2\Delta\ell_{1/2}=0.94$, $2\Delta\ell_{2/3}=4.65$, $p_{2/3}=0.031$).
  - $x\le0.040$ ($n=161/530$): $\hat\theta=0.511\pm0.111$ ($2\Delta\ell_{1/3}=2.76$, $2\Delta\ell_{1/2}=0.01$, $2\Delta\ell_{2/3}=1.83$, $p_{2/3}=0.176$; upper tail already entering the bulk wall).
- **Soft-spot depletion:** Exact censored hazard MLE gives $F_{T_p=0.50}(x)/F_{T_p=0.08}(x)=9.89\pm0.56$ across $x\in\{0.012,0.015,0.018,0.022,0.025\}$. Notice `irr0` rises from $0.094\to0.260$ as $N$ grows toward the crossover scale.

---

## 6. Validation, Methodological Controls, and Ensemble Sensitivity

### 6.1 Step-Size Convergence (Closed Hysteresis Loops)

A key methodological finding is that coarse AQS steps ($h_0\gtrsim 0.005$ at $N=256$) systematically skip narrow closed hysteresis loops, biasing $\langle x_1\rangle$ upward by up to $+66\%$:

| Comparison (matched seeds, $N=256$) | $n$ | frac $<1\%$ | `test>ref` / `test<ref` | `mean_bias` | `med_bias` | $k_{\mathrm{ref}}(h/4)$ vs $k_{\mathrm{prod}}$ |
|---|---:|---:|---:|---:|---:|---|
| 2D IPL $h_0=0.02$ vs $0.0003$ | 40 | 0.400 | 22 / 2 | $+65.7\%$ | $+93.3\%$ | — |
| 2D IPL $h_0=0.005$ vs $0.0003$ | 40 | 0.650 | 14 / 0 | $+41.0\%$ | $+34.3\%$ | — |
| 2D IPL $h_0=0.00125$ vs $0.0003$ | 40 | 0.900 | 3 / 1 | $+1.48\%$ | $-0.23\%$ | — |
| 2D IPL $h_0=0.0003$ vs $0.000075$ | 20 | 0.950 | 1 / 0 | $+3.69\%$ | $+0.15\%$ | $1.300\pm0.227$ vs $1.298\pm0.226$ (KS $p=1.000$) |
| 2D Harm $h_0=4\times10^{-4}$ vs $1\times10^{-4}$ | 40 | 0.925 | 2 / 1 | $+6.80\%$ | $+3.71\%$ | $1.021\pm0.126$ vs $1.044\pm0.129$ (KS $p=1.000$) |
| 3D IPL $h_0=1\times10^{-3}$ vs $2.5\times10^{-4}$ | 35 | 0.886 | 4 / 0 | $+9.44\%$ | $+10.88\%$ | $1.207\pm0.159$ vs $1.270\pm0.167$ (KS $p=1.000$) |
| 2D $T_p=0.08$ $h_0=1.6\times10^{-3}$ vs $4\times10^{-4}$ | 30 | 0.967 | 1 / 0 | $+3.32\%$ | $+13.39\%$ | $2.144\pm0.305$ vs $2.318\pm0.330$ (KS $p=1.000$) |

Because $h_0$ scales with $N^{-0.6}$, rare skipped narrow loops represent a mild residual multiplicative bias on $\langle x_1\rangle$ (largest in 3D IPL: $+9.4\%$ from 4/35 pairs), while in every suite refining $h_0\to h_0/4$ leaves $k_{\mathrm{MLE}}$ statistically unchanged (and slightly *lower* in 3D IPL and 2D $T_p=0.08$, moving away from $5/3$).

### 6.2 Residual Shear Stress ($\sigma_0$) and Shear-Stabilized ($\sigma_{xy}=0$) Ensemble

Fixed-$\gamma=0$ quenches retain residual shear stress $\mathrm{SD}(\sigma_0)\sim N^{-1/2}$, decaying slower than $\langle x_1\rangle\sim N^{-0.6}$ and generating a significant negative correlation $\rho(\sigma_0, x_1)$ at small/moderate $N$ (e.g., `2d_ipl_Tp050` $N=64$: $-0.322, p=1.5\times10^{-13}$; `2d_ipl_Tp008` $N=128$: $-0.475, p=1.1\times10^{-12}$). Relaxing box tilt $\gamma\to g_{\mathrm{off}}$ until $\sigma_{xy}=0$ (`val_zerosig_2d_ipl_N256`, matched $M=180$, $\mathrm{SD}(\sigma_0)=1.126\times10^{-5}$):

- Triggers plastic rearrangements during stress relaxation in **66.1%** of samples ($|e_{\mathrm{raw}}-e_z|>10^{-4}$);
- Shifts $\langle x_1\rangle$ from $1.755\times10^{-2}$ to $2.011\times10^{-2}$ ($+14.6\%$, paired Wilcoxon $p=0.00911$), strongly correlated with raw $\sigma_0$ ($\rho(\sigma_{0,\mathrm{raw}}, x_z-x_{\mathrm{raw}})=+0.624, p=7.52\times10^{-21}$);
- Shifts $k_{\mathrm{MLE}}$ upward from $1.352\pm0.079$ to $1.557\pm0.090$ ($\theta_k=0.557\pm0.090$); same-basin subset ($n=61$): $k_{\mathrm{raw}}=1.713\to k_z=2.002$.

### 6.3 Equilibration, Isotropy, and Saddle-Node Eigenvalue Checks

- **Equilibration ($N=256$, 2D IPL):**
  - $T_p=0.50$, `mc=200` vs `mc=2000` ($M=80$): $\langle e_{\mathrm{IS}}\rangle=0.25541\to0.24098$, $\langle x_1\rangle=1.621\times10^{-2}\to1.752\times10^{-2}$, $k=1.355\to1.483$, KS $p=0.5970$.
  - $T_p=0.08$, `mc=2000` vs `mc=5000` ($M=40$): $\langle e_{\mathrm{IS}}\rangle=0.19062\to0.18076$, $\langle x_1\rangle=5.331\times10^{-2}\to5.409\times10^{-2}$, $k=2.430\to2.449$, KS $p=0.8266$.
- **Isotropy (`bothdirs_2d_ipl_N256`, 40 pairs $\pm\gamma$):** $\langle x_+\rangle=2.474\times10^{-2}$, $\langle x_-\rangle=2.579\times10^{-2}$, KS($+,-$) $p=0.9900$, Spearman $\rho(x_+,x_-)=+0.302$ ($p=0.058$).
- **Saddle-node fold check (`val_eig_2d_ipl_N256`, 40/40 converged, $\mathrm{ftol}=10^{-10}$, `bw/x1` med $3.57\times10^{-3}$):** Every initial state is strictly mechanically stable ($\lambda_0>0$, $\min\lambda_0=0.1046$). In **90%** of samples the lowest mode dives below $\lambda_0/2$ at $\gamma=0.995\,x_1$ (med $\lambda_{0.995}/\lambda_0=0.213$). The near-event scaling ratios are $\mathrm{med}(\lambda_{0.995}/\lambda_{0.98})=0.5602$ (IQR $[0.5194,0.6035]$; diving subset $0.5448$; $45\%$ within $\pm0.05$ of ideal fold $0.5000$), corresponding to effective exponent $p_{\mathrm{eff}}=0.418$ (IQR $[0.364,0.473]$) in $\lambda_{\min}\sim(x_1-\gamma)^p$ (slightly softened below $0.50$ by finite bisection midpoint offset `bw/x1` and subleading curvature at $0.5\text{--}2\%$ below $x_c$). Only **4/40 (10%)** of lowest harmonic modes at $\gamma=0$ are localized ($N\cdot\mathrm{PR}<0.15N$), explaining why harmonic $\omega_0$ correlates only weakly with $x_1$ ($\rho=+0.252, p=0.12$) and motivating nonlinear mode detection (`arXiv:2303.12887v1`).

---

## 7. Figures

- `figs/fig1_overview.png`: (a) $\langle x_1(N)\rangle$ vs $N^{-3/5}$ and $N^{-2/3}$; (b) compensated $N^{3/5}\langle x_1\rangle$ normalized at $N=256$; (c) per-$N$ Weibull shape $\theta_k$; (d) bin-free cumulative hazard collapse $-\frac1N\ln\hat S_N(x)$ for `2d_ipl_Tp050`.
- `figs/fig2_forest.png`: Forest plot comparing shape-only $\theta_k$, joint EVT-Weibull $\theta$, and WLS $\theta_{\mathrm{FSS}}$ (95% CIs) across all 5 ensembles (showing crossover low-$x$ $\hat\theta$ and right-censored $x\le0.030$ CI for `2d_ipl_Tp008`).
- `figs/fig3_diagnostics.png`: (a) Step-size convergence curve (2D IPL $N=256$, matched seeds); (b) raw vs $\sigma_0$-adjusted $\theta_k(N)$; (c) median $\Delta U_{\mathrm{drop}}$ vs $N^{-4/5}$; (d) participation number $N\cdot\mathrm{PR}$ showing $d=2$ vs $d=3$ localization contrast.

---

## 8. Limitations, Weakest Steps, and Open Questions

1. **Ensemble sensitivity ($\sigma_{xy}=0$ vs fixed $\gamma=0$):** Our strongest refutations hold for standard fixed-$\gamma=0$, constant-volume quenched states. We tested $\sigma_{xy}=0$ shear-stabilized relaxation only at $N=256$ (`k: 1.352 → 1.557`), not across a full FSS sweep.
2. **Deeply annealed 2D IPL (`Tp=0.08`) crossover statistics:** Reached $N=1024$ ($M=50$) with $n=105$ events below $x=0.030$; discriminating $\theta=1/3$ vs $1/2$ (and definitively ruling out $\theta=2/3$ beyond $p=0.031$) requires $N=2048\text{--}8192$ with $M\gtrsim200$.
3. **3D IPL large-$N$ statistics & untested 3D force-shifted KA-LJ:** `3d_ipl_Tp050` has modest counts at $N=2048$ ($M=30$), so $\theta=2/3$ is only weakly disfavored ($p_{2/3}=0.027\text{--}0.084$) while $\theta=1/2$ fits well ($p_{1/2}=0.25\text{--}0.64$). The 3D force-shifted KA-LJ model of `arXiv:1908.08820v3` (`pot=2`) was implemented and self-tested but dropped due to compute budget.
4. **2D KA-LJ upward `k_MLE` drift:** `2d_ljsm_Tp100` reaches only $N=512$ ($M=50$), with $k_{\mathrm{MLE}}$ rising $1.265\to1.406\to1.557$; larger $N$ are needed to test asymptotic stationarity.
5. **Residual rare closed-loop misses in `val_h4_*`:** At production $h_0$, `1/20` (2D IPL), `2/40` (2D Harm), `4/35` (3D IPL), and `1/30` (2D $T_p=0.08$) matched pairs missed an earlier narrow loop relative to $h_0/4$, causing $+3.3\%$ to $+9.4\%$ mean shifts (with statistically indistinguishable $k_{\mathrm{MLE}}$, KS $p=1.000$).
6. **Direct $\mathcal{D}(\omega)$ spectrum not measured:** We measured $P(x_1)$ and $\omega_0$ at $N=256$, not the full nonphononic density of states $\mathcal{D}(\omega)\sim\omega^\beta$, so we cannot directly separate $\beta\ne4$ from failure of $x\sim\omega^3$ as the microscopic mechanism behind $\theta<2/3$ in 2D.

---

## 9. Exact Reproduce Command

From `submission/PC-003905/` (~17 seconds, single-threaded, compiles `aqs_x1_2d`/`aqs_x1_3d`, runs all 3 analytical-vs-FD self-tests, regenerates `results/master_summary.json` and `figs/fig1..3.png`, and verifies byte-identical deterministic reproduction of the first 5 samples of `data/2d_ipl_Tp050_N64_p1.dat`):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 bash reproduce.sh --spot
```
