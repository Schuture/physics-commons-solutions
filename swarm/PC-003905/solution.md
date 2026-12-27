# PC-003905: Is the initial plastic strain-threshold exponent 2/3 in isotropic structural glasses?

## 1. Verdict and Scope

**Claim: `partial result` (finite-size Weibull fits on fixed-$\gamma=0$, constant-volume quenched 2D glasses yield whole-distribution exponents below $2/3$, but small-$x$ cuts and system-size trends show that the asymptotic small-$x$, large-$N$ limit has not been reached)**

Using exact Lees-Edwards athermal quasistatic shear (AQS) simulations (`aqs_x1.c`, 6,055 total first-event measurements across 5 production ensembles, 42 data files, 0 failed searches), we test the conjectured small-threshold pseudogap $p(x)\propto x^{\theta}$ with $\theta=2/3$ (extreme-value scaling $\langle x_1(N)\rangle \sim N^{-3/5}=N^{-0.600}$, Weibull shape $k=1+\theta=5/3=1.667$) against the mean-field elastoplastic prediction $\theta=1/2$ ($\langle x_1\rangle \sim N^{-2/3}=N^{-0.667}$, $k=3/2=1.500$) and free-$\theta$ / crossover models.

Because PC-003905 concerns the small-$x$, large-system limit—which these finite-size datasets do not establish has been reached—we report fitted Weibull exponents at accessible sizes alongside their explicit dependence on small-$x$ right-censoring cuts and system size $N$:

- **2D repulsive $C^2$ IPL ($r^{-12}$, $T_p=0.50$, $N=64\text{--}4096$, $M=1755$):** On the main range $N=128\text{--}2048$ ($M=1220$, held-out $N=4096$), whole-distribution fits fall well below both $\theta=2/3$ and $\theta=1/2$: WLS mean $\alpha=-0.6875\pm0.0250$ ($z_{2/3}=-3.51$, $z_{1/2}=-0.84$), joint EVT-Weibull $\hat\theta=0.3639\pm0.0258$ ($p_{2/3}=2.1\times10^{-29}$, $p_{1/2}=2.25\times10^{-7}$, $\Delta\ell_{2/3-1/2}=-49.98$), shape-only pooled MLE (free $\lambda_N$) $\hat\theta_{\mathrm{shape}}=0.3287\pm0.0296$ ($\sigma_0$-adjusted $0.3806$, $p_{2/3}=3.13\times10^{-27}$, $p_{1/2}=1.88\times10^{-8}$), collapsed KS $p=0.691$ (free) vs $1.4\times10^{-9}$ ($2/3$) and $0.00826$ ($1/2$), and held-out $N=4096$ ($M=35$) $\langle x_1\rangle=(2.046\pm0.331)\times10^{-3}$ vs free $2.235\times10^{-3}$ ($z=-0.57$), $2/3$: $3.291\times10^{-3}$ ($z=-3.76$), $1/2$: $2.693\times10^{-3}$ ($z=-1.96$). **Small-$x$ cut and size dependence:** Unlike the whole-distribution value (which remains $\hat\theta_{\mathrm{shape}}=0.304\pm0.044$, $p_{2/3}=8.6\times10^{-15}$, on $N\ge512$), restricting to the lower tail at each $N\ge512$ ($N=512\text{--}4096$, $M=505$, Type-II right-censored Weibull MLE with free scale per $N$) shifts $\hat\theta$ substantially upward: keeping the lowest 50% ($r=253/505$) gives $\hat\theta=0.490\pm0.087$ ($p_{2/3}=0.049$, $p_{1/2}=0.905$; $\sigma_0$-adjusted $0.545\pm0.090$), and keeping the lowest 25% ($r=127/505$) gives $\hat\theta=0.606\pm0.138$ ($p_{2/3}=0.665$, $p_{1/2}=0.430$; $\sigma_0$-adjusted $0.690\pm0.145$), compatible with $\theta=2/3$. Fixed-$x$ right-censored cuts show the same upward trend at small $x$ ($x\le0.002$, $N\ge128$, $n=130/1255$: $\hat\theta=0.634\pm0.138$ free-scale, $0.628\pm0.137$ joint EVT, $p_{2/3}=0.78\text{--}0.81$). Parametric bootstrap (500 pure-Weibull draws at $N=512\text{--}4096$) shows that finite-sample MLE bias accounts for only $+0.045$ of the $+0.303$ upward shift at $q=0.25$ (one-sided $p=0.008$; $p=0.002$ at $q=0.50$), indicating non-Weibull lower-vs-upper-tail contrast (and substantial cut sensitivity) at $N\ge512$ (§5.3).
- **2D repulsive $C^1$ Harmonic spheres ($T_p=0.05$, $N=64\text{--}8192$, $M=1805$):** On $N=128\text{--}4096$ ($M=1285$, held-out $N=8192$), WLS mean scaling $\alpha=-0.6195\pm0.0226$ ($\theta_{\mathrm{FSS}}=0.614\pm0.059$, $z_{2/3}=-0.86$) does **not** separate from $\theta=2/3$ by itself, whereas whole-distribution Weibull fits sit well below both $2/3$ and $1/2$: $\hat\theta_{\mathrm{joint}}=0.3282\pm0.0234$ ($p_{2/3}=1.26\times10^{-43}$, $p_{1/2}=7.4\times10^{-13}$), $\hat\theta_{\mathrm{shape}}=0.2230\pm0.0266$ ($\sigma_0$-adjusted $0.2526$, $p_{2/3}=7.16\times10^{-54}$; collapsed KS $p=8.2\times10^{-4}$ because $k_{\mathrm{MLE}}$ drifts $1.12\to1.28\text{--}1.40$ across $N$). Held-out $N=8192$ ($M=20$): $(1.094\pm0.204)\times10^{-3}$ vs $2/3$: $1.533\times10^{-3}$ ($z=-2.15$). **Small-$x$ cut and size dependence:** Under the same $N\ge512$ ($N=512\text{--}8192$, $M=555$) free-scale right-censored test, harmonic spheres **stay below $2/3$**: whole distribution $\hat\theta=0.277\pm0.043$ ($p_{2/3}=1.1\times10^{-17}$), lowest 50% ($r=278/555$) $\hat\theta=0.291\pm0.072$ ($p_{2/3}=1.4\times10^{-6}$, $p_{1/2}=0.0055$), and lowest 25% ($r=140/555$) $\hat\theta=0.340\pm0.110$ ($p_{2/3}=0.0057$, $p_{1/2}=0.160$; $\sigma_0$-adjusted $0.394\pm0.114$, $p_{2/3}=0.024$; bootstrap tail-shift $p=0.412$), and fixed-$x$ cuts down to $x\le0.001$ stay at $\hat\theta=0.10\text{--}0.32$ ($p_{2/3}\le0.003$). Restricting further to $N\ge1024$ ($M=315$) leaves the full distribution ($0.363\pm0.060$, $p_{2/3}=1.2\times10^{-6}$) and lowest 50% ($0.387\pm0.102$, $p_{2/3}=0.0097$) below $2/3$, while the lowest 25% ($r=80$) becomes noisy ($0.566\pm0.169$, $p_{2/3}=0.561$; joint EVT $0.412\pm0.127$, $p_{2/3}=0.056$).
- **2D attractive $C^2$ 65:35 Kob-Andersen LJ ($T_p=1.00$, $N=128\text{--}512$, $M=290$):** Pooled whole-distribution fits across $N=128\text{--}512$ give $\hat\theta_{\mathrm{joint}}=0.3758\pm0.0589$ ($p_{2/3}=2.2\times10^{-6}$, $p_{1/2}=0.038$), $\hat\theta_{\mathrm{shape}}=0.3534\pm0.0630$ ($p_{2/3}=2.4\times10^{-6}$, $p_{1/2}=0.023$), and WLS mean $\alpha=-0.6355\pm0.0772$ ($z_{2/3}=-0.46$). **Size and small-$x$ dependence:** Per-$N$ fitted $\hat\theta_k$ drifts monotonically upward across the available sizes—$0.265\pm0.083$ ($N=128$) $\to$ $0.406\pm0.110$ ($N=256$) $\to$ $0.557\pm0.172$ (Fisher SE; observed Hessian SE $\pm0.175$) at $N=512$ alone ($M=50$)—so the largest size $N=512$ alone does **not** reject $\theta=2/3$ ($p_{2/3}=0.538$, $p_{1/2}=0.741$; lowest 50%: $0.405\pm0.262$, lowest 25%: $0.518\pm0.414$) and shows no plateau with $N$.
- **3D repulsive $C^2$ IPL ($r^{-12}$, $T_p=0.50$, $N=64\text{--}2048$, $M=930$):** Fitted Weibull exponents are significantly higher than in 2D IPL ($\approx3.0\sigma$ in whole-distribution $\hat\theta_{\mathrm{shape}}$). On the main range $N=256\text{--}1024$ ($M=350$, held-out $N=2048$): $\alpha=-0.5478\pm0.0698$, $\hat\theta_{\mathrm{joint}}=0.5603\pm0.0606$ ($p_{2/3}=0.084$, $p_{1/2}=0.315$), $\hat\theta_{\mathrm{shape}}=0.5292\pm0.0634$ ($\sigma_0$-adjusted $0.5722$, $p_{2/3}=0.034$, $p_{1/2}=0.644$). Including $N=2048$ ($M=380$): $\alpha=-0.5789\pm0.0517$, $\hat\theta_{\mathrm{joint}}=0.5637\pm0.0560$ ($p_{2/3}=0.070$, $p_{1/2}=0.251$), $\hat\theta_{\mathrm{shape}}=0.5291\pm0.0610$ ($p_{2/3}=0.027$, $p_{1/2}=0.631$). Under $N\ge512$ ($512\text{--}2048$, $M=200$) right-censored cuts (free scale per $N$), whole distribution gives $0.560\pm0.085$ ($p_{2/3}=0.216$), lowest 50% gives $0.667\pm0.155$ ($p_{2/3}=0.999$), and lowest 25% gives $0.586\pm0.215$ ($p_{2/3}=0.712$), compatible with both $\theta=1/2$ and $\theta=2/3$.
- **Deeply annealed 2D IPL ($T_p=0.08$, Swap MC `mc=2000`, $N=128\text{--}1024$, $M=530$):** A single Weibull fails to fit the distribution ($k_{\mathrm{MLE}}$ drops from $2.782\to2.430\to2.315\to1.674$ with $N$; collapsed KS $p=0.0011$). A two-term crossover cumulative hazard $F(x)=a x^{1+\theta}+b x^{1+\theta_2}$ improves log-likelihood by $2\Delta\ell=79.72$ ($\Delta\mathrm{BIC}=-73.24$ at fixed $\theta=1/3$, $-71.01$ at $1/2$, $-66.47$ at $2/3$, $-67.17$ free $\hat\theta=0.2654, \hat\theta_2=2.912$), with soft-spot hazard depleted by $F_{T_p=0.50}(x)/F_{T_p=0.08}(x)=9.89\pm0.56$ across $x\in[0.012,0.025]$ ($\sim12\times$ prefactor drop at $\theta=1/3$), supporting the crossover picture of `arXiv:1806.09134v2`. **Inconclusive small-$x$ exponent:** In the right-censored small-$x$ EVT MLE, $\theta=2/3$ is rejected at the 5% level **only** at the $x\le0.030$ cut ($n=105/530$: $\hat\theta=0.372\pm0.128$, $p_{2/3}=0.031$), whereas neighboring cuts do not reject $2/3$: $x\le0.020$ ($n=69$: $\hat\theta=0.474\pm0.173$, $p_{2/3}=0.283$), $x\le0.025$ ($n=86$: $\hat\theta=0.391\pm0.145$, $p_{2/3}=0.073$), $x\le0.035$ ($n=135$: $\hat\theta=0.476\pm0.120$, $p_{2/3}=0.127$), and $x\le0.040$ ($n=161$: $\hat\theta=0.511\pm0.111$, $p_{2/3}=0.176$). The deeply annealed small-$x$ exponent is therefore **inconclusive** at $N\le1024$.

**Ensemble-definition caveat:** Relaxing the finite-$N$ residual shear stress $\sigma_0\sim N^{-1/2}$ to $\sigma_{xy}=0$ (shear-stabilized ensemble, `val_zerosig_2d_ipl_N256`, $M=180$, $\mathrm{SD}(\sigma_0)=1.126\times10^{-5}$) triggers plastic events in **66.1%** of $N=256$ configurations, raises $\langle x_1\rangle$ by $+14.6\%$ ($1.755\times10^{-2}\to2.011\times10^{-2}$, paired Wilcoxon $p=0.00911$), and shifts Weibull shape upward from $k=1.352$ to $k=1.557$ ($\theta_k=0.557\pm0.090$). This closely parallels `arXiv:2104.09181v2` (Krishnan, Ramola & Karmakar 2022), which reported $\theta\approx0.4\to0.45$ between unstrained and shear-stabilized ensembles. Linear $\sigma_0$ regression shifts whole-distribution $\hat\theta_{\mathrm{shape}}$ only modestly in our fixed-$\gamma=0$ suites ($0.329\to0.381$ in 2D IPL, $0.223\to0.253$ in 2D Harmonic, $0.529\to0.572$ in 3D IPL), while raising the 2D IPL $N\ge512$ lowest-25% estimate from $0.606$ to $0.690\pm0.145$. Full finite-size scaling in the shear-stabilized ($\sigma_{xy}=0$) ensemble remains an open question.

---

## 2. Prior Art and Novelty Check

All eleven cited arXiv preprints below were read directly in full text. One additional bibliographic reference (`doi:10.1016/j.jmps.2021.104671`, Ruan, Patinet & Falk, JMPS 2022) was not opened and is not quoted.

1. **`arXiv:2610.09619v1`** (Suda, Lerner & Bouchbinder, Oct 2026): Studies the anharmonic Hamiltonian mean-field oscillator model $H=\frac12\sum k_i x_i^2+\frac{1}{4!}\sum x_i^4+\sum_{i<j} J_{ij} x_i x_j - f(t)\sum x_i$, proving $p(f_c)\sim f_c^{2/3}$, $\langle f_c\rangle\sim N^{-3/5}$, $p(\Delta U_c)\sim(\Delta U_c)^{1/4}$, and $\langle\Delta U_c\rangle\sim N^{-4/5}$. It explicitly notes that while these predictions apply to the mean-field model and are proposed for finite-D glasses, *"they have been neither comprehensively tested nor verified so far."*
2. **`arXiv:1912.10930v2`** / PRE 101, 032130 (Kapteijns, Richard & Lerner, 2020): Derives Eq. (38), predicting $p(x)\sim x^{2/3}$ ($\theta=2/3$) from cubic nonlinear quasilocalized excitations (NQEs) with $\mathcal{D}(\omega)\sim\omega^4$ and $x\sim\omega^3$.
3. **`arXiv:1806.09134v2`** / PRE 98, 063001 (Lerner, Procaccia, Rainone & Singh, 2018): Introduces the 2D polydisperse $r^{-12}$ soft-sphere model used in our Suites 1 & 4 and proposes the two-term crossover model Eq. (5) $P(x)=c\frac53 x^{2/3}+(1-c)5x^4$, noting explicitly that *"this choice [$\theta=2/3$ which implies $\alpha=-3/5=0.6$] is arbitrary and not relevant to the discussion that follows."*
4. **`arXiv:1509.04907v1`** / PRE 92, 062302 (Hentschel, Jaiswal, Procaccia & Sastry, 2015): Reviews quenched-at-$\gamma=0$ plasticity onset, noting $\eta\approx0.6$ ($\beta\approx-0.62$) in 2D *"without any claim for universality"* alongside scaling Eq. (4) with $\alpha=1/3, \beta=-2/3$ ($\theta=1/2$).
5. **`arXiv:1908.08820v3`** / PNAS 117, 86 (Shang, Guan & Barrat, 2020): Measures first-event/avalanche strain in 2D golden-ratio binary LJ ($N_L:N_S=(1+\sqrt{5})/4$) and 3D 80:20 force-shifted KA-LJ, fitting $\langle\epsilon_\gamma\rangle|_{\gamma=0}\sim N^{-0.66\pm0.02}$ in 3D across thermal histories (matching Lin & Wyart 2016, $\theta\approx1/2$).
6. **`arXiv:1908.01081v4`** / Soft Matter 16, 8940 (Ruscher & Rottler, 2020): Using the frozen-matrix method in 2D binary LJ, reports $\theta=0.61$ (residual stresses) and $\theta=0.65$ (yield strains).
7. **`arXiv:2104.09181v2`** / Soft Matter 18, 3395 (Krishnan, Ramola & Karmakar, 2022): Measures $\Delta\gamma_1$ directly and reports that $\theta$ *"seems to increase from $\theta\approx0.4$ to $\theta\approx0.45$ between the unstrained and shear-stabilized ensembles"* (with $D(\omega_{\min})\sim\omega_{\min}^5$ in shear-stabilized vs $\omega_{\min}^4$ in unstrained ensembles). Our 2D fixed-$\gamma=0$ vs $\sigma_{xy}=0$ results closely parallel this distinction.
8. **`arXiv:2303.12887v1`** / PRE 108, 044124 (Richard, Kapteijns & Lerner, 2023): Uses nonlinear mode searches to isolate low-energy QLEs without phonon hybridization.
9. **`arXiv:2306.04917v2`** (Sreekumari et al., Oct 2025): Uses the soft-matrix local yield-stress method and reports Weibull fits with shape $\beta=1+\theta$ referencing $1.5$ (poorly aged) and $1.85$ (well aged, $\theta=0.85$).
10. **`arXiv:2307.07866v1`** (Rottler, Ruscher & Sollich, 2023): Thawed-matrix method for local mechanical properties.
11. **`arXiv:2401.09385v1`** / Nat. Rev. Phys. (Berthier, Biroli, Manning & Zamponi, 2025): Reviews yielding and plasticity in amorphous solids, framing the pseudogap exponent $\theta$ as an open problem.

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
- **Multi-trigger, bisection, and robustness audit (`master_report.py` `robustness_audit`):** Events trigger on dissipated work (`work_tol=1e-6`), displacement jumps (`dr_max`), or periodic return-to-$\gamma_k$ irreversibility checks (`check_every=6`, `back_dr=1e-4`, `back_dU=1e-8`). Elastic turning points $d\sigma/d\gamma=0$ are intentionally *not* used as bisection triggers. After bracketing down to `bw_rel=1e-2` (or `hmin=h0/20`), the system is unloaded to $\gamma_{\mathrm{lo}}$ (`d_back`, `dU_back`) and all the way to $\gamma=g_{\mathrm{off}}$ (`irrev0_dr`, `irrev0_dU`). Audit of all 6,055 rows: **6,038/6,055 (99.72%)** satisfy `d_back > 1e-4`; the remaining 17 rows (0.28%; all with `dU_back <= 7.82e-14`) are `0` in `2d_ipl_Tp050`, `0` in `3d_ipl_Tp050`, `0` in `2d_ljsm_Tp100`, `14/1805` in `2d_harm_Tp005`, `1/530` in `2d_ipl_Tp008`, `1/80` in `bothdirs`, and `1/180` in `val_zerosig`. Dropping all 17 rows leaves main-range fits unchanged (`2d_harm_Tp005`: $\hat\theta_{\mathrm{joint}}=0.338, \hat\theta_{\mathrm{shape}}=0.235$; `2d_ipl_Tp008`: $1.545 / 1.563$). Exact left-truncation at $x>2h_{\min}$ and $x>4h_{\min}$ leaves whole-distribution $\hat\theta_{\mathrm{shape}}$ unchanged (`2d_ipl_Tp050`: `0.326 / 0.323` with 0/0 rows dropped vs `0.329`; `2d_harm_Tp005`: `0.228 / 0.230` with 2/4 rows dropped vs `0.223`), ruling out bottom-edge step-size resolution bias. (Minor code note: when `g_lo==0`, `irrev0_dU` stores unsigned `dU_back` rather than signed `U0-U`; `analyze_x1.py` and `master_report.py` gate solely on `irrev0_dr > 1e-4`.)

### 3.3 Analytical vs Finite-Difference Self-Tests (`reproduce.sh`)

| Model | `grad_fd_err` | `sxy_fd_err` | `cell_f_err` | `hess_fd_err` | `tau_fd_err` | `kap_fd_err` | `quench_fmax` |
|---|---|---|---|---|---|---|---|
| 2D `pot=0` IPL | `1.321e-09` | `2.023e-10` | `1.915e-15` | `5.328e-08` | `7.335e-06` | `3.189e-09` | `9.607e-13` |
| 2D `pot=3` Harm | `2.270e-11` | `2.601e-13` | `3.383e-17` | `1.744e-09` | `6.770e-06` | `2.832e-11` | `9.797e-13` |
| 3D `pot=0` IPL | `8.689e-07` | `1.624e-10` | `0.000e+00` | `3.573e-08` | `1.750e-04` | `9.055e-10` | `9.729e-13` |

---

## 4. Statistical Framework

Implemented in `analyze_x1.py` and `master_report.py`:

- **Per-$N$ Weibull MLE:** $p(x)=(k/\lambda)(x/\lambda)^{k-1}\exp[-(x/\lambda)^k]$, $\hat\theta_k=\hat k-1$, asymptotic Fisher SE $\mathrm{SE}(\hat k)=\sqrt{6/\pi^2}\,\hat k/\sqrt{M}$ (profile-likelihood Hessian SE agrees to within $\sim1\text{--}2\%$); bootstrap SEs (2000 resamples) for $\ln\langle x_1\rangle$, $\ln\mathrm{med}$, $\ln q_{10}$, $\ln q_{90}$.
- **WLS power-law FSS:** $\ln y(N)=c+\alpha\ln N$ with $\theta_{\mathrm{FSS}}=-1/\alpha-1$, $\chi^2/\mathrm{dof}$ goodness of fit, and $z$-scores vs $\alpha=-3/5$ ($\theta=2/3$) and $\alpha=-2/3$ ($\theta=1/2$).
- **Joint EVT-Weibull MLE:** $x_1(N)\sim\mathrm{Weibull}(k=1+\theta,\lambda_N=A N^{-1/(1+\theta)})$ across fit sizes, comparing free $\theta$ vs fixed $2/3$ and $1/2$ via LRT ($2\Delta\ell$, 1 dof), AIC/BIC, collapsed KS tests, and **held-out prediction on the largest simulated $N$**.
- **Shape-only pooled MLE:** Free $\lambda_N$ at each $N$ with shared $k=1+\theta$ (tests Weibull shape independently of the FSS power law), plus per-$N$ log-space covariate adjustments for linear $\sigma_0$, quadratic $\sigma_0$, and $\sigma_0+e_{\mathrm{IS}}$.
- **Small-$x$ right-censored Weibull MLEs (Type-II quantile cuts and Type-I fixed-$x$ cuts) and exact profile-likelihood CIs:**
  - *Per-$N$ quantile cuts (`rc_weibull_shape_quantile`, `rc_weibull_joint_quantile`):* At each $N$, keep the lowest $r_N=\lceil q M_N\rceil$ order statistics $x_{(1)}\le\dots\le x_{(r_N)}$ and right-censor the remaining $M_N-r_N$ observations at $x_c=x_{(r_N)}$ using exact Weibull survival $\exp[-(x_c/\lambda_N)^k]$, with either free scale $\lambda_N$ per $N$ or joint EVT scaling $\lambda_N=AN^{-1/k}$. Floor censoring ($r_N=\lfloor q M_N\rfloor$) and exact 95% profile-likelihood confidence intervals (PL-CI, $2[\ell_{\max}-\ell(\theta)]\le\chi^2_{1,0.95}$, matching the LRT $p$-value exactly) are computed alongside Hessian SEs.
  - *Fixed-$x$ right-censored cuts (`rc_weibull_fixed_x`):* Right-censor all observations above a fixed threshold $x_c$ using exact survival $\exp[-N F(x_c)]$ (joint EVT) or $\exp[-(x_c/\lambda_N)^k]$ (free scale per $N$), with exact 95% PL-CIs.
  - *Exact scale-invariant marginal (REML) likelihood (`marginal=True`):* Integrating out the $G$ free nuisance scale parameters $\lambda_1,\dots,\lambda_G$ under the scale-invariant Haar measure $\prod_g d\lambda_g/\lambda_g$ yields the exact marginal log-likelihood $\ell_{\mathrm{marg}}(k)=\sum_{g=1}^G \ell_{p,g}(k)-G\ln k$, which removes the $O(G/R)$ Neyman-Scott incidental-parameter upward bias in small right-censored tails.
  - *Parametric bootstrap tail-shift check:* Generates 500 pure-Weibull synthetic datasets matching the exact $(N, M_N)$ sample sizes to measure finite-sample incidental-parameter bias of Type-II right-censored free-scale MLE and test whether observed shifts $\hat\theta_q-\hat\theta_{\mathrm{full}}$ exceed pure-Weibull sampling fluctuations.
  - *Model-free pooled Hill / truncated-Pareto spacing estimator (`pooled_hill_tail`):* Without assuming a Weibull upper tail or estimating scale parameters $\lambda_N$, pure power-law behavior $p(x)\propto x^\theta$ below $u_g=x_{g,(r_g+1)}$ implies $Z_{g,i}=\ln(u_g/x_{g,(i)})\stackrel{\mathrm{i.i.d.}}{\sim}\mathrm{Exp}(1+\theta)$ and $2(1+\theta)\sum_{g,i} Z_{g,i}\sim\chi^2_{2R}$, yielding exact finite-sample unbiased estimates $\hat\theta_{\mathrm{unb}}=(R-1)/S-1$, exact 95% $\chi^2$ CIs, and exact Weibull-truncation-adjusted estimates (multiplying $k$ by $c_W(q)=\int_0^1(-\ln t)e^{-at}dt/[(1-e^{-a})/a]$, $a=-\ln(1-q)$).
- **Gamma-mixed Weibull (Burr-XII) overdispersion test & residual GOF (`burr_xii_shape_mle`):** Fits $S_N(x)=[1+(x/\lambda_N)^{1+\theta}/\nu]^{-\nu}$ (representing sample-to-sample heterogeneity in soft-spot rate with $\mathrm{CV}=1/\sqrt{\nu}$, reducing to pure Weibull as $\nu\to\infty$) against pure Weibull via LRT ($2\Delta\ell$) and BIC, complemented by Cramér-von Mises (CvM) and Anderson-Darling (AD) tests on pooled Weibull residuals $u_{ij}=(x_{ij}/\hat\lambda_N)^{\hat k}$.
- **Crossover cumulative hazard** (generalizing `arXiv:1806.09134v2` Eq. 5): $F(x)=ax^{1+\theta}+bx^{1+\theta_2}$, $S_N(x)=\exp(-NF(x))$.

---

## 5. Production Results

### 5.1 Main-Range Whole-Distribution Fits and Held-Out Largest $N$

*All fits in Table 5.1 use the full threshold distribution ($q=1.00$) over each suite's main fit range. Because the problem concerns the small-$x$, large-$N$ limit, see **§5.3** directly below for how the 2D exponents depend on small-$x$ right-censoring cuts and system size.*

| Suite (Main $N$, Held-out, $M_{\mathrm{main}}$) | WLS $\langle x_1\rangle$ $\alpha$ ($z_{2/3}$, $z_{1/2}$) | Joint EVT $\hat\theta$ ($p_{2/3}$, $p_{1/2}$, $\Delta\ell_{2/3-1/2}$) | Shape-only $\hat\theta_{\mathrm{shape}}$ ($\sigma_0$-adj, $p_{2/3}$, $p_{1/2}$) | Coll. KS $p$ (free / $2/3$ / $1/2$) | Held-out $N$: obs vs free / $2/3$ / $1/2$ ($z$) |
|---|---|---|---|---|---|
| `2d_ipl_Tp050` ($128..2048$, hold `4096`, 1220) | $-0.6875\pm0.0250$ ($-3.51$, $-0.84$) | $0.3639\pm0.0258$ ($2.1\times10^{-29}$, $2.25\times10^{-7}$, $-49.98$) | $0.3287\pm0.0296$ ($0.3806$, $3.1\times10^{-27}$, $1.9\times10^{-8}$) | $0.691$ / $1.4\times10^{-9}$ / $0.0083$ | `4096`: $2.046\pm0.331$ vs $2.235$ ($-0.57$) / $3.291$ ($-3.76$) / $2.693$ ($-1.96$) $\times10^{-3}$ |
| `2d_harm_Tp005` ($128..4096$, hold `8192`, 1285) | $-0.6195\pm0.0226$ ($-0.86$, $+2.09$) | $0.3282\pm0.0234$ ($1.3\times10^{-43}$, $7.4\times10^{-13}$, $-70.20$) | $0.2230\pm0.0266$ ($0.2526$, $7.2\times10^{-54}$, $3.7\times10^{-23}$) | $8.2\times10^{-4}$ / $6.6\times10^{-20}$ / $2.2\times10^{-10}$ | `8192`: $1.094\pm0.204$ vs $0.904$ ($+0.93$) / $1.533$ ($-2.15$) / $1.206$ ($-0.55$) $\times10^{-3}$ |
| `3d_ipl_Tp050` ($256..1024$, hold `2048`, 350) | $-0.5478\pm0.0698$ ($+0.75$, $+1.70$) | $0.5603\pm0.0606$ ($0.084$, $0.315$, $-0.99$) | $0.5292\pm0.0634$ ($0.5722$, $0.034$, $0.644$) | $0.755$ / $0.392$ / $0.784$ | `2048`: $5.824\pm0.717$ vs $5.624$ ($+0.28$) / $6.082$ ($-0.36$) / $5.364$ ($+0.64$) $\times10^{-3}$ |
| `2d_ljsm_Tp100` ($128..256$, hold `512`, 240) | $-0.5745\pm0.1359$ ($+0.19$, $+0.68$) | $0.3369\pm0.0661$ ($2.2\times10^{-6}$, $0.016$, $-8.33$) | $0.3191\pm0.0674$ ($0.4017$, $1.2\times10^{-6}$, $0.0094$) | $0.809$ / $0.0035$ / $0.172$ | `512`: $1.166\pm0.104$ vs $1.060$ ($+1.02$) / $1.301$ ($-1.30$) / $1.180$ ($-0.14$) $\times10^{-2}$ |
| `2d_ipl_Tp008` ($128..512$, hold `1024`, 480) | $-0.4338\pm0.0365$ ($+4.55$, $+6.37$) | Single Weibull fails: $1.524\pm0.089$ | $1.537\pm0.097$ (see §5.5 crossover) | $0.0011$ / $1.5\times10^{-11}$ / $1\times10^{-12}$ | `1024`: $2.749\pm0.231$ vs $3.105$ ($-1.54$) / $2.185$ ($+2.44$) / $1.978$ ($+3.34$) $\times10^{-2}$ |

*Small-$x$ cut and largest-$N$ contrast for the three headline 2D suites (full tables in §5.3):*
- `2d_ipl_Tp050` at $N\ge512$ ($512\text{--}4096$, free scale per $N$): whole distribution $0.304\pm0.044$ ($p_{2/3}=8.6\times10^{-15}$) rises to $0.490\pm0.087$ ($p_{2/3}=0.049$) on the lowest 50% and $0.606\pm0.138$ ($p_{2/3}=0.665$) on the lowest 25%, compatible with $2/3$.
- `2d_harm_Tp005` at $N\ge512$ ($512\text{--}8192$, free scale per $N$): stays below $2/3$ under the same test—whole distribution $0.277\pm0.043$ ($p_{2/3}=1.1\times10^{-17}$), lowest 50% $0.291\pm0.072$ ($p_{2/3}=1.4\times10^{-6}$), lowest 25% $0.340\pm0.110$ ($p_{2/3}=0.0057$).
- `2d_ljsm_Tp100`: per-$N$ $\hat\theta_k$ drifts upward $0.265\to0.406\to0.557$, and $N=512$ alone ($\hat\theta=0.557\pm0.172$ Fisher / $\pm0.175$ Hessian, $p_{2/3}=0.538$) does not reject $2/3$.

*Covariate stability & mean-FSS vs shape notes:* In `2d_harm_Tp005`, WLS mean scaling ($\theta_{\mathrm{FSS}}=0.614\pm0.059$, $z_{2/3}=-0.86$) does not separate from $2/3$ alone; the low fitted exponent comes from the Weibull shape ($\hat\theta_{\mathrm{shape}}=0.2230\pm0.0266$) and joint EVT likelihood ($\hat\theta=0.3282\pm0.0234$), while collapsed KS fails ($p=8.2\times10^{-4}$) as $k_{\mathrm{MLE}}$ drifts from $1.12$ ($N=256$) to $1.28\text{--}1.40$ ($N\ge1024$). Quadratic $\sigma_0$ and linear $\sigma_0+e_{\mathrm{IS}}$ adjustments (`master_summary.json` `robustness_audit.covariate_adjustments`) leave whole-distribution $\hat\theta_{\mathrm{shape}}$ consistent: $0.378 / 0.387$ (`2d_ipl_Tp050`), $0.251 / 0.269$ (`2d_harm_Tp005`), and $0.573 / 0.572$ (`3d_ipl_Tp050`).

### 5.2 Whole-Distribution Fit-Range Sensitivity (All Numbers Synced to `master_summary.json`)

| Subset | $M$ | WLS $\langle x_1\rangle$ $\alpha$ ($\chi^2/\mathrm{dof}$, $p$) | Joint $\hat\theta$ ($p_{2/3}$, $p_{1/2}$) | Shape-only $\hat\theta_{\mathrm{shape}}$ ($p_{2/3}$, $p_{1/2}$) |
|---|---:|---|---|---|
| `2d_ipl_Tp050` $64..4096$ | 1755 | $-0.6748\pm0.0173$ ($8.00/5$, $0.156$) | $0.3580\pm0.0197$ ($6.8\times10^{-51}$, $1.7\times10^{-12}$) | $0.2884\pm0.0240$ ($1.7\times10^{-49}$, $2.0\times10^{-17}$) |
| `2d_ipl_Tp050` $128..4096$ | 1255 | $-0.6985\pm0.0231$ ($5.58/4$, $0.233$) | $0.3575\pm0.0246$ ($2.8\times10^{-33}$, $1.4\times10^{-8}$) | $0.3249\pm0.0290$ ($7.5\times10^{-29}$, $4.6\times10^{-9}$) |
| `2d_ipl_Tp050` $256..4096$ | 855 | $-0.6984\pm0.0329$ ($5.58/3$, $0.134$) | $0.3443\pm0.0308$ ($2.5\times10^{-23}$, $8.4\times10^{-7}$) | $0.3235\pm0.0348$ ($1.0\times10^{-20}$, $8.5\times10^{-7}$) |
| `2d_ipl_Tp050` $512..4096$ | 505 | $-0.7732\pm0.0550$ ($2.71/2$, $0.258$) | $0.2972\pm0.0396$ ($1.0\times10^{-18}$, $6.9\times10^{-7}$) | $0.3037\pm0.0441$ ($8.6\times10^{-15}$, $1.7\times10^{-5}$) |
| `2d_harm_Tp005` $128..8192$ | 1305 | $-0.6277\pm0.0212$ ($3.51/5$, $0.622$) | $0.3341\pm0.0227$ ($1.3\times10^{-44}$, $9.3\times10^{-13}$) | $0.2239\pm0.0264$ ($2.0\times10^{-54}$, $2.5\times10^{-23}$) |
| `2d_harm_Tp005` $512..8192$ | 555 | $-0.6366\pm0.0441$ ($2.57/3$, $0.463$) | $0.3328\pm0.0387$ ($2.1\times10^{-16}$, $2.5\times10^{-5}$) | $0.2769\pm0.0425$ ($1.1\times10^{-17}$, $4.7\times10^{-7}$) |
| `2d_harm_Tp005` $1024..8192$ | 315 | $-0.6760\pm0.0697$ ($2.04/2$, $0.361$) | $0.3789\pm0.0552$ ($6.0\times10^{-7}$, $0.031$) | $0.3629\pm0.0596$ ($1.2\times10^{-6}$, $0.025$) |
| `3d_ipl_Tp050` $64..2048$ | 930 | $-0.5033\pm0.0240$ ($3.66/4$, $0.455$) | $0.5433\pm0.0325$ ($1.9\times10^{-4}$, $0.18$) | $0.4072\pm0.0360$ ($4.7\times10^{-12}$, $0.011$) |
| `3d_ipl_Tp050` $256..2048$ | 380 | $-0.5789\pm0.0517$ ($0.48/2$, $0.788$) | $0.5637\pm0.0560$ ($0.070$, $0.25$) | $0.5291\pm0.0610$ ($0.027$, $0.63$) |
| `3d_ipl_Tp050` $512..2048$ | 200 | $-0.6218\pm0.0904$ ($0.14/1$, $0.707$) | $0.5672\pm0.0804$ ($0.22$, $0.40$) | $0.5595\pm0.0853$ ($0.22$, $0.48$) |
| `2d_ljsm_Tp100` $128..512$ | 290 | $-0.6355\pm0.0772$ ($0.30/1$, $0.586$) | $0.3758\pm0.0589$ ($2.2\times10^{-6}$, $0.038$) | $0.3534\pm0.0630$ ($2.4\times10^{-6}$, $0.023$) |
| `2d_ljsm_Tp100` $256..512$ | 150 | $-0.7116\pm0.1595$ (0 dof) | $0.4459\pm0.0899$ ($0.017$, $0.55$) | $0.4525\pm0.0941$ ($0.028$, $0.62$) |

### 5.3 Small-$x$ Cut and System-Size Dependence

To test whether the whole-distribution Weibull exponents in §5.1–§5.2 reflect the asymptotic small-$x$, large-$N$ tail, Table 5.3a reports Type-II right-censored Weibull MLEs keeping only the lowest quantile fraction $q$ of thresholds at each $N$ (with free scale $\lambda_N$ per $N$, alongside the constrained joint-EVT estimate), and Table 5.3b reports Type-I fixed-$x$ right-censored cuts (`master_summary.json` `tail_cuts` and `bootstrap_tail_shift`; see also `figs/fig4_tail_cuts.png`).

**Table 5.3a: Per-$N$ Quantile Right-Censored Weibull MLE ($r_N=\lceil q M_N\rceil$, Free Scale per $N$ vs Joint EVT)**

| Suite & Size Range | $q=1.00$ (full) Free-scale ($p_{2/3}$) | $q=0.50$ Free-scale ($p_{2/3}$, $p_{1/2}$) | $q=0.25$ Free-scale ($p_{2/3}$, $p_{1/2}$) | $q=0.25$ Joint EVT ($p_{2/3}$) |
|---|---|---|---|---|
| `2d_ipl_Tp050` $128..2048$ ($M=1220$) | $0.329\pm0.030$ ($3.1\times10^{-27}$) | $0.355\pm0.051$ ($9.7\times10^{-9}$, $0.0057$) | $0.348\pm0.074$ ($6.6\times10^{-5}$, $0.049$) | $0.376\pm0.059$ ($2.7\times10^{-6}$) |
| `2d_ipl_Tp050` $256..4096$ ($M=855$) | $0.324\pm0.035$ ($1.0\times10^{-20}$) | $0.403\pm0.063$ ($7.0\times10^{-5}$, $0.130$) | $0.482\pm0.098$ ($0.068$, $0.852$) | $0.426\pm0.074$ ($0.0019$) |
| **`2d_ipl_Tp050` $512..4096$ ($M=505$)** | **$0.304\pm0.044$ ($8.6\times10^{-15}$)** | **$0.490\pm0.087$ ($0.049$, $0.905$)** | **$0.606\pm0.138$ ($0.665$, $0.430$)** | **$0.454\pm0.102$ ($0.044$)** |
| `2d_ipl_Tp050` $512..2048$ ($M=470$) | $0.311\pm0.046$ ($4.0\times10^{-13}$) | $0.470\pm0.089$ ($0.034$, $0.739$) | $0.563\pm0.139$ ($0.466$, $0.645$) | $0.485\pm0.114$ ($0.122$) |
| `2d_ipl_Tp050` $1024..4096$ ($M=265$) | $0.294\pm0.061$ ($8.6\times10^{-9}$) | $0.448\pm0.116$ ($0.073$, $0.660$) | $0.681\pm0.199$ ($0.943$, $0.346$) | $0.556\pm0.162$ ($0.504$) |
| `2d_harm_Tp005` $128..4096$ ($M=1285$) | $0.223\pm0.027$ ($7.2\times10^{-54}$) | $0.273\pm0.047$ ($1.0\times10^{-14}$, $3.9\times10^{-6}$) | $0.271\pm0.069$ ($1.3\times10^{-7}$, $0.0016$) | $0.381\pm0.056$ ($1.1\times10^{-6}$) |
| **`2d_harm_Tp005` $512..8192$ ($M=555$)** | **$0.277\pm0.043$ ($1.1\times10^{-17}$)** | **$0.291\pm0.072$ ($1.4\times10^{-6}$, $0.0055$)** | **$0.340\pm0.110$ ($0.0057$, $0.160$)** | **$0.370\pm0.095$ ($0.0031$)** |
| `2d_harm_Tp005` $512..4096$ ($M=535$) | $0.276\pm0.043$ ($4.1\times10^{-17}$) | $0.271\pm0.072$ ($4.6\times10^{-7}$, $0.0025$) | $0.319\pm0.110$ ($0.0034$, $0.114$) | $0.356\pm0.101$ ($0.0037$) |
| `2d_harm_Tp005` $1024..8192$ ($M=315$) | $0.363\pm0.060$ ($1.2\times10^{-6}$) | $0.387\pm0.102$ ($0.0097$, $0.280$) | $0.566\pm0.169$ ($0.561$, $0.692$) | $0.412\pm0.127$ ($0.056$) |
| `2d_ljsm_Tp100` $128..512$ ($M=290$) | $0.353\pm0.063$ ($2.4\times10^{-6}$) | $0.277\pm0.099$ ($2.9\times10^{-4}$, $0.032$) | $0.252\pm0.143$ ($0.0084$, $0.102$) | $0.320\pm0.142$ ($0.023$) |
| **`2d_ljsm_Tp100` $512$ alone ($M=50$)** | **$0.557\pm0.175$ ($0.538$)** | **$0.405\pm0.262$ ($0.344$, $0.722$)** | **$0.518\pm0.414$ ($0.728$, $0.965$)** | **$0.518\pm0.414$ ($0.728$)** |
| `3d_ipl_Tp050` $256..2048$ ($M=380$) | $0.529\pm0.061$ ($0.027$) | $0.579\pm0.106$ ($0.416$, $0.452$) | $0.595\pm0.158$ ($0.653$, $0.539$) | $0.622\pm0.141$ ($0.753$) |
| `3d_ipl_Tp050` $512..2048$ ($M=200$) | $0.560\pm0.085$ ($0.216$) | $0.667\pm0.155$ ($0.999$, $0.267$) | $0.586\pm0.215$ ($0.712$, $0.683$) | $0.520\pm0.184$ ($0.437$) |

**Key findings from Table 5.3a and Table 5.3b:**
1. **2D IPL ($r^{-12}$, $T_p=0.50$) shows smooth monotonic lower-tail steepening and mild upper-tail overdispersion at $N\ge512$:** Across a fine quantile scan $q=1.00\to0.10$ (`figs/fig4_tail_cuts.png`a), $\hat\theta$ rises smoothly ($0.304\to0.334\to0.393\to0.450\to0.490\to0.606\to0.683$ at $q=1.00, 0.90, 0.80, 0.70, 0.50, 0.25, 0.15$), confirming it is not driven by isolated outliers ($q=0.95$ gives $0.311\pm0.047$). Exact 95% profile-likelihood CIs are $[0.219, 0.392]$ ($q=1.00$), $[0.326, 0.666]$ ($q=0.50$), and $[0.351, 0.891]$ ($q=0.25$). Floor censoring agrees closely ($q=0.50$: $0.492\pm0.087$, $p_{2/3}=0.053$; $q=0.25$: $0.581\pm0.137$, $p_{2/3}=0.538$), and covariate adjustments at $N\ge512$ keep the lower tail compatible with $2/3$ ($\sigma_0$-adjusted: $q=1.00$: $0.363\pm0.047$, $q=0.50$: $0.545\pm0.090$, $q=0.25$: $0.690\pm0.145$, $p_{2/3}=0.869$; $\sigma_0+e_{\mathrm{IS}}$-adjusted: $q=1.00$: $0.387\pm0.048$, $q=0.50$: $0.568\pm0.091$, $q=0.25$: $0.623\pm0.139$, $p_{2/3}=0.755$). In a 500-replicate pure-Weibull parametric bootstrap at $N=512..4096$ ($\theta_{\mathrm{null}}=0.304$), finite-sample MLE bias of the free-scale Type-II censored estimator at $q=0.25$ is $+0.045$, and the observed shifts $\hat\theta_{0.50}-\hat\theta_{\mathrm{full}}=+0.186$ (one-sided $p=0.002$) and $\hat\theta_{0.25}-\hat\theta_{\mathrm{full}}=+0.303$ (one-sided $p=0.008$) exceed pure-Weibull sampling fluctuations. Using the exact scale-invariant marginal (REML) likelihood $\ell_{\mathrm{marg}}(k)=\ell_p(k)-G\ln k$ to eliminate the $O(G/R)$ nuisance-scale bias confirms the same upward shift ($q=1.00$: $0.298\pm0.044$; $q=0.50$: $0.470\pm0.086$, $p_{2/3}=0.028$; $q=0.25$: $0.559\pm0.136$, $p_{2/3}=0.438$, still compatible with $2/3$). Consistently, a **Burr-XII (Gamma-mixed Weibull)** overdispersion model (`master_summary.json` `burr_xii_overdispersion`) improves log-likelihood over pure Weibull on $N=512..4096$ by $2\Delta\ell=5.72$ ($p=0.017$, $\hat\nu=4.81$, $\mathrm{CV}=0.46$; residual CvM $p=0.333$, AD $=1.015$), raising $\hat\theta_{\mathrm{Burr}}$ to $0.475$ ($p_{2/3}=0.054$, $p_{1/2}=0.790$); removing linear $(\sigma_0, e_{\mathrm{IS}})$ sample-to-sample fluctuations collapses the global Burr-XII excess to $2\Delta\ell=0.62$ ($p=0.432$, $\hat\nu=14.2$, $\hat\theta_{\mathrm{Burr}}=0.444$). The completely model-free, scale-invariant pooled Hill estimator (`tail_cuts.model_free_hill`) confirms the same monotonic rise into $2/3$-compatibility: $q=0.25$ ($R=127$) gives unbiased $\hat\theta_{\mathrm{Hill}}=0.415\pm0.127$ (exact 95% $\chi^2$ CI $[0.189, 0.684]$, $p_{2/3}=0.066$; Weibull-adjusted $0.518$, CI $[0.275, 0.807]$, $p_{2/3}=0.313$) and $q=0.15$ ($R=77$) gives $0.507\pm0.174$ (CI $[0.205, 0.886]$, $p_{2/3}=0.413$; adjusted $0.569$, $p_{2/3}=0.647$). (At $N=64\text{--}256$ the lower tail is shallower, which explains why pooling $N\ge128$ yields $0.348\pm0.074$ at $q=0.25$ and why WLS `q10` scaling gives $\alpha=-0.528\pm0.074$ on $128..2048$ and $-0.582\pm0.062$ on $128..4096$.)
2. **2D Harmonic spheres ($T_p=0.05$) stay flat and strictly below $2/3$ under the same $N\ge512$ cut test:** Across all 13 quantile cuts $q=1.00\to0.10$ on $N=512..8192$, $\hat\theta$ remains between $0.222$ and $0.406$ ($p_{2/3}\le0.020$ everywhere), with exact 95% PL-CIs $[0.195, 0.362]$ ($q=1.00$), $[0.155, 0.436]$ ($q=0.50$), and $[0.136, 0.567]$ ($q=0.25$, entirely below $2/3$). Floor censoring agrees ($q=0.50$: $0.297\pm0.072$, $p_{2/3}=2.4\times10^{-6}$; $q=0.25$: $0.342\pm0.111$, $p_{2/3}=0.0065$), covariate-adjusted $q=0.25$ stays below $2/3$ ($\sigma_0$-adjusted $0.394\pm0.114$, $p_{2/3}=0.024$; $\sigma_0+e_{\mathrm{IS}}$-adjusted $0.378\pm0.113$, $p_{2/3}=0.016$), the parametric bootstrap shows no significant shift relative to a pure Weibull ($+0.063$ vs null bias $+0.044$, $p=0.412$), exact REML marginal likelihood is flat across cuts ($q=1.00$: $0.270\pm0.042$; $q=0.50$: $0.271\pm0.071$, $p_{2/3}=3.7\times10^{-7}$; $q=0.25$: $0.295\pm0.108$, $p_{2/3}=0.0016$), dropping the 6 $N\ge512$ rows with `d_back<=1e-4` ($0.379\pm0.114$, $p_{2/3}=0.017$) or exact left-truncation at $2h_{\min}$ / $4h_{\min}$ ($0.399\pm0.118$, $p_{2/3}=0.032$; $0.380\pm0.121$, $p_{2/3}=0.024$) leaves $q=0.25$ below $2/3$, and Burr-XII detects **zero upper-tail overdispersion** ($2\Delta\ell=0.00$, $\hat\nu>2\times10^4$, $\hat\theta_{\mathrm{Burr}}=0.277$, $p_{2/3}=5.6\times10^{-8}$; residual CvM $p=0.888$, AD $=0.285$). Likewise, the model-free pooled Hill estimator stays strictly below $2/3$ down to $q=0.15$: $q=0.25$ ($R=140$) gives $0.195\pm0.102$ (CI $[0.013, 0.411]$, $p_{2/3}=4.2\times10^{-5}$; Weibull-adjusted $0.282$, CI $[0.087, 0.514]$, $p_{2/3}=0.0015$) and $q=0.15$ ($R=84$) gives $0.132\pm0.125$ (CI $[-0.086, 0.403]$, $p_{2/3}=2.2\times10^{-4}$; adjusted $0.178$, CI $[-0.049, 0.461]$, $p_{2/3}=0.0010$). Only when restricting further to $N\ge1024$ at $q=0.25$ ($r=80$, including $r=12$ at $N=4096$ and $r=5$ at $N=8192$) does the free-scale estimate lose power ($0.566\pm0.169$, $p_{2/3}=0.561$; REML $0.493\pm0.165$, $p_{2/3}=0.311$; joint EVT $0.412\pm0.127$, $p_{2/3}=0.056$).
3. **2D KA-LJ ($T_p=1.00$) drifts upward with $N$ and does not reject $2/3$ at $N=512$:** Per-$N$ whole-distribution $\hat\theta_k$ climbs $0.265\pm0.083\to0.406\pm0.110\to0.557\pm0.172$ (Fisher SE; $\pm0.175$ Hessian SE, exact 95% PL-CI $[0.234, 0.919]$, $p_{2/3}=0.538$), with zero Burr-XII overdispersion on $N=128..512$ ($2\Delta\ell=0.00$), so the $N=128\text{--}512$ pooled value ($0.376\pm0.059$) is dominated by the smaller sizes ($N=128, 256$). In 3D IPL ($N=512..2048$), Burr-XII likewise shows no significant overdispersion ($2\Delta\ell=0.19$, $p=0.662$, CvM $p=0.995$, AD $=0.153$) and exact 95% PL-CIs cover both $1/2$ and $2/3$ ($q=1.00$: $[0.397, 0.731]$; $q=0.25$: $[0.201, 1.044]$).

**Table 5.3b: Fixed-$x$ Right-Censored Cuts ($x\le x_c$, Joint EVT vs Free Scale per $N$)**

| Suite & Sizes | $x_c$ | $n_{\mathrm{in}}/n_{\mathrm{tot}}$ | Joint EVT $\hat\theta$ ($p_{2/3}$) | Free-scale $\hat\theta$ ($p_{2/3}$) |
|---|---:|---:|---|---|
| `2d_ipl_Tp050` $128..4096$ | $0.020$ | $877/1255$ | $0.316\pm0.034$ ($4.5\times10^{-22}$) | $0.300\pm0.037$ ($3.7\times10^{-20}$) |
| `2d_ipl_Tp050` $128..4096$ | $0.010$ | $577/1255$ | $0.328\pm0.046$ ($9.7\times10^{-12}$) | $0.321\pm0.049$ ($2.9\times10^{-11}$) |
| `2d_ipl_Tp050` $128..4096$ | $0.005$ | $344/1255$ | $0.446\pm0.070$ ($0.0028$) | $0.456\pm0.072$ ($0.0050$) |
| `2d_ipl_Tp050` $128..4096$ | $0.003$ | $201/1255$ | $0.482\pm0.098$ ($0.070$) | $0.486\pm0.099$ ($0.079$) |
| `2d_ipl_Tp050` $128..4096$ | $0.002$ | $130/1255$ | $0.628\pm0.137$ ($0.779$) | $0.634\pm0.138$ ($0.814$) |
| `2d_ipl_Tp050` $128..4096$ | $0.001$ | $46/1255$ | $0.572\pm0.228$ ($0.683$) | $0.576\pm0.229$ ($0.696$) |
| `2d_harm_Tp005` $512..8192$ | $0.005$ | $339/555$ | $0.340\pm0.061$ ($5.7\times10^{-7}$) | $0.311\pm0.063$ ($1.5\times10^{-7}$) |
| `2d_harm_Tp005` $512..8192$ | $0.003$ | $235/555$ | $0.354\pm0.079$ ($2.0\times10^{-4}$) | $0.325\pm0.079$ ($6.0\times10^{-5}$) |
| `2d_harm_Tp005` $512..8192$ | $0.002$ | $147/555$ | $0.226\pm0.094$ ($2.1\times10^{-5}$) | $0.220\pm0.094$ ($1.9\times10^{-5}$) |
| `2d_harm_Tp005` $512..8192$ | $0.001$ | $73/555$ | $0.214\pm0.137$ ($0.0028$) | $0.211\pm0.137$ ($0.0027$) |

*(Note on `2d_ipl_Tp050` cumulative counts vs local tail slope:* Because the whole-distribution amplitude is set across all $x$, observed counts at $x\le0.002$ and $x\le0.001$ on $N=128..4096$ are $130$ and $46$, compared with global Weibull predictions $119.2$ and $50.5$ at $\theta=0.358$ vs $60.4$ and $19.9$ at $\theta=2/3$. Yet within $x\le0.002$ itself, the local slope is $\hat\theta=0.628\pm0.137$, consistent with $2/3$. An upward-bending two-term crossover $F(x)=ax^{1+\theta}+bx^{1+\theta_2}$ with $\theta_2>\theta$ improves likelihood by only $2\Delta\ell=1.63$ on $N=128..4096$ because it cannot capture downward-bending curvature where the lower tail is steeper than the upper tail.)*

### 5.4 Complete Per-$N$ Tables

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

Event-class stratification (`N=128..2048`, whole distribution): `irr0`: $\alpha=-0.686\pm0.036$, $\theta_{\mathrm{shape}}=0.251\pm0.038$; `rev0`: $\alpha=-0.689\pm0.034$, $\theta_{\mathrm{shape}}=0.451\pm0.047$; `dU>1e-2`: $\alpha=-0.678\pm0.032$, $\theta_{\mathrm{shape}}=0.397\pm0.039$.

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

Collapsed KS fails on `N=128..4096` (`p=0.000823`) because $k_{\mathrm{MLE}}$ drifts from $1.12$ at $N=256$ to $1.28\text{--}1.40$ at $N\ge1024$ as `frac(dU>1e-2)` drops from $0.224$ to $0.000$ ($N\ge2048$). Subclasses on `N=128..4096`: `irr0` $\theta_{\mathrm{shape}}=0.087\pm0.033$, `rev0` $0.449\pm0.044$.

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

*(At $N=512$ alone, $\hat\theta_k=0.557\pm0.172$ Fisher SE / $\pm0.175$ Hessian SE does not reject $2/3$, $p_{2/3}=0.538$, and $k_{\mathrm{MLE}}$ continues drifting upward across $N=128\to512$.)*

### 5.5 Deeply Annealed 2D IPL (`2d_ipl_Tp008`, Crossover Regime — Inconclusive Small-$x$ Exponent)

| $N$ | $M$ | $\langle e_{\mathrm{IS}}\rangle$ | $\mathrm{SD}(\sigma_0)$ | $\rho(\sigma_0,x_1)$ ($p$) | $\langle x_1\rangle\pm\mathrm{SE}$ | $\mathrm{med}(x_1)$ | $k_{\mathrm{MLE}}\pm\mathrm{SE}$ | $k_{\mathrm{adj}}$ | KS ($f/2/3/1/2$) | `irr0` | $\mathrm{med}\,\Delta U$ | `N*PR` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 128 | 200 | 0.19857 | 0.0791 | $-0.475$ ($1.1\times10^{-12}$) | $7.313\times10^{-2}\pm1.98\times10^{-3}$ | $7.511\times10^{-2}$ | $2.782\pm0.153$ | 2.981 | 0.158 / $5.1\times10^{-8}$ / $5.1\times10^{-10}$ | 0.120 | $4.53\times10^{-2}$ | 40.5 |
| 256 | 180 | 0.19062 | 0.0500 | $-0.227$ ($0.0022$) | $5.331\times10^{-2}\pm1.73\times10^{-3}$ | $5.620\times10^{-2}$ | $2.430\pm0.141$ | 2.514 | 0.009 / $5.6\times10^{-6}$ / $3.8\times10^{-7}$ | 0.094 | $1.64\times10^{-2}$ | 56.6 |
| 512 | 100 | 0.18623 | 0.0362 | $-0.243$ ($0.015$) | $4.036\times10^{-2}\pm1.83\times10^{-3}$ | $4.208\times10^{-2}$ | $2.315\pm0.181$ | 2.362 | 0.571 / 0.012 / 0.0032 | 0.150 | $2.80\times10^{-2}$ | 62.7 |
| 1024 | 50 | 0.18309 | 0.0255 | $-0.028$ ($0.85$) | $2.749\times10^{-2}\pm2.31\times10^{-3}$ | $2.653\times10^{-2}$ | $1.674\pm0.185$ | 1.660 | 0.796 / 0.80 / 0.65 | 0.260 | $3.84\times10^{-3}$ | 58.6 |

- **Crossover hazard fit ($N=128..1024$, $M=530$):** Single Weibull $\mathrm{BIC}=-2440.37$ ($\hat\theta=1.412\pm0.078$). Two-term $F(x)=ax^{1+\theta}+bx^{1+\theta_2}$:
  - Free: $a=0.0532$, $b=105.7$, $\hat\theta=0.2654$, $\hat\theta_2=2.912$, $\ell=1266.32$, $\mathrm{BIC}=-2507.55$ ($\Delta\mathrm{BIC}=-67.17$, $2\Delta\ell=79.72$).
  - Fixed $\theta=1/3$: $a=0.0691$, $b=122.4$, $\hat\theta_2=2.987$, $\ell=1266.21$, $\mathrm{BIC}=-2513.61$ ($\Delta\mathrm{BIC}=-73.24$).
  - Fixed $\theta=1/2$: $a=0.1293$, $b=176.9$, $\hat\theta_2=3.180$, $\ell=1265.10$, $\mathrm{BIC}=-2511.38$ ($\Delta\mathrm{BIC}=-71.01$).
  - Fixed $\theta=2/3$: $a=0.2373$, $b=260.3$, $\hat\theta_2=3.391$, $\ell=1262.83$, $\mathrm{BIC}=-2506.84$ ($\Delta\mathrm{BIC}=-66.47$).
- **Right-censored small-$x$ EVT MLE across cutoffs (inconclusive):**

| Cutoff $x_c$ | $n_{\mathrm{in}}/530$ | Joint EVT $\hat\theta$ (exact 95% PL-CI) | $2\Delta\ell_{1/3}$ / $2\Delta\ell_{1/2}$ / $2\Delta\ell_{2/3}$ | Joint EVT $p_{2/3}$ | Free-scale $\hat\theta$ ($p_{2/3}$) |
|---:|---:|---|---|---:|---|
| $0.020$ | $69$ | $0.474\pm0.173$ ($[0.160, 0.838]$) | $0.70$ / $0.02$ / $1.15$ | $0.283$ | $0.478\pm0.173$ ($0.294$) |
| $0.025$ | $86$ | $0.391\pm0.145$ ($[0.126, 0.694]$) | $0.16$ / $0.54$ / $3.22$ | $0.073$ | $0.396\pm0.145$ ($0.078$) |
| $0.030$ | $105$ | $0.372\pm0.128$ ($[0.136, 0.638]$) | $0.09$ / $0.94$ / $4.65$ | $0.031$ | $0.379\pm0.129$ ($0.036$) |
| $0.035$ | $135$ | $0.476\pm0.120$ ($[0.253, 0.723]$) | $1.50$ / $0.04$ / $2.33$ | $0.127$ | $0.477\pm0.120$ ($0.130$) |
| $0.040$ | $161$ | $0.511\pm0.111$ ($[0.303, 0.740]$) | $2.76$ / $0.01$ / $1.83$ | $0.176$ | $0.515\pm0.112$ ($0.188$) |

Because $\theta=2/3$ is rejected at the 5% level only at $x\le0.030$ ($p_{2/3}=0.031$) and not at $x\le0.025$ ($p=0.073$), $x\le0.040$ ($p=0.176$), or adjacent cuts ($0.020, 0.035$), the deeply annealed $T_p=0.08$ small-$x$ exponent is **inconclusive** at $N\le1024$.
- **Soft-spot depletion:** Exact censored hazard MLE gives $F_{T_p=0.50}(x)/F_{T_p=0.08}(x)=9.89\pm0.56$ across $x\in\{0.012,0.015,0.018,0.022,0.025\}$. Notice `irr0` rises from $0.094\to0.260$ as $N$ grows toward the crossover scale.

---

## 6. Validation, Methodological Controls, and Ensemble Sensitivity

### 6.1 Step-Size Convergence (Closed Hysteresis Loops)

Coarse AQS steps ($h_0\gtrsim 0.005$ at $N=256$) systematically skip narrow closed hysteresis loops, biasing $\langle x_1\rangle$ upward by up to $+66\%$:

| Comparison (matched seeds, $N=256$) | $n$ | frac $<1\%$ | `test>ref` / `test<ref` | `mean_bias` | `med_bias` | $k_{\mathrm{ref}}(h/4)$ vs $k_{\mathrm{prod}}$ |
|---|---:|---:|---:|---:|---:|---|
| 2D IPL $h_0=0.02$ vs $0.0003$ | 40 | 0.400 | 22 / 2 | $+65.7\%$ | $+93.3\%$ | $1.356\pm0.167$ vs $1.474\pm0.182$ (KS $p=0.014$) |
| 2D IPL $h_0=0.005$ vs $0.0003$ | 40 | 0.650 | 14 / 0 | $+41.0\%$ | $+34.3\%$ | $1.356\pm0.167$ vs $1.372\pm0.169$ (KS $p=0.165$) |
| 2D IPL $h_0=0.00125$ vs $0.0003$ | 40 | 0.900 | 3 / 1 | $+1.48\%$ | $-0.23\%$ | $1.356\pm0.167$ vs $1.332\pm0.164$ (KS $p=1.000$) |
| 2D IPL $h_0=0.0003$ vs $0.000075$ | 20 | 0.950 | 1 / 0 | $+3.69\%$ | $+0.15\%$ | $1.300\pm0.227$ vs $1.298\pm0.226$ (KS $p=1.000$) |
| 2D Harm $h_0=4\times10^{-4}$ vs $1\times10^{-4}$ | 40 | 0.925 | 2 / 1 | $+6.80\%$ | $+3.71\%$ | $1.021\pm0.126$ vs $1.044\pm0.129$ (KS $p=1.000$) |
| 3D IPL $h_0=1\times10^{-3}$ vs $2.5\times10^{-4}$ | 35 | 0.886 | 4 / 0 | $+9.44\%$ | $+10.88\%$ | $1.207\pm0.159$ vs $1.270\pm0.167$ (KS $p=1.000$) |
| 2D $T_p=0.08$ $h_0=1.6\times10^{-3}$ vs $4\times10^{-4}$ | 30 | 0.967 | 1 / 0 | $+3.32\%$ | $+13.39\%$ | $2.144\pm0.305$ vs $2.318\pm0.330$ (KS $p=1.000$) |

Because $h_0$ scales with $N^{-0.6}$, rare skipped narrow loops represent a mild residual multiplicative bias on $\langle x_1\rangle$ (largest in 3D IPL: $+9.4\%$ from 4/35 pairs), while refining $h_0\to h_0/4$ leaves $k_{\mathrm{MLE}}$ statistically unchanged in every suite (KS $p\ge0.9997$).

### 6.2 Residual Shear Stress ($\sigma_0$) and Shear-Stabilized ($\sigma_{xy}=0$) Ensemble

Fixed-$\gamma=0$ quenches retain residual shear stress $\mathrm{SD}(\sigma_0)\sim N^{-1/2}$, decaying slower than $\langle x_1\rangle\sim N^{-0.6}$ and generating a significant negative correlation $\rho(\sigma_0, x_1)$ at small/moderate $N$ (e.g., `2d_ipl_Tp050` $N=64$: $-0.322, p=1.5\times10^{-13}$; `2d_ipl_Tp008` $N=128$: $-0.475, p=1.1\times10^{-12}$). Relaxing box tilt $\gamma\to g_{\mathrm{off}}$ until $\sigma_{xy}=0$ (`val_zerosig_2d_ipl_N256`, matched $M=180$, $\mathrm{SD}(\sigma_0)=1.126\times10^{-5}$):

- Triggers plastic rearrangements during stress relaxation in **66.1%** of samples ($|e_{\mathrm{raw}}-e_z|>10^{-4}$);
- Shifts $\langle x_1\rangle$ from $1.755\times10^{-2}$ to $2.011\times10^{-2}$ ($+14.6\%$, paired Wilcoxon $p=0.00911$), strongly correlated with raw $\sigma_0$ ($\rho(\sigma_{0,\mathrm{raw}}, x_z-x_{\mathrm{raw}})=+0.624, p=7.52\times10^{-21}$);
- Shifts $k_{\mathrm{MLE}}$ upward from $1.352\pm0.079$ to $1.557\pm0.090$ ($\theta_k=0.557\pm0.090$); same-basin subset ($n=61$): $k_{\mathrm{raw}}=1.713\to k_z=2.002$. Right-censoring the shear-stabilized $N=256$ sample shows that this upward shift is concentrated in the upper half of the distribution ($q=0.50$: $\hat\theta=0.314\pm0.129$, $p_{2/3}=0.011$; $q=0.25$: $\hat\theta=0.203\pm0.174$, $p_{2/3}=0.017$, compared with raw $q=0.50$: $0.305\pm0.127$).

### 6.3 Equilibration, Isotropy, and Saddle-Node Eigenvalue Checks

- **Equilibration ($N=256$, 2D IPL):**
  - $T_p=0.50$, `mc=200` vs `mc=2000` ($M=80$): $\langle e_{\mathrm{IS}}\rangle=0.25541\to0.24098$, $\langle x_1\rangle=1.621\times10^{-2}\to1.752\times10^{-2}$, $k=1.355\to1.483$, KS $p=0.5970$.
  - $T_p=0.08$, `mc=2000` vs `mc=5000` ($M=40$): $\langle e_{\mathrm{IS}}\rangle=0.19062\to0.18076$, $\langle x_1\rangle=5.331\times10^{-2}\to5.409\times10^{-2}$, $k=2.430\to2.449$, KS $p=0.8266$.
- **Isotropy (`bothdirs_2d_ipl_N256`, 40 pairs $\pm\gamma$):** $\langle x_+\rangle=2.474\times10^{-2}$, $\langle x_-\rangle=2.579\times10^{-2}$, KS($+,-$) $p=0.9900$, Spearman $\rho(x_+,x_-)=+0.302$ ($p=0.058$).
- **Saddle-node fold check (`val_eig_2d_ipl_N256`, 40/40 converged, $\mathrm{ftol}=10^{-10}$, `bw/x1` med $3.57\times10^{-3}$):** Every initial state is strictly mechanically stable ($\lambda_0>0$, $\min\lambda_0=0.1046$). In **90%** of samples the lowest mode dives below $\lambda_0/2$ at $\gamma=0.995\,x_1$ (med $\lambda_{0.995}/\lambda_0=0.213$). The near-event scaling ratios are $\mathrm{med}(\lambda_{0.995}/\lambda_{0.98})=0.5602$ (IQR $[0.5194,0.6035]$; diving subset $0.5448$; $45\%$ within $\pm0.05$ of ideal fold $0.5000$), corresponding to effective exponent $p_{\mathrm{eff}}=0.418$ (IQR $[0.364,0.473]$) in $\lambda_{\min}\sim(x_1-\gamma)^p$ (slightly softened below $0.50$ by finite bisection midpoint offset `bw/x1` and subleading curvature at $0.5\text{--}2\%$ below $x_c$). Only **4/40 (10%)** of lowest harmonic modes at $\gamma=0$ are localized ($N\cdot\mathrm{PR}<0.15N$), explaining why harmonic $\omega_0$ correlates only weakly with $x_1$ ($\rho=+0.252, p=0.12$) and motivating nonlinear mode detection (`arXiv:2303.12887v1`).

### 6.4 Supplemental Larger-$N$ and Independent-Seed Follow-Up Checks

To test stability without altering any of the 42 primary datasets (6,055 rows) analyzed in §§1–5, five independent follow-up runs (`val_supp_*.dat`, 520/520 `found=1`, 0 rows with `d_back<=1e-4`, `master_summary.json` `supplemental_checks`) were generated with disjoint seeds:

| Supplemental File ($M$, `found`) | Purpose | Key Result (Free Scale per $N$ unless noted) |
|---|---|---|
| `val_supp_2d_ipl_N2048.dat` (140, 140) | Independent $N=2048$ replicate for 2D IPL $T_p=0.50$ (KS vs orig $p=0.129$) | Standalone $N=2048$: $q=1.00$ gives $0.226\pm0.081$, $q=0.25$ rises to $0.526\pm0.248$ ($p_{2/3}=0.583$). Combined with primary $N\ge512$ ($M=645$): $q=1.00$: $0.287\pm0.039$, $q=0.50$: $0.402\pm0.072$, $q=0.25$: $0.524\pm0.116$ ($p_{2/3}=0.231$; REML $0.489$), confirming lower-tail compatibility with both $1/2$ and $2/3$. |
| `val_supp_2d_harm_N2048.dat` (80, 80) | Independent $N=2048$ replicate for 2D Harmonic $T_p=0.05$ (KS vs orig $p=0.999$) | Combined $N\ge512$ ($M=635$) stays strictly below $2/3$ ($q=1.00$: $0.283\pm0.040$, $q=0.50$: $0.290\pm0.067$, $q=0.25$: $0.383\pm0.106$, 95% PL-CI $[0.185, 0.601]$, $p_{2/3}=0.012$). Combined $N\ge1024$ ($M=395$) keeps $q=1.00$ ($0.356\pm0.053$, $p_{2/3}=2.8\times10^{-8}$) and $q=0.50$ ($0.365\pm0.089$, $p_{2/3}=0.0015$) below $2/3$, while $q=0.25$ ($r=100$) rises to $0.606\pm0.156$ ($p_{2/3}=0.699$; REML $0.546\pm0.153$; joint EVT $0.454\pm0.119$, $p_{2/3}=0.086$). |
| `val_supp_2d_ljsm_N1024.dat` (80, 80) | Extra size $N=1024$ for 2D KA-LJ $T_p=1.00$ ($\langle x_1\rangle=8.231\pm0.688\times10^{-3}$) | Whole-distribution $\hat\theta_k$ does not continue climbing ($0.364\pm0.119$, 95% PL-CI $[0.140, 0.610]$, $p_{2/3}=0.017$; pooled $128\text{--}1024$ joint $0.420\pm0.050$), yet lower-tail cuts remain compatible with $2/3$ ($N=1024$: $q=0.50$: $0.497\pm0.218$, $q=0.25$: $0.736\pm0.375$; pooled $512, 1024$: $q=0.25$: $0.645\pm0.279$, $p_{2/3}=0.938$). |
| `val_supp_zerosig_N512.dat` (120, 120) | Shear-stabilized ($\sigma_{xy}=0$) 2D IPL at $N=512$ ($\mathrm{SD}(\sigma_0)=4.16\times10^{-8}$) | $\langle x_1\rangle=1.255\pm0.082\times10^{-2}$ ($+17.7\%$ vs fixed-$\gamma=0$, KS $p=0.0024$); whole distribution $\hat\theta=0.399\pm0.102$ ($p_{2/3}=0.012$), $q=0.50$: $0.240\pm0.147$, $q=0.25$: $0.458\pm0.256$ ($p_{2/3}=0.436$), matching the $\theta\approx0.40\text{--}0.45$ shear-stabilized range of `arXiv:2104.09181v2`. |
| `val_supp_2d_Tp008_N1024.dat` (100, 100) | Independent $N=1024$ replicate for deeply annealed $T_p=0.08$ (KS vs orig $p=0.614$) | Tripling $N=1024$ ($M=150$, $k=1.619\pm0.103$; total $M=630$) gives combined right-censored joint-EVT $\hat\theta=0.335\pm0.129$ ($x\le0.020$, $p_{2/3}=0.017$), $0.308\pm0.111$ ($0.025$, $p=0.0030$), $0.335\pm0.101$ ($0.030$, $p=0.0023$), $0.392\pm0.094$ ($0.035$, $p=0.0059$), $0.440\pm0.088$ ($0.040$, $p=0.014$); larger sizes ($N\ge2048$) remain necessary to separate the asymptotic small-$x$ regime below the crossover. |

---

## 7. Figures

- `figs/fig1_overview.png`: (a) $\langle x_1(N)\rangle$ vs $N^{-3/5}$ and $N^{-2/3}$; (b) compensated $N^{3/5}\langle x_1\rangle$ normalized at $N=256$; (c) per-$N$ Weibull shape $\theta_k$; (d) bin-free cumulative hazard collapse $-\frac1N\ln\hat S_N(x)$ for `2d_ipl_Tp050`.
- `figs/fig2_forest.png`: Forest plot comparing whole-distribution shape-only $\theta_k$, joint EVT-Weibull $\theta$, and WLS $\theta_{\mathrm{FSS}}$ (95% CIs) alongside the small-$x$ cut / large-$N$ sensitivity with exact 95% profile-likelihood CIs (`2d_ipl_Tp050` & `2d_harm_Tp005` & `3d_ipl_Tp050` lowest 25% at $N\ge512$, `2d_ljsm_Tp100` $N=512$ alone, and `2d_ipl_Tp008` censored $x\le0.025, 0.030, 0.040$).
- `figs/fig3_diagnostics.png`: (a) Step-size convergence curve (2D IPL $N=256$, matched seeds); (b) raw vs $\sigma_0$-adjusted $\theta_k(N)$; (c) median $\Delta U_{\mathrm{drop}}$ vs $N^{-4/5}$; (d) participation number $N\cdot\mathrm{PR}$ showing $d=2$ vs $d=3$ localization contrast.
- `figs/fig4_tail_cuts.png`: (a) Fine quantile-cut scan $q=1.00\to0.10$ of free-scale right-censored $\hat\theta$ ($N\ge512$ vs $N\ge128$); (b) fixed-$x$ right-censored $\hat\theta(x_c)$ for 2D IPL and 2D Harmonic; (c) per-$N$ system-size drift across 2D ensembles (highlighting 2D KA-LJ climbing to $0.56\pm0.17$ at $N=512$ and 2D IPL lowest-50% steepening); (d) deeply annealed $T_p=0.08$ cutoff sensitivity across $x_c=0.020\text{--}0.040$ with exact 95% profile-likelihood CIs.

---

## 8. Limitations, Weakest Steps, and Open Questions

1. **Asymptotic small-$x$, large-$N$ limit not yet shown to be reached:** Although whole-distribution Weibull fits on the fixed-$\gamma=0$ 2D suites yield $\hat\theta\approx0.22\text{--}0.38$, restricting 2D IPL ($T_p=0.50$) to the lowest 25% of thresholds at $N\ge512$ (free scale per $N$) raises $\hat\theta$ to $0.606\pm0.138$ ($p_{2/3}=0.665$), 2D KA-LJ still drifts upward to $0.557\pm0.172$ at $N=512$ ($p_{2/3}=0.538$), and even in 2D Harmonic spheres (which remain below $2/3$ at $N\ge512$ down to $q=0.25$: $0.340\pm0.110$, $p_{2/3}=0.0057$) the mean-FSS exponent alone is compatible with $2/3$ ($z_{2/3}=-0.86$) and $k_{\mathrm{MLE}}$ drifts mildly upward with $N$. Reaching $N\gtrsim 4096\text{--}16384$ with high statistics ($M\ge500$) is needed to determine the true small-$x$, large-$N$ asymptote.
2. **Deeply annealed 2D IPL (`Tp=0.08`) is inconclusive:** Reached $N=1024$ ($M=50$) with $n=69\text{--}161$ events below $x_c=0.020\text{--}0.040$; right-censored fits reject $2/3$ at the 5% level only at $x\le0.030$ ($p=0.031$), not at $x\le0.025$ ($p=0.073$) or $x\le0.040$ ($p=0.176$). Separating $\theta=1/3, 1/2, 2/3$ below the crossover requires $N=2048\text{--}8192$ with $M\gtrsim200$.
3. **Ensemble sensitivity ($\sigma_{xy}=0$ vs fixed $\gamma=0$):** All FSS sweeps use standard fixed-$\gamma=0$, constant-volume quenched states. Shear-stabilized relaxation ($\sigma_{xy}=0$) was tested in the primary suite at $N=256$ (`k: 1.352 → 1.557` with plastic events in 66.1% of samples) and in a supplemental check at $N=512$ (§6.4, $k=1.399$, $q=0.25$: $\hat\theta=0.458\pm0.256$), not across a full FSS sweep.
4. **3D IPL large-$N$ statistics & untested 3D force-shifted KA-LJ:** `3d_ipl_Tp050` has modest counts at $N=2048$ ($M=30$), leaving whole-distribution fits only weakly below $2/3$ ($p_{2/3}=0.027\text{--}0.084$) and small-$x$ cuts compatible with both $1/2$ and $2/3$. The 3D force-shifted KA-LJ model (`pot=2`) of `arXiv:1908.08820v3` was implemented and self-tested but not run in production.
5. **Residual rare closed-loop misses in `val_h4_*`:** At production $h_0$, `1/20` (2D IPL), `2/40` (2D Harm), `4/35` (3D IPL), and `1/30` (2D $T_p=0.08$) matched pairs missed an earlier narrow loop relative to $h_0/4$, causing $+3.3\%$ to $+9.4\%$ mean shifts (with statistically indistinguishable $k_{\mathrm{MLE}}$, KS $p\ge0.9997$).
6. **Direct $\mathcal{D}(\omega)$ spectrum not measured:** We measured $P(x_1)$ and $\omega_0$ at $N=256$, not the full nonphononic density of states $\mathcal{D}(\omega)\sim\omega^\beta$, so we cannot directly separate $\beta\ne4$ from failure of $x\sim\omega^3$.

---

## 9. Exact Reproduce Command

From the submission directory (~45 seconds, single-threaded; compiles `aqs_x1_2d`/`aqs_x1_3d`, runs all 3 analytical-vs-FD self-tests, regenerates `results/master_summary.json` and `figs/fig1..4.png`, and verifies byte-identical deterministic reproduction of the first 5 samples of `data/2d_ipl_Tp050_N64_p1.dat`):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 bash reproduce.sh --spot
```
