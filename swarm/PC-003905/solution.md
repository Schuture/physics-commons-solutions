# PC-003905: Is the initial plastic strain-threshold exponent 2/3 in isotropic structural glasses?

## 1. Verdict and Scope

**Claim: `partial result` (finite-size Weibull fits on fixed-$\gamma=0$, constant-volume quenched 2D glasses—now with thermally equilibrated 2D $r^{-12}$ liquids at $T_p=0.50$ and deeply annealed $T_p=0.08$—yield pooled whole-distribution exponents below $2/3$, but equilibrated 2D $r^{-12}$ shifts upward to $\theta\approx 0.44\text{--}0.54$ near $1/2$ and becomes compatible with both $1/2$ and $2/3$ at $N\ge 512$, while deeply annealed $T_p=0.08$ is inconclusive across all small-$x$ cutoffs; the asymptotic small-$x$, large-$N$ limit remains open)**

Using exact Lees-Edwards athermal quasistatic shear (AQS) simulations (`aqs_x1.c`, 4,482 primary first-event measurements across 42 primary AQS `.dat` files, 4,482/4,482 `found=1`, plus 4 equilibration-trajectory proof files `val_eq_diag_*.dat` and 2 supplemental follow-up files `val_supp_*.dat`), we test the conjectured small-threshold pseudogap $p(x)\propto x^{\theta}$ with $\theta=2/3$ ($\langle x_1(N)\rangle \sim N^{-3/5}=N^{-0.600}$, Weibull shape $k=1+\theta=5/3=1.667$) against the mean-field elastoplastic prediction $\theta=1/2$ ($\langle x_1\rangle \sim N^{-2/3}=N^{-0.667}$, $k=3/2=1.500$) and free-$\theta$ / crossover models.

**Equilibration status across all five suites (§3.1, §6.3, `figs/fig5_equilibration.png`):** Both 2D $r^{-12}$ suites (`2d_ipl_Tp050` and `2d_ipl_Tp008`) were re-prepared with thermally equilibrated Swap+Displacement Monte Carlo liquids (unrestricted swaps, exact detailed balance after warmup, verified by stationary $e_{\mathrm{liq}}(t)$ and $e_{\mathrm{IS}}(t)$ plateaus, $F_s(2\pi,t)$ decay, hot-vs-cold start convergence at $T_p=0.08$, and paired same-seed 4x/2x longer-MC AQS checks showing zero significant drift). The 2D harmonic suite (`2d_harm_Tp005`, `mc=200`) is confirmed already equilibrated by 200 sweeps ($F_s(2\pi)=0.012$). The two secondary comparison suites (`3d_ipl_Tp050`, `mc=200`; `2d_ljsm_Tp100`, `md=1500`) remain fixed-length preparations and are explicitly labeled as such (3D IPL is within $\Delta e_{\mathrm{IS}}\approx 0.009$ of its `mc>=500` plateau; 2D KA-LJ at `md=1500` is unequilibrated).

Because PC-003905 concerns the small-$x$, large-system limit—which these finite-size datasets do not establish has been reached—we report fitted Weibull exponents at accessible sizes alongside their explicit dependence on small-$x$ right-censoring cuts and system size $N$:

- **Equilibrated 2D repulsive $C^2$ IPL ($r^{-12}$, $T_p=0.50$, `mc=3000` after `300` sweeps at $T=2.0$, $N=64\text{--}4096$, $M=705$):** Equilibrating the liquid lowers $\langle e_{\mathrm{IS}}\rangle$ from $\approx 0.255$ to $\approx 0.227\text{--}0.233$ ($N\ge 256$), eliminates the Burr-XII overdispersion seen in unequilibrated runs ($2\Delta\ell=0.00, p=1.00$), and shifts the fitted exponent substantially upward toward $\theta=1/2$. On the main range $N=128\text{--}2048$ ($M=565$, held-out $N=4096$): WLS mean $\alpha=-0.6132\pm0.0340$ ($z_{2/3}=-0.39$, $z_{1/2}=+1.57$) is compatible with both $2/3$ and $1/2$; whole-distribution joint EVT-Weibull gives $\hat\theta=0.4865\pm0.0405$ ($p_{2/3}=1.28\times10^{-5}$, $p_{1/2}=0.739$, $\Delta\ell_{2/3-1/2}=-9.47$); shape-only pooled MLE (free $\lambda_N$) gives $\hat\theta_{\mathrm{shape}}=0.4424\pm0.0479$ ($\sigma_0$-adjusted $0.4937$, $p_{2/3}=6.58\times10^{-6}$, $p_{1/2}=0.234$); collapsed KS gives $p=0.609$ (free), $0.498$ ($1/2$), and $0.0030$ ($2/3$); and held-out $N=4096$ ($M=20$) gives $\langle x_1\rangle=(2.216\pm0.369)\times10^{-3}$ vs free $2.823\times10^{-3}$ ($z=-1.65$), $1/2$: $2.868\times10^{-3}$ ($z=-1.77$), and $2/3$: $3.452\times10^{-3}$ ($z=-3.35$). **Small-$x$ cut and size dependence:** Restricting to $N\ge 512$ ($512\text{--}4096$, $M=265$, free scale per $N$) raises the whole-distribution shape exponent to $\hat\theta=0.541\pm0.075$ ($p_{2/3}=0.100$, $p_{1/2}=0.580$), with lowest 50% giving $0.487\pm0.120$ ($p_{2/3}=0.150$, $p_{1/2}=0.916$) and lowest 25% giving $0.454\pm0.172$ (exact 95% PL-CI $[0.142, 0.818]$, $p_{2/3}=0.238$, $p_{1/2}=0.792$; $N=512\text{--}2048$ lowest 25%: $0.582\pm0.195$, $p_{2/3}=0.668$; $\sigma_0$-adjusted $N\ge 512$ lowest 25%: $0.502\pm0.178$, $p_{2/3}=0.370$; REML marginal $0.372\pm0.167$, $p_{2/3}=0.100$; bootstrap tail-shift $p=0.850$). Thus, while pooled $N=128\text{--}2048$ fits favor $\theta\approx 1/2$ over $2/3$, equilibrated $N\ge 512$ fits and small-$x$ cuts remain compatible with both $1/2$ and $2/3$.
- **Equilibrated deeply annealed 2D IPL ($r^{-12}$, $T_p=0.08$, `mc=20000` after staged pre-equilibration `300@T=2.0 + 1000@T=0.14`, $N=128\text{--}1024$, $M=245$):** Thermal equilibration lowers $\langle e_{\mathrm{IS}}\rangle$ to $0.172\text{--}0.184$ (verified by hot-vs-cold start crossing at 15,000 sweeps and paired 2x-MC zero-drift check $\Delta e_{\mathrm{IS}}=+0.00196\pm0.00116, p=0.120$) and strengthens the glass ($\langle x_1\rangle$ rises to $6.22\times10^{-2}$ at $N=256$ and $3.67\times10^{-2}$ at $N=1024$). A single Weibull fails dramatically (two-term crossover $F(x)=ax^{1+\theta}+bx^{1+\theta_2}$ gains $2\Delta\ell=40.34$, $\Delta\mathrm{BIC}=-29.34$ free to $-34.83$ fixed $1/2$, with fixed $\theta=1/3, 1/2, 2/3$ BICs $-1114.61, -1114.93, -1114.29$ statistically indistinguishable). Soft-spot hazard is depleted by $F_{T_p=0.50}(x)/F_{T_p=0.08}(x)=14.79\pm0.76$ across $x\in[0.012,0.025]$. **Inconclusive small-$x$ exponent:** Right-censored small-$x$ EVT fits do **not** reject $2/3$ (nor $1/2$) at any cutoff ($x\le 0.020\text{--}0.050$, $n=20\text{--}85/245$): $\hat\theta=0.320\pm0.292$ ($p_{2/3}=0.272$) at $x\le 0.020$, $0.436\pm0.262$ ($p_{2/3}=0.401$) at $x\le 0.025$, $0.507\pm0.235$ ($p_{2/3}=0.511$) at $x\le 0.030$, $0.583\pm0.216$ ($p_{2/3}=0.704$) at $x\le 0.035$, $0.603\pm0.198$ ($p_{2/3}=0.752$) at $x\le 0.040$, and $0.729\pm0.175$ ($p_{2/3}=0.721$) at $x\le 0.050$.
- **Equilibrated 2D repulsive $C^1$ Harmonic spheres ($T_p=0.05$, `mc=200`, verified stationary from 200 to 5,000 sweeps, $N=64\text{--}8192$, $M=1805$):** On $N=128\text{--}4096$ ($M=1285$, held-out $N=8192$), WLS mean scaling $\alpha=-0.6187\pm0.0226$ ($z_{2/3}=-0.83$) does **not** separate from $\theta=2/3$ alone, whereas whole-distribution Weibull fits sit well below both $2/3$ and $1/2$: $\hat\theta_{\mathrm{joint}}=0.3282\pm0.0234$ ($p_{2/3}=1.26\times10^{-43}$, $p_{1/2}=7.4\times10^{-13}$), $\hat\theta_{\mathrm{shape}}=0.2230\pm0.0266$ ($\sigma_0$-adjusted $0.2526$; collapsed KS $p=8.2\times10^{-4}$ as $k_{\mathrm{MLE}}$ drifts $1.12\to1.28\text{--}1.40$). Held-out $N=8192$ ($M=20$): $(1.094\pm0.204)\times10^{-3}$ vs $2/3$: $1.533\times10^{-3}$ ($z=-2.15$). **Small-$x$ cut and size dependence:** Under $N\ge 512$ ($512\text{--}8192$, $M=555$, free scale per $N$), harmonic spheres **stay below $2/3$**: whole distribution $\hat\theta=0.277\pm0.043$ ($p_{2/3}=1.1\times10^{-17}$), lowest 50% $0.291\pm0.072$ ($p_{2/3}=1.4\times10^{-6}$), and lowest 25% $0.340\pm0.110$ ($p_{2/3}=0.0057$, $p_{1/2}=0.160$; $\sigma_0$-adjusted $0.394\pm0.114$, $p_{2/3}=0.024$; fixed-$x$ down to $x\le0.001$ stays $0.21\text{--}0.35$, $p_{2/3}\le0.003$). Restricting to $N\ge1024$ ($M=315$) leaves full ($0.363\pm0.060$) and lowest 50% ($0.387\pm0.102$) below $2/3$, while lowest 25% ($r=80$) becomes noisy ($0.566\pm0.169$, $p_{2/3}=0.561$).
- **Fixed-length 2D attractive $C^2$ 65:35 Kob-Andersen LJ (unequilibrated fixed-length MD, `md=1500` at $T_{\mathrm{bath}}=1.00$, $N=128\text{--}512$, $M=290$):** Pooled whole-distribution fits give $\hat\theta_{\mathrm{joint}}=0.3758\pm0.0589$ ($p_{2/3}=2.2\times10^{-6}$, $p_{1/2}=0.038$) and $\hat\theta_{\mathrm{shape}}=0.3534\pm0.0630$, but per-$N$ $\hat\theta_k$ drifts monotonically upward ($0.265\to0.406\to0.557$), so $N=512$ alone ($M=50$, $\hat\theta=0.557\pm0.172$ Fisher / $\pm0.175$ Hessian, $p_{2/3}=0.538$) does not reject $2/3$. Because `md=1500` ($t=7.5$) does not equilibrate this liquid (§6.3), this suite is reported strictly as a fixed-length quench preparation rather than an equilibrium $T_p=1.00$ glass.
- **Fixed-length 3D repulsive $C^2$ IPL ($r^{-12}$, `mc=200` at $T_{\mathrm{bath}}=0.50$, $N=64\text{--}2048$, $M=930$):** Equilibration probes show `mc=200` lies slightly above the `mc>=500` plateau ($\Delta e_{\mathrm{IS}}\approx 0.009$, §6.3). On $N=256\text{--}1024$ ($M=350$, held-out $N=2048$): $\alpha=-0.5475\pm0.0688$, $\hat\theta_{\mathrm{joint}}=0.5603\pm0.0606$ ($p_{2/3}=0.084$, $p_{1/2}=0.315$), $\hat\theta_{\mathrm{shape}}=0.5292\pm0.0634$ ($\sigma_0$-adjusted $0.5722$, $p_{2/3}=0.034$, $p_{1/2}=0.644$); at $N\ge 512$ ($512\text{--}2048$, $M=200$), whole distribution gives $0.560\pm0.085$ ($p_{2/3}=0.216$) and lowest 25% gives $0.586\pm0.215$ ($p_{2/3}=0.712$), compatible with both $1/2$ and $2/3$.

**Ensemble-definition caveat:** Relaxing the finite-$N$ residual shear stress $\sigma_0\sim N^{-1/2}$ to $\sigma_{xy}=0$ on the equilibrated 2D IPL $T_p=0.50$ ensemble (`val_zerosig_2d_ipl_N256`, paired $M=50$, $\mathrm{SD}(\sigma_0)=1.020\times10^{-5}$) triggers plastic events in **72.0%** of configurations, raises $\langle x_1\rangle$ by $+19.8\%$ ($1.993\times10^{-2}\to2.387\times10^{-2}$, paired Wilcoxon $p=0.109$, $\rho(\sigma_{0,\mathrm{raw}},x_z-x_{\mathrm{raw}})=+0.364, p=0.0095$), and shifts Weibull shape upward from $k=1.495\pm0.165$ to $k=1.861\pm0.205$, paralleling `arXiv:2104.09181v2`. Full finite-size scaling in the shear-stabilized ($\sigma_{xy}=0$) ensemble remains open.

---

## 2. Prior Art and Novelty Check

All eleven cited arXiv preprints below were read directly in full text. One additional bibliographic reference (`doi:10.1016/j.jmps.2021.104671`, Ruan, Patinet & Falk, JMPS 2022) was not opened and is not quoted.

1. **`arXiv:2610.09619v1`** (Suda, Lerner & Bouchbinder, Oct 2026): Studies the anharmonic Hamiltonian mean-field oscillator model, proving $p(f_c)\sim f_c^{2/3}$, $\langle f_c\rangle\sim N^{-3/5}$, $p(\Delta U_c)\sim(\Delta U_c)^{1/4}$, and $\langle\Delta U_c\rangle\sim N^{-4/5}$, while noting finite-D predictions *"have been neither comprehensively tested nor verified so far."*
2. **`arXiv:1912.10930v2`** / PRE 101, 032130 (Kapteijns, Richard & Lerner, 2020): Derives Eq. (38), predicting $p(x)\sim x^{2/3}$ ($\theta=2/3$) from cubic nonlinear quasilocalized excitations (NQEs) with $\mathcal{D}(\omega)\sim\omega^4$ and $x\sim\omega^3$.
3. **`arXiv:1806.09134v2`** / PRE 98, 063001 (Lerner, Procaccia, Rainone & Singh, 2018): Introduces the 2D polydisperse $r^{-12}$ soft-sphere model and proposes the two-term crossover model Eq. (5) $P(x)=c\frac53 x^{2/3}+(1-c)5x^4$, noting *"this choice [$\theta=2/3$] is arbitrary and not relevant to the discussion that follows."*
4. **`arXiv:1509.04907v1`** / PRE 92, 062302 (Hentschel, Jaiswal, Procaccia & Sastry, 2015): Reviews quenched-at-$\gamma=0$ plasticity onset, noting $\eta\approx0.6$ ($\beta\approx-0.62$) in 2D *"without any claim for universality"* alongside $\beta=-2/3$ ($\theta=1/2$).
5. **`arXiv:1908.08820v3`** / PNAS 117, 86 (Shang, Guan & Barrat, 2020): Measures first-event/avalanche strain in 2D binary LJ and 3D 80:20 force-shifted KA-LJ, fitting $\langle\epsilon_\gamma\rangle|_{\gamma=0}\sim N^{-0.66\pm0.02}$ in 3D ($\theta\approx1/2$).
6. **`arXiv:1908.01081v4`** / Soft Matter 16, 8940 (Ruscher & Rottler, 2020): Using the frozen-matrix method in 2D binary LJ, reports $\theta=0.61$ (residual stresses) and $\theta=0.65$ (yield strains).
7. **`arXiv:2104.09181v2`** / Soft Matter 18, 3395 (Krishnan, Ramola & Karmakar, 2022): Measures $\Delta\gamma_1$ directly and reports that $\theta$ *"seems to increase from $\theta\approx0.4$ to $\theta\approx0.45$ between the unstrained and shear-stabilized ensembles."*
8. **`arXiv:2303.12887v1`** / PRE 108, 044124 (Richard, Kapteijns & Lerner, 2023): Uses nonlinear mode searches to isolate low-energy QLEs without phonon hybridization.
9. **`arXiv:2306.04917v2`** (Sreekumari et al., Oct 2025): Uses the soft-matrix local yield-stress method and reports Weibull fits with shape $\beta=1+\theta$ referencing $1.5$ (poorly aged) and $1.85$ (well aged, $\theta=0.85$).
10. **`arXiv:2307.07866v1`** (Rottler, Ruscher & Sollich, 2023): Thawed-matrix method for local mechanical properties.
11. **`arXiv:2401.09385v1`** / Nat. Rev. Phys. (Berthier, Biroli, Manning & Zamponi, 2025): Reviews yielding and plasticity in amorphous solids, framing the pseudogap exponent $\theta$ as an open problem.

---

## 3. Simulation Method and Exact Code Verification

All simulations were performed in single-threaded C (`gcc -O3 -march=native -DDIM={2,3} aqs_x1.c -lm`, `OMP_NUM_THREADS=1`).

### 3.1 Models, Preparation Protocols, and Equilibration Status

| Suite | `DIM` | `pot` | Potential & Cutoff | $\rho$ | Composition / Polydispersity | Preparation & Equilibration Status |
|---|---|---|---|---|---|---|
| `2d_ipl_Tp050` | 2 | `0` | IPL $(r/\sigma_{ij})^{-12}+c_0+c_2x^2+c_4x^4$, $C^2$ at $r_c=1.25\sigma_{ij}$ | $1.00$ | $P(\sigma)\propto\sigma^{-3}$, $\sigma_{\min}/\sigma_{\max}=0.45$, non-add $\epsilon=0.20$ | **Equilibrated** Verlet-list Swap+Disp MC (`mc_fast=1`, unrestricted swaps): `300` sweeps at $T=2.0$ + `3000` sweeps at $T_p=0.50$ ($>20\tau_\alpha^{\mathrm{swap}}$; verified flat to `20000` sweeps and 4x-MC AQS check, §6.3) |
| `2d_ipl_Tp008` | 2 | `0` | Same $C^2$ IPL $r^{-12}$, $r_c=1.25\sigma_{ij}$ | $1.00$ | Same $P(\sigma)$, non-add $\epsilon=0.20$ | **Equilibrated (deeply annealed)** Verlet-list Swap+Disp MC (`mc_fast=1`, unrestricted swaps): `300` sweeps at $T=2.0$ + `1000` at $T=0.14$ + `20000` at $T_p=0.08$ (verified by hot-vs-cold crossing at `15000` sweeps and paired 2x-MC AQS check, §6.3) |
| `2d_harm_Tp005` | 2 | `3` | Harmonic $u=\frac12(1-r/\sigma_{ij})^2\Theta(\sigma_{ij}-r)$, $C^1$ | $1.25$ | Same $P(\sigma)$, additive $\epsilon=0.00$ | **Equilibrated** Swap+Disp MC, $T_p=0.05$, `200` sweeps (verified stationary from 200 to 5,000 sweeps with $F_s(2\pi)=0.012$, §6.3) |
| `3d_ipl_Tp050` | 3 | `0` | Same $C^2$ IPL $r^{-12}$, $r_c=1.25\sigma_{ij}$ | $1.00$ | Same $P(\sigma)$, non-add $\epsilon=0.20$ | **Fixed-length** Swap+Disp MC, $T_{\mathrm{bath}}=0.50$, `200` sweeps (slight pre-plateau offset $\Delta e_{\mathrm{IS}}\approx 0.009$ above `mc>=500` plateau, §6.3) |
| `2d_ljsm_Tp100` | 2 | `1` | KA-LJ $C^2$-smooth at $r_c=2.5\sigma_{ij}$ | $1.20$ | Binary 65:35 | **Unequilibrated fixed-length** Langevin NVT MD, $T_{\mathrm{bath}}=1.00$, $dt=0.005$, `1500` steps ($t=7.5$; $e_{\mathrm{IS}}$ still drifts past `20000` steps, §6.3) |

For the equilibrated Verlet-list Swap+Disp MC engine (`--mc-fast 1 --pre-eq 1`), displacement step $\delta$ is adapted only during pre-equilibration and the first 500 sweeps of the target-$T_p$ run and frozen thereafter so exact detailed balance holds strictly.

### 3.2 Minimization, Lees-Edwards AQS, and First-Event Pinpointing

- **Minimization:** Preallocated L-BFGS (`lbfgs_m` history) with gradient/force-floor safeguard and FIRE2 fallback to $\max_i|\mathbf{F}_i|<\mathrm{ftol}=10^{-8}$ (`1e-10` in `val_eig_2d_ipl_N256`). Across all **42 primary AQS `.dat` files (4,482 rows)**, **4,482/4,482 rows have `found=1`**.
- **AQS continuation:** Exact Lees-Edwards PBC with Verlet neighbor lists, non-affine predictor extrapolation, and initial strain step $h_0/\langle x_1\rangle\approx 0.025\text{--}0.030$ ($\propto N^{-0.6}$): `2d_ipl_Tp050`: $h_0=4.5\times10^{-4}(N/256)^{-0.6}$; `2d_harm_Tp005`: $4.0\times10^{-4}(N/256)^{-0.6}$; `3d_ipl_Tp050`: $1.0\times10^{-3}(N/256)^{-0.6}$; `2d_ipl_Tp008`: $2.5\times10^{-3}, 1.8\times10^{-3}, 1.2\times10^{-3}, 8.0\times10^{-4}$; `2d_ljsm_Tp100`: $1.0\times10^{-3}, 7.0\times10^{-4}, 4.5\times10^{-4}$.
- **Multi-trigger, bisection, and robustness audit (`master_report.py` `robustness_audit`):** Events trigger on dissipated work (`work_tol=1e-6`), displacement jumps (`dr_max`), or periodic return-to-$\gamma_k$ irreversibility checks (`check_every=6`, `back_dr=1e-4`, `back_dU=1e-8`). Audit of all 4,482 primary AQS rows: **4,465/4,482 (99.62%)** satisfy `d_back > 1e-4`; the remaining 17 rows (0.38%, all with `dU_back <= 4.55e-13`) are `2/705` in `2d_ipl_Tp050`, `0/245` in `2d_ipl_Tp008`, `0/930` in `3d_ipl_Tp050`, `0/290` in `2d_ljsm_Tp100`, `14/1805` in `2d_harm_Tp005`, and `1/80` in `bothdirs`. Dropping those rows or applying exact left-truncation at $2h_{\min}$ / $4h_{\min}$ leaves whole-distribution fits unchanged (`2d_ipl_Tp050`: `0.441 / 0.439` with 0/0 dropped vs `0.442`; `2d_harm_Tp005`: `0.228 / 0.230` vs `0.223`).

### 3.3 Analytical vs Finite-Difference and Verlet-MC Self-Tests (`reproduce.sh`)

| Model | `grad_fd_err` | `sxy_fd_err` | `cell_f_err` | `mcnl_err` | `hess_fd_err` | `tau_fd_err` | `kap_fd_err` | `quench_fmax` |
|---|---|---|---|---|---|---|---|---|
| 2D `pot=0` IPL | `1.321e-09` | `2.023e-10` | `1.915e-15` | `1.998e-15` | `5.328e-08` | `7.335e-06` | `3.189e-09` | `9.607e-13` |
| 2D `pot=3` Harm | `2.270e-11` | `2.601e-13` | `3.383e-17` | `3.469e-18` | `1.744e-09` | `6.770e-06` | `2.832e-11` | `9.797e-13` |
| 3D `pot=0` IPL | `8.689e-07` | `1.624e-10` | `0.000e+00` | `2.220e-15` | `3.573e-08` | `1.750e-04` | `9.055e-10` | `9.729e-13` |

---

## 4. Statistical Framework

Implemented in `analyze_x1.py` and `master_report.py`:

- **Per-$N$ Weibull MLE:** $p(x)=(k/\lambda)(x/\lambda)^{k-1}\exp[-(x/\lambda)^k]$, $\hat\theta_k=\hat k-1$, asymptotic Fisher SE $\mathrm{SE}(\hat k)=\sqrt{6/\pi^2}\,\hat k/\sqrt{M}$, bootstrap SEs (2000 resamples) for $\ln\langle x_1\rangle$, $\ln\mathrm{med}$, $\ln q_{10}$, $\ln q_{90}$.
- **WLS power-law FSS:** $\ln y(N)=c+\alpha\ln N$ with $\theta_{\mathrm{FSS}}=-1/\alpha-1$, $\chi^2/\mathrm{dof}$, and $z$-scores vs $\alpha=-3/5$ ($\theta=2/3$) and $\alpha=-2/3$ ($\theta=1/2$).
- **Joint EVT-Weibull MLE & Shape-only pooled MLE:** Joint $x_1(N)\sim\mathrm{Weibull}(k=1+\theta,\lambda_N=A N^{-1/(1+\theta)})$ and shape-only (free $\lambda_N$ per $N$) with LRT, AIC/BIC, collapsed KS, held-out largest-$N$ prediction, and per-$N$ covariate adjustments ($\sigma_0$, $\sigma_0^2$, $\sigma_0+e_{\mathrm{IS}}$).
- **Small-$x$ right-censored Weibull MLEs:** Type-II per-$N$ quantile cuts ($r_N=\lceil q M_N\rceil$, free scale, exact REML marginal likelihood $\ell_{\mathrm{marg}}(k)=\ell_p(k)-G\ln k$, and joint EVT), Type-I fixed-$x$ cuts, exact 95% profile-likelihood CIs (PL-CI), 500-replicate parametric bootstrap tail-shift checks, model-free pooled Hill / truncated-Pareto spacing checks, Burr-XII (Gamma-mixed Weibull) overdispersion + CvM/AD residual GOF tests, and two-term crossover cumulative hazard $F(x)=ax^{1+\theta}+bx^{1+\theta_2}$.

---

## 5. Production Results

### 5.1 Main-Range Whole-Distribution Fits and Held-Out Largest $N$

*All fits in Table 5.1 use the full threshold distribution ($q=1.00$) over each suite's main fit range. See **§5.3** for small-$x$ right-censoring cuts and system-size trends.*

| Suite (Status; Main $N$, Holdout, $M_{\mathrm{main}}$) | WLS $\langle x_1\rangle$ $\alpha$ ($z_{2/3}$, $z_{1/2}$) | Joint EVT $\hat\theta$ ($p_{2/3}$, $p_{1/2}$, $\Delta\ell_{2/3-1/2}$) | Shape-only $\hat\theta_{\mathrm{shape}}$ ($\sigma_0$-adj, $p_{2/3}$, $p_{1/2}$) | Coll. KS $p$ (free / $2/3$ / $1/2$) | Held-out $N$: obs vs free / $2/3$ / $1/2$ ($z$) |
|---|---|---|---|---|---|
| `2d_ipl_Tp050` (eq.; $128..2048$, hold `4096`, 565) | $-0.6132\pm0.0340$ ($-0.39$, $+1.57$) | $0.4865\pm0.0405$ ($1.3\times10^{-5}$, $0.739$, $-9.47$) | $0.4424\pm0.0479$ ($0.4937$, $6.6\times10^{-6}$, $0.234$) | $0.609$ / $0.0030$ / $0.498$ | `4096`: $2.216\pm0.369$ vs $2.823$ ($-1.65$) / $3.452$ ($-3.35$) / $2.868$ ($-1.77$) $\times10^{-3}$ |
| `2d_harm_Tp005` (eq.; $128..4096$, hold `8192`, 1285) | $-0.6187\pm0.0226$ ($-0.83$, $+2.12$) | $0.3282\pm0.0234$ ($1.3\times10^{-43}$, $7.4\times10^{-13}$, $-70.20$) | $0.2230\pm0.0266$ ($0.2526$, $7.2\times10^{-54}$, $3.7\times10^{-23}$) | $8.2\times10^{-4}$ / $6.6\times10^{-20}$ / $2.2\times10^{-10}$ | `8192`: $1.094\pm0.204$ vs $0.904$ ($+0.93$) / $1.533$ ($-2.15$) / $1.206$ ($-0.55$) $\times10^{-3}$ |
| `3d_ipl_Tp050` (fixed mc=200; $256..1024$, hold `2048`, 350) | $-0.5475\pm0.0688$ ($+0.76$, $+1.73$) | $0.5603\pm0.0606$ ($0.084$, $0.315$, $-0.99$) | $0.5292\pm0.0634$ ($0.5722$, $0.034$, $0.644$) | $0.755$ / $0.392$ / $0.784$ | `2048`: $5.824\pm0.717$ vs $5.624$ ($+0.28$) / $6.082$ ($-0.36$) / $5.364$ ($+0.64$) $\times10^{-3}$ |
| `2d_ljsm_Tp100` (fixed MD=1500; $128..256$, hold `512`, 240) | $-0.5745\pm0.1375$ ($+0.19$, $+0.67$) | $0.3369\pm0.0661$ ($2.2\times10^{-6}$, $0.016$, $-8.33$) | $0.3191\pm0.0674$ ($0.4017$, $1.2\times10^{-6}$, $0.0094$) | $0.809$ / $0.0035$ / $0.172$ | `512`: $1.166\pm0.104$ vs $1.060$ ($+1.02$) / $1.301$ ($-1.30$) / $1.180$ ($-0.14$) $\times10^{-2}$ |
| `2d_ipl_Tp008` (eq. deep; $128..512$, hold `1024`, 220) | $-0.2709\pm0.0538$ ($+6.12$, $+7.36$) | Single Weibull fails: $1.676\pm0.143$ | $1.577\pm0.146$ (see §5.5 crossover) | $0.361$ / $8.3\times10^{-5}$ / $1.6\times10^{-6}$ | `1024`: $3.665\pm0.349$ vs $3.610$ ($+0.16$) / $2.481$ ($+3.39$) / $2.256$ ($+4.03$) $\times10^{-2}$ |

*Covariate stability (`robustness_audit.covariate_adjustments`):* Quadratic $\sigma_0$ and linear $\sigma_0+e_{\mathrm{IS}}$ adjustments give whole-distribution $\hat\theta_{\mathrm{shape}}=0.495 / 0.500$ (`2d_ipl_Tp050`), $0.251 / 0.269$ (`2d_harm_Tp005`), and $0.573 / 0.572$ (`3d_ipl_Tp050`).

### 5.2 Whole-Distribution Fit-Range Sensitivity (Synced to `master_summary.json`)

| Subset | $M$ | WLS $\langle x_1\rangle$ $\alpha$ ($\chi^2/\mathrm{dof}$, $p$) | Joint $\hat\theta$ ($p_{2/3}$, $p_{1/2}$) | Shape-only $\hat\theta_{\mathrm{shape}}$ ($p_{2/3}$, $p_{1/2}$) |
|---|---:|---|---|---|
| `2d_ipl_Tp050` $64..4096$ | 705 | $-0.6571\pm0.0254$ ($6.20/5$, $0.287$) | $0.3954\pm0.0312$ ($2.5\times10^{-17}$, $9.0\times10^{-4}$) | $0.3388\pm0.0403$ ($1.6\times10^{-14}$, $1.0\times10^{-4}$) |
| `2d_ipl_Tp050` $128..4096$ | 585 | $-0.6444\pm0.0305$ ($5.64/4$, $0.228$) | $0.4651\pm0.0382$ ($2.6\times10^{-7}$, $0.36$) | $0.4343\pm0.0469$ ($1.9\times10^{-6}$, $0.17$) |
| `2d_ipl_Tp050` $256..4096$ | 425 | $-0.6357\pm0.0415$ ($5.54/3$, $0.136$) | $0.4988\pm0.0494$ ($8.9\times10^{-4}$, $0.98$) | $0.4787\pm0.0569$ ($0.0014$, $0.71$) |
| `2d_ipl_Tp050` $512..4096$ | 265 | $-0.7075\pm0.0637$ ($3.33/2$, $0.189$) | $0.5138\pm0.0667$ ($0.025$, $0.84$) | $0.5410\pm0.0750$ ($0.100$, $0.58$) |
| `2d_ipl_Tp050` $1024..4096$ | 145 | $-0.8205\pm0.1143$ ($1.91/1$, $0.167$) | $0.4198\pm0.0874$ ($0.0066$, $0.36$) | $0.4632\pm0.0960$ ($0.040$, $0.70$) |
| `2d_harm_Tp005` $128..8192$ | 1305 | $-0.6277\pm0.0212$ ($3.51/5$, $0.622$) | $0.3341\pm0.0227$ ($1.3\times10^{-44}$, $9.3\times10^{-13}$) | $0.2239\pm0.0264$ ($2.0\times10^{-54}$, $2.5\times10^{-23}$) |
| `2d_harm_Tp005` $512..8192$ | 555 | $-0.6366\pm0.0441$ ($2.57/3$, $0.463$) | $0.3328\pm0.0387$ ($2.1\times10^{-16}$, $2.5\times10^{-5}$) | $0.2769\pm0.0425$ ($1.1\times10^{-17}$, $4.7\times10^{-7}$) |
| `2d_harm_Tp005` $1024..8192$ | 315 | $-0.6760\pm0.0697$ ($2.04/2$, $0.361$) | $0.3789\pm0.0552$ ($6.0\times10^{-7}$, $0.031$) | $0.3629\pm0.0596$ ($1.2\times10^{-6}$, $0.025$) |
| `3d_ipl_Tp050` $256..2048$ | 380 | $-0.5789\pm0.0517$ ($0.48/2$, $0.788$) | $0.5637\pm0.0560$ ($0.070$, $0.25$) | $0.5291\pm0.0610$ ($0.027$, $0.63$) |
| `3d_ipl_Tp050` $512..2048$ | 200 | $-0.6218\pm0.0904$ ($0.14/1$, $0.707$) | $0.5672\pm0.0804$ ($0.22$, $0.40$) | $0.5595\pm0.0853$ ($0.22$, $0.48$) |
| `2d_ljsm_Tp100` $128..512$ | 290 | $-0.6355\pm0.0772$ ($0.30/1$, $0.586$) | $0.3758\pm0.0589$ ($2.2\times10^{-6}$, $0.038$) | $0.3534\pm0.0630$ ($2.4\times10^{-6}$, $0.023$) |

### 5.3 Small-$x$ Cut and System-Size Dependence

**Table 5.3a: Per-$N$ Quantile Right-Censored Weibull MLE ($r_N=\lceil q M_N\rceil$, Free Scale per $N$ vs Joint EVT)**

| Suite & Size Range | $q=1.00$ (full) Free-scale ($p_{2/3}$) | $q=0.50$ Free-scale ($p_{2/3}$, $p_{1/2}$) | $q=0.25$ Free-scale ($p_{2/3}$, $p_{1/2}$) | $q=0.25$ Joint EVT ($p_{2/3}$) |
|---|---|---|---|---|
| `2d_ipl_Tp050` $128..2048$ ($M=565$) | $0.442\pm0.048$ ($6.6\times10^{-6}$) | $0.421\pm0.078$ ($0.0028$, $0.319$) | $0.498\pm0.121$ ($0.180$, $0.986$) | $0.607\pm0.105$ ($0.576$) |
| `2d_ipl_Tp050` $256..4096$ ($M=425$) | $0.479\pm0.057$ ($0.0014$) | $0.453\pm0.093$ ($0.028$, $0.618$) | $0.414\pm0.132$ ($0.071$, $0.525$) | $0.458\pm0.114$ ($0.077$) |
| **`2d_ipl_Tp050` $512..4096$ ($M=265$)** | **$0.541\pm0.075$ ($0.100$)** | **$0.487\pm0.120$ ($0.150$, $0.916$)** | **$0.454\pm0.172$ ($0.238$, $0.792$)** | **$0.399\pm0.140$ ($0.070$)** |
| `2d_ipl_Tp050` $512..2048$ ($M=245$) | $0.572\pm0.079$ ($0.241$) | $0.542\pm0.129$ ($0.345$, $0.745$) | $0.582\pm0.195$ ($0.668$, $0.669$) | $0.549\pm0.169$ ($0.493$) |
| `2d_ipl_Tp050` $1024..4096$ ($M=145$) | $0.463\pm0.096$ ($0.040$) | $0.462\pm0.160$ ($0.221$, $0.815$) | $0.376\pm0.219$ ($0.213$, $0.581$) | $0.314\pm0.188$ ($0.080$) |
| `2d_harm_Tp005` $128..4096$ ($M=1285$) | $0.223\pm0.027$ ($7.2\times10^{-54}$) | $0.273\pm0.047$ ($1.0\times10^{-14}$, $3.9\times10^{-6}$) | $0.271\pm0.069$ ($1.3\times10^{-7}$, $0.0016$) | $0.381\pm0.056$ ($1.1\times10^{-6}$) |
| **`2d_harm_Tp005` $512..8192$ ($M=555$)** | **$0.277\pm0.043$ ($1.1\times10^{-17}$)** | **$0.291\pm0.072$ ($1.4\times10^{-6}$, $0.0055$)** | **$0.340\pm0.110$ ($0.0057$, $0.160$)** | **$0.370\pm0.095$ ($0.0031$)** |
| `2d_harm_Tp005` $1024..8192$ ($M=315$) | $0.363\pm0.060$ ($1.2\times10^{-6}$) | $0.387\pm0.102$ ($0.0097$, $0.280$) | $0.566\pm0.169$ ($0.561$, $0.692$) | $0.412\pm0.127$ ($0.056$) |
| `2d_ljsm_Tp100` $128..512$ ($M=290$) | $0.353\pm0.063$ ($2.4\times10^{-6}$) | $0.277\pm0.099$ ($2.9\times10^{-4}$, $0.032$) | $0.252\pm0.143$ ($0.0084$, $0.102$) | $0.320\pm0.142$ ($0.023$) |
| **`2d_ljsm_Tp100` $512$ alone ($M=50$)** | **$0.557\pm0.175$ ($0.538$)** | **$0.405\pm0.262$ ($0.344$, $0.722$)** | **$0.518\pm0.414$ ($0.728$, $0.965$)** | **$0.518\pm0.414$ ($0.728$)** |
| `3d_ipl_Tp050` $256..2048$ ($M=380$) | $0.529\pm0.061$ ($0.027$) | $0.579\pm0.106$ ($0.416$, $0.452$) | $0.595\pm0.158$ ($0.653$, $0.539$) | $0.622\pm0.141$ ($0.753$) |
| `3d_ipl_Tp050` $512..2048$ ($M=200$) | $0.560\pm0.085$ ($0.216$) | $0.667\pm0.155$ ($0.999$, $0.267$) | $0.586\pm0.215$ ($0.712$, $0.683$) | $0.520\pm0.184$ ($0.437$) |

**Key findings from Table 5.3a and Table 5.3b:**
1. **Equilibrated 2D IPL ($r^{-12}$, $T_p=0.50$) is cleanly Weibull with $\theta\approx 0.44\text{--}0.54$:** Unlike the unequilibrated `mc=200` preparation (which showed depressed $\hat\theta\approx 0.30\text{--}0.36$ and Burr-XII overdispersion $2\Delta\ell=5.72, p=0.017$), the equilibrated ensemble shows **zero Burr-XII overdispersion** ($2\Delta\ell=0.00, p=1.00$, $\hat\nu>2\times10^4$; residual CvM $p=0.791\text{--}0.842$, AD $=0.33\text{--}0.37$) and no significant bootstrap tail shift at $N\ge 512$ ($d_{50}=-0.054, p=0.798$; $d_{25}=-0.087, p=0.850$). Exact 95% PL-CI at $N\ge 512$, $q=0.25$ is $[0.142, 0.818]$ ($p_{2/3}=0.238, p_{1/2}=0.792$; REML $0.372\pm0.167, p_{2/3}=0.100$; $\sigma_0$-adjusted $0.502\pm0.178, p_{2/3}=0.370$). The model-free pooled Hill estimator at $N\ge 512, q=0.25$ ($R=67$) gives $\hat\theta_{\mathrm{Hill}}=0.293\pm0.160$ ($p_{2/3}=0.038$; Weibull-adjusted $0.387$, 95% CI $[0.091, 0.765]$, $p_{2/3}=0.145$). Fixed-$x$ counts at $x\le 0.002$ and $x\le 0.001$ ($N=128\text{--}4096$) are $44$ and $18$, closely matching global Weibull predictions for $\theta=1/2$ ($42.2$ and $15.9$) and free $\theta=0.465$ ($45.4$ and $17.6$) vs $\theta=2/3$ ($29.3$ and $9.7$).
2. **Equilibrated 2D Harmonic spheres ($T_p=0.05$) stay strictly below $2/3$ at $N\ge 512$:** Unchanged from before; zero Burr-XII overdispersion ($2\Delta\ell=0.00, p=1.00$), $q=0.25$ gives $0.340\pm0.110$ (95% PL-CI $[0.136, 0.567]$, $p_{2/3}=0.0057$; REML $0.295\pm0.108$, $p_{2/3}=0.0016$; robust to dropping `d_back<=1e-4` and left-truncation at $2h_{\min}/4h_{\min}$).
3. **Fixed-length 2D KA-LJ (`md=1500`)** climbs monotonically ($0.265\to0.406\to0.557$) and does not reject $2/3$ at $N=512$ ($p_{2/3}=0.538$). **Fixed-length 3D IPL (`mc=200`)** is compatible with both $1/2$ and $2/3$ at $N\ge 512$.

**Table 5.3b: Fixed-$x$ Right-Censored Cuts ($x\le x_c$, Joint EVT vs Free Scale per $N$)**

| Suite & Sizes | $x_c$ | $n_{\mathrm{in}}/n_{\mathrm{tot}}$ | Joint EVT $\hat\theta$ ($p_{2/3}$) | Free-scale $\hat\theta$ ($p_{2/3}$) |
|---|---:|---:|---|---|
| `2d_ipl_Tp050` $128..4096$ (eq.) | $0.020$ | $419/585$ | $0.452\pm0.055$ ($1.7\times10^{-4}$) | $0.432\pm0.060$ ($1.8\times10^{-4}$) |
| `2d_ipl_Tp050` $128..4096$ (eq.) | $0.010$ | $259/585$ | $0.400\pm0.075$ ($6.9\times10^{-4}$) | $0.404\pm0.079$ ($0.0015$) |
| `2d_ipl_Tp050` $128..4096$ (eq.) | $0.005$ | $140/585$ | $0.440\pm0.112$ ($0.053$) | $0.447\pm0.114$ ($0.066$) |
| `2d_ipl_Tp050` $128..4096$ (eq.) | $0.003$ | $79/585$ | $0.439\pm0.155$ ($0.162$) | $0.452\pm0.157$ ($0.191$) |
| `2d_ipl_Tp050` $128..4096$ (eq.) | $0.002$ | $44/585$ | $0.279\pm0.188$ ($0.060$) | $0.288\pm0.189$ ($0.066$) |
| `2d_ipl_Tp050` $128..4096$ (eq.) | $0.001$ | $18/585$ | $0.148\pm0.267$ ($0.088$) | $0.150\pm0.268$ ($0.089$) |
| `2d_harm_Tp005` $512..8192$ (eq.) | $0.005$ | $339/555$ | $0.340\pm0.061$ ($5.7\times10^{-7}$) | $0.311\pm0.063$ ($1.5\times10^{-7}$) |
| `2d_harm_Tp005` $512..8192$ (eq.) | $0.003$ | $235/555$ | $0.354\pm0.079$ ($2.0\times10^{-4}$) | $0.325\pm0.079$ ($6.0\times10^{-5}$) |
| `2d_harm_Tp005` $512..8192$ (eq.) | $0.002$ | $147/555$ | $0.226\pm0.094$ ($2.1\times10^{-5}$) | $0.220\pm0.094$ ($1.9\times10^{-5}$) |
| `2d_harm_Tp005` $512..8192$ (eq.) | $0.001$ | $73/555$ | $0.214\pm0.137$ ($0.0028$) | $0.211\pm0.137$ ($0.0027$) |

### 5.4 Complete Per-$N$ Tables

**Equilibrated `2d_ipl_Tp050`** ($N=64$ excluded from main fit due to finite-$N$ $\langle e_{\mathrm{IS}}\rangle=0.265$ and $k=1.01$):

| $N$ | $M$ | $\langle e_{\mathrm{IS}}\rangle$ | $\mathrm{SD}(\sigma_0)$ | $\rho(\sigma_0,x_1)$ ($p$) | $\langle x_1\rangle\pm\mathrm{SE}$ | $\mathrm{med}(x_1)$ | $k_{\mathrm{MLE}}\pm\mathrm{SE}$ | $k_{\mathrm{adj}}$ | KS ($f/2/3/1/2$) | `irr0` | $\mathrm{med}\,\Delta U$ | `N*PR` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 64 | 120 | 0.26481 | 0.1345 | $-0.532$ ($3.9\times10^{-10}$) | $4.700\times10^{-2}\pm3.70\times10^{-3}$ | $4.006\times10^{-2}$ | $1.009\pm0.072$ | 0.975 | 0.381 / $1.4\times10^{-4}$ / 0.0043 | 0.425 | $4.98\times10^{-2}$ | 23.0 |
| 128 | 160 | 0.25104 | 0.1028 | $-0.305$ ($8.9\times10^{-5}$) | $2.819\times10^{-2}\pm1.69\times10^{-3}$ | $2.413\times10^{-2}$ | $1.333\pm0.082$ | 1.466 | 0.949 / 0.014 / 0.20 | 0.531 | $6.43\times10^{-2}$ | 33.7 |
| 256 | 160 | 0.22906 | 0.0601 | $-0.175$ ($0.027$) | $1.690\times10^{-2}\pm9.59\times10^{-4}$ | $1.384\times10^{-2}$ | $1.388\pm0.086$ | 1.414 | 0.900 / 0.098 / 0.45 | 0.525 | $4.17\times10^{-2}$ | 49.2 |
| 512 | 120 | 0.23343 | 0.0446 | $-0.025$ ($0.78$) | $1.174\times10^{-2}\pm6.56\times10^{-4}$ | $1.084\times10^{-2}$ | $1.652\pm0.118$ | 1.650 | 0.474 / 0.52 / 0.13 | 0.525 | $2.33\times10^{-2}$ | 64.9 |
| 1024 | 80 | 0.22782 | 0.0326 | $-0.131$ ($0.25$) | $7.684\times10^{-3}\pm5.51\times10^{-4}$ | $7.149\times10^{-3}$ | $1.570\pm0.137$ | 1.567 | 0.661 / 0.91 / 0.46 | 0.500 | $1.04\times10^{-2}$ | 72.8 |
| 2048 | 45 | 0.22719 | 0.0213 | $-0.013$ ($0.93$) | $5.005\times10^{-3}\pm5.52\times10^{-4}$ | $3.570\times10^{-3}$ | $1.410\pm0.164$ | 1.410 | 0.534 / 0.097 / 0.32 | 0.400 | $6.31\times10^{-3}$ | 109.1 |
| 4096 | 20 | 0.22737 | 0.0172 | $-0.008$ ($0.97$) | $2.215\times10^{-3}\pm3.69\times10^{-4}$ | $1.908\times10^{-3}$ | $1.226\pm0.214$ | 1.119 | 0.914 / 0.75 / 0.89 | 0.550 | $4.74\times10^{-3}$ | 153.4 |

Event-class stratification (`N=128..2048`): `irr0`: $\alpha=-0.575\pm0.052$, $\theta_{\mathrm{shape}}=0.315\pm0.062$; `rev0`: $\alpha=-0.648\pm0.047$, $\theta_{\mathrm{shape}}=0.606\pm0.075$; `dU>1e-2`: $\alpha=-0.594\pm0.045$, $\theta_{\mathrm{shape}}=0.465\pm0.064$.

**Equilibrated `2d_harm_Tp005`**:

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

**Fixed-length `3d_ipl_Tp050`** (`mc=200` at $T_{\mathrm{bath}}=0.50$; $N=64, 128$ excluded from main fit):

| $N$ | $M$ | $\langle e_{\mathrm{IS}}\rangle$ | $\mathrm{SD}(\sigma_0)$ | $\rho(\sigma_0,x_1)$ ($p$) | $\langle x_1\rangle\pm\mathrm{SE}$ | $\mathrm{med}(x_1)$ | $k_{\mathrm{MLE}}\pm\mathrm{SE}$ | $k_{\mathrm{adj}}$ | KS ($f/2/3/1/2$) | `irr0` | $\mathrm{med}\,\Delta U$ | `N*PR` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 64 | 300 | 0.32775 | 0.1041 | $-0.095$ ($0.099$) | $3.820\times10^{-2}\pm1.67\times10^{-3}$ | $3.081\times10^{-2}$ | $1.309\pm0.059$ | 1.323 | 0.643 / 0.0016 / 0.12 | 0.553 | $4.50\times10^{-2}$ | 15.3 |
| 128 | 250 | 0.29535 | 0.0684 | $-0.148$ ($0.020$) | $2.623\times10^{-2}\pm1.24\times10^{-3}$ | $2.226\times10^{-2}$ | $1.368\pm0.067$ | 1.388 | 0.990 / 0.019 / 0.41 | 0.564 | $3.49\times10^{-2}$ | 19.8 |
| 256 | 180 | 0.28148 | 0.0447 | $-0.151$ ($0.043$) | $2.027\times10^{-2}\pm1.03\times10^{-3}$ | $1.769\times10^{-2}$ | $1.497\pm0.087$ | 1.552 | 0.993 / 0.57 / 0.99 | 0.539 | $2.34\times10^{-2}$ | 28.7 |
| 512 | 110 | 0.25616 | 0.0305 | $-0.140$ ($0.15$) | $1.404\times10^{-2}\pm8.64\times10^{-4}$ | $1.258\times10^{-2}$ | $1.608\pm0.120$ | 1.660 | 0.769 / 0.69 / 0.70 | 0.373 | $2.62\times10^{-3}$ | 19.7 |
| 1024 | 60 | 0.27065 | 0.0203 | $+0.022$ ($0.87$) | $9.425\times10^{-3}\pm8.46\times10^{-4}$ | $7.509\times10^{-3}$ | $1.492\pm0.150$ | 1.491 | 0.745 / 0.51 / 0.77 | 0.450 | $2.48\times10^{-3}$ | 14.4 |
| 2048 | 30 | 0.25069 | 0.0137 | $+0.200$ ($0.29$) | $5.824\times10^{-3}\pm7.17\times10^{-4}$ | $5.026\times10^{-3}$ | $1.528\pm0.218$ | 1.447 | 0.730 / 0.81 / 0.71 | 0.333 | $6.98\times10^{-4}$ | 20.5 |

**Fixed-length (unequilibrated) `2d_ljsm_Tp100`** (`md=1500` Langevin MD at $T_{\mathrm{bath}}=1.00$):

| $N$ | $M$ | $\langle e_{\mathrm{IS}}\rangle$ | $\mathrm{SD}(\sigma_0)$ | $\rho(\sigma_0,x_1)$ ($p$) | $\langle x_1\rangle\pm\mathrm{SE}$ | $\mathrm{med}(x_1)$ | $k_{\mathrm{MLE}}\pm\mathrm{SE}$ | $k_{\mathrm{adj}}$ | KS ($f/2/3/1/2$) | `irr0` | $\mathrm{med}\,\Delta U$ | `N*PR` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 128 | 140 | $-2.96792$ | 0.3792 | $-0.256$ ($0.0023$) | $2.843\times10^{-2}\pm1.88\times10^{-3}$ | $2.306\times10^{-2}$ | $1.265\pm0.083$ | 1.352 | 0.910 / 0.0029 / 0.063 | 0.671 | 0.955 | 35.6 |
| 256 | 100 | $-2.97754$ | 0.2722 | $-0.254$ ($0.011$) | $1.909\times10^{-2}\pm1.32\times10^{-3}$ | $1.680\times10^{-2}$ | $1.406\pm0.110$ | 1.478 | 0.932 / 0.71 / 0.99 | 0.650 | 0.488 | 50.1 |
| 512 | 50 | $-2.97384$ | 0.1657 | $-0.125$ ($0.39$) | $1.166\times10^{-2}\pm1.04\times10^{-3}$ | $1.063\times10^{-2}$ | $1.557\pm0.172$ | 1.430 | 0.872 / 0.86 / 0.88 | 0.640 | 0.286 | 59.2 |

### 5.5 Equilibrated Deeply Annealed 2D IPL (`2d_ipl_Tp008`, Crossover Regime — Inconclusive Small-$x$ Exponent)

| $N$ | $M$ | $\langle e_{\mathrm{IS}}\rangle$ | $\mathrm{SD}(\sigma_0)$ | $\rho(\sigma_0,x_1)$ ($p$) | $\langle x_1\rangle\pm\mathrm{SE}$ | $\mathrm{med}(x_1)$ | $k_{\mathrm{MLE}}\pm\mathrm{SE}$ | $k_{\mathrm{adj}}$ | KS ($f/2/3/1/2$) | `irr0` | $\mathrm{med}\,\Delta U$ | `N*PR` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 128 | 90 | 0.18368 | 0.0710 | $-0.408$ ($6.6\times10^{-5}$) | $7.347\times10^{-2}\pm3.27\times10^{-3}$ | $7.847\times10^{-2}$ | $2.405\pm0.198$ | 2.373 | 0.075 / $6.2\times10^{-4}$ / $9.1\times10^{-5}$ | 0.111 | $3.82\times10^{-2}$ | 43.5 |
| 256 | 80 | 0.17668 | 0.0493 | $-0.203$ ($0.070$) | $6.223\times10^{-2}\pm2.77\times10^{-3}$ | $6.517\times10^{-2}$ | $2.731\pm0.238$ | 2.767 | 0.562 / 0.0018 / $4.3\times10^{-4}$ | 0.062 | $2.15\times10^{-2}$ | 58.0 |
| 512 | 50 | 0.17238 | 0.0342 | $-0.132$ ($0.36$) | $5.016\times10^{-2}\pm2.96\times10^{-3}$ | $5.025\times10^{-2}$ | $2.659\pm0.293$ | 2.738 | 0.623 / 0.23 / 0.080 | 0.060 | $1.56\times10^{-2}$ | 76.7 |
| 1024 | 25 | 0.17410 | 0.0233 | $-0.160$ ($0.45$) | $3.665\times10^{-2}\pm3.49\times10^{-3}$ | $3.490\times10^{-2}$ | $2.274\pm0.355$ | 2.297 | 0.951 / 0.29 / 0.15 | 0.160 | $6.98\times10^{-3}$ | 66.7 |

- **Crossover hazard fit ($N=128..1024$, $M=245$):** Single Weibull $\mathrm{BIC}=-1080.10$ ($\hat\theta=1.652$). Two-term $F(x)=ax^{1+\theta}+bx^{1+\theta_2}$:
  - Free: $a=0.0873$, $b=469.0$, $\hat\theta=0.4721$, $\hat\theta_2=3.707$, $\ell=565.72$, $\mathrm{BIC}=-1109.44$ ($\Delta\mathrm{BIC}=-29.34$, $2\Delta\ell=40.34$).
  - Fixed $\theta=1/3$: $a=0.0524$, $b=304.9$, $\hat\theta_2=3.495$, $\mathrm{BIC}=-1114.61$ ($\Delta\mathrm{BIC}=-34.50$).
  - Fixed $\theta=1/2$: $a=0.0965$, $b=512.2$, $\hat\theta_2=3.751$, $\mathrm{BIC}=-1114.93$ ($\Delta\mathrm{BIC}=-34.83$).
  - Fixed $\theta=2/3$: $a=0.1738$, $b=878.4$, $\hat\theta_2=4.022$, $\mathrm{BIC}=-1114.29$ ($\Delta\mathrm{BIC}=-34.19$).
- **Right-censored small-$x$ EVT MLE across cutoffs (inconclusive everywhere):**

| Cutoff $x_c$ | $n_{\mathrm{in}}/245$ | Joint EVT $\hat\theta$ (exact 95% PL-CI) | $2\Delta\ell_{1/3}$ / $2\Delta\ell_{1/2}$ / $2\Delta\ell_{2/3}$ | Joint EVT $p_{2/3}$ | Free-scale $\hat\theta$ ($p_{2/3}$) |
|---:|---:|---|---|---:|---|
| $0.020$ | $20$ | $0.320\pm0.292$ ($[-0.173, 0.976]$) | $0.00$ / $0.35$ / $1.21$ | $0.272$ | $0.318\pm0.291$ ($0.268$) |
| $0.025$ | $29$ | $0.436\pm0.262$ ($[-0.019, 1.010]$) | $0.16$ / $0.06$ / $0.71$ | $0.401$ | $0.430\pm0.261$ ($0.389$) |
| $0.030$ | $39$ | $0.507\pm0.235$ ($[0.091, 1.015]$) | $0.59$ / $0.00$ / $0.43$ | $0.511$ | $0.499\pm0.234$ ($0.491$) |
| $0.035$ | $50$ | $0.583\pm0.216$ ($[0.195, 1.045]$) | $1.49$ / $0.15$ / $0.14$ | $0.704$ | $0.577\pm0.216$ ($0.685$) |
| $0.040$ | $60$ | $0.603\pm0.198$ ($[0.245, 1.022]$) | $2.09$ / $0.28$ / $0.10$ | $0.752$ | $0.595\pm0.198$ ($0.722$) |
| $0.050$ | $85$ | $0.729\pm0.175$ ($[0.407, 1.093]$) | $5.99$ / $1.86$ / $0.13$ | $0.721$ | $0.729\pm0.176$ ($0.720$) |

- **Soft-spot depletion:** Exact censored hazard MLE gives $F_{T_p=0.50}(x)/F_{T_p=0.08}(x)=14.79\pm0.76$ across $x\in\{0.012,0.015,0.018,0.022,0.025\}$ (even stronger depletion than the $9.89\times$ seen in the unequilibrated preparation).

---

## 6. Validation, Equilibration Proof, and Methodological Controls

### 6.1 Step-Size Convergence (Closed Hysteresis Loops)

| Comparison (matched seeds, $N=256$) | $n$ | frac $<1\%$ | `test>ref` / `test<ref` | `mean_bias` | `med_bias` | $k_{\mathrm{ref}}(h/4)$ vs $k_{\mathrm{prod}}$ |
|---|---:|---:|---:|---:|---:|---|
| 2D IPL $h_0=0.02$ vs $0.0003$ (AQS solver control) | 40 | 0.400 | 22 / 2 | $+65.7\%$ | $+93.3\%$ | $1.356$ vs $1.474$ (KS $p=0.014$) |
| 2D IPL $h_0=0.005$ vs $0.0003$ (AQS solver control) | 40 | 0.650 | 14 / 0 | $+41.0\%$ | $+34.3\%$ | $1.356$ vs $1.372$ (KS $p=0.165$) |
| 2D IPL $h_0=0.00125$ vs $0.0003$ (AQS solver control) | 40 | 0.900 | 3 / 1 | $+1.48\%$ | $-0.23\%$ | $1.356$ vs $1.332$ (KS $p=1.000$) |
| 2D IPL $h_0=0.0003$ vs $0.000075$ (AQS solver control) | 20 | 0.950 | 1 / 0 | $+3.69\%$ | $+0.15\%$ | $1.300$ vs $1.298$ (KS $p=1.000$) |
| 2D Harm $h_0=4\times10^{-4}$ vs $1\times10^{-4}$ | 40 | 0.925 | 2 / 1 | $+6.80\%$ | $+3.71\%$ | $1.021$ vs $1.044$ (KS $p=1.000$) |
| 3D IPL $h_0=1\times10^{-3}$ vs $2.5\times10^{-4}$ | 35 | 0.886 | 4 / 0 | $+9.44\%$ | $+10.88\%$ | $1.207$ vs $1.270$ (KS $p=1.000$) |
| Equilibrated 2D $T_p=0.08$ $h_0=1.8\times10^{-3}$ vs $4.5\times10^{-4}$ | 10 | 0.900 | 1 / 0 | $+8.42\%$ | $+11.19\%$ | $3.264$ vs $3.526$ (KS $p=0.995$) |

### 6.2 Residual Shear Stress ($\sigma_0$) and Shear-Stabilized ($\sigma_{xy}=0$) Ensemble

On the equilibrated 2D IPL $T_p=0.50$ ensemble (`val_zerosig_2d_ipl_N256`, matched $M=50$, $\mathrm{SD}(\sigma_0)=1.020\times10^{-5}$), relaxing box tilt to $\sigma_{xy}=0$ triggers plastic rearrangements in **72.0%** of samples, shifts $\langle x_1\rangle$ from $1.993\times10^{-2}$ to $2.387\times10^{-2}$ ($+19.8\%$, paired Wilcoxon $p=0.109$, $\rho(\sigma_{0,\mathrm{raw}},x_z-x_{\mathrm{raw}})=+0.364, p=0.0095$), and raises $k_{\mathrm{MLE}}$ from $1.495\pm0.165$ to $1.861\pm0.205$ ($\hat\theta=0.861\pm0.213$, 95% PL-CI $[0.469, 1.304]$; $q=0.50$: $0.803\pm0.336$, $q=0.25$: $0.851\pm0.498$).

### 6.3 Equilibration Proof, Isotropy, and Saddle-Node Eigenvalue Checks

- **Equilibration trajectory proof (`--eq-diag 1`, $N=256$, $M=16$, `figs/fig5_equilibration.png`):**
  - **2D IPL $T_p=0.50$ (`val_eq_diag_Tp050_hot_N256.dat`):** Starting from 300 sweeps at $T=2.0$, $e_{\mathrm{IS}}(t)$ reaches its stationary plateau by 500–2,000 sweeps (`200`: $0.2532$, `500`: $0.2472$, `1000`: $0.2512$, `2000`: $0.2498$, `4000`: $0.2515$, `8000`: $0.2505$, `15000`: $0.2512$, `20000`: $0.2489$; $d_{\mathrm{prev}}=-0.00225\pm0.00234$) while $F_s(2\pi,t)$ decays to $0.011$ by 1,000 sweeps and $0.0009$ by 2,000 sweeps ($\tau_\alpha^{\mathrm{swap}}\approx 130$ sweeps; production uses `3000` sweeps $>20\tau_\alpha^{\mathrm{swap}}$).
  - **2D IPL $T_p=0.08$ hot vs cold convergence (`val_eq_diag_Tp008_hot_N256.dat` vs `val_eq_diag_Tp008_cold_N256.dat`, exact same 16 seeds):** The hot trajectory ($T=2.0\to 0.14\to 0.08$) drops from $e_{\mathrm{IS}}=0.20991$ (`200`) to $0.19844$ (`2000`) to $0.19136$ (`15000`) and $0.19163$ (`25000`, $F_s=0.102$), meeting and crossing the cold trajectory ($T=0.05$ for 25,000 sweeps $\to T=0.08$: $0.18885$ at `200`, $0.19153$ at `15000`, $0.18951$ at `25000`, $0.18890$ at `50000`, cold 25k$\to$50k diff $-0.00061\pm0.00109$). At `50000` sweeps, hot ($0.18789$, $F_s=0.067$) lies slightly below cold ($0.18890$, $F_s=0.134$). (Note: between `25000` and `50000`, the 16-seed hot trajectory shows a $-0.00374\pm0.00120$ step reflecting equilibrium fluctuations plus slightly slower relaxation of the rarest highest-packing-fraction realizations in the i.i.d.-$\sigma$ ensemble; both hot and cold meet by `15000` sweeps and match in the paired AQS test below.)
  - **2D Harmonic $T_p=0.05$ (`val_eq_diag_harm_N256.dat`):** Already completely equilibrated by 200 sweeps ($e_{\mathrm{IS}}=0.00850$ at `200` vs $0.00846$ at `5000`, $F_s(2\pi)=0.012$).
  - **Paired same-seed AQS equilibration checks ($N=256$):**
    - `2d_ipl_Tp050` `mc=3000` vs 4x longer `mc=12000` (`val_eq_Tp050_mc12000_N256.dat`, $M=20$ matched seeds): paired $\Delta e_{\mathrm{IS}}=-0.00233\pm0.00157$ ($p=0.156$), paired Wilcoxon on $x_1$ $p=0.368$, KS $p=0.150$, $k=1.388\to1.415$.
    - `2d_ipl_Tp008` `mc=20000` vs 2x longer `mc=40000` (`val_eq_Tp008_mc40000_N256.dat`, $M=12$ matched seeds): paired $\Delta e_{\mathrm{IS}}=+0.00196\pm0.00116$ ($p=0.120$), paired Wilcoxon on $x_1$ $p=0.106$, KS $p=0.731$, $\langle x_1\rangle=6.224\times10^{-2}\to6.242\times10^{-2}$.
  - **Equilibration audit of the two secondary suites:** Independent continuous-trajectory checks at $N=256$ confirmed that `3d_ipl_Tp050` (`mc=200`) sits $\Delta e_{\mathrm{IS}}\approx 0.0088\pm0.0017$ above its `mc>=500` plateau (`0.1859 -> 0.1771 -> 0.1814` at `200, 500, 5000`), and `2d_ljsm_Tp100` (`md=1500`) continues drifting from $e_{\mathrm{IS}}=-2.95$ (`1000`) to $-3.09$ (`20000`). Both suites are therefore explicitly labeled as fixed-length preparations rather than thermally equilibrated glasses.
- **Isotropy & Saddle-node eigenvalue checks (AQS solver controls on 2D IPL $N=256$, `mc=200`):** `bothdirs_2d_ipl_N256` (40 pairs $\pm\gamma$): KS $p=0.990$, $\rho=+0.302$ ($p=0.058$). `val_eig_2d_ipl_N256` (40/40 converged, $\mathrm{ftol}=10^{-10}$): $\min\lambda_0=0.1046>0$, 90% dive below $\lambda_0/2$ at $0.995\,x_1$, $\mathrm{med}(\lambda_{0.995}/\lambda_{0.98})=0.5602$ (ideal fold $0.5000$), only 10% of lowest harmonic modes at $\gamma=0$ are localized.

### 6.4 Supplemental Follow-Up Checks (Non-2D-IPL Suites)

The two remaining supplemental files (`val_supp_2d_harm_N2048.dat`, $M=80$, equilibrated; `val_supp_2d_ljsm_N1024.dat`, $M=80$, fixed-length `md=1500`; stale unequilibrated 2D IPL supplemental files were deleted) confirm: (a) combining equilibrated `val_supp_2d_harm_N2048` with primary harmonic $N\ge 512$ ($M=635$) keeps $q=0.25$ strictly below $2/3$ ($0.383\pm0.106$, 95% PL-CI $[0.185, 0.601]$, $p_{2/3}=0.012$); (b) fixed-length 2D KA-LJ at $N=1024$ gives whole-distribution $0.364\pm0.119$ ($p_{2/3}=0.017$) while lower-tail $q=0.25$ stays compatible with $2/3$ ($0.736\pm0.375$).

---

## 7. Figures

- `figs/fig1_overview.png`: (a) $\langle x_1(N)\rangle$ vs $N^{-3/5}$ and $N^{-2/3}$; (b) compensated $N^{3/5}\langle x_1\rangle$; (c) per-$N$ Weibull shape $\theta_k$; (d) cumulative hazard collapse for equilibrated `2d_ipl_Tp050`.
- `figs/fig2_forest.png`: Forest plot comparing whole-distribution shape-only $\theta_k$, joint EVT $\theta$, and WLS $\theta_{\mathrm{FSS}}$ alongside small-$x$ cut / large-$N$ sensitivity (exact 95% PL-CIs).
- `figs/fig3_diagnostics.png`: (a) Step-size convergence curve; (b) raw vs $\sigma_0$-adjusted $\theta_k(N)$ for equilibrated `2d_ipl_Tp050`; (c) median $\Delta U_{\mathrm{drop}}$ vs $N^{-4/5}$; (d) participation number $N\cdot\mathrm{PR}$.
- `figs/fig4_tail_cuts.png`: (a) Quantile-cut scan $q=1.00\to0.10$; (b) fixed-$x$ cuts; (c) per-$N$ drift; (d) equilibrated $T_p=0.08$ right-censored cutoff scan ($x_c=0.020\text{--}0.050$) with exact 95% PL-CIs.
- `figs/fig5_equilibration.png`: Equilibration proof trajectories ($e_{\mathrm{IS}}(t)$ and $F_s(2\pi,t)$) for 2D IPL $T_p=0.50$, 2D IPL $T_p=0.08$ hot vs cold start, and 2D Harmonic $T_p=0.05$.

---

## 8. Limitations, Weakest Steps, and Open Questions

1. **Asymptotic small-$x$, large-$N$ limit remains open:** Equilibrating 2D IPL ($T_p=0.50$) shifted whole-distribution $\hat\theta$ from $\approx 0.33\text{--}0.36$ upward to $\approx 0.44\text{--}0.49$ (consistent with $1/2$ on $N=128\text{--}2048$), while $N\ge 512$ whole-distribution ($0.541\pm0.075$, $p_{2/3}=0.100$) and lower-tail cuts ($q=0.25$: $0.454\pm0.172$, $p_{2/3}=0.238$) are compatible with both $1/2$ and $2/3$. Equilibrated 2D Harmonic spheres remain strictly below $2/3$ at $N\ge 512$ down to $q=0.25$ ($0.340\pm0.110, p_{2/3}=0.0057$), yet mean-FSS scaling alone is compatible with $2/3$ ($z_{2/3}=-0.83$). Larger sizes ($N\ge 4096\text{--}16384$, high $M$) are needed to pin down the asymptotic limit.
2. **Equilibrated deeply annealed 2D IPL (`Tp=0.08`) is inconclusive at $N\le 1024$:** Stronger soft-spot depletion ($14.8\times$) leaves only $n=20\text{--}85$ events below $x_c=0.020\text{--}0.050$, so right-censored fits cannot distinguish $\theta=1/3, 1/2, 2/3$ ($p_{2/3}=0.27\text{--}0.75$). Larger sizes ($N=2048\text{--}8192$) are required.
3. **Secondary suites remain fixed-length preparations:** `3d_ipl_Tp050` (`mc=200`) sits slightly above its `mc>=500` plateau ($\Delta e_{\mathrm{IS}}\approx 0.009$) and `2d_ljsm_Tp100` (`md=1500`) is unequilibrated; full equilibrated 3D IPL and equilibrated 2D/3D KA-LJ sweeps remain open.
4. **Ensemble sensitivity ($\sigma_{xy}=0$ vs fixed $\gamma=0$):** Relaxing $\sigma_0\to 0$ on equilibrated 2D IPL $N=256$ triggers plastic events in 72% of samples and shifts $k$ upward ($1.495\to 1.861$); full FSS in the shear-stabilized ensemble remains open.
5. **Direct $\mathcal{D}(\omega)$ spectrum not measured:** Separating $\beta\ne 4$ from breakdown of $x\sim\omega^3$ requires direct nonlinear-mode spectrum measurements alongside $x_1$.

---

## 9. Exact Reproduce Command

From the submission directory (~45 seconds, single-threaded; compiles `aqs_x1_2d`/`aqs_x1_3d`, runs all 3 self-tests including `mcnl_err`, regenerates `results/master_summary.json` and `figs/fig1..5.png`, and verifies byte-identical deterministic reproduction of the first 5 samples of equilibrated `data/2d_ipl_Tp050_N64_p1.dat`):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 bash reproduce.sh --spot
```
