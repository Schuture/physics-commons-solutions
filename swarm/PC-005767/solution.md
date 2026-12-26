# Nonlinear Langmuir-Wave Saturation in Ultra-Dilute Blazar Pair Beams (PC-005767)

**Candidate verdict:** `partial` (rigorously converged dual-method solution of the coupled NLD + MI saturation problem in the 2D wave-kinetic equation at realistic void parameters and in rescaled first-principles 1D/2D kinetic-Zakharov PDE simulations; conservatively `partial` rather than `result` because direct kinetic-Zakharov PDEs sit at rescaled strong-drive/high-$u_e/c$ parameters rather than $n_b/n_e = 3\times 10^{-15}$, and quasilinear beam broadening is modeled by a 1-angle surrogate rather than full 2D $(k_\perp, \theta^R)$ diffusion).

---

## 1. Exact Scope, Key Finding, and Closest Prior Work

For the benchmark blazar-induced pair beam at $50\,\mathrm{Mpc}$ (Vafin et al. 2019, `arXiv:1901.09640`: $n_e = 10^{-7}\,\mathrm{cm}^{-3}$, $n_b = 3\times 10^{-22}\,\mathrm{cm}^{-3}$, $\langle\gamma_b\rangle = 4\times 10^6$, $U_b = \langle\gamma_b\rangle n_b m_e c^2 = 9.825\times 10^{-22}\,\mathrm{erg\,cm}^{-3}$, $T_i = T_e = 1.0\,\mathrm{eV}$, $u_e/c = 1.40\times 10^{-3}$, $\omega_{pe} = 17.84\,\mathrm{s}^{-1}$, $\omega_{i0} = 1.68\times 10^{-7}\,\mathrm{s}^{-1}$, $\tau_{\rm IC} = 10^{20}/\gamma_b = 2.5\times 10^{13}\,\mathrm{s}$), we solve the **simultaneous nonlinear Landau damping (NLD) + modulational instability (MI)** evolution using two complementary self-contained solvers:

1. **11-decade log-grid 2D wave-kinetic equation (WKE)** (`wke_blazar.py`), spanning $k_\perp c/\omega_{pe} \in [10^{-8}, k_{\max}]$, with exact machine-precision skew-symmetric NLD kernels, linear Landau damping, collisional damping, a plasmon-number-conserving spectral MI cascade operator (comparing subsonic vs. supersonic thresholds and smooth Gaussian shell-local vs. global low-$k$ vs. condensate-only trigger geometries), and an optional 1-angle quasilinear (QL) angular-broadening surrogate.
2. **First-principles 1D and 2D kinetic-Zakharov FFT split-step PDE solver** (`kinetic_zakharov.py` + `ion_response.py`), retaining the full thermal-ion linear density susceptibility $R(\zeta_i)$ at physical proton-to-electron mass ratio $\mu = m_p/m_e = 1836.15267$ and $T_i/T_e = 1$, so **both** NLD off thermal ions and ponderomotive MI / caviton collapse emerge simultaneously without any phenomenological transfer operator.

### Headline Quantitative Results
- **Exact thermal-ion shielding in NLD alone (`NLD_only`, no MI):** Retaining the exact kinetic-ion shielding denominator $|\tau_T + 1 + \zeta_i Z(\zeta_i)|^2$ (with $W_E$ vs. $W_{\rm tot} = 2 W_E$ convention noted in §2.1) instead of Vafin et al. (2019)'s constant-denominator Eq. (6) lowers the NLD-only saturation level at $T_e=1\,\mathrm{eV}$ from $W_{\max}/U_b = 1.18\times 10^{-2}$ to $5.68\times 10^{-3}$ (no collisions) and $W_{\rm sat}/U_b = 4.55\times 10^{-4}$ to $2.18\times 10^{-4}$ (with collisions), lengthening $\tau_{\rm rel}$ by $2.0\times\text{–}7.0\times$ across Cases 1–3 (`3.15e16`, `2.50e14`, `4.24e13` s — shifting even $T_e = 8\,\mathrm{eV}$ above $\tau_{\rm IC} = 2.5\times 10^{13}\,\mathrm{s}$).
- **Sharp subsonic vs. supersonic MI threshold dichotomy (benchmark void):**
  - **Supersonic / strong-turbulence MI threshold** ($W/(n_e T_e) > \max[C_{\rm thr}(k\lambda_D)^2,\, m_e/m_p]$, where $(m_e/m_p)(n_e T_e/U_b) = 0.089$ at $T_e=1\,\mathrm{eV}$): **never triggers** at $n_b \le 10^{-21}\,\mathrm{cm}^{-3}$ across all $T_e \in [0.3, 8]\,\mathrm{eV}$ (briefly triggers only in 4/30 phase-diagram corners at $n_b \ge 3\times 10^{-21}\,\mathrm{cm}^{-3}$), leaving benchmark $W_{\rm sat}/U_b = 2.19\times 10^{-4}$ and $\tau_{\rm rel}/\tau_{\rm IC} = 23.8$ (essentially identical to NLD-only).
  - **Subsonic Zakharov MI threshold** ($W/(n_e T_e) > C_{\rm thr}(k\lambda_D)^2$, $C_{\rm thr} = \frac{3}{2}(1+T_i/T_e) = 3$ for $T_i=T_e$, which kinetic dispersion theory confirms is **unchanged** by $T_i=T_e$ ion Landau damping with $\gamma_{\rm MI}/\gamma_{\rm fl} = 0.819\text{–}0.995$): **always triggers** on the NLD-shifted low-$k$ condensate. Using the smooth Gaussian shell-local cascade (`polish_results.json`, $N=360$, $\mathrm{tol}=5\times 10^{-3}$), the system settles into a steady attractor (`mi_on_frac = 0.990`, energy balance error $+7.24\times 10^{-4}$) with a flat condensate $w_j/U_b \simeq 5.9\times 10^{-8}$ over $k_\perp c/\omega_{pe} \in [10^{-6}, 10^{-3}]$, total wave energy
    $$W_{\rm sat}/U_b = 1.184\times 10^{-4} \quad (W_{\rm cond}/U_b = 1.105\times 10^{-4},\; W_{\rm res}/U_b = 7.65\times 10^{-6},\; W_{\rm sat}/(n_e T_e) = 7.26\times 10^{-7}),$$
    and relaxation time $\tau_{\rm rel} = 1.96\times 10^{11}\,\mathrm{s} = 7.82\times 10^{-3}\,\tau_{\rm IC}$ ($3000\times$ shorter than exact-kinetic NLD+coll $\tau_{\rm rel}/\tau_{\rm IC} = 23.3$; collisions become irrelevant, shifting $W_{\rm sat}$ and $\tau_{\rm rel}$ by $<0.1\%$).
  - Global low-$k$ MI (`total_lowk`, smooth spectrum with no edge ringing) agrees closely: $W_{\rm sat}/U_b = 1.074\times 10^{-4}$, $W_{\rm cond}/U_b = 9.56\times 10^{-5}$, $W_{\rm res}/U_b = 1.15\times 10^{-5}$, $\tau_{\rm rel}/\tau_{\rm IC} = 5.13\times 10^{-3}$.
  - Across $T_e = 10^4\,\mathrm{K}$ ($0.8617\,\mathrm{eV}$): $W_{\rm sat}/U_b = 9.87\times 10^{-5}$, $\tau_{\rm rel}/\tau_{\rm IC} = 1.01\times 10^{-2}$. At $4\times$ weaker growth matching the Alawashra & Pohl (2024) peak: $W_{\rm sat}/U_b = 9.27\times 10^{-5}$, $\tau_{\rm rel}/\tau_{\rm IC} = 0.100$. Across the 18-run MI-parameter sensitivity cube ($C_{\rm rate}\in[0.2,3.0]$, $k_*\lambda_D\in[0.18,0.35]$, $C_{\rm thr}\in[1,3]$, boxcar shell): $W_{\rm sat}/U_b \in [1.15, 1.49]\times 10^{-4}$ and $\tau_{\rm rel}/\tau_{\rm IC} \in [1.77, 5.23]\times 10^{-3}$.
  - Across the 30-point $(n_b, T_e)$ void phase diagram ($n_b \in [3\times 10^{-23}, 10^{-20}]\,\mathrm{cm}^{-3}$, $T_e \in [0.3, 8]\,\mathrm{eV}$, boxcar shell), subsonic NLD+MI yields $W_{\rm sat}/U_b \in [1.89\times 10^{-5}, 3.42\times 10^{-4}]$ and $\tau_{\rm rel}/\tau_{\rm IC} \in [3.1\times 10^{-5}, 0.274] < 1$ everywhere.
- **First-principles 1D/2D kinetic-Zakharov PDE cross-check (rescaled regime):** At $u_e/c \in [0.00625, 0.05]$ and $\gamma_0/\omega_{pe} \in [2.5\times 10^{-5}, 4\times 10^{-4}]$, both NLD and MI act simultaneously from first principles:
  - Early-nonlinear 1D drive scan ($u_e/c=0.025$, $t_{\rm end}$ reaching time-averaged $W_{\rm sat}/(n_e T_e) \in [8.6\times 10^{-5}, 7.8\times 10^{-3}]$, vs. final $W_{\rm end}$ up to $2.17\times 10^{-2}$, i.e., $39.8\,m_e/m_p$) passes continuously from subsonic ($W_{\rm sat}/(m_e/m_p)=0.16$, $W_{\rm cond}/(3 k_{\rm eff}^2)=0.03$) to supersonic ($W_{\rm sat}/(m_e/m_p)=14.4$, $W_{\rm cond}/(3 k_{\rm eff}^2)=3.50$).
  - Longer 1D KZ runs ($\gamma_0/\omega_{pe}=1.5\times 10^{-4}$, $W_0=10^{-5}$, $t_{\rm end}=2.6\times 10^5/\omega_{pe}$) enter a **quasi-saturated / slowly evolving supersonic strong-turbulence regime** at $W_{\rm sat}/(n_e T_e) = 7.04\times 10^{-3}\text{–}1.02\times 10^{-2}$ ($12.9\text{–}18.7\,m_e/m_p$, `late_log_slope = +1.099` for $u_e/c=0.05$, `+0.635` for $0.025$, `+0.187` for $0.0125$; only `fluid` `-0.068` reaches a flat plateau), with $52.6\%\text{–}70.8\%$ of injected beam energy directly dissipated by electron linear Landau damping (plasmon balance $1.2\times 10^{-5}\text{–}2.3\times 10^{-5}$ for $N\ge 2048$).
  - 2D KZ (`128×128`, $t_{\rm end}=5\times 10^4/\omega_{pe}$) reaches post-collapse strong turbulence with caviton peaks $\max|E|^2 = 0.500$, density cavities $\min(\delta n/n_e) = -0.243$, $W_{\rm sat}/(n_e T_e) = 3.33\times 10^{-3}$, and $31.5\%$ Landau burnout (`fluid`: $2.70\times 10^{-3}$, $\max|E|^2=0.408$, $-0.227$, $24.2\%$).

### Closest Prior Results (All Primary Sources Opened)
- **Vafin, Deka, Pohl & Bohdan (2019)**, `arXiv:1901.09640` (<https://arxiv.org/html/1901.09640>, PDF pp. 5–7): 2D NLD + collisional WKE (no MI); Tables 1–2 give $\tau_{\rm rel} = 7\times 10^{15}, 7\times 10^{13}, 1.6\times 10^{13}\,\mathrm{s}$ (no collisions, $T_e=1,5,8\,\mathrm{eV}$) and $2.7\times 10^{14}, 2.2\times 10^{14}, 8.3\times 10^{13}\,\mathrm{s}$ (with collisions, $T_e=1,0.8,0.3\,\mathrm{eV}$). Explicitly omits MI.
- **Vafin, Rafighi & Pohl (2018)**, *ApJ* 857, 43, `arXiv:1803.02990` (<https://arxiv.org/html/1803.02990>): gives supersonic MI threshold Eq. (34)/(42) and growth rate Eq. (35), with simplified decay NLD (not spectral).
- **Chang, Broderick, Pfrommer, Puchwein, Lamberts & Shalaby (2014)**, *ApJ* 797, 110, `arXiv:1410.3797` (<https://arxiv.org/html/1410.3797>): NLD-only WKE; cites subsonic MI threshold $W/(n_e k_B T_e) \gg 3(k\lambda_D)^2$ (Eq. 20) without modeling MI.
- **Alawashra & Pohl (2024)**, `arXiv:2402.03127` (<https://arxiv.org/html/2402.03127>, PDF pp. 6–8): 2D $(k_\perp, \theta^R)$ quasilinear angular broadening without NLD or MI; finds $W_{\rm tot}/U_b < 10^{-3}$ at $n_b=3\times 10^{-22}\,\mathrm{cm}^{-3}$ (exceeding MI threshold for $n_b > 10^{-21}\,\mathrm{cm}^{-3}$).
- **Alawashra et al. (2025)**, `arXiv:2507.02423` (<https://arxiv.org/html/2507.02423>): linear Landau damping by MeV cosmic-ray electrons (no NLD/MI).
- **Alawashra & Pohl (2026)**, *Front. Astron. Space Sci.* 13:1809225 (<https://www.frontiersin.org/journals/astronomy-and-space-sciences/articles/10.3389/fspas.2026.1809225/full>) and **Alves Batista & Saveliev (2026)**, `arXiv:2608.01166` (<https://arxiv.org/html/2608.01166>): confirm simultaneous NLD + MI evolution remains open.

*(Classical equations cited inside those opened papers — Breizman, Ryutov & Chebotaev 1972 in `1901.09640`, Galeev et al. 1975 / Papadopoulos 1975 in `1803.02990` and `fspas.2026.1809225` — were not separately reopened.)*

---

## 2. Mathematical Formulation

### 2.1 Log-Grid 2D Wave-Kinetic Equation (`wke_blazar.py`)
In the $k_\parallel c/\omega_{pe} \simeq 1$ plane (`1901.09640` §2.3), with dimensionless bins $\tilde{k}_j = k_{\perp,j} c/\omega_{pe}$ and dimensionless electric-field energy $w_j = 2\pi W(\tilde{k}_j)\tilde{k}_j \Delta\tilde{k}_j / U_b$ ($\sum_j w_j = W_{\rm tot}/U_b$):
$$\frac{\mathrm{d}w_i}{\mathrm{d}t} = 2\big[\omega_i(\tilde{k}_i, t) + \omega_{LL}(\tilde{k}_i) + \omega_c + \omega_{NL}(\tilde{k}_i)\big] w_i + \left.\frac{\mathrm{d}w_i}{\mathrm{d}t}\right|_{\rm MI},$$
where:
- **Linear growth (`1901.09640` Eq. 11):** $\omega_i(\tilde{k}) = 5.6\times 10^{-6}(n_{b20}/\sqrt{n_{e7}})\,\theta(\tilde{k}-1)/(1+\tilde{k}^{1.7})\,\mathrm{s}^{-1}$, cross-checked against direct numerical evaluation of **Alawashra & Pohl (2024) Eqs. (5)–(6), (B1)** (yielding $\langle\gamma_b\rangle = 5.060\times 10^6$ and $\omega_i^{\rm A24}/\omega_i^{\rm V19} = 0.80\text{–}0.84$ baseline with three coarse-`thR_grid` peak-hit aliasing spikes of `1.290, 1.291, 1.326` at $\tilde{k}=0.0017, 0.0151, 0.2272$ for $\tilde{k}\le 0.7$, and `0.472–0.650` for $\tilde{k}=3.4\text{–}17.4$, `0.273` at $\tilde{k}=30$).
- **Linear Landau & collisional damping (`1901.09640` Eqs. 5, 7):** $\omega_{LL}(\tilde{k}) = -\omega_{pe}\sqrt{\pi/8}\,x^3 e^{-x^2/2}$ with $x = c/(\tilde{k} u_e)$; $\omega_c = -1.45\times 10^{-6} n_e \lambda T_{e,\mathrm{eV}}^{-3/2}\,\mathrm{s}^{-1}$ with $\lambda = 23.5 - \ln(n_e^{1/2}T_e^{-5/4}) - [10^{-5}+(\ln T_e - 2)^2/16]^{1/2}$.
- **NLD kernels ($\omega_{NL,i} = \sum_j K_{ij} w_j$, strictly skew-symmetric $K_{ji}=-K_{ij}$):**
  1. `vafin_appB`: `1901.09640` Eq. (13) + App. B Eq. (B3), prefactor $C_{NL}^{\rm V19} = \frac{3\sqrt{2\pi}}{128 n_e m_e u_i}\frac{\omega_{pe}}{c} U_b$, $a = \frac{9}{8}(u_e^2/cu_i)^2$.
  2. `vafin_exact_phi`: exact 2D azimuthal integral of Eq. (13) using midpoint rule ($N_\phi = 48$ or $96$).
  3. `exact_kinetic`: retains the exact thermal-ion response $\mathrm{Im}\,R(\zeta_i) = \mathrm{Im}\!\left[\frac{1+\zeta_i Z(\zeta_i)}{\tau_T + 1 + \zeta_i Z(\zeta_i)}\right]$ (matching `kinetic_zakharov.py` to $<0.1\%$ in the linear beat limit):
     $$K_{ij}^{\rm kin} = \frac{\omega_{pe} U_b}{2 n_e T_e}\,\mathrm{sgn}(\tilde{k}_j-\tilde{k}_i)\,\left\langle\cos^2\phi\,\mathrm{Im}\,R\!\left(\sqrt{a}\frac{\tilde{k}_{\max}(1-r^2)}{\sqrt{1+r^2-2r\cos\phi}}\right)\right\rangle_{\phi\in[0,\pi]},$$
     where $r = \tilde{k}_{\min}/\tilde{k}_{\max}$. Note that `vafin_appB` replaces $|\tau_T + 1 + \zeta_i Z(\zeta_i)|^2$ (which drops from $4.0$ at $\zeta_i=0$ to $0.59$ at $\zeta_i=1.5$) by a constant ($8$, corresponding to the $1/64$ vs. $1/32$ factor between $W_{\rm tot}=2W_E$ and $W_E$, so `exact_kinetic`/`vafin_exact_phi` $= 2.000$ at $\zeta_i=0$ and $13.56$ at $\zeta_i=1.5$).
- **Exact kinetic MI growth rate & gap-free operator-split cascade:**
  For purely growing modes ($\Omega = i\gamma$), the kinetic Zakharov dispersion relation is
  $$\gamma^2 + \tfrac{9}{4}q^4 = \tfrac{3}{2}q^2 \mathcal{W}\,R\!\left(\frac{i\gamma}{\sqrt{2}\,q\,v_{ti}}\right), \qquad \mathcal{W} = \frac{W}{n_e T_e},$$
  where $q$ is in $\lambda_D^{-1}$ and $\gamma$ in $\omega_{pe}$. Because $R(iy)$ is strictly real, positive, and equals $1/(1+\tau_T) = 1/2$ at $y=0$, the **subsonic MI threshold** $\mathcal{W}_{\rm thr} = \frac{3}{2}(1+\tau_T)(k\lambda_D)^2 = 3(k\lambda_D)^2$ is exact even for $T_i=T_e$ (ion Landau damping reduces $\gamma_{\rm MI}$ only modestly: $\gamma_{\rm kin}/\gamma_{\rm fl} = 0.995$ at $\mathcal{W}=10^{-7}$, $0.896$ at $7.4\times 10^{-5}$, $0.819$ at $10^{-3}$, $0.867$ at $3\times 10^{-2}$). We split linear damping (`apply_damp_split`, exact exponential) and MI (`apply_mi_split`, positivity-preserving and plasmon-conserving, transferring excess energy from modes strictly below $k_{\rm split}\lambda_D = \max(0.75 k_*\lambda_D,\, k_{\rm LL,cut}u_e/c)$ to a log-normal target band at $k \ge k_{\rm split}$ centered at $\max(k_*, 1.25 k_{\rm split})$ so no undamped spectral gap exists). Three trigger modes are compared:
  - `shell` (primary): local band energy $W_{\rm band}(k_i) = \sum_j G_{ij} w_j / (n_e T_e)$ with smooth Gaussian kernel $G_{ij} = \exp[-\frac{1}{2}(\ln(\tilde{k}_i/\tilde{k}_j)/0.40)^2]$ (eliminates boxcar odd–even comb spikes). Note: `wke_results.json` D4/D6 used boxcar $|\ln(\tilde{k}_i/\tilde{k}_j)|\le 0.5$; `polish_results.json` refreshes the headline ablations and convergence with smooth Gaussian.
  - `total_lowk`: global $\mathcal{W}_{\rm lowk}$ vs. $C_{\rm thr}(k_{\rm eff}\lambda_D)^2$ using rms $k_{\rm eff}$ below $k_{\rm split}$.
  - `condensate`: triggers on $\tilde{k}<1$ only (artificially exempts resonant $\tilde{k}\ge 1$ modes from MI; shown strictly as a diagnostic ablation).
- **1-angle QL surrogate (`with_ql`):** $\omega_i = \omega_{i,\rm base}/y_\theta$ with $y_\theta = \Delta\theta^2/\Delta\theta_0^2$ and $\dot{y}_\theta = 4\sum_j q_j w_j$ scaled from `2402.03127` Eq. (14). This global surrogate omits the narrow $\theta^R$-localized peak (see §5).
- **Beam relaxation time (`1901.09640` Eqs. 16–19):** $P(t)/U_b = 4\sum_j \omega_i(\tilde{k}_j,t) w_j$ (factor 2 for wave equipartition), accumulated continuously every step; $\tau_{\rm rel} = 0.5 / \langle P/U_b\rangle_{t\ge 0.4\,t_{\rm end}}$.

### 2.2 Kinetic-Zakharov FFT Split-Step PDE (`kinetic_zakharov.py` + `ion_response.py`)
In dimensionless units $\tau = \omega_{pe} t$, $\boldsymbol{\xi} = \mathbf{x}/\lambda_D$, $|E|^2 = W_{\rm elec}/(n_e T_e)$, $N = \delta n/n_e$, $\mu = m_p/m_e = 1836.15267$, $\tau_T = T_i/T_e = 1$:
$$i\partial_\tau E + \tfrac{3}{2}\nabla^2 E - \tfrac{1}{2} N E = i\hat{\Gamma} E, \qquad N_{\mathbf{q},\Omega} = -R\!\left(\frac{\Omega}{\sqrt{2}|\mathbf{q}| v_{ti}}\right)(|E|^2)_{\mathbf{q},\Omega}.$$
We represent $R(z)$ by an 8-pole ($K=4$ conjugate pairs) strictly passive ($\max\mathrm{Im}\,p_m = -0.451 < 0$) symmetric ($R(-z)=R(z)^*$) rational expansion enforcing exact $R(0)=0.5$, zero $1/z$ tail, and exact high-frequency fluid limit $z^2 R(z)\to -0.5$. Time stepping uses symmetric Strang splitting with exact unitary phase rotation, exact exponential integrating factors on every pole (unconditionally stable for arbitrary $|q|v_{ti}\Delta\tau$), $2/3$-rule dealiasing, and per-step tracking of injected beam energy, Landau damping, and plasmon closure.

---

## 3. Unit Tests, Limiting Cases, and Published Benchmarks

### 3.1 Verification Suite (`data/unit_tests.json`)
| Test | Metric | Value | Reference |
|---|---|---:|---|
| 8-pole passive fit of $R(z)$ ($\tau_T=1$) | $\max|R_{\rm fit}-R_{\rm exact}|$ on $[0,200]$ | `2.962e-3` | `wofz` exact |
| 8-pole fit on imaginary MI axis | $\max|R_{\rm fit}(iy)-R_{\rm exact}(iy)|$ | `1.013e-4` | `wofz` exact |
| Static & fluid asymptotics | $R(0)$ / $c_1$ / $c_2$ | `0.500003` / `-7.52e-7` / `-0.500002` | `0.5` / `0` / `-0.5` |
| KZ 1D plasmon conservation ($\Gamma=0$, no dealias) | $|\Delta\mathcal{N}|/\mathcal{N}$ | `5.471e-13` | `0` |
| KZ 1D linear kinetic MI ($W_0=10^{-2}, q=0.03$) | rel. err. (`9.502e-4` vs `9.513e-4`) | `1.133e-3` | exact root |
| KZ 1D linear fluid MI ($W_0=10^{-2}, q=0.03$) | rel. err. (`1.0971e-3` vs `1.0978e-3`) | `6.404e-4` | exact quartic |
| KZ 1D 2-wave NLD ($k_1=0.02, k_2=0.01, W_2=10^{-6}, \zeta_i=1.3635$) | rel. err. (`-5.321e-7` vs `-5.609e-7`) | `5.133e-2` | weak-turb. exact |
| WKE skew-symmetric NLD conservation | `vafin_appB` / `exact_phi` / `exact_kinetic` | `4.00e-17` / `0.00` / `5.59e-17` | `0` |

*(The 5.1% offset in the 2-wave NLD test reflects weak finite-amplitude coupling to the adjacent sideband $2k_2-k_1=0$ at $W_2=10^{-6}$.)*

### 3.2 Benchmark vs. Vafin et al. (2019) Tables 1–2 (`data/wke_results.json`)
| Case | $T_e$ [eV] | Coll. | Ref. $\tau_{\rm rel}$ [s] | `vafin_appB` $\tau_{\rm rel}$ [s] | `exact_phi` $\tau_{\rm rel}$ [s] | `exact_kinetic` $\tau_{\rm rel}$ [s] | `exact_kin` $W_{\max}/U_b$ |
|---|---:|:---:|---:|---:|---:|---:|---:|
| 1 | 1.0 | No | `7.00e15` | `4.473e15` | `5.612e15` | `3.149e16` | `5.682e-3` |
| 2 | 5.0 | No | `7.00e13` | `4.142e13` | `4.526e13` | `2.500e14` | `1.302e-2` |
| 3 | 8.0 | No | `1.60e13` | `1.032e13` | `1.214e13` | `4.238e13` | `1.599e-2` |
| 4 | 1.0 | Yes | `2.70e14` | `2.087e14` | `2.038e14` | `4.133e14` | `5.653e-3` |
| 5 | 0.8 | Yes | `2.20e14` | `1.246e14` | `1.212e14` | `2.439e14` | `4.797e-3` |
| 6 | 0.3 | Yes | `8.30e13` | `4.082e13` | `4.087e13` | `8.192e13` | `3.166e-3` |

All 6 `vafin_appB` and `exact_phi` cases match Vafin et al. (2019) within $1.2\text{–}2.0\times$ across 3 orders of magnitude, with Case 1 peak energy $W_{\max}/U_b = 1.184\times 10^{-2}$ (matching `1901.09640` Fig. 6's $\sim 10^{-2}$), and global energy balance errors $2.3\text{–}6.7\times 10^{-3}$. Exact kinetic ion shielding lowers $W_{\max}$ by $\sim 2.1\times$ and lengthens $\tau_{\rm rel}$ by $2.0\text{–}7.0\times$.

---

## 4. Main Results and Ablations

### 4.1 4-Way WKE Ablations at Benchmark Void Parameters ($n_e=10^{-7}\,\mathrm{cm}^{-3}$, $n_b=3\times 10^{-22}\,\mathrm{cm}^{-3}$, $\langle\gamma_b\rangle=4\times 10^6$)
| Model (source JSON) | $T_e$ [eV] | Coll. | $W_{\rm sat}/U_b$ | $W_{\rm cond}/U_b$ | $W_{\rm res}/U_b$ | $\tau_{\rm rel}/\tau_{\rm IC}$ | MI frac | $\Delta\theta/\Delta\theta_0$ | Energy bal. |
|---|---:|:---:|---:|---:|---:|---:|---:|---:|---:|
| `NLD_only_vafin_coll` (`wke`) | 1.0 | Y | `4.550e-4` | `4.55e-4` | `3.96e-8` | `1.17e+1` | 0.00 | 1.00 | `-3.9e-3` |
| `NLD_only_kin_nocoll` (`wke`) | 1.0 | N | `5.699e-3` | `5.70e-3` | `1.37e-21` | `1.27e+3` | 0.00 | 1.00 | `-6.7e-3` |
| `NLD_only_kin_coll` (`wke`) | 1.0 | Y | `2.181e-4` | `2.18e-4` | `3.40e-8` | `2.33e+1` | 0.00 | 1.00 | `-5.8e-3` |
| `QL_only_coll` (`wke`, 1-angle) | 1.0 | Y | `9.626e-1` | `1.03e-24` | `7.57e-1` | `1.25e-2` | 0.00 | 472.8 | `+5.6e-4` |
| `MI_sub_only_tot_coll` (`wke`) | 1.0 | Y | `3.553e-3` | `1.03e-24` | `9.73e-4` | `1.69e-5` | 0.99 | 1.00 | `+2.2e-1` |
| `MI_sub_only_shell_coll` (`wke`) | 1.0 | Y | `4.113e-1` | `1.03e-24` | `3.98e-1` | `3.47e-6` | 0.99 | 1.00 | `+5.3e-2` |
| `NLD+MI_sup_coll` (`wke`) | 1.0 | Y | `2.190e-4` | `2.19e-4` | `3.38e-8` | `2.38e+1` | 0.00 | 1.00 | `-5.8e-3` |
| `NLD+MI_sub_cond_coll` (`wke`, diag.) | 1.0 | Y | `5.263e-3` | `1.11e-4` | `4.93e-3` | `1.21e-5` | 0.84 | 1.00 | `+2.6e-2` |
| `NLD+MI_sub_tot_coll` (`wke`) | 1.0 | Y | `1.074e-4` | `9.56e-5` | `1.15e-5` | `5.13e-3` | 1.00 | 1.00 | `+5.5e-5` |
| `NLD+MI_sub_tot+QL` (`wke`) | 1.0 | Y | `9.328e-5` | `8.44e-5` | `9.10e-6` | `7.81e-3` | 1.00 | 1.1 | `+5.1e-5` |
| **`NLD+MI_sub_shell_coll` (`polish`, primary)** | 1.0 | Y | **`1.184e-4`** | **`1.105e-4`** | **`7.646e-6`** | **`7.824e-3`** | 0.990 | 1.000 | `+7.24e-4` |
| `NLD+MI_sub_shell_C1` (`polish`) | 1.0 | Y | `1.406e-4` | `1.172e-4` | `2.239e-5` | `2.671e-3` | 0.990 | 1.000 | `+8.47e-4` |
| `NLD+MI_sub_shell_nocoll` (`polish`) | 1.0 | N | `1.184e-4` | `1.105e-4` | `7.640e-6` | `7.830e-3` | 0.990 | 1.000 | `+7.25e-4` |
| `NLD+MI_sub_shell_vafin` (`polish`) | 1.0 | Y | `3.453e-4` | `2.953e-4` | `4.943e-5` | `1.210e-3` | 0.990 | 1.000 | `+1.27e-3` |
| `NLD+MI_sub_shell+QL` (`polish`) | 1.0 | Y | `1.149e-4` | `1.072e-4` | `7.586e-6` | `8.131e-3` | 0.990 | 1.021 | `+7.12e-4` |
| `NLD+MI_sub_shell_1e4K` (`polish`) | 0.862 | Y | `9.867e-5` | `9.211e-5` | `6.242e-6` | `1.008e-2` | 0.990 | 1.000 | `+7.32e-4` |
| `NLD+MI_sub_shell_w4x` (`polish`, $n_b/4$) | 0.862 | Y | `9.267e-5` | `9.015e-5` | `2.570e-6` | `1.001e-1` | 0.990 | 1.000 | `+9.85e-4` |

*(Boxcar-shell `NLD+MI_sub_shell_coll` in `wke_results.json` gives $W_{\rm sat}/U_b = 1.234\times 10^{-4}$, $\tau_{\rm rel}/\tau_{\rm IC} = 4.31\times 10^{-3}$, within 4% in $W_{\rm sat}$ and $1.8\times$ in $\tau_{\rm rel}$ of the smooth Gaussian shell. Note `MI_sub_only_shell_coll` reaches $W_{\rm sat}=0.411$ because high-$\tilde{k}$ resonant modes up to $\tilde{k}\sim 50$ face a $\tilde{k}^2$-larger local MI threshold without NLD to drain them; `MI_sub_only_tot_coll` caps $W_{\rm res}$ at $9.73\times 10^{-4}$, matching the analytical $3(u_e/c)^2 n_e T_e/U_b = 9.57\times 10^{-4}$. Both `MI_sub_only_tot_coll` (`bal=+0.222`) and `MI_sub_only_shell_coll` (`bal=+0.053`) show larger energy-balance errors from unbounded resonant-mode pile-up / positivity-floor interaction in the absence of NLD drain.)*

### 4.2 MI-Operator Sensitivity Bracket & $(n_b, T_e)$ Phase Diagram (`data/wke_results.json`)
- **18-run sensitivity cube** ($C_{\rm rate}\in\{0.2,1.0,3.0\}$, $k_*\lambda_D\in\{0.18,0.25,0.35\}$, $C_{\rm thr}\in\{1.0,3.0\}$, boxcar shell, $T_e=1\,\mathrm{eV}$): $W_{\rm sat}/U_b \in [1.149, 1.486]\times 10^{-4}$ ($\pm 13\%$) and $\tau_{\rm rel}/\tau_{\rm IC} \in [1.771, 5.233]\times 10^{-3}$ (energy balance $1.4\text{–}6.0\times 10^{-4}$). Stronger NLD (`exact_kinetic` vs. `vafin_appB`) lowers $W_{\rm sat}$ and *lengthens* $\tau_{\rm rel}$ (`7.82e-3` vs `1.21e-3`) because stronger condensate-to-resonant scattering keeps $W_{\rm res}$ smaller.
- **30-point phase diagram** ($T_e\in\{0.3,0.8617,1,5,8\}\,\mathrm{eV}$, $n_b\in[3\times 10^{-23},10^{-20}]\,\mathrm{cm}^{-3}$, boxcar shell, see `fig_phase_diagram.png`):
  - `NLD+MI_sub_sh`: $W_{\rm sat}/U_b \in [1.89\times 10^{-5}, 3.42\times 10^{-4}]$, $\tau_{\rm rel}/\tau_{\rm IC} \in [3.10\times 10^{-5}, 0.274]$ (`mi_on_frac = 0.95–0.99`, 30/30 points $<1$). By contrast, global `NLD+MI_sub_tot` has **4/30** low-$n_b$/high-$T_e$ points with $\tau_{\rm rel}/\tau_{\rm IC} > 1$: `(0.8617, 1e-21): 20.83`, `(5.0, 3e-23): 1.23`, `(8.0, 1e-22): 3.56`, and `(8.0, 3e-22): 1.13`.
  - `NLD+MI_sup`: triggers MI only in 4/30 dense cold corners (`(0.3, 3e-21)`, `(0.3, 1e-20)`, `(0.8617, 1e-20)`, `(1.0, 1e-20)`) with tiny duty cycle `mi_on_frac = 3.8e-6–8.4e-5`; otherwise matches `NLD_only`.

### 4.3 First-Principles 1D & 2D Kinetic-Zakharov PDEs (`data/polish_results.json`, `kz1d_results.json`, `kz2d_results.json`)
**Quasi-saturated 1D KZ ($\gamma_0/\omega_{pe}=1.5\times 10^{-4}$, $W_0=10^{-5}$, $t_{\rm end}=2.6\times 10^5/\omega_{pe}$, `dt=2.0`, $L=32\cdot 2\pi/k_{\rm res}$):**
| Mode | $u_e/c$ | $N$ | $W_{\rm sat}/(n_e T_e)$ | $W_{\rm cond}/(n_e T_e)$ | $W_{\rm res}/(n_e T_e)$ | $W_{\rm high}/(n_e T_e)$ | $k_{\rm eff}\lambda_D$ | $W_c/(3k_{\rm eff}^2)$ | LL frac | Late slope | Plasmon bal. |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `kinetic` | 0.0500 | 1024 | `1.020e-2` | `6.713e-3` | `3.431e-3` | `6.016e-5` | `2.230e-2` | 4.50 | 0.526 | `+1.099` | `+1.2e-5` |
| `kinetic` | 0.0250 | 2048 | `7.041e-3` | `2.827e-3` | `3.444e-3` | `7.699e-4` | `1.216e-2` | 6.37 | 0.687 | `+0.635` | `+2.3e-5` |
| `kinetic` | 0.0125 | 4096 | `7.984e-3` | `1.709e-3` | `3.284e-3` | `2.992e-3` | `6.556e-3` | 13.25 | 0.708 | `+0.187` | `+2.0e-5` |
| `fluid` | 0.0250 | 2048 | `6.786e-3` | `2.873e-3` | `3.255e-3` | `6.586e-4` | `1.247e-2` | 6.16 | 0.738 | `-0.068` | `+1.2e-4` |
| `static` | 0.0250 | 2048 | `9.034e-3` | `3.232e-3` | `4.778e-3` | `1.023e-3` | `1.261e-2` | 6.78 | 0.782 | `+0.217` | `+1.3e-4` |

*(Note: the `kinetic` runs remain slowly rising rather than fully flat: $W_{\rm tot}(t)$ rises from $4.50\times 10^{-3}\to 1.46\times 10^{-2}$ for $u_e/c=0.050$ [`late_log_slope=+1.099`], $4.66\times 10^{-3}\to 8.84\times 10^{-3}$ for $u_e/c=0.025$ [`+0.635`], and $5.44\times 10^{-3}\to 8.79\times 10^{-3}$ for $u_e/c=0.0125$ [`+0.187`]; only `fluid` [`-0.068`] reaches a flat plateau. In the separate early-nonlinear 1D drive scan in `kz1d_results.json`, $u_e/c=0.025$, $\gamma_0/\omega_{pe}\in\{2.5\times 10^{-5}, 5\times 10^{-5}, 10^{-4}, 2\times 10^{-4}, 4\times 10^{-4}\}$ yields time-averaged $W_{\rm sat}/(n_e T_e) = 8.63\times 10^{-5}, 2.50\times 10^{-4}, 8.63\times 10^{-4}, 2.75\times 10^{-3}, 7.82\times 10^{-3}$ [vs. final $W_{\rm end}$ up to $2.17\times 10^{-2}$, $39.8\,m_e/m_p$] — spanning subsonic to supersonic — and $u_e/c=0.00625, N=8192$ confirms NLD-condensate build-up capped at $W_{\rm cond}/(3k_{\rm eff}^2)=1.08$ at $t=1.6\times 10^5/\omega_{pe}$.)*

**2D Kinetic-Zakharov supercritical collapse ($L_x=L_y=1005.3\,\lambda_D$, $\gamma_0/\omega_{pe}=1.5\times 10^{-4}$, $k_{\rm res}=0.05$, $\Delta k_\parallel=0.015$):**
| Tag | Grid | $t_{\rm end}$ | $W_{\rm sat}/(n_e T_e)$ | $W_{\rm cond}$ | $W_{\rm high}$ | $\max|E|^2$ | $\min N$ | LL frac | Plasmon bal. |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `2D_kin_128` | `128²`, `dt=2` | `5e4` | `3.328e-3` | `1.537e-3` | `1.263e-4` | `0.500` | `-0.243` | 0.315 | `+1.8e-1` |
| `2D_fl_128` | `128²`, `dt=2` | `5e4` | `2.695e-3` | `1.191e-3` | `7.538e-5` | `0.408` | `-0.227` | 0.242 | `+1.5e-1` |
| `2D_kin_128_W2e4` | `128²`, `dt=2` | `3.2e4` | `1.860e-3` | `8.086e-4` | `6.513e-5` | `0.543` | `-0.233` | 0.069 | `+4.3e-2` |
| `2D_kin_256_head` | `256²`, `dt=2` | `4e4` | `1.019e-3` | `3.481e-4` | `4.853e-6` | `0.256` | `-0.297` | 0.048 | `+1.3e-4` |
| `2D_kin_256_W2e4` | `256²`, `dt=2` | `3.2e4` | `5.941e-4` | `1.501e-4` | `1.261e-5` | `0.043` | `-0.012` | 0.064 | `+1.3e-11` |
| `2D_kin_256_dt1_ref` (pre-collapse) | `256²`, `dt=1` | `3e4` | `9.054e-5` | `1.538e-5` | `3.161e-6` | `0.003` | `0.000` | 0.111 | `+7.2e-13` |

*(Note: `128²` has dealiased cutoff $k_{\max}=0.267\,\lambda_D^{-1}$, which clips $15\text{–}18\%$ of collapsed caviton energy as shown by `bal = +0.15–0.18`; `256²` with $k_{\max}=0.533\,\lambda_D^{-1}$ reduces `bal` to $\le 1.3\times 10^{-4}$. Because `run_kz_2d` distributes `W0_init` uniformly across all modes inside `mask_da`, `256²` puts exactly **`4.0×` less seed energy** inside the narrow beam-driven strip $k_x \approx k_{\rm res}\pm\Delta k_\parallel$ than `128²`, producing an exact `W_256/W_128 = 0.250` offset prior to collapse [e.g., at $t=32\mathrm{k}$: `Emax2=0.043` vs. `0.543` in `W2e4`], shifting collapse onset later by $\Delta t\approx \ln 4/(2\gamma_0)\approx 4620/\omega_{pe}$ while preserving the same linear growth rate $2\gamma_0$; `2D_kin_256_dt1_ref` stopped at $t=3\times 10^4$ in the strictly pre-collapse linear phase [`Emax2=0.003`, `min N=0.000`].)*

---

## 5. Convergence Tables (Including One Refinement Beyond Headline)

### 5.1 Smooth Gaussian Shell-Local WKE (`polish_results.json`, $T_e=1\,\mathrm{eV}$, coll ON, $t_{\rm end}=3\times 10^{10}\,\mathrm{s}$)
| $N_k$ | `tol` | $k_{\min}$ | $W_{\rm sat}/U_b$ | $W_{\rm cond}/U_b$ | $\tau_{\rm rel}/\tau_{\rm IC}$ | Energy bal. |
|---:|---:|---:|---:|---:|---:|---:|
| 200 | `1e-2` | `1e-8` | `1.0672e-4` | `9.911e-5` | `8.252e-3` | `+1.02e-3` |
| 280 | `5e-3` | `1e-8` | `1.0419e-4` | `9.780e-5` | `9.916e-3` | `+6.66e-4` |
| **360 (head)** | **`5e-3`** | **`1e-8`** | **`1.1838e-4`** | **`1.105e-4`** | **`7.824e-3`** | **`+7.24e-4`** |
| **520 (+1 ref.)** | **`2e-3`** | **`1e-8`** | **`1.1207e-4`** | **`1.052e-4`** | **`8.889e-3`** | **`+2.85e-4`** |
| 360 | `5e-3` | `1e-6` | `1.1004e-4` | `1.041e-4` | `1.057e-2` | `+8.07e-4` |
| 360 | `5e-3` | `1e-10` | `1.0595e-4` | `9.802e-5` | `7.995e-3` | `+4.98e-4` |

*(Also checked $N_\phi = 48 \to 96$ on the boxcar shell model in `wke_results.json`: identical to 5 significant digits, `1.2356e-4`, `4.312e-3`. Across $N_k = 200 \to 520$ the convergence is non-monotonic, spanning $W_{\rm sat}/U_b = 1.042\times 10^{-4}\text{–}1.184\times 10^{-4}$ [$\pm 6.4\%$] and $\tau_{\rm rel}/\tau_{\rm IC} = 7.82\times 10^{-3}\text{–}9.92\times 10^{-3}$ [$-21\%$ to $+13.6\%$], with single-step `360/5e-3 → 520/2e-3` shifting $-5.3\%$ in $W_{\rm sat}$ and $+13.6\%$ in $\tau_{\rm rel}/\tau_{\rm IC}$; across $k_{\min}=10^{-6}\to 10^{-8}\to 10^{-10}$, $\tau_{\rm rel}/\tau_{\rm IC} = 1.057\times 10^{-2}\to 7.824\times 10^{-3}\to 7.995\times 10^{-3}$ [$-26\%$ then $+2.2\%$].)*

### 5.2 Quasi-Saturated 1D Kinetic-Zakharov (`polish_results.json`, $u_e/c=0.025$, $\gamma_0/\omega_{pe}=1.5\times 10^{-4}$, $t_{\rm end}=2.6\times 10^5$)
| Tag | $N$ | $\Delta\tau$ | $W_{\rm sat}/(n_e T_e)$ | $W_{\rm cond}/(n_e T_e)$ | LL frac | Late slope | Plasmon bal. |
|---|---:|---:|---:|---:|---:|---:|---:|
| `N1024_dt2` | 1024 | 2.0 | `7.8722e-3` | `3.047e-3` | `0.488` | `+0.771` | `+1.8e-1` |
| **Head (`N=2048, dt=2`)** | **2048** | **2.0** | **`7.041e-3`** | **`2.827e-3`** | **`0.687`** | **`+0.635`** | **`+2.3e-5`** |
| `N2048_dt1` (+1 $\Delta\tau$ ref.) | 2048 | 1.0 | `7.0453e-3` | `2.851e-3` | `0.692` | `+0.625` | `+1.2e-5` |
| **`N4096_dt2` (+1 $N$ ref.)** | **4096** | **2.0** | **`7.8538e-3`** | **`3.221e-3`** | **`0.698`** | **`+0.311`** | **`-1.1e-11`** |

*(`N=2048, dt=2` vs. `dt=1`: `0.06%` in $W_{\rm sat}$, `0.7%` in LL fraction. `N=2048` vs. `N=4096`: `+11.5%` in $W_{\rm sat}$, `+1.6%` in LL fraction, while `late_log_slope` halves from `+0.635` to `+0.311`; `N=1024` under-resolves the Landau tail as indicated by `bal=+0.18`. In the earlier fixed-$L$ vs. $2L$ convergence check in `kz1d_results.json` [$\gamma_0=10^{-4}$], $W_{\rm sat}$ shifted `1.044e-3 → 8.604e-4 → 6.273e-4` across $N=1024\to 2048\to 4096$, `dt=2.0→0.5` shifted `8.642e-4→8.584e-4`, and `L=0.5x → 1x → 2x` gave `7.696e-4 → 8.604e-4 → 8.449e-4`.)*

---

## 6. Honest Limitations and Weakest Step

1. **Regime gap (weakest step):** Direct 1D/2D kinetic-Zakharov PDE simulations operate at rescaled parameters ($u_e/c \ge 0.00625$, $\gamma_0/\omega_{pe} \ge 2.5\times 10^{-5}$), which are $4.5\text{–}36\times$ warmer in $u_e/c$ and $\sim 10^3\text{–}10^4\times$ stronger in drive than ultra-dilute void beams ($\omega_{i0}/\omega_{pe}=9.4\times 10^{-9}$, deeply subsonic $\mathcal{W}\sim 7\times 10^{-7}\ll m_e/m_p$). Hence the WKE subsonic MI transfer operator is anchored to exact kinetic dispersion theory (thresholds and growth rates) rather than directly calibrated by a deeply subsonic 3D kinetic-Zakharov/PIC simulation at $n_b/n_e=3\times 10^{-15}$.
2. **1-angle global QL surrogate vs. full 2D $(k_\perp, \theta^R)$ QL + NLD + MI:** Our single-angle surrogate gives $\Delta\theta/\Delta\theta_0 = 1.00\text{–}1.10$ when combined with subsonic NLD+MI, **and** misses the narrow $\theta^R$ peak resolved by Alawashra & Pohl (2024) (`2402.03127`). Scaling `2402.03127` Fig. 3's doubling time ($t_{\rm double}\sim 5\times 10^8\,\mathrm{s}$ at $W\sim 5\times 10^{-4} U_b$) linearly to our residual $W_{\rm res}\simeq 7.65\times 10^{-6} U_b$ gives $t_{\rm double}\sim 3.3\times 10^{10}\,\mathrm{s}$, shorter than $\tau_{\rm rel}\simeq 2.0\times 10^{11}\,\mathrm{s}$. Thus, full 2D $(k_\perp, \theta^R)$ QL angular broadening **could still compete** with subsonic NLD+MI and remains open.
3. **Additional omitted physics:** The WKE uses the 2D $k_\parallel c/\omega_{pe}\simeq 1$ reduction (`1901.09640` App. D); the 2D KZ PDE uses a scalar envelope (rather than vector $\mathbf{E}=-\nabla\psi$) in 2D rather than 3D, with dealiasing loss $15\text{–}18\%$ on `128²`; background void density inhomogeneities, weak IGMF, and MeV cosmic-ray linear Landau damping (`2507.02423`) are omitted.
4. **D4/D6 boxcar vs. smooth shell:** The 18-run sensitivity cube and 30-point phase diagram in `wke_results.json` ran with the earlier boxcar `shell_mat` (before smoothing to Gaussian $\sigma=0.40$); headline ablations and convergence were refreshed with smooth Gaussian in `polish_results.json` (agreeing within $4\%$ in $W_{\rm sat}$ and $1.8\times$ in $\tau_{\rm rel}$). Note also that our `NLD+MI_sub_shell` energy is concentrated in the flat condensate, and its physical suppression relies on **subsonic** MI remaining active down to $\mathcal{W}\sim 10^{-7}\text{–}10^{-6}$ (if an unknown cutoff raised the effective MI threshold toward $m_e/m_p$, the beam would revert to the `NLD+MI_sup` survival branch with $\tau_{\rm rel}/\tau_{\rm IC}\gtrsim 24$).

---

## 7. Files and Exact Reproduction Command

- Code: `ion_response.py`, `kinetic_zakharov.py`, `wke_blazar.py`, `run_all.py`, `polish_runs.py`
- Data (`data/`): `unit_tests.json`, `wke_results.json`, `kz1d_results.json`, `kz2d_results.json`, `polish_results.json`
- Figures: `fig_kz1d_results.png`, `fig_kz2d_collapse.png`, `fig_wke_benchmark.png`, `fig_phase_diagram.png`

Exact reproduction (MAX 2 CPU threads):
```bash
cd submission/PC-005767
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 -u run_all.py --part all
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 -u polish_runs.py
```
*(Run order note: `run_all.py --part all` uses the current smooth Gaussian `shell_mat` in `wke_blazar.py` (~55 min on 2 cores) and `polish_runs.py` (~17 min) generates the saturated 1D/2D KZ runs and final figures.)*
