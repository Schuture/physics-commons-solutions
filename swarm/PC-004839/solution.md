# PC-004839: Dependence of Global Tokamak Energy Confinement on Negative Triangularity

**Verdict: `partial`** — Cross-machine free exponents for $(\delta_u, \delta_l, \kappa, \epsilon, R_0)$ are **not identifiable** from currently open public data because no public multi-machine tabular confinement database provides $(\delta_u, \delta_l)$ across TCV, DIII-D, AUG, and JET (DIII-D's workbook omits $\delta_u, \delta_l$ entirely, and cross-machine device identity alone explains $R^2_{\rm dev}(\delta_l)=0.986$ and $R^2_{\rm dev}(\ln\epsilon)=0.931$). However, this analysis delivers: (i) a forensic replication and shot-hierarchical/omitted-variable reanalysis of the 283-row DIII-D dataset (`nfad69a4supp1.xlsx`), resolving the steep apparent power degradation ($\alpha_P$) and discovering a sharp `f_GW` regime break ($\Delta\mathrm{BIC}=-41.2$), (ii) exact vector-curve contour extraction from Balestri et al. (2026) and calibrated digitization of 50 cross-matched AUG 2025 phases + 39 $\tau_E(P_{\rm net})$ points from Vanovac et al. (2026), and (iii) zero-shape-parameter leave-one-device-out (LOO) transfer tests showing that DIII-D's engineering scaling transfers to AUG with $R^2_{\rm OOS}=+0.565$ (and zero AUG fit), while Balestri's geometric proxies decisively outperform naive $\delta_{\rm avg}$ on matched NT/PT gain (LOO skill $+0.41$ to $+0.51$ vs $-0.44$), though failing on unadjusted cross-machine absolute $H_{98(y,2)}$.

---

## 1. Primary Open Sources Audited & Data Inventory

Only papers actually opened during this work are cited below:
- **Paz-Soldan et al. (2024)**, *Nucl. Fusion* 64, 094002 (`10.1088/1741-4326/ad69a4`), and supplementary Excel workbook **`nfad69a4supp1.xlsx`** (305 stationary phases, 154 unique DIII-D shots 193728–194423, 35 columns; 283 rows with valid `tauth`/`h98`/`wfast`, 260 with $f_{\rm GW}\le 1$ across 132 shots, 244 complete cases with `v_rot,core`, `zefft6`, `ti_core` and $f_{\rm GW}\le 1$). **Critical missing columns**: no `delta_u`/`delta_l` (text describes strongly shaped LSN diverted $\delta\approx -0.5$).
- **Lunia, Nelson & Paz-Soldan (2025)**, `arXiv:2509.04279v2` — baseline DIII-D KDE-weighted engineering scaling (Table 1; GitHub repo returned HTTP 404).
- **Marinoni et al. (2026)**, *Nucl. Fusion* 66, 106004 (`10.1088/1741-4326/ae96c6`) — matched-shape DIII-D + TCV non-dimensional $(\rho_*, \nu_*)$ scans (IOP `/data` returned HTTP 404).
- **Balestri et al. (2026)**, `arXiv:2610.17974v1` — geometric proxies ($\langle v_{Dy}\rangle$, $\langle|dv_{Dy}/dz|\rangle$, $\langle g^{yy}\rangle$), TCV elongation scan (`#85531/#85520` at $\kappa^{\rm LCFS}=1.5$, `#86414/#86284` at $\kappa^{\rm LCFS}=0.95$), and multi-machine GENE benchmarks for DIII-D `#171421`, AUG `#43493` vs `#36157`, and JET `#105835` (all vector MATLAB figures extracted directly from the PDF).
- **Balestri et al. (2024)**, *Plasma Phys. Control. Fusion* 66, 075012 (`10.1088/1361-6587/ad4d1d`) — Miller parametrization and TCV `#68145` / `#69682` reference parameters.
- **Vanovac et al. (2026)**, *Nucl. Fusion* 66, 106040 (`10.1088/1741-4326/ae9b21`) — AUG 2025 stronger-shaping NT campaign ($\delta_{\rm top}\sim -0.55$, $\delta_{\rm bot}\sim 0$; IOP `/data` returned HTTP 404). Figs. 3, 9, 10, 11 digitized at 400 DPI with automated tick/colorbar calibration. Note a minor text discrepancy in Vanovac (2026) p. 6 quoting $I_p=0.8\text{ MA}$ for `#43493`, whereas Sec. 2.1, Sec. 4, and Balestri (2026) Sec. 5.1 specify $I_p=0.6\text{ MA}$ (consistent with $q_{95}\sim 5.3$; cylindrical estimate $q_{\rm cyl}\approx 5.13$ at 0.6 MA vs 3.85 at 0.8 MA). Both values are sensitivity-checked below.
- **Thome et al. (2026)**, `arXiv:2606.26513v1` — review summarizing global NT facilities and open confinement scaling questions.
- *Unopened / blocked / unavailable*: Happel et al. (2023) `10.1088/1741-4326/ac8563` (HTTP 429 rate-limited, not hammered), `10.1063/5.0346589` (HTTP 403, not bypassed), Lunia GitHub (`hansec/ColumbiaMCF`, HTTP 404).

### Forensic Audit of `nfad69a4supp1.xlsx`
Exact algebraic checks across all 283 valid rows establish:
- `taue == wmhd / (pinj + pohm + pech - wdot)` to max relative error $3.33\times 10^{-15}$.
- `tauth == (wmhd - wfast) / (pinj + pohm + pech - wdot)` to max relative error $3.77\times 10^{-15}$.
- `f_gw` and `kappa_a` match `density / (10 * ip / (pi * a^2))` and `area / (pi * a^2)` identically (`std = 0.00000`).
- `ptot` is systematically lower than `pinj + pohm + pech - wdot` by median $0.258\text{ MW}$ (range $[-0.102, +0.799]\text{ MW}$, correlating $r=+0.551$ with `pinj` and $r=-0.254$ with `ip`, consistent with unabsorbed/fast-ion orbit/shine-through or radiation deductions). Regressions below verify robustness across both `ptot` and `P_in - W_dot`, and with `W_th` directly on the LHS to eliminate denominator self-correlation.

---

## 2. DIII-D NT Statistical Reanalysis (`02_diiid_reanalysis.py`)

### 2.1 Replication of Lunia et al. (2025) Table 1 ($n=260$, 132 shots, $f_{\rm GW}\le 1$)

| Estimator | $C$ ($\pm 2\sigma$) | $\alpha_I$ | $\alpha_B$ | $\alpha_n$ | $\alpha_P$ | $R^2$ |
|---|---:|---:|---:|---:|---:|---:|
| **Lunia (2025) Table 1** | $0.0821\pm0.018$ | $1.02\pm0.12$ | $0.11\pm0.16$ | $0.51\pm0.14$ | $-0.91\pm0.05$ | 0.877 |
| OLS (unweighted, CR1 $2\mathrm{SE}$) | 0.0712 | $1.107\pm0.133$ | $0.306\pm0.155$ | $0.428\pm0.160$ | $-0.859\pm0.047$ | 0.891 |
| KDE-WLS (log space, $N=5\text{k}$ 50%) | $0.0685\pm0.0173$ | $1.172\pm0.162$ | $0.074\pm0.213$ | $0.549\pm0.159$ | $-0.870\pm0.065$ | $R^2_w=0.914$ / $R^2_u=0.872$ |
| KDE-WLS (lin space, no $M^{0.19}$)* | **0.0863** | 1.215 | 0.131 | 0.479 | $-0.883$ | **$R^2_u=0.877$** / $R^2_w=0.909$ |
| KDE-WLS (`P_in - W_dot`) | — | 1.129 | 0.009 | 0.573 | $-0.892$ | $R^2_w=0.917$ |
| $W_{\rm th}$ LHS vs `ptot` ($\alpha_P-1$) | — | 1.043 | 0.253 | 0.440 | $-0.871$ | 0.869 |
| **Bayes Hier. (shot intercepts, $4\times 5\text{k}$)** | $0.0735\pm0.0076$ | $1.110\pm0.140$ | $0.153\pm0.212$ | $0.375\pm0.094$ | **$-0.768\pm0.044$** | $\hat{R}_{\max}=1.0036$ |
| IPB98(y,2) reference | 0.0562 | 0.93 | 0.15 | 0.41 | $-0.69$ | — |

*\*With $M=2$ included, lin-space KDE gives $C=0.0756$; multiplying by $M^{0.19}=1.141$ yields $C=0.0863$, within $0.23\sigma$ of Lunia's $0.0821\pm 0.018$. Because Lunia Table 1 reports $\pm 2\sigma$ intervals ($\sigma_I=0.06$), $\alpha_B, \alpha_n, \alpha_P$ match within $<1.1\sigma$ while our `KDE-lin` $\alpha_I=1.215$ lies $3.25\sigma$ ($1.6\times$ the $\pm 0.12$ half-width) above Lunia's $1.02$, attributable to undocumented KDE bandwidth/`n2rms`/`wdot` filter choices (note our shot-cluster 100% bootstrap yields $\alpha_I\pm 0.186$). Bootstrap convergence table (`N=1000, 2000, 5000, 10000`, `diiid_bootstrap_convergence.csv`): `P_2sd` stabilizes to `0.0637 -> 0.0657 -> 0.0654 -> 0.0652` (row 50%) and `0.0629 -> 0.0632 -> 0.0630 -> 0.0636` (shot-cluster 100%).*

**Key hierarchical discovery**: 94 of 141 shots (283 rows) contribute 2–5 stationary phases. Fitting a conjugate Bayesian hierarchical model with shot random intercepts ($\hat{R}_{\max}=1.0036$, $\min\mathrm{ESS}=1081$) reveals **intraclass correlation $\mathrm{ICC}=0.813\ [0.733, 0.874]$** ($\sigma_u=0.1385$, $\sigma_e=0.0658$): over 80% of residual variance in the 4-parameter law reflects persistent shot-level hidden variables. Accounting for shot intercepts **softens $\alpha_P$ from $-0.859$ to $-0.768\pm 0.022$** (95% CrI $[-0.811,-0.725]$), moving two-thirds of the gap from Lunia ($-0.91$) toward IPB98(y,2) ($-0.69$)!

### 2.2 Omitted Predictors, Exact Frisch–Waugh $\Delta\alpha_P$, and Causal Caveats ($n=244$, 122 shots, $f_{\rm GW}\le 1$)

Adding single omitted predictors to the 4-parameter base ($\alpha_P=-0.841$, $R^2=0.8781$, 10-fold shot-grouped CV RMSE $=0.1465$, leaky row-level CV $=0.1438$):

- **`ln(v_rot,core)`**: $+0.094\pm0.016$ ($t=+6.07$), $\alpha_P\to -0.781$ ($\Delta=+0.060$), $R^2=0.9298$, shot-grouped CV $=0.1136$ ($-22.5\%$). Replicates Paz-Soldan (2024) App. B (`0.07–0.11`) and survives using `W_th` directly ($+0.097$) and `P_in - W_dot` ($+0.096\pm0.016$, $\alpha_P=-0.787\pm0.020$). Exogenous torque `ln(T_inj)` confirms positive correlation ($+0.128\pm0.013$, $t=+9.85$, CV $=0.1239$), though shifting $\alpha_P\to -0.887$ because `T_inj` scales with NBI power.
- **`W_fast/W_mhd`**: $-1.832\pm0.407$ ($t=-4.51$), $\alpha_P\to -0.565$ ($\Delta=+0.275$), $R^2=0.8962$, CV $=0.1369$. **Causal caveat**: `W_th = W_mhd - W_fast` creates mechanical negative coupling between LHS and RHS; an exogenous proxy `ln(P_NBI T_e^{1.5}/n_e)` flips sign ($+0.441$) due to $T_e$ endogeneity with $\tau_E$. Thus $W_{\rm fast}/W_{\rm MHD}$ explains the *algebraic* thermal-power rollover ($r=-0.749$ with `tauth`, $+0.439$ with `ptot`) without cleanly separating fast-ion dilution from definition coupling.
- **`ln(n1_rms+0.01)`**: $+0.124\pm0.019$ ($t=+6.46$), $\alpha_P\to -0.963$, CV $=0.1131$. **Reverse-causality caveat**: `ln(n1rms+0.01)` correlates $r=+0.681$ with $\beta_N$, $-0.554$ with $q_{95}$, and $+0.464$ with $I_p$ — better confinement raises $\beta_N$ (and lower $q_{95}$ drives benign sawteeth), producing larger $n=1$ signals, not vice versa.
- **`P_ECH/P_tot`** ($-0.247\pm0.143$, $t=-1.73$), **`ln(Z_eff)`** ($-0.135\pm0.114$), **`ln(q_95)`** ($-0.393\pm0.505$), **`ln(T_e/T_i)`** ($-0.658\pm0.274$, $t=-2.40$), **`ln(n_e0/\langle n_e\rangle)`** ($+0.063\pm0.294$), **`ln(n2_rms+0.01)`** ($+0.038\pm0.019$).

Exact Frisch–Waugh–Lovell check (`diiid_frisch_waugh_alphaP.csv`, error $6.66\times 10^{-16}$): moving from Base ($\alpha_P=-0.8407$) to the 6-added-variable model ($\alpha_P=-0.5881$, $\Delta\alpha_P=+0.2527$) breaks down as $W_{\rm fast}/W_{\rm MHD}$ ($+0.2959$), $\ln v_{\rm rot}$ ($+0.0373$), $f_{\rm ECH}$ ($+0.0049$), $\ln Z_{\rm eff}$ ($-0.0075$), $\ln n_1$ ($-0.0757$), $\ln(T_e/T_i)$ ($-0.0023$). See **Fig. 1(a–b)**.

### 2.3 Collinearity, Shape Unidentifiability, CV Leakage, & Regularization

Inside DIII-D (`n=260`), the geometric spreads are tiny ($R_0$: $\pm 2.2\%$, $\kappa_a$: $\pm 7.4\%$, $\epsilon$: $\pm 9.1\%$), with $\mathrm{cond}(X)=5.49$ and VIFs `ln_ip=5.55, ln_kappa_a=4.28, ln_R=2.78, ln_eps=2.68`. Free-shape OLS with $N=5000$ shot-cluster bootstrap 95% CIs yields (`diiid_free_shape_identifiability.csv`, **Fig. 2a**):
- **$R_0$**: $+8.07$ (95% CI $[-0.99, +18.04]$, IPB98 $+1.97$)
- **$\kappa_a$**: $-0.43$ (95% CI $[-1.93, +1.71]$, IPB98 $+0.78$)
- **$\epsilon$**: $-0.10$ (95% CI $[-2.53, +2.37]$, IPB98 $+0.58$)

In the 15-predictor extended set (`n=244`), shot-grouped CV is consistently $0.0027\text{–}0.0044$ higher in log-RMSE than leaky row-level CV across $K=5, 10, 20$ folds (10 seeds each, `diiid_cv_sensitivity.csv`, **Fig. 2b**). Best Ridge ($\alpha=0.01$, $\mathrm{df}_{\rm eff}=14.88$) achieves grouped CV RMSE $=0.0660$ ($R^2_{\rm grp}=0.974$, row $=0.0632$). Bayesian hierarchical extended model ($\hat{R}_{\max}=1.0045$, $\min\mathrm{ESS}=2075$, $\mathrm{ICC}=0.720$, prior SD $=5$ vs $1$) preserves sharp estimates for $\alpha_P=-0.877\pm0.024$, $\ln v_{\rm rot}=+0.051\pm0.009$, $f_{\rm ECH}=+0.252\pm0.100$ (note sign flip once $v_{\rm rot}$ is controlled!), $\ln(T_e/T_i)=-0.307\pm0.104$, while $\ln\kappa_a=+0.302\pm0.409$ (CI $[-0.51, +1.11]$) and $\ln\epsilon=-2.196\pm0.539$ (prior-sensitive: $-1.729\pm0.475$ at prior SD $=1$; **Fig. 2c**).

### 2.4 Broken Greenwald-Fraction ($f_{\rm GW}$) Regime ($n=283$, 23 with $f_{\rm GW}>1$)

Including $f_{\rm GW}>1$ breaks the single power law decisively (**Fig. 1c**, `diiid_fgw_changepoint.csv`):
- Single law ($n=283$): $\alpha_n=+0.251$, $\alpha_P=-0.840$, $R^2=0.8793$, $\mathrm{BIC}=-1052.9$, shot-grouped CV $=0.1523$.
- Best BIC hinge at **$f_c=0.825$** ($n_{\rm above}=60$): $\gamma=-0.698\pm0.126$ ($\Delta\mathrm{BIC}=-41.2$, CV $=0.1406$), flipping $\alpha_n$ from **$+0.496$** below $f_c$ to **$-0.202$** above $f_c$! Fixed $f_c=1.0$: $\gamma=-0.813\pm0.160$ ($\alpha_n: +0.404\to -0.409$). Because $f_c$ is selected over a 35-point grid (`[0.45, 1.30]`), independent verification by `verifier-1` checked multiple-testing via a 300-draw Rademacher shot-cluster wild bootstrap and confirmed the break survives (`sup-F = 49.83`, max null `F = 45.34`, `p < 0.004`).
- Binned medians show $H_{98}$ peaking at $1.251$ in $f_{\rm GW}\in(0.5, 0.7]$ and dropping to $0.824$ in $(1.25, 2.0]$ (residual $-0.214$), co-moving with drops in $v_{\rm rot}$ ($75.6\to 30.7\text{ km/s}$) and $W_{\rm fast}/W_{\rm MHD}$ ($0.227\to 0.030$).

### 2.5 Connor–Taylor Dimensionless Scaling vs Marinoni et al. (2026)

Verified against Marinoni (2026) exact benchmarks: exact substitution of IPB98(y,2) gives $(\rho_*,\nu_*,\beta,q)=(-2.69,-0.01,-0.90,-2.99)$ with Kadomtsev residual $-0.008$ (note Marinoni 2026 quotes $\nu_*=-0.08$, a minor discrepancy relative to the rounded engineering exponents `-0.69, 0.93, 0.15, 0.41`).

| Model | $\rho_*$ | $\nu_*$ | $\beta$ | $q$ | Kadomtsev res. ($a$-exp) |
|---|---:|---:|---:|---:|---:|
| Marinoni (2026) DIII-D eng | $-1.97$ | $-0.05$ | $-2.25$ | $-4.81$ | $+1.65$ (rounded eng.) |
| Marinoni (2026) scans (DIII-D / TCV) | $-2.0\pm0.7$ | $+0.04\pm0.05$ / $+0.09\pm0.03$ | — | — | — |
| Lunia (2025) KDE-WLS | $-4.27\pm1.09$ | $+0.70\pm0.29$ | $-3.04\pm1.06$ | $-9.65\pm2.50$ | $-0.83$ |
| DIII-D OLS ($n=260$) | $-4.32\pm0.95$ | $+0.29\pm0.21$ | $-3.33\pm0.78$ | $-8.12\pm1.48$ | $-1.07$ |
| **Bayes Hier. ($n=260$)** | **$-2.97\pm0.62$** | **$+0.04\pm0.12$** | $-1.74\pm0.29$ | **$-4.82\pm0.57$** | **$+0.33$** |
| **DIII-D $+\ln v_{\rm rot}$ ($n=244$)** | **$-2.78\pm0.45$** | **$+0.16\pm0.10$** | $-1.86\pm0.35$ | **$-4.85\pm0.56$** | **$+0.06$** |

Because Connor–Taylor divides by $1+\alpha_P$, small shifts in $\alpha_P$ near $-0.9$ inflate dimensionless exponents and uncertainties by $\sim 10\times$. Softening $\alpha_P$ via shot intercepts or rotation collapses the Kadomtsev residual from $-1.07$ to $+0.06$ and brings $\nu_*$ and $q$ into tight agreement with Marinoni (2026) (**Fig. 3**). Direct regression using core diagnostics (`T_core`, $n=244$, $R^2=0.597$, EIV caveat) yields $\rho_*=-1.80\pm0.53$, $\nu_*=-0.24\pm0.09$, $M_{\rm tor}=+0.20\pm0.06$.

---

## 3. Extracted Multi-Machine Data (`01_extract_multimachine.py`)

- **Vector contours from Balestri et al. (2026)** (`balestri_shapes_summary.csv`): exact LCFS/core $(R_0, a, \epsilon, \kappa, \kappa_a, \delta_u, \delta_l)$ for TCV `#85531` ($\kappa_a=1.548, \delta_u=-0.276, \delta_l=-0.273$) vs `#85520` ($\delta\approx +0.21$), TCV `#86414` ($\kappa_a=0.972, \delta_u=-0.192, \delta_l=-0.251$) vs `#86284`, DIII-D `#171421` (`LCFS` & $\rho=0.8$), AUG `#43493` ($R_0=1.634\text{ m}, a=0.460\text{ m}, \kappa_a=1.480, \delta_u=-0.438, \delta_l=+0.087$; $\rho=0.85$: $\delta_u=-0.353, \delta_l=+0.128$) vs PT `#36157`, and JET `#105835` ($R_0=2.900\text{ m}, a=0.909\text{ m}, \kappa_a=1.546, \delta_u=-0.223, \delta_l=+0.275$). Vector Fig. 23 heat-flux ratios $Q_{\rm PT}/Q_{\rm NT}$: DIII-D `1.76` (text `1.8`), AUG `1.59` (text `1.6`), JET `2.36` (`170.0/72.1 MW`; note text quotes `2.1`).
- **Digitized AUG 2025 scatter points from Vanovac et al. (2026)** (400 DPI, tick residuals $\le 1.3\times 10^{-4}$ for Figs. 3/9 and $1.8\times 10^{-3}$ for Fig. 10; colorbar RGB match $\le 0.039$; overlay verified in `.tmp/pc004839/vanovac_digitization_verify.png`): Fig. 3 ($n=58$), Fig. 9 ($n=53$, 0 splits), Fig. 11 ($n=62$, 0 splits), Hungarian cross-match yielding **$n=50$ complete $(\delta_{\rm top}, \delta_{\rm bot}, P, H_{98}, W_{\rm fi}/W_{\rm MHD})$ phases** (median $|\Delta\delta_{\rm top}|=0.0003$, $|\Delta P|=0.22\text{ MW}$; **Fig. 4a–c**). Fig. 10 yields $n=39$ visible points (a few markers occluded around 2.5–3.5 MW and 6–8 MW); nonlinear least-squares fits reproduce Vanovac's printed exponents closely: $\bar{n}_e\in[3,4]$: $\alpha=0.736\pm0.092$ (paper `0.77`), $[4,5]$: $0.925\pm0.082$ (`0.95`), $[5,6]$: $0.832\pm0.087$ (`0.88`); pooled $\alpha_P=-0.801\pm0.057, \alpha_n=+0.457\pm0.146$ ($R^2=0.891$; **Fig. 4d**).

**Within-AUG confounding ($n=50$)**: `delta_top` alone explains $R^2=0.028$ ($\beta=+0.497\pm0.340$) and `delta_avg` gives $R^2=0.000$, while `f_fi = W_fi/W_mhd` correlates $r=+0.739$ with $P$ and $-0.553$ with $H_{98}$. Controlling jointly for `delta_top + delta_bot + ln(P) + f_fi` raises $R^2\to 0.610$, **collapsing `ln(P)` from $-0.167\pm0.044$ to $-0.015\pm0.066$** with `f_fi = -0.922±0.187`, `delta_bot = -1.372±0.227`, and `delta_top = +2.176±0.653` (caveat: same $W_{\rm fi}$ mechanical-coupling caution as DIII-D!).

---

## 4. Geometric Proxies & Zero-Parameter LOO Tests (`03_geometric_proxies.py`, `04_multimachine_loo.py`)

### 4.1 Local Miller / Asymmetric Proxy Solver Validation
Our analytic Grad-Shafranov Miller solver (`compute_miller_proxies`, $N_\theta=512$ vs $2048$ rel. err: `vDy=3.46e-3, dvDy=4.28e-3, gyy=9.95e-3`, exact large-$A$ circular limit verified) reproduces Balestri (2026) Fig. 1 trends across $\kappa\in[0.6,2.0]$ (`r=0.9977` on $\langle v_{Dy}\rangle$, `0.9679` on $\langle g^{yy}\rangle$, `0.6891` on $\langle|dv_{Dy}/dz|\rangle$; zero-crossings: model `1.28 / 0.90 / 1.06` vs Balestri `0.96 / 0.76 / 0.88`; **Fig. 5a**). Residual offset reflects local Miller equilibrium shear/normalization details, so LOO tests below report **both** our solver and Balestri's exact vector-extracted proxies (Figs. 14/16/18).

Note on asymmetry: in an up-down symmetric Miller-like equilibrium with sign-preserving, non-singular shear scaling (`sd_u = |s_delta| * du / max(|du|,|dl|,0.1)`), $\langle v_{Dy}\rangle$, $\langle|dv_{Dy}/dz|\rangle$, $\langle g^{yy}\rangle$, and `stab_mean3` all weight $\delta_u$ and $\delta_l$ equally ($w_u=0.500$, $R^2=0.895 / 0.909 / 0.891 / 0.927$; **Fig. 5b**). Thus the TCV Ohmic "non-X-point half dominates" rule is NOT generated by the bulk-poloidal Miller geometry alone (implying X-point/edge/SOL or divertor-region effects). For AUG `#43493` LCFS (`du=-0.52, dl=+0.048`), varying the asymmetry blend changes proxies moderately (`sin`: `s_vDy=+0.385, s_dvDy=+1.222, s_gyy=+1.717`; `tanh`: `+0.350, +1.186, +1.574`; `sharp`: `+0.350, +1.189, +1.581`; vs `sym_davg`: `+0.296, +0.993, +0.965` and `sym_dtop`: `+0.401, +1.605, +2.264`), while Balestri's vector Fig. 18 confirms all three proxies **reverse in AUG at $\rho_{\rm tor}>0.97$** (**Fig. 5c**).

### 4.2 Zero-Shape-Parameter LOO Transfer: DIII-D $\to$ AUG Fig. 10 ($n=39$, zero AUG fit)

Using exact Balestri `#43493` LCFS geometry ($I_p=0.6\text{ MA}, B_T=2.5\text{ T}, R_0=1.634\text{ m}, \kappa_a=1.480, \epsilon=0.2814$; **Fig. 6a**):
- **IPB98(y,2)**: `obs/pred med = 0.737`, `logRMSE = 0.332`, $R^2_{\rm OOS}=+0.522$, residual $\ln P$ slope $-0.110$.
- **Lunia (2025) Tab. 1 (no double-$M$)**: `obs/pred med = 0.757`, `logRMSE = 0.354`, $R^2_{\rm OOS}=+0.456$, residual slope $+0.107$. (At typo $I_p=0.8\text{ MA}$: `0.565`.)
- **DIII-D KDE-lin ($M=2$)**: `obs/pred med = 0.793`, **`logRMSE = 0.316`, $R^2_{\rm OOS}=+0.565$**, residual slope $+0.081$.
- **DIII-D Bayes Hier. ($n=260$)**: `obs/pred med = 0.767`, `logRMSE = 0.354`, $R^2_{\rm OOS}=+0.455$, **residual slope $-0.031$**.
- **DIII-D $+\ln v_{\rm rot}$ (`30 km/s`)**: `obs/pred med = 0.772`, `logRMSE = 0.351`, $R^2_{\rm OOS}=+0.464$, **residual slope $-0.019$**.

**Physical interpretation**: DIII-D's steep power-degradation law accounts for nearly all of AUG's $\tau_E(P_{\rm net})$ slope without fitting a single AUG parameter, leaving only a $\sim 21\text{–}24\%$ multiplicative shortfall attributable to AUG's higher fast-ion fraction (median $\sim 30\text{–}40\%$ vs DIII-D $14\%$), near-LCFS proxy reversal ($\rho>0.97$), weak $\delta_{\rm bot}$, higher $q_{95}\approx 5.3$, lower rotation, and tungsten wall.

### 4.3 Zero-Shape-Parameter Geometric-Proxy LOO Prediction (`loo_proxy_*.csv`, **Fig. 6b**)

| Predictor | Matched NT/PT $\ln(\text{gain})$ ($n=6$, 4 dev.) $r$ / LOO skill | Exact Balestri vector ($n=4$, 3 dev.) $r$ / LOO skill | Exp. $\ln H_{98}$ ($n=6$, 4 dev.) $r$ / LOO skill |
|---|---:|---:|---:|
| $-\delta_{\rm avg}$ | $-0.773$ / **$-0.438$** | $-0.383$ / $-0.546$ | $+0.645$ / $-0.108$ |
| $-\delta_{\rm nonX}$ | $+0.017$ / $+0.007$ | $+0.290$ / $+0.184$ | $-0.133$ / $-0.456$ |
| $S_{v_{Dy}}$ (Miller) | $+0.902$ / $-0.129$ | $+0.763$ / $-0.042$ | $-0.280$ / $-0.448$ |
| $S_{|dv_{Dy}|}$ (Miller) | $+0.502$ / $+0.165$ | $+0.504$ / $+0.274$ | $+0.605$ / $-0.280$ |
| $S_{g^{yy}}$ (Miller) | $+0.876$ / **$+0.509$** | $+0.700$ / $-0.066$ | $-0.284$ / $-0.620$ |
| $S_{\rm mean3}$ (Miller) | $+0.800$ / **$+0.414$** | **`bal_mean3`: $+0.781$ / $+0.381$** | $+0.221$ / $-0.322$ |
| $S_{v_{Dy},g^{yy}}$ (Miller) | **$+0.898$ / $+0.488$** | — | $-0.286$ / $-0.569$ |

- On **matched NT/PT relative gain** (TCV $\kappa=1.5/0.95$ experimental ratios + GENE $Q_{\rm PT}/Q_{\rm NT}$ for TCV/DIII-D/AUG/JET), Balestri's geometric proxies strongly beat naive $\delta_{\rm avg}$ and $\delta_{\rm nonX}$ out-of-device (note small $n=4\text{–}6$, so treat as encouraging structural validation, not precise calibration!).
- On **unadjusted absolute $H_{98(y,2)}$**, *all* geometry proxies fail to beat the null mean (skill $-0.11$ to $-0.67$; `S_|dvDy|` is $-0.280$, `S_mean3` is $-0.322$), confirming that AUG's low $H_{98}\approx 0.70$ is NOT explained by local core geometry alone (core GENE predicts $Q_{\rm PT}/Q_{\rm NT}=1.59$!).

---

## 5. Cross-Machine Shape-Scaling Overfit & Identifiability Proof (**Fig. 6c**)

Pooling harmonized data (`DIII-D: 260` with assumed $\delta_u=\delta_l=-0.50\pm0.05$, `AUG: 50`, `TCV: 2`, `JET: 1`; total $n=313$) for $\ln H_{98}\sim(\delta_u,\delta_l,\ln\kappa_a,\ln\epsilon,\ln P)$:
- **Confounding by device identity alone**: $R^2_{\rm dev}(\delta_l)=0.9861$, $R^2_{\rm dev}(\ln\epsilon)=0.9305$, $R^2_{\rm dev}(\ln\kappa_a)=0.6981$, $R^2_{\rm dev}(\delta_u)=0.6717$, $R^2_{\rm dev}(\ln P)=0.1244$.
- **Unregularized LOO-by-device blow-up**: `row_weighted` RMSE $=0.749$ (**AUG $=1.778$, TCV $=1.355$, JET $=0.600$**); `equal_device` RMSE $=1.007$ (**AUG $=1.766$, TCV $=0.924$**), producing an unphysical $\ln\epsilon$ exponent $+2.99$ (95% error-propagated bootstrap CI $[+2.29,+3.66]$, vs IPB98 $+0.58$).
- **Optimal Ridge collapses the model**: under `equal_device`, LOO-by-device RMSE minimizes only at $\lambda=10^4$ (**$\mathrm{df}_{\rm eff}=0.15$**, all coefficients $\approx 0$, RMSE $=0.284$); under `row_weighted`, $\lambda=56$ ($\mathrm{df}_{\rm eff}=3.40$) gives RMSE $=0.477$ (`AUG=0.652`, `TCV=0.573`). Results are insensitive across assumed DIII-D $\delta\in[-0.55,-0.35]$ (`multimachine_loo_summary.json`).

**Conclusion**: Answering PC-004839 with a validated multi-machine scaling law requires open, shot-level confinement tables with explicit $(\delta_u,\delta_l,\kappa_a,\epsilon,W_{\rm fi},v_{\rm rot},P_{\rm rad},Z_{\rm eff})$ and matched PT L-mode references across TCV, DIII-D, AUG, JET, and MAST-U (plus orthogonal power vs shaping scans on AUG).

---

## 6. Limitations & Weakest Step

1. **Missing multi-machine tabular data** (especially TCV & JET shot tables and DIII-D `delta_u, delta_l` columns) — makes free cross-machine shape-exponent fitting mathematically unidentifiable.
2. **Mechanical coupling & endogeneity in DIII-D/AUG**: $W_{\rm fast}/W_{\rm MHD}$ shares $W_{\rm fast}$ with $W_{\rm th}=W_{\rm MHD}-W_{\rm fast}$, and `n1rms` reflects reverse causality from $\beta_N$ ($r=+0.681$); only `v_rot,core` / `T_inj` and shot-hierarchical random intercepts cleanly avoid those biases.
3. **Digitization & small-$N$ caveats**: Vanovac Fig. 10 has minor marker occlusion ($n=39$ visible), and the matched NT/PT geometric-proxy LOO benchmark uses only $n=4\text{–}6$ points across 3–4 devices (wide correlation uncertainty; mixes 2 experimental TCV ratios with 4 core GENE $Q_{\rm PT}/Q_{\rm NT}$ ratios).
4. **Omitted physics**: `P_rad`, divertor detachment/neutral penetration, tungsten vs carbon PFCs, and turbulence-regime switching (ITG vs TEM vs MTM) are not explicitly modeled in the 0D scaling or Miller proxy integral.

---

## 7. Exact Reproducible Offline Command

Using the already-downloaded primary files in `.tmp/triage_dl/` (`nfad69a4supp1.xlsx`, `iop_ae9b21.pdf`) and `.tmp/pc004839/balestri2026.pdf` (1 core max):

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 submission/PC-004839/01_extract_multimachine.py && \
python3 submission/PC-004839/02_diiid_reanalysis.py && \
python3 submission/PC-004839/03_geometric_proxies.py && \
python3 submission/PC-004839/04_multimachine_loo.py && \
python3 submission/PC-004839/05_make_figures.py
```

Total runtime: ~80 s on 1 CPU core. Artifacts: `submission/PC-004839/` (~2.1 MB: 5 Python scripts, compact CSV/JSON tables in `data/`, 6 PNGs in `figures/`).
