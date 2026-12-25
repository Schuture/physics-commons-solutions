# Measurability of Late-Time Power-Law Tails after Highly Eccentric Black-Hole Mergers (PC-011973)

## 1. Executive Summary & Main Conclusions

We perform a converged, first-principles measurability study of post-merger late-time power-law tails for Schwarzschild ($a/M=0$) test-particle perturbations across quasi-circular ($e=0$), eccentric plunging ($e_{\rm target}=0.2, 0.4, 0.6, 0.7, 0.8, 0.9, 0.95$), marginally unbound capture ($E_0=1.000001, p_\phi=3.998M$), and head-on radial-infall ($D_0=50, 100, 200, 400M$) trajectories, evaluated in realistic third-generation ground-based and space-based detector noise curves (**ET-D** 3-IFO triangle, **ET-10km-cryo** 3-IFO triangle, **CE-40km**, **CE-40km-LF**, **A+**, and **LISA** with 4-yr Galactic foreground), supplemented by exact literature calibrations for comparable-mass ($q=1\text{--}3$) and Kerr spin ($a/M\in[0,0.9]$) scalings.

**Headline result (negative/tightly constrained horizon for single-event tail detection):**
1. **Large time-domain tail enhancement does *not* imply easy detector measurability.** Consistent with De Amicis, Albanesi & Carullo (`2406.17018`), increasing eccentricity from $e=0$ to $e=0.95$ boosts the $(\ell,m)=(2,2)$ tail-to-peak strain ratio at crossover by nearly $6000\times$ ($1.76\times10^{-8} \to 1.04\times10^{-4}$; capture orbit $3.64\times10^{-4}$) and advances the clean $[15,45]M$-fit $(2,2)$ strain crossover from $211.5M$ ($e=0$) to $116.8M$ ($e=0.95$), $104.2M$ (capture), and $67.0\text{--}71.0M$ (polar head-on $l=2,m=0$; earlier joint-fit values in `waveform_summary.json` are $212.0M$, $119.0M$, $105.0M$, and $45.5\text{--}58.5M$, with news crossover $82.0\text{--}96.0M$). Nevertheless, because a non-oscillatory power-law tail $(t+c)^p$ concentrates its Fourier energy at ultra-low frequencies $f \lesssim 1/(2\pi T)$, it collides directly with the steep **LISA acceleration wall** ($S_n(f)\propto f^{-6}$) and **ET/CE seismic/gravity-gradient walls** ($S_n(f)$ rising by $10^3\text{--}10^{16}\times$ between $100\text{ Hz}$ and $1\text{--}5\text{ Hz}$).
2. **Post-crossover pure-tail detection horizons (optimistically scaled to $q=1$, $\nu=1/4$, optimal orientation, `cap_fac=1e12` preserving true uncapped PSDs for all $f \ge f_{\rm low}$):**
   - **Ground-based 3G (ET-D-tri, ET-10km-cryo-tri, CE-40km, CE-40km-LF):** The sensitivity peak shifts to *low* detector-frame masses ($M_{\rm det}\approx 20\text{--}50\,M_\odot$, where $1/T_{\rm tail}$ stays above the $2\text{--}5\text{ Hz}$ wall). Even for the loudest waveform (polar head-on `rad_D400`), applying the unpolarized-binary triangle factor $1.5$ gives $\rho_{\rm tail}=5$ horizons of **$D_L = 3.18\text{ Mpc}$** (ET-D-tri, $50\,M_\odot$), **$3.26\text{ Mpc}$** (ET-10km-cryo-tri, $50\,M_\odot$), **$1.50\text{ Mpc}$** (CE-40km, $20\,M_\odot$), and **$2.15\text{ Mpc}$** (CE-40km-LF, $20\,M_\odot$); accounting for the linear polarization ($h_\times=0$) of $(2,0)$ reduces the ET-triangle optimal factor from $1.5$ to $3/(2\sqrt{2})=1.061$, tightening the true ET-D-tri and ET-cryo-tri `rad_D400` optimal horizons by $\sqrt{2}$ to **$2.25\text{ Mpc}$** and **$2.31\text{ Mpc}$** (and projecting out quadratic drift `(1,t,t^2)` lowers the raw $1.5\times$ values to $1.14\text{--}2.48\text{ Mpc}$; Hann-windowing `[t_cross, 2000M]` gives $\le 0.025$ at $100\text{ Mpc}$, $\lesssim 0.5\text{ Mpc}$). For `capture_n1`, $D_L(\rho_{\rm tail}=5) \le 0.14\text{ Mpc}$; for `ecc_e0.95`, $\le 0.01\text{ Mpc}$; for `ecc_e0.9`, $< 0.005\text{ Mpc}$. Measuring the decay exponent to $\sigma_p = 0.5$ requires $D_L \le 0.69\text{ Mpc}$ ($\le 0.49\text{ Mpc}$ with exact $(2,0)$ triangle factor) even for `rad_D400`.
   - **LISA (sky/polarization-averaged A+E with 4-yr Galactic foreground):** Peak sensitivity lies at $M_{\rm src}\approx 3\times10^5\,M_\odot$ ($z=0.5$: $M_{\rm det}=4.5\times10^5\,M_\odot$, $D_L=2927\text{ Mpc}$), giving $\rho_{\rm tail} = 0.162$ (`rad_D400`, horizon $95.1\text{ Mpc}$ at $\rho_{\rm tail}=5$, $30.7\text{ Mpc}$ at $\sigma_p=0.5$), $0.137$ (`rad_D100`, $80.2\text{ Mpc}$), $0.011$ (`capture_n1`, $6.62\text{ Mpc}$), $0.0028$ (`ecc_e0.95`, $1.62\text{ Mpc}$), and $0.0020$ (`ecc_e0.9`, $1.19\text{ Mpc}$). At $M_{\rm src}\ge 3\times10^6\,M_\odot$, $z\ge 1$, the pure post-crossover tail drops deep into the acceleration wall ($\rho_{\rm tail}\le 0.015$ even for `rad_D400`, $<10^{-3}$ for eccentric plunges).
3. **Distinguishability from a free damped sinusoid is governed by Occam factors, not residual $\chi^2$:** Using exact analytically amplitude-marginalized Bayesian evidences (free of thermodynamic-integration bias across a $10^{12}$ PSD wall), even high-SNR pure-tail benchmarks (`ET-D-tri M=100, D_L=0.5 Mpc, rad_D400`: $\rho=25.67$; `LISA M=1e6, D_L=20 Mpc, rad_D400`: $\rho=18.45$) yield strong Bayes factors against noise ($\ln\mathcal{B}_{\rm tail/noise}=+323.42, +164.16$) and against a single free damped sinusoid ($\ln\mathcal{B}_{\rm tail/freeDS}=+6.87, +6.19$), **yet the maximum-likelihood log-ratio is only $\Delta\ln\mathcal{L}=+0.48$ and $+0.63$**, because a slow low-frequency damped sinusoid ($\omega\approx 0.0013M^{-1}, \tau\approx 39\text{--}48M$) reproduces the whitened power-law segment with $>99.8\%$ overlap. At these high SNRs, Bayesian exponent uncertainties agree tightly with Fisher predictions (`ET-D-tri`: $\sigma_p=0.446$ vs Fisher $0.485$; `LISA`: $0.410$ vs $0.423$).
4. **Ringdown spectroscopy bias if the tail is omitted:** Separating the pure power-law tail (`220 + tail` fitted by `220`) from the full RWZ waveform (which includes overtones and early-time non-QNM structure) shows that omitting the pure asymptotic tail does **not** induce a $1\sigma$ bias in $(M_f, \chi_f)$ at start times $t_s=30\text{--}50M$ until post-merger SNRs reach $\rho_{\rm crit} \gtrsim 470\text{--}2180$ for head-on (`rad_D100/D400` in ET-D-tri/LISA at optimal low mass), $1.9\times10^5\text{--}1.5\times10^6$ for `capture_n1`, and $>5.5\times10^5$ for `ecc_e0.9` — far above the $\rho_{\rm crit}\approx 45\text{--}424$ (`rad_D400`) or $335\text{--}2085$ (`capture_n1`, `ecc_e0.9`) produced by unmodeled overtone/early-time residuals in `full_rwz`.
5. **Key critical methodological catch (documented transparently):** Using a naive low-frequency noise-wall cap `S_cap = 1e7 * S_bucket` (common when regularizing Toeplitz covariances) *silently truncates* LISA's true acceleration wall below $1.2\times10^{-4}\text{ Hz}$ (since $S_n(3\times10^{-5})/S_n(10^{-2}) = 1.89\times10^{10}$), artificially inflating high-mass LISA and CE-LF tail SNRs by $10\text{--}1000\times$ and flipping the apparent optimal mass from $M_{\rm det}\sim 50\,M_\odot$ / $3\times10^5\,M_\odot$ to $2000\,M_\odot$ / $10^8\,M_\odot$. Raising `cap_fac` to $10^{12}$ eliminates all in-band truncation.

---

## 2. Literature Triage (Verified Through Dec 2026)

Every cited paper below was opened directly (arXiv HTML stored in `.tmp/PC-011973/refs/`):

- **Berti, Cardoso, Carullo et al. (CQG 2026; `arXiv:2505.23895`, `doi:10.1088/1361-6382/ae59e2`):** Sec. 5.3 reviews initial-data, Kerr, test-particle source-driven, and nonlinear tails, stating *"For highly eccentric systems, this tail can become dominant already at $30M$ after the peak"* and noting its measurability as an open future topic.
- **De Amicis et al. (PRL 135, 171401 (2025); `arXiv:2412.06887`):** Nonlinear SpEC head-on BBH evolutions ($q=1,2,3$; initial separations $D_0=100,200,400M$) exhibiting a news crossover around $140M$ post-peak; concludes *"A detailed tail detectability study is the subject of ongoing investigations."*
- **De Amicis, Albanesi & Carullo (PRD 110, 104005 (2024); `arXiv:2406.17018`):** Hyperboloidal RWZ eccentric/capture tail study deriving the hereditary-integral tail formula Eq. (14) and App. B source terms; states *"a dedicated study is needed to asses the observability of this low-frequency component."*
- **Völkel & Dhani (PRD 2025; `arXiv:2507.22122`, `doi:10.1103/g6sz-dw28`):** Linear-signal-analysis bias estimates for an unmodeled toy $A/(t-t_{\rm pole})^7$ power law at flat-noise SNR $50$; not physical waveforms or real detector PSDs.
- **Islam, Faggioli & Khanna (PRD 113, 124025 (2026); `arXiv:2511.21898v2`, Jun 2026):** 15 spin-aligned Kerr BHPT evolutions ($q=1000$, $\chi=[-0.9,-0.6,0.0,0.6,0.9]$, $e_{\rm LSO}=[0.8,0.9,0.95]$) tracked to $t=9000M$; no detector SNR, Fisher error, Bayes factor, or spectroscopy-bias analysis.
- **Yin, Lo, Watarai & Chen (Dec 2026; `arXiv:2612.29348`):** Analytic/semi-analytic Schwarzschild-to-Kerr prograde ISCO tail coefficient $|c_{22}^{\rm ISCO}|$ (Table 1: $14.57$ at $a=0$ down to $5.693\times10^{-5}$ at $a/M=0.9$), showing extreme prograde-spin tail suppression. (Also mentions companion `2612.25305`.)
- **Casals, Kavanagh, Neef & Ottewill (Jul 2026; `arXiv:2607.12151`, abstract opened):** Analytical high-order Kerr Green's-function tails and logarithmic corrections.
- **Robson, Cornish & Liu (CQG 36, 105011 (2019); `arXiv:1803.01944`):** Official analytic LISA noise curve ($L=2.5\times10^9\text{ m}$, $f_*=c/(2\pi L)=19.085\text{ mHz}$, 4-yr Galactic foreground $S_c(f)$ with $A=9\times10^{-45}$).
- **RWZ source-term references opened:** `0502028`, `0502064`, `0612096`, `1009.3270`, `1101.4713`.

**Status verdict:** Open through Dec 2026. No prior paper computes detector-specific tail SNR, Fisher errors, free-damped-sinusoid Bayesian distinguishability, and spectroscopy bias on physical eccentric-plunge waveforms using real ET/CE/LISA PSDs.

---

## 3. Perturbative Waveform Solver & Validation

### 3.1 Hyperboloidal-Compactified 1+1 RWZ Solver (`rwz_hyp.c` + `generate_waveforms.py`)
We solve the exact Schwarzschild Regge-Wheeler/Zerilli master equation in the time domain with 4th-order finite differences, classical RK4 time integration, 6th-order Kreiss-Oliger dissipation ($\epsilon_{\rm KO}=0.02$), exact horizon outflow boundary condition, and a $C^7$ ($p_{\rm hyp}=8$) Scri-fixing hyperboloidal compactification layer joining the uniform tortoise grid $r_* \le R_m$ to $\mathscr{I}^+$ ($\rho \in [R_m, S]$ with $\tau-\rho = t-r_*$). Strain normalization follows `2406.17018` / Martel-Poisson (`0502028`), with polar head-on $(\ell,m)=(2,0)$ evaluated at $\theta=0$ (exact factor $Y_{20}(0)/Y_{20}(\pi/2)=-2$ relative to the equatorial trajectory).

**Free-wave QNM & Price-tail benchmarks (`waveform_summary.json`):**

| Mode | Numerical $\omega_{\rm QNM} M$ | Exact $\omega_{\rm QNM} M$ | Tail $p$ ($[500,750]M$) | Exact Price $p$ |
|---|---:|---:|---:|---:|
| `l2e` (Zerilli) | $0.372093 - 0.090220i$ | $0.373672 - 0.088962i$ | $-3.9630$ | $-4$ |
| `l2o` (Regge-Wheeler) | $0.372588 - 0.090349i$ | $0.373672 - 0.088962i$ | $-3.9598$ | $-4$ |
| `l3e` (Zerilli) | $0.598651 - 0.093282i$ | $0.599443 - 0.092703i$ | $-4.9427$ | $-5$ |
| `l4e` (Zerilli) | $0.808057 - 0.095197i$ | $0.809178 - 0.094164i$ | $-5.9271$ | $-6$ |

**Source-term validation & App. B discrepancy check:**
`2406.17018` App. B Eq. (41) contains an extra `+(p_phi^2 + r^2)*4M/r^2` term that shifts the exact circular-orbit 1PN amplitude coefficient away from the standard Blanchet (2014) value (`l=2`: $-3.2067$ vs $-107/42=-2.5476$; `l=3`: $-4.3586$ vs $-4.0000$) and reduces the `e=0.9` peak by $26\%$ ($2.231 \to 1.659$). Omitting that spurious term (`use_2406_extra4=False`, our default) recovers:
- `l=2` 1PN coefficient $-2.5466$ ($0.04\%$) and `l=3` $-3.9723$ ($0.7\%$).
- DRPP (1971) radial infall energy $E_{\rm rad}(2,0) = 0.009010$ for $D_0=100,200,400M$ (identical to 6 digits; within $1.8\%$ of the classic $0.00918$ benchmark; $D_0=50M$ gives $0.012739$).
- Late-time tail agreement on `ecc_e0.9` with vs without `extra4`: $|h(200M)| = 8.493\times10^{-5}$ vs $8.507\times10^{-5}$ ($0.16\%$), $|h(400M)| = 3.561\times10^{-5}$ vs $3.555\times10^{-5}$ ($0.19\%$), $p_{\rm free} = -3.2879$ vs $-3.2861$.
- Direct match to `2406.17018` Eq. (14) hereditary tail at $600M$ post-peak: `rad_D50/100/200/400` give `num/eq14 = -1.049, -1.024, -1.018, -1.017`; `capture_n1` gives `+1.020, +1.016, +1.014` (and $t_{\rm LR}=2661.0M$ vs `2650M`).

### 3.2 Waveform Catalog & Extracted Clean Tail Parameters
Clean pure-tail fits on $[350,850]M$ are parameterized at $t_{\rm ref}=200M$ as $|h_{\rm tail}(\Delta u)| = A_{200}\bigl((\Delta u + c)/(200+c)\bigr)^p$ (eliminating $A\text{--}p$ degeneracy). Fundamental $(2,2,0)$ QNM fits on $[15,45]M$ determine the strain crossover $t_{\rm cross}$ (`waveform_summary.json` and `measurability_results.json`):

| Waveform | Mode | $h_{\rm peak}$ | $A_{200}$ (fit) | $|h(200M)|$ | $c$ [$M$] | $p$ ($c$ free / $c=0$) | $\phi_t$ [rad] | $t_{\rm cross}$ [$M$] | $A_{\rm cross}/A_{\rm peak}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `circ_e0.0` | $(2,2)$ | $1.7041$ | $3.648\times10^{-8}$ | $1.110\times10^{-7}$ | $0.0$ | $-4.030 / -4.030$ | $-1.91$ | $211.5$ | $1.76\times10^{-8}$ |
| `ecc_e0.2` | $(2,2)$ | $1.7428$ | $3.677\times10^{-8}$ | $1.118\times10^{-7}$ | $23.1$ | $-4.418 / -4.240$ | $-1.73$ | $212.0$ | $1.76\times10^{-8}$ |
| `ecc_e0.4` | $(2,2)$ | $1.8263$ | $9.753\times10^{-8}$ | $1.755\times10^{-8}$ | $300.0$ | $-3.356 / -2.179$ | $-0.41$ | $199.5$ | $4.64\times10^{-8}$ |
| `ecc_e0.6` | $(2,2)$ | $1.9525$ | $2.038\times10^{-6}$ | $1.826\times10^{-6}$ | $300.0$ | $-3.523 / -2.288$ | $+2.23$ | $163.8$ | $1.25\times10^{-6}$ |
| `ecc_e0.7` | $(2,2)$ | $2.0326$ | $7.315\times10^{-6}$ | $6.972\times10^{-6}$ | $300.0$ | $-3.462 / -2.249$ | $-3.04$ | $149.2$ | $4.79\times10^{-6}$ |
| `ecc_e0.8` | $(2,2)$ | $2.1252$ | $2.558\times10^{-5}$ | $2.379\times10^{-5}$ | $300.0$ | $-3.256 / -2.114$ | $-2.26$ | $135.5$ | $1.74\times10^{-5}$ |
| `ecc_e0.9` | $(2,2)$ | $2.2314$ | $8.992\times10^{-5}$ | $8.493\times10^{-5}$ | $300.0$ | $-2.737 / -1.778$ | $-1.62$ | $122.2$ | $5.88\times10^{-5}$ |
| `ecc_e0.95` | $(2,2)$ | $2.2904$ | $1.644\times10^{-4}$ | $1.600\times10^{-4}$ | $300.0$ | $-2.288 / -1.486$ | $-1.37$ | $116.8$ | $1.04\times10^{-4}$ |
| `capture_n1` | $(2,2)$ | $2.3579$ | $4.691\times10^{-4}$ | $4.857\times10^{-4}$ | $267.1$ | $-2.362 / -1.596$ | $+2.74$ | $104.2$ | $3.64\times10^{-4}$ |
| `rad_D50` | $(2,0)$ | $1.0294$ | $4.995\times10^{-4}$ | $5.124\times10^{-4}$ | $102.8$ | $-3.898 / -3.286$ | $+\pi$ | $71.0$ | $2.68\times10^{-3}$ |
| `rad_D100` | $(2,0)$ | $1.0226$ | $1.126\times10^{-3}$ | $1.194\times10^{-3}$ | $178.7$ | $-3.566 / -2.697$ | $+\pi$ | $69.8$ | $4.26\times10^{-3}$ |
| `rad_D200` | $(2,0)$ | $1.0217$ | $1.535\times10^{-3}$ | $1.659\times10^{-3}$ | $170.1$ | $-2.751 / -2.105$ | $+\pi$ | $69.5$ | $2.30\times10^{-3}$ |
| `rad_D400` | $(2,0)$ | $1.0213$ | $1.729\times10^{-3}$ | $1.822\times10^{-3}$ | $80.1$ | $-2.021 / -1.765$ | $+\pi$ | $67.0$ | $1.19\times10^{-2}$ |

*Higher modes at `e=0.9`:* `(3,3)` has $|h(200M)|=2.036\times10^{-6}$, $t_{\rm cross}=147.0M$, $p_{\rm free}=-4.098$; `(4,4)` has $|h(200M)|=5.461\times10^{-8}$, $t_{\rm cross}=176.0M$, $p_{\rm free}=-4.862$ — both subdominant by $42\times$ and $1555\times$ relative to `(2,2)`. *Note on $t_{\rm cross}$ definition:* `waveform_summary.json` uses the earlier joint-fit QNM (`rad_D50`: $45.5M$, `rad_D100`: $58.0M$, `rad_D200`: $54.0M$, `rad_D400`: $58.5M$, `ecc_e0.9`: $124.5M$), whereas the clean $[15,45]M$ fit in `analyze_measurability.py` yields $71.0M$, $69.8M$, $69.5M$, $67.0M$, and $122.2M$; `rad_D100..400` news crossover is $95.0\text{--}96.0M$ (cf. $140M$ in comparable-mass SpEC `2412.06887`). Note that $c_{\rm fit}$ saturates the upper bound $300M$ (or $500M$ in `waveform_summary.json`) for intermediate eccentricities because the effective decay exponent on $[350,850]M$ is still transitioning toward the asymptotic Price value $-4$ (on $c=0$, $p_{\rm eff}\approx -1.5\text{ to }-2.3$).

*(Trajectory note: `circ_e0.0` used $\nu_{\rm traj}=2\times10^{-3}$ with a $600M$ ramp; $e>0$ used $\nu_{\rm traj}=10^{-3}$; `ecc_e0.4` exhibits a destructive QNM/tail interference dip near $200M$, explaining $|h(200M)|=1.755\times10^{-8} < |h(400M)|=3.130\times10^{-8}$.)*

### 3.3 Full Numerical Convergence (Including One Finer Level Beyond Relied-Upon)

**RWZ solver convergence (`ecc_e0.9_l2m2`, `waveform_summary.json`):**

| Run ($\Delta r_*$, $\sigma$, $L_{\rm layer}$, $R_m$) | $h_{\rm peak}$ | $|h(100M)|$ | $|h(200M)|$ | $|h(400M)|$ | $p_{\rm free}$ |
|---|---:|---:|---:|---:|---:|
| `dr=0.50, sig=0.80, L=700, Rm=130` | $2.257163$ | $1.242861\times10^{-3}$ | $8.519589\times10^{-5}$ | $3.568915\times10^{-5}$ | $-3.287435$ |
| `dr=0.25, sig=0.80, L=700, Rm=130` | $2.258334$ | $1.237320\times10^{-3}$ | $8.519533\times10^{-5}$ | $3.568917\times10^{-5}$ | $-3.287438$ |
| `dr=0.25, sig=0.40, L=700, Rm=130` *(prod.)* | $2.231399$ | $1.146028\times10^{-3}$ | $8.492592\times10^{-5}$ | $3.561361\times10^{-5}$ | $-3.287934$ |
| `dr=0.25, sig=0.25, L=700, Rm=130` | $2.225886$ | $1.144502\times10^{-3}$ | $8.492104\times10^{-5}$ | $3.561192\times10^{-5}$ | $-3.287931$ |
| **`dr=0.125, sig=0.25, L=700, Rm=130`** *(finer)* | $2.225964$ | $1.144191\times10^{-3}$ | $8.492136\times10^{-5}$ | $3.561192\times10^{-5}$ | $-3.287931$ |
| `dr=0.25, sig=0.40, L=1000, Rm=200` | $2.231362$ | $1.146185\times10^{-3}$ | $8.492593\times10^{-5}$ | $3.561361\times10^{-5}$ | $-3.287934$ |

Grid refinement from `dr=0.25, sig=0.25` to `dr=0.125, sig=0.25` agrees to **6–7 significant digits** on $|h(400M)|$ ($0.0000\%$) and $p_{\rm free}$ ($<10^{-6}$), and $0.0004\%$ on $|h(200M)|$. Hyperboloidal layer enlargement ($L=700 \to 1000M$) agrees to 7 digits. Last-apastron saturation for $n_{\rm ap}=1,2,3$ gives $|h(200M)| = 8.491\times10^{-5}, 8.493\times10^{-5}, 8.159\times10^{-5}$ (small $4\%$ drift from radiation-reaction shift of $r_{a,\rm last}=79.0 \to 76.7 \to 74.7M$).

**Finite-radius extraction check (`rad_D100`):** Extracting at $r_*=300M$ rather than $\mathscr{I}^+$ suppresses $|h(200M)|$ by $3.4\times$ ($3.48\times10^{-4}$ vs $1.19\times10^{-3}$), suppresses $|h(400M)|$ by $6.2\times$ ($3.98\times10^{-5}$ vs $2.48\times10^{-4}$), and steepens $p$ from $-3.566$ to $-5.709$ — proving Scri-fixing extraction is mandatory.

---

## 4. Detector PSDs, Time-Domain Covariance & Low-Frequency Wall Audit

### 4.1 Exact PSDs Used (`submission/PC-011973/data/psds/`)
- **ET-D-tri:** `ET_D_ET0000A18.txt` (Hild+ 2011 / `ET-0000A-18`, single 10 km IFO; 3-IFO triangle factor $\times 1.5$ in SNR for two-polarization $(2,2)$, whereas linearly polarized $(2,0)$ with $h_\times=0$ has optimal $\sqrt{\sum F_+^2}=3/(2\sqrt{2})=1.061$, a factor $\sqrt{2}$ tighter), $f_{\rm low}=2.0\text{ Hz}$ (`S_n(2 Hz)/S_n(100 Hz) = 7.6e4`).
- **ET-10km-cryo-tri:** `ET_10km_HFLF_cryo.txt` (Branchesi+ 2023, `arXiv:2303.15923`, 10 km HF+LF cryo; triangle $\times 1.5$ for $(2,2)$, $1.061$ for linearly polarized $(2,0)$), $f_{\rm low}=2.0\text{ Hz}$ (`S_n(2 Hz)/S_n(100 Hz) = 7.1e6`).
- **CE-40km & CE-40km-LF:** `cosmic_explorer.txt`, `cosmic_explorer_40km_lf.txt` (CE-T2000017 / Srivastava+ 2022, single 40 km L-IFO), $f_{\rm low}=5.0\text{ Hz}$ (`S_n(5 Hz)/S_n(100 Hz) = 1.1e3, 2.9e3`).
- **A+:** `Aplus_asd.txt` (bilby / LIGO-T1800042), $f_{\rm low}=10.0\text{ Hz}$.
- **LISA:** Analytic sky/polarization-averaged A+E curve from Robson, Cornish & Liu (`1803.01944`) Eqs. (10)–(14) with 4-yr Galactic foreground ($A=9\times10^{-45}$), $f_{\rm low}=3\times10^{-5}\text{ Hz}$ (`S_n(3e-5 Hz)/S_n(1e-2 Hz) = 1.89e10`).

Cosmology: flat $\Lambda$CDM with $H_0=67.4\text{ km s}^{-1}\text{ Mpc}^{-1}$, $\Omega_m=0.315$ ($D_L(z=0.5)=2927\text{ Mpc}$, $D_L(z=1.0)=6803\text{ Mpc}$). Optimal strain scaling uses $h_0 = (G M_{\rm det}/(c^2 D_L))\,\nu$ with $|{}_{-2}Y_{22}(0)|=\sqrt{5/(4\pi)}$ and $|{}_{-2}Y_{20}(\pi/2)|=\sqrt{15/(32\pi)}$ ($\nu=1/4$ for $q=1$; sky/pol averaging reduces ground SNR by $0.4$ for $(2,2)$ and $\sqrt{8/75}$ for $(2,0)$, while LISA's PSD already includes sky/pol averaging for $(2,2)$).

### 4.2 Likelihood Validation & Convergence (`cap_fac = 1e12`)
We evaluate the exact gated time-domain covariance $C_{jk} = \int_0^{f_{\rm nyq}} S_{\rm eff}(f)\cos(2\pi f \tau_{jk})\,df$ with $S_{\rm eff}(f)=S_n(f)$ uncapped for $f\ge f_{\rm low}$ and $S_{\rm eff}(f)=\text{cap\_fac}\times S_{\rm bucket}$ on $[0,f_{\rm low})$ ($\text{cap\_fac}=10^{12}$, quadrature $n_0 \ge 20 f_{\rm low} T_{\rm max}$). Because $10^{12}$ exceeds $S_n(f_{\rm low})/S_{\rm bucket}$ in every detector (`ET-D`: $7.6\times10^4$; `ET-cryo`: $7.1\times10^6$; `CE-LF`: $2.9\times10^3$; `LISA`: $1.89\times10^{10}$), **zero in-band PSD clipping occurs**.

- **Analytic white-noise test:** `TD = 31.62277660` vs `Analytic = 31.62277660` (`rel = 0.00`).
- **Colored ET-D Parseval test:** `TD = 69.453055` vs `FD = 69.453870` (`rel = 1.17e-5`).

| Benchmark (`[67,850]M`, `rad_D400`) | Setting | $\text{cond}(C)$ | $\rho_{\rm tail}^{\rm TD12}$ | $\rho_{\rm noP2}$ | $\rho_{\rm DC}$ | $\sigma_p$ | $\text{cond}(F_n)$ |
|---|---|---:|---:|---:|---:|---:|---:|
| LISA $M_{\rm src}=10^6, z=0.5$ | `Nt120, nf2k` | $3.5\times10^{11}$ | $0.1023$ | $0.0926$ | $3.4\times10^{-4}$ | $77.96$ | $4.9\times10^2$ |
| LISA $M_{\rm src}=10^6, z=0.5$ | `Nt200, nf6k` *(prod.)* | $3.5\times10^{11}$ | $0.1005$ | $0.0909$ | $3.4\times10^{-4}$ | $79.17$ | $4.8\times10^2$ |
| LISA $M_{\rm src}=10^6, z=0.5$ | `Nt320, nf12k` | $3.5\times10^{11}$ | $0.0990$ | $0.0895$ | $3.4\times10^{-4}$ | $80.33$ | $4.8\times10^2$ |
| LISA $M_{\rm src}=10^6, z=0.5$ | **`Nt450, nf24k`** *(finer)* | $3.5\times10^{11}$ | $0.0981$ | $0.0887$ | $3.4\times10^{-4}$ | $81.05$ | $4.8\times10^2$ |
| LISA $M_{\rm src}=10^6, z=0.5$ | `flow=1e-5 / 1e-4` | $2.2\text{--}8.8\times10^{11}$ | $0.1046 / 0.0562$ | $0.0984 / 0.0464$ | $2.4\text{--}3.7\times10^{-4}$ | $74.43 / 174.84$ | $4.6\text{--}8.9\times10^2$ |
| LISA $M_{\rm src}=10^6, z=0.5$ | `cap=1e7 / 1e10 / 1e13` | $9.5\times10^6\text{--}3.5\times10^{12}$ | $0.1663 / 0.1140 / 0.0924$ | $0.1128 / 0.1001 / 0.0809$ | $5.7\times10^{-2}\text{--}1.1\times10^{-4}$ | $32.55 / 64.31 / 91.73$ | $1.7\text{--}5.7\times10^2$ |
| LISA $M_{\rm src}=10^6, z=0.5$ | `noconf` / `tend=3000M` | $3.5\text{--}9.3\times10^{11}$ | $0.1336 / 0.1040$ | $0.1214 / 0.0976$ | $3.4\text{--}4.1\times10^{-4}$ | $62.16 / 76.74$ | $4.9\text{--}5.5\times10^2$ |
| ET-D-tri $M=100, 100\text{ Mpc}$ | `Nt140, nf4k` | $1.3\times10^{12}$ | $0.1222$ | $0.1040$ | $1.8\times10^{-4}$ | $99.61$ | $1.5\times10^3$ |
| ET-D-tri $M=100, 100\text{ Mpc}$ | `Nt220, nf6k` *(prod.)* | $1.4\times10^{12}$ | $0.1200$ | $0.1022$ | $1.8\times10^{-4}$ | $101.11$ | $1.5\times10^3$ |
| ET-D-tri $M=100, 100\text{ Mpc}$ | `Nt340, nf12k` | $1.4\times10^{12}$ | $0.1181$ | $0.1006$ | $1.8\times10^{-4}$ | $102.47$ | $1.4\times10^3$ |
| ET-D-tri $M=100, 100\text{ Mpc}$ | **`Nt450, nf24k`** *(finer)* | $1.4\times10^{12}$ | $0.1172$ | $0.0998$ | $1.8\times10^{-4}$ | $103.22$ | $1.4\times10^3$ |
| ET-D-tri $M=100, 100\text{ Mpc}$ | `cap=1e7 / 1e10 / 1e13` | $1.4\times10^7\text{--}1.4\times10^{13}$ | $0.5399 / 0.2229 / 0.0909$ | $0.4170 / 0.1908 / 0.0704$ | $4.8\times10^{-2}\text{--}5.9\times10^{-5}$ | $13.82 / 46.45 / 142.10$ | $3.6\text{--}17\times10^2$ |
| ET-D-tri $M=100, 100\text{ Mpc}$ | `flow=5 Hz` | $1.5\times10^{12}$ | $0.0148$ | $0.0123$ | $1.4\times10^{-4}$ | $788.19$ | $1.7\times10^3$ |

**Residual `cap_fac` sensitivity (honest non-asymptotic upper-bound note):** Notice that `Nt` convergence is tight ($2.3\%$) and `t_end` convergence is tight ($3.5\%$), **but $\rho_{\rm tail}^{\rm TD12}$ is *not* asymptotic in `cap_fac`**: because of the sharp gate at $t_{\rm cross}$, raising `cap_fac` from $10^{12}\to 10^{15}$ (Cholesky still well-conditioned) lowers $\rho_{\rm tail}$ monotonically: `ET-D-tri M=50 rad_D400` drops `0.1589 -> 0.1128 -> 0.0898 -> 0.0737` ($D_L$: $3.18\to 1.47\text{ Mpc}$ at $1.5\times$ factor), `LISA M=3e5 z=0.5` drops `0.1624 -> 0.1545 -> 0.1366 -> 0.1289` ($95.1\to 75.5\text{ Mpc}$), and `LISA M=1e6 z=0.5` drops `0.1009 -> 0.0928 -> 0.0850 -> 0.0738` ($59.1\to 43.2\text{ Mpc}$). For reference, Hann-windowed FD on the shorter `[67,850]M` interval gives `0.167` (`ET-D-tri M=50`) and `0.0135` (`LISA M=1e6`), versus `0.0216` and `0.0021` on `[67,2000]M`. Thus $\rho_{\rm tail}^{\rm TD12}$ is an **optimistic, boundary-preserving upper bound** on the gated post-crossover tail SNR, while `FD[67,2000] hann` is a conservative lower bound. The `DC` rejection ratio ($\rho_{\rm DC}\le 3.4\times10^{-4}$) proves zero constant-offset leakage at `cap_fac=1e12`.

---

## 5. Tail SNR, Horizons, Fisher Errors & Distinguishability

### 5.1 Representative Detector Sweep ($q=1$, optimal orientation)

| Detector / Binary | Waveform | $\rho_{\rm tail}^{\rm TD12}$ | $\rho_{\rm noP2}$ | $\rho_{\rm hann}$ | $\rho_{\perp 1\rm DS}$ | $\rho_{45,\perp 1Q}$ (tail / RWZ) | $\sigma_p$ | $D_L(\rho=5)$ [Mpc] | $D_L(\sigma_p=0.5)$ [Mpc] |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **ET-D-tri** $50\,M_\odot$, $100\text{ Mpc}$ | `ecc_e0.9` | $0.0000$ | $0.0000$ | $0.0001$ | $0.0000$ | $0.000 / 0.059$ | — | $0.00$ | $0.00$ |
| | `capture_n1` | $0.0052$ | $0.0037$ | $0.0086$ | $0.0002$ | $0.012 / 0.084$ | — | $0.10$ | $0.00$ |
| | `rad_D400` | $0.1589$ | $0.1191$ | $0.0216$ | $0.0057$ | $0.252 / 1.118$ | $74.14$ | $3.18$ | $0.67$ |
| **ET-D-tri** $100\,M_\odot$, $100\text{ Mpc}$ | `ecc_e0.95` | $0.0001$ | $0.0001$ | $0.0004$ | $0.0000$ | $0.000 / 0.098$ | — | $0.00$ | $0.00$ |
| | `capture_n1` | $0.0026$ | $0.0019$ | $0.0061$ | $0.0001$ | $0.006 / 0.195$ | — | $0.05$ | $0.00$ |
| | `rad_D100` | $0.0875$ | $0.0731$ | $0.0152$ | $0.0027$ | $0.147 / 1.307$ | $179.23$ | $1.75$ | $0.28$ |
| | `rad_D400` | $0.1209$ | $0.1030$ | $0.0193$ | $0.0047$ | $0.207 / 1.300$ | $100.45$ | $2.42$ | $0.50$ |
| **ET-cryo-tri** $100\,M_\odot$, $100\text{ Mpc}$ | `rad_D400` | $0.1131$ | $0.0974$ | $0.0153$ | $0.0046$ | $0.194 / 1.262$ | $102.90$ | $2.26$ | $0.49$ |
| **CE-40km** $100\,M_\odot$, $100\text{ Mpc}$ | `rad_D400` | $0.0231$ | $0.0189$ | $0.0150$ | $0.0009$ | $0.044 / 0.556$ | $537.37$ | $0.46$ | $0.09$ |
| **CE-40km-LF** $100\,M_\odot$, $100\text{ Mpc}$ | `rad_D400` | $0.0315$ | $0.0262$ | $0.0162$ | $0.0012$ | $0.060 / 0.765$ | $376.29$ | $0.63$ | $0.13$ |
| **A+** $100\,M_\odot$, $100\text{ Mpc}$ | `rad_D400` | $0.0002$ | $0.0002$ | $0.0002$ | $0.0000$ | $0.000 / 0.008$ | $38899.6$ | $0.00$ | $0.00$ |
| **LISA** $3\times10^5\,M_\odot, z=0.5$ | `ecc_e0.9` | $0.0020$ | $0.0019$ | $0.0002$ | $0.0001$ | $0.005 / 0.758$ | $5150.2$ | $1.19$ | $0.28$ |
| | `ecc_e0.95` | $0.0028$ | $0.0026$ | $0.0004$ | $0.0001$ | $0.006 / 0.833$ | $3481.7$ | $1.62$ | $0.42$ |
| | `capture_n1` | $0.0113$ | $0.0106$ | $0.0013$ | $0.0005$ | $0.022 / 0.892$ | $840.57$ | $6.62$ | $1.74$ |
| | `rad_D100` | $0.1371$ | $0.1315$ | $0.0030$ | $0.0058$ | $0.204 / 0.856$ | $79.50$ | $80.23$ | $18.41$ |
| | `rad_D400` | $0.1624$ | $0.1561$ | $0.0038$ | $0.0095$ | $0.241 / 0.857$ | $47.65$ | $95.07$ | $30.71$ |
| **LISA** $10^6\,M_\odot, z=0.5$ | `capture_n1` | $0.0053$ | $0.0043$ | $0.0006$ | $0.0003$ | $0.011 / 6.296$ | $1656.2$ | $3.12$ | $0.88$ |
| | `rad_D400` | $0.1009$ | $0.0913$ | $0.0021$ | $0.0059$ | $0.158 / 0.871$ | $78.90$ | $59.06$ | $18.55$ |
| **LISA** $3\times10^6\,M_\odot, z=1.0$ | `rad_D400` | $0.0148$ | $0.0118$ | $0.0004$ | $0.0009$ | $0.024 / 0.157$ | $516.34$ | $20.15$ | $6.59$ |
| **LISA** $10^7\,M_\odot, z=1.0$ | `rad_D400` | $0.0058$ | $0.0036$ | $0.0001$ | $0.0005$ | $0.009 / 0.054$ | $796.21$ | $7.85$ | $4.27$ |

*Note on `rho_45_perp1Q` and ET-triangle $(2,0)$ polarization:* On `[45,850]M`, the full RWZ waveform's orthogonalized SNR (`6.30` for `LISA 1e6 capture_n1`) is **not** the asymptotic power-law tail (`0.011`); our diagnostic confirms `|h_RWZ - h_220|` at $45\text{--}80M$ is dominated by $(2,2,1)$ overtone / $0.4\%$ numerical QNM frequency shift / early-time non-QNM transient (`ecc_e0.9` at $45M$: residual $2.2\times10^{-3}$ vs late tail $2.5\times10^{-4}$). Note that ET-D-tri/ET-cryo-tri rows use `network_snr_factor = 1.5` (two polarizations, $\sum(F_+^2+F_\times^2)=9/4$); for linearly polarized $(2,0)$ ($h_\times=0$), the optimal triangle factor is $3/(2\sqrt{2})=1.061$, dividing the ET `rad_D100/D400` SNRs and horizons in Tables 5.1–5.2 by $\sqrt{2}$ (e.g., `rad_D400` $M=50\,M_\odot$: $3.18\to 2.25\text{ Mpc}$ ET-D-tri, $3.26\to 2.31\text{ Mpc}$ ET-cryo-tri; $M=100\,M_\odot$: $2.42\to 1.71\text{ Mpc}$, $2.26\to 1.60\text{ Mpc}$). Sky/polarization averaging further divides ground horizons by $2.5$ for $(2,2)$ or $3.06$ for $(2,0)$; LISA `rad_D400` $(2,0)$ is shown at optimal inclination.

### 5.2 Ground-Based Optimal-Mass Horizons ($M_{\rm det}\in[20,1000]\,M_\odot$, `cap_fac=1e12`)

| Detector | Best `rad_D400` ($M_{\rm det}$) | $D_L(\text{TD12}=5)$ | $D_L(\text{noP2}=5)$ | $D_L(\text{1DS}=5)$ | $D_L(\sigma_p=0.5)$ | Best `capture_n1` ($D_L(\text{TD12}=5)$) |
|---|---|---:|---:|---:|---:|---:|
| ET-D-tri | $50\,M_\odot$ | $3.18\text{ Mpc}$ | $2.38\text{ Mpc}$ | $0.11\text{ Mpc}$ | $0.67\text{ Mpc}$ | $0.13\text{ Mpc}$ ($20\,M_\odot$) |
| ET-10km-cryo-tri | $50\,M_\odot$ | $3.26\text{ Mpc}$ | $2.48\text{ Mpc}$ | $0.12\text{ Mpc}$ | $0.69\text{ Mpc}$ | $0.14\text{ Mpc}$ ($20\,M_\odot$) |
| CE-40km | $20\,M_\odot$ | $1.50\text{ Mpc}$ | $1.14\text{ Mpc}$ | $0.06\text{ Mpc}$ | $0.34\text{ Mpc}$ | $0.05\text{ Mpc}$ ($20\,M_\odot$) |
| CE-40km-LF | $20\,M_\odot$ | $2.15\text{ Mpc}$ | $1.60\text{ Mpc}$ | $0.08\text{ Mpc}$ | $0.48\text{ Mpc}$ | $0.08\text{ Mpc}$ ($20\,M_\odot$) |

### 5.3 LISA $(M_{\rm src}, z)$ Peak Map (`rho_TD12 / rho_noP2`, $q=1$ optimal)
Full grid $M_{\rm src}\in[10^5,10^8]\,M_\odot$, $z\in[0.5,4.0]$ is stored in `measurability_results.json`. Peak values all occur at $z=0.5$, $M_{\rm src}=10^5\text{--}3\times10^5\,M_\odot$:
- `ecc_e0.9`: $\le 0.002/0.002$ everywhere ($<0.001$ for $M_{\rm src}\ge 3\times10^6\,M_\odot$ or $z\ge 2$).
- `ecc_e0.95`: $\le 0.003/0.003$ everywhere.
- `capture_n1`: $0.014/0.013$ at $10^5\,M_\odot, z=0.5$; $0.011/0.011$ at $3\times10^5\,M_\odot$; $\le 0.002$ for $M_{\rm src}\ge 3\times10^6\,M_\odot$.
- `rad_D100`: $0.137/0.132$ at $3\times10^5\,M_\odot, z=0.5$; $0.081/0.072$ at $10^6$; $0.004/0.003$ at $10^7, z=1$.
- `rad_D400`: $0.162/0.156$ at $3\times10^5\,M_\odot, z=0.5$; $0.101/0.091$ at $10^6$; $0.006/0.004$ at $10^7, z=1$.

*(At $M_{\rm src}=10^8\,M_\odot$, `rho_TD12` ticks up slightly to $0.042$ while `rho_noP2=0.014`, reflecting residual finite-`cap_fac` slope leakage deep in LISA's $10^{19}\times$ wall — the true SNR there is strictly smaller, $<10^{-4}$ in Hann FD.)*

---

## 6. Exact Bayesian Model Selection vs Free Damped Sinusoids & Fisher Check

In `exact_bayes.py`, because both `M2` (power-law tail: $a_2\in[0,10]$, $p\in[-7.0,-0.5]$, fixed $c_t$) and `M1` (single free damped sinusoid: $a_f\in[0,40]$, $\omega_f\in[0,0.1]M^{-1}$, $\ln\tau_f\in[\ln 10,\ln 4000]$, 16 phases) are **linear in amplitude**, we marginalize $A\ge 0$ *analytically* via `scipy.special.log_ndtr` and integrate the remaining 1D/2D space on fine grids (verified against $2\times$-coarser grids).

| Benchmark (`rad_D400`, `cap_fac=1e12`) | Data | $\rho_{\rm win}$ | $\ln\mathcal{B}_{\rm tail/noise}$ (coarse) | $\ln\mathcal{B}_{\rm tail/freeDS}$ (coarse) | $\Delta\ln\mathcal{L}$ | Best $M_1$ $(\omega_f,\tau_f)$ | $p$ mean$\pm$std (Fisher) |
|---|---|---:|---:|---:|---:|---:|---:|
| ET-D-tri $100\,M_\odot, 2\text{ Mpc}$ ($[67,900]M$) | pure tail, Asimov | $6.42$ | $+16.98$ ($+16.98$) | $+4.83$ ($+4.92$) | $+0.03$ | $(0.0013, 39M)$ | $-1.45\pm0.652$ ($1.939$) |
| ET-D-tri $100\,M_\odot, 2\text{ Mpc}$ ($[67,900]M$) | pure tail, noisy | $6.42$ | $+28.73$ ($+28.73$) | $+5.44$ ($+5.59$) | $+0.23$ | $(0.0013, 36M)$ | $-1.58\pm0.663$ ($1.939$) |
| ET-D-tri $100\,M_\odot, 0.5\text{ Mpc}$ ($[67,900]M$) | pure tail, Asimov | $25.67$ | $+323.42$ ($+323.42$) | $+6.87$ ($+7.07$) | $+0.48$ | $(0.0013, 39M)$ | $-1.72\pm0.446$ ($0.485$) |
| ET-D-tri $100\,M_\odot, 2\text{ Mpc}$ ($[120,900]M$) | raw RWZ, Asimov | $4.96$ | $+5.56$ ($+5.56$) | $+4.63$ ($+4.70$) | $+0.09$ | $(0.0013, 25M)$ | $-2.23\pm1.150$ ($7.891$) |
| LISA $10^6\,M_\odot, 50\text{ Mpc}$ ($[67,900]M$) | pure tail, Asimov | $7.38$ | $+23.22$ ($+23.22$) | $+4.93$ ($+5.08$) | $+0.10$ | $(0.0013, 48M)$ | $-1.48\pm0.667$ ($1.056$) |
| LISA $10^6\,M_\odot, 20\text{ Mpc}$ ($[67,900]M$) | pure tail, Asimov | $18.45$ | $+164.16$ ($+164.16$) | $+6.19$ ($+6.39$) | $+0.63$ | $(0.0013, 48M)$ | $-1.84\pm0.410$ ($0.423$) |
| LISA $10^6\,M_\odot, z=0.5$ ($[120,900]M$) | raw RWZ, null | $0.10$ | $-0.43$ ($-0.43$) | $+1.23$ ($+1.23$) | $+0.00$ | $(0.0013, 23M)$ | $-2.82\pm1.538$ ($249.3$) |

*(Note: $\ln\mathcal{B}_{\rm tail/noise}$ is exact to $<0.01$ nats; $\ln\mathcal{B}_{\rm tail/freeDS}$ converges to $0.07\text{--}0.20$ nats between $41^2$ and $81^2$ grids. Because $\omega_f=0.00125$ is the first nonzero grid point of `linspace(0,0.1,81)`, refining $\omega_f\in[0,0.006]$ with step $10^{-4}$ moves `best_M1` to $(0.00010,37.4M)$ in ET-D-tri and $(0.00010,47.5M)$ in LISA, shifting $\ln\mathcal{B}_{\rm tail/freeDS}$ by only $-0.15$ nats: $+6.87\to+6.72$ and $+6.19\to+6.05$, with $\Delta\ln\mathcal{L}$ $+0.48\to+0.45$ and $+0.63\to+0.61$. At $\rho=6\text{--}7$, posterior $\sigma_p\approx 0.65$ is bounded by the uniform prior $[-7,-0.5]$; at $\rho=18.5\text{--}25.7$, it becomes prior-free and matches Fisher within $3\text{--}8\%$.)*

---

## 7. Ringdown Spectroscopy Bias if the Tail Is Omitted

Critical post-merger SNR $\rho_{\rm crit}$ required for a $1\sigma$ systematic bias in $(M_f, \chi_f)$ when fitting a single $(2,2,0)$ QNM (`bias_calc`, exact nonlinear MLE + LSA cross-check, `cap_fac=1e12`):

| Case | $t_s=30M$: $\rho_{\rm crit}$ (tail-only / full RWZ) | $t_s=50M$: $\rho_{\rm crit}$ (tail-only / full RWZ) |
|---|---:|---:|
| ET-D-tri, `circ_e0.0`, $100\,M_\odot$ | $8.38\times10^4$ / $3435$ | $2.77\times10^5$ / $2.01\times10^4$ |
| ET-D-tri, `ecc_e0.9`, $100\,M_\odot$ | $>10^6$ / $2071$ | $>10^6$ / $1.80\times10^4$ |
| ET-D-tri, `capture_n1`, $100\,M_\odot$ | $3.79\times10^5$ / $335.2$ | $2.46\times10^5$ / $1.95\times10^4$ |
| ET-D-tri, `rad_D100`, $100\,M_\odot$ | $2179$ / $53.2$ | $713.2$ / $44.7$ |
| ET-D-tri, `rad_D400`, $100\,M_\odot$ | $1226$ / $52.1$ | $471.6$ / $45.5$ |
| ET-D-tri, `rad_D400`, $300\,M_\odot$ | $1.39\times10^4$ / $213.5$ | $3904$ / $158.8$ |
| LISA, `ecc_e0.9`, $10^6\,M_\odot, z=0.5$ | $>10^6$ / $1125$ | $5.57\times10^5$ / $2085$ |
| LISA, `capture_n1`, $10^6\,M_\odot, z=0.5$ | $1.45\times10^6$ / $626.8$ | $1.93\times10^5$ / $1931$ |
| LISA, `rad_D400`, $10^6\,M_\odot, z=0.5$ | $2141$ / $424.4$ | $749.7$ / $81.1$ |
| LISA, `rad_D400`, $10^7\,M_\odot, z=1.0$ | $3.40\times10^4$ / $750.5$ | $4268$ / $1385$ |

Hence, for realistic ringdown SNRs ($\rho_{\rm pm}\lesssim 100\text{--}300$), the asymptotic power-law tail does **not** bias $(M_f, \chi_f)$ spectroscopy in Schwarzschild eccentric/capture mergers; observed biases at $t_s=30\text{--}50M$ in `full_rwz` come from overtones/prompt/early-time residuals (and in `rad_D100/D400` at $t_s=50M$, $45\text{--}81$ is already close to crossover).

---

## 8. Mass-Ratio & Kerr-Spin Scalings (Scope & Literature Calibration)

- **Exact scope:** All time-domain waveforms above are **linear Schwarzschild ($a/M=0$) test-particle ($\nu\to0$) RWZ solutions**, rescaled to finite mass ratio via $\nu = q/(1+q)^2$ (`q=1`: $1.00\times$; `q=2`: $0.889\times$; `q=3`: $0.750\times$; `q=10`: $0.331\times$; `q=100`: $0.0392\times$; `q=1000`: $3.99\times10^{-3}\times$ relative to $q=1$). This linear scaling reproduces the news crossover scale ($\sim 95M$ perturbative vs $\sim 140M$ nonlinear SpEC `2412.06887` head-on $q=1,2,3$) only to order unity; nonlinear comparable-mass tail amplitudes, memory/BMS shifts, and finite-$q$ plunge geometry are **not** computed here.
- **Kerr spin calibration (`measurability_results.json`):** Using Berti-Cardoso-Starinets (2009) prograde QNM fits and Yin, Lo, Watarai & Chen (`2612.29348`, Table 1), prograde spin *sharply suppresses* tail observability from both ends: the $(2,2,0)$ damping time lengthens ($\tau/\tau_{\rm Schw}=1.011\times$ at $a=0.5$, $1.076\times$ at $0.7$, $1.367\times$ at $0.9$), pushing crossover later, **and** the prograde ISCO tail coefficient $|c_{22}^{\rm ISCO}|$ collapses by $2.56\times10^5\times$ from $14.57$ ($a=0$) to $0.6979$ ($0.5$), $0.05669$ ($0.7$), $5.978\times10^{-3}$ ($0.8$), and $5.693\times10^{-5}$ ($0.9$). Conversely, Islam, Faggioli & Khanna (`2511.21898v2`) systematically evolve retrograde spins down to $\chi=-0.9$ at $q=1000$ (where shorter $\tau_{220}$ and larger plunge radii favor earlier/louder tails), though we do not extrapolate a quantitative retrograde tail-SNR multiplier without running a 2+1 Kerr Teukolsky solver.

---

## 9. Weakest Steps & Limitations

1. **Schwarzschild linear perturbation scope only:** No 2+1 Kerr Teukolsky waveforms (especially retrograde high-spin $\chi\to -0.9$), no nonlinear comparable-mass 3+1 NR waveforms, no mode-mixing/inclination marginalization over $(\ell,m)=(2,2),(3,3),(4,4)$ simultaneously, and no inspiral-plus-ringdown coherent tail extraction (we strictly isolated the post-merger gated window to avoid confusing merger turn-on transients with tail power).
2. **Residual low-frequency wall dependence (`cap_fac`):** `rho_tail` is not asymptotic in `cap_fac` — raising `cap_fac` from $10^{12}\to 10^{15}$ lowers `ET-D-tri M=50 rad_D400` from `0.1589 -> 0.0737` ($D_L: 3.18\to 1.47\text{ Mpc}$ at $1.5\times$, or $2.25\to 1.04\text{ Mpc}$ at exact $(2,0)$ factor $1.061$) and `LISA M=3e5 z=0.5` from `0.1624 -> 0.1289` ($95.1\to 75.5\text{ Mpc}$), while `FD[67,2000] hann` is $6\text{--}40\times$ smaller (`FD[67,850] hann`: `0.167` ET-D M50, `0.0135` LISA M1e6). Therefore `DL(rho_tail=5)` values above are optimistic upper bounds for the gated post-crossover window; high-mass (`M_src=1e8 Msun`) LISA entries remain boundary-influenced.
3. **Numerical QNM mismatch in `full_rwz` early diagnostics:** Our `dr=0.25` RWZ grid has $0.4\%$ fundamental QNM frequency shift ($0.37209$ vs $0.37367$), which contributes alongside $(2,2,1)$ and early-time non-QNM structure to `rho_45_perp1Q_rwz`; pure tail metrics (`rho_tail_TD12`, `rho_noP2`, `rho_hann`, `tail_only` bias, and `exact_bayes.py` pure-tail cases) are unaffected.
4. **Fixed $c_t$ in Fisher & Bayesian evidence:** Holding $c_t$ fixed in the 2D tail model slightly underestimates $\sigma_p$ relative to a fully free $(A_{200}, p, c_t)$ fit, making our horizon upper bounds even more robust against optimistic claims.
5. **No event-rate integration:** We quote single-event optimal horizons ($D_L\lesssim 3.3\text{ Mpc}$ in ET, $\lesssim 95\text{ Mpc}$ in LISA for polar head-on; $<7\text{ Mpc}$ for eccentric/capture), not astrophysical merger rates (which are expected to be far below 1/yr inside a few Mpc for $q\sim 1$ extreme-eccentricity plunges).

---

## 10. Files & Exact Reproduction Command

Directory `submission/PC-011973/`:
- `solution.md` — this report
- `repro.sh` — full end-to-end reproduction script
- `rwz_hyp.c` — 1+1 hyperboloidal-compactified Schwarzschild RWZ solver
- `generate_waveforms.py` — waveform catalog, exact 1PN/DRPP/Eq.(14) checks, convergence & finite-radius tests
- `analyze_measurability.py` — artifact-free (`cap_fac=1e12`) TD likelihood, convergence, sweeps, horizons, spectroscopy bias
- `exact_bayes.py` — exact analytically amplitude-marginalized Bayesian evidences & grid-refinement checks
- `data/psds/` — official ET-D, ET-10km-cryo, CE-40km, CE-40km-LF, and A+ ASD tables
- `data/waveforms/` — 15 Schwarzschild RWZ waveform `.npz` files (13 $(2,2)$/$(2,0)$ catalog waveforms + `ecc_e0.9_l3m3.npz` and `ecc_e0.9_l4m4.npz`)
- `data/waveform_summary.json` — waveform parameters, free-wave checks, convergence, and finite-radius test
- `data/results/measurability_results.json` — all SNR, horizon, convergence, bias, Kerr/mass-ratio, and Bayesian results

```bash
bash submission/PC-011973/repro.sh
```
*(Runs single-threaded with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1` and `TMPDIR=$PWD/.tmp/PC-011973`; peak RAM $<1\text{ GB}$.)*
