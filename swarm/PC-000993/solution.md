# PC-000993: Energy Budget for Heating and Accelerating the Inner-Heliospheric Solar Wind

## 1. Executive Summary & Headline Claims

We address the open problem of how energy supplied to the inner-heliospheric solar wind ($11\text{--}215\,R_\odot$) is partitioned between particle heating and bulk acceleration across fast, slow Alfvénic, and slow non-Alfvénic streams, and directly diagnose the apparent $+56\% \pm 9\%$ radial non-conservation of total specific energy recently reported in the statistical ideal-MHD Parker Solar Probe (PSP) + Solar Orbiter (SolO) budget of Dakeyo et al. (2026, ApJ 1012, 195, `arXiv:2608.28873`) and in their re-normalized Appendix D audit of Rivera et al. (2025, ApJ 980, 70, `arXiv:2501.02163`).

Within the scope of the exact gyrotropic two-fluid/MHD equations and the live NASA SPDF PSP + SolO datasets analyzed below (10 unipolar ballistically mapped conjunction streams spanning 2021–2024, 59 PSP days with sub-second 4 Sa/cyc magnetic cadence + 47 days of live SQTN electron temperatures, 76 SolO days across $62\text{--}215\,R_\odot$, and 6 years of mission-wide 2020–2025 COHO1HR hourly data):

1. **Exact Theoretical Decomposition (Part A — SymPy-verified + synthetic conservation to $6.1\times 10^{-15}$)**:
   - **Generalized Constant-$|B|$ Walén Cancellation Theorem**: For arbitrary-amplitude, incompressible ($\delta\rho=0$), spherical-polarized ($|\mathbf{B}| = B_c = \text{const}$) outward Alfvénic fluctuations with Walén ratio $\eta = |\delta\mathbf{v}|/|\delta\mathbf{b}| = \sqrt{r_A}$ and arbitrary deflection distribution $P(z)$ ($z = (1-\cos\alpha)/2$, $\langle z\rangle \le 1/2$) about a radial mean field, the total kinetic + Poynting radial flux $(K_R + S_R)/\rho_0$ has **exact zero $z^3$ term** (and exact zero $z^2$ term at $r_A=1$), and its difference from the truncated second-order WKB flux of Dakeyo et al. (2026, Eqs. 27–28) is given **identically** by
     $$\frac{\langle K_R + S_R \rangle - (K_{0R} + \delta U_{2R}^{\rm Dak})}{\rho_0} = 4 v_A^2 (r_A - 1)(v_{\rm base} + \sqrt{r_A}\,v_A)\,\mathrm{Var}(z).$$
     Crucially, for real magnetically dominated solar-wind turbulence ($r_A < 1$, observed median $r_A = 0.729$ on PSP `mag4` and $0.822$ on SolO), this exact correction is **non-positive** ($\le 0$). Thus, truncation of large-amplitude Alfvénic/switchback terms **cannot** explain a $+56\%$ positive radial energy increase.
   - **Thermodynamic Electron Heat-Flux / Polytropic Equivalence**: Along a steady open flux tube with local electron polytropic index $\gamma_e(r) \equiv 1 + d\ln T_e / d\ln n_e$ and external volumetric electron heating $Q_e^{\rm ext}$, exact electron energy conservation requires
     $$\Delta\!\left(\frac{5}{2} k_B T_e + \frac{q_{eR}}{n_e v_R}\right)_{r_1}^{r_2} - \int_{r_1}^{r_2}\frac{Q_e^{\rm ext}}{n_e v_R}\,dr = +e\Delta\Phi_E(r_1\to r_2) = +\int_{r_1}^{r_2}\frac{\gamma_e}{\gamma_e - 1} k_B\,dT_e.$$
     When sub-adiabatic electron cooling ($\gamma_e \approx 1.23\text{--}1.28$, directly confirmed here as $\gamma_e = 1.232$ from 59,254 live PSP SQTN samples) is sustained by coronal heat conduction ($Q_e^{\rm ext}\approx 0$), the omitted specific heat-flux drop is $(\frac{\gamma_e}{\gamma_e-1} - \frac{5}{2}) k_B \Delta T_e = 2.07\,k_B \Delta T_e$ at $\gamma_e=1.28$ ($2.85\,k_B\Delta T_e$ at $\gamma_e=1.23$)—i.e., **83%–114% of the ideal electron enthalpy drop**, not the 20% assumed in Dakeyo et al. (2026, Sec. 4.3), where Halekas et al. (2023)'s $\Phi_E$ already includes heat-flux-supported ambipolar coupling.
   - **Exact Gyrotropic (CGL) Enthalpy & Sign Audit**: For radial bulk flow at Parker angle $\theta_{BR}$, exact gyrotropic enthalpy shifts isotropic $\frac{5}{2}k_B T_{\rm iso}$ by $(\cos^2\theta_{BR} - \frac{1}{3}) k_B (T_\parallel - T_\perp)$, reducing inner-heliosphere proton enthalpy by $15\text{--}42\text{ eV}$ where $T_\perp > T_\parallel$. We also verify symbolically that mean Parker-spiral radial Poynting flux $S_{0R} = +B_{0T}^2 v_{0R}/\mu_0 > 0$, confirming the minus sign in Dakeyo et al. (2026, Eq. 36) is a typographical discrepancy relative to their Eq. (27).
   - **Favre Mass-Flux Aggregation Identity**: Only the mass-flux-weighted energy $\widetilde{E}_{\rm tot} = \langle U_R\rangle/\langle \rho v_R\rangle$ is conserved across an ensemble of steady flux tubes; unweighted bin-mean plug-in $E_k^{\rm plug} = \frac{1}{2}m\langle v_R\rangle^2$ differs by $\frac{1}{2}m[\mathrm{Var}(v_R) + \mathrm{Cov}(\rho v_R, v_R^2)/\langle\rho v_R\rangle]$.

2. **Resolution & Causal Decomposition of the Dakeyo et al. (2026) $+56\%$ Energy Imbalance (Part B)**:
   - **No systematic missing energy in individual mapped flux tubes**: Across **10 unipolar, polarity-verified PSP–SolO conjunction streams** ($13.3\text{--}206.4\,R_\odot$, 2021–2024; 3 benchmark E11 streams + 7 new streams with live PSP SQTN $T_e$), the exact CGL + thermodynamic-$q_e$ total specific energy change has **ensemble mean $+3.1\% \pm 4.5\%$ (median $+4.2\%$)**—statistically consistent with exact conservation ($0.7\sigma$). For the 7 strictly 1D-flux-tube streams ($0.80 \le f_{\rm mass}/f_{\rm mag} \le 1.25$), the mean is $+5.8\% \pm 5.8\%$ (median $+8.4\%$). In the benchmark Feb 2022 slow HCS-adjacent stream (`E11_slow_HCS`), we reproduce Dakeyo et al. (2026) App. D's $+55.6\% \pm 2.3\%$ (vs $+55\% \pm 18\%$) under their ideal-gas formula and show that including thermodynamic $q_e$ immediately halves the residual to $+24.5\% \pm 1.9\%$, while the 4 slow non-Alfvénic conjunction streams overall average $-1.7\% \pm 9.0\%$ (median $-8.3\%$).
   - **No radial energy creation within either spacecraft individually**: On our high-cadence 20-bin statistical dataset (5,045 adaptive-$\tau_{\rm inj}$ windows from 59 PSP `mag4` days + 76 SolO days), PSP alone ($12.5\text{--}41.6\,R_\odot$, where $v_R$ accelerates by $+29.2\%$) has $E_{\rm tot}^{\rm exact+qe} \propto r^{-0.075 \pm 0.135}$ ($-8.6\%$; live-SQTN-only $11.4\text{--}52.0\,R_\odot$: $r^{-0.178 \pm 0.154}$), and SolO alone ($62.4\text{--}208.8\,R_\odot$) has $E_{\rm tot}^{\rm exact+qe} \propto r^{-0.003 \pm 0.109}$ ($-0.4\%$, Favre $r^{+0.034 \pm 0.122}$).
   - **Exact causal breakdown of the stitched $+68.4\% \pm 20.3\%$ ($r^{+0.185 \pm 0.042}$) statistical slope**:
     1. *Bin-level Jensen plug-in bias*: $-13.3\text{ pp}$ (`+68.4% -> +55.1%`).
     2. *Exact point-by-point nonlinear $K_R + S_R$ vs Dakeyo WKB $E_{w2}$*: $-0.1\text{ pp}$ (`+55.1% -> +55.0%`), empirically confirming our Walén Cancellation Theorem.
     3. *Exact CGL anisotropic proton enthalpy*: $+1.9\text{ pp}$ (`+55.0% -> +56.9%`).
     4. *Thermodynamic electron heat flux $q_e$*: **$-18.5\text{ pp}$** at $\gamma_e=1.28$ (`+56.9% -> +38.3% ± 15.3%`, endpoint `+18.1%`) and **$-24.4\text{ pp}$** at live-SQTN $\gamma_e=1.23$ (`+32.5%`).
     5. *SIR compression & Favre covariance flip*: Filtering high-compression SIRs ($F_{\rm mass} > 1.5\times$ median) reduces the stitched imbalance further to **`+22.4% ± 14.6%`** (`+28.4% ± 15.3%` Favre, within $1.5\text{--}1.8\sigma$ of zero). In the full 6-year (2020–2025) COHO1HR mission dataset ($>38,000$ valid plasma+mag hours), $\frac{1}{2}m\,\mathrm{Cov}(n v_R, v_R^2)/\langle n v_R\rangle$ flips sign from $-102.6\text{ eV}$ at PSP ($45\text{--}58\,R_\odot$, dense slow wind) to $+5.9\text{ eV}$ at SolO ($115\text{--}145\,R_\odot$, SIR-compressed fast leading edges), injecting $+108\text{ eV}$ into unstratified Favre kinetic energy.
     6. *Mission-boundary sampling step ($42 \to 62\,R_\odot$)*: Allowing a single PSP$\to$SolO population-sampling offset $\Delta_{\rm SC}$ in $\ln E_{\rm tot} = a_0 + p\ln r + \Delta_{\rm SC}\mathbf{1}_{\rm SolO}$ drives the common radial slope to **$p = -0.031 \pm 0.083$** (20-bin OLS SE; $-8.0\%$ over $14\text{--}203\,R_\odot$; Favre $p = -0.019 \pm 0.096$, $-4.9\%$), with step $\Delta_{\rm SC} = +35.5\% \pm 20.7\%$ ($F=3.96, p=0.063$; Favre $+46.0\%\pm 26.0\%, F=4.51, p=0.049$)—echoed in the 6-year COHO1HR dataset where `frac(V > 450 km/s)` jumps from $1.1\%\text{--}20.6\%$ on PSP ($14\text{--}58\,R_\odot$) to $28.8\%\text{--}38.0\%$ on SolO ($58\text{--}215\,R_\odot$).
     7. *Instrument cadence warning*: Using 1-min MAG on PSP misses 39% of $E_{w2}$ ($87.3 \to 144.2\text{ eV}$ average; up to $+260\text{ eV}$ at perihelion), yielding unphysical $r_A=1.37$ (vs $0.729$ at 4 Sa/cyc) and inflating $\Delta E_{\rm tot}$ by $+14.5\text{ pp}$; conversely, 1-min MAG at SolO ($64\text{--}131\,R_\odot$) agrees with 8-Hz `rtn-normal` MAG to $\le 0.26\%$ in $E_{\rm tot}$.

3. **Quantitative Partition Between Particle Heating and Bulk Acceleration ($13\text{--}206\,R_\odot$)**:
   - **Bulk acceleration takes 80–92% of total proton energization outside $13\,R_\odot$** across every stream regime (slow non-Alfvénic: $85.9\%$ accel / $14.1\%$ heating; slow Alfvénic: $84.3\%$ / $15.7\%$; fast: $85.2\%$ / $14.8\%$), while total proton heating $H_p$ scales strongly with wind speed ($15\text{--}57\text{ eV}$ in slow streams, $66\text{--}114\text{ eV}$ in slow Alfvénic, $74\text{--}152\text{ eV}$ in fast streams).
   - **Perpendicular-dominated proton heating across all 10/10 mapped streams**: Perpendicular CGL heating $H_{\perp p} = \int k_B T_\perp d\ln(T_\perp/B)$ supplies **71.4%–110.7% (mean 90.8%)** of proton heating across the 10 streams, while $H_{\parallel p} = \int \frac{1}{2}k_B T_\parallel d\ln(T_\parallel B^2/n^2)$ lies in $[-12, +13]\text{ eV}$. Statistically across $12.5\text{--}208.8\,R_\odot$, $T_{\parallel p} \propto r^{-0.455 \pm 0.046}$ is slightly steeper than near-Sun radial CGL adiabatic $n^2/B^2 \sim r^{-0.34}$ (requiring near-zero parallel heating), whereas $T_{\perp p} \propto r^{-0.684 \pm 0.042}$ strongly departs from $B \propto r^{-2}\text{ to }r^{-1.7}$.
   - **Acceleration driver transition & wave-damping match**: Under the 1D field-aligned CGL momentum integral, thermal pressure work ($W_{P_e} = 100\text{--}229\text{ eV}$, $W_{P_p} = 82\text{--}138\text{ eV}$) dominates slow non-Alfvénic acceleration (66–119% of $\Delta E_{\rm mech}$), while both wave pressure work ($W_w = 233\text{--}340\text{ eV}$, 33–57% of $\Delta E_{\rm mech}$) and anisotropic proton pressure + outward mirror-force work ($W_{P_p} = 165\text{--}303\text{ eV}$, 27–50% of $\Delta E_{\rm mech}$) drive fast streams (bringing 1D mechanical momentum closure to 92–104% on `E10_fast`, `E12_fast_interm`, and `E15_fast_alfvenic`), and slow Alfvénic streams exhibit a hybrid drive ($W_{P_e} = 86\text{--}138\text{ eV}$, $W_{P_p} = 87\text{--}209\text{ eV}$, $W_w = 118\text{--}148\text{ eV}$). In fast streams, wave energy dissipation $D_w = -\Delta E_w - W_w$ ($77\text{--}298\text{ eV}$) quantitatively matches proton heating $H_p$ ($0.69\text{--}2.31\times$, median $1.16\times$; $0.61\text{--}2.31\times$, median $0.94\times$ across all 6 fast + slow-Alfvénic streams), whereas both $D_w$ and $H_p$ drop sharply together in slow non-Alfvénic streams.

---

## 2. Exact Theoretical Identities (Part A)

All five identities below are verified symbolically in `submission/PC-000993/theory_identities.py` (`sympy`) and numerically on an exact-conservation synthetic 3-stream wind model (`theory_identities_results.json`).

### Identity 1: Exact Gyrotropic (CGL) Enthalpy Flux
From the exact second velocity moment of the Vlasov equation with gyrotropic pressure tensor $\mathbf{P}_s = P_{\perp s}\mathbf{I} + (P_{\parallel s}-P_{\perp s})\hat{\mathbf{b}}\hat{\mathbf{b}}$ and internal energy density $u_{{\rm int},s} = \frac{1}{2}P_{\parallel s} + P_{\perp s}$, the radial enthalpy flux $\mathbf{U}_{H,s}\cdot\hat{\mathbf{r}} = (u_{{\rm int},s}\mathbf{v}_s + \mathbf{P}_s\cdot\mathbf{v}_s)\cdot\hat{\mathbf{r}}$ is
$$U_{H,s,R} = \left(\frac{1}{2}P_{\parallel s} + 2P_{\perp s}\right)v_{sR} + (P_{\parallel s}-P_{\perp s})(\mathbf{v}_s\cdot\hat{\mathbf{b}})\hat{b}_R.$$
For radial bulk flow ($\mathbf{v}_s = v_{sR}\hat{\mathbf{r}}$, $\hat{b}_R = \cos\theta_{BR}$) and $P_{{\rm iso},s} = (P_{\parallel s} + 2P_{\perp s})/3$:
$$U_{H,s,R} - \frac{5}{2}P_{{\rm iso},s} v_{sR} = \left(\cos^2\theta_{BR} - \frac{1}{3}\right)(P_{\parallel s} - P_{\perp s}) v_{sR}.$$
Limiting checks (all verified symbolically): isotropic ($P_\parallel=P_\perp$) $\to \frac{5}{2}P v_R$; field-aligned ($\theta_{BR}=0$) $\to (\frac{3}{2}P_\parallel + P_\perp)v_R$ (matching Halekas et al. 2023, Eq. 1); perpendicular ($\theta_{BR}=\pi/2$) $\to (\frac{1}{2}P_\parallel + 2P_\perp)v_R$. Near PSP perihelion ($\theta_{BR} \approx 0$, $T_{\perp p} > T_{\parallel p}$), isotropic $\frac{5}{2}k_B T_p$ **overestimates** true proton enthalpy by $\frac{2}{3}k_B(T_\perp - T_\parallel)$ (observed $-15$ to $-42\text{ eV}$).

### Identity 2: Exact CGL Double-Adiabatic Heating Rates
Along a steady flux tube ($n v_R A = \text{const}$), the specific parallel and perpendicular heating rates per unit radial distance are
$$q_{\parallel s} = \frac{1}{2}k_B T_{\parallel s}\frac{d}{dr}\ln\!\left(\frac{T_{\parallel s} B^2}{n^2}\right), \qquad q_{\perp s} = k_B T_{\perp s}\frac{d}{dr}\ln\!\left(\frac{T_{\perp s}}{B}\right),$$
whose exact sum satisfies
$$q_{\parallel s} + q_{\perp s} = \frac{1}{2}k_B\frac{dT_{\parallel s}}{dr} + k_B\frac{dT_{\perp s}}{dr} - k_B T_{\parallel s}\frac{d\ln n}{dr} + k_B(T_{\parallel s} - T_{\perp s})\frac{d\ln B}{dr},$$
reducing identically to the isotropic first law $\frac{3}{2}k_B dT/dr - k_B T d\ln n/dr$ when $T_\parallel = T_\perp = T$. Between two radii $r_1, r_2$ with power-law profiles, $\int_{r_1}^{r_2} T\,d\ln X = T_{\rm lm}\ln(X_2/X_1)$ where $T_{\rm lm} = (T_2-T_1)/\ln(T_2/T_1)$ is the exact logarithmic mean.

### Identity 3: Exact Electron Heat-Flux / Polytropic / Ambipolar Equivalence
For quasi-neutral steady radial electron flow ($n_e v_R A = \text{const}$, $m_e \ll m_p$, isotropic $P_e = n_e k_B T_e$ with local polytropic index $\gamma_e(r) \equiv 1 + d\ln T_e/d\ln n_e$), combining electron momentum ($e E_R = -\frac{1}{n_e}dP_e/dr$) and steady electron energy conservation ($\frac{1}{A}\frac{d}{dr}[A(n_e v_R \frac{5}{2}k_B T_e + q_{eR})] = v_R \frac{dP_e}{dr} + Q_e^{\rm ext}$) yields the exact identity
$$-\frac{1}{n_e v_R A}\frac{d}{dr}(A q_{eR}) + \frac{Q_e^{\rm ext}}{n_e v_R} = -\frac{d}{dr}\!\left[\left(\frac{\gamma_e}{\gamma_e-1} - \frac{5}{2}\right)k_B T_e\right].$$
| $\gamma_e$ | Ambipolar $\frac{\gamma_e}{\gamma_e-1}$ | Omitted $q_e$ coeff $(\frac{\gamma_e}{\gamma_e-1}-\frac{5}{2})$ | Ratio $\Delta q_e / \Delta E_{He}^{\rm ideal}$ | Ratio $\Delta q_e / e\Delta\Phi_E$ |
|---:|---:|---:|---:|---:|
| 1.160 (Rivera+25 slow fit) | 7.250 | 4.750 | 1.900 | 0.655 |
| 1.230 (live SQTN all / Dakeyo+22) | 5.348 | 2.848 | 1.139 | 0.533 |
| 1.250 | 5.000 | 2.500 | 1.000 | 0.500 |
| 1.280 (Dakeyo+26 mean) | 4.571 | 2.071 | 0.829 | 0.453 |
| 1.330 | 4.030 | 1.530 | 0.612 | 0.380 |
| 1.667 (adiabatic) | 2.500 | 0.000 | 0.000 | 0.000 |

**Diagnosis of Dakeyo et al. (2026, Sec. 4.3)**: Because Halekas et al. (2023)'s sunward-cutoff potential $e\Phi_E \approx \frac{2+\alpha}{\alpha}k_B T_e = \frac{\gamma_e}{\gamma_e-1}k_B T_e$ *already incorporates* the heat-flux-maintained non-adiabatic electron pressure gradient, scaling Dakeyo's ideal $\frac{5}{2}k_B T_e$ by $q_e/\Phi_E \sim 0.2$ undercounts the true heat-flux drop needed to maintain $\gamma_e=1.28$ by a factor of **4.1$\times$** ($0.20$ vs $0.829$). Conversely, if actual $q_{eR}/(n_e v_R)$ drops by less than $2.07\,k_B\Delta T_e$, then external volumetric electron heating $\int (Q_e^{\rm ext}/n_e v_R)\,dr > 0$ is thermodynamically mandatory.

### Identity 4: Exact Nonlinear Kinetic + Poynting Decomposition & Generalized Constant-$|B|$ Walén Cancellation Theorem
Decomposing $\mathbf{v} = \mathbf{v}_0 + \delta\mathbf{v}$, $\mathbf{B} = \mathbf{B}_0 + \delta\mathbf{B}$ at constant $\rho_0$ (with $\langle\delta X\rangle=0$), the exact radial kinetic + Poynting flux contains four terms omitted in Dakeyo et al. (2026, Eqs. 22 & 28):
- Longitudinal Reynolds kinetic flux: $K_{2R}^{\rm Rey} = \rho_0\langle(\mathbf{v}_0\cdot\delta\mathbf{v})\delta v_R\rangle$,
- Third-order kinetic skewness flux: $K_{3R}^{\rm skew} = \frac{1}{2}\rho_0\langle|\delta\mathbf{v}|^2\delta v_R\rangle$,
- Longitudinal 2nd-order Poynting flux: $S_{2R}^{\rm long} = \mu_0^{-1}\langle 2(\mathbf{B}_0\cdot\delta\mathbf{B})\delta v_R - (\mathbf{v}_0\cdot\delta\mathbf{B})\delta B_R - (\delta\mathbf{v}\cdot\mathbf{B}_0)\delta B_R\rangle$,
- Cubic Poynting flux: $S_{3R} = \mu_0^{-1}\langle |\delta\mathbf{B}|^2\delta v_R - (\delta\mathbf{v}\cdot\delta\mathbf{B})\delta B_R\rangle$.
(We also verify $S_{0R} = [B_0^2 v_{0R} - (\mathbf{v}_0\cdot\mathbf{B}_0)B_{0R}]/\mu_0 = +B_{0T}^2 v_{0R}/\mu_0 > 0$ for a Parker spiral with radial flow, proving Dakeyo+26 Eq. 36's $-S_0\cdot\mathbf{u}_R$ sign is a typo relative to Eq. 27.)

For arbitrary-amplitude constant-$|\mathbf{B}|$ outward Alfvénic fluctuations ($\mathbf{b} = v_A(1-2z,\sin\alpha\cos\phi,\sin\alpha\sin\phi)$, $v_R = v_{\rm base} + 2\eta v_A z$, $\mathbf{v}_\perp = -\eta\mathbf{b}_\perp$ with Walén ratio $\eta = \sqrt{r_A}$ and $\langle z\rangle \le 1/2$):
$$\frac{S_R}{\rho_0} = 4 v_A^2 (v_{\rm base} + \eta v_A) z(1-z), \qquad \frac{K_R + S_R}{\rho_0} = \frac{1}{2}v_{\rm base}^3 + v_A(3\eta v_{\rm base}^2 + 4v_A v_{\rm base} + 2\eta^2 v_A v_{\rm base} + 4\eta v_A^2)z + 4v_A^2(\eta^2-1)(v_{\rm base}+\eta v_A)z^2 + 0\cdot z^3.$$
Taking the ensemble average over ANY deflection PDF $P(z)$ and subtracting Dakeyo's truncated flux $K_{0R} + \delta U_{2R}^{\rm Dak} = \rho_0[\frac{1}{2}v_{0R}^3 + (\frac{1}{2}\eta^2+1)\langle\delta b^2\rangle v_{0R} + \eta\langle\delta b^2\rangle b_{0R}]$ (using exact $\langle\delta b^2\rangle = 4 v_A^2(\langle z\rangle - \langle z\rangle^2)$), both the third central moment $\mu_3(z)$ and all mean-only $\langle z\rangle^2, \langle z\rangle^3$ terms vanish identically, leaving
$$\frac{\langle K_R + S_R\rangle - (K_{0R} + \delta U_{2R}^{\rm Dak})}{\rho_0} = 4 v_A^2 (r_A - 1)(v_{\rm base} + \sqrt{r_A}\,v_A)\,\mathrm{Var}(z).$$
For $r_A = 1$, the four individually huge nonlinear terms cancel **identically to zero** regardless of switchback amplitude or kurtosis; for magnetically dominated real solar wind ($r_A < 1$), the exact nonlinear flux is **strictly smaller** than Dakeyo's $E_{w2}$.

### Identity 5: Favre Mass-Flux Aggregation Bias & Synthetic Benchmark
For any collection of steady flux tubes with conserved $\sum_i A_i U_{R,i}$ and $\sum_i A_i \rho_i v_{R,i}$, the unique conserved specific energy is $\widetilde{E}_{\rm tot} = \langle U_R\rangle/\langle \rho v_R\rangle$, and its kinetic component relates to unweighted bin-mean plug-in $\frac{1}{2}m\langle v_R\rangle^2$ by
$$\widetilde{E}_k - \frac{1}{2}m\langle v_R\rangle^2 = \frac{1}{2}m\left[\mathrm{Var}(v_R) + \frac{\mathrm{Cov}(\rho v_R, v_R^2)}{\langle \rho v_R\rangle}\right].$$
On our 3-stream synthetic benchmark ($14\to 203\,R_\odot$, anisotropic $T_\parallel \neq T_\perp$, $\gamma_e \in [1.23, 1.30]$ sustained by $q_e$, finite-amplitude constant-$|B|$ switchbacks with $r_A=1$), exact Favre $\widetilde{E}_{\rm tot}(r)$ is conserved to **$6.14 \times 10^{-15}$** relative error, while applying Dakeyo+26's no-$q_e$ formula creates a spurious **$+14.01\%$** increase in the slow stream ($922.7\to 1051.9\text{ eV}$ vs exact $1102.2\text{ eV}$), $+2.67\%$ in slow Alfvénic, $+1.16\%$ in fast, and $+4.83\%$ in the unweighted plug-in mixture.

---

## 3. Live Multi-Spacecraft Observational Audit (Part B)

### 3.1 Datasets, Quality Filtering, & Live Electron Temperature Calibration
All raw CDFs and hourly ephemeris files were downloaded live from NASA SPDF (`https://spdf.gsfc.nasa.gov/pub/data/`) on 2026-12-27 and cached in `.tmp/PC-000993/`:
- **PSP**: 59 perihelion days spanning E4–E19 (2020–2024, $11.4\text{--}52.2\,R_\odot$): SWEAP SPAN-i L3 proton moments (`spi_sf00_l3_mom` v04, ~3.5–7 s, `VEL_RTN_SUN`, `DENS`, `TEMP`, 6-component `T_TENSOR_INST` verified `Txx;Tyy;Tzz;Txy;Txz;Tyz` with zero trace error, `MAGF_INST`, `SUN_DIST`), SPAN-i L3 alphas (`spi_sf0a_l3_mom` v04 on 12 conjunction days), FIELDS MAG L2 4 Sa/cyc (`mag_rtn_4_per_cycle`, ~0.22 s, all 59 days) and 1-min (`mag_rtn_1min`, cadence check), and FIELDS L3 SQTN (`sqtn_rfs_v1v2`, 47 days: `electron_density`, `electron_core_temperature`). Bad SPAN-i quality bits (0, 3, 10, 11) and severe FOV drops (`DENS < 0.1 * daily_median` or `< 0.15 * n_QTN`) are removed; density uses $\max(n_{\rm QTN}, n_{\rm SPANi})$ where QTN is present (Dakeyo+26 Fig. 1).
- **SolO**: 76 days evenly distributed across 2021–2024 ($62.4\text{--}215\,R_\odot$): SWA-PAS L2 ground moments (`pas-grnd-mom` v02/v03, 4 s, `quality_factor < 0.2`, 6-component `P_RTN` empirically verified `[RR,TT,NN,RT,RN,TN]` via deviatoric-eigenvector alignment $|\cos(\mathbf{P}_{\rm dev}\hat{\mathbf{b}},\hat{\mathbf{b}})| = 0.920$ vs $0.671/0.790$ for permutations), MAG L2 1-min (`rtn-normal-1-minute`, all 76 days) plus 8-Hz `rtn-normal` on 3 days for cadence verification, and SWA-HIS L3 10-min heavy-ion composition (`his-comp-10min` v04: `O7_O6_RATIO`, `FE_O_ABUN`, `QF==0`).
- **Ephemeris & 6-Year Mission Context**: PSP & SolO `coho1hr_magplasma` ASCII (2020–2025, 52,608 PSP + 51,624 SolO hours).
- **Live PSP SQTN Electron Calibration** ($N = 59,254$ subsampled points across 47 days, $11.4\text{--}52.2\,R_\odot$):
  $$T_e(r, v_R) = 389.9\,\left(\frac{r}{R_\odot}\right)^{-0.721}\!\left(\frac{v_R}{300\text{ km s}^{-1}}\right)^{+0.007}\text{ eV}\quad(\text{RMS fractional scatter } 13.1\%),$$
  with directly measured live polytropic index $\gamma_e = 1.232$ overall ($1.304$ for $v_R < 300\text{ km s}^{-1}$, $1.301$ for $v_R > 380\text{ km s}^{-1}$). Because SolO lacks direct L2 $T_e$ moments on SPDF, SolO $T_e$ in conjunctions uses stream-specific polytropic continuation $T_e(r_2) = T_e(r_1)(n_2/n_1)^{\gamma_e-1}$ with full sensitivity tested across $\gamma_e \in [1.20, 1.33]$, while statistical SolO bins use the live SQTN fit (and we also run a **PSP-only live-SQTN budget** with zero $T_e$ extrapolation).

### 3.2 Part B1: Ten Mapped PSP–SolO Conjunction Streams (2021–2024)
Using sidereal ballistic backmapping to $2.5\,R_\odot$ ($\Omega_{\rm sid} = 14.184^\circ\text{ d}^{-1}$, $|\Delta\lambda_{\rm HGI}| \le 4.7^\circ$, $|\Delta\phi_{\rm ss}| \le 9.6^\circ$, with 7/10 streams within $|\Delta\phi_{\rm ss}| < 3.0^\circ$ and 8/10 within $3.3^\circ$), we analyze **10 unipolar, polarity-verified (`pol=True`) conjunction streams** across 6 encounters: the 3 benchmark Feb 2022 (E11) streams of Rivera et al. (2024, 2025) (using their SPAN-e $T_e$ at PSP since SQTN is absent on 2022-02-25; note `E11_slow_alfvenic` uses the verified `20:30–22:15 UT` window matching Rivera+25 Table 2's $r=13.7\,R_\odot, v_p=311\text{ km s}^{-1}$) plus **7 new mapped streams** across E9, E10, E12, E15, E17, and E19—all with live PSP SQTN $T_e$ and sub-second 4 Sa/cyc PSP MAG.

#### Table 1: Conjunction Total Energy Conservation & Flux-Tube Verification (400-resample block bootstrap 1$\sigma$ uncertainties)
| Stream ID | Regime | $r_1\to r_2$ ($R_\odot$) | $\Delta\lambda / \Delta\phi_{\rm ss}$ ($^\circ$) | $v_{R1}\to v_{R2}$ (km/s) | $f_{\rm mass}/f_{\rm mag}$ | $E_{\rm tot}^{\rm Dak}$ (eV) | $\Delta E^{\rm Dak}$ (%) | $E_{\rm tot}^{\rm exact+qe}$ (eV) | $\Delta E^{\rm exact+qe}$ (%) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `E11_slow_HCS`* | slow non-Alf | $13.4\to 124.7$ | $-0.6 / +1.7$ | $249\to 381$ | 0.89 | $537\to 836$ | $+55.6\pm 2.3$ | $723\to 900$ | **$+24.5\pm 1.9$** |
| `E11_slow_alfvenic`* | slow Alf | $13.7\to 131.2$ | $0.0 / +0.4$ | $308\to 453$ | 0.85 | $943\to 1192$ | $+26.4\pm 7.0$ | $1026\to 1240$ | **$+20.8\pm 6.4$** |
| `E11_fast`* | fast | $13.3\to 127.3$ | $-0.2 / -0.4$ | $383\to 513$ | 0.82 | $1681\to 1465$ | $-12.9\pm 9.0$ | $1703\to 1482$ | **$-13.0\pm 8.8$** |
| `E9_very_slow` | slow non-Alf | $29.8\to 146.2$ | $-0.2 / -9.6$ | $254\to 302$ | 0.46 | $487\to 528$ | $+8.5\pm 3.5$ | $590\to 561$ | **$-5.0\pm 2.8$** |
| `E10_fast` | fast | $22.6\to 206.4$ | $+0.6 / +3.2$ | $484\to 630$ | 0.48 | $1859\to 2164$ | $+16.4\pm 3.7$ | $2046\to 2186$ | **$+6.8\pm 3.4$** |
| `E12_fast_interm` | fast | $26.5\to 202.1$ | $+0.4 / +6.6$ | $378\to 501$ | 0.93 | $1323\to 1414$ | $+6.9\pm 2.3$ | $1271\to 1442$ | **$+13.5\pm 2.7$** |
| `E15_fast_alfvenic` | fast | $13.5\to 114.0$ | $-2.4 / -1.0$ | $379\to 534$ | 0.83 | $1551\to 1651$ | $+6.4\pm 6.7$ | $1664\to 1689$ | **$+1.5\pm 6.0$** |
| `E17_slow` | slow non-Alf | $15.0\to 70.8$ | $-4.7 / -2.7$ | $294\to 348$ | 1.24 | $803\to 747$ | $-7.0\pm 4.5$ | $952\to 811$ | **$-14.8\pm 3.7$** |
| `E19_slow` | slow non-Alf | $20.1\to 62.5$ | $-3.0 / +1.1$ | $288\to 342$ | 1.39 | $789\to 729$ | $-7.7\pm 3.7$ | $896\to 792$ | **$-11.6\pm 3.2$** |
| `E19_alfvenic_slow` | slow Alf | $23.1\to 64.5$ | $-4.3 / -1.5$ | $396\to 467$ | 0.96 | $1182\to 1329$ | $+12.4\pm 4.1$ | $1270\to 1376$ | **$+8.4\pm 3.9$** |
| **All 10 mean $\pm$ SE** | **all** | $13\text{--}206$ | $\le 4.7 / \le 9.6$ | — | med 0.87 | — | $+10.5\pm 6.3$ | — | **$+3.1\pm 4.5$** (med $+4.2$) |
| **Strict 1D ($N=7$)** | $0.8\le f_m/f_B\le 1.25$ | $13\text{--}202$ | $\le 4.7 / \le 6.6$ | — | $0.82\text{--}1.24$ | — | $+12.5\pm 8.7$ | — | **$+5.8\pm 5.8$** (med $+8.4$) |

\*Benchmark E11 SolO HIS composition confirms distinct coronal sources: `E11_slow_HCS` $\mathrm{O}^{7+}/\mathrm{O}^{6+} = 0.188$, `E11_slow_alfvenic` $0.046$, `E11_fast` $0.066$ (matching Rivera+25 Sec. 2.4). Note that in `E11_slow_HCS` the 40-min bulk-window $\sigma_c = +0.95$ reflects post-HCS ramp covariance while its wave energy $E_{w2}=85\text{ eV}$ is $7.8\times$ smaller than `E11_fast` ($664\text{ eV}$). Sensitivity over $\gamma_e \in [1.20, 1.33]$ shifts `E11_slow_HCS` across $+22.1\%\text{ to }+31.4\%$, `E9_very_slow` across $-5.5\%\text{ to }-4.2\%$, and `E15_fast_alfvenic` across $+0.5\%\text{ to }+2.1\%$. On our polarity-verified PSP-only Fast Radial Scan with direct live SQTN $T_e$ at both radii (`FRS_E12_alfvenic_slow`, $21.2\to 43.6\,R_\odot$, $v_R=328\to 401\text{ km s}^{-1}$, $T_e = 46.1\to 26.7\text{ eV}$, directly measured $\gamma_e = 1.37$, $f_m=0.86, f_B=0.99$), $\Delta E^{\rm exact+qe} = +15.3\%$ (while two other candidate FRS scans failed 1D flux-tube/polarity checks and are excluded from headline claims).

#### Table 2: Exact Particle-Heating vs. Bulk-Acceleration Partition Across All 10 Mapped Streams (1D field-aligned $\theta_{BR}\approx 0$ CGL momentum integral; eV per proton-electron pair)
| Stream ID | Regime | $\Delta E_{\rm mech}$ | $W_{P_e}$ (ambip.) | $W_{P_p}$ (CGL) | $W_w$ (wave) | $H_{\parallel p}$ | $H_{\perp p}$ | $H_p^{\rm tot}$ | $D_w$ (dissip.) | $H_e^{\rm req}$ | Accel % / Heat % |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `E11_slow_HCS` | slow | $+556$ | $+229$ | $+138$ | $+49$ | $-1$ | $+58$ | $+57$ | $+27$ | $+122$ | **90.7 / 9.3** |
| `E9_very_slow` | slow | $+168$ | $+100$ | $+82$ | $+46$ | $+4$ | $+11$ | $+15$ | $-11$ | $+50$ | **91.7 / 8.3** |
| `E17_slow` | slow | $+229$ | $+155$ | $+118$ | $+135$ | $+8$ | $+46$ | $+54$ | $+52$ | $+77$ | **81.1 / 18.9** |
| `E19_slow` | slow | $+204$ | $+112$ | $+91$ | $+131$ | $+12$ | $+39$ | $+51$ | $+60$ | $+56$ | **80.0 / 20.0** |
| `E11_slow_alfvenic` | SASW | $+667$ | $+138$ | $+209$ | $+148$ | $+10$ | $+104$ | $+114$ | $+82$ | $+74$ | **85.4 / 14.6** |
| `E19_alfvenic_slow` | SASW | $+325$ | $+86$ | $+87$ | $+118$ | $+13$ | $+52$ | $+66$ | $+40$ | $+39$ | **83.2 / 16.8** |
| `E11_fast` | fast | $+601$ | $+98$ | $+303$ | $+340$ | $-6$ | $+135$ | $+129$ | $+298$ | $+45$ | **82.4 / 17.6** |
| `E10_fast` | fast | $+698$ | $+136$ | $+290$ | $+233$ | $-12$ | $+124$ | $+112$ | $+77$ | $+62$ | **86.2 / 13.8** |
| `E12_fast_interm` | fast | $+604$ | $+125$ | $+165$ | $+266$ | $+7$ | $+66$ | $+74$ | $+85$ | $+57$ | **89.1 / 10.9** |
| `E15_fast_alfvenic` | fast | $+747$ | $+197$ | $+292$ | $+290$ | $+8$ | $+144$ | $+152$ | $+177$ | $+89$ | **83.1 / 16.9** |

Key physical findings from Table 2:
- **Acceleration-dominated outer-heliospheric proton budget**: Outside $13\,R_\odot$, $80.0\%\text{--}91.7\%$ (regime means: slow $85.9\%$, SASW $84.3\%$, fast $85.2\%$) of total proton energization ($\Delta E_{\rm mech} + H_p^{\rm tot}$) goes into mechanical work ($\Delta E_k + \Delta E_g$), and $8.3\%\text{--}20.0\%$ into proton heating.
- **Perpendicular-dominated proton heating across all 10/10 streams**: $H_{\perp p}/H_p^{\rm tot}$ spans $71.4\%\text{--}110.7\%$ (10-stream mean $90.8\%$; regime means: slow $84.1\%$, SASW $85.6\%$, fast $100.1\%$, with slight parallel cooling in `E11_fast` and `E10_fast`), quantitatively driven by $T_{\parallel p}\propto r^{-0.455}$ lying near radial CGL adiabatic $n^2/B^2\sim r^{-0.34}$ while $T_{\perp p}\propto r^{-0.684}$ strongly exceeds $B\propto r^{-2\text{ to }-1.7}$.
- **Momentum-driver shift, outward mirror-force role, & wave dissipation closure**: Under the 1D field-aligned CGL momentum integral ($W_{P_p} = -\int[dT_\parallel + T_\parallel d\ln n - (T_\parallel - T_\perp)d\ln B]$), thermal pressure ($W_{P_e}+W_{P_p}$) drives slow non-Alfvénic wind, while in fast streams anisotropic proton pressure + outward mirror work ($W_{P_p} = 165\text{--}303\text{ eV}$, boosted by $T_\perp > T_\parallel$ in the expanding magnetic field!) is comparable to wave pressure ($W_w = 233\text{--}340\text{ eV}$), bringing total mechanical work ($W_{P_e}+W_{P_p}+W_w$) to $92\%\text{--}104\%$ of $\Delta E_{\rm mech}$ in `E10_fast`, `E12_fast_interm`, and `E15_fast_alfvenic` (and improving closure across 7/10 streams). Wave dissipation $D_w = -\Delta E_w - W_w$ quantitatively powers perpendicular proton heating $H_p$ in fast streams ($D_w/H_p = 0.69\text{--}2.31$, median $1.16$; across all 6 fast + slow-Alfvénic streams: $0.61\text{--}2.31$, median $0.94$).

### 3.3 Part B2: Statistical Radial Budget ($11\text{--}215\,R_\odot$) & Causal Decomposition of Dakeyo et al. (2026)

Across 5,045 adaptive-$\tau_{\rm inj}$ windows (4,198 PSP `mag4` + 847 SolO, kurtosis-filtered $-1 \le \kappa_E \le 2.7$ per Dakeyo+26 App. A.2, 20 equal-count bins), radial profiles reproduce literature scalings: $n\propto r^{-2.17\pm 0.05}$, $T_p\propto r^{-0.61\pm 0.04}$, $T_{\parallel p}\propto r^{-0.455\pm 0.046}$, $T_{\perp p}\propto r^{-0.684\pm 0.042}$, $T_e\propto r^{-0.724\pm 0.002}$, $v_R\propto r^{+0.206\pm 0.023}$, with physical Alfvén ratios $r_A = 0.729$ (PSP `mag4`) and $0.822$ (SolO).

#### Table 3: Step-by-Step Causal Decomposition of the Stitched PSP+SolO Energy Slope (20 bins; Cols 3–4: 300-resample day-blocked bootstrap SEs; Cols 5–8: 20-bin OLS SEs & F-test p-values from `extra_diagnostics.py`)
| Stage | Formulation / Dataset | Stitched $p$ (boot) | Stitched $\Delta E_{\rm fit}$ (%, boot) | Common $p$ w/ SC Step (OLS) | PSP$\to$SolO Step $\Delta_{\rm SC}$ (%, OLS) | PSP-only $p$ (OLS) | SolO-only $p$ (OLS) |
|---|---|---:|---:|---:|---:|---:|---:|
| 0 | Dakeyo unweighted plug-in ($\gamma_e=5/3$, no $q_e$) | $+0.1849\pm 0.0423$ | $+68.4\pm 20.3$ | $+0.028\pm 0.091$ | $+38.6\pm 23.3$ ($F=3.79, p=0.068$) | $-0.001\pm 0.163$ | $+0.047\pm 0.107$ |
| 0b | Window-mean Dakeyo (removes bin Jensen bias) | $+0.1557\pm 0.0429$ | $+55.1\pm 18.9$ | $-0.002\pm 0.089$ | $+38.7\pm 22.9$ ($F=3.91, p=0.065$) | $-0.029\pm 0.153$ | $+0.016\pm 0.113$ |
| 1 | + Exact point-by-point $K_R + S_R$ (Walén test) | $+0.1555\pm 0.0430$ | $+55.0\pm 19.0$ | — | — | — | — |
| 2 | + Exact CGL anisotropic proton enthalpy | $+0.1597\pm 0.0425$ | $+56.9\pm 19.0$ | $+0.003\pm 0.088$ | $+38.5\pm 22.5$ ($F=4.00, p=0.062$) | $-0.014\pm 0.149$ | $+0.014\pm 0.112$ |
| 3 | + Thermodynamic electron heat flux $q_e$ ($\gamma_e=1.28$) | $+0.1151\pm 0.0391$ | **$+38.3\pm 15.3$** | **$-0.031\pm 0.083$** | $+35.5\pm 20.7$ ($F=3.96, p=0.063$) | **$-0.075\pm 0.135$** | **$-0.003\pm 0.109$** |
| 4 | + Favre mass-flux weighting (includes SIRs) | $+0.1630\pm 0.0383$ | $+58.3\pm 16.5$ | **$-0.019\pm 0.096$** | $+46.0\pm 26.0$ ($F=4.51, p=0.049$) | **$-0.100\pm 0.160$** | **$+0.034\pm 0.122$** |
| 4b | **No SIR compression** ($F_{\rm mass}\le 1.5\times$ med, Stage 3 / 4) | — | **$+22.4\pm 14.6$ / $+28.4\pm 15.3$** | — | — | — | — |
| 5 | **PSP-only live SQTN** ($11.4\text{--}52.0\,R_\odot$, $N=3,091$, zero $T_e$ extrap.) | $-0.1776\pm 0.1543$ | **$-18.8\pm 14.2$** (Favre $-22.0\pm 13.7$) | — | — | $-0.178\pm 0.154$ (boot) | — |

**Full 6-Year (2020–2025) COHO1HR Mission Audit (`statistical_budget_results.json`)**: Independently confirming the mission-boundary sampling jump and SIR covariance flip across all 6 mission years ($3,374$ valid PSP hours $<58\,R_\odot$ and $34,684$ valid SolO hours $>58\,R_\odot$):
- Across the $50.5\to 71.5\,R_\odot$ boundary, $\langle v_R\rangle$ jumps from $360.7$ to $402.1\text{ km s}^{-1}$ and `frac(V > 450 km/s)` jumps from $1.1\%$ ($14\text{--}25\,R_\odot$) and $20.6\%$ ($45\text{--}58\,R_\odot$) on PSP to $28.8\%\text{--}38.0\%$ on SolO ($58\text{--}215\,R_\odot$).
- The exact Favre mass-flux covariance $\frac{1}{2}m\,\mathrm{Cov}(n v_R, v_R^2)/\langle n v_R\rangle$ flips monotonically from $-5.6, -19.7, -52.9, -102.6\text{ eV}$ on PSP ($14\text{--}58\,R_\odot$) through $-39.1, -17.4\text{ eV}$ ($58\text{--}115\,R_\odot$) to $+5.9, +5.2, +2.1\text{ eV}$ on SolO ($115\text{--}215\,R_\odot$), proving that SIR compression at $0.5\text{--}1\text{ au}$ biases unstratified Favre kinetic energy upward by $\sim 108\text{ eV}$!

### 3.4 Convergence & Sensitivity Tables

#### Table 4: Cadence, Averaging Window ($\tau$), Bin-Resolution ($N_{\rm bins}$), $\gamma_e$, and Calibration Convergence
| Test Family | Setting | Key Diagnostic | Dakeyo Plug-in $\Delta E$ | Exact+qe (Unw) $\Delta E$ | Exact+qe (Favre) $\Delta E$ |
|---|---|---|---:|---:|---:|
| **PSP Cadence** (59 days) | `mag1m` (60 s) | $r_A=1.37$, $\langle E_{w2}\rangle=87.3\text{ eV}$ | $+89.9\%$ | — | $+72.8\%$ |
| **PSP Cadence** (59 days) | **`mag4` (0.22 s $\to$ 3.5 s, headline)** | **$r_A=0.729$, $\langle E_{w2}\rangle=144.2\text{ eV}$** | **$+68.4\%$** | **$+38.3\%$** | **$+58.3\%$** |
| **SolO Cadence** (3 streams) | `mag1m` (60 s) vs `8-Hz rtn-normal` | $r=64.5, 124.7, 131.2\,R_\odot$ | — | — | $\Delta E_{\rm tot} = +0.26\%, +0.05\%, +0.19\%$ |
| **Window $\tau$** | $0.5\,\tau_{\rm inj}$ ($N=10,258$, finer than headline) | — | $+71.6\%$ | $+40.0\%$ | $+54.9\%$ |
| **Window $\tau$** | $1.0\,\tau_{\rm inj}$ ($N=5,045$, headline) | — | $+68.4\%$ | $+38.3\%$ | $+58.3\%$ |
| **Window $\tau$** | $2.0\,\tau_{\rm inj}$ ($N=2,469$) | — | $+65.5\%$ | $+36.7\%$ | $+57.1\%$ |
| **Window $\tau$** | Fixed 60 min ($N=2,459$) | — | $+64.6\%$ | $+37.5\%$ | $+52.9\%$ |
| **Radial Bins $N_{\rm bins}$** | 10 bins (5 PSP + 5 SolO) | — | $+65.8\%$ | $+37.1\%$ | $+59.1\%$ |
| **Radial Bins $N_{\rm bins}$** | 16 bins (8 + 8) | — | $+67.2\%$ | $+37.0\%$ | $+54.6\%$ |
| **Radial Bins $N_{\rm bins}$** | 20 bins (10 + 10, headline) | — | $+68.4\%$ | $+38.3\%$ | $+58.3\%$ |
| **Radial Bins $N_{\rm bins}$** | **30 bins (15 + 15, finer than headline)** | — | **$+70.0\%$** | **$+38.7\%$** | **$+53.5\%$** |
| **Electron $\gamma_e$** | $\gamma_e = 1.180$ | $c_q = 4.056$ | — | $+24.4\%$ | $+40.4\%$ |
| **Electron $\gamma_e$** | $\gamma_e = 1.230$ (live SQTN) | $c_q = 2.848$ | — | $+32.5\%$ | $+50.8\%$ |
| **Electron $\gamma_e$** | $\gamma_e = 1.280$ (Dakeyo+26) | $c_q = 2.071$ | — | $+38.3\%$ | $+58.3\%$ |
| **Electron $\gamma_e$** | $\gamma_e = 1.330$ | $c_q = 1.530$ | — | $+42.7\%$ | $+64.1\%$ |
| **Electron $\gamma_e$** | $\gamma_e = 5/3$ (adiabatic, $q_e=0$) | $c_q = 0.000$ | — | $+56.9\%$ | $+83.0\%$ |
| **Calibration** | Dakeyo $T_{zz}/2$ (`Eq. A1`, $N=4,897$) | — | $+81.6\%$ | — | $+60.9\%$ |
| **Calibration** | No kurtosis filter ($N=5,734$) | — | $+68.7\%$ | — | $+55.4\%$ |

All convergence parameters ($\tau$ down to $0.5\,\tau_{\rm inj}$, $N_{\rm bins}$ up to $30$, SolO 8-Hz MAG, and kurtosis/Tzz filters) agree within $\sim 3\text{--}5\text{ pp}$, well inside the $\pm 15\text{--}20\%$ day-blocked bootstrap uncertainty, whereas PSP MAG cadence (`mag1m` vs `mag4`) produces a large physical $14.5\text{ pp}$ shift confirming the necessity of sub-second PSP MAG.

---

## 4. Scope, Limitations, Weakest Step, & What Remains Open

- **Scope**: All observational claims apply specifically to the inner heliosphere ($r = 11.4\text{--}215\,R_\odot$) during solar-cycle-25 rising-to-maximum conditions (2020–2025) captured by PSP SPAN-i/FIELDS/SQTN and SolO PAS/MAG/HIS, and our analytical Walén theorem applies to incompressible constant-$|B|$ outward Alfvénic fluctuations with $\langle z\rangle \le 1/2$ about a radial mean field.
- **Weakest Step**: Solar Orbiter lacks public SPDF Level-2 electron temperature ($T_e$) and electron heat-flux ($q_e$) moment CDFs over 2021–2024; therefore, our SolO electron terms rely on polytropic continuation from live PSP SQTN $T_e$ (with sensitivity explicitly bounded across $\gamma_e \in [1.18, 1.33]$) and infer $q_e$ via steady thermodynamic consistency assuming $Q_e^{\rm ext} \approx 0$ rather than direct 3D VDF integration of $q_e$ at both spacecraft. (Mitigated partially by our PSP-only live-SQTN budget on $11.4\text{--}52.0\,R_\odot$ and direct-SQTN fast radial scan `FRS_E12`.)
- **What Remains Open**:
  1. Direct in situ measurement of electron heat flux $q_e(r)$ and core/halo/strahl $T_e(r)$ simultaneously at both PSP and SolO (e.g., via calibrated SWA-EAS 3D VDFs) to separate conductive heat-flux divergence $-\nabla\cdot\mathbf{q}_e$ from external volumetric electron heating $Q_e^{\rm ext}$ without assuming $Q_e^{\rm ext}=0$.
  2. Resolving the genuine $+24.5\%\pm 1.9\%$ residual remaining in the single HCS-adjacent slow stream `E11_slow_HCS` (and $+20.8\%\pm 6.4\%$ in `E11_slow_alfvenic`)—whether from non-radial pressure/stream-interaction work, unmeasured suprathermal electron heat flux, or slight latitudinal/stream-boundary mismatch.
  3. Extending the exact energy-flux and heating-vs-acceleration partition inward below PSP perihelion ($1\text{--}11\,R_\odot$) across the sonic and Alfvén critical surfaces, where the majority of initial coronal heating and acceleration takes place.

---

## 5. Reproduction Instructions & Code Inventory

All code and small summary data files live in `submission/PC-000993/` (raw SPDF CDFs cached in `.tmp/PC-000993/`):
- `theory_identities.py` $\to$ `theory_identities_results.json`: Symbolic SymPy verification of Identities 1–5 + synthetic 3-stream exact-conservation benchmark ($6.14\times 10^{-15}$).
- `cdf_loader.py`: Shared SPDF CDF reader, tensor-layout & quality-flag filters, and point-by-point nonlinear CGL + Dakeyo energy-flux calculator.
- `analyze_conjunctions.py` $\to$ `conjunction_budget_results.json`: Live PSP SQTN $T_e(r,v)$ fit, 10 mapped conjunctions + 3 FRS checks, 400-resample block bootstrap CIs, PSP `mag4` vs `mag1m` cadence check, and heating-vs-acceleration partition.
- `analyze_statistical_budget.py` $\to$ `statistical_budget_results.json`, `statistical_radial_bins.csv`: 59-day PSP `mag4` + 76-day SolO statistical 20-bin causal decomposition, PSP-only live-SQTN budget, SIR/wind-family stratification, convergence tables ($\tau$, $N_{\rm bins}$, cadence, $\gamma_e$, calibration), and 6-year COHO1HR mission audit.
- `extra_diagnostics.py` $\to$ `extra_diagnostics_results.json`: SolO 8-Hz `rtn-normal` vs 1-min cadence check, common-slope + PSP$\to$SolO boundary-step regression, and radial profile scalings.

**Exact run commands** (from workspace root ``, after downloading CDFs via `.tmp/PC-000993/download_cdfs.py`):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-000993/theory_identities.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 python3 submission/PC-000993/analyze_conjunctions.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 python3 submission/PC-000993/analyze_statistical_budget.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-000993/extra_diagnostics.py
```

---

## 6. References (Opened & Read Only)

- **Bourouaine, S., et al. (2024)**, ApJL 967, L19 (`arXiv:2403.17352`) — imbalanced Alfvén-wave turbulence proton heating in Alfvénic slow wind ($0.06\text{--}1\text{ au}$).
- **Chen, C. H. K., et al. (2021)**, A&A 650, L3 (`arXiv:2101.00246`) — PSP E4 near-Sun streamer-belt turbulence and wave energy flux deficit.
- **Dakeyo, J.-B., et al. (2026a)**, `arXiv:2605.01511` — PSP–SolO source alignment method (548 alignments, $+147\text{ km s}^{-1}$/decade speed gain).
- **Dakeyo, J.-B., et al. (2026b)**, ApJ 1012, 195, DOI `10.3847/1538-4357/aeb3ea` (`arXiv:2608.28873`) — statistical PSP+SolO ideal-MHD energy budget ($+56\%\pm 9\%$ increase, Appendix D re-normalization of Rivera+24/25).
- **Halekas, J. S., et al. (2023)**, ApJ 952, 26 (`arXiv:2305.13424`) — single-species proton energy budget with SPAN-e sunward-cutoff ambipolar potential and PSP fast radial scans ($13.3\text{--}100\,R_\odot$).
- **Rivera, Y. J., et al. (2024)**, Science 385, 962 (`arXiv:2409.00267`) — Feb 2022 PSP–SolO fast-wind conjunction energy budget.
- **Rivera, Y. J., et al. (2025)**, ApJ 980, 70 (`arXiv:2501.02163`) — Feb 2022 PSP–SolO slow and Alfvénic-slow conjunction energy budgets and two-fluid modeling.
- **Verscharen, D., Klein, K. G., & Maruca, B. A. (2019)**, Living Rev. Sol. Phys. 16:5 (`arXiv:1902.03448`, abstract) — multi-scale solar-wind heating and acceleration review.
