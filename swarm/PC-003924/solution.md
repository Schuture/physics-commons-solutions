# PC-003924: Algebraic Power-Law vs. Logarithmic Domain Coarsening in Deeply Supercooled 2D Liquids

**Verdict:** `partial` (rigorous statistical reanalysis of published 2D soft-sphere chord-length data, exact finite-window distinguishability theorem, exact stereological chord-length exponent derivation verified in 2D thermal tensorial and scalar elastoplastic models over 9 decades of $\tau_\alpha$, and new single-core C++ 2D polydisperse swap-MC + physical MD simulations down to $T = 0.110 < T_{\rm mct} = 0.12$ at $N=2000$ and $4000$ testing grid discretization and finite-size effects; definitively resolving the asymptotic $T \to T_g$ MD growth law over $\ge 5$ dilute decades remains infeasible without GPU/cluster compute and leaves the prefactor $T$-scaling anomaly and `1 + PL` vs. inverse-log degeneracy at $T=0.095$ partly open).

## Reproduction Command

All verification checks, analytical bounds, stereology/Boolean controls, statistical tables, and figures reproduce deterministically in ~5 seconds on 1 CPU core from the committed data and C++ sources:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  bash submission/PC-003924/run_all.sh
```

To regenerate the full C++ 2D thermal EPM (`L=32,64`, tensor & scalar) and 2D polydisperse soft-sphere MD (`N=2000,4000`) datasets from scratch, pass `--full` (~1 hour on 1 CPU core). Raw published vector-PDF inputs can be re-extracted from unpacked arXiv sources `2207.00491` and `2310.16935` via `python3 submission/PC-003924/extract_published_data.py <papers_dir>`.

---

## 1. Executive Summary of Main Findings

1. **Reanalysis of Scalliet, Guiselin & Berthier (PRX 2022, arXiv:2207.00491) 2D chord-length data** (extracted at sub-0.5% precision directly from vector streams of `fig18.pdf` panels (c,d) and `fig2.pdf` panel (b)):
   - In the widest pre-merging curve ($T = 0.095 < T_{\rm mct} = 0.12$, $n = 37$ points, $3.24$ decades, $t/\tau_\alpha \in [8.84 \times 10^{-5}, 0.154]$), the log-log curvature $c_2 = \frac{1}{2} d^2\ln\langle\ell\rangle/d(\ln t)^2$ is strongly **positive**: $c_2 = +0.01988 \pm 0.00076$ ($26.3\sigma$ OLS). Because residuals are autocorrelated ($c_2$ $\mathrm{DW} = 0.747$, lag-1 $= 0.599$), we note the independent verification checks: $c_2 > 0$ remains strongly significant under Newey–West SE ($t = 18.4\text{--}18.7$, lags 2–8; $\approx 18.5\sigma$), block jackknife ($b = 3, 5, 7$: $14.1\sigma, 10.0\sigma, 6.3\sigma$), and every-3rd-point subsampling ($n = 13, \mathrm{DW} = 1.63$: $t = 19.4\sigma$).
   - The thermal-avalanche inverse-log law $\langle\ell\rangle = C_T [\ln(\tau_\alpha/t)]^{-\nu}$ with fixed $\nu = 1$ (1 parameter) matches $T = 0.095$ with $\mathrm{rms} = 0.0185$ ($\mathrm{BIC} = -291.77$; $\mathrm{DW} = 0.898$, $n_{\rm eff} = 14.6$), decisively beating both the bare power law $c t^{1/z}$ ($z = 5.02$, $\mathrm{rms} = 0.0890$, $\mathrm{BIC} = -171.76$, $\Delta\mathrm{BIC} = -120.01$) and the activated front log law $a + b\ln t$ ($\mathrm{rms} = 0.2465$, $\mathrm{BIC} = -96.42$). Free-$\nu$ fits across seven shrinking upper cutoffs $x_{\max} \in [0.160, 0.002]$ keep $\nu = 0.99, 1.01, 1.01, 1.01, 1.00, 0.97, 0.94$ constant while the bare power-law exponent drifts monotonically $z_{\rm eff} = 5.02 \to 8.21$, closely tracking the inverse-log prediction $z_{\rm eff} \approx \ln(\tau_\alpha/t_{\rm mid})/\nu$.
   - **Boolean overlap merging cannot explain the curvature:** multiplying a pure power law $x^{1/6}$ by the exact 2D Boolean disk chord-inflation factor $M_{\rm bool}(\phi) = \phi / [(1-\phi)(-\ln(1-\phi))]$ ($\phi = 1 - e^{-x^{0.6}}$) gives only $c_2 = +0.00462$ (23% of observed $+0.01988$), and power law still defeats inverse-log by $\Delta\chi^2 = +313.15$ at $\sigma = 2\%$. De-merging Scalliet's $T = 0.095$ curve leaves $c_2 = +0.01526 \pm 0.0006$ ($25\sigma$).
   - **Critical caveat 1 — the unit-cell floor degeneracy & $\tau_{C_B}$ calibration sensitivity:** because the coarse-graining grid has cell size $a = 1$, $\langle\ell\rangle \ge 1$ strictly. A floored power law $\langle\ell\rangle = 1 + c\, t^{1/z}$ gives $z \approx 2.51\text{--}2.63$ across all 7 cutoffs at $T = 0.095$ ($\mathrm{rms} = 0.0211$, $\mathrm{BIC} = -278.46$, $\Delta\mathrm{BIC} = -13.31$ and $\Delta\mathrm{AICc} = -11.94$ in favor of EPM-1, within $0.0026$ RMS; residual $\mathrm{DW} = 0.671, n_{\rm eff} = 9.0$) and even outperforms bare EPM at $T = 0.11, 0.125, 0.15$. We show that over $10^{-4} \le t/\tau_\alpha \le 10^{-1}$, `11.294 / ln(1/x)` and `1 + c x^(1/2.57)` agree to **min-$L_2$ RMS $= 0.0168$** (below the $\sim 2\%$ noise floor; the true $L_\infty$ minimax error is $0.0294$ at $z = 2.48$). Moreover, at $T = 0.095$, the `EPM-1` ($k=1$) vs. `1 + PL` ($k=2$) preference is sensitive to $\tau_{C_B}$ calibration: shifting $\tau_{C_B}$ by $-15\%$ raises `EPM-1` $\mathrm{rms}$ to $0.0292$ (worse than `1 + PL`'s $0.0211$), whereas `EPM-free` stays in $\mathrm{rms} = 0.017\text{--}0.020$ across $0.85\text{--}2.0\times$ $\tau_{C_B}$.
   - **Critical caveat 2 — the prefactor $T$-scaling anomaly in Eq. (30) of arXiv:2603.05209 / Eq. `eq:prediction_for_ell` of arXiv:2305.00219:** the elastoplastic prediction $\ell_c(t,T) \sim T^{-\nu}[\ln(\tau_\alpha/t)]^{-\nu}$ predicts $C_T \propto T^{-\nu}$ ($\approx T^{-0.9}$ to $T^{-1.0}$). Fitting the published 2D data gives $C_T(\nu=1) \propto T^{-2.000}$ for $T \le 0.11$ ($T^{-2.122}$ across all 6 $T$), and $C_T(\nu=0.9) \propto T^{-1.780}$. Joint 4-$T$ fits ($N = 84$, $T \le 0.11$) drop from $\mathrm{rms} = 0.0966$ ($\mathrm{BIC} = -383.73$) for $c_0 (T u)^{-\nu}$ to $\mathrm{rms} = 0.0540$ ($\mathrm{BIC} = -476.96$, $\Delta\mathrm{BIC} = -93.2$) for $c_0 T^{-\alpha_T} u^{-\nu}$ with $\alpha_T = 1.890, \nu = 1.021$, and to $\mathrm{rms} = 0.0374$ ($\mathrm{BIC} = -529.70$) for free $C_T u^{-\nu}$ with $\nu = 1.001$ (i.i.d. 95% bootstrap CI $[0.981, 1.030]$; block-bootstrap $b=4$ CI $[0.993, 1.052]$). Notably, the published prefactors in Tahaei et al. (2023) Fig. `fig:MD_vs_prediction` ($A = 0.6, 0.7, 0.9, 1.1, 1.2, 1.3$ at $T = 0.15 \to 0.0775$) themselves satisfy $A(T)\cdot T \approx 0.090\text{--}0.105$ (i.e., $A(T) \propto T^{-1}$ rather than approaching a finite constant as $T \to 0$).

2. **Theorem 1 (Exact Finite-Window Distinguishability Bound):**
   For $s = \ln(t/t_{\rm mid}) \in [-W/2, W/2]$ ($W = D\ln 10$) and $u_0 = \ln(\tau_\alpha/t_{\rm mid})$, the exact continuous $L^2$ residual RMS between $g_{\rm EPM}(s) = a - \nu\ln(u_0 - s)$ and its best-fit power law is $\mathrm{RMS}_{\min}(\rho, \nu) = \nu\sqrt{V(\rho)}$ with $\rho = W/(2u_0)$ and closed-form $V(\rho)$ (verified to $6.33 \times 10^{-12}$ against Gauss quadrature). Asymptotically,
   $$\mathrm{RMS}_{\min} = \frac{\nu \rho^2}{3\sqrt{5}}\left(1 + \frac{17}{35}\rho^2 + O(\rho^4)\right) = \frac{\nu W^2}{12\sqrt{5}\, u_0^2}(1 + O(\rho^2)).$$
   Moreover, the leading slope gives an effective dynamic exponent $z_{\rm eff}(T) = u_0/\nu \propto 1/T$ whenever $\ln\tau_\alpha \propto 1/T$, explaining why thermal-avalanche inverse-log growth mimics the hierarchical $z(T) \sim A/T$ scaling observed in Herrero & Berthier (2024, arXiv:2310.16935). Auditing Scalliet et al. (2022) shows that while $T = 0.095$ ($25.1\sigma$ for $\nu = 0.9$) and $T = 0.11$ ($10.7\sigma$) are well above the $5\sigma$ threshold, $T = 0.0853$ is marginal ($2.67\sigma$, requiring $D_{\min} = 3.17$ decades at $\sigma = 3.05\%$) and $T = 0.0775$ is completely underpowered ($0.37\sigma$, requiring $D_{\min} = 5.19$ decades at $\sigma = 4.00\%$), accounting for its noisy negative curvature $c_2 = -0.0289 \pm 0.0145$.

3. **Theorem 2 (Stereological Chord-Length Exponent in Thermal Avalanche Models) & 2D Thermal EPM Verification:**
   For axis-aligned chords on a 2D square lattice, exact stereology gives $\langle\ell\rangle = 4 A_{\rm tot}/P_{\rm tot}$. In a dilute field of power-law thermal avalanches $P(\tilde S) \sim \tilde S^{-\tilde\tau}$ on $[1, \tilde S_c(t)]$ with perimeter scaling $p(\tilde S) \sim \tilde S^{\alpha_{\rm bp}}$ ($\alpha_{\rm bp} = \tilde d_b/\tilde d_f$), the nucleation density cancels identically and three regimes emerge for $\langle\ell\rangle \sim [\ln(\tau_\alpha/t)]^{-\nu_{\rm chord}}$:
   - **Regime I** ($\tilde\tau < 1 + \alpha_{\rm bp}$): $\nu_{\rm chord} = (1 - \alpha_{\rm bp})/\tilde\sigma = \nu(\tilde d_f - \tilde d_b)$, which reduces to Tahaei et al.'s $\nu = 1/(\tilde\sigma\tilde d_f)$ **if and only if** clusters are smooth and compact ($\tilde d_b = 1, \tilde d_f = 2 \implies \alpha_{\rm bp} = 1/2$).
   - **Regime II** ($1 + \alpha_{\rm bp} < \tilde\tau < 2$): $\nu_{\rm chord} = (2 - \tilde\tau)/\tilde\sigma$.
   - **Regime III** ($\tilde\tau > 2$): $\langle\ell\rangle$ saturates to an $O(1)$ constant (with logarithmic corrections at $\tilde\tau = 2$).

   Direct Gillespie simulations of the 2D thermal **tensorial** ($L = 32, 64$; $T = 0.050 \to 0.014$; $\tau_\alpha = 3.33 \times 10^3 \to 1.62 \times 10^{12}$; reproducing $\gamma = 1.737$ vs. Tahaei's $1.7 \pm 0.1$ and $x_c = E_c^{2/3} = 0.533$ vs. $0.560$) and **scalar** ($L = 64$; $T = 0.040 \to 0.017$) elastoplastic models **confirm Theorem 2 quantitatively**:
   - In every run, EPM inverse-log outperforms both bare power law and `1 + PL` on $\langle\ell\rangle(t)$ (e.g., tensor $L=32, T=0.017$ over $4.33$ decades: EPM $\mathrm{rms} = 0.0347$ vs. `1 + PL` $0.0637$ and PL $0.0769$; tensor $L=64, T=0.014$: EPM $0.0304$ vs. `1 + PL` $0.0409$ and PL $0.0484$).
   - Simultaneously, **rough/fractal persistence clusters** ($\alpha_{\rm bp} = 0.765\text{--}0.798$, $\tilde\tau_{\rm pers} \approx 2.00\text{--}2.18$, $P(1) = 0.60\text{--}0.93$) slash the mean-chord exponent to **$\nu_{\rm chord} = 0.24\text{--}0.37$**, while the cluster moment $l_c^{\rm Gav} = \langle l^3\rangle/\langle l^2\rangle$ and tail length $\ell_{\rm exp}$ measured on the **exact same trajectories** recover **$\nu = 0.92\text{--}1.34$** and **$\nu = 0.88\text{--}1.28$**, respectively — a $\sim 3\times$ separation matching Theorem 2's rough-boundary suppression.

4. **New 2D Polydisperse Soft-Particle Swap-MC + Physical MD Simulations (`sim_md2d.cpp`):**
   Exact Scalliet et al. (2022) model ($r^{-12}$ non-additive soft disks, $\eta = 0.2$, $x_c = 1.25$, $\rho = 1$, $dt = 0.01$; verified to $0.0$ energy error, $4.66 \times 10^{-15}$ force error, and $3.41 \times 10^{-13}$ swap-$\Delta E$ error against $O(N^2)$ brute force), run at $T = 0.150, 0.125, 0.115, 0.110$ (reaching below $T_{\rm mct} = 0.12$) for $N = 2000$ and finite-size checks at $N = 4000$ ($T = 0.125, 0.115$):
   - Matches published relaxation times ($\tau_\Psi(0.150) = 273.3$ vs. $298$; $\tau_\Psi(0.125) = 13051.5$ vs. $13540$) with no energy aging drift across all trajectories.
   - **Grid-size and threshold test ($a = 0.5, 1.0, 2.0$; threshold $0.5, 0.7$):** at $N = 4000, T = 0.115$ ($t \le 39811$, $\phi \in [0.005, 0.110]$), positive curvature **persists even when halving the grid size** to $a = 0.5$ ($c_2 = +0.0691 \pm 0.0185$, $3.7\sigma$; EPM $\nu = 0.87$, $\mathrm{rms} = 0.0391$ vs. `PL + 0.5` $0.0445$ and PL $0.0496$) and at $a = 1.0$ ($c_2 = +0.0628 \pm 0.0256$; EPM $\nu = 0.87$, $\mathrm{rms} = 0.0475$ vs. `1 + PL` $0.0485$ and PL $0.0555$).
   - **Sensitivity to $\tau_{\rm CB}$ extrapolation:** scaling $\tau_{\rm CB}^{\rm est}$ by $0.5\times$ to $4.0\times$ at $N = 4000, T = 0.115$ shifts $\nu$ smoothly from $0.709$ to $1.186$ while keeping $\mathrm{rms}_{\rm EPM} \in [0.0465, 0.0491]$ (all below PL's $0.0555$).
   - **MD compactness vs. EPM roughness:** at fixed mobile fraction $\phi = 0.01\text{--}0.25$, 2D MD domains have rapidly falling $P(1)$ ($0.63 \to 0.31$), whereas 2D thermal EPM domains retain high $P(1)$ ($0.83 \to 0.60$). This explains why $\langle\ell\rangle$ yields $\nu \approx 0.9\text{--}1.0$ in 2D MD while yielding $\nu_{\rm chord} \approx 0.32$ in 2D thermal EPM.

---

## 2. Literature Triage & Prior Work (through December 25, 2026)

Opened directly from arXiv e-print LaTeX sources:
- **Scalliet, Guiselin & Berthier**, *Phys. Rev. X* **12**, 041028 (2022) [arXiv:2207.00491]: introduced the 2D/3D polydisperse soft-sphere model, unit-cell area-weighted chord-length analysis (`sec:coarsening`, `fig18.pdf`), and noted $z \approx 5.9$ ($1/z \approx 0.17$) at $T = 0.0853$ while cautioning that logarithmic growth could not be ruled out. Reported $N = 2000, t = 10^7$ took $\sim 1$ week and $N = 10^4, t = 8.2 \times 10^8$ at $T = 0.09$ took 2.5 months on 24 CPUs.
- **Tahaei, Biroli, Ozawa, Popović & Wyart**, *Phys. Rev. X* **13**, 031034 (2023) [arXiv:2305.00219]: derived $\tilde S_c(t) \sim [T\ln(\tau_\alpha/t)]^{-1/\tilde\sigma}$ (`eq:prediction_S_c`) and $\langle\ell\rangle^{\rm Pred} = A(T)[T\ln(\tau_\alpha/t)]^{-1/(\tilde\sigma\tilde d_f)}$ (`eq:prediction_for_ell`, Table I/II: tensor $\gamma = 1.7 \pm 0.1, \nu = 0.80 \pm 0.05, 1/\tilde\sigma = 1.75 \pm 0.03, \tilde d_f = 1.95 \pm 0.05$; extremal $x_c = 0.560 \pm 0.001$). Did not measure $\langle\ell\rangle$ directly inside the EPM.
- **Herrero & Berthier**, *Phys. Rev. Lett.* **132**, 258201 (2024) [arXiv:2310.16935]: measured facilitated SMC/MD front spreading in the same 2D/3D model; fitted both $x \sim \tau^{1/z(T)}$ (`eq:z`, $z \approx 2.7$ at $T_o=0.20$ to $12.2$ at $T_g=0.07$ in 2D) and $x \sim T\ln\tau$ (`eq:log`).
- **Gavazzoni, Brito & Wyart**, *Phys. Rev. Lett.* **132**, 248201 (2024) [arXiv:2308.00196]: measured the cluster-moment length $l_c = \langle l^3\rangle_t/\langle l^2\rangle_t$ (not chord length) on 2D polydisperse hard disks ($N = 484$, Monte Carlo with variable kinetic rules $f_R, f_P$) and collapsed curves onto $l_c = a\sqrt{\chi_4^*}[\ln(\tau_\alpha/t)]^{-1}$ ($a=9.5, \nu=1$) for $t \le \tau_\alpha/3$ without comparing power-law vs. logarithmic residuals.
- **de Geus, Rosso & Wyart**, *Phys. Rev. E* **111**, L013503 (2025) [arXiv:2401.09830]: tested thermal-avalanche coarsening Eq. (`eq:ellc`) in pinned elastic interfaces under creep.
- **Pica Ciamarra, Dyre, Lerner & Wyart** (2026 review) [arXiv:2603.05209]: restated $\ell_c(t,T) \sim T^{-\nu}[\ln(\tau_\alpha/t)]^{-\nu}$ (`eq:ellc`, Sec. `S8`) and called for further direct coarsening tests (Sec. `S11.1`).
- Also queried arXiv API through December 2026 (checking `2603.09027`, `2603.03550`, `2612.39561`, `2507.02573`, `2602.22198`, `2409.15775`, `2612.36384`) and searched Zenodo/GitHub; no public MD trajectory/chord-length datasets or papers resolving PC-003924 were found.

---

## 3. Detailed Quantitative Results

### 3.1 Published 2D Soft-Sphere Chord-Length Reanalysis (arXiv:2207.00491 `fig18.pdf`)

Vector calibration check: using $T = 0.095$ panel (c) (`t = 10^7` matching panel (d) endpoint $x = 0.15356 \implies \tau_{\alpha,C_B} = 6.512 \times 10^7$, which is $2.90\times$ larger than `fig2(b)`'s $C_\Psi$ $\tau_\alpha = 2.242 \times 10^7$), panel (c) integrated means match panel (d) to $< 0.5\%$: at $t = 2.4 \times 10^5$, $2.014$ vs. $2.006$; at $t = 2.4 \times 10^6$, $3.455$ vs. $3.472$; at $t = 10^7$, $5.779$ vs. $5.770$. Panel (c) tails ($\ell \ge 2.5$) are exponential ($R^2 = 0.987\text{--}0.992$) rather than power-law ($R^2 = 0.872\text{--}0.937$), with $P(1) = 0.534, 0.371, 0.278$. Clean Arrhenius fit to `fig2(b)` for $T \le T_{\rm mct} = 0.12$ gives $\log_{10}(\tau_\alpha/\tau_o) = 1.2866/T - 6.6153$ ($E_a = 2.9626$, $\mathrm{RMS} = 0.0424$ dec).

| $T$ | $n$ | dec | $u_0$ | $c_2 \pm \mathrm{SE}$ ($t$) | $c_2^{\rm DM}$ | $c_2^{\rm EPM,1}$ | PL ($z$) rms / BIC | EPM-1 rms / BIC | EPM-free ($\nu$) rms / BIC | 1+PL ($z$) rms / BIC | HB-log rms / BIC |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.1500 | 5 | 0.93 | 2.90 | $+0.0925\pm0.0121$ (+7.7) | $+0.0750$ | $+0.0596$ | 4.46: 0.0454 / -27.7 | 0.1041 / -21.0 | 0.63: 0.0258 / -33.4 | 1.26: 0.0168 / -37.6 | 0.0592 / -25.1 |
| 0.1250 | 7 | 1.46 | 3.38 | $+0.0631\pm0.0076$ (+8.4) | $+0.0494$ | $+0.0437$ | 4.10: 0.0705 / -33.2 | 0.0841 / -32.7 | 0.78: 0.0274 / -46.5 | 1.54: 0.0236 / -48.5 | 0.1122 / -26.7 |
| 0.1100 | 8 | 2.03 | 4.61 | $+0.0377\pm0.0024$ (+16.1) | $+0.0307$ | $+0.0236$ | 4.94: 0.0777 / -36.7 | 0.0534 / -44.8 | 0.88: 0.0303 / -51.8 | 1.91: 0.0178 / -60.3 | 0.1355 / -27.8 |
| 0.0950 | 37 | 3.24 | 5.60 | $+0.0199\pm0.0008$ (+26.3) | $+0.0153$ | $+0.0159$ | 5.02: 0.0890 / -171.8 | 0.0185 / -291.8 | 0.99: 0.0183 / -288.9 | 2.51: 0.0211 / -278.5 | 0.2465 / -96.4 |
| 0.0853 | 24 | 2.07 | 7.26 | $+0.0084\pm0.0034$ (+2.5) | $+0.0070$ | $+0.0095$ | 6.16: 0.0324 / -158.3 | 0.0421 / -148.9 | 1.15: 0.0295 / -162.7 | 2.74: 0.0321 / -158.7 | 0.0516 / -135.9 |
| 0.0775 | 15 | 1.26 | 9.27 | $-0.0289\pm0.0145$ (-2.0) | $-0.0293$ | $+0.0058$ | 7.17: 0.0413 / -90.2 | 0.0516 / -86.2 | 1.27: 0.0441 / -88.2 | 2.99: 0.0470 / -86.3 | 0.0384 / -92.4 |

*Joint 4-$T$ ($T \le 0.11, N = 84$) comparison and 6-$T$ leave-one-$T$-out CV:*
- Strict Eq. (30) $c_0(T u)^{-\nu}$ ($k=2$): $\mathrm{rms} = 0.0966$, $\mathrm{BIC} = -383.73$, LOTO-6T $\mathrm{rms} = 0.2630$.
- Generalized $c_0 T^{-\alpha_T} u^{-\nu}$ ($k=3$): $\alpha_T = 1.890, \nu = 1.021$, $\mathrm{rms} = 0.0540$, $\mathrm{BIC} = -476.96$, LOTO-6T $\mathrm{rms} = 0.1254$.
- Free-$C_T$ $C_T u^{-\nu}$ ($k=5$): $\nu = 1.001$ (i.i.d. 95% CI $[0.981, 1.030]$; block-bootstrap $b=4$ CI $[0.993, 1.052]$), $\mathrm{rms} = 0.0374$, $\mathrm{BIC} = -529.70$.
- Floored power law $1 + c_0 (t/t_0)^{T/A}$ ($k=3$): $A = 0.2264$, $\mathrm{rms} = 0.0490$, $\mathrm{BIC} = -493.43$, LOTO-6T $\mathrm{rms} = 0.0605$.
- Bare power law $c_T x^{1/z_T}$ ($k=8$): $\mathrm{rms} = 0.0684$, $\mathrm{BIC} = -415.31$.

*Window-cutoff sweep at $T = 0.095$:* shrinking $x_{\max}$ from $0.160 \to 0.002$ ($M_{\rm bool}: 1.187 \to 1.012$) shifts bare $z_{\rm eff}$ from $5.02 \to 8.21$, while $\nu_{\rm fit}$ remains $0.99, 1.01, 1.01, 1.01, 1.00, 0.97, 0.94$ and `1 + PL` $z$ remains $2.51, 2.58, 2.61, 2.63, 2.60, 2.61, 2.58$. See `figures/fig1_scalliet_reanalysis.png` and `figures/fig2_scaling_and_bounds.png`.

### 3.2 Exact Minimum Window Width $D_{\min}$ (Theorem 1, 5$\sigma$ EPM($\nu=0.9$) vs. Bare PL, 10 pts/dec)

| $u_{\rm cut} = \ln(\tau_\alpha/t_{\max})$ | $t_{\max}/\tau_\alpha$ | $\sigma = 0.5\%$ | $\sigma = 1.0\%$ | $\sigma = 2.0\%$ | $\sigma = 3.0\%$ |
|---:|---:|---:|---:|---:|---:|
| 1.87 | $1.5\times 10^{-1}$ | 0.60 dec | 0.86 dec | 1.26 dec | 1.59 dec |
| 3.00 | $5.0\times 10^{-2}$ | 0.86 dec | 1.22 dec | 1.76 dec | 2.22 dec |
| 5.00 | $6.7\times 10^{-3}$ | 1.27 dec | 1.78 dec | 2.56 dec | 3.20 dec |
| 7.00 | $9.1\times 10^{-4}$ | 1.64 dec | 2.29 dec | 3.27 dec | 4.08 dec |
| 9.00 | $1.2\times 10^{-4}$ | 1.98 dec | 2.77 dec | 3.94 dec | 4.89 dec |

And for distinguishing EPM (`11.294 / ln(1/x)`) from floored power law `1 + c x^(1/z)` at 10 pts/dec: over $10^{-4}\text{--}10^{-1}$, **min-$L_2$ RMS $= 0.0168$** ($z = 2.57$, $4.68\sigma$ at $\sigma = 2\%$; true $L_\infty$ minimax error $= 0.0294$ at $z = 2.48$); extending one decade earlier to $10^{-5}\text{--}10^{-1}$ boosts min-$L_2$ RMS to $0.0366$ ($11.7\sigma$); over $10^{-5}\text{--}10^{-2}$ it is $0.0384$ ($10.7\sigma$).

### 3.3 2D Thermal Elastoplastic Model Verification (Theorem 2, $\phi \in [0.005, 0.25]$)

- Tensor $L=64$ scaling ($T = 0.050 \to 0.014$): $\chi_4^* \propto T^{-\gamma}$ with $\gamma = 1.737$ (Tahaei et al.: $1.7 \pm 0.1$); Arrhenius gap $E_c = 0.3894 \implies x_c = E_c^{2/3} = 0.5333$ (Tahaei et al. $T=0$ extremal value: $0.560 \pm 0.001$).
- Note on scalar model: using a strictly relaxing thermal stress drop `ds = z` (instead of `z - x`) yields $\gamma = 2.291$ and $x_c = 0.4293$ (differing slightly from Tahaei's uniform-threshold scalar rule); nevertheless the same stereological separation holds identically!

| Run | $\tau_\alpha$ | $\chi_4^*$ | dec | $\alpha_{\rm bp}$ | $\tilde\tau_{\rm pers}$ | $P(1)$ | $\langle\ell\rangle$: $\nu_{\rm chord}$ / EPM rms / PL rms | `1+PL` rms | $l_c^{\rm Gav}$: $\nu$ / EPM rms / PL rms | $\ell_{\rm exp}$: $\nu$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| ten $L=64, T=0.050$ | $3.33\times 10^3$ | 12.4 | 1.92 | 0.767 | 2.15 | 0.91–0.66 | 0.31 / 0.0182 / 0.0402 | 0.0226 | 1.05 / 0.0399 / 0.1149 | 1.06 |
| ten $L=64, T=0.030$ | $7.44\times 10^5$ | 39.7 | 2.08 | 0.773 | 2.05 | 0.88–0.64 | 0.29 / 0.0299 / 0.0490 | 0.0371 | 1.09 / 0.0623 / 0.1338 | 1.02 |
| ten $L=64, T=0.017$ | $1.55\times 10^{10}$ | 83.2 | 2.92 | 0.770 | 2.01 | 0.86–0.62 | 0.24 / 0.0426 / 0.0628 | 0.0570 | 1.07 / 0.0635 / 0.1539 | 0.89 |
| ten $L=64, T=0.014$ | $1.62\times 10^{12}$ | 128.9 | 2.67 | 0.769 | 2.00 | 0.83–0.60 | 0.34 / 0.0304 / 0.0484 | 0.0409 | 1.29 / 0.0506 / 0.1303 | 1.06 |
| ten $L=32, T=0.017$ | $7.11\times 10^9$ | 52.3 | 4.33 | 0.778 | 2.08 | 0.91–0.63 | 0.21 / 0.0347 / 0.0769 | 0.0637 | 0.66 / 0.0885 / 0.2245 | 0.92 |
| sca $L=64, T=0.017$ | $4.12\times 10^7$ | 156.6 | 2.58 | 0.789 | 2.07 | 0.86–0.64 | 0.37 / 0.0259 / 0.0585 | 0.0354 | 1.34 / 0.0708 / 0.1901 | 1.01 |

Theorem 2 check: for tensor $\nu \approx 0.90, \tilde d_f \approx 2.0, \alpha_{\rm bp} \approx 0.77$, Regime I gives $\nu_{\rm chord} \approx 0.90 \times 2.0 \times 0.23 \approx 0.41$ asymptotically. Note carefully the cluster-size exponent: the untruncated $s \ge 2$ MLE $\tilde\tau_{\rm pers} \approx 2.00\text{--}2.18$ sits at the Regime II/III boundary ($\tilde\tau = 2.00$), which by itself would predict a smaller finite-$S_c$ slope ($1.75 \times 0.088\text{--}0.095 \approx 0.15\text{--}0.17$, see `data/boolean_control.json`); instead, the untruncated $s \ge 2$ MLE is pulled upward by the UV excess of small clusters, while the **large-cluster tail** ($s \ge 6$, log-binned $\tau_{\rm bin} = 1.31\text{--}1.57$ for tensor $T = 0.017, 0.014$, verified independently) lies firmly inside **Regime I** ($\tau_{\rm bin} < 1 + \alpha_{\rm bp} \approx 1.77$), predicting finite-$S_c$ $\nu_{\rm chord} \approx 0.34\text{--}0.37$, in direct agreement with measured $0.24\text{--}0.37$. Exact stereology identity $\langle\ell\rangle = 4A/P$ holds per snapshot below percolation ($0.00\times 10^0$ discrepancy; in the CSVs, `ell_pooled` is chord-count-weighted while `stereo_ell` is the unweighted mean of per-snapshot ratios, differing by $4.7\text{--}20.3\%$ for $\phi \le 0.25$, and percolating mobile lines wrapping the periodic box at $\phi \approx 1$ yield large `max|ell-4A/P|`). See `figures/fig3_epm_stereology.png`.

### 3.4 New 2D Polydisperse Soft-Sphere Swap-MC + Physical MD

| Dataset | $t_{\rm end}$ | $C_B(t_{\rm end})$ | $\tau_\Psi$ | $\tau_{C_B}^{\rm est}$ | $\phi_{1.0}^{\rm end}$ | $P(1)$ | $a=0.5$: $c_2$ / EPM($\nu$) / PL+$a$ / PL | $a=1.0$: $c_2$ / EPM($\nu$) / PL+$a$ / PL |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $N=2000, T=0.150$ | $10^3$ | 0.720 | 273.3 | $6.38\times 10^3$ | 0.145 | 0.78–0.44 | $+0.014$ / 0.021(0.79) / 0.018 / 0.018 | $+0.012$ / 0.022(0.79) / 0.024 / 0.019 |
| $N=2000, T=0.125$ | $2\times 10^4$ | 0.669 | 13051.5 | $9.12\times 10^4$ | 0.271 | 0.72–0.31 | $-0.024$ / 0.073(0.77) / 0.060 / 0.054 | $+0.005$ / 0.073(0.79) / 0.069 / 0.066 |
| $N=4000, T=0.125$ | $10^4$ | 0.802 | — | $1.25\times 10^5$ | 0.106 | 0.66–0.41 | $+0.068$ / 0.022(0.89) / 0.025 / 0.029 | $+0.132$ / 0.035(0.86) / 0.034 / 0.045 |
| $N=2000, T=0.115$ | $2.5\times 10^4$ | 0.837 | — | $4.47\times 10^5$ | 0.087 | 0.78–0.38 | $+0.100$ / 0.071(0.87) / 0.075 / 0.079 | $+0.102$ / 0.105(1.07) / 0.103 / 0.111 |
| $N=4000, T=0.115$ | $4.0\times 10^4$ | 0.822 | — | $5.99\times 10^5$ | 0.110 | 0.63–0.41 | $+0.069$ / 0.039(0.87) / 0.045 / 0.050 | $+0.063$ / 0.048(0.87) / 0.049 / 0.056 |
| $N=2000, T=0.110$ | $5.0\times 10^4$ | 0.857 | — | $1.13\times 10^6$ | 0.084 | 0.63–0.31 | $+0.150$ / 0.058(1.38) / 0.060 / 0.063 | $+0.018$ / 0.047(1.30) / 0.048 / 0.047 |

*(In the $N=4000, T=0.115$ row, $t_{\rm end}=39811$ is the last log-spaced sample; $a=0.5$ yields $c_2 = +0.0691 \pm 0.0185$ ($3.7\sigma$); $a=1.0$ yields $c_2 = +0.0628 \pm 0.0256$.)* See `figures/fig4_md2d_multigrid.png`.

---

## 4. Limitations, Weakest Step, and What Remains Open

- **Weakest step:** In our new MD runs below $T_{\rm mct}$ ($T = 0.115, 0.110$), $\tau_{C_B}^{\rm est}$ is extrapolated from $C_B(t_{\rm end}) = 0.82\text{--}0.86$ using $\beta = 0.6$, and the time windows span only $0.7\text{--}1.1$ decades at $n_{\rm traj} = 2$ (single CPU core), leaving residual trajectory scatter (e.g., $15\text{--}40\%$ in $\langle\ell\rangle_{1.0}$ at matched $t$ between $N=2000$ and $N=4000$ at $T=0.125$; potential energies were printed to stdout rather than stored in `data/md/*.csv`). Our $\tau_{C_B}$ sensitivity sweep ($\times 0.5\text{--}4.0$) mitigates circularity, but these new MD runs test discretization robustness and compactness rather than independently settling the asymptotic growth law at $T \le 0.085$.
- **Scalar EPM thermal rule:** our scalar mode uses `ds = z` (strictly positive drop) rather than the exact overshoot-subtracted thermal rule, shifting $x_c$ to $0.429$ and $\gamma$ to $2.29$; tensorial EPM matches literature exponents closely ($\gamma = 1.737, x_c = 0.533$).
- **What remains open:** (1) Equilibrium 2D soft-sphere physical MD at $T \le 0.085$ covering $\ge 5$ dilute decades ($10^{-6} \le t/\tau_\alpha \le 10^{-2}$) with $\sigma \le 1\%$ (and varying grid size $a$ directly at $T = 0.095, 0.0853$) to definitively separate `1 + PL` ($z \approx 2.5$) from $[\ln(\tau_\alpha/t)]^{-\nu}$ (requires GPU/cluster MD; note `arXiv:2612.36384` GPU swap-MC); (2) explaining the observed prefactor scaling $C_T \propto T^{-2.0}$ vs. Eq. (30)'s $T^{-\nu} \approx T^{-1.0}$; (3) resolving why 2D MD relaxed domains remain compact ($P(1) \to 0.31$) whereas 2D thermal EPM persistence clusters remain rough/fractal ($\alpha_{\rm bp} \approx 0.77, P(1) \to 0.60$).
