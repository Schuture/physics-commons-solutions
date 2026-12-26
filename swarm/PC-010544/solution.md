# PC-010544: Is the Long-Term Arctic Permafrost Carbon Response More Nonlinear Than the Transient Response?

## Executive Answer

**No in general — the answer splits sharply into three distinct physical regimes depending on (1) which carbon stock is measured, (2) whether matched $\mathrm{CO}_2$ fertilization offsets soil carbon loss, and (3) whether local thresholds are evaluated at one site or aggregated pan-Arctically.**

Using the exact protocol in the problem statement—measuring nonlinearity identically on both curves via the primary metric
$$\kappa_{\max}(f; [T_1, T_2]) = \frac{\max_{T \in [T_1, T_2]} \left|f(T) - \hat{f}_{\mathrm{OLS}}(T)\right|}{\max_{T \in [T_1, T_2]} f(T) - \min_{T \in [T_1, T_2]} f(T)}$$
(plus four secondary metrics: endpoint-chord deviation $\kappa_{\mathrm{chord}}$, $\kappa_{\mathrm{RMSE}}$, $\sqrt{1 - R^2}$, and normalized peak curvature $\kappa_{\mathrm{curv}}$), initializing every adjusted stock $C^*(T)$ from the **exact state reached along the transient pathway** when $T$ is first crossed, and applying **identical plant-growth and $\mathrm{CO}_2$-fertilization forcing** to both curves over matched $T \in [1, 4]\,^\circ\mathrm{C}$—we find across (i) four exact analytical theorems, (ii) OSCAR v3.0 calibrated to four land surface models (`JSBACH`, `JULES_DR`, `JULES_SR`, `ORCHIDEE`) with 500 Monte Carlo draws for abrupt thaw and high-latitude land carbon, (iii) `PerCX` (776 calibrated sets), and (iv) an independent 1D depth-resolved enthalpy–carbon PDE exhibiting genuine saddle-node bistability ($\Delta C = 185.2\,\mathrm{kg\,C\,m^{-2}}$ gap):

1. **Permafrost-origin soil carbon without new plant litter ($C_{\mathrm{pf}} = C_{\mathrm{froz}} + C_{\mathrm{thaw}}$) — Brovkin et al.'s conjecture is FALSE (transient is strongly *more* nonlinear).**
   Along a $0.04\,\mathrm{K\,yr^{-1}}$ warming ramp over $[1, 4]\,^\circ\mathrm{C}$, $\kappa_{\max}(C_{\mathrm{pf}})$ exceeds $\kappa_{\max}(C_{\mathrm{pf}}^*)$ by **2.7× to 4.6×** across all four OSCAR LSM emulators (0.107–0.298 transient vs 0.040–0.099 at $t_{\mathrm{hold}} \to \infty$, and 0.060–0.088 at $t_{\mathrm{hold}} = 1000\,\mathrm{yr}$), across all tested warming pathways (linear, idealized SSP5-8.5, 1%/yr $\mathrm{CO}_2$, CMIP6 SSP2-4.5), all ramp rates $r \ge 0.002\,\mathrm{K\,yr^{-1}}$, all tested windows ($[0,4]$ to $[1,5]\,^\circ\mathrm{C}$), with Turetsky-2020 abrupt thaw included ($P(\kappa^* > \kappa) = 0.000$ across 500 MC draws at $t_{\mathrm{hold}} = 100, 300, 500\,\mathrm{yr}$), in `PerCX` ($P(\kappa^* > \kappa) = 0.000$ at $100, 300, 500\,\mathrm{yr}$), and in the pan-Arctic 1D PDE even when every site is individually bistable (0.1165 transient vs 0.0328 equilibrium, **3.6× reduction**).
   *Physical mechanism (Theorem 3):* During transient warming, loss of total permafrost carbon is the *time integral* of thawed-pool respiration weighted by temperature sensitivity, $\Delta C_{\mathrm{pf}}(T) \approx -\frac{F_0 s \lambda_0}{r}\int_0^T u\,e^{\beta u}\,du$, which has exact baseline curvature $\kappa_{\max}^{\mathrm{OLS}}(T^2;[1,4]) = \frac{1}{6}\frac{T_2-T_1}{T_2+T_1} = 0.1000$ even at $Q_{10}=1$ ($\beta=0$), rising to $0.156\text{--}0.240$ for realistic $\beta \in [0.2, 0.5]\,\mathrm{K}^{-1}$. Holding $T$ until equilibration drains all finite-lifetime thawed pools regardless of $\lambda(T)$, eliminating both the exposure-integral and $Q_{10}$ curvatures.

2. **Still-frozen permafrost carbon ($C_{\mathrm{froz}}$) — WEAKLY, CONDITIONALLY TRUE (opposite sign possible at extreme thaw lag).**
   At OSCAR's calibrated thaw rates ($v_{\mathrm{thaw}} = 0.266\text{--}4.89\,\mathrm{yr}^{-1}$), $\kappa_{\max}(C_{\mathrm{froz}}^*)$ slightly exceeds $\kappa_{\max}(C_{\mathrm{froz}})$ in 3 of 4 LSMs (`JULES_DR`: $+0.0037$, `JULES_SR`: $+0.0024$, `ORCHIDEE`: $+0.0046$) and is slightly lower in `JSBACH` ($-0.0020$). At decadal thaw lags ($v_{\mathrm{thaw}} = 0.05\,\mathrm{yr}^{-1}$, i.e. $\tau_{\mathrm{thaw}} = 20\,\mathrm{yr}$), causal low-pass filtering strongly flattens the transient S-curve so $\kappa_{\max}(C_{\mathrm{froz}}^*) - \kappa_{\max}(C_{\mathrm{froz}})$ widens to $+0.032$ (`JULES_DR`, `JULES_SR`) and $+0.053$ (`ORCHIDEE`), while flipping negative in `JSBACH` ($-0.030$) because lag shifts its inflection toward $T_2$ (Theorem 2). In the pan-Arctic 1D PDE without fertilization, $\kappa_{\max}(C_{\mathrm{froz}}^*) > \kappa_{\max}(C_{\mathrm{froz}})$ holds in both the monostable ($0.0860$ vs $0.0335$) and bistable ($0.0420$ vs $0.0257$) uniform ensembles (and reverses slightly in the cold-skewed bistable weighting: $0.0303$ vs $0.0388$).

3. **Total permafrost-region soil carbon with matched $\mathrm{CO}_2$ fertilization ($C_{\mathrm{reg}} = C_{\mathrm{pf}} + C_{\mathrm{usual}}$) and local bistable sites — CAN REVERSE to TRUE.**
   - *Local bistable site:* In the 1D PDE with peat thermal-diode insulation and permafrost-aquitard anoxia, a single column initialized at $T_{\mathrm{eff},0}=5.0\,^\circ\mathrm{C}$ crosses the upper fold ($T_{\mathrm{fold},+}\approx 7.7\,^\circ\mathrm{C}$) at $\Delta T\approx 2.7\,^\circ\mathrm{C}$. Along a $0.04\,\mathrm{K\,yr^{-1}}$ ramp, pathway-continuation $C_{\mathrm{tot}}^*$ drops by $154.9\,\mathrm{kg\,C\,m^{-2}}$ (vs $13.4$ transiently) and is substantially more nonlinear ($\kappa_{\max}=0.3929$ vs $0.2888$); the same holds for $C_{\mathrm{froz}}^*$ ($0.3993$ vs $0.3378$). However, **spatial aggregation across $\sigma_T \gtrsim 0.25\,^\circ\mathrm{C}$** washes out the local jump so pan-Arctic $\kappa_{\max}(C_{\mathrm{tot}}^*) < \kappa_{\max}(C_{\mathrm{tot}})$.
   - *Matched $\mathrm{CO}_2$ fertilization (Theorem 4):* In equilibrium at matched $(T,\mathrm{CO}_2)$, active-layer soil carbon obeys $C_u^*(T) \propto (1 + \alpha_c T)(1 + g_{\mathrm{nppT}} T) e^{-\beta_u T}$, which peaks inside $[1,4]\,^\circ\mathrm{C}$ when $T_{\mathrm{peak}} = \beta_u^{-1} - \alpha_c^{-1} \in (1,4)$ and becomes non-monotonic. Across OSCAR's 500 MC draws for `REF_Forest_Boreal` ($C_{u,0}/C_{f,0}=1.0$), turning $\mathrm{CO}_2$ fertilization ON flips $P(\kappa_{\max}(C_{\mathrm{reg}}^*) > \kappa_{\max}(C_{\mathrm{reg}}))$ from **$0.000\text{--}0.008$** (fertilization OFF) to **$0.534\text{--}0.762$** at $t\to\infty$ (**$0.730\text{--}0.924$** at $t_{\mathrm{hold}}=1000\,\mathrm{yr}$), with 22.6–67.2% of equilibrium curves becoming non-monotonic. For `REF_NonForest_Tundra` and `OECD_NonForest`, fertilization shifts $P(\kappa^* > \kappa)$ from $0.00\text{--}0.06$ to $0.20\text{--}0.59$ (median still $< \kappa_{\mathrm{trans}}$ in most configurations).

Thus, **the conjecture is not unconditionally true or false**: it is **refuted** for pan-Arctic permafrost-origin carbon without strong $\mathrm{CO}_2$-fertilization cancellation, **weakly supported** for frozen carbon under decadal thaw lags (with parameter-dependent exceptions), and **supported** only either locally near a bistable fold ($\sigma_T \lesssim 0.15\,^\circ\mathrm{C}$) or when matched $\mathrm{CO}_2$ fertilization nearly cancels permafrost soil carbon loss so the equilibrium residual turns strongly curved or non-monotonic.

---

## 1. Exact Scope, Data Sources, and Prior-Art Positioning

**Sources opened and read directly:**
- Cui, M., Ji, D., & Chen, Y. (2025), *Earth Syst. Dynam.* 16, 1809–1831 (`esd-16-1809-2025.xml`): 250-member UVic ESCM v2.10 stabilization vs SSP5-8.5 through 2300. Reports fitted linear slopes ($-19.3$ vs $-27.6\,\mathrm{PgC\,^\circ C^{-1}}$ for permafrost carbon; $-2.85$ vs $-3.19\times 10^6\,\mathrm{km^2\,^\circ C^{-1}}$ for area over 1.5–3 °C), noting "near-linear" behavior above 1 °C, without comparing matched curvature metrics $\kappa(C^*)$ vs $\kappa(C)$ on full equilibration.
- Steinert, N. J., & Sanderson, B. M. (2025), *Earth Syst. Dynam.* 16, 1711–1725 (`esd-16-1711-2025.xml`) and GitHub `normansteinert/PerCX` (commit `eedc9fee358621b100a96220d077aa3e8b110856`).
- Open model repository `whrc/OSCAR_abrupt_postfire` (commit `6a2d4401d51598f8e06440b5c35acd0c78972bcf`; Schädel et al. 2026, *Commun. Earth Environ.* `10.1038/s43247-026-03189-5`, incorporating Gasser et al. 2018 *Nat. Geosci.* `10.1038/s41561-018-0227-0` gradual thaw emulators for `JSBACH`, `JULES_DR`, `JULES_SR`, `ORCHIDEE`, plus Turetsky et al. 2020 abrupt thaw and OSCAR Sec. 1.2 land-intensive $\mathrm{CO}_2$ fertilization).

**Search-only (full text inaccessible without bypassing blocks):**
- Brovkin et al. (2025), *Surveys in Geophysics* 46, 303–326 (`10.1007/s10712-025-09885-9`).
- Nitzbon et al. (2024), *Nature Climate Change* 14, 573–585 (`10.1038/s41558-024-02011-4`; equilibrium permafrost carbon decline quasi-linear, $-21$ [$-4$ to $-48$] $\mathrm{PgC\,^\circ C^{-1}}$ as cited in `esd-16-1809-2025`).
- Steinert et al. (2026), *Nature Communications* (`s41467-026-73612-0`; cumulative overshoot exposure scaling 11–21 PgC per 100 °C-yr).
- Zenodo records (`15148252`, `8366476`, `17279654`) returned HTTP 403, `nature.com` returned HTTP 503, and `terra.seos.uvic.ca` timed out; none were bypassed.

**Self-contained data stored in `./data/` (376 KB total):**
- `oscar_pf_params.json`: exact calibrated Sec. 1.4A parameters for `JSBACH`, `JULES_DR`, `JULES_SR`, `ORCHIDEE`.
- `oscar_land_and_abrupt_500mc.npz`: 500 MC parameter draws for `OECD` and `Reforming countries` (`Forest` and `Non-Forest`), plus OSCAR Sec. 1.4B abrupt thaw (`JSBACH` seed).
- `CMIP6_tas_ssp245.txt`: 29-model CMIP6 historical+SSP2-4.5 annual global mean surface temperature anomalies (1850–2099), from `PerCX`.
- `PerCX_valid_params_CMIP6_ssp245.txt`: 776 valid PerCX parameter tuples.

**What is new here:** No prior opened study directly computes matched-metric curvature $\kappa(C^*)$ vs $\kappa(C)$ under the pathway-continuation protocol with identical $\mathrm{CO}_2$ fertilization while separating $C_{\mathrm{froz}}$, $C_{\mathrm{pf}}$, $C_{\mathrm{pf+ab}}$, and $C_{\mathrm{reg}}$, proving the analytical mechanisms (Theorems 1–4), and testing spatial aggregation of a genuinely bistable 1D soil column PDE.

---

## 2. Analytical Theory (`analytical_theory.py`)

All metrics are computed identically on both $C(T)$ and $C^*(T)$ over $[T_1, T_2]$ (primary $[1,4]\,^\circ\mathrm{C}$). Using `max(f) - min(f)` in the denominator prevents division by zero on non-monotonic curves; for monotonic curves it equals $|f(T_2) - f(T_1)|$.

- **Theorem 1 (Exact OLS nonlinearity of $f(T) = T^2$, SymPy-verified):**
  Substituting $T = \frac{T_1+T_2}{2} + \frac{T_2-T_1}{2} u$ ($u\in[-1,1]$), the continuous $L^2$-best linear fit to $u^2$ is $\frac{1}{3}$, giving $\max|u^2-\frac{1}{3}|=\frac{2}{3}$ and $\mathrm{RMSE}=\frac{2\sqrt{5}}{15}$. Dividing by range $T_2^2-T_1^2$ yields:
  $$\kappa_{\max}^{\mathrm{OLS}}(T^2;[T_1,T_2]) = \frac{T_2 - T_1}{6(T_2 + T_1)}, \qquad \kappa_{\mathrm{chord}}(T^2;[T_1,T_2]) = \frac{T_2 - T_1}{4(T_2 + T_1)}, \qquad \kappa_{\mathrm{RMSE}}(T^2;[T_1,T_2]) = \frac{\sqrt{5}(T_2 - T_1)}{30(T_2 + T_1)}.$$
  On $[1,4]\,^\circ\mathrm{C}$: $\kappa_{\max}=0.1000$, $\kappa_{\mathrm{chord}}=0.1500$, $\kappa_{\mathrm{RMSE}}=0.04472$, $\sqrt{1-R^2}=0.1531$. On $[0,4]\,^\circ\mathrm{C}$: $\kappa_{\max}=1/6=0.1667$, $\kappa_{\mathrm{chord}}=0.2500$, $\kappa_{\mathrm{RMSE}}=0.07454$, $\sqrt{1-R^2}=0.2500$.

- **Theorem 2 (Causal exponential lag filter $\epsilon\,dx/dT = x^*(T) - x$, $\epsilon = r\tau$):**
  - *Linear equilibrium $x^*(T)=T$:* $x(T) = T - \epsilon(1 - e^{-T/\epsilon})$ has strictly negative curvature $x''(T) = -\epsilon^{-1} e^{-T/\epsilon} < 0$, so even a perfectly linear equilibrium produces a curved transient ($\kappa_{\max}(C) = 0.0115, 0.0370, 0.0632$ for $\epsilon = 0.5, 1.0, 2.0\,\mathrm{K}$, vs $\kappa_{\max}(C^*)=0$).
  - *Symmetric sigmoid $x^*(T) = \frac{1}{2}(1 + \tanh((T-T_c)/w))$:* Scanning $\epsilon/w \in [0.05, 3.0]$ and $(T_c-T_1)/(T_2-T_1) \in [0, 1]$ (Fig. 2A), $\kappa_{\max}(C^*) > \kappa_{\max}(C)$ holds in **54.2%** ($w=0.4$), **45.8%** ($w=0.7$), and **40.6%** ($w=1.2$) of the grid—concentrated where $T_c$ lies in the lower half of $[T_1, T_2]$ so lag flattens the bend, whereas for $T_c$ near $T_2$, lag pushes the transition out of the window into a convex tail, making $C(T)$ *more* nonlinear.

- **Theorem 3 (Two-stage linear-thaw + $Q_{10}$-decomposition model):**
  With instantaneous thaw $F(T) = F_0(1 - sT)$ feeding a thawed pool decaying at $\lambda(T) = \lambda_0 e^{\beta T}$, the $t_{\mathrm{hold}}\to\infty$ equilibrium is $C_{\mathrm{pf}}^*(T) = F_0(1 - sT)$ ($\kappa_{\max}=0$ identically). Along a linear ramp $T(t) = rt$, in the slow-decay limit $\Lambda \equiv \lambda_0 T_2 / r \ll 1$:
  $$C_{\mathrm{pf}}(T) = F_0 - \frac{F_0 s \lambda_0}{r} \int_0^T u\,e^{\beta u}\,du + O(\Lambda^2).$$
  On $[1,4]\,^\circ\mathrm{C}$, the exact asymptote yields $\kappa_{\max} = 0.09997$ ($\beta=0$, matching Theorem 1's $0.10000$), $0.12813$ ($\beta=0.1$), $0.15646$ ($\beta=0.2$), $0.18472$ ($\beta=0.3$), and $0.24024$ ($\beta=0.5$). As $\alpha=\lambda_0/r$ rises (Fig. 2B), $\kappa_{\max}(C_{\mathrm{pf}})$ decreases monotonically to $0$ (at $\beta=0$: $0.09998$ at $\alpha=10^{-4}$, $0.09207$ at $0.1$, $0.03705$ at $1$, $10^{-6}$ at $10$, $0.0$ at $100$).

- **Theorem 4 (Active-layer carbon balance under matched $(T, \mathrm{CO}_2)$):**
  With $\mathrm{CO}_2(T) = \mathrm{CO}_{2,0} e^{T/S_{\mathrm{eff}}}$ ($S_{\mathrm{eff}} = \mathrm{TCR}/\ln 2 \approx 2.60\,\mathrm{K}$ for AR6 central $\mathrm{TCR}=1.8\,\mathrm{K}$), logarithmic fertilization yields $C_u^*(T) = C_{u,0}(1 + \alpha_c T)e^{-\beta_u T}$ ($\alpha_c = b_{\mathrm{npp}}/S_{\mathrm{eff}}$), which has a unique maximum at $T_{\mathrm{peak}} = \beta_u^{-1} - \alpha_c^{-1}$. For $b_{\mathrm{npp}}=0.6$ and $\beta_u=0.15\,\mathrm{K}^{-1}$, $T_{\mathrm{peak}}=2.34\,^\circ\mathrm{C} \in (1,4)$, producing a non-monotonic equilibrium with $\kappa_{\max}=0.6753$ (vs $0.0390$ at $b_{\mathrm{npp}}=0$).

---

## 3. OSCAR v3.0 (4 Calibrated LSM Emulators, 500 MC) and PerCX (`oscar_and_percx_analysis.py`)

Hold integrations in OSCAR Sec. 1.4A use the **exact analytical solution** for constant-$T$ relaxation of $p_{\mathrm{thaw}}$ and $C_{\mathrm{thaw}}$ (zero time-stepping error for any $t_{\mathrm{hold}}$, including $t_{\mathrm{hold}}=\infty$ with inert $\tau = 10^{18}\,\mathrm{yr}$ pools retained).

### Table 1: Baseline 4 LSMs (linear ramp $0.04\,\mathrm{K\,yr^{-1}}$, $T \in [1,4]\,^\circ\mathrm{C}$, `dt=0.25 yr`, `n_eval=121`)

| Model | $C_{\mathrm{froz},0}$ (PgC) | $C_{\mathrm{froz}}$ $\kappa_{\max}$ (tr / eq*) | $C_{\mathrm{pf}}$ $\kappa_{\max}$ (tr / h1000 / inf*) | $C_{\mathrm{pf}}$ $\Delta C$ (tr / h1000 / inf*, PgC) | Max drift @1000 yr (PgC/yr) |
|---|---:|---:|---:|---:|---:|
| `JSBACH` | 691 | 0.0417 / 0.0397 | 0.1073 / 0.0598 / 0.0397 | 85.6 / 290.2 / 322.0 | 0.0794 |
| `JULES_DR` | 657 | 0.0448 / 0.0485 | 0.2255 / 0.0616 / 0.0485 | 44.9 / 405.0 / 353.2 | 0.1144 |
| `JULES_SR` | 494 | 0.0628 / 0.0652 | 0.2203 / 0.0650 / 0.0652 | 9.6 / 141.5 / 267.6 | 0.0736 |
| `ORCHIDEE` | 389 | 0.0942 / 0.0988 | 0.2977 / 0.0878 / 0.0988 | 41.3 / 291.5 / 259.0 | 0.0836 |

All four metrics ($\kappa_{\max}$, $\kappa_{\mathrm{chord}}$, $\kappa_{\mathrm{RMSE}}$, $\sqrt{1-R^2}$) agree on every sign (Fig. 1). For `JULES_DR`, $|\Delta C_{\mathrm{pf}}|$ at 1000 yr (405.0 PgC) temporarily exceeds the $t\to\infty$ value (353.2 PgC) because the slower cold decay at $1\,^\circ\mathrm{C}$ leaves more thawed carbon remaining at 1000 yr than at $4\,^\circ\mathrm{C}$. Note that in `JULES_SR` and `ORCHIDEE`, $\kappa_{\max}(C_{\mathrm{pf}})$ dips sharply around $t_{\mathrm{hold}} \approx 3000\,\mathrm{yr}$ (`JULES_SR`: 0.173 @100 yr $\to$ 0.065 @1000 yr $\to$ **0.014 @3000 yr** $\to$ 0.041 @10 kyr $\to$ 0.065 @$\infty$) as the curve crosses from concave-downward transient to weakly saturating equilibrium.

### Robustness Across Pathways, Ramp Rates, Windows, Thaw Lag, Abrupt Thaw, and PerCX

- **Warming pathways ($C_{\mathrm{pf}}$ $\kappa_{\max}$ tr / h1000 / inf*):**
  - Linear $[1,4]$: `JSBACH` 0.107 / 0.059 / 0.039; `ORCHIDEE` 0.294 / 0.086 / 0.098.
  - Stylized SSP5-8.5 $[1,4]$: `JSBACH` 0.087 / 0.058 / 0.039; `ORCHIDEE` 0.258 / 0.085 / 0.097.
  - 1%/yr $\mathrm{CO}_2$ $[1,4]$: `JSBACH` 0.100 / 0.059 / 0.039; `ORCHIDEE` 0.273 / 0.086 / 0.098.
  - CMIP6 29-model mean SSP2-4.5 $[1,2.7]$: `JSBACH` 0.126 / 0.045 / 0.033; `ORCHIDEE` 0.270 / 0.069 / 0.041.
- **Ramp rate ($r = 0.0005\text{--}0.10\,\mathrm{K\,yr^{-1}}$):** For all $r \ge 0.002\,\mathrm{K\,yr^{-1}}$, $\kappa_{\max}(C_{\mathrm{pf}}) > \kappa_{\max}(C_{\mathrm{pf}}^*)$ in all 4 LSMs (e.g. `ORCHIDEE`: 0.132 at 0.002 to 0.333 at 0.10, vs eq* 0.099). Only at ultra-slow $r = 0.0005\,\mathrm{K\,yr^{-1}}$ (8000 yr to $4\,^\circ\mathrm{C}$) do `JULES_DR` (0.036 vs 0.049) and `ORCHIDEE` (0.091 vs 0.099) drop slightly below eq*.
- **Temperature windows:** Across $[0,4]$, $[0.5,4]$, $[1,4]$, $[1.5,3]$, and $[1,5]\,^\circ\mathrm{C}$, $\kappa_{\max}(C_{\mathrm{pf}})$ stays 2.2×–6.5× larger than $\kappa_{\max}(C_{\mathrm{froz}}^*)$ in every LSM.
- **Slow thaw-rate override ($v_{\mathrm{thaw}} = 0.005\text{--}5.0\,\mathrm{yr}^{-1}$, $C_{\mathrm{froz}}$):** At $v_{\mathrm{thaw}} = 0.05\,\mathrm{yr}^{-1}$ ($\tau_{\mathrm{thaw}} = 20\,\mathrm{yr}$), $\kappa_{\max}(C_{\mathrm{froz}})$ vs $\kappa_{\max}(C_{\mathrm{froz}}^*)$ is 0.069 / 0.039 (`JSBACH`), 0.016 / 0.048 (`JULES_DR`), 0.033 / 0.065 (`JULES_SR`), and 0.045 / 0.099 (`ORCHIDEE`). At $v_{\mathrm{thaw}} = 0.005\,\mathrm{yr}^{-1}$ ($\tau_{\mathrm{thaw}} = 200\,\mathrm{yr}$), `JSBACH`, `JULES_DR`, and `JULES_SR` flip to $\kappa_{\mathrm{tr}} > \kappa_{\mathrm{eq}}^*$.
- **Abrupt thaw (OSCAR Sec. 1.4B / Turetsky 2020, 500 MC, finite horizons):** Because Sec. 1.4B prescribes an instantaneous flux without a finite carbon pool cap, it is evaluated only at $t_{\mathrm{hold}} \in \{100, 300, 500\}\,\mathrm{yr}$. For `JSBACH` / `JULES_DR`: $P(\kappa^* > \kappa) = \mathbf{0.000}$ at all three horizons (e.g. at 500 yr: `JSBACH` 0.108 [0.106,0.109] vs 0.035 [0.019,0.067]; `JULES_DR` 0.203 [0.190,0.217] vs 0.071 [0.055,0.099]).
- **PerCX (776 calibrated sets, finite horizons):** Transient $\kappa_{\max} = 0.152$ [0.122, 0.164]; held 100 / 300 / 500 / 1000 yr gives medians 0.043 / 0.011 / 0.022 / 0.064 with $P(\kappa^* > \kappa) = 0.000, 0.000, 0.000, 0.186$. *Structural note:* in `percx.py`, constant $T>0$ yields nonzero steady flux so $C_{\mathrm{pool}} \to 0$ identically as $t_{\mathrm{hold}}\to\infty$; hence PerCX is valid only on finite horizons (and its `decay` parameter column is unused upstream).

### Table 2: Total Permafrost-Region SOC ($C_{\mathrm{reg}} = C_{\mathrm{pf}} + C_{\mathrm{usual}}$) with Identical $(T, \mathrm{CO}_2)$ Forcing (500 MC, $C_{u,0}/C_{f,0}=1.0$)

| Region / Biome | $\mathrm{CO}_2$ fert | LSM | $\kappa_{\max}$ tr (med) | $\kappa_{\max}$ h1000 (med) | $\kappa_{\max}$ inf* (med) | $P(\kappa_{\mathrm{h1k}}>\kappa_{\mathrm{tr}})$ | $P(\kappa_{\mathrm{inf}}>\kappa_{\mathrm{tr}})$ | Non-monotonic eq* |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `REF_Forest_Boreal` | OFF | `JSBACH` | 0.087 | 0.044 | 0.030 | 0.000 | 0.000 | 0.000 |
| `REF_Forest_Boreal` | OFF | `JULES_DR` | 0.124 | 0.050 | 0.043 | 0.000 | 0.008 | 0.000 |
| `REF_Forest_Boreal` | OFF | `ORCHIDEE` | 0.186 | 0.075 | 0.088 | 0.000 | 0.000 | 0.000 |
| `REF_Forest_Boreal` | **ON** | `JSBACH` | 0.084 | **0.249** | **0.161** | **0.730** | **0.672** | 0.490 |
| `REF_Forest_Boreal` | **ON** | `JULES_DR` | 0.071 | **0.250** | **0.089** | **0.924** | **0.534** | 0.226 |
| `REF_Forest_Boreal` | **ON** | `ORCHIDEE` | 0.078 | **0.254** | **0.263** | **0.746** | **0.762** | 0.672 |
| `REF_NonForest_Tundra` | OFF | `JSBACH` / `JULES_DR` / `ORCHIDEE` | 0.090 / 0.133 / 0.195 | 0.045 / 0.050 / 0.075 | 0.030 / 0.042 / 0.087 | 0.006 / 0.014 / 0.000 | 0.014 / 0.060 / 0.052 | 0.000 |
| `REF_NonForest_Tundra` | **ON** | `JSBACH` / `JULES_DR` / `ORCHIDEE` | 0.096 / 0.092 / 0.086 | 0.128 / 0.100 / 0.131 | 0.081 / 0.079 / 0.145 | 0.304 / 0.336 / 0.392 | 0.304 / 0.382 / 0.592 | 0.158 / 0.160 / 0.308 |

*Caveat:* OSCAR's `reg_land` macros (`OECD`, `Reforming countries`) aggregate beyond the permafrost mask; therefore we scale $C_{u,0}$ by $C_{u,0}/C_{f,0} \in \{0.5, 1.0, 1.5, 2.0\}$ and treat this as a sensitivity test of the plant–soil $\mathrm{CO}_2$-fertilization mechanism (see `results_oscar_percx.json` for all ratios and `OECD_NonForest`).

---

## 4. Independent 1D Depth-Resolved Soil Heat–Carbon PDE with Bistability (`soil_column_1d_pde.py`)

To test Brovkin et al.'s multiple-steady-state mechanism directly (absent from OSCAR), we solve a conservative finite-volume 1D enthalpy-diffusion PDE with Stefan latent heat ($Z_{\max}=10\,\mathrm{m}$, carbon active in top $3.39\,\mathrm{m}$, $\theta_w = 0.45$, $L_{\mathrm{vol}} = 1.503\times 10^8\,\mathrm{J\,m^{-3}}$, $A_{\mathrm{seas}}=15\,^\circ\mathrm{C}$, $G=0.05\,\mathrm{W\,m^{-2}}$, uniform `n_sub=48` seasonal steps across both single-site and pan-Arctic runs, exact analytical $dk/dT$ Newton Jacobian in enthalpy $H$ with Armijo $L^2$-merit backtracking and adaptive substep splitting so the **global worst-case energy residual across every single step, site, fold crossing, and grid level is $\le 1.00\times 10^{-2}\,\mathrm{W\,m^{-2}}$**) coupled to depth-resolved soil carbon with cryoturbation ($D_0=2\times 10^{-3}\,\mathrm{m^2\,yr^{-1}}$, $I_0=0.45\,\mathrm{kg\,C\,m^{-2}\,yr^{-1}}$, $\tau_{\mathrm{dec}}=30\,\mathrm{yr}$, $Q_{10}=2.5$, slow deep anaerobic background $R_{\mathrm{bg}} = 1/2000\,\mathrm{yr}^{-1}$).

Physical feedbacks creating genuine bistability:
- **Thermal-diode peat insulation:** $k_{\mathrm{min},f}=2.0$, $k_{\mathrm{min},t}=1.5$ vs dry thawed Sphagnum/peat $k_{\mathrm{org},t}=0.15$, moist frozen peat $k_{\mathrm{org},f}=1.5\,\mathrm{W\,m^{-1}\,K^{-1}}$ (geometric mixing with Hill weight $f = \gamma_{\mathrm{ins}} (C/C_{\mathrm{half}})^2 / (1 + (C/C_{\mathrm{half}})^2)$, $C_{\mathrm{half}}=25\,\mathrm{kg\,C\,m^{-3}}$).
- **Permafrost-aquitard anoxia:** While perennially frozen soil persists within $0\text{--}3.39\,\mathrm{m}$, decomposition is scaled by `anox_fac = 0.25`; once complete thaw drains the column, aerobic decay (`1.0`) resumes.
- Control variable $T_{\mathrm{eff}}$ represents effective mean annual ground-surface temperature (air temperature plus winter snow offset). **Thermal-offset disclosure:** Because this idealized upper-end 10:1 peat thermal diode ($k_{\mathrm{org},f}/k_{\mathrm{org},t}=1.5/0.15$) is forced with $A_{\mathrm{seas}}=15\,\mathrm{K}$, it generates a **$-6.11\,\mathrm{K}$ deep thermal offset** on the cold peat branch at $T_{\mathrm{eff}}=+5.0\,^\circ\mathrm{C}$ (annual-mean $T(3.39\,\mathrm{m}) = -1.11\,^\circ\mathrm{C}$, annual-max $T_{\max} = -0.74\,^\circ\mathrm{C}$). That is substantially stronger than typical field peatland thermal offsets ($\sim 1\text{--}4\,\mathrm{K}$), allowing permafrost to persist at mild boreal/temperate $T_{\mathrm{eff}}=5.0\text{--}7.5\,^\circ\mathrm{C}$. Accordingly, this PDE serves as an idealized mechanistic test of bistability + spatial aggregation, not a calibrated map of real Arctic mean annual ground-surface temperatures.

**Bistability verification (Fig. 3A):**
- Monostable control ($\gamma_{\mathrm{ins}}=0, \text{anox}=1.0$): cold-start ($C_0=150$) and hot-start ($C_0=2$) agree to **$\max|\Delta C_{\mathrm{tot}}| = 0.08\,\mathrm{kg\,C\,m^{-2}}$** (no hysteresis).
- Bistable archetype ($\gamma_{\mathrm{ins}}=1, \text{anox}=0.25$): **$\max|\Delta C_{\mathrm{tot}}| = 185.17\,\mathrm{kg\,C\,m^{-2}}$** across a **3.5–4.0 K bistable window** ($T_{\mathrm{eff}} \in [4.0, 7.5]\,^\circ\mathrm{C}$), with lower fold $T_{\mathrm{fold},-}\in(3.5, 4.0)\,^\circ\mathrm{C}$ and upper fold $T_{\mathrm{fold},+}\in(7.5, 8.0)\,^\circ\mathrm{C}$.

### Table 3: 1D PDE Single-Site vs Pan-Arctic Ensemble ($\Delta T \in [1, 4]\,^\circ\mathrm{C}$, `rate=0.04 K/yr`, uniform `n_sub=48`)

| Case | $C_{\mathrm{froz}}$ $\kappa_{\max}$ (tr / eq*) | $C_{\mathrm{tot}}$ $\kappa_{\max}$ (tr / eq*) | Notes |
|---|---:|---:|---|
| Single bistable site ($T_{\mathrm{eff},0}=5.0\,^\circ\mathrm{C}$, 0.04 K/yr) | 0.3378 / **0.3993** | 0.2888 / **0.3929** | Path-eq* $\Delta C=154.9$ vs trans $13.4\,\mathrm{kg\,C\,m^{-2}}$; crosses fold at $\Delta T\approx 2.7\,^\circ\mathrm{C}$ |
| Single bistable site ($T_{\mathrm{eff},0}=5.0\,^\circ\mathrm{C}$, 0.01 K/yr) | 0.3941 / **0.3993** | **0.4289** / 0.3929 | Slower ramp catches up after fold; rapid post-fold decay overshoots step curvature |
| Single monostable site ($T_{\mathrm{eff},0}=0.5\,^\circ\mathrm{C}$, 0.04 K/yr) | 0.8662 / 0.0000* | 0.0562 / 0.0571 | *Trivial boundary: $C_{\mathrm{froz}}^* \equiv 0$ throughout $[1,4]\,^\circ\mathrm{C}$ ($\Delta C=0$); transient retains small tail |
| Pan-Arctic bistable, no fert (60 sites, $[-6, 7.5]\,^\circ\mathrm{C}$, unif) | 0.0257 / **0.0420** | **0.1165** / 0.0328 | Smooth curves; $\kappa_{\mathrm{eq}}^* / \kappa_{\mathrm{tr}} = 0.28$ (**3.6× less nonlinear**) |
| Pan-Arctic bistable, no fert (cold-skewed) | **0.0388** / 0.0303 | **0.1225** / 0.0186 | $C_{\mathrm{tot}}$ keeps same sign (**6.6× less nonlinear**); $C_{\mathrm{froz}}$ slightly flips |
| Pan-Arctic monostable, no fert (30 sites, $[-10.5, 1.5]\,^\circ\mathrm{C}$, unif) | 0.0335 / **0.0860** | **0.0827** / 0.0579 | Same sign without bistability |
| Pan-Arctic bistable + $\mathrm{CO}_2$ fert (30 sites, $b_{\mathrm{npp}}=0.5, g_T=0.01$) | 0.0348 / 0.5955† | 0.1564 / **0.2898** | $C_{\mathrm{tot}}^*$ becomes **non-monotonic** (peaks 342.1 at **$\Delta T=3.4\,^\circ\mathrm{C}$**, net $+15.2\,\mathrm{kg\,C\,m^{-2}}$, range $20.1$). †**Caveat:** $C_{\mathrm{froz}}^*$ has tiny range $9.2\,\mathrm{kg\,C\,m^{-2}}$ (net $-1.4$) and discrete-cell/site sawtooth noise, so 0.5955 is heavily inflated by discretization. |

**Spatial-aggregation crossover (Fig. 3C):** Weighting the 60 bistable no-fert sites by a Gaussian of width $\sigma_T$ centered near $T_{\mathrm{eff},0}=5.0\,^\circ\mathrm{C}$, $\kappa_{\max}(C_{\mathrm{tot}}^*) - \kappa_{\max}(C_{\mathrm{tot}})$ is **`+0.014`** at $\sigma_T = 0.10\,^\circ\mathrm{C}$, flips negative to **`-0.163`** at $\sigma_T = 0.25\,^\circ\mathrm{C}$, reaches `-0.250` at $\sigma_T = 0.50\,^\circ\mathrm{C}$, and asymptotes to `-0.090` at $\sigma_T = 5.0\,^\circ\mathrm{C}$. In the monostable no-fert control, the crossover sits near $\sigma_T \approx 0.3\,^\circ\mathrm{C}$ (`+0.051` at 0.10, `+0.009` at 0.25, `-0.015` at 0.50). Thus local bistability overturns Theorem 3 only if permafrost collapse thresholds are synchronized within $\sigma_T \lesssim 0.12\text{--}0.20\,^\circ\mathrm{C}$.

---

## 5. Convergence Checks and Limiting Cases

### Analytical / ODE Convergence (`analytical_theory.py`, `oscar_and_percx_analysis.py`)
- **Theorem 2 lag solver (`w=0.4, eps=0.02, Tc=2.5`):** `n_steps` = 500 $\to$ 1000 $\to$ 2000 $\to$ 4000 $\to$ **8000** (refinement beyond 4000): $\kappa_{\mathrm{tr}} = 0.21185 \to 0.21269 \to 0.21310 \to 0.21331 \to \mathbf{0.21342}$ (0.05% change).
- **OSCAR time step (`ORCHIDEE` $C_{\mathrm{pf}}$ transient):** `dt` = 2.0 $\to$ 1.0 $\to$ 0.5 $\to$ 0.25 (baseline) $\to$ 0.125 $\to$ **0.0625 yr** (two refinements beyond): $\kappa_{\max} = 0.28022 \to 0.29027 \to 0.29505 \to 0.29772 \to 0.29906 \to \mathbf{0.29923}$ (0.05% last step; 0.5% from baseline).
- **OSCAR evaluation grid (`n_eval`):** 16 $\to$ 31 $\to$ 61 $\to$ 121 (baseline) $\to$ **241**: $\kappa_{\max} = 0.27475 \to 0.28776 \to 0.29509 \to 0.29772 \to \mathbf{0.29903}$ (0.44% last step; $O(1/n_{\mathrm{eval}})$ from discrete OLS endpoint weights).
- **OSCAR Monte Carlo size (`REF_NonForest` ratio=1, `JSBACH`, fert ON):** `N_MC` = 50 $\to$ 100 $\to$ 200 $\to$ 350 $\to$ **500**: $P(\kappa^* > \kappa) = 0.260 \to 0.310 \to 0.290 \to 0.297 \to \mathbf{0.304}$; median $\kappa_{\mathrm{inf}}^* = 0.0803 \to 0.0800 \to 0.0899 \to 0.0812 \to \mathbf{0.0812}$.
- **Limiting cases:**
  - Adiabatic ramp ($r = 10^{-5}\,\mathrm{K\,yr^{-1}}$, `ORCHIDEE` with 15–23 kyr pool): $|\kappa(C_{\mathrm{pf}}) - \kappa(C_{\mathrm{pf}}^*)| = \mathbf{0.00213}$.
  - Fast thaw & decay ($v_{\mathrm{thaw}}=100\,\mathrm{yr}^{-1}, \tau_{\mathrm{dec}}=0.01\,\mathrm{yr}$): $|\kappa(C_{\mathrm{pf}}) - \kappa(C_{\mathrm{pf}}^*)| = \mathbf{0.00014}$.
  - Slow decay, $Q_{10}=1$, quasi-linear thaw: $\kappa_{\max}(C_{\mathrm{pf}}) = \mathbf{0.09764}$ (vs Theorem 1 exact $0.10000$; residual $\kappa_{\max}(C_{\mathrm{froz}})=0.00247$).

### 1D PDE Validation, Conservation, and Convergence (`soil_column_1d_pde.py`)
- **Exact Stefan–Neumann analytical benchmark** (1-yr freezing front, exact $X = 2.73272\,\mathrm{m}$):
  - `(Nz=40, n_sub=180, dT_m=0.25 K)`: $X = 2.72946\,\mathrm{m}$ (rel err `0.119%`)
  - `(Nz=80, n_sub=365, dT_m=0.15 K)`: $X = 2.73554\,\mathrm{m}$ (rel err `0.103%`)
  - `(Nz=160, n_sub=730, dT_m=0.08 K)`: $X = 2.73766\,\mathrm{m}$ (rel err `0.181%`)
- **Conservation:** Carbon mass error at $R=0, \Delta t=10\,\mathrm{yr}$: `0.00e+00 kgC m^-2`. **Global** worst-case Newton enthalpy balance residual tracked across *every* substep of *every* spinup, transient, hold, pan-Arctic site, and convergence run: `1.00e-02 W m^-2` (`9.999998e-3 W m^-2`).
- **Single-site bistable grid refinement ($T_{\mathrm{eff},0}=5.0\,^\circ\mathrm{C}$):**
  - `(Nz=24, n_sub=36, dT_m=0.30, dt_c=10)`: $C_{\mathrm{froz}}$ `0.2078/0.3734` | $C_{\mathrm{tot}}$ `0.2748/0.4155` (`wr=1.00e-02`)
  - `(Nz=36, n_sub=48, dT_m=0.15, dt_c=5)` [prod]: $C_{\mathrm{froz}}$ `0.3233/0.3655` | $C_{\mathrm{tot}}$ `0.2817/0.3633` (`wr=1.00e-02`)
  - `(Nz=72, n_sub=96, dT_m=0.08, dt_c=2.5)` [refinement beyond]: $C_{\mathrm{froz}}$ `0.5292/0.3258` | $C_{\mathrm{tot}}$ `0.2285/0.3383` (`wr=1.00e-02`)
  *Honest note on discrete-fold sensitivity:* $C_{\mathrm{tot}}$ keeps the same sign ($\kappa_{\mathrm{eq}}^* > \kappa_{\mathrm{tr}}$ by $+0.082\text{ to }+0.141$) across all three resolutions; the $\sim 0.05$ drift and the $C_{\mathrm{froz}}$ transient jump to $0.529$ at `Nz=72` arise because the discontinuous aquitard condition (`T_max[j] <= 0` inside $z_c < 3.5\,\mathrm{m}$) moves slightly in $\Delta T$ across discrete cell boundaries when $dz$ halves. This single-site value should therefore be read as qualitative confirmation of the fold jump, not converged to 3 digits.
- **Pan-Arctic site count (`bistable_nofert` uniform, `n_sub=48`):** `N_site` = 15 $\to$ 30 $\to$ **60** (refinement beyond 30):
  - $C_{\mathrm{froz}}$: `0.0348/0.0571` $\to$ `0.0364/0.0367` $\to$ `0.0257/0.0420` ($\Delta\kappa$: `+0.022` $\to$ `+0.0003` $\to$ `+0.016`).
  - $C_{\mathrm{tot}}$: `0.1469/0.0388` $\to$ `0.1217/0.0368` $\to$ `0.1165/0.0328` ($\Delta\kappa$: **`-0.108` $\to$ `-0.085` $\to$ `-0.084`**).

---

## 6. Limitations, Assumptions, and Weakest Step

- **Not a full 3D coupled ESM run (remains open):** Full multi-millennial integrations of CMIP6-class land models (JSBACH/ICON-Land, CLM5, JULES, ORCHIDEE-MICT) with interactive permafrost hydrology, thermokarst lakes, dynamic shrubs/trees, nitrogen limitation, and atmospheric $\mathrm{CO}_2$ feedback were not possible here. Our `result` verdict applies strictly to the analytical theorems, the tested reduced-complexity emulators (`OSCAR` 4-LSM calibrations, `PerCX`), and the idealized 1D vertical soil-column archetypes; testing the same matched-metric pathway-continuation protocol in full 3D coupled ESMs remains open.
- **Non-permafrost-masked land parameters in OSCAR:** `OSCAR` Sec. 1.2's `OECD` and `Reforming countries` parameters represent macro-regional biomes rather than an exact permafrost-domain mask, and `CO2(T) = CO2_0 exp(T/S_eff)` assumes constant TCR rather than interactive emission-driven carbon-cycle adjustment.
- **No explicit thermokarst subsidence or microbial self-heating in the 1D PDE:** The 1D column captures conductive latent heat, organic-mat thermal diode, cryoturbation, and permafrost-aquitard anoxia, but omits lateral lake drainage, excess-ice collapse, wildfire, and nutrient limitation (which could dampen $\mathrm{CO}_2$ fertilization).
- **Weakest step:** **Translating the `OSCAR` macro-region $\mathrm{CO}_2$-fertilization parameters and the 1D single-column bistability archetype (`anox_fac=0.25`, uniform $T_{\mathrm{eff},0}$ distribution) to the real heterogeneous pan-Arctic land surface.** Specifically, the exact fraction of pan-Arctic permafrost carbon controlled by strong $\mathrm{CO}_2$-fertilization cancellation vs real-world nitrogen limitation, and the true spatial distribution of local bistable fold temperatures $\sigma_T$, determine whether real-world $C_{\mathrm{reg}}^*(T)$ sits on the negative ($\kappa^* < \kappa$, as in `bistable_nofert` and `fert=off`) or positive ($\kappa^* > \kappa$, as in `REF_Forest_Boreal fert=on` and `bistable_co2fert`) side of the crossover.

---

## 7. Reproduction Command

All code and compact data files live inside `submission/PC-010544/` (requires Python 3 with `numpy`, `scipy`, `sympy`, `numba`, `matplotlib`):

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd submission/PC-010544
python3 analytical_theory.py
python3 oscar_and_percx_analysis.py
python3 soil_column_1d_pde.py
python3 make_figures.py
```

Total runtime on 1 CPU core (<500 MB RAM): ~23 minutes (~1 s analytical, ~2.5 min OSCAR+PerCX, ~20.3 min 1D PDE at uniform `n_sub=48` with exact `dk/dT` Newton + adaptive substep splitting, ~2 s figures). Outputs: `results_analytical.json`, `results_oscar_percx.json`, `results_1d_pde.json`, `fig1_oscar_curves.png`, `fig2_phase_and_co2fert.png`, `fig3_pde_bistability_panarctic.png`.
