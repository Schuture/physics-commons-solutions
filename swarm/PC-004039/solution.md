# PC-004039: Wind-Cap Bifurcation, Scaling-Exponent Anomaly, and Collapse Fates of Collisionally Built Very Massive and Supermassive Stars

**Draft status:** Ready for independent verification (`submission/PC-004039/result.json` not yet written).  
**Exact reproduction command:**
```bash
OMP_NUM_THREADS=1 python3 -W ignore::DeprecationWarning work/PC-004039/extract_bifrost_vectors.py && OMP_NUM_THREADS=1 python3 -W ignore::DeprecationWarning -u work/PC-004039/run_all.py && python3 -W ignore::DeprecationWarning work/PC-004039/make_figures.py
```
**Runtime & hardware:** ~244 s on 1 CPU core (`numpy 2.2.6`, `scipy 1.15.3`, `pandas 2.3.3`, `matplotlib 3.10.8`, `pymupdf`; total folder size ~2 MB).

---

## Executive Summary & Main Claims

Rantala et al. (2026, `arXiv:2601.07917v2`, BIFROST) already mapped the bare $(M_{\rm cl}, \Sigma_h, Z)$ runaway grid for $10^4\lesssim M_{\rm cl}\lesssim 10^6\,M_\odot$, $4\times 10^3\lesssim \Sigma_h\lesssim 4\times 10^6\,M_\odot\,\mathrm{pc}^{-2}$, and $0.01\le Z/Z_\odot\le 1.0$ under uncapped Vink (2018) winds. Here we extract **exact machine-precision vector data** from `2601.07917v2` Figs. 5, 9, 10, 11, B1 (all 60 individual runs), and C1 (6 time-series), build a coupled collisional-growth + primary/secondary ejecta + multi-law wind ODE and vectorized stochastic Poisson collision-chain Monte Carlo (calibrated with **3 global parameters** against **29 BIFROST constraints**, spanning 1.7 decades in $\Sigma_h$ and 2.0 decades in $Z$, `LOZO RMSE = 0.139 dex`), and resolve three open quantitative questions:

1. **Partial decomposition of the BIFROST $M_\bullet \propto f_{\rm wind}^{-0.12\pm 0.01}$ anomaly (Appendix B):**
   - Exact steady-state equilibrium predicts $M_{\rm eq}\propto f_{\rm wind}^{-1/2.1} = f_{\rm wind}^{-0.476}$ (or $-1/(2.1-\alpha_g)=-2.416$ with naive constant-density gravitational focusing $\alpha_g=1+\delta(0.1)=1.686$).
   - By contrast, the BIFROST `Fig. 5` mass-budget scaling across `HD9Z1/Z2` (`Fig. 9–10`) shows **supply-limited accretion** nearly independent of primary mass ($m_{\rm gain}=13{,}327\text{–}17{,}367\,M_\odot$ at $Z=0.01\,Z_\odot$ vs $17{,}849\text{–}21{,}622\,M_\odot$ at $0.10\,Z_\odot$ despite a $2\times$ difference in $m_\star$).
   - Factorial ablation at `I3D5Z5` ($\Sigma_h=2.943\times 10^5\,M_\odot\,\mathrm{pc}^{-2}, Z=0.10\,Z_\odot$) flattens the predicted slope from **`-0.476`** toward (but not fully matching) BIFROST's **`-0.116` mean** (`-0.083` max):
     1. Steady-state equilibrium (`A0`, $C=0$): **`-0.4762`** (exact analytic match to `2.2e-11`).
     2. Finite stellar lifetime + decaying supply + primary/secondary ejecta $C=0.3$ (`A2`→`A3`, uniform boost): **`-0.3997 → -0.3626`**.
     3. The **`>600 M_sun` Appendix B wind-boost cliff** (`A4` ODE / `A5` MC mean): **`-0.2265 / -0.2501`** — because BIFROST Appendix B boosts winds *only* for $m_\star>600\,M_\odot$, creating a hard Filippov reflecting floor at $600\,M_\odot$ (whereas `Fig. 5` from $Z=0.10\to 1.00\,Z_\odot$, where metallicity boosts winds at *all* masses, exhibits a steep **`-0.574`** effective slope vs $\log_{10}(Z^{0.74})$!).
     4. **Illustrative delayed mass-delivery test** (`A8`, flat `[2.3, 3.5] Myr` window motivated qualitatively by raster `Fig. 2` `0.10 Z_sun`, though several Fig. 2 runs already reach `500–800 M_sun` during `0.3–2.0 Myr`; gives $t_{\rm eff}/\tau_{\rm wind}\approx 0.31$): **`-0.1640` (ODE)**, **`-0.1506` (MC mean, unshifted `t_life∈[2.5, 4.0] Myr`: `[1391, 1209, 736]`)**, and **`-0.1972` (MC mean with shifted `t_life∈[3.2, 4.0] Myr`)**. Even `A8` leaves a **`0.035–0.081` (`~3.5–8σ`) residual** vs `-0.116`, plausibly from binary/merger retention bias (`n=7` retained at $f_{\rm wind}=8$ vs `10` at $f_{\rm wind}=2$ in `Fig. B1`) and exact stochastic late-collision timing. *(Also note `fig1(c)` shows a systematic residual tilt across $(\Sigma_h, Z)$: overpredicting low-$\Sigma_h$/high-$Z$ by up to `0.303 dex` [`2.01×`] while underpredicting `Sigma_h=2.9e5` at $Z\le 0.3\,Z_\odot$.)*
   - **Falsifiable prediction (`A7`):** In ultra-dense clusters where $M_\bullet\gg 600\,M_\odot$ and $t_{\rm eff}/\tau_{\rm wind}\gtrsim 0.85\text{–}1.96$, the `600 M_sun` cliff is never reached and our calibrated model predicts steep equilibrium slopes: **`-0.447` (`HD9Z1`, $M(f=1)=5{,}683\,M_\odot$)** and **`-0.518` (`HD9Z2`, $2{,}303\,M_\odot$)**.

2. **Critical wind-cap bifurcation $\dot m_{\rm max,crit}(\Sigma_h, Z)$ & exact reconciliation of Vergara+2025 vs Rantala+2026:**
   - **Metallicity convention mismatch uncovered directly in the opened papers:** Vergara et al. (2025, `arXiv:2505.07491v2`, Table 1 & §5.1) simulate **absolute metallicity $Z = 0.01$** ($\approx 0.50\,Z_\odot$ for $Z_\odot=0.02$ in BIFROST, or $0.714\,Z_\odot$ for $Z_\odot=0.014$ in GENEC) — *not* $0.01\,Z_\odot$! Yet Rantala et al. (2026, §4.2 & Appendix C) benchmarked it against their $Z=0.01\,Z_\odot$ ($Z=0.0002$) simulations.
   - At matched $Z=0.50\,Z_\odot$, Vink (2018) hits the LBV cap $\dot m_{\rm max}=1.5\times 10^{-4}\,M_\odot\,\mathrm{yr}^{-1}$ at just **`429 M_sun`** (`379 M_sun` at $0.714\,Z_\odot$, vs `1,704 M_sun` at $0.01\,Z_\odot$) and predicts **`3.27 M_sun/yr`** at $5\times 10^4\,M_\odot$ (`21,800×` above the cap).
   - **Factor-by-factor bridge (`V1 → V6b`, ODE):** Removing the wind cap at *matched* $Z=0.50\,Z_\odot$ collapses $m_{\rm final}$ by **`11.4×`** (**`13,789 → 1,214 M_sun`**; `13.0×` to `1,063 M_sun` at $Z=0.714\,Z_\odot$), far larger than the **`2.5×`** drop at mismatched $Z=0.01\,Z_\odot$ (`13,800 → 5,554 M_sun`). Cluster scale (`V3→V4`) accounts for **`1.73×`** (`34,042 → 19,733`), primary+secondary ejecta (`V4→V5`) for **`1.43×`** (`19,733 → 13,789`), lifetime (`V2→V3`) for **`1.05×`** (`35,687 → 34,042`), and late-MS radius inflation (`V1`: `35,687` supply-only, `40,384` with $\gamma_R=0.25$ late-MS boost vs `56,997 M_sun` in `NBODY6++GPU`).
   - **Critical cap threshold:** Reaching $m_{\rm final}>2.5\times 10^4\,M_\odot$ within 4 Myr under $\dot m_{\rm max}=1.5\times 10^{-4}\,M_\odot\,\mathrm{yr}^{-1}$ requires **$\Sigma_h \gtrsim 5.6\text{–}5.7\times 10^6\,M_\odot\,\mathrm{pc}^{-2}$** (ratio-scaled Vergara+2025 $\Sigma_h \approx 5.42\times 10^6$ sits right at this threshold, while Rantala+2026 Eq. 11 gives `9.93e6` and King $W_0=6$ $r_{\rm 2D}\approx 0.075\text{ pc}$ gives `1.66e7`; BIFROST `HD9Z1` is at $3.15\times 10^6$). At $\Sigma_h=10^7\,M_\odot\,\mathrm{pc}^{-2}$, crossing $2.5\times 10^4\,M_\odot$ requires $\dot m_{\rm max}\le 5.0\text{–}5.6\times 10^{-3}\,M_\odot\,\mathrm{yr}^{-1}$ across $Z\in[10^{-3},1.0]\,Z_\odot$. Meanwhile, the Gieles et al. (2018) photon-momentum limit ($f=3, Z^{0.8}$) closely mirrors the $1.5\times 10^{-4}$ cap at $Z\le 0.1\,Z_\odot$ (`14,091` vs `13,800 M_sun` at `HD9Z1`), yet diverges toward strong quenching at $Z=1.0\,Z_\odot$ (`1,926` vs `43,853 M_sun` at $\Sigma_h=10^7$).

3. **Collapse-fate phase maps & $(f_R, C, f_{\rm He})$ sensitivity:**
   - Across our 273-cell $(\Sigma_h, Z)\in[3.16\times 10^4, 10^7]\,M_\odot\,\mathrm{pc}^{-2}\times[10^{-3},1.0]\,Z_\odot$ grid (assuming $f_{\rm He}=1.0$, Farmer+2019 `M_He` thresholds `32` [PPI], `64` [`M_He,int`], and `>=130 M_sun` [direct collapse, citing Heger+2003], and Nagele+2023 Table 1 metal-enriched GR-instability thresholds `34.7–49.2k M_sun`, **clamped consistently at `49,230 M_sun` below $Z=0.01\,Z_\odot$** so zero-$Z$ Pop III thresholds are not mixed into the grid): **uncapped Vink (2018)**, **unscaled Gieles+2018**, and **`Gieles+2018` ($Z^{0.8}$)** all yield **`273/273` `DC_IMBH`** (never reaching metal-enriched GR instability; `vink18` max `21,454 M_sun`, `gieles18_Z08` max `44,337 M_sun` at $10^7, 10^{-3}\,Z_\odot$). The **LBV cap ($1.5\times 10^{-4}$)** opens **`5/273` `GR_instab_SMS` cells** at $\Sigma_h=10^7, Z\ge 0.1\,Z_\odot$ (where Nagele+2023's mass-loss GR onset drops to $34.7\text{–}42.2\text{k}\,M_\odot$). Our *illustrative* **`Sabhahit+2023/2025` wind-kink proxy** yields **`263/273` `DC_IMBH`** and **`10/273` `PISN_disrupt` cells** ($m_{\rm final}=72.7\text{–}122.1\,M_\odot$ at $\Sigma_h\le 1.33\times 10^5, Z\ge 0.316\,Z_\odot$). *(Separate Pop III note: if zero-$Z$ Nagele+2022 `26–30k M_sun` GRISN thresholds applied instead, `cap1p5e4`, `gieles18_Z08`, and `sabhahit_kink_Z08` at $\Sigma_h\ge 7.5\times 10^6$ would enter the Pop III GR-instability window.)*
   - **Sensitivity:** Under partial-mixing cores ($f_{\rm He}=0.4$), `I3D4Z8` ($m_{\rm final}=325.7\,M_\odot$) drops from `DC_IMBH` into **`PISN_disrupt`**. At `HD9Z1_cap1p5`, sweeping radius inflation $f_R\in[1,100]$ (with $\gamma_R=0.35$) and collisional loss $C\in[0,0.9]$ spans a **`44×` range** from **`2,298 M_sun`** ($f_R=1, C=0.9$) to **`101,034 M_sun`** ($f_R=100, C=0.0$), triggering **`GR_instab_SMS`** at $f_R=100, C\le 0.3$.

---

## 1. Opened Literature & Primary Data Extraction

Only directly opened papers are cited for numbers or formulas:
- **Rantala et al. (2026, *MNRAS* 549, 4, `arXiv:2601.07917v2`)** — full PDF & text opened (Secs. 2.2–2.4, 3.2–3.4, 4.1–4.2, Tables 1–5, Eqs. 2–11, Appendices A–C). Vector PDF extraction (`extract_bifrost_vectors.py` → `bifrost_data.json`) reproduces paper values to **$\le 1\,M_\odot$**:
  - `Fig. B1`: `60/60` individual runs; OLS mean slope `-0.1159`, intercept `3.0657` (matches red line identically and Eq. B1 `-0.12±0.01, +3.07±0.01`); OLS max slope `-0.0827`, intercept `3.1800` (Eq. B2 `-0.08±0.02, +3.18±0.01`).
  - `Fig. 9`: `HD9Z1` `m_max=[7263, 6996, 6131]` (text `6131–7263`), `m_end=[5988, 5084, 4747]` (text `4747–5988`), first run `gain=17367, coll=4883, wind=6590` (exact text match!); `HD9Z2` `m_max=[4704, 4496, 5414]` (text `4496–5413`), `m_end=[2118, 2302, 2301]` (text `2118–2302`), first run `gain=21622, coll=6144, wind=13500` (text `21621, 6144, 13500`).
  - **Two minor discrepancies noted in `2601.07917v2`:** (a) `Fig. 5` (`I3D5Z5` = `1,143 M_sun`) actually plots the realization **mean** (`Fig. B1` `f=1` mean = `1,143.3`, max = `1,513.3`) despite its caption saying "maximum"; (b) `Fig. C1` capped vector curves reach `[16499, 18016, 23967] M_sun` at $t=4.0\text{ Myr}$ (text states `>25,000 M_sun`).
- **Vergara et al. (2025, *A&A* 704, A321, `arXiv:2505.07491v2`)** — PDF/text opened (Table 1, Secs. 3–5, Appendices A–E). `NBODY6++GPU`: $M_{\rm cl}=5.86\times 10^5\,M_\odot$, $\rho_h=6.99\times 10^7\,M_\odot\,\mathrm{pc}^{-3}$, $r_h=0.10\text{ pc}$, **absolute $Z=0.01$**, $m_{\rm VMS}=5.7362\times 10^4\,M_\odot$ at $4.67\text{ Myr}$ (end of MS / onset of HeMS, p. 8) and $56{,}996.91\,M_\odot$ at $4.69\text{ Myr}$ (p. 7), collapsing to $M_\bullet=51{,}625.99\,M_\odot$ (`10%` neutrino loss), late-MS $R_{\rm TMS}$ cap $2\times 10^5\,R_\odot$ (Eqs. D.1–D.2). *(The LBV cap `f_LBV ~ 1.5 -> 1.5e-4 M_sun/yr` is quoted by `Rantala+2026` §2.2.3 & §4.2 for `Belczynski+2010`/`Kamlah+2022a` level C rather than printed verbatim in `2505.07491.pdf`.)*
- **Fujii et al. (2024, *Science*, `arXiv:2406.06772`)** — PDF text opened (Eqs. 1–6, Supp.): confirms identical Vink (2018) wind formula (Eq. 1) and $\dot m_{\rm col}\sim 0.03\,\dot M_{\rm SF}$.
- **Gieles et al. (2018, *MNRAS* 478, 2461, `arXiv:1804.04682`)** — PDF text opened (§3.3, Eqs. 22–23): photon-momentum limit $\max(\dot m_{\rm wind}) = \frac{f L}{a c}\sqrt{\frac{R}{2Gm(1-\Gamma)}}$ ($f\simeq 3, a=2.6$ for $T_{\rm eff}>20\text{ kK}$, optional $Z^{0.8}$).
- **Sabhahit et al. (2023, `arXiv:2306.11785`) & Sabhahit et al. (2025, `arXiv:2512.13782v2`)** — arXiv HTML opened: wind kink at $\Gamma_e\approx 0.43$ ($M_\star\approx 60\,M_\odot$), where the **$\Gamma$-scaling** steepens from `~2` to `~5` while at fixed $\log L=6.0$ mass-loss rates scale with decreasing mass at slope **`~10`**, lowering single-star PISN metallicity threshold to $Z_\odot/20=0.05\,Z_\odot$. *(Exact PoWR$^{\rm HD}$ grid tables are not bundled, so our `sabhahit_kink` law is an illustrative bracket.)*
- **Farmer et al. (2019, `arXiv:1910.12874`)** — PDF text opened: $M_{\rm He}$ thresholds `32–60 M_sun` (PPI), `M_He,int ≈ 64 M_sun` (PISN lower edge for one group; `58 M_sun` for another), and `M_He ≳ 130 M_sun` (direct collapse, citing Heger et al. 2003), max BH below gap `~45 M_sun`. **Costa et al. (2021, `arXiv:2010.02242`)** & **Woosley & Heger (2021, `arXiv:2103.07933`)** — abstracts opened (lower-edge uncertainty bracket `65–70 M_sun`).
- **Nagele et al. (2022, `arXiv:2205.10493v2`)** — HTML opened: Pop III He-core GRISN window `2.6–3.0×10^4 M_sun`. **Nagele et al. (2023, `arXiv:2301.01941v3`)** — HTML & Table 1 opened: metal-enriched mass-loss SMS GR radial instability onset at $M_f = 34{,}680\,M_\odot$ ($Z_\odot$), $42{,}230\,M_\odot$ ($0.1\,Z_\odot$), and $49{,}230\,M_\odot$ ($0.01\,Z_\odot$).

---

## 2. Model, Calibration & Verification

### 2.1 Governing Equations (`vms_physics.py`, `collision_model.py`)
We evolve $[m, m_{\rm gain}, m_{\rm coll}, m_{\rm wind}]$ via adaptive `RK45` with exact Filippov sliding-mode pinning at the discontinuous $m_{\rm boost}=600\,M_\odot$ Appendix B cliff (zero step chattering, exact boundary-exit mass bookkeeping), alongside a vectorized Strang-split inhomogeneous Poisson collision-chain MC (`alpha_imf=1.35`, `m2∈[0.5, 150] M_sun`, `p_vms_merger=0.005`, random `m0∈[110,150]`, `t_life∈[2.5, 4.0] Myr`):
- **Supply law:** $\dot m_{\rm gain} = A_{\rm seg}\,(\Sigma_h/2.943\times 10^5)^{\alpha_\Sigma}\,(1+t/t_{\rm dec})^{-1.1}\,[1-e^{-(t/0.08)^2}]$, with optional radius factor $(R/R_{\rm ref})^{\gamma_R}$ and reservoir cap $0.5\,M_{\rm cl}$.
- **Collisional ejecta:** $m_{\rm loss} = \frac{Cq}{(1+q)^2}(m_1+m_2)$ (`C=0.3`, BIFROST Eq. 2), giving exact continuum ratio $\epsilon_{\rm ej} = C/(1+q)\to C$ as $q\to 0$.
- **Exact analytic Appendix A check:** For $m_0\to m_f$ at $q\ll 1$, $f_{\rm loss,cumu} = \frac{C}{1-C}(1-m_0/m_f) = \mathbf{0.214286}$ ($C=0.3, 1000\to 2000\,M_\odot$), matching BIFROST's `0.214` identically.
- **Joint 3-parameter calibration (`joint_fig5_fig9_3p`):** Fitting `(A_seg, alpha_Sigma, t_dec)` to 23 `Fig. 5` points + 6 `Fig. 9` `HD9Z1/Z2` mass-budget points yields **$A_{\rm seg}=3.258\times 10^{-3}\,M_\odot\,\mathrm{yr}^{-1}$, $\alpha_\Sigma=0.985$, $t_{\rm dec}=0.277\text{ Myr}$** (`Fig. 5` in-sample RMSE `0.134 dex`, **LOZO RMSE `0.139 dex`**, max `0.303 dex`). Compare against pure-`Fig. 5`-only fitting (`alpha_Sigma=1.562`), which over-predicted `HD9Z1` `m_max` by `3.8×` (`27,189` vs `6,131–7,263 M_sun`), whereas `joint_fig5_fig9_3p` reproduces `HD9Z1/Z2` remarkably closely:
  - `HD9Z1`: `m_max = 7,080` (obs `6,131–7,263`), `m_final = 5,683` (`4,747–5,988`), `m_gain = 19,911` (`13,327–17,367`).
  - `HD9Z2`: `m_max = 4,287` (obs `4,496–5,414`), `m_final = 2,303` (`2,118–2,302`), `m_gain = 19,911` (`17,849–21,622`).
  - `Fig. C1` (`1.5e-4` cap at `t=4 Myr`): `13,800 M_sun` (obs `[16,499, 18,016, 23,967] M_sun`; the `+20–70%` excess in full $N$-body reflects enhanced gravitational focusing as $m_\star$ climbs above $10^4\,M_\odot$, noted in `2601.07917v2` §4.2).

### 2.2 Verification & Convergence Summary
![Verification and convergence](fig4_verification_convergence.png)

| Check | Result | Exact / Reference | Error |
|---|---|---|---|
| Appendix A limit ($C=0.3$, $1000\to 2000\,M_\odot$, $q=0.5/m$) | `0.21419` (Kroupa `0.21326`, seg `0.20451`) | `0.214286` (paper `0.214`) | **`4.46e-4`** |
| Steady-state slope ($\dot m_{\rm gain}=\text{const}, C=0$) | `-0.47621266` (`m_eq(f=1)=1868.222`) | `-1/2.1 = -0.47619048` | **`2.22e-11`** (`1.38e-10` on `m_eq`) |
| Steady-state focusing ($\dot m_{\rm gain}\propto m^{0.5}$) | `-0.62500000` | `-1/(2.1-0.5) = -0.625` | **`2.86e-12`** |
| Mass conservation (all ODE & MC runs) | `max |m - (m0 + mg - mc - mw)|` | `0` | **`<= 5.7e-11 M_sun`** (ODE), **`<= 8.6e-12`** (MC) |
| ODE tolerance (`rtol=1e-5 → 1e-11`, smooth) | `860.606798 → 860.606781` | `rtol=1e-11` | **`5.4e-10`** at `1e-7`, **`5.1e-11`** at `1e-9` |
| ODE tolerance (Filippov `600 M_sun` cliff, `f=8`) | `600.000000` (all 4 tols) | `600.0` | **`0.0`** (`cons <= 8.0e-13`) |
| MC ensemble (`N=1e3 → 1e4 → 1e5`, `f=1/f=8`) | `mean_f1: 871.0→867.2→868.1`, `f8: 583.7→584.6→584.7` | `1e5` (`18.6 s`, `SEM=0.33/0.07`) | Two-pt slope `-0.1925→-0.1896→-0.1901` |
| MC `dt` (`0.02 → 0.01 → 0.005 Myr`, `N=2e4`) | `584.88 → 584.69 → 584.79` | `0.005 Myr` | **`0.016%`** (`0.01 vs 0.005`) |

---

## 3. Core Results

### 3.1 Resolving the $M_\bullet \propto f_{\rm wind}^{-0.12\pm 0.01}$ Anomaly
![Decomposition of f_wind anomaly and LOZO validation](fig1_fwind_anomaly.png)

| Model Step (`I3D5Z5`, $Z=0.1\,Z_\odot$) | Slope ($d\log M_\bullet/d\log W$) | $M(f=0.125)$ | $M(f=1)$ | $M(f=8)$ |
|---|---:|---:|---:|---:|
| **BIFROST Fig. B1 mean (60 exact runs)** | **`-0.1159`** (`-0.12±0.01`) | `1,424` | `1,143` | `881` |
| **BIFROST Fig. B1 max (60 exact runs)** | **`-0.0827`** (`-0.08±0.02`) | `1,973` | `1,513` | `1,348` |
| `A0`: Steady state, const supply, $C=0$ | `-0.4762` | `3,615` | `1,343` | `499` |
| `A1`: Steady state, focusing $\alpha_g=1.686$ | `-2.4155` | — | — | — |
| `A2`: Finite $t_{\rm life}$, decaying supply, $C=0$, uniform | `-0.3997` | `1,779` | `1,024` | `350` |
| `A3`: + ejecta ($C=0.3$, both), uniform boost | `-0.3626` | `1,359` | `861` | `308` |
| `A4`: + **`>600 M_sun` Appendix B cliff** (ODE) | **`-0.2265`** | `1,347` | `861` | `600` |
| `A5`: Full stochastic MC + `600 M_sun` cliff (mean / max10) | `-0.2501 / -0.2879` | `1,463 / 1,915` | `930 / 1,151` | `588 / 643` |
| `A6`: Full stochastic MC, uniform boost (mean / max10) | `-0.3622 / -0.3486` | `1,475 / 1,921` | `930 / 1,151` | `333 / 461` |
| `A8`: Delayed `Fig. 2` `[2.3, 3.5] Myr` + cliff (ODE / MC `t_life=[3.2,4.0]`) | `-0.1640 / -0.1972` | `1,544 / 1,865` | `1,353 / 1,548` | `759 / 809` |
| `A8u`: Delayed `Fig. 2` MC mean (unshifted `t_life=[2.5,4.0]`) | **`-0.1506`** | `1,391` | `1,209` | `736` |
| `A7`: **Prediction** `HD9Z1` / `HD9Z2` (no cliff hit) | **`-0.4469 / -0.5179`** | `11,553 / 6,788` | `5,683 / 2,303` | `1,891 / 801` |
| **BIFROST Fig. 5** ($Z=0.10\to 1.00\,Z_\odot$ vs $Z^{0.74}$) | **`-0.5738`** | — | `1,143` | `448` ($Z=1$) |

**Equilibrium-time diagnostic:** Defining $\tau_{\rm wind} = m/\dot m_{\rm wind}$, `I3D5Z5` (delayed `Fig. 2`, $t_{\rm eff}\approx 1.0\text{ Myr}$) has $t_{\rm eff}/\tau_{\rm wind} = \mathbf{0.312}$ (transient supply-dominated regime!), while `HD9Z1` ($0.854$) and `HD9Z2` ($1.961$) sit in the wind-equilibrium regime where we predict slopes near `-0.45` to `-0.52`.

### 3.2 Wind-Cap Bifurcation & Vergara+2025 vs Rantala+2026 Reconciliation
![Wind-cap bifurcation and Vergara vs Rantala bridge](fig2_windcap_bifurcation.png)

| Case | $Z/Z_\odot$ | $\Sigma_h$ ($M_\odot\,\mathrm{pc}^{-2}$) | $M_{\rm cl}$ ($M_\odot$) | Law / Cap | $m_{\rm final}$ (base) | $m_{\rm final}$ ($\gamma_R=0.25$) | $m_{\rm hit}$ (`1.5e-4`) | $\dot m_{\rm Vink}(50\text{k})$ |
|---|---:|---:|---:|---|---:|---:|---:|---:|
| `V1`: Vergara-like ($t=4.67$, sec-only, late $R$) | 0.500 | `5.42e6` | `5.86e5` | cap `1.5e-4` | **35,687** | **40,384** | `429` | `3.27` |
| `V2`: → BIFROST $R_{\rm ZAMS}$ | 0.500 | `5.42e6` | `5.86e5` | cap `1.5e-4` | 35,687 | 35,687 | `429` | `3.27` |
| `V3`: → $t_{\rm life}=4.0\text{ Myr}$ | 0.500 | `5.42e6` | `5.86e5` | cap `1.5e-4` | 34,042 | 34,042 | `429` | `3.27` |
| `V4`: → HD9 cluster scale | 0.500 | `3.15e6` | `2.50e5` | cap `1.5e-4` | 19,733 | 19,733 | `429` | `3.27` |
| `V5`: → $C=0.3$ both (primary+secondary) | 0.500 | `3.15e6` | `2.50e5` | cap `1.5e-4` | 13,789 | 13,789 | `429` | `3.27` |
| `V6`: → **UNCAP at matched $Z=0.50$** | 0.500 | `3.15e6` | `2.50e5` | Vink18 | **1,214** | 1,214 | `429` | `3.27` |
| `V6b`: → **UNCAP at GENEC $Z=0.714$** | 0.714 | `3.15e6` | `2.50e5` | Vink18 | **1,063** | 1,063 | `379` | `4.26` |
| `V7`: HD9Z1 capped (mismatched $Z=0.01$) | 0.010 | `3.15e6` | `2.50e5` | cap `1.5e-4` | 13,800 | 13,800 | `1,704` | `0.181` |
| `V8`: HD9Z1 uncapped (mismatched $Z=0.01$) | 0.010 | `3.15e6` | `2.50e5` | Vink18 | 5,554 | 5,554 | `1,704` | `0.181` |
| `V9`: Vergara-like + `Gieles+18` | 0.500 | `5.42e6` | `5.86e5` | Gieles18 | 2,673 | 5,385 | `429` | `3.27` |
| `V10`: Vergara-like + uncapped Vink18 | 0.500 | `5.42e6` | `5.86e5` | Vink18 | 1,662 | 2,883 | `429` | `3.27` |

*(Selected `windcap_grid.csv` thresholds: at $\Sigma_h=3.16\times 10^6$, $\dot m_{\rm max,crit,7k}=1.91\text{–}2.07\times 10^{-3}\,M_\odot\,\mathrm{yr}^{-1}$ for $Z=0.01\text{–}1.0\,Z_\odot$ [`inf` at $10^{-3}$]; at $\Sigma_h=10^7$, $\dot m_{\rm max,crit,25k}=4.96\text{–}5.59\times 10^{-3}\,M_\odot\,\mathrm{yr}^{-1}$ across $Z=10^{-3}\text{–}1.0\,Z_\odot$.)*

### 3.3 Collapse-Fate Phase Maps & $(f_R, C, f_{\rm He})$ Sensitivity
![Collapse-fate phase maps and radius/ejecta sensitivity](fig3_collapse_fates.png)

- **Wind-law comparison across 273 cells ($\Sigma_h\in[3.16\times 10^4, 10^7]$, $Z\in[10^{-3}, 1.0]\,Z_\odot$, $f_{\rm He}=1.0$, `m_gr` clamped at `49,230 M_sun` below `Z=0.01 Z_sun`):**
  - `vink18`: `273 DC_IMBH` (max `21,454 M_sun`).
  - `cap1p5e4`: `268 DC_IMBH`, **`5 GR_instab_SMS`** (at $\Sigma_h=10^7, Z\ge 0.1\,Z_\odot$: `43,853–43,856 M_sun`).
  - `gieles18` (unscaled): `273 DC_IMBH`.
  - `gieles18_Z08`: **`273 DC_IMBH`** (max `44,337 M_sun` at $10^7, 10^{-3}\,Z_\odot$; below clamped `49,230 M_sun`).
  - `sabhahit_kink_Z08` *(illustrative bracket)*: `263 DC_IMBH`, **`10 PISN_disrupt`** ($m_{\rm final}=72.7\text{–}122.1\,M_\odot$ at $\Sigma_h\le 1.33\times 10^5, Z\ge 0.316\,Z_\odot$).
- **Sensitivity (`threshold_sensitivity.csv` & `radius_ejecta_sensitivity.csv`):**
  - Core fraction $f_{\rm He}=0.4$ flips `I3D4Z8` (`325.7 M_sun`) from `DC_IMBH` into **`PISN_disrupt`** (regardless of `pi_low_he=64` vs `70 M_sun`).
  - At `HD9Z1_cap1p5` ($\gamma_R=0.35$): $m_{\rm final}$ drops from `19,797 → 13,800 → 2,298 M_sun` across $C=0, 0.3, 0.9$ at $f_R=1$, rises to `44,878 / 31,367 / 4,980` at $f_R=10$, and reaches **`101,034 / 70,688 M_sun` (`GR_instab_SMS`)** at $f_R=100, C\le 0.3$ (vs `10,825` at $C=0.9$).
  - At `I3D3Z1_uncap` ($6.34\times 10^4, 0.01\,Z_\odot$): spans `235.6 M_sun` ($f_R=1, C=0.9$) to `1,819.2 M_sun` ($f_R=100, C=0$).

---

## 4. Weakest Steps, Scope & What Remains Open

- **Weakest steps:** (1) We do **not** run direct $N$-body dynamics, gas accretion, or 1D stellar-structure/hydrodynamics, so our calibrated hybrid supply law omits binary-hardening pauses (`Vergara+2025` Fig. 7), ejection/GW-recoil losses, and feedback of runaway mass growth onto cluster core relaxation; (2) constant collisional loss `C=0.3` ignores catastrophic envelope stripping in extended EMS collisions (flagged in `2601.07917v2` §2.2.1–2.2.2, citing `Reinoso+2023`, `Ramírez-Galeano+2025`, and `Roman-Garza+2026`; no numbers from unopened full texts are quoted); (3) the illustrative `A8` delayed-burst timing window `[2.3, 3.5] Myr` is motivated qualitatively by raster `Fig. 2` (`0.10 Z_sun`, where several runs already grow during `0.3–2.0 Myr`) rather than vector-extracted `I3D5Z5` collision histories, leaving a `0.035–0.081` residual relative to `-0.116`; (4) `sabhahit_kink_Z08` is an illustrative scaling bracket because exact `PoWR^HD` grids are not bundled in `2512.13782v2`; (5) $M_{\rm He}/m_{\rm final}$ is bracketed over `[0.4, 1.0]` rather than evolved in `MESA`/`GENEC`.
- **What remains open:** Direct $N$-body + hydrodynamical cluster simulations incorporating (i) self-consistent Eddington-dependent optically thick VMS winds (`PoWR^HD` / Sabhahit+2025) and non-equilibrium thermal-state inflation $R(m, \dot m)$, (ii) matched-metallicity re-runs comparing `BIFROST` vs `NBODY6++GPU`/`MOCCA` at $Z=0.01$ absolute (`0.50 Z_sun`), (iii) testing our falsifiable prediction of slope `-0.45` to `-0.52` for wind-boost experiments in `HD9Z1`/`HD9Z2`, and (iv) extending the grid to $M_{\rm cl}>10^6\,M_\odot$, $Z<0.01\,Z_\odot$, and gas-rich starburst accretion.

## Files in `work/PC-004039/`
- Scripts: `extract_bifrost_vectors.py`, `vms_physics.py`, `collision_model.py`, `run_all.py`, `make_figures.py`
- Data: `bifrost_data.json`, `results.json`, `fig5_fit_table.csv`, `lozo_table.csv`, `ode_tol_convergence.csv`, `mc_convergence.csv`, `fwind_ablation.csv`, `mc_fwind_cliff.csv`, `windcap_grid.csv`, `vergara_rantala_reconciliation.csv`, `collapse_fate_grid.csv`, `radius_ejecta_sensitivity.csv`, `threshold_sensitivity.csv`
- Figures: `fig1_fwind_anomaly.png`, `fig2_windcap_bifurcation.png`, `fig3_collapse_fates.png`, `fig4_verification_convergence.png`
