# PC-007892: Thermal and Nonthermal Electron Energy Partition in Impulsive Solar Flares

**Verdict (candidate):** `partial` (generalized analytical + converged 1D/2D Fokker–Planck kinetic transport model benchmarked against digitized `kglobal`/PIC data, with exact conservation and dual-definition diagnostics; **not** a self-consistent 2D/3D electron–proton PIC or `kglobal` reconnection parameter scan, because `kglobal` is not open-source and self-consistent $\Phi_\parallel(\beta_e, B_g/B_0)$, $\Delta T_{\rm dir}(\beta_e, B_g/B_0)$, and $\tau_r/\tau_{\rm esc}$ remain external inputs).

**Reproduction command** (single CPU core, `< 4 GB` RAM, `~67 s` runtime):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 submission/PC-007892/run_experiments.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 submission/PC-007892/make_figures.py
```
Outputs: `submission/PC-007892/data/results.json` (`169.7 KB`), `submission/PC-007892/data/digitized_benchmarks.json`, and `submission/PC-007892/figures/fig{1,2,3}_*.png`.

---

## 1. Exact Open Question and Literature Gap Check

**Question (PC-007892):** When coronal magnetic reconnection transfers energy to electrons in an impulsive solar flare, what physical conditions determine the **source** electron energy-gain partition $f_{\rm nt} = \Delta E_{\rm nt} / (\Delta E_{\rm th} + \Delta E_{\rm nt})$ between the near-thermal bulk and the accelerated tail, distinguishing **direct bulk heating at release** from **later collisional thermalization** during propagation?

**Gap confirmed across 20 opened primary arXiv papers (through October 2026):**
- **Arnold et al. (2021)** (`2011.01147`, PRL 126, 135101) perform a 2D `kglobal` guide-field scan ($B_g/B_0 \in \{0.10, 0.25, 0.40, 0.50, 0.65, 0.80, 1.00\}$; note text lists `0.6`, whereas Fig. 2a inset legend and plotted star centroids in Figs. 3a/4c/4d sit at `0.644–0.645` = `0.65`) at **fixed** $\beta = \beta_e + \beta_i = 0.25$ ($T_{e0} = T_{i0} = 0.0625\,m_i C_{A0}^2$). Their analytic 1D model (arXiv v4 Eqs. 1–3; Supplemental Eqs. 7–11) derives the spectral index $\delta' = 1 + \tau_r/(g\tau_{\rm esc})$ with $g = (1 + 2 B_g^2/B_x^2)^{-1}$, but omits $E_\parallel$/$\Phi_\parallel$, direct slow-shock bulk heating $\Delta T_{\rm dir}$, Coulomb thermalization, pitch-angle anisotropy, and firehose backreaction, and plots *total* $E_{\rm nt}/E_{\rm tot}$ rather than *energy-gain* partition $\Delta E_{\rm nt}/\Delta E_{\rm tot}$.
- **Da, Drake & Swisdak (2026)** (`2609.12215`, ApJL) run a single 2D `kglobal` simulation with spatially varying guide field ($B_z/B_x \approx 0.72/1.03 = 0.70 \to 0.20/1.25 = 0.16$ in Fig. 1a; text quotes $\sim 0.75 \to 0.2$), reporting $T_e(t)$ and a threshold number fraction ($W > 3 W_{\rm th,late}$), not an energy partition law $f_{\rm nt}(\beta_e, B_g/B_0)$.
- **Yin, Drake & Swisdak (2025)** (`2508.00119`) study *proton-versus-electron* heating in `kglobal` ($\Delta T_i/\Delta T_e \approx 4$ for $T_{e0}=T_{i0}$, mass-ratio scan $m_i/m_e = 25\text{–}400$, initial exhaust-entry scaling $\Delta \mathcal{E}_e \sim (\beta_{e0} m_e/m_i)^{1/2} m_i C_A^2$); **Yin et al. (2024, 2026)** (`2401.14500`, `2512.13394`) treat the particle-ion extension and $W_{\max}(L_0)$.
- **Allred, Kerr, Guidoni, Dahlin, Swisdak, Karpen & Tenishev (2026)** (`2610.02149`) couple ARMS $\to$ `kglobal` ($\beta \approx 0.1$, $B_g/B_0 = 0.3$, $\kappa \approx 2.9 \Rightarrow p = \kappa + 0.5 = 3.4$) $\to$ RADYN+FP, without mapping $f_{\rm nt}(\beta_e, B_g/B_0, \Phi_\parallel)$.
- **Hoshino (2023)** (`2302.13517`, ApJ) maps 2D PIC thermal/nonthermal partition ($\varepsilon_{\rm ene}$, $\varepsilon'_{\rm ene}$, Eqs. 12 & 14) over $(T_0/mc^2, B_G/B_0)$, but for **electron–positron pair plasma** ($m_i=m_e$), not nonrelativistic electron–proton coronal plasma.
- **Rowan, Sironi & Narayan (2017, 2019)** (`1708.04627`, `1901.05438`) fit *species* irreversible heating partition $q_{ue,\rm irr}(\beta_i, b_g, T_{e0}/T_{i0}, \sigma_w)$ (Eq. 19 in 2019), not thermal-vs-nonthermal electron partition.
- **Li et al. (2015, 2018a, 2018b, 2019, 2023)** (`1505.02166`, `1801.02255`, `1807.03427`, `1909.01911`, `2302.12737`) and **Zhang et al. (2021)** (`2105.04521`) establish low-$\beta$ nonthermal dominance ($66\%$ number / $90\%$ energy at $\beta_e=0.007$ vs $17\%$ number at $\beta_e=0.2$ in Li+15; $p \approx 4$ with $1/\tau_{\rm esc}\approx 3\alpha$ in 3D Li+19; $\sim 20\%$ number / $\sim 50\%$ energy above $\varepsilon_{le}\sim 0.2 m_i V_A^2$ at $\beta=0.02, b_g=0.2$ in 3D Zhang+21; relativistic FP model in Li+23), without a nonrelativistic coronal source partition model separating direct bulk heating from Coulomb thermalization.
- **Observational diagnostics:** **Luo, Kontar & Bhattacharjee (2026)** (`2511.14077`, ApJ 996:58; warm-target $\kappa = 5.04\text{–}5.14$ for M3.5 flare), **Sharykin et al. (2026)** (`2607.10048`, C2.8 event $E_{\rm nonth}\approx U_{\rm th}$), **Singh, Joshi & Mithun (2026)** (`2610.16551`, confined X2.0 flare), and **Rajhans et al. (2025)** (`2504.17928`, MMS magnetotail $R_{\epsilon,e}\sim 30\text{–}60\%$, $\kappa_e \sim 3\text{–}5$). None yields a source partition theory.

---

## 2. Model Formulation and Exact Analytical Results

All energies and temperatures are normalized to $m_i C_{A0}^2$ (so $\beta_e = 8\pi n_e T_{e0}/B_0^2 = 2 T_{e0}$ and initial mean energy $W_0 = \frac{3}{2} T_{e0} = \frac{3}{4}\beta_e$); all times are normalized to the baseline convective/trapping escape time $\tau_{\rm esc0}$. The dimensionless Fermi efficiency parameter is
$$\Lambda \equiv \alpha_F \tau_{\rm esc0} = \frac{g(b_g)\,\tau_{\rm esc0}}{\tau_r}, \qquad g(b_g) = \frac{1}{1 + 2 b_g^2}, \qquad b_g \equiv \frac{B_g}{B_x}.$$

### 2.1 Generalized 1D Energy Fokker–Planck Equation
$$\frac{\partial F}{\partial t} + \frac{\partial}{\partial W}\!\left[(\alpha_F W + \dot{W}_\parallel) F - D_c(W)\!\left(\frac{\partial F}{\partial W} + \left(\frac{1}{T_{\rm bg}} - \frac{1}{2W}\right) F\right)\right] + \frac{F}{\tau_{\rm esc}(W)} = \frac{F_{\rm inj}(W; T_{\rm inj}, \Phi_\parallel)}{\tau_{\rm esc0}},$$
where:
- **Direct bulk heating at release** raises the injected Maxwellian core from $T_{e0}$ to $T_{\rm inj} = T_{e0} + \Delta T_{\rm dir}$ ($\Delta W_{\rm dir} = \frac{3}{2}\Delta T_{\rm dir}$, representing slow-shock reflection and ohmic/exhaust-entry bulk heating);
- **Large-scale parallel electric field** enters either as a **localized entry potential drop** $e\Phi_\parallel$ shifting $F_{\rm inj}(W) \propto F_M(W - e\Phi_\parallel; T_{\rm inj})\Theta(W - e\Phi_\parallel)$ or as a **distributed drift** $W_\parallel = \dot{W}_\parallel \tau_{\rm esc0}$ (positive for DC acceleration, negative for ambipolar trapping);
- **Isotropic electron–electron Coulomb thermalization** uses the exact Chandrasekhar–Spitzer diffusion coefficient
  $$D_c(W) = 2 \nu_c T_{\rm bg}^{5/2} W^{-1/2} \psi\!\left(\frac{W}{T_{\rm bg}}\right), \qquad \psi(x) = \frac{1}{2}\!\left[\operatorname{erf}(\sqrt{x}) - \frac{2}{\sqrt{\pi}}\sqrt{x}e^{-x}\right] = \frac{1}{2}P\!\left(\tfrac{3}{2}, x\right),$$
  which has exact zero flux on $F_M(W; T_{\rm bg}) \propto W^{1/2} e^{-W/T_{\rm bg}}$. Discretization uses a **Scharfetter–Gummel / Chang–Cooper** Bernoulli-function M-matrix with exact discrete logarithmic factor $\frac{1}{2}\ln(W_{i+1}/W_i)/\Delta W_c - T_{\rm bg}^{-1}$, guaranteeing strict positivity ($F \ge 0$), exact discrete Maxwellian equilibrium, and machine-precision particle and energy conservation (with collisional heat transfer $-\int \mathcal{J}_c\,dW > 0$ explicitly separated into the background bath).

### 2.2 Generalized 2D Guiding-Center $(W, \mu)$ Fokker–Planck Equation
$$\frac{\partial F}{\partial t} + \frac{\partial}{\partial W}(\dot{W} F) + \frac{\partial}{\partial \mu}\!\left(\dot{\mu} F - \frac{\nu_{\rm sc}}{2}(1-\mu^2)\frac{\partial F}{\partial \mu}\right) + \frac{F}{\tau_{\rm esc}(W, \mu)} = \frac{1}{2} F_{\rm inj}(W),$$
with $\dot{W} = [3\Lambda\mu^2 + \frac{3}{2}\Lambda_{\rm bet}(1-\mu^2)]W + E_\parallel \sqrt{2W}\mu$ and $\dot{\mu} = [\frac{3}{2}\Lambda - \frac{3}{4}\Lambda_{\rm bet}]\mu(1-\mu^2) + E_\parallel(1-\mu^2)/\sqrt{2W}$, preserving $W_\perp = W(1-\mu^2)$ under pure Fermi ($\Lambda_{\rm bet} = E_\parallel = 0$) and matching the 1D isotropic drift $\langle 3\Lambda\mu^2 \rangle = \Lambda$ as $\nu_{\rm sc}\tau_{\rm esc0} \to \infty$.

### 2.3 Exact Analytical Limits ($\nu_c = 0$, constant $\tau_{\rm esc} = 1$)
1. **Exact pure-Fermi spectrum** ($W_\parallel = \Phi_\parallel = 0$, $x = W/T_{\rm inj}$, $p = 1 + 1/\Lambda$):
   $$F(W) = \frac{2}{\sqrt{\pi}\,\Lambda T_{\rm inj}}\, x^{-p}\,\gamma\!\left(p + \tfrac{1}{2},\, x\right) \xrightarrow{x\gg p} \propto W^{-p}, \qquad p = 1 + \frac{\tau_r}{\tau_{\rm esc0}}(1 + 2 b_g^2).$$
2. **Exact combined Fermi + distributed $E_\parallel$ Green's function** ($W_s = W_\parallel / \Lambda$):
   $$F(W) = \frac{1}{\Lambda}(W + W_s)^{-(1+1/\Lambda)} \int_0^W (W' + W_s)^{1/\Lambda} F_{\rm inj}(W')\,dW' \xrightarrow{b_g \to \infty\;(\Lambda \to 0)} \frac{1}{W_\parallel}\int_0^W e^{-(W-W')/W_\parallel} F_{\rm inj}(W')\,dW'.$$
   Thus strong $B_g$ eliminates the power-law tail, leaving only an exponential $E_\parallel$ tail (or pure Maxwellian as $W_\parallel \to 0$).
3. **Exact steady-state mean energy and channel gain split** ($\Lambda < 1$):
   $$\langle W \rangle = \frac{W_0 + \Delta W_{\rm dir} + e\Phi_\parallel + W_\parallel}{1 - \Lambda}, \qquad \Delta W_{\rm Fermi} = \Lambda \langle W \rangle, \qquad \Delta W_{\rm tot} = \frac{\Delta W_{\rm dir} + e\Phi_\parallel + W_\parallel + \Lambda W_0}{1 - \Lambda}.$$
4. **Closed-box homogeneous Fermi theorem:** In a periodic box without escape ($\tau_{\rm esc} = \infty$), any spatially uniform multiplicative rate $\dot{W} = \alpha(t) W$ rescales a Maxwellian strictly into a hotter Maxwellian $F_M(W; T_0 e^{\int \alpha\,dt})$, giving $f_{\rm nt} \equiv 0$. A nonthermal tail requires residence-time dispersion (escape/mixing across active and inactive regions).
5. **Exact zero-scattering 2D Fermi limit ($\nu_{\rm sc} = 0$):** Because only $W_\parallel$ grows while $W_\perp$ is conserved, the asymptotic tail index is $p_{\rm aniso} = 1 + \frac{1}{3\Lambda}$ (**3× harder** than isotropic $p_{\rm iso} = 1 + \frac{1}{\Lambda}$), and the steady mean energy $\langle W \rangle = W_{\rm inj}[\frac{2}{3} + \frac{1}{3(1 - 3\Lambda)}]$ diverges at $\Lambda = \frac{1}{3}$ rather than $\Lambda = 1$.
6. **Firehose / free-energy-regulated high-$\beta_e$ limit:** Requiring parallel gain $\Delta W_e = \frac{\Lambda}{1-\Lambda} W_{\rm inj} \le \Delta W_{\rm cap}(b_g) \equiv \frac{1}{2} c_{\rm FH}(1 + b_g^2)$ yields the explicit $(\beta_e, b_g)$ effective index:
   $$\Lambda_{\rm eff}(\beta_e, b_g) = \min\!\left[\frac{\tau_{\rm esc0}}{\tau_r(1+2b_g^2)},\; \frac{\Delta W_{\rm cap}(b_g)}{\frac{3}{4}\beta_e + \Delta W_{\rm dir} + \Delta W_{\rm cap}(b_g)}\right], \qquad p_{\rm eff} \xrightarrow{\beta_e \gg 1} 2 + \frac{3\beta_e}{4\Delta W_{\rm cap}(b_g)} \to \infty,$$
   forcing $\Delta W_e / W_0 \propto \beta_e^{-1} \to 0$ and $f_{\rm nt} \to 0$ at high $\beta_e$.
7. **Single-$\kappa$ observational relation:** Since $F_\kappa(W) \propto W^{-(\kappa+1/2)}$ for nonrelativistic $W \gg \kappa T_{\kappa M}$, identifying $\kappa = p - \frac{1}{2} = \frac{1}{2} + \Lambda^{-1}$ gives the exact single-$\kappa$ nonthermal energy fraction $f_{\rm nt}^{1\kappa,\rm renorm} = \frac{3}{2\kappa}$ (versus Hoshino Eq. 12 fixed-prefactor and Oka+13/Arnold+21 Eq. 5–6 matching at $W = T_{\kappa M}$).

### 2.4 Dual (and Diagnostic) Definitions of $f_{\rm nt}$
Every computed spectrum is evaluated using:
- **$f_{\rm nt,E}^{\rm A21,free}$:** Unconstrained dual $M + \kappa$ fit (Arnold+21 Eqs. 4–6), total energy $E_{\rm nt}/E_{\rm tot}$.
- **$f_{\rm nt,E}^{\rm pin}$:** Same dual $M + \kappa$ fit with $T_M$ pinned to the known direct-heating core temperature $T_{\rm inj}$ (removes core-absorption degeneracy!).
- **$f_{\rm nt,E}^{>M(T_{\rm inj})}$:** Model-independent excess energy above the unaccelerated injected Maxwellian $F_M(W; T_{\rm inj})$.
- **$f_{\rm nt,E}^{M+\rm tail}$:** Excess energy above a fitted low-energy Maxwellian core ($W \le 2.5 W_{\rm peak}$, 5× overshoot penalty).
- **$f_{\rm nt,gain}^{\rm net}$ / $f_{\rm nt,gain}^{\rm H14}$:** Energy-*gain* fractions $(E_{\rm nt} - N_{\rm nt} E_0)/(E_{\rm tot} - E_0)$ and $E_{\rm nt}/(E_{\rm nt} + \Delta E_{\rm th})$ (Hoshino+23 Eq. 14).
- **$f_{\rm nt,E}^{1\kappa}$:** Single-$\kappa$ warm-target proxies ($\frac{3}{2\kappa}$, Hoshino Eq. 12 fixed-prefactor, and Oka+13 Eq. 5–6).

---

## 3. Verification of Exact Analytical Limits & Conservation

From `data/results.json` (`analytical_checks`):

| Test case | $p_{\rm num}$ | $p_{\rm exact}$ | $\langle W\rangle$ rel. err | $L_1$ error vs exact | Particle err | Energy err |
|---|---:|---:|---:|---:|---:|---:|
| Pure Fermi $\Lambda=0.15$ ($N_E=1200$) | 7.282 | 7.667 | $2.60\times 10^{-3}$ | $1.59\times 10^{-3}$ | $\le 10^{-14}$ | $2.51\times 10^{-16}$ |
| Pure Fermi $\Lambda=0.25$ | 4.855 | 5.000 | $4.92\times 10^{-3}$ | $2.45\times 10^{-3}$ | $\le 10^{-14}$ | $2.21\times 10^{-16}$ |
| Pure Fermi $\Lambda=0.40$ | 3.437 | 3.500 | $9.89\times 10^{-3}$ | $3.42\times 10^{-3}$ | $\le 10^{-14}$ | $0.00$ |
| Pure Fermi $\Lambda=0.55$ | 2.781 | 2.818 | $1.71\times 10^{-2}$ | $4.07\times 10^{-3}$ | $\le 10^{-14}$ | $2.62\times 10^{-16}$ |
| Fermi+$E_\parallel$ ($\Lambda=0.35, W_\parallel=0.05$) | — | — | $1.05\times 10^{-2}$ | $5.45\times 10^{-3}$ | $\le 10^{-14}$ | $6.21\times 10^{-16}$ |
| Fermi+$E_\parallel$ ($\Lambda=0.20, W_\parallel=0.10$) | — | — | $7.48\times 10^{-3}$ | $5.84\times 10^{-3}$ | $\le 10^{-14}$ | $4.55\times 10^{-16}$ |
| Pure $E_\parallel$ / strong-$B_g$ ($\Lambda=0, W_\parallel=0.10$) | exp. | exp. | $3.78\times 10^{-3}$ | $5.62\times 10^{-3}$ | $\le 10^{-14}$ | $0.00$ |
| Coulomb eq. ($\Lambda=0, \nu_c=10$) | Maxw. | Maxw. | $<10^{-13}$ | $3.38\times 10^{-14}$ | $\le 10^{-14}$ | $7.74\times 10^{-14}$ |
| Closed-box Coulomb relax ($t=10$) | — | — | — | — | $2.22\times 10^{-14}$ | $1.44\times 10^{-14}$ |

*(Note: $p_{\rm num}$ is slightly below $p_{\rm exact}$ on the fixed window $[10 T_{e0}, 100 T_{e0}]$ due to first-order upwind numerical diffusion $\mathcal{O}(N_E^{-1})$ and minor curvature near $10 T_{e0}$; refinement in §6 converges strictly as $\mathcal{O}(N_E^{-1})$.)*

**2D anisotropic-to-isotropic Fermi bridge** ($\Lambda = 0.20$, $N_E=240, N_\mu=48$; exact $p_{\rm aniso} = 2.667$, $p_{\rm iso} = 6.000$; `particle_err` $\le 10^{-13}$):

| $\nu_{\rm sc}\tau_{\rm esc0}$ | $p_{\rm num}$ | $\langle W\rangle$ | $T_\parallel/T_\perp$ | $f_{\rm nt,E}^{\rm A21,free}$ (%) | $L_1$ vs exact limit |
|---:|---:|---:|---:|---:|---:|
| 0.0 | 2.772 | 0.1450 *(exact: 0.140625)* | 2.51 | 28.6 | 0.0202 (vs aniso) |
| 0.2 | 3.318 | 0.1313 | 1.63 | 20.4 | — |
| 1.0 | 4.330 | 0.1228 | 1.18 | 13.5 | — |
| 5.0 | 4.995 | 0.1199 | 1.04 | 10.6 | — |
| 20.0 | 5.168 | 0.1193 | 1.01 | 10.0 | — |
| 100.0 | 5.218 | 0.1191 | 1.00 | 9.8 | 0.0086 (vs iso) |

*(Note: at $\nu_{\rm sc}=100$, exact $F(W)$ matches to $L_1 = 0.0086$ and $T_\parallel/T_\perp = 1.00$; the measured slope $5.218$ vs $6.000$ reflects the low-energy roll-over inside $[8 T_{e0}, 80 T_{e0}]$ and 1st-order $W$-upwind diffusion on $N_E=240$.)*

**High-$\beta_e$ thermal-bulk limit** (closed-box firehose-regulated, `firehose_cap = 0.10`, $t_{\rm end}=6$, $b_g=0.10$, `energy_err` $\le 8.9\times 10^{-16}$): as $\beta_e$ rises $0.005 \to 0.02 \to 0.1 \to 0.5 \to 2.0 \to 10.0$, $\Delta W / W_0$ drops monotonically $7.548 \to 2.993 \to 0.672 \to 0.135 \to 0.034 \to 0.009$, and $f_{\rm nt,E}^{M+\rm tail}$ collapses $21.44\% \to 13.69\% \to 4.81\% \to 1.10\% \to 0.27\% \to 0.08\%$.

---

## 4. Quantitative Benchmarks vs. Published `kglobal`, PIC, and Observational Data

![Benchmarks against Arnold+21 and Da+26](figures/fig1_benchmarks.png)

### 4.1 Arnold et al. (2021) `kglobal` Guide-Field Scan (`2011.01147`, $\beta = 0.25, \beta_e = 0.125$)
Figs. 3(a), 4(c), and 4(d) were digitized at 400 DPI from the arXiv PDF (`data/digitized_benchmarks.json`). Internal self-consistency check: computing $f_{\rm nt,E}^{\rm chk} = [\langle W\rangle_{\rm tot} - (1 - f_{n,\rm nt})\langle W\rangle_{\rm th}]/\langle W\rangle_{\rm tot}$ reproduces the independently plotted Fig. 4(c) asterisks to **0.03–0.56 pp** across $b_g = 0.10\text{–}0.65$ (`1.11 pp` at $b_g=0.80$; at $b_g=1.00$ the two Fig. 4d asterisks overlap at $\approx 0.140$).

**Baseline model parameters (no slope refitting):** $\tau_r/\tau_{\rm esc0} = r_i/(RL) = 0.22/0.1 = 2.2$ from Arnold+21 Fig. 3(a), and flat direct bulk heating $W_{\rm inj} = 0.145\,m_i C_{A0}^2$ ($\Delta T_{\rm dir} = 0.0342$) from the Fig. 4(d) red curve.

| $b_g$ | A21 $\delta'$ | 1D $\delta'_{\rm th}$ | A21 $\langle W\rangle$ | 1D $\langle W\rangle_{\rm th}$ / $\langle W\rangle_{\delta'}$ | A21 $f_{\rm nt,E}$ (%) | A21 $f_{\rm nt,gain}^{\rm der}$ (%) | 1D $f_{\rm nt,E}^{\rm free}$ (th/$\delta'$) | 1D $f_{\rm nt,E}^{\rm pin}$ (th/$\delta'$) | 1D $f_{\rm nt,E}^{>M(T_{\rm inj})}$ | $1\kappa$ $\frac{3}{2\kappa}$ (%) | 2D ($\nu_{\rm sc}=8$) $p$ / $\langle W\rangle$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.10 | 2.76 | 3.24 | 0.3835 | 0.2647 / 0.3119 | 75.45 | 90.4 | 29.3 / 44.5 | 47.1 / 63.6 | 50.2 | 66.4 | 2.90 / 0.289 |
| 0.25 | 3.31 | 3.48 | 0.2655 | 0.2458 / 0.2673 | 54.36 | 73.6 | 24.8 / 27.9 | 40.6 / 45.2 | 45.8 | 53.4 | 3.09 / 0.264 |
| 0.40 | 4.11 | 3.90 | 0.1952 | 0.2229 / 0.2269 | 30.14 | 48.2 | 18.8 / 16.8 | 30.9 / 27.3 | 39.4 | 41.6 | 3.43 / 0.235 |
| 0.50 | 4.55 | 4.30 | 0.1859 | 0.2094 / 0.2077 | 29.06 | 47.6 | 15.2 / 13.5 | 24.5 / 21.4 | 34.9 | 37.0 | 3.73 / 0.218 |
| 0.65 | 5.69 | 5.06 | 0.1580 | 0.1933 / 0.1872 | 9.76 | 19.1 | 10.9 / 8.7 | 16.7 / 12.8 | 28.6 | 28.9 | 4.29 / 0.199 |
| 0.80 | 6.61 | 6.02 | 0.1504 | 0.1818 / 0.1752 | 5.07 | 10.6 | 7.9 / 6.7 | 11.3 / 9.3 | 23.2 | 24.5 | 4.97 / 0.186 |
| 1.00 | 8.57 | 7.60 | 0.1400 | 0.1713 / 0.1610 | 0.40 | 1.0 | 5.3 / 4.3 | 7.1 / 5.6 | 17.7 | 18.6 | 6.02 / 0.174 |

**Key quantitative findings & RMSEs:**
- **Power-law index & mean energy:** `delta_p_RMSE = 0.54`; `W_tot_th_RMSE = 0.052`, dropping to `W_tot_dp_RMSE = 0.035` when using Arnold+21's measured $\delta'$ and $W_{\rm th}$ (at $b_g=0.25$, exact formula gives `0.2673` vs `0.2655`, a **0.7%** match!). Remaining $b_g=0.10$ deficit (`0.312` vs `0.384`) reflects partial parallel anisotropy (2D FP with $\nu_{\rm sc}\tau_{\rm esc0}=2.5\text{–}8$ hardens $p$ to `2.72–2.90` and boosts $\langle W\rangle$ to `0.289–0.313`), while the $b_g=1.00$ overshoot (`0.161` vs `0.140`) reflects finite simulation time ($t_{\rm end}\approx 8\tau_A$) at weak merger rate.
- **Discovery of unconstrained dual-$M+\kappa$ core-absorption bias:** Even on an exact pure-Fermi spectrum ($b_g=0.10, T_{\rm inj}=0.0967$), an unconstrained dual $M+\kappa$ fit shifts $T_M$ up by $+47\%$ (to `0.1420`) and absorbs Fermi energy into the core, dropping $f_{\rm nt,E}$ from `50.2%` (`>M(T_inj)`) and `47.1%` (`pinned`) to `29.3%` (`free`). Pinning $T_M = T_{\rm inj}$ cuts the Arnold+21 RMSE from **`21.9 pp` $\to$ `12.8 pp`** (fixed $g(b_g)/2.2$) and from **`17.3 pp` $\to$ `7.0 pp`** (fixed $\delta'$)!
- **Single-$\kappa$ warm-target overestimate:** At $b_g \ge 0.40$, single-$\kappa$ $\frac{3}{2\kappa}$ (e.g. Luo+26 `2511.14077`) exceeds Arnold+21's dual-$M+\kappa$ source fraction by $1.27\times\text{–}46.5\times$ (`41.6%` vs `30.1%` at $b_g=0.40$; `28.9%` vs `9.8%` at $b_g=0.65$; `18.6%` vs `0.4%` at $b_g=1.00$) because the unaccelerated slow-shock-heated core dominates density.

### 4.2 Da, Drake & Swisdak (2026) Varying-$B_g$ Hot-Onset Transition (`2609.12215`)
From Fig. 1(a), $B_g/B_x$ transitions across $t\approx 14.5\,\tau_A$ from `0.70` to `0.16` (reconnection starts at $t\approx 4.5\,\tau_A$, $T_{e0}=0.03125$). The digitized initial Maxwellian tail check confirms Da+26 Fig. 4(b)'s threshold "3× late-time peak thermal energy" means $W > 3 \times \frac{3}{2} T_{e,\rm late} = 4.5\,T_{e,\rm late}$ (exact Maxwellian value `0.00096` vs digitized `0.00111`, whereas $3 T_{e,\rm late}$ gives `0.01225`).

- **1-zone closed box** ($\alpha_0 = 0.095\,\tau_A^{-1}$, `energy_err = 1.15e-15`): matches $T_e$ rising `0.0313 -> 0.0486 (t=13.5) -> 0.0643 (t=17.0)`, with exact Maxwellian rescaling (`f_nt_E_A21_pct = 0.08–0.11%` numerical residual at $N_E=800$, converging to `0.006%` at $N_E=1600$; pinned/excess diagnostics are identically `0.0%`).
- **2-zone open sheet + inactive island storage** ($\alpha_{0,\rm act}=0.26\,\tau_A^{-1}$, $r_{\rm esc}=0.35\,\tau_A^{-1}$, $\Lambda_{\rm act}: 0.375 \to 0.707$, `N_sep_end = 1.000000000000`): produces a gradual hot-onset $T_e$ rise (`0.0313 -> 0.0435` at $t=13.5$, `0.0484` at $t=17.0$; digitized Da+26 reaches `0.0508` at $t=13.5$ and `~0.057` at $t=17.0$, so the model is ~15% cooler) and predicts the **unreported energy partition jump** from $f_{\rm nt,E}^{\rm pin} = 13.1\%$ ($t=13.5$) $\to 24.0\%$ ($t=17.0$) (and `>M(T_0)`: `32.2% -> 40.2%`; $f_n(>3W_{\rm late})$: `0.0267 -> 0.0419`). Adding energy-proportional ambipolar trapping (`trap_frac=0.25`, representing Da+26 Fig. 3a's negative $E_\parallel J_\parallel$ during low-$B_g$ expansion) suppresses late-time $T_e$ to `0.0458` and $f_{\rm nt,E}^{\rm pin}$ to `21.5%`. *(Note: Da+26's Fig. 4b reports $f_n \approx 0.010 \to 0.020$, about $2\times$ below our 2-zone values because the active-zone mass fraction and finite $t_{\rm end}$ cutoff differ.)*

### 4.3 Cross-Checks Against Other Opened PIC & Observational Studies
- **Li+19 (`1909.01911`, 3D low-$\beta$ e-p PIC):** Measured $1/\tau_{\rm esc} \approx 3\alpha \Rightarrow \Lambda = 1/3 \Rightarrow p_{\rm exact} = 1 + 3 = 4.0$, matching their reported $p \approx 4$ identically.
- **Zhang+21 (`2105.04521`, 3D kink-instability PIC, $\beta=0.02, b_g=0.2$):** Reconnected population has $\sim 20\%$ number and $\sim 50\%$ energy nonthermal ($E_{\rm nt}/n_{\rm nt} \approx 2.5$), matching Arnold+21 at $b_g=0.25$ (`54.4/19.1 = 2.84`) and our pure-Fermi `>M(T_inj)` ratio at $b_g=0.25$ (`45.79/17.33 = 2.64`).
- **Allred+26 (`2610.02149`, ARMS–`kglobal`, $\beta\approx 0.1, b_g=0.3$):** Reported $\kappa \approx 2.9 \Rightarrow p = \kappa + 0.5 = 3.4$, close to our baseline $1 + 2.2(1 + 2\times 0.3^2) = 3.60$ (`+5.8%`).
- **Li+15 (`1505.02166`, 2D e-p PIC):** Confirms qualitative low-$\beta$ dominance ($\beta_e=0.007$: $66\%$ number, $90\%$ energy) vs high-$\beta$ suppression ($\beta_e=0.2$: $17\%$ number, no power law), captured by our firehose-capped law (`dW/W0` drops `28x -> 0.11x` across $\beta_e = 0.005\text{–}3.0$).
- **Luo+26 (`2511.14077`, M3.5 warm-target):** Fitted $\kappa = 5.14$ (HXR) / $5.04$ (DEM) implies single-$\kappa$ nonthermal fractions `29.2%` ($\frac{3}{2\kappa}$), `34.5%` (Hoshino Eq. 12), and `40.2%` (Oka+13), versus only `9.8%` (A21 dual $M+\kappa$) / `16.7%` (pinned 1D) at equivalent $p = 5.64$ ($b_g \approx 0.65$) — a $1.7\times\text{–}4.1\times$ definition sensitivity.

---

## 5. Phase Maps, $E_\parallel$ Scaling, and Source vs. Collisional Thermalization

![Phase maps of firehose-capped partition and Fermi gain share](figures/fig2_phase_maps.png)

### 5.1 $(\beta_e, B_g/B_0)$ Phase Diagram (`results.json`: `beta_bg_uncapped`, `beta_bg_firehose_steady`)
- **Uncapped ($\Delta W_{\rm dir} = 0.05\,m_i C_{A0}^2$, $\tau_r/\tau_{\rm esc0}=2.2$):** Because $T_{\rm inj} = \frac{1}{2}\beta_e + \frac{1}{30}$ merely sets the energy scale, $f_{\rm nt,E}$ relative to $T_{\rm inj}$ is **scale-invariant in $\beta_e$** (`48.9–50.8%` pinned, `51.4–51.6%` `>M(T_inj)`, `31.0–31.9%` free dual $M+\kappa$ at $b_g=0$, dropping to `2.4–2.5%` / `9.8%` / `2.2–2.3%` at $b_g=1.5$). Meanwhile, the exact **channel gain share** $\Delta E_{\rm Fermi}/\Delta E_{\rm tot}$ shifts strongly with $\beta_e$: at $b_g=0$, direct bulk heating supplies `51.6%` at $\beta_e=0.005$ vs `28.6%` at $\beta_e=0.125$ vs `2.4%` at $\beta_e=3.0$ (where uncapped $\Delta W_{\rm tot}$ violates the magnetic free-energy budget!).
- **Firehose-capped open-sheet steady state ($\Delta W_{\rm cap} = 0.25(1+b_g^2)$):** Firehose saturation activates for $\beta_e \gtrsim 0.5$ at weak $b_g$:
  - $\beta_e \le 0.30$: geometry-limited (`pinned = 48.9–50.5%` at $b_g=0$, `2.4–2.5%` at $b_g=1.5$).
  - $\beta_e = 1.0$: $p_{\rm eff}$ jumps to `5.2` at $b_g=0$ (`pinned = 16.2%`), **rises non-monotonically to `22.1%` at $b_g=0.5$** (since $1+b_g^2$ stabilizes tension faster than $1/(1+2b_g^2)$ weakens curvature), then falls to `2.4%` at $b_g=1.5$.
  - $\beta_e = 3.0$: $p_{\rm eff} = 11.2$ at $b_g=0$ (`pinned = 3.4%`), peaking at `7.2%` at $b_g=1.0$ before dropping to `2.5%` at $b_g=1.5$.

### 5.2 Parallel Electric Field ($\Phi_\parallel$ vs distributed $W_\parallel$) & $\tau_r/\tau_{\rm esc0}$
- **Localized entry $\Phi_\parallel$ vs distributed $W_\parallel$** (at $\beta_e=0.125, \Delta T_{\rm dir}=0$): both yield the exact same mean energy $\langle W\rangle = (W_0 + \Phi_\parallel)/(1-\Lambda)$ (e.g., `0.264` vs `0.265` at $b_g=0.1, \Phi_\parallel=0.05$; `0.631` vs `0.636` at $\Phi_\parallel=0.25$), but produce dramatically different spectral shapes: localized $\Phi_\parallel$ preserves a sharp lower cutoff and keeps $f_{\rm nt,E}^{\rm A21,free} = 14.8\text{–}18.1\%$ ($b_g=0.1$), whereas distributed $W_\parallel$ broadens the core into a quasi-exponential distribution (`free = 1.9–2.1%`, `M+tail = 18.9–24.7%`).
- **Merger-to-escape ratio $\tau_r/\tau_{\rm esc0}$:** At $b_g=0.1, \beta_e=0.125$, reducing $\tau_r/\tau_{\rm esc0}$ from $10.0 \to 5.0 \to 3.0 \to 2.2 \to 1.8 \to 1.2$ raises $\Lambda$ from $0.098 \to 0.817$ ($p = 11.20 \to 2.22$) and free $f_{\rm nt,E}^{\rm A21}$ from `2.9% -> 77.4%` (`M+tail`: `3.4% -> 79.4%`).
- **Escape-law sensitivity ($b_g=0.1$):** Energy-dependent loss (`capped_streaming`, $\tau_{\rm esc}^{-1} = 1 + \sqrt{W/E_{\rm ref}}$) suppresses $\langle W\rangle$ from `0.264` (constant) to `0.171` ($E_{\rm ref}=4$) and `0.132` ($E_{\rm ref}=1$), cutting free $f_{\rm nt,E}^{\rm A21}$ from `30.0%` to `16.0%` and `13.9%`.

### 5.3 Direct Bulk Heating vs. Post-Release Coulomb Thermalization

![Post-release Coulomb thermalization, 2D bridge, and convergence](figures/fig3_thermalization_2d_conv.png)

- **At the source** ($b_g=0.10, \beta_e=0.125$): for coronal reconnection $\nu_c \tau_{\rm esc0} \le 0.1$, collisional reprocessing is **$\le 0.7\%$** of total energy gain (`P_coll_to_bath = 0.0012` vs `dW_dir + P_F = 0.1678`). Only when $\nu_c \tau_{\rm esc0} \ge 1$ (`6.7%`) to `10` (`35.5%`) does in-situ thermalization collapse $f_{\rm nt,E}^{\rm A21,free}$ (`30.0% -> 9.9%`).
- **During post-release propagation** (`t_prop = 0 -> 100 / nu_c`, source $b_g=0.10$ with `29.4%` direct bulk heat + `70.6%` Fermi gain, `energy_err` $\le 10^{-13}$):

| $\nu_c t_{\rm prop}$ | Direct bulk heat (% src gain) | Coll. heat to bath (% src gain) | Remaining $E_{\rm nt}/E_{\rm nt,0}$ (%) | Remaining $f_{\rm nt,E}^{>M(T_{\rm inj})}$ (%) | Remaining $f_{\rm nt,E}^{\rm A21,free}$ (%) |
|---:|---:|---:|---:|---:|---:|
| 0.0 | 29.4 | 0.0 | 100.0 | 50.5 | 30.0 |
| 0.5 | 29.4 | 3.4 | 95.3 | 49.2 | 34.0 |
| 1.0 | 29.4 | 6.5 | 91.0 | 47.9 | 35.8 |
| 2.0 | 29.4 | 11.8 | 83.4 | 45.6 | **37.7** |
| 5.0 | 29.4 | 23.6 | 66.4 | 39.5 | **37.8** |
| 10.0 | 29.4 | 35.7 | 48.9 | 32.0 | 32.5 |
| 20.0 | 29.4 | 48.0 | 31.3 | 22.8 | 20.3 |
| 50.0 | 29.4 | 59.6 | 14.9 | 12.2 | 8.8 |
| 100.0 | 29.4 | 64.3 | 8.3 | 7.2 | 4.9 |

**Key physical signature:** Because $\nu_c(W)\propto W^{-3/2}$ thermalizes core electrons much faster than power-law tail electrons, the *fractional* share $f_{\rm nt,E}^{\rm A21,free}$ **rises non-monotonically from `30.0%` to `37.8%` at $\nu_c t_{\rm prop} = 2\text{–}5$** even while absolute nonthermal energy falls by 34%! Only at $\nu_c t_{\rm prop} = 10\text{–}50$ does collisional thermalization convert `36%–60%` of the source energy gain into bulk thermal heat, making a Fermi-dominated collisionless source appear thermally dominated.

### 5.4 2D Betatron and Parallel-Loss Sensitivity ($b_g=0.25$, `particle_err` $\le 1.7\times 10^{-13}$)
At $\nu_{\rm sc}\tau_{\rm esc0}=5.0$, adding betatron cooling ($\Lambda_{\rm bet} = -0.15$) steepens $p$ from `3.034 -> 3.679` and lowers free $f_{\rm nt,E}^{\rm A21}$ from `33.4% -> 21.0%` ($\langle W\rangle: 0.266 \to 0.210$); betatron compression ($\Lambda_{\rm bet} = +0.15$) hardens $p \to 2.582$ and raises $f_{\rm nt,E}^{\rm A21} \to 51.3\%$ ($\langle W\rangle = 0.369$). Field-aligned escape (`parallel_loss`, $E_{\rm ref}=4.0, 1.0$) steepens $p$ to `3.905, 4.714` and drops $f_{\rm nt,E}^{\rm A21}$ to `21.0%, 16.4%`.

---

## 6. Full Numerical Convergence Tables (with +1 Refinement Beyond Headline)

### 6.1 1D Steady State ($b_g=0.25, \beta_e=0.125, \Delta T_{\rm dir}=0.03333, W_\parallel=0.02, \nu_c=0.1$)
| $N_E$ ($W_{\max}=200$) | $\langle W\rangle$ | $f_{\rm nt,E}^{\rm A21,free}$ (%) | $f_{\rm nt,E}^{M+\rm tail}$ (%) | $f_{\rm nt,gain}^{\rm net}$ (%) | $\kappa$ | Energy err |
|---:|---:|---:|---:|---:|---:|---:|
| 200 | 0.288130 | 3.8878 | 15.6735 | 9.8711 | 2.9067 | $3.85\times 10^{-16}$ |
| 400 | 0.278830 | 3.0291 | 13.5975 | 7.8412 | 3.0565 | $5.97\times 10^{-16}$ |
| **800 (headline)** | **0.274786** | **2.5983** | **12.6510** | **6.8122** | **3.1603** | $2.02\times 10^{-16}$ |
| **1600 (+1 ref.)** | **0.273045** | **2.4057** | **12.2186** | **6.3400** | **3.2144** | $8.13\times 10^{-16}$ |

| $W_{\max}$ ($N_E=800$) | $\langle W\rangle$ | $f_{\rm nt,E}^{\rm A21,free}$ (%) | $f_{\rm nt,gain}^{\rm net}$ (%) | Top-bin $E$ frac | Energy err |
|---:|---:|---:|---:|---:|---:|
| 30.0 | 0.274196 | 1.2968 | 3.6342 | $9.73\times 10^{-4}$ | $1.01\times 10^{-15}$ |
| 100.0 | 0.274610 | 2.3231 | 6.2132 | $1.87\times 10^{-4}$ | $2.02\times 10^{-16}$ |
| **200.0 (headline)** | **0.274786** | **2.5983** | **6.8122** | $7.30\times 10^{-5}$ | $2.02\times 10^{-16}$ |
| **600.0 (+1 ref.)** | **0.275043** | **2.6224** | **6.8713** | $8.59\times 10^{-6}$ | $6.05\times 10^{-16}$ |

### 6.2 Hardest Pure-Fermi Tail vs Exact Analytical ($b_g=0.10, \Lambda=0.4456, p_{\rm ex}=3.2440, W_{\rm ex}=0.169112$)
| $(N_E, W_{\max})$ | $\langle W\rangle$ | Rel. err vs $W_{\rm ex}$ | $p_{\rm num}$ | $L_1$ err | Top-bin $E$ frac |
|---|---:|---:|---:|---:|---:|
| (400, 200) | 0.175124 | $3.55\times 10^{-2}$ | 3.1019 | $1.05\times 10^{-2}$ | $2.11\times 10^{-4}$ |
| (800, 400) | 0.172165 | $1.81\times 10^{-2}$ | 3.1674 | $5.46\times 10^{-3}$ | $6.00\times 10^{-5}$ |
| **(1200, 400) (headline)** | **0.171126** | **$1.19\times 10^{-2}$** | **3.1923** | **$3.64\times 10^{-3}$** | $4.98\times 10^{-5}$ |
| (1600, 800) | 0.170679 | $9.27\times 10^{-3}$ | 3.2034 | $2.84\times 10^{-3}$ | $1.99\times 10^{-5}$ |
| **(2400, 1600) (+1 ref.)** | **0.170192** | **$6.39\times 10^{-3}$** | **3.2158** | **$1.97\times 10^{-3}$** | $7.73\times 10^{-6}$ |

*(Clean first-order $\mathcal{O}(N_E^{-1})$ convergence; error halves accurately when $N_E$ doubles.)*

### 6.3 1D Time-Dependent (Da+26 transition, $t_{\rm end}=17.0$)
| $\Delta t$ ($N_E=800$) | $W_{\rm end}$ | $T_{e,\rm end}$ | $f_n(>3W_{\rm late})$ | Energy err | $N_E$ ($\Delta t=0.02$) | $W_{\rm end}$ | $T_{e,\rm end}$ | $f_n(>3W_{\rm late})$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.10 | 0.096569 | 0.064380 | 0.031341 | $0.00$ | 200 | 0.100827 | 0.067218 | 0.036112 |
| 0.05 | 0.096460 | 0.064307 | 0.030949 | $0.00$ | 400 | 0.097821 | 0.065214 | 0.034171 |
| **0.02 (headline)** | **0.096395** | **0.064263** | **0.030714** | $1.15\times 10^{-15}$ | **800 (headline)** | **0.096395** | **0.064263** | **0.030714** |
| **0.01 (+1 ref.)** | **0.096374** | **0.064249** | **0.030636** | $1.30\times 10^{-15}$ | **1600 (+1 ref.)** | **0.095701** | **0.063800** | **0.030217** |

### 6.4 2D Pitch-Angle Steady State ($b_g=0.25, \Lambda_{\rm bet}=-0.05, \nu_{\rm sc}=5.0$)
| $(N_E, N_\mu)$ ($W_{\max}=200$) | $\langle W\rangle$ | $T_\parallel/T_\perp$ | $p_{\rm num}$ | $f_{\rm nt,E}^{\rm A21,free}$ (%) | Particle err | Top-bin $E$ frac |
|---|---:|---:|---:|---:|---:|---:|
| (80, 16) | 0.264664 | 1.0862 | 2.9247 | 36.8238 | $3.77\times 10^{-15}$ | $1.06\times 10^{-3}$ |
| (160, 32) | 0.246370 | 1.0885 | 3.1767 | 29.7422 | $5.11\times 10^{-15}$ | $2.11\times 10^{-4}$ |
| **(240, 48) (headline)** | **0.240997** | **1.0884** | **3.2799** | **27.4242** | $3.09\times 10^{-14}$ | $1.08\times 10^{-4}$ |
| **(320, 64) (+1 ref.)** | **0.238432** | **1.0883** | **3.3362** | **26.2882** | $2.43\times 10^{-14}$ | $7.50\times 10^{-5}$ |

And $W_{\max}$ at $(240, 48)$: `40 -> 100 -> 200 -> 400` gives $\langle W\rangle = 0.239710 \to 0.240465 \to 0.240997 \to 0.241519$ (`+0.22%` at `200 -> 400`), $T_\parallel/T_\perp = 1.0882 \to 1.0886$, $f_{\rm nt,E}^{\rm A21,free} = 27.72\% \to 27.50\% \to 27.42\% \to 27.63\%$.

---

## 7. Honest Limitations, Weakest Step, and What Remains Open

- **Weakest step:** Because this is a reduced kinetic transport model rather than a self-consistent 2D/3D electron–proton PIC or `kglobal` reconnection simulation, the macroscopic kinetic reconnection inputs — $\tau_r/\tau_{\rm esc0}$, direct slow-shock/ohmic bulk heating $\Delta T_{\rm dir}(\beta_e, b_g)$, parallel potential $e\Phi_\parallel(\beta_e, b_g)$, effective pitch-angle scattering $\nu_{\rm sc}(\beta_e, b_g)$, and firehose saturation cap $c_{\rm FH}$ — are **prescribed/calibrated** from published runs (primarily Arnold+21 at $\beta=0.25$) rather than evolved self-consistently with Maxwell's equations and ion dynamics. In particular, the non-monotonic $f_{\rm nt,E}$ bump at $\beta_e \ge 1$ in §5.1 directly depends on the assumed $\Delta W_{\rm cap} \propto (1 + b_g^2)$ scaling.
- **Additional caveats:** (1) Nonrelativistic energy formulation (excludes relativistic correction above $\sim 100\text{–}300$ keV); (2) omits electron–proton energy coupling (Yin+25 shows $\Delta T_i/\Delta T_e \approx 4$ at $T_{e0}=T_{i0}$ and Da+26 notes $\tau_{ei} \approx 52$ s can feed proton heat to electrons during prolonged hot onsets); (3) 3D chaotic field-line transport (Dahlin/Li+19/Zhang+21) is folded into an effective $\tau_r/\tau_{\rm esc0}$ and $\nu_{\rm sc}$ rather than resolved; (4) benchmark points from Arnold+21 and Da+26 were digitized from PDF plots (pixel error $\sim 0.5\text{–}1\%$, plus the `bg=1.0` overlap in Fig. 4d); (5) first-order upwind advection in $W$ leaves residual $0.6\%\text{–}1.2\%$ discretization error in $\langle W\rangle$ at headline $N_E$ for the hardest tail ($b_g=0.10$), though halving cleanly at $\mathcal{O}(N_E^{-1})$.
- **What remains open:** First-principles self-consistent 2D/3D electron–proton kinetic (PIC or open macroscale `kglobal`-like) parameter scans mapping the *simultaneous* $(\beta_e, B_g/B_0, L_0/d_i, T_{e0}/T_{i0})$ dependence of $\Delta T_{\rm dir}$, $e\Phi_\parallel$, $\tau_r/\tau_{\rm esc}$, $\nu_{\rm sc}$, and exact source $f_{\rm nt,gain}$ including proton feedback, radiative/conductive coupling, and 3D field-line chaos.

---

## 8. Opened Primary References
1. Arnold, H., Drake, J. F., Swisdak, M., et al. (2021), *PRL* 126, 135101 — https://arxiv.org/abs/2011.01147
2. Da, H., Drake, J. F., & Swisdak, M. (2026), *ApJL* (DOI `10.3847/2041-8213/aea4ad`) — https://arxiv.org/abs/2609.12215
3. Yin, Z., Drake, J. F., & Swisdak, M. (2025) — https://arxiv.org/abs/2508.00119
4. Yin, Z., Drake, J. F., & Swisdak, M. (2024) — https://arxiv.org/abs/2401.14500
5. Yin, Z., Arnold, H., Drake, J. F., & Swisdak, M. (2026), *ApJL* 998:L12 — https://arxiv.org/abs/2512.13394
6. Allred, J. C., Kerr, G. S., Guidoni, S. E., et al. (2026) — https://arxiv.org/abs/2610.02149
7. Hoshino, M. (2023), *ApJ* — https://arxiv.org/abs/2302.13517
8. Rowan, M. E., Sironi, L., & Narayan, R. (2017), *ApJ* 850, 29 — https://arxiv.org/abs/1708.04627
9. Rowan, M. E., Sironi, L., & Narayan, R. (2019), *ApJ* 873, 2 — https://arxiv.org/abs/1901.05438
10. Li, X., Guo, F., Li, H., & Li, G. (2015), *ApJL* 811, L24 — https://arxiv.org/abs/1505.02166
11. Guo, F., Li, H., Daughton, W., et al. (2016) — https://arxiv.org/abs/1604.02924
12. Li, X., Guo, F., Li, H., & Birn, J. (2018), *ApJ* 855, 80 — https://arxiv.org/abs/1801.02255
13. Li, X., Guo, F., Li, H., & Li, S. (2018), *ApJ* 866, 4 — https://arxiv.org/abs/1807.03427
14. Li, X., Guo, F., Li, H., Stanier, A., & Kilian, P. (2019), *ApJ* 884, 118 — https://arxiv.org/abs/1909.01911
15. Zhang, Q., Guo, F., Daughton, W., Li, H., & Li, X. (2021), *PRL* — https://arxiv.org/abs/2105.04521
16. Li, X., Guo, F., Liu, Y.-H., & Li, H. (2023), *ApJL* 954, L37 — https://arxiv.org/abs/2302.12737
17. Luo, Y., Kontar, E. P., & Bhattacharjee, D. (2026), *ApJ* 996:58 (DOI `10.3847/1538-4357/ae21b6`) — https://arxiv.org/abs/2511.14077
18. Sharykin, I. N., et al. (2026) — https://arxiv.org/abs/2607.10048
19. Singh, V. V., Joshi, B., & Mithun, N. P. S. (2026) — https://arxiv.org/abs/2610.16551
20. Rajhans, A., et al. (2025) — https://arxiv.org/abs/2504.17928
