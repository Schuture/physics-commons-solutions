# PC-007892: Thermal and Nonthermal Electron Energy Partition in Impulsive Solar Flares

**Verdict (candidate):** `partial` (generalized analytical + converged 1D/2D Fokker–Planck kinetic transport model benchmarked against digitized `kglobal`/PIC data, with exact conservation, headline energy-gain partition diagnostics, and energetic-budget/firehose capping; **not** a self-consistent 2D/3D electron–proton PIC or `kglobal` reconnection parameter scan, because `kglobal` is not open-source and self-consistent $\Phi_\parallel(\beta_e, B_g/B_0)$, $\Delta T_{\rm dir}(\beta_e, B_g/B_0)$, $\tau_r/\tau_{\rm esc}$, and the firehose/energy-budget cap remain external inputs).

**Reproduction & independent verification** (run inside the solution directory; single CPU core, `< 1 GB` RAM, `~80 s` runtime):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 run_experiments.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 make_figures.py && \
python3 verify.py
```
Outputs: `data/results.json` (`~335 KB`), `data/digitized_benchmarks.json`, and `figures/fig{1,2,3,4}_*.png`. `verify.py` performs an independent zero-import check (SciPy `quad` ODE residuals for all exact limits, closed-form cumulative tail & excess theorems, 2D closed-form moments & Sturm–Liouville $p_{2D}$ eigenvalue, 1st-order Coulomb perturbation theory, 2nd-order Crank–Nicolson $\mathcal{O}(N_E^{-2})$ solver in $\xi = \ln W$, Lagrangian Monte Carlo trajectory checks in 1D, 2D $\nu_{\rm sc}=0$, and finite-$\nu_{\rm sc}$ 2D Itô Milstein SDE, gain-scaling & firehose identities, CGS & digitized benchmark consistency, and JSON 1D/2D conservation/budget invariants) in `< 3 s`.

---

## 1. Exact Open Question and Literature Gap Check

**Question (PC-007892):** When coronal magnetic reconnection transfers energy to electrons in an impulsive solar flare, what physical conditions determine the **source** electron energy-gain partition $f_{\rm nt,gain} = \Delta E_{\rm nt} / (\Delta E_{\rm th} + \Delta E_{\rm nt})$ between the near-thermal bulk and the accelerated tail, distinguishing **direct bulk heating at release** from **later collisional thermalization** during propagation?

**Gap confirmed across 20 opened primary arXiv papers (through October 2026):**
- **Arnold et al. (2021)** (`2011.01147`, PRL 126, 135101) perform a 2D `kglobal` guide-field scan ($B_g/B_0 \in \{0.10, 0.25, 0.40, 0.50, 0.65, 0.80, 1.00\}$; note text lists `0.6`, whereas Fig. 2a inset legend and plotted star centroids in Figs. 3a/4c/4d sit at `0.644–0.645` = `0.65`) at **fixed** $\beta = \beta_e + \beta_i = 0.25$ ($T_{e0} = T_{i0} = 0.0625\,m_i C_{A0}^2$). Their analytic 1D model (arXiv v4 Eqs. 1–3; Supplemental Eqs. 7–11) derives the steady-state power-law index $p = \delta' = 1 + (\tau_r/\tau_{\rm esc0})(1 + 2 B_g^2/B_x^2)$ (Eq. 3), which our collisionless pure-Fermi limit recovers, but omits $E_\parallel$/$\Phi_\parallel$, direct slow-shock bulk heating $\Delta T_{\rm dir}$, Coulomb thermalization, pitch-angle anisotropy, and firehose backreaction, and plots *total* $E_{\rm nt}/E_{\rm tot}$ rather than *energy-gain* partition $\Delta E_{\rm nt}/\Delta E_{\rm tot}$.
- **Da, Drake & Swisdak (2026)** (`2609.12215`, ApJL) run a single 2D `kglobal` simulation with spatially varying guide field ($B_z/B_x \approx 0.72/1.03 = 0.70 \to 0.20/1.25 = 0.16$ in Fig. 1a; text quotes $\sim 0.75 \to 0.2$), reporting $T_e(t)$ and a threshold number fraction ($W > 3 W_{\rm th,late}$), not an energy-gain partition law $f_{\rm nt,gain}(\beta_e, B_g/B_0)$.
- **Yin, Drake & Swisdak (2025)** (`2508.00119`) study *proton-versus-electron* heating in `kglobal` ($\Delta T_i/\Delta T_e \approx 4$ for $T_{e0}=T_{i0}$, mass-ratio scan $m_i/m_e = 25\text{–}400$, initial exhaust-entry scaling $\Delta \mathcal{E}_e \sim (\beta_{e0} m_e/m_i)^{1/2} m_i C_A^2$); **Yin et al. (2024, 2026)** (`2401.14500`, `2512.13394`) treat the particle-ion extension and $W_{\max}(L_0)$.
- **Allred, Kerr, Guidoni, Dahlin, Swisdak, Karpen & Tenishev (2026)** (`2610.02149`) couple ARMS $\to$ `kglobal` ($\beta \approx 0.1$, $B_g/B_0 = 0.3$, $\kappa \approx 2.9 \Rightarrow p = \kappa + 0.5 = 3.4$) $\to$ RADYN+FP, without mapping $f_{\rm nt,gain}(\beta_e, B_g/B_0, \Phi_\parallel)$.
- **Hoshino (2023)** (`2302.13517`, ApJ) maps 2D PIC thermal/nonthermal partition ($\varepsilon_{\rm ene}$, $\varepsilon'_{\rm ene}$, Eqs. 12 & 14) over $(T_0/mc^2, B_G/B_0)$, but for **electron–positron pair plasma** ($m_i=m_e$), not nonrelativistic electron–proton coronal plasma.
- **Rowan, Sironi & Narayan (2017, 2019)** (`1708.04627`, `1901.05438`) fit *species* irreversible heating partition $q_{ue,\rm irr}(\beta_i, b_g, T_{e0}/T_{i0}, \sigma_w)$ (Eq. 19 in 2019), not thermal-vs-nonthermal electron partition.
- **Li et al. (2015, 2018a, 2018b, 2019, 2023)** (`1505.02166`, `1801.02255`, `1807.03427`, `1909.01911`, `2302.12737`) and **Zhang et al. (2021)** (`2105.04521`) establish low-$\beta$ nonthermal dominance ($66\%$ number / $90\%$ energy at $\beta_e=0.007$ vs $17\%$ number at $\beta_e=0.2$ in Li+15; $p \approx 4$ with $1/\tau_{\rm esc}\approx 3\alpha$ in 3D Li+19; $\sim 20\%$ number / $\sim 50\%$ energy above $\varepsilon_{le}\sim 0.2 m_i V_A^2$ at $\beta=0.02, b_g=0.2$ in 3D Zhang+21; relativistic FP model in Li+23), without a nonrelativistic coronal source partition model separating direct bulk heating from Coulomb thermalization.
- **Observational diagnostics:** **Luo, Kontar & Bhattacharjee (2026)** (`2511.14077`, ApJ 996:58; warm-target $\kappa = 5.04\text{–}5.14$ for M3.5 flare), **Sharykin et al. (2026)** (`2607.10048`, C2.8 event $E_{\rm nonth}\approx U_{\rm th}$), **Motorina, Fleishman & Kontar (2020)** (`10.3847/1538-4357/ab67d1`, ApJ 890, 75; two-loop flare inferred as nonthermally dominated release followed by thermalization, corresponding to the $\Delta W_{\rm dir}\to 0$ plus post-release collisional thermalization limit of our model), **Singh, Joshi & Mithun (2026)** (`2610.16551`, confined X2.0 flare), and **Rajhans et al. (2025)** (`2504.17928`, MMS magnetotail $R_{\epsilon,e}\sim 30\text{–}60\%$, $\kappa_e \sim 3\text{–}5$). None yields a source partition theory.

---

## 2. Model Formulation and Exact Analytical Results

All energies and temperatures are normalized to $m_i C_{A0}^2$ (so $\beta_e = 8\pi n_e T_{e0}/B_0^2 = 2 T_{e0}$, initial mean energy $W_0 = \frac{3}{2} T_{e0} = \frac{3}{4}\beta_e$, and the total available reconnecting magnetic free energy per ion–electron pair is $B_x^2/(8\pi n) = \frac{1}{2} m_i C_{A0}^2 = 0.50$); all times are normalized to the baseline convective/trapping escape time $\tau_{\rm esc0}$. The dimensionless Fermi efficiency parameter is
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
1. **Pure-Fermi spectrum recovering Arnold et al. (2021, arXiv:2011.01147, Eq. 3)** ($W_\parallel = \Phi_\parallel = 0$, $x = W/T_{\rm inj}$, $p = 1 + 1/\Lambda$):
   $$F(W) = \frac{2}{\sqrt{\pi}\,\Lambda T_{\rm inj}}\, x^{-p}\,\gamma\!\left(p + \tfrac{1}{2},\, x\right) \xrightarrow{x\gg p} \propto W^{-p}, \qquad p = 1 + \frac{\tau_r}{\tau_{\rm esc0}}(1 + 2 b_g^2).$$
   Here the asymptotic index $p = 1 + (\tau_r/\tau_{\rm esc0})(1 + 2 b_g^2)$ is the **known formula of Arnold et al. (2021, arXiv:2011.01147, Eq. 3)**, recovered by this model as a limiting check rather than a new finding.
2. **Exact combined Fermi + distributed $E_\parallel$ Green's function** ($W_s = W_\parallel / \Lambda$):
   $$F(W) = \frac{1}{\Lambda}(W + W_s)^{-(1+1/\Lambda)} \int_0^W (W' + W_s)^{1/\Lambda} F_{\rm inj}(W')\,dW' \xrightarrow{b_g \to \infty\;(\Lambda \to 0)} \frac{1}{W_\parallel}\int_0^W e^{-(W-W')/W_\parallel} F_{\rm inj}(W')\,dW'.$$
   Thus strong $B_g$ eliminates the power-law tail, leaving only an exponential $E_\parallel$ tail (or pure Maxwellian as $W_\parallel \to 0$).
3. **Exact steady-state mean energy and channel gain split** ($\Lambda < 1$):
   $$\langle W \rangle = \frac{W_0 + \Delta W_{\rm dir} + e\Phi_\parallel + W_\parallel}{1 - \Lambda}, \qquad \Delta W_{\rm Fermi} = \Lambda \langle W \rangle, \qquad \Delta W_{\rm tot} = \frac{\Delta W_{\rm dir} + e\Phi_\parallel + W_\parallel + \Lambda W_0}{1 - \Lambda}.$$
4. **Scale-invariance of $f_{\rm nt,E}$ vs. exact $\beta_e$-scaling of the energy-gain partition $f_{\rm nt,gain}$:** Because $T_{\rm inj} F(T_{\rm inj} x)$ in Limit 1 depends solely on $x = W/T_{\rm inj}$ and $\Lambda$, any total-energy fraction $f_E(\Lambda) = E_{\rm nt}/E_{\rm tot}$ and tail number fraction $f_n(\Lambda) = N_{\rm nt}/N_{\rm tot}$ are **strictly independent of $\beta_e$** whenever $\Lambda$ is uncapped. By contrast, substituting $W_{\rm inj} = W_0 + \Delta W_{\rm dir}$ into the net energy-gain partition $f_{\rm nt,gain} \equiv (E_{\rm nt} - N_{\rm nt} W_0)/(E_{\rm tot} - W_0)$ yields the exact law:
   $$f_{\rm nt,gain}(\Lambda, \rho) = \frac{f_E(\Lambda) + \left[f_E(\Lambda) - (1-\Lambda)f_n(\Lambda)\right]\rho}{1 + \Lambda\rho}, \qquad \rho \equiv \frac{W_0}{\Delta W_{\rm dir}} = \frac{3\beta_e}{4\Delta W_{\rm dir}},$$
   with strictly positive derivative
   $$\frac{\partial f_{\rm nt,gain}}{\partial \rho} = \frac{(1 - \Lambda)\,(f_E - f_n)}{(1 + \Lambda\rho)^2} > 0 \qquad (\Lambda < 1,\; \Delta W_{\rm dir} > 0,\; f_E > f_n).$$
   Physically, direct bulk heating $\Delta W_{\rm dir}$ is an additive thermal gain whereas Fermi acceleration is multiplicative ($\Delta W_{\rm Fermi} = \frac{\Lambda}{1-\Lambda}(W_0 + \Delta W_{\rm dir})$): as $\beta_e$ increases within the uncapped, energetically allowed regime, the fixed direct-heating share $\Delta W_{\rm dir}/\Delta W_{\rm tot} = (1-\Lambda)/(1+\Lambda\rho)$ falls and $f_{\rm nt,gain}$ rises toward $[f_E - (1-\Lambda)f_n]/\Lambda$ until firehose / magnetic-energy saturation intervenes. Moreover, integrating Limit 1 by parts gives **exact closed-form, fit-free** cumulative tail fractions above any normalized threshold $x_c = W_c/T_{\rm inj}$:
   $$f_n(x_c; \Lambda) = Q(\tfrac{3}{2}, x_c) + \frac{2}{\sqrt{\pi}}\,x_c^{-1/\Lambda}\gamma\!\left(\tfrac{3}{2}+\tfrac{1}{\Lambda}, x_c\right), \qquad f_E(x_c; \Lambda) = Q(\tfrac{5}{2}, x_c) + \frac{4}{3\sqrt{\pi}}\,x_c^{1-1/\Lambda}\gamma\!\left(\tfrac{3}{2}+\tfrac{1}{\Lambda}, x_c\right),$$
   whose excess above the Maxwellian wing ($f_n^{\rm exc} = f_n - Q(\frac{3}{2}, x_c)$, $f_E^{\rm exc} = f_E - (1-\Lambda)Q(\frac{5}{2}, x_c)$) is strictly zero for $\Lambda = 0$, exact at the crossing $x_*(\Lambda)$ where $F(x_*) = F_M(x_*)$, and verifies both the low-$\beta_e$ rise and high-$\beta_e$ turnover completely independently of nonlinear dual-$M+\kappa$ fitting.
5. **Closed-box homogeneous Fermi theorem:** In a periodic box without escape ($\tau_{\rm esc} = \infty$), any spatially uniform multiplicative rate $\dot{W} = \alpha(t) W$ rescales a Maxwellian strictly into a hotter Maxwellian $F_M(W; T_0 e^{\int \alpha\,dt})$, giving $f_{\rm nt} \equiv 0$. A nonthermal tail requires residence-time dispersion (escape/mixing across active and inactive regions).
6. **Exact closed-form 2D guiding-center moment solution (all $\nu_{\rm sc} \in [0,\infty)$) and zero-scattering limit:** For the 2D guiding-center PDE ($E_\parallel = 0$, constant $\tau_{\rm esc} = 1$, isotropic injection), taking the $W$ and $W P_2(\mu)$ moments causes all $\mu^4$ ($P_4$) terms to **cancel identically** for both Fermi and betatron acceleration ($3\mu^2 P_2 + \frac{9}{2}\mu^2(1-\mu^2) \equiv 1 + 2P_2$ and $\frac{3}{2}(1-\mu^2)P_2 - \frac{9}{4}\mu^2(1-\mu^2) \equiv -\frac{1}{2} + \frac{1}{2}P_2$), closing the $(M_0 = \langle W\rangle, M_2 = \langle W P_2\rangle)$ system **exactly for every $\nu_{\rm sc} \in [0, \infty)$**:
   $$(1 - \Lambda - \Lambda_{\rm bet})\langle W\rangle - (2\Lambda - \Lambda_{\rm bet})M_2 = W_{\rm inj}, \qquad (1 + 3\nu_{\rm sc} - 2\Lambda - \tfrac{1}{2}\Lambda_{\rm bet})M_2 = (\Lambda - \tfrac{1}{2}\Lambda_{\rm bet})\langle W\rangle.$$
   For pure Fermi ($\Lambda_{\rm bet} = 0$), this yields exact closed-form expressions for the temperature anisotropy $r \equiv T_\parallel/T_\perp = (1 + 2M_2/\langle W\rangle)/(1 - M_2/\langle W\rangle)$, mean energy $\langle W\rangle$, and electron firehose parameter $\mathcal{F}_e = 2M_2/(1+b_g^2)$ at arbitrary pitch-angle scattering:
   $$r = \frac{1 + 3\nu_{\rm sc}}{1 + 3\nu_{\rm sc} - 3\Lambda}, \qquad \langle W\rangle = W_{\rm inj}\frac{1 + 3\nu_{\rm sc} - 2\Lambda}{(1 + 3\nu_{\rm sc})(1 - \Lambda) - 2\Lambda}, \qquad \mathcal{F}_e = \frac{2\Lambda}{(1 + 3\nu_{\rm sc})(1 - \Lambda) - 2\Lambda}\cdot\frac{W_{\rm inj}}{1 + b_g^2},$$
   with exact anisotropic runaway boundary $\nu_{\rm sc,div}(\Lambda) = \frac{3\Lambda - 1}{3(1 - \Lambda)}$ ($\Lambda > \frac{1}{3}$) and exact pure-electron firehose threshold ($\mathcal{F}_e = 1$) at $\nu_{\rm sc,FH} = \nu_{\rm sc,div}(\Lambda) + \frac{2\Lambda}{3(1-\Lambda)}\frac{W_{\rm inj}}{1+b_g^2}$. In the isotropic limit ($\nu_{\rm sc}\to\infty$, $r \to 1$) this recovers Limit 3; in the zero-scattering limit ($\nu_{\rm sc} = 0$), where only $W_\parallel$ grows while $W_\perp$ is conserved, the asymptotic tail index is $p_{\rm aniso} = 1 + \frac{1}{3\Lambda}$ (**3× harder** than isotropic $p_{\rm iso} = 1 + \frac{1}{\Lambda}$), $r = \frac{1}{1 - 3\Lambda}$, and $\langle W \rangle = W_{\rm inj}[\frac{2}{3} + \frac{1}{3(1 - 3\Lambda)}]$ diverges at $\Lambda = \frac{1}{3}$. At arbitrary finite $\nu_{\rm sc} > 0$, substituting $F(W,\mu) = W^{-p}\Phi(\mu)$ yields a 1D Sturm–Liouville generalized eigenvalue problem whose principal mode gives the exact continuum 2D index $p_{2D}(\Lambda, \nu_{\rm sc})$, interpolating smoothly from $1 + \frac{1}{3\Lambda}$ to Arnold+21 Eq. (3) via the exact large-scattering expansion $p_{2D} = 1 + \frac{1}{\Lambda} - \frac{2(2 + 3\Lambda)}{15\,\Lambda\,\nu_{\rm sc}} + \mathcal{O}(\nu_{\rm sc}^{-2})$.
7. **Firehose / free-energy-regulated high-$\beta_e$ limit:** Requiring parallel Fermi gain $\Delta W_{\rm Fermi} = \frac{\Lambda}{1-\Lambda} W_{\rm inj} \le \Delta W_{\rm cap}(b_g) \equiv \frac{1}{2} c_{\rm FH}(1 + b_g^2)$ yields the explicit $(\beta_e, b_g)$ effective index:
   $$\Lambda_{\rm eff}(\beta_e, b_g) = \min\!\left[\frac{\tau_{\rm esc0}}{\tau_r(1+2b_g^2)},\; \frac{\Delta W_{\rm cap}(b_g)}{\frac{3}{4}\beta_e + \Delta W_{\rm dir} + \Delta W_{\rm cap}(b_g)}\right], \qquad p_{\rm eff} \xrightarrow{\beta_e \gg 1} 2 + \frac{3\beta_e}{4\Delta W_{\rm cap}(b_g)} \to \infty.$$
   The cap activates ($\Lambda_{\rm cap} < \Lambda_{\rm geo}$) strictly above the critical upstream beta
   $$\beta_{e,\rm crit}(b_g) = \frac{4}{3}\!\left[\Delta W_{\rm cap}(b_g)\!\left(\frac{\tau_r}{\tau_{\rm esc0}}(1+2b_g^2) - 1\right) - \Delta W_{\rm dir}\right],$$
   which gives $\beta_{e,\rm crit}(0) = \frac{1}{3} \approx 0.333$ for $\tau_r/\tau_{\rm esc0} = 2.2$, $\Delta W_{\rm dir} = 0.05$, and $c_{\rm FH} = 0.5$ ($\Delta W_{\rm cap}(0) = 0.25\,m_i C_{A0}^2$). Because the guide field $B_g$ is not annihilated in reconnection, we also test a pure reconnecting-field energy-budget cap $\Delta W_{\rm cap} = 0.25\,m_i C_{A0}^2$ (half of $B_x^2/(8\pi n) = 0.50\,m_i C_{A0}^2$, independent of $b_g$) in §5.1.
8. **Single-$\kappa$ observational relation:** Since $F_\kappa(W) \propto W^{-(\kappa+1/2)}$ for nonrelativistic $W \gg \kappa T_{\kappa M}$, identifying $\kappa = p - \frac{1}{2} = \frac{1}{2} + \Lambda^{-1}$ gives the exact single-$\kappa$ total-energy nonthermal fraction $f_{\rm nt}^{1\kappa,\rm renorm} = \frac{3}{2\kappa}$ (versus Hoshino Eq. 12 fixed-prefactor and Oka+13/Arnold+21 Eq. 5–6 matching at $W = T_{\kappa M}$).

### 2.4 Partition Definitions: Headline Energy-Gain vs. Total-Energy Diagnostics
Because the problem asks for the **fraction of the electron energy gain** going into the tail vs. the near-thermal bulk, our **headline metric** is the pinned-core net energy-gain fraction:
- **$f_{\rm nt,gain}^{\rm pin}$ (headline):** Dual $M + \kappa$ fit (Arnold+21 Eqs. 4–6) with $T_M$ pinned to the known direct-heating core temperature $T_{\rm inj}$ (eliminating unconstrained core-absorption degeneracy), evaluated as the net energy-gain share
  $$f_{\rm nt,gain}^{\rm pin} \equiv \frac{E_{\rm nt}^{\rm pin} - N_{\rm nt}^{\rm pin} W_0}{W_{\rm tot} - W_0}.$$
  Because the unweighted log-space pinned fit does not impose $E_{\rm tot,fit} = W_{\rm tot}$ exactly (`E_tot_fit / W_tot = 0.903–1.079` across the 49-point phase map), we also report the **fit-additive** pinned gain $f_{\rm nt,gain}^{\rm pin,fit} = (E_{\rm nt}^{\rm pin} - N_{\rm nt}^{\rm pin} W_0)/(E_{\rm tot,fit}^{\rm pin} - W_0)$ (which strictly satisfies $\Delta E_{\rm nt} + \Delta E_{\rm th} \equiv \Delta E_{\rm tot,fit} \le 100\%$) and the pinned Hoshino+23 Eq. 14 variant $f_{\rm nt,gain}^{\rm H14,pin} = E_{\rm nt}^{\rm pin}/(E_{\rm nt}^{\rm pin} + \Delta E_{\rm th}^{\rm pin})$.
- **$f_{\rm nt,gain}^{\rm net}$ / $f_{\rm nt,gain}^{\rm H14}$ (free dual $M+\kappa$):** Same gain definitions from the unconstrained dual $M+\kappa$ fit (which balances log+linear core weights and conserves `E_tot_fit / W_tot = 0.984–1.011`, at the cost of absorbing part of the Fermi tail into a hotter $T_M$).
- **$f_{\rm nt,E}^{\rm pin}$ and $f_{\rm nt,E}^{\rm A21,free}$:** Total-energy fractions $E_{\rm nt}/E_{\rm tot}$ (used when benchmarking directly against Arnold+21 Fig. 4c, which plots total $E_{\rm nt}/E_{\rm tot}$).
- **$f_{\rm nt,E}^{>M(T_{\rm inj})}$ and $f_{\rm nt,E}^{M+\rm tail}$:** Model-independent excess above $F_M(W; T_{\rm inj})$ or a fitted low-energy core ($W \le 2.5 W_{\rm peak}$, 5× overshoot penalty). Note that for steep spectra ($\Lambda \ll 1$), excess above $F_M(W; T_{\rm inj})$ classifies even infinitesimal pure-Maxwellian bulk heating $T_{\rm inj} \to T_{\rm inj} + \delta T$ as an exact fraction $\frac{2}{3}\int_{3/2}^\infty (x-\frac{3}{2})^2 F_M\,dx = \frac{5}{2}Q(\frac{7}{2},\frac{3}{2}) - 3 Q(\frac{5}{2},\frac{3}{2}) + \frac{3}{2} Q(\frac{3}{2},\frac{3}{2}) = 70.0\%$ (`0.699986`) of the net energy gain (since $\partial F_M/\partial T > 0$ for $W > \frac{3}{2}T$); hence dual $M+\kappa$ decomposition (or a high-$x_c$ excess threshold) is required to separate genuine nonthermal tail gain from bulk Fermi heating.
- **$f_{\rm nt,E}^{1\kappa}$:** Single-$\kappa$ warm-target proxies ($\frac{3}{2\kappa}$, Hoshino Eq. 12, and Oka+13 Eq. 5–6).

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
| Coulomb eq. ($\Lambda=0, \nu_c=10$) | Maxw. | Maxw. | $1.52\times 10^{-6}$ *(grid quad)* | $3.38\times 10^{-14}$ | $\le 10^{-14}$ | $7.74\times 10^{-14}$ |
| Closed-box Coulomb relax ($t=10$) | — | — | — | — | $2.22\times 10^{-14}$ | $1.44\times 10^{-14}$ |

*(Note: $p_{\rm num}$ is slightly below $p_{\rm exact}$ on the fixed window $[10 T_{e0}, 100 T_{e0}]$ due to first-order upwind numerical diffusion $\mathcal{O}(N_E^{-1})$ and minor curvature near $10 T_{e0}$; refinement in §6 converges strictly as $\mathcal{O}(N_E^{-1})$.)*

**Exact scale-invariance of $f_{\rm nt,E}$ vs. $\beta_e$-scaling of $f_{\rm nt,gain}$** (`gain_partition_scaling`, $b_g=0, \Lambda=1/2.2, \Delta W_{\rm dir}=0.05$, fixed scaled grid $W/T_{\rm inj}\in[10^{-4}, 4\times 10^3]$, $N_E=1200$):

| $\beta_e$ | $\rho = W_0/\Delta W_{\rm dir}$ | $f_{\rm nt,E}^{\rm pin}$ (%) | $f_{\rm nt,gain}^{\rm pin}$ (%) | $f_{\rm nt,gain}^{\rm pin,fit}$ (%) | Analytic $f_{\rm nt,gain}^{\rm pin}$ (%) | $f_{\rm nt,E}^{\rm free}$ (%) | $f_{\rm nt,gain}^{\rm free,fit}$ (%) | Analytic $f_{\rm nt,gain}^{\rm free}$ (%) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.005 | 0.08 | 48.54 | 51.94 | 49.80 | 49.87 | 30.35 | 31.20 | 31.20 |
| 0.020 | 0.30 | 48.54 | 55.62 | 53.10 | 53.38 | 30.35 | 33.45 | 33.44 |
| 0.050 | 0.75 | 48.54 | 61.26 | 58.13 | 58.81 | 30.35 | 36.94 | 36.91 |
| 0.125 | 1.88 | 48.54 | 69.88 | 65.68 | 67.13 | 30.35 | 42.28 | 42.22 |
| 0.300 | 4.50 | 48.54 | 78.68 | 73.25 | 75.67 | 30.35 | 47.78 | 47.68 |

This confirms to 4 significant digits that total-energy fractions ($48.54\%$ pinned, $30.35\%$ free) are strictly independent of $\beta_e$ on a scale-invariant grid, whereas the energy-gain partition rises strongly with $\beta_e$ in quantitative agreement with §2.3 item 4 (to $\le 0.10$ pp for the energy-consistent free fit; the small ~1–2 pp gap for pinned reflects `E_tot_fit / W_tot` $\approx 1.04$ and finite-$N_E$ upwind drift).

**2D anisotropic-to-isotropic Fermi bridge** ($\Lambda = 0.20$, $N_E=240, N_\mu=48$; exact $p_{\rm aniso} = 2.667$, $p_{\rm iso} = 6.000$, $T_\parallel/T_\perp(\nu_{\rm sc}=0) = 1/(1-3\Lambda) = 2.500$; `particle_err` $\le 8.2\times 10^{-14}$, discrete `energy_err` $\le 8.1\times 10^{-14}$):

| $\nu_{\rm sc}\tau_{\rm esc0}$ | $p_{\rm num}$ | $\langle W\rangle$ | $T_\parallel/T_\perp$ | $f_{\rm nt,E}^{\rm A21,free}$ (%) | Energy err | $L_1$ vs exact limit |
|---:|---:|---:|---:|---:|---:|---:|
| 0.0 | 2.772 | 0.1450 *(exact: 0.140625)* | 2.51 *(exact: 2.50)* | 28.6 | $3.83\times 10^{-16}$ | 0.0202 (vs aniso) |
| 0.2 | 3.318 | 0.1313 | 1.63 | 20.4 | $6.34\times 10^{-16}$ | — |
| 1.0 | 4.330 | 0.1228 | 1.18 | 13.5 | $6.21\times 10^{-15}$ | — |
| 5.0 | 4.995 | 0.1199 | 1.04 | 10.6 | $5.56\times 10^{-15}$ | — |
| 20.0 | 5.168 | 0.1193 | 1.01 | 10.0 | $8.11\times 10^{-14}$ | — |
| 100.0 | 5.218 | 0.1191 | 1.00 | 9.8 | $1.70\times 10^{-14}$ | 0.0086 (vs iso) |

*(Note: at $\nu_{\rm sc}=100$, exact $F(W)$ matches to $L_1 = 0.0086$ and $T_\parallel/T_\perp = 1.00$; the measured slope $5.218$ vs exact Sturm–Liouville continuum `5.983` [`2.667, 3.506, 4.798, 5.679, 5.915, 5.983` across the six $\nu_{\rm sc}$ values] reflects low-energy roll-over inside $[8 T_{e0}, 80 T_{e0}]$ and 1st-order $W$-upwind diffusion on $N_E=240$. Across all six $\nu_{\rm sc}$ values, $T_\parallel/T_\perp$ matches the exact closed-form 2D moment solution $r = (1+3\nu_{\rm sc})/(1+3\nu_{\rm sc}-3\Lambda) = \{2.50, 1.60, 1.18, 1.04, 1.01, 1.00\}$ to $\le 1.7\%$, and at $\nu_{\rm sc} = 1.0$ the exact continuum energy $\langle W\rangle_{\rm ex} = 0.12054$ and $r_{\rm ex} = 1.1765$ agree independently with both our 200k-particle 2D Itô Milstein SDE in `verify.py` [`0.1202`, `1.177`] and $(480,64)$ PDE refinement [`0.1217`, `1.179`]; 1D and 2D $\nu_{\rm sc}=0$ 500k-particle MC also match: 1D $\langle W\rangle = 0.2632$ vs exact `0.2635`, 2D $\nu_{\rm sc}=0$ $\langle W\rangle = 0.1399$ vs `0.140625` and $r = 2.48$ vs `2.50`.)*

**High-$\beta_e$ thermal-bulk limit** (closed-box firehose-regulated, `firehose_cap = 0.10`, $t_{\rm end}=6$, $b_g=0.10$, `energy_err` $\le 8.9\times 10^{-16}$): as $\beta_e$ rises $0.005 \to 0.02 \to 0.1 \to 0.5 \to 2.0 \to 10.0$, $\Delta W / W_0$ drops monotonically $7.548 \to 2.993 \to 0.672 \to 0.135 \to 0.034 \to 0.009$, and $f_{\rm nt,E}^{M+\rm tail}$ collapses $21.44\% \to 13.69\% \to 4.81\% \to 1.10\% \to 0.27\% \to 0.08\%$.

---

## 4. Quantitative Benchmarks vs. Published `kglobal`, PIC, and Observational Data

![Benchmarks against Arnold+21 and Da+26](figures/fig1_benchmarks.png)

### 4.1 Arnold et al. (2021) `kglobal` Guide-Field Scan (`2011.01147`, $\beta = 0.25, \beta_e = 0.125$)
Figs. 3(a), 4(c), and 4(d) were digitized at 400 DPI from the arXiv PDF (`data/digitized_benchmarks.json`). Internal self-consistency check: computing $f_{\rm nt,E}^{\rm chk} = [\langle W\rangle_{\rm tot} - (1 - f_{n,\rm nt})\langle W\rangle_{\rm th}]/\langle W\rangle_{\rm tot}$ reproduces the independently plotted Fig. 4(c) asterisks to **0.03–0.56 pp** across $b_g = 0.10\text{–}0.65$ (`1.11 pp` at $b_g=0.80$; at $b_g=1.00$ the two Fig. 4d asterisks overlap at $\approx 0.140$).

**Baseline model parameters (no slope refitting):** $\tau_r/\tau_{\rm esc0} = r_i/(RL) = 0.22/0.1 = 2.2$ from Arnold+21 Fig. 3(a) (recovering Arnold+21 Eq. 3), and flat direct bulk heating $W_{\rm inj} = 0.145\,m_i C_{A0}^2$ ($\Delta T_{\rm dir} = 0.0342$) from the Fig. 4(d) red curve.

| $b_g$ | A21 $\delta'$ | 1D $\delta'_{\rm A21\,Eq.3}$ | A21 $\langle W\rangle$ | 1D $\langle W\rangle_{\rm th}$ / $\langle W\rangle_{\delta'}$ | A21 $f_{\rm nt,gain}^{\rm der}$ (%) | 1D $f_{\rm nt,gain}^{\rm pin}$ (th/$\delta'$) | 1D $f_{\rm nt,gain}^{\rm free}$ (th) | A21 $f_{\rm nt,E}$ (%) | 1D $f_{\rm nt,E}^{\rm pin}$ (th/$\delta'$) | $1\kappa$ $\frac{3}{2\kappa}$ (%) | 2D ($\nu_{\rm sc}=8$) $p$ / $\langle W\rangle$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.10 | 2.76 | 3.24 | 0.3835 | 0.2647 / 0.3119 | 90.4 | 67.4 / 95.2 *(fit: 64.3 / 78.7)* | 40.0 | 75.5 | 47.1 / 63.6 | 66.4 | 2.90 / 0.289 |
| 0.25 | 3.31 | 3.48 | 0.2655 | 0.2458 / 0.2673 | 73.6 | 57.6 / 63.6 *(fit: 58.5 / 61.8)* | 34.8 | 54.4 | 40.6 / 45.2 | 53.4 | 3.09 / 0.264 |
| 0.40 | 4.11 | 3.90 | 0.1952 | 0.2229 / 0.2269 | 48.2 | 43.8 / 37.7 *(fit: 48.7 / 43.0)* | 27.8 | 30.1 | 30.9 / 27.3 | 41.6 | 3.43 / 0.235 |
| 0.50 | 4.55 | 4.30 | 0.1859 | 0.2094 / 0.2077 | 47.6 | 35.1 / 30.4 *(fit: 41.2 / 36.4)* | 23.2 | 29.1 | 24.5 / 21.4 | 37.0 | 3.73 / 0.218 |
| 0.65 | 5.69 | 5.06 | 0.1580 | 0.1933 / 0.1872 | 19.1 | 24.7 / 19.4 *(fit: 30.4 / 24.0)* | 17.5 | 9.8 | 16.7 / 12.8 | 28.9 | 4.29 / 0.199 |
| 0.80 | 6.61 | 6.02 | 0.1504 | 0.1818 / 0.1752 | 10.6 | 17.6 / 15.0 *(fit: 21.8 / 18.5)* | 13.2 | 5.1 | 11.3 / 9.3 | 24.5 | 4.97 / 0.186 |
| 1.00 | 8.57 | 7.60 | 0.1400 | 0.1713 / 0.1610 | 1.0 | 11.7 / 10.0 *(fit: 14.1 / 11.8)* | 9.2 | 0.4 | 7.1 / 5.6 | 18.6 | 6.02 / 0.174 |

**Key quantitative findings & RMSEs:**
- **Power-law index & mean energy:** `delta_p_RMSE = 0.54`; `W_tot_th_RMSE = 0.052`, dropping to `W_tot_dp_RMSE = 0.035` when using Arnold+21's measured $\delta'$ and $W_{\rm th}$ (at $b_g=0.25$, exact formula gives `0.2673` vs `0.2655`, a **0.7%** match). Remaining $b_g=0.10$ deficit (`0.312` vs `0.384`) reflects partial parallel anisotropy: 2D FP at $\nu_{\rm sc}\tau_{\rm esc0}=8$ hardens $p$ to `2.90`, boosts $\langle W\rangle$ to `0.289` (lowering `W_tot_RMSE` from `0.052 -> 0.047`, pinned $f_{\rm nt,E}$ RMSE from `12.8 -> 11.6 pp`, and pinned $f_{\rm nt,gain}$ RMSE from `12.8 -> 12.2 pp`). At strong guide field ($b_g=1.00$), the `0.161` vs `0.140` overshoot occurs primarily because Arnold+21's measured $W_{\rm th} = 0.1394$ is the *post-reconnection* thermal energy (which already incorporates bulk Fermi heating of the near-thermal core), so setting $W_{\rm inj} = W_{\rm th}$ double-counts bulk Fermi heating by $\sim 4\text{–}15\%$, alongside finite active-reconnection duration at weak merger rate.
- **Energy-gain & total-energy RMSEs and unconstrained core-absorption bias:** Even on an exact pure-Fermi spectrum ($b_g=0.10, T_{\rm inj}=0.0967$), an unconstrained dual $M+\kappa$ fit shifts $T_M$ up by $+47\%$ (to `0.1420`) and absorbs Fermi energy into the core, dropping $f_{\rm nt,gain}$ from `67.4%` (`pinned`) to `40.0%` (`free`) and total $f_{\rm nt,E}$ from `47.1%` (`pinned`) to `29.3%` (`free`). Pinning $T_M = T_{\rm inj}$ cuts the Arnold+21 **gain-partition RMSE** (against derived $f_{\rm nt,gain}^{\rm der}$) from **`27.1 pp` $\to$ `12.8 pp`** (`14.0 pp` fit-additive) with $g(b_g)/2.2$, and down to **`9.4 pp`** (`9.5 pp` fit-additive) using Arnold+21's measured $\delta'$. Similarly, total-energy $f_{\rm nt,E}$ RMSE drops from **`21.9 pp` $\to$ `12.8 pp`** (fixed $g/2.2$) and **`17.3 pp` $\to$ `7.0 pp`** (fixed $\delta'$).
- **Single-$\kappa$ warm-target overestimate:** At $b_g \ge 0.40$, single-$\kappa$ $\frac{3}{2\kappa}$ (e.g. Luo+26 `2511.14077`) exceeds Arnold+21's dual-$M+\kappa$ total-energy source fraction by $1.27\times\text{–}46.5\times$ (`41.6%` vs `30.1%` at $b_g=0.40$; `37.0%` vs `29.1%` at $b_g=0.50$; `28.9%` vs `9.8%` at $b_g=0.65$; `18.6%` vs `0.4%` at $b_g=1.00$) because the unaccelerated slow-shock-heated core dominates density.

### 4.2 Da, Drake & Swisdak (2026) Varying-$B_g$ Hot-Onset Transition (`2609.12215`)
From Fig. 1(a), $B_g/B_x$ transitions across $t\approx 14.5\,\tau_A$ from `0.70` to `0.16` (reconnection starts at $t\approx 4.5\,\tau_A$, $T_{e0}=0.03125$). The digitized initial Maxwellian tail check confirms Da+26 Fig. 4(b)'s threshold "3× late-time peak thermal energy" means $W > 3 \times \frac{3}{2} T_{e,\rm late} = 4.5\,T_{e,\rm late}$ (exact Maxwellian value `0.00096` vs digitized `0.00111`, whereas $3 T_{e,\rm late}$ gives `0.01225`).

- **1-zone closed box** ($\alpha_0 = 0.095\,\tau_A^{-1}$, `energy_err = 1.15e-15`): matches $T_e$ rising `0.0313 -> 0.0486 (t=13.5) -> 0.0643 (t=17.0)`, with exact Maxwellian rescaling (`f_nt_E_A21_pct = 0.08–0.11%` numerical residual at $N_E=800$, converging to `0.006%` at $N_E=1600$; continuum $f_{\rm nt} \equiv 0$).
- **2-zone open sheet + inactive island storage** ($\alpha_{0,\rm act}=0.26\,\tau_A^{-1}$, $r_{\rm esc}=0.35\,\tau_A^{-1}$, $\Lambda_{\rm act}: 0.375 \to 0.707$, `N_sep_end = 1.000000000000`): produces a gradual hot-onset $T_e$ rise (`0.0313 -> 0.0435` at $t=13.5$, `0.0484` at $t=17.0$; digitized Da+26 reaches `0.0516` at $t=13.5$ and `~0.052–0.057` at $t=15.5\text{–}17.0$, so the model is ~15% cooler) and predicts the **unreported energy-gain partition jump** from $f_{\rm nt,gain}^{\rm pin} = 37.2\%$ ($t=13.5$, fit-additive `33.1%`) $\to 57.3\%$ ($t=17.0$, fit-additive `49.1%`), corresponding to total-energy $f_{\rm nt,E}^{\rm pin} = 13.1\% \to 24.0\%$ (`>M(T_0)`: `32.2% -> 40.2%`; $f_n(>3W_{\rm late})$: `0.0267 -> 0.0419`). Adding energy-proportional ambipolar trapping (`trap_frac=0.25`, representing Da+26 Fig. 3a's negative $E_\parallel J_\parallel$ during low-$B_g$ expansion) suppresses late-time $T_e$ to `0.0458`, $f_{\rm nt,gain}^{\rm pin}$ to `55.3%` (`48.3%` fit-additive), and $f_{\rm nt,E}^{\rm pin}$ to `21.5%`. Exact discrete 2-zone total energy conservation holds to `1.56e-15`, and an independent continuum 2-ODE check (`verify.py`) yields exact $T_e = 0.04316 \to 0.04793$ (`0.04257 -> 0.04541` with trapping), with the PDE upwind error halving cleanly as $\mathcal{O}(N_E^{-1})$ (`+0.00103 -> +0.00051 -> +0.00026` at $N_E = 400 \to 800 \to 1600$) while preserving the `~+20 pp` hot-onset gain jump (`36.7% -> 56.7%` at $4\times$-finer $\Delta t = 0.005$; `33.3% -> 53.9%` at $N_E = 1600$). *(Note: Da+26's Fig. 4b reports $f_n \approx 0.010 \to 0.020$, about $2\times$ below our 2-zone values because the active-zone mass fraction and finite $t_{\rm end}$ cutoff differ.)*

### 4.3 Cross-Checks Against Other Opened PIC & Observational Studies
- **Li+19 (`1909.01911`, 3D low-$\beta$ e-p PIC):** Measured $1/\tau_{\rm esc} \approx 3\alpha \Rightarrow \Lambda = 1/3 \Rightarrow p_{\rm exact} = 1 + 3 = 4.0$, matching their reported $p \approx 4$ identically.
- **Zhang+21 (`2105.04521`, 3D kink-instability PIC, $\beta=0.02, b_g=0.2$):** Reconnected population has $\sim 20\%$ number and $\sim 50\%$ energy nonthermal ($E_{\rm nt}/n_{\rm nt} \approx 2.5$), matching Arnold+21 at $b_g=0.25$ (`54.4/19.1 = 2.84`) and our pure-Fermi `>M(T_inj)` ratio at $b_g=0.25$ (`45.79/17.33 = 2.64`).
- **Allred+26 (`2610.02149`, ARMS–`kglobal`, $\beta\approx 0.1, b_g=0.3$):** Reported $\kappa \approx 2.9 \Rightarrow p = \kappa + 0.5 = 3.4$, close to Arnold+21 Eq. (3) at our baseline $1 + 2.2(1 + 2\times 0.3^2) = 3.60$ (`+5.8%`).
- **Li+15 (`1505.02166`, 2D e-p PIC):** Confirms qualitative low-$\beta$ dominance ($\beta_e=0.007$: $66\%$ number, $90\%$ energy) vs high-$\beta$ suppression ($\beta_e=0.2$: $17\%$ number, no power law), captured by our firehose-capped law (`dW/W0` drops `25.9x -> 0.14x` across $\beta_e = 0.005\text{–}3.0$ at $b_g=0$).
- **Luo+26 (`2511.14077`, M3.5 warm-target):** Fitted $\kappa = 5.14$ (HXR) / $5.04$ (DEM) implies single-$\kappa$ total-energy nonthermal fractions `29.2%` ($\frac{3}{2\kappa}$), `34.5%` (Hoshino Eq. 12), and `40.2%` (Oka+13), versus only `9.8%` (A21 dual $M+\kappa$) / `16.7%` (pinned 1D) at equivalent $p = 5.64$ ($b_g \approx 0.65$) — a $1.7\times\text{–}4.1\times$ definition sensitivity.

---

## 5. Phase Maps, $E_\parallel$ Scaling, and Source vs. Collisional Thermalization

![Phase maps of firehose-capped energy-gain partition, total-energy fraction, and Fermi gain share](figures/fig2_phase_maps.png)

### 5.1 $(\beta_e, B_g/B_0)$ Phase Diagram: Energy-Gain Partition and Energetic Budget (`results.json`: `beta_bg_firehose_steady`, `beta_bg_free_energy_cap_steady`, `beta_bg_uncapped`)

With $\tau_r/\tau_{\rm esc0} = 2.2$ and direct bulk heating $\Delta W_{\rm dir} = 0.05\,m_i C_{A0}^2$, the total reconnecting magnetic free energy available per ion–electron pair is $B_x^2/(8\pi n) = 0.50\,m_i C_{A0}^2$. Without a cap at $b_g = 0$, the electron gain $\Delta W_e$ exceeds the firehose cap ($\Delta W_{\rm Fermi} = \Delta W_{\rm cap}(0) = 0.25\,m_i C_{A0}^2$) above $\beta_{e,\rm crit}(0) = \frac{1}{3} \approx 0.333$ and exceeds the entire $B_x^2/(8\pi n) = 0.50\,m_i C_{A0}^2$ free-energy budget above $\beta_e = 0.653$, reaching an unphysical $\Delta W_e = 0.743\,m_i C_{A0}^2$ (`1.49×` budget) at $\beta_e = 1.0$ and $2.048\,m_i C_{A0}^2$ (`4.10×` budget) at $\beta_e = 3.0$ (analytical $0.717$ and $1.967$). We therefore restrict the uncapped geometry-limited regime to **$\beta_e \in [0.005, 0.30]$** (where all cases satisfy $\Delta W_e \le 0.289\,m_i C_{A0}^2$ and uncapped = firehose-capped), and report the **firehose-capped** values ($\Delta W_{\rm cap}(b_g) = 0.25(1 + b_g^2)$) at $\beta_e = 1.0$ and $3.0$:

| $\beta_e$ | $b_g$ | Regime | $p_{\rm eff}$ | $\Delta W_e$ ($m_i C_{A0}^2$) | $\Delta E_{\rm Fermi}/\Delta E_{\rm tot}$ (%) | **$f_{\rm nt,gain}^{\rm pin}$ (%)** | $f_{\rm nt,gain}^{\rm pin,fit}$ (%) | $f_{\rm nt,gain}^{\rm free}$ (%) | $f_{\rm nt,E}^{\rm pin}$ (%) |
|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 0.005 | 0.0 | geo (allowed) | 3.20 | 0.097 | 48.4 | **56.0** | 51.8 | 31.7 | 50.5 |
| 0.020 | 0.0 | geo (allowed) | 3.20 | 0.107 | 53.1 | **57.9** | 54.2 | 33.8 | 49.7 |
| 0.050 | 0.0 | geo (allowed) | 3.20 | 0.126 | 60.3 | **62.5** | 58.8 | 37.0 | 49.2 |
| 0.125 | 0.0 | geo (allowed) | 3.20 | 0.175 | 71.4 | **70.2** | 66.1 | 42.1 | 48.9 |
| 0.300 | 0.0 | geo (allowed) | 3.20 | 0.289 | 82.7 | **80.6** | 73.7 | 47.5 | 49.3 |
| 1.000 | 0.0 | **firehose cap** | 5.20 | 0.307 | 83.7 | **39.0** | 56.9 | 27.0 | 16.2 |
| 3.000 | 0.0 | **firehose cap** | 11.20 | 0.307 | 83.7 | **19.3** | 28.2 | 16.2 | 3.4 |
| 0.005 | 0.5 | geo (allowed) | 4.30 | 0.074 | 32.7 | **25.0** | 26.9 | 16.3 | 25.9 |
| 0.125 | 0.5 | geo (allowed) | 4.30 | 0.114 | 56.3 | **35.7** | 41.9 | 23.9 | 24.9 |
| 0.300 | 0.5 | geo (allowed) | 4.30 | 0.173 | 71.2 | **44.0** | 53.3 | 28.8 | 25.1 |
| 1.000 | 0.5 | **firehose cap** | 4.56 | 0.372 | 86.6 | **48.6** | 63.8 | 31.7 | 22.1 |
| 3.000 | 0.5 | **firehose cap** | 9.36 | 0.371 | 86.5 | **22.9** | 38.1 | 18.5 | 4.8 |
| 0.005 | 1.5 | geo (allowed) | 13.10 | 0.055 | 9.1 | **2.6** | 2.6 | 2.4 | 2.5 |
| 0.125 | 1.5 | geo (allowed) | 13.10 | 0.063 | 21.0 | **4.7** | 5.0 | 4.3 | 2.4 |
| 0.300 | 1.5 | geo (allowed) | 13.10 | 0.075 | 33.7 | **7.0** | 7.9 | 6.4 | 2.4 |
| 1.000 | 1.5 | geo (allowed) | 13.10 | 0.124 | 59.6 | **11.8** | 14.4 | 10.6 | 2.4 |
| 3.000 | 1.5 | geo (allowed) | 13.10 | 0.263 | 81.0 | **16.0** | 20.9 | 14.2 | 2.5 |

**Physical interpretation of the two regimes and closure sensitivity:**
- **Geometry-limited regime ($\beta_e \in [0.005, 0.30]$):** Total-energy $f_{\rm nt,E}^{\rm pin}$ is $\beta_e$-invariant (`48.9–50.5%` at $b_g=0$, `2.4–2.5%` at $b_g=1.5$), whereas the **energy-gain partition $f_{\rm nt,gain}^{\rm pin}$ rises strongly with $\beta_e$** (`56.0% -> 80.6%` at $b_g=0$; `2.6% -> 7.0%` at $b_g=1.5$; free dual $M+\kappa$: `31.7% -> 47.5%` and `2.4% -> 6.4%`), following the exact law of §2.3 item 4 as fixed direct bulk heating shrinks from `51.6%` to `17.3%` of total gain ($b_g=0$).
- **Direct-heating closure sensitivity (`dW_dir_closure_sensitivity`, exact continuum spectrum at $b_g = 0$):** Because the low-$\beta_e$ rise of $f_{\rm nt,gain}$ is driven by $\rho = \frac{3}{4}\beta_e/\Delta W_{\rm dir}$, removing direct bulk heating ($\Delta W_{\rm dir} = 0$) leaves $f_{\rm nt,gain}$ flat in $\beta_e$ (`86.3%` pinned / `84.8%` fit-additive / `54.5%` free across $\beta_e = 0.005\text{–}0.30$). Varying constant $\Delta W_{\rm dir}$ across `0.025 -> 0.050 -> 0.100` shifts the $\beta_e = 0.005\text{–}0.30$ continuum pinned-gain span from `49.4%–78.6%` to `48.1%–73.4%` to `47.5%–66.8%` (free: `31.4%–49.6%`, `30.7%–46.4%`, `30.3%–42.3%`), while a Yin+25-like $\Delta W_{\rm dir} = 0.05\sqrt{\beta_e/0.125}$ scaling preserves a gentler monotonic rise (`52.6% -> 69.3%` pinned; `33.4% -> 43.9%` free).
- **Firehose-capped regime ($\beta_e > \beta_{e,\rm crit}(b_g)$, with $\beta_{e,\rm crit} = \{0.33, 0.38, 0.51, 0.89, 1.85, 3.67, 11.96\}$ for $b_g = \{0, 0.15, 0.3, 0.5, 0.75, 1.0, 1.5\}$):** At $b_g = 0$, capping $\Delta W_{\rm Fermi} \le 0.25$ turns $f_{\rm nt,gain}^{\rm pin}$ over from its `80.6%` peak at $\beta_e=0.30$ down to **`39.0%` at $\beta_e = 1.0$ and `19.3%` at $\beta_e = 3.0$** (fit-additive: `56.9%` and `28.2%`; free dual: `27.0%` and `16.2%`; total-energy $f_{\rm nt,E}^{\rm pin}$ collapses to **`16.2%` and `3.4%`**). Note that at $\beta_e = 1.0, b_g = 0$, `E_tot_fit / W_tot = 0.909` creates a `17.9 pp` spread between $f_{\rm nt,gain}^{\rm pin}$ (`39.0%`, denominator $W_{\rm tot}-W_0$) and fit-additive $f_{\rm nt,gain}^{\rm pin,fit}$ (`56.9%`, denominator $E_{\rm tot,fit}-W_0$), while all three definitions — as well as the fit-free closed-form excess above $4.5\,T_{\rm inj}$ from §2.3 item 4 (`42.9% -> 65.5%` over $\beta_e = 0.005\text{–}0.30$, turning over to `49.8%` and `37.1%` at $\beta_e = 1.0, 3.0$, verified in `verify.py`) — show the same low-$\beta_e$ rise, turnover, and high-$\beta_e$ suppression.
- **Dependence on cap scaling & $\tau_r/\tau_{\rm esc0}$ (`beta_bg_free_energy_cap_steady`, `taur_firehose_beta_sensitivity`):** Under $\Delta W_{\rm cap} = 0.25(1+b_g^2)$, $f_{\rm nt,gain}^{\rm pin}$ exhibits a non-monotonic bump at moderate guide field (`48.6%` [$f_{\rm nt,E}^{\rm pin} = 22.1\%$] at $\beta_e=1.0, b_g=0.5$ and `27.9%` [$7.2\%$] at $\beta_e=3.0, b_g=1.0$, where $\Delta W_e = 0.472$ approaches the entire $B_x^2/(8\pi n) = 0.50$ budget). If instead the electron Fermi gain is capped strictly at half the reconnecting-field energy independent of $b_g$ ($\Delta W_{\rm cap} = 0.25\,m_i C_{A0}^2$), the non-monotonic bump **disappears completely** into a flat plateau (`39.0%` gain / `16.2%` total for $b_g \le 0.5$ at $\beta_e=1.0$; `19.3%` gain / `3.4%` total for $b_g \le 1.0$ at $\beta_e=3.0$) before falling monotonically at larger $b_g$. Varying $\tau_r/\tau_{\rm esc0} \in \{1.8, 2.2, 3.0\}$ at $b_g = 0$ (spanning hard 2D plasmoid merging to 3D chaotic escape Li+19) shifts the firehose threshold $\beta_{e,\rm crit}(0) = \{0.200, 0.333, 0.600\}$ and low-$\beta_e$ ($\beta_e = 0.005\text{–}0.20$) gain span (`76.1% -> 96.3%` [fit-additive `64.7% -> 79.3%`], `56.0% -> 75.8%`, `30.5% -> 46.8%` [`55.9%` at $\beta_e=0.50$]), whereas above $\beta_{e,\rm crit}(0)$ ($\beta_e = 1.0, 3.0$) all three curves collapse **identically** onto the cap-controlled solution (`39.0%` and `19.3%` gain; `16.2%` and `3.4%` total) because $\Lambda_{\rm cap}$ is independent of $\tau_r/\tau_{\rm esc0}$.

![Cap-scaling, direct-heating closure, transient lag, and continuum error separation](figures/fig4_caps_and_transients.png)

### 5.2 Parallel Electric Field ($\Phi_\parallel$ vs distributed $W_\parallel$) & $\tau_r/\tau_{\rm esc0}$
- **Localized entry $\Phi_\parallel$ vs distributed $W_\parallel$** (at $\beta_e=0.125, \Delta T_{\rm dir}=0$): both yield the exact same mean energy $\langle W\rangle = (W_0 + \Phi_\parallel)/(1-\Lambda)$ (e.g., `0.264` vs `0.265` at $b_g=0.1, \Phi_\parallel=0.05$; `0.631` vs `0.636` at $\Phi_\parallel=0.25$), but produce very different spectral shapes: localized $\Phi_\parallel$ preserves a sharp lower cutoff and keeps free $f_{\rm nt,gain}^{\rm net} = 22.1\% \to 13.2\%$ ($f_{\rm nt,E}^{\rm A21,free} = 18.1\% \to 14.8\%$) over $\Phi_\parallel = 0.05\text{–}0.25$ at $b_g=0.1$, whereas distributed $W_\parallel$ broadens the core into a quasi-exponential distribution (`free gain = 7.8% -> 6.7%`, `free total = 2.1% -> 1.9%`, `M+tail = 18.9% -> 24.7%`). In the strong-$B_g$, $E_\parallel$-dominated limit ($b_g=1.0, \beta_e=0.02, \Phi_\parallel=0.25$), this definition contrast becomes extreme: localized $\Phi_\parallel$ gives a shifted bump that reads `68.5%` under `M+tail` excess yet only `0.09%` total / `0.05%` gain in free dual $M+\kappa$ (whereas distributed $W_\parallel$ gives `16.4%` `M+tail` vs `0.91%` total / `1.61%` gain).
- **Merger-to-escape ratio $\tau_r/\tau_{\rm esc0}$:** At $b_g=0.1, \beta_e=0.125$, reducing $\tau_r/\tau_{\rm esc0}$ from $10.0 \to 5.0 \to 3.0 \to 2.2 \to 1.8 \to 1.2$ raises $\Lambda$ from $0.098 \to 0.817$ ($p = 11.20 \to 2.22$), lifting fit-additive $f_{\rm nt,gain}^{\rm pin,fit}$ from `7.0% -> 21.9% -> 46.4% -> 65.0% -> 75.5% -> 91.1%` (and free $f_{\rm nt,gain}^{\rm net}$ from `5.5% -> 13.4% -> 26.6% -> 41.0% -> 53.8% -> 95.1%`; total-energy $f_{\rm nt,E}^{\rm pin}$ from `3.4% -> 85.1%`). *(Note: at the hardest point $\tau_r/\tau_{\rm esc0}=1.2$, $p=2.22$, unweighted $f_{\rm nt,gain}^{\rm pin}$ reaches `113.9%` because `E_tot_fit > W_tot` near $\kappa \to 1.5$, underscoring why the fit-additive ratio `91.1%` should be used near the hard-tail limit.)*
- **Escape-law sensitivity ($b_g=0.1$):** Energy-dependent loss (`capped_streaming`, $\tau_{\rm esc}^{-1} = 1 + \sqrt{W/E_{\rm ref}}$) suppresses $\langle W\rangle$ from `0.264` (constant) to `0.171` ($E_{\rm ref}=4$) and `0.132` ($E_{\rm ref}=1$), cutting $f_{\rm nt,gain}^{\rm pin}$ from `68.2%` to `40.8%` and `25.4%` (free $f_{\rm nt,gain}^{\rm net}$: `40.9% -> 25.2% -> 23.2%`).
- **Finite-duration open-sheet transient equilibration (`transient_open_sheet`, $\beta_e = 0.125$, starting from directly heated $F_M(T_{\rm inj})$):** Although mean energy equilibrates exponentially on $\tau_{\rm eq} = \tau_{\rm esc0}/(1-\Lambda)$ (`1.80, 1.43, 1.18 tau_esc0` at $b_g = 0.10, 0.50, 1.00$), the nonthermal tail lags significantly behind because multiplicative Fermi acceleration builds the tail out to $W_{\rm cut}(t) \sim T_{\rm inj} e^{\Lambda t}$. At $b_g = 0.10$, Fermi energy gain already reaches `66.2%` of steady state by $t = 2\,\tau_{\rm esc0}$ and `88.6%` by $t = 4\,\tau_{\rm esc0}$, yet $f_{\rm nt,gain}^{\rm pin}$ is only `14.0%` and `31.5%` (less than half of its steady-state `68.2%`), requiring $t \gtrsim 8\,\tau_{\rm esc0}$ (`71.0%` at $t=8$, `68.1%` at $t=16$) for the source energy-gain partition to fully develop. Thus impulsive bursts shorter than a few $\tau_{\rm esc0}$ yield systematically smaller nonthermal gain fractions than steady-state estimates.

### 5.3 Direct Bulk Heating vs. Post-Release Coulomb Thermalization

![Post-release Coulomb thermalization, 2D bridge, and convergence](figures/fig3_thermalization_2d_conv.png)

- **At the source** ($\beta_e=0.125$): for coronal reconnection $\nu_c \tau_{\rm esc0} \le 0.1$, in-situ collisional reprocessing is **$\le 0.73\%$** of total energy gain at $b_g=0.10$ (`P_coll_to_bath = 0.00123` vs `dW_dir + P_F = 0.1678`, and `<= 0.77%` at $b_g=0.25$). This weak-collisionality bound is confirmed analytically by first-order perturbation theory on the exact collisionless spectrum $F_0(W)$, yielding $P_{\rm coll\to bath}^{(1)} = 2(\nu_c\tau_{\rm esc0})T_{\rm inj}\,\mathcal{I}(\Lambda)$ with $\mathcal{I}(\Lambda) = \int_0^\infty x^{-1/2}\psi(x)\big[\frac{F_M - (1+\frac{3}{2}\Lambda)F_0}{\Lambda x} + F_0\big]\,dx$: at $\nu_c\tau_{\rm esc0}=0.1$ this predicts $P_c^{(1)} = 0.001233$ (`0.745%` of gain) at $b_g=0.10$ and $0.001157$ (`0.784%`) at $b_g=0.25$ (matching the full PDE to `0.5–0.6%`) and explains why softer guide-field tails reprocess a slightly larger fraction of their Fermi gain ($P_c^{(1)}/\Delta W_{\rm Fermi}$ rises `1.07% -> 1.19% -> 1.51%` across $b_g = 0.10 \to 0.25 \to 0.50$) because more Fermi energy sits near the thermal core where $\nu_c(W)\propto W^{-3/2}$ is strongest. Only when $\nu_c \tau_{\rm esc0} \ge 1$ (`6.67%`) to `10` (`35.46%`) does in-situ thermalization substantially reduce $f_{\rm nt,gain}^{\rm pin}$ (`68.2% -> 51.8% -> 17.5%`) and free $f_{\rm nt,gain}^{\rm net}$ (`40.9% -> 39.3% -> 16.7%`).
- **During post-release propagation** (`t_prop = 0 -> 100 / nu_c`, collisionless $b_g=0.10, \beta_e=0.125$ source with `29.4%` direct bulk heat + `70.6%` Fermi gain, `energy_err` $\le 10^{-13}$):

| $\nu_c t_{\rm prop}$ | Direct bulk heat (% src gain) | Coll. heat to bath (% src gain) | Remaining pinned tail gain (% src gain) | Remaining $E_{\rm nt}/E_{\rm nt,0}$ (%) | Remaining $f_{\rm nt,gain}^{\rm free}$ (%) | Remaining $f_{\rm nt,E}^{\rm A21,free}$ (%) |
|---:|---:|---:|---:|---:|---:|---:|
| 0.0 | 29.4 | 0.0 | 68.2 | 100.0 | 40.9 | 30.0 |
| 0.5 | 29.4 | 3.4 | 58.4 | 95.3 | 46.3 | 34.0 |
| 1.0 | 29.4 | 6.5 | 54.8 | 91.0 | 49.0 | 35.8 |
| 2.0 | 29.4 | 11.8 | 50.1 | 83.4 | 52.7 | **37.7** |
| 5.0 | 29.4 | 23.6 | 42.8 | 66.4 | **56.3** | **37.8** |
| 10.0 | 29.4 | 35.7 | 35.1 | 48.9 | 53.6 | 32.5 |
| 20.0 | 29.4 | 48.0 | 19.4 | 31.3 | 39.1 | 20.3 |
| 50.0 | 29.4 | 59.6 | 8.0 | 14.9 | 20.2 | 8.8 |
| 100.0 | 29.4 | 64.3 | 5.0 | 8.3 | 12.2 | 4.9 |

**Key physical signature:** Because $\nu_c(W)\propto W^{-3/2}$ thermalizes lower-energy core electrons much faster than power-law tail electrons, the remaining tail's share of the *un-thermalized* distribution in a free dual $M+\kappa$ fit **rises non-monotonically (`40.9% -> 56.3%` gain; `30.0% -> 37.8%` total) at $\nu_c t_{\rm prop} = 2\text{–}5$** even while the absolute nonthermal tail energy gain falls from `68.2%` to `42.8%` of the source gain. By $\nu_c t_{\rm prop} = 10\text{–}50$, collisional thermalization converts `35.7%–59.6%` of the source energy gain into bulk thermal heat (leaving only `35.1%–8.0%` of the original source gain in the pinned tail), making a Fermi-dominated collisionless source appear thermally dominated — quantitatively connecting nonthermally dominated release events (such as Motorina, Fleishman & Kontar 2020, `10.3847/1538-4357/ab67d1`, corresponding to our $\Delta W_{\rm dir}\to 0$ limit) to thermally dominated post-propagation inventories. At late times ($\nu_c t_{\rm prop} \ge 20$), the surviving tail energy approaches the exact cold-target Spitzer slowing-down law $W_{\rm turn}(t) = T_{\rm bg}(\frac{3}{2}\nu_c t_{\rm prop})^{2/3} \Rightarrow E_{\rm nt}(t) \propto (\nu_c t_{\rm prop})^{-\frac{2}{3}(p-2)}$: for $b_g = 0.10$ ($p = 3.244$, exponent `0.829`), full PDE decay ratios `0.476` ($\nu_c t = 20 \to 50$) and `0.561` ($50 \to 100$) match the exact cold-target scaling `0.468` and `0.563` to `0.4–1.7%` (whereas earlier warm-target diffusion at $10 \to 20$ retards decay to `0.640` vs cold-target `0.569`).
- **Robustness across $(\beta_e, b_g)$ (`post_release_thermalization_multi`, `energy_err` $\le 8.7\times 10^{-14}$):** The same differential-thermalization signature persists at lower upstream beta ($\beta_e = 0.02, b_g = 0.10$, direct heating `47.8%` of gain: collisional bath heat reaches `26.3%–43.9%` at $\nu_c t_{\rm prop} = 10\text{–}50$, remaining pinned tail gain drops `56.0% -> 28.0% -> 6.1%`, while remaining free dual $M+\kappa$ rises `32.7% -> 41.9%` gain / `30.2% -> 37.9%` total at $\nu_c t_{\rm prop} = 2\text{–}5$) and at moderate guide field ($\beta_e = 0.125, b_g = 0.50$, steeper source $p = 4.30$, direct heating `43.7%`: bath heat reaches `36.6%–53.8%` at $\nu_c t_{\rm prop} = 10\text{–}50$, remaining free dual rises `23.9% -> 35.1%` gain / `15.6% -> 20.9%` total at $\nu_c t_{\rm prop} = 2\text{–}5$, and the softer tail thermalizes faster to just `1.6%` remaining pinned tail gain by $\nu_c t_{\rm prop} = 50$).
- **External warm-target bath vs. colder ambient loop vs. isolated self-thermalizing coronal trap (`isolated_self_thermalization`, `post_release_ambient_Te0`):** Contrasting three physically distinct coronal propagation environments clarifies the origin of the intermediate bump:
  1. *Colder unheated ambient coronal loop* ($T_{\rm bg} = T_{e0} = 0.0625 < T_{\rm inj}$, `energy_err = 7.05e-13`): both the directly heated bulk (`29.4%` of gain) and the Fermi tail lose energy to the ambient loop, raising collisional heat deposition to `45.8%–81.8%` of total source gain at $\nu_c t_{\rm prop} = 10\text{–}50$ (`89.6%` at `100`) and amplifying the differential-cooling bump as $T_M$ cools sharply from `0.1407 -> 0.0600` (free dual $M+\kappa$ peaks at `88.0%` gain / `58.4%` total at $\nu_c t_{\rm prop} = 5\text{–}10$).
  2. *Warm-target bath at $T_{\rm bg} = T_{\rm inj}$* (table above): `35.7%–59.6%` to bath at $\nu_c t_{\rm prop} = 10\text{–}50$, moderate bump (`56.3%` gain / `37.8%` total at $\nu_c t_{\rm prop} = 2\text{–}5$).
  3. *Isolated self-thermalizing coronal trap* ($P_{\rm coll}(T_{\rm bg}^*(t)) \equiv 0$, `max_energy_err = 3.95e-14`, `particle_err = 2.13e-13`, `solve_1d_self_thermalizing`): as $T_{\rm bg}^*(t)$ rises smoothly from `0.1439` ($\nu_c t = 0.5$) to `0.1724` ($\nu_c t = 100$, approaching $T_{\rm eq} = \frac{2}{3} W_{\rm src} = 0.1760$), the fitted core $T_M$ heats from `0.1407 -> 0.1719` and the **intermediate non-monotonic rise disappears completely**: free dual $M+\kappa$ decays **strictly monotonically** (`40.9% -> 32.4% -> 26.3% -> 19.6% -> 4.4% -> 2.3%` gain; `30.0% -> 23.0% -> 18.3% -> 13.4% -> 2.9% -> 1.5%` total, Fig. 3a cyan dashed curve; $M+\text{tail}$ gain `52.5% -> 31.4% -> 16.8% -> 5.7% -> 3.3%`). The intermediate bump is therefore a specific diagnostic of fast electrons propagating into a cooler external reservoir ($T_{\rm bg} \le T_{\rm inj}$) rather than self-thermalizing in an isolated trap.

### 5.4 2D Betatron, Parallel-Loss, and Direct 2D Firehose Stability Check (`sensitivity_2d`, `firehose_2d_beta_scan`)
- **Betatron & parallel-loss sensitivity ($b_g=0.25$, `particle_err` $\le 1.7\times 10^{-13}$, `energy_err` $\le 1.6\times 10^{-13}$):** At $\nu_{\rm sc}\tau_{\rm esc0}=5.0$, adding betatron cooling ($\Lambda_{\rm bet} = -0.15$) steepens $p$ from `3.034 -> 3.679` and lowers free $f_{\rm nt,gain}^{\rm net}$ from `45.6% -> 32.1%` (`f_nt,E`: `33.4% -> 21.0%`, $\langle W\rangle: 0.266 \to 0.210$); betatron compression ($\Lambda_{\rm bet} = +0.15$) hardens $p \to 2.582$ and raises free $f_{\rm nt,gain}^{\rm net} \to 64.1\%$ (`f_nt,E`: `51.3%`, $\langle W\rangle = 0.369$). Field-aligned escape (`parallel_loss`, $E_{\rm ref}=4.0, 1.0$) steepens $p$ to `3.905, 4.714` and drops free $f_{\rm nt,gain}^{\rm net}$ to `32.0%, 26.4%` (`f_nt,E`: `21.0%, 16.4%`).
- **2D $\beta_e$-gain scaling & direct electron firehose parameter $\mathcal{F}_e = (P_\parallel - P_\perp)/(B^2/4\pi) = (2W_\parallel - W_\perp)/(1 + b_g^2)$ (`firehose_2d_beta_scan`, $b_g = 0.10, N_E = 240, N_\mu = 32, W_{\max} = \max(2000, 4000 T_{e0})$, `top_bin_E_frac` $\le 1.0\times 10^{-2}$, `energy_err` $\le 3.3\times 10^{-14}$):** In 2D at $\nu_{\rm sc}\tau_{\rm esc0} = 8.0$ ($T_\parallel/T_\perp = 1.056$), total-energy $f_{\rm nt,E}^{\rm pin}$ stays flat at `51.2–53.3%` across $\beta_e = 0.005\text{–}0.30$ while $f_{\rm nt,gain}^{\rm pin}$ rises monotonically from `57.1%` to `78.8%` (fit-additive `54.6% -> 76.8%`), confirming that the 1D energy-gain scaling mechanism carries over directly to 2D pitch-angle transport. Simultaneously, measuring $\mathcal{F}_e$ directly from $F(W,\mu)$ shows that for moderate scattering ($\nu_{\rm sc}\tau_{\rm esc0} = 1, 2, 5, 8$, giving $T_\parallel/T_\perp = 1.52, 1.24, 1.09, 1.06$), pure-electron $\mathcal{F}_e$ stays below unity even at $\beta_e = 1.0$ (`0.601, 0.261, 0.096, 0.058`; exact continuum §2.3 item 6 gives `0.532, 0.236, 0.089, 0.054`) where the uncapped gain $\Delta W_e = 0.84\text{–}1.31\,m_i C_{A0}^2$ already violates the reconnecting magnetic free energy $B_x^2/(8\pi n) = 0.50\,m_i C_{A0}^2$; by the exact closed-form threshold of §2.3 item 6, pure-electron $\mathcal{F}_e = 1$ triggers at $b_g = 0.10$ only below $\nu_{\rm sc,FH} = 0.627$ ($\beta_e = 1.0$), $0.349$ ($\beta_e = 0.30$), and $0.279$ ($\beta_e = 0.125$), approaching the exact runaway boundary $\nu_{\rm sc,div} = 0.203$. Thus, in moderately scattered reconnection, either the global $B_x^2$ free-energy budget or ion-driven fluid firehose backreaction limits high-$\beta_e$ acceleration before pure-electron anisotropy reaches $\mathcal{F}_e = 1$, reinforcing the §5.1 comparison between the $(1+b_g^2)$ firehose cap and the $b_g$-independent $B_x^2$ cap.

### 5.5 Physical Coronal Flare Mapping, Relativistic Validity, and Finite-$W_{\rm cut}$ Cutoff (`coronal_dimensional_mapping`, `finite_Wcut_sensitivity`)
Converting our dimensionless parameters to CGS coronal flare units ($\ln\Lambda_C = 20$, $b_g = 0.10$, $\Delta W_{\rm dir} = 0.05\,m_i C_{A0}^2$, plasmoid crossing $\tau_{\rm island} = 500\text{ km}/C_{A0}$):

| Coronal regime $(B_0, n_e, T_{e0})$ | $m_i C_{A0}^2$ (keV) | $\beta_e$ | $T_{\rm inj}$ (keV) | $\nu_c \tau_{\rm island}$ | $N_{\rm col}(\nu_c t=10)$ ($\text{cm}^{-2}$) | $E(W > 128\text{ keV})/E_{\rm tot}$ |
|---|---:|---:|---:|---:|---:|---:|
| High-beta loop ($30\text{ G}, 10^{10}, 3\text{ MK}$) | 4.5 | 0.1157 | 0.41 | 71.8 | $1.27\times 10^{18}$ | 0.36% |
| Moderate flare ($50\text{ G}, 10^{10}, 2\text{ MK}$) | 12.4 | 0.0278 | 0.59 | 25.0 | $2.64\times 10^{18}$ | 0.57% |
| Typical impulsive ($100\text{ G}, 10^{10}, 2\text{ MK}$) | 49.7 | 0.0069 | 1.83 | 2.27 | $2.56\times 10^{19}$ | 2.17% |
| Strong active ($100\text{ G}, 3\times 10^9, 2\text{ MK}$) | 165.6 | 0.0021 | 5.69 | 0.068 | $2.49\times 10^{20}$ | 8.01% |
| Extreme $B$ ($200\text{ G}, 3\times 10^9, 2\text{ MK}$) | 662.2 | 0.0005 | 22.24 | 0.004 | $3.80\times 10^{21}$ | 38.38% |

Three physical takeaways follow directly: (1) for typical coronal flares ($B_0 \le 100\text{ G}, n_e \ge 3\times 10^9\text{ cm}^{-3}$), $\le 2.2\text{–}8.0\%$ of electron energy lies above $0.25\,m_e c^2 = 128\text{ keV}$, confirming the nonrelativistic formulation (while extreme $200\text{ G}, 3\times 10^9\text{ cm}^{-3}$ regions reach `38.4%` and require relativistic transport); (2) the post-release thermalization window $\nu_c t_{\rm prop} = 10\text{–}50$ maps to $N_{\rm col} \sim 2.6\times 10^{19}\text{–}1.3\times 10^{20}\text{ cm}^{-2}$ in typical impulsive flares, matching observed warm-target HXR loop column depths; and (3) while hot low-density sheets ($100\text{ G}, 3\times 10^9\text{ cm}^{-3}$) sit in the collisionless source limit ($\nu_c \tau_{\rm island} = 0.068 \le 0.1$), cooler/denser sheets ($30\text{–}100\text{ G}, 10^{10}\text{ cm}^{-3}$) can reach $\nu_c \tau_{\rm esc0} \gtrsim 1$ at the thermal core, making §5.3's in-situ collisionality scan directly relevant. Finally, truncating the exact $b_g = 0.10, \beta_e = 0.125$ spectrum at a finite system-size cutoff $W_{\rm cut}$ (Yin+26 `2512.13394`) lowers fit-additive $f_{\rm nt,gain}^{\rm pin,fit}$ monotonically from `63.0%` ($W_{\rm cut} = 100\text{–}400\,m_i C_{A0}^2$) to `61.7%` ($25$), `58.0%` ($10$), `52.3%` ($5$), `39.2%` ($2$), and `25.1%` ($1\,m_i C_{A0}^2$), showing convergence once $W_{\rm cut} \gtrsim 25\,m_i C_{A0}^2 \approx 260\,T_{\rm inj}$.

---

## 6. Full Numerical Convergence Tables (with +1 Refinement Beyond Headline)

### 6.1 1D Steady State ($b_g=0.25, \beta_e=0.125, \Delta T_{\rm dir}=0.03333, W_\parallel=0.02, \nu_c=0.1$)
| $N_E$ ($W_{\max}=200$) | $\langle W\rangle$ | $f_{\rm nt,E}^{\rm A21,free}$ (%) | $f_{\rm nt,E}^{M+\rm tail}$ (%) | $f_{\rm nt,gain}^{\rm net}$ (%) | $\kappa$ | Energy err |
|---:|---:|---:|---:|---:|---:|---:|
| 200 | 0.288130 | 3.8878 | 15.6735 | 9.8711 | 2.9067 | $3.85\times 10^{-16}$ |
| 400 | 0.278830 | 3.0291 | 13.5975 | 7.8412 | 3.0565 | $5.97\times 10^{-16}$ |
| **800 (headline)** | **0.274786** | **2.5983** | **12.6510** | **6.8122** | **3.1603** | $2.02\times 10^{-16}$ |
| **1600 (+1 ref.)** | **0.273045** | **2.4057** | **12.2186** | **6.3400** | **3.2144** | $8.13\times 10^{-16}$ |

*(Independent cross-check in `verify.py`: a 2nd-order centered-in-$\xi = \ln W$ solver for this full coupled Fermi + $E_\parallel$ + Chandrasekhar–Spitzer PDE converges strictly at $4.00\times$ $\mathcal{O}(N_E^{-2})$ to continuum $\langle W\rangle_{\rm ref} = 0.271864$ [`energy_err = 2.04e-16`], confirming monotonic convergence of the strictly positive M-matrix Chang–Cooper errors `+0.0163 -> +0.0070 -> +0.0029 -> +0.0012` while avoiding the minor tail negativity `min G = -2.2e-5` of pure centered differences.)*

| $W_{\max}$ ($N_E=800$) | $\langle W\rangle$ | $f_{\rm nt,E}^{\rm A21,free}$ (%) | $f_{\rm nt,gain}^{\rm net}$ (%) | Top-bin $E$ frac | Energy err |
|---:|---:|---:|---:|---:|---:|
| 30.0 | 0.274196 | 1.2968 | 3.6342 | $9.73\times 10^{-4}$ | $1.01\times 10^{-15}$ |
| 100.0 | 0.274610 | 2.3231 | 6.2132 | $1.87\times 10^{-4}$ | $2.02\times 10^{-16}$ |
| **200.0 (headline)** | **0.274786** | **2.5983** | **6.8122** | $7.30\times 10^{-5}$ | $2.02\times 10^{-16}$ |
| **600.0 (+1 ref.)** | **0.275043** | **2.6224** | **6.8713** | $8.59\times 10^{-6}$ | $6.05\times 10^{-16}$ |

### 6.2 Headline Firehose-Capped Phase-Map Gain Partition Convergence (`phase_map_gain_NE`)
| $(b_g, \beta_e)$ | $N_E=400$: $\Delta W_e$ / $f_{\rm nt,gain}^{\rm pin}$ / $f_{\rm nt,E}^{\rm pin}$ | **$N_E=800$ (headline)**: $\Delta W_e$ / $f_{\rm nt,gain}^{\rm pin}$ / $f_{\rm nt,E}^{\rm pin}$ | **$N_E=1600$ (+1 ref.)**: $\Delta W_e$ / $f_{\rm nt,gain}^{\rm pin}$ / $f_{\rm nt,E}^{\rm pin}$ |
|---|---:|---:|---:|
| $(0.0, 0.005)$ | 0.0993 / 57.62% / 51.92% | **0.0970 / 55.99% / 50.52%** | **0.0959 / 55.16% / 49.82%** |
| $(0.0, 0.125)$ | 0.1799 / 71.71% / 50.15% | **0.1747 / 70.21% / 48.90%** | **0.1722 / 69.54% / 48.30%** |
| $(0.0, 0.300)$ | 0.2985 / 81.86% / 50.55% | **0.2885 / 80.62% / 49.35%** | **0.2837 / 79.90% / 48.73%** |
| $(0.0, 1.000)$ [cap] | 0.3149 / 40.77% / 17.05% | **0.3073 / 39.02% / 16.17%** | **0.3036 / 38.27% / 15.76%** |
| $(0.0, 3.000)$ [cap] | 0.3133 / 20.71% / 3.78% | **0.3065 / 19.31% / 3.44%** | **0.3032 / 18.41% / 3.25%** |
| $(1.5, 0.005)$ | 0.0551 / 2.92% / 2.90% | **0.0550 / 2.56% / 2.52%** | **0.0549 / 2.34% / 2.29%** |
| $(1.5, 0.300)$ | 0.0760 / 7.96% / 2.79% | **0.0754 / 7.05% / 2.45%** | **0.0751 / 6.50% / 2.24%** |
| $(1.5, 3.000)$ | 0.2680 / 17.83% / 2.82% | **0.2625 / 15.95% / 2.46%** | **0.2598 / 14.80% / 2.26%** |

*(Headline $N_E = 800$ agrees with $N_E = 1600$ to $\le 0.9$ pp in $f_{\rm nt,gain}^{\rm pin}$ at $b_g=0$ and $\le 1.2$ pp at $b_g=1.5$, halving monotonically as $\mathcal{O}(N_E^{-1})$.)*

**Exact continuum error separation (`exact_continuum_error_separation`, `inflow_bc=True` energy err $\le 3.5\times 10^{-16}$):** Comparing the headline zero-flux $N_E=800$ solver (`zf800`) against the same solver with exact analytical low-energy inflow $J_{-1/2} = \Lambda W_{\min} F_M(W_{\min}; T_{\rm inj})/(1+\frac{3}{2}\Lambda)$ (`in800`, `in1600`) and the exact continuum spectrum $F_{\rm exact}(W)$ cleanly separates the zero-flux $W_{\min}$ boundary-layer offset in the unweighted log-space pinned fit from 1st-order upwind grid error:

| $(b_g, \beta_e)$ | `zf800` $f_{\rm nt,gain}^{\rm pin}$ | `in800` | `in1600` | Exact continuum $F_{\rm exact}$ *(fit-add / $f_{\rm nt,E}$)* | $W_{\min}$ BC offset | Upwind err ($N_E=800 \to 1600$) |
|---|---:|---:|---:|---:|---:|---:|
| $(0.0, 0.005)$ | 55.99% | 53.23% | 52.28% | 51.40% *(49.13% / 47.88%)* | +2.76 pp | +1.84 → +0.88 pp |
| $(0.0, 0.125)$ | 70.21% | 66.62% | 65.78% | 64.94% *(64.19% / 46.44%)* | +3.58 pp | +1.68 → +0.84 pp |
| $(0.0, 0.300)$ | 80.62% | 76.48% | 75.57% | 74.78% *(72.37% / 46.86%)* | +4.15 pp | +1.70 → +0.79 pp |
| $(0.0, 1.000)$ [cap] | 39.02% | 38.38% | 37.58% | 36.78% *(55.23% / 15.17%)* | +0.65 pp | +1.60 → +0.79 pp |
| $(0.0, 3.000)$ [cap] | 19.31% | 19.22% | 18.29% | 17.26% *(23.32% / 3.02%)* | +0.08 pp | +1.96 → +1.03 pp |
| $(1.5, 0.005)$ | 2.56% | 2.55% | 2.33% | 2.08% *(2.12% / 2.03%)* | 0.00 pp | +0.47 → +0.25 pp |
| $(1.5, 0.300)$ | 7.05% | 7.05% | 6.49% | 5.90% *(6.41% / 2.03%)* | −0.01 pp | +1.15 → +0.59 pp |
| $(1.5, 3.000)$ | 15.95% | 15.89% | 14.72% | 13.39% *(16.26% / 2.03%)* | +0.06 pp | +2.50 → +1.33 pp |

With exact low-energy inflow, the upwind error halves cleanly by $2.0\times$ from $N_E = 800 \to 1600$ and extrapolates directly to the exact continuum spectrum (`51.4% -> 74.8%` over $\beta_e = 0.005\text{–}0.30$ at $b_g=0$, turning over to `36.8%` and `17.3%` under firehose capping; `2.1% -> 5.9%` at $b_g=1.5$), confirming all conclusions are invariant in the continuum limit. (Independently, 2nd-order Crank–Nicolson in $\xi = \ln W$ matches all ten exact continuum $f_{\rm nt,gain}^{\rm pin}$ values to $\le 0.28$ pp already at $N_E = 400$.)

### 6.3 Hardest Pure-Fermi Tail vs Exact Analytical ($b_g=0.10, \Lambda=0.4456, p_{\rm ex}=3.2440, W_{\rm ex}=0.169112$)
| $(N_E, W_{\max})$ | $\langle W\rangle$ | Rel. err vs $W_{\rm ex}$ | $p_{\rm num}$ | $L_1$ err | Top-bin $E$ frac |
|---|---:|---:|---:|---:|---:|
| (400, 200) | 0.175124 | $3.55\times 10^{-2}$ | 3.1019 | $1.05\times 10^{-2}$ | $2.11\times 10^{-4}$ |
| (800, 400) | 0.172165 | $1.81\times 10^{-2}$ | 3.1674 | $5.46\times 10^{-3}$ | $6.00\times 10^{-5}$ |
| **(1200, 400) (headline)** | **0.171126** | **$1.19\times 10^{-2}$** | **3.1923** | **$3.64\times 10^{-3}$** | $4.98\times 10^{-5}$ |
| (1600, 800) | 0.170679 | $9.27\times 10^{-3}$ | 3.2034 | $2.84\times 10^{-3}$ | $1.99\times 10^{-5}$ |
| **(2400, 1600) (+1 ref.)** | **0.170192** | **$6.39\times 10^{-3}$** | **3.2158** | **$1.97\times 10^{-3}$** | $7.73\times 10^{-6}$ |

### 6.4 1D Time-Dependent (Da+26 transition, $t_{\rm end}=17.0$)
| $\Delta t$ ($N_E=800$) | $W_{\rm end}$ | $T_{e,\rm end}$ | $f_n(>3W_{\rm late})$ | Energy err | $N_E$ ($\Delta t=0.02$) | $W_{\rm end}$ | $T_{e,\rm end}$ | $f_n(>3W_{\rm late})$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.10 | 0.096569 | 0.064380 | 0.031341 | $0.00$ | 200 | 0.100827 | 0.067218 | 0.036112 |
| 0.05 | 0.096460 | 0.064307 | 0.030949 | $0.00$ | 400 | 0.097821 | 0.065214 | 0.034171 |
| **0.02 (headline)** | **0.096395** | **0.064263** | **0.030714** | $1.15\times 10^{-15}$ | **800 (headline)** | **0.096395** | **0.064263** | **0.030714** |
| **0.01 (+1 ref.)** | **0.096374** | **0.064249** | **0.030636** | $1.30\times 10^{-15}$ | **1600 (+1 ref.)** | **0.095701** | **0.063800** | **0.030217** |

### 6.5 2D Pitch-Angle Steady State ($b_g=0.25, \Lambda_{\rm bet}=-0.05, \nu_{\rm sc}=5.0$)
| $(N_E, N_\mu)$ ($W_{\max}=200$) | $\langle W\rangle$ | $T_\parallel/T_\perp$ | $p_{\rm num}$ | $f_{\rm nt,E}^{\rm A21,free}$ (%) | $f_{\rm nt,gain}^{\rm net}$ (%) | Particle err | Energy err | Top-bin $E$ frac |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| (80, 16) | 0.264664 | 1.0862 | 2.9247 | 36.8238 | 50.6269 | $3.77\times 10^{-15}$ | $3.78\times 10^{-15}$ | $1.06\times 10^{-3}$ |
| (160, 32) | 0.246370 | 1.0885 | 3.1767 | 29.7422 | 41.9135 | $5.11\times 10^{-15}$ | $6.08\times 10^{-15}$ | $2.11\times 10^{-4}$ |
| **(240, 48) (headline)** | **0.240997** | **1.0884** | **3.2799** | **27.4242** | **38.9958** | $3.09\times 10^{-14}$ | $3.09\times 10^{-14}$ | $1.08\times 10^{-4}$ |
| **(320, 64) (+1 ref.)** | **0.238432** | **1.0883** | **3.3362** | **26.2882** | **37.5594** | $2.43\times 10^{-14}$ | $2.42\times 10^{-14}$ | $7.50\times 10^{-5}$ |

And $W_{\max}$ at $(240, 48)$: `40 -> 100 -> 200 -> 400` gives $\langle W\rangle = 0.239710 \to 0.240465 \to 0.240997 \to 0.241519$ (`+0.22%` at `200 -> 400`), $T_\parallel/T_\perp = 1.0882 \to 1.0886$, $f_{\rm nt,E}^{\rm A21,free} = 27.72\% \to 27.50\% \to 27.42\% \to 27.63\%$, $f_{\rm nt,gain}^{\rm net} = 39.89\% \to 39.27\% \to 39.00\% \to 39.24\%$, and `energy_err` $\le 3.1\times 10^{-14}$. (Against the exact closed-form 2D Fermi+betatron moment solution and Sturm–Liouville tail eigenvalue of §2.3 item 6 — $\langle W\rangle_{\rm ex} = 0.231188$, $T_\parallel/T_\perp = 1.0870$, and $p_{2D} = 3.5280$ — both the $\langle W\rangle$ error [`+0.0335 -> +0.0152 -> +0.0098 -> +0.0072`] and the $p_{\rm num}$ error [`-0.603 -> -0.351 -> -0.248 -> -0.192`] shrink cleanly as $\mathcal{O}(N_E^{-1})$.)

### 6.6 Post-Release Coulomb Thermalization Convergence ($\Delta t$, $N_E$, & 2nd-Order Crank–Nicolson; $b_g=0.10, \beta_e=0.125$)
| Scheme, $(N_E, \Delta t)$ | Bath heat at $\nu_c t=10$ (%) | Pinned tail gain at $\nu_c t=10$ (%) | Bath heat at $\nu_c t=50$ (%) | Pinned tail gain at $\nu_c t=50$ (%) | Free gain at $\nu_c t=50$ (%) | Energy err |
|---|---:|---:|---:|---:|---:|---:|
| BE, $(800, 0.20)$ | 35.57 | 35.16 | 59.55 | 8.03 | 20.25 | $3.84\times 10^{-14}$ |
| **BE, $(800, 0.05)$ (headline)** | **35.70** | **35.10** | **59.57** | **8.01** | **20.20** | $9.39\times 10^{-15}$ |
| **BE, $(800, 0.0125)$ (+1 ref.)** | **35.73** | **35.09** | **59.58** | **8.00** | **20.19** | $9.14\times 10^{-14}$ |
| CN (2nd-order $t$), $(800, 0.05)$ | 35.75 | 34.76 | 59.58 | 8.00 | 20.19 | — *(particle $\le 10^{-13}$)* |
| BE, $(400, 0.05)$ | 34.92 | 36.76 | 59.05 | 9.12 | 22.68 | $2.18\times 10^{-14}$ |
| **BE, $(1600, 0.05)$ (+1 ref.)** | **36.07** | **34.28** | **59.80** | **7.49** | **19.02** | $4.86\times 10^{-13}$ |

*(Headline Backward Euler at $\Delta t = 0.05$ agrees with both $4\times$-finer $\Delta t = 0.0125$ and 2nd-order Crank–Nicolson to $\le 0.04$ pp in bath heat and $\le 0.01$ pp in $\nu_c t = 50$ tail gain, leaving all 1-decimal headline numbers `35.7–59.6%` and `35.1–8.0%` completely invariant in $\Delta t$; spatial refinement $N_E = 400 \to 800 \to 1600$ halves grid error cleanly as $\mathcal{O}(N_E^{-1})$.)*

---

## 7. Honest Limitations, Weakest Step, and What Remains Open

- **Weakest step:** Because this is a reduced kinetic transport model rather than a self-consistent 2D/3D electron–proton PIC or `kglobal` reconnection simulation, the macroscopic kinetic reconnection inputs — $\tau_r/\tau_{\rm esc0}$, direct slow-shock/ohmic bulk heating $\Delta T_{\rm dir}(\beta_e, b_g)$, parallel potential $e\Phi_\parallel(\beta_e, b_g)$, effective pitch-angle scattering $\nu_{\rm sc}(\beta_e, b_g)$, and firehose/energy-budget cap $\Delta W_{\rm cap}(b_g)$ — are **prescribed/calibrated** from published runs (primarily Arnold+21 at $\beta=0.25$) rather than evolved self-consistently with Maxwell's equations and ion dynamics. In particular, §5.1 shows directly that the non-monotonic $b_g$-bump at $\beta_e \ge 1$ occurs only if $\Delta W_{\rm cap} \propto (1 + b_g^2)$ is allowed to grow toward the full $B_x^2/(8\pi n) = 0.50$ budget, and vanishes under a $b_g$-independent reconnecting-field cap $\Delta W_{\rm cap} = 0.25$.
- **Additional caveats:** (1) Unweighted log-space pinned dual $M+\kappa$ fits do not enforce $E_{\rm tot,fit} = W_{\rm tot}$ exactly (`E_tot_fit / W_tot = 0.903–1.079`), producing a `4–7 pp` difference between $f_{\rm nt,gain}^{\rm pin}$ and fit-additive $f_{\rm nt,gain}^{\rm pin,fit}$ at $b_g = 0, \beta_e \le 0.30$ and `18 pp` at firehose-capped $\beta_e = 1, b_g=0$ (up to `21 pp` at $\beta_e = 3, b_g = 1.0$, and exceeding `100%` at the extreme hard-tail case $\tau_r/\tau_{\rm esc0}=1.2$ where fit-additive gives `91.1%`); both metrics and the energy-consistent free dual fit (`E_tot_fit / W_tot = 0.984–1.011`) are therefore reported together. (2) Nonrelativistic energy formulation (excludes relativistic corrections above $\sim 100\text{–}300$ keV). (3) Omits electron–proton energy coupling (Yin+25 shows $\Delta T_i/\Delta T_e \approx 4$ at $T_{e0}=T_{i0}$ and Da+26 notes $\tau_{ei} \approx 52$ s can feed proton heat to electrons during prolonged hot onsets). (4) 3D chaotic field-line transport (Li+19/Zhang+21) is folded into effective $\tau_r/\tau_{\rm esc0}$ and $\nu_{\rm sc}$ rather than resolved. (5) Benchmark points from Arnold+21 and Da+26 were digitized from PDF plots (pixel error $\sim 0.5\text{–}1\%$, plus the `bg=1.0` overlap in Fig. 4d). (6) First-order upwind advection in $W$ leaves residual $0.6\%\text{–}1.2\%$ discretization error in $\langle W\rangle$ (`+0.5 to +2.5 pp` in $f_{\rm nt,gain}^{\rm pin}$ at $N_E = 800$, halving cleanly as $\mathcal{O}(N_E^{-1})$), and the zero-flux $W_{\min}$ boundary layer adds `+2.8 to +4.2 pp` to the unweighted log-space pinned fit at uncapped $b_g = 0$ (quantified explicitly via exact-inflow and continuum error separation in §6.2).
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
21. Motorina, G. G., Fleishman, G. D., & Kontar, E. P. (2020), *ApJ* 890, 75 — https://doi.org/10.3847/1538-4357/ab67d1
