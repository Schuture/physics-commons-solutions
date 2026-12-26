# PC-010588: Physical Origin of the Near-Hilltop Starting Point for Higgs-Like Quintessence

## Executive Summary

We analyze the exact background dynamics, initial-condition sensitivity, and early-Universe dynamical preparation mechanisms for the Higgs-like quintessence model fitted to DESI DR2 BAO + compressed Planck CMB + DES-SN5YR data by Gialamas et al. (*Phys. Rev. D* **112**, 063551, 2025; arXiv:2506.21542) and restated in Gialamas (arXiv:2611.40843):
$$V(\phi) = V_0 + \frac{m^2}{2}\phi^2 + \frac{\lambda}{4}\phi^4, \qquad m^2 \equiv -\mu^2 < 0, \quad \lambda > 0, \quad v_\phi = \sqrt{\frac{\mu^2}{\lambda}}.$$

**Core Findings:**
1. **Reporting Audit (`ln` vs. `log10` discrepancy in Gialamas et al. 2025 & 2026):** Exact ODE shooting with Gialamas et al.'s Table I best-fit parameters ($\Omega_m = 0.320$, $V_0/(H_0^2 M_P^2) = 2.27$, $-m^2/H_0^2 = 2950$, $\log_{10}(v_\phi/M_P) = -1.41$, $h = 0.664$) yields a unique initial displacement
   $$\log_{10}\!\left(\frac{\phi_i^{\rm (bf)}}{M_P}\right) = -20.391131 \quad \Longleftrightarrow \quad \ln\!\left(\frac{\phi_i^{\rm (bf)}}{M_P}\right) = -46.952314 \quad \left(\phi_i^{\rm (bf)} = 4.063 \times 10^{-21}\,M_P = 9.90\,\mathrm{MeV}\right),$$
   reproducing $V(z=0)/(H_0^2 M_P^2) = 1.2166$ (paper: $1.21$), $V(v_\phi)/(H_0^2 M_P^2) = 1.1537$ (paper: $1.15$), $w(z=0) = -0.1929$ (paper: $-0.14$), $\rho_{\rm DE}(z\gg 0.1)/\rho_{\rm DE}(0) = 1.1129$, and the two-crossing oscillatory shape of Fig. 1 of arXiv:2506.21542. Vector extraction of Fig. 7 (`corner_Higgs.pdf`, axis labeled $\log_{10}\phi_i/M_{\rm p}$) independently shows nonzero support $[-21.78, -1.11]$, peak $-18.44$, and 95% HPD $[-20.26, -5.46]$ (which multiplied by $\ln 10$ gives $[-46.64, -12.57]$), confirming that the text values $\log_{10}(\phi_i^{\rm (bf)}/M_P) \simeq -46.1$ and $[-51.5, -13.3]$ reflect a natural-logarithm (`ln`) vs. base-10 (`log10`) mislabeling. At the literal value $\log_{10}(\phi_i/M_P) = -46.1$, the field remains completely frozen ($w_0 = -1.00000000$, $\phi(0)/v_\phi = 1.50 \times 10^{-25}$); reproducing $\log_{10}(\phi_i/M_P) = -46.1$ instead requires $-m^2/H_0^2 \simeq 1.36 \times 10^4$ (deep AdS minimum $V(v_\phi) \simeq -2.88\,H_0^2 M_P^2$ at $v_\phi = 0.0389\,M_P$, far outside Gialamas et al.'s prior $[0, 3000]$). **Throughout this analysis we report exact bounds for BOTH the actual best fit ($\phi_i^{\rm (bf)} = 4.06\times 10^{-21}\,M_P$), the full 95% CI ($\log_{10}(\phi_i/M_P) \in [-21.4, -5.0]$), and the literal benchmark ($\phi_i^{\rm lit} = 10^{-46.1}\,M_P$).**
2. **Exact Phase-Space Sensitivity & AdS Crunch Edge:** In the linear regime $|\phi| \ll v_\phi$, the hilltop is a repeller (not an attractor), and any nonzero initial velocity $\dot\phi_i$ at $z_i \gg 10^2$ maps onto the single growing-mode combination $\phi_{\rm eff} = \phi_i + \frac{2}{3(1-w_b)}\dot\phi_i/H_i$ ($= \phi_i + \dot\phi_i/H_i$ in RD, $\phi_i + \frac{2}{3}\dot\phi_i/H_i$ in MD), so nonzero $\dot\phi_i$ cannot evade tuning without canceling $\phi_i$ to $\mathcal{O}(10^{-20})$ (actual) / $\mathcal{O}(10^{-46})$ (literal). Kinetic domination at BBN is barred by $\Omega_{\rm kin}(t_i) \le \frac{1}{6}(\phi_{\rm req}/M_P)^2 = 2.75\times 10^{-42}$ (actual) or $1.05\times 10^{-93}$ (literal). For a representative AdS-minimum point in the 68% contour ($V_0=2.40$, $-m^2/H_0^2=2000$, $v_\phi=0.20\,M_P$, $\Omega_m=0.340$, $V(v_\phi) = -17.51\,H_0^2 M_P^2$), increasing $\phi_i$ by only $0.814\,\mathrm{dex}$ ($6.5\times$) above the $E^2(0)=1$ root triggers a big crunch ($H=0$) before $z=0$.
3. **Quantitative No-Go Bounds on Tested Early-Universe Mechanisms:**
   - **Stochastic inflation equilibrium (minimal coupling, $\xi=0$, $N_{\rm inf} \gtrsim N_{\rm eq}$):** Quartic-dominated width is $\sigma_{\rm eq} = 1.274\times 10^{28}\,H_{\rm inf}$ ($\lambda = 6.593\times 10^{-115}$). Optimizing over *all* $H_{\rm inf} > 0$ (peaking at $\alpha \simeq 0.236$, $H_{\rm opt} = 6.202\,\mathrm{meV}$), the global maximum equilibrium survival probability is $P_{\rm eq}(|\phi| \le \phi_{\rm req}) \le 5.35\times 10^{-20}$ ($\log_{10} P_{\rm eq} = -19.272$, actual BF) and $\le 1.05\times 10^{-45}$ ($\log_{10} P_{\rm eq} = -44.980$, literal).
   - **Finite-$N_{\min}$ minimal inflationary diffusion:** Requiring $\frac{H_{\rm inf}}{2\pi}\sqrt{N_{\min}(H_{\rm inf})} \le \phi_{\rm req}$ yields $H_{\rm inf} \le 9.45\times 10^{-3}\,\mathrm{GeV}$ ($1.26\times 10^{21}\,H_{\rm BBN}$) for the actual BF, $H_{\rm inf} \le 1.92\times 10^{13}\,\mathrm{GeV}$ ($0.41\,H_{\rm BK18}$) at the shallow 95% CI edge $-m^2/H_0^2 = 251$, and **$H_{\rm inf} \le 3.23\times 10^{-28}\,\mathrm{GeV} = 4.31\times 10^{-5}\,H_{\rm BBN}$ for the literal $10^{-46.1}\,M_P$ benchmark** — strictly excluded by BBN ($T_{\rm RH} > 4.1\,\mathrm{MeV}$, de Salas et al. 2015) by $2.3\times 10^4\times$.
   - **Late-time ISW bound (single-scale fluctuation seeding):** Exact linearized Newtonian-gauge Einstein + Klein–Gordon + CDM perturbation integration gives $(\Delta T/T)_{\rm ISW} = +1.154\times 10^{-3}$ at $k = a_0 H_0$ and $+2.583\times 10^{-4}$ at $k = 3\,a_0 H_0$ for $\delta\phi_i/\phi_i = 1$ (exponentially damped only for $k/(a_0 H_0) \gtrsim 7$). Low-$\ell$ CMB anisotropies ($\sim 3\times 10^{-5}$) therefore require $|\delta\phi_i(k\lesssim 3 a_0 H_0)/\phi_i| \lesssim 0.026$, barring minimal inflationary fluctuations $\delta\phi \sim H_{\rm inf}/(2\pi) \sim \phi_i$ from peacefully seeding the homogeneous displacement even at the shallow edge $-m^2/H_0^2 = 251$.
   - **Non-minimal coupling $\frac{1}{2}\xi R \phi^2$:** Classical RD+MD damping alone gives only $1.4\times 10^1$ ($\xi=3/16$) to $2.0\times 10^4$ ($\xi=300$, nearly locked at $\xi_{\rm lock}^{\Lambda\rm CDM} = 323.5$!). Unscreened late-time Solar-System bounds restrict $\xi < 0.0132$ (LLR 95% CL signed lower limit at BF using leading $1/F$, $\dot\phi_0 < 0$; $0.0371$ if $\dot\phi_0 > 0$; including Cavendish $(1+\alpha_0^2)$ tightens these to $0.0130 / 0.0359$) and $\xi < 0.0854$ (Cassini one-sided 95% CL at BF; $0.0322$ at posterior median $\phi_0 = 0.09\,M_P$) — strictly below the heavy-damping threshold $\xi = 3/16 = 0.1875$ where inflationary damping $e^{-3 N_*/2}$ operates. Moreover, any $\xi$ tuned to pull $H_{\rm inf}=10^{13}\,\mathrm{GeV}$ fluctuations down to $\phi_i^{\rm (bf)}$ ($\xi_{\rm match} = 0.1108$, or $0.1074$ including RD+MD damping; already violating Cassini and LLR) produces a blue spectrum ($3/2 - \nu = 0.541$) enhancing $k = 3\,a_0 H_0$ fluctuations by $1.81\times$ and $k_\mu = 54.3\,a_0 H_0$ by $8.68\times$ (and $\xi = 0.736$ for the literal $10^{-46.1}\,M_P$ gives $5.2\times$ and $400\times$!), driving $\mathcal{O}(1)$ inhomogeneities and domain walls ($\Omega_{\rm DW} = 0.0258$ at BF, up to $17.1$ at $v_\phi = M_P$).
   - **Thermal trapping $\frac{1}{2}c_T T^2 \phi^2$:** A UV-cutoff-independent 1-loop quartic stability bound $|\Delta\lambda| \le \lambda$ (with $\ln(\Lambda_{\rm UV}/m_\chi) \ge 1$) caps portal couplings at $g \le (16\pi^2\lambda)^{1/4} = 1.010\times 10^{-28}$ (scalar portal; $7.14\times 10^{-29}$ fermion Yukawa; $7.68\times 10^{-29}$ gauge). Exact RD+MD ODE integration at $g = g_{\max}$ yields $z_{\rm tr} = 10.23$ and an oscillation envelope damping of only $0.0865$ ($11.6\times$ reduction), failing by $\sim 10^{19}$ (actual) / $10^{45}$ (literal). Higher-dimension $m_T^2 = \kappa^2 H_{\rm RD}^2 \propto T^4/M^2$ damps only as $a^{-1/2}$ in RD independently of $\kappa$ (verified numerically) and requires $M \lesssim M_P$, causing extreme radiative mass tuning and $\Delta\alpha/\alpha$ violations if SM-coupled. Boltzmann-suppressed dark-sector transitions at $z_{\rm tr}\sim 0.1$ with $g \sim 10^{-2}\text{--}1$ suffer $\Delta m^2_{\rm 1-loop}/\mu^2 \sim 10^{51}\text{--}10^{55}$ and Kibble–Zurek domain walls ($\Omega_{\rm DW} \ge 0.026$) unless biased by $\epsilon/\mu^2 \gtrsim 3.38\times 10^{-4}\,M_P \gg \phi_i^{\rm (bf)}$.

**Bottom line:** Within the tested canonical, single-field minimal model and standard early-Universe preparation mechanisms (stochastic equilibrium, non-minimal $\xi R \phi^2/2$ trapping, radiatively stable $c_T T^2\phi^2/2$ thermal trapping, and symmetric $\mathbb{Z}_2$ trapping), **no mechanism naturally prepares the fitted best-fit displacement $\phi_i^{\rm (bf)} = 4.06\times 10^{-21}\,M_P$ (nor the literal $10^{-46.1}\,M_P$ benchmark) without severe fine-tuning, radiative instability, Solar-System GR violation, BBN violation (for $10^{-46.1}\,M_P$), or $\mathcal{O}(1)$ low-$\ell$ ISW/domain-wall inhomogeneities.** We explicitly enumerate the narrow surviving caveats/extensions (low-scale non-equilibrium inflation preserving a pre-set $\phi_{\rm pre}$, shallow-curvature edge $-m^2/H_0^2 \simeq 251$, or modified two-field/triggered late-time phase transitions) in Section 7.

---

## 1. Prior Literature Check (through December 2026)

We inspected:
- **Gialamas, Hütsi, Raidal, Urrutia, Vasar & Veermäe (2025)**, *Phys. Rev. D* **112**, 063551 (arXiv:2506.21542; DOI `10.1103/kdqc-y37v`) — full LaTeX source (`main.tex`) and vector figures (`corner_Higgs.pdf`, `corner_Higgs_small.pdf`, `panel_plot.pdf`, `Higgs_potential.pdf`, `V_today_V_vaccum2.pdf`).
- **Gialamas (2026)**, *Evolving dark energy after DESI: Nearby supernovae and an AdS future* (arXiv:2611.40843; Nov 2026 HEP2026 proceedings) — full LaTeX source (`main_Gialamas_HEP2026.tex`). Repeats $\log_{10}(\phi_i/M_{\rm Pl}) \simeq -46.1$ and states *"whose origin remains unexplained."*
- **Li, Du, Wang, Li, Zhang & Zhang (2026)**, *Res. Astron. Astrophys.* **26**, 084002 (arXiv:2606.21826) — review; cites 2506.21542 as ref. [120] without analyzing initial-condition preparation.
- **109 INSPIRE citations to `2506.21542`** (up to 23 Dec 2026) and targeted INSPIRE/web searches for hilltop quintessence initial conditions, stochastic inflation, thermal trapping, and Hubble-induced mass. Closest related works:
  - **Pookkillath, Shiu & Tsujikawa (2026)**, arXiv:2611.17725 (Nov 2026): Bayesian constraints on canonical axion quintessence with negative $\Lambda$; imposes a single-e-fold prior cut $\pi - \theta_i \ge H_{\rm inf}/(2\pi f)$ at $H_{\rm inf} = 10^{13}\,\mathrm{GeV}$ (Eq. 4.7), without analyzing Higgs-like $\lambda>0$ potentials, Fokker–Planck equilibrium, thermal/$\xi R$ trapping, or the `ln`/`log10` discrepancy.
  - **Adam, Hertzberg, Jiménez-Aguilar & Khan (2026)**, *JCAP* **04**, 052 (arXiv:2509.13302): compares minimal/non-minimal quintessence potentials (incl. double wells) to DESI 2025 and notes fifth-force/$\dot G/G$ tuning for non-minimal couplings; does not analyze early-Universe preparation of $\phi_i$.
  - **Yoshioka, Ichiki, Tada & Terada (2026)**, arXiv:2602.14389: lattice study of late-time tachyonic resonance and GW production when quintessence oscillates abruptly; complementary to our early-Universe preparation study.
  - Foundational theory references opened via INSPIRE/arXiv: **Dutta & Scherrer (2008)**, *Phys. Rev. D* **78**, 123525 (arXiv:0809.4441); **Starobinsky & Yokoyama (1994)**, *Phys. Rev. D* **50**, 6357 (arXiv:astro-ph/9407016); **Kaloper & Sorbo (2006)**, *JCAP* **04**, 007 (arXiv:astro-ph/0511543); **Takahashi & Yin (2019)**, arXiv:1908.06071.
  - Observational bound references verified: **Bertotti, Iess & Tortora (2003)**, *Nature* **425**, 374 (Cassini $\gamma_{\rm PPN} - 1 = (2.1 \pm 2.3)\times 10^{-5}$); **Hofmann & Müller (2018)**, *Class. Quant. Grav.* **35**, 035015 (LLR $\dot G/G = (7.1 \pm 7.6)\times 10^{-14}\,\mathrm{yr}^{-1}$); **de Salas et al. (2015)**, *Phys. Rev. D* **92**, 123534 (arXiv:1511.00672, BBN $T_{\rm RH} > 4.1\,\mathrm{MeV}$ at 95% CL); **BICEP/Keck Collaboration (2021)**, *Phys. Rev. Lett.* **127**, 151301 (arXiv:2110.00483, $r_{0.05} < 0.036$ at 95% CL).

No prior paper audits the `ln`/`log10` discrepancy in `2506.21542` or derives the combined quantitative bounds on early-Universe preparation for Higgs-like quintessence.

---

## 2. Exact Background Dynamics, the `ln` vs. `log10` Audit, and Sensitivity

### 2.1 Equations and Best-Fit Physical Scales

In units where $\phi$ is measured in $M_P = 2.435363\times 10^{18}\,\mathrm{GeV}$, $t$ in $H_0^{-1}$, $V$ in $H_0^2 M_P^2$, and $m$ in $H_0$, the spatially flat FRW equations are
$$\frac{d^2\phi}{dN^2} + \left(3 + \frac{d\ln E}{dN}\right)\frac{d\phi}{dN} + \frac{V_{,\phi}}{E^2} = 0, \qquad E^2 \equiv \frac{H^2}{H_0^2} = \frac{\Omega_{\rm nr+r}(a) + V(\phi)/3}{1 - (d\phi/dN)^2/6},$$
with $N = \ln a$ and $\Omega_{\rm nr+r}(a)$ implementing Gialamas et al.'s exact Eq. (A1) neutrino fluid ($N_{\rm eff} = 3.044$, two massless + one massive neutrino $m_\nu = 0.06\,\mathrm{eV}$, $f(y) = (1+(0.3173 y)^{1.83})^{1/1.83}$, $\Omega_\gamma h^2 = 2.4728\times 10^{-5}$). For AdS trajectories where $\Omega_{\rm nr+r} + V/3 < 0$ (making $|d\phi/dN| > \sqrt{6}$ while $H>0$ remains regular), we switch to cosmic time $t$ ($da/dt = a H$, $d^2\phi/dt^2 + 3H\,d\phi/dt + V_{,\phi} = 0$), which terminates only at genuine turnaround $H = 0$.

At Gialamas et al.'s Table I best fit ($\Omega_m = 0.320$, $V_0 = 2.27$, $\mu^2 \equiv -m^2/H_0^2 = 2950$, $\log_{10}(v_\phi/M_P) = -1.41$, $h = 0.664$ from Fig. 1):

| Quantity | Value |
|---|---|
| $H_0$ | $1.4164 \times 10^{-33}\,\mathrm{eV}$ ($H_0/M_P = 5.8159 \times 10^{-61}$) |
| $\mu = \sqrt{-m^2}$ | $54.314\,H_0 = 7.6930 \times 10^{-32}\,\mathrm{eV}$ ($1.1585\times 10^{-31} h\,\mathrm{eV}$) |
| $v_\phi$ | $0.038905\,M_P = 9.4747 \times 10^{16}\,\mathrm{GeV}$ |
| $\lambda = \mu^2/v_\phi^2$ | $6.5927 \times 10^{-115}$ |
| $V_0^{1/4}$ | $2.2797\,\mathrm{meV}$ ($V_0 = 2.7010\times 10^{-11}\,\mathrm{eV}^4$) |
| Barrier height $\Delta V^{1/4} = (\mu^2 v_\phi^2/4)^{1/4}$ | $1.9090\,\mathrm{meV}$ ($V(v_\phi) = 1.1537\,H_0^2 M_P^2$, paper: $1.15$) |
| Exact root $\phi_i^{\rm (bf)}$ ($E^2(0)=1$, $\dot\phi_i=0$) | **$4.0632\times 10^{-21}\,M_P = 9.895\,\mathrm{MeV}$** ($\log_{10} = -20.391131$, $\ln = -46.952314$) |
| Present-day state | $V(0) = 1.2166$ (paper: $1.21$), $K(0) = 0.8232$, $w(0) = -0.1929$ (paper: $-0.14$), $\phi(0) = 0.03398\,M_P = 0.8733\,v_\phi$, $\phi'(0) = -1.2831\,M_P$ (2 crossings of $v_\phi$) |
| High-$z$ DE ratio / $w$ extrema | $\rho_{\rm DE}(z\gg 0.1)/\rho_{\rm DE}(0) = 1.1129$; peak $w=-0.0668$ at $z=0.0383$; dip $w=-1.0000$ at $z=0.0208$ |

### 2.2 Audit of the `ln` vs. `log10` Discrepancy

Table I and the text of arXiv:2506.21542 (repeated in arXiv:2611.40843) state $\log_{10}(\phi_i^{\rm (bf)}/M_P) \simeq -46.1$ and 95% CI $[-51.5, -13.3]$. Three independent checks establish that these numbers are natural logarithms $\ln(\phi_i/M_P)$ mislabeled as $\log_{10}$:
1. **Direct ODE test:** Setting $\log_{10}(\phi_i/M_P) = -46.1$ at Table I's best-fit parameters yields $w(0) = -1.00000000$, $V(0) = 2.270000$, $E^2(0) = 1.076749$, $\phi(0)/v_\phi = 1.502\times 10^{-25}$, and $0$ crossings — completely frozen $\Lambda$CDM. By contrast, $\ln(\phi_i/M_P) = -46.952314$ ($\log_{10} = -20.391131$) matches Fig. 1 (`panel_plot.pdf`) and Table I ($V(0)=1.21$, $V(v_\phi)=1.15$, two crossings; small $w(0)$ offset $-0.193$ vs $-0.14$ arises from 3-sig-fig rounding of Table I parameters, e.g. $V_0 = 2.265$ gives $w(0)=-0.162, V(0)=1.186$).
2. **Vector extraction of Fig. 7 (`corner_Higgs.pdf`, `extract_fig7_audit.py` -> `fig7_audit.json`):** The axis ticks `[-20, -15, -10, -5]` fit linearly with max residual $7.2\times 10^{-4}\,\mathrm{dex}$. The plotted 1D posterior of $\log_{10}(\phi_i/M_{\rm p})$ has full nonzero support $[-21.78, -1.11]$, peak $-18.44$, median $-14.87$, equal-tail 95% CI $[-19.75, -4.33]$, and 95% HPD $[-20.26, -5.46]$. Multiplying by $\ln 10 = 2.302585$ gives 95% HPD $[-46.64, -12.57]$, matching the text's $[-51.5, -13.3]$ (note $-51.5/\ln 10 = -22.37$, $-46.1/\ln 10 = -20.02$, $-13.3/\ln 10 = -5.78$; the slight shift between $-46.64$ and $-51.5$ is consistent with GetDist KDE smoothing vs. unsmoothed chain quantiles and the corner edge $V_0=2.19, \Omega_m=0.311, \mu^2=3000$ where $\ln(\phi_i/M_P) \simeq -51.3$).
3. **Curvature needed for literal $10^{-46.1}\,M_P$:** Solving the exact cosmic-time ODE at $V_0=2.27$, $\Omega_m=0.320$, $v_\phi=0.0389\,M_P$ gives $-m^2/H_0^2 = 13612.5$ ($\mu/H_0 = 116.7$, $E^2(0)=0.9999997$, $w_0=+3.82$, AdS minimum $V(v_\phi) = -2.88\,H_0^2 M_P^2$ — $4.5\times$ beyond Gialamas et al.'s prior upper bound of $3000$).

*(Minor additional reporting typos noted in Table I of arXiv:2506.21542 for completeness: DSC $\Omega_m$ 95% CI `[64.0, 67.1]` is actually $H_0$, and `log10(v_phi/M_P)` lists `-1.11 <` while text writes $v_\phi \ge 0.08\,M_P$, consistent with $10^{-1.11}=0.0776$.)*

![Figure 1: Exact background evolution vs literal text value](figures/fig1_background_and_audit.png)

### 2.3 Required $\phi_i$ Across the 95% Credible Region & 2D $(\phi_i, \dot\phi_i)$ Sensitivity

Fixing $V_0 = 2.27$, $\Omega_m = 0.320$ ($\sim 11\%$ DE drop), exact ODE shooting across Gialamas et al.'s 95% CI ($-m^2/H_0^2 \in [251, 3000]$, $\log_{10}(v_\phi/M_P) \ge -1.11$) gives:

| $-m^2/H_0^2$ | $\log_{10}(v_\phi/M_P)$ | $V(v_\phi)$ | $\ln G_{\rm lin}$ | $\log_{10}(\phi_i^{\rm req}/M_P)$ | $\ln(\phi_i^{\rm req}/M_P)$ | $w(0)$ |
|---:|---:|---:|---:|---:|---:|---:|
| 251 | $-1.11$ | $+1.89$ | 11.182 | **$-5.010$** | $-11.535$ | $-0.900$ |
| 251 | $0.00$ | $-60.48$ | 11.182 | $-5.856$ | $-13.485$ | $+0.041$ |
| 500 | $-1.11$ | $+1.52$ | 16.894 | $-8.168$ | $-18.809$ | $-0.794$ |
| 1000 | $-1.11$ | $+0.76$ | 25.164 | $-11.986$ | $-27.599$ | $+0.249$ |
| 2000 | $-1.11$ | $-0.74$ | 37.009 | $-17.250$ | $-39.720$ | $+1.326$ |
| **2950 (BF)** | **$-1.41$** | **$+1.15$** | **45.745** | **$-20.391$** | **$-46.952$** | **$-0.193$** |
| 3000 | $-1.41$ | $+1.13$ | 46.163 | $-20.582$ | $-47.392$ | $-0.164$ |
| 3000 | $-1.11$ | $-2.25$ | 46.163 | $-21.320$ | $-49.090$ | $+1.782$ |
| 3000 | $+1.00$ | $-7.50\times 10^4$ | 46.163 | $-21.398$ | $-49.271$ | $+1.768$ |

The WKB approximation yields $\ln G_{\rm WKB} = 46.117$ at BF (within $0.37$ of exact Riccati $\ln G_{\rm lin} = 45.745$). Dependence on initial redshift $z_{\rm start}$ (at $\dot\phi_i = 0$) converges identically for $z_{\rm start} \ge 10^4$: $\log_{10}(\phi_i/M_P) = -20.0705$ ($z_{\rm start}=10$), $-20.3852$ ($50$), $-20.3903$ ($100$), $-20.3911303$ ($10^3$), $-20.391130965$ ($10^4, 10^6, 10^8, 10^{12}$).

**Exact 2D $(\phi_i, \dot\phi_i)$ projection:** For $|\phi| \ll v_\phi$ and constant background equation of state $w_b < 1$, integrating $\ddot\phi + 3H\dot\phi = 0$ with $H = \frac{2}{3(1+w_b)t}$ gives the exact decaying-mode projection onto the growing mode:
$$\phi_{\rm eff} = c_\phi \phi_i + c_v \frac{\dot\phi_i}{H_i}, \qquad \frac{c_v}{c_\phi} \xrightarrow{\mu \ll H_i} \frac{2}{3(1 - w_b)} = \begin{cases} 1 & \text{RD } (w_b = 1/3), \\ 2/3 & \text{MD } (w_b = 0), \\ 1/3 & \text{dS } (w_b = -1). \end{cases}$$
Numerical Green's-function verification matches exactly: $c_v/c_\phi = 0.0319$ ($z_i=1$), $0.2424$ ($10$), $0.6305$ ($100$, analytic $0.6729$), $0.8258$ ($10^4$, analytic $0.8883$), $0.999837$ ($10^8$, analytic $0.999983$), $0.99999997$ ($10^{12}$). Setting $\dot\phi_i = 10 H_i \phi_i^{\rm (bf)}$ and $\phi_i = \phi_i^{\rm (bf)} - \dot\phi_i/H_i$ at $z_i = 10^8$ reproduces $E^2(0) = 1.000054$ and $w(0) = -0.1918$ (vs. $-0.1929$). Hence nonzero velocity cannot relax fine-tuning without canceling $\phi_i$ to 1 part in $10^{20}$ ($10^{46}$ for literal), and requires initial kinetic energy fraction
$$\Omega_{\rm kin}(t_i) = \frac{\dot\phi_i^2/2}{3 H_i^2 M_P^2} \le \frac{1}{6}\left(\frac{\phi_{\rm req}}{M_P}\right)^2 = 2.75\times 10^{-42}\text{ (actual BF)},\qquad 1.05\times 10^{-93}\text{ (literal)}.$$
*(In a kination era $w_b=1$, $\dot\phi \propto a^{-3} \propto t^{-1}$ yields logarithmic amplification $\phi_{\rm eff} = \phi_i + \frac{\dot\phi_i}{3H_i}\ln(t_{\rm end}/t_i)$, tightening the velocity bound further.)*

**Local sensitivity & AdS crunch window:** At the best fit, $\partial\ln\rho_{\rm DE}(0)/\partial\ln\phi_i = -0.04858$, $\partial w_0/\partial\ln\phi_i = -0.6459$, $\partial E^2(0)/\partial\ln\phi_i = -0.03303$. Varying $\Delta\log_{10}(\phi_i/\phi_i^{\rm (bf)}) \in [-0.5, +0.5]$ sweeps $w_0$ across $[-0.955, -0.121]$ and $E^2(0)$ across $[0.9824, 1.0238]$. In the 93.8% AdS-minimum posterior region, represented by $(\Omega_m=0.340, V_0=2.40, -m^2/H_0^2=2000, \log_{10}(v_\phi/M_P)=-0.70, h=0.650, V(v_\phi)=-17.51\,H_0^2 M_P^2)$, cosmic-time shooting gives $\log_{10}(\phi_i/M_P) = -16.6622$ ($w_0 = +4.503$, $V(0) = -3.468$), and **genuine turnaround $H=0$ occurs before $z=0$ for $\log_{10}(\phi_i/M_P) > -15.8482$** — a sharp upper margin of only **$0.814\,\mathrm{dex}$ ($6.5\times$)**.

![Figure 2: Required displacement vs curvature and best-fit sensitivity](figures/fig2_curvature_and_sensitivity.png)

---

## 3. Stochastic Inflation & Fokker–Planck Analysis

During de Sitter inflation ($H = H_{\rm inf}$), coarse-grained IR modes obey the overdamped Fokker–Planck equation ($N = H_{\rm inf} t$):
$$\frac{\partial P(\phi, N)}{\partial N} = \frac{\partial}{\partial\phi}\!\left[\frac{V_{\rm eff}'(\phi)}{3 H_{\rm inf}^2} P\right] + \frac{H_{\rm inf}^2}{8\pi^2}\frac{\partial^2 P}{\partial\phi^2}, \qquad P_{\rm eq}(\phi) = \mathcal{N}^{-1}\exp\!\left[-\frac{8\pi^2 V_{\rm eff}(\phi)}{3 H_{\rm inf}^4}\right].$$

### 3.1 Exact Equilibrium Survival Probability ($\xi = 0$)

Rescaling $u = \phi/v_\phi$ gives $8\pi^2[V(\phi) - V(v_\phi)]/(3 H_{\rm inf}^4) = \alpha (u^2 - 1)^2$ with $\alpha \equiv \frac{2\pi^2 \mu^2 v_\phi^2}{3 H_{\rm inf}^4} = \frac{8\pi^2 \Delta V}{3 H_{\rm inf}^4}$. In the quartic-dominated regime ($\alpha \ll 1$),
$$\sigma_{\rm eq} = \left[\frac{\Gamma(3/4)}{\Gamma(1/4)}\sqrt{\frac{3}{2\pi^2}}\right]^{1/2} \lambda^{-1/4} H_{\rm inf} = 0.36299\,\lambda^{-1/4} H_{\rm inf} = 1.2739\times 10^{28}\,H_{\rm inf}.$$
At $\alpha \gg 1$ ($H_{\rm inf} \ll \Delta V^{1/4} = 1.909\,\mathrm{meV}$), $P_{\rm eq}$ concentrates at $\pm v_\phi$ and hilltop survival is suppressed as $e^{-\alpha}$. Thus $P_{\rm eq}(|\phi| \le \phi_{\rm req})$ attains a unique global maximum near $\alpha_{\rm opt} \simeq 1/4$ (exact optimization gives $\alpha_{\rm opt} = 0.2363$, $H_{\rm opt} = 6.202\,\mathrm{meV}$; analytic $\alpha^{1/4}e^{-\alpha}$ peak gives $6.116\,\mathrm{meV}$):

| $H_{\rm inf}$ [GeV] | $\alpha$ | $\sigma_{\rm eq}/M_P$ | $\log_{10} P_{\rm eq}$ (Actual BF) | $\log_{10} P_{\rm eq}$ (Literal $10^{-46.1}M_P$) |
|---:|---:|---:|---:|---:|
| $7.49\times 10^{-24}$ ($H_{\rm BBN}$) | $1.11\times 10^{47}$ | $0.0389$ | $-4.81\times 10^{46}$ | $-4.81\times 10^{46}$ |
| $1.0\times 10^{-12}$ ($1\,\mathrm{meV}$) | $349.6$ | $0.0389$ | $-169.47$ | $-195.18$ |
| $3.0\times 10^{-12}$ ($3\,\mathrm{meV}$) | $4.32$ | $0.0374$ | $-20.51$ | $-46.22$ |
| **$6.202\times 10^{-12}$ ($H_{\rm opt}$)** | **$0.236$** | **$0.0400$** | **$-19.272$ (global max)** | **$-44.980$ (global max)** |
| $1.0\times 10^{-11}$ ($10\,\mathrm{meV}$) | $0.0350$ | $0.0565$ | $-19.36$ | $-45.07$ |
| $1.0\times 10^{-9}$ ($1\,\mathrm{eV}$) | $3.50\times 10^{-10}$ | $5.23$ | $-21.30$ | $-47.01$ |
| $1.0$ | $3.50\times 10^{-46}$ | $5.23\times 10^9$ | $-30.30$ | $-56.01$ |
| $1.0\times 10^{13}$ | $3.50\times 10^{-98}$ | $5.23\times 10^{22}$ | $-43.30$ | $-69.01$ |

For *any* $H_{\rm inf} > 0$, stochastic equilibrium gives $P_{\rm eq}(|\phi|\le \phi_{\rm req}) \le 0.512\,(\phi_{\rm req}/v_\phi) = 5.35\times 10^{-20}$ (actual BF) and $1.05\times 10^{-45}$ (literal). Reaching equilibrium requires $N_{\rm eq} \sim (2\pi v_\phi/H_{\rm inf})^2 \simeq 3.54\times 10^9$ ($H_{\rm inf}=10^{13}\,\mathrm{GeV}$) or $9.21\times 10^{57}$ ($H_{\rm opt}$).

### 3.2 Finite-$N_{\min}$ Diffusion Bound vs. BBN and BICEP/Keck

Starting even from $\phi(0) = 0$ exactly, the exact finite-time Ornstein–Uhlenbeck variance is $\sigma^2(N) = \frac{3 H_{\rm inf}^4}{8\pi^2 \mu^2}(e^{2\mu^2 N/(3 H_{\rm inf}^2)} - 1) \xrightarrow{\mu \ll H_{\rm inf}} \frac{H_{\rm inf}^2}{4\pi^2} N$. Requiring $\sigma(N_{\min}(H_{\rm inf})) \le \phi_{\rm req}$ (with instant reheating $N_{\min} = \ln[(g_{s0}/g_{*s})^{1/3}(T_0/T_{\rm RH})(H_{\rm inf}/H_0)]$, $g_* = 10.75$ for $H_{\rm inf} \le 10^{-11}\,\mathrm{GeV}$ and $106.75$ above):

| Benchmark | $\phi_{\rm req}/M_P$ | $H_{\rm inf}^{\max}$ [GeV] | $N_{\min}$ | $T_{\rm RH}^{\max}$ [GeV] | $H_{\rm inf}^{\max}/H_{\rm BBN}$ | $H_{\rm inf}^{\max}/H_{\rm BK18}$ |
|---|---:|---:|---:|---:|---:|---:|
| Literal text | $10^{-46.1}$ | **$3.23\times 10^{-28}$** | 14.17 | $2.69\times 10^{-5}$ | **$4.31\times 10^{-5}$ (excluded)** | $6.87\times 10^{-42}$ |
| Actual BF ($\mu^2=2950$) | $4.06\times 10^{-21}$ | $9.45\times 10^{-3}$ | 43.29 | $8.20\times 10^7$ | $1.26\times 10^{21}$ | $2.01\times 10^{-16}$ |
| 95% CI shallow ($\mu^2=251$) | $9.78\times 10^{-6}$ | $1.92\times 10^{13}$ | 60.92 | $3.69\times 10^{15}$ | $2.56\times 10^{36}$ | $0.408$ |

Here $H_{\rm BBN} = 7.494\times 10^{-24}\,\mathrm{GeV}$ ($T_{\rm RH} = 4.1\,\mathrm{MeV}$, $g_* = 10.75$, de Salas et al. 2015) and $H_{\rm BK18} = 4.704\times 10^{13}\,\mathrm{GeV}$ ($r_{0.05} < 0.036$, $A_s = 2.1\times 10^{-9}$). *(Using $g_* = 3.36, g_{*s} = 3.91$ below $e^+e^-$ annihilation shifts the literal bound negligibly from $3.229\times 10^{-28}$ to $3.224\times 10^{-28}\,\mathrm{GeV}$, $4.30\times 10^{-5}\,H_{\rm BBN}$.)* **Thus minimal pre-BBN inflation strictly excludes the literal $10^{-46.1}\,M_P$ benchmark by $2.3\times 10^4\times$ in $H_{\rm inf}$ (even ignoring $\sqrt{N_{\min}}$, $2\pi\phi_{\rm req}^{\rm lit} = 1.22\times 10^{-27}\,\mathrm{GeV}$ still fails $H_{\rm BBN}$ by $6.2\times 10^3\times$).**

![Figure 3: Fokker-Planck equilibrium survival probability and diffusion bounds](figures/fig3_stochastic_and_bbn.png)

---

## 4. Non-Minimal Coupling ($\frac{1}{2}\xi R \phi^2$) & Hubble-Induced Trapping

Adding $-\frac{1}{2}\xi R \phi^2$ to the Einstein–Hilbert action gives $m_{\rm eff}^2 = -\mu^2 + \xi R = -\mu^2 + 3\xi(1-3w_b)H^2$. In pure RD ($w_b = 1/3$), $R = 0$ at tree level (only the SM trace anomaly gives $1-3w_r \sim 3\times 10^{-3}$); in MD ($w_b = 0$), $R = 3H^2$ damps $\phi \propto a^{-3/4}$ (for $\xi > 3/16$); in inflation ($w_b = -1$), $R = 12 H_{\rm inf}^2$ yields mode index $\nu = \sqrt{9/4 - 12\xi}$ (light, $\xi < 3/16$) or $\tilde\nu = \sqrt{12\xi - 9/4}$ (heavy, $\xi > 3/16$).

In the heavy limit ($\tilde\nu \gg 1$), the exact Bunch–Davies spectrum $\mathcal{P}_\phi(k) = \frac{H^2}{8\pi} x^3 e^{-\pi\tilde\nu} |H_{i\tilde\nu}^{(1)}(x)|^2 \to \frac{H^2}{4\pi^2\tilde\nu} x^3$ integrates up to $k_0 = e^{-N_*} a_{\rm end} H_{\rm inf}$ to give
$$\sigma_{\rm end}(H_0^{-1}) = \frac{H_{\rm inf}}{2\pi}\frac{e^{-3 N_*/2}}{\sqrt{3\tilde\nu}} \quad (\text{heavy}), \qquad \sigma_{\rm end}(H_0^{-1}) = \frac{H_{\rm inf}}{2\pi}\sqrt{\frac{3}{2c}}\,e^{-(3/2 - \nu)N_*} \quad (\text{light, } c = 12\xi).$$
Unscreened Solar-System constraints on the Einstein-frame coupling $\alpha_0 = \frac{-\xi\phi_0/M_P}{\sqrt{1 - \xi\phi_0^2/M_P^2 + 6\xi^2\phi_0^2/M_P^2}}$ give:
- **Cassini** ($\gamma_{\rm PPN} - 1 = -\frac{2\alpha_0^2}{1+\alpha_0^2} \ge -1.683\times 10^{-5}$ one-sided 95% CL, Bertotti et al. 2003): **$\xi < 0.0854$** at BF ($\phi_0 = 0.0340\,M_P$; $0.0998$ symmetric $|\gamma-1| < 2.3\times 10^{-5}$), and **$\xi < 0.0322$** at posterior median $\phi_0 = 0.09\,M_P$.
- **LLR** ($\dot G/G = 2\xi\phi_0\dot\phi_0/(M_P^2 - \xi\phi_0^2) \in [-7.80, +22.0]\times 10^{-14}\,\mathrm{yr}^{-1}$ 95% CL, Hofmann & Müller 2018): at BF ($\phi'_0 = -1.283\,M_P < 0$, $H_0 = 6.791\times 10^{-11}\,\mathrm{yr}^{-1}$), **$\xi < 0.0132$** (or $0.0371$ if $\dot\phi_0 > 0$). Including the full Cavendish factor $G_{\rm eff} = G(1+\alpha_0^2)/F$ tightens these slightly to **$\xi < 0.0130$** (and $0.0359$ if $\dot\phi_0 > 0$).
- **Late-time lock-in:** $\xi R_0 = \mu^2$ locks $\phi$ permanently at $0$ for $\xi \ge \xi_{\rm lock}^{\Lambda\rm CDM} = 323.5$ ($R_0 = 9.12 H_0^2$; or $705.7$ using instantaneous BF $R_0 = 4.18 H_0^2$).

| $\xi$ | Regime | Tilt $3/2-\nu$ | RD+MD damp ($w_r=0$ / $3\times 10^{-3}$) | $\sigma_{\rm end}/M_P$ ($H_{\rm inf}=10^{13}$ GeV) | BD ratio $k=3 / k_\mu$ | $\gamma_{\rm PPN}-1$ (BF) | $\dot G/(G H_0)$ (BF) |
|---:|---|---:|---:|---:|---:|---:|---:|
| 0.00 | massless | 0.000 | $1.00$ / $1.00$ | $5.09\times 10^{-6}$ | $1.00$ / $1.00$ | $0$ | $0$ |
| 0.01 | light | 0.041 | $0.898$ / $0.897$ | $1.98\times 10^{-7}$ | $1.05$ / $1.18$ | $-2.31\times 10^{-7}$ | $-8.72\times 10^{-4}$ |
| 0.05 | light | 0.215 | $0.570$ / $0.569$ | $2.21\times 10^{-12}$ | $1.27$ / $2.37$ | $-5.77\times 10^{-6}$ | $-4.36\times 10^{-3}$ |
| 0.118 | light | 0.587 | $0.235$ / $0.234$ | $2.44\times 10^{-22}$ | $1.91$ / $10.42$ | $-3.22\times 10^{-5}$ | $-1.03\times 10^{-2}$ |
| 0.1875 | heavy | 1.500 | $0.0724$ / $0.0720$ | $1.80\times 10^{-46}$ | $4.60$ / $235.2$ | $-8.12\times 10^{-5}$ | $-1.64\times 10^{-2}$ |
| 0.50 | heavy | 1.500 | $6.16\times 10^{-3}$ / $6.06\times 10^{-3}$ | $9.14\times 10^{-47}$ | $5.22$ / $401.3$ | $-5.76\times 10^{-4}$ | $-4.36\times 10^{-2}$ |
| 1.00 | heavy | 1.500 | $3.34\times 10^{-3}$ / $3.23\times 10^{-3}$ | $7.20\times 10^{-47}$ | $5.20$ / $400.3$ | $-2.29\times 10^{-3}$ | $-8.73\times 10^{-2}$ |
| 10.0 | heavy | 1.500 | $5.92\times 10^{-4}$ / $4.16\times 10^{-4}$ | $3.86\times 10^{-47}$ | $5.20$ / $400.3$ | $-0.129$ | $-0.882$ |
| 100.0 | heavy | 1.500 | $1.09\times 10^{-4}$ / $2.27\times 10^{-5}$ | $2.16\times 10^{-47}$ | $5.20$ / $400.3$ | $-0.283$ | $-9.86$ |
| 300.0 | heavy | 1.500 | $4.89\times 10^{-5}$ / $1.79\times 10^{-5}$ | $1.64\times 10^{-47}$ | $5.20$ / $400.3$ | $-0.286$ | $-40.0$ |

*(For $H_{\rm inf} = 10^{13}\,\mathrm{GeV}$, $N_* = 60.59$.)* Matching $\sigma_{\rm end}(H_0^{-1}) = \phi_i^{\rm (bf)}$ requires $\xi_{\rm match} = 0.1108$ (or $0.1074$ when the $\sim 0.25$ RD+MD damping factor is included; both violate LLR and Cassini), producing blue tilt $3/2-\nu = 0.541$ and exact BD ratios $1.81\times$ at $k=3\,a_0 H_0$ and $8.68\times$ at $k_\mu$. Matching the literal $10^{-46.1}\,M_P$ benchmark at $H_{\rm inf}=10^{13}\,\mathrm{GeV}$ requires $\xi = 0.736$ (violating Cassini by $\sim 74\times$ in $\gamma_{\rm PPN}-1$ and LLR by $\sim 56\times$, and yielding BD ratio $5.2\times$ at $k=3\,a_0 H_0$ and $400\times$ at $k_\mu$). Note that even replacing $\xi R \phi^2/2$ by an inflation-only Hubble mass $c H_{\rm inf}^2 \phi^2/2$ (avoiding late-time GR bounds) leaves the exact same blue-tilt ratio $5.2\times$ ($k=3\,a_0 H_0$) / $400\times$ ($k_\mu$) and domain-wall/ISW failure.

---

## 5. Thermal Trapping & Cutoff-Independent Radiative Stability

### 5.1 Self-Interactions and Portal-Coupling Radiative Bounds

For the bare best-fit potential ($\lambda = 6.593\times 10^{-115}$, $v_\phi = 0.0389\,M_P$):
- **Self-loops:** $|\Delta\lambda_{\rm self}/\lambda| \simeq \frac{9\lambda}{8\pi^2}\ln(M_P/\mu) = 1.01\times 10^{-113}$ (technically natural); $\Delta m^2_{\rm self}/|m^2| = \frac{3\lambda M_P^2}{16\pi^2 \mu^2} = \frac{3}{16\pi^2}(M_P/v_\phi)^2 = 12.55$ at $\Lambda_{\rm UV} = M_P$ (and $<1$ for $v_\phi \gtrsim 0.14\,M_P$). However, Planck-suppressed $\frac{c_6}{M_P^2}\phi^6$ requires $|c_6| \le \frac{\lambda}{4 v_\phi^2} = 1.09\times 10^{-112}$.
- **Portal 1-loop mass bounds** ($|\Delta m^2| \sim g^2\Lambda_{\rm UV}^2/(16\pi^2) \le \mu^2 \implies g \le 4\pi\mu/\Lambda_{\rm UV}$): $3.97\times 10^{-58}$ ($\Lambda_{\rm UV}=M_P$), $9.67\times 10^{-53}$ ($10^{13}\,\mathrm{GeV}$), $9.67\times 10^{-43}$ ($1\,\mathrm{TeV}$), $9.67\times 10^{-37}$ ($1\,\mathrm{MeV}$), $9.67\times 10^{-31}$ ($1\,\mathrm{eV}$), $9.67\times 10^{-28}$ ($1\,\mathrm{meV}$).
- **Cutoff-independent quartic stability bound:** Any real scalar portal $\frac{1}{2}g^2\phi^2\chi^2$ ($c_T = g^2/12$), Dirac Yukawa $y\phi\bar\psi\psi$, or $U(1)$ gauge coupling generating a thermal mass induces $|\Delta\lambda| \sim \frac{g^4}{16\pi^2}\ln(\Lambda_{\rm UV}^2/m_\chi^2)$ (Coleman–Weinberg $V_{\rm CW} = \frac{M_\chi^4}{64\pi^2}\ln(M_\chi^2/\mu_R^2)$). Taking conservative $\ln(\Lambda_{\rm UV}^2/m_\chi^2) \ge 1$ gives:
  $$g \le (16\pi^2\lambda)^{1/4} = 1.010\times 10^{-28}\text{ (scalar)}, \quad y \le 7.14\times 10^{-29}\text{ (fermion)}, \quad g_A \le 7.68\times 10^{-29}\text{ (gauge)}.$$
  *(Note: setting $\ln(\Lambda_{\rm UV}/m_\chi)=1$, i.e. $\ln(\Lambda_{\rm UV}^2/m_\chi^2)=2$, tightens the scalar-portal bound slightly to $(8\pi^2\lambda)^{1/4} = 8.49\times 10^{-29}$, giving $z_{\rm tr}=12.36$ and envelope $0.245$ — even weaker damping. Any darker bath $T_d < T_\gamma$ allowed by $\Delta N_{\rm eff}$ weakens $m_T$ further by $T_d/T_\gamma$.)*

### 5.2 Exact Thermal Damping, Higher-Dimension $T^4/M^2$, and Domain Walls

Integrating $\ddot\phi + 3H\dot\phi + (c_T T(z)^2 - \mu^2)\phi = 0$ from $z = 10^{12}$ (RD) to $z = 0$ at $c_T^{\max} = g_{\max}^2/12 = 8.503\times 10^{-58}$ gives:
- Destabilization redshift $z_{\rm tr} = 10.23$, oscillation **envelope at $z_{\rm tr}$ of $0.0865$** ($11.6\times$ damping — failing by $\sim 10^{19}$ for actual BF and $\sim 10^{45}$ for literal!). Even violating quartic stability by $10^4\times$ ($10 g_{\max}$) gives $z_{\rm tr} = 0.123$ and envelope $6.26\times 10^{-4}$; at $100 g_{\max}$ ($\Delta\lambda/\lambda \sim 10^8$), $z_{\rm tr} = -0.89$ (remains trapped past today).
- At $g = g_{\max}$, $\phi$ never thermalizes with the bath ($\Gamma/H \sim g_{\max}^4 T_0/H_0 = 1.73\times 10^{-83}$); if coupled strongly enough to thermalize at $T_0$, thermal fluctuations give $T_0/(\sqrt{12}\,M_P) = 2.78\times 10^{-32}$ (too small for BF, too big for literal), while triggering a Kibble–Zurek phase transition across uncorrelated patches.
- **Higher-dimension $m_T^2 = \kappa^2 H_{\rm RD}^2 \propto T^4/M^2$:** In RD, $\phi$ damps strictly as $a^{-1/2}$ independently of $\kappa$ (verified numerically for $\kappa=10$, $z=10^8\to 10^4$: `env = 9.572e-3` vs. analytic `1.000e-2`, ratio `0.957`), while requiring $M \lesssim M_P$, inducing severe $\Delta m^2 \sim \Lambda_{\rm UV}^4/(16\pi^2 M^2)$ radiative tuning and (if SM-coupled) large $\Delta\alpha/\alpha \sim \phi^2/M^2$.
- **$\mathbb{Z}_2$ Domain Walls & Bias Bound:** Symmetric trapping/destabilization produces domain walls of tension $\sigma = \frac{2\sqrt{2}}{3}\mu v_\phi^2$ and energy fraction $\Omega_{\rm DW} = \frac{\sigma H_0}{3 H_0^2 M_P^2} = \frac{2\sqrt{2}}{9}\frac{\mu}{H_0}\left(\frac{v_\phi}{M_P}\right)^2$:

| Case | $\mu/H_0$ | $v_\phi/M_P$ | $\Omega_{\rm DW}$ | Bias $\epsilon/\mu^2$ [$M_P$] to remove walls |
|---|---:|---:|---:|---:|
| Best fit | 54.31 | 0.0389 | **0.0258** | $3.38\times 10^{-4}$ |
| 95% CI ($v=0.08, \mu^2=2950$) | 54.31 | 0.080 | 0.109 | $6.94\times 10^{-4}$ |
| 95% CI ($v=0.08, \mu^2=251$) | 15.84 | 0.080 | 0.0319 | $2.38\times 10^{-3}$ |
| 95% CI ($v=1.0, \mu^2=2950$) | 54.31 | 1.00 | **17.07** | $8.68\times 10^{-3}$ |
| Literal ($\mu^2=13612.5, v=0.039$) | 116.7 | 0.0389 | 0.0555 | $1.57\times 10^{-4}$ |

All cases exceed CMB anisotropy limits ($\Delta T/T \sim 10^{-5}$) by $\gtrsim 3$–$6$ orders of magnitude unless biased by $\epsilon/\mu^2 \ge \frac{\sqrt{2}}{3}(H_0/\mu)v_\phi \sim 10^{-4}\text{--}10^{-2}\,M_P \gg \phi_i^{\rm (bf)}$.

---

## 6. Late-Time Linear Perturbations, ISW Bound & Gravitational Waves

Solving the exact Newtonian-gauge ($\Psi = \Phi$) linearized Einstein–Klein–Gordon–CDM fluid system (using exact velocity divergence $u_m = \theta_{\rm phys}/H$) from $z=100$ to $z=0$ for unit relative perturbation $\delta\phi_i/\phi_i = 1$:

| $k/(a_0 H_0)$ | $\delta\phi(0)/\phi(0)$ | $\delta\rho_{\rm DE}(0)/\rho_{\rm DE}(0)$ | $\Phi(0)$ | $(\Delta T/T)_{\rm ISW} = \int 2\Phi'\,dN$ |
|---:|---:|---:|---:|---:|
| 0.1 | $-0.7148$ | $-0.0469$ | $+6.80\times 10^{-4}$ | $+1.359\times 10^{-3}$ |
| 0.5 | $-0.6871$ | $-0.0453$ | $+6.53\times 10^{-4}$ | $+1.306\times 10^{-3}$ |
| **1.0** | **$-0.6066$** | **$-0.0404$** | **$+5.77\times 10^{-4}$** | **$+1.154\times 10^{-3}$** |
| 2.0 | $-0.3604$ | $-0.0250$ | $+3.43\times 10^{-4}$ | $+6.860\times 10^{-4}$ |
| **3.0** | **$-0.1355$** | **$-0.0100$** | **$+1.29\times 10^{-4}$** | **$+2.583\times 10^{-4}$** |
| 5.0 | $+0.0077$ | $+0.0007$ | $-7.34\times 10^{-6}$ | $-1.468\times 10^{-5}$ |
| 7.0 | $-0.0003$ | $-2.4\times 10^{-5}$ | $+2.70\times 10^{-7}$ | $+5.409\times 10^{-7}$ |
| 10.0 | $+3.4\times 10^{-5}$ | $+5.5\times 10^{-6}$ | $-3.34\times 10^{-8}$ | $-6.674\times 10^{-8}$ |
| 30.0 | $-5.3\times 10^{-16}$ | $-7.1\times 10^{-16}$ | $+7.69\times 10^{-19}$ | $+1.537\times 10^{-18}$ |
| 54.314 ($k_\mu$) | $-5.4\times 10^{-22}$ | $-3.4\times 10^{-22}$ | $+1.05\times 10^{-25}$ | $+2.100\times 10^{-25}$ |
| 100.0 | $-8.2\times 10^{-22}$ | $+2.3\times 10^{-21}$ | $-2.42\times 10^{-25}$ | $-4.838\times 10^{-25}$ |

Notice the smooth $k \to 0$ limit matches the exact background derivative $\partial\ln\rho_{\rm DE}(0)/\partial\ln\phi_i = -0.04858$. Only modes with $k/(a_0 H_0) \lesssim 5$–$7$ undergo tachyonic amplification before gradient pressure damps them (modes with $k \ge k_\mu = 54.3\,a_0 H_0$ stay at $\sim 10^{-22}\phi(0)$). Consequently, low-$\ell$ CMB anisotropies ($\Delta T/T \sim 3\times 10^{-5}$) impose $|\delta\phi_i(k \simeq a_0 H_0)/\phi_i| \lesssim 0.026$ (and $\lesssim 0.12$ at $k = 3\,a_0 H_0$), blocking single-scale inflationary seeding ($\delta\phi \sim \phi_i$) and severely penalizing blue-tilted spectra from $\xi > 0$ or $c H_{\rm inf}^2\phi^2/2$.

Late-time resonant gravitational-wave production (Yoshioka et al. 2026, arXiv:2602.14389) peaks around $k_{\rm peak}/(a_0 H_0) \sim \mu/H_0 = 54.3$, i.e. ultra-low frequency $f_{\rm peak} \simeq \mu/(2\pi) = 2.96\times 10^{-18}\,\mathrm{Hz}$ (CMB/astrometry regime, far below PTAs); inflationary tensors for $H_{\rm inf} \le 9.45\times 10^{-3}\,\mathrm{GeV}$ are unobservably tiny ($r \le 1.45\times 10^{-33}$).

![Figure 4: Non-minimal coupling bounds and late-time ISW perturbation](figures/fig4_nonminimal_and_isw.png)

---

## 7. Numerical Convergence & Independent Cross-Checks

### 7.1 Background ODE Shooting & Arbitrary-Precision Verification

| Solver | `rtol` / `nsteps` | $\log_{10}(\phi_i^{\rm (bf)}/M_P)$ | $\ln(\phi_i^{\rm (bf)}/M_P)$ | $w(0)$ | $E^2(0)$ | $|\Delta\log_{10}\phi_i|$ or $|\Delta w_0|$ |
|---|---|---:|---:|---:|---:|---:|
| `DOP853` | `1e-6` | $-20.391123212$ | $-46.952296337$ | $-0.192888036$ | $1.000000000000$ | $7.75\times 10^{-6}$ |
| `DOP853` | `1e-8` | $-20.391130943$ | $-46.952314138$ | $-0.192883897$ | $0.999999999525$ | $2.19\times 10^{-8}$ |
| `DOP853` | `1e-10` | $-20.391130964$ | $-46.952314188$ | $-0.192883891$ | $1.000000000003$ | $3.15\times 10^{-10}$ |
| `DOP853` | `1e-12` | $-20.391130964679$ | $-46.952314188558$ | $-0.192883890494$ | $0.999999999999984$ | $2.77\times 10^{-12}$ |
| `DOP853` | `1e-13` | $-20.391130964681$ | $-46.952314188565$ | $-0.192883890491$ | $0.999999999999999$ | ref |
| `Radau` (at root) | `1e-11` | $-20.391130964681$ | $-46.952314188565$ | $-0.192883890491$ | $0.999999999999976$ | $|\Delta w_0| = 2.21\times 10^{-13}$ |
| `mpmath` 40-digit RK4 | 2000 | (fixed at root) | — | $-0.192838885$ | $0.999760981349$ | $|\Delta E^2| = 2.39\times 10^{-4}$ |
| `mpmath` 40-digit RK4 | 4000 | (fixed at root) | — | $-0.192864929$ | $0.999993859853$ | $|\Delta E^2| = 6.14\times 10^{-6}$ |
| `mpmath` 40-digit RK4 | 8000 | (fixed at root) | — | $-0.192882189$ | $0.999999900114$ | $|\Delta E^2| = 9.99\times 10^{-8}$ |

### 7.2 Fokker–Planck Equilibrium Quadrature & Crank–Nicolson PDE Convergence

- **`mpmath` equilibrium quadrature at $H_{\rm opt} = 6.202\,\mathrm{meV}$:** `dps = 40, 60, 80, 120` all return $\log_{10} P_{\rm eq} = -19.271610368312842$ and $\sigma_{\rm eq}/M_P = 0.04001715305922896$ identically to all 16 printed digits.
- **Crank–Nicolson Fokker–Planck PDE (`c_drift = 1.0`, `N = 2.0`, $\sigma_{\rm exact} = 1.058810235$) vs. exact Ornstein–Uhlenbeck formula:**

| Grid $N_x$ | Steps $N_t$ | $\sigma_{\rm num}$ | Rel. err $\sigma$ | Abs. err $P(|x|\le 1)$ | Norm |
|---:|---:|---:|---:|---:|---:|
| 101 | 100 | 1.0563157 | $2.36\times 10^{-3}$ | $4.72\times 10^{-5}$ | 1.000000000000 |
| 201 | 200 | 1.0581872 | $5.88\times 10^{-4}$ | $9.71\times 10^{-6}$ | 1.000000000000 |
| 401 | 400 | 1.0586545 | $1.47\times 10^{-4}$ | $2.14\times 10^{-6}$ | 1.000000000000 |
| 801 | 800 | 1.0587713 | $3.68\times 10^{-5}$ | $4.97\times 10^{-7}$ | 0.999999999999 |
| 1601 | 1600 | 1.0588005 | $9.19\times 10^{-6}$ | $1.24\times 10^{-7}$ | 0.999999999999 |

Clean $4\times$ second-order convergence at every doubling! Free-diffusion test (`c_drift = 0`, `N = 1`, `801x800`) achieves `rel_err_sigma = 8.03e-14`.

---

## 8. Scope, Surviving Caveats & Weakest Step

- **Scope & explicit loopholes not excluded as pure logic:**
  1. *Low-scale non-equilibrium inflation* ($H_{\rm inf} \in [7.49\times 10^{-24}, 9.45\times 10^{-3}]\,\mathrm{GeV}$, $N_{\rm inf} \ll (2\pi\phi_{\rm req}/H_{\rm inf})^2$) preserves a *pre-existing* displacement $|\phi_{\rm pre}| \le 4.06\times 10^{-21}\,M_P$ for the actual BF (though NOT for the literal $10^{-46.1}\,M_P$ benchmark), without explaining why $\phi_{\rm pre}$ takes that value.
  2. *Shallow-curvature tail* ($-m^2/H_0^2 \simeq 251$, $\phi_i \simeq 10^{-5}\,M_P$) allows $H_{\rm inf}/(2\pi) \sim \phi_i$ at $H_{\rm inf} \sim 1.9\times 10^{13}\,\mathrm{GeV}$, but still faces $\mathcal{O}(1)$ low-$\ell$ ISW inhomogeneities unless our patch sits in a smooth realization.
  3. *Modified two-field / triggered late-time phase transitions* (e.g., Boltzmann-suppressed dark-sector thermal mass with $m_\chi \sim 1\,\mathrm{meV}$ and $g \sim 10^{-2}\text{--}1$, mass-varying neutrinos, or a second rolling scalar flipping $m_{\rm eff}^2$ at $z_{\rm tr}\simeq 0.1$ with $\mathbb{Z}_2$ bias $\epsilon/\mu^2 \gtrsim 3.4\times 10^{-4}\,M_P$) leave Gialamas et al.'s minimal single-field potential and trade initial-condition tuning for a $z_{\rm tr}\sim 0.1$ coincidence plus (unless supersymmetrically protected) $\Delta m^2_{\rm 1-loop}/\mu^2 \sim 10^{51}\text{--}10^{55}$ radiative tuning.
- **Weakest step:** Our linearized ISW bound (Section 6) uses single-mode Newtonian-gauge perturbations without full angular $C_\ell^{\rm ISW}$ multipole integration, nonlinear AdS collapse/domain-wall lattice evolution, or a re-fit to DESI DR2 + DES-SN5YR + Planck likelihoods (and assumes fixed $h=0.664$ from Fig. 1 of arXiv:2506.21542 for Table I's rounded best-fit parameters, which shifts $\phi_i^{\rm (bf)}$ by $<0.4\,\mathrm{dex}$ relative to exact unrounded MCMC chains). In addition, the quartic radiative-stability bound $g \le (16\pi^2\lambda)^{1/4}$ assumes no exact boson–fermion supersymmetric cancellation of $\Delta\lambda$ (and $\ln(\Lambda_{\rm UV}^2/m_\chi^2) \ge 1$).

---

## 9. Files & Exact Reproduce Command

- `submission/PC-010588/analyze_pc010588.py` — full ODE, `Radau`, `mpmath` 40-digit, non-minimal $\xi$, Bunch–Davies, thermal, Fokker–Planck (`mpmath` + Crank–Nicolson), domain-wall, and ISW solver.
- `submission/PC-010588/make_figures.py` — produces `figures/fig{1_background_and_audit,2_curvature_and_sensitivity,3_stochastic_and_bbn,4_nonminimal_and_isw}.png`.
- `submission/PC-010588/extract_fig7_audit.py` — vector audit script for `corner_Higgs.pdf` (arXiv:2506.21542 source) producing `fig7_audit.json`.
- `submission/PC-010588/results_pc010588.json` — all numerical outputs (34 KB).
- `submission/PC-010588/fig7_audit.json` — extracted Fig. 7 vector posterior statistics (1 KB).

Reproduce (~161 s, 1 CPU core, `<300 MB` RAM):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  TMPDIR=$PWD/.tmp/PC-010588 \
  python3 submission/PC-010588/analyze_pc010588.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  TMPDIR=$PWD/.tmp/PC-010588 \
  python3 submission/PC-010588/make_figures.py
```
(Optional Fig. 7 PDF audit if arXiv:2506.21542 source `corner_Higgs.pdf` is present: `python3 submission/PC-010588/extract_fig7_audit.py .tmp/PC-010588/2506.21542/corner_Higgs.pdf`.)
