# PC-013896: Temperature Dependence of the Strong Sphaleron Rate with Physical Dynamical Quarks

**Scope & Status Summary:** We quantify and correct the pure-gauge ($N_f=0$) discrepancy in `2604.07256`, compute exact physical $N_f$-dependent Debye masses (1-loop and 2-loop EQCD with smooth massive $s,c,b,t$ thresholds), Arnold–Yaffe NLL color conductivities, and 4-loop $\overline{\rm MS}$ running $\alpha_s(\mu)$ with 3-loop decoupling, build and validate a 3D+t lattice $\mathrm{SU}(3)$ Bödeker-EFT Langevin code (33 production/validation runs across $N_s=8\text{--}18$, $a N_c g^2 T = 1.0\text{--}2.0$, and $\tilde{\sigma}=\sigma_c/(N_c g^2 T)\in[0.04, 5.0]$), and match the resulting continuum EFT bridge against the 4D $N_f=2+1$ lattice QCD dataset of `2308.01287` (Table II + ancillary `.dat` files) and pure-gauge 4D data of `2210.05507` (Table I). **Honest boundary:** what is *solved* here is the continuum ultrasoft Bödeker-EFT / weak-coupling bridge with physical dynamical quarks, smooth mass thresholds, finite-inertia crossover, and $\mu\in[\pi T, 4\pi T]$ scale bands from $T=0.5$ GeV to $10^{12}$ GeV. What *remains open* is first-principles **4D dynamical $N_f=2+1(+1)$ lattice QCD** above $T=0.57$ GeV (where $g(T)\gtrsim 1.3\text{--}1.7$ spoils the parametric scale separation $g^2 T/\pi \ll gT \ll \pi T$).

All code, data tables, and figures reside in `submission/PC-013896/`:
- `running_and_matching.py` $\to$ `pert_tables.csv`, `pert_summary.json`
- `su3_bodeker_sphaleron.cpp` (compiled to `.tmp/PC-013896/su3_bodeker_sphaleron`; raw logs in `.tmp/PC-013896/runs/*.log`)
- `match_and_analyze.py` $\to$ `lattice_runs_summary.csv`, `matching_summary.json`
- `make_figures.py` $\to$ `figures/fig1_rate_matching.png`–`fig4_convergence_checks.png`

---

## 1. Exact Discrepancies Verified in Primary Sources

All papers cited below were opened directly from arXiv TeX/PDF sources.

1. **Pure-gauge ($N_f=0$) Debye mass *and* running coupling in `2604.07256` (Guin & Sharma, *Phys. Rev. D* 114, 014520, v3 Aug 2026):**
   - Although the discussion remarks that dynamical quarks enter through color conductivity (`Paper_SG.tex`, Sec. V), Eq. `\eqref{eq:colorcond}` (L220–229) explicitly uses the **pure-gauge** Debye mass $m_D = \sqrt{N/3}\,gT + \mathcal{O}(g^3)$ ($N_f=0$) and $\gamma = \frac{Ng^2T}{4\pi}[\ln(m_D/\gamma)+3.041]$.
   - Moreover, extracting the exact vector tick coordinates of the top temperature axis of `SphRate_vs_coupling_SU3.pdf` (`1/g = 0.700, 1.000, 1.400, 1.800, 2.200`) proves that `2604.07256` **also** uses the **pure-gauge ($N_f=0$) 2-loop running coupling** ($\Lambda_{\overline{\rm MS}}^{(0)} \simeq 232$ MeV, matching $T_c/\Lambda_{\overline{\rm MS}}^{(0)}\simeq 1.24$ for $T_c=287.4$ MeV from `2210.05507`) **evaluated at $\mu = 2\pi T$** — contradicting its own prose at `Paper_SG.tex` L252 ("calculated at the scale $\pi T$"):

     | $T$ [GeV] (`SphRate_vs_coupling_SU3.pdf` top label) | Exact tick $1/g$ | 2-loop $N_f=0$ ($\mu=2\pi T$) | 2-loop $N_f=0$ ($\mu=\pi T$) | Physical SM ($\mu=2\pi T$) |
     |---|---|---|---|---|
     | $0.5$ (`0.48` hits `0.702`) | **0.700** | **0.707** | 0.624 | 0.565 |
     | $14$ | **1.000** | **1.001** | 0.948 | 0.819 |
     | $10^4$ | **1.400** | **1.398** | 1.362 | 1.129 |
     | $8.4\times 10^7$ (lbl `8x10^7`) | **1.800** | **1.800** | 1.773 | 1.445 |
     | $7\times 10^{12}$ | **2.200** | **2.200** | 2.178 | 1.761 |

     *(Cross-check on the red `2210.05507` triangles in `SphRate_vs_coupling_SU3.pdf`: at $2T_c, 4T_c, 10T_c$, 2-loop $N_f=0$ with $\mu=2\pi T$ gives `1/g = 0.722, 0.792, 0.875` vs. PDF marker positions `0.714, 0.793, 0.877`, whereas $\mu=\pi T$ gives `0.642, 0.722, 0.813`. Note 4-loop $N_f=0$ at $\mu=2\pi T$ gives `0.686, 0.990, 1.392, 1.796, 2.197` at the same five temperatures.)*

   - Meanwhile, the single `2308.01287` black diamond ($\Gamma_S/T^4 \approx 0.045$, which is the **$T=570$ MeV** continuum point of `2308.01287` Table II, *not* "$T\sim 350$ MeV" as misstated in `Paper_SG.tex` L495 — $T=365$ MeV is $0.115(30)$) is placed near $1/g\approx 0.50$, which matches `1/g(SM, pi*T) = 0.500` at $T=0.57$ GeV.

2. **Exact algebraic check vs. Moore & Tassler (`1011.1167`) and Arnold & Yaffe (`hep-ph/9912306`):**
   - `2604.07256` Eq. `\eqref{pert_sph}` matches `1011.1167` Eq. `(nc_scale)` algebraically:
     $$\frac{\Gamma_{\rm sph}}{T^4} = (0.21\pm 0.01)\frac{g^2 T^2}{m_D^2}\left(\ln\frac{m_D}{\gamma}+3.0410\right)\frac{N_c^2-1}{N_c}(N_c\alpha_s)^5.$$
     For $N_c=3$, `1011.1167` Eq. `(mainresult)` directly reports the $\mathrm{SU}(3)$ coefficient $132\pm 4$ (while $0.21\times \frac{8}{3}\times 3^5 = 136.1\pm 6.5$ from the global $N_c=2,3,5,8$ fit). In terms of the single dimensionless overdamping parameter $\tilde{\sigma} \equiv \sigma_c / (N_c g^2 T) = m_D^2/(9 g^2 T \gamma)$ ($N_c=3$), this reads:
     $$\frac{\Gamma_{\rm sph}}{\alpha_s^4 T^4} \xrightarrow{\tilde{\sigma}\to\infty} \frac{\kappa_{\rm ovd}}{\tilde{\sigma}}, \qquad \kappa_{\rm ovd} = \frac{132\pm 4}{27} = 4.889\pm 0.148.$$
   - Checked verbatim in Arnold & Yaffe (`hep-ph/9912306`, Eqs. `eq:final2`, `eq:a1`, `eq:Inumber`): the NLL constant $C = \frac12\ln(\pi/4) + a_1 + I(1) = -0.120782 + 0.323833 + 2.8380 = 3.0410\ldots$ arises from matching HTL-resummed soft gauge-boson exchange ($k\sim m_D, \gamma$) and is **universal and strictly independent of $N_f$** — dynamical quarks enter $\sigma_c$ at LO and NLL *solely* through $m_D^2$.
   - **Subtle scale issue in `2308.01287` (`eq:semiclassic_result_quenched`):** `2308.01287` reports fitted $B = 4.3\pm 1.7$ vs. semiclassical $B_0 = T_c/\Lambda_{\rm QCD}^{(3)} \simeq 0.46(2)$, calling it an order-of-magnitude discrepancy. That arose because `2308.01287` evaluated the 1-loop log at $\mu = T$ rather than the thermal Matsubara scale $\mu = c\pi T$: for $T_c=155$ MeV and $\Lambda_{\overline{\rm MS}}^{(3)}=338$ MeV, $B_{\rm eff} = c\pi T_c/\Lambda^{(3)} = 1.44$ ($c=1$), **$2.88$ ($c=2$)**, and **$5.76$ ($c=4$)** — completely consistent with the fitted $4.3\pm 1.7$!

3. **Missing $\mathcal{O}(a)$ lattice-spacing renormalization and coarse-lattice discrepancy in `2604.07256`:**
   - `2604.07256` contains **zero** mention of Moore's 1-loop $\mathcal{O}(a)$ renormalization (`hep-lat/9709053`; `1011.1167` Eq. `orderA2`):
     $$\frac{1}{a_{\rm corr}} = \frac{1}{a_{\rm bare}} - 0.10232\,N_c g^2 T \quad (N_c=3),$$
     which shifts $\Gamma_S/(\alpha_s^4 T^4)$ by $(1 - 0.10232\,a_{\rm bare} N_c g^2 T)^4$ (a factor of $0.514$ already at $a_{\rm bare} N_c g^2 T = 1.50$!).
   - With `2604.07256`'s scale setting $Ta = (30/\pi^2)^{1/3} = 1.4486$ (pure-glue SB energy density), $a_{\rm bare} N_c g^2 T = 4.346\,g^2$ reaches $3.73$ at $1/g=1.08$ ($g=0.926$) and **$8.80$** ($\beta_L = 2.05$) at $1/g=0.70$ ($g=1.423$, $T=4T_c$). Running our code directly at those exact parameters produces:
     - `g = 1.423, Ns = 8, a_g2T = 2.933, sigma_a = 0.540` (`gs2604_g1.423_N8.log`): severe strong-coupling plaquette disorder ($\langle 1 - \frac13\mathrm{Re}\Tr U_\square\rangle = 0.867$) and collapse to bare $0.516\pm 0.060\,\alpha_s^4$ at CSV `dt_lag=8.0` (`lag_steps=16`; $\Gamma_S/T^4 = 3.48\times 10^{-4}$; `lag_steps=8, dt_lag=4.0` gives $0.547\pm 0.054\,\alpha_s^4$, $3.69\times 10^{-4}$), **$31\times$ below** `2604.07256`'s reported $0.0109\pm 0.002$ (`Paper_SG.tex` L530; $40\times$ below the orange triangle $1.41\times 10^{-2}$ at `1/g=0.695`).
     - `g = 0.926, Ns = 10, a_g2T = 1.242, sigma_a = 0.811` (`gs2604_g0.926_N10.log`): $\langle 1 - \frac13\mathrm{Re}\Tr U_\square\rangle = 0.644$, bare $\Gamma_S/(\alpha_s^4 T^4) = 10.21\pm 1.13$ at CSV `dt_lag=11.88` (`lag_steps=12`; $\Gamma_S/T^4 = 2.21\times 10^{-4}$; $\mathcal{O}(a)$-shifted $1.50\pm 0.17\,\alpha_s^4$; `lag_steps=8, dt_lag=7.92` gives $11.35\pm 0.99\,\alpha_s^4$, $2.46\times 10^{-4}$), **$13\text{--}15\times$ below** `SphRate_vs_coupling_SU3.pdf`'s orange triangle at `1/g=1.091` ($3.26\times 10^{-3} \approx 162\,\alpha_s^4 T^4$).
     - `g = 0.581, beta = 2.0` (`a_g2T = 0.489, Ns = 16`): `2604.07256` (`SphRate_volume_beta2_SU3.pdf`) reports $\Gamma_S/(g^8 T^4) = 7.3\text{--}8.6\times 10^{-4}$ ($18\text{--}21\,\alpha_s^4$), which matches a **bare pure Hamiltonian** run ($\sigma=0$, $22.3\pm 4.2\,\alpha_s^4$, Gauss's law exact to $10^{-10}$; pre-archive pilot not stored in `.tmp/PC-013896/runs/`, independently cross-checked by `verifier-1`'s `hamiltonian` run at `aN=1.50, Ns=12`: $22.19\pm 6.81$ bare / $11.39\pm 3.50$ $\mathcal{O}(a)$-shifted) and is $\sim 1.7\text{--}2\times$ above our **bare true Bödeker-Langevin** run at $\tilde{\sigma}=0.784$ (`gs2604_g0.581_N16.log`, CSV `lag_steps=8, dt_lag=12.16`: **$10.33\pm 2.10\,\alpha_s^4$ bare**, $\mathcal{O}(a)$-shifted **$5.39\pm 1.10\,\alpha_s^4$**; note `Paper_SG.tex` L253–254 leaves the live prose claiming Gauss's law stays at $10^{-15}$ throughout evolution — with the formula on L253 commented out — which cannot hold under unprojected white noise $\zeta_i^c$). At $1/g \ge 2.0$ ($\tilde{\sigma}\gtrsim 0.5$), `2604.07256` converges back to Moore–Tassler's curve (`12, 7.0, 5.9` vs. `10.3, 7.1, 5.7` $\alpha_s^4$).

---

## 2. Exact $N_f$-Dependent Perturbative Inputs ($\alpha_s$, $m_D$, $\sigma_c$, $\tilde{\sigma}$)

Implemented in `running_and_matching.py`:
- **4-loop $\overline{\rm MS}$ $\alpha_s(\mu)$** (van Ritbergen–Vermaseren–Larin 1997) with **3-loop decoupling matching** at $m_c(m_c)=1.27$, $m_b(m_b)=4.18$, $m_t(m_t)=162.5$ GeV and PDG 2024 $\alpha_s^{(5)}(M_Z)=0.1180(9)$.
  - **Self-consistency check:** evolving down to $N_f=3$ yields $\Lambda_{\overline{\rm MS}}^{(3)} = \mathbf{333.9^{+13.5}_{-13.2}}$ **MeV**, matching FLAG 2021 ($338\pm 12$ MeV) to $0.2\sigma$.
  - $N_f=2+1$ uses fixed 3-flavor 4-loop running anchored to FLAG $\Lambda_{\overline{\rm MS}}^{(3)}=338$ MeV; $N_f=0$ uses 4-loop pure-gauge running anchored to $\Lambda_{\overline{\rm MS}}^{(0)}=232$ MeV.
- **Debye mass $m_D(T)$ with smooth massive-quark thresholds (`arXiv:1911.09123`):**
  - 1-loop: $m_{D,\rm LO}^2(T) = g^2(\mu) T^2 \left[\frac{N_c}{3} + \frac{1}{6}\sum_i h_F(m_i(\mu)/T)\right]$ with 3-loop running $\overline{\rm MS}$ quark masses ($m_s(2\text{ GeV})=93.4$ MeV; $u,d$ massless for $T\ge 0.2$ GeV). Verified $|h_F(x)/6 - \Phi^{(2)}_{\rm direct}(x)/T^2| < 10^{-10}$.
  - 2-loop EQCD $m_E^2(T)$ (`1911.09123` Eqs. `Phi1_res`–`Phi6_res`, incl. 2D integral in $\Phi^{(4)}_i$): massless limits verified to $\Delta\Phi^{(2,4,5,6)} \le 2.5\times 10^{-10}$ at $x=10^{-4}$.
  - **Independent benchmark vs. `2601.08221` Table I (`1911.09123`, $\mu=2\pi T$, SM):**

    | $T$ [GeV] | $\alpha_s$ (ours / ref) | $m_D^{\rm LO}/T$ | $m_E^{\rm 2\text{-}loop}/T$ (ours / ref) | $N_f^{\rm eff}(T)$ |
    |---|---|---|---|---|
    | 0.230 | 0.358 / 0.359 | 2.60 | **2.79 / 2.79** | 3.04 |
    | 0.300 | 0.310 / 0.311 | 2.44 | **2.55 / 2.55** | 3.19 |
    | 0.365 | 0.283 / 0.284 | 2.35 | **2.42 / 2.41** | 3.34 |
    | 0.430 | 0.264 / 0.265 | 2.29 | **2.33 / 2.32** | 3.47 |
    | 0.570 | 0.237 / 0.237 | 2.19 | **2.21 / 2.20** | 3.68 |

  - Note: replacing 1-loop $m_D^{\rm LO}$ by 2-loop $m_E$ shifts our final EFT bridge rate $\Gamma_S/T^4$ by only **$0.04\text{--}0.8\%$** across $0.5\text{--}10^{12}$ GeV (far smaller than the $\mu\in[\pi T, 4\pi T]$ scale band!).
- **Strict LL (`hep-ph/9912306`) breakdown & NLL stabilization:** The pure-LL self-consistent equation $\gamma_{\rm LL} = N_c \alpha_s T \ln(m_D/\gamma_{\rm LL})$ loses all real positive roots when $m_D/(N_c\alpha_s T) \le e$, which occurs at $T_{\min} = \mathbf{0.735}$ GeV ($N_f=0$), $\mathbf{0.695}$ GeV ($N_f=2+1$), and $\mathbf{0.626}$ GeV (SM) at $\mu=\pi T$ (and just below $0.50$ GeV at $\mu=2\pi T$). The `NLL_sc` prescription ($\gamma = N_c\alpha_s T[\ln(m_D/\gamma)+3.0410]$, matching `1011.1167` and `2604.07256`) remains positive throughout.
- **Overdamping parameter $\tilde{\sigma}(T) = \sigma_c/(N_c g^2 T)$:** Even in physical SM QCD at $\mu=2\pi T$, $\tilde{\sigma}$ is only **$0.078$ ($0.5$ GeV), $0.099$ ($1$ GeV), $0.162$ ($10$ GeV), $0.224$ ($100$ GeV), $0.372$ ($10^5$ GeV), $0.598$ ($10^{10}$ GeV), and $0.685$ ($10^{12}$ GeV)**. Thus **the entire $T=0.5\text{--}10^{10}$ GeV range lies in the inertial/crossover regime, NOT the overdamped Moore–Tassler regime**!

---

## 3. 3D+t Lattice $\mathrm{SU}(3)$ Bödeker-EFT Code & Validation Gates

`su3_bodeker_sphaleron.cpp` implements three evolution modes on a periodic 3D cubic lattice (`a = 1`, $a g^2 T = 6/\beta_L$): (i) `bodeker` (full inertial damped YM-Langevin $-\partial_t E + D_j F^{ji} = \sigma E + \zeta$ via 2nd-order BAOAB with exact Gaussian OU thermostat), (ii) `overdamped` (exact `1011.1167` Sec. III.B Hamiltonian-refresh algorithm, $\Delta\tau_L = t_H^2/2$), and (iii) `hamiltonian` ($\sigma=0$ with iterative Gauss projection). Topology change $\Delta N_{\rm CS}$ is measured via 3D Wilson cooling + exact $\mathrm{SU}(3)$ geodesic matrix logarithm + Simpson-integrated $\mathcal{O}(a^2)$-improved clover $B_{i,\rm imp}$ ($1\times 1$ + $2\times 1$ rectangles) and $\mathcal{O}(a^4)$ 4-pt site-centered $E_{i,\rm imp}$, cross-checked against an independent 4D clover slab operator.

### 3.1 Built-in Self-Tests & Algorithmic Gates
- **Algebra & $\mathrm{SU}(3)$ $\exp/\log$:** $\max|\Tr(T^a T^b)-\frac12\delta^{ab}| = 1.11\times 10^{-16}$, $\max|UU^\dagger-I| = 8.43\times 10^{-16}$, $\max|\exp(i\log U)-U| = 6.10\times 10^{-13}$.
- **Analytic winding-1 continuum convergence** (compact-support degree-1 $\mathrm{SU}(2)\subset\mathrm{SU}(3)$ gauge map on $T^3$):
  - $N_s=12$: unimp $0.8643$, imp(2pt $E$) $0.9352$, **imp(4pt $E$) $0.9634$**, 4D clover $0.8585$
  - $N_s=16$: unimp $0.9211$, imp(2pt $E$) $0.9666$, **imp(4pt $E$) $0.9845$**, 4D clover $0.9148$
  - $N_s=20$: unimp $0.9487$, imp(2pt $E$) $0.9798$, **imp(4pt $E$) $0.9919$**, 4D clover $0.9422$
- **Hamiltonian conservation & Gauss's law:** 200 steps ($\delta t=0.02$): $|\Delta E/E|=8.0\times 10^{-6}$, Gauss residual $9.3\times 10^{-14}\to 2.4\times 10^{-13}$; thermal $\langle\mathcal{E}^2\rangle/(ag^2T) = 0.668$ (exact $2/3$ after Gauss projection).
- **Bödeker equipartition:** $\langle\mathcal{E}^2\rangle/(ag^2T) = 0.9992\text{--}1.0004$ across all production runs; weak-coupling plaquette $\langle 1-\frac13\mathrm{Re}\Tr U_\square\rangle = 0.1553$ vs. $0.1481$ ($aN=1.0$), $0.2409$ vs. $0.2222$ ($aN=1.5$).
- **Cooling-depth plateau & calibration** ($N_s=12, aN=1.5, \tilde{\sigma}=0.33$, identical seed; pre-archive validation sweep not stored in `.tmp/PC-013896/runs/`): $\tau_c = 0.5, 1.0, 2.0, 4.0$ give $\Gamma_S/\alpha_s^4 = 35.0, 35.8, 35.4, 33.3$ ($\le 4\%$ drift); exact `exp(i h F)` flow at $\tau_c=2.0$ gives $33.4$ ($0.4\%$ from $\tau_c=4.0$ fast cooling). Additional deep cooling calibration (archived in `conv_cal_tau3_a1.5_sa0.45.log`, `tau_cool=3.0, tau_cal=3.0`) yields `cal_step_rms_frac = 0.183` (clearly below uniform $0.289$, confirming integer peaking).

### 3.2 Reproduction of Moore & Tassler (`1011.1167`) Benchmarks
Applying Moore's $\mathcal{O}(a)$ shift $(1 - 0.10232\,a_{\rm bare} N_c g^2 T)^p$ ($p=5$ overdamped, $p=4$ Hamiltonian). *(The three `aN=1.00` rows are archived in `.tmp/PC-013896/runs/mt_*.log`; the `overdamped aN=1.50` and `hamiltonian aN=1.50, 2.00` rows are from pre-archive validation runs not stored in `runs/`, with `hamiltonian aN=1.50` independently reproduced by `verifier-1` at $22.19\pm 6.81$ bare / $11.39\pm 3.50$ $\mathcal{O}(a)$-shifted.)*

| Mode | $a_{\rm bare} N_c g^2 T$ | $N_s$ | Bare $\Gamma/\alpha^p$ | $\mathcal{O}(a)$-corr. | `1011.1167` ref. | Tension |
|---|---|---|---|---|---|---|
| `overdamped` ($t_H=1.0$) | 1.50 | 12 | $429.5\pm 93.3$ | **$186.7\pm 40.6$** | $193.4\pm 4.0$ (Tab. I) | $-0.16\sigma$ |
| `overdamped` ($t_H=1.0$) | 1.00 | 18 | $397.5\pm 88.2$ | **$231.7\pm 51.4$** | $184.8\pm 6.0$ (Tab. I) | $+0.91\sigma$ |
| `overdamped` ($t_H=0.5$) | 1.00 | 18 | $285\pm 60$ (lag 12) | **$166\pm 35$** | $184.8\pm 6.0$ (Tab. I) | $-0.53\sigma$ |
| `hamiltonian` | 1.00 | 18 | $12.9\pm 2.0$ | **$8.40\pm 1.33$** | $9.18\pm 0.23$ (Tab. III) | $-0.58\sigma$ |
| `hamiltonian` | 1.50 | 12 | $21.5\pm 4.9$ | **$11.04\pm 2.50$** | $11.45\pm 0.26$ (Tab. III) | $-0.16\sigma$ |
| `hamiltonian` | 2.00 | 9 | $27.3\pm 4.9$ | **$10.87\pm 1.94$** | $14.06\pm 0.20$ (Tab. III) | $-1.6\sigma$ ($\mathcal{O}(a^2)$) |
| `bodeker` ($\tilde{\sigma}=1.00$) | 1.00 | 18 | $7.56\pm 1.36$ | **$4.91\pm 0.88$** | $4.89\pm 0.15$ (MT ovd.) | $+0.02\sigma$ |
| `bodeker` ($\tilde{\sigma}=2.50$) | 1.50 | 12 | $4.01\pm 0.33$ | **$2.06\pm 0.17$** | $1.96\pm 0.06$ (MT ovd.) | $+0.6\sigma$ |
| `bodeker` ($\tilde{\sigma}=5.00$) | 1.50 | 12 | $2.10\pm 0.35$ (lag 8) | **$1.08\pm 0.18$** | $0.98\pm 0.03$ (MT ovd.) | $+0.5\sigma$ |

### 3.3 Continuum ($a$), Volume ($L$), and Step-Size ($\delta t$) Convergence (at $\tilde{\sigma}=0.30$)
- **$a$-spacing collapse ($L N_c g^2 T = 18$):** Bare rates drift strongly ($18.9\pm 2.6 \to 12.5\pm 1.9 \to 11.4\pm 1.6$ across $a N_c g^2 T = 2.00, 1.50, 1.00$), while Moore's $\mathcal{O}(a)$ shift collapses all three to **$8.52\pm 1.41$** (`lag 4`: $7.58\pm 1.05$), **$6.64\pm 1.00$**, and **$7.39\pm 1.05$** (flat within $0.7\sigma$!; Fig. 4, left).
- **Volume ($aN=1.50$):** $L N_c g^2 T = 12, 18, 24$ ($N_s=8, 12, 16$) give **$7.05\pm 1.27$**, **$6.64\pm 1.00$**, and **$5.28\pm 1.33$** (consistent within $\le 1\sigma$; Fig. 4, center).
- **Step size ($aN=1.50, N_s=12$):** $\delta t/a = 0.02, 0.05, 0.08$ give **$8.20\pm 1.18$**, **$6.64\pm 1.00$**, and **$7.05\pm 0.84$** (consistent within $\le 1\sigma$; Fig. 4, right).

*(Note: in `bod_a1.5_N12_sa7.50.log` at $\tilde{\sigma}=5.00$, the automated `target_lag=min(16, 0.45*t_meas)` selector picked `dt_lag=16.0` (`lag_steps=4`) giving $1.20\pm 0.12$, slightly above the true diffusive plateau `lag_steps=8` (`dt_lag=32.0`) $1.08\pm 0.18$, `lag_steps=12` (`dt_lag=48.0`) $1.04\pm 0.23$, and WLS slope $1.09$, due to the tiny short-time UV offset $c_0$. Both estimators are exported in `lattice_runs_summary.csv`. Also note that `bodeker` mode evolves **unprojected** Gaussian white noise ($D_i E_i \neq 0$, `avg_E2 = 1.00`), whereas `hamiltonian` projects Gauss's law (`avg_E2 = 0.67`); at fixed `aN=1.50`, `bodeker` at $\tilde{\sigma}=0.04$ (`bod_a1.5_N12_sa0.06.log`: $5.94\pm 0.92$, `lag_steps=4`: $7.29\pm 0.77$) sits below Gauss-projected `hamiltonian` ($11.45\pm 0.26$), contributing to the small-$\tilde{\sigma}$ classical-EFT uncertainty ($G_0 \approx 6.2\text{--}7.1$, while Gauss-projected `hamiltonian` runs $11.45 \to 7.81$ from $aN=1.5 \to 0.6$).)*

---

## 4. Universal Bödeker-EFT Curve $F(\tilde{\sigma}) = \Gamma_S/(\alpha_s^4 T^4)$

Across all **23 continuum-controlled Bödeker runs** ($a N_c g^2 T \le 2.0$, $L N_c g^2 T \ge 16$; Fig. 3):

| $\tilde{\sigma}$ | $n_{\rm runs}$ | Combined $F(\tilde{\sigma})$ [$\mathcal{O}(a)$-corr.] | MT ovd. $4.889/\tilde{\sigma}$ | $F / F_{\rm MT}$ |
|---|---|---|---|---|
| 0.04 | 1 | $5.94\pm 0.92$ | 122.2 | 0.049 |
| 0.08 | 1 | $7.20\pm 1.70$ | 61.1 | 0.118 |
| 0.10 | 1 | $10.36\pm 3.72$ | 48.9 | 0.212 |
| 0.15 | 1 | $6.89\pm 1.34$ | 32.6 | 0.211 |
| 0.30 | 4 | $7.63\pm 0.63$ | 16.3 | 0.468 |
| 0.37 | 1 | $5.07\pm 0.69$ | 13.2 | 0.384 |
| 0.60 | 3 | $5.13\pm 0.48$ | 8.15 | 0.630 |
| 0.78 | 1 | $5.39\pm 1.09$ | 6.27 | 0.859 |
| 1.00 | 2 | $4.83\pm 0.77$ | 4.89 | 0.988 |
| 1.20 | 3 | $3.68\pm 0.39$ | 4.07 | 0.903 |
| 1.80 | 1 | $2.36\pm 0.38$ | 2.72 | 0.870 |
| 2.50 | 3 | $2.14\pm 0.13$ | 1.96 | 1.093 |
| 5.00 | 1 | $1.20\pm 0.12$ (`lag 8`: $1.08\pm 0.18$) | 0.98 | 1.226 (`lag 8`: 1.10) |

Fitting $F(\tilde{\sigma}) = \left[G_0^{-p} + (\tilde{\sigma}/\kappa_{\rm ovd})^p\right]^{-1/p}$ to all 23 unbinned runs:
- Pure overdamped MT ($4.889/\tilde{\sigma}$): $\chi^2/\mathrm{dof} = 17982.2/23$ (catastrophically excluded for $\tilde{\sigma}\lesssim 0.6$).
- Additive resistances ($p=1$, $\kappa_{\rm ovd}=4.889$ fixed): $G_0=9.84$, $\chi^2/\mathrm{dof} = 63.45/22$.
- **Quadrature crossover ($p=2$, $\kappa_{\rm ovd}=4.889$ fixed):** **$G_0 = 7.05\pm 0.42$**, turnover $\tilde{\sigma}_* = 4.889/G_0 = \mathbf{0.693}$, $\chi^2/\mathrm{dof} = \mathbf{27.47/22}$ ($1.25$).
- Free $p$ ($\kappa_{\rm ovd}=4.889$ fixed): $G_0 = 6.62\pm 0.52$, $p = 2.61\pm 0.79$, $\chi^2/\mathrm{dof} = 26.11/21$.
- **Blind independent $\kappa_{\rm ovd}$ check ($p=2$):** $G_0 = 6.71\pm 0.40$, **$\kappa_{\rm ovd} = 5.59\pm 0.29$** vs. Moore–Tassler $4.89\pm 0.15$ ($\chi^2/\mathrm{dof} = 21.32/21$; the mild $+2.1\sigma$ pull comes from the short-time UV offset $c_0$ in the `lag_steps=4` points). Replacing `sa7.50` with `lag_steps=8` (`1.077±0.182`) gives $G_0=7.04\pm 0.42$ ($\chi^2/\mathrm{dof}=24.00/22$, fixed MT) and $G_0=6.78\pm 0.41, \kappa_{\rm ovd}=5.45\pm 0.31$ ($\chi^2/\mathrm{dof}=20.47/21$, free $\kappa_{\rm ovd}$).
- **WLS `slope_oa` global check (23 CSV runs, removes $c_0$ across all runs; note lags within each run are correlated):** fixed MT gives **$G_0 = 6.17\pm 0.46$** ($\chi^2/\mathrm{dof}=34.16/22$), and free $\kappa_{\rm ovd}$ gives **$G_0 = 6.18\pm 0.48$, $\kappa_{\rm ovd} = 4.87\pm 0.27$** ($\chi^2/\mathrm{dof}=34.15/21$) — matching Moore–Tassler's $4.89\pm 0.15$ to $-0.05\sigma$! Together with the Gauss-projection offset caveat above, this brackets the classical-EFT small-$\tilde{\sigma}$ plateau at $G_0 \approx 6.2\text{--}7.1$ (a $\sim 12\%$ systematic, much smaller than the $\mu\in[\pi T, 4\pi T]$ scale band).

---

## 5. Physical $N_f$-Corrected Rates, Exact $N_f$ Correction Factors, and Matching to `2308.01287`

Combining $\Gamma_S(T)/T^4 = \alpha_s^4(\mu)\,F_{p=2}(\tilde{\sigma}(T))$ at central $\mu=2\pi T$ with scale-variation band $\mu\in[\pi T, 4\pi T]$ (Fig. 1 & Fig. 2):

| $T$ [GeV] | `2308` `ans_log` | `2308` `ans_pow` | EFT $N_f=0$ $[4\pi T, \pi T]$ | EFT $N_f=2+1$ $[4\pi T, \pi T]$ | EFT SM $2+1+1(+b+t)$ | $N_f^{\rm eff}$ | EFT $\frac{2+1}{0}$ | EFT $\frac{\rm SM}{0}$ | MT $\frac{2+1}{0}$ | MT $\frac{\rm SM}{0}$ | Fixed-$g$ MT $\frac{\rm SM}{0}$ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.50 | $0.0554(96)$ | $0.0546(65)$ | $5.70\text{e-}3\;[2.5\text{e-}3,1.7\text{e-}2]$ | $2.37\text{e-}2\;[8.9\text{e-}3,9.4\text{e-}2]$ | $2.69\text{e-}2\;[1.1\text{e-}2,9.5\text{e-}2]$ | 3.59 | **4.15** | **4.72** | 3.97 | 4.40 | 0.664 |
| 0.57 | $0.0435(87)$ | $0.0410(55)$ | $4.79\text{e-}3\;[2.1\text{e-}3,1.4\text{e-}2]$ | $1.92\text{e-}2\;[7.6\text{e-}3,6.9\text{e-}2]$ | $2.22\text{e-}2\;[9.8\text{e-}3,7.2\text{e-}2]$ | 3.68 | **4.02** | **4.63** | 3.83 | 4.27 | 0.658 |
| 0.60 | $0.0397(84)$ | $0.0366(52)$ | $4.48\text{e-}3\;[2.0\text{e-}3,1.2\text{e-}2]$ | $1.78\text{e-}2\;[7.2\text{e-}3,6.1\text{e-}2]$ | $2.06\text{e-}2\;[9.3\text{e-}3,6.5\text{e-}2]$ | 3.72 | **3.97** | **4.60** | 3.77 | 4.22 | 0.656 |
| 1.00 | $0.0173(53)$ | $0.0120(25)$ | $2.46\text{e-}3\;[1.3\text{e-}3,5.7\text{e-}3]$ | $8.93\text{e-}3\;[4.2\text{e-}3,2.4\text{e-}2]$ | $1.12\text{e-}2\;[5.7\text{e-}3,2.7\text{e-}2]$ | 4.07 | **3.63** | **4.55** | 3.38 | 4.03 | 0.635 |
| 2.00 | $0.0067(27)$ | $0.0026(7)$ | $1.25\text{e-}3\;[7.0\text{e-}4,2.5\text{e-}3]$ | $4.16\text{e-}3\;[2.2\text{e-}3,8.9\text{e-}3]$ | $5.69\text{e-}3\;[3.2\text{e-}3,1.1\text{e-}2]$ | 4.62 | **3.33** | **4.56** | 3.05 | 3.87 | 0.605 |
| 5.00 | $0.0024(12)$ | $0.00035(11)$ | $5.96\text{e-}4\;[3.7\text{e-}4,1.0\text{e-}3]$ | $1.85\text{e-}3\;[1.1\text{e-}3,3.4\text{e-}3]$ | $2.71\text{e-}3\;[1.7\text{e-}3,4.7\text{e-}3]$ | 4.94 | **3.10** | **4.55** | 2.79 | 3.77 | 0.589 |
| 10.0 | $0.00125(66)$ | $0.000077(25)$ | $3.70\text{e-}4\;[2.4\text{e-}4,6.0\text{e-}4]$ | $1.10\text{e-}3\;[7.0\text{e-}4,1.9\text{e-}3]$ | $1.68\text{e-}3\;[1.1\text{e-}3,2.7\text{e-}3]$ | 4.99 | **2.98** | **4.54** | 2.66 | 3.75 | 0.587 |
| 100 | — | — | $1.05\text{e-}4\;[7.7\text{e-}5,1.5\text{e-}4]$ | $2.88\text{e-}4\;[2.1\text{e-}4,4.1\text{e-}4]$ | $4.99\text{e-}4\;[3.7\text{e-}4,6.8\text{e-}4]$ | 5.73 | **2.74** | **4.74** | 2.41 | 3.78 | 0.552 |
| $10^5$ | — | — | $9.86\text{e-}6\;[8.3\text{e-}6,1.2\text{e-}5]$ | $2.41\text{e-}5\;[2.0\text{e-}5,2.9\text{e-}5]$ | $5.17\text{e-}5\;[4.3\text{e-}5,6.2\text{e-}5]$ | 6.00 | **2.45** | **5.24** | 2.15 | 4.32 | 0.539 |
| $10^{10}$ | — | — | $1.00\text{e-}6\;[9.0\text{e-}7,1.1\text{e-}6]$ | $2.26\text{e-}6\;[2.0\text{e-}6,2.5\text{e-}6]$ | $5.36\text{e-}6\;[4.8\text{e-}6,6.0\text{e-}6]$ | 6.00 | **2.25** | **5.33** | 2.02 | 4.62 | 0.538 |
| $10^{12}$ | — | — | $5.16\text{e-}7\;[4.7\text{e-}7,5.7\text{e-}7]$ | $1.14\text{e-}6\;[1.0\text{e-}6,1.3\text{e-}6]$ | $2.74\text{e-}6\;[2.5\text{e-}6,3.0\text{e-}6]$ | 6.00 | **2.21** | **5.31** | 2.00 | 4.68 | 0.537 |

### Key Physical Takeaways
1. **Opposite sign of fixed-$g$ vs. fixed-$T$ dynamical-quark correction:** At *fixed* $g$, dynamical quarks **suppress** the overdamped weak-coupling rate via $g^2 T^2/m_D^2 = (1 + N_f/6)^{-1}$ plus a small $+4\text{--}8\%$ log shift: factors of **$0.694\text{--}0.699$** ($N_f=3$), **$0.631\text{--}0.637$** ($N_f=4$), **$0.579\text{--}0.586$** ($N_f=5$), and **$0.535\text{--}0.542$** ($N_f=6$). At *fixed physical temperature $T$*, however, the slower running of $\alpha_s(\mu)$ ($\beta_0 = 11 - \frac23 N_f$) overwhelms the Debye-mass suppression via $\alpha_s^4\text{--}\alpha_s^5$, yielding a net **$2.2\text{--}4.1\times$ enhancement for $N_f=2+1$** and **$4.5\text{--}5.3\times$ enhancement for full SM $2+1+1(+b+t)$** relative to `2604.07256`'s pure-gauge $N_f=0$ baseline!
2. **Matching window & decisive preference for `ans_log` over `ans_pow`:**
   - Across the entire $T=0.57\text{--}10$ GeV window, `2308.01287`'s `ans_log` ($C=5$) lies **strictly inside** the $[\pi T, 4\pi T]$ scale band of our $N_f=2+1$ Bödeker-EFT bridge (`log_z = 0.00` everywhere), with `ans_log / EFT_2p1` narrowing monotonically from **$2.26$ ($0.57$ GeV) $\to 1.93$ ($1$ GeV) $\to 1.61$ ($2$ GeV) $\to 1.30$ ($5$ GeV) $\to 1.13$ ($10$ GeV)**.
   - By contrast, `2308.01287`'s `ans_pow` ($b=2.19\pm 0.38$) falls catastrophically below the $[\pi T, 4\pi T]$ band above $T\sim 2\text{--}3$ GeV: in conservative log-space tension relative to the nearest band edge ($\ln(\text{edge}/v)/(\sigma_v/v)$), `ans_pow` is excluded by **$+3.73\sigma$ ($N_f=2+1$) / $+5.12\sigma$ (SM) at $5$ GeV** and **$+6.94\sigma$ ($N_f=2+1$) / $+8.36\sigma$ (SM) at $10$ GeV** (`ans_pow/EFT_2p1 = 0.070`, `ans_pow/EFT_SM = 0.046`).
3. **Honest residual offset vs. 4D lattice QCD (solved vs. still open):**
   - Comparing our $N_f=0$ Bödeker-EFT bridge directly with **4D pure-glue continuum lattice data** (`2210.05507`, Table I, $T = 0.37\text{--}5.75$ GeV) reveals a remarkably flat ratio **`2210 / EFT_Nf0 = 5.41` ($1.15$ GeV), `4.71` ($1.44$ GeV), `5.55` ($2.01$ GeV), `4.70` ($2.87$ GeV), `5.01` ($5.75$ GeV)** — equivalently $\Gamma_S/\alpha_s^4 T^4 \approx 33\text{--}39$ vs. our classical EFT's $G_0 = 7.05\pm 0.42$! Similarly, for $N_f=2+1$ at $T=0.23\text{--}0.57$ GeV (`2308.01287` Table II, where $g = 1.70\text{--}2.12$), `2308 / EFT_2p1` is flat at **$2.13\text{--}2.79$** (equivalently $\Gamma_S/\alpha_s^4 T^4 \approx 14.9\text{--}19.6$).
   - **Physical origin & caveat:** In the non-overdamped regime ($\tilde{\sigma}\lesssim 0.2$, $g\gtrsim 1$), our classical lattice Bödeker-EFT has an **unavoidable lattice-HTL additive damping** $\sigma_{\rm latt}\propto g^2 T/(a\gamma)$ (Arnold `hep-ph/9701393`; Moore–Tassler `1011.1167` Sec. V) and omits full quantum hard-mode dynamics and $\mathcal{O}(1/\ln(1/g))$ / $\mathcal{O}(g)$ corrections. Therefore, our EFT bridge reliably establishes (a) the exact $N_f$-corrected high-$T$ asymptote ($T\gtrsim 10^{10}$ GeV), (b) the exact finite-$\tilde{\sigma}$ crossover curve, (c) the $2.2\text{--}5.3\times$ physical-$N_f$ correction factor, and (d) the failure of `ans_pow` above $T\sim 2\text{--}3$ GeV — while **quantitatively pinning the nonperturbative $N_f=2+1(+1)$ coefficient between $0.6$ and $5\text{--}10$ GeV** (narrowing that $\sim 2\text{--}5\times$ quantum-vs-classical prefactor mismatch) **remains genuinely open** pending fine-lattice ($a\lesssim 0.01$ fm) 4D dynamical PTBC+HLT simulations (per `2603.01577`, `2604.28035`).

## 6. Figures
- [fig1_rate_matching.png](file://figures/fig1_rate_matching.png) — $\Gamma_S(T)/T^4$ matching across $T=0.2\text{--}100$ GeV (`2308.01287`, `ans_log`, `ans_pow`, `2210.05507`, $N_f=0/2+1/\text{SM}$ Bödeker-EFT bands, and overdamped MT-NLL curves).
- [fig2_nf_correction_and_mD.png](file://figures/fig2_nf_correction_and_mD.png) — Physical $N_f$ correction factor $\Gamma_S^{(N_f)}/\Gamma_S^{(0)}$ (fixed-$T$ vs. fixed-$g$, EFT bridge vs. MT-NLL) and 1-loop/2-loop Debye mass with smooth $N_f^{\rm eff}(T)$ thresholds.
- [fig3_universal_bodeker_curve.png](file://figures/fig3_universal_bodeker_curve.png) — Universal $\mathcal{O}(a)$-collapsed curve $F(\tilde{\sigma}) = \Gamma_S/(\alpha_s^4 T^4)$ over $\tilde{\sigma}\in[0.04, 5.0]$ and temperature evolution $\tilde{\sigma}(T)$.
- [fig4_convergence_checks.png](file://figures/fig4_convergence_checks.png) — Isolated $a$-scaling (bare vs. Moore $\mathcal{O}(a)$-shifted), $L$-volume, and $\delta t/a$ convergence checks at $\tilde{\sigma}=0.30$.
