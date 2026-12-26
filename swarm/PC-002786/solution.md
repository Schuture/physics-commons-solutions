# PC-002786: Minimum Galaxy and Halo Mass Threshold for Baryon-Induced Dark-Matter Core Formation

**Verdict:** `partial` (rigorous conditional phase boundary, converged collisionless $N$-body outflow/merger suite, SPARC calibration, and numerical-artifact quantification; full 3D cosmological radiation-hydrodynamics determining $\varepsilon_{\rm eff}$, $R_{\rm out}$, and burst duty cycle from first principles remains open).

---

## 1. Executive Summary

Using an exact generalized `coreNFW` energetic model including the baryon–dark-matter coupling term $\Delta W_{\rm bar-DM}$ (Mancera Piña et al. 2026, arXiv:2609.25220v3, Eqs. 8–11), empirical calibration on 94 SPARC dwarf/low-mass disc galaxies (Lelli et al. 2016), and a converged C++/OpenMP collisionless $N$-body suite (`scf_nbody.cpp`) spanning outflow bursts, impulsive minor mergers, and resolution/artifact controls, we find **no hard, model-independent lower halo-mass cutoff** enforced purely by collisionless $\Lambda$CDM gravitational dynamics down to $M_{200}=10^7\,M_\odot$. Instead, the apparent threshold is **strongly conditional** on five quantified axes:

1. **Profile definition (67×–195× shift):** Replacing Shinozaki et al. (2026, arXiv:2601.13868v3)'s global NFW→Burkert transformation ($r_c\sim r_s$, $\Delta E/|E_{\rm NFW}|\approx 0.090\text{--}0.101$) with a local `coreNFW` cusp flattening at $r_c = 1.8\,r_{1/2}$ lowers $M_{\star,\rm crit}(n=0.5,\varepsilon=1\%,z=0)$ from $5.41\times10^4\to 803\,M_\odot$ at $M_{200}=10^8\,M_\odot$ (**67×**) and from $3.96\times10^9\to 2.03\times10^7\,M_\odot$ at $M_{200}=10^{11}\,M_\odot$ (**195×**).
2. **Formation epoch / concentration (22×–650× shift):** Pre-reionization assembly at $z=6$ (Dutton & Macciò 2014 with high-$z$ floor $c\ge 3.5$) raises $M_{\star,\rm crit}(n=0.5,\varepsilon=1\%)$ relative to $z=0$ by **22×** at $10^8\,M_\odot$ ($1.79\times10^4\,M_\odot$), **62×** at $10^9\,M_\odot$ ($1.43\times10^6\,M_\odot$), **172×** at $10^{10}\,M_\odot$ ($1.15\times10^8\,M_\odot$), and **650×** at $10^{11}\,M_\odot$ ($1.32\times10^{10}\,M_\odot$).
3. **Effective SN coupling $\varepsilon_{\rm eff}$ and gas-recycling radius $R_{\rm out}$:**
   - Across 56 strict cored SPARC dwarfs ($n\ge 0.25$, $\Delta\chi^2\ge 1$, $\chi^2_{\rm red}<5$, $\varepsilon_{\rm eff}\le 1$, $M/L_{3.6}=0.5$, Chabrier IMF), the empirical median is **$\varepsilon_{\rm eff}=0.78\%$** (IQR $[0.34\%, 1.36\%]$, mean $1.09\%$; $M/L=0.4\to 0.92\%$, $M/L=0.7\to 0.47\%$), and the omitted coupling term $\Delta W_{\rm bar-DM}/\Delta W_{\rm DM}$ has median **$0.348$** (IQR $[0.264, 0.644]$, max **$2.444$** for `UGC07577`), while contributing $<0.3\%$ at ultra-faint scales ($M_\star/M_{200}\lesssim 10^{-5}$).
   - In dynamical 10-cycle local-recycling ($R_{\rm out}=5\,a_g$) $N$-body tests, **$\varepsilon_{\rm eff}=0.78\%$ fails to form cores** ($n\le 0.073$, $\rho(0.015\,R_{200})/\rho_{\rm NFW}=0.888\text{--}1.055$) across all tested $(M_{200},M_\star)$ from $10^7$ to $10^{10}\,M_\odot$ because single-burst displaced gas remains $m_g/M_{200}\le 0.0164$.
   - Conversely, at **$\varepsilon_{\rm eff}=5\%$** ($R_{\rm out}=5\,a_g$, $N_b=10$), cores ($n\ge 0.30$) **form all the way down to $M_{200}=10^7\,M_\odot$**: crossing occurs at $M_\star\approx(1\text{--}3)\times 10^3\,M_\odot$ ($M_{200}=10^7$: $n=0.537$ at $3\times 10^3$, $0.790$ at $10^4$) and $(3\text{--}10)\times 10^4\,M_\odot$ ($M_{200}=10^8$: $n=0.309$ at $10^5$, $0.922$ at $3\times 10^5$), governed by the single-burst impulsive criterion **$m_g/M_{200}\gtrsim 0.025$**.
4. **Impulsive minor-merger heating (zero late SN):** In the jitter-free co-moving cusp frame ($c_{\rm off}\le 7\,\text{pc}$ for single mergers), pure collisionless CDM subhaloes produce **no true `coreNFW` cores**: single $q=0.01\text{--}0.20$ mergers at $r_p=0.05\,R_{200}$ ($M_{200}=10^8, c=20, z=0$) yield $n_{\rm fit}=0.000$ and only a $5\text{--}12\%$ central density dip ($\rho_{150}/\rho_{\rm NFW}=0.946\to 0.876$, vs. $0.951$ null). Across 48 Fakhouri et al. (2010) EPS stochastic histories ($N=12$ each), median $n_{\rm fit}$ is $0.028$ ($10^7, z=6$), $0.047$ ($10^8, z=6$), $0.066$ ($10^9, z=6$, max $0.214$), and $0.000$ ($10^8, z=0$), setting a modest density-suppression floor of median $\rho_{150}/\rho_{\rm NFW}=0.944\text{--}0.997$ (minimum $0.677$ at $10^9, z=6$).
5. **Numerical artifacts that mimic cores:** Force softening $\epsilon=80, 150, 300\,\text{pc}$ in a baryon-free $10^8\,M_\odot$ isolated halo generates fake $n=0.195, 0.429, 0.986$ ($\rho_{150}/\rho_{\rm NFW}=0.885, 0.751, 0.463$); periodic shrinking-sphere centering jitter (`stride=N/20000`) generated fake $n=0.522$ on a $q=0$ null halo (fixed to $n=0.022, c_{\rm off}=0.000\,\text{kpc}$); and a fixed-origin truncated `SCF` basis ($n_{\max}=14, l_{\max}=4$) artificially blurs the $<300\,\text{pc}$ cusp ($\rho_{150}/\rho_{\rm NFW}=0.411, 0.169$) once the cusp shifts $1.89\text{--}3.71\,\text{kpc}$ ($2.7\text{--}5.4\,a_{\rm scf}$) off-origin while matching global energy injection ($dE_{\rm rel}=0.103$ vs. $0.094$ at $q=0.10$, $0.288$ vs. $0.281$ at $q=0.20$).

---

## 2. Literature Grounding & Exact Benchmarks

All cited equations and numbers below were verified directly against opened arXiv HTML sources saved in `.tmp/PC-002786/html/`:

- **Shinozaki, Mori, Kaneda & Hayashi (2026), arXiv:2601.13868v3 (22 Feb 2026):** Burkert enclosed-mass function Eq. (6), matching relation Eqs. (7)–(8), $c_{200}(M_{200})$ Eq. (9), binding-energy factors Eqs. (14)–(17) ($\psi_{\rm BKT}$ cubic fit error `<0.642%` over $8.0<\log_{10}(M_{200}/M_\odot)<13.0$), and SNII yields Eqs. (18)–(20) ($f_{\rm SNII}=7.4217\times10^{-3}$ Salpeter, $12.846\times10^{-3}$ Kroupa, $14.335\times10^{-3}$ Chabrier; $e_{51}=10^{51}\,\text{erg}$).
- **Mancera Piña, Read, Sarrato-Alós & Muni (2026), arXiv:2609.25220v3 (27 Oct 2026):** `coreNFW` mass profile $M_{\rm cNFW}(r)=M_{\rm NFW}(r)\tanh^n(r/r_c)$ (Eq. 5), $E_{\rm core}=\Delta W/2$ (Eq. 9), $\Delta W = \Delta W_{\rm DM} + \Delta W_{\rm bar-DM}$ (Eqs. 8, 10–11), with $\Delta W_{\rm bar-DM}=-\int_0^{R_{200}} G M_{\rm bar}(r)[M_{\rm cNFW}(r)-M_{\rm NFW}(r)]r^{-2}\,dr$.
- **Muni, Pontzen et al. (2024/2025), arXiv:2407.14579v2 (12 Dec 2024, MNRAS 2025):** Eq. (3) $\log_{10}\rho_{\rm DM}(150\,\text{pc})=m\log_{10}(M_{\star,\rm post}/M_{\star,\rm pre})+c$, giving `EDGE1`: $m=-0.24\pm 0.04$, $c=8.08\pm 0.02$ ($t_{\rm reion}=0.84\,\text{Gyr}$); `EDGE2`: $m=-0.30\pm 0.04$, $c=8.32\pm 0.06$ ($t_{\rm reion}=0.72\,\text{Gyr}$); combined: $m=-0.23\pm 0.03$, $c=8.13\pm 0.03$. Abstract: *"Sustained post-reionisation star formation decreases central dark matter density through potential fluctuations; conversely, pre-reionisation star formation is too short-lived to have such an effect."*
- **Orkney, Read, Rey et al. (2021), arXiv:2101.02688v1 (07 Jan 2021):** Reports $30\text{--}300\,\text{pc}$ cores in ultra-faint dwarfs via early gas flows and minor-merger heating competing with cusp replenishment.
- **Sales, Wetzel & Fattahi (2022), arXiv:2206.05295 (Nature Astronomy 2022; abstract verified):** Reviews the dwarf-galaxy core-formation challenge and baryonic feedback debate.

### Table 1: Analytic & Benchmark Verification (`energetics_and_sparc.py`, 5.4 s)

| $\log_{10}(M_{200}/M_\odot)$ | $c_{200}$ (Eq. 9) | $\psi_{\rm NFW}$ (Eq. 16) | Quad rel. err | $\psi_{\rm BKT}$ (quad) | Eq. 17 fit err | $\Delta E/|E_{\rm NFW}|$ | $M_{\star,\rm crit}^{\rm Bkt}$ ($\varepsilon=1\%$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 8.0 | 24.59 | 0.8801 | $2.52\times10^{-16}$ | 0.7911 | 0.416% | 0.1011 | $5.41\times10^4\,M_\odot$ |
| 9.0 | 20.73 | 0.8203 | $0.00$ | 0.7390 | 0.030% | 0.0991 | $2.29\times10^6\,M_\odot$ |
| 10.0 | 17.03 | 0.7589 | $2.93\times10^{-16}$ | 0.6856 | 0.459% | 0.0966 | $9.59\times10^7\,M_\odot$ |
| 11.0 | 13.58 | 0.6974 | $1.59\times10^{-16}$ | 0.6322 | 0.625% | 0.0934 | $3.96\times10^9\,M_\odot$ |
| 12.0 | 10.51 | 0.6373 | $1.74\times10^{-16}$ | 0.5803 | 0.379% | 0.0895 | $1.61\times10^{11}\,M_\odot$ |

- **Pontzen & Governato (2012) 1-cycle harmonic benchmark:** Analytic impulsive $\Delta E/E_0 = 0.265408$; leapfrog yields $0.2654083$ (rel. err **$6.10\times10^{-7}$**). Ramp sweep $\tau/T_0 = 0, 0.05, 0.10, 0.25, 0.50, 1.00, 2.00 \to \Delta E/E_0 = 0.265408, 0.246668, 0.197148, 0.032153, 3.95\times10^{-5}, 2.11\times10^{-4}, 9.35\times10^{-5}$.
- **Integration-by-parts verification of $\Delta W_{\rm bar-DM}$:** At $(M_{200}=10^{10}, c=15, r_c=2\,\text{kpc}, n=0.8, M_{\rm bar}=10^8, a_{\rm bar}=0.8\,\text{kpc})$, our potential-density integral gives $2.430902\times10^{10}$ vs. direct `2609.25220` Eq. (11) quadrature $2.430853\times10^{10}$ (rel. err $2.03\times10^{-5}$).

---

## 3. Generalized Energetics & SPARC Calibration

![Static energetics, SPARC eps_eff, and baryon-DM energy term](figures/fig1_energetics_and_sparc.png)

SPARC tables (`SPARC_Lelli2016c.mrt`, `MassModels_Lelli2016c.mrt`, 175 galaxies) were filtered to $Q\le 2$, $\mathrm{Inc}\ge 30^\circ$, $N_{\rm pts}\ge 5$, and $V_{\max}\le 150\,\text{km s}^{-1}$, yielding **94 fitted dwarfs/low-mass discs** (0 NaN/Inf). Among **56 strict cored galaxies** ($n\ge 0.25$, $\Delta\chi^2\ge 1$, $\chi^2_{\rm red}<5$, $\varepsilon_{\rm eff}\le 1$):
- Median $\varepsilon_{\rm eff}=0.00781$ (`0.78%`), IQR $[0.00342, 0.01358]$, mean $0.01095$ (all cored with $\varepsilon\le 1$, $N=63$: median $0.0068$, IQR $[0.0032, 0.0121]$).
- Stellar $M/L_{3.6}$ sensitivity: $M/L=0.4\to$ med $0.92\%$ ($N=55$); $M/L=0.5\to 0.78\%$ ($N=56$); $M/L=0.7\to 0.47\%$ ($N=61$).
- $\Delta W_{\rm bar-DM}/\Delta W_{\rm DM}$: median **$0.3484$** (IQR $[0.2635, 0.6436]$), max **$2.4444$** (`UGC07577`).

### Table 2: Static Critical Stellar Mass $M_{\star,\rm crit}\,[M_\odot]$ ($\eta=1.8$, Chabrier IMF, DM14 $c(M,z)$ with $c\ge 3.5$)

| $M_{200}$ | `2601.13868` Bkt ($\varepsilon=1\%$) | `cNFW` $n=0.25$ ($z=0,1\%$) | `cNFW` $n=0.5$ ($z=0,1\%$) | `cNFW` $n=1.0$ ($z=0,1\%$) | `cNFW` $n=0.5$ ($z=0,5\%$) | `cNFW` $n=0.5$ ($z=6,1\%$) | `cNFW` $n=0.5$ ($c\pm 2\sigma$) | `cNFW` $n=0.5$ (no $\Delta W_{\rm bar-DM}$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $10^7$ | $1.26\times10^3$ | $22.3$ | $40.8$ | $87.1$ | $10.0^*$ | $213$ | $[10.0^*, 391]$ | $40.8$ |
| $10^8$ | $5.41\times10^4$ | $189$ | $803$ | $2.66\times10^3$ | $34.3$ | $1.79\times10^4$ | $[30.4, 1.29\times10^4]$ | $801$ |
| $10^9$ | $2.29\times10^6$ | $5.02\times10^3$ | $2.30\times10^4$ | $8.15\times10^4$ | $352$ | $1.43\times10^6$ | $[217, 4.30\times10^5]$ | $2.29\times10^4$ |
| $10^{10}$ | $9.59\times10^7$ | $1.35\times10^5$ | $6.66\times10^5$ | $2.56\times10^6$ | $8.50\times10^3$ | $1.15\times10^8$ | $[5.76\times10^3, 1.46\times10^7]$ | $6.56\times10^5$ |
| $10^{11}$ | $3.96\times10^9$ | $3.72\times10^6$ | $2.03\times10^7$ | $8.80\times10^7$ | $2.11\times10^5$ | $1.32\times10^{10}$ | $[1.65\times10^5, 5.56\times10^8]$ | $1.91\times10^7$ |

$^*$Lower bracket hit the solver floor $M_\star=10\,M_\odot$. Note also that $\eta=1.5$ lowers $M_{\star,\rm crit}(n=0.5, z=0, \varepsilon=1\%)$ to $27.4, 287, 7.57\times10^3, 2.02\times10^5, 5.59\times10^6\,M_\odot$ for $M_{200}=10^7\text{--}10^{11}\,M_\odot$.

---

## 4. Collisionless $N$-Body Validation, Outflow Bursts & Resolution Artifacts

![Impulsive-adiabatic transition, EDGE timing test, and softening artifact](figures/fig2_outflows_and_resolution.png)

### 4.1 Isolation, $N$/$\Delta t$ Convergence & Softening Artifacts (`nbody_suite_results.json` & `supplement_results.json`)

- **Isolated 10 Gyr stability ($M_{200}=10^8, c=20, \epsilon=2\,\text{pc}$):**
  - $N=5\times10^4$ ($\Delta t=2\,\text{Myr}$): $\rho_{150}/\rho_{\rm NFW}=0.9444$, $n=0.035$, $\gamma=1.603$, $\Delta E/|E_0|=1.72\times10^{-3}$ (7.7 s).
  - $N=2\times10^5$ ($\Delta t=2\,\text{Myr}$): $\rho_{150}/\rho_{\rm NFW}=0.9066$, $n=0.013$, $\gamma=1.611$, $\Delta E/|E_0|=4.55\times10^{-4}$ (40.3 s).
  - $N=10^6$ ($\Delta t=4\,\text{Myr}$): $\rho_{150}/\rho_{\rm NFW}=1.0082$, $n=0.000$, $\gamma=1.612$, $\Delta E/|E_0|=7.37\times10^{-4}$ (110.1 s).
  - Exact-shells 2-body granularity: $N=5\times10^4\to n=0.067$ ($\Delta E=2.49\times10^{-3}$); $N=2\times10^5\to n=0.034$ ($\Delta E=1.18\times10^{-3}$).
- **Strong-burst local-recycling convergence ($M_{200}=10^8, M_\star=3\times10^5, \varepsilon_{\rm eff}=0.05, R_{\rm out}=5\,a_g, m_g/M_{200}=0.0577$):**
  - Fixed $N=2\times10^5$, $\Delta t=4, 2, 1, 0.5\,\text{Myr}$: $n=1.300, 0.858, 0.719, 0.762$; $\rho_{150}/\rho_{\rm NFW}=0.2290, 0.3658, 0.3265, 0.3595$; $\Delta E/|E_0|=0.2960, 0.2541, 0.2512, 0.2477$ (**converged to $1.4\%$ in energy, $\pm 0.04$ in $n$ for $\Delta t\le 1\,\text{Myr}$**).
  - Fixed $\Delta t=1\,\text{Myr}$, $N=5\times10^4, 10^5, 2\times10^5$: $n=0.721, 0.840, 0.719$; $\rho_{150}/\rho_{\rm NFW}=0.3888, 0.3363, 0.3265$.
- **Softening artifact (baryon-free 10 Gyr isolated NFW, $N=2\times10^5$):** $\epsilon=2, 10, 30, 80, 150, 300\,\text{pc}\to \rho_{150}/\rho_{\rm NFW}=0.979, 0.893, 0.910, 0.885, 0.751, 0.463$, fake **$n=0.031, 0.026, 0.065, 0.195, 0.429, 0.986$** ($\gamma=1.616\to 0.925$). Any UFD simulation with $\epsilon\gtrsim 100\text{--}150\,\text{pc}$ creates artificial cores without baryonic heating.

### 4.2 Outflow Timescale, Burst Number & EDGE Timing Comparison (`supplement_results.json`)

- **Impulsive→adiabatic sweep ($M_{200}=10^8, M_\star=3\times10^5, \varepsilon=0.05, R_{\rm out}=5\,a_g, t_{\rm orb}=0.225\,\text{Gyr}$):** $\tau/t_{\rm orb}=0.05, 0.15, 0.30, 0.70, 1.50, 4.00\to \rho_{150}/\rho_{\rm NFW}=0.268, 0.389, 0.424, 0.442, 0.539, 0.501$, $n=1.028, 0.721, 0.511, 0.544, 0.544, 0.523$, $\Delta E/|E_0|=0.275, 0.271, 0.239, 0.206, 0.162, 0.162$. *Caveat:* the cycle-duration cap $\tau_b\le 0.35\,\Delta t_{\rm cyc}\approx 0.23\,t_{\rm orb}$ keeps pre-reionization bursts partially impulsive even when $\tau/t_{\rm orb}\ge 0.30$ is requested, producing the plateau at $n\approx 0.52$ while post-reionization cycles turn adiabatic (unlike the uncapped PG12 1-cycle benchmark, which drops to $0$).
- **Burst-number sweep at fixed $M_\star=10^5$ ($R_{\rm out}=R_{200}, \varepsilon=0.02$):** $N_b=1$ ($m_g/M_{200}=0.0258$) $\to n=0.118$; $3$ ($0.0138$) $\to 0.069$; $10$ ($0.0049$) $\to 0.000$; $30$ ($0.0015$) $\to 0.000$ — showing SN energy fragmented into too many weak bursts loses impulsive leverage.
- **EDGE timing sweeps ($R_{\rm out}=5\,a_g, \varepsilon=0.05, M_{\star,\rm post}/M_{\star,\rm pre}\in\{0.05,0.2,1,3,10\}$):**
  - `M1e9_fixMpre3e5_eps005` (fixed $M_{\star,\rm pre}=3\times10^5$, growing $M_{\star,\rm post}$): **$m=-0.121, c=8.01$**, $\rho_{150}/\rho_{\rm NFW}=[1.038, 0.869, 0.869, 0.630, 0.535]$ ($n=[0.00, 0.00, 0.15, 0.24, 0.16]$) — approaching `2407.14579` Eq. (3) (`EDGE1: m=-0.24±0.04, c=8.08`, `EDGE2: m=-0.30±0.04, c=8.32`, combined `m=-0.23±0.03, c=8.13`) once post-reionization bursts lift $m_g/M_{200}=0.009\to 0.027$.
  - `M1e9_fixMtot3e6_eps005` ($m=-0.033, c=8.04$, $m_g/M_{200}=0.047\to 0.025$) and `M1e8_fixMtot3e5_eps005` ($m=+0.005, c=7.47$, $m_g/M_{200}=0.124\to 0.069$): nearly flat, because shifting a fixed $M_\star$ budget later dilutes individual pre-reionization burst masses, demonstrating that EDGE's slope requires growing cumulative post-reionization outflow budget (plus duty cycle and halo growth), not merely delaying a fixed stellar mass.
- *(Note: the earlier `R_out=R_200` EDGE sweeps in `nbody_suite_results.json` yielded $m_g/M_{200}\sim 2\times10^{-4}$ and flat $m\approx 0$; they are superseded by `supplement_results.json` above.)*

### 4.3 Local-Recycling Dynamical Threshold Grid (`grid_v2`, $R_{\rm out}=5\,a_g, N_b=10, z=0$)

| $\varepsilon_{\rm eff}$ | $M_{200}$ | $M_\star\,[M_\odot]$ | $m_g/M_{200}$ | $n_{\rm fit}$ | $\rho(0.015\,R_{200})/\rho_{\rm NFW}$ | $\rho_{150}/\rho_{\rm NFW}$ | $r=150\,\text{pc}$ resolved? |
|---:|---:|---:|---:|---:|---:|---:|:---:|
| 0.0078 | $10^7$ | $10^3, 3\times10^3, 10^4$ | 0.0023, 0.0059, 0.0164 | 0.073, 0.000, 0.062 | 0.952, 0.982, 0.923 | 1.001, 0.918, 0.854 | Yes |
| 0.0078 | $10^8$ | $10^4, 10^5, 3\times10^5$ | 0.0008, 0.0053, 0.0132 | 0.000, 0.000, 0.056 | 0.974, 0.946, 0.919 | 0.972, 0.940, 0.904 | Yes |
| 0.0078 | $10^9$ | $10^5, 10^6, 3\times10^6$ | 0.0003, 0.0017, 0.0043 | 0.025, 0.000, 0.000 | 0.888, 0.984, 0.990 | 0.863, 1.203, 1.237 | Yes (noisy bin) |
| 0.0078 | $10^{10}$ | $3\times10^6, 10^7, 3\times10^7$ | 0.0002, 0.0006, 0.0014 | 0.000, 0.000, 0.000 | 0.920, 0.959, 1.055 | 0.740, 1.197, 1.018 | **No** (extrap.) |
| 0.0500 | $10^7$ | $10^3, 3\times10^3, 10^4$ | 0.0123, **0.0287**, **0.0709** | 0.129, **0.537**, **0.790** | 0.777, **0.649**, **0.203** | 0.781, 0.716, 0.289 | Yes |
| 0.0500 | $10^8$ | $10^4, 10^5, 3\times10^5$ | 0.0043, **0.0254**, **0.0577** | 0.000, **0.309**, **0.922** | 0.959, **0.720**, **0.326** | 0.955, 0.719, 0.324 | Yes |
| 0.0500 | $10^9$ | $10^5, 10^6, 3\times10^6$ | 0.0015, 0.0090, 0.0207 | 0.026, 0.217, 0.156 | 0.970, 0.825, 0.776 | 0.807, 0.750, 1.086 | Yes |
| 0.0500 | $10^{10}$ | $3\times10^6, 10^7, 3\times10^7$ | 0.0013, 0.0032, 0.0074 | 0.000, 0.000, 0.127 | 0.965, 0.861, 0.787 | 1.308, 0.690, 1.386 | **No** (extrap.) |

---

## 5. Minor-Merger Heating Floor & Unified Phase Diagram

![Minor-merger heating and unified phase diagram](figures/fig3_mergers_and_phase_diagram.png)

*(Self-audit note: the initial `experiment_B_mergers` block in `nbody_suite_results.json` is **completely superseded** by `jitter_free_mergers` in `supplement_results.json`. During audit we caught and fixed three bugs: (1) periodic shrinking-sphere centering jitter that produced fake $n=0.522$ on a $q=0$ null halo, (2) a double-subtraction frame bug in `scf_nbody.cpp` that drifted `cx` to $22.6\,\text{kpc}$ at $q=0.20$ and lowered `bound_frac` to $0.483$, and (3) Dutton & Macciò 2014 extrapolation giving $c=1.7\text{--}2.2$ at $z=6$. After keeping exact co-moving cusp coordinates `cx=cvx=0` and applying `-a_cusp` to both DM particles and subhaloes plus $c\ge 3.5$, the `q=0` null gives $n=0.022, c_{\rm off}=0.000000\,\text{kpc}$, and `q=0.20` gives $c_{\rm off}=0.003\,\text{kpc}$, `bound_frac=0.805`.)*

- **Single merger sweep ($M_{200}=10^8, c=20, z=0, r_p=0.05\,R_{200}, t_{\rm end}=6\,\text{Gyr}$):**
  - `q=0.00` (null): $\rho_{150}/\rho_{\rm NFW}=0.9505$, $n=0.022$, $c_{\rm off}=0.000000\,\text{kpc}$, $\Delta E/|E_0|=-6.13\times10^{-4}$.
  - `q=0.01, 0.02, 0.05, 0.10, 0.20`: $\rho_{150}/\rho_{\rm NFW}=0.9460, 0.9163, 0.9154, 0.8833, 0.8759$; **$n=0.000$ for all $q$**; $c_{\rm off}=0.002\text{--}0.007\,\text{kpc}$; `bound_frac` $=0.986\to 0.805$.
- **Subhalo concentration sensitivity ($q=0.10$):** $c_{\rm mult}=0.5, 1.0, 2.0\to \rho_{150}/\rho_{\rm NFW}=0.9052, 0.8833, 0.8425$ ($n=0.000$).
- **3D Hernquist-SCF ($n_{\max}=14, l_{\max}=4$) cross-check ($t_{\rm end}=3\,\text{Gyr}$):** Global energy injection and bound mass match `merge` closely ($q=0.10$: $\Delta E=0.103$ vs. $0.094$, bound $0.985$ vs. $0.979$; $q=0.20$: $\Delta E=0.288$ vs. $0.281$, bound $0.978$ vs. $0.952$; both give $n_{\rm fit}=0.00$). However, because the fixed-origin SCF expansion center cannot track the cusp once it shifts $c_{\rm off}=1.894\,\text{kpc}$ ($2.7\,a_{\rm scf}$, $q=0.10$) and $3.710\,\text{kpc}$ ($5.4\,a_{\rm scf}$, $q=0.20$) off `(0,0,0)`, basis truncation artificially blurs the $<300\,\text{pc}$ cusp ($\rho_{150}/\rho_{\rm NFW}=0.411, 0.169$; $\gamma=0.90, 0.50$).
- **Fakhouri et al. (2010) EPS stochastic ensembles ($N=12$ realizations each, $t_{\rm end}=10\,\text{Gyr}$):**
  - `M1e7_z6` ($c=3.7, z=6$): $n$ med $=0.028$ (IQR $0.022\text{--}0.057$, max $0.077$), $\rho_{150}/\rho_{\rm NFW}$ med $=0.994$ (min $0.952$).
  - `M1e8_z6` ($c=3.7, z=6$): $n$ med $=0.047$ (IQR $0.001\text{--}0.084$, max $0.090$), $\rho_{150}/\rho_{\rm NFW}$ med $=0.968$ (min $0.912$).
  - `M1e9_z6` ($c=3.6, z=6$): $n$ med $=0.066$ (IQR $0.036\text{--}0.105$, max $0.214$), $\rho_{150}/\rho_{\rm NFW}$ med $=0.944$ (min $0.677$; 1 realization had `rho_015R200_over_nfw=NaN` because $0.015\,R_{200}$ lay below the innermost valid bin).
  - `M1e8_z0` ($c=21.2, z=0$): $n$ med $=0.000$ (IQR $0.000\text{--}0.000$, max $0.000$), $\rho_{150}/\rho_{\rm NFW}$ med $=0.997$ (min $0.925$).

---

## 6. Limitations & Weakest Step

1. **No 3D cosmological radiation-hydrodynamics (weakest step):** Our $N$-body suite treats gas as spherical, non-cooling Hernquist outflow cycles parametrized by $(\varepsilon_{\rm eff}, R_{\rm out}, N_b, \tau/t_{\rm orb})$. Thus the threshold is strictly **conditional** on subgrid SN coupling and gas recycling rather than predicted from first-principles multi-phase cooling, H$_2$/metal physics, and cosmological filaments.
2. **Pre-reionization cycle cap in `tau_sweep`:** Capping $\tau_b\le 0.35\,\Delta t_{\rm cyc}$ kept pre-reionization bursts $\le 0.23\,t_{\rm orb}$ when requesting $\tau/t_{\rm orb}\ge 0.30$, explaining the $n\approx 0.52$ plateau.
3. **Fixed-origin truncated `SCF` cusp blur & spherical `merge` symmetry:** `scf3d` blurs the inner cusp once $c_{\rm off}\gtrsim 2\,a_{\rm scf}$, while `merge` suppresses live non-axisymmetric $l\ge 1$ host wakes and subhalo self-gravity deformation (only Chandrasekhar DF + Jacobi stripping + exact cusp-recoil tide).
4. **High-$z$ $c(M,z)$ floor & $M_{200}\ge 10^{10}$ inner-radius resolution:** Holding `DM14` slope at $z_{\rm eff}=\min(z,3.5)$ with $c\ge 3.5$ approximates the high-$z$ upturn; $r=150\,\text{pc}$ is unresolved for $M_{200}\ge 10^{10}\,M_\odot$, where $\rho(0.015\,R_{200})$ is used instead.
5. **SPARC mass modeling:** Fixed $\eta=1.8$, spherical Hernquist baryons, and $M/L_{3.6}=0.5$ (bracketed by $M/L=0.4\text{--}0.7$) introduce modest systematic shifts in $\varepsilon_{\rm eff}$.

---

## 7. Files & Reproduction Command

- `submission/PC-002786/energetics_and_sparc.py` $\to$ `results/energetics_phase_boundary.json`, `results/sparc_corenfw_fits.csv`
- `submission/PC-002786/scf_nbody.cpp` $\to$ `.tmp/PC-002786/scf_nbody`
- `submission/PC-002786/run_suite_and_analyze.py` $\to$ `results/nbody_suite_results.json` (authoritative for `validation_and_convergence` & `nb_sweep`)
- `submission/PC-002786/supplement_pc002786.py` $\to$ `results/supplement_results.json` (authoritative for `local_recycling_outflows` & `jitter_free_mergers`)
- `submission/PC-002786/make_figures.py` $\to$ `figures/fig{1_energetics_and_sparc,2_outflows_and_resolution,3_mergers_and_phase_diagram}.png`

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-002786/energetics_and_sparc.py && \
g++ -O3 -fopenmp -std=c++17 -Wall -Wextra submission/PC-002786/scf_nbody.cpp -o .tmp/PC-002786/scf_nbody && \
OMP_NUM_THREADS=2 python3 -u submission/PC-002786/run_suite_and_analyze.py && \
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -u submission/PC-002786/supplement_pc002786.py && \
OPENBLAS_NUM_THREADS=1 python3 submission/PC-002786/make_figures.py
```
