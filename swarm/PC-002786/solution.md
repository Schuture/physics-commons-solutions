# PC-002786: Minimum Galaxy and Halo Mass Threshold for Baryon-Induced Dark-Matter Core Formation

**Verdict:** `partial` (rigorous conditional phase boundary, converged collisionless $N$-body outflow/merger suite, SPARC calibration, and numerical-artifact quantification; full 3D cosmological radiation-hydrodynamics predicting gas-lifting efficiency $\varepsilon_{\rm gas}$, DM energy-transfer efficiency $\varepsilon_{\rm DM}$, gas-recycling geometry, and burst duty cycle from first principles remains open).

---

## 1. Executive Summary

Using an exact generalized `coreNFW` energetic model including the baryon–dark-matter coupling term $\Delta W_{\rm bar-DM}$ (Mancera Piña et al. 2026, arXiv:2609.25220v3, Eqs. 8–11), empirical calibration on 94 SPARC dwarf/low-mass disc galaxies (Lelli et al. 2016), and a converged C++/OpenMP collisionless $N$-body suite (`scf_nbody.cpp`) spanning outflow bursts, impulsive minor mergers, and resolution/artifact controls, we find **no hard, model-independent lower halo-mass cutoff** enforced purely by collisionless $\Lambda$CDM gravitational dynamics down to $M_{200}=10^7\,M_\odot$. Instead, the apparent threshold is **strongly conditional** on five quantified axes:

1. **Profile and core-size definition (matched-$c(M)$ shifts of 31×–45× or 62×–171× for $n=0.5$, 10.5×–39.5× for $n=1.0$):** At $\varepsilon_{\rm DM}=1\%$ and $z=0$ (Chabrier IMF), comparing a **partial, localized `coreNFW` core** ($n=0.5$, core radius $r_c = 1.8\,r_{1/2} \ll r_B$, including $\Delta W_{\rm bar-DM}$) with a **full global NFW→Burkert transformation** ($r_B = \eta_{\rm BKT} r_s \approx 1.04\text{--}1.11\,r_s$, $\Delta E/|E_{\rm NFW}|\approx 0.090\text{--}0.101$; Shinozaki et al. 2026, arXiv:2601.13868v3) **using the same concentration–mass relation on both sides** lowers $M_{\star,\rm crit}$ by:
   - **Shinozaki et al. (2026) Eq. (9) $c(M)$ on both sides:** **31.2×** at $M_{200}=10^8\,M_\odot$ ($5.41\times10^4 \to 1.73\times10^3\,M_\odot$; full $n=1.0$: $5.15\times10^3\,M_\odot$, **10.5×**) and **44.6×** at $M_{200}=10^{11}\,M_\odot$ ($3.96\times10^9 \to 8.87\times10^7\,M_\odot$; full $n=1.0$: $3.24\times10^8\,M_\odot$, **12.2×**).
   - **Dutton & Macciò (2014) $c(M)$ on both sides:** **62.3×** at $M_{200}=10^8\,M_\odot$ ($5.00\times10^4 \to 803\,M_\odot$; full $n=1.0$: $2.66\times10^3\,M_\odot$, **18.8×**) and **171.2×** at $M_{200}=10^{11}\,M_\odot$ ($3.47\times10^9 \to 2.03\times10^7\,M_\odot$; full $n=1.0$: $8.80\times10^7\,M_\odot$, **39.5×**).
   - The baryon–dark-matter coupling term $\Delta W_{\rm bar-DM} > 0$ does **not** cause this reduction—it slightly **raises** $M_{\star,\rm crit}$ (by $+0.12\text{--}0.16\%$ at $10^8\,M_\odot$ and $+6.4\text{--}10.7\%$ at $10^{11}\,M_\odot$), because lifting dark matter out of the central baryonic potential well costs extra energy.
2. **Formation epoch / concentration (22×–650× shift):** Pre-reionization assembly at $z=6$ (Dutton & Macciò 2014 with high-$z$ floor $c\ge 3.5$) raises $M_{\star,\rm crit}(n=0.5,\varepsilon_{\rm DM}=1\%)$ relative to $z=0$ by **22×** at $10^8\,M_\odot$ ($1.79\times10^4\,M_\odot$), **62×** at $10^9\,M_\odot$ ($1.43\times10^6\,M_\odot$), **172×** at $10^{10}\,M_\odot$ ($1.15\times10^8\,M_\odot$), and **650×** at $10^{11}\,M_\odot$ ($1.32\times10^{10}\,M_\odot$).
3. **Dark-matter energy coupling $\varepsilon_{\rm DM}$ vs. gas-lifting efficiency $\varepsilon_{\rm gas}$:**
   - Across 56 strict cored SPARC dwarfs ($n\ge 0.25$, $\Delta\chi^2\ge 1$, $\chi^2_{\rm red}<5$, $\varepsilon_{\rm DM}\le 1$, $M/L_{3.6}=0.5$, $\eta=1.75$, Chabrier IMF), the empirical median **dark-matter energy gain fraction** is **$\varepsilon_{\rm DM} \equiv E_{\rm core}/E_{\rm SN} = 0.78\%$** (IQR $[0.34\%, 1.36\%]$, mean $1.09\%$; $M/L=0.4\to 0.92\%$, $M/L=0.7\to 0.47\%$), and $\Delta W_{\rm bar-DM}/\Delta W_{\rm DM}$ has median **$0.348$** (IQR $[0.264, 0.644]$, max **$2.444$** for `UGC07577`), while contributing $<0.2\%$ to $M_{\star,\rm crit}$ at ultra-faint scales ($M_\star/M_{200}\lesssim 10^{-5}$).
   - In our 10-cycle spherical-outflow $N$-body tests ($z=0$), each blowout **removes the displaced Hernquist gas potential completely** ($M_{\rm gas}\to 0$); the $5\,a_g$ scale enters **only** in the SN energy-budget calculation that sets the displaced gas mass $m_g$ from a prescribed **gas-lifting efficiency** $\varepsilon_{\rm gas} \equiv E_{\rm lift}/E_{\rm SN}$.
   - Because only $\sim 2\text{--}11\%$ of the gas-lifting work transfers non-adiabatically into the dark-matter halo's total energy $\Delta E_{\rm DM} = E_f - E_0$, setting $\varepsilon_{\rm gas}=0.78\%$ delivered only **$\varepsilon_{\rm DM,net}=0.011\text{--}0.037\%$** across the original 12 grid points (up to $0.065\%$ at the added $(10^{10}, 3\times10^8)$ point; raw $0.029\%$ at $(10^7, 3\times10^3)$ and $0.032\%$ at $(10^8, 10^5)$)—roughly $12\text{--}70\times$ below the SPARC median—leaving all halos cuspy ($n_{\rm fix}\le 0.073$). Similarly, $\varepsilon_{\rm gas}=5\%$ delivered $\varepsilon_{\rm DM,net}=0.21\text{--}0.53\%$ (forming cores $n_{\rm fix}\ge 0.30$ at $(10^7, \ge 3\times10^3)$, $(10^8, \ge 10^5)$, and $(10^9, 10^7)$).
   - **Recalibrated to match the SPARC-median dark-matter energy gain directly ($\varepsilon_{\rm DM,net} \approx 0.78\%$, verified across all 15 points at converged $N=100{,}000, \Delta t=1\,\text{Myr}$ with $\varepsilon_{\rm gas}=7.36\text{--}12.05\%$, achieving $\varepsilon_{\rm DM,net}=0.70\text{--}0.87\%$, median $0.779\%$):** cores ($n_{\rm fix}\ge 0.30$ and $\rho(0.015\,R_{200})/\rho_{\rm NFW}\lesssim 0.72$) **form across all four halo masses $M_{200}=10^7\text{--}10^{10}\,M_\odot$** once single-burst displaced gas reaches $m_g/M_{200}\gtrsim 0.02\text{--}0.03$: at $M_{200}=10^7\,M_\odot$ from $M_\star\ge 10^3\,M_\odot$ ($n_{\rm fix}=0.318$ at $10^3$, $0.601$ at $3\times10^3$ [$\rho_{0.015}/\rho_{\rm NFW}=0.459$], deep expansion $\rho_{0.015}/\rho_{\rm NFW}=0.155, n_{\rm free}=0.779$ at $10^4$), $10^8\,M_\odot$ from $M_\star\ge 10^5\,M_\odot$ ($n_{\rm fix}=0.656, \rho_{0.015}/\rho_{\rm NFW}=0.432$ at $10^5$; $\rho_{0.015}/\rho_{\rm NFW}=0.190, n_{\rm free}=0.501$ at $3\times10^5$), $10^9\,M_\odot$ from $M_\star\ge 3\times10^6\,M_\odot$ ($n_{\rm fix}=0.271$ at $10^6$, $0.592$ at $3\times10^6$ [$\rho_{0.015}/\rho_{\rm NFW}=0.521$], $0.635$ at $10^7$ [$\rho_{0.015}/\rho_{\rm NFW}=0.301$]), and $10^{10}\,M_\odot$ from $M_\star\ge 10^8\,M_\odot$ ($n_{\rm fix}=0.512, \rho_{0.015}/\rho_{\rm NFW}=0.602$ at $10^8$; $n_{\rm fix}=0.533, \rho_{0.015}/\rho_{\rm NFW}=0.466$ at $3\times10^8$).
4. **Impulsive minor-merger heating (zero late SN):** In the jitter-free co-moving cusp frame ($c_{\rm off}\le 7\,\text{pc}$ for single mergers), pure collisionless CDM subhaloes produce **no true `coreNFW` cores**: single $q=0.01\text{--}0.20$ mergers at $r_p=0.05\,R_{200}$ ($M_{200}=10^8, c=20, z=0$) yield $n_{\rm fit}=0.000$ and only a $5\text{--}12\%$ central density dip ($\rho_{150}/\rho_{\rm NFW}=0.946\to 0.876$, vs. $0.951$ null). Across 48 Fakhouri et al. (2010) EPS stochastic histories ($N=12$ each), median $n_{\rm fit}$ is $0.028$ ($10^7, z=6$), $0.047$ ($10^8, z=6$), $0.066$ ($10^9, z=6$, max $0.214$), and $0.000$ ($10^8, z=0$), setting a modest density-suppression floor of median $\rho_{150}/\rho_{\rm NFW}=0.944\text{--}0.997$ (minimum $0.677$ at $10^9, z=6$).
5. **Numerical artifacts that mimic cores:** Force softening $\epsilon=80, 150, 300\,\text{pc}$ in a baryon-free $10^8\,M_\odot$ isolated halo generates fake $n=0.195, 0.429, 0.986$ ($\rho_{150}/\rho_{\rm NFW}=0.885, 0.751, 0.463$); periodic shrinking-sphere centering jitter generated fake $n=0.522$ on a $q=0$ null halo (fixed to $n=0.022, c_{\rm off}=0.000\,\text{kpc}$); and a fixed-origin truncated `SCF` basis ($n_{\max}=14, l_{\max}=4$) artificially blurs the $<300\,\text{pc}$ cusp ($\rho_{150}/\rho_{\rm NFW}=0.411, 0.169$) once the cusp shifts $1.89\text{--}3.71\,\text{kpc}$ ($2.7\text{--}5.4\,a_{\rm scf}$) off-origin while matching global energy injection ($dE_{\rm rel}=0.103$ vs. $0.094$ at $q=0.10$, $0.288$ vs. $0.281$ at $q=0.20$).

---

## 2. Literature Grounding & Exact Benchmarks

All cited equations and numbers below were verified directly against the published arXiv sources:

- **Shinozaki, Mori, Kaneda & Hayashi (2026), arXiv:2601.13868v3:** Burkert enclosed-mass function Eq. (6), matching relation Eqs. (7)–(8), $c_{200}(M_{200})$ Eq. (9), binding-energy factors Eqs. (14)–(17) ($\psi_{\rm BKT}$ cubic fit error `<0.642%` over $8.0<\log_{10}(M_{200}/M_\odot)<13.0$), and SNII yields Eqs. (18)–(20) ($f_{\rm SNII}=7.4217\times10^{-3}$ Salpeter, $12.846\times10^{-3}$ Kroupa, $14.335\times10^{-3}$ Chabrier; $e_{51}=10^{51}\,\text{erg}$).
- **Mancera Piña, Read, Sarrato-Alós & Muni (2026), arXiv:2609.25220v3:** `coreNFW` mass profile $M_{\rm cNFW}(r)=M_{\rm NFW}(r)\tanh^n(r/r_c)$ (Eq. 5), $E_{\rm core}=\Delta W/2$ (Eq. 9), $\Delta W = \Delta W_{\rm DM} + \Delta W_{\rm bar-DM}$ (Eqs. 8, 10–11), with $\Delta W_{\rm bar-DM}=-\int_0^{R_{200}} G M_{\rm bar}(r)[M_{\rm cNFW}(r)-M_{\rm NFW}(r)]r^{-2}\,dr$.
- **Muni, Pontzen et al. (2024/2025), arXiv:2407.14579v2:** Eq. (3) $\log_{10}\rho_{\rm DM}(150\,\text{pc})=m\log_{10}(M_{\star,\rm post}/M_{\star,\rm pre})+c$, giving `EDGE1`: $m=-0.24\pm 0.04$, $c=8.08\pm 0.02$ ($t_{\rm reion}=0.84\,\text{Gyr}$); `EDGE2`: $m=-0.30\pm 0.04$, $c=8.32\pm 0.06$ ($t_{\rm reion}=0.72\,\text{Gyr}$); combined: $m=-0.23\pm 0.03$, $c=8.13\pm 0.03$.
- **Orkney, Read, Rey et al. (2021), arXiv:2101.02688v1:** Reports $30\text{--}300\,\text{pc}$ cores in ultra-faint dwarfs via early gas flows and minor-merger heating competing with cusp replenishment.
- **Sales, Wetzel & Fattahi (2022), arXiv:2206.05295:** Reviews the dwarf-galaxy core-formation challenge and baryonic feedback debate.
- **Dutton & Macciò (2014), MNRAS 441, 3359** (Planck $c_{200}(M_{200},z)$ Table 3) and **Lelli, McGaugh & Schombert (2016), AJ 152, 157** (SPARC 175-galaxy database).

### Table 1: Analytic & Benchmark Verification (`energetics_and_sparc.py`)

| $\log_{10}(M_{200}/M_\odot)$ | $c_{200}$ (S26 Eq. 9) | $\psi_{\rm NFW}$ (Eq. 16) | Quad rel. err | $\psi_{\rm BKT}$ (quad) | Eq. 17 fit err | $\Delta E/|E_{\rm NFW}|$ | $M_{\star,\rm crit}^{\rm Bkt}$ ($\varepsilon_{\rm DM}=1\%$) |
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

![Static energetics, SPARC eps_DM, and baryon-DM energy term](figures/fig1_energetics_and_sparc.png)

SPARC tables (`data/sparc/SPARC_Lelli2016c.mrt`, `data/sparc/MassModels_Lelli2016c.mrt`, 175 galaxies) were filtered to $Q\le 2$, $\mathrm{Inc}\ge 30^\circ$, $N_{\rm pts}\ge 5$, and $V_{\max}\le 150\,\text{km s}^{-1}$, yielding **94 fitted dwarfs/low-mass discs** (fixed $\eta=1.75$, Chabrier IMF, 0 NaN/Inf). Among **56 strict cored galaxies** ($n\ge 0.25$, $\Delta\chi^2\ge 1$, $\chi^2_{\rm red}<5$, $\varepsilon_{\rm DM}\le 1$):
- Median **dark-matter energy gain coupling** $\varepsilon_{\rm DM} \equiv E_{\rm core}/E_{\rm SN} = 0.00781$ (`0.78%`), IQR $[0.00342, 0.01358]$, mean $0.01095$ (all cored with $\varepsilon_{\rm DM}\le 1$, $N=63$: median $0.0068$, IQR $[0.0032, 0.0121]$).
- Stellar $M/L_{3.6}$ sensitivity: $M/L=0.4\to$ med $0.92\%$ ($N=55$); $M/L=0.5\to 0.78\%$ ($N=56$); $M/L=0.7\to 0.47\%$ ($N=61$).
- $\Delta W_{\rm bar-DM}/\Delta W_{\rm DM}$: median **$0.3484$** (IQR $[0.2635, 0.6436]$), max **$2.4444$** (`UGC07577`).

### Table 2A: Matched Concentration–Mass Comparison — Global Burkert vs. Local `coreNFW` ($\varepsilon_{\rm DM}=1\%, z=0, \eta=1.8$, Chabrier IMF)

To separate profile/core-size effects cleanly from concentration–mass ($c(M)$) choices, Table 2A evaluates both the full global NFW→Burkert transformation (core radius $r_B = \eta_{\rm BKT} r_s \approx 1.04\text{--}1.11\,r_s$) and local `coreNFW` flattening ($r_c = 1.8\,r_{1/2}$, both partial $n=0.5$ and full $n=1.0$, with $\Delta W_{\rm bar-DM}$ included) using the **same** $c(M)$ relation on both sides:

| $M_{200}\,[M_\odot]$ | $c_{\rm S26}$ / $c_{\rm DM14}$ | $M_{\star,\rm crit}^{\rm Bkt}$ (S26 / DM14) | $M_{\star,\rm crit}^{\rm cNFW}(n=0.5)$ (S26 / DM14) | Ratio Bkt / `cNFW`($n=0.5$) (S26 / DM14) | Ratio Bkt / `cNFW`($n=1.0$) (S26 / DM14) | $r_c(n=0.5)/r_B$ (S26 / DM14) | $\Delta W_{\rm bar-DM}$ shift on $n=0.5$ (S26 / DM14) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $10^7$ | 28.49 / 26.75 | $1.26\times10^3$ / $1.22\times10^3$ | $47.3$ / $40.8$ | **26.7×** / **29.9×** | 11.0× / 14.0× | 0.40 / 0.38 | $+0.02\%$ / $+0.02\%$ |
| $10^8$ | 24.59 / 21.20 | $5.41\times10^4$ / $5.00\times10^4$ | $1.73\times10^3$ / $803$ | **31.2×** / **62.3×** | 10.5× / 18.8× | 0.37 / 0.27 | $+0.16\%$ / $+0.12\%$ |
| $10^9$ | 20.73 / 16.80 | $2.29\times10^6$ / $2.05\times10^6$ | $7.05\times10^4$ / $2.30\times10^4$ | **32.5×** / **89.4×** | 10.7× / 25.2× | 0.36 / 0.23 | $+0.67\%$ / $+0.46\%$ |
| $10^{10}$ | 17.03 / 13.31 | $9.59\times10^7$ / $8.44\times10^7$ | $2.60\times10^6$ / $6.67\times10^5$ | **36.9×** / **126.6×** | 11.6× / 32.9× | 0.33 / 0.19 | $+2.66\%$ / $+1.68\%$ |
| $10^{11}$ | 13.58 / 10.55 | $3.96\times10^9$ / $3.47\times10^9$ | $8.87\times10^7$ / $2.03\times10^7$ | **44.6×** / **171.2×** | 12.2× / 39.5× | 0.29 / 0.17 | $+10.73\%$ / $+6.41\%$ |

Two key physical takeaways follow directly from Table 2A:
- **Source of the reduction:** The 31–45× (Shinozaki et al. $c$) or 62–171× (Dutton & Macciò $c$) drop arises entirely from comparing a **partial, localized `coreNFW` core** ($n=0.5$, size $r_c = 1.8\,r_{1/2} \approx 0.17\text{--}0.40\,r_B$) against a **full global Burkert transformation** ($r_B \approx 1.04\text{--}1.11\,r_s$). Comparing a full `coreNFW` core ($n=1.0$) of size $1.8\,r_{1/2}$ against Burkert still yields a **10.5×–12.2×** (S26 $c$) or **18.8×–39.5×** (DM14 $c$) reduction due to the smaller core radius $r_c < r_B$. Because `coreNFW` at fixed $r_c(M_\star)$ is much more sensitive to halo concentration than Burkert (whose $r_B \propto R_{200}/c$ scales inversely with $c$), the lower concentrations of Dutton & Macciò (2014) amplify the Burkert/`coreNFW` ratio relative to Shinozaki et al. (2026).
- **Direction of $\Delta W_{\rm bar-DM}$:** Because $\Delta W_{\rm bar-DM} > 0$ represents extra work required to lift dark matter out of the central baryonic potential, including $\Delta W_{\rm bar-DM}$ strictly **raises** $M_{\star,\rm crit}$ (by $+0.02\%$ to $+10.7\%$; last column of Table 2A), never lowers it.

### Table 2B: Static Critical Stellar Mass $M_{\star,\rm crit}\,[M_\odot]$ Sensitivity Sweep (DM14 $c(M,z)$ with $c\ge 3.5$, $\eta=1.8$, Chabrier IMF)

| $M_{200}$ | DM14 Bkt ($\varepsilon_{\rm DM}=1\%$) | `cNFW` $n=0.25$ ($z=0,1\%$) | `cNFW` $n=0.5$ ($z=0,1\%$) | `cNFW` $n=0.5$ ($z=0,0.78\%$) | `cNFW` $n=1.0$ ($z=0,1\%$) | `cNFW` $n=0.5$ ($z=0,5\%$) | `cNFW` $n=0.5$ ($z=6,1\%$) | `cNFW` $n=0.5$ ($c\pm 2\sigma$) | `cNFW` $n=0.5$ (no $\Delta W_{\rm bar-DM}$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $10^7$ | $1.22\times10^3$ | $22.3$ | $40.8$ | $52.2$ | $87.0$ | $10.0^*$ | $213$ | $[10.0^*, 391]$ | $40.8$ |
| $10^8$ | $5.00\times10^4$ | $189$ | $803$ | $1.39\times10^3$ | $2.66\times10^3$ | $34.3$ | $1.79\times10^4$ | $[30.4, 1.29\times10^4]$ | $802$ |
| $10^9$ | $2.05\times10^6$ | $5.02\times10^3$ | $2.30\times10^4$ | $4.07\times10^4$ | $8.16\times10^4$ | $352$ | $1.43\times10^6$ | $[217, 4.30\times10^5]$ | $2.29\times10^4$ |
| $10^{10}$ | $8.44\times10^7$ | $1.35\times10^5$ | $6.67\times10^5$ | $1.22\times10^6$ | $2.56\times10^6$ | $8.50\times10^3$ | $1.15\times10^8$ | $[5.76\times10^3, 1.46\times10^7]$ | $6.56\times10^5$ |
| $10^{11}$ | $3.47\times10^9$ | $3.72\times10^6$ | $2.03\times10^7$ | $3.87\times10^7$ | $8.80\times10^7$ | $2.11\times10^5$ | $1.32\times10^{10}$ | $[1.65\times10^5, 5.56\times10^8]$ | $1.91\times10^7$ |

$^*$Lower bracket hit the solver floor $M_\star=10\,M_\odot$. Note also that $\eta=1.5$ lowers $M_{\star,\rm crit}(n=0.5, z=0, \varepsilon_{\rm DM}=1\%)$ to $27.4, 287, 7.57\times10^3, 2.02\times10^5, 5.59\times10^6\,M_\odot$ for $M_{200}=10^7\text{--}10^{11}\,M_\odot$.

---

## 4. Collisionless $N$-Body Validation, Outflow Bursts & Coupling Recalibration

![Impulsive-adiabatic transition, EDGE timing test, and softening artifact](figures/fig2_outflows_and_resolution.png)

### 4.1 Outflow Model Prescription, Isolation, $N$/$\Delta t$ Convergence & Softening Artifacts

**Explicit gas-removal and coupling definitions:** In `scf_nbody.cpp`, each outflow cycle slowly builds up a central Hernquist gas sphere ($M_{\rm gas}: 0 \to m_g$, scale radius $a_g = r_{1/2}/(1+\sqrt{2})$), holds it briefly, and then **removes the displaced gas component completely** ($M_{\rm gas}: m_g \to 0$) on timescale $\tau_{\rm burst}$. The radius $R_{\rm out} = 5\,a_g$ is **not** a dynamical outer shell in the main grid; it is used solely in `sn_capped_gas_mass_local()` to compute the gravitational lift work $\Delta\Phi_{\rm DM}(a_g\to 5a_g)\,m_g + \frac{G}{2}(a_g^{-1} - (5a_g)^{-1})\,m_g^2 = \varepsilon_{\rm gas}\,E_{\rm SN,burst}$ that sets $m_g$ (capped at $f_b M_{200}$). Thus the input parameter to the $N$-body outflow model is the **gas-lifting efficiency** $\varepsilon_{\rm gas} \equiv E_{\rm lift}/E_{\rm SN}$, whereas the energy actually gained by the dark-matter halo is measured directly from the simulation's initial and final DM energies (`E0`, `Ef`) as
$$\varepsilon_{\rm DM,raw} = \frac{E_f - E_0}{E_{\rm SN}}, \qquad \varepsilon_{\rm DM,net} = \frac{(E_f - E_0) - (E_{f,\rm null} - E_{0,\rm null})}{E_{\rm SN}},$$
where $E_{f,\rm null} - E_{0,\rm null}$ is the isolated zero-burst numerical drift at identical $(M_{200}, c_{200}, N, \Delta t, \epsilon, \text{seed})$ ($\Delta E_{\rm null}/|E_0| = +3.1\times10^{-4}$ to $+9.5\times10^{-4}$ at $N=40{,}000$; $+4\times10^{-5}$ to $+1.8\times10^{-4}$ across all four halo masses at $N=100{,}000, \Delta t=1\,\text{Myr}$).

- **Isolated 10 Gyr stability ($M_{200}=10^8, c=20, \epsilon=2\,\text{pc}$):**
  - $N=5\times10^4$ ($\Delta t=2\,\text{Myr}$): $\rho_{150}/\rho_{\rm NFW}=0.9444$, $n=0.035$, $\gamma=1.603$, $\Delta E/|E_0|=1.72\times10^{-3}$.
  - $N=2\times10^5$ ($\Delta t=2\,\text{Myr}$): $\rho_{150}/\rho_{\rm NFW}=0.9066$, $n=0.013$, $\gamma=1.611$, $\Delta E/|E_0|=4.55\times10^{-4}$.
  - $N=10^6$ ($\Delta t=4\,\text{Myr}$): $\rho_{150}/\rho_{\rm NFW}=1.0082$, $n=0.000$, $\gamma=1.612$, $\Delta E/|E_0|=7.37\times10^{-4}$.
  - Exact-shells 2-body granularity: $N=5\times10^4\to n=0.067$ ($\Delta E=2.49\times10^{-3}$); $N=2\times10^5\to n=0.034$ ($\Delta E=1.18\times10^{-3}$).
- **Strong-burst convergence ($M_{200}=10^8, M_\star=3\times10^5$, gas-lifting efficiency $\varepsilon_{\rm gas}=5\%$, $5\,a_g$ mass cap, $m_g/M_{200}=0.0577$, $\varepsilon_{\rm DM}\approx 0.45\text{--}0.53\%$):**
  - Fixed $N=2\times10^5$, $\Delta t=4, 2, 1, 0.5\,\text{Myr}$: $n=1.300, 0.858, 0.719, 0.762$; $\rho_{150}/\rho_{\rm NFW}=0.2290, 0.3658, 0.3265, 0.3595$; $\Delta E/|E_0|=0.2960, 0.2541, 0.2512, 0.2477$ (**converged to $1.4\%$ in energy, $\pm 0.04$ in $n$ for $\Delta t\le 1\,\text{Myr}$**).
  - Fixed $\Delta t=1\,\text{Myr}$, $N=5\times10^4, 10^5, 2\times10^5$: $n=0.721, 0.840, 0.719$; $\rho_{150}/\rho_{\rm NFW}=0.3888, 0.3363, 0.3265$.
- **Softening artifact (baryon-free 10 Gyr isolated NFW, $N=2\times10^5$):** $\epsilon=2, 10, 30, 80, 150, 300\,\text{pc}\to \rho_{150}/\rho_{\rm NFW}=0.979, 0.893, 0.910, 0.885, 0.751, 0.463$, fake **$n=0.031, 0.026, 0.065, 0.195, 0.429, 0.986$** ($\gamma=1.616\to 0.925$). Any UFD simulation with $\epsilon\gtrsim 100\text{--}150\,\text{pc}$ creates artificial cores without baryonic heating.

### 4.2 Outflow Timescale, Burst Number & EDGE Timing Comparison (`supplement_results.json`)

- **Impulsive→adiabatic sweep ($M_{200}=10^8, M_\star=3\times10^5$, gas-lifting $\varepsilon_{\rm gas}=5\%$, $5\,a_g$ mass cap, $t_{\rm orb}=0.225\,\text{Gyr}$):** $\tau/t_{\rm orb}=0.05, 0.15, 0.30, 0.70, 1.50, 4.00\to \rho_{150}/\rho_{\rm NFW}=0.268, 0.389, 0.424, 0.442, 0.539, 0.501$, $n=1.028, 0.721, 0.511, 0.544, 0.544, 0.523$, $\Delta E/|E_0|=0.275, 0.271, 0.239, 0.206, 0.162, 0.162$ (corresponding to $\varepsilon_{\rm DM,raw}=0.504\%, 0.497\%, 0.437\%, 0.376\%, 0.296\%, 0.297\%$). *Caveat:* the cycle-duration cap $\tau_b\le 0.35\,\Delta t_{\rm cyc}\approx 0.23\,t_{\rm orb}$ keeps pre-reionization bursts partially impulsive even when $\tau/t_{\rm orb}\ge 0.30$ is requested, producing the plateau at $n\approx 0.52$ while post-reionization cycles turn adiabatic (unlike the uncapped PG12 1-cycle benchmark, which drops to $0$).
- **Burst-number sweep at fixed $M_\star=10^5$ ($R_{\rm out}=R_{200}$ mass cap, gas-lifting $\varepsilon_{\rm gas}=2\%$):** $N_b=1$ ($m_g/M_{200}=0.0258$) $\to n=0.118$; $3$ ($0.0138$) $\to 0.069$; $10$ ($0.0049$) $\to 0.000$; $30$ ($0.0015$) $\to 0.000$ — showing SN energy fragmented into too many weak bursts loses impulsive leverage.
- **EDGE timing sweeps (gas-lifting $\varepsilon_{\rm gas}=5\%$, $5\,a_g$ mass cap, delivering $\varepsilon_{\rm DM,raw}\approx 0.42\text{--}0.69\%$; $M_{\star,\rm post}/M_{\star,\rm pre}\in\{0.05,0.2,1,3,10\}$):**
  - `M1e9_fixMpre3e5_eps005` (fixed $M_{\star,\rm pre}=3\times10^5$, growing $M_{\star,\rm post}$): **$m=-0.121, c=8.01$**, $\rho_{150}/\rho_{\rm NFW}=[1.038, 0.869, 0.869, 0.630, 0.535]$ ($n=[0.00, 0.00, 0.15, 0.24, 0.16]$) — approaching `2407.14579` Eq. (3) (`EDGE1: m=-0.24±0.04, c=8.08`, `EDGE2: m=-0.30±0.04, c=8.32`, combined `m=-0.23±0.03, c=8.13`) once post-reionization bursts lift $m_g/M_{200}=0.009\to 0.027$.
  - `M1e9_fixMtot3e6_eps005` ($m=-0.033, c=8.04$, $m_g/M_{200}=0.047\to 0.025$) and `M1e8_fixMtot3e5_eps005` ($m=+0.005, c=7.47$, $m_g/M_{200}=0.124\to 0.069$): nearly flat, because shifting a fixed $M_\star$ budget later dilutes individual pre-reionization burst masses, demonstrating that EDGE's slope requires growing cumulative post-reionization outflow budget (plus duty cycle and halo growth), not merely delaying a fixed stellar mass.
- *(Note: the earlier $R_{\rm out}=R_{200}$ mass-cap EDGE sweeps in `nbody_suite_results.json` yielded $m_g/M_{200}\sim 2\times10^{-4}$ and flat $m\approx 0$; they are superseded by `supplement_results.json` above.)*

### 4.3 Recalibrated Dynamical Threshold Grid: Fixed Gas-Lifting $\varepsilon_{\rm gas}$ vs. Energy-Matched $\varepsilon_{\rm DM} \approx 0.78\%$ (`recalibrated_coupling_grid.json`)

Table 3A reports the fixed gas-lifting efficiency grids ($\varepsilon_{\rm gas}=0.78\%$ and $5\%$, $N_b=10$, $z=0$, displaced gas removed completely with $5\,a_g$ setting $m_g$) together with the **actual dark-matter energy gain** $\varepsilon_{\rm DM,net}$ (and raw $\varepsilon_{\rm DM,raw}$). Table 3B then reports the **recalibrated 15-point grid matched directly on the SPARC-median dark-matter energy gain** $\varepsilon_{\rm DM,net} \approx 0.781\%$ (matched to $0.758\text{--}0.824\%$ via secant root-finding in $\log\varepsilon_{\rm gas}$).

#### Table 3A: Fixed Gas-Lifting Efficiency Grids ($\varepsilon_{\rm gas} = 0.78\%$ and $5\%$, $N=40{,}000$)

| $\varepsilon_{\rm gas}$ | $M_{200}$ | $M_\star\,[M_\odot]$ | $m_g/M_{200}$ | $\varepsilon_{\rm DM,net}$ (raw) [%] | $n_{\rm fix}$ ($r_c=1.8\,r_{1/2}$) | $\rho(0.015\,R_{200})/\rho_{\rm NFW}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.78% | $10^7$ | $10^3, 3\times10^3, 10^4$ | 0.0023, 0.0059, 0.0164 | 0.015 (0.026), 0.026 (0.029), 0.034 (0.035) | 0.073, 0.000, 0.062 | 0.952, 0.982, 0.923 |
| 0.78% | $10^8$ | $10^4, 10^5, 3\times10^5$ | 0.0008, 0.0053, 0.0132 | 0.015 (0.059), 0.028 (0.032), 0.037 (0.038) | 0.000, 0.000, 0.056 | 0.974, 0.946, 0.919 |
| 0.78% | $10^9$ | $10^5, 10^6, 3\times10^6, 10^7$ | 0.0003, 0.0017, 0.0043, 0.0116 | 0.027 (0.253$^\dagger$), 0.021 (0.044), 0.026 (0.034), 0.033 (0.035) | 0.025, 0.000, 0.000, 0.000 | 0.888, 0.984, 0.990, 1.115 |
| 0.78% | $10^{10}$ | $3\times10^6, 10^7, 3\times10^7, 10^8, 3\times10^8$ | 0.0002, 0.0006, 0.0014, 0.0038, 0.0093 | 0.023 (0.130$^\dagger$), 0.011 (0.044), 0.024 (0.034), 0.036 (0.039), 0.065 (0.066) | 0.000 (all five) | 0.920, 0.959, 1.055, 1.084, 1.186 |
| 5.00% | $10^7$ | $10^3, 3\times10^3, 10^4$ | 0.0123, **0.0287**, **0.0709** | 0.377 (0.388), 0.410 (0.414), 0.507 (0.508) | 0.129, **0.537**, **0.790** | 0.777, **0.649**, **0.203** |
| 5.00% | $10^8$ | $10^4, 10^5, 3\times10^5$ | 0.0043, **0.0254**, **0.0577** | 0.357 (0.401), 0.416 (0.420), 0.527 (0.528) | 0.000, **0.309**, **0.922** | 0.959, **0.720**, **0.326** |
| 5.00% | $10^9$ | $10^5, 10^6, 3\times10^6, 10^7$ | 0.0015, 0.0090, 0.0207, **0.0507** | 0.318 (0.544$^\dagger$), 0.363 (0.386), 0.384 (0.392), 0.388 (0.390) | 0.026, 0.217, 0.156, **0.528** | 0.970, 0.825, 0.776, **0.412** |
| 5.00% | $10^{10}$ | $3\times10^6, 10^7, 3\times10^7, 10^8, 3\times10^8$ | 0.0013, 0.0032, 0.0074, 0.0183, 0.0412 | 0.212 (0.320), 0.253 (0.285), 0.333 (0.344), 0.349 (0.352), 0.366 (0.367) | 0.000, 0.000, 0.127, 0.062, 0.177 | 0.965, 0.861, 0.787, 0.841, 0.734 |

$^\dagger$At the lowest $M_\star/M_{200}$ points, raw `dE_rel` is comparable to the isolated $N=40{,}000$ drift ($3\text{--}9\times10^{-4}$), so null-subtracted $\varepsilon_{\rm DM,net}$ gives the accurate physical transfer. At the highest-stellar-fraction point $(10^{10}, 3\times10^8)$ ($M_\star/M_{200}=0.03$), a zero-outflow stars-only control shows adiabatic stellar growth alone shifts $K_{\rm DM}+W_{\rm DM}$ by $+0.034\%$ of $E_{\rm SN}$ and contracts $\rho_{0.015}/\rho_{\rm NFW}$ to $1.518$, accounting for the $0.065\%$ entry and $\rho_{0.015}/\rho_{\rm NFW}=1.186$ at $\varepsilon_{\rm gas}=0.78\%$ (while remaining $<4.5\%$ of the $0.804\%$ SN heating in Table 3B).

#### Table 3B: Converged Recalibrated Grid Matched on SPARC-Median Dark-Matter Energy Gain ($N=100{,}000, \Delta t=1.0\,\text{Myr}$, $N_b=10, z=0$)

All 15 grid points were calibrated via secant root-finding in $\log\varepsilon_{\rm gas}$ to target $\varepsilon_{\rm DM,net}=0.781\%$ (matched to $0.758\text{--}0.824\%$ at $N=40{,}000$) and then run across the full grid at converged resolution $N=100{,}000, \Delta t=1.0\,\text{Myr}$ (null drifts $+0.4\text{--}1.8\times 10^{-4}$, yielding $\varepsilon_{\rm DM,net}=0.698\text{--}0.866\%$, median $0.779\%$):

| $M_{200}$ | $M_\star\,[M_\odot]$ | Required $\varepsilon_{\rm gas}$ [%] | $\varepsilon_{\rm DM,net}$ (raw) [%] | $\varepsilon_{\rm DM,net}/\varepsilon_{\rm gas}$ | $m_g/M_{200}$ | $n_{\rm fix}$ ($r_c=1.8\,r_{1/2}$) | $n_{\rm free}$ ($r_{c,\rm free}/r_{c0}$) | $\rho(0.015\,R_{200})/\rho_{\rm NFW}$ | $\rho_{150}/\rho_{\rm NFW}$ | $\varepsilon_{\rm core,fit}$ [%] |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $10^7$ | $10^3$ | 8.92% | 0.832 (0.834) | 9.3% | 0.0194 | **0.318** | 0.179 (4.8×) | **0.722** | 0.757 | 0.109% |
| $10^7$ | $3\times10^3$ | 7.80% | 0.754 (0.755) | 9.7% | 0.0400 | **0.601** | **0.331** (4.9×) | **0.459** | 0.571 | 0.097% |
| $10^7$ | $10^4$ | 7.45% | 0.781 (0.782) | 10.5% | 0.0933 | 0.000$^\ddagger$ | **0.779** (14.7×) | **0.155** | **0.132** | — |
| $10^8$ | $10^4$ | 8.58% | 0.698 (0.704) | 8.1% | 0.0068 | 0.000 | 0.051 (6.3×) | 0.887 | 0.886 | 0.000% |
| $10^8$ | $10^5$ | 8.09% | 0.781 (0.782) | 9.7% | 0.0362 | **0.656** | **0.373** (3.7×) | **0.432** | 0.433 | 0.107% |
| $10^8$ | $3\times10^5$ | 7.36% | 0.767 (0.768) | 10.4% | 0.0754 | 0.000$^\ddagger$ | **0.501** (14.0×) | **0.190** | **0.187** | — |
| $10^9$ | $10^5$ | 10.02% | 0.714 (0.758) | 7.1% | 0.0028 | 0.032 | 0.012 (39.3×) | 0.897 | 0.907 | 0.039% |
| $10^9$ | $10^6$ | 9.50% | 0.810 (0.814) | 8.5% | 0.0149 | 0.271 | 0.110 (3.7×) | 0.745 | 0.826 | 0.101% |
| $10^9$ | $3\times10^6$ | 8.52% | 0.750 (0.751) | 8.8% | 0.0308 | **0.592** | **0.341** (3.0×) | **0.521** | 0.590 | 0.110% |
| $10^9$ | $10^7$ | 8.10% | 0.779 (0.780) | 9.6% | 0.0707 | **0.635** | **0.365** (13.0×) | **0.301** | **0.353** | 0.062% |
| $10^{10}$ | $3\times10^6$ | 12.05% | 0.866 (0.880) | 7.2% | 0.0027 | 0.000 | 0.051 (5.8×) | 0.907 | 1.080 | 0.000% |
| $10^{10}$ | $10^7$ | 10.27% | 0.762 (0.766) | 7.4% | 0.0058 | 0.119 | 0.063 (4.3×) | 0.739 | 0.659$^*$ | 0.085% |
| $10^{10}$ | $3\times10^7$ | 9.54% | 0.779 (0.781) | 8.2% | 0.0123 | 0.185 | 0.080 (4.1×) | 0.735 | 1.065$^*$ | 0.079% |
| $10^{10}$ | $10^8$ | 9.16% | 0.734 (0.735) | 8.0% | 0.0286 | **0.512** | **0.311** (2.2×) | **0.602** | 1.071 | 0.113% |
| $10^{10}$ | $3\times10^8$ | 10.04% | 0.804 (0.804) | 8.0% | 0.0665 | **0.533** | 0.169 (12.4×) | **0.466** | 0.845$^*$ | 0.074% |

$^\ddagger$At the two most violently heated points—$(10^7, 10^4)$ ($\Delta E/|E_0|=0.61$) and $(10^8, 3\times10^5)$ ($\Delta E/|E_0|=0.42$)—complete gas removal expands the halo far beyond $r_{c0}=1.8\,r_{1/2}$ ($\rho(0.015\,R_{200})/\rho_{\rm NFW}=0.155$ and $0.190$, an $81\text{--}85\%$ central density drop). Because the conserved-mass `coreNFW` template at rigidly fixed $r_c=1.8\,r_{1/2}$ places a pileup overshoot ($\rho/\rho_{\rm NFW}\approx 1.18$) at $r\approx 1.4\,r_{c0}$ where the actual halo is depleted, the 1-parameter fixed-$r_c$ fit breaks down ($\chi^2_{\rm red}=723$ and $403$) and spuriously collapses to $n_{\rm fix}=0$; both direct inner density suppression and the 2-parameter free-$(n,r_c)$ fit ($n_{\rm free}=0.779$ and $0.501$) confirm deep cores. $^*$Points where $r=150\,\text{pc}$ lies below the innermost resolved bin at $M_{200}=10^{10}\,M_\odot$, so $\rho(0.015\,R_{200})/\rho_{\rm NFW}$ is the authoritative resolved metric throughout.

- **Resolution & timestep convergence ($N=40{,}000, \Delta t=1.5\text{--}2.0\,\text{Myr}$ vs. Table 3B $N=100{,}000, \Delta t=1.0\,\text{Myr}$):** At the four mass-scale core transitions, $\rho(0.015\,R_{200})/\rho_{\rm NFW}$ agrees to $\le 0.02$: $(10^7, 3\times10^3)$ $0.458$ vs. $0.459$ ($n_{\rm fix}=0.846\to 0.601$), $(10^8, 10^5)$ $0.425$ vs. $0.432$ ($0.793\to 0.656$), $(10^9, 3\times10^6)$ $0.540$ vs. $0.521$ ($0.885\to 0.592$), and $(10^{10}, 10^8)$ $0.618$ vs. $0.602$ ($0.421\to 0.512$). As seen in Section 4.1, $\Delta t=1.5\text{--}2.0\,\text{Myr}$ slightly overestimates $n_{\rm fix}$ relative to converged $\Delta t=1.0\,\text{Myr}$, making Table 3B the authoritative converged grid.
- **Total DM heating vs. local `coreNFW` binding energy:** Even when the halo as a whole absorbs $\varepsilon_{\rm DM}\approx 0.78\%$ of $E_{\rm SN}$, the binding energy of the fitted fixed-$r_c$ `coreNFW` core is only $\varepsilon_{\rm core,fit}\approx 0.06\text{--}0.11\%$ ($7\text{--}12\times$ smaller), because impulsive blowouts distribute heating out to $r\sim 3\text{--}14\,r_{c0}$ rather than confining all energy inside $1.8\,r_{1/2}$. This also explains why dynamical $N$-body core onset requires higher $M_\star$ than the idealized static `coreNFW` lower bound in Table 2B.
- **Four-mass diagnostic — complete gas removal vs. strictly continuous mass-conserving $a_g \leftrightarrow 5\,a_g$ redistribution:** Retaining the displaced mass $m_g$ in a strictly continuous Hernquist reservoir at $5\,a_g$ (adiabatic $1.0\,\text{Gyr}$ turn-on and $1.2\,\text{Gyr}$ turn-off, with $M_{\rm in}(t)+M_{\rm out}(t)=m_g$ conserved across all 10 cycles and inter-cycle gaps with zero step jumps in `recalibrate_coupling.py`) preserves the exterior monopole potential at $r\gtrsim 5\,a_g$ and reduces $\varepsilon_{\rm DM,net}$ by **$57\text{--}62\%$** at fixed $\varepsilon_{\rm gas}$ ($N=40{,}000$):
  - $(10^7, 3\times10^3, \varepsilon_{\rm gas}=7.80\%)$: $\varepsilon_{\rm DM,net}=0.300\%$ vs. $0.789\%$ ($-62.0\%$), $n_{\rm fix}=0.425$ vs. $0.846$, $\rho_{0.015}/\rho_{\rm NFW}=0.747$ vs. $0.458$.
  - $(10^8, 10^5, \varepsilon_{\rm gas}=8.09\%)$: $\varepsilon_{\rm DM,net}=0.330\%$ vs. $0.773\%$ ($-57.4\%$), $n_{\rm fix}=0.374$ vs. $0.793$, $\rho_{0.015}/\rho_{\rm NFW}=0.683$ vs. $0.425$.
  - $(10^9, 3\times10^6, \varepsilon_{\rm gas}=8.52\%)$: $\varepsilon_{\rm DM,net}=0.305\%$ vs. $0.783\%$ ($-61.0\%$), $n_{\rm fix}=0.247$ vs. $0.885$, $\rho_{0.015}/\rho_{\rm NFW}=0.732$ vs. $0.540$.
  - $(10^{10}, 10^8, \varepsilon_{\rm gas}=9.16\%)$: $\varepsilon_{\rm DM,net}=0.324\%$ vs. $0.793\%$ ($-59.1\%$), $n_{\rm fix}=0.076$ vs. $0.421$, $\rho_{0.015}/\rho_{\rm NFW}=0.853$ vs. $0.618$.
  When $\varepsilon_{\rm gas}$ is raised to $17.91\%, 20.87\%, 19.28\%, 20.69\%$ ($m_g/M_{200}=0.071, 0.069, 0.054, 0.050$) so the continuous $5\,a_g$ runs themselves match $\varepsilon_{\rm DM,net}\approx 0.78\%$ ($0.771\%, 0.836\%, 0.797\%, 0.766\%$ at $N=40{,}000$; zero-burst adiabatic ramp null controls contribute only $+0.027\text{--}0.047\%$ with $n_{\rm fix}=0.000$), all four halo masses still form cores: $n_{\rm fix}=0.940, 0.832, 0.916, 0.364$ ($\rho_{0.015}/\rho_{\rm NFW}=0.397, 0.389, 0.490, 0.656$), confirmed at converged $N=100{,}000, \Delta t=1.0\,\text{Myr}$ ($\varepsilon_{\rm DM,net}=0.703\%, 0.771\%, 0.755\%, 0.752\%$; **$n_{\rm fix}=0.589, 0.584, 0.385, 0.340$**, $\rho_{0.015}/\rho_{\rm NFW}=0.508, 0.491, 0.537, 0.656$).
- **SPARC IQR dynamical threshold bracket ($N=50{,}000, \Delta t=1.0\,\text{Myr}$):** Varying $\varepsilon_{\rm DM}$ across the empirical SPARC interquartile range $[0.34\%, 1.36\%]$ shifts the core-formation threshold by $\sim 3\text{--}10\times$ in $M_\star$:
  - At the **25th percentile ($\varepsilon_{\rm DM,raw}=0.347\text{--}0.385\%, \varepsilon_{\rm gas}=4.5\text{--}5.0\%$)**, the median-threshold points $(10^7, 3\times10^3)$, $(10^8, 10^5)$, and $(10^9, 3\times10^6)$ drop just below $n=0.30$ ($n_{\rm fix}=0.275, 0.289, 0.183$; $\rho_{0.015}/\rho_{\rm NFW}=0.691, 0.725, 0.743$).
  - At the **75th percentile ($\varepsilon_{\rm DM,raw}=1.24\text{--}1.49\%, \varepsilon_{\rm gas}=12.5\text{--}14.0\%$)**, previously sub-threshold halos cross cleanly into cores at $(10^7, 10^3)$ ($n_{\rm fix}=0.619, \rho_{0.015}/\rho_{\rm NFW}=0.590$), $(10^8, 10^4)$ ($n_{\rm fix}=0.404, 0.735$), and $(10^9, 10^6)$ ($n_{\rm fix}=0.445, 0.654$), while $(10^{10}, 3\times10^7)$ remains below threshold ($n_{\rm fix}=0.204, 0.753$, $m_g/M_{200}=0.0164$).

---

## 5. Minor-Merger Heating Floor & Unified Phase Diagram

![Minor-merger heating and unified phase diagram](figures/fig3_mergers_and_phase_diagram.png)

*(Audit note: the earlier `experiment_B_mergers` block in `nbody_suite_results.json` is superseded by `jitter_free_mergers` in `supplement_results.json`, after fixing periodic shrinking-sphere centering jitter, a double-subtraction frame bug in `scf_nbody.cpp`, and enforcing the high-$z$ floor $c\ge 3.5$. In the co-moving cusp frame, the `q=0` null gives $n=0.022, c_{\rm off}=0.000000\,\text{kpc}$, and `q=0.20` gives $c_{\rm off}=0.003\,\text{kpc}$, `bound_frac=0.805`.)*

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

1. **No 3D cosmological radiation-hydrodynamics (weakest step):** Our $N$-body suite treats gas as spherical, non-cooling Hernquist outflow cycles parametrized by $(\varepsilon_{\rm gas}, N_b, \tau/t_{\rm orb})$, removing the displaced gas completely ($M_{\rm gas}\to 0$) while using $5\,a_g$ only to set $m_g$. Thus the threshold is strictly **conditional** on subgrid SN coupling and burst parameters rather than predicted from first-principles multi-phase cooling, H$_2$/metal chemistry, and cosmological filaments.
2. **Pre-reionization cycle cap in `tau_sweep`:** Capping $\tau_b\le 0.35\,\Delta t_{\rm cyc}$ kept pre-reionization bursts $\le 0.23\,t_{\rm orb}$ when requesting $\tau/t_{\rm orb}\ge 0.30$, explaining the $n\approx 0.52$ plateau.
3. **Fixed-$r_c$ `coreNFW` breakdown at large $\Delta E/|E_0|$:** When $\Delta E/|E_0|\gtrsim 0.4$, the expanded core exceeds $r_{c0}=1.8\,r_{1/2}$ and fixed-$r_c$ fits fail ($\chi^2_{\rm red}>140$); free-$(n,r_c)$ fits and direct density ratios $\rho(0.015\,R_{200})/\rho_{\rm NFW}$ are therefore reported alongside $n_{\rm fix}$.
4. **Fixed-origin truncated `SCF` cusp blur & spherical `merge` symmetry:** `scf3d` blurs the inner cusp once $c_{\rm off}\gtrsim 2\,a_{\rm scf}$, while `merge` suppresses live non-axisymmetric $l\ge 1$ host wakes and subhalo self-gravity deformation (only Chandrasekhar DF + Jacobi stripping + exact cusp-recoil tide).
5. **High-$z$ $c(M,z)$ floor & $M_{200}\ge 10^{10}$ inner-radius resolution:** Holding `DM14` slope at $z_{\rm eff}=\min(z,3.5)$ with $c\ge 3.5$ approximates the high-$z$ upturn; $r=150\,\text{pc}$ is unresolved for $M_{200}\ge 10^{10}\,M_\odot$, where $\rho(0.015\,R_{200})$ is used instead.
6. **SPARC mass modeling:** Fixed $\eta=1.75$, spherical Hernquist baryons, and $M/L_{3.6}=0.5$ (bracketed by $M/L=0.4\text{--}0.7$) introduce modest systematic shifts in $\varepsilon_{\rm DM}$.

---

## 7. Files & Reproduction Command

- `README.md` — concise summary matching `solution.md`
- `data/sparc/{SPARC_Lelli2016c.mrt,MassModels_Lelli2016c.mrt}` — bundled public SPARC tables (Lelli et al. 2016)
- `energetics_and_sparc.py` $\to$ `results/energetics_phase_boundary.json`, `results/sparc_corenfw_fits.csv`
- `scf_nbody.cpp` — C++/OpenMP collisionless $N$-body solver (logs exact `E0`, `Ef`, `dE_rel`, density profile)
- `run_suite_and_analyze.py` $\to$ `results/nbody_suite_results.json` (authoritative for `validation_and_convergence` & `nb_sweep`)
- `supplement_pc002786.py` $\to$ `results/supplement_results.json` (authoritative for `strong_convergence`, `tau_sweep`, `edge_timing_v2` & `jitter_free_mergers`)
- `recalibrate_coupling.py` $\to$ `results/recalibrated_coupling_grid.json` (authoritative for exact $\varepsilon_{\rm DM}$ calibration, 15-point $\varepsilon_{\rm DM}\approx 0.78\%$ matched grid, $N=100{,}000$ convergence checks, and gas-retention diagnostic)
- `make_figures.py` $\to$ `figures/fig{1_energetics_and_sparc,2_outflows_and_resolution,3_mergers_and_phase_diagram}.png`

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 energetics_and_sparc.py && \
mkdir -p .tmp/PC-002786 && \
g++ -O3 -fopenmp -std=c++17 -Wall -Wextra scf_nbody.cpp -o .tmp/PC-002786/scf_nbody && \
OMP_NUM_THREADS=2 python3 -u run_suite_and_analyze.py && \
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -u supplement_pc002786.py && \
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -u recalibrate_coupling.py && \
OPENBLAS_NUM_THREADS=1 python3 make_figures.py
```
