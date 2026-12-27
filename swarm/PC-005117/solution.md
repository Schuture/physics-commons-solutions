# PC-005117: Oxide Exsolution Rate at the Top of Earth's Core and Its Contribution to the Early Geodynamo

## Summary of Findings (Scope-Bounded)

We harmonize published, full-text-accessible first-principles (DFT) and laser-heated diamond-anvil-cell (LHDAC) solubility models for $\mathrm{SiO_2}$, solid B1 $\mathrm{MgO}$, liquid-pyrolite-buffered $\mathrm{MgO}$, and ideal/regular solid-solution ferropericlase $(\mathrm{Mg}_{1-y}\mathrm{Fe}_y)\mathrm{O}$ in liquid $\mathrm{Fe\text{--}Mg\text{--}Si\text{--}O}$ at core–mantle boundary (CMB) pressure ($P \approx 135\text{--}136\ \mathrm{GPa}$, $T \in [3400, 6000]\ \mathrm{K}$) onto a single Gibbs–Duhem-consistent activity framework, and couple the resulting multi-phase stoichiometric precipitation model to a 1D compressible core thermal and entropy evolution ODE solver anchored at the present-day inner-core radius ($r_{\mathrm{ic}}(0) = 1221\ \mathrm{km}$) with **exact bidirectional Fe+O mass conservation** across inner-core freezing and **verified shooting diagnostics** (`shoot_ok`, `T_clamped`, `r_ic_err_km`).

For our **reference Grüneisen-adiabat core** ($\gamma_G = 1.5$, $c_c = 750\ \mathrm{J\,kg^{-1}\,K^{-1}}$, uniform $k(r)=k_{\mathrm{CMB}}$, $E_J \ge 0$, well-mixed bulk-core equilibrium, $Q_{\mathrm{CMB}}(t) = 11 + 2|t|\ \mathrm{TW}$ for $t \in [-4.5, 0]\ \mathrm{Gyr}$, matching Labrosse 2015 / Hirose et al. 2017 / Landeau et al. 2022 benchmarks):

1. **Increase in maximum core thermal conductivity ($\Delta k_{\max}$) for an uninterrupted $\ge 3.4\ \mathrm{Gyr}$ geodynamo (`still_open`):**
   - **Mass-consistent stoichiometric imposed-rate benchmarks (active from $-4.5\ \mathrm{Ga}$, depleting $\mathrm{Mg/Si/O/Fe}$ stoichiometrically with exact residual-liquid buoyancy and reactant-exhaustion cutoff):**
     - Ferropericlase / Deng (2024)-scale rate ($r_{\mathrm{ox}} = 10^{-6}\ \mathrm{K}^{-1}$, $(\mathrm{Mg}_{0.88}\mathrm{Fe}_{0.12})\mathrm{O}$ removed from initial $1\ \mathrm{wt\%\ Mg},\ 5\ \mathrm{wt\%\ O}$; $0.12\ \mathrm{wt\%}$ oxide removed): **$\Delta k_{\max} = +4.4\ \mathrm{W\,m^{-1}\,K^{-1}}$** ($96.1 \to 100.4\ \mathrm{W\,m^{-1}\,K^{-1}}$; $+4.25\ \mathrm{W\,m^{-1}\,K^{-1}}$ at $1\ \mathrm{Mg},\ 3\ \mathrm{O}$).
     - Moderate MgO rate (Du et al. 2019 / Landeau 2022 benchmark, $5 \times 10^{-6}\ \mathrm{K}^{-1}$ $\mathrm{MgO}$ removed from $1\ \mathrm{Mg},\ 5\ \mathrm{O}$; $0.57\ \mathrm{wt\%}$ removed): **$\Delta k_{\max} = +25.1\ \mathrm{W\,m^{-1}\,K^{-1}}$** ($96.1 \to 121.1$; $+23.8$ at $1\ \mathrm{Mg},\ 3\ \mathrm{O}$).
     - High MgO rate (Davies & Greenwood 2021 in press / 2023 book chapter, cited in Wilson et al. 2022 p. 8 & Wilson et al. 2023 p. 2, $1.5 \times 10^{-5}\ \mathrm{K}^{-1}$ $\mathrm{MgO}$ removed from $1.5\ \mathrm{Mg},\ 5\ \mathrm{O}$; $1.58\ \mathrm{wt\%}$ removed): **$\Delta k_{\max} = +68.4\ \mathrm{W\,m^{-1}\,K^{-1}}$** ($96.0 \to 164.3$).
     - Wilson et al. (2022) upper-end **Si-only** precipitation ($1.4\times 10^{-5}\ \mathrm{K}^{-1}$ Si removed from $4.3\ \mathrm{Si},\ 1.1\ \mathrm{O}$; $1.50\ \mathrm{wt\%}$ Si removed, no O consumed): **$\Delta k_{\max} = +60.8\ \mathrm{W\,m^{-1}\,K^{-1}}$** ($83.5 \to 144.2$ with $\alpha_{\mathrm{Si}} = 1.136$; **$+47.4\ \mathrm{W\,m^{-1}\,K^{-1}}$** with Davies 2015 $\alpha_{\mathrm{Si}} = 0.86$). Converting that rate into stoichiometric $\mathrm{SiO_2}$ ($3.0\times 10^{-5}\ \mathrm{K}^{-1}$) in the same $4.3\ \mathrm{Si},\ 1.1\ \mathrm{O}$ core **exhausts all $1.1\ \mathrm{wt\%\ O}$ at $-1.68\ \mathrm{Ga}$** (after $2.06\ \mathrm{wt\%\ SiO_2}$), collapsing $\Delta k_{\max}$ to **$-3.4\ \mathrm{W\,m^{-1}\,K^{-1}}$**.
     - Hirose et al. (2017) $\mathrm{SiO_2}$ rate ($4.0 \times 10^{-5}\ \mathrm{K}^{-1}$ $\mathrm{SiO_2}$, $L_{\mathrm{ox}} = 0$): **$\Delta k_{\max} = +123.3\ \mathrm{W\,m^{-1}\,K^{-1}}$** in a mass-consistent $(2\ \mathrm{Si},\ 5\ \mathrm{O})$ core ($96.0 \to 219.3$; $3.48\ \mathrm{wt\%\ SiO_2}$ removed, leaving $0.41\ \mathrm{Si},\ 3.44\ \mathrm{O}$) and **$+91.4\ \mathrm{W\,m^{-1}\,K^{-1}}$** in a $(5\ \mathrm{Si},\ 3\ \mathrm{O})$ core ($89.2 \to 180.6$; $3.53\ \mathrm{wt\%\ SiO_2}$ removed, leaving $3.67\ \mathrm{Si},\ 1.23\ \mathrm{O}$); adding $\mathrm{SiO_2}$ latent heat ($L_{\mathrm{ox}} = 4.3\ \mathrm{MJ\,kg^{-1}}$) reduces the $(5\ \mathrm{Si},\ 3\ \mathrm{O})$ boost to **$+81.5\ \mathrm{W\,m^{-1}\,K^{-1}}$**.
     - Across mass-consistent parameter sensitivities ($(5\ \mathrm{Si},\ 3\ \mathrm{O})$, $4\times 10^{-5}\ \mathrm{K}^{-1}$ $\mathrm{SiO_2}$ active from $-4.5\ \mathrm{Gyr}$): $\Delta k_{\max}$ spans **$+57.7$** (low-CMB radial $k(r)$ profile) to **$+212.9\ \mathrm{W\,m^{-1}\,K^{-1}}$** (Davies 2015 constant $\alpha_c = 10^{-5}\ \mathrm{K}^{-1}$, $c_c = 800\ \mathrm{J\,kg^{-1}\,K^{-1}}$ adiabat), and **$+140.2$** at constant $Q_{\mathrm{CMB}}=15\ \mathrm{TW}$ vs **$+81.7$** at constant $8\ \mathrm{TW}$.
     - *Hypothetical constant-composition (non-depleting) rate-sensitivity comparison:* Holding core composition fixed at $5\ \mathrm{wt\%\ O}$ with $0\ \mathrm{Si},\ 0\ \mathrm{Mg}$ (removing no elements despite implying $3.43\ \mathrm{wt\%\ SiO_2}$ = $1.61\ \mathrm{wt\%\ Si} + 1.83\ \mathrm{wt\%\ O}$ at $4\times 10^{-5}\ \mathrm{K}^{-1}$, or $0.12\ \mathrm{wt\%}$ fp at $10^{-6}\ \mathrm{K}^{-1}$) gives hypothetical rate-sensitivity values of **$+4.8$** ($10^{-6}\ \mathrm{K}^{-1}$) and **$+154.7\ \mathrm{W\,m^{-1}\,K^{-1}}$** ($4\times 10^{-5}\ \mathrm{K}^{-1}$; $+126.6$ at fixed $3\ \mathrm{wt\%\ O}$). Those values do **not** apply to the stated core composition because omitting O depletion artificially preserves present-day inner-core compositional entropy $E_g(0)$ and inflates inner-core age ($1.23$ vs $0.97\ \mathrm{Gyr}$).
   - **Critical onset-time bottleneck in coupled stoichiometric ODEs (not captured by static pre-ICN formulas):**
     In a $3.4\ \mathrm{Gyr}$ uninterrupted-dynamo criterion, $\Delta k_{\max}$ behaves as a **razor-sharp step function** of whether saturation temperature $T_{\mathrm{sat}}$ exceeds $T_{\mathrm{CMB}}(-3.4\ \mathrm{Gyr})$:
     - `H17_S` ($2\ \mathrm{Si}, 5\ \mathrm{O}$, $T_{\mathrm{sat}} = 4551\ \mathrm{K}$, onset $-3.00\ \mathrm{Gyr}$): **$\Delta k_{\max} = +15.6\ \mathrm{W\,m^{-1}\,K^{-1}}$** ($96.0 \to 111.6$; bottleneck at $-3.00\ \mathrm{Gyr}$ just before $\mathrm{SiO_2}$ saturation).
     - `H17_F` ($5\ \mathrm{Si}, 3\ \mathrm{O}$, $T_{\mathrm{sat}} = 4723\ \mathrm{K}$, onset $-2.48\ \mathrm{Gyr}$): **$\Delta k_{\max} = +11.7\ \mathrm{W\,m^{-1}\,K^{-1}}$** ($89.2 \to 101.0$), vs **$+95.0$** at constant $Q_{\mathrm{CMB}}=8\ \mathrm{TW}$, **$+0.06$ to $+0.10$** at constant $10\text{--}18\ \mathrm{TW}$, and **$+41.7\ \mathrm{W\,m^{-1}\,K^{-1}}$** in the coupled Arrhenius-mantle model (`coupled_mantle_f5`).
     - `H17_R` ($8.5\ \mathrm{Si}, 3\ \mathrm{O}$, $T_{\mathrm{sat}} = 5044\ \mathrm{K}$, onset $-3.53\ \mathrm{Gyr}$): **$\Delta k_{\max} = +86.6\ \mathrm{W\,m^{-1}\,K^{-1}}$** ($88.9 \to 175.4$; bottleneck shifts to the **present day**, $t_{\mathrm{crit}} = 0.00\ \mathrm{Gyr}$).
     - Mass-consistent imposed-rate cliff (`MC_H17_4e-5_2Si5O` with onset cutoff): crossing $4700\ \mathrm{K}$ at $-3.47\ \mathrm{Gyr}$ yields **$+131.5\ \mathrm{W\,m^{-1}\,K^{-1}}$**, whereas a $50\ \mathrm{K}$ drop to $4650\ \mathrm{K}$ (onset $-3.30\ \mathrm{Gyr}$) collapses $\Delta k_{\max}$ to **$+17.5\ \mathrm{W\,m^{-1}\,K^{-1}}$** ($+5.5$ at $4200\ \mathrm{K}$).
     - Coupled MgO/ferropericlase archetypes: `W23_liqpyr` ($1\ \mathrm{Mg}, 5\ \mathrm{O}$) gives **$+2.8\ \mathrm{W\,m^{-1}\,K^{-1}}$**, `W23_B1` gives **$+0.8\ \mathrm{W\,m^{-1}\,K^{-1}}$**, `FP_1Mg_5O` gives **$+0.7\ \mathrm{W\,m^{-1}\,K^{-1}}$**, `Badro16` ($1.5\ \mathrm{Mg}, 5\ \mathrm{O}$) gives **$+18.6\ \mathrm{W\,m^{-1}\,K^{-1}}$**, and `FP_1Mg_2Si_5O` gives **$+15.0\ \mathrm{W\,m^{-1}\,K^{-1}}$** ($+15.7$ at $f_{\mathrm{FeO}}=5$).
   - **Direct coupled-ODE Monte Carlo thermodynamic uncertainty propagation ($N = 1000$, zero lookup-table surrogate; every draw evaluated with the coupled ODE + matched baseline; validated against $\Delta t = 5\ \mathrm{Myr}$ on $N_{\mathrm{val}} = 40$ draws with MAD $\le 0.12\ \mathrm{W\,m^{-1}\,K^{-1}}$):**
     - `H17_F` $\mathrm{SiO_2}$ ($5\ \mathrm{Si}, 3\ \mathrm{O}$): **median $\Delta k_{\max} = 11.5\ [0.0,\ 73.9]\ \mathrm{W\,m^{-1}\,K^{-1}}$** (p16–p84; 95% bootstrap CI on median $[10.5, 12.7]$; p05–p95 $[-2.5, 88.1]$), with **$P(\Delta k_{\max} \ge 20) = 30.9\%$** and **$P(\Delta k_{\max} \ge 50) = 29.8\%$** (matching the $30.9\%$ of draws with saturation onset $\ge 3.4\ \mathrm{Ga}$ and agreeing directly with the nominal coupled $+11.7\ \mathrm{W\,m^{-1}\,K^{-1}}$).
     - `W23_liqpyr` $\mathrm{MgO}$ ($1\ \mathrm{Mg}, 5\ \mathrm{O}$): **median $2.9\ [1.9,\ 4.3]\ \mathrm{W\,m^{-1}\,K^{-1}}$** (p05–p95 $[1.5, 5.4]$, $P(\ge 20) = 0.0\%$; nominal coupled $+2.8$).
     - `FP_1Mg_5O` $(\mathrm{Mg,Fe})\mathrm{O}$ ($1\ \mathrm{Mg}, 5\ \mathrm{O}$, $f_{\mathrm{FeO}}=1$): **median $0.8\ [0.5,\ 1.4]\ \mathrm{W\,m^{-1}\,K^{-1}}$** (p05–p95 $[-2.8, 11.5]$, $P(\ge 20) = 2.0\%$, $P(\ge 50) = 0.6\%$; nominal coupled $+0.7$).
     - `W23_B1` pure solid B1 $\mathrm{MgO}$ ($1\ \mathrm{Mg}, 5\ \mathrm{O}$): **median $0.9\ [0.7,\ 1.2]\ \mathrm{W\,m^{-1}\,K^{-1}}$** (p05–p95 $[0.6, 1.4]$, $P(\ge 20) = 0.0\%$; nominal coupled $+0.8$).

2. **Scope caveat:** These numbers apply strictly to a 1D well-mixed (or specified-efficiency/diffusive-limit) core without a dynamic basal magma ocean (BMO) energy/mass-exchange solver, without 3D double-diffusive MHD dynamo simulations, and using opened thermodynamic anchors (see Citation & Access Table below; paywalled fits of Badro et al. 2018, Du et al. 2019, Mittal et al. 2020, Helffrich et al. 2020, and Deng 2024 were *not* re-fitted from raw tables). They do **not** establish Earth's true initial core composition or $Q_{\mathrm{CMB}}(t)$ history, nor do they resolve whether Earth's actual core has $k_{\mathrm{CMB}} \approx 50$ or $130\ \mathrm{W\,m^{-1}\,K^{-1}}$.

---

## 1. Sources Opened & Prior-Art Check

All citations used quantitatively come from **opened full texts**; closed-access/bot-gated papers are clearly marked as abstract/metadata/snippet-only and were never bypassed or guessed.

| Reference | DOI / URL | Access Status | How Used Here |
|---|---|---|---|
| **Hirose et al. (2017)**, *Nature* 543, 99–102 | `10.1038/nature21367` (ELSI PDF) | **Full text + ED Table 1 & Fig. 4** | $\mathrm{SiO_2}$ $K_D^{\mathrm{Si}}, K_D^{\mathrm{O}}$, $\varepsilon_{\mathrm{O}}^{\mathrm{O}}=-9.16$, $\varepsilon_{\mathrm{O}}^{\mathrm{Si}}=+7.73$, $\alpha_{\mathrm{SiO_2}}=1.117$, $L_{\mathrm{SiO_2}}=4.3\ \mathrm{MJ\,kg^{-1}}$, Table 1 runs, core benchmark ($P_c=0.054$, $P_{\mathrm{SiO_2}}=0.022$, $T_c=4795\ \mathrm{K}$, $E_k=538\ \mathrm{MJ\,K^{-1}}$) |
| **Badro, Siebert & Nimmo (2016)**, *Nature* 536, 326–328 | `10.1038/nature18594` (PMC4998958 XML) | **Full text** | $\log_{10} K_{\mathrm{Mg}} = 1.23(0.7) - 18816(2600)/T$, $1.1\ \mathrm{wt\%\ MgO}$ at $4100\ \mathrm{K}$ check |
| **Wilson et al. (2022)**, *GRL* 49, e2022GL100692 | `10.1029/2022GL100692` (Oxford ORA PDF) | **Full text** | First ab initio $K_d^{\mathrm{Si}} = 0.50^{+0.10}_{-0.09}$ (5500 K), $0.029^{+0.028}_{-0.014}$ (4500 K) at 124 GPa; p. 4 & Fig. 2 Si-only precipitation rate (see §2.2); p. 8 cites Davies & Greenwood (2021) rates `0, 0.3, 1.5e-5 K^-1` |
| **Wilson et al. (2023)**, *PEPI* 343, 107073 | `10.1016/j.pepi.2023.107073` (UCL 10176993 PDF) | **Full text** | Tables 2 & 3 DFT $\delta\tilde{\mu}_{\mathrm{MgO}}$, $\delta H_{\mathrm{MgO}}$, $\partial\delta\tilde{\mu}/\partial P$, $\partial\delta\tilde{\mu}/\partial T$ for liquid pyrolite (124 GPa, 5500 K) & solid B1 MgO (135 GPa, 4500 K; 364 GPa, 6500 K); $\alpha_{\mathrm{Mg}}=1.12$; p. 2 cites Davies & Greenwood (2023) `0.3-1.5e-5 K^-1`; $^{40}\mathrm{K}$ heating ($2.6\times10^{-15}\ \mathrm{W\,kg^{-1}\,ppm^{-1}}$) |
| **Insixiengmay & Stixrude (2025)**, *EPSL* 654, 119242 | `arXiv:2409.07681v1` (preprint PDF, 12 Sep 2024) | **Full text (arXiv preprint)** | Two-phase DFT on liquid MgO–Fe join: symmetric regular-solution *dissolution* ($W_H = 240\pm 12.01\ \mathrm{kJ\,mol^{-1}}$, $W_S = 26\pm 0.10\ \mathrm{J\,K^{-1}\,mol^{-1}}$, $W_V = 1.3\pm 0.07\ \text{\AA}^3\,\mathrm{mol}^{-1}$ [as printed]; $T_C=7000\ \mathrm{K}$ at $68\ \mathrm{GPa}$, $9000\ \mathrm{K}$ at $172\ \mathrm{GPa}$); rate $<2\times 10^{-5}\ \mathrm{K}^{-1}$ below $5500\ \mathrm{K}$ ($60\ \mathrm{GPa}$) and below $7500\ \mathrm{K}$ ($145\ \mathrm{GPa}$); $dT_C/dP = 24\ \mathrm{K\,GPa^{-1}} > \Gamma = 7\ \mathrm{K\,GPa^{-1}}$ (bottom-up onset). Does *not* compute harmonized Fe–Mg–Si–O $\Delta k_{\max}$. |
| **Landeau et al. (2022)**, *Nat. Rev. Earth Environ.* | NHM Oslo PDF | **Full text** | Eqs. (1)–(8); benchmark pre-ICN limits ($k_{\max}\approx 100$ thermal, $\approx 130$ MgO at $0.5\times10^{-5}\ \mathrm{K}^{-1}$, $\approx 350\ \mathrm{W\,m^{-1}\,K^{-1}}$ $\mathrm{SiO_2}$ at $4\times10^{-5}\ \mathrm{K}^{-1}$) |
| **Hirose, Wood & Vočadlo (2021)**, *Nat. Rev. Earth Environ.* | UCL 10134605 author ms PDF | **Full text** | Review context & open-question framing |
| **Bonnet Gibet & Tosi (2026)**, arXiv:2603.25232v3 | `arXiv:2603.25232` | **Full text** | Tables 1–2 PREM core density polynomials, $k(r)$ low/high-CMB profiles, Alfè et al. (2002) $T_m^{\mathrm{Fe}}(P)$, $\Delta S_{\mathrm{Fe}}(P)$, O partitioning parameters, constant $\alpha_c=10^{-5}$, $c_c=800$ (studies stagnant-to-mobile lid, *not* oxide exsolution) |
| **Deng (2024)**, *GRL* 51, e2024GL109793 | `10.1029/2024GL109793` | **Abstract + NSF PAR snippet only** (Wiley bot gate skipped) | Reported qualitative phase (crystalline Fe-poor ferropericlase, up to 20 wt% FeO at 4000 K) and rates ($1.4\text{--}5.6\times10^{-6}\ \mathrm{K}^{-1}$ at 5000 K $\to$ $0.2\text{--}1.0\times10^{-6}\ \mathrm{K}^{-1}$ at 4000 K) used as comparison benchmarks |
| **Fischer et al. (2015)**, *GCA* 167, 177–194 | via Hirose (2017) ED Table 1 | **Secondary table only** | Low-$P$ $K_D^{\mathrm{O}}$, $\varepsilon_{\mathrm{O}}^{\mathrm{O}}=-7.22$, $\varepsilon_{\mathrm{O}}^{\mathrm{Si}}=-6.5$ sensitivity check |
| **Davies & Greenwood (2021 in press / 2023)**, Wiley *Core-Mantle Coevolution* | via Wilson (2022) p. 8 & Wilson (2023) p. 2 | **Secondary citation only** | MgO precipitation rates `0, 0.3, 1.5e-5 K^-1` (`MC_DG21_1.5e-5_1.5Mg5O`) |
| **Badro et al. (2018)** (`2018GL080405`), **Du et al. (2017, 2019)** (`2017GL075283`, `2019GL083017`), **Mittal et al. (2020)** (`10.1016/j.epsl.2019.116030`), **Helffrich et al. (2020)** (`2020GL089218`), **Zhang et al. (2022)** (`2021GL096749`), **O'Rourke & Stevenson (2016)** (`nature16495`), **O'Rourke et al. (2017)** (`10.1016/j.epsl.2016.10.057`), **Pozzo et al. (2019)** (`PhysRevX.9.041018`) | Publisher pages / OpenAlex metadata | **Abstract/metadata/secondary-citation only** (bot-gated/closed; skipped) | Qualitative reconciliation and published rate ranges cited via Landeau (2022), Wilson (2023), & Insixiengmay & Stixrude (2025) |

**Closest prior quantitative result on `still_open`:** Landeau et al. (2022) reports heuristic pre-ICN limits ($k_{\max}\approx 100$ thermal-only, $\approx 130$ for MgO at $0.5\times10^{-5}\ \mathrm{K}^{-1}$, $\approx 350\ \mathrm{W\,m^{-1}\,K^{-1}}$ for $\mathrm{SiO_2}$ at $4\times10^{-5}\ \mathrm{K}^{-1}$). Insixiengmay & Stixrude (2025, arXiv:2409.07681v1) concludes that pure liquid–liquid MgO exsolution on the MgO–Fe join stays $<2\times 10^{-5}\ \mathrm{K}^{-1}$ below $7500\ \mathrm{K}$ at $145\ \mathrm{GPa}$ (insufficient to meet O'Rourke et al. 2017's threshold) and initiates bottom-up ($dT_C/dP = 24 > 7\ \mathrm{K\,GPa^{-1}}$), without computing $\Delta k_{\max}$ or multi-component Fe–Mg–Si–O competition. No opened 2022–2026 paper harmonizes $\mathrm{SiO_2}$, B1 $\mathrm{MgO}$, liquid-pyrolite $\mathrm{MgO}$, and $(\mathrm{Mg,Fe})\mathrm{O}$ onto a common chemical-potential framework and computes $\Delta k_{\max}$ for an uninterrupted $\ge 3.4\ \mathrm{Gyr}$ dynamo across coupled ODE evolution, onset-time bottleneck, mass-consistent depletion, adiabatic gradient, radiogenic K/U/Th, $Q_{\mathrm{CMB}}(t)$, radial $k(r)$, ohmic threshold, oxide latent heat, and bulk-vs-diffusive transport.

---

## 2. Harmonized Thermodynamic Framework (`thermo_model.py`)

### 2.1 Liquid-Metal Activity Model
For liquid $\mathrm{Fe}_{1-x_{\mathrm{Mg}}-x_{\mathrm{Si}}-x_{\mathrm{O}}}\mathrm{Mg}_{x_{\mathrm{Mg}}}\mathrm{Si}_{x_{\mathrm{Si}}}\mathrm{O}_{x_{\mathrm{O}}}$, we enforce exact Gibbs–Duhem consistency via the quadratic Unified Interaction Parameter Formalism (UIFF; Darken 1967 / Pelton & Bale 1986 / Ma 2001):
$$\frac{G^{\mathrm{ex}}}{nRT} = \frac{1}{2}\sum_{i,j \in \{\mathrm{Mg,Si,O}\}} e_{ij}(T)\,x_i x_j, \qquad e_{ij}(T) = \varepsilon_i^j(T_{\mathrm{ref}})\frac{T_{\mathrm{ref}}}{T}, \quad T_{\mathrm{ref}} = 1873\ \mathrm{K},$$
$$\ln\gamma_{\mathrm{Fe}} = -\frac{1}{2}\sum_{i,j} e_{ij}(T)\,x_i x_j, \qquad \ln\gamma_k = \ln\gamma_{\mathrm{Fe}} + \sum_j e_{kj}(T)\,x_j.$$
- Numerical Gibbs–Duhem check: $\max_k \left|\partial(G^{\mathrm{ex}}/RT)/\partial n_k - \ln\gamma_k\right| = 8.06\times 10^{-11}$.
- Thermodynamic stability (convexity) check at $4000\ \mathrm{K}$ up to $15\ \mathrm{wt\%\ O}$: $\min(\partial\ln a_{\mathrm{O}}/\partial x_{\mathrm{O}}) = +0.087 > 0$.

### 2.2 Extracted Interaction Parameters & Standard-State $K_{\mathrm{sp}}(P,T)$
Holding $(\varepsilon_{\mathrm{O}}^{\mathrm{O}}, \varepsilon_{\mathrm{O}}^{\mathrm{Si}}, \varepsilon_{\mathrm{Si}}^{\mathrm{Si}}) = (-9.16, +7.73, 0.0)$ from Hirose et al. (2017) ED Table 1, weighted least squares on **all six** $\delta\tilde{\mu}_{\mathrm{MgO}}$ DFT points in Wilson et al. (2023) Table 2 (liquid pyrolite, $124\ \mathrm{GPa}$, $5500\ \mathrm{K}$) and Table 3 (solid B1 $\mathrm{MgO}$, $364\ \mathrm{GPa}$, $6500\ \mathrm{K}$) yields:
- $\varepsilon_{\mathrm{Mg}}^{\mathrm{O}} = -37.01 \pm 3.16$ (Fischer 2015 base: $-38.29$) — strongly attractive Mg–O pairing, consistent across $240\ \mathrm{GPa}$, $1000\ \mathrm{K}$, and both phase equilibria.
- $\varepsilon_{\mathrm{Mg}}^{\mathrm{Si}} = -19.54 \pm 9.61$ (Fischer 2015 base: $-9.41$).
- $\Delta\tilde{\mu}^{\circ}_{\mathrm{MgO,liq\text{-}pyr}}(124\ \mathrm{GPa}, 5500\ \mathrm{K}) = 3.684 \pm 0.154\ \mathrm{eV}$, $\Delta H^{\circ} = 6.760\ \mathrm{eV}$, $\Delta S^{\circ} = 0.559\ \mathrm{eV/1000\,K}$.
- $\Delta\tilde{\mu}^{\circ}_{\mathrm{MgO,B1}}(364\ \mathrm{GPa}, 6500\ \mathrm{K}) = 5.363 \pm 0.080\ \mathrm{eV}$, **$\chi^2/\mathrm{dof} = 0.870/2$**.
- **Independent cross-check:** Anchoring solid B1 $\mathrm{MgO}$ to Wilson et al. (2023) Table 3 Row 4 (`Fe147O6`, $135\ \mathrm{GPa}$, $4500\ \mathrm{K}$: $\delta\tilde{\mu} = 4.76\ \mathrm{eV}$, $\delta H = 6.27\ \mathrm{eV}$) gives $\Delta\tilde{\mu}^{\circ}_{\mathrm{B1}}(135, 4500) = 5.050\ \mathrm{eV}$, $\Delta H^{\circ}_{\mathrm{B1}} = 6.560\ \mathrm{eV}$, $\Delta S^{\circ}_{\mathrm{B1}} = 0.336\ \mathrm{eV/1000\,K}$ (matching published $-0.34(11)\ \mathrm{eV/1000\,K}$). Extrapolating to $(364\ \mathrm{GPa}, 6500\ \mathrm{K})$ with the mean $\partial\delta\tilde{\mu}/\partial P = 0.00485\ \mathrm{eV/GPa}$ yields **$5.489\ \mathrm{eV}$** vs **$5.363\ \mathrm{eV}$** fitted ($2.3\%$ agreement over $229\ \mathrm{GPa}$ and $2000\ \mathrm{K}$).

Four candidate solubility products ($a_{\mathrm{sol}} = 1$ at saturation):
1. **$\mathrm{SiO_2}$ (Hirose 2017 ED Table 1):** $\log_{10} K_{\mathrm{sp}}^{\mathrm{SiO_2}} = (1.3 - 13500/T) + 2(0.3009 - 36.8332\,P/T)$. **Benchmark:** reproduces digitized ED Fig. 4 contours ($3500\text{--}5500\ \mathrm{K}$, $135\ \mathrm{GPa}$) to **8.79% relative RMS**.
2. **$\mathrm{SiO_2}$ (Wilson 2022 DFT Van 't Hoff anchor, 124 GPa):** from $K_d^{\mathrm{Si}} = 0.029$ ($4500\ \mathrm{K}$) and $0.50$ ($5500\ \mathrm{K}$) at $x_{\mathrm{O}}=0.02$, we extract $\ln K_{\mathrm{sp}} = 12.12 - 69453/T$ ($\Delta H = 5.98\ \mathrm{eV}$). *Detailed reconciliation with Wilson (2022) p. 4 & Fig. 2:*
   - Even when scaling by $x_{\mathrm{SiO_2}}^{\mathrm{M}} = 0.388$ (pyrolitic silicate at $124\ \mathrm{GPa}$), the raw 2-point DFT $K_d^{\mathrm{Si}}$ predicts $w_{\mathrm{Si}} = 8.33\ \mathrm{wt\%}$ ($3500\ \mathrm{K}$) and $61.37\ \mathrm{wt\%}$ ($4500\ \mathrm{K}$) at $0.61\ \mathrm{wt\%\ O}$ (and $13.09 / 85.09\ \mathrm{wt\%}$ at pure $\mathrm{SiO_2}$ activity $1$), far above Fig. 2 left panel's $1.9\text{--}3.1\ \mathrm{wt\%}$ — confirming this offset is inherent to the 2-point DFT $K_d$ vs the full regression and pushes raw-DFT $T_{\mathrm{sat}}$ for `4.3 Si, 1.1 O` down to $3419\ \mathrm{K}$.
   - In Wilson (2022) p. 4 text, the reported slope at $5000\ \mathrm{K}$ reads `dw_Si^metal/dT = 0.0014 K^-1` (omitting `%`, matching Fig. 2 left-panel chord slope $(5.4 - 1.9\ \mathrm{wt\%})/2500\ \mathrm{K} = 0.0014\ \mathrm{wt\%\,K^{-1}} = 1.4\times 10^{-5}\ \mathrm{K}^{-1}$ mass fraction), and the same paragraph cites `2e-3 - 3e-4 wt.% K^-1` across $0.4\text{--}1\ \mathrm{wt\%\ O}$. However, Fig. 2 right panel's red curve (`This Study`, labeled `×10^-4 K^-1`, also omitting `%`) plots $\sim 6\text{--}8 \times 10^{-4}\ \mathrm{wt\%\,K^{-1}}$ (a factor of $\sim 2$ lower than `0.0014 wt%/K`, close to $M_{\mathrm{Si}}/M_{\mathrm{Fe}} \approx 0.50$).
   - Crucially, Wilson (2022) models **Si-only** precipitation (not $\mathrm{SiO_2}$, where $M_{\mathrm{SiO_2}}/M_{\mathrm{Si}} = 2.14$). Enforcing mass conservation proves why this distinction matters: in a $(4.3\ \mathrm{Si},\ 1.1\ \mathrm{O})$ core, Si-only removal at $1.4\times 10^{-5}\ \mathrm{K}^{-1}$ (`MC_W22_SiOnly_1.4e-5`) removes $1.50\ \mathrm{wt\%\ Si}$ without consuming O ($\Delta k_{\max} = +60.8\ \mathrm{W\,m^{-1}\,K^{-1}}$, or $+47.4$ at $\alpha_{\mathrm{Si}} = 0.86$), whereas equivalent $\mathrm{SiO_2}$ removal ($3.0\times 10^{-5}\ \mathrm{K}^{-1}$, `MC_W22_SiO2_3e-5_4.3_1.1`) exhausts the entire $1.1\ \mathrm{wt\%\ O}$ inventory at $-1.68\ \mathrm{Ga}$ and collapses $\Delta k_{\max}$ to $-3.4\ \mathrm{W\,m^{-1}\,K^{-1}}$.
3. **Liquid-pyrolite $\mathrm{MgO}$ (Wilson 2023 Table 2) vs Badro (2016) Eq. 7:** Badro (2016) reproduces $1.072\ \mathrm{wt\%\ MgO}$ at $4100\ \mathrm{K}$ (published: $1.1\ \mathrm{wt\%}$). Wilson (2023) Table 2 includes $\varepsilon_{\mathrm{Mg}}^{\mathrm{O}} = -37.01$, yielding lower Mg solubility at low O.
4. **Solid B1 Ferropericlase $(\mathrm{Mg}_{1-y}\mathrm{Fe}_y)\mathrm{O}$:**
   $$\frac{a_{\mathrm{Mg}}a_{\mathrm{O}}}{K_{\mathrm{sp}}^{\mathrm{MgO,B1}}\gamma_{\mathrm{MgO}}^{\mathrm{fp}}} + \frac{a_{\mathrm{Fe}}a_{\mathrm{O}}}{K_{\mathrm{sp}}^{\mathrm{FeO,B1}}\gamma_{\mathrm{FeO}}^{\mathrm{fp}}} = 1,$$
   with $K_{\mathrm{sp}}^{\mathrm{FeO,B1}} = f_{\mathrm{FeO}}\,K_D^{\mathrm{O,H17}}\exp\!\left[\frac{\Delta S_m^{\mathrm{FeO}}}{R}\left(1 - \frac{T_m^{\mathrm{FeO}}}{T}\right)\right]$ ($T_m^{\mathrm{FeO}}=4300\ \mathrm{K}$, $\Delta S_m/R=2.0$) and $\alpha_{\mathrm{fp}}(y) = [(1-y)M_{\mathrm{Mg}}\alpha_{\mathrm{Mg}} + M_{\mathrm{O}}\alpha_{\mathrm{O}}]/[(1-y)M_{\mathrm{Mg}} + y M_{\mathrm{Fe}} + M_{\mathrm{O}}]$ ($\alpha_{\mathrm{fp}}(0)=1.112$, $\alpha_{\mathrm{fp}}(0.12)=0.942$).
   In pure $\mathrm{Fe\text{--}Mg\text{--}O}$ ($2\text{--}6\ \mathrm{wt\%\ O}$):
   - $f_{\mathrm{FeO}} = 1.0$: $5000\ \mathrm{K}$ rate = $1.05\text{--}2.16\times 10^{-6}\ \mathrm{K}^{-1}$ (Deng 2024: $1.4\text{--}5.6\times 10^{-6}\ \mathrm{K}^{-1}$); $4000\ \mathrm{K}$ rate = $0.036\text{--}0.089\times 10^{-6}\ \mathrm{K}^{-1}$ ($62.5\text{--}87.7\ \mathrm{wt\%\ FeO}$); pure $\mathrm{FeO}$ saturates near $3768\ \mathrm{K}$ at $5\ \mathrm{wt\%\ O}$ (annotated in `fig2a`).
   - $f_{\mathrm{FeO}} = 5.0$ (calibrated to Deng's FeO content): $4000\ \mathrm{K}$ gives **$16.0\text{--}25.3\ \mathrm{wt\%\ FeO}$** (Deng 2024: up to $20\ \mathrm{wt\%}$), $4000\ \mathrm{K}$ rate = $0.051\text{--}0.183\times 10^{-6}\ \mathrm{K}^{-1}$ (Deng 2024: $0.2\text{--}1.0\times 10^{-6}\ \mathrm{K}^{-1}$), and $5000\ \mathrm{K}$ rate = **$1.18\text{--}2.70\times 10^{-6}\ \mathrm{K}^{-1}$**.
   - Parametric $\mathrm{MgSiO_3}$ check ($\Delta G_{\mathrm{rxn}} \in [-0.5, 0]\ \mathrm{eV/f.u.}$): for $\mathrm{Mg} \ge 0.2\ \mathrm{wt\%}$, solid B1 $(\mathrm{Mg,Fe})\mathrm{O}$ still saturates first ($\ge 5656\ \mathrm{K}$) across all tested compositions (`1.0/2.0/5.0`, `1.0/5.0/3.0`, `0.5/4.0/3.0`, `0.2/6.0/2.0`).

---

## 3. Core Structure & Benchmarks (`core_evolution.py`)

Using PREM density polynomials from Bonnet Gibet & Tosi (2026) Table 1 (sourced from Dziewonski & Anderson 1981 / Davies 2015), our reference `labrosse2015` structure ($\gamma_G = 1.5$, $c_c = 750\ \mathrm{J\,kg^{-1}\,K^{-1}}$, self-consistent Lindemann $T_m^{\mathrm{Fe}} \propto \rho^{2(\gamma_G - 1/3)}$ anchored to $6297\ \mathrm{K}$ at $327.1\ \mathrm{GPa}$) matches opened benchmarks closely:

| Quantity | This Work (`labrosse2015`) | `davies2015` ($\alpha_c=10^{-5}, c_c=800$) | Published Benchmark |
|---|---|---|---|
| $M_{\mathrm{core}}$ (kg) | $1.935\times 10^{24}$ | $1.935\times 10^{24}$ | $1.94\times 10^{24}$ (Bonnet Gibet & Tosi 2026) |
| $P(0)$ / $\rho_{\mathrm{CMB}}$ / $g_{\mathrm{CMB}}$ | $359.1\ \mathrm{GPa}$ / $9903\ \mathrm{kg\,m^{-3}}$ / $10.664\ \mathrm{m\,s^{-2}}$ | same | PREM full-liquid core |
| $P_c$ ($\mathrm{TW\,Gyr\,K^{-1}}$) | **0.0539** | 0.0598 | **0.054** (Hirose et al. 2017) |
| $P_{\mathrm{SiO_2}}$ ($4\times 10^{-5}\ \mathrm{K}^{-1}$, $\alpha=1.117$) | **0.0220** | 0.0220 | **0.022** (Hirose et al. 2017) |
| $T_c$ at $T_{\mathrm{CMB}}=4109\ \mathrm{K}$ | **4819 K** | 4553 K | **4795 K** (Hirose et al. 2017) |
| $E_k$ ($k=100\ \mathrm{W\,m^{-1}\,K^{-1}}$) | **491.7 MJ K$^{-1}$** | 203.8 MJ K$^{-1}$ | **538 MJ K$^{-1}$** (Hirose 2017, variable $k$) |
| $Q_{\mathrm{ad}}$ ($k=100$, $4109\ \mathrm{K}$) | **15.15 TW** | 8.34 TW | **15 TW** (Landeau et al. 2022) |
| Static $Q=15\ \mathrm{TW}, E_J\ge 0$: thermal / MgO ($5\times10^{-6}$) / $\mathrm{SiO_2}$ ($4\times10^{-5}$) | **109.3 / 140.0 / 292.9** | — | **~100 / ~130 / ~350** (Landeau et al. 2022) |

Core energy and entropy equations (Gubbins et al. 2004; Davies 2015; Hirose 2017; Wilson 2023):
$$Q_{\mathrm{CMB}} = Q_s + Q_r + Q_L + Q_g + Q_{\mathrm{ex}} + Q_{L,\mathrm{ex}}, \qquad E_J + k_{\mathrm{CMB}}\tilde{E}_k = E_s + E_r + E_L + E_g + E_{\mathrm{ex}}.$$
**Exact mass conservation across both inner-core freezing and oxide exsolution:** `solve_ic_step` solves $T_a(r_{\mathrm{ic}})=T_m(r_{\mathrm{ic}}, x_{\mathrm{O},l}(r_{\mathrm{ic}}))$ simultaneously with exact bidirectional Fe and O conservation between outer and inner core (`int_rho_sol_cum`). For both coupled thermodynamic runs and mass-consistent imposed-rate runs (`fixed_exsol_stoich`), precipitated oxides are subtracted stoichiometrically from `m_liq` (halting automatically if any reactant is exhausted) and residual-liquid buoyancy is computed consistently as $\delta\rho/\rho = -\sum_{i\in\{\mathrm{Mg,Si,O}\}} \alpha_i \delta w_i$. Energy conservation holds to $\le 3.5\times 10^{-16}$ max relative error. Each exsolving run is compared to a **matched non-exsolving control** starting from the exact post-initial-dump core composition `(w_Mg, w_Si, w_O)`.

---

## 4. Phase Saturation Order, Exsolution Rates, Buoyancy, and $\Delta k_{\max}$

### 4.1 Phase Saturation Map & Composition Space (`fig1_phase_saturation.png`, `phase_grid.csv`)
![Phase saturation order, saturation temperatures, and ODE Delta k_max map](fig1_phase_saturation.png)

- **180-row 3D grid (`phase_grid.csv`, explicit `shoot_ok_fp`, `shoot_ok_no`, `T0_fp_K`, `T0_no_K`, `T_clamped` flags):**
  - **All 72/72 ODE cells** across the $\mathrm{Mg} = 0$ (36/36) and $\mathrm{Mg} = 1.0\ \mathrm{wt\%}$ (36/36) slices now converge with `shoot_ok = 1` and `T_clamped = 0` (using matched initial-composition no-exsolution baselines).
  - When $\mathrm{Mg} = 0$: $\mathrm{SiO_2}$ saturates first in **29/36** compositions under Hirose (2017), and **9/36** give $\Delta k_{\max} \ge 20\ \mathrm{W\,m^{-1}\,K^{-1}}$.
  - When $\mathrm{Mg} = 1.0\ \mathrm{wt\%}$: solid B1 $(\mathrm{Mg,Fe})\mathrm{O}$ saturates first ($\ge 5863\text{--}6000\ \mathrm{K}$) in **36/36** compositions under both H17 and W22, rapidly precipitating $>95\%$ of initial Mg (if equilibrium holds) before $4500\ \mathrm{K}$; $\mathrm{SiO_2}$ precipitates second upon further cooling. Exactly **9/36** compositions reach $\Delta k_{\max} \ge 20\ \mathrm{W\,m^{-1}\,K^{-1}}$ under H17 (`Si>=4, O>=5`: **93–127 W m$^{-1}$ K$^{-1}$**; `Si=2, O=8`: **95**; `Si=1, O=8`: **20.5**; `Si=8, O=3`: **20.3**), while **0/36** reach $20\ \mathrm{W\,m^{-1}\,K^{-1}}$ under the raw W22 Van 't Hoff anchor (and **19/36** under liquid-pyrolite-buffered MgO).
  - When $\mathrm{Mg} = 0.01\ \mathrm{wt\%}$ (`fig1a`), $\mathrm{SiO_2}$ saturates first above the diagonal from `(Si=2, O=5)` to `(Si=8, O=1.5)`. Under liquid-pyrolite MgO (`fig1b`, `Mg=0.2 wt%`), $\mathrm{SiO_2}$ saturates first in **33.9%** of `(Si, O)` space at $N_g=11$ (**33.55%** at $N_g=41$).

### 4.2 Archetype Reconciliation Tables ($Q_{\mathrm{CMB}} = 11 + 2|t|\ \mathrm{TW}$, $r_{\mathrm{ic}}(0)=1221\ \mathrm{km}$, $\Delta t = 5\ \mathrm{Myr}$, $E_J \ge 0$, all `strict=True`)

*Units:* $dm_{\mathrm{ox}}/dT$ in $\mathrm{kg\,K^{-1}}$ ($r_{\mathrm{ox}} \times M_{\mathrm{core}}$, $M_{\mathrm{core}} = 1.935\times 10^{24}\ \mathrm{kg}$); $k_{\max}$ and $\Delta k_{\max}$ in $\mathrm{W\,m^{-1}\,K^{-1}}$; `Ox` = cumulative post-dump precipitated oxide wt% (`exh` = exhaustion age in Ga, if any).

#### (a) Coupled Thermodynamic Stoichiometric Runs (15 cases, all mass-consistent)

| Case (wt% Mg/Si/O) | 1st Phase | $T_{\mathrm{sat}}$ (K) | Onset (Ga) | Dump (%) | Ox (%) | Mean Pre-ICN $r_{\mathrm{ox}}$ (K$^{-1}$) | Mean $dm_{\mathrm{ox}}/dT$ (kg K$^{-1}$) | Mean $F_{\mathrm{ex}}$ (kg s$^{-1}$) | Mean $Q_{\mathrm{ex}}$ (TW) | $k_{\max}^0$ | $k_{\max}^{\mathrm{ex}}$ | **$\Delta k_{\max}$** | $\tau_{\mathrm{ICN}}$ (ex/no, Ga) | $t_{\mathrm{crit}}$ (Ga) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `H17_S` (0/2/5) | $\mathrm{SiO_2}$ | 4551 | 3.00 | 0.00 | 2.70 | $4.75\times 10^{-5}$ | $9.20\times 10^{19}$ | $5.49\times 10^{5}$ | 4.42 | 95.96 | 111.58 | **+15.63** | 0.900 / 1.000 | −3.00 |
| `H17_F` (0/5/3) | $\mathrm{SiO_2}$ | 4723 | 2.48 | 0.00 | 2.44 | $4.00\times 10^{-5}$ | $7.75\times 10^{19}$ | $4.25\times 10^{5}$ | 3.42 | 89.25 | 100.95 | **+11.70** | 0.770 / 0.950 | −2.48 |
| `H17_R` (0/8.5/3) | $\mathrm{SiO_2}$ | 5044 | 3.53 | 0.00 | 3.46 | $5.55\times 10^{-5}$ | $1.07\times 10^{20}$ | $6.39\times 10^{5}$ | 5.14 | 88.87 | 175.44 | **+86.57** | 0.765 / 0.945 | 0.00 |
| `W22_lowO` (0/4.3/1.1) | $\mathrm{SiO_2}$ | 3419 | — | 0.00 | 0.00 | 0 | 0 | 0 | 0 | 83.47 | 83.47 | **0.00** | 0.895 / 0.895 | −0.90 |
| `W22_hiO` (0/2/5) | fp | 3803 | — | 0.00 | 0.00 | 0 | 0 | 0 | 0 | 95.96 | 95.95 | **0.00** | 1.000 / 1.000 | −1.00 |
| `W22_modO` (0/5/3) | fp | 3729 | — | 0.00 | 0.00 | 0 | 0 | 0 | 0 | 89.25 | 89.30 | **+0.06** | 0.955 / 0.950 | −0.95 |
| `Badro16` (1.5/0/5) | MgO | 5760 | 4.50 | 1.44 | 0.96 | $6.86\times 10^{-6}$ | $1.33\times 10^{19}$ | $1.22\times 10^{5}$ | 0.98 | 94.48 | 113.09 | **+18.61** | 1.000 / 0.995 | −1.00 |
| `W23_liqpyr` (1/0/5) | MgO | 5653 | 4.50 | 1.24 | 0.41 | $1.96\times 10^{-6}$ | $3.79\times 10^{18}$ | $3.73\times 10^{4}$ | 0.30 | 94.82 | 97.63 | **+2.81** | 1.000 / 0.995 | −1.00 |
| `W23_liqpyr_MgOnly` | MgO | 5653 | 4.50 | 0.76 | 0.24 | $1.12\times 10^{-6}$ | $2.16\times 10^{18}$ | $2.16\times 10^{4}$ | 0.17 | 96.39 | 98.45 | **+2.06** | 1.015 / 1.010 | −1.01 |
| `W23_B1` (1/0/5) | B1 MgO | ≥6000 | 4.50 | 1.55 | 0.11 | $5.27\times 10^{-7}$ | $1.02\times 10^{18}$ | $1.02\times 10^{4}$ | 0.08 | 94.60 | 95.35 | **+0.75** | 0.995 / 1.000 | −1.00 |
| `FP_1Mg_5O` (1/0/5) | fp | ≥6000 | 4.50 | 1.64 | 0.16 | $8.69\times 10^{-7}$ | $1.68\times 10^{18}$ | $8.86\times 10^{3}$ | 0.07 | 94.44 | 95.14 | **+0.69** | 0.995 / 0.995 | −1.00 |
| `FP_1Mg_2Si_5O` | fp→$\mathrm{SiO_2}$ | ≥6000 | 4.50 | 1.63 | 2.36 | $3.80\times 10^{-5}$ | $7.36\times 10^{19}$ | $4.13\times 10^{5}$ | 3.32 | 94.08 | 109.04 | **+14.95** | 0.865 / 0.990 | −2.46 |
| `FP_f5_1Mg_2Si_5O` | fp→$\mathrm{SiO_2}$ | ≥6000 | 4.50 | 1.55 | 2.34 | $3.83\times 10^{-5}$ | $7.40\times 10^{19}$ | $4.21\times 10^{5}$ | 3.39 | 94.14 | 109.85 | **+15.71** | 0.875 / 0.990 | −2.48 |
| `FP_1Mg_5Si_3O` | fp→$\mathrm{SiO_2}$ | ≥6000 | 4.50 | 1.52 | 1.69 | $1.89\times 10^{-5}$ | $3.66\times 10^{19}$ | $1.97\times 10^{5}$ | 1.58 | 87.55 | 95.28 | **+7.73** | 0.765 / 0.940 | −1.58 |
| `FP_W22` (1/4.3/1.1) | fp | ≥6000 | 4.50 | 1.12 | 0.61 | $3.67\times 10^{-6}$ | $7.10\times 10^{18}$ | $6.17\times 10^{4}$ | 0.50 | 82.14 | 87.63 | **+5.49** | 0.875 / 0.880 | −0.88 |

#### (b) Mass-Consistent Stoichiometric Imposed-Rate Benchmarks (11 cases; exact elemental depletion & residual-liquid buoyancy)

| Case (initial wt% Mg/Si/O) | Stoich. / $r_{\mathrm{ox}}$ (K$^{-1}$) | Onset (Ga) | Ox (%) | Final wt% (Mg/Si/O) | Exh. (Ga) | Mean $F_{\mathrm{ex}}$ (kg s$^{-1}$) | Mean $Q_{\mathrm{ex}}$ (TW) | $k_{\max}^0$ | $k_{\max}^{\mathrm{ex}}$ | **$\Delta k_{\max}$** | $\tau_{\mathrm{ICN}}$ (ex/no, Ga) | $t_{\mathrm{crit}}$ (Ga) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `MC_Deng24_1e-6` (1/0/5) | fp(0.12), $1.0\times 10^{-6}$ | 4.50 | 0.12 | 0.99 / 0.00 / 5.22 | — | $1.52\times 10^{4}$ | 0.12 | 96.08 | 100.44 | **+4.36** | 1.005 / 1.005 | −1.00 |
| `MC_Du19_5e-6` (1/0/5) | MgO, $5.0\times 10^{-6}$ | 4.50 | 0.57 | 0.69 / 0.00 / 5.05 | — | $8.77\times 10^{4}$ | 0.70 | 96.08 | 121.13 | **+25.05** | 1.010 / 1.005 | −1.01 |
| `MC_DG21_1.5e-5` (1.5/0/5) | MgO, $1.5\times 10^{-5}$ | 4.50 | 1.58 | 0.59 / 0.00 / 4.68 | — | $2.41\times 10^{5}$ | 1.94 | 95.96 | 164.34 | **+68.38** | 1.020 / 1.000 | −1.02 |
| `MC_W22_SiOnly_1.4e-5` (0/4.3/1.1) | Si ($\alpha=1.136$), $1.4\times 10^{-5}$ | 4.50 | 1.50 | 0.00 / 3.00 / 1.18 | — | $2.33\times 10^{5}$ | 1.88 | 83.47 | 144.25 | **+60.78** | 0.980 / 0.895 | 0.00 |
| `MC_W22_SiOnly_D15a` (0/4.3/1.1) | Si ($\alpha=0.86$), $1.4\times 10^{-5}$ | 4.50 | 1.54 | 0.00 / 2.95 / 1.18 | — | $1.81\times 10^{5}$ | 1.46 | 83.47 | 130.85 | **+47.37** | 0.960 / 0.895 | −0.96 |
| `MC_W22_SiO2_3e-5` (0/4.3/1.1) | $\mathrm{SiO_2}$, $3.0\times 10^{-5}$ | 4.50 | 2.06 | 0.00 / 3.59 / **0.00** | **1.68** | $3.07\times 10^{5}$ | 2.47 | 83.47 | 80.10 | **−3.37** | 0.855 / 0.895 | −0.85 |
| `MC_H17_4e-5_2Si5O` (0/2/5) | $\mathrm{SiO_2}$, $4.0\times 10^{-5}$ | 4.50 | 3.48 | 0.00 / 0.41 / 3.44 | — | $5.35\times 10^{5}$ | 4.30 | 95.96 | 219.27 | **+123.31** | 0.970 / 1.000 | 0.00 |
| `MC_H17_4e-5_5Si3O` (0/5/3) | $\mathrm{SiO_2}$, $4.0\times 10^{-5}$ | 4.50 | 3.53 | 0.00 / 3.67 / 1.23 | — | $5.27\times 10^{5}$ | 4.24 | 89.25 | 180.59 | **+91.35** | 0.875 / 0.950 | 0.00 |
| `MC_H17_4e-5_Ts4700` (0/2/5) | $\mathrm{SiO_2}$, $4.0\times 10^{-5}$ ($\le 4700\ \mathrm{K}$) | 3.47 | 2.47 | 0.00 / 0.91 / 3.98 | — | $5.31\times 10^{5}$ | 4.27 | 95.96 | 227.44 | **+131.49** | 0.980 / 1.000 | 0.00 |
| `MC_H17_4e-5_Ts4650` (0/2/5) | $\mathrm{SiO_2}$, $4.0\times 10^{-5}$ ($\le 4650\ \mathrm{K}$) | 3.30 | 2.31 | 0.00 / 0.99 / 4.06 | — | $5.05\times 10^{5}$ | 4.06 | 95.96 | 113.40 | **+17.45** | 0.975 / 1.000 | −3.31 |
| `MC_H17_4e-5_Ts4200` (0/2/5) | $\mathrm{SiO_2}$, $4.0\times 10^{-5}$ ($\le 4200\ \mathrm{K}$) | 1.61 | 0.89 | 0.00 / 1.68 / 4.81 | — | $1.20\times 10^{5}$ | 0.96 | 95.96 | 101.47 | **+5.51** | 0.995 / 1.000 | −1.61 |

#### (c) Hypothetical Constant-Composition (Non-Depleting) Rate-Sensitivity Reference (*not mass-consistent*)

These runs hold core composition fixed at $0\ \mathrm{Mg},\ 0\ \mathrm{Si},\ 5\ \mathrm{or}\ 3\ \mathrm{wt\%\ O}$ and remove **no elements** from the core (analogous to fixed-rate literature parameterizations such as Landeau et al. 2022). They are **hypothetical rate-sensitivity upper bounds that do not apply to the stated core composition**, listed here strictly to isolate the $\sim 31\text{--}35\ \mathrm{W\,m^{-1}\,K^{-1}}$ inflation caused by neglecting elemental depletion at $\mathrm{SiO_2}$-scale rates:

| Hypothetical Case (fixed wt% O, 0 Si, 0 Mg) | Imposed $r_{\mathrm{ox}}$ (K$^{-1}$) | Implied Unremoved Oxide (wt%) | $k_{\max}^0$ | $k_{\max}^{\mathrm{ex}}$ | $\Delta k_{\max}$ (hypothetical) | $\tau_{\mathrm{ICN}}$ (ex/no, Ga) |
|---|---|---|---|---|---|---|
| `HypConstComp_Deng24_1e-6_5O` (5 O) | $1.0\times 10^{-6}$ (fp) | 0.12 | 96.33 | 101.18 | +4.84 | 1.015 / 1.010 |
| `HypConstComp_Du19_5e-6_5O` (5 O) | $5.0\times 10^{-6}$ (MgO) | 0.57 | 96.33 | 123.86 | +27.52 | 1.035 / 1.010 |
| `HypConstComp_DG21_1.5e-5_5O` (5 O) | $1.5\times 10^{-5}$ (MgO) | 1.57 | 96.33 | 172.31 | +75.98 | 1.090 / 1.010 |
| `HypConstComp_H17_4e-5_5O` (5 O) | $4.0\times 10^{-5}$ ($\mathrm{SiO_2}$) | 3.43 ($1.61\ \mathrm{Si} + 1.83\ \mathrm{O}$) | 96.33 | 251.02 | +154.69 | 1.230 / 1.010 |
| `HypConstComp_H17_4e-5_3O` (3 O) | $4.0\times 10^{-5}$ ($\mathrm{SiO_2}$) | 3.46 ($1.62\ \mathrm{Si} + 1.84\ \mathrm{O}$) | 89.86 | 216.49 | +126.63 | 1.180 / 0.965 |

*Exact shift decomposition (`verify_suite.py`, `verification_audit.json`):* Comparing constant-composition runs against stoichiometric depletion with constant $\alpha_{\mathrm{ox}}$ and then exact residual-liquid buoyancy $-\sum_i \alpha_i \delta w_i$ shows that $>90\%$ of the $\mathrm{SiO_2}$ shift comes from elemental O depletion and its inner-core feedback rather than the residual-liquid dilution factor $(1 - c_L)$: for `H17_4e-5_2Si5O`, $+154.69 \to +125.70$ ($-28.99\ \mathrm{W\,m^{-1}\,K^{-1}}$ from depletion) $\to +123.31$ ($-2.38$ from dilution); for `H17_4e-5_5Si3O`, $+126.63 \to +94.56$ ($-32.07$) $\to +91.35$ ($-3.21$); for `Du19_5e-6`, $+27.52 \to +26.46$ ($-1.06$) $\to +25.05$ ($-1.41$); and for `Deng24_1e-6`, $+4.84 \to +4.70$ ($-0.14$) $\to +4.36$ ($-0.33$).

**Why literature estimates disagree (explicit reconciliation):**
1. **$\mathrm{SiO_2}$ (Hirose 2017) vs $\mathrm{MgO}$ / ferropericlase (Badro 2016 / Wilson 2023 / Du 2019 / Deng 2024 / Insixiengmay & Stixrude 2025):** Two multipliers produce the $\sim 10\text{--}50\times$ power gap: (i) *rate on the saturation curve*: $\mathrm{SiO_2}$ keeps wt%-level Si and O simultaneously at $4000\text{--}4500\ \mathrm{K}$ ($r_{\mathrm{ox}}\sim 3\text{--}5\times 10^{-5}\ \mathrm{K}^{-1}$), whereas solid B1 $\mathrm{MgO}$/fp drops to $\lesssim 0.01\ \mathrm{wt\%\ Mg}$ ($10^{-7}\text{--}10^{-6}\ \mathrm{K}^{-1}$), liquid-pyrolite MgO sits between ($1\text{--}7\times 10^{-6}\ \mathrm{K}^{-1}$), and Insixiengmay & Stixrude (2025) independently confirm that pure liquid–liquid MgO–Fe exsolution remains $<2\times 10^{-5}\ \mathrm{K}^{-1}$ below $7500\ \mathrm{K}$ at $145\ \mathrm{GPa}$; (ii) *Hadean dump vs BMO buffering*: Badro (2016) omits $\varepsilon_{\mathrm{Mg}}^{\mathrm{O}}$ ($\Delta k_{\max}=+18.6$), whereas B1 $(\mathrm{Mg,Fe})\mathrm{O}$ dumps excess Mg above $4500\ \mathrm{K}$ and adds only $+0.7\text{--}4.4\ \mathrm{W\,m^{-1}\,K^{-1}}$ afterwards. Moreover, Insixiengmay & Stixrude (2025) highlight a **pressure-dependence obstacle**: $dT_C/dP = 24\ \mathrm{K\,GPa^{-1}} > \Gamma = 7\ \mathrm{K\,GPa^{-1}}$ pushes MgO immiscibility to begin at the *bottom* of the core rather than the top (consistent with a suppressed or non-convecting dynamo unless multi-component interactions invert $dT_{\mathrm{sat}}/dP$).
2. **Static pre-ICN vs uninterrupted $\ge 3.4\ \mathrm{Gyr}$ dynamo:** Even $4\times 10^{-5}\ \mathrm{K}^{-1}$ $\mathrm{SiO_2}$ yields only $+17.5\ \mathrm{W\,m^{-1}\,K^{-1}}$ (`Ts4650`) unless saturation begins before $-3.4\ \mathrm{Gyr}$ (`Ts4700`: $+131.5$). Notice also that `Ts4700` ($+131.5$) slightly exceeds `active from -4.5 Ga` ($+123.3$) because avoiding $\sim 1\ \mathrm{wt\%}$ Hadean $\mathrm{SiO_2}$ removal leaves more O in the core at $t = 0$ to power present-day inner-core compositional buoyancy $E_g(0)$.
3. **Mass conservation & inner-core age feedback:** Non-depleting imposed-rate exsolution artificially makes the inner core **older** (`1.010 -> 1.230 Gyr` for `HypConstComp_H17_4e-5_5O`) and inflates present-day $E_g(0)$, whereas stoichiometric $\mathrm{SiO_2}$ depletion removes O, raises $T_m(0)$, makes the inner core **younger** (`1.000 -> 0.970 Gyr` for `MC_H17_4e-5_2Si5O`; `0.950 -> 0.770 Gyr` for coupled `H17_F`), and brings the mass-consistent `4e-5 K^-1` `(5 Si, 3 O)` estimate (`+91.4 W/m/K`) closely in line with the early-saturating coupled `H17_R` run (`+86.6 W/m/K`).

![Core thermal evolution, inner core growth, and entropy balance](fig3_thermal_evolution_entropy.png)

### 4.3 Transport Regimes: Equilibrium Bulk Core vs Diffusive/Barodiffusive Trapping (`fig2_exsolution_rates_transport.png`)
![Exsolution rates vs T_CMB and diffusive/barodiffusive trapping suppression](fig2_exsolution_rates_transport.png)

Solving the 1D spherical Crank–Nicolson diffusion–barodiffusion PDE ($\partial_t c = r^{-2}\partial_r[r^2 D(\partial_r c - k_P \rho g P^{-1} c)]$, $3.4\ \mathrm{Gyr}$ cooling by $400\ \mathrm{K}$):
- **Barodiffusive-equilibrium initial condition (`eq_init=True`, primary — isolates pure cooling-driven precipitation):** Initialized at the exact discrete zero-flux equilibrium $c_{\mathrm{init}}(r) \propto \exp(a_{\mathrm{baro}}(r - R_c))$ anchored at $c_0 = 0.05$ at $R_c$. At zero cooling ($\Delta T = 0$), cumulative removed mass is identically zero for all $k_P \in \{0, 1, 10, 16\}$ (`|dm| <= 1.14e-5 kg/m^2`, $\sim 10^{-13}$ relative to cooling yield).
  - Pure Fickian ($k_P = 0$) matches the analytical Carslaw & Jaeger linear-ramp planar limit $4\sqrt{Dt/\pi}/R_c$ to $0.035\text{--}0.61\%$ (residual = spherical curvature): `D = 1e-10 / 1e-9 / 1e-8 m^2/s` $\to$ suppression = **`0.00212 / 0.00671 / 0.02111`** (**472× / 149× / 47× weaker** than bulk equilibrium).
  - Increasing barodiffusion ($k_P = 0 / 1 / 10 / 16$) slightly *reduces* cooling-driven yield because the equilibrium profile already concentrates light element near the CMB (lower interior concentration gradient): **`0.00671 -> 0.00669 / 0.00653 / 0.00642`** ($D=10^{-9}$) and **`0.02111 -> 0.02093 / 0.01939 / 0.01843`** ($D=10^{-8}$).
- **Uniform initial condition (`eq_init=False`, secondary sensitivity — barodiffusive relaxation/pumping proportional to physical $c_0$):** Because a uniform profile is *out* of barodiffusive equilibrium, $c_0$ is not arbitrary when $k_P > 0$. At $c_0 = 0.05$ (Si/O), transient pumping raises apparent yield to `0.00671 / 0.00691 / 0.00880 / 0.01005` ($D=10^{-9}$) and `0.02111 / 0.02318 / 0.04177 / 0.05417` ($D=10^{-8}$, where $66.0\%$ of the $k_P=16$ yield is initial-condition relaxation rather than cooling); at $c_0 = 0.001$ (Mg), the pumping contribution is negligible (`0.00671 -> 0.00650` at $D=10^{-9}$, `0.02111 -> 0.01914` at $D=10^{-8}$). Either way, any trapped non-convecting CMB skin layer suppresses mass-consistent $\Delta k_{\max}$ from $+91.4\text{--}123.3$ to **$\lesssim 0.2\text{--}2.6\ \mathrm{W\,m^{-1}\,K^{-1}}$** (pure cooling) or **$\le 6.7$** (uniform-IC pumping at $c_0=0.05$).
- **Partial convective mixing (`eff` sweep, mass-consistent $(5\ \mathrm{Si}, 3\ \mathrm{O})$ and $(1\ \mathrm{Mg}, 3\ \mathrm{O})$):** `eff = 1.0 / 0.5 / 0.25 / 0.1 / 0.01` gives $\Delta k_{\max} = +91.3 / +77.2 / +42.4 / +18.0 / +1.9\ \mathrm{W\,m^{-1}\,K^{-1}}$ (`H17_4e-5`) and $+23.8 / +12.2 / +6.1 / +2.5 / +0.3$ (`Du19_5e-6`).
- **Strict unstratified-CMB criterion ($F_o + F_{\mathrm{ex}} \ge 0$ at $R_c$):** cuts $k_{\max}$ roughly in half (`71.10` no exsol; `80.47` at $5\times10^{-6}$ mass-consistent MgO; `130.93` at $4\times10^{-5}\ \mathrm{K}^{-1}$ mass-consistent $\mathrm{SiO_2}$, all limited at $t=0$).

---

## 5. Sensitivity Analysis & Direct Coupled-ODE Monte Carlo Uncertainty (`fig4_delta_kmax_sensitivity.png`)

![Mass-consistent sensitivity of Delta k_max and direct coupled-ODE Monte Carlo uncertainty distributions](fig4_delta_kmax_sensitivity.png)

Summary of key sensitivities (**mass-consistent stoichiometric** imposed-rate runs on `(5 Si, 3 O)` for `H17_4e-5` and `(1 Mg, 3 O)` for `Du19_5e-6` / `Deng24_1e-6`, plus coupled `H17_F_thermo` on `(5 Si, 3 O)`, all against exact matched starting-composition controls; $Q_{\mathrm{CMB}}=11+2|t|\ \mathrm{TW}$ unless noted; full table in `results_summary.json`):

- **Adiabatic gradient:** $\gamma_G = 1.3 / 1.5 / 1.7$ gives $\Delta k_{\max} = +119.4 / +91.3 / +71.4\ \mathrm{W\,m^{-1}\,K^{-1}}$ (`H17_4e-5`), $+31.2 / +23.8 / +18.6$ (`Du19_5e-6`), $+5.5 / +4.3 / +3.2$ (`Deng24_1e-6`), and $+8.0 / +11.6 / +13.7$ (`H17_F_thermo`). Switching to the shallower constant-$\alpha_c$ adiabat (`davies2015`, $\alpha_c = 10^{-5}$, $c_c = 800$) raises active-rate $\Delta k_{\max}$ to **$+212.9$** (`H17_4e-5`), **$+53.9$** (`Du19_5e-6`), and **$+9.5$** (`Deng24_1e-6`), while `H17_F_thermo` drops to **$-3.02$** because delayed saturation and O depletion postpone ICN from $0.78$ to $0.48\ \mathrm{Gyr}$.
- **$Q_{\mathrm{CMB}}(t)$ & inner-core age (sharp cliff for `H17_F_thermo`):**
  - Constant $8\ \mathrm{TW}$: `H17_F_thermo` $\Delta k_{\max} = \mathbf{+94.99}$ ($51.82\to 146.81$).
  - Constant $10\text{--}18\ \mathrm{TW}$: `H17_F_thermo` $\Delta k_{\max} = \mathbf{+0.06\text{ to }+0.10}$ because $T_{\mathrm{CMB}}(-3.4\ \mathrm{Gyr}) > T_{\mathrm{sat}}$ ($4723\ \mathrm{K}$). Meanwhile active-rate mass-consistent `H17_4e-5` scales smoothly from $+81.70$ ($8\ \mathrm{TW}$) to $+162.18$ ($18\ \mathrm{TW}$).
  - Coupled Arrhenius mantle (`coupled_mantle_f5`): `H17_F_thermo` $= \mathbf{+41.70}$ ($110.17\to 151.87$); `Du19_5e-6` $= +33.18$; `Deng24_1e-6` $= +5.60$; whereas imposed `H17_4e-5` active from $-4.5\ \mathrm{Gyr}$ in a $3\ \mathrm{wt\%\ O}$ core exhausts all O by $-3.43\ \mathrm{Gyr}$ (strong Hadean cooling), capping its boost at **$+15.47\ \mathrm{W\,m^{-1}\,K^{-1}}$**.
- **Radiogenic heating (K, U+Th):** $K = 0 / 100 / 250 / 500\ \mathrm{ppm}$ yields $+91.3 / +90.5 / +88.5 / +31.6\ \mathrm{W\,m^{-1}\,K^{-1}}$ (`H17_4e-5`; drop at $500\ \mathrm{ppm}$ as $t_{\mathrm{crit}}$ jumps to $-3.4\ \mathrm{Gyr}$) and $+23.8 / +22.3 / +20.0 / +15.7$ (`Du19_5e-6`). Present-day U+Th ($1 / 2\ \mathrm{TW}$) yields $+83.8 / +75.5$ (`H17_4e-5`) and $+22.0 / +20.1$ (`Du19_5e-6`).
- **Ohmic dissipation threshold ($\Phi_J \ge \Phi_{\min}$):** Raising $\Phi_{\min}$ from $0$ to $1.0\ \mathrm{TW}$ lowers both $k_{\max}^0$ ($89.32\to 46.11$) and $k_{\max}^{\mathrm{ex}}$ ($180.59\to 138.51$) nearly equally, keeping $\Delta k_{\max}$ almost invariant (`+91.28 -> +92.40` for `H17_4e-5`; `+23.78 -> +24.03` for `Du19_5e-6`; `+4.25 -> +4.31` for `Deng24_1e-6`).
- **Radial conductivity profile $k(r)$:** `uniform` / `high_cmb` / `low_cmb` yield $\Delta k_{\max}$ (at CMB) $= +91.3 / +87.0 / +57.7$ (`H17_4e-5`) and $+23.8 / +22.7 / +15.0$ (`Du19_5e-6`).
- **Oxide latent heat ($L_{\mathrm{ox}}$):** $0 / 4.3 / 8.0\ \mathrm{MJ\,kg^{-1}}$ yields $+91.3 / +81.5 / +73.6\ \mathrm{W\,m^{-1}\,K^{-1}}$ (`H17_4e-5` on `5 Si, 3 O`).
- **Dynamo window ($3.4 / 3.5 / 4.0\ \mathrm{Gyr}$):** Unchanged (`+11.62` for `H17_F_thermo`, `+23.78` for `Du19_5e-6`) because $t_{\mathrm{crit}} \ge -2.48\ \mathrm{Gyr}$.
- **Direct Coupled-ODE Monte Carlo Thermodynamic Uncertainty ($N = 1000$, $\Delta t = 20\ \mathrm{Myr}$, per-draw outputs saved in `mc_coupled_draws.csv`):**
  Every draw is evaluated directly through the full coupled core thermal-entropy ODE solver (`shoot_T_cmb_init` + matched post-dump no-exsolution baseline) — **no fixed-rate lookup table or surrogate is used**.
  - **Nominal consistency check:** Evaluating the MC pipeline at zero-perturbation nominal parameters gives $+11.59$ (`H17_F`), $+2.83$ (`W23_liqpyr`), $+0.67$ (`FP_1Mg_5O`), and $+1.02\ \mathrm{W\,m^{-1}\,K^{-1}}$ (`W23_B1`), agreeing within $0.02\text{--}0.27\ \mathrm{W\,m^{-1}\,K^{-1}}$ with the $\Delta t = 5\ \mathrm{Myr}$ coupled archetype runs ($+11.70, +2.81, +0.69, +0.75$).
  - **Time-step validation ($\Delta t = 20\ \mathrm{Myr}$ vs $5\ \mathrm{Myr}$ on first $N_{\mathrm{val}} = 40$ draws):** Median differences are $-0.05$ (`H17_F`, MAD $0.04$), $+0.05$ (`W23_liqpyr`, MAD $0.12$), $+0.05$ (`FP_1Mg_5O`, MAD $0.09$), and $+0.05\ \mathrm{W\,m^{-1}\,K^{-1}}$ (`W23_B1`, MAD $0.10$).
  - **Converged draws:** $1000/1000$ (`H17_F`, `W23_liqpyr`, `W23_B1`) and $999/1000$ (`FP_1Mg_5O`).

| Coupled MC Case ($N = 1000$) | Nominal Coupled ($\Delta t = 5$) | Median [95% Boot CI] ($\mathrm{W\,m^{-1}\,K^{-1}}$) | p16–p84 ($\mathrm{W\,m^{-1}\,K^{-1}}$) | p05–p95 ($\mathrm{W\,m^{-1}\,K^{-1}}$) | $P(\ge 20)$ | $P(\ge 50)$ |
|---|---|---|---|---|---|---|
| `H17_F` $\mathrm{SiO_2}$ ($5\ \mathrm{Si}, 3\ \mathrm{O}$) | +11.70 | **11.53** [10.47, 12.68] | **[0.00, 73.90]** | [−2.50, 88.14] | 30.9% | 29.8% |
| `W23_liqpyr` $\mathrm{MgO}$ ($1\ \mathrm{Mg}, 5\ \mathrm{O}$) | +2.81 | **2.91** [2.81, 3.00] | **[1.94, 4.26]** | [1.45, 5.41] | 0.0% | 0.0% |
| `FP_1Mg_5O` $(\mathrm{Mg,Fe})\mathrm{O}$ ($1\ \mathrm{Mg}, 5\ \mathrm{O}$) | +0.69 | **0.82** [0.80, 0.85] | **[0.50, 1.36]** | [−2.76, 11.50] | 2.0% | 0.6% |
| `W23_B1` pure B1 $\mathrm{MgO}$ ($1\ \mathrm{Mg}, 5\ \mathrm{O}$) | +0.75 | **0.92** [0.90, 0.94] | **[0.70, 1.17]** | [0.59, 1.39] | 0.0% | 0.0% |

  - **Physical interpretation of the coupled posteriors:** For `H17_F` ($T_{\mathrm{sat}} = 4717\ [4208, 5293]\ \mathrm{K}$), the distribution is sharply bimodal (`fig4b`): $69.1\%$ of draws saturate *after* $-3.4\ \mathrm{Ga}$ and remain below $+20\ \mathrm{W\,m^{-1}\,K^{-1}}$ (producing the median of $11.5\ \mathrm{W\,m^{-1}\,K^{-1}}$, right at the nominal coupled $+11.7$), whereas the $30.9\%$ of draws saturating *before* $-3.4\ \mathrm{Ga}$ jump across the onset cliff to $\sim 50\text{--}95\ \mathrm{W\,m^{-1}\,K^{-1}}$ ($P(\ge 50) = 29.8\%$, capped below $\sim 95$ by O depletion). For `FP_1Mg_5O` ($f_{\mathrm{FeO}}=1$), $28.5\%$ of draws trigger late bulk FeO saturation from uncertainty in $\varepsilon_{\mathrm{O}}^{\mathrm{O}}$ and $K_D^{\mathrm{O}}$, but coupled O depletion and late onset keep p95 at $11.5\ \mathrm{W\,m^{-1}\,K^{-1}}$ (while pure B1 MgO stays tightly bounded at $0.9\ [0.7, 1.2]$).
  - **Extended coupled-ODE MC checks (`verify_suite.py`, `verification_audit.json`, $N = 250$, $\Delta t = 20\ \mathrm{Myr}$):**
    - `H17_S` ($2\ \mathrm{Si},\ 5\ \mathrm{O}$; nominal $+15.42$): median **$14.14\ [0.00,\ 100.39]\ \mathrm{W\,m^{-1}\,K^{-1}}$**, $P(\ge 50) = 34.4\%$.
    - `H17_R` ($8.5\ \mathrm{Si},\ 3\ \mathrm{O}$; nominal $+86.43$, sitting just above the $-3.4\ \mathrm{Ga}$ cliff): median **$24.29\ [1.24,\ 74.12]\ \mathrm{W\,m^{-1}\,K^{-1}}$**, $P(\ge 50) = 40.4\%$ — showing that even a Si-rich early-saturating composition drops below the onset cliff in more than half of thermodynamic draws.
    - `FP_f5_1Mg_5O` (Deng-calibrated ferropericlase, $f_{\mathrm{FeO}} = 5$; nominal $+0.95$): median **$0.87\ [0.69,\ 1.12]\ \mathrm{W\,m^{-1}\,K^{-1}}$**, **p95 $= 1.31\ \mathrm{W\,m^{-1}\,K^{-1}}$** (suppressing the bulk FeO tail almost completely).
    - Independent-seed replication (`seed = 137`, $N = 200$) reproduces all four primary medians cleanly: `H17_F` **$13.06\ [0.00,\ 73.20]$** ($P(\ge 50) = 32.5\%$), `W23_liqpyr` **$2.88\ [1.95,\ 4.09]$**, `FP_1Mg_5O` **$0.80\ [0.41,\ 3.33]$**, and `W23_B1` **$0.92\ [0.68,\ 1.14]\ \mathrm{W\,m^{-1}\,K^{-1}}$**.
    - Allowing `mg_phase="fp"` in Mg-free `H17_F` ($N = 100$ check) triggers FeO in $0/100$ draws and gives bit-for-bit identical $\Delta k_{\max}$ percentiles.

---

## 6. Numerical Convergence Verification (`convergence_checks.csv`)

Every numerical discretization was refined **one level beyond** the relied-on setting.

| Study | Parameter (*relied*) | Primary Metric | Auxiliary Metric | Change to Next Finer |
|---|---|---|---|---|
| Radial grid $N_r$ (`MC_H17_4e-5_5Si3O`) | 201 / 501 / **1001** / 2001 / 4001 | $k_{\max}$: 180.596 / 180.591 / **180.590** / 180.592 / 180.566 | $E_k(100)$: 491.729 / 491.697 / **491.692** / 491.691 / 491.691 | 0.001% ($k_{\max}$), 0.0002% ($E_k$) |
| Coupled ODE $\Delta t$ (Myr, `H17_F`) | 20 / 10 / **5** / 2 / 1 | $k_{\max}$: 100.910 / 100.934 / **100.988** / 100.971 / 100.972 | $\tau_{\mathrm{ICN}}$: 0.760 / 0.770 / **0.770** / 0.770 / 0.771 | 0.017% (5→2), 0.016% (5→1) |
| Mass-cons. ODE $\Delta t$ (Myr, `MC_H17_4e-5_2Si5O`) | 20 / 10 / **5** / 2 / 1 | $k_{\max}$: 219.248 / 219.103 / **219.109** / 219.107 / 219.108 | $\tau_{\mathrm{ICN}}$: 0.960 / 0.960 / **0.965** / 0.964 / 0.965 | 0.001% (5→2 & 5→1) |
| Diffusion PDE $N_z=N_t$ ($D=10^{-9}, k_P=0$) | 100 / 200 / **400** / 800 | cum. supp.: 0.0067225 / 0.0067086 / **0.0067052** / 0.0067043 | err vs planar: 0.077% / 0.130% / **0.181%** / 0.194% | 0.013% (2nd order) |
| Diffusion PDE $N_z=N_t$ ($D=10^{-8}, k_P=16$, eq-IC) | 200 / **400** / 800 | cum. supp.: 0.0184394 / **0.0184286** / 0.0184260 | $H$: 393.1 km | 0.014% |
| Comp. grid $N_g$ (`liq_pyr`, 0.2 Mg) | 6 / **11** / 21 / 41 | $f_{\mathrm{SiO_2}}$: 0.36111 / **0.33884** / 0.33560 / 0.33551 | cells: 36 / **121** / 441 / 1681 | 0.0032 (11→21), 0.0001 (21→41) |
| Coupled MC samples $N$ (`H17_F`) | 250 / 500 / **1000** | med: 10.40 / 10.98 / **11.53** (95% CI [10.47, 12.68]) | $P(\ge 50)$: 25.6% / 30.8% / **29.8%** | 1.0 pp on $P(\ge 50)$ (500→1000) |
| Coupled MC samples $N$ (`W23_liqpyr` / `FP_1Mg_5O`) | 250 / 500 / **1000** | `W23_liqpyr` med: 3.00 / 2.89 / **2.91** | `FP_1Mg_5O` med: 0.82 / 0.81 / **0.82** | 0.02 / 0.01 W m$^{-1}$ K$^{-1}$ (500→1000) |
| Coupled MC time step (`N_val = 40`) | **20 Myr** vs 5 Myr | `H17_F` med: 14.16 vs 14.21 (MAD 0.04) | `W23_liqpyr` / `FP` MAD: 0.12 / 0.09 | $\le 0.05\ \mathrm{W\,m^{-1}\,K^{-1}}$ median shift |

---

## 7. Weakest Step & Remaining Open Questions

**Weakest step:** Extrapolation of the harmonized thermodynamic solubility surface—specifically (i) the large offset ($\sim 40\times$ in $K_d^{\mathrm{Si}}$ at $4500\ \mathrm{K}$) between Hirose et al. (2017)'s empirical $\mathrm{SiO_2}$ model and Wilson et al. (2022)'s raw 2-point DFT $K_d^{\mathrm{Si}}$ anchor (which shifts `H17_F`'s $T_{\mathrm{sat}}$ across the razor-sharp $-3.4\ \mathrm{Gyr}$ onset cliff and moves $\Delta k_{\max}$ from $\sim 87\text{--}91\ \mathrm{W\,m^{-1}\,K^{-1}}$ down to $0$), and (ii) our quadratic UIFF fit of $\varepsilon_{\mathrm{Mg}}^{\mathrm{O}} = -37.01 \pm 3.16$ and $\varepsilon_{\mathrm{Mg}}^{\mathrm{Si}} = -19.54 \pm 9.61$ from only 6 DFT points in Wilson et al. (2023) Tables 2–3, together with $K_{\mathrm{sp}}^{\mathrm{FeO,B1}}$ anchored to $\mathrm{Fe\text{--}Si\text{--}O}$ $K_D^{\mathrm{O}}$ rather than direct $\mathrm{Fe\text{--}Mg\text{--}O}$ free energies (Pozzo et al. 2019 and Deng 2024 full tables were behind bot gates). Secondarily, coupling to a self-consistent crystallizing basal magma ocean (BMO) and 3D double-diffusive rotating MHD dynamos lies outside this 1D model.

---

## 8. Search Log

Queries run (2026-12-25, web + arXiv API + OpenAlex + EuropePMC):
1. `"10.1029/2022GL100692" silicon precipitation core geodynamo`
2. `"10.1029/2024GL109793" magnesium oxide exsolution machine learning potentials geodynamo`
3. `"O'Rourke" "Stevenson" 2016 nature18594 "exsolution" MgO core thermal conductivity`
4. `"maximum thermal conductivity" OR "k_max" "early geodynamo" MgO SiO2 exsolution 2022 2023 2024 2025 2026`
5. `ferropericlase MgO SiO2 solubility product liquid Fe CMB 136 GPa 2022 2023 2024 2025 2026`
6. `"Powering Earth's Ancient Dynamo With Silicon Precipitation" pdf OR whiterose OR ucl OR eartharxiv OR arxiv`
7. `"Large-Scale Atomistic Simulations of Magnesium Oxide Exsolution" pdf OR arxiv OR princeton OR eartharxiv`
8. `"O'Rourke" "Stevenson" 2016 "MgO" pdf OR authors OR caltech`
9. `"Badro" "Siebert" "Nimmo" 2016 "nature18594" pdf OR hal OR ipgp`
10. `"Du" "2017" OR "2019" "MgO" exsolution "SiO2" "ferropericlase" "Earth and Planetary Science Letters" OR "JGR" core`
11. `"Mittal" "2020" OR "Helffrich" "2020" OR "Fischer" "2015" OR "Hirose" "2017" "K_sp" OR "solubility product" MgO SiO2 "FeO" core`
12. `"oxide exsolution" "thermal conductivity" "3.4" OR "3.5" "billion" OR "Gyr" "core" 2023 2024 2025 2026`
13. `"exsolution" "early geodynamo" "arXiv" 2024 2025 2026`
14. `"Fe-Si-Mg-O" "liquid" "136 GPa" "solubility" OR "precipitation" "core" 2021 2022 2023 2024 2025 2026`
15. `"Mittal" "2020" "SiO2" "MgO" "core" "solubility" "eutectic" "Earth and Planetary Science Letters"`
16. `"Du" "2019" "Fe-Mg-O" "MgO" "Geochimica" OR "EPSL" OR "JGR" "core"`
17. `"Davies" "Greenwood" 2023 "core" "exsolution" OR "precipitation" "k_max" OR "conductivity"`
18. `"Badro" 2018 "MgO" "Geophysical Research Letters" "dissolution" "dissociation" interaction parameter`
19. `"10.1029/2024GL109793" "0." OR "10−5" OR "10-5" OR "10−6" OR "10-6" OR "TW" OR "k" "MgO"`
20. `"1.4 to 5.6" "0.2 to 1.0" "ferropericlase" "exsolution" site:par.nsf.gov`
21. `"2025" OR "2026" "magnesium oxide" OR "silica" "exsolution" "early geodynamo" "thermal conductivity"`
22. `"Pozzo" "2019" "FeO" "solubility" "core" "10.1029/2018JB" OR "chemical potential" "eV" "135 GPa"`
23. arXiv API queries: `all:exsolution AND all:geodynamo`, `all:magnesium AND all:geodynamo`, `all:ferropericlase AND all:core` (recovered `arXiv:2409.07681v1`, Insixiengmay & Stixrude 2025, EPSL 654, 119242).
24. OpenAlex API queries for OA repository locations of the 11 DOIs listed in §1 (recovered Oxford ORA PDF for Wilson et al. 2022).

---

## 9. Files & Reproduction Command

- `thermo_model.py` — Harmonized Fe–Mg–Si–O Gibbs–Duhem UIFF, $K_{\mathrm{sp}}(P,T)$ fits, ferropericlase solid solution, multi-phase stoichiometric equilibrium solver, and oxide stoichiometry vectors.
- `core_evolution.py` — 1D PREM core structure, exact bidirectional Fe+O mass-conserving energy/entropy ODE solver (`labrosse2015` Grüneisen & `davies2015` constant-$\alpha_c$), mass-consistent stoichiometric imposed-rate mode with exhaustion cutoff, safeguarded `shoot_T_cmb_init`, $k_{\max}$ solver, and vectorized equilibrium-IC spherical diffusion–barodiffusion Crank–Nicolson PDE solver.
- `run_all.py` — Unified single-source-of-truth suite producing `results_summary.json`, `phase_grid.csv`, `mc_coupled_draws.csv`, `convergence_checks.csv`, and `fig1`–`fig4` (`2299 s` on 2 CPU cores, including 1000 direct coupled-ODE MC draws across 4 models + 40-draw $\Delta t = 5\ \mathrm{Myr}$ validation).
- `mc_coupled_draws.csv` — Per-draw coupled-ODE Monte Carlo outputs ($N = 1000$) for independent quantile/tail auditing.
- `verify_suite.py` & `verification_audit.json` — Independent audit checking CSV-to-JSON consistency, energy conservation, exact imposed-rate shift decomposition (non-depleting $\to$ depletion $\to$ residual-liquid buoyancy), extended coupled-ODE MC (`H17_S`, `H17_R`, `FP_f5_1Mg_5O`), and independent-seed (`seed = 137`) MC replication.
- `reproduce.sh` — Runs the complete unified pipeline (`bash reproduce.sh`, $\le 2$ CPU cores, `<4 GB` RAM; set `PC5117_WORKERS=1` for single-core execution).
