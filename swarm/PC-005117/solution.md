# PC-005117: Oxide Exsolution Rate at the Top of Earth's Core and Its Contribution to the Early Geodynamo

## Summary of Findings (Scope-Bounded)

We harmonize published, full-text-accessible first-principles (DFT) and laser-heated diamond-anvil-cell (LHDAC) solubility models for $\mathrm{SiO_2}$, solid B1 $\mathrm{MgO}$, liquid-pyrolite-buffered $\mathrm{MgO}$, and ideal/regular solid-solution ferropericlase $(\mathrm{Mg}_{1-y}\mathrm{Fe}_y)\mathrm{O}$ in liquid $\mathrm{Fe\text{--}Mg\text{--}Si\text{--}O}$ at core–mantle boundary (CMB) pressure ($P \approx 135\text{--}136\ \mathrm{GPa}$, $T \in [3400, 6000]\ \mathrm{K}$) onto a single Gibbs–Duhem-consistent activity framework, and couple the resulting multi-phase stoichiometric precipitation model to a 1D compressible core thermal and entropy evolution ODE solver anchored at the present-day inner-core radius ($r_{\mathrm{ic}}(0) = 1221\ \mathrm{km}$) with **exact bidirectional Fe+O mass conservation** across inner-core freezing and **verified bracket-widening shooting** (`shoot_ok`, `T_clamped` diagnostics).

For our **reference Grüneisen-adiabat core** ($\gamma_G = 1.5$, $c_c = 750\ \mathrm{J\,kg^{-1}\,K^{-1}}$, uniform $k(r)=k_{\mathrm{CMB}}$, $E_J \ge 0$, well-mixed bulk-core equilibrium, $Q_{\mathrm{CMB}}(t) = 11 + 2|t|\ \mathrm{TW}$ for $t \in [-4.5, 0]\ \mathrm{Gyr}$, matching Labrosse 2015 / Hirose et al. 2017 / Landeau et al. 2022 benchmarks):

1. **Increase in maximum core thermal conductivity ($\Delta k_{\max}$) for an uninterrupted $\ge 3.4\ \mathrm{Gyr}$ geodynamo (`still_open`):**
   - **Pre-ICN active-exsolution rate effect (upper bound when $T_{\mathrm{sat}} \ge T_{\mathrm{CMB}}(-3.4\ \mathrm{Gyr})$):**
     - Ferropericlase / Deng (2024)-scale rate ($r_{\mathrm{ox}} = 10^{-6}\ \mathrm{K}^{-1}$, $\alpha_{\mathrm{fp}}(y=0.12) = 0.942$): **$\Delta k_{\max} = +4.8\ \mathrm{W\,m^{-1}\,K^{-1}}$** ($96.3 \to 101.2\ \mathrm{W\,m^{-1}\,K^{-1}}$ at $5\ \mathrm{wt\%\ O}$; $+4.5\ \mathrm{W\,m^{-1}\,K^{-1}}$ at $3\ \mathrm{wt\%\ O}$).
     - Moderate MgO rate (Du et al. 2019 / Landeau 2022 benchmark, $5 \times 10^{-6}\ \mathrm{K}^{-1}$, $\alpha_{\mathrm{MgO}} = 1.112$): **$\Delta k_{\max} = +27.5\ \mathrm{W\,m^{-1}\,K^{-1}}$** ($96.3 \to 123.8$ at $5\ \mathrm{wt\%\ O}$; $+25.6$ at $3\ \mathrm{wt\%\ O}$).
     - High MgO rate (Davies & Greenwood 2021 in press / 2023 book chapter, cited in Wilson et al. 2022 p. 8 & Wilson et al. 2023 p. 2, $1.5 \times 10^{-5}\ \mathrm{K}^{-1}$): **$\Delta k_{\max} = +76.0\ \mathrm{W\,m^{-1}\,K^{-1}}$** ($96.3 \to 172.3$ at $5\ \mathrm{wt\%\ O}$).
     - Wilson et al. (2022) upper-end Si rate converted to equivalent $\mathrm{SiO_2}$ ($1.4\times 10^{-5}\ \mathrm{K}^{-1}\ \mathrm{Si} \times M_{\mathrm{SiO_2}}/M_{\mathrm{Si}} \approx 3.0\times 10^{-5}\ \mathrm{K}^{-1}\ \mathrm{SiO_2}$ at $1.1\ \mathrm{wt\%\ O}$, if active): **$\Delta k_{\max} = +85.1\ \mathrm{W\,m^{-1}\,K^{-1}}$** ($83.7 \to 168.7\ \mathrm{W\,m^{-1}\,K^{-1}}$).
     - Hirose et al. (2017) $\mathrm{SiO_2}$ rate ($4.0 \times 10^{-5}\ \mathrm{K}^{-1}$, $\alpha_{\mathrm{SiO_2}} = 1.117$, $L_{\mathrm{ox}} = 0$): **$\Delta k_{\max} = +154.7\ \mathrm{W\,m^{-1}\,K^{-1}}$** at $5\ \mathrm{wt\%\ O}$ ($96.3 \to 251.0$) and **$+126.8\ \mathrm{W\,m^{-1}\,K^{-1}}$** at $3\ \mathrm{wt\%\ O}$ ($89.9 \to 216.7$); adding $\mathrm{SiO_2}$ latent heat ($L_{\mathrm{ox}} = 4.3\ \mathrm{MJ\,kg^{-1}}$) reduces the $3\ \mathrm{wt\%\ O}$ boost by $17.0\ \mathrm{W\,m^{-1}\,K^{-1}}$ to **$+109.8\ \mathrm{W\,m^{-1}\,K^{-1}}$**.
     - Across parameter sensitivities (at $3\ \mathrm{wt\%\ O}$, $4\times 10^{-5}\ \mathrm{K}^{-1}$ $\mathrm{SiO_2}$ active from $-4.5\ \mathrm{Gyr}$): $\Delta k_{\max}$ spans **$+80.2$** (low-CMB radial $k(r)$ profile) to **$+298.6\ \mathrm{W\,m^{-1}\,K^{-1}}$** (Davies 2015 constant $\alpha_c = 10^{-5}\ \mathrm{K}^{-1}$, $c_c = 800\ \mathrm{J\,kg^{-1}\,K^{-1}}$ adiabat), and **$+162.0$** at constant $Q_{\mathrm{CMB}}=15\ \mathrm{TW}$ vs **$+91.2$** at constant $8\ \mathrm{TW}$.
   - **Critical onset-time bottleneck found by full time-dependent ODEs (not captured by static pre-ICN formulas):**
     In a $3.4\ \mathrm{Gyr}$ uninterrupted-dynamo criterion, $\Delta k_{\max}$ behaves as a **razor-sharp step function** of whether saturation temperature $T_{\mathrm{sat}}$ exceeds $T_{\mathrm{CMB}}(-3.4\ \mathrm{Gyr})$ ($\approx 5008\ \mathrm{K}$ in the reference $3\ \mathrm{wt\%\ O}$ run):
     - `H17_S` ($2\ \mathrm{Si}, 5\ \mathrm{O}$, $T_{\mathrm{sat}} = 4551\ \mathrm{K}$, onset $-3.00\ \mathrm{Gyr}$): **$\Delta k_{\max} = +15.6\ \mathrm{W\,m^{-1}\,K^{-1}}$** ($96.0 \to 111.6$; bottleneck jumps back to $-3.00\ \mathrm{Gyr}$ just before $\mathrm{SiO_2}$ saturation).
     - `H17_F` ($5\ \mathrm{Si}, 3\ \mathrm{O}$, $T_{\mathrm{sat}} = 4723\ \mathrm{K}$, onset $-2.48\ \mathrm{Gyr}$): **$\Delta k_{\max} = +11.7\ \mathrm{W\,m^{-1}\,K^{-1}}$** ($89.3 \to 101.0$), vs **$+94.8$** at constant $Q_{\mathrm{CMB}}=8\ \mathrm{TW}$, **$-0.23$ to $-0.35$** at constant $10\text{--}18\ \mathrm{TW}$, and **$+42.4\ \mathrm{W\,m^{-1}\,K^{-1}}$** in the coupled Arrhenius-mantle model (`coupled_mantle_f5`).
     - `H17_R` ($8.5\ \mathrm{Si}, 3\ \mathrm{O}$, $T_{\mathrm{sat}} = 5044\ \mathrm{K}$, onset $-3.53\ \mathrm{Gyr}$): **$\Delta k_{\max} = +86.5\ \mathrm{W\,m^{-1}\,K^{-1}}$** ($88.9 \to 175.4$; bottleneck shifts to the **present day**, $t_{\mathrm{crit}} = 0.00\ \mathrm{Gyr}$).
     - `Fixed_H17_4e-5_Ts4500` vs `Ts4200` illustrates the cliff directly: crossing $4500\ \mathrm{K}$ at $-3.42\ \mathrm{Gyr}$ (just $20\ \mathrm{Myr}$ before $-3.40\ \mathrm{Gyr}$) keeps the full **$+154.7\ \mathrm{W\,m^{-1}\,K^{-1}}$**, whereas `Ts4200` (onset $-2.04\ \mathrm{Gyr}$) collapses to **$+11.2\ \mathrm{W\,m^{-1}\,K^{-1}}$**.
     - `FP_1Mg_2Si_5O` ($1\ \mathrm{Mg}, 2\ \mathrm{Si}, 5\ \mathrm{O}$): **$\Delta k_{\max} = +14.9\ \mathrm{W\,m^{-1}\,K^{-1}}$** ($+15.5$ at $f_{\mathrm{FeO}}=5$), showing $<0.7\ \mathrm{W\,m^{-1}\,K^{-1}}$ sensitivity to a $5\times$ shift in $K_{\mathrm{sp}}^{\mathrm{FeO,B1}}$.
     - Propagating published thermodynamic uncertainties ($N = 2000$; checked at $N = 5000$) for `H17_F` yields **$\Delta k_{\max} = 67.2\ [0.0, 117.6]\ \mathrm{W\,m^{-1}\,K^{-1}}$** (median [p16, p84], $P(\Delta k_{\max} \ge 50) = 54.4\%$; $N=5000$: med $74.7$, $P\ge 50 = 55.4\%$) when onset-aware, versus **$117.4\ [0.0, 147.5]\ \mathrm{W\,m^{-1}\,K^{-1}}$** ($N=5000$: med $119.0$) when rate-only (ignoring the $-3.4\ \mathrm{Gyr}$ onset bottleneck).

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
| **Davies & Greenwood (2021 in press / 2023)**, Wiley *Core-Mantle Coevolution* | via Wilson (2022) p. 8 & Wilson (2023) p. 2 | **Secondary citation only** | MgO precipitation rates `0, 0.3, 1.5e-5 K^-1` (`Fixed_DG21_1.5e-5`) |
| **Badro et al. (2018)** (`2018GL080405`), **Du et al. (2017, 2019)** (`2017GL075283`, `2019GL083017`), **Mittal et al. (2020)** (`10.1016/j.epsl.2019.116030`), **Helffrich et al. (2020)** (`2020GL089218`), **Zhang et al. (2022)** (`2021GL096749`), **O'Rourke & Stevenson (2016)** (`nature16495`), **O'Rourke et al. (2017)** (`10.1016/j.epsl.2016.10.057`), **Pozzo et al. (2019)** (`PhysRevX.9.041018`) | Publisher pages / OpenAlex metadata | **Abstract/metadata/secondary-citation only** (bot-gated/closed; skipped) | Qualitative reconciliation and published rate ranges cited via Landeau (2022), Wilson (2023), & Insixiengmay & Stixrude (2025) |

**Closest prior quantitative result on `still_open`:** Landeau et al. (2022) reports heuristic pre-ICN limits ($k_{\max}\approx 100$ thermal-only, $\approx 130$ for MgO at $0.5\times10^{-5}\ \mathrm{K}^{-1}$, $\approx 350\ \mathrm{W\,m^{-1}\,K^{-1}}$ for $\mathrm{SiO_2}$ at $4\times10^{-5}\ \mathrm{K}^{-1}$). Insixiengmay & Stixrude (2025, arXiv:2409.07681v1) concludes that pure liquid–liquid MgO exsolution on the MgO–Fe join stays $<2\times 10^{-5}\ \mathrm{K}^{-1}$ below $7500\ \mathrm{K}$ at $145\ \mathrm{GPa}$ (insufficient to meet O'Rourke et al. 2017's threshold) and initiates bottom-up ($dT_C/dP = 24 > 7\ \mathrm{K\,GPa^{-1}}$), without computing $\Delta k_{\max}$ or multi-component Fe–Mg–Si–O competition. No opened 2022–2026 paper harmonizes $\mathrm{SiO_2}$, B1 $\mathrm{MgO}$, liquid-pyrolite $\mathrm{MgO}$, and $(\mathrm{Mg,Fe})\mathrm{O}$ onto a common chemical-potential framework and computes $\Delta k_{\max}$ for an uninterrupted $\ge 3.4\ \mathrm{Gyr}$ dynamo across coupled ODE evolution, onset-time bottleneck, adiabatic gradient, radiogenic K/U/Th, $Q_{\mathrm{CMB}}(t)$, radial $k(r)$, ohmic threshold, oxide latent heat, and bulk-vs-diffusive transport.

---

## 2. Harmonized Thermodynamic Framework (`thermo_model.py`)

### 2.1 Liquid-Metal Activity Model
For liquid $\mathrm{Fe}_{1-x_{\mathrm{Mg}}-x_{\mathrm{Si}}-x_{\mathrm{O}}}\mathrm{Mg}_{x_{\mathrm{Mg}}}\mathrm{Si}_{x_{\mathrm{Si}}}\mathrm{O}_{x_{\mathrm{O}}}$, we enforce exact Gibbs–Duhem consistency via the quadratic Unified Interaction Parameter Formalism (UIFF; Darken 1967 / Pelton & Bale 1986 / Ma 2001):
$$\frac{G^{\mathrm{ex}}}{nRT} = \frac{1}{2}\sum_{i,j \in \{\mathrm{Mg,Si,O}\}} e_{ij}(T)\,x_i x_j, \qquad e_{ij}(T) = \varepsilon_i^j(T_{\mathrm{ref}})\frac{T_{\mathrm{ref}}}{T}, \quad T_{\mathrm{ref}} = 1873\ \mathrm{K},$$
$$\ln\gamma_{\mathrm{Fe}} = -\frac{1}{2}\sum_{i,j} e_{ij}(T)\,x_i x_j, \qquad \ln\gamma_k = \ln\gamma_{\mathrm{Fe}} + \sum_j e_{kj}(T)\,x_j.$$
- Numerical Gibbs–Duhem check: $\max_k \left|\partial(G^{\mathrm{ex}}/RT)/\partial n_k - \ln\gamma_k\right| = 5.27\times 10^{-11}$.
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
   - Crucially, Wilson (2022) models **Si-only** precipitation (not $\mathrm{SiO_2}$, where $M_{\mathrm{SiO_2}}/M_{\mathrm{Si}} = 2.14$). Accordingly, our benchmark `Fixed_W22Fig2_3e-5` converts the upper-end $1.4\times 10^{-5}\ \mathrm{K}^{-1}$ Si mass-fraction rate into equivalent $\mathrm{SiO_2}$ with O co-precipitation ($1.4\times 10^{-5} \times 2.14 \approx 3.0\times 10^{-5}\ \mathrm{K}^{-1}$).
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
**Exact inner-core Fe+O mass conservation fix (eliminating pre-revision O ratchet):** In the previous revision draft, advancing `m_liq[2]` via a one-way `dm_O_rej` increment whenever `r_ic_new > r_ic_old` created a `1/dt` ratchet at small $\Delta t$ (causing `Fixed_H17_4e-5` at `dt=1.0 Myr` to miss its bracket and `O=8 wt%` to fail to reach $1221\ \mathrm{km}$ and clamp at $T_{\mathrm{lo}}=3500\ \mathrm{K}$). We replaced this with `solve_ic_step`, which solves $T_a(r_{\mathrm{ic}})=T_m(r_{\mathrm{ic}}, x_{\mathrm{O},l}(r_{\mathrm{ic}}))$ simultaneously with exact bidirectional Fe and O mass conservation between outer and inner core (`int_rho_sol_cum`). Present-day `w_O` for `Fixed_H17_4e-5` now stays identically `5.260%` across `dt=20/10/5/2/1 Myr`, energy conservation holds to **`3.54e-16`** max relative error, and `O=8 wt%` brackets cleanly (`T0=4758.4 K`, `icn=1.060 Gyr`, `w_O(0)=8.415%` for no-exsolution; `T0=4964.9 K`, `icn=0.460 Gyr` for fp-exsolution). Each exsolving run is compared to a **matched non-exsolving control** starting from the exact post-initial-dump oxygen content.

---

## 4. Phase Saturation Order, Exsolution Rates, Buoyancy, and $\Delta k_{\max}$

### 4.1 Phase Saturation Map & Composition Space (`fig1_phase_saturation.png`, `phase_grid.csv`)
![Phase saturation order, saturation temperatures, and ODE Delta k_max map](fig1_phase_saturation.png)

- **180-row 3D grid (`phase_grid.csv`, explicit `shoot_ok_fp`, `shoot_ok_no`, `T0_fp_K`, `T0_no_K`, `T_clamped` flags):**
  - When $\mathrm{Mg} = 0$: $\mathrm{SiO_2}$ saturates first in **29/36** compositions under Hirose (2017); **35/36** converge with `shoot_ok=1` (`Mg=0, Si=0, O=8` has `r_ic_err=+15.4 km`, flagged `shoot_ok_fp=0`), and **9/35** give $\Delta k_{\max} \ge 20\ \mathrm{W\,m^{-1}\,K^{-1}}$.
  - When $\mathrm{Mg} = 1.0\ \mathrm{wt\%}$: solid B1 $(\mathrm{Mg,Fe})\mathrm{O}$ saturates first ($\ge 5860\text{--}6000\ \mathrm{K}$) in **36/36** compositions under both H17 and W22, rapidly precipitating $>95\%$ of initial Mg (if equilibrium holds) before $4500\ \mathrm{K}$; $\mathrm{SiO_2}$ precipitates second upon further cooling. **35/36** cells satisfy `shoot_ok=1` (only `Mg=1, Si=1, O=8` sits at the tolerance edge, `r_ic_err=+10.0 km`, cleanly masked grey as **`N/C`** in `fig1c`). `Mg=1, Si=0, O=8` now converges cleanly to **$-2.84\ \mathrm{W\,m^{-1}\,K^{-1}}$** (older no-exsolution ICN vs O-depleted fp run, not a clamping artifact). Exactly **7/35** converged compositions reach $\Delta k_{\max} \ge 20\ \mathrm{W\,m^{-1}\,K^{-1}}$ under H17 (`Si>=4, O>=5`: **92–126 W m$^{-1}$ K$^{-1}$**; `Si=2, O=8`: **94**; `Si=8, O=3`: **20**), while **0/36** reach $20\ \mathrm{W\,m^{-1}\,K^{-1}}$ under the raw W22 Van 't Hoff anchor (and **19/36** under liquid-pyrolite-buffered MgO).
  - When $\mathrm{Mg} = 0.01\ \mathrm{wt\%}$ (`fig1a`), $\mathrm{SiO_2}$ saturates first above the diagonal from `(Si=2, O=5)` to `(Si=8, O=1.5)`. Under liquid-pyrolite MgO (`fig1b`, `Mg=0.2 wt%`), $\mathrm{SiO_2}$ saturates first in **33.9%** of `(Si, O)` space at $N_g=11$ (**33.55%** at $N_g=41$).

### 4.2 Archetype Reconciliation Table ($Q_{\mathrm{CMB}} = 11 + 2|t|\ \mathrm{TW}$, $r_{\mathrm{ic}}(0)=1221\ \mathrm{km}$, $\Delta t = 5\ \mathrm{Myr}$, $E_J \ge 0$, all 21/21 `strict=True`)

*Units:* $\dot{m}_{\mathrm{ox}}/dT_{\mathrm{CMB}}$ in $\mathrm{kg\,K^{-1}}$ ($r_{\mathrm{ox}} \times M_{\mathrm{core}}$, $M_{\mathrm{core}} = 1.935\times 10^{24}\ \mathrm{kg}$); $k_{\max}$ and $\Delta k_{\max}$ in $\mathrm{W\,m^{-1}\,K^{-1}}$.

| Case (wt% Mg/Si/O) | 1st Phase | $T_{\mathrm{sat}}$ (K) | Onset (Ga) | Dump (%) | Mean Pre-ICN $r_{\mathrm{ox}}$ (K$^{-1}$) | Mean $dm_{\mathrm{ox}}/dT$ (kg K$^{-1}$) | Mean $F_{\mathrm{ex}}$ (kg s$^{-1}$) | Mean $Q_{\mathrm{ex}}$ (TW) | $k_{\max}^0$ | $k_{\max}^{\mathrm{ex}}$ | **$\Delta k_{\max}$** | $\tau_{\mathrm{ICN}}$ (ex/no, Ga) | $t_{\mathrm{crit}}$ (Ga) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `H17_S` (0/2/5) | $\mathrm{SiO_2}$ | 4551 | 3.00 | 0.00 | $4.75\times 10^{-5}$ | $9.20\times 10^{19}$ | $5.49\times 10^{5}$ | 4.42 | 95.95 | 111.57 | **+15.62** | 0.900 / 1.000 | −3.00 |
| `H17_F` (0/5/3) | $\mathrm{SiO_2}$ | 4723 | 2.48 | 0.00 | $4.01\times 10^{-5}$ | $7.76\times 10^{19}$ | $4.26\times 10^{5}$ | 3.43 | 89.26 | 100.99 | **+11.73** | 0.770 / 0.950 | −2.48 |
| `H17_R` (0/8.5/3) | $\mathrm{SiO_2}$ | 5044 | 3.53 | 0.00 | $5.55\times 10^{-5}$ | $1.07\times 10^{20}$ | $6.39\times 10^{5}$ | 5.14 | 88.94 | 175.41 | **+86.47** | 0.765 / 0.950 | 0.00 |
| `W22_lowO` (0/4.3/1.1) | $\mathrm{SiO_2}$ | 3419 | — | 0.00 | 0 | 0 | 0 | 0 | 83.47 | 83.48 | **0.00** | 0.895 / 0.895 | −0.90 |
| `W22_hiO` (0/2/5) | fp | 3803 | — | 0.00 | 0 | 0 | 0 | 0 | 95.95 | 95.95 | **0.00** | 1.000 / 1.000 | −1.00 |
| `W22_modO` (0/5/3) | fp | 3729 | — | 0.00 | 0 | 0 | 0 | 0 | 89.26 | 89.31 | **+0.05** | 0.955 / 0.950 | −0.95 |
| `Badro16` (1.5/0/5) | MgO | 5760 | 4.50 | 1.43 | $6.87\times 10^{-6}$ | $1.33\times 10^{19}$ | $1.22\times 10^{5}$ | 0.98 | 94.63 | 113.07 | **+18.44** | 0.995 / 1.000 | −1.00 |
| `W23_liqpyr` (1/0/5) | MgO | 5653 | 4.50 | 1.24 | $1.95\times 10^{-6}$ | $3.77\times 10^{18}$ | $3.71\times 10^{4}$ | 0.30 | 94.96 | 97.77 | **+2.81** | 1.005 / 1.005 | −1.01 |
| `W23_liqpyr_MgOnly` | MgO | 5653 | 4.50 | 0.76 | $1.12\times 10^{-6}$ | $2.17\times 10^{18}$ | $2.16\times 10^{4}$ | 0.17 | 96.39 | 98.40 | **+2.02** | 1.015 / 1.005 | −1.01 |
| `W23_B1` (1/0/5) | B1 MgO | ≥6000 | 4.50 | 1.55 | $5.28\times 10^{-7}$ | $1.02\times 10^{18}$ | $1.02\times 10^{4}$ | 0.08 | 94.54 | 95.34 | **+0.80** | 0.995 / 0.995 | −1.00 |
| `FP_1Mg_2Si_5O` | fp→$\mathrm{SiO_2}$ | ≥6000 | 4.50 | 1.63 | $3.79\times 10^{-5}$ | $7.34\times 10^{19}$ | $4.12\times 10^{5}$ | 3.31 | 94.14 | 109.03 | **+14.89** | 0.865 / 0.990 | −2.46 |
| `FP_f5_1Mg_2Si_5O` | fp→$\mathrm{SiO_2}$ | ≥6000 | 4.50 | 1.55 | $3.81\times 10^{-5}$ | $7.37\times 10^{19}$ | $4.19\times 10^{5}$ | 3.37 | 94.19 | 109.72 | **+15.52** | 0.865 / 0.990 | −2.48 |
| `FP_1Mg_5Si_3O` | fp→$\mathrm{SiO_2}$ | ≥6000 | 4.50 | 1.52 | $1.89\times 10^{-5}$ | $3.66\times 10^{19}$ | $1.97\times 10^{5}$ | 1.58 | 87.55 | 95.28 | **+7.73** | 0.765 / 0.940 | −1.58 |
| `FP_W22` (1/4.3/1.1) | fp | ≥6000 | 4.50 | 1.12 | $3.67\times 10^{-6}$ | $7.10\times 10^{18}$ | $6.17\times 10^{4}$ | 0.50 | 82.14 | 87.63 | **+5.49** | 0.875 / 0.880 | −0.88 |
| `Fixed_Deng24_1e-6` (5 O) | fixed | — | 4.50 | 0 | $1.00\times 10^{-6}$ | $1.93\times 10^{18}$ | $1.64\times 10^{4}$ | 0.13 | 96.32 | 101.17 | **+4.84** | 1.010 / 1.005 | −1.01 |
| `Fixed_Du19_5e-6` (5 O) | fixed | — | 4.50 | 0 | $5.00\times 10^{-6}$ | $9.67\times 10^{18}$ | $9.29\times 10^{4}$ | 0.75 | 96.32 | 123.85 | **+27.52** | 1.035 / 1.005 | −1.04 |
| `Fixed_DG21_1.5e-5` (5 O) | fixed | — | 4.50 | 0 | $1.50\times 10^{-5}$ | $2.90\times 10^{19}$ | $2.55\times 10^{5}$ | 2.05 | 96.32 | 172.28 | **+75.96** | 1.090 / 1.005 | −1.09 |
| `Fixed_W22Fig2_3e-5` (1.1 O) | fixed | — | 4.50 | 0 | $3.00\times 10^{-5}$ | $5.80\times 10^{19}$ | $4.51\times 10^{5}$ | 3.63 | 83.65 | 168.74 | **+85.09** | 1.065 / 0.900 | 0.00 |
| `Fixed_H17_4e-5` (5 O) | fixed | — | 4.50 | 0 | $4.00\times 10^{-5}$ | $7.74\times 10^{19}$ | $5.64\times 10^{5}$ | 4.53 | 96.32 | 251.04 | **+154.72** | 1.225 / 1.005 | 0.00 |
| `Fixed_H17_4e-5_Ts4500` | fixed | 4500 | 3.42 | 0 | $4.00\times 10^{-5}$ | $7.74\times 10^{19}$ | $5.64\times 10^{5}$ | 4.53 | 96.32 | 251.03 | **+154.71** | 1.230 / 1.005 | 0.00 |
| `Fixed_H17_4e-5_Ts4200` | fixed | 4200 | 2.04 | 0 | $1.49\times 10^{-5}$ | $2.88\times 10^{19}$ | $1.92\times 10^{5}$ | 1.54 | 96.32 | 107.51 | **+11.19** | 1.230 / 1.005 | −2.04 |

**Why literature estimates disagree (explicit reconciliation):**
1. **$\mathrm{SiO_2}$ (Hirose 2017) vs $\mathrm{MgO}$ / ferropericlase (Badro 2016 / Wilson 2023 / Du 2019 / Deng 2024 / Insixiengmay & Stixrude 2025):** Two multipliers produce the $\sim 10\text{--}50\times$ power gap: (i) *rate on the saturation curve*: $\mathrm{SiO_2}$ keeps wt%-level Si and O simultaneously at $4000\text{--}4500\ \mathrm{K}$ ($r_{\mathrm{ox}}\sim 3\text{--}5\times 10^{-5}\ \mathrm{K}^{-1}$), whereas solid B1 $\mathrm{MgO}$/fp drops to $\lesssim 0.01\ \mathrm{wt\%\ Mg}$ ($10^{-7}\text{--}10^{-6}\ \mathrm{K}^{-1}$), liquid-pyrolite MgO sits between ($1\text{--}7\times 10^{-6}\ \mathrm{K}^{-1}$), and Insixiengmay & Stixrude (2025) independently confirm that pure liquid–liquid MgO–Fe exsolution remains $<2\times 10^{-5}\ \mathrm{K}^{-1}$ below $7500\ \mathrm{K}$ at $145\ \mathrm{GPa}$; (ii) *Hadean dump vs BMO buffering*: Badro (2016) omits $\varepsilon_{\mathrm{Mg}}^{\mathrm{O}}$ ($\Delta k_{\max}=+18.4$), whereas B1 $(\mathrm{Mg,Fe})\mathrm{O}$ dumps excess Mg above $4500\ \mathrm{K}$ and adds only $+0.8\text{--}4.8\ \mathrm{W\,m^{-1}\,K^{-1}}$ afterwards. Moreover, Insixiengmay & Stixrude (2025) highlight a **pressure-dependence obstacle**: $dT_C/dP = 24\ \mathrm{K\,GPa^{-1}} > \Gamma = 7\ \mathrm{K\,GPa^{-1}}$ pushes MgO immiscibility to begin at the *bottom* of the core rather than the top (consistent with a suppressed or non-convecting dynamo unless multi-component interactions invert $dT_{\mathrm{sat}}/dP$).
2. **Static pre-ICN vs uninterrupted $\ge 3.4\ \mathrm{Gyr}$ dynamo:** Even $4\times 10^{-5}\ \mathrm{K}^{-1}$ $\mathrm{SiO_2}$ yields only $+11.2\ \mathrm{W\,m^{-1}\,K^{-1}}$ (`Ts4200`) unless saturation begins before $-3.4\ \mathrm{Gyr}$ (`Ts4500`: $+154.7$).
3. **Inner-core age feedback:** Constant-O exsolution makes the inner core **older** (`1.005 -> 1.225 Gyr` for `Fixed_H17_4e-5`), whereas stoichiometric $\mathrm{SiO_2}$ precipitation depletes O, raising $T_m(0)$ and making the inner core **younger** (`0.950 -> 0.770 Gyr` for `H17_F`).

![Core thermal evolution, inner core growth, and entropy balance](fig3_thermal_evolution_entropy.png)

### 4.3 Transport Regimes: Equilibrium Bulk Core vs Diffusive/Barodiffusive Trapping (`fig2_exsolution_rates_transport.png`)
![Exsolution rates vs T_CMB and diffusive/barodiffusive trapping suppression](fig2_exsolution_rates_transport.png)

Solving the 1D spherical Crank–Nicolson diffusion–barodiffusion PDE ($\partial_t c = r^{-2}\partial_r[r^2 D(\partial_r c - k_P \rho g P^{-1} c)]$, $3.4\ \mathrm{Gyr}$ cooling by $400\ \mathrm{K}$):
- **Barodiffusive-equilibrium initial condition (`eq_init=True`, primary — isolates pure cooling-driven precipitation):** Initialized at the exact discrete zero-flux equilibrium $c_{\mathrm{init}}(r) \propto \exp(a_{\mathrm{baro}}(r - R_c))$ anchored at $c_0 = 0.05$ at $R_c$. At zero cooling ($\Delta T = 0$), cumulative removed mass is identically zero for all $k_P \in \{0, 1, 10, 16\}$ (`|dm| <= 1.14e-5 kg/m^2`, $\sim 10^{-13}$ relative to cooling yield).
  - Pure Fickian ($k_P = 0$) matches the analytical Carslaw & Jaeger linear-ramp planar limit $4\sqrt{Dt/\pi}/R_c$ to $0.035\text{--}0.61\%$ (residual = spherical curvature): `D = 1e-10 / 1e-9 / 1e-8 m^2/s` $\to$ suppression = **`0.00212 / 0.00671 / 0.02111`** (**472× / 149× / 47× weaker** than bulk equilibrium).
  - Increasing barodiffusion ($k_P = 0 / 1 / 10 / 16$) slightly *reduces* cooling-driven yield because the equilibrium profile already concentrates light element near the CMB (lower interior concentration gradient): **`0.00671 -> 0.00669 / 0.00653 / 0.00642`** ($D=10^{-9}$) and **`0.02111 -> 0.02093 / 0.01939 / 0.01843`** ($D=10^{-8}$).
- **Uniform initial condition (`eq_init=False`, secondary sensitivity — barodiffusive relaxation/pumping proportional to physical $c_0$):** Because a uniform profile is *out* of barodiffusive equilibrium, $c_0$ is not arbitrary when $k_P > 0$. At $c_0 = 0.05$ (Si/O), transient pumping raises apparent yield to `0.00671 / 0.00691 / 0.00880 / 0.01005` ($D=10^{-9}$) and `0.02111 / 0.02318 / 0.04177 / 0.05417` ($D=10^{-8}$, where $66.0\%$ of the $k_P=16$ yield is initial-condition relaxation rather than cooling!); at $c_0 = 0.001$ (Mg), the pumping contribution is negligible (`0.00671 -> 0.00650` at $D=10^{-9}$, `0.02111 -> 0.01914` at $D=10^{-8}$). Either way, any trapped non-convecting CMB skin layer suppresses $\Delta k_{\max}$ from $+126.8$ to **$\lesssim 0.3\text{--}2.7\ \mathrm{W\,m^{-1}\,K^{-1}}$** (pure cooling) or **$\le 6.9$** (uniform-IC pumping at $c_0=0.05$).
- **Partial convective mixing (`eff` sweep, $3\ \mathrm{wt\%\ O}$):** `eff = 1.0 / 0.5 / 0.25 / 0.1 / 0.01` gives $\Delta k_{\max} = +126.8 / +91.2 / +49.3 / +20.8 / +2.1\ \mathrm{W\,m^{-1}\,K^{-1}}$ (`H17_4e-5`) and $+25.6 / +13.1 / +6.6 / +2.6 / +0.3$ (`Du19_5e-6`).
- **Strict unstratified-CMB criterion ($F_o + F_{\mathrm{ex}} \ge 0$ at $R_c$):** cuts $k_{\max}$ roughly in half (`71.44` no exsol; `81.41` at $5\times10^{-6}$; `140.50` at $4\times10^{-5}\ \mathrm{K}^{-1}$, all limited at $t=0$).

---

## 5. Sensitivity Analysis & Monte Carlo Uncertainty (`fig4_delta_kmax_sensitivity.png`)

![Sensitivity of Delta k_max and Monte Carlo uncertainty distributions](fig4_delta_kmax_sensitivity.png)

Summary of key sensitivities ($3\ \mathrm{wt\%\ O}$ baseline, $Q_{\mathrm{CMB}}=11+2|t|\ \mathrm{TW}$ unless noted; full table in `results_summary.json`):

- **Adiabatic gradient:** $\gamma_G = 1.3 / 1.5 / 1.7$ gives $\Delta k_{\max} = +168.9 / +126.8 / +98.2\ \mathrm{W\,m^{-1}\,K^{-1}}$ (`H17_4e-5`), $+33.5 / +25.6 / +20.3$ (`Du19_5e-6`), and $+7.2 / +11.1 / +13.2$ (`H17_F`). Switching to the shallower constant-$\alpha_c$ adiabat (`davies2015`, $\alpha_c = 10^{-5}$, $c_c = 800$) raises active-rate $\Delta k_{\max}$ to **$+298.6$** (`H17_4e-5`), **$+57.8$** (`Du19_5e-6`), and **$+10.1$** (`Deng24_1e-6`), while `H17_F` drops to **$-3.82$** because delayed saturation and O depletion postpone ICN from $0.78$ to $0.48\ \mathrm{Gyr}$.
- **$Q_{\mathrm{CMB}}(t)$ & inner-core age (sharp cliff for `H17_F`):**
  - Constant $8\ \mathrm{TW}$ ($\tau_{\mathrm{ICN}}=1.43/1.13\ \mathrm{Gyr}$): `H17_F` $\Delta k_{\max} = \mathbf{+94.79}$ ($52.04\to 146.84$).
  - Constant $10\text{--}18\ \mathrm{TW}$ ($\tau_{\mathrm{ICN}}=1.15\text{--}0.64\ \mathrm{Gyr}$): `H17_F` $\Delta k_{\max} = \mathbf{-0.23\text{ to }-0.35}$ because $T_{\mathrm{CMB}}(-3.4\ \mathrm{Gyr}) \ge 4746\ \mathrm{K} > T_{\mathrm{sat}}$ ($4723\ \mathrm{K}$)! Meanwhile active-rate `H17_4e-5` scales smoothly from $+91.23$ ($8\ \mathrm{TW}$) to $+190.06$ ($18\ \mathrm{TW}$).
  - Coupled Arrhenius mantle (`coupled_mantle_f5`, $\tau_{\mathrm{ICN}}=0.82/0.58\ \mathrm{Gyr}$): `H17_F` $= \mathbf{+42.38}$ ($109.50\to 151.88$); `H17_4e-5` $= +137.72$; `Du19_5e-6` $= +31.06$.
- **Radiogenic heating (K, U+Th):** $K = 0 / 100 / 250 / 500\ \mathrm{ppm}$ yields $+126.8 / +120.0 / +109.4 / +34.9\ \mathrm{W\,m^{-1}\,K^{-1}}$ (`H17_4e-5`; drop at $500\ \mathrm{ppm}$ as $t_{\mathrm{crit}}$ jumps to $-3.4\ \mathrm{Gyr}$) and $+25.6 / +24.3 / +21.5 / +16.8$ (`Du19_5e-6`). Present-day U+Th ($1 / 2\ \mathrm{TW}$) yields $+113.2 / +99.2$ (`H17_4e-5`) and $+23.8 / +21.9$ (`Du19_5e-6`).
- **Ohmic dissipation threshold ($\Phi_J \ge \Phi_{\min}$):** Raising $\Phi_{\min}$ from $0$ to $1.0\ \mathrm{TW}$ lowers both $k_{\max}^0$ ($89.85\to 46.45$) and $k_{\max}^{\mathrm{ex}}$ ($216.65\to 171.81$) nearly equally, keeping $\Delta k_{\max}$ almost invariant (`+126.80 -> +125.35` for `H17_4e-5`; `+25.58 -> +25.56` for `Du19_5e-6`; `+4.46 -> +4.45` for `Deng24_1e-6`).
- **Radial conductivity profile $k(r)$:** `uniform` / `high_cmb` / `low_cmb` yield $\Delta k_{\max}$ (at CMB) $= +126.8 / +120.9 / +80.2$ (`H17_4e-5`) and $+25.6 / +24.4 / +16.2$ (`Du19_5e-6`).
- **Oxide latent heat ($L_{\mathrm{ox}}$):** $0 / 4.3 / 8.0\ \mathrm{MJ\,kg^{-1}}$ yields $+126.8 / +109.8 / +97.2\ \mathrm{W\,m^{-1}\,K^{-1}}$ (`H17_4e-5`).
- **Dynamo window ($3.4 / 3.5 / 4.0\ \mathrm{Gyr}$):** Unchanged (`+11.08` for `H17_F`, `+25.58` for `Du19_5e-6`) because $t_{\mathrm{crit}} \ge -2.48\ \mathrm{Gyr}$.
- **Monte Carlo thermodynamic uncertainty ($N = 2000$ primary; checked at $N = 5000$):**
  - `H17_F` $\mathrm{SiO_2}$ ($5\ \mathrm{Si}, 3\ \mathrm{O}$): $T_{\mathrm{sat}} = 4710\ [4204, 5310]\ \mathrm{K}$; **onset-aware $\Delta k_{\max} = 67.2\ [0.0, 117.6]\ \mathrm{W\,m^{-1}\,K^{-1}}$** ($P\ge 20 = 58.4\%$, $P\ge 50 = 54.4\%$; $N=5000$: med $74.7\ [0.0, 118.1]$, $P\ge 50 = 55.4\%$); **rate-only $\Delta k_{\max} = 117.4\ [0.0, 147.5]$** ($N=5000$: med $119.0$).
  - `W23_liqpyr` $\mathrm{MgO}$ ($1\ \mathrm{Mg}, 5\ \mathrm{O}$): $\Delta k_{\max} = 5.9\ [4.1, 8.4]\ \mathrm{W\,m^{-1}\,K^{-1}}$ ($N=5000$: med $6.1\ [4.2, 8.7]$).
  - `B1/fp` $\mathrm{MgO}$ ($1\ \mathrm{Mg}, 5\ \mathrm{O}$): $\Delta k_{\max} = 3.4\ [2.3, 10.4]\ \mathrm{W\,m^{-1}\,K^{-1}}$ ($N=5000$: med $3.4\ [2.3, 9.5]$); the heavy upper tail ($p_{95}=170.0$) arises from the $\sim 12\%$ of draws where large uncertainty in $\varepsilon_{\mathrm{O}}^{\mathrm{O}}$ / $K_D^{\mathrm{O}}$ triggers early bulk FeO saturation above $4313\ \mathrm{K}$.

---

## 6. Numerical Convergence Verification (`convergence_checks.csv`)

Every numerical discretization was refined **one level beyond** the relied-on setting.

| Study | Parameter (*relied*) | Primary Metric | Auxiliary Metric | Change to Next Finer |
|---|---|---|---|---|
| Radial grid $N_r$ | 201 / 501 / **1001** / 2001 / 4001 | $k_{\max}$: 216.553 / 216.625 / **216.509** / 216.527 / 216.528 | $E_k(100)$: 491.729 / 491.697 / **491.692** / 491.691 / 491.691 | 0.008% ($k_{\max}$), 0.0002% ($E_k$) |
| Coupled ODE $\Delta t$ (Myr, `H17_F`) | 20 / 10 / **5** / 2 / 1 | $k_{\max}$: 100.910 / 100.934 / **100.987** / 100.970 / 100.971 | $\tau_{\mathrm{ICN}}$: 0.760 / 0.770 / **0.770** / 0.770 / 0.771 | 0.017% (5→2), 0.015% (5→1) |
| Fixed ODE $\Delta t$ (Myr, `Fixed_H17_4e-5`) | 20 / 10 / **5** / 2 / 1 | $k_{\max}$: 251.033 / 251.033 / **251.041** / 251.033 / 251.033 | $\tau_{\mathrm{ICN}}$: 1.220 / 1.230 / **1.225** / 1.228 / 1.229 | 0.003% (5→2 & 5→1) |
| Diffusion PDE $N_z=N_t$ ($D=10^{-9}, k_P=0$) | 100 / 200 / **400** / 800 | cum. supp.: 0.0067225 / 0.0067086 / **0.0067052** / 0.0067043 | err vs planar: 0.077% / 0.130% / **0.181%** / 0.194% | 0.013% (2nd order) |
| Diffusion PDE $N_z=N_t$ ($D=10^{-8}, k_P=16$, eq-IC) | 200 / **400** / 800 | cum. supp.: 0.0184394 / **0.0184286** / 0.0184260 | $H$: 393.1 km | 0.014% |
| Comp. grid $N_g$ (`liq_pyr`, 0.2 Mg) | 6 / **11** / 21 / 41 | $f_{\mathrm{SiO_2}}$: 0.36111 / **0.33884** / 0.33560 / 0.33551 | cells: 36 / **121** / 441 / 1681 | 0.0032 (11→21), 0.0001 (21→41) |
| MC samples $N$ (`H17_F` onset-aware, indep. draw) | 500 / 1000 / **2000** / 5000 | med: 76.10 / 70.87 / **68.06** / 70.25 | $P(\ge 50)$: 56.4% / 54.2% / **53.6%** / 54.3% | 0.7 pp on $P(\ge 50)$ |
| MC samples $N$ (`H17_F` rate-only, indep. draw) | 500 / 1000 / **2000** / 5000 | med: 115.29 / 117.18 / **117.97** / 118.24 | `W23_liqpyr` med: 6.10 / 6.07 / **6.05** / 6.05 | 0.2% (2000→5000) |

---

## 7. Weakest Step & Remaining Open Questions

**Weakest step:** Extrapolation of the harmonized thermodynamic solubility surface—specifically (i) the large offset ($\sim 40\times$ in $K_d^{\mathrm{Si}}$ at $4500\ \mathrm{K}$) between Hirose et al. (2017)'s empirical $\mathrm{SiO_2}$ model and Wilson et al. (2022)'s raw 2-point DFT $K_d^{\mathrm{Si}}$ anchor (which shifts `H17_F`'s $T_{\mathrm{sat}}$ across the razor-sharp $-3.4\ \mathrm{Gyr}$ onset cliff and moves $\Delta k_{\max}$ from $+127\ \mathrm{W\,m^{-1}\,K^{-1}}$ down to $0$), and (ii) our quadratic UIFF fit of $\varepsilon_{\mathrm{Mg}}^{\mathrm{O}} = -37.01 \pm 3.16$ and $\varepsilon_{\mathrm{Mg}}^{\mathrm{Si}} = -19.54 \pm 9.61$ from only 6 DFT points in Wilson et al. (2023) Tables 2–3, together with $K_{\mathrm{sp}}^{\mathrm{FeO,B1}}$ anchored to $\mathrm{Fe\text{--}Si\text{--}O}$ $K_D^{\mathrm{O}}$ rather than direct $\mathrm{Fe\text{--}Mg\text{--}O}$ free energies (Pozzo et al. 2019 and Deng 2024 full tables were behind bot gates). Secondarily, coupling to a self-consistent crystallizing basal magma ocean (BMO) and 3D double-diffusive rotating MHD dynamos lies outside this 1D model.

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

- `thermo_model.py` — Harmonized Fe–Mg–Si–O Gibbs–Duhem UIFF, $K_{\mathrm{sp}}(P,T)$ fits, ferropericlase solid solution, multi-phase stoichiometric equilibrium solver.
- `core_evolution.py` — 1D PREM core structure, exact bidirectional Fe+O mass-conserving energy/entropy ODE solver (`labrosse2015` Grüneisen & `davies2015` constant-$\alpha_c$), widened/flagged `shoot_T_cmb_init`, $k_{\max}$ solver, and vectorized equilibrium-IC spherical diffusion–barodiffusion Crank–Nicolson PDE solver.
- `run_all.py` — Unified single-source-of-truth suite producing `results_summary.json`, `phase_grid.csv`, `convergence_checks.csv`, and `fig1`–`fig4` (`1824.3 s` on 1 CPU core).
- `reproduce.sh` — Runs the complete unified pipeline (`bash submission/PC-005117/reproduce.sh`, 1 CPU core, `<4 GB` RAM).
