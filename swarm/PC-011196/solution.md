# PC-011196: Amplification of an Electroweak-Scale Chiral Energy Bias by Prebiotic Autocatalysis

**Verdict:** `partial` (rigorous analytical bounds, independent audit of Hochberg et al. 2023, calibrated Soai benchmark, exact Higgs–Blackmond 2025 destructive-network analysis using measured Yu 2024 + Deng 2024 + Steen 2013 + Quack 2022 parameters, and converged stochastic/SPDE verification; a *single-species* closed prebiotic autocatalytic network with all kinetic, racemization, and PVED parameters measured/calculated on the same molecule remains experimentally unclosed).

---

## 1. Executive Summary & Main Quantitative Answer

Can an electroweak parity-violating energy difference (PVED), $|\Delta_{\rm pv} E| \approx 10^{-11}\text{–}10^{-10}\text{ J mol}^{-1}$ ($g \equiv |\Delta_{\rm pv} E|/(RT) \approx 4.03\times 10^{-15}\text{–}4.03\times 10^{-14}$ at $T = 298.15\text{ K}$, $RT = 2478.96\text{ J mol}^{-1}$; or alanine specifically: $6.2\text{ aeV} = 5.98\times 10^{-13}\text{ J mol}^{-1}$, $g = 2.41\times 10^{-16}$, Quack et al. 2022 Table 2), select the same enantiomer in $\ge 99\%$ of repeated runs of a realistic autocatalytic network once **finite-$N$ shot noise**, **thermal rate-constant fluctuations**, **imperfect mixing**, and **racemization** are all included?

Our quantitative answer splits cleanly into **exclusions** and a **conditional feasibility window**:

1. **Exact unified framework (Theorem 1):** Every $\mathbb{Z}_2$-symmetric chemical network near a simple pitchfork bifurcation reduces to $dz = (\lambda(t) z - u z^3 + h_{\rm proj})\,dt + \sigma_{\rm proj}\,dW$, yielding closed-form selection probabilities $P_{\rm sel}^{\rm step} = \Phi\!\left(\frac{|h_{\rm proj}|}{\sigma_{\rm proj}}\sqrt{\frac{2}{\lambda}}\right)$ (step), $P_{\rm sel}^{\rm ramp} = \Phi\!\left(\frac{|h_{\rm proj}|}{\sigma_{\rm proj}}\left(\frac{4\pi}{r_{\rm ramp}}\right)^{1/4}\right)$ (weakly nonlinear slow ramp), and $\mathrm{SNR}_{\rm OU} = \frac{|h|}{\sigma_0}\sqrt{1 + 1/(\lambda\tau_T)}$ (colored-OU thermal noise with correlation time $\tau_T$). Combining shot noise with $d$-dimensional diffusive mixing yields the two-sided feasibility window $V_{\min}^{\rm shot}(\lambda, k_{\rm rac}, g_{\rm eff}) \le V_{\rm coh} \le V_{\max}^{\rm mix}(D_{\rm eff}, t_{\rm sat}) = (8\pi D_{\rm eff} t_{\rm sat})^{d/2}$ (with finite-box Fourier-mode interpolation across the mixing Damköhler number $\mathrm{Da}_{\rm mix} = \lambda L^2 / D_{\rm eff}$). Once opposite-sign domains form ($V_{\rm eff} < V_{\min}^{\rm shot}$), Allen–Cahn bias-driven wall motion clears a domain only on timescale $t_{\rm sweep} \sim (g_{\rm eff}\lambda)^{-1} \ge 3.8\times 10^7\text{ yr}$ (for $g = 4.03\times 10^{-14}$, $\lambda \le 2\times 10^{-2}\text{ s}^{-1}$).

2. **Audit of Hochberg, Buhse, Micheau & Ribó (2023), *PCCP* 25, 31583:**
   - We reproduce Tables 2 and 3 via independent Itô Euler–Maruyama (EM) simulations and derive their Fig. 5 separatrix ($\xi/g \approx 10^{0.5}$) analytically from the $t=0$ biased-OU limit ($\mathrm{SNR}(\xi=g)=1.000$, $p_D=0.8415$ at $\xi=g$ and $0.5398$ at $\xi=10g$; EM gives $0.8840\pm 0.0072$ and $0.5415\pm 0.0111$).
   - **Controlled reversibility correction:** Their Table 3 enhancement ($K_{\rm eq}=10^3$ vs $10^5$) came from lowering $k_a$ ($100\to 1$), which slowed the bifurcation eigenvalue $\lambda_0$ by $111\times$ and raised $\mathrm{SNR}$ by $\sqrt{0.999/0.00900}=10.54\times$. Lowering $K_{\rm eq}$ to $10^3$ instead by raising $k_{-a}$ ($10^{-3}\to 10^{-1}$) gives **identical** EM results to Table 2 ($p_D = 0.8840$ vs $0.8840$ at $\xi=g$, $0.5415$ vs $0.5415$ at $\xi=10g$). Thus the gain is **slowdown**, not lower exergonicity per se.
   - **Physical noise corrections:** Their Eq. (4) omits the thermal correlation-time factor $\sqrt{2\tau_T}$, changing the Landau–Lifshitz volume scaling from $V^{-1/2}$ to $V^{-1/6}$ under thermal diffusion $\tau_T = V^{2/3}/(\pi^2\alpha_{\rm th})$. Moreover, equilibrium $\delta T(t)$ inside a well-mixed element is *shared* across $L$ and $D$ and cancels to $\mathcal{O}(\Delta\Delta H^\ddagger/RT \sim g)$. Even with *independent* reaction-by-reaction Landau–Lifshitz noise, Table 2 requires $V \gtrsim 10^5\text{ L}$ for thermal noise, **and** intrinsic CME shot noise requires $V_{\min}^{\rm shot} = 2.44\times 10^7\text{ L}$ at steady state ($g=4.03\times 10^{-14}$), exceeding molecular mixing $V_{\max,\rm mol} = 1.70\times 10^{-4}\text{ L}$ ($0.17\text{ mL}$, $t_{\rm sat} = 1220\text{ s}$) by **$1.4\times 10^{11}$** (requiring $D_{\rm eff} \ge 2.75\times 10^{-2}\text{ m}^2\text{ s}^{-1}$, i.e., $2.7\times 10^7\,D_{\rm mol}$).

3. **Soai reaction benchmark (Trapp 2020 measured aggregation/turnover; Blackmond 2001 ML2 reduction):**
   - At $K_{\rm het}/K_{\rm hom} \in \{2, 4, 10\}$ (Trapp 2020 Table 2 gives statistical $K_3/K_2 = 162/81 = 2$) with $k_{\rm cat}$ calibrated to 82% conversion in $1200\text{ s}$ ($25\text{ mM}$ aldehyde, $40\text{ mM}$ $i\text{Pr}_2\text{Zn}$, $2\text{ mM}$ product): $\lambda_{ee} = 2.06\text{–}4.46\times 10^{-3}\text{ s}^{-1}$ ($t_{\rm sat} = 5.6\text{–}12.1\times 10^3\text{ s}$).
   - At $g = 4.03\times 10^{-14}$ ($10^{-10}\text{ J mol}^{-1}$): shot noise requires $V_{\min}^{\rm shot} = 1.38\text{–}2.31\times 10^6\text{ L}$ ($1.38\text{–}2.31\times 10^8\text{ L}$ at $10^{-11}\text{ J mol}^{-1}$), exceeding both molecular toluene mixing ($V_{\max,\rm mol} = 3.1\text{–}9.8\text{ mL}$) and vigorous stirring ($D_{\rm eff} = 10^{-4}\text{ m}^2\text{ s}^{-1} \implies V_{\max,\rm stir} = 5.3\times 10^4\text{–}1.68\times 10^5\text{ L}$; requires $D_{\rm eff} \ge 4.06\times 10^{-4}\text{ m}^2\text{ s}^{-1}$ for $R=2$). A $10\text{ mL}$ lab flask has a pure shot-noise floor of $\Delta E_{\min} = 1.18\text{–}1.52\times 10^{-6}\text{ J mol}^{-1}$ (within one order of magnitude of the $\sim 10^{-5}\text{ J mol}^{-1}$ experimental Soai threshold cited by Quack et al. 2022 Sec. 5).

4. **Prebiotic Higgs–Blackmond (2025) destructive amino-acid/peptide network (Yu 2024 + Deng 2024 + Steen 2013):**
   - **New analytical threshold (1-compartment CSTR):** We prove that for $k_{\rm bg} = 0$, $k_{\rm rac} = 0$, $K \to 0$, and $\phi \to 0$, the destructive mechanism's critical catalytic ratio satisfies $s_c \equiv (k_{2b}/k_{1b})_c \to 3$ **independently of** $R = k_{\rm hetero}/k_{\rm homo}$ (numerically $s_c = 3.2418$ at $K=10^{-5}$ for both $R=1.27$ and $R=4.00$; $s_c = 8.93\text{–}8.98$ at $K=10^{-2}$). Measured Yu et al. (2024) `LL-Pro-Pro` selectivity ($s_{\rm raw} = 3.49$, background-subtracted $s_{\rm cat} = 4.88$) exceeds $s_c$ for $K \lesssim 10^{-3}$ when $k_{\rm bg}=0$, giving $V_{\min}^{\rm shot} = 3.31\times 10^3\text{ L} \ll V_{\max,\rm mol} = 1.38\times 10^9\text{ L}$ ($t_{\rm sat} = 1.57\times 10^4\text{ yr}$, $C_0 = 0.1\text{ M}$, $K=10^{-4}$, $g=4.03\times 10^{-14}$), and even passes at **alanine PVED** ($V_{\min}^{\rm shot} = 9.24\times 10^7\text{ L} < V_{\max,\rm mol} = 1.82\times 10^9\text{ L}$, $t_{\rm sat} = 1.88\times 10^4\text{ yr}$).
   - **Effect of measured uncatalyzed background ($k_{\rm bg} = 2.02\times 10^{-6}\text{ s}^{-1}$, Yu 2024 Table 2 entry 1):** Including $k_{\rm bg}$ **destroys** the 1-compartment CSTR bifurcation for all $C_0 < 4.97\text{ M}$ at $K=10^{-4}$ (exceeding typical aqueous solubility).
   - **2-compartment cycling Higgs–Blackmond system *with* measured $k_{\rm bg}$ and Steen (2013) sediment-catalyzed Ala racemization ($k_{\rm rac} = 2.30\times 10^{-11}\text{ s}^{-1}$ at $25^\circ\text{C}$):** `LL-Pro-Pro` + Deng (2024) ligation ($R = 1.27$ at $25^\circ\text{C}$, pD $7.5$, $C_{\rm mon}=C_{\rm dim}=0.10\text{ M}$, $\tau_{\rm eff}=1.0$, complete-ligation limit $G'(0)=R+1$) amplifies with $\rho = 1.258$ ($t_{\rm cyc} = 3.92\text{ d}$):
     - **Finite-conversion (94%) & mass-balance caveats:** Exact Compartment 2 ODE integration stopped at Deng (2024)'s measured 94% conversion yields $G'(0)_{94\%} = 2.212$ ($97.46\%$ of $R+1=2.27$) at $R=1.27$ and $G'(0)_{94\%} = 2.778$ ($88.76\%$ of $R+1=3.13$) at $R=2.13$. At $\tau_{\rm eff}=1.00$, amplification remains solid ($\rho_{94\%}=1.226$ at $R=1.27$, $1.539$ at $R=2.13$). However, the fine-tuned $\tau_{\rm eff}=0.80$ molecular-diffusion point drops from $\rho_{100\%}=1.0063$ to $\rho_{94\%}=0.9808 < 1$ (requiring $\tau_{\rm eff}\ge 0.816$, or conversion $>97\%$, to amplify). Furthermore, at $\tau_{\rm eff}=1.00$, $0.10\text{ M}$ monomer leaves $0.0368\text{ M}$ after Compartment 1, producing at most $0.00810\text{ M}$ homodimer (`LL+DD`) at 100% ligation ($R=1.27$)—requiring $\sim 12.3\times$ evaporative concentration/recycling (or a proportionally larger Compartment 2 batch) to maintain $C_{\rm dim}=0.10\text{ M}$; and $t_2 = 3.0\text{ d}$ assumes $[\text{Ac-Leu-CN}]=0.4\text{ M}$.
     - At **$10^{-10}\text{ J mol}^{-1}$** ($g=4.03\times 10^{-14}$): $V_{\min}^{\rm shot} = 1.71\times 10^4\text{ L}$, $t_{\rm sat} = 1.35\text{ yr}$ ($126$ cycles), exact colored-OU independent Landau–Lifshitz thermal $\mathrm{SNR}_{\rm LL} = 6.75$ ($\gg 2.326$; $\Delta H^\ddagger=75\text{ kJ mol}^{-1}$). Molecular diffusion alone falls short ($V_{\max,\rm mol} = 1.10\times 10^3\text{ L}$), requiring only $D_{\rm eff} \ge 6.2\times 10^{-9}\text{ m}^2\text{ s}^{-1}$ ($6.2\,D_{\rm mol}$); mild convective/wind mixing ($D_{\rm turb} = 10^{-6}\text{ m}^2\text{ s}^{-1}$) gives $V_{\max} = 3.49\times 10^7\text{ L}$.
     - **Pure molecular-diffusion window ($\tau_{\rm eff} = 0.80$, complete-ligation $\rho_{100\%} = 1.0063$; requires $>97\%$ conversion or $\tau_{\rm eff}\ge 0.816$ at 94% conversion):** $V_{\min}^{\rm shot} = 606\text{ L}$, $t_{\rm sat} = 41.0\text{ yr}$ ($4013$ cycles), $V_{\max,\rm mol} = 1.86\times 10^5\text{ L}$ ($306\times$ above $V_{\min}$), $\mathrm{SNR}_{\rm LL} = 11.17$. However, this near-threshold tune tolerates only $|\delta T_{\rm env}| < 0.063\text{ K}$ of shared cooling drift (one-sided estimate $(1 - 1/\rho) R T^2 / E_a$ at fixed $t_1$ with assumed $E_a = 75\text{ kJ mol}^{-1}$, neglecting $R(T)$'s $\Delta\Delta H \approx -3.6\text{ kJ mol}^{-1}$; vs $2.02\text{ K}$ at $\tau_{\rm eff}=1.00$) before $\rho$ drops below $1$.
     - At **$10^{-11}\text{ J mol}^{-1}$** ($\tau_{\rm eff}=1.0, R=1.27$): $V_{\min}^{\rm shot} = 1.71\times 10^6\text{ L}$ (or $6.06\times 10^4\text{ L}$ at $\tau_{\rm eff}=0.80$, below $V_{\max,\rm mol} = 2.11\times 10^5\text{ L}$ at $44.74\text{ yr}$!).
     - At **alanine PVED** ($5.98\times 10^{-13}\text{ J mol}^{-1}$, $g=2.41\times 10^{-16}$, $\tau_{\rm eff}=1.0, R=1.27$): $V_{\min}^{\rm shot} = 4.79\times 10^8\text{ L}$ ($0.00048\text{ km}^3$, small lake), requiring $D_{\rm eff} \ge 4.86\times 10^{-6}\text{ m}^2\text{ s}^{-1}$ ($4860\,D_{\rm mol}$, rounding to $4.85\text{–}4.87\times 10^{-6}$ across rounding of $V_{\min}, t_{\rm sat}$; at $D_{\rm turb}=10^{-4}\text{ m}^2\text{ s}^{-1}$, $V_{\max} = 4.46\times 10^{10}\text{ L}$).
     - **Racemization limit:** Exact critical racemization rates for `LL-Pro-Pro` ($\tau_{\rm eff}=1.0, C_{\rm dim}=0.10\text{ M}$) are $k_{\rm rac,\max} = 3.02\times 10^{-6}\text{ s}^{-1}$ ($R=1.27$), $7.73\times 10^{-6}\text{ s}^{-1}$ ($R=2.13$), $1.19\times 10^{-5}\text{ s}^{-1}$ ($R=3.0$), and $1.61\times 10^{-5}\text{ s}^{-1}$ ($R=4.0$). Free aqueous (Bada & Schroeder, $\sim 4.4\times 10^{-13}\text{–}1.6\times 10^{-12}\text{ s}^{-1}$ at $25^\circ\text{C}$) and sediment-catalyzed ($2.30\times 10^{-11}\text{ s}^{-1}$) racemization are **5–7 orders of magnitude below** $k_{\rm rac,\max}$, whereas full reversible `PL + PP + pyr + PM` equilibration measured by Yu et al. (2024) ($k_{\rm rac,cat} \approx 1.51\times 10^{-5}\text{ s}^{-1}$) exceeds $k_{\rm rac,\max}$ for $R \le 3$ and must be suppressed by removing `pyr`/`PM` (and avoiding $\text{Cu}^{2+}/\text{Al}^{3+}$).
   - **Exact $\mathbb{Z}_2$ conservation in Compartment 2:** Because every ligation event preserves $(n_L - n_D) + 2(n_{LL} - n_{DD})$, the *numerator* $n_{LL} - n_{DD} = \frac{1}{2}(n_L - n_D)$ is fixed identically at complete conversion, so conditional dimerization shot noise vanishes **at the linearized racemic limit $\varepsilon_m = 0$** ($\mathrm{Var}(\varepsilon_d' \mid n_L=n_D) = 0$, verified by exact Monte Carlo across $R=1\text{–}4$; for $\varepsilon_m \neq 0$, fluctuations in the denominator $n_{LL}+n_{DD}$ produce $\mathrm{Var}(\varepsilon_d'\mid\varepsilon_m) = \mathcal{O}(\varepsilon_m^2/N_m)$, negligible at early PVED scales), and Binomial monomer shot noise is amplified as $(1+R)^2 / N_m$.

5. **Cross-catalytic class remark:** For a symmetric two-sector cross-catalytic network (e.g., amino acids $\leftrightarrow$ sugars), center-manifold reduction yields the same pitchfork normal form. Two equal sectors with aligned-sign PVED biases gain only a factor of $\sqrt{2}$ in SNR ($2\times$ smaller $V_{\min}^{\rm shot}$), not orders of magnitude.

6. **Critical chemical-closure caveats preventing a `result` verdict:** Yu et al. (2024) measured `LL-Pro-Pro` resolving `rac`-Ala (not `rac`-Pro), whereas Deng et al. (2024) measured `Ac-Leu-CN + L-Val/L-Ala/LL-Val-Val` (not `Pro-CN + Pro`). Thus no *single-species* closed loop currently has all rate constants, racemization rate, and PVED ($\Delta_{\rm pv} E$ and $\Delta\Delta G_{\rm pv}^\ddagger$) measured/calculated on the same molecule. In addition, the 2-compartment model assumes ideal complete ligation per cycle (94% in Deng 2024), active separation of `pyr`/`PM` between compartments, and $0.1\text{ M}$ amino acid/dipeptide concentrations (far above dilute global ocean, requiring evaporative/pool concentration).

---

## 2. Sources Opened & Literature Triage (2022–2026)

All quoted numbers come strictly from **opened** primary texts/PDFs, except where explicitly marked *abstract only*:

| Reference | Status | Key data used here |
|---|---|---|
| Quack, Seyfang & Wichmann (2022), *Chem. Sci.* 13, 10598–10643 (`PMC9491092`) | Full text opened | Table 2: alanine $|\Delta_{\rm pv} E|=6.2\text{ aeV}=0.598\text{ pJ mol}^{-1}$; 1,2-dithiine $1364\text{ aeV}=131.6\text{ pJ mol}^{-1}$; Sec. 5: Soai threshold $\sim 10^{-5}\text{ J mol}^{-1}$. |
| Hochberg, Buhse, Micheau & Ribó (2023), *PCCP* 25, 31583–31595 | Full PDF opened | Eqs. (1)–(28), Tables 2–3, Fig. 5 separatrix ($\log\xi = \log g + 0.5$), Sec. 6 input noise. |
| Higgs & Blackmond (2025), *PNAS* 122(20), e2423683122 (`PMC12107090`) | Full text opened | Constructive/destructive 1-comp CSTR (Figs. 2–3, $s_c \approx 7$) & 2-comp map ($F_{\rm des}, G$). |
| Yu, Darú, Deng & Blackmond (2024), *PNAS* 121(7), e2315447121 (`PMC10873602`) | Full text opened | Table 2 (`none` 16%/24 h; `LL-Pro-Pro` 23%/6 h, 15% ee L; `LL-Pro-Val` 26%/24 h, 11% ee L; `LL-Pro-Lys` 29%/24 h, 8.4% ee L; `LL-Pro-Glu` 28%/24 h, 7.9% ee L); `L-Ala + PL + LL-PP` 100%→52% ee in 6 h. |
| Deng, Yu & Blackmond (2024), *Nature* 626, 1019–1024 (`rs-3694563/v2` + SI) | Preprint & SI PDFs opened | SI Table S1 (`Ac-Leu-CN` 400 mM + `L-Val-OH` 100 mM + `Ac-Cysteamine` 400 mM: pD 7.5 25 °C 3 d 94% `55:45` $s=1.27$; 5 °C 5 d 90% `58:42` $s=1.44$; 60 °C 1 d 91% `52:48` $s=1.11$; pD 8.5 5 °C 5 d 99% `62:38` $s=1.72$; pD 9.5 5 °C 5 d 94% `66:34` $s=2.13$); `L-Ala` `56:44`; `LL-Val-Val` `75:25`; main text `dr <= 4:1`. |
| Trapp (2020), *Front. Chem.* 8, 615800 | Full HTML opened | Table 2 ($k_1=150$, $k_2=700$, $k_{-2}=8.6$, $k_3=700$, $k_{-3}=4.3$, $k_4=1.7\times 10^{-3}$, $k_{-4}=1.3\times 10^{-2}$, $k_5=63$, $k_6=0.11$, $k_7=13.2$, $k_8=0.23$); Eyring $\Delta H_4^\ddagger=26.3\pm 0.2$, $\Delta H_{-4}^\ddagger=47.7\pm 0.2\text{ kJ mol}^{-1}$. |
| Steen, Jørgensen & Lomstein (2013), *PLoS One* 8(8), e71648 (`PMC3741123`) | Full text opened | Table 2 sediment Ala $\ln(k/\text{yr}^{-1})=30.0-11100/T$; Table 3 Bada & Schroeder free aqueous 3 °C rates (Asx $1.5\times 10^{-6}$, Glx $4.6\times 10^{-7}\text{ yr}^{-1}$). |
| Nordén (2026), *Q. Rev. Biophys.* 59, e20 | Full PDF opened | Confirms open status post-2026 Chemistry Nobel (Kagan & Soai); states PVED ($10^{-11}\text{–}10^{-10}\text{ J mol}^{-1}$) is washed out in room-temp liquid phase. |
| Jia, Gong & Wu (2026), `arXiv:2611.10725v2` | PDF intro opened | Pathwise $\mathbb{Z}_2$ conservation law for $ee=\Delta/M$ & solid-phase recycling; does not treat PVED + fluctuations. |
| Lente (2007), *PCCP* `10.1039/b711546f` | *Abstract only* (OpenAlex) | $\Delta E_{\rm PV}\sim 10^{-13}\text{ J mol}^{-1}$, CDS stochastic model concludes amplification fails under reasonable conditions. |
| Stovbun, Skoblin & Zlenko (2025), *Chirality* 37, e70051 | *Abstract only* (OpenAlex) | Cross-catalysis of amino acids and carbohydrates; no equations/rates accessed. |
| Gagnon & Hochberg (2023), *Sci. Rep.* 13, 9885 | *Abstract only* (OpenAlex) | Smoluchowski aggregation-fragmentation networks; SMSB without single-step autocatalysis. |
| Hawbaker & Blackmond (2019), *Nat. Chem.* 11, 957–962 | *Metadata only* (cited via Quack 2022 & Nordén 2026) | Only Quack 2022's `~10^-5 J mol^-1` is relied upon here. |
| `arXiv:2607.12813` (2026) | *arXiv HTML abstract only* | Supernova neutrinos in interstellar clouds (not electroweak molecular PVED). |

None of the 2022–2026 papers found solves PC-011196.

---

## 3. Analytical Theory (Theorem 1 & Corollaries)

### 3.1 Center-Manifold Pitchfork Normal Form
Let $\mathbf{x} \in \mathbb{R}^{2m+s}$ denote concentrations of $m$ enantiomer pairs and $s$ achiral species in a $\mathbb{Z}_2$-symmetric reaction network. Decomposing perturbations around the racemic branch into symmetric and antisymmetric blocks, the antisymmetric block $J_-$ decouples at linear order. Suppose $J_-$ has a simple real unstable eigenvalue $\lambda(t)$ with biorthogonal left/right eigenvectors $\ell^\top r = 1$. Projecting $z = \ell^\top \mathbf{y}_-$ yields:
$$dz = \left(\lambda(t) z - u z^3 + h_{\rm proj}\right) dt + \sigma_{\rm proj}\,dW,$$
where $h_{\rm proj} = \ell^\top \mathbf{b}\,g$ is the projected PVED drift and $\sigma_{\rm proj}^2 = \ell^\top D\,\ell$ is the projected noise variance rate.

- **Quenched step ($\lambda > 0$ fixed, $z(0)=0$):** In the linear pre-saturation regime, $z(t)$ is Gaussian with $\mu(t) = \frac{h_{\rm proj}}{\lambda}(e^{\lambda t}-1)$ and $v(t) = \frac{\sigma_{\rm proj}^2}{2\lambda}(e^{2\lambda t}-1)$. As $\lambda t \gg 1$,
  $$P_{\rm sel}^{\rm step} = \Phi\!\left(\frac{|h_{\rm proj}|}{\sigma_{\rm proj}}\sqrt{\frac{2}{\lambda}}\right).$$
  For 99% reliability ($z_{0.99} = 2.32635$), with intrinsic CME shot noise $D = \tilde{D}/(N_A V_L)$ ($V_L$ in liters, $N_A = 6.02214076\times 10^{23}\text{ mol}^{-1}$):
  $$V_{\min}^{\rm shot} = \frac{z_{0.99}^2 \, \lambda \, (\ell^\top \tilde{D}\,\ell)}{2 N_A g^2 (\ell^\top \mathbf{b})^2}.$$
- **Slow linear ramp ($\lambda(t) = r_{\rm ramp} t$, equilibrated from $t\to -\infty$):** Provided cubic saturation occurs post-bifurcation ($u \sigma_{\rm proj}^2 \ll r_{\rm ramp}$),
  $$\mu(t) \sim h_{\rm proj}\sqrt{\frac{2\pi}{r_{\rm ramp}}} e^{\frac{1}{2}r_{\rm ramp}t^2}, \qquad v(t) \sim \sigma_{\rm proj}^2\sqrt{\frac{\pi}{r_{\rm ramp}}} e^{r_{\rm ramp}t^2},$$
  giving $P_{\rm sel}^{\rm ramp} = \Phi\!\left(\frac{|h_{\rm proj}|}{\sigma_{\rm proj}}\left(\frac{4\pi}{r_{\rm ramp}}\right)^{1/4}\right)$. (Strong pre-bifurcation cubic clamping, e.g., $u=1$ with $r_{\rm ramp}=0.0025, \sigma=0.35$, invalidates this formula and lowers $P_{\rm sel}$ because noise is trapped before crossing $\lambda=0$.)
- **Colored-OU thermal noise:** Let $\eta(t)$ satisfy $d\eta = -\tau_T^{-1}\eta\,dt + \sqrt{2\sigma_0^2/\tau_T}\,dW$ with stationary variance $\sigma_0^2$. For $dz = (\lambda z + h + \eta)\,dt$, $z(0)=0$:
  $$v_{\rm OU}(t) = \frac{2\sigma_0^2}{\lambda + \tau_T^{-1}}\left[\frac{e^{2\lambda t}-1}{2\lambda} - \frac{e^{(\lambda - \tau_T^{-1})t}-1}{\lambda - \tau_T^{-1}}\right] \sim \frac{\sigma_0^2 \tau_T}{\lambda(1 + \lambda\tau_T)} e^{2\lambda t},$$
  yielding the exact asymptotic SNR
  $$\mathrm{SNR}_{\rm OU} = \frac{|h|}{\sigma_0}\sqrt{1 + \frac{1}{\lambda\tau_T}},$$
  interpolating smoothly between the white-noise limit ($\lambda\tau_T \ll 1$, effective diffusion $2\sigma_0^2\tau_T$) and the static/quenched limit ($\lambda\tau_T \gg 1$, $\mathrm{SNR}\to |h|/\sigma_0$).

### 3.2 Landau–Lifshitz Thermal Fluctuations & Dimensional Audit
For a cube of volume $V = L^3$ with volumetric heat capacity $c_v$ ($C_V = c_v V$) and thermal diffusivity $\alpha_{\rm th}$, equilibrium fluctuations satisfy $\langle (\delta T/T)^2\rangle = k_B/C_V$ with thermal diffusion relaxation time $\tau_T = L^2/(\pi^2\alpha_{\rm th})$ (note: a 3D cube with Dirichlet walls has fundamental mode $\tau_T = L^2/(3\pi^2\alpha_{\rm th})$, $3\times$ shorter, making our 1D-mode estimate conservative by $\sqrt{3}$ in $\xi_{\rm phys}$). Thus the white-noise-limit rate-constant fluctuation amplitude is
$$\xi_i^{\rm phys} = \frac{\Delta H_i^\ddagger}{RT}\sqrt{\frac{2 k_B \tau_T}{C_V}} \propto \sqrt{\frac{V^{2/3}}{V}} = V^{-1/6}\quad [\text{s}^{1/2}],$$
NOT $V^{-1/2}$. Crucially, inside a single well-mixed element, $\delta T(t)$ is a **shared scalar field**: for mirror-image steps, $\Delta H_{i,L}^\ddagger - \Delta H_{i,D}^\ddagger = \Delta\Delta H_{\rm pv}^\ddagger \sim g RT$, so shared $\delta T$ (including environmental $\delta T_{\rm env}$) cancels to $\mathcal{O}(g\,\delta T/T)$ and only shifts the symmetric growth rate $\lambda(t)$ (mattering only if it pushes $\lambda < 0$). Below we still report the strictly conservative **independent-bath** Landau–Lifshitz upper bound $\mathrm{SNR}_{\rm LL}$ (as assumed in Hochberg et al. 2023).

### 3.3 Imperfect Mixing ($M$-Compartment / $d$-D Reaction–Diffusion) & Domain-Wall Coarsening
On a periodic $d$-torus of side $L$ ($V = L^d$) discretized into $M = M_{\rm side}^d$ compartments with exchange rate $k_{\rm mix} = D_{\rm eff}/\Delta x^2$ and discrete Laplacian eigenvalues $\mu_{\mathbf{q}} = \sum_{j=1}^d 2 k_{\rm mix}(1 - \cos(2\pi q_j/M_{\rm side}))$, the exact effective coherent mixing volume for local variance is
$$V_{\rm eff}(t) = V \left[\sum_{\mathbf{q}} \frac{\left(e^{2(\lambda - \mu_{\mathbf{q}})t}-1\right)/\left(2(\lambda - \mu_{\mathbf{q}})\right)}{\left(e^{2\lambda t}-1\right)/(2\lambda)}\right]^{-1} \in [V/M,\, V].$$
For $L \gg \sqrt{8\pi D_{\rm eff} t_{\rm sat}}$ and $\lambda t_{\rm sat} \gg 1$, this approaches the cutoff-independent continuum limit
$$V_{\rm eff}^{(d)}(t_{\rm sat}) = (8\pi D_{\rm eff} t_{\rm sat})^{d/2}.$$
Hence reliable ($\ge 99\%$) PVED sign selection without waiting for domain-wall coarsening requires $\min(V,\, V_{\rm eff}^{(d)}(t_{\rm sat})) \ge V_{\min}^{\rm shot}$ (giving a two-sided well-mixed window $V_{\min}^{\rm shot} \le V \le V_{\max}^{\rm mix}$). When $V_{\rm eff} < V_{\min}^{\rm shot}$, opposite-sign domains of size $\ell_c \sim \sqrt{D_{\rm eff}/\lambda}$ form. For the 1D Allen–Cahn equation $\partial_t\alpha = D_{\rm eff}\partial_x^2\alpha + \lambda\alpha - u\alpha^3 + h$, integrating against $\partial_x\alpha$ across the kink $\alpha_0\tanh(x/\sqrt{2}\xi)$ ($\alpha_0 = \sqrt{\lambda/u}$, $\xi = \sqrt{D_{\rm eff}/\lambda}$) yields the exact bias-driven wall speed
$$v_{\rm bias} = \frac{3}{\sqrt{2}}\frac{|h|}{\lambda\alpha_0}\sqrt{D_{\rm eff}\lambda},$$
so the single-domain sweep time is $t_{\rm sweep} \sim \ell_c / v_{\rm bias} \sim (g_{\rm eff}\lambda)^{-1}$: at $g = 4.03\times 10^{-14}$, $t_{\rm sweep} = 3.8\times 10^7\text{ yr}$ (Hochberg T2 SS), $3.8\times 10^8\text{ yr}$ (Soai), $1.2\times 10^{12}\text{ yr}$ (HB 2-comp), and $1.5\times 10^{16}\text{ yr}$ (HB 1-comp).

### 3.4 Exact $s_c \to 3$ Theorem for Higgs–Blackmond (2025) Destructive CSTR
At the racemic steady state of Scheme 2 ($L=D=x$, $LL=DD=h=k_{\rm homo}x^2/\phi$, $LD=DL=m=R h$; exact monomer mass balance $A + 2x + 4h + 4m = C_0$, note the diagnostic `cons_err` field in `results_summary.json` omits a factor of 2 on $h,m$ while the ODE residual is $< 10^{-12} C_0\phi$), the linearized antisymmetric Jacobian for $(\alpha, \beta) = ((L-D)/2, (LL-DD)/2)$ is:
$$J_- = \begin{pmatrix} -(k_{1b}+k_{2b})h - k_{\rm bg} - 2 k_{\rm rac} - 4 k_{\rm homo} x - \phi & (k_{2b}-k_{1b})(x - K A) \\ 2 k_{\rm homo} x & -\phi \end{pmatrix}.$$
Crucially, the heterodimerization terms $-2 k_{\rm hetero} LD$ vanish identically at linear order in $\alpha$. Substituting $k_{\rm homo} x^2 = \phi h$ into $\det(J_-)$ yields:
$$\det(J_-) = \phi\left[(k_{1b}+k_{2b})h + k_{\rm bg} + 2 k_{\rm rac} + 4 k_{\rm homo} x + \phi - 2(k_{2b}-k_{1b})h\left(1 - \frac{K A}{x}\right)\right].$$
Setting $k_{\rm bg} = k_{\rm rac} = 0$ and taking $K \to 0$ first, then $\phi \to 0$ (keeping $\phi \ll k_{1b} h/x$), gives $\det(J_-) < 0 \iff (3 k_{1b} - k_{2b}) h < 0 \iff s \equiv k_{2b}/k_{1b} > 3$, **independently of $R = k_{\rm hetero}/k_{\rm homo}$** ($R$ shifts only the optimal $\phi$ through $x$). For nonzero $k_{\rm bg}$, instability requires $(k_{2b} - 3 k_{1b}) h > k_{\rm bg}$, i.e., $h > 0.0298\text{ M}$ for `LL-Pro-Pro` at `[PL] = 0.1 M` ($k_{\rm bg}=2.02\times 10^{-6}\text{ s}^{-1}$, $k_{2b}-3k_{1b}=6.77\times 10^{-5}\text{ M}^{-1}\text{s}^{-1}$).

### 3.5 Exact Detailed Balance vs Transition-State PVED & Cross-Catalysis
Under pure ground-state PVED ($\Delta G_L^\circ - \Delta G_D^\circ = -\Delta_{\rm pv} E$, unchanged transition-state energy), irreversible forward steps transmit zero bias, while reverse dissociation steps carry factor $(1-g)$. In the 2-compartment destructive network, Compartment 1 carries $\gamma_L = (1-g)\gamma_0$, giving $\beta_1 = g\gamma_0 \frac{1 - e^{-2 k_{\rm rac} t_1}}{2 k_{\rm rac}}$ ($\to g\tau_{\rm eff}$ as $k_{\rm rac}\to 0$). In Compartment 2, exact conservation of $(n_L-n_D)+2(n_{LL}-n_{DD})$ fixes the *numerator* $n_{LL}-n_{DD} = \frac{1}{2}(n_L-n_D)$ identically at complete conversion. At the linearized racemic limit $\varepsilon_m = 0$ ($n_L = n_D$), conditional dimerization variance vanishes identically ($\mathrm{Var}(\varepsilon_d' \mid n_L = n_D) = 0$); for nonzero $\varepsilon_m$, fluctuations in the denominator $n_{LL}+n_{DD}$ produce $\mathrm{Var}(\varepsilon_d' \mid \varepsilon_m) = \mathcal{O}(\varepsilon_m^2 / N_m)$, negligible near the racemic bifurcation. With fresh Binomial feed $V_\alpha(0)=0.25 C_{\rm mon}$ and $k_{\rm rac}=0$, the exact per-cycle variance is $\mathrm{Var}(\varepsilon_d') = (R+1)^2 e^{\tau_{\rm eff}}/(C_{\rm mon} N_A V_L)$. For the recursion $\varepsilon_{n+1} = \rho\varepsilon_n + \beta_g g + \sigma_{\rm cyc}\xi_n$ ($\rho > 1$), the exact asymptotic selection probability is
$$P_{\rm sel}^{\rm cyc} = \Phi\!\left(\frac{|\beta_g| g}{\sigma_{\rm cyc}}\sqrt{\frac{\rho+1}{\rho-1}}\right).$$
For a symmetric two-sector cross-catalytic network ($\alpha_1, \alpha_2$ with equal diagonal loss $a$, cross-coupling $c > a$, $\lambda = c-a$, $\ell=(1/\sqrt{2}, 1/\sqrt{2})$), aligned PVED biases give $h_{\rm proj}=\sqrt{2} h$ and $\sigma_{\rm proj}=\sigma$, so SNR improves by only $\sqrt{2}$ ($V_{\min}^{\rm shot}$ reduced by $2\times$; opposite-sign biases cancel).

---

## 4. Quantitative Results

### 4.1 Audit of Hochberg et al. (2023), *PCCP* 25, 31583
Using exact parameters ($k_d=10^{-4}, k_{-d}=10^{-9}, k_a=10^2, k_{-a}=10^{-3}$ [T2] or $k_d=10^{-6}, k_a=1$ [T3]; $k_1=10^2, k_{-1}=10^{-4}, [A]_{\rm in}=10^{-2}, k_f=10^{-3}$; initial $A_0=10^{-2}, L_0=D_0=10^{-3}, P_0=10^{-6}$):

| Case | $K_{\rm eq}$ | $\lambda_0$ ($\text{s}^{-1}$) | $\lambda_{\rm ss}$ ($\text{s}^{-1}$) | $\mathrm{SNR}_{t0}$ ($\xi=g$) | EM $p_D$ ($\xi=g$) | EM $p_D$ ($\xi=10g$) | Thm 1 $t_0$ ($g$, $10g$) | $V_{\min}^{\rm ss}(10^{-10})$ (L) | $V_{\max,\rm mol}^{\rm ss}$ (L) |
|---|---|---|---|---|---|---|---|---|---|
| Table 2 | $10^5$ | $0.9990$ | $0.02050$ | $1.000$ | $0.8840\pm 0.0072$ | $0.5415\pm 0.0111$ | $0.8415$, $0.5398$ | $2.44\times 10^7$ | $1.70\times 10^{-4}$ |
| Table 3 | $10^3$ | $0.00900$ | $0.00755$ | $10.540$ | $1.0000\pm 0.0000$ | $0.7435\pm 0.0098$ | $1.0000$, $0.8541$ | $6.55\times 10^7$ | $7.60\times 10^{-4}$ |
| Alt ($k_{-a}=0.1$) | $10^3$ | $0.9988$ | $0.02048$ | $1.000$ | $0.8840\pm 0.0072$ | $0.5415\pm 0.0111$ | $0.8414$, $0.5398$ | $2.45\times 10^7$ | $1.70\times 10^{-4}$ |

(Note: Hochberg Tables 2–3 report $p_D=0.87\text{–}0.95$ [$\xi=g$], $0.519\text{–}0.557$ [$\xi=10g, n=1000$] for T2, and $1.00$ [$\xi=g$], $0.71\text{–}0.74$ [$\xi=10g$] for T3. Notice the slight overshoot above the frozen-$t_0$ linear curve for T2 and undershoot for T3 reflect the transient decay of $A(t)$ from $10^{-2}$ toward $A_{\rm ss}$.)
**Float64 precision note:** Scale-invariance check at fixed seed gives $p_D = 0.8785$ identically for $g = 10^{-8}, 10^{-10}, 10^{-12}$, whereas naive `float64` at $g = 10^{-16}$ yields $p_D = 1.0000$ due to catastrophic cancellation in $1 - g$ (differential coordinates $\alpha=(L-D)/2$ must be evolved for $g \lesssim 10^{-14}$ in `float64`).
**Landau–Lifshitz audit ($\Delta H^\ddagger = 75\text{ kJ mol}^{-1}$, water, $g=4.034\times 10^{-14}$, Table 2 SS):** At $V=1\text{ L}$: $\tau_T = 7.09\times 10^3\text{ s}$, $\xi_{\rm phys} = 2.07\times 10^{-10}\text{ s}^{1/2}$, $p_D^{\rm LL,OU} = 0.5066$. At $V=10^4\text{ L}$: $\tau_T = 3.29\times 10^6\text{ s}$, $\xi_{\rm phys} = 4.46\times 10^{-11}\text{ s}^{1/2}$, $p_D^{\rm LL,OU} = 0.9496$. At $V=10^8\text{ L}$: $p_D^{\rm LL,OU} = 1.0000$ (so shot noise, not thermal noise, controls $V_{\min}$ once $\sqrt{2\tau_T}$ is included).

### 4.2 Soai Reaction Benchmark (Trapp 2020 Calibrated ML2 Model)
Calibrating Blackmond's dimeric catalyst model with Trapp (2020) Table 2 ($K_{\rm hom} = 81.4\text{ M}^{-1}$, $A_0=25\text{ mM}$, $Z_0=40\text{ mM}$, $C_{\rm prod}=2\text{ mM}$, $k_0=10^{-6}\text{ M}^{-1}\text{s}^{-1}$, $A(1200\text{ s})=4.528\text{ mM}$):

| $K_{\rm het}/K_{\rm hom}$ | $k_{\rm cat}$ ($\text{M}^{-2}\text{s}^{-1}$) | $\lambda_{ee}$ ($\text{s}^{-1}$) | $t_{\rm sat}$ (s) | $V_{\min}$ ($10^{-10}$ J/mol) | $V_{\min}$ ($10^{-11}$ J/mol) | $V_{\max,\rm mol}$ (L) | $V_{\max,\rm stir}$ (L) | $\Delta E_{\min}^{\rm 10\,mL}$ (J/mol) |
|---|---|---|---|---|---|---|---|---|
| 2 (Trapp T2) | 40.1 | $2.06\times 10^{-3}$ | 12137 | $1.38\times 10^6\text{ L}$ | $1.38\times 10^8\text{ L}$ | $9.79\times 10^{-3}$ | $1.68\times 10^5$ | $1.18\times 10^{-6}$ |
| 4 | 51.7 | $2.72\times 10^{-3}$ | 9197 | $1.65\times 10^6\text{ L}$ | $1.65\times 10^8\text{ L}$ | $6.46\times 10^{-3}$ | $1.11\times 10^5$ | $1.28\times 10^{-6}$ |
| 10 | 84.6 | $4.46\times 10^{-3}$ | 5604 | $2.31\times 10^6\text{ L}$ | $2.31\times 10^8\text{ L}$ | $3.07\times 10^{-3}$ | $5.29\times 10^4$ | $1.52\times 10^{-6}$ |

In a $10\text{ mL}$ toluene flask, $\xi_{\rm LL} = 6.01\times 10^{-10}\text{ s}^{1/2}$ ($\Delta H^\ddagger = 47.7\text{ kJ mol}^{-1}$), far above $\xi_{\max,99} = 5.19\text{–}7.64\times 10^{-13}\text{ s}^{1/2}$ at $10^{-10}\text{ J mol}^{-1}$. At $\Delta E = 10^{-5}\text{ J mol}^{-1}$, $V_{\min} = 1.38\text{–}2.31\times 10^{-4}\text{ L}$ ($0.14\text{–}0.23\text{ mL}$), consistent with reliable lab amplification at $\sim 10^{-5}\text{ J mol}^{-1}$. (Note: Trapp 2020's published Table 2 specifies statistical $K_3 = 2K_2$ without an explicit heterochiral hemiacetal sink; adding ML2 dimeric activity captures the Horeau/Frank amplification while calibrating the turnover timescale to Trapp's Table 2.)

### 4.3 Higgs–Blackmond (2025) Prebiotic Network (Measured Parameters)
Extracted measured constants (at $298.15\text{ K}$ unless noted):
- **Yu et al. (2024) Table 2 (`[PL]=0.1 M`, pH 8.5):** $k_{\rm bg}=2.018\times 10^{-6}\text{ s}^{-1}$; `LL-Pro-Pro`: $k_{1b}=3.612\times 10^{-5}$, $k_{2b}=1.761\times 10^{-4}\text{ M}^{-1}\text{s}^{-1}$ ($s_{\rm raw}=3.486, s_{\rm cat}=4.875$); `LL-Pro-Val`: $k_{1b}=2.592\times 10^{-6}$, $k_{2b}=2.816\times 10^{-5}\text{ M}^{-1}\text{s}^{-1}$ ($s_{\rm raw}=2.123, s_{\rm cat}=10.865$); `L-Ala + PL + LL-PP` equilibration: $k_{\rm rac,cat}=1.514\times 10^{-5}\text{ s}^{-1}$.
- **Deng et al. (2024) SI Table S1 (`400 mM Ac-Leu-CN`, `400 mM Ac-Cysteamine`):** pD 7.5, 25 °C: $k_{\rm homo}=1.195\times 10^{-5}$, $k_{\rm het}=1.518\times 10^{-5}\text{ M}^{-1}\text{s}^{-1}$ ($R=1.27$); pD 9.5, 5 °C: $k_{\rm homo}=5.202\times 10^{-6}$, $k_{\rm het}=1.108\times 10^{-5}\text{ M}^{-1}\text{s}^{-1}$ ($R=2.13$); effective $E_a(\text{pD }7.5)=23.1\text{ kJ mol}^{-1}$. Additional ratios: `L-Ala` $R=1.27$, `LL-Val-Val` $R=3.0$, main-text max $R=4.0$.
- **Steen et al. (2013) Tables 2–3 (at $298.15\text{ K}$):** sediment-catalyzed Ala $k_{\rm rac}=2.30\times 10^{-11}\text{ s}^{-1}$; Bada & Schroeder free aqueous extrapolated from 3 °C: Asx $1.63\times 10^{-12}\text{ s}^{-1}$, Glx $4.40\times 10^{-13}\text{ s}^{-1}$.

**1-compartment CSTR results (`LL-Pro-Pro`, $R=1.27$, $K=10^{-4}$):**
- $k_{\rm bg}=0$, $C_0=0.1\text{ M}$, $k_{\rm rac}=0$: $\lambda=5.16\times 10^{-11}\text{ s}^{-1}$, $t_{\rm sat}=15{,}659\text{ yr}$, $V_{\min}(10^{-10})=3.31\times 10^3\text{ L}$, $V_{\max,\rm mol}=1.38\times 10^9\text{ L}$, $\mathrm{SNR}_{\rm LL}=104.6$. At **Ala PVED**: $V_{\min}=9.24\times 10^7\text{ L}$, $t_{\rm sat}=18{,}800\text{ yr}$, $V_{\max,\rm mol}=1.82\times 10^9\text{ L}$, $\mathrm{SNR}_{\rm LL}=3.57$.
- $k_{\rm bg}=0$, $C_0=0.01\text{ M}$, sediment Ala rac ($2.30\times 10^{-11}\text{ s}^{-1}$): still breaks ($\lambda=2.93\times 10^{-12}\text{ s}^{-1}$, $t_{\rm sat}=2.70\times 10^5\text{ yr}$, $V_{\min}(10^{-10})=1.88\times 10^4\text{ L}$, $V_{\max,\rm mol}=9.91\times 10^{10}\text{ L}$).
- **Measured $k_{\rm bg}=2.02\times 10^{-6}\text{ s}^{-1}$:** **NO bifurcation** for $C_0 = 0.1, 1.0, 3.0\text{ M}$; minimum concentration is $C_{0,\min} = 4.97\text{ M}$ (at $5.0\text{ M}$: $V_{\min}=35.2\text{ L}$, $t_{\rm sat}=3658\text{ yr}$). Including `PL+PP` equilibration $k_{\rm rac,cat}=1.51\times 10^{-5}\text{ s}^{-1}$ also completely suppresses bifurcation at $0.1\text{ M}$.

**2-compartment cycling results (WITH measured $k_{\rm bg}$ and Steen 2013 sediment Ala $k_{\rm rac}=2.30\times 10^{-11}\text{ s}^{-1}$, $C_{\rm mon}=C_{\rm dim}=0.10\text{ M}$):**

| Catalyst | $R$ | $\tau_{\rm eff}$ | $\Delta E$ (J/mol) | $\rho$ | $t_{\rm cyc}$ (d) | $t_{\rm sat}$ (yr) | $V_{\min}$ (L) | $V_{\max,\rm mol}$ (L) | $V_{\max,10^{-6}}$ (L) | $\mathrm{SNR}_{\rm LL}$ |
|---|---|---|---|---|---|---|---|---|---|---|
| `LL-Pro-Pro` | 1.27 | 1.00 | $10^{-10}$ | 1.258 | 3.92 | 1.35 | $1.71\times 10^4$ | $1.10\times 10^3$ | $3.49\times 10^7$ | 6.75 |
| `LL-Pro-Pro` | 1.27 | 1.00 | $10^{-11}$ | 1.258 | 3.92 | 1.45 | $1.71\times 10^6$ | $1.24\times 10^3$ | $3.92\times 10^7$ | 5.94 |
| `LL-Pro-Pro` | 1.27 | 1.00 | $5.98\times 10^{-13}$ (Ala) | 1.258 | 3.92 | 1.59 | $4.79\times 10^8$ | $1.41\times 10^3$ | $4.46\times 10^7$ | 5.89 |
| `LL-Pro-Pro` | 1.27 | 0.80 | $10^{-10}$ | 1.006 | 3.73 | 41.02* | $6.06\times 10^2$ | $1.86\times 10^5$ | $5.87\times 10^9$ | 11.17 |
| `LL-Pro-Pro` | 1.27 | 0.80 | $10^{-11}$ | 1.006 | 3.73 | 44.74* | $6.06\times 10^4$ | $2.11\times 10^5$ | — | — |
| `LL-Pro-Pro` | 1.27 | 0.80 | $5.98\times 10^{-13}$ (Ala) | 1.006 | 3.73 | 49.30* | $1.69\times 10^7$ | $2.45\times 10^5$ | — | — |
| `LL-Pro-Pro` | 2.13 | 1.00 | $10^{-10}$ | 1.734 | 5.92 | 0.87 | $4.03\times 10^4$ | $5.72\times 10^2$ | $1.81\times 10^7$ | 9.53 |
| `LL-Pro-Pro` | 3.00 | 1.00 | $10^{-10}$ | 2.217 | 4.83 | 0.50 | $5.68\times 10^4$ | $2.46\times 10^2$ | $7.78\times 10^6$ | 10.99 |
| `LL-Pro-Pro` | 4.00 | 1.00 | $10^{-10}$ | 2.771 | 4.05 | 0.33 | $7.05\times 10^4$ | $1.31\times 10^2$ | $4.15\times 10^6$ | 12.12 |
| `LL-Pro-Val` | 2.13 | 1.00 | $10^{-10}$ | 1.125 | 8.26 | 5.32 | $8.85\times 10^3$ | $8.66\times 10^3$ | $2.74\times 10^8$ | 7.71 |

(*Exact complete-ligation $\tau_{\rm eff}=0.80$ values computed at each $g$: $n_{\rm sat}=4012.8$ [$41.02\text{ yr}$] at $10^{-10}$, $4377.5$ [$44.74\text{ yr}$, $+9\%$] at $10^{-11}$, and $4823.6$ [$49.30\text{ yr}$, $+20\%$, $V_{\max,\rm mol}=2.45\times 10^5\text{ L}$] at Ala PVED; at Deng 2024's 94% conversion, $\tau_{\rm eff}=0.80$ drops to $\rho_{94\%}=0.9808 < 1$, requiring $\tau_{\rm eff}\ge 0.816$ or $>97\%$ conversion, and maintaining $C_{\rm dim}=0.10\text{ M}$ from $0.10\text{ M}$ monomer requires $\sim 12.3\times$ evaporative concentration/recycling at $\tau_{\rm eff}=1.0$.) Note the counterintuitive dip in $V_{\min}$ just before $k_{\rm rac,\max}$ (Fig. 4 right): increasing $k_{\rm rac}$ pushes $\rho\to 1^+$, lengthening $t_{\rm sat}$ and raising $\sqrt{(\rho+1)/(\rho-1)}$ faster than the racemization noise grows.

**Thermal-barrier sensitivity (`LL-Pro-Pro`, $R=1.27$, $\tau_{\rm eff}=1.0$, $V=1.71\times 10^4\text{ L}$):** $\xi_{\rm LL} = 1.36, 2.72, 4.07, 6.52\times 10^{-11}\text{ s}^{1/2}$ for $\Delta H^\ddagger = 25, 50, 75, 120\text{ kJ mol}^{-1}$. At $\Delta H^\ddagger = 75\text{ kJ mol}^{-1}$, the naive white-noise bound ($\xi_{\max,99}=2.80\times 10^{-11}\text{ s}^{1/2}$) is slightly exceeded, but $\lambda_{\rm eff}\tau_T = 3.19 > 1$, so the **exact colored-OU** formula gives $\mathrm{SNR}_{\rm LL} = 6.75$ (and shared $\delta T$ cancels to $\mathcal{O}(g)$).

---

## 5. Verification of Analytical Formulas & Convergence Tables

### 5.1 Direct Stochastic/PDE Checks Against Theory
- **Exact 14-reaction Gillespie SSA (reversible open-flow Frank, $k_d=0.01, k_{-d}=0.005, k_a=4.0, k_{-a}=0.02, k_1=1.0, k_{-1}=0, [A]_{\rm in}=1.0, k_f=0.1, g=0.025$):**
  - $\Omega=500$ ($n_L=86$, $n_{\rm runs}=2000$): $\mathrm{SNR}=0.242$, $p_D^{\rm SSA}=0.6030\pm 0.0109$ vs Thm. 1 $0.5957$ ($+0.0073$).
  - $\Omega=2000$ ($n_L=343$): $\mathrm{SNR}=0.484$, $0.6695\pm 0.0105$ vs $0.6859$ ($-0.0164$).
  - $\Omega=8000$ ($n_L=1372$): $\mathrm{SNR}=0.969$, $0.8475\pm 0.0080$ vs $0.8336$ ($+0.0139$).
  - $\Omega=32000$ ($n_L=5487$, $n_{\rm runs}=1000$): $\mathrm{SNR}=1.937$, $0.9760\pm 0.0048$ vs $0.9736$ ($+0.0024$).
  - $\Omega=64000$ ($n_L=10974$, $n_{\rm runs}=1000$): $\mathrm{SNR}=2.740$, $0.9970\pm 0.0017$ vs $0.9969$ ($+0.0001$).
- **Slow linear ramp ($u=10^{-4}, h=0.08, \sigma=0.35, \Delta t=0.02, n_{\rm runs}=6000$):** $r=0.04$: $0.8277\pm 0.0049$ vs $0.8320$; $r=0.01$: $0.9163\pm 0.0036$ vs $0.9132$; $r=0.0025$: $0.9738\pm 0.0021$ vs $0.9729$.
- **Colored-OU thermal noise ($\lambda=0.2, h=0.35, \sigma_0=0.5, t=15, n_{\rm runs}=6000$):** $\lambda\tau_T \in \{0.05, 0.2, 1, 5, 20\}$ agrees with exact finite-$t$ variance formula to $-2.21\%$ to $+0.28\%$ and $P_{\rm sel}$ to $\le 0.005$.
- **1D Reaction–Diffusion imperfect mixing ($M=32, L=20, \lambda=0.2, h=0.04, D_{\rm shot}=1, t=12, n_{\rm runs}=1500$):** Across $\mathrm{Da}_{\rm mix} = 2\text{–}1600$, local $P_{\rm sel}$ matches Fourier formula to $\le 0.022$ (at $\mathrm{Da}_{\rm mix}=1600$: $0.5813$ vs $0.5819$; $V_{\rm eff}/L = 0.1602$).
- **Allen–Cahn wall-velocity sweep ($N_x=512, \Delta t=0.005, L=60, t=80$):** $h \in \{0.005, 0.01, 0.02, 0.05\}$ gives relative errors $-0.188\%, -0.191\%, -0.162\%, +0.053\%$.
- **HB Compartment 2 $\mathbb{Z}_2$ conservation (MC, $N_m=400$ fixed / $2000$ Binomial):** $\mathrm{Var}_{\rm cond} = 0.00\times 10^0$ identically for all $R\in\{1, 1.27, 2.13, 3, 4\}$; Binomial input variance matches $(1+R)^2/N_m$ to $-5.24\%$ to $+1.83\%$.
- **HB Discrete-cycle MC ($60$ cycles, $n_{\rm runs}=8000$):** At $\mathrm{SNR}\in\{0.2, 0.5, 1.0, 1.5, 2.326, 3.0\}$, max deviation is $+0.0050$ ($0.9904\pm 0.0011$ vs $0.9900$ at $z_{0.99}$).

### 5.2 Convergence Tables (each includes one resolution beyond the relied-upon value)

**Hochberg EM time step (`Table 2`, $\xi/g=1.0$, $t=30$, $n_{\rm runs}=2000$):**
| $\Delta t$ | 0.05 | **0.02** (relied) | 0.005 | 0.001 (beyond) |
|---|---|---|---|---|
| $p_D \pm \mathrm{SE}$ | $0.8870\pm 0.0071$ | $0.8780\pm 0.0073$ | $0.8915\pm 0.0070$ | $0.8765\pm 0.0074$ |

**Hochberg EM ensemble size (`Table 2`, $\xi/g=10.0$, $\Delta t=0.02$, $t=30$):**
| $n_{\rm runs}$ | 200 | 1000 | **4000** (relied: 2000) | 16000 (beyond) |
|---|---|---|---|---|
| $p_D \pm \mathrm{SE}$ | $0.5750\pm 0.0350$ | $0.5320\pm 0.0158$ | $0.5433\pm 0.0079$ | $0.5417\pm 0.0039$ |

**Colored-OU time step ($\lambda=0.2, \tau_T=5.0, t=15$, $n_{\rm runs}=8000$, exact var $=1238.840$; `ou_conv_dt` tests $\Delta t\in\{0.05, 0.01, 0.002\}$, omitting the relied-upon $0.005$ run in `ou_rows` which gave $1242.27$, $+0.28\%$ at $n_{\rm runs}=6000$):**
| $\Delta t$ | 0.05 | 0.01 | 0.002 (beyond 0.005) |
|---|---|---|---|
| $\mathrm{Var}_{\rm sim}$ (rel. err) | $1196.46$ ($-3.42\%$) | $1218.47$ ($-1.64\%$) | $1232.74$ ($-0.49\%$) |

**1D RD Fourier grid ($D_{\rm eff}=2.0, L=20, t=12$; continuum $V_{\rm eff}=24.56\text{ m}$):**
| $M$ | 16 | **32** (relied) | 64 | 128 (beyond) |
|---|---|---|---|---|
| $V_{\rm eff}$ (m) | $18.2240$ | $18.2566$ | $18.2647$ | $18.2667$ |

**Allen–Cahn spectral PDE ($h=0.02, L=60, t=80$, exact $v_{\rm bias}=0.042426$):**
| $(N_x, \Delta t)$ | $(128, 0.05)$ | $(256, 0.02)$ | **$(512, 0.005)$** (relied) | $(1024, 0.002)$ (beyond) |
|---|---|---|---|---|
| $v_{\rm meas}$ (rel. err) | $0.041641$ ($-1.85\%$) | $0.042107$ ($-0.75\%$) | $0.042358$ ($-0.16\%$) | $0.042410$ ($-0.04\%$) |

---

## 6. Files, Figures & Exact Reproduction Command

- `chiral_theory.py` — constants, opened-source kinetic parameters, and exact analytical formulas.
- `run_all.py` — all 6 numerical experiments, convergence sweeps, JSON summaries, and 5 figures.
- `results_summary.json` & `convergence_tables.json` — compact machine-readable numerical outputs.
- `fig1_hochberg_audit.png`, `fig2_gillespie_and_colored_ou.png`, `fig3_mixing_rd_allencahn.png`, `fig4_hb_and_soai_phase.png`, `fig5_master_feasibility_window.png`.

**Exact single-core reproduction command (~162 s):**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-011196/run_all.py
```

---

## 7. Weakest Steps & What Remains Open

1. **Cross-species parameter stitching (weakest step):** Yu et al. (2024) measured `LL-Pro-Pro` resolving `rac`-Ala (and reported forward `LL-Ala-Ala` selectivity of only 7.8% ee D), while Deng et al. (2024) measured `Ac-Leu-CN + L-Val/L-Ala/LL-Val-Val`. No single amino acid yet closes both steps with all measured constants (nor is `ΔΔG_pv^‡` calculated for the dipeptide–aldimine transition state; we used `Δ_pv E` magnitude as proxy for `g`).
2. **Compartment 1 side reactions / irreversibility:** Keeping `k_rac << k_rac,max = 3.02e-6 s^-1` ($R=1.27$) requires suppressing the full reversible `pyr + PM` equilibration (`k_rac,cat = 1.51e-5 s^-1` in Yu 2024) and excluding $\text{Cu}^{2+}/\text{Al}^{3+}$.
3. **Environmental / cryptochiral noise:** Shared equilibrium $\delta T(t)$ cancels between $L$ and $D$, but macroscopic cooling drift $>0.063\text{ K}$ (estimated from $(1-1/\rho)RT^2/E_a$ at fixed $t_1$ with $E_a=75\text{ kJ mol}^{-1}$, neglecting $R(T)$'s $\Delta\Delta H\approx -3.6\text{ kJ mol}^{-1}$) pushes $\tau_{\rm eff}=0.80$ below threshold ($\rho < 1$). Unmodeled chiral mineral/impurity contamination above $g \sim 10^{-16}\text{–}10^{-14}$ would dominate PVED identically to a biased seed.
4. **Finite conversion, mass balance, dimer hydrolysis & higher-order Soai kinetics:** We modeled ligation in Deng (2024) as irreversible and complete ($G'(0)=R+1$), whereas at Deng's measured 94% conversion $G'(0)_{94\%}=2.212$ ($R=1.27$) and $2.778$ ($R=2.13$), pushing $\tau_{\rm eff}=0.80$ to $\rho_{94\%}=0.9808<1$ (requiring $\tau_{\rm eff}\ge 0.816$ or $>97\%$ conversion). Maintaining $C_{\rm dim}=0.10\text{ M}$ from $0.10\text{ M}$ monomer at $\tau_{\rm eff}=1.0$ ($0.00810\text{ M}$ homodimer formed per cycle at $R=1.27$) requires $\sim 12.3\times$ evaporative concentration/recycling (or a larger Compartment 2 batch), and $t_2=3.0\text{ d}$ requires $[\text{Ac-Leu-CN}]=0.4\text{ M}$. We also omitted Trapp (2020)'s unpublished 26-ODE hemiacetal-pair equations.
5. **Prebiotic concentration:** $C_{\rm mon}=C_{\rm dim}=0.10\text{ M}$ assumes a concentrated tidal/evaporative pool, not bulk ocean.
6. **What remains open:** Demonstrating a *single-species* closed prebiotic autocatalytic network (or experimentally verified cross-catalytic amino-acid/carbohydrate network with full rate constants) with *ab initio* $\Delta\Delta G_{\rm pv}^\ddagger$ on its rate-determining stereoselective transition state, tested under explicit 3D turbulent convection, hydrolysis, and trace chiral contamination.
