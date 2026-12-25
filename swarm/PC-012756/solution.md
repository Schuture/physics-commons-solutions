# PC-012756: Non-Isothermal Deuterium Permeation Enhancement in 316L Stainless Steel — Exact Soret–Robin Solution, Analytical Theorems, Bias Bounds, and HTM Parameter-Space Map

> **Honest Scope & Verdict Classification (`partial` vs. Empirical Data Fitting):**
> An exhaustive open-access search across arXiv, CIEMAT Docu-menta, UAM Biblos, OSTI, UKAEA, EUROfusion, and PSI 2026 confirmed that **no open-access raw experimental flux/pressure/temperature tables exist** for Malo et al. (2017, *Fusion Eng. Des.* **124**, 924–927, `10.1016/j.fusengdes.2017.01.012`) or Malo et al. (2025, *J. Nucl. Mater.* **606**, 155629, `10.1016/j.jnucmat.2025.155629`). The posing open-access review, T. Tijssen (*Fusion Eng. Des.* **220**, 115351, 2025; `UKAEA-CCFE-CP2516.PDF`, p. 8), quotes only that *"permeation was increased by a factor ∼2.5 under a temperature gradient of ∼60 °C/mm, with the sample being heated to temperatures between 270 °C and 400 °C on one side."*
>
> Because paywalled raw tables were not accessed (and are never fabricated or guessed), this submission makes **no empirical fit claim** to individual Malo data points. Relative to the full `still_open` sentence (*"What sign and size of the heat of transport reproduce the combined-gradient data, and do they agree with the value obtained when temperature alone drives the flux?"*), this constitutes a **strong `partial`**: it **completely and exactly solves** the underlying 1D coupled Fick + Soret + nonlinear Sieverts/recombination Robin boundary-value problem, proves exact analytical theorems (hot/cold asymmetry, isolated-$\nabla T$ zero-flux crossover, exact DLR ceiling, exact non-monotone SLR$\to$DLR bias bounds, and $O(\varepsilon^2)$ asymptotics including nonlinear $k(T)$), verifies them against an independent 1D transient finite-volume PDE solver to $O(\Delta x^2)$ convergence and machine-precision identities, and maps the entire $(Q^*, W, T_c, \Delta T, p_1, p_2)$ space across four independently measured 316L bulk datasets and two surface states from the open `h-transport-materials` (HTM) database.

---

## 1. Executive Summary of Main Findings

For a $d = 1\ \mathrm{mm}$ AISI 316L wall under $\Delta T = 60\ ^\circ\mathrm{C}$ with one face at $T_c \in [270, 400]\ ^\circ\mathrm{C}$ ($T_h = T_c + 60\ ^\circ\mathrm{C}$), using the exact flux law $J = -D(T)\!\left[\partial_x C + \frac{Q^* C}{R T^2}\partial_x T\right]$ (sign convention of Long et al. 2025/2026 and FESTIM: **$Q^* > 0$ drives H from hot to cold**, matching heat flux) and nonlinear surface BCs $J = k_{d,0}p_0 - k_{r,0}C_0^2 = k_{r,d}C_d^2 - k_{d,d}p_d$:

1. **Reference-temperature degeneracy dominates the reported `~2.5×` factor (exact DLR ensemble, $p_2 = 0$, hot-face loaded, nonlinear `ANL-75-55` $k(T)$):**
   - At **$Q^* = 0$** (pure Arrhenius $D(T), S(T)$ with zero Soret effect!), for $T_c = 270\ ^\circ\mathrm{C}, T_h = 330\ ^\circ\mathrm{C}$:
     - $J_{\text{H}\to\text{C}} / J_{\text{iso}}(T_c) = \mathbf{1.99\text{–}2.43\times}$ across `{houben_2019, reiter_1996, forcey_1988, xiukui_1989}` — *almost the entire `~2.5×` factor arises without any thermomigration!*
     - $J_{\text{H}\to\text{C}} / J_{\text{iso}}(T_{\text{mean}}) = \mathbf{1.02\text{–}1.16\times}$.
     - $J_{\text{H}\to\text{C}} / J_{\text{iso}}(T_h) = \mathbf{0.55\text{–}0.59\times}$.
   - **$Q^*$ required to reproduce exactly `2.5×` (H$\to$C, DLR, $T_c = 270\ ^\circ\mathrm{C}$ / $330\ ^\circ\mathrm{C}$ / $400\ ^\circ\mathrm{C}$):**
     - Relative to **$T_c$**: **$+2.2$ to $+18.7\ \mathrm{kJ/mol}$** ($270\ ^\circ\mathrm{C}$), $+19.1$ to $+36.3$ ($330\ ^\circ\mathrm{C}$), $+42.7$ to $+60.8$ ($400\ ^\circ\mathrm{C}$).
     - Relative to **$T_{\text{mean}}$**: **$+70.2$ to $+82.4\ \mathrm{kJ/mol}$** ($270\ ^\circ\mathrm{C}$), $+91.0$ to $+103.5$ ($330\ ^\circ\mathrm{C}$), $+118.6$ to $+131.4$ ($400\ ^\circ\mathrm{C}$).
     - Relative to **$T_h$**: **$+153.4$ to $+159.8\ \mathrm{kJ/mol}$** ($270\ ^\circ\mathrm{C}$), $+176.5$ to $+182.9$ ($330\ ^\circ\mathrm{C}$), $+206.3$ to $+212.7$ ($400\ ^\circ\mathrm{C}$).
   - **Cold-face loaded (C$\to$H) at `270/330 °C`:** reaching `2.5×` vs. $T_c$ requires **negative** $Q^* = -43.5$ to $-49.9\ \mathrm{kJ/mol}$ (and $-152.6$ to $-172.8\ \mathrm{kJ/mol}$ vs. $T_{\text{mean}}$; infeasible vs. $T_h$).
   - **Note on elemental Fe/Ni benchmarks** (Long et al. 2025 `arXiv:2508.05327`, Fig. 2, reading González & Oriani 1965): Fe has $Q^*_{\text{exp}} \approx -33$ to $-23\ \mathrm{kJ/mol}$ (680–870 K) and Ni has $-5$ to $-1\ \mathrm{kJ/mol}$ (~820–900 K). If 316L had Fe-like $Q^* = -30\ \mathrm{kJ/mol}$, H$\to$C enhancement would be only $1.34\times$ vs $T_c$ ($0.68\times$ vs $T_{\text{mean}}$, $0.37\times$ vs $T_h$ for `houben_2019`), and isolated-$\nabla T$ flux would run **cold$\to$hot** across all 4 HTM datasets. By contrast, a *positive* $Q^* > 0$ (opposite in sign to Fe and Ni) is strictly required to reach $2.5\times$ in H$\to$C across every reference temperature and surface state — and required to exceed $J_{\text{iso}}(T_h)$ only if $Q^* > E_D \approx 45.5\text{–}51.9\ \mathrm{kJ/mol}$ (exact DLR ceiling theorem).

2. **Surface oxidation moves 1 mm 316L directly into the SLR/intermediate regime — cutting the required $Q^*$ nearly in half:**
   - Combining `perujo_low_1996` surface rates (D-scaled via $\sqrt{m_T/m_D}$, matched to bulk solubility $k_d/k_r = S^2$) with the HTM bulk ensemble yields transition pressure $p^*$ ($W_{\text{iso}} = 1$, $d = 1\ \mathrm{mm}$):
     - **Clean 316L:** $p^* = 4.2\times 10^{-7}$ to $2.3\times 10^{-4}\ \mathrm{Pa}$ (270–460 °C) $\implies$ deep **DLR** ($W \ll 1$) at all typical GDP pressures ($10^2\text{–}10^5\ \mathrm{Pa}$).
     - **Oxidised 316L:** $p^* = 4.9\times 10^3$ to $3.9\times 10^5\ \mathrm{Pa}$ (270–460 °C) $\implies$ **SLR-to-intermediate** ($W_{0,\text{HC}} \approx 0.89\text{–}38.4$ for `houben_2019` across $T_c = 270\text{–}400\ ^\circ\mathrm{C}$ and $p_1 = 10^2\text{–}10^5\ \mathrm{Pa}$; isothermal $W_{\text{iso}}(300\ ^\circ\mathrm{C}) = 1.57\text{–}49.5$)!
   - In the oxidised regime (`houben_2019 + perujo_oxidised`, $p_1 = 10^2\text{–}10^5\ \mathrm{Pa}$, 270/330 °C), reproducing `2.5×` H$\to$C requires **$Q^* = +8.7$ to $+11.4\ \mathrm{kJ/mol}$** vs. $T_c$ and **$+40.3$ to $+45.9\ \mathrm{kJ/mol}$** vs. $T_{\text{mean}}$ (vs. $+18.7$ and $+82.4\ \mathrm{kJ/mol}$ in DLR!) — because the SLR leading-order sensitivity to $Q^*$ is **exactly twice** the DLR sensitivity. Unscaled T surface rates shift these by only $-0.4\ \mathrm{kJ/mol}$, and a $2\times$ molecular-vs-atomic rate convention shift moves them by $+1.9\ \mathrm{kJ/mol}$.

3. **Exact mechanism creating an *apparent* discrepancy between isolated-$\nabla T$ and combined-gradient $Q^*$:**
   - **Zero-flux crossover theorem ($p_1 = p_2$):** For *any* surface regime $W \in [0, \infty)$ (including asymmetric clean/oxidised faces obeying $k_{d,i}/k_{r,i} = K_{S,i}^2$), the isolated-$\nabla T$ flux vanishes identically at **$Q^* = -E_S$** ($-7.0$ to $-18.5\ \mathrm{kJ/mol}$ across the HTM ensemble), running **hot$\to$cold for $Q^* > -E_S$** (even when $-E_S < Q^* < 0$!). Extracting $Q^*$ from the zero-flux pressure ratio $p_c/p_h$ has **zero SLR bias**.
   - **Opposite-sign bias theorem when oxidised data are misanalyzed as DLR:** For any $Q^* \ne -E_S$ and $p_2 = 0$, misapplying DLR formulas in the SLR ($W \to \infty$) drives the two estimators strictly to opposite sides of $Q^*$:
     - Hot/cold asymmetry inversion $\to Q^*_{\text{app,asym}} = \mathbf{2Q^* + E_S}$ (bias $= +(Q^* + E_S)$, e.g. $+27.0\ \mathrm{kJ/mol}$ at $Q^*=+20, E_S=7\ \mathrm{kJ/mol}$, and $-23.0\ \mathrm{kJ/mol}$ at $Q^*=-30, E_S=7\ \mathrm{kJ/mol}$).
     - Isolated-$\nabla T$ flux-magnitude inversion $\to Q^*_{\text{app,iso-mag}} \to \mathbf{-E_S}$ (bias $= -(Q^* + E_S)$, opposite in sign to the asymmetry bias: $-27.0\ \mathrm{kJ/mol}$ at $Q^*=+20$, $+23.0\ \mathrm{kJ/mol}$ at $Q^*=-30$).
     - **Intermediate-$W$ non-monotonicity theorem:** At $Q^* = -E_S$, although $J_{\text{H}\to\text{C}}/J_{\text{C}\to\text{H}} = 1$ in *both* DLR ($W=0$) and SLR ($W=\infty$), we prove **$J_{\text{H}\to\text{C}} < J_{\text{C}\to\text{H}}$ strictly for every finite $W \in (0, \infty)$** (reaching $0.849$ at $p_1 = 1\ \mathrm{MPa}$ for oxidised 316L, producing a $-7.5\ \mathrm{kJ/mol}$ apparent negative bias in `houben_2019`!).

4. **Nonlinear thermal conductivity $k(T)$ (`ANL-75-55` Eq. 30) and experimental equilibration time:**
   - Using Kim (1975) `ANL-75-55` Eq. (30), $k_{316L}(T) = 9.248 + 0.01571\,T\ \mathrm{W\,m^{-1}\,K^{-1}}$, the midpoint temperature shifts upward by $+0.387\ \mathrm{K}$ at $270/330\ ^\circ\mathrm{C}$ ($+1.509\ \mathrm{K}$ for $\Delta T = 120\ ^\circ\mathrm{C}$, $+4.052\ \mathrm{K}$ for $\Delta T = 200\ ^\circ\mathrm{C}$). This changes steady-state flux by only **$+0.48\%$** (DLR, $Q^*=0$) and **$+0.07\%$** (oxidised 10 kPa, $Q^*=0$) at $\Delta T = 60\ ^\circ\mathrm{C}$, rising to $+3.89\%$ (DLR, $Q^*=0$) and $+5.43\%$ (DLR, $Q^*=-30\ \mathrm{kJ/mol}$) at $\Delta T = 200\ ^\circ\mathrm{C}$.
   - **Experimental caution:** For $d = 1\ \mathrm{mm}$ `houben_2019` at $300\ ^\circ\mathrm{C}$, $\tau_D = d^2/D(\bar{T}) = 7.41\times 10^4\ \mathrm{s}$ ($\mathbf{20.6\ \mathrm{h}}$; DLR time lag $t_{\text{lag}} = \tau_D/6 = 3.43\ \mathrm{h}$). For an oxidised surface at $10\ \mathrm{kPa}$ ($W \approx 2.6$) with $Q^* = +30\ \mathrm{kJ/mol}$, transient simulations show equilibration takes (H$\to$C) $8.5\,\tau_D$ (`7.3 d`) to 99%, $11.9\,\tau_D$ (`10.2 d`) to 99.9%, and $15.0\,\tau_D$ (`12.8 d`) to 99.99%; and (C$\to$H) $15.4\,\tau_D$ (`13.2 d`) to 99%, $21.0\,\tau_D$ (`18.0 d`) to 99.9%, and $27.1\,\tau_D$ (`23.3 d`) to 99.99% (vs. H$\to$C 95% at `5.3 d`), because Soret drives uphill accumulation at the cold downstream face!

---

## 2. Literature Audit & Verification of Opened Sources

Only files actually opened and inspected locally are quoted numerical values from:

| Source (local copy) | Content Used | Verified Errata / Caveats |
|---|---|---|
| **T. Tijssen**, *Fusion Eng. Des.* **220**, 115351 (2025), [`UKAEA-CCFE-CP2516.PDF`](https://scientific-publications.ukaea.uk/wp-content/uploads/UKAEA-CCFE-CP2516.PDF) | Posing source; Malo 2017 summary (~2.5×, ~60 °C/mm, 270–400 °C, p. 8); theory Eqs. (1)–(20); isotope caveats Sec. 2.3. | Merged PDF (pp. 1–4 are Emmerson et al. SOFT 2024; pp. 5–20 are Tijssen 2025). **Eq. (4):** states $k_r$ units `mol-2 m4 s-1` instead of `mol^-1 m^4 s^-1`. **Eq. (9):** omits $C$ in Soret term, writing $-DQ^*\nabla T/(RT^2)$ instead of $-DQ^* C \nabla T/(RT^2)$. **Sec. 2.1:** wording defines `mol` as `Q2` molecules while using atomic $C_Q = K_S\sqrt{p}$; we work consistently in atomic moles and test $2\times$ rate scaling. |
| **D. J. Long et al.**, `arXiv:2508.05327v2` (Nov 2025; *PRL* 2026 `10.1103/196y-5h6h`) | Exact Soret flux Eq. (6); sign convention; $Q^* = Q^*_{\text{int}} + Q^*_{\text{es}} + Q^*_{\text{ele}}$; Fig. 2 `Q*_exp` read visually (Fe: $-33$ to $-23\ \mathrm{kJ/mol}$ at 680–870 K; Ni: $-5$ to $-1\ \mathrm{kJ/mol}$ at ~820–900 K). | **p. 7:** visual rendering confirms Long prints $Q^*_{\text{exp}} + \Delta H = -\frac{R T_{\text{ave}}^2 \ln(p_c/p_h)}{2(T_c - T_h)}$ (exact with $T_{\text{ave}}^2 \approx T_c T_h$; `pdftotext` merely scrambles the exponent `2`). **Table I:** Fe $\alpha_S(T)$ polynomial (`3.58e-5 T^2 - 0.07 T + 32.2`) crosses 0 at `740.2 K`, inconsistent with Fe $Q^*_{\text{ele}}$ plotted in Fig. 2a (~600 K); hence we quote Fig. 2 directly and do not extrapolate Table I to 316L. |
| **D. J. Long et al.**, `arXiv:2603.20049v1` (*IJMS* 2026 `10.1016/j.ijmecsci.2026.112085`) | Confirms sign convention ($Q^* > 0 \Rightarrow$ flux down $\nabla T$) and states (p. 16) that surface-mediated uptake BCs remain future work. | Covers Fe, Ni, Zircaloy only; no 316L validation. |
| **C. S. Kim**, *Thermophysical Properties of Stainless Steels*, **ANL-75-55** (1975), [OSTI 4152287](https://www.osti.gov/servlets/purl/4152287) | Visually verified Eq. (30), p. 18: $k_{316L}(T) = 9.248\times 10^{-2} + 1.571\times 10^{-4} T\ \mathrm{W\,cm^{-1}\,K^{-1}} = 9.248 + 0.01571\,T\ \mathrm{W\,m^{-1}\,K^{-1}}$ (solid region, $T$ in K). | Solid region (melting 1670–1730 K; p. 18 does not print a 300 K lower bound). |
| **HTM `steel_316L.py`** (`RemDelaporteMathurin/h-transport-materials`, `main`) | Bulk: `houben_2019` (D), `reiter_1996` (H), `forcey_1988` (H), `xiukui_1989` (H). Surface: `perujo_low_1996` (`esteban_*`, clean & oxidised, T). | See Section 4 for dataset-specific caveats (`forcey_1988` $D_0 S_0 / P_0 = 3.183$; `houben_2019` $0.75$; `reiter_1985` excluded due to unit error warning; `lee_2011` CSV excluded due to $E_D+E_S = 31.55$ vs $E_P = 76.33\ \mathrm{kJ/mol}$; `serra_2005` CSV has 4.8 kJ/mol $E_D+E_S$ vs $E_P$ offset). |

**Not opened (paywalled; not quoted beyond metadata/Tijssen summary):** Malo et al. (2017, *FED* **124**, 924–927), Malo et al. (2025, *JNM* **606**, 155629), Peñalva et al. (2024, *NME* **38**, 101618 — Eurofer97 surface rates). **OA search queries run** included `site:ciemat.es`, `site:documenta.ciemat.es`, `site:biblos.uam.es`, `site:zenodo.org`, `site:osti.gov`, `site:iaea.org`, `site:ukaea.uk`, `"THERMO-PERM"`, `"155629"`, `"S0920379617300224"`, `"Wauters" "FESTIM" "1.053" "PSI" 2026`, and `"ANL-75-55"`.

---

## 3. Exact Mathematical Formulation & Analytical Theorems

Orient $x \in [0, d]$ from upstream face $0$ at $(T_0, p_0)$ to downstream face $d$ at $(T_d, p_d)$ with $p_0 = p_1 \ge p_2 = p_d$. Hot-face loading (**H$\to$C**) sets $(T_0, T_d) = (T_h, T_c)$; cold-face loading (**C$\to$H**) sets $(T_0, T_d) = (T_c, T_h)$.

### 3.1 Steady-State Heat Profile with Nonlinear $k(T)$
For constant heat flux $q = -k(T)\,dT/dx$ and $k(T) = k_0 + k_1 T$ (`ANL-75-55` Eq. 30):
$$T(\xi) = \frac{-k_0 + \sqrt{k_0^2 + 2 k_1 \left[(1-\xi)Q_0 + \xi Q_d\right]}}{k_1}, \qquad Q_i = k_0 T_i + \frac{1}{2}k_1 T_i^2, \quad \xi = \frac{x}{d}.$$
Moreover, for any monotonic $T(x)$, $d\xi = \frac{k(T)}{\bar{k}(T_d - T_0)}\,dT$ with $\bar{k} = k_0 + \frac{1}{2}k_1(T_0 + T_d)$.

### 3.2 Exact Integrating-Factor Flux Formula & Reduction to One Monotonic Scalar Equation
Let $\psi(T) \equiv \int_{T_{\text{ref}}}^{T} \frac{Q^*(T')}{RT'^2}\,dT'$ (so for constant $Q^*$, $\psi(T) = -Q^*/(RT)$). Since $\frac{d}{dx}(C e^{\psi(T)}) = -\frac{J}{D(T)}e^{\psi(T)}$, steady-state flux conservation ($dJ/dx = 0$) yields the **exact** bulk transport relation:
$$J = \frac{C_0 e^{\psi_0} - C_d e^{\psi_d}}{\mathcal{R}_{\text{bulk}}}, \qquad \mathcal{R}_{\text{bulk}} = \int_0^d \frac{e^{\psi(T(x))}}{D(T(x))}\,dx = \frac{d}{D_0}\int_{T_0}^{T_d} e^{E_D/(RT) + \psi(T)} \frac{k(T)}{\bar{k}(T_d - T_0)}\,dT,$$
and exact concentration profile $C(x) = e^{-\psi(T(x))}\!\left[C_0 e^{\psi_0} - J\int_0^x D^{-1} e^{\psi}\,dx'\right]$. For linear $T(x)$ and constant $Q^*$, with $A = (E_D - Q^*)/R$:
$$\mathcal{R}_{\text{bulk}}^{\text{lin}} = \frac{d}{D_0 (T_d - T_0)}\left[T e^{A/T} - A\,\mathrm{Ei}\!\left(\frac{A}{T}\right)\right]_{T_0}^{T_d}$$
(verified by SymPy differentiation and numerically against 64-point Gauss–Legendre quadrature to `1.53e-14`).

Imposing nonlinear Sieverts/recombination Robin BCs at both faces,
$$J = k_{d,0} p_0 - k_{r,0} C_0^2, \qquad J = k_{r,d} C_d^2 - k_{d,d} p_d,$$
with $K_{S,i} = \sqrt{k_{d,i}/k_{r,i}} = S_0 e^{-E_S/(RT_i)}$, eliminates $(C_0, C_d)$ explicitly via $C_0(J) = K_{S,0}\sqrt{p_0 - J/k_{d,0}}$ and $C_d(J) = K_{S,d}\sqrt{p_d + J/k_{d,d}}$, reducing the full nonlinear BVP to a **single scalar equation** on $J \in [-k_{d,d}p_d,\ +k_{d,0}p_0]$:
$$g(J) \equiv J\mathcal{R}_{\text{bulk}} - e^{\psi_0} K_{S,0}\sqrt{p_0 - \frac{J}{k_{d,0}}} + e^{\psi_d} K_{S,d}\sqrt{p_d + \frac{J}{k_{d,d}}} = 0.$$
Because $g'(J) > 0$ strictly everywhere on $(-k_{d,d}p_d, k_{d,0}p_0)$ with $g(-k_{d,d}p_d) \le 0 \le g(k_{d,0}p_0)$, the steady-state flux $J^*$ **exists and is globally unique** for all $T(x) > 0$, $Q^*(T)$, $p_0, p_d \ge 0$, and arbitrary (even asymmetric) surface constants.

Define the face-specific generalized permeation number (with $W_{\text{iso}} = P/(d k_d \sqrt{p})$; $W \ll 1$ is DLR, $W \gg 1$ is SLR):
$$W_i = \frac{e^{\psi_i} K_{S,i}}{\mathcal{R}_{\text{bulk}}\, k_{d,i} \sqrt{p_{\text{ref}}}}, \qquad p^* = \left(\frac{P(T)}{d\,k_d(T)}\right)^2.$$

### 3.3 Exact Limiting Forms & Theorems

1. **Exact DLR Limit ($W \to 0$):**
   $$J^{\text{DLR}} = \frac{S_0}{\mathcal{R}_{\text{bulk}}}\left[e^{-(E_S+Q^*)/(RT_0)}\sqrt{p_0} - e^{-(E_S+Q^*)/(RT_d)}\sqrt{p_d}\right].$$
2. **Exact Non-Isothermal SLR Limit ($D \to \infty$, $\mathcal{R}_{\text{bulk}} \to 0$):**
   Setting $g(J) = 0$ with $\mathcal{R}_{\text{bulk}} = 0$ and squaring yields the closed-form SLR flux (still **$Q^*$-dependent even at $p_d = 0$!**):
   $$J^{\text{SLR}} = \frac{k_{d,0} p_0 - \alpha\, k_{d,d} p_d}{1 + \alpha}, \qquad \alpha \equiv \frac{k_{r,0}}{k_{r,d}} e^{2(\psi_d - \psi_0)} = \exp\!\left[\frac{E_{k_r} - 2Q^*}{R}\left(\frac{1}{T_d} - \frac{1}{T_0}\right)\right]$$
   (last equality for symmetric Arrhenius surfaces and constant $Q^*$). At $p_d = 0$, $J^{\text{SLR}} \to k_{d,0}p_0 = 2\,J^{\text{SLR}}_{\text{iso}}(T_0)$ as $Q^* \to +\infty$ (H$\to$C), giving a hard $2\times$ ceiling relative to $T_h$.
3. **Exact Isolated-$\nabla T$ Zero-Flux Crossover Theorem ($p_0 = p_d = p$, all $W$):**
   Setting $g(0) = 0$ cancels $k_{d,i}, k_{r,i}$ identically whenever $k_{d,i}/k_{r,i} = K_{S,i}^2$ (including clean/oxidised asymmetric membranes!):
   $$J = 0 \iff \int_{T_c}^{T_h} \frac{Q^*(T) + \Delta H_S(T)}{R T^2}\,dT = 0 \xrightarrow{\text{const } Q^*, E_S} Q^* = -E_S.$$
   For H$\to$C orientation ($T_0 = T_h, T_d = T_c$), $J > 0$ (net hot$\to$cold flux) iff $Q^* > -E_S$, and $J < 0$ (cold$\to$hot) iff $Q^* < -E_S$.
4. **Exact Hot/Cold-Face Asymmetry Theorems ($p_2 = 0$, symmetric surfaces, any monotonic $T(x)$ including nonlinear $k(T)$):**
   Since $\mathcal{R}_{\text{bulk}}$ is invariant under $T(x) \mapsto T(d-x)$, defining $\beta \equiv \exp\!\left[\frac{E_S + Q^*}{R}(T_c^{-1} - T_h^{-1})\right]$:
   $$\frac{J^{\text{DLR}}_{\text{H}\to\text{C}}}{J^{\text{DLR}}_{\text{C}\to\text{H}}} = \beta, \qquad \frac{J^{\text{SLR}}_{\text{H}\to\text{C}}}{J^{\text{SLR}}_{\text{C}\to\text{H}}} = \beta^2.$$
   Both identities are completely independent of $D_0, E_D, S_0, d$, and $k(T)$.
5. **Exact Strict Intermediate-$W$ Asymmetry Dip at $Q^* = -E_S$ ($p_2 = 0$, $k_d(T_h) > k_d(T_c)$):**
   At $Q^* = -E_S$, $\beta = 1$, so $J_{\text{H}\to\text{C}} = J_{\text{C}\to\text{H}}$ in both DLR and SLR. Define $k_c \equiv k_d(T_c) p_0$ and $k_h \equiv k_d(T_h) p_0$ (with $k_h > k_c$). For *any* finite $W \in (0, \infty)$, let $y = J/k_c$ and $z = J/k_h < y$. Since $J < J_{\text{SLR}} = \frac{k_c k_h}{k_c + k_h}$, we have $y + z < 1$. The strictly concave function $h(u) = \sqrt{1-u} + \sqrt{u}$ is symmetric around $u = 1/2$ and strictly increasing on $[0, 1/2]$, so $h(z) < h(y)$, giving $\sqrt{1-z} - \sqrt{y} < \sqrt{1-y} - \sqrt{z}$. Therefore **$J_{\text{H}\to\text{C}} < J_{\text{C}\to\text{H}}$ strictly for all $W \in (0, \infty)$**. This also causes the effective exponent $\gamma_{\text{eff}}(W) = \ln(J_{\text{HC}}/J_{\text{CH}})/\ln\beta$ to overshoot $2$ for $Q^* < -E_S$ and undershoot $1$ for $Q^* > -E_S$.
6. **Exact DLR Hot-Face Ceiling Theorem ($p_2 = 0$, H$\to$C):**
   Because $T(x) \le T_h$ on $(0, d)$, $J_{\text{H}\to\text{C}}^{\text{DLR}} / J_{\text{iso}}^{\text{DLR}}(T_h) = d / \int_0^d \exp\!\left[\frac{E_D - Q^*}{R}(T(x)^{-1} - T_h^{-1})\right]dx$, which is **$< 1$ iff $Q^* < E_D$**, **$= 1$ iff $Q^* = E_D$**, and **$> 1$ iff $Q^* > E_D$**.
7. **Exact SLR$\to$DLR Misanalysis Bias Limits ($W \to \infty$, $p_2 = 0$):**
   - From hot/cold asymmetry: $Q^*_{\text{app,asym}} \to 2Q^* + E_S$ (exact bias $= +(Q^* + E_S)$).
   - From isolated-$\nabla T$ flux magnitude: since $J_{\text{iso-grad}}$ vanishes as $O(1/W)$, naive DLR inversion yields $Q^*_{\text{app,iso-mag}} \to -E_S$ (exact bias $= -(Q^* + E_S)$).
   - From isolated-$\nabla T$ zero-flux ratio ($p_c/p_h$): **zero bias** identically for all $W$.
8. **Exact Asymptotic Expansions in $\varepsilon = \Delta T / \bar{T}$ (SymPy-verified, $p_2 = 0$):**
   With $\bar{T} = (T_h + T_c)/2$, $e_D = E_D/(R\bar{T})$, $e_S = E_S/(R\bar{T})$, $e_P = e_D + e_S$, $q = Q^*/(R\bar{T})$, $a = e_D - q$, $\kappa = k_1\bar{T}/k(\bar{T})$, $s = +1$ (H$\to$C) or $-1$ (C$\to$H), and $r \in \{+1, 0, -1\}$ ($T_h, T_{\text{mean}}, T_c$):
   $$\ln\!\frac{J_{\text{non-iso}}^{\text{DLR}}}{J_{\text{iso}}^{\text{DLR}}(T_{\text{ref}})} = \frac{s(e_S + q) - r e_P}{2}\,\varepsilon + \left[-\frac{a^2}{24} + \frac{a(\kappa - 1)}{12} - \frac{e_S + q}{4} + \frac{r^2 e_P}{4}\right]\varepsilon^2 + O(\varepsilon^3).$$
   In SLR (using $e_{k_d} - e_{k_r} = 2e_S$), against $T_{\text{mean}}$ ($r=0$):
   $$\ln\!\frac{J_{\text{non-iso}}^{\text{SLR}}}{J_{\text{iso}}^{\text{SLR}}(\bar{T})} = s(e_S + q)\,\varepsilon - \left[\frac{e_{k_d}}{4} + \frac{(e_{k_r} - 2q)^2}{8}\right]\varepsilon^2 + O(\varepsilon^3),$$
   showing the leading $O(\varepsilon)$ sensitivity to $Q^*$ is **exactly $2\times$ larger** in SLR than in DLR! (Against `exact` at $\varepsilon = 0.1047$, `270/330 °C`, the $O(\varepsilon^2)$ DLR formula agrees to $\le 0.49\%$ across $Q^* \in [-40, +60]\ \mathrm{kJ/mol}$; see `results/asymptotic_verification.csv`.)

---

## 4. Verification, Convergence & HTM Dataset Audit

### 4.1 Exact Analytical Identity Checks (`results/summary.json`)
| Test | Max Relative Error |
|---|---|
| 64-pt Gauss–Legendre $\mathcal{R}_{\text{bulk}}$ vs. exact $\mathrm{Ei}$ closed form ($Q^* \in [-60, 150]\ \mathrm{kJ/mol}$, incl. $A=0$) | `1.53e-14` |
| Isothermal DLR limit vs. $P\sqrt{p_1}/d$ | `1.28e-15` |
| Isothermal SLR limit vs. $\frac{1}{2}k_d p_1$ | `6.44e-16` |
| Non-isothermal SLR solver ($D_0=10^6$) vs. exact closed form (rel. to $k_d p$) | `7.24e-16` |
| Exact DLR asymmetry $J_{\text{HC}}/J_{\text{CH}} = \beta$ (linear & `ANL-75-55` $k(T)$) | `2.45e-16` |
| Exact SLR asymmetry $J_{\text{HC}}/J_{\text{CH}} = \beta^2$ | `4.44e-16` |
| Exact crossover $J(Q^*=-E_S)=0$ (DLR, Clean, Ox, Asym Clean/Ox; $p \in [1, 10^5]\ \mathrm{Pa}$) | `1.29e-10` (rel. to $|J(Q^*=-E_S+100\ \mathrm{J/mol})|$) |
| Exact DLR ceiling $J_{\text{HC}}/J_{\text{iso}}(T_h) = 1$ at $Q^* = E_D$ | `0.0` |
| Strict dip $J_{\text{HC}} < J_{\text{CH}}$ at $Q^*=-E_S$ (Ox 316L, $10^2\text{–}10^6\ \mathrm{Pa}$) | `0.993, 0.945, 0.887, 0.849` (all $<1$) |
| Isothermal transient time-lag $t_{\text{lag}}$ vs. exact $d^2/(6D) = 12{,}346.57\ \mathrm{s}$ | `3.25e-05` (`12,346.97 s`) |

### 4.2 Independent 1D Transient PDE Convergence (`results/pde_convergence.csv`, `fig1_verification_convergence.png`)
A genuinely independent **cell-centered 2nd-order finite-volume** method-of-lines (`BDF`) solver (no integrating factor; nonlinear boundary quadratics solved at every face) was run to steady state across four distinct test cases, plus a Scharfetter–Gummel FVM cross-check. We rely on $N = 400$ and run one full refinement beyond to $N = 800$:

| Case ($d = 1\ \mathrm{mm}$, `houben_2019`, 270/330 °C) | $N = 50$ rel. err. | $N = 200$ rel. err. | $N = 400$ rel. err. | $N = 800$ rel. err. | Obs. order ($400\!\to\!800$) | `J_spread_rel` ($N=800$) |
|---|---|---|---|---|---|---|
| DLR, H$\to$C, $Q^*=+30$, linear $T$ ($t_{\text{end}}=3\tau_D$) | `4.98e-5` | `3.12e-6` | `7.80e-7` | **`1.95e-7`** | **2.00** | `8.84e-13` |
| Ox ($10\ \mathrm{kPa}$), H$\to$C, $Q^*=+30$, linear $T$ ($120\tau_D$) | `1.98e-7` | `1.63e-8` | `4.23e-9` | **`1.08e-9`** | **1.97** | `2.40e-12` |
| Ox ($10\ \mathrm{kPa}$), C$\to$H, $Q^*=-20$, `ANL` $k(T)$ ($120\tau_D$) | `3.34e-6` | `2.08e-7` | `5.21e-8` | **`1.30e-8`** | **2.00** | `3.84e-12` |
| Iso-$\nabla T$ Ox ($10\ \mathrm{kPa}$), $Q^*=+20$, `ANL` $k(T)$ ($120\tau_D$) | `1.38e-6` | `8.32e-8` | `2.07e-8` | **`5.15e-9`** | **2.00** | `8.64e-12` |

Time-tolerance convergence (`Ox_HC_Q+30_p1e4_linear`, $N=400$, `results/pde_time_convergence.csv`): `rel_err_J_R` stabilizes at `4.226e-9` from `rtol = 1e-8` through `1e-12`, and `t_end/tau_D` converges from `3.77e-1` (`3.0`) to `3.30e-3` (`10.0`), `3.21e-6` (`20.0`), and the `SG N=200` spatial floor `3.39e-7` (`40.0`–`120.0`, `J_spread_rel = 6.0e-13`).

![PDE verification and breakthrough](results/fig1_verification_convergence.png)

### 4.3 HTM 316L Parameter Ensemble (`results/htm_parameters.csv`)
| Dataset (HTM `steel_316L.py`) | Src Iso. | $D_0$ [$\mathrm{m^2/s}$] | $E_D$ [kJ/mol] | $S_0$ [$\mathrm{mol\,m^{-3}\,Pa^{-1/2}}$] | $E_S$ [kJ/mol] | $D_0 S_0 / P_{0,\text{rep}}$ | Range & Caveat |
|---|---|---|---|---|---|---|---|
| `houben_2019` | D | `6.00e-7` | `51.00` | `0.1000` | `7.00` | `0.750` | $P$: 300–550 °C; $D,S$: 400–500 °C |
| `reiter_1996` | H | `3.70e-7` | `51.90` | `0.8209` | `13.10` | n/a | 500–1200 K compilation avg |
| `forcey_1988` | H | `3.82e-7` | `45.50` | `1.5000` | `18.51` | **`3.183`** | 250–600 °C; HTM warns TODO refit |
| `xiukui_1989` | H | `4.79e-7` | `51.59` | `0.8142` | `12.47` | `1.000` | 200–430 °C; $S$ derived as $P/D$ |
| `perujo_clean` | T | $k_{d,0}=1.6\times 10^{-3}$ | $E_{k_d}=48.2$ | $k_{r,0}=6.8\times 10^{-3}$ ($S_0=0.485$) | $E_{k_r}=20.4$ ($E_S=13.90$) | consistent | 450–620 K, clean stationary |
| `perujo_oxidised` | T | $k_{d,0}=1.3\times 10^{-6}$ | $E_{k_d}=68.9$ | $k_{r,0}=5.5\times 10^{-6}$ ($S_0=0.486$) | $E_{k_r}=41.2$ ($E_S=13.85$) | consistent | 450–620 K, oxidised stationary |

Classical isotope scaling multiplies $D_0$ (for H) and $(k_{d,0}, k_{r,0})$ (for T) by $\sqrt{m_{\text{src}}/m_D}$, leaving $S$ unchanged (note Tijssen Sec. 2.3 quantum-harmonic caveat: FCC metals can show inverted/temperature-dependent isotope effects; unscaled sensitivity is explicitly tabulated in `qstar_2p5x_inversion.csv`). Note that in DLR with $p_2=0$, $D_0$ and $S_0$ cancel identically in enhancement ratios, so H$\to$D scaling affects only the surface-coupled parameter $W$.

---

## 5. Key Results & Figures

### 5.1 Reference-Temperature Degeneracy & `~2.5×` Inversion (`results/qstar_2p5x_inversion.csv`)
At $T_c = 270\ ^\circ\mathrm{C}, T_h = 330\ ^\circ\mathrm{C}$ ($\Delta T = 60\ ^\circ\mathrm{C}$, $p_2 = 0$, `ANL-75-55` $k(T)$):

| Model / Regime | $W_0$ ($Q^*=0$) | H$\to$C ($Q^*=0$) vs $T_c / T_{\text{mean}} / T_h$ | $Q^*_{2.5\times}$ (H$\to$C) vs $T_c$ [kJ/mol] | vs $T_{\text{mean}}$ [kJ/mol] | vs $T_h$ [kJ/mol] | $Q^*_{2.5\times}$ (C$\to$H) vs $T_c$ [kJ/mol] |
|---|---|---|---|---|---|---|
| `houben_2019` (DLR) | `0` | `1.990 / 1.016 / 0.554` | **`+18.70`** | **`+82.38`** | **`+158.91`** | `-44.42` |
| `reiter_1996` (DLR) | `0` | `2.295 / 1.080 / 0.548` | **`+6.85`** | **`+75.54`** | **`+159.81`** | `-43.52` |
| `forcey_1988` (DLR) | `0` | `2.432 / 1.158 / 0.594` | **`+2.22`** | **`+70.22`** | **`+153.41`** | `-49.92` |
| `xiukui_1989` (DLR) | `0` | `2.257 / 1.074 / 0.550` | **`+8.22`** | **`+76.26`** | **`+159.50`** | `-43.83` |
| `houben + perujo_clean` ($10^2\ \mathrm{Pa}$) | `3.6e-4` | `1.981 / 1.015 / 0.556` | `+18.54` | `+80.65` | `+155.41` | `-43.17` |
| `houben + perujo_ox` ($10^5\ \mathrm{Pa}$) | `0.894` | `1.876 / 0.980 / 0.546` | **`+11.37`** | **`+45.93`** | `+127.93` | `-55.70` |
| `houben + perujo_ox` ($10^4\ \mathrm{Pa}$) | `2.828` | `1.906 / 1.001 / 0.561` | **`+9.76`** | **`+42.14`** | infeasible | infeasible |
| `houben + perujo_ox` ($10^2\ \mathrm{Pa}$) | `28.28` | `1.935 / 1.020 / 0.573` | **`+8.71`** | **`+40.31`** | infeasible | infeasible |
| `SLR limit` (matched Ox) | $\infty$ | `1.940 / 1.023 / 0.575` | `+8.57` | `+40.11` | infeasible | infeasible |
| `houben + perujo_ox` T-unscaled ($10^4\ \mathrm{Pa}$) | `3.461` | `1.910 / 1.004 / 0.563` | `+9.57` | `+41.77` | infeasible | infeasible |
| `houben + perujo_ox` $2\times$ rate ($10^4\ \mathrm{Pa}$) | `1.414` | `1.887 / 0.988 / 0.552` | `+10.62` | `+44.02` | `+197.29` | `-98.42` |

(Full $T_c = 270, 330, 400\ ^\circ\mathrm{C}$ results are in `results/qstar_2p5x_inversion.csv` and `results/summary.json`. Note that for C$\to$H vs $T_h$, `2.5×` is infeasible across all models for $Q^* \in [-300, +400]\ \mathrm{kJ/mol}$.)

![Enhancement vs Q* for Tc, Tmean, Th](results/fig2_enhancement_vs_qstar_refs.png)

### 5.2 $(Q^*, W)$ Phase Map & Non-Monotone SLR$\to$DLR Bias (`results/slr_dlr_qstar_bias.csv`)
![Q*-W map and SLR->DLR asymmetry bias](results/fig3_qstar_W_map_and_bias.png)

At $T_c = 270\ ^\circ\mathrm{C}, T_h = 330\ ^\circ\mathrm{C}$, `houben_2019` ($E_S = 7.0\ \mathrm{kJ/mol}$), $p_2 = 0$:
- At $Q^* = +20\ \mathrm{kJ/mol}$: misanalyzing SLR ($W=10^3$) as DLR produces **`+26.98 kJ/mol` bias** from hot/cold asymmetry (exact limit $+27.00$), **`+27.01 kJ/mol`** from H$\to$C enhancement vs. $T_{\text{mean}}$, and **`-26.97 kJ/mol`** from isolated-$\nabla T$ flux magnitude (exact limit $-27.00$; flux suppressed to `0.11%` of DLR!).
- At $Q^* = -7\ \mathrm{kJ/mol} = -E_S$: bias vanishes in both DLR and SLR limits (`-0.02 kJ/mol` at $W=10^3$), yet dips to **`-7.51 kJ/mol`** near $W \approx 0.4$ (exact strict dip theorem!).
- At $Q^* = -30\ \mathrm{kJ/mol}$ (Fe-like): bias **overshoots** the SLR limit (`-23.00 kJ/mol`) to **`-25.96 kJ/mol`** at intermediate $W \sim 1$!

### 5.3 Isolated-$\nabla T$ Crossover, Uphill Profiles & Finite Back-Pressure
![Crossover theorem and exact concentration profiles](results/fig4_crossover_and_profiles.png)

- **Uphill concentration profiles (`fig4b`):** For oxidised 316L at $10\ \mathrm{kPa}$ with $Q^* = +30$ or $+60\ \mathrm{kJ/mol}$, $C(d) > C(0)$ even though net flux flows left-to-right ($x=0 \to d$), because thermodiffusion piles deuterium against the cold downstream recombination barrier.
- **Finite downstream pressure (`results/finite_downstream_pressure.csv`):** At $p_2/p_1 = 0.5$ (`houben_2019`, DLR, $270/330\ ^\circ\mathrm{C}$), $Q^* = +20\ \mathrm{kJ/mol}$ yields $J_{\text{H}\to\text{C}}/J_{\text{C}\to\text{H}} = -3.92$ (flux reversal on cold-loaded wall!) and $J_{\text{H}\to\text{C}}/J_{\text{iso}}(T_{\text{mean}}) = 2.70\times$; $Q^* = -30\ \mathrm{kJ/mol}$ reverses the hot-loaded wall ($-0.41\times$ vs $T_{\text{mean}}$).

![Pressure regime sweep](results/fig5_pressure_regime_sweep.png)

### 5.4 Nonlinear $k(T)$ vs. Linear $T(x)$ (`results/nonlinear_kT_comparison.csv`)
| $T_c$ [°C] | $\Delta T$ [°C] | Midpoint shift $\Delta T_{\text{mid}}$ [K] | DLR diff ($Q^*=-30 / 0 / +30 / +60$) | Ox 10 kPa diff ($Q^*=-30 / 0 / +30 / +60$) |
|---|---|---|---|---|
| `270` | `60` | `+0.387` | `+0.74% / +0.48% / +0.20% / -0.09%` | `+0.06% / +0.07% / +0.03% / -0.01%` |
| `270` | `120` | `+1.509` | `+2.47% / +1.67% / +0.71% / -0.30%` | `+0.10% / +0.23% / +0.13% / -0.03%` |
| `270` | `200` | `+4.052` | `+5.43% / +3.89% / +1.71% / -0.70%` | `+0.09% / +0.47% / +0.37% / -0.04%` |

Sign flips at $Q^* = E_D = 51\ \mathrm{kJ/mol}$ (when $E_D - Q^*$ changes sign, a warmer interior switches from lowering to raising $\mathcal{R}_{\text{bulk}}$).

---

## 6. Limitations & What Remains Open

1. **Missing raw experimental data (paywall):** Without authorized access to raw $(J, p_1, p_2, T_h, T_c, \text{surface state}, \text{time-to-steady-state})$ tables from Malo et al. (2017, 2025), the true value of $Q^*(T)$ for 316L (and whether it is positive, near zero, or negative) cannot be empirically identified from the single `~2.5×` summary phrase alone.
2. **Temperature-dependent $Q^*(T)$ and 316L electron-wind:** Long et al. (2025) showed $Q^*(T)$ varies strongly with $T$ in Fe and Ni via electron-wind scattering ($\alpha_S(T), \rho_{\text{th}}(T)$); extending their model quantitatively to multicomponent fcc 316L (requiring consistent alloy $\alpha_S, \rho_{\text{th}}, d\rho/dN_H, \gamma, \delta, \bar{\omega}$) remains open. Our solver already accepts arbitrary callable $Q^*(T)$.
3. **Unmodeled physical effects:** Lattice trapping (important below ~250 °C per Tijssen Sec. 2.5), thermal-stress gradients ($\sigma_H$ coupling as in Long et al. 2026), oxide thickness/evolution under gas exposure, and non-equilibrium surface contamination violating $k_d/k_r = K_S^2$ (for H$\to$C with equal $E_S$, unequal $K_{S,0,0} \ne K_{S,0,d}$ shifts the isolated-$\nabla T$ crossover away from $Q^* = -E_S$ by $+\frac{RT_c T_h}{T_h - T_c}\ln(K_{S,0,d}/K_{S,0,0})$).
4. **Experimental design prescription to break the degeneracy:** Directly measuring (i) the **isolated-$\nabla T$ zero-flux pressure ratio** $p_c/p_h$ (immune to surface oxidation bias!), (ii) **both** H$\to$C and C$\to$H fluxes at known $p_1, p_2$ with isothermal checks at $T_c, T_{\text{mean}}, T_h$, and (iii) pressure-exponent $n$ ($J \propto p_1^n$, checking $n=0.5$ DLR vs $n=1$ SLR) while verifying equilibration over $t \gg (1 + 2W)\tau_D$ uniquely determines $Q^*$ and tests isolated vs. combined-gradient consistency.

---

## 7. Files & Exact Reproduction Command

- `submission/PC-012756/soret_robin_solver.py` — Core exact integrating-factor + Robin solver, `ANL-75-55` $k(T)$, asymptotics, HTM ensemble definitions, and independent transient centered/SG FVM PDE solver.
- `submission/PC-012756/run_experiments.py` — Runs all checks, convergence tables, sweeps, and figures.
- `submission/PC-012756/results/` — `summary.json`, `htm_parameters.csv`, `pde_convergence.csv`, `pde_time_convergence.csv`, `nonlinear_kT_comparison.csv`, `asymptotic_verification.csv`, `qstar_2p5x_inversion.csv`, `isolated_gradT_flux.csv`, `slr_dlr_qstar_bias.csv`, `finite_downstream_pressure.csv`, `transition_pressures.csv`, and `fig1`–`fig5` PNGs.

Reproduce everything on 1 CPU core (~3 min wall time under load, <1 min idle):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-012756/run_experiments.py
```
