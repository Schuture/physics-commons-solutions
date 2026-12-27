# PC-000332: Quantitative Radiative Mechanism of Single-Bubble Sonoluminescence Across Water and Nonaqueous Regimes

## 1. Executive Summary & Core Findings

We resolve the quantitative radiative mechanism of single-bubble sonoluminescence (SBSL) across both aqueous noble-gas bubbles (Ar, Xe, He in water) and nonaqueous line-plus-continuum regimes (Ar, Xe in 85% $\text{H}_2\text{SO}_4$) using a unified, parameter-free 1D spherical hydrodynamics + trapped-vapor/finite-rate-dissociation + dense-plasma multi-species Saha + exact $\mu$-quadrature spherical ray-traced 4-channel radiative transfer solver (`sbsl_model.py`, `run_all.py`; 50 full acoustic-cycle simulations + 30 dense-plasma LTE/non-LTE spectral scans, total runtime **149.5 s** on 3 CPU cores).

Our exact emergent path-weighted 4-channel decomposition separates **(1) electron–ion free–free bremsstrahlung (`e-i ff`)**, **(2) electron–neutral free–free bremsstrahlung (`e-n ff`)**, **(3) electron–ion free–bound radiative recombination (`fb`)**, and **(4) Stark/van-der-Waals-broadened bound–bound atomic/ionic lines (`bb`) with Hummer–Mihalas / Inglis–Teller level dissolution**, summing identically to the emergent ray-traced luminosity ($\sum_{c=1}^4 L_\lambda^{(c)} \equiv L_\lambda^{\text{tot}}$ to $\le 5.86\times 10^{-16}$ at all optical depths). Four concrete quantitative conclusions follow:

1. **Resolution of the Brenner–Hilgenfeldt–Lohse (RMP 2002 §V.F) "Cancellation of Errors" Budget in Water:**
   On the standard Ar-in-water benchmark ($R_0 = 4.5\,\mu\text{m}$, $P_a = 1.35\,\text{atm}$, $f = 26.5\,\text{kHz}$, $T_0 = 293.15\,\text{K}$):
   - The pure-Ar uniform ideal-Saha baseline (`A0`, Hilgenfeldt–Grossmann–Lohse limit) reaches $T_{\max} = 19{,}593\,\text{K}$, $n_e = 2.14\times 10^{20}\,\text{cm}^{-3}$, $\tau_{400} = 0.447$, $N_\gamma = 4.13\times 10^6$ photons/flash, $\text{FWHM} = 293\,\text{ps}$ ($\text{Red}/\text{UV} = 1.07$), dominated by `fb` recombination ($77\%$). Adding homobaric conductive core–shell stratification (`A1`) raises $T_{\text{core}} = 21{,}940\,\text{K}$ and boosts yield $1.75\times$ to $7.25\times 10^6$.
   - Including trapped $\text{H}_2\text{O}$ vapor ($x_{\text{H}_2\text{O}} = 18.3\%$) without dissociation (`A3`) lowers $T_{\text{mean}}$ to $11{,}269\,\text{K}$ ($T_{\text{core}} = 12{,}992\,\text{K}$) and cuts yield **$296\times$** to $2.45\times 10^4$. Adding **finite-rate Arrhenius $\text{H}_2\text{O} \to \text{H} + \text{OH}$ dissociation** (`A4`, kinetic dissociation degree $\alpha_d = 0.20$) cuts $T_{\text{mean}}$ to $10{,}112\,\text{K}$ ($T_{\text{core}} = 11{,}688\,\text{K}$) and yield another **$5.0\times$** to $4.90\times 10^3$ (total **$1{,}478\times$** [$\approx 1{,}480\times$] drop relative to `A1`, or **$843\times$** relative to `A0`), while shortening the pulse to $\text{FWHM} = 109\,\text{ps}$ ($\text{Red}/\text{UV} = 1.11$).
   - **Critical kinetic vs. equilibrium finding (`A8` vs `A5`):** Instantaneous *equilibrium* dissociation ($\alpha_d = 0.80$) over-cools the bubble to $T_{\text{mean}} = 7{,}492\,\text{K}$ and crushes yield by **$57.4\times$** ($\approx 57\times$, to $1.21\times 10^2$) because the $\sim 105\,\text{ps}$ collapse peak is much shorter than the chemical dissociation timescale at $10^4\,\text{K}$.
   - **IPL cannot cancel warm-water vapor cooling alone:** Turning on dense-plasma ionization-potential lowering (IPL) at $293\,\text{K}$ ($x_{\text{H}_2\text{O}} = 18.4\%$) yields only a **$1.42\times$** boost for Stewart–Pyatt (`A5`, $\Delta I_1 = 0.70\,\text{eV}$, $N_\gamma = 6.97\times 10^3$), **$1.76\times$** for Ecker–Kröll (`A6`, $\Delta I_1 = 1.22\,\text{eV}$, $8.64\times 10^3$), and **$2.00\times$** for Stewart–Pyatt + Clausius–Mossotti neutral polarization (`A7`, $\Delta I_1 = 1.30\,\text{eV}$, $9.78\times 10^3$) — three orders of magnitude smaller than the $843\text{–}1{,}478\times$ vapor-cooling drop.
   - **Quantitative reconciliation via low core vapor (`A9`):** Reducing vapor pressure from $2338\,\text{Pa}$ ($293.15\,\text{K}$) to $872\,\text{Pa}$ ($278.15\,\text{K}$, matching the cold-water regime of Vazquez & Putterman 2000 cited in BHL RMP 2002) drops $x_{\text{H}_2\text{O}}$ from $18.4\%$ to $5.1\%$, raising $T_{\text{core}}$ to $16{,}212\,\text{K}$, $n_e$ to $1.33\times 10^{20}\,\text{cm}^{-3}$, $\Delta I_{\text{SP}} = 1.53\,\text{eV}$, $\tau_{400} = 0.191$, and boosting yield **$74\times$** to **$N_\gamma = 5.17\times 10^5$ photons/flash** with **$\text{FWHM} = 182\,\text{ps}$** and **$\text{Red}/\text{UV} = 0.96$** — directly matching published water SBSL yields ($10^5\text{–}10^6$), near-wavelength-independent pulse widths ($\sim 100\text{–}300\,\text{ps}$), and proving that reduced core vapor content ($x_{\text{H}_2\text{O}} \lesssim 5\text{–}8\%$, via cold water or diffusive vapor segregation toward the cool wall) + finite-rate dissociation + radial core heating + IPL are jointly required.

2. **Exact 4-Channel Radiative Dominance Map in Water (Ar, Xe, He across $P_a = 1.25\text{–}1.45\,\text{atm}$):**
   - **He ($I_1 = 24.59\,\text{eV}$):** Strictly optically thin ($\tau_{400} \le 0.015$) and overwhelmingly **`e-n` free–free dominated ($85\text{–}90\%$)** across all drives and temperatures (`fb` $9\text{–}12\%$, `e-i ff` $1\text{–}3\%$), producing ultra-short flashes ($\text{FWHM} = 79\text{–}101\,\text{ps}$, $\text{Red}/\text{UV} = 1.06\text{–}1.07$).
   - **Ar ($I_1 = 15.76\,\text{eV}$):** Straddles the **`e-n` $\leftrightarrow$ `fb` crossover**: in vapor-rich warm-water collapses ($T_{\text{core}} = 10.6\text{–}12.4\,\text{kK}$, $\tau_{400} = 0.001\text{–}0.016$), **`e-n` free–free leads ($56\text{–}73\%$)** over `fb` ($25\text{–}41\%$) with `e-i ff` $2\text{–}3\%$ and $\text{FWHM} = 68\text{–}229\,\text{ps}$ ($\text{Red}/\text{UV} = 1.05\text{–}1.09$); in bright cold-water Ar ($T_{\text{core}} = 16.2\,\text{kK}$, $\tau_{400} = 0.191$), **`e-i` free–bound recombination takes over ($66\%$)** vs. `e-n` ($26\%$) and `e-i ff` ($8\%$).
   - **Xe ($I_1 = 12.13\,\text{eV}$):** Lowest ionization potential makes **`e-i` free–bound recombination dominant ($50\text{–}70\%$)** across the bright operating range ($P_a = 1.25\text{–}1.35\,\text{atm}$ and cold water), reaching $N_\gamma = 2.58\times 10^6$, $\tau_{400} = 0.662$, $\text{FWHM} = 299\,\text{ps}$ in cold water with incipient blackbody red-broadening ($\text{Red}/\text{UV} = 1.23$, matching the optical-depth transition noted in BHL RMP 2002 p. 45–46), before flipping to `e-n` dominated ($72\%$) in the strongly vapor-quenched warm-water turnover at $P_a = 1.40\,\text{atm}$ ($x_{\text{H}_2\text{O}} = 41.3\%$, $T_{\text{core}} = 8{,}106\,\text{K}$, $N_\gamma = 741$).
   - **Absence of lines in water (`f_bb < 1%`):** Collapse neutral densities $n_{\text{tot}} \sim 1.2\times 10^{22}\,\text{cm}^{-3}$ and $n_e \sim 10^{19}\text{–}10^{20}\,\text{cm}^{-3}$ trigger both Hummer–Mihalas orbital-overlap dissolution ($w_{\text{neut}} \ll 1$) and $>10\text{–}100\,\text{nm}$ van der Waals + Stark broadening, extinguishing discrete lines into the continuum.

3. **Line-to-Continuum Crossover in 85% $\text{H}_2\text{SO}_4$ (Flannigan & Suslick PRL 2005):**
   With $230\times$ lower vapor pressure ($p_v = 10\,\text{Pa} \implies x_{\text{vap}} = 0.001$) and $19\times$ higher viscosity ($\mu_L = 19\,\text{cP}$, $R_0 = 14\,\mu\text{m}$, $f = 28\,\text{kHz}$), the same parameter-free solver reproduces the nanosecond flash duration ($\text{FWHM} = 2.26\text{–}2.88\,\text{ns}$ for unclipped bright Ar runs at $1.45\text{–}2.50\,\text{bar}$; $\ge 3.5\,\text{ns}$ where weak/broadened collapses exceed the $3.5\,\text{ns}$ flash window), $1000\times$ higher brightness ($N_\gamma \sim 10^8\text{–}10^9$), dense plasma ($n_e = 2.3\times 10^{20}\text{–}1.9\times 10^{21}\,\text{cm}^{-3}$ at $P_a = 1.8\text{–}2.5\,\text{bar}$), and the exact drive-dependent **line-to-continuum transition**:
   - **Weak drive ($P_a = 1.25\text{–}1.45\,\text{bar}$, $T_{\text{core}} = 5.0\text{–}10.8\,\text{kK}$, $n_e \le 2.0\times 10^{18}\,\text{cm}^{-3}$, $\tau_{400} \le 0.001$):** Bound–bound Ar I NIR lines (696–842 nm) supply **$11\text{–}26\%$** of total flash energy with peak line-to-continuum contrast **$\text{LCR}_{\text{Ar I}} = 22\text{–}88$**.
   - **Crossover ($P_a = 1.60\,\text{bar}$, $T_{\text{core}} = 15.0\,\text{kK}$, $n_e = 4.0\times 10^{19}\,\text{cm}^{-3}$, $\tau_{400} = 0.106$):** $\text{LCR}_{\text{Ar I}}$ drops to **$0.84$** (`f_bb = 4%`) as continuum (`fb` $77\%$, `e-n` $12\%$, `e-i ff` $7\%$) and Stark broadening overtake the lines.
   - **Strong drive ($P_a = 1.80\text{–}2.50\,\text{bar}$, $T_{\text{core}} = 18.9\text{–}26.1\,\text{kK}$, $n_e = 2.3\times 10^{20}\text{–}1.9\times 10^{21}\,\text{cm}^{-3}$):** Optical depth crosses into the **blackbody-capped regime** ($\tau_{400} = 1.03 \to 9.85$), Ar I lines dissolve into the continuum ($\text{LCR}_{\text{Ar I}} = 0.07 \to 0.03$, `f_bb` $\le 2\% \to 0.4\%$), and **`e-i` free–free rises from $13\%$ to $38\%$** alongside `fb` ($74\% \to 46\%$).

4. **Sharp Quantitative LTE Core–Shell vs. Non-LTE Bound for Ar II ($37.1\,\text{eV}$) Lines:**
   - Note that `LCR_ArII_vis` in `results_summary.json` measures the total $[430, 495]\,\text{nm}$ bound–bound contrast (which includes the neutral `Ar I 430.010 nm` edge line and `415–430 nm` Stark wings), making it a **conservative upper bound** on pure ionic (`stage == 1`) Ar II emission. Across all 1D homobaric conductive LTE $\text{H}_2\text{SO}_4$ runs ($P_a = 1.25\text{–}2.50\,\text{bar}$) — **even with imposed $2\times\text{–}3\times$ converging-shock LTE hot cores ($T_{\text{core}} = 29.6\text{–}44.8\,\text{kK}$)** — the total $[430, 495]\,\text{nm}$ contrast never exceeds **$\text{LCR}_{\text{430–495}} \le 0.034$**, and the pure ionic `stage == 1` Ar II contrast is even smaller (**$\le 3.6\times 10^{-3}$**: $9.6\times 10^{-5}$ at $1.60\,\text{bar}$, $3.6\times 10^{-3}$ at $1.45\,\text{bar}+3\times\text{core}$, $3.3\times 10^{-4}$ at $2.20\,\text{bar}+2\times\text{core}$), because raising $T_{\text{core}}$ in dense LTE simultaneously drives $n_e$ to $4.7\times 10^{20}\text{–}3.6\times 10^{21}\,\text{cm}^{-3}$ and $\tau_{460} \to 9.8$, causing both massive Stark broadening ($33\text{–}60\,\text{nm}$) and Kirchhoff blackbody saturation (which forces lines to vanish).
   - Even at reduced density $n_{\text{Ar}} = 10^{20}\,\text{cm}^{-3}$ ($\tau_{460} \ll 1$), pure LTE at $T = 15{,}000\,\text{K}$ gives $n(\text{Ar II }4p')/n_{\text{Ar}} = 6.46\times 10^{-9}$, total $[430,495]\,\text{nm}$ contrast $0.031$, and pure ionic Ar II contrast **$6.9\times 10^{-3}$** (at $12\,\text{kK}$, pure Ar II is $4.1\times 10^{-3}$ while the $0.063$ total value reflects the neutral `430.010 nm` edge line), requiring $T \ge 32{,}000\text{–}40{,}000\,\text{K}$ for pure Ar II to reach $0.217\text{–}0.369$ (where Ar II Stark widths already reach $45\text{–}60\,\text{nm}$, incompatible with the narrow features in Flannigan & Suslick PRL 2005 Fig. 1b).
   - Conversely, decoupling only the electron excitation temperature $T_e$ from the $15{,}000\,\text{K}$ gas background ($n_e = 5.87\times 10^{18}\,\text{cm}^{-3}$, narrow $\text{FWHM}_{\text{Ar II}} = 2.47\,\text{nm}$) lifts total $[430,495]\,\text{nm}$ contrast from **$0.031$ ($15\,\text{kK}$) to $0.235$ ($18\,\text{kK}$) and $1.63$ ($22\,\text{kK}$)**, and lifts pure ionic `stage == 1` Ar II contrast from **$6.9\times 10^{-3}$ ($15\,\text{kK}$) to $0.084$ ($18\,\text{kK}$), $0.824$ ($22\,\text{kK}$), and $3.99$ ($26\,\text{kK}$)** (with exact ray-tracing agreeing to $<0.2\%$ on optically thin Ar II $\tau \le 0.0056$, while optically thick Ar I self-absorbs moderately at $26\,\text{kK}$ from $914$ thin to $596$ ray-traced) — quantitatively setting the non-LTE electron-impact excitation threshold at **$T_e \ge 20\text{–}22\,\text{kK}$** ($\Delta T_e \ge +5\text{–}7\,\text{kK}$ in a $n_e \lesssim 10^{19}\,\text{cm}^{-3}$ emitting zone) proposed qualitatively by Flannigan & Suslick (PRL 2005).

---

## 2. Governing Equations & Physical Architecture

### 2.1 Coupled 1D Spherical Hydrodynamics, Vapor Transport & Finite-Rate Dissociation
Bubble radius $R(t)$, wall velocity $\dot{R}(t)$, bulk interior temperature $T(t)$, trapped vapor count $N_w(t)$, and kinetic $\text{H}_2\text{O}$ dissociation degree $\alpha_d(t)$ are evolved by the compressible Keller–Miksis equation (BHL RMP 2002 Eq. 20) coupled to excluded-volume van der Waals EOS ($p_g = N_{\text{eff}} k_B T / (V - B_{\text{vdW}})$ with $B_{\text{vdW}} = (N_g b_g + N_w b_w)/N_A$, accounting for exact particle multiplication from dissociation and ionization), diffusive thermal/mass boundary layers (diffusive penetration lengths $\ell_{\text{th}} = \min(R/\pi, \sqrt{D_{\text{th}} R/|\dot{R}|})$ and $\ell_{\text{diff}} = \min(R/\pi, \sqrt{D_{\text{diff}} R/|\dot{R}|})$ with Chapman–Enskog density-scaled binary diffusivity $D_{\text{diff}} = D_{w0}(n_0/n_{\text{tot}})(T/T_0)^{0.75}$), radiative cooling loss $-P_{\text{rad}}(t)$, and exact thermodynamic derivatives $C_V = (\partial U/\partial T)_V$, $(\partial U/\partial V)_T$ including translational, rotational, quantum harmonic vibrational ($\Theta_v(\text{H}_2\text{O}) = 2295, 5262, 5404\,\text{K}$; $\Theta_v(\text{OH}) = 5370\,\text{K}$), chemical dissociation ($D_1 = 5.10\,\text{eV}$ for $\text{H}_2\text{O} \to \text{H}+\text{OH}$, $D_2 = 4.39\,\text{eV}$ for $\text{OH} \to \text{H}+\text{O}$), and IPL-shifted ionization enthalpies.

Finite-rate $\text{H}_2\text{O} + M \rightleftharpoons \text{H} + \text{OH} + M$ dissociation uses the classical Arrhenius rate $k_f(T) = (5.8\times 10^{-14}/T)\exp(-52900/T)\,\text{m}^3/\text{s}$ relaxing toward the exact two-step law-of-mass-action equilibrium $\alpha_{1,\text{eq}}(T, n_w)$ (`dissoc_mode = 'finite_rate'`), bracketed against `'none'` and instantaneous `'equilibrium'`.

### 2.2 Dense-Plasma Multi-Species Saha Equilibrium & 4 IPL Models
At every shell $(T, n_g, n_w)$, coupled charge neutrality $n_e = n_{g,1} + 2 n_{g,2} + \sum_{s\in\{\text{H}_2\text{O,OH,H,O}\}} n_{s,1}$ is solved self-consistently with four ionization-potential-lowering prescriptions:
1. **Ideal (`ideal`):** $\Delta I_z = 0$.
2. **Stewart–Pyatt (`SP`, textbook plasma interpolation):** $\Delta I_z^{\text{SP}} = \frac{k_B T}{2(z^*+1)}\left\{[(a_z/\lambda_D)^3 + 1]^{2/3} - 1\right\}$, with ion-sphere radius $a_z = (3z/(4\pi n_e))^{1/3}$, Debye length $\lambda_D = [\varepsilon_0 k_B T / (e^2 n_e(1+z^*))]^{1/2}$, and $z^* = (\sum Z_i^2 n_i)/n_e$, interpolating smoothly between Debye–Hückel ($a_z \ll \lambda_D$) and ion-sphere $\frac{3}{2} z e^2/(4\pi\varepsilon_0 a_z)$ ($a_z \gg \lambda_D$).
3. **Ecker–Kröll (`EK`):** $\Delta I_z^{\text{EK}} = z e^2 / (4\pi\varepsilon_0 \min(\lambda_D, r_{\text{EK}}))$, $r_{\text{EK}} = [3/(4\pi(n_e+n_i))]^{1/3}$.
4. **Stewart–Pyatt + Dense-Neutral Polarization (`SP+pol`):** Adds parameter-free Clausius–Mossotti Born solvation shift $\Delta I_{\text{pol}} = \frac{e^2}{8\pi\varepsilon_0 r_{\text{WS}}}(1 - \varepsilon_r^{-1})$ using dipole polarizabilities $\alpha_{\text{Ar}} = 1.641\,\text{\AA}^3$, $\alpha_{\text{Xe}} = 4.044\,\text{\AA}^3$, $\alpha_{\text{He}} = 0.205\,\text{\AA}^3$, $\alpha_{\text{H}_2\text{O}} = 1.45\,\text{\AA}^3$.

### 2.3 Mass- & Energy-Conserving Radial Core–Shell Profile & Exact 4-Channel Ray-Traced Radiative Transfer
At each collapse timestep, a homobaric conductive core–shell profile $T(r) = T_0 + \Delta T[1 - (r/R)^{p_{\text{bl}}}]$ (with optional converging-shock Gaussian core boost inside $r < r_{\text{core}}$) is constructed on $N_r$ shells, solving $p(r) = \text{const}$ and $\Delta T$ to conserve exact particle count $N_g, N_w$ and total internal energy $U(T_{\text{mean}}, V, N_g, N_w)$ to $<5\times 10^{-4}$.

In each shell, stimulated-emission-corrected opacities $\kappa_\lambda' = \kappa_\lambda(1 - e^{-hc/(\lambda k_B T)})$ are evaluated for all 4 channels:
- **`e-i` free–free:** Exact Kramers + Karzas–Latter Gaunt factor $g_{\text{ff}}(\lambda, T)$.
- **`e-n` free–free:** Exact 14-node Gauss–Laguerre Dalgarno–Lane / Kas'yanov–Starostin Maxwellian integral over energy-dependent momentum-transfer cross sections $\sigma_{\text{mt}}(E)$ capturing the Ar/Xe Ramsauer–Townsend minima and high-energy peaks.
- **`e-i` free–bound:** Biberman–Norman non-hydrogenic recombination ($\xi_{\text{Ar}} = 1.80, \xi_{\text{Xe}} = 2.15, \xi_{\text{He}} = 1.00$) with IPL-shifted continuum edge $E_{2,\text{eff}} = \max(0, I_1 - \Delta I_1 - E_{\text{ex1}})$.
- **`bb` bound–bound lines:** Principal NIST Ar I (`4p-4s` 696–842 nm, `5p-4s` 415–430 nm), Ar II (`4p/4p'-4s` 434–488 nm, 35.0–37.1 eV), Xe I/II, and He I transitions with electron Stark + neutral van der Waals + Doppler Lorentzian profiles and Hummer–Mihalas microfield + hard-sphere orbital-overlap survival probability $w_k = w_k^{\text{ch}} w_k^{\text{neut}}$.

Emergent spectral luminosity $L_\lambda = 4\pi^2 R^2 \int_0^1 2\mu\, I_\lambda^{\text{out}}(R\sqrt{1-\mu^2})\,d\mu$ is integrated via $N_b$-point Gauss–Legendre quadrature in $\mu = \cos\theta \in [0, 1]$ with exact piecewise-constant formal integration along every chord and exact path-weighted emergent channel attribution $I_\lambda^{(c)} = \int (\kappa_\lambda^{\prime(c)}/\kappa_\lambda^{\prime\text{tot}}) B_\lambda e^{-\tau_{\text{tot}}} d\tau_{\text{tot}}$.

---

## 3. Exact Analytical Limiting Cases & 4-Axis Convergence Verification (WP1)

### 3.1 Analytical Limiting-Case Verification Table
All assertions pass automatically inside `run_all.py`:

| Limiting Case / Identity | Analytic Reference | Numerical Result | Max Relative Error |
|---|---|---|---|
| Kramers `e-i` prefactor $C_\nu$ (SI) | $3.692\times 10^{-2}\,\text{m}^5$ ($3.692\times 10^8\,\text{cm}^5$) | $3.692349\times 10^{-2}\,\text{m}^5$ | $9.46\times 10^{-5}$ |
| Stewart–Pyatt $\to$ Debye–Hückel ($n_e = 10^{16}\,\text{m}^{-3}$) | $e^2/(4\pi\varepsilon_0\lambda_D)$ | exact SP evaluation | $1.86\times 10^{-5}$ |
| Ideal Saha ($\Delta I = 0$, Ar at $15\,\text{kK}, 10^{27}\,\text{m}^{-3}$) | exact $2 g_1/g_0 \Lambda_e^{-3} e^{-I_1/k_B T}$ | self-consistent Newton solver | $2.01\times 10^{-13}$ |
| Adiabatic ideal-gas collapse ($P_a = 1.18\,\text{atm}$) | $T_0 (R_0/R_{\min})^2 = 2092.839592\,\text{K}$ | $2092.839599\,\text{K}$ | $3.71\times 10^{-9}$ |
| Ray-trace thin limit ($\tau = 2\times 10^{-9}$) vs BHL Eq. (68) / volume limit | exact Eq. (68) / $\frac{16\pi^2}{3}R^3 \kappa' B_\lambda$ | $N_b = 32$ $\mu$-quadrature | $3.55\times 10^{-16}$ / $7.50\times 10^{-10}$ |
| Ray-trace intermediate ($\tau = 2.0$) vs BHL Eq. (68) | exact Eq. (68) | $N_b = 32$ $\mu$-quadrature | $5.52\times 10^{-16}$ |
| Ray-trace thick blackbody ($\tau = 2\times 10^4$) vs $4\pi^2 R^2 B_\lambda(T)$ | exact Planck blackbody | $N_b = 32$ $\mu$-quadrature | $4.54\times 10^{-16}$ |
| Emergent 4-channel additive identity $\sum_c L_\lambda^{(c)} \equiv L_\lambda^{\text{tot}}$ | exact $= 1$ across $\tau \in [10^{-9}, 10^4]$ | all ray-traced shells | $\le 5.86\times 10^{-16}$ |

### 3.2 Four-Axis Resolution Convergence Table (One Size Beyond Production)
Tested on the full coupled water-Ar benchmark (`A5`: $R_0 = 4.5\,\mu\text{m}, P_a = 1.35\,\text{atm}, f = 26.5\,\text{kHz}$, finite-rate dissociation, SP IPL, radial core–shell; production settings in **bold**):

| Run / Axis Varied | $T_{\text{mean}}$ (K) | $T_{\text{core}}$ (K) | $N_\gamma$ (200–800 nm) | FWHM (ps) | $(f_{\text{ei}}, f_{\text{en}}, f_{\text{fb}}, f_{\text{bb}})$ |
|---|---:|---:|---:|---:|---|
| **Production (`Nr=16, Nb=20, Nlam=180, rtol=1e-8, nt=101`)** | **10,109** | **11,674** | **$6.968\times 10^3$** | **105.0** | **(0.026, 0.606, 0.368, 0.001)** |
| Radial shells `Nr = 8` | 10,109 | 11,210 | $3.962\times 10^3$ | 103.3 | (0.021, 0.647, 0.332, 0.001) |
| Radial shells `Nr = 32` (one size beyond) | 10,109 | 11,868 | $8.695\times 10^3$ | 105.5 | (0.028, 0.588, 0.384, 0.001) |
| Angular rays `Nb = 12` / **`20`** / `32` | 10,109 | 11,674 | $6.945 / \mathbf{6.968} / 6.946\times 10^3$ | 105.0 / **105.0** / 105.0 | invariant ($\le 0.001$) |
| Wavelength bins `Nlam = 100` / **`180`** / `360` | 10,109 | 11,674 | $7.007 / \mathbf{6.968} / 7.000\times 10^3$ | 105.0 / **105.0** / 105.0 | invariant ($\le 0.001$) |
| ODE tolerance `rtol = 1e-7` / **`1e-8`** / `1e-9` | 10,108 / **10,109** / 10,109 | 11,673 / **11,674** / 11,673 | $6.969 / \mathbf{6.968} / 6.968\times 10^3$ | 105.0 / **105.0** / 105.0 | identical |
| Flash time grid `nt = 101` $\to$ `201` | 10,109 $\to$ 10,114 | 11,674 $\to$ 11,676 | $6.968 \to 6.968\times 10^3$ | 105.0 $\to$ 103.8 | identical |

Ray count ($<0.3\%$), wavelength grid ($0.46\%$), ODE tolerance ($<0.02\%$), and time grid ($<1.1\%$ FWHM, $0.00\%$ yield) are fully converged. For uniform radial binning $N_r = 8 \to 16 \to 32$, $T_{\text{core}}$ converges monotonically ($+464\,\text{K} \to +194\,\text{K}$, $1.6\%$ step at $N_r=16\to 32$), FWHM changes by $0.5\%$, and channel fractions shift by $\le 0.018$; because thermal emission is exponentially sensitive to the innermost shell temperature, $N_\gamma$ rises by $25\%$ from $N_r = 16$ to $32$ (well inside the order-of-magnitude factorial swings in §4 and explicitly noted in §6).

---

## 4. Quantitative Results

### 4.1 BHL RMP 2002 §V.F Error-Cancellation Factorial Matrix (WP2)
Standard Ar in water ($R_0 = 4.5\,\mu\text{m}, P_a = 1.35\,\text{atm}, f = 26.5\,\text{kHz}$, plus BHL RMP 2002 Fig. 44 benchmark `B0–B2` at $R_0 = 5.0\,\mu\text{m}, P_a = 1.30\,\text{atm}, f = 20\,\text{kHz}$):

| Case | $x_{\text{H}_2\text{O}}$ | $\alpha_d$ | $T_{\text{mean}}$ (K) | $T_{\text{core}}$ (K) | $\Delta I_1$ (eV) | $n_{e,\text{core}}$ ($\text{cm}^{-3}$) | $N_\gamma$ (200–800 nm) | FWHM (ps) | Red/UV | $\tau_{400}$ | $T_{\text{col}}$ (K) | $(f_{\text{ei}}, f_{\text{en}}, f_{\text{fb}}, f_{\text{bb}})$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `A0` HGL (pure Ar, ideal, unif) | 0.000 | 0.00 | 19,593 | 19,593 | 0.00 | $2.14\times 10^{20}$ | $4.13\times 10^6$ | 293 | 1.07 | 0.447 | 12,200 | (0.09, 0.13, 0.77, 0.01) |
| `A1` pure Ar, ideal, radial | 0.000 | 0.00 | 19,593 | 21,940 | 0.00 | $3.58\times 10^{20}$ | $7.25\times 10^6$ | 336 | 1.11 | 0.803 | 12,600 | (0.10, 0.11, 0.77, 0.01) |
| `A2` pure Ar, SP IPL, radial | 0.000 | 0.00 | 18,702 | 20,714 | 2.51 | $5.42\times 10^{20}$ | $7.75\times 10^6$ | 400 | 1.20 | 0.913 | 8,800 | (0.19, 0.13, 0.68, 0.01) |
| `A3` +$\text{H}_2\text{O}$ vapor (no dissoc) | 0.183 | 0.00 | 11,269 | 12,992 | 0.00 | $2.50\times 10^{19}$ | $2.45\times 10^4$ | 147 | 1.07 | 0.019 | 8,800 | (0.03, 0.48, 0.48, 0.00) |
| `A4` +finite-rate dissoc, ideal | 0.184 | 0.20 | 10,112 | 11,688 | 0.00 | $1.10\times 10^{19}$ | $4.90\times 10^3$ | 109 | 1.11 | 0.006 | 7,800 | (0.02, 0.64, 0.34, 0.00) |
| `A5` +finite-rate dissoc, **SP** | 0.184 | 0.19 | 10,109 | 11,674 | 0.70 | $1.55\times 10^{19}$ | $6.97\times 10^3$ | 105 | 1.07 | 0.010 | 7,200 | (0.03, 0.61, 0.37, 0.00) |
| `A6` +finite-rate dissoc, **EK** | 0.184 | 0.19 | 10,107 | 11,660 | 1.22 | $1.98\times 10^{19}$ | $8.64\times 10^3$ | 101 | 0.99 | 0.012 | 6,800 | (0.03, 0.59, 0.37, 0.00) |
| `A7` +finite-rate dissoc, **SP+pol** | 0.183 | 0.23 | 10,104 | 11,660 | 1.30 | $2.06\times 10^{19}$ | $9.78\times 10^3$ | 107 | 1.02 | 0.013 | 6,600 | (0.03, 0.60, 0.37, 0.00) |
| `A8` +**equilibrium** dissoc, SP | 0.184 | 0.80 | 7,492 | 8,543 | 0.21 | $6.89\times 10^{17}$ | $1.21\times 10^2$ | 138 | 1.10 | 0.000 | 5,600 | (0.00, 0.93, 0.06, 0.00) |
| **`A9` Cold water ($278\,\text{K}$), SP** | **0.051** | **1.00** | **14,241** | **16,212** | **1.53** | **$1.33\times 10^{20}$** | **$5.17\times 10^5$** | **182** | **0.96** | **0.191** | **8,200** | **(0.08, 0.26, 0.66, 0.00)** |
| `B0` Fig. 44 HGL ($5\,\mu\text{m}, 1.3\,\text{atm}, 20\,\text{kHz}$) | 0.000 | 0.00 | 19,955 | 19,955 | 0.00 | $2.33\times 10^{20}$ | $7.33\times 10^6$ | 341 | 1.08 | 0.561 | 12,400 | (0.09, 0.13, 0.77, 0.01) |
| `B1` Fig. 44 +vap+kinDiss, SP | 0.215 | 0.14 | 9,844 | 11,349 | 0.67 | $1.35\times 10^{19}$ | $7.99\times 10^3$ | 111 | 1.07 | 0.009 | 7,000 | (0.02, 0.65, 0.33, 0.00) |
| `B2` Fig. 44 +vap+kinDiss, SP+pol | 0.215 | 0.14 | 9,840 | 11,338 | 1.28 | $1.82\times 10^{19}$ | $1.14\times 10^4$ | 113 | 1.03 | 0.012 | 6,600 | (0.03, 0.64, 0.33, 0.00) |

**Physical Interpretation of the Budget:**
1. **Why IPL alone does not cancel vapor cooling:** At $293\,\text{K}$, trapped vapor ($x_{\text{H}_2\text{O}} = 18.4\%$) reduces $T_{\text{core}}$ by $\sim 10{,}250\,\text{K}$ (`A1` $\to$ `A4`), dropping $N_\gamma$ by a factor of $1{,}478\times$. Because this cooler plasma has lower $n_e$ ($1.5\text{–}2.1\times 10^{19}\,\text{cm}^{-3}$), self-consistent IPL is modest ($\Delta I_1 = 0.70\text{–}1.30\,\text{eV}$), yielding only a $1.42\text{–}2.00\times$ enhancement (`A5–A7`). Note also that IPL slightly *reduces* $T_{\text{color}}$ (`7800 -> 6600 K`) because lowering $I_1$ by $\Delta I_1$ red-shifts the recombination continuum edge $E_2 = I_1 - \Delta I_1 - E_{\text{ex1}}$!
2. **Why finite-rate kinetics and low core vapor are indispensable:** Comparing `A8` vs `A5` shows finite-rate dissociation is worth a **$57.4\times$** yield factor; comparing `A9` ($278\,\text{K}$, $x_{\text{H}_2\text{O}} = 5.1\%$) vs `A5` ($293\,\text{K}$, $x_{\text{H}_2\text{O}} = 18.4\%$) yields a **$74\times$** jump straight into the measured $10^5\text{–}10^6$ water SBSL brightness band with $\text{FWHM} = 182\,\text{ps}$ and $\text{Red}/\text{UV} = 0.96$. This quantitatively explains both the strong cold-water brightening observed by Vazquez & Putterman (2000, cited in BHL RMP 2002 §V.F.5) and why diffusive vapor segregation away from the hot core (Storey & Szeri 1999 / Yasui 2001, cited in BHL RMP 2002 §V.F.3) is physically required in warm water.

### 4.2 Water SBSL Gas & Acoustic Drive Dominance Map (WP3)
All runs at $f = 26.5\,\text{kHz}$, finite-rate dissociation, SP IPL, radial core–shell:

| Case (Gas, $P_a$, $R_0$) | $T_{\text{core}}$ (K) | $x_{\text{H}_2\text{O}}$ | $\Delta I_1$ (eV) | $n_{e,\text{core}}$ ($\text{cm}^{-3}$) | $N_\gamma$ | FWHM (ps) | Red/UV | $\tau_{400}$ | $\lambda_{\text{pk}}$ (nm) | $(f_{\text{ei}}, f_{\text{en}}, f_{\text{fb}}, f_{\text{bb}})$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| Ar, $1.25\,\text{atm}, 4.5\,\mu\text{m}$ | 10,590 | 0.100 | 0.43 | $4.34\times 10^{18}$ | $1.78\times 10^3$ | 229 | 1.07 | 0.001 | 329 | (0.02, 0.59, 0.38, 0.01) |
| Ar, $1.30\,\text{atm}, 4.5\,\mu\text{m}$ | 11,317 | 0.138 | 0.59 | $9.68\times 10^{18}$ | $4.56\times 10^3$ | 153 | 1.07 | 0.005 | 344 | (0.02, 0.59, 0.39, 0.00) |
| Ar, $1.35\,\text{atm}, 4.5\,\mu\text{m}$ | 11,674 | 0.184 | 0.70 | $1.55\times 10^{19}$ | $6.97\times 10^3$ | 105 | 1.07 | 0.010 | 355 | (0.03, 0.61, 0.37, 0.00) |
| Ar, $1.40\,\text{atm}, 4.5\,\mu\text{m}$ | 11,558 | 0.240 | 0.74 | $1.74\times 10^{19}$ | $7.04\times 10^3$ | 83 | 1.07 | 0.012 | 422 | (0.02, 0.65, 0.32, 0.00) |
| Ar, $1.45\,\text{atm}, 4.5\,\mu\text{m}$ | 10,850 | 0.309 | 0.65 | $1.22\times 10^{19}$ | $4.39\times 10^3$ | 82 | 1.09 | 0.009 | 436 | (0.02, 0.73, 0.25, 0.00) |
| Ar, $1.35\,\text{atm}, 3.5\,\mu\text{m}$ | 12,402 | 0.171 | 0.85 | $2.55\times 10^{19}$ | $5.35\times 10^3$ | 68 | 1.05 | 0.016 | 366 | (0.03, 0.56, 0.41, 0.00) |
| Ar, $1.35\,\text{atm}, 5.5\,\mu\text{m}$ | 11,070 | 0.191 | 0.59 | $9.77\times 10^{18}$ | $8.26\times 10^3$ | 152 | 1.07 | 0.006 | 418 | (0.02, 0.65, 0.33, 0.00) |
| Xe, $1.25\,\text{atm}, 4.5\,\mu\text{m}$ | 10,095 | 0.149 | 0.71 | $1.49\times 10^{19}$ | $2.29\times 10^4$ | 241 | 0.98 | 0.021 | 407 | (0.02, 0.32, 0.66, 0.00) |
| Xe, $1.30\,\text{atm}, 4.5\,\mu\text{m}$ | 10,217 | 0.217 | 0.78 | $1.88\times 10^{19}$ | $2.16\times 10^4$ | 157 | 0.98 | 0.029 | 414 | (0.02, 0.36, 0.61, 0.00) |
| Xe, $1.35\,\text{atm}, 4.5\,\mu\text{m}$ | 9,439 | 0.304 | 0.61 | $9.92\times 10^{18}$ | $6.58\times 10^3$ | 133 | 1.02 | 0.014 | 399 | (0.01, 0.49, 0.50, 0.00) |
| Xe, $1.40\,\text{atm}, 4.5\,\mu\text{m}$ (quenched) | 8,106 | 0.413 | 0.35 | $2.30\times 10^{18}$ | $7.41\times 10^2$ | 131 | 1.10 | 0.002 | 518 | (0.00, 0.72, 0.28, 0.00) |
| **Xe, $1.35\,\text{atm}, 4.5\,\mu\text{m}$ ($278\,\text{K}$)** | **14,734** | **0.071** | **2.06** | **$2.88\times 10^{20}$** | **$2.58\times 10^6$** | **299** | **1.23** | **0.662** | **410** | **(0.09, 0.21, 0.70, 0.00)** |
| He, $1.35\,\text{atm}, 4.5\,\mu\text{m}$ | 11,782 | 0.054 | 0.48 | $5.90\times 10^{18}$ | $1.65\times 10^3$ | 97 | 1.06 | 0.003 | 425 | (0.01, 0.90, 0.09, 0.00) |
| He, $1.45\,\text{atm}, 4.5\,\mu\text{m}$ | 13,162 | 0.077 | 0.68 | $1.51\times 10^{19}$ | $6.53\times 10^3$ | 79 | 1.07 | 0.010 | 429 | (0.02, 0.87, 0.11, 0.00) |
| He, $1.45\,\text{atm}, 4.5\,\mu\text{m}$ ($278\,\text{K}$) | 16,596 | 0.026 | 0.82 | $2.71\times 10^{19}$ | $2.31\times 10^4$ | 101 | 1.06 | 0.015 | 362 | (0.03, 0.85, 0.12, 0.00) |

Two notable physical effects emerge directly from the coupled hydro–vapor–radiation system:
- **Vapor-overloading turnover at high $P_a$ in warm water:** Above $P_a \approx 1.35\text{–}1.40\,\text{atm}$ (Ar) or $1.30\,\text{atm}$ (Xe), larger $R_{\max}/R_0$ sucks in more $\text{H}_2\text{O}$ vapor ($x_{\text{H}_2\text{O}} \to 0.31\text{–}0.41$), capping and then reducing $T_{\text{core}}$ and $N_\gamma$ — matching the vapor-quenching ceiling discussed in BHL RMP 2002 §III.A.3 & §V.G.
- **IPL red-shift of the Xe recombination peak:** Without IPL, Xe's bare recombination edge $\lambda_2 = hc/(I_1 - E_{6s}) = 335.8\,\text{nm}$ matches BHL RMP 2002 p. 45; with $\Delta I_{\text{SP}} = 0.7\text{–}2.1\,\text{eV}$ reducing $E_2$, the continuum peak shifts into $399\text{–}414\,\text{nm}$, giving a directly testable spectral diagnostic of dense-plasma IPL in Xe SBSL!

### 4.3 Nonaqueous 85% $\text{H}_2\text{SO}_4$ Line-to-Continuum Crossover & LTE vs. Non-LTE Ar II Bound (WP4)

#### A. Drive-Dependent Line-to-Continuum Transition ($R_0 = 14\,\mu\text{m}, f = 28\,\text{kHz}$, $p_v = 10\,\text{Pa}$, $\mu_L = 19\,\text{cP}$)

| Run | $T_{\text{mean}}$ (K) | $T_{\text{core}}$ (K) | $\Delta I_1$ (eV) | $n_{e,\text{core}}$ ($\text{cm}^{-3}$) | $N_\gamma$ | FWHM (ps) | $\tau_{400}$ | $(f_{\text{ei}}, f_{\text{en}}, f_{\text{fb}}, f_{\text{bb}})$ | $\text{LCR}_{\text{Ar I}}$ (NIR) | $\text{LCR}_{430\text{–}495}^\dagger$ (vis) |
|---|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|
| Ar, $P_a = 1.25\,\text{bar}$ | 4,141 | 4,957 | 0.00 | $2.99\times 10^{13}$ | $2.30\times 10^{-2}$ | $\ge 3{,}500^\ddagger$ | 0.000 | (0.00, 0.83, 0.01, **0.16**) | **22.11** | $9.15\times 10^{-3}$ |
| Ar, $P_a = 1.35\,\text{bar}$ | 6,405 | 7,696 | 0.06 | $3.69\times 10^{16}$ | $5.30\times 10^2$ | $\ge 3{,}500^\ddagger$ | 0.000 | (0.00, 0.49, 0.25, **0.26**) | **87.87** | $1.15\times 10^{-2}$ |
| Ar, $P_a = 1.45\,\text{bar}$ | 9,079 | 10,848 | 0.31 | $2.04\times 10^{18}$ | $2.76\times 10^5$ | 2,883 | 0.001 | (0.02, 0.23, 0.64, **0.11**) | **23.35** | $4.59\times 10^{-3}$ |
| Ar, $P_a = 1.60\,\text{bar}$ | 13,053 | 15,032 | 0.98 | $3.99\times 10^{19}$ | $3.65\times 10^7$ | 2,299 | 0.106 | (0.07, 0.12, 0.77, **0.04**) | **0.84** | $1.33\times 10^{-2}$ |
| Ar, $P_a = 1.80\,\text{bar}$ | 16,895 | 18,874 | 1.85 | $2.31\times 10^{20}$ | $3.77\times 10^8$ | 2,263 | 1.026 | (0.13, 0.10, 0.74, 0.02) | 0.07 | $1.30\times 10^{-2}$ |
| Ar, $P_a = 2.00\,\text{bar}$ | 19,493 | 21,601 | 2.58 | $5.94\times 10^{20}$ | $7.47\times 10^8$ | 2,393 | 2.978 | (0.20, 0.12, 0.67, 0.01) | 0.03 | $7.86\times 10^{-3}$ |
| Ar, $P_a = 2.20\,\text{bar}$ | 21,413 | 23,698 | 3.19 | $1.08\times 10^{21}$ | $9.76\times 10^8$ | 2,497 | 5.610 | (0.27, 0.13, 0.59, 0.01) | 0.03 | $4.98\times 10^{-3}$ |
| Ar, $P_a = 2.50\,\text{bar}$ | 23,565 | 26,129 | 3.88 | $1.90\times 10^{21}$ | $1.17\times 10^9$ | 2,546 | 9.845 | (0.38, 0.15, 0.46, 0.00) | 0.03 | $3.54\times 10^{-3}$ |
| Ar, $1.45\,\text{bar}$ + $2\times$ LTE core | 9,079 | 20,488 | 1.59 | $1.60\times 10^{20}$ | $6.06\times 10^6$ | 3,400 | 0.111 | (0.11, 0.07, 0.76, 0.06) | 1.71 | $3.03\times 10^{-2}$ |
| Ar, $1.45\,\text{bar}$ + $3\times$ LTE core | 9,079 | 29,593 | 2.28 | $4.71\times 10^{20}$ | $3.98\times 10^7$ | $\ge 3{,}500^\ddagger$ | 0.361 | (0.22, 0.04, 0.69, 0.05) | 0.27 | $3.40\times 10^{-2}$ |
| Ar, $2.20\,\text{bar}$ + $2\times$ LTE core | 21,413 | 44,786 | 4.71 | $3.64\times 10^{21}$ | $9.89\times 10^8$ | 2,684 | 9.808 | (0.33, 0.13, 0.53, 0.01) | 0.03 | $5.13\times 10^{-3}$ |
| Xe, $P_a = 1.70\,\text{bar}$ | 14,392 | 15,979 | 1.87 | $2.27\times 10^{20}$ | $6.86\times 10^8$ | $\ge 3{,}500^\ddagger$ | 1.409 | (0.13, 0.10, 0.76, 0.02) | 0.02 | $1.52\times 10^{-2}$ |

*($^\dagger$In `results_summary.json`, `LCR_ArII_vis` is the total $[430, 495]\,\text{nm}$ bound–bound contrast including neutral `Ar I 430.010 nm` and `415–430 nm` Stark wings—a conservative upper bound on pure ionic `stage == 1` Ar II, which is $\le 3.6\times 10^{-3}$ across all hydro LTE runs: $9.6\times 10^{-5}$ at $1.60\,\text{bar}$, $3.6\times 10^{-3}$ at $1.45\,\text{bar}+3\times\text{core}$, $3.3\times 10^{-4}$ at $2.20\,\text{bar}+2\times\text{core}$. $^\ddagger$These 4 weaker/wider collapses exceed the $3.5\,\text{ns}$ flash window [wider $16\,\text{ns}$ check gives $7.1 / 4.2 / 5.6\,\text{ns}$ for Ar $1.25 / 1.35$ and Xe $1.70\,\text{bar}$]; all bright Ar $1.45\text{–}2.50\,\text{bar}$ crossover and continuum runs are unclipped at $2.26\text{–}2.88\,\text{ns}$.)*

#### B. Exact LTE vs. Non-LTE Excitation Bound for Ar II (37.1 eV) at $n_{\text{Ar}} = 10^{20}\,\text{cm}^{-3}$ ($R = 2\,\mu\text{m}$)

| Regime | $T_{\text{gas}}$ (K) | $T_e$ (K) | $n_e$ ($\text{cm}^{-3}$) | $\tau_{460}$ | $\text{FWHM}_{\text{Ar I}}$ (nm) | $\text{FWHM}_{\text{Ar II}}$ (nm) | $n(\text{Ar II }4p')/n_{\text{Ar}}$ | $\text{LCR}_{\text{Ar I}}$ | $\text{LCR}_{430\text{–}495}$ (Pure Ar II) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| LTE | 12,000 | 12,000 | $1.04\times 10^{18}$ | 0.000 | 1.70 | 0.46 | $1.93\times 10^{-11}$ | $125$ | $0.063$ ($4.1\times 10^{-3}$) |
| LTE | 15,000 | 15,000 | $5.87\times 10^{18}$ | 0.002 | 9.64 | 2.47 | $6.46\times 10^{-9}$ | $12.6$ | **$0.031$ ($6.9\times 10^{-3}$)** |
| LTE | 22,000 | 22,000 | $4.52\times 10^{19}$ | 0.041 | 79.5 | 20.2 | $8.91\times 10^{-6}$ | $0.79$ | $0.055$ |
| LTE | 32,000 | 32,000 | $9.38\times 10^{19}$ | 0.093 | 178 | **45.0** | $5.52\times 10^{-4}$ | $0.16$ | $0.242$ ($0.217$) |
| LTE | 40,000 | 40,000 | $1.20\times 10^{20}$ | 0.138 | 238 | **60.4** | $2.19\times 10^{-3}$ | $0.048$ | $0.382$ ($0.369$) |
| **Non-LTE** | **15,000** | **18,000** | $5.87\times 10^{18}$ | 0.002 | 9.64 | **2.47** | — | $68.0$ | **$0.235$ ($0.084$)** |
| **Non-LTE** | **15,000** | **22,000** | $5.87\times 10^{18}$ | 0.002 | 9.64 | **2.47** | — | $316$ | **$1.63$ ($0.824$)** |
| **Non-LTE** | **15,000** | **26,000** | $5.87\times 10^{18}$ | 0.002 | 9.64 | **2.47** | — | $914^*$ | **$6.58$ ($3.99$)** |

*($^*$Optically thin non-LTE ratio; exact ray-tracing agrees to $<0.2\%$ on thin Ar II [$\tau \le 0.0056$], while optically thick Ar I self-absorbs moderately at $26\,\text{kK}$ from $914$ thin to $596$ ray-traced.)*

This table sharply resolves the Flannigan & Suslick (PRL 2005) puzzle: in pure LTE, the Stark broadening and blackbody self-absorption tied to $n_e(T)$ trap total $[430,495]\,\text{nm}$ contrast below $0.034$ and pure ionic Ar II contrast below **$3.6\times 10^{-3}$** in all realistic hydrodynamic collapses (and smear Ar II widths to $45\text{–}60\,\text{nm}$ even in an artificial low-density $32\text{–}40\,\text{kK}$ LTE slab). By contrast, a modest suprathermal electron tail (**$T_e \ge 20\text{–}22\,\text{kK}$** in a $T_{\text{gas}} \approx 15\,\text{kK}$, $n_e \lesssim 10^{19}\,\text{cm}^{-3}$ shell) produces sharp ($\sim 2.5\,\text{nm}$), clearly visible pure Ar II lines ($\text{LCR}_{\text{Ar II}} = 0.824\text{–}3.99$ at $22\text{–}26\,\text{kK}$) simultaneously with strong Ar I lines!

---

## 5. Sources, Citations & Attribution Hygiene

### 5.1 Directly Opened Primary Sources (Archived in `.tmp/PC-000332/papers/`)
1. **Brenner, M. P., Hilgenfeldt, S., & Lohse, D.** (2002), *"Single-bubble sonoluminescence,"* *Rev. Mod. Phys.* 74, 425–484 — opened full PDF (`bhl_rmp2002.pdf`, pp. 42–52 verified verbatim: Eq. 20 Keller–Miksis, Eqs. 67–72 thermal volume emitter & opacity model, Fig. 44 standard $R_0 = 5\,\mu\text{m}, P_a = 1.3\,\text{atm}, f = 20\,\text{kHz}$ benchmark, Xe $\lambda_2 \approx 336\,\text{nm}$ peak p. 45, Sec. V.F pp. 47–48 cancellation of errors & unquantified dense-plasma Saha/IPL gap, Sec. V.G p. 49 line emission, plus secondary citations therein to Gompf et al. 1997, Hiller et al. 1998, Vazquez & Putterman 2000, Toegel et al. 2000, Storey & Szeri 1999/2000, Hammer & Frommhold 2000/2001, Chihara et al. 1999, Yasui 1997/2001).
2. **Flannigan, D. J., & Suslick, K. S.** (2005), *"Plasma Line Emission during Single-Bubble Cavitation,"* *Phys. Rev. Lett.* 95, 044301 — opened full PDF (`fs_prl2005.pdf`, pp. 1–4 verified verbatim: 85% $\text{H}_2\text{SO}_4$ with 50 torr Ar/Kr/Xe/Ne at $P_a = 1.7\text{–}5.7\,\text{bar}$, Ar I `4p-4s` 13.1–13.5 eV and `5p-4s` 14.5–14.7 eV, Ar II `4p-4s` 35.0–37.1 eV, $T_{\text{shell}} \approx 15{,}000\,\text{K}$, drive-dependent line-to-continuum crossover, and hot-core electron-impact excitation hypothesis).

### 5.2 Classical Textbook Equations & Standard Physical Data (Not Directly Opened)
Standard textbook relations and databases used directly in `sbsl_model.py`: CODATA 2018 constants; NIST atomic ionization energies and Ar I/II, Xe I/II, He I transition wavelengths/$A_{ki}$/$g_k$; Kramers–Gaunt `e-i` bremsstrahlung, Biberman–Norman free–bound $\xi$-factors, and Dalgarno–Lane / Kas'yanov–Starostin `e-n` dipole bremsstrahlung; Stewart–Pyatt (1966) and Ecker–Kröll (1963) IPL formulas; Griem electron Stark / van der Waals broadening scalings; Hummer–Mihalas (1988) occupation-probability level dissolution; Baulch et al. (1994) $\text{H}_2\text{O} + M$ Arrhenius dissociation rate; and Flannigan & Suslick (2010, *Nat. Phys.*) / Xu & Suslick (2010) noted from Phase 1 web-search summaries as context only.

---

## 6. Scope, Limitations & Reproducibility

### 6.1 Explicit Scope & Weakest Step
- **Scope:** 1D spherically symmetric Keller–Miksis hydrodynamics coupled to boundary-layer heat/vapor diffusion, two-step $\text{H}_2\text{O}$ dissociation (kinetic and equilibrium), van der Waals excluded-volume EOS, multi-species dense-plasma Saha equilibrium (4 IPL models), homobaric conductive radial core–shell (plus parameterized shock-core) stratification, and exact spherical ray-traced 4-channel radiative transfer.
- **Weakest steps:** (i) No full 1D/3D compressible Navier–Stokes shock-capturing gas dynamics or explicit multi-species radial mass segregation ($X_{\text{H}_2\text{O}}(r)$ is radially uniform in our homobaric core–shell profile, so reduced core vapor is demonstrated via cold water $T_0 = 278\,\text{K}$ rather than self-consistent Soret/barodiffusion); (ii) classical IPL models (`SP`, `EK`, `SP+pol`) and van der Waals EOS approximate quantum many-body dense-fluid thermodynamics at $n \sim 10^{22}\,\text{cm}^{-3}$ (mitigated by bracketing 4 IPL models); (iii) uniform radial binning shows a $25\%$ yield shift from $N_r = 16 \to 32$ ($1.6\%$ in $T_{\text{core}}$, $<0.018$ in channel fractions) due to exponential sensitivity to the innermost shell; and (iv) $\text{H}_2\text{SO}_4$ runs model Ar + trace $\text{H}_2\text{O}$ vapor without $\text{SO}/\text{SO}_2/\text{O}_2^+$ molecular band opacities.

### 6.2 Offline Reproduction Command & Artifact Inventory
All scripts, compact CSVs, and JSON outputs live in `submission/PC-000332/`:
- `sbsl_model.py`: unified hydrodynamics, chemistry/IPL, 4-channel opacity, and $\mu$-quadrature ray-tracing library.
- `run_all.py`: full 4-work-package benchmark, convergence, ablation, and crossover pipeline.
- `results_summary.json` and `data/` (`wp1_convergence.csv`, `wp2_cancellation_matrix.csv`, `wp3_water_gas_drive.csv`, `wp4_h2so4_crossover.csv`, `wp4_lte_ar2_scan.csv`, `wp4_nonlte_ar2_scan.csv`, `representative_spectra.json`).

**Exact offline reproduction (~150 s on 3 CPU cores):**
```bash
cd submission/PC-000332 && OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 run_all.py
```
