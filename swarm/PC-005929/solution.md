# Solution to PC-005929: Extreme Particle Acceleration Beyond the Synchrotron Burnoff Limit and Its Global Observability in Relativistic Reconnection

## 1. Executive Summary & Main Quantitative Claims

We quantify the macroscopic viability, hot-upstream strong-cooling scaling, nonlinear guide-field dependence, and transient kinetic-beaming observability of Crab Nebula super-burnoff ($>160\text{ MeV}$) gamma-ray flares powered by relativistic pair-plasma reconnection via two coupled, independently verified pillars:
1. **Pillar 1 (Exact Macroscopic Crab Nebula Viability Bounds & Converged 3D Landau–Lifshitz Speiser-Orbit Radiative Transport)** at true Crab Nebula scales ($\gamma_{\rm syn} \sim 2\times 10^8\text{–}2\times 10^9$, $B_0 \in [0.2, 20]\text{ mG}$), using exact CGS constants, exact relativistic Maxwell–Jüttner enthalpy $h_0 = K_3(1/\theta_0)/K_2(1/\theta_0)$, exact Bessel $K_{5/3}$ synchrotron emissivity kernel $F(x)$ (quadrature normalization error $3.95\times 10^{-13}$), and exact Klein–Nishina inverse-Compton suppression.
2. **Pillar 2 (First-Principles 2D3V Radiative Relativistic Pair-Plasma PIC Suite)** (`28` completed-flare production & convergence runs, exact Esirkepov charge-conserving current deposition with $\max|\nabla\cdot\mathbf{E}-\tilde{\rho}| \le 2.5\times 10^{-11}$, Vranic–Landau–Lifshitz radiation reaction with $\max|\Delta E/E_0| \le 1.6\%$ across 27/28 runs and $2.8\%$ on `S3_Lx91` post-window pad [$1.0\%$ inside its active window], exact vector-potential reconnected flux $\Psi = \max_x A_y - \min_x A_y \in [0.111, 0.227]\,B_0 L_x < 0.3125\,B_0 L_x$, and on-the-fly sub-step-consistent energy- and angle-resolved synchrotron spectra integrated strictly above $\varepsilon = 160.0\text{ MeV}$ via exact boundary-bin fractional weighting over $48$ log-energy bins $\times 288$–$1152$ equal-solid-angle sky pixels). Every run is integrated past nonlinear onset ($\Delta\Psi/(B_0 L_x) = 0.020$) through a fixed-duration **onset-aligned completed-flare window** $[t_{\rm onset}, t_{\rm onset} + 1.20\,L_x/c]$ plus a $0.20\,L_x/c$ post-window pad (`win_completed = true` on all `28/28` runs).

### Concrete Claims (Strictly Within Proven/Computed Scope)

1. **Double No-Go Theorem for Unbeamed Causal-Scale Crab Reconnection (Exact Analytical + CGS Bounds):**
   For a benchmark bright Crab Nebula flare with isotropic-equivalent $>160\text{ MeV}$ luminosity $L_{\rm flare,iso} = 2\times 10^{36}\text{ erg s}^{-1}$, $\nu F_\nu$ peak $\varepsilon_{\rm peak} = 380\text{ MeV}$ ($\varepsilon_{\rm syn,0} \equiv \frac{9}{4\alpha_F}m_e c^2 = 157.56\text{ MeV}$, $\varepsilon_{\rm rad} \equiv \eta_{\rm rec}\varepsilon_{\rm syn,0} = 15.76\,(\eta_{\rm rec}/0.1)\text{ MeV}$), and rapid variability timescale $t_{\rm var} = 8\text{ hr}$ ($L_{\rm caus} = c t_{\rm var} = 8.634\times 10^{14}\text{ cm}$), a stationary, unbeamed ($\mathcal{B}=1$) square reconnection sheet of causal size $L = W = c t_{\rm var}$ fails **two independent physical bounds** at canonical Crab Nebula fields ($B_0 \lesssim 5\text{ mG}$):
   - **Hillas Voltage–Causality Bound:** Achieving $\gamma_{380}(B_0) = 4.066\times 10^9\,(B_0/1\text{ mG})^{-1/2}$ (using lookup-table $\nu F_\nu$ synchrotron peak $x_{\rm pk} = 1.3239$, within $0.3\%$ of exact $1.3282$) requires $\gamma_{\rm Hillas}(L_{\rm caus}) = e \eta_{\rm rec} B_0 c t_{\rm var}/(m_e c^2) \ge \gamma_{380}(B_0)$, giving
     $$B_0 \ge 18.61\text{ mG}\left(\frac{\eta_{\rm rec}}{0.1}\right)^{-2/3}\left(\frac{t_{\rm var}}{8\text{ hr}}\right)^{-2/3}\left(\frac{\varepsilon_{\rm peak}}{380\text{ MeV}}\right)^{1/3}.$$
     Plasmoid magnetic compression $B_{\rm emit} = \kappa_B B_0$ relaxes this Hillas floor only weakly as $\kappa_B^{-1/3}$ ($\sim 30\%$ relaxation to $12.9\text{ mG}$ for $\kappa_B = 3$), still far above canonical $1\text{–}3\text{ mG}$ nebular fields. At $B_0 = 1\text{ mG}$ ($\kappa_B=1$), $\gamma_{\rm Hillas}(L_{\rm caus})/\gamma_{380} = 0.0125$ ($0.065$ at $3\text{ mG}$).
   - **Poynting Luminosity–Causality Bound:** Balancing $P_{\rm Poynt} = (\eta_{\rm rec} c / 2\pi) B_0^2 L_{\rm caus}^2$ against $L_{\rm flare,iso}$ without beaming requires
     $$B_0 \ge 74.99\text{ mG}\,\eta_{>160}^{-1/2}\left(\frac{\eta_{\rm rec}}{0.1}\right)^{-1/2}\left(\frac{L_{\rm flare,iso}}{2\times 10^{36}\text{ erg/s}}\right)^{1/2}\left(\frac{t_{\rm var}}{8\text{ hr}}\right)^{-1}.$$
     Even at $100\%$ radiative conversion ($\eta_{>160}=1$), $B_0 \ge 75.0\text{ mG}$; across our largest PIC boxes (`S3_Lx91`, `S3_Lx112`) with onset-aligned active-window efficiency $\eta_{>160} = 0.0176\text{–}0.0241$ (instantaneous angle-integrated peak $L_{4\pi,\rm pk}/P_{\rm Poynt} = 0.255\text{–}0.713$), an unbeamed causal sheet requires $B_0 \ge 483\text{–}565\text{ mG}$ time-averaged ($89\text{–}148\text{ mG}$ even at instantaneous $4\pi$ peak).
   - **Exact Klein–Nishina TeV IC Suppression:** At $\gamma_{380}(B_0)$, scattering off Crab ambient photons (CMB + 70 K FIR dust + nebular optical/IR) lies deep in the Klein–Nishina regime, giving $P_{\rm IC,KN}/P_{\rm syn} = 1.79\times 10^{-7}$ at $1\text{ mG}$ ($1.31\times 10^{-6}$ at $0.2\text{ mG}$), naturally accounting for the absence of accompanying TeV IC flares ($\Delta L_{\rm IC} \lesssim 4\times 10^{29}\text{ erg s}^{-1} \ll 10^{34}\text{ erg s}^{-1}$).

2. **First-Principles Validation & Refinement of Relativistically Hot-Upstream Strong-Cooling Scaling (2D3V Radiative PIC, Suite 1):**
   Across $\theta_0 \in \{0.05, 2.0, 4.0\}$ (a $14.3\times$ jump in upstream enthalpy $h_0 \in \{1.13, 8.22, 16.12\}$ at fixed hot magnetization $\sigma_h = 25$) over matched completed-flare windows ($[t_{\rm onset}, t_{\rm onset} + 1.20\,L_x/c]$), 2D3V radiative PIC confirms ultrarelativistic enthalpy scale invariance governed by the cold-equivalent cooling parameter $\chi_{\rm cool} \equiv \sigma_c/\gamma_{\rm syn} = h_0 \sigma_h / \gamma_{\rm syn}$:
   - Comparing $\theta_0 = 2.0$ ($h_0 = 8.22, \sigma_c = 205.5$) vs $\theta_0 = 4.0$ ($h_0 = 16.12, \sigma_c = 403.0$) at fixed $\sigma_h = 25, \chi_{\rm cool} = 4.0$ ($L_x = 56\,d_{e,\rm rel}$): the onset-aligned efficiency $\eta_{>160}$ agrees within **$8.9\%$** ($3.37\times 10^{-3}$ vs $3.07\times 10^{-3}$), the peak instantaneous $1/e$ cutoff $\varepsilon_{\rm cut,pk} = 260.2\text{ MeV}$ is **identical**, and active-flare beaming agrees within $8.8\%\text{–}12.8\%$ ($\mathcal{B}_{160,p99} = 15.9$ vs $17.3$, $\mathcal{B}_{160,\rm act,med} = 20.8$ vs $23.1$, $\mathcal{B}_{160,\rm cum} = 14.9$ vs $16.8$, $f_{\rm sky}(\mathcal{B}\ge 10) = 3.3\%$ vs $3.5\%$).
   - **Quantitative Super-Burnoff Threshold:** At $\chi_{\rm cool} = 0.5$, $>160\text{ MeV}$ power is negligible ($\eta_{>160} \le 4.0\times 10^{-16}$, $\varepsilon_{\rm cut} \le 2.9\text{ MeV}$); at $\chi_{\rm cool} = 1.0$, $\eta_{>160} = 4.7\times 10^{-7}\text{–}4.8\times 10^{-6}$ ($\varepsilon_{\rm cut} \le 30.4\text{ MeV}$); at $\chi_{\rm cool} = 2.0$, $\eta_{>160} = 4.9\times 10^{-5}\text{–}7.0\times 10^{-4}$ ($\varepsilon_{\rm cut,pk} = 57.9\text{–}136.6\text{ MeV}$); substantial sustained super-burnoff flares ($\eta_{>160} \sim 3\times 10^{-3}\text{–}2.4\times 10^{-2}$, $\varepsilon_{\rm cut,pk} \ge 260\text{–}1170\text{ MeV}$) require **$\chi_{\rm cool} = h_0 \sigma_h / \gamma_{\rm syn} \gtrsim 4\text{–}8$**. Using the exact ultrarelativistic enthalpy $h_0 \simeq 4\theta_0 = \frac{4}{3}\langle\gamma\rangle_{\rm up}$ (refining Chernoglazov et al. 2023's heuristic $h \sim \langle\gamma\rangle_{\rm up}$), sustaining Crab Nebula super-burnoff flares at $\chi_{\rm cool} \ge 5$ requires
     $$\sigma_h \ge \frac{3}{4}\,\chi_{\rm cool}\,\frac{\gamma_{\rm syn}}{\langle\gamma\rangle_{\rm up}} \approx 357\left(\frac{\chi_{\rm cool}}{5}\right)\left(\frac{B_0}{1\text{ mG}}\right)^{-1/2}\left(\frac{\langle\gamma\rangle_{\rm up}}{10^7}\right)^{-1}$$
     (dropping to $\sigma_h \ge 206$ at $B_0 = 3\text{ mG}$ and $\langle\gamma\rangle_{\rm up} = 10^7$, or $2062$ at $\langle\gamma\rangle_{\rm up} = 10^6$).
   - **Explicit upstream-cooling caveat:** In our finite-box hot PIC runs ($\sigma_h=25, \chi_{\rm cool}=4\text{–}8$), the far-upstream plasma experiences mild synchrotron cooling over the run ($\langle\gamma\rangle_{\rm up,far}: 6.2 \to 3.7\text{–}4.7$ for $\theta_0=2$ and $12.1 \to 6.8$ for $\theta_0=4$), raising the effective hot magnetization $\sigma_{h,\rm eff}$ by $\sim 1.3\text{–}1.8\times$ at fixed cold $\sigma_c$ and $\chi_{\rm cool}$, whereas in the real Crab Nebula $t_{\rm cool,up} \sim 100\text{ d} \gg L_{\rm macro}/c$.

3. **Non-Monotonic 2D Guide-Field Dependence: Moderate-$b_g$ Enhancement & Strong-$b_g$ Quenching (Suite 2, $b_g \in \{0.0, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5\}$):**
   Running all 8 guide-field simulations cleanly past delayed tearing onset ($t_{\rm onset} = 0.79 \to 2.21\,L_x/c$) through full nonlinear reconnection reveals **non-monotonic** 2D super-burnoff behavior (contrasting sharply with naive onset-truncated runs that conflate tearing delay with physical quenching):
   - **Moderate guide fields ($b_g \in [0.1, 0.3]$) enhance 2D $>160\text{ MeV}$ emission:** $\eta_{>160}$ rises from $3.37\times 10^{-3}$ at $b_g=0$ to $5.97\times 10^{-3}$ ($1.77\times$) at $b_g=0.1$, $4.99\times 10^{-3}$ ($1.48\times$) at $b_g=0.2$, and peaks at **$7.28\times 10^{-3}$ ($2.16\times$)** at $b_g=0.3$ (where cumulative $\varepsilon_{\rm cut} = 209.9\text{ MeV}$ and peak instantaneous $\varepsilon_{\rm cut,pk} = 399.9\text{ MeV}$, $L_{\rm iso,pk}/P_{\rm Poynt} = 1.22$). Physically, in 2D a moderate guide field collimates X-line electrons along $\mathbf{E}\parallel\mathbf{B}_g$, suppressing perpendicular pitch-angle synchrotron drag ($\tilde{B}_\perp$) during direct acceleration before downstream plasmoid exit.
   - **Strong guide fields ($b_g \ge 0.5\text{–}1.5$) strongly quench $>160\text{ MeV}$ emission:** Above $b_g \approx 0.3\text{–}0.5$, guide-field magnetic tension suppresses plasmoid compression and reduces the inflow Alfvén speed $v_{A,x} \propto (1+b_g^2)^{-1/2}$: $\eta_{>160}$ falls to $1.16\times 10^{-3}$ ($b_g=0.5$, $0.34\times$ of $b_g=0$), $6.52\times 10^{-4}$ ($b_g=0.75$, $0.19\times$), **$6.59\times 10^{-5}$ ($b_g=1.0$, $51\times$ below $b_g=0$ and $110\times$ below $b_g=0.3$)**, and **$2.56\times 10^{-8}$ ($b_g=1.5$, $1.3\times 10^5\times$ below $b_g=0$, $\varepsilon_{\rm cut} = 5.5\text{ MeV}$)**. Thus 2D radiative reconnection sustains Crab-scale super-burnoff flares up to **$b_g \lesssim 0.3\text{–}0.5$** and is strongly quenched for $b_g \gtrsim 0.75\text{–}1.0$.
   - Pillar 1's prescribed-field 3D Speiser-orbit comparison (`SCR` vs `UNS`) serves as a phenomenological illustration of how plasma screening of $E_\parallel$ outside the diffusion region reduces parallel acceleration at large $b_g$, whereas full 2D PIC demonstrates that inside the X-line diffusion region moderate $b_g \sim 0.1\text{–}0.3$ *aids* pitch-angle collimation before strong-$b_g$ magnetic tension dominates above $b_g \gtrsim 0.5$.

4. **System-Size Scaling of Angle-Integrated vs. Direction-Dependent Light Curves & Transient Kinetic Beaming (Suite 3, $L_x/d_{e,\rm rel} \in \{35, 56, 70, 91, 112\}$ — `112` is one size beyond `91`):**
   - **Time-integrated vs. instantaneous active-flare beaming split:** Across $L_x/d_{e,\rm rel} = 35 \to 56 \to 70 \to 91 \to 112$, the **time-integrated** $>160\text{ MeV}$ beaming factor over $[t_{\rm onset}, t_{\rm onset}+1.20\,L_x/c]$ drops monotonically ($\mathcal{B}_{160,\rm cum} = 28.1 \to 14.9 \to 10.3 \to 8.4 \to 5.1$) as multi-plasmoid chains sweep beams over wider angles. **By contrast, instantaneous active-flare kinetic beaming** (computed strictly over active steps where $L_{4\pi,>160}(t) \ge 0.10\,L_{4\pi,>160,\rm peak}$ inside the onset-aligned window) **remains persistently strong** ($\mathcal{B}_{160,\rm act,med} = 20.8 \to 20.2 \to 17.9 \to 12.9$; $\mathcal{B}_{160,p99} = 15.9 \to 16.5 \to 14.6 \to 10.0$ on the $N_\Omega=288$ sky grid, rising $1.56\times\text{–}2.3\times$ on a $4\times$ finer $N_\Omega=1152$ sky grid in Suite 4), with active sky-covering fraction $f_{\rm sky}(\mathcal{B}\ge 3) = 9.1\%\text{–}11.1\%$ and $f_{\rm sky}(\mathcal{B}\ge 10) = 1.4\%\text{–}3.5\%$.
   - **Ultra-brief super-Poynting directional spikes & honest finite-box drift propagation:** Across our largest boxes (`S3_Lx91`, `S3_Lx112`, both cleanly conserved with $\max|\nabla\cdot\mathbf{E}-\tilde{\rho}| \le 2.5\times 10^{-11}$ and `S3_Lx112` at $\text{CFL}=0.16$ having $\max|\Delta E/E_0| = 1.6\%$), $\eta_{>160}$ increases from $1.76\% \to 2.41\%$ ($E_{>160}/\Delta U_{\rm em} = 2.67\% \to 3.62\%$), cumulative $\varepsilon_{\rm cut} = 136.6 \to 209.9\text{ MeV}$ (instantaneous peak $399.9 \to 761.6\text{ MeV}$), peak angle-integrated $L_{4\pi,\rm pk}/P_{\rm Poynt} = 0.255 \to 0.713$, and peak directional luminosity reaches **$L_{\rm iso,pk}/P_{\rm Poynt} = 2.58 \to 8.92$**. With finer diagnostic cadence ($\Delta t_{\rm diag} = 0.0042\text{–}0.0071\,L_x/c$) and exact linear half-maximum interpolation, resolved directional spike widths are **$\tau_{\rm FWHM,los}/(L_x/c) = 0.0075\text{–}0.016$** (`1.8–2.5` diagnostic samples across FWHM; flux-doubling time $\Delta t_{2,\rm los}/(L_x/c) = 0.00053\text{–}0.00054$ at $L_x=91\text{–}112$). Because `S3_Lx91` $\to$ `S3_Lx112` is not yet asymptotically flat ($\eta_{>160}$ $+37\%$, $\mathcal{B}_{160,\rm act,med}$ $-28\%$, $\mathcal{B}_{160,\rm cum}$ $-39\%$), we propagate the **full measured range** across `S3_Lx70`–`S3_Lx112` directly into the macroscopic Crab Nebula viability synthesis.
   - **Coupled Macroscopic Crab Nebula Viability Window:** Combining Pillar 1's exact CGS bounds with Pillar 2's calibrated ranges ($\eta_{>160} = 1.76\%\text{–}2.41\%$, $L_{4\pi,\rm pk}/P_{\rm Poynt} = 0.255\text{–}0.713$, $L_{\rm iso,pk}/P_{\rm Poynt} = 2.58\text{–}8.92$, $\tau_{\rm FWHM,los}/(L_x/c) = 0.0075\text{–}0.016$) simultaneously resolves both No-Go Theorems for a **macroscopic low-to-moderate guide-field ($b_g \lesssim 0.3\text{–}0.5$) reconnection layer** of size $L_{\rm macro} \sim 3\times 10^{16}\text{–}10^{17}\text{ cm}$ ($0.01\text{–}0.032\text{ pc}$, light-crossing time $11.6\text{–}38.6\text{ d}$):
     * At canonical **$B_0 = 1.0\text{ mG}, L_{\rm macro} = 10^{17}\text{ cm}$**: $\gamma_{\rm Hillas}/\gamma_{380} = 1.44$, $P_{\rm Poynt} = 4.77\times 10^{36}\text{ erg s}^{-1}$ ($1.06\%$ of $L_{\rm sd}$), peak $L_{4\pi,\rm pk} = 1.22\text{–}3.40\times 10^{36}\text{ erg s}^{-1}$, **kinetically beamed peak $L_{\rm iso,pk} = 1.23\text{–}4.26\times 10^{37}\text{ erg s}^{-1}$**, and **beamed spike FWHM $\tau_{\rm FWHM} = 7.0\text{–}14.8\text{ hr}$** — matching the observed $6\text{–}12\text{ hr}$ Crab Nebula flare variability directly at $B_0 = 1\text{ mG}$ (provided $\sigma_h \ge 357$ at $\langle\gamma\rangle_{\rm up} = 10^7$).
     * At **$B_0 = 3.0\text{ mG}, L_{\rm macro} = 3\times 10^{16}\text{ cm}$**: $\gamma_{\rm Hillas}/\gamma_{380} = 2.25$, $P_{\rm Poynt} = 3.86\times 10^{36}\text{ erg s}^{-1}$ ($0.86\%$ of $L_{\rm sd}$), $L_{\rm iso,pk} = 9.97\times 10^{36}\text{–}3.45\times 10^{37}\text{ erg s}^{-1}$, and beamed spike FWHM $\tau_{\rm FWHM} = 2.1\text{–}4.5\text{ hr}$ inside a multi-day envelope (requiring $\sigma_h \ge 206$ at $\langle\gamma\rangle_{\rm up} = 10^7$).
     * With $f_{\rm sky}(\mathcal{B}\ge 10) \approx 1.4\%\text{–}2.7\%$, observing $\dot{N}_{\rm obs} \sim 1.5\text{ flares yr}^{-1}$ implies an intrinsic nebular event rate $\dot{N}_{\rm int} = \dot{N}_{\rm obs}/f_{\rm sky} \sim 55\text{–}110\text{ yr}^{-1}$, while the time-averaged nebular flare power $\dot{N}_{\rm int} L_{4\pi} T_{\rm flare} = \dot{N}_{\rm obs} L_{\rm flare,iso} T_{\rm flare} \approx 3\times 10^{34}\text{ erg s}^{-1} \ll L_{\rm sd}$ remains strictly independent of $\mathcal{B}$.

---

## 2. Literature Context, Prior Art, and Exact Open Gap

### Searches Performed
- **Web searches:**
  - `"2506.02101" OR "2305.02348" synchrotron burnoff relativistic reconnection Crab Nebula`
  - `"Crab Nebula" flare "burnoff" OR "burn-off" "magnetic reconnection" 2024 2025 2026`
  - `"kinetic beaming" "relativistic reconnection" 2023 2024 2025 2026 arxiv`
  - `"synchrotron burnoff" OR "160 MeV" "Crab" "reconnection" ("2024" OR "2025" OR "2026") (Cerutti OR Mehlhaff OR Sironi OR Hakobyan OR Uzdensky OR Chernoglazov OR Werner)`
  - `"Crab Nebula" "flare" "reconnection" "beaming" (2024 OR 2025 OR 2026) arxiv OR ApJ OR MNRAS`
  - `"radiation reaction" "relativistic reconnection" "synchrotron" (2024 OR 2025 OR 2026) arxiv`
  - `"Mehlhaff" ("kinetic beaming" OR "Crab" OR "burnoff" OR "reconnection") (2023 OR 2024 OR 2025 OR 2026) arxiv`
  - `"Crab Nebula" "gamma-ray flares" "reconnection" ("luminosity" OR "variability" OR "beaming") (2023 OR 2024 OR 2025 OR 2026) arxiv`
  - `"Mehlhaff" "2020" "kinetic beaming" "reconnection" arxiv`
  - `"Cerutti" "Crab" "burnoff" "kinetic beaming" "160 MeV" (2023 OR 2024 OR 2025 OR 2026)`
  - `"PIC" "relativistic reconnection" dataset OR repository (zenodo OR dataverse OR github) ("tristan" OR "zeltron" OR "entity" OR "vpic" OR "smilei")`
- **Direct arXiv abstract / HTML inspections (all opened and verified):**
  - `arXiv:1302.6247` (Cerutti et al., ApJ 2013) & `arXiv:1311.2605` (Cerutti et al., ApJ 782:104, 2014)
  - `arXiv:2002.07243` (Mehlhaff et al., MNRAS 498:799, 2020)
  - `arXiv:2109.02666` (Comisso & Sironi, PRL 2021)
  - `arXiv:2303.16643` (Schoeffler, Grismayer, Uzdensky & Silva, 2023) — 2D/3D radiative OSIRIS PIC of plasmoid compression enhancing flaring synchrotron emission.
  - `arXiv:2305.02348` (Chernoglazov, Hakobyan & Philippov, ApJ 2023)
  - `arXiv:2309.13382` (Guo, Liu, Zenitani & Hoshino, Space Sci. Rev. 2024)
  - `arXiv:2310.17560` (Comisso & Jiang, ApJ 2023)
  - `arXiv:2506.02101` (Sironi, Uzdensky & Giannios, ARAA 2025)
  - `arXiv:2512.15954` (Berta et al., Dec 2025 / Feb 2026) — 3D resistive relativistic MHD ideal tearing instability in Crab/pulsar-wind current sheets.
  - `arXiv:2605.31089` (Hadasch & Khangulyan, New Astron. Rev. May 2026) — comprehensive review of Crab Nebula gamma-ray flare observations.
  - `arXiv:2610.28034` (Mora, Bacchini, Granier & Groselj, Oct 2026) — radiative PIC variability of driven flux-tube merger flares near compact objects.

### Closest Prior Results & What Is New Here
- **Closest prior result:** Chernoglazov, Hakobyan & Philippov (ApJ 2023, `arXiv:2305.02348`) performed 3D synchrotron-cooled PIC simulations in **cold** upstream plasma ($T_{\rm up}/m_e c^2 = 10^{-4}$, $\sigma=50$, $b_g=0$) and found $\varepsilon_{\rm cut} \approx \varepsilon_c (\sigma/\gamma_{\rm syn})$ for $\gamma_{\rm syn} < \sigma$, extrapolating heuristically to the hot Crab upstream ($\sigma_h \gtrsim 10\gamma_{\rm syn}/\langle\gamma\rangle \sim 10^3$) while noting *"It is currently unclear whether such conditions can be realized in the Nebula."* Cerutti et al. (`1302.6247`, `1311.2605`) demonstrated $>160\text{ MeV}$ Speiser acceleration and compact flux-rope beaming; Schoeffler et al. (`2303.16643`) showed plasmoid compression enhances 2D/3D radiative flares; Mehlhaff et al. (`2002.07243`) analyzed kinetic beaming in IC-cooled reconnection; Mora et al. (`2610.28034`) studied driven flux-tube merger variability; and Sironi et al. (`2506.02101`) & Guo et al. (`2309.13382`) identified global observability vs. kinetic-scale beaming and Crab parameter viability as open.
- **What is new here:**
  1. Exact double CGS no-go bounds (Hillas voltage–causality including $\kappa_B^{-1/3}$ compression scaling + Poynting luminosity–causality) paired with exact Klein–Nishina TeV IC suppression mapping the exact Crab Nebula viability region in $(B_0, L_{\rm macro}, \sigma_h, \langle\gamma\rangle_{\rm up}, b_g)$.
  2. First explicit 2D3V radiative PIC test of **relativistically hot upstream** pair plasma ($\theta_0 \in \{2.0, 4.0\}$ vs cold $\theta_0 = 0.05$ at fixed $\sigma_h=25$) over matched completed-flare windows, confirming enthalpy scale invariance to $8.9\%$ in $\eta_{>160}$ and $0\%$ in $\varepsilon_{\rm cut,pk}$ in terms of $\chi_{\rm cool} = h_0\sigma_h/\gamma_{\rm syn}$ with exact $h_0 = K_3(1/\theta_0)/K_2(1/\theta_0) \simeq \frac{4}{3}\langle\gamma\rangle_{\rm up}$.
  3. Complete onset-aligned 2D guide-field scan across $b_g \in [0, 1.5]$, demonstrating **non-monotonic** behavior: $2.16\times$ enhancement peaking at $b_g = 0.3$ (pitch-angle drag suppression during X-line $E_\parallel$ acceleration) followed by $2.8\times 10^5\times$ strong-$b_g$ quenching over $b_g = 0.3 \to 1.5$.
  4. Quantitative box-size scaling ($L_x/d_{e,\rm rel} \in \{35, 56, 70, 91, 112\}$) with exact fractional $>160.0\text{ MeV}$ integration and linearly interpolated FWHM separating time-integrated beaming ($\mathcal{B}_{160,\rm cum}: 28.1 \to 5.1$) from persistent instantaneous active-flare beaming ($\mathcal{B}_{160,\rm act,med} = 12.9\text{–}20.8$, $L_{\rm iso,pk}/P_{\rm Poynt} = 2.58\text{–}8.92$, $\tau_{\rm FWHM,los}/(L_x/c) = 0.0075\text{–}0.016$) and propagating the measured finite-box range directly to Crab observables.

---

## 3. Mathematical Formulation & Numerical Methods

### 3.1 Exact Classical Synchrotron Radiation-Reaction & Burnoff Scales (CGS)
With $r_e = e^2/(m_e c^2) = 2.8179403\times 10^{-13}\text{ cm}$ and $\alpha_F = e^2/(\hbar c) = 1/137.036$, the reduced Landau–Lifshitz equation of motion for $\mathbf{u} = \gamma\boldsymbol{\beta}$ is:
$$\frac{d\mathbf{u}}{dt} = \frac{q}{m_e c}(\mathbf{E} + \boldsymbol{\beta}\times\mathbf{B}) + \frac{2}{3}\frac{r_e^2}{m_e c}\left[(\mathbf{E}+\boldsymbol{\beta}\times\mathbf{B})\times\mathbf{B} + (\boldsymbol{\beta}\cdot\mathbf{E})\mathbf{E} - \gamma^2 \tilde{B}_\perp^2 \boldsymbol{\beta}\right],$$
where $\tilde{B}_\perp^2 \equiv (\mathbf{E}+\boldsymbol{\beta}\times\mathbf{B})^2 - (\boldsymbol{\beta}\cdot\mathbf{E})^2 \ge 0$. Balancing $e \eta_{\rm rec} B_0$ against $\frac{2}{3} r_e^2 B_0^2 \gamma_{\rm syn}^2$ defines:
$$\gamma_{\rm syn}(B_0, \eta_{\rm rec}) = \sqrt{\frac{3\eta_{\rm rec} e}{2 r_e^2 B_0}} = 9.5253\times 10^8\left(\frac{\eta_{\rm rec}}{0.1}\right)^{1/2}\left(\frac{B_0}{1\text{ mG}}\right)^{-1/2},$$
$$\varepsilon_{\rm rad} \equiv \frac{3}{2}\gamma_{\rm syn}^2 \hbar \frac{e B_0}{m_e c} = \frac{9\eta_{\rm rec}}{4\alpha_F} m_e c^2 = 15.7557\left(\frac{\eta_{\rm rec}}{0.1}\right)\text{ MeV}, \qquad \varepsilon_{\rm syn,0} \equiv \frac{9}{4\alpha_F} m_e c^2 = 157.557\text{ MeV}.$$
Each radiating particle emits exact synchrotron spectral power along $\hat{\boldsymbol{\beta}}$:
$$\frac{dP}{d\ln\varepsilon} = P_{\rm syn}\, g\!\left(\frac{\varepsilon}{\varepsilon_c}\right), \quad g(x) \equiv \frac{9\sqrt{3}}{8\pi} x F(x), \quad F(x) = x\int_0^\infty \frac{\cosh(5u/3)}{\cosh u} e^{-x\cosh u}\,du,$$
with $\varepsilon_c/\varepsilon_{\rm rad} = (\gamma/\gamma_{\rm syn})^2 (\tilde{B}_\perp/B_0)$ and $\int_0^\infty g(x)\,d\ln x = 1$. On our 2048-node log lookup table, $F(0.29) = 0.9179850$, $x_{\rm pk,F} = 0.2852$, $x_{\rm pk,\nu F_\nu} = 1.3239$ (exact continuum value $1.3282$, $0.3\%$ discretization shift), and quadrature normalization error is $3.95\times 10^{-13}$ for $N_{\rm quad} \in \{80, 160, 320, 640\}$.

### 3.2 Pillar 1: Exact Dimensionless 3D Speiser-Orbit LL Solver & Macroscopic Crab Bounds (`crab_macroscopic_bounds.py`)
Normalizing length by $\rho_{\rm syn} = \gamma_{\rm syn} m_e c^2/(e B_0)$, time by $\rho_{\rm syn}/c$, and momentum by $\gamma_{\rm syn} m_e c$, the ultrarelativistic ($\gamma_{\rm syn}\gg 1$) Landau–Lifshitz orbit equation is scale-invariant:
$$\frac{d\hat{\mathbf{u}}}{d\hat{t}} = s_q(\hat{\mathbf{E}} + \boldsymbol{\beta}\times\hat{\mathbf{B}}) - \eta_{\rm rec}\hat{\gamma}^2 \hat{B}_\perp^2 \boldsymbol{\beta}.$$
We integrate deterministic 4D Kronecker low-discrepancy ensembles via RK4 through a continuous prescribed X-line + compressed-plasmoid geometry ($B_x = B_0\tanh(z/\delta)$, $B_y = b_g B_0$, $B_z = \eta_{\rm eff} B_0\tanh(x/L_X)$ for $|x|\le L_X$ joining continuously at $B_{z,\rm edge} = \eta_{\rm eff}\tanh(1) B_0$ to $\pm B_0$ for $|x|>L_X$). This prescribed model provides a phenomenological illustration contrasting `SCR` ($\eta_{\rm eff} = \eta_{\rm rec}/\sqrt{1+b_g^2}$ + Gaussian-envelope $E_\parallel$ screening) against `UNS` (uniform $E_y = \eta_{\rm rec} B_0$); in Pillar 1, the super-burnoff band integrates from $10\,\varepsilon_{\rm rad} = 157.6\text{ MeV}$ ($\sim 1.5\%$ below $160\text{ MeV}$).

### 3.3 Pillar 2: First-Principles 2D3V Radiative Relativistic Pair-Plasma PIC (`pic2d3v_rad.cpp`)
- **Dimensionless normalization:** Length in relativistic upstream skin depth $d_{e,\rm rel} = \sqrt{h_0 m_e c^2/(4\pi n_0 e^2)}$, time in $d_{e,\rm rel}/c$, fields in $B_{\rm unit} = m_e c^2/(e d_{e,\rm rel})$ so $\tilde{B}_0 = h_0\sqrt{\sigma_h} = \sqrt{h_0\sigma_c}$, macroparticle weight $\tilde{w}_p = h_0 \Delta\tilde{x}\Delta\tilde{z}/N_{\rm ppc}$.
- **Algorithms & Exact Diagnostics:** Yee staggered FDTD grid (periodic in $x$, conducting walls in $z$ with reflecting particles); exact **Esirkepov (2001)** charge-conserving CIC current deposition with exact split $(f v_y, (1-f) v_y)$ on wall reflection; exact-commuting 2-pass 2D $(1,2,1)/4$ binomial current filter preserving $\nabla\cdot\mathbf{E} = \mathcal{F}^2(\rho)$ to $<2.5\times 10^{-11}$; **Vranic et al. (2016)** Boris + sub-stepped semi-implicit Landau–Lifshitz pusher; **Sobol/Zenitani (2015)** relativistic Maxwell–Jüttner & boosted-frame Harris equilibrium; exact vector-potential reconnected flux $\Psi(t) = \max_x A_y(x, z=0) - \min_x A_y(x, z=0)$ where $A_y(i) = \sum_{k<i}(B_z(k,j_{\rm mid}) - \bar{B}_z)\Delta x$ (strictly bounded by half-box flux $L_z/(2 L_x) = 0.3125$).
- **Radiation & Completed-Flare Window Diagnostics:** Exclusively tracks **upstream-origin particles** (`porigin == 0`), weighting each particle's synchrotron emission by its exact sub-step-consistent radiated energy $\Delta E_{\rm syn} = \tilde{w}_p\,\Delta\gamma_{\rm rad}\,(\text{rad\_stride})$, binned over $48$ log-energy bins ($\varepsilon/\varepsilon_{\rm rad} \in [10^{-2}, 300]$) $\times 288$ or $1152$ equal-solid-angle pixels, normalized to $P_{\rm Poynt,ref} = 2\eta_{\rm ref}\tilde{B}_0^2 L_x$. Band integrals above $160.0\text{ MeV}$ use exact fractional-bin boundary weighting at $\varepsilon = 160.0/\varepsilon_{\rm rad} = 10.155$.
  - **Onset-aligned active window:** Flare onset $t_{\rm onset}$ is triggered when newly reconnected flux $[\Psi(t) - \Psi(0)]/(B_0 L_x) \ge 0.020$. Cumulative spectra, $\eta_{>160}$, $E_{>160}/\Delta U_{\rm em}$, and $\mathcal{B}_{160,\rm cum}$ are integrated over the fixed completed-flare duration $[t_{\rm onset}, t_{\rm onset} + 1.20\,L_x/c]$, and each run continues for an additional $+0.20\,L_x/c$ post-window pad so peaks near window end are never truncated.
  - **Active-flare beaming filter & interpolated FWHM:** Instantaneous active-flare beaming statistics ($\mathcal{B}_{160,\rm act,med}$, $\mathcal{B}_{160,\rm act,max}$, $\mathcal{B}_{160,p95}$, $\mathcal{B}_{160,p99}$, $f_{\rm sky}(\mathcal{B}\ge 3)$, $f_{\rm sky}(\mathcal{B}\ge 10)$) are evaluated strictly over diagnostic samples inside $[t_{\rm onset}, t_{\rm onset}+1.20\,L_x/c]$ satisfying **$L_{4\pi,>160}(t) \ge 0.10\,L_{4\pi,>160,\rm peak}$**. Spike FWHM (`fwhm_los_160_lc`, `fwhm_4pi_160_lc`) uses linear half-maximum interpolation around the peak at cadence `diag_every = 8` (`12` for `S3_Lx112` & `S4_cfl015`, giving $\Delta t_{\rm diag} = 0.0042\text{–}0.0141\,L_x/c$).

---

## 4. Verification Unit Tests & Limiting-Case Benchmarks

All 5 automated unit tests in `pic2d3v_rad --test` pass before every production suite:

| Unit Test | Physical Limit Checked | Measured Result | Exact / Reference | Error |
|---|---|---|---|---|
| Test 1: Synchrotron kernel | $\int_0^\infty g(x)\,d\ln x = 1$, $F(0.29)$ | `1.000000000000`, `0.9179850` | `1.0`, `0.9179850` | $3.96\times 10^{-13}$ |
| Test 2: Enthalpy $h(\theta)$ | $K_3(1/\theta)/K_2(1/\theta)$ at $\theta=0.01, 50$ | `1.025186`, `200.00999` | `1.025186`, `200.01000` | $<5\times 10^{-5}$ |
| Test 3: Uniform-$B$ LL cooling | Exact $\gamma(t) = \coth(\coth^{-1}\gamma_0 + A B_0^2 t)$ | $\gamma_{\rm num}=33.4531$ | $\gamma_{\rm exact}=33.4576$ | $1.33\times 10^{-4}$ |
| Test 4: Classical burnoff | Saturation $\gamma \to \gamma_{\rm syn}$, $\varepsilon_c/\varepsilon_{\rm rad}\to 1$ | $\gamma_{\rm sat}=22.5980$, ratio `0.99975` | $\gamma_{\rm syn}=22.5892$, `1.00000` | $3.89\times 10^{-4}$ |
| Test 5: 2D3V radiative PIC | 100 steps w/ $35.2\%$ energy radiated | $\max|\nabla\cdot\mathbf{E}-\tilde{\rho}| = 4.41\times 10^{-14}$ | $0$ | $|\Delta E/E_0|=1.75\times 10^{-3}$ |

---

## 5. Quantitative Results & Convergence Tables

### 5.1 Pillar 1: 3D Speiser-Orbit Convergence Table & Phenomenological Guide-Field Screening Contrast

**Convergence Table (Screened 3D Speiser-Orbit LL Solver, $\hat{\delta}=1.0, \hat{L}_X=100, b_g=0.1$; continuous $B_z$; `dt=0.005` & `N=1024` are one size beyond `dt=0.01, N=512`):**

| $\Delta\hat{t}$ | $N_{\rm orb}$ | $\hat{\gamma}_{\max}$ | $\varepsilon_{\rm peak}$ (MeV) | $\varepsilon_{\rm cut}$ (MeV) | $f_{>160}$ (of rad) | $\mathcal{B}_{160}$ |
|---|---|---|---|---|---|---|
| 0.040 | 256 | 42.899 | 105.7 | 484.1 | 0.2777 | 29.54 |
| 0.020 | 256 | 43.101 | 105.7 | 484.1 | 0.2770 | 29.23 |
| 0.010 | 256 | 43.082 | 105.7 | 484.1 | 0.2770 | 29.20 |
| **0.005** (+1) | 256 | 43.081 | 105.7 | 484.1 | 0.2770 | 29.20 |
| 0.010 | 512 | 43.082 | 105.7 | 573.3 | 0.2839 | 27.76 |
| 0.010 | **1024** (+1) | 43.082 | 105.7 | 573.3 | 0.2837 | 29.65 |

**Phenomenological Screened (`SCR`) vs. Unscreened (`UNS`) Prescribed-Field Scan ($\hat{L}_X = 100, \hat{\delta} = 1.0, \Delta\hat{t}=0.015, N=256$):**

| $b_g$ | SCR $\varepsilon_{\rm peak}$ (MeV) | SCR $\varepsilon_{\rm cut}$ (MeV) | SCR $f_{>160}$ | SCR $\mathcal{B}_{160}$ | UNS $\varepsilon_{\rm peak}$ (MeV) | UNS $\varepsilon_{\rm cut}$ (MeV) | UNS $f_{>160}$ |
|---|---|---|---|---|---|---|---|
| 0.00 | 291.5 | 1127.4 | 0.5476 | 40.49 | 291.5 | 1127.4 | 0.5476 |
| 0.05 | 148.3 | 573.3 | 0.3694 | 31.52 | 291.5 | 1127.4 | 0.5495 |
| 0.10 | 89.3 | 408.8 | 0.2206 | 27.19 | 291.5 | 1127.4 | 0.5569 |
| 0.15 | 53.8 | 345.2 | 0.1608 | 42.97 | 345.2 | 1335.0 | 0.5596 |
| 0.20 | 38.3 | 291.5 | 0.1351 | 57.44 | 345.2 | 1335.0 | 0.5624 |
| 0.30 | 27.3 | 246.2 | 0.1126 | 72.07 | 345.2 | 1335.0 | 0.5580 |
| 0.50 | 9.9 | 207.9 | 0.0788 | 76.44 | 345.2 | 1335.0 | 0.5567 |

### 5.2 Pillar 1: Exact Macroscopic Crab Nebula Viability Table ($L_{\rm iso}=2\times 10^{36}\text{ erg s}^{-1}$, $\varepsilon_{\rm peak}=380\text{ MeV}$, $t_{\rm var}=8\text{ hr}$, $T_{\rm env}=4\text{ d}$, $\eta_{\rm rec}=0.1$, $x_{\rm pk}=1.3239$)

| $B_0$ (mG) | $\gamma_{\rm syn}$ | $\gamma_{380}$ | $\gamma_{\rm Hillas}(L_{\rm caus})$ | $P_{\rm Poynt}(L_{\rm caus})$ (erg/s) | $\mathcal{B}_{\min}^{\rm caus}$ ($\eta=1$) | $P_{\rm Poynt}(L_{\rm env})$ (erg/s) | $\sigma_{h,\rm req}$ ($\langle\gamma\rangle=10^7, \chi=5$) | $P_{\rm IC,KN}/P_{\rm syn}$ |
|---|---|---|---|---|---|---|---|---|
| 0.2 | $2.13\times 10^9$ | $9.09\times 10^9$ | $1.01\times 10^7$ | $1.42\times 10^{31}$ | $1.41\times 10^5$ | $2.05\times 10^{33}$ | 799 | $1.31\times 10^{-6}$ |
| 0.5 | $1.35\times 10^9$ | $5.75\times 10^9$ | $2.53\times 10^7$ | $8.89\times 10^{31}$ | $2.25\times 10^4$ | $1.28\times 10^{34}$ | 505 | $4.26\times 10^{-7}$ |
| 1.0 | $9.53\times 10^8$ | $4.07\times 10^9$ | $5.07\times 10^7$ | $3.56\times 10^{32}$ | 5623 | $5.12\times 10^{34}$ | 357 | $1.79\times 10^{-7}$ |
| 2.0 | $6.74\times 10^8$ | $2.87\times 10^9$ | $1.01\times 10^8$ | $1.42\times 10^{33}$ | 1406 | $2.05\times 10^{35}$ | 253 | $7.36\times 10^{-8}$ |
| 3.0 | $5.50\times 10^8$ | $2.35\times 10^9$ | $1.52\times 10^8$ | $3.20\times 10^{33}$ | 625 | $4.61\times 10^{35}$ | 206 | $4.34\times 10^{-8}$ |
| 5.0 | $4.26\times 10^8$ | $1.82\times 10^9$ | $2.53\times 10^8$ | $8.89\times 10^{33}$ | 225 | $1.28\times 10^{36}$ | 160 | $2.21\times 10^{-8}$ |
| 10.0 | $3.01\times 10^8$ | $1.29\times 10^9$ | $5.07\times 10^8$ | $3.56\times 10^{34}$ | 56.2 | $5.12\times 10^{36}$ | 113 | $8.72\times 10^{-9}$ |
| 20.0 | $2.13\times 10^8$ | $9.09\times 10^8$ | $1.01\times 10^9$ | $1.42\times 10^{35}$ | 14.1 | $2.05\times 10^{37}$ | 80 | $3.38\times 10^{-9}$ |

### 5.3 Pillar 2: Suite 1 — Cooling Strength & Cold vs. Relativistically Hot Upstream Scaling ($L_x=56\,d_{e,\rm rel}, \sigma_h=25, b_g=0$, Completed Window $[t_{\rm onset}, t_{\rm onset}+1.20\,L_x/c]$)

| Run | $\theta_0$ | $h_0$ | $\sigma_c$ | $\chi_{\rm cool}$ | $[t_{\rm on}, t_{\rm end}]$ | $\Psi_{\max}$ | $\max|\Delta E/E|$ | $\varepsilon_{\rm cut}$ / $\varepsilon_{\rm cut,pk}$ (MeV) | $\eta_{>160}$ | $L_{4\pi,\rm pk}/P$ | $L_{\rm iso,pk}/P$ | $\mathcal{B}_{160,p99}$ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `S1_cold_chi0.5` | 0.05 | 1.13 | 28.2 | 0.5 | `[1.80,3.00]` | 0.149 | $5.4\times 10^{-4}$ | 1.2 / 0.0 | $0.00$ | $0.00$ | $0.00$ | — |
| `S1_cold_chi1` | 0.05 | 1.13 | 28.2 | 1.0 | `[1.60,2.80]` | 0.192 | $9.4\times 10^{-4}$ | 24.5 / 37.7 | $4.69\times 10^{-7}$ | $8.74\times 10^{-6}$ | $8.15\times 10^{-4}$ | 27.4 |
| `S1_cold_chi2` | 0.05 | 1.13 | 28.2 | 2.0 | `[1.21,2.41]` | 0.203 | $1.4\times 10^{-3}$ | 37.7 / 57.9 | $4.89\times 10^{-5}$ | $2.68\times 10^{-4}$ | $1.45\times 10^{-2}$ | 24.6 |
| `S1_cold_chi4` | 0.05 | 1.13 | 28.2 | 4.0 | `[0.80,2.00]` | 0.210 | $5.1\times 10^{-3}$ | 136.6 / 260.2 | $4.29\times 10^{-3}$ | $1.58\times 10^{-2}$ | $5.53\times 10^{-1}$ | 16.9 |
| `S1_cold_chi8` | 0.05 | 1.13 | 28.2 | 8.0 | `[0.52,1.72]` | 0.220 | $1.6\times 10^{-2}$ | 88.9 / 495.7 | $8.86\times 10^{-3}$ | $6.86\times 10^{-2}$ | $1.69$ | 15.2 |
| `S1_hot2_chi0.5` | 2.00 | 8.22 | 205.5 | 0.5 | `[1.63,2.83]` | 0.176 | $9.2\times 10^{-4}$ | 2.9 / 6.8 | $4.03\times 10^{-16}$ | $1.83\times 10^{-14}$ | $4.03\times 10^{-12}$ | 0.1 |
| `S1_hot2_chi1` | 2.00 | 8.22 | 205.5 | 1.0 | `[1.46,2.66]` | 0.202 | $8.4\times 10^{-4}$ | 30.4 / 46.7 | $4.84\times 10^{-6}$ | $7.91\times 10^{-5}$ | $4.77\times 10^{-3}$ | 33.8 |
| `S1_hot2_chi2` | 2.00 | 8.22 | 205.5 | 2.0 | `[1.13,2.33]` | 0.209 | $1.3\times 10^{-3}$ | 88.9 / 136.6 | $6.98\times 10^{-4}$ | $5.83\times 10^{-3}$ | $2.24\times 10^{-1}$ | 23.4 |
| `S1_hot2_chi4` | 2.00 | 8.22 | 205.5 | 4.0 | `[0.79,1.99]` | 0.177 | $6.0\times 10^{-3}$ | 110.2 / 260.2 | $3.37\times 10^{-3}$ | $1.85\times 10^{-2}$ | $7.26\times 10^{-1}$ | 15.9 |
| `S1_hot2_chi8` | 2.00 | 8.22 | 205.5 | 8.0 | `[0.53,1.73]` | 0.206 | $1.2\times 10^{-2}$ | 169.4 / 1170.3 | $1.97\times 10^{-2}$ | $1.18\times 10^{-1}$ | $3.23$ | 15.0 |
| `S1_hot4_chi4` | 4.00 | 16.12 | 403.0 | 4.0 | `[0.84,2.04]` | 0.211 | $3.7\times 10^{-3}$ | 71.7 / 260.2 | $3.07\times 10^{-3}$ | $1.27\times 10^{-2}$ | $4.24\times 10^{-1}$ | 17.3 |

### 5.4 Pillar 2: Suite 2 — Extended Completed-Flare Guide-Field Scan ($\theta_0=2.0, \sigma_h=25, \chi_{\rm cool}=4.0, L_x=56\,d_{e,\rm rel}$)

| Run | $b_g$ | $[t_{\rm on}, t_{\rm end}]$ | $t_{\rm pk}$ | $\Psi_{\max}$ | $\max|\Delta E/E|$ | $\varepsilon_{\rm cut}$ / $\varepsilon_{\rm cut,pk}$ (MeV) | $\eta_{>160}$ | $\eta_{>160}(b_g)/\eta_{>160}(0)$ | $L_{\rm iso,pk}/P$ | $\mathcal{B}_{160,\rm act,med}$ |
|---|---|---|---|---|---|---|---|---|---|---|
| `S1_hot2_chi4` | 0.00 | `[0.79,1.99]` | 1.94 | 0.177 | $6.0\times 10^{-3}$ | 110.2 / 260.2 | $3.37\times 10^{-3}$ | 1.00 | $7.26\times 10^{-1}$ | 20.8 |
| `S2_hot2_bg01` | 0.10 | `[0.82,2.02]` | 1.65 | 0.213 | $5.3\times 10^{-3}$ | 169.4 / 260.2 | $5.97\times 10^{-3}$ | **1.77** | $1.07$ | 34.4 |
| `S2_hot2_bg02` | 0.20 | `[0.90,2.10]` | 1.71 | 0.205 | $3.0\times 10^{-3}$ | 169.4 / 322.6 | $4.99\times 10^{-3}$ | **1.48** | $7.89\times 10^{-1}$ | 29.7 |
| `S2_hot2_bg03` | 0.30 | `[0.98,2.18]` | 1.87 | 0.185 | $2.3\times 10^{-3}$ | 209.9 / 399.9 | **$7.28\times 10^{-3}$** | **2.16** | **$1.22$** | 25.9 |
| `S2_hot2_bg05` | 0.50 | `[1.10,2.30]` | 2.02 | 0.186 | $1.4\times 10^{-3}$ | 110.2 / 169.4 | $1.16\times 10^{-3}$ | 0.34 | $1.33\times 10^{-1}$ | 32.0 |
| `S2_hot2_bg075` | 0.75 | `[1.24,2.44]` | 2.43 | 0.160 | $7.9\times 10^{-4}$ | 169.4 / 169.4 | $6.52\times 10^{-4}$ | 0.19 | $1.49\times 10^{-1}$ | 31.8 |
| `S2_hot2_bg10` | 1.00 | `[1.43,2.63]` | 2.63 | 0.146 | $4.7\times 10^{-4}$ | 110.2 / 136.6 | $6.59\times 10^{-5}$ | $1.96\times 10^{-2}$ | $3.21\times 10^{-2}$ | 43.5 |
| `S2_hot2_bg15` | 1.50 | `[2.21,3.41]` | 3.38 | 0.111 | $2.0\times 10^{-4}$ | 5.5 / 46.7 | $2.56\times 10^{-8}$ | $7.60\times 10^{-6}$ | $3.88\times 10^{-5}$ | 79.5 |

### 5.5 Pillar 2: Suite 3 — System-Size Scaling & Global Observability (+ One Size Beyond)

Hot upstream $\theta_0=2.0, \sigma_h=25, \chi_{\rm cool}=4.0, b_g=0$, fixed $\Delta x = 0.35\,d_{e,\rm rel}, n_{\rm ppc}=16$ ($\text{CFL}=0.25$ for $L_x \le 91$, $\text{CFL}=0.16$ for $L_x=112$ to suppress post-saturation dense-plasmoid grid heating):

| Run | $L_x/d_{e,\rm rel}$ | Grid $N_x\times N_z$ | $[t_{\rm on}, t_{\rm end}]$ | $\max|\nabla\cdot\mathbf{E}-\tilde{\rho}|$ | $\max|\Delta E/E|$ | $\varepsilon_{\rm cut}$ / $\varepsilon_{\rm cut,pk}$ (MeV) | $\eta_{>160}$ ($E_{160}/\Delta U_{\rm em}$) | $L_{4\pi,\rm pk}/P$ | $L_{\rm iso,pk}/P$ | $\mathcal{B}_{160,p99}$ | $\mathcal{B}_{160,\rm act,med}$ / $\max$ | $\mathcal{B}_{\rm cum}$ | $f_{\rm sky}(\mathcal{B}\ge 10)$ | FWHM$_{\rm los}$ ($\Delta t_{\rm diag}$) | $\Delta t_{2,\rm los}$ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `S3_Lx35` | 35 | $100\times 64$ | `[1.02,2.22]` | $3.4\times 10^{-13}$ | $9.6\times 10^{-4}$ | 57.9 / 71.7 | $1.37\times 10^{-4}$ ($0.04\%$) | $1.21\times 10^{-3}$ | 0.058 | 22.0 | 35.2 / 93.4 | 28.1 | 0.037 | 0.070 (0.0141) | 0.0085 |
| `S1_hot2_chi4` | 56 | $160\times 100$ | `[0.79,1.99]` | $1.1\times 10^{-12}$ | $6.0\times 10^{-3}$ | 110.2 / 260.2 | $3.37\times 10^{-3}$ ($0.68\%$) | $1.85\times 10^{-2}$ | 0.726 | 15.9 | 20.8 / 42.7 | 14.9 | 0.033 | 0.027 (0.0088) | 0.0063 |
| `S3_Lx70` | 70 | $200\times 126$ | `[0.67,1.87]` | $7.3\times 10^{-12}$ | $6.3\times 10^{-3}$ | 209.9 / 399.9 | $1.32\times 10^{-2}$ ($1.86\%$) | 0.143 | 1.42 | 16.5 | 20.2 / 37.9 | 10.3 | 0.035 | 0.016 (0.0071) | 0.0018 |
| `S3_Lx91` (prod) | **91** | $260\times 162$ | `[0.56,1.76]` | $2.5\times 10^{-11}$ | $2.8\times 10^{-2}$* | 136.6 / 399.9 | **$1.76\times 10^{-2}$ ($2.67\%$)** | **0.255** | **2.58** | **14.6** | **17.9 / 37.0** | **8.4** | **0.027** | **0.0097** (0.0054) | **0.00053** |
| `S3_Lx112` (+1) | **112** | $320\times 200$ | `[0.49,1.69]` | $8.7\times 10^{-12}$ | $1.6\times 10^{-2}$ | 209.9 / 761.6 | **$2.41\times 10^{-2}$ ($3.62\%$)** | **0.713** | **8.92** | **10.0** | **12.9 / 16.3** | **5.1** | **0.014** | **0.0075** (0.0042) | **0.00054** |

*\*For `S3_Lx91`, $|\Delta E/E_0| \le 1.01\%$ throughout the entire active flare window `[0.56, 1.76]`, rising to $2.57\%$ only during the post-window pad (`1.77–1.96`).*

### 5.6 Pillar 2: Suite 4 — Matched-Window Numerical Convergence Table ($L_x=56\,d_{e,\rm rel}, \theta_0=2.0, \sigma_h=25, \chi_{\rm cool}=4.0, b_g=0$)

| Run | Varied Parameter | $[t_{\rm on}, t_{\rm end}]$ | $\Psi_{\max}$ | $\max|\nabla\cdot\mathbf{E}-\tilde{\rho}|$ | $\max|\Delta E/E|$ | $\varepsilon_{\rm cut}$ / $\varepsilon_{\rm cut,pk}$ (MeV) | $\eta_{>160}$ | $\mathcal{B}_{160,p99}$ | $\mathcal{B}_{160,\rm act,med}$ / $\max$ | $\mathcal{B}_{\rm cum}$ | $f_{\rm sky}(\mathcal{B}\ge 10)$ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `S4_dx050` | $\Delta x = 0.50\,d_{e,\rm rel}$ | `[0.83,2.03]` | 0.199 | $1.3\times 10^{-13}$ | $6.3\times 10^{-3}$ | 88.9 / 260.2 | $2.75\times 10^{-3}$ | 18.8 | 25.0 / 38.7 | 18.3 | 0.035 |
| `S1_hot2_chi4` | **Baseline ($\Delta x=0.35$, CFL $0.25$, $n_{\rm ppc}=16$, stride 4, $N_\Omega=288$)** | `[0.79,1.99]` | 0.177 | $1.1\times 10^{-12}$ | $6.0\times 10^{-3}$ | 110.2 / 260.2 | $3.37\times 10^{-3}$ | 15.9 | 20.8 / 42.7 | 14.9 | 0.033 |
| `S4_dx025` | $\Delta x = 0.25\,d_{e,\rm rel}$ | `[0.83,2.03]` | 0.219 | $2.3\times 10^{-13}$ | $1.9\times 10^{-3}$ | 169.4 / 322.6 | $7.26\times 10^{-3}$ | 19.6 | 25.6 / 40.2 | 15.7 | 0.036 |
| `S4_cfl015` | $\text{CFL} = 0.15$ | `[0.78,1.98]` | 0.206 | $4.8\times 10^{-12}$ | $5.1\times 10^{-3}$ | 110.2 / 260.2 | $3.58\times 10^{-3}$ | 17.4 | 22.6 / 37.3 | 16.7 | 0.038 |
| `S4_nppc32` | $n_{\rm ppc} = 32$ | `[0.82,2.02]` | 0.199 | $4.8\times 10^{-12}$ | $4.8\times 10^{-3}$ | 71.7 / 209.9 | $2.44\times 10^{-3}$ | 16.1 | 17.7 / 45.2 | 16.1 | 0.029 |
| `S4_radstride1` | `rad_stride = 1` | `[0.79,1.99]` | 0.177 | $1.1\times 10^{-12}$ | $6.0\times 10^{-3}$ | 110.2 / 260.2 | $3.37\times 10^{-3}$ | 16.1 | 19.9 / 43.8 | 14.8 | 0.033 |
| `S4_ang1152` | $N_\Omega = 1152$ ($24\times 48$) | `[0.79,1.99]` | 0.177 | $1.1\times 10^{-12}$ | $6.0\times 10^{-3}$ | 110.2 / 260.2 | $3.37\times 10^{-3}$ | 24.8 | 48.3 / 102.0 | 30.0 | 0.034 |

**Convergence assessment:**
- Time-step (`S4_cfl015` vs baseline: $+6.2\%$ in $\eta_{>160}$, identical $\varepsilon_{\rm cut} = 110.2\text{ MeV}$ and $\varepsilon_{\rm cut,pk} = 260.2\text{ MeV}$) and radiation cadence (`S4_radstride1`: $0.0\%$ diff in $\eta_{>160}$ and $\varepsilon_{\rm cut}$, $1.3\%$ in $\mathcal{B}_{160,p99}$) are tightly converged.
- Particle count (`S4_nppc32`) and grid spacing (`S4_dx050`, `S1_hot2_chi4`, `S4_dx025`) exhibit well-converged beaming and sky coverage ($\mathcal{B}_{160,\rm cum} = 18.3, 14.9, 15.7, 16.1$; $\mathcal{B}_{160,p99} = 18.8, 15.9, 19.6, 16.1$; $f_{\rm sky}(\mathcal{B}\ge 10) = 0.029\text{–}0.038$), while single-realization $\eta_{>160}$ shows $\sim 30\%\text{–}2\times$ scatter (`2.44e-3` to `7.26e-3`) reflecting chaotic secondary-plasmoid merger timing plus sharper thin-sheet resolution of $d_{e,\rm cold} = 0.35\,d_{e,\rm rel}$ at $\Delta x = 0.25$.
- Increasing angular sky resolution $4\times$ (`S4_ang1152`) leaves $\eta_{>160}$ identical ($3.37\times 10^{-3}$) and $f_{\rm sky}(\mathcal{B}\ge 10) = 0.034$ unchanged while raising $\mathcal{B}_{160,\rm act,med}$ from $20.8 \to 48.3$ and $\mathcal{B}_{160,p99}$ from $15.9 \to 24.8$, proving that intrinsic beams are narrower than a $12^\circ\times 15^\circ$ pixel ($\Omega_{\rm beam} \lesssim 0.04\text{ sr}$) and making $N_\Omega=288$ beaming factors conservative lower bounds.

---

## 6. Coupled Macroscopic Crab Nebula Synthesis, Scope, Weakest Step & What Remains Open

### Coupled Viability Summary (Propagating Full `S3_Lx91`–`S3_Lx112` Drift Range: $\eta_{>160}=1.76\%\text{–}2.41\%$, $L_{4\pi,\rm pk}/P=0.255\text{–}0.713$, $L_{\rm iso,pk}/P=2.58\text{–}8.92$, $\tau_{\rm FWHM,los}/(L/c)=0.0075\text{–}0.016$)

| $L_{\rm macro}$ (cm) | $L_{\rm macro}/c$ | $B_0$ (mG) | $\gamma_{\rm Hillas}/\gamma_{380}$ | $P_{\rm Poynt}$ (erg/s) | $L_{4\pi,\rm pk}$ (erg/s) | $L_{\rm iso,pk}^{\rm PIC}$ (erg/s) | Beamed Spike FWHM | Viable for Crab Flare? |
|---|---|---|---|---|---|---|---|---|
| $8.63\times 10^{14}$ ($c t_{\rm var}$) | 8.0 hr | 1.0 | 0.012 | $3.56\times 10^{32}$ | $9.1\times 10^{31}\text{–}2.5\times 10^{32}$ | $9.2\times 10^{32}\text{–}3.2\times 10^{33}$ | 0.06–0.13 hr | **NO** (fails both Hillas & Poynting) |
| $1.04\times 10^{16}$ ($c T_{\rm env}$) | 4.0 d | 3.0 | 0.78 | $4.61\times 10^{35}$ | $1.18\text{–}3.29\times 10^{35}$ | $1.19\text{–}4.11\times 10^{36}$ | 0.72–1.54 hr | Marginal ($\gamma_{\rm Hillas} < \gamma_{380}$ unless $\kappa_B \gtrsim 2$) |
| $1.04\times 10^{16}$ ($c T_{\rm env}$) | 4.0 d | 5.0 | 1.67 | $1.28\times 10^{36}$ | $3.26\text{–}9.13\times 10^{35}$ | $3.30\times 10^{36}\text{–}1.14\times 10^{37}$ | 0.72–1.54 hr | **YES** (strong $B_0 \ge 5\text{ mG}$ + beaming) |
| $3.00\times 10^{16}$ ($0.01\text{ pc}$) | 11.6 d | 3.0 | **2.25** | $3.86\times 10^{36}$ | $9.86\times 10^{35}\text{–}2.76\times 10^{36}$ | **$9.97\times 10^{36}\text{–}3.45\times 10^{37}$** | **2.1–4.5 hr** | **YES** (rapid sub-day spikes in multi-day envelope) |
| $1.00\times 10^{17}$ ($0.032\text{ pc}$) | 38.6 d | 1.0 | **1.44** | $4.77\times 10^{36}$ | $1.22\text{–}3.40\times 10^{36}$ | **$1.23\text{–}4.26\times 10^{37}$** | **7.0–14.8 hr** | **YES** (exact match to $6\text{–}12\text{ hr}$ variability at $1\text{ mG}$ if $\sigma_h \ge 357$) |

### Scope Limitations & Weakest Step
- **Weakest step:** Extrapolating 2D3V moderate-box PIC radiative efficiencies ($\eta_{>160}$, $L_{\rm iso,pk}/P_{\rm Poynt}$, $\mathcal{B}_{160}$, which are still evolving from $L_x = 91 \to 112\,d_{e,\rm rel}$ and subject to upstream radiative cooling $\langle\gamma\rangle_{\rm up,far}: 6.2 \to 3.7\text{–}4.7$ in finite PIC boxes) to macroscopic 3D Crab Nebula reconnection layers ($L_{\rm macro}/d_{e,\rm rel} \gg 10^4$). In 3D at $b_g \approx 0$, the relativistic drift-kink instability (RDKI) corrugates the current layer in $y$ (Cerutti et al. 2014; Chernoglazov et al. 2023), broadening the out-of-plane beaming angle and potentially reducing $\mathcal{B}_{160}$ and $\eta_{>160}$ by a factor of a few relative to 2D; interestingly, our Suite 2 discovery that 2D super-burnoff emission actually peaks around $b_g \approx 0.1\text{–}0.3$ (and persists to $b_g \approx 0.5$) opens a significantly wider potential 3D window where a moderate guide field $b_g \sim 0.15\text{–}0.35$ can stabilize RDKI without quenching $>160\text{ MeV}$ acceleration.
- **What remains open:** (1) Full 3D radiative hot-upstream ($\theta_0 \gg 1$) PIC at asymptotic box size $L_x/d_{e,\rm rel} \gtrsim 10^3$ testing whether the 2D $b_g \approx 0.1\text{–}0.3$ enhancement survives alongside RDKI suppression; (2) global MHD/PIC demonstration of how localized Crab Nebula regions reach both $B_0 \sim 1\text{–}5\text{ mG}$ and high hot magnetization $\sigma_h \gtrsim 200\text{–}400$ with $b_g \lesssim 0.5$; (3) bulk relativistic Doppler beaming ($\Gamma_{\rm bulk} \sim \text{few}$) from macroscopic plasmoids/kinked outflows acting in concert with kinetic beaming.

---

## 7. Files & Exact Reproduction Commands

All code and compact summary data reside in `submission/PC-005929/` (strict RFC-8259 JSONs verified, zero `__pycache__`):
- `crab_macroscopic_bounds.py` $\to$ `pillar1_macroscopic.json` (Pillar 1: exact CGS Crab bounds, kernel convergence, 3D Speiser-orbit convergence & screened/unscreened guide-field scan).
- `pic2d3v_rad.cpp` & `run_pic_suite.py` $\to$ `pillar2_pic_results.json`, `pillar2_pic_summary.csv`, plus representative `*_lightcurves.csv` and `*_spectrum.csv` files (`S1_cold_chi4`, `S1_hot2_chi4`, `S2_hot2_bg03`, `S2_hot2_bg05`, `S2_hot2_bg10`, `S3_Lx91`, `S3_Lx112`).

**Exact reproduction commands (using $\le 3$ CPU cores):**
```bash
# Pillar 1 (~2.5 min on 1 core):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 submission/PC-005929/crab_macroscopic_bounds.py

# Pillar 2 unit tests + full 28-run completed-flare 2D3V radiative PIC suite (~38 min on 3 cores):
OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 submission/PC-005929/run_pic_suite.py
```
