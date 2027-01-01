# Solution to PC-005929: Extreme Particle Acceleration Beyond the Synchrotron Burnoff Limit and Its Global Observability in Relativistic Reconnection

## 1. Executive Summary & Main Quantitative Claims

We quantify the macroscopic viability bounds, hot-upstream strong-cooling threshold, guide-field dependence, and finite-box kinetic-beaming observability of Crab Nebula super-burnoff ($>160\text{ MeV}$) gamma-ray flares powered by relativistic pair-plasma reconnection via two coupled, independently verified pillars:
1. **Pillar 1 (Exact Macroscopic Crab Nebula Viability Bounds & Converged 3D Landau–Lifshitz Speiser-Orbit Radiative Transport)** at true Crab Nebula scales ($\gamma_{\rm syn} \sim 2\times 10^8\text{–}2\times 10^9$, $B_0 \in [0.2, 20]\text{ mG}$), using exact CGS constants, exact relativistic Maxwell–Jüttner enthalpy $h_0 = K_3(1/\theta_0)/K_2(1/\theta_0)$, exact Bessel $K_{5/3}$ synchrotron emissivity kernel $F(x)$ (quadrature normalization error $3.95\times 10^{-13}$), and exact Klein–Nishina inverse-Compton suppression.
2. **Pillar 2 (First-Principles 2D3V Radiative Relativistic Pair-Plasma PIC Suite)** (`42` completed-flare production, convergence, and multi-seed runs: `28` runs in Suites 1–4 plus `14` runs in Suite 5 — `12` matched-resolution $\Delta x = 0.25\,d_{e,\rm rel}$, $\text{CFL} = 0.25$ multi-seed runs and `2` second-seed $\Delta x = 0.35$ strong-$b_g$ quenching checks; exact Esirkepov charge-conserving current deposition with $\max|\nabla\cdot\mathbf{E}-\tilde{\rho}| \le 2.5\times 10^{-11}$, Vranic–Landau–Lifshitz radiation reaction with $\max|\Delta E/E_0| \le 1.6\%$ across 41/42 runs and $2.8\%$ on `S3_Lx91` post-window pad [$1.01\%$ inside its active window], exact vector-potential reconnected flux $\Psi = \max_x A_y - \min_x A_y \in [0.111, 0.227]\,B_0 L_x < 0.3125\,B_0 L_x$, and on-the-fly sub-step-consistent energy- and angle-resolved synchrotron spectra integrated strictly above $\varepsilon = 160.0\text{ MeV}$ via exact boundary-bin fractional weighting over $48$ log-energy bins $\times 288$–$1152$ equal-solid-angle sky pixels). Every run is integrated past nonlinear onset ($\Delta\Psi/(B_0 L_x) = 0.020$) through a fixed-duration **onset-aligned completed-flare window** $[t_{\rm onset}, t_{\rm onset} + 1.20\,L_x/c]$ plus a $0.20\,L_x/c$ post-window pad (`win_completed = true` on all `42/42` runs).

### Concrete Claims (Strictly Within Proven/Computed Scope)

1. **Double No-Go Theorem for Unbeamed Causal-Scale Crab Reconnection (Exact Analytical + CGS Bounds):**
   For a benchmark bright Crab Nebula flare with isotropic-equivalent $>160\text{ MeV}$ luminosity $L_{\rm flare,iso} = 2\times 10^{36}\text{ erg s}^{-1}$, $\nu F_\nu$ peak $\varepsilon_{\rm peak} = 380\text{ MeV}$ ($\varepsilon_{\rm syn,0} \equiv \frac{9}{4\alpha_F}m_e c^2 = 157.56\text{ MeV}$, $\varepsilon_{\rm rad} \equiv \eta_{\rm rec}\varepsilon_{\rm syn,0} = 15.76\,(\eta_{\rm rec}/0.1)\text{ MeV}$), and rapid variability timescale $t_{\rm var} = 8\text{ hr}$ ($L_{\rm caus} = c t_{\rm var} = 8.634\times 10^{14}\text{ cm}$), a stationary, unbeamed ($\mathcal{B}=1$) square reconnection sheet of causal size $L = W = c t_{\rm var}$ fails **two independent physical bounds** at canonical Crab Nebula fields ($B_0 \lesssim 5\text{ mG}$):
   - **Hillas Voltage–Causality Bound:** Achieving $\gamma_{380}(B_0) = 4.066\times 10^9\,(B_0/1\text{ mG})^{-1/2}$ (using lookup-table $\nu F_\nu$ synchrotron peak $x_{\rm pk} = 1.3239$, within $0.3\%$ of exact $1.3282$) requires $\gamma_{\rm Hillas}(L_{\rm caus}) = e \eta_{\rm rec} B_0 c t_{\rm var}/(m_e c^2) \ge \gamma_{380}(B_0)$, giving
     $$B_0 \ge 18.61\text{ mG}\left(\frac{\eta_{\rm rec}}{0.1}\right)^{-2/3}\left(\frac{t_{\rm var}}{8\text{ hr}}\right)^{-2/3}\left(\frac{\varepsilon_{\rm peak}}{380\text{ MeV}}\right)^{1/3}.$$
     Plasmoid magnetic compression $B_{\rm emit} = \kappa_B B_0$ relaxes this Hillas floor only weakly as $\kappa_B^{-1/3}$ ($\sim 30\%$ relaxation to $12.9\text{ mG}$ for $\kappa_B = 3$), still far above canonical $1\text{–}3\text{ mG}$ nebular fields. At $B_0 = 1\text{ mG}$ ($\kappa_B=1$), $\gamma_{\rm Hillas}(L_{\rm caus})/\gamma_{380} = 0.0125$ ($0.065$ at $3\text{ mG}$).
   - **Poynting Luminosity–Causality Bound:** Balancing $P_{\rm Poynt} = (\eta_{\rm rec} c / 2\pi) B_0^2 L_{\rm caus}^2$ against $L_{\rm flare,iso}$ without beaming requires
     $$B_0 \ge 74.99\text{ mG}\,\eta_{>160}^{-1/2}\left(\frac{\eta_{\rm rec}}{0.1}\right)^{-1/2}\left(\frac{L_{\rm flare,iso}}{2\times 10^{36}\text{ erg/s}}\right)^{1/2}\left(\frac{t_{\rm var}}{8\text{ hr}}\right)^{-1}.$$
     Even at $100\%$ radiative conversion ($\eta_{>160}=1$), $B_0 \ge 75.0\text{ mG}$; if the finite-box efficiencies from our largest PIC runs (`S3_Lx91`, `S3_Lx112`, $\eta_{>160} = 0.0176\text{–}0.0241$, instantaneous angle-integrated peak $L_{4\pi,\rm pk}/P_{\rm Poynt} = 0.255\text{–}0.713$) were applied to a causal sheet, an unbeamed layer would require $B_0 \ge 483\text{–}565\text{ mG}$ time-averaged ($89\text{–}148\text{ mG}$ even at instantaneous $4\pi$ peak).
   - **Exact Klein–Nishina TeV IC Suppression:** At $\gamma_{380}(B_0)$, scattering off Crab ambient photons (CMB + 70 K FIR dust + nebular optical/IR) lies deep in the Klein–Nishina regime, giving $P_{\rm IC,KN}/P_{\rm syn} = 1.79\times 10^{-7}$ at $1\text{ mG}$ ($1.31\times 10^{-6}$ at $0.2\text{ mG}$), naturally accounting for the absence of accompanying TeV IC flares ($\Delta L_{\rm IC} \lesssim 4\times 10^{29}\text{ erg s}^{-1} \ll 10^{34}\text{ erg s}^{-1}$).

2. **Relativistically Hot-Upstream Strong-Cooling Threshold & Matched-Resolution Multi-Seed Enthalpy Test (2D3V Radiative PIC, Suites 1 & 5):**
   Building on Cerutti et al. (2013, `arXiv:1302.6247`, Sec. III), who performed radiative 2D PIC with an ultra-relativistic non-thermal ($p=2$) upstream, we scan thermal Maxwell–Jüttner upstreams across $\theta_0 \in \{0.05, 2.0, 4.0\}$ ($h_0 \in \{1.13, 8.22, 16.12\}$ at fixed hot magnetization $\sigma_h = 25$) over matched onset-aligned completed-flare windows ($[t_{\rm onset}, t_{\rm onset} + 1.20\,L_x/c]$):
   - **Matched-resolution multi-seed test at $\theta_0 = 2.0$ vs. $\theta_0 = 4.0$ (Suite 5, Section 5.7):** At strictly matched finer resolution ($N_x\times N_z = 224\times 140$, $\Delta x = 0.25\,d_{e,\rm rel}$, $\text{CFL} = 0.25$, $L_x = 56\,d_{e,\rm rel}$, $\sigma_h = 25$, $\chi_{\rm cool} = 4.0$, $b_g = 0$, 4 independent seeds `{42, 43, 44, 45}` each), $\theta_0 = 2.0$ ($h_0 = 8.22, \sigma_c = 205.5$) gives $\eta_{>160} = (4.28 \pm 2.25)\times 10^{-3}$ (median $3.93\times 10^{-3}$, geometric mean $3.84\times 10^{-3}\,\times/\div\,1.72$, range $[2.00, 7.26]\times 10^{-3}$ — a $3.64\times$ single-seed spread), while $\theta_0 = 4.0$ ($h_0 = 16.12, \sigma_c = 403.0$) gives $\eta_{>160} = (4.36 \pm 0.92)\times 10^{-3}$ (median $4.45\times 10^{-3}$, geometric mean $4.28\times 10^{-3}\,\times/\div\,1.25$, range $[3.18, 5.37]\times 10^{-3}$). The two ensembles are **statistically consistent** within the realization-to-realization scatter (mean ratio `1.02`, median ratio `1.13`, geometric mean ratio `1.12`, Welch log-$t$ $p = 0.73$, Mann–Whitney $p = 0.89$), with matching total radiative efficiency ($\eta_{\rm rad,tot} = 0.107 \pm 0.011$ vs. $0.112 \pm 0.004$) and active-flare beaming ($\mathcal{B}_{160,\rm act,med} = 25.1 \pm 0.7$ vs. $23.9 \pm 3.1$, $\mathcal{B}_{160,p99} = 19.7 \pm 1.6$ vs. $19.1 \pm 2.2$, $f_{\rm sky}(\mathcal{B}\ge 10) = 3.27\% \pm 0.32\%$ vs. $3.33\% \pm 0.28\%$). Because single-seed $\eta_{>160}$ varies by up to $3.6\times$, this confirms statistical consistency with $\chi_{\rm cool} = h_0\sigma_h/\gamma_{\rm syn}$ scaling at the ensemble level rather than precision single-run invariance.
   - **Quantitative Super-Burnoff Threshold (Suite 1):** At $\chi_{\rm cool} = 0.5$, $>160\text{ MeV}$ power is negligible ($\eta_{>160} \le 4.0\times 10^{-16}$, $\varepsilon_{\rm cut} \le 2.9\text{ MeV}$); at $\chi_{\rm cool} = 1.0$, $\eta_{>160} = 4.7\times 10^{-7}\text{–}4.8\times 10^{-6}$ ($\varepsilon_{\rm cut} \le 30.4\text{ MeV}$); at $\chi_{\rm cool} = 2.0$, $\eta_{>160} = 4.9\times 10^{-5}\text{–}7.0\times 10^{-4}$ ($\varepsilon_{\rm cut,pk} = 57.9\text{–}136.6\text{ MeV}$); substantial sustained super-burnoff emission ($\eta_{>160} \sim 2\times 10^{-3}\text{–}2.4\times 10^{-2}$, $\varepsilon_{\rm cut,pk} \ge 170\text{–}1170\text{ MeV}$) requires **$\chi_{\rm cool} = h_0 \sigma_h / \gamma_{\rm syn} \gtrsim 4\text{–}8$**. Using the exact ultrarelativistic enthalpy $h_0 \simeq 4\theta_0 = \frac{4}{3}\langle\gamma\rangle_{\rm up}$ (refining Chernoglazov et al. 2023's heuristic $h \sim \langle\gamma\rangle_{\rm up}$), sustaining Crab Nebula super-burnoff flares at $\chi_{\rm cool} \ge 5$ requires
     $$\sigma_h \ge \frac{3}{4}\,\chi_{\rm cool}\,\frac{\gamma_{\rm syn}}{\langle\gamma\rangle_{\rm up}} \approx 357\left(\frac{\chi_{\rm cool}}{5}\right)\left(\frac{B_0}{1\text{ mG}}\right)^{-1/2}\left(\frac{\langle\gamma\rangle_{\rm up}}{10^7}\right)^{-1}$$
     (dropping to $\sigma_h \ge 206$ at $B_0 = 3\text{ mG}$ and $\langle\gamma\rangle_{\rm up} = 10^7$, or $2062$ at $\langle\gamma\rangle_{\rm up} = 10^6$).
   - **Explicit upstream-cooling caveat:** In our finite-box hot PIC runs ($\sigma_h=25, \chi_{\rm cool}=4\text{–}8$), the far-upstream plasma experiences mild synchrotron cooling over the run ($\langle\gamma\rangle_{\rm up,far}: 6.2 \to 3.6\text{–}4.7$ for $\theta_0=2$ and $12.1 \to 6.5\text{–}6.8$ for $\theta_0=4$), raising the effective hot magnetization $\sigma_{h,\rm eff}$ by $\sim 1.3\text{–}1.8\times$ at fixed cold $\sigma_c$ and $\chi_{\rm cool}$, whereas in the real Crab Nebula $t_{\rm cool,up} \sim 100\text{ d} \gg L_{\rm macro}/c$.

3. **2D Guide-Field Dependence: Matched-Resolution Multi-Seed Persistence at $b_g = 0.3$ & Strong-$b_g$ Quenching (Suites 2 & 5):**
   Running all guide-field simulations cleanly past delayed tearing onset ($t_{\rm onset} = 0.79 \to 2.21\,L_x/c$) through full nonlinear reconnection separates weak-to-moderate guide-field persistence from strong-$b_g$ quenching:
   - **Matched-resolution multi-seed test of $b_g = 0.0$ vs. $b_g = 0.3$ (Suite 5, Section 5.7):** Across 4 independent seeds (`{42, 43, 44, 45}`) at strictly matched $\Delta x = 0.25\,d_{e,\rm rel}$, $\text{CFL} = 0.25$, $L_x = 56\,d_{e,\rm rel}$, $\theta_0 = 2.0$, $\chi_{\rm cool} = 4.0$, $b_g = 0.3$ yields $\eta_{>160} = \{1.003\times 10^{-2}, 2.78\times 10^{-3}, 2.45\times 10^{-3}, 3.33\times 10^{-3}\}$ — mean $(4.65 \pm 3.61)\times 10^{-3}$, median $3.06\times 10^{-3}$, geometric mean $3.88\times 10^{-3}\,\times/\div\,1.91$ (a $4.10\times$ seed-to-seed spread). Relative to the matched 4-seed $b_g = 0$ ensemble above (mean $(4.28 \pm 2.25)\times 10^{-3}$, median $3.93\times 10^{-3}$, geometric mean $3.84\times 10^{-3}\,\times/\div\,1.72$), the ratio is `1.09` (mean), `0.78` (median), and `1.01` (geometric mean), with Welch log-$t$ $p = 0.98$ and Mann–Whitney $p = 1.00$. Thus **no statistically significant enhancement of $\eta_{>160}$ at $b_g = 0.3$ over $b_g = 0$ is supported**; single-seed variations (including `2.16×` at $\Delta x = 0.35$ and `1.38×` at $\Delta x = 0.25$, seed 42) lie entirely within the factor $3.6\text{–}4.1\times$ run-to-run scatter (consistent with the factor $2\text{–}3$ scatter reported by Cerutti et al. 2013, Sec. IV.4–IV.5).
   - **Strong guide fields ($b_g \ge 1.0\text{–}1.5$) strongly quench $>160\text{ MeV}$ emission (Suite 2, $\Delta x = 0.35$, single seed):** While $>160\text{ MeV}$ efficiency remains comparable to $b_g = 0$ across $b_g \in [0, 0.3]$, guide-field magnetic tension and reduced inflow Alfvén speed $v_{A,x} \propto (1+b_g^2)^{-1/2}$ cause a steep drop at larger guide fields: in Suite 2, $\eta_{>160}$ falls to $1.16\times 10^{-3}$ ($b_g=0.5$), $6.52\times 10^{-4}$ ($b_g=0.75$), **$6.59\times 10^{-5}$ ($b_g=1.0$, $\sim 50\times$ below $b_g=0$)**, and **$2.56\times 10^{-8}$ ($b_g=1.5$, $\sim 1.3\times 10^5\times$ below $b_g=0$, $\varepsilon_{\rm cut} = 5.5\text{ MeV}$)** — orders of magnitude beyond run-to-run scatter. Pillar 1's prescribed-field 3D Speiser-orbit comparison (`SCR` vs `UNS`) serves as a phenomenological illustration of how plasma screening of $E_\parallel$ outside the diffusion region reduces parallel acceleration at large $b_g$.

4. **Finite-Box System-Size Scaling of Angle-Integrated vs. Direction-Dependent Light Curves — Macroscopic Extrapolation Not Demonstrated (Suite 3, $L_x/d_{e,\rm rel} \in \{35, 56, 70, 91, 112\}$):**
   - **Time-integrated vs. instantaneous active-flare beaming split:** Across $L_x/d_{e,\rm rel} = 35 \to 56 \to 70 \to 91 \to 112$, the **time-integrated** $>160\text{ MeV}$ beaming factor over $[t_{\rm onset}, t_{\rm onset}+1.20\,L_x/c]$ drops monotonically ($\mathcal{B}_{160,\rm cum} = 28.1 \to 14.9 \to 10.3 \to 8.4 \to 5.1$) as multi-plasmoid chains sweep beams over wider angles. **By contrast, instantaneous active-flare kinetic beaming** (computed strictly over active steps where $L_{4\pi,>160}(t) \ge 0.10\,L_{4\pi,>160,\rm peak}$ inside the onset-aligned window) **remains strong throughout this box-size range** ($\mathcal{B}_{160,\rm act,med} = 35.2 \to 20.8 \to 20.2 \to 17.9 \to 12.9$; $\mathcal{B}_{160,p99} = 22.0 \to 15.9 \to 16.5 \to 14.6 \to 10.0$ on the $N_\Omega=288$ sky grid, rising $1.56\times\text{–}2.3\times$ on a $4\times$ finer $N_\Omega=1152$ sky grid in Suite 4), with active sky-covering fraction $f_{\rm sky}(\mathcal{B}\ge 3) = 6.9\%\text{–}11.1\%$ and $f_{\rm sky}(\mathcal{B}\ge 10) = 1.4\%\text{–}3.7\%$.
   - **Finite-box peak luminosities & kinetic-scale spike widths:** Across our two largest boxes (`S3_Lx91`, `S3_Lx112`, both cleanly conserved with $\max|\nabla\cdot\mathbf{E}-\tilde{\rho}| \le 2.5\times 10^{-11}$ and `S3_Lx112` at $\text{CFL}=0.16$ having $\max|\Delta E/E_0| = 1.6\%$), $\eta_{>160} = 1.76\%\text{–}2.41\%$ ($E_{>160}/\Delta U_{\rm em} = 2.67\%\text{–}3.62\%$), cumulative $\varepsilon_{\rm cut} = 136.6\text{–}209.9\text{ MeV}$ (instantaneous peak $399.9\text{–}761.6\text{ MeV}$), peak angle-integrated $L_{4\pi,\rm pk}/P_{\rm Poynt} = 0.255\text{–}0.713$, and peak directional luminosity reaches **$L_{\rm iso,pk}/P_{\rm Poynt} = 2.58\text{–}8.92$**. However, converting linearly interpolated directional spike widths $\tau_{\rm FWHM,los}/(L_x/c) = 0.070 \to 0.027 \to 0.016 \to 0.0097 \to 0.0075$ into physical plasma units ($\tau_{\rm FWHM,los}\times L_x/c$) reveals that the spike width **decreases monotonically** from **$2.47 \to 1.50 \to 1.11 \to 0.88 \to 0.83\,d_{e,\rm rel}/c$** for $L_x = 35 \to 112$, and spans only **$1.78$ and $1.76$ diagnostic samples** (under two diagnostic samples) at $L_x = 91$ and $112$.
   - **Macroscopic extrapolation explicitly not demonstrated:** Because $\eta_{>160}$, $L_{\rm iso,pk}/P_{\rm Poynt}$, and $\mathcal{B}_{160}$ have not asymptotically converged between $L_x = 91$ and $112$, and because $\tau_{\rm FWHM,los}$ shrinks in plasma units rather than scaling linearly with $L_x$, **extrapolating these finite-box 2D PIC results to macroscopic Crab Nebula sheets ($L_{\rm macro} \sim 3\times 10^{16}\text{–}10^{17}\text{ cm}$) is not demonstrated**. Pillar 1 shows analytically that clearing the Hillas and Poynting no-go bounds at $B_0 \sim 1\text{–}3\text{ mG}$ requires a macroscopic sheet $L_{\rm macro} \sim 3\times 10^{16}\text{–}10^{17}\text{ cm}$ ($P_{\rm Poynt} = 3.86\text{–}4.77\times 10^{36}\text{ erg s}^{-1}$, $\gamma_{\rm Hillas}/\gamma_{380} = 1.44\text{–}2.25$) together with sub-crossing variability ($t_{\rm var}/(L_{\rm macro}/c) \approx 0.009\text{–}0.03$), while whether macroscopic 3D reconnection sustains the required efficiency, beaming, and $6\text{–}12\text{ hr}$ variability remains open (Section 6).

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
- **Closest prior result:** Cerutti et al. (`arXiv:1302.6247`, ApJ 2013; `arXiv:1311.2605`, ApJ 782:104, 2014) performed 2D and 3D radiative PIC simulations of relativistic reconnection with an ultra-relativistic non-thermal ($p=2$ power-law) upstream pair plasma representing the quiescent Crab Nebula background (Sec. III of `1302.6247`), demonstrating $>160\text{ MeV}$ Speiser acceleration, compact kinetic beaming, strong guide-field quenching, and factor $2\text{–}3$ run-to-run statistical scatter among identical zero-guide-field realizations (Sec. IV.4–IV.5 of `1302.6247`). Chernoglazov, Hakobyan & Philippov (ApJ 2023, `arXiv:2305.02348`) performed 3D synchrotron-cooled PIC simulations in **cold** upstream plasma ($T_{\rm up}/m_e c^2 = 10^{-4}$, $\sigma=50$, $b_g=0$) and found $\varepsilon_{\rm cut} \approx \varepsilon_c (\sigma/\gamma_{\rm syn})$ for $\gamma_{\rm syn} < \sigma$, extrapolating heuristically to the hot Crab upstream ($\sigma_h \gtrsim 10\gamma_{\rm syn}/\langle\gamma\rangle \sim 10^3$) while noting *"It is currently unclear whether such conditions can be realized in the Nebula."* Schoeffler et al. (`2303.16643`) showed plasmoid compression enhances 2D/3D radiative flares; Mehlhaff et al. (`2002.07243`) analyzed kinetic beaming in IC-cooled reconnection; Mora et al. (`2610.28034`) studied driven flux-tube merger variability; and Sironi et al. (`2506.02101`) & Guo et al. (`2309.13382`) identified global observability vs. kinetic-scale beaming and Crab parameter viability as open.
- **What is new here:**
  1. Exact double CGS no-go bounds (Hillas voltage–causality including $\kappa_B^{-1/3}$ compression scaling + Poynting luminosity–causality) paired with exact Klein–Nishina TeV IC suppression mapping the macroscopic Crab Nebula analytic requirements in $(B_0, L_{\rm macro}, \sigma_h, \langle\gamma\rangle_{\rm up}, b_g)$.
  2. Explicit 2D3V radiative PIC comparison of cold ($\theta_0 = 0.05$) versus relativistically hot thermal Maxwell–Jüttner ($\theta_0 \in \{2.0, 4.0\}$) upstream pair plasmas at fixed $\sigma_h = 25$ over matched onset-aligned completed-flare windows, testing the $\chi_{\rm cool} = h_0\sigma_h/\gamma_{\rm syn}$ strong-cooling threshold with exact enthalpy $h_0 = K_3(1/\theta_0)/K_2(1/\theta_0) \simeq \frac{4}{3}\langle\gamma\rangle_{\rm up}$ and quantifying matched-resolution ($\Delta x = 0.25\,d_{e,\rm rel}$) multi-seed variance between $\theta_0 = 2.0$ and $\theta_0 = 4.0$ (Suite 5).
  3. Onset-aligned 2D guide-field scan across $b_g \in [0, 1.5]$ (Suite 2) supplemented by a matched-resolution ($\Delta x = 0.25\,d_{e,\rm rel}$) multi-seed comparison of $b_g = 0.0$ vs. $b_g = 0.3$ (Suite 5), separating run-to-run stochastic scatter at weak-to-moderate guide fields ($b_g \le 0.3$) from orders-of-magnitude strong-guide-field quenching at $b_g \ge 1.0\text{–}1.5$.
  4. Finite-box system-size scaling ($L_x/d_{e,\rm rel} \in \{35, 56, 70, 91, 112\}$) with exact fractional $>160.0\text{ MeV}$ integration and linearly interpolated FWHM separating time-integrated beaming ($\mathcal{B}_{160,\rm cum}: 28.1 \to 5.1$) from persistent instantaneous active-flare beaming ($\mathcal{B}_{160,\rm act,med} = 35.2 \to 12.9$, $L_{\rm iso,pk}/P_{\rm Poynt} = 2.58\text{–}8.92$ at $L_x = 91\text{–}112$), while showing that directional spike widths shrink in physical units ($\tau_{\rm FWHM,los} = 2.47 \to 0.83\,d_{e,\rm rel}/c$, falling below two diagnostic samples at $L_x = 91\text{–}112$) so macroscopic sheet extrapolation is not demonstrated.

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
| `S1_hot4_chi4`* | 4.00 | 16.12 | 403.0 | 4.0 | `[0.84,2.04]` | 0.211 | $3.7\times 10^{-3}$ | 71.7 / 260.2 | $3.07\times 10^{-3}$ | $1.27\times 10^{-2}$ | $4.24\times 10^{-1}$ | 17.3 |

*\*Note: `S1_hot4_chi4` in Suite 1 used finer grid $\Delta x = 0.25\,d_{e,\rm rel}$ and $\text{CFL}=0.22$ (whereas the other Suite 1 rows used $\Delta x = 0.35\,d_{e,\rm rel}$), so single-seed comparisons against `S1_hot2_chi4` ($\Delta x = 0.35$) are resolution-mismatched; see Suite 5 (Section 5.7) for the strictly matched-resolution ($\Delta x = 0.25, \text{CFL} = 0.25$) 4-seed comparison of $\theta_0 = 2.0$ vs. $\theta_0 = 4.0$.*

### 5.4 Pillar 2: Suite 2 — Extended Single-Seed Guide-Field Scan ($\theta_0=2.0, \sigma_h=25, \chi_{\rm cool}=4.0, L_x=56\,d_{e,\rm rel}, \Delta x = 0.35\,d_{e,\rm rel}$, seed 42)

| Run | $b_g$ | $[t_{\rm on}, t_{\rm end}]$ | $t_{\rm pk}$ | $\Psi_{\max}$ | $\max|\Delta E/E|$ | $\varepsilon_{\rm cut}$ / $\varepsilon_{\rm cut,pk}$ (MeV) | $\eta_{>160}$ | $\eta_{>160}(b_g)/\eta_{>160}(0)$ | $L_{\rm iso,pk}/P$ | $\mathcal{B}_{160,\rm act,med}$ |
|---|---|---|---|---|---|---|---|---|---|---|
| `S1_hot2_chi4` | 0.00 | `[0.79,1.99]` | 1.94 | 0.177 | $6.0\times 10^{-3}$ | 110.2 / 260.2 | $3.37\times 10^{-3}$ | 1.00 | $7.26\times 10^{-1}$ | 20.8 |
| `S2_hot2_bg01` | 0.10 | `[0.82,2.02]` | 1.65 | 0.213 | $5.3\times 10^{-3}$ | 169.4 / 260.2 | $5.97\times 10^{-3}$ | 1.77 | $1.07$ | 34.4 |
| `S2_hot2_bg02` | 0.20 | `[0.90,2.10]` | 1.71 | 0.205 | $3.0\times 10^{-3}$ | 169.4 / 322.6 | $4.99\times 10^{-3}$ | 1.48 | $7.89\times 10^{-1}$ | 29.7 |
| `S2_hot2_bg03` | 0.30 | `[0.98,2.18]` | 1.87 | 0.185 | $2.3\times 10^{-3}$ | 209.9 / 399.9 | $7.28\times 10^{-3}$ | 2.16 | $1.22$ | 25.9 |
| `S2_hot2_bg05` | 0.50 | `[1.10,2.30]` | 2.02 | 0.186 | $1.4\times 10^{-3}$ | 110.2 / 169.4 | $1.16\times 10^{-3}$ | 0.34 | $1.33\times 10^{-1}$ | 32.0 |
| `S2_hot2_bg075` | 0.75 | `[1.24,2.44]` | 2.43 | 0.160 | $7.9\times 10^{-4}$ | 169.4 / 169.4 | $6.52\times 10^{-4}$ | 0.19 | $1.49\times 10^{-1}$ | 31.8 |
| `S2_hot2_bg10` | 1.00 | `[1.43,2.63]` | 2.63 | 0.146 | $4.7\times 10^{-4}$ | 110.2 / 136.6 | $6.59\times 10^{-5}$ | $1.96\times 10^{-2}$ | $3.21\times 10^{-2}$ | 43.5 |
| `S2_hot2_bg15` | 1.50 | `[2.21,3.41]` | 3.38 | 0.111 | $2.0\times 10^{-4}$ | 5.5 / 46.7 | $2.56\times 10^{-8}$ | $7.60\times 10^{-6}$ | $3.88\times 10^{-5}$ | 79.5 |

*Note on single-seed scatter vs. strong-$b_g$ quenching:* Each Suite 2 row is a single realization (`seed = 42`) at $\Delta x = 0.35\,d_{e,\rm rel}$. As demonstrated by Suite 4 (single-seed $b_g = 0$ spans $2.44\times 10^{-3}\text{–}7.26\times 10^{-3}$), Suite 5 (factor $3.6\text{–}4.1\times$ seed-to-seed spread at $\Delta x = 0.25$, Section 5.7), and Cerutti et al. (2013, Sec. IV.4–IV.5, reporting factor $2\text{–}3$ scatter between identical zero-guide-field runs), the factor $\le 2.16$ fluctuations across $b_g \in [0, 0.3]$ are **not** statistically significant enhancement — Suite 5 confirms no significant difference between $b_g = 0$ and $b_g = 0.3$ across 4 seeds at $\Delta x = 0.25$. By contrast, the $\sim 50\times$ drop at $b_g = 1.0$ and $\sim 1.3\times 10^5\times$ drop at $b_g = 1.5$ exceed run-to-run scatter by orders of magnitude, and independent second-seed (`seed = 43`) checks at $\Delta x = 0.35$ in Suite 5 confirm reproducible quenching: `S5_quench_bg05_dx035_s43` gives $\eta_{>160} = 7.84\times 10^{-4}$ ($\varepsilon_{\rm cut} = 110.2/169.4\text{ MeV}$, $\max|\Delta E/E| = 1.2\times 10^{-3}$) and `S5_quench_bg10_dx035_s43` gives $\eta_{>160} = 1.43\times 10^{-5}$ ($\varepsilon_{\rm cut} = 30.4/136.6\text{ MeV}$, $\max|\Delta E/E| = 4.8\times 10^{-4}$, $236\times$ below $b_g = 0$).

### 5.5 Pillar 2: Suite 3 — System-Size Scaling & Global Observability (+ One Size Beyond)

Hot upstream $\theta_0=2.0, \sigma_h=25, \chi_{\rm cool}=4.0, b_g=0$, fixed $\Delta x = 0.35\,d_{e,\rm rel}, n_{\rm ppc}=16$ ($\text{CFL}=0.25$ for $L_x \le 91$, $\text{CFL}=0.16$ for $L_x=112$ to suppress post-saturation dense-plasmoid grid heating):

| Run | $L_x/d_{e,\rm rel}$ | Grid $N_x\times N_z$ | $[t_{\rm on}, t_{\rm end}]$ | $\max|\nabla\cdot\mathbf{E}-\tilde{\rho}|$ | $\max|\Delta E/E|$ | $\varepsilon_{\rm cut}$ / $\varepsilon_{\rm cut,pk}$ (MeV) | $\eta_{>160}$ ($E_{160}/\Delta U_{\rm em}$) | $L_{4\pi,\rm pk}/P$ | $L_{\rm iso,pk}/P$ | $\mathcal{B}_{160,p99}$ | $\mathcal{B}_{160,\rm act,med}$ / $\max$ | $\mathcal{B}_{\rm cum}$ | $f_{\rm sky}(\mathcal{B}\ge 10)$ | $\text{FWHM}_{\rm los}/(L_x/c)$ ($\Delta t_{\rm diag}$) | $\text{FWHM}_{\rm los}$ ($d_{e,\rm rel}/c$, samples) | $\Delta t_{2,\rm los}/(L_x/c)$ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `S3_Lx35` | 35 | $100\times 64$ | `[1.02,2.22]` | $3.4\times 10^{-13}$ | $9.6\times 10^{-4}$ | 57.9 / 71.7 | $1.37\times 10^{-4}$ ($0.04\%$) | $1.21\times 10^{-3}$ | 0.058 | 22.0 | 35.2 / 93.4 | 28.1 | 0.037 | 0.070 (0.0141) | 2.47 (5.0) | 0.0085 |
| `S1_hot2_chi4` | 56 | $160\times 100$ | `[0.79,1.99]` | $1.1\times 10^{-12}$ | $6.0\times 10^{-3}$ | 110.2 / 260.2 | $3.37\times 10^{-3}$ ($0.68\%$) | $1.85\times 10^{-2}$ | 0.726 | 15.9 | 20.8 / 42.7 | 14.9 | 0.033 | 0.027 (0.0088) | 1.50 (3.0) | 0.0063 |
| `S3_Lx70` | 70 | $200\times 126$ | `[0.67,1.87]` | $7.3\times 10^{-12}$ | $6.3\times 10^{-3}$ | 209.9 / 399.9 | $1.32\times 10^{-2}$ ($1.86\%$) | 0.143 | 1.42 | 16.5 | 20.2 / 37.9 | 10.3 | 0.035 | 0.016 (0.0071) | 1.11 (2.2) | 0.0018 |
| `S3_Lx91` (prod) | **91** | $260\times 162$ | `[0.56,1.76]` | $2.5\times 10^{-11}$ | $2.8\times 10^{-2}$* | 136.6 / 399.9 | **$1.76\times 10^{-2}$ ($2.67\%$)** | **0.255** | **2.58** | **14.6** | **17.9 / 37.0** | **8.4** | **0.027** | **0.0097** (0.0054) | **0.88 (1.78)** | **0.00053** |
| `S3_Lx112` (+1) | **112** | $320\times 200$ | `[0.49,1.69]` | $8.7\times 10^{-12}$ | $1.6\times 10^{-2}$ | 209.9 / 761.6 | **$2.41\times 10^{-2}$ ($3.62\%$)** | **0.713** | **8.92** | **10.0** | **12.9 / 16.3** | **5.1** | **0.014** | **0.0075** (0.0042) | **0.83 (1.76)** | **0.00054** |

*\*For `S3_Lx91`, $|\Delta E/E_0| \le 1.01\%$ throughout the entire active flare window `[0.56, 1.76]`, rising to $2.57\%$ only during the post-window pad (`1.77–1.96`).*

**Critical spike-width scaling caveat:** Converting $\text{FWHM}_{\rm los}/(L_x/c)$ into physical plasma units ($\text{FWHM}_{\rm los}\times L_x/c$, in $d_{e,\rm rel}/c$) shows that directional spike widths **decrease** monotonically with box size from $2.47 \to 1.50 \to 1.11 \to 0.88 \to 0.83\,d_{e,\rm rel}/c$ across $L_x/d_{e,\rm rel} = 35 \to 112$, and span only $1.78$ and $1.76$ diagnostic samples (under two diagnostic samples, with only two samples above half-maximum) at the two largest boxes (`S3_Lx91`, `S3_Lx112`). Angle-integrated peak widths $\text{FWHM}_{4\pi}$ similarly drop from $11.5 \to 2.17 \to 2.19 \to 1.64 \to 1.09\,d_{e,\rm rel}/c$. Thus, the measured spikes are kinetic-scale (and marginally sampled at $L_x = 91\text{–}112$) rather than scaling proportionally to $L_x/c$, so multiplying $\text{FWHM}_{\rm los}/(L_x/c)$ by a macroscopic $L_{\rm macro}/c$ is **not supported** by these runs.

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

### 5.7 Pillar 2: Suite 5 — Strictly Matched-Resolution Multi-Seed Ensembles ($\Delta x = 0.25\,d_{e,\rm rel}, \text{CFL} = 0.25, N_x\times N_z = 224\times 140, L_x = 56\,d_{e,\rm rel}, \sigma_h = 25, \chi_{\rm cool} = 4.0$)

To eliminate resolution mismatches and quantify stochastic realization-to-realization scatter (cf. Cerutti et al. 2013, Sec. IV.4–IV.5), Suite 5 runs 4 independent random seeds (`{42, 43, 44, 45}`) for each of three configurations at identical grid resolution ($\Delta x = 0.25\,d_{e,\rm rel}$), timestep ($\text{CFL} = 0.25$), and diagnostic cadence (`diag_every = 8`, `rad_stride = 4`): baseline `hot2_bg00` ($\theta_0 = 2.0, b_g = 0$), hotter upstream `hot4_bg00` ($\theta_0 = 4.0, b_g = 0$), and moderate guide field `hot2_bg03` ($\theta_0 = 2.0, b_g = 0.3$). Note that `S5_hot2_bg00_s42` reproduces `S4_dx025` bit-for-bit across all diagnostics ($\eta_{>160} = 7.2602369\times 10^{-3}$).

**Individual Realizations (12/12 runs `onset_reached = win_completed = true`, $\max|\nabla\cdot\mathbf{E}-\tilde{\rho}| \le 2.8\times 10^{-12}$, $\max|\Delta E/E_0| \le 0.51\%$):**

| Run | Group | Seed | $[t_{\rm on}, t_{\rm end}]$ | $\Psi_{\max}$ | $\max|\Delta E/E|$ | $\varepsilon_{\rm cut}$ / $\varepsilon_{\rm cut,pk}$ (MeV) | $\eta_{>160}$ | $E_{>160}/\Delta U_{\rm em}$ | $L_{\rm iso,pk}/P$ | $\mathcal{B}_{160,p99}$ | $\mathcal{B}_{160,\rm act,med}$ | $\mathcal{B}_{\rm cum}$ | $f_{\rm sky}(\mathcal{B}\ge 10)$ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `S5_hot2_bg00_s42` | $\theta_0=2, b_g=0$ | 42 | `[0.83,2.03]` | 0.219 | $1.9\times 10^{-3}$ | 169.4 / 322.6 | $7.26\times 10^{-3}$ | $1.20\times 10^{-2}$ | 1.156 | 19.6 | 25.6 | 15.7 | 0.036 |
| `S5_hot2_bg00_s43` | $\theta_0=2, b_g=0$ | 43 | `[0.83,2.03]` | 0.217 | $2.4\times 10^{-3}$ | 71.7 / 169.4 | $2.00\times 10^{-3}$ | $3.30\times 10^{-3}$ | 0.295 | 18.6 | 25.9 | 12.2 | 0.029 |
| `S5_hot2_bg00_s44` | $\theta_0=2, b_g=0$ | 44 | `[0.81,2.01]` | 0.218 | $2.6\times 10^{-3}$ | 88.9 / 169.4 | $3.28\times 10^{-3}$ | $5.74\times 10^{-3}$ | 0.374 | 22.0 | 24.6 | 16.2 | 0.032 |
| `S5_hot2_bg00_s45` | $\theta_0=2, b_g=0$ | 45 | `[0.78,1.98]` | 0.207 | $3.8\times 10^{-3}$ | 136.6 / 209.9 | $4.58\times 10^{-3}$ | $7.87\times 10^{-3}$ | 0.947 | 18.6 | 24.5 | 18.7 | 0.034 |
| `S5_hot4_bg00_s42` | $\theta_0=4, b_g=0$ | 42 | `[0.83,2.03]` | 0.211 | $2.7\times 10^{-3}$ | 110.2 / 322.6 | $4.67\times 10^{-3}$ | $7.83\times 10^{-3}$ | 0.984 | 18.0 | 25.5 | 17.5 | 0.030 |
| `S5_hot4_bg00_s43` | $\theta_0=4, b_g=0$ | 43 | `[0.79,1.99]` | 0.191 | $5.1\times 10^{-3}$ | 57.9 / 209.9 | $3.18\times 10^{-3}$ | $6.03\times 10^{-3}$ | 0.507 | 16.5 | 20.3 | 16.0 | 0.033 |
| `S5_hot4_bg00_s44` | $\theta_0=4, b_g=0$ | 44 | `[0.76,1.96]` | 0.219 | $2.2\times 10^{-3}$ | 110.2 / 260.2 | $5.37\times 10^{-3}$ | $8.67\times 10^{-3}$ | 2.039 | 21.5 | 27.2 | 16.9 | 0.036 |
| `S5_hot4_bg00_s45` | $\theta_0=4, b_g=0$ | 45 | `[0.82,2.02]` | 0.213 | $3.9\times 10^{-3}$ | 110.2 / 260.2 | $4.22\times 10^{-3}$ | $7.68\times 10^{-3}$ | 0.637 | 20.2 | 22.4 | 18.1 | 0.035 |
| `S5_hot2_bg03_s42` | $\theta_0=2, b_g=0.3$ | 42 | `[1.02,2.22]` | 0.182 | $1.2\times 10^{-3}$ | 260.2 / 322.6 | $1.003\times 10^{-2}$ | $3.06\times 10^{-2}$ | 2.404 | 16.0 | 24.1 | 15.2 | 0.028 |
| `S5_hot2_bg03_s43` | $\theta_0=2, b_g=0.3$ | 43 | `[1.07,2.27]` | 0.184 | $1.4\times 10^{-3}$ | 169.4 / 209.9 | $2.78\times 10^{-3}$ | $1.23\times 10^{-2}$ | 0.344 | 16.1 | 22.9 | 15.7 | 0.028 |
| `S5_hot2_bg03_s44` | $\theta_0=2, b_g=0.3$ | 44 | `[1.00,2.20]` | 0.199 | $1.3\times 10^{-3}$ | 136.6 / 761.6 | $2.45\times 10^{-3}$ | $8.43\times 10^{-3}$ | 0.373 | 16.2 | 23.4 | 15.8 | 0.028 |
| `S5_hot2_bg03_s45` | $\theta_0=2, b_g=0.3$ | 45 | `[0.99,2.19]` | 0.202 | $1.3\times 10^{-3}$ | 169.4 / 260.2 | $3.33\times 10^{-3}$ | $1.15\times 10^{-2}$ | 0.665 | 18.7 | 27.6 | 19.0 | 0.027 |

**Ensemble Summary (4 seeds per group, strictly matched $\Delta x = 0.25, \text{CFL} = 0.25$):**

| Group | $\eta_{>160}$ mean $\pm$ SD | $\eta_{>160}$ median | $\eta_{>160}$ geom. mean ($\times/\div$ GSD) | $\eta_{>160}$ range | Ratio vs. `hot2_bg00` (mean / med / gmean) | Welch log-$t$ / MW / exact perm. $p$ | $\mathcal{B}_{160,\rm act,med}$ | $\mathcal{B}_{160,p99}$ | $f_{\rm sky}(\mathcal{B}\ge 10)$ |
|---|---|---|---|---|---|---|---|---|---|
| `hot2_bg00` ($\theta_0=2, b_g=0$) | $(4.28 \pm 2.25)\times 10^{-3}$ | $3.93\times 10^{-3}$ | $3.84\times 10^{-3}$ ($\times/\div 1.72$) | $[2.00, 7.26]\times 10^{-3}$ | 1.00 / 1.00 / 1.00 | — | $25.1 \pm 0.7$ | $19.7 \pm 1.6$ | $3.27 \pm 0.32\%$ |
| `hot4_bg00` ($\theta_0=4, b_g=0$) | $(4.36 \pm 0.92)\times 10^{-3}$ | $4.45\times 10^{-3}$ | $4.28\times 10^{-3}$ ($\times/\div 1.25$) | $[3.18, 5.37]\times 10^{-3}$ | 1.02 / 1.13 / 1.12 | 0.73 / 0.89 / 0.77 | $23.9 \pm 3.1$ | $19.1 \pm 2.2$ | $3.33 \pm 0.28\%$ |
| `hot2_bg03` ($\theta_0=2, b_g=0.3$) | $(4.65 \pm 3.61)\times 10^{-3}$ | $3.06\times 10^{-3}$ | $3.88\times 10^{-3}$ ($\times/\div 1.91$) | $[2.45, 10.03]\times 10^{-3}$ | 1.09 / 0.78 / 1.01 | 0.98 / 1.00 / 0.91 | $24.5 \pm 2.1$ | $16.7 \pm 1.3$ | $2.78 \pm 0.06\%$ |

**Key conclusions from Suite 5:**
1. **Enthalpy scaling ($\theta_0 = 2$ vs. $\theta_0 = 4$):** The 4-seed ensembles at matched $\Delta x = 0.25$ are statistically indistinguishable in $\eta_{>160}$ (mean ratio `1.02`, median ratio `1.13`, geometric mean ratio `1.12`, $p = 0.73\text{–}0.89$), $E_{>160}/\Delta U_{\rm em}$ (`7.24e-3` vs. `7.55e-3`), $\eta_{\rm rad,tot}$ (`0.107` vs. `0.112`), and active-flare beaming; the previously reported single-seed $2.4\times$ contrast between `S4_dx025` ($7.26\times 10^{-3}$) and `S1_hot4_chi4` ($3.07\times 10^{-3}$) reflects single-realization stochastic scatter (factor $3.64\times$ within `hot2_bg00` alone) plus the minor CFL difference (`0.25` vs. `0.22`).
2. **Moderate guide field ($b_g = 0$ vs. $b_g = 0.3$):** Across 4 seeds at matched $\Delta x = 0.25$, $b_g = 0.3$ shows **no statistically significant enhancement** in $\eta_{>160}$ over $b_g = 0$ (mean ratio `1.09`, median ratio `0.78`, geometric mean ratio `1.01`, $p = 0.98\text{–}1.00$): `seed = 42` is a high outlier ($1.003\times 10^{-2}$, $1.38\times$ `S4_dx025`), whereas seeds `43–45` lie at $2.45\text{–}3.33\times 10^{-3}$. Thus $>160\text{ MeV}$ emission persists at a comparable level up to $b_g \approx 0.3$ within factor $3.6\text{–}4.1\times$ run-to-run scatter, rather than showing a demonstrated $2.16\times$ enhancement.

---

## 6. Macroscopic Analytic Scale Requirements, Scope Limitations & What Remains Open

### Pillar 1 Macroscopic Analytic Scale Requirements (Extrapolation of Finite-Box PIC Not Demonstrated)

Pillar 1's exact CGS bounds establish what macroscopic sheet scales $L_{\rm macro}$ and magnetic fields $B_0$ are **necessary** to clear the Hillas voltage limit ($\gamma_{\rm Hillas}/\gamma_{380} \ge 1$) and supply sufficient Poynting power ($P_{\rm Poynt} = (\eta_{\rm rec}c/2\pi)B_0^2 L_{\rm macro}^2$) for a benchmark bright flare ($L_{\rm flare,iso} = 2\times 10^{36}\text{ erg s}^{-1}$, $\varepsilon_{\rm peak} = 380\text{ MeV}$, $t_{\rm var} = 8\text{ hr}$, $\eta_{\rm rec} = 0.1$, $\kappa_B = 1$). Because our finite-box 2D PIC simulations ($L_x/d_{e,\rm rel} \le 112$) have not asymptotically converged in $\eta_{>160}$, $L_{\rm iso,pk}/P_{\rm Poynt}$, or $\mathcal{B}_{160}$, and because their directional spike widths shrink in physical units ($\tau_{\rm FWHM,los} = 2.47 \to 0.83\,d_{e,\rm rel}/c$, $<2$ diagnostic samples at $L_x = 91\text{–}112$) rather than scaling with $L_x$, **we do not extrapolate finite-box 2D PIC efficiencies, beaming factors, or spike widths to macroscopic Crab sheets**:

| $L_{\rm macro}$ (cm) | $L_{\rm macro}/c$ | $B_0$ (mG) | $\gamma_{\rm Hillas}/\gamma_{380}$ | $P_{\rm Poynt}$ (erg/s) | Required $(L_{\rm iso}/P_{\rm Poynt})_{\rm req}$ | Required $t_{\rm var}/(L_{\rm macro}/c)$ | Analytic Bound Status (PIC Extrapolation Undemonstrated) |
|---|---|---|---|---|---|---|---|
| $8.63\times 10^{14}$ ($c t_{\rm var}$) | 8.0 hr | 1.0 | 0.0125 | $3.56\times 10^{32}$ | 5623 | 1.00 | **Ruled out** (fails both Hillas & Poynting for $\mathcal{B}=1$) |
| $1.04\times 10^{16}$ ($c T_{\rm env}$) | 4.0 d | 3.0 | 0.78 | $4.61\times 10^{35}$ | 4.34 | 0.083 | Sub-Hillas unless $\kappa_B \gtrsim 2$; requires beamed peak & sub-crossing variability |
| $1.04\times 10^{16}$ ($c T_{\rm env}$) | 4.0 d | 5.0 | 1.67 | $1.28\times 10^{36}$ | 1.56 | 0.083 | Passes Hillas analytically; requires $L_{\rm iso}/P_{\rm Poynt} \ge 1.56$ & $t_{\rm var} \ll L/c$ |
| $3.00\times 10^{16}$ ($0.01\text{ pc}$) | 11.6 d | 3.0 | 2.25 | $3.86\times 10^{36}$ | 0.52 | 0.029 | Passes Hillas & $P_{\rm Poynt} > L_{\rm iso}$; macroscopic $\eta_{>160}$, $\mathcal{B}$, $t_{\rm var}$ open |
| $1.00\times 10^{17}$ ($0.032\text{ pc}$) | 38.6 d | 1.0 | 1.44 | $4.77\times 10^{36}$ | 0.42 | 0.0086 | Passes Hillas & $P_{\rm Poynt} > L_{\rm iso}$; macroscopic $\eta_{>160}$, $\mathcal{B}$, $t_{\rm var}$ open |

Analytically, if a flare is kinetically beamed into active sky fraction $f_{\rm sky}$, observing $\dot{N}_{\rm obs} \sim 1.5\text{ flares yr}^{-1}$ implies an intrinsic nebular event rate $\dot{N}_{\rm int} = \dot{N}_{\rm obs}/f_{\rm sky}$, while the time-averaged nebular flare power $\dot{N}_{\rm int} L_{4\pi} T_{\rm flare} = \dot{N}_{\rm obs} L_{\rm flare,iso} T_{\rm flare} \approx 3\times 10^{34}\text{ erg s}^{-1} \ll L_{\rm sd}$ is strictly independent of $\mathcal{B}$.

### Scope Limitations & Weakest Step
- **Weakest step:** Bridging finite-box 2D3V PIC ($L_x/d_{e,\rm rel} \le 112$, where $\eta_{>160}$, $L_{\rm iso,pk}/P_{\rm Poynt}$, and $\mathcal{B}_{160}$ continue evolving from $L_x = 91 \to 112$, directional spike widths are kinetic-scale at $0.83\text{–}2.47\,d_{e,\rm rel}/c$ rather than proportional to $L_x/c$, single-realization $\eta_{>160}$ exhibits factor $\sim 2\text{–}4$ seed-to-seed scatter, and finite-box upstream synchrotron cooling $\langle\gamma\rangle_{\rm up,far}: 6.2 \to 3.7\text{–}4.7$ raises $\sigma_{h,\rm eff}$ by $\sim 1.3\text{–}1.8\times$ at fixed $\sigma_c$ and $\chi_{\rm cool}$) to macroscopic 3D Crab Nebula reconnection layers ($L_{\rm macro}/d_{e,\rm rel} \gg 10^4$). In 3D at $b_g \approx 0$, the relativistic drift-kink instability (RDKI) corrugates the current layer in $y$ (Cerutti et al. 2014; Chernoglazov et al. 2023), broadening the out-of-plane beaming angle and potentially modifying $\mathcal{B}_{160}$ and $\eta_{>160}$ relative to 2D.
- **What remains open:** (1) Extrapolation to macroscopic sheets ($L_{\rm macro} \sim 3\times 10^{16}\text{–}10^{17}\text{ cm}$), including whether macroscopic 3D reconnection sustains both sufficient $L_{\rm iso,pk}/P_{\rm Poynt}$ and variability timescales $t_{\rm var} \sim 6\text{–}12\text{ hr} \ll L_{\rm macro}/c$; (2) full 3D radiative hot-upstream ($\theta_0 \gg 1$) PIC at much larger box sizes ($L_x/d_{e,\rm rel} \gtrsim 10^3$) with multiple seeds to determine how RDKI and weak-to-moderate guide fields ($b_g \lesssim 0.3\text{–}0.5$) affect $\eta_{>160}$, $\mathcal{B}_{160}$, and spike durations; (3) global MHD/PIC demonstration of how localized Crab Nebula regions reach both $B_0 \sim 1\text{–}5\text{ mG}$ and high hot magnetization $\sigma_h \gtrsim 200\text{–}400$ with $b_g \lesssim 0.5$; (4) bulk relativistic Doppler beaming ($\Gamma_{\rm bulk} \sim \text{few}$) from macroscopic plasmoids/kinked outflows acting in concert with kinetic beaming.

---

## 7. Files & Exact Reproduction Commands

All code and compact summary data reside in this submission directory (strict RFC-8259 JSONs verified, zero `__pycache__`):
- `crab_macroscopic_bounds.py` $\to$ `pillar1_macroscopic.json` (Pillar 1: exact CGS Crab bounds, kernel convergence, 3D Speiser-orbit convergence & screened/unscreened guide-field scan).
- `pic2d3v_rad.cpp` & `run_pic_suite.py` $\to$ `pillar2_pic_results.json`, `pillar2_pic_summary.csv`, plus representative `*_lightcurves.csv` and `*_spectrum.csv` files (`S1_cold_chi4`, `S1_hot2_chi4`, `S2_hot2_bg03`, `S2_hot2_bg05`, `S2_hot2_bg10`, `S3_Lx91`, `S3_Lx112`).
- `run_suite5_multiseed.py` $\to$ `suite5_multiseed_results.json`, `suite5_multiseed_summary.csv` (Suite 5: 12 matched-resolution $\Delta x = 0.25, \text{CFL} = 0.25$ multi-seed runs testing $\theta_0 = 2$ vs. $\theta_0 = 4$ and $b_g = 0$ vs. $b_g = 0.3$ across seeds `{42, 43, 44, 45}`, plus 2 second-seed $\Delta x = 0.35$ strong-$b_g$ quenching checks at $b_g = 0.5, 1.0$).

**Exact reproduction commands (using $\le 2$–$3$ CPU cores, run from the submission directory):**
```bash
# Pillar 1 (~2.5 min on 1 core):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 crab_macroscopic_bounds.py

# Pillar 2 Suites 1-4: unit tests + 28 completed-flare 2D3V radiative PIC runs (~38 min on 3 cores):
OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 run_pic_suite.py

# Pillar 2 Suite 5: unit tests + 12 matched-resolution (dx=0.25, cfl=0.25) multi-seed PIC runs (~65 min on 2 cores):
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 run_suite5_multiseed.py --workers 2
```
