# PC-006659: Non-Adiabatic Wave–Particle Energization Kicks, Magnetic-Moment Breaking, and Spatial Energy Repartitioning in Turbulent Collisionless Magnetotail Reconnection

## 1. Executive Summary and Exact Claims (Scoped)

In low-$\beta$, turbulent collisionless magnetic reconnection in Earth's magnetotail, guiding-center models assume conservation of the first adiabatic invariant (magnetic moment $\mu$). Combining (i) an exact analytical generalization of Mallet et al. (2025/2026, `arXiv:2509.05518v2`) to oblique 3D electromagnetic+electrostatic broadband fluctuations and curved reconnection sheets, (ii) live 4-spacecraft NASA MMS burst-mode calibration across three canonical turbulent magnetotail reconnection events (`2017-07-26`, `2017-08-01`, `2019-08-31`), and (iii) converged compiled C++17 full-orbit synchronized Boris versus paired symplectic Littlejohn guiding-center ($\dot{\mu}\equiv 0$) test-particle ensembles spanning both protons and electrons up to the physical mass ratio $m_i/m_e = 1836.15$ (with exact Maxwell-consistent $\nabla\cdot\mathbf{B}=0$, $\nabla\times\mathbf{E}=-\partial_t\mathbf{B}$ fields), we establish the following definite, verified results **within the stated fixed-field test-particle and 3-event MMS scope (without self-consistent Vlasov–Maxwell particle back-reaction)**:

1. **Exact Generalized Kick Kernel, Broadband Optimal Scale, and Curvature-vs-Wave Crossover (Theorems 1–3):**
   - Extending Mallet et al. (`2509.05518v2`, Eq. 3.14–3.28) to an oblique 3D localized wavepacket with carrier frequency $\omega_0$, circular polarizations $(E_+, E_-)$, and envelope width $\tau = (\eta \Omega_s)^{-1}$ yields an exact first-order perpendicular kick amplitude proportional to $|n J_n(K)/K| \, F_{\rm pulse}(|n - \tilde{\omega}_{\rm eff}|, \eta)$ (with $K = k_\perp \rho_s$, $\tilde{\omega}_{\rm eff} = (\omega_0 - k_\parallel v_\parallel)/\Omega_s$, and exact closed forms $F_{\rm Lor} = (\pi/\eta) e^{-|\nu|/\eta}$, $F_{\rm sech} = (\pi/\eta)\operatorname{sech}(\pi|\nu|/(2\eta))$, $F_{\rm Gau} = (\sqrt{2\pi}/\eta)e^{-\nu^2/(2\eta^2)}$). Adding a dispersive carrier frequency $\omega_0 \to \Omega_s$ continuously lifts the non-resonant exponential cutoff $\exp(-1/\eta)$ (verified to $1.8\times 10^{-6}\text{--}5.3\times 10^{-3}$ relative error across 13 non-zero Boris test cases plus 1 Bessel-zero crossing check at $K=3.8317$, yielding a $389\times$ kick amplification at $\eta=0.15$ as $\omega_0/\Omega_s: 0 \to 1$).
   - Integrating the squared kick kernel over a broadband $E_\perp$ spectrum $P_E(K)\propto K^{-\alpha_E}$ with $\eta(K)=\eta_0 K^\nu$ concentrates $\approx 89\%\text{--}99.5\%$ of turbulent $\mu$-diffusion into $K = k_\perp \rho_s \in [0.3, 3.0]$ for $\alpha_E \in [1.2, 1.8]$, $\nu=2$, $\eta_0 \ge 0.15$ (peak at $K^*\approx 1.3\text{--}2.2$, $\eta^*\approx 0.7\text{--}1.2$).
   - Balancing Büchner–Zelenyi curvature $\mu$-breaking ($|\Delta\mu/\mu|_{\rm curv} \approx A_{\rm BZ} e^{-c_{\rm BZ}\kappa_B^2}$, numerically verified to $c_{\rm BZ}\approx 0.64\text{--}0.70$ over $\kappa_B \in [2.0, 4.0]$ and $0.582$ fitted over $[2.0, 5.0]$) against wave-kick $\mu$-breaking gives an explicit crossover threshold $\kappa_B^* \approx 1.2\text{--}2.7$ (for $\epsilon_E \in [0.15, 0.6]$, $\eta \in [0.2, 1.0]$): curvature/Speiser $\mu$-breaking dominates at $\kappa_B < \kappa_B^*$, whereas broadband wave kicks take over as the sole $\mu$-breaker at $\kappa_B > \kappa_B^*$ (e.g., at moderate-to-strong guide field $b_g \gtrsim 0.3$ or away from the neutral sheet).

2. **Empirical 4-Spacecraft MMS Curvature Non-Adiabaticity and 4-Band Plasma-Frame Fluctuation Spectra (`mms_calibration.json`):**
   - Across `2017-07-26` (07:26:15–07:31:00 UTC), `2017-08-01` (11:23:15–11:27:45 UTC), and `2019-08-31` (11:54:50–11:59:10 UTC) on strict common 4-spacecraft FGM+MEC overlap grids ($L_{\rm tet} = 15.0\text{--}48.6\text{ km}$), curlometer measurements reveal a stark species dichotomy in local curvature adiabaticity $\kappa_{B,s} = \sqrt{R_c/\rho_s}$: **protons have $\kappa_{B,i} < 3$ for $68.7\%\text{--}87.4\%$ of the time** ($19.0\%\text{--}28.8\%$ with $\kappa_{B,i}<1$), whereas **electrons remain curvature-adiabatic ($\kappa_{B,e} \ge 3$) for $88.1\%\text{--}98.2\%$ of the time** ($\kappa_{B,e} < 1$ only $0.15\%\text{--}0.53\%$, strictly confined to low-$B$ neutral-sheet depressions).
   - Cross-event median plasma-frame electric fluctuations $\mathbf{E}'_\perp = (\mathbf{E}+\mathbf{v}_i\times\mathbf{B})_\perp$ (computed on 45–90 s high-frequency burst sub-intervals; full 260–285 s FGM windows used for Band I $\delta B$) and magnetic fluctuations $\delta B$ normalized to $(v_A B_0, B_0)$ peak in the ion-kinetic and lower-hybrid/whistler bands with strongly anisotropic $\delta E_\parallel/\delta E_\perp$:
     - Band I (MHD, $f < f_{ci}$): $\delta B/B_0 = 0.553$, $\delta E'_\perp/(v_A B_0) = 0.428$, $\delta E_\parallel/\delta E_\perp = 0.080$.
     - Band II (Ion-kinetic/Hall, $f_{ci}\le f < f_{lh}$): $\delta B/B_0 = 0.176$, $\delta E'_\perp/(v_A B_0) = 0.540$, $\delta E_\parallel/\delta E_\perp = 0.179$.
     - Band III (Lower-hybrid/Whistler, $f_{lh}\le f < f_{ce}$): $\delta B/B_0 = 0.00608$, $\delta E'_\perp/(v_A B_0) = 0.332$, $\delta E_\parallel/\delta E_\perp = 0.319$ (strongly dispersive/electrostatic, $\delta E_\perp/\delta B \approx 35.6\text{--}94.4\,v_A$).
     - Band IV (Electron-kinetic, $f \ge f_{ce}$): $\delta B/B_0 = 0.00047$, $\delta E'_\perp/(v_A B_0) = 0.0175$, $\delta E_\parallel/\delta E_\perp = 1.368$.

3. **Causal Band & Component Attribution of $\mu$-Breaking and Energization (Opposite Active Bands for Protons vs. Electrons):**
   - **Protons** ($\beta_{i,\rm up}=0.20, b_g=0.10, T_0=0.10\,m_i v_A^2$): Band I MHD ($\Delta\mathcal{E}=5.265$, $W_\mu=1.763$, $\mathrm{rms}(\ln\mu/\mu_0)=3.09$) and Band II Ion-Kinetic ($\Delta\mathcal{E}=4.303$, peak $W_\mu=2.538$ [$39.5\times$ laminar], $\mathrm{rms}(\ln\mu/\mu_0)=2.72$) drive virtually all turbulent proton $\mu$-breaking and energization (8-seed ensemble mean for full spectrum: $\Delta\mathcal{E} = 6.32 \pm 0.53$ at $N_k=32$, $6.77 \pm 0.51$ at $N_k=64$, $6.44 \pm 0.28$ at $N_k=128$, $6.58 \pm 0.51$ at $N_k=256$; production `seed=42` gives $\Delta\mathcal{E}=6.555$ vs laminar $1.365$ and paired smooth energy-conserving Littlejohn GC $1.937$, a **$3.38\times$ [$+238\%$] non-adiabatic boost**). By contrast, **Band III (LH/Whistler) produces negligible proton energization or $\mu$-breaking work above laminar** ($\Delta\mathcal{E}=1.361$ vs laminar $1.365$, $W_\mu=0.0041$ [$619\times$ smaller than Band II]), confirming Theorem 2's Bessel/frequency suppression at $k_\perp\rho_i\gg 1$. Projecting out turbulent $\delta E_\parallel$ (`no_Epar`) retains **$99.9\%$ of total proton energization** ($\Delta\mathcal{E}=6.546$ vs $6.555$) and $98.2\%$ of the nonthermal tail ($E_{p99}/T_0 = 147.3$ vs $150.0$).
   - **Electrons at Physical Mass Ratio $m_i/m_e = 1836.15$** ($\beta_{e,\rm up}=0.05, b_g=0.10, T_0=0.025\,m_i v_A^2$) **and $m_i/m_e = 400$**: Band I MHD is nearly adiabatic for electrons ($\Delta\mathcal{E}=0.2064$ vs laminar $0.1809$, $W_\mu=0.0127$, $\mathrm{rms}(\ln\mu) = 0.94$ at $m_i/m_e=400$). Instead, **Band III (Lower-Hybrid/Whistler) is the peak clean non-adiabatic $\mu$-breaking band** (at physical $m_i/m_e=1836.15$, `seed=42`: $\mathrm{rms}(\ln\mu)=1.673$ vs laminar $0.364$, $W_\mu=0.0251$ vs laminar $0.0010$ [$25\times$], $W_{\rm non\text{-}ad}=0.0368$ [$5.2\times$ laminar], $E_{p99}/T_0=35.1$ vs laminar $15.2$; **4-seed ensemble**: $\Delta\mathcal{E}=0.3592\pm 0.0065$, $W_\mu=0.02456\pm 0.00079$, $W_{\rm non\text{-}ad}=0.0371\pm 0.0025$ [$10.3\%\pm 0.6\%$], $\mathrm{rms}(\ln\mu)=1.552\pm 0.034$), aided by **Band II (Ion-Kinetic)** inside low-$B$ neutral-sheet pockets ($\Delta\mathcal{E}=0.5638$, $W_\mu=0.0267$, $\mathrm{rms}(\ln\mu)=1.387$, $E_{p99}/T_0=69.8$). **Band IV ($f\ge f_{ce}$)** has minimal effect at empirical MMS amplitudes ($\Delta\mathcal{E}=0.2087$ vs laminar $0.2078$, $+0.4\%$).
   - **Critical Mass-Ratio Artifact Warning ($m_i/m_e = 100 \to 400 \to 1836.15$):** Global non-adiabatic electron $\mu$-breaking work and Boris/GC excess fall sharply with realistic mass ratio (`seed=42`): from $W_\mu=0.1471$, $W_{\rm non\text{-}ad}/\Delta\mathcal{E}=18.3\%$, Boris/GC $= 1.368$ ($\mathrm{rms}(\ln\mu)=2.67$) at $m_i/m_e=100$; to $W_\mu=0.0636$, $W_{\rm non\text{-}ad}/\Delta\mathcal{E}=8.2\%$, Boris/GC $= 1.242$ at $m_i/m_e=400$ (4-seed `e400`: $\Delta\mathcal{E}=1.099\pm 0.305$, $W_\mu=0.0971\pm 0.0220$, $W_{\rm non\text{-}ad}/\Delta\mathcal{E}=12.1\%\pm 3.0\%$, inner-slab Boris/GC $= 1.486\pm 0.022$); to $W_\mu=0.0232$ ($5.5\%$ of $\Delta\mathcal{E}$), $W_{\rm non\text{-}ad}/\Delta\mathcal{E}=0.45\%$, global Boris/GC $= 1.112$ at physical $m_i/m_e=1836.15$ (**4-seed `e1836` full ensemble**: $\Delta\mathcal{E}=0.935\pm 0.274$ vs GC $0.873\pm 0.265$, $W_\mu=0.0524\pm 0.0165$, $W_{\rm non\text{-}ad}/\Delta\mathcal{E}=6.3\%\pm 3.2\%$, and **inner-slab $[0,5)\,d_i$ Boris/GC $= 1.322\pm 0.049$** across all 4 seeds). Thus reduced-mass-ratio models ($m_i/m_e \le 100$) substantially overestimate global electron $\mu$-breaking.

4. **Guide-Field Crossover and Spatial Energy Repartitioning vs. Distance $|x|/d_i$ from the X-Line:**
   - Across $b_g \in \{0.0, 0.1, 0.3, 1.0\}$, laminar curvature $\mu$-breaking shuts off exponentially as predicted by Theorem 3 (at $b_g=1.0$, laminar Boris and Littlejohn GC agree to **$2.87\%$ for protons** [$4.6989$ vs $4.5680$, $W_\mu=0.0003$, $\mathrm{rms}(\ln\mu)=0.173$] and **$0.04\%$ for electrons** [$4.1444$ vs $4.1427$, $W_\mu=0.0001$, $\mathrm{rms}(\ln\mu)=0.005$]), whereas MMS-calibrated turbulence sustains strong $\mu$-breaking even at $b_g=1.0$ (protons: Boris $8.412$ vs GC $6.427$ [$+30.9\%$], $W_\mu=+3.431$, $\mathrm{rms}(\ln\mu)=3.855$; electrons: $W_\mu=+0.0273$ [$>200\times$ laminar], $\mathrm{rms}(\ln\mu)=1.568$, converting a quasi-monoenergetic laminar parallel beam [$E_{p99}/T_0=15.5$] into a broad nonthermal tail [$E_{p99}/T_0=198.8$, $12.8\times$]). At antiparallel $b_g=0$, non-adiabatic turbulence boosts electron energy gain by **$+21.5\%$ over GC** ($0.7144$ vs $0.5878$) with $W_\mu=0.0746$ ($10.4\%$ of $\Delta\mathcal{E}$).
   - **Distance from X-line ($|x|/d_i \in [0, 60]$, exact slab bulk-frame velocity subtraction $\mathbf{v}-\mathbf{u}_{\rm slab}$):**
     - *Protons:* Near the X-line ($0\text{--}10\,d_i$), nonthermal core excess and core heating dominate ($4.7\%\text{--}8.8\%$ bulk, $40.0\%\text{--}45.4\%$ core thermal, $55.3\%\text{--}45.7\%$ nonthermal core excess) with Boris exceeding GC total work by **$4.9\text{--}6.1\times$** ($1.473$ vs $0.300$ and $1.757$ vs $0.289$). Moving into the mid-to-far exhaust ($10\text{--}40\,d_i$, confirmed to $40\text{--}60\,d_i$), laminar reconnection becomes strongly bulk-flow dominated ($73.5\%\text{--}81.2\%$ bulk vs $18.8\%\text{--}26.5\%$ peculiar), and paired turbulent adiabatic GC underpredicts far-exhaust peculiar heating by $2.7\times$ ($E_{\rm pec}=1.056$ vs Boris $2.854$ at $30\text{--}40\,d_i$, $43.3\%$ bulk vs Boris $34.5\%$ bulk), whereas **full-orbit Boris with non-adiabatic $\mu$-breaking sustains a strongly heated exhaust ($27.6\%\text{--}34.5\%$ bulk, $65.5\%\text{--}72.4\%$ peculiar heating)**, closely matching the empirical MMS turbulent exhaust partition ($6.4\%\text{--}30.0\%$ bulk across all 3 events; $22.9\%\text{--}30.0\%$ in the two outflow-jet events vs $53.0\%\text{--}63.5\%$ ion thermal energy).
     - *Electrons ($m_i/m_e=1836.15$):* Non-adiabatic energization is sharply localized to the inner exhaust ($|x| < 10\,d_i$), where peculiar energy accounts for $94.0\%\text{--}99.3\%$ ($63.6\%\text{--}64.6\%$ thermal core, $29.4\%\text{--}35.7\%$ nonthermal excess) and Boris exceeds paired GC total work by **$+28.0\%$** ($0.1663$ vs $0.1299$ in $[0,5)\,d_i$; 4-seed ensemble **$+32.2\%\pm 4.9\%$**) and nonthermal excess by **$+32.1\%$** ($0.0728$ vs $0.0551$), with $W_\mu/W_{\rm tot} = 13.6\%$. Beyond $20\,d_i$, parallel bulk streaming rises to $39.0\%\text{--}60.7\%$ while nonthermal core excess remains $10.4\%\text{--}14.8\%$ and Boris converges within $5.1\%\text{--}9.3\%$ of adiabatic GC.

---

## 2. Literature Search, Prior Art, and Open Gap

### Searches Conducted (through December 27, 2026)
- **arXiv API (`export.arxiv.org/api/query`)**:
  - `all:magnetotail AND all:reconnection AND (all:nonadiabatic OR all:"magnetic moment" OR all:turbulent)`
  - `all:magnetotail AND all:reconnection AND (all:"energy partition" OR all:"radiation belt" OR all:"flow braking")`
  - `all:"magnetic moment" AND all:reconnection AND all:turbulence`
  - `all:Ergun AND all:magnetotail AND all:reconnection`
- **CrossRef, OpenAlex, and Web Search**:
  - DOIs `10.3847/1538-4357/ae0475`, `10.3847/1538-4357/ae8ae6`, `10.1029/2022GL098113`, `10.1007/s11214-025-01143-z`.
  - Queries: `"Electron Acceleration in Magnetic Reconnection-driven Turbulence in the Earth's Magnetotail" Ergun Qi`; `"Kinetic Range of Strong Electric Field Turbulence Associated with Magnetotail Reconnection" Pathak Ergun`; `"energy partition" OR "energy repartitioning" "magnetotail" "reconnection" "radiation belt" OR "flow braking" 2025 OR 2026 arxiv`; `"nonadiabatic" OR "magnetic moment" "magnetotail" "reconnection" "turbulent" 2025 OR 2026`.
- **Full texts downloaded & inspected**: `arXiv:2407.09670` (Nakamura et al. 2025 SSR), `arXiv:2407.20787` (Stawarz et al. 2024 SSR), `arXiv:2509.05518v2` (Mallet et al. Feb 2026 JPP), `arXiv:2504.17928v2` (Rajhans et al. 2025 GRL), `arXiv:2605.29244v1` (R. Wang, Ji et al. May 2026 JGR), `arXiv:2611.02870v1` (Waters et al. Nov 2026), and `arXiv:2612.23531v1` (Y. Wang, Swisdak, Drake et al. Dec 15, 2026). Abstracts/metadata inspected: Ergun et al. (ApJ 993:73, Oct/Nov 2025, `10.3847/1538-4357/ae0475`), Vo, Ergun, Chasapis, Qi, Pathak et al. (PRL Mar 2026).

### Closest Prior Results & What Is New Here
1. **Mallet, Klein, Chandran, Ervin & Bowen (JPP, Feb 2026, `arXiv:2509.05518v2`)**: Derives single-kick ion $\Delta E_\perp \propto \epsilon (J_1(K)/K)\exp(-1/\eta)$ in a uniform strong guide field $B_0$ and single exhaust crossing (Sec. 5), omitting curved weak-$B$ magnetotail sheets, carrier-frequency resonance $\omega_0 \to \Omega_s$, electrons, broadband 4-band spectra, nonthermal tail formation, and distance-from-X-line repartitioning. *New here:* Exact carrier-frequency & 3-profile generalization, broadband optimal $K^*$ integral, curvature-vs-wave crossover $\kappa_B^*$, and full 3D turbulent reconnection validation for both ions and electrons.
2. **Ergun, Qi, Vo et al. (ApJ 993:73, Nov 2025, `10.3847/1538-4357/ae0475`)**: 3D electron test-particle simulations in MMS-based turbulent reconnection fields showing stochastic + Speiser-like orbits dominate nonthermal tails ($>100\times T_0$) with $\sim 75\%$ energization from $E_\perp$ at $f>f_{ci}$. *New here:* Explicit $\mu$-breaking ($W_\mu = \int B\,d\mu$) vs. paired adiabatic Littlejohn GC ($\dot{\mu}\equiv 0$) decomposition across both protons and electrons up to physical $m_i/m_e=1836.15$, causal 4-band and component ablations, guide-field crossover scan, mass-ratio artifact quantification, and distance-from-X-line bulk/thermal/nonthermal repartitioning.
3. **R. Wang, H. Ji et al. (`2605.29244`, May 2026)** & **Y. Wang, Swisdak, Drake et al. (`2612.23531`, Dec 2026)**: MMS studies of bidirectional $\mathbf{j}\cdot\mathbf{E}$ and fluid/guiding-center terms (Fermi $\mathbf{v}_E\cdot\boldsymbol{\kappa}$, compression, $E_\parallel$), staying strictly within guiding-center diagnostics without non-adiabatic $\mu$-breaking kicks. *New here:* Direct 4-SC curlometer $\kappa_{B,i}, \kappa_{B,e}$ distributions and full-orbit vs. GC quantification of the non-adiabatic contribution missed by guiding-center proxies.

---

## 3. Analytical Theory and Symbolic Verification (`analytical_theory.py`)

### Theorem 1: Generalized Single-Kick $\mu$-Breaking Kernel (Arbitrary Polarization, Carrier Frequency, and Pulse Shape)
Consider a charged particle (mass $m$, charge $q$, gyrofrequency $\Omega_s = |q|B_0/m$, gyroradius $\rho_s = v_{\perp 0}/\Omega_s$) in $\mathbf{B}_0 = B_0\hat{\mathbf{z}}$ interacting with a localized oblique wavepacket $\mathbf{E}_\perp(y, z, t) = \epsilon v_{\perp 0} B_0 \operatorname{Re}[\hat{\mathbf{e}} e^{i(k_\perp y + k_\parallel z - \omega_0 t)}] g(\eta \Omega_s t)$, with $\eta = (\tau \Omega_s)^{-1}$ and $K = k_\perp \rho_s$. Transforming to normalized time $T = \Omega_s t$, unperturbed orbit $Y_0 = \sin(T+\phi_0)$, $\dot{Y}_0 = \cos(T+\phi_0)$, and decomposing $\hat{\mathbf{e}} = e_+\hat{\mathbf{e}}_+ + e_-\hat{\mathbf{e}}_-$ into left/right circular polarizations, the Jacobi–Anger expansion $e^{i K \sin u} = \sum_n J_n(K) e^{i n u}$ yields the exact first-order fractional perpendicular energy / magnetic-moment change $\Delta \equiv \lim_{T\to\infty}(v_\perp^2/v_{\perp 0}^2 - 1)/\epsilon$:
$$\Delta(\phi_0) = 2\sum_{n=-\infty}^{\infty} \left[e_+ J_{n-1}(K) + e_- J_{n+1}(K)\right] \operatorname{Re}\!\left[e^{i n \phi_0} F_{\rm pulse}\!\left(n - \tilde{\omega}_{\rm eff},\,\eta\right)\right], \qquad \tilde{\omega}_{\rm eff} \equiv \frac{\omega_0 - k_\parallel v_{\parallel 0}}{\Omega_s},$$
where $F_{\rm pulse}(\nu,\eta) \equiv \int_{-\infty}^\infty \cos(\nu T)\,g(\eta T)\,dT$ for an even real envelope $g(s)=g(-s)$ (note that $\int_{-\infty}^\infty \cos(\nu T)g(\eta T)\,dT = \eta^{-1}\hat{g}(\nu/\eta)$).
- **Exact reduction to Mallet et al. (`2509.05518v2`, Eq. 3.17):** For linearly polarized $E_y$ ($e_+ = e_- = 1/2$), symbolic verification (`sympy`, verified to $<10^{-14}$ for $n=1,2,3$) confirms $\frac{1}{2}[J_{n-1}(K) + J_{n+1}(K)] = \frac{n J_n(K)}{K}$. For $\omega_0=0$ and a Lorentzian pulse $g(s)=(1+s^2)^{-1}$, the exact transform $F_{\rm Lor}(\nu,\eta) = (\pi/\eta)e^{-|\nu|/\eta}$ recovers Mallet's $\exp(-|n|/\eta)$ scaling; for $g(s)=\operatorname{sech}(s)$, $F_{\rm sech} = (\pi/\eta)\operatorname{sech}(\pi|\nu|/(2\eta))$; for Gaussian $g(s)=e^{-s^2/2}$, $F_{\rm Gau} = (\sqrt{2\pi}/\eta)e^{-\nu^2/(2\eta^2)}$.
- **Carrier-frequency resonance lift:** For a real linearly polarized $E_y$ wavepacket $\cos(K\sin(T+\phi_0) - \tilde{\omega}_{\rm eff}T)g(\eta T)$, combining $+n$ and $-n$ terms gives the gyrophase-RMS amplitude
  $$\Delta_{\rm rms}^2 = \sum_{n=1}^{\infty} \frac{1}{2}\left(\frac{2n J_n(K)}{K}\right)^2 \left[F_{\rm pulse}(n-\tilde{\omega}_{\rm eff},\eta) - (-1)^n F_{\rm pulse}(n+\tilde{\omega}_{\rm eff},\eta)\right]^2.$$
  At $\tilde{\omega}_{\rm eff} = 0$, the $(-1)^n$ sign causes **all even harmonics ($n=2,4,\dots$) to cancel identically**, leaving only odd harmonics $n=1,3,\dots$; for general $\tilde{\omega}_{\rm eff}\neq 0$, all integer harmonics $n\ge 1$ contribute, with $n=1$ dominating at $\eta \lesssim 0.5$ via $F_{\rm pulse}(1-\tilde{\omega}_{\rm eff},\eta) + F_{\rm pulse}(1+\tilde{\omega}_{\rm eff},\eta)$ (in `bench_mallet`, where $\eta=0.15$ and $\tilde{\omega}_{\rm eff}\le 1$, the $n=2$ contribution is $<10^{-4}$ relative to $n=1$, so the $n=1,3$ formula already agrees with Boris to $\le 5.3\times 10^{-3}$). As $\tilde{\omega}_{\rm eff} \to 1$, the exponential suppression $e^{-|1-\tilde{\omega}_{\rm eff}|/\eta}$ vanishes continuously, uniting non-resonant Mallet stochastic kicks ($\tilde{\omega}_{\rm eff}=0$) with cyclotron-resonant kicks ($\tilde{\omega}_{\rm eff}=1$).

### Theorem 2: Broadband Turbulent $\mu$-Diffusion and Optimal Scale $K^* = k_\perp^* \rho_s$
For a broadband perpendicular electric spectrum $P_E(K) \propto K^{-\alpha_E}$ with $\eta(K) = \eta_0 K^\nu$ ($\nu=1$ advective sweeping; $\nu=2$ dispersive KAW/whistler scaling), the logarithmic non-adiabatic diffusion density scales as
$$\frac{d D_{\mu\mu}}{d \ln K} \propto K^{1-\alpha_E} \left(\frac{J_1(K)}{K}\right)^2 \frac{1}{\eta(K)}\exp\!\left(-\frac{2}{\eta(K)}\right).$$
The large-$K$ saddle-point ($K > 1$, envelope $(J_1/K)^2 \sim K^{-3}$) predicts $K_{\rm saddle} = [2\nu / (\eta_0(\alpha_E + \nu + 2))]^{1/\nu}$. Numerical evaluation (`analytical_results.json`) for empirical MMS Band II–III slopes ($\alpha_E = 1.2\text{--}1.8$, $\nu=2$) gives:
- $\eta_0 = 0.15$: $K^* = 2.15\text{--}2.22$, $\eta^* = 0.70\text{--}0.74$, with **$88.9\%\text{--}92.2\%$** of total diffusion in $K\in[0.3, 3.0]$.
- $\eta_0 = 0.30$: $K^* = 1.72\text{--}1.80$, $\eta^* = 0.89\text{--}0.97$, with **$97.1\%\text{--}98.1\%$** in $K\in[0.3, 3.0]$.
- $\eta_0 = 0.60$: $K^* = 1.33\text{--}1.42$, $\eta^* = 1.06\text{--}1.21$, with **$99.1\%\text{--}99.5\%$** in $K\in[0.3, 3.0]$.
Crucially, inside low-$B$ neutral-sheet depressions ($B_{\rm loc}/B_0 \ll 1$), $f_{ce,\rm loc} \propto B_{\rm loc}$ shifts downward into the MMS Band III lower-hybrid/whistler electric-field peak, amplifying $\eta_e$ and $D_{\mu\mu,e}$ exponentially. Conversely, for protons interacting with Band III ($K = k_\perp\rho_i \gg 5$), $(J_1(K)/K)^2 \propto K^{-3}$ suppresses proton diffusion by $>10^{-3}$.

### Theorem 3: Exact Trajectory Energy Identity & Unified Curvature-vs-Wave Crossover
Decomposing $\mathbf{v} = v_\parallel \hat{\mathbf{b}} + \mathbf{v}_E + \mathbf{w}_\perp$ with $\mathbf{E} = E_\parallel\hat{\mathbf{b}} - \mathbf{v}_E\times\mathbf{B}$ and $\mu_E = m|\mathbf{w}_\perp|^2/(2B)$, symbolic verification (`analytical_theory.py`, all 5 checks exact to $0$) proves:
$$\frac{d\mathcal{E}}{dt} = q\mathbf{E}\cdot\mathbf{v} = q E_\parallel v_\parallel + q\mathbf{E}_\perp\cdot\mathbf{w}_\perp, \qquad W_\mu \equiv \int_{t_0}^{t_1} B\frac{d\mu_E}{dt}\,dt = \left[\mu_E B\right]_{t_0}^{t_1} - \int_{t_0}^{t_1} \mu_E \left(\frac{\partial B}{\partial t} + \mathbf{v}\cdot\nabla B\right) dt.$$
In the simulations, $\mathbf{v}_E$ is computed using the **total** local electric and magnetic fields regularized smoothly at nulls via $B_{\rm reg} = \sqrt{B^2 + B_{\rm reg,0}^2}$ ($B_{\rm reg,0}=0.15$), $\mathbf{v}_{E,\rm reg} = (\mathbf{E}\times\mathbf{B})/B_{\rm reg}^2$, and $\mu_E = m|\mathbf{w}_\perp|^2/(2 B_{\rm reg})$ (verified below to yield $W_\mu = 1.53\times 10^{-5}$ in a large-amplitude adiabatic MHD wave, eliminating $\mathbf{E}\times\mathbf{B}$ sloshing contamination). Because $\Delta\mathcal{E}_\perp = W_\mu + \int \mu_E dB_{\rm reg}$, $W_\mu$ can differ in magnitude or sign from $\Delta\mathcal{E}$ whenever particles break $\mu$ while simultaneously undergoing betatron cooling/heating ($\int \mu_E dB_{\rm reg}$) or mirror-force pitch-angle conversion.

Equating the Büchner–Zelenyi curvature jump $|\Delta\mu/\mu|_{\rm curv} \approx A_{\rm BZ} e^{-c_{\rm BZ}\kappa_B^2}$ ($A_{\rm BZ}\approx 1.5, c_{\rm BZ}\approx 0.65$) to the Lorentzian wave-kick jump at $K=1$ yields the crossover boundary $\kappa_B^* = \sqrt{c_{\rm BZ}^{-1}\ln(A_{\rm BZ}/|\Delta\mu/\mu|_{\rm wave})}$: for $\epsilon_E = 0.3$, $\kappa_B^* = 2.48, 1.83, 1.60, 1.57$ at $\eta = 0.2, 0.4, 0.7, 1.0$ (and $\kappa_B^* = 1.18\text{--}2.68$ across $\epsilon_E \in [0.15, 0.6]$). For $\kappa_B > \kappa_B^*$, wave kicks dominate $\mu$-breaking.

---

## 4. Live MMS 4-Spacecraft Empirical Calibration (`mms_calibration.py`)

We downloaded live L2 burst data from NASA CDAWeb (`MMS{1..4}_FGM_BRST_L2`, `MMS{1..4}_MEC_SRVY_L2_EPHTS04D`, `MMS1_FPI_BRST_L2_{DIS,DES}-MOMS`, `MMS1_EDP_BRST_L2_DCE`, `MMS1_SCM_BRST_L2_SCB`) for three canonical turbulent magnetotail reconnection events (Ergun+2018/2020/2025; Y. Wang, Swisdak, Drake+Dec 2026 `arXiv:2612.23531`). For every event, the 4-spacecraft curlometer time grid is strictly trimmed to the common temporal overlap of all 4 FGM and MEC files (zero edge-clamped ephemeris interpolation). High-frequency EDP/SCM spectra are evaluated on 90 s (`2017-07-26`) and 45 s (`2017-08-01`, `2019-08-31`) turbulent sub-windows inside the 260–285 s FGM burst intervals (Band I $\delta B$ uses the full FGM window to resolve $0.03\text{ Hz}\text{--}f_{ci}$, while Band I $\delta E$ uses the HF sub-window).

| Event (UTC burst window) | $B_{0,\rm rms}$ (nT) | $B_{\rm med}$ (nT) | $n_0$ ($\text{cm}^{-3}$) | $T_i / T_e$ (keV) | $\beta_i$ | $L_{\rm tet}$ (km) | $\kappa_{B,i}<3$ ($<1$) | $\kappa_{B,e}<3$ ($<1$) | Bulk / $T_i$ / $T_e$ plasma share |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `2017-07-26` (07:26:15–07:31:00) | 10.71 | 9.09 | 0.0407 | 4.02 / 9.53 | 0.58 | 16.2 | **87.4%** (28.8%) | **11.9%** (0.53%) | 6.4% / 53.0% / 40.7% |
| `2017-08-01` (11:23:15–11:27:45) | 12.11 | 10.13 | 0.6783 | 2.59 / 0.32 | 4.82 | 15.0 | **80.4%** (19.0%) | **1.8%** (0.15%) | 30.0% / 63.5% / 6.5% |
| `2019-08-31` (11:54:50–11:59:10) | 23.81 | 19.13 | 0.4133 | 6.31 / 1.47 | 1.85 | 48.6 | **68.7%** (21.4%) | **2.8%** (0.16%) | 22.9% / 62.6% / 14.6% |

*(Robustness check restricting to curlometer quality $|\nabla\cdot\mathbf{B}|/|\nabla\times\mathbf{B}|<0.5$ changes $\kappa_{B,i}<3$ by $\le 4.9\text{ pp}$ and $\kappa_{B,e}<3$ by $\le 1.4\text{ pp}$ across all 3 events.)*

**4-Band Empirical Fluctuation Calibration (Cross-Event Medians across the 3 MMS Events):**

| Frequency Band | Range | Median $\delta B/B_0$ | Median $\delta E_\perp/(v_A B_0)$ | Median $\delta E'_\perp/(v_A B_0)$ | Median $\delta E_\parallel/\delta E_\perp$ | $\delta E_\perp/\delta B$ ($v_A$) |
|---|---|---:|---:|---:|---:|---:|
| Band I (MHD) | $0.03\text{ Hz}\text{--}f_{ci}$ | **0.5527** | 0.6262 | **0.428** | **0.0801** | 1.13–1.94 |
| Band II (Ion-Kinetic/Hall) | $f_{ci}\text{--}f_{lh}$ | **0.1760** | 0.6213 | **0.540** | **0.1785** | 2.62–6.03 |
| Band III (LH/Whistler) | $f_{lh}\text{--}f_{ce}$ | **0.00608** | 0.3323 | **0.332** | **0.3187** | 35.6–94.4 |
| Band IV (Electron-Kinetic) | $f_{ce}\text{--}3.5\text{ kHz}$ | **0.00047** | 0.0175 | **0.0175** | **1.3677** | 25.5–141.1 |

---

## 5. Simulation Design and Limiting-Case Benchmarks (`sim_reconnection.cpp`)

### Field Model, Exact Maxwell Consistency, and Methodological Disclosures
Normalized to upstream ion units ($L_0=d_i$, $V_0=v_A$, $T_0=\Omega_{ci}^{-1}$, $B_0=1$, $E_0=v_A B_0$, $\mathcal{E}_0=m_i v_A^2$):
- **Background 2.5D magnetotail reconnection field:** $B_{0x}=\tanh(z/\delta_0)$, $B_{0z}=b_{z0}\tanh(x/L_n)$, $B_{0y}=b_g + 2 b_{\rm Hall}\tanh(x/L_n)(z/\delta_0)\operatorname{sech}^2(z/\delta_0)$, with $\delta_0=1$, $L_n=4$, $b_{z0}=0.15$, $b_{\rm Hall}=0.15$, $E_{0y}=E_{\rm rec}=0.10$ ($\nabla\cdot\mathbf{B}_0\equiv 0$, $\nabla\times\mathbf{E}_0\equiv 0$).
- **3D 4-band broadband turbulence:** Sum of $N_k$ oblique 3D modes over Bands I–IV ($\omega \in [0.08, 1], [1, \omega_{lh}], [\omega_{lh}, \Omega_e], [\Omega_e, 2\Omega_e]$; Band I wavenumber range $k \in [0.18, 1.20]\,d_i^{-1}$ so inductive $-\partial_t\delta\mathbf{A}$ does not overshoot target $\delta E'_\perp$ and $\delta\phi$ is never clamped to zero) confined by a smooth Gaussian exhaust envelope $w(z)=\exp(-z^2/(2 w_{\rm turb}^2))$ ($w_{\rm turb}=4\,d_i$) via potentials $\delta\mathbf{B}=\nabla\times(w\delta\mathbf{A})$, $\delta\mathbf{E}_{\rm em}=-\partial_t(w\delta\mathbf{A})$, $\delta\mathbf{E}_{\rm es}=-\nabla(w\delta\phi)$, calibrated to the exact cross-event median MMS plasma-frame $(\delta B/B_0, \delta E'_\perp/(v_A B_0), \delta E_\parallel/\delta E_\perp)$ per band.
  - *Nyquist-safe mode cap & mass-ratio scaling disclosures:* To prevent temporal aliasing, modes with $\omega > \omega_{\rm nyq,safe} = 0.35/\Delta t$ are skipped (`N_modes_active` recorded in every run): in `p_base_full` ($\Delta t=0.02$, $\omega_{\rm nyq,safe}=17.5$), Bands III–IV are skipped (`N_modes_active = 32` of $64$, justified by the explicit `band3_LH` ablation at $\Delta t=0.001$, `N_modes_active=64`, showing zero proton energization from Band III). Across the electron mass-ratio scan ($m_i/m_e = 100, 400, 1836.15$), band frequency edges $(\omega_{lh}, \Omega_e)$ scale physically with $m_i/m_e$ while geometric wavenumber bands $(k_{\rm lo}, k_{\rm hi})$ in $d_i^{-1}$ remain fixed. In the `no_Epar` component ablation (`field_mode=3`), projecting out $(\delta\mathbf{E}\cdot\hat{\mathbf{b}})\hat{\mathbf{b}}$ is a diagnostic non-Faraday projection (while `EM_only`, `ES_only`, and all full/band runs satisfy $\nabla\times\mathbf{E}=-\partial_t\mathbf{B}$ identically).
- **Solvers, Exact Slab Bulk Frame, & Trajectory Work Decomposition:** Synchronized Velocity-Verlet Boris (machine-precision single-step energy identity $\Delta\mathcal{E} = q\Delta t\,\mathbf{E}\cdot\mathbf{v}_{\rm mid}$) paired on identical initial conditions with RK4 symplectic Littlejohn adiabatic GC ($\dot{\mu}\equiv 0$, including the time-derivative $\mathbf{E}^* = \mathbf{E} - \frac{m v_\parallel}{q}\partial_t\hat{\mathbf{b}}_{\rm reg}$ term and smooth asymptotic regularization $B_{\rm reg}=\sqrt{B^2+0.15^2}$, $f_{c,t} = (1+\epsilon_{c,t}^2)^{-1/2}$ maintaining $B_\parallel^* \ge 0.35 B_{\rm reg}$ smoothly without floor kinks; GC work rates are accumulated with exact $1/B_\parallel^*$ factors along every RK4 step, closing $W_{\parallel,0}+W_{\parallel,\rm turb}+W_{\rm Fermi}+W_{\rm beta}=\Delta\mathcal{E}_{\rm GC}$ to $7\times 10^{-7}$ at $b_g=1.0$ and $0.3\%\text{--}1.7\%$ at $b_g=0\text{--}0.1$ where neutral-sheet regularization is active). Along every Boris step, trajectories are classified as **demagnetized** ($B<0.15$, $\rho_{\rm loc}|\nabla B|/B \ge 0.5$, or $\kappa_B \le 1.5$, accumulating $W_{\rm demag} = \int_{\rm demag} q\mathbf{E}\cdot\mathbf{v}\,dt$) vs. **magnetized** (accumulating $W_{\parallel,0}, W_{\parallel,\rm turb}, W_{\rm Fermi}, W_{\rm beta}$), giving $W_{\rm non\text{-}ad} \equiv W_{\rm tot} - (W_{\parallel,0} + W_{\parallel,\rm turb} + W_{\rm Fermi} + W_{\rm beta}) = W_{\rm demag} + W_{\rm non\text{-}ad,mag}$ alongside exact total-$\mathbf{v}_{E,\rm reg}$ $W_\mu = \Delta(\mu_E B_{\rm reg}) - \int \mu_E\,dB_{\rm reg}$. Slab and final distributions subtract the exact slab/ensemble 3D bulk velocity $\mathbf{u}_{\rm slab} = \langle\mathbf{v}\rangle_{\rm slab}$ before computing peculiar energies $K_{\rm pec} = \frac{1}{2}m|\mathbf{v}-\mathbf{u}_{\rm slab}|^2$ (+ $\mu B_{\rm reg}$ for GC), ensuring $E_{\rm bulk} + E_{\rm pec} \equiv \langle E_{\rm lab}\rangle$ identically.

### Limiting-Case Benchmarks (All Passed)
1. **Benchmark A — Mallet et al. (`2509.05518v2`) & Carrier-Frequency Lift (`bench_mallet`):** Across 13 non-zero cases ($\epsilon=10^{-4}$, $\Delta t=0.005$, $32$ gyrophases), Boris matches Theorem 1 to relative error **$1.8\times 10^{-6}\text{--}1.3\times 10^{-5}$** (sech/Gaussian) and **$7.5\times 10^{-5}\text{--}5.3\times 10^{-3}$** (Lorentzian, including $\eta=0.15$ carrier scan $\omega_0/\Omega_s = 0 \to 0.5 \to 0.85 \to 1.0$: $\Delta_{\rm rms} = 0.03333 \to 0.4654 \to 4.795 \to 12.965$, $389\times$ amplification). On the 14th zero-crossing check at the Bessel zero $J_1(3.8317)\approx 0$, $n=1$ vanishes cleanly to $1.11\times 10^{-4}$.
2. **Benchmark B — Büchner–Zelenyi Curved Sheet (`bench_bz`, $\delta B=0, E=0$):** Across $\kappa_B \in \{0.5, 0.8, 1.0, 1.3, 1.6, 2.0, 2.5, 3.0, 4.0, 5.0\}$ ($64/64$ crossings each), $\mathrm{rms}(\Delta\mu/\mu)$ peaks at $0.6279$ ($\kappa_B=1.3$) and decays exponentially through $0.3585$ ($\kappa_B=2.0$), $0.0771$ ($2.5$), $0.0132$ ($3.0$), $1.01\times 10^{-4}$ ($4.0$), and $2.08\times 10^{-6}$ ($5.0$), matching $\exp(-c_{\rm BZ}\kappa_B^2)$ with $c_{\rm BZ}=0.64\text{--}0.70$ over $\kappa_B\in[2.0, 4.0]$ ($0.582$ fitted over $[2.0, 5.0]$), while energy is conserved to $|\Delta\mathcal{E}/\mathcal{E}_0| \le 2.9\times 10^{-13}$.
3. **Benchmark C — Maxwell Consistency, Energy Identity, Adiabatic MHD-Wave $W_\mu$ Null, and Boris–GC Equivalence (`bench_conservation`):** $\max|\nabla\cdot\mathbf{B}| = 3.64\times 10^{-17}$, $\max|\nabla\times\mathbf{E}+\partial_t\mathbf{B}|_{\rm FD} = 2.09\times 10^{-9}$ ($h=10^{-5}$), $\max|\Delta\mathcal{E}-\int q\mathbf{E}\cdot\mathbf{v}\,dt| = 3.27\times 10^{-13}$. In the laminar strong-guide-field adiabatic test ($b_g=2.0, \delta B=0$), Boris ($\mathcal{E}_{\rm pec}=1.7297435$) and Littlejohn GC ($1.7297616$) agree to **$1.04\times 10^{-5}$** with $\langle W_\mu\rangle = 1.47\times 10^{-5}$. In the large-amplitude **adiabatic MHD wave null test** ($\omega/\Omega_i=0.05$, $\delta B=\delta E=0.541$, $T_0=0.10$), total-$\mathbf{v}_{E,\rm reg}$ gives **$\langle W_\mu\rangle = 1.53\times 10^{-5}$** ($\mathrm{rms}(\ln\mu)=0.0263$), confirming complete immunity to $\mathbf{E}\times\mathbf{B}$ sloshing. Across all **59 production and convergence runs** in `sim_results.json`, $\max|\Delta\mathcal{E}-W_{\rm tot}| \le 6.47\times 10^{-12}$.

---

## 6. Main Quantitative Results (`sim_results.json`, `slab_partition.csv`)

### 6.1 Causal Band and Field-Component Ablation: Protons vs. Electrons
*(Baseline: $\beta_{i,\rm up}=0.20, \beta_{e,\rm up}=0.05, b_g=0.10, L_x=40\,d_i$, MMS median plasma-frame turbulence; energies in $m_i v_A^2$.)*

| Run (Species / $m_i/m_e$) | Boris $\Delta\mathcal{E}$ | GC $\Delta\mathcal{E}$ | $W_\mu$ | $W_{\rm non\text{-}ad}$ | $W_{\rm demag}$ | $W_{\parallel,\rm turb}$ | $\mathrm{rms}(\ln\mu/\mu_0)$ | $E_{p99}/T_0$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **Proton** laminar ($\delta B=0$) | 1.3650 | 0.5329 | 0.0642 | 1.0225 | 0.7909 | 0.0000 | 1.425 | 12.7 |
| **Proton** Band I (MHD) only | 5.2649 | — | 1.7633 | 5.2825 | 3.4791 | 0.0107 | 3.089 | 104.8 |
| **Proton** Band II (Ion-Kin) only | 4.3031 | — | **2.5378** | 4.1344 | 2.7109 | 0.0666 | 2.719 | 79.8 |
| **Proton** Band III (LH/Whist) only | **1.3610** | — | **0.0041** | **1.0255** | 0.8070 | 0.0079 | 1.873 | **13.4** |
| **Proton** Full MMS (`base_full`) | **6.5550** | **1.9370** | **2.1050** | **6.2494** | **4.9219** | 0.0393 | **3.535** | **150.0** |
| **Proton** `no_Epar` ($\delta E_\parallel=0$) | **6.5464** | — | 1.6396 | 6.2563 | 4.9271 | 0.0000 | 3.524 | **147.3** |
| **Proton** `EM_only` / `ES_only` | 8.3381 / 4.5515 | — | 3.3361 / 2.5059 | 7.9720 / 4.5492 | 6.9306 / 1.2842 | 0.0319 / 0.1267 | 4.151 / 2.549 | 148.5 / 73.6 |
| **Electron** ($400$) laminar | 0.1809 | 0.1714 | 0.0012 | 0.0120 | 0.0091 | 0.0000 | 0.698 | 14.6 |
| **Electron** ($400$) Band I (MHD) | 0.2064 | — | **0.0127** | **0.0180** | 0.0110 | 0.0125 | **0.939** | 41.3 |
| **Electron** ($400$) Band II (Ion-Kin) | 0.6003 | — | **0.0538** | **0.0592** | 0.0353 | 0.4624 | **1.742** | 80.8 |
| **Electron** ($400$) Band III (LH/Whist) | 0.3119 | — | **0.0435** | **0.0712** | 0.0127 | 0.1053 | **1.858** | 37.0 |
| **Electron** ($400$) Band IV ($>f_{ce}$) | 0.1851 | — | 0.0019 | 0.0126 | 0.0092 | 0.0020 | 0.817 | 15.6 |
| **Electron** ($400$) Full (`base_400`) | 0.5497 | 0.4425 | 0.0636 | 0.0449 | 0.0136 | 0.5624 | 1.992 | 90.9 |
| **Electron** ($400$) `no_Epar` | 0.2768 | — | 0.0317 | 0.0430 | 0.0012 | 0.0000 | 1.445 | 44.7 |
| **Electron** ($1836.15$) laminar | 0.2078 | 0.2042 | 0.0010 | 0.0071 | 0.0053 | 0.0000 | 0.364 | 15.2 |
| **Electron** ($1836.15$) Band II only | 0.5638 | — | **0.0267** | 0.0176 | 0.0098 | 0.4514 | **1.387** | **69.8** |
| **Electron** ($1836.15$) Band III only | 0.3398 | — | **0.0251** | **0.0368** | 0.0096 | 0.1213 | **1.673** | **35.1** |
| **Electron** ($1836.15$) Band IV only | 0.2087 | — | 0.0016 | 0.0076 | 0.0054 | 0.0000 | 0.489 | 13.8 |
| **Electron** ($1836.15$) Full (`mr_1836_full`) | **0.4220** | **0.3794** | **0.0232** | **0.0019** | 0.0014 | 0.4760 | **1.494** | **67.8** |
| **Electron** ($100$) Full (`mr_100_full`) | 0.8300 | 0.6066 | 0.1471 | 0.1521 | 0.0785 | 0.7103 | 2.666 | 138.8 |

*(Note: In `proton/band3_LH`, `rms(ln mu)=1.873` reflects rapid reversible high-frequency $\mathbf{v}_E$-frame oscillation at $k_\perp\rho_i\gg 1$ with virtually zero irreversible heating: $W_\mu=0.0041$, $\Delta\mathcal{E}=1.3610$ vs laminar $1.3650$. Across 4 seeds at $m_i/m_e=1836.15$, `band3` yields $\Delta\mathcal{E}=0.3592\pm 0.0065$, $W_\mu=0.02456\pm 0.00079$, $W_{\rm non\text{-}ad}=0.0371\pm 0.0025$; full spectrum yields $\Delta\mathcal{E}=0.935\pm 0.274$ vs GC $0.873\pm 0.265$, $W_\mu=0.0524\pm 0.0165$, inner-slab Boris/GC $= 1.322\pm 0.049$.)*

### 6.2 Guide-Field Crossover ($b_g = 0 \to 1.0$) and Turbulence Amplitude Scan
| Species & Case | $b_g=0.0$ (Boris / GC / $W_\mu$ / $\mathrm{rms}\ln\mu$) | $b_g=0.1$ | $b_g=0.3$ | $b_g=1.0$ |
|---|---|---|---|---|
| **Proton laminar** | 1.179 / 0.325 / 0.137 / 1.24 | 1.365 / 0.533 / 0.064 / 1.43 | 2.108 / 1.607 / 0.017 / 0.94 | **4.699 / 4.568** / 0.0003 / **0.17** |
| **Proton turbulent** | 6.618 / 1.788 / 0.951 / 3.51 | 6.555 / 1.937 / 2.105 / 3.54 | 6.569 / 3.340 / 2.846 / 3.57 | **8.412 / 6.427** / **3.431** / **3.86** |
| **Electron (400) laminar** | 0.010 / -0.009 / 0.012 / 1.37 | 0.181 / 0.171 / 0.0012 / 0.70 | 1.198 / 1.195 / 0.0007 / 0.044 | **4.144 / 4.143** / 0.0001 / **0.005** |
| **Electron (400) turbulent** | **0.714 / 0.588** / **0.075** / 2.13 | 0.550 / 0.443 / 0.064 / 1.99 | 0.756 / 0.750 / **0.051** / **1.78** | 1.966 / 1.967 / **0.027** / **1.57** |

*Turbulence-amplitude scaling (protons, $b_g=0.1$):* $\text{scale} = 0.0 \to 0.5 \to 1.0 \to 1.5$ yields Boris $\Delta\mathcal{E} = 1.365 \to 3.840 \to 6.555 \to 8.410$ vs. GC $0.533 \to 0.869 \to 1.937 \to 3.254$, $W_\mu = 0.064 \to 1.536 \to 2.105 \to 1.549$, and $E_{p99}/T_0 = 12.7 \to 80.9 \to 150.0 \to 212.3$.

### 6.3 Spatial Energy Repartitioning vs. Distance $|x|/d_i$ from the X-Line (`slab_partition.csv`)
*(Exact slab bulk-frame subtraction $K_{\rm pec}=\frac{1}{2}m|\mathbf{v}-\mathbf{u}_{\rm slab}|^2$ [+ $\mu B_{\rm reg}$ for GC]; core Maxwellian temperature $T_{\rm core} = K_{25}/0.6061907$; $\mathcal{E}_{\rm th,core}=\min(\frac{3}{2}T_{\rm core},\mathcal{E}_{\rm pec})$, $\mathcal{E}_{\rm nt,core}=\mathcal{E}_{\rm pec}-\mathcal{E}_{\rm th,core}$, summing with $\mathcal{E}_{\rm bulk}$ to $100\%$.)*

**Protons (`p_base_full`, Boris vs. paired Adiabatic GC; extended `[40,60)` from `p_Lx_60`):**

| Slab $|x|/d_i$ | Boris: Bulk / Th / NT-core | GC: Bulk / Th / NT-core | Boris $E_{\rm pec}$ vs. GC $E_{\rm pec}$ | Boris $W_{\rm tot}$ vs. GC $W_{\rm tot}$ | Boris $W_\mu$ / $W_{\rm non\text{-}ad}$ | $\mathrm{rms}(\ln\mu)$ |
|---|---|---|---:|---:|---:|---:|
| $[0, 5)$ | 4.7% / 40.0% / **55.3%** | 0.2% / 42.0% / 57.8% | 1.555 vs. 0.742 (**+110%**) | **1.473 vs. 0.300 (4.9$\times$)** | 0.646 / 1.494 | 3.01 |
| $[5, 10)$ | 8.8% / 45.4% / **45.7%** | 4.3% / 42.2% / 53.5% | 1.735 vs. 0.650 (**+167%**) | **1.757 vs. 0.289 (6.1$\times$)** | 0.775 / 1.732 | 2.94 |
| $[10, 20)$ | 18.9% / **75.8%** / 5.3% | 19.0% / 40.4% / 40.6% | 2.795 vs. 0.846 (**+230%**) | **3.282 vs. 0.633 (5.2$\times$)** | 1.473 / 3.161 | 3.28 |
| $[20, 30)$ | 27.6% / **72.4%** / 0.0% | 31.6% / 40.6% / 27.7% | 2.988 vs. 0.974 (**+207%**) | **3.953 vs. 1.010 (3.9$\times$)** | 2.160 / 3.733 | 3.18 |
| $[30, 40)$ | **34.5% / 65.5%** / 0.0% | **43.3% / 35.9%** / 20.8% | **2.854 vs. 1.056 (+170%)** | **4.177 vs. 1.442 (2.9$\times$)** | 2.483 / 3.937 | 2.96 |
| $[40, 60)$ (`Lx=60`) | 37.9% / 62.1% / 0.0% | — | 2.625 | 4.054 | 2.505 / 3.896 | 3.01 |

*(Physical interpretation of `NT-core = 0.0%` at $20\text{--}60\,d_i$ in Boris vs. `20.8%–27.7%` in GC: in the exact slab bulk frame, strong non-adiabatic $\mu$-breaking isotropizes and heats the entire proton core into a broad flat-top/shell distribution with $K_{25} > 0.404\,E_{\rm pec}$ so $\frac{3}{2}T_{\rm core} \ge E_{\rm pec}$, whereas adiabatic GC preserves an unheated cold core alongside a small accelerated tail; compare laminar Boris at $[30,40)\,d_i$: `81.2%` bulk / `17.7%` thermal / `1.1%` NT-core, $E_{\rm pec}=0.252$.)*

**Electrons at Physical Mass Ratio $m_i/m_e = 1836.15$ (`e_mr1836_full`, Boris vs. paired Adiabatic GC):**

| Slab $|x|/d_i$ | Boris: Bulk / Th / NT-core | GC: Bulk / Th / NT-core | Boris $E_{\rm pec}$ vs. GC $E_{\rm pec}$ | Boris $W_{\rm tot}$ vs. GC $W_{\rm tot}$ | Boris $W_\mu$ / $W_{\rm non\text{-}ad}$ | $\mathrm{rms}(\ln\mu)$ |
|---|---|---|---:|---:|---:|---:|
| $[0, 5)$ | 0.7% / 63.6% / **35.7%** | 1.0% / 66.3% / 32.7% | **0.2026 vs. 0.1668 (+21.5%)** | **0.1663 vs. 0.1299 (+28.0%)** | **0.0226 / -0.0008** | **1.43** |
| $[5, 10)$ | 6.0% / 64.6% / **29.4%** | 7.7% / 65.3% / 27.0% | **0.2056 vs. 0.1780 (+15.5%)** | **0.1812 vs. 0.1555 (+16.5%)** | 0.0117 / 0.0043 | 1.22 |
| $[10, 20)$ | 16.4% / 60.1% / 23.4% | 19.3% / 58.0% / 22.7% | 0.2110 vs. 0.1942 (+8.7%) | 0.2155 vs. 0.2036 (+5.8%) | 0.0075 / 0.0036 | 1.08 |
| $[20, 30)$ | 39.0% / 46.3% / 14.8% | 40.5% / 46.2% / 13.3% | 0.2399 vs. 0.2232 (+7.5%) | 0.3538 vs. 0.3367 (+5.1%) | 0.0070 / 0.0036 | 0.96 |
| $[30, 40)$ | 60.7% / 28.8% / 10.4% | 60.5% / 30.2% / 9.3% | 0.2218 vs. 0.2057 (+7.8%) | 0.5259 vs. 0.4812 (+9.3%) | 0.0042 / 0.0009 | 1.04 |

*(In `e_mr1836_full` `[0,5)`, $W_\mu / W_{\rm tot} = 0.0226 / 0.1663 = 13.6\%$ directly measures irreversible $\mu$-breaking work, while $W_{\rm non\text{-}ad} = -0.0008$ is slightly negative on `seed=42` due to finite-Larmor-radius cancellation in the guiding-center proxy subtraction; across the 4-seed `e1836` ensemble, inner-slab Boris/GC is $1.322 \pm 0.049$ and global $W_{\rm non\text{-}ad}/\Delta\mathcal{E} = 6.3\% \pm 3.2\%$.)*

---

## 7. Convergence Tables Including One Size Beyond (`convergence_tables.csv`, `nk_ensemble_convergence.json`)

### 7.1 Time-Step Convergence (Protons fixed-$\omega_{\rm cap}=17.5$ & variable-$\omega_{\rm cap}$; Electrons $m_i/m_e=400$ and Physical $m_i/m_e=1836.15$)
| Axis / Value | $\Delta\mathcal{E}$ | $W_\mu$ | $W_{\rm non\text{-}ad}$ | $\mathrm{rms}(\ln\mu/\mu_0)$ | $\max|\Delta\mathcal{E}-W_{\rm tot}|$ | Rel. shift vs. prod |
|---|---:|---:|---:|---:|---:|---:|
| Proton $\Omega_i\Delta t = 0.04$ (fixed $\omega_{\rm cap}=17.5$) | 6.5651 | 2.1175 | 6.2596 | 3.535 | $1.35\times 10^{-13}$ | $+0.15\%$ |
| Proton $\Omega_i\Delta t = 0.02$ (**prod**) | **6.5550** | **2.1050** | **6.2494** | **3.535** | $2.01\times 10^{-13}$ | ref |
| Proton $\Omega_i\Delta t = 0.01$ (fixed $\omega_{\rm cap}$) | 6.5612 | 2.1192 | 6.2584 | 3.537 | $3.69\times 10^{-13}$ | $+0.09\%$ |
| Proton $\Omega_i\Delta t = 0.005$ (**beyond**, fixed $\omega_{\rm cap}$) | **6.5673** | **2.1239** | **6.2640** | **3.536** | $4.23\times 10^{-13}$ | **$+0.19\%$** |
| Proton $\Omega_i\Delta t = 0.04 \to 0.01 \to 0.005$ (unfixed $\omega_{\rm cap}$) | 6.7946 $\to$ 6.5647 $\to$ 6.4543 | 1.8763 $\to$ 2.2190 $\to$ 2.2198 | 6.5610 $\to$ 6.2787 $\to$ 6.1900 | 3.508 $\to$ 3.542 $\to$ 3.423 | $3.52\times 10^{-13}$ | $-1.54\%$ (adds Band III modes) |
| Electron ($400$) $\Omega_e\Delta t = 0.10$ | 0.5596 | 0.0687 | 0.0386 | 2.052 | $5.68\times 10^{-14}$ | $+1.81\%$ |
| Electron ($400$) $\Omega_e\Delta t = 0.05$ (**prod**) | **0.5497** | **0.0636** | **0.0450** | **1.992** | $1.04\times 10^{-13}$ | ref |
| Electron ($400$) $\Omega_e\Delta t = 0.025$ (**beyond**) | **0.5568** | **0.0665** | **0.0389** | **2.036** | $1.35\times 10^{-13}$ | **$+1.30\%$** |
| Electron ($400$) `diag_stride` $= 4$ vs. $1$ | 0.54967 vs. 0.54967 | 0.06363 vs. 0.06362 | 0.04495 vs. 0.04500 | 1.9923 vs. 1.9923 | $1.04\times 10^{-13}$ | **$0.000\%$** |
| **Electron ($1836.15$)** $\Omega_e\Delta t = 0.08, N_p=1500$ (**prod**) | **0.4220** | **0.0232** | **0.0019** | **1.495** | $8.19\times 10^{-14}$ | ref (inner $W_{\rm tot}=0.1663$) |
| **Electron ($1836.15$)** $\Omega_e\Delta t = 0.04, N_p=1500$ (**beyond**) | **0.4193** | **0.0235** | **0.0020** | **1.484** | $1.20\times 10^{-13}$ | **$-0.62\%$** (inner $W_{\rm tot}=0.1641$) |
| **Electron ($1836.15$)** $\Omega_e\Delta t = 0.08, N_p=3000$ (**beyond**) | **0.4279** | **0.0244** | **0.0056** | **1.460** | $8.19\times 10^{-14}$ | **$+1.42\%$** (inner $W_{\rm tot}=0.1691$) |

### 7.2 Complete $N_p$, $L_x/d_i$, Single-Seed, and Multi-Seed Ensemble ($N_k$) Convergence
| Axis / Value | $\Delta\mathcal{E}$ | $W_\mu$ | $W_{\rm non\text{-}ad}$ | $\mathrm{rms}(\ln\mu)$ | `frac_exited` / Notes |
|---|---:|---:|---:|---:|---|
| Proton $N_p = 4{,}000 \to 16{,}000$ (**prod**) $\to 32{,}000 \to 64{,}000$ (**beyond**) | 6.548 $\to$ **6.555** $\to$ 6.571 $\to$ **6.582** | 2.143 $\to$ **2.105** $\to$ 2.082 $\to$ **2.041** | 6.241 $\to$ **6.249** $\to$ 6.250 $\to$ **6.260** | 3.503 $\to$ **3.535** $\to$ 3.526 $\to$ **3.533** | `0.861–0.871`; $+0.42\%$ at $4\times N_p$ |
| Proton $L_x = 20 \to 40$ (**prod**) $\to 60\,d_i$ (**beyond**) | 5.895 $\to$ **6.555** $\to$ **6.957** | 1.647 $\to$ **2.105** $\to$ **2.279** | 5.690 $\to$ **6.249** $\to$ **6.637** | 3.576 $\to$ **3.535** $\to$ **3.559** | `0.953 / 0.861 / 0.932`; inner slabs $<3\%$ |
| Proton single-seed (`seed=42, 137, 2026`, $N_k=64$) | 6.555 / 5.488 / 6.569 | 2.105 / 1.430 / -2.615 | 6.249 / 5.502 / 6.754 | 3.535 / 3.170 / 3.081 | Band I phase variance on $W_\mu$ |
| Proton single-seed $N_k = 32 \to 64 \to 128 \to 256$ (`seed=42`) | 5.194 $\to$ 6.555 $\to$ 6.680 $\to$ 6.766 | 1.362 $\to$ 2.105 $\to$ 4.363 $\to$ 3.911 | 4.963 $\to$ 6.249 $\to$ 6.680 $\to$ 6.736 | 3.371 $\to$ 3.535 $\to$ 3.412 $\to$ 2.816 | `seed=42` single realization |
| **Proton $N_k = 32$ (8-seed mean $\pm$ SEM)** | **$6.317 \pm 0.529$** | **$2.397 \pm 0.342$** | **$6.147 \pm 0.560$** | **$3.178 \pm 0.083$** | $W_{\rm non\text{-}ad}/\Delta\mathcal{E}=0.973$ |
| **Proton $N_k = 64$ (8-seed mean $\pm$ SEM, prod)** | **$6.767 \pm 0.510$** | **$2.701 \pm 1.001$** | **$6.713 \pm 0.521$** | **$3.220 \pm 0.067$** | $W_{\rm non\text{-}ad}/\Delta\mathcal{E}=0.992$ |
| **Proton $N_k = 128$ (8-seed mean $\pm$ SEM)** | **$6.438 \pm 0.284$** | **$3.135 \pm 0.589$** | **$6.395 \pm 0.297$** | **$2.954 \pm 0.123$** | within $0.6\sigma$ of $N_k=64$ |
| **Proton $N_k = 256$ (8-seed mean $\pm$ SEM, beyond)** | **$6.582 \pm 0.510$** | **$2.398 \pm 0.444$** | **$6.414 \pm 0.545$** | **$2.935 \pm 0.139$** | within $0.3\sigma$ of $N_k=64, 128$ |
| Electron ($400$) $N_p = 2{,}000$ (**prod**) $\to 4{,}000$ (**beyond**) | **0.5497 $\to$ 0.5499** | **0.0636 $\to$ 0.0629** | **0.0450 $\to$ 0.0441** | **1.992 $\to$ 1.974** | `0.227 / 0.224`; $+0.04\%$ in $\Delta\mathcal{E}$ |
| Electron ($400$) $L_x = 60$ fixed $T_{\max}=3.5$ (**beyond**) | **0.5305** | **0.0635** | **0.0448** | **1.995** | `0.128`; $-0.16\%$ in $W_\mu$, $-3.5\%$ in $\Delta\mathcal{E}$ |
| Electron ($400$) $L_x = 60$ extended $T_{\max}=5.0$ | 0.7283 | 0.0987 | 0.0537 | 2.289 | `0.266`; longer residence time |
| Electron ($400$) single-seed $N_k=32 / 128$ & `seed=137` | 1.0366 / 0.6318 / 0.6723 | 0.1289 / 0.0951 / 0.0426 | 0.0502 / 0.0079 / 0.0355 | 2.436 / 2.335 / 1.827 | single-seed Band I–II $E_\parallel$ variance |
| **Electron ($400$) 4-seed ensemble (`[11,42,137,2026]`)** | **$1.099 \pm 0.305$** | **$0.0971 \pm 0.0220$** | **$0.1473 \pm 0.0587$** | **$2.291 \pm 0.174$** | GC $1.004\pm 0.325$; inner B/GC $= 1.486\pm 0.022$ |
| **Electron ($1836.15$) full 4-seed ensemble** | **$0.935 \pm 0.274$** | **$0.0524 \pm 0.0165$** | **$0.0712 \pm 0.0361$** | **$1.760 \pm 0.181$** | GC $0.873\pm 0.265$; **inner B/GC $= 1.322\pm 0.049$** |
| **Electron ($1836.15$) Band III 4-seed ensemble** | **$0.3592 \pm 0.0065$** | **$0.0246 \pm 0.0008$** | **$0.0371 \pm 0.0025$** | **$1.552 \pm 0.034$** | $E_{p99}/T_0 = 38.5\pm 2.4$ (tight scatter!) |

---

## 8. Weakest Step and What Remains Open

- **Weakest Step:** The prescribed test-particle electromagnetic turbulence is a random-phase superposition of Maxwell-consistent 3D plane waves with a smooth Gaussian $z$-envelope calibrated to 3 MMS events, rather than a self-consistent 3D kinetic PIC/Vlasov–Maxwell turbulence field. Consequently, (i) it lacks intermittent coherent structures (flux ropes, solitary electron phase-space holes, thin reconnecting current filaments) whose non-Gaussian phase coherence can boost local stochastic heating beyond random-phase waves, (ii) it omits energy-conserving particle back-reaction damping the turbulent fields, and (iii) in the weak-$B$ neutral sheet ($b_g \le 0.1$), Littlejohn guiding-center orbits require smooth regularization ($B_{\rm reg,0}=0.15$, $B_\parallel^* \ge 0.35 B_{\rm reg}$) where asymptotic guiding-center theory itself breaks down.
- **What Remains Open:** Self-consistent 3D fully kinetic simulations at physical mass ratio $m_i/m_e = 1836$ and realistic magnetotail scale separation ($L_x \gtrsim 100\,d_i$, realistic $\omega_{pe}/\Omega_{ce}$) with embedded intermittent structures (flux ropes, double layers, electron holes) to quantify how self-consistent field depletion and coherent-structure intermittency modify the nonthermal power-law slope and bulk/thermal/nonthermal partition from the X-line through the dipolar flow-braking region.

---

## 9. Files and Exact Reproduction Commands

All code and compact summary data reside in `submission/PC-006659/`:
- [analytical_theory.py](file://analytical_theory.py) $\to$ [analytical_results.json](file://analytical_results.json)
- [mms_calibration.py](file://mms_calibration.py) $\to$ [mms_calibration.json](file://mms_calibration.json)
- [sim_reconnection.cpp](file://sim_reconnection.cpp) + [run_study.py](file://run_study.py) $\to$ [sim_results.json](file://sim_results.json), [convergence_tables.csv](file://convergence_tables.csv), [slab_partition.csv](file://slab_partition.csv)
- [nk_ensemble_check.py](file://nk_ensemble_check.py) $\to$ [nk_ensemble_convergence.json](file://nk_ensemble_convergence.json)

```bash
# 1. Analytical & symbolic verification (~2 s, 1 core):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-006659/analytical_theory.py

# 2. Live 4-spacecraft MMS CDAWeb calibration (~3 min first download, ~17 s cached, 1 core):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-006659/mms_calibration.py

# 3. Full 59-run C++17 Boris + Littlejohn GC benchmark, ablation, scan & convergence suite (~38 min, 3 cores):
OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-006659/run_study.py

# 4. 8-seed proton N_k, fixed-spectrum dt, 4-seed electron (mr=400, 1836.15) & e1836 convergence check (~8 min, 3 cores):
OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-006659/nk_ensemble_check.py
```
