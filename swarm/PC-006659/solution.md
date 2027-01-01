# PC-006659: Test-Particle Study of Non-Adiabatic Wave–Particle Energization Kicks and Magnetic-Moment Breaking in Prescribed MMS-Calibrated Turbulent Magnetotail Reconnection Fields

## 1. Executive Summary, Energy-Budget Scope, and Revised Claims

In low-$\beta$, turbulent collisionless magnetic reconnection in Earth's magnetotail, guiding-center models assume conservation of the first adiabatic invariant (magnetic moment $\mu$). Combining (i) an exact analytical generalization of Mallet et al. (2025/2026, `arXiv:2509.05518v2`) to oblique 3D electromagnetic+electrostatic broadband fluctuations and curved reconnection sheets, (ii) 4-spacecraft NASA MMS burst-mode calibration across three canonical turbulent magnetotail reconnection events (`2017-07-26`, `2017-08-01`, `2019-08-31`), and (iii) converged compiled C++17 full-orbit synchronized Boris versus paired symplectic Littlejohn guiding-center ($\dot{\mu}\equiv 0$) test-particle ensembles spanning both protons and electrons up to the physical mass ratio $m_i/m_e = 1836.15$ (with exact Maxwell-consistent $\nabla\cdot\mathbf{B}=0$, $\nabla\times\mathbf{E}=-\partial_t\mathbf{B}$ prescribed fields), we characterize **which fluctuation bands break $\mu$-conservation and how single-particle trajectories respond to imposed, undamped reconnection and wave fields**.

> **Energy-Budget and Scope Notice (Read Alongside All Headline Numbers):**
> In the upstream ion normalization ($B_0 = 1$, $n_0 = 1$, $v_A = B_0/\sqrt{\mu_0 n_0 m_i} = 1$, energy unit $m_i v_A^2 = B_0^2/(\mu_0 n_0)$), complete annihilation of the upstream reconnecting field supplies at most **$1.00\,m_i v_A^2$ per ion-electron pair** in electromagnetic enthalpy ($B_0^2/(\mu_0 n_0)$; upstream magnetic energy density is $0.50\,m_i v_A^2$ per pair), and the imposed baseline Band I + II magnetic fluctuations hold **$0.168\,m_i v_A^2$ per particle** at $z=0$ ($0.153$ in Band I + $0.0155$ in Band II; Bands III–IV add $1.9\times 10^{-5}$). Because the test-particle model imposes fixed, undamped fields with no particle back-reaction or ambipolar shielding, the baseline mean proton gain is **$6.77 \pm 0.51\,m_i v_A^2$** over 8 seeds (**$6.8\times$** the available reconnection enthalpy and **$40\times$** the imposed Band I–II magnetic fluctuation energy; paired 8-seed Boris vs. guiding-center gives **$6.76 \pm 0.51$ vs. $3.28 \pm 0.42$**, ratio $2.22 \pm 0.25$; `seed=42` gives $6.555$ vs. $1.937$), and even the laminar baseline ($\delta B = 0$, uniform $E_{\rm rec}=0.10$) gains **$1.365\,m_i v_A^2$** (vs. GC $0.533$). Furthermore, the baseline Band I magnetic amplitude ($\delta B_{\rm I}/B_0 = 0.553$) is computed from mean-removed MMS time series where $B_x$ reverses sign across the current sheet and carries $\approx 50\%\text{--}66\%$ of Band I magnetic power, mixing current-sheet crossings/flapping already represented by the $\tanh(z)$ background into Band I.
>
> **Accordingly, all simulation claims below are strictly restricted to the test-particle response to imposed fields.** We explicitly **do not** interpret the test-particle slab bulk/thermal/nonthermal percentages as a self-consistent division of released reconnection energy, and we **withdraw** any claim that the baseline slab shares match empirical MMS plasma energy shares. Determining the self-consistent division of released reconnection energy requires kinetic simulations with particle back-reaction and wave damping, which remains open.

Within this strictly scoped analytical, empirical-MMS, and prescribed-field test-particle framework, we establish four definite, verified results:

1. **Exact Generalized Kick Kernel, Broadband Optimal Scale, and Curvature-vs-Wave Crossover (Theorems 1–3):**
   - Extending Mallet et al. (`2509.05518v2`, Eqs. 3.14–3.28) to an oblique 3D localized wavepacket with carrier frequency $\omega_0$, circular polarizations $(E_+, E_-)$, and envelope width $\tau = (\eta \Omega_s)^{-1}$ yields an exact first-order perpendicular kick amplitude proportional to $|n J_n(K)/K| \, F_{\rm pulse}(|n - \tilde{\omega}_{\rm eff}|, \eta)$ (with $K = k_\perp \rho_s$, $\tilde{\omega}_{\rm eff} = (\omega_0 - k_\parallel v_\parallel)/\Omega_s$, and exact closed forms $F_{\rm Lor} = (\pi/\eta) e^{-|\nu|/\eta}$, $F_{\rm sech} = (\pi/\eta)\operatorname{sech}(\pi|\nu|/(2\eta))$, $F_{\rm Gau} = (\sqrt{2\pi}/\eta)e^{-\nu^2/(2\eta^2)}$). Adding a dispersive carrier frequency $\omega_0 \to \Omega_s$ continuously lifts the non-resonant exponential cutoff $\exp(-1/\eta)$ (verified to $1.8\times 10^{-6}\text{--}5.3\times 10^{-3}$ relative error across 13 non-zero Boris test cases plus 1 Bessel-zero crossing check at $K=3.8317$, yielding a $389\times$ kick amplification at $\eta=0.15$ as $\omega_0/\Omega_s: 0 \to 1$).
   - Integrating the squared kick kernel over a broadband $E_\perp$ spectrum $P_E(K)\propto K^{-\alpha_E}$ with $\eta(K)=\eta_0 K^\nu$ concentrates $\approx 89\%\text{--}99.5\%$ of turbulent $\mu$-diffusion into $K = k_\perp \rho_s \in [0.3, 3.0]$ for $\alpha_E \in [1.2, 1.8]$, $\nu=2$, $\eta_0 \ge 0.15$ (peak at $K^*\approx 1.3\text{--}2.2$, $\eta^*\approx 0.7\text{--}1.2$).
   - Balancing Büchner–Zelenyi curvature $\mu$-breaking ($|\Delta\mu/\mu|_{\rm curv} \approx A_{\rm BZ} e^{-c_{\rm BZ}\kappa_B^2}$, numerically verified to $c_{\rm BZ}\approx 0.64\text{--}0.70$ over $\kappa_B \in [2.0, 4.0]$ and $0.582$ fitted over $[2.0, 5.0]$) against wave-kick $\mu$-breaking gives an explicit crossover threshold $\kappa_B^* \approx 1.2\text{--}2.7$ (for $\epsilon_E \in [0.15, 0.6]$, $\eta \in [0.2, 1.0]$): curvature/Speiser $\mu$-breaking dominates at $\kappa_B < \kappa_B^*$, whereas broadband wave kicks take over as the sole $\mu$-breaker at $\kappa_B > \kappa_B^*$ (e.g., at moderate-to-strong guide field $b_g \gtrsim 0.3$ or away from the neutral sheet).

2. **Empirical 4-Spacecraft MMS Curvature Non-Adiabaticity and 4-Band Fluctuation Calibration (`mms_calibration.json`):**
   - Across `2017-07-26` (07:26:15–07:31:00 UTC), `2017-08-01` (11:23:15–11:27:45 UTC), and `2019-08-31` (11:54:50–11:59:10 UTC) on strict common 4-spacecraft FGM+MEC overlap grids ($L_{\rm tet} = 15.0\text{--}48.6\text{ km}$), curlometer measurements reveal a stark species dichotomy in local curvature adiabaticity $\kappa_{B,s} = \sqrt{R_c/\rho_s}$: **protons have $\kappa_{B,i} < 3$ for $68.7\%\text{--}87.4\%$ of the time** ($19.0\%\text{--}28.8\%$ with $\kappa_{B,i}<1$), whereas **electrons remain curvature-adiabatic ($\kappa_{B,e} \ge 3$) for $88.1\%\text{--}98.2\%$ of the time** ($\kappa_{B,e} < 1$ only $0.15\%\text{--}0.53\%$, strictly confined to low-$B$ neutral-sheet depressions).
   - Cross-event median plasma-frame electric fluctuations $\mathbf{E}'_\perp = (\mathbf{E}+\mathbf{v}_i\times\mathbf{B})_\perp$ (computed on 45–90 s high-frequency burst sub-intervals; full 260–285 s FGM windows with mean removal used for Band I $\delta B$) and magnetic fluctuations $\delta B$ normalized to the local exhaust RMS field $(v_A B_0, B_0)$ are:
     - Band I (MHD, $f < f_{ci}$): $\delta B/B_0 = 0.553$ *(upper bound: includes mean-removed current-sheet $B_x$ reversals/flapping carrying $\approx 50\%\text{--}66\%$ of Band I power; sensitivity swept down to $0$ in Sec. 6.4)*, $\delta E'_\perp/(v_A B_0) = 0.428$, $\delta E_\parallel/\delta E_\perp = 0.080$.
     - Band II (Ion-kinetic/Hall, $f_{ci}\le f < f_{lh}$): $\delta B/B_0 = 0.176$, $\delta E'_\perp/(v_A B_0) = 0.540$, $\delta E_\parallel/\delta E_\perp = 0.179$.
     - Band III (Lower-hybrid/Whistler, $f_{lh}\le f < f_{ce}$): $\delta B/B_0 = 0.00608$, $\delta E'_\perp/(v_A B_0) = 0.332$, $\delta E_\parallel/\delta E_\perp = 0.319$ (strongly dispersive/electrostatic, $\delta E_\perp/\delta B \approx 35.6\text{--}94.4\,v_A$).
     - Band IV (Electron-kinetic, $f \ge f_{ce}$): $\delta B/B_0 = 0.00047$, $\delta E'_\perp/(v_A B_0) = 0.0175$, $\delta E_\parallel/\delta E_\perp = 1.368$.

3. **Causal Band Attribution, Band I Amplitude Sensitivity, and Opposite Active Bands for Protons vs. Electrons (Sections 6.1, 6.4, 6.5):**
   - **Protons** ($\beta_{i,\rm up}=0.20, b_g=0.10, T_0=0.10\,m_i v_A^2$; available reconnection enthalpy $1.00\,m_i v_A^2$/pair, baseline imposed Band I+II magnetic energy $0.168\,m_i v_A^2$/particle): In baseline full-spectrum prescribed fields, Band I MHD ($\Delta\mathcal{E}=5.265$, $W_\mu=1.763$) and Band II Ion-Kinetic ($\Delta\mathcal{E}=4.303$, peak $W_\mu=2.538$ [$39.5\times$ laminar]) drive proton $\mu$-breaking and test-particle gain (8-seed Boris mean: $6.77 \pm 0.51$ at $N_k=64$, flat across $N_k=32\text{--}256$; 8-seed paired Boris vs. GC on the same seeds: **$6.76 \pm 0.51$ vs. $3.28 \pm 0.42$**, mean Boris/GC $= 2.22 \pm 0.25$; `seed=42` $N_p=16\text{k}$ is a low-GC realization with $6.555$ vs. $1.937$ [ratio $3.38$], vs. laminar $1.365$ vs. $0.533$). By contrast, **Band III (LH/Whistler) produces negligible proton energization or $\mu$-breaking work above laminar** ($\Delta\mathcal{E}=1.361$ vs. laminar $1.365$, $W_\mu=0.0041$), and projecting out turbulent $\delta E_\parallel$ (`no_Epar`) retains **$99.9\%$** of proton gain ($6.546$ vs. $6.555$).
   - **Proton Sensitivity to Band I Amplitude (`band1_sensitivity.csv`, Section 6.4):**
     - Reducing **only Band I $\delta B_{\rm I}$** while holding $\delta E'_{\perp,\rm I}=0.428$ fixed shifts Band I power inside the potential solver from inductive $-\partial_t(w\delta\mathbf{A})$ into electrostatic $-\nabla(w\delta\phi)$, lowering Boris gain while raising GC gain on `seed=42`: at $N_p=16\text{k}$, a $10\times$ reduction ($\delta B_{\rm I}/B_0 = 0.553 \to 0.0553$, $u_{\delta B}=0.168 \to 0.0170$) drops Boris $\Delta\mathcal{E}$ from $6.555$ to $4.620$, raises GC from $1.937$ to $2.326$, and lowers `seed=42` Boris/GC from **$3.38$ to $1.99$** (at $\delta B_{\rm I}=0$: $4.591/2.417 = 1.90$). Across all 8 seeds (`[11,22,33,42,77,137,256,2026]`, $N_p=2000$), both Boris ($6.76\pm 0.51 \to 5.50\pm 0.34$) and GC ($3.28\pm 0.42 \to 2.38\pm 0.17$) decrease, giving 8-seed mean Boris/GC $= 2.42 \pm 0.26$ vs. baseline $2.22 \pm 0.25$, while far-exhaust bulk fraction rises from $50.9\% \pm 4.9\%$ to $55.3\% \pm 3.3\%$.
     - Scaling **both $(\delta B_{\rm I}, \delta E'_{\perp,\rm I})$ proportionally** (preserving Band I's Alfvénic ratio, down to zero Band I with identical Band II–IV modes) lowers GC gain sharply toward laminar ($1.937 \to 0.667$ on `seed=42`; 8-seed $3.28\pm 0.42 \to 0.76\pm 0.07$) while Band II sustains strong non-adiabatic proton gain ($6.555 \to 4.745$ on `seed=42`; 8-seed **$4.49 \pm 0.07$**, strictly positive $W_\mu = 3.40 \pm 0.34$ on all 8/8 seeds, Boris/GC rising to **$6.12 \pm 0.38$**; at $f_{\rm B1}=0.65$ removing $\approx 58\%$ Band I power: 8-seed $5.97\pm 0.40$ vs. $2.36\pm 0.37$, Boris/GC $= 2.81\pm 0.34$). Far-exhaust bulk share settles at **$55.9\% \pm 1.5\%$** (`seed=42`: $57.8\%$). Even with Band I removed entirely, Band II alone still drives $\Delta\mathcal{E}_i \approx 4.5\,m_i v_A^2 > 1.0\,m_i v_A^2$.
   - **Electrons at Physical Mass Ratio $m_i/m_e = 1836.15$** ($\beta_{e,\rm up}=0.05, b_g=0.10, T_0=0.025\,m_i v_A^2$) **and $m_i/m_e = 400$:** Band I MHD is nearly adiabatic for electrons (at $m_i/m_e=400$, $\Delta\mathcal{E}=0.2064$ vs. laminar $0.1809$, $W_\mu=0.0127$). Instead, **Band III (Lower-Hybrid/Whistler)** is the cleanest non-adiabatic $\mu$-breaking band (4-seed at $m_i/m_e=1836.15$: $\Delta\mathcal{E}=0.3592\pm 0.0065$, $W_\mu=0.02456\pm 0.00079$ [$\sim 25\times$ laminar $0.0010$], $W_{\rm non\text{-}ad}=0.0371\pm 0.0025$, $\mathrm{rms}(\ln\mu)=1.552\pm 0.034$), aided by **Band II (Ion-Kinetic)** inside low-$B$ neutral-sheet pockets (`seed=42`: $\Delta\mathcal{E}=0.5638$, $W_\mu=0.0267$), while **Band IV ($f\ge f_{ce}$)** is negligible ($+0.4\%$). Crucially, **removing Band I completely (`e1836_zeroB1`, 4 seeds)** reduces electron seed scatter tenfold ($\Delta\mathcal{E}=0.553\pm 0.028$ vs. GC $0.448\pm 0.040$, global Boris/GC $= 1.253\pm 0.092$), preserves $W_\mu = 0.0503\pm 0.0123$ (vs. baseline $0.0524\pm 0.0165$), and **slightly increases** the inner-slab $[0,5)\,d_i$ Boris/GC ratio from **$1.322 \pm 0.049$** to **$1.402 \pm 0.044$** because removing artificial Band I $\delta B$ avoids filling in the low-$B$ neutral-sheet pockets where Band II–III waves resonate with electrons. Reduced mass ratios ($m_i/m_e = 100 \to 400 \to 1836.15$) still severely overestimate global electron $\mu$-breaking ($W_\mu = 0.147 \to 0.064 \to 0.023$ on `seed=42`).

4. **Guide-Field Crossover, Spatial Test-Particle Response vs. $|x|/d_i$, and Sub-$1\,m_i v_A^2$ Weak-Drive Check (Sections 6.2, 6.3, 6.5):**
   - Across $b_g \in \{0.0, 0.1, 0.3, 1.0\}$, laminar curvature $\mu$-breaking shuts off exponentially as predicted by Theorem 3 (at $b_g=1.0$, laminar Boris and Littlejohn GC agree to **$2.87\%$ for protons** and **$0.04\%$ for electrons**), whereas imposed turbulence sustains wave-kick $\mu$-breaking even at $b_g=1.0$ (protons: $W_\mu=+3.431$, Boris/GC $= +30.9\%$; electrons: $W_\mu=+0.0273$, $E_{p99}/T_0$ increased $12.8\times$). *(Note: at $b_g=1.0$, uniform unshielded $E_{0y}=0.10$ acts as an unphysical global $E_\parallel$, producing laminar gains $>4\,m_i v_A^2$, so this scan specifically tests the Theorem 3 curvature-vs-wave $\mu$-breaking mechanism rather than realistic energy totals.)*
   - Along the exhaust ($|x|/d_i \in [0, 60]$, exact 3D slab bulk-frame subtraction $\mathbf{v}-\mathbf{u}_{\rm slab}$), non-adiabatic $\mu$-breaking increases the peculiar energy relative to paired adiabatic GC in the prescribed fields (protons at baseline `seed=42`: $E_{\rm pec}=2.854$ vs. GC $1.056$ at $[30,40)\,d_i$; electrons at $m_i/m_e=1836.15$: non-adiabatic excess localized to $|x|<10\,d_i$, 4-seed $[0,5)\,d_i$ Boris/GC $= 1.322\pm 0.049$ with Band I and $1.402\pm 0.044$ without Band I, converging within $5\%\text{--}9\%$ of GC at $20\text{--}40\,d_i$).
   - **Sub-$1\,m_i v_A^2$ weak-drive test-particle check (`budget_regime.csv`, Section 6.5):** Lowering $E_{\rm rec}=0.05$ and `turb_scale` $= 0.15\text{--}0.25$ keeps combined proton + electron energy gain strictly below $1.00\,m_i v_A^2$ (e.g., at `turb_scale=0.25` without Band I: $\Delta\mathcal{E}_i = 0.502$ vs. GC $0.058$, $\Delta\mathcal{E}_e = 0.122$ vs. GC $0.116$, sum $0.624\,m_i v_A^2$; with Band I at `turb_scale=0.15`: $\Delta\mathcal{E}_i = 0.570$ vs. GC $0.081$). Proton band selectivity (Band I–II active, Band III inert at $0.3416$ vs. laminar $0.3418$) and non-adiabatic proton $\mu$-breaking ($W_\mu = 0.204\text{--}0.441$ vs. laminar $0.027$) persist, and electron inner-slab Boris/GC without Band I remains $1.28$ ($W_\mu=0.0056$; drops to $1.04$ when Band I is present). Meanwhile, far-exhaust proton bulk fraction jumps to **$57.9\%\text{--}64.7\%$** (vs. $34.5\%$ at baseline), directly confirming that test-particle bulk/peculiar shares depend strongly on driving amplitude and cannot be read as a self-consistent energy partition.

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
1. **Mallet, Klein, Chandran, Ervin & Bowen (JPP, Feb 2026, `arXiv:2509.05518v2`)**: Derives single-kick ion $\Delta E_\perp \propto \epsilon (J_1(K)/K)\exp(-1/\eta)$ in a uniform strong guide field $B_0$ and single exhaust crossing (Sec. 5), omitting curved weak-$B$ magnetotail sheets, carrier-frequency resonance $\omega_0 \to \Omega_s$, electrons, and broadband 4-band spectra. *New here:* Exact carrier-frequency & 3-profile generalization, broadband optimal $K^*$ integral, curvature-vs-wave crossover $\kappa_B^*$, and 3D prescribed-field test-particle attribution for both ions and electrons.
2. **Ergun, Qi, Vo et al. (ApJ 993:73, Nov 2025, `10.3847/1538-4357/ae0475`)**: 3D electron test-particle simulations in MMS-based turbulent reconnection fields showing stochastic + Speiser-like orbits dominate nonthermal tails ($>100\times T_0$) with $\sim 75\%$ energization from $E_\perp$ at $f>f_{ci}$. *New here:* Explicit total-$\mathbf{v}_E$ $\mu$-breaking ($W_\mu = \int B\,d\mu$) vs. paired adiabatic Littlejohn GC ($\dot{\mu}\equiv 0$) decomposition across both protons and electrons up to physical $m_i/m_e=1836.15$, causal 4-band and component ablations, Band I sheet-contamination sensitivity, guide-field crossover scan, and mass-ratio artifact quantification.
3. **R. Wang, H. Ji et al. (`2605.29244`, May 2026)** & **Y. Wang, Swisdak, Drake et al. (`2612.23531`, Dec 2026)**: MMS studies of bidirectional $\mathbf{j}\cdot\mathbf{E}$ and fluid/guiding-center terms (Fermi $\mathbf{v}_E\cdot\boldsymbol{\kappa}$, compression, $E_\parallel$), staying strictly within guiding-center diagnostics without non-adiabatic $\mu$-breaking kicks. *New here:* Direct 4-SC curlometer $\kappa_{B,i}, \kappa_{B,e}$ distributions and full-orbit vs. GC test-particle quantification of non-adiabatic $\mu$-breaking missed by guiding-center proxies.

---

## 3. Analytical Theory and Symbolic Verification (`analytical_theory.py`)

### Theorem 1: Generalized Single-Kick $\mu$-Breaking Kernel (Arbitrary Polarization, Carrier Frequency, and Pulse Shape)
Consider a charged particle (mass $m$, charge $q$, gyrofrequency $\Omega_s = |q|B_0/m$, gyroradius $\rho_s = v_{\perp 0}/\Omega_s$) in $\mathbf{B}_0 = B_0\hat{\mathbf{z}}$ interacting with a localized oblique wavepacket $\mathbf{E}_\perp(y, z, t) = \epsilon v_{\perp 0} B_0 \operatorname{Re}[\hat{\mathbf{e}} e^{i(k_\perp y + k_\parallel z - \omega_0 t)}] g(\eta \Omega_s t)$, with $\eta = (\tau \Omega_s)^{-1}$ and $K = k_\perp \rho_s$. Transforming to normalized time $T = \Omega_s t$, unperturbed orbit $Y_0 = \sin(T+\phi_0)$, $\dot{Y}_0 = \cos(T+\phi_0)$, and decomposing $\hat{\mathbf{e}} = e_+\hat{\mathbf{e}}_+ + e_-\hat{\mathbf{e}}_-$ into left/right circular polarizations, the Jacobi–Anger expansion $e^{i K \sin u} = \sum_n J_n(K) e^{i n u}$ yields the exact first-order fractional perpendicular energy / magnetic-moment change $\Delta \equiv \lim_{T\to\infty}(v_\perp^2/v_{\perp 0}^2 - 1)/\epsilon$:
$$\Delta(\phi_0) = 2\sum_{n=-\infty}^{\infty} \left[e_+ J_{n-1}(K) + e_- J_{n+1}(K)\right] \operatorname{Re}\!\left[e^{i n \phi_0} F_{\rm pulse}\!\left(n - \tilde{\omega}_{\rm eff},\,\eta\right)\right], \qquad \tilde{\omega}_{\rm eff} \equiv \frac{\omega_0 - k_\parallel v_{\parallel 0}}{\Omega_s},$$
where $F_{\rm pulse}(\nu,\eta) \equiv \int_{-\infty}^\infty \cos(\nu T)\,g(\eta T)\,dT$ for an even real envelope $g(s)=g(-s)$.
- **Exact reduction to Mallet et al. (`2509.05518v2`, Eq. 3.17):** For linearly polarized $E_y$ ($e_+ = e_- = 1/2$), symbolic verification (`sympy`, verified to $<10^{-14}$ for $n=1,2,3$) confirms $\frac{1}{2}[J_{n-1}(K) + J_{n+1}(K)] = \frac{n J_n(K)}{K}$. For $\omega_0=0$ and a Lorentzian pulse $g(s)=(1+s^2)^{-1}$, the exact transform $F_{\rm Lor}(\nu,\eta) = (\pi/\eta)e^{-|\nu|/\eta}$ recovers Mallet's $\exp(-|n|/\eta)$ scaling; for $g(s)=\operatorname{sech}(s)$, $F_{\rm sech} = (\pi/\eta)\operatorname{sech}(\pi|\nu|/(2\eta))$; for Gaussian $g(s)=e^{-s^2/2}$, $F_{\rm Gau} = (\sqrt{2\pi}/\eta)e^{-\nu^2/(2\eta^2)}$.
- **Carrier-frequency resonance lift:** For a real linearly polarized $E_y$ wavepacket $\cos(K\sin(T+\phi_0) - \tilde{\omega}_{\rm eff}T)g(\eta T)$, combining $+n$ and $-n$ terms gives the gyrophase-RMS amplitude
  $$\Delta_{\rm rms}^2 = \sum_{n=1}^{\infty} \frac{1}{2}\left(\frac{2n J_n(K)}{K}\right)^2 \left[F_{\rm pulse}(n-\tilde{\omega}_{\rm eff},\eta) - (-1)^n F_{\rm pulse}(n+\tilde{\omega}_{\rm eff},\eta)\right]^2.$$
  At $\tilde{\omega}_{\rm eff} = 0$, the $(-1)^n$ sign causes **all even harmonics ($n=2,4,\dots$) to cancel identically**, leaving only odd harmonics $n=1,3,\dots$; for general $\tilde{\omega}_{\rm eff}\neq 0$, all integer harmonics $n\ge 1$ contribute, with $n=1$ dominating at $\eta \lesssim 0.5$ via $F_{\rm pulse}(1-\tilde{\omega}_{\rm eff},\eta) + F_{\rm pulse}(1+\tilde{\omega}_{\rm eff},\eta)$ (in `bench_mallet`, where $\eta=0.15$ and $\tilde{\omega}_{\rm eff}\le 1$, the $n=2$ contribution is $<10^{-4}$ relative to $n=1$, so the $n=1,3$ formula agrees with Boris to $\le 5.3\times 10^{-3}$). As $\tilde{\omega}_{\rm eff} \to 1$, the exponential suppression $e^{-|1-\tilde{\omega}_{\rm eff}|/\eta}$ vanishes continuously, uniting non-resonant Mallet stochastic kicks ($\tilde{\omega}_{\rm eff}=0$) with cyclotron-resonant kicks ($\tilde{\omega}_{\rm eff}=1$).

### Theorem 2: Broadband Turbulent $\mu$-Diffusion and Optimal Scale $K^* = k_\perp^* \rho_s$
For a broadband perpendicular electric spectrum $P_E(K) \propto K^{-\alpha_E}$ with $\eta(K) = \eta_0 K^\nu$ ($\nu=1$ advective sweeping; $\nu=2$ dispersive KAW/whistler scaling), the logarithmic non-adiabatic diffusion density scales as
$$\frac{d D_{\mu\mu}}{d \ln K} \propto K^{1-\alpha_E} \left(\frac{J_1(K)}{K}\right)^2 \frac{1}{\eta(K)}\exp\!\left(-\frac{2}{\eta(K)}\right).$$
The large-$K$ saddle-point ($K > 1$, envelope $(J_1/K)^2 \sim K^{-3}$) predicts $K_{\rm saddle} = [2\nu / (\eta_0(\alpha_E + \nu + 2))]^{1/\nu}$. Numerical evaluation (`analytical_results.json`) for $\alpha_E = 1.2\text{--}1.8$, $\nu=2$ gives:
- $\eta_0 = 0.15$: $K^* = 2.15\text{--}2.22$, $\eta^* = 0.70\text{--}0.74$, with **$88.9\%\text{--}92.2\%$** of total diffusion in $K\in[0.3, 3.0]$.
- $\eta_0 = 0.30$: $K^* = 1.72\text{--}1.80$, $\eta^* = 0.89\text{--}0.97$, with **$97.1\%\text{--}98.1\%$** in $K\in[0.3, 3.0]$.
- $\eta_0 = 0.60$: $K^* = 1.33\text{--}1.42$, $\eta^* = 1.06\text{--}1.21$, with **$99.1\%\text{--}99.5\%$** in $K\in[0.3, 3.0]$.
Inside low-$B$ neutral-sheet depressions ($B_{\rm loc}/B_0 \ll 1$), $f_{ce,\rm loc} \propto B_{\rm loc}$ shifts downward into the MMS Band III lower-hybrid/whistler electric-field peak, amplifying $\eta_e$ and $D_{\mu\mu,e}$ exponentially. Conversely, for protons interacting with Band III ($K = k_\perp\rho_i \gg 5$), $(J_1(K)/K)^2 \propto K^{-3}$ suppresses proton diffusion by $>10^{-3}$.

### Theorem 3: Exact Trajectory Energy Identity & Unified Curvature-vs-Wave Crossover
Decomposing $\mathbf{v} = v_\parallel \hat{\mathbf{b}} + \mathbf{v}_E + \mathbf{w}_\perp$ with $\mathbf{E} = E_\parallel\hat{\mathbf{b}} - \mathbf{v}_E\times\mathbf{B}$ and $\mu_E = m|\mathbf{w}_\perp|^2/(2B)$, symbolic verification (`analytical_theory.py`, all 5 checks exact to $0$) proves:
$$\frac{d\mathcal{E}}{dt} = q\mathbf{E}\cdot\mathbf{v} = q E_\parallel v_\parallel + q\mathbf{E}_\perp\cdot\mathbf{w}_\perp, \qquad W_\mu \equiv \int_{t_0}^{t_1} B\frac{d\mu_E}{dt}\,dt = \left[\mu_E B\right]_{t_0}^{t_1} - \int_{t_0}^{t_1} \mu_E \left(\frac{\partial B}{\partial t} + \mathbf{v}\cdot\nabla B\right) dt.$$
In the simulations, $\mathbf{v}_E$ is computed using the **total** local electric and magnetic fields regularized smoothly at nulls via $B_{\rm reg} = \sqrt{B^2 + B_{\rm reg,0}^2}$ ($B_{\rm reg,0}=0.15$), $\mathbf{v}_{E,\rm reg} = (\mathbf{E}\times\mathbf{B})/B_{\rm reg}^2$, and $\mu_E = m|\mathbf{w}_\perp|^2/(2 B_{\rm reg})$ (verified to yield $W_\mu = 1.53\times 10^{-5}$ in a large-amplitude adiabatic MHD wave, eliminating $\mathbf{E}\times\mathbf{B}$ sloshing contamination). Because $\Delta\mathcal{E}_\perp = W_\mu + \int \mu_E dB_{\rm reg}$, $W_\mu$ can differ in magnitude or sign from $\Delta\mathcal{E}$ whenever particles break $\mu$ while simultaneously undergoing betatron cooling/heating ($\int \mu_E dB_{\rm reg}$) or mirror-force pitch-angle conversion.

Equating the Büchner–Zelenyi curvature jump $|\Delta\mu/\mu|_{\rm curv} \approx A_{\rm BZ} e^{-c_{\rm BZ}\kappa_B^2}$ ($A_{\rm BZ}\approx 1.5, c_{\rm BZ}\approx 0.65$) to the Lorentzian wave-kick jump at $K=1$ yields the crossover boundary $\kappa_B^* = \sqrt{c_{\rm BZ}^{-1}\ln(A_{\rm BZ}/|\Delta\mu/\mu|_{\rm wave})}$: for $\epsilon_E = 0.3$, $\kappa_B^* = 2.48, 1.83, 1.60, 1.57$ at $\eta = 0.2, 0.4, 0.7, 1.0$ (and $\kappa_B^* = 1.18\text{--}2.68$ across $\epsilon_E \in [0.15, 0.6]$). For $\kappa_B > \kappa_B^*$, wave kicks dominate $\mu$-breaking.

---

## 4. Empirical MMS 4-Spacecraft Calibration and Band I Caveat (`mms_calibration.py`)

We downloaded L2 burst data from NASA CDAWeb (`MMS{1..4}_FGM_BRST_L2`, `MMS{1..4}_MEC_SRVY_L2_EPHTS04D`, `MMS1_FPI_BRST_L2_{DIS,DES}-MOMS`, `MMS1_EDP_BRST_L2_DCE`, `MMS1_SCM_BRST_L2_SCB`) for three canonical turbulent magnetotail reconnection events (Ergun+2018/2020/2025; Y. Wang, Swisdak, Drake+Dec 2026 `arXiv:2612.23531`). For every event, the 4-spacecraft curlometer time grid is strictly trimmed to the common temporal overlap of all 4 FGM and MEC files (zero edge-clamped ephemeris interpolation). High-frequency EDP/SCM spectra are evaluated on 90 s (`2017-07-26`) and 45 s (`2017-08-01`, `2019-08-31`) turbulent sub-windows inside the 260–285 s FGM burst intervals (Band I $\delta B$ uses the full FGM window to resolve $0.03\text{ Hz}\text{--}f_{ci}$, while Band I $\delta E$ uses the HF sub-window).

| Event (UTC burst window) | $B_{0,\rm rms}$ (nT) | $B_{\rm med}$ (nT) | $\delta B/B_{\rm med}$ | $n_0$ ($\text{cm}^{-3}$) | $T_i / T_e$ (keV) | $\beta_i$ | $L_{\rm tet}$ (km) | $\kappa_{B,i}<3$ ($<1$) | $\kappa_{B,e}<3$ ($<1$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `2017-07-26` (07:26:15–07:31:00) | 10.71 | 9.09 | 1.094 | 0.0407 | 4.02 / 9.53 | 0.58 | 16.2 | **87.4%** (28.8%) | **11.9%** (0.53%) |
| `2017-08-01` (11:23:15–11:27:45) | 12.11 | 10.13 | 1.145 | 0.6783 | 2.59 / 0.32 | 4.82 | 15.0 | **80.4%** (19.0%) | **1.8%** (0.15%) |
| `2019-08-31` (11:54:50–11:59:10) | 23.81 | 19.13 | 1.145 | 0.4133 | 6.31 / 1.47 | 1.85 | 48.6 | **68.7%** (21.4%) | **2.8%** (0.16%) |

*(Robustness check restricting to curlometer quality $|\nabla\cdot\mathbf{B}|/|\nabla\times\mathbf{B}|<0.5$ changes $\kappa_{B,i}<3$ by $\le 4.9\text{ pp}$ and $\kappa_{B,e}<3$ by $\le 1.4\text{ pp}$ across all 3 events. Empirical total plasma energy-density shares in `mms_calibration.json` — $6.4\%\text{--}30.0\%$ bulk, $53.0\%\text{--}63.5\%$ ion thermal, $6.5\%\text{--}40.7\%$ electron thermal — include pre-existing plasma-sheet thermal energy at $\beta_i = 0.58\text{--}4.82$ and are not directly comparable to test-particle $\Delta\mathcal{E}$ from $\beta_{i,\rm up}=0.20$.)*

**4-Band Empirical Fluctuation Calibration (Cross-Event Medians across the 3 MMS Events):**

| Frequency Band | Range | Median $\delta B/B_0$ | Median $\delta E_\perp/(v_A B_0)$ | Median $\delta E'_\perp/(v_A B_0)$ | Median $\delta E_\parallel/\delta E_\perp$ | $\delta E_\perp/\delta B$ ($v_A$) |
|---|---|---:|---:|---:|---:|---:|
| Band I (MHD) | $0.03\text{ Hz}\text{--}f_{ci}$ | **0.5527**$^\dagger$ | 0.6262 | **0.428**$^\dagger$ | **0.0801** | 1.13–1.94 |
| Band II (Ion-Kinetic/Hall) | $f_{ci}\text{--}f_{lh}$ | **0.1760** | 0.6213 | **0.540** | **0.1785** | 2.62–6.03 |
| Band III (LH/Whistler) | $f_{lh}\text{--}f_{ce}$ | **0.00608** | 0.3323 | **0.332** | **0.3187** | 35.6–94.4 |
| Band IV (Electron-Kinetic) | $f_{ce}\text{--}3.5\text{ kHz}$ | **0.00047** | 0.0175 | **0.0175** | **1.3677** | 25.5–141.1 |

$^\dagger$**Important Band I Current-Sheet / Flapping Caveat and Normalization Mismatch:**
1. In `mms_calibration.py`, the low-frequency magnetic PSD is computed with `scipy.signal.welch` using only constant mean removal across the full 260–285 s FGM intervals. Because $B_x$ reverses sign across the current sheet in all three windows (giving total mean-removed $\delta B/B_{\rm med} = 1.09\text{--}1.15$) and carries $\approx 50\%\text{--}66\%$ of Band I magnetic power on MMS1, **Band I $\delta B/B_0 = 0.553$ is an upper bound that mixes current-sheet crossings and flapping already represented by the $\tanh(z/\delta_0)$ background field into the imposed MHD wave amplitude** (and flapping/convection gradients can similarly contaminate Band I $\delta E'_\perp$). Removing $50\%\text{--}66\%$ of Band I power in $B_x$ alone would lower $\delta B_{\rm I}/B_0$ to $\approx 0.32\text{--}0.39$, and genuine non-flapping MHD turbulence could be much smaller. Section 6.4 explicitly quantifies how all proton and electron results depend on Band I amplitude all the way down to $\delta B_{\rm I} = 0$ and zero Band I.
2. Additionally, the MMS amplitudes are normalized to the *local exhaust* RMS field $B_{0,\rm rms}$ (where $\beta_i = 0.58\text{--}4.82$, already magnetically depleted relative to the upstream lobes) and represent peak burst sub-windows rather than a spatially uniform, undamped bath over $|x|\le 40\,d_i$. Applying these exhaust-normalized burst amplitudes directly in upstream lobe units ($B_0=1, \beta_{i,\rm up}=0.20$) without damping strongly over-drives test-particle energy gains relative to the upstream reconnection budget (quantified in Section 6.5).

---

## 5. Simulation Design and Limiting-Case Benchmarks (`sim_reconnection.cpp`)

### Field Model, Exact Maxwell Consistency, and Methodological Disclosures
Normalized to upstream ion units ($L_0=d_i$, $V_0=v_A$, $T_0=\Omega_{ci}^{-1}$, $B_0=1$, $E_0=v_A B_0$, $\mathcal{E}_0=m_i v_A^2 = B_0^2/(\mu_0 n_0)$):
- **Background 2.5D magnetotail reconnection field:** $B_{0x}=\tanh(z/\delta_0)$, $B_{0z}=b_{z0}\tanh(x/L_n)$, $B_{0y}=b_g + 2 b_{\rm Hall}\tanh(x/L_n)(z/\delta_0)\operatorname{sech}^2(z/\delta_0)$, with $\delta_0=1$, $L_n=4$, $b_{z0}=0.15$, $b_{\rm Hall}=0.15$, $E_{0y}=E_{\rm rec}=0.10$ ($\nabla\cdot\mathbf{B}_0\equiv 0$, $\nabla\times\mathbf{E}_0\equiv 0$). Because $E_{0y}=0.10$ is spatially uniform and unshielded over $L_x=40\,d_i$ with $E_{\rm rec}/b_{z0}=0.667\,v_A$, laminar Speiser + drift acceleration already produces $\Delta\mathcal{E}_i = 1.365\,m_i v_A^2 > 1.00\,m_i v_A^2$ (and larger at $b_g=1.0$ where $E_{0y}$ has a global parallel component); Section 6.5 also tests $E_{\rm rec}=0.05$ where laminar $\Delta\mathcal{E}_i = 0.342\,m_i v_A^2$.
- **3D 4-band broadband turbulence:** Sum of $N_k$ oblique 3D modes over Bands I–IV ($\omega \in [0.08, 1], [1, \omega_{lh}], [\omega_{lh}, \Omega_e], [\Omega_e, 2\Omega_e]$; $k \in [0.18, 1.20], [0.8, 10], [10, 45], [45, 140]\,d_i^{-1}$) confined by a smooth Gaussian exhaust envelope $w(z)=\exp(-z^2/(2 w_{\rm turb}^2))$ ($w_{\rm turb}=4\,d_i$) via potentials $\delta\mathbf{B}=\nabla\times(w\delta\mathbf{A})$, $\delta\mathbf{E}_{\rm em}=-\partial_t(w\delta\mathbf{A})$, $\delta\mathbf{E}_{\rm es}=-\nabla(w\delta\phi)$, calibrated per band to target $(\delta B_b, \delta E'_{\perp,b}, \delta E_{\parallel,b}/\delta E_{\perp,b})$.
  - *Inductive-vs-electrostatic allocation note (critical for Band I $\delta B$-only scaling):* In `sim_reconnection.cpp`, $\delta\mathbf{A}$ is scaled to hit `target_dB`, producing inductive RMS $E_{\rm em,rms}$, and $\delta\phi$ makes up the remaining perpendicular electric variance $E_{\rm es,rms} = \sqrt{\max(0, \delta E'^{2}_{\perp,b} - E_{\rm em,rms}^2)}$. Consequently, reducing **only** $\delta B_{\rm I}$ while keeping $\delta E'_{\perp,\rm I}=0.428$ fixed converts Band I from mostly inductive/Alfvénic into a large MHD-scale electrostatic potential ($\delta E_{\rm es}/\delta B \gg v_A$), whereas scaling $(\delta B_{\rm I}, \delta E'_{\perp,\rm I})$ proportionally preserves Band I's Alfvénic ratio. Both scans are reported in Section 6.4.
  - *Nyquist-safe mode cap & mass-ratio scaling disclosures:* Modes with $\omega > \omega_{\rm nyq,safe} = 0.35/\Delta t$ are skipped (`N_modes_active` recorded in every run): in `p_base_full` ($\Delta t=0.02$, $\omega_{\rm nyq,safe}=17.5$), Bands III–IV are skipped (`N_modes_active = 32` of $64$, justified by the explicit `band3_LH` ablation at $\Delta t=0.005, \omega_{\rm cap}=80$, showing zero proton energization from Band III). Across the electron mass-ratio scan ($m_i/m_e = 100, 400, 1836.15$), band frequency edges $(\omega_{lh}, \Omega_e)$ scale physically with $m_i/m_e$ while geometric wavenumber bands $(k_{\rm lo}, k_{\rm hi})$ in $d_i^{-1}$ remain fixed. In `no_Epar` (`field_mode=3`), projecting out $(\delta\mathbf{E}\cdot\hat{\mathbf{b}})\hat{\mathbf{b}}$ is a diagnostic non-Faraday projection (all other runs satisfy $\nabla\times\mathbf{E}=-\partial_t\mathbf{B}$ identically).
- **Solvers, Exact Slab Bulk Frame, & Trajectory Work Decomposition:** Synchronized Velocity-Verlet Boris (machine-precision single-step energy identity $\Delta\mathcal{E} = q\Delta t\,\mathbf{E}\cdot\mathbf{v}_{\rm mid}$) paired on identical initial conditions with RK4 symplectic Littlejohn adiabatic GC ($\dot{\mu}\equiv 0$, including $\mathbf{E}^* = \mathbf{E} - \frac{m v_\parallel}{q}\partial_t\hat{\mathbf{b}}_{\rm reg}$ and smooth regularization $B_{\rm reg}=\sqrt{B^2+0.15^2}$, $B_\parallel^* \ge 0.35 B_{\rm reg}$). Along every Boris step, trajectories are classified as **demagnetized** ($B<0.15$, $\rho_{\rm loc}|\nabla B|/B \ge 0.5$, or $\kappa_B \le 1.5$, accumulating $W_{\rm demag}$) vs. **magnetized** (accumulating $W_{\parallel,0}, W_{\parallel,\rm turb}, W_{\rm Fermi}, W_{\rm beta}$), giving $W_{\rm non\text{-}ad} \equiv W_{\rm tot} - (W_{\parallel,0} + W_{\parallel,\rm turb} + W_{\rm Fermi} + W_{\rm beta})$ alongside exact total-$\mathbf{v}_{E,\rm reg}$ $W_\mu = \Delta(\mu_E B_{\rm reg}) - \int \mu_E\,dB_{\rm reg}$. Slab and final distributions subtract the exact 3D slab/ensemble mean velocity $\mathbf{u}_{\rm slab} = \langle\mathbf{v}\rangle_{\rm slab}$ before computing peculiar energies $K_{\rm pec} = \frac{1}{2}m|\mathbf{v}-\mathbf{u}_{\rm slab}|^2$ (+ $\mu B_{\rm reg}$ for GC), ensuring $E_{\rm bulk} + E_{\rm pec} \equiv \langle E_{\rm lab}\rangle$ identically.

### Limiting-Case Benchmarks (All Passed)
1. **Benchmark A — Mallet et al. (`2509.05518v2`) & Carrier-Frequency Lift (`bench_mallet`):** Across 13 non-zero cases ($\epsilon=10^{-4}$, $\Delta t=0.005$, $32$ gyrophases), Boris matches Theorem 1 to relative error **$1.8\times 10^{-6}\text{--}1.3\times 10^{-5}$** (sech/Gaussian) and **$7.5\times 10^{-5}\text{--}5.3\times 10^{-3}$** (Lorentzian, including $\eta=0.15$ carrier scan $\omega_0/\Omega_s = 0 \to 0.5 \to 0.85 \to 1.0$: $\Delta_{\rm rms} = 0.03333 \to 0.4654 \to 4.795 \to 12.965$, $389\times$ amplification). On the 14th check at the Bessel zero $J_1(3.8317)\approx 0$, $n=1$ vanishes cleanly to $1.11\times 10^{-4}$.
2. **Benchmark B — Büchner–Zelenyi Curved Sheet (`bench_bz`, $\delta B=0, E=0$):** Across $\kappa_B \in \{0.5, 0.8, 1.0, 1.3, 1.6, 2.0, 2.5, 3.0, 4.0, 5.0\}$ ($64/64$ crossings each), $\mathrm{rms}(\Delta\mu/\mu)$ peaks at $0.6279$ ($\kappa_B=1.3$) and decays exponentially through $0.3585$ ($\kappa_B=2.0$), $0.0771$ ($2.5$), $0.0132$ ($3.0$), $1.01\times 10^{-4}$ ($4.0$), and $2.08\times 10^{-6}$ ($5.0$), matching $\exp(-c_{\rm BZ}\kappa_B^2)$ with $c_{\rm BZ}=0.64\text{--}0.70$ over $\kappa_B\in[2.0, 4.0]$ ($0.582$ over $[2.0, 5.0]$), while energy is conserved to $|\Delta\mathcal{E}/\mathcal{E}_0| \le 2.9\times 10^{-13}$.
3. **Benchmark C — Maxwell Consistency, Energy Identity, Adiabatic MHD-Wave $W_\mu$ Null, and Boris–GC Equivalence (`bench_conservation`):** $\max|\nabla\cdot\mathbf{B}| = 3.64\times 10^{-17}$, $\max|\nabla\times\mathbf{E}+\partial_t\mathbf{B}|_{\rm FD} = 2.09\times 10^{-9}$ ($h=10^{-5}$), $\max|\Delta\mathcal{E}-\int q\mathbf{E}\cdot\mathbf{v}\,dt| = 3.27\times 10^{-13}$. In the laminar strong-guide-field adiabatic test ($b_g=2.0, \delta B=0$), Boris ($\mathcal{E}_{\rm pec}=1.7297435$) and Littlejohn GC ($1.7297616$) agree to **$1.04\times 10^{-5}$** with $\langle W_\mu\rangle = 1.47\times 10^{-5}$. In the large-amplitude **adiabatic MHD wave null test** ($\omega/\Omega_i=0.05$, $\delta B=\delta E=0.541$, $T_0=0.10$), total-$\mathbf{v}_{E,\rm reg}$ gives **$\langle W_\mu\rangle = 1.53\times 10^{-5}$** ($\mathrm{rms}(\ln\mu)=0.0263$). Across all 59 original runs in `sim_results.json` and all 64 new runs in `revision_sensitivity.json`, $\max|\Delta\mathcal{E}-W_{\rm tot}| \le 6.47\times 10^{-12}$.

---

## 6. Main Quantitative Test-Particle Results (`sim_results.json`, `slab_partition.csv`, `revision_sensitivity.json`)

### 6.1 Causal Band and Field-Component Ablation: Protons vs. Electrons (Baseline Imposed Fields)
*(Baseline prescribed fields: $\beta_{i,\rm up}=0.20, \beta_{e,\rm up}=0.05, b_g=0.10, E_{\rm rec}=0.10, L_x=40\,d_i$, `seed=42`; energies in $m_i v_A^2 = B_0^2/(\mu_0 n_0)$. **Budget reference:** available reconnection enthalpy $= 1.00\,m_i v_A^2$/pair; imposed Band I+II magnetic fluctuation energy at $z=0$ is $0.168\,m_i v_A^2$/particle [$0.153$ Band I + $0.0155$ Band II]. All gains below represent single-particle responses to undamped prescribed fields.)*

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

*(Note: In `proton/band3_LH`, `rms(ln mu)=1.873` reflects rapid reversible high-frequency $\mathbf{v}_E$-frame oscillation at $k_\perp\rho_i\gg 1$ with virtually zero irreversible heating: $W_\mu=0.0041$, $\Delta\mathcal{E}=1.3610$ vs. laminar $1.3650$. Across 4 seeds at $m_i/m_e=1836.15$, `band3` yields $\Delta\mathcal{E}=0.3592\pm 0.0065$, $W_\mu=0.02456\pm 0.00079$, $W_{\rm non\text{-}ad}=0.0371\pm 0.0025$; baseline full spectrum yields $\Delta\mathcal{E}=0.935\pm 0.274$ vs. GC $0.873\pm 0.265$, $W_\mu=0.0524\pm 0.0165$, inner-slab Boris/GC $= 1.322\pm 0.049$. See Section 6.4 for multi-seed paired proton Boris/GC and Band I-removed electron ensembles.)*

### 6.2 Guide-Field Crossover ($b_g = 0 \to 1.0$) and Turbulence Amplitude Scan
| Species & Case | $b_g=0.0$ (Boris / GC / $W_\mu$ / $\mathrm{rms}\ln\mu$) | $b_g=0.1$ | $b_g=0.3$ | $b_g=1.0$ |
|---|---|---|---|---|
| **Proton laminar** | 1.179 / 0.325 / 0.137 / 1.24 | 1.365 / 0.533 / 0.064 / 1.43 | 2.108 / 1.607 / 0.017 / 0.94 | **4.699 / 4.568** / 0.0003 / **0.17** |
| **Proton turbulent** | 6.618 / 1.788 / 0.951 / 3.51 | 6.555 / 1.937 / 2.105 / 3.54 | 6.569 / 3.340 / 2.846 / 3.57 | **8.412 / 6.427** / **3.431** / **3.86** |
| **Electron (400) laminar** | 0.010 / -0.009 / 0.012 / 1.37 | 0.181 / 0.171 / 0.0012 / 0.70 | 1.198 / 1.195 / 0.0007 / 0.044 | **4.144 / 4.143** / 0.0001 / **0.005** |
| **Electron (400) turbulent** | **0.714 / 0.588** / **0.075** / 2.13 | 0.550 / 0.443 / 0.064 / 1.99 | 0.756 / 0.750 / **0.051** / **1.78** | 1.966 / 1.967 / **0.027** / **1.57** |

*Turbulence-amplitude scaling (protons, $b_g=0.1, E_{\rm rec}=0.10$, `seed=42`):* `turb_scale` $= 0.0 \to 0.5 \to 1.0 \to 1.5$ yields Boris $\Delta\mathcal{E} = 1.365 \to 3.840 \to 6.555 \to 8.410$ vs. GC $0.533 \to 0.869 \to 1.937 \to 3.254$, $W_\mu = 0.064 \to 1.536 \to 2.105 \to 1.549$, $E_{p99}/T_0 = 12.7 \to 80.9 \to 150.0 \to 212.3$, and far-exhaust ($[30,40)\,d_i$) bulk share falling from $81.2\% \to 48.0\% \to 34.5\%$.

### 6.3 Spatial Test-Particle Velocity-Distribution Response vs. $|x|/d_i$ (`slab_partition.csv`)
*(Exact slab bulk-frame subtraction $K_{\rm pec}=\frac{1}{2}m|\mathbf{v}-\mathbf{u}_{\rm slab}|^2$ [+ $\mu B_{\rm reg}$ for GC]; core Maxwellian temperature $T_{\rm core} = K_{25}/0.6061907$; $\mathcal{E}_{\rm th,core}=\min(\frac{3}{2}T_{\rm core},\mathcal{E}_{\rm pec})$, $\mathcal{E}_{\rm nt,core}=\mathcal{E}_{\rm pec}-\mathcal{E}_{\rm th,core}$. **Scope caution:** These percentages describe how test-particle kinetic energy splits between mean slab drift and peculiar velocity spread in the over-driven baseline prescribed fields [$\Delta\mathcal{E}_i \approx 6.6\,m_i v_A^2 \gg 1.0\,m_i v_A^2$]; they are NOT a self-consistent division of released reconnection energy and shift markedly with Band I amplitude and driving strength—see Sections 6.4–6.5.)*

**Protons (`p_base_full`, `seed=42`, Boris vs. paired Adiabatic GC; extended `[40,60)` from `p_Lx_60`):**

| Slab $|x|/d_i$ | Boris: Bulk / Th / NT-core | GC: Bulk / Th / NT-core | Boris $E_{\rm pec}$ vs. GC $E_{\rm pec}$ | Boris $W_{\rm tot}$ vs. GC $W_{\rm tot}$ | Boris $W_\mu$ / $W_{\rm non\text{-}ad}$ | $\mathrm{rms}(\ln\mu)$ |
|---|---|---|---:|---:|---:|---:|
| $[0, 5)$ | 4.7% / 40.0% / 55.3% | 0.2% / 42.0% / 57.8% | 1.555 vs. 0.742 (+110%) | 1.473 vs. 0.300 (4.9$\times$) | 0.646 / 1.494 | 3.01 |
| $[5, 10)$ | 8.8% / 45.4% / 45.7% | 4.3% / 42.2% / 53.5% | 1.735 vs. 0.650 (+167%) | 1.757 vs. 0.289 (6.1$\times$) | 0.775 / 1.732 | 2.94 |
| $[10, 20)$ | 18.9% / 75.8% / 5.3% | 19.0% / 40.4% / 40.6% | 2.795 vs. 0.846 (+230%) | 3.282 vs. 0.633 (5.2$\times$) | 1.473 / 3.161 | 3.28 |
| $[20, 30)$ | 27.6% / 72.4% / 0.0% | 31.6% / 40.6% / 27.7% | 2.988 vs. 0.974 (+207%) | 3.953 vs. 1.010 (3.9$\times$) | 2.160 / 3.733 | 3.18 |
| $[30, 40)$ | 34.5% / 65.5% / 0.0% | 43.3% / 35.9% / 20.8% | 2.854 vs. 1.056 (+170%) | 4.177 vs. 1.442 (2.9$\times$) | 2.483 / 3.937 | 2.96 |
| $[40, 60)$ (`Lx=60`) | 37.9% / 62.1% / 0.0% | — | 2.625 | 4.054 | 2.505 / 3.896 | 3.01 |

*(In `p_base_full` at $20\text{--}60\,d_i$, strong non-adiabatic $\mu$-breaking broadens the entire proton core into a flat-top/shell distribution with $K_{25} > 0.404\,E_{\rm pec}$ so `NT-core = 0.0%`, whereas adiabatic GC retains a colder core plus an accelerated tail; in laminar Boris at $[30,40)\,d_i$, bulk share is `81.2%` with $E_{\rm pec}=0.252$. However, across all 8 baseline seeds `far_bulk` averages $50.9\% \pm 4.9\%$ (`seed=42` is the lowest of the 8 seeds), settling at $55.9\% \pm 1.5\%$ without Band I and $57.9\%\text{--}64.7\%$ in the sub-$1\,m_i v_A^2$ weak-drive regime, so these slab fractions reflect the imposed driving and single-seed variance rather than a universal reconnection partition.)*

**Electrons at Physical Mass Ratio $m_i/m_e = 1836.15$ (`e_mr1836_full`, `seed=42`, Boris vs. paired Adiabatic GC):**

| Slab $|x|/d_i$ | Boris: Bulk / Th / NT-core | GC: Bulk / Th / NT-core | Boris $E_{\rm pec}$ vs. GC $E_{\rm pec}$ | Boris $W_{\rm tot}$ vs. GC $W_{\rm tot}$ | Boris $W_\mu$ / $W_{\rm non\text{-}ad}$ | $\mathrm{rms}(\ln\mu)$ |
|---|---|---|---:|---:|---:|---:|
| $[0, 5)$ | 0.7% / 63.6% / **35.7%** | 1.0% / 66.3% / 32.7% | **0.2026 vs. 0.1668 (+21.5%)** | **0.1663 vs. 0.1299 (+28.0%)** | **0.0226 / -0.0008** | **1.43** |
| $[5, 10)$ | 6.0% / 64.6% / **29.4%** | 7.7% / 65.3% / 27.0% | **0.2056 vs. 0.1780 (+15.5%)** | **0.1812 vs. 0.1555 (+16.5%)** | 0.0117 / 0.0043 | 1.22 |
| $[10, 20)$ | 16.4% / 60.1% / 23.4% | 19.3% / 58.0% / 22.7% | 0.2110 vs. 0.1942 (+8.7%) | 0.2155 vs. 0.2036 (+5.8%) | 0.0075 / 0.0036 | 1.08 |
| $[20, 30)$ | 39.0% / 46.3% / 14.8% | 40.5% / 46.2% / 13.3% | 0.2399 vs. 0.2232 (+7.5%) | 0.3538 vs. 0.3367 (+5.1%) | 0.0070 / 0.0036 | 0.96 |
| $[30, 40)$ | 60.7% / 28.8% / 10.4% | 60.5% / 30.2% / 9.3% | 0.2218 vs. 0.2057 (+7.8%) | 0.5259 vs. 0.4812 (+9.3%) | 0.0042 / 0.0009 | 1.04 |

*(Across 4 seeds, `e1836` inner-slab $[0,5)\,d_i$ Boris/GC is $1.322 \pm 0.049$ with Band I and $1.402 \pm 0.044$ with Band I zeroed.)*

---

### 6.4 Band I Amplitude Sensitivity (Current-Sheet / Flapping Separation Study, `revision_sensitivity.json`, `band1_sensitivity.csv`)

Because the baseline Band I $\delta B_{\rm I}/B_0 = 0.553$ comes from mean-removed MMS time series where reversing $B_x$ carries $\approx 50\%\text{--}66\%$ of Band I power (Section 4), we systematically quantify how proton and physical-mass-ratio electron responses depend on Band I amplitude using the exact unmodified `sim_reconnection.cpp` solver (`band_mask=15` throughout so Band II–IV modes and phases remain strictly identical across all amplitudes). We run two physically complementary scans:
- **Scan A ($\delta B_{\rm I}$-only):** Reduces $\delta B_{\rm I}/B_0$ from $0.553 \to 0.0$ while holding $\delta E'_{\perp,\rm I}=0.428$ and Bands II–IV unchanged. As noted in Section 5, fixing $\delta E'_{\perp,\rm I}$ forces `sim_reconnection.cpp` to replace Band I's inductive $-\partial_t(w\delta\mathbf{A})$ with a large MHD-scale electrostatic potential $-\nabla(w\delta\phi)$, increasing GC work on `seed=42` while reducing magnetic turbulence.
- **Scan B (coupled Band I):** Scales both $(\delta B_{\rm I}, \delta E'_{\perp,\rm I})$ proportionally by $f_{\rm B1} \in \{1.0, 0.65, 0.35, 0.10, 0.0\}$ (keeping Band I's Alfvénic ratio $\delta E'_{\perp,\rm I}/\delta B_{\rm I}=0.774\,v_A$ intact; $f_{\rm B1}=0.65$ corresponds to removing $\approx 58\%$ of Band I power, and $f_{\rm B1}=0.0$ removes Band I completely, leaving paired Bands II–IV).

**Table 6.4a — Proton Band I Sensitivity (`seed=42`, $E_{\rm rec}=0.10, b_g=0.10$, paired Boris vs. Littlejohn GC):**

| Scan & Case ($N_p$) | $\delta B_{\rm I}/B_0$ | $\delta E'_{\perp,\rm I}$ | $u_{\delta B}(z=0)$ | Boris $\Delta\mathcal{E}$ | GC $\Delta\mathcal{E}$ | Boris / GC | $W_\mu$ | $W_{\rm non\text{-}ad}$ | $\mathrm{rms}(\ln\mu)$ | Far $[30,40)$ Bulk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Baseline (`16k`) | 0.553 | 0.428 | 0.1684 | 6.555 | 1.937 | **3.38** | 2.105 | 6.249 | 3.535 | 34.5% |
| A: $\delta B_{\rm I}=0.35$ only (`8k`) | 0.350 | 0.428 | 0.0768 | 5.589 | 1.709 | **3.27** | 1.943 | 5.314 | 3.191 | 33.3% |
| A: $\delta B_{\rm I}=0.15$ only (`8k`) | 0.150 | 0.428 | 0.0268 | 4.872 | 2.053 | **2.37** | 2.096 | 4.645 | 2.759 | 40.7% |
| A: $\delta B_{\rm I}=0.0553$ ($0.1\times$) only (`16k`) | 0.0553 | 0.428 | 0.0170 | **4.620** | **2.326** | **1.99** | 1.785 | 4.455 | 2.625 | **42.8%** |
| A: $\delta B_{\rm I}=0.0$ only (`8k`) | 0.000 | 0.428 | 0.0155 | 4.591 | 2.417 | **1.90** | 1.898 | 4.396 | 2.576 | 42.8% |
| B: Coupled $f_{\rm B1}=0.65$ (`8k`) | 0.359 | 0.278 | 0.0801 | 5.985 | 1.476 | **4.05** | 1.540 | 5.684 | 3.281 | 42.6% |
| B: Coupled $f_{\rm B1}=0.35$ (`8k`) | 0.194 | 0.150 | 0.0342 | 5.234 | 0.978 | **5.35** | 2.294 | 5.007 | 2.848 | 52.4% |
| B: Coupled $f_{\rm B1}=0.10$ (`8k`) | 0.0553 | 0.0428 | 0.0170 | 4.838 | 0.677 | **7.14** | 2.824 | 4.587 | 2.624 | 57.7% |
| B: Coupled $f_{\rm B1}=0.00$ [zero B1] (`16k`) | 0.000 | 0.000 | 0.0155 | **4.745** | **0.667** | **7.11** | **2.962** | 4.519 | 2.582 | **57.8%** |

**Table 6.4b — Multi-Seed Paired Boris vs. GC Ensembles (Protons: 8 seeds `[11, 22, 33, 42, 77, 137, 256, 2026]`; Electrons: 4 seeds `[11, 42, 137, 2026]`) Across Band I Levels:**

| Species & Ensemble | $u_{\delta B}(z=0)$ | Boris $\Delta\mathcal{E}$ | GC $\Delta\mathcal{E}$ | Mean Boris / GC | $W_\mu$ | $\mathrm{rms}(\ln\mu)$ | Far Bulk / Inner B/GC |
|---|---:|---:|---:|---:|---:|---:|---|
| **Proton** baseline ($f_{\rm B1}=1.0$, 8s `2k`) | 0.1684 | $6.76 \pm 0.51$ | $3.28 \pm 0.42$ | **$2.22 \pm 0.25$** | $2.68 \pm 1.03$ | $3.22 \pm 0.07$ | far bulk $50.9\% \pm 4.9\%$ |
| **Proton** $\delta B_{\rm I}=0.0553$ only (8s `2k`) | 0.0170 | $5.50 \pm 0.34$ | $2.38 \pm 0.17$ | **$2.42 \pm 0.26$** | $3.82 \pm 0.86$ | $2.60 \pm 0.04$ | far bulk $55.3\% \pm 3.3\%$ |
| **Proton** coupled $f_{\rm B1}=0.65$ (8s `2k`) | 0.0801 | $5.97 \pm 0.40$ | $2.36 \pm 0.37$ | **$2.81 \pm 0.34$** | $2.99 \pm 0.60$ | $3.01 \pm 0.06$ | far bulk $54.9\% \pm 4.4\%$ |
| **Proton** zero Band I ($f_{\rm B1}=0$, 8s `2k`) | 0.0155 | **$4.49 \pm 0.07$** | **$0.76 \pm 0.07$** | **$6.12 \pm 0.38$** | **$3.40 \pm 0.34$** | $2.46 \pm 0.04$ | far bulk **$55.9\% \pm 1.5\%$** |
| **Electron (1836.15)** baseline (4s `600`) | 0.1684 | $0.935 \pm 0.274$ | $0.873 \pm 0.265$ | — | $0.0524 \pm 0.0165$ | $1.76 \pm 0.18$ | **inner B/GC $= 1.322 \pm 0.049$** |
| **Electron (1836.15)** zero Band I (4s `600`) | 0.0155 | **$0.553 \pm 0.028$** | **$0.448 \pm 0.040$** | **$1.253 \pm 0.092$** | **$0.0503 \pm 0.0123$** | $1.85 \pm 0.15$ | **inner B/GC $= 1.402 \pm 0.044$** |

*(Additional `seed=42` $m_i/m_e=1836.15$ checks at $N_p=600$: `dB1=0.0553` only gives Boris $0.5277$ vs. GC $0.4618$, $W_\mu=0.0307$, inner $[0,5)\,d_i$ B/GC $= 1.603$; coupled $f_{\rm B1}=0.10$ gives Boris $0.4751$ vs. GC $0.4392$, $W_\mu=0.0262$, inner B/GC $= 1.340$.)*

**Key Findings of the Band I Sensitivity Study:**
1. **Reproduction & 8-Seed Clarification of the $\delta B_{\rm I}$-Only Drop:** On `seed=42`, reducing only $\delta B_{\rm I}$ tenfold lowers Boris/GC from $3.38 \to 1.99$ at $N_p=16\text{k}$ ($3.30 \to 2.04$ at $N_p=2\text{k}$), directly confirming the sensitivity of the single-seed ratio. The 8-seed paired ensemble reveals that `seed=42` had an unusually low baseline GC gain ($1.96$ vs. 8-seed mean $3.28 \pm 0.42$, baseline 8-seed B/GC $= 2.22 \pm 0.25$, ratio of means $2.06$); reducing only $\delta B_{\rm I}$ tenfold shifts Band I power into electrostatic potential and lowers both Boris and GC means to $5.50 \pm 0.34$ vs. $2.38 \pm 0.17$ (8-seed B/GC $= 2.42 \pm 0.26$, ratio of means $2.31$).
2. **Clean Band II Proton $\mu$-Breaking Survives Complete Removal of Band I:** When both $(\delta B_{\rm I}, \delta E'_{\perp,\rm I})$ are scaled down to zero, the huge Band I phase variance in proton $\Delta\mathcal{E}$ ($\pm 0.51 \to \pm 0.07$) and $W_\mu$ disappears, GC gain collapses toward laminar ($0.76 \pm 0.07$), and Band II Ion-Kinetic turbulence alone drives robust, strictly positive proton $\mu$-breaking on all 8/8 seeds ($W_\mu = 3.40 \pm 0.34$, Boris/GC $= 6.12 \pm 0.38$, Boris $\Delta\mathcal{E} = 4.49 \pm 0.07$).
3. **Physical-Mass-Ratio Electron $\mu$-Breaking Is Slightly *Stronger* Without Band I:** Zeroing Band I cuts electron 4-seed $\Delta\mathcal{E}$ scatter tenfold ($0.553 \pm 0.028$) and increases inner-slab $[0,5)\,d_i$ Boris/GC from $1.322 \pm 0.049$ to $1.402 \pm 0.044$ ($W_\mu = 0.0503 \pm 0.0123$), because artificial Band I $\delta B$ otherwise raises local $|B|$ inside neutral-sheet pockets and suppresses electron cyclotron/lower-hybrid resonance.
4. **Far-Exhaust Bulk Share Is Not Robust:** On `seed=42`, baseline far-exhaust bulk share ($34.5\%$) was the lowest of all 8 seeds (8-seed baseline mean $50.9\% \pm 4.9\%$), and reducing or removing Band I places it at $55.3\% \pm 3.3\%$ ($\delta B_{\rm I}$-only) and $55.9\% \pm 1.5\%$ (zero Band I), while $\Delta\mathcal{E}_i$ still exceeds $1.00\,m_i v_A^2$ by $4.5\times$ due to undamped Band II ($\delta E'_{\perp,\rm II} = 0.540$).

---

### 6.5 Energy-Budget Accounting and Sub-$1\,m_i v_A^2$ Weak-Drive Diagnostic (`budget_regime.csv`)

In our upstream ion normalization ($B_0=1, n_0=1, v_A=1$), the available energy reservoirs per ion-electron pair are:
- Upstream magnetic energy density: $B_0^2/(2\mu_0 n_0) = \mathbf{0.500\,m_i v_A^2}$.
- Available reconnection electromagnetic enthalpy (Poynting flux per inflowing pair): $B_0^2/(\mu_0 n_0) = \mathbf{1.000\,m_i v_A^2}$.
- Imposed magnetic fluctuation energy at $z=0$, $u_{\delta B}/n_0 = \frac{1}{2}\sum_b (\delta B_b/B_0)^2$: **$\mathbf{0.1684\,m_i v_A^2}$** at baseline ($0.1529$ Band I + $0.0155$ Band II + $1.85\times 10^{-5}$ Band III + $1.1\times 10^{-7}$ Band IV), dropping to **$0.0155\,m_i v_A^2$** when Band I is removed.

Because baseline proton gain ($6.77 \pm 0.51\,m_i v_A^2$, laminar $1.365\,m_i v_A^2$) exceeds the $1.00\,m_i v_A^2$ reconnection enthalpy, we test a **weak-drive test-particle regime** ($E_{\rm rec}=0.05$, `turb_scale` $\in \{0.0, 0.15, 0.25\}$, `seed=42`, $N_p=4000$ protons / $N_p=600$ electrons at $m_i/m_e=1836.15$) in which combined proton + electron gain remains below $1.00\,m_i v_A^2$ per pair:

| Case ($E_{\rm rec}=0.05, b_g=0.10$, `seed=42`) | $u_{\delta B}(z=0)$ | Boris $\Delta\mathcal{E}$ | GC $\Delta\mathcal{E}$ | Boris / GC | $W_\mu$ | $W_{\rm non\text{-}ad}$ | $\mathrm{rms}(\ln\mu)$ | Far $[30,40)$ Bulk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **Proton** laminar (`turb_scale=0`) | 0.0000 | 0.3418 | 0.0611 | 5.59 | 0.0271 | 0.2669 | 1.256 | 75.0% |
| **Proton** `scale=0.15`, all bands | 0.0038 | **0.5699** | 0.0809 | **7.04** | **0.2037** | 0.5162 | 1.810 | **64.7%** |
| **Proton** `scale=0.25`, all bands | 0.0105 | **0.9771** | 0.1409 | **6.93** | **0.4406** | 0.8992 | 2.155 | **57.9%** |
| **Proton** `scale=0.25`, zero Band I | 0.0010 | **0.5021** | 0.0575 | **8.73** | **0.2218** | 0.4522 | 1.773 | **63.3%** |
| **Proton** `scale=0.25`, Band I / II / III only | — | 0.810 / 0.522 / **0.342** | — | — | 0.234 / 0.207 / **0.022** | 0.705 / 0.472 / 0.267 | 1.93 / 1.84 / 1.38 | 64.4 / 63.6 / 74.8% |
| **Proton** `scale=0.25`, all bands (4-seed `2k`) | 0.0105 | **$1.114 \pm 0.087$** | $0.235 \pm 0.052$ | **$5.56 \pm 1.35$** | **$0.477 \pm 0.054$** | $1.078 \pm 0.094$ | $2.15 \pm 0.04$ | **$59.1\% \pm 1.6\%$** |
| **Proton** `scale=0.25`, zero Band I (4-seed `2k`) | 0.0010 | **$0.564 \pm 0.021$** | $0.060 \pm 0.004$ | **$9.47 \pm 0.76$** | **$0.281 \pm 0.039$** | $0.526 \pm 0.026$ | $1.80 \pm 0.04$ | **$59.8\% \pm 2.0\%$** |
| **Electron (1836.15)** laminar (`scale=0`) | 0.0000 | 0.0621 | 0.0601 | 1.033 | -0.0000 | 0.0036 | 0.331 | 82.7% (in B/GC 1.09) |
| **Electron (1836.15)** `scale=0.25`, all bands | 0.0105 | 0.1336 | 0.1290 | 1.036 | 0.0026 | 0.0019 | 0.765 | 80.1% (in B/GC 1.04) |
| **Electron (1836.15)** `scale=0.25`, zero Band I | 0.0010 | **0.1218** | 0.1163 | 1.046 | **0.0056** | 0.0035 | 0.854 | 82.8% (**in B/GC 1.28**) |

**Interpretation (strictly scoped):**
1. At `scale=0.25` without Band I, combined proton + electron gain is $0.502 + 0.122 = \mathbf{0.624\,m_i v_A^2 < 1.00\,m_i v_A^2}$ (and $0.570 + \sim 0.10 < 1.00\,m_i v_A^2$ at `scale=0.15` all bands). Note that even here, the turbulent proton excess ($\Delta\mathcal{E}_{\rm turb} - \Delta\mathcal{E}_{\rm lam} = 0.16\text{--}0.64\,m_i v_A^2$) still exceeds the *instantaneous* wave magnetic energy $u_{\delta B} = 0.0010\text{--}0.0105\,m_i v_A^2$ because the waves are undamped; thus this check remains a non-self-consistent test-particle diagnostic rather than an energy-conserving kinetic model.
2. Qualitatively, **proton band selectivity** (Bands I–II active; Band III identical to laminar at $0.3416$ vs. $0.3418$) and **strong non-adiabatic proton $\mu$-breaking** ($W_\mu = 0.20\text{--}0.44$ vs. laminar $0.027$) persist cleanly below $1\,m_i v_A^2$.
3. For **physical-mass-ratio electrons**, reducing wave amplitude $4\times$ reduces global non-adiabatic excess to $\approx 4\%\text{--}5\%$ (consistent with quadratic $\epsilon_E^2$ kick scaling in Theorem 1), while without Band I the inner-slab $[0,5)\,d_i$ Boris/GC ratio remains $1.28$ ($W_\mu=0.0056$, $\mathrm{rms}(\ln\mu)=0.854$).
4. Most importantly, far-exhaust proton bulk fraction jumps from $34.5\%$ (baseline) to **$57.9\%\text{--}64.7\%$**, directly demonstrating that bulk-vs-peculiar energy shares in a prescribed-field test-particle model cannot be interpreted as the division of released reconnection energy.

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
| **Electron ($1836.15$) zero Band I 4-seed ensemble** | **$0.553 \pm 0.028$** | **$0.0503 \pm 0.0123$** | **$0.0487 \pm 0.0204$** | **$1.855 \pm 0.151$** | GC $0.448\pm 0.040$; **inner B/GC $= 1.402\pm 0.044$** |
| **Electron ($1836.15$) Band III 4-seed ensemble** | **$0.3592 \pm 0.0065$** | **$0.0246 \pm 0.0008$** | **$0.0371 \pm 0.0025$** | **$1.552 \pm 0.034$** | $E_{p99}/T_0 = 38.5\pm 2.4$ (tight scatter) |

---

## 8. Weakest Step and What Remains Open

- **Weakest Step:** The electromagnetic turbulence is a prescribed, undamped random-phase superposition of Maxwell-consistent 3D plane waves calibrated to 3 MMS exhaust intervals rather than a self-consistent 3D Vlasov–Maxwell/PIC field. Consequently:
  1. **No energy conservation / particle back-reaction:** Baseline proton energy gains ($6.77 \pm 0.51\,m_i v_A^2$; laminar $1.365\,m_i v_A^2$) exceed the available upstream reconnection enthalpy ($1.00\,m_i v_A^2$/pair) and imposed Band I–II magnetic fluctuation energy ($0.168\,m_i v_A^2$/particle), so test-particle bulk/thermal/nonthermal slab shares cannot be read as a self-consistent division of released reconnection energy.
  2. **Band I sheet/flapping contamination:** `mms_calibration.py` uses mean-removed Welch PSDs across $B_x$-reversing current-sheet crossings ($\delta B_{\rm I}/B_0 = 0.553$ includes sheet/flapping power already present in the $\tanh(z)$ background); while Section 6.4 maps the full dependence down to zero Band I, direct time-domain separation of current-sheet motion from MHD waves in the raw MMS data remains to be done.
  3. **Missing coherent structures and weak-$B$ GC regularization:** Random-phase waves omit intermittent flux ropes, double layers, and electron phase-space holes, and in weak guide fields ($b_g \le 0.1$) paired Littlejohn guiding-center orbits require smooth regularization ($B_{\rm reg,0}=0.15$, $B_\parallel^* \ge 0.35 B_{\rm reg}$) where asymptotic guiding-center theory breaks down.
- **What Remains Open:** Self-consistent 3D fully kinetic Vlasov–Maxwell/PIC simulations at physical mass ratio $m_i/m_e = 1836$ and macroscopic exhaust length ($L_x \gtrsim 100\,d_i$, realistic $\omega_{pe}/\Omega_{ce}$) with particle back-reaction, wave damping, and intermittent coherent structures (flux ropes, solitary electron holes, thin reconnecting filaments) to determine the self-consistent division of released reconnection energy among bulk flow, thermal heating, and nonthermal tails as a function of distance from the X-line.

---

## 9. Files and Exact Reproduction Commands

All code and compact summary data reside in this folder:
- `analytical_theory.py` $\to$ `analytical_results.json`
- `mms_calibration.py` $\to$ `mms_calibration.json`
- `sim_reconnection.cpp` + `run_study.py` $\to$ `sim_results.json`, `convergence_tables.csv`, `slab_partition.csv`
- `nk_ensemble_check.py` $\to$ `nk_ensemble_convergence.json`
- `revision_sensitivity.py` $\to$ `revision_sensitivity.json`, `band1_sensitivity.csv`, `budget_regime.csv`

```bash
# 1. Analytical & symbolic verification (~2 s, 1 core):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 analytical_theory.py

# 2. Live 4-spacecraft MMS CDAWeb calibration (~3 min first download, ~17 s cached, 1 core):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 mms_calibration.py

# 3. Full 59-run C++17 Boris + Littlejohn GC benchmark, ablation, scan & convergence suite:
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_study.py

# 4. 8-seed proton N_k, fixed-spectrum dt, 4-seed electron (mr=400, 1836.15) & e1836 convergence check:
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 nk_ensemble_check.py

# 5. Band I amplitude sensitivity (dB-only, coupled, 8-seed proton & 4-seed e1836) and sub-1 m_i v_A^2 weak-drive suite:
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 revision_sensitivity.py
```
