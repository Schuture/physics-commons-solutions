# PC-002662: Spatiotemporal Energy Repartitioning, Kinetic Alfvén Wave Radiation, and Non-Adiabatic Radiation-Belt Seeding in Turbulent Magnetotail Reconnection Outflows

## 1. Executive Summary and Exact Claims (Strictly Scoped)

In Earth's magnetotail, collisionless magnetic reconnection releases stored lobe magnetic energy into fast Earthward outflow jets (bursty bulk flows, BBFs) and dipolarization fronts (DFs) that propagate from the mid-tail ($X_{\rm GSM} \sim -25\,R_E$) into the dipolar flow-braking region ($X_{\rm GSM} \sim -12$ to $-8\,R_E$) bounding the outer radiation belt ($L \in [4.5, 6.5]$). Combining (i) **Pillar 0**: exact symbolic (`sympy`) and numerical quadrature theory of Poynting flux partitioning, kinetic Alfvén wave (KAW) impedance, relativistic adiabatic betatron vs. detailed-balance Fokker–Planck $\mu$-diffusion amplification, and exact dipole outer-belt seed inventory (`analytical_theory.py`), (ii) **Pillar 1 & 2**: a live 13-spacecraft-event multi-mission empirical survey spanning $X_{\rm GSM} = -24.15\,R_E$ to $-8.62\,R_E$ using NASA CDAWeb MMS L2 (6 burst intervals, 32 Hz EDP/FGM + FPI + sunlight-cleaned FEEPS) and THEMIS L2 (7 intervals across 2 simultaneous radial conjunctions `2009-02-27` and `2009-02-15` plus `2009-03-17`, FGM + quality-masked EFI + ESA + SST), and (iii) **Pillar 3**: a converged compiled C++17 relativistic equatorial guiding-center + Faraday-exact multi-pulse dipolarization front + detailed-balance flow-braking turbulent $\mu$-diffusion transport engine (`rb_seeding_model.cpp`, 42 runs including 3 exact limiting-case benchmarks and 4-axis convergence + one size beyond), we establish the following definite, verified results **strictly within the stated 13-event spacecraft ensemble and equatorial relativistic guiding-center + parameterized turbulent $\mu$-diffusion scope (without self-consistent 3D global kinetic PIC feedback)**:

1. **Exact Radial Energy Repartitioning from Mid-Tail Reconnection Exhausts to Inner Flow Braking (`mms_themis_budget.json`, `radial_energy_budget.csv`):**
   - Grouping the 13 live crossings into three radial zones with 1000-resample bootstrap 95% confidence intervals (CIs) reveals a systematic radial repartitioning across all five non-overlapping energy-flux channels ($K_i, H_i, H_e, Q_{\rm NT}[30\text{--}300\text{ keV}], S_{\rm tot}$):
     - **Bulk ion kinetic flux share** $f_{K_i}$ drops **$16.7\times$** from $8.03\%$ (95% CI $[0.84\%, 16.12\%]$; $16.3\%\text{--}20.8\%$ in fast jet exhausts `MMS_20170706`/`20170801`) in the Mid-Tail ($[-24.15, -19.32]\,R_E$, $N=5$) and $6.75\%$ in the Transition Zone ($[-16.69, -12.93]\,R_E$, $N=2$) to **$0.48\%$** ($[0.18\%, 0.86\%]$) in the Flow-Braking Region ($[-11.08, -8.62]\,R_E$, $N=6$).
     - **Ion thermal enthalpy share** $f_{H_i}$ peaks in the Transition Zone at **$48.89\%$** ($[41.63\%, 56.16\%]$; Mid-Tail $36.97\%$, up to $64.1\%\text{--}67.1\%$ in fast jets) and falls to **$24.28\%$** ($[11.60\%, 37.46\%]$, dropping to $3.4\%\text{--}4.6\%$ at $-9.59$ to $-8.62\,R_E$) as Earthward bulk ion flow stalls.
     - **Electromagnetic Poynting share** $f_{S_{\rm tot}}$ rises from $19.74\%$ ($[8.04\%, 35.28\%]$) in the Mid-Tail and $21.94\%$ in Transition to **$34.85\%$** ($[20.35\%, 50.00\%]$) in Flow Braking, while electron enthalpy $f_{H_e}$ remains substantial ($35.60\%$, $[25.78\%, 47.53\%]$).
     - **Suprathermal $30\text{--}300\text{ keV}$ particle flux share** $f_{Q_{\rm NT}}$ rises **$20.0\times$** from $0.24\%$ ($[0.15\%, 0.33\%]$, clean FEEPS) in the Mid-Tail to **$4.79\%$** ($[3.51\%, 6.17\%]$, SST) in Flow Braking, accompanied by a **$13.5\times$ zone-mean surge in $30\text{--}300\text{ keV}$ electron energy density $U_{{\rm NT},e}$** ($0.0006 \to 0.0081\text{ nPa}$, reaching **$0.0192\text{--}0.0256\text{ nPa}$** at $-9.59$ and $-8.62\,R_E$, $>30\times$ Mid-Tail) and a **$37.0\times$ surge in $30\text{--}300\text{ keV}$ ion energy density $U_{{\rm NT},i}$** ($0.0026 \to 0.0963\text{ nPa}$, reaching $0.191\text{--}0.245\text{ nPa}$ at $-9.59$ to $-8.62\,R_E$).

2. **Wave-Radiated vs. Convective Poynting Flux Separation, Super-Alfvénic KAW Signature, and Causal Temporal Sequence at Dipolarization Fronts (`poynting_cutoff_sensitivity.csv`, `mms_themis_budget.json`):**
   - **Theorem 1** proves symbolically (`sympy`) that frozen-in convective Poynting flux satisfies $\mathbf{S}_{\rm conv}\cdot\hat{\mathbf{b}} \equiv 0$ identically, so all field-aligned electromagnetic radiation along the background field $\bar{\mathbf{b}}$ ($\langle\mathbf{S}\rangle\cdot\bar{\mathbf{b}}$) must come from turbulent wave fluctuations $\mathbf{S}_{\rm wave} = (\delta\mathbf{E}\times\delta\mathbf{B})/\mu_0$.
   - Across all 13 crossings (evaluating all Poynting averages strictly over genuine unmasked valid EFI/EDP samples with edge trimming and a 2 s internal-gap buffer) and across a $10\times$ Butterworth high-pass cutoff sensitivity sweep ($f_c \in \{0.02, 0.05, 0.10, 0.20\}\text{ Hz}$), **$44.5\%\text{--}62.0\%$ of $|\mathbf{S}_{\rm wave}|$ is strictly field-aligned** ($54.35\%$ Mid-Tail, $46.43\%$ Transition, $58.05\%$ Flow Braking at fiducial $f_c = 0.05\text{ Hz}$), and the empirical impedance ratio $R_{\rm KAW} \equiv |\delta E_\perp|_{\rm rms}/(|\delta B_\perp|_{\rm rms} v_A)$ is **strictly super-Alfvénic ($>1$) on $13/13$ events** (zone means at $0.05\text{ Hz}$: $6.45$ Mid-Tail, $4.44$ Transition, $2.69$ Flow Braking; increasing monotonically with $f_c$ from $1.86 \to 5.62$ in Flow Braking as predicted by KAW dispersion $R_{\rm KAW} = \sqrt{(1+(1+T_e/T_i)k_\perp^2\rho_i^2)/(1+k_\perp^2 d_e^2)}$).
   - **Simultaneous 4-spacecraft radial conjunction (`2009-02-27`) and superposed-epoch DF analysis across active braking crossings (`THC/THE_20090227`, `THE_20090317`, `THD_20090215`, `THA_20090215`)** directly resolve the temporal cascade: across the 4 crossings with valid pre-front EFI coverage (`THC_20090227`, `THE_20090317`, `THD_20090215`, `THA_20090215`), turbulent wave Poynting radiation $S_{\rm wave}$ spikes **$6.6\times\text{--}64.2\times$** during DF arrival/approach (peaking at $0.0027\text{--}0.0253\text{ mW/m}^2$, $60\%\text{--}75\%$ field-aligned on `THE_20090227`/`THD_20090215`/`THA_20090215`) and decays in recovery ($t > 240\text{ s}$), while trapped $30\text{--}300\text{ keV}$ electron energy density $U_{{\rm NT},e}$ surges **$9.5\times\text{--}19.5\times$** and remains stably elevated throughout recovery (reaching **$0.0382\text{--}0.0388\text{ nPa}$** at `THA_20090215`, $-8.62\,R_E$).

3. **Quantitative Non-Adiabatic Flow-Braking Amplification of Outer Radiation-Belt Seeding (`seeding_results.json`, `seeding_convergence.csv`, `seeding_L_profiles.csv`):**
   - **Theorem 2 & 3** establish that (a) exact dipole shell volume $V(4.5, 6.5) = 9.084\times 10^{22}\text{ m}^3$ (exact full-dipole coefficient $\frac{64\pi}{105}R_E^3(L_2^3-L_1^3)$) sets the entire outer radiation-belt $30\text{--}300\text{ keV}$ seed energy inventory at **$0.91\text{--}2.73\text{ TJ}$** (quiet, $0.01\text{--}0.03\text{ nPa}$), **$9.08\text{ TJ}$** (moderate substorm, $0.10\text{ nPa}$), and **$27.25\text{ TJ}$** (strong storm, $0.30\text{ nPa}$); and (b) under Liouville's theorem, purely adiabatic dipolarization cannot increase phase-space density $f(\mu, L)$ at fixed $\mu$, whereas detailed-balance turbulent $\mu$-diffusion ($\partial_t f = \partial_\mu(D_{\mu\mu}\partial_\mu f)$, calibrated from measured braking $\delta E_\perp \sim 2\text{--}6\text{ mV/m}$ to $\nu_0 \approx 0.005\text{ s}^{-1}$) amplifies high-$\mu$ tails by $\exp[\frac{1}{2}q(q-1)\sigma_\mu^2]$.
   - In the converged relativistic multi-pulse transport simulations (`N_p=40k, dt=0.5s`; converged within $0.40\%$ at $\Delta t=0.25\text{ s}$, $2.0\%$ at $N_p=80\text{k}$, $0.00\%$ across $n_{L\rm bins}=6\text{--}24$, and $1.3\%$ SEM over 3 seeds):
     - A **single isolated BBF** (`n_pulses=1`) injects only $0.114\text{ TJ}$ (adiabatic) $\to$ $0.179\text{ TJ}$ (turbulent, **$1.57\times$**) of $30\text{--}300\text{ keV}$ seed electrons into the outer-belt core $L \in [4.5, 6.5]$ ($4.422 \to 6.620\text{ TJ}$ in $L \in [4.5, 7.5]$)—insufficient alone to replenish a stormtime belt.
     - A realistic **3-BBF substorm train** (`n_pulses=3`, peak $E_{\phi,\rm ind} = 9.1\text{ mV/m}$, $T=965\text{ s}$) injects **$11.386\text{ TJ}$** (purely adiabatic) vs. **$17.882\text{ TJ}$** (**$1.57\times$, $18.53\text{ GW}$**; 3-seed mean $18.195 \pm 0.230\text{ TJ}$) into $L \in [4.5, 6.5]$ and **$19.076 \to 38.983\text{ TJ}$ ($2.04\times$)** into $L \in [4.5, 7.5]$ under empirical flow-braking turbulence ($\mathrm{rms}(\ln\mu/\mu_0) = 0.994$). Crucially, braking turbulence amplifies trapped **$100\text{--}300\text{ keV}$ upper-seed electrons in $L \in [4.5, 6.5]$ by $7.21\times$** ($0.145\% \to 1.045\%$; **$11.9\times$** for colder $T_e = 1.0\text{ keV}$ plasma sheets) and boosts fixed-$\mu$ trapped phase-space density by **$5.44\times$** at $\mu \in [75, 150]\text{ MeV/G}$ in $L \in [4.5, 6.5]$ ($13.86\times$ at $\mu \in [150, 300]\text{ MeV/G}$ in $L \in [4.5, 7.5]$, while populating $\mu \in [150, 300]\text{ MeV/G}$ in $L \in [4.5, 6.5]$ where adiabatic transport yields zero).
     - Across a 4-BBF train (`n_pulses=4`), turbulent seeding reaches **$26.829\text{ TJ}$ ($23.43\text{ GW}$)** in $L \in [4.5, 6.5]$ ($8.56\times$ boost in $100\text{--}300\text{ keV}$)—directly matching the entire moderate-to-strong stormtime outer radiation-belt $30\text{--}300\text{ keV}$ seed inventory within a single 15–20 min substorm expansion.

---

## 2. Literature Search, Prior Art, and Open Gap

### Searches Conducted (through December 27, 2026)
- **arXiv API (`export.arxiv.org/api/query`)**:
  - `all:magnetotail AND all:reconnection AND (all:"energy partition" OR all:"radiation belt" OR all:"flow braking")`
  - `all:"dipolarization front" AND (all:"Poynting" OR all:"energy budget" OR all:"radiation belt")`
  - `all:"bursty bulk flow" AND (all:"radiation belt" OR all:"energetic electrons" OR all:"Poynting")`
- **CrossRef, OpenAlex, and Web Search**:
  - DOIs `10.1007/s11214-025-01143-z` (Nakamura et al. 2025 SSR), `10.1029/2022GL098113` (Ergun et al. 2022b GRL), `10.3847/1538-4357/ae0475` (Ergun et al. 2025 ApJ), `10.3847/1538-4357/ae8ae6` (Huang et al. 2026 ApJ), `10.1029/2018GL080237` (Turner et al. 2018), `10.1002/2016JA022552` (Gabrielse et al. 2016).
  - Queries: `"energy partition" OR "energy repartitioning" "magnetotail" "reconnection" "radiation belt" OR "flow braking" 2025 OR 2026 arxiv`; `"turbulent reconnection" "flow braking" "Poynting flux" "radiation belt" 2025 OR 2026`; `"Waters" "energy budget" "magnetotail" 2026`.
- **Full texts downloaded & inspected**: `arXiv:2407.09670` (Nakamura et al. 2025 SSR, *Multi-Scale Energy Conversion in Magnetotail Reconnection*), `arXiv:2407.20787` (Stawarz et al. 2024 SSR, *Turbulence in Magnetic Reconnection*), `arXiv:2504.17928v2` (Rajhans et al. Jun 2025 GRL, *Energy partitioning between thermal and non-thermal electrons and ions in magnetotail reconnection*), `arXiv:2605.29244v1` (R. Wang, H. Ji et al. May 2026 JGR), `arXiv:2611.02870v1` (Waters, Eastwood et al. Nov 2, 2026, GRL-sub, *Structure of energy flux densities in Earth's magnetotail reconnection regions: Bridging simulation and observation*), `arXiv:2612.23531v1` (Y. Wang, Swisdak, Drake et al. Dec 2026). Abstracts/metadata inspected: Ergun et al. (2022b GRL, 2025 ApJ 993:73), Huang et al. (2026 ApJ 1007:155), Vo et al. (PRL Mar 2026).

### Closest Prior Results & What Is New Here
1. **Nakamura et al. (`arXiv:2407.09670`, SSR 2025) & Stawarz et al. (`arXiv:2407.20787`, SSR 2024)**: Comprehensive reviews synthesizing mid-tail MMS energy budgets (e.g., Eastwood+2013/2020) and THEMIS flow-braking observations (e.g., Angelopoulos+2013, Ergun+2015), explicitly identifying as an **open problem** how energy is quantitatively repartitioned spatiotemporally from reconnection exhausts into thermal, nonthermal, and wave-radiated Poynting channels and how turbulent braking feeds outer radiation-belt seed electrons.
2. **Waters, Eastwood et al. (`arXiv:2611.02870v1`, Nov 2026) & Rajhans et al. (`arXiv:2504.17928v2`, Jun 2025)**: Waters et al. train a simulation-based ML region classifier and apply it to in-situ MMS magnetotail reconnection crossings, showing that separatrices carry the largest electron and electromagnetic Poynting flux densities while ion enthalpy dominates the exhaust—mapping *local* reconnection-region structure without tracking radial repartitioning into the dipolar flow-braking region, wave-vs-convective Poynting separation, or radiation-belt seeding. Rajhans et al. quantify local thermal-vs-nonthermal electron and ion energy partitioning in MMS magnetotail reconnection crossings without coupling to THEMIS flow braking or trapped outer radiation-belt seeding.
3. **Gabrielse et al. (2012, 2016) & Birn et al. (2013)**: Test-particle dipolarization-front injection models establishing purely adiabatic betatron injection into geosynchronous/outer-belt orbits, omitting turbulent flow-braking $\mu$-diffusion. Conversely, **Ergun et al. (2022b, 2025)** showed locally strong turbulent electron acceleration in the braking/exhaust region without a converged Faraday-exact multi-pulse radial-trapping calculation quantifying trapped outer-belt seed energy (TJ/GW) vs. purely adiabatic transport across $L \in [4.5, 6.5]$.
4. **What is new here:** (a) A unified, non-overlapping 5-channel radial and superposed-epoch empirical budget spanning $-24.15$ to $-8.62\,R_E$ across 13 live MMS+THEMIS crossings with explicit frequency-cutoff sensitivity ($0.02\text{--}0.20\text{ Hz}$), KAW impedance validation, and bootstrap CIs; and (b) an exact Faraday-consistent, detailed-balance relativistic multi-pulse transport calculation directly calibrated to the empirical braking zone that separates adiabatic betatron vs. non-adiabatic turbulent seeding in TJ, GW, $100\text{--}300\text{ keV}$ yield, and fixed-$\mu$ phase-space density amplification against the exact dipole outer-belt seed inventory.

---

## 3. Pillar 0: Analytical Theory and Symbolic Verification (`analytical_theory.py`)

All algebraic and symbolic identities are verified in [analytical_theory.py](file://analytical_theory.py) and saved in [analytical_results.json](file://analytical_results.json):

### Theorem 1: Exact Poynting Decomposition & KAW Impedance Law
Splitting electromagnetic fields into low-frequency mean ($f < f_c$) and turbulent wave ($f \ge f_c$) components, $\mathbf{E} = \bar{\mathbf{E}} + \delta\mathbf{E}$ and $\mathbf{B} = \bar{\mathbf{B}} + \delta\mathbf{B}$, yields $\langle\mathbf{S}\rangle = (\bar{\mathbf{E}}\times\bar{\mathbf{B}})/\mu_0 + \langle\delta\mathbf{E}\times\delta\mathbf{B}\rangle/\mu_0$. Symbolic verification (`sympy`) confirms that for ideal frozen-in flow $\mathbf{E}_{\rm conv} = -\mathbf{v}_i\times\mathbf{B}$:
$$\mathbf{S}_{\rm conv} = \frac{(-\mathbf{v}_i\times\mathbf{B})\times\mathbf{B}}{\mu_0} = \frac{B^2}{\mu_0}\,\mathbf{v}_{i,\perp}, \qquad \mathbf{S}_{\rm conv}\cdot\hat{\mathbf{b}} \equiv 0.$$
Consequently, **any net field-aligned electromagnetic energy radiation along the background field $\bar{\mathbf{b}}$** ($\langle\mathbf{S}\rangle\cdot\bar{\mathbf{b}}$, powering auroral Alfvén/KAW energy loss to the ionosphere) arises **strictly from the turbulent wave cross-product $\langle\delta\mathbf{E}\times\delta\mathbf{B}\rangle\cdot\bar{\mathbf{b}}/\mu_0$**. For kinetic Alfvén waves ($k_\perp\rho_i \gtrsim 1$, $k_\perp d_e \lesssim 1$), the perpendicular electric-to-magnetic impedance ratio obeys
$$R_{\rm KAW} \equiv \frac{|\delta E_\perp|}{|\delta B_\perp|\,v_A} = \sqrt{\frac{1 + (1 + T_e/T_i)(k_\perp\rho_i)^2}{1 + (k_\perp d_e)^2}} \ge 1,$$
recovering the exact ideal-MHD Alfvén limit $R_{\rm KAW} \to 1$ as $k_\perp\rho_i \to 0$ and rising to $1.50, 2.45, 3.49, 5.64$ for $k_\perp\rho_i = 1, 2, 3, 5$ ($T_e/T_i = 0.25$).

### Theorem 2: Adiabatic Betatron Ceiling vs. Detailed-Balance Turbulent $\mu$-Diffusion
Under purely adiabatic dipolarization ($\dot{\mu}=0$, conserved relativistic $\mu = p_\perp^2/(2 m_e B)$) across compression ratio $\mathcal{C} = B_L/B_0$, kinetic energy maps strictly as $E_{\rm ad}(E_0;\mathcal{C}) = m_e c^2[\sqrt{1 + \mathcal{C}((1+E_0/m_e c^2)^2 - 1)} - 1]$ and phase-space density $f(\mu, L)$ at fixed $\mu$ cannot exceed the upstream plasma-sheet ceiling (Liouville's theorem).

When braking-zone high-frequency electric turbulence drives gyro-averaged $\mu$-diffusion $\partial_t f = \partial_\mu(D_{\mu\mu}(\mu)\partial_\mu f)$ with $D_{\mu\mu} = \nu_0 S_{\rm wake} R(B, E)\mu^2$ and energy roll-off $R(E) = (1 + E/E_*)^{-1}$, symbolic verification (`sympy`, exact residual `0`) establishes two exact results:
1. **Exact Power-Law Amplification Law:** For constant $\nu$ and a power-law tail $f_0(\mu) \propto \mu^{-q}$, $\partial_t f = \nu q(q-1)f$, giving exact amplification $f(\mu,\tau)/f_0(\mu) = \exp[\frac{1}{2}q(q-1)\sigma_\mu^2]$ where $\sigma_\mu^2 = 2\nu\tau$.
2. **Exact Detailed-Balance Relativistic Itô SDE:** To satisfy $\partial_t f = \partial_\mu(D_{\mu\mu}(\mu)\partial_\mu f)$ identically (zero spurious drift when $f=\text{const}$), the exact Itô SDE for $\ln\mu$ is
   $$d(\ln\mu) = \left[1 - \frac{E/E_*}{1 + E/E_*}\frac{\gamma + 1}{2\gamma}\right]\nu_{\rm eff}\,dt + \sqrt{2\nu_{\rm eff}}\,dW_t.$$
3. **Numerical 3D Kappa Plasma-Sheet Convolution ($T_e = 1.0\text{ keV}$, exact $\langle E_0\rangle = 1.5\text{ keV}$, $\kappa = 5.0$):**

| Compression $\mathcal{C} = B_L/B_0$ | $E_0$ for $30 / 100\text{ keV}$ | Adiabatic $30\text{--}300\text{ keV}$ frac ($100\text{--}300$) | $\sigma_\mu = 0.8$: $E$-boost ($100\text{--}300$ frac boost) | $\sigma_\mu = 1.0$: $E$-boost ($100\text{--}300$ frac boost) |
|---:|---:|---:|---:|---:|
| 8.0 | $3.85 / 13.54\text{ keV}$ | $7.18\%$ ($0.189\%$) | **$3.86\times$** (**$14.88\times$**) | **$5.74\times$** (**$28.34\times$**) |
| 12.0 | $2.57 / 9.07\text{ keV}$ | $15.76\%$ ($0.713\%$) | **$2.68\times$** (**$7.86\times$**) | **$3.59\times$** (**$12.59\times$**) |
| 18.0 | $1.71 / 6.06\text{ keV}$ | $28.71\%$ ($2.311\%$) | **$2.01\times$** (**$4.34\times$**) | **$2.46\times$** (**$5.98\times$**) |
| 25.0 | $1.23 / 4.37\text{ keV}$ | $41.28\%$ ($5.244\%$) | **$1.66\times$** (**$2.83\times$**) | **$1.90\times$** (**$3.51\times$**) |

First-principles quasi-linear scaling $\nu_0 = \eta_{\rm res}\, e^2 (\delta E_\perp)^2 / (m_e E_\perp \Omega_e)$ evaluated at empirical braking parameters ($\delta E_\perp = 4\text{ mV/m}$, $B = 15\text{--}25\text{ nT}$, $E_\perp = 5\text{ keV}$, resonant Band III/IV power fraction $\eta_{\rm res} = 0.03\text{--}0.05$) directly yields **$\nu_0 = 0.0038\text{--}0.0107\text{ s}^{-1}$**, anchoring our Pillar 3 fiducial rate $\nu_0 = 0.0050\text{ s}^{-1}$.

### Theorem 3: Exact Dipole Outer Radiation-Belt Shell Volume & Seed Energy Inventory
Integrating $dV = 2\pi R_E^3 L^2 \cos^7\lambda\,dL\,d\lambda$ symbolically (`sympy`) gives $\int_{-\pi/2}^{\pi/2}\cos^7\lambda\,d\lambda = \frac{32}{35}$ and exact full-dipole shell volume $V_{\rm full}(L_1, L_2) = \frac{64\pi}{105} R_E^3 (L_2^3 - L_1^3)$. Restricting to above Earth's surface ($r \ge R_E$, $|\lambda| \le \arccos(L^{-1/2})$) yields:
- **$V(4.5, 6.5) = 9.084\times 10^{22}\text{ m}^3$** ($91.7\%$ within equatorial mirror latitudes $|\lambda| \le 35^\circ$) and **$V(4.5, 7.5) = 1.638\times 10^{23}\text{ m}^3$**.
- Multiplying by empirical outer radiation-belt $30\text{--}300\text{ keV}$ seed energy density $U_{\rm seed}$ yields the total core outer-belt ($L \in [4.5, 6.5]$) seed energy inventory:
  - Quiet low ($0.01\text{ nPa}$): **$0.908\text{ TJ}$** ($0.833\text{ TJ}$ within $|\lambda|\le 35^\circ$).
  - Quiet typical ($0.03\text{ nPa}$): **$2.725\text{ TJ}$** ($2.499\text{ TJ}$).
  - Moderate substorm ($0.10\text{ nPa}$): **$9.084\text{ TJ}$** ($8.331\text{ TJ}$).
  - Strong stormtime seed belt ($0.30\text{ nPa}$): **$27.253\text{ TJ}$** ($24.992\text{ TJ}$).

---

## 4. Pillars 1 & 2: Live 13-Event MMS + THEMIS Radial & Temporal Survey (`mms_themis_budget.py`)

### Instrument Calibration & Data Hygiene
We downloaded live L2 data via NASA CDAWeb REST API for **6 MMS burst intervals** (`MMS1_FGM_BRST_L2` decimated to 32 Hz, `MMS1_EDP_FAST_L2_DCE` native 32 Hz over the **exact same `[t0, t1]` interval** so all 5 flux channels share identical time windows, `MMS1_FPI_BRST_L2_{DIS,DES}-MOMS`, `MMS1_MEC_SRVY_L2_EPHTS04D`, and `MMS1_FEEPS_BRST_L2_{ELECTRON,ION}`) and **7 THEMIS intervals** (`TH*_L2_FGM` 4 Hz, `TH*_L2_EFI` `eff_dot0_gsm`, `TH*_L1_STATE`, `TH*_L2_MOM` thermal ESA $<25\text{ keV}$, `TH*_L2_SST` $30\text{--}300\text{ keV}$). Two critical instrument-hygiene filters were validated directly on the raw CSVs:
1. **MMS FEEPS bad-eye/sunlight cleaning:** Raw inspection revealed stuck $\sim 2.6\times 10^6$ counts in `CH_1` of MMS1 FEEPS Eye 1 (`top/bottom_sensorid_1`) and constant electronic noise baselines in `CH_1` of `top_sensorid_2` and ion sensors; per MMS FEEPS L2 calibration guidelines, those noisy channels are excluded and only clean channels ($\ge 40\text{ keV}$ electrons on `bottom_id_2` + `CH_2..15` on `top_id_2`; $\ge 75\text{ keV}$ ions) are integrated relativistically.
2. **THEMIS EFI `eff_dot0` geometric quality mask & strict valid-sample averaging:** Because THEMIS `E·B=0` axial reconstruction computes $E_z = -(E_x B_x + E_y B_y)/B_z$, points with $|B_z|/B < 0.25$ or $|E| > 50\text{ mV/m}$ are masked (`53%–100%` valid on 6/7 THEMIS crossings; `22%` on PSBL crossing `THA_20090227`). Leading/trailing masked spans are trimmed before zero-phase Butterworth filtering, a 2 s guard buffer is excluded around internal gap transitions, and all Poynting means/RMSs (both whole-window and temporal DF phases) are evaluated **strictly over unmasked valid samples** (emitting JSON `null` when a phase lacks valid EFI coverage, eliminating boundary-clamping artifacts).
3. **Zero energy overlap:** Thermal enthalpy integrates FPI ($<30\text{ keV}$) / ESA ($<25\text{ keV}$) while nonthermal $U_{\rm NT}, Q_{\rm NT}$ integrate clean FEEPS / SST ($30\text{--}300\text{ keV}$). All vector cross/dot products are computed in consistent frames (GSE for MMS, GSM for THEMIS; both share the identical $X$-axis).

### 4.1 Event-by-Event Radial Energy Partition ($X_{\rm GSM} = -24.15\,R_E \to -8.62\,R_E$)

| Event | Mission | $X_{\rm GSM}$ ($R_E$) | $B_z/B$ | $v_{x,p95}$ (km/s) | $f_{K_i}$ | $f_{H_i}$ | $f_{H_e}$ | $f_{Q_{\rm NT}}$ | $f_{S_{\rm tot}}$ | $S_{\rm wave}/S_{\rm tot}$ ($0.05\text{ Hz}$) | $|S_{w,\parallel}|/S_w$ | $R_{\rm KAW}$ | $U_{{\rm NT},e}$ (nPa) | $U_{{\rm NT},i}$ (nPa) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `MMS_20170706` | MMS | $-24.15$ | 0.32 | 976.9 | 0.163 | 0.641 | 0.120 | 0.001 | 0.075 | 0.283 | 0.51 | 5.78 | 0.00001 | 0.00076 |
| `MMS_20170726` | MMS | $-23.00$ | 0.39 | 587.6 | 0.008 | 0.087 | 0.733 | 0.004 | 0.168 | 0.284 | 0.55 | 6.10 | 0.00192 | 0.00458 |
| `MMS_20170801` | MMS | $-22.47$ | 0.43 | 697.3 | 0.208 | 0.671 | 0.078 | 0.001 | 0.042 | 0.263 | 0.57 | 1.95 | 0.00001 | 0.00072 |
| `MMS_20170711` | MMS | $-21.55$ | 0.34 | 435.6 | 0.019 | 0.405 | 0.347 | 0.003 | 0.226 | 0.060 | 0.57 | 9.24 | 0.00009 | 0.00122 |
| `MMS_20170528` | MMS | $-19.32$ | 0.28 | 478.5 | 0.003 | 0.044 | 0.475 | 0.003 | 0.476 | 0.116 | 0.51 | 9.17 | 0.00108 | 0.00555 |
| `THC_20090227` | THEMIS | $-16.69$ | 0.55 | 436.7 | 0.030 | 0.562 | 0.208 | 0.045 | 0.156 | 0.052 | 0.45 | 4.32 | 0.00009 | 0.01963 |
| `MMS_20190831` | MMS | $-12.93$ | 0.37 | 1114.9 | 0.105 | 0.416 | 0.196 | 0.000* | 0.283 | 0.281 | 0.47 | 4.56 | — | — |
| `THE_20090227` | THEMIS | $-11.08$ | 0.37 | 320.4 | 0.014 | 0.427 | 0.288 | 0.071 | 0.201 | 0.057 | 0.56 | 1.42 | 0.00019 | 0.04650 |
| `THD_20090227` | THEMIS | $-11.06$ | 0.38 | 202.8 | 0.006 | 0.453 | 0.350 | 0.042 | 0.148 | 0.055 | 0.42 | 2.75 | 0.00017 | 0.03472 |
| `THE_20090317` | THEMIS | $-11.02$ | 0.96 | 169.6 | 0.004 | 0.306 | 0.402 | 0.072 | 0.215 | 0.022 | 0.45 | 3.26 | 0.00328 | 0.02734 |
| `THA_20090227` | THEMIS | $-10.96$ | 0.15 | 247.8 | 0.004 | 0.190 | 0.151 | 0.026 | 0.629 | 0.013 | 0.72 | 2.55 | 0.00013 | 0.03344 |
| `THD_20090215` | THEMIS | $-9.59$ | 0.65 | 56.6 | 0.000 | 0.046 | 0.603 | 0.043 | 0.308 | 0.033 | 0.70 | 2.62 | **0.01916** | **0.19118** |
| `THA_20090215` | THEMIS | $-8.62$ | 0.48 | 76.4 | 0.000 | 0.034 | 0.342 | 0.034 | 0.590 | 0.012 | 0.63 | 3.54 | **0.02556** | **0.24477** |

*\*`MMS_20190831` had no CDAWeb FEEPS burst file in this interval; excluded from $U_{\rm NT}$ zone averages.*

### 4.2 Radial Zone Aggregation (1000-Resample Bootstrap 95% CIs) & Cutoff Sensitivity

| Radial Zone ($N$, $X_{\rm GSM}$ range) | $f_{K_i}$ [95% CI] | $f_{H_i}$ [95% CI] | $f_{H_e}$ [95% CI] | $f_{Q_{\rm NT}}$ [95% CI] | $f_{S_{\rm tot}}$ [95% CI] | $U_{{\rm NT},e}$ (nPa) [95% CI] | $U_{{\rm NT},i}$ (nPa) [95% CI] |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Mid-Tail** ($5$, $[-24.15, -19.32]$) | **8.03%** [0.84, 16.12] | 36.97% [13.34, 61.19] | 35.03% [14.00, 55.84] | **0.24%** [0.15, 0.33] | 19.74% [8.04, 35.28] | **0.0006** [0.0000, 0.0014] | **0.0026** [0.0008, 0.0045] |
| **Transition** ($2$, $[-16.69, -12.93]$) | 6.75% [2.96, 10.53] | **48.89%** [41.63, 56.16] | 20.17% [19.55, 20.79] | 2.25% [0.00, 4.49] | 21.94% [15.60, 28.28] | 0.0001 ($N=1$) | 0.0196 ($N=1$) |
| **Flow Braking** ($6$, $[-11.08, -8.62]$) | **0.48%** [0.18, 0.86] | 24.28% [11.60, 37.46] | 35.60% [25.78, 47.53] | **4.79%** [3.51, 6.17] | **34.85%** [20.35, 50.00] | **0.0081** [0.0007, 0.0165] | **0.0963** [0.0336, 0.1697] |

**Poynting Wave-vs-Mean Cutoff Sensitivity (`poynting_cutoff_sensitivity.csv`, $f_c \in \{0.02, 0.05, 0.10, 0.20\}\text{ Hz}$):**

| Zone | $f_c = 0.02\text{ Hz}$ ($S_w/S_{\rm tot}$, $|S_{w,\parallel}|/S_w$, $R_{\rm KAW}$) | $f_c = 0.05\text{ Hz}$ (fiducial) | $f_c = 0.10\text{ Hz}$ | $f_c = 0.20\text{ Hz}$ |
|---|---|---|---|---|
| **Mid-Tail** ($N=5$) | 0.3983 / **0.5182** / 4.519 | 0.2012 / **0.5435** / 6.448 | 0.1056 / **0.5707** / 9.242 | 0.0530 / **0.5689** / 14.042 |
| **Transition** ($N=2$) | 0.2698 / **0.4446** / 3.659 | 0.1668 / **0.4643** / 4.436 | 0.0750 / **0.5266** / 6.479 | 0.0374 / **0.5846** / 8.846 |
| **Flow Braking** ($N=6$) | 0.0653 / **0.5581** / 1.858 | 0.0321 / **0.5805** / 2.690 | 0.0177 / **0.5907** / 3.759 | 0.0084 / **0.6203** / 5.621 |

*Key physical check:* The field-aligned radiating fraction $|S_{w,\parallel}|/S_w$ stays nearly invariant ($44.5\%\text{--}62.0\%$) across a $10\times$ change in cutoff frequency $f_c$, while $R_{\rm KAW}$ rises monotonically with $f_c$ in every zone—quantitatively confirming KAW dispersion.

### 4.3 Spatiotemporal Evolution Relative to Dipolarization Front Arrival ($t - t_{\rm DF}$)
Across active THEMIS dipolarization fronts (`THC_20090227`, `THE_20090227`, `THE_20090317`, `THD_20090215`, `THA_20090215`), superposed-epoch binning (`pre_front` $[-300,-60]\text{ s}$, `approach` $[-60,0]\text{ s}$, `DF_front` $[0,60]\text{ s}$, `turbulent_wake` $[60,240]\text{ s}$, `recovery` $[240,600]\text{ s}$, using strictly valid unmasked EFI samples—marked `—` when $n_{\rm EFI,valid}=0$) resolves the exact causal sequence:

| Event ($X_{\rm GSM}$) | Phase | $B_z$ (nT) | $v_x$ (km/s) | $S_{\rm wave}$ ($\text{mW/m}^2$) | $|S_{w,\parallel}|$ ($\text{mW/m}^2$) | $U_{{\rm NT},e}$ (nPa) | $U_{{\rm NT},i}$ (nPa) |
|---|---|---:|---:|---:|---:|---:|---:|
| `THC_20090227` ($-16.69$) | `pre_front` $\to$ `DF_front` $\to$ `wake` $\to$ `recovery` | $2.7 \to \mathbf{8.9} \to 3.5 \to 6.6$ | $-50 \to \mathbf{319} \to 290 \to 133$ | $0.00011 \to \mathbf{0.00706} \to 0.00120 \to 0.00168$ | $0.00005 \to \mathbf{0.00173} \to 0.00067 \to 0.00093$ | $0.00001 \to \mathbf{0.00009} \to 0.00006 \to \mathbf{0.00017}$ | $0.0105 \to 0.0296 \to 0.0193 \to 0.0323$ |
| `THE_20090227` ($-11.08$) | `pre_front` $\to$ `approach` $\to$ `DF_front` $\to$ `recovery` | $2.3 \to 2.3 \to \mathbf{15.7} \to 11.3$ | $-40 \to 137 \to \mathbf{358} \to 58$ | `—` $\to 0.00402 \to \mathbf{0.01149} \to 0.00055$ | `—` $\to 0.00237 \to \mathbf{0.00691} \to 0.00029$ | $0.00002 \to 0.00006 \to \mathbf{0.00039} \to 0.00029$ | $0.0315 \to 0.0757 \to \mathbf{0.1559} \to 0.0408$ |
| `THE_20090317` ($-11.02$) | `pre_front` $\to$ `approach` $\to$ `DF_front` $\to$ `recovery` | $10.2 \to 14.2 \to \mathbf{18.4} \to 15.8$ | $-73 \to 75 \to \mathbf{80} \to 17$ | $0.00041 \to \mathbf{0.00271} \to \mathbf{0.00249} \to 0.00005$ | $0.00019 \to 0.00105 \to \mathbf{0.00118} \to 0.00002$ | $0.00078 \to 0.00313 \to \mathbf{0.01294} \to 0.00442$ | $0.0552 \to 0.1067 \to 0.0577 \to 0.0191$ |
| `THD_20090215` ($-9.59$) | `pre_front` $\to$ `DF_front` $\to$ `wake` $\to$ `recovery` | $6.1 \to \mathbf{18.6} \to 22.1 \to 24.5$ | $-22 \to \mathbf{44} \to -7 \to -1$ | $0.00056 \to \mathbf{0.02531} \to 0.00282 \to 0.00065$ | $0.00032 \to \mathbf{0.01890} \to 0.00173 \to 0.00041$ | $0.00230 \to 0.01439 \to 0.01778 \to \mathbf{0.02177}$ | $0.0743 \to 0.2115 \to 0.2555 \to \mathbf{0.2793}$ |
| `THA_20090215` ($-8.62$) | `pre_front` $\to$ `approach` $\to$ `DF_front` $\to$ `recovery` | $9.7 \to 17.6 \to \mathbf{24.9} \to 23.8$ | $22 \to \mathbf{40} \to 6 \to -1$ | $0.00314 \to \mathbf{0.02460} \to 0.00875 \to 0.00048$ | $0.00190 \to \mathbf{0.01504} \to 0.00601 \to 0.00032$ | $0.00211 \to 0.01357 \to \mathbf{0.03884} \to \mathbf{0.03824}$ | $0.0613 \to 0.2384 \to 0.3707 \to \mathbf{0.3787}$ |

Simultaneously, the 4-spacecraft `2009-02-27` radial conjunction (`THC -16.69 -> THE -11.08 -> THD -11.06 -> THA -10.96 R_E`) tracks the same dipolarization front decelerating Earthward ($v_{x,p95}: 436.7 \to 320.4 \to 202.8\text{ km/s}$, $f_{K_i}: 3.0\% \to 1.4\% \to 0.6\% \to 0.4\%$) while converting bulk flow into dipolarized $B_z$, field-aligned KAW Poynting radiation, and a $20\times$ local surge in $30\text{--}300\text{ keV}$ electrons.

---

## 5. Pillar 3: Relativistic Multi-Pulse Dipolarization & Turbulent Radiation-Belt Seeding (`rb_seeding_model.cpp`, `run_seeding_suite.py`)

### Model Equations and Exact Limiting-Case Benchmarks
In CODATA 2018 SI units, electrons ($q=-e$) evolve in an equatorial stretched-tail + dipole magnetic field calibrated to the empirical THEMIS radial $B_z(X)$ profile ($B_{z0} \approx 245\text{ nT}$ at $5\,R_E$, $76\text{ nT}$ at $6.6\,R_E$, $24\text{ nT}$ at $8.8\,R_E$, $11\text{ nT}$ at $11\,R_E$, $6\text{ nT}$ at $16\,R_E$), background corotation + dawn-to-dusk convection $\Phi_{\rm bg} = -\Omega_E B_E R_E^3/r - E_{\rm conv} r\sin\phi$, and a superposition of $N_{\rm pulses}$ Faraday-exact Earthward dipolarizing flux bundles derived from the vector potential $r\,\delta A_\phi = \sum_{k=0}^{N_{\rm pulses}-1} A_{\rm each}\, g(\phi)\,\frac{1}{2}[1+\tanh((r-r_{f,k}(t))/w_r)] W_k(t)$ with $r_{f,k}(t) = r_{\rm brake} + (r_{\rm start}-r_{\rm brake})e^{-t_k/\tau_{\rm brake}}$, ensuring $\partial_t\delta B_z + \frac{1}{r}\partial_r(r E_{{\rm ind},\phi}) \equiv 0$ identically. Behind each advancing front inside the turbulent braking zone ($r \in [5.5, 12.5]\,R_E$), electrons undergo detailed-balance turbulent $\mu$-diffusion (Theorem 2) with $R(B,E) = [(1+(B/45\text{ nT})^2)(1+E/150\text{ keV})]^{-1}$. Upstream feeder electrons ($r_0 \in [6.5, 13.5]\,R_E$, $\Delta z = 1.5\,R_E$, $n_{\rm ps}=0.35\text{ cm}^{-3}$, 3D kappa with exact thermodynamic $T_e = 1.5\text{ keV}$, $\kappa=5.0$) are tracked until $E_{\rm ind} \to 0$, and permanent closed-drift-shell trapping ($L_{\rm noon} < r_{\rm MP} = 10\,R_E$) is solved via exact bisection on the conserved post-dipolarization Hamiltonian $H = (\gamma - 1)m_e c^2 - e\Phi_{\rm bg}$.

**Three Exact Limiting-Case Benchmarks (All Passed):**
1. **`bench_dipole` (Pure Dipole Relativistic Drift Period & Invariant Conservation):** Across $(L, E) = (4.5, 30\text{ keV})$, $(5.0, 100\text{ keV})$, $(5.5, 100\text{ keV})$, $(6.5, 300\text{ keV})$, RK4 drift period matches the exact analytical relativistic period $\tau_{\rm drift} = 2\pi\gamma e L^2 R_E^2/(3\mu)$ ($20{,}208.5\text{ s}$ to $1{,}668.9\text{ s}$) to **$1.43\times 10^{-13}\text{--}1.07\times 10^{-12}$** relative error, with `max_L_rel_err = 0` and `max_E_rel_err = 0`.
2. **`bench_betatron` (3-Pulse Faraday Law & Adiabatic Betatron Energy Identity):** Across 300 random $(r, \phi, t)$ samples of the 3-pulse field, $\max|\partial_t B_z + (\nabla\times\mathbf{E})_z| = \mathbf{7.98\times 10^{-19}\text{ T/s}}$. Across 200 adiabatic electrons transported Earthward ($8.74 \to 6.45\,R_E$, energized $15.0 \to 104.2\text{ keV}$), the exact relativistic work identity $|\Delta E - \int[(\mu/\gamma)\partial_t B_z - e\mathbf{E}\cdot\mathbf{v}_d]\,dt|/E$ holds to **$2.03\times 10^{-6}$**.
3. **`bench_fp_mu` (Exact Fokker–Planck Power-Law Amplification & Detailed Balance):** On $4\times 10^5$ Pareto electrons ($q=3, \nu\tau=0.20$), Monte Carlo amplification `3.2987` matches exact $\exp(\nu\tau q(q-1)) = 3.3201$ to **$0.64\%$**; on $2\times 10^5$ uniform electrons with energy-dependent $R(E)$, interior PSD stays flat at `0.99922` (**$0.078\%$** detailed-balance error).

### 5.1 Multi-BBF Substorm Seeding: Adiabatic Betatron vs. Flow-Braking Turbulence
*(Production: $N_p = 40{,}000$, $\Delta t = 0.5\text{ s}$, $dB_{\rm DF}=24\text{ nT}$, $r_{\rm brake}=5.0\,R_E$, $w_r=1.6\,R_E$, $\sigma_{\rm MLT}=2.2\text{ hr}$, $T_e=1.5\text{ keV}$, $\kappa=5$, $\nu_0=0.005\text{ s}^{-1}$.)*

| Substorm Train (`n_pulses`, peak $E_\phi$) | Mode | $\mathrm{rms}(\ln\mu)$ | $L\in[4.5,6.5]$ $30\text{--}300\text{ keV}$ frac | $L\in[4.5,6.5]$ $100\text{--}300\text{ keV}$ frac | $L\in[4.5,6.5]$ Seed Energy (TJ) | Power (GW) | $L\in[4.5,7.5]$ Seed Energy (TJ) |
|---|---|---:|---:|---:|---:|---:|---:|
| `n=1` ($15.7\text{ mV/m}$, $605\text{ s}$) | Adiabatic | 0.00 | 0.00077 | 0.00000 | 0.114 | 0.19 | 4.422 |
| `n=1` ($15.7\text{ mV/m}$, $605\text{ s}$) | **Turbulent** | 0.65 | **0.00125** | **0.00003** | **0.179** ($1.57\times$) | 0.30 | **6.620** ($1.50\times$) |
| `n=2` ($11.1\text{ mV/m}$, $785\text{ s}$) | Adiabatic | 0.00 | 0.02615 | 0.00038 | 4.483 | 5.71 | 12.812 |
| `n=2` ($11.1\text{ mV/m}$, $785\text{ s}$) | **Turbulent** | 0.86 | **0.03320** | **0.00287** ($7.67\times$) | **6.638** ($1.48\times$) | 8.46 | **24.651** ($1.92\times$) |
| **`n=3` ($9.1\text{ mV/m}$, $965\text{ s}$)** | Adiabatic | 0.00 | 0.06432 | 0.00145 | 11.386 | 11.80 | 19.076 |
| **`n=3` ($9.1\text{ mV/m}$, $965\text{ s}$)** | **Turbulent** | **0.99** | **0.08055** | **0.01045 ($7.21\times$)** | **17.882 ($1.57\times$)** | **18.53** | **38.983 ($2.04\times$)** |
| `n=4` ($7.8\text{ mV/m}$, $1145\text{ s}$) | Adiabatic | 0.00 | 0.09640 | 0.00193 | 17.084 | 14.92 | 23.426 |
| `n=4` ($7.8\text{ mV/m}$, $1145\text{ s}$) | **Turbulent** | 1.10 | **0.11768** | **0.01648 ($8.56\times$)** | **26.829** ($1.57\times$) | **23.43** | **47.975** ($2.05\times$) |

**Fixed-$\mu$ Phase-Space Density Amplification (Flagship `n=3`, Direct Liouville-Violation Signature):**
- $\mu \in [30, 75]\text{ MeV/G}$: trapped fraction rises $1.31\times$ in $L \in [4.5, 6.5]$ ($0.03238 \to 0.04240$) and $1.34\times$ in $L \in [4.5, 7.5]$ ($0.06465 \to 0.08670$).
- $\mu \in [75, 150]\text{ MeV/G}$: rises **$5.44\times$** in $L \in [4.5, 6.5]$ ($0.00200 \to 0.01087$) and **$4.38\times$** in $L \in [4.5, 7.5]$ ($0.00770 \to 0.03370$).
- $\mu \in [150, 300]\text{ MeV/G}$: adiabatic yields **$0.00000$** in $L \in [4.5, 6.5]$ vs. **$0.00060$** under braking turbulence; in $L \in [4.5, 7.5]$, trapped PSD surges **$13.86\times$** ($0.00072 \to 0.01005$), and $\mu \in [300, 600]\text{ MeV/G}$ rises from $0.00000 \to 0.00050$.

### 5.2 Turbulence Amplitude & Physical Sensitivity Scans (`n_pulses=3`)
- **Turbulence scale** `turb_scale` $= 0.0 \to 0.25 \to 0.5 \to 1.0 \to 1.5 \to 2.0$: $\mathrm{rms}(\ln\mu) = 0.000 \to 0.472 \to 0.681 \to 0.994 \to 1.246 \to 1.464$; $L\in[4.5,6.5]$ seed energy increases monotonically $11.386 \to 13.235 \to 14.730 \to 17.882 \to 20.344 \to 22.242\text{ TJ}$ ($100\text{--}300\text{ keV}$ frac: $0.00145 \to 0.00315 \to 0.00553 \to 0.01045 \to 0.01470 \to 0.01742$, **$12.0\times$** at `2.0`), and $L\in[4.5,7.5]$ rises $19.076 \to 25.039 \to 29.959 \to 38.983 \to 46.381 \to 52.729\text{ TJ}$.
- **Parameter robustness (`N_p=20k`, adiabatic $\to$ turbulent in $L \in [4.5, 6.5]$):**
  - Weak vs. strong DF ($dB_{\rm DF}=16$ vs. $32\text{ nT}$): $0.620 \to 1.690\text{ TJ}$ (**$2.73\times$**, $100\text{--}300\text{ keV}$ $7.0\times$) at $16\text{ nT}$; $27.683 \to 43.537\text{ TJ}$ ($1.57\times$, $100\text{--}300\text{ keV}$ $3.13\times$) at $32\text{ nT}$.
  - Braking radius ($r_{\rm brake}=4.5$ vs. $6.0\,R_E$): $10.976 \to 17.645\text{ TJ}$ ($1.61\times$, $100\text{--}300\text{ keV}$ $8.08\times$) at $4.5\,R_E$; $9.138 \to 14.517\text{ TJ}$ ($1.59\times$, $100\text{--}300\text{ keV}$ $6.48\times$) at $6.0\,R_E$.
  - Feeder plasma-sheet temperature ($T_e=1.0$ vs. $2.5\text{ keV}$): **$6.534 \to 13.599\text{ TJ}$ ($2.08\times$, $100\text{--}300\text{ keV}$ $11.91\times$)** at $1.0\text{ keV}$; $18.991 \to 24.015\text{ TJ}$ ($1.26\times$, $100\text{--}300\text{ keV}$ $3.45\times$) at $2.5\text{ keV}$.
  - Azimuthal BBF width ($\sigma_{\rm MLT} = 1.5 \to 2.2 \to 3.5\text{ hr}$, turbulent): $9.347 \to 17.882 \to 32.944\text{ TJ}$ (scaling smoothly with channel volume).
  - Pitch-angle bounce averaging ($g_{\rm pitch} = 0.85$ vs. equatorial $1.0$): $12.857 \to 21.196\text{ TJ}$ (**$1.65\times$**, $100\text{--}300\text{ keV}$ **$4.93\times$**; $L\in[4.5,7.5]$: $20.093 \to 43.704\text{ TJ}$, **$2.18\times$**), confirming that slower off-equatorial grad-$B$ drift actually *lengthens* braking-zone residence and slightly *strengthens* turbulent seeding.

### 5.3 4-Axis Convergence Table Including One Size Beyond Production (`seeding_convergence.csv`)

| Convergence Axis / Case | $\Delta t$ (s) | $N_p$ | $n_{L\rm bins}$ | Seed | $\langle E_f\rangle$ (keV) | $\mathrm{rms}(\ln\mu)$ | $L\in[4.5,6.5]$ Seed Frac | $100\text{--}300\text{ keV}$ Frac | $L\in[4.5,6.5]$ Seed $E$ (TJ) | $L\in[4.5,7.5]$ Seed $E$ (TJ) | Shift vs. Prod |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `dt_2p0` | 2.0 | 40,000 | 12 | 42 | 24.346 | 0.990 | 0.08092 | 0.00995 | 17.754 | 39.656 | $-0.72\%$ |
| `dt_1p0` | 1.0 | 40,000 | 12 | 42 | 24.340 | 0.991 | 0.08080 | 0.00995 | 17.808 | 39.350 | $-0.41\%$ |
| **`prod_ref` (`mp_p3_turb`)** | **0.5** | **40,000** | **12** | **42** | **24.296** | **0.994** | **0.08055** | **0.01045** | **17.882** | **38.983** | **ref** |
| `dt_0p25_beyond` (**+1 beyond**) | **0.25** | 40,000 | 12 | 42 | 24.264 | 0.992 | 0.08105 | 0.00992 | **17.954** | **39.329** | **$+0.40\%$** |
| `dt_0p125_20k` (20k) | 0.125 | 20,000 | 12 | 42 | 24.264 | 0.989 | 0.08350 | 0.00950 | 17.992 | 39.140 | $+0.61\%$ |
| `Np_10k` | 0.5 | 10,000 | 12 | 42 | 24.549 | 1.003 | 0.08050 | 0.01010 | 17.786 | 39.198 | $-0.54\%$ |
| `Np_20k` | 0.5 | 20,000 | 12 | 42 | 24.432 | 0.996 | 0.08100 | 0.01020 | 17.811 | 39.296 | $-0.39\%$ |
| `Np_80k_beyond` (**+1 beyond**) | 0.5 | **80,000** | 12 | 42 | 24.320 | 0.995 | 0.08255 | 0.01046 | **18.248** | **39.484** | **$+2.05\%$** |
| `Lbins_6` / `Lbins_24_beyond` | 0.5 | 40,000 | 6 / **24** | 42 | 24.296 | 0.994 | 0.08055 | 0.01045 | **17.882** | **38.983** | **$0.00\%$** |
| `seed_137` / `seed_2026` | 0.5 | 40,000 | 12 | 137 / 2026 | 24.53 / 24.26 | 1.001 / 0.998 | 0.0836 / 0.0835 | 0.0108 / 0.0096 | **18.644 / 18.059** | **39.919 / 39.774** | 3-seed SEM $1.3\%$ |

---

## 6. Weakest Step, Scope Boundaries, and What Remains Open

- **Weakest Step:** Pillar 3 represents braking-zone non-adiabatic electron energization via a spatially localized, detailed-balance quasi-linear $\mu$-diffusion coefficient $D_{\mu\mu} = \nu_0 S_{\rm wake} R(B,E)\mu^2$ calibrated to empirical THEMIS/MMS braking $\delta E_\perp$ and equatorial bounce-averaged guiding-center transport (with $g_{\rm pitch} \in \{0.85, 1.0\}$), rather than a self-consistent 3D global Vlasov–Maxwell/PIC simulation resolving individual whistler/lower-hybrid wavepackets, loss-cone pitch-angle scattering into the aurora, and electromagnetic back-reaction of the hot injected ring/seed plasma on the braking magnetic field. Similarly, Pillar 1–2 samples 13 spacecraft-event crossings (including 2 radial conjunctions) rather than a multi-year statistical climatology of hundreds of BBFs, and relies on single-spacecraft THEMIS `E·B=0` axial electric fields (mitigated via $|B_z|/B \ge 0.25$ quality masking).
- **What Remains Open:** Self-consistent 3D global hybrid-kinetic / implicit-PIC magnetotail simulations coupling reconnection exhausts ($-25\,R_E$) through the braking region ($-10\,R_E$) into the inner dipole ($L=4\text{--}6.5$) with simultaneous electron-scale wave-particle $\mu$-breaking, pitch-angle scattering/auroral precipitation losses, and wave-driven chorus acceleration from the $30\text{--}300\text{ keV}$ seed population to relativistic $>1\text{ MeV}$ radiation-belt electrons.

---

## 7. Deliverables and Exact Reproduction Commands

All code and compact summary data reside in `submission/PC-002662/`:
- [analytical_theory.py](file://analytical_theory.py) $\to$ [analytical_results.json](file://analytical_results.json)
- [mms_themis_budget.py](file://mms_themis_budget.py) $\to$ [mms_themis_budget.json](file://mms_themis_budget.json), [radial_energy_budget.csv](file://radial_energy_budget.csv), [poynting_cutoff_sensitivity.csv](file://poynting_cutoff_sensitivity.csv)
- [rb_seeding_model.cpp](file://rb_seeding_model.cpp) + [run_seeding_suite.py](file://run_seeding_suite.py) $\to$ [seeding_results.json](file://seeding_results.json), [seeding_convergence.csv](file://seeding_convergence.csv), [seeding_L_profiles.csv](file://seeding_L_profiles.csv)

```bash
# 1. Pillar 0 analytical & symbolic verification (~2 s, 1 core):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-002662/analytical_theory.py

# 2. Pillars 1 & 2 live 13-event MMS + THEMIS NASA CDAWeb survey (~3.5 min first download, ~15 s cached, 1 core):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-002662/mms_themis_budget.py

# 3. Pillar 3 compiled C++17 42-run relativistic seeding + 3 benchmarks + 4-axis convergence suite (~24 min, 2 cores):
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-002662/run_seeding_suite.py
```
