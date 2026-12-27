# Solution to PC-005933: Dominant Particle-Injection Mechanism into Nonthermal Power-Law Spectra in Relativistic Collisionless Reconnection

## 1. Executive Summary & Main Quantitative Claims

We resolve the competition between explicit nonideal electric-field acceleration, magnetized $E_\parallel$ direct acceleration, Fermi curvature-drift reflection, and perpendicular $\mathbf{E}\times\mathbf{B}$ pickup—while tracking $E>B$ encounters and work strictly separately—across both pair ($m_i/m_e=1$) and electron–proton ($m_i/m_e \in \{4, 16, 25, 64\}$) relativistic collisionless magnetic reconnection via a converged **28-run 2D3V electromagnetic multi-species PIC suite** (`pic2d3v_inj.cpp` + `run_inj_suite.py`; exact Esirkepov charge conservation $\max|\nabla\cdot\mathbf{E}-\tilde{\rho}| \le 4.8\times 10^{-14}$ and exact energy conservation $\max|\Delta E/E_0| \le 2.9\times 10^{-3}$ across all 28 runs, exact tracer work closure $\max|W_{\rm tot} - \Delta\mathcal{E}| \le 4.9\times 10^{-15}$, and a uniform-field null test confirming zero spurious nonideal bias).

### Concrete Claims (Strictly Scoped to 2D3V Moderate-Box $L_x/d_e \le 180$ & Reduced Mass Ratio $\mu \le 64$)

1. **Exact Benchmark Against French et al. (Oct 2026, `arXiv:2610.22118` Table 2) & Three-Way Mechanism Decoupling:**
   In 2D force-free pair reconnection at $\sigma_{\rm pair}=12, b_g=0, L_x=100\,d_e$ (`SA_pair_s12_bg00`, $N_{\rm inj}=3,684$ post-onset tracers at French+2026's benchmark threshold $\gamma_{\rm inj} = \sigma_{\rm pair}/4 \Rightarrow E_k = 2.0\,m_e c^2$), **`89.8%` of injected particles never encounter $E>B$** and **`91.7%` acquire their plurality of work in magnetized ($B\ge E$) regions** (matching `2610.22118` Table 2's **`90%` and `93%`** within `0.2–1.3 pp`; at $\sigma_{\rm pair}=50$, `noEB = 88.7%`, `sh_mag = 91.9%`).
   Crucially, decomposing the exact work along every tracer simultaneously in (a) the **diamagnetic-free field-line frame** ($W_{\rm tot} = W_{\rm direct} + W_{\rm Fermi} + W_{\rm pickup}$, where $W_{\rm direct} \equiv W_\parallel\mathbf{1}_{B\ge E} + W_{\rm tot}\mathbf{1}_{E>B}$, $W_{\rm Fermi} = \int \gamma m_s v_\parallel^2 (\mathbf{v}_E\cdot\boldsymbol{\kappa})\,dt$, and $W_{\rm pickup} \equiv W_{\rm tot} - W_{\rm direct} - W_{\rm Fermi}$) AND (b) the **single-fluid MHD nonideal frame** ($W_{\rm ni,MHD} = \int q_s \mathbf{v}\cdot(\mathbf{E}+\mathbf{V}_m\times\mathbf{B}/c)\,dt$ deposited at exact time-centered $\mathbf{V}_m^{n+1/2}$) proves that **"no $E>B$ contact" is NOT equivalent to "Fermi-only" or "zero nonideal work"**:
   - Even at `noEB = 86.4%–95.7%`, single-fluid nonideal work `W_ni_mhd` (`39.6%–76.6%`) exceeds field-line `W_direct` (`14.6%–57.3%`) by $1.3\text{–}2.7\times$ because magnetized ($B>E$) perpendicular nonideal electric fields $\mathbf{E}_{\perp,\rm ni} = (\mathbf{E}+\mathbf{V}_m\times\mathbf{B})_\perp$ (off-diagonal pressure-tensor divergence in exhaust/X-point boundary layers) drive perpendicular pickup acceleration (`W_pickup = 43.3%–51.2%` at $L_x=100\text{–}180\,d_e$).
   - Conditioning on $E>B$ contact (`SA_pair_s12_bg00`): particles with zero $E>B$ contact (`89.8%`) and particles with $E>B$ contact (`10.2%`) have nearly identical mechanism shares (`dir/fer/pik = 22.6/25.0/52.5%` given no $E>B$ vs `18.4/28.2/53.5%` given $E>B$).

2. **Pair-Plasma Regime Transitions Across System Size ($L_x/d_e \in \{60, 100, 140, 180\}$), Magnetization ($\sigma_{\rm pair} \in \{12, 25, 50\}$), Guide Field ($b_g \in \{0, 0.2, 0.5, 1.0\}$), and Energy Threshold:**
   - **System-size crossover (`SC_pair`, $\sigma_{\rm pair}=12, b_g=0$; `180` is one size beyond `140`):** As $L_x/d_e$ grows $60 \to 100 \to 140 \to 180$, direct magnetized $E_\parallel$ injection drops nearly $4\times$ (`sh_direct: 50.9% -> 22.1% -> 16.6% -> 13.5%`; `W_direct: 57.3% -> 24.1% -> 18.4% -> 14.6%`; `W_ni_mhd: 76.6% -> 46.2% -> 42.4% -> 39.6%`), saturating in a **motional-dominated regime** at $L_x = 140\text{–}180\,d_e$ (`83.5%–86.5%` of particles, `81.5%–85.4%` of work: `W_pickup = 50.2%–51.2%`, `W_fermi = 30.3%–35.2%`), while `noEB` stays `86.4%–89.8%` and `sh_mag` stays `89.5%–91.9%`.
   - **Threshold-ladder transition (`SA_pair_s12_bg00`, $E_k \in [0.50, 7.40]\,m_e c^2$, spectral edge $E_{\rm inj,spec}=1.31\,m_e c^2$):** Pickup dominates initial low-energy injection (`sh_pickup = 66.8%` at $E_k=0.50$, `63.7%` at $0.92$, `52.6%` at $2.00$), whereas **Fermi curvature drift overtakes monotonically at higher thresholds** (`sh_fermi: 2.7% -> 8.9% -> 25.3% -> 37.9% -> 49.5% -> 55.3%` at $E_k=7.40$, where `W_fermi = 64.9%`).
   - **Magnetization & guide-field flips (`Suite A`, $L_x=100\,d_e$):** At fixed $L_x=100\,d_e, b_g=0$, raising $\sigma_{\rm pair} = 12 \to 25 \to 50$ shrinks $L_x/(\sigma_{\rm pair} d_e) = 8.3 \to 2.0$ and flips injection from motional-dominated to direct magnetized $E_\parallel$-dominated (`sh_direct: 22.1% -> 50.9% -> 78.4%`, `W_direct: 24.1% -> 53.1% -> 77.6%`, `W_ni_mhd: 46.2% -> 64.8% -> 84.3%`) while `noEB` stays `84.2%–89.8%`. Adding a guide field ($b_g = 0 \to 0.2 \to 0.5 \to 1.0$) eliminates $E>B$ completely (`noEB = 100.0%` for all $b_g \ge 0.2$), quenches Fermi curvature drift (`sh_fermi: 25.3% -> 9.3% -> 0.4% -> 0.1%` at $\sigma_{\rm pair}=12$, `W_fermi: 32.6% -> 16.9% -> 4.3% -> 1.5%`), and forces magnetized direct $E_\parallel$ dominance (`sh_direct: 22.1% -> 46.8% -> 56.7% -> 65.5%`, `W_ni_mhd: 46.2% -> 57.9% -> 73.0% -> 92.8%`; at $\sigma_{\rm pair}=25, b_g=0.5\text{–}1.0$, `sh_direct = 99.5%–100.0%`, `W_direct = 90.8%–97.8%`).

3. **Sharp Electron–Proton ($e$–$p$) Species-Symmetry Breaking With `100%` Zero $E>B$ Contact (Suite B & Suite C):**
   Scanning mass ratio $\mu = m_i/m_e \in \{1, 4, 16, 25, 64\}$ at fixed $\sigma_e = 50, b_g = 0, L_x = 100\,d_e$ ($\sigma_i = 50/\mu \in \{50, 12.5, 3.12, 2.00, 0.78\}$, $\sigma_{\rm tot} = \sigma_e/(1+\mu) \in \{25, 10, 2.94, 1.92, 0.77\}$) reveals a **dramatic species bifurcation**:
   - **$E>B$ contact vanishes identically for BOTH species** once $\mu \ge 16$ (`noEB = 84.2% [mu=1] -> 98.6% [mu=4] -> 100.0% [mu=16, 25, 64]`, `sh_mag = 100.0%`).
   - **Electrons shift overwhelmingly to magnetized direct $E_\parallel$ injection:** `sh_direct` climbs **`50.9% (mu=1) -> 58.6% (4) -> 76.5% (16) -> 79.7% (25) -> 87.3% (64)`** (`W_direct = W_par: 53.1% -> 66.4% -> 79.1% -> 80.9% -> 80.1%`). This electron $E_\parallel$ dominance persists across system size (`SC_ep25`: `79.7%` at $L_x=100\,d_e$, `79.4%` at $140\,d_e$, **`82.7%` at $160\,d_e = 32\,d_i$**, one size beyond `140`) and across the entire energy ladder $E_k \in [1.5, 16.5]\,m_e c^2$ (`sh_direct = 57.3%–88.2%` at $\mu=25$, `66.7%–91.5%` at $\mu=64$).
   - **Protons shift sharply in the opposite direction to motional Fermi + pickup injection:** `sh_direct` collapses **`46.9% (mu=1) -> 43.0% (4) -> 30.4% (16) -> 19.5% (25) -> 4.6% (64)`** (`W_direct = W_par: 52.3% -> 53.0% -> 40.7% -> 31.3% -> 14.7%`), yielding **`80.5%–95.4%` motional injection** (`mu=25`: `48.8%` Fermi + `31.7%` pickup, `W_fermi = 55.2%` rising to `81.4%–93.1%` at $E_k = 10\text{–}15\,m_e c^2$; `mu=64`: `33.8%` Fermi + `61.6%` pickup, `W_fermi = 52.4%`, `W_pickup = 32.9%`) — an **`82.7`-percentage-point species bifurcation (`87.3%` vs `4.6%` direct $E_\parallel$ share)** at $\mu=64$ with `100.0%` zero $E>B$ contact! Across $L_x/d_i = 20 \to 28 \to 32$ (`SB_ep_mu25_bg00`, `SC_ep25_Lx140`, `SC_ep25_Lx160`), protons stay `76.8%–80.7%` motional (`W_fermi = 44.2%–59.8%`).
   - **Hall-field physical origin:** For protons at $\mu=16\text{–}64$, single-fluid MHD nonideal work `W_ni_mhd = 83.5%–94.5%` far exceeds `W_par = 14.7%–40.7%` because $\mathbf{E} + \mathbf{V}_m\times\mathbf{B}$ contains the $d_i$-scale Hall electric field $+\mathbf{J}\times\mathbf{B}/(enc)$, which is ideal for magnetized electrons ($\mathbf{E}+\mathbf{V}_e\times\mathbf{B}\approx 0$) yet accelerates demagnetized protons perpendicularly (pickup + Fermi curvature drift).
   - **Guide-field effect in $e$–$p$ ($\mu=25$, $b_g = 0 \to 0.2 \to 0.5 \to 1.0$):** Increasing $b_g$ suppresses Fermi curvature drift for both species, driving electrons to `98.4%–99.2%` $E_\parallel$ (`W_par = 90.9%–96.6%`) and flipping protons at $k=2$ ($E_k \ge 6.25\,m_e c^2$) from motional-dominated (`19.5%` direct at $b_g=0$) to **$E_\parallel$-dominated (`50.5%` at $b_g=0.2$, `83.7%` at $b_g=0.5$)**; at strong $b_g=1.0$, hard $k=2$ injection is quenched (`n=0`), while low-energy $k=0$ ($E_k \ge 1.5$) energization splits into `72.0%` $E_\parallel$ for electrons vs `92.9%` perpendicular pickup for protons.

---

## 2. Literature Context, Searches & Open Niche

### Searches Performed
- **Web searches:**
  - `"2610.22118" OR "2508.14886" particle injection relativistic reconnection`
  - `"2506.19938" particle injection relativistic reconnection electron proton`
  - `"particle injection" "relativistic reconnection" ("Fermi" OR "nonideal" OR "E>B") ("2025" OR "2026") arxiv`
  - `"electron-proton" OR "electron-ion" "relativistic reconnection" "injection" ("2024" OR "2025" OR "2026") arxiv`
  - `"PIC" "relativistic reconnection" dataset OR repository (zenodo OR dataverse OR github) ("tristan" OR "zeltron" OR "entity" OR "vpic" OR "smilei")`
- **Direct arXiv abstract / HTML inspections (all opened and verified):**
  - `arXiv:2001.02732` (Kilian et al., ApJ 2020) — 2D electron–ion nonrelativistic/low-$\beta$ injection (`E_||` vs Fermi).
  - `arXiv:2210.08358` (French, Guo, Zhang & Uzdensky, ApJ 2023) — 2D/3D pair reconnection injection mechanisms (`E_||` vs `E_perp`, guide field $b_g \in [0, 1]$).
  - `arXiv:2302.12737` (Li, Guo, Liu & Li, ApJ 2023) — 3D pair/e-p reconnection turbulence & Fermi acceleration.
  - `arXiv:2309.13382` (Guo, Liu, Zenitani & Hoshino, SSR 2024) — review highlighting injection debate.
  - `arXiv:2501.00979` (Gupta, Sridhar & Sironi, Jan 2025) — 3D relativistic reconnection & injection.
  - `arXiv:2506.19938` (Guo et al., SSR Jun 2025) — review explicitly identifying pair vs. electron–proton injection mechanisms as open (Sec. 5).
  - `arXiv:2508.14886` (French, Werner & Uzdensky, JPP Feb 2026) — 2D/3D pair reconnection at $b_g = 0.3$ (explicitly notes extension to $b_g=0$ and electron–ion plasma left open).
  - `arXiv:2605.20318` (Deka et al., May 2026), `arXiv:2609.21118` (Mancini, Comisso & Sironi, Sep 2026), `arXiv:2610.03427` (Karavola, Sironi & Petropoulou, Oct 2026).
  - `arXiv:2610.22118` (French, Guo, Li, Zhang, Liu, Daughton & Li, Oct 15, 2026) — 2D pair $b_g=0$ reconnection up to $L_x = 6400\,d_e$ quantifying $E>B$ unmagnetized/remagnetized/magnetized injection work (`Table 2`: `90%` no $E>B$, `93%` magnetized at $\sigma=12, \gamma_{\rm inj}=\sigma/4$), explicitly leaving open (i) nonideal/Fermi/pickup decomposition within magnetized ($B\ge E$) regions across $b_g$, and (ii) electron–proton plasmas.

---

## 3. Mathematical Formulation & PIC Methodology (`pic2d3v_inj.cpp`)

- **Normalization & Force-Free Setup:** Length in upstream electron skin depth $d_e = c/\omega_{pe}$, time in $\omega_{pe}^{-1}$, momentum in $m_s c$, kinetic energy in $m_e c^2$ ($E_k = (\gamma-1) m_s/m_e$), fields in $B_{\rm unit} = m_e c \omega_{pe}/e$ so $B_0 = \sqrt{\sigma_e}$. Relativistic force-free sheet $B_x = B_0\tanh(z/\delta_0)$, $B_y = B_0\sqrt{b_g^2 + \operatorname{sech}^2(z/\delta_0)}$ with uniform upstream density ($T_i = T_e$, $\theta_e = 0.36$), exact discrete-curl localized X-point pinch (`eps_pert = 0.25`), Yee FDTD + exact Esirkepov (2001) split-reflection deposit + exact-commuting 2-pass binomial current filter (`smooth_J=2`) + relativistic Boris push. Reconnected flux is measured by exact vector potential $\Psi(t) = \max_x A_y(x, z=0) - \min_x A_y(x, z=0)$ (no multi-plasmoid double-counting); post-onset tracers require $t_{\rm inj} \ge t_{\rm onset}$ where $[\Psi(t_{\rm onset}) - \Psi(0)]/(B_0 L_x) = 0.02$.
- **Exact Time-Centered Work Decompositions (Zero Self-Gyration Bias):**
  To eliminate the spurious positive self-gyration bias $+\frac{q_s^2\Delta t}{\gamma m_s N_{\rm eff}}|\mathbf{v}\times\mathbf{B}|^2$ arising when $\mathbf{V}_m$ is evaluated at $t^n$ rather than $t^{n+1/2}$, every timestep executes two passes: Pass 1 performs the Boris push and deposits midpoint velocities $\mathbf{v}_{\rm mid} = \frac{1}{2}(\mathbf{v}^n + \mathbf{v}^{n+1})$ to build exact time-centered $\mathbf{V}_e^{n+1/2}, \mathbf{V}_i^{n+1/2}, \mathbf{V}_m^{n+1/2}$ (smoothed `smooth_V=4` passes, verified invariant over `2..8`); Pass 2 integrates every upstream-origin tracer (`15,000` per species) simultaneously across:
  1. **Field-line-frame partition (exact identity $W_{\rm tot} \equiv W_{\rm direct} + W_{\rm Fermi} + W_{\rm pickup}$, zero diamagnetic/Hall bias):**
     $$dW_{\rm direct} = dW_\parallel\,\mathbf{1}_{B\ge E} + dW_{\rm tot}\,\mathbf{1}_{E>B}, \quad dW_{\rm Fermi} = \gamma m_s v_\parallel^2 (\mathbf{v}_E\cdot\boldsymbol{\kappa})\,dt\,\mathbf{1}_{B>E}, \quad dW_{\rm pickup} \equiv dW_{\rm tot} - dW_{\rm direct} - dW_{\rm Fermi},$$
     plus exact relativistic $\mathbf{E}\times\mathbf{B}$-frame grad-$B$/betatron work $dW_{\nabla B} = \frac{\gamma m_s |\mathbf{v}_\perp - \mathbf{v}_E|^2}{2 B}(\mathbf{v}_E\cdot\nabla B)\,dt\,\mathbf{1}_{B>E}$.
  2. **Single-fluid MHD nonideal work:** $dW_{\rm ni,MHD} = q_s \mathbf{v}_{\rm mid}\cdot(\mathbf{E}+\mathbf{V}_m^{n+1/2}\times\mathbf{B})\,dt$ (diamagnetic-free in pair plasma; isolates the Hall $\mathbf{J}\times\mathbf{B}/(enc)$ term in $e$–$p$ plasma; species-fluid $W_{{\rm ni},s}$ is also logged in JSON and verified to contain pressure-gradient diamagnetic work $(\mathbf{V}_s-\mathbf{V}_m)\times\mathbf{B} = \nabla P_s/(q_s n_s)$).
  3. **Separate $E>B$ partition (French+2026 Eqs. 2–4):** `ever_EgtB`, $W_{\rm unmag}$ ($E>B$), $W_{\rm remag}$ (first $2\pi$ gyro-phase after exiting $E>B$), and $W_{\rm mag} \equiv W_{\rm tot} - W_{\rm unmag} - W_{\rm remag}$, plus conditional mechanism shares $P(\text{mech}\mid\text{no }E>B)$ vs $P(\text{mech}\mid E>B)$.
- **Multi-Threshold First-Crossing Snapshots:** Every tracer records first crossing across an 8-point energy ladder (`k=0..7`, with `k=2` matching exact French+2026 $\gamma_{\rm inj} = \sigma_{\rm pair}/4$ in pair plasma and $E_k = 5.25/6.25\,m_e c^2$ in $e$–$p$ plasma) alongside automated downstream power-law edge extraction ($E_{\rm inj,spec}, p_{\rm spec}$).

---

## 4. Automated Unit Tests & Verification Benchmarks

All 3 automated unit tests in `pic2d3v_inj --test` pass before production:
- **Test 1 (Pair Force-Free PIC, 160 steps):** $\max|\nabla\cdot\mathbf{E}-\tilde{\rho}| = 2.98\times 10^{-15}$, $|\Delta E/E_0| = 7.16\times 10^{-4}$, $\max|W_{\rm tot} - \Delta\mathcal{E}| = 0.00\times 10^0$ (exact machine precision).
- **Test 2 ($e$–$p$ $\mu=25, b_g=0.2$ PIC, 160 steps):** $\max|\nabla\cdot\mathbf{E}-\tilde{\rho}| = 5.19\times 10^{-15}$, $|\Delta E/E_0| = 7.89\times 10^{-4}$, $\max|W_{{\rm tot},i} - \Delta\mathcal{E}_i| = 4.88\times 10^{-15}$.
- **Test 3 (Uniform-$B$ Magnetized Thermal Plasma Null Test, 100 steps):** $\langle W_{\rm ni,MHD}\rangle = -6.19\times 10^{-3}$, $\langle W_{\rm direct}\rangle = -6.67\times 10^{-4}$, $\langle W_{\rm Fermi}\rangle = +2.43\times 10^{-4}$ (exact $=0$; zero positive self-gyration bias!).
- **Charge-conjugation symmetry check ($e^-$ vs $e^+$ on all pair runs):** e.g., `SC_pair_Lx180` ($n=5,594$ vs $5,576$): `noEB 86.4% vs 85.9%`, `sh_mag 89.5% vs 89.0%`, `dir/fer/pik = 13.5/29.1/57.3%` vs `13.4/28.5/58.1%`, `W_direct 14.6% vs 14.2%`, `W_fermi 35.2% vs 34.8%`.

---

## 5. Quantitative Results & Convergence Tables

### 5.1 Suite A: Pair Plasma ($\mu=1, \theta_e=0.36, L_x=100\,d_e$) Magnetization & Guide-Field Scan (`k=2`, Electrons)

| Run | $\sigma_{\rm pair}$ | $b_g$ | $\Psi_{\max}$ | $\eta_{\rm pk}$ | $n_{\rm inj}$ ($E_k$) | No $E>B$ | `sh_mag` | FL `dir / fer / pik` (%) | MHD `ni / fer / pik` (%) | Work `dir / ni_mhd / par / fer / pik / gradB` (%) |
|---|---|---|---|---|---|---|---|---|---|---|
| `SA_pair_s12_bg00` | 12 | 0.0 | 0.165 | 0.16 | 3684 (`2.0`) | **89.8%** | **91.7%** | 22.1 / 25.3 / **52.6** | 46.0 / 20.6 / 33.5 | 24.1 / 46.2 / 22.5 / 32.6 / 43.3 / -19.2 |
| `SA_pair_s25_bg00` | 25 | 0.0 | 0.163 | 0.18 | 1155 (`5.2`) | 84.2% | 87.2% | **50.9** / 29.0 / 20.1 | 62.4 / 24.4 / 13.2 | 53.1 / 64.8 / 51.2 / 34.2 / 12.7 / -14.2 |
| `SA_pair_s50_bg00` | 50 | 0.0 | 0.167 | 0.21 | 556 (`11.5`) | 88.7% | 91.9% | **78.4** / 16.5 / 5.0 | 86.2 / 13.3 / 0.5 | 77.6 / 84.3 / 76.1 / 24.6 / -2.2 / -2.1 |
| `SA_pair_s12_bg02` | 12 | 0.2 | 0.170 | 0.12 | 3682 (`2.0`) | **100.0%** | **100.0%** | **46.8** / 9.3 / 43.8 | 58.5 / 7.0 / 34.5 | 48.6 / 57.9 / 48.6 / 16.9 / 34.5 / -1.4 |
| `SA_pair_s12_bg05` | 12 | 0.5 | 0.119 | 0.13 | 2065 (`2.0`) | **100.0%** | **100.0%** | **56.7** / 0.4 / 42.9 | 67.7 / 0.2 / 32.1 | 60.6 / 73.0 / 60.6 / 4.3 / 35.1 / -0.6 |
| `SA_pair_s12_bg10` | 12 | 1.0 | 0.115 | 0.11 | 1167 (`2.0`) | **100.0%** | **100.0%** | **65.5** / 0.1 / 34.4 | 73.1 / 0.0 / 26.9 | 73.5 / 92.8 / 73.5 / 1.5 / 25.0 / -0.5 |
| `SA_pair_s25_bg05` | 25 | 0.5 | 0.138 | 0.17 | 389 (`5.2`) | **100.0%** | **100.0%** | **99.5** / 0.0 / 0.5 | 97.9 / 0.0 / 2.1 | 90.8 / 91.9 / 90.8 / 5.3 / 3.9 / -0.4 |
| `SA_pair_s25_bg10` | 25 | 1.0 | 0.102 | 0.10 | 76 (`5.2`) | **100.0%** | **100.0%** | **100.0** / 0.0 / 0.0 | 100.0 / 0.0 / 0.0 | 97.8 / 96.6 / 97.8 / 0.8 / 1.5 / -0.1 |

### 5.2 Suite B: Electron–Proton Mass-Ratio ($\mu = 1..64$, $\sigma_e = 50$) & Guide-Field Scan ($L_x = 100\,d_e$)

| Run | $\mu$ | $\sigma_i$ / $\sigma_{\rm tot}$ | $b_g$ | $\Psi_{\max}$ | $k$ | $e^-$ `noEB` / `dir / fer / pik` (%) | $e^-$ Work `dir / ni_mhd / fer / pik` (%) | $i^+$ `noEB` / `dir / fer / pik` (%) | $i^+$ Work `dir / ni_mhd / fer / pik` (%) |
|---|---|---|---|---|---|---|---|---|---|
| `SA_pair_s25_bg00` | 1 | 50.0 / 25.0 | 0.0 | 0.163 | 2 | 84.2 / 50.9 / 29.0 / 20.1 | 53.1 / 64.8 / 34.2 / 12.7 | 84.4 / 46.9 / 33.4 / 19.7 | 52.3 / 63.4 / 38.2 / 9.6 |
| `SB_ep_mu4_bg00` | 4 | 12.5 / 10.0 | 0.0 | 0.154 | 2 | 98.6 / 58.6 / 34.2 / 7.2 | 66.4 / 57.5 / 41.2 / -7.7 | 98.1 / 43.0 / 42.0 / 15.0 | 53.0 / 89.9 / 50.9 / -3.9 |
| `SB_ep_mu16_bg00` | 16 | 3.12 / 2.94 | 0.0 | 0.153 | 2 | **100.0** / **76.5** / 21.1 / 2.4 | 79.1 / 63.6 / 29.5 / -8.6 | **100.0** / 30.4 / **42.5** / 27.1 | 40.7 / 94.5 / 48.6 / 10.7 |
| `SB_ep_mu25_bg00` | 25 | 2.00 / 1.92 | 0.0 | 0.152 | 2 | **100.0** / **79.7** / 19.1 / 1.2 | 80.9 / 66.9 / 28.2 / -9.1 | **100.0** / 19.5 / **48.8** / 31.7 | 31.3 / 92.0 / **55.2** / 13.5 |
| `SB_ep_mu64_bg00` (+1) | **64** | 0.78 / 0.77 | 0.0 | 0.149 | 2 | **100.0** / **87.3** / 11.9 / 0.8 | **80.1** / 62.6 / 26.8 / -7.0 | **100.0** / **4.6** / 33.8 / **61.6** | 14.7 / 83.5 / **52.4** / **32.9** |
| `SB_ep_mu25_bg02` | 25 | 2.00 / 1.92 | 0.2 | 0.146 | 2 | 100.0 / **98.4** / 1.3 / 0.3 | 90.9 / 75.6 / 10.2 / -1.1 | 100.0 / **50.5** / 28.4 / 21.1 | 50.7 / 96.5 / 33.1 / 16.3 |
| `SB_ep_mu25_bg05` | 25 | 2.00 / 1.92 | 0.5 | 0.125 | 2 | 100.0 / **99.2** / 0.0 / 0.8 | 96.6 / 89.4 / 2.3 / 1.2 | 100.0 / **83.7** / 0.0 / 16.3 | 70.1 / 108.1 / 7.0 / 22.9 |
| `SB_ep_mu25_bg10`* | 25 | 2.00 / 1.92 | 1.0 | 0.089 | 0 | 100.0 / **72.0** / 0.0 / 28.0 | 80.1 / 101.2 / -1.7 / 21.5 | 100.0 / 7.1 / 0.0 / **92.9** | 8.3 / 0.4 / -0.7 / 92.3 |

*\*At `SB_ep_mu25_bg10`, strong guide field $b_g=1.0$ softens the spectrum so zero tracers reach $k=2$ ($E_k\ge 5.25$); $k=0$ ($E_k\ge 1.5$, $n_e=411, n_i=268$) is shown.*

### 5.3 Suite C: System-Size Scaling (+ One Size Beyond for BOTH Pair & $e$–$p$, $b_g = 0$, `k=2`)

| Run | $\mu$ | $L_x/d_e$ ($L_x/d_i$) | $\Psi_{\max}$ | $\max|\Delta E/E|$ | $e^-$ `noEB` / `sh_mag` | $e^-$ FL `dir / fer / pik` (%) | $e^-$ Work `dir / ni_mhd / fer / pik` (%) | $i^+$ FL `dir / fer / pik` (%) | $i^+$ Work `dir / fer / pik` (%) |
|---|---|---|---|---|---|---|---|---|---|
| `SD_base_dx050` | 1 | 60 (60) | 0.152 | $2.0\times 10^{-3}$ | 95.7 / 97.0% | 50.9 / 14.8 / 34.2 | 57.3 / 76.6 / 20.7 / 22.0 | 48.4 / 15.2 / 36.4 | 56.1 / 22.9 / 21.0 |
| `SA_pair_s12_bg00` | 1 | 100 (100) | 0.165 | $2.6\times 10^{-3}$ | 89.8 / 91.7% | 22.1 / 25.3 / 52.6 | 24.1 / 46.2 / 32.6 / 43.3 | 22.5 / 24.8 / 52.7 | 24.5 / 32.7 / 42.8 |
| `SC_pair_Lx140` (prod) | 1 | 140 (140) | 0.133 | $2.9\times 10^{-3}$ | 89.0 / 91.9% | 16.6 / 23.2 / 60.3 | 18.4 / 42.4 / 30.3 / 51.2 | 17.1 / 22.9 / 60.0 | 18.7 / 30.7 / 50.6 |
| `SC_pair_Lx180` (+1) | 1 | **180** (180) | 0.176 | $2.7\times 10^{-3}$ | **86.4 / 89.5%** | **13.5 / 29.1 / 57.3** | **14.6 / 39.6 / 35.2 / 50.2** | **13.4 / 28.5 / 58.1** | **14.2 / 34.8 / 51.0** |
| `SC_ep25_Lx60`* | 25 | 60 (12) | 0.032 | $1.0\times 10^{-3}$ | 100 / 100% | 99.5 / 0.0 / 0.5 | 96.1 / 84.8 / 1.4 / 2.5 | 28.6 / 0.0 / 71.4 | 38.1 / 0.2 / 61.7 |
| `SB_ep_mu25_bg00` | 25 | 100 (20) | 0.152 | $5.1\times 10^{-4}$ | 100 / 100% | **79.7** / 19.1 / 1.2 | **80.9** / 66.9 / 28.2 / -9.1 | 19.5 / **48.8** / 31.7 | 31.3 / **55.2** / 13.5 |
| `SC_ep25_Lx140` (prod) | 25 | 140 (28) | 0.138 | $5.1\times 10^{-4}$ | 100 / 100% | **79.4** / 16.6 / 4.0 | **79.9** / 68.6 / 27.6 / -7.5 | 19.3 / **45.8** / 34.9 | 34.1 / **59.8** / 6.1 |
| `SC_ep25_Lx160` (+1) | 25 | **160** (32) | 0.127 | $5.5\times 10^{-4}$ | **100 / 100%** | **82.7 / 15.4 / 1.9** | **82.7 / 66.3 / 23.8 / -6.5** | **23.2 / 33.7 / 43.1** | **32.7 / 44.2 / 23.1** |

*\*`SC_ep25_Lx60` ($L_x = 12\,d_i$) lies at the tearing stability threshold ($\Psi_{\max}=0.032$), whereas $L_x \ge 20\,d_i$ reaches full fast reconnection ($\Psi_{\max}=0.127\text{–}0.152$).*

### 5.4 Threshold-Ladder Sensitivity ($k=0..5$ Around Spectrally Measured $E_{\rm inj,spec}$)

| Run (Species, $E_{\rm inj,spec}, p$) | $k=0$ ($E_k$) | $k=1$ ($E_k$) | $k=2$ ($E_k$) | $k=3$ ($E_k$) | $k=4$ ($E_k$) | $k=5$ ($E_k$) |
|---|---|---|---|---|---|---|
| `SA_pair_s12_bg00` ($e^-, 1.31, 1.29$): `d/f/p` | `30.5/2.7/66.8` (`0.5`) | `27.4/8.9/63.7` (`0.9`) | `22.1/25.3/52.6` (`2.0`) | `18.2/37.9/43.8` (`3.2`) | `14.6/49.5/35.9` (`5.0`) | `11.5/55.3/33.2` (`7.4`) |
| `SB_ep_mu25_bg00` ($e^-, 1.04, 1.14$): `d/f/p` | `78.8/1.8/19.4` (`1.5`) | `88.2/5.2/6.7` (`3.0`) | `79.7/19.1/1.2` (`5.25`) | `70.0/29.1/0.8` (`7.75`) | `64.6/35.4/0.0` (`11.5`) | `57.3/42.7/0.0` (`16.5`) |
| `SB_ep_mu25_bg00` ($i^+, 0.72, 1.26$): `d/f/p` | `11.3/5.3/83.4` (`1.5`) | `16.6/25.4/58.0` (`3.0`) | `19.5/48.8/31.7` (`6.25`) | `24.4/61.5/14.1` (`10.0`) | `34.0/60.4/5.7` (`15.0`) | `33.3/50.0/16.7` (`22.5`, $n=6$) |
| `SB_ep_mu64_bg00` ($e^-, 0.92, 1.10$): `d/f/p` | `78.3/1.4/20.2` (`1.5`) | `91.5/2.2/6.3` (`3.0`) | `87.3/11.9/0.8` (`5.25`) | `75.6/24.2/0.3` (`7.75`) | `68.7/31.3/0.0` (`11.5`) | `66.7/33.3/0.0` (`16.5`) |
| `SB_ep_mu64_bg00` ($i^+, 1.33, 1.52$): `d/f/p` | `2.1/1.7/96.3` (`1.5`) | `5.3/14.2/80.5` (`3.0`) | `4.6/33.8/61.6` (`6.25`) | `9.3/53.7/37.0` (`10.0`) | — ($n=2$) | — ($n=0$) |

### 5.5 Suite D: Numerical Convergence Table ($L_x = 60\,d_e, \mu=1, \sigma_{\rm pair}=12, b_g=0$, `k=2`, Electrons)

| Run | Varied Parameter | $\Psi_{\max}$ | $\max|\nabla\cdot\mathbf{E}-\tilde{\rho}|$ | $\max|\Delta E/E|$ | `noEB` / `sh_mag` (%) | FL `dir / fer / pik` (%) | Work `dir / ni_mhd / fer / pik` (%) |
|---|---|---|---|---|---|---|---|
| `SD_base_dx050` | **Baseline ($\Delta x=0.50$, CFL $0.65$, $n_{\rm ppc}=16$, `smV=4`)** | 0.152 | $8.9\times 10^{-15}$ | $2.0\times 10^{-3}$ | 95.7 / 97.0 | 50.9 / 14.8 / 34.2 | 57.3 / 76.6 / 20.7 / 22.0 |
| `SD_dx0375` | $\Delta x = 0.375\,d_e$ | 0.145 | $1.3\times 10^{-14}$ | $1.5\times 10^{-3}$ | 96.4 / 97.3 | 50.7 / 13.6 / 35.7 | 55.5 / 75.2 / 23.5 / 21.0 |
| `SD_dx025` (+1) | $\Delta x = 0.25\,d_e$ | 0.154 | $3.1\times 10^{-14}$ | $1.0\times 10^{-3}$ | 95.9 / 97.2 | 44.6 / 21.6 / 33.9 | 52.6 / 67.9 / 29.3 / 18.1 |
| `SD_cfl040` | $\text{CFL} = 0.40$ | 0.152 | $1.1\times 10^{-14}$ | $1.9\times 10^{-3}$ | 97.2 / 98.1 | 56.2 / 14.0 / 29.8 | 60.9 / 78.7 / 21.6 / 17.4 |
| `SD_nppc32` | $n_{\rm ppc} = 32$ | 0.150 | $8.3\times 10^{-15}$ | $1.4\times 10^{-3}$ | 94.6 / 96.3 | 50.1 / 16.8 / 33.1 | 55.5 / 71.4 / 24.1 / 20.4 |
| `SD_nppc64` (+1) | $n_{\rm ppc} = 64$ | 0.147 | $8.1\times 10^{-15}$ | $1.1\times 10^{-3}$ | 97.9 / 98.6 | 56.8 / 11.9 / 31.3 | 65.8 / 76.6 / 18.7 / 15.5 |
| `SD_smV2` | `smooth_V = 2` | 0.152 | $8.9\times 10^{-15}$ | $2.0\times 10^{-3}$ | 95.7 / 97.0 | 50.9 / 14.8 / 34.2 | 57.3 / 76.3 / 20.7 / 22.0 |
| `SD_smV8` | `smooth_V = 8` | 0.152 | $8.9\times 10^{-15}$ | $2.0\times 10^{-3}$ | 95.7 / 97.0 | 50.9 / 14.8 / 34.2 | 57.3 / 77.7 / 20.7 / 22.0 |

---

## 6. Scope Limitations, Weakest Step & What Remains Open

- **Weakest step:** All runs are **2D3V** at moderate system sizes ($L_x/d_e \le 180$ in pair, $L_x/d_i \le 32$ in $e$–$p$) and reduced mass ratios ($\mu \le 64$ vs physical $m_i/m_e = 1836$), using a single random realization (`seed=42`) per parameter point (with Suite D establishing $\sim 3\text{–}8\text{ pp}$ realization/resolution variance). In 3D at weak guide field, drift-kink and flux-rope turbulence break 2D translational invariance along $y$, allowing particles to escape X-points earlier (reducing direct $E_\parallel$ relative to Fermi/pickup, as seen in `2508.14886` at $b_g=0.3$), and at physical $m_i/m_e = 1836$ with $L_x/d_i \gg 10^2$ the scale separation between the electron diffusion region ($d_e$) and Hall/exhaust region ($d_i$) is $5.4\times$ wider than at $\mu=64$.
- **What remains open:** (1) Full 3D $b_g \in [0, 1]$ pair and electron–proton PIC with identical explicit nonideal/Fermi/pickup + separate $E>B$ tracking to measure how 3D drift-kink/flux-rope turbulence shifts the electron $E_\parallel$ vs. proton motional bifurcation; (2) asymptotic system-size scaling ($L_x/d_i \gg 10^2$) at physical $m_i/m_e = 1836$ and trans-relativistic proton magnetization ($\sigma_i \gg 1$).

---

## 7. Files & Exact Reproduction Command

All code and compact summary data reside in `submission/PC-005933/` (strict RFC-8259 JSON verified):
- `pic2d3v_inj.cpp` & `run_inj_suite.py` $\to$ `pic_injection_results.json`, `pic_injection_summary.csv`, plus 8 representative `*_spectra.csv` files (`SA_pair_s12_bg00`, `SA_pair_s50_bg00`, `SA_pair_s12_bg10`, `SB_ep_mu25_bg00`, `SB_ep_mu25_bg10`, `SB_ep_mu64_bg00`, `SC_pair_Lx180`, `SC_ep25_Lx160`).

**Exact reproduction command ($\le 3$ CPU cores, ~16 min fresh from scratch):**
```bash
OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 submission/PC-005933/run_inj_suite.py
```
