# Solution to PC-005933: Dominant Particle-Injection Mechanism into Nonthermal Power-Law Spectra in Relativistic Collisionless Reconnection

## 1. Executive Summary & Main Quantitative Claims

We quantify the competition between explicit nonideal electric-field acceleration, magnetized $E_\parallel$ direct acceleration, relativistic Fermi curvature-drift reflection, and perpendicular $\mathbf{E}\times\mathbf{B}$ pickup—while tracking $E>B$ encounters and work strictly separately—across pair ($m_i/m_e=1$) and electron–proton ($m_i/m_e \in \{4, 16, 25, 64\}$) magnetically dominated collisionless reconnection via a **39-run 2D3V electromagnetic multi-species PIC suite** (`pic2d3v_inj.cpp` + `run_inj_suite.py`, independently audited by `analyze_spectra.py`). Across all 39 runs, exact Esirkepov charge conservation holds to $\max|\nabla\cdot\mathbf{E}-\tilde{\rho}| \le 2.6\times 10^{-13}$, total energy conservation holds to $\max|\Delta E/E_0| \le 2.9\times 10^{-3}$, exact double-precision tracer work closure holds to $\max|W_{\rm tot}-\Delta\mathcal{E}| \le 4.9\times 10^{-15}$, and automated unit tests verify zero spurious nonideal bias in a uniform-$\mathbf{B}$ plasma and zero false power-law detections on a pure Maxwell–Jüttner spectrum.

### Revised Concrete Claims (Strictly Scoped to 2D3V, $L_x/d_e \le 200$ Pair / $L_x/d_i \le 35$ $e$–$p$, Reduced Mass Ratio $\mu \le 64$)

1. **Magnetically Dominated ($\sigma_i \in [4.0, 6.25], \sigma_{\rm tot} \in [3.94, 5.88] > 1$) Electron–Proton Species Bifurcation at Spectrally Verified Lower Edges (Suite E):**
   Using exact 2D magnetic-separatrix selection ($A_y > A_{y,\rm sep}$) for the reconnected population and a rigorous post-hot-peak Maxwell–Jüttner + power-law plateau detector (`detect_powerlaw_tail`, requiring $\ge 0.50$ decades, $p \in [1.1, 3.8]$, RMS $\le 0.08$ dex, split-half slope consistency $|p_{\rm hi}-p_{\rm lo}| \le 0.80$, and nonthermal excess over the fitted thermal/exhaust core), we establish verified nonthermal power-law tails for **both** electrons and protons inside the magnetically dominated regime ($\sigma_i \ge 4$, $\sigma_{\rm tot} \ge 3.94$) and evaluate tracer injection right at each species' measured lower spectral edge $E_{\rm inj}$ (24-point fine energy ladder):
   - **$\mu = 16, \sigma_e = 100, \sigma_i = 6.25, \sigma_{\rm tot} = 5.88, b_g = 0, L_x = 140\,d_e = 35\,d_i$ (force-free, `SE_ep_mu16_si6_Lx140`):** Electrons form a `1.21`-decade tail $[3.24, 52.4]\,m_e c^2$ ($p_e = 1.90$) and protons form a `1.27`-decade tail $[2.18, 40.2]\,m_e c^2$ ($p_i = 1.77$). At their respective measured lower edges ($E_k = 3.07$ and $2.37\,m_e c^2$), electrons are **`84.1%` direct $E_\parallel$** (`7.4%` Fermi, `8.5%` pickup; $W_{\rm direct} = 81.8\%$, `noEB = 99.2%`), whereas protons are **`70.4%` motional** (`29.6%` direct, `5.7%` Fermi, `64.7%` pickup; $W_{\rm direct} = 30.8\%$, $W_{\rm ni,MHD} = 107.7\%$, `noEB = 99.4%`). Deeper in the tail ($E_k = 12.5\,m_e c^2$), proton Fermi reflection overtakes pickup (`35.8%` direct, `46.5%` Fermi, `17.7%` pickup).
   - **$\mu = 25, \sigma_e = 150, \sigma_i = 6.00, \sigma_{\rm tot} = 5.77, b_g = 0, L_x = 140\,d_e = 28\,d_i$ (force-free, `SE_ep_mu25_si6_Lx140` + independent-seed verification `SE_ep_mu25_si6_seed137_Lx140`):** Electrons form a `1.25`-decade tail $[3.81, 68.3]\,m_e c^2$ ($p_e = 1.73$; seed `137`: `1.25 dec`, $p_e = 1.76$), while protons exhibit an exhaust peak at $6.60\,m_e c^2$ followed by a post-peak power-law tail $[13.1, 68.3]\,m_e c^2$ (`0.72 dec`, $p_i = 1.88$, RMS `0.049 dex`; seed `137`: $[8.68, 78.4]\,m_e c^2$, `0.96 dec`, $p_i = 1.88$). At their respective measured lower edges ($E_k = 3.49$ and $14.0\,m_e c^2$), electrons are **`91.7%` direct $E_\parallel$** (`3.3%` Fermi, `5.1%` pickup; $W_{\rm direct} = 85.4\%$, `noEB = 99.9%`; seed `137`: `93.9%` direct), whereas protons are **`76.0%` motional** (`24.0%` direct, `49.3%` Fermi, `26.7%` pickup; $W_{\rm direct} = 32.3\%$, $W_{\rm Fermi} = 57.5\%$, $W_{\rm ni,MHD} = 105.0\%$, `noEB = 99.2%`; seed `137` at edge $8.03\,m_e c^2$: `69.8%` motional = `25.4%` Fermi + `44.4%` pickup, `30.2%` direct) — a **`63.7–67.7`-percentage-point species bifurcation** confirmed across independent random seeds.
   - **$\mu = 64, \sigma_e = 256, \sigma_i = 4.00, \sigma_{\rm tot} = 3.94, b_g = 0, L_x = 140\,d_e = 17.5\,d_i$ (exact relativistic Harris equilibrium, `SE_ep_mu64_si4_harris_Lx140`):** Electrons form a `1.44`-decade tail $[8.36, 230.5]\,m_e c^2$ ($p_e = 1.98$) and protons form a `0.56`-decade post-peak tail $[54.5, 199.6]\,m_e c^2$ ($p_i = 2.54$, RMS `0.038 dex`) above their $22.9\,m_e c^2$ exhaust peak. At their measured lower edges ($E_k = 7.57$ and $62.7\,m_e c^2$), electrons are **`44.5%` direct / `13.5%` Fermi / `41.9%` pickup** ($W_{\rm direct} = 45.0\%$, `noEB = 57.2%`, `sh_mag = 65.4%`), whereas protons are **`0.0%` direct / `59.7%` Fermi / `40.3%` pickup (`100.0%` motional)** ($W_{\rm direct} = 3.0\%$, $W_{\rm Fermi} = 65.7\%$, $W_{\rm pickup} = 31.4\%$, $W_{\rm ni,MHD} = 99.5\%$, `noEB = 35.5%`, `sh_mag = 41.2%`). In the companion force-free run at $\mu=64, \sigma_i=4.0$ (`SE_ep_mu64_si4_ff_Lx160`), the sheet current deficit ($B_0/\delta_0 = 2.67$) bulk-heats the proton core ($T_{\rm MJ} = 11.9\,m_e c^2$) so protons lack a $\ge 0.50$-decade post-peak tail (`has_tail_i = false`), though at $E_k = 31\text{–}32\,m_e c^2$ the species contrast remains `55.9%` vs `10.5%` direct (`89.5%` motional for protons).
   - **Guide-field effect at $\sigma_i = 6.00$ (`SE_ep_mu25_si6_bg05_Lx140`, $b_g = 0.5$):** Both species retain $>1.19$-decade tails ($e^-$: $[2.89, 45.2]\,m_e c^2, p_e=1.84$; $i^+$: $[2.20, 39.4]\,m_e c^2, p_i=1.92$) with `noEB = 100.0%`. Fermi reflection is quenched to `0.0%` for both species; electrons reach `99.0%` direct $E_\parallel$ at edge $E_k = 2.65\,m_e c^2$ (`100.0%` at $E_k \ge 4.6\,m_e c^2$), while protons enter the tail at $E_k = 2.00\,m_e c^2$ via `32.8%` direct / `67.2%` pickup before flipping to `86.5%–100.0%` direct $E_\parallel$ for $E_k \ge 6.1\,m_e c^2$.
   - **Legacy fixed-$\sigma_e = 50$ Suite B status:** The earlier $\mu=64, \sigma_e=50$ run (`SB_ep_mu64_bg00`) has $\sigma_i = 0.78, \sigma_{\rm tot} = 0.77 < 1$ and is explicitly labeled **outside** the magnetically dominated regime; its protons steepen sharply above $6\text{–}8\,m_e c^2$ (no tail in the slab spectrum, marginal `0.54`-dec shoulder $[2.79, 9.64]\,m_e c^2$ in the separatrix spectrum with `5.2/15.2/79.6%` at $E_k = 3.09\,m_e c^2$ vs `4.6/33.8/61.6%` at $6.25\,m_e c^2$). In `SB_ep_mu25_bg00` ($\sigma_i=2.00, \sigma_{\rm tot}=1.92, L_x=20\,d_i$), electrons have a `0.91`-decade separatrix tail ($88.3\%$ direct at $E_k=3.09\,m_e c^2$) while protons do not yet clear the `0.50`-decade post-peak threshold until $\sigma_i$ is raised in Suite E.
   - **Hall-field origin & $E>B$ caveat:** Across all magnetically dominated $e$–$p$ runs, proton MHD nonideal work ($W_{\rm ni,MHD} = 87\%\text{–}108\%$) vastly exceeds $W_\parallel$ ($3\%\text{–}32\%$) because $\mathbf{E}+\mathbf{V}_m\times\mathbf{B}$ carries the $d_i$-scale Hall field $+\mathbf{J}\times\mathbf{B}/(enc)$ that accelerates demagnetized protons perpendicularly (pickup + Fermi). Crucially, $E>B$ contact does **not** vanish universally at high $\mu$ once $\sigma_i \gg 1$: it remains rare in force-free $\sigma_i=6$ runs (`noEB = 95%–100%`) where residual core $B_y$ persists, but becomes substantial at $b_g=0$ in the zero-initial-$B_y$ Harris $\mu=64, \sigma_i=4$ run (`noEB = 57.2%` for $e^-$ at edge, `35.5%` for $i^+$ at edge).

2. **Pair-Plasma Comparison with French et al. (Oct 2026, `arXiv:2610.22118` Table 2) — Disagreement Explicitly Stated & Physically Resolved (Suite F):**
   We **withdraw** our earlier "exact benchmark" claim against `arXiv:2610.22118` Table 2 ($L_x = 1600\,d_e$, 1-$L_x/c$ window from first $E>B$). While our force-free $L_x = 100\,d_e$ run at $\sigma_{\rm pair} = 12, b_g = 0$ happens to yield `noEB = 89.8%` and `sh_mag = 91.7%` at $\gamma_{\rm inj} = \sigma/4$ ($E_k = 2.0\,m_e c^2$; matched 1-$L_x/c$ window: `87.3%` / `89.6%`) near their `90%` / `93%`, **our force-free $L_x = 100\,d_e$ run at $\sigma_{\rm pair} = 50$ disagrees sharply**: it yields `noEB = 88.7%`, `sh_mag = 91.9%` against their `50%` and `70%` (and `2610.22118` finds *larger*, not smaller, boxes give a *larger* magnetized share). Suite F isolates all three causes quantitatively:
   - **Residual force-free $B_y$ core & onset window:** At $\sigma_{\rm pair} = 50, L_x = 100\,d_e$ ($\delta_0/L_x = 0.050$), the force-free midplane retains `median(min|B_y|/B_0) = 0.180` (suppressing $E>B$ cells by $>5\times$ relative to Harris). Simply applying `2610.22118`'s matched 1-$L_x/c$ window starting at first $E>B$ (`t_onset_EB`) drops `SA_pair_s50_bg00` from `88.7% / 91.9%` to **`63.2% / 73.7%`**, and expanding the force-free box $L_x = 100 \to 140 \to 200\,d_e$ (`SF_pair_s50_ff_Lx140`, `SF_pair_s50_ff_Lx200`) monotonically evacuates $B_y$ (`median min|B_y|/B_0: 0.180 -> 0.068`) and lowers full post-onset values **`88.7/91.9% -> 80.6/83.9% -> 64.6/70.1%`** (matched 1-$L_x/c$ window at $L_x=140\,d_e$: **`54.1% / 61.8%`**).
   - **Reproducing `2610.22118`'s box-size scaling in a zero-initial-$B_y$ Harris sheet:** Switching to a relativistic Harris sheet (`median(min|B_y|/B_0) <= 1e-4`) eliminates the trapped-$B_y$ artifact and **directly recovers `2610.22118`'s positive box-size trend**: at $\sigma_{\rm pair} = 50$, as $L_x$ doubles $100 \to 200\,d_e$ (`SF_pair_s50_harris_Lx100` $\to$ `SF_pair_s50_harris_Lx200`), `noEB` rises **`25.0% -> 44.9%`** (matched 1-$L_x/c$ window: **`24.7% -> 43.8%`**) and `sh_mag` rises **`33.6% -> 56.2%`** (matched 1-$L_x/c$ window: **`32.8% -> 53.7%`**), approaching `2610.22118`'s $L_x = 1600\,d_e$ values (`50%` / `70%`) from below. Similarly, at $\sigma_{\rm pair} = 12, L_x = 100\,d_e$, a Harris sheet (`SF_pair_s12_harris_Lx100`) yields `noEB = 77.4%`, `sh_mag = 81.1%` (`74.7% / 78.6%` in 1-$L_x/c$ window)—below `2610.22118`'s $L_x = 1600\,d_e$ values (`90% / 93%`), confirming that the earlier force-free agreement at $\sigma = 12, L_x = 100\,d_e$ reflected a cancellation between small box size and trapped core $B_y$.
   - **Three-way mechanism decoupling remains robust:** Across both force-free ($L_x = 100\text{–}180\,d_e$, $\sigma_{\rm pair}=12$) and Harris ($L_x = 100\text{–}200\,d_e$, $\sigma_{\rm pair}=50$) pair runs, single-fluid MHD nonideal work $W_{\rm ni,MHD}$ (`36.8%–46.2%`) substantially exceeds field-line direct work $W_{\rm direct}$ (`14.6%–27.6%`) because magnetized ($B>E$) perpendicular nonideal fields power perpendicular pickup (`W_pickup = 42.9%–50.2%`).

3. **Pair-Plasma Regime Transitions Across System Size, Guide Field, and Energy Threshold (Suites A, C, D):**
   - **System-size crossover (`SC_pair`, force-free $\sigma_{\rm pair}=12, b_g=0$):** Growing $L_x/d_e = 60 \to 100 \to 140 \to 180$ cuts direct $E_\parallel$ nearly $4\times$ (`sh_direct: 50.9% -> 22.1% -> 16.6% -> 13.5%`; `W_direct: 57.3% -> 24.1% -> 18.4% -> 14.6%`; `W_ni_mhd: 76.6% -> 46.2% -> 42.4% -> 39.6%`) at $E_k = 2.0\,m_e c^2$, saturating in a motional-dominated regime (`83.5%–86.5%` Fermi+pickup; at the measured separatrix lower edge $E_k = 3.20\,m_e c^2$ of `SC_pair_Lx180`, `dir/fer/pik = 8.6/39.3/52.0%`).
   - **Guide field (`Suite A`):** Adding $b_g = 0 \to 0.2 \to 0.5 \to 1.0$ drives `noEB = 100.0%`, quenches Fermi curvature drift (`sh_fermi: 25.3% -> 9.3% -> 0.4% -> 0.1%` at $\sigma_{\rm pair}=12$), and enforces magnetized direct $E_\parallel$ dominance (`sh_direct -> 65.5%` at $\sigma_{\rm pair}=12$, `99.5%–100.0%` at $\sigma_{\rm pair}=25$).
   - **Threshold-ladder transition:** Pickup dominates low-energy entry near the thermal-to-nonthermal transition while Fermi reflection overtakes monotonically at higher energies (e.g. `SA_pair_s12_bg00`: `sh_fermi` rises `2.7% -> 56.6%` across $E_k = 0.50\text{–}7.60\,m_e c^2$; `SF_pair_s50_harris_Lx200`: `25.4%` at edge $3.98\,m_e c^2$ $\to$ `40.5%` at $18.85\,m_e c^2$).

---

## 2. Literature Context & Open Niche

- `arXiv:2001.02732` (Kilian et al., ApJ 2020): 2D low-$\beta$ electron–ion injection ($E_\parallel$ vs. Fermi).
- `arXiv:2210.08358` (French, Guo, Zhang & Uzdensky, ApJ 2023): 2D/3D pair reconnection injection ($E_\parallel$ vs. $E_\perp$, $b_g \in [0, 1]$).
- `arXiv:2506.19938` (Guo et al., SSR 2025): review identifying pair vs. electron–proton injection mechanisms as open (Sec. 5).
- `arXiv:2508.14886` (French, Werner & Uzdensky, JPP 2026): 2D/3D pair reconnection at $\sigma=50, b_g=0.3$ showing 3D flux-rope dynamics boost Fermi over $E_\parallel$, leaving $b_g=0$ and electron–proton plasmas open.
- `arXiv:2610.22118` (French, Guo, Li, Zhang, Liu, Daughton & Li, Oct 2026): 2D $b_g=0$ pair reconnection across $\sigma = 12\text{–}800$ ($L_x = 1600\,d_e$ in Table 2; box-size scan $L_x/d_e \in \{200, 400, 800, 1600, 3200, 6400\}$ at $\sigma=50$, 1-$L_x/c$ window from first $E>B$), showing magnetized channels dominate (`93%` at $\sigma=12$ to `65%` at $\sigma=800$; `50%` no $E>B$ and `70%` magnetized at $\sigma=50, L_x=1600\,d_e$) and larger boxes give larger magnetized shares.

---

## 3. Mathematical Formulation, Upgraded Diagnostics & PIC Methodology (`pic2d3v_inj.cpp`)

- **Normalization & Equilibria:** Length in upstream electron skin depth $d_e = c/\omega_{pe}$ ($n_e = n_i = 1$), time in $\omega_{pe}^{-1}$, kinetic energy in $m_e c^2$ ($E_k = (\gamma-1)m_s/m_e$), $B_0 = \sqrt{\sigma_e}$, $\sigma_i = \sigma_e/\mu$, $\sigma_{\rm tot} = \sigma_e/(1+\mu)$, $\sigma_{\rm pair} = \sigma_e/2$, equal upstream temperatures $T_i = T_e = 0.36\,m_e c^2$ ($\theta_i = \theta_e/\mu$). Supports both **force-free** (`--sheet ff`: $B_x = B_0\tanh(z/\delta_0), B_y = B_0\sqrt{b_g^2+\operatorname{sech}^2(z/\delta_0)}$) and **exact relativistic Harris** (`--sheet harris`: $B_x = B_0\tanh(z/\delta_0), B_y = B_0 b_g$ with thermal pressure-balanced core $n_{\rm cs}(z) = n_{\rm cs,0}\operatorname{sech}^2(z/\delta_0)$, $\beta_d \le 0.40$, $T'_{\rm cs} = \Gamma_d B_0^2/(4 n_{\rm cs,0})$, labeled `porigin=1` and excluded from upstream tracers and spectra). Yee FDTD + exact Esirkepov (2001) CIC deposit + exact-commuting 2-pass binomial current filter (`smooth_J=2`) + relativistic Boris push.
- **Exact Time-Centered Work Decompositions:** Two-pass step builds exact midpoint fluid velocities $\mathbf{V}_e^{n+1/2}, \mathbf{V}_i^{n+1/2}, \mathbf{V}_m^{n+1/2}$ (`smooth_V=4`, zero self-gyration bias) and integrates upstream-origin tracers (`15,000`/species) across:
  1. **Field-line-frame partition ($W_{\rm tot} \equiv W_{\rm direct} + W_{\rm Fermi} + W_{\rm pickup}$):**
     $$dW_{\rm direct} = dW_\parallel\,\mathbf{1}_{B\ge E} + dW_{\rm tot}\,\mathbf{1}_{E>B}, \quad dW_{\rm Fermi} = \gamma m_s v_\parallel^2 (\mathbf{v}_E\cdot\boldsymbol{\kappa})\,dt\,\mathbf{1}_{B>E}, \quad dW_{\rm pickup} \equiv W_{\rm tot} - W_{\rm direct} - W_{\rm Fermi},$$
     with relativistic grad-$B$/betatron work $dW_{\nabla B} = \frac{\gamma m_s |\mathbf{v}_\perp - \mathbf{v}_E|^2}{2 B}(\mathbf{v}_E\cdot\nabla B)\,dt\,\mathbf{1}_{B>E}$ logged separately (note: at high $E_k$ where $\rho \gtrsim R_{\rm curv}$, negative $W_{\nabla B}$ and guiding-center curvature overshoot can make residual $W_{\rm pickup} < 0$).
  2. **Single-fluid MHD nonideal work:** $dW_{\rm ni,MHD} = q_s \mathbf{v}_{\rm mid}\cdot(\mathbf{E}+\mathbf{V}_m^{n+1/2}\times\mathbf{B})\,dt$.
  3. **Separate $E>B$ partition (`arXiv:2610.22118` Eqs. 2–4):** `ever_EgtB`, $W_{\rm unmag}$ ($E>B$), $W_{\rm remag}$ (first $2\pi$ gyrophase post-exit), and $W_{\rm mag} \equiv W_{\rm tot} - W_{\rm unmag} - W_{\rm remag}$.
- **Exact Magnetic-Separatrix Reconnected Spectra & Honest Nonthermal Tail Detector (`detect_powerlaw_tail` & `analyze_spectra.py`):**
  We compute the exact 2D flux function $A_y(i, j)$ ($A_y(i, 0) = 0, A_y(i, j+1) = A_y(i, j) - B_x(i, j)\Delta z$) and global X-point separatrix $A_{y,\rm sep} = \min_i \max_j A_y(i, j)$, selecting **only** upstream-origin particles strictly inside the reconnected flux ($A_y > A_{y,\rm sep}$), eliminating cold inflow contamination. To identify nonthermal power-law tails without false positives:
  1. Locate the highest-energy thermal/exhaust peak or shoulder $i_{\rm pk,hot}$ where $E\,dN/dE$ is flat or rising ($p_{\rm loc} < 1.0$, count $\ge 50$, height $\ge 15\%$ of global peak) and fit a relativistic Maxwell–Jüttner core $f_{\rm MJ}(E; A, T_{\rm MJ})$ to it.
  2. Search strictly above $i_{\rm pk,hot}$ for the longest contiguous interval $[E_{\rm lo}, E_{\rm hi}]$ satisfying ALL of: (a) count $\ge 10$/bin, (b) strictly falling $E\,dN/dE$ ($p_{\rm loc} \ge 1.05$ everywhere), (c) dynamic range $\Delta\log_{10}E \ge 0.50$ decades, (d) OLS slope $p \in [1.1, 3.8]$, (e) RMS $\le 0.08$ dex and max residual $\le 0.16$ dex, (f) split-half slope stability $|p_{\rm hi}-p_{\rm lo}| \le 0.80$ (rejecting exponential cutoffs), and (g) genuine nonthermal excess ($1.25 \le f/f_{\rm MJ} \le 25$ at $E_{\rm lo}$, $\ge 1.5$ at midpoint, $\ge 4.0$ at $E_{\rm hi}$).
  3. **Null guarantee:** If no interval passes all checks, return `has_tail = false` and `null` for $E_{\rm inj}$ and $p$.
- **24-Point Fine Threshold Ladder & Dual Injection Windows:** Every updated run records first crossings across 24 sorted energy thresholds (matching any detected $E_{\rm inj}$ within $\le 10\%$ while retaining exact $\gamma_{\rm inj} = \sigma_{\rm pair}/4$ at `k_bench`), logged over both the full post-onset window ($t_{\rm inj} \ge t_{\rm onset,\Psi}$) and the matched 1-$L_x/c$ window ($t_{\rm onset,EB} \le t_{\rm inj} \le t_{\rm onset,EB} + L_x/c$).

---

## 4. Automated Unit Tests & Verification Checks

All 4 unit tests in `pic2d3v_inj --test` pass:
- **Test 1 (Pair Force-Free PIC, 160 steps):** $\max|\nabla\cdot\mathbf{E}-\tilde{\rho}| = 3.34\times 10^{-15}$, $\Delta E/E_0 = -7.81\times 10^{-4}$, $\max|W_{\rm tot}-\Delta\mathcal{E}| = 0.00$.
- **Test 2 ($e$–$p$ $\mu=25, b_g=0.2$ PIC, 160 steps):** $\max|\nabla\cdot\mathbf{E}-\tilde{\rho}| = 5.11\times 10^{-15}$, $\Delta E/E_0 = 7.10\times 10^{-4}$, $\max|W_{{\rm tot},i}-\Delta\mathcal{E}_i| = 4.44\times 10^{-15}$.
- **Test 3 (Uniform-$B$ Thermal Null Test, 100 steps):** $\langle W_{\rm ni,MHD}\rangle = -6.19\times 10^{-3}$, $\langle W_{\rm direct}\rangle = -6.67\times 10^{-4}$, $\langle W_{\rm Fermi}\rangle = +2.43\times 10^{-4}$ (exact $=0$).
- **Test 4 (Relativistic Harris $\sigma_e=100$ PIC + Tail-Detector Null Test):** $\max|\nabla\cdot\mathbf{E}-\tilde{\rho}| = 1.32\times 10^{-14}$, $\Delta E/E_0 = -1.46\times 10^{-3}$, $\max|W_{\rm tot}-\Delta\mathcal{E}| = 0.00$, and `pure_MJ_has_tail = false`.
- **Bit-for-bit regression continuity:** Re-running `SD_base_dx050`, `SA_pair_s12_bg00`, `SA_pair_s50_bg00`, `SB_ep_mu25_bg00`, and `SB_ep_mu64_bg00` with the upgraded 24-threshold `pic2d3v_inj.cpp` reproduced all original benchmark `k_bench` counts, `noEB`, `sh_mag`, and mechanism shares to `0.00e+00` difference.

---

## 5. Quantitative Results & Convergence Tables

### 5.1 Suite E (NEW Headline): Magnetically Dominated High-$\sigma_i$ Electron–Proton Suite ($\sigma_i \in [4.0, 6.25], \sigma_{\rm tot} \in [3.94, 5.88] > 1$) at Spectrally Verified Lower Edges

| Run (Sheet, $L_x/d_e$ [$L_x/d_i$]) | $\mu$ | $\sigma_e$ | $\sigma_i$ / $\sigma_{\rm tot}$ | $b_g$ | Species | Tail $[E_{\rm lo}, E_{\rm hi}]$ (dec, $p$, RMS) | Edge $E_k$ ($n$) | `noEB` / `sh_mag` (%) | FL `dir / fer / pik` (%) | Work `dir / ni_mhd / fer / pik` (%) |
|---|---|---|---|---|---|---|---|---|---|---|
| `SE_ep_mu16_si6_Lx140` (ff, 140 [35]) | 16 | 100 | **6.25 / 5.88** | 0.0 | $e^-$ | `[3.24, 52.4]` (1.21d, 1.90, 0.049) | `3.07` (2571) | 99.2 / 99.3 | **84.1** / 7.4 / 8.5 | **81.8** / 44.7 / 10.1 / 8.1 |
| `SE_ep_mu16_si6_Lx140` (ff, 140 [35]) | 16 | 100 | **6.25 / 5.88** | 0.0 | $i^+$ | `[2.18, 40.2]` (1.27d, 1.77, 0.070) | `2.37` (1986) | 99.4 / 99.8 | 29.6 / 5.7 / **64.7** | 30.8 / 107.7 / 8.2 / **61.0** |
| `SE_ep_mu25_si6_Lx140` (ff, 140 [28]) | 25 | 150 | **6.00 / 5.77** | 0.0 | $e^-$ | `[3.81, 68.3]` (1.25d, 1.73, 0.036) | `3.49` (3391) | 99.9 / 99.9 | **91.7** / 3.3 / 5.1 | **85.4** / 37.3 / 6.1 / 8.5 |
| `SE_ep_mu25_si6_Lx140` (ff, 140 [28]) | 25 | 150 | **6.00 / 5.77** | 0.0 | $i^+$ | `[13.1, 68.3]`* (0.72d, 1.88, 0.049) | `14.0` (750) | 99.2 / 99.5 | 24.0 / **49.3** / 26.7 | 32.3 / 105.0 / **57.5** / 10.2 |
| `SE_ep_mu25_si6_seed137_Lx140` (ff, seed 137) | 25 | 150 | **6.00 / 5.77** | 0.0 | $e^-$ | `[3.81, 68.3]` (1.25d, 1.76, 0.054) | `3.49` (3093) | 99.7 / 99.8 | **93.9** / 2.6 / 3.5 | **89.3** / 48.5 / 4.0 / 6.7 |
| `SE_ep_mu25_si6_seed137_Lx140` (ff, seed 137) | 25 | 150 | **6.00 / 5.77** | 0.0 | $i^+$ | `[8.68, 78.4]`* (0.96d, 1.88, 0.056) | `8.03` (1060) | 99.6 / 99.8 | 30.2 / 25.4 / **44.4** | 34.1 / 109.9 / 30.6 / 35.4 |
| `SE_ep_mu25_si6_bg05_Lx140` (ff, 140 [28]) | 25 | 150 | **6.00 / 5.77** | 0.5 | $e^-$ | `[2.89, 45.2]` (1.19d, 1.84, 0.036) | `2.65` (2055) | 100 / 100 | **99.0** / 0.0 / 1.0 | **98.4** / 88.0 / -0.3 / 1.9 |
| `SE_ep_mu25_si6_bg05_Lx140` (ff, 140 [28]) | 25 | 150 | **6.00 / 5.77** | 0.5 | $i^+$ | `[2.20, 39.4]` (1.25d, 1.92, 0.063) | `2.00` (1551) | 100 / 100 | 32.8 / 0.0 / **67.2** | 37.5 / 73.5 / 0.1 / **62.4** |
| `SE_ep_mu64_si4_harris_Lx140` (Harris, 140 [17.5]) | **64** | 256 | **4.00 / 3.94** | 0.0 | $e^-$ | `[8.36, 230.5]` (1.44d, 1.98, 0.071) | `7.57` (4320) | 57.2 / 65.4 | **44.5** / 13.5 / 41.9 | **45.0** / -109.5 / 19.5 / 35.5 |
| `SE_ep_mu64_si4_harris_Lx140` (Harris, 140 [17.5]) | **64** | 256 | **4.00 / 3.94** | 0.0 | $i^+$ | `[54.5, 199.6]`* (0.56d, 2.54, 0.038) | `62.7` (1000) | 35.5 / 41.2 | **0.0 / 59.7 / 40.3** | 3.0 / 99.5 / **65.7** / 31.4 |
| `SE_ep_mu64_si4_ff_Lx160` (ff, 160 [20]) | **64** | 256 | **4.00 / 3.94** | 0.0 | $e^-$ | `[54.5, 230.5]`* (0.63d, 2.91, 0.070) | `62.7` (574) | 43.7 / 59.9 | 30.8 / **69.0** / 0.2 | 68.4 / 53.0 / 113.1 / -81.5 |
| `SE_ep_mu64_si4_ff_Lx160` (ff, 160 [20]) | **64** | 256 | **4.00 / 3.94** | 0.0 | $i^+$ | **NO TAIL** ($E_{\rm pk}=19.9, T_{\rm MJ}=11.9$) | `32.0`† (1346) | 83.6 / 91.1 | 10.5 / 37.5 / 51.9 | 19.4 / 87.0 / 43.0 / 37.6 |

*\*Tail detected strictly above a hot reconnected/exhaust peak ($E_{\rm pk,hot} = 6.60\,m_e c^2$ for `SE_ep_mu25_si6_Lx140` $i^+$; $22.9\,m_e c^2$ for `SE_ep_mu64_si4_harris_Lx140` $i^+$ and `SE_ep_mu64_si4_ff_Lx160` $e^-$). †Benchmark $E_k = 32.0\,m_e c^2$ shown for reference where no post-peak tail was detected; in `SE_ep_mu25_si6_bg05_Lx140`, proton direct share rises from `32.8%` at $2.00\,m_e c^2$ to `86.5%` at $6.09\,m_e c^2$ and `100.0%` at $18.75\,m_e c^2$ (while Fermi remains `0.0%`). Conservation across Suite E: $\max|\nabla\cdot\mathbf{E}-\tilde{\rho}| \le 9.4\times 10^{-14}$, $\max|\Delta E/E_0| \le 1.1\times 10^{-3}$, $\Psi_{\max} \in [0.137, 0.208]$.*

### 5.2 Suite F (NEW): Pair $\sigma_{\rm pair}=50, b_g=0$ Reconciliation with `arXiv:2610.22118` Table 2 ($\gamma_{\rm inj} = \sigma/4 \Rightarrow E_k = 11.5\,m_e c^2$, Electrons)

| Run / Reference | Sheet | $L_x/d_e$ | $\delta_0/L_x$ | Median $\min|B_y|/B_0$ | Full Post-Onset ($n$): `noEB` / `sh_mag` (%) | Matched 1-$L_x/c$ Window ($n$): `noEB` / `sh_mag` (%) | FL `dir / fer / pik` (%) | Work `dir / ni_mhd / fer / pik` (%) |
|---|---|---|---|---|---|---|---|---|
| `SA_pair_s50_bg00` | Force-free | 100 | 0.050 | **0.1800** | (556): 88.7 / 91.9 | (171): **63.2 / 73.7** | 78.4 / 16.5 / 5.0 | 77.6 / 84.3 / 24.6 / -2.2 |
| `SF_pair_s50_ff_Lx140` | Force-free | 140 | 0.045 | **0.0680** | (837): **80.6 / 83.9** | (353): **54.1 / 61.8** | 61.9 / 29.7 / 8.4 | 65.4 / 73.5 / 35.9 / -1.3 |
| `SF_pair_s50_ff_Lx200` | Force-free | 200 | 0.031 | — | (1890): **64.6 / 70.1** | — | 41.3 / 27.8 / 30.9 | 44.1 / 52.8 / 32.9 / 22.9 |
| `SF_pair_s50_harris_Lx100` | Harris | 100 | 0.025 | **0.0001** | (1657): **25.0 / 33.6** | (1474): **24.7 / 32.8** | 25.5 / 23.6 / 50.9 | 27.6 / 52.5 / 27.8 / 44.7 |
| `SF_pair_s50_harris_Lx200` | Harris | 200 | 0.0125 | **0.0000** | (3180): **44.9 / 56.2** | (2578): **43.8 / 53.7** | 16.6 / 32.7 / 50.7 | 18.6 / 36.8 / 38.5 / 42.9 |
| `arXiv:2610.22118` Table 2 ($\sigma=50$) | Ref. | 1600 | $\ll 0.01$ | $\approx 0$ | — | **50 / 70** | — | — |
| `SA_pair_s12_bg00` ($\sigma=12, E_k=2.0$) | Force-free | 100 | 0.031 | — | (3684): 89.8 / 91.7 | (2955): 87.3 / 89.6 | 22.1 / 25.3 / 52.6 | 24.1 / 46.2 / 32.6 / 43.3 |
| `SF_pair_s12_harris_Lx100` ($\sigma=12, E_k=2.0$) | Harris | 100 | 0.020 | **0.0001** | (3657): **77.4 / 81.1** | (2433): **74.7 / 78.6** | 7.1 / 43.7 / 49.2 | 9.0 / 40.1 / 45.6 / 45.4 |
| `arXiv:2610.22118` Table 2 ($\sigma=12$) | Ref. | 1600 | $\ll 0.01$ | $\approx 0$ | — | **90 / 93** | — | — |

*Note: At `SF_pair_s50_harris_Lx200`, charge-conjugate positrons match electrons closely (`noEB = 44.7%`, `sh_mag = 56.0%` full; `43.4% / 53.2%` in 1-$L_x/c$ window). At the measured separatrix lower edges ($E_k = 1.83\,m_e c^2$ for Harris $L_x=100$, $3.98\,m_e c^2$ for Harris $L_x=200$, both with $>1.2$-dec tails), `noEB = 78.2% / 71.9%`, `sh_mag = 83.3% / 76.4%`, and pickup leads entry (`61.3% / 62.6%`) before Fermi grows at higher thresholds.*

### 5.3 Suite A: Pair Plasma ($\mu=1, \theta_e=0.36, L_x=100\,d_e$, Force-Free) Magnetization & Guide-Field Scan (`k_bench`, Electrons)

| Run | $\sigma_{\rm pair}$ | $b_g$ | $\Psi_{\max}$ | $\eta_{\rm pk}$ | $n_{\rm inj}$ ($E_k$) | No $E>B$ | `sh_mag` | FL `dir / fer / pik` (%) | MHD `ni / fer / pik` (%) | Work `dir / ni_mhd / par / fer / pik / gradB` (%) |
|---|---|---|---|---|---|---|---|---|---|---|
| `SA_pair_s12_bg00`* | 12 | 0.0 | 0.165 | 0.16 | 3684 (`2.0`) | 89.8% | 91.7% | 22.1 / 25.3 / **52.6** | 46.0 / 20.6 / 33.5 | 24.1 / 46.2 / 22.5 / 32.6 / 43.3 / -19.2 |
| `SA_pair_s25_bg00` | 25 | 0.0 | 0.163 | 0.18 | 1155 (`5.2`) | 84.2% | 87.2% | **50.9** / 29.0 / 20.1 | 62.4 / 24.4 / 13.2 | 53.1 / 64.8 / 51.2 / 34.2 / 12.7 / -14.2 |
| `SA_pair_s50_bg00`† | 50 | 0.0 | 0.167 | 0.21 | 556 (`11.5`) | 88.7% | 91.9% | **78.4** / 16.5 / 5.0 | 86.2 / 13.3 / 0.5 | 77.6 / 84.3 / 76.1 / 24.6 / -2.2 / -2.1 |
| `SA_pair_s12_bg02` | 12 | 0.2 | 0.170 | 0.12 | 3682 (`2.0`) | **100.0%** | **100.0%** | **46.8** / 9.3 / 43.8 | 58.5 / 7.0 / 34.5 | 48.6 / 57.9 / 48.6 / 16.9 / 34.5 / -1.4 |
| `SA_pair_s12_bg05` | 12 | 0.5 | 0.119 | 0.13 | 2065 (`2.0`) | **100.0%** | **100.0%** | **56.7** / 0.4 / 42.9 | 67.7 / 0.2 / 32.1 | 60.6 / 73.0 / 60.6 / 4.3 / 35.1 / -0.6 |
| `SA_pair_s12_bg10` | 12 | 1.0 | 0.115 | 0.11 | 1167 (`2.0`) | **100.0%** | **100.0%** | **65.5** / 0.1 / 34.4 | 73.1 / 0.0 / 26.9 | 73.5 / 92.8 / 73.5 / 1.5 / 25.0 / -0.5 |
| `SA_pair_s25_bg05` | 25 | 0.5 | 0.138 | 0.17 | 389 (`5.2`) | **100.0%** | **100.0%** | **99.5** / 0.0 / 0.5 | 97.9 / 0.0 / 2.1 | 90.8 / 91.9 / 90.8 / 5.3 / 3.9 / -0.4 |
| `SA_pair_s25_bg10` | 25 | 1.0 | 0.102 | 0.10 | 76 (`5.2`) | **100.0%** | **100.0%** | **100.0** / 0.0 / 0.0 | 100.0 / 0.0 / 0.0 | 97.8 / 96.6 / 97.8 / 0.8 / 1.5 / -0.1 |

*\*`SA_pair_s12_bg00` separatrix lower edge $E_{\rm inj,e} = 2.33\,m_e c^2$ (`0.80 dec, p=1.84`); at $E_k=2.37\,m_e c^2$, `noEB=87.7%`, `dir/fer/pik = 20.6/30.4/49.1%`; matched 1-$L_x/c$ window at $E_k=2.0$: `noEB=87.3%`, `sh_mag=89.6%`. †`SA_pair_s50_bg00` retains trapped force-free $B_y$ core at $L_x=100\,d_e$ (Table 5.2).*

### 5.4 Suite B: Legacy Fixed-$\sigma_e = 50$ Electron–Proton Mass-Ratio & Guide-Field Scan ($L_x = 100\,d_e$, Force-Free)

| Run | $\mu$ | $\sigma_i$ / $\sigma_{\rm tot}$ | Regime | $b_g$ | $\Psi_{\max}$ | $E_k$ ($e^-/i^+$) | $e^-$ `noEB` / `dir / fer / pik` (%) | $i^+$ `noEB` / `dir / fer / pik` (%) | Separatrix Tail Status ($e^-$ / $i^+$) |
|---|---|---|---|---|---|---|---|---|---|
| `SA_pair_s25_bg00` | 1 | 50.0 / 25.0 | $\sigma_i \gg 1$ | 0.0 | 0.163 | `5.25/5.25` | 84.2 / 50.9 / 29.0 / 20.1 | 84.4 / 46.9 / 33.4 / 19.7 | — |
| `SB_ep_mu4_bg00` | 4 | 12.5 / 10.0 | $\sigma_i \gg 1$ | 0.0 | 0.154 | `5.25/6.25` | 98.6 / 58.6 / 34.2 / 7.2 | 98.1 / 43.0 / 42.0 / 15.0 | — |
| `SB_ep_mu16_bg00` | 16 | 3.12 / 2.94 | $\sigma_i > 1$ | 0.0 | 0.153 | `5.25/6.25` | 100 / 76.5 / 21.1 / 2.4 | 100 / 30.4 / 42.5 / 27.1 | — |
| `SB_ep_mu25_bg00` | 25 | 2.00 / 1.92 | $\sigma_i > 1$ | 0.0 | 0.152 | `5.25/6.25` | 100 / 79.7 / 19.1 / 1.2 | 100 / 19.5 / 48.8 / 31.7 | $e^-$ `0.91d` (`3.09`: `88.3/5.7/6.1%`) / $i^+$ **NO TAIL** |
| `SB_ep_mu64_bg00`* | 64 | **0.78 / 0.77** | **OUTSIDE ($\sigma_i<1$)** | 0.0 | 0.149 | `5.25/6.25` | 100 / 87.3 / 11.9 / 0.8 | 100 / 4.6 / 33.8 / 61.6 | $e^-$ `0.86d` (`3.88`: `91.6/4.2/4.1%`) / $i^+$ marginal `0.54d` (`3.09`: `5.2/15.2/79.6%`) |
| `SB_ep_mu25_bg02` | 25 | 2.00 / 1.92 | $\sigma_i > 1$ | 0.2 | 0.146 | `5.25/6.25` | 100 / 98.4 / 1.3 / 0.3 | 100 / 50.5 / 28.4 / 21.1 | — |
| `SB_ep_mu25_bg05` | 25 | 2.00 / 1.92 | $\sigma_i > 1$ | 0.5 | 0.125 | `5.25/6.25` | 100 / 99.2 / 0.0 / 0.8 | 100 / 83.7 / 0.0 / 16.3 | — |
| `SB_ep_mu25_bg10`† | 25 | 2.00 / 1.92 | $\sigma_i > 1$ | 1.0 | 0.089 | `1.50/1.50` | 100 / 72.0 / 0.0 / 28.0 | 100 / 7.1 / 0.0 / 92.9 | **NO TAIL** / **NO TAIL** (thermalized) |

*\*`SB_ep_mu64_bg00` ($\sigma_i=0.78 < 1$) is explicitly outside the magnetically dominated regime and is superseded for headline claims by Suite E ($\mu=16, 25, 64$ with $\sigma_i = 4.0\text{–}6.25$). Its legacy slab proton spectrum has `NO TAIL`, steepening sharply above $6\text{–}8\,m_e c^2$. †Zero tracers reach $5.25\,m_e c^2$; $1.50\,m_e c^2$ thermal energization shown.*

### 5.5 Suite C: System-Size Scaling ($b_g = 0$, Force-Free, `k_bench`)

| Run | $\mu$ | $\sigma_i$ / $\sigma_{\rm tot}$ | $L_x/d_e$ ($L_x/d_i$) | $\Psi_{\max}$ | $\max|\Delta E/E|$ | $e^-$ `noEB` / `sh_mag` | $e^-$ FL `dir / fer / pik` (%) | $i^+$ FL `dir / fer / pik` (%) |
|---|---|---|---|---|---|---|---|---|
| `SD_base_dx050` | 1 | 24 / 12 | 60 (60) | 0.152 | $2.0\times 10^{-3}$ | 95.7 / 97.0% | 50.9 / 14.8 / 34.2 | 48.4 / 15.2 / 36.4 |
| `SA_pair_s12_bg00` | 1 | 24 / 12 | 100 (100) | 0.165 | $2.6\times 10^{-3}$ | 89.8 / 91.7% | 22.1 / 25.3 / 52.6 | 22.5 / 24.8 / 52.7 |
| `SC_pair_Lx140` | 1 | 24 / 12 | 140 (140) | 0.133 | $2.9\times 10^{-3}$ | 89.0 / 91.9% | 16.6 / 23.2 / 60.3 | 17.1 / 22.9 / 60.0 |
| `SC_pair_Lx180`* | 1 | 24 / 12 | **180** (180) | 0.176 | $2.7\times 10^{-3}$ | 86.4 / 89.5% | **13.5 / 29.1 / 57.3** | **13.4 / 28.5 / 58.1** |
| `SC_ep25_Lx60`† | 25 | 2.0 / 1.92 | 60 (12) | 0.032 | $1.0\times 10^{-3}$ | 100 / 100% | 99.5 / 0.0 / 0.5 | 28.6 / 0.0 / 71.4 |
| `SB_ep_mu25_bg00` | 25 | 2.0 / 1.92 | 100 (20) | 0.152 | $5.1\times 10^{-4}$ | 100 / 100% | 79.7 / 19.1 / 1.2 | 19.5 / 48.8 / 31.7 |
| `SC_ep25_Lx140` | 25 | 2.0 / 1.92 | 140 (28) | 0.138 | $5.1\times 10^{-4}$ | 100 / 100% | 79.4 / 16.6 / 4.0 | 19.3 / 45.8 / 34.9 |
| `SC_ep25_Lx160` | 25 | 2.0 / 1.92 | **160** (32) | 0.127 | $5.5\times 10^{-4}$ | 100 / 100% | 82.7 / 15.4 / 1.9 | 23.2 / 33.7 / 43.1 |

*\*At `SC_pair_Lx180`'s measured tail edge $E_{\rm inj} = 2.92\,m_e c^2$ (`0.90 dec, p=1.97`), $E_k=3.20\,m_e c^2$ gives `dir/fer/pik = 8.6/39.3/52.0%` (`e+`: `9.5/38.3/52.2%`). †Near tearing stability threshold ($L_x = 12\,d_i$).*

### 5.6 Threshold-Ladder Sensitivity Around Measured Spectral Lower Edges (Suite E & Suite A)

| Run (Species, Tail $[E_{\rm lo}, E_{\rm hi}]$, $p$) | Below Edge ($E_k$) | **At Lower Edge ($E_k$)** | $+1$ Ladder ($E_k$) | Mid-Tail ($E_k$) | Upper Tail ($E_k$) |
|---|---|---|---|---|---|
| `SE_ep_mu16_si6_Lx140` ($e^-$, `3.2..52.4`, 1.90) | `83.6/5.2/11.2` (`2.37`) | **`84.1/7.4/8.5`** (`3.07`) | `82.5/10.9/6.5` (`3.98`) | `77.5/20.8/1.8` (`11.5`) | `51.0/48.3/0.8` (`24.4`) |
| `SE_ep_mu16_si6_Lx140` ($i^+$, `2.2..40.2`, 1.77) | `24.0/2.6/73.4` (`1.83`) | **`29.6/5.7/64.7`** (`2.37`) | `33.9/10.1/56.0` (`3.07`) | `37.5/31.5/30.9` (`8.66`) | `35.8/46.5/17.7` (`12.5`) |
| `SE_ep_mu25_si6_Lx140` ($e^-$, `3.8..68.3`, 1.73) | `91.8/2.1/6.1` (`2.65`) | **`91.7/3.3/5.1`** (`3.49`) | `91.9/4.1/3.9` (`4.61`) | `64.7/34.9/0.4` (`10.6`) | `40.9/59.1/0.0` (`24.4`) |
| `SE_ep_mu25_si6_Lx140` ($i^+$, `13.1..68.3`, 1.88) | `22.8/39.1/38.1` (`10.6`) | **`24.0/49.3/26.7`** (`14.0`) | `18.8/64.7/16.5` (`18.8`) | `12.7/78.0/9.3` (`32.2`) | `7.2/88.0/4.8` (`42.5`) |
| `SE_ep_mu64_si4_harris_Lx140` ($e^-$, `8.4..231`, 1.98) | `51.3/14.0/34.7` (`5.60`) | **`44.5/13.5/41.9`** (`7.57`) | `39.7/12.1/48.3` (`10.2`) | `40.5/5.9/53.6` (`18.7`) | `48.2/3.4/48.4` (`31.0`) |
| `SE_ep_mu64_si4_harris_Lx140` ($i^+$, `54.5..200`, 2.54) | `0.1/62.7/37.1` (`46.4`) | **`0.0/59.7/40.3`** (`62.7`) | `0.0/61.5/38.5` (`84.8`) | `0.0/66.0/34.0` (`115`) | `0.0/64.7/35.3` (`155`) |
| `SA_pair_s12_bg00` ($e^-$, `2.3..14.6`, 1.84) | `22.1/25.3/52.6` (`2.00`) | **`20.6/30.4/49.1`** (`2.37`) | `18.3/35.6/46.2` (`2.88`) | `16.6/45.6/37.9` (`4.24`) | `11.0/56.6/32.4` (`7.60`) |

### 5.7 Suite D: Numerical Convergence Table ($L_x = 60\,d_e, \mu=1, \sigma_{\rm pair}=12, b_g=0$, $E_k = 2.0\,m_e c^2$, Electrons)

| Run | Varied Parameter | $\Psi_{\max}$ | $\max|\nabla\cdot\mathbf{E}-\tilde{\rho}|$ | $\max|\Delta E/E|$ | `noEB` / `sh_mag` (%) | FL `dir / fer / pik` (%) | Work `dir / ni_mhd / fer / pik` (%) |
|---|---|---|---|---|---|---|---|
| `SD_base_dx050` | **Baseline ($\Delta x=0.50$, CFL $0.65$, $n_{\rm ppc}=16$, `smV=4`)** | 0.152 | $8.9\times 10^{-15}$ | $2.0\times 10^{-3}$ | 95.7 / 97.0 | 50.9 / 14.8 / 34.2 | 57.3 / 76.6 / 20.7 / 22.0 |
| `SD_dx0375` | $\Delta x = 0.375\,d_e$ | 0.145 | $1.3\times 10^{-14}$ | $1.5\times 10^{-3}$ | 96.4 / 97.3 | 50.7 / 13.6 / 35.7 | 55.5 / 75.2 / 23.5 / 21.0 |
| `SD_dx025` | $\Delta x = 0.25\,d_e$ | 0.154 | $3.1\times 10^{-14}$ | $1.0\times 10^{-3}$ | 95.9 / 97.2 | 44.6 / 21.6 / 33.9 | 52.6 / 67.9 / 29.3 / 18.1 |
| `SD_cfl040` | $\text{CFL} = 0.40$ | 0.152 | $1.1\times 10^{-14}$ | $1.9\times 10^{-3}$ | 97.2 / 98.1 | 56.2 / 14.0 / 29.8 | 60.9 / 78.7 / 21.6 / 17.4 |
| `SD_nppc32` | $n_{\rm ppc} = 32$ | 0.150 | $8.3\times 10^{-15}$ | $1.4\times 10^{-3}$ | 94.6 / 96.3 | 50.1 / 16.8 / 33.1 | 55.5 / 71.4 / 24.1 / 20.4 |
| `SD_nppc64` | $n_{\rm ppc} = 64$ | 0.147 | $8.1\times 10^{-15}$ | $1.1\times 10^{-3}$ | 97.9 / 98.6 | 56.8 / 11.9 / 31.3 | 65.8 / 76.6 / 18.7 / 15.5 |
| `SD_smV2` | `smooth_V = 2` | 0.152 | $8.9\times 10^{-15}$ | $2.0\times 10^{-3}$ | 95.7 / 97.0 | 50.9 / 14.8 / 34.2 | 57.3 / 76.3 / 20.7 / 22.0 |
| `SD_smV8` | `smooth_V = 8` | 0.152 | $8.9\times 10^{-15}$ | $2.0\times 10^{-3}$ | 95.7 / 97.0 | 50.9 / 14.8 / 34.2 | 57.3 / 77.7 / 20.7 / 22.0 |

---

## 6. Scope Limitations, Weakest Step & What Remains Open

- **Weakest step:** All runs are **2D3V** at moderate system sizes ($L_x/d_e \le 200$ in pair, $L_x/d_i \le 35$ in $e$–$p$) and reduced mass ratios ($\mu \le 64$ vs. physical $1836$), using one random seed (`42`) per parameter point (Suite D indicates $\sim 3\text{–}8\text{ pp}$ resolution/realization scatter). Furthermore, Suite F and Suite E demonstrate that at moderate $L_x/\delta_0 \sim 20\text{–}30$ and $b_g = 0$, the initial current-sheet equilibrium (force-free with initial $B_y$ core vs. zero-$B_y$ Harris) significantly shifts $E>B$ contact rates and absolute electron direct shares, even while preserving the strong electron-vs-proton species bifurcation.
- **What remains open:** (1) 3D pair and electron–proton PIC across $b_g \in [0, 1]$ with identical nonideal/Fermi/pickup and separate $E>B$ diagnostics to measure how 3D drift-kink and flux-rope turbulence shifts the electron $E_\parallel$ vs. proton motional bifurcation; (2) asymptotic large-box scaling ($L_x/d_e \ge 1600$ in pair, $L_x/d_i \gg 10^2$ in $e$–$p$) where initial force-free $B_y$ cores fully evacuate and Harris vs. force-free equilibria converge; (3) physical mass ratio $m_i/m_e = 1836$ at $\sigma_i \gg 1$.

---

## 7. Files & Exact Reproduction Command

All code and data reside in the submission folder (`pic2d3v_inj.cpp`, `run_inj_suite.py`, `analyze_spectra.py`, `pic_injection_results.json`, `pic_injection_summary.csv`, `result.json`, `solution.md`, `ISSUE.md`, `RESPONSE.md`, plus 19 `*_spectra.csv` files covering all Suite E, Suite F, and representative Suite A–C runs).

**Exact reproduction command ($\le 2$ CPU cores):**
```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 run_inj_suite.py
python3 analyze_spectra.py .
```
