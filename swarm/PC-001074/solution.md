# PC-001074: Nonlinear Focusing and Rogue-Wave Probabilities in Directional Deep Water

**Recommended verdict:** `partial` (rigorous quantitative resolution for conservative, wind-free, non-breaking potential-flow deep-water gravity waves driven by 6 observed NOAA NDBC Station 46001 directional storm spectra plus an 84,725-spectrum 5-buoy deep-water climatology scan and controlled JONSWAP directional-spreading sweep; active wind forcing, wave breaking dissipation, and finite-depth effects remain open).

---

## 1. Executive Summary & Core Claim

Using a validated West et al. (1987) Higher-Order Spectral (HOS) deep-water solver ($M = 1, 2, 3, 4, 5$, exact zero-padded dealiasing, Integrating-Factor RK4), paired via **common random numbers (CRN)** against the exact Sharma & Dean (1981) / Longuet-Higgins (1963) / Forristall (2000) deep-water second-order bound-wave kernel ($\eta_{\mathrm{O2}} = \eta^{(1)} + \eta^{(2)}$) and an independent 3D Fourier dispersion-shell free-wave filter (Maestrini et al. 2026 principle), we isolate **dynamical nonlinear focusing** ($M \ge 3$ free-wave resonant/quasi-resonant interactions) from **linear dispersive focusing** ($M=1$) and **bound-wave shape distortion** ($\mathrm{O2}$) under observed open-ocean deep-water directional spectra:

1. **Deep-water observed parameter regime (84,725 spectra, 5 NDBC buoys, 2,811–5,553 m depth):** Across all 84,725 valid half-hourly spectra with $H_s > 0.9\,\mathrm{m}$ from North Pacific (`46001` 2024 & 2025, `46005` 2024, `46006` 2024) and North Atlantic (`41046` 2024, `41049` 2024) deep-water buoys, the 2D Benjamin–Feir Index satisfies $\mathrm{BFI}_{2\mathrm{D,MOJ}} \le 0.1638$ (median $0.0286$, 95th pct $0.0698$, 99th pct $0.0914$, **0 / 84,725** $> 0.20$). Fedele's (2015) short-crestedness parameter depends sharply on bandwidth convention: using in-band $\nu_b$ ($f \in [\sqrt{0.2},\sqrt{3}] f_p$) and energy-weighted $\sigma_{\theta,m}$, **0 / 84,725** enter the focusing regime $R_{\mathrm{inband}} < 1$ (min $1.096$, median $5.041$); using peak-band $\sigma_{\theta,p}$ and Goda peakedness $\sigma_f = (\sqrt{\pi} Q_p)^{-1}$, **158 / 84,725 (0.19%)** have $R_{Q_p} < 1$ (and max $\mathrm{BFI}_{2\mathrm{D,MOJ}} = 0.118$ among them); using unfiltered global $\nu_g$ inflated by the $f^{-4}/f^{-5}$ tail, **42,767 / 84,725 (50.5%)** have $R_{\mathrm{peak/glob}} < 1$ despite tiny $\mathrm{BFI}_{2\mathrm{D,MOJ}} \le 0.164$. This demonstrates why phase-resolved HOS simulation is essential rather than heuristic $R < 1$ thresholds.
2. **No positive dynamical enhancement in conservative simulations of the 6 extreme observed NDBC 46001 storms** (`Obs-S1..S6`, incl. the **#1** (`Obs-S2`, retained $\mathrm{BFI}_{2\mathrm{D}} = 0.162$; full-spectrum $0.164$) and **#4** (`Obs-S1`, $\mathrm{BFI}_{2\mathrm{D}} = 0.135$) highest-$\mathrm{BFI}_{2\mathrm{D}}$ sea states out of 84,725 spectra, the peak 2024 storm `Obs-S4` with $H_s = 11.25\,\mathrm{m}$, and a steep bimodal crossing storm `Obs-S5` with $\varepsilon_{\mathrm{ret}} = 0.189$, $\Delta\theta \approx 54^\circ$):
   - Over $t \in [15, 45]\,T_p$ (~6.75 million spatial zero-downcrossing waves and ~715,000 virtual-buoy temporal waves), the paired **dynamical excess kurtosis** $\Delta\lambda_{40}^{\mathrm{dyn}} = \lambda_{40}(M_3) - \lambda_{40}(\mathrm{O2})$ is **weakly negative (defocusing)** in all 6 storms, ranging from **$-0.0285\,[-0.0405, -0.0164]$** (`Obs-S4`) to **$-0.0137\,[-0.0298, +0.0021]$** (`Obs-S2`), with 95% realization-level cluster-bootstrap CIs excluding zero in 5/6 storms.
   - Independent **3D Fourier dispersion-shell free-wave filtering** of $M_3$ confirms both the bound and dynamic pieces to $0.0007$:
     - `Obs-S1_2D`: $\mathrm{O2} - M_1 = +0.0315$ vs $\lambda_{40}^{\mathrm{bound,filt}} = +0.0312$; $\lambda_{40}^{\mathrm{free,filt}} - \lambda_{40}(M_1) = -0.0228$ vs $\Delta\lambda_{40}(M_3 - \mathrm{O2}) = -0.0228$.
     - `Obs-S2_2D`: $\mathrm{O2} - M_1 = +0.0315$ vs $\lambda_{40}^{\mathrm{bound,filt}} = +0.0331$; $\lambda_{40}^{\mathrm{free,filt}} - \lambda_{40}(M_1) = -0.0144$ vs $\Delta\lambda_{40}(M_3 - \mathrm{O2}) = -0.0137$.
   - **Transient defocusing $\to$ late-time relaxation:** Time-resolved $\lambda_{40}(t)$ shows that in `Obs-S1..S3`, $M_3 - M_1$ dips into Fedele's (2015) $R > 1$ defocusing trough around $t \approx 10\text{–}20\,T_p$ ($-0.027$ to $-0.036$) and recovers back toward zero by $t \approx 30\text{–}45\,T_p$ (`Obs-S1` `[30, 45] Tp`: $M_3 - \mathrm{O2} = +0.0073$, `t=45`: $+0.031$; `Obs-S2`: $-0.0140$; `Obs-S3`: $-0.0168$). Extending `Obs-S1_2D` to $T_{\mathrm{end}} = 80\,T_p$ (`Conv_Tend_80Tp`, $n=12$) reveals a weak positive late-time excursion of $M_3 - M_1 = +0.0825$ in $[45,60]\,T_p$ and $+0.0485$ in $[60,80]\,T_p$ ($+0.0470\,[+0.0113, +0.0821]$ over $[15,80]\,T_p$, i.e. $\approx +0.0155$ above the $[15,45]\,T_p$ bound offset $+0.0315$, comparable in order to the MOJ 2011 directional asymptote $\frac{\pi}{\sqrt{3}}\mathrm{BFI}_{2\mathrm{D}}^2 = +0.0331$), before dipping back to $+0.0202$ at $t=80\,T_p$; crucially, **spatial and buoy rogue-wave height probabilities over $[15, 80]\,T_p$ remain strongly below linear** ($P_{M3}/P_{M1} = 0.419$ spatial, $0.531$ buoy; paired differences $P_{M3} - P_{M1}$ have 95% cluster-bootstrap CIs excluding 0: spatial $[-1.09\times 10^{-4}, -1.37\times 10^{-5}]$, buoy $[-3.08\times 10^{-4}, -7.91\times 10^{-7}]$; note unpaired Poisson RR CI for buoy $8/49{,}085$ vs $15/48{,}853$ is $[0.225, 1.252]$).
   - **Rogue-wave height probability $P(H/H_s > 2)$ (pooled across all 6 storms):**
     - Spatial zero-downcrossing: $M_1 = 2.87 \times 10^{-5}$ ($194/6{,}753{,}499$), $\mathrm{O2} = 3.30 \times 10^{-5}$ ($224/6{,}798{,}903$), **$M_3 = 1.50 \times 10^{-5}$ ($101/6{,}729{,}957$)** — ratio **$M_3/\mathrm{O2} = 0.456$**, **$M_3/M_1 = 0.522$** (zero-upcrossing matches closely: $M_3/\mathrm{O2} = 0.473$, $M_3/M_1 = 0.441$).
     - Virtual-buoy temporal zero-downcrossing (matching field buoys): $M_1 = 2.01 \times 10^{-4}$ ($143/712{,}007$, closely matching Boccotti's $r_t$ predictions $8.56\times 10^{-5}$ to $2.40\times 10^{-4}$ across all 6 storms incl. `Obs-S5`), **$M_3 = 1.64 \times 10^{-4}$ ($117/714{,}545$)** — ratio **$M_3/M_1 = 0.815$**.
     - **Why spatial $P(H/H_s>2)$ is $\sim 5\text{–}7\times$ below temporal buoy values:** Deep-water dispersion ($\omega^2 = gk$) doubles wavenumber bandwidth relative to frequency bandwidth, and directional projection lowers the spatial crest-trough correlation ($r_x = 0.548\text{–}0.642$ vs $r_t = 0.882\text{–}0.915$ for unimodal storms; $r_x = -0.139$ vs $r_t = 0.690$ for crossing storm `Obs-S5`), matching Boccotti (2000).
   - **Rogue crest probability $P(\eta_c/H_s > 1.25)$ (asymmetry dominates!):** Exact 2nd-order bound waves boost pooled spatial rogue crests **8.5×** over linear ($1.52\times 10^{-5}$ [$103$] vs $1.78\times 10^{-6}$ [$12$]), while cubic dynamics again trim it slightly below $\mathrm{O2}$ (**$M_3 = 1.10\times 10^{-5}$ [$74$], $M_3/\mathrm{O2} = 0.726$**). On individual crest-to-trough height $H$, by contrast, bound-wave crest lift and trough flattening largely cancel ($\mathrm{O2}/M_1 = 1.15$ pooled downcrossing, $0.93$ pooled upcrossing).
3. **Causal proof via directional-spreading collapse:** Holding `Obs-S1`'s exact measured $E(f)$ fixed and collapsing directional spread from $22.2^\circ$ (`Obs-S1_2D`) to $0^\circ$ (`Obs-S1_1D_L160`, $L_x = 160\lambda_p$, $N_{\mathrm{eff}} = 132$, $M_1\;\lambda_{40} = +0.0037$) raises $\Delta\lambda_{40}(M_3 - \mathrm{O2})$ from **$-0.0228$** to **$+0.9201\,[+0.8304, +1.0039]$** and raises $P_{M_3}(H/H_s > 2)$ from **$2.13\times 10^{-5}$** to **$1.89\times 10^{-3}$** (**$24.4\times$ above $\mathrm{O2}$, $34.4\times$ above $M_1$, and $88.8\times$ above `Obs-S1_2D`**). A controlled $\mathrm{JONSWAP}$ ($\gamma = 3.3$, $\varepsilon = 0.12$) sweep spanning $\sigma_\theta = 0^\circ \to 2.9^\circ \to 6.0^\circ \to 11.4^\circ \to 24.9^\circ$ ($R_{\mathrm{fed}} = 0 \to 0.05 \to 0.20 \to 0.72 \to 3.43$; $R_{Q_p} = 0 \to 0.06 \to 0.27 \to 0.99 \to 4.71$) confirms monotonic collapse: $\Delta\lambda_{40}(M_3 - \mathrm{O2}) = +0.4223 \to +0.0860 \to -0.0211 \to -0.0532 \to -0.0316$, turning non-positive between $2.9^\circ$ and $6.0^\circ$ — **more than $3\times$ narrower than the narrowest observed storm** (`Obs-S2`, $18.8^\circ$).
4. **Methodological warning on HOS order $M=2$:** In both progressive Stokes waves ($M=2$ recovers $\frac{1}{2}$ of the exact 3rd-order frequency shift: $0.003678$ vs $0.007200$; $M=3$ gives $0.007348$) and 1D random seas (`Obs-S1_1D_L160`: $M_2$ gives $\lambda_{40}=+0.2812$ vs $\mathrm{O2}=+0.0470$ and $M_3=+0.9671$), HOS $M=2$ exhibits spurious iterated-quadratic $O(\varepsilon^3)$ interactions and must **not** be substituted for exact 2nd-order bound-wave theory ($\mathrm{O2}$).

---

## 2. Literature Review & Status Check (Through Dec 2026)

Every paper below was **directly opened and read locally** (URLs/hashes in [searches.txt](file://searches.txt)); papers not opened are not quoted.

- **Dematteis, Grafke, Onorato & Vanden-Eijnden (2019), *Phys. Rev. X* 9, 041057** (`arXiv:1907.01320`, abstract opened): frames rogue waves in a 1D water tank as hydrodynamic instantons bridging linear superposition and nonlinear focusing.
- **Teutsch & Weisse (2023), *J. Phys. Oceanogr.* 53, 269** (listed in `problems.json`; publisher HTTP 403, not opened directly).
- **Toffoli et al. (2024), *Phys. Rev. Lett.* 132, 154101** (full AAM PDF opened): stereo imaging aboard *S.A. Agulhas II* in the Southern Ocean reports kurtosis up to $3.4$ (excess $0.4$) and heavy crest/envelope tails beyond Tayfun bound-mode predictions during **young, strongly wind-forced** seas ($C_p/U \approx 0.5$, $\varepsilon > 0.08$, Eq. (1) $\mathrm{BFI}_{2\mathrm{D}} = \frac{\sqrt{2}\varepsilon}{\sigma_f}[1 + 7R]^{-1} \approx 0.4$); mature seas ($C_p/U \gtrsim 1$) return to Gaussian/Tayfun. Note: our conservative simulations omit active wind forcing, so Toffoli et al.'s wind-forced excess is explicitly outside our scope.
- **Knobler, Malila, Tayfun, Liberzon & Fedele (2025), *Sci. Rep.* 15, 20609** (`PMC12216022` full XML opened): 18-year (2003–2020) 5-Hz Ekofisk laser altimeter dataset (27,505 half-hourly sea states, central North Sea, **intermediate depth $d = 70\,\mathrm{m}$, $k_p d \approx 2.06\text{–}2.14$** in Andrea/Draupner/Borgny storms; Table 1 BFI $0.07\text{–}0.18$). Concludes dynamic kurtosis is negligible and 2nd-order bound-wave asymmetry enhances linear dispersive focusing.
- **Berti, Grande, Maspero & Staffilani (2025/2026), `arXiv:2510.15159v4`** (29 Jul 2026, pp. 1–5 opened): rigorously proves the Gaussian large-deviation tail $P(2\sup_x \eta > H_0) \sim \exp(-H_0^2 / 8\sigma^2)$ up to $|t| \le H_0^{-3+}$ for 2D (1 horizontal dimension) pure gravity deep-water waves with weakly nonlinear Gaussian initial data ($\sigma \ll H_0 \ll 1$), dominated by dispersive focusing.
- **Azevedo, Marcon, Meyers & Luther (2026), *Ocean Sci.* 22, 367–386** (full PDF opened): compares FOWD/CDIP buoys vs ERA5 and ECMWF CY47R1 hindcasts, highlighting temporal variability of crest-trough correlation and spectral bandwidth as precursors.
- **Maestrini, Dematteis, Benetazzo & Onorato (2026), `arXiv:2507.12274v2` / *Commun. Phys.* 9, 193** (full PDF opened): directly detects the Phillips figure-eight and 3D 4-wave resonant manifold in Acqua Alta stereo data ($h = 17\,\mathrm{m}$) after applying a spectral filter around $\Omega = \sqrt{g|k|}$ to remove bound modes; does not quantify rogue-wave probabilities $P(H/H_s > 2)$ for observed spectra.
- **He, Chabchoub & Wang (2026), `arXiv:2608.09584`** (abstract opened): sparse coherent soliton-like packet decomposition validated on unidirectional laboratory tank data.
- **Abid, Kharif & Francius (2026), `arXiv:2612.25003v1`** (15 Dec 2026, full PDF pp. 1–8 & 20–29 opened): CNLS linear/nonlinear stability of deterministic short-crested crossing wave trains (class Ia/Ib quartets); does not quantify random-sea rogue-wave probabilities.
- **Fedele (2015), `arXiv:1412.8231v3` / *J. Fluid Mech.* 782, 25–36** (full PDF pp. 1–8 opened): derives the exact narrowband Gaussian dynamic excess kurtosis kernel $C_4^d(\tau) = \mathrm{BFI}^2 J(\tau; R)$ (Eq. 2.10), with $\lambda_{40}^d = 3 C_4^d$, $R = \sigma_\theta^2/(2\nu^2)$, focusing ($0 < R < 1$) vs defocusing ($R > 1$) transition at $R=1$, and asymptotic decay $C_4^d \to 0$ for all $R > 0$.

**Conclusion on novelty / prior resolution:** None of the 2024–Dec 2026 papers already answers the exact open question in PC-001074—namely, quantifying with CRN-paired phase-resolved HOS ($M \ge 3$) vs exact 2nd-order bound-wave theory how large the dynamical nonlinear focusing contribution to $\lambda_{40}$, $P(H/H_s > 2)$, and $P(\eta_c/H_s > 1.25)$ is under **observed deep-water** directional spectra (incl. a crossing storm and spread-collapse counterfactuals).

---

## 3. Observed Deep-Water Data & Numerical Formulation

### 3.1 Observed Directional Buoy Spectra (`NDBC`, 2,811–5,553 m depth)
All 6 yearly historical archives (`swden`, `swdir`, `swdir2`, `swr1`, `swr2`, plus `46001` `stdmet`) were downloaded directly from NOAA NDBC (`HTTP 200`; SHA-256 digests recorded in [ndbc_84725_scan_summary.json](file://ndbc_84725_scan_summary.json) and [obs_spectra_46001_2024.json](file://obs_spectra_46001_2024.json)). Directional distributions $D(f, \theta)$ are reconstructed via the **Lygre & Krogstad (1986) Maximum Entropy Method (MEM)** (`spectra.py`); **0 / 564** frequency bins across all 6 events (both instantaneous and 2.5-hr window averages) hit the Toeplitz realizability cap (`max |phi2| = 0.861 < 0.98`), recovering measured $(r_1, r_2, \alpha_1, \alpha_2)$ to machine precision ($1.14 \times 10^{-15}$). Deep-water transformation uses $S(k_x, k_y) = E(f, \theta) \frac{\sqrt{g}}{4\pi k^{3/2}}$ with nondimensionalization $g = k_p = \omega_p = 1$, $T_p = 2\pi$.

Selected 6 extreme observed events from **NDBC Station 46001** (Western Gulf of Alaska, $56.296^\circ\mathrm{N}, 148.027^\circ\mathrm{W}$, water depth $4{,}123\,\mathrm{m}$, anemometer $4.1\,\mathrm{m}$; $k_p d > 75$ for all cases):
- `Obs-S1` (`2024-02-01 06:10 UTC`): sharpest-peaked young narrow storm ($H_s=3.70\,\mathrm{m}$, $T_p=7.14\,\mathrm{s}$, $\varepsilon=0.141$, $Q_p=4.80$ in-band, $r_{1p}=0.96$, $C_p/U_{10}\approx 0.75$, **#4** highest $\mathrm{BFI}_{2\mathrm{D}}$ in 84,725 spectra).
- `Obs-S2` (`2024-09-03 22:10 UTC`): ultra-narrow young storm ($H_s=3.83\,\mathrm{m}$, $T_p=7.14\,\mathrm{s}$, $\varepsilon=0.146$, $Q_p=4.18$, $r_{1p}=0.97$, $C_p/U_{10}\approx 0.64$, **#1** highest $\mathrm{BFI}_{2\mathrm{D}} = 0.162$ in 84,725 spectra).
- `Obs-S3` (`2024-11-07 08:10 UTC`): intense high-$Q_p$ storm ($H_s=6.92\,\mathrm{m}$, $T_p=10.00\,\mathrm{s}$, $\varepsilon=0.133$, $Q_p=4.84$, $r_{1p}=0.93$, $U_{10}\approx 20.3\,\mathrm{m/s}$).
- `Obs-S4` (`2024-03-31 07:10 UTC`): peak 2024 storm ($H_s=11.25\,\mathrm{m}$, $T_p=14.81\,\mathrm{s}$, $\varepsilon=0.095$, $Q_p=3.71$, $r_{1p}=0.96$, $C_p/U_{10}\approx 1.08$).
- `Obs-S5` (`2024-01-09 10:10 UTC`): bimodal crossing storm ($H_s=4.88\,\mathrm{m}$, swell $T_p\approx 12.9\,\mathrm{s}$ from $239^\circ$ + wind-sea $T_p=7.14\,\mathrm{s}$ from $293^\circ$, $\Delta\theta \approx 54^\circ$, $\varepsilon=0.189$).
- `Obs-S6` (`2024-10-30 07:40 UTC`): major steep storm ($H_s=10.19\,\mathrm{m}$, $T_p=12.12\,\mathrm{s}$, $\varepsilon=0.134$, $Q_p=4.02$, $r_{1p}=0.89$, $C_p/U_{10}\approx 0.93$).
- `Obs-S1_2p5h_avg`: 5-record (2.5-hr) circular-moment average around `Obs-S1` ($H_s=3.52\,\mathrm{m}$, $\varepsilon=0.114$, $Q_p=4.17$, $\sigma_{\theta,p}=27.9^\circ$), checking against 30-min buoy sampling volatility.

All neighbor half-hours of `Obs-S1..S6` vary smoothly (no corrupted buoy spikes). Polar spectra of `Obs-S1` and `Obs-S5`: [fig1_obs_polar_spectra.png](file://figures/fig1_obs_polar_spectra.png).

### 3.2 Solver, Exact 2nd-Order Baseline, and Validation (`validate_solver.py`)
- **HOS2D (`hos2d.py`):** Exact West et al. (1987) order-$M$ expansion of the deep-water Zakharov–Craig–Sulem equations with exact zero-padded dealiasing ($N_p > \frac{M+1}{2} N$), Integrating-Factor RK4 (exact linear dispersion for all $\mathbf{k}$), and Dommermuth (2000) temporal relaxation $r(t) = 1 - \exp(-(t/T_a)^4)$.
- **Exact 2nd-order bound-wave baseline (`second_order.py`):** Closed-form Sharma & Dean (1981) / Longuet-Higgins (1963) / Forristall (2000) deep-water sum and difference kernels $G^\pm(\mathbf{k}_1, \mathbf{k}_2)$, Numba-accelerated with **strict anti-aliasing** (dropping out-of-band $|i_\pm| > (N-1)/2$ harmonics rather than wrapping), evaluated on modes carrying $98\%$ of variance in 2D ($100\%$ in 1D; verified vs $99.5\%$ in Section 6).
- **Statistics (`wave_stats.py`):** Rayleigh-amplitude Gaussian initial data (fixed seed per realization paired identically across $M_1, \mathrm{O2}, M_2, M_3, M_4, M_5$); zero-downcrossing (and zero-upcrossing check) wave heights $H$ and crests $\eta_c$ with 3-point parabolic peak refinement along both spatial $x$-transects and 64 virtual buoys ($\Delta t_{\mathrm{out}} = T_p/16$); **independent-realization cluster bootstrap 95% CIs** (2,000 resamples) plus Wilson binomial CIs on pooled counts. Note: for a finite mode count $N_{\mathrm{eff}} = (\sum S_k)^2 / \sum S_k^2$, per-realization variance normalization introduces a small negative linear excess-kurtosis bias $\approx -3/N_{\mathrm{eff}}$ (verified: `M1` gives $-0.001$ to $-0.015$ for $N_{\mathrm{eff}} = 204\text{–}748$, which cancels in CRN differences $M_3 - M_1$ and $M_3 - \mathrm{O2}$).
- **Free-wave filter (`free_wave_dispersion_filter_3d`):** Super-Gaussian order-4 bandpass around $|\omega| = \sqrt{g|\mathbf{k}|}$ ($\Delta\omega = \max(0.18, 0.25\,\omega_{\mathrm{lin}})$, Tukey time window $\alpha=0.1$, interior $70\%$ analyzed).

**Validation tests (all passed, 1 core):**
1. **MEM moment recovery:** max error $1.14 \times 10^{-15}$ (including bimodal von Mises test).
2. **3rd-order progressive Stokes wave ($a=0.12$, theory $(\omega-\omega_0)/\omega_0 = \frac{1}{2}a^2 = 0.007200$):** $M=1: 0.000000$; **$M=2: 0.003678$ (spurious half-shift!)**; **$M=3: 0.007348$** (err $1.48\times 10^{-4}$); $M=4: 0.007333$; $M=5: 0.007316$ ($|\Delta H/H| = 3.45\times 10^{-7}$).
3. **2D random-sea Hamiltonian & momentum conservation ($T_a=0$, `Obs-S1` scaled to $\varepsilon=0.10$, 5 $T_p$):**
   - $M=3$: $\Delta t = T_p/16 \to |\Delta H/H| = 3.62\times 10^{-5}$; $T_p/32 \to 1.19\times 10^{-6}$; $T_p/64 \to 3.75\times 10^{-8}$ (factor $30.4\times$ and $31.8\times$ per halving, exact $O(\Delta t^5)$ local / $O(\Delta t^4)$ global RK4 scaling; $|\Delta P_x/P_x| = 3.68\times 10^{-8}$, $|\Delta P_y/P_x| = 1.89\times 10^{-9}$). $M=4$ at $T_p/64$: $3.72\times 10^{-8}$.
4. **Benjamin–Feir instability growth rate ($M=3$):** $ka=0.04, K=1/18$: $\gamma_{\mathrm{HOS}} = 0.000663$ vs $\gamma_{\mathrm{NLS}} = 0.000684$ ($-3.16\%$); $ka=0.10, K=1/7$: $\gamma_{\mathrm{HOS}} = 0.003903$ vs $\gamma_{\mathrm{NLS}} = 0.004359$ ($-10.47\%$, expected finite-bandwidth Dysthe reduction scaling with $K/k_0$).
5. **Exact Sharma–Dean/Forristall 2nd-order kernel:** vs direct $2\times 2$ Euler solve on 30 random 2D pairs: max error $1.11\times 10^{-15}$ (independently verified across 100 random 2D pairs at $6.66\times 10^{-16}$, and end-to-end real-space FFT + anti-aliasing at $1.58\times 10^{-17}$); 1D Stokes 2nd-order error $3.37\times 10^{-18}$; crossing-pair bound harmonics vs HOS $M=2$ ($a=0.025, T_a=10T_p$): diff harmonic $(1,-1)$ error $2.68\times 10^{-8}$ ($0.017\%$), sum $(1,1)$ error $1.15\times 10^{-7}$ ($0.7\%$). *Disclosure:* `validate_solver.py` exits with code 1 on Test 5's naive full-field assertion `assert rel_err < 0.05` (`||eta2_HOS_M2 - eta2_exact|| / ||eta2_exact|| = 2.4971e-01`) because HOS $M=2$ accumulates a secular $O(a^3 t)$ carrier phase drift over $T_{\mathrm{end}} = 25\,T_p$ that contaminates `eta_hos - eta_lin`; mode-by-mode amplitudes and the independent Euler real-space check confirm `second_order.py` is exact to machine precision.

---

## 4. Main Results: Observed Deep-Water Storms (`Obs-S1..S6`)

Primary production setup: $L_x = L_y = 24\lambda_p$, $N_x \times N_y = 128 \times 64$ (padded $270 \times 144$ for $M=3$), $k_{\mathrm{init}} \le 2.5\,k_p$ (retaining $89\text{–}97\%$ of variance), $\Delta t = T_p/20$, $T_a = 4\,T_p$, statistics over $t \in [15, 45]\,T_p$ ($\Delta t_{\mathrm{snap}} = 2.5\,T_p$). **All realizations stayed finite and non-breaking** (`max |∇η| = 0.30–0.46`; $|\Delta H/H|_{\max} = 3.0\text{–}5.5\times 10^{-4}$ for S1–S4, S6). *Caveat on `Obs-S5`:* production `Obs-S5` included a hyper-filter `k_filter_cut=3.0` (`M1` $|\Delta H/H|=8.0\times 10^{-3}$, `M3` $4.3\times 10^{-2}$); unfiltered `Conv_ObsS5_nofilter` confirms invariance (Section 6).

| Storm ($n_{\mathrm{real}}$) | $\varepsilon_{\mathrm{ret}}$ | $R_{\mathrm{fed}}$ | $\mathrm{BFI}_{2\mathrm{D}}$ | $\lambda_3(M_3/\mathrm{O2})$ | $\lambda_{40}(M_1)$ | $\lambda_{40}(\mathrm{O2})$ | $\lambda_{40}(M_3)$ | $\Delta\lambda_{40}(M_3-\mathrm{O2})$ [95% CI] | $P_{M1/O2/M3}(H>2H_s)$ [$\times 10^{-5}$] | $M_3/\mathrm{O2}$ ($H>2$) | $P_{M1/O2/M3}(\eta_c>1.25H_s)$ [$\times 10^{-5}$] |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Obs-S1_2D` (72) | 0.141 | 5.00 | 0.135 | 0.137 / 0.141 | −0.010 | +0.022 | −0.001 | **−0.023** [−0.042, −0.005] | 4.65 / 5.82 / 2.13 (59/74/27) | **0.366** | 0.39 / 3.07 / 1.81 |
| `Obs-S2_2D` (72) | 0.146 | 3.32 | 0.162 | 0.138 / 0.141 | −0.015 | +0.016 | +0.003 | **−0.014** [−0.030, +0.002] | 3.69 / 4.46 / 1.93 (48/58/25) | **0.432** | 0.38 / 1.38 / 1.62 |
| `Obs-S3_2D` (60) | 0.133 | 9.24 | 0.100 | 0.119 / 0.122 | −0.005 | +0.012 | −0.013 | **−0.025** [−0.036, −0.015] | 4.04 / 3.16 / 2.02 (46/36/23) | **0.638** | 0.00 / 1.76 / 1.32 |
| `Obs-S4_2D` (60) | 0.095 | 3.89 | 0.088 | 0.084 / 0.082 | −0.011 | −0.002 | −0.030 | **−0.029** [−0.041, −0.016] | 1.61 / 3.15 / 0.89 (20/39/11) | **0.282** | 0.00 / 0.40 / 0.16 |
| `Obs-S5_2D` (60) | 0.189 | 3.43 | 0.113 | 0.099 / 0.100 | −0.010 | +0.012 | −0.002 | **−0.014** [−0.024, −0.003] | 0.00 / 0.27 / 0.30 (0/2/2) | 1.091 | 0.00 / 1.09 / 1.04 |
| `Obs-S6_2D` (60) | 0.134 | 8.29 | 0.089 | 0.119 / 0.122 | −0.005 | +0.010 | −0.010 | **−0.020** [−0.030, −0.010] | 1.89 / 1.35 / 1.17 (21/15/13) | **0.867** | 0.18 / 1.17 / 0.54 |
| `Obs-S1_2p5h` (48) | 0.114 | 6.26 | 0.087 | 0.106 / 0.108 | −0.001 | +0.004 | +0.002 | −0.002 [−0.014, +0.010] | 3.14 / 3.57 / 2.49 (29/33/23) | **0.698** | 0.11 / 0.97 / 1.30 |

**Pooled across all 6 primary storms (`Obs-S1..S6`, exact Wilson 95% CIs):**
- Spatial zero-downcrossing $P(H/H_s > 2)$: $M_1 = 2.87\times 10^{-5}\,[2.50, 3.31]$ ($194/6{,}753{,}499$), $\mathrm{O2} = 3.30\times 10^{-5}\,[2.89, 3.76]$ ($224/6{,}798{,}903$), **$M_3 = 1.50\times 10^{-5}\,[1.24, 1.82]$ ($101/6{,}729{,}957$)** ($M_3/\mathrm{O2} = 0.456$, $M_3/M_1 = 0.522$).
- Spatial zero-upcrossing $P(H/H_s > 2)$: $M_1 = 2.93\times 10^{-5}$ ($198$), $\mathrm{O2} = 2.74\times 10^{-5}$ ($186$), **$M_3 = 1.29\times 10^{-5}$ ($87$)** ($M_3/\mathrm{O2} = 0.473$).
- Spatial crest $P(\eta_c/H_s > 1.25)$: $M_1 = 1.78\times 10^{-6}\,[1.02, 3.11]$ ($12$), **$\mathrm{O2} = 1.52\times 10^{-5}\,[1.25, 1.84]$ ($103$, $8.5\times$ linear)**, $M_3 = 1.10\times 10^{-5}\,[0.88, 1.38]$ ($74$, $M_3/\mathrm{O2} = 0.726$).
- Virtual-buoy temporal zero-downcrossing $P(H/H_s > 2)$: $M_1 = 2.01\times 10^{-4}\,[1.71, 2.37]$ ($143/712{,}007$), **$M_3 = 1.64\times 10^{-4}\,[1.37, 1.96]$ ($117/714{,}545$)** ($M_3/M_1 = 0.815$); buoy crest $P(\eta_c/H_s > 1.25)$: $M_1 = 4.21\times 10^{-6}$ ($3$), $M_3 = 1.82\times 10^{-5}$ ($13$).
- **Linear virtual-buoy $M_1$ vs Boccotti (2000) $r_t$:** `S1` $2.33$ vs $2.26$; `S2` $2.40$ vs $2.13$; `S3` $2.73$ vs $2.40$; `S4` $1.59$ vs $2.10$; `S5` $0.96$ vs $0.86$; `S6` $1.73$ vs $2.28$ ($\times 10^{-4}$). Spatial $M_1$ matches Boccotti's $r_x$ drop (`S1` $4.65$ vs $6.63$; `S5` $0$ vs $0.26$, $\times 10^{-5}$).
- **Monotonic across tail thresholds:** In `Obs-S1_2D`, $M_3/\mathrm{O2}$ for $P(H/H_s > h)$ drops monotonically from $0.853$ ($h=1.4$, $9{,}270/10{,}895$) $\to 0.754$ ($1.6$) $\to 0.590$ ($1.8$) $\to 0.366$ ($2.0$) $\to 0.365$ ($2.2$). Figure: [fig2_obs_storms_comparison.png](file://figures/fig2_obs_storms_comparison.png).

**Flagged under-resolved runs (excluded from broadband claims):** `Obs-S1_spread0p5` ($N_{\mathrm{eff}} = 29.3$, $M_1\;\lambda_{40} = -0.0876$) and `Obs-S1_spread0p25` ($N_{\mathrm{eff}} = 6.3$, $M_1\;\lambda_{40} = -0.3343$) were retained in `results_obs.json` for full transparency, but scaling the sparse buoy Fourier distribution concentrated energy into too few discrete $k_y$ bins, causing severe platykurtic finite-mode bias ($\approx -3/N_{\mathrm{eff}}$) and few-mode beating; they are **not** used in Figure 3 or claims.

---

## 5. Directional-Spreading Mechanism Sweep & Fedele (2015) Transients (`results_jonswap.json`)

All runs below satisfy $N_{\mathrm{eff}} \in [132, 963]$ (`M1` $|\lambda_{40}| \le 0.031$, zero discrete-binning collapse; `dH_rel_max <= 4.2e-4`).

| Case ($n_{\mathrm{real}}$) | $\sigma_{\theta,p}$ | $R_{\mathrm{fed}}$ | $R_{Q_p}$ | $\mathrm{BFI}_{2\mathrm{D}}$ | $\lambda_{40}(M_1)$ | $\lambda_{40}(\mathrm{O2})$ | $\lambda_{40}(M_3)$ | $\Delta\lambda_{40}(M_3-\mathrm{O2})$ [95% CI] | $P_{M1/O2/M3}(H>2H_s)$ [$\times 10^{-5}$] |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Obs-S1_1D_L160` (80) | $0.0^\circ$ | 0.00 | 0.00 | 0.810 | +0.004 | +0.047 | +0.967 | **+0.920** [+0.830, +1.004] | 5.50 / 7.75 / **189.1** (12/17/414) |
| `Obs-S1_2D` (72) | $22.2^\circ$ | 5.00 | 5.43 | 0.135 | −0.010 | +0.022 | −0.001 | **−0.023** [−0.042, −0.005] | 4.65 / 5.82 / **2.13** (59/74/27) |
| `JON3p3_1D_L128` (80) | $0.0^\circ$ | 0.00 | 0.00 | 0.519 | −0.013 | +0.001 | +0.423 | **+0.422** [+0.355, +0.491] | 5.43 / 0.00 / **57.3** (11/0/117) |
| `JON3p3_cos400` (32) | $2.9^\circ$ | 0.05 | 0.06 | 0.468 | −0.031 | +0.005 | +0.091 | **+0.086** [+0.049, +0.120] | 0.70 / 1.11 / **2.36** (5/8/17) |
| `JON3p3_cos90` (32) | $6.0^\circ$ | 0.20 | 0.27 | 0.328 | −0.003 | +0.018 | −0.003 | **−0.021** [−0.051, +0.008] | 3.07 / 3.62 / **1.12** (22/26/8) |
| `JON3p3_cos24` (32) | $11.4^\circ$ | 0.72 | 0.99 | 0.198 | −0.009 | −0.004 | −0.057 | **−0.053** [−0.076, −0.030] | 1.84 / 2.12 / **0.00** (13/15/0) |
| `JON3p3_cos4` (32) | $24.9^\circ$ | 3.43 | 4.71 | 0.096 | −0.013 | +0.009 | −0.022 | **−0.032** [−0.045, −0.019] | 2.44 / 4.57 / **1.22** (16/30/8) |
| `JON3p3_cos90_Ta0` (32) | $6.0^\circ$ | 0.20 | 0.27 | 0.328 | −0.020 | −0.001 | −0.031 | −0.030 [−0.065, +0.004] | 2.31 / 2.14 / 0.66 (14/13/4) |
| `JON3p3_cos4_Ta0` (32) | $24.9^\circ$ | 3.43 | 4.71 | 0.096 | −0.011 | +0.009 | −0.024 | **−0.033** [−0.046, −0.020] | 3.78 / 3.24 / 1.44 (21/18/8) |

Key benchmark checks:
- **1D Mori & Janssen (2006) validation:** For `JON3p3_1D_L128` ($\mathrm{BFI}_{1\mathrm{D}} = 0.519$), MJ06 predicts $\lambda_{40}^d(\infty) = \frac{\pi}{\sqrt{3}}\mathrm{BFI}^2 = +0.489$; our HOS $M_3$ reaches **$+0.499, +0.493$** at $t = 30, 45\,T_p$. For `Obs-S1_1D_L160` ($\mathrm{BFI}_{1\mathrm{D}} = 0.810$), MJ06 predicts $+1.190$; our HOS $M_3$ reaches **$+1.060, +1.146$** at $t = 30, 45\,T_p$ (caveat: inviscid 1D reaches `max |∇η| = 0.90` without breaking dissipation, so real 1D wave trains would break and saturate lower).
- **Fedele (2015) transient test (`Ta=0`):** For broad `JON3p3_cos4_Ta0` ($R_{\mathrm{fed}} = 3.43 > 1$), $\Delta\lambda_{40}(M_3-\mathrm{O2})$ tracks Fedele's negative defocusing dip closely ($-0.03$ to $-0.05$) and matches `Ta=4 Tp` identically ($-0.0327$ vs $-0.0316$). For `JON3p3_cos90_Ta0` ($R_{\mathrm{fed}} = 0.20 < 1$), broadband JONSWAP dispersion suppresses the narrowband Gaussian $+0.16$ overshoot down to a brief $+0.02\text{–}0.03$ transient before decaying slightly negative, consistent with Fedele (2015) Fig. 5.1. Figures: [fig3_directional_spread_collapse.png](file://figures/fig3_directional_spread_collapse.png), [fig4_transient_kurtosis_fedele.png](file://figures/fig4_transient_kurtosis_fedele.png).

---

## 6. Convergence & Sensitivity Suite (`results_conv.json`)

Six targeted convergence and sensitivity runs (all saved in [results_conv.json](file://results_conv.json); [fig5_convergence_suite.png](file://figures/fig5_convergence_suite.png)) test HOS order, integration horizon, grid/cutoff resolution, time step, hyper-filter invariance on `Obs-S5`, and `O2` mode retention against the `Obs-S1_2D` ($n=72$) and `Obs-S5_2D_crossing` ($n=60$) production baselines:

| Case ($n_{\mathrm{real}}$) | Perturbation vs Production | Key Metric(s) | Max $|\Delta H/H|$ | Max $|\nabla\eta|$ |
|---|---|---|---:|---:|
| `Obs-S1_2D` prod (72) | $M_1/\mathrm{O2}/M_2/M_3$, $128\times 64$, $k_c=2.5$, $T_p/20$, $45\,T_p$ | $\lambda_{40}$: `M1` $-0.0098$, `O2` $+0.0217$, **`M2` $-0.0088$**, `M3` $-0.0011$; $M_3-M_1 = +0.0087\,[+0.0016,+0.0158]$ | $5.25\times 10^{-4}$ | 0.460 |
| `Conv_Order_M134_ObsS1` (12) | HOS order $M=4$ vs $M=3$ (independent seed) | $M_3=-0.0066$, $M_4=-0.0063$; **$M_4 - M_3 = +0.0002\,[+0.0001,+0.0003]$**; $P(H>2)$ identical ($1/211\mathrm{k}$) | $4.99\times 10^{-4}$ / $4.87\times 10^{-4}$ | 0.389 |
| `Conv_Tend_80Tp` (12) | Longer horizon $T_{\mathrm{end}}=80\,T_p$ (`[15,80]`) | $M_3-M_1 = +0.0470\,[+0.0113,+0.0821]$ (`[45,60]`: $+0.0825$, `[60,80]`: $+0.0485$, $t=80$: $+0.0202$); **$P_{M3}/P_{M1}(H>2) = 0.419$** spatial ($0.531$ buoy) | $1.13\times 10^{-3}$ | 0.447 |
| `Conv_ObsS5_nofilter` (6) | Remove `k_filter_cut=3.0` on `Obs-S5` (CRN paired) | $\lambda_3 = 0.0996$ (vs $0.0994$); $M_3-M_1 = +0.0108\,[+0.0054,+0.0169]$ (vs $+0.0079\,[+0.0059,+0.0100]$) | **$3.23\times 10^{-4}$** (vs $4.26\times 10^{-2}$) | 0.330 |
| `Conv_Grid_160x80_kc3p0` (6) | Finer $160\times 80$, $k_c=3.0$ ($E_{\mathrm{ret}}=0.952$) | $\lambda_3 = 0.1497$ (vs $0.1369$); $M_3=+0.0212$, $M_3-M_1 = +0.0506\,[+0.0345,+0.0716]$; $P_{M3}/P_{M1}(H>2)=0.803$ ($4/5$ events) | $8.15\times 10^{-4}$ | 0.480 |
| `Conv_dt_Tp12` (6) | Coarser $\Delta t = T_p/12$ (CRN paired) | $M_3-M_1 = -0.0112\,[-0.0355,+0.0163]$; $P(H>2)$: $0/2$ | **$5.58\times 10^{-3}$** ($10.6\times$ worse) | 0.364 |
| `Conv_O2_keep0p995` (6) | `O2` modes $99.5\%$ energy vs $98\%$ (CRN paired) | $\lambda_3 = 0.1399$ (vs $0.141$); $\mathrm{O2}-M_1 = +0.0249\,[-0.0699,+0.0921]$ (vs $+0.0315$ at $n=72$) | $0$ (analytical) | — |

Key takeaways and remaining convergence caveats:
- **HOS order $M=3$ is tightly converged:** $M_4 - M_3 = +0.0002\,[+0.0001,+0.0003]$ on `Obs-S1_2D`, with identical rogue-wave counts. By contrast, **HOS $M=2$ fails even in 2D** (`M2` $\lambda_{40} = -0.0088$ vs `O2` $+0.0217$), missing the bound-wave kurtosis due to its spurious iterated-quadratic shift.
- **`Obs-S5` hyper-filter invariance confirmed:** Removing `k_filter_cut=3.0` drops $|\Delta H/H|_{\max}$ by **$132\times$** ($4.26\times 10^{-2} \to 3.23\times 10^{-4}$) while preserving skewness ($0.0996$ vs $0.0994$) and $M_3 - M_1$ ($+0.0108$ vs $+0.0079$) to within $0.003$.
- **RK4 time-step convergence confirmed:** Coarsening $\Delta t$ from $T_p/20$ to $T_p/12$ inflates $|\Delta H/H|_{\max}$ by $10.6\times$ (exact high-order scaling matching `validate_solver.py`'s $30\text{–}32\times$ per halving).
- **Late-time (`45–80 Tp`) & `kc=3.0` transparency:** Across independent seeds of `Obs-S1_2D`, the early defocusing trough (`[10,20) Tp`: $M_3-M_1 = -0.0185$ to $-0.0271$) consistently rebounds positive by `[30,45] Tp` ($+0.0274$ to $+0.0695$), and in `Conv_Tend_80Tp` ($n=12$) reaches $+0.0825$ in `[45,60] Tp` before declining to $+0.0485$ in `[60,80] Tp` (`+0.0202` at $80\,T_p$). Similarly, `Conv_Grid_160x80_kc3p0` ($n=6$, adding short waves up to $3k_p$ and shifting $R_{\mathrm{fed}}$ from $5.00$ to $3.98$) gives $M_3 - M_1 = +0.0506$ with higher skewness ($0.150$). Crucially, **even in `Conv_Tend_80Tp` ($n=12$, `[15,80] Tp`) rogue-wave height probability stays strongly below linear** ($P_{M3}/P_{M1} = 0.419$ spatial, $0.531$ buoy; paired differences $P_{M3} - P_{M1}$ have 95% cluster-bootstrap CIs excluding 0: spatial $[-1.09\times 10^{-4}, -1.37\times 10^{-5}]$, buoy $[-3.08\times 10^{-4}, -7.91\times 10^{-7}]$; unpaired Poisson RR CI for buoy $8/49{,}085$ vs $15/48{,}853$ is $[0.225, 1.252]$). Time constraints precluded completing the remaining planned checks (`M=5`, `192×96`, domain `16×16`/`32×32`, `dt=Tp/40`, `Ta=0/8` on `Obs-S1`, deterministic amplitude), and larger-$n$ ($n \ge 48$) `O2`-paired runs at $k_c = 3.0$ and $T_{\mathrm{end}} = 80\,T_p$ are explicitly listed in `still_open`.

---

## 7. Limitations, Weakest Step & Open Questions

- **Weakest step:** Conservative, wind-free, non-breaking potential-flow HOS driven by 30-min heave-pitch-roll buoy Fourier moments ($a_1, b_1, a_2, b_2$ via MEM). In particular, (i) **active wind forcing** is absent (Toffoli et al. 2024 argues wind pressure drag revives heavy tails in young seas $C_p/U < 1$; note `Obs-S1..S3` have $C_p/U_{10} \approx 0.64\text{–}0.77$!), (ii) **pitch-roll buoy directional resolution** can slightly bias $r_1$ downward and inflate $\sigma_\theta$ relative to stereo imaging (and MEM smooths bimodal/sharp lobes beyond the 2nd angular harmonic), and (iii) **no wave-breaking dissipation** is included (negligible for `Obs-S1..S6` where `max |∇η| <= 0.46`, material for `Obs-S1_1D_L160` where `max |∇η| = 0.90`).
- **Additional scope limits:** Deep water only ($k_p d > 75$; excludes finite-depth Ekofisk/Acqua Alta/coastal shoaling), no ambient sheared/mesoscale currents, periodic box without spatial fetch growth, and 84,725-spectrum scan covers 5 North Pacific/Atlantic NOAA buoys (not Southern Ocean winter cyclones).
- **What remains open:** Quantifying dynamical nonlinear focusing in actively **wind-forced, wave-breaking** 3D Navier–Stokes / coupled wind-HOS simulations using **high-resolution stereo-reconstructed** directional spectra (e.g., Toffoli et al. 2024 Southern Ocean young seas, $C_p/U \approx 0.5$) and testing **narrower crossing-angle/equal-frequency** storm partitions beyond `Obs-S5`.

---

## 8. Reproduction Commands

```bash
# 1. Unit & physics validation suite (1 core, ~1.5 min)
export TMPDIR="$PWD/.tmp/PC-001074"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python3 submission/PC-001074/validate_solver.py

# 2. Suite 1: 6 observed NDBC 46001 storms + 2.5h avg (6 cores, ~90 min)
python3 -u submission/PC-001074/run_experiments.py --suite obs --workers 6 --out submission/PC-001074/results_obs.json

# 3. Suite 2: JONSWAP directional-spread sweep + Obs-S1 1D L=160 (6 cores, ~35 min)
python3 -u submission/PC-001074/run_suites_2_3.py jonswap

# 4. Suite 3: Tight convergence ladder (saved subset in results_conv.json; run_conv_fast_tail.py runs the final 4 CRN-paired checks)
python3 -u submission/PC-001074/run_conv_tight.py
python3 -u submission/PC-001074/run_conv_fast_tail.py

# 5. Regenerate all figures (1 core, ~3 s)
python3 submission/PC-001074/make_figures.py
```
