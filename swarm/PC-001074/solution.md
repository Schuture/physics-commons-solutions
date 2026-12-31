# PC-001074: Nonlinear Focusing and Rogue-Wave Probabilities in Directional Deep Water

**Recommended verdict:** `partial` (high-resolution HOS $M=3$ vs exact second-order bound-wave comparison on observed NDBC 46001 storm `Obs-S1` through $320\times 160$, $k_c=3.0$ and $100\,T_p$, with 3D dispersion-shell separation of third-order off-shell bound harmonics from small, non-stationary on-shell kurtosis, paired matched-initial-condition grid/cutoff checks, an exploratory $256\times 128$ check on `Obs-S2`, an 84,725-spectrum 5-buoy deep-water climatology scan, and a 1D spread-collapse benchmark; exact 2D broadband third-order canonical bound-wave separation, wave-breaking dissipation, steady-state dynamical kurtosis, tight $H/H_s > 2$ and $\eta_c/H_s > 1.25$ tail ratios across all six storms, active wind forcing, and finite-depth/current effects remain open).

> **Revision history:**
> - **Round 1:** We identified that the original $128\times 64$, $k_c=2.5$ production grid ($k_{x,\max}=2.67\,k_p$, $k_{y,\max}=1.33\,k_p$) clipped initial high-$k_y$ energy and truncated $2\mathbf{k}$ bound harmonics, artificially suppressing $M_3$ kurtosis and spatial wave heights. We **withdrew** the original pooled $0.456$ ($M_3/\mathrm{O2}$) and $0.522$ ($M_3/M_1$) spatial $P(H/H_s>2)$ suppression ratios, the negative $M_3-\mathrm{O2}$ excess kurtosis across `Obs-S1..S6`, and the original title's claim of no added rogue-wave height probability across six storms, and fixed a linear-dispersion bug (`om_all = |k|` $\to$ $\sqrt{g|\mathbf{k}|}$) in the `O2` time-stepping driver.
> - **Round 2 (current):** We drop the attribution of raw $M_3 - \mathrm{O2}$ excess kurtosis to pure dynamical focusing (relabeling $M_3 - \mathrm{O2}$ strictly as the **beyond-second-order excess** because HOS $M=3$ includes third-order bound harmonics absent from $\mathrm{O2}$), add matched-initial-condition (matched-IC) cross-grid (`192×96`, `256×128`, `320×160`) and cutoff (`kc=3.5`) runs together with $100\,T_p$ long-horizon evolutions and 3D spatio-temporal dispersion-shell filtering ([results_round2_revision.json](file://results_round2_revision.json)), update `README.md`, and explicitly report steady-state dynamical kurtosis, rogue-crest ratios ($\eta_c/H_s > 1.25$), and extreme rogue-height ratios ($H/H_s > 2$) as **not yet determined** without wave-breaking dissipation and larger ensembles.

---

## 1. Executive Summary & Core Claim

Using a validated West et al. (1987) Higher-Order Spectral (HOS) deep-water solver ($M = 1, 2, 3, 4, 5$, exact zero-padded dealiasing, Integrating-Factor RK4), paired via **true common random numbers (CRN)** ($\omega = \sqrt{g|\mathbf{k}|}$) against the exact Sharma & Dean (1981) / Longuet-Higgins (1963) / Forristall (2000) deep-water second-order bound-wave kernel ($\eta_{\mathrm{O2}} = \eta^{(1)} + \eta^{(2)}$), we separate off-shell third-order bound harmonics from on-shell kurtosis in observed deep-water storm `Obs-S1` and establish strict grid-resolution and time-horizon requirements:

1. **Resolution ladder on `Obs-S1` ($15\text{–}45\,T_p$, true-CRN $M_1$, $\mathrm{O2}$, $M_3$; [results_conv_revised.json](file://results_conv_revised.json)):** Repeating `Obs-S1` across five grid resolutions ($L_x=L_y=24\lambda_p$, $\Delta t = T_p/20$, $T_a = 4\,T_p$) reveals severe under-resolution bias on both $128\times 64$ ($k_c=2.5$) and $160\times 80$ ($k_c=3.0$):
   - **Second-order bound kurtosis $\Delta\lambda_{40}(\mathrm{O2}-M_1)$:** stabilizes tightly at **$+0.0320$ to $+0.0363$** (`160×80` to `320×160`; native `256×128` matches unclipped $2\times$-padded `512×256` to $2\times 10^{-5}$).
   - **Beyond-second-order excess kurtosis $\Delta\lambda_{40}(M_3-\mathrm{O2})$:** flips sign from $-0.0255\,[-0.0423,-0.0087]$ (`128×64`, $n=12$) and $-0.0041\,[-0.0205,+0.0099]$ (`160×80`, $n=20$) to weakly positive values on finer grids: $+0.0224\,[+0.0085,+0.0353]$ (`192×96`, $n=20$), $+0.0208\,[+0.0064,+0.0362]$ (`256×128`, $n=14$), and $+0.0049\,[-0.0266,+0.0328]$ (`320×160`, $n=4$), with `256×128, kc=3.5` ($n=6$) at $+0.0094\,[-0.0045,+0.0237]$.
   - **Spatial moderate-tail height ratios recover near unity:** For $H/H_s > 1.4$ and $1.6$, $M_3/M_1$ rises from $0.847 / 0.718$ (`128×64`) and $0.907 / 0.739$ (`160×80`) to **$1.018\,[0.968,1.076]$ / $1.023\,[0.888,1.199]$** (`256×128`, $n=14$, 530k waves; $M_3/\mathrm{O2} = 1.021\,[0.972,1.078]$ / $0.999\,[0.870,1.163]$) and **$0.980$ / $0.978$** (`320×160`, $n=4$, 189k waves; $M_3/\mathrm{O2} = 0.979$ / $0.988$). At $H/H_s > 2$ (`256×128`, $n=14$), $M_3/\mathrm{O2} = 0.935\,[0.201, 3.271]$ ($13$ vs $14$) and $M_3/M_1 = 0.872\,[0.144, 2.416]$ ($13$ vs $15$) — wide CIs spanning unity.
2. **Third-order bound-wave separation via 3D dispersion-shell filtering (Round 2; Section 4.2; [results_round2_revision.json](file://results_round2_revision.json), [fig7_round2_bound_and_longtime.png](file://figures/fig7_round2_bound_and_longtime.png)):** Because HOS $M=3$ includes third-order bound harmonics absent from $\mathrm{O2}$—which in the narrowband limit of Fedele (2015, `arXiv:1412.8231`, Eq. 1.3; Janssen 2009) raise bound excess kurtosis from $12\mu^2$ to $18\mu^2$ ($C_4^b = 6\mu^2$, an extra $+6\mu^2 \approx +0.031$ at `Obs-S1`'s $\mu=0.072$ before directional reduction, splitting into $+9\mu^2 \approx +0.047$ from off-shell $3\mathbf{k}$ superharmonics minus $3\mu^2 \approx 0.016$ from on-shell $O(\varepsilon^3)$ canonical amplitude renormalization)—raw $M_3 - \mathrm{O2}$ is **not** pure dynamical focusing. Applying an identical 3D spatio-temporal dispersion-shell filter (`free_wave_dispersion_filter_3d`, Maestrini et al. 2026 principle; verified on `O2` control: skewness $+0.1504 \to +0.0001$, $\mathrm{O2}_{\mathrm{filt}}-M_{1,\mathrm{filt}} = -1.2\times 10^{-6}$, filter-width invariant across `0.20–0.30`) to matched-IC `Obs-S1` runs over $15\text{–}45\,T_p$ shows:
   - **Off-shell bound harmonics beyond $\mathrm{O2}$** (`+0.0313 [+0.0257,+0.0377]` at `192×96` $n=8$; **`+0.0469 [+0.0347,+0.0604]`** at `256×128` $n=6$; **`+0.0549 [+0.0389,+0.0718]`** at `320×160` $n=6$) exceed the entire positive raw $M_3 - \mathrm{O2}$ (`+0.0199`, `+0.0383`, `+0.0433`).
   - **On-shell excess kurtosis ($M_{3,\mathrm{filt}} - M_{1,\mathrm{filt}}$)** over $15\text{–}45\,T_p$ is **small and statistically indistinguishable from zero**: **$-0.0089\,[-0.0465,+0.0259]$** (`192×96`), **$-0.0099\,[-0.0588,+0.0337]$** (`256×128`), and **$-0.0131\,[-0.0618,+0.0295]$** (`320×160`). (Note: on-shell filtering leaves the negative on-shell $O(\varepsilon^3)$ canonical renormalization—narrowband $-3\mu^2 \approx -0.016$, smaller under directional reduction—unsubtracted, so exact 2D broadband third-order canonical separation remains open.)
   - **Rogue crests ($\eta_c/H_s > 1.25$) are overwhelmingly off-shell bound-harmonic steepening:** Removing off-shell harmonics collapses `M3` rogue-crest counts by **96–100%** (`29 → 1` at `192×96`, `72 → 3` at `256×128`, `138 → 1` at `320×160` over `15–45 Tp`, and `104 → 0` over `45–75 Tp`, vs `0` for `M1_filt`).
3. **Matched-IC cross-grid stability, cutoff stability, and $100\,T_p$ non-stationarity (Round 2; Section 4.2):** Running **identical initial wave fields** across `192×96` ($n=8$, $100\,T_p$), `256×128` ($n=6$, $100\,T_p$), `320×160` ($n=6$, $45\,T_p$), and paired `256×128, kc=3.5` ($n=6$, $45\,T_p$) resolves the Round-1 unmatched-seed discrepancies and reveals non-stationary long-time evolution:
   - **Cutoff stability (`kc=3.5 − kc=3.0` on `256×128`, $n=6$ paired, $15\text{–}45\,T_p$):** $\Delta(M_3-\mathrm{O2}) = -0.0003\,[-0.0023,+0.0019]$, proving Round 1's lower $k_c=3.5$ estimate was sampling variance.
   - **Cross-grid convergence (`15–45 Tp`, $n=6$ paired):** The paired grid step shrinks $3\times$ from `256×128 − 192×96` ($+0.0153\,[+0.0122,+0.0192]$) to `320×160 − 256×128` (**$+0.0051\,[+0.0039,+0.0064]$**, identical IC). That small residual resides entirely in off-shell high-$k$ bound harmonics (while on-shell kurtosis shifts by $<0.004$).
   - **Non-stationary $0\text{–}100\,T_p$ excursion & inviscid breaking limit:** On `256×128` ($n=6$), raw $M_3 - \mathrm{O2}$ rises from $+0.0065$ (`15–25 Tp`) to a transient peak of **$+0.1202\,[+0.0576,+0.1823]$** in `45–75 Tp` (on-shell $+0.0628\,[+0.0078,+0.1107]$) before easing to **$+0.0348\,[-0.0319,+0.1110]$** in `85–100 Tp` (`70–100 Tp` on-shell $+0.0161\,[-0.0343,+0.0764]$); `192×96` ($n=8$) tracks the identical curve ($+0.0988 \to +0.0320$). Across `45–100 Tp`, moderate-tail height ratios stay close to unity (`H>1.4 / 1.6`: `1.015 / 0.986` on `192×96`, `1.071 / 1.186` on `256×128`). Meanwhile, unfiltered `M3` crest rates ($\eta_c/H_s > 1.25$) still increase from `256×128` to `320×160` (`38/226k` vs `75/284k`) as rare inviscid local slopes reach $|\nabla\eta|_{\max} = 0.76\text{–}1.01$ (past wave-breaking thresholds). Accordingly, **steady-state dynamical kurtosis, rogue-crest ratios ($\eta_c/H_s > 1.25$), and extreme rogue-height ratios ($H/H_s > 2$) are reported as not yet determined** without wave-breaking dissipation and larger ensembles.
4. **Exploratory `Obs-S2` check with 3D bound separation, 84,725-spectrum climatology, and 1D benchmark:** Across 84,725 deep-water NDBC spectra (5 buoys, 2,811–5,553 m), $\mathrm{BFI}_{2\mathrm{D,MOJ}} \le 0.1638$ (**0 / 84,725** $> 0.20$). Collapsing `Obs-S1` to 1D (`Obs-S1_1D_L160`, $n=80$) gives $M_3-\mathrm{O2} = +0.9201\,[+0.8304,+1.0039]$ ($24.4\times\,\mathrm{O2}$ at $H/H_s > 2$)—still an order of magnitude above all 2D `Obs-S1` values. On the narrowest storm `Obs-S2` (#1 $\mathrm{BFI}_{2\mathrm{D}}$, `256×128, kc=3.0`, $n=4$, `15–45 Tp`), raw $M_3-\mathrm{O2} = +0.0600\,[+0.0218,+0.1047]$ and $M_3/\mathrm{O2}(H>2) = 1.835$ ($31$ vs $17$, $|\nabla\eta|_{\max} = 0.63$), **yet 3D dispersion-shell filtering ([results_harmonic_bands.json](file://results_harmonic_bands.json)) shows the exact same bound-wave dominance:** off-shell super-harmonics beyond `O2` (`+0.0572 [+0.0515,+0.0623]`, with sub-harmonic difference waves contributing only `+0.0002`) account for ~95% of raw $M_3-\mathrm{O2}$, leaving on-shell excess indistinguishable from zero (`-0.0013 [-0.0406,+0.0410]`), while `C/Hs > 1.25` crests collapse `42 → 1` and `H/Hs > 2` events collapse `31 → 9` (vs `M1_filt = 21`). Large-$n$, breaking-aware multi-storm ensembles remain open.

---

## 2. Literature Review & Status Check (Through Dec 2026)

Every paper below was **directly opened and read locally** (URLs/hashes in [searches.txt](file://searches.txt)); papers not opened are not quoted.

- **Dematteis, Grafke, Onorato & Vanden-Eijnden (2019), *Phys. Rev. X* 9, 041057** (`arXiv:1907.01320`, abstract opened): frames rogue waves in a 1D water tank as hydrodynamic instantons bridging linear superposition and nonlinear focusing.
- **Toffoli et al. (2024), *Phys. Rev. Lett.* 132, 154101** (full AAM PDF opened): stereo imaging aboard *S.A. Agulhas II* in the Southern Ocean reports kurtosis up to $3.4$ (excess $0.4$) and heavy crest/envelope tails beyond Tayfun bound-mode predictions during **young, strongly wind-forced** seas ($C_p/U \approx 0.5$, $\varepsilon > 0.08$, $\mathrm{BFI}_{2\mathrm{D}} \approx 0.4$); mature seas ($C_p/U \gtrsim 1$) return to Gaussian/Tayfun. Active wind forcing is outside our conservative HOS scope.
- **Knobler, Malila, Tayfun, Liberzon & Fedele (2025), *Sci. Rep.* 15, 20609** (`PMC12216022` full XML opened): 18-year (2003–2020) 5-Hz Ekofisk laser altimeter dataset (27,505 half-hourly sea states, central North Sea, intermediate depth $d = 70\,\mathrm{m}$). Concludes dynamic kurtosis is negligible and bound-wave asymmetry enhances linear dispersive focusing.
- **Berti, Grande, Maspero & Staffilani (2025/2026), `arXiv:2510.15159v4`** (29 Jul 2026, pp. 1–5 opened): rigorously proves the Gaussian large-deviation tail $P(2\sup_x \eta > H_0) \sim \exp(-H_0^2 / 8\sigma^2)$ up to $|t| \le H_0^{-3+}$ for 1D-horizontal deep-water waves with weakly nonlinear Gaussian initial data.
- **Azevedo, Marcon, Meyers & Luther (2026), *Ocean Sci.* 22, 367–386** (full PDF opened): compares FOWD/CDIP buoys vs ERA5 and ECMWF CY47R1 hindcasts, highlighting temporal variability of crest-trough correlation and spectral bandwidth as precursors.
- **Maestrini, Dematteis, Benetazzo & Onorato (2026), `arXiv:2507.12274v2` / *Commun. Phys.* 9, 193** (full PDF opened): directly detects the Phillips figure-eight and 3D 4-wave resonant manifold in Acqua Alta stereo data ($h = 17\,\mathrm{m}$) after applying a 3D spatio-temporal dispersion-shell filter to remove bound modes.
- **He, Chabchoub & Wang (2026), `arXiv:2608.09584`** (abstract opened): sparse coherent soliton-like packet decomposition validated on unidirectional laboratory tank data.
- **Abid, Kharif & Francius (2026), `arXiv:2612.25003v1`** (15 Dec 2026, full PDF pp. 1–8 & 20–29 opened): CNLS stability of deterministic short-crested crossing wave trains.
- **Fedele (2015), `arXiv:1412.8231v3` / *J. Fluid Mech.* 782, 25–36** (full PDF opened): defines $C_4 = \langle\eta^4\rangle/(3\sigma^4)-1 = \lambda_{40}/3 = C_4^d + C_4^b$, derives the narrowband Gaussian dynamic excess kurtosis kernel $C_4^d(\tau) = \mathrm{BFI}^2 J(\tau; R)$ (focusing $R<1$ vs defocusing $R>1$, decaying to $0$ as $\tau \to \infty$), and gives the narrowband third-order bound excess kurtosis $C_4^b = 6\mu^2$ (Eq. 1.3, i.e., $\lambda_{40}^b = 18\mu^2$ vs $12\mu^2$ at second order, following Janssen 2009, *J. Fluid Mech.* 637, 1–44).
- **Stuhlmeier (2024), `arXiv:2401.03539`** (full PDF pp. 6–9, 18–22 opened): explicit Zakharov/Krasitskii bound-mode reconstruction up to third order ($B', B''$, Eqs. 1.16–1.19, 2.8–2.10), illustrating the third-harmonic ($3\mathbf{k}$) and fundamental-renormalization ($1\mathbf{k}$) terms of third-order bound waves.

---

## 3. Observed Deep-Water Data & Numerical Formulation

### 3.1 Observed Directional Buoy Spectra (`NDBC`, 2,811–5,553 m depth)
All 6 yearly historical archives (`swden`, `swdir`, `swdir2`, `swr1`, `swr2`, plus `46001` `stdmet`) were downloaded from NOAA NDBC (SHA-256 digests in [ndbc_84725_scan_summary.json](file://ndbc_84725_scan_summary.json) and [obs_spectra_46001_2024.json](file://obs_spectra_46001_2024.json)). Directional distributions $D(f, \theta)$ are reconstructed via the **Lygre & Krogstad (1986) Maximum Entropy Method (MEM)** (`spectra.py`); **0 / 564** frequency bins hit the Toeplitz cap (`max |phi2| = 0.861 < 0.98`), recovering measured $(r_1, r_2, \alpha_1, \alpha_2)$ to $1.14 \times 10^{-15}$. Nondimensionalization uses $g = k_p = \omega_p = 1$, $T_p = 2\pi$.

Across all **84,725** valid half-hourly spectra with $H_s > 0.9\,\mathrm{m}$ from `46001` (2024–2025), `46005`, `46006`, `41046`, and `41049`, $\mathrm{BFI}_{2\mathrm{D,MOJ}} \le 0.1638$ (median $0.0286$, 99th pct $0.0914$, **0 / 84,725** $> 0.20$). Fedele's $R$ depends sharply on bandwidth convention: $R_{\mathrm{inband}} < 1$ in **0 / 84,725** (min $1.096$), $R_{Q_p} < 1$ in **158 / 84,725 (0.19%)**, and tail-inflated global $R_{\mathrm{peak/glob}} < 1$ in **42,767 / 84,725 (50.5%)**.

Selected extreme events from **NDBC Station 46001** ($56.296^\circ\mathrm{N}, 148.027^\circ\mathrm{W}$, depth $4{,}123\,\mathrm{m}$, $k_p d > 75$):
- `Obs-S1` (`2024-02-01 06:10 UTC`): sharpest-peaked young narrow storm ($H_s=3.70\,\mathrm{m}$, $T_p=7.14\,\mathrm{s}$, $\varepsilon=0.141$, $Q_p=4.80$, $r_{1p}=0.96$, $C_p/U_{10}\approx 0.75$, **#4** highest $\mathrm{BFI}_{2\mathrm{D}}$ in 84,725 spectra).
- `Obs-S2` (`2024-09-03 22:10 UTC`): ultra-narrow young storm ($H_s=3.83\,\mathrm{m}$, $T_p=7.14\,\mathrm{s}$, $\varepsilon=0.146$, $Q_p=4.18$, $r_{1p}=0.97$, $C_p/U_{10}\approx 0.64$, **#1** highest $\mathrm{BFI}_{2\mathrm{D}} = 0.162$ in 84,725 spectra).
- `Obs-S3..S6`: intense storm `Obs-S3` ($H_s=6.92\,\mathrm{m}$), peak 2024 storm `Obs-S4` ($H_s=11.25\,\mathrm{m}$), bimodal crossing storm `Obs-S5` ($H_s=4.88\,\mathrm{m}$, $\Delta\theta \approx 54^\circ$), and major storm `Obs-S6` ($H_s=10.19\,\mathrm{m}$). Polar spectra: [fig1_obs_polar_spectra.png](file://figures/fig1_obs_polar_spectra.png).

### 3.2 Solver, Exact 2nd-Order Baseline, 3D Dispersion-Shell Filter, and Validation
- **HOS2D (`hos2d.py`):** Exact West et al. (1987) order-$M$ expansion with exact zero-padded dealiasing ($N_p \ge (M+1)\lfloor(N-1)/2\rfloor + 1$, verified to $<10^{-18}$), vertical-derivative caching (verified to $<10^{-20}$), Integrating-Factor RK4, and Dommermuth (2000) temporal relaxation $r(t) = 1 - \exp(-(t/T_a)^4)$.
- **Exact 2nd-order bound-wave baseline (`second_order.py`):** Closed-form Sharma & Dean (1981) / Longuet-Higgins (1963) / Forristall (2000) deep-water kernels $G^\pm(\mathbf{k}_1, \mathbf{k}_2)$, Numba-accelerated with strict anti-aliasing and batched evaluation (`eval_second_order_batch`, verified to $\sim 3\times 10^{-16}$). On `Obs-S1` ($k_c=3.0$), evaluating `O2` on native `256×128` vs fully unclipped $2\times$-padded `512×256` agrees to $\Delta\lambda_{40} = 2\times 10^{-5}$.
- **CRN temporal dispersion fix (`run_experiments.py`):** Fixed `om_all = |k|` $\to$ $\sqrt{g|\mathbf{k}|}$ so `O2` shares exact temporal CRN pairing with `M1` and `M3`.
- **3D spatio-temporal dispersion-shell filter (`wave_stats.py`, `free_wave_dispersion_filter_3d`):** Following Maestrini et al. (2026), applies a cosine-tapered Tukey window ($\alpha=0.10$, discarding the outer 15% on each end before computing moments/waves) and an order-4 super-Gaussian passband $\exp(-((|\omega|-\sqrt{g|\mathbf{k}|})/\Delta\omega)^4)$ with $\Delta\omega = \max(0.18\,\omega_p, 0.25\sqrt{g|\mathbf{k}|})$ sampled at $\Delta t_f = 0.10\,T_p$ ($\omega_{\mathrm{Nyq}} = 5.0\,\omega_p > 3\omega_p$) over $30\,T_p$ windows. **Control verification on `Obs-S1` (`192×96`, $n=2$):** on `O2`, skewness drops from $+0.1504$ to $+0.0001$ (99.95% stripped) and filtered excess kurtosis matches filtered `M1` to $-1.2\times 10^{-6}$; on `M1`, raw vs filtered excess kurtosis agrees to $6\times 10^{-4}$; varying `(domega_rel, domega_abs)` across `(0.20, 0.15)`, `(0.25, 0.18)`, and `(0.30, 0.22)` changes off-shell excess beyond `O2` by $< 3\times 10^{-4}$ (`+0.0253`, `+0.0252`, `+0.0255`).
- **Validation (`validate_solver.py`):** Passes cleanly: MEM recovery ($1.14\times 10^{-15}$); Stokes 3rd-order shift ($M=3$: $0.007348$ vs $0.007200$; $M=2$: spurious $0.003678$); **Test 2b ($2k_0$ truncation):** $N=8$ ($k_{\max}=3 < 2k_0=4$) halves the $M=3$ shift ($+0.003587$), while $N=12$ ($k_{\max}=5$) restores $+0.007252$; 2D Hamiltonian conservation ($O(\Delta t^4)$ down to $3.75\times 10^{-8}$ at $T_p/64$); Benjamin–Feir growth rate; crossing-pair bound harmonics ($<1\%$ error).

---

## 4. High-Resolution Results, Third-Order Bound Separation & Long-Horizon Convergence

### 4.1 Five-Level Grid & Cutoff Ladder on `Obs-S1` ($15\text{–}45\,T_p$, Unmatched Seeds; [results_conv_revised.json](file://results_conv_revised.json))
All runs use $L_x = L_y = 24\lambda_p$, $\Delta t = T_p/20$, $T_a = 4\,T_p$, $t \in [15, 45]\,T_p$, `o2_keep_frac=0.98`, and true-CRN $M_1$, $\mathrm{O2}$, $M_3$ ([run_convergence_revision.py](file://run_convergence_revision.py), [fig6_resolution_convergence.png](file://figures/fig6_resolution_convergence.png)). Here $\Delta\lambda_{40}(M_3-\mathrm{O2})$ is reported strictly as the **beyond-second-order excess** (third-order bound harmonics + four-wave dynamics).

| Case (`Obs-S1` unless noted) | Grid ($k_{x,\max}, k_{y,\max}$) | $k_c$ ($E_{\mathrm{ret}}$) | $n$ (waves) | $\lambda_3(\mathrm{O2}/M_3)$ | $\Delta\lambda_{40}(\mathrm{O2}-M_1)$ | $\Delta\lambda_{40}(M_3-M_1)$ | $\Delta\lambda_{40}(M_3-\mathrm{O2})$ | $M_3/M_1$ ($H>1.4$ / $1.6$) | $M_3/\mathrm{O2}$ ($H>1.4$ / $1.6$) | $M_3/\mathrm{O2}$ ($H>2.0$, cnts) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `128×64, kc=2.5` (CRN) | $2.67, 1.33$ | 2.5 (0.934) | 12 (211k) | 0.137 / 0.135 | $+0.0263\,[+0.024,+0.028]$ | $+0.0008\,[-0.016,+0.017]$ | $-0.0255\,[-0.042,-0.009]$ | $0.847$ / $0.718$ | $0.845$ / $0.702$ | $0.200$ (3/15) |
| `160×80, kc=3.0` | $3.33, 1.67$ | 3.0 (0.952) | 20 (461k) | 0.151 / 0.152 | $+0.0328\,[+0.031,+0.035]$ | $+0.0287\,[+0.014,+0.042]$ | $-0.0041\,[-0.021,+0.010]$ | $0.907$ / $0.739$ | $0.905$ / $0.724$ | $0.402$ (6/15) |
| `192×96, kc=3.0` | $4.00, 2.00$ | 3.0 (0.952) | 20 (562k) | 0.151 / 0.157 | $+0.0320\,[+0.030,+0.034]$ | $+0.0544\,[+0.041,+0.068]$ | $+0.0224\,[+0.009,+0.035]$ | $0.979$ / $0.908$ | $0.979$ / $0.914$ | $0.335$ (8/24) |
| `256×128, kc=3.0` | $5.33, 2.67$ | 3.0 (0.952) | 14 (530k) | 0.154 / 0.164 | $+0.0327\,[+0.030,+0.035]$ | $+0.0535\,[+0.040,+0.069]$ | $+0.0208\,[+0.006,+0.036]$ | $1.018$ / $1.023$ | $1.021$ / $0.999$ | $0.935\,[0.20,3.27]$ (13/14) |
| `320×160, kc=3.0` | $6.67, 3.33$ | 3.0 (0.952) | 4 (189k) | 0.162 / 0.175 | $+0.0363\,[+0.033,+0.039]$ | $+0.0412\,[+0.007,+0.072]$ | $+0.0049\,[-0.027,+0.033]$ | $0.980$ / $0.978$ | $0.979$ / $0.988$ | $0.670$ (4/6) |
| `256×128, kc=3.5` | $5.33, 2.67$ | 3.5 (0.967) | 6 (234k) | 0.161 / 0.169 | $+0.0364\,[+0.032,+0.042]$ | $+0.0457\,[+0.032,+0.060]$ | $+0.0094\,[-0.005,+0.024]$ | $0.984$ / $0.922$ | $0.980$ / $0.912$ | $0.641$ (7/11) |
| `Obs-S2`, `256×128` | $5.33, 2.67$ | 3.0 (0.954) | 4 (157k) | 0.167 / 0.179 | $+0.0403\,[+0.035,+0.046]$ | $+0.1004\,[+0.069,+0.142]$ | $+0.0600\,[+0.022,+0.105]$ | $1.119$ / $0.984$ | $1.118$ / $0.992$ | $1.835\,[1.51,5.02]$ (31/17) |

As noted in Round-2 review, the table above left two open questions: (a) raw $M_3-\mathrm{O2}$ includes third-order bound harmonics absent from $\mathrm{O2}$, and (b) unmatched seeds across `256×128` ($n=14$), `320×160` ($n=4$), and `kc=3.5` ($n=6$), combined with a rising trend across `15–45 Tp` and noisy crest counts (`35/16` vs `19/3`), did not establish convergence for kurtosis or crests. Section 4.2 directly resolves both.

### 4.2 Round-2 Matched-IC Cross-Grid Convergence, $100\,T_p$ Evolution & 3D Bound-Wave Separation ([results_round2_revision.json](file://results_round2_revision.json))

To eliminate seed-mismatch variance and test stationarity, we generated canonical initial fields on the `256×128, kc=3.0` lattice (which retains 99.96% of `Obs-S1` $k_c=3.0$ energy) and evolved the **exact same initial wave fields** on `256×128` ($n=6$, $100\,T_p$) and `320×160` ($n=6$, $45\,T_p$), together with identical shared-mode realizations on `192×96` ($n=8$, $100\,T_p$, restricting $|k_y| < 2.0$: 99.50% energy) and `256×128, kc=3.5` ($n=6$, $45\,T_p$, identical modes for $|\mathbf{k}| \le 3.0$ plus shell $3.0 < |\mathbf{k}| \le 3.5$). All 26 realizations remained finite with $|\Delta H/H|_{\max} = 1.74\times 10^{-3}\text{–}4.53\times 10^{-3}$ and minimal high-$k$ leakage (`E(k>4)/E_tot <= 0.0011` at $100\,T_p$; [run_round2_revision.py](file://run_round2_revision.py), [analyze_round2.py](file://analyze_round2.py), [fig7_round2_bound_and_longtime.png](file://figures/fig7_round2_bound_and_longtime.png)).

#### (A) 3D Dispersion-Shell Decomposition: Third-Order Bound Harmonics vs On-Shell Kurtosis (`Obs-S1`)

For a narrowband Gaussian sea of steepness $\mu = k_m\sigma$ (`Obs-S1`: $\mu = 0.0720$), second-order bound waves contribute $\lambda_{40}^{b,(2)} = 12\mu^2 = +0.0622$ (reduced by directional spreading and finite bandwidth on `Obs-S1` to $\mathrm{O2}-M_1 = +0.0365\text{–}+0.0385$). Under third-order Krasitskii/Janssen canonical theory (Fedele 2015, Eq. 1.3), narrowband third-order bound waves add $+6\mu^2 = +0.0311$ (raising total bound excess kurtosis to $18\mu^2$, i.e. $C_4^b = 6\mu^2$), which splits into **$+9\mu^2 = +0.0467$** from off-shell $3\mathbf{k}$ superharmonics ($\frac{3}{8}k^2 a^3\cos 3\theta$) and **$-3\mu^2 = -0.0156$** from on-shell $O(\varepsilon^3)$ canonical amplitude renormalization ($-\frac{1}{8}k^2 a^3\cos\theta$). Applying our verified 3D dispersion-shell filter to `Obs-S1` separates off-shell bound harmonics directly:

| Case & Window | $n$ | Raw $\Delta\lambda_{40}(M_3-M_1)$ | Window $\mathrm{O2}-M_1$ | Raw $M_3-\mathrm{O2}$ | Off-shell $M_3 - M_{3,\mathrm{filt}}$ | **Off-shell beyond $\mathrm{O2}$** | **On-shell $M_{3,\mathrm{filt}} - M_{1,\mathrm{filt}}$** | $C>1.25 H_s$ raw $\to$ filt ($M_3$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `192×96, kc=3.0` (`15–45 Tp`) | 8 | $+0.0590$ | $+0.0365$ | $+0.0199\,[-0.015,+0.058]$ | $+0.0679\,[+0.059,+0.077]$ | **$+0.0313\,[+0.026,+0.038]$** | **$-0.0089\,[-0.047,+0.026]$** | `29 → 1` (`M1_filt=0`) |
| `256×128, kc=3.0` (`15–45 Tp`) | 6 | $+0.0753$ | $+0.0383$ | $+0.0383\,[-0.008,+0.086]$ | $+0.0852\,[+0.069,+0.103]$ | **$+0.0469\,[+0.035,+0.060]$** | **$-0.0099\,[-0.059,+0.034]$** | `72 → 3` (`M1_filt=0`) |
| `320×160, kc=3.0` (`15–45 Tp`) | 6 | $+0.0803$ | $+0.0385$ | $+0.0433\,[-0.004,+0.091]$ | $+0.0934\,[+0.074,+0.115]$ | **$+0.0549\,[+0.039,+0.072]$** | **$-0.0131\,[-0.062,+0.030]$** | `138 → 1` (`M1_filt=0`) |
| `256×128, kc=3.5` (`15–45 Tp`) | 6 | $+0.0761$ | $+0.0390$ | $+0.0380\,[-0.006,+0.084]$ | $+0.0868\,[+0.071,+0.104]$ | **$+0.0478\,[+0.036,+0.061]$** | **$-0.0107\,[-0.059,+0.032]$** | `62 → 2` (`M1_filt=0`) |
| `192×96, kc=3.0` (`45–75 Tp`) | 8 | $+0.1388$ | $+0.0335$ | $+0.0988\,[+0.049,+0.149]$ | $+0.0746\,[+0.066,+0.084]$ | $+0.0412\,[+0.033,+0.050]$ | $+0.0641\,[+0.018,+0.109]$ | `42 → 2` (`M1_filt=0`) |
| `256×128, kc=3.0` (`45–75 Tp`) | 6 | $+0.1592$ | $+0.0347$ | $+0.1202\,[+0.058,+0.182]$ | $+0.0964\,[+0.082,+0.112]$ | $+0.0617\,[+0.048,+0.076]$ | $+0.0628\,[+0.008,+0.111]$ | `104 → 0` (`M1_filt=0`) |
| `192×96, kc=3.0` (`70–100 Tp`) | 8 | $+0.1021$ | $+0.0368$ | $+0.0688\,[+0.029,+0.109]$ | $+0.0697\,[+0.065,+0.075]$ | $+0.0329\,[+0.028,+0.038]$ | $+0.0325\,[-0.016,+0.081]$ | `30 → 1` (`M1_filt=0`) |
| `256×128, kc=3.0` (`70–100 Tp`) | 6 | $+0.1058$ | $+0.0388$ | $+0.0740\,[+0.027,+0.132]$ | $+0.0896\,[+0.082,+0.099]$ | $+0.0508\,[+0.043,+0.060]$ | $+0.0161\,[-0.034,+0.076]$ | `78 → 1` (`M1_filt=0`) |

Key findings from the dispersion-shell separation:
1. **In `15–45 Tp`, off-shell bound harmonics beyond `O2` (`+0.047` at `256×128`, `+0.055` at `320×160`) exceed the entire raw $M_3 - \mathrm{O2}$ (`+0.038`, `+0.043`), while on-shell excess kurtosis is slightly negative and indistinguishable from zero (`-0.010` to `-0.013`, 95% CIs `[-0.062, +0.034]`).** Even allowing for a negative on-shell $O(\varepsilon^3)$ canonical amplitude renormalization ($\sim -0.008$ to $-0.016$), dynamical kurtosis over `15–45 Tp` is small and not clearly distinct from zero.
2. **Rogue crests ($\eta_c/H_s > 1.25$) in `M3` are 96–100% off-shell bound steepening:** Removing off-shell bound harmonics drops `M3` crest exceedances from `72 → 3` (`256×128`, `15–45 Tp`), `104 → 0` (`256×128`, `45–75 Tp`), and `138 → 1` (`320×160`, `15–45 Tp`).
3. **Harmonic-band check & `Obs-S2` dispersion-shell decomposition ([check_obs_s2_and_harmonic_bands.py](file://check_obs_s2_and_harmonic_bands.py), [results_harmonic_bands.json](file://results_harmonic_bands.json)):** Splitting the off-shell field into sub-harmonic difference waves ($\omega < \omega_{\mathrm{lin}} - \Delta\omega$) versus super-harmonics ($\omega > \omega_{\mathrm{lin}} + \Delta\omega$, containing $2\mathbf{k}$ near $\sqrt{2}\,\omega_{\mathrm{lin}}$ and $3\mathbf{k}$ near $\sqrt{3}\,\omega_{\mathrm{lin}}$) confirms that sub-harmonic waves contribute $< 0.001$ (`-0.0010` on `Obs-S1`, `+0.0002` on `Obs-S2`), so 100% of the off-shell kurtosis comes from super-harmonics. Applying the same dispersion-shell filter to `Obs-S2` (`256×128, kc=3.0`, $n=4$, `15–45 Tp`, matching Round-1 seed `620000`) decomposes its raw $M_3-\mathrm{O2} = +0.0600\,[+0.0218,+0.1047]$ into off-shell super-harmonics beyond `O2` of **`+0.0572 [+0.0515,+0.0623]`** (`+0.0975` total off-shell vs `+0.0403` `O2-M1`) and on-shell excess **`-0.0013 [-0.0406,+0.0410]`**, while `C/Hs > 1.25` crests collapse `42 → 1` (`M1_filt = 0`) and `H/Hs > 2` events collapse `31 → 9` (`M1_filt = 21`).

#### (B) Exact Paired Matched-IC Cross-Grid & Cutoff Differences (`n=6` shared realizations)

| Paired Comparison | Window | $\Delta(M_3-\mathrm{O2})$ [95% CI] | $\Delta(M_3-M_1)$ [95% CI] | $\Delta(\mathrm{O2}-M_1)$ | $\Delta\lambda_3(M_3)$ |
|---|---|---:|---:|---:|---:|
| `256×128 − 192×96` ($k_c=3.0$) | `15–45 Tp` | $+0.0153\,[+0.0122,+0.0192]$ | $+0.0165\,[+0.0136,+0.0202]$ | $+0.0013$ | $+0.0069$ |
| `256×128 − 192×96` ($k_c=3.0$) | `45–75 Tp` | $+0.0149\,[+0.0100,+0.0199]$ | $+0.0162\,[+0.0113,+0.0215]$ | $+0.0013$ | $+0.0077$ |
| `256×128 − 192×96` ($k_c=3.0$) | `70–100 Tp` | $+0.0161\,[+0.0102,+0.0232]$ | $+0.0172\,[+0.0112,+0.0243]$ | $+0.0011$ | $+0.0074$ |
| **`320×160 − 256×128` (identical IC)** | **`15–45 Tp`** | **`+0.0051 [+0.0039, +0.0064]`** | **`+0.0052 [+0.0040, +0.0066]`** | **`+0.0002`** | **`+0.0017`** |
| **`kc=3.5 − kc=3.0` (`256×128`, shared core)** | **`15–45 Tp`** | **`-0.0003 [-0.0023, +0.0019]`** | **`+0.0004 [-0.0015, +0.0025]`** | **`+0.0007`** | **`+0.0006`** |

- **Cutoff stability:** Increasing $k_c$ from `3.0` to `3.5` on `256×128` changes $M_3 - \mathrm{O2}$ by **$-0.0003\,[-0.0023,+0.0019]$** — fully converged.
- **Grid convergence:** The paired grid step shrinks $3\times$ from `192→256` (`+0.0153`) to `256→320` (`+0.0051`), and the entire residual sits in off-shell high-$k$ bound harmonics (while on-shell kurtosis shifts by $<0.004$ between `192×96`, `256×128`, and `320×160`).
- **Crest-ratio non-convergence in inviscid HOS:** Even on identical initial fields (`15–45 Tp`, $n=6$), raw `M3` rogue-crest rates ($\eta_c/H_s > 1.25$) rise from `38/226k` (`1.68e-4`, `256×128`) to `75/284k` (`2.64e-4`, `320×160`) while `O2` has only `2` and `4` events (`M3/O2 = 19.1` and `18.9`), and maximum inviscid surface slope $|\nabla\eta|_{\max}$ climbs from `0.59` (`192×96`) to `0.76` (`256×128`) and `1.01` (`320×160`) — far past physical wave-breaking limits. Thus `M3/O2` crest ratios are **not converged in inviscid HOS** and are reported as **not yet determined**.

#### (C) Long-Horizon ($0\text{–}100\,T_p$) Time-Window Evolution on `Obs-S1` (`256×128`, $n=6$ & `192×96`, $n=8$)

| Sub-Window | `192×96` ($n=8$) $M_3-\mathrm{O2}$ | `256×128` ($n=6$) $M_3-\mathrm{O2}$ | `256×128` $M_3/\mathrm{O2}$ ($H>1.4$ / $1.6$) | `256×128` $M_3/\mathrm{O2}$ ($H>2.0$, cnts) |
|---|---:|---:|---:|---:|
| `15–25 Tp` | $-0.0041\,[-0.024,+0.013]$ | $+0.0065\,[-0.019,+0.027]$ | $0.957$ / $0.892$ | $0.202$ (1/5) |
| `25–35 Tp` | $+0.0158\,[-0.038,+0.059]$ | $+0.0284\,[-0.038,+0.084]$ | $0.989$ / $1.058$ | n/a (1/0) |
| `35–45 Tp` | $+0.0441\,[-0.006,+0.107]$ | $+0.0756\,[+0.008,+0.155]$ | $1.191$ / $1.358$ | $2.006$ (4/2) |
| `45–55 Tp` | $+0.0880\,[+0.028,+0.154]$ | $+0.1094\,[+0.028,+0.198]$ | $1.229$ / $1.788$ | $1.798$ (9/5) |
| `55–65 Tp` | $+0.0987\,[+0.047,+0.154]$ | $+0.1190\,[+0.055,+0.183]$ | $1.216$ / $1.893$ | $1.745$ (7/4) |
| `65–75 Tp` | $+0.1012\,[+0.051,+0.149]$ | $+0.1217\,[+0.066,+0.170]$ | $1.158$ / $1.199$ | $1.238$ (5/4) |
| `75–85 Tp` | $+0.0931\,[+0.058,+0.125]$ | $+0.1017\,[+0.060,+0.148]$ | $1.114$ / $1.119$ | $3.944$ (8/2) |
| `85–100 Tp` | $+0.0320\,[-0.023,+0.089]$ | $+0.0348\,[-0.032,+0.111]$ | $0.860$ / $0.761$ | $1.400$ (10/7) |
| **Pooled `45–100 Tp`** | **$+0.0781\,[+0.045,+0.112]$** | **$+0.0915\,[+0.046,+0.138]$** | **$1.071\,[0.99,1.18]$ / $1.186\,[0.98,1.43]$** | **$1.804$ (31/17, 406k waves)** |

Both grids track the exact same non-stationary evolution (with a steady $+0.015$ off-shell offset): `M3 − O2` dips near zero/negative in `15–25 Tp`, climbs through a transient positive excursion peaking in `45–75 Tp` (where on-shell excess reaches $+0.063\,[+0.008,+0.111]$), and relaxes back toward small values by `85–100 Tp` (`M3 − O2 = +0.035 [-0.032,+0.111]`, `70–100 Tp` on-shell $+0.016\,[-0.034,+0.076]$), while `45–100 Tp` pooled moderate-tail height ratios stay close to unity (`192×96`: `H>1.4 = 1.015 [0.935,1.102]`, `H>1.6 = 0.986 [0.835,1.165]`, `H>2.0 = 1.326` [`20/15`]; `256×128`: `1.071 / 1.186`, `H>2.0`: `31/17`). Spectral drift over $100\,T_p$ is gentle (`k_mean: 1.036 → 1.076`, `sigma_theta: 24.6° → 25.8°`, `E(k>3): 0 → 0.0132`, `E(k>4): 0 → 0.0011`). Because of the non-stationary excursion, small $n=6$ sample size, and inviscid slopes exceeding breaking thresholds (`0.76–1.01`), steady-state dynamical kurtosis and $H/H_s > 2$ ratios remain **not yet determined**.

### 4.3 Provenance & Withdrawal of the Original `128×64, kc=2.5` Six-Storm Production Suite (`results_obs.json`)
The original six-storm suite (`Obs-S1..S6` and `Obs-S1_2p5h_avg` in [results_obs.json](file://results_obs.json), [fig2_obs_storms_comparison.png](file://figures/fig2_obs_storms_comparison.png)) was run on `128×64, kc=2.5`, where it yielded negative $\Delta\lambda_{40}(M_3-\mathrm{O2}) = -0.0285$ to $-0.0137$ and pooled spatial $P(H/H_s>2)$ ratios $M_3/\mathrm{O2} = 0.456$ ($101/6.73\mathrm{M}$ vs $224/6.80\mathrm{M}$) and $M_3/M_1 = 0.522$ ($101$ vs $194/6.75\mathrm{M}$). Because our resolution ladder proves that `128×64, kc=2.5` suffers severe $2\mathbf{k}$-truncation suppression, **we formally withdraw the `0.456` and `0.522` ratios, the negative $M_3-\mathrm{O2}$ kurtosis across `Obs-S1..S6`, and the original title's conclusion as established results.** `results_obs.json` is retained solely as an archived under-resolved reference (the linear $M_1$ spatial-vs-buoy Boccotti $r_x/r_t$ comparison depends only on linear dispersion and remains valid).

---

## 5. Directional-Spreading Mechanism Sweep (`results_jonswap.json`)

Our 1D benchmarks (`Obs-S1_1D_L160`, $L_x=160\lambda_p, N_x=1536, k_{\max}=4.8\,k_p, n=80$; `JON3p3_1D_L128`, $L_x=128\lambda_p, N_x=1024, k_{\max}=4.0\,k_p, n=80$) resolve dominant $2k_p, 3k_p$ harmonics and match Mori & Janssen (2006):
- `Obs-S1_1D_L160` ($\sigma_\theta = 0^\circ$, $\mathrm{BFI}_{1\mathrm{D}} = 0.810$): $\Delta\lambda_{40}(M_3-\mathrm{O2}) = +0.9201\,[+0.8304, +1.0039]$, $P_{M_3}(H/H_s>2) = 1.89\times 10^{-3}$ ($24.4\times\,\mathrm{O2}$, $34.4\times\,M_1$) — an order of magnitude above all 2D `Obs-S1` kurtosis values (including the late `45–75 Tp` peak) and far above 2D moderate-tail height ratios.
- `JON3p3_1D_L128` ($\mathrm{BFI}_{1\mathrm{D}} = 0.519$): $\Delta\lambda_{40}(M_3-\mathrm{O2}) = +0.4223\,[+0.355,+0.491]$ (reaching $+0.499/+0.493$ at $t=30/45\,T_p$ vs MJ06 $+0.489$).
- **Resolution caveat on the 2D JONSWAP sweep:** The 2D cases `JON3p3_cos400..cos4` in [results_jonswap.json](file://results_jonswap.json) ([fig3_directional_spread_collapse.png](file://figures/fig3_directional_spread_collapse.png), [fig4_transient_kurtosis_fedele.png](file://figures/fig4_transient_kurtosis_fedele.png)) were run on the under-resolved `128×64, kc=2.5` grid; their exact negative $M_3-\mathrm{O2}$ values and crossover angle are **not** claimed as grid-converged values and remain to be repeated at $\ge 256\times 128$.

---

## 6. Earlier Sensitivity Checks (`results_conv.json`)

The earlier `128×64` checks in [results_conv.json](file://results_conv.json) ([fig5_convergence_suite.png](file://figures/fig5_convergence_suite.png)) remain informative on that grid:
- **HOS order ($M=4$ vs $M=3$, `Conv_Order_M134_ObsS1`, $n=12$):** $M_4 - M_3 = +0.0002\,[+0.0001,+0.0003]$ (whereas HOS $M=2$ fails dramatically); fine-grid $M=4$ verification on `256×128` remains open.
- **Time step $\Delta t$:** On `128×64`, $\Delta t = T_p/12$ degrades $|\Delta H/H|_{\max}$ by $10.6\times$, whereas $\Delta t = T_p/20$ and $T_p/40$ agree to 4 digits; checking $T_p/32$ on `256×128` remains open.
- **Unfiltered `Obs-S5` (`Conv_ObsS5_nofilter`):** Removing `k_filter_cut=3.0` drops $|\Delta H/H|_{\max}$ by $132\times$ ($4.26\times 10^{-2} \to 3.23\times 10^{-4}$).

---

## 7. Limitations, Weakest Step & Open Questions

- **Weakest step:** Inviscid, wind-free, non-breaking potential-flow HOS driven by 30-min pitch-roll buoy MEM reconstructions. On resolved fine grids (`256×128`–`320×160`) and over $100\,T_p$, rare inviscid crests reach $|\nabla\eta|_{\max} = 0.76\text{–}1.01$ past physical wave-breaking thresholds, and 3D dispersion-shell filtering removes off-shell 2nd/3rd-order bound harmonics cleanly while leaving the on-shell $O(\varepsilon^3)$ canonical amplitude renormalization (narrowband $-3\mu^2$) unsubtracted.
- **What remains open:**
  1. Exact 2D broadband third-order canonical transformation separation (Krasitskii 1994 / Janssen 2009) to isolate the on-shell $O(\varepsilon^3)$ canonical bound term from dynamical four-wave kurtosis.
  2. Wave-breaking dissipation (essential once $|\nabla\eta| \gtrsim 0.5\text{–}1.0$) combined with large-$n$ ($n \ge 50\text{–}100$) high-resolution ($\ge 256\times 128$, $\ge 100\,T_p$) ensembles across all six storms `Obs-S1..S6` (especially `Obs-S2`) to establish steady-state dynamical kurtosis, rogue-crest ratios ($\eta_c/H_s > 1.25$), and extreme rogue-height ratios ($H/H_s > 2$).
  3. Fine-grid verification of $M=4$, $\Delta t = T_p/32$, domain size $32\times 32\lambda_p$, and the 2D JONSWAP spread sweep at $\ge 256\times 128$.
  4. Active wind forcing (Toffoli et al. 2024; `Obs-S1..S3` have $C_p/U_{10} \approx 0.64\text{–}0.77$), stereo-imaging directional resolution, finite-depth shoaling, and ambient currents.

---

## 8. Reproduction Commands

```bash
# 1. Unit & physics validation suite incl. Test 2b (2k truncation check) (1 core, ~1 min)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python3 validate_solver.py

# 2. Round-1 five-level resolution ladder & Obs-S2 256x128 check (2 cores)
python3 -u run_convergence_revision.py --preset prod_s1 --workers 2 --out results_conv_revised.json
python3 -u run_convergence_revision.py --preset final_verify --workers 2 --out results_conv_revised.json

# 3. Round-2 matched-IC cross-grid (192x96, 256x128, 320x160), cutoff (kc=3.5), 100 Tp & 3D dispersion-shell runs
python3 -u run_round2_revision.py --preset all --workers 2 --out results_round2_revision.json
python3 analyze_round2.py
python3 -u check_obs_s2_and_harmonic_bands.py

# 4. Regenerate all figures incl. fig6_resolution_convergence.png and fig7_round2_bound_and_longtime.png
python3 make_figures.py
```
