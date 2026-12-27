# Numerical-Relativity Accuracy Requirements for Loud LISA Massive Black Hole Binary Signals (PC-016208)

## 1. Executive Summary & Core Quantitative Result

Using **18 public, MD5-verified multi-resolution SXS Catalog v3 simulations** (**66 resolution files**, each simulation having **3 to 5 SpEC `Lev` resolutions**) retrieved from CaltechDATA ([Scheel et al. 2025, arXiv:2505.13378](https://arxiv.org/abs/2505.13378)) and projected through an exact **equal-armlength, 2nd-generation Time-Delay Interferometry (TDI-2.0) $A_2, E_2, T_2$ LISA response** with the **SciRDv1 + 4-year Galactic white-dwarf foreground PSD**, we quantify raw truncation mismatches, $(t,\phi)$-aligned mismatches, exact nonlinear 8D extrinsic+$M_{\rm det}$ best-fit residuals (computed on all **390/390** level-pair/mass combinations using multi-start optimization including $\phi_0+\pi$ parity partners and rescaled neighboring-mass warm starts), 11D PN-augmented Cutler-Vallisneri best-fit residuals and parameter biases, inclination/higher-harmonic dependence, waveform-length scaling, and required accuracy improvement factors over current SXS v3 (and Oct 2026 SpEC [Chaudhary et al. 2026, arXiv:2610.24283](https://arxiv.org/abs/2610.24283)) levels across $M_{\rm det} \in [10^5, 10^7]\,M_\odot$ and $\rho \in [10^2, 10^4]$.

> **Scope & Key Caveat:** Our numbers characterize **finite-resolution truncation differences** between the highest two publicly archived SXS v3 levels (`Lev_{max-1}` vs `Lev_{max}`) at the archived simulation lengths (**10.5–174.4 orbits** before merger; **0.0 post-relaxation for `SXS:BBH:0165`**, total segment $424M$), for a fixed reference viewing geometry matching [Marsat 2026 (arXiv:2612.13688)](https://arxiv.org/abs/2612.13688) ($\iota=\pi/3, \phi_0=0.7, \lambda_L=1.0, \beta_L=\pi/6, \psi_L=1.2$, supplemented by a 24-draw isotropic orientation Monte Carlo on 6 runs). They do **not** include finite-radius extrapolation vs CCE error, junk-radiation/BMS-frame residual error beyond `Strain_N2.h5`, PN-NR hybridization error, or full Bayesian posterior sampling; precessing intrinsic spin-direction parameters are **not** optimized in the 11D aligned-spin PN tangent space, so 11D residuals on precessing runs are upper bounds on post-optimization residuals (while 8D exact NR residuals have zero PN approximation).

**Main findings (indistinguishability criterion $\rho_{\rm res} < 1$, i.e. $\mathcal{M} < 1/(2\rho^2)$; amplitude-error improvement factor $F_h \equiv \rho\sqrt{2\mathcal{M}}$, mismatch factor $F_{\mathcal{M}} = F_h^2$):**

| $\rho$ | $M_{\rm det}$ [$M_\odot$] | Median $F_{h,\mathrm{raw}}$ [max] | Median $F_{h,t\phi}$ [min–max] | Median $F_{h,\mathrm{extM}}$ (8D NL) [min–max] | Median $F_{h,\mathrm{bf11}}$ [min–max] | Median $F_{\mathrm{bias},11}$ [min–max] | Pass $\mathcal{M}_{\mathrm{bf11}}$ ($\le 1$) | Pass after SpEC-26 ($10\times$ amp.) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1,000 | $10^5$ | 89.9 [1,710] | 11.2 [1.4–478] | 5.2 [0.74–138] | **2.8** [0.63–63.3] | 3.6 [0.6–121] | 3/18 | 12/18 |
| 1,000 | $10^6$ | 121.7 [1,854] | 10.9 [2.3–368] | 2.7 [0.36–41.2] | **2.3** [0.30–30.8] | 2.4 [0.2–268] | 6/18 | 14/18 |
| 1,000 | $10^7$ | 179.6 [1,637] | 31.9 [6.4–786] | 5.5 [0.08–213] | **4.8** [0.08–159] | 5.0 [0.1–544] | 4/18 | 10/18 |
| 10,000 | $10^5$ | 899.0 [17,095] | 111.8 [14.2–4,779] | 51.7 [7.35–1,381] | **27.9** [6.34–633] | 36.3 [6.5–1,211] | 0/18 | 3/18 |
| 10,000 | $10^6$ | 1,217.1 [18,539] | 109.4 [22.8–3,681] | 27.1 [3.59–412] | **23.4** [3.04–308] | 23.8 [1.7–2,685] | 0/18 | 6/18 |
| 10,000 | $10^7$ | 1,796.1 [16,373] | 319.0 [63.8–7,856] | 54.8 [0.81–2,125] | **47.7** [0.81–1,588] | 49.8 [0.5–5,436] | 2/18 | 4/18 |

Five sharp physical conclusions emerge:

1. **Exact nonlinear optimization dramatically reduces raw/catalog mismatch — and requires searching both $\phi_0$ parity basins.** At $M=10^6\,M_\odot$, optimizing the 8 exact NR parameters $(\ln M_{\rm det}, \ln d_L, t_c, \phi_0, \iota, \psi_L, \lambda_L, \beta_L)$ cuts $\mathcal{M}_{t,\phi}$ by **1.1$\times$–11,650$\times$** across all 14 non-precessing runs: specifically **1.1$\times$–1.8$\times$** on eccentric runs (`1360`: $1.08\times$, `1357`: $1.78\times$), **7.7$\times$** on near-extremal aligned `0172`, **55$\times$–97$\times$** on `0304` and `1167`, and **193$\times$–11,650$\times$** on the remaining 9 quasi-circular non-precessing runs (e.g. `SXS:BBH:1415` $q=1.5$, 147 orb: $2.25\times 10^{-2} \to 1.17\times 10^{-4}$, $193\times$; `SXS:BBH:1110` $q=7$, 174 orb: $6.78\times 10^{-2} \to 1.58\times 10^{-4}$, $429\times$; `SXS:BBH:1154` $q=1$: $6.39\times 10^{-4} \to 1.27\times 10^{-6}$, $502\times$; `SXS:BBH:2265` $q=3$, 64 orb: $1.06\times 10^{-2} \to 9.07\times 10^{-7}$, $11{,}651\times$). Physical azimuthal shifts $\phi_0$ shift each mode by $m\Delta\phi_0$ (cancelling trajectory dephasing across higher harmonics) and $\Delta\ln M_{\rm det}$ absorbs secular inspiral drift; crucially, because $(2,2)$-dominated FFT alignment only recovers $\Delta\phi_{22}/2 \in (-\pi/2, \pi/2]$, initializing from both $\phi_0$ and $\phi_0 + \pi$ is essential whenever resolutions dephase by an odd number of half-orbits (otherwise all odd-$m$ modes are $180^\circ$ out of phase, as occurred in our earlier `1415` and lower-pair `1110` fits). Directly applying unaligned linear CV (`M_extM_rawcv`) fails severely when $\mathcal{M}_{\rm raw} \gtrsim 10^{-3}$ (e.g. `1154`: raw CV $2.29\times 10^{-4}$ vs exact nonlinear $1.27\times 10^{-6}$, $180\times$; `1110`: $7.65\times 10^{-2}$ vs $1.58\times 10^{-4}$, $484\times$).
2. **Bias persists even when residual mismatch looks benign ("absorption trap").** For `SXS:BBH:1110` at $M=10^6, z=1$ ($\rho=1{,}233$), exact 8D optimization shrinks $\mathcal{M}$ by $429\times$ yet leaves $|\Delta t_c|/\sigma(t_c) = 331$ (11D) / $566$ (8D); at $\rho=10^4$, $F_{\mathrm{bias},11} = 2{,}685\times$ ($M=10^6$) and $5{,}436\times$ ($M=10^7$), exceeding $F_{h,\mathrm{bf11}}$ by **16$\times$** and **3.4$\times$** respectively. Similarly, on `SXS:BBH:1415` ($q=1.5$, 147 orb), $F_{\mathrm{bias},11} = 1{,}211\times$ ($10^5$), $344\times$ ($10^6$), and $207\times$ ($10^7$) exceeds $F_{h,\mathrm{bf11}}$ ($633\times, 132\times, 55.2\times$) by **1.9$\times$–3.7$\times$** across all three masses.
3. **Strong precession, high spin ($\chi_{\rm eff}=+0.98$), eccentricity ($e=0.27$), high mass ($M=10^7\,M_\odot$), and long inspirals (147–174 orbits) are the decisive bottlenecks — with opposite mass scaling on the two long runs.** At $\rho=10^4$ (archived lengths, *before* extrapolating to $10^3$–$10^5$ orbits):
   - Precessing `1205` ($q=1, \chi_{1\perp}=0.84$, 16 orb): $F_{h,\mathrm{bf11}} = 308\times$ ($M=10^6$, **largest at $10^6\,M_\odot$**), $355\times$ ($M=10^7$).
   - Precessing `2075` ($q=4, \chi_{1\perp}=0.78$, 17 orb): $F_{h,\mathrm{bf11}} = 187\times$ ($M=10^6$), $156\times$ ($M=10^7$).
   - Precessing `0165` ($q=6, \chi_{1\perp}=0.90$, short merger): $F_{h,\mathrm{bf11}} = 28.9\times$ ($M=10^6$), $295\times$ ($M=10^7$).
   - Near-extremal aligned `0172` ($q=1, \chi_{\rm eff}=+0.98$): $F_{h,\mathrm{bf11}} = 40.7\times$ ($M=10^6$), $473\times$ ($M=10^7$).
   - Unequal-mass `1220` ($q=4$) & `1107` ($q=10$) at $M=10^7$: $376\times$ and $353\times$.
   - Eccentric `1360` ($q=1, e=0.27$) at $M=10^7$: $274\times$.
   - Long inspiral `1415` ($q=1.5, \chi_{\rm eff}=0.5$, 147 orb): **$633\times$ ($M=10^5$, largest at $10^5\,M_\odot$)**, dropping to **$131.5\times$ ($M=10^6$)** and **$55.2\times$ ($M=10^7$)** because its error is secular inspiral phase drift, which is largest when all 147 orbits sit in LISA's sweet spot ($10^5\,M_\odot$) and shrinks when only late inspiral/merger lies in band ($10^7\,M_\odot$).
   - Long `1110` ($q=7$, 174 orb): $352\times$ ($M=10^5$), $165\times$ ($M=10^6$), rising to **$1{,}588\times$ ($M=10^7$, overall maximum across the suite)** because `Lev2` and `Lev3` carry a large merger-ringdown/higher-harmonic discrepancy in `[1–3] mHz` at $10^7\,M_\odot$.
   - Hence the Oct 2026 SpEC targeted-subdomain gain ($\sim 100\times$ in $\Delta \implies \sim 10\times$ in waveform amplitude, [arXiv:2610.24283](https://arxiv.org/abs/2610.24283), demonstrated only on equal-mass non-spinning inspirals) would bring **14/18** runs to $\rho_{\rm res}<1$ at $\rho=10^3, M=10^6$ and **10/18** at $\rho=10^3, M=10^7$, **but only 6/18 at $\rho=10^4, M=10^6$ and 4/18 at $\rho=10^4, M=10^7$** (assuming the $10\times$ gain transfers to high spin, precession, high $q$, eccentricity, and merger — which `2610.24283` explicitly notes has not yet been tested).
4. **Multi-resolution convergence improves substantially after exact nonlinear best fits, leaving only eccentric runs stalled/non-monotonic in $\mathcal{M}_{\rm ext,NL}$.** In $\mathcal{M}_{t,\phi}$ at $M=10^6$, **11/18** simulations decrease monotonically across consecutive `Lev` pairs (7/18 non-monotonic: `0304`, `1220`, `2160`, `1357`, `1360`, `1415`, `1110`). After exact 8D nonlinear optimization with $\phi_0+\pi$ starts, **16/18** runs decrease monotonically in $\mathcal{M}_{\rm ext,NL}$ (including both long runs: `1415` drops $1.19\times 10^{-3} \to 1.17\times 10^{-4}$ and `1110` drops $1.01\times 10^{-3} \to 3.10\times 10^{-4} \to 1.58\times 10^{-4}$!) and **17/18** in $\mathcal{M}_{\rm bf,11}$, whereas the two 5-Lev eccentric runs (`1357`: regressing at `Lev4–5` in all metrics; `1360`: stalling/regressing at `Lev4–5` in $\mathcal{M}_{t,\phi}$ and $\mathcal{M}_{\rm ext,NL}$) exhibit genuine resolution stalling — reinforcing [Mitman et al. 2025](https://arxiv.org/abs/2502.14025)'s call for $\ge 3$ resolutions.
5. **Inclination & length scaling.** Going from face-on ($\iota=0^\circ$) to edge-on ($\iota=90^\circ$) at $M=10^6\,M_\odot$ ($\ell_{\max}=8$) increases $\mathcal{M}_{t,\phi}$ by **1.2$\times$–11,900$\times$** across all 7 tested runs: **1.2$\times$–16$\times$** on the two precessing runs (`1215`: $1.21\times$, `0165`: $16.4\times$, where precession already mixes harmonics at $\iota=0^\circ$), **6.8$\times$** on eccentric `1360`, and **64$\times$–11,900$\times$** across the 4 quasi-circular non-precessing runs (`1107`: $64.3\times$, `1154`: $300\times$, `1110`: $4{,}509\times$, `1220`: $11{,}876\times$). On length scaling, raw mismatches on `1110`, `1415`, and `2265` are phase-saturated ($\beta_{\rm raw}\approx 0$), whereas in best-fit mismatch $\mathcal{M}_{\rm bf11} \propto N_{\rm orb}^\beta$, **both** `SXS:BBH:1415` (10–140 orb) and `SXS:BBH:2265` (10–62 orb) now show consistent steep inspiral growth: **$\beta_{\rm bf11}=2.74\pm 0.78$ (`1415`) and $3.11\pm 0.47$ (`2265`) at $M=3\times 10^5\,M_\odot$**, and **$\beta_{\rm bf11}=1.10\pm 0.43$ (`1415`) and $1.19\pm 0.33$ (`2265`) at $M=10^6\,M_\odot$**, implying an additional $3\times$–$76\times$ amplitude error growth to $10^3$ orbits (and $10\times$–$2{,}737\times$ to $10^4$ orbits) if unmitigated; by contrast, `1110` is already dominated at $N=10$ orbits by its merger-ringdown discrepancy ($\beta_{\rm bf11}=-0.03\pm 0.02$ at $10^6$, $0.32\pm 0.31$ at $3\times 10^5$).

---

## 2. Prior Literature Opened & Exact Gap Addressed

All citations below were opened and read directly via `arxiv.org/html/`:

- **LISA Consortium Waveform Working Group (2025 [2023 preprint]), [arXiv:2311.01300](https://arxiv.org/abs/2311.01300), Sec. 4.1.5** (*Living Rev. Relativ.* 28, 9): Identifies three open NR challenges for LISA — parameter coverage ($q>8, \chi>0.8, e>0$), waveform length, and LISA-sensitivity accuracy standards — noting requirements have not been fully assessed.
- **Ferguson, Jani, Laguna & Shoemaker (2021), [arXiv:2006.04272](https://arxiv.org/abs/2006.04272)** (*PRD* 104, 044037): Derived $1/\Delta > (\rho\beta)^{1/\alpha}$ (Eq. 5) from $\epsilon = (\beta^2/2)(\Delta_2^\alpha - \Delta_1^\alpha)^2$ (Eq. 4) on 3 short (~7 GW cycle) 4th-order MAYA simulations at fixed parameters without TDI response, reporting $\alpha=4$ and $\beta \approx 10^6$ ($q=1, a=0.6, \iota=0^\circ$), $10^7$ ($q=6, a=0.2, \iota=0^\circ$), $5\times 10^8$ ($q=6, a=0.2, \iota=15^\circ$), giving $M/700$–$M/1000$ at $\rho \sim 10^3$.
- **Wang, Zhao & Cao (2024), [arXiv:2401.15331](https://arxiv.org/abs/2401.15331)**: Evaluated SXS v2 waveform mismatches (~1%) against LISA/Taiji/TianQin noise curves without multi-resolution convergence, TDI, parameter optimization, bias, or improvement factors.
- **Mitman et al. (2025), [arXiv:2502.14025](https://arxiv.org/abs/2502.14025)** (*CQG* 42, 117001): Analytically showed mismatch scales as $N_{\rm orb}^2$ for small phase errors (rising from $\mathcal{O}(10^{-4})$ at ~25 orbits to $\mathcal{O}(10^{-1})$ near ~180 orbits), recommending $\ge 3$ resolutions.
- **Scheel et al. (2025), [arXiv:2505.13378](https://arxiv.org/abs/2505.13378)**: Released SXS Catalog v3 (3,756 BBH runs, median 22 orbits, max 148 orbits, median two-sphere flat-PSD difference $\Delta \sim 4\times 10^{-4}$); target wavezone truncation error of Lev $k$ is $2.17\times 10^{-4}\times 4^{-k}$.
- **Chaudhary et al. (Oct 2026), [arXiv:2610.24283](https://arxiv.org/abs/2610.24283)**: Studied SpEC inspiral errors on equal-mass non-spinning runs; adding ODE tolerance and resolution in inter-BH connecting subdomains reduced finite-radius $\Delta$ by $\sim 10^2\times$ (Table 1: e.g. Lev 4 vs 6 from $5.51\times 10^{-10}$ to $4.50\times 10^{-12}$, Lev 5 vs 6 from $1.02\times 10^{-8}$ to $1.81\times 10^{-11}$). Notes floating-point round-off, AMR glitches, high spins, high $q$, and end-to-end runs remain open.
- **Marsat (Dec 2026), [arXiv:2612.13688](https://arxiv.org/abs/2612.13688)**: Assessed waveform systematics for **aligned-spin** quasi-circular MBHBs (FD models vs `NRHybSur3dq8` + 12 TD merger-only SXS injections vs `NRHybSur3dq8` at $M=10^6, 10^7\,M_\odot$), finding few-$\sigma$ biases at $10^6\,M_\odot$ and larger biases at $10^7\,M_\odot$, plus sky-mode reversals. Did not assess NR truncation error vs resolution, precession, eccentricity, or waveform length.

**Searches conducted (through Dec 2026):** Queried web/arXiv (`site:arxiv.org` and general search) for `"numerical relativity" accuracy requirement LISA MBHB mismatch 2025 OR 2026`, `"SXS" catalog v3 resolution mismatch LISA 2025 OR 2026`, `"best-fit" residual "numerical relativity" "LISA" "MBHB" "precessing"`, `"SXS" "three resolutions" "LISA" "TDI" "mismatch"`, `"SpEC" OR "BAM" OR "MAYA" OR "RIT" OR "Einstein Toolkit" LISA resolution requirement 2024 2025 2026`, and `"Waveform inaccuracy and missing physics in LISA inference of heavy, aligned-spin black hole binaries"` (Abbondanza et al., Dec 2026 — model-to-model & eccentricity systematics, not NR truncation convergence). No published study answers the multi-resolution SXS v3 + TDI-2.0 + precessing/eccentric/long + nonlinear best-fit residual + parameter-bias improvement-factor problem.

---

## 3. Data, Decoder, LISA TDI-2.0 Model & Validation

### 3.1 Public SXS Catalog v3 Suite (18 Simulations, 66 Resolution Datasets)
All `Strain_N2.h5`, `Strain_N2.json`, and `metadata.json` files (total **282.2 MB**, CC-BY-4.0) were fetched directly from CaltechDATA (`https://data.caltech.edu/records/<id>/files/<Lev>:<file>`) via `download_sxs.py` and MD5-verified against `Strain_N2.json` (`sxs_manifest.json`). Note: `SXS:BBH:0304` (selected from v2 nonspinning query) carries antiparallel spins $\chi_{1z}=+0.50, \chi_{2z}=-0.50$ ($\chi_{\rm eff}=0$), while `SXS:BBH:1154` is pure $q=1$ nonspinning. `SXS:BBH:0165` has `reference_eccentricity: "simulation too short"` so its post-relaxation window is $424M$.

### 3.2 Pure-Python RPDMB Decoder & Exact Wigner $D$-Matrix Validation (`sxs_rpdmb.py`)
Decodes `rotating_paired_diff_multishuffle_bzip2` (`bzip2` → 64-bit `multishuffle` inverse → XOR/float-diff inverse → unit quaternion $\exp(\mathbf{v})$ → conjugate-pair inverse → exact Cayley-Klein Wigner $D$-matrix rotation $R_a = w+iz, R_b = -y+ix$ using `~frame`). Independent checks:
- $SU(2)$ group homomorphism error: $\max|D(q_1)D(q_2)-D(q_1 q_2)| = 1.237\times 10^{-15}$
- Unitarity error: $\max|DD^\dagger - I| = 8.882\times 10^{-16}$
- Exact complex spin-weight $-2$ transformation on $x$-, $y$-, $z$-rotations: $4.97\times 10^{-16}$ to $8.67\times 10^{-16}$; random 3D $|\Delta|h|| = 3.11\times 10^{-15}$
- Physical cross-check on precessing `SXS:BBH:3188` (`Lev3`): dominant $L$-axis of rotated $\ell=2$ modes matches `metadata.json`'s `reference_orbital_frequency` unit vector with dot product **`0.9999342`**, and $|\omega_{22}(t=500)|/2 = 0.014677$ vs `0.014690`.

### 3.3 LISA TDI-2.0 Response, Noise PSD, and Marsat (2026) Cross-Check (`lisa_tdi.py`)
Implements exact rigid equal-armlength ($L=2.5\times 10^9\,$m, $f_*=c/(2\pi L)=19.085\,$mHz) time-domain TDI-1.5 and TDI-2.0 $(A, E, T)$ following Eqs. (13)–(16) of [arXiv:2612.13688](https://arxiv.org/abs/2612.13688), Planck 2018 luminosity distance $d_L(z=1)=6797.436\,$Mpc, and SciRDv1 + 4-year Galactic WD foreground PSD ([Robson, Cornish & Liu 2019, arXiv:1803.01944](https://arxiv.org/abs/1803.01944); $S_{A_1}/(R_{A_1} S_n^{\rm eff}) = 1.000$ at $f \le 1\,$mHz).

**Key numerical finding (pre-TDI tapering & TDI-2.0 null guard):** Tapering $A_2(t)$ *after* TDI delays breaks the low-frequency cancellation in $X_2 = X_1 - X_{1,4L}$ and $T_2$, causing severe spectral leakage (spurious `T` SNR $>10^5$). Applying an asymmetric half-cosine taper to $h_+(t), h_\times(t)$ *before* TDI delays with $\ge 12 L$ zero-padding on both sides restores exact TDI-2.0 = TDI-1.5 agreement to 5 significant digits. Additionally, masking near-zero transfer nulls with `null_guard = 1e-2` ($|\sin(2x)|>0.01$, removing $<0.6\%$ bandwidth) eliminates pole-division artifacts seen at `1e-4` (where `1110` SNR jumped from `1233.2` to `8841.2`).

**Head-to-head cross-check against Marsat (2026, arXiv:2612.13688) Table 2** (static TDI-2.0 $A_2, E_2$, $\ell_{\max}=4$, $z=1$, SciRDv1 no-foreground):

| SXS ID | $M_{\rm det}$ [$M_\odot$] | Our TDI-2.0 $(A,E)$ | Our TDI-1.5 $(A,E)$ | Our $T_2$ | Marsat (2026) | Ratio | Our TDI-2.0 $(A,E,T)$ + 4 yr WD fg |
|---|---:|---:|---:|---:|---:|---:|---:|
| `SXS:BBH:3984` | $10^6$ | 2425.4 | 2425.4 | 18.4 | 2458.1 | **0.9867** | 2292.3 |
| `SXS:BBH:3984` | $10^7$ | 6083.4 | 6083.4 | 5.2 | 6263.7 | **0.9712** | 3605.5 |
| `SXS:BBH:2265` | $10^6$ | 2009.6 | 2009.6 | 14.6 | 2046.9 | **0.9818** | 1891.3 |
| `SXS:BBH:2265` | $10^7$ | 4805.4 | 4805.4 | 4.2 | 4850.7 | **0.9907** | 3033.7 |
| `SXS:BBH:2128` | $10^6$ | 2463.4 | 2463.5 | 23.5 | 2504.5 | **0.9836** | 2337.9 |
| `SXS:BBH:2128` | $10^7$ | 7719.1 | 7719.1 | 7.5 | 7986.4 | **0.9665** | 5402.7 |
| `SXS:BBH:2160` | $10^6$ | 2283.9 | 2284.0 | 22.6 | 2331.7 | **0.9795** | 2171.1 |
| `SXS:BBH:2160` | $10^7$ | 7409.8 | 7409.8 | 7.5 | 7640.4 | **0.9698** | 5517.8 |

All 8/8 benchmarks agree to **0.9%–3.3%** (residual offset attributable to cosmological $d_L(z=1)$ convention and exact segment boundaries in `lisabeta`). Our primary survey uses SciRDv1 + 4-year Galactic foreground (and saves `no_fg` alongside it).

### 3.4 Grid / Taper / FFT / TDI Convergence Table (Stage A, `null_guard = 1e-2`, $M=10^6\,M_\odot$)

| Sim (`Lev` pair) | `dt/M` (relied-upon `0.5` / `1.0` for `1110`, + one finer) | `SNR` | $\mathcal{M}_{t,\phi}$ | TDI-1.5 vs TDI-2.0 (`M_tphi`) |
|---|---|---:|---:|---|
| `SXS:BBH:1154` (2 vs 3) | `2.0` / `1.0` / **`0.5`** / **`0.25`** | 2374.8 / 2374.8 / **2374.7** / **2374.7** | `6.76e-4` / `6.64e-4` / **`6.39e-4`** / **`6.39e-4`** | `6.41e-4` vs `6.39e-4` (0.3%) |
| `SXS:BBH:0165` (2 vs 3) | `2.0` / `1.0` / **`0.5`** / **`0.25`** | 573.2 / 573.0 / **572.9** / **572.9** | `3.43e-4` / `5.98e-5` / **`9.83e-6`** / **`9.77e-6`** | `9.78e-6` vs `9.83e-6` (0.5%) |
| `SXS:BBH:1110` (2 vs 3) | `4.0` / `2.0` / **`1.0`** / **`0.5`** | 1227.7 / 1233.1 / **1233.2** / **1233.2** | `6.63e-2` / `6.77e-2` / **`6.79e-2`** / **`6.78e-2`** | `6.78e-2` vs `6.79e-2` (0.15%) |

(Full sweeps across `pad_factor in {1,2,4}`, `taper_left_M in {150,300,600}`, `f_min in {2e-5,5e-5,1e-4,2e-4}`, `null_guard in {2e-2,1e-2,5e-3,1e-3}`, `AE` vs `AET`, and `static` vs `orbiting` are archived in `results/grid_convergence.json`; `pad_factor`, `taper_left_M`, and `f_min` vary results by $<0.3\%$ ($<0.06\%$ on `1154`/`1110` and $0.28\%$ on `0165` `pad_factor`), and `orbiting` leaves $\mathcal{M}_{t,\phi}$ essentially unchanged on `1154`/`1110` while changing SNR due to the $60^\circ$ ecliptic tilt of the LISA plane.)

### 3.5 Exact 8D Nonlinear Optimization & 3.5PN Intrinsic Derivative Basis (`run_experiments.py`, `pn_derivatives.py`)
The 8 exact NR parameters (`lnM, lndL, tc, phi0, iota, psi, lam, beta`) require zero PN approximation and are optimized **nonlinearly** via damped Gauss-Newton / Levenberg-Marquardt on **all 390/390** level-pair/mass combinations (including `SXS:BBH:1415` at $M=10^7\,M_\odot$ with `nfft = 2^21`, removing the earlier `nfft <= 2^20` fallback). Starting candidates cover unshifted, all 8 FFT `(±dt, ±0.5*dphi + {0, pi})` combinations, raw-CV `+ {0, pi}`, and rescaled neighboring-mass solutions (`tc_new = tc_prev * M_new / M_prev`, plus `phi0 + pi`), sweeping outward from $10^6\,M_\odot$ with a reverse neighbor-propagation check. Time-shift step bounds scale with $G M_{\rm det}/c^3$, negative amplitude scale $\alpha<0$ is mapped to $\alpha>0$ via the exact polarization symmetry $\psi \to \psi + \pi/2$, and periodic angle offsets are wrapped into $(-\pi,\pi]$ for $\phi_0$ (or $(-\pi/2,\pi/2]$ for identical-component binaries `1154`, `0172`, `1357`, `1360` where $\phi_0 \to \phi_0+\pi$ is an exact particle-exchange symmetry) and $(-\pi/2,\pi/2]$ for $\psi$. To also estimate absorption into aligned intrinsic parameters $(\eta, \chi_s, \chi_a)$, we apply 3.5PN aligned-spin TaylorF2 phase derivatives (with 1.5/2.5/3.0/3.5PN spin-orbit and 2PN spin-spin terms, plus leading PN mode-amplitude derivatives $\partial_\eta \ln|h_{\ell m}|$) directly to the grouped NR harmonic modes passed through TDI-2.0. Checked against actual SXS v3 pair `SXS:BBH:1167` ($q=2, \chi=0$) $\to$ `SXS:BBH:2128` ($q=2, \chi_1=0.6, \chi_2=-0.6$) across $Mf \in [0.008, 0.025]$: relative phase error = **6.74%**.

---

## 4. Full Multi-Resolution Survey & Convergence Results

### 4.1 Top-Pair Mismatches & Biases at $M_{\rm det} = 10^6\,M_\odot$ ($z=1$, SciRDv1 + 4 yr WD fg)

| SXS ID | Category | Pair | $q$ | $\chi_{\rm eff}$ | $\chi_{1\perp}$ | $e$ | $N_{\rm orb}$ | SNR | $\mathcal{M}_{\rm raw}$ | $\mathcal{M}_{t,\phi}$ | $\mathcal{M}_{\rm ext,NL}$ | $\mathcal{M}_{\rm bf,11}$ | Max $|\Delta\theta|/\sigma$ (8D / 11D) |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0304` | `q1_ns_5lev` | 3–4 | 1.0 | 0.00 | 0.00 | 6.6e-5 | 27.5 | 2369 | 9.76e-4 | 4.36e-6 | 7.95e-8 | 5.85e-8 | 7.2 / 0.5 |
| `1154` | `q1_ns_41orb` | 2–3 | 1.0 | 0.00 | 0.00 | 5.8e-5 | 38.7 | 2375 | 1.70e-1 | 6.39e-4 | 1.27e-6 | 2.70e-7 | 90.0 / 2.6 |
| `3984` | `q1.5_ns_marsat` | 3–4 | 1.5 | 0.00 | 0.00 | 1.9e-4 | 29.0 | 2294 | 8.06e-3 | 5.54e-5 | 6.45e-8 | 5.41e-8 | 24.1 / 0.4 |
| `1167` | `q2_ns_41orb` | 2–3 | 2.0 | 0.00 | 0.00 | 3.6e-4 | 39.0 | 2156 | 3.17e-3 | 4.41e-5 | 4.54e-7 | 3.58e-7 | 20.1 / 1.0 |
| `2265` | `q3_ns_66orb` | 2–3 | 3.0 | 0.00 | 0.00 | 7.2e-5 | 64.2 | 1897 | 4.37e-1 | 1.06e-2 | 9.07e-7 | 8.96e-7 | 274.1 / 6.7 |
| `1220` | `q4_ns` | 3–4 | 4.0 | 0.00 | 0.00 | 1.1e-4 | 23.8 | 1667 | 6.51e-1 | 1.91e-2 | 4.03e-6 | 2.65e-6 | 282.9 / 3.1 |
| `1107` | `q10_ns` | 3–4 | 10.0 | 0.00 | 0.00 | 1.1e-3 | 29.0 | 1022 | 6.87e-3 | 2.40e-4 | 5.99e-7 | 5.43e-7 | 20.4 / 0.5 |
| `0172` | `q1_aligned_hi` | 3–4 | 1.0 | 0.98 | 0.00 | 7.7e-4 | 22.9 | 3029 | 1.17e-2 | 6.44e-5 | 8.35e-6 | 8.29e-6 | 33.7 / 2.5 |
| `2128` | `q2_aligned_marsat` | 3–4 | 2.0 | 0.20 | 0.00 | 1.3e-4 | 19.5 | 2337 | 3.08e-3 | 3.94e-5 | 1.76e-7 | 1.07e-7 | 17.7 / 1.0 |
| `2160` | `q3_aligned_marsat` | 3–4 | 3.0 | 0.35 | 0.00 | 2.0e-4 | 22.3 | 2171 | 2.71e-3 | 4.83e-5 | 1.20e-7 | 4.63e-8 | 21.1 / 0.7 |
| `1205` | `q1_prec` | 2–3 | 1.0 | 0.04 | 0.84 | 3.9e-4 | 16.4 | 2618 | 7.12e-2 | 4.98e-4 | 8.47e-4 | 4.74e-4 | 102.7 / 58.2 |
| `1215` | `q2_prec` | 2–3 | 2.0 | 0.28 | 0.81 | 4.0e-4 | 15.6 | 3368 | 1.99e-4 | 2.60e-6 | 3.35e-6 | 2.84e-6 | 17.4 / 13.5 |
| `2075` | `q4_prec` | 2–3 | 4.0 | 0.21 | 0.78 | 6.5e-4 | 17.2 | 1522 | 7.96e-3 | 2.22e-4 | 2.34e-4 | 1.75e-4 | 69.5 / 45.4 |
| `0165` | `q6_prec` | 2–3 | 6.0 | -0.11 | 0.90 | n/a | 0.0 | 684 | 2.72e-5 | 8.51e-6 | 4.45e-6 | 4.19e-6 | 3.7 / 2.8 |
| `1357` | `q1_ecc_0.22` | 4–5 | 1.0 | 0.00 | 0.00 | 1.8e-1 | 10.5 | 2393 | 1.27e-3 | 1.59e-5 | 8.96e-6 | 3.30e-6 | 6.9 / 8.4 |
| `1360` | `q1_ecc_0.36` | 4–5 | 1.0 | 0.00 | 0.00 | 2.7e-1 | 12.3 | 2400 | 7.55e-4 | 4.47e-5 | 4.13e-5 | 3.51e-5 | 5.9 / 7.0 |
| `1415` | `q1.5_aligned_148orb` | 2–3 | 1.5 | 0.50 | 0.00 | 1.9e-5 | 147.3 | 2619 | 1.42e+0 | 2.25e-2 | 1.17e-4 | 8.65e-5 | 959.7 / 90.1 |
| `1110` | `q7_ns_176orb` | 2–3 | 7.0 | 0.00 | 0.00 | 3.0e-4 | 174.4 | 1233 | 1.72e+0 | 6.78e-2 | 1.58e-4 | 1.36e-4 | 566.1 / 331.1 |

*(Note: on precessing `1205`, `1215`, `2075`, $\mathcal{M}_{\rm ext,NL} > \mathcal{M}_{t,\phi}$ because $\mathcal{M}_{t,\phi}$ optimizes an unphysical constant phase shift $\Delta\phi$ across all modes, whereas $\mathcal{M}_{\rm ext,NL}$ only permits physical azimuthal rotations $\phi_0$ shifting mode $m$ by $m\phi_0$. Complete $M_{\rm det} = 10^5, 3\times 10^5, 10^6, 3\times 10^6, 10^7\,M_\odot$ and all 390 exact nonlinear rows are in `results/multires_survey.json`.)*

### 4.2 Consecutive Multi-Resolution Convergence at $M_{\rm det} = 10^6\,M_\odot$

| SXS ID | Levels | Mono ($\mathcal{M}_{t,\phi}$ / $\mathcal{M}_{\rm ext,NL}$)? | $r_{t\phi}$ (amp. ratio) | Consecutive $\mathcal{M}_{t,\phi}$ | Consecutive $\mathcal{M}_{\rm ext,NL}$ | Consecutive $\mathcal{M}_{\rm bf,11}$ |
|---|---|---|---:|---|---|---|
| `0304` | `0..4` | No / **Yes** | `[6.41, 0.66, 7.43]` | `4.4e-3, 1.1e-4, 2.4e-4, 4.4e-6` | `1.3e-5, 3.0e-6, 3.2e-7, 8.0e-8` | `6.7e-6, 1.1e-6, 2.5e-7, 5.8e-8` |
| `1154` | `1..3` | Yes / Yes | `[1.70]` | `1.8e-3, 6.4e-4` | `3.2e-6, 1.3e-6` | `1.8e-6, 2.7e-7` |
| `3984` | `2..4` | Yes / Yes | `[6.10]` | `2.1e-3, 5.5e-5` | `6.4e-6, 6.5e-8` | `2.2e-6, 5.4e-8` |
| `1167` | `1..3` | Yes / Yes | `[8.21]` | `3.0e-3, 4.4e-5` | `4.3e-5, 4.5e-7` | `5.9e-6, 3.6e-7` |
| `2265` | `1..3` | Yes / Yes | `[1.03]` | `1.1e-2, 1.1e-2` | `2.4e-5, 9.1e-7` | `1.9e-5, 9.0e-7` |
| `1220` | `2..4` | No / **Yes** | `[0.03]` | `1.4e-5, 1.9e-2` | `5.7e-6, 4.0e-6` | `5.2e-6, 2.7e-6` |
| `1107` | `1..4` | Yes / Yes | `[1.86, 1.86]` | `2.9e-3, 8.3e-4, 2.4e-4` | `6.0e-6, 2.2e-6, 6.0e-7` | `5.9e-6, 1.8e-6, 5.4e-7` |
| `0172` | `1..4` | Yes / Yes | `[1.32, 2.50]` | `7.0e-4, 4.0e-4, 6.4e-5` | `7.6e-5, 2.2e-5, 8.4e-6` | `7.3e-5, 2.2e-5, 8.3e-6` |
| `2128` | `1..4` | Yes / Yes | `[2.39, 3.61]` | `3.0e-3, 5.1e-4, 3.9e-5` | `4.8e-6, 3.0e-7, 1.8e-7` | `1.1e-6, 1.3e-7, 1.1e-7` |
| `2160` | `1..4` | No / **Yes** | `[37.54, 0.52]` | `1.8e-2, 1.3e-5, 4.8e-5` | `2.3e-5, 8.3e-7, 1.2e-7` | `2.3e-6, 2.9e-7, 4.6e-8` |
| `1205` | `1..3` | Yes / Yes | `[1.74]` | `1.5e-3, 5.0e-4` | `2.6e-3, 8.5e-4` | `1.4e-3, 4.7e-4` |
| `1215` | `1..3` | Yes / Yes | `[11.09]` | `3.2e-4, 2.6e-6` | `4.3e-4, 3.3e-6` | `3.7e-4, 2.8e-6` |
| `2075` | `1..3` | Yes / Yes | `[9.54]` | `2.0e-2, 2.2e-4` | `1.8e-2, 2.3e-4` | `1.3e-2, 1.7e-4` |
| `0165` | `0..3` | Yes / Yes | `[1.39, 8.47]` | `1.2e-3, 6.1e-4, 8.5e-6` | `5.0e-4, 2.4e-4, 4.4e-6` | `4.7e-4, 2.2e-4, 4.2e-6` |
| `1357` | `1..5` | **No / No** | `[8.13, 1.71, 0.34]` | `3.6e-4, 5.4e-6, 1.8e-6, 1.6e-5` | `2.0e-4, 3.1e-6, 1.3e-6, 9.0e-6` | `6.8e-5, 1.4e-6, 7.9e-7, 3.3e-6` |
| `1360` | `1..5` | **No / No** | `[2.56, 1.45, 0.95]` | `5.5e-4, 8.4e-5, 4.0e-5, 4.5e-5` | `3.9e-4, 7.5e-5, 3.9e-5, 4.1e-5` | `1.1e-4, 6.3e-5, 3.8e-5, 3.5e-5` |
| `1415` | `1..3` | No / **Yes** | `[1.00]` | `2.2e-2, 2.2e-2` | `1.2e-3, 1.2e-4` | `1.1e-3, 8.7e-5` |
| `1110` | `0..3` | No / **Yes** | `[0.98, 1.99]` | `2.6e-1, 2.7e-1, 6.8e-2` | `1.0e-3, 3.1e-4, 1.6e-4` | `7.9e-4, 2.7e-4, 1.4e-4` |

*(With the wider $\phi_0+\pi$ and neighboring-mass starting points, `0304`, `1220`, `2160`, `1415`, and `1110` are all non-monotonic in $\mathcal{M}_{t,\phi}$ yet **strictly monotonic** in $\mathcal{M}_{\rm ext,NL}$ and $\mathcal{M}_{\rm bf,11}$ — 16/18 monotonic in $\mathcal{M}_{\rm ext,NL}$ and 17/18 in $\mathcal{M}_{\rm bf,11}$ — leaving only the eccentric `Lev4–5` pairs `1357`/`1360` genuinely stalled/regressing!)*

### 4.3 Required Improvement Factors & Finite-Difference Grid Multipliers ($\rho = 10^4$)

From `results/improvement_summary.json` (amplitude factor $F_{h,\mathrm{bf11}} = \rho\sqrt{2\mathcal{M}_{\mathrm{bf11}}}$; mismatch factor $F_{\mathcal{M}} = F_h^2$; 4th-order FD grid multiplier $N_{\rm FD}/N_0 = F_h^{1/4}$ relative to a baseline code matching current SXS v3 error at $N_0$; **note** `2610.24283` floating-point/variable-scale floors cap SpEC before arbitrary `Lev` extrapolation!):

- **Best-behaved non-precessing (20–29 orb):** `0304` ($F_h=3.4\times / 1.0\times$ at $10^6/10^7$), `3984` ($3.3\times / 0.8\times$), `2128` ($4.6\times / 7.7\times$), `2160` ($3.0\times / 20.6\times$) — `fd4x = 1.0–2.1×`.
- **Moderate/high $q$ or high aligned spin:** `1107` ($q=10$: $10.4\times / 352.9\times$, `fd4x=1.80/4.33`), `1220` ($q=4$: $23.0\times / 376.3\times$, `fd4x=2.19/4.40`), `0172` ($\chi_{\rm eff}=+0.98$: $40.7\times / 472.6\times$, `fd4x=2.53/4.66`).
- **Precessing ($\chi_{1\perp}=0.78$–$0.90$, only ~16–17 orb!):** `1205` ($308.0\times / 355.1\times$, `fd4x=4.19/4.34`), `2075` ($187.0\times / 155.7\times$, `fd4x=3.70/3.53`), `0165` ($28.9\times / 295.1\times$, `fd4x=2.32/4.14`), `1215` ($23.8\times / 40.1\times$, `fd4x=2.21/2.52`).
- **Eccentric ($q=1$):** `1357` ($e=0.18$: $25.7\times / 21.4\times$), `1360` ($e=0.27$: $83.8\times / 273.9\times$, `fd4x=3.03/4.07`).
- **Ultra-long (147–174 orb):** `1415` ($632.9\times$ at $10^5$, $131.5\times$ at $10^6$, $55.2\times$ at $10^7$; $F_{\mathrm{bias},11}=1{,}211\times / 344\times / 207\times$, `fd4x=3.39/2.73` at $10^6/10^7$), `1110` ($352.0\times$ at $10^5$, $164.8\times$ at $10^6$, **$1{,}588\times$ at $10^7$**; $F_{\mathrm{bias},11}=119\times / 2{,}685\times / 5{,}436\times$, `fd4x=3.58/6.31` at $10^6/10^7$).

Mapping to [Ferguson et al. 2021](https://arxiv.org/abs/2006.04272)'s 4th-order MAYA benchmark ($N_0 \approx M/200$ for $q=1$, $M/280$ for $q\ge 4$), achieving a further $F_h \sim 100$–$473\times$ on high-spin, precessing, or high-mass runs implies `fd4x = 3.2–4.7×` (i.e. $M/630$–$M/1{,}300$ even *before* extrapolating waveform length to $10^3$–$10^5$ orbits; for 6th/8th-order FD, $F_h^{1/6}=2.2$–$2.8\times$, $F_h^{1/8}=1.8$–$2.2\times$). Note that matching SXS v3's baseline error already requires far higher FD resolution than $M/200$, so these multipliers apply **on top of** SXS-equivalent accuracy.

---

## 5. Inclination, Higher Harmonics, Orientation MC & Length Scaling

- **Inclination & HM ablation ($M=10^6\,M_\odot$, `results/inclination_hm_ablation.json`):** At $\iota = (0^\circ, 30^\circ, 60^\circ, 90^\circ)$, $\mathcal{M}_{t,\phi}$ ($\ell_{\max}=8$) spans a **1.2$\times$–11,900$\times$** edge-on/face-on ratio across all 7 tested runs:
  - Precessing (1.2$\times$–16$\times$): `1215`: `[4.81e-6, 2.67e-6, 2.60e-6, 5.82e-6]` ($1.21\times$); `0165`: `[8.89e-7, 2.61e-6, 8.51e-6, 1.45e-5]` ($16.4\times$).
  - Eccentric (6.8$\times$): `1360` (Stage C uses `max(t_rel)` over `Lev4,Lev5` only, slightly longer than Stage B's 5-Lev common start, giving `1.19e-4` vs `4.47e-5` at $\iota=60^\circ$): `[3.01e-5, 7.15e-5, 1.19e-4, 2.05e-4]` ($6.80\times$).
  - Quasi-circular non-precessing (64$\times$–11,900$\times$): `1107`: `[5.38e-6, 7.84e-5, 2.40e-4, 3.46e-4]` ($64.3\times$); `1154`: `[4.45e-6, 7.28e-5, 6.39e-4, 1.33e-3]` ($300\times$); `1110`: `[2.20e-5, 2.11e-2, 6.78e-2, 9.92e-2]` ($4{,}509\times$, matching the omitted $\ell>2$ mismatch `9.72e-2`!); `1220`: `[2.31e-6, 5.71e-3, 1.91e-2, 2.74e-2]` ($11{,}876\times$).
- **24-draw isotropic orientation MC ($M=10^6\,M_\odot$, `results/orientation_mc.json`):** Marsat's reference angle ($\iota=60^\circ$) sits cleanly near the isotropic median across all 6 tested runs (`1154`: med `5.67e-4` [`p10=6.29e-5, p90=1.19e-3, max=1.29e-3`]; `1107`: `2.31e-4` [`7.42e-5, 3.94e-4, 4.49e-4`]; `0172`: `5.63e-5` [`5.73e-6, 1.44e-4, 1.51e-4`]; `1215`: `5.88e-6` [`3.35e-6, 8.20e-6, 1.02e-5`]; `0165`: `3.24e-6` [`1.32e-6, 1.08e-5, 1.47e-5`]; `1360`: `1.11e-4` [`5.38e-5, 2.10e-4, 5.64e-4`]). Worst-case orientations raise $\mathcal{M}_{t,\phi}$ by $1.7\times$–$5.1\times$ above the median ($1.3\times$–$2.3\times$ in $F_h$).
- **Waveform-length scaling (`results/length_scaling.json`):** Raw/flat mismatches on `1110`, `1415`, and `2265` are phase-saturated ($\beta_{\rm raw}\approx 0$), masking the $N_{\rm orb}^2$ law of [Mitman et al. 2025](https://arxiv.org/abs/2502.14025). After proper multi-start 8D nonlinear optimization, **both** `SXS:BBH:1415` ($q=1.5, \chi_{\rm eff}=0.5$, 10–140 orbits) and `SXS:BBH:2265` ($q=3$, 10–62 orbits) exhibit steep, mutually consistent best-fit growth with $N_{\rm orb}$, whereas `SXS:BBH:1110` ($q=7$, 10–170 orbits) is dominated by its late-inspiral/merger-ringdown residual already at $N=10$ orbits:
  - `SXS:BBH:1415` ($M=3\times 10^5\,M_\odot$): $\mathcal{M}_{\rm bf11} = $ `4.86e-7 → 3.14e-7 → 5.83e-7 → 1.70e-6 → 1.21e-4 → 4.63e-4` ($\beta_{\rm bf11} = 2.74\pm 0.78$, $\beta_{\rm ext}=2.95\pm 0.84$; amp. growth $14.8\times$ to $10^3$ orb, $348\times$ to $10^4$ orb).
  - `SXS:BBH:1415` ($M=10^6\,M_\odot$): $\mathcal{M}_{\rm bf11} = $ `1.14e-6 → 1.14e-6 → 1.14e-6 → 1.16e-6 → 7.15e-6 → 2.95e-5` ($\beta_{\rm bf11} = 1.10\pm 0.43$, $\beta_{\rm ext}=1.31\pm 0.50$; amp. growth $3.0\times$ to $10^3$ orb, $10.4\times$ to $10^4$ orb).
  - `SXS:BBH:2265` ($M=3\times 10^5\,M_\odot$): $\mathcal{M}_{\rm bf11} = $ `7.65e-8 → 2.03e-7 → 2.54e-6 → 4.26e-6 → 2.73e-5` ($\beta_{\rm bf11} = 3.11\pm 0.47$, $\beta_{\rm ext}=2.70\pm 0.28$; amp. growth $75.9\times$ to $10^3$ orb, $2{,}737\times$ to $10^4$ orb).
  - `SXS:BBH:2265` ($M=10^6\,M_\odot$): $\mathcal{M}_{\rm bf11} = $ `8.59e-8 → 7.03e-8 → 2.05e-7 → 3.81e-7 → 7.03e-7` ($\beta_{\rm bf11} = 1.19\pm 0.33$, $\beta_{\rm ext}=1.14\pm 0.27$; amp. growth $5.2\times$ to $10^3$ orb, $20.7\times$ to $10^4$ orb).
  - `SXS:BBH:1110`: $\beta_{\rm bf11} = 0.32\pm 0.31$ at $3\times 10^5\,M_\odot$ (`4.46e-5 → 8.97e-5`) and $-0.03\pm 0.02$ at $10^6\,M_\odot$ (`1.50e-4 → 1.35e-4`).

---

## 6. Weakest Steps, Limitations & What Remains Open

1. **Missing precessing intrinsic parameters in the 11D projection:** Our 11D tangent space optimizes all 8 exact NR parameters plus 3 aligned-spin PN parameters $(\eta, \chi_s, \chi_a)$, omitting the 4 in-plane spin parameters $(\chi_{1\perp}, \chi_{2\perp}, \phi_1, \phi_2)$. On `1205`, `1215`, `2075`, `0165`, some fraction of $\mathcal{M}_{\rm bf,11}$ could be absorbed into biased precessing spins (at the cost of larger spin bias). Full 15D precessing NR-surrogate/Bayesian PE injections on multi-resolution precessing SXS waveforms remain open.
2. **Truncation difference vs absolute error & non-monotonicity:** Comparing `Lev_{max-1}` vs `Lev_{max}` measures the difference between the two finest resolutions (an upper-bound proxy for `Lev_{max}` error when converging monotonically, as in 16/18 runs in $\mathcal{M}_{\rm ext,NL}$ and 11/18 in $\mathcal{M}_{t,\phi}$), not guaranteed absolute error against $\infty$ when runs stall (`1357`, `1360`).
3. **Other error sources excluded:** Extrapolation radius / CCE (`Strain_N2` vs CCE), junk radiation, BMS frame fixing, PN-NR hybridization errors (critical for $10^3$–$10^5$ orbits!), unequal/flexing LISA armlengths, and multi-source global-fit residuals (PC-016207) are not included.
4. **Length extrapolation uncertainty:** Only 3 long runs (62–174 orbits) are available, and `1415` exhibits a steep turn-on beyond 60 orbits; extrapolating $\beta=1.1$–$3.1$ by $1$–$3$ decades to $10^3$–$10^5$ orbits carries large systematic uncertainty.
5. **High mass ratio ($q>10$) and extreme eccentricity ($e>0.3$):** Not covered by public 3+-Lev SXS v3 runs retrieved here.

---

## 7. Files & Exact Reproduction Command

- `README.md` — concise summary of revised results, scope, and file index
- `download_sxs.py` — downloads & MD5-verifies all 18 SXS v3 simulations (66 `Lev` datasets, 282.2 MB) from CaltechDATA
- `sxs_manifest.json` — CaltechDATA record IDs, MD5 checksums, metadata
- `sxs_rpdmb.py` — pure-Python RPDMB decoder + exact Wigner $D$-matrix rotation
- `lisa_tdi.py` — TDI-1.5/2.0 $(A,E,T)$ response + SciRDv1 + 4 yr WD foreground PSD
- `pn_derivatives.py` — 3.5PN aligned-spin phase + mode-amplitude derivatives
- `run_experiments.py` — Stages A–F analysis engine (all 390/390 rows exact nonlinear 8D optimization + Stage D multi-start)
- `make_figures.py` — generates `figures/fig1..fig5.png`
- `results/*.json` — `marsat_benchmark.json`, `grid_convergence.json`, `multires_survey.json`, `multires_convergence.json`, `inclination_hm_ablation.json`, `length_scaling.json`, `orientation_mc.json`, `improvement_summary.json`
- `figures/fig1..fig5.png` — summary plots
- `reproduce.sh` — full end-to-end reproduction script

```bash
bash reproduce.sh
```
