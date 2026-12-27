# Breaking the Lyman-Continuum Escape vs. Recent-Quenching Degeneracy via Rest-UV Stellar Absorption (PC-010936)

## Executive Summary

**Answer (`verdict = result`, scoped to matched Starburst99/BPASS stellar-population models, picket-fence LyC escape, step/burst SFHs, and the Jakobsen et al. 2022 Table 4 & Figs. 5–13 JWST/NIRSpec noise and filter-throughput model).**
Comparing the **full pixel-level JWST/NIRSpec PRISM spectrum** against **filter-specific G140M and G140H rest-UV stellar absorption** at matched exposure time narrows and sharpens our original forecast into five quantitative results:

1. **Full pixel-level PRISM already separates our $z=6$–$8.5$ ongoing leakers from summary-matched recent-quenching impostors and is full-rank at $z=8.5$ (retiring the legacy summary-observable `AUC = 0.635` and $z=8.5$ rank-deficiency claims):**
   - Compressing PRISM to 3–4 summary observables ($\beta_{\rm UV}$, Balmer break, $\mathrm{EW}(\mathrm{H}\beta)$, $\mathrm{EW}(\mathrm{H}\alpha)$) discarded most of the continuum information and caused both the earlier `AUC = 0.635` failure at $z=6$ and strict rank deficiency (`INF`) at $z=8.5$.
   - Modeling the full pixel-level PRISM spectrum ($\lambda_{\rm rest} \ge 1300\,\mathrm{\AA}$, matching `2507.01096`'s DLA/Ly$\alpha$ mask; `312` pixels at $z=6$, `344` at $z=8.5$, with exact Jakobsen et al. 2022 Fig. 5 $R_{\rm PRISM}(\lambda)$, Case B Balmer lines $\mathrm{H}\alpha\text{--}\mathrm{H}\epsilon$, nebular+stellar continuum, explicit per-pixel noise floors $\sigma_{\rm floor}\in\{0\%,2\%,5\%,10\%\}$, and analytically marginalized multiplicative flux-calibration polynomials), **full PRISM is full-rank at $z=8.5$ across every noise/calibration model**: at $m_{\rm AB}=25$, $t=5.22\text{ h}$ (matched to `G140M/F100LP` $\mathrm{SNR}_{\rm FWHM}=10$ at $1500\,\mathrm{\AA}$), Fisher $\sigma(f_{\rm esc})$ for `A1_z85_Z02` is **`0.0138`** (`0%` floor / amplitude-only), **`0.0485`** (fiducial `5%` floor / `5%` quadratic calibration prior), **`0.2293`** (`5%` floor / unconstrained quadratic `free_quad`), and **`0.0935`** (`10%` floor / `10%` cal).
   - For the fiducial $z=6$, $Z=0.2\,Z_\odot$ ongoing leaker (`A1`: $f_{\rm esc}=0.55, E(B-V)=0.02$) versus the earlier 4-summary-matched $f_{\rm esc}=0$ impostor (`AdvImp_sum`: $t_q=20\text{ Myr}$, $D=5\times$, $Z=0.1\,Z_\odot$, $E(B-V)=0$, $\chi^2_{\rm sum}=0.237$), at $m_{\rm AB}=25$ and matched exposure time **`t = 4.77 h`** (`PRISM SNR_pix@1500 = 57.7`), full PRISM achieves exact 5D Bayes-factor separation **`AUC = 1.000`** (`0%/amp`, $\chi^2=969.1$), **`1.000`** (`2%/5%`, $\mathrm{TPR}=0.98$, $\chi^2=64.7$), **`0.999`** (fiducial `5%/5%`, $\mathrm{TPR}=0.82$, $\mathrm{FPR}=0.00$ at $B_{12}>100$, $\chi^2=20.9$ [`16.2` even with smeared UV absorption removed]), **`0.986`** (`5%/free_quad`, $\mathrm{TPR}=0.29$, $\chi^2=18.5$), and **`0.968`** (`10%/10%`, $\mathrm{TPR}=0.09$, $\chi^2=5.9$). This is **comparable to or better than equal-time standalone `G140M/F070LP`** (UV-only $\Delta\chi^2=6.74$, $\mathrm{AUC}_{\rm NP}=0.967$, $\mathrm{AUC}_{B_{\rm ong}}=0.891$). The same holds at $z=8.5$ ($t=5.22\text{ h}$: full PRISM `AUC = 0.968–1.000` vs. standalone `G140M/F100LP` UV-only $\Delta\chi^2=7.04$, $\mathrm{AUC}_{\rm NP}=0.970$, $\mathrm{AUC}_{B_{\rm ong}}=0.901$). Full PRISM breaks `AdvImp_sum` because the full continuum resolves the +10–12% UV-to-optical flux excess and the ~9% notch across 3500–4250 Å separating the nebular 3646 Å Balmer jump from the stellar Balmer break (Fig. 1, top right).

2. **Narrowed operating window where rest-UV G140M genuinely improves over full PRISM:**
   - Full PRISM eliminates $t_q=20\text{ Myr}$ impostors and shifts the true worst-case $f_{\rm esc}=0$ full-PRISM impostor to **very recent mild quenching**: **`AdvImp_PRISM`** ($t_q=6\text{ Myr}$, $D=3\times$, $Z=0.2\,Z_\odot$, $E(B-V)=0$; $\chi^2_{\rm PRISM}=8.6$ at `5%/5%`, `2.9` at `5%/free_quad`, `2.4` at `10%/10%`).
   - Because PRISM rapidly saturates at its systematic per-pixel noise floor and flux-calibration uncertainty (going from `2.2 h` to `12.2 h` PRISM barely moves AUC on `AdvImp_PRISM`: `0.975 -> 0.985` at `5%/5%`, `0.944 -> 0.967` at `5%/free_quad`, `0.883 -> 0.886` at `10%/10%`), whereas continuum-normalized G140M is detector-noise limited and scales linearly with exposure time, **rest-UV G140M follow-up outperforms deeper PRISM once PRISM is calibration- or floor-limited**:
     - At $z=6, m_{\rm AB}=25$ (`A1` vs. `AdvImp_PRISM`), **`2.2 h PRISM + 10 h G140M/F070LP` outperforms `12.2 h PRISM`** under `5%/free_quad` (**`AUC = 0.990, TPR = 0.73`** vs. `0.967, 0.37`) and under `10%/10%` (**`AUC = 0.985, TPR = 0.67`** vs. `0.886, 0.08`), and lifts `5%/5%` from `AUC = 0.985 (TPR = 0.79)` to **`0.996 (TPR = 0.90)`**.
     - At $z=8.5, m_{\rm AB}=25, 10\text{ h}$ (`A1` vs. `AdvImp_PRISM`), adding `G140M/F100LP` raises `5%/free_quad` from `AUC = 0.952 (TPR = 0.45)` to **`0.989 (TPR = 0.77)`** and `10%/10%` from `0.890 (0.12)` to **`0.972 (0.61)`**.
     - At ultra-low metallicity **$Z=0.05\,Z_\odot$** ($z=6, 10\text{ h}$), weaker stellar winds limit both modes (`PRISM 5%/5%` `AUC = 0.897, TPR = 0.40` $\to$ `+G140M/F070LP` `0.914, 0.53`; `5%/free_quad` `0.801 -> 0.846`).
   - **Independent BPASS v2.2.1 (`imf_chab300`, binary) full-PRISM + `G140M/F070LP` cross-check** ($z=6, m_{\rm AB}=25, 10\text{ h}$) confirms the same behavior: under calibration-free PRISM (`5%/free_quad`), `A1` has $\ln B_{12}=+3.65$ (below $B_{12}=100$) and jumps to **`+12.97`** with `G140M/F070LP`, while `AdvImp_PRISM` drops from `-0.97` to **`-2.29`**.

3. **Explicit Jakobsen et al. (2022, Table 4 & Figs. 5–13) G140M/G140H filter settings, throughput, and recomputed exposure times:**
   - At $z=6$, rest $1225\text{--}1980\,\mathrm{\AA}$ maps to observed $0.858\text{--}1.386\,\mu\text{m}$, straddling two NIRSpec filters (`Jakobsen et al. 2022`, Table 4):
     - **Primary single-filter $z=6$, `G140M/F070LP`** ($0.70\text{--}1.26\,\mu\text{m} \to$ rest $1000\text{--}1800\,\mathrm{\AA}$; retains N V $\lambda 1240$, C III $\lambda 1247$, O V $\lambda 1371$, Si IV $\lambda 1400$, C IV $\lambda 1550$, He II $\lambda 1640$; **loses Fe III $\lambda 1950$**): $\mathrm{PCE} = 0.447$ ($R=749$) at $1500\,\mathrm{\AA}$, $\mathrm{PCE} = 0.518$ ($R=774$) at C IV $1550\,\mathrm{\AA}$, but steeply declining $\mathrm{PCE} = 0.221$ ($R=619$) at N V $1240\,\mathrm{\AA}$ ($0.868\,\mu\text{m}$). At $m_{\rm AB}=25.0$ (3-shutter nod; master-sky in parentheses), $\mathrm{SNR}_{\rm FWHM}=10$ requires **`4.77 h` (`3.37 h`)** at $1500\,\mathrm{\AA}$, **`3.92 h` (`2.78 h`)** at C IV $1550\,\mathrm{\AA}$, and **`12.18 h` (`8.44 h`)** at N V $1240\,\mathrm{\AA}$. Consequently, **C IV 1550 ($\Delta\chi^2=6.69$ at 10 h) overtakes N V 1240 ($\Delta\chi^2=2.83$)** in the true filter-weighted budget!
     - **Alternative single-filter $z=6$, `G140M/F100LP`** ($0.98\text{--}1.88\,\mu\text{m} \to$ rest $1400\text{--}2686\,\mathrm{\AA}$; **loses N V 1240, C III 1247, Si III 1298, Fe V 1355, O V 1371**, retains C IV 1550 & Fe III 1950): $\mathrm{PCE}=0.472$ at $1500\,\mathrm{\AA}$, requiring **`4.37 h` (`3.09 h`)** at $m_{\rm AB}=25.0$; 10 h $\Delta\chi^2 = 11.64$ vs. `14.13` for `F070LP` on `AdvImp_sum` (`6.85` vs. `6.53` on `AdvImp_PRISM`).
     - **Dual-filter $z=6$, `G140M/F070LP + G140M/F100LP`** (full uncontaminated $1225\text{--}1980\,\mathrm{\AA}$): requires **`9.14 h` (`6.46 h`)** at $m_{\rm AB}=25.0$ for equal per-filter $\mathrm{SNR}_{\rm FWHM}=10$ at $1500\,\mathrm{\AA}$; splitting 10 h (`5h+5h`) yields $\Delta\chi^2=12.88$ (slightly below single-filter `F070LP`).
     - **Single-filter $z=8.5$, `G140M/F100LP`** ($0.98\text{--}1.88\,\mu\text{m} \to$ rest $1032\text{--}1979\,\mathrm{\AA}$): covers the **entire** DLA-masked $1300\text{--}1980\,\mathrm{\AA}$ window in one setting ($\mathrm{PCE}=0.543$, $R=1016$ at $1500\,\mathrm{\AA}$), requiring **`5.22 h` (`3.68 h`)** at $m_{\rm AB}=25.0$ and **`699 h` (`469 h`)** for `JADES-GS8-RL-1` ($m_{\rm AB}=27.72$), versus **`34.06 h` / `4,865 h`** in `G140H/F100LP` ($R=2741$, $\mathrm{PCE}=0.506$, which also suffers a $\sim 0.037\,\mu\text{m}$ NRS1–NRS2 detector gap).
     - **Updated fixed-time `G140M` vs. `G140H` advantage:** With exact filter-specific $R(\lambda)$ and $\mathrm{PCE}(\lambda)$ at $m_{\rm AB}=25, t=10\text{ h}$, **`G140M` still beats `G140H` by `1.28–1.42×` in $\Delta\chi^2$** (`14.13/10.85 = 1.30×` for $z=6$ `F070LP` `origAdv`, `1.42×` `prismAdv`; `13.49/10.52 = 1.28×` for $z=8.5$ `F100LP` `origAdv`, `1.33×` `prismAdv`) — narrowed from the earlier flat-$R$/flat-PCE `2.33×` estimate because `G140M` has true $R(1.05\,\mu\text{m})=749$ (vs. nominal 1000) and `PCE_H/PCE_M = 0.93–0.96`.
     - **Real target feasibility:** Brightest `2507.01096` Table 4 candidate `abell2744-2756_110003` ($z=5.67, m_{\rm AB}=24.00$) needs `G140M/F070LP` **`0.89 h` (`0.67 h`)** at $1500\,\mathrm{\AA}$ (**`2.16 h`** at N V 1240) for $\mathrm{SNR}_{\rm FWHM}=10$; `capers-6368_24063` ($z=6.03, m_{\rm AB}=24.79$) needs **`3.32 h`** at $1500\,\mathrm{\AA}$ (**`8.41 h`** at N V 1240); faint candidates ($m_{\rm AB}\gtrsim 26.6$) and `JADES-GS8-RL-1` ($m_{\rm AB}=27.72$) remain out of reach (`175–699 h` for $\mathrm{SNR}=5\text{--}10$ in `G140M/F100LP`) without strong lensing magnification ($\mu\gtrsim 5\text{--}10$) or 39 m ELT-class apertures.

4. **Remnant leakers (e.g., `JADES-GS8-RL-1`, `2501.09070`) cannot be confirmed as leakers by either full PRISM or rest-UV stellar absorption alone:**
   - For **`A5_RL1`** ($z=8.5$, burst $t_{\rm form}=70\text{ Myr}$, $t_q=30\text{ Myr}$, $D=1000$, $Z=0.05\,Z_\odot$, $f_{\rm esc}=0.50$), both full PRISM and gratings lock onto the quenched SFH ($P(Q)=1.00$) but leave $f_{\rm esc}$ completely unconstrained: full-PRISM Fisher $\sigma(f_{\rm esc}) = 8.51$ (`0%/amp`), `17.48` (`5%/5%`, `+G140M = 16.25`), `30.99` (`10%/10%`); at $10\text{ h}$ ($m_{\rm AB}=25$) 5D MC gives `AUC = 0.584–0.635` and **`TPR = 0.000`** with or without `G140M/F100LP` (UV-only $\Delta\chi^2 = 0.000$). At the real `JADES-GS8-RL-1` parameters ($z=8.5, m_{\rm AB}=27.72, t=2.2\text{ h}$), BPASS v2.2.1 full PRISM also fails to distinguish $f_{\rm esc}=0.50$ from $f_{\rm esc}=0$ (raw $\Delta\chi^2 = 0.052$; $\ln B_{12}=+1.53$ vs. $+1.40$). Only directly coupling to saturated ISM covering fractions ($C_f = 1 - f_{\rm esc}$) breaks the remnant-leaker degeneracy ($\ln B_{12}=+390.81, f_{\rm esc}=0.473\pm 0.033$).

5. **Astrophysical SPS model mismatch dominates over photon noise in BOTH full PRISM and gratings:**
   - Fitting a **BPASS v2.2.1 binary `A1` leaker ($f_{\rm esc}=0.55$) with SB99 single-star templates** produces a catastrophic false negative in **both** full PRISM ($\langle f_{\rm esc}\rangle = 0.0003$, $\ln B_{12}=-8.14$, $\chi^2=103.7$) and gratings ($0.005$, $\ln B_{12}=-5.24$, $\chi^2=1764.6$).
   - Fitting a **BPASS binary quenched impostor ($t_q=10\text{ Myr}, D=10, f_{\rm esc}=0$) with SB99 full PRISM** produces a false positive ($\langle f_{\rm esc}\rangle = 0.470$, $\ln B_{12}=+4.29$, $\chi^2=48.1$), and fitting a **single-star (`BPASS sin`) impostor with binary (`BPASS bin`) grating templates** produces a stealthy false positive ($\langle f_{\rm esc}\rangle = 0.466$, $\ln B_{12}=+3.53$, good $\chi^2=9.5$).

---

## 1. Literature Triage & Prior Work (Verified Opened Sources)

Every paper cited below was downloaded and read directly (no unread references):

| Paper | arXiv / Venue | Locator Read | Key Contribution & Why PC-010936 Remained Open |
|---|---|---|---|
| Giovinazzo et al. (2025/2026) | `arXiv:2507.01096v1` (A&A 707, A352) | Secs. 3.1–3.3, Table 2, Sec. 7.2, Sec. 8, App. A Table 4 | Fits 1,428 DJA NIRSpec/PRISM spectra ($5<z<10$) with BPASS v2.2.1 + picket-fence Bagpipes (masking $\lambda_r<1300\,\mathrm{\AA}$); flags 71 high-confidence leakers ($B_{12}>100$, from 74 before visual inspection). Explicitly leaves the SFH vs. $f_{\rm esc}$ degeneracy open to higher-resolution rest-UV stellar absorption lines (Sec. 8). |
| Baker et al. (2025) | `arXiv:2501.09070v2` (A&A 697, A90) | Abstract, Sec. 2, Sec. 3.2–3.3, Sec. 6, Table 2 | Discovers remnant-leaker candidate `JADES-GS8-RL-1` ($z=8.5$, $M_\star=10^{8.9}\,M_\odot$, $r_e=240\text{ pc}$, 2.2 h PRISM, $\mathrm{F150W}=29.59\pm2.91\text{ nJy}\Rightarrow m_{\rm AB}=27.72$, $\beta_{\rm UV}=-2.8\pm0.2$, Balmer break $1.14\pm1.18$, $t_{\rm form}\approx 70\text{ Myr}$, $t_{\rm quench}\approx 30\text{ Myr}$, $f_{\rm esc}=0.5^{+0.3}_{-0.2}$ [Prospector] / $0.2^{+0.5}_{-0.1}$ [$\beta_{\rm UV}$]). No rest-UV grating diagnostics. |
| Giovinazzo et al. (2026) | `arXiv:2607.22834v1` | Abstract, Discussion on remnant leakers | Extends `2507.01096` to the cosmic ionizing emissivity budget at $z=5\text{--}10$; explicitly notes remnant leakers (Katz et al. 2023) without testing rest-UV stellar absorption. |
| Binggeli et al. (2018) | `arXiv:1804.08932v2` (MNRAS 479, 368) | Abstract, Sec. 5 | Mock JWST/NIRCam+MIRI+low-res NIRSpec LDA test; statistically flags $10\text{--}100\times$ SFR drops over $50\text{--}100\text{ Myr}$ ($\gtrsim 85\%$ success), flags dust-law slope uncertainty. No rest-UV stellar absorption lines. |
| Chisholm et al. (2019) | `arXiv:1905.04314` (MNRAS 488, 3539) | Sec. IV, Table 1, Sec. IV.2 | Classifies rest-FUV stellar wind (N V, O V, Si IV, C IV, He II) and photospheric (C III 1247, Si III 1295–1299, Fe V, S V 1502, Fe IV, Fe III) age windows in Starburst99 & BPASS at low-$z$ and $z\sim 2$ MegaSaura. Does not model joint $(t_{\rm quench}, D, f_{\rm esc})$ EoR separability or JWST/ELT SNR limits. |
| Leitherer et al. (2010) | `arXiv:1006.5624` (ApJS 189, 309) | Abstract, STScI `README.txt` | WM-Basic theoretical UV line library (86 models $\times$ 5 metallicities $0.05\text{--}2\,Z_\odot$, $900\text{--}3000\,\mathrm{\AA}$, $\lambda/\Delta\lambda=3860$, $\Delta v=77.6\text{ km s}^{-1}$). |
| Katz et al. (2023) | `arXiv:2210.09156v1` (MNRAS 519, 1) | Abstract, Sec. 1 | SPHINX$^{20}$ defines bursty ($\mathrm{SFR}_{10}>\mathrm{SFR}_{100}$) vs. remnant ($\mathrm{SFR}_{10}<\mathrm{SFR}_{100}$) leakers; proposes `[C II]` $158\,\mu\text{m}$ deficits, not rest-UV stellar absorption. |
| THESAN-ZOOM (2026) | `arXiv:2610.30265` | Abstract, hits on `Giovinazzo`/`2507.01096`/`remnant` | Finds $\sim 16\text{ Myr}$ delayed rise between $\mathrm{SFR}_{10}/\mathrm{SFR}_{100}$ and $f_{\rm esc}^{\rm LyC}$ in 13 zoom haloes ($z>3$); cites `2507.01096`; does not test rest-UV stellar absorption. |
| Waz Arc (2025) | `arXiv:2512.02000` | Abstract, Sec. I | Lensed $z=5.04$ dusty ($E(B-V)=0.44$) post-starburst galaxy observed with NIRSpec/IFS; detects rest-optical Balmer and Mg II stellar absorption, not rest-UV O/B wind $f_{\rm esc}$ degeneracy breaking. |
| Jakobsen et al. (2022) | `arXiv:2202.03305` (A&A 661, A80) | Secs. 2.4, 3.3, Table 4, Figs. 5, 7–9, 11, 13, App. A.1 Tables A.1–A.4 | Official JWST/NIRSpec baseline filter/disperser wavelength bands, $R(\lambda)$, $\mathrm{PCE}(\lambda)$, $s_P(\lambda)$, $s_E(\lambda)$, and IRS$^2$ SNR model used verbatim in `exposure_time.py` and `full_prism_grating.py`. |
| Blue Jay Survey (2025) | `arXiv:2510.11775` | Abstract, Table 2 context | Deep NIRSpec G140M (13 h), G235M (3.2 h), G395M (1.6 h) rest-optical continuum survey at cosmic noon (independent sanity benchmark on G140M depth). |

*(Note: Zenodo returned HTTP 403 anti-bot challenge and was skipped entirely. STScI Starburst99 v7.0.1 and Warwick BPASS-in-Browser API served public data cleanly with HTTP 200 and zero authentication.)*

---

## 2. Real SPS Spectral Synthesis, Full-PRISM Forward Model & Filter-Specific Noise Budget

### 2.1 Dual Real SPS Libraries (Zero Cartoon Line Profiles)

1. **Starburst99 v7.0.1 WM-Basic + PoWR + Lejeune (`sb99_synth.py`):**
   - Downloaded directly from `https://massivestars.stsci.edu/starburst99/src/galaxy.tar.gz` (SHA-256 recorded in [sb99_sha256.txt](file://data/sb99_sha256.txt): `2231a62a1a7a11d3d90cdeb2acce2d05a3bf54680348e1db0334c5a093b5e5b1`) plus `Standard.zip` (bundled Solaris SPARC binary deleted and never executed).
   - Pure-Python isochrone synthesis (EEP-aligned mass interpolation, Kroupa IMF $\alpha=1.3,2.3$ on $[0.1,0.5,100]\,M_\odot$, `n_sub=16`) matching Starburst99's `galaxy.f` atmosphere selection: WM-Basic expanding-atmosphere non-LTE UV spectra ($900\text{--}2998.4\,\mathrm{\AA}$, $\lambda/\Delta\lambda = 3860$, $\Delta v = 77.6\text{ km s}^{-1}$), PoWR WN/WC Wolf-Rayet spectra, Lejeune `lcb97` broadband continua, and Pauldrach `WMbasic_OB` for $Q(\mathrm{H}^0)$, producing 11 SSP cubes across 113 ages ($0.5\text{--}200\text{ Myr}$: Geneva standard $Z=0.001\text{--}0.040$, plus rotating/non-rotating `Z0020v00/v40`, `Z0140v00/v40`, and `m13` wind variants).

   **Validation against STScI official `standard.ifaspec`, `standard.quanta`, and `standard.ewidth` (`Z0140v00`, $10^6\,M_\odot$ burst; `dlogL_1500^tot` includes nebular continuum):**

   | Age [Myr] | $\Delta\log_{10} Q(\mathrm{H}^0)$ | $\Delta\log_{10} L_{1500}^{\rm tot}$ (1499.89 Å) | RMS(norm, 1230–1800 Å) | RMS C IV | RMS N V | RMS Si IV | $\mathrm{EW}(\mathrm{H}\alpha)$ my / std [Å] | $\mathrm{EW}(\mathrm{H}\beta)$ my / std [Å] |
   |---:|---:|---:|---:|---:|---:|---:|---:|---:|
   | 2.01 | $+0.023$ | $+0.005$ | 0.0187 | 0.0530 | 0.0262 | 0.0146 | 2423.1 / 2415.5 | 399.7 / 380.2 |
   | 4.01 | $-0.152$ | $+0.017$ | 0.0247 | 0.0396 | 0.0384 | 0.0363 | 290.0 / 704.7* | 53.1 / 99.3* |
   | 6.01 | $-0.076$ | $+0.009$ | 0.0116 | 0.0138 | 0.0208 | 0.0168 | 61.7 / 84.1 | 10.6 / 14.2 |
   | 8.01 | $+0.049$ | — | 0.0058 | 0.0095 | 0.0094 | 0.0080 | — | — |
   | 10.01 | $+0.055$ | $+0.020$ | 0.0068 | 0.0087 | 0.0218 | 0.0068 | 10.3 / 10.4 | 2.3 / 2.2 |
   | 20.01 | $+0.039$ | — | 0.0136 | 0.0191 | 0.0161 | 0.0101 | — | — |
   | 30.01 | $+0.009$ | — | 0.0165 | 0.0174 | 0.0280 | 0.0145 | — | — |
   | 40.01 | $-0.002$ | — | 0.0096 | 0.0181 | 0.0104 | 0.0083 | — | — |

   *\*Peak WR phase at 4 Myr where nearest-neighbor PoWR differs from interpolated CMFGEN WR models; outside 4 Myr, $\Delta\log Q(\mathrm{H}^0) \le 0.076$ dex and total $L_{1500}$ agrees to 1.1–4.7%.*

2. **BPASS v2.2.1 & v2.3 (`fetch_bpass_fast.py`, bundled in `data/bpass_fast/` with SHA-256 [manifest.json](file://data/bpass_fast/manifest.json); CC BY-NC 4.0):**
   - 14 SSP populations (18 ages $1\text{--}501\text{ Myr}$, native $1\,\mathrm{\AA}$ sampling $\Rightarrow R_{\rm nat}\approx 1500$ at $1500\,\mathrm{\AA}$): fiducial `v2.2.1 imf_chab300 bin` ($Z\in\{10^{-4},0.001,0.002,0.004,0.008,0.020\}$), plus `sin`, `imf_chab100`, and `v2.3` $[\alpha/\mathrm{Fe}]=0.0, +0.4$. Binary mass transfer boosts $\log_{10} Q(\mathrm{H}^0)$ at $10\text{ Myr}$ (`z004`) by `+0.72 dex` ($5.2\times$) over single stars.

### 2.2 Picket-Fence + Nebular + Full Pixel-Level PRISM & Filter-Grating Forward Models (`uv_fesc_engine.py`, `full_prism_grating.py`)

Matching Giovinazzo et al. (`2507.01096`, Sec. 3.1; Zackrisson et al. 2013), let $L_\lambda^{\rm neb,0} = Q(\mathrm{H}^0)\,\ell_\lambda^{\rm neb}(T_e=1.5\times 10^4\text{ K}, n_e=100\text{ cm}^{-3})$ be the Osterbrock & Ferland (2006) H I + He I free-free, free-bound ($n\ge 2$), and Nussbaumer & Schmutz (1984) two-photon nebular continuum, plus Case B Balmer lines ($\mathrm{H}\alpha, \mathrm{H}\beta, \mathrm{H}\gamma, \mathrm{H}\delta, \mathrm{H}\epsilon$ with Storey & Hummer 1995 ratios $2.79, 1.00, 0.472, 0.262, 0.161$ and $L(\mathrm{H}\beta)/Q(\mathrm{H}^0) = 4.78\times 10^{-13}(T_e/10^4\text{ K})^{-0.05}\text{ erg photon}^{-1}$). The emergent spectrum is:
$$L_\lambda^{\rm obs} = f_{\rm esc}\,L_\lambda^\star + (1 - f_{\rm esc})\,(L_\lambda^\star + L_\lambda^{\rm neb,0})\,10^{-0.4 E(B-V) k(\lambda)}.$$

- **SFH:** `step` mode has constant SFR $= 1$ over lookback $(t_{\rm quench}, t_{\rm form}=100\text{ Myr}]$ and $1/D$ over $[0, t_{\rm quench}]$; `burst` mode (for `JADES-GS8-RL-1`) forms stars over $[t_{\rm quench}, t_{\rm form}=70\text{ Myr}]$ and drops by $D=1000$ for $t \le t_{\rm quench}=30\text{ Myr}$.
- **Full pixel-level PRISM likelihood (`FullPrismGrid` in `full_prism_grating.py`):**
  - Wavelength grid spans observed $\lambda_{\rm obs}\in [\lambda_{\rm rest,min}(1+z), 5.30\,\mu\text{m}]$ with $\lambda_{\rm rest,min}=1300\,\mathrm{\AA}$ (matching `2507.01096`'s DLA/Ly$\alpha$ mask; sensitivity to $1225\,\mathrm{\AA}$ checked in Sec. 7) and pixel width $\Delta\lambda_i = \lambda_i / (2.2\,R_{\rm PRISM}(\lambda_i))$ using the exact Jakobsen et al. (2022) Fig. 5 resolving power $R_{\rm PRISM}(\lambda) \in [30.5, 328.8]$. This yields **`312` pixels at $z=6$** ($0.91\text{--}4.88\,\mu\text{m}$, covering rest $1300\text{--}6975\,\mathrm{\AA}$ including $\mathrm{H}\beta$ and $\mathrm{H}\alpha$) and **`344` pixels at $z=8.5$** ($1.24\text{--}5.30\,\mu\text{m}$, rest $1300\text{--}5579\,\mathrm{\AA}$, including $\mathrm{H}\beta$ through $\mathrm{H}\epsilon$ but no $\mathrm{H}\alpha$).
  - High-resolution stellar UV lines (WM-Basic/BPASS) are spliced seamlessly onto the broadband stellar continuum + nebular continuum + Case B Balmer lines on a $1\,\mathrm{\AA}$ fine grid and convolved with the exact variable-$R_{\rm PRISM}(\lambda)$ Gaussian LSF matrix to $F_\nu(\lambda)$ normalized at rest $1500\,\mathrm{\AA}$.
  - **Explicit per-pixel noise floor and multiplicative flux-calibration terms:** For exposure time $t$ and rest-$1500\,\mathrm{\AA}$ AB magnitude $m_{\rm AB}$, per-pixel variance is $\sigma_i^2 = \sigma_{\rm stat,i}^2(t, m_{\rm AB}) + (\sigma_{\rm floor} F_{\nu,i})^2$, evaluated across $\sigma_{\rm floor}\in\{0\%, 2\%, 5\%, 10\%\}$ (fiducial `5%` matching typical JADES/RUBIES/Bagpipes spectrophotometric noise floors). Smooth wavelength-dependent flux-calibration and slit-loss errors are modeled as $M_{\rm cal}(\lambda) = M(\lambda)\,[c_0 + c_1 u + c_2(u^2 - \langle u^2\rangle)]$, where $u \in [-1, 1]$ is centered $\ln\lambda$, and analytically marginalized in closed form via the $3\times 3$ Laplace/Gaussian determinant under four regimes: `amp` ($c_1=c_2=0$, amplitude-only), `cal5` ($\sigma_{c_1}=\sigma_{c_2}=0.05$, fiducial photometry-anchored calibration), `cal10` ($\sigma_{c_1}=\sigma_{c_2}=0.10$), and `free_quad` (flat unconstrained quadratic calibration; polynomial degree `0–3` checked in Sec. 7).
- **Filter-specific rest-UV grating model (`FilterGratingGrid` in `full_prism_grating.py`):**
  - Restricts rest-UV coverage strictly to each Jakobsen et al. (2022) Table 4 uncontaminated filter bandpass (`G140M/F070LP`, `G140M/F100LP`, dual `F070LP+F100LP`, `G140H/F070LP`, `G140H/F100LP`), convolves with exact variable $R(\lambda_{\rm obs})$ (quadrature-adjusted for native library resolution $R_{\rm nat}$), applies data-driven quadratic log–log Calzetti-window continuum normalization, masks LIS/HIS ISM cores ($[-300,+150]\text{ km s}^{-1}$ HIS, $[-350,+200]\text{ km s}^{-1}$ LIS), and assigns exact wavelength-dependent per-pixel $\mathrm{SNR}_{\rm pix}(\lambda, t, m_{\rm AB})$ from `exposure_time.py`.
  - Strict noiseless self-consistency assertions pass across both `FullPrismGrid` and `FilterGratingGrid` ($\min\chi^2 < 10^{-10}$ at $z=6$ and $z=8.5$), as well as all 11 legacy fixed-SNR `BayesianGrid` configs (with exact $E(B-V)$-dependent UV projection for `coup` and `nebUV`, $\mathrm{RMS}\le 4.1\times 10^{-6}$).

### 2.3 Exact Jakobsen et al. (2022) Filter-Specific Throughput & Noise Model (`exposure_time.py`)

We digitized the exact vector curves directly from Jakobsen et al. (`2202.03305`, A&A 661, A80): Table 4 uncontaminated bands, Fig. 5 $R(\lambda)$, Figs. 7–9 filter-specific photon conversion efficiency $\mathrm{PCE}(\lambda)$, Fig. 11 centered point-source slit transmission $s_P(\lambda)$, Fig. 13 uniform extended-source transmission $s_E(\lambda)$, and Appendix A.1 Tables A.1–A.2 IRS$^2$ detector parameters (`NRSIRS2RAPID`, $n_g=70, m=1, t_{\rm sub}=1006.7\text{ s}$, 3-shutter nod $n_B=2$, plus master-sky background option). Digitization accuracy is $\le 0.01$ in PCE and $<0.9$ in $R$ (recovering Table A.1 $\mathrm{PCE}_{\rm PRISM}(3\,\mu\text{m})=0.595$, $s_P(2,3\,\mu\text{m})=0.707, 0.680$, $s_E(2,3\,\mu\text{m})=0.903, 0.860$ to $<1\%$).

- **Table A.1 Level 2 benchmark validation** (2-pixel resel $n_{\rm pix}=8$): PRISM $3\,\mu\text{m}$, $132\text{ nJy}$, $10{,}067\text{ s}$ gives **`15.27` (NRS2) / `16.55` (NRS1)** (expected $\sim 60\%$ margin over 10); G235M $2\,\mu\text{m}$ line $5.72\times 10^{-19}\text{ erg s}^{-1}\text{ cm}^{-2}$, $100{,}671\text{ s}$ gives **`21.55` (NRS1)** (expected $\sim 100\%$ margin).
- **Consistent FWHM resolution-element convention:** All exposure times and spectral pixel grids use 2.2 dispersion pixels per FWHM resolution element (`2.2 x 4 = 8.8` detector pixels; `Jakobsen et al. 2022` Sec. 2.4 & Table 4), guaranteeing exact consistency $\mathrm{SNR}_{\rm FWHM} = \sqrt{2.2}\,\mathrm{SNR}_{\rm pix}$.

| Filter / Disperser | Observed Band [$\mu$m] | Rest Band at $z=6$ [Å] | Rest Band at $z=8.5$ [Å] | Key UV Features Covered / Lost |
|---|---|---|---|---|
| `PRISM/CLEAR` | $0.60\text{--}5.30$ | $857\text{--}7571$ | $632\text{--}5579$ | Full UV+optical continuum + $\mathrm{H}\beta$–$\mathrm{H}\epsilon$ (+ $\mathrm{H}\alpha$ at $z=6$); $R=30.5\text{--}329$ |
| `G140M/F070LP` | $0.70\text{--}1.26$ | **$1000\text{--}1800$** | $737\text{--}1326$ | **$z=6$ primary single filter:** keeps N V 1240, C III 1247, O V 1371, Si IV 1400, C IV 1550, He II 1640; **loses Fe III 1950** |
| `G140M/F100LP` | $0.98\text{--}1.88$ | $1400\text{--}2686$ | **$1032\text{--}1979$** | **$z=6$ alt:** **loses N V 1240, C III, Si III, Fe V 1355, O V**; keeps C IV & Fe III. **$z=8.5$ single filter:** covers full 1300–1980 Å |
| `G140M` Dual | $0.70\text{--}1.88$ | **$1000\text{--}2686$** | — | Full uncontaminated $1225\text{--}1980\,\mathrm{\AA}$ at $z=6$ (2 grating setups, $1.9\times$ time for equal SNR=10) |
| `G140H/F070LP` | $0.70\text{--}1.26$ | $1000\text{--}1800$ | $737\text{--}1326$ | $R=1321\text{--}2395$; unavoidable $\Delta\lambda\simeq 0.037\,\mu\text{m}$ (~156 pix) NRS1–NRS2 chip gap (Sec. 2.7); $5.8\times$ slower than `G140M` at $1500\,\mathrm{\AA}$ |
| `G140H/F100LP` | $0.98\text{--}1.87$ | $1400\text{--}2671$ | $1032\text{--}1968$ | $R=1849\text{--}3675$; unavoidable $\Delta\lambda\simeq 0.037\,\mu\text{m}$ (~156 pix) NRS1–NRS2 chip gap (Sec. 2.7); $6.5\times$ slower than `G140M` at $z=8.5$ |

---

## 3. Full-PRISM Degeneracy Landscape, Fisher Bounds & Filter-Specific Feature Budget

![Full PRISM Residuals and Real Filter-Specific UV Profiles](figures/fig1_degeneracy_and_profiles.png)

### 3.1 Why Full PRISM Breaks `AdvImp_sum` — and What Replaces It (`AdvImp_PRISM`)

- **`A1` ($z=6$, $Z=0.2\,Z_\odot$, ongoing, $f_{\rm esc}=0.55$, $E(B-V)=0.02$):** $\beta_{\rm UV}=-2.637$, $\mathrm{BB}=1.523$, $\mathrm{EW}(\mathrm{H}\beta)=26.9\,\mathrm{\AA}$, $\mathrm{EW}(\mathrm{H}\alpha)=158.3\,\mathrm{\AA}$.
- **Legacy summary-matched impostor (`AdvImp_sum`: $t_q=20\text{ Myr}$, $D=5\times$, $Z=0.1\,Z_\odot$, $E(B-V)=0$):** matches the 4 summary numbers to $\chi^2_{\rm sum}=0.237$ ($\beta=-2.646, \mathrm{BB}=1.554, \mathrm{EW}(\mathrm{H}\beta)=28.2\,\mathrm{\AA}, \mathrm{EW}(\mathrm{H}\alpha)=161.2\,\mathrm{\AA}$). However, across the **312 full-PRISM pixels** at $m_{\rm AB}=25, t=4.77\text{ h}$ (Fig. 1, top right), `AdvImp_sum` is +10–12% brighter in the rest-optical relative to 1500 Å and exhibits a sharp ~9% notch across 3500–4250 Å (the nebular 3646 Å Balmer jump in `A1` vs. the broader stellar Balmer break in `AdvImp_sum`). Even at `5%` floor / `5%` cal prior, `AdvImp_sum` is strongly rejected with $\chi^2_{\rm PRISM} = 20.90$ (`9.52` from rest $1300\text{--}2500\,\mathrm{\AA}$, `6.86` from $3500\text{--}4250\,\mathrm{\AA}$, `2.36` calibration penalty; and even with smeared UV lines turned off, $\chi^2 = 16.16$, still dominated by `6.68` in the Balmer jump/break band and `4.93` in the UV slope/curvature!).
- **True worst-case full-PRISM $f_{\rm esc}=0$ impostor (`AdvImp_PRISM`):** Scanning the full 5D grid under full-PRISM likelihoods pushes the closest $f_{\rm esc}=0$ quenched impostor to **very recent mild decline**:
  - `0%/amp`: $t_q = 4\text{ Myr}$, $D = 5\times$, $Z = 0.1\,Z_\odot$, $E(B-V)=0$ ($\chi^2 = 189.1$ at $z=6, 4.77\text{ h}$; `74.2` at $z=8.5, 5.22\text{ h}$).
  - **`5%/cal5` (fiducial), `5%/free_quad`, `10%/cal10`:** **`t_q = 6 Myr, D = 3x, Z = 0.2 Zsun`** ($E(B-V)=0$ for `cal5/cal10`, $0.12$ for `free_quad`), with $\chi^2_{\rm PRISM} = 8.60$ (`5.11` without smeared UV lines) at `5%/5%`, **`2.94`** at `5%/free_quad`, and **`2.36`** at `10%/10%` ($z=6, 4.77\text{ h}$); at $z=8.5, 5.22\text{ h}$, the identical $(6\text{ Myr}, 3\times, 0.2\,Z_\odot)$ state gives $\chi^2 = 9.08$ (`5%/5%`), `4.02` (`5%/free_quad`), and `2.68` (`10%/10%`).
  - Only at very low continuum SNR (e.g., $m_{\rm AB}=27, t=2.2\text{ h}$, `SNR_pix@1500 = 7.2–7.9`) does full PRISM fall back toward $\chi^2 \sim 1.7\text{--}3.8$ on `AdvImp_sum` and `0.3–2.1` on `AdvImp_PRISM` — a regime where gratings are also unfeasible (`>170 h`).

### 3.2 Full Pixel-Level PRISM Cramér–Rao Bounds (`m_AB = 25`, Matched Exposure Time)

Full PRISM is **full-rank (`rank_def = False`) across every benchmark, including $z=8.5$**, completely reversing our earlier 3-summary-observable `INF` rank-deficiency result. Marginalized Fisher $\sigma(f_{\rm esc})$ (with `PRISM + matched-time G140M` in parentheses; `4.77 h` at $z=6$ `F070LP`, `5.22 h` at $z=8.5$ `F100LP`):

| Benchmark Case ($m_{\rm AB}=25$) | `0% / amp` | `2% / cal5` | `5% / amp` | `5% / cal5` (fiducial) | `5% / free_quad` | `10% / cal10` | $\sigma(t_q)$ [Myr] (`5%/cal5`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `A1_z6_Z02` ($z=6, 4.77\text{ h}, 312\text{ pix}$) | 0.0070 (0.0069) | 0.0277 (0.0271) | 0.0188 (0.0178) | **0.0342** (0.0325) | **0.1099** (0.0941) | **0.0668** (0.0609) | 0.81 (0.76) |
| `A1_z6_Z005` ($z=6, 4.77\text{ h}, 312\text{ pix}$) | 0.0171 (0.0169) | 0.0349 (0.0344) | 0.0367 (0.0352) | **0.0464** (0.0446) | **0.1064** (0.0944) | **0.0865** (0.0783) | 1.60 (1.59) |
| **`A1_z85_Z02` ($z=8.5, 5.22\text{ h}, 344\text{ pix}$)** | **0.0138** (0.0138) | **0.0430** (0.0425) | **0.0252** (0.0251) | **0.0485** (0.0476) | **0.2293** (0.1997) | **0.0935** (0.0905) | 0.72 (0.72) |
| `A3_z6_D5` ($t_q=10, D=5, f=0$) | 0.2923 (0.2701) | 0.4243 (0.3625) | 0.7456 (0.5393) | 0.7869 (0.5485) | 0.8026 (0.5886) | 1.4764 (0.7366) | 3.72 (3.72) |
| **`A5_RL1_z85` ($z=8.5, t_q=30, f=0.50$)** | **8.51** (8.40) | **10.78** (10.46) | **16.97** (16.17) | **17.48** (16.25) | **17.75** (16.45) | **30.99** (26.40) | 5.63 (5.63) |

*(Legacy reference: with the earlier 3–4 summary observables alone, $\sigma(f_{\rm esc})$ was `0.208` at $z=6$ `Z02`, `0.463` at $z=6$ `Z005`, and strictly rank-deficient `INF` at $z=8.5$ because 3 summaries cannot constrain 4 active parameters; adding fixed-SNR `R=1000/2700` UV gratings hit the summary Balmer-EW floor `0.044` at $z=6$ and `0.078` at $z=8.5$. In full PRISM, `A5_RL1_z85` remains completely unconstrained in $f_{\rm esc}$ across all modes because Balmer emission is negligible.)*

![Full PRISM Fisher Bounds, Quenching Precision & Fixed-Time Filter Scaling](figures/fig2_fisher_resolution_snr.png)

### 3.3 Filter-Specific Rest-UV Information Budget (`m_AB = 25, t = 10 h`, ISM-Masked, Jakobsen+22 Curves)

Replacing flat $R$/PCE assumptions with exact wavelength-dependent Jakobsen et al. (2022) curves changes both the line ranking at $z=6$ and the fixed-time `G140M` vs. `G140H` ratio:

| Feature (rest Å) | $z=6$ `G140M/F070LP` (10 h, $R=612\text{--}898$) | $z=6$ `G140M/F100LP` (10 h, $R=699\text{--}988$) | $z=6$ `G140M` Dual (`5h+5h` = 10 h) | $z=6$ `G140H/F070LP` (10 h, $R=1618\text{--}2395$) | $z=8.5$ `G140M/F100LP` (10 h, $R=881\text{--}1343$) | $z=8.5$ `G140H/F100LP` (10 h, $R=2347\text{--}3675$) |
|---|---:|---:|---:|---:|---:|---:|
| `C IV full` (1530–1560) | **6.69** (blue `5.12`, red `1.53`) | **7.15** (`5.17`/`1.15`) | **6.92** (`5.14`/`1.34`) | 3.50 (`2.37`/`1.01`) | **6.66** (`4.82`/`1.47`) | 3.02 (`1.98`/`0.72`) |
| `N V` (1228–1245) | **2.83** (`PCE=0.221`) | `0.00` (out of band) | 1.41 | 1.00 (`PCE=0.190`) | `0.00` (DLA mask) | `0.00` (DLA mask) |
| `Si IV` (1380–1412) | 0.40 | 0.24 (red half only) | 0.32 | 0.32 | **1.00** | 0.92 |
| `C III` (1245–1250.5) | 0.33 | `0.00` (out of band) | 0.16 | 0.12 | `0.00` (DLA mask) | `0.00` (DLA mask) |
| `O V` (1366–1376.5) | 0.26 | `0.00` (out of band) | 0.13 | 0.15 | **0.82** | 0.50 |
| `Fe V` (1345–1366 + 1422–1435) | 0.23 + 0.23 | `0.00` + 0.22 | 0.11 + 0.22 | 0.14 + 0.20 | **0.62 + 0.46** | 0.63 + 0.47 |
| `Fe III` (1920–1975) | `0.00` (out of band) | 0.17 | 0.09 | `0.00` (out of band) | 0.06 | 0.02 |
| `He II` (1633–1648) | 0.12 | 0.11 | 0.12 | 0.27 | 0.11 | 0.14 |
| `Si III` (1292–1300.5) / `S V` (1498–1506) | 0.05 / 0.03 | `0.00` / 0.03 | 0.02 / 0.03 | 0.03 / 0.11 | 0.00 / 0.08 | 0.00 / 0.11 |
| **TOTAL $\Delta\chi^2$ vs. `AdvImp_sum`** | **14.13** | 11.64 | 12.88 (`25.77` at $2\times 10\text{ h}$) | 10.85 | **13.49** | 10.52 |
| **TOTAL $\Delta\chi^2$ vs. `AdvImp_PRISM`** | **6.53** | **6.85** | 6.69 (`13.39` at $2\times 10\text{ h}$) | 4.61 | **6.53** | 4.90 |
| $\mathrm{SNR}_{\rm FWHM}$ at $1500\,\mathrm{\AA}$ ($1240\,\mathrm{\AA}$) | `14.0` (`9.6`) | `14.5` (`—`) | `9.9/10.3` (`6.8`) | `5.7` (`3.5`) | `13.4` (`—`) | `5.5` (`—`) |

**Key findings from the real filter budget:**
1. **C IV 1550 overtakes N V 1240 at $z=6$:** In our earlier uniform-SNR table (fixed $\mathrm{SNR}_{\rm resel}=20$ across all wavelengths), N V ($\Delta\chi^2=59.7$ at $R=2700$, `21.1` at $R=1000$) slightly led C IV (`55.4`, `19.7`). With true Jakobsen+22 throughput, `G140M/F070LP` has $\mathrm{PCE}=0.221$ at $0.868\,\mu\text{m}$ vs. $0.518$ at $1.085\,\mu\text{m}$ (C IV), dropping N V to `2.83` while C IV delivers `6.69` (`47%` of the total `14.13`).
2. **`G140M/F070LP` is the optimal single filter at $z=6$** (`14.13` vs. `11.64` for `F100LP` and `12.88` for a `5h+5h` dual split on `AdvImp_sum`), while `F100LP` is slightly competitive on `AdvImp_PRISM` (`6.85` vs. `6.53`) because `AdvImp_PRISM` shares $Z=0.2\,Z_\odot$ with `A1` and retains mild residual N V.
3. **Why fixed-time `G140M / G140H` narrowed from `2.33×` to `1.28–1.42×`:** In the earlier uniform-$R$ scaling ($R=1000$ vs. $2700$, flat $\mathrm{PCE}_M/\mathrm{PCE}_H=0.38/0.33$), `G140M` led by `2.33×`. With true filter curves ($R_{\rm M}(1.05\,\mu\text{m})=749$ vs. $R_{\rm H}=1986$, $\mathrm{PCE}_{\rm M}/\mathrm{PCE}_{\rm H}=0.447/0.429=1.04$), wind-profile sharpening between $R=749$ and $1986$ recovers more signal for `G140H` while the PCE ratio is closer to unity. Nevertheless, **`G140M` beats `G140H` across every filter and redshift** (`1.30×` / `1.42×` at $z=6$ `F070LP`; `1.28×` / `1.33×` at $z=8.5$ `F100LP`, Fig. 2 right) while avoiding `G140H`'s NRS1–NRS2 detector gap.

*(Idealized fixed-SNR resolution reference retained from EXP 1–2 for ELT comparison: at fixed $\mathrm{SNR}_{\rm resel}=20$, ISM-masked full $1225\text{--}1980\,\mathrm{\AA}$, $\Delta\chi^2$ rises from `1.3` at $R=100$ to `58.1` at $R=1000$, `194.8` at $R=2700$, and `414.4` at $R=5000$ [library-limited at $R_{\rm nat}=3860$]; `1300–1980 Å` retains `64%` [`124.5/194.8`] under the DLA mask.)*

---

## 4. Matched-Exposure-Time 5D Bayesian Separation, Follow-up Trade-offs & Remnant Leakers

Exact 5D marginalized posteriors on $(t_{\rm quench}[17], D[9], Z[5], f_{\rm esc}[21], E(B-V)[13])$ (`176,085` states; equal 50/50 ongoing vs. quenched prior; $B_{12}>100 \Leftrightarrow \ln B_{12}>4.605$, matching `2507.01096`).

![Joint 5D Posteriors: Full PRISM vs Full PRISM + G140M](figures/fig3_joint_posteriors_contours.png)

### 4.1 Matched-Exposure-Time Head-to-Head MC (`N_MC = 200`, `m_AB = 25`, SB99)

Every row compares **full PRISM alone** at exposure time $t$ against **equal-time standalone grating** (continuum-normalized UV-only $\Delta\chi^2$, $\mathrm{AUC}_{\rm NP}$, and ongoing-vs-quenched $\mathrm{AUC}_{B_{\rm ong}}$) and **joint `PRISM + Grating`** (each at $t$):

| Scenario & Pair ($m_{\rm AB}=25$) | Standalone Grating (UV-only $\Delta\chi^2$, NP / $B_{\rm ong}$) | Noise / Cal Floor | Full PRISM Alone: AUC (`TPR`/`FPR` at $B_{12}>100$) | Joint PRISM + `G140M` (`F070LP` $z=6$; `F100LP` $z=8.5$): AUC (`TPR`/`FPR`) | Joint PRISM + `G140H`: AUC (`TPR`/`FPR`) |
|---|---|---|---:|---:|---:|
| **$z=6$ `A1 vs AdvImp_sum`** (`t=4.77 h`, matched to `G140M/F070LP` SNR=10) | `F070LP`: `6.74`, `0.967`/`0.891` (`F100LP`: `5.55`, `0.952`/`0.866`) | `0% / amp` | **1.000** (`1.00`/`0.00`) | 1.000 (`1.00`/`0.00`) | 1.000 (`1.00`/`0.00`) |
| | | `2% / cal5` | **1.000** (`0.98`/`0.00`) | 1.000 (`0.98`/`0.00`) | 1.000 (`0.99`/`0.00`) |
| | | **`5% / cal5`** | **0.999** (`0.82`/`0.00`) | 0.998 (`0.87`/`0.00`) | 0.999 (`0.86`/`0.00`) |
| | | `5% / free_quad` | **0.986** (`0.29`/`0.00`) | 0.990 (`0.59`/`0.00`) | 0.990 (`0.49`/`0.00`) |
| | | `10% / cal10` | **0.968** (`0.09`/`0.00`) | 0.979 (`0.52`/`0.00`) | 0.982 (`0.36`/`0.00`) |
| **$z=6$ `A1 vs AdvImp_PRISM`** ($t_q=6, D=3$, `t=10 h`) | `F070LP`: `6.53`, `0.965`/`0.965` (`F100LP`: `6.85`, `0.968`/`0.965`) | `0% / amp` | 1.000 (`1.00`/`0.00`) | 1.000 (`1.00`/`0.00`) | 1.000 (`1.00`/`0.00`) |
| | | `5% / cal5` | 0.991 (`0.82`/`0.01`) | **1.000** (`0.97`/`0.01`) | 0.998 (`0.95`/`0.01`) |
| | | **`5% / free_quad`** | **0.957** (`0.36`/`0.01`) | **0.996** (`0.76`/`0.00`) | 0.988 (`0.66`/`0.00`) |
| | | **`10% / cal10`** | **0.900** (`0.08`/`0.00`) | **0.988** (`0.67`/`0.00`) | 0.973 (`0.54`/`0.00`) |
| **$z=6$ `A1 vs AdvImp_PRISM`** (`t=19.07 h`, `F070LP` SNR=20) | `F070LP`: `12.46`, `0.994`/`0.995` | `5% / free_quad` | 0.941 (`0.33`/`0.01`) | **0.999** (`0.94`/`0.01`) | 0.994 (`0.85`/`0.01`) |
| | | `10% / cal10` | 0.884 (`0.08`/`0.01`) | **0.995** (`0.90`/`0.01`) | 0.987 (`0.79`/`0.02`) |
| **$z=6, Z=0.05\,Z_\odot$** (`t=10 h`, `tq=6, D=3`) | `F070LP`: `1.23`, `0.783`/`0.745` | `5% / cal5` | 0.897 (`0.40`/`0.03`) | 0.914 (`0.53`/`0.04`) | 0.917 (`0.49`/`0.03`) |
| | | `5% / free_quad` | 0.801 (`0.10`/`0.01`) | 0.846 (`0.20`/`0.02`) | 0.842 (`0.20`/`0.01`) |
| **$z=8.5$ `A1 vs AdvImp_sum`** (`t=5.22 h`, `F100LP` SNR=10) | `F100LP`: `7.04`, `0.970`/`0.901` (`G140H`: `5.49`, `0.951`/`0.820`) | `5% / cal5` | **0.998** (`0.77`/`0.00`) | 0.997 (`0.87`/`0.00`) | 0.998 (`0.84`/`0.00`) |
| | | `5% / free_quad` | **0.990** (`0.34`/`0.00`) | 0.993 (`0.59`/`0.00`) | 0.993 (`0.50`/`0.00`) |
| | | `10% / cal10` | **0.968** (`0.09`/`0.00`) | 0.990 (`0.36`/`0.00`) | 0.977 (`0.28`/`0.00`) |
| **$z=8.5$ `A1 vs AdvImp_PRISM`** (`t=10 h`) | `F100LP`: `6.53`, `0.965`/`0.957` (`G140H`: `4.90`, `0.941`/`0.916`) | `5% / cal5` | 0.983 (`0.84`/`0.02`) | **0.996** (`0.92`/`0.02`) | 0.992 (`0.92`/`0.02`) |
| | | **`5% / free_quad`** | **0.952** (`0.45`/`0.01`) | **0.989** (`0.77`/`0.00`) | 0.985 (`0.76`/`0.01`) |
| | | **`10% / cal10`** | **0.890** (`0.12`/`0.00`) | **0.972** (`0.61`/`0.01`) | 0.962 (`0.51`/`0.02`) |
| **$z=8.5$ `A5_RL1 vs NonLk`** (`t=10 h`, remnant) | `F100LP`: **`0.00`**, `0.500`/`0.441` | `5% / cal5` | **0.635** (`0.00`/`0.00`) | **0.630** (`0.00`/`0.00`) | 0.638 (`0.00`/`0.00`) |
| | | `5% / free_quad` | **0.584** (`0.00`/`0.00`) | **0.578** (`0.00`/`0.00`) | 0.591 (`0.00`/`0.00`) |

![Matched-Time Separation and Filter-Specific Feature Budget](figures/fig4_roc_auc_and_features.png)

### 4.2 Equal-Total-Time Follow-up Test: `12.2 h PRISM` vs. `2.2 h PRISM + 10 h G140M/F070LP`

Given a candidate already discovered in a 2.2 h PRISM survey ($z=6, m_{\rm AB}=25$, `A1` vs. `AdvImp_PRISM`), should an observer invest 10 additional hours in deeper PRISM (`12.2 h` total) or in `G140M/F070LP` follow-up (`12.2 h` total)?

| PRISM Systematic Regime | `2.2 h PRISM` Only: AUC (`TPR`/`FPR`) | `12.2 h PRISM` Only: AUC (`TPR`/`FPR`) | **`2.2 h PRISM + 10 h G140M/F070LP`**: AUC (`TPR`/`FPR`) | Verdict |
|---|---:|---:|---:|---|
| `5%` floor / `5%` cal prior | 0.975 (`0.68`/`0.02`) | 0.985 (`0.79`/`0.02`) | **0.996 (`0.90`/`0.01`)** | Modest gain (PRISM already strong) |
| **`5%` floor / `free_quad`** | 0.944 (`0.20`/`0.00`) | 0.967 (`0.37`/`0.00`) | **0.990 (`0.73`/`0.00`)** | **G140M doubles TPR (beats 12.2 h PRISM)** |
| **`10%` floor / `10%` cal** | 0.883 (`0.05`/`0.00`) | 0.886 (`0.08`/`0.00`) | **0.985 (`0.67`/`0.01`)** | **G140M decisively beats floor-saturated PRISM** |

**Effect of correlated pixel-to-pixel PRISM systematics ($\Sigma_{ij} = \sigma_{{\rm stat},i}^2\delta_{ij} + (\sigma_{\rm floor} F_i)(\sigma_{\rm floor} F_j)e^{-|i-j|/\ell_{\rm corr}}$, exact Cholesky whitening at $z=6, m_{\rm AB}=25, t=4.77\text{ h}$, fiducial `5%/5%`):** Real NIRSpec PRISM spectra exhibit correlated drizzle/$1/f$/path-loss errors across adjacent pixels (`Jakobsen et al. 2022`, Sec. 2.6), whereas independent pixel floors ($\ell_{\rm corr}=0$) average down as $1/\sqrt{N_{\rm pix}}$. Even with $\ell_{\rm corr}=2\text{--}10$ pixels, full PRISM still separates `A1` from `AdvImp_sum` (`AUC = 0.975–0.986`), confirming that the Balmer-jump notch and UV–optical ratio survive pixel correlation; **however**, modest 2-pixel (~1 FWHM resolution element) correlation drops fiducial `5%/5%` PRISM $\ln B_{12}$ below $B_{12}=100$ (`+6.92 -> +4.29`, `TPR = 0.82 -> 0.35`), so adding `10 h G140M/F070LP` yields a dramatic `2.4–3.5×` TPR boost even at fiducial `5%/5%` calibration:

| Correlation Length $\ell_{\rm corr}$ (`5%/5%`, $4.77\text{ h}$) | `A1` $\ln B_{12}$, $\langle f_{\rm esc}\rangle\pm\sigma$ | `AdvImp_sum` $\chi^2$, AUC (`TPR`) | `AdvImp_PRISM` $\chi^2$, PRISM AUC (`TPR`) | **`+10 h G140M/F070LP` on `AdvImp_PRISM`: AUC (`TPR`)** |
|---|---:|---:|---:|---:|
| `0 pix` (uncorrelated white floor) | $+6.92$, $0.538\pm0.037$ | 20.90, **0.999** (`0.82`) | 8.60, 0.988 (`0.82`) | **0.997 (`0.94`)** |
| **`2 pix` (~1 FWHM resel)** | **$+4.29$**, $0.534\pm0.061$ | 9.59, **0.986** (`0.35`) | 4.42, 0.951 (`0.35`) | **0.992 (`0.83`)** |
| **`5 pix` (~2.3 resels)** | **$+3.62$**, $0.528\pm0.069$ | 9.23, **0.977** (`0.23`) | 3.82, 0.927 (`0.23`) | **0.988 (`0.76`)** |
| `10 pix` (~4.5 resels) | $+3.48$, $0.525\pm0.068$ | 11.55, **0.975** (`0.22`) | 4.03, 0.913 (`0.22`) | **0.988 (`0.76`)** |

### 4.3 Independent BPASS v2.2.1 Cross-Check & Remnant-Leaker Verdict

- **BPASS v2.2.1 (`imf_chab300`, binary) at $z=6, m_{\rm AB}=25, 10\text{ h}$:**
  - `A1_leaker_Z02` ($f_{\rm esc}=0.55$): full PRISM (`5%/5%`) gives $\ln B_{12}=+7.89$ ($0.536\pm 0.034$); under `5%/free_quad` PRISM drops to $\ln B_{12}=+3.65$ ($0.512\pm 0.062$, below $B_{12}=100$), and adding `10 h G140M/F070LP` restores **`\ln B_{12}=+12.97`** ($0.523\pm 0.037$).
  - `AdvImp_sum` ($f_{\rm esc}=0$): full PRISM gives $\ln B_{12}=-2.45$ (`5%/5%` and `free_quad`) $\to$ **`-3.24`** with `G140M/F070LP`.
  - `AdvImp_PRISM` ($t_q=6, D=3, f_{\rm esc}=0$): full PRISM gives $\ln B_{12}=-0.58$ (`5%/5%`) / `-0.97` (`free_quad`) $\to$ **`-2.29`** ($P(Q)=1.000$) with `G140M/F070LP`.
  - `A2_imp_D100` ($t_q=10, D=100, f_{\rm esc}=0$): `-0.29` / `-0.70` $\to$ **`-1.60`** with `G140M/F070LP`.
- **Remnant leakers (`A5_RL1`, `JADES-GS8-RL-1`):**
  - In SB99 at $z=8.5$, `A5_RL1` ($t_q=30\text{ Myr}, D=1000, f_{\rm esc}=0.50$) has $\mathrm{EW}(\mathrm{H}\beta)=0.25\,\mathrm{\AA}$ (`0.50 Å` at $f_{\rm esc}=0$), leaving $f_{\rm esc}$ completely unconstrained in both full PRISM (`ln B12 = +2.11` at `5%/5%`, `+1.26` at `free_quad`, `f = 0.68-0.77 ± 0.22-0.27`, 10 h MC `TPR = 0.000`) and gratings (UV-only $\Delta\chi^2=0.00$). *(The one-sided $E(B-V)\ge 0$ prior tilts the flat posterior slightly toward $f_{\rm esc}\to 1$.)*
  - Note on BPASS binaries: at an artificially bright $z=6, m_{\rm AB}=25$ proxy (where $\mathrm{H}\alpha$ sits inside the PRISM band), binary-sustained $\mathrm{EW}(\mathrm{H}\beta)=2.61\,\mathrm{\AA}$ / $\mathrm{EW}(\mathrm{H}\alpha)\approx 15\,\mathrm{\AA}$ raises full-PRISM $\ln B_{12}$ to `+10.87` (`5%/5%`) via nebular Balmer emission (not stellar winds). However, at the **actual `JADES-GS8-RL-1` redshift, magnitude, and depth** ($z=8.5$, no $\mathrm{H}\alpha$, $m_{\rm AB}=27.72$, $t=2.2\text{ h}$, `SNR_pix@1500 = 4.0`), BPASS v2.2.1 full PRISM **cannot distinguish $f_{\rm esc}=0.50$ from $f_{\rm esc}=0$** (raw $\Delta\chi^2 = 0.052$; $\ln B_{12} = +1.53$ vs. $+1.40$; $\langle f_{\rm esc}\rangle = 0.637\pm 0.251$ vs. $0.617\pm 0.254$).
  - **Only directly coupling to saturated ISM covering fractions** ($C_f = 1 - f_{\rm esc}$, Gazagnes et al. 2020; Saldaña-López et al. 2022) confirms $f_{\rm esc}>0$ in remnant leakers (`z6_G140H_coup` at $\mathrm{SNR}_{\rm resel}=20$ with exact $E(B-V)$-dependent rank-3 UV projection: `A5_RL1` $\ln B_{12}=+390.81, f_{\rm esc}=0.473\pm 0.033$; `A6` $+378.94, 0.470\pm 0.035$; `A1` $+568.10, 0.544\pm 0.037$, verified unbiased at $E(B-V)=0.10$: $0.561\pm 0.041, \chi^2_{\rm best}=0.0000$).

---

## 5. Astrophysical Systematics & Model-Mismatch Bias (Full PRISM vs. Gratings)

![Astrophysical Systematics and Filter-Specific JWST Exposure Times](figures/fig5_systematics_and_exposure.png)

Noiseless perturbed-physics data fit with the **unperturbed fiducial** model (`Full PRISM`: $z=6, m_{\rm AB}=25, 4.77\text{ h}$, `5%/5%`; `SB99 Grating`: `z6_G140H_ismM`, $\mathrm{SNR}_{\rm resel}=20$; `BPASS Grating`: $R=1500$ `BPASS v2.2.1 bin`):

| Mode & Test Case (Data $\to$ Fitter) | $f_{\rm esc}^{\rm true}$ | $\langle f_{\rm esc}\rangle \pm \sigma$ | $\Delta f_{\rm esc}$ | $\ln B_{12}$ | $P(Q)$ | $\chi^2_{\rm best}$ | Assessment |
|---|---:|---:|---:|---:|---:|---:|---|
| **PRISM:** `BPASS bin A1 -> SB99` | 0.55 | **$0.0003\pm0.004$** | **$-0.550$** | **$-8.14$** | 0.059 | 103.7 | **Catastrophic false negative in full PRISM** |
| **PRISM:** `BPASS bin imp10 -> SB99` | 0.00 | **$0.470\pm0.054$** | **$+0.470$** | **$+4.29$** | 0.269 | 48.1 | **Strong false positive in full PRISM** |
| **PRISM:** `t_form=20 Myr A1 -> 100` | 0.55 | **$0.318\pm0.104$** | **$-0.232$** | $+0.79$ | 0.316 | 21.4 | Strong bias if baseline SFH wrong |
| **PRISM:** `t_form=200 Myr A1 -> 100` | 0.55 | $0.566\pm0.072$ | $+0.016$ | $+7.58$ | 0.373 | 1.1 | $f_{\rm esc}$ robust |
| **PRISM:** `SMC dust A1 (e=0.02/0.05)` | 0.55 | $0.530 / 0.520$ | $-0.020/-0.030$ | $+7.14/+6.99$ | 0.08–0.09 | 0.7 / 2.3 | Robust at low $E(B-V)$ |
| **PRISM:** `Uniform dust A1 -> PF` | 0.55 | $0.507\pm0.044$ | $-0.043$ | $+5.88$ | 0.100 | 0.5 | Robust at low $E(B-V)$ |
| **PRISM:** `Unmodeled ISM A1 / imp6` | 0.55 / 0.00 | $0.537$ / $0.392$ | $-0.013$ / $+0.392$ | $+7.62$ / $+0.30$ | 0.08 / 0.54 | 0.8 / 0.8 | Mild on A1; lifts imp6 slightly (`0.356->0.392`) |
| **Grating:** `BPASS bin A1 -> SB99 std` | 0.55 | **$0.005$** | **$-0.545$** | **$-5.24$** | 1.000 | 1764.6 | Catastrophic false negative (flagged by $\chi^2$) |
| **Grating:** `BPASS sin imp10 -> bin` | 0.00 | **$0.466$** | **$+0.466$** | **$+3.53$** | 1.000 | **9.5** | **Stealthy false positive (good $\chi^2$!)** |
| **Grating:** `BPASS v2.3 a+04 -> v2.2.1` | 0.55 | $0.576$ | $+0.026$ | $+46.34$ | 0.065 | 59.7 | $[\alpha/\mathrm{Fe}]=+0.4$ shifts $f_{\rm esc}$ by only `0.005` |
| **Grating:** `SB99 v40 rot. Z002 A1 -> std` | 0.55 | **$0.171\pm0.101$** | **$-0.379$** | $-0.90$ | 0.424 | 65.7 | Strong stellar-rotation track bias |
| **Grating:** `SB99 v40 rot. Z002 impD10` | 0.00 | **$0.324\pm0.122$** | **$+0.324$** | $+0.62$ | 1.000 | 51.9 | Strong bias on impostor |
| **Grating:** `t_form=20 Myr A1 -> 100` | 0.55 | **$0.136\pm0.073$** | **$-0.414$** | $-0.31$ | 0.947 | 169.5 | Strong bias if baseline duration wrong |
| **Grating:** `SMC / Uniform dust A1` | 0.55 | $0.513$ / $0.503$ | $-0.037$ / $-0.047$ | $+20.3$ / $+19.5$ | 0.061 | 0.3 / 0.2 | Robust at $E(B-V)=0.02$ |
| **Grating:** `Unmodeled ISM (v=-150 / -500)` | 0.55 | $0.543$ / $0.430$ | $-0.007$ / $-0.120$ | $+20.2$ / $+5.35$ | 0.06 / 0.82 | 8.2 / **1835.6** | Fast outflow leaks past mask (flagged by $\chi^2$) |

**Key takeaway:** In **both** full pixel-level PRISM and rest-UV gratings, SPS model mismatch (binary vs. single evolution, stellar rotation, baseline SFH duration $t_{\rm form}$, and fast outflows) dominates over photon noise.

---

## 6. Filter-Specific JWST/NIRSpec Observational Feasibility (Jakobsen et al. 2022, Table 4)

On-source integration time [hours] per FWHM resolution element (`2.2 x 4 = 8.8` pixels, 3-shutter nod; master-sky in parentheses) from exact digitized Jakobsen et al. (2022) filter curves (`exposure_time.py`, full table in [exposure_table.json](file://results/exposure_table.json)):

| Filter / Disperser & Line ($\lambda_{\rm obs}$, $R$, $\mathrm{PCE}$) | `A2744-2756` ($m=24.00$) SNR=10 / 20 | `CAPERS-24063` ($m=24.79$) SNR=10 / 20 | Ref. $m_{\rm AB}=25.00$ SNR=5 / 10 / 20 | Ref. $m_{\rm AB}=26.00$ SNR=10 | Ref. $m_{\rm AB}=27.00$ SNR=10 | **`JADES-GS8-RL-1`** ($m=27.72$) SNR=5 / 10 |
|---|---:|---:|---:|---:|---:|---:|
| **`z=6` `G140M/F070LP` @ 1500 Å** (`1.050 μm`, $R=749$, $\mathrm{PCE}=0.447$) | **0.89 (0.67)** / 3.56 | **3.32 (2.37)** / 13.28 | 1.19 (0.84) / **4.77 (3.37)** / 19.07 | 27.95 (19.10) | 171.0 (115.2) | 159.4 / 637.5 |
| **`z=6` `G140M/F070LP` @ C IV 1550** (`1.085 μm`, $R=774$, $\mathrm{PCE}=0.518$) | **0.74 (0.56)** / 2.96 | **2.73 (1.96)** / 10.94 | 0.98 (0.69) / **3.92 (2.78)** / 15.68 | 22.83 (15.64) | 139.3 (93.9) | 129.7 / 518.9 |
| **`z=6` `G140M/F070LP` @ N V 1240** (`0.868 μm`, $R=619$, $\mathrm{PCE}=0.221$) | **2.16 (1.57)** / 8.65 | **8.41 (5.88)** / 33.65 | 3.04 (2.11) / **12.18 (8.44)** / 48.72 | 73.15 (49.58) | 452.3 (303.6) | 423.1 / 1693 |
| **`z=6` `G140M/F100LP` @ 1500 Å** (`1.050 μm`, $R=749$, $\mathrm{PCE}=0.472$; loses N V) | 0.82 (0.62) / 3.28 | 3.04 (2.18) / 12.18 | 1.09 (0.77) / **4.37 (3.09)** / 17.47 | 25.53 (17.47) | 156.0 (105.1) | 145.4 / 581.5 |
| **`z=6` `G140M` DUAL `F070+F100` @ 1500 Å** (full 1225–1980 Å) | **1.71 (1.29)** / 6.84 | **6.36 (4.55)** / 25.46 | 2.28 (1.61) / **9.14 (6.46)** / 36.54 | 53.48 (36.57) | 326.9 (220.3) | 304.7 / 1219 |
| `z=6` `G140H/F070LP` @ 1500 Å (`1.050 μm`, $R=1986$, $\mathrm{PCE}=0.429$) | 4.73 (3.36) / 18.92 | 18.90 (13.02) / 75.58 | 6.87 (4.71) / **27.49 (18.84)** / 110.0 | 167.5 (113.0) | 1042 (698) | 977 / 3908 |
| **`z=8.5` `G140M/F100LP` @ 1500 Å** (`1.425 μm`, $R=1016$, $\mathrm{PCE}=0.543$) | **0.97 (0.73)** / 3.90 | **3.64 (2.59)** / 14.54 | 1.31 (0.92) / **5.22 (3.68)** / 20.89 | 30.64 (20.93) | 187.5 (126.3) | **174.8 (117.2) / 699.3 (468.7)** |
| `z=8.5` `G140H/F100LP` @ 1500 Å (`1.425 μm`, $R=2741$, $\mathrm{PCE}=0.506$) | 5.82 (4.12) / 23.28 | 23.39 (16.08) / 93.56 | 8.52 (5.82) / **34.06 (23.30)** / 136.2 | 208.2 (140.3) | 1297 (868) | **1216 (813) / 4865 (3251)** |
| `z=8.5` `PRISM/CLEAR` @ 1500 Å (`1.425 μm`, $R=32.8$, $\mathrm{PCE}=0.554$) | 0.01 / 0.06 | 0.04 / 0.17 | 0.01 / 0.06 / 0.24 | 0.31 (0.22) | 1.78 (1.23) | **1.63 (1.10) / 6.51 (4.42)** |

*(Note: For `JADES-GS8-RL-1` at $m_{\rm AB}=27.72$, `PRISM/CLEAR` reaches $\mathrm{SNR}_{\rm FWHM}=5$ at $1500\,\mathrm{\AA}$ in `1.63 h` [3-shutter nod] / `1.10 h` [master-sky], consistent with Baker et al.'s real 2.2 h PRISM observation including cosmic-ray overhead [~10–20%, Jakobsen+22 App. A.2]. Note also that our revised times at $m_{\rm AB}=25$ [`4.77 h` vs. earlier `10.1 h`] are shorter because Jakobsen+22 Fig. 8 has true `G140M` $\mathrm{PCE}=0.447\text{--}0.543$ and $R(1.05\,\mu\text{m})=749$, rather than the earlier conservative flat $\mathrm{PCE}=0.38, R=1000$ approximation.)*

**Redshift filter-selection crossover ($5 \le z \le 9.5$) and `G140H` NRS1–NRS2 detector-gap loss (`m_AB = 25, t = 10 h`, ISM-masked):** Across the full $5\le z\le 10$ problem window, **`G140M/F070LP` is the optimal single filter for $5.0 \le z \le 6.5$** (covering all of $1225\text{--}1980\,\mathrm{\AA}$ at $z=5.0$ and peaking at $z=6.5$ with `t10 = 3.67 h`, $\Delta\chi^2=19.68$), while **`G140M/F100LP` takes over at $z \approx 7.0$** (`t10 = 3.31 h`, covering the entire DLA-masked $1300\text{--}1980\,\mathrm{\AA}$ window in one filter through $z=8.5$, and $1300\text{--}1790\,\mathrm{\AA}$ at $z=9.5$). Moreover, per Jakobsen et al. (2022, Sec. 2.7), `G140M` fits entirely onto NRS1 in Fixed Slit/IFU (no chip gap), whereas `G140H` **invariably loses** a $\Delta\lambda\simeq 0.037\,\mu\text{m}$ (~156-pixel) NRS1–NRS2 detector gap (`52.9 Å` rest at $z=6$, `38.9 Å` rest at $z=8.5$): when this gap falls across C IV $1546\,\mathrm{\AA}$, `G140H` loses **`37%`** of its $\Delta\chi^2$ at $z=6$ (`10.85 -> 6.82`; `4.61 -> 3.21` on `prismAdv`) and **`30%`** at $z=8.5$ (`10.52 -> 7.34`; `4.90 -> 3.80`), widening `G140M`'s fixed-time advantage to **`1.84–2.07×`**:

| Redshift $z$ | Optimal Single Filter | Rest Band [Å] | $\mathrm{PCE}_{1500}$, $R_{1500}$ | $t(\mathrm{SNR}=10)$ [h] | `G140M` 10 h $\Delta\chi^2$ (`orig` / `prismAdv`) | Alt. Filter / `G140H` 10 h $\Delta\chi^2$ (`orig` / `prismAdv`) |
|---:|---|---|---:|---:|---:|---|
| 5.00 | `G140M/F070LP` | `1225–1980` | `0.254`, `642` | 10.08 | **5.55 / 4.49** | `F100LP`: `1.45 / 3.05` (no C IV); `G140H/F070`: `4.04 / 3.54` |
| 5.67 (`A2744-2756`) | `G140M/F070LP` | `1225–1889` | `0.395`, `714` | 5.46 | **10.81 / 5.65** | `F100LP`: `8.75 / 5.86`; `G140H/F070`: `8.75 / 4.28` |
| 6.00 | `G140M/F070LP` | `1225–1800` | `0.447`, `749` | 4.77 | **14.13 / 6.53** | `F100LP`: `11.64 / 6.85`; `G140H/F070`: `10.85` (`6.82` w/ gap on C IV) |
| 6.50 | `G140M/F070LP` | `1225–1680` | `0.555`, `802` | 3.67 | **19.68 / 9.50** | `F100LP`: `15.48 / 8.19`; `G140H/F070`: `14.55 / 6.28` |
| **7.00 (crossover)** | **`G140M/F100LP`** | **`1300–1980`** | `0.623`, `855` | **3.31** | **16.36 / 8.34** | `F070LP`: `13.42 / 5.17` (cuts at 1575 Å); `G140H/F100`: `14.77 / 6.86` |
| 8.50 | `G140M/F100LP` | `1300–1979` | `0.543`, `1016` | 5.22 | **13.49 / 6.53** | `G140H/F100`: `10.52` (`7.34` w/ gap on C IV) / `4.90` (`3.80`) |
| 9.50 | `G140M/F100LP` | `1300–1790` | `0.457`, `1124` | 8.21 | **9.47 / 4.21** | `G140H/F100`: `6.94 / 2.94` |

---

## 7. Convergence, Calibration-Model & Numerical Precision Checks

All checks below are stored directly in [summary.json](file://results/summary.json) (`convergence` and `full_prism_and_filters.validation_checks`):

| Check | Range Tested | Quantitative Result |
|---|---|---|
| **Full-PRISM cal polynomial degree** ($z=6, m=25, 4.77\text{ h}, 5\%$ floor) | `deg = 0 -> 1 -> 2 (fid.) -> 3` | With `5%` prior: $\ln B_{12} = +26.15 \to +7.57 \to +6.92 \to +5.47$ (`origAdv chi2 = 144.6 -> 26.8 -> 20.9 -> 19.2`); unconstrained `free`: $\ln B_{12} = +6.40 \to +3.89 \to +2.64$ (`chi2 = 25.0 -> 18.5 -> 15.1`) — higher-degree free polynomials further motivate G140M |
| **Full-PRISM blue cutoff $\lambda_{\rm rest,min}$** ($z=6, 4.77\text{ h}, 5\%/5\%$) | `1300 A (312 pix)` vs. `1225 A (316 pix)` | $\ln B_{12} = +6.924$ vs. $+7.089$; `origAdv chi2 = 20.90` vs. `21.97` (insensitive to 4 Ly$\alpha$-wing pixels) |
| **Matched-SNR magnitude invariance** ($z=6$, `G140M/F070LP` SNR=10) | $m_{\rm AB} = 24.00\text{ (0.89 h)} \to 27.00\text{ (171 h)}$ | `PRISM SNR_pix@1500`: `52.0 -> 63.3`; `5%/5%` $\ln B_{12}$: `+6.79 -> +7.03`; `origAdv chi2`: `20.1 -> 21.5`; `G140M dchi2`: `6.84 -> 6.67` (nearly invariant across 3 mag) |
| **Full-PRISM correlated covariance** (`5%/5%`, $4.77\text{ h}$) | $\ell_{\rm corr} = 0 \to 2 \to 5 \to 10\text{ pix}$ | `origAdv AUC`: `0.999 -> 0.986 -> 0.977 -> 0.975`; `prismAdv TPR`: `0.82 -> 0.35 -> 0.23 -> 0.22` (`+G140M 10h` restores `0.76–0.83`) |
| **Redshift filter crossover & `G140H` chip gap** (`5–9.5`) | $z = 5.0\text{--}9.5$, `0.037 μm` gap on C IV | `F070LP` optimal $5\le z\le 6.5$, `F100LP` overtakes at $z\approx 7.0$; `G140H` gap cuts $\Delta\chi^2$ by `30–37%` |
| **Full-PRISM `float32` vs. `float64` `ll_batch`** | `z=6, 10 h, free_quad` | $|\Delta\ln B_{12}| = 1.33\times 10^{-7}$ |
| **Full-PRISM `N_MC` convergence** (`z=6 prismAdv 10 h free_quad`) | `50 -> 100 -> 200 -> 400 -> 800` | AUC: `0.968 -> 0.946 -> 0.948 -> 0.939 -> 0.933`; TPR: `0.40 -> 0.34 -> 0.33 -> 0.32 -> 0.32`; FPR: `0.000 -> 0.005` |
| SB99 isochrone `n_sub` (`geneva_std_z004`) | `8 -> 16 -> 32` | `16 vs 32`: $\max|\Delta\log Q|=0.033$, RMS(UV)$=0.00645$ |
| SFH quadrature `dt_fine` (`A1`, `A3`) | `1.0 -> 0.5 -> 0.25 -> 0.125 -> 0.0625 Myr` | `A1 EW(Hb)`: `30.90 -> 28.11 -> 26.91 -> 26.64 -> 26.55 Å` (`1.3%` from `0.25` to `0.0625`) |
| LSF sampling `pix_per_resel` | `1.5 -> 2.2 -> 3.0 -> 4.4 -> 6.0` | Fisher $\sigma(f_{\rm esc})$: `0.043113 -> 0.043110` (5–6 digits) |
| 5D posterior grid size (`n_states`) | `4,389 -> 176,085 -> 559,572` | $\langle f_{\rm esc}\rangle$: `0.5409 -> 0.5426 -> 0.5422`; $\sigma$: `0.0497 -> 0.0415 -> 0.0414`; $\ln B_{12}$: `+26.16 -> +21.06 -> +21.54` |
| Legacy grating `N_MC` (`z6_G140M_ismM`, SNR=10) | `50 -> 100 -> 200 -> 400 -> 800` | AUC: `0.979 -> 0.981 -> 0.982 -> 0.978 -> 0.978`; TPR: `0.54 -> 0.56 -> 0.53 -> 0.54 -> 0.53` |
| UV continuum-norm $E(B-V)$ invariance | `E(B-V) = 0.00 vs 0.10` | $\mathrm{RMS} = 0.00054$ |

---

## 8. Weakest Step, Assumptions & Still Open

- **Weakest steps:** (1) Single-zone deterministic step/burst SFH (fixed $t_{\rm form}=100\text{ Myr}$ for the fitting grid and fixed $T_e=1.5\times 10^4\text{ K}$), omitting stochastic multi-burst SFHs and rest-optical metal lines (such as `[O III]/Hbeta`, which can provide extra leverage in PRISM when metallicity/ionization is modeled); (2) parametric white/exponential pixel-covariance and low-order multiplicative polynomial calibration models in PRISM (Sec. 4.2 shows that even $\ell_{\rm corr}=2\text{--}5\text{ pix}$ correlation substantially lowers PRISM's $B_{12}>100$ TPR, underscoring the need for full empirical NIRSpec covariance matrices and non-polynomial slit-loss models); (3) native SPS resolution caps ($R=3860$ SB99 WM-Basic, $R\sim 1500$ BPASS) limiting $R\ge 5000$ ELT narrow-line forecasts; and (4) **dominant SPS model-mismatch bias** (binaries vs. single stars, rotation, $t_{\rm form}$, outflow velocity) in **both** full PRISM and gratings once continuum $\mathrm{SNR}\gtrsim 10$.
- **Still open:** (i) Empirical validation on real deep JWST/NIRSpec full-PRISM and filter-matched G140M/G140H spectra of bright or lensed `2507.01096` leakers and future ELT/HARMONI–MOSAIC spectra of faint $z>7$ candidates; (ii) higher-resolution ($R\ge 10{,}000$) public binary + rotating + $\alpha$-enhanced UV SPS libraries; (iii) multi-burst stochastic SFHs and 3D radiation-transfer ISM models; and (iv) direct empirical $C_f$ extraction from unsaturated/saturated LIS+HIS lines alongside stellar wind modeling for remnant-leaker candidates.

---

## 9. Exact Reproduction Commands

Requires Python 3.10+ with `requirements.txt` (`numpy`, `scipy`, `matplotlib`). Runs on **1 CPU core** (`<1 GB` RAM; `data/bpass_fast/` is bundled offline, while Starburst99 `galaxy.tar.gz` downloads cleanly from STScI without authentication):

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
mkdir -p .tmp/sb99/full .tmp/sb99/standard .tmp/results
curl -sL -o .tmp/sb99/galaxy.tar.gz https://massivestars.stsci.edu/starburst99/src/galaxy.tar.gz
curl -sL -o .tmp/sb99/Standard.zip https://massivestars.stsci.edu/starburst99/src/Standard.zip
tar -xzf .tmp/sb99/galaxy.tar.gz -C .tmp/sb99/full
rm -f .tmp/sb99/full/galaxy
python3 -c "import zipfile; zipfile.ZipFile('.tmp/sb99/Standard.zip').extractall('.tmp/sb99/standard')"
python3 sb99_synth.py --sb99-dir .tmp/sb99/full --std-dir .tmp/sb99/standard --validate-only
python3 sb99_synth.py --sb99-dir .tmp/sb99/full --n-sub 16 --out-dir .tmp/sb99_ssp
python3 exposure_time.py --out-json results/exposure_table.json
python3 -u run_experiments.py --sb99-dir .tmp/sb99_ssp --bpass-dir data/bpass_fast --out-dir results --n-mc 200 --seed 42
python3 make_figures.py --sb99-dir .tmp/sb99_ssp --bpass-dir data/bpass_fast --results-dir results --exp-json results/exposure_table.json --fig-dir figures
```
*(The full pixel-level PRISM + filter-specific suite can also be run standalone via `python3 full_prism_grating.py --sb99-dir .tmp/sb99_ssp --bpass-dir data/bpass_fast --out-json .tmp/results/full_prism_grating.json --n-mc 200 --seed 42`, or fast validation checks via `--checks-only`.)*

### Files in this submission
- `solution.md` — this report
- `result.json`, `ISSUE.md`, `RESPONSE.md` — structured summary, revised issue text, and point-by-point reviewer reply
- `sb99_synth.py`, `uv_fesc_engine.py`, `exposure_time.py`, `full_prism_grating.py`, `run_experiments.py`, `make_figures.py`, `fetch_bpass_fast.py`, `requirements.txt`
- `results/{summary.json, contours.npz, exposure_table.json}`
- `data/{sb99_sha256.txt, bpass_fast/*.npz, bpass_fast/manifest.json}`
- `figures/fig1_degeneracy_and_profiles.png` .. `fig5_systematics_and_exposure.png`
