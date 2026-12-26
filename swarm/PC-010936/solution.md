# Breaking the Lyman-Continuum Escape vs. Recent-Quenching Degeneracy via Rest-UV Stellar Absorption (PC-010936)

## Executive Summary

**Answer (`verdict = result`, scoped to the stated SPS/picket-fence/step-and-burst SFH models and Jakobsen et al. 2022 JWST/NIRSpec noise budget).**
Rest-frame UV stellar wind and photospheric absorption lines **break the ongoing-leaker vs. recent-quenching impostor degeneracy for individual PRISM-selected galaxies** — *but only inside a sharp, quantitatively mapped operating window*, and **cannot confirm $f_{\rm esc} > 0$ in remnant leakers** once massive O stars vanish:

1. **Ongoing leaker vs. recent-quenching impostor (fixed SPS model):**
   - For a fiducial $z = 6$, $Z = 0.2\,Z_\odot$ ongoing leaker (`A1`: $f_{\rm esc} = 0.55$, $E(B-V)=0.02$) paired with its **exact worst-case $f_{\rm esc}=0$ PRISM-matched impostor** (`AdvImp`: $t_{\rm quench}=20\text{ Myr}$, $D=5\times$, $Z=0.1\,Z_\odot$, $E(B-V)=0$, $\chi^2_{\rm PRISM} = 0.237$), **PRISM alone fails** ($\mathrm{AUC}_{\rm NP} = 0.635$, $\sigma(f_{\rm esc}) = 0.208$).
   - Adding **JWST/NIRSpec G140M ($R=1000$, ISM cores masked)** slashes $\sigma(f_{\rm esc})$ to **`0.045`** at $\mathrm{SNR}_{\rm resel}=10$ (**`0.044`** at $\mathrm{SNR}_{\rm resel}=20$, hitting the PRISM $\mathrm{EW}(\mathrm{H}\beta,\mathrm{H}\alpha)$ floor) and yields exact 5D Bayes-factor separation **`AUC = 0.973`** (`TPR = 0.53`, `FPR = 0.01` at $B_{12}>100$) at $\mathrm{SNR}_{\rm resel}=10$, and **`AUC = 1.000`** (`TPR = 0.93`, `FPR = 0.00`, $\ln B_{12} = +10.68$ vs. $-1.16$) at $\mathrm{SNR}_{\rm resel}=20$.
   - At **$z = 8.5$** (loss of $\mathrm{H}\alpha$ **and** a $\lambda_{\rm rest} < 1300\,\mathrm{\AA}$ DLA/Ly$\alpha$ damping-wing mask matching `2507.01096`), **PRISM alone is strictly rank-deficient** ($\sigma(f_{\rm esc}) = \infty$, box-prior-regularized $0.107$). Rest-UV **G140H ($R=2700$, ISM-masked)** restores full rank and achieves $\sigma(f_{\rm esc}) = 0.078$ (the $\mathrm{H}\beta$-only floor), $\ln B_{12} = +10.43$ vs. $-1.37$, and `AUC = 0.998` (`TPR = 0.71`, `FPR = 0.00`) at $\mathrm{SNR}_{\rm resel}=10$ (`1.000`, `TPR = 0.95` at $\mathrm{SNR}_{\rm resel}=20$). At ultra-low metallicity **$Z = 0.05\,Z_\odot$** ($z=8.5$, DLA-masked), weaker winds raise the threshold to $\mathrm{SNR}_{\rm resel} \approx 20$ (`AUC = 0.981`, `TPR = 0.64`, `FPR = 0.01`; `0.997` at $\mathrm{SNR}_{\rm resel}=30$).
   - **Independent BPASS v2.2.1 (`imf_chab300`, binary) cross-check** confirms the same separation: `A1_leaker_Z02` jumps from $\ln B_{12} = +3.30$ (PRISM) to **`+26.00`** ($R=1000$) and **`+36.47`** ($R=1500$) at $\mathrm{SNR}_{\rm resel}=20$, while all three quenched impostors (`A2`, `A3`, `A4`) drop from $+1.34$ to $+1.98$ (PRISM) to **$-0.96$ to $-2.46$** ($R=1000$) and **$-1.06$ to $-2.50$** ($R=1500$).

2. **Resolution scaling law — why G140M beats G140H at fixed JWST observing time:**
   - Because dominant O-star wind features (N V $\lambda 1240$, C IV $\lambda 1550$ blueshifted wing and red P-Cygni peak) have FWHM $\sim 500\text{--}2500\text{ km s}^{-1}$ (mostly resolved at $R = 1000$), **at fixed $\mathrm{SNR}_{\rm resel}$** $\Delta\chi^2$ rises roughly linearly with $R$: `58.1` at $R=1000$, `194.8` at $R=2700$, `414.4` at $R=5000$ for `A1 vs. AdvImp`, $\mathrm{SNR}_{\rm resel}=20$, ISM-masked (note $\Delta\chi^2_{2700}/\Delta\chi^2_{1000} = 3.35\times > 2.70\times$ because the wind profiles still sharpen by $+24\%$ above $R=1000$).
   - **At fixed $\mathrm{SNR}/\mathrm{\AA}$**, $\Delta\chi^2$ plateaus once features are resolved.
   - **At fixed detector-noise-limited JWST exposure time** (Jakobsen et al. 2022, `arXiv:2202.03305`), $\mathrm{SNR}_{\rm resel} \propto \mathrm{PCE}/R$, so asymptotic already-resolved $\Delta\chi^2 \propto \mathrm{PCE}^2 / R$ gives **$(0.38/0.33)^2 \times (2700/1000) = 3.58\times$** in favor of G140M. Including the measured $+24\%$ profile sharpening and exact $m_{\rm AB}=25, z=6$ exposure-time ratio ($t_H/t_M = 79.24/10.13 = 7.82\times$), **G140M actually outperforms G140H by `2.33×` in $\Delta\chi^2$** for `A1 vs. AdvImp` at fixed JWST time (Fig. 2, right panel).

3. **Remnant leakers (e.g., JADES-GS8-RL-1, `2501.09070`) cannot be verified as leakers by stellar absorption alone:**
   - Rest-UV stellar absorption constrains the **recent SFH** ($t_{\rm quench}$, $D$, $Z$) — *not* $f_{\rm esc}$ directly. It constrains $f_{\rm esc}$ only indirectly by pinning $\xi_{\rm ion} = Q(\mathrm{H}^0)/L_\nu(1500)$ inside $\mathrm{EW}(\mathrm{H}\beta) \propto (1-f_{\rm esc})\xi_{\rm ion}$.
   - For **`A5_RL1_z85`** ($z=8.5$, burst $t_{\rm form}=70\text{ Myr}$, $t_{\rm quench}=30\text{ Myr}$, $D=1000$, $Z=0.05\,Z_\odot$, $f_{\rm esc}=0.50$), stellar absorption locks onto the quenched SFH ($P(\mathrm{quenched}) = 1.00$), but $\mathrm{EW}(\mathrm{H}\beta)$ is only **`0.25 Å`** in SB99 (`0.50 Å` at $f_{\rm esc}=0$) and **`2.61 Å`** in BPASS v2.2.1 (`5.21 Å` at $f_{\rm esc}=0$), leaving **$f_{\rm esc}$ completely unconstrained** (Fisher $\sigma(f_{\rm esc}) = 18.7\text{--}33.5$ for JWST G140H/G140M, $14.4$ at $R=5000$; flat/edge-skewed vertical posterior spanning $f_{\rm esc} \in [0,1]$; $\ln B_{12} = +1.17\text{ to }+1.64$ in SB99, $+2.09\text{ to }+2.28$ in BPASS; $\mathrm{AUC}_{\rm NP} = 0.515$). Even a young remnant leaker (`A6`: $t_{\rm quench}=10\text{ Myr}$, $D=100$, $f_{\rm esc}=0.50$) remains below $B_{12}=100$ ($\ln B_{12} = +1.30\text{ to }+1.55$ SB99; $+2.84\text{ to }+2.88$ BPASS).
   - **Only directly coupling to saturated ISM covering fractions** ($C_f = 1 - f_{\rm esc}$, Gazagnes et al. 2020; Saldaña-López et al. 2022) breaks the remnant-leaker degeneracy ($\ln B_{12} = +390.81$, $f_{\rm esc} = 0.473 \pm 0.033$ for `A5_RL1`; $+378.94$, $0.470 \pm 0.035$ for `A6`; and $+568.10$, $0.544 \pm 0.037$ for `A1`).

4. **Real-world JWST feasibility (`Jakobsen et al. 2022`, Appendix A.1, Tables 5–6):**
   - For the **brightest** `2507.01096` Table 4 candidates (`abell2744-2756_110003`, $z=5.67, m_{\rm AB}=24.00$; `capers-6368_24063`, $z=6.03, m_{\rm AB}=24.79$), **G140M reaches $\mathrm{SNR}_{\rm resel}=10\text{--}20$ in $1.8\text{--}7.3\text{ h}$ ($m_{\rm AB}=24.0$) and $\sim 8\text{--}32\text{ h}$ ($m_{\rm AB}=24.8$)** (3-shutter nod; $\sim 30\%$ less with master-sky subtraction).
   - For **typical faint `2507.01096` leakers** (`capers-6368_22431`, $m_{\rm AB}=26.64$; `abell2744-3073_15672`, $m_{\rm AB}=27.25$) and **`JADES-GS8-RL-1`** (`F150W = 29.59 ± 2.91 nJy`, $m_{\rm AB}=27.72$, $z=8.5$), G140M requires **`269–1,075 h`** (`180–720 h` master-sky) for $\mathrm{SNR}_{\rm resel}=5\text{--}10$ (**`2,274–9,098 h`** in G140H), placing individual rest-UV absorption confirmation beyond practical JWST allocations without strong lensing magnification ($\mu \gtrsim 5\text{--}10$) or 39 m ELT-class apertures (HARMONI/MOSAIC).

5. **Astrophysical model mismatch dominates over photon noise:**
   - Cross-fitting a **BPASS v2.2.1 binary `A1` leaker ($f_{\rm esc}=0.55$) with SB99 WM-Basic single-star templates** produces a catastrophic false negative: $\langle f_{\rm esc}\rangle = 0.005$ ($\ln B_{12} = -5.24$, $P(Q)=1.000$, $\chi^2 = 1764.6$).
   - Fitting a **single-star (`BPASS sin`) $f_{\rm esc}=0$ quenched impostor ($t_q=10\text{ Myr}, D=10$) with binary (`BPASS bin`) templates** produces a **stealthy false positive**: $\langle f_{\rm esc}\rangle = 0.466$ ($\ln B_{12} = +3.53$, good $\chi^2 = 9.5$!).
   - By contrast, dust-law mismatch (`SMC` vs `Calzetti`: $\langle f_{\rm esc}\rangle = 0.513 \pm 0.042, \chi^2 = 0.3$), dust geometry (`uniform` vs `picket-fence`: $0.503 \pm 0.042, \chi^2 = 0.2$), and `[α/Fe]=+0.4` vs `0.0` (within BPASS v2.3: $\Delta f_{\rm esc} = 0.005$) are comparatively mild.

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
| Jakobsen et al. (2022) | `arXiv:2202.03305` (A&A 661, A80) | Sec. 3.3, Table 3, App. A.1 Tables 5–6, Eqs. (1)–(10) | Official JWST/NIRSpec overview and first-principles IRS$^2$ SNR model used verbatim in `exposure_time.py`. |
| Blue Jay Survey (2025) | `arXiv:2510.11775` | Abstract, Table 2 context | Deep NIRSpec G140M (13 h), G235M (3.2 h), G395M (1.6 h) rest-optical continuum survey at cosmic noon (independent sanity benchmark on G140M depth). |

**Search log (all executed 2026-12-25/26, zero CAPTCHA/gate bypasses):**
- Web searches: `"2507.01096" OR "Giovinazzo" "Breaking Through the Cosmic Fog" "absorption" OR "quenching"`; `"2501.09070" OR "JADES-GS8-RL-1" "remnant leaker" "Zapped then Napped"`; `"2607.22834" "Reionization driven by the few"`; `"rest-UV" OR "stellar absorption" "escape fraction" "recent quenching" OR "remnant leaker" JWST 2025 OR 2026 arXiv`; `"Binggeli" "Zackrisson" 2018 MNRAS "escape fraction" OR "Lyman continuum"`; `"C IV" "N V" OR "S V 1502" OR "O V 1371" "stellar absorption" "escape fraction" "quench" JWST 2024 OR 2025 OR 2026`; `"BPASS" OR "Starburst99" high resolution UV spectra download zenodo OR auckland OR stsci "v2.2" OR "v2.3" OR "WM-Basic"`; `"remnant leaker" OR "mini-quenched" "NIRSpec" "grating" OR "G140M" OR "G140H" OR "stellar absorption" 2025 OR 2026 arXiv`; `"C IV" "1550" "N V" "1240" "recent quenching" OR "bursty" "escape fraction" OR "f_esc" z>5 JWST`; `"Chisholm" "2022" "beta" "escape fraction" "2207" OR "2208" "MNRAS"`; `"Katz" "2023" "remnant leaker" "SPHINX" OR "escape fraction" "quenched"`; `"thesan-zoom" "remnant" "leaker" 2026 OR 2025 arXiv OR MNRAS`; `"ELT" "HARMONI" "ANDES" "MOSAIC" resolving power R=3000 OR R=5000 OR R=7000 OR R=10000 sensitivity m_AB`; `"Gazagnes" "2020" OR "Saldana-Lopez" "2022" "Si II" "C II" "O I" "picket-fence" "escape fraction" "covering fraction"`; `"Lyman-continuum" OR "LyC" "escape fraction" "C IV" "N V" "O V 1371" "S V 1502" "quenching" "degeneracy" 2025 OR 2026`; `site:jwst-docs.stsci.edu "NIRSpec Dispersers and Filters" PRISM G140M G235M G140H G235H resolving power`; `site:jwst-docs.stsci.edu "NIRSpec Sensitivity"`; `"Jakobsen" 2022 "NIRSpec" "A&A" "2202.03305"`.
- arXiv searches: `Lyman continuum leakage versus quenching`; `stellar absorption escape fraction quenching`; `Chisholm "stellar wind" metallicities ages starburst99`; `"remnant leaker"`; `"Giovinazzo" "escape"`; `"P-Cygni" "JWST" "NIRSpec" z>5`; `"O V" "1371" "JWST"`; `"S V" "1502" "JWST"`; `"G140H" "C IV" "P-Cygni"`; `"G140M" "stellar absorption" z`.

*(Note: Zenodo returned HTTP 403 anti-bot challenge and was skipped entirely. STScI Starburst99 v7.0.1 and Warwick BPASS-in-Browser API served public data cleanly with HTTP 200 and zero authentication.)*

---

## 2. Real SPS Spectral Synthesis & Forward Model Validation

### 2.1 Dual Real SPS Libraries (Zero Cartoon Line Profiles)

1. **Starburst99 v7.0.1 WM-Basic + PoWR + Lejeune (`sb99_synth.py`):**
   - Downloaded directly from `https://massivestars.stsci.edu/starburst99/src/galaxy.tar.gz` (SHA-256 recorded in [sb99_sha256.txt](file://data/sb99_sha256.txt): `2231a62a1a7a11d3d90cdeb2acce2d05a3bf54680348e1db0334c5a093b5e5b1`), plus `WM-Basic-UV-Spectra.zip` and `Standard.zip` (note: the bundled Solaris SPARC binary was deleted and never executed).
   - Pure-Python isochrone synthesis (EEP-aligned mass interpolation, Kroupa IMF $\alpha=1.3,2.3$ on $[0.1,0.5,100]\,M_\odot$, `n_sub=16`) matching Starburst99's `galaxy.f` atmosphere selection:
     - **WM-Basic expanding-atmosphere non-LTE UV spectra** (`ifa_line/cont_*.txt`, $900\text{--}2998.4\,\mathrm{\AA}$, 4200 pixels, constant $\lambda/\Delta\lambda = 3860$, $\Delta v = 77.6\text{ km s}^{-1}$) with nearest-atmosphere metric $d^2 = (\Delta\log_{10} T_{\rm eff})^2 + 5(\Delta\log g)^2$.
     - **PoWR WN/WC Wolf-Rayet spectra** (`PoWR-{WN,WC}-Z*.txt`), **Lejeune `lcb97_*.flu`** broadband continua, and **Pauldrach `WMbasic_OB_Z*.dat`** ($4\pi H_\lambda$ Eddington-to-physical flux factor, `galaxy.f:852`; nearest-atmosphere metric $d^2 = 100(\Delta\log_{10} T_{\rm eff})^2 + (\Delta\log g)^2$ with $(T_{\rm eff}/T_{\rm model})^4$ bolometric scaling) for $Q(\mathrm{H}^0)$.
   - 11 synthesized SSP cubes spanning 113 ages ($0.5\text{--}200\text{ Myr}$): Geneva standard (`modc001, 004, 008, 020, 040`, $Z = 0.001\text{--}0.040$), Geneva non-rotating (`Z0020v00`, `Z0140v00`), and Geneva rotating (`Z0020v40`, `Z0140v40`, plus `m13` low-$Z$ wind variants).

   **Validation directly against STScI official `standard.ifaspec`, `standard.quanta`, and `standard.ewidth` (`Z0140v00`, instant burst $10^6\,M_\odot$; `dlogL_1500^tot` includes nebular continuum — pure-stellar `--validate-only` values are $-0.054, -0.007, -0.016, -0.014, +0.014, -0.009, +0.006, -0.031$ dex at $2, 4, 6, 8, 10, 20, 30, 40\text{ Myr}$):**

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

   *\*Peak Wolf-Rayet phase at 4.0 Myr where nearest-neighbor PoWR differs from interpolated CMFGEN WR models; outside 4 Myr, $\Delta\log Q(\mathrm{H}^0) \le 0.076$ dex and total $L_{1500}$ agrees to 1.1–4.7%.*

2. **BPASS v2.2.1 & v2.3 (`fetch_bpass_fast.py`, bundled compactly in `data/bpass_fast/` with SHA-256 [manifest.json](file://data/bpass_fast/manifest.json); CC BY-NC 4.0, public Warwick BPASS-in-Browser API):**
   - 14 real SSP populations fetched from `https://bib.warwick.ac.uk/api/v1/populations/{id}/sed?age_index=...` (18 ages from $1.0$ to $501\text{ Myr}$, native $1\,\mathrm{\AA}$ sampling $\Rightarrow R_{\rm nat} \approx 1500$ at $1500\,\mathrm{\AA}$):
     - Fiducial `2507.01096` grid: `v2.2.1 imf_chab300 bin` at $Z \in \{10^{-4}, 0.001, 0.002, 0.004, 0.008, 0.020\}$.
     - Systematics: `sin` (single stars), `imf_chab100` ($M_{\max}=100\,M_\odot$), `v2.3 imf135_300` with $[\alpha/\mathrm{Fe}]=0.0$ (`a+00`) and $+0.4$ (`a+04`) at $Z=0.002, 0.004$.
   - Binary mass transfer sustains $\log_{10} Q(\mathrm{H}^0)$ at $10\text{ Myr}$ (`z004`) by **`+0.72 dex` ($5.2\times$)** relative to single stars (`51.41` vs. `50.69`), and drives strong He II $\lambda 1640$ emission ($\mathrm{EW} = -2.03\,\mathrm{\AA}$ at $5\text{ Myr}$, $-1.18\,\mathrm{\AA}$ at $10\text{ Myr}$ in `v2.3 a+04`, vs. $+0.82\,\mathrm{\AA}$ absorption in SB99 single stars).

### 2.2 Picket-Fence + Nebular + ISM Forward Model (`uv_fesc_engine.py`)

Matching Giovinazzo et al. (`2507.01096`, Sec. 3.1; Zackrisson et al. 2013), let $L_\lambda^{\rm neb,0} = Q(\mathrm{H}^0)\,\ell_\lambda^{\rm neb}(T_e=1.5\times 10^4\text{ K}, n_e=100\text{ cm}^{-3})$ be the intrinsic ($f_{\rm esc}=0$) nebular continuum (Osterbrock & Ferland 2006 H I + He I free-free, free-bound $n\ge 2$, and Nussbaumer & Schmutz 1984 two-photon emission), and Case B $L(\mathrm{H}\beta)/Q(\mathrm{H}^0) = 4.78\times 10^{-13}(T_e/10^4\text{ K})^{-0.05}\text{ erg photon}^{-1}$ (Storey & Hummer 1995 approximation: $4.68\times 10^{-13}$ at $1.5\times 10^4\text{ K}$). Then:
$$L_\lambda^{\rm obs} = f_{\rm esc}\,L_\lambda^\star + (1 - f_{\rm esc})\,(L_\lambda^\star + L_\lambda^{\rm neb,0})\,10^{-0.4 E(B-V) k(\lambda)}.$$
*(Self-consistency checks: we fixed both an early double-factor of $(1-f_{\rm esc})$ on `l_neb_uv`/`l_neb_opt` inside `observe()` and an `ebv=0` UV approximation inside `BayesianGrid` for `z6_G140H_coup` and `z6_G140H_nebUV`. Those two configs now evaluate the exact `(sfh, z, f_esc, E(B-V))` continuum-normalized UV model on the fly via rank-3 continuum projection, passing strict noiseless assertions across all 11 Bayesian grids: $\max|\Delta\text{PRISM}| < 10^{-3}$ [measured $\le 5.0\times 10^{-6}$] and $\mathrm{RMS}(\Delta y_{\rm UV}) < 10^{-4}$ [measured $\le 4.1\times 10^{-6}$ at $E(B-V)=0.00, 0.02, 0.10$].)*

- **SFH:** `step` mode has constant SFR $= 1$ for lookback $t \in (t_{\rm quench}, t_{\rm form}=100\text{ Myr}]$ and $1/D$ for $t \in [0, t_{\rm quench}]$; `burst` mode (for `JADES-GS8-RL-1`) forms stars over $[t_{\rm quench}, t_{\rm form}=70\text{ Myr}]$ and drops by $D=1000$ for $t \le t_{\rm quench}=30\text{ Myr}$.
- **PRISM observables:** $\beta_{\rm UV}$ (Calzetti 1994 windows, $\sigma_\beta = 0.05$), Balmer break $F_\nu(4150\text{--}4250)/F_\nu(3400\text{--}3600)$ ($\sigma_{\rm BB} = 0.10$), $\mathrm{EW}_0(\mathrm{H}\beta)$ ($\sigma = \max(5\,\mathrm{\AA}, 0.12\,\mathrm{EW})$), and $\mathrm{EW}_0(\mathrm{H}\alpha)$ at $z=6$ only ($\sigma = \max(15\,\mathrm{\AA}, 0.10\,\mathrm{EW})$; absent at $z=8.5$).
- **Rest-UV grating observables:** continuum-normalized spectrum (data-driven quadratic log–log fit to Calzetti 1994 line-free windows; invariance between $E(B-V)=0$ and $0.10$ verified to $\mathrm{RMS}=0.00054$), sampled at 2.2 pixels per FWHM resolution element ($\mathrm{SNR}_{\rm pix} = \mathrm{SNR}_{\rm resel}/\sqrt{2.2}$, Jakobsen et al. 2022).
- **ISM contamination & masks:** partial-covering LIS (`Si II 1260/1304/1526`, `O I 1302`, `C II 1334`, `Fe II 1608`, `Al II 1670`) and HIS (`N V 1238/1242`, `Si IV 1394/1403`, `C IV 1548/1551`) lines with outflow $v_{\rm out}=-150\text{ km s}^{-1}$, $b=80\text{ km s}^{-1}$; ISM-masked mode removes $[-300, +150]\text{ km s}^{-1}$ around HIS and $[-350, +200]\text{ km s}^{-1}$ around LIS cores.

### 2.3 JWST/NIRSpec Noise Model Validation (`exposure_time.py`)

Direct implementation of Jakobsen et al. (`2202.03305`) Appendix A.1, Tables 5–6, Eqs. (1)–(10) (`NRSIRS2RAPID`, $n_g=70, m=1, t_{\rm sub}=1006.7\text{ s}$, $n_{\rm pix}=8$, 3-shutter nod $n_B=2$):
- Requirement 1 (PRISM $3\,\mu\text{m}$, $132\text{ nJy}$, $10{,}067\text{ s}$; expected $\sim 60\%$ margin over $\mathrm{S/N}=10$): **`15.27` (NRS2) / `16.55` (NRS1)**.
- Requirement 2 (G235M $2\,\mu\text{m}$, $5.72\times 10^{-19}\text{ erg s}^{-1}\text{ cm}^{-2}$ line, $100{,}671\text{ s}$; expected $\sim 100\%$ margin over $\mathrm{S/N}=10$): **`21.55` (NRS1)**.

---

## 3. Degeneracy Landscape, Fisher Bounds & Feature Budget

![Degeneracy and Rest-UV Profiles](figures/fig1_degeneracy_and_profiles.png)

### 3.1 Exact Worst-Case PRISM Impostors (SB99 WM-Basic, $z=6$)

- **`A1_leaker_Z02`** ($Z=0.004\,[0.2\,Z_\odot]$, ongoing, $f_{\rm esc}=0.55$, $E(B-V)=0.02$): $\beta_{\rm UV}=-2.637$, $\mathrm{BB}=1.523$, $\mathrm{EW}(\mathrm{H}\beta)=26.9\,\mathrm{\AA}$, $\mathrm{EW}(\mathrm{H}\alpha)=158.3\,\mathrm{\AA}$.
  Its closest $f_{\rm esc}=0$ quenched impostor **`AdvImp`** is $t_{\rm quench}=20.0\text{ Myr}$, $D=5\times$, $Z=0.002\,[0.1\,Z_\odot]$, $E(B-V)=0.00$: $\beta_{\rm UV}=-2.646$, $\mathrm{BB}=1.554$, $\mathrm{EW}(\mathrm{H}\beta)=28.2\,\mathrm{\AA}$, $\mathrm{EW}(\mathrm{H}\alpha)=161.2\,\mathrm{\AA}$ (**$\chi^2_{\rm PRISM} = 0.237$**, completely indistinguishable!).
- **`A1_leaker_Z005`** ($Z=0.001\,[0.05\,Z_\odot]$, ongoing, $f_{\rm esc}=0.55$, $E(B-V)=0.02$): closest $f_{\rm esc}=0$ impostor is $t_{\rm quench}=6.0\text{ Myr}$, $D=3\times$, $Z=0.001$, $E(B-V)=0.00$ (**$\chi^2_{\rm PRISM} = 0.306$**).

### 3.2 Cramér–Rao Lower Bounds $\sigma(f_{\rm esc})$ and $\sigma(t_{\rm quench})$

*(Note: when $t_{\rm quench}=0$, $\partial/\partial\log_{10} D \equiv 0$, so Fisher is evaluated on the 4 active parameters $(t_q, f_{\rm esc}, \log_{10} Z, E(B-V))$. Under-determined systems with $\lambda_{\min} \le 10^{-9}\lambda_{\max}$ are reported as `INF` with box-prior-regularized value in parentheses. ELT resolutions $R > R_{\rm grid} = 3860$ are flagged as library-resolution-limited.)*

| Benchmark Case | PRISM only $\sigma(f_{\rm esc})$ | G140M ($R=1000$) SNR=5 / 10 / 20 | G140H ($R=2700$) SNR=5 / 10 / 20 | ELT ($R=5000$)* SNR=5 / 10 / 20 | $\sigma(t_q)$ [Myr] G140H@20 |
|---|---:|---:|---:|---:|---:|
| `A1_ongoing_Z02` ($z=6$, ISM-m) | 0.208 | 0.051 / 0.045 / **0.044** | 0.045 / 0.044 / **0.043** | 0.044 / 0.043 / **0.043** | **0.28** |
| `A1_ongoing_Z005` ($z=6$, ISM-m) | 0.463 | 0.249 / 0.172 / **0.103** | 0.184 / 0.112 / **0.068** | 0.146 / 0.086 / **0.056** | **2.86** |
| `A1_ongoing_z85` ($z=8.5$, DLA, ISM-m) | `INF` (reg 0.107) | 0.080 / 0.078 / **0.078** | 0.078 / 0.078 / **0.078** | 0.078 / 0.078 / **0.077** | **0.29** |
| `A3_mild_D5_tq10` ($z=6$, ISM-m) | `INF` (reg 0.493) | 1.155 / 0.597 / **0.322** | 0.672 / 0.360 / **0.212** | 0.489 / 0.272 / **0.175** | **3.14** |
| `A5_RL1_z85` ($z=8.5$, DLA, ISM-m) | `INF` (reg 0.499) | 128.0 / 64.6 / **33.5** | 63.7 / 33.0 / **18.7** | 42.2 / 22.9 / **14.4** | **6.18** |

![Fisher Resolution and Exposure Time Scaling](figures/fig2_fisher_resolution_snr.png)

**Physical ceiling:** At $Z=0.2\,Z_\odot$, $\sigma(f_{\rm esc})$ saturates at **`0.043–0.044`** ($z=6$, H$\beta$+H$\alpha$) and **`0.078`** ($z=8.5$, H$\beta$ only) because once rest-UV pins $\xi_{\rm ion}$, the residual error is set purely by the PRISM Balmer-line EW uncertainties ($\sigma_{\rm EW}/\mathrm{EW} \sim 0.10\text{--}0.12$).

### 3.3 Per-Feature Information Budget (`A1` vs. `AdvImp`, $\mathrm{SNR}_{\rm resel}=20$)

| Feature (rest Å) | $\Delta\chi^2$ $R=100$ | $\Delta\chi^2$ $R=1000$ clean (ISM-m) | $\Delta\chi^2$ $R=2700$ clean (ISM-m) | $\Delta\chi^2$ $R=5000$* clean (ISM-m) | Fisher $\sigma(f_{\rm esc})$ R=2700 (ISM-m) | Notes |
|---|---:|---:|---:|---:|---:|---|
| `N V` (1228–1245) | 0.5 (0.4) | 26.2 (21.1) | **72.9 (59.7)** | 137.0 (112.4) | 0.050 (0.054) | #1 line; **lost if $z\ge 7$ DLA mask** |
| `C IV full` (1530–1560) | 0.6 (0.5) | 22.3 (19.7) | **64.9 (55.4)** | 124.9 (108.2) | 0.046 (0.047) | Survives DLA mask |
| — `C IV wind blue` (1533–1546.5) | 0.5 (0.5) | 16.0 (16.0) | **42.8 (42.8)** | 81.8 (81.8) | 0.049 (0.049) | **Zero ISM-core loss** |
| — `C IV wind red` (1551.8–1559) | 0.0 (0.0) | 3.5 (3.5) | **8.4 (8.4)** | 17.9 (17.9) | 0.054 (0.054) | Clean red P-Cygni peak |
| `Si IV` (1380–1412) | 0.0 (0.0) | 1.8 (1.7) | 7.6 (7.1) | 17.1 (16.1) | 0.053 (0.054) | Survives DLA mask |
| `C III` (1245–1250.5) | 0.0 (0.0) | 1.9 (1.9) | 6.4 (6.4) | 12.0 (12.0) | 0.049 (0.049) | Clean; **lost if DLA mask** |
| `Fe V` (1345–1366) | 0.0 (0.0) | 1.0 (1.0) | 3.7 (3.7) | 8.6 (8.6) | 0.064 (0.064) | Clean, survives DLA |
| `Fe V` (1422–1435) | 0.0 (0.0) | 0.8 (0.8) | 3.7 (3.7) | 8.8 (8.8) | 0.064 (0.064) | Clean, survives DLA |
| `O V` (1366–1376.5) | 0.0 (0.0) | 1.1 (1.1) | 3.7 (3.7) | 7.3 (7.3) | 0.065 (0.065) | Clean O-star tracer, survives DLA |
| `Fe III` (1920–1975) | 0.0 (0.0) | 0.5 (0.5) | 1.7 (1.7) | 3.6 (3.6) | **0.044 (0.044)** | Anchors B-star + $Z$ ($\sigma_{t_q}=0.51\text{ Myr}$!) |
| `He II` (1633–1648) | 0.0 (0.0) | 0.3 (0.3) | 1.6 (1.6) | 4.3 (4.3) | 0.063 (0.063) | Stronger in BPASS binaries |
| `Si III` (1292–1300.5) | 0.0 (0.0) | 0.4 (0.4) | 1.5 (1.5) | 3.5 (3.5) | 0.062 (0.062) | **Lost if DLA mask** |
| `S V` (1498–1506) | 0.0 (0.0) | 0.1 (0.1) | 0.9 (0.9) | 2.3 (2.3) | 0.147 (0.147) | Narrowest; needs $R\gtrsim 5000$ |
| **TOTAL 1225–1980 Å** | 1.5 (1.3) | 66.6 (58.1) | **220.4 (194.8)** | 462.2 (414.4) | 0.043 (0.043) | Full $z=5\text{--}6$ window |
| **TOTAL 1300–1980 Å** | 0.8 (0.7) | 37.5 (34.2) | **136.7 (124.5)** | 302.7 (279.8) | 0.043 (0.043) | **64% retained under $z\ge 7$ DLA mask** |

*(Note: `C III λ1175` lies blueward of Ly$\alpha$ and is attenuated by the neutral IGM at $z \gtrsim 5$, so it is excluded from all $z=5\text{--}9$ budgets.)*

---

## 4. Exact 5D Bayesian Posteriors, Remnant Leakers & ROC/AUC

Exact marginalized posteriors on $(t_{\rm quench} [17], D [9], Z [5], f_{\rm esc} [21], E(B-V) [13])$ (`176,085` grid points; equal 50/50 prior on ongoing vs. quenched, and uniform $f_{\rm esc} \in (0,1]$ vs. point mass $f_{\rm esc}=0$ for $B_{12}$, matching Kass & Raftery's $B_{12}>100 \Leftrightarrow \ln B_{12}>4.605$ threshold used in `2507.01096`).

![Joint 5D Posteriors](figures/fig3_joint_posteriors_contours.png)

### 4.1 Archetype Recovery at $\mathrm{SNR}_{\rm resel}=20$ (SB99 WM-Basic)

| Config | `A1` leaker ($f=0.55$) $\langle f\rangle$, $\ln B_{12}$, $P(Q)$ | `AdvImp` ($f=0$) $\langle f\rangle$, $\ln B_{12}$, $P(Q)$ | `A6` young rem. ($t_q=10,f=0.50$) $\langle f\rangle$, $\ln B_{12}$, $P(Q)$ | `A5_RL1` ($t_q=30,f=0.50$) $\langle f\rangle$, $\ln B_{12}$, $P(Q)$ |
|---|---:|---:|---:|---:|
| `z6_G140M_ismM` | $0.541\pm0.044$, **$+10.68$**, 0.078 | $0.195$, **$-1.16$**, 1.000 | $0.72\pm0.25$, $+1.55$, 1.00 | $0.72\pm0.24$, $+1.64$, 1.00 |
| `z6_G140H_clean` | $0.543\pm0.041$, **$+22.49$**, 0.061 | $0.077$, **$-2.31$**, 1.000 | $0.71\pm0.25$, $+1.41$, 1.00 | $0.73\pm0.26$, $+1.40$, 1.00 |
| `z6_G140H_ismM` | $0.543\pm0.041$, **$+21.04$**, 0.061 | $0.083$, **$-2.25$**, 1.000 | $0.71\pm0.25$, $+1.43$, 1.00 | $0.73\pm0.26$, $+1.42$, 1.00 |
| `z6_G140H_coup`† | $0.544\pm0.037$, **$+568.10$**, 0.060 | $0.001$, **$-7.29$**, 1.000 | $0.47\pm0.04$, **$+378.94$**, 1.00 | $0.47\pm0.03$, **$+390.81$**, 1.00 |
| `z6_ELT5k_ismM`* | $0.543\pm0.041$, **$+34.56$**, 0.059 | $0.059$, **$-2.48$**, 1.000 | $0.71\pm0.26$, $+1.34$, 1.00 | $0.76\pm0.26$, $+1.39$, 1.00 |
| `z85_G140M_ismM` | $0.550\pm0.081$, **$+5.88$**, 0.097 | $0.246$, **$-0.67$**, 0.998 | $0.71\pm0.25$, $+1.44$, 1.00 | $0.71\pm0.25$, $+1.44$, 1.00 |
| `z85_G140H_ismM` | $0.554\pm0.075$, **$+10.43$**, 0.066 | $0.160$, **$-1.37$**, 1.000 | $0.71\pm0.26$, $+1.35$, 1.00 | $0.74\pm0.27$, $+1.24$, 1.00 |
| `z85_ELT5k_ismM`* | $0.556\pm0.073$, **$+14.71$**, 0.060 | $0.139$, **$-1.52$**, 1.000 | $0.71\pm0.26$, $+1.30$, 1.00 | $0.75\pm0.28$, $+1.17$, 1.00 |
| `z6_G140H_nebUV`† | $0.542\pm0.038$, **$+34.47$**, 0.061 | $0.070$, **$-2.56$**, 1.000 | $0.72\pm0.25$, $+1.55$, 1.00 | $0.74\pm0.25$, $+1.52$, 1.00 |

*†Exact `E(B-V)`-dependent UV likelihood (`ebv_dep_uv=True` via rank-3 continuum projection) eliminates the earlier `ebv=0` `uv_norm` approximation bias (which had shifted `coup` `A1` to `0.597` at `E(B-V)=0.02` and `0.744` at `E(B-V)=0.10`, and `nebUV` to `0.572`). Verification check `z6_G140H_coup` `A1` at `E(B-V)=0.10` now yields unbiased **`0.561 ± 0.041`**, $\ln B_{12}=+927.67$, **$\chi^2_{\rm best}=0.0000$** (the tiny $\pm 0.01\text{--}0.03$ tilts on `A1@0.10`, `A6@0`, and `A5_RL1@0` come solely from the one-sided box priors $E(B-V)\in[0,0.12]$).*
*‡Why `A5_RL1` and `A6` skew to $\langle f_{\rm esc}\rangle = 0.71\text{--}0.76$ ($\ln B_{12}=+1.17\text{ to }+1.64$): because $\mathrm{EW}(\mathrm{H}\beta)$ ($0.25\text{ Å}$ for `A5_RL1`, $0.85\text{ Å}$ for `A6` in SB99) sits well inside the $5\text{ Å}$ measurement floor, the one-sided prior $E(B-V)\ge 0$ favors raising $f_{\rm esc}\to 1$ (stripping nebular continuum/Balmer break, compensated by $E(B-V)>0$) over lowering $f_{\rm esc}$ (which would require $E(B-V)<0$). Note also that `A5_RL1` (`burst`, $t_{\rm form}=70\text{ Myr}$) is fitted with the `step` ($t_{\rm form}=100\text{ Myr}$) grid (SB99: $\beta=-2.642\to -2.570$, $\mathrm{BB}=1.700\to 1.861$; BPASS: $\beta=-2.406\to -2.360$, $\mathrm{BB}=1.821\to 1.933$).*

### 4.2 Monte Carlo 5D Bayes-Factor ROC / AUC & TPR / FPR ($B_{12}>100$, $N_{\rm MC}=200$)

![ROC/AUC and Feature Information Budget](figures/fig4_roc_auc_and_features.png)

| Config & Pair | PRISM $\mathrm{AUC}_{\rm NP}$ | SNR=3 AUC (TPR/FPR) | SNR=5 AUC (TPR/FPR) | SNR=10 AUC (TPR/FPR) | SNR=20 AUC (TPR/FPR) | SNR=30 AUC (TPR/FPR) |
|---|---:|---:|---:|---:|---:|---:|
| `z6_G140M_ismM`: `A1 vs AdvImp` | 0.635 | 0.722 (0.01/0.00) | 0.861 (0.11/0.01) | **0.973** (0.53/0.01) | **1.000** (0.93/0.00) | 1.000 (0.99/0.00) |
| `z6_G140M_ismM`: `Z005 vs AdvImp` | 0.652 | 0.658 (0.01/0.01) | 0.648 (0.00/0.01) | 0.865 (0.19/0.01) | **0.973** (0.60/0.00) | **0.997** (0.89/0.01) |
| `z6_G140M_ismM`: `A1 vs VeryRec` | 1.000 | 0.781 (0.01/0.01)† | 0.898 (0.10/0.01) | **0.969** (0.64/0.00) | **0.999** (0.96/0.00) | 1.000 (0.98/0.01) |
| `z6_G140H_clean`: `A1 vs AdvImp` | 0.635 | 0.879 (0.12/0.00) | **0.974** (0.54/0.00) | **0.999** (0.93/0.00) | 1.000 (1.00/0.00) | 1.000 (1.00/0.00) |
| `z6_G140H_ismM`: `A1 vs AdvImp` | 0.635 | 0.842 (0.17/0.01) | **0.977** (0.51/0.01) | **0.999** (0.94/0.00) | 1.000 (1.00/0.00) | 1.000 (1.00/0.00) |
| `z6_G140H_ismM`: `Z005 vs AdvImp` | 0.652 | 0.764 (0.01/0.00) | 0.847 (0.14/0.00) | **0.944** (0.61/0.03) | **0.999** (0.94/0.01) | 1.000 (0.99/0.00) |
| `z6_ELT5k_ismM`*: `A1 vs AdvImp` | 0.635 | **0.929** (0.40/0.01) | **1.000** (0.81/0.00) | 1.000 (0.98/0.00) | 1.000 (1.00/0.00) | 1.000 (1.00/0.00) |
| `z6_ELT5k_ismM`*: `Z005 vs AdvImp` | 0.652 | 0.790 (0.09/0.01) | **0.907** (0.32/0.00) | **0.997** (0.84/0.01) | 1.000 (0.99/0.01) | 1.000 (1.00/0.00) |
| `z85_G140H_ismM`: `A1 vs AdvImp` | 0.625 | 0.750 (0.01/0.00) | 0.896 (0.20/0.00) | **0.998** (0.71/0.00) | **1.000** (0.95/0.00) | 1.000 (0.98/0.00) |
| `z85_G140H_ismM`: `Z005 vs AdvImp` | 0.643 | 0.660 (0.00/0.00) | 0.729 (0.03/0.01) | 0.862 (0.17/0.01) | **0.981** (0.64/0.01) | **0.997** (0.88/0.01) |
| `z85_G140H_ismM`: `A6 vs A2_Rem10` (NP) | 0.551 | 0.551 | 0.551 | 0.551 | 0.552 | 0.554 |
| `z85_G140H_ismM`: `RL1 vs NonLk` (NP) | 0.515 | 0.515 | 0.515 | 0.515 | 0.515 | 0.515 |

*†At $\mathrm{SNR}_{\rm resel}=3$, blind full-spectrum fitting over $\sim 2{,}500$ mostly featureless continuum pixels slightly scatters the marginalized 5D evidence $B_{12}$ relative to PRISM alone on PRISM-separable pairs (`A1 vs VeryRec`, $t_q=5, D=10$); restricting to active line windows or requiring $\mathrm{SNR}_{\rm resel}\ge 10$ eliminates this dilution.*

---

## 5. Astrophysical Systematics & Model-Mismatch Bias

![Astrophysical Systematics and JWST Exposure Times](figures/fig5_systematics_and_exposure.png)

All tests fit noiseless $\mathrm{SNR}_{\rm resel}=20$, ISM-masked data generated from the perturbed physics model using the **unperturbed fiducial** library (`z6_G140H_ismM` for SB99 tests; `R=1500` `BPASS v2.2.1 bin` for BPASS tests):

| Test Case (Data $\to$ Fitter) | $f_{\rm esc}^{\rm true}$ | $\langle f_{\rm esc}\rangle \pm \sigma$ | $\Delta f_{\rm esc}$ | $\ln B_{12}$ | $P(Q)$ | $\chi^2_{\rm best}$ | Assessment |
|---|---:|---:|---:|---:|---:|---:|---|
| `BPASS bin A1 -> SB99 std` | 0.55 | **$0.005$** | **$-0.545$** | **$-5.24$** | 1.000 | 1764.6 | Catastrophic false negative (flagged by $\chi^2$) |
| `BPASS bin A2_imp -> SB99 std` | 0.00 | $0.306$ | $+0.306$ | $+0.89$ | 1.000 | 1644.9 | Bad $\chi^2$ |
| `BPASS bin A3_imp -> SB99 std` | 0.00 | $0.006$ | $+0.006$ | $-5.10$ | 1.000 | 1398.5 | Bad $\chi^2$ |
| `BPASS sin imp10 z004 -> BPASS bin` | 0.00 | **$0.466$** | **$+0.466$** | **$+3.53$** | 1.000 | **9.5** | **Stealthy false positive (good $\chi^2$!)** |
| `BPASS sin imp10 z002 -> BPASS bin` | 0.00 | **$0.386$** | **$+0.386$** | $+1.16$ | 1.000 | **8.3** | Stealthy bias (good $\chi^2$) |
| `BPASS sin leaker z004 -> BPASS bin` | 0.55 | $0.681$ | $+0.131$ | $+70.91$ | 0.091 | 13.8 | Moderate bias (lower single-star $\xi_{\rm ion}$) |
| `BPASS v2.3 a+00 leaker -> v2.2.1` | 0.55 | $0.581$ | $+0.031$ | $+42.80$ | 0.076 | 64.0 | Robust |
| `BPASS v2.3 a+04 leaker -> v2.2.1` | 0.55 | $0.576$ | $+0.026$ | $+46.34$ | 0.065 | 59.7 | $[\alpha/\mathrm{Fe}]=+0.4$ shifts $f_{\rm esc}$ by only $0.005$ |
| `BPASS m100 leaker -> m300` | 0.55 | $0.559$ | $+0.009$ | $+30.98$ | 0.983 | 2.3 | $f_{\rm esc}$ robust, $P(Q)$ misclassified |
| `SB99 v40 rot. Z002 leaker -> std` | 0.55 | **$0.171\pm0.101$** | **$-0.379$** | $-0.90$ | 0.424 | 65.7 | Strong track-mismatch bias |
| `SB99 v00 Z002 leaker -> std` | 0.55 | $0.373\pm0.162$ | $-0.177$ | $-0.47$ | 0.248 | 89.7 | Moderate track-mismatch bias |
| `SB99 v40 rot. Z002 impD10 -> std` | 0.00 | **$0.324\pm0.122$** | **$+0.324$** | $+0.62$ | 1.000 | 51.9 | Strong bias (lower $Z$/rot tracks) |
| `SB99 v40_m13 leaker -> std` | 0.55 | $0.487\pm0.046$ | $-0.063$ | $+9.59$ | 0.096 | 3.7 | Mild once WM-Basic $Z$ matches |
| `t_form=20 Myr A1 -> t_form=100` | 0.55 | **$0.136\pm0.073$** | **$-0.414$** | $-0.31$ | 0.947 | 169.5 | Strong bias if baseline duration wrong |
| `t_form=200 Myr A1 -> t_form=100` | 0.55 | $0.542\pm0.051$ | $-0.008$ | $+32.89$ | 0.993 | 1.8 | $f_{\rm esc}$ robust |
| `SMC dust A1 -> Calzetti` | 0.55 | $0.513\pm0.042$ | $-0.037$ | $+20.31$ | 0.061 | 0.3 | Robust at $E(B-V)=0.02$ |
| `Uniform dust A1 -> Picket-fence` | 0.55 | $0.503\pm0.043$ | $-0.047$ | $+19.53$ | 0.062 | 0.2 | Robust at $E(B-V)=0.02$ |
| `UV neb. C IV/He II fill-in -> clean` | 0.55 | $0.540\pm0.041$ | $-0.010$ | $+21.78$ | 0.060 | 133.5 | Robust once C IV core masked |
| `Unmodeled ISM (v=-150 km/s)` | 0.55 | $0.543\pm0.042$ | $-0.007$ | $+20.24$ | 0.061 | 8.2 | Mask works cleanly |
| `Unmodeled ISM (v=-500 km/s)` | 0.55 | $0.430\pm0.093$ | $-0.120$ | $+5.35$ | 0.815 | **1835.6** | Fast outflow leaks past mask (flagged by $\chi^2$) |

**Key takeaway:** Any high-$z$ rest-UV follow-up program **must** marginalize over binary vs. single stellar evolution, stellar rotation, and baseline SFH duration $t_{\rm form}$, and adjust ISM masks to each target's measured outflow velocity.

---

## 6. JWST/NIRSpec Observational Feasibility (Jakobsen et al. 2022)

On-source integration time [hours] per 2-pixel resolution element (`n_pix = 8`, 3-shutter nod; master-sky in parentheses) at rest $1500\,\mathrm{\AA}$ (flat $\Lambda$CDM $H_0=70, \Omega_m=0.3$ used for `2507.01096` Table 4 $M_{\rm UV} \to m_{\rm AB}$):

| Real Benchmark / Mag | $z$ | $m_{\rm AB}$ ($f_\nu$ [nJy]) | G140M SNR=5 | G140M SNR=10 | G140M SNR=20 | G140H SNR=10 | G140M @ 10 h / 30 h / 100 h |
|---|---:|---:|---:|---:|---:|---:|---:|
| `abell2744-2756_110003` (brightest G+25) | 5.67 | 24.00 (912) | 0.5 (0.3) | **1.8 (1.3)** | **7.3 (5.4)** | 13.2 (9.2) | **23.4 / 40.5 / 74.0** |
| `capers-6368_24063` (G+25 Table 4) | 6.03 | 24.79 (440) | ~1.8 | ~7.0 | ~28 | ~55 | ~12 / 21 / 38 |
| Reference $m_{\rm AB}=25.0$ | 6.0 | 25.00 (363) | 2.5 (1.8) | **10.1 (7.1)** | **40.5 (28.3)** | 79.2 (53.8) | **9.9 / 17.2 / 31.4** |
| Reference $m_{\rm AB}=26.0$ | 6.0 | 26.00 (145) | 15.1 (10.3) | 60.4 (41.0) | 241.7 (164.2) | 489.0 (328.4) | 4.1 / 7.1 / 12.9 |
| `capers-6368_22431` / `abell2744-3073` | 5.9–9.3 | 26.6–27.3 | ~50–120 | ~200–480 | ~800–1900 | ~1500–3800 | ~1.5–2.2 / 2.6–3.8 / 4.7–6.9 |
| **`JADES-GS8-RL-1`** (`2501.09070` F150W) | 8.5 | **27.72 (29.6)** | **268.8 (180.0)** | **1075 (720)** | **4300 (2880)** | **9098 (6076)** | **0.96 / 1.67 / 3.05** |
| Faint EoR $m_{\rm AB}=29.0$ | 8.5 | 29.00 (9.1) | 2822 (1884) | 11288 (7536) | 45151 (30144) | 95916 (63978) | 0.30 / 0.52 / 0.94 |

*(Note: `PRISM` at $z=8.5, m_{\rm AB}=27.72$ achieves $\mathrm{SNR}_{\rm resel}\approx 5$ in $2.6\text{ h}$ [3-shutter nod] / $1.8\text{ h}$ [master-sky], closely matching Baker et al.'s real 2.2 h observation. Cosmic rays add $\sim 10\text{--}20\%$ effective noise overhead per Jakobsen et al. 2022 App. A.2. Full table: [exposure_table.json](file://results/exposure_table.json).)*

---

## 7. Convergence & Numerical Precision Checks (+ One Step Beyond)

| Check | Coarse $\to$ Fiducial $\to$ Beyond | Metric & Change |
|---|---|---|
| SB99 isochrone `n_sub` (`geneva_std_z004`) | `8 -> 16 -> 32` | `n_sub=8 vs 32`: $\max|\Delta\log Q|=0.021$, RMS(UV)$=0.0185$; **`16 vs 32`: $\max|\Delta\log Q|=0.033$, RMS(UV)$=0.00645$** |
| SFH quadrature `dt_fine` (`A1`, `A3`) | `1.0 -> 0.5 -> 0.25 -> 0.125 -> 0.0625 Myr` | `A1 EW(Hb)`: `30.90 -> 28.11 -> 26.91 -> 26.64 -> 26.55 Å` (1.3% from `0.25` to `0.0625`); `rms_uv_diff`: `0.0227 -> 0.0205 -> 0.0223 -> 0.0220 -> 0.0219` |
| LSF pixel sampling `pix_per_resel` | `1.5 -> 2.2 -> 3.0 -> 4.4 -> 6.0` | Fisher $\sigma(f_{\rm esc})$: `0.043113 -> 0.043111 -> 0.043111 -> 0.043110 -> 0.043110` (5–6 digits) |
| Posterior grid (`n_states`) | `4,389 -> 176,085 -> 559,572` | $\langle f_{\rm esc}\rangle$: `0.5409 -> 0.5426 -> 0.5422`; $\sigma$: `0.0497 -> 0.0415 -> 0.0414`; $P(Q)$: `0.143 -> 0.061 -> 0.052`; $\ln B_{12}$: `+26.16 -> +21.06 -> +21.54` |
| MC draws `N_MC` (`z6_G140M_ismM`, SNR=10) | `50 -> 100 -> 200 -> 400 -> 800` | AUC: `0.9792 -> 0.9805 -> 0.9817 -> 0.9780 -> 0.9782`; TPR: `0.540 -> 0.560 -> 0.530 -> 0.537 -> 0.530`; FPR: `0.000 -> 0.000 -> 0.000 -> 0.003 -> 0.003` |
| UV continuum-norm $E(B-V)$ invariance | `E(B-V) = 0.00 vs 0.10` | $\mathrm{RMS} = 0.00054$ |
| `float32 SGEMM` vs `float64` `bayes_factors_batch` | `ln B_12`, `ln B_ong` | `+18.360` vs `+18.345` ($|\Delta|=0.015$, $<0.08\%$ rel.); `logB_ong` diff $4.1\times 10^{-5}$ |

---

## 8. Weakest Step, Assumptions & Still Open

- **Weakest step:** Treating the galaxy as a single-zone population with a deterministic step (or burst) SFH, fixed $t_{\rm form}=100\text{ Myr}$, fixed $T_e=1.5\times 10^4\text{ K}$, constant-continuum Gaussian pixel noise (neglecting correlated drizzle/detector $1/f$ noise and slit-loss color terms), and using 3–4 summary PRISM observables rather than the full pixel-level PRISM covariance. As Section 5 proves, **SPS model-mismatch bias** (binaries vs. single stars, rotation, $t_{\rm form}$, outflow velocity) is far larger than the statistical Cramér–Rao bound once $\mathrm{SNR}_{\rm resel}\gtrsim 10$.
- **Library resolution cap:** Starburst99 WM-Basic has native $\lambda/\Delta\lambda = 3860$ ($\Delta v=77.6\text{ km s}^{-1}$) and BPASS has $\Delta\lambda=1\,\mathrm{\AA}$ ($R_{\rm nat}\approx 1500$); forecasts at $R = 5000\text{--}10{,}000$ (ELT/MOSAIC, HARMONI Mid-R) therefore underestimate narrow photospheric-line sharpening (e.g., S V $\lambda 1502$, C III $\lambda 1247$, Si III $\lambda 1295\text{--}1299$).
- **Still open:** (i) Real-data application to deep JWST/NIRSpec G140M/G140H spectra of bright/lensed `2507.01096` leakers and future ELT/HARMONI–MOSAIC spectra of faint $z>7$ candidates; (ii) higher-resolution ($R \ge 10{,}000$) public binary + rotating + $\alpha$-enhanced UV SPS libraries (e.g., combining PoWR/WM-Basic/Tlusty atmospheres with BPASS/POSYDON binary tracks); (iii) joint multi-burst stochastic SFHs and 3D radiation-transfer picket-fence/density-bounded ISM models; and (iv) directly measuring $C_f$ from unsaturated/saturated LIS+HIS lines simultaneously with stellar winds in remnant-leaker candidates.

---

## 9. Exact Reproduction Command

Requires Python 3.10+ with `requirements.txt` (`numpy`, `scipy`, `matplotlib`). Runs on **1 CPU core** (`<1 GB` RAM, ~21 min total for full `n_mc=200` run; `data/bpass_fast/` is bundled offline, while Starburst99 `galaxy.tar.gz` downloads cleanly from STScI without authentication):

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 TMPDIR=$PWD/.tmp/PC-010936
mkdir -p .tmp/PC-010936/sb99 .tmp/PC-010936/results
curl -sL -o .tmp/PC-010936/sb99/galaxy.tar.gz https://massivestars.stsci.edu/starburst99/src/galaxy.tar.gz
curl -sL -o .tmp/PC-010936/sb99/Standard.zip https://massivestars.stsci.edu/starburst99/src/Standard.zip
tar -xzf .tmp/PC-010936/sb99/galaxy.tar.gz -C .tmp/PC-010936/sb99/full
rm -f .tmp/PC-010936/sb99/full/galaxy
python3 -c "import zipfile; zipfile.ZipFile('.tmp/PC-010936/sb99/Standard.zip').extractall('.tmp/PC-010936/sb99/standard')"
python3 submission/PC-010936/sb99_synth.py --validate-only
python3 submission/PC-010936/sb99_synth.py --n-sub 16 --out-dir .tmp/PC-010936/sb99_ssp
python3 submission/PC-010936/exposure_time.py
python3 -u submission/PC-010936/run_experiments.py --sb99-dir .tmp/PC-010936/sb99_ssp --bpass-dir submission/PC-010936/data/bpass_fast --out-dir .tmp/PC-010936/results --n-mc 200 --seed 42
python3 submission/PC-010936/make_figures.py --sb99-dir .tmp/PC-010936/sb99_ssp --bpass-dir submission/PC-010936/data/bpass_fast --results-dir .tmp/PC-010936/results --exp-json .tmp/PC-010936/exposure_table.json --fig-dir submission/PC-010936/figures
```
*(BPASS SSPs can also be re-downloaded identically with `python3 submission/PC-010936/fetch_bpass_fast.py .tmp/PC-010936/bpass_fast`.)*

### Files in `submission/PC-010936/`
- `solution.md` — this report
- `sb99_synth.py`, `uv_fesc_engine.py`, `exposure_time.py`, `run_experiments.py`, `make_figures.py`, `fetch_bpass_fast.py`, `requirements.txt`
- `results/{summary.json, contours.npz, exposure_table.json}`
- `data/{sb99_sha256.txt, bpass_fast/*.npz, bpass_fast/manifest.json}`
- `figures/fig1_degeneracy_and_profiles.png` .. `fig5_systematics_and_exposure.png`
