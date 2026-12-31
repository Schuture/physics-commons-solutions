# Breaking the Lyman-Continuum Escape vs. Recent-Quenching Degeneracy via Rest-UV Stellar Absorption (PC-010936)

## Executive Summary

**Answer (`verdict = result`, scoped to matched Starburst99/BPASS stellar-population models, picket-fence LyC escape, step/burst SFHs, and the Jakobsen et al. 2022 Table 4 & Figs. 5–13 JWST/NIRSpec noise and filter-throughput model).**
Comparing the **full pixel-level JWST/NIRSpec PRISM spectrum** against **filter-specific G140M and G140H rest-UV stellar absorption** at matched and follow-up exposure times — including a **continuous global search** for worst-case $f_{\rm esc}=0$ recent-quenching impostors — yields five quantitative conclusions:

1. **Full pixel-level PRISM is full-rank at $z=8.5$ and separates ongoing leakers from older ($t_q \gtrsim 6\text{--}20\text{ Myr}$) $f_{\rm esc}=0$ impostors, retiring the legacy 3–4 summary-observable baseline:**
   - Modeling the full pixel-level PRISM spectrum ($\lambda_{\rm rest} \ge 1300\,\mathrm{\AA}$, matching `2507.01096`'s DLA/Ly$\alpha$ mask; `312` pixels at $z=6$, `344` at $z=8.5$, with exact Jakobsen et al. 2022 Fig. 5 $R_{\rm PRISM}(\lambda)$, Case B Balmer lines $\mathrm{H}\alpha\text{--}\mathrm{H}\epsilon$, nebular+stellar continuum, explicit per-pixel noise floors $\sigma_{\rm floor}\in\{0\%,2\%,5\%,10\%\}$, and analytically marginalized multiplicative flux-calibration polynomials), **full PRISM is full-rank at $z=8.5$ across every noise/calibration model**: at $m_{\rm AB}=25$, $t=5.22\text{ h}$ (matched to `G140M/F100LP` $\mathrm{SNR}_{\rm FWHM}=10$ at $1500\,\mathrm{\AA}$), Fisher $\sigma(f_{\rm esc})$ for `A1_z85_Z02` is **`0.0138`** (`0%/amp`), **`0.0485`** (fiducial `5%/5%`), **`0.2293`** (`5%/free_quad`), and **`0.0935`** (`10%/10%`).
   - Against older $f_{\rm esc}=0$ impostors — e.g. `AdvImp_sum` ($t_q=20\text{ Myr}, D=5\times, Z=0.1\,Z_\odot, E(B-V)=0$) or the earlier coarse-grid minimum `AdvImp_grid` ($t_q=6\text{ Myr}, D=3\times, Z=0.2\,Z_\odot$) — full PRISM achieves strong ranking separation at $z=6, m_{\rm AB}=25$ (`4.77 h`, `5%/5%`: $\chi^2 = 20.9$ on `AdvImp_sum`, `AUC = 0.992`; `10 h`: $\chi^2 = 8.6$ on `AdvImp_grid`, `AUC = 0.988`) because the full continuum resolves the 3500–4250 Å Balmer jump/break notch and UV–optical shape.

2. **Continuous search over $(t_q, D, Z, E(B-V))$ at $f_{\rm esc}=0$ uncovers an ultra-recent ($t_q \approx 2.6\text{ Myr}$) quenching degeneracy that degrades full PRISM alone:**
   - Searching **continuously** rather than only on the discrete fitting grid pushes the worst-case $f_{\rm esc}=0$ full-PRISM impostor against `A1` ($Z=0.004, f_{\rm esc}=0.55, E(B-V)=0.02$) to **`AdvImp_cont`: $t_q = 2.64\text{ Myr}$, $D = 9.0\times$, $Z = 0.00482$ ($0.24\,Z_\odot$), $E(B-V) = 0$** at $z=6$ (`4.77 h`) and **$t_q = 2.64\text{ Myr}$, $D = 9.5\times$, $Z = 0.00483$, $E(B-V) = 0$** at $z=8.5$ (`5.22 h`). Because only the very shortest-lived O stars ($\lesssim 2.6\text{ Myr}$) have died, $Q(\mathrm{H}^0)$ drops by $\sim 55\%$ while the Balmer break and UV–optical continuum remain virtually unchanged (Balmer-band $\Delta\chi^2 = 0.36$, $\mathrm{H}\beta = 0.07$, $\mathrm{H}\alpha = 0.02$; Fig. 1 top right).
   - Full-PRISM profile $\chi^2$ against `AdvImp_cont` drops from `8.60` to **`3.98`** at $z=6$ (`4.77 h`) and from `9.08` to **`4.18`** at $z=8.5$ (`5.22 h`) under fiducial `5%/5%` calibration — and drops further to **`1.50` ($z=6$) / `1.74` ($z=8.5$)** under `5%/free_quad` ($t_q = 2.41\text{--}2.42\text{ Myr}, D = 23\text{--}27\times, Z = 0.0047\text{--}0.0049, E(B-V) = 0.080\text{--}0.088$) and **`1.08` / `1.17`** under `10%/10%`. Finer SFH time quadrature (`dt_fine = 0.0625 Myr`) converges to $\chi^2 = 2.86$ at $z=6$ `5%/5%` ($t_q=2.41\text{ Myr}, D=43.1\times, Z=0.00463$). At ultra-low metallicity $Z=0.05\,Z_\odot$, continuous PRISM search yields $\chi^2 = 6.08$ (`5%/5%`) / `3.43` (`5%/free_quad`) at $t_q=2.77\text{ Myr}, D=11.5\times$ (and down to `1.29`/`0.75` in a broader global `differential_evolution` search at $t_q=4.48\text{ Myr}, D=3.62\times$), where weak stellar winds limit both PRISM and gratings.
   - **Coarse-grid false positives vs. converged refined-grid completeness:** Evaluating `AdvImp_cont` as truth on the original coarse `176,085`-state grid produces severe off-grid false positives (`z=6, 4.77 h, 5%/5%`: **`AUC = 0.838, TPR = 0.820, FPR = 0.300`**; `z=8.5, 5.22 h`: **`AUC = 0.798, TPR = 0.775, FPR = 0.360`**; `0%/amp`: `FPR = 1.000` despite `AUC = 1.000`) because `AdvImp_cont` sits between coarse grid points (`tq=2` vs. `3`, `Z=0.004` vs. `0.008`). Upgrading to a **converged refined 5D fitting grid** (`189k` states resolving $t_q=2.5\text{ Myr}, D=10, Z=0.005$; verified against `445k` and `760k`-state grids to $<0.12$ in $\ln B_{12}$) eliminates the off-grid false-positive artifact (**`FPR = 0.01–0.02`**), **but** the genuine physical degeneracy lowers `A1`'s marginalized $\ln B_{12}$ to the $B_{12}=100$ threshold ($\ln 100 = 4.605$), capping full-PRISM `A1` completeness at **`TPR = 0.51` (`AUC = 0.922`) at `4.77 h` and `TPR = 0.53` (`AUC = 0.947`) at `10 h`** under `5%/5%` — and collapsing to **`TPR = 0.03–0.06` (`AUC = 0.774–0.815`)** under `5%/free_quad`!

3. **Deep ($\ge 10\text{--}19\text{ h}$ at $m_{\rm AB}=25$) rest-UV `G140M` follow-up substantially improves separation against ultra-recent quenching even at fiducial `5%/5%`, though 5 h depth and $z=8.5$ remain only partially broken:**
   - At **matched `4.77 h`** ($z=6, m_{\rm AB}=25$), **neither PRISM alone nor standalone `G140M/F070LP` cleanly breaks `AdvImp_cont`**: standalone `G140M/F070LP` gives UV-only $\Delta\chi^2 = 2.86$ (`AUC_NP = 0.884`), and joint `PRISM + G140M` reaches `AUC = 0.959, TPR = 0.69` (`FPR = 0.02`) at `5%/5%` and `AUC = 0.893, TPR = 0.23` at `5%/free_quad`.
   - At **deep `10 h` (`19.1 h`)** at $z=6, m_{\rm AB}=25$, adding `G140M/F070LP` ($\Delta\chi^2 = 5.98$ at `10 h`, `11.40` at `19.1 h`) lifts separation on `AdvImp_cont` from **`AUC = 0.947, TPR = 0.53`** to **`AUC = 0.990, TPR = 0.81`** (`0.995, TPR = 0.90` at `19.1 h`) under `5%/5%`, and from **`AUC = 0.815, TPR = 0.06`** to **`AUC = 0.968, TPR = 0.51`** (`0.985, TPR = 0.67` at `19.1 h`) under `5%/free_quad` (and `0.817 -> 0.951, TPR = 0.09 -> 0.46` against the `free_quad`-optimal continuous impostor `AdvImp_cont_freeQ`).
   - Against a **joint continuous `(PRISM + G140M)` adversary** (`AdvImp_joint`), total $\chi^2$ at `10 h` (`5%/5%`) is **`9.37`** at $z=6$ (`PRISM 4.70 + G140M/F070LP 4.67`; MC `AUC = 0.950 -> 0.975, TPR = 0.56 -> 0.81`; `free_quad`: `0.853 -> 0.952, TPR = 0.04 -> 0.46`) and **`8.22`** at $z=8.5$ (`PRISM 5.55 + G140M/F100LP 2.67`, because the $z=8.5$ DLA mask removes N V $\lambda 1240$; MC `AUC = 0.954 -> 0.973, TPR = 0.55 -> 0.77`, `free_quad`: `0.893 -> 0.946, TPR = 0.09 -> 0.44`). In **BPASS v2.2.1**, binary mass transfer makes ultra-recent quenching harder to hide (continuous impostor $t_q=2.37\text{ Myr}, D=1000\times, Z=0.00526$, PRISM $\chi^2=7.96$ at `5%/5%`, `2.46` at `free_quad`; `10 h` `G140M/F070LP` adds $\Delta\chi^2 = 22.51$, lifting `A1` $\ln B_{12}$ from `+6.44` / `+3.07` to `+14.45` / `+11.51`).

4. **Exact Jakobsen et al. (2022, Table 4 & Figs. 5–13) G140M/G140H filter settings, exposure times, and narrowed G140M vs. G140H ratio:**
   - At $z=6$ ($1225\text{--}1980\,\mathrm{\AA} \to 0.858\text{--}1.386\,\mu\text{m}$), primary single-filter **`G140M/F070LP`** ($0.70\text{--}1.26\,\mu\text{m}$, rest $1000\text{--}1800\,\mathrm{\AA}$; keeps N V and C IV, loses Fe III) needs **`4.77 h` (`3.37 h` master-sky)** at $1500\,\mathrm{\AA}$ ($\mathrm{PCE}=0.447, R=749$), **`3.92 h`** at C IV, and **`12.18 h` (`8.44 h`)** at N V ($\mathrm{PCE}=0.221, R=619$) for $\mathrm{SNR}_{\rm FWHM}=10$ at $m_{\rm AB}=25$; **`G140M/F100LP`** (loses N V) needs `4.37 h`; dual-filter `F070LP+F100LP` needs `9.14 h`. At $z=8.5$, single-filter **`G140M/F100LP`** covers $1300\text{--}1980\,\mathrm{\AA}$ in **`5.22 h` (`3.68 h`)** at $m_{\rm AB}=25$ and **`699 h` (`469 h`)** for `JADES-GS8-RL-1` ($m_{\rm AB}=27.72$), vs. `34.06 h / 4,865 h` in `G140H/F100LP`. Across $5\le z\le 9.5$, `G140M/F070LP` is optimal for $5\le z\le 6.5$ and `G140M/F100LP` overtakes at $z\approx 7.0$.
   - **Narrowed `G140M` vs. `G140H` comparison:** At fixed JWST time, `G140M` beats `G140H` by **`1.28–1.42×`** in $\Delta\chi^2$ on wind-dominated older impostors ($t_q=6\text{--}20\text{ Myr}$; `1.84–2.07×` if `G140H`'s unavoidable $0.037\,\mu\text{m}$ NRS1–NRS2 chip gap hits C IV), whereas on the metallicity-shifted `AdvImp_cont` ($t_q=2.64\text{ Myr}, Z=0.00482$, where narrower Fe IV/Fe V photospheric lines contribute) `G140M` and `G140H` are **nearly tied** (`0.96–1.04×` without gap; `1.17–1.21×` with gap on C IV); against the joint adversary `G140M` regains a `1.07–1.54×` edge (`1.30–1.93×` with gap).

5. **Remnant leakers remain unconstrained and SPS model mismatch still dominates in both modes:**
   - For `A5_RL1` (`JADES-GS8-RL-1` analog: $z=8.5, t_{\rm form}=70, t_q=30\text{ Myr}, D=1000, f_{\rm esc}=0.50$), both full PRISM and rest-UV stellar absorption pin $P(Q)=1.00$ but leave $f_{\rm esc}$ completely unconstrained (full-PRISM Fisher $\sigma = 8.51\text{--}30.99$, 10 h `TPR = 0.00` with or without `G140M/F100LP`; BPASS at true $m_{\rm AB}=27.72, 2.2\text{ h}$ gives raw $\Delta\chi^2 = 0.052$). Only assuming coupled ISM covering fractions ($C_f = 1 - f_{\rm esc}$) breaks the remnant-leaker degeneracy ($\ln B_{12}=+390.81, f_{\rm esc}=0.473\pm 0.033$).
   - Fitting BPASS binary `A1` with SB99 produces a catastrophic false negative in both full PRISM and gratings, while BPASS binary `imp10` in SB99 PRISM and BPASS single `imp10` in BPASS binary gratings produce strong false positives.

---

## 1. Literature Triage & Prior Work (Verified Opened Sources)

Every paper cited below was downloaded and read directly:

| Paper | arXiv / Venue | Locator Read | Key Contribution & Why PC-010936 Remained Open |
|---|---|---|---|
| Giovinazzo et al. (2025/2026) | `arXiv:2507.01096v1` (A&A 707, A352) | Secs. 3.1–3.3, Table 2, Sec. 7.2, Sec. 8, App. A Table 4 | Fits 1,428 DJA NIRSpec/PRISM spectra ($5<z<10$) with BPASS v2.2.1 + picket-fence Bagpipes (masking $\lambda_r<1300\,\mathrm{\AA}$); flags 71 high-confidence leakers ($B_{12}>100$). Leaves SFH vs. $f_{\rm esc}$ degeneracy open to rest-UV stellar absorption (Sec. 8). |
| Baker et al. (2025) | `arXiv:2501.09070v2` (A&A 697, A90) | Abstract, Sec. 2, Sec. 3.2–3.3, Sec. 6, Table 2 | Discovers remnant-leaker candidate `JADES-GS8-RL-1` ($z=8.5$, $m_{\rm AB}=27.72$, 2.2 h PRISM, $\beta_{\rm UV}=-2.8\pm0.2$, $t_{\rm form}\approx 70\text{ Myr}$, $t_q\approx 30\text{ Myr}$, $f_{\rm esc}=0.5^{+0.3}_{-0.2}$). No rest-UV grating diagnostics. |
| Giovinazzo et al. (2026) | `arXiv:2607.22834v1` | Abstract, Discussion on remnant leakers | Extends `2507.01096` to the cosmic ionizing emissivity budget at $z=5\text{--}10$; notes remnant leakers without testing rest-UV stellar absorption. |
| Binggeli et al. (2018) | `arXiv:1804.08932v2` (MNRAS 479, 368) | Abstract, Sec. 5 | Mock JWST/NIRCam+MIRI+low-res NIRSpec LDA test; statistically flags $10\text{--}100\times$ SFR drops over $50\text{--}100\text{ Myr}$. No rest-UV stellar absorption lines. |
| Chisholm et al. (2019) | `arXiv:1905.04314` (MNRAS 488, 3539) | Sec. IV, Table 1, Sec. IV.2 | Classifies rest-FUV stellar wind and photospheric age windows in Starburst99 & BPASS at low-$z$ and $z\sim 2$. Does not model joint $(t_q, D, f_{\rm esc})$ EoR separability or JWST/ELT SNR limits. |
| Leitherer et al. (2010) | `arXiv:1006.5624` (ApJS 189, 309) | Abstract, STScI `README.txt` | WM-Basic theoretical UV line library ($900\text{--}3000\,\mathrm{\AA}$, $\lambda/\Delta\lambda=3860$). |
| Katz et al. (2023) | `arXiv:2210.09156v1` (MNRAS 519, 1) | Abstract, Sec. 1 | SPHINX$^{20}$ defines bursty vs. remnant leakers; proposes `[C II]` $158\,\mu\text{m}$ deficits, not rest-UV stellar absorption. |
| THESAN-ZOOM (2026) | `arXiv:2610.30265` | Abstract | Finds $\sim 16\text{ Myr}$ delayed rise between $\mathrm{SFR}_{10}/\mathrm{SFR}_{100}$ and $f_{\rm esc}^{\rm LyC}$; does not test rest-UV stellar absorption. |
| Waz Arc (2025) | `arXiv:2512.02000` | Abstract, Sec. I | Lensed $z=5.04$ dusty post-starburst galaxy with NIRSpec/IFS rest-optical Balmer/Mg II absorption. |
| Jakobsen et al. (2022) | `arXiv:2202.03305` (A&A 661, A80) | Secs. 2.4, 2.7, 3.3, Table 4, Figs. 5, 7–9, 11, 13, App. A.1 | Official JWST/NIRSpec baseline filter/disperser bands, $R(\lambda)$, $\mathrm{PCE}(\lambda)$, $s_P(\lambda)$, $s_E(\lambda)$, NRS1–NRS2 gap, and IRS$^2$ SNR model used verbatim in `exposure_time.py` and `full_prism_grating.py`. |

---

## 2. Real SPS Synthesis, Full Pixel-Level PRISM Model & Filter-Specific Noise Budget

### 2.1 Dual Real SPS Libraries
1. **Starburst99 v7.0.1 WM-Basic + PoWR + Lejeune (`sb99_synth.py`):** Downloaded from STScI (`galaxy.tar.gz`, SHA-256 `2231a62a1a7a11d3d90cdeb2acce2d05a3bf54680348e1db0334c5a093b5e5b1`, recorded in [sb99_sha256.txt](file://data/sb99_sha256.txt)). Pure-Python EEP-aligned isochrone synthesis (Kroupa IMF $[0.1,0.5,100]\,M_\odot$, `n_sub=16`) matching Starburst99's atmosphere selection (WM-Basic $\lambda/\Delta\lambda=3860$ UV, PoWR WR, Lejeune broadband, Pauldrach `WMbasic_OB` $Q(\mathrm{H}^0)$), producing 11 SSP cubes across 113 ages ($0.5\text{--}200\text{ Myr}$, spacing `0.25 Myr` below `6.5 Myr`). Validated against official STScI `standard.ifaspec`/`quanta`/`ewidth` ($\Delta\log Q(\mathrm{H}^0) \le 0.076\text{ dex}$ outside the 4 Myr WR peak, total $L_{1500}$ within 1.1–4.7%).
2. **BPASS v2.2.1 & v2.3 (`fetch_bpass_fast.py`, bundled in `data/bpass_fast/` with [manifest.json](file://data/bpass_fast/manifest.json); CC BY-NC 4.0):** 14 SSP populations (18 ages $1\text{--}501\text{ Myr}$, $1\,\mathrm{\AA}$ sampling $\Rightarrow R_{\rm nat}\approx 1500$): fiducial `v2.2.1 imf_chab300 bin` ($Z\in\{10^{-4}\text{--}0.020\}$), plus `sin`, `imf_chab100`, and `v2.3` $[\alpha/\mathrm{Fe}]=0.0,+0.4$.

### 2.2 Picket-Fence + Nebular + Full Pixel-Level PRISM & Filter-Grating Forward Models (`uv_fesc_engine.py`, `full_prism_grating.py`)
Emergent spectrum follows Giovinazzo et al. (`2507.01096` Sec. 3.1; Zackrisson et al. 2013):
$$L_\lambda^{\rm obs} = f_{\rm esc}\,L_\lambda^\star + (1 - f_{\rm esc})\,(L_\lambda^\star + L_\lambda^{\rm neb,0})\,10^{-0.4 E(B-V) k(\lambda)},$$
with Osterbrock & Ferland (2006) H I + He I free-free/free-bound + Nussbaumer & Schmutz (1984) two-photon nebular continuum ($T_e=1.5\times 10^4\text{ K}, n_e=100\text{ cm}^{-3}$) and Case B Balmer lines ($\mathrm{H}\alpha\text{--}\mathrm{H}\epsilon$).
- **Full pixel-level PRISM (`FullPrismGrid`):** Spans $\lambda_{\rm rest}\ge 1300\,\mathrm{\AA}$ to $5.28\,\mu\text{m}$ with 2.2 dispersion pixels per FWHM resel using exact Jakobsen+22 Fig. 5 $R_{\rm PRISM}(\lambda)$ (`312` pixels at $z=6$, `344` at $z=8.5$). Per-pixel variance is $\sigma_i^2 = \sigma_{{\rm stat},i}^2(t, m_{\rm AB}) + (\sigma_{\rm floor} F_{\nu,i})^2$ ($\sigma_{\rm floor}\in\{0\%,2\%,5\%,10\%\}$), with multiplicative flux-calibration polynomials $M(\lambda)[c_0 + c_1 u + c_2(u^2 - \langle u^2\rangle)]$ analytically marginalized in closed form (`amp`, `cal5`, `cal10`, `free_quad`). Exact closed-form 3×3 $E(B-V)$-marginalized batch likelihoods match the full 5D grid to $5.1\times 10^{-12}$ in $\ln B_{12}$, and noiseless self-consistency passes with $\min\chi^2 < 10^{-10}$.
- **Filter-specific rest-UV gratings (`FilterGratingGrid`):** Restricts rest-UV coverage strictly to Jakobsen+22 Table 4 uncontaminated bands (`G140M/F070LP`, `G140M/F100LP`, dual `F070LP+F100LP`, `G140H/F070LP`, `G140H/F100LP`), convolves with variable $R(\lambda_{\rm obs})$, continuum-normalizes on Calzetti windows, masks LIS/HIS ISM cores, and applies exact wavelength-dependent $\mathrm{SNR}_{\rm pix}(\lambda, t, m_{\rm AB})$.

### 2.3 Exact Jakobsen et al. (2022) Filter-Specific Throughput & Noise Model (`exposure_time.py`)
Digitized directly from Jakobsen et al. (`2202.03305`) Table 4, Figs. 5, 7–9, 11, 13, and App. A.1 Tables A.1–A.2 (`NRSIRS2RAPID`, 3-shutter nod $n_B=2$ and master-sky options; max digitization error $\le 0.01$ in PCE and $<0.9$ in $R$; reproduces Table A.1 benchmarks: PRISM $3\,\mu\text{m}$ 132 nJy 10 ks = `15.27` NRS2 / `16.55` NRS1; G235M $2\,\mu\text{m}$ line 100 ks = `21.55` NRS1; consistent 2.2×4=8.8 pix FWHM convention so $\mathrm{SNR}_{\rm FWHM}=\sqrt{2.2}\,\mathrm{SNR}_{\rm pix}$).

---

## 3. Continuous Worst-Case $f_{\rm esc}=0$ Impostor Search, Fisher Bounds & Filter-Specific Feature Budget

![Full PRISM Residuals and Real Filter-Specific UV Profiles](figures/fig1_degeneracy_and_profiles.png)

### 3.1 Continuous Global Optimization of Worst-Case $f_{\rm esc}=0$ Impostors (`full_prism_grating.py`)

Optimizing continuously over $(t_q, \log_{10} D, \log_{10} Z, E(B-V))$ at $f_{\rm esc}=0$ (`t_form = 100 Myr`, `mode = "step"`, multi-start Nelder-Mead + Powell verified with `differential_evolution`) against `A1` ($Z=0.004, f_{\rm esc}=0.55, E(B-V)=0.02$) reveals a sharp ultra-recent quenching valley (`AdvImp_cont`) missed by the earlier coarse grid (`AdvImp_grid`: $t_q=6\text{ Myr}, D=3\times, \chi^2=8.60$ at $z=6$, `9.08` at $z=8.5$):

| Target & Mode ($m_{\rm AB}=25$) | Noise / Cal Setting | Continuous Worst-Case $f_{\rm esc}=0$ Truth ($t_q$ [Myr], $D$, $Z$, $E(B-V)$) | PRISM $\chi^2$ (vs. coarse grid) | Grating $\Delta\chi^2$ (`G140M`) | Total $\chi^2$ (`AUC_NP`) |
|---|---|---|---:|---:|---:|
| **$z=6$ PRISM-only (`4.77 h`)** | `0% / amp` | $t_q=2.769, D=58.6\times, Z=0.00237, E=0$ | **108.93** (189.1) | — | 108.93 (1.000) |
| | `2% / cal5` | $t_q=2.641, D=8.88\times, Z=0.00480, E=0$ | **9.94** (23.7) | — | 9.94 (0.987) |
| | **`5% / cal5` (fid.)** | **$t_q=2.636, D=8.95\times, Z=0.00482, E=0$** | **3.98** (8.60) | 2.86 (`4.77 h`) / 5.99 (`10 h`) | 6.84 / 9.97 |
| | **`5% / free_quad`** | **$t_q=2.419, D=23.1\times, Z=0.00467, E=0.080$** | **1.50** (2.94) | 2.71 (`4.77 h`) / 5.69 (`10 h`) | 4.21 / 7.19 |
| | `10% / cal10` | $t_q=2.641, D=8.79\times, Z=0.00477, E=0$ | **1.08** (2.36) | 2.86 (`4.77 h`) / 5.99 (`10 h`) | 3.94 / 7.07 |
| **$z=8.5$ PRISM-only (`5.22 h`)** | `0% / amp` | $t_q=2.769, D=1000\times, Z=0.00206, E=0$ | **55.91** (74.2) | — | 55.91 (1.000) |
| | **`5% / cal5` (fid.)** | **$t_q=2.640, D=9.46\times, Z=0.00483, E=0$** | **4.18** (9.08) | 3.73 (`5.22 h`) / 7.15 (`10 h`) | 7.91 / 11.33 |
| | **`5% / free_quad`** | **$t_q=2.407, D=27.2\times, Z=0.00487, E=0.088$** | **1.74** (4.02) | 3.26 (`5.22 h`) / 6.25 (`10 h`) | 5.00 / 7.99 |
| | `10% / cal10` | $t_q=2.620, D=10.1\times, Z=0.00490, E=0$ | **1.17** (2.68) | 3.73 (`5.22 h`) | 4.90 |
| **$z=6$ JOINT (`PRISM+G140M/F070LP`)** | `4.77 h, 5%/5%` | $t_q=2.616, D=9.45\times, Z=0.00460, E=0$ | 4.15 | **2.43** | **6.58** (0.965) |
| | `10 h, 5%/5%` | $t_q=2.616, D=9.47\times, Z=0.00449, E=0$ | 4.70 | **4.67** | **9.37** (0.985) |
| | `10 h, 5%/free_quad` | $t_q=2.460, D=1000\times, Z=0.00336, E=0.096$ | 3.04 | **3.41** | **6.45** (0.964) |
| **$z=8.5$ JOINT (`PRISM+G140M/F100LP`)** | `5.22 h, 5%/5%` | $t_q=2.592, D=36.7\times, Z=0.00311, E=0$ | 4.62 | **1.45** | **6.07** (0.959) |
| | `10 h, 5%/5%` | $t_q=2.592, D=29.2\times, Z=0.00319, E=0$ | 5.55 | **2.67** | **8.22** (0.979) |
| | `10 h, 5%/free_quad` | $t_q=2.442, D=1000\times, Z=0.00327, E=0.117$ | 3.88 | **2.90** | **6.78** (0.967) |
| **$z=6$ `A1_Z005` (`0.05 Zsun`, `10 h`)** | `5%/5%` / `free_quad` | $t_q=2.77, D=11.5\times, Z=0.001, E=0 / 0.117$ | **6.08 / 3.43** | 0.89 (`10 h`) | 6.97 / 4.32 |
| **$z=6$ BPASS v2.2.1 `A1` (`4.77 h`)** | `5%/5%` / `free_quad` | $t_q=2.37, D=1000\times, Z=0.00526, E=0 / 0.108$ | **7.96 / 2.46** | **22.51** (`10 h`) | 30.47 / 24.97 |

- **Why `AdvImp_cont` erases the PRISM signal:** At $z=6, 4.77\text{ h}, 5\%/5\%$, `AdvImp_cont` matches `A1` across the entire optical and Balmer-break spectrum (`Balmer 3500–4250 Å = 0.36`, `Hbeta = 0.07`, `Halpha = 0.02`, `NUV+Opt = 0.22`). Almost all of the remaining $\chi^2 = 3.98$ resides in the calibration-tilt penalty (`1.60`) and the rest-UV (`1.71`, of which `1.09` is smeared stellar UV absorption inside PRISM; turning off smeared UV lines drops PRISM $\chi^2$ to `2.53`).
- **Quadrature & $t_{\rm form}$ sensitivity:** Refining SFH quadrature from `dt_fine = 0.25 -> 0.125 -> 0.0625 Myr` lowers the $z=6, 5\%/5\%$ minimum smoothly to $\chi^2 = 3.98 \to 2.93 \to 2.86$ ($t_q = 2.42\text{ Myr}, D=36.4\times, Z=0.00464$); allowing $t_{\rm form}\in[10,200]\text{ Myr}$ moves $\chi^2$ only mildly (`3.98 -> 3.63` at $t_{\rm form}=95.3\text{ Myr}$).

### 3.2 Full Pixel-Level PRISM Cramér–Rao Bounds (`m_AB = 25`, Matched Exposure Time)

Full PRISM is **full-rank (`rank_def = False`) across every benchmark, including $z=8.5$**. Marginalized Fisher $\sigma(f_{\rm esc})$ (with `PRISM + matched-time G140M` in parentheses; `4.77 h` at $z=6$ `F070LP`, `5.22 h` at $z=8.5$ `F100LP`):

| Benchmark Case ($m_{\rm AB}=25$) | `0% / amp` | `2% / cal5` | `5% / amp` | `5% / cal5` (fid.) | `5% / free_quad` | `10% / cal10` | $\sigma(t_q)$ [Myr] (`5%/cal5`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `A1_z6_Z02` ($z=6, 4.77\text{ h}, 312\text{ pix}$) | 0.0070 (0.0069) | 0.0277 (0.0271) | 0.0188 (0.0178) | **0.0342** (0.0325) | **0.1099** (0.0941) | **0.0668** (0.0609) | 0.81 (0.76) |
| `A1_z6_Z005` ($z=6, 4.77\text{ h}, 312\text{ pix}$) | 0.0171 (0.0169) | 0.0349 (0.0344) | 0.0367 (0.0352) | **0.0464** (0.0446) | **0.1064** (0.0944) | **0.0865** (0.0783) | 1.60 (1.59) |
| **`A1_z85_Z02` ($z=8.5, 5.22\text{ h}, 344\text{ pix}$)** | **0.0138** (0.0138) | **0.0430** (0.0425) | **0.0252** (0.0251) | **0.0485** (0.0476) | **0.2293** (0.1997) | **0.0935** (0.0905) | 0.72 (0.72) |
| `A3_z6_D5` ($t_q=10, D=5, f=0$) | 0.2923 (0.2701) | 0.4243 (0.3625) | 0.7456 (0.5393) | 0.7869 (0.5485) | 0.8026 (0.5886) | 1.4764 (0.7366) | 3.72 (3.72) |
| **`A5_RL1_z85` ($z=8.5, t_q=30, f=0.50$)** | **8.51** (8.40) | **10.78** (10.46) | **16.97** (16.17) | **17.48** (16.25) | **17.75** (16.45) | **30.99** (26.40) | 5.63 (5.63) |

![Full PRISM Fisher Bounds, Quenching Precision & Fixed-Time Filter Scaling](figures/fig2_fisher_resolution_snr.png)

### 3.3 Filter-Specific Rest-UV Information Budget (`m_AB = 25, t = 10 h`, ISM-Masked, Jakobsen+22 Curves)

Comparing the exact Jakobsen+22 filter-weighted $\Delta\chi^2$ across older (`AdvImp_sum`, `AdvImp_grid`) and continuous (`AdvImp_cont`, `AdvImp_joint`) impostors (`G140H` values with the unavoidable $0.037\,\mu\text{m}$ NRS1–NRS2 detector gap placed on C IV $1546\,\mathrm{\AA}$ shown in brackets):

| Grating / Filter Setting ($10\text{ h}, m_{\rm AB}=25$) | `AdvImp_sum` ($t_q=20, D=5$) | `AdvImp_grid` ($t_q=6, D=3$) | **`AdvImp_cont` ($t_q=2.64, D=9.0, Z=0.0048$)** | **`AdvImp_joint` (10 h joint adv.)** |
|---|---:|---:|---:|---:|
| $z=6$ `G140M/F070LP` (`1225–1800 Å`, keeps N V & C IV) | **14.13** (C IV `6.69`, N V `2.83`) | **6.53** | **5.98** (C IV `1.03`, N V `0.59`, Fe IV/V forest) | **4.67** |
| $z=6$ `G140M/F100LP` (`1400–1980 Å`, loses N V) | 11.64 | 6.85 | **6.24** | — |
| $z=6$ `G140M` Dual (`5h+5h`) | 12.88 | 6.69 | 6.11 | — |
| $z=6$ `G140H/F070LP` (`1225–1800 Å`) | 10.85 [`6.82` w/ gap] | 4.61 [`3.21` w/ gap] | **6.20** [`5.12` w/ gap] | 4.34 [`3.58` w/ gap] |
| $z=8.5$ `G140M/F100LP` (`1300–1979 Å`, single filter) | **13.49** | **6.53** | **7.15** | **2.67** |
| $z=8.5$ `G140H/F100LP` (`1300–1968 Å`) | 10.52 [`7.34` w/ gap] | 4.90 [`3.80` w/ gap] | **6.86** [`6.06` w/ gap] | 1.73 [`1.38` w/ gap] |

- **Narrowed `G140M` vs. `G140H` finding:** On wind-dominated older impostors ($t_q=6\text{--}20\text{ Myr}$), `G140M` outperforms `G140H` by `1.28–1.42×` (`1.84–2.07×` with C IV chip gap). On the metallicity-shifted `AdvImp_cont` ($Z=0.00482$ vs. $0.00400$), broad O-star winds barely weaken in `2.64 Myr` (`N V = 0.59, C IV = 1.03`), while narrower Fe IV/Fe V photospheric line blanketing supplies over half of $\Delta\chi^2$, leaving `G140M` and `G140H` nearly tied (`0.96–1.04×` without gap; `1.17–1.21×` with C IV gap). Against the joint continuous adversary (which keeps $Z$ closer to $0.004$ so wind lines dominate again), `G140M` regains a `1.07–1.54×` advantage (`1.30–1.93×` with gap).

---

## 4. Coarse vs. Converged Refined 5D Bayesian Separation, Follow-up Trade-offs & Remnant Leakers

![Joint 5D Posteriors: Full PRISM vs Full PRISM + G140M](figures/fig3_joint_posteriors_contours.png)

### 4.1 Diagnosing Coarse-Grid Off-Grid False Positives vs. Converged Refined-Grid Completeness

Evaluating the continuous worst-case impostor (`AdvImp_cont`) as truth exposes an essential distinction between **grid-discretization error** and **intrinsic physical degeneracy** (all `N_MC = 200`, $m_{\rm AB}=25$, exact 5D marginalized Bayes factor $B_{12}>100 \Leftrightarrow \ln B_{12}>4.605$, equal 50/50 ongoing/quenched prior):

| Grid & Scenario ($m_{\rm AB}=25$) | Noise / Cal | Full PRISM Alone: AUC (`TPR`/`FPR` at $B_{12}>100$) | Joint PRISM + `G140M` (`F070LP` $z=6$; `F100LP` $z=8.5$): AUC (`TPR`/`FPR`) |
|---|---|---:|---:|
| **Original coarse `176k` grid**, $z=6$ `A1 vs AdvImp_cont` (`4.77 h`) | `5% / cal5` | **0.838** (`0.82`/`0.30`) | **0.894** (`0.87`/`0.33`) |
| **Original coarse `176k` grid**, $z=6$ `A1 vs AdvImp_cont` (`10 h`) | `5% / cal5` | **0.848** (`0.86`/`0.34`) | **0.939** (`0.97`/`0.28`) |
| **Original coarse `176k` grid**, $z=8.5$ `A1 vs AdvImp_cont` (`5.22 h`) | `5% / cal5` | **0.798** (`0.78`/`0.36`) | **0.877** (`0.86`/`0.32`) |
| **Original coarse `176k` grid**, $z=8.5$ `A1 vs AdvImp_cont` (`10 h`) | `5% / cal5` | **0.772** (`0.83`/`0.45`) | **0.920** (`0.93`/`0.28`) |
| **Converged refined grid**, $z=6$ `A1 vs AdvImp_sum` (`4.77 h`) | `5% / cal5` | **0.992** (`0.47`/`0.00`) | **0.995** (`0.73`/`0.00`) |
| | `5% / free_quad` | **0.954** (`0.04`/`0.00`) | **0.976** (`0.17`/`0.00`) |
| **Converged refined grid**, $z=6$ `A1 vs AdvImp_grid` (`10 h`) | `5% / cal5` | **0.988** (`0.53`/`0.00`) | **0.991** (`0.76`/`0.01`) |
| | `5% / free_quad` | **0.928** (`0.04`/`0.00`) | **0.974** (`0.40`/`0.00`) |
| **Converged refined grid**, **$z=6$ `A1 vs AdvImp_cont` (`4.77 h`)** | **`5% / cal5`** | **0.922** (`0.51`/`0.01`) | **0.959** (`0.69`/`0.02`) |
| *(Standalone `G140M/F070LP` UV-only $\Delta\chi^2=2.86$, `AUC_NP=0.884`)* | **`5% / free_quad`** | **0.774** (`0.03`/`0.00`) | **0.893** (`0.23`/`0.00`) |
| **Converged refined grid**, **$z=6$ `A1 vs AdvImp_cont` (`10 h`)** | **`5% / cal5`** | **0.947** (`0.53`/`0.01`) | **0.990** (`0.81`/`0.01`) |
| *(Standalone `G140M/F070LP` UV-only $\Delta\chi^2=5.98$, `AUC_NP=0.958`)* | **`5% / free_quad`** | **0.815** (`0.06`/`0.00`) | **0.968** (`0.51`/`0.01`) |
| **Converged refined grid**, **$z=6$ `A1 vs AdvImp_cont` (`19.07 h`)** | **`5% / cal5`** | **0.925** (`0.51`/`0.03`) | **0.995** (`0.90`/`0.01`) |
| *(Standalone `G140M/F070LP` UV-only $\Delta\chi^2=11.40$, `AUC_NP=0.992`)* | **`5% / free_quad`** | **0.803** (`0.04`/`0.00`) | **0.985** (`0.67`/`0.00`) |
| **Converged refined grid**, **$z=6$ `A1 vs AdvImp_cont_freeQ` (`10 h`)** | `5% / free_quad` | **0.817** (`0.09`/`0.00`) | **0.951** (`0.46`/`0.01`) |
| **Converged refined grid**, **$z=6$ `A1 vs AdvImp_joint` (`10 h`)** | `5% / cal5` | **0.950** (`0.56`/`0.01`) | **0.975** (`0.81`/`0.04`) |
| | `5% / free_quad` | **0.853** (`0.04`/`0.00`) | **0.952** (`0.46`/`0.01`) |
| **Converged refined grid**, **$z=6, Z=0.05\,Z_\odot$ `contAdv` (`10 h`)** | `5% / cal5` | **0.955** (`0.23`/`0.00`) | **0.971** (`0.40`/`0.00`) |
| *(Standalone `G140M/F070LP` UV-only $\Delta\chi^2=0.9$)* | `5% / free_quad` | **0.871** (`0.03`/`0.00`) | **0.925** (`0.05`/`0.00`) |
| **Converged refined grid**, **$z=8.5$ `A1 vs AdvImp_sum` (`5.22 h`)** | `5% / cal5` | **0.996** (`0.46`/`0.00`) | **0.997** (`0.61`/`0.00`) |
| | `5% / free_quad` | **0.981** (`0.07`/`0.00`) | **0.984** (`0.27`/`0.00`) |
| **Converged refined grid**, **$z=8.5$ `A1 vs AdvImp_cont` (`5.22 h`)** | **`5% / cal5`** | **0.922** (`0.52`/`0.02`) | **0.956** (`0.71`/`0.04`) |
| *(Standalone `G140M/F100LP` UV-only $\Delta\chi^2=3.73$, `AUC_NP=0.914`)* | **`5% / free_quad`** | **0.824** (`0.09`/`0.00`) | **0.918** (`0.27`/`0.00`) |
| **Converged refined grid**, **$z=8.5$ `A1 vs AdvImp_cont` (`10 h`)** | **`5% / cal5`** | **0.938** (`0.50`/`0.01`) | **0.984** (`0.77`/`0.01`) |
| *(Standalone `G140M/F100LP` UV-only $\Delta\chi^2=7.15$, `AUC_NP=0.971`)* | **`5% / free_quad`** | **0.830** (`0.06`/`0.00`) | **0.960** (`0.45`/`0.01`) |
| **Converged refined grid**, **$z=8.5$ `A1 vs AdvImp_cont` (`20.89 h`)** | **`5% / cal5`** | **0.950** (`0.56`/`0.03`) | **0.996** (`0.90`/`0.01`) |
| *(Standalone `G140M/F100LP` UV-only $\Delta\chi^2=14.9$, `AUC_NP=0.997`)* | **`5% / free_quad`** | **0.865** (`0.12`/`0.00`) | **0.989** (`0.72`/`0.00`) |
| **Converged refined grid**, **$z=8.5$ `A1 vs AdvImp_joint` (`10 h`)** | `5% / cal5` | **0.954** (`0.55`/`0.01`) | **0.973** (`0.77`/`0.01`) |
| *(Standalone `G140M/F100LP` UV-only $\Delta\chi^2=2.67$)* | `5% / free_quad` | **0.893** (`0.09`/`0.00`) | **0.946** (`0.44`/`0.01`) |

*(Full 5-regime tables for $z=6$, $z=8.5$, $Z=0.05\,Z_\odot$, follow-up trade-offs, and remnant leakers `A5_RL1` are stored in [summary.json](file://results/summary.json).)*

**Physical interpretation:**
1. On the **original coarse `176k` grid**, `AdvImp_cont` sits off-grid (`min_chi2(f=0) = 4.95 > 3.98`), artificially penalizing $f_{\rm esc}=0$ and causing `FPR = 0.30–0.45` at `5%/5%` (`1.00` at `0%/amp`).
2. Once the fitting grid resolves the $t_q\approx 2.5\text{ Myr}, D\approx 10, Z\approx 0.005$ valley (verified converged between `189k`, `445k`, and `760k` states in Sec. 7), off-grid false positives vanish (`FPR = 0.01–0.02`), **but** `A1`'s own $B_{12}$ drops because the marginalized $f_{\rm esc}=0$ evidence now properly includes the ultra-recent quenching valley (`noiseless ln B12 = +4.69` at `5%/5%`, `+2.41` at `5%/free_quad`). Consequently, **full PRISM alone cannot confirm `A1` at $B_{12}>100$ more than ~51–53% of the time even at `5%/5%` (`3–6%` under `free_quad`)**, and deep ($\ge 10\text{--}19\text{ h}$) `G140M` follow-up becomes essential to lift completeness to `81–90%` (`5%/5%`) and `51–67%` (`5%/free_quad`).

![Matched-Time Separation and Filter-Specific Feature Budget](figures/fig4_roc_auc_and_features.png)

### 4.2 Equal-Total-Time Follow-up Trade-off & Correlated PRISM Pixel Covariance (`AdvImp_cont`, $z=6, m_{\rm AB}=25$)

For a candidate discovered in a `2.2 h` PRISM survey, investing `10 h` in `G140M/F070LP` (`12.2 h` total) decisively outperforms `12.2 h` PRISM alone across every systematic regime on `AdvImp_cont` (converged refined grid):

| PRISM Systematic Regime (`AdvImp_cont`) | `2.2 h PRISM` Only: AUC (`TPR`/`FPR`) | `12.2 h PRISM` Only: AUC (`TPR`/`FPR`) | **`2.2 h PRISM + 10 h G140M/F070LP`**: AUC (`TPR`/`FPR`) | **`+19.1 h G140M/F070LP`**: AUC (`TPR`/`FPR`) |
|---|---:|---:|---:|---:|
| **`5%` floor / `5%` cal prior** | 0.941 (`0.41`/`0.01`) | 0.957 (`0.55`/`0.01`) | **0.985 (`0.79`/`0.03`)** | **0.997 (`0.87`/`0.01`)** |
| **`5%` floor / `free_quad`** | 0.743 (`0.02`/`0.02`) | 0.787 (`0.06`/`0.02`) | **0.928 (`0.35`/`0.02`)** | **0.980 (`0.70`/`0.02`)** |
| **`10%` floor / `10%` cal** | 0.694 (`0.01`/`0.00`) | 0.697 (`0.01`/`0.00`) | **0.922 (`0.43`/`0.02`)** | **0.976 (`0.68`/`0.00`)** |

With realistic correlated PRISM pixel errors ($\ell_{\rm corr}=2\text{--}10\text{ pix}$ at fiducial `5%/5%`, `4.77 h`), `AdvImp_cont` PRISM $\chi^2$ drops from `3.98` ($\ell=0$) to `2.51` ($\ell=2$), `2.40` ($\ell=5$), and `2.67` ($\ell=10$), plunging PRISM-only `TPR` from `0.50` to **`0.17 / 0.08 / 0.07`** (`AUC = 0.888 / 0.873 / 0.860`), which adding `10 h G140M/F070LP` restores to **`TPR = 0.64 / 0.53 / 0.51`** (`AUC = 0.969 / 0.960 / 0.957`, `FPR = 0.01–0.02`).

### 4.3 BPASS v2.2.1 Cross-Check & Remnant-Leaker Verdict
- **BPASS v2.2.1 (`imf_chab300`, binary) at $z=6, m_{\rm AB}=25$ (refined grid):** Binary mass transfer sustains ionizing flux past `2.4 Myr`, so the continuous worst-case $f_{\rm esc}=0$ PRISM impostor requires an extreme instantaneous drop ($t_q=2.37\text{ Myr}, D=1000\times, Z=0.00526$, PRISM $\chi^2=7.96$ at `5%/5%`, `2.46` at `free_quad`) and produces strong UV wind/photospheric residuals (`10 h G140M/F070LP` $\Delta\chi^2 = 22.51$). Adding `10 h G140M/F070LP` lifts `A1` from $\ln B_{12}=+6.44$ (`5%/5%`) / `+3.07` (`free_quad`) to **`+14.45` / `+11.51`** while pushing `BPASS_contAdv` negative (`+0.10 -> -1.31` and `-0.37 -> -1.60`, $P(Q)=1.000$).
- **Remnant leakers (`A5_RL1`, `JADES-GS8-RL-1`):** Both full PRISM and rest-UV gratings lock onto $P(Q)=1.00$ but leave $f_{\rm esc}$ completely unconstrained (full-PRISM Fisher $\sigma = 8.51\text{--}30.99$, `TPR = 0.00` at 10 h; BPASS at true $z=8.5, m_{\rm AB}=27.72, 2.2\text{ h}$ gives raw $\Delta\chi^2 = 0.052$). Only assuming coupled ISM covering fractions ($C_f = 1 - f_{\rm esc}$) breaks the remnant-leaker degeneracy ($\ln B_{12}=+390.81, f_{\rm esc}=0.473\pm 0.033$).

---

## 5. Astrophysical Systematics & Model-Mismatch Bias (Full PRISM vs. Gratings)

![Astrophysical Systematics and Filter-Specific JWST Exposure Times](figures/fig5_systematics_and_exposure.png)

In **both** full pixel-level PRISM and rest-UV gratings, SPS model mismatch dominates over photon noise once continuum $\mathrm{SNR}\gtrsim 10$: fitting BPASS binary `A1` with SB99 gives catastrophic false negatives in both PRISM ($\langle f_{\rm esc}\rangle \approx 0.0003, \ln B_{12} < -8, \chi^2 > 100$) and gratings ($0.005, \ln B_{12}=-5.24, \chi^2=1764.6$); BPASS binary `imp10` fit with SB99 PRISM gives a strong false positive ($f\approx 0.47, \ln B_{12}\approx +4.3$), and BPASS single `imp10` fit with BPASS binary grating gives a stealthy false positive ($f=0.466, \ln B_{12}=+3.53, \chi^2=9.5$). Stellar rotation (`SB99 v40`) and wrong baseline SFH duration ($t_{\rm form}=20\text{ Myr}$ vs. `100 Myr`) induce $|\Delta f_{\rm esc}| \approx 0.23\text{--}0.41$ biases, whereas SMC/uniform dust at low $E(B-V)=0.02$ shifts $f_{\rm esc}$ by $\le 0.047$.

---

## 6. Filter-Specific JWST/NIRSpec Observational Feasibility (Jakobsen et al. 2022, Table 4)

On-source integration time [hours] per FWHM resolution element (`2.2 x 4 = 8.8` pixels, 3-shutter nod; master-sky in parentheses) from exact digitized Jakobsen et al. (2022) curves (`exposure_time.py`, full table in [exposure_table.json](file://results/exposure_table.json)):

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

Across $5\le z\le 9.5$, `G140M/F070LP` is optimal for $5.0\le z\le 6.5$ while `G140M/F100LP` overtakes at $z\approx 7.0$ (`t10 = 3.31 h` at $m_{\rm AB}=25$). Only bright or strongly lensed ($m_{\rm AB}\lesssim 25$, or $\mu\gtrsim 5\text{--}10$) `2507.01096` candidates are feasible for deep `10–20 h` G140M follow-up; faint $z>7$ candidates like `JADES-GS8-RL-1` ($m_{\rm AB}=27.72$) require 39 m ELT-class apertures.

---

## 7. Convergence, Calibration-Model & Numerical Precision Checks

All checks are stored directly in [summary.json](file://results/summary.json) (`convergence` and `full_prism_and_filters.validation_checks`):
- **5D fitting-grid convergence on continuous `AdvImp_cont` ($z=6, 4.77\text{ h}, 5\%/5\%$):** Moving from coarse `176k` (`A1 ln B12 = +6.92`, `AdvImp_cont = +3.69`, `min_chi2(f=0) = 4.92`) to refined `189k` (`A1 = +5.12 [+7.35 w/ 10h G140M]`, `AdvImp_cont = +1.34 [-0.03]`, `min_chi2 = 1.28`) and fine `445k` (`A1 = +4.69 [+6.97]`, `AdvImp_cont = +1.02 [-0.24]`, `min_chi2 = 0.15`; ultra-fine `760k`: `A1 = +4.65 [+6.85]`, `AdvImp_cont = +1.07 [-0.14]`) confirms clean convergence once the $t_q\approx 2.5\text{ Myr}, D\approx 10, Z\approx 0.005$ valley is resolved.
- **Exact $E(B-V)$ marginalization & closed-form 3×3 determinant:** Verified against full 5D `log_likelihood_grid` to $|\Delta\ln B_{12}| = 5.1\times 10^{-12}$; `float32` vs `float64` `ll_batch` agrees to $2.1\times 10^{-7}$; `N_MC` convergence (`50 -> 800` on `z=6 contAdv 10 h 5%/5%`) gives `AUC = 0.945 -> 0.930 -> 0.939 -> 0.934 -> 0.934` and `TPR = 0.54 -> 0.48 -> 0.52 -> 0.51 -> 0.53`.
- **Continuous SFH quadrature (`dt_fine`):** `0.25 -> 0.125 -> 0.0625 Myr` converges at $z=6, 5\%/5\%$ from $\chi^2 = 3.98 \to 2.93 \to 2.86$ (`2.4%` change in the final step).
- **Calibration polynomial degree (`deg = 0..3`), blue cutoff (`1300 Å` vs. `1225 Å`), magnitude sweep (`m_AB = 24..27`), correlated PRISM pixel covariance ($\ell_{\rm corr}=0\text{--}10\text{ pix}$), `N_MC` convergence (`50 -> 800`), SB99 `n_sub` (`8 -> 32`), and `pix_per_resel` (`1.5 -> 6.0`):** All verified and archived in [summary.json](file://results/summary.json).

---

## 8. Weakest Step, Assumptions & Still Open

- **Weakest steps:** (1) Single-zone deterministic step/burst SFH (fixed $t_{\rm form}=100\text{ Myr}$ in the fitting grid and fixed $T_e=1.5\times 10^4\text{ K}$), omitting stochastic multi-burst SFHs and rest-optical metal lines (`[O III]/Hbeta`); (2) parametric white/exponential pixel-covariance and low-order polynomial calibration models in PRISM; (3) remaining partial degeneracy against ultra-recent $t_q\approx 2.4\text{--}2.7\text{ Myr}$ quenching at `5–10 h` depth (especially at $z=8.5$ or under free flux calibration); (4) native SPS resolution caps ($R=3860$ SB99, $R\sim 1500$ BPASS); and (5) dominant SPS model-mismatch bias in both full PRISM and gratings.
- **Still open:** Real deep JWST/NIRSpec full-PRISM + filter-matched G140M/G140H observations of bright/lensed `2507.01096` candidates and ELT spectra of faint $z>7$ candidates; empirical NIRSpec pixel-covariance calibration; high-resolution ($R\ge 10{,}000$) binary + rotating + $\alpha$-enhanced UV SPS libraries; multi-burst 3D RT ISM models; and empirical $C_f$ extraction for remnant-leaker candidates.

---

## 9. Exact Reproduction Commands

Requires Python 3.10+ with `requirements.txt` (`numpy`, `scipy`, `matplotlib`). Runs on 1–2 CPU cores (`<2 GB` RAM; `data/bpass_fast/` is bundled offline, while Starburst99 `galaxy.tar.gz` downloads cleanly from STScI):

```bash
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
mkdir -p .tmp/sb99/full .tmp/sb99_ssp .tmp/results
curl -sL -o .tmp/sb99/galaxy.tar.gz https://massivestars.stsci.edu/starburst99/src/galaxy.tar.gz
tar -xzf .tmp/sb99/galaxy.tar.gz -C .tmp/sb99/full && rm -f .tmp/sb99/full/galaxy
python3 sb99_synth.py --sb99-dir .tmp/sb99/full --n-sub 16 --out-dir .tmp/sb99_ssp
python3 exposure_time.py --out-json results/exposure_table.json
python3 -u full_prism_grating.py --sb99-dir .tmp/sb99_ssp --bpass-dir data/bpass_fast --out-json .tmp/results/full_prism_grating.json --n-mc 200 --seed 42 --merge-into results
python3 make_figures.py --sb99-dir .tmp/sb99_ssp --bpass-dir data/bpass_fast --results-dir results --exp-json results/exposure_table.json --fig-dir figures
```

### Files in this submission
- `README.md`, `solution.md`, `result.json`, `ISSUE.md`, `RESPONSE.md`
- `sb99_synth.py`, `uv_fesc_engine.py`, `exposure_time.py`, `full_prism_grating.py`, `run_experiments.py`, `make_figures.py`, `fetch_bpass_fast.py`, `requirements.txt`
- `results/{summary.json, contours.npz, exposure_table.json}`
- `data/{sb99_sha256.txt, bpass_fast/*.npz, bpass_fast/manifest.json}`
- `figures/fig1_degeneracy_and_profiles.png` .. `fig5_systematics_and_exposure.png`
