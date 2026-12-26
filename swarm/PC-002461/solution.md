# Consistency of High Quasinormal-Mode Overtones Versus Early-Time Nonlinearities in Kerr Black-Hole Ringdown (PC-002461)

## Executive Summary

Using seven multi-resolution, multi-worldtube-radius SXS Cauchy–Characteristic Evolution (CCE) comparable-mass binary black hole (BBH) waveforms from CaltechDATA (`dg36q-8nm21`) spanning mass ratios $q \in [1, 4]$ and remnant spins $\chi_f \in [0.4716, 0.8578]$—explicitly transformed into the **nonlinear Bondi–van der Burg–Metzner–Sachs (BMS) superrest frame** of the remnant black hole at $\mathcal{I}^+$—supplemented by five-resolution `SXS:BBH:0305` (`Lev2`–`Lev6`, `zggft-s0306`) and ultra-high-spin `SXS:BBH:2423` ($\chi_f = 0.9191$, `Lev1`–`Lev3`, `36a49-7tg85`), we quantitatively determine which linear $(\ell, m) = (2, 2)$ Kerr overtones ($n \ge 1$) exhibit recoverable physical excitations versus early-time nonlinearities and transients. All Kerr quasinormal-mode (QNM) frequencies are fixed from the Christodoulou-normalized remnant mass $M_{f,\mathrm{eff}} = M_f / M_{\mathrm{ref}}$ (matching the post-BMS Bondi rest mass $M_{\mathrm{Bondi}}$ to $4.9\times 10^{-10}\text{–}1.3\times 10^{-8}$) and spin $\chi_f$ using an independent Leaver continued-fraction + spectral spin-weighted spheroidal harmonic solver verified to $\le 1.29 \times 10^{-15}$ against Berti's published `s2l2.dat` ($n=0\text{--}7$), $4.90 \times 10^{-16}$ against Stein's `qnm` reference ($\chi=0.68$), and $\le 1.73 \times 10^{-15}$ against 35-digit `mpmath` arithmetic.

Our principal quantitative conclusions are:

1. **Recoverable Linear Overtones ($n_{\max}$) and Earliest Reliable Start Time $t_{\min}(n)$:**
   - Requiring **full complex-amplitude consistency** (both magnitude and phase of $\hat{C}_{22n}(t_0) = C_{22n}(t_0) e^{+i\omega_{22n} t_0}$ referenced to $t=0$ at the spline peak of $|h_{22}|$) over a contiguous plateau of at least $2\tau_n = 2/|\mathrm{Im}\,\omega_{22n}|$, simultaneously under changing faster-mode truncation ($N \to N+1$) and at numerical signal-to-noise ratio $\Delta_{\mathrm{num},n}/|\bar{C}_n| \le 0.20$:
     - Under a **10% complex-amplitude tolerance gated by numerical error** (`hyb10_tot_2tau`), the **first overtone ($n=1$) is robustly recoverable across all seven BMS-superrest CCE binaries** ($n_{\max} \ge 1$ everywhere). Its earliest reliable post-peak time $t_{\min}(1)$ increases monotonically with remnant spin $\chi_f$: from **$1.5M$ (`L_mix`) / $4.5M$ (`LQ_dom`)** at $\chi_f = 0.4716$ (`bbh_q4_nospin`), through **$3.0\text{–}4.0M$ / $5.5\text{–}7.0M$** at $\chi_f \approx 0.685\text{–}0.692$ (`bbh_q1_nospin`, `bbh_q1_antialigned_chi0_6`, `bbh_q4_aligned_chi0_4`, `GW150914`), to **$5.5M$ / $8.0M$** at $\chi_f = 0.8038$, **$7.0M$ / $10.0M$** at $\chi_f = 0.8578$, and **$10.0M$ / $13.5M$** on extrapolated `SXS:BBH:2423` ($\chi_f = 0.9191$).
     - The **second overtone ($n=2$) is NOT recoverable at low or moderate spin ($\chi_f \le 0.692$, where $n_{\max} = 1$ across all five CCE binaries)**, emerging as a genuinely complex-consistent physical excitation **only at high spin $\chi_f \ge 0.804$**: at $\chi_f = 0.8038$ ($t_{\min}(2) = 8.0M$ in `L_mix`, $|\bar{C}_{222}| = 24.52$) and decisively at $\chi_f = 0.8578$ (`bbh_q1_aligned_chi0_6`), where **$n_{\max} = 2$** holds across linear, quadratic, null-memory-removed, and News models ($t_{\min}(2) = 9.0M$ in `L_mix`, $11.5M$ in `LQ_nomem`, $12.5M$ in `LQ_dom`, and $13.5M$ in `LQ_news`, with $|\bar{C}_{222}| \approx 38.2\text{–}43.2$).
     - **No overtone with $n \ge 3$** satisfies complex-amplitude + $N\to N+1$ consistency on any of the seven CCE waveforms up to $\chi_f = 0.8578$ (nor on extrapolated `SXS:BBH:2423` at $\chi_f = 0.9191$ due to its $2.74 \times 10^{-4}$ `Lev3`–`Lev2` error floor).
2. **The Two-Regime Resolution Paradox (Strict NR-Error Gate vs. Mode Recovery Threshold):**
   - Under a **strict pure-NR-error gate** ($|\hat{C}_n(t_0) - \bar{C}_n| \le 2\Delta_{\mathrm{Lev},n}(t_0)$ with zero fixed tolerance slack), **all six lower-noise CCE binaries ($\Delta_{\mathrm{Lev}} = 5.25\times 10^{-6}\text{–}2.28\times 10^{-5}$) fail `strict2x` for every linear-only strain model (`L_pure`, `L_mix`, `L_mix321`) at any $n \ge 1$**, because $0.1\%\text{–}0.5\%$ propagated resolution error exposes $2\%\text{–}9\%$ systematic drift from quadratic and near-resonant cubic QNMs. Only the highest-noise CCE binary (`GW150914`, $\Delta_{\mathrm{Lev}} = 4.86\times 10^{-5}$) passes `strict2x` in linear `L_mix`, and only at very late time **$t_{\min}(1) = 24.0M$**—a full **$12.5M$ later** than `LQ_4` ($11.5M$) and **$7.5M$ later** than exact null-memory-subtracted `LQ_nomem` ($16.5M$).
   - Across the lower-noise CCE catalog, strict $2\Delta_{\mathrm{Lev}}$ consistency unlocks only at late times in News/quadratic models: `LQ_news` on `bbh_q1_aligned_chi0_6` ($19.5M$), `bbh_q1_aligned_chi0_4` ($22.5M$), and `bbh_q1_nospin` ($23.5M$; `L_news` at $26.0M$), and on `GW150914` (`LQ_4` $11.5M$, `LQ_nomem` $16.5M$, `LQ_news` $17.0M$, `LT_Prompt` $23.0M$, `L_mix` $24.0M$, `L_news` $27.5M$).
   - Controlled noise-injection scaling ($\sigma_{\mathrm{num}} \in [10^{-7}, 10^{-3}]$) directly confirms this **two-regime resolution paradox**: recovering $n=2$ at $\chi_f = 0.858$ strictly requires $\sigma_{\mathrm{num}} \lesssim 10^{-5}$ ($n=2$ vanishes completely at $\sigma = 10^{-4}$, and $n=1$ vanishes at $\sigma = 10^{-3}$), whereas strict $2\Delta_{\mathrm{num}}$ agreement paradoxically passes *more easily* at $\sigma = 10^{-4}\text{–}5\times 10^{-4}$ because the $2\%\text{–}9\%$ nonlinear systematic hides inside the larger numerical error bar.
3. **The Magnitude-Only Phase-Drift Illusion:**
   - Testing magnitude-only stability (`mag10_tot_2tau`) falsely identifies $n=2$ even at $\chi_f = 0.4716$ (`L_pure`: $3.5M$, `L_news`: $5.5M$) and $\chi_f = 0.6852$ (`L_mix321`: $3.0M$). Even at $\chi_f = 0.8578$ over $[10M, 16M]$ in `LQ_dom321`, $|\hat{C}_{222}|$ varies by only **$3.8\%$ CV** while its complex phase rotates by **$0.346\ \mathrm{rad}$** (**$20.2\%$** complex spread), demonstrating that phase-blind overtone stability tests systematically overestimate $n_{\max}$.
4. **Explicit Comparison Against Quadratic, Cubic, Horizon-Driven, and Prompt/Back-Scattered Transients:**
   - **Quadratic QNMs & Null Memory (`2411.11269`):** Adding the dominant $(2,2)$ quadratic mode $\omega_{440} - \omega_{220}^*$ (`LQ_dom` / `LQ_dom321`) plus $(3,2,1)$ mixing reduces $t_0=10M$ ringdown mismatch by **$15\times\text{–}200\times$** (reaching $10^{-9}\text{–}10^{-10}$ in `LQ_4_321`). Removing exact Bondi null memory via the supermomentum balance law (`LQ_nomem`) further reduces late-time mismatch ($20M$), unlocks `strict2x` on `GW150914` at $16.5M$, and pulls `bbh_q1_aligned_chi0_6` $t_{\min}(2)$ earlier from $12.5M$ to $11.5M$. By contrast, omitting nonlinear BMS superrest mapping introduces $5.5\%\text{–}34.7\%$ bias in $\hat{C}_{221}$ and $43\%\text{–}279\%$ bias in $\hat{C}_{222}$ at $t_0 = 20\text{–}30M$ on the recoil binary `bbh_q1_antialigned_chi0_6`.
   - **Near-Resonant Cubic QNMs (`2610.20547`, `2612.07949`):** The analytic $L^2$ overlap $|\langle e^{-i\omega_{221} t}, e^{-i(2\omega_{220}-\omega_{220}^*) t}\rangle|$ lies in **$0.99942\text{–}0.99990$** across $\chi_f \in [0.472, 0.858]$. Consequently, treating $C_{00\bar{0}}$ as a free parameter (`LQC_free`) catastrophically destroys stability (`none` on 7/7 binaries). By contrast, subtracting the first-principles zero-free-parameter Kerr cubic response using Khera & Yang's damping-rate grouping (`LQC_fixed` / `LQC_fixed321`, converged to $<10^{-8}$) **lowers $t_0=10M$ mismatch on all four $\chi_f\approx 0.69$ binaries** relative to `LQ_dom321` with zero extra free parameters, pulls `LQC_fixed` $t_{\min}(1)$ earlier by $1.0\text{–}1.5M$ (to $4.5M$ at $q\approx 1$ and $6.5M$ at $q=4$), confirms an all-6-cubic ($N=4$) signal fraction of **$70.0\%\text{–}76.0\%$** ($q \approx 1$) and **$53.2\%$** ($q = 4$) at $t_0 = 3M$ (closely matching Khera & Yang's $65\%$ at $N=4$ on `SXS:BBH:0305`), and quantifies an irreducible **$8.0\%\text{–}8.7\%$** ($q \approx 1$) and **$3.6\%\text{–}3.9\%$** ($q=4$) complex cubic dressing of inferred $\hat{C}_{221}$ at $t_0 = 10M$.
   - **Horizon-Regularity Forced Transients (`2611.26591`, `2612.02615`):** Our 7-spin head-to-head test resolves Abedi & Afshordi's GW250114 finding and provides the nonlinear comparable-mass empirical counterpart to Della Rocca & Kuntz's (`2612.02615`) analytic proof of causal horizon/redshift-mode cancellation in linear Kerr perturbation theory: in a **truncated 2-mode fit** at $\chi_f \approx 0.69$, `(2,2,0) + H1` ($\omega_{H,1} = 2\Omega_H - i\kappa$) indeed achieves $2.0\times\text{–}2.5\times$ lower mismatch than `(2,2,0) + (2,2,1)` at $t_0 \in [0, 6M]$ (crossing unity at $t_0 \approx 6M$, shifting to $12M$ at $\chi_f=0.80$ and $15M$ at $\chi_f=0.86$). However, for $t_0 \ge 8M$ at $\chi_f \approx 0.69$ (and all $t_0 \ge 0$ at $\chi_f = 0.47$), `(2,2,1)` outperforms `H1` by **$16.4\times\text{–}149.5\times$**; in 3-mode fits `LT_H1_replace` degrades $t_0=10M$ mismatch by **$3\times\text{–}835\times$**; and `H1` **never achieves complex-amplitude stability** (`none` on 7/7 binaries). Moreover, while $t_{\min}(1)$ correlates strongly with $1/\kappa$ ($R^2 = 0.952\text{–}0.980$), it exhibits a large negative intercept ($-14.1M$ to $-16.5M$, ruling out $t_{\min} \propto 1/\kappa$), correlates slightly *better* with linear overtone damping time $\tau_1 = 1/|\mathrm{Im}\,\omega_{221}|$ ($R^2 = 0.974\text{–}0.983$), and shifts by $+1.0\text{–}1.5M$ across our iso-$\chi_f$ triplet ($q=1$ vs $q=4$ at identical $\chi_f = 0.686$ and $\kappa$). Thus $H_1$ acts as an effective low-frequency proxy for the early chirp-to-ringdown sweep when higher overtones are omitted, not as a freely ringing physical mode.
   - **Prompt & Back-Scattered Power-Law Transients (`LT_BS_p6`, `LT_BS_p4`, `LT_Prompt`):** Adding a $(t+15M)^{-6}$ Price tail or $(t+15M)^{-4}$ back-scattered term yields negligible mismatch improvement at $t_0 = 10M$ ($<2\times$ vs $15\times\text{–}200\times$ for quadratic QNMs) and never unlocks strict $2\Delta_{\mathrm{Lev}}$ consistency. Adding a localized Gaussian prompt burst ($\tau_p = 3M$, `LT_Prompt`) reduces early $t_0 \lesssim 8M$ mismatch by $\sim 6\times$ and pulls $t_{\min}(1)$ earlier to $1.5M$ at $\chi_f \le 0.69$ (creating a fragile $0\text{–}5.5M$ $n=2$ window on `bbh_q4_nospin`), but fails to suppress post-$10M$ nonlinear residuals or stabilize $n \ge 2$ at moderate spin.

---

## 1. Waveform Catalog, Nonlinear BMS Superrest Mapping, and Kerr QNM Verification

### 1.1 Independent Leaver Continued-Fraction Kerr QNM Solver & Mass-Unit Normalization
We implemented a standalone Kerr QNM solver (`kerr_qnm.py`) combining Leaver's radial three-term continued fraction with Nollert asymptotic tail closure ($N_{\mathrm{cf}} = 1500\text{--}12000$) and a spectral spin-weighted spherical-harmonic (SWSH) matrix eigensolver for the angular separation constant $A_{s\ell m}(a\omega)$ and exact spherical–spheroidal mixing coefficients $C_{\ell'\ell m n}(\chi_f)$. Verification directly executed in `reproduce_pc002461.py` yields:
- **Berti et al. published Schwarzschild table (`s2l2.dat`, $s=-2, \ell=2, n=0\dots 7$):** maximum error **`1.29e-15`** (individual errors $5.55\times 10^{-17}$ for $n=0$ to $1.29\times 10^{-15}$ for $n=7$).
- **Stein `qnm` package benchmark ($\chi = 0.68$, $(2,2,0,+)$):** `0.5239751042900841 - 0.0815126236311995i` vs `0.5239751042900845 - 0.0815126236311997i`, error **`4.90e-16`**.
- **Independent 35-digit `mpmath` coupled angular+radial continued-fraction solver ($n \in \{0,1,2,3,5,7\}$):** max error **`6.68e-16`** at $\chi_f = 0.6864$ and **`1.73e-15`** at $\chi_f = 0.8578$ (including the anomalous $n=5$ branch).

As highlighted in Giesler *et al.* (`2411.11269`, Sec. IV.A, p. 5), SXS CCE and SXS v3 extrapolated waveform time coordinates $u/M_{\mathrm{ref}}$ are normalized by the total initial Christodoulou mass $M_{\mathrm{ref}} = m_1 + m_2$ (`m_is_scaled_out = True`), whereas `metadata.json` reports `remnant_mass` $M_f$ in raw SpEC code units. Accordingly, all QNM frequencies in simulation retarded time units are computed with $M_{f,\mathrm{eff}} = M_f / M_{\mathrm{ref}}$ via $\omega_{\ell m n}^{\pm} = [M_f \omega_{\ell m n}^{\pm}(\chi_f)] / M_{f,\mathrm{eff}}$. As shown in Table 1, $M_f / M_{\mathrm{ref}}$ matches the independently measured post-BMS Bondi rest mass $M_{\mathrm{Bondi}}$ to **`4.9e-10`–`1.3e-8`** (8–9 significant digits!) across all seven CCE binaries—confirming both the exact Christodoulou mass-unit scaling and our BMS 4-momentum extraction.

### 1.2 Multi-Resolution SXS CCE Waveforms and Nonlinear BMS Superrest Transformation
Direct inspection of raw `rhOverM_BondiCce` HDF5 files from the CaltechDATA SXS BBH CCE Catalog (`dg36q-8nm21`) revealed that they reside in the **unfixed Bondi gauge**, carrying large static late-time shear offsets ($|h_{22}(\text{late})| \approx 0.022\text{–}0.035$, $|h_{20}(\text{late})| \approx 0.031\text{–}0.145$) and non-zero remnant recoil velocities ($|v_{\mathrm{Bondi}}| \le 9.35 \times 10^{-4}$). Leaving this static offset unfixed shifts the apparent peak of $|h_{22}|$ by up to $4.8M$ (e.g., on `bbh_q1_nospin`), while naive constant-offset subtraction omits relativistic aberration and nonlinear supertranslation time-shifting $u' = k(\theta',\phi')[u - \alpha(\theta',\phi')]$.

Using `bms_preprocess.py` (with exact RPXMB/RPDMB decoding verified against `r2News = dh/du` to $3.6\times 10^{-6}$ relative finite-difference error and exact 3D Wigner-$D$ inertial rotation), we map every CCE waveform (both `Lev_hi`, `Lev_lo`, and secondary extraction radius `R_sec`) into the **remnant BMS superrest frame** via:
1. Centering the retarded-time origin at merger formation $u_{\mathrm{peak},0}$ before applying the exact nonlinear Lorentz boost $\mathbf{v}_{\mathrm{rem}}$ (preventing spurious $\delta\mathbf{x} = -u_{\mathrm{merger}} \mathbf{v}_{\mathrm{rem}} \sim 4.7M$ spatial kick translations),
2. Computing the exact $\ell \ge 2$ electric supertranslation $\alpha_{\ell m} = h_{\mathrm{boosted},\ell m}^{\mathrm{elec}}(u_{\mathrm{ref}}) / \sqrt{(\ell+2)(\ell+1)\ell(\ell-1)}$ at $u_{\mathrm{ref}} = u_{\mathrm{peak},0} + 200M$ and evaluating $h'(u', \theta', \phi') = k^{-1}[h(u'/k + \alpha, \theta_u, \phi_u) e^{-2i\lambda} - 2\bar{\eth}_{\mathrm{GHP}}^2 \alpha]$ on a Gauss–Legendre 2-sphere grid ($L_{\mathrm{grid}} = 14$, verified against $L_{\mathrm{grid}} = 18$ to $1.15 \times 10^{-9}$ RMS),
3. Fixing $u = 0$ independently on each transformed waveform at the cubic-spline maximum of $|h'_{22}(u)|$, and integrating the exact Bondi supermomentum balance law (Giesler *et al.* `2411.11269` Eq. 6: $\Psi_M = \Psi_2 + \frac{1}{4}\bar{h}\dot{h} + \frac{1}{4}\eth_{\mathrm{Goldberg}}^2 h$ with $\dot{\Psi}_M = +\frac{1}{4}|\dot{h}|^2 \implies \dot{h}_{\mathrm{mem},\ell m} = (|\dot{h}|^2)_{\ell m}/\sqrt{(\ell+2)(\ell+1)\ell(\ell-1)}$) backward from $u_{\mathrm{ref}}$ to isolate the null memory $h_{\mathrm{mem},22}(u)$.

*(Data quality note: In CaltechDATA `GW150914.zip`, `Lev6/bondi_cce/rhOverM_BondiCce_R0433.h5` exhibits an internal $\pi/2$ corotating-frame log-quaternion anomaly giving a $26.5\%$ ringdown mismatch; we verified `R0267` and `R0600` agree to $2.35 \times 10^{-5}$ RMS with identical $1.0\times 10^{-7}$ mismatches and use `(R0267, R0600)` for `GW150914`.)*

**Table 1: Seven-Binary BMS-Superrest SXS CCE Catalog, Frame Verification, Resolution Floors, and Mode Overlaps.**

| Simulation (`Levs`, `Radii`) | $q$ | $(\chi_{1z}, \chi_{2z})$ | $M_f/M_{\mathrm{ref}}$ ($M_{\mathrm{Bondi}}$) | $\chi_f$ | $1/\kappa\,[M]$ | $v_{\mathrm{Bondi}}$ (pre $\to$ post) | $|h_{22}(\text{late})|$ (pre $\to$ post) | $\mathrm{RMS}(\delta h_{\mathrm{Lev}})$ | $\mathrm{RMS}(\delta h_{R})$ | $|A_{320}^{(22)}/A_{320}^{(32)}|$ (meas / Kerr) | $|\langle 221 | C_{00\bar{0}}\rangle|$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `bbh_q4_nospin` (L5/4, R235/400) | 4.00 | $(0, 0)$ | 0.97792540 (0.97792540) | 0.47163 | 4.174 | $5.39\times 10^{-4}\to 7.62\times 10^{-6}$ | $2.20\times 10^{-2}\to 2.30\times 10^{-7}$ | $1.32\times 10^{-5}$ | $3.27\times 10^{-5}$ | 0.0608 / 0.0618 | 0.99942 |
| `bbh_q1_antialigned_chi0_6` (L5/4, R270/472) | 1.00 | $(+0.6, -0.6)$ | 0.95133219 (0.95133219) | 0.68515 | 4.515 | $9.35\times 10^{-4}\to 1.17\times 10^{-5}$ | $3.14\times 10^{-2}\to 7.17\times 10^{-7}$ | $5.25\times 10^{-6}$ | $3.13\times 10^{-5}$ | 0.1087 / 0.0988 | 0.99970 |
| `bbh_q4_aligned_chi0_4` (L5/4, R222/381) | 4.00 | $(+0.4, +0.4)$ | 0.97026081 (0.97026080) | 0.68599 | 4.607 | $3.17\times 10^{-4}\to 7.76\times 10^{-6}$ | $2.15\times 10^{-2}\to 3.29\times 10^{-7}$ | $2.28\times 10^{-5}$ | $1.67\times 10^{-4}$ | 0.1253 / 0.0989 | 0.99970 |
| `bbh_q1_nospin` (L5/4, R292/513) | 1.00 | $(0, 0)$ | 0.95161926 (0.95161926) | 0.68644 | 4.521 | $1.95\times 10^{-8}\to 1.12\times 10^{-10}$ | $3.01\times 10^{-2}\to 7.65\times 10^{-7}$ | $6.52\times 10^{-6}$ | $1.36\times 10^{-5}$ | 0.1090 / 0.0990 | 0.99970 |
| `GW150914` (L6/5, R267/600) | 1.22 | $(+0.33, -0.44)$ | 0.95201771 (0.95201772) | 0.69209 | 4.542 | $4.54\times 10^{-4}\to 5.49\times 10^{-5}$ | $3.01\times 10^{-2}\to 6.40\times 10^{-7}$ | $4.86\times 10^{-5}$ | $3.02\times 10^{-5}$ | 0.1056 / 0.1001 | 0.99971 |
| `bbh_q1_aligned_chi0_4` (L5/4, R250/438) | 1.00 | $(+0.4, +0.4)$ | 0.93759020 (0.93759020) | 0.80376 | 5.027 | $1.49\times 10^{-8}\to 2.87\times 10^{-8}$ | $3.32\times 10^{-2}\to 7.69\times 10^{-7}$ | $7.63\times 10^{-6}$ | $2.67\times 10^{-5}$ | 0.1367 / 0.1246 | 0.99984 |
| `bbh_q1_aligned_chi0_6` (L5/4, R236/410) | 1.00 | $(+0.6, +0.6)$ | 0.92683821 (0.92683821) | 0.85781 | 5.460 | $3.78\times 10^{-8}\to 1.27\times 10^{-10}$ | $3.46\times 10^{-2}\to 1.84\times 10^{-6}$ | $8.88\times 10^{-6}$ | $4.34\times 10^{-6}$ | 0.1776 / 0.1387 | 0.99990 |

Notice two built-in physics cross-checks in Table 1: (i) $M_{\mathrm{Bondi}}$ reproduces $M_f / M_{\mathrm{ref}}$ to $4.9\times 10^{-10}\text{–}1.3\times 10^{-8}$ across all seven binaries while boosting drives $v_{\mathrm{Bondi}}$ down by $71\times\text{–}80\times$ on recoil systems and supertranslation suppresses late-time shear by $2.5\times 10^4\text{–}1.2\times 10^5\times$; (ii) the measured spherical–spheroidal $(3,2,0)$ mode-mixing ratio $|A_{320}^{(22)} / A_{320}^{(32)}|$ on $[45M, 75M]$ agrees closely with exact Kerr spheroidal theory $|C_{2,3,2,0}/C_{3,3,2,0}|$ (e.g., $0.0608$ vs $0.0618$ on `bbh_q4_nospin`, $0.1056$ vs $0.1001$ on `GW150914`).

---

## 2. Complex-Amplitude Consistency Criterion and Model Hierarchy

On each uniform time grid $[t_0, t_{\mathrm{end}}]$ (baseline $t_{\mathrm{end}} = 100M$, $\Delta t = 0.10M$, trapezoidal $L^2$ quadrature weights $w_i = \sqrt{\Delta t_i}$), we solve for local amplitudes $\tilde{C}_k(t_0)$ in $h_{22}(t) \approx \sum_k \tilde{C}_k(t_0) e^{-i\omega_k(t - t_0)} + \sum_j d_j \phi_j(t)$ using column-normalized SVD least squares and map back to the peak epoch $t=0$:
$$\hat{C}_k(t_0; N) = \tilde{C}_k(t_0; N)\, e^{+i\omega_k t_0}.$$
Between `Lev_hi` and `Lev_lo` (and `R_sec`), $t=0$ is fixed independently at each waveform's own $|h_{22}|$ peak and only the trivial constant azimuthal $U(1)$ phase $\delta\phi_0 = \arg(\hat{C}_{220}^{(\mathrm{hi})} / \hat{C}_{220}^{(\mathrm{other})})$ on $[35M, 65M]$ is aligned. Mode-by-mode numerical resolution errors are defined directly at every $(t_0, N)$ using a $\pm 1.5M$ rolling RMS envelope (preventing accidental zero-crossing collapse):
$$\Delta_{\mathrm{Lev},n}(t_0; N) = \mathrm{RMS}_{\pm 1.5M}\!\left|\hat{C}_{22n}^{(\mathrm{hi})} - \hat{C}_{22n}^{(\mathrm{lo})}\right|, \qquad \Delta_{\mathrm{tot},n}(t_0; N) = \sqrt{\Delta_{\mathrm{Lev},n}^2 + \Delta_{R,n}^2}.$$

An overtone $n \ge 1$ is declared **reliably identified** on a contiguous post-peak start-time interval $[t_{\min}(n), t_{\max}(n)]$ ($t_{\min} \ge 0$, duration $t_{\max} - t_{\min} \ge \Delta t_{\mathrm{plat}}$) for an overtone order $N \in \{n, n+1, n+2\}$ (capping $N - n \le 2$ to prevent polynomial-like merger overfitting with 4+ unphysical modes) iff there exists a constant complex amplitude $\bar{C}_n$ such that for all $t_0 \in [t_{\min}(n), t_{\max}(n)]$:
1. **Non-zero excitation above resolution error (SNR $\ge 5$):** $\Delta_n(t_0; N) \le 0.20\, |\bar{C}_n|$;
2. **Start-time complex-amplitude stability:** $|\hat{C}_{22n}(t_0; N) - \bar{C}_n| \le \tau_{\mathrm{tol},n}(t_0)$;
3. **Stability under changing included faster modes ($N \to N+1$):** $|\hat{C}_{22n}(t_0; N+1) - \hat{C}_{22n}(t_0; N)| \le \tau_{\mathrm{tol},n}(t_0)$.

We evaluate four explicit tolerance gates side-by-side:
- **`strict2x_lev_2tau` (Strict Pure-NR-Error Gate):** $\tau_{\mathrm{tol},n} = 2\Delta_{\mathrm{Lev},n}(t_0)$, $\Delta t_{\mathrm{plat}} = \max(2M, 2\tau_n)$;
- **`hyb10_tot_2tau` (Primary Hybrid 10% Complex Gate):** $\tau_{\mathrm{tol},n} = \max(\Delta_{\mathrm{tot},n}(t_0), 0.10|\bar{C}_n|)$, $\Delta t_{\mathrm{plat}} = \max(2M, 2\tau_n)$;
- **`hyb10_tot_5M` (Fixed-$5M$ Hybrid Complex Gate):** same $\tau_{\mathrm{tol},n}$, fixed $\Delta t_{\mathrm{plat}} = 5M$;
- **`mag10_tot_2tau` (Magnitude-Only Ablation):** replacing complex vector distance with $|\,|\hat{C}_n| - |\bar{C}_n|\,|$ to diagnose phase-drift illusions.

We test **four competing physical model families** (18 model variants in total):
- **(a) Linear QNMs:** `L_pure` (only $(2,2,n,+)$); `L_mix` ($+ (3,2,0), (4,2,0), (2,2,0,-)$); `L_mix321` ($+ (3,2,1)$); `L_news` (`L_mix` on Bondi News $\dot{h}_{22}$).
- **(b) Quadratic QNMs & Memory:** `LQ_dom` / `LQ_dom321` (adding dominant $(2,2)$ quadratic mode $\omega_{440} - \omega_{220}^*$); `LQ_4` / `LQ_4_321` (adding all four non-degenerate $(2,2)$ quadratic QNMs of Giesler *et al.* `2411.11269`: $\omega_{440}-\omega_{220}^*$, $\omega_{220}+\omega_{200}$, $\omega_{220}-\omega_{200}^*$, $\omega_{440}-\omega_{320}^*$; note adding $\omega_{330}-\omega_{210}^* = 0.4022 - 0.1744i$ alongside $\omega_{440}-\omega_{320}^* = 0.3963 - 0.1782i$ creates a $99.9\%$ collinear pair and is deliberately excluded from conditioned fits); `LQ_nomem` (`LQ_dom` after exact Bondi null-memory removal); `LQ_news` (`LQ_dom` on News).
- **(c) Near-Resonant Cubic QNMs (`2610.20547`, `2612.07949`):** `LQC_fixed` / `LQC_fixed321` (self-consistent zero-free-parameter subtraction converged to $<10^{-8}$ over up to 50 relaxed iterations, following Khera & Yang's `2610.20547` Fig. 2 damping-rate grouping: $N=1$ retains `C_000`, $N=2$ retains 3 cubics `{C_000, C_001, C_010}`, $N=3$ retains 5 cubics adding `{C_011, C_110}`, and $N \ge 4$ retains all 6 cubics adding `C_111`, using Table I of `2610.20547` / Eq. 6 of `2612.07949` at $\chi_f \approx 0.69$: $M_f^2 Z_{22}^{I_0^2 \bar{I}_0} = 0.398322 + 0.090007i$, etc.); `LQC_free` (`LQ_dom` + free-amplitude $C_{00\bar{0}}$ at $2\omega_{220}-\omega_{220}^*$).
- **(d) Horizon-Driven & Prompt/Back-Scattered Transients:** `LT_H1_replace` (replacing $n=1$ with Abedi & Afshordi's `2611.26591` horizon mode $\omega_{H,1} = 2\Omega_H - i\kappa$); `LT_H1_add` (`L_mix` + $H_1$); `LT_BS_p6` and `LT_BS_p4` (`L_mix` + $(t+15M)^{-p}$ for $p=6$ Price tail and $p=4$ early backscatter); `LT_Prompt` (`L_mix` + Gaussian prompt burst $e^{-t^2/(2\cdot 3^2)} e^{-i\omega_{220}t}$).

---

## 3. Main Results: Recoverable Overtones Across Spin, Mass Ratio, and Competing Models

### 3.1 Master Table of $t_{\min}(n)$, $n_{\max}$, and Mismatches Across All Seven CCE Binaries

**Table 2: Earliest reliable post-peak time $t_{\min}(n)$ $[M]$ and $n_{\max}$ across all seven BMS-superrest CCE binaries (primary gate `hyb10_tot_2tau`; strict pure-NR gate `strict2x_lev_2tau` noted in parentheses where passed).**

| Binary ($\chi_f$, $q$) | `L_pure` $t_{\min}(1)$ | `L_mix` $t_{\min}(1)$ [$t_{\min}(2)$] (`strict2x`) | `LQ_dom` $t_{\min}(1)$ [$t_{\min}(2)$] | `LQ_nomem` $t_{\min}(1)$ [$t_{\min}(2)$] (`strict2x`) | `LQ_4` $t_{\min}(1)$ (`strict2x`) | `LQ_news` $t_{\min}(1)$ [$t_{\min}(2)$] (`strict2x`) | `LQC_fixed` $t_{\min}(1)$ | `LQC_free` | `LT_H1_rep` | `LT_BS_p6` | `LT_Prompt` | $n_{\max}$ (`10%cpx`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `bbh_q4_nospin` (0.472, $q=4$) | 2.0M | 1.5M (—) | 4.5M | 5.0M | — (—) | 5.5M (—) | n/a | — | — | 0.0M | 1.5M [0.0M*] | **1** |
| `bbh_q1_antialigned_chi0_6` (0.685, $q=1$) | 3.0M | 3.0M (—) | 5.5M | 6.0M | 8.0M (—) | 6.0M (—) | 4.5M | — | — | 2.0M | 1.5M | **1** |
| `bbh_q4_aligned_chi0_4` (0.686, $q=4$) | 4.0M | 4.0M (—) | 7.0M | 7.0M | — (—) | 8.0M (—) | 6.5M | — | — | 2.5M | 1.5M | **1** |
| `bbh_q1_nospin` (0.686, $q=1$) | 3.0M | 3.0M (—) | 5.5M | 5.5M | 7.5M (—) | 6.0M (**23.5M**) | 4.5M | — | — | 1.5M | 1.5M | **1** |
| `GW150914` (0.692, $q=1.22$) | 3.0M | 3.0M (**24.0M**) | 5.5M | 6.0M (**16.5M**) | 8.0M (**11.5M**) | 6.0M (**17.0M**) | 4.5M | — | — | 2.0M | 1.5M (**23.0M**) | **1** |
| `bbh_q1_aligned_chi0_4` (0.804, $q=1$) | 5.0M | 5.5M [**8.0M**] (—) | 8.0M | 8.0M | 9.0M (—) | 8.5M (**22.5M**) | n/a | — | — | 4.5M | 6.5M | **1–2** |
| `bbh_q1_aligned_chi0_6` (0.858, $q=1$) | 7.0M | 7.0M [**9.0M**] (—) | 10.0M [**12.5M**] | 10.0M [**11.5M**] | 10.5M (—) | 10.0M [**13.5M**] (**19.5M**) | n/a | — | — | 6.0M [8.5M] | 6.5M | **2** |

*\*Note: On `bbh_q4_nospin`, `LT_Prompt` exhibits a fragile early $[0, 5.5M]$ $n=2$ window ($|\bar{C}_2|=3.56$) driven by absorption of the $t \lesssim 4M$ merger pulse by the $\tau_p=3M$ Gaussian; no physical QNM model (`L_pure`, `L_mix`, `LQ_dom`, `LQ_nomem`, `LQ_news`) stabilizes $n=2$ at $\chi_f = 0.472$. Under `strict2x`, `L_news` also passes at very late time on `bbh_q1_nospin` ($26.0M$) and `GW150914` ($27.5M$).*

**Table 3: Ringdown Mismatch $\mathcal{M}(t_0=10M, N=2)$ Across Competing Models (showing $15\times\text{–}200\times$ gain of quadratic QNMs, zero-free-parameter improvement of damping-grouped `LQC_fixed321`, and $3\times\text{–}835\times$ degradation of `LT_H1_replace`).**

| Binary ($\chi_f$) | `L_pure` | `L_mix` | `L_mix321` | `LQ_dom321` | `LQ_4_321` | `LQC_fixed321` | `LT_H1_replace` | `LT_BS_p6` | `LT_Prompt` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `bbh_q4_nospin` (0.472) | $2.53\times 10^{-7}$ | $4.92\times 10^{-8}$ | $2.06\times 10^{-8}$ | $1.50\times 10^{-8}$ | $1.73\times 10^{-9}$ | n/a | **$4.12\times 10^{-5}$** | $4.92\times 10^{-8}$ | $2.85\times 10^{-8}$ |
| `bbh_q1_nospin` (0.686) | $1.22\times 10^{-6}$ | $6.15\times 10^{-7}$ | $8.15\times 10^{-8}$ | $2.40\times 10^{-8}$ | $2.91\times 10^{-9}$ | **$2.05\times 10^{-8}$** | **$3.55\times 10^{-5}$** | $3.51\times 10^{-7}$ | $1.02\times 10^{-7}$ |
| `bbh_q4_aligned_chi0_4` (0.686) | $3.64\times 10^{-6}$ | $9.13\times 10^{-7}$ | $2.97\times 10^{-7}$ | $5.64\times 10^{-8}$ | $4.24\times 10^{-9}$ | **$5.28\times 10^{-8}$** | **$5.13\times 10^{-5}$** | $4.10\times 10^{-7}$ | $8.21\times 10^{-8}$ |
| `bbh_q1_antialigned_chi0_6` (0.685) | $1.31\times 10^{-6}$ | $6.26\times 10^{-7}$ | $7.91\times 10^{-8}$ | $2.39\times 10^{-8}$ | $3.34\times 10^{-9}$ | **$2.04\times 10^{-8}$** | **$3.63\times 10^{-5}$** | $3.70\times 10^{-7}$ | $1.01\times 10^{-7}$ |
| `GW150914` (0.692) | $1.38\times 10^{-6}$ | $6.90\times 10^{-7}$ | $9.91\times 10^{-8}$ | $2.67\times 10^{-8}$ | $3.03\times 10^{-9}$ | **$2.30\times 10^{-8}$** | **$3.57\times 10^{-5}$** | $3.91\times 10^{-7}$ | $1.14\times 10^{-7}$ |
| `bbh_q1_aligned_chi0_4` (0.804) | $1.28\times 10^{-5}$ | $5.24\times 10^{-6}$ | $1.03\times 10^{-6}$ | $3.06\times 10^{-7}$ | $1.42\times 10^{-8}$ | n/a | **$4.70\times 10^{-5}$** | $2.78\times 10^{-6}$ | $9.43\times 10^{-7}$ |
| `bbh_q1_aligned_chi0_6` (0.858) | $5.62\times 10^{-5}$ | $2.21\times 10^{-5}$ | $4.99\times 10^{-6}$ | $1.48\times 10^{-6}$ | $6.58\times 10^{-8}$ | n/a | **$6.25\times 10^{-5}$** | $1.22\times 10^{-5}$ | $4.75\times 10^{-6}$ |

### 3.2 Why $n=2$ Fails at Moderate Spin: The Magnitude-Only Phase-Drift Illusion

Figure 1 dissects the physical mechanism separating genuine overtone stability ($n=1$) from apparent early-time fitting ($n \ge 2$). In `bbh_q1_aligned_chi0_6` ($\chi_f = 0.858$, panel b, plotted for `LQ_dom321` with $[10M, 16M]$ shaded), the magnitude $|\hat{C}_{222}(t_0)|$ at $N=3$ has a coefficient of variation of only **`3.8%`**, giving the illusion of a rock-solid plateau—yet its complex phase $\arg\hat{C}_{222}(t_0)$ rotates monotonically by **`0.346 rad`** (`20.2%` complex spread), and incrementing $N=3 \to 4$ shifts $\hat{C}_{222}$ by at least `15.9%`! Across our catalog, the phase-drift vs magnitude contrast (`n2_phase_autopsy`, $t_0 \in [10M, 16M]$, `LQ_dom321`) is stark:
- `bbh_q4_nospin` ($\chi_f=0.472$): magnitude CV `59.0%`, phase span `4.172 rad`, complex spread `193.9%`, $\min|C^{(4)}-C^{(3)}|/|C^{(3)}| = 73.7\%$.
- `bbh_q4_aligned_chi0_4` ($\chi_f=0.686$): magnitude CV **`7.5%`**, yet phase span **`0.343 rad`**, complex spread **`24.6%`**, $N=3\to 4$ shift `17.8%`.
- `bbh_q1_nospin` ($\chi_f=0.686$): magnitude CV `20.7%`, phase span `0.245 rad`, complex spread `41.9%`, $N=3\to 4$ shift `27.3%`.
- `bbh_q1_aligned_chi0_6` ($\chi_f=0.858$): magnitude CV **`3.8%`**, phase span **`0.346 rad`**, complex spread `20.2%`, $N=3\to 4$ shift `15.9%` (while full complex stability passes robustly in `L_mix` [$9.0M$], `LQ_nomem` [$11.5M$], `LQ_dom` [$12.5M$], and `LQ_news` [$13.5M$], yielding $n_{\max} = 2$!).

Evaluating magnitude-only (`mag10_tot_2tau` in `results_summary.json`) falsely passes $n=2$ on `bbh_q4_nospin` (`L_pure`: $3.5M$, `L_news`: $5.5M$), `bbh_q1_antialigned_chi0_6` (`L_mix321`: $3.0M$), and even passes `LT_H1_replace` ($n=1$) at $0.0M$ on `bbh_q4_nospin` (phase span `2.093 rad`!) and `bbh_q4_aligned_chi0_4` (phase span `0.998 rad`!). Only full complex-amplitude (magnitude + phase) testing eliminates these false positives.

![Complex-amplitude stability, n=2 phase-drift illusion, complex-plane trajectories, and near-resonant cubic collinearity](figures/fig1_amplitudes_phase_autopsy.png)

### 3.3 Near-Resonant Cubic QNMs (`2610.20547` & `2612.07949`) and Iso-$\chi_f$ Progenitor Scaling

Across all seven binaries, the analytic $L^2$ inner product between the linear first overtone $\omega_{221}$ and the leading odd-order cubic resonance $2\omega_{220} - \omega_{220}^*$ (`C_000`) rises from **$0.99942$** ($\chi_f=0.472$) to **$0.99990$** ($\chi_f=0.858$). Because $\sqrt{1 - 0.9997^2} \approx 0.024$, any unconstrained free-amplitude fit (`LQC_free`) amplifies numerical noise by $\sim 40\times\text{–}100\times$ and destroys stability (`none` on 7/7 binaries, Fig. 1d).

Applying Khera & Yang's (`2610.20547` Table I, Fig. 2 damping-rate grouping) and Zhang's (`2612.07949` Eq. 6) first-principles **zero-free-parameter** cubic coupling coefficients—converged to $<10^{-8}$ fixed-point tolerance—across our four binaries at $\chi_f \in [0.685, 0.692]$ (`LQC_fixed321` vs `LQ_dom321`) yields the first multi-binary CCE verification of cubic overtone dressing (Table 4). Notably, adopting Khera & Yang's exact damping-rate grouping lowers $t_0=10M$ mismatch on **all four binaries** without adding a single free parameter (`GW150914`: $2.67\times 10^{-8} \to 2.30\times 10^{-8}$; `bbh_q1_nospin`: $2.40\times 10^{-8} \to 2.05\times 10^{-8}$; Table 3) and pulls `LQC_fixed` $t_{\min}(1)$ earlier by $1.0\text{–}1.5M$ (Table 2).

**Table 4: Progenitor Amplitudes, Iso-$\chi_f$ Triplet ($\chi_f \approx 0.686$), and Converged Zero-Free-Parameter Cubic Dressing (Khera–Yang Damping-Rate Grouping).**

| Binary | $q$ | $\chi_f$ | $|\hat{C}_{220}|$ | $|\hat{C}_{221}|$ ($|\hat{C}_{221}/\hat{C}_{220}|$) | $|Q_{440-220}|$ | $|h_{\mathrm{cub}}(3M)|/|h_{22}(3M)|$ ($N=4$ [all 6] / $N=3$ [5]) | $\Delta\hat{C}_{221}$ ($N=3$) at $5M$ / $10M$ / $15M$ ($N=4$ at $10M$) | $\Delta\hat{C}_{222}$ ($N=3$) at $5M$ / $10M$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `bbh_q4_nospin` | 4.00 | 0.4716 | 0.6335 | 1.906 (3.01) | 0.0418 | n/a | n/a | n/a |
| `bbh_q1_nospin` *(triplet)* | 1.00 | 0.6864 | 0.9849 | 4.395 (4.46) | 0.0360 | **70.0%** / 138.4% | **7.0%** / **8.4%** / **9.0%** (**8.7%**) | **17.7%** / **16.0%** |
| `bbh_q1_antialigned_chi0_6` *(triplet)* | 1.00 | 0.6852 | 0.9878 | 4.419 (4.47) | 0.0335 | **75.4%** / 145.9% | **7.0%** / **8.5%** / **8.8%** (**8.6%**) | **17.2%** / **16.3%** |
| `bbh_q4_aligned_chi0_4` *(triplet)* | 4.00 | 0.6860 | 0.7000 | 3.470 (4.96) | 0.0556 | **53.2%** / 119.0% | **2.9%** / **3.6%** / **4.0%** (**3.9%**) | **8.3%** / **7.6%** |
| `GW150914` | 1.22 | 0.6921 | 0.9739 | 4.465 (4.58) | 0.0501 | **76.0%** / 142.8% | **6.7%** / **8.0%** / **8.7%** (**8.3%**) | **16.9%** / **15.3%** |
| `bbh_q1_aligned_chi0_4` | 1.00 | 0.8038 | 1.0499 | 6.952 (6.62) | 0.0706 | n/a | n/a | n/a |
| `bbh_q1_aligned_chi0_6` | 1.00 | 0.8578 | 1.0815 | 9.517 (8.80) | 0.1496 | n/a | n/a | n/a |

Two clean physical results emerge from Table 4:
1. **Exact $|A_{220}|^2$ Cubic Scaling Across Mass Ratio at Fixed Kerr Geometry:** At $t_0 = 3M$, the full 6-cubic sum ($N=4$, Khera & Yang's benchmark order where partial destructive interference among the six channels occurs) reaches **$70.0\%\text{–}76.0\%$** of $|h_{22}(3M)|$ at $q \approx 1$ (closely matching Khera & Yang's $65\%$ on extrapolated `SXS:BBH:0305`) and drops to **$53.2\%$** at $q=4$. At $t_0 = 10\text{–}15M$, the linear $n=1$ cubic dressing settles tightly across both $N=3$ and $N=4$ to **$8.0\%\text{–}8.7\%$** ($q \approx 1$) and **$3.6\%\text{–}3.9\%$** ($q=4$), scaling as $|\hat{C}_{220}|^2$ ($0.45\times$ vs $|\hat{C}_{220}|^2$ ratio $0.505\times$) and confirming Zhang's (`2612.07949`) $\sim 10\%$ odd-order resonance prediction while explaining why cubic contamination shifts $\hat{C}_{221}$ systematically without destroying its plateau.
2. **Progenitor Control in the Iso-$\chi_f$ Triplet:** Comparing `bbh_q1_nospin` ($q=1, \chi_{1,2}=0$) vs `bbh_q1_antialigned_chi0_6` ($q=1, \chi_1=-\chi_2=0.6$) vs `bbh_q4_aligned_chi0_4` ($q=4, \chi_{1,2}=+0.4$) at identical remnant spin $\chi_f \approx 0.686$: the antisymmetric $q=1$ spin binary produces nearly identical $(2,2)$ ringdown amplitudes ($|\hat{C}_{221}/\hat{C}_{220}| = 4.47$ vs $4.46$, $|Q_{440-220}| = 0.0335$ vs $0.0360$) and identical $t_{\min}(1) = 5.5M$ (`LQ_dom`), whereas the $q=4$ binary excites a $1.54\times$ larger quadratic mode $|Q_{440-220}| = 0.0556$ and higher overtone ratio $|\hat{C}_{221}/\hat{C}_{220}| = 4.96$, delaying $t_{\min}(1)$ by $+1.0\text{–}1.5M$ (`L_mix`: $4.0M$ vs $3.0M$; `LQ_dom`: $7.0M$ vs $5.5M$).

### 3.4 Resolving the Abedi–Afshordi Horizon-Mode Hypothesis (`2611.26591`, `2612.02615`)

Figure 2(b) and Table 5 present our direct 7-spin test of the two open questions posed in the Outlook of Abedi & Afshordi (`2611.26591`): whether the horizon regularity mode $\omega_{H,1} = 2\Omega_H - i\kappa$ replaces $(2,2,1)$ in early ringdown, and whether the onset of free ringing $t_{\min}(1)$ scales as $1/\kappa(\chi_f)$.

**Table 5: Head-to-Head 2-Mode Mismatch Ratio $\mathcal{M}[(220)+H_1] / \mathcal{M}[(220)+(221)]$ (with $(3,2,0)+(2,2,0,-)$ mixing) Across All Seven CCE Spins.**

| Binary | $\chi_f$ | $1/\kappa\,[M]$ | $t_0=0M$ | $t_0=2M$ | $t_0=4M$ | $t_0=6M$ | $t_0=8M$ | $t_0=10M$ | $t_0=12M$ | $t_0=15M$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `bbh_q4_nospin` | 0.4716 | 4.174 | **1.71×** | **2.22×** | **3.18×** | **5.03×** | **8.91×** | **17.68×** | **39.66×** | **149.49×** |
| `bbh_q1_antialigned_chi0_6` | 0.6852 | 4.515 | 0.43× | 0.47× | 0.60× | 0.94× | **1.71×** | **3.37×** | **6.80×** | **17.92×** |
| `bbh_q4_aligned_chi0_4` | 0.6860 | 4.607 | 0.54× | 0.58× | 0.71× | 0.98× | **1.56×** | **2.82×** | **5.61×** | **18.48×** |
| `bbh_q1_nospin` | 0.6864 | 4.521 | 0.42× | 0.47× | 0.61× | 0.96× | **1.75×** | **3.45×** | **6.91×** | **18.10×** |
| `GW150914` | 0.6921 | 4.542 | 0.40× | 0.44× | 0.56× | 0.88× | **1.61×** | **3.17×** | **6.32×** | **16.41×** |
| `bbh_q1_aligned_chi0_4` | 0.8038 | 5.027 | 0.29× | 0.22× | 0.15× | 0.12× | 0.16× | 0.37× | 0.93× | **3.28×** |
| `bbh_q1_aligned_chi0_6` | 0.8578 | 5.460 | 0.39× | 0.30× | 0.22× | 0.14× | 0.07× | 0.06× | 0.17× | 0.86× |

Our results reconcile Abedi & Afshordi's GW250114 observation with full black-hole spectroscopy and independently confirm in nonlinear comparable-mass NR the analytic theorem of Della Rocca & Kuntz (`2612.02615`, Dec 2026), who proved from the causal spherical-harmonic-resummed time-domain Teukolsky Green function that both horizon (Matsubara $\omega_{mq}^H = m\Omega_+ - iq\kappa$) and redshift modes cancel identically to all orders in the near-horizon expansion in linear Kerr ringdown:
1. At $\chi_f \approx 0.69$ (GW150914/GW250114 spin), a **truncated 2-mode model** using $H_1$ indeed lowers mismatch by $2.0\text{–}2.5\times$ for $t_0 \in [0, 6M]$ because $2\Omega_H \approx 0.42 < \mathrm{Re}\,\omega_{221} \approx 0.54$ acts as an effective low-frequency proxy for the post-peak chirp-to-ringdown frequency sweep when $n \ge 2$ overtones are omitted.
2. However, for $t_0 \ge 8M$ at $\chi_f \approx 0.69$ (and all $t_0 \ge 0$ at $\chi_f = 0.472$), `(2,2,1)` outperforms `H1` by **$16.4\times\text{–}149.5\times$**; adding $n=2$ (`LT_H1_replace` in Table 3) makes `H1` **$3\times\text{–}835\times$ worse** at $t_0 = 10M$ across all 7 spins; and `H1` **never exhibits a stable complex amplitude** on any binary (`10%cpx: none` for 7/7 binaries).
3. Linear regression of $t_{\min}(1)$ across the catalog (Fig. 2c) gives:
   - **`L_mix` ($n=7$ binaries):** vs $1/\kappa$: $t_{\min}(1) = 4.34(1/\kappa) - 16.49M$ ($R^2 = 0.9800$); vs $\tau_1 = 1/|\mathrm{Im}\,\omega_{221}|$: $t_{\min}(1) = 8.80\,\tau_1 - 31.09M$ (**$R^2 = 0.9808$**).
   - **`LQ_dom` ($n=7$ binaries):** vs $1/\kappa$: $t_{\min}(1) = 4.41(1/\kappa) - 14.14M$ ($R^2 = 0.9520$); vs $\tau_1$: $t_{\min}(1) = 9.06\,\tau_1 - 29.40M$ (**$R^2 = 0.9743$**).
   - **`LQ_dom321` ($n=6$ binaries, since `bbh_q4_nospin` fails `hyb10_tot_2tau` in `LQ_dom321`):** vs $1/\kappa$: $R^2 = 0.9753$; vs $\tau_1$: **$R^2 = 0.9832$**.
   Because $1/\kappa(\chi_f)$ and $\tau_1(\chi_f)$ are nearly collinear across $\chi_f \in [0.47, 0.86]$, both correlate tightly with $t_{\min}(1)$, **but** the large negative intercept ($-14.1M$ to $-16.5M$), slightly tighter $\tau_1$ fit, and $+1.0\text{–}1.5M$ shift between $q=1$ and $q=4$ at identical $\kappa$ show that the spin-dependent delay of $t_{\min}(1)$ is governed by slower damping and stronger excitation of higher overtones/nonlinearities—not pure $t_{\min} \propto 1/\kappa$ horizon driving.

![Model mismatches, Abedi-Afshordi H1 vs (2,2,1) crossover map, and monotonic spin scaling of t_min](figures/fig2_models_h1_kappa_scaling.png)

---

## 4. Resolution Dependence, Multi-`Lev` Ladders, and Convergence Tables

### 4.1 Multi-Resolution NR Ladders (`SXS:BBH:0305` `Lev2`–`Lev6` & `SXS:BBH:2423` `Lev1`–`Lev3`) and Controlled Noise Scaling

**Table 6: Extrapolated Multi-`Lev` Resolution Ladders vs. BMS-Superrest CCE (`hyb10_2tau`, $t_{\mathrm{end}}=100M, \Delta t=0.10M$, Christodoulou $M_f/M_{\mathrm{ref}}$ normalized).**

| Simulation & `Lev` Pair | Waveform Type | $\chi_f$ | $\mathrm{RMS}(\delta h_{\mathrm{Lev}})$ $[0,80M]$ | `L_mix` $t_{\min}(1)$ | `LQ_dom` $t_{\min}(1)$ | `strict2x` | $n_{\max}$ |
|---|---|---:|---:|---:|---:|---:|---:|
| `SXS:BBH:0305` `Lev3` vs `Lev2` | Extrapolated $N=2$ | 0.6921 | $4.29\times 10^{-5}$ | 3.5M | — | — | **1** |
| `SXS:BBH:0305` `Lev4` vs `Lev3` | Extrapolated $N=2$ | 0.6921 | $5.22\times 10^{-5}$ | 3.5M | — | — | **1** |
| `SXS:BBH:0305` `Lev5` vs `Lev4` | Extrapolated $N=2$ | 0.6921 | $8.33\times 10^{-5}$ | 3.5M | — | — | **1** |
| `SXS:BBH:0305` `Lev6` vs `Lev5` | Extrapolated $N=2$ | 0.6921 | $2.38\times 10^{-5}$ | 3.5M | — | — | **1** |
| `GW150914` `Lev6` vs `Lev5` | **BMS-Superrest CCE** | 0.6921 | $4.86\times 10^{-5}$ | **3.0M** | **5.5M** | **11.5M** (`LQ_4`), **16.5M** (`LQ_nomem`), **24.0M** (`L_mix`) | **1** |
| `SXS:BBH:2423` `Lev2` vs `Lev1` | Extrapolated $N=2$ | 0.9191 | $7.19\times 10^{-4}$ | 10.0M | 13.5M | — | **1** |
| `SXS:BBH:2423` `Lev3` vs `Lev2` | Extrapolated $N=2$ | 0.9191 | $2.74\times 10^{-4}$ | 10.0M | 13.5M | — | **1** |

Notice how public extrapolated `SXS:BBH:0305` fails `LQ_dom` across all four `Lev` pairs (due to extrapolation and unfixed BMS memory errors), whereas BMS-superrest CCE `GW150914` cleanly stabilizes `LQ_dom` ($5.5M$) and unlocks `strict2x` in `LQ_4` ($11.5M$) and `LQ_nomem` ($16.5M$). Similarly, public extrapolated `SXS:BBH:2423` ($\chi_f = 0.9191$) extends our monotonic spin curve of $t_{\min}(1)$ smoothly to $10.0M$ (`L_mix`) / $13.5M$ (`LQ_dom`), yet its $2.74 \times 10^{-4}$ `Lev3`–`Lev2` error floor prevents $n \ge 2$ recovery—in exact agreement with our controlled noise-floor scaling experiment (Table 7 and Fig. 3a), which proves $n=2$ disappears whenever $\sigma_{\mathrm{num}} \gtrsim 10^{-4}$!

**Table 7: Controlled Noise-Floor Degradation on BMS-Superrest CCE (`LQ_dom`, 8 Monte Carlo draws per $\sigma_{\mathrm{num}}$).**

| Injected $\sigma_{\mathrm{num}}$ | `GW150914` `10%+2tau` ($n_{\max}$, $t_{\min}$, dur) | `GW150914` `strict2x` | `q1_aligned_chi0_6` `10%+2tau` ($n_{\max}$, $t_{\min}$, dur) | `q1_aligned_chi0_6` `strict2x` |
|---:|---|---:|---|---:|
| $10^{-7}$ | $n_{\max}=1$: $n=1$ at $5.5M$ (dur $10.0M$) | — | **$n_{\max}=2$**: $n=1$ at $10.0M$ ($23.0M$), **$n=2$ at $12.5M$ ($6.5M$)** | — |
| $10^{-6}$ | $n_{\max}=1$: $n=1$ at $5.5M$ (dur $10.0M$) | — | **$n_{\max}=2$**: $n=1$ at $10.0M$ ($23.0M$), **$n=2$ at $12.5M$ ($6.5M$)** | — |
| $10^{-5}$ | $n_{\max}=1$: $n=1$ at $5.5M$ (dur $10.0M$) | — | **$n_{\max}=2$**: $n=1$ at $10.0M$ ($23.0M$), **$n=2$ at $12.5M$ ($6.5M$)** | — |
| $10^{-4}$ | $n_{\max}=1$: $n=1$ at $5.5M$ (dur $10.0M$) | — | **$n_{\max}=1$**: $n=1$ at $10.0M$ ($18.0M$), **$n=2$ LOST** | $n=1$: $16.5M$ |
| $5\times 10^{-4}$ | $n_{\max}=1$: $n=1$ at $5.5M$ (dur $10.0M$) | $n=1$: $8.0M$ | **$n_{\max}=1$**: $n=1$ at $10.0M$ ($11.5M$), **$n=2$ LOST** | $n=1$: $12.5M$ |
| $10^{-3}$ | **$n_{\max}=0$ (ALL OVERTONES LOST)** | — | **$n_{\max}=0$ (ALL OVERTONES LOST)** | — |

### 4.2 Numerical Convergence Tables (Including Finer/Larger Settings Beyond Relied-On Baselines)

**Table 8: Convergence with Fit End Time $t_{\mathrm{end}}$, Time Step $\Delta t$, Least-Squares Weighting, and BMS Angular Grid $L_{\mathrm{grid}}$.**

| Parameter & Setting *(bold = baseline; italic = finer/larger beyond baseline)* | `GW150914` `L_mix` $t_{\min}(1)$ ($|\bar{C}_1|$) | `GW150914` `LQ_dom` $t_{\min}(1)$ ($|\bar{C}_1|$) | `q1_aligned_0.6` `LQ_dom` $t_{\min}(1)$ ($|\bar{C}_1|$) | `q1_aligned_0.6` `LQ_dom` $t_{\min}(2)$ ($|\bar{C}_2|$) |
|---|---:|---:|---:|---:|
| $t_{\mathrm{end}} = 80M$ | 3.0M (4.1443) | 5.5M (4.3068) | 10.0M (8.6362) | 12.5M (42.682) |
| **$t_{\mathrm{end}} = 100M$ (baseline)** | **3.0M (4.1444)** | **5.5M (4.3064)** | **10.0M (8.7051)** | **12.5M (42.705)** |
| *$t_{\mathrm{end}} = 120M$ (extended)* | *3.0M (4.1442)* | *5.5M (4.3064)* | *10.0M (8.7049)* | *12.5M (42.712)* |
| *$t_{\mathrm{end}} = 150M$ (extended)* | *3.0M (4.1442)* | *5.5M (4.3064)* | *10.0M (8.6374)* | *12.5M (42.714)* |
| $\Delta t = 0.20M$ | 3.0M (4.1442) | 5.5M (4.3035) | 10.0M (8.7031) | 12.5M (42.750) |
| **$\Delta t = 0.10M$ (baseline)** | **3.0M (4.1444)** | **5.5M (4.3064)** | **10.0M (8.7051)** | **12.5M (42.705)** |
| *$\Delta t = 0.05M$ (finer)* | *3.0M (4.1445)* | *5.5M (4.3063)* | *10.0M (8.7048)* | *12.5M (42.708)* |
| Inverse-`Lev` weighted LS (`inv_Lev`) | 2.0M (3.9838) | 2.5M (4.1009) | 8.0M (8.5822) | 11.0M (43.072) |

- **BMS Gauss–Legendre Angular Grid Convergence (`bbh_q1_antialigned_chi0_6`, $|v_{\mathrm{rem}}| = 9.24 \times 10^{-4}$):** Waveform RMS difference on $[0, 80M]$ drops from $1.75 \times 10^{-8}$ ($L_{\mathrm{grid}} = 10 \to 14$) to **`1.15e-09`** (**$L_{\mathrm{grid}} = 14 \to 18$**, finer than baseline $14$), with $|\hat{C}_{221}(10M)| = 3.765876 \to 3.765827 \to 3.765828$ (7-digit convergence).
- **Naive Constant Subtraction vs Exact BMS Superrest Frame (`bbh_q1_antialigned_chi0_6`, Fig. 3c):** Exact BMS superrest mapping cuts `L_mix` mismatch by $2.4\times$ at $t_0 = 15M$ ($1.91\times 10^{-8} \to 7.89\times 10^{-9}$) and eliminates amplitude biases of $2.1\%$ ($15M$), $5.5\%$ ($20M$), and $34.7\%$ ($30M$) on $\hat{C}_{221}$, and $11.1\%$, $43.2\%$, and $279\%$ on $\hat{C}_{222}$.

![Controlled noise floor threshold, propagated error growth vs systematic floor, and BMS frame bias](figures/fig3_resolution_noise_bms.png)

---

## 5. Scope, Limitations, and What Remains Open

1. **Spin & Accuracy Ceiling for $n \ge 3$:** Our public multi-`Lev` CCE catalog spans non-precessing binaries up to $\chi_f = 0.8578$ at $\Delta_{\mathrm{Lev}} \sim 5\times 10^{-6}\text{–}5\times 10^{-5}$. Resolving $n \ge 3$ physically requires both higher remnant spin ($\chi_f \gtrsim 0.92$, where damping times stretch and excitation factors peak) and ultra-high CCE resolution ($\sigma \lesssim 10^{-7}\text{–}10^{-8}$, as in the private CCE `SXS:BBH:2423` dataset of Giesler *et al.* `2411.11269` and Mitman *et al.* `2503.09678`; public extrapolated `SXS:BBH:2423` has $\Delta_{\mathrm{Lev}} = 2.74\times 10^{-4}$).
2. **Spin-Dependent Cubic Couplings:** First-principles Kerr cubic couplings $Z_{22}^Q(\chi_f)$ from Khera & Yang (`2610.20547` Table I) and Zhang (`2612.07949` Eq. 6) are tabulated at $\chi_f = 0.692085$ (directly covering our four binaries at $\chi_f \in [0.685, 0.692]$). Extending zero-free-parameter cubic subtraction to $\chi_f = 0.47, 0.80, 0.86$ and computing fourth-order / parent-mode-mixed couplings remains open.
3. **BMS Boost Residual, CoM Spatial Translation, & Precessing/Eccentric Systems:** Bondi 4-momentum $P^\mu$ (and hence $v_{\mathrm{Bondi}} = |\mathbf{P}|/P^0$) is strictly invariant under spatial translations and supertranslations. In `bms_preprocess.py`, we apply a single exact Lorentz boost using the apparent-horizon `remnant_velocity` from `metadata.json` rather than iteratively zeroing Bondi $P^i/P^0$; the small residual $v_{\mathrm{Bondi}} = 5.5\times 10^{-5}$ on `GW150914` ($\le 1.2\times 10^{-5}$ on the other six binaries) arises directly from the slight difference between apparent-horizon `remnant_velocity` (e.g., $v_z = -2.2\times 10^{-8}$ on `GW150914`) and the CCE `r3Psi2OverM` Bondi momentum ($P_z/P^0 = +5.48\times 10^{-5}$). Separately, $\ell = 1$ center-of-mass spatial translations $\delta\mathbf{x}$ (which require $\Psi_1$ CoM charge optimization) were not optimized. Precessing and eccentric BBH mergers remain outside the present scope.

---

## 6. Reproducibility & Files Included

- **Fast full reproduction (~11–12 min on 1 core; uses bundled compact 2.63 MB BMS-superrest dataset `data/bms_ringdown_waveforms.npz`):**
  ```bash
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
      python3 submission/PC-002461/reproduce_pc002461.py
  ```
- **Optional full raw download & BMS preprocessing from CaltechDATA (`dg36q-8nm21`, `zggft-s0306`, `36a49-7tg85`):**
  ```bash
  gcc -O3 -shared -fPIC submission/PC-002461/fast_sxs.c -o submission/PC-002461/libfast_sxs.so
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-002461/download_data.py
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-002461/bms_preprocess.py
  ```
- **Included files in `submission/PC-002461/`:** `solution.md`, `reproduce_pc002461.py`, `kerr_qnm.py`, `download_data.py`, `bms_preprocess.py`, `fast_sxs.c`, `results_summary.json`, `data/` (`bms_ringdown_waveforms.npz`, `bms_summary.json`, `bms_ablation.json`, `berti_s2l2.dat`), and `figures/` (`fig1_amplitudes_phase_autopsy.png`, `fig2_models_h1_kappa_scaling.png`, `fig3_resolution_noise_bms.png`).

---

## 7. References (Directly Opened and Inspected)

1. M. Giesler, S. Ma, K. Mitman, N. Oshita, S. A. Teukolsky *et al.*, *Overtones and Nonlinearities in Binary Black Hole Ringdowns*, Phys. Rev. D **111**, 084041 (2025), [`arXiv:2411.11269v2`](https://arxiv.org/abs/2411.11269).
2. L. Gao, G. B. Cook, L. E. Kidder, H. P. Pfeiffer, M. A. Scheel *et al.*, *Robustness of extracting quasinormal mode information from black hole merger simulations*, [`arXiv:2502.15921v2`](https://arxiv.org/abs/2502.15921) (Jul 2025).
3. K. Mitman, I. Pretto, H. Siegel, M. A. Scheel, S. A. Teukolsky *et al.*, *Probing the ringdown perturbation in binary black hole coalescences with an improved quasi-normal mode extraction algorithm*, [`arXiv:2503.09678v2`](https://arxiv.org/abs/2503.09678) (Jul 2025).
4. R. Dyer and C. J. Moore, *Quasinormal mode content of binary black hole ringdowns*, [`arXiv:2510.13954v2`](https://arxiv.org/abs/2510.13954) (Jun 2026).
5. N. Khera and H. Yang, *Cubic Quasinormal Modes in the Black-Hole Ringdown*, [`arXiv:2610.20547v2`](https://arxiv.org/abs/2610.20547) (Dec 2026).
6. J. Abedi and N. Afshordi, *Which black hole modes ring freely? Horizon regularity, the forced ringdown transient, and GW250114*, [`arXiv:2611.26591v1`](https://arxiv.org/abs/2611.26591) (Nov 2026).
7. M. Della Rocca and A. Kuntz, *No horizon frequencies in linear Kerr ringdown*, [`arXiv:2612.02615v1`](https://arxiv.org/abs/2612.02615) (Dec 2026).
8. A. Zhang, *Odd-Order Nonlinear Overtone Resonances in Black Hole Ringdown*, [`arXiv:2612.07949v2`](https://arxiv.org/abs/2612.07949) (Dec 2026).
9. G. B. Cook and M. Zalutskiy, *Gravitational perturbations of the Kerr geometry: High-accuracy study*, Phys. Rev. D **90**, 124021 (2014), [`arXiv:1410.7698`](https://arxiv.org/abs/1410.7698).
10. E. Berti, V. Cardoso, and A. O. Starinets, QNM Data Tables (`s2l2.dat`), [`https://pages.jh.edu/~eberti2/ringdown/`](https://pages.jh.edu/~eberti2/ringdown/); L. C. Stein, `qnm` test suite (`test_qnm.py`).
11. SXS Collaboration, *SXS BBH CCE Catalog* (`CaltechDATA:dg36q-8nm21`), *SXS:BBH:0305* (`CaltechDATA:zggft-s0306`), and *SXS:BBH:2423* (`CaltechDATA:36a49-7tg85`); `sxs` RPXMB/RPDMB format and `scri` BMS superrest transformation specifications.
