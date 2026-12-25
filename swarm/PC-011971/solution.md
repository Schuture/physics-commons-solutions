# Regime of Validity of Black-Hole Ringdown Models vs. Binary Parameters and SNR (PC-011971)

## 1. Executive Summary & Exact Scope

We map the SNR- and binary-parameter-dependent earliest valid ringdown start time $X = (t_0 - t_{\mathrm{peak}})/M_f$ for the dominant $(\ell, m) = (2, 2)$ spherical harmonic across **33 public SXS v3.0 BBH numerical-relativity simulations** retrieved from CaltechDATA (`data.caltech.edu`: **17 nonspinning quasicircular** runs with $q = 1.00$–$15.00$, $\chi_f = 0.686$–$0.189$, including `SXS:BBH:1155`; **11 additional equal-mass aligned-spin** runs, 12 total including `SXS:BBH:1155`, spanning $\chi_{\mathrm{eff}} = -0.969$ to $+0.994$, $\chi_f = 0.369$–$0.950$; **1 GW150914-like benchmark** `SXS:BBH:0305`; **3 eccentric nonspinning contrast** runs with $e_0 = 0.095, 0.292, 0.351$; plus **1 lower-accuracy duplicate** `SXS:BBH:1132` retained as a numerical-error cautionary case; $17+11+1+3+1=33$).

We separate **goodness-of-fit / mismatch**, **parameter bias** (theory-specific remnant $(M_f,\chi_f)$, theory-agnostic $(f_{220},\tau_{220})$, and no-hair $(\delta f_{221},\delta\tau_{221})$), and **genuine physical QNM amplitude recovery** ($|A_{220}|, |A_{221}|, |A_{222}|$ extrapolated to $t_{\mathrm{peak}}$) using exact nonlinear variable-projection MLE + diagonal-preconditioned Fisher matrices, validated against:
- 4-chain exact amplitude-marginalized Bayesian MCMC (cross-checked against unmarginalized 8D MCMC and 20 noisy injections),
- Völkel & Dhani (2025, `arXiv:2507.22122`) linear-signal analysis (LSA),
- Exact Toeplitz-whitened colored aLIGO ZDHP detector noise ($M_f = 65, 200\,M_\odot$),
- Dyer, Moore & Staelens (2026, `arXiv:2612.31193`) calibrated universal Direct Wave (DW) model,
- Multi-resolution SXS `Lev` convergence, $\Delta t$ convergence ($0.4\to 0.05\,M_f$), and $T_{\mathrm{end}}$ convergence ($60\to 140\,M_f$).

**Scope restriction:** Results apply to the **inertial-frame $(\ell,m)=(2,2)$ mode** of the listed SXS v3.0 aligned-spin/nonprecessing quasicircular binaries (plus 3 moderate-eccentricity $e_0\le 0.35$ runs), in **flat white complex time-domain noise** (with colored aLIGO ZDHP spot-checks on 4 runs), for constant-amplitude Kerr QNM sets $N=0$–$4$ with/without $(3,2,0)$ mode mixing and $(2,-2,0)$ retrograde mode, and the 3-parameter DW model. Precessing binaries, extreme eccentricity ($e_0\gtrsim 0.5$ direct plunges / late-time tails), and full higher-harmonic joint fits ($\ell>2$ data) are **not** mapped here.

---

## 2. Prior Literature Checked & Novelty (Triage through Dec 2026)

All listed sources and recent 2025–2026 preprints were fetched and read directly from arXiv HTML/abstracts before starting:
- **Crescimbeni et al. (2025), `arXiv:2511.02915` (PRD 113, 124026):** Computes mismatch-threshold start times $t_{\mathrm{start}}(\eta,\chi_+,\chi_-|\mathcal{M}_{\mathrm{th}})$ for NR-calibrated fixed-amplitude models (London, Cheung, TEOBPM) on aligned-spin SXS waveforms. Links to SNR only via mismatch thresholds ($\mathcal{M}_{\mathrm{th}}=10\%,3.5\%,0.5\%,0.1\%$; Table 1 gives $t_{\mathrm{start}}^{(2,2)} = 9.4\pm 2.6\,M$ at $0.5\%$ and $11.9\pm 2.9\,M$ at $0.1\%$ for Cheung), without free-parameter bias vs. statistical error or anti-overfitting amplitude stability.
- **Völkel & Dhani (2025), `arXiv:2507.22122` (PRD 112, 084076):** Validates LSA bias ratios against Bayesian sampling at SNR 20, 50, 100 in flat time-domain noise on synthetic toy ringdowns (single unmodeled mode with relative amplitude 0.1). No NR parameter-space map or overfitting separation.
- **Kuntz (2026), `arXiv:2611.05472`:** Analytically determines the exact convergence time $t_S \simeq 9.4\,M$ after the $22$ peak for a point particle plunging from ISCO into Schwarzschild, after which a constant-amplitude QNM sum plus tail converges. Comparable-mass, spinning mergers and SNR dependence remain open.
- **Dyer, Moore & Staelens (2026), `arXiv:2612.31193`:** Introduces a 3-parameter universal light-ring Direct Wave (DW) with $(\alpha,\beta,\gamma)=(0.855, 0.65, 0.0088)$ calibrated on 114 NR simulations, pushing ringdown analyses to $\sim 10$–$15\,M$ before peak strain (demonstrated on CCE:0001 and GW250114).
- **Coleman & Finch (2025/2026), `arXiv:2512.08098`:** Examines diminishing returns of high overtones $N$ in a single simulation (`CCE:01`) using least-squares mismatch and Bayesian amplitude correlations.
- **Capuano et al. (2025/2026), `arXiv:2506.21181`:** Mode-truncation bias for synthetic 13-mode QNM LISA injections (no NR merger dynamics).
- Also checked: `2612.25305` (generic-plunge universality), `2612.24785` (nonlinear Green-function decomposition), `2605.16492` (dynamical QNM excitation II), `2509.06411` (resonance benchmarking), `2602.16691` (Kerr-dS deterministic bounds), `2603.19021` (GWTC-4.0 remnant tests), and the posing review `2505.23895` (CQG 2026, `doi:10.1088/1361-6382/ae59e2`).

**What is new here:** (1) An explicit SNR- and parameter-space map $X(q, \chi_{\mathrm{eff}}, \rho_{\mathrm{peak}}; \mathcal{S})$ on 33 real SXS v3.0 simulations spanning $q=1$–$15$ and $\chi_{\mathrm{eff}}=-0.969$ to $+0.994$ using exact nonlinear MLE + Fisher bias (not mismatch-only, not synthetic toys); (2) the exact Pythagorean decomposition splitting total true-QNM discrepancy into visible residual vs. invisible overtone absorption, quantitatively separating genuine physical QNM recovery ($X_{|A_{222}|}$) from remnant-parameter/GoF overfitting ($X_{M_f,\chi_f}, X_{\mathrm{GoF}}$); (3) direct comparison to Kuntz's $t_S\simeq 9.4\,M$ limit and to the Dec 2026 DW model (`2612.31193`), showing `N1_mix+DW` beats `N2_mix` across the full spin range including $\chi_f=0.950$ while retaining an $8\,M_f$ gap between $X_{M_f,\chi_f}$ and $X_{|A_{220}|}$; (4) detection and quantification of the SXS v3.0 $m=2$ DC/memory offset artifact (`1137`, `0329`).

---

## 3. Methods & Exact Conventions

1. **Kerr QNMs & mixing (`kerr_qnm.py`):** Exact Leaver (1985) radial continued fraction ($n_{\mathrm{cf}}=400$, Nollert tail) with spectral spin-weighted spheroidal eigenvalues ($s=-2$, $n_{\mathrm{pad}}=16$). Verified against Schwarzschild Berti–Cardoso–Starinets values to $2.1$–$5.9\times 10^{-11}$, against 40-digit `mpmath` at $a=0.7$ to $1.12\times 10^{-16}$ (`(2,2,0)`) and $2.08\times 10^{-15}$ (`(2,2,2)`), and converged to all 12 printed digits at $(2,2,4), a=0.95$ between $(n_{\mathrm{cf}},n_{\mathrm{pad}})=(400,16)$ and $(800,22)$.
2. **SXS v3.0 data decoding (`rpdmb_reader.py`, `fetch_sxs_data.py`):** Minimal reader for public CaltechDATA `Strain_N2.h5` RPDMB files (open MIT format spec from `sxs-collaboration/sxs`), extracting inertial-frame $(2,2), (3,2), (2,1), (3,3), (4,4)$ on $[t_{\mathrm{peak}}-60\,M_f,\,t_{\mathrm{peak}}+160\,M_f]$. Every simulation satisfies corotating tilt angle $\beta_{\mathrm{rd,max}}\le 3.3\times 10^{-5}\,$rad (most $10^{-8}$–$10^{-6}\,$rad), validating pure-$z$ rotation. Cross-check of spherical–spheroidal mixing $|C_{220}^{\mathrm{in}\,32}/C_{220}^{\mathrm{in}\,22}|$ vs. $|\mu_{32,220}/\mu_{22,220}|$ agrees to $1$–$5\%$ across $\chi_f=0.26$–$0.95$ (`1155`: $0.0667$ vs $0.0691$; `1220`: $0.0408$ vs $0.0413$; `0185`: $0.0212$ vs $0.0207$; `0178`: $0.1278$ vs $0.1338$).
3. **SXS v3.0 DC/memory offset removal:** Late-time tails contain constant $m=2$ offsets (e.g., `SXS:1137`: $|c_0|=6.53\times 10^{-4}$, $24738\sigma$; `SXS:0329`: $5.54\times 10^{-4}$, $18191\sigma$; `SXS:1155`: $1.42\times 10^{-4}$, $5099\sigma$). We jointly fit $c_0 + C_{220}e^{-i\omega_{220}t} + C_{320}e^{-i\omega_{320}t}$ on the late tail and subtract $c_0$ when detected at $>5\sigma$ and $|c_0|<5\times 10^{-3}$. Raw vs. DC-removed shifts `X_GoF@100` by $+0.5\,M_f$ (`1137`: $2.1\to 1.6$), $+0.3\,M_f$ (`0329`: $2.3\to 2.0$), $+0.1\,M_f$ (`1155`: $4.5\to 4.4$), and $0.0\,M_f$ (`0178`), while `X_Kerr@500` shifts by $\le 0.1\,M_f$.
4. **Inner product & SNR scaling:** $M_f=1$, $t=0$ at quadratic-refined $|h_{22}(t)|$ peak, uniform cubic-spline grid $\Delta t = 0.1\,M_f$ on $[t_0, T_{\mathrm{end}}]$ with $T_{\mathrm{end}}=\min(100\,M_f, t_{\max}-0.1)$, composite trapezoidal weights $w_k$, and $\langle a|b\rangle_{t_0} = \sigma^{-2}\operatorname{Re}\int_{t_0}^{T_{\mathrm{end}}} a(t)b^*(t)\,dt$. Fixing peak-to-end optimal SNR $\rho_{\mathrm{peak}} = \|h\|_0/\sigma$ makes the exact bias ratio factorize:
   $$|\Delta\theta_k(t_0)|/\sigma_{\theta_k}(t_0) = \rho_{\mathrm{peak}}\,\beta_k(t_0), \qquad \beta_k(t_0) = \frac{|\Delta\theta_k(t_0)|}{\|h\|_0\sqrt{(\Gamma_1^{-1})_{kk}}},$$
   where $\Delta\theta_k$ is computed from **exact nonlinear variable-projection MLE** (not only LSA) and $\Gamma_1$ is the unit-noise Fisher matrix inverted with diagonal preconditioning. Note the post-$t_0$ SNR is $\rho(t_0) = \rho_{\mathrm{peak}}\|h\|_{t_0}/\|h\|_0$ (for `1155`: $0.944\,\rho_{\mathrm{peak}}$ at $X=1.6\,M_f$, $0.620\,\rho_{\mathrm{peak}}$ at $X=10.2\,M_f$; for `0178`: $0.605\,\rho_{\mathrm{peak}}$ at $X=16.6\,M_f$).
5. **Validity criteria:** $X_k(\rho_{\mathrm{peak}})$ is the earliest $t_0 \in [-2, 35]\,M_f$ (log-linearly interpolated on the $0.5\,M_f$ grid; values of $-2.0$ indicate saturation at the left grid edge) such that $\beta_k(t)\le \epsilon/\rho_{\mathrm{peak}}$ ($\epsilon=1.0$ primary; $\epsilon=0.5$ also tabulated in JSON) for **all** $t \in [t_0, \min(35, \max(30, t_0+8))]\,M_f$:
   - $X_{\mathrm{GoF}}$: $\rho_{\mathrm{res}}(t_0) = \|h-\hat{h}\|_{t_0}/\sigma \le 1$ (equivalently $2\rho(t_0)^2\mathcal{M}(t_0)\approx 1$; we also tabulate the looser $D$-DOF threshold $D=2K+2$ as `mismatch_D_kerr`).
   - $X_{M_f,\chi_f}$: theory-specific Kerr remnant $\max(|\Delta M_f|/\sigma_{M_f},\,|\Delta\chi_f|/\sigma_{\chi_f})\le 1$.
   - $X_{f_{220},\tau_{220}}$: theory-agnostic free $(f_{220},\tau_{220})$ with $n\ge 1$ fixed at Kerr.
   - $X_{\mathrm{NH}}$: no-hair test $(M_f,\chi_f,\delta f_{221},\delta\tau_{221})$ requiring $\max(|\delta f_{221}|/\sigma_{\delta f_{221}},\,|\delta\tau_{221}|/\sigma_{\delta\tau_{221}})\le 1$.
   - $X_{|A_{22n}|}$: fixed-Kerr-frequency amplitude extrapolated to $t=0$, $|A_{22n}^{\mathrm{ref}}(t_0) - A_{22n}^\infty|/\sigma_{|A_{22n}|}(t_0)\le 1$, where $A_{220}^\infty, A_{320}^\infty$ come from the $[25,42]\,M_f$ plateau of $\{(2,2,0),(3,2,0)\}$ and $A_{221}^\infty, A_{222}^\infty$ from minimal-spread plateaus of $\{(2,2,0..n),(3,2,0)\}$ (window uncertainties `C_unc` and `Lev` differences `nr_dA_frac` are reported below).
6. **Exact Pythagorean decomposition:** Letting $h_\infty(t)=\sum_{k\in\mathcal{S}} C_k^\infty e^{-i\omega_k t}$ and $\hat{h}(t_0)$ be the best-fit fixed-Kerr-frequency waveform from $t_0$, the true discrepancy norm satisfies $\rho_{\mathrm{sys},\infty}^2 = \rho_{\mathrm{res,fix}}^2 + \rho_{\mathrm{abs},\infty}^2$ identically (verified to $\max|\sqrt{\rho_{\mathrm{res,fix}}^2+\rho_{\mathrm{abs},\infty}^2}-\rho_{\mathrm{sys},\infty}|/\rho_{\mathrm{peak}} = 7.1\times 10^{-14}$ across all 33 simulations and all 10 mode sets), where $\rho_{\mathrm{res,fix}}=\|h-\hat{h}\|_{t_0}/\sigma$ is the fixed-Kerr residual (free-MLE residual $\rho_{\mathrm{res,MLE}}$ is listed separately for reference) and $\rho_{\mathrm{abs},\infty}=\|\hat{h}-h_\infty\|_{t_0}/\sigma$ is **invisible** absorption into fitted amplitudes.

---

## 4. Key Quantitative Results

### 4.1 Nonspinning Quasicircular Map $X(q, \rho_{\mathrm{peak}})$ for $N=2$ (`SXS` $q = 1.00$–$15.00$)

All 17 clean nonspinning runs satisfy aligned NR resolution mismatch $\mathcal{M}_{\mathrm{NR}}(t_0=0) \in [2.2\times 10^{-9},\,5.2\times 10^{-5}]$.

| SXS ID | $q$ | $\chi_f$ | $\mathcal{M}_{\mathrm{NR}}(0)$ | $|C_{220}|$ | $|C_{221}|$ | $|C_{222}|$ | $G_{50}$ | $K_{50}$ | $A^{(0)}_{50}$ | $A^{(2)}_{50}$ | $G_{100}$ | $K_{100}$ | $\mathrm{Agn}_{100}$ | $A^{(0)}_{100}$ | $A^{(1)}_{100}$ | $A^{(2)}_{100}$ | $K^{\mathrm{mix}}_{100}$ | $\mathrm{NH}^{\mathrm{mix}}_{100}$ | $K_{500}$ | $K^{\mathrm{mix}}_{500}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1155 | 1.00 | 0.686 | 5.6e-8 | 0.983 | 4.236 | 12.53 | 2.2 | 0.1 | -2.0 | 8.8 | 4.4 | 1.6 | 4.7 | -1.3 | 7.0 | 10.2 | 2.4 | 2.7 | 4.3 | 7.4 |
| 0593 | 1.50 | 0.664 | 2.2e-9 | 0.945 | 3.877 | 8.21 | 1.9 | 0.2 | -1.9 | 7.4 | 4.1 | 1.7 | 4.5 | -0.8 | 6.9 | 8.5 | 1.7 | 2.3 | 4.5 | 7.0 |
| 1166 | 2.00 | 0.623 | 2.6e-7 | 0.877 | 3.341 | 6.33 | 1.5 | 0.3 | -1.2 | 6.8 | 3.7 | 1.8 | 4.1 | 0.1 | 6.6 | 7.8 | 0.2 | 1.7 | 4.7 | 6.1 |
| 0259 | 2.50 | 0.581 | 5.2e-5 | 0.802 | 2.689 | 4.87 | 1.2 | 0.4 | -0.6 | 6.2 | 3.4 | 2.1 | 3.7 | 0.9 | 5.3 | 7.2 | -1.8 | 1.1 | 5.4 | 5.0 |
| 1179 | 3.00 | 0.539 | 2.6e-9 | 0.745 | 2.372 | 3.76 | 0.9 | 0.6 | 0.0 | 5.6 | 3.1 | 2.1 | 3.4 | 1.5 | 5.1 | 6.5 | -1.3 | 0.7 | 5.1 | 3.5 |
| 0294 | 3.50 | 0.504 | 3.8e-5 | 0.683 | 2.221 | 4.40 | 0.7 | 0.6 | 0.2 | 6.6 | 2.9 | 2.2 | 3.5 | 1.8 | 5.9 | 7.7 | -1.0 | 0.3 | 5.4 | 2.2 |
| 1220 | 4.00 | 0.472 | 1.1e-6 | 0.635 | 1.925 | 3.02 | 0.7 | 0.7 | 0.5 | 5.5 | 2.8 | 2.3 | 3.1 | 2.0 | 5.1 | 6.5 | -0.7 | 0.1 | 5.2 | 2.4 |
| 0295 | 4.50 | 0.443 | 9.3e-7 | 0.592 | 1.795 | 3.01 | 0.6 | 0.9 | 0.7 | 5.7 | 2.9 | 2.5 | 3.0 | 2.3 | 5.2 | 6.7 | -0.4 | -0.1 | 5.4 | 2.8 |
| 0296 | 5.50 | 0.393 | 9.9e-7 | 0.523 | 1.575 | 2.66 | 0.6 | 1.1 | 1.1 | 5.7 | 2.9 | 2.7 | 2.9 | 2.7 | 5.3 | 6.7 | 0.0 | -0.3 | 5.6 | 3.4 |
| 0297 | 6.50 | 0.354 | 5.1e-8 | 0.459 | 1.332 | 2.13 | 0.5 | 1.1 | 1.3 | 5.4 | 2.7 | 2.8 | 2.7 | 2.9 | 5.3 | 6.4 | 0.1 | -0.1 | 5.7 | 3.8 |
| 0298 | 7.00 | 0.337 | 1.1e-7 | 0.434 | 1.256 | 2.02 | 0.4 | 1.2 | 1.4 | 5.5 | 2.7 | 2.8 | 2.6 | 3.0 | 5.3 | 6.4 | 0.2 | -0.1 | 5.8 | 4.0 |
| 0195 | 7.76 | 0.313 | 2.9e-6 | 0.405 | 1.201 | 1.97 | 0.5 | 1.3 | 1.6 | 5.6 | 2.8 | 3.0 | 2.7 | 3.2 | 5.6 | 6.5 | 0.5 | 0.2 | 6.0 | 4.2 |
| 0300 | 8.50 | 0.294 | 3.1e-8 | 0.376 | 1.102 | 2.00 | 0.5 | 1.3 | 1.6 | 5.9 | 2.8 | 3.0 | 2.6 | 3.3 | 5.5 | 6.9 | 0.5 | 0.2 | 5.9 | 4.4 |
| 0301 | 9.00 | 0.282 | 3.5e-7 | 0.365 | 1.118 | 1.92 | 0.6 | 1.5 | 1.8 | 5.8 | 2.9 | 3.2 | 2.7 | 3.4 | 5.9 | 6.7 | 0.8 | 0.5 | 6.1 | 4.5 |
| 0185 | 9.99 | 0.261 | 4.9e-8 | 0.331 | 0.983 | 1.63 | 0.4 | 1.5 | 1.9 | 5.6 | 2.8 | 3.2 | 2.6 | 3.6 | 5.8 | 6.5 | 0.8 | 0.5 | 6.4 | 4.6 |
| 2480 | 14.00 | 0.200 | 1.9e-8 | 0.252 | 0.777 | 1.39 | 0.6 | 1.7 | 2.2 | 5.9 | 3.0 | 3.4 | 2.8 | 3.8 | 6.2 | 6.8 | 1.2 | 0.9 | 6.5 | 5.0 |
| 2477 | 15.00 | 0.189 | 1.6e-7 | 0.238 | 0.741 | 1.33 | 0.6 | 1.8 | 2.2 | 5.9 | 3.0 | 3.5 | 2.8 | 3.9 | 6.3 | 6.9 | 1.2 | 1.0 | 6.6 | 5.0 |

*(Columns: $G=X_{\mathrm{GoF}}$, $K=X_{M_f,\chi_f}$, $\mathrm{Agn}=X_{f_{220},\tau_{220}}$, $A^{(n)}=X_{|A_{22n}|}$, superscript `mix` adds `(3,2,0)`, subscripts are $\rho_{\mathrm{peak}}$; all times in $M_f$. Cautionary duplicate `SXS:1132` at $q=1$ has $\mathcal{M}_{\mathrm{NR}}(0)=7.8\times 10^{-5}$, causing spurious high-SNR blow-up $K_{500}=17.0\,M_f$ vs. $4.3\,M_f$ for `1155` and is excluded from the primary sequence.)*

**Key findings for nonspinning binaries:**
1. **Large overfitting gap:** At $q=1$, $\rho_{\mathrm{peak}}=100$ (`N2`), remnant parameters appear unbiased at $X_{M_f,\chi_f}=1.6\,M_f$ and goodness-of-fit passes at $X_{\mathrm{GoF}}=4.4\,M_f$, **yet** $|A_{221}|$ fails until $7.0\,M_f$ and $|A_{222}|$ fails until **$10.2\,M_f$** (an **$8.6\,M_f$ gap**!). Even at $\rho_{\mathrm{peak}}=50$, $K_{50}=0.1\,M_f$ vs. $A^{(2)}_{50}=8.8\,M_f$. The classic $\sim 8\,M_f$ benchmark therefore reflects overtone amplitude stability, not remnant-parameter bias.
2. **Comparison to Kuntz (2026) $t_S\simeq 9.4\,M$:** As $q$ rises from $1\to 15$, $K_{100}$ grows weakly ($1.6\to 3.5\,M_f$, and $K_{500}: 4.3\to 6.6\,M_f$), whereas $A^{(2)}_{100}$ falls from $10.2\to 6.5$–$6.9\,M_f$ (and $A^{(2)}_{500}\to 8.7\,M_f$ at $q=15$), remaining below/approaching Kuntz's exact Schwarzschild point-particle threshold $t_S\simeq 9.4\,M$ at $\rho_{\mathrm{peak}}\le 500$.

**Amplitude extraction uncertainty note (no hiding!):** Window-variation uncertainty `C_unc` and hi/lo-`Lev` fractional magnitude difference `nr_dA_frac` are tiny for $(2,2,0)$ ($\le 0.11\%$ except `0178`: $0.52\%$) and small for $(2,2,1)$ ($0.3$–$2.1\%$ across nonspinning/GW150914-like, $8.6\%$ on `0178`). For $(2,2,2)$, `C_unc` is $2.7$–$9.1\%$ (`1220`: $2.7\%$, `0305`: $6.9\%$, `0185`: $8.1\%$, `1155`: $9.0\%$, `2477`: $9.1\%$, `0178`: $13.7\%$, `1137`: $15.8\%$) and `nr_dA` is $0.16$–$3.0\%$ on `0178` ($0.16\%$), `0305` ($0.75\%$), `1220` ($1.2\%$), `0185` ($1.5\%$), `2477` ($3.0\%$), but **$24.1\%$ on `1155`** and **$24.8\%$ on `1137`** (because the automated minimal-spread window picker switched plateau intervals between `Lev`s). Thus $X_{|A_{222}|}$ values on `1155` and `1137` carry systematic $C_{222}^\infty$ uncertainty; the overfitting gap is **independently confirmed** on `1220` ($q=4$, `nr_dA=1.2%`: $K_{100}=2.3$ vs $A^{(2)}_{100}=6.5\,M_f$), `0305` (`0.75%`: $1.6$ vs $10.1\,M_f$), `0185` (`1.5%`: $3.2$ vs $6.5\,M_f$), and `2477` (`3.0%`: $3.5$ vs $6.9\,M_f$).

### 4.2 Equal-Mass Aligned-Spin Map $X(\chi_{\mathrm{eff}}, \rho_{\mathrm{peak}})$ for $N=2$

| SXS ID | $\chi_{\mathrm{eff}}$ | $\chi_f$ | $\mathcal{M}_{\mathrm{NR}}(0)$ | $|C_{220}|$ | $|C_{221}|$ | $|C_{222}|$ | $G_{50}$ | $K_{50}$ | $K^{\mathrm{mix}}_{50}$ | $A^{(2),\mathrm{mix}}_{50}$ | $G_{100}$ | $K_{100}$ | $K^{\mathrm{mix}}_{100}$ | $A^{(0),\mathrm{mix}}_{100}$ | $A^{(1),\mathrm{mix}}_{100}$ | $A^{(2),\mathrm{mix}}_{100}$ | $\mathrm{NH}^{\mathrm{mix}}_{100}$ | $K_{500}$ | $K^{\mathrm{mix}}_{500}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1137 | -0.969 | 0.369 | 3.5e-8 | 0.879 | 2.018 | 2.99 | -0.5 | -1.5 | -2.0 | 4.3 | 1.6 | 0.0 | -2.0 | -2.0 | 2.4 | 5.4 | -0.7 | 3.1 | 3.7 |
| 0329 | -0.800 | 0.427 | 6.9e-10 | 0.893 | 2.246 | 3.68 | -0.2 | -1.2 | -2.0 | 4.8 | 2.0 | 0.3 | -2.0 | -1.1 | 2.9 | 6.0 | -0.2 | 3.4 | 4.2 |
| 2089 | -0.600 | 0.494 | 1.6e-8 | 0.912 | 2.747 | 4.53 | 0.2 | -0.9 | -2.0 | 5.3 | 2.4 | 0.6 | -1.0 | 0.2 | 4.6 | 6.5 | 0.3 | 3.7 | 4.8 |
| 1141 | -0.438 | 0.548 | 4.2e-10 | 0.928 | 2.900 | 5.21 | 0.6 | -0.7 | -2.0 | 5.7 | 2.9 | 0.8 | -0.2 | 1.1 | 4.3 | 6.8 | 0.8 | 3.8 | 5.4 |
| 1155 | +0.000 | 0.686 | 5.6e-8 | 0.983 | 4.236 | 12.53 | 2.2 | 0.1 | -0.6 | 8.3 | 4.4 | 1.6 | 2.4 | 3.5 | 6.0 | 9.7 | 2.7 | 4.3 | 7.4 |
| 1122 | +0.438 | 0.814 | 1.5e-7 | 1.057 | 6.636 | 22.72 | 4.8 | 1.2 | 3.6 | 10.1 | 7.1 | 2.5 | 6.0 | 6.9 | 7.2 | 11.4 | 5.8 | 10.0 | 10.7 |
| 1123 | +0.500 | 0.831 | 5.5e-7 | 1.070 | 7.158 | 25.40 | 5.4 | 1.4 | 4.3 | 10.5 | 7.7 | 3.9 | 6.7 | 7.6 | 7.3 | 11.8 | 6.4 | 11.0 | 11.4 |
| 2102 | +0.600 | 0.858 | 3.7e-8 | 1.086 | 8.056 | 30.33 | 6.4 | 1.9 | 5.6 | 11.1 | 8.7 | 6.4 | 7.9 | 8.7 | 7.3 | 12.5 | 7.6 | 12.3 | 12.5 |
| 1497 | +0.675 | 0.877 | 1.7e-8 | 1.096 | 8.886 | 35.11 | 7.3 | 4.7 | 6.8 | 11.7 | 9.7 | 8.0 | 9.0 | 9.7 | 7.4 | 13.0 | 8.7 | 13.6 | 13.6 |
| 0176 | +0.960 | 0.943 | 9.7e-7 | 1.088 | 12.513 | 59.63 | 12.7 | 12.9 | 13.0 | 14.5 | 15.4 | 15.4 | 15.2 | 15.3 | 17.9 | 15.7 | 14.7 | 20.5 | 20.0 |
| 0172 | +0.979 | 0.947 | 3.7e-7 | 1.078 | 12.578 | 60.28 | 13.3 | 13.5 | 13.6 | 14.7 | 15.9 | 16.0 | 15.8 | 15.8 | 18.6 | 15.8 | 15.2 | 21.2 | 20.6 |
| 0178 | +0.994 | 0.950 | 2.5e-7 | 1.075 | 12.925 | 62.99 | 13.8 | 14.1 | 14.2 | 14.9 | 16.5 | 16.6 | 16.4 | 16.4 | 19.5 | 16.0 | 15.8 | 21.8 | 21.2 |

**Sharp spin dependence:** Because Kerr overtone damping slows as $\chi_f\to 1$ ($\tau_{220}: 11.3\to 18.8\,M_f$; $|C_{222}|$ grows $21\times$ from $2.99\to 62.99$), the valid $N=2$ start time surges from $K_{100}=0.0\,M_f$ ($\chi_{\mathrm{eff}}=-0.969$) to **$16.6\,M_f$** ($\chi_{\mathrm{eff}}=+0.994$; **$21.8\,M_f$ at $\rho_{\mathrm{peak}}=500$**). In fact, on `SXS:0178` even on $[35,80]\,M_f$ a single $(2,2,0)$ fit is still biased by $1.2\%$ ($\mathrm{Re}\,\omega=0.7369$ vs. Kerr $0.7462$), converging only on $[60,100]\,M_f$ ($0.7457$, relative RSS $2.4\times 10^{-5}$).

### 4.3 Eccentricity Contrast ($e_0\le 0.35$) & Benchmark `SXS:0305`

- `SXS:0305` ($q=1.22, \chi_1=+0.33, \chi_2=-0.44, \chi_f=0.692$): `N2@100` $G=4.6, K=1.6, \mathrm{Agn}=4.7, A^{(0)}=-1.5, A^{(1)}=6.8, A^{(2)}=10.1\,M_f$; `N2_mix@100`: $K=2.6, \mathrm{NH}=2.8, A^{(2)}=9.6\,M_f$.
- Eccentric $q=1$ (`1355`, $e_0=0.095$; `1363`, $e_0=0.351$) vs. quasicircular `1155` (all $\chi_f=0.686$): `N2@100` gives $G=4.4, 4.5, 4.2\,M_f$, $K=1.6, 1.6, 1.3\,M_f$, $A^{(2)}=10.2, 10.1, 8.5\,M_f$. Similarly `1370` ($q=2, e_0=0.292$) matches `1166` ($q=2, e_0=4\times 10^{-4}$): $G=3.8$ vs $3.7$, $K=1.9$ vs $1.8$, $A^{(2)}=8.0$ vs $7.8\,M_f$. Moderate eccentricity ($e_0\le 0.35$) barely shifts the $(2,2)$ ringdown validity regime because binaries circularize before merger.

### 4.4 Pythagorean Decomposition: Quantifying Invisible Overfitting (`SXS:1155`, `N2`)

| $t_0\,[M_f]$ | $\rho_{\mathrm{res,fix}}/\rho_{\mathrm{peak}}$ | $\rho_{\mathrm{res,MLE}}/\rho_{\mathrm{peak}}$ | $\rho_{\mathrm{abs},\infty}/\rho_{\mathrm{peak}}$ | $\sqrt{\rho_{\mathrm{res,fix}}^2+\rho_{\mathrm{abs},\infty}^2}/\rho_{\mathrm{peak}}$ | $\rho_{\mathrm{sys},\infty}/\rho_{\mathrm{peak}}$ | $\rho_{\mathrm{abs}}/\rho_{\mathrm{res,fix}}$ | % absorbed | $b_{M_f,\chi_f}(\rho=100)$ | $b_{|A_{222}|}(\rho=100)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.0 | 6.486e-2 | 3.536e-2 | 6.259e+0 | 6.258959 | 6.258959 | **96.5** | 99.9893% | 2.09 | **139.3** |
| 2.0 | 3.548e-2 | 2.104e-2 | 2.423e+0 | 2.423112 | 2.423112 | **68.3** | 99.9786% | 0.82 | **56.3** |
| 4.0 | 1.795e-2 | 1.156e-2 | 9.138e-1 | 0.913951 | 0.913951 | **50.9** | 99.9614% | 0.25 | **22.1** |
| 6.0 | 8.300e-3 | 5.797e-3 | 3.358e-1 | 0.335854 | 0.335854 | **40.5** | 99.9389% | 0.11 | **8.37** |
| 8.0 | 3.439e-3 | 2.615e-3 | 1.204e-1 | 0.120481 | 0.120481 | **35.0** | 99.9185% | 0.06 | **3.06** |
| 12.0 | 5.435e-4 | 4.957e-4 | 1.445e-2 | 0.014458 | 0.014458 | 26.6 | 99.8587% | 0.02 | 0.39 |
| 16.0 | 4.611e-4 | 3.697e-4 | 2.504e-3 | 0.002546 | 0.002546 | 5.4 | 96.7190% | 0.03 | 0.07 |

At $t_0=0$, **99.9893%** of the deviation from asymptotic QNMs is absorbed invisibly into the fitted overtone amplitudes ($\rho_{\mathrm{abs}}/\rho_{\mathrm{res,fix}}=96.5$): the free-MLE mismatch looks benign ($\mathcal{M}=6.25\times 10^{-4}$), yet $|A_{222}|$ is biased by $139\sigma$ at $\rho_{\mathrm{peak}}=100$ (even subject to `1155`'s $24\%$ `Lev` uncertainty on $C_{222}^\infty$, which shifts $t_0=0$ bias by only $\sim 2\sigma$ vs. $139\sigma$).

### 4.5 Mode-Set Ladder ($N=0$–$4$, with/without `(3,2,0)` and `(2,-2,0)`)

| Sim | Mode set | $K_{20}$ | $K_{50}$ | $K_{100}$ | $K_{200}$ | $K_{500}$ | $K_{1000}$ | $G_{100}$ | $D$-mm$_{100}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1155 | `N0` / `N0_mix` | 9.7 / 6.3 | 14.2 / 10.0 | 17.2 / 12.6 | 19.9 / 14.9 | 23.1 / 17.9 | 25.3 / 20.9 | 18.5 / 16.8 | 15.5 / 12.6 |
| 1155 | `N1` / `N1_mix` | 1.9 / -2.0 | 4.7 / 3.9 | 6.4 / 7.2 | 8.0 / 10.0 | 9.8 / 13.0 | 11.9 / 15.1 | 9.6 / 8.4 | 6.3 / 4.5 |
| 1155 | `N2` / `N2_mix` | -2.0 / -2.0 | 0.1 / -0.6 | 1.6 / 2.4 | 2.9 / 4.8 | 4.3 / 7.4 | 6.5 / 9.2 | 4.4 / 3.6 | 0.9 / -0.6 |
| 1155 | `N3` / `N4` | -2.0 / -2.0 | -2.0 / -2.0 | -1.5 / -2.0 | -0.2 / -2.0 | 1.2 / -1.0 | 2.2 / 0.0 | 0.9 / -1.9 | -2.0 / -2.0 |
| 0185 | `N0` / `N0_mix` | 9.7 / 6.7 | 13.6 / 10.6 | 16.3 / 13.3 | 19.0 / 15.8 | 22.6 / 19.0 | 25.6 / 21.4 | 15.8 / 14.3 | 13.0 / 10.3 |
| 0185 | `N2` / `N2_mix` | -1.3 / -2.0 | 1.5 / -1.2 | 3.2 / 0.8 | 4.7 / 2.5 | 6.4 / 4.6 | 7.7 / 6.0 | 2.8 / 2.0 | -1.0 / -2.0 |
| 0178 | `N0` / `N1` | 18.5 / 14.2 | 26.2 / 19.5 | 31.1 / 22.9 | nan / 26.1 | nan / 30.1 | nan / 33.0 | nan / 23.5 | 31.2 / 19.3 |
| 0178 | `N2` / `N3` / `N4` | 10.4 / 6.1 / 2.3 | 14.1 / 9.2 / 5.2 | 16.6 / 11.3 / 7.0 | 18.9 / 13.2 / 8.8 | 21.8 / 15.7 / 11.1 | 24.0 / 17.6 / 12.6 | 16.5 / 11.4 / 7.5 | 12.3 / 7.2 / 3.3 |

Adding the retrograde mode `(2,-2,0)` (`N2_retro`) changes $K$ by $0.0\,M_f$ across `1155`, `0185`, and `0178`. Adding `(3,2,0)` lowers $K$ strongly for `N0` (by $3$–$4.6\,M_f$) and `0185` (`N2`: $3.2\to 0.8\,M_f$), whereas on `1155` (`N2`) it shifts $K_{100}$ slightly later ($1.6\to 2.4\,M_f$) because canceling the $(3,2,0)$ residual removes an accidental cancellation between $(3,2,0)$ and early-time nonlinearities! Note the looser $D$-DOF mismatch rule (`mismatch_D_kerr`) is *non-conservative* relative to $X_{\mathrm{GoF}}$ and $X_{|A_{222}|}$ (e.g., `1155 N2`: `0.9` vs `4.4` and `10.2\,M_f`).

### 4.6 Comparison to Universal Direct Wave Model (`arXiv:2612.31193`)

Using exact Eq. (1)–(7) of Dyer, Moore & Staelens (2026), $(\alpha,\beta,\gamma)=(0.855, 0.65, 0.0088)$, with $\lambda_{\mathrm{LR}}=\sqrt{3}(r_{\mathrm{LR}}^2-2r_{\mathrm{LR}}+\chi_f^2)/[r_{\mathrm{LR}}(2r_{\mathrm{LR}}^2-3r_{\mathrm{LR}}+\chi_f^2)]$ (verified: $\Omega_{\mathrm{LR}}(0)=\lambda_{\mathrm{LR}}(0)=3^{-3/2}=0.19245009$, $\lambda_{\mathrm{LR}}(0.9999)=0.006948$) and $t_{\mathrm{peak}}$ fixed at $0$ (note: fixing $t_{\mathrm{peak}}$ supplies prior timing information absent in a blind search):

| SXS ID | $q$ | $\chi_f$ | `N0_mix+DW@100` $(G, K, A^{(0)})$ | `N1_mix+DW@50` $(G, K, A^{(0)})$ | `N1_mix+DW@100` $(G, K, A^{(0)})$ | `N2_mix@100` $(G, K, A^{(0)})$ |
|---:|---:|---:|---:|---:|---:|---:|
| 1155 | 1.0 | 0.686 | (1.15, -1.33, 7.45) | (-7.27, -7.31, -10.01) | (**-2.70**, **-5.75**, **2.30**) | (3.57, 2.43, 3.49) |
| 0305 | 1.2 | 0.692 | (1.16, -1.17, 7.39) | (-7.04, -7.12, -9.80) | (-2.62, -5.63, 2.30) | (3.65, 2.62, 3.68) |
| 1166 | 2.0 | 0.623 | (0.73, -3.35, 7.33) | (-12.20, -9.27, -13.73) | (-3.85, -7.16, 1.91) | (2.96, 0.15, 1.41) |
| 1179 | 3.0 | 0.539 | (0.54, -5.51, 7.36) | (-13.16, -15.00, -14.55) | (-5.31, -10.33, 1.73) | (2.52, -1.26, -2.00) |
| 1220 | 4.0 | 0.472 | (0.60, -2.67, 6.95) | (-11.26, -13.92, -5.28) | (-6.05, -11.84, 1.20) | (2.27, -0.71, -2.00) |
| 0296 | 5.5 | 0.393 | (0.41, 0.15, 6.78) | (-10.73, -11.24, -4.45) | (-6.72, -6.95, 0.96) | (2.21, 0.00, -1.12) |
| 0185 | 10.0 | 0.261 | (0.64, 2.05, 6.76) | (-10.04, -8.56, -3.64) | (-6.77, -4.16, 0.89) | (2.02, 0.80, 0.51) |
| 2477 | 15.0 | 0.189 | (0.64, 2.58, 6.70) | (-9.93, -7.66, -3.44) | (-6.79, -3.56, 0.81) | (2.18, 1.25, 1.13) |
| 1137 | 1.0 | 0.369 | (3.56, -1.51, -9.96) | (-7.84, -9.42, -12.97) | (-1.94, -6.95, -11.16) | (0.78, -2.00, -2.00) |
| 0178 | 1.0 | 0.950 | (nan, nan, nan) | (6.40, 9.53, 7.97) | (**12.94**, **11.94**, **10.83**) | (15.58, 16.36, 16.38) |

1. **Broad improvement including high spin:** Exact universal `N1_mix+DW` beats QNM-only `N2_mix` on $G_{100}$ and $K_{100}$ across **all 10 tested simulations**, pushing $K_{100}$ earlier by $8.2\,M_f$ on `1155` ($2.43\to -5.75\,M_f$), $5.0\,M_f$ on `0185` ($0.80\to -4.16\,M_f$), and **$4.4\,M_f$ even on near-extremal `0178`** ($16.36\to 11.94\,M_f$; $A^{(0)}_{100}: 16.38\to 10.83\,M_f$), while still retaining a sharp $+17.7\,M_f$ spin penalty from $\chi_f=0.686$ to $0.950$.
2. **Amplitude-consistency gap persists:** On `1155`/`0305` at $\rho_{\mathrm{peak}}=100$, `N1_mix+DW` passes $K$ at $-5.75/-5.63\,M_f$ and GoF at $-2.70/-2.62\,M_f$, while $|A_{220}|$ consistency waits until $+2.30/+2.30\,M_f$ ($8.0\,M_f$ later; for `N0_mix+DW`: $K=-1.33\,M_f$ vs. $A^{(0)}=+7.45\,M_f$, an $8.8\,M_f$ gap).

---

## 5. Validation & Convergence Tables

### 5.1 Bayesian MCMC vs. Exact MLE+Fisher vs. LSA (`validation_mcmc_lsa_colored.json`)

4-chain adaptive Metropolis on the exact amplitude-marginalized complex Gaussian likelihood ($\hat{R}\le 1.0105$, ESS $242$–$2091$):
- `1155 N2 t0=0, rho=50`: $b_M$ MC=$0.73$, MLE=$1.05$, LSA=$1.23$; $\sigma_M^{\mathrm{MC}}/\sigma_M^{\mathrm{F}}=1.17$ (mild early-time non-Gaussianity).
- `1155 N2 t0=4, rho=50`: $b_M$ MC=$0.12$, MLE=$0.13$, LSA=$0.17$; $\sigma_M^{\mathrm{MC}}/\sigma_M^{\mathrm{F}}=1.03$.
- `1155 N2 t0=8, rho=20`: $b_M$ MC=$0.77$, MLE=$0.00$, LSA=$0.00$; $\sigma_M^{\mathrm{MC}}/\sigma_M^{\mathrm{F}}=0.72$ (Occam determinant & prior shift at low SNR).
- `1155 N2 t0=8, rho=100`: MC med=$(0.996, 0.676)$, $\sigma_M^{\mathrm{MC}}/\sigma_M^{\mathrm{F}}=1.03$; independent **unmarginalized 8D MCMC** gives med=$(0.99607, 0.67625)$, $\sigma=(0.03700, 0.04839)$, $\hat{R}=1.0046$.
- `1155 N2 t0=8, rho=300`: $b_M$ MC=$0.08$, MLE=$0.01$, LSA=$0.00$; $\sigma_M^{\mathrm{MC}}/\sigma_M^{\mathrm{F}}=0.98$.
- `1155 N0 t0=10, rho=50`: $b_M$ MC=$2.11$, MLE=$2.38$, LSA=$2.48$; $\sigma_M^{\mathrm{MC}}/\sigma_M^{\mathrm{F}}=1.00$.
- `0305 N2 t0=8, rho=100`: $b_M$ MC=$0.14$, MLE=$0.01$; $\sigma_M^{\mathrm{MC}}/\sigma_M^{\mathrm{F}}=0.98$. `0185 N2 t0=12, rho=100`: $b_M$ MC=$0.04$, MLE=$0.04$; $\sigma_M^{\mathrm{MC}}/\sigma_M^{\mathrm{F}}=1.00$.
- **20 noisy injections (`1155 N2 t0=8 rho=50`):** $\langle b_M\rangle=-0.43\pm 1.12$ ($68\%$ coverage $0.80$), $\langle b_\chi\rangle=-0.38\pm 0.90$ (coverage $0.75$).

### 5.2 Colored aLIGO ZDHP Noise vs. Flat White Time-Domain Noise (`dt=0.5`, checked `dt=0.25` on `1155`)

Using exact submatrix Toeplitz Cholesky whitening ($f\in[20,2048]\,$Hz, $2\,M_f$ grid):
- $M_f=65\,M_\odot$: `1155` $X_{K,100}$ colored=$0.0$ (`dt=0.25`: $2.0$) vs white=$2.0$; `0305` $0.0$ vs $2.0$; `1220` $2.0$ vs $4.0$; `0185` $4.0$ vs $4.0$.
- $M_f=200\,M_\odot$: `1155` $4.0$ (`dt=0.25`: $4.0$) vs $2.0$; `0305` $4.0$ vs $2.0$; `1220` $4.0$ vs $4.0$; `0185` $6.0$ vs $4.0$.
Across all 8 cases, colored aLIGO noise shifts $X_{M_f,\chi_f}$ by $\le 2\,M_f$ relative to flat white noise.

### 5.3 Grid ($\Delta t$), Window ($T_{\mathrm{end}}$), and SXS Resolution (`Lev`) Convergence (`N2`)

| Test | Sim | Level | $G_{100}$ | $K_{100}$ | $\mathrm{Agn}_{100}$ | $A^{(0)}_{100}$ | $A^{(2)}_{100}$ | $A^{(0)}_\infty$ or $\mathcal{M}(8)$ |
|---|---|---|---:|---:|---:|---:|---:|---:|
| $\Delta t$ | 1155 | 0.40 / 0.20 / **0.10** / 0.05 | 4.16 / 4.34 / **4.44** / 4.44 | 1.55 / 1.53 / **1.61** / 1.60 | 4.46 / 4.60 / **4.69** / 4.69 | -1.55 / -1.43 / **-1.33** / -1.34 | 9.90 / 10.00 / **10.15** / 10.15 | $\mathcal{M}(8)=6.929\to 6.914\times 10^{-6}$ |
| $\Delta t$ | 0185 | 0.40 / 0.20 / **0.10** / 0.05 | 2.57 / 2.66 / **2.76** / 2.76 | 3.05 / 2.99 / **3.16** / 3.16 | 2.41 / 2.56 / **2.64** / 2.64 | 3.53 / 3.49 / **3.57** / 3.56 | 6.17 / 6.46 / **6.53** / 6.53 | $\mathcal{M}(8)=8.990\to 8.961\times 10^{-7}$ |
| $\Delta t$ | 0178 | 0.40 / 0.20 / **0.10** / 0.05 | 16.16 / 16.36 / **16.46** / 16.46 | 16.33 / 16.53 / **16.61** / 16.61 | 16.01 / 16.21 / **16.34** / 16.34 | 16.82 / 16.85 / **17.01** / 17.01 | 16.61 / 16.93 / **17.03** / 17.03 | $\mathcal{M}(8)=3.348\to 3.346\times 10^{-3}$ |
| $T_{\mathrm{end}}$ | 1155 | 60 / 80 / **100** / 120 / 140 | 4.39 / 4.44 / **4.44** / 4.44 / 4.44 | 1.62 / 1.61 / **1.61** / 1.61 / 1.61 | 4.72 / 4.69 / **4.69** / 4.69 / 4.69 | -1.32 / -1.33 / **-1.33** / -1.33 / -1.33 | — | $A^{(0)}_\infty=0.983259$ (T$\ge$100) |
| $T_{\mathrm{end}}$ | 0185 | 60 / 80 / **100** / 120 / 140 | 2.73 / 2.76 / **2.76** / 2.76 / 2.76 | 3.18 / 3.16 / **3.16** / 3.16 / 3.16 | 2.67 / 2.64 / **2.64** / 2.64 / 2.64 | 3.53 / 3.57 / **3.57** / 3.57 / 3.57 | — | $A^{(0)}_\infty=0.331120$ (T$\ge$80) |
| `Lev` | 0305 | Lev2 / 3 / 4 / 5 / **6** | 4.56 / 4.56 / 4.55 / 4.56 / **4.56** | 1.60 (all 5 Levs) | — | -1.48/-1.47/-1.47/-1.46/**-1.47** | — | $K_{500}=4.32\text{–}4.33$; $A^{(2)}_\infty=11.98\text{–}12.20$ |
| `Lev` | 0178 | Lev2 / 3 / 4 / **5** | 16.29 / 16.43 / 16.47 / **16.46** | 16.86 / 16.62 / 16.61 / **16.61** | — | 17.31 / 16.97 / 17.00 / **17.01** | — | $A^{(2)}_\infty=74.02\to 62.58\to 62.89\to 62.99$ |
| `Lev` | 2477 | Lev2 / **3** | 3.06 / **3.04** | 3.51 / **3.52** | — | 3.85 / **3.89** | — | $A^{(2)}_\infty=1.293\to 1.332$ ($K_{500}: 6.52\to 6.60$) |

**Peak-time definition sensitivity:** $t_{\mathrm{peak}}^{\mathrm{tot}} - t_{\mathrm{peak}}^{22} = +0.05\,M_f$ (`1155`), $+0.65\,M_f$ (`1220`), $+1.15\,M_f$ (`0185`), $+0.20\,M_f$ (`0178`); news peak shifts by $+6.4$ to $+13.3\,M_f$ (making start times measured from news peak correspondingly earlier).

---

## 6. Files & Reproduction Command

- `kerr_qnm.py` — exact Leaver Kerr QNM & spherical-spheroidal mixing solver (`mpmath`-verified).
- `rpdmb_reader.py` — minimal reader for public SXS v3.0 RPDMB `Strain_N2.h5`.
- `fetch_sxs_data.py` — downloads & extracts compact `.npz` waveforms into `data/` (14 MB total).
- `analyze_ringdown_validity.py` — full 33-simulation map → `results/sxs_validity_map.json`.
- `compare_dw_and_convergence.py` — $\Delta t$, $T_{\mathrm{end}}$, `Lev`, peak, DC, mixing, & DW → `results/convergence_and_dw.json`.
- `validate_mcmc_and_lsa.py` — MCMC, noisy ensemble, LSA, & colored aLIGO ZDHP → `results/validation_mcmc_lsa_colored.json`.
- `make_figures.py` — generates 5 figures in `figures/fig1..fig5_*.png`.

Exact offline reproduction command (uses saved `data/*.npz`, ~30 min total on 1 CPU core, <1 GB RAM):
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
cd submission/PC-011971
python3 kerr_qnm.py && python3 analyze_ringdown_validity.py && python3 compare_dw_and_convergence.py && python3 validate_mcmc_and_lsa.py && python3 make_figures.py
```
