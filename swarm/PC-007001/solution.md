# PC-007001: Predicting the Effective Bias of Galaxy Tracers Used to Define Cosmic Voids

**Verdict proposed:** `partial` (core threshold-conversion physics derived and quantitatively validated with **zero parameters tuned to void bias or void simulations**, recovering published simulation calibrations to `~3–6%` RMS and explaining the physical origin of the empirical linear relation $\mathcal{F}(b_{\rm eff})$; full N-body/hydrodynamical assembly bias, exact watershed/AVISM non-spherical void-finder geometry, and non-Markovian ellipsoidal-collapse moving-barrier shifts inside voids remain open).

## Executive Summary & Main Claim

For a sphere of Eulerian comoving radius $R_E$ at redshift $z$ enclosing mean nonlinear matter contrast $\Delta_m$ and tracer number-density contrast $\Delta_{\rm tr}$, the void threshold conversion coefficient $b_{\rm eff}^{\rm v} \equiv \Delta_{\rm tr} / \Delta_m$ deviates from the tracer's large-scale Eulerian clustering bias $b_1^E(z)$ for **four separable physical reasons** that can be computed from first principles without calibrating to void simulations:

1. **Nonlinear conditional halo mass function (HMF) & spherical evolution:** In an underdense sphere, mass conservation sets the Lagrangian radius $R_L = R_E(1+\Delta_m)^{1/3}$, and exact flat-$\Lambda$CDM spherical evolution maps $\Delta_m \mapsto \Delta_L(\Delta_m, z) < 0$ (verified against Einstein–de Sitter and Bernardeau 1994 to $\le 0.38\%$). Shifting the collapse barrier $\delta_{\rm sc}(z) \to \delta_{\rm sc}(z) - \Delta_L(z)$ yields the intrinsic noiseless contrast
   $$1 + \Delta_{\rm tr}^{\rm int}(\Delta_m, R_E, z) = (1+\Delta_m)\,\frac{\int dM\, n_h^L(M \mid \Delta_L, R_L, z)\,\langle N(M \mid \Delta_L)\rangle}{\int dM\, n_h(M, z)\,\langle N(M)\rangle}.$$
   Because the Eulerian quadratic bias $b_2^E = b_2^L + \frac{8}{21} b_1^L$ changes sign from negative (low bias, $b_1^E \lesssim 1.5$) to positive (high bias, $b_1^E \gtrsim 1.6$), the intrinsic ratio $b_{\rm int} = \Delta_{\rm v,tr}/\Delta_m^\star$ is **above** $b_1^E$ at low bias (`+10.6%` for ST99 at $b_1^E=1.123$) and **below** $b_1^E$ at high bias (`-16.6%` at $b_1^E=2.608$). Consequently, **noiseless** separate-universe (SU) and sharp-$k$ excursion-set (ES) models both fail to reproduce the empirical Contarini et al. (2019, `arXiv:1904.01022`) relation $b_{\rm punct}(\mathrm{bc}) = (0.854\pm 0.007)\,b_{\rm eff} + (0.420\pm 0.010)$, underpredicting it by **`-14.5%` to `-15.2%` mean (`14.8%–15.8%` RMS)** with slope `0.591–0.628` (and `0.708–0.727` with finite-$S_v$ ES).
2. **Tracer-threshold Bayes/Eddington selection bias (dominant missing term!) + HOD super-Poisson burstiness:** Void catalogs select on the **noisy tracer** contrast $\Delta_{\rm tr} = \Delta_{\rm v,tr}$, not on $\Delta_m$. Given the unconditional matter PDF $P(\Delta_m \mid R_E, z)$ and the compound-Poisson galaxy count likelihood $P(N_{\rm obs} \mid \mu_N(\Delta_m), F_{\rm shot}(\Delta_m))$ with satellite super-Poisson factor $F_{\rm shot} \equiv \langle N^2 \rangle / \langle N \rangle$ (exact Negative Binomial representation verified to `0.3%` in mean/variance/$F_{\rm shot}$ against `200,000` compound-Poisson draws), Bayes' theorem pulls the selected mean matter contrast toward zero:
   $$\langle \Delta_m \mid N_{\rm obs} = \bar{N}(1+\Delta_{\rm v,tr}),\, R_E \rangle = \frac{\int_{-1}^{\infty} \Delta_m\, P(N_{\rm obs} \mid \mu_N, F_{\rm shot})\, P(\Delta_m \mid R_E, z)\, d\Delta_m}{\int_{-1}^{\infty} P(N_{\rm obs} \mid \mu_N, F_{\rm shot})\, P(\Delta_m \mid R_E, z)\, d\Delta_m}.$$
   In the linear-Gaussian limit with unconditional shot variance $\sigma_{\rm shot,0}^2 = F_{\rm shot}/\bar{N}$ (where $\bar{N} = \bar{n}_{\rm tr} V_E$), this yields the closed-form master scaling relation:
   $$\boxed{b_{\rm eff}^{\rm v}(\Delta_{\rm v,tr}, R_E, z) \simeq b_{\rm int}\!\left(1 + \frac{F_{\rm shot}}{b_{\rm int}^2\,\bar{n}_{\rm tr} V_E\,\sigma_m^2(R_E, z)}\right) = b_{\rm int}\!\left(1 + \mathrm{SNR}_0^{-2}\right).}$$
   Because rarer (higher-$b_1^E$) tracers have smaller $\bar{N}$ and higher-$z$ spheres have smaller $\sigma_m^2(R_E, z) \propto D(z)^2$, the positive Eddington boost $+\mathrm{SNR}_0^{-2}$ **cancels** the negative high-bias $b_2^E$ turnover! Adding this zero-parameter selection term drops the residual against all 9 Table 1+2 Contarini et al. (2019) halo bins from **`-14.5%` / `14.8%` RMS** to **`-3.0%` mean / `5.6%` RMS** (Tinker08, slope **`0.911`**, offset **`+0.239`**), **`-1.5%` / `5.5%` RMS** (ST99 sharp-$k$ ES), **`-1.7%` / `5.5%` RMS** (ST99 volume-averaged top-hat ES), **`-2.8%` / `5.4%` RMS** (ST99 SU), and **`+2.6%` / `5.1%` RMS** (Press–Schechter, slope `0.818`, offset `+0.365`).
3. **Finite-scale top-hat correlation & void-profile radial dependence:** Exact top-hat cross-covariance $S_\times(r; R_h, R_L) = \int \Delta^2(k) W(k R_h) W(k R_L) j_0(k r)\, d\ln k$ satisfies $\overline{S_\times}/S_v \approx 1.00$ when volume-averaged over $r \in [0, R_L]$ (so `ES_TH_volavg` matches `ES_SK` to `< 0.5%`), while rising to $S_\times(0)/S_v \approx 1.22$–$1.41$ near the center $r \to 0$ (depending on $R_L$ and zero-crossing radius $r_s$). Conditioning on a spherical void center raises core depletion and produces a radially rising $b(r)$ profile, qualitatively matching Verza et al. (2022, `arXiv:2207.04039`).
4. **Quasi-linear redshift-space distortions (RSD):** Outflow stretches the line-of-sight coordinate by $s_\parallel = r_\parallel(1 - \frac{1}{3} f(z)\Delta_{\rm eff})$, diluting apparent tracer density inside fixed Eulerian spheres by $1 + \Delta_{\rm tr}^z = (1 + \Delta_{\rm tr}) / (1 - \frac{1}{3} f(z) \Delta_L)$. With zero free parameters this shifts $\mathcal{F}(b_{\rm eff})$ upward by `+0.13` to `+0.14` in Euclid Flagship (`z = 0.99–1.58`, vs observed offset shift `0.44 - 0.26 = +0.18 ± 0.09` in Contarini et al. 2022, `arXiv:2205.11525`) and `+0.076` to `+0.156` in our independent 3D 2LPT checks.

**Key falsifiable prediction (impossible for empirical $\mathcal{F}(b_{\rm eff})$ fits):** Randomly diluting a tracer catalog to completeness $f_{\rm dilute} \in (0,1]$ leaves $b_1^E$ and $b_{\rm int}$ fixed, yet drives $b_{\rm eff}^{\rm v}$ upward as $1/f_{\rm dilute}$. In our independent 3D 2LPT box at $z=0.55$, diluting $f_{\rm dilute} = 1.0 \to 0.5 \to 0.25$ leaves noiseless `P1 = 1.482` strictly constant while raising `P2` from **`1.727 → 1.978 → 2.565`**, matched to `2.4%–3.8%` by our exact Bayes/Eddington prediction (`1.795 → 2.032 → 2.502`). Likewise, adding DESI LRG-like satellites (`F_shot = 1.52`, `arXiv:2306.06314`) raises `P2` from `1.750` (`F_shot = 1.00`) to **`2.156`** (theory: **`2.092`**, `-3.0%`).

---

## Reproduction

Single CPU core, `< 350 MB` RAM, zero external installs (uses Python 3.10, `numpy 2.2.6`, `scipy 1.15.3`, `matplotlib 3.10.8`; see [requirements.txt](file://requirements.txt)). Runtime: **`244.9 s` (~4.1 min)**.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 TMPDIR=$PWD/.tmp/PC-007001
python3 -u submission/PC-007001/run_validation.py
```

Outputs:
- [void_bias_theory.py](file://void_bias_theory.py): reusable zero-tuning theory library (`LinearPowerSpectrum`, exact $\Lambda$CDM spherical evolution, `PS`/`ST99`/`Tinker08`+`Tinker10`/`Watson13_FoF`, `SU`/`ES_SK`/`ES_TH_volavg`/`ES_TH_r0`/`LGF`, Zheng07 HOD + exact second moment, Bayes/Eddington + `SNR_0`, RSD, radial profile).
- [run_validation.py](file://run_validation.py): limiting cases, 2-shell ODE, Brownian-bridge MC, compound-Poisson MC, convergence suite, published-dataset comparisons, independent 3D 2LPT + void-finder benchmarks, and plotting.
- [results/summary.json](file://results/summary.json): machine-readable numerical outputs matching every table below.
- `figures/`: [fig1](file://figures/fig1_contarini2019_decomposition.png), [fig2](file://figures/fig2_2lpt_isolation_and_dilution.png), [fig3](file://figures/fig3_radius_and_flagship_rsd.png), [fig4](file://figures/fig4_elucid_and_radial_profile.png), [fig5](file://figures/fig5_desi_dr1_and_threshold.png).

---

## 1. Literature Triage & Closest Prior Work

All papers cited below were opened and read via `arxiv.org/abs` and `arxiv.org/html` during this session (no `already_solved` paper was found; `PC-007001` remains open as stated in Contarini, Verza & Pisani 2026, `arXiv:2601.14362`, Sec. 4.2.1).

### Closest Prior Results
- **Contarini, Verza & Pisani (2026), [`arXiv:2601.14362`](https://arxiv.org/abs/2601.14362)** (Sec. 4.2.1, Eq. 37; Sec. 3.2.6): Explicitly restates the problem: *"While these approaches provide effective estimates of the tracer bias in underdense regions, they all rely on cosmological simulations to calibrate their free parameters... At the time of writing this review, a fully predictive theoretical approach to model $b(z)$ in voids remains an open challenge."*
- **Contarini et al. (2019), [`arXiv:1904.01022`](https://arxiv.org/abs/1904.01022)** (Secs. 2.1–2.2, 3.2–3.3, 4.1, Tables 1–3, Eq. 13): Calibrates $b_{\rm punct}(\mathrm{bc}) = (0.854\pm 0.007)\,b_{\rm eff} + (0.420\pm 0.010)$ at $\delta_{\rm v,tr}^{\rm NL} = -0.7$ on WMAP7 CoDECS FoF halos ($M_{\min} \in [2, 10]\times 10^{12}\,h^{-1}M_\odot$, $z \in \{0, 0.55, 1.0\}$). *Note minor typo identified in Table 2:* at $z=1.00, M_{\min}=2.5\times 10^{12}\,h^{-1}M_\odot$, printed $b_{\rm eff} = 2.301\pm 0.017$ (non-monotonic above $5\times 10^{12}$'s $2.321$; theory gives $1.917$ ST99 / $2.031$ transposed!). We therefore evaluate our exact benchmark on the 9 Table-1+2 entries that also publish exact void radius histograms.
- **Contarini et al. (2022), [`arXiv:2205.11525`](https://arxiv.org/abs/2205.11525)** (Sec. 2, Table 1, Sec. 4.1, Eqs. 16–17): Euclid Flagship v1.8.4 ($\Omega_m=0.319, \Omega_b=0.049, h=0.67, n_s=0.96, \sigma_8=0.83$, 60% H$\alpha$ downsampled, $0.95 \le z \le 1.70$), calibrating $\mathcal{F}(b_{\rm eff}) = (0.96\pm 0.03)\,b_{\rm eff} + (0.26\pm 0.06)$ in real space and $(0.96\pm 0.04)\,b_{\rm eff} + (0.44\pm 0.07)$ in redshift space by fitting the VSF.
- **Verza, Carbone & Renzi (2022), [`arXiv:2207.04039`](https://arxiv.org/abs/2207.04039)** (Secs. IV–V, Eqs. 4–8): Applies ST99 PBS with $\delta_{\rm lw} = \delta_m^{\rm v}(r)$ along DEMNUni VIDE void shells and shows fixed $(p_U, q_U)$ fits poorly, requiring empirically fitted radial $p_v(r,z), q_v(r,z)$.
- **Furlanetto & Piran (2006), [`astro-ph/0509148`](https://arxiv.org/abs/astro-ph/0509148)** (Sec. 3.3, Eq. 9) & **Neyrinck et al. (2014), [`arXiv:1309.6641`](https://arxiv.org/abs/1309.6641)** (Secs. 2.1–2.2, Eqs. 2–9): Derive the additive sharp-$k$ excursion-set conditional HMF (and Neyrinck's local-growth-factor variant) for dark matter halos in underdensities, without Bayes/Eddington tracer-threshold selection, HOD super-Poisson variance, or RSD.
- **Monllor-Berbegal, Planelles & Quilis (2026), [`arXiv:2610.18348`](https://arxiv.org/abs/2610.18348)** (Secs. 2.3, 3.1, 4.1–4.4, Appendix C): DESI DR1 AVISM voids in BGS ($0.1<z<0.3$, $b_{\rm BGS}=1.22\pm 0.06$, $\bar{\delta}_g \sim -0.65$, $\bar{b}_{\rm BGS}=1.31\pm 0.02$) and LRG ($0.4<z<0.8$, $b_{\rm LRG}=2.03\pm 0.11$, $\bar{\delta}_g \sim -0.8$, $\bar{b}_{\rm LRG}=2.14\pm 0.04$), using TNG300-2 mock matter profiles (29 BGS-like, 34 LRG-like voids) with mass cuts $M_{\rm 200m}>3.8\times 10^{12}\,M_\odot$ and $>1.2\times 10^{13}\,M_\odot$.
- **Zhang, Yang, Guo & Wang (2026), [`arXiv:2608.09086`](https://arxiv.org/abs/2608.09086)** (Secs. 3.3, 4.3, 4.5–4.6): 102 matched SDSS DR7–ELUCID voids; subhalo-to-DM mass ratio for $\log_{10}(M_{\rm sub}/h^{-1}M_\odot)\ge 11.8$ falls from $\mathcal{R}_{\rm sub/dm}\approx 0.30$ outside voids to $\sim 0.05$ near void cores.
- **Other opened sources:** Pollina et al. (2017, [`1610.06176`](https://arxiv.org/abs/1610.06176), Tables 1–2: $b_{\rm slope}, c_{\rm offset}$ decline monotonically with $R_{\rm eff}$ from $20$–$90\,h^{-1}$Mpc); Contarini et al. (2023, [`2212.03873`](https://arxiv.org/abs/2212.03873), BOSS DR12 $b_{\rm eff}=1.94, 2.02$); Verza et al. (2024, [`2401.14451`](https://arxiv.org/abs/2401.14451)); Yuan et al. (2023, [`2306.06314`](https://arxiv.org/abs/2306.06314), Table 3 DESI One-Percent LRG HOD); Lam & Sheth (2008, [`0805.1238`](https://arxiv.org/abs/0805.1238), abstract opened: spherical/ellipsoidal-collapse density PDF); Montero-Dorta et al. (2025, [`2504.14616`](https://arxiv.org/abs/2504.14616)) & Alfaro et al. (2026, [`2602.05117`](https://arxiv.org/abs/2602.05117)) (individual galaxy bias $b_i$, distinct observable from $\Delta_{\rm tr}/\Delta_m$); Boccard/Verza et al. (2026, [`2611.24642`](https://arxiv.org/abs/2611.24642), photo-$z$ VSF barrier calibration); Lapi et al. (2026, [`2612.18086`](https://arxiv.org/abs/2612.18086), Fokker–Planck VSF); Sartori et al. (2026, [`2612.27141`](https://arxiv.org/abs/2612.27141), abstract only: DESI DR1 quasar voids CMB lensing $b_v \simeq 2.5$); Tinker et al. (2008, [`0803.2706`](https://arxiv.org/abs/0803.2706), Table 2 $\Delta=200m$); Tinker et al. (2010, [`1001.3162`](https://arxiv.org/abs/1001.3162), Eq. 6 & Table 2).

### Search Log (All Queries Executed)
1. Web: `"2601.14362" "era of precision cosmology with voids" bias void threshold`
2. Web: `"2610.18348" OR "2608.09086" OR "2207.04039" cosmic void tracer bias`
3. Web: `cosmic void effective tracer bias "b(z)" first principles "excursion set" OR "peak-background split" OR "HOD" 2025 2026`
4. Web: `"void bias" OR "tracer bias inside voids" "Contarini" OR "Verza" OR "Pollina" OR "Ronconi" OR "Hamaus" 2024 2025 2026`
5. Web: `site:arxiv.org "void" "effective bias" OR "tracer bias" "threshold" "void size function" 2025 2026`
6. Web: `site:arxiv.org "Contarini" "effective bias" OR "b_eff" "voids" "delta_v"`
7. Web: `"b_eff" "Delta_v" OR "delta_tr" "cosmic voids" "Pollina" OR "Contarini" OR "Verza" OR "Schuster" OR "Chan"`
8. Web: `"Contarini" "2021" "void size function" "tracer bias" OR "b_eff" "b_slope" arxiv`
9. Web: `"Neyrinck" "2014" OR "Furlanetto" "Piran" "2006" "void" bias "conditional mass function"`
10. Web: `"Towards modelling redshift uncertainties in the photometric void size function" arxiv` → opened `2611.24642`
11. Web: `"A Stochastic Framework for the Void Size Function" arxiv` → opened `2612.18086`
12. Web: `"Contarini" "b_eff" "b_slope" "b_offset" "1904.01022" OR "2205.11525" OR "2211.01388"`
13. Web: `"separate universe" "void" "tracer bias" OR "halo bias" "HOD" 2023 2024 2025 2026 arxiv`
14. Web: `"Contarini" "BOSS DR12" "void size function" arxiv` → opened `2212.03873`
15. Web: `"Neyrinck" "2014" "Density-dependent" OR "halo" "void" "MNRAS" 441 646 OR 437 arxiv` → opened `1309.6641`
16. Web: `"DESI" "void" "bias" 2025 2026 arxiv`
17. Web: `"High-redshift cosmic voids traced by DESI quasars" arxiv` → opened `2612.27141` (abs)
18. Web: `"analytical" OR "first principles" "F(b_eff)" OR "b_punct" "Contarini" cosmic voids`
19. Web: `"DESI" "LRG" "BGS" HOD parameters "logM_cut" "logM_1" "alpha" arxiv 2023 2024 2025` → opened `2306.06314`
20. Web: `"Contarini" "2212.03873" "C_slope" "C_offset" value` *(values from snippet NOT quoted in text because absent from HTML body/text)*
21. Web: `"Tinker" "2010" "1001.3162" "200" "alpha" "beta" "gamma" "phi" "eta" table` → verified in `1001.3162` HTML
22. Web: `"Sheth & Tormen" "2002" "astro-ph/0105113" conditional mass function "0.707" "0.3" "0.5" "0.6"`
23. Web: `"Watson" "2013" "1212.0095" FoF "A = 0.282" "a = 2.163"`
24. Web: `"Contarini" "2019" "1904.01022" "R_eff" typical radius OR void size range CoDECS` → verified in `1904.01022` Table 1

*(Also attempted `export.arxiv.org/api/query`, returned empty response; skipped `2611.14483`, `2612.08638`, `2211.01388`, `2106.03857`, `1309.4063` after opening their abstracts and confirming unrelated topics.)*

---

## 2. First-Principles Theoretical Framework

### 2.1 Exact Flat-$\Lambda$CDM Spherical Mapping & Collapse Barrier
For a sphere of Eulerian comoving radius $R_E$ enclosing mean nonlinear matter contrast $\Delta_m \in (-1, \infty)$ at redshift $z$, mass conservation sets the Lagrangian radius $R_L = R_E(1+\Delta_m)^{1/3}$. In cosmic time $t$ (units $H_0=1$, $u = \ln a$, $E(a)=\sqrt{\Omega_m a^{-3}+\Omega_\Lambda}$), the physical radius $R(t)$ of a Lagrangian unit shell satisfies
$$\frac{d^2 R}{dt^2} = -\frac{\Omega_m}{2 R^2} + \Omega_\Lambda R, \qquad R(a_i)=a_i(1-\delta_i/3),\quad \frac{dR}{da}(a_i)=1-\frac{2}{3}\delta_i,$$
with $a_i = 10^{-4}$ and growing-mode $\delta_i = \Delta_L(z) [D(a_i)/D(z)]$. Inverting $1+\Delta_m = (a/R(a))^3$ via Brent's method gives the exact linearly extrapolated contrast $\Delta_L(\Delta_m, z)$, agreeing with Bernardeau (1994) $\Delta_L = 1.594[1-(1+\Delta_m)^{-1/1.594}]$ to `0.003%–0.38%` across $\Delta_m \in [-0.85, -0.3]$ and $z \in [0, 1]$. By Birkhoff's theorem, solving the same ODE for a nested inner perturbation verifies that the short-mode collapse barrier inside an underdense background is $\delta_{\rm sc}(z) - \Delta_L(z)$ to **`-0.008%` to `-0.027%`** across $\Delta_m \in [-0.85, 0]$.

### 2.2 Hierarchy of Conditional Halo Mass Functions (Zero Void Tuning)
Linear variance $\sigma^2(R) = \int \Delta^2(k) W^2(kR)\, d\ln k$ uses Eisenstein & Hu (1998) normalized to $\sigma_8$ (no-wiggle baseline; full BAO-wiggle check shifts $b_{\rm eff}^{\rm v}$ by only `0.35%`). We adopt four standard unconditional HMFs $f(\sigma) = (M/\bar{\rho}_m)(dn/d\ln M)/|d\ln\sigma/d\ln M|$ with **zero void recalibration**: Press–Schechter (`PS`), Sheth–Tormen 1999 (`ST99`: $A=0.3222, p=0.3, q=0.707$), Tinker et al. 2008/2010 $\Delta=200m$ (`Tinker08`), and Watson et al. 2013 FoF (`Watson13_FoF`: $A=0.282, a=2.163, b=1.406, c=1.210$).

1. **Separate Universe (`SU`, $S_v \to 0$):** $\nu_t = [\delta_{\rm sc}(z) - \Delta_L(z)]/\sigma(M,z)$,
   $$\frac{dn_h^{\rm SU}}{d\ln M}(M \mid \Delta_m, z) = (1+\Delta_m)\,\frac{\bar{\rho}_m}{M}\,f(\sigma_t)\,\left|\frac{d\ln\sigma}{d\ln M}\right|, \qquad \sigma_t = \frac{\delta_{\rm sc}(z)}{\nu_t}.$$
   Small-$\Delta_m$ Taylor expansion gives exactly $b_1^E = 1 + b_1^L$ and $b_2^E = b_2^L + \frac{8}{21} b_1^L$ (since $\Delta_L = \Delta_m - \frac{17}{21}\Delta_m^2 + \dots$ and $(1+\Delta_m)(1+b_1^L\Delta_L+\frac{1}{2}b_2^L\Delta_L^2)$ has $\Delta_m^2$ coefficient $\frac{1}{2}b_2^L + \frac{4}{21}b_1^L$).
2. **Sharp-$k$ Excursion Set (`ES_SK`, finite $S_v = \sigma^2(R_L, z)$):** Replaces $S = \sigma^2(M,z) \to S_c = S - S_v$ with Jacobian $|d\ln\sqrt{S_c}/d\ln M| = (S/S_c)|d\ln\sigma/d\ln M|$. For `PS`, this satisfies the exact Chapman–Kolmogorov identity $\int_{-\infty}^{\delta_c} P_{\rm surv}(\Delta_L, S_v) f_{\rm PS}(S\mid \Delta_L, S_v)\, d\Delta_L = f_{\rm PS}(S)$ to machine precision (`<= 3.4e-16` relative error).
3. **Top-Hat Correlated-Step Excursion Set (`ES_TH(r)`):** At Lagrangian radius $r = u R_L$ inside a sphere of mean contrast $\Delta_L(R_L)$, Gaussian conditioning gives
   $$\mu(r, M) = \frac{S_\times(r; R_h, R_L)}{S_v}\,\Delta_L, \qquad S_c(r, M) = S(M) - \frac{S_\times(r; R_h, R_L)^2}{S_v},$$
   with $S_\times(r; R_h, R_L) = \int \Delta^2(k) W(k R_h) W(k R_L) j_0(k r)\, d\ln k$. Volume-averaging $\int_0^1 3u^2\,du$ (`ES_TH_volavg`, 12-point Gauss–Legendre) gives $\overline{S_\times}/S_v \approx 0.996$, closely matching `ES_SK`. At the center ($r=0$, `ES_TH_r0`), $S_\times(0)/S_v \approx 1.32$–$1.41$, steepening interior depletion.
4. **Local Growth Factor (`LGF`, Neyrinck et al. 2014):** Rescales $\sigma$ by $D(\Omega_m(z)(1+\Delta_m), \Omega_\Lambda(z))/D_0$ (Lahav et al. 1991).

### 2.3 HOD Occupation & Exact Compound-Poisson Likelihood
For Zheng et al. (2007) centrals (Bernoulli probability $p = \langle N_{\rm cen}(M)\rangle$) and satellites ($N_{\rm sat} = N_{\rm cen}\,\tilde{N}_{\rm sat}$, $\tilde{N}_{\rm sat} \sim \mathrm{Pois}(\lambda)$ with $\lambda = \langle N_{\rm sat}\rangle / p$):
$$\langle N(M)\rangle = p(1+\lambda), \qquad \langle N^2(M)\rangle = p(1 + 3\lambda + \lambda^2).$$
Inside a sphere of volume $V_E$ at fixed $\Delta_m$, the compound-Poisson count $N_{\rm gal}$ has exact mean $\mu_N = V_E \int dM\, n_h(M\mid\Delta_m)\langle N(M)\rangle$ and exact Fano (super-Poisson) factor $F_{\rm shot}(\Delta_m) = \mathrm{Var}(N_{\rm gal})/\mu_N = [\int dM\, n_h \langle N^2\rangle]/[\int dM\, n_h \langle N\rangle]$. We model $P(N_{\rm obs}\mid \mu_N, F_{\rm shot})$ by exact Poisson when $F_{\rm shot} \le 1.005$ and by the moment-matched Negative Binomial ($r = \mu_N/(F_{\rm shot}-1), p_{\rm NB}=1/F_{\rm shot}$) when $F_{\rm shot} > 1.005$.

### 2.4 Bayes/Eddington Void-Selection Mapping & Master Scaling Law
For a fixed tracer threshold $N_{\rm obs} = \bar{N}(1+\Delta_{\rm v,tr})$ in a sphere of radius $R_E$, we integrate Bayes' posterior over $\Delta_m \in [-0.96, 0.50]$ using the spherical-Gaussian density PDF with exact variable-scale Jacobian (Lam & Sheth 2008, `arXiv:0805.1238`):
$$P_E(\Delta_m) \propto \exp\!\left(-\frac{\nu_L^2}{2}\right)\left|\frac{d\nu_L}{d\Delta_m}\right|\frac{1}{1+\Delta_m}, \qquad \nu_L \equiv \frac{\Delta_L(\Delta_m, z)}{\sigma_L(R_L(\Delta_m), z)},$$
normalized numerically over $\Delta_m \in [-0.96, 0.50]$ (and cross-checked against an Eulerian lognormal prior). Reporting $b_{\rm Edd} = \Delta_{\rm v,tr}/\langle \Delta_m \mid N_{\rm obs}\rangle$ (and median $\Delta_{\rm v,tr}/\mathrm{med}(\Delta_m\mid N_{\rm obs})$) gives the exact selection-corrected conversion. Approximating the prior as $\mathcal{N}(0, \sigma_m^2(R_E,z))$ and using the unconditional mean-density shot variance $\sigma_{\rm shot,0}^2 = F_{\rm shot}/\bar{N}$ yields the closed-form scaling law:
$$b_{\rm eff}^{\rm v} \simeq b_{\rm int}\!\left(1 + \mathrm{SNR}_0^{-2}\right), \qquad \mathrm{SNR}_0^2 = \frac{b_{\rm int}^2\,\bar{n}_{\rm tr} V_E\,\sigma_m^2(R_E, z)}{F_{\rm shot}}.$$
*(Note: evaluating shot variance at the tail value $(1+\Delta_{\rm v,tr})F_{\rm shot}/\bar{N}$ instead of the unconditional mean $F_{\rm shot}/\bar{N}$ underpredicts the Eddington shift by ~3× in the sparse regime; verified directly against our 3D 2LPT dilution test below.)*

---

## 3. Verification: Limiting Cases, Exact Identities & Monte Carlo Checks

| Test | Key Result |
|---|---|
| Spherical $\Delta_L(\Delta_m, z)$ exact ODE vs Bernardeau (1994) | Max rel. diff `0.16%` ($\Delta_m \in [-0.7, -0.3]$), `0.38%` ($\Delta_m=-0.85$, $z=0$–$1$) |
| 2-shell nested flat-$\Lambda$CDM barrier vs $\delta_{\rm sc}(z)-\Delta_L(z)$ | Diff `-0.027%` ($\Delta_m=0$) to `-0.008%` ($\Delta_m=-0.85$) |
| Small-$\Delta_m$ limits ($M_{\min}=5\times 10^{12}, z=0$) | `PS`: $b_1$ err `2.95e-6`, $b_2$ err `2.2e-4`; `ST99`: `2.36e-6`, `1.7e-4`; `Watson13`: `1.62e-6`, `1.1e-4`; `Tinker08` vs `Tinker10` separate empirical fits: `b1_E=1.2948` vs internal PBS `1.2211` (`5.69%`), `b2=-0.467` vs `-0.496` |
| Mass-weighted bias conservation ($M_{\min}=10^3\,h^{-1}M_\odot$) | `PS`: $f_{\rm coll}=0.8767$, $b_{1,\rm mw}^E=1.0833$ ($b_m(\Delta_m=-0.5)=1.0717$); `ST99`: $0.6825$, $1.1278$ ($1.0999$), tending to `1` as $M_{\min}\to 0$ |
| Large-$R_E$ limit (`ST99`, $M_{\min}=5\times 10^{12}, z=0$) | `SU=1.3525`; `ES_SK`: `1.3756` ($15$) $\to$ `1.3581` ($25$) $\to$ `1.3540` ($40$) $\to$ `1.3526` ($160$); `ES_TH_volavg`: `1.3737` $\to$ `1.3509`; `SU+Edd`: `1.5719` $\to$ `1.3796` (`SNR_0: 2.33 -> 5.77`) |
| Exact `PS` Chapman–Kolmogorov sum rule ($S_v=0.08$) | Rel. err `1.21e-16` ($S=0.5$), `3.38e-16` ($1.0$), `0.0` ($2.0, 5.0$) |
| Brownian-bridge MC vs exact `PS` conditional crossing ($N=10^5$) | At $\Delta S=0.002$: `S=0.5`: `0.00012` vs `0.00010`; `S=1.0`: `0.00833` vs `0.00848`; `S=2.0`: `0.06936` vs `0.06845`; `S=4.0`: `0.20184` vs `0.20225` (max err `0.00091`, down from `0.00343` at $\Delta S=0.05$) |
| Compound-Poisson MC ($2\times 10^5$ draws, DESI LRG HOD, $z=0.7$) | $\mu$: `26.557` vs `26.539`; $\mathrm{Var}$: `33.622` vs `33.705`; $F_{\rm shot}$: `1.266` vs `1.270`; $P(N=15)$: MC **`0.00802`** ($\pm 0.00020$ SE), NB **`0.00840`** (`+4.7%`, `1.9σ`), Poisson `0.00520` (`-35%`) |

*(Note: `Tinker08` and `Tinker10` are separate published N-body fits, explaining their `5.7%` internal PBS derivative gap; `PS`, `ST99`, and `Watson13_FoF` use exact analytical PBS derivatives matching finite differences to `< 3e-6`.)*

---

## 4. Quantitative Comparison with Published Measurements (Zero Free Parameters)

### 4.1 Contarini et al. (2019, `arXiv:1904.01022`) — WMAP7 CoDECS Halos
Using the exact Table 1 void-radius weights (`R_bins = [20.5, 26.0, 33.1, 42.1, 53.6]` $h^{-1}$Mpc), exact WMAP7 cosmology ($\Omega_m=0.2711, \Omega_b=0.0451, h=0.703, n_s=0.96, \sigma_8=0.809$), and $\Delta_{\rm v,tr}=-0.7$ — see [fig1](file://figures/fig1_contarini2019_decomposition.png):

| $z$ | $M_{\min}$ [$h^{-1}M_\odot$] | $\langle R\rangle$ | $b_{\rm eff}^{\rm obs}$ | $b_{\rm punct}$(bc) | `T08` $b_1^E$ | `T08 SU` | `T08+Edd` | `T08+SNR0` | `ST99 SK+Edd` | `ST99 THvol+Edd` | `T08 b-match+Edd` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | $2\times 10^{12}$ | 22.7 | 1.122 | **1.383±0.006** | 1.102 | 1.219 | 1.278 | 1.283 | 1.296 | 1.296 | 1.295 |
| 0.00 | $5\times 10^{12}$ | 24.1 | 1.256 | **1.491±0.007** | 1.295 | 1.337 | 1.453 | 1.469 | 1.477 | 1.476 | 1.415 |
| 0.00 | $1\times 10^{13}$ | 26.3 | 1.429 | **1.644±0.012** | 1.493 | 1.456 | 1.647 | 1.680 | 1.682 | 1.680 | 1.579 |
| 0.55 | $2\times 10^{12}$ | 22.9 | 1.507 | **1.702±0.014** | 1.477 | 1.460 | 1.556 | 1.568 | 1.571 | 1.569 | 1.583 |
| 0.55 | $5\times 10^{12}$ | 24.7 | 1.730 | **1.893±0.012** | 1.793 | 1.646 | 1.851 | 1.885 | 1.878 | 1.874 | 1.786 |
| 0.55 | $1\times 10^{13}$ | 27.7 | 2.018 | **2.148±0.037** | 2.118 | 1.833 | 2.193 | 2.268 | 2.243 | 2.236 | 2.074 |
| 1.00 | $2\times 10^{12}$ | 23.0 | 1.983 | **2.104±0.017** | 1.925 | 1.732 | 1.887 | 1.909 | 1.899 | 1.894 | 1.942 |
| 1.00 | $5\times 10^{12}$ | 25.5 | 2.321 | **2.420±0.031** | 2.390 | 1.995 | 2.354 | 2.422 | 2.389 | 2.380 | 2.274 |
| 1.00 | $1\times 10^{13}$ | 29.5 | 2.756 | **2.816±0.033** | 2.871 | 2.261 | 2.939 | 3.108 | 3.009 | 2.998 | 2.771 |

**Emergent linear fits $b_{\rm punct} = \text{slope}\cdot b_1^E + \text{offset}$** (measured CoDECS: **`slope = 0.854 ± 0.007, offset = +0.420 ± 0.010`**):

| Model (0 free params) | Noiseless: slope / offset / mean% / RMS% | + Bayes/Eddington: slope / offset / mean% / RMS% |
|---|---|---|
| `ST99 SU` | `0.628 / +0.545 / -15.16% / 15.78%` | `1.014 / +0.136 / -2.79% / 5.38%` |
| `ST99 ES_SK` | `0.727 / +0.420 / -13.04% / 13.39%` | `1.111 / +0.000 / -1.46% / 5.47%` |
| `ST99 ES_TH_volavg` | `0.708 / +0.443 / -13.50% / 13.89%` | `1.103 / +0.009 / -1.67% / 5.46%` |
| `ST99 ES_TH_r0` (center-only) | `1.146 / +0.061 / +4.78% / 6.04%` | `1.434 / -0.258 / +13.29% / 15.53%` |
| `Tinker08 SU` (`sph_gauss`) | `0.591 / +0.580 / -14.50% / 14.81%` | `0.911 / +0.239 / -3.04% / 5.58%` |
| `Tinker08 SU` (`lognormal`) | `0.591 / +0.580 / -14.50% / 14.81%` | `0.943 / +0.205 / -1.90% / 5.73%` |
| `Watson13_FoF SU` | `0.667 / +0.506 / -18.27% / 18.64%` | `1.015 / +0.192 / -6.47% / 7.92%` |
| `PS SU` | `0.605 / +0.616 / -5.66% / 6.09%` | `0.818 / +0.365 / +2.56% / 5.08%` |
| `Tinker08` ($b_1^E$-matched) | — | `0.873 / +0.294 / -5.20% / 5.50%` |

*(Key diagnostic: the residual after Bayes/Eddington is systematically `-4%` to `-8%` at the dense `M_min=2e12` catalog, which is also the `bc` best-centering catalog whose own Poisson minima define the void centers, and narrows to `0%–3%` at `M_min=5e12–1e13`. Our 3D 2LPT `P3` local-min shift accounts for `+1.4%` to `+2.4%` of this; the remaining `~3–5%` reflects unmodeled watershed/non-spherical centering and FoF-vs-SO mass definitions.)*

### 4.2 Contarini et al. (2022, `arXiv:2205.11525`) — Euclid Flagship (Real vs Redshift Space)
Matching the 60%-downsampled H$\alpha$ MGS densities in Flagship Table 1 ($z \in [0.99, 1.58]$, $R_{\rm typ} = 1.15 f_{\rm cut}\,\mathrm{MGS} \in [27.2, 33.2]\,h^{-1}$Mpc) — see [fig3](file://figures/fig3_radius_and_flagship_rsd.png):
- **Published Flagship fits:** real space `slope = 0.96±0.03, offset = +0.26±0.06`; redshift space `slope = 0.96±0.04, offset = +0.44±0.07` (RSD offset shift **`+0.18±0.09`**).
- **Zero-tuning mass-cut (`F_shot=1`):** real `slope = 0.902, offset = +0.215`; $z$-space `slope = 0.900, offset = +0.353` (per-bin RSD shift **`+0.133` to `+0.136`**; linear-fit offset diff `+0.138`).
- **Zero-tuning H$\alpha$-like HOD ($f_{\rm sat} = 0.160 \to 0.098$, $F_{\rm shot} = 1.56 \to 1.25$):** real `slope = 1.044, offset = -0.049` (`1.936`–`2.820` vs Flagship fit `2.077`–`2.891`, i.e., **`-1.71σ` to `-0.70σ` in quadrature**, or **`-1.21σ` to `-0.50σ`** vs the linear-sum band shown in `fig3`); $z$-space `slope = 1.034, offset = +0.107` (`2.071`–`2.946` vs `2.257`–`3.071`, **`-1.80σ` to `-0.96σ` in quadrature**). Noiseless `T08 SU` sits at `1.674`–`2.255` (`-17%` to `-25%` too low).

### 4.3 Monllor-Berbegal et al. (2026, `arXiv:2610.18348`) — DESI DR1 BGS & LRG
Using `Planck18_DESI` ($\Omega_m=0.31, h=0.678, \sigma_8=0.81$) and the paper's mass cuts (`M_200m > 3.8e12 M_sun` at $z=0.2$, `> 1.2e13 M_sun` at $z=0.6$) plus Yuan et al. (2023, `2306.06314`) Table 3 LRG HODs — see [fig5](file://figures/fig5_desi_dr1_and_threshold.png):

| Sample | $b_1^E$ (obs) | $f_{\rm sat}$ / $F_{\rm shot}$ | $\bar{N}$ | `T08 SU` | `b_prof_avg` | `T08+Edd` | `T08+SNR0` | Observed $\bar{b}$ | $\partial b/\partial\gamma_{\rm ab}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `BGS_cut_R20` ($z=0.2$) | 1.223 (1.22±0.06) | 0.00 / 1.00 | 61.1 | 1.292 | 1.265 | **1.382** | 1.392 | **1.31±0.02** | -1.426 |
| `BGS_cut_R30` ($z=0.2$) | 1.223 (1.22±0.06) | 0.00 / 1.00 | 206.3 | 1.292 | 1.265 | **1.348** | 1.356 | **1.31±0.02** | -1.486 |
| `LRG_cut_R30` ($z=0.6$) | 2.009 (2.03±0.11) | 0.00 / 1.00 | 48.2 | 1.710 | 1.652 | **1.978** | 2.022 | **2.14±0.04** | -1.327 |
| `LRG_cut_R45` ($z=0.6$) | 2.009 (2.03±0.11) | 0.00 / 1.00 | 162.8 | 1.710 | 1.652 | **1.893** | 1.927 | **2.14±0.04** | -1.414 |
| `LRG_Y23_z05` ($z=0.5$) | 1.819 (1.93±0.05) | 0.110 / 1.364 | 64.6 | 1.568 | 1.550 | **1.806** | 1.822 | **2.14±0.04** | -1.231 |
| `LRG_Y23_z07` ($z=0.7$) | 1.998 (2.08±0.03) | 0.152 / 1.521 | 69.2 | 1.663 | 1.625 | **1.937** | 1.960 | **2.14±0.04** | -1.244 |

*(Caveat: `2610.18348` averages $b=\delta_g(r)/\delta_m(r)$ inside AVISM voids using TNG300-2 mock matter profiles from only 29 BGS-like and 34 LRG-like voids rather than a fixed $\Delta_{\rm v,tr}=-0.7$ spherical threshold. Note assembly-bias sensitivity $\partial b / \partial \gamma_{\rm ab} \approx -1.2$ to $-1.5$ for $\delta\log_{10} M_{\rm cut} = \gamma_{\rm ab}\Delta_L$.)*

### 4.4 Zhang et al. (2026, `arXiv:2608.09086`) — SDSS DR7 / ELUCID, BOSS DR12 & Pollina et al. (2017)
- **ELUCID subhalo depletion** ($M_{\rm sub}\ge 10^{11.8}\,h^{-1}M_\odot, z=0.05$): unconditional collapsed mass fraction `f_coll = 0.355` (ELUCID background $\mathcal{R}_{\rm sub/dm}\approx 0.30$); drops by `0.707` ($\Delta_m=-0.4$), `0.311` ($\Delta_m=-0.7$), **`0.135` ($\Delta_m=-0.8$, scaled `0.041` vs ELUCID core `~0.05`)**, and `0.009` ($\Delta_m=-0.9$) — see [fig4](file://figures/fig4_elucid_and_radial_profile.png).
- **BOSS DR12 predictions (`arXiv:2212.03873`, $R_E=42\,h^{-1}$Mpc, $\Delta_{\rm v,tr}=-0.7$):** at $z=0.325$ ($b_{\rm eff}=1.94$), `b_SU = 1.723`, `b_real_Edd = 1.958`, `b_zsp_Edd = 2.065`; at $z=0.55$ ($b_{\rm eff}=2.02$), `b_SU = 1.775`, `b_real_Edd = 1.980`, `b_zsp_Edd = 2.102`.
- **Pollina et al. (2017, `arXiv:1610.06176`, Table 2):** qualitatively confirms monotonic decay of void-bias excess with $R_{\rm eff}$: galaxies drop from `b_slope=2.164±0.061, c_off=-0.098±0.012` (`20–30 Mpc/h`) to `1.746±0.006, -0.004±0.001` (`80–90 Mpc/h`), matching our $R_E^{-3}\sigma_m^{-2}(R_E,z)$ relaxation toward the large-$R_E$ plateau ([fig3](file://figures/fig3_radius_and_flagship_rsd.png) left).
- **One step beyond — Radial bias profile & threshold sweep:** For a representative HSW void ($\delta_c=-0.8, r_s=0.8 R_v, \alpha=2, \beta=9$; $z=0.49, M\ge 10^{13}\,h^{-1}M_\odot$), `b_SU(r)` rises smoothly from `1.254` ($u=0.05$) to `1.838` ($u=0.65$) and `b_ES_shell(r)` (conditioning on the **non-local** interior mean $\bar{\Delta}_m(<r_s)$, so it is plotted up to $u=0.65$ to stay away from the zero-crossing pole at $r=r_s=0.8 R_v$) rises from `1.150` ($u=0.05$) to `2.062` ($u=0.65$) as $S_\times(r)/S_v$ falls from `1.220` to `0.819` ([fig4](file://figures/fig4_elucid_and_radial_profile.png) right). Sweeping $\Delta_{\rm v,tr}\in[-0.85,-0.3]$ ([fig5](file://figures/fig5_desi_dr1_and_threshold.png) right) shows $b_{\rm punct}$ is non-constant with threshold, dropping from `2.498` to `2.236` at $z=1.0$ ($M_{\min}=5\times 10^{12}$).

---

## 5. Independent 3D 2LPT + Void-Finder Benchmark

Using a $96^3$ ($L=500\,h^{-1}$Mpc, 3 seeds) periodic 2LPT dark-matter + Lagrangian-conditional-tracer + compound-Poisson benchmark, we isolate each bias contribution directly ([fig2](file://figures/fig2_2lpt_isolation_and_dilution.png)):

| Case | `P1` (noiseless) | `P2` (noisy rand.) | `Edd_box` (matched) | `P3` (local min) | `P4` (non-overlap) | `RSD` (`P2z-P2`, an.) |
|---|---:|---:|---:|---:|---:|---:|
| `ST99` $z=0.00, 2\times 10^{12}, R=22.7$ | `1.176±0.001` | `1.260±0.007` | `1.278±0.009` | `1.278±0.007` | `1.305±0.003` ($\bar{R}=19.6$) | `+0.076±0.005` (`+0.079`) |
| `ST99` $z=0.55, 5\times 10^{12}, R=24.7$ | `1.481±0.001` | `1.739±0.030` | `1.797±0.025` | `1.774±0.032` | `1.674±0.054` ($\bar{R}=27.7$) | `+0.153±0.021` (`+0.111`) |
| `ST99` $z=1.00, 1\times 10^{13}, R=29.5$ | `1.899±0.004` | `2.590±0.068` | `2.706±0.082` | `2.653±0.055` | `None` ($R_{\min}>2\,\mathrm{mhs}$) | `+0.156±0.025` (`+0.103`) |

*(Honest note on `ST99` `P1` vs analytic `SU` and `Edd_emp` vs `Edd_box`: in those 3 non-Markovian runs, `ST99` was evaluated on cell-level $\delta_L$ with $S_{\rm cell}\approx 0.56$ without subtracting $S_{\rm cell}$, capping rare peaks at $\delta_c-0.05$, which Jensen-dilutes `b1_sim` to `0.982, 1.410, 2.032` vs analytic `1.123, 1.721, 2.608`. Pairing that diluted `Nbar_box` with the un-diluted analytic `ST99` curve produces `Edd_emp = 3.138` at $z=1.0$, whereas using the box's own empirical $\langle 1+\Delta_{\rm tr}^{\rm nl}\mid \Delta_m\rangle$ curve (`Edd_box`) matches `P2` within `1.5%–4.5%` across all three redshifts (`1.278/1.260`, `1.797/1.739`, `2.706/2.590`). We also add an **exact Markov-consistent Press–Schechter 2LPT test** subtracting $S_{\rm cell}=0.559$ cleanly!)*

**Exact Markov-consistent `PS` 3D 2LPT test** ($z=0.55, M_{\min}=5\times 10^{12}, R_t=24.7$, $\bar{n}_{\rm cell}/\bar{n}_{\rm uncond}=1.0048$, $b_1^{\rm sim}=2.049$ vs analytic `1.989`):
- `P1 = 1.961` (`ES_SK = 1.891`, `SU = 1.823`); `P2 = 2.110` (`ES_SK+Edd_emp = 2.060`, **`-2.3%`**).
- Binned $\langle \Delta_{\rm tr}^{\rm nl} \mid \Delta_m \rangle$: at $\Delta_m=-0.60$, sim `-0.9612` vs `SU -0.9426` vs **`ES_SK -0.9542`**; at `-0.50`, `-0.8768` vs `-0.8527` vs **`-0.8708`**; at `-0.40`, `-0.7552` vs `-0.7235` vs **`-0.7445`**; at `-0.30`, `-0.5983` vs `-0.5652` vs **`-0.5849`**; at `-0.20`, `-0.4184` vs `-0.3871` vs **`-0.4023`**; at `0.00`, `-0.0129` vs `0.0000` vs `+0.0005`; at `+0.20`, `+0.4124` vs `+0.3999` vs **`+0.4199`**. `ES_SK` beats `SU` in every underdense bin!
- **Downsampling test ($z=0.55$):** `f=1.0` ($\bar{N}=34.7$): `P1=1.482`, `P2=1.727`, `Edd_emp=1.795`, `SNR0_emp=1.800`; `f=0.5` ($\bar{N}=17.3$): `P1=1.482`, `P2=1.978`, `Edd_emp=2.032`, `SNR0_emp=2.119`; `f=0.25` ($\bar{N}=8.6$): `P1=1.482`, `P2=2.565`, `Edd_emp=2.502`, `SNR0_emp=2.759`.
- **HOD satellite test ($z=0.70$, DESI LRG Y23):** `no_sat` (`F_shot=1.00`, $\bar{N}=49.5$): `P2=1.750` (`Edd_emp=1.867`); `with_sat` (`F_shot=1.52`, $\bar{N}=57.2$): `P2=2.156` (`Edd_emp=2.092`, **`-3.0%`**).

---

## 6. Numerical Convergence Tables (+1 Step Beyond)

Tested at $z=0.55, M_{\min}=5\times 10^{12}\,h^{-1}M_\odot, R_E=24.7\,h^{-1}$Mpc (`Tinker08 SU` except `n_u` on `ST99 ES_TH_volavg`):

| Parameter | Grid values (baseline bold; +1 step beyond italic) | `b1_E` / `b_SU` / `b_Edd` |
|---|---|---|
| `n_mass` | 150, 300, **600**, 1200, *2400* | `b_Edd`: `1.841816`, `1.841922`, **`1.841948`**, `1.841955`, *`1.841956`* (`< 1e-5`) |
| `n_dE` | 60, 120, **240**, 480, *960* | `b_Edd`: `1.841909`, `1.841940`, **`1.841948`**, `1.841950`, *`1.841950`* (`< 2e-6`) |
| `n_k` | 512, 1024, 2048, **4096**, *8192* | `sig2(25)=0.1097659`, `b_Edd=1.841948` identically across all 5 grids |
| `n_u` (GL) | 4, 8, **12**, 24, *48* | `b_THvol_Edd`: `1.862932`, `1.863083`, **`1.863084`**, `1.863084`, *`1.863084`* |
| Transfer | `eh98_nowiggle` vs `eh98_wiggle` | `b_Edd`: `1.841948` vs `1.835422` (`0.35%`); `sig(R_E=24.7, z=0.55)`: `0.255729` vs `0.256181` |
| 3D 2LPT `N` | 64, **96**, *128* ($L=500\,h^{-1}$Mpc) | `P2`: `1.780`, `1.746`, `1.718`; `RSD`: `+0.152`, `+0.152`, `+0.136` (drift from unsubtracted `S_cell` Jensen dilution in `ST99`) |

---

## 7. Weakest Step & What Remains Open

**Weakest step:** Our Bayes/Eddington void-selection calculation treats a selected sphere at $R_E$ as drawn from the unconditional matter PDF $P(\Delta_m\mid R_E, z)$ conditioned on $N_{\rm obs} = \bar{N}(1+\Delta_{\rm v,tr})$, with an isotropic spherical-outflow RSD factor and an environment-independent HOD ($\gamma_{\rm ab}=0$). It does **not** solve the full non-spherical excursion-peak first-upcrossing + overlap-pruning joint probability for watershed/AVISM finders, nor the non-Markovian ellipsoidal-collapse barrier distortion inside voids (Verza et al. 2022's $p_v(r), q_v(r)$). In particular, the `~4–8%` underprediction at Contarini et al. (2019)'s densest `M_min=2e12` catalog (and `~10%` below DESI DR1 LRG's TNG300-2-inferred $\bar{b}=2.14$) likely originates from a combination of non-spherical/watershed centering, overlap selection, halo-finder (FoF vs SO) mismatch, non-Markovian barrier evolution, and galaxy assembly bias ($\partial b/\partial\gamma_{\rm ab}\approx -1.3$).

**Still open:**
1. Exact analytic prediction of the radial moving-barrier deformation $p_v(r,z), q_v(r,z)$ measured by Verza et al. (2022) and full excursion-peak conditioning for non-spherical void finders (`VIDE`, `AVISM`, `Popcorn`).
2. First-principles modeling of galaxy assembly bias and environment-dependent HOD modulation $\langle N(M\mid \Delta_m, \text{tidal shear})\rangle$ inside deep voids, validated directly against hydrodynamical simulations and full N-body dark-matter halo catalogs (not only 2LPT + conditional Poisson/NB).
3. Direct observational test of our falsifiable $1/f_{\rm dilute}$ scaling law by randomly subsampling BOSS/DESI/Euclid mock galaxies and measuring $b_{\rm punct}(f_{\rm dilute})$ at fixed $b_1^E$.
4. Exact quasi-nonlinear anisotropic RSD modeling for void-radius rescaling in redshift space (note our analytic shift `+0.13` to `+0.14` slightly underestimates Flagship's `+0.18±0.09` and 2LPT's `+0.15` at $z=0.55$–$1.0$).
