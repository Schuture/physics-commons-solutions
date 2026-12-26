# PC-003182: Can Gaussian Log-Normal Scalar Perturbations Behind the NANOGrav 15-Year Background Also Make PBH Dark Matter?

## Summary Answer

**No compatible parameter region survives at 95% confidence level (CL) under the fiducial QCD-aware Gaussian collapse prescription, and only sub-percent dark-matter fractions ($f_{\rm PBH} \le 8.2 \times 10^{-3}$) survive at 99.7% CL (3$\sigma$)** — with a strong caveat that 64%–100% of the PTA 95% CL region lies at $A > 0.05$, where third-order SIGW corrections and non-Gaussianity (excluded by the Gaussian premise) can become $\mathcal{O}(1)$.

Specifically, scanning the full 3D Gaussian log-normal primordial curvature power spectrum
$$\mathcal{P}_\zeta(k) = \frac{A}{\sqrt{2\pi}\,\Delta} \exp\!\left[-\frac{\ln^2(k/k_*)}{2\Delta^2}\right], \qquad \int_0^\infty \mathcal{P}_\zeta(k)\,d\ln k = A,$$
over $\Delta \in \{0.10, 0.25, 0.50, 0.75, 1.00, 1.50, 2.00\}$, $\log_{10}(k_*/\mathrm{Mpc}^{-1}) \in [5.5, 9.5]$, and $\log_{10} A \in [-2.4, 0.2]$ against the official **NANOGrav 15-year 14-bin Hellings–Downs (HD) free-spectrum posterior** (`hd_30f_fs.core`), using both the **exact radiation-domination (RD)** SIGW kernel and the **Standard-Model QCD-crossover** SIGW kernel (Franciolini, Pritchard & Tada 2026, `arXiv:2609.29078`), coupled to **QCD-aware nonlinear compaction-function critical-collapse PBH mass functions** across 11 systematic prescriptions and extended-mass-function constraints (total DM $f_{\rm PBH}\le 1$, Subaru-HSC, OGLE high-cadence, EROS-2, OGLE-III+IV 20-yr, and LVK perturbed-binary + O1–O4a subsolar bounds):

1. **QCD-crossover SIGW shift vs log-normal width $\Delta$:** Relative to exact RD, the QCD-crossover kernel shifts the inferred 1D marginal medians lower by $\Delta\log_{10} A \in [-0.141, -0.016]$ and $\Delta\log_{10} k_* \in [-0.231, -0.078]$ (peaking around $\Delta = 0.50$, matching the BPL shift in `2609.29078` and shrinking as $\Delta \to 2.00$), with modest goodness-of-fit gain $\Delta\ln\mathcal{L}_{\max} = +0.06$ to $+0.20$ ($\ln\mathcal{B}_{\rm QCD/RD} \in [-0.17, +0.12]$). At narrow width $\Delta = 0.10$ near the exact-RD destructive-interference dip ($d = k/k_* \simeq \sqrt{2/3}$), the QCD kernel fills in the RD dip by $\approx 10\times$ at bin 6 ($11.86\,\mathrm{nHz}$) and suppresses bin 10 ($19.77\,\mathrm{nHz}$) to $0.17\times$.
2. **Competing QCD effects on PTA vs PBH tension:** While the QCD SIGW kernel shifts PTA contours *down and left* toward lower $A$, the QCD softening of $(w, c_s^2, \Phi)$ around $M_H \simeq 2.6$–$4.0\,M_\odot$ ($\min w = 0.2323$, $\min c_s^2 = 0.2109$, $\min \Phi = 0.6509$) simultaneously lowers the $f_{\rm PBH}=1$ and observational ceilings by $\approx 0.07$ dex ($\approx 15\%$ in $A$) around $\log_{10}(k_*/\mathrm{Mpc}^{-1}) \simeq 6.8$. For our fiducial prescription (`TH_NL_QCD`), **net tension with $f_{\rm PBH}\le 1$ alone is $1.47\sigma$–$2.22\sigma$ (3D, dof=3; $1.84\sigma$–$2.44\sigma$ 2D, dof=2), and rises to $2.29\sigma$–$3.07\sigma$ (3D; $2.57\sigma$–$3.39\sigma$ 2D) once microlensing and LVK merger limits are imposed.**
3. **Allowed dark-matter fraction $f_{\rm PBH}^{\max}(\Delta)$:**
   - **Within 95.45% CL (3D, $\Delta\chi^2 \le 8.03$):** **No parameter point survives** (`max f_PBH = 0`) for any tested $\Delta \in [0.10, 2.00]$ under the fiducial QCD SIGW + `TH_NL_QCD` model (contrast: under `TH_NL_RD` ignoring QCD collapse softening, $f_{\rm PBH}\le 2.8\times 10^{-3}$ survives at 95% CL for $\Delta = 0.10, 0.50, 0.75, 1.00$).
   - **Within 99.73% CL (3D, $\Delta\chi^2 \le 14.16$):** A narrow sliver survives for $\Delta \in \{0.10, 0.50, 0.75, 1.00, 1.50, 2.00\}$ (not $\Delta = 0.25$, where tension hits $3.07\sigma$) with **`max f_PBH` $= 2.5\times 10^{-3}$ to $8.2\times 10^{-3}$** peaking in the subsolar/solar window $m_{\rm peak} \simeq 0.21$–$2.42\,M_\odot$ (Table 3). Imposing the newer LVK O4a resolvable-binary bound in $1.4$–$20\,M_\odot$ ($f_{\rm PBH} \lesssim 10^{-3}$, `arXiv:2605.15749`) further restricts the $\Delta = 0.50$–$1.00$ survivors ($f[1.4,100\,M_\odot] = 4.1\text{–}7.0\times 10^{-3}$) to $\sim 10^{-3}$, while leaving the subsolar-peaked survivors ($\Delta = 0.10, 1.50, 2.00$; $f[1.4,100\,M_\odot] \le 2.4\times 10^{-4}$) intact.
4. **Systematics dominate over QCD and halo/clustering-envelope uncertainties:** Across the 11 PBH collapse prescriptions at $\Delta = 0.50$, the tension with full observational bounds spans $1.93\sigma$ (`TH_NL_RD`) to $3.25\sigma$ (`TH_LIN_QCD`, `TH_NL_QCD_noT`) — and reaches $5.87\sigma$ at $\Delta = 1.00$ without the radiation transfer function $T(k,r_m)$. Switching between strict OGLE-20yr, relaxed Han–Gould OGLE-20yr, and sensitivity envelopes informed by Morales-Zapien et al. (`arXiv:2610.30510`: $3.44\times$–$6.03\times$ weakening on planetary-mass high-cadence from **primordial clustering**, $1.16\times$ on relaxed 20-yr from clustering, and even an extra $\approx 6\times$ stress check on strict 20-yr representing halo+stellar modeling) changes tension by $\le 0.09\sigma$ because LVK (`LIGO_pert`, `LVK_subO4a`) and OGLE-20yr (not planetary-mass high-cadence) control the PTA overlap region.
5. **Perturbative-order warning:** Across the QCD-kernel 95% CL (2D) contours, the fraction of area with $A > 0.05$ rises from **64%** ($\Delta = 0.10$) to **100%** ($\Delta \ge 1.50$), and the fraction with peak amplitude $\mathcal{P}_\zeta(k_*) = A/(\sqrt{2\pi}\Delta) > 0.1$ spans **40%** ($\Delta \ge 1.00$) to **90%** ($\Delta = 0.10$). Thus, a definitive verdict on the high-$A$ tail requires finite-width third-order SIGWs across the QCD crossover (extending `arXiv:2312.14409` and `arXiv:2603.05191`).

---

## 1. Setup, Inputs, and Reproduction

### 1.1 Data & External Tables (all in `submission/PC-003182/data/`, <1 MB total)
- **QCD-crossover SIGW kernels:** `data/kernels_ng15.npz` (14 NANOGrav 15-yr frequencies, $n_t=355$, $n_s=14$) and `data/lattice_gstar_table.txt` from `github.com/gfranciolini/QCD-SIGW` (Franciolini, Pritchard & Tada 2026, `arXiv:2609.29078`, LGPLv3 with additional arXiv/bug-report conditions).
- **NANOGrav 15-yr 14-bin HD free-spectrum likelihood:** `data/ng15_hd_14f_kde.npz`, constructed via boundary-reflected Gaussian KDE (reflecting at the official prior lower wall $\log_{10}\rho_i = -9.0$, plateauing below $-9.0$, 1601 grid points in $\log_{10}(h^2\Omega_{\rm GW})\in[-13.5,-5.5]$) from 80,000 subsampled post-burn draws of `hd_30f_fs.core` in `github.com/nanograv/15yr_stochastic_analysis`, using the exact relation
  $$h^2\Omega_{\rm GW}(f_i) = \frac{8\pi^4}{H_{100}^2} T_{\rm obs} f_i^5 \rho_i^2, \qquad T_{\rm obs} = \frac{1}{f_1} = 16.0298\,\mathrm{yr}.$$
  *(Frequency-to-wavenumber conversion follows `kernels_ng15.npz`: $f/k = 1.58403\times 10^{-15}\,\mathrm{Hz\,Mpc}$, within $2.4\%$ of exact $c/(2\pi\,\mathrm{Mpc}) = 1.54629\times 10^{-15}\,\mathrm{Hz\,Mpc}$. The 14 bin frequencies in `kernels_ng15.npz` agree with `ng15_hd_14f_kde.npz` to a max relative difference of $0.181\%$.)*
- **Published 95% CL monochromatic PBH bounds:** `data/bounds/` (from `github.com/bradkav/PBHbounds`, headers preserved):
  - Subaru-HSC (`pbh_HSC.txt`, `arXiv:2007.12697`, $R_{90}=0$, $2.51\times 10^{-12}$–$10^{-4}\,M_\odot$),
  - OGLE high-cadence (`pbh_OGLE-highcadence.txt`, `arXiv:2410.06251`, $10^{-9}$–$10\,M_\odot$),
  - EROS-2 (`pbh_EROS.txt`, `astro-ph/0607207`, $5.08\times 10^{-8}$–$15.2\,M_\odot$),
  - OGLE-III+IV 20-yr LMC (`pbh_OGLE.txt`, `arXiv:2403.02398`, $10^{-6}$–$10^4\,M_\odot$: strict `col 1`, Cautun+2020 `col 2`, relaxed Han–Gould `col 3`),
  - LVK early-binary perturbed bound (`pbh_LIGO-perturbed.txt`, `arXiv:1908.09752`, $0.72$–$508\,M_\odot$),
  - LVK O1–O4a subsolar search (`pbh_LIGO-subsolar-O1-O2-O3-O4a.txt`, `arXiv:2602.12115`, $0.115$–$1.38\,M_\odot$; converted from `%` to fraction).
  - Note: `LVK_subsolar_O4a` terminates at $1.38\,M_\odot$. Above $1.38\,M_\odot$, our baseline falls back conservatively to `LIGO_perturbed` (`1908.09752`) plus our direct early-binary merger-rate check ($R_{\rm BBH}[5,100\,M_\odot] \le 50\,\mathrm{Gpc}^{-3}\,\mathrm{yr}^{-1}$); we separately audit the newer LVK O4a resolvable-binary bound ($f_{\rm PBH}\lesssim 10^{-3}$ in $0.6$–$100\,M_\odot$, `arXiv:2605.15749`).

### 1.2 Modules & Reproduction Command
- `qcd_background.py` — Pure NumPy/SciPy SM thermal history (Saikawa & Shirai 2018, `arXiv:1803.01038`, blended with `lattice_gstar_table.txt`), `DOP853` continuity ODE (`rtol=1e-11, atol=1e-13`), and $\Phi(a)$ ODE (`arXiv:2209.05959` Eq. 6).
- `sigw_pta.py` — Kohri–Terada exact RD kernel (`arXiv:1804.08577` Eq. 27), closed-form monochromatic RD limit, tabulated QCD-crossover kernel evaluator, adaptive-support RD reference quadrature, and `NG15Likelihood`.
- `pbh_abundance.py` — Gaussian nonlinear compaction-function threshold statistics (`arXiv:2306.17149` Eqs. 14–18, S4–S6; `arXiv:2011.03014`; `arXiv:1907.13311`; `arXiv:1905.01230` Table 1) with 11 systematic prescriptions.
- `constraints.py` — Carr et al. (2017, `arXiv:1705.05567`) extended-mass-function integrals $I_i = \int [\psi_f(m)/f_{\max,i}(m)]\,d\ln m \le 1$, vectorized Hütsi et al. (2021, `arXiv:2012.02786`) suppression factor $S = S_1 S_2(z=0)$ (Eqs. 2–3, 7, 23–24), and direct $z=0$ early two-body merger rate (`arXiv:2605.15749` Eq. 11).
- `run_analysis.py` — Full pipeline producing `results_validation.json`, `results_main.json`, `data/scan_curves.npz`, and the three plots.

Exact reproduction command (1 CPU core, `<1 GB` RAM, ~7 min runtime):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-003182/run_analysis.py
```

---

## 2. Physics Formulations & Systematic Prescriptions

For a purely Gaussian curvature field $\zeta = \zeta_G$, the linear compaction $\mathcal{C}_1 = \mathcal{C}_G$ determines the nonlinear compaction $\mathcal{C} = \mathcal{C}_1 - \mathcal{C}_1^2/(4\Phi)$ (Type-I domain $\mathcal{C}_1 < 2\Phi$). Hence $\zeta_G$ integrates out analytically, and critical collapse $m = \mathcal{K} M_H (\mathcal{C}-\mathcal{C}_{\rm th})^\gamma$ maps directly to a 1D integral:
$$\frac{d\beta}{d\ln m} = \frac{\mathcal{K}\mu^{\gamma+1}}{\gamma\sqrt{1-(\mathcal{C}_{\rm th}+\mu)/\Phi}}\,P_G\!\left(2\Phi\left[1-\sqrt{1-\frac{\mathcal{C}_{\rm th}+\mu}{\Phi}}\right]\right)\Theta(\Phi-\mathcal{C}_{\rm th}-\mu), \quad \mu = \left(\frac{m}{\mathcal{K}M_H}\right)^{1/\gamma},$$
integrated over $d\ln M_H$ with Eq. (14) of `arXiv:2306.17149` ($\Omega_{\rm DM}=0.264$) to obtain $\psi_f(m) \equiv df_{\rm PBH}/d\ln m$ and $f_{\rm PBH} = \int \psi_f(m)\,d\ln m$.

The 11 collapse prescriptions bracket EoS, compaction-nonlinearity, window-function, transfer-function, and threshold-shape uncertainties:
- `TH_NL_QCD` (**fiducial**): real-space top-hat $W_{\rm TH}(k r_m)$ + radiation transfer $T(k,r_m)$ + nonlinear $\mathcal{C}(\mathcal{C}_1)$ + Escrivà–Germani–Sheth (EGS) shape threshold $\delta_{\rm th}^{\rm RD}(\alpha_s)$ from Eqs. (S4)–(S6) + QCD $\Phi(M_H), g_*(T), g_{*s}(T)$ + smooth QCD threshold dip calibrated to Franciolini, Musco, Pani & Urbano (`arXiv:2209.05959` Sec. II.3: minimum ratio $0.50/0.55 = 0.9091$, tracking $w(M_H)$ and $\Phi(M_H)$), $\mathcal{K}=4.0, \gamma=0.36$.
- `TH_NL_RD`: pure RD ($\Phi=2/3$, no threshold dip, $\mathcal{K}=4.0, \gamma=0.36$).
- `TH_NL_QCD_HYK`: Harada–Yoo–Kohri (2013) analytic EoS modulation $\delta_c(w)/\delta_c(1/3)$.
- `TH_NL_QCD_045`, `TH_NL_QCD_055`: fixed RD base thresholds $0.45$ and $0.55$ (+ QCD dip).
- `TH_LIN_QCD`: linear relation $\mathcal{C}=\mathcal{C}_1$.
- `TH_NL_QCD_noT`: omits linear radiation transfer function $T(k,r_m)$.
- `TH_NL_QCD_K33`: $\mathcal{K}=3.3$ (matching `arXiv:2603.05191`).
- `TH_NL_QCD_soft`: mild EoS-softened $\gamma(w)\in[0.31,0.36]$, $\mathcal{K}(w)\in[4.0,4.8]$.
- `G_NL_QCD`, `G_LIN_QCD`: Gaussian window $W_G(x)=e^{-x^2/2}$ with its window-consistent horizon-crossing threshold $\delta_c^{\rm G}=0.18$ (Young 2019, `arXiv:1905.01230` Table 1; caveat: Table 1 is calibrated for a scale-invariant spectrum and compaction nonlinearity is strictly derived for top-hat smoothing).

EGS shape-dependent thresholds from Eqs. (S4)–(S6) (with `T_rad`):
| $\Delta$ | $k_* r_m$ | $\alpha_s$ | $\delta_{\rm th}^{\rm RD}(\alpha_s)$ |
|---:|---:|---:|---:|
| 0.10 | 2.724 | 6.075 | 0.5926 |
| 0.25 | 2.667 | 4.979 | 0.5822 |
| 0.50 | 2.728 | 3.329 | 0.5593 |
| 0.75 | 3.065 | 2.605 | 0.5447 |
| 1.00 | 3.723 | 2.298 | 0.5371 |
| 1.50 | 6.747 | 2.076 | 0.5310 |
| 2.00 | 15.827 | 2.003 | 0.5288 |

*(Smoothly connects narrow-peak limit $k_* r_m \to 2.74$, $\delta_{\rm th}\simeq 0.59$ to nearly scale-invariant limit $\delta_{\rm th}\simeq 0.53$–$0.55$, consistent with `2306.17149` Fig. S3 and `2209.05959` Sec. II.3.)*

---

## 3. Main Results

### 3.1 Table 1: NANOGrav 15-Year Log-Normal PTA Fit — QCD Crossover vs Exact RD

| $\Delta$ | RD MAP $(\log_{10}k_*, \log_{10}A)$ | QCD MAP $(\log_{10}k_*, \log_{10}A)$ | $\Delta_{\rm med}\log_{10} A$ | $\Delta_{\rm med}\log_{10} k_*$ | $\Delta\ln\mathcal{L}_{\max}$ | $\ln\mathcal{B}_{\rm QCD/RD}$ | 95% CL $A>0.05$ | 95% CL $\mathcal{P}_{\rm pk}>0.1$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.10 | $(7.60, -1.34)$ | $(7.47, -1.38)$ | $-0.108$ | $-0.195$ | $+0.195$ | $-0.167$ | 64% | 90% |
| 0.25 | $(7.53, -1.24)$ | $(7.43, -1.24)$ | $-0.126$ | $-0.217$ | $+0.134$ | $-0.089$ | 70% | 62% |
| 0.50 | $(7.63, -1.02)$ | $(7.47, -1.10)$ | $-0.141$ | $-0.231$ | $+0.059$ | $-0.027$ | 77% | 48% |
| 0.75 | $(7.80, -0.84)$ | $(7.57, -0.98)$ | $-0.137$ | $-0.225$ | $+0.143$ | $-0.027$ | 84% | 42% |
| 1.00 | $(7.97, -0.70)$ | $(7.77, -0.82)$ | $-0.121$ | $-0.205$ | $+0.158$ | $-0.025$ | 90% | 40% |
| 1.50 | $(8.53, -0.30)$ | $(8.23, -0.52)$ | $-0.073$ | $-0.148$ | $+0.119$ | $+0.030$ | 100% | 40% |
| 2.00 | $(9.27, +0.14)$ | $(9.00, -0.06)$ | $-0.016$ | $-0.078$ | $+0.085$ | $+0.116$ | 100% | 40% |

Global 3D MAP: **RD** at $(\Delta=0.25, \log_{10}k_*=7.53, \log_{10}A=-1.24)$, $\ln\mathcal{L}=-8.88$; **QCD** at $(\Delta=0.10, \log_{10}k_*=7.47, \log_{10}A=-1.38)$, $\ln\mathcal{L}=-8.70$ ($\Delta\ln\mathcal{L}_{\rm global}=+0.176$). Note that the upper-right tail at $\Delta = 2.00$ touches the prior edge $\log_{10} A = 0.2$, whereas the low-$A$ boundary nearest PBH limits is completely interior to the grid (see [fig1_pta_qcd_vs_rd.png](file://fig1_pta_qcd_vs_rd.png)).

### 3.2 Table 2: Fiducial (`TH_NL_QCD`) Tensions & Surviving $f_{\rm PBH}^{\max}(\Delta)$

3D tensions use $\Delta\chi^2_{3\rm D} = -2(\ln\mathcal{L}-\ln\mathcal{L}_{\rm global,max})$ converted via $\chi^2_3$ tail probability (2D fixed-$\Delta$ $\sigma$ shown in parentheses). `ML-only` omits all LVK bounds.

| SIGW | $\Delta$ | $f_{\rm PBH}\le 1$ $\sigma_{\rm 3D}$ ($\sigma_{\rm 2D}$) | ML-only $\sigma_{\rm 3D}$ | All bounds $\sigma_{\rm 3D}$ ($\sigma_{\rm 2D}$) | Best allowed $(\log_{10}k_*,\log_{10}A)$ | $f_{\rm PBH}^{\max}$ (95% 3D) | $f_{\rm PBH}^{\max}$ (99.7% 3D) | $m_{\rm peak}$ ($M_\odot$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| RD | 0.10 | $1.66$ ($2.02$) | $1.87$ | $1.99$ ($2.35$) | $(6.97,-1.96)$ | $1.50\times 10^{-3}$ | $8.70\times 10^{-3}$ | — |
| RD | 0.25 | $1.41$ ($1.79$) | $2.37$ | $2.60$ ($2.95$) | $(6.93,-1.90)$ | $0$ | $3.04\times 10^{-3}$ | — |
| RD | 0.50 | $1.74$ ($2.08$) | $2.52$ | $2.57$ ($2.90$) | $(6.73,-1.80)$ | $0$ | $8.17\times 10^{-3}$ | — |
| RD | 0.75 | $1.72$ ($2.04$) | $2.28$ | $2.46$ ($2.77$) | $(6.83,-1.72)$ | $0$ | $7.33\times 10^{-3}$ | — |
| RD | 1.00 | $1.80$ ($2.10$) | $2.32$ | $2.47$ ($2.77$) | $(6.87,-1.64)$ | $0$ | $6.08\times 10^{-3}$ | — |
| RD | 1.50 | $1.97$ ($2.24$) | $2.43$ | $2.50$ ($2.77$) | $(7.17,-1.46)$ | $0$ | $4.56\times 10^{-3}$ | — |
| RD | 2.00 | $2.26$ ($2.52$) | $2.63$ | $2.63$ ($2.89$) | $(7.30,-1.34)$ | $0$ | $7.28\times 10^{-3}$ | — |
| **QCD** | **0.10** | $1.47$ ($1.84$) | $2.08$ | **$2.48$** ($2.84$) | $(6.97,-1.96)$ | **$0$** | $2.51\times 10^{-3}$ | $0.60$ |
| **QCD** | **0.25** | $1.74$ ($2.09$) | $2.80$ | **$3.07$** ($3.39$) | $(6.93,-1.90)$ | **$0$** | **$0$** | — |
| **QCD** | **0.50** | $1.83$ ($2.13$) | $2.44$ | **$2.44$** ($2.74$) | $(6.77,-1.80)$ | **$0$** | $8.17\times 10^{-3}$ | $2.42$ |
| **QCD** | **0.75** | $1.64$ ($1.95$) | $2.14$ | **$2.30$** ($2.60$) | $(6.83,-1.72)$ | **$0$** | $7.33\times 10^{-3}$ | $2.15$ |
| **QCD** | **1.00** | $1.70$ ($1.99$) | $2.11$ | **$2.29$** ($2.58$) | $(6.90,-1.64)$ | **$0$** | $6.08\times 10^{-3}$ | $1.92$ |
| **QCD** | **1.50** | $1.90$ ($2.15$) | $2.27$ | **$2.31$** ($2.57$) | $(7.17,-1.46)$ | **$0$** | $4.56\times 10^{-3}$ | $0.34$ |
| **QCD** | **2.00** | $2.22$ ($2.44$) | $2.53$ | **$2.53$** ($2.75$) | $(7.33,-1.34)$ | **$0$** | $7.28\times 10^{-3}$ | $0.21$ |

*Note on `QCD` $\Delta=2.00$ (99.7% CL survivor):* The surviving point passes all per-survey bounds (`ML_max = I_OGLE20 = 0.756 ≤ 1`, `I_LVK_subsolar_O4a = 0.992 ≤ 1`, `I_OGLE_HC = 0.222`, `I_EROS = 0.117`), while the stricter *additive* independent-microlensing sum gives `ML_sum = 1.095 > 1` (`pass_ML_sum = False`).
*Note on `QCD` $\Delta=1.00$ (99.7% CL):* exact value `6.0847e-3` rounds to `6.08e-3` (and `RD` `D=1.00` likewise `6.08e-3`).

*Why narrow $\Delta=0.10$–$0.25$ is more constrained in QCD than in RD:* At $(\Delta=0.10, \log_{10}k_*=6.97)$, $k_{\rm bin\,6}/k_* \simeq 0.803$ lies right next to the exact-RD destructive-interference zero $d=\sqrt{2/3}=0.8165$; the QCD kernel fills it in ($\Omega_{\rm QCD}/\Omega_{\rm RD} = 10.08$ at bin 6, $3.89$ at bin 7, $0.168$ at bin 10), degrading the fit to the low bin-6/bin-7 posteriors. At $\Delta \ge 0.50$, the smooth broad spectrum averages over the dip, and QCD instead lowers tension by $\approx 0.10$–$0.19\sigma$ relative to RD.

*Sensitivity to newer LVK O4a solar-mass bound (`arXiv:2605.15749`):* For the QCD 99.7% CL surviving points, the mass fraction in $[1.4, 100]\,M_\odot$ is $6.98\times 10^{-3}$ ($\Delta=0.50$), $5.38\times 10^{-3}$ ($\Delta=0.75$), and $4.13\times 10^{-3}$ ($\Delta=1.00$), exceeding the O4a limit $f_{\rm PBH}\lesssim 10^{-3}$ for narrow/moderate widths ($\sigma\lesssim 0.6$). By contrast, $\Delta=0.10$ ($f[1.4,100]=9.1\times 10^{-8}$), $\Delta=1.50$ ($1.1\times 10^{-4}$), and $\Delta=2.00$ ($2.4\times 10^{-4}$) peak below $1\,M_\odot$ where `LVK_subsolar_O4a` (`2602.12115`) governs.

*Dominant constraint drivers at $\Delta = 0.50$ (`TH_NL_QCD`):* `LIGO_pert` for $\log_{10}k_*\in[5.5, 6.5]$; `LVK_subO4a` near $\log_{10}k_*=7.0$; `OGLE20` for $\log_{10}k_*\in[7.5, 8.0]$; `OGLE_HC` for $\log_{10}k_*\in[8.5, 9.5]$.

### 3.3 Table 3: Systematic Variation Across All 11 PBH Collapse Prescriptions (QCD SIGW, 3D $\sigma$)

| Prescription | $\Delta=0.10$ ($f\le 1$ / obs) | $\Delta=0.25$ ($f\le 1$ / obs) | $\Delta=0.50$ ($f\le 1$ / obs) | $\Delta=1.00$ ($f\le 1$ / obs) | $\Delta=2.00$ ($f\le 1$ / obs) | $f_{\rm PBH}^{\max}$ 95% (any $\Delta$) |
|---|---:|---:|---:|---:|---:|---:|
| `TH_NL_QCD` (fid.) | 1.47 / 2.48 | 1.74 / 3.07 | 1.83 / 2.44 | 1.70 / 2.29 | 2.22 / 2.53 | $0$ |
| `TH_NL_RD` | 1.36 / 1.59 | 1.02 / 2.15 | 1.21 / 1.93 | 1.49 / 1.81 | 2.17 / 2.42 | $2.8\times 10^{-3}$ ($\Delta=0.10$) |
| `TH_NL_QCD_HYK` | 1.36 / 1.90 | 1.18 / 2.36 | 1.35 / 2.11 | 1.58 / 1.88 | 2.17 / 2.44 | $3.23\times 10^{-3}$ ($\Delta=0.75$) |
| `TH_NL_QCD_K33` | 1.47 / 2.30 | 1.74 / 3.01 | 1.71 / 2.50 | 1.70 / 2.20 | 2.22 / 2.53 | $0$ |
| `TH_NL_QCD_soft` | 1.47 / 2.48 | 1.78 / 3.02 | 1.83 / 2.44 | 1.70 / 2.29 | 2.22 / 2.53 | $0$ |
| `TH_NL_QCD_055` | 2.30 / 3.56 | 2.63 / 3.18 | 1.93 / 2.54 | 1.58 / 2.00 | 2.06 / 2.28 | $2.3\times 10^{-3}$ ($\Delta=1.00$) |
| `TH_NL_QCD_045` | 4.53 / 5.03 | 3.90 / 4.15 | 2.73 / 3.14 | 2.71 / 3.20 | 3.02 / 3.57 | $0$ |
| `TH_LIN_QCD` | 4.39 / 4.83 | 3.77 / 4.07 | 2.80 / 3.25 | 2.95 / 3.42 | 3.33 / 3.77 | $0$ |
| `TH_NL_QCD_noT` | 3.53 / 4.26 | 3.19 / 3.56 | 2.73 / 3.25 | 4.78 / 5.87 | 3.21 / 3.65 | $0$ |
| `G_NL_QCD` | 2.88 / 3.78 | 3.18 / 3.64 | 2.28 / 2.73 | 1.81 / 2.44 | 2.35 / 2.73 | $0$ |
| `G_LIN_QCD` | 3.56 / 4.50 | 3.33 / 3.92 | 2.71 / 2.95 | 2.29 / 2.69 | 2.62 / 3.02 | $0$ |

**Halo-model & clustering-envelope sensitivity (`2610.30510`, QCD + `TH_NL_QCD`):** Strict OGLE-20yr shifts tension only slightly ($\Delta=0.50: 2.50\sigma$, $\Delta=2.00: 2.62\sigma$ vs relaxed $2.44\sigma, 2.53\sigma$). Weakening OGLE-HC by $3.44\times$ (benchmark) or $6.03\times$ (stress test, reflecting primordial clustering rather than halo modeling alone) and relaxed OGLE-20yr by $1.16\times$ (clustering) produces **zero change** relative to relaxed OGLE-20yr at all five listed widths ($\Delta = 0.10, 0.25, 0.50, 1.00, 2.00$). Note that `arXiv:2610.30510`'s $\approx 6\times$ halo+stellar weakening applies to the *strict* 20-yr bound; applying `OGLE20_strict × 6 + OGLE_HC × 6.03` shifts tension by $0.000\sigma$ at $\Delta=0.50, 1.00$ and $-0.070\sigma$ at $\Delta=2.00$ (per independent verification check).

---

## 4. Validation Benchmarks & Convergence Tables

### 4.1 Independent Validation Benchmarks (`results_validation.json`)
1. **SM QCD thermal background:** Continuity-ODE rescaling factor `norm = 1.0032618975` vs `QCD-SIGW` reference `1.0032620737` (**abs diff $= 1.76\times 10^{-7}$**). Softening minima: $w_{\min} = 0.2323$ at $T=0.178\,\mathrm{GeV}$ ($M_H=2.62\,M_\odot$), $c_{s,\min}^2 = 0.2109$ at $T=0.152\,\mathrm{GeV}$ ($M_H=4.04\,M_\odot$), $\Phi_{\min}=0.6509$ at $M_H=3.82\,M_\odot$. Exact horizon mass agrees with Eq. (15) of `2306.17149` to $\approx 1\%$.
2. **Closed-form monochromatic RD limit** ($k_*=1.5\times 10^7\,\mathrm{Mpc}^{-1}, A=0.05$): At bin 8 ($d=0.667$), adaptive log-normal quadrature approaches `omega_gw_rd_mono` monotonically: ratio `0.9959` ($\Delta=0.05$) $\to$ `0.9995` ($\Delta=0.02$) $\to$ `0.9999` ($\Delta=0.01$). At bin 1 ($d\ll 1$), ratio `0.466` $\to$ `0.817` $\to$ `0.948`.
3. **Exact reproduction of `2609.29078` BPL model & shift:** At the published `chain_pta_bpl_{rd,qcd}` MAP points, our `omega_bpl` matches `omega_best` to **`2.83e-6` (RD)** and **`5.95e-6` (QCD)**. Using our `hd_30f_fs.core` KDE likelihood, $\ln\mathcal{L}$ correlates with the published chain at $r = 0.869$ (RD) and $r = 0.829$ (QCD), with importance-reweighted posterior *mean* shift (from our HD likelihood) $\Delta\log_{10} A = -0.155$ (vs published *median* shift $-0.119$) and $\Delta\log_{10} k_* = -0.227$ (vs published *median* shift $-0.212$). *(Residual difference reflects both mean vs median and `hd_30f_fs` vs Ellis et al. `2308.08546` SMBH-model `pbh=0` likelihood.)*
4. **Reproduction of `2306.17149` Gaussian RD overproduction tension:** For exact-RD SIGW + `TH_NL_QCD` PBHs ($f_{\rm PBH}\le 1$, 2D dof=2), we obtain $2.02\sigma$ ($\Delta=0.10$), $2.08\sigma$ ($\Delta=0.50$), $2.10\sigma$ ($\Delta=1.00$), matching the published $2\sigma$ Gaussian tension (`TH_NL_RD` gives $1.50\sigma$–$2.45\sigma$).
5. **PBH $\beta(M_H)$ Jacobian unit test:** At $M_H=0.0938\,M_\odot$ (`TH_NL_QCD`, $A=0.05, k_*=3\times 10^7, \Delta=0.50$), mass-function integral $\int(d\beta/d\ln m)\,d\ln m = 1.077271\times 10^{-5}$ vs direct $\mathcal{C}_1$ quadrature $1.077268\times 10^{-5}$ (**rel err $= 2.28\times 10^{-6}$**).

### 4.2 Convergence Tables (including grids refined beyond the relied resolution)

**Table 4a — SIGW RD Quadrature Max Relative Error vs High-Res Adaptive Reference ($n_t=1600, n_s=200$):**

*(Relied grid matches `kernels_ng15.npz`: `(25, 100, 14)`.)*

| $k_*$ ($\mathrm{Mpc}^{-1}$) | $\Delta$ | `(12, 50, 7)` | **`(25, 100, 14)`** | `(25, 100, 28)` | `(50, 200, 56)` | `(100, 400, 112)` |
|---:|---:|---:|---:|---:|---:|---:|
| $1.5\times 10^7$ | 0.10 | $9.21\times 10^{-2}$ | **$1.16\times 10^{-2}$** | $1.16\times 10^{-2}$ | $2.73\times 10^{-3}$ | $6.45\times 10^{-4}$ |
| $1.5\times 10^7$ | 0.50 | $3.18\times 10^{-2}$ | **$7.16\times 10^{-3}$** | $7.16\times 10^{-3}$ | $1.57\times 10^{-3}$ | $2.11\times 10^{-4}$ |
| $1.5\times 10^7$ | 1.00 | $2.80\times 10^{-2}$ | **$6.22\times 10^{-3}$** | $6.23\times 10^{-3}$ | $1.21\times 10^{-3}$ | $5.62\times 10^{-5}$ |
| $1.5\times 10^7$ | 2.00 | $2.48\times 10^{-2}$ | **$4.98\times 10^{-3}$** | $5.00\times 10^{-3}$ | $4.01\times 10^{-4}$ | $7.98\times 10^{-4}$ |
| $3.0\times 10^7$ | 0.10 | $1.13\times 10^{-1}$ | **$1.48\times 10^{-3}$** | $1.48\times 10^{-3}$ | $3.59\times 10^{-4}$ | $8.91\times 10^{-5}$ |
| $3.0\times 10^7$ | 0.50 | $1.90\times 10^{-2}$ | **$4.26\times 10^{-3}$** | $4.26\times 10^{-3}$ | $9.45\times 10^{-4}$ | $1.36\times 10^{-4}$ |
| $3.0\times 10^7$ | 1.00 | $2.44\times 10^{-2}$ | **$5.36\times 10^{-3}$** | $5.37\times 10^{-3}$ | $1.01\times 10^{-3}$ | $6.03\times 10^{-5}$ |
| $3.0\times 10^7$ | 2.00 | $2.35\times 10^{-2}$ | **$4.65\times 10^{-3}$** | $4.66\times 10^{-3}$ | $2.98\times 10^{-4}$ | $7.99\times 10^{-4}$ |

Notice `n_s=14` vs `n_s=28` differs by $<2\times 10^{-5}$ (fully converged in $s$); $t$-refinement converges cleanly as $\mathcal{O}(N_t^{-2})$, and for the QCD table `(355, 14)` vs linearly interpolated `(709, 56)` max relative difference is $2.6\times 10^{-3}$ to $7.0\times 10^{-3}$ across $\Delta\in[0.10, 2.00]$.

**Table 4b — PBH Mass-Function & Constraint Grid Convergence (`TH_NL_QCD`, $A=0.022, k_*=3\times 10^7, \Delta=0.50$):**

| Grid $(n_{M_H}, n_m, n_k)$ | $f_{\rm PBH}$ | $I_{\rm OGLE\_HC}$ | $I_{\rm OGLE20}$ | $I_{\rm EROS}$ |
|---|---:|---:|---:|---:|
| `(90, 110, 201)` | 0.96570 | 52.586 | 125.930 | 22.632 |
| **`(180, 220, 401)`** | **0.95923** | **52.242** | **125.097** | **22.480** |
| `(360, 440, 801)` | 0.95736 | 52.142 | 124.856 | 22.438 |

Change from relied `(180, 220, 401)` to doubled `(360, 440, 801)` is **0.195%** in $f_{\rm PBH}$ and **0.19%** in all constraint integrals.

---

## 5. Figures

- [fig1_pta_qcd_vs_rd.png](file://fig1_pta_qcd_vs_rd.png) — 68%/95% 2D PTA contours (exact RD vs QCD-crossover kernels) vs $f_{\rm PBH}=1$ and full ML+LVK upper bounds for $\Delta = 0.10, 0.50, 1.00, 2.00$, plus $A=0.05$ third-order flag.
- [fig2_map_shifts_vs_delta.png](file://fig2_map_shifts_vs_delta.png) — Inferred MAP $(\log_{10} A, \log_{10} k_*)$ vs $\Delta$ for RD vs QCD.
- [fig3_prescription_systematics.png](file://fig3_prescription_systematics.png) — Systematic spread of $f_{\rm PBH}=1$ curves across collapse prescriptions against QCD-kernel PTA 1/2/3$\sigma$ contours at $\Delta = 0.50$.

---

## 6. Key Limitations & Weakest Step

1. **Second-order SIGW truncation (weakest step):** Our calculation is strictly second order in $\mathcal{P}_\zeta$ and Gaussian. Yet 64%–100% of the 95% CL PTA region has $A > 0.05$ (and 40%–90% has peak $\mathcal{P}_\zeta(k_*) > 0.1$), where third-order SIGW contributions (`arXiv:2312.14409`, `arXiv:2603.05191`) substantially alter the high-frequency tail and lower the required $A$. Extending third-order SIGWs to finite-width log-normal spectra *on the QCD-crossover background* remains open.
2. **Smooth parameterization of $\delta_c^{\rm QCD}(M_H)$:** Instead of direct 1D relativistic hydrodynamic simulations for each $(\Delta, M_H)$ pair, our fiducial `fmpu22` dip calibrates the shape against $w(M_H)$ and $\Phi(M_H)$ with peak depth $0.50/0.55 = 0.9091$ from `arXiv:2209.05959` Sec. II.3 (bracketed by `TH_NL_RD` and `TH_NL_QCD_HYK`). Also, `arXiv:2306.17149` and `arXiv:2209.05959` note mild sub-horizon transfer-function modification during the QCD crossover is neglected.
3. **NANOGrav 15-yr only & factorized 1D KDE likelihood:** Does not jointly analyze EPTA/PPTA/IPTA or a simultaneous astrophysical SMBHB background (`2308.08546`, `2603.05191`). Moreover, `LVK_subsolar_O4a` (`2602.12115`) terminates at $1.38\,M_\odot$ (checked separately against `2605.15749` O4a bounds above), and `pbh_LIGO-perturbed` uses the conservative `1908.09752` curve rather than full hierarchical GWTC-4.0 population inference.
4. **Gaussian assumption only:** Negative primordial non-Gaussianity ($f_{\rm NL} < 0$, e.g. curvaton models) is outside the stated Gaussian premise and can substantially suppress PBH formation (`2306.17149`).
