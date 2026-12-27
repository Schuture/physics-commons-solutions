# PC-003182: Can Gaussian Log-Normal Scalar Perturbations Behind the NANOGrav 15-Year Background Also Make PBH Dark Matter?

## Summary Answer

**No compatible parameter region survives at 95.45% confidence level (CL) under the fiducial QCD-aware Gaussian collapse prescription, and at most $\sim 1\%$ dark-matter fractions survive at 99.73% CL (3$\sigma$): $f_{\rm PBH} \le 9.56\times 10^{-3}$ once the LVK O4a resolvable-binary bound (`arXiv:2605.15749`) is enforced inside the scan ($f_{\rm PBH} \le 1.17\times 10^{-2}$ without it, and $f_{\rm PBH} \le 6.99\times 10^{-3}$ if additive microlensing is also imposed)** — with a strong caveat that 64%–100% of the PTA 95% CL region lies at $A > 0.05$, where third-order SIGW corrections and non-Gaussianity (excluded by the Gaussian premise) can become $\mathcal{O}(1)$.

Specifically, scanning the full 3D Gaussian log-normal primordial curvature power spectrum
$$\mathcal{P}_\zeta(k) = \frac{A}{\sqrt{2\pi}\,\Delta} \exp\!\left[-\frac{\ln^2(k/k_*)}{2\Delta^2}\right], \qquad \int_0^\infty \mathcal{P}_\zeta(k)\,d\ln k = A,$$
over $\Delta \in \{0.10, 0.25, 0.50, 0.75, 1.00, 1.50, 2.00\}$, $\log_{10}(k_*/\mathrm{Mpc}^{-1}) \in [5.5, 9.5]$, and $\log_{10} A \in [-2.4, 0.2]$ against the official **NANOGrav 15-year 14-bin Hellings–Downs (HD) free-spectrum posterior** (`hd_30f_fs.core`), using both the **exact radiation-domination (RD)** SIGW kernel and the **Standard-Model QCD-crossover** SIGW kernel (Franciolini, Pritchard & Tada 2026, `arXiv:2609.29078`), coupled to **QCD-aware nonlinear compaction-function critical-collapse PBH mass functions** across 11 systematic prescriptions and extended-mass-function constraints (total DM $f_{\rm PBH}\le 1$, Subaru-HSC, OGLE high-cadence, EROS-2, OGLE-III+IV 20-yr, LVK perturbed-binary, LVK O1–O4a subsolar `arXiv:2602.12115`, and LVK O1–O4a resolvable-binary `arXiv:2605.15749` evaluated continuously inside the scan):

1. **QCD-crossover SIGW shift vs log-normal width $\Delta$:** Relative to exact RD, the QCD-crossover kernel shifts the inferred 1D marginal medians lower by $\Delta\log_{10} A \in [-0.141, -0.016]$ and $\Delta\log_{10} k_* \in [-0.231, -0.078]$ (peaking around $\Delta = 0.50$, matching the BPL shift in `2609.29078` and shrinking as $\Delta \to 2.00$), with modest goodness-of-fit gain $\Delta\ln\mathcal{L}_{\max} = +0.06$ to $+0.20$ ($\ln\mathcal{B}_{\rm QCD/RD} \in [-0.17, +0.12]$). At narrow width $\Delta = 0.10$ near the exact-RD destructive-interference dip ($d = k/k_* \simeq \sqrt{2/3}$), the QCD kernel fills in the RD dip by $\approx 10\times$ at bin 6 ($11.86\,\mathrm{nHz}$) and suppresses bin 10 ($19.77\,\mathrm{nHz}$) to $0.17\times$.
2. **Competing QCD effects on PTA vs PBH tension (solved continuously along the constraint boundary):** While the QCD SIGW kernel shifts PTA contours *down and left* toward lower $A$, the QCD softening of $(w, c_s^2, \Phi)$ around $M_H \simeq 2.6$–$4.0\,M_\odot$ ($\min w = 0.2323$, $\min c_s^2 = 0.2109$, $\min \Phi = 0.6509$) simultaneously lowers the $f_{\rm PBH}=1$ and observational ceilings by $\approx 0.07$ dex ($\approx 15\%$ in $A$) around $\log_{10}(k_*/\mathrm{Mpc}^{-1}) \simeq 6.8$. For our fiducial prescription (`TH_NL_QCD`), **net continuous tension with $f_{\rm PBH}\le 1$ alone is $1.41\sigma$–$2.18\sigma$ (3D, dof=3; $1.78\sigma$–$2.40\sigma$ 2D, dof=2), rising to $2.19\sigma$–$3.02\sigma$ (3D; $2.49\sigma$–$3.34\sigma$ 2D) once microlensing and LVK merger limits (including `arXiv:2605.15749`) are imposed** (with $\Delta = 0.50$ increasing from $2.44\sigma$ pre-O4a to $2.51\sigma$ under our conservative agnostic O4a envelope, or $2.54\sigma$ under direct Fig. 2 SML/Random Subsets).
3. **Allowed dark-matter fraction $f_{\rm PBH}^{\max}(\Delta)$ (continuous constraint-boundary optimization within the PTA confidence region):**
   - **Within 95.45% CL (3D, $\Delta\chi^2 \le 8.025$):** **No parameter point survives** (`max f_PBH = 0`) for any tested $\Delta \in [0.10, 2.00]$ under the fiducial QCD SIGW + `TH_NL_QCD` model, both with and without `arXiv:2605.15749` (contrast: under `TH_NL_RD` ignoring QCD collapse softening, continuous solving finds 95% CL survivors at $\Delta = 0.10, 0.25, 0.50, 0.75, 1.00$ up to $f_{\rm PBH}^{\max} = 6.22\times 10^{-3}$ at $\Delta = 1.00$; under `TH_NL_QCD_HYK`, up to $4.58\times 10^{-3}$ at $\Delta = 1.00$; under `TH_NL_QCD_055`, up to $3.52\times 10^{-3}$ at $\Delta = 1.00$).
   - **Within 99.73% CL (3D, $\Delta\chi^2 \le 14.156$):** A narrow sliver survives for $\Delta \in \{0.10, 0.50, 0.75, 1.00, 1.50, 2.00\}$ (not $\Delta = 0.25$, where continuous tension is $3.02\sigma$):
     - **With `arXiv:2605.15749` LVK O4a enforced inside the scan (revised fiducial):** **`max f_PBH` $= 3.67\times 10^{-3}$ to $9.56\times 10^{-3}$** peaking in the subsolar/solar window **$m_{\rm peak} \simeq 0.15$–$1.36\,M_\odot$** (mean mass $\langle m \rangle \simeq 0.10$–$1.12\,M_\odot$, log-normal width $\sigma \simeq 0.39$–$1.06$; Table 2). Switching from the conservative agnostic envelope (identical to Fig. 1 astrophysics-only across all 7 widths) to Fig. 2 SML/Random Subsets directly changes only $\Delta = 0.50$, lowering it from $3.67\times 10^{-3}$ ($m_{\rm peak}=1.36\,M_\odot$) to $2.95\times 10^{-3}$ ($m_{\rm peak}=0.85\,M_\odot$). The $\Delta = 0.10, 1.50, 2.00$ survivors are unaffected because `LVK_subsolar_O4a` (`2602.12115`) and `OGLE20` already dominate at their mean masses ($0.10$–$0.41\,M_\odot$; $R_{\rm O4a} \le 0.095$, and even a monochromatic Carr+17 EMF integral over $[0.6, 100]\,M_\odot$ gives $\le 0.58$). Enforcing stricter *additive* microlensing (`ML_sum <= 1`) leaves $\Delta = 0.10, 0.50, 0.75, 1.00$ unchanged (`ML_sum <= 0.87`) and lowers $\Delta = 1.50, 2.00$ to $6.99\times 10^{-3}$ and $6.81\times 10^{-3}$.
     - **Baseline without `arXiv:2605.15749` (continuous solve):** **`max f_PBH` $= 4.43\times 10^{-3}$ to $1.17\times 10^{-2}$** peaking at **$m_{\rm peak} \simeq 0.15$–$2.42\,M_\odot$**, exceeding $1\%$ at $\Delta = 0.50$ ($1.17\times 10^{-2}$) and $\Delta = 0.75$ ($1.12\times 10^{-2}$), where `ML_sum > 1` occurs at $\Delta = 0.50, 0.75, 1.50, 2.00$ (enforcing `ML_sum <= 1` gives $4.43\times 10^{-3}$ to $1.04\times 10^{-2}$). Thus, enforcing `2605.15749` inside the scan eliminates the $1.9$–$2.4\,M_\odot$ solar-mass peaks at $\Delta = 0.50, 0.75, 1.00$ and pushes their allowed maxima to higher $k_*$ and lower masses ($0.30$–$1.36\,M_\odot$, $3.67$–$6.37\times 10^{-3}$) rather than capping them at $\sim 10^{-3}$.
4. **Systematics dominate over QCD and halo/clustering-envelope uncertainties:** Across the 11 PBH collapse prescriptions at $\Delta = 0.50$, the continuous tension with full observational bounds (including `2605.15749`) spans $1.90\sigma$ (`TH_NL_RD`) to $3.39\sigma$ (`TH_LIN_QCD`; $3.37\sigma$ for `TH_NL_QCD_noT`) — and reaches $5.96\sigma$ at $\Delta = 1.00$ without the radiation transfer function $T(k,r_m)$. Switching between strict OGLE-20yr, relaxed Han–Gould OGLE-20yr, and sensitivity envelopes informed by Morales-Zapien et al. (`arXiv:2610.30510`: $3.44\times$–$6.03\times$ weakening on planetary-mass high-cadence from **primordial clustering**, $1.16\times$ on relaxed 20-yr from clustering, and an extra $6\times$ stress check on strict 20-yr representing halo+stellar modeling) changes continuous tension by $\le 0.07\sigma$ across all 7 widths because LVK (`LVK_O4a_2605`, `LVK_subO4a`) and OGLE-20yr (not planetary-mass high-cadence) control the PTA overlap region.
5. **Perturbative-order warning:** Across the QCD-kernel 95% CL (2D) contours, the fraction of area with $A > 0.05$ rises from **64%** ($\Delta = 0.10$) to **100%** ($\Delta \ge 1.50$), and the fraction with peak amplitude $\mathcal{P}_\zeta(k_*) = A/(\sqrt{2\pi}\Delta) > 0.1$ spans **40%** ($\Delta \ge 1.00$) to **90%** ($\Delta = 0.10$). Thus, a definitive verdict on the high-$A$ tail requires finite-width third-order SIGWs across the QCD crossover (extending `arXiv:2312.14409` and `arXiv:2603.05191`).

---

## 1. Setup, Inputs, and Reproduction

### 1.1 Data & External Tables (all in `data/`, <1 MB total)
- **QCD-crossover SIGW kernels:** `data/kernels_ng15.npz` (14 NANOGrav 15-yr frequencies, $n_t=355$, $n_s=14$) and `data/lattice_gstar_table.txt` from `github.com/gfranciolini/QCD-SIGW` (Franciolini, Pritchard & Tada 2026, `arXiv:2609.29078`, LGPLv3 with additional arXiv/bug-report conditions).
- **NANOGrav 15-yr 14-bin HD free-spectrum likelihood:** `data/ng15_hd_14f_kde.npz`, constructed via boundary-reflected Gaussian KDE (reflecting at the official prior lower wall $\log_{10}\rho_i = -9.0$, plateauing below $-9.0$, 1601 grid points in $\log_{10}(h^2\Omega_{\rm GW})\in[-13.5,-5.5]$) from 80,000 subsampled post-burn draws of `hd_30f_fs.core` in `github.com/nanograv/15yr_stochastic_analysis`, using the exact relation
  $$h^2\Omega_{\rm GW}(f_i) = \frac{8\pi^4}{H_{100}^2} T_{\rm obs} f_i^5 \rho_i^2, \qquad T_{\rm obs} = \frac{1}{f_1} = 16.0298\,\mathrm{yr}.$$
  *(Frequency-to-wavenumber conversion follows `kernels_ng15.npz`: $f/k = 1.58403\times 10^{-15}\,\mathrm{Hz\,Mpc}$, within $2.4\%$ of exact $c/(2\pi\,\mathrm{Mpc}) = 1.54629\times 10^{-15}\,\mathrm{Hz\,Mpc}$. The 14 bin frequencies in `kernels_ng15.npz` agree with `ng15_hd_14f_kde.npz` to a max relative difference of $0.181\%$.)*
- **Published 95% CL PBH bounds:** `data/bounds/` (from `github.com/bradkav/PBHbounds` plus digitized LVK O4a curves from `arXiv:2605.15749v2`, headers preserved):
  - Subaru-HSC (`pbh_HSC.txt`, `arXiv:2007.12697`, $R_{90}=0$, $2.51\times 10^{-12}$–$10^{-4}\,M_\odot$),
  - OGLE high-cadence (`pbh_OGLE-highcadence.txt`, `arXiv:2410.06251`, $10^{-9}$–$10\,M_\odot$),
  - EROS-2 (`pbh_EROS.txt`, `astro-ph/0607207`, $5.08\times 10^{-8}$–$15.2\,M_\odot$),
  - OGLE-III+IV 20-yr LMC (`pbh_OGLE.txt`, `arXiv:2403.02398`, $10^{-6}$–$10^4\,M_\odot$: strict `col 1`, Cautun+2020 `col 2`, relaxed Han–Gould `col 3`),
  - LVK early-binary perturbed bound (`pbh_LIGO-perturbed.txt`, `arXiv:1908.09752`, $0.72$–$508\,M_\odot$),
  - LVK O1–O4a subsolar search (`pbh_LIGO-subsolar-O1-O2-O3-O4a.txt`, `arXiv:2602.12115`, $0.115$–$1.38\,M_\odot$; converted from `%` to fraction),
  - **LVK O1–O4a resolvable-binary bounds (`arXiv:2605.15749v2`, Andrés-Carcasona et al. 2026):** 10 vector-extracted 95% CL upper-limit tables (`pbh_LVK-O4a-2605-astro-s{0.0,0.6,1.0,1.5}.txt` from Fig. 1, astrophysics-only $N(\Lambda)<3$ with early two- and three-body channels over $\langle m \rangle \in [2.6\times 10^{-4}, 3038]\,M_\odot$; plus `pbh_LVK-O4a-2605-{sml,rs}-s{0.6,1.0,1.5}.txt` from Fig. 2, astrophysically agnostic Subset-Marginalised Likelihood and Random Subsets bounds over $\langle m \rangle \in [0.09, 10^3]\,M_\odot$).

### 1.2 Modules & Reproduction Command
- `qcd_background.py` — Pure NumPy/SciPy SM thermal history (Saikawa & Shirai 2018, `arXiv:1803.01038`, blended with `lattice_gstar_table.txt`), `DOP853` continuity ODE (`rtol=1e-11, atol=1e-13`), and $\Phi(a)$ ODE (`arXiv:2209.05959` Eq. 6).
- `sigw_pta.py` — Kohri–Terada exact RD kernel (`arXiv:1804.08577` Eq. 27), closed-form monochromatic RD limit, tabulated QCD-crossover kernel evaluator, adaptive-support RD reference quadrature, and `NG15Likelihood`.
- `pbh_abundance.py` — Gaussian nonlinear compaction-function threshold statistics (`arXiv:2306.17149` Eqs. 14–18, S4–S6; `arXiv:2011.03014`; `arXiv:1907.13311`; `arXiv:1905.01230` Table 1) with 11 systematic prescriptions.
- `constraints.py` — Carr et al. (2017, `arXiv:1705.05567`) extended-mass-function integrals $I_i = \int [\psi_f(m)/f_{\max,i}(m)]\,d\ln m \le 1$, mass-function moment extraction $(\langle m \rangle, \sigma)$ in the `arXiv:2605.15749` Eq. (2.1) convention, 2D $(\log_{10}\langle m \rangle, \sigma)$ interpolation of the `arXiv:2605.15749` O4a bounds (astrophysics-only, agnostic SML/RS, conservative agnostic envelope, plus a Carr+17 monochromatic $[0.6, 100]\,M_\odot$ cross-check), vectorized Hütsi et al. (2021, `arXiv:2012.02786`) suppression factor $S = S_1 S_2(z=0)$, and direct $z=0$ early two-body merger rate (`arXiv:2605.15749` Eq. A.1).
- `run_analysis.py` — Full pipeline with continuous constraint-boundary solvers for both minimum tension ($\Delta\chi^2_{\min}$) and maximum $f_{\rm PBH}$ inside 95.45%/99.73% CL PTA regions (with exact boundary-crossing bisection and strict feasibility checks), producing `results_validation.json`, `results_main.json`, `data/scan_curves.npz`, and the three plots.
- `verify_revision.py` — Standalone post-scan verification script (~2 min on 1 core) producing `results_audit.json`: audits all 121 reported surviving optima, doubled-grid `(360, 440, 801)` stability (including $\Delta=0.25$ exclusion), non-log-normal vs matched log-normal detectable merger-rate ratios (`arXiv:2605.15749` Eq. A.1), and 2D fixed-$\Delta$ 99.73% CL continuous maxima.

Exact reproduction command (1 CPU core, `<1 GB` RAM):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 run_analysis.py
```

---

## 2. Physics Formulations, O4a Implementation & Systematic Prescriptions

For a purely Gaussian curvature field $\zeta = \zeta_G$, the linear compaction $\mathcal{C}_1 = \mathcal{C}_G$ determines the nonlinear compaction $\mathcal{C} = \mathcal{C}_1 - \mathcal{C}_1^2/(4\Phi)$ (Type-I domain $\mathcal{C}_1 < 2\Phi$). Hence $\zeta_G$ integrates out analytically, and critical collapse $m = \mathcal{K} M_H (\mathcal{C}-\mathcal{C}_{\rm th})^\gamma$ maps directly to a 1D integral:
$$\frac{d\beta}{d\ln m} = \frac{\mathcal{K}\mu^{\gamma+1}}{\gamma\sqrt{1-(\mathcal{C}_{\rm th}+\mu)/\Phi}}\,P_G\!\left(2\Phi\left[1-\sqrt{1-\frac{\mathcal{C}_{\rm th}+\mu}{\Phi}}\right]\right)\Theta(\Phi-\mathcal{C}_{\rm th}-\mu), \quad \mu = \left(\frac{m}{\mathcal{K}M_H}\right)^{1/\gamma},$$
integrated over $d\ln M_H$ with Eq. (14) of `arXiv:2306.17149` ($\Omega_{\rm DM}=0.264$) to obtain $\psi_f(m) \equiv df_{\rm PBH}/d\ln m$ and $f_{\rm PBH} = \int \psi_f(m)\,d\ln m$.

### 2.1 Continuous Constraint Optimization & LVK O4a (`arXiv:2605.15749`) Implementation
- **Continuous constraint solving:** Because $f_{\rm PBH}(A)$ varies exponentially with $A$, snapping to discrete `(log10_kstar, log10_A)` grid points below a coarsely interpolated ceiling curve can underestimate $f_{\rm PBH}^{\max}$ by factors of $\sim 1.5$–$2\times$. In this revised pipeline, at every $k_*$ we solve the exact continuous PTA confidence bracket $[\log_{10} A_{\rm PTA,lo}(k_*), \log_{10} A_{\rm PTA,hi}(k_*)]$ ($\Delta\chi^2_{3\rm D} \le 8.025$ or $14.156$) via `brentq` (`xtol=1e-7`), solve the exact continuous constraint ceiling $\log_{10} A_{\rm obs}(k_*)$ via `brentq` (`xtol=1e-6`), scan across the PTA-active $k_*$ interval, bisect every feasible/infeasible boundary crossing in $k_*$ to $< 10^{-5}$ dex, refine interior peaks to $\sim 2\times 10^{-4}$ dex, and strictly verify `eval_all()["pass_all"] == True` and $\Delta\chi^2_{3\rm D} \le \Delta\chi^2_{\rm cut}$ at every optimum. Minimum tensions $\Delta\chi^2_{\min}$ are likewise solved continuously along $A \le A_{\lim}(k_*)$.
- **LVK O4a (`arXiv:2605.15749`) inside the scan:** As noted in `arXiv:2605.15749` Sec. 2–3, merger constraints cannot be evaluated by linear Carr+17 integration because binaries depend nonlinearly on pairs $(m_1, m_2)$ and the suppression factor $S[\psi, f_{\rm PBH}, M]$; instead, the paper computes 95% CL upper limits $f_{\max}^{\rm O4a}(\langle m \rangle, \sigma)$ for log-normal mass functions $\psi(m) \propto \exp[-\ln^2(m/m_c)/(2\sigma^2)]$ parameterized by the **number-weighted mean mass** $\langle m \rangle = [\int (\psi(m)/m)\,d\ln m]^{-1} = m_c e^{-\sigma^2/2}$ and **log-normal width** $\sigma = [\int (\ln m - \bar{l})^2 \psi(m)\,d\ln m]^{1/2}$ ($\bar{l} = \int (\ln m)\,\psi(m)\,d\ln m$). Across our surviving QCD critical-collapse mass functions ($\sigma \in [0.39, 1.06]$), $\langle m \rangle$ matches $e^{\bar{l}-\sigma^2/2}$ to $\approx 1\%$ and the $L^1$ shape distance to a matched log-normal is $0.05$–$0.21$. Inside the scan, we compute $(\langle m \rangle, \sigma)$ for each mass function and interpolate $\log_{10} f_{\max}^{\rm O4a}(\langle m \rangle, \sigma)$ bilinearly in $(\log_{10}\langle m \rangle, \sigma)$ across $\sigma \in \{0.0, 0.6, 1.0, 1.5\}$ over the full published mass domain (which seamlessly covers the $0.6$–$100\,M_\odot$ peak-sensitivity range and continuously accounts for the high-mass tails of subsolar-peaked wide distributions; restricting strictly to $\langle m \rangle \in [0.6, 100]\,M_\odot$ gives identical results). Our primary O4a prescription (`agnostic_env`) takes the conservative astrophysically agnostic envelope $\max(f_{\max}^{\rm Fig.1\,astro}, f_{\max}^{\rm Fig.2\,SML})$, matching Fig. 1 (2+3-body, $N<3$) outside the ABH-event window and relaxing per Fig. 2 SML in $2$–$25\,M_\odot$; we verify sensitivity against Fig. 1 `astro`, Fig. 2 `sml`, Fig. 2 `rs`, and a monochromatic Carr+17 EMF cross-check over $[0.6, 100]\,M_\odot$.

### 2.2 The 11 PBH Collapse Prescriptions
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

Global 3D MAP: **RD** at $(\Delta=0.25, \log_{10}k_*=7.53, \log_{10}A=-1.24)$, $\ln\mathcal{L}=-8.878$ (continuously refined $-8.8775$); **QCD** at $(\Delta=0.10, \log_{10}k_*=7.47, \log_{10}A=-1.38)$, $\ln\mathcal{L}=-8.703$ (refined $-8.7028$; $\Delta\ln\mathcal{L}_{\rm global}=+0.175$). The upper-right tail at $\Delta = 2.00$ touches the prior edge $\log_{10} A = 0.2$, whereas the low-$A$ boundary nearest PBH limits is completely interior to the grid (see [fig1_pta_qcd_vs_rd.png](file://fig1_pta_qcd_vs_rd.png)).

### 3.2 Table 2: Fiducial (`TH_NL_QCD`) Continuous Tensions & Surviving $f_{\rm PBH}^{\max}(\Delta)$ (Pre-O4a vs With `arXiv:2605.15749` O4a)

All tensions and $f_{\rm PBH}^{\max}$ values are solved continuously along the exact constraint boundary within the 3D PTA confidence regions ($\Delta\chi^2_{3\rm D} = -2(\ln\mathcal{L}-\ln\mathcal{L}_{\rm global,max})$; 2D fixed-$\Delta$ $\sigma$ in parentheses). `ML-only` omits all LVK bounds. `Pre-O4a` uses the baseline bounds without `2605.15749`; `+O4a` enforces `arXiv:2605.15749` (`agnostic_env`) inside the scan.

| SIGW | $\Delta$ | $f_{\rm PBH}\le 1$ $\sigma_{\rm 3D}$ ($\sigma_{\rm 2D}$) | ML-only $\sigma_{\rm 3D}$ | All+O4a $\sigma_{\rm 3D}$ ($\sigma_{\rm 2D}$) | $f_{\rm PBH}^{\max}$ 95% (3D) | $f_{\rm PBH}^{\max}$ 99.7% Pre-O4a ($m_{\rm pk}/M_\odot$) | $f_{\rm PBH}^{\max}$ 99.7% **+O4a** ($m_{\rm pk}/M_\odot$) | $\langle m \rangle$ ($M_\odot$), $\sigma$ (+O4a) | `ML_sum` (+O4a) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| RD | 0.10 | $1.66$ ($2.02$) | $1.78$ | $1.92$ ($2.28$) | $2.96\times 10^{-3}$ | $9.54\times 10^{-3}$ ($0.27$) | $9.54\times 10^{-3}$ ($0.27$) | $0.21$, $0.39$ | $1.363$ |
| RD | 0.25 | $1.35$ ($1.72$) | $2.23$ | $2.54$ ($2.89$) | $0$ | $4.55\times 10^{-3}$ ($0.48$) | $4.55\times 10^{-3}$ ($0.48$) | $0.39$, $0.40$ | $0.562$ |
| RD | 0.50 | $1.64$ ($1.99$) | $2.36$ | $2.61$ ($2.94$) | $0$ | $1.18\times 10^{-2}$ ($2.72$) | $3.67\times 10^{-3}$ ($1.36$) | $1.12$, $0.43$ | $0.387$ |
| RD | 0.75 | $1.71$ ($2.03$) | $2.23$ | $2.41$ ($2.73$) | $0$ | $1.17\times 10^{-2}$ ($2.42$) | $4.05\times 10^{-3}$ ($0.54$) | $0.41$, $0.51$ | $0.495$ |
| RD | 1.00 | $1.73$ ($2.03$) | $2.22$ | $2.38$ ($2.68$) | $0$ | $7.73\times 10^{-3}$ ($2.15$) | $6.23\times 10^{-3}$ ($0.30$) | $0.25$, $0.60$ | $0.843$ |
| RD | 1.50 | $1.96$ ($2.23$) | $2.37$ | $2.46$ ($2.74$) | $0$ | $9.56\times 10^{-3}$ ($0.19$) | $9.56\times 10^{-3}$ ($0.19$) | $0.14$, $0.81$ | $1.469$ |
| RD | 2.00 | $2.22$ ($2.47$) | $2.60$ | $2.60$ ($2.85$) | $0$ | $9.25\times 10^{-3}$ ($0.15$) | $9.25\times 10^{-3}$ ($0.15$) | $0.10$, $1.06$ | $1.483$ |
| **QCD** | **0.10** | $1.41$ ($1.78$) | $2.06$ | **$2.28$** ($2.64$) | **$0$** | $4.43\times 10^{-3}$ ($0.54$) | **$4.43\times 10^{-3}$** ($0.54$) | $0.41$, $0.39$ | $0.545$ |
| **QCD** | **0.25** | $1.70$ ($2.05$) | $2.70$ | **$3.02$** ($3.34$) | **$0$** | **$0$** (—) | **$0$** (—) | — | — |
| **QCD** | **0.50** | $1.71$ ($2.01$) | $2.34$ | **$2.51$** ($2.80$) | **$0$** | $1.17\times 10^{-2}$ ($2.42$) | **$3.67\times 10^{-3}$** ($1.36$) | $1.12$, $0.43$ | $0.386$ |
| **QCD** | **0.75** | $1.64$ ($1.95$) | $2.07$ | **$2.26$** ($2.57$) | **$0$** | $1.12\times 10^{-2}$ ($2.42$) | **$3.89\times 10^{-3}$** ($0.54$) | $0.44$, $0.51$ | $0.470$ |
| **QCD** | **1.00** | $1.65$ ($1.95$) | $2.02$ | **$2.19$** ($2.49$) | **$0$** | $6.91\times 10^{-3}$ ($1.92$) | **$6.37\times 10^{-3}$** ($0.30$) | $0.24$, $0.60$ | $0.866$ |
| **QCD** | **1.50** | $1.88$ ($2.14$) | $2.21$ | **$2.29$** ($2.54$) | **$0$** | $9.56\times 10^{-3}$ ($0.19$) | **$9.56\times 10^{-3}$** ($0.19$) | $0.14$, $0.81$ | $1.469$ |
| **QCD** | **2.00** | $2.18$ ($2.40$) | $2.49$ | **$2.49$** ($2.72$) | **$0$** | $9.25\times 10^{-3}$ ($0.15$) | **$9.25\times 10^{-3}$** ($0.15$) | $0.10$, $1.06$ | $1.483$ |

*(Optimal QCD `+O4a` 99.7% CL points $(\log_{10}k_*, \log_{10}A)$: $\Delta=0.10$: $(7.070, -1.925)$; $\Delta=0.50$: $(6.833, -1.807)$; $\Delta=0.75$: $(7.033, -1.692)$; $\Delta=1.00$: $(7.144, -1.592)$; $\Delta=1.50$: $(7.252, -1.442)$; $\Delta=2.00$: $(7.304, -1.334)$. Pre-O4a tensions equal `+O4a` tensions at every width except $\Delta=0.50$, where pre-O4a is $2.44\sigma$ ($2.74\sigma$ 2D) for QCD and $2.54\sigma$ ($2.88\sigma$ 2D) for RD. At stricter 2D fixed-$\Delta$ 99.73% CL [$\Delta\chi^2_{2\rm D} \le 11.829$, `results_audit.json`], QCD `TH_NL_QCD` survives at the same six widths with `+O4a` $f_{\rm PBH}^{\max} = 3.77\times 10^{-3}$ [$\Delta=0.10$], $3.67\times 10^{-3}$ [$0.50$], $3.87\times 10^{-3}$ [$0.75$], $4.80\times 10^{-3}$ [$1.00$], $9.56\times 10^{-3}$ [$1.50$], and $9.25\times 10^{-3}$ [$2.00$], while pre-O4a still exceeds $1\%$ at $\Delta=0.50$ [$1.01\times 10^{-2}$].)*

**Detailed diagnostics for the LVK O4a (`arXiv:2605.15749`) impact and mode sensitivity (QCD `TH_NL_QCD`, 99.73% CL):**
- **Effect on $\Delta = 0.50, 0.75, 1.00$:** Without `2605.15749`, the continuous maxima sat in the $1.4$–$5\,M_\odot$ gap between `LVK_subsolar_O4a` (ending at $1.38\,M_\odot$) and `LIGO_perturbed`, reaching $1.17\times 10^{-2}$ ($\Delta=0.50$, $m_{\rm pk}=2.42\,M_\odot$), $1.12\times 10^{-2}$ ($\Delta=0.75$, $m_{\rm pk}=2.42\,M_\odot$), and $6.91\times 10^{-3}$ ($\Delta=1.00$, $m_{\rm pk}=1.92\,M_\odot$). Enforcing `2605.15749` inside the scan eliminates those solar-mass peaks ($R_{\rm O4a} \simeq 3.7$–$9.1$ there) and shifts the maxima to higher $k_*$ and lower masses ($m_{\rm pk} = 0.30$–$1.36\,M_\odot$), where `LVK_subsolar_O4a` and `2605.15749` meet, yielding $3.67\times 10^{-3}$, $3.89\times 10^{-3}$, and $6.37\times 10^{-3}$.
- **Why $\Delta = 0.10, 1.50, 2.00$ are unaffected by `2605.15749`:** At $\Delta = 0.10$ ($m_{\rm pk}=0.54\,M_\odot, \langle m \rangle=0.41\,M_\odot, \sigma=0.39, f[0.6,100]=1.22\times 10^{-3}$), $\Delta = 1.50$ ($m_{\rm pk}=0.19\,M_\odot, \langle m \rangle=0.14\,M_\odot, \sigma=0.81, f[0.6,100]=8.18\times 10^{-4}$), and $\Delta = 2.00$ ($m_{\rm pk}=0.15\,M_\odot, \langle m \rangle=0.10\,M_\odot, \sigma=1.06, f[0.6,100]=1.32\times 10^{-3}$), the dedicated `LVK_subsolar_O4a` search (`2602.12115`) and `OGLE20` are already stronger than `2605.15749`: the full $(\langle m \rangle, \sigma)$ O4a ratio is $R_{\rm O4a} = 0.095, 0.010, 0.009 \ll 1$, and even an over-conservative linear Carr+17 monochromatic EMF integral of `2605.15749` Fig. 1 over $[0.6, 100]\,M_\odot$ gives $I_{\rm O4a,EMF} = 0.320, 0.294, 0.582 < 1$.
- **Sensitivity across O4a variants:** Fig. 1 `astro`, `agnostic_env`, and `agnostic_env` restricted strictly to $\langle m \rangle \in [0.6, 100]\,M_\odot$ produce **identical** tensions and $f_{\rm PBH}^{\max}$ at all 7 widths. Using Fig. 2 `sml`, Fig. 2 `rs`, or monochromatic `emf_06_100` directly gives identical $f_{\rm PBH}^{\max}$ at 6 of 7 widths ($\Delta = 0.10, 0.25, 0.75, 1.00, 1.50, 2.00$) and lowers only $\Delta = 0.50$ from $3.67\times 10^{-3}$ ($m_{\rm pk}=1.36\,M_\odot$) to $2.95\times 10^{-3}$ ($m_{\rm pk}=0.85\,M_\odot$), while shifting 3D tensions slightly at $\Delta=0.50$ ($2.51 \to 2.54\sigma$) and $\Delta=0.75$ ($2.26 \to 2.35\sigma$).

**Additive-microlensing (`ML_sum <= 1`) check:** Because `OGLE_HC` and `OGLE20` share OGLE Magellanic-Cloud observations, our fiducial rule applies per-survey limits (`ML_max <= 1`). As a stricter stress check enforcing `ML_sum = I_HSC + I_OGLE_HC + I_EROS + I_OGLE20 <= 1`:
- **Pre-O4a (QCD `TH_NL_QCD`, 99.7% CL):** Four surviving maxima have `ML_sum > 1` ($\Delta = 0.50$: $1.135$; $\Delta = 0.75$: $1.093$; $\Delta = 1.50$: $1.469$; $\Delta = 2.00$: $1.483$). Enforcing `ML_sum <= 1` continuously caps them at $1.04\times 10^{-2}$ ($\Delta=0.50$), $1.02\times 10^{-2}$ ($\Delta=0.75$), $6.99\times 10^{-3}$ ($\Delta=1.50$), and $6.81\times 10^{-3}$ ($\Delta=2.00$).
- **With `2605.15749` O4a (QCD `TH_NL_QCD`, 99.7% CL):** Shifting $\Delta = 0.50, 0.75, 1.00$ to lower masses automatically brings them well below additive microlensing (`ML_sum` $= 0.386, 0.470, 0.866 \le 1$, alongside $\Delta=0.10$ at $0.545$). Only $\Delta = 1.50$ ($1.469$) and $\Delta = 2.00$ ($1.483$) exceed `ML_sum = 1`; enforcing `ML_sum <= 1` reduces them to $6.99\times 10^{-3}$ and $6.81\times 10^{-3}$ (both peaking at $m_{\rm pk}=0.24\,M_\odot$), lowering the overall 99.7% CL ceiling from $9.56\times 10^{-3}$ to $6.99\times 10^{-3}$.

*Why narrow $\Delta=0.10$–$0.25$ is more constrained in QCD than in RD:* At $(\Delta=0.10, \log_{10}k_*=6.97)$, $k_{\rm bin\,6}/k_* \simeq 0.803$ lies right next to the exact-RD destructive-interference zero $d=\sqrt{2/3}=0.8165$; the QCD kernel fills it in ($\Omega_{\rm QCD}/\Omega_{\rm RD} = 10.08$ at bin 6, $3.89$ at bin 7, $0.168$ at bin 10), degrading the fit to the low bin-6/bin-7 posteriors. At $\Delta \ge 0.50$, the smooth broad spectrum averages over the dip, and QCD instead lowers tension by $\approx 0.10$–$0.19\sigma$ relative to RD.

*Dominant constraint drivers at $\Delta = 0.50$ (`TH_NL_QCD`):* With `2605.15749` included, `LVK_O4a_2605` replaces `LIGO_pert` across $\log_{10}k_*\in[5.5, 6.5]$ (tightening $f_{\rm PBH}$ at $\log_{10}k_*=6.5$ from $7.25\times 10^{-3}$ to $7.1\times 10^{-4}$); `LVK_subO4a` governs near $\log_{10}k_*=7.0$; `OGLE20` governs for $\log_{10}k_*\in[7.5, 8.0]$; `OGLE_HC` governs for $\log_{10}k_*\in[8.5, 9.5]$.

### 3.3 Table 3: Systematic Variation Across All 11 PBH Collapse Prescriptions (QCD SIGW, Continuous 3D $\sigma$)

Each tension cell lists `$f_{\rm PBH}\le 1$ / obs (pre-O4a) / obs (+O4a)`. The final column gives the continuous 95.45% CL maximum $f_{\rm PBH}$ across all 7 widths (identical with and without `2605.15749` because all 95% CL survivors peak at $m_{\rm pk} \le 1.36\,M_\odot$ where `LVK_subsolar_O4a` governs).

| Prescription | $\Delta=0.10$ | $\Delta=0.25$ | $\Delta=0.50$ | $\Delta=1.00$ | $\Delta=2.00$ | $f_{\rm PBH}^{\max}$ 95% CL (any $\Delta$) |
|---|---:|---:|---:|---:|---:|---:|
| `TH_NL_QCD` (fid.) | 1.41 / 2.28 / 2.28 | 1.70 / 3.02 / 3.02 | 1.71 / 2.44 / 2.51 | 1.65 / 2.19 / 2.19 | 2.18 / 2.49 / 2.49 | $0$ |
| `TH_NL_RD` | 1.35 / 1.56 / 1.56 | 0.97 / 1.99 / 1.99 | 1.15 / 1.90 / 1.90 | 1.42 / 1.77 / 1.77 | 2.13 / 2.37 / 2.37 | $6.22\times 10^{-3}$ ($\Delta=1.00$)$^*$ |
| `TH_NL_QCD_HYK` | 1.35 / 1.74 / 1.74 | 1.15 / 2.30 / 2.30 | 1.28 / 2.05 / 2.05 | 1.49 / 1.84 / 1.84 | 2.14 / 2.39 / 2.39 | $4.58\times 10^{-3}$ ($\Delta=1.00$)$^\dagger$ |
| `TH_NL_QCD_K33` | 1.39 / 2.22 / 2.22 | 1.65 / 2.94 / 2.94 | 1.67 / 2.45 / 2.46 | 1.64 / 2.17 / 2.17 | 2.17 / 2.48 / 2.48 | $0$ |
| `TH_NL_QCD_soft` | 1.44 / 2.37 / 2.37 | 1.77 / 2.99 / 3.07 | 1.79 / 2.43 / 2.58 | 1.67 / 2.20 / 2.20 | 2.19 / 2.51 / 2.51 | $0$ |
| `TH_NL_QCD_055` | 2.23 / 3.51 / 3.51 | 2.59 / 3.17 / 3.26 | 1.92 / 2.51 / 2.61 | 1.54 / 1.95 / 1.95 | 2.03 / 2.27 / 2.27 | $3.52\times 10^{-3}$ ($\Delta=1.00$) |
| `TH_NL_QCD_045` | 4.48 / 4.92 / 5.32 | 3.82 / 4.07 / 4.17 | 2.70 / 3.07 / 3.31 | 2.71 / 3.17 / 3.34 | 3.01 / 3.53 / 3.53 | $0$ |
| `TH_LIN_QCD` | 4.31 / 4.73 / 5.06 | 3.65 / 4.04 / 4.10 | 2.73 / 3.18 / 3.39 | 2.93 / 3.36 / 3.56 | 3.26 / 3.76 / 3.78 | $0$ |
| `TH_NL_QCD_noT` | 3.36 / 4.19 / 4.32 | 3.19 / 3.49 / 3.76 | 2.71 / 3.25 / 3.37 | 4.67 / 5.86 / 5.96 | 3.20 / 3.62 / 3.62 | $0$ |
| `G_NL_QCD` | 2.67 / 3.70 / 3.70 | 3.14 / 3.52 / 3.52 | 2.26 / 2.68 / 2.68 | 1.80 / 2.32 / 2.32 | 2.33 / 2.72 / 2.72 | $0$ |
| `G_LIN_QCD` | 3.39 / 4.42 / 4.42 | 3.29 / 3.89 / 3.92 | 2.64 / 2.86 / 2.86 | 2.15 / 2.65 / 2.65 | 2.61 / 2.97 / 2.97 | $0$ |

*$^*$ `TH_NL_RD` survives at 95.45% CL for $\Delta = 0.10$ ($4.20\times 10^{-3}$), $0.25$ ($3.28\times 10^{-3}$), $0.50$ ($3.37\times 10^{-3}$), $0.75$ ($4.07\times 10^{-3}$), and $1.00$ ($6.22\times 10^{-3}$).*
*$^\dagger$ `TH_NL_QCD_HYK` survives at 95.45% CL for $\Delta = 0.10$ ($3.82\times 10^{-3}$), $0.75$ ($3.74\times 10^{-3}$), and $1.00$ ($4.58\times 10^{-3}$).*

**Halo-model & clustering-envelope sensitivity (`2610.30510`, QCD + `TH_NL_QCD` + O4a, continuous):** Strict OGLE-20yr changes tension by $0.000\sigma$ at $\Delta = 0.10$–$1.00$, $+0.012\sigma$ at $\Delta = 1.50$ ($2.30\sigma$), and $+0.070\sigma$ at $\Delta = 2.00$ ($2.57\sigma$). Weakening OGLE-HC by $3.44\times$ (benchmark) or $6.03\times$ (stress test, reflecting primordial clustering) and relaxed OGLE-20yr by $1.16\times$ (clustering) changes tension by $0.000\sigma$ at $\Delta = 0.10$–$1.50$ and $-0.011\sigma$ at $\Delta = 2.00$ ($2.48\sigma$). Even applying `OGLE20_strict × 6 + OGLE_HC × 6.03` (halo+stellar stress test on strict 20-yr) shifts tension by $0.000\sigma$ at $\Delta = 0.10$–$1.50$ and $-0.052\sigma$ at $\Delta = 2.00$ ($2.44\sigma$).

---

## 4. Validation Benchmarks & Convergence Tables

### 4.1 Independent Validation Benchmarks (`results_validation.json`)
1. **SM QCD thermal background:** Continuity-ODE rescaling factor `norm = 1.0032618975` vs `QCD-SIGW` reference `1.0032620737` (**abs diff $= 1.76\times 10^{-7}$**). Softening minima: $w_{\min} = 0.2323$ at $T=0.178\,\mathrm{GeV}$ ($M_H=2.62\,M_\odot$), $c_{s,\min}^2 = 0.2109$ at $T=0.152\,\mathrm{GeV}$ ($M_H=4.04\,M_\odot$), $\Phi_{\min}=0.6509$ at $M_H=3.82\,M_\odot$. Exact horizon mass agrees with Eq. (15) of `2306.17149` to $\approx 1\%$.
2. **Closed-form monochromatic RD limit** ($k_*=1.5\times 10^7\,\mathrm{Mpc}^{-1}, A=0.05$): At bin 8 ($d=0.667$), adaptive log-normal quadrature approaches `omega_gw_rd_mono` monotonically: ratio `0.9959` ($\Delta=0.05$) $\to$ `0.9995` ($\Delta=0.02$) $\to$ `0.9999` ($\Delta=0.01$). At bin 1 ($d\ll 1$), ratio `0.466` $\to$ `0.817` $\to$ `0.948`.
3. **Exact reproduction of `2609.29078` BPL model & shift:** At the published `chain_pta_bpl_{rd,qcd}` MAP points, our `omega_bpl` matches `omega_best` to **`2.83e-6` (RD)** and **`5.95e-6` (QCD)**; $\ln\mathcal{L}$ correlates with the published chain at $r = 0.869$ (RD) and $r = 0.829$ (QCD), with importance-reweighted posterior mean shift $\Delta\log_{10} A = -0.155$ (vs published median shift $-0.119$) and $\Delta\log_{10} k_* = -0.227$ (vs $-0.212$).
4. **Reproduction of `2306.17149` Gaussian RD overproduction tension:** For exact-RD SIGW + `TH_NL_QCD` PBHs ($f_{\rm PBH}\le 1$, 2D dof=2), we obtain $2.02\sigma$ ($\Delta=0.10$), $1.99\sigma$ ($\Delta=0.50$), $2.03\sigma$ ($\Delta=1.00$), matching the published $2\sigma$ Gaussian tension (`TH_NL_RD` gives $1.38\sigma$–$2.41\sigma$).
5. **PBH $\beta(M_H)$ Jacobian unit test & `2605.15749` log-normal moment test:** At $M_H=0.0938\,M_\odot$ (`TH_NL_QCD`, $A=0.05, k_*=3\times 10^7, \Delta=0.50$), mass-function integral $\int(d\beta/d\ln m)\,d\ln m = 1.077271\times 10^{-5}$ vs direct $\mathcal{C}_1$ quadrature $1.077268\times 10^{-5}$ (**rel err $= 2.28\times 10^{-6}$**). Synthetic log-normal ($m_c=2\,M_\odot, \sigma=0.6$) moment extraction reproduces exact $\langle m \rangle = m_c e^{-\sigma^2/2}$ and $\sigma$ to **`5.86e-14`**, and digitized `2605.15749` Fig. 1 vs Fig. 2 curves agree to $1$–$5\%$ in the high-mass ABH-free tail ($100$–$500\,M_\odot$) for $\sigma = 1.0, 1.5$.
6. **Feasibility, doubled-grid, and non-log-normal shape audits (`verify_revision.py`, `results_audit.json`):**
   - All 121 reported surviving continuous maxima across baseline, O4a, and alternative prescriptions independently pass `cset.eval_all(...)["pass_all"] == True` and $\Delta\chi^2_{3\rm D} \le \Delta\chi^2_{\rm cut}$.
   - Re-evaluating all 6 QCD `+O4a` surviving optima on the doubled PBH grid `(360, 440, 801)` shifts $f_{\rm PBH}$ by $-0.37\%$ to $-0.82\%$ and $\langle m \rangle$ by $< 0.03\%$; $\Delta=0.25$ remains excluded at 99.73% CL ($\Delta\chi^2_{3\rm D} = 14.215 > 14.156$, $3.01\sigma$).
   - Testing the log-normal $(\langle m \rangle, \sigma)$ mapping of `arXiv:2605.15749` directly via an inspiral-volume-weighted detectable early-binary merger-rate proxy ($\propto \mathcal{M}_c^{5/2}/[1+(M/60\,M_\odot)^3]$ times Eq. A.1 of `2605.15749` in $[0.6, 100]\,M_\odot$), the ratio $R_{\rm det}(\psi_{\rm actual})/R_{\rm det}(\psi_{\rm LN})$ between our actual QCD critical-collapse mass function and the matched log-normal is $1.009$ at $\Delta=0.50$ (the only width saturating `R_O4a = 1.000`, giving shape-adjusted $R_{\rm O4a,eff}=1.006$) and $1.05$–$1.18$ at $\Delta = 0.10, 0.75, 1.00, 1.50, 2.00$ (leaving $R_{\rm O4a,eff} \le 0.103 \ll 1$).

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

For the QCD table `(355, 14)` vs linearly interpolated `(709, 56)`, max relative difference is $2.6\times 10^{-3}$ to $7.0\times 10^{-3}$ across $\Delta\in[0.10, 2.00]$.

**Table 4b — PBH Mass-Function & Constraint Grid Convergence (`TH_NL_QCD`, $A=0.022, k_*=3\times 10^7, \Delta=0.50$):**

| Grid $(n_{M_H}, n_m, n_k)$ | $f_{\rm PBH}$ | $I_{\rm OGLE\_HC}$ | $I_{\rm OGLE20}$ | $I_{\rm EROS}$ | $R_{\rm O4a,2605}$ |
|---|---:|---:|---:|---:|---:|
| `(90, 110, 201)` | 0.96570 | 52.586 | 125.930 | 22.632 | 1.592 |
| **`(180, 220, 401)`** | **0.95923** | **52.242** | **125.097** | **22.480** | **1.581** |
| `(360, 440, 801)` | 0.95736 | 52.142 | 124.856 | 22.438 | 1.578 |

Change from relied `(180, 220, 401)` to doubled `(360, 440, 801)` is **0.195%** in $f_{\rm PBH}$, **0.19%** in all microlensing integrals, and **0.20%** in $R_{\rm O4a,2605}$.

---

## 5. Figures

- [fig1_pta_qcd_vs_rd.png](file://fig1_pta_qcd_vs_rd.png) — 68%/95% 2D PTA contours (exact RD vs QCD-crossover kernels) vs $f_{\rm PBH}=1$, baseline pre-`2605.15749` ML+LVK ceiling (dashed green), and full ML+LVK+O4a (`2605.15749`) upper bound (solid green) for $\Delta = 0.10, 0.50, 1.00, 2.00$, plus $A=0.05$ third-order flag.
- [fig2_map_shifts_vs_delta.png](file://fig2_map_shifts_vs_delta.png) — Inferred MAP $(\log_{10} A, \log_{10} k_*)$ vs $\Delta$ for RD vs QCD.
- [fig3_prescription_systematics.png](file://fig3_prescription_systematics.png) — Systematic spread of $f_{\rm PBH}=1$ curves across collapse prescriptions against QCD-kernel PTA 1/2/3$\sigma$ contours at $\Delta = 0.50$, showing how `arXiv:2605.15749` slices away the $1.4$–$5\,M_\odot$ bump near $\log_{10}k_* \simeq 6.5$–$6.8$.

---

## 6. Key Limitations & Weakest Step

1. **Second-order SIGW truncation (weakest step):** Our calculation is strictly second order in $\mathcal{P}_\zeta$ and Gaussian. Yet 64%–100% of the 95% CL PTA region has $A > 0.05$ (and 40%–90% has peak $\mathcal{P}_\zeta(k_*) > 0.1$), where third-order SIGW contributions (`arXiv:2312.14409`, `arXiv:2603.05191`) substantially alter the high-frequency tail and lower the required $A$. Extending third-order SIGWs to finite-width log-normal spectra *on the QCD-crossover background* remains open.
2. **Smooth parameterization of $\delta_c^{\rm QCD}(M_H)$:** Instead of direct 1D relativistic hydrodynamic simulations for each $(\Delta, M_H)$ pair, our fiducial `fmpu22` dip calibrates the shape against $w(M_H)$ and $\Phi(M_H)$ with peak depth $0.50/0.55 = 0.9091$ from `arXiv:2209.05959` Sec. II.3 (bracketed by `TH_NL_RD` and `TH_NL_QCD_HYK`). Mild sub-horizon transfer-function modification during the QCD crossover is also neglected (`2306.17149`, `2209.05959`).
3. **Log-normal $(\langle m \rangle, \sigma)$ mapping of `arXiv:2605.15749` & single-PTA dataset:** Applying `2605.15749` maps each QCD critical-collapse mass function onto its matched log-normal $(\langle m \rangle, \sigma)$ rather than running a full hierarchical GWTC-4.0 population likelihood per $(\Delta, k_*, A)$ (though $L^1$ shape differences are $0.05$–$0.21$ and Fig. 1, Fig. 2 SML/RS, and monochromatic $[0.6, 100]\,M_\odot$ EMF bounds agree across 6 of 7 widths and within $23\%$ at $\Delta=0.50$). Likewise, we fit NANOGrav 15-yr HD free-spectrum posteriors alone without EPTA/PPTA/IPTA or a simultaneous astrophysical SMBHB background (`2308.08546`, `2603.05191`).
4. **Gaussian assumption only:** Negative primordial non-Gaussianity ($f_{\rm NL} < 0$, e.g. curvaton models) is outside the stated Gaussian premise and can substantially suppress PBH formation (`2306.17149`).
