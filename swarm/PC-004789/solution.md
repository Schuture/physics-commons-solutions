# PC-004789: Joint Resolution of the Two-Population TeV Blazar Cascade Tension, Jet-Viewing Asymmetry, Self-Consistent LLD Plasma Cooling, and PSF-Immune Pair-Halo Discriminants

## Executive Summary & Scoped Claim

**Problem Scope & Verdict (`partial`):** We address the theoretical and phenomenological tension among (i) **Population I** extreme-HBL (EHBL) GeV cascade upper limits (Aharonian et al. 2023; Blunier, Neronov & Semikoz 2026), (ii) **Population II** tentative pair-halo detections—the $3.8\text{–}4.4\sigma$ jet-aligned $>30\,\mathrm{GeV}$ stacked halo around 21 VLBA HBLs (Zhang, Chen & Errando 2026, $B_0 = 2.8\times 10^{-16}\,\mathrm{G}$ at $\lambda_B=1\,\mathrm{Mpc}$, $\theta_{\rm FWHM}=1^\circ, \theta_v=0.5^\circ$) and the disputed $5\sigma$ Mrk 501 GeV halo (Sotomayor Webar, Abed & Horns 2026, $B_{\rm rms}=1.5\,\mathrm{fG}, \ell_C=10\,\mathrm{kpc}, t_{\rm dc}\ge 45\,\mathrm{kyr}$ vs. Blunier et al. 2026 pulsar-PSF re-analysis)—and (iii) **linear Landau damping (LLD)–enhanced pair-beam plasma cooling** (Alawashra et al. 2025; Alawashra & Pohl 2026). Using a converged, offline, deterministic 3D multi-generation relativistic cascade Monte Carlo calibrated to official Saldana-Lopez et al. (2021) / Domínguez et al. (2011) / Franceschini & Rodighiero (2017) EBL tables, exact QED Breit-Wheeler and Klein-Nishina kernels, exact 3D off-axis jet projection, and self-consistent distance-, luminosity-, and momentum-dependent LLD plasma cooling with Alawashra & Pohl (2022) IGMF quenching, we validate the cascade transport engine directly against Blunier et al. (2026, CRbeam/CRPropa Figs. 1, 2, A.1), Aharonian et al. (2023, Fig. 3), and Zhang et al. (2026, Table 1), while explicitly labeling all **absolute Pop I bounds, Pop I+II compatibility windows, and threshold-based plasma $\xi_{\rm LLD}$ limits** as **summary-SED proxy estimates (not validated against raw-photon 2D Fermi-LAT Pass 8 likelihood fits)**. Within this coupled transport model we establish **four quantitative results**:

1. **Refutation of Off-Axis Viewing Relaxation & Separation of Collimation vs. Misalignment (Section A):** Narrowing the blazar jet from Aharonian et al. (2023)'s $\theta_{\rm jet}=6^\circ$ top-hat (`A23_tophat6_thv0`) to a MOJAVE-like $1^\circ$ FWHM Gaussian (`Gauss_FWHM1_thv0`, $\theta_v=0^\circ$) relaxes steady-state ($t_{\rm act}=10^7\,\mathrm{yr}$) Pop I PSF-68% proxy bounds $B_{\min}(R_{\inf}=0.5)$ by **$2.4\text{–}3.6\times$** (`1ES 0229+200`: $5.24\to 2.17\times 10^{-15}\,\mathrm{G}$; `1ES 0502+675`: $8.27\to 2.29\times 10^{-15}\,\mathrm{G}$; `1ES 1101-232`: $2.75\to 0.96\times 10^{-15}\,\mathrm{G}$; and **$5.7\text{–}5.9\times$** inside a $3^\circ$ ROI). However, **contrary to Zhang, Chen & Errando (2026, Sec. 6)'s conjecture, tilting off-axis ($\theta_v > 0$) monotonically *tightens*—never relaxes—the Pop I spectral bound**, because fixing the line-of-sight primary normalization boosts the intrinsic on-axis jet core by $\exp(+\theta_v^2/2\sigma_j^2)$, sweeping deflected core pairs into the observer's beam. On a refined field grid averaged over **8 independent magnetic-field/MC realizations** per $B$ point around the $R_{\inf}=0.5$ crossing ($t_{\rm act}=10^7\,\mathrm{yr}$, PSF-68% proxy), moving $\theta_v$ from $0^\circ$ to $0.5^\circ$ (`Gauss_FWHM1_thv0` $\to$ `Z26_FWHM1_thv0p5`) increases $B_{\min}$ in **all 8/8 realizations for every source**:
   - `1ES 0229+200`: $(2.16 \pm 0.04) \to (2.76 \pm 0.12)\times 10^{-15}\,\mathrm{G}$, per-seed shift **$+28.1 \pm 7.2\%$** (SEM $2.5\%$, range $+17.5\%$ to $+36.9\%$; mean-curve shift **$+28.1\%$**; inside $3^\circ$ ROI: **$+48.1 \pm 5.7\%$**, mean-curve $+47.3\%$);
   - `1ES 0502+675`: $(2.28 \pm 0.17) \to (3.19 \pm 0.16)\times 10^{-15}\,\mathrm{G}$, per-seed shift **$+40.4 \pm 11.3\%$** (SEM $4.0\%$, range $+26.8\%$ to $+60.6\%$; mean-curve shift **$+40.7\%$**; inside $3^\circ$ ROI: **$+53.8 \pm 10.1\%$**, mean-curve $+52.9\%$);
   - `1ES 1101-232`: $(9.57 \pm 0.45)\times 10^{-16} \to (1.28 \pm 0.07)\times 10^{-15}\,\mathrm{G}$, per-seed shift **$+33.7 \pm 10.1\%$** (SEM $3.6\%$, range $+22.5\%$ to $+56.8\%$; mean-curve shift **$+33.9\%$**; inside $3^\circ$ ROI: **$+56.0 \pm 11.8\%$**, mean-curve $+55.2\%$).
   At $\theta_v=1.0^\circ$, the PSF-68% proxy bound jumps **$4.9\text{–}5.5\times$** to $1.06\times 10^{-14}$, $1.26\times 10^{-14}$, and $5.32\times 10^{-15}\,\mathrm{G}$. At $B_0=2.8\times 10^{-16}\,\mathrm{G}$ ($\lambda_B=1\,\mathrm{Mpc}, t_{\rm act}=10^7\,\mathrm{yr}$), `1ES 0502+675` still overshoots $100\%$ of observed Fermi-LAT flux ($R_{\inf}=2.379$; conservative Blunier cutoff rollback $R_{\rm cons}=1.334$).
2. **Candidate Joint Pop I + Pop II Proxy Compatibility Windows via Fast $>30\,\mathrm{GeV}$ Halo Saturation or Small-Scale IGMF (Section A; proxy-level, unvalidated against 2D likelihoods):** For the top three Pop II stacked-TS drivers (`Mrk 421`, `1ES 2344+514`, `PKS 2155-304`) at $B_0=2.8\times 10^{-16}\,\mathrm{G}$, the $>30\,\mathrm{GeV}$ halo **saturates by $t_{\rm act} \approx 10^4\,\mathrm{yr}$** ($79\text{–}89\%$ of $f^{\rm LE}_5$ by $10^3\,\mathrm{yr}$, $96\text{–}100\%$ by $10^4\,\mathrm{yr}$; $A_{\rm ann}$ reaches $59\text{–}93\%$ by $10^4\,\mathrm{yr}$ and $94\text{–}100\%$ by $45\,\mathrm{kyr}$). Under summary-SED proxies (pending photon-level 2D Fermi-LAT likelihood validation), this opens two candidate compatibility regimes:
   - **Window 1 (Coherent $\lambda_B \sim 1\,\mathrm{Mpc}$, Finite Activity — insensitive to PSF vs. $3^\circ$ ROI):** $B_0 \approx (2.8\text{–}8.9)\times 10^{-16}\,\mathrm{G}$ with $t_{\rm act} \approx 10^3\text{–}3\times 10^4\,\mathrm{yr}$ (at $B_0=7.1\times 10^{-16}\,\mathrm{G}$, `Z26_FWHM1_thv0p5`, $t_{\rm act}=10^4\,\mathrm{yr}$ gives $R_{\rm cons}^{\rm PSF}=0.468, 0.539, 0.294$ and $R_{\rm cons}^{\rm ROI3^\circ}=0.488, 0.541, 0.300$ for `0229`, `0502`, `1101`, with $R_{\inf}^{\rm PSF}=0.877, 1.049, 0.584$).
   - **Window 2 (Small-Scale Diffusive IGMF, Steady State — tentative, sensitive to extended halo outside $\theta_{68}$):** $B_{\rm rms} \approx 1.5\,\mathrm{fG}$, $\lambda_B \approx 10\,\mathrm{kpc}$ (matching Sotomayor Webar+2026's Mrk 501 fit) doubles the $>30\,\mathrm{GeV}$ Pop II jet-aligned dipole ($A_{\rm ann}=+0.0206, +0.0211, +0.0267$ vs. $+0.0100, +0.0100, +0.0125$ at $2.8\times 10^{-16}\,\mathrm{G}, 1\,\mathrm{Mpc}$). For steady-state $10^7\,\mathrm{yr}$ Pop I (`Z26_FWHM1_thv0p5`), PSF-68% conservative ratios drop to $R_{\rm cons}^{\rm PSF}=0.518, 0.649, 0.365$ ($R_{\inf}^{\rm PSF}=0.862, 1.299, 0.694$), **but** including the extended halo inside a $3^\circ$ ROI raises them to **$R_{\rm cons}^{\rm ROI3^\circ}=0.853, 0.786, 0.554$** ($R_{\inf}^{\rm ROI3^\circ}=1.174, 1.515, 0.977$), showing that a full 2D spatial-spectral likelihood fit will constrain Window 2 substantially more strictly than PSF-68% cuts alone.
3. **Self-Consistent LLD Plasma Cooling Cannot Alone Replace IGMF at Fiducial Normalization & Is Quenched Above $B_0 \sim 10^{-18}\,\mathrm{G}$ (Section B):** Across 5 luminosity-ordered blazars spanning $188\times$ in $L_{\rm iso}(>0.5\,\mathrm{TeV})$ (`Mrk 501` $0.23\,L_{0229}$ to `1ES 0502+675` $42.92\,L_{0229}$) with nonlinear beam-depletion feedback at $B=0$ and fiducial Alawashra et al. (2025) normalization ($\xi_{\rm LLD}=1$), low-to-moderate luminosity blazars suffer only $3\text{–}36\%$ cascade suppression ($S_{1\text{–}3\,\mathrm{GeV}}=0.642\text{–}0.956$, $S_{30\text{–}100\,\mathrm{GeV}}=0.917\text{–}0.975$ across $q=0,1,2$; spectrum-weighted plasma absorption $2.99\text{–}21.03\%$), whereas hyper-luminous `1ES 0502+675` reaches $55\%$ low-energy suppression under constant drag ($q=2$: $S_{1\text{–}3}=0.450, S_{30\text{–}100}=0.757$, plasma absorption $9.73\% / 19.35\% / 33.15\%$). At $B=0$ (where angular spread vanishes identically, so $\mathrm{PSF68}=\mathrm{ROI3^\circ}=\mathrm{Total}$), fiducial LLD ($\xi_{\rm LLD}=1$) leaves high-$B$ proxy ratios $R_{\max}=3.515, 3.212, 2.605$ (`1ES 0229+200`) and $5.172, 4.205, 2.710$ (`1ES 0502+675`), and even under Blunier et al.'s conservative $B_{\min}$ rollback spectrum still leaves $R_{\max}=2.81, 2.56, 2.08$ (`0229`) and $3.48, 2.82, 1.78$ (`0502`); pushing to the proxy $R_{\max}\le 1.0$ threshold requires $\xi_{\rm LLD}\gtrsim 10\text{–}30\times$ (labeled as a proxy/model-dependent threshold, unvalidated against first-principles kinetic simulations or full joint Fermi-LAT+IACT spectral refits). Under a smooth Gaussian IGMF-quenching ansatz parameterized by Alawashra & Pohl (2022, Eq. 13) and Alawashra et al. (2025, Fig. 3), spectrum-weighted `1ES 0229` plasma absorption drops from $7.70\%$ ($B=0$) to $2.59\%$ ($10^{-19}\,\mathrm{G}$), $0.001\%$ ($10^{-18}\,\mathrm{G}$), and **$0.00\%$ for all $B_0 \ge 10^{-17}\,\mathrm{G}$** at $\lambda_B=1\,\mathrm{Mpc}$ ($7.70\%\to 7.58\%\to 1.22\%\to 0.00\%$ at $\lambda_B=10\,\mathrm{kpc}$); even an unquenched upper envelope stays flat at $7.6\text{–}7.8\%$.
4. **PSF-Immune Odd-Parity Jet Dipole $A_{\rm jet}(E)$ Breaks All Model Degeneracies (Section C):** Because symmetric PSF systematics (such as the Pass 8 vs. pulsar-PSF dispute of Blunier et al. 2026) vanish identically under odd-parity jet/anti-jet subtraction ($A_{\rm jet}\equiv 0$ to machine precision $1.16\times 10^{-20}$ for $\theta_v=0^\circ$ or $B=0$), measuring the energy-resolved dipole $A_{\rm ann}(E)$ across GRAINE ($3\,\mathrm{GeV}$), Fermi-LAT ($30\text{–}300\,\mathrm{GeV}$), and CTAO ($100\,\mathrm{GeV}$) cleanly separates pure plasma cooling ($A_{\rm ann}\equiv 0$), coherent $2.8\times 10^{-16}\,\mathrm{G}$ IGMF (e.g., `1ES 0229`: $A_{\rm ann}=+0.0655$ [$+0.06545$] Fermi $30\text{–}100$, $+0.0428$ CTAO $100$), finite $30\,\mathrm{kyr}$ activity ($+0.0501$, $+0.0308$), small-scale $1.5\,\mathrm{fG}/10\,\mathrm{kpc}$ IGMF ($+0.1231$, $+0.0685$, high $f_{\rm halo}=0.494$), and strong $10^{-14}\,\mathrm{G}$ coherent IGMF ($+0.1045$, $+0.0786$, suppressed $f_{\rm halo}=0.210$).

**What Remains Open:** First-principles 3D kinetic/wave-kinetic simulations of LLD-damped beam instabilities over $R=1\text{–}100\,\mathrm{Mpc}$ in inhomogeneous cosmic voids, raw photon-level 2D spatial-spectral Fermi-LAT Pass 8 likelihood fits over the full 21-HBL + 7-EHBL samples (including the Mrk 501 pulsar-PSF dispute and exact validation of absolute Pop I bounds and Windows 1–2), and empirical CTAO/GRAINE detection of $A_{\rm jet}(E)$ remain open; accordingly, the verdict is **`partial`**.

---

## 1. Exact Reproduction Command & Artifact Manifest

All calculations are 100% offline, deterministic (fixed PRNG seeds), and run cleanly from inside this folder (`PC4789_WORKERS=1` or `2` produce bit-for-bit identical results; runtime `2112.9 s` = `35m 13s` on 2 CPU cores):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  PC4789_WORKERS=2 python3 -u run_all.py
```

| File | Role |
|---|---|
| `run_all.py` | Master runner executing Sections 0, A, B, C, D (bit-for-bit deterministic for 1 or 2 workers) and serializing `results_summary.json` |
| `ebl_tables_z0p5.npz` | Compact cached optical depths $\tau_{\gamma\gamma}(E, z\le 0.5)$ for Saldana-Lopez+21, Domínguez+11, Franceschini+17 (`me-manu/ebltable`) |
| `ebl_data.py` | Exact bilinear EBL $\tau_{\gamma\gamma}$, exact QED Breit-Wheeler pair-sharing CDF, exact Klein-Nishina CMB IC kernel with ELMAG hard/soft split (`E_split=0.45 GeV` in `run_all.py`; class default `0.25 GeV`) |
| `data_tables.py` | Verbatim published tables & benchmark curves from Aharonian+23 (`2306.05132`), Blunier+26 (`2506.22285`, `2602.14764`), Zhang+26 (`2604.19916`), Sotomayor Webar+26 (`2509.11996`), HAWC+22, Alawashra+25 (`2507.02423`) |
| `cascade_mc.py` | Numba-JIT 3D multi-generation cascade (`b_evol=True` flux-conserving $B(z)=B_0(1+z)^2$ default; optional `b_evol=False` diagnostic) + self-consistent LLD cooling + exact 3D jet projection (`project_cascade_jet_observables` and exact single-pass `project_cascade_multi_t_2spec`, verified to `1.04e-14`) + exact analytical-$x$ (`erf`/`erfc`) & folded Gauss-Legendre-$y$ 2D PSF-convolved dipole (`compute_psf_convolved_dipole`, single-pass `compute_psf_convolved_dipole_multi_t`, and independent 2D polar verifier `compute_psf_convolved_dipole_polar2d`) |
| `analysis_populations.py` | Full Section 0–D validation, refined multi-seed Section A, Aharonian+23 scale decomposition, Section B–D pipelines (including Section D3b PSF integration convergence & 2D polar cross-check) |
| `verify_tables.py` | Standalone audit script verifying all benchmark/convergence invariants (including PSF quadrature convergence and 2D polar cross-check), 36-condition threshold/spectrum/aperture invariance, paired 8-seed $t$-tests, and optional live 3-EBL shift check (`--ebl-check`) |
| `results_summary.json` | Complete machine-readable numerical outputs synchronized verbatim with every table below |

---

## 2. Physical & Mathematical Formulation

### 2.1 Multi-Generation 3D Relativistic Cascade Transport (`ebl_data.py`, `cascade_mc.py`)
We adopt Planck 2015 / CRPropa / Aharonian et al. (2023) flat $\Lambda\mathrm{CDM}$ cosmology ($H_0 = 67.3\,\mathrm{km\,s^{-1}\,Mpc^{-1}}, \Omega_m = 0.315, \Omega_\Lambda = 0.685$) and track 3D comoving coordinates $\mathbf{r}(s)$, unit direction $\hat{\mathbf{u}}$, and cancellation-free excess propagation path $\Delta\ell_{\rm ex} = \int (1 - \hat{\mathbf{u}}\cdot\hat{\mathbf{n}}_{\rm init})\,ds$ (exact FLRW observer time delay $\Delta t_{\rm obs} = \Delta\ell_{\rm com}/c$).
1. **EBL Pair Production ($\gamma\gamma \to e^+e^-$):** Photons of observed energy $E_0$ emitted at $z_s$ sample absorption redshift $z_{\rm abs}$ from the exact optical depth table $\tau_{\gamma\gamma}(E_0, z_s) - \tau_{\gamma\gamma}(E_0, z_{\rm abs})$ (default: Saldana-Lopez et al. 2021; bracketed against Domínguez et al. 2011 and Franceschini & Rodighiero 2017). The $e^\pm$ energy fraction $x_e = E_e/E_\gamma$ is sampled from the exact angle-averaged QED Breit-Wheeler distribution integrated over the comoving Saldana-Lopez (2021) EBL photon spectrum.
2. **Klein-Nishina CMB Inverse Compton with Exact ELMAG Hard/Soft Split:** At local redshift $z$, CMB temperature $T(z) = T_0(1+z)$ ($T_0=2.7255\,\mathrm{K}$). The exact Jones/Blumenthal-Gould KN differential rate is integrated over the Planck blackbody and split at $E_{\rm split} = 0.45\,\mathrm{GeV}$ (`E_split_tev=0.00045` in `run_all.py`; class default `0.25 GeV`) into continuous sub-threshold energy loss and discrete hard IC events ($E_\gamma \ge E_{\rm split}$) sampled from the exact 2D quantile table ($<0.20\%$ accuracy on $\lambda_{\rm IC}$ and $D_e$, zero dropped particles `n_dropped == 0`).
3. **3D Turbulent Cell-Wise IGMF:** Space is tiled into cubic coherence cells of comoving side $\lambda_B$ with independent isotropic magnetic field vectors of magnitude $B_0$ (deterministic 3D integer hash) evolving as $B_{\rm prop}(z) = B_0(1+z)^2$ (`b_evol=True` default; `b_evol=False` supported for direct comparison to CRPropa setups without `MagneticFieldEvolution`). Charged $e^\pm$ advance via exact leapfrog Rodrigues rotation with adaptive step $\Delta s \le \min(f_{\rm step} D_e, 4 f_{\rm step} r_L, \Delta s_{\rm cell\text{-}face})$ (`f_step = 0.05` production; converged to `0.02` in Section D2), plus exact early termination once monotonic excess path exceeds $\Delta t_{\rm obs} > 1.5\times 10^8\,\mathrm{yr}$.
4. **Exact 3D Off-Axis Jet Projection & PSF-Convolved Odd-Parity Dipole (`cascade_mc.py`):** Exploiting statistical rotational symmetry of isotropic turbulent IGMF around a pencil beam emitted along $\hat{\mathbf{z}}$, each escaping cascade photon arriving at observer sphere radius $D_C(z_s)$ with hit angle $\theta_{\rm hit}$ and arrival sky components $(\theta_1, \theta_2)$ is analytically projected onto an arbitrary jet profile—top-hat half-angle $\theta_{\rm half}$ or 2D Gaussian $\propto \exp(-\vartheta^2 / 2\sigma_j^2)$ ($\sigma_j = \mathrm{FWHM}/2.3548$)—viewed at arbitrary off-axis angle $\theta_v$ via $n_\psi$-point azimuthal quadrature (`n_psi = 48–64` production; analytically exact `n_psi = 1` at $\theta_v = 0^\circ$; converged to $<10^{-11}\%$ vs. `128` in Section D3). Weights are normalized to the observer's line-of-sight primary flux ($I_v = \exp(-\theta_v^2/2\sigma_j^2)$ for Gaussian jets), capturing the exact **geometric off-axis cascade enhancement factor** when the brighter jet core ($\vartheta < \theta_v$) scatters pairs into the line of sight. The 2D Gaussian PSF-convolved jet/anti-jet dipole asymmetry,
   $$A_{\rm jet} = \frac{N(x_{\rm jet} > 0) - N(x_{\rm jet} < 0)}{N(x_{\rm jet} > 0) + N(x_{\rm jet} < 0)},$$
   is evaluated over both the full ROI (`A_jet_full`) and the core-masked annulus (`A_jet_annulus`) by integrating $x = \Theta_\parallel$ analytically via $\operatorname{erf}/\operatorname{erfc}$ over the exact circular chord boundaries $\pm\sqrt{R^2 - y^2}$ and integrating $y$ via smooth folded trigonometric Gauss-Legendre quadrature split cleanly at $|y| = r_{\rm inner}$ and $|y| = r_{\rm ROI}$ (default `nq_mid = 12`, `nq_cap = 24`; converged to $< 10^{-15}$ on Fermi-LAT/CTAO and $< 10^{-12}$ on GRAINE, and verified to $4.91\times 10^{-15}$ against independent direct 2D polar Gauss-Legendre integration in Section 7, Table D3b).

### 2.2 Self-Consistent LLD Plasma Cooling & IGMF Quenching (`data_tables.py`, `cascade_mc.py`)
Following Alawashra et al. (2025, `2507.02423`, Figs. 3 & 5, Sec. 5), we calibrate the baseline ratio of electrostatic LLD-enhanced plasma cooling rate to IC cooling rate, $\eta_{\rm base}(R, L_{\rm iso})$, against their 7 published distance points ($R = 5\text{–}125\,\mathrm{Mpc}$: $\eta = 21.0\% \to 3.2\%$) and 3 luminosity points ($1, \sqrt{10}, 10\times L_{0229}$: $\eta = 6.5\%, 10.0\%, 14.8\%$ at $R=50\,\mathrm{Mpc}$):
$$\eta_{\rm base}(R, L_{\rm iso}) = \xi_{\rm LLD}\,\eta_{50}\left(\frac{R + R_0}{50\,\mathrm{Mpc} + R_0}\right)^{-\alpha_R}\left(\frac{L_{\rm iso}}{L_{0229}}\right)^{\alpha_L},$$
with $\eta_{50} = 0.06472$, $R_0 = 10.08\,\mathrm{Mpc}$, $\alpha_R = 0.8503$ (max rel. residual **$2.42\%$**), and $\alpha_L = 0.3573$ (max rel. residual **$1.92\%$**). Local nonlinear beam-depletion feedback solves $\eta_{\rm sc}(1 + \eta_{\rm sc})^{\alpha_L} = \eta_{\rm base}$ at each step; momentum scaling uses $(\gamma/\gamma_{\rm piv})^{-q}$ with $\gamma_{\rm piv} = 3.5\times 10^6$ for $q=0,1,2$; and IGMF beam-broadening quenching uses $\mathcal{Q}_B = \exp[-(\theta_B/\Delta\theta_{\rm inst})^2]$ parameterized by Alawashra & Pohl (2022, Eq. 13) and Alawashra et al. (2025, Fig. 3). Plasma energy $\Delta E_{\rm pl}$ is explicitly subtracted at every step and accumulated per primary so all reported plasma energy fractions are **exact spectrum-weighted averages**.

---

## 3. Section 0: Limiting Cases & Absolute-Scale Code Benchmarks

All limiting-case checks and four independent published code benchmarks (Blunier+2026 CRbeam/CRPropa Figs. A.1, 1, 2; Aharonian+2023 CRPropa Fig. 3; Zhang+2026 CRPropa 3.2 Table 1) validate the transport engine's absolute cascade normalization:

| Validation Check | Computed Result (`results_summary.json`) | Expected / Published Target | Verdict |
|---|---|---|---|
| **0.1 Alawashra+25 Fit** (`2507.02423` Fig. 5) | $\eta_{50}=0.0647, R_0=10.08\,\mathrm{Mpc}, \alpha_R=0.850, \alpha_L=0.357$ | Max rel. err $2.42\%$ ($R$), $1.92\%$ ($L$) | **PASS** |
| **0.2 Energy Conservation** ($B=0$) | $\xi=0$: err **`0.151%`**; $\xi=1$: err **`0.196%`** (plasma absorbed `7.26%`) | $<1\%$ bolometric conservation | **PASS** |
| **0.3 NS09 Scaling Laws** ($10\text{–}30\,\mathrm{GeV}$) | Coherent $3\times B$: $\theta$ **`2.95`**, $\Delta t$ **`9.19`**; Diffusive $5\,\mathrm{kpc}$ ($3\times B$): $\theta$ **`2.99`**, $\Delta t$ **`8.62`**; $5\to 20\,\mathrm{kpc}$ ($4\times\lambda_B$): $\theta$ **`1.85`** | Coherent: $3.0, 9.0$; Diffusive: $3.0, 9.0$; $4\times\lambda_B$: $2.0$ | **PASS** |
| **0.4 Dipole Parity Symmetry** | $\theta_v = 0^\circ$: $A_{\rm full} = +1.35\times 10^{-20}, A_{\rm ann} = -1.16\times 10^{-20}$; $\theta_v = 0.5^\circ$: $A_{\rm full}=+0.0211, A_{\rm ann}=+0.0359$ | Exact $0$ at $\theta_v=0^\circ$; $>0$ for $\theta_v > 0^\circ$ | **PASS** |

### 3.1 Benchmark 0.5a — Absolute-Scale Validation Against Blunier et al. (2026) (`CRbeam`/`CRPropa`) and Aharonian et al. (2023) (`CRPropa 3.1.6`)

Our initial submission showed an apparent mismatch on Benchmark 0.5a (`1ES 0229+200, B = 3.2×10^-16 G, T = 10 yr`): our Saldana-Lopez run sat $1.7\text{–}2.0\times$ above Blunier et al. (2026) Fig. A.1 (`CRbeam`), while our Domínguez run sat at $0.66\times$ of Aharonian et al. (2023). Re-examining both papers and Aharonian et al.'s public `me-manu/simCRPropa` code cleanly resolves both differences:

1. **Why the original Saldana-Lopez run exceeded `CRbeam` by $1.7\text{–}2.0\times$ (apples-to-oranges setup removed):**
   - Original `analysis_populations.py` fed Blunier+2026's high-$B$ spectrum (`2.19e-12, Gamma=1.60, Ecut=10.72 TeV`) instead of the common Fig. A.1 spectrum (`2.160e-12, Gamma=1.633, Ecut=8.865 TeV`, Aharonian+2023 Table 4 at $\log_{10}B=-15.5, T=10\,\mathrm{yr}$), inflating the peak by $1.43\times$.
   - Blunier+2026 Sec. 3 explicitly computes the **time-averaged** secondary flux over $[0, T]$ after a step switch-on, $\langle F\rangle_{[0,T]} = \int_0^T (1 - \Delta t/T)\,f(\Delta t)\,d\Delta t$, rather than the end-of-window instantaneous flux $\int_0^T f(\Delta t)\,d\Delta t$ (step cutoff, which is $1.27\text{–}1.48\times$ higher at $10\text{–}200\,\mathrm{GeV}$).
   - Once both exact definitions are matched (`S21_HESSm15p5_TimeAvg`, 5-seed average), **our engine reproduces Blunier+2026's `CRbeam` Fig. A.1 curve to `0.92–1.21×` across `10–200 GeV`** (and `0.99×` at `100 GeV`), as shown in Table 0a below!

**Table 0a — Benchmark 0.5a1: `1ES 0229+200` Secondary SED $E^2 dN/dE$ [$\mathrm{TeV\,cm^{-2}\,s^{-1}}$] at $B = 3.16\times 10^{-16}\,\mathrm{G}, T = 10\,\mathrm{yr}$ (5-Seed Average):**

| Model / Published Curve | $10\,\mathrm{GeV}$ | $30\,\mathrm{GeV}$ | $100\,\mathrm{GeV}$ | $191\text{–}200\,\mathrm{GeV}$ | $435\text{–}500\,\mathrm{GeV}$ | Ratio to CRbeam (`10, 30, 100, 200 GeV`) |
|---|---:|---:|---:|---:|---:|---|
| **Published CRbeam** (Blunier+26 Fig. A.1) | `2.20e-14` | `6.20e-14` | `1.35e-13` | `1.60e-13` | `8.00e-14` | `1.00, 1.00, 1.00, 1.00` |
| **`S21_HESSm15p5_TimeAvg`** (matched spec + $1-\Delta t/T$) | **`2.66e-14`** | **`6.57e-14`** | **`1.33e-13`** | **`1.47e-13`** | **`1.02e-13`** | **`1.21, 1.06, 0.99, 0.92`** |
| `S21_HESSm15p5_Step` (matched spec, step $\Delta t \le T$) | `3.94e-14` | `9.33e-14` | `1.79e-13` | `1.87e-13` | `1.24e-13` | `1.79, 1.51, 1.32, 1.17` |
| `D11_HESSm15p5_Step` (Domínguez 11, matched spec, step) | `3.93e-14` | `9.23e-14` | `1.75e-13` | `1.85e-13` | `1.22e-13` | `1.79, 1.49, 1.29, 1.16` |
| `D11_HESSm15p5_NoEvol_Step` (same, constant $B_0$, no $(1+z)^2$) | `4.67e-14` | `1.13e-13` | `2.01e-13` | `2.08e-13` | `1.35e-13` | `2.12, 1.82, 1.49, 1.30` |
| `S21_BlunierHighB_Step_orig` (previous mismatched setup) | `4.49e-14` | `1.18e-13` | `2.42e-13` | `2.68e-13` | `1.86e-13` | `2.04, 1.91, 1.79, 1.68` |
| **Published Aharonian+23** (Slide 28 / Fig. A.1) | `5.50e-14` | `1.40e-13` | `2.70e-13` | `3.00e-13` | `1.60e-13` | `2.50, 2.26, 2.00, 1.88` |

2. **Why `D11_HESSm15p5_Step` sits at $0.62\text{–}0.72\times$ of Aharonian+2023's $T=10\,\mathrm{yr}$ Slide 28 curve (and matches Aharonian+2023 Fig. 3 directly):**
   - For identical spectra and step cutoff, `S21` and `D11` agree within $1\text{–}2\%$ (`1.87e-13` vs. `1.85e-13`). Blunier et al. (2026, Appendix A & Fig. A.1) *themselves* demonstrated that **both** `CRbeam` and `CRPropa` sit up to $2\times$ below Aharonian et al. (2023)'s $T=10\,\mathrm{yr}$ curve (extracted from M. Meyer's 2025 Slide 28) for the same parameters.
   - Inspecting Aharonian et al.'s public `me-manu/simCRPropa` wrapper reveals two concrete differences vs. standard flux-conserving cell simulations: (i) `_create_bfield` omits `MagneticFieldEvolution`, leaving constant physical $B_0$ instead of $B_0(1+z)^2$ (`D11_HESSm15p5_NoEvol_Step` rises to `2.08e-13`, i.e., $0.69\text{–}0.85\times$ of Aharonian+2023), and (ii) in cell mode, `initRandomField` places vectors of amplitude $B_0$ on `Grid3f` vertices passed to CRPropa3's `MagneticFieldGrid` whose default trilinear interpolation reduces the cell-averaged RMS field to $\sqrt{(2/3)^3}B_0 \approx 0.544\,B_0$. However, because our direct check on **Aharonian+2023 Fig. 3** ($10^4\,\mathrm{yr}$, Table 0b below) matches Aharonian+2023 to **$0.90\text{–}0.96\times$** with $B(z)=B_0(1+z)^2$ and **$0.96\text{–}1.03\times$** with `no_B_evol` (without any $0.544$ factor), the remaining $\sim 30\%$ offset on the single $T=10\,\mathrm{yr}$ Slide 28 curve reflects the same unresolved $10\,\mathrm{yr}$ convention difference noted by Blunier et al. (2026) Appendix A rather than a transport-scale error in our engine.

3. **Additional Multi-Source Absolute-Scale Benchmarks (Table 0b — Blunier+2026 Figs. 1 & 2 at $T=16\,\mathrm{yr}$ and Aharonian+2023 Fig. 3 at $T=10^4\,\mathrm{yr}$, 3-Seed Averages):**

| Benchmark (3-Seed Avg) | $1.73\,\mathrm{GeV}$ | $5.48\,\mathrm{GeV}$ | $17.3\,\mathrm{GeV}$ | $54.8\,\mathrm{GeV}$ | $173\,\mathrm{GeV}$ | Sim / Published Ratio |
|---|---:|---:|---:|---:|---:|---|
| **Blunier+26 Fig. 2: `1ES 0229+200`** ($B=5\times 10^{-18}\,\mathrm{G}, 16\,\mathrm{yr}$) | `1.73e-13` | `3.28e-13` | `4.04e-13` | `3.45e-13` | `2.21e-13` | **`0.91, 0.94, 0.99, 1.02, 1.00`** |
| **Blunier+26 Fig. 1: `1ES 0502+675`** ($B=2.1\times 10^{-17}\,\mathrm{G}, 16\,\mathrm{yr}$) | `5.77e-13` | `9.63e-13` | `1.06e-12` | `7.57e-13` | `3.50e-13` | **`0.86, 0.96, 1.01, 1.01, 1.00`** |
| **Blunier+26 Fig. 2: `1ES 1101-232`** ($B=6\times 10^{-18}\,\mathrm{G}, 16\,\mathrm{yr}$) | `2.23e-13` | `3.43e-13` | `3.45e-13` | `2.38e-13` | `1.31e-13` | **`1.01, 0.95, 0.93, 0.92, 0.87`** |
| **Aharonian+23 Fig. 3: `1ES 0229+200`** ($3.16\times 10^{-16}\,\mathrm{G}, 10^4\,\mathrm{yr}$, $B(1+z)^2$) | `1.03e-13` | `2.02e-13` | `2.82e-13` | `2.66e-13` | `1.83e-13` | **`0.90, 0.92, 0.91, 0.92, 0.96`** |
| **Aharonian+23 Fig. 3: `1ES 0229+200`** (same, constant $B_0$ `no_B_evol`) | `1.18e-13` | `2.26e-13` | `3.06e-13` | `2.79e-13` | `1.91e-13` | **`1.03, 1.03, 0.99, 0.96, 1.01`** |

### 3.2 Benchmark 0.5b — Reproduction of Zhang, Chen & Errando (`2604.19916` Table 1)
At $B_0=2.8\times 10^{-16}\,\mathrm{G}, \lambda_B=1\,\mathrm{Mpc}, \mathrm{FWHM}=1^\circ, \theta_v=0.5^\circ, r_{\rm ROI}=0.4^\circ$:

| VLBA HBL Source | $z$ | $\alpha_{\rm 4FGL}$ | $f^{\rm LE}_5$ (Sim / Pub) | $f^{\rm LE}_{10}$ (Sim / Pub) | $f^{\rm HE}_5$ (Sim / Pub) | $f^{\rm HE}_{10}$ (Sim / Pub) |
|---|---:|---:|---:|---:|---:|---:|
| Mrk 421 | 0.031 | 1.7846 | 0.091 / 0.14 | 0.184 / 0.20 | 0.065 / 0.07 | 0.152 / 0.13 |
| 1ES 2344+514 | 0.044 | 1.8325 | 0.091 / 0.12 | 0.177 / 0.19 | 0.067 / 0.07 | 0.150 / 0.10 |
| PKS 0548-322 | 0.069 | 1.8294 | 0.113 / 0.15 | 0.207 / 0.23 | 0.087 / 0.07 | 0.178 / 0.15 |
| PKS 2155-304 | 0.116 | 1.8573 | 0.126 / 0.14 | 0.218 / 0.23 | 0.093 / 0.07 | 0.179 / 0.15 |
| H 1426+428 | 0.129 | 1.6587 | 0.271 / 0.29 | 0.431 / 0.44 | 0.181 / 0.13 | 0.333 / 0.27 |
| 1ES 0229+200 | 0.1396 | 1.7518 | 0.200 / 0.21 | 0.329 / 0.32 | 0.140 / 0.10 | 0.259 / 0.18 |

---

## 4. Section A: Resolving the Pop I (EHBL) vs. Pop II (VLBA HBL + Mrk 501) Tension

### 4.1 Refined Multi-Seed Pop I Proxy Bounds Across Jet Geometry, Viewing Angle, and Activity Time
For the three strongest Pop I constraining EHBLs from Blunier et al. (`2506.22285`)—`1ES 0229+200` ($z=0.140$), `1ES 0502+675` ($z=0.314$), and `1ES 1101-232` ($z=0.186$)—we refine the field grid to **17–19 $B$ points** per source with **7 tightly spaced points** ($\sim 1.25\text{–}1.35\times$ step) spanning the $R=0.5$ crossing region, averaged over **8 independent random realizations** (`n_prim = 12,000` each = `96,000` primaries per $B$ point) across the crossing grid (and 2–3 seeds outside). We evaluate the maximum Fermi-LAT ($1\text{–}100\,\mathrm{GeV}$, 4 log-spaced bins) secondary cascade ratio $R_{\max} = \max_k [F_{\rm casc}(E_k)/F_{\rm LAT,obs}(E_k)]$ for **both** the 68% PSF containment circle (`PSF68`) and the full $3^\circ$-radius ROI (`ROI3deg`, matching Aharonian+2023's $6^\circ\times 6^\circ$ ROI), under both the high-$B$ intrinsic spectrum (`inf`) and Blunier et al.'s conservative cutoff rollback (`cons`).

> **Scope Label:** Because $R_{\max}$ is a 4-bin summary-SED proxy rather than a raw-photon 2D spatial-spectral Fermi-LAT likelihood fit, the **relative jet-geometry and viewing-angle shifts** are robust, whereas all **absolute $B_{\min}$ values and Pop I+II compatibility windows below are summary-SED proxy estimates (not validated 95% CL Pass 8 likelihood limits)**. Section 4.1.2 directly quantifies the mapping between these proxy bounds and Aharonian et al. (2023)'s published likelihood limits.

**Table A1 — Refined Multi-Seed Pop I Summary-SED Proxy Lower Bounds $B_{\min}$ [G] ($\lambda_B=1\,\mathrm{Mpc}$, Ensemble-Mean Curves) and Overshoot Ratios at $2.8\times 10^{-16}\,\mathrm{G}$ & Mrk 501 Small-Scale Field ($1.5\,\mathrm{fG}, 10\,\mathrm{kpc}$):**

| EHBL & Jet Geometry | $B_{\min}^{\rm PSF}(R_{\inf}=0.5)$ [$10\text{ yr}, 10^4\text{ yr}, 45\text{ kyr}, 10^7\text{ yr}$] | $B_{\min}^{\rm ROI3^\circ}(R_{\inf}=0.5)$ [$10^7\text{ yr}$] | $B_{\min}^{\rm PSF}(R_{\inf}=1.0)$ [$10^4\text{ yr}, 10^7\text{ yr}$] | $B_{\min}^{\rm PSF}(R_{\rm cons}=0.5)$ [$10^4\text{ yr}, 10^7\text{ yr}$] | $R_{\inf}^{\rm PSF}/R_{\rm cons}^{\rm PSF}$ at $2.8\times 10^{-16}\,\mathrm{G}$ ($10^7\text{ yr}$) | M501 ($1.5\,\mathrm{fG}, 10\,\mathrm{kpc}, 10^7\text{ yr}$) PSF / $\mathrm{ROI3^\circ}$ ($R_{\rm cons}$) |
|---|---|---|---|---|---|---|
| **1ES 0229+200** ($z=0.140$) | | | | | | |
| `A23_tophat6_thv0` ($\theta_{\rm jet}=6^\circ, \theta_v=0^\circ$) | $1.23\text{e-16}, 3.51\text{e-15}, 5.07\text{e-15}, 5.24\text{e-15}$ | $1.93\text{e-14}$ | $5.45\text{e-16}, 1.04\text{e-15}$ | $7.55\text{e-16}, 1.72\text{e-15}$ | 1.901 / 1.384 | 0.948 / 1.748 |
| `Gauss_FWHM1_thv0` ($\mathrm{FWHM}=1^\circ, \theta_v=0^\circ$) | $1.22\text{e-16}, 2.09\text{e-15}, 2.17\text{e-15}, 2.17\text{e-15}$ | $3.40\text{e-15}$ | $3.71\text{e-16}, 4.06\text{e-16}$ | $5.43\text{e-16}, 6.98\text{e-16}$ | 1.200 / 0.860 | 0.400 / 0.635 |
| **`Z26_FWHM1_thv0p5`** ($\mathrm{FWHM}=1^\circ, \theta_v=0.5^\circ$) | **$1.23\text{e-16}, 2.55\text{e-15}, 2.77\text{e-15}, 2.77\text{e-15}$** | **$5.01\text{e-15}$** | **$4.38\text{e-16}, 5.48\text{e-16}$** | **$6.36\text{e-16}, 8.60\text{e-16}$** | **1.401 / 0.991** | **0.518 / 0.853** |
| `Gauss_FWHM1_thv1p0` ($\mathrm{FWHM}=1^\circ, \theta_v=1.0^\circ$) | $1.23\text{e-16}, 6.87\text{e-15}, 1.06\text{e-14}, 1.06\text{e-14}$ | $3.00\text{e-14}$ | $1.51\text{e-15}, 2.55\text{e-15}$ | $1.05\text{e-15}, 2.96\text{e-15}$ | 2.788 / 1.999 | 1.426 / 2.673 |
| `Gauss_FWHM3_thv1p5` ($\mathrm{FWHM}=3^\circ, \theta_v=1.5^\circ$) | $1.23\text{e-16}, 3.34\text{e-15}, 4.46\text{e-15}, 4.54\text{e-15}$ | $1.44\text{e-14}$ | $5.26\text{e-16}, 8.85\text{e-16}$ | $7.40\text{e-16}, 1.49\text{e-15}$ | 1.794 / 1.247 | 0.810 / 1.517 |
| **1ES 0502+675** ($z=0.314$) | | | | | | |
| `A23_tophat6_thv0` | $8.09\text{e-17}, 2.44\text{e-15}, 4.83\text{e-15}, 8.27\text{e-15}$ | $1.55\text{e-14}$ | $8.91\text{e-16}, 3.36\text{e-15}$ | $8.96\text{e-16}, 3.53\text{e-15}$ | 3.712 / 2.447 | 1.619 / 2.209 |
| `Gauss_FWHM1_thv0` | $8.08\text{e-17}, 1.66\text{e-15}, 2.17\text{e-15}, 2.29\text{e-15}$ | $2.63\text{e-15}$ | $6.40\text{e-16}, 9.12\text{e-16}$ | $6.82\text{e-16}, 9.78\text{e-16}$ | 2.011 / 1.072 | 0.480 / 0.561 |
| **`Z26_FWHM1_thv0p5`** | **$8.09\text{e-17}, 1.97\text{e-15}, 2.82\text{e-15}, 3.22\text{e-15}$** | **$4.01\text{e-15}$** | **$7.53\text{e-16}, 1.24\text{e-15}$** | **$7.77\text{e-16}, 1.33\text{e-15}$** | **2.379 / 1.334** | **0.649 / 0.786** |
| `Gauss_FWHM1_thv1p0` | $8.11\text{e-17}, 4.45\text{e-15}, 1.07\text{e-14}, 1.26\text{e-14}$ | $2.20\text{e-14}$ | $1.43\text{e-15}, 5.46\text{e-15}$ | $1.38\text{e-15}, 5.61\text{e-15}$ | 5.411 / 3.588 | 2.224 / 2.832 |
| `Gauss_FWHM3_thv1p5` | $8.09\text{e-17}, 2.36\text{e-15}, 4.46\text{e-15}, 6.68\text{e-15}$ | $1.12\text{e-14}$ | $8.67\text{e-16}, 2.67\text{e-15}$ | $8.76\text{e-16}, 2.82\text{e-15}$ | 3.256 / 2.159 | 1.314 / 1.748 |
| **1ES 1101-232** ($z=0.186$) | | | | | | |
| `A23_tophat6_thv0` | $4.49\text{e-17}, 1.35\text{e-15}, 2.08\text{e-15}, 2.75\text{e-15}$ | $8.41\text{e-15}$ | $3.10\text{e-16}, 9.10\text{e-16}$ | $3.57\text{e-16}, 1.11\text{e-15}$ | 1.663 / 1.112 | 0.774 / 1.284 |
| `Gauss_FWHM1_thv0` | $4.48\text{e-17}, 8.84\text{e-16}, 9.55\text{e-16}, 9.59\text{e-16}$ | $1.43\text{e-15}$ | $2.16\text{e-16}, 2.93\text{e-16}$ | $2.63\text{e-16}, 3.59\text{e-16}$ | 1.028 / 0.573 | 0.280 / 0.407 |
| **`Z26_FWHM1_thv0p5`** | **$4.49\text{e-17}, 1.08\text{e-15}, 1.27\text{e-15}, 1.28\text{e-15}$** | **$2.22\text{e-15}$** | **$2.56\text{e-16}, 3.97\text{e-16}$** | **$3.03\text{e-16}, 4.92\text{e-16}$** | **1.208 / 0.670** | **0.365 / 0.554** |
| `Gauss_FWHM1_thv1p0` | $4.50\text{e-17}, 2.86\text{e-15}, 5.27\text{e-15}, 5.32\text{e-15}$ | $1.50\text{e-14}$ | $5.36\text{e-16}, 1.67\text{e-15}$ | $5.75\text{e-16}, 1.89\text{e-15}$ | 2.452 / 1.602 | 1.081 / 1.804 |
| `Gauss_FWHM3_thv1p5` | $4.49\text{e-17}, 1.31\text{e-15}, 1.86\text{e-15}, 2.33\text{e-15}$ | $6.09\text{e-15}$ | $3.02\text{e-16}, 7.42\text{e-16}$ | $3.48\text{e-16}, 9.10\text{e-16}$ | 1.558 / 0.992 | 0.639 / 1.034 |

#### 4.1.1 Refined 8-Seed Ensemble Bounds & $0^\circ \to 0.5^\circ$ Viewing-Angle Shifts with Scatter
Table A1b isolates the $0^\circ \to 0.5^\circ$ shift (`Gauss_FWHM1_thv0` $\to$ `Z26_FWHM1_thv0p5`) over the **8 independent random realizations** on the fine crossing grids (`1ES 0229`: $[1.3, 1.7, 2.1, 2.6, 3.3, 4.3, 5.6]\times 10^{-15}\,\mathrm{G}$; `1ES 0502`: $[1.4, 1.8, 2.3, 3.0, 3.9, 5.2, 7.2]\times 10^{-15}\,\mathrm{G}$; `1ES 1101`: $[0.71, 0.90, 1.15, 1.45, 1.85, 2.4, 3.3]\times 10^{-15}\,\mathrm{G}$):

**Table A1b — 8-Seed Ensemble $B_{\min}(R_{\inf}=0.5)$ Bounds and Paired $0^\circ \to 0.5^\circ$ Viewing-Angle Shifts ($\mathrm{FWHM}=1^\circ, \lambda_B=1\,\mathrm{Mpc}$):**

| Source & Metric | $B_{\min}(0^\circ)$ Mean $\pm$ SD [G] (Mean-Curve) | $B_{\min}(0.5^\circ)$ Mean $\pm$ SD [G] (Mean-Curve) | Per-Seed Shift Mean $\pm$ SD (SEM) | Min–Max Range (8 Seeds) | Mean-Curve Shift |
|---|---:|---:|---:|---:|---:|
| **`1ES 0229+200`** ($10^7\,\mathrm{yr}$, PSF68) | $(2.16 \pm 0.04)\text{e-15}$ (`2.17e-15`) | $(2.76 \pm 0.12)\text{e-15}$ (`2.77e-15`) | **`+28.1 ± 7.2%`** (`±2.5%`) | `+17.5%` to `+36.9%` | **`+28.1%`** |
| **`1ES 0502+675`** ($10^7\,\mathrm{yr}$, PSF68) | $(2.28 \pm 0.17)\text{e-15}$ (`2.29e-15`) | $(3.19 \pm 0.16)\text{e-15}$ (`3.22e-15`) | **`+40.4 ± 11.3%`** (`±4.0%`) | `+26.8%` to `+60.6%` | **`+40.7%`** |
| **`1ES 1101-232`** ($10^7\,\mathrm{yr}$, PSF68) | $(9.57 \pm 0.45)\text{e-16}$ (`9.59e-16`) | $(1.28 \pm 0.07)\text{e-15}$ (`1.28e-15`) | **`+33.7 ± 10.1%`** (`±3.6%`) | `+22.5%` to `+56.8%` | **`+33.9%`** |
| `1ES 0229+200` ($10^4\,\mathrm{yr}$, PSF68) | $(2.09 \pm 0.05)\text{e-15}$ (`2.09e-15`) | $(2.57 \pm 0.10)\text{e-15}$ (`2.56e-15`) | `+23.2 ± 7.1%` (`±2.5%`) | `+13.4%` to `+33.8%` | `+22.1%` |
| `1ES 0502+675` ($10^4\,\mathrm{yr}$, PSF68) | $(1.66 \pm 0.08)\text{e-15}$ (`1.66e-15`) | $(1.96 \pm 0.02)\text{e-15}$ (`1.97e-15`) | `+18.4 ± 4.7%` (`±1.7%`) | `+11.9%` to `+27.4%` | `+18.4%` |
| `1ES 1101-232` ($10^4\,\mathrm{yr}$, PSF68) | $(8.89 \pm 0.41)\text{e-16}$ (`8.84e-16`) | $(1.08 \pm 0.04)\text{e-15}$ (`1.08e-15`) | `+21.6 ± 4.5%` (`±1.6%`) | `+15.4%` to `+28.3%` | `+22.1%` |
| `1ES 0229+200` ($10^7\,\mathrm{yr}$, $\mathrm{ROI3^\circ}$) | $(3.40 \pm 0.13)\text{e-15}$ (`3.40e-15`) | $(5.03 \pm 0.14)\text{e-15}$ (`5.01e-15`) | **`+48.1 ± 5.7%`** (`±2.0%`) | `+38.0%` to `+56.0%` | **`+47.3%`** |
| `1ES 0502+675` ($10^7\,\mathrm{yr}$, $\mathrm{ROI3^\circ}$) | $(2.61 \pm 0.16)\text{e-15}$ (`2.63e-15`) | $(4.00 \pm 0.16)\text{e-15}$ (`4.01e-15`) | **`+53.8 ± 10.1%`** (`±3.6%`) | `+39.1%` to `+67.5%` | **`+52.9%`** |
| `1ES 1101-232` ($10^7\,\mathrm{yr}$, $\mathrm{ROI3^\circ}$) | $(1.43 \pm 0.07)\text{e-15}$ (`1.43e-15`) | $(2.23 \pm 0.12)\text{e-15}$ (`2.22e-15`) | **`+56.0 ± 11.8%`** (`±4.2%`) | `+38.2%` to `+74.7%` | **`+55.2%`** |

Our previous coarse-grid single-seed estimate (`+36–45%`) suffered from log-linear interpolation convexity bias across the wide $[0.71, 3.0]\times 10^{-15}\,\mathrm{G}$ gap (which underestimated `1ES 0229+200`'s $0^\circ$ crossing by $12\%$, inflating its shift from $+28\%$ to $+36\%$). On the refined 8-seed grid, **every single realization (24/24 across all three sources, and 72/72 across all three metrics)** confirms strictly positive tightening, with ensemble-mean shifts of **$+28\%$ to $+41\%$** inside the 68% PSF (paired $t_7 = 9.42\text{–}11.04$, $p \le 3.2\times 10^{-5}$) and **$+47\%$ to $+55\%$** inside the full $3^\circ$ ROI (paired $t_7 = 13.45\text{–}23.92$, $p \le 3.0\times 10^{-6}$).

**Invariance to Proxy Threshold, Intrinsic Spectrum, and EBL Model (`verify_tables.py --ebl-check`):** Because our absolute proxy threshold $R = 0.50$ is unvalidated against full 2D likelihoods (Section 4.1.2), we verify directly across all **36 combinations** of source (`0229, 0502, 1101`) $\times$ aperture (`PSF68, ROI3deg`) $\times$ intrinsic spectrum (`high-B, conservative rollback`) $\times$ threshold ($R \in \{0.25, 0.50, 1.00\}$) at $t_{\rm act}=10^7\,\mathrm{yr}$ that the $0^\circ \to 0.5^\circ$ tightening is strictly invariant: **all 18/18 PSF-68% conditions tighten by $+23.2\%$ to $+43.7\%$** (e.g., at $R=0.25$ matching 95% LAT flux precision: $+32.0\%, +38.2\%, +32.8\%$ high-$B$ and $+31.3\%, +38.9\%, +29.7\%$ conservative) and **all 18/18 $3^\circ$-ROI conditions tighten by $+42.2\%$ to $+56.6\%$**. A dedicated live 3-EBL cross-check on `1ES 0229+200` (`verify_tables.py --ebl-check`, 2 seeds $\times$ 7 fine $B$ points per model) confirms identical tightening across **Saldana-Lopez+2021** (`+26.1%` PSF68, `+48.1%` ROI3°), **Domínguez+2011** (`+30.1%`, `+44.9%`), and **Franceschini+2017** (`+30.2%`, `+48.2%`). Thus the refutation of Zhang et al.'s off-axis relaxation conjecture is unaffected by the absolute-scale proxy caveats of Section 4.1.2.

#### 4.1.2 Quantitative Scale Decomposition vs. Aharonian et al. (2023)
Why are our Table A1 `A23_tophat6_thv0` PSF-68% proxy bounds (`1.23e-16` / `4.49e-17 G` at $10\,\mathrm{yr}$; `5.24e-15` / `2.75e-15 G` at $10^7\,\mathrm{yr}$) **5–15× weaker** than Aharonian et al. (2023)'s published 5-source combined bounds (`7.1e-16 G` at $10\,\mathrm{yr}$, `1.8e-14 G` at $10^4\,\mathrm{yr}$, `3.9e-14 G` at $10^7\,\mathrm{yr}$)? Table A1c (`hess23_scale_decomposition`, 3-seed average, Domínguez+11 EBL, Aharonian+2023 Table 2 LAT & Table 4 intrinsic spectra) decomposes the exact difference into four quantifiable factors:

**Table A1c — Factor-by-Factor Waterfall From Table A1 Proxy Bounds to Aharonian et al. (2023) Fig. 7 Single-Source & 5-Source Bounds (`A23_tophat6_thv0`):**

| Source & $t_{\rm act}$ | Table A1 Proxy (`S21+Blun, PSF68[1-100], R=0.5`) | + `D11 + HESS23 T2/T4` (`PSF68[1-100], R=0.5`) | + Full `ROI3deg[1-300]` (`R=0.50`) | + `R=0.25` (95% LAT flux precision) | Aharonian+23 Fig. 7 **Single-Source** 95% CL | Aharonian+23 **5-Source Combined** 95% CL | Our Engine Ratio AT A23 Single-Source (`PSF68[1-100]` / `ROI3d[1-300]`) |
|---|---:|---:|---:|---:|---:|---:|---|
| **`1ES 0229+200`** | | | | | | | |
| $10\,\mathrm{yr}$ | `1.23e-16` | `1.40e-16` | `1.41e-16` | **`5.67e-16`** | **`4.0e-16`** | `7.1e-16` | `0.264 / 0.312` |
| $10^4\,\mathrm{yr}$ | `3.51e-15` | `4.18e-15` | `4.82e-15` | **`1.75e-14`** | **`9.0e-15`** | `1.8e-14` | `0.310 / 0.373` |
| $10^7\,\mathrm{yr}$ | `5.24e-15` | `6.44e-15` | **`2.37e-14`** | `>4.0e-14` | **`2.0e-14`** | `3.9e-14` | **`0.230 / 0.555`** |
| **`1ES 1101-232`** | | | | | | | |
| $10\,\mathrm{yr}$ | `4.49e-17` | `1.23e-16` | `1.23e-16` | **`3.72e-16`** | **`4.0e-16`** | `7.1e-16` | `0.238 / 0.238` |
| $10^4\,\mathrm{yr}$ | `1.35e-15` | `3.76e-15` | `4.03e-15` | **`1.13e-14`** | **`1.1e-14`** | `1.8e-14` | `0.241 / 0.254` |
| $10^7\,\mathrm{yr}$ | `2.75e-15` | `6.55e-15` | **`1.86e-14`** | `>4.0e-14` | **`2.2e-14`** | `3.9e-14` | **`0.225 / 0.456`** |

Every single factor is accounted for cleanly:
1. **5-source stacking vs. single-source bound ($1.8\text{–}2.0\times$):** Aharonian+2023 Fig. 7 single-source 95% CL crossings are `4.0e-16 G` ($10\,\mathrm{yr}$), `9.0–11.0e-15 G` ($10^4\,\mathrm{yr}$), and `2.0–2.2e-14 G` ($10^7\,\mathrm{yr}$), vs. `7.1e-16`, `1.8e-14`, and `3.9e-14 G` combined across 5 blazars.
2. **PSF-68% truncation vs. full $6^\circ\times 6^\circ$ (`ROI3deg`) 2D halo likelihood ($3\text{–}4\times$ at $10^7\,\mathrm{yr}$):** At $B \sim 2\times 10^{-14}\,\mathrm{G}, 10^7\,\mathrm{yr}$, cutting at $\theta \le \theta_{68} \approx 0.09^\circ$ discards $>55\%$ of the extended halo (`PSF68/LAT = 0.225–0.230` vs. `ROI3d/LAT = 0.456–0.555`). Restoring the full $3^\circ$ ROI at $R=0.50$ immediately yields **`2.37e-14 G` (`0229`) and `1.86e-14 G` (`1101`)**, matching Aharonian+2023's single-source Fig. 7c limits (`2.0e-14` and `2.2e-14 G`) within $15\text{–}18\%$!
3. **Summary threshold $R=0.50$ (1–100 GeV) vs. LAT 95% CL spectral sensitivity including 100–300 GeV ($2.5\text{–}3.5\times$ at $10\,\mathrm{yr}$):** At $10\,\mathrm{yr}$ the cascade is point-like ($\theta \ll \theta_{68}$) and peaks at $150\text{–}200\,\mathrm{GeV}$. Because Fermi-LAT measures the primary normalization of `0229` and `1101` to $14\%$ and $11\%$ (Aharonian+2023 Table 2), a 95% CL excess corresponds to $R \approx 0.24\text{–}0.31$ over $1\text{–}300\,\mathrm{GeV}$ (`R=0.25` yields `5.67e-16` and `3.72e-16 G`, bracketing the single-source `4.0e-16 G` limit!).
4. **Input spectrum mismatch for `1ES 1101-232` ($2.4\text{–}2.8\times$):** Table A1 used Blunier+2026's `Ecut = 5.37 TeV` instead of Aharonian+2023 Table 4's `10.20 TeV` (and Blunier's LAT anchor).

### 4.2 Fast Saturation of the $>30\,\mathrm{GeV}$ Pop II Stacked Halo vs. $t_{\rm act}$ and $\lambda_B$
For the three highest-TS contributors to Zhang et al. (`2604.19916` Table 1: `Mrk 421`, `1ES 2344+514`, `PKS 2155-304`), Table A2 shows that the $>30\,\mathrm{GeV}$ halo saturates by $t_{\rm act} \approx 10^4\,\mathrm{yr}$:

**Table A2 — Pop II $30\text{–}100\,\mathrm{GeV}$ Halo Fraction $f^{\rm LE}_5$ and Annulus Dipole $A_{\rm ann}$ vs. $t_{\rm act}$ (`Z26_FWHM1_thv0p5`):**

| Source ($z$) | IGMF Model | $f^{\rm LE}_5$ [$10\text{ yr}, 10^3\text{ yr}, 10^4\text{ yr}, 45\text{ kyr}, 10^7\text{ yr}$] | $A_{\rm ann}(30\text{–}100\,\mathrm{GeV})$ [$10^3\text{ yr}, 10^4\text{ yr}, 45\text{ kyr}, 10^7\text{ yr}$] | $\langle\Theta_{30\text{–}100}\rangle$ [$10^4\text{ yr}, 10^7\text{ yr}$] |
|---|---|---|---|---|
| **Mrk 421** ($0.031$) | $B_0=2.8\times 10^{-16}\,\mathrm{G}, 1\,\mathrm{Mpc}$ | 0.031, 0.081, **0.091**, 0.091, 0.091 | +0.0034, **+0.0093**, +0.0100, +0.0100 | $0.0498^\circ, 0.0510^\circ$ |
| | $B_0=8.9\times 10^{-16}\,\mathrm{G}, 1\,\mathrm{Mpc}$ | 0.011, 0.053, **0.071**, 0.073, 0.073 | +0.0035, **+0.0161**, +0.0183, +0.0183 | $0.0832^\circ, 0.0875^\circ$ |
| | $B_{\rm rms}=1.5\,\mathrm{fG}, 10\,\mathrm{kpc}$ ($10^7\,\mathrm{yr}$) | **0.080** | **+0.0206** | **$0.0962^\circ$** |
| **1ES 2344+514** ($0.044$) | $B_0=2.8\times 10^{-16}\,\mathrm{G}, 1\,\mathrm{Mpc}$ | 0.029, 0.080, **0.091**, 0.092, 0.092 | +0.0026, **+0.0086**, +0.0100, +0.0100 | $0.0450^\circ, 0.0475^\circ$ |
| | $B_0=8.9\times 10^{-16}\,\mathrm{G}, 1\,\mathrm{Mpc}$ | 0.010, 0.049, **0.070**, 0.073, 0.073 | +0.0025, **+0.0146**, +0.0186, +0.0186 | $0.0742^\circ, 0.0822^\circ$ |
| | $B_{\rm rms}=1.5\,\mathrm{fG}, 10\,\mathrm{kpc}$ ($10^7\,\mathrm{yr}$) | **0.079** | **+0.0211** | **$0.0911^\circ$** |
| **PKS 2155-304** ($0.116$) | $B_0=2.8\times 10^{-16}\,\mathrm{G}, 1\,\mathrm{Mpc}$ | 0.031, 0.094, **0.115**, 0.119, 0.119 | +0.0014, **+0.0074**, +0.0118, +0.0125 | $0.0264^\circ, 0.0341^\circ$ |
| | $B_0=8.9\times 10^{-16}\,\mathrm{G}, 1\,\mathrm{Mpc}$ | 0.011, 0.060, **0.091**, 0.101, 0.102 | +0.0013, **+0.0109**, +0.0217, +0.0235 | $0.0385^\circ, 0.0578^\circ$ |
| | $B_{\rm rms}=1.5\,\mathrm{fG}, 10\,\mathrm{kpc}$ ($10^7\,\mathrm{yr}$) | **0.106** | **+0.0267** | **$0.0645^\circ$** |

**Joint Proxy Compatibility Takeaway (Explicitly Labeled as Unvalidated Against 2D Likelihoods):**
1. **Window 1 (Finite-Activity Coherent Window: $B_0 \approx (2.8\text{–}8.9)\times 10^{-16}\,\mathrm{G}$, $\lambda_B=1\,\mathrm{Mpc}$, $t_{\rm act} \approx 10^3\text{–}3\times 10^4\,\mathrm{yr}$, $\mathrm{FWHM}\approx 1^\circ$):** By $10^4\,\mathrm{yr}$, $>30\,\mathrm{GeV}$ Pop II halos are $96\text{–}100\%$ saturated in $f^{\rm LE}_5$, while Pop I $1\text{–}10\,\mathrm{GeV}$ cascades remain compact and time-delay truncated (`B_0=7.1e-16 G, 10^4 yr, Z26_FWHM1_thv0p5` gives `R_cons` PSF / ROI3° = `0.468/0.488` [`0229`], `0.539/0.541` [`0502`], `0.294/0.300` [`1101`], with negligible PSF vs. ROI3° difference).
2. **Window 2 (Small-Scale Diffusive Window: $B_{\rm rms}\approx 1.5\,\mathrm{fG}, \lambda_B\approx 10\,\mathrm{kpc}$, steady state — tentative):** Matches Sotomayor Webar+2026's Mrk 501 fit and doubles the $>30\,\mathrm{GeV}$ Pop II dipole ($A_{\rm ann}=+0.021\text{–}0.027$). While PSF-68% Pop I conservative ratios are `0.518, 0.649, 0.365` (`0229, 0502, 1101`), our new full $3^\circ$-ROI check shows **`R_cons^ROI3deg = 0.853, 0.786, 0.554`** (`R_inf^ROI3deg = 1.174, 1.515, 0.977`), demonstrating that extended halo emission outside $\theta_{68}$ makes Window 2 significantly tighter under full 2D likelihood fits than under PSF-68% cuts alone. Both windows therefore require photon-level 2D Fermi-LAT likelihood validation.

---

## 5. Section B: Self-Consistent LLD Plasma Cooling & IGMF Quenching

### 5.1 Luminosity- & Momentum-Dependent Cascade Suppression at $B=0$ (`nl_feedback=1`, $\xi_{\rm LLD}=1$)
Across the $188\times$ VHE luminosity hierarchy (`Mrk 501` $0.23\,L_{0229}$ to `1ES 0502+675` $42.92\,L_{0229}$), Table B1 reports the relative survival ratio $S(E) = F_{\rm casc}(\xi=1)/F_{\rm casc}(\xi=0)$ and exact spectrum-weighted plasma energy fraction (both purely relative, independent of absolute LAT thresholds):

**Table B1 — Self-Consistent Cascade Survival Ratios $S(E)$ and Exact Spectrum-Weighted Plasma Energy Fractions at $B=0, \xi_{\rm LLD}=1.0$:**

| Source ($z$) | $L_{\rm iso}/L_{0229}$ | $q=0$ (`1-3, 3-10, 30-100 GeV`) | $q=1$ (`1-3, 3-10, 30-100 GeV`) | $q=2$ (`1-3, 3-10, 30-100 GeV`) | Spectrum-Weighted Plasma Frac ($q=0, 1, 2$) |
|---|---:|---|---|---|---|
| Mrk 501 ($0.034$) | 0.23 | 0.897, 0.911, 0.927 | 0.846, 0.910, 0.929 | 0.663, 0.839, 0.932 | 3.19%, 7.06%, 17.25% |
| Mrk 421 ($0.031$) | 0.33 | 0.943, 0.902, 0.971 | 0.823, 0.868, 0.975 | 0.642, 0.775, 0.962 | 2.99%, 8.65%, 21.03% |
| 1ES 0229+200 ($0.140$) | 1.00 | 0.956, 0.941, 0.929 | 0.873, 0.910, 0.933 | 0.704, 0.824, 0.927 | 4.86%, 7.70%, 16.36% |
| 1ES 1101-232 ($0.186$) | 2.42 | 0.953, 0.947, 0.933 | 0.862, 0.891, 0.917 | 0.685, 0.822, 0.941 | 5.10%, 9.87%, 20.58% |
| **1ES 0502+675** ($0.314$) | **42.92** | 0.886, 0.879, 0.829 | 0.718, 0.781, 0.839 | **0.450, 0.604, 0.757** | **9.73%, 19.35%, 33.15%** |

### 5.2 Proxy Threshold Scan for Pure LLD at $B=0$ (`xi_scan_B0` & Rollback Sensitivity)
At $B=0$ there is zero magnetic deflection ($\mathrm{PSF68}=\mathrm{ROI3^\circ}=\mathrm{Total}$ identically). Table B2 scans $\xi_{\rm LLD}\in [0, 30]$ under the high-$B$ intrinsic spectrum and also tests Blunier et al.'s conservative $B_{\min}$ spectrum (`cons@xi=1`) and extreme $B\to 0$ rollback spectrum (`B0_rb@xi=1`, Table A.1 row $6\times 10^{-19}\,\mathrm{G}$). Because the exact $\xi_{\rm LLD}$ requirement uses the summary-SED proxy $R_{\max}\le 1.0$ and parametric cooling rates rather than joint raw-photon refitting + kinetic PIC, these $\xi_{\rm LLD}$ thresholds are explicitly labeled as **model-dependent proxy estimates**:

**Table B2 — Maximum Cascade-to-LAT Proxy Ratio $R_{\max}$ and Spectrum-Weighted Plasma Fraction vs. $\xi_{\rm LLD}$ at $B=0$:**

| Source & Drag Law | $\xi = 0$ | $\xi = 0.65$ | **$\xi = 1.0$ (fiducial)** | $\xi = 3.0$ | $\xi = 10.0$ | $\xi = 30.0$ | Rollback Check at $\xi=1.0$ (`cons` / `B0_rb`) | Proxy $\xi_{\rm LLD}$ for $R_{\max}\le 1.0$ |
|---|---:|---:|---:|---:|---:|---:|---|---|
| `1ES 0229+200` ($q=0$) | 3.830 (0%) | 3.706 (3.3%) | **3.515 (5.0%)** | 3.296 (11.6%) | 2.652 (25.5%) | 2.049 (41.7%) | `2.81` / `2.28` | $> 30\times$ |
| `1ES 0229+200` ($q=1$) | 3.830 (0%) | 3.398 (5.5%) | **3.212 (7.8%)** | 2.818 (16.9%) | 1.854 (32.0%) | 1.183 (47.7%) | `2.56` / `2.08` | $> 30\times$ |
| `1ES 0229+200` ($q=2$) | 3.830 (0%) | 2.954 (13.0%) | **2.605 (16.2%)** | 1.998 (26.7%) | 1.438 (39.3%) | **0.894 (50.3%)** | `2.08` / `1.67` | $\approx 25\times$ |
| `1ES 0502+675` ($q=0$) | 5.922 (0%) | 5.237 (7.1%) | **5.172 (10.0%)** | 4.286 (19.9%) | 3.002 (35.4%) | 1.904 (48.9%) | `3.48` / `0.82`* | $> 30\times$ |
| `1ES 0502+675` ($q=1$) | 5.922 (0%) | 4.389 (15.2%) | **4.205 (19.5%)** | 3.015 (33.0%) | 1.710 (48.0%) | **0.841 (58.4%)** | `2.82` / `0.67`* | $\approx 23\times$ |
| `1ES 0502+675` ($q=2$) | 5.922 (0%) | 3.330 (28.3%) | **2.710 (32.8%)** | 1.803 (44.0%) | **1.015 (53.8%)** | **0.515 (60.7%)** | `1.78` / `0.40`* | $\approx 10\times$ |

*(\*Note: `1ES 0502+675`'s extreme $B\to 0$ rollback row uses $E_{\rm cut}=0.35\,\mathrm{TeV}$, which already fails the VERITAS TeV fit with $\chi^2_0 = 85.3/14$ in Blunier+2026 Table 1; under its acceptable $B_{\min}$ spectrum `cons` [$E_{\rm cut}=0.98\,\mathrm{TeV}$], fiducial $\xi=1$ still leaves $R_{\max}=1.78\text{–}3.48$.)*

### 5.3 IGMF Beam-Widening Quenching vs. Unquenched Coherent Envelope (`igmf_quench_scan`)
Spectrum-weighted `1ES 0229+200` ($\xi_{\rm LLD}=1, q=1$) plasma absorption across $B_0 \in [0, 2.8\times 10^{-16}]\,\mathrm{G}$:

| Coherence Length $\lambda_B$ | Mode | $B_0=0$ | $10^{-19}\,\mathrm{G}$ | $10^{-18}\,\mathrm{G}$ | $10^{-17}\,\mathrm{G}$ | $10^{-16}\,\mathrm{G}$ | $2.8\times 10^{-16}\,\mathrm{G}$ |
|---|---|---:|---:|---:|---:|---:|---:|
| $\lambda_B = 1\,\mathrm{Mpc}$ | **Quenched** (Gaussian ansatz) | 7.70% | 2.59% | **0.001%** | **0.00%** | **0.00%** | **0.00%** |
| $\lambda_B = 1\,\mathrm{Mpc}$ | Unquenched upper envelope | 7.70% | 7.58% | 7.77% | 7.72% | 7.64% | 7.71% |
| $\lambda_B = 10\,\mathrm{kpc}$ | **Quenched** (Gaussian ansatz) | 7.70% | 7.58% | **1.22%** | **0.00%** | **0.00%** | **0.00%** |
| $\lambda_B = 10\,\mathrm{kpc}$ | Unquenched upper envelope | 7.70% | 7.66% | 7.76% | 7.67% | 7.64% | 7.72% |

---

## 6. Section C: Degeneracy-Breaking 2D Observables (GRAINE, Fermi-LAT, CTAO)

We compute the 2D PSF-convolved jet-aligned odd-parity dipole $A_{\rm ann}(E)$ and cascade fraction $f_{\rm halo}(E)$ across five instrumental windows (`Z26_FWHM1_thv0p5` geometry): `GRAINE_3GeV` ($1.5\text{–}6\,\mathrm{GeV}$) and `Fermi_3_10GeV` report pure-cascade dipoles $A_{\rm ann}^{\rm casc}$ ($E_{\min,\rm prim}=10\,\mathrm{GeV}$, requiring multiplication by $f_{\rm ann}^{\rm casc}(E)$), whereas `Fermi_30_100GeV`, `CTAO_100GeV`, and `Fermi_100_300GeV` include exact primary dilution.

**Table C1 — Degeneracy-Breaking Predictions for Five Competing Physical Hypotheses (`results_summary.json`):**

| Source & Hypothesis | GRAINE $3\,\mathrm{GeV}$ $A_{\rm ann}^{\rm casc}$ ($A_{\rm full}^{\rm casc}$) | Fermi $3\text{–}10\,\mathrm{GeV}$ $A_{\rm ann}^{\rm casc}$ | Fermi $30\text{–}100\,\mathrm{GeV}$ $A_{\rm ann}$ ($f_{\rm halo}$) | CTAO $100\,\mathrm{GeV}$ $A_{\rm ann}$ ($f_{\rm halo}$) | Fermi $100\text{–}300\,\mathrm{GeV}$ $A_{\rm ann}$ ($f_{\rm halo}$) | $\langle\Theta_{30\text{–}100}\rangle$ |
|---|---:|---:|---:|---:|---:|---:|
| **Mrk 421** ($z=0.031$) | | | | | | |
| `H1a_Coh_2p8e16_1e7yr` | +0.3054 (+0.2456) | +0.2556 | +0.0188 (0.100) | +0.0122 (0.080) | +0.0134 (0.067) | $0.0573^\circ$ |
| `H1b_Coh_2p8e16_30kyr` | +0.3053 (+0.2456) | +0.2479 | +0.0187 (0.100) | +0.0122 (0.080) | +0.0134 (0.067) | $0.0573^\circ$ |
| `H2_SmallScale_1p5fG_10k` | **+0.4113** (+0.3612) | **+0.3480** | **+0.0317** (0.086) | **+0.0168** (0.069) | **+0.0189** (0.059) | $0.0962^\circ$ |
| `H3_StrongCoh_1e14_1e7yr` | +0.4187 (+0.3722) | +0.3339 | +0.0148 (**0.022**) | +0.0132 (**0.026**) | +0.0149 (**0.024**) | $0.1245^\circ$ |
| `H4_Plasma_B0_xi10_q1` | **0.0000** (0.0000) | **0.0000** | **0.0000** (0.091) | **0.0000** (0.070) | **0.0000** (0.058) | $0.0000^\circ$ |
| **Mrk 501** ($z=0.034$) | | | | | | |
| `H1a_Coh_2p8e16_1e7yr` | +0.3085 (+0.2502) | +0.2568 | +0.0097 (0.054) | +0.0060 (0.047) | +0.0073 (0.046) | $0.0557^\circ$ |
| `H1b_Coh_2p8e16_30kyr` | +0.3085 (+0.2502) | +0.2464 | +0.0096 (0.054) | +0.0060 (0.047) | +0.0073 (0.045) | $0.0557^\circ$ |
| `H2_SmallScale_1p5fG_10k` | **+0.4130** (+0.3578) | **+0.3575** | **+0.0169** (0.044) | **+0.0098** (0.043) | **+0.0122** (0.041) | $0.0908^\circ$ |
| `H3_StrongCoh_1e14_1e7yr` | +0.4679 (+0.4056) | +0.3954 | +0.0076 (**0.011**) | +0.0077 (**0.014**) | +0.0108 (**0.016**) | $0.1221^\circ$ |
| `H4_Plasma_B0_xi10_q1` | **0.0000** (0.0000) | **0.0000** | **0.0000** (0.049) | **0.0000** (0.045) | **0.0000** (0.041) | $0.0000^\circ$ |
| **1ES 0229+200** ($z=0.140$) | | | | | | |
| `H1a_Coh_2p8e16_1e7yr` | +0.3656 (+0.2714) | +0.2422 | +0.0655 (0.533) | +0.0428 (0.464) | +0.0479 (0.411) | $0.0282^\circ$ |
| `H1b_Coh_2p8e16_30kyr` | +0.3268 (+0.2417) | **+0.1406** | **+0.0501** (0.529) | **+0.0308** (0.460) | +0.0396 (0.408) | $0.0244^\circ$ |
| `H2_SmallScale_1p5fG_10k` | **+0.4816** (+0.3928) | **+0.3588** | **+0.1231** (0.494) | **+0.0685** (0.429) | **+0.0770** (0.374) | $0.0479^\circ$ |
| `H3_StrongCoh_1e14_1e7yr` | +0.4756 (+0.3889) | +0.3786 | +0.1045 (**0.210**) | +0.0786 (**0.222**) | +0.0877 (**0.210**) | $0.0695^\circ$ |
| `H4_Plasma_B0_xi10_q1` | **0.0000** (0.0000) | **0.0000** | **0.0000** (0.485) | **0.0000** (0.415) | **0.0000** (0.360) | $0.0000^\circ$ |

### 6.1 PSF Integration Verification & Reconciliation of Legacy 3×8 Quadrature (`+0.05787` vs. `+0.06545`)
An earlier version of `compute_psf_convolved_dipole` integrated the 2D Gaussian PSF using a fixed 3-ring $\times$ 8-direction Gauss-Laguerre stencil ($dr/\sigma \in \{0.9119, 2.1421, 3.5468\}$, azimuthal step $\pi/4$ offset by $\pi/8$). While exact for smooth low-order polynomials in $r^2/(2\sigma^2)$, applying that coarse discrete stencil to the **discontinuous** indicator function $\mathbf{1}_{r_{\rm in} \le r_o \le r_{\rm ROI}}\,\operatorname{sgn}(x_o)$ biased the annular dipole predictions downward—most noticeably for compact halos with $\langle\Theta\rangle \lesssim \sigma_{\rm PSF}$ such as `1ES 0229+200` `H1a` at $30\text{–}100\,\mathrm{GeV}$ ($\langle\Theta\rangle = 0.0282^\circ = 0.43\sigma$, $r_{\rm in} = 0.10^\circ = 1.515\sigma$), where the legacy 3×8 stencil yielded $A_{\rm ann} = +0.05787157$ (`-11.58%` below the direct Gaussian integral $+0.06545050$ on the exact same events). The discrepancy decomposes cleanly into two discretization artifacts:
1. **Half-plane sign dead zone ($x_o = 0$):** On the 8-angle stencil, the samples closest to the $y$-axis sit at $\pm\pi/8$, so $\Delta x_{\min} = dr_0\sin(\pi/8) = 0.349\sigma$. Any photon with $|x_0| < 0.349\sigma$ fails to flip the sign of any of the 24 stencil points and contributes identically zero instead of $\operatorname{erf}(x_0/\sqrt{2}\sigma)$, underestimating `diff_full` by **$-15.07\%$** ($8.508\times 10^{-13}$ vs. $1.002\times 10^{-12}$; $A_{\rm full} = +0.02625$ vs. $+0.03091$) and `diff_ann` by **$-15.18\%$** ($6.318\times 10^{-13}$ vs. $7.449\times 10^{-13}$).
2. **Annulus inner-edge mismatch ($r_o = r_{\rm in} = 1.515\sigma$):** None of the three Gauss-Laguerre rings lies near $r_{\rm in}$ (ring 0 lies inside at $0.912\sigma$, ring 1 outside at $2.142\sigma$). Even at $r_{\rm true} = 0$, the 3-ring stencil gives cascade annular containment $w_1 + w_2 = 0.2889$ vs. the exact $e^{-1.515^2/2} = 0.3174$ ($-9.0\%$), causing a **$-7.05\%$** deficit in cascade annular flux ($6.111\times 10^{-12}$ vs. $6.574\times 10^{-12}$) and **$-4.07\%$** deficit in total annular flux `tot_ann` ($1.0917\times 10^{-11}$ vs. $1.1381\times 10^{-11}$, since the primary point source used the exact analytical `p_prim_ann` $= 4.807\times 10^{-12}$). Combining $(1 - 0.1518)/(1 - 0.0407) = 0.88420$ accounts identically for $+0.05787157 / +0.06545050 = 0.88420$.

Replacing the 3×8 stencil in `compute_psf_convolved_dipole` with exact analytical $x$-integration (`erf`/`erfc`) plus folded trigonometric Gauss-Legendre $y$-integration split cleanly at $|y|=r_{\rm in}$ and $|y|=r_{\rm ROI}$ completely eliminates both artifacts: on the exact Table C1 `1ES 0229+200` `H1a` $30\text{–}100\,\mathrm{GeV}$ events, production `(nq_mid=12, nq_cap=24)` yields **$A_{\rm ann} = +0.0654505027$** (`+0.06545`, Table C1 rounded to `+0.0655`) and $A_{\rm full} = +0.0309127161$, matching `(24, 48)` to $1.39\times 10^{-16}$ and independent direct 2D polar Gauss-Legendre integration `(8, 16, 16)` to $4.91\times 10^{-15}$ (full convergence table in Section 7, Table D3b). All Table A2, Table C1, and Section 7 dipole predictions have been recomputed with this exact integrator; every qualitative ordering and degeneracy-breaking separation among H1a–H4 holds (and strengthens slightly at $30\text{–}100\,\mathrm{GeV}$).

---

## 7. Section D: 4-Level Convergence Suite & 3-Model EBL Systematic Bracket

All numerical discretizations are verified across four levels (`L3 prod` $\to$ `L4 beyond`) on `1ES 0229+200` ($z=0.140, B_0=2.8\times 10^{-16}\,\mathrm{G}, \lambda_B=1\,\mathrm{Mpc}, t_{\rm act}=10^7\,\mathrm{yr}$, `Z26_FWHM1_thv0p5`):

| Convergence Axis | Level | $f_{\rm halo}(30\text{–}100\,\mathrm{GeV})$ | $\langle\Theta_{30\text{–}100}\rangle$ [deg] | $A_{\rm ann}(30\text{–}100\,\mathrm{GeV})$ | $\mathrm{SED}_{\rm PSF}(3\text{–}10\,\mathrm{GeV})$ [$\mathrm{TeV\,cm^{-2}\,s^{-1}}$] | L3 $\to$ L4 Shift |
|---|---|---:|---:|---:|---:|---|
| **D1. Photon Count $N_{\rm prim}$** | L1: $5{,}000$ | 0.5503 | 0.0271 | +0.0655 | $4.175\times 10^{-13}$ | |
| | L2: $10{,}000$ | 0.5358 | 0.0276 | +0.0639 | $4.105\times 10^{-13}$ | |
| | **L3 (prod): $20{,}000$** | **0.5297** | **0.0271** | **+0.0637** | **$4.101\times 10^{-13}$** | |
| | **L4 (beyond): $80{,}000$** | **0.5316** | **0.0273** | **+0.0647** | **$4.146\times 10^{-13}$** | **$0.36\% / 0.71\% / 1.61\% / 1.10\%$** |
| **D2. Step Fraction $f_{\rm step}$** | L1: $0.25$ | 0.5326 | 0.0273 | +0.0632 | $4.391\times 10^{-13}$ | |
| | L2: $0.10$ | 0.5369 | 0.0271 | +0.0649 | $4.372\times 10^{-13}$ | |
| | **L3 (prod): $0.05$** | **0.5297** | **0.0272** | **+0.0642** | **$4.349\times 10^{-13}$** | |
| | **L4 (beyond): $0.02$** | **0.5323** | **0.0268** | **+0.0647** | **$4.379\times 10^{-13}$** | **$0.48\% / 1.33\% / 0.77\% / 0.69\%$** |
| **D3. Azimuthal $n_\psi$** | L1: $16$ | 0.53440 | — | +0.06590 | $4.3898\times 10^{-13}$ | |
| | L2: $32$ | 0.53440 | — | +0.06590 | $4.3898\times 10^{-13}$ | |
| | **L3 (prod): $64$** | **0.53440** | — | **+0.06590** | **$4.3898\times 10^{-13}$** | |
| | **L4 (beyond): $128$** | **0.53440** | — | **+0.06590** | **$4.3898\times 10^{-13}$** | **$< 10^{-11}\%$** (exact to $>10$ sig. figs) |

**Table D3b — PSF Integration Quadrature Convergence & Direct 2D Polar Cross-Check on Table C1 `1ES 0229+200` `H1a` (`30–100 GeV`, $r_{\rm ROI}=0.40^\circ$, $\sigma_{\rm PSF}=0.10^\circ/1.515$, $r_{\rm in}=0.10^\circ$, $n_\psi=64$, identical MC events `seed=5000`, $N_{\rm prim}=25{,}000$):**

| PSF Integration Scheme | $A_{\rm full}$ | $A_{\rm ann}$ | `tot_ann` | `diff_ann` | $|A_{\rm ann} - A_{\rm ann}^{\rm L4}|$ |
|---|---:|---:|---:|---:|---:|
| *Legacy 3×8 Gauss-Laguerre (superseded)* | *+0.0262534449* | *+0.0578715658* | *1.09172712e-11* | *6.31799578e-13* | *$7.58\times 10^{-3}$ ($-11.58\%$)* |
| `L1`: 1D-`erf` + GL-$y$ `(4, 8)` | +0.0309135087 | +0.0654509856 | 1.13804530e-11 | 7.44861863e-13 | $4.83\times 10^{-7}$ |
| `L2`: 1D-`erf` + GL-$y$ `(8, 12)` | +0.0309127161 | +0.0654505030 | 1.13805347e-11 | 7.44861722e-13 | $3.03\times 10^{-10}$ |
| **`L3 (prod)`: 1D-`erf` + GL-$y$ `(12, 24)`** | **+0.0309127161** | **+0.0654505027** | **1.13805348e-11** | **7.44861722e-13** | **$1.39\times 10^{-16}$** |
| **`L4 (beyond)`: 1D-`erf` + GL-$y$ `(24, 48)`** | **+0.0309127161** | **+0.0654505027** | **1.13805348e-11** | **7.44861722e-13** | $0$ (ref) |
| **Direct `Polar2D` GL `(8, 16, 16)` cross-check** | **+0.0309127161** | **+0.0654505027** | **1.13805348e-11** | **7.44861722e-13** | **$4.91\times 10^{-15}$** |

Even on the sharpest PSF/ROI window in Table C1 (`GRAINE_3GeV`, $r_{\rm ROI}/\sigma_{\rm PSF} = 9.47$), `L3 (12, 24)` vs. `L4 (24, 48)` converges to $|A_{\rm ann}^{\rm L3} - A_{\rm ann}^{\rm L4}| = 6.15\times 10^{-13}$ ($A_{\rm ann} = +0.3655924043$) and $|A_{\rm full}^{\rm L3} - A_{\rm full}^{\rm L4}| = 4.00\times 10^{-13}$ ($A_{\rm full} = +0.2713638104$).

**Table D4 — 3-Model EBL Systematic Bracket (`1ES 0229+200` $z=0.140$ & `1ES 0502+675` $z=0.314$, $B_0=2.8\times 10^{-16}\,\mathrm{G}, 10^7\,\mathrm{yr}$):**

| EBL Model (`ebl_tables_z0p5.npz`) | `0229` $f_{\rm halo}(30\text{–}100)$ | `0229` $\langle\Theta_{30\text{–}100}\rangle$ | `0229` $A_{\rm ann}(30\text{–}100)$ | `0229` $\mathrm{SED}_{\rm PSF}(3\text{–}10)$ | `0502` $\mathrm{SED}_{\rm PSF}(3\text{–}10)$ | `0502` $\mathrm{SED}_{\rm PSF}(10\text{–}30)$ |
|---|---:|---:|---:|---:|---:|---:|
| **Saldana-Lopez et al. (2021)** [default] | 0.5351 | $0.0271^\circ$ | +0.0632 | $4.150\times 10^{-13}$ | $4.231\times 10^{-12}$ | $4.706\times 10^{-12}$ |
| **Domínguez et al. (2011)** | 0.5345 | $0.0288^\circ$ | +0.0671 | $4.219\times 10^{-13}$ | $4.291\times 10^{-12}$ | $4.815\times 10^{-12}$ |
| **Franceschini & Rodighiero (2017)** | 0.5219 | $0.0227^\circ$ | +0.0571 | $4.222\times 10^{-13}$ | $4.460\times 10^{-12}$ | $4.991\times 10^{-12}$ |
| **Full 3-EBL Spread** | $2.5\%$ | $23\%$ | $16\%$ | **$1.7\%$** | **$5.4\%$** | **$6.1\%$** |

---

## 8. Scope, Limitations & Weakest Step

1. **Validated Transport Engine vs. Unvalidated Summary-SED Proxy Bounds (Section 0 & Section A):** While the underlying 3D cascade transport code is quantitatively validated against Blunier+2026 (`CRbeam`/`CRPropa` Figs. 1, 2, A.1 to $0.86\text{–}1.21\times$), Aharonian+2023 (Fig. 3 to $0.90\text{–}1.03\times$), and Zhang+2026 (Table 1), Section A evaluates Pop I constraints via summary-SED ratios $R_{\max}$ (`PSF68` and `ROI3deg`) rather than raw-photon 2D Pass 8 Fermi-LAT likelihood refits. As Table A1c proves, absolute bounds shift by $3\text{–}4\times$ between `PSF68` and `ROI3deg` at $10^7\,\mathrm{yr}$ and by $2.5\text{–}3.5\times$ between $R=0.50$ and $R=0.25$ at $10\,\mathrm{yr}$ (plus $1.8\text{–}2.0\times$ for 5-source stacking). Accordingly, **all absolute Pop I bounds, Pop I+II compatibility windows (especially Window 2, where $R_{\rm cons}^{\rm ROI3^\circ}=0.55\text{–}0.85$ exceeds $R_{\rm cons}^{\rm PSF}=0.37\text{–}0.65$), and Section B2 threshold $\xi_{\rm LLD}$ limits are labeled as proxy estimates, not validated 95% CL likelihood limits**.
2. **Parametric LLD Cooling vs. Full 2D/3D Wave-Kinetic Feedback (Weakest Step):** Section B couples an analytic cooling rate calibrated to Alawashra et al. (2025)'s `1ES 0229+200` curve (`2.42%` $R$ residual, `1.92%` $L$ residual) with a Gaussian IGMF quenching ansatz rather than solving ab initio 3D nonlinear wave-kinetic/PIC feedback in inhomogeneous voids.
3. **Cubic Cell-Wise IGMF & Single-Species CMB Target:** Magnetic turbulence uses isotropic cubic cells of side $\lambda_B$ rather than a continuous Kolmogorov power spectrum, and IC scattering uses the exact KN CMB kernel (EBL IC contributes $<2\%$ at $1\text{–}300\,\mathrm{GeV}$).
4. **Sub-$10\,\mathrm{GeV}$ Pure-Cascade Dipole Convention:** In Section C, `GRAINE_3GeV` and `Fermi_3_10GeV` report pure-cascade dipoles $A_{\rm ann}^{\rm casc}$ ($E_{\min,\rm prim}=10\,\mathrm{GeV}$); experimental forecasts must multiply by the annulus cascade fraction $f_{\rm ann}^{\rm casc}(E)$ (whereas all $\ge 10\,\mathrm{GeV}$ entries already include exact primary dilution).

---

## 9. Primary References

1. **Aharonian et al. (H.E.S.S. Collaboration, 2023)**, *ApJL* 950, L16 — [https://iopscience.iop.org/article/10.3847/2041-8213/acd777](https://iopscience.iop.org/article/10.3847/2041-8213/acd777), [https://arxiv.org/abs/2306.05132](https://arxiv.org/abs/2306.05132) (Tables 1–4, Figs. 3, 6, 7; public wrapper `https://github.com/me-manu/simCRPropa`).
2. **Acciari et al. (MAGIC Collaboration, 2023)**, *A&A* 670, A145 — [https://arxiv.org/abs/2210.03321](https://arxiv.org/abs/2210.03321).
3. **Alawashra & Pohl (2022)**, *ApJ* 929, 67 — [https://arxiv.org/abs/2203.01022](https://arxiv.org/abs/2203.01022).
4. **Alawashra & Pohl (2024)**, *ApJ* 964, 82 — [https://arxiv.org/abs/2402.03127](https://arxiv.org/abs/2402.03127); **Alawashra, Vovk & Pohl (2024)**, *ApJ* 978, 95 — [https://iopscience.iop.org/article/10.3847/1538-4357/ad98f9](https://iopscience.iop.org/article/10.3847/1538-4357/ad98f9).
5. **Alawashra et al. (2025)** — [https://arxiv.org/abs/2507.02423](https://arxiv.org/abs/2507.02423).
6. **Alawashra & Pohl (2026)**, *Front. Astron. Space Sci.* 13, 1809225 — [https://doi.org/10.3389/fspas.2026.1809225](https://doi.org/10.3389/fspas.2026.1809225).
7. **Albert et al. (HAWC Collaboration, 2022)**, *ApJ* 929, 125 — [https://arxiv.org/abs/2106.03946](https://arxiv.org/abs/2106.03946).
8. **Alves Batista & Saveliev (2021)**, *Universe* 7, 223 — [https://arxiv.org/abs/2105.12020](https://arxiv.org/abs/2105.12020).
9. **Blunier, Neronov & Semikoz (2026)**, *A&A* — [https://arxiv.org/abs/2506.22285](https://arxiv.org/abs/2506.22285) (Tables 1, 2, A.1, Figs. 1, 2, A.1).
10. **Blunier, Neronov & Semikoz (2026)**, *A&A* — [https://arxiv.org/abs/2602.14764](https://arxiv.org/abs/2602.14764).
11. **Cerruti (2020)**, *Galaxies* 8(4), 72 — [https://arxiv.org/abs/2012.13302](https://arxiv.org/abs/2012.13302).
12. **Sotomayor Webar, Abed & Horns (2026)**, *A&A* — [https://arxiv.org/abs/2509.11996](https://arxiv.org/abs/2509.11996).
13. **Zhang, Chen & Errando (2026)**, *JCAP* — [https://arxiv.org/abs/2604.19916](https://arxiv.org/abs/2604.19916).
14. **EBL Optical Depth Tables (`me-manu/ebltable`):** Saldana-Lopez et al. (2021, *MNRAS* 507, 5144), Domínguez et al. (2011, *MNRAS* 410, 2556), and Franceschini & Rodighiero (2017, *A&A* 603, A34), cached locally in `ebl_tables_z0p5.npz`.
