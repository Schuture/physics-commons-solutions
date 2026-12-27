# PC-004778 (`partial`): Weak-Rate Freeze-Out Survival Bounds and Angular-Mixing Criteria for Dipolar $Y_e$ Asymmetry Driven by 3D Fornax LESA Neutrino Emission

## Scope and Why This Is `partial`

The full problem asks how often a resolved dipole in the angular distribution of electron fraction $Y_e$ survives in **unbound, neutrino-processed 3D CCSN ejecta** after charged-current freeze-out across progenitors and transport treatments, and whether it correlates with LESA direction and duration.

- **Direct 3D tracer/snapshot access was externally blocked:** Wang & Burrows (2024, `arXiv:2311.03446`) v2 Lagrangian tracers (Zenodo `10607997`) returned an **HTTP 403 anti-bot gate** (`/unblock`, never touched/bypassed), and the Garching CCSN archive data subdirectories (`Kresse2026_LESA/`, `Bollig2021/`, `Batziou2025/`, `Tamborra2014/`) returned **HTTP 401 Unauthorized** (password-protected, not bypassed).
- **What is computed here (quantitative proxy estimates):** Using the ungated, public **Princeton/Fornax 2019–2020 3D neutrino emission archive** ([`nu-emissions.3d`](https://www.astro.princeton.edu/~burrows/nu-emissions.3d/); Vartanyan, Burrows & Radice 2019b `arXiv:1906.08787`, Burrows et al. 2020 `arXiv:1909.04152`), comprising **9 angle-resolved spectral spherical-harmonic ($\ell \le 2$, 12 energy groups) models** ($9, 10, 12, 13, 14, 15, 19, 25, 60\,M_\odot$, $t_{\rm end} = 0.40\text{–}1.04\,\text{s}$ post-bounce) plus **2 additional energy-integrated models** ($11, 16\,M_\odot$; 11 total), we compute:
  1. The **exact spectrum-weighted charged-current equilibrium field** $Y_e^{\rm eq}(\hat{n}, t)$ (with exact all-orders Horowitz 2002 Eq. 22 weak magnetism/recoil and contiguous geometric energy-bin edges), its spherical-harmonic multipoles ($\ell = 0\text{--}6$), its luminosity-vs-mean-energy dipole cancellation/amplification, its alignment with the energy-integrated ELN dipole, and its block-bootstrap drift rate $\omega$ / coherence time $\tau_{\rm coh} = 1/\omega$.
  2. **Dynamical charged-current freeze-out ODE integration** along expanding adiabatic outflow rays ($\hat{n}_k$, $N_\Omega = 2048$ Gauss–Legendre) with exact $(n, p, \alpha)$ + radiation + relativistic $e^\pm$ entropy conservation ($s = 20, 50, 90\,k_B/\text{baryon}$), Fermi–Dirac $e^\pm$ captures, light-travel retardation, and **cancellation-free 3-species ($n, p, \alpha$) Saha NSE recombination** across 188 `(model, t_0, tau_exp)` configurations, yielding surviving post-freeze-out dipoles $\Delta Y_e^{(1),\infty}$, survival factors $\mathcal{S} = \Delta Y_e^{(1),\infty} / \Delta Y_e^{(1),{\rm eq}}(t_0)$, and alignment angles.
  3. **Exact analytical and numerical spherical advection–diffusion mixing bounds** quantifying the critical lateral turbulent angular diffusivity $D_{\Omega,\rm crit}$ required to damp $\Delta Y_e^{(1),\infty}$ below $0.02$, $0.01$, and $0.5\times$ its unmixed value.

**Explicitly NOT claimed:** This is a **neutrino-forcing proxy survival estimate** from one code/EOS/transport family (Fornax M1, initially non-rotating 1D progenitors, $t \le 1.04\,\text{s}$, no flavor oscillations), **not** a measurement of actual 3D hydrodynamic Lagrangian ejecta mass elements (no non-radial plume advection, fallback, shock deformation, $t > 1\,\text{s}$ Kelvin–Helmholtz cooling, or collective flavor conversion such as `arXiv:2610.10685`). Nor is the qualitative survival or LESA alignment of a hemispheric $Y_e$ asymmetry in 3D neutrino-driven ejecta claimed as new: that qualitative effect was anticipated by Tamborra et al. (2014, `arXiv:1402.5418`, Sec. 6) and already demonstrated in 3D hydrodynamic models `z9.6` and `s9.0` by Stockinger et al. (2020, `arXiv:2005.02420`, Sec. 4.4 and Fig. 8).

---

## Closest Prior Results and What Is New

1. **Tamborra et al. (2014, ApJ 792, 96, `arXiv:1402.5418`, Sec. 6):** Discovered LESA in 3D `Prometheus-Vertex` simulations and explicitly anticipated that a persistent LESA lepton-number emission dipole would imprint a hemispheric $Y_e$ asymmetry on the neutrino-heated ejecta (proton-rich toward the enhanced $\nu_e$ emission hemisphere and potentially neutron-rich in the anti-LESA hemisphere where the $\bar\nu_e$ flux peaks).
2. **Vartanyan, Burrows & Radice (2019, MNRAS 489, 2227, `arXiv:1906.08787`, Sec. 6):** Established that the LESA dipole axis (measured at **$500\,\text{km}$**, $\sim 2\,\text{ms}$ light-travel lag, distinct from the $250\,\text{km}$ / $0.83\,\text{ms}$ extraction radius of the 2020 public archive) correlates with the *inner proto-neutron star* $Y_e$ distribution at $25\,\text{km}$; contains no calculation of freeze-out or unbound-ejecta $Y_e$.
3. **Fujimoto & Nagakura (2019, `arXiv:1906.09553`; 2021, `arXiv:2101.09618`, accepted for publication in MNRAS):** Studied nucleosynthesis under parameterized *static* dipolar neutrino-emission asymmetries, distinct from our time-dependent 3D Fornax spherical-harmonic histories with dynamical freeze-out, $\alpha$-recombination, and turbulent angular-mixing bounds.
4. **Burrows et al. (2020, MNRAS 491, 2715, `arXiv:1909.04152`, Fig. 10):** Noted qualitative hemispheric dependence in $Y_e$ and established which models explode ($9, 10, 11, 12, 16, 19, 25, 60\,M_\odot$) versus fail to explode with a spiral SASI ($13, 14, 15\,M_\odot$).
5. **Stockinger et al. (2020, MNRAS 496, 2039, `arXiv:2005.02420`, Sec. 4.4 and Fig. 8; see also Figs. 6 and 9):** Already showed directly in 3D hydrodynamic `Vertex-Prometheus` simulations of the low-mass iron-core progenitors `z9.6` ($9.6\,M_\odot$, neutrino transport to $t_{\rm pb} \approx 0.45\,\text{s}$) and `s9.0` ($9.0\,M_\odot$, to $\approx 0.49\,\text{s}$) that a LESA-aligned hemispheric $Y_e$ asymmetry develops in neutrino-driven ejecta—proton-rich in the LESA dipole hemisphere and neutron-rich in the opposite (anti-LESA) hemisphere (spanning $0.39 \lesssim Y_e \lesssim 0.63$ in `z9.6`, which also produces early neutron-rich buoyant plumes in all directions, and $0.46 \lesssim Y_e \lesssim 0.58$ in `s9.0`, with neutrino reactions essentially ceasing by $r \gtrsim 250\,\text{km}$)—realizing the qualitative effect anticipated in Tamborra et al. (2014). Stockinger et al. (2020) did not extract spherical-harmonic $Y_e$ multipole amplitudes ($\Delta Y_e^{(1)}, \Delta Y_e^{(2)}, \ldots$), perform a multi-progenitor/multi-timescale freeze-out survey contrasting exploding and spiral-SASI models, or derive lateral angular-mixing suppression thresholds.
6. **Sieverding, Kresse & Janka (2023, `arXiv:2308.09659`, Sec. II.2):** Explicitly stated that LESA effects on neutrino-heated outflows beyond $\sim 2\,\text{s}$ remain unclarified.
7. **Wang & Burrows (2024, `arXiv:2311.03446`, Sec. IV.5):** Measured total ejecta mass and $^{56}\text{Ni}$ dipoles in 18 long-term 3D Fornax models, not $Y_e$ multipoles after freeze-out or correlation with LESA direction/duration.
8. **Viaux & Johns (2026, `arXiv:2604.21081`):** Derived an analytic sign-flip threshold $A_l^{(c)} = G_0 + A_q$ for the *energy-integrated emitted ELN luminosity per steradian* (explicitly *"not a neutrino number flux"*) on the 2023–2024 25-model Fornax ($r=500\,\text{km}$) and 8-model Garching sets. Note a minor normalization omission in `2604.21081` Eqs. (4)–(5), which omit $\sqrt{3/(4\pi)}$ and $\sqrt{5/(4\pi)}$ inconsistently with its own Eqs. (10)–(14) and (16); our implementation correctly includes those factors. Does not evaluate spectrum-weighted weak-rate $Y_e^{\rm eq}$, dynamical freeze-out, $\alpha$-recombination, or angular mixing.
9. **Roux, Tamborra & Mesiura (2026, `arXiv:2610.10685`):** 2D half-annulus QKE study finding direction-dependent flavor conversion enhances the LESA dipole by $5\text{–}10\%$ (independent of mass ordering).

**What is new here (narrowed scope):** The qualitative existence, survival past $r \sim 250\,\text{km}$, and LESA alignment of a hemispheric $Y_e$ asymmetry in 3D neutrino-driven ejecta were already anticipated by Tamborra et al. (2014) and shown in 3D hydrodynamic models (`z9.6`, `s9.0`) by Stockinger et al. (2020) (with qualitative hemispheric $Y_e$ contrast also noted in Burrows et al. 2020, Fig. 10). The novelty claimed here is restricted to our **reproducible quantitative proxy estimates** driven by the 12-group 3D Fornax spherical-harmonic emission archive ($t \le 1.04\,\text{s}$): (i) spectrum-weighted weak-rate equilibrium multipole amplitudes $\Delta Y_e^{(\ell),\rm eq}(t)$, luminosity-vs-spectral decomposition, and dipole coherence times across the 9 spectral models; (ii) a 188-configuration parameterized dynamical freeze-out survey (including exact all-orders Horowitz 2002 Eq. 22 weak magnetism, Fermi–Dirac $e^\pm$ captures, and 3-species Saha $\alpha$-recombination) quantifying surviving dipole amplitudes $\Delta Y_e^{(1),\infty}$ and survival factors $\mathcal{S}$ across exploding versus rotating spiral-SASI non-exploding models; and (iii) analytical and numerical spherical advection–diffusion mixing bounds ($D_{\Omega,\rm crit}$, $\tau_{\rm mix}$) tied to those 3D Fornax emission histories.

---

## Data Provenance and Verification

All 69 input files (**38.93 MB total**, SHA256 checksums recorded in [`data_manifest.json`](data_manifest.json)) were downloaded cleanly (HTTP 200) from:
- `https://www.astro.princeton.edu/~burrows/nu-emissions.3d/data/all.3D.lums.tar.gz` (11 models, 3 species, $A_{\ell m}(t)$ for $\ell \le 2$ at $\sim 1\,\text{ms}$ cadence, extracted at $r_{\rm emit} = 250\,\text{km}$ lab-frame)
- `https://www.astro.princeton.edu/~burrows/nu-emissions.3d/data/lum_spec_{9,10,12,13,14,15,19,25,60}M.h5` (9 models, 12 time-dependent lab-frame energy groups `g0..g11`, `egroup`, `degroup`, `eave`, `erms`, all $\ell \le 2$ real SH coefficients)
- `https://www.astro.princeton.edu/~burrows/nu-emissions.3d/data/grid.h5`, `all.3D.lum_spec.tar.gz`, `Angavedata_forPublic/`, `README_ALL.pdf`, `README_SPH.pdf`, `spectra_reader_ALL.py`

*(Excluded: `lum_spec_60M_r250.h5` returned HTTP 403; `lum_spec_60M.h5` returned HTTP 200 and matches `lum_60M_inu*.dat`.)*

**Conventions & sanity checks verified directly:**
- Solid-angle normalization matches `spectra_reader_ALL.py` and `Angavedata_forPublic/`: $A_{00}/\sqrt{4\pi} = L_{\rm tot}$ (in $10^{50}\,\text{erg s}^{-1}$), so directional flux at radius $r$ is $F_{\nu, i}(\hat{n}, t) = (4\pi r^2)^{-1} \sum_{\ell=0}^2 \sum_{m=-\ell}^{\ell} A_{\ell m}^{(i)}(t)\, Y_{\ell m}(\hat{n})$. For `10M` at $t=0.767\,\text{s}$: $\sum_i (A_{00}^{(i)}/\sqrt{4\pi})\Delta E_i = 141.9979 = L_{\rm angave}$ ($\times 10^{50}\,\text{erg s}^{-1}$) and $\sum_i (A_{00}^{(i)}/\sqrt{4\pi})\Delta E_i / (E_i\,\text{MeV}\to\text{erg}) = 7.2355\times 10^6 \times 10^{50}\,\text{s}^{-1} = 7.2355\times 10^{56}\,\text{s}^{-1} = N_{\rm angave}$ (exact).
- Real spherical harmonics use the Condon–Shortley phase convention of `scipy.special.lpmv` (matching `spectra_reader_ALL.py`). Physical dipole vector $\vec{d}_1 = \sqrt{3/(4\pi)}(-A_{1,1}, -A_{1,-1}, +A_{1,0})$, so $\Delta Y_e^{(1)} \equiv |\vec{d}_1|$ is the **half peak-to-trough hemispheric contrast** of the $\ell=1$ mode (pole-to-antipole contrast is $2\,\Delta Y_e^{(1)}$).
- `lum_spec_*.h5` vs `lum_*.dat`: max relative error is **$6.87\times 10^{-4}$** across all 9 models, occurring solely at the single initial 1D$\to$3D handoff frame $t = 0.0100\,\text{s}$ (25M: `8318.755` vs `8313.046`).
- Zero NaNs; zero non-monotonic timestamps (`dup=0`). Small negative monopole artefacts appear in `nu0` high-energy bin `g8` up to $t = 0.030\text{–}0.085\,\text{s}$ (`9M`: $0.053\,\text{s}$, `25M`: $0.085\,\text{s}$), and in higher bins `g9–g11` up to $t = 0.195\,\text{s}$ (`9M`), $0.229\,\text{s}$ (`60M`), $0.237\,\text{s}$ (`12M`), and $0.317\,\text{s}$ (`19M`). On reconstructed pixel fluxes at $t > 0.1\,\text{s}$, clamping negative spectral-bin artefacts changes the final $Y_e$ dipole by $\le 5.1\times 10^{-7}$ (`subbin_clamped_prod` vs `subbin_unclamped`, Table 4).

---

## Methods

### 1. Weak-Interaction Rates and Thermodynamics (`weak_rates.py`)
- Charged-current cross sections on free nucleons: $\sigma_{\rm LO}(E_\nu) = \sigma_0 (g_V^2 + 3 g_A^2)\, p_e E_e$ with $G_F = 1.1663787\times 10^{-11}\,\text{MeV}^{-2}$, $V_{ud} = 0.97373$, $g_A = 1.2754$, $\Delta = m_n - m_p = 1.29333\,\text{MeV}$, $m_e = 0.51100\,\text{MeV}$ ($\sigma_{\rm LO,coeff} = 9.4005\times 10^{-44}\,\text{cm}^2\,\text{MeV}^{-2}$; omitting the $+2.4\%$ inner radiative correction cancels in $Y_e^{\rm eq}$ and shifts $\Gamma$ by $2.4\%$).
- **Exact all-orders weak magnetism and nucleon recoil** (Horowitz 2002, Phys. Rev. D 65, 043001, `astro-ph/0109209`, Eq. 22):
  $$R(E_\nu) = \frac{c_v^2\!\left(1 + 4e + \tfrac{16}{3}e^2\right) + 3c_a^2\!\left(1 + \tfrac{4}{3}e\right)^2 \pm 4(c_v + F_2)c_a e\!\left(1 + \tfrac{4}{3}e\right) + \tfrac{8}{3}c_v F_2 e^2 + \tfrac{5}{3}e^2\!\left(1 + \tfrac{2}{5}e\right)F_2^2}{(c_v^2 + 3c_a^2)(1 + 2e)^3},$$
  with $e = E_\nu / M_N$, $c_v = 1$, $c_a = g_A = 1.2754$, $F_2 = \kappa_v = 3.70589$ (`+` for $\nu_e$, `-` for $\bar\nu_e$; strictly positive everywhere, zero artificial floor). At $E = 50, 81.5, 100\,\text{MeV}$, $R_{\bar\nu_e} = 0.6968, 0.5671, 0.5063$ (avoiding the $-11.7\% / -34.2\% / -54.4\%$ underprediction of the linear Eqs. 24–25 approximation). At $t_{\rm end}$, the exact fraction of $\lambda_{\bar\nu_e p}$ from $E > 50\,\text{MeV}$ (including the partial `g10` contribution above $50\,\text{MeV}$) is `0.6%` (`9M`), `2.6%` (`10M`), `3.3%` (`12M`), `14.4%` (`13M`), `17.3%` (`14M`), `18.8%` (`15M`), `7.3%` (`19M`), `6.0%` (`25M`), and `1.9%` (`60M`), whereas counting only bins with center $E_i > 50\,\text{MeV}$ (`g11` alone in `13–15M`) gives `0.7%–10.2%`.
- **Exact contiguous geometric energy-bin edges & intra-bin quadrature:** Because `egroup` in `lum_spec_*.h5` is the geometric center of log-spaced bins (`eg[i+1]/eg[i] = const`), edges are reconstructed identically via $E_{{\rm lo},i} = E_i / q_i$, $E_{{\rm hi},i} = E_i q_i$ with $q_i = \tfrac{1}{2}(r_i + \sqrt{r_i^2 + 4})$, $r_i = \Delta E_i / E_i$ (contiguous to $\sim 10^{-13}\,\text{MeV}$). Baseline uses 8-point Gauss–Legendre integration of $\sigma(E)/E$ across each bin (`subbin`), compared against bin-center evaluation (`center`).
- **Lepton captures & exact $(n, p, \alpha)$ entropy EOS:** Exact Fermi–Dirac $e^-$ and $e^+$ capture rates on free nucleons with $\eta_e = \mu_e/T$ fixed by charge neutrality in a photon + relativistic $e^\pm$ + non-relativistic **$(n, p, \alpha)$ Sackur–Tetrode mixture** in Saha NSE (including the $(n,p)$ mixing term $\ln 2$ and the entropy drop upon $\alpha$-recombination, keeping $T$ higher along fixed-entropy adiabats). Fixed-entropy adiabats $s(T,\rho,Y_e=0.5) = s_0 \in \{20, 50, 90\}\,k_B/\text{baryon}$ are anchored at $T_0 = 2.0\,\text{MeV}$ ($\rho_0 = 5.064\times 10^8, 1.126\times 10^8, 5.452\times 10^7\,\text{g cm}^{-3}$; spline entropy error $\le 4.95\times 10^{-7}\,k_B$).
- **Cancellation-free 3-species Saha NSE ($\alpha$-effect):** Direct solution for the **minority free nucleon** $u = \min(X_n, X_p) \ge 0$, with $y = \min(Y_e, 1-Y_e)$ and $\Delta Y = 1 - 2y \ge 0$:
  $$K\,u^2(u + \Delta Y)^2 = 2(y - u), \qquad X_\alpha = 2(y - u), \qquad K = 2 n_B^3 \lambda_N^9 e^{B_\alpha/T}.$$
  Eliminates catastrophic float64 cancellation in $X_n = 1 - Y_e - X_\alpha/2$ for proton-rich ejecta at low $T$ (`RK4` vs independent `Radau` max $|dY_e| = \mathbf{2.16\times 10^{-7}}$).

### 2. Dynamical Freeze-Out ODE and Angular Mixing (`analyze_pc004778.py`)
- Along each ray $\hat{n}_k$ ($32\times 64$ Gauss–Legendre grid), starting from equilibrium at $(t_0, r_0 = 50\,\text{km})$ with $t_{\rm ret}(t) = t - (r(t) - 250\,\text{km})/c$:
  $$\frac{dY_e}{dt} = (\lambda_{\nu_e n} + \lambda_{e^+ n}) X_n - (\lambda_{\bar\nu_e p} + \lambda_{e^- p}) X_p.$$
  Baseline wind trajectory (`exp_coast`): $r(t) = r_0 e^{(t-t_0)/\tau_{\rm exp}}$ up to $r = 3 r_0$, smoothly transitioning to constant coasting $v_c = 3 r_0/\tau_{\rm exp}$ with steady-wind mass conservation $\rho \propto (r^2 v)^{-1}$. Integrated via vectorized RK4 ($\Delta t = 0.5\,\text{ms}$) for $\min(t_{\rm end}-t_0,\,\max(10\tau_{\rm exp}, 0.25\,\text{s}))$ over $t_0 \in \{0.15, 0.25, \ldots, 0.85\}\,\text{s}$ (requiring $t_0 + \min(2.5\tau_{\rm exp}, 0.22\,\text{s}) \le t_{\rm end}$, zero extrapolation) and $\tau_{\rm exp} \in \{10, 30, 80, 200\}\,\text{ms}$ (**188 configurations**; unequal counts per model due to differing $t_{\rm end}$: `9M`: 30, `12M`: 27, `19M`: 26, `13M`: 22, `10M`: 21, `14M`/`15M`: 20, `25M`: 15, `60M`: 7).
- **Spherical advection–diffusion mixing equation:** To bound lateral turbulent mixing across the sphere, we solve both: (a) the **linearized no-$\alpha$, no-$e^\pm$ dipole ODE**, where $\nabla_{S^2}^2 Y_{1m} = -2 Y_{1m}$ decouples each dipole component $y_{1m}(t)$ as
  $$\frac{dy_{1m}}{dt} = \Gamma(t)\bigl[y_{1m}^{\rm eq}(t) - y_{1m}(t)\bigr] - 2 D_\Omega\, y_{1m}(t),$$
  integrated via an unconditionally stable exponential midpoint integrator (serving as a linear no-$\alpha$ upper bound, with exact steady-state rotating-dipole attenuation $\mathcal{R}_1(\mathrm{Da}, \omega\tau, \gamma_{\rm mix}\tau) = \mathrm{Da}/\sqrt{(\mathrm{Da} + \gamma_{\rm mix}\tau)^2 + (\omega\tau)^2}$, $\gamma_{\rm mix} = 2 D_\Omega$); and (b) the **full nonlinear ($\alpha$-recombined + $e^\pm$ + retardation) spherical advection–diffusion PDE**,
  $$\frac{\partial Y_e}{\partial t} = (\lambda_{\nu_e n} + \lambda_{e^+ n}) X_n(Y_e, T, \rho) - (\lambda_{\bar\nu_e p} + \lambda_{e^- p}) X_p(Y_e, T, \rho) + D_\Omega \nabla_{S^2}^2 Y_e,$$
  solved via Strang splitting (exact spherical-harmonic half-step damping $a_{\ell m} \mapsto e^{-\ell(\ell+1) D_\Omega h/2} a_{\ell m}$ through $\ell_{\max} = 6$ on `GL 16×32`, bracketing each RK4 reaction step) across $D_\Omega \in [0, 316]\,\text{s}^{-1}$ at $t_0 = 0.35\,\text{s}, \tau_{\rm exp} = 30\,\text{ms}$ ($\Delta t_{\rm mix} = 0.30\,\text{s}$; $0.266\,\text{s}$ for `25M`; `60M` ends at $0.398\,\text{s}$ and is excluded from Stage 3).

---

## Results

### Table 1: 11-Model Energy-Integrated ELN Luminosity Benchmark (`eln_11model_benchmark.csv`)
| Model | Class | $t_{\rm end}$ [s] | $t_c^{\rm exact}$ [s] | $t_c^{\rm ana}$ (1-st / 5-st) [s] | $q_{\rm anti}(t_c^{\rm exact})$ / $A_q$ | tilt [deg] | $\max(A_l/L_0)$ | med $\varepsilon$ ($t\ge 0.25$) | med $\omega_{\rm ELN}$ [rad/s] |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 9M | EXP | 1.042 | 0.085 | 0.240 / 0.240 | $-0.09 / 0.96$ | 11.5 | 0.229 | 4.14 | 3.09 |
| 10M | EXP | 0.767 | 0.238 | 0.252 / 0.255 | $-1.75 / 7.21$ | 12.8 | 0.185 | 2.24 | 1.89 |
| 11M | EXP | 0.693 | 0.102 | 0.104 / 0.129 | $+0.72 / 2.81$ | 48.2 | 0.142 | 2.80 | 2.56 |
| 12M | EXP | 0.903 | 0.158 | 0.246 / 0.249 | $-3.58 / 4.69$ | 6.1 | 0.168 | 2.36 | 3.48 |
| 13M | NON (SASI) | 0.771 | 0.275 | 0.406 / 0.406 | $-0.59 / 5.41$ | 9.7 | 0.072 | 1.00 | 5.28 |
| 14M | NON (SASI) | 0.742 | 0.327 | 0.328 / 0.504 | $+2.03 / 3.93$ | 4.5 | 0.077 | 1.03 | 5.66 |
| 15M | NON (SASI) | 0.738 | 0.079 | 0.082 / NaN* | $+0.13 / 1.56$ | 47.9 | 0.072 | 0.82 | 5.73 |
| 16M | EXP | 0.970 | 0.064 | 0.066 / 0.086 | $-1.03 / 2.45$ | 24.2 | 0.143 | 2.57 | 7.29 |
| 19M | EXP | 0.871 | 0.188 | 0.199 / 0.199 | $+1.57 / 8.49$ | 13.7 | 0.089 | 2.15 | 6.00 |
| 25M | EXP | 0.616 | 0.291 | 0.296 / 0.308 | $-0.24 / 7.65$ | 13.7 | 0.064 | 1.27 | 7.69 |
| 60M | EXP | 0.398 | 0.113 | 0.151 / 0.151 | $-2.65 / 3.76$ | 11.6 | 0.091 | 1.56 | 2.69 |

*All 11/11 models develop a negative energy-integrated ELN direction within $t \le 0.33\,\text{s}$. Where $t_c^{\rm exact} < t_c^{\rm ana}$ (notably `9M`, `12M`, `13M`, `60M`), the primary driver is an **opposite sign of the quadrupole at the anti-LESA pole** ($q_{\rm anti} < 0$: e.g., `12M` has $q_{\rm anti} = -3.58 = -76\%$ of $A_q$, with ${\rm ELN}(-\hat{d}) = -0.018$ already negative at $6.1^\circ$ tilt), violating `2604.21081` Eq. (11)/(14)'s $a_{20} = +A_q > 0$ assumption. Off-axis tilt dominates in `11M` ($48.2^\circ$) and `15M` ($47.9^\circ$, $q_{\rm anti} = +0.13$). `1-st` denotes our 1-timestep ($t\ge 50\,\text{ms}$) threshold check; `5-st` applies `2604.21081`'s 5-consecutive-timestep ($t > 30\,\text{ms}, G_0 > 0$) rule (`*15M` has $\min G_0 = -2.81 < 0$, yielding NaN).*

### Table 2: 9-Model Spectrum-Weighted Weak-Rate $Y_e^{\rm eq}(\hat{n}, t)$ Dipole ($t \ge 0.25\,\text{s}$, `ye_eq_dipole_9models.csv`)
| Model | Class | $\langle Y_e^{\rm eq}\rangle$ | WM shift | med $\Delta Y_e^{(1),\rm eq}$ (16–84% boot) | WM $\Delta_1$ shift | $\Delta_1/\Delta_{1,L\text{-only}}$ | med $\Delta Y_e^{(2),\rm eq}$ | med $\cos(\hat d_{Y_e^{\rm eq}}, \hat d_{\rm ELN})$ | med $\omega$ [rad/s] (boot) | $\tau_{\rm coh}$ [ms] |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 9M | EXP | 0.585 | +0.041 | 0.0830 (0.0770–0.0891) | $-3.3\%$ | 1.01 | 0.0256 | +1.000 | 3.11 (2.48–3.33) | 321 |
| 10M | EXP | 0.610 | +0.049 | 0.0511 (0.0484–0.0530) | $-2.5\%$ | 0.96 | 0.0087 | +1.000 | 1.73 (1.38–2.19) | 577 |
| 12M | EXP | 0.607 | +0.049 | 0.0486 (0.0461–0.0509) | $-9.5\%$ | 0.95 | 0.0104 | +1.000 | 3.48 (3.03–4.19) | 287 |
| 13M | NON | 0.617 | +0.061 | 0.0213 (0.0194–0.0223) | $+0.5\%$ | 0.94 | 0.0047 | +0.998 | 5.25 (4.81–6.24) | 191 |
| 14M | NON | 0.617 | +0.060 | 0.0217 (0.0209–0.0231) | $-1.1\%$ | 0.94 | 0.0046 | +0.999 | 5.48 (3.87–7.20) | 182 |
| 15M | NON | 0.620 | +0.060 | 0.0183 (0.0160–0.0206) | $-2.0\%$ | 0.94 | 0.0048 | +0.999 | 5.85 (3.88–7.35) | 171 |
| 19M | EXP | 0.601 | +0.052 | 0.0268 (0.0250–0.0280) | $+3.0\%$ | 0.94 | 0.0078 | +0.996 | 5.76 (4.93–7.24) | 174 |
| 25M | EXP | 0.606 | +0.053 | 0.0147 (0.0109–0.0188) | $-6.6\%$ | 0.95 | 0.0061 | +0.999 | 7.29 (6.61–7.94) | 137 |
| 60M | EXP | 0.612 | +0.047 | 0.0349 (0.0343–0.0354) | $-2.4\%$ | 0.96 | 0.0047 | +0.999 | 2.67 (2.13–2.77) | 374 |

**Key findings from Table 2 (Figs. 1–2):**
1. **Spectral energy dipoles only mildly modify the $Y_e^{\rm eq}$ dipole amplitude ($\Delta_1/\Delta_{1,L\text{-only}} = 0.94\text{–}1.01$, median $0.95$)** and preserve near-exact axis alignment with the energy-integrated ELN dipole ($\cos\theta = +0.996\text{ to }+1.000$). Thus the ELN luminosity vector $\hat{d}_{\rm ELN}$ is an accurate directional proxy for the weak-rate forcing dipole $\hat{d}_{Y_e^{\rm eq}}$ during $t \le 1.04\,\text{s}$.
2. **Exact all-orders weak magnetism shifts $\langle Y_e^{\rm eq}\rangle$ upward by $+0.041$ to $+0.061$** (largest in the hotter non-exploding `13–15M` accretion models), while shifting $\Delta Y_e^{(1),\rm eq}$ from **$-9.5\%$ (`12M`) to $+3.0\%$ (`19M`)** relative to its no-WM value.
3. **Exploding vs. non-exploding dichotomy:** Lower-mass exploding models (`9, 10, 12, 60M`) exhibit **2–4$\times$ larger** equilibrium dipoles ($\Delta Y_e^{(1),\rm eq} = 0.035\text{–}0.083$) and **2–3$\times$ longer coherence times** ($\tau_{\rm coh} = 287\text{–}577\,\text{ms}$) than non-exploding spiral-SASI models (`13, 14, 15M`: $\Delta Y_e^{(1),\rm eq} = 0.018\text{–}0.022$, $\tau_{\rm coh} = 171\text{–}191\,\text{ms}$). Higher-mass `19M` and `25M` sit in the intermediate/weak-forcing regime ($\tau_{\rm coh} = 137\text{–}174\,\text{ms}$).

![Time evolution of weak-rate equilibrium dipole](fig1_ye_eq_dipole_evolution.png)
![Luminosity-only vs full spectral dipole and alignment](fig2_spectral_vs_eln_dipole.png)

### Table 3: Post-Freeze-Out Surviving Dipole $\Delta Y_e^{(1),\infty}$ (`freezeout_ode_grid.csv`, $s = 50\,k_B/\text{baryon}$)

**By expansion timescale $\tau_{\rm exp}$ (exploding vs. non-exploding spiral-SASI):**
| $\tau_{\rm exp}$ [ms] | med $\Gamma_{\rm end}\tau_{\rm exp}$ | med $T_{\rm end}$ [MeV] | med $X_\alpha$ | EXP $n$ | EXP med $\Delta Y_e^{(1),\infty}$ | EXP frac $\ge 0.01$ / $\ge 0.02$ | EXP med $\mathcal{S}$ | NON $n$ | NON med $\Delta Y_e^{(1),\infty}$ | NON frac $\ge 0.01$ / $\ge 0.02$ | NON med $\mathcal{S}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | 0.0004 | 0.107 | 0.818 | 37 | **0.0252** | 0.78 / 0.68 | 0.80 | 18 | **0.0145** | 0.72 / 0.00 | 0.73 |
| 30 | 0.0080 | 0.178 | 0.870 | 34 | **0.0237** | 0.79 / 0.56 | 0.75 | 18 | **0.0110** | 0.56 / 0.00 | 0.56 |
| 80 | 0.0450 | 0.247 | 0.931 | 28 | **0.0204** | 0.64 / 0.54 | 0.64 | 13 | **0.0049** | 0.00 / 0.00 | 0.28 |
| 200* | 0.6958 | 0.435 | 0.944 | 27 | 0.0167 | 0.70 / 0.44 | 0.59 | 13 | 0.0018 | 0.08 / 0.00 | 0.15 |

*\*Caveat: $\tau_{\rm exp} = 200\,\text{ms}$ trajectories have **not** fully frozen out by $t_{\rm end}$ ($\max\Gamma_{\rm end}\tau_{\rm exp} = 4.62$, $\max T_{\rm end} = 0.704\,\text{MeV}$). For the strictly frozen subset ($\tau_{\rm exp} \le 80\,\text{ms}$), $\max(\Gamma_{\rm end}\tau_{\rm exp}) = 0.258$ and $\max(T_{\rm end}) = 0.390\,\text{MeV}$ (median at $80\,\text{ms}$ is $0.247\,\text{MeV}$).*

- **All 188 configurations combined (config-pooled):** Exploding (6 models, $n=126$): med $\Delta Y_e^{(1),\infty} = \mathbf{0.0228}$ (16–84%: $0.0056\text{–}0.0446$), frac $\ge 0.01 = 74\%$, $\ge 0.02 = 56\%$, med $\mathcal{S} = 0.74$, med $\cos\theta(\hat d_{Y_e^\infty}, \hat d_{Y_e^{\rm eq}}(t_{\rm fo})) = +0.995$. Non-exploding SASI (3 models, $n=62$): med $\Delta Y_e^{(1),\infty} = \mathbf{0.0058}$ (16–84%: $0.0017\text{–}0.0140$), frac $\ge 0.01 = 39\%$, $\ge 0.02 = \mathbf{0\%}$, med $\mathcal{S} = 0.58$, med $\cos\theta = +0.955$.
- **Equal-model-weighted medians** (guarding against unequal config counts `9M`: 30 vs `60M`: 7): Exploding **0.0233** vs. Non-exploding **0.0074**.
- **Strictly frozen subset ($\tau_{\rm exp} \le 80\,\text{ms}$):** Exploding ($n=99$): med **0.0237** ($\ge 0.01$: $75\%$, $\ge 0.02$: $60\%$); Non-exploding ($n=49$): med **0.0088** ($\ge 0.01$: $47\%$, $\ge 0.02$: $0\%$).
- **Late launches ($t_0 \ge 0.45\,\text{s}$):** Exploding ($n=59$): med **0.0352** ($\ge 0.01$: $86\%$, $\ge 0.02$: $76\%$); Non-exploding ($n=26$): med **0.0105** ($\ge 0.01$: $54\%$, $\ge 0.02$: $0\%$).
- **Post-freeze-out multipole hierarchy & LESA duration/direction correlation:** On the strictly frozen subset ($\tau_{\rm exp} \le 80\,\text{ms}$), the $\ell=1$ dipole dominates the $\ell=2$ quadrupole in $99\%$ of exploding configurations (median $\Delta_2/\Delta_1 = 0.258$) and $94\%$ of non-exploding configurations (median $\Delta_2/\Delta_1 = 0.375$). Across all 188 configurations, the frozen dipole aligns tightly with the ELN dipole at freeze-out (median $\cos\theta = +0.994$ exploding, $+0.963$ non-exploding). Across the 9 spectral models (`summary.json`), longer LESA coherence time $\tau_{\rm coh}$ correlates strongly with larger frozen dipoles (Spearman $\rho = +0.783, p = 0.013$ for $\tau_{\rm exp} \le 80\,\text{ms}$; $\rho = +0.800, p = 0.010$ at $\tau_{\rm exp} = 80\,\text{ms}$) and higher slow-expansion survival $\mathcal{S}(t_{\rm fo})$ at $\tau_{\rm exp} = 80\,\text{ms}$ ($\rho = +0.783, p = 0.013$).
- **Physical mechanism (Fig. 3):** Once $\tau_{\rm exp} \gtrsim \tau_{\rm coh}/2$, the faster spiral-SASI dipole rotation in `13–15M` ($\tau_{\rm coh} \approx 171\text{–}191\,\text{ms}$) time-averages the weak-rate forcing, slashing survival from $\mathcal{S}=0.73$ ($\tau=10\,\text{ms}$) to $0.28$ ($\tau=80\,\text{ms}$) and $0.15$ ($\tau=200\,\text{ms}$), eliminating **all** dipoles $\ge 0.01$ at $\tau_{\rm exp} = 80\,\text{ms}$ (and all $\ge 0.02$ everywhere). By contrast, quasi-stationary LESA in `9, 10, 12M` preserves robust dipoles (pole-to-pole $\sim 0.06\text{–}0.09$), while fast-drifting exploding `25M` ($\tau_{\rm coh}=137\,\text{ms}$) behaves like the SASI models.

**Physics ablations (`physics_ablations.csv`, $t_0 = 0.35\,\text{s}, \tau_{\rm exp} = 30\,\text{ms}$, 8 models excluding `60M`):**
- Baseline ($\alpha$, exact H02 WM, $e^\pm$, retardation, $r_0=50\,\text{km}$, $s=50$): med $\langle Y_e\rangle = 0.5619$, med $\Delta_1 = 0.0158$ `[0.0112, 0.0562]`.
- **$\alpha$-effect is the largest damping term:** turning it off raises med $\langle Y_e\rangle \to 0.6138$ and med $\Delta_1 \to 0.0254$ (**+61%**; i.e., $\alpha$-locking damps $\Delta_1$ by **38%**).
- **Weak magnetism:** turning WM off lowers med $\langle Y_e\rangle \to 0.5314$ (`-0.030`) and med $\Delta_1 \to 0.0136$.
- **Trajectory & launch radius:** homologous linear coasting (`r ~ 1+t/tau, rho ~ r^-3`) drops med $\Delta_1$ to $0.0084$; launching deeper at $r_0 = 30\,\text{km}$ (longer exposure + lower $\langle Y_e\rangle = 0.5209$) drops med $\Delta_1$ to $0.0071$; $r_0 = 80\,\text{km}$ raises it to $0.0188$.
- **Non-equilibrium neutron-rich initialization ($Y_e(t_0) = 0.30$, motivated by Stockinger et al. 2020, Fig. 9):** lowers med $\langle Y_e\rangle \to 0.5517$ and med $\Delta_1 \to 0.0152$ `[0.0111, 0.0376]`, with the largest reduction on lower-luminosity `9M` (reducing `max_d1_inf` from `0.0562` to `0.0376`, $-33\%$).
- **Minor effects:** entropy $s = 20\text{–}90\,k_B$ shifts med $\Delta_1$ over $0.0143\text{–}0.0165$; $e^\pm$ captures shift med $\Delta_1$ by $0.0004$; light-travel retardation shifts it by $3\times 10^{-5}$.

![Post-freeze-out dipole vs tau_exp and launch epoch](fig3_freezeout_survival.png)

### Spherical Angular-Mixing Survival Bounds (`mixing_survival_bounds.csv`, Fig. 4)
At $t_0 = 0.35\,\text{s}, \tau_{\rm exp} = 30\,\text{ms}$ ($\Delta t_{\rm mix} = 0.30\,\text{s}$; $0.266\,\text{s}$ for `25M`), including $\alpha$-recombination and $e^\pm$ captures substantially tightens the mixing thresholds relative to the linearized no-$\alpha$ upper bound, and fully reconciles Stage 3 with Table 3 (`NON: 0% >= 0.02`). In the **full nonlinear ($\alpha + e^\pm$) spherical advection–diffusion** solver, lateral turbulent mixing halves the unmixed dipole at **$D_{\rm half}^{\rm nl} = 1.21\text{–}1.40\,\text{s}^{-1}$** (median $1.25\,\text{s}^{-1}$ exploding, $1.27\,\text{s}^{-1}$ non-exploding; linearized no-$\alpha$ upper bound **$D_{\rm half}^{\rm lin} = 1.25\text{–}1.54\,\text{s}^{-1}$**, median $1.34$ / $1.40\,\text{s}^{-1}$). The nonlinear $D_{\rm half}^{\rm nl}$ lies closer to pure diffusive free decay $\ln 2/(2\Delta t_{\rm mix}) = 1.16\,\text{s}^{-1}$ ($1.30\,\text{s}^{-1}$ for `25M`) because $\alpha$-locking shuts off weak-rate re-forcing earlier. Crucially, $D_{\rm half}$ and $D_{\rm crit}$ scale **inversely with the constant-$D_\Omega$ window $\Delta t_{\rm mix}$**; in the post-freeze-out diffusive limit ($t > t_{\rm fo}$), the invariant suppression parameter is the post-freeze-out **mixing optical depth** $\tau_{\rm mix,post\text{-}fo} = 2\int_{t_{\rm fo}}^\infty D_\Omega(t)\,dt$ (half-damping at $\ln 2 \approx 0.693$, verified $0.684$ on `10M` and $0.680$ on `15M` for constant $D_\Omega$). For radially decaying diffusivity $D_\Omega(t) = D_0 (r_0/r(t))^p$ in an expanding wind (`summary.json`), pre-freeze-out competition with active weak-rate forcing already attenuates the dipole prior to $t_{\rm fo}$, shifting half-damping on `10M`/`15M` to $\tau_{\rm mix,post\text{-}fo} = 0.596/0.591$ ($\tau_{\rm mix,tot} = 0.944/1.099$) for $p=1$ and $\tau_{\rm mix,post\text{-}fo} = 0.427/0.418$ ($\tau_{\rm mix,tot} = 1.491/2.241$) for $p=2$.

| Model | Class | $\Delta t_{\rm mix}$ [s] | $\Delta_1(0)$ (nl / lin) | $D_{\rm half}$ (nl / lin) [$\text{s}^{-1}$] | $D_{\rm crit}(0.02)$ (nl / lin) [$\text{s}^{-1}$] | $D_{\rm crit}(0.01)$ (nl / lin) [$\text{s}^{-1}$] |
|---|---|---:|---:|---:|---:|---:|
| 9M | EXP | 0.300 | 0.0562 / 0.0766 | 1.21 / 1.25 | **1.80** / 2.44 | **3.01** / 3.75 |
| 10M | EXP | 0.300 | 0.0329 / 0.0470 | 1.23 / 1.34 | **0.88** / 1.66 | **2.12** / 3.07 |
| 12M | EXP | 0.300 | 0.0349 / 0.0466 | 1.25 / 1.33 | **1.00** / 1.63 | **2.26** / 3.02 |
| 13M | NON (SASI) | 0.300 | 0.0134 / 0.0227 | 1.27 / 1.40 | **0.00** / 0.25 | **0.53** / 1.66 |
| 14M | NON (SASI) | 0.300 | 0.0124 / 0.0224 | 1.28 / 1.42 | **0.00** / 0.23 | **0.39** / 1.66 |
| 15M | NON (SASI) | 0.300 | 0.0126 / 0.0218 | 1.27 / 1.40 | **0.00** / 0.17 | **0.42** / 1.57 |
| 19M | EXP | 0.300 | 0.0182 / 0.0289 | 1.26 / 1.38 | **0.00** / 0.72 | **1.09** / 2.12 |
| 25M | EXP | 0.266 | 0.0112 / 0.0187 | 1.40 / 1.54 | **0.00** / 0.00 | **0.22** / 1.40 |

With $\alpha$-recombination included, only strong-LESA exploding models (`9, 10, 12M`) start above $0.02$ at $t_0 = 0.35\,\text{s}, \tau_{\rm exp} = 30\,\text{ms}$ ($D_{\rm crit}^{\rm nl}(0.02) = 0.88\text{–}1.80\,\text{s}^{-1}$), whereas `19M`, `25M`, and all three non-exploding spiral-SASI models (`13–15M`) already fall below $0.02$ at $D_\Omega = 0$ and drop below $0.01$ at $D_{\rm crit}^{\rm nl}(0.01) = 0.22\text{–}1.09\,\text{s}^{-1}$ ($0.39\text{–}0.53\,\text{s}^{-1}$ for `13–15M`). Cross-checks on `10M` with no $\alpha$-effect and no $e^\pm$ captures confirm full ray ODE vs. linear multipole PDE at $D_\Omega = 0$ agrees to $0.05\%$ ($0.04694$ vs. $0.04697$), and Strang-split spectral diffusion vs. linear multipole PDE at $D_\Omega = 1.34\,\text{s}^{-1}$ agrees to $0.25\%$.

![Spherical advection-diffusion survival curves](fig4_mixing_survival_curves.png)

---

## Verification, Analytic Limits, and Convergence Table

**Stage 0 unit & analytic checks (`summary.json`, `weak_rates.py`):**
- Detailed balance ($\nu_e n \leftrightarrow p e^-$ and $\bar\nu_e p \leftrightarrow n e^+$, both with and without exact H02 Eq. 22 weak magnetism, with Fermi–Dirac Pauli blocking at $T=2.0\,\text{MeV}, \eta_e = 0.0079$): max rel. err **$4.21\times 10^{-16}$**.
- Exact H02 Eq. (22) $O(e)$ slope matches Eq. (23) analytically ($< 10^{-3}$), strictly positive at $E = 200\,\text{MeV}$ ($R_{\bar\nu_e} > 0.25$).
- Entropy round-trip with exact $(n, p, \alpha)$ mixing ($s = 20, 50, 90\,k_B$, $T=1.0\,\text{MeV} \to \rho \to T$): max err **$4\times 10^{-10}\,\text{MeV}$**.
- Cancellation-free vectorized Saha vs scalar exact solver across $T = 0.65, 0.35, 0.20\,\text{MeV}$: max err **$3.39\times 10^{-14}$**.
- GL $32\times 64$ SH orthonormality ($\ell \le 6$): **$7.66\times 10^{-15}$**; synthetic dipole recovery: amp err **$2.78\times 10^{-17}$**, axis $1-\cos\theta = \mathbf{0.0}$.
- Exact rotating-dipole spherical mixing solution vs exponential midpoint integrator: rel. err **$1.88\times 10^{-5}$**.
- Strang-split nonlinear ($\alpha + e^\pm$) mixing convergence on `10M` ($D_\Omega = 1.0\,\text{s}^{-1}$): $\ell_{\max}=6$ vs $12$ diff **$8.11\times 10^{-13}$**, $\Delta t = 0.5$ vs $0.25\,\text{ms}$ diff **$1.12\times 10^{-7}$**, `GL 16×32` vs `GL 32×64` diff **$1.39\times 10^{-9}$**.
- **Independent ODE solver check (`RK4 dt=0.5 ms` vs `scipy.integrate.solve_ivp` `Radau`, `rtol=1e-9, atol=1e-11`, scalar exact Saha)** on 4 rays of `10M`: max $|dY_e| = \mathbf{2.16\times 10^{-7}}$.
- Lepton-capture adiabat spline at $Y_e = 0.52$ vs reference $Y_e = 0.50$: rel. err $3.8\text{–}4.1\times 10^{-3}$ (with $e^\pm$ captures themselves affecting $\Delta_1$ by only $4\times 10^{-4}$).

### Table 4: Convergence & Numerical Sensitivity (`convergence_table.csv`, $t_0=0.35\,\text{s}, \tau_{\rm exp}=30\,\text{ms}$)
| Axis | Setting | `10M` $\Delta Y_e^{(1),\infty}$ | `10M` $\langle Y_e\rangle$ | `15M` $\Delta Y_e^{(1),\infty}$ | `15M` $\langle Y_e\rangle$ |
|---|---|---:|---:|---:|---:|
| Angular grid | GL `8×16` (128) | 0.03286712 | 0.57826871 | 0.01259682 | 0.55617845 |
| Angular grid | GL `16×32` (512) | 0.03286711 | 0.57826872 | 0.01259682 | 0.55617844 |
| Angular grid | **GL `32×64` (2048, prod)** | **0.03286710** | **0.57826872** | **0.01259682** | **0.55617844** |
| Angular grid | GL `64×128` (8192, refined) | 0.03286710 | 0.57826872 | 0.01259682 | 0.55617844 |
| Angular grid | Fibonacci 2048 (indep.) | 0.03287160 | 0.57826884 | 0.01259122 | 0.55617840 |
| ODE step | `dt = 4.00 ms` | 0.03283534 | 0.57826977 | 0.01260097 | 0.55617577 |
| ODE step | `dt = 2.00 ms` | 0.03286433 | 0.57826346 | 0.01259704 | 0.55617543 |
| ODE step | `dt = 1.00 ms` | 0.03286741 | 0.57826993 | 0.01259749 | 0.55617846 |
| ODE step | **`dt = 0.50 ms` (prod)** | **0.03286710** | **0.57826872** | **0.01259682** | **0.55617844** |
| ODE step | `dt = 0.25 ms` (refined) | 0.03286732 | 0.57826865 | 0.01259670 | 0.55617842 |
| Bin/clamp | `center_clamped` | 0.03297288 | 0.57754475 | 0.01266138 | 0.55571961 |
| Bin/clamp | **`subbin_clamped` (prod)** | **0.03286710** | **0.57826872** | **0.01259682** | **0.55617844** |
| Bin/clamp | `subbin_unclamped` | 0.03286672 | 0.57826920 | 0.01259732 | 0.55617913 |
| Time cadence | `stride = 10 ms` | 0.03298382 | 0.57836429 | 0.01191888 | 0.55617495 |
| Time cadence | `stride = 4 ms` | 0.03273371 | 0.57821469 | 0.01260252 | 0.55617172 |
| Time cadence | `stride = 2 ms` | 0.03283377 | 0.57825018 | 0.01261575 | 0.55619169 |
| Time cadence | **`stride = 1 ms` (prod)** | **0.03286710** | **0.57826872** | **0.01259682** | **0.55617844** |

*(Note: `15M` has spiral-SASI oscillation period $\sim 50\text{–}100\,\text{ms}$, so `stride = 10 ms` shifts $\Delta_1$ by $5.4\%$, confirming the value of the full $1\,\text{ms}$ cadence.)*

---

## Weakest Step and What Remains Open

- **Weakest step:** Replacing 3D non-radial hydrodynamic ejecta trajectories (turbulent plumes, asymmetric shock revival, fallback, and Kelvin–Helmholtz wind evolution past $1\,\text{s}$) with parameterized 1D ballistic radial rays ($\tau_{\rm exp}, r_0, s$) initialized in local equilibrium plus a spatially uniform spherical diffusivity $D_\Omega$. As Stockinger et al. (2020, Sec. 4.4, Fig. 9) show in `z9.6`, fast early buoyant plumes starting neutron-rich ($Y_e \sim 0.25\text{–}0.35$) near the gain radius can freeze out well below local equilibrium, while subsequent advection mixes ejecta spatially. In our proxy sensitivity suite, changing `exp_coast` to `linear` or $r_0 = 50 \to 30\,\text{km}$ shifts the median $\Delta Y_e^{(1),\infty}$ by a factor of $\sim 2\times$ (`0.0158 -> 0.0071–0.0084`). Secondary near-field effects omitted here are bounded as follows: finite-neutrinosphere flux factor $F_{\rm geom}(r) = 2/(1+\sqrt{1-R_\nu^2/r^2})$ (`1.072` at $r=50\,\text{km}$ for $R_\nu=25\,\text{km}$, verified $<0.3\%$ on $\Delta_1$), gravitational blueshift from $250 \to 50\,\text{km}$ (`1.035×` in energy, `1.07×` in $\sigma$, `1.15×` in flux for $1.4\,M_\odot$), and Lambertian finite-cone dipole factor ($\langle\cos\alpha\rangle = 0.882$ at $r/R_\nu=2$ vs. $0.667$ at $\infty$, meaning near-PNS flux dipoles can be slightly sharper than the $250\,\text{km}$ far-field value, partially offset by scattering halos and non-radial advection).
- **Still open:** While Stockinger et al. (2020) already showed a LESA-aligned hemispheric $Y_e$ asymmetry in two low-mass (`z9.6`, `s9.0`) `Vertex-Prometheus` models up to $t_{\rm pb} \approx 0.45\text{–}0.49\,\text{s}$, direct quantitative measurement of mass-weighted angular multipoles of frozen-out $Y_e$ in unbound 3D hydrodynamic ejecta—and their survival incidence and LESA correlation across progenitor masses, late times **beyond $2\,\text{s}$**, multiple transport codes (Fornax, Prometheus-Vertex, CHIMERA, CoCoNuT), and EOS/rotation/flavor-conversion treatments—remains open (direct 3D tracer access was blocked here by Zenodo 403 and Garching 401 gates).

## Reproduction Command

```bash
bash run.sh
```
Runs from this directory on 1 CPU core (~7 min; downloads the 38.9 MB Princeton archive into `$DATA_DIR` if absent, defaulting to `${TMPDIR:-.cache}/pc004778/princeton`), executes all unit tests in `weak_rates.py`, verifies SH/ODE/Saha/Radau/nonlinear-mixing assertions, writes all CSV/JSON tables, and generates `fig1`–`fig4`.
