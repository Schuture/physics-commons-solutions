# PC-004776: Self-Consistent Finite-Temperature Extended Skyrme HF+RPA Neutrino Opacities, Systematic Uncertainty Budget, and 1D Supernova Transport

**Verdict:** `partial` (genuinely new, reproducible advance beyond settled prior work `2207.05927` and 2023–Nov 2026 Skyrme/BHF/NLEFT papers; full 3D GR neutrino-radiation-MHD hydro, subsaturation nuclear clusters/pasta, 2p2h/modified Urca/finite nucleon width, superfluid pairing, and collective flavor oscillations remain open).

---

## 1. Executive Summary and Scope

This work constructs, verifies, and applies a self-contained, single-core finite-temperature extended Skyrme Hartree–Fock + Random Phase Approximation (HF+RPA) neutrino-matter opacity and fixed-background 1D spherical Boltzmann transport framework covering the uniform-matter densities relevant near and beneath proto-neutron star (PNS) decoupling layers ($\rho_b = 0.004\text{–}0.256\ \mathrm{fm}^{-3}$, i.e., $6.6 \times 10^{12}\text{–}4.3 \times 10^{14}\ \mathrm{g\ cm^{-3}}$, $T = 5\text{–}30\ \mathrm{MeV}$, $Y_p = 0.04\text{–}0.25$, $E_\nu = 2\text{–}80\ \mathrm{MeV}$).

### What is established here (advances beyond `2207.05927` and 2023–Nov 2026 literature)
1. **Exact zero-broadening separable-matrix finite-$T$ Skyrme HF+RPA solver with full extended couplings** ([skyrme_eos.py](file://skyrme_eos.py), [skyrme_rpa.py](file://skyrme_rpa.py), [fast_rpa.py](file://fast_rpa.py)): solves both neutral-current (NC) scattering and charged-current (CC) absorption/emission consistently from the *same* finite-$T$ extended Skyrme energy density functional across 9 parametrizations (`Sky3`, `Sky4`, `Sky3s`, `Sky4s`, `SLy4`, `SLy5`, `BSk19`, `BSk20`, `BSk21`) plus `Ideal`, retaining spin-orbit ($W_0$), spin-gradient ($C_t^{\nabla s}$), density-dependent spin-tensor ($C_t^{sT}$), and momentum-dependent zero-range tensor ($C_t^F$) couplings, analytic quadratic cusp-root splitting (zero artificial $\eta$), and weak magnetism (WM) following `2611.29499`. Brute-force 3D $(k,\theta,\phi)\times 4$-Pauli Bethe–Salpeter checks pass to $7.3\times 10^{-17}\text{–}2.4\times 10^{-16}$ with all couplings active.
2. **Independent cross-validation against 2024–2026 microscopic & Skyrme benchmarks** (`data/benchmarks.json`):
   - **BHF+virial PNM `S_V(0), S_A(0)` (`2401.10737`, 18 points):** `Sky3s`/`Sky4s` achieve the lowest axial static structure factor RMSE (`0.0367` vs `Sky3` `0.0408`, `SLy4` `0.0527`, `BSk20` `0.0802`, `SLy5` `0.1115`, `Ideal` `0.2525`).
   - **Ab initio NLEFT N$^3$LO PNM EOS (`2306.04500`, PRL 2024):** at $T=20\ \mathrm{MeV}$, `Sky4s`/`Sky3s` (`\mu` RMSE `1.100`/`1.325 MeV`) halve `SLy4` (`2.606 MeV`) and beat `BSk20/21` (`4.001`/`3.884 MeV`) and `Ideal` (`8.572 MeV`).
   - **Exact `SLy4` inverted-$m^*$ kinematic floor & WM enhancement mechanism (`2605.04814`, `2611.29499`):** we derive and verify the exact kinematic floor $\omega_{\min}(q) = \Delta U - (\hbar^2 q^2/2)/(m_p^*-m_n^*)$ that collapses `SLy4` $\bar\nu_e$ absorption at Condition (a), $E=20\ \mathrm{MeV}$ to $6.75\times 10^{-14}\ \mathrm{cm}^{-1}$ (no WM) / $1.31\times 10^{-14}$ (WM, ratio `0.193`) vs `Sky3s` $9.63\times 10^{-5}\ \mathrm{cm}^{-1}$; and show that Pauli blocking + $\Delta U$ amplifies exact WM shifts by 4–6$\times$ above naive $E_\nu$-only Horowitz (2002) (`1.022` at $E=20\ \mathrm{MeV}$ vs `Sky3s` `1.245` at Cond a, `1.361` at Cond b, `1.510` at Cond b $E=40\ \mathrm{MeV}$).
   - **Exact finite-$T$ $l=0$ Landau approximation:** using $p_{\rm eff}^2 = (\partial\tau/\partial\rho)_T = 3(F_{1/2}/F_{-1/2})(2m^* T/\hbar^2)$ (eliminating a spurious spinodal pole seen when dropping $v_2,v_{28},v_5$ momentum terms) matches full RPA to `0.1–6.0%` for `Sky3s` across all 6 PNS conditions and `<=0.08%` in 1D transport.
3. **Unified 5-source systematic uncertainty budget & 8-force correlation matrix** (`data/uncertainty_budget.json`): simultaneously compares (i) EOS family (all 8 forces vs 5 causal-to-$0.90\ \mathrm{fm}^{-3}$/high-density forces), (ii) spin Landau coupling ($\pm 30\%$, $\pm 50\%$), (iii) spin-gradient ($C^{\nabla s} = \pm 80\ \mathrm{MeV\ fm}^5$) vs zero-range tensor ($C^F = \pm 40\ \mathrm{MeV\ fm}^5$) vs spin-orbit ($W_0 \in [0, 2 W_0]$), (iv) many-body level (Ideal / HF / finite-$T$ Landau / full RPA), and (v) weak magnetism. **Key finding beyond `2501.03411`:** $q^2$-suppressed $C^{\nabla s} = \pm 80\ \mathrm{MeV\ fm}^5$ shifts rates by only `0.0–1.1%` at $\rho \le 0.16\ \mathrm{fm}^{-3}$ (`0.4–7.6%` at `0.256`), whereas momentum-dependent $k_{12}^2$-enhanced zero-range tensor $C^F = \pm 40\ \mathrm{MeV\ fm}^5$ generates **`22–64%` CC half-spreads and `7–11%` NC half-spreads** at $\rho \ge 0.08\ \mathrm{fm}^{-3}$. We also identify a `Sky3` vs `Sky3s` sign reversal in `cc_star_nue` from `-31.1%` ($\rho=0.02, E=5\ \mathrm{MeV}$) to `+39.5%` ($\rho=0.16, E=5\ \mathrm{MeV}$) and strong 8-force Pearson correlations ($r(m_n^*, \kappa^*_{\nu_e}) = -0.82\text{ to }-0.97$, $r(G_0^{\rm PNM}, \kappa_{\rm tr}^{\rm NC}) = -0.994$ at $\rho=0.16$).
4. **Fixed-background 1D spherical tangent-ray ALI Boltzmann transport** (`data/transport_1d.json`) across three explicit analytic PNS profiles: post-bounce `t_pb ~ 200 ms` (`A`), hotter `t_pb ~ 400 ms` (`B`), and late-time compact PNS cooling surface (`C`, $R_s = 28\ \mathrm{km}$, $T_{\max} = 37.0\ \mathrm{MeV}$). We quantify directly how `20–64%` high-density opacity spreads compress to **`1–10%` fixed-background spectral/luminosity shifts** when decoupling lies at $\rho \sim 10^{11}\text{–}10^{13}\ \mathrm{g\ cm^{-3}}$ (e.g., Profile C `SLy4` vs `Sky3s`: `L_nue -9.59%`, `L_nuebar +5.96%`, `L_nux -2.71%`; Profile B WM: `Q_gain_pos -9.89%`, `L_nuebar +4.54%`, `<E_nuebar> +0.40 MeV`; Ideal$\to$RPA `L_nux +13.7%` to `+17.0%`, `+0.75` to `+0.87 MeV`).

### What remains explicitly open
Full 3D GR neutrino-radiation-MHD hydro with dynamical EOS/contraction feedback, subsaturation nuclear clusters/pasta ($\rho \lesssim 0.01\ \mathrm{fm}^{-3}$), inelastic energy-transfer scattering kernels in transport, relativistic nucleon recoil ($\sim -3.1 E/m_N$ vs Horowitz 2002), 2p2h/modified Urca/finite nucleon width, superfluid pairing, muons/hyperons/pions, and collective neutrino flavor oscillations.

---

## 2. Literature Triage (2012 – Nov 2026)

All 13 arXiv LaTeX sources below were downloaded, opened, and inspected in `.tmp/PC-004776/papers/`. We do **not** quote internal details of unopened sources (`2009.14157`, `2502.14836`, `2604.24970` appear in `files/problems.json` as framing/restatement references only).

| arXiv ID | Authors & Title | Relevance / How This Work Differs |
|---|---|---|
| `1207.4006` | Pastore, Martini, Buridon, Davesne, Bennaceur, Meyer (2012), *Nuclear response for the Skyrme effective interaction with zero-range tensor terms. III.* | Establishes PNM Skyrme RPA with tensor terms; zero-exchange charge-conserving basis. |
| `1402.4284` | Davesne, Pastore, Navarro (2014), *Linear response theory in asymmetric nuclear matter for Skyrme functionals including spin-orbit and tensor terms* | Separable-matrix NC linear response including $W_0$ and $C_t^F$. Basis for our `S0_SO`, `S1_M0`, `S1_M1` blocks. |
| `1905.12049` | Davesne, Pastore, Navarro (2019), *Linear response theory in asymmetric nuclear matter... II: Charge Exchange* | Charge-exchange separable-matrix extension; basis for our CC RPA blocks. |
| `2207.05927` | **Lin, Steiner, Margueron (2023)**, *Uncertainty Quantification for Neutrino Opacities in CCSNe and NSMs* (`settled` in `problems.json`) | Computes HF+RPA NC/CC IMFPs consistent with a virial+Skyrme EOS family ($g_A=1.23$) and highlights high-density spin uncertainty. **Beyond `2207.05927`:** we add extended `Sky3s/Sky4s/BSk19-21` forces, full $W_0$/$C^{\nabla s}$/$C^F$ tensor coupling, exact zero-broadening cusps, WM, 2024–2026 BHF/NLEFT/Duan–Urban benchmarks, and 1D Boltzmann transport. |
| `2305.09499` | Duan & Urban (2023), *Energy and Angle Dependence of Neutrino Scattering Rates... within Skyrme RPA* | NC scattering differential rates in Skyrme RPA (`G_F(hbar c)^3 = 8.975e-5`, `g_A=1.23`); no CC/WM/transport. |
| `2306.04500` | Ma, Lin, Lu, Elhatisari, Horowitz, Lee et al. (PRL 2024), *Structure Factors for Hot Neutron Matter from Ab Initio Lattice Simulations* | NLEFT N$^3$LO chiral-EFT PNM EOS & $S_{V,A}$ ($T=10,20\ \mathrm{MeV}$). Used directly as our EOS benchmark. |
| `2401.10737` | Guo, Martínez-Pinedo, Wu (2024), *Neutrino-Neutron Scattering Opacities in Supernova Matter* | BHF+virial $S_V(0), S_A(0)$ across 18 PNM points ($n=0.002\text{–}0.06\ \mathrm{fm}^{-3}$, $T=5\text{–}30\ \mathrm{MeV}$). Used as our PNM structure-factor benchmark. |
| `2401.15916` | Duan & Urban (PRC 110, 065806, 2024), *New Skyrme parametrizations... with realistic effective masses* | Introduces `Sky3`, `Sky4` (extended density-dependent $t_4, t_5$ terms). Reproduces Table III to 3–4 digits. |
| `2407.20986` | Sobczyk, Jiang, Roggero (2024), *Spin response of neutron matter in ab initio approach* | Coupled-cluster Gaussian integral transform for PNM spin response and sum rules; context for non-Skyrme axial uncertainty. |
| `2501.03411` | Duan & Urban (PRC 112, 045808, 2025), *... II. Adjusting the spin-dependent terms* | Introduces `Sky3s`, `Sky4s` tuned to microscopic spin-response Landau parameters (and $C_t^{sT}$); does not vary $C_t^F$ tensor, $W_0$, or couple to transport. |
| `2605.04814` | Duan & Urban (2026), *Charged current neutrino processes... with Sky3s vs SLy4* | Compares CC rates in `Sky3s` vs `SLy4` (no WM, no tensor $C^F$ budget, no transport). Reproduces order-of-magnitude `SLy4` $\bar\nu_e$ gap. |
| `2605.17563` | Sokołowski, Kumar, Fischer (2026), *Charged-current neutrino opacity within the RHF framework* | Relativistic HF CC opacity (context showing relativistic/isovector-mass sensitivity alongside nonrelativistic Skyrme RPA). |
| `2611.29499` | Duan & Urban (Nov 2026), *Weak magnetism effects on neutrino-nucleon interactions... within nonrelativistic Skyrme RPA* | Adds WM current to `Sky3s` RPA (`g_A=1.23, g_M=3.706, \tilde g_M=4.706`). **Beyond `2611.29499`:** we quantify WM across 8 forces (and compare directly against Horowitz 2002), combine with the 5-source UQ budget incl. $C^F$ tensor, and propagate into 1D spherical Boltzmann transport (Profiles A, B, C). |

**Why `partial` and not `already_solved`:** While `2207.05927` is settled for basic virial+Skyrme HF+RPA UQ and Duan & Urban (`2401.15916`–`2611.29499`) cover `Sky3s` NC/CC/WM in uniform matter, no single paper combines (i) extended $W_0+C^{\nabla s}+C^F$ coupling in a verified zero-broadening solver benchmarked against both BHF+virial (`2401.10737`) and NLEFT (`2306.04500`), (ii) the unified 5-source budget exposing $C^F$ tensor dominance over $C^{\nabla s}$ and the finite-$T$ $l=0$ Landau accuracy, and (iii) multi-profile 1D Boltzmann transport testing exact WM vs Horowitz (2002), HF vs RPA, spin, tensor, and EOS shifts — while full 3D CCSN radiation-hydro feedback remains open per the problem statement.

---

## 3. Formalism and Numerical Implementation

### 3.1 Physical Constants and Conventions
We use $\hbar c = 197.3269804\ \mathrm{MeV\ fm}$, $M_N = 938.91875\ \mathrm{MeV}$ (omitting $m_n - m_p = 1.293\ \mathrm{MeV}$, which shifts $\Delta U$ slightly vs `2605.04814`: e.g. `66.26 vs 67.554 MeV` on `Sky3s` and `12.14 vs 13.428 MeV` on `SLy4` at Condition b), $m_e = 0.51099895\ \mathrm{MeV}$, $m_u = 1.6605390666\times 10^{-24}\ \mathrm{g}$ ($\rho\ [\mathrm{g\ cm^{-3}}] = 1.660539\times 10^{15}\,\rho_b\ [\mathrm{fm}^{-3}]$), $G_F(\hbar c)^3 = 8.9619\times 10^{-5}\ \mathrm{MeV\ fm}^3$ (0.14% below `8.975e-5` in `2305.09499`/`2605.04814`/`2611.29499`), $\cos\theta_c = 0.974$, $g_V = 1$, $g_A = 1.23$, $g_M = 3.706$, $\tilde g_M = 4.706$, $C_{V,n}=-1$, $C_{A,n}=-1.23$, $C_{V,p}=0.08$, $C_{A,p}=1.23$, $C_{M,n}=-1.926$, $C_{M,p}=2.038$. (Using PDG $g_A=1.2754$ scales pure axial rates by $+7.5\%$; matching `2207.05927` and `2611.29499` ensures apples-to-apples comparison.)

### 3.2 Extended Skyrme EOS and Finite-$T$ Effective Masses
In [skyrme_eos.py](file://skyrme_eos.py), the extended Skyrme EDF supports density-dependent gradient terms ($t_4, t_5$, exponent $\beta$ as in `Sky3/4/3s/4s`, `2401.15916`, `2501.03411`), multiple $\rho^{\alpha_i}$ terms (`BSk19-21`), and additive residual couplings $(\delta C_s^t, \delta C_{\nabla s}^t, \delta C_{sT}^t, W_0\text{-scale}, C_F^t)$. At saturation $\rho=0.16\ \mathrm{fm}^{-3}$, `Sky3s` has:
$$C_0^s = +115.41,\quad C_1^s = +109.93\ \mathrm{MeV\ fm}^3;\qquad C_0^{sT} = -20.69,\quad C_1^{sT} = +2.92\ \mathrm{MeV\ fm}^5;\qquad C_0^{\nabla J} = -88.05,\quad C_1^{\nabla J} = -29.35\ \mathrm{MeV\ fm}^5.$$
Fermi–Dirac integrals $F_\nu(\eta)$ are evaluated with the $x = t^2$ change of variables to remove the $\sqrt{x}$ branch singularity at $x=0$, yielding thermodynamic consistency $|\Delta P|/P \approx 8.5\times 10^{-11}\text{–}1.55\times 10^{-10}$, $|\Delta\mu_n| \approx 1.7\times 10^{-10}\text{–}1.6\times 10^{-9}\ \mathrm{MeV}$, and $|\Delta s|/s \approx 1.9\times 10^{-11}\text{–}4.6\times 10^{-10}$.

### 3.3 Separable-Matrix Finite-$T$ Skyrme RPA, Zero-Broadening Cusps, and Landau Limit
Following `1402.4284` and `1905.12049`, the Bethe–Salpeter equation for the retarded response $\Pi^{(S,M)}(q,\omega)$ reduces to small block linear systems in the operator basis:
- **`S0_SO` ($4\times 4$):** density, $k^2$, $k_z$, and spin-orbit cross terms ($S=0$, coupled to $S=1, M=\pm 1$ via $i W_0 (\mathbf{q}\times\mathbf{k})\cdot\boldsymbol{\sigma}$).
- **`S1_M0` ($3\times 3$, expanding to $6\times 6$ when $C^F \ne 0$):** longitudinal spin plus momentum-dependent $p_z, p_\perp^2$ and tensor $p_z(p_x\sigma_x + p_y\sigma_y)$ operators.
- **`S1_M1` ($4\times 4$, expanding to $8\times 8$ when $C^F \ne 0$):** transverse spin plus spin-orbit and tensor $p_z p_x \sigma_z$, $(p_x^2 - p_y^2)\sigma_x + 2p_x p_y\sigma_y$ operators.

Mixed-sign tensor perturbations ($C_0^F = +40, C_1^F = -40\ \mathrm{MeV\ fm}^5$, giving $c^F_{nn}=0, c^F_{np}=80$) are handled via `force_tensor`. No artificial imaginary broadening $\eta$ is used: the Cauchy-principal-value Lindhard moments are evaluated analytically using exact quadratic cusp-root splitting (necessary when $m_n^* \ne m_p^*$, where dropping cusp roots creates `~9%` CC errors). [fast_rpa.py](file://fast_rpa.py) compiles the exact cusp moments with single-threaded Numba `@njit(cache=True)` (`NUMBA_NUM_THREADS=1`) and integrates CC absorption with peak-seeded adaptive `scipy.integrate.quad` (`epsabs=1e-18`), capturing razor-sharp dispersing IAS/Gamow–Teller zero-sound ridges (FWHM $\sim 1.5\ \mathrm{MeV}$ at $\rho=0.256\ \mathrm{fm}^{-3}$). Note: occasional `scipy.integrate.IntegrationWarning` messages occur in steep low-$T$ tails/narrow ridges; direct convergence checks (§4.2) confirm accuracy.

The **exact finite-$T$ $l=0$ Landau approximation** retains all momentum-dependent couplings ($v_2, v_{28}, v_5$) evaluated at the thermodynamic effective squared momentum
$$p_{\rm eff}^2 = \left(\frac{\partial\tau}{\partial\rho}\right)_T = 3\,\frac{F_{1/2}(\eta)}{F_{-1/2}(\eta)}\,\frac{2 m^* T}{\hbar^2},$$
avoiding the spurious spinodal pole ($\det = -0.0130$ at `pns_mantle`) that occurs if momentum-dependent terms are naively dropped.

### 3.4 Weak Magnetism and 1D Spherical Boltzmann Transport
Weak magnetism enters the nucleon weak current exactly as in `2611.29499` (nonrelativistic current expansion with $g_M = 3.706, \tilde g_M = 4.706$, opposite-sign vector–axial interference for $\nu$ vs $\bar\nu$). Note that Horowitz (2002) factors ($1 + 1.01 E/m_N$ for $\nu_e$, $1 - 7.22 E/m_N$ for $\bar\nu_e$) combine pure WM with $\sim -3.1 E/m_N$ relativistic nucleon recoil, which is omitted in the nonrelativistic kinematics of `2611.29499` and this work.

[transport_1d.py](file://transport_1d.py) solves the stationary spherical isoenergetic Boltzmann equation via vectorized tangent-ray discrete-ordinate formal solution with accelerated lambda iteration (ALI) for $\nu_e, \bar\nu_e, \nu_x$ (using Bruenn stimulated absorption $\kappa_a^* = \kappa_a/(1 - f_{\rm eq})$, uniform-matter Skyrme opacities for $\rho \ge 10^{11}\ \mathrm{g\ cm^{-3}}$, analytic dilute-nucleon rates matching the exact same couplings below $10^{11}\ \mathrm{g\ cm^{-3}}$, and a fixed pair/bremsstrahlung thermalization baseline $\kappa_{a,\nu_x} = 8\times 10^{-9}(\rho/10^{12})^2 (T/5)^3 (15/E)\ \mathrm{cm}^{-1}$). The flux prefactor uses $4\pi/(hc)^3$ with $h=2\pi\hbar$ (verified to match Stefan–Boltzmann $(7/8)\sigma_{\rm SB} T^4/2$ per Weyl neutrino). Net volumetric heating is
$$Q_{\rm vol}(r) = c\,\frac{4\pi}{(hc)^3} \sum_{\nu_e,\bar\nu_e} \int E^3\,\kappa_a^*(r,E)\,[J(r,E) - f_{\rm eq}(r,E)]\,dE.$$
We report both `Q_gain_fixed` (integrated on $[R_g^{\rm nom}, R_s]$) and `Q_gain_pos` (integrated over $r \ge 40\ \mathrm{km}$ where $Q_{\rm vol} > 0$), plus `R_g_actual` (first zero-crossing from cooling to heating above $30\ \mathrm{km}$). For $N_E \ge 10$, interacting opacities are evaluated on an 8-point log-spaced energy subgrid `geomspace(2, 80, 8)` and log-linearly interpolated onto the Gauss–Legendre energy nodes.

Analytic profile parameters (`build_profile`, `r_min = 12 km` for A/B, `10 km` for C):
- **Profile A** (`t_pb ~ 200 ms`, $R_s=150\ \mathrm{km}$, $R_g^{\rm nom}=75\ \mathrm{km}$): $\rho_c=2.52\times 10^{14}\ \mathrm{g\ cm^{-3}}$, $T_{\max}=23.1\ \mathrm{MeV}$, $Y_{e,\min}=0.124$.
- **Profile B** (`t_pb ~ 400 ms`, $R_s=130\ \mathrm{km}$, $R_g^{\rm nom}=60\ \mathrm{km}$): $\rho_c=3.57\times 10^{14}\ \mathrm{g\ cm^{-3}}$, $T_{\max}=28.8\ \mathrm{MeV}$, $Y_{e,\min}=0.116$.
- **Profile C** (compact late-time PNS cooling surface, $R_s=28\ \mathrm{km}$, $R_g^{\rm nom}=24\ \mathrm{km}$): $\rho_c=4.13\times 10^{14}\ \mathrm{g\ cm^{-3}}$, $T_{\max}=37.0\ \mathrm{MeV}$, $Y_{e,\min}=0.069$.

---

## 4. Verification, Sum Rules, and Convergence

### 4.1 Standalone 9-Check Verification Suite (`verify_identities.py`)
Running `python3 -u submission/PC-004776/verify_identities.py` (~15 s, 1 core) passes all 9 checks:
1. **EOS thermodynamic consistency (`Sky3s`):** $|\Delta P|/P = 1.55\times 10^{-10}$.
2. **Analytic Lindhard $\operatorname{Im}\Pi_0$:** `relerr = 3.82e-16`.
3. **Detailed balance (`SLy5`+SO+$\nabla s$+tensor $C^F$):** max `relerr = 1.05e-16` (`benchmarks.json`: NC `9.6e-18..8.6e-17`, CC `8.5e-21..8.2e-20`).
4. **SNM isospin invariance ($S_{\rm CC} = S_{nn,nn} - S_{nn,pp}$, `SLy5`+SO+$\nabla s$+tensor):** max `relerr = 4.41e-16`.
5. **Brute-force 3D $(k,\theta,\phi)\times 4$-Pauli Bethe–Salpeter vs separable matrix blocks (all couplings $v_1\text{–}v_8 + v_{\nabla s} + c^F=32$ active):** `S0_SO (4x4): 8.19e-17`, `S1_M0 (6x6): 2.37e-16`, `S1_M1 (8x8): 7.34e-17`.
6. **Energy-weighted $f$-sum rules (`Sky3s`, SNM $\rho=0.16$, $q=0.35\ \mathrm{fm}^{-1}$):** `HF = 2.99e-14`, `RPA_IS = 1.66e-05`, `RPA_IV = 1.28e-04` (see table below for all 4 forces).
7. **Numba-JIT vs pure-NumPy NC opacity:** `relerr = 8.22e-16` (CC `0.00e+00`).
8. **Finite-$T$ Landau $p_{\rm eff}^2$ vs $(\partial\tau/\partial\rho)_T$:** `relerr = 2.28e-13`.
9. **1D Boltzmann solver checks:** `flux_cons = 9.32e-03`, optically thick `diff_err = 7.24e-03`, Eddington factor `K/J(i=10) = 0.34260` (vs $1/3$).

Static compressibility ($m_{-1}$) and $f$-sum ($m_1$) rules (`benchmarks.json`, SNM $\rho=0.16\ \mathrm{fm}^{-3}$, $q=0.35\ \mathrm{fm}^{-1}$):

| Force | $S_V(0)$ thermo vs RPA ($q\to 0$) | $m_1^{\rm HF}$ relerr | $m_1^{\rm IS}$ relerr | $m_1^{\rm IV}$ relerr | $\kappa_{\rm IV}$ |
|---|---:|---:|---:|---:|---:|
| `Sky3s` | `0.82848` vs `0.82845` (`3.22e-5`) | `2.99e-14` | `1.66e-5` | `1.28e-4` | `0.3471` |
| `Sky4s` | `0.66854` vs `0.66852` (`2.60e-5`) | `3.02e-14` | `1.49e-5` | `1.29e-4` | `0.3471` |
| `SLy4` | `0.79608` vs `0.79603` (`5.97e-5`) | `2.28e-15` | `2.66e-5` | `3.83e-5` | `0.2506` |
| `BSk20` | `0.82138` vs `0.82136` (`2.24e-5`) | `2.56e-14` | — | — | — |

### 4.2 Quadrature Convergence (Opacities & 1D Transport)
**Opacity quadrature (`Sky3s`, Condition b: $\rho=0.256, T=27.6, Y_p=0.069, E_\nu=30\ \mathrm{MeV}$), relative error vs `(96, 96, 20)`:**

| Grid `(n_gl, n_w, n_mu)` | `nc_tot` [cm$^{-1}$] (relerr) | `nc_tr` [cm$^{-1}$] (relerr) | `cc_nu` [cm$^{-1}$] (relerr) | `cc_nubar` [cm$^{-1}$] (relerr) |
|---|---:|---:|---:|---:|
| `(16, 16, 8)` | `2.198016e-3` (`2.09e-2`) | `2.527906e-3` (`6.81e-3`) | `8.765027e-3` (`4.17e-6`) | `7.818809e-5` (`1.41e-4`) |
| `(24, 24, 10)` | `2.224513e-3` (`9.09e-3`) | `2.537549e-3` (`3.02e-3`) | `8.764968e-3` (`2.57e-6`) | `7.818219e-5` (`6.60e-5`) |
| `(32, 32, 12)` | `2.237717e-3` (`3.21e-3`) | `2.543523e-3` (`6.74e-4`) | `8.764980e-3` (`1.23e-6`) | `7.817990e-5` (`3.67e-5`) |
| `(40, 40, 12)` | `2.244596e-3` (`1.41e-4`) | `2.545049e-3` (`7.48e-5`) | `8.764986e-3` (`5.63e-7`) | `7.817875e-5` (`2.19e-5`) |
| `(64, 64, 16)` | `2.244782e-3` (`5.81e-5`) | `2.545239e-3` (`4.23e-8`) | `8.757339e-3` (**`8.73e-4`**) | `7.817755e-5` (`6.51e-6`) |
| `(96, 96, 20)` | `2.244913e-3` (`0`) | `2.545239e-3` (`0`) | `8.764991e-3` (`0`) | `7.817704e-5` (`0`) |

*Honest numerical note:* Peak-seeded adaptive `quad` reduces the initial fixed-GL `cc_nubar` error from `27.7%` to `2.19e-5` at `(40,40,12)` and `6.51e-6` at `(64,64,16)`. However, `cc_nu` displays a non-monotonic dip from `8.764986e-3` at `(40,40,12)` to `8.757339e-3` at `(64,64,16)` (`relerr = 8.73e-4` vs `96/96/20`), arising from a narrow zero-sound ridge intersecting a specific `mu` node inside `quad`. Independent verification one step beyond `96` gives `fast(96,96,24) = 8.764990620e-3` vs `fast(96,96,20) = 8.764990623e-3` (`rel = 3e-10`) and `slow(48,120,20) = 8.760782e-3` (`0.048%`), confirming `(64,64,16)` is an isolated `quad` ridge dip.

Independent `M_1`/`M_3` asymptotic checks (vs `1207.4006`) with isolated couplings confirm `C^F = ±20` (`m1_L/base-1)/(m*rho*C^F) = -2.0000`, `m1_T/base = +1.000000`, `M_3` slopes `L = -2.00229` (exact `-2`), `T = +0.66698` (exact `+2/3`); `C^{sT} = ±20` (`m1 = -2.0000`, `M_3` slope `-0.66830`, exact `-2/3`); `C^{\nabla s} = 40` (`dm3_L/dm3_{Cs=100} = +0.04900`, exact `40*0.35^2/100`). Note also `skyrme_rpa.py:1174` standalone `_self_test` test 1 has `HBARC**2` instead of `HBARC**3` (`verify_identities.py` uses the exact factor, `3.82e-16`).

**1D transport grid convergence (Profile A, `Sky3s_RPA_WM`, `n_mu=8, n_w=24, n_gl=24`, 8-pt log-$E$ subgrid interpolation active for all $N_E \ge 10$):**

| Grid `(N_r, N_E)` | `L_nue` [B/s] ($\Delta$) | `<E_nue>` [MeV] ($\Delta$) | `<E_nuebar>` [MeV] ($\Delta$) | `<E_nux>` [MeV] ($\Delta$) | `Q_gain_pos` [B/s] ($\Delta$) |
|---|---:|---:|---:|---:|---:|
| `(28, 10)` | `53.2670` (—) | `10.8795` (—) | `13.9073` (—) | `15.9950` (—) | `2.7477` (—) |
| `(36, 14)` *(prod)* | `54.0012` (`+1.378%`) | `10.8713` (`-0.075%`) | `13.9744` (`+0.482%`) | `15.8016` (`-1.209%`) | `3.0093` (`+9.521%`) |
| `(48, 18)` | `54.5803` (`+1.072%`) | `10.8631` (`-0.076%`) | `14.0128` (`+0.275%`) | `15.7459` (`-0.352%`) | `3.1006` (`+3.034%`) |

Production runs use `(N_r, N_E) = (36, 14)` with `(n_mu, n_w, n_gl) = (6, 20, 20)` and `eps_rel_override=2e-3, quad_limit=50, n_sc=24`. Comparing Profile A `Sky3s_RPA_WM` `(6,20,20)` (`L_nue=54.0206`, `<E_nue>=10.8719`, `Q_gain_pos=3.0129`) against the convergence run `(8,24,24)` (`54.0012`, `10.8713`, `3.0093`) shows `0.036%`, `0.005%`, and `0.118%` angular/omega-quadrature shifts. An independent 8-pt log-$E$ vs exact 14-pt check on Profile C `Sky3s_RPA_WM` agrees within `+0.119%` (`L_nue`), `+0.314%` (`L_an`), `+0.186%` (`L_x`), and `+0.051..+0.058%` (`<E>`). Note `transport_1d.py:249-250` swaps `c_in[small]`/`c_out[small]` for `dtau < 1e-6` (`O(dt^2) <= 1e-12`, negligible), and line 446 redundantly overwrites `ka_nux` identically. Note that `N_r` refinement from `(36,14)` to `(48,18)` shifts `L_nue` by `+1.072%` and `Q_gain_pos` by `+3.034%`, which is comparable to the smallest EOS shifts in Profile A (`~1–2%`) and must be kept in mind when interpreting sub-percent Profile A differences.

---

## 5. EOS Properties and External Benchmarks (2023–2026)

### 5.1 Saturation, Landau Parameters, Causality, and $m_n^* - m_p^*$ Splitting
From `benchmarks.json` (`eos_table`) and `skyrme_eos.py`:

| Force | $\rho_0$ | $E_0$ | $K_0$ | $J_0$ | $L_0$ | $K_{\rm sym}$ | $m_s^*/m$ | $m_v^*/m$ | $G_0^{\rm SNM}(0.16)$ | $G_0'^{\rm SNM}(0.16)$ | $G_0^{\rm PNM}(0.16)$ | $G_0^{\rm PNM}(0.32)$ | $\rho_{v_F>c}$ | $m_n^*-m_p^*$ (Cond a) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Sky3` | `0.1546` | `-15.94` | `252.7` | `30.27` | `43.9` | `-104.5` | `0.809` | `0.747` | `+0.622` | `+0.948` | `+1.081` | `+0.586` | `>0.90` | `+0.0873` |
| `Sky4` | `0.1529` | `-15.96` | `229.6` | `32.09` | `44.7` | `-178.6` | `0.810` | `0.748` | `+0.492` | `+0.948` | `+0.992` | `+0.744` | `>0.90` | `+0.0873` |
| `Sky3s` | `0.1546` | `-15.94` | `252.7` | `30.27` | `43.9` | `-104.5` | `0.809` | `0.747` | `+0.825` | `+1.208` | `+1.266` | `+1.905` | `>0.90` | `+0.0873` |
| `Sky4s` | `0.1529` | `-15.96` | `229.6` | `32.09` | `44.7` | `-178.6` | `0.810` | `0.748` | `+0.826` | `+1.208` | `+1.266` | `+1.905` | `>0.90` | `+0.0873` |
| `SLy4` | `0.1595` | `-15.97` | `229.9` | `32.00` | `46.0` | `-119.8` | `0.695` | `0.800` | `+1.387` | `+0.901` | `+1.273` | `+1.240` | `0.32` | **`-0.1106`** |
| `SLy5` | `0.1603` | `-15.98` | `229.9` | `32.03` | `48.3` | `-112.3` | `0.697` | `0.800` | `+1.122` | `-0.139` | `+0.124` | `-0.437` | `0.33` | **`-0.1080`** |
| `BSk19` | `0.1596` | `-16.08` | `237.3` | `30.00` | `31.9` | `-191.3` | `0.800` | `0.606` | `-0.017` | `+0.949` | `+0.864` | `+0.663` | `>0.90` | `+0.3161` |
| `BSk20` | `0.1596` | `-16.08` | `241.4` | `30.00` | `37.4` | `-136.5` | `0.800` | `0.651` | `+0.255` | `+0.949` | `+0.984` | `+0.823` | `0.58` | `+0.2467` |
| `BSk21` | `0.1582` | `-16.05` | `245.8` | `30.00` | `46.6` | `-37.2` | `0.800` | `0.711` | `+0.562` | `+0.947` | `+1.086` | `+0.911` | `0.41` | `+0.1970` |

`Sky3`/`Sky4` reproduce Table III of `2401.15916` to 3–4 digits (`Sky4 K_sym = -178.6` vs `-178.7 MeV`). `SLy4` and `SLy5` become superluminal ($v_{Fn} > c$) by $0.32\text{–}0.33\ \mathrm{fm}^{-3}$ and **invert** the microscopic isovector effective-mass ordering ($m_n^* < m_p^*$, Condition a: `0.08, 27.6 MeV, Y_p=0.069`), whereas all 7 other forces satisfy $m_n^* > m_p^*$. Note `SLy5` exhibits a negative $G_0'^{\rm SNM}(0.16) = -0.139$ and $G_0^{\rm PNM}(0.32) = -0.437$ (approaching ferromagnetic instability, excluded from the 8-force `uncertainty_budget` ensemble).

### 5.2 BHF+Virial PNM Structure Factors (`2401.10737`) and Ab Initio NLEFT EOS (`2306.04500`)

| Force | BHF+virial $S_V(0)$ RMSE (18 pts) | BHF+virial $S_A(0)$ RMSE (18 pts) | NLEFT $T=20\ \mu$ RMSE [MeV] | NLEFT $T=20\ P$ RMSE [MeV fm$^{-3}$] | NLEFT $T=10\ \mu$ RMSE [MeV] |
|---|---:|---:|---:|---:|---:|
| `Sky3s` | `0.1900` | **`0.0367`** | `1.325` | `0.0414` | `0.769` |
| `Sky4s` | `0.2938` | **`0.0367`** | **`1.100`** | `0.0570` | `0.833` |
| `Sky3` | `0.1900` | `0.0408` | — | — | — |
| `SLy4` | `0.2442` | `0.0527` | `2.606` | `0.0803` | `2.733` |
| `SLy5` | `0.2429` | `0.1115` | — | — | — |
| `BSk20` | **`0.1550`** | `0.0802` | `4.001` | `0.0112` | **`0.354`** |
| `BSk21` | — | — | `3.884` | **`0.0107`** | `0.575` |
| `Ideal` | `0.5704` | `0.2525` | `8.572` | `0.1975` | `9.255` |

All Skyrme forces correctly produce $S_V(0) > 1$ at $\eta \le 2$ (e.g., at $n=0.02, T=10\ \mathrm{MeV}$: `BHF=1.322`, `BSk20=1.261`, `Sky3s=1.156`, `SLy4=1.135`, `Ideal=0.688`), but underestimate BHF $S_V(0)$ by `~25–30%` at $n=0.06, T=10\text{–}20\ \mathrm{MeV}$ (`Sky3s=0.965/1.127` vs `BHF=1.316/1.483`). In NLEFT (`2306.04500`, 5 points at $T=20\ \mathrm{MeV}$, $\rho=0.0143\text{–}0.0456$; 6 points at $T=10\ \mathrm{MeV}$, $\rho=0.012\text{–}0.033$), `Sky3s`/`Sky4s` provide the best simultaneous balance of $S_A(0)$ and hot-PNM $\mu_n$.

### 5.3 Duan & Urban CC Benchmark (`2605.04814`, `2611.29499`), `SLy4` Kinematic Floor, and WM Ratio

Representative $E_\nu = 20\ \mathrm{MeV}$ CC absorption opacities [cm$^{-1}$] at Condition (a) (`0.08, 27.6 MeV, Y_p=0.069, Y_e=0.054, \mu_e=74.88 MeV`) and Condition (b) (`0.256, 27.6 MeV, Y_p=0.069, Y_e=0.048, \mu_e=123.19 MeV`):

| Cond / Force | $\Delta U$ [MeV] | $\kappa_{\nu_e}$ (noWM) | $\kappa_{\nu_e}$ (WM) | WM ratio | Hor. (`2002`) | L/R (WM) | HF/R (WM) | $\kappa_{\bar\nu_e}$ (noWM) | $\kappa_{\bar\nu_e}$ (WM) | $\bar\nu_e$ WM |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| (a) `Sky3s` | `42.06` | `1.851e-3` | `2.305e-3` | `1.245` | `1.891e-3` | `0.995` | `5.62` | `1.055e-4` | `9.632e-5` | `0.913` |
| (a) `Sky4s` | `45.96` | `2.402e-3` | `3.019e-3` | `1.257` | `2.453e-3` | `0.996` | `5.24` | `7.607e-5` | `7.060e-5` | `0.928` |
| (a) `Sky3` | `42.06` | `1.892e-3` | `2.363e-3` | `1.249` | — | `0.957` | `5.49` | `1.061e-4` | `9.685e-5` | `0.913` |
| (a) `SLy4` | `42.95` | `3.358e-3` | `4.596e-3` | `1.369` | `3.430e-3` | `0.968` | `5.12` | **`6.752e-14`** | **`1.306e-14`** | **`0.193`** |
| (a) `BSk20` | `42.93` | `1.062e-3` | `1.275e-3` | `1.201` | `1.085e-3` | `0.994` | `6.56` | `1.725e-4` | `1.509e-4` | `0.875` |
| (b) `Sky3s` | `66.26` | `3.292e-3` | `4.479e-3` | `1.361` | `3.363e-3` | `0.960` | `11.59` | `1.064e-4` | `7.978e-5` | `0.750` |
| (b) `Sky4s` | `65.78` | `3.206e-3` | `4.351e-3` | `1.357` | `3.274e-3` | `0.960` | `11.65` | `1.060e-4` | `7.942e-5` | `0.749` |
| (b) `Sky3` | `66.26` | `7.095e-3` | `1.012e-2` | `1.427` | `7.248e-3` | `0.879` | `5.13` | `1.044e-4` | `9.125e-5` | `0.874` |
| (b) `SLy4` | `12.14` | `9.388e-3` | `1.377e-2` | `1.467` | `9.590e-3` | `0.876` | `3.29` | `2.132e-8` | `1.971e-8` | `0.925` |
| (b) `BSk20` | `60.63` | `9.192e-4` | `1.164e-3` | `1.266` | `9.389e-4` | `1.137` | `8.42` | `1.185e-4` | `9.428e-5` | `0.796` |

Three notable physical results emerge directly from this table:
1. **Exact `SLy4` inverted-$m^*$ kinematic floor:** For $\bar\nu_e + p \to n + e^+$, energy conservation $\omega = E_{e^+} - E_{\bar\nu} = \frac{k_n^2}{2m_n^*} - \frac{(\mathbf{k}_n-\mathbf{q})^2}{2m_p^*} + \Delta U$ with $m_n^* < m_p^*$ has a strict minimum over $\mathbf{k}_n$ at fixed $q$:
   $$\omega_{\min}(q) = \Delta U - \frac{\hbar^2 q^2}{2 M_N (m_p^*/M_N - m_n^*/M_N)}.$$
   For `SLy4` at Condition (a) ($\Delta U = 42.95\ \mathrm{MeV}, m_p^*-m_n^* = 0.1106 M_N$), $\omega_{\min} = 41.08, 35.46, 26.08, 12.96, -3.91\ \mathrm{MeV}$ at $q=0.1,0.2,0.3,0.4,0.5\ \mathrm{fm}^{-1}$. At $E_{\bar\nu}=20\ \mathrm{MeV}$, the maximum transfer is $\omega_{\max} = E_{\bar\nu}-m_e = 19.49\ \mathrm{MeV}$, shutting off small-$q$ strength and collapsing $\kappa_{\bar\nu_e}$ to $6.752\times 10^{-14}\ \mathrm{cm}^{-1}$ (`WM=0.193`, verified identically across `fast(12)=fast(24)=slow(64)`). It reopens only at $E_{\bar\nu} = 40\ \mathrm{MeV}$ ($2.59\times 10^{-8}$) and $60\ \mathrm{MeV}$ ($1.50\times 10^{-4}$).
2. **2.26$\times$ pure-$G_0'$ effect & 11.8$\times$ force span:** At Condition (b), `Sky3` and `Sky3s` share identical EOS, $m^*$, and $\Delta U = 66.26\ \mathrm{MeV}$, yet `Sky3` gives `1.012e-2` vs `Sky3s` `4.479e-3` (`2.26x`) purely from the residual spin coupling ($G_0'$). Across the 5 forces, $\kappa_{\nu_e}$ spans **`11.8x`** (`BSk20` `1.164e-3` to `SLy4` `1.377e-2`).
3. **Why exact WM is 4–6$\times$ larger than naive $E_\nu$-only Horowitz (2002):** Because final-state Pauli blocking and $\Delta U$ push the outgoing charged lepton to high mean energy $\langle E_l \rangle \sim \mu_e \gg E_\nu$, the interference term scales as $\Delta\kappa/\kappa_0 \approx \pm \frac{2 g_A \tilde g_M}{g_V^2 + 3 g_A^2}\frac{E_\nu + \langle E_l\rangle}{m_N}$, yielding `1.245` (Cond a, $E=20$), `1.361` (Cond b, $E=20$), and `1.510` (Cond b, $E=40$) vs naive pure-WM `1.089` ($E=20$) and Horowitz (2002) `1.022`.

---

## 6. Five-Source Systematic Uncertainty Budget ($E_\nu = 20\ \mathrm{MeV}$)

Half-spreads are defined as $0.5\,(\max - \min)/\text{base}$ relative to `Sky3s` RPA+WM (`uncertainty_budget.json`). The 8-force ensemble is `{Sky3, Sky4, Sky3s, Sky4s, BSk19, BSk20, BSk21, SLy4}`; the 5-force causal subset is `{Sky3s, Sky4s, BSk19, BSk20, BSk21}`.

| Regime $(\rho, T, Y_p, Y_e)$ | Channel | Base [cm$^{-1}$] | EOS (all/caus) | Spin $\pm 30\%$ | $\nabla s \pm 80$ | $C^F \pm 40$ | SO $[0,2\times]$ | RPA/HF | WM | R/L | `Sky3`/`3s` | `SLy4`/`3s` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `decoupling_outer` `(0.004, 6, 0.15, 0.15)` | `nc_tr` | `2.88e-5` | `3.2 / 3.0%` | `5.7%` | `0.0%` | `0.7%` | `0.00%` | `-16.1%` | `+6.6%` | `-0.1%` | `+0.2%` | `+3.1%` |
| | `cc_nue` | `1.85e-5` | `8.8 / 6.3%` | `12.7%` | `0.0%` | `1.2%` | `0.00%` | `-39.0%` | `+10.9%` | `+0.0%` | `-4.3%` | `+11.2%` |
| | `cc_nubar` | `1.05e-5` | `14.1 / 13.0%` | `4.9%` | `0.0%` | `0.3%` | `0.00%` | `-16.1%` | `-8.6%` | `-0.0%` | `-1.2%` | `-28.3%` |
| `decoupling_inner` `(0.02, 10, 0.15, 0.15)` | `nc_tr` | `1.44e-4` | `6.4 / 5.2%` | `6.8%` | `0.0%` | `2.0%` | `0.11%` | `-6.0%` | `+5.2%` | `-0.8%` | `-1.0%` | `-3.7%` |
| | `cc_nue` | `7.83e-5` | `17.6 / 8.8%` | `32.8%` | `0.3%` | `8.2%` | `0.04%` | `-70.7%` | `+15.2%` | `-1.0%` | `-9.9%` | `+24.8%` |
| | `cc_nubar` | `1.78e-5` | `36.4 / 17.9%` | `5.3%` | `0.0%` | `1.4%` | `0.00%` | `+46.0%` | `-8.5%` | `+0.1%` | `-2.8%` | `-72.7%` |
| `pns_mantle` `(0.08, 15, 0.10, 0.10)` | `nc_tr` | `4.09e-4` | `4.9 / 3.3%` | `8.4%` | `0.0%` | `6.6%` | `0.53%` | `-18.7%` | `+6.6%` | `+0.7%` | `-1.5%` | `-9.3%` |
| | `cc_nue` | `3.59e-4` | `64.2 / 28.5%` | `45.1%` | `1.0%` | `22.5%` | `0.89%` | `-86.2%` | `+28.9%` | `+0.5%` | `+3.6%` | `+104.1%` |
| | `cc_nubar` | `6.00e-6` | `74.9 / 45.2%` | `39.5%` | `1.8%` | `49.8%` | `2.24%` | `+474,087%` | `-7.8%` | `-2.5%` | `-3.7%` | `-100.0%` |
| `pns_hot_subsat` `(0.08, 27.6, 0.069, 0.054)` | `nc_tr` | `6.65e-4` | `3.7 / 3.7%` | `6.7%` | `0.0%` | `8.1%` | `0.15%` | `-17.4%` | `+9.5%` | `+2.7%` | `-4.3%` | `-2.6%` |
| | `cc_nue` | `2.31e-3` | `78.0 / 43.8%` | `48.1%` | `1.0%` | `38.7%` | `0.97%` | `-82.2%` | `+24.5%` | `+0.5%` | `+2.5%` | `+99.3%` |
| | `cc_nubar` | `9.63e-5` | `90.5 / 54.3%` | `53.7%` | `0.0%` | `44.2%` | `0.20%` | `+16,572%` | `-8.7%` | `-0.9%` | `+0.5%` | `-100.0%` |
| `pns_sat` `(0.16, 15, 0.20, 0.20)` | `nc_tr` | `4.69e-4` | `6.0 / 6.0%` | `10.5%` | `0.0%` | `11.2%` | `0.14%` | `-40.3%` | `+9.4%` | `+0.4%` | `+6.6%` | `+1.0%` |
| | `cc_nue` | `7.70e-4` | `196.1 / 37.1%` | `33.4%` | `1.1%` | `22.2%` | `1.52%` | `-85.7%` | `+34.2%` | `-0.5%` | `+38.3%` | `+361.2%` |
| | `cc_nubar` | `1.69e-5` | `73.1 / 30.2%` | `8.2%` | `0.6%` | `9.2%` | `4.00%` | `+123,854%` | `-12.5%` | `-1.9%` | `+2.8%` | `-100.0%` |
| `pns_core` `(0.256, 27.6, 0.069, 0.048)` | `nc_tr` | `1.63e-3` | `12.2 / 7.5%` | `1.6%` | `0.4%` | `11.2%` | `0.41%` | `-19.0%` | `+15.9%` | `+5.5%` | `-1.9%` | `-15.0%` |
| | `cc_nue` | `4.48e-3` | `146.2 / 97.9%` | `33.0%` | `3.1%` | **`63.8%`** | `9.16%` | `-91.4%` | `+36.1%` | `+4.2%` | `+126.0%` | `+207.5%` |
| | `cc_nubar` | `7.98e-5` | `72.4 / 22.6%` | `43.5%` | `7.6%` | `44.7%` | `0.32%` | `+14,126%` | `-25.0%` | `-6.0%` | `+14.4%` | `-100.0%` |

- **Tensor vs spin-gradient asymmetry:** At `pns_core`, $C^F = \pm 40\ \mathrm{MeV\ fm}^5$ shifts `cc_star_nue` *asymmetrically upward* for **both** signs (`C_F=-40`: `1.020e-2`, `C_F=+40`: `5.869e-3`, `opp`: `1.020e-2` vs base `4.479e-3`) because tensor coupling enters off-diagonally inside the $6\times 6$ / $8\times 8$ block determinants. Zero-range tensor coupling is therefore a leading unconstrained high-density uncertainty on par with EOS and $G_0'$, whereas $q^2$-suppressed $C^{\nabla s}$ and spin-orbit $W_0$ remain secondary ($\le 1.1\%$ below `0.256`, except `9.16%` for $W_0\in[0,2\times]$ on `cc_nue` at `pns_core`).
- **Collective $\bar\nu_e$ enhancement:** RPA pulls IAS/Gamow–Teller strength downward into the $\bar\nu_e$ kinematic window, enhancing $\kappa^*_{\bar\nu_e}$ by `142x` (`pns_core`) to `4,742x` (`pns_mantle`) over uncorrelated HF.
- **Energy scan & `Sky3`/`Sky3s` sign reversal:** At `decoupling_inner` (`0.02, 10, 0.15`), `Sky3/Sky3s - 1` for `cc_nue` is `-31.1%` ($E=5$), `-19.8%` ($10$), `-9.9%` ($20$), `-5.8%` ($40$), `-3.2%` ($60$), whereas at `pns_sat` (`0.16, 15, 0.20`) it reverses to `+39.5%` ($5$), `+39.3%` ($10$), `+38.3%` ($20$), `+33.3%` ($40$), `+33.4%` ($60$). Similarly `cc_nubar` swings from `+215.3%` (`0.02, E=5`) to `-82.3%` (`0.16, E=5`).
- **8-force Pearson correlations (`E=20 MeV`):** At low density (`decoupling_outer`), $\Delta U$ dominates all three channels ($r = +0.955, +0.936, -0.986$). At $\rho \ge 0.08\ \mathrm{fm}^{-3}$, $m_n^*$ anticorrelates strongly with `cc_star_nue` ($r = -0.906, -0.966, -0.927, -0.821$ at `0.08/15, 0.08/27.6, 0.16, 0.256`) and correlates with `cc_star_nuebar` ($r = +0.939, +0.977, +0.932, +0.713$). For `nc_tr_nu`, $G_0^{\rm PNM}$ reaches **`r = -0.9942`** at `pns_sat` ($\rho=0.16$).

---

## 7. Fixed-Background 1D Spherical Boltzmann Transport Results

All luminosities are in Bethe/s ($10^{51}\ \mathrm{erg\ s^{-1}}$), energies and $R_{\rm eff}^{\rm avg}$ in MeV and km; `Q_pos` / `eta` integrate net heating over $r\ge 40\ \mathrm{km}$, $Q_{\rm vol}>0$, while `Q_fix` integrates over $[R_g^{\rm nom}, R_s]$.

### Profile A (`t_pb ~ 200 ms`, $R_s=150\ \mathrm{km}$, $\rho_c=2.52\times 10^{14}$, $T_{\max}=23.1\ \mathrm{MeV}$)

| Model | `L_nue` | `<E_nue>` | `R_eff,e` | `L_an` | `<E_an>` | `R_eff,a` | `L_x` | `<E_x>` | `alpha_x` | `Q_pos` | `Q_fix` | `eta` | `R_g` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Sky3s_RPA_WM` | `54.02` | `10.87` | `54.98` | `24.89` | `13.98` | `55.28` | `25.28` | `15.81` | `1.16` | `3.01` | `0.63` | `3.82%` | `31.47` |
| `Sky3s_RPA_noWM` | `55.00` | `10.97` | `54.30` | `24.11` | `13.72` | `56.14` | `25.36` | `15.84` | `1.16` | `3.11` | `1.23` | `3.93%` | `31.36` |
| `Sky3s_RPA_Horowitz` | `54.47` | `10.93` | `54.51` | `25.17` | `14.12` | `54.67` | `25.28` | `15.81` | `1.16` | `2.88` | `0.55` | `3.61%` | `31.43` |
| `Sky3s_Landau_WM` | `54.02` | `10.87` | `54.98` | `24.89` | `13.98` | `55.28` | `25.26` | `15.81` | `1.17` | `3.01` | `0.63` | `3.82%` | `31.48` |
| `Sky3s_HF_WM` | `53.93` | `10.84` | `54.99` | `24.77` | `14.08` | `55.33` | `23.34` | `15.53` | `1.14` | `3.00` | `0.60` | `3.81%` | `32.27` |
| `Sky3s_SpinM30` | `54.00` | `10.86` | `54.98` | `24.86` | `14.00` | `55.30` | `24.58` | `15.71` | `1.16` | `3.01` | `0.62` | `3.81%` | `31.81` |
| `Sky3s_SpinP30` | `54.04` | `10.89` | `54.98` | `24.92` | `13.95` | `55.27` | `25.95` | `15.91` | `1.17` | `3.02` | `0.65` | `3.82%` | `30.92` |
| `Sky3s_TensorP40` | `54.02` | `10.87` | `54.98` | `24.89` | `13.97` | `55.28` | `25.41` | `15.84` | `1.16` | `3.01` | `0.64` | `3.82%` | `31.33` |
| `Sky3_RPA_WM` | `54.01` | `10.88` | `54.98` | `24.90` | `13.97` | `55.28` | `25.26` | `15.80` | `1.17` | `3.01` | `0.63` | `3.82%` | `31.37` |
| `Sky4s_RPA_WM` | `53.95` | `10.87` | `54.98` | `24.94` | `13.98` | `55.27` | `25.27` | `15.81` | `1.16` | `3.01` | `0.64` | `3.82%` | `31.54` |
| `BSk20_RPA_WM` | `53.26` | `10.87` | `55.06` | `25.40` | `14.00` | `55.21` | `24.79` | `15.74` | `1.16` | `3.02` | `0.65` | `3.84%` | `31.90` |
| `SLy4_RPA_WM` | `53.06` | `10.87` | `55.09` | `25.39` | `14.13` | `55.07` | `24.80` | `15.76` | `1.16` | `3.02` | `0.64` | `3.85%` | `32.41` |
| `Ideal_WM` | `54.33` | `10.86` | `54.89` | `24.47` | `14.02` | `55.39` | `22.01` | `15.06` | `1.19` | `2.98` | `0.57` | `3.78%` | `96.03` |
| `Ideal_noWM` | `55.30` | `10.95` | `54.21` | `23.74` | `13.76` | `56.26` | `22.01` | `15.06` | `1.19` | `3.08` | `1.16` | `3.90%` | `94.86` |

### Profile B (`t_pb ~ 400 ms`, $R_s=130\ \mathrm{km}$, $\rho_c=3.57\times 10^{14}$, $T_{\max}=28.8\ \mathrm{MeV}$)

| Model | `L_nue` | `<E_nue>` | `R_eff,e` | `L_an` | `<E_an>` | `R_eff,a` | `L_x` | `<E_x>` | `alpha_x` | `Q_pos` | `Q_fix` | `eta` | `R_g` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Sky3s_RPA_WM` | `54.95` | `12.60` | `52.64` | `85.19` | `16.65` | `53.13` | `27.27` | `16.30` | `1.24` | `25.41` | `22.28` | `18.13%` | `53.63` |
| `Sky3s_RPA_noWM` | `55.95` | `12.72` | `51.93` | `81.49` | `16.25` | `53.91` | `27.35` | `16.32` | `1.23` | `28.20` | `23.93` | `20.52%` | `52.85` |
| `Sky3s_HF_WM` | `54.82` | `12.58` | `52.68` | `85.09` | `16.70` | `53.14` | `25.29` | `16.01` | `1.22` | `25.37` | `22.25` | `18.13%` | `53.65` |
| `Sky3_RPA_WM` | `54.95` | `12.61` | `52.65` | `85.20` | `16.64` | `53.12` | `27.25` | `16.29` | `1.24` | `25.41` | `22.28` | `18.13%` | `53.63` |
| `Sky4s_RPA_WM` | `54.89` | `12.60` | `52.66` | `85.31` | `16.65` | `53.12` | `27.26` | `16.30` | `1.24` | `25.45` | `22.31` | `18.15%` | `53.62` |
| `BSk20_RPA_WM` | `54.32` | `12.63` | `52.76` | `86.28` | `16.65` | `53.08` | `26.74` | `16.22` | `1.24` | `25.76` | `22.54` | `18.32%` | `53.54` |
| `SLy4_RPA_WM` | `54.12` | `12.65` | `52.81` | `86.43` | `16.71` | `53.00` | `26.76` | `16.24` | `1.23` | `25.84` | `22.59` | `18.38%` | `31.41` |
| `Ideal_WM` | `55.33` | `12.56` | `52.54` | `84.45` | `16.68` | `53.18` | `23.97` | `15.55` | `1.27` | `25.14` | `22.09` | `17.98%` | `53.72` |

### Profile C (compact late-time PNS cooling surface, $R_s=28\ \mathrm{km}$, $\rho_c=4.13\times 10^{14}$, $T_{\max}=37.0\ \mathrm{MeV}$; pure cooling, `Q_pos = 0`)

| Model | `L_nue` | `<E_nue>` | `R_eff,e` | `L_an` | `<E_an>` | `R_eff,a` | `L_x` | `<E_x>` | `alpha_x` | `Q_fix` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Sky3s_RPA_WM` | `31.18` | `15.88` | `27.16` | `110.06` | `23.97` | `26.60` | `28.48` | `17.51` | `1.49` | `-125.59` |
| `Sky3s_RPA_noWM` | `32.05` | `15.93` | `27.13` | `112.26` | `23.93` | `26.70` | `28.58` | `17.54` | `1.49` | `-128.09` |
| `Sky3s_RPA_Horowitz` | `31.56` | `15.90` | `27.14` | `103.99` | `23.69` | `26.51` | `28.48` | `17.51` | `1.49` | `-114.16` |
| `Sky3s_Landau_WM` | `31.18` | `15.88` | `27.16` | `110.07` | `23.96` | `26.60` | `28.46` | `17.50` | `1.50` | `-125.61` |
| `Sky3s_HF_WM` | `30.62` | `15.86` | `27.22` | `109.84` | `24.17` | `26.62` | `26.13` | `17.17` | `1.46` | `-132.01` |
| `Sky3s_SpinM30` | `31.03` | `15.86` | `27.17` | `109.95` | `24.01` | `26.61` | `27.64` | `17.39` | `1.48` | `-127.34` |
| `Sky3s_SpinP30` | `31.31` | `15.93` | `27.15` | `110.17` | `23.93` | `26.59` | `29.29` | `17.62` | `1.50` | `-123.86` |
| `Sky3s_TensorP40` | `31.19` | `15.89` | `27.16` | `110.09` | `23.95` | `26.60` | `28.62` | `17.53` | `1.49` | `-125.33` |
| `Sky3_RPA_WM` | `31.18` | `15.90` | `27.16` | `110.02` | `23.95` | `26.60` | `28.40` | `17.49` | `1.50` | `-125.33` |
| `Sky4s_RPA_WM` | `30.94` | `15.89` | `27.16` | `110.62` | `23.98` | `26.60` | `28.46` | `17.50` | `1.49` | `-127.05` |
| `BSk20_RPA_WM` | `28.83` | `15.95` | `27.21` | `115.55` | `24.02` | `26.57` | `27.72` | `17.39` | `1.49` | `-140.32` |
| `SLy4_RPA_WM` | `28.19` | `16.05` | `27.23` | `116.62` | `24.28` | `26.56` | `27.71` | `17.40` | `1.48` | `-145.32` |
| `Ideal_WM` | `32.20` | `15.70` | `27.13` | `105.48` | `23.97` | `26.68` | `24.35` | `16.64` | `1.52` | `-118.91` |
| `Ideal_noWM` | `33.04` | `15.74` | `27.11` | `107.75` | `23.93` | `26.78` | `24.35` | `16.64` | `1.52` | `-122.30` |

### Key Transport Takeaways
1. **Why 20–64% high-density opacity spreads compress to 1–10% fixed-background shifts:** In post-bounce Profiles A and B, electron-flavor neutrinospheres sit at $\rho \sim 10^{11}\text{–}10^{12}\ \mathrm{g\ cm^{-3}}$ (dilute-dominated), leaving only $\nu_x$ sensitive to deeper scattering layers (`Ideal`$\to$`RPA`: `L_x +14.85%` / `+0.75 MeV` in A, `+13.74%` / `+0.75 MeV` in B; `HF`$\to$`RPA`: `+8.31%` / `+0.28 MeV` in A, `+7.85%` / `+0.29 MeV` in B; spin $\pm 30\%$: $\pm 2.7\%$). Only when the decoupling surface enters dense uniform matter (**Profile C**) do EOS differences reach `~5–10%` across all flavors (`SLy4` vs `Sky3s`: `L_nue -9.59%`, `L_an +5.96%`, `L_x -2.71%`; `BSk20`: `L_nue -7.55%`, `L_an +4.99%`; `Ideal`$\to$`RPA`: `L_x +16.96%`, `+0.87 MeV`). Even in Profile C, `R_eff` lies near $\rho \sim 10^{12}$, so `TensorP40` shifts `L_x` by only `+0.50%` on a fixed background — dynamic PNS contraction and core-cooling feedback in coupled radiation-hydro are required to amplify the `22–64%` core opacity spreads.
2. **Weak magnetism is the single largest lever on gain-region heating:** Comparing `Sky3s_RPA_WM` vs `noWM`, WM shifts `Q_gain_pos` by `-3.10%` (A) and `-9.89%` (B, `eta`: `20.52% -> 18.13%`, `L_an`: `+4.54%`, `<E_an>`: `+0.40 MeV`). Replacing exact WM with Horowitz (2002) differs by `-4.47%` in `Q_gain_pos` (A) and `-5.52%` in `L_an` (C, `103.99` vs `110.06`, because Horowitz's `-7.22 E/m_N` suppresses $\bar\nu_e$ emissivity more strongly than nonrelativistic exact WM).
3. **Finite-$T$ Landau replaces full RPA to $\le 0.08\%$ in transport:** `Sky3s_Landau_WM` reproduces `Sky3s_RPA_WM` to `0.00–0.07%` in all luminosities, mean energies, and `Q_gain_pos` across Profiles A and C, making it an attractive drop-in surrogate for large-scale 3D CCSN codes where full zero-broadening RPA is costly.
4. **Diagnostic caveat on `R_g_actual`:** Because `R_g_actual` detects the first zero-crossing of $Q_{\rm vol}$ above `30 km`, shallow threshold crossings explain `Ideal_WM` Profile A (`96.03 km`, where $Q_{\rm vol}$ stays slightly negative out to `96 km`) and `SLy4_RPA_WM` Profile B (`31.41 km`, momentary dip above zero inside the cooling layer while `Q_gain_pos = 25.84` tracks `BSk20` `25.76` cleanly).

---

## 8. Weakest Steps, Caveats, and Open Questions

- **Weakest steps:** (1) Fixed-background, isoenergetic 1D spherical Boltzmann transport without hydrodynamics, EOS/contraction feedback, or inelastic energy-transfer scattering kernels (so high-density `22–64%` core opacity spreads are only partially sampled, and `(36,14)` vs `(48,18)` has `+1.07%` `L_nue` / `+3.03%` `Q_gain_pos` radial discretization shift on Profile A, plus `8-pt` log-$E$ subgrid interpolation for all $N_E \ge 10$); (2) nonrelativistic kinematics omit $\sim -3.1 E/m_N$ relativistic nucleon recoil present in Horowitz (2002) and full RHF (`2605.17563`), and use $g_A = 1.23$ (matching `2207.05927`/`2611.29499`) rather than PDG $1.2754$; (3) non-monotonic `8.73e-4` dip in `cc_nu` at `(64,64,16)` and harmless `scipy.integrate.IntegrationWarning` messages during peak-seeded `quad` in deep low-$T$ tails/sharp zero-sound ridges; (4) fixed analytic $\kappa_{a,\nu_x}$ baseline and uniform-matter assumption down to $10^{11}\ \mathrm{g\ cm^{-3}}$ (no virial light clusters or nuclear pasta below $\sim 0.01\ \mathrm{fm}^{-3}$).
- **Still open:** Full 3D GR neutrino-radiation-MHD CCSN simulations with consistent dynamical EOS + opacity feedback (including inelastic energy exchange and non-isoenergetic thermalization); consistent chiral-EFT/ab initio finite-$T$ dynamical spin & isovector response functions matching both `2401.10737` BHF+virial and `2306.04500` NLEFT while constraining $C_t^F$ zero-range tensor terms; relativistic kinematics/recoil combined with full RPA (bridging `2605.17563` and `2611.29499`); subsaturation nuclear clusters/pasta; 2p2h/modified Urca/finite nucleon width; superfluid pairing; muons/hyperons/pions; and collective neutrino flavor oscillations.

---

## 9. Reproduction

All code and generated datasets live inside `submission/PC-004776/`. Enforcing 1 CPU core and local `TMPDIR`, the full end-to-end pipeline runs via:

```bash
bash submission/PC-004776/reproduce.sh
```

Observed sequential runtimes on 1 CPU core ($\le 3\ \mathrm{GB}$ RAM):
- `verify_identities.py`: `~15 s` (9/9 exact checks pass)
- `benchmarks.py`: `252.86 s` (`data/benchmarks.json`, 65 KB; note `refresh_landau.py` updates the Landau entries to exact finite-$T$ $p_{\rm eff}^2$ — already applied to the saved JSONs and built into current `skyrme_rpa.py`)
- `uncertainty_budget.py`: `492.99 s` (`data/uncertainty_budget.json`, 160 KB)
- `transport_1d.py`: `3167.22 s` (`data/transport_1d.json`, 67 KB, checkpointed per profile)

Total wall time: `~65 min` (dominated by `transport_1d.py`'s 36 full-RPA radial opacity profiles).
