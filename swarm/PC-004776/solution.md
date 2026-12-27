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
   - **Exact finite-$T$ $l=0$ Landau approximation:** using $p_{\rm eff}^2 = (\partial\tau/\partial\rho)_T = 3(F_{1/2}/F_{-1/2})(2m^* T/\hbar^2)$ (eliminating a spurious spinodal pole seen when dropping $v_2,v_{28},v_5$ momentum terms) matches full RPA to `0.1–6.0%` for `Sky3s` across all 6 PNS conditions and `<=0.05%` in 1D transport.
3. **Unified 5-source systematic uncertainty budget & 8-force correlation matrix** (`data/uncertainty_budget.json`): simultaneously compares (i) EOS family (all 8 forces vs 5 causal-to-$0.90\ \mathrm{fm}^{-3}$/high-density forces), (ii) spin Landau coupling ($\pm 30\%$, $\pm 50\%$), (iii) spin-gradient ($C^{\nabla s} = \pm 80\ \mathrm{MeV\ fm}^5$) vs zero-range tensor ($C^F = \pm 40\ \mathrm{MeV\ fm}^5$) vs spin-orbit ($W_0 \in [0, 2 W_0]$), (iv) many-body level (Ideal / HF / finite-$T$ Landau / full RPA), and (v) weak magnetism. **Key finding beyond `2501.03411`:** $q^2$-suppressed $C^{\nabla s} = \pm 80\ \mathrm{MeV\ fm}^5$ shifts rates by only `0.0–1.1%` at $\rho \le 0.16\ \mathrm{fm}^{-3}$ (`0.4–7.6%` at `0.256`), whereas momentum-dependent $k_{12}^2$-enhanced zero-range tensor $C^F = \pm 40\ \mathrm{MeV\ fm}^5$ generates **`22–64%` CC half-spreads and `7–11%` NC half-spreads** at $\rho \ge 0.08\ \mathrm{fm}^{-3}$. We also identify a `Sky3` vs `Sky3s` sign reversal in `cc_star_nue` from `-31.1%` ($\rho=0.02, E=5\ \mathrm{MeV}$) to `+39.5%` ($\rho=0.16, E=5\ \mathrm{MeV}$) and strong 8-force Pearson correlations ($r(m_n^*, \kappa^*_{\nu_e}) = -0.82\text{ to }-0.97$, $r(G_0^{\rm PNM}, \kappa_{\rm tr}^{\rm NC}) = -0.994$ at $\rho=0.16$).
4. **Converged fixed-background 1D spherical tangent-ray Boltzmann transport** (`data/transport_1d.json`, piecewise-parabolic short characteristics with logarithmic-mean $\Delta\tau$, exact piecewise-linear angular moment weights, and GMRES at $N_r = 144, N_E = 14$, zero radial/energy interpolation, verified to $\le 0.4\%$ against $N_r = 288$) across three explicit analytic PNS profiles: post-bounce `t_pb ~ 200 ms` (`A`), hotter `t_pb ~ 400 ms` (`B`), and late-time compact PNS cooling surface (`C`, $R_s = 28\ \mathrm{km}$, $T_{\max} = 37.1\ \mathrm{MeV}$). We quantify directly how `20–64%` high-density opacity spreads compress to **`1–10%` fixed-background spectral/luminosity shifts** when decoupling lies at $\rho \sim 10^{11}\text{–}10^{13}\ \mathrm{g\ cm^{-3}}$ (e.g., Profile C `SLy4` vs `Sky3s`: `L_nue -9.42%`, `L_nuebar +6.32%`, `L_nux -2.36%`; `Ideal`$\to$`RPA` `L_nux +10.0%` to `+13.7%`, `+0.59` to `+0.73 MeV`). Integrated over each model's self-consistent contiguous post-shock gain region $[R_g, R_s]$, exact WM lowers net heating by **`-3.62%`** on Profile A ($R_g = 94.48\ \mathrm{km}$; `-3.37%` at fixed $R_g$) and **`-10.02%`** on Profile B ($R_g = 51.67\ \mathrm{km}$; `-9.93%` at fixed $R_g$, `L_nuebar +4.66%`, `<E_nuebar> +0.41 MeV`).

### What remains explicitly open
Full 3D GR neutrino-radiation-MHD hydro with dynamical EOS/contraction feedback, subsaturation nuclear clusters/pasta ($\rho \lesssim 0.01\ \mathrm{fm}^{-3}$), inelastic energy-transfer scattering kernels in transport, relativistic nucleon recoil ($\sim -3.1 E/m_N$ vs Horowitz 2002), 2p2h/modified Urca/finite nucleon width, superfluid pairing, muons/hyperons/pions, and collective neutrino flavor oscillations.

---

## 2. Literature Triage (2012 – Nov 2026)

All 13 arXiv LaTeX sources below were downloaded, opened, and inspected directly. We do **not** quote internal details of unopened framing references (`2009.14157`, `2502.14836`, `2604.24970`).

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

Mixed-sign tensor perturbations ($C_0^F = +40, C_1^F = -40\ \mathrm{MeV\ fm}^5$, giving $c^F_{nn}=0, c^F_{np}=80$) are handled via `force_tensor`. No artificial imaginary broadening $\eta$ is used: the Cauchy-principal-value Lindhard moments are evaluated analytically using exact quadratic cusp-root splitting (necessary when $m_n^* \ne m_p^*$, where dropping cusp roots creates `~9%` CC errors). [fast_rpa.py](file://fast_rpa.py) compiles the exact cusp moments, separable block solves, and NC integration loop with single-threaded Numba `@njit(cache=True)` (`NUMBA_NUM_THREADS=1`) and passes a compiled `@cfunc` integrand via `scipy.LowLevelCallable` directly into peak-seeded adaptive `scipy.integrate.quad` (`epsabs=1e-18`), capturing razor-sharp dispersing IAS/Gamow–Teller zero-sound ridges (FWHM $\sim 1.5\ \mathrm{MeV}$ at $\rho=0.256\ \mathrm{fm}^{-3}$) while matching pure-NumPy [skyrme_rpa.py](file://skyrme_rpa.py) to machine precision (`2.35e-16` NC, `1e-16–1e-12` CC vs original QUADPACK benchmarks). Note: occasional `scipy.integrate.IntegrationWarning` messages occur in steep low-$T$ tails/narrow ridges; direct convergence checks (§4.2) confirm accuracy.

The **exact finite-$T$ $l=0$ Landau approximation** retains all momentum-dependent couplings ($v_2, v_{28}, v_5$) evaluated at the thermodynamic effective squared momentum
$$p_{\rm eff}^2 = \left(\frac{\partial\tau}{\partial\rho}\right)_T = 3\,\frac{F_{1/2}(\eta)}{F_{-1/2}(\eta)}\,\frac{2 m^* T}{\hbar^2},$$
avoiding the spurious spinodal pole ($\det = -0.0130$ at `pns_mantle`) that occurs if momentum-dependent terms are naively dropped.

### 3.4 Weak Magnetism and 1D Spherical Boltzmann Transport
Weak magnetism enters the nucleon weak current exactly as in `2611.29499` (nonrelativistic current expansion with $g_M = 3.706, \tilde g_M = 4.706$, opposite-sign vector–axial interference for $\nu$ vs $\bar\nu$). Note that Horowitz (2002) factors ($1 + 1.01 E/m_N$ for $\nu_e$, $1 - 7.22 E/m_N$ for $\bar\nu_e$) combine pure WM with $\sim -3.1 E/m_N$ relativistic nucleon recoil, which is omitted in the nonrelativistic kinematics of `2611.29499` and this work.

[transport_1d.py](file://transport_1d.py) solves the stationary spherical isoenergetic Boltzmann equation along tangent rays (`n_core_rays = 12` core impact parameters plus tangent rays at every radial shell) for $\nu_e, \bar\nu_e, \nu_x$ (using Bruenn stimulated absorption $\kappa_a^* = \kappa_a/(1 - f_{\rm eq})$, uniform-matter Skyrme opacities evaluated directly at every radial shell and every energy node for $\rho \ge 10^{11}\ \mathrm{g\ cm^{-3}}$ with no radial or energy interpolation, analytic dilute-nucleon rates matching the exact same couplings below $10^{11}\ \mathrm{g\ cm^{-3}}$, and a fixed pair/bremsstrahlung thermalization baseline $\kappa_{a,\nu_x} = 8\times 10^{-9}(\rho/10^{12})^2 (T/5)^3 (15/E)\ \mathrm{cm}^{-1}$). Along each ray segment we use Numba-compiled **piecewise-parabolic short characteristics** (Olson & Kunasz 1987, JQSRT 38, 325) with logarithmic-mean optical depth $\Delta\tau = \frac{\kappa_2 - \kappa_1}{\ln(\kappa_2/\kappa_1)}\Delta s$ and exact piecewise-linear angular moment weights (`wJ, wH, wK`, enforcing $K/J = 1/3$ identically in the isotropic limit), coupled to a Krylov **GMRES** linear solver (`rtol = 1e-11`, exact dense fallback). This upgrade eliminates two numerical pathologies of piecewise-linear short characteristics with fixed-iteration diagonal ALI in high-albedo ($\kappa_s \gg \kappa_a$) $\nu_x$ layers: (i) the $O(\Delta\tau)$ asymptotic diffusion error where linear $S(\tau)$ omits the $\frac{1}{3}\partial_\tau^2 S$ diffusion term, and (ii) $O(N_r^2)$ diagonal-ALI stagnation as $N_r$ increases. The flux prefactor uses $4\pi/(hc)^3$ with $h=2\pi\hbar$ (verified to match Stefan–Boltzmann $(7/8)\sigma_{\rm SB} T^4/2$ per Weyl neutrino). Net volumetric heating is
$$Q_{\rm vol}(r) = c\,\frac{4\pi}{(hc)^3} \sum_{\nu_e,\bar\nu_e} \int E^3\,\kappa_a^*(r,E)\,[J(r,E) - f_{\rm eq}(r,E)]\,dE.$$

**Gain-region definition:** Following standard core-collapse supernova practice (Bethe & Wilson 1985; Janka 2001), we define the **self-consistent gain radius $R_g$** as the outermost zero-crossing below the shock $R_s$ where $Q_{\rm vol}(r)$ switches from net cooling ($Q_{\rm vol} \le 0$) to sustained net heating ($Q_{\rm vol} > 0$) extending continuously to $R_s$ (located by linear interpolation between the bracketing shells, with $\dot{Q}_{\rm gain} = 0$ if $Q_{\rm vol}(R_s) \le 0$, as on the pure-cooling compact Profile C). Our primary heating metric is the exact integral over this contiguous post-shock gain layer:
$$\dot{Q}_{\rm gain} = \int_{R_g}^{R_s} 4\pi r^2 Q_{\rm vol}(r)\,dr, \qquad \eta_{\rm heat} = \frac{\dot{Q}_{\rm gain}}{L_{\nu_e} + L_{\bar\nu_e}}.$$
To separate local heating-rate changes from gain-radius displacement without cooling-layer contamination, we also report `Q_refR` integrated over the fixed reference volume $[R_{g,{\rm ref}}, R_s]$ anchored at the baseline `Sky3s_RPA_WM` gain radius ($94.48\ \mathrm{km}$ on A, $51.67\ \mathrm{km}$ on B), as well as `Q_nom` integrated over the nominal analytic window $[R_g^{\rm nom}, R_s]$ (`[75, 150]` km on A, `[60, 130]` km on B, `[24, 28]` km on C) for explicit transparency.

Analytic profile parameters (`build_profile`, `r_min = 12 km` for A/B, `10 km` for C, evaluated at $N_r = 144$):
- **Profile A** (`t_pb ~ 200 ms`, $R_s=150\ \mathrm{km}$, $R_g^{\rm nom}=75\ \mathrm{km}$, actual $R_g=94.48\ \mathrm{km}$): $\rho_c=2.52\times 10^{14}\ \mathrm{g\ cm^{-3}}$, $T_{\max}=23.2\ \mathrm{MeV}$, $Y_{e,\min}=0.123$.
- **Profile B** (`t_pb ~ 400 ms`, $R_s=130\ \mathrm{km}$, $R_g^{\rm nom}=60\ \mathrm{km}$, actual $R_g=51.67\ \mathrm{km}$): $\rho_c=3.57\times 10^{14}\ \mathrm{g\ cm^{-3}}$, $T_{\max}=28.9\ \mathrm{MeV}$, $Y_{e,\min}=0.115$.
- **Profile C** (compact late-time PNS cooling surface, $R_s=28\ \mathrm{km}$, $R_g^{\rm nom}=24\ \mathrm{km}$, pure cooling): $\rho_c=4.13\times 10^{14}\ \mathrm{g\ cm^{-3}}$, $T_{\max}=37.1\ \mathrm{MeV}$, $Y_{e,\min}=0.068$.

---

## 4. Verification, Sum Rules, and Convergence

### 4.1 Standalone 9-Check Verification Suite (`verify_identities.py`)
Running `python3 -u verify_identities.py` (~12 s, 1 core) passes all 9 checks:
1. **EOS thermodynamic consistency (`Sky3s`):** $|\Delta P|/P = 1.55\times 10^{-10}$.
2. **Analytic Lindhard $\operatorname{Im}\Pi_0$:** `relerr = 3.82e-16`.
3. **Detailed balance (`SLy5`+SO+$\nabla s$+tensor $C^F$):** max `relerr = 1.05e-16` (`benchmarks.json`: NC `9.6e-18..8.6e-17`, CC `8.5e-21..8.2e-20`).
4. **SNM isospin invariance ($S_{\rm CC} = S_{nn,nn} - S_{nn,pp}$, `SLy5`+SO+$\nabla s$+tensor):** max `relerr = 4.41e-16`.
5. **Brute-force 3D $(k,\theta,\phi)\times 4$-Pauli Bethe–Salpeter vs separable matrix blocks (all couplings $v_1\text{–}v_8 + v_{\nabla s} + c^F=32$ active):** `S0_SO (4x4): 8.19e-17`, `S1_M0 (6x6): 2.37e-16`, `S1_M1 (8x8): 7.34e-17`.
6. **Energy-weighted $f$-sum rules (`Sky3s`, SNM $\rho=0.16$, $q=0.35\ \mathrm{fm}^{-1}$):** `HF = 2.99e-14`, `RPA_IS = 1.66e-05`, `RPA_IV = 1.28e-04` (see table below for all 4 forces).
7. **Numba-JIT vs pure-NumPy NC opacity:** `relerr = 2.35e-16` (CC `0.00e+00–1e-12` vs saved QUADPACK benchmarks).
8. **Finite-$T$ Landau $p_{\rm eff}^2$ vs $(\partial\tau/\partial\rho)_T$:** `relerr = 2.28e-13`.
9. **1D Boltzmann solver checks (parabolic short characteristics + exact moment weights + GMRES):** `flux_cons = 5.01e-03`, optically thick `diff_err = 6.37e-03`, Eddington factor `K/J(i=10) = 0.33334` (exact $1/3$).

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

Independent `M_1`/`M_3` asymptotic checks (vs `1207.4006`) with isolated couplings confirm `C^F = ±20` (`m1_L/base-1)/(m*rho*C^F) = -2.0000`, `m1_T/base = +1.000000`, `M_3` slopes `L = -2.00229` (exact `-2`), `T = +0.66698` (exact `+2/3`); `C^{sT} = ±20` (`m1 = -2.0000`, `M_3` slope `-0.66830`, exact `-2/3`); `C^{\nabla s} = 40` (`dm3_L/dm3_{Cs=100} = +0.04900`, exact `40*0.35^2/100`).

**1D transport radial grid convergence (`N_E = 14`, zero radial/energy interpolation, parabolic short characteristics + exact angular moment weights + GMRES, `data/transport_1d.json`):**

*Full interacting `Sky3s_RPA_WM` (with WM heating shift vs `Sky3s_RPA_noWM` over self-consistent $[R_g, R_s]$):*

| Profile / `N_r` | `L_nue` [B/s] ($\Delta$) | `L_an` [B/s] ($\Delta$) | `L_x` [B/s] ($\Delta$) | `<E_x>` [MeV] | `Q_gain` [B/s] ($\Delta$) | WM $\Delta Q_{\rm gain}$ | `R_g` [km] |
|---|---:|---:|---:|---:|---:|---:|---:|
| **A** `36` | `55.563` (—) | `25.619` (—) | `45.999` (—) | `17.211` | `3.309` (—) | `-3.61%` | `94.66` |
| **A** `72` | `55.619` (`+0.101%`) | `25.565` (`-0.209%`) | `46.262` (`+0.571%`) | `17.665` | `3.304` (`-0.167%`) | `-3.63%` | `94.44` |
| **A** `144` *(prod)* | `55.668` (`+0.087%`) | `25.594` (`+0.114%`) | `46.336` (`+0.161%`) | `17.745` | `3.306` (`+0.078%`) | `-3.62%` | `94.48` |
| **A** `288` | `55.699` (`+0.055%`) | `25.618` (`+0.092%`) | `46.373` (`+0.079%`) | `17.756` | `3.311` (`+0.144%`) | `-3.62%` | `94.45` |
| **B** `36` | `56.208` (—) | `88.093` (—) | `49.198` (—) | `17.958` | `30.331` (—) | `-9.84%` | `51.41` |
| **B** `72` | `56.296` (`+0.157%`) | `87.592` (`-0.570%`) | `49.629` (`+0.877%`) | `18.389` | `29.877` (`-1.497%`) | `-9.98%` | `51.71` |
| **B** `144` *(prod)* | `56.352` (`+0.100%`) | `87.625` (`+0.038%`) | `49.647` (`+0.036%`) | `18.452` | `29.745` (`-0.442%`) | `-10.02%` | `51.67` |
| **B** `288` | `56.380` (`+0.049%`) | `87.683` (`+0.066%`) | `49.668` (`+0.042%`) | `18.459` | `29.739` (`-0.021%`) | `-10.02%` | `51.67` |
| **C** `36` | `30.834` (—) | `111.324` (—) | `36.000` (—) | `18.591` | `0.000` (—) | — | `28.00` |
| **C** `72` | `31.246` (`+1.337%`) | `114.397` (`+2.761%`) | `36.305` (`+0.848%`) | `18.718` | `0.000` (—) | — | `28.00` |
| **C** `144` *(prod)* | `31.473` (`+0.724%`) | `115.333` (`+0.818%`) | `36.430` (`+0.343%`) | `18.755` | `0.000` (—) | — | `28.00` |
| **C** `288` | `31.576` (`+0.330%`) | `115.644` (`+0.269%`) | `36.475` (`+0.124%`) | `18.766` | `0.000` (—) | — | `28.00` |

*Dilute/Ideal baseline `Ideal_WM` (with WM heating shift vs `Ideal_noWM`):*

| Profile / `N_r` | `L_nue` [B/s] ($\Delta$) | `L_an` [B/s] ($\Delta$) | `L_x` [B/s] ($\Delta$) | `<E_x>` [MeV] | `Q_gain` [B/s] ($\Delta$) | WM $\Delta Q_{\rm gain}$ | `R_g` [km] |
|---|---:|---:|---:|---:|---:|---:|---:|
| **A** `36` | `55.964` (—) | `25.185` (—) | `41.162` (—) | `16.564` | `3.286` (—) | `-3.67%` | `94.76` |
| **A** `72` | `56.018` (`+0.098%`) | `25.116` (`-0.274%`) | `41.467` (`+0.742%`) | `17.025` | `3.278` (`-0.270%`) | `-3.69%` | `94.55` |
| **A** `144` *(prod)* | `56.072` (`+0.095%`) | `25.148` (`+0.129%`) | `41.556` (`+0.214%`) | `17.110` | `3.282` (`+0.149%`) | `-3.69%` | `94.58` |
| **A** `288` | `56.100` (`+0.050%`) | `25.169` (`+0.084%`) | `41.586` (`+0.073%`) | `17.120` | `3.286` (`+0.098%`) | `-3.69%` | `94.57` |
| **B** `36` | `56.650` (—) | `87.361` (—) | `44.758` (—) | `17.348` | `30.129` (—) | `-10.00%` | `51.49` |
| **B** `72` | `56.745` (`+0.169%`) | `86.783` (`-0.662%`) | `45.121` (`+0.812%`) | `17.791` | `29.536` (`-1.968%`) | `-10.16%` | `51.79` |
| **B** `144` *(prod)* | `56.803` (`+0.101%`) | `86.829` (`+0.054%`) | `45.151` (`+0.067%`) | `17.860` | `29.449` (`-0.294%`) | `-10.20%` | `51.73` |
| **B** `288` | `56.830` (`+0.048%`) | `86.886` (`+0.066%`) | `45.172` (`+0.046%`) | `17.867` | `29.441` (`-0.026%`) | `-10.20%` | `51.74` |
| **C** `36` | `31.895` (—) | `107.471` (—) | `31.636` (—) | `17.859` | `0.000` (—) | — | `28.00` |
| **C** `72` | `32.330` (`+1.363%`) | `110.963` (`+3.250%`) | `31.916` (`+0.883%`) | `17.988` | `0.000` (—) | — | `28.00` |
| **C** `144` *(prod)* | `32.574` (`+0.754%`) | `112.027` (`+0.959%`) | `32.035` (`+0.374%`) | `18.028` | `0.000` (—) | — | `28.00` |
| **C** `288` | `32.690` (`+0.357%`) | `112.373` (`+0.310%`) | `32.079` (`+0.138%`) | `18.041` | `0.000` (—) | — | `28.00` |

*Additional transport convergence checks (`data/transport_1d.json`):*
- **Energy grid (`N_r = 144`, `Ideal_WM`, `N_E = 14` vs `24`):** shifts are `+0.015%` (`L_nue`), `-0.001%` (`L_an`), `0.000%` (`L_x`), `+0.016%` (`Q_gain`) on A; `+0.002%`, `0.000%`, `0.000%`, `+0.003%` on B; and `+0.009%`, `0.000%`, `0.000%` on C.
- **Core rays (`n_core_rays = 12` vs `24`, `N_r = 144`):** all luminosities agree to `< 1e-5` relative difference on A and C.
- **Opacity quadrature (`(n_mu, n_w, n_gl) = (6, 20, 20)` vs `(8, 24, 24)` at `N_r = 144`, `Sky3s_RPA_WM`):** shifts are `+0.0005%` (`L_nue`), `+0.0033%` (`L_an`), `+0.0056%` (`L_x`), `+0.0007%` (`Q_gain`) on A, and `-0.0043%` (`L_nue`), `+0.0026%` (`L_an`), `+0.0060%` (`L_x`) on C.
- **Direct differential EOS convergence (`SLy4` vs `Sky3s` on Profile C at `N_r = 288`, `sly4_c_288_check`):** `SLy4` itself shifts by `+0.350%` (`L_nue`), `+0.268%` (`L_an`), `+0.124%` (`L_x`) from `144` to `288`, so the discretization residuals cancel in the ratio: `SLy4 / Sky3s - 1` moves from `(-9.42%, +6.32%, -2.36%)` at `N_r = 144` to **`(-9.40%, +6.32%, -2.36%)`** at `N_r = 288` ($\le 0.02$ percentage points).
- **Residual discretization error at production `(144, 14)` vs `(288, 14)`:** $\le 0.09\%$ on all luminosities and $\le 0.14\%$ on `Q_gain` for Profiles A and B (with `0.00%` change in WM heating shifts), and $\le 0.36\%$ (`L_nue`), $\le 0.31\%$ (`L_an`), $\le 0.14\%$ (`L_x`) on Profile C — 15–30$\times$ smaller than all quoted physical EOS and many-body shifts (and $\le 0.02$ percentage points on the differential `SLy4` vs `Sky3s` shifts).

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

All production transport runs use $(N_r, N_E) = (144, 14)$ with direct opacity evaluation at every radial shell and every energy node (zero radial or energy interpolation). Luminosities and heating rates are in Bethe/s ($10^{51}\ \mathrm{erg\ s^{-1}}$), energies in MeV, and radii in km; `Q_gain` / `eta` integrate over each model's self-consistent contiguous post-shock gain region $[R_g, R_s]$, `Q_refR` integrates over the fixed reference heating window $[R_{g,{\rm ref}}, R_s]$ anchored at `Sky3s_RPA_WM`'s gain radius ($94.48\ \mathrm{km}$ on A, $51.67\ \mathrm{km}$ on B), and `Q_nom` integrates over the nominal analytic window $[R_g^{\rm nom}, R_s]$.

### Profile A (`t_pb ~ 200 ms`, $R_s=150\ \mathrm{km}$, $R_g^{\rm nom}=75\ \mathrm{km}$, $R_{g,{\rm ref}}=94.48\ \mathrm{km}$, $\rho_c=2.52\times 10^{14}$, $T_{\max}=23.2\ \mathrm{MeV}$)

| Model | `L_nue` | `<E_nue>` | `R_eff,e` | `L_an` | `<E_an>` | `R_eff,a` | `L_x` | `<E_x>` | `alpha_x` | `Q_gain` | `Q_refR` | `Q_nom` | `eta` | `R_g` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Sky3s_RPA_WM` | `55.67` | `10.85` | `54.58` | `25.59` | `14.08` | `55.36` | `46.34` | `17.74` | `1.61` | `3.31` | `3.31` | `0.95` | `4.07%` | `94.48` |
| `Sky3s_RPA_noWM` | `56.73` | `10.95` | `53.93` | `24.77` | `13.82` | `56.22` | `46.47` | `17.77` | `1.60` | `3.43` | `3.42` | `1.60` | `4.21%` | `93.01` |
| `Sky3s_RPA_Horowitz` | `56.18` | `10.91` | `54.14` | `25.94` | `14.23` | `54.70` | `46.34` | `17.74` | `1.61` | `3.17` | `3.17` | `0.88` | `3.86%` | `94.60` |
| `Sky3s_Landau_WM` | `55.67` | `10.85` | `54.58` | `25.60` | `14.07` | `55.36` | `46.32` | `17.74` | `1.61` | `3.31` | `3.31` | `0.95` | `4.07%` | `94.48` |
| `Sky3s_HF_WM` | `55.63` | `10.81` | `54.58` | `25.47` | `14.19` | `55.43` | `43.95` | `17.57` | `1.59` | `3.29` | `3.29` | `0.93` | `4.06%` | `94.54` |
| `Sky3s_SpinM30` | `55.66` | `10.83` | `54.58` | `25.56` | `14.10` | `55.39` | `45.49` | `17.68` | `1.60` | `3.30` | `3.30` | `0.95` | `4.07%` | `94.50` |
| `Sky3s_SpinP30` | `55.66` | `10.86` | `54.58` | `25.62` | `14.05` | `55.34` | `47.16` | `17.80` | `1.62` | `3.31` | `3.31` | `0.96` | `4.07%` | `94.46` |
| `Sky3s_TensorP40` | `55.66` | `10.85` | `54.58` | `25.60` | `14.07` | `55.36` | `46.45` | `17.75` | `1.61` | `3.31` | `3.31` | `0.96` | `4.07%` | `94.48` |
| `Sky3_RPA_WM` | `55.65` | `10.85` | `54.58` | `25.60` | `14.07` | `55.36` | `46.29` | `17.74` | `1.61` | `3.31` | `3.31` | `0.95` | `4.07%` | `94.48` |
| `Sky4s_RPA_WM` | `55.59` | `10.85` | `54.59` | `25.66` | `14.08` | `55.35` | `46.33` | `17.74` | `1.61` | `3.31` | `3.31` | `0.96` | `4.07%` | `94.47` |
| `BSk20_RPA_WM` | `54.87` | `10.85` | `54.67` | `26.19` | `14.09` | `55.26` | `45.72` | `17.69` | `1.61` | `3.32` | `3.32` | `0.98` | `4.09%` | `94.42` |
| `SLy4_RPA_WM` | `54.65` | `10.85` | `54.71` | `26.19` | `14.22` | `55.32` | `45.59` | `17.69` | `1.61` | `3.32` | `3.32` | `0.98` | `4.11%` | `94.42` |
| `Ideal_WM` | `56.07` | `10.83` | `54.49` | `25.15` | `14.13` | `55.52` | `41.56` | `17.11` | `1.64` | `3.28` | `3.28` | `0.90` | `4.04%` | `94.58` |
| `Ideal_noWM` | `57.14` | `10.93` | `53.84` | `24.37` | `13.87` | `56.38` | `41.56` | `17.11` | `1.64` | `3.41` | `3.40` | `1.55` | `4.18%` | `93.11` |

### Profile B (`t_pb ~ 400 ms`, $R_s=130\ \mathrm{km}$, $R_g^{\rm nom}=60\ \mathrm{km}$, $R_{g,{\rm ref}}=51.67\ \mathrm{km}$, $\rho_c=3.57\times 10^{14}$, $T_{\max}=28.9\ \mathrm{MeV}$)

| Model | `L_nue` | `<E_nue>` | `R_eff,e` | `L_an` | `<E_an>` | `R_eff,a` | `L_x` | `<E_x>` | `alpha_x` | `Q_gain` | `Q_refR` | `Q_nom` | `eta` | `R_g` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Sky3s_RPA_WM` | `56.35` | `12.55` | `52.35` | `87.63` | `16.81` | `53.28` | `49.65` | `18.45` | `1.64` | `29.75` | `29.75` | `26.07` | `20.66%` | `51.67` |
| `Sky3s_RPA_noWM` | `57.43` | `12.68` | `51.63` | `83.72` | `16.40` | `54.04` | `49.79` | `18.48` | `1.64` | `33.06` | `33.02` | `28.06` | `23.42%` | `51.16` |
| `Sky3s_RPA_Horowitz` | `56.86` | `12.63` | `51.86` | `89.51` | `17.07` | `52.63` | `49.65` | `18.45` | `1.64` | `27.37` | `27.35` | `24.49` | `18.70%` | `52.17` |
| `Sky3s_HF_WM` | `56.26` | `12.53` | `52.37` | `87.51` | `16.87` | `53.31` | `47.40` | `18.30` | `1.63` | `29.71` | `29.71` | `26.04` | `20.66%` | `51.68` |
| `Sky3_RPA_WM` | `56.34` | `12.56` | `52.35` | `87.63` | `16.80` | `53.28` | `49.60` | `18.44` | `1.65` | `29.75` | `29.75` | `26.07` | `20.66%` | `51.67` |
| `Sky4s_RPA_WM` | `56.28` | `12.56` | `52.36` | `87.76` | `16.81` | `53.28` | `49.64` | `18.45` | `1.64` | `29.80` | `29.80` | `26.10` | `20.69%` | `51.66` |
| `BSk20_RPA_WM` | `55.65` | `12.59` | `52.47` | `88.93` | `16.81` | `53.23` | `49.03` | `18.40` | `1.64` | `30.26` | `30.26` | `26.43` | `20.93%` | `51.58` |
| `SLy4_RPA_WM` | `55.44` | `12.61` | `52.52` | `89.10` | `16.88` | `53.17` | `48.92` | `18.40` | `1.64` | `30.37` | `30.36` | `26.51` | `21.01%` | `51.56` |
| `Ideal_WM` | `56.80` | `12.51` | `52.23` | `86.83` | `16.86` | `53.36` | `45.15` | `17.86` | `1.67` | `29.45` | `29.45` | `25.87` | `20.50%` | `51.73` |
| `Ideal_noWM` | `57.89` | `12.63` | `51.52` | `83.02` | `16.45` | `54.12` | `45.15` | `17.86` | `1.67` | `32.79` | `32.77` | `27.90` | `23.27%` | `51.22` |

### Profile C (compact late-time PNS cooling surface, $R_s=28\ \mathrm{km}$, $\rho_c=4.13\times 10^{14}$, $T_{\max}=37.1\ \mathrm{MeV}$; pure cooling, `Q_gain = 0`)

| Model | `L_nue` | `<E_nue>` | `R_eff,e` | `L_an` | `<E_an>` | `R_eff,a` | `L_x` | `<E_x>` | `alpha_x` | `Q_nom` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Sky3s_RPA_WM` | `31.47` | `15.87` | `27.13` | `115.33` | `24.58` | `26.60` | `36.43` | `18.75` | `1.74` | `-116.80` |
| `Sky3s_RPA_noWM` | `32.31` | `15.91` | `27.10` | `118.80` | `24.62` | `26.70` | `36.54` | `18.78` | `1.73` | `-118.09` |
| `Sky3s_RPA_Horowitz` | `31.88` | `15.89` | `27.11` | `109.54` | `24.33` | `26.52` | `36.43` | `18.75` | `1.74` | `-108.80` |
| `Sky3s_Landau_WM` | `31.47` | `15.87` | `27.14` | `115.34` | `24.58` | `26.60` | `36.41` | `18.75` | `1.74` | `-116.80` |
| `Sky3s_HF_WM` | `30.96` | `15.85` | `27.19` | `115.39` | `24.79` | `26.63` | `34.08` | `18.51` | `1.71` | `-120.76` |
| `Sky3s_SpinM30` | `31.33` | `15.85` | `27.15` | `115.32` | `24.62` | `26.61` | `35.59` | `18.67` | `1.73` | `-117.88` |
| `Sky3s_SpinP30` | `31.59` | `15.92` | `27.12` | `115.35` | `24.54` | `26.60` | `37.25` | `18.84` | `1.75` | `-115.72` |
| `Sky3s_TensorP40` | `31.48` | `15.88` | `27.13` | `115.35` | `24.56` | `26.60` | `36.55` | `18.77` | `1.74` | `-116.63` |
| `Sky3_RPA_WM` | `31.47` | `15.90` | `27.13` | `115.29` | `24.57` | `26.60` | `36.34` | `18.74` | `1.74` | `-116.59` |
| `Sky4s_RPA_WM` | `31.23` | `15.88` | `27.14` | `115.94` | `24.59` | `26.60` | `36.41` | `18.75` | `1.74` | `-117.61` |
| `BSk20_RPA_WM` | `29.14` | `15.95` | `27.19` | `121.36` | `24.62` | `26.58` | `35.65` | `18.67` | `1.73` | `-125.11` |
| `SLy4_RPA_WM` | `28.51` | `16.06` | `27.21` | `122.62` | `24.87` | `26.57` | `35.57` | `18.66` | `1.73` | `-127.59` |
| `Ideal_WM` | `32.57` | `15.70` | `27.11` | `112.03` | `24.71` | `26.69` | `32.04` | `18.03` | `1.76` | `-113.00` |
| `Ideal_noWM` | `33.41` | `15.73` | `27.08` | `115.82` | `24.76` | `26.79` | `32.04` | `18.03` | `1.76` | `-114.16` |

### Key Transport Takeaways
1. **Why 20–64% high-density opacity spreads compress to 1–10% fixed-background shifts:** In post-bounce Profiles A and B, electron-flavor neutrinospheres sit at $\rho \sim 10^{11}\text{–}10^{12}\ \mathrm{g\ cm^{-3}}$ (dilute-dominated), leaving $\nu_x$ as the primary nuclear-correlation probe (`Ideal`$\to$`RPA`: `L_x +11.50%` / `+0.64 MeV` in A, `+9.96%` / `+0.59 MeV` in B; `HF`$\to$`RPA`: `+5.42%` / `+0.18 MeV` in A, `+4.74%` / `+0.15 MeV` in B; spin $\pm 30\%$: $\pm 1.8\%$ in A). Only when the decoupling surface enters dense uniform matter (**Profile C**) do EOS differences reach `~2–9%` across all flavors (`SLy4` vs `Sky3s`: `L_nue -9.42%`, `L_an +6.32%`, `L_x -2.36%`; `BSk20`: `L_nue -7.42%`, `L_an +5.23%`, `L_x -2.15%`; `Ideal`$\to$`RPA`: `L_x +13.72%`, `+0.73 MeV`; `HF`$\to$`RPA`: `+6.91%`, `+0.24 MeV`; spin $\pm 30\%$: $\pm 2.3\%$). Because these converged shifts are 15–30$\times$ larger than the `144 -> 288` radial discretization residual ($\le 0.36\%$), they are numerically robust. Even in Profile C, `R_eff` lies near $\rho \sim 10^{12}$, so `TensorP40` shifts `L_x` by only `+0.34%` on a fixed background — dynamic PNS contraction and core-cooling feedback in coupled radiation-hydro are required to amplify the `22–64%` core opacity spreads.
2. **Weak magnetism is the single largest lever on gain-region heating, and gain-region boundaries must match the transport solution:** Comparing `Sky3s_RPA_WM` vs `noWM` over each model's self-consistent contiguous post-shock gain region $[R_g, R_s]$, exact WM shifts `Q_gain` by **`-3.62%`** on Profile A (`3.430 -> 3.306 B/s`, `R_g: 93.01 -> 94.48 km`, `eta: 4.21% -> 4.07%`) and **`-10.02%`** on Profile B (`33.059 -> 29.745 B/s`, `R_g: 51.16 -> 51.67 km`, `eta: 23.42% -> 20.66%`, `L_an: +4.66%`, `<E_an>: +0.41 MeV`). Holding the integration volume fixed at the baseline `Sky3s_RPA_WM` gain radius (`Q_refR` over $[94.48, 150]\ \mathrm{km}$ on A and $[51.67, 130]\ \mathrm{km}$ on B) gives nearly identical shifts of **`-3.37%`** (A) and **`-9.93%`** (B), showing the reduction is driven primarily by local heating suppression rather than gain-radius displacement. Replacing exact WM with Horowitz (2002) lowers `Q_gain` by a further **`-4.07%`** on A and **`-7.99%`** on B, and reduces `L_an` on C by **`-5.03%`** (`109.54` vs `115.33`), because Horowitz's `-7.22 E/m_N` suppresses $\bar\nu_e$ emissivity and absorption more strongly than nonrelativistic exact WM.
3. **Reconciliation with nominal analytic windows (`Q_nom`) and earlier `Q_gain_pos` bug:** Evaluating signed heating over the nominal analytic window `[R_g_nom, R_s]` gives `-40.18%` on Profile A (`0.954` vs `1.595 B/s` on `[75, 150] km`) and `-7.12%` on Profile B (`26.067` vs `28.064 B/s` on `[60, 130] km`) because `R_g_nom` does not match the transport solution's actual gain radius: on Profile A, `[75, 94.48] km` is `19.5 km` of strong net cooling (`-2.35 B/s`) that cancels 71% of the `+3.31 B/s` gain-layer heating, producing an artificial cancellation-amplified percentage; on Profile B, `[60, 130] km` omits the innermost `8.3 km` (`[51.67, 60] km`) of the gain layer where WM heating suppression is largest. In addition, an earlier version's `np.trapezoid(dQ[mask_pos], r[mask_pos])` subsetted non-contiguous positive nodes across a cooling gap (connecting a tiny positive bump near `r = 55–59 km` in `Ideal_noWM` directly to `r = 94.6 km` at `N_r = 72`), which caused the spurious `-3% -> -11%` jump; restricting to the contiguous post-shock gain region $[R_g, R_s]$ eliminates both artifacts (`Ideal` WM shift is `-3.69%` at `N_r = 72, 144, 288` on A and `-10.20%` at `N_r = 144, 288` on B).
4. **Finite-$T$ Landau replaces full RPA to $\le 0.05\%$ in transport:** `Sky3s_Landau_WM` reproduces `Sky3s_RPA_WM` to `0.00–0.05%` in all luminosities, mean energies, and `Q_gain` across Profiles A and C, making it an attractive drop-in surrogate for large-scale 3D CCSN codes where full zero-broadening RPA is costly.

---

## 8. Weakest Steps, Caveats, and Open Questions

- **Weakest steps:** (1) Fixed-background, isoenergetic 1D spherical Boltzmann transport without hydrodynamics, EOS/contraction feedback, or inelastic energy-transfer scattering kernels (so high-density `22–64%` core opacity spreads are only partially sampled; residual radial discretization error at `(144,14)` vs `(288,14)` is $\le 0.36\%$ on Profile C and $\le 0.14\%$ on Profiles A and B, with zero radial or energy interpolation); (2) nonrelativistic kinematics omit $\sim -3.1 E/m_N$ relativistic nucleon recoil present in Horowitz (2002) and full RHF (`2605.17563`), and use $g_A = 1.23$ (matching `2207.05927`/`2611.29499`) rather than PDG $1.2754$; (3) non-monotonic `8.73e-4` dip in `cc_nu` at `(64,64,16)` and harmless `scipy.integrate.IntegrationWarning` messages during peak-seeded `quad` in deep low-$T$ tails/sharp zero-sound ridges; (4) fixed analytic $\kappa_{a,\nu_x}$ baseline and uniform-matter assumption down to $10^{11}\ \mathrm{g\ cm^{-3}}$ (no virial light clusters or nuclear pasta below $\sim 0.01\ \mathrm{fm}^{-3}$).
- **Still open:** Full 3D GR neutrino-radiation-MHD CCSN simulations with consistent dynamical EOS + opacity feedback (including inelastic energy exchange and non-isoenergetic thermalization); consistent chiral-EFT/ab initio finite-$T$ dynamical spin & isovector response functions matching both `2401.10737` BHF+virial and `2306.04500` NLEFT while constraining $C_t^F$ zero-range tensor terms; relativistic kinematics/recoil combined with full RPA (bridging `2605.17563` and `2611.29499`); subsaturation nuclear clusters/pasta; 2p2h/modified Urca/finite nucleon width; superfluid pairing; muons/hyperons/pions; and collective neutrino flavor oscillations.

---

## 9. Reproduction

All code and generated datasets live in this submission folder. Enforcing single-threaded BLAS/Numba and local `TMPDIR`, the full end-to-end pipeline runs via:

```bash
bash reproduce.sh
```

Observed runtimes ($\le 3\ \mathrm{GB}$ RAM):
- `verify_identities.py`: `~12 s` (1 CPU core; 9/9 exact checks pass)
- `benchmarks.py`: `data/benchmarks.json` (65 KB; with the Numba/C-callback `fast_rpa.py`, reproduces all entries to `1e-16–1e-12`)
- `uncertainty_budget.py`: `data/uncertainty_budget.json` (160 KB)
- `transport_1d.py`: `~3370 s` on 2 CPU cores (`TRANSPORT_WORKERS=2`; `--fresh` recomputes from scratch; default checkpoint-resumable), producing `data/transport_1d.json` (all 38 production runs at `N_r = 144, N_E = 14` with zero radial/energy interpolation, full `N_r = 36, 72, 144, 288` radial convergence tables for both `Ideal` and `Sky3s_RPA` on Profiles A, B, C, `N_E = 10..24` energy convergence, `(6, 20, 20)` vs `(8, 24, 24)` opacity quadrature checks, and a direct `SLy4` vs `Sky3s` Profile C check at `N_r = 288`).
