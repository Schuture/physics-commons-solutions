# PC-004776: Self-Consistent Finite-Temperature Extended Skyrme HF+RPA Neutrino Opacities, Systematic Uncertainty Budget, and 1D Supernova Transport

**Verdict:** `partial` (genuinely new, reproducible advance beyond settled prior work `2207.05927` and 2023–Nov 2026 Skyrme/BHF/NLEFT papers; full 3D GR neutrino-radiation-MHD hydro, subsaturation nuclear clusters/pasta, 2p2h/modified Urca/finite nucleon width, superfluid pairing, and collective flavor oscillations remain open).

---

## 1. Executive Summary and Scope

This work constructs, verifies, and applies a self-contained, single-core finite-temperature extended Skyrme Hartree–Fock + Random Phase Approximation (HF+RPA) neutrino-matter opacity and fixed-background 1D spherical Boltzmann transport framework covering the uniform-matter densities relevant near and beneath proto-neutron star (PNS) decoupling layers ($\rho_b = 0.004\text{–}0.256\ \mathrm{fm}^{-3}$, i.e., $6.6 \times 10^{12}\text{–}4.3 \times 10^{14}\ \mathrm{g\ cm^{-3}}$, $T = 5\text{–}30\ \mathrm{MeV}$, $Y_p = 0.04\text{–}0.25$, $E_\nu = 2\text{–}80\ \mathrm{MeV}$).

### What is established here (advances beyond `2207.05927` and 2023–Nov 2026 literature)
1. **Exact zero-broadening separable-matrix finite-$T$ Skyrme HF+RPA solver with full extended couplings** ([skyrme_eos.py](file://skyrme_eos.py), [skyrme_rpa.py](file://skyrme_rpa.py), [fast_rpa.py](file://fast_rpa.py)): solves both neutral-current (NC) scattering and charged-current (CC) absorption/emission consistently from the *same* finite-$T$ extended Skyrme energy density functional across 9 parametrizations (`Sky3`, `Sky4`, `Sky3s`, `Sky4s`, `SLy4`, `SLy5`, `BSk19`, `BSk20`, `BSk21`) plus `Ideal`, retaining spin-orbit ($W_0$), spin-gradient ($C_t^{\nabla s}$), density-dependent spin-tensor ($C_t^{sT}$), and momentum-dependent zero-range tensor ($C_t^F$) couplings, analytic quadratic cusp-root splitting (zero artificial $\eta$), the neutron–proton rest-mass difference $\Delta m_{np} = m_n - m_p = 1.29333\ \mathrm{MeV}$ in CC lepton energies, Pauli blocking, thresholds, and $\mu_{\nu_e}^{\rm eq}$, and weak magnetism (WM) following `2611.29499`. Brute-force 3D $(k,\theta,\phi)\times 4$-Pauli Bethe–Salpeter checks pass to $7.3\times 10^{-17}\text{–}2.4\times 10^{-16}$ with all couplings active, and full CC detailed balance with $\Delta m_{np}$ passes to $9.8\times 10^{-13}$.
2. **Independent cross-validation against 2024–2026 microscopic & Skyrme benchmarks** (`data/benchmarks.json`):
   - **BHF+virial PNM `S_V(0), S_A(0)` (`2401.10737`, 18 points):** `Sky3s`/`Sky4s` achieve the lowest axial static structure factor RMSE (`0.0367` vs `Sky3` `0.0408`, `SLy4` `0.0527`, `BSk20` `0.0802`, `SLy5` `0.1115`, `Ideal` `0.2525`).
   - **Ab initio NLEFT N$^3$LO PNM EOS (`2306.04500`, PRL 2024):** at $T=20\ \mathrm{MeV}$, `Sky4s`/`Sky3s` (`\mu` RMSE `1.100`/`1.325 MeV`) halve `SLy4` (`2.606 MeV`) and beat `BSk20/21` (`4.001`/`3.884 MeV`) and `Ideal` (`8.572 MeV`).
   - **Exact `SLy4` inverted-$m^*$ kinematic floor & WM enhancement mechanism (`2605.04814`, `2611.29499`):** with $\Delta m_{np} = 1.29333\ \mathrm{MeV}$ included ($\Delta U_{\rm tot} = 67.56\ \mathrm{MeV}$ on `Sky3s` and `13.43 MeV` on `SLy4` at Condition b, matching `2605.04814`), we derive and verify the exact kinematic floor $\omega_{{\rm tot},\min}(q) = \Delta U_{\rm tot} - (\hbar^2 q^2/2)/(m_p^*-m_n^*)$ that collapses `SLy4` $\bar\nu_e$ absorption at Condition (a), $E=20\ \mathrm{MeV}$ to $5.94\times 10^{-14}\ \mathrm{cm}^{-1}$ (no WM) / $1.14\times 10^{-14}$ (WM, ratio `0.193`) vs `Sky3s` $8.56\times 10^{-5}\ \mathrm{cm}^{-1}$; and show that Pauli blocking + $\Delta U_{\rm tot}$ amplifies RPA-coupled WM shifts by 4–6$\times$ above naive $E_\nu$-only Horowitz (2002) (`1.022` at $E=20\ \mathrm{MeV}$ vs `Sky3s` `1.247` at Cond a, `1.363` at Cond b, `1.510` at Cond b $E=40\ \mathrm{MeV}$).
   - **Exact finite-$T$ $l=0$ Landau approximation:** using $p_{\rm eff}^2 = (\partial\tau/\partial\rho)_T = 3(F_{1/2}/F_{-1/2})(2m^* T/\hbar^2)$ (eliminating a spurious spinodal pole seen when dropping $v_2,v_{28},v_5$ momentum terms) matches full RPA to `0.0–6.2%` for `Sky3s` across all 6 PNS conditions and `<=0.05%` in 1D transport.
3. **Unified 5-source systematic uncertainty budget & 8-force correlation matrix** (`data/uncertainty_budget.json`): simultaneously compares (i) EOS family (all 8 forces vs 5 causal-to-$0.90\ \mathrm{fm}^{-3}$/high-density forces), (ii) spin Landau coupling ($\pm 30\%$, $\pm 50\%$), (iii) spin-gradient ($C^{\nabla s} = \pm 80\ \mathrm{MeV\ fm}^5$) vs zero-range tensor ($C^F = \pm 40\ \mathrm{MeV\ fm}^5$) vs spin-orbit ($W_0 \in [0, 2 W_0]$), (iv) many-body level (Ideal / HF / finite-$T$ Landau / full RPA), and (v) weak magnetism. **Key finding beyond `2501.03411`:** $q^2$-suppressed $C^{\nabla s} = \pm 80\ \mathrm{MeV\ fm}^5$ shifts `nc_tr`/`cc_nue` by only `0.0–1.2%` at $\rho \le 0.16\ \mathrm{fm}^{-3}$ (`0.4–7.3%` at `0.256`), whereas momentum-dependent $k_{12}^2$-enhanced zero-range tensor $C^F = \pm 40\ \mathrm{MeV\ fm}^5$ generates **`22–63%` CC $\nu_e$ half-spreads and `7–11%` NC half-spreads** at $\rho \ge 0.08\ \mathrm{fm}^{-3}$. We also identify a `Sky3` vs `Sky3s` sign reversal in `cc_star_nue` from `-25.6%` ($\rho=0.02, E=5\ \mathrm{MeV}$) to `+39.4%` ($\rho=0.16, E=5\ \mathrm{MeV}$) and strong 8-force Pearson correlations ($r(m_n^*, \kappa^*_{\nu_e}) = -0.81\text{ to }-0.97$, $r(G_0^{\rm PNM}, \kappa_{\rm tr}^{\rm NC}) = -0.994$ at $\rho=0.16$).
4. **Converged fixed-background 1D spherical tangent-ray Boltzmann transport** (`data/transport_1d.json`, piecewise-parabolic short characteristics with logarithmic-mean $\Delta\tau$, exact piecewise-linear angular moment weights, and GMRES at $N_r = 144, N_E = 14$, zero radial/energy interpolation, verified to $\le 0.37\%$ against $N_r = 288$) across three explicit analytic PNS profiles with $\Delta m_{np} = 1.29333\ \mathrm{MeV}$ in both RPA and dilute branches: post-bounce `t_pb ~ 200 ms` (`A`), hotter `t_pb ~ 400 ms` (`B`), and late-time compact PNS cooling surface (`C`, $R_s = 28\ \mathrm{km}$, $T_{\max} = 37.1\ \mathrm{MeV}$). We quantify directly how `22–63%` high-density opacity spreads compress to **`1–10%` fixed-background spectral/luminosity shifts** when decoupling lies at $\rho \sim 10^{11}\text{–}10^{13}\ \mathrm{g\ cm^{-3}}$ (e.g., Profile C `SLy4` vs `Sky3s`: `L_nue -9.42%`, `L_nuebar +6.10%`, `L_nux -2.36%`; `Ideal`$\to$`RPA` `L_nux +10.0%` to `+13.7%`, `+0.59` to `+0.73 MeV`). Integrated over each model's self-consistent contiguous post-shock gain region $[R_g, R_s]$, the **weak-magnetism term alone** (omitting dilute nucleon recoil) lowers net heating by **`-6.55%`** on Profile A ($R_g = 82.40\ \mathrm{km}$; `-5.73%` at fixed $R_g$) and **`-7.67%`** on Profile B ($R_g = 51.49\ \mathrm{km}$; `-7.62%` at fixed $R_g$, `L_nuebar +4.09%`, `<E_nuebar> +0.39 MeV`); including **nucleon recoil plus weak magnetism** for the free nucleons of the gain region lowers net heating by **`-11.05%`** on Profile A ($R_g = 82.81\ \mathrm{km}$; `-10.28%` at fixed $R_g$) and **`-14.57%`** on Profile B ($R_g = 51.83\ \mathrm{km}$; `-14.56%` at fixed $R_g$) in the consistent hybrid model (`Sky3s_RPA_WM_Recoil`: RPA+WM for $\rho \ge 10^{11}\ \mathrm{g\ cm^{-3}}$, Horowitz 2002 recoil+WM for $\rho < 10^{11}\ \mathrm{g\ cm^{-3}}$), compared to **`-11.31%`** (A) and **`-15.80%`** (B) for global Horowitz (2002) and **`-9.93%`** (A) and **`-12.20%`** (B) with exact relativistic tree-level dilute recoil+WM.

### What remains explicitly open
Full 3D GR neutrino-radiation-MHD hydro with dynamical EOS/contraction feedback, subsaturation nuclear clusters/pasta ($\rho \lesssim 0.01\ \mathrm{fm}^{-3}$), inelastic energy-transfer scattering kernels in transport, relativistic nucleon recoil unified with dense dynamical RPA (bridging `2605.17563` and `2611.29499`), 2p2h/modified Urca/finite nucleon width, superfluid pairing, muons/hyperons/pions, and collective neutrino flavor oscillations.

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

**Why `partial` and not `already_solved`:** While `2207.05927` is settled for basic virial+Skyrme HF+RPA UQ and Duan & Urban (`2401.15916`–`2611.29499`) cover `Sky3s` NC/CC/WM in uniform matter, no single paper combines (i) extended $W_0+C^{\nabla s}+C^F$ coupling in a verified zero-broadening solver benchmarked against both BHF+virial (`2401.10737`) and NLEFT (`2306.04500`), (ii) the unified 5-source budget exposing $C^F$ tensor dominance over $C^{\nabla s}$ and the finite-$T$ $l=0$ Landau accuracy, and (iii) multi-profile 1D Boltzmann transport comparing the WM term alone, consistent hybrid/Horowitz/exact-relativistic recoil+WM, HF vs RPA, spin, tensor, and EOS shifts — while full 3D CCSN radiation-hydro feedback remains open per the problem statement.

---

## 3. Formalism and Numerical Implementation

### 3.1 Physical Constants and Conventions
We use $\hbar c = 197.3269804\ \mathrm{MeV\ fm}$, nucleon rest masses $m_n = 939.56542\ \mathrm{MeV}$ and $m_p = 938.27209\ \mathrm{MeV}$ with exact neutron–proton mass difference $\Delta m_{np} = m_n - m_p = 1.29333\ \mathrm{MeV}$ (and average mass $M_N = 938.91875\ \mathrm{MeV}$ in the nonrelativistic kinetic/Skyrme EDF), $m_e = 0.51099895\ \mathrm{MeV}$, $m_u = 1.6605390666\times 10^{-24}\ \mathrm{g}$ ($\rho\ [\mathrm{g\ cm^{-3}}] = 1.660539\times 10^{15}\,\rho_b\ [\mathrm{fm}^{-3}]$), $G_F(\hbar c)^3 = 8.9619\times 10^{-5}\ \mathrm{MeV\ fm}^3$ (0.14% below `8.975e-5` in `2305.09499`/`2605.04814`/`2611.29499`), $\cos\theta_c = 0.974$, $g_V = 1$, $g_A = 1.23$, $g_M = 3.706$, $\tilde g_M = 4.706$, $C_{V,n}=-1$, $C_{A,n}=-1.23$, $C_{V,p}=0.08$, $C_{A,p}=1.23$, $C_{M,n}=-1.926$, $C_{M,p}=2.038$. (Using PDG $g_A=1.2754$ scales pure axial rates by $+7.5\%$; matching `2207.05927` and `2611.29499` ensures apples-to-apples comparison.)

The neutron–proton mass difference $\Delta m_{np} = 1.29333\ \mathrm{MeV}$ is included consistently in both the RPA and dilute charged-current branches:
- **Outgoing charged-lepton energies and threshold:** for $\nu_e + n \to p + e^-$, $E_{e^-} = E_\nu + \Delta m_{np} - \omega_{\rm nuc} \ge m_e$; for $\bar\nu_e + p \to n + e^+$, $E_{e^+} = E_{\bar\nu} - \Delta m_{np} - \omega_{\rm nuc} \ge m_e$ (recovering the exact free-nucleon inverse-$\beta$-decay threshold $E_{\bar\nu} > \Delta m_{np} + m_e = 1.80433\ \mathrm{MeV}$ as $\omega_{\rm nuc} \to 0$), where $\omega_{\rm nuc} = \epsilon_{\rm dst} - \epsilon_{\rm src}$ is the nonrelativistic nuclear excitation energy excluding rest masses. This shifts total potential differences $\Delta U_{\rm tot} = U_n - U_p + \Delta m_{np}$ into exact agreement with `2605.04814` (e.g., `67.56` vs `67.554 MeV` on `Sky3s` and `13.43` vs `13.428 MeV` on `SLy4` at Condition b).
- **Pauli blocking and equilibrium neutrino chemical potential:** final-state lepton blocking $1 - f_l(E_l)$ is evaluated at the shifted lepton energy $E_l$, and stimulated absorption uses $\mu_{\nu_e}^{\rm eq} = \mu_e + \mu_p - \mu_n - \Delta m_{np}$ ($\mu_{\bar\nu_e}^{\rm eq} = -\mu_{\nu_e}^{\rm eq}$), preserving exact detailed balance $j(E_\nu)/\kappa_{\rm abs}(E_\nu) = \exp[-(E_\nu - \mu_\nu^{\rm eq})/T]$ to machine precision (`9.77e-13` in [verify_identities.py](file://verify_identities.py)).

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

### 3.4 Weak Magnetism, Nucleon Recoil, and 1D Spherical Boltzmann Transport
At dense-matter radii ($\rho \ge 10^{11}\ \mathrm{g\ cm^{-3}}$), the finite-$T$ Skyrme RPA integral (`2611.29499`, Eq. 7) incorporates both nonrelativistic nucleon kinetic recoil ($\omega_{\rm nuc} = q^2/(2m^*) + \mathbf{k}\cdot\mathbf{q}/m^*$ inside the Lindhard response, yielding a free-nucleon slope of $-3.093\,E_\nu/M_N$ for $g_A=1.23$ as $T\to 0$) and the RPA-coupled weak-magnetism current ($g_M = 3.706, \tilde g_M = 4.706$, giving opposite-sign vector–axial interference $\pm 4.180\,E_\nu/M_N$ at $\Delta m_{np}=0$, so recoil + WM yields $+1.09\,E_\nu/M_N$ for $\nu_e$ and $-7.27\,E_{\bar\nu}/M_N$ for $\bar\nu_e$, matching the exact tree-level relativistic Dirac cross section $+1.08\,E_\nu/M_N$ and $-7.24\,E_{\bar\nu}/M_N$ for $g_A=1.23$, or Horowitz 2002's $+1.01$ and $-7.22$ for $g_A=1.26$).

In contrast, in the dilute free-nucleon outer layers and post-shock gain region ($\rho < 10^{11}\ \mathrm{g\ cm^{-3}}$), the analytic elastic CC baseline omits nucleon recoil unless included explicitly, so the pure weak-magnetism interference term alone ($\pm\frac{2 g_A \tilde g_M}{g_V^2 + 3 g_A^2}\frac{E_\nu + p_l^2/E_l}{M_N} + O(q^2/M_N^2)$) misses the $O(E_\nu/M_N)$ recoil suppression ($\approx -3.09\,E_\nu/M_N$) that acts at the same order for free nucleons. To separate and quantify both effects cleanly without mislabeling the pure-WM term as complete weak magnetism + recoil, [transport_1d.py](file://transport_1d.py) evaluates five explicit `Sky3s_RPA` variants:
1. **`Sky3s_RPA_noWM`:** RPA without WM for $\rho \ge 10^{11}\ \mathrm{g\ cm^{-3}}$; static dilute CC (no WM, no recoil) for $\rho < 10^{11}\ \mathrm{g\ cm^{-3}}$.
2. **`Sky3s_RPA_WM` (WM term alone):** RPA-coupled WM for $\rho \ge 10^{11}\ \mathrm{g\ cm^{-3}}$; dilute pure-WM term alone (omitting dilute nucleon recoil) for $\rho < 10^{11}\ \mathrm{g\ cm^{-3}}$.
3. **`Sky3s_RPA_Horowitz` (Horowitz 2002 recoil + WM):** global multiplicative Horowitz (2002) linear factors ($1 + 1.01 E_\nu/M_N$ for $\nu_e$, $\max(1 - 7.22 E_{\bar\nu}/M_N, 0.2)$ for $\bar\nu_e$) applied to `Sky3s_RPA_noWM`.
4. **`Sky3s_RPA_WM_Recoil` (consistent hybrid recoil + WM):** RPA-coupled WM (which already includes nonrelativistic kinematic recoil) for $\rho \ge 10^{11}\ \mathrm{g\ cm^{-3}}$, matched smoothly to Horowitz (2002) recoil + WM for the free nucleons at $\rho < 10^{11}\ \mathrm{g\ cm^{-3}}$ (eliminating double counting of recoil in the dense RPA layer).
5. **`Sky3s_RPA_WM_RelRecoil` & `Sky3s_RPA_noWM_Recoil`:** exact tree-level relativistic Dirac cross-section recoil + WM (with $\Delta m_{np} = 1.29333\ \mathrm{MeV}, m_e, g_A = 1.23, g_M = 3.706$) and pure kinematic recoil ($1 - 3.093 E_\nu/M_N$, no WM) at $\rho < 10^{11}\ \mathrm{g\ cm^{-3}}$, isolating nonlinear $O(E^2/M_N^2)$ and pure-recoil vs pure-WM heating contributions.
6. **`Sky3s_RPA_WM_fullR` & `Sky3s_RPA_noWM_fullR` (all-radius finite-$T$ RPA, zero $10^{11}\ \mathrm{g\ cm^{-3}}$ cutoff):** evaluates the full finite-$T$ Lindhard+RPA response (including nonrelativistic nucleon kinetic recoil, thermal nucleon motion, Pauli blocking, $\Delta m_{np}$, and RPA-coupled WM) directly at all 144 shells from the PNS core through the neutrinospheres and entire post-shock gain region, directly validating the $10^{11}\ \mathrm{g\ cm^{-3}}$ transition threshold and quantifying finite-$T$ thermal broadening against $T=0$ free-nucleon recoil formulas.

[transport_1d.py](file://transport_1d.py) solves the stationary spherical isoenergetic Boltzmann equation along tangent rays (`n_core_rays = 12` core impact parameters plus tangent rays at every radial shell) for $\nu_e, \bar\nu_e, \nu_x$ (using Bruenn stimulated absorption $\kappa_a^* = \kappa_a/(1 - f_{\rm eq})$ with $\mu_{\nu_e}^{\rm eq} = \mu_e + \mu_p - \mu_n - \Delta m_{np}$, uniform-matter Skyrme opacities evaluated directly at every radial shell and every energy node for $\rho \ge 10^{11}\ \mathrm{g\ cm^{-3}}$ with no radial or energy interpolation, analytic dilute-nucleon rates with $\Delta m_{np}$ below $10^{11}\ \mathrm{g\ cm^{-3}}$, and a fixed pair/bremsstrahlung thermalization baseline $\kappa_{a,\nu_x} = 8\times 10^{-9}(\rho/10^{12})^2 (T/5)^3 (15/E)\ \mathrm{cm}^{-1}$). Along each ray segment we use Numba-compiled **piecewise-parabolic short characteristics** (Olson & Kunasz 1987, JQSRT 38, 325) with logarithmic-mean optical depth $\Delta\tau = \frac{\kappa_2 - \kappa_1}{\ln(\kappa_2/\kappa_1)}\Delta s$ and exact piecewise-linear angular moment weights (`wJ, wH, wK`, enforcing $K/J = 1/3$ identically in the isotropic limit), coupled to a Krylov **GMRES** linear solver (`rtol = 1e-11`, exact dense fallback). This upgrade eliminates two numerical pathologies of piecewise-linear short characteristics with fixed-iteration diagonal ALI in high-albedo ($\kappa_s \gg \kappa_a$) $\nu_x$ layers: (i) the $O(\Delta\tau)$ asymptotic diffusion error where linear $S(\tau)$ omits the $\frac{1}{3}\partial_\tau^2 S$ diffusion term, and (ii) $O(N_r^2)$ diagonal-ALI stagnation as $N_r$ increases. The flux prefactor uses $4\pi/(hc)^3$ with $h=2\pi\hbar$ (verified to match Stefan–Boltzmann $(7/8)\sigma_{\rm SB} T^4/2$ per Weyl neutrino). Net volumetric heating is
$$Q_{\rm vol}(r) = c\,\frac{4\pi}{(hc)^3} \sum_{\nu_e,\bar\nu_e} \int E^3\,\kappa_a^*(r,E)\,[J(r,E) - f_{\rm eq}(r,E)]\,dE.$$

**Gain-region definition:** Following standard core-collapse supernova practice (Bethe & Wilson 1985; Janka 2001), we define the **self-consistent gain radius $R_g$** as the outermost zero-crossing below the shock $R_s$ where $Q_{\rm vol}(r)$ switches from net cooling ($Q_{\rm vol} \le 0$) to sustained net heating ($Q_{\rm vol} > 0$) extending continuously to $R_s$ (located by linear interpolation between the bracketing shells, with $\dot{Q}_{\rm gain} = 0$ if $Q_{\rm vol}(R_s) \le 0$, as on the pure-cooling compact Profile C). Our primary heating metric is the exact integral over this contiguous post-shock gain layer:
$$\dot{Q}_{\rm gain} = \int_{R_g}^{R_s} 4\pi r^2 Q_{\rm vol}(r)\,dr, \qquad \eta_{\rm heat} = \frac{\dot{Q}_{\rm gain}}{L_{\nu_e} + L_{\bar\nu_e}}.$$
To separate local heating-rate changes from gain-radius displacement without cooling-layer contamination, we also report `Q_refR` integrated over the fixed reference volume $[R_{g,{\rm ref}}, R_s]$ anchored at the baseline `Sky3s_RPA_WM` gain radius ($82.40\ \mathrm{km}$ on A, $51.49\ \mathrm{km}$ on B), as well as `Q_nom` integrated over the nominal analytic window $[R_g^{\rm nom}, R_s]$ (`[75, 150]` km on A, `[60, 130]` km on B, `[24, 28]` km on C) for explicit transparency.

Analytic profile parameters (`build_profile`, `r_min = 12 km` for A/B, `10 km` for C, evaluated at $N_r = 144$ with $\Delta m_{np} = 1.29333\ \mathrm{MeV}$):
- **Profile A** (`t_pb ~ 200 ms`, $R_s=150\ \mathrm{km}$, $R_g^{\rm nom}=75\ \mathrm{km}$, actual $R_g=82.40\ \mathrm{km}$ for `Sky3s_RPA_WM` / $82.81\ \mathrm{km}$ for `Sky3s_RPA_WM_Recoil`): $\rho_c=2.52\times 10^{14}\ \mathrm{g\ cm^{-3}}$, $T_{\max}=23.2\ \mathrm{MeV}$, $Y_{e,\min}=0.124$.
- **Profile B** (`t_pb ~ 400 ms`, $R_s=130\ \mathrm{km}$, $R_g^{\rm nom}=60\ \mathrm{km}$, actual $R_g=51.49\ \mathrm{km}$ for `Sky3s_RPA_WM` / $51.83\ \mathrm{km}$ for `Sky3s_RPA_WM_Recoil`): $\rho_c=3.57\times 10^{14}\ \mathrm{g\ cm^{-3}}$, $T_{\max}=28.9\ \mathrm{MeV}$, $Y_{e,\min}=0.116$.
- **Profile C** (compact late-time PNS cooling surface, $R_s=28\ \mathrm{km}$, $R_g^{\rm nom}=24\ \mathrm{km}$, pure cooling): $\rho_c=4.13\times 10^{14}\ \mathrm{g\ cm^{-3}}$, $T_{\max}=37.1\ \mathrm{MeV}$, $Y_{e,\min}=0.068$.

---

## 4. Verification, Sum Rules, and Convergence

### 4.1 Standalone 9-Check Verification Suite (`verify_identities.py`)
Running `python3 -u verify_identities.py` (~12 s, 1 core) passes all 9 checks:
1. **EOS thermodynamic consistency (`Sky3s`):** $|\Delta P|/P = 1.55\times 10^{-10}$.
2. **Analytic Lindhard $\operatorname{Im}\Pi_0$:** `relerr = 3.82e-16`.
3. **Detailed balance (`SLy5`+SO+$\nabla s$+tensor $C^F$ & full CC with $m_n - m_p$):** NC max `relerr = 1.05e-16`, full CC integrand detailed balance with $\Delta m_{np} = 1.29333\ \mathrm{MeV}$ (`Sky3s`, $\rho=0.16, T=15, Y_p=0.15$) max `relerr = 9.77e-13` (`benchmarks.json`: NC `9.6e-18..8.6e-17`, CC `8.5e-21..8.2e-20`).
4. **SNM isospin invariance ($S_{\rm CC} = S_{nn,nn} - S_{nn,pp}$, `SLy5`+SO+$\nabla s$+tensor):** max `relerr = 4.41e-16`.
5. **Brute-force 3D $(k,\theta,\phi)\times 4$-Pauli Bethe–Salpeter vs separable matrix blocks (all couplings $v_1\text{–}v_8 + v_{\nabla s} + c^F=32$ active):** `S0_SO (4x4): 8.19e-17`, `S1_M0 (6x6): 2.37e-16`, `S1_M1 (8x8): 7.34e-17`.
6. **Energy-weighted $f$-sum rules (`Sky3s`, SNM $\rho=0.16$, $q=0.35\ \mathrm{fm}^{-1}$):** `HF = 2.99e-14`, `RPA_IS = 1.66e-05`, `RPA_IV = 1.28e-04` (see table below for all 4 forces).
7. **Numba-JIT vs pure-NumPy opacity:** NC `relerr = 2.35e-16`, CC with $m_n - m_p$ `relerr = 4.05e-05` (fixed-GL `n_w=48` vs adaptive peak-seeded `quad`).
8. **Finite-$T$ Landau $p_{\rm eff}^2$ vs $(\partial\tau/\partial\rho)_T$:** `relerr = 2.28e-13`.
9. **1D Boltzmann solver checks (parabolic short characteristics + exact moment weights + GMRES):** `flux_cons = 5.01e-03`, optically thick `diff_err = 6.37e-03`, Eddington factor `K/J(i=10) = 0.33334` (exact $1/3$).

Static compressibility ($m_{-1}$) and $f$-sum ($m_1$) rules (`benchmarks.json`, SNM $\rho=0.16\ \mathrm{fm}^{-3}$, $q=0.35\ \mathrm{fm}^{-1}$):

| Force | $S_V(0)$ thermo vs RPA ($q\to 0$) | $m_1^{\rm HF}$ relerr | $m_1^{\rm IS}$ relerr | $m_1^{\rm IV}$ relerr | $\kappa_{\rm IV}$ |
|---|---:|---:|---:|---:|---:|
| `Sky3s` | `0.82848` vs `0.82845` (`3.22e-5`) | `2.99e-14` | `1.66e-5` | `1.28e-4` | `0.3471` |
| `Sky4s` | `0.66854` vs `0.66852` (`2.60e-5`) | `3.02e-14` | `1.49e-5` | `1.29e-4` | `0.3471` |
| `SLy4` | `0.79608` vs `0.79603` (`5.97e-5`) | `2.28e-15` | `2.66e-5` | `3.83e-5` | `0.2506` |
| `BSk20` | `0.82138` vs `0.82136` (`2.24e-5`) | `2.56e-14` | `3.28e-6` | `1.26e-4` | `0.5380` |

### 4.2 Quadrature Convergence (Opacities & 1D Transport)
**Opacity quadrature (`Sky3s`, Condition b: $\rho=0.256, T=27.6, Y_p=0.069, E_\nu=30\ \mathrm{MeV}$, with $\Delta m_{np} = 1.29333\ \mathrm{MeV}$), relative error vs `(96, 96, 20)`:**

| Grid `(n_gl, n_w, n_mu)` | `nc_tot` [cm$^{-1}$] (relerr) | `nc_tr` [cm$^{-1}$] (relerr) | `cc_nu` [cm$^{-1}$] (relerr) | `cc_nubar` [cm$^{-1}$] (relerr) |
|---|---:|---:|---:|---:|
| `(16, 16, 8)` | `2.198016e-3` (`2.09e-2`) | `2.527906e-3` (`6.81e-3`) | `9.364747e-3` (`2.45e-4`) | `7.780595e-5` (`8.83e-5`) |
| `(24, 24, 10)` | `2.224513e-3` (`9.09e-3`) | `2.537549e-3` (`3.02e-3`) | `9.361284e-3` (`6.14e-4`) | `7.780476e-5` (`7.30e-5`) |
| `(32, 32, 12)` | `2.237717e-3` (`3.21e-3`) | `2.543523e-3` (`6.74e-4`) | `9.363516e-3` (`3.76e-4`) | `7.780244e-5` (`4.31e-5`) |
| `(40, 40, 12)` | `2.244596e-3` (`1.41e-4`) | `2.545049e-3` (`7.48e-5`) | `9.363510e-3` (`3.77e-4`) | `7.780129e-5` (`2.84e-5`) |
| `(64, 64, 16)` | `2.244782e-3` (`5.81e-5`) | `2.545239e-3` (`4.23e-8`) | `9.369224e-3` (`2.33e-4`) | `7.780002e-5` (`1.20e-5`) |
| `(96, 96, 20)` | `2.244913e-3` (`0`) | `2.545239e-3` (`0`) | `9.367038e-3` (`0`) | `7.779908e-5` (`0`) |

*Honest numerical note:* Peak-seeded adaptive `quad` reduces the initial fixed-GL `cc_nubar` error from `27.7%` to `2.84e-5` at `(40,40,12)` and `1.20e-5` at `(64,64,16)`, while `cc_nu` converges to `3.77e-4` at `(40,40,12)` and `2.33e-4` at `(64,64,16)` (small $\sim 2\text{–}4\times 10^{-4}$ fluctuations reflect narrow collective zero-sound ridges intersecting specific angular nodes inside adaptive `quad`). Independent verification beyond `(96,96,20)` gives `(96,96,24) = 9.367686e-3` and `(128,128,24) = 9.367685e-3` (`rel = 6.9e-5` vs `(96,96,20)`, `8.9e-8` between `(96,96,24)` and `(128,128,24)`).

Independent `M_1`/`M_3` asymptotic checks (vs `1207.4006`) with isolated couplings confirm `C^F = ±20` (`m1_L/base-1)/(m*rho*C^F) = -2.0000`, `m1_T/base = +1.000000`, `M_3` slopes `L = -2.00229` (exact `-2`), `T = +0.66698` (exact `+2/3`); `C^{sT} = ±20` (`m1 = -2.0000`, `M_3` slope `-0.66830`, exact `-2/3`); `C^{\nabla s} = 40` (`dm3_L/dm3_{Cs=100} = +0.04900`, exact `40*0.35^2/100`).

**1D transport radial grid convergence (`N_E = 14`, zero radial/energy interpolation, parabolic short characteristics + exact angular moment weights + GMRES, `data/transport_1d.json`):**

*Full interacting `Sky3s_RPA_WM` (with $\Delta Q_{\rm gain}$ vs `Sky3s_RPA_noWM` over self-consistent $[R_g, R_s]$ shown as `WM-only / hybrid recoil+WM (global Hor.)`):*

| Profile / `N_r` | `L_nue` [B/s] ($\Delta$) | `L_an` [B/s] ($\Delta$) | `L_x` [B/s] ($\Delta$) | `<E_x>` [MeV] | `Q_gain` [B/s] ($\Delta$) | $\Delta Q_{\rm gain}$ (WM-only / hybrid (Hor.)) | `R_g` [km] |
|---|---:|---:|---:|---:|---:|---:|---:|
| **A** `36` | `39.399` (—) | `32.486` (—) | `45.999` (—) | `17.211` | `5.223` (—) | `-6.90%` / `-11.28%` (`-11.67%`) | `82.09` |
| **A** `72` | `39.467` (`+0.173%`) | `32.409` (`-0.237%`) | `46.262` (`+0.571%`) | `17.665` | `5.182` (`-0.776%`) | `-6.62%` / `-11.05%` (`-11.38%`) | `82.35` |
| **A** `144` *(prod)* | `39.504` (`+0.094%`) | `32.455` (`+0.142%`) | `46.336` (`+0.161%`) | `17.745` | `5.179` (`-0.059%`) | `-6.55%` / `-11.05%` (`-11.31%`) | `82.40` |
| **A** `288` | `39.525` (`+0.053%`) | `32.489` (`+0.107%`) | `46.373` (`+0.079%`) | `17.756` | `5.185` (`+0.105%`) | `-6.55%` / `-11.01%` (`-11.30%`) | `82.39` |
| **B** `36` | `41.804` (—) | `107.613` (—) | `49.198` (—) | `17.958` | `40.868` (—) | `-7.53%` / `-14.59%` (`-15.63%`) | `51.31` |
| **B** `72` | `41.887` (`+0.199%`) | `106.991` (`-0.577%`) | `49.629` (`+0.877%`) | `18.389` | `40.339` (`-1.294%`) | `-7.65%` / `-14.36%` (`-15.75%`) | `51.53` |
| **B** `144` *(prod)* | `41.930` (`+0.104%`) | `107.040` (`+0.045%`) | `49.647` (`+0.036%`) | `18.452` | `40.200` (`-0.344%`) | `-7.67%` / `-14.57%` (`-15.80%`) | `51.49` |
| **B** `288` | `41.950` (`+0.047%`) | `107.113` (`+0.069%`) | `49.668` (`+0.042%`) | `18.459` | `40.195` (`-0.013%`) | `-7.67%` / `-14.56%` (`-15.79%`) | `51.48` |
| **C** `36` | `24.707` (—) | `127.930` (—) | `36.000` (—) | `18.591` | `0.000` (—) | — | `28.00` |
| **C** `72` | `25.045` (`+1.367%`) | `131.486` (`+2.779%`) | `36.305` (`+0.848%`) | `18.718` | `0.000` (—) | — | `28.00` |
| **C** `144` *(prod)* | `25.232` (`+0.748%`) | `132.564` (`+0.820%`) | `36.430` (`+0.343%`) | `18.755` | `0.000` (—) | — | `28.00` |
| **C** `288` | `25.320` (`+0.348%`) | `132.923` (`+0.270%`) | `36.475` (`+0.124%`) | `18.766` | `0.000` (—) | — | `28.00` |

*Dilute/Ideal baseline `Ideal_WM` (with $\Delta Q_{\rm gain}$ vs `Ideal_noWM` shown as `WM-only / Horowitz`):*

| Profile / `N_r` | `L_nue` [B/s] ($\Delta$) | `L_an` [B/s] ($\Delta$) | `L_x` [B/s] ($\Delta$) | `<E_x>` [MeV] | `Q_gain` [B/s] ($\Delta$) | $\Delta Q_{\rm gain}$ (WM-only / Hor.) | `R_g` [km] |
|---|---:|---:|---:|---:|---:|---:|---:|
| **A** `36` | `39.715` (—) | `31.953` (—) | `41.162` (—) | `16.564` | `5.175` (—) | `-6.90%` / `-11.75%` | `82.31` |
| **A** `72` | `39.782` (`+0.169%`) | `31.862` (`-0.285%`) | `41.467` (`+0.742%`) | `17.025` | `5.129` (`-0.885%`) | `-6.63%` / `-11.47%` | `82.59` |
| **A** `144` *(prod)* | `39.823` (`+0.102%`) | `31.904` (`+0.132%`) | `41.556` (`+0.214%`) | `17.110` | `5.130` (`+0.008%`) | `-6.57%` / `-11.42%` | `82.62` |
| **A** `288` | `39.842` (`+0.049%`) | `31.932` (`+0.087%`) | `41.586` (`+0.073%`) | `17.120` | `5.133` (`+0.061%`) | `-6.56%` / `-11.40%` | `82.61` |
| **B** `36` | `42.138` (—) | `106.758` (—) | `44.758` (—) | `17.348` | `40.640` (—) | `-7.60%` / `-15.75%` | `51.33` |
| **B** `72` | `42.227` (`+0.210%`) | `106.044` (`-0.668%`) | `45.121` (`+0.812%`) | `17.791` | `39.955` (`-1.686%`) | `-7.73%` / `-15.90%` | `51.61` |
| **B** `144` *(prod)* | `42.271` (`+0.104%`) | `106.105` (`+0.057%`) | `45.151` (`+0.067%`) | `17.860` | `39.863` (`-0.230%`) | `-7.76%` / `-15.94%` | `51.55` |
| **B** `288` | `42.290` (`+0.047%`) | `106.177` (`+0.068%`) | `45.172` (`+0.046%`) | `17.867` | `39.856` (`-0.018%`) | `-7.75%` / `-15.94%` | `51.54` |
| **C** `36` | `25.568` (—) | `123.879` (—) | `31.636` (—) | `17.859` | `0.000` (—) | — | `28.00` |
| **C** `72` | `25.922` (`+1.384%`) | `127.960` (`+3.294%`) | `31.916` (`+0.883%`) | `17.988` | `0.000` (—) | — | `28.00` |
| **C** `144` *(prod)* | `26.123` (`+0.776%`) | `129.205` (`+0.973%`) | `32.035` (`+0.374%`) | `18.028` | `0.000` (—) | — | `28.00` |
| **C** `288` | `26.220` (`+0.373%`) | `129.611` (`+0.314%`) | `32.079` (`+0.138%`) | `18.041` | `0.000` (—) | — | `28.00` |

*Additional transport convergence checks (`data/transport_1d.json`):*
- **Energy grid (`N_r = 144`, `Ideal_WM`, `N_E = 14` vs `24`):** shifts are `+0.001%` (`L_nue`), `-0.001%` (`L_an`), `0.000%` (`L_x`), `+0.011%` (`Q_gain`) on A; `-0.001%`, `0.000%`, `0.000%`, `+0.002%` on B; and `+0.004%`, `0.000%`, `0.000%` on C.
- **Core rays (`n_core_rays = 12` vs `24`, `N_r = 144`):** all luminosities agree to `< 1e-5` relative difference on A and C.
- **Opacity quadrature (`(n_mu, n_w, n_gl) = (6, 20, 20)` vs `(8, 24, 24)` at `N_r = 144`, `Sky3s_RPA_WM`):** shifts are `+0.0005%` (`L_nue`), `-0.0095%` (`L_an`), `+0.0056%` (`L_x`), `+0.0005%` (`Q_gain`) on A, and `-0.0008%` (`L_nue`), `+0.0048%` (`L_an`), `+0.0060%` (`L_x`) on C.
- **Direct differential EOS convergence (`SLy4` vs `Sky3s` on Profile C at `N_r = 288`, `sly4_c_288_check`):** `SLy4` itself shifts by `+0.371%` (`L_nue`), `+0.264%` (`L_an`), `+0.124%` (`L_x`) from `144` to `288`, so the discretization residuals cancel in the ratio: `SLy4 / Sky3s - 1` moves from `(-9.42%, +6.10%, -2.36%)` at `N_r = 144` to **`(-9.40%, +6.10%, -2.36%)`** at `N_r = 288` ($\le 0.02$ percentage points).
- **Residual discretization error at production `(144, 14)` vs `(288, 14)`:** $\le 0.11\%$ on all luminosities and $\le 0.11\%$ on `Q_gain` for Profiles A and B (with $\le 0.04$ percentage-point drift on all WM-only, hybrid recoil+WM, and Horowitz heating shifts), and $\le 0.37\%$ (`L_nue`), $\le 0.31\%$ (`L_an`), $\le 0.14\%$ (`L_x`) on Profile C — 15–30$\times$ smaller than all quoted physical EOS and many-body shifts (and $\le 0.02$ percentage points on the differential `SLy4` vs `Sky3s` shifts).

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

Representative $E_\nu = 20\ \mathrm{MeV}$ CC absorption opacities [cm$^{-1}$] at Condition (a) (`0.08, 27.6 MeV, Y_p=0.069, Y_e=0.054, \mu_e=74.88 MeV`) and Condition (b) (`0.256, 27.6 MeV, Y_p=0.069, Y_e=0.048, \mu_e=123.19 MeV`), with $\Delta m_{np} = 1.29333\ \mathrm{MeV}$ included (`\Delta U_{\rm tot} = U_n - U_p + \Delta m_{np}`):

| Cond / Force | $\Delta U_{\rm tot}$ [MeV] | $\kappa_{\nu_e}$ (noWM) | $\kappa_{\nu_e}$ (WM) | WM ratio | Hor. (`2002`) | L/R (WM) | HF/R (WM) | $\kappa_{\bar\nu_e}$ (noWM) | $\kappa_{\bar\nu_e}$ (WM) | $\bar\nu_e$ WM |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| (a) `Sky3s` | `43.36` | `2.042e-3` | `2.548e-3` | `1.247` | `2.086e-3` | `0.996` | `5.44` | `9.333e-5` | `8.556e-5` | `0.917` |
| (a) `Sky4s` | `47.26` | `2.644e-3` | `3.325e-3` | `1.258` | `2.700e-3` | `0.992` | `5.06` | `6.281e-5` | `5.838e-5` | `0.930` |
| (a) `Sky3` | `43.36` | `2.089e-3` | `2.614e-3` | `1.251` | `2.134e-3` | `0.958` | `5.31` | `9.410e-5` | `8.624e-5` | `0.916` |
| (a) `SLy4` | `44.25` | `3.560e-3` | `4.881e-3` | `1.371` | `3.637e-3` | `0.967` | `5.07` | **`5.936e-14`** | **`1.144e-14`** | **`0.193`** |
| (a) `BSk20` | `44.23` | `1.192e-3` | `1.435e-3` | `1.203` | `1.218e-3` | `0.990` | `6.30` | `1.610e-4` | `1.411e-4` | `0.876` |
| (b) `Sky3s` | `67.56` | `3.575e-3` | `4.873e-3` | `1.363` | `3.652e-3` | `0.961` | `11.35` | `1.063e-4` | `7.960e-5` | `0.749` |
| (b) `Sky4s` | `67.07` | `3.487e-3` | `4.741e-3` | `1.360` | `3.562e-3` | `0.960` | `11.39` | `1.059e-4` | `7.923e-5` | `0.748` |
| (b) `Sky3` | `67.56` | `7.702e-3` | `1.101e-2` | `1.430` | `7.867e-3` | `0.878` | `5.02` | `9.761e-5` | `8.560e-5` | `0.877` |
| (b) `SLy4` | `13.43` | `9.876e-3` | `1.449e-2` | `1.467` | `1.009e-2` | `0.874` | `3.29` | `1.253e-8` | `1.161e-8` | `0.927` |
| (b) `BSk20` | `61.92` | `1.034e-3` | `1.312e-3` | `1.268` | `1.057e-3` | `1.124` | `8.18` | `1.163e-4` | `9.237e-5` | `0.794` |

Three notable physical results emerge directly from this table:
1. **Exact `SLy4` inverted-$m^*$ kinematic floor:** For $\bar\nu_e + p \to n + e^+$, energy conservation $\omega_{\rm tot} = E_{\bar\nu} - E_{e^+} = \frac{k_n^2}{2m_n^*} - \frac{(\mathbf{k}_n-\mathbf{q})^2}{2m_p^*} + \Delta U_{\rm tot}$ (where $\Delta U_{\rm tot} = U_n - U_p + \Delta m_{np}$) with $m_n^* < m_p^*$ has a strict minimum over $\mathbf{k}_n$ at fixed $q$:
   $$\omega_{{\rm tot},\min}(q) = \Delta U_{\rm tot} - \frac{\hbar^2 q^2}{2 M_N (m_p^*/M_N - m_n^*/M_N)}.$$
   For `SLy4` at Condition (a) ($\Delta U_{\rm tot} = 44.25\ \mathrm{MeV}, m_p^*-m_n^* = 0.1106 M_N$), $\omega_{{\rm tot},\min} = 42.37, 36.75, 27.38, 14.25, -2.62\ \mathrm{MeV}$ at $q=0.1,0.2,0.3,0.4,0.5\ \mathrm{fm}^{-1}$. At $E_{\bar\nu}=20\ \mathrm{MeV}$, the maximum transfer is $\omega_{{\rm tot},\max} = E_{\bar\nu}-m_e = 19.49\ \mathrm{MeV}$ (equivalently $\omega_{{\rm nuc},\max} = E_{\bar\nu} - \Delta m_{np} - m_e = 18.20\ \mathrm{MeV}$), shutting off small-$q$ strength and collapsing $\kappa_{\bar\nu_e}$ to $5.936\times 10^{-14}\ \mathrm{cm}^{-1}$ (`WM = 1.144e-14`, ratio `0.193`). It reopens only at $E_{\bar\nu} = 40\ \mathrm{MeV}$ ($7.265\times 10^{-9}$) and $60\ \mathrm{MeV}$ ($9.347\times 10^{-5}$).
2. **2.26$\times$ pure-$G_0'$ effect & 11.0$\times$ force span:** At Condition (b), `Sky3` and `Sky3s` share identical EOS, $m^*$, and $\Delta U_{\rm tot} = 67.56\ \mathrm{MeV}$, yet `Sky3` gives `1.101e-2` vs `Sky3s` `4.873e-3` (`2.26x`) purely from the residual spin coupling ($G_0'$). Across the 5 forces, $\kappa_{\nu_e}$ spans **`11.0x`** (`BSk20` `1.312e-3` to `SLy4` `1.449e-2`).
3. **Why RPA-coupled WM is 4–6$\times$ larger than naive $E_\nu$-only Horowitz (2002) in dense matter:** Because final-state Pauli blocking and $\Delta U_{\rm tot}$ push the outgoing charged lepton to high mean energy $\langle E_l \rangle \sim \mu_e \gg E_\nu$, the WM interference term scales as $\Delta\kappa/\kappa_0 \approx \pm \frac{2 g_A \tilde g_M}{g_V^2 + 3 g_A^2}\frac{E_\nu + \langle E_l\rangle}{M_N}$, yielding `1.247` (Cond a, $E=20$), `1.363` (Cond b, $E=20$), and `1.510` (Cond b, $E=40$) on top of RPA (which already includes nonrelativistic kinematic recoil inside $\Pi_0$) vs naive $E_\nu$-only pure-WM `1.089` ($E=20$) and Horowitz (2002) `1.022`. (Note also that restoring $\Delta m_{np} = 1.29333\ \mathrm{MeV}$ raises `Sky3s` $\kappa_{\nu_e}$ by `+10.5%` at Cond a and `+8.8%` at Cond b while lowering $\kappa_{\bar\nu_e}$ by `-11.2%` at Cond a.)

---

## 6. Five-Source Systematic Uncertainty Budget ($E_\nu = 20\ \mathrm{MeV}$)

Half-spreads are defined as $0.5\,(\max - \min)/\text{base}$ relative to `Sky3s` RPA+WM (`uncertainty_budget.json`, with $\Delta m_{np} = 1.29333\ \mathrm{MeV}$ included). The 8-force ensemble is `{Sky3, Sky4, Sky3s, Sky4s, BSk19, BSk20, BSk21, SLy4}`; the 5-force causal subset is `{Sky3s, Sky4s, BSk19, BSk20, BSk21}`.

| Regime $(\rho, T, Y_p, Y_e)$ | Channel | Base [cm$^{-1}$] | EOS (all/caus) | Spin $\pm 30\%$ | $\nabla s \pm 80$ | $C^F \pm 40$ | SO $[0,2\times]$ | RPA/HF | WM | R/L | `Sky3`/`3s` | `SLy4`/`3s` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `decoupling_outer` `(0.004, 6, 0.15, 0.15)` | `nc_tr` | `2.88e-5` | `3.2 / 3.0%` | `5.7%` | `0.0%` | `0.7%` | `0.00%` | `-16.1%` | `+6.6%` | `-0.1%` | `+0.2%` | `+3.1%` |
| | `cc_nue` | `2.14e-5` | `8.5 / 5.8%` | `11.9%` | `0.0%` | `1.5%` | `0.00%` | `-38.0%` | `+11.1%` | `+0.0%` | `-3.3%` | `+9.3%` |
| | `cc_nubar` | `9.22e-6` | `15.4 / 14.1%` | `4.6%` | `0.0%` | `0.5%` | `0.00%` | `-14.8%` | `-8.3%` | `-0.0%` | `-3.4%` | `-30.9%` |
| `decoupling_inner` `(0.02, 10, 0.15, 0.15)` | `nc_tr` | `1.44e-4` | `6.4 / 5.2%` | `6.8%` | `0.0%` | `2.0%` | `0.11%` | `-6.0%` | `+5.2%` | `-0.8%` | `-1.0%` | `-3.7%` |
| | `cc_nue` | `8.81e-5` | `16.9 / 8.5%` | `31.4%` | `0.3%` | `7.7%` | `0.04%` | `-69.9%` | `+15.6%` | `-1.0%` | `-9.6%` | `+23.5%` |
| | `cc_nubar` | `1.52e-5` | `40.0 / 17.6%` | `4.0%` | `0.7%` | `4.2%` | `3.80%` | `+71.6%` | `-8.2%` | `+0.1%` | `-2.0%` | `-79.9%` |
| `pns_mantle` `(0.08, 15, 0.10, 0.10)` | `nc_tr` | `4.09e-4` | `4.9 / 3.3%` | `8.4%` | `0.0%` | `6.6%` | `0.53%` | `-18.7%` | `+6.6%` | `+0.7%` | `-1.5%` | `-9.3%` |
| | `cc_nue` | `3.98e-4` | `61.6 / 28.2%` | `44.7%` | `0.8%` | `22.6%` | `1.02%` | `-85.8%` | `+29.4%` | `+0.2%` | `+4.2%` | `+99.2%` |
| | `cc_nubar` | `4.86e-6` | `80.8 / 50.8%` | `55.8%` | `3.5%` | `31.1%` | `5.38%` | `+720,063%` | `-7.7%` | `+0.0%` | `-0.1%` | `-100.0%` |
| `pns_hot_subsat` `(0.08, 27.6, 0.069, 0.054)` | `nc_tr` | `6.65e-4` | `3.7 / 3.7%` | `6.7%` | `0.0%` | `8.1%` | `0.15%` | `-17.4%` | `+9.5%` | `+2.7%` | `-4.3%` | `-2.6%` |
| | `cc_nue` | `2.55e-3` | `73.8 / 43.3%` | `47.1%` | `1.0%` | `38.1%` | `0.96%` | `-81.6%` | `+24.7%` | `+0.4%` | `+2.6%` | `+91.6%` |
| | `cc_nubar` | `8.56e-5` | `96.6 / 62.5%` | `59.7%` | `0.1%` | `50.4%` | `0.20%` | `+19,265%` | `-8.3%` | `-1.1%` | `+0.8%` | `-100.0%` |
| `pns_sat` `(0.16, 15, 0.20, 0.20)` | `nc_tr` | `4.69e-4` | `6.0 / 6.0%` | `10.5%` | `0.0%` | `11.2%` | `0.14%` | `-40.3%` | `+9.4%` | `+0.4%` | `+6.6%` | `+1.0%` |
| | `cc_nue` | `8.54e-4` | `188.0 / 36.8%` | `32.8%` | `1.2%` | `22.1%` | `1.51%` | `-85.1%` | `+34.8%` | `-0.6%` | `+38.0%` | `+344.5%` |
| | `cc_nubar` | `1.48e-5` | `77.0 / 37.5%` | `7.1%` | `2.9%` | `3.6%` | `6.39%` | `+192,009%` | `-18.4%` | `+3.1%` | `-6.8%` | `-100.0%` |
| `pns_core` `(0.256, 27.6, 0.069, 0.048)` | `nc_tr` | `1.63e-3` | `12.2 / 7.5%` | `1.6%` | `0.4%` | `11.2%` | `0.41%` | `-19.0%` | `+15.9%` | `+5.5%` | `-1.9%` | `-15.0%` |
| | `cc_nue` | `4.87e-3` | `141.1 / 97.6%` | `32.7%` | `3.3%` | **`62.8%`** | `9.15%` | `-91.2%` | `+36.3%` | `+4.0%` | `+126.0%` | `+197.4%` |
| | `cc_nubar` | `7.96e-5` | `70.9 / 21.1%` | `42.7%` | `7.3%` | `44.3%` | `0.31%` | `+16,626%` | `-25.1%` | `-6.2%` | `+7.5%` | `-100.0%` |

- **Tensor vs spin-gradient asymmetry:** At `pns_core`, $C^F = \pm 40\ \mathrm{MeV\ fm}^5$ shifts `cc_star_nue` *asymmetrically upward* for **both** signs (`C_F=-40`: `1.099e-2`, `C_F=+40`: `6.314e-3`, `opp`: `1.099e-2` vs base `4.873e-3`) because tensor coupling enters off-diagonally inside the $6\times 6$ / $8\times 8$ block determinants. Zero-range tensor coupling is therefore a leading unconstrained high-density uncertainty (`22–63%` in $\nu_e$ absorption and `7–11%` in NC transport opacity at $\rho \ge 0.08\ \mathrm{fm}^{-3}$) on par with EOS and $G_0'$, whereas $q^2$-suppressed $C^{\nabla s}$ and spin-orbit $W_0$ remain secondary ($\le 1.2\%$ on `cc_nue` and `nc_tr` below `0.256`, except `9.15%` for $W_0\in[0,2\times]$ on `cc_nue` at `pns_core`).
- **Collective $\bar\nu_e$ enhancement:** RPA pulls IAS/Gamow–Teller strength downward into the $\bar\nu_e$ kinematic window, enhancing $\kappa^*_{\bar\nu_e}$ by `167x` (`pns_core`) to `7,202x` (`pns_mantle`) over uncorrelated HF.
- **Energy scan & `Sky3`/`Sky3s` sign reversal:** At `decoupling_inner` (`0.02, 10, 0.15`), `Sky3/Sky3s - 1` for `cc_nue` is `-25.6%` ($E=5$), `-16.0%` ($10$), `-9.6%` ($20$), `-5.6%` ($40$), `-2.2%` ($60$), whereas at `pns_sat` (`0.16, 15, 0.20`) it reverses to `+39.4%` ($5$), `+39.1%` ($10$), `+38.0%` ($20$), `+33.2%` ($40$), `+33.6%` ($60$). Similarly `cc_nubar` swings from `+31.1%` (`0.02, E=10`; with `Sky3s` threshold-suppressed at `E=5`) to `-53.3%` (`0.16, E=10`; `-73.8%` at `E=5`).
- **8-force Pearson correlations (`E=20 MeV`):** At low density (`decoupling_outer`), $\Delta U$ dominates all three channels ($r = +0.955, +0.924, -0.983$). At $\rho \ge 0.08\ \mathrm{fm}^{-3}$, $m_n^*$ anticorrelates strongly with `cc_star_nue` ($r = -0.908, -0.967, -0.929, -0.811$ at `0.08/15, 0.08/27.6, 0.16, 0.256`) and correlates with `cc_star_nuebar` ($r = +0.950, +0.978, +0.929, +0.709$). For `nc_tr_nu`, $G_0^{\rm PNM}$ reaches **`r = -0.9942`** at `pns_sat` ($\rho=0.16$).

---

## 7. Fixed-Background 1D Spherical Boltzmann Transport Results

All production transport runs use $(N_r, N_E) = (144, 14)$ with direct opacity evaluation at every radial shell and every energy node (zero radial or energy interpolation) and include $\Delta m_{np} = m_n - m_p = 1.29333\ \mathrm{MeV}$ consistently in outgoing lepton energies, Pauli blocking, thresholds, and equilibrium neutrino chemical potentials across both the RPA ($\rho \ge 10^{11}\ \mathrm{g\ cm^{-3}}$) and dilute ($\rho < 10^{11}\ \mathrm{g\ cm^{-3}}$) branches. Luminosities and heating rates are in Bethe/s ($10^{51}\ \mathrm{erg\ s^{-1}}$), energies in MeV, and radii in km; `Q_gain` / `eta` integrate over each model's self-consistent contiguous post-shock gain region $[R_g, R_s]$, `Q_refR` integrates over the fixed reference heating window $[R_{g,{\rm ref}}, R_s]$ anchored at `Sky3s_RPA_WM`'s gain radius ($82.40\ \mathrm{km}$ on A, $51.49\ \mathrm{km}$ on B), and `Q_nom` integrates over the nominal analytic window $[R_g^{\rm nom}, R_s]$.

### Profile A (`t_pb ~ 200 ms`, $R_s=150\ \mathrm{km}$, $R_g^{\rm nom}=75\ \mathrm{km}$, $R_{g,{\rm ref}}=82.40\ \mathrm{km}$, $\rho_c=2.52\times 10^{14}$, $T_{\max}=23.2\ \mathrm{MeV}$)

| Model | `L_nue` | `<E_nue>` | `R_eff,e` | `L_an` | `<E_an>` | `R_eff,a` | `L_x` | `<E_x>` | `alpha_x` | `Q_gain` | `Q_refR` | `Q_nom` | `eta` | `R_g` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Sky3s_RPA_WM` *(WM term alone)* | `39.50` | `10.19` | `56.14` | `32.45` | `14.77` | `54.34` | `46.34` | `17.74` | `1.61` | `5.18` | `5.18` | `4.95` | `7.20%` | `82.40` |
| `Sky3s_RPA_noWM` | `40.40` | `10.29` | `55.45` | `31.55` | `14.53` | `55.09` | `46.47` | `17.77` | `1.60` | `5.54` | `5.49` | `5.51` | `7.70%` | `78.59` |
| `Sky3s_RPA_WM_Recoil` *(RPA+WM / dil. Hor.)* | `39.84` | `10.25` | `55.66` | `33.08` | `14.94` | `53.67` | `46.34` | `17.74` | `1.61` | `4.93` | `4.93` | `4.67` | `6.76%` | `82.81` |
| `Sky3s_RPA_Horowitz` *(global Hor.)* | `40.01` | `10.26` | `55.66` | `32.82` | `14.94` | `53.66` | `46.34` | `17.74` | `1.61` | `4.92` | `4.91` | `4.66` | `6.75%` | `82.86` |
| `Sky3s_RPA_WM_RelRecoil` *(exact rel. dil.)* | `39.84` | `10.25` | `55.68` | `32.88` | `14.89` | `53.81` | `46.34` | `17.74` | `1.61` | `4.99` | `4.99` | `4.76` | `6.87%` | `82.47` |
| `Sky3s_RPA_noWM_Recoil` *(recoil only)* | `40.78` | `10.35` | `55.00` | `32.05` | `14.66` | `54.54` | `46.47` | `17.77` | `1.60` | `5.34` | `5.30` | `5.30` | `7.33%` | `78.79` |
| `Sky3s_RPA_WM_fullR` *(all-radius RPA+WM)* | `39.82` | `10.24` | `55.83` | `33.24` | `14.91` | `53.89` | `46.42` | `17.76` | `1.61` | `5.09` | `5.09` | `4.87` | `6.97%` | `82.34` |
| `Sky3s_RPA_noWM_fullR` *(all-radius noWM)* | `40.74` | `10.34` | `55.14` | `32.36` | `14.67` | `54.69` | `46.56` | `17.79` | `1.60` | `5.48` | `5.43` | `5.45` | `7.50%` | `78.33` |
| `Sky3s_Landau_WM` | `39.50` | `10.19` | `56.14` | `32.45` | `14.77` | `54.34` | `46.32` | `17.74` | `1.61` | `5.18` | `5.18` | `4.95` | `7.20%` | `82.40` |
| `Sky3s_HF_WM` | `39.41` | `10.17` | `56.16` | `32.24` | `14.92` | `54.43` | `43.95` | `17.57` | `1.59` | `5.16` | `5.16` | `4.92` | `7.20%` | `82.49` |
| `Sky3s_SpinM30` | `39.48` | `10.18` | `56.15` | `32.40` | `14.81` | `54.38` | `45.49` | `17.68` | `1.60` | `5.17` | `5.17` | `4.94` | `7.20%` | `82.43` |
| `Sky3s_SpinP30` | `39.53` | `10.20` | `56.14` | `32.50` | `14.74` | `54.31` | `47.16` | `17.80` | `1.62` | `5.19` | `5.19` | `4.96` | `7.20%` | `82.37` |
| `Sky3s_TensorP40` | `39.51` | `10.19` | `56.14` | `32.46` | `14.77` | `54.34` | `46.45` | `17.75` | `1.61` | `5.18` | `5.18` | `4.95` | `7.20%` | `82.40` |
| `Sky3_RPA_WM` | `39.50` | `10.19` | `56.14` | `32.46` | `14.76` | `54.34` | `46.29` | `17.74` | `1.61` | `5.18` | `5.18` | `4.95` | `7.20%` | `82.40` |
| `Sky4s_RPA_WM` | `39.44` | `10.19` | `56.15` | `32.52` | `14.78` | `54.34` | `46.33` | `17.74` | `1.61` | `5.19` | `5.19` | `4.95` | `7.20%` | `82.38` |
| `BSk20_RPA_WM` | `38.89` | `10.20` | `56.26` | `33.15` | `14.81` | `54.27` | `45.72` | `17.69` | `1.61` | `5.23` | `5.23` | `5.01` | `7.26%` | `82.19` |
| `SLy4_RPA_WM` | `38.73` | `10.21` | `56.29` | `33.12` | `14.95` | `54.28` | `45.59` | `17.69` | `1.61` | `5.24` | `5.24` | `5.02` | `7.29%` | `82.16` |
| `Ideal_WM` *(WM term alone)* | `39.82` | `10.16` | `56.04` | `31.90` | `14.82` | `54.49` | `41.56` | `17.11` | `1.64` | `5.13` | `5.13` | `4.88` | `7.15%` | `82.62` |
| `Ideal_noWM` | `40.73` | `10.26` | `55.35` | `31.05` | `14.58` | `55.24` | `41.56` | `17.11` | `1.64` | `5.49` | `5.45` | `5.45` | `7.65%` | `78.90` |
| `Ideal_Horowitz` *(recoil + WM)* | `40.33` | `10.23` | `55.56` | `32.24` | `14.99` | `53.80` | `41.56` | `17.11` | `1.64` | `4.86` | `4.86` | `4.59` | `6.70%` | `83.08` |
| `Ideal_RelRecoil` *(exact rel.)* | `40.32` | `10.23` | `55.58` | `32.10` | `14.94` | `53.95` | `41.56` | `17.11` | `1.64` | `4.94` | `4.94` | `4.69` | `6.82%` | `82.71` |
| `Ideal_noWM_Recoil` *(recoil only)* | `41.29` | `10.33` | `54.90` | `31.31` | `14.71` | `54.69` | `41.56` | `17.11` | `1.64` | `5.28` | `5.24` | `5.23` | `7.27%` | `79.12` |

### Profile B (`t_pb ~ 400 ms`, $R_s=130\ \mathrm{km}$, $R_g^{\rm nom}=60\ \mathrm{km}$, $R_{g,{\rm ref}}=51.49\ \mathrm{km}$, $\rho_c=3.57\times 10^{14}$, $T_{\max}=28.9\ \mathrm{MeV}$)

| Model | `L_nue` | `<E_nue>` | `R_eff,e` | `L_an` | `<E_an>` | `R_eff,a` | `L_x` | `<E_x>` | `alpha_x` | `Q_gain` | `Q_refR` | `Q_nom` | `eta` | `R_g` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Sky3s_RPA_WM` *(WM term alone)* | `41.93` | `11.98` | `53.73` | `107.04` | `17.49` | `52.49` | `49.65` | `18.45` | `1.64` | `40.20` | `40.20` | `34.57` | `26.99%` | `51.49` |
| `Sky3s_RPA_noWM` | `42.88` | `12.11` | `52.97` | `102.84` | `17.11` | `53.24` | `49.79` | `18.48` | `1.64` | `43.54` | `43.52` | `36.60` | `29.88%` | `51.12` |
| `Sky3s_RPA_WM_Recoil` *(RPA+WM / dil. Hor.)* | `42.29` | `12.06` | `53.21` | `110.43` | `17.78` | `51.77` | `49.65` | `18.45` | `1.64` | `37.20` | `37.18` | `32.56` | `24.36%` | `51.83` |
| `Sky3s_RPA_Horowitz` *(global Hor.)* | `42.44` | `12.06` | `53.20` | `109.21` | `17.78` | `51.76` | `49.65` | `18.45` | `1.64` | `36.66` | `36.64` | `32.18` | `24.17%` | `51.93` |
| `Sky3s_RPA_WM_RelRecoil` *(exact rel. dil.)* | `42.29` | `12.06` | `53.23` | `109.22` | `17.68` | `51.92` | `49.65` | `18.45` | `1.64` | `38.23` | `38.23` | `33.18` | `25.23%` | `51.66` |
| `Sky3s_RPA_noWM_Recoil` *(recoil only)* | `43.28` | `12.20` | `52.47` | `105.39` | `17.32` | `52.68` | `49.79` | `18.48` | `1.64` | `41.32` | `41.32` | `35.11` | `27.80%` | `51.32` |
| `Sky3s_RPA_WM_fullR` *(all-radius RPA+WM)* | `42.34` | `12.05` | `53.42` | `110.51` | `17.71` | `52.05` | `49.73` | `18.47` | `1.64` | `39.35` | `39.35` | `34.10` | `25.74%` | `51.64` |
| `Sky3s_RPA_noWM_fullR` *(all-radius noWM)* | `43.30` | `12.18` | `52.66` | `106.39` | `17.33` | `52.86` | `49.88` | `18.49` | `1.64` | `42.91` | `42.90` | `36.31` | `28.67%` | `51.24` |
| `Sky3s_HF_WM` | `41.81` | `11.98` | `53.77` | `106.82` | `17.57` | `52.52` | `47.40` | `18.30` | `1.63` | `40.17` | `40.17` | `34.55` | `27.02%` | `51.50` |
| `Sky3_RPA_WM` | `41.93` | `11.98` | `53.73` | `107.05` | `17.49` | `52.49` | `49.60` | `18.44` | `1.65` | `40.20` | `40.20` | `34.57` | `26.98%` | `51.49` |
| `Sky4s_RPA_WM` | `41.88` | `11.99` | `53.74` | `107.19` | `17.50` | `52.49` | `49.64` | `18.45` | `1.64` | `40.27` | `40.27` | `34.62` | `27.01%` | `51.48` |
| `BSk20_RPA_WM` | `41.40` | `12.03` | `53.87` | `108.55` | `17.50` | `52.45` | `49.03` | `18.40` | `1.64` | `40.86` | `40.86` | `35.02` | `27.25%` | `51.39` |
| `SLy4_RPA_WM` | `41.25` | `12.05` | `53.92` | `108.70` | `17.58` | `52.44` | `48.92` | `18.40` | `1.64` | `40.99` | `40.99` | `35.12` | `27.34%` | `51.38` |
| `Ideal_WM` *(WM term alone)* | `42.27` | `11.93` | `53.61` | `106.10` | `17.54` | `52.57` | `45.15` | `17.86` | `1.67` | `39.86` | `39.86` | `34.35` | `26.87%` | `51.55` |
| `Ideal_noWM` | `43.23` | `12.06` | `52.85` | `101.96` | `17.15` | `53.33` | `45.15` | `17.86` | `1.67` | `43.22` | `43.20` | `36.40` | `29.76%` | `51.18` |
| `Ideal_Horowitz` *(recoil + WM)* | `42.79` | `12.01` | `53.08` | `108.22` | `17.83` | `51.84` | `45.15` | `17.86` | `1.67` | `36.32` | `36.29` | `31.95` | `24.05%` | `52.01` |
| `Ideal_RelRecoil` *(exact rel.)* | `42.79` | `12.01` | `53.10` | `107.34` | `17.73` | `52.00` | `45.15` | `17.86` | `1.67` | `37.54` | `37.52` | `32.70` | `25.00%` | `51.77` |
| `Ideal_noWM_Recoil` *(recoil only)* | `43.81` | `12.14` | `52.34` | `103.56` | `17.37` | `52.77` | `45.15` | `17.86` | `1.67` | `40.61` | `40.61` | `34.64` | `27.56%` | `51.43` |

### Profile C (compact late-time PNS cooling surface, $R_s=28\ \mathrm{km}$, $\rho_c=4.13\times 10^{14}$, $T_{\max}=37.1\ \mathrm{MeV}$; pure cooling, `Q_gain = 0`)

| Model | `L_nue` | `<E_nue>` | `R_eff,e` | `L_an` | `<E_an>` | `R_eff,a` | `L_x` | `<E_x>` | `alpha_x` | `Q_nom` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Sky3s_RPA_WM` *(identical to `WM_Recoil`)* | `25.23` | `15.64` | `27.26` | `132.56` | `25.19` | `26.58` | `36.43` | `18.75` | `1.74` | `-132.89` |
| `Sky3s_RPA_noWM` | `25.90` | `15.67` | `27.23` | `136.58` | `25.22` | `26.68` | `36.54` | `18.78` | `1.73` | `-135.17` |
| `Sky3s_RPA_Horowitz` *(global Hor.)* | `25.58` | `15.65` | `27.24` | `125.48` | `24.93` | `26.49` | `36.43` | `18.75` | `1.74` | `-123.68` |
| `Sky3s_Landau_WM` | `25.23` | `15.64` | `27.26` | `132.57` | `25.18` | `26.58` | `36.41` | `18.75` | `1.74` | `-132.90` |
| `Sky3s_HF_WM` | `24.77` | `15.71` | `27.31` | `132.49` | `25.43` | `26.61` | `34.08` | `18.51` | `1.71` | `-136.36` |
| `Sky3s_SpinM30` | `25.10` | `15.65` | `27.27` | `132.51` | `25.23` | `26.58` | `35.59` | `18.67` | `1.73` | `-133.82` |
| `Sky3s_SpinP30` | `25.35` | `15.65` | `27.25` | `132.63` | `25.12` | `26.57` | `37.25` | `18.84` | `1.75` | `-131.95` |
| `Sky3s_TensorP40` | `25.25` | `15.64` | `27.26` | `132.59` | `25.15` | `26.58` | `36.55` | `18.77` | `1.74` | `-132.75` |
| `Sky3_RPA_WM` | `25.24` | `15.65` | `27.26` | `132.52` | `25.17` | `26.58` | `36.34` | `18.74` | `1.74` | `-132.69` |
| `Sky4s_RPA_WM` | `25.04` | `15.65` | `27.26` | `133.24` | `25.19` | `26.57` | `36.41` | `18.75` | `1.74` | `-133.72` |
| `BSk20_RPA_WM` | `23.35` | `15.80` | `27.31` | `139.31` | `25.25` | `26.55` | `35.65` | `18.67` | `1.73` | `-141.31` |
| `SLy4_RPA_WM` | `22.85` | `15.91` | `27.33` | `140.66` | `25.52` | `26.51` | `35.57` | `18.66` | `1.73` | `-143.66` |
| `Ideal_WM` *(WM term alone)* | `26.12` | `15.41` | `27.23` | `129.21` | `25.32` | `26.67` | `32.04` | `18.03` | `1.76` | `-129.76` |
| `Ideal_noWM` | `26.80` | `15.43` | `27.20` | `133.12` | `25.35` | `26.77` | `32.04` | `18.03` | `1.76` | `-131.33` |
| `Ideal_Horowitz` *(recoil + WM)* | `26.47` | `15.42` | `27.21` | `122.33` | `25.09` | `26.59` | `32.04` | `18.03` | `1.76` | `-120.66` |
| `Ideal_RelRecoil` *(exact rel.)* | `26.46` | `15.42` | `27.21` | `124.81` | `25.23` | `26.62` | `32.04` | `18.03` | `1.76` | `-123.28` |
| `Ideal_noWM_Recoil` *(recoil only)* | `27.18` | `15.45` | `27.18` | `127.79` | `25.21` | `26.71` | `32.04` | `18.03` | `1.76` | `-123.78` |

### Key Transport Takeaways
1. **Large impact of the neutron–proton mass difference ($\Delta m_{np} = 1.29333\ \mathrm{MeV}$):** Restoring $\Delta m_{np}$ in outgoing lepton energies, Pauli blocking, and $\mu_{\nu_e}^{\rm eq} = \mu_e + \mu_p - \mu_n - \Delta m_{np}$ substantially shifts electron-flavor luminosities and gain-region energetics on all three profiles: on Profile A (`Ideal_noWM`), $L_{\nu_e}$ drops from `57.14` to `40.73 B/s`, $L_{\bar\nu_e}$ rises from `24.37` to `31.05 B/s`, the gain radius moves inward from `93.11` to `78.90 km`, and $\dot{Q}_{\rm gain}$ increases from `3.41` to `5.49 B/s` (`+61%`); on `Sky3s_RPA_noWM`, $\dot{Q}_{\rm gain}$ rises from `3.43` to `5.54 B/s` (A) and `33.06` to `43.54 B/s` (B), while on compact Profile C (`Sky3s_RPA_WM`) $L_{\nu_e}$ shifts from `31.47` to `25.23 B/s` and $L_{\bar\nu_e}$ from `115.33` to `132.56 B/s`.
2. **Why 20–63% high-density opacity spreads compress to 1–10% fixed-background shifts:** In post-bounce Profiles A and B, electron-flavor neutrinospheres sit at $\rho \sim 10^{10}\text{–}10^{12}\ \mathrm{g\ cm^{-3}}$ (dilute-dominated), leaving $\nu_x$ as the primary nuclear-correlation probe (`Ideal`$\to$`RPA`: `L_x +11.50%` / `+0.64 MeV` in A, `+9.96%` / `+0.59 MeV` in B; `HF`$\to$`RPA`: `+5.42%` / `+0.18 MeV` in A, `+4.74%` / `+0.15 MeV` in B; spin $\pm 30\%$: $\pm 1.8\%$ in A). Only when the decoupling surface enters dense uniform matter (**Profile C**, where $\rho \ge 1.4\times 10^{11}\ \mathrm{g\ cm^{-3}}$ everywhere) do EOS differences reach `~2–9%` across all flavors (`SLy4` vs `Sky3s`: `L_nue -9.42%`, `L_an +6.10%`, `L_x -2.36%`; `BSk20`: `L_nue -7.47%`, `L_an +5.09%`, `L_x -2.15%`; `Ideal`$\to$`RPA`: `L_x +13.72%`, `+0.73 MeV`; `HF`$\to$`RPA`: `+6.91%`, `+0.24 MeV`; spin $\pm 30\%$: $\pm 2.3\%$). Even in Profile C, `R_eff` lies near $\rho \sim 10^{12}$, so `TensorP40` shifts `L_x` by only `+0.34%` on a fixed background — dynamic PNS contraction and core-cooling feedback in coupled radiation-hydro are required to amplify the `22–63%` core opacity spreads.
3. **Separating the weak-magnetism term alone from nucleon recoil + weak magnetism in the gain region:** For the free nucleons of the post-shock gain region ($\rho < 10^{11}\ \mathrm{g\ cm^{-3}}$), nucleon recoil ($\approx -3.09 E_\nu/M_N$) enters at the same $O(E_\nu/M_N)$ order as weak magnetism ($\approx \pm 4.18 E_\nu/M_N$) and roughly doubles the net heating reduction:
   - **Profile A** (baseline `Sky3s_RPA_noWM`: `Q_gain = 5.542 B/s`, $R_g = 78.59\ \mathrm{km}$, $\eta = 7.70\%$):
     - *Weak-magnetism term alone* (no dilute recoil, `Sky3s_RPA_WM`): **`-6.55%`** (`5.179 B/s`, $R_g = 82.40\ \mathrm{km}$; `-5.73%` at fixed $R_g$).
     - *Nucleon recoil alone* (no WM, `Sky3s_RPA_noWM_Recoil`): **`-3.68%`** (`5.339 B/s`, $R_g = 78.79\ \mathrm{km}$).
     - *Recoil + weak magnetism together:* consistent hybrid `Sky3s_RPA_WM_Recoil` (RPA+WM above $10^{11}$, Horowitz recoil+WM below $10^{11}$, no double counting) gives **`-11.05%`** (`4.930 B/s`, $R_g = 82.81\ \mathrm{km}$; `-10.28%` at fixed $R_g$, and `-7.66%` relative to `noWM_Recoil`); global Horowitz (2002) `Sky3s_RPA_Horowitz` gives **`-11.31%`** (`4.915 B/s`, $R_g = 82.86\ \mathrm{km}$; `-10.55%` at fixed $R_g$); exact tree-level relativistic recoil + WM below $10^{11}$ (`Sky3s_RPA_WM_RelRecoil`, including nonlinear $O(E^2/M_N^2)$ and $\Delta m_{np}$ terms) gives **`-9.93%`** (`4.992 B/s`, $R_g = 82.47\ \mathrm{km}$).
     - *All-radius finite-$T$ RPA validation (zero $10^{11}\ \mathrm{g\ cm^{-3}}$ cutoff):* `Sky3s_RPA_WM_fullR` matches `Sky3s_RPA_WM_Recoil`'s emergent luminosities to `0.07–0.47%` (`39.82, 33.24, 46.42` vs `39.84, 33.08, 46.34 B/s`), while finite-$T$ nucleon thermal motion ($\approx +3 T/M_N$ in the $2\text{–}5\ \mathrm{MeV}$ decoupling/gain layers) partially offsets $T=0$ recoil suppression (`Sky3s_RPA_noWM_fullR`: `-1.09%` vs static `noWM`), yielding **`-8.13%`** vs static `noWM` and **`-7.12%`** vs `Sky3s_RPA_noWM_fullR` (`5.482 -> 5.092 B/s`, $R_g = 82.34\ \mathrm{km}$).
   - **Profile B** (baseline `Sky3s_RPA_noWM`: `Q_gain = 43.540 B/s`, $R_g = 51.12\ \mathrm{km}$, $\eta = 29.88\%$):
     - *Weak-magnetism term alone* (`Sky3s_RPA_WM`): **`-7.67%`** (`40.200 B/s`, $R_g = 51.49\ \mathrm{km}$; `-7.62%` at fixed $R_g$, `L_an +4.09%`, `<E_an> +0.39 MeV`).
     - *Nucleon recoil alone* (`Sky3s_RPA_noWM_Recoil`): **`-5.09%`** (`41.322 B/s`, $R_g = 51.32\ \mathrm{km}$).
     - *Recoil + weak magnetism together:* consistent hybrid `Sky3s_RPA_WM_Recoil` gives **`-14.57%`** (`37.197 B/s`, $R_g = 51.83\ \mathrm{km}$; `-14.56%` at fixed $R_g$, and `-9.98%` relative to `noWM_Recoil`); global Horowitz (2002) `Sky3s_RPA_Horowitz` gives **`-15.80%`** (`36.661 B/s`, $R_g = 51.93\ \mathrm{km}$; `-15.81%` at fixed $R_g$); exact relativistic recoil + WM below $10^{11}$ (`Sky3s_RPA_WM_RelRecoil`) gives **`-12.20%`** (`38.229 B/s`, $R_g = 51.66\ \mathrm{km}$).
     - *All-radius finite-$T$ RPA validation (zero $10^{11}\ \mathrm{g\ cm^{-3}}$ cutoff):* `Sky3s_RPA_WM_fullR` matches `Sky3s_RPA_WM_Recoil`'s luminosities to `0.08–0.17%` (`42.34, 110.51, 49.73` vs `42.29, 110.43, 49.65 B/s`) and lowers `Q_gain` by **`-9.62%`** vs static `noWM` and **`-8.30%`** vs `Sky3s_RPA_noWM_fullR` (`42.915 -> 39.351 B/s`, $R_g = 51.64\ \mathrm{km}$).
   - **Profile C:** Because $\rho \ge 1.4\times 10^{11}\ \mathrm{g\ cm^{-3}}$ everywhere, `Sky3s_RPA_WM_Recoil` and `Sky3s_RPA_WM_RelRecoil` coincide identically with `Sky3s_RPA_WM` (where nonrelativistic nucleon kinetic recoil is already included inside the RPA Lindhard function $\Pi_0$), whereas global `Sky3s_RPA_Horowitz` double-counts recoil in the dense RPA layer and lowers `L_an` by `-5.34%` (`132.56 -> 125.48 B/s`).
4. **Reconciliation with nominal analytic windows (`Q_nom`):** With $\Delta m_{np}$ restored, Profile A's self-consistent gain radius (`82.40 km`) lies much closer to the nominal `75 km` boundary (`Q_nom = 4.95 B/s` vs `Q_gain = 5.18 B/s`, WM-only shift `-10.2%`, hybrid recoil+WM `-15.2%`), while on Profile B `[60, 130] km` still omits the innermost `8.5 km` (`[51.49, 60] km`) of the gain layer (`Q_nom = 34.57` vs `Q_gain = 40.20 B/s`). Evaluating $\dot{Q}_{\rm gain}$ over the self-consistent contiguous post-shock gain region $[R_g, R_s]$ (and cross-checking at fixed $R_{g,{\rm ref}}$ via `Q_refR`) avoids both cooling-layer contamination and omitted inner-gain heating.
5. **Finite-$T$ Landau replaces full RPA to $\le 0.05\%$ in transport:** `Sky3s_Landau_WM` reproduces `Sky3s_RPA_WM` to `0.00–0.05%` in all luminosities, mean energies, and `Q_gain` across Profiles A and C (`<=0.030%` on A, `<=0.047%` on C), making it an attractive drop-in surrogate for large-scale 3D CCSN codes where full zero-broadening RPA is costly.

---

## 8. Weakest Steps, Caveats, and Open Questions

- **Weakest steps:** (1) Fixed-background, isoenergetic 1D spherical Boltzmann transport without hydrodynamics, EOS/contraction feedback, or inelastic energy-transfer scattering kernels (so high-density `22–63%` core opacity spreads are only partially sampled; residual radial discretization error at `(144,14)` vs `(288,14)` is $\le 0.37\%$ on Profile C and $\le 0.11\%$ on Profiles A and B, with zero radial or energy interpolation); (2) dense-matter RPA uses nonrelativistic nucleon kinematics (retaining nonrelativistic kinetic recoil inside $\Pi_0(q,\omega)$ and matching to free-nucleon Horowitz 2002 or exact tree-level relativistic recoil + WM in the dilute gain region, while full relativistic kinematics in dense RPA [cf. `2605.17563`] remains open), and uses $g_A = 1.23$ (matching `2207.05927`/`2611.29499`) rather than PDG $1.2754$; (3) small `2–4e-4` quadrature fluctuations in `cc_nu` around narrow zero-sound ridges and harmless `scipy.integrate.IntegrationWarning` messages during peak-seeded `quad` in deep low-$T$ tails/sharp ridges; (4) fixed analytic $\kappa_{a,\nu_x}$ baseline and uniform-matter assumption down to $10^{11}\ \mathrm{g\ cm^{-3}}$ (no virial light clusters or nuclear pasta below $\sim 0.01\ \mathrm{fm}^{-3}$).
- **Still open:** Full 3D GR neutrino-radiation-MHD CCSN simulations with consistent dynamical EOS + opacity feedback (including inelastic energy exchange and non-isoenergetic thermalization); consistent chiral-EFT/ab initio finite-$T$ dynamical spin & isovector response functions matching both `2401.10737` BHF+virial and `2306.04500` NLEFT while constraining $C_t^F$ zero-range tensor terms; relativistic kinematics/recoil unified with dense dynamical RPA (bridging `2605.17563` and `2611.29499`); subsaturation nuclear clusters/pasta; 2p2h/modified Urca/finite nucleon width; superfluid pairing; muons/hyperons/pions; and collective neutrino flavor oscillations.

---

## 9. Reproduction

All code and generated datasets live in this submission folder. Enforcing single-threaded BLAS/Numba and local `TMPDIR`, the full end-to-end pipeline runs via:

```bash
bash reproduce.sh
```

Observed runtimes ($\le 3\ \mathrm{GB}$ RAM):
- `verify_identities.py`: `~12 s` (1 CPU core; 9/9 exact checks pass, including full CC detailed balance with $\Delta m_{np} = 1.29333\ \mathrm{MeV}$ to `9.77e-13`)
- `benchmarks.py`: `~68 s` (1 CPU core), producing `data/benchmarks.json`
- `uncertainty_budget.py`: `~99 s` (1 CPU core; supports `TRANSPORT_WORKERS=2`), producing `data/uncertainty_budget.json`
- `transport_1d.py`: `~3072 s` on 2 CPU cores (`TRANSPORT_WORKERS=2`; `--fresh` recomputes from scratch; default checkpoint-resumable), producing `data/transport_1d.json` (all 60 production runs at `N_r = 144, N_E = 14` with zero radial/energy interpolation across Profiles A, B, and C — including `WM`-only, `WM_Recoil`, `Horowitz`, `WM_RelRecoil`, `noWM_Recoil`, and all-radius full finite-$T$ RPA `WM_fullR`/`noWM_fullR` without any `1e11` cutoff — full `N_r = 36, 72, 144, 288` radial convergence tables for both `Ideal` and `Sky3s_RPA` on Profiles A, B, C, `N_E = 10..24` energy convergence, `(6, 20, 20)` vs `(8, 24, 24)` opacity quadrature checks, and a direct `SLy4` vs `Sky3s` Profile C check at `N_r = 288`).
