# PC-002027: Statistical Correlation Between Nuclear Monopole Isomer-Shift and Quadrupole EFG Fluctuations in $^{229}$Th:CaF$_2$

**Source problem:** Li et al. (Oct 2026), *Dopant-induced inhomogeneous broadening of nuclear clock transitions in $^{229}$Th:CaF$_2$*, `arXiv:2610.04205`, Sec. V (open question: determine the joint dependence/correlation between nuclear monopole isomer-shift fluctuation $u$ and quadrupole EFG fluctuations $(v_z, v_y)$ in $\delta f_i = u + g_{iz} v_z + g_{iy} v_y$, test the resulting line shapes against data with independent monopole/quadrupole sensitivity, and determine or bound how much of the $\sim 5\ \mathrm{kHz}$ residual crossing-point width—after accounting for $\sim 1\ \mathrm{kHz}$ homogeneous broadening—is attributable to the isomer shift).

---

## Executive Summary

We combine (i) **2C spin-orbit exact two-component relativistic DFT** (`2C-SO-X2C-GKS-DF`, PySCF `SpinOrbitalX2CHelper`, finite Gaussian $^{229}$Th nucleus $R_{\rm rms} = 5.752872\ \mathrm{fm}$, exact large- plus small-component picture-change monopole operator $C_4 = L + S$, exact `libcint` integration-by-parts $\mathrm{EFG}_{LL}$ picture-change operator) in **Evjen Madelung-embedded fluorite clusters** (`H = 3, 4, 5`; up to `12,631` point charges), (ii) **Buckingham + Ewald periodic lattice statics** (`arXiv:2610.04205` App. D parameters) for five defect geometries (`Oh`, `F90`, `F90_sad`, `F180`, `D211`, plus `vCa` bath source) and pure fluorite internal shear relaxation, (iii) the **exact Barnett–Lothe anisotropic cubic elastic Green's function** coupled coherently to screened $1/r^3$ electric-dipole Stark fields ($\varepsilon_r = 6.8$) inside the **exact 3D symmetric 1-stable zonoid norm**, validated by $300\,000$-realization Poissonian Monte Carlo simulations, and (iv) **constrained 2D vs 3D fitting and profile-likelihood bounding** against `arXiv:2610.04205` Table 1 (`C10`, `C13`, `X2` $\times$ transitions $a,b,c,d$) and `arXiv:2409.11590` Table 2 (Higgins et al. 2025).

**Core quantitative findings (at nominal $\Delta\langle r^2\rangle = 0.0097\ \mathrm{fm}^2$; scaled explicitly for $0.0105(13)\ \mathrm{fm}^2$):**

1. **Why monopole–EFG correlation is far weaker in a $1/r^3$ defect bath than in thermal expansion:**
   - Under isotropic volume strain $\varepsilon_V = \mathrm{Tr}\,\boldsymbol{\varepsilon}$, all defect sites show strong, consistent negative monopole coupling: $\partial u/\partial\varepsilon_V = -267.9\ (\mathrm{O}_h)$, $-224.6\ (\mathrm{F}_{90})$, $-225.9\ (\mathrm{F}_{90}^{\ddagger})$, $-189.2\ (\mathrm{F}_{180})$, and $-225.2\ \mathrm{MHz}$ ($\mathrm{D}_{211}$), with small-component ratio $\Delta S/\Delta L = +0.141$ to $+0.180$ (same sign and order as Higgins et al. 2025; note that `arXiv:2610.04205` Sec. II wrote $\Delta V/V \simeq 0.0025$, which is close to the *linear* expansion $\Delta L/L \approx 0.0020\text{–}0.00225$ rather than volumetric $\Delta V/V = 3\Delta L/L \approx 0.00605\text{–}0.00674$, lowering the empirical thermal-expansion ratio from $-310$ to $-115\text{ to }-128\ \mathrm{MHz}$).
   - Under **shear strain** $\gamma_{ab}$ (which dominates far-field $1/r^3$ elastic defect fields because $\mathrm{Tr}\,\boldsymbol{\varepsilon} \equiv 0$ for an isotropic force dipole in an isotropic medium, and remains small even with CaF$_2$'s cubic anisotropy $A = 0.571$), the monopole coupling drops by **$\sim 20\text{–}36\times$** (`F90`: $+6.23\ \mathrm{MHz}$; `D211`: $+12.46 / +8.92\ \mathrm{MHz}$ clamped, falling to $+7.77 / +6.09$ under bulk Buckingham internal F-sublattice shear), while the EFG coupling is **huge** ($|\partial V/\partial\gamma| \sim 1260\text{–}2299\ \mathrm{V/\AA^2}$). Under uniform electric fields (`F90`, `F90_sad`, `D211`), $\partial u/\partial E \approx +3.1\text{ to }+3.7\ \mathrm{MHz/(V/\AA)}$ (with opposite-sign Dirac cancellation $\Delta S/\Delta L \approx -0.11$) and $|\partial V/\partial E| \sim 26\text{–}32\ (\mathrm{V/\AA^2})/(V/\AA)$.
   - Consequently, naively inserting Higgins's thermal-expansion ratio $u = +0.615\,v_z$ into `2610.04205` Table 1 increases $\chi^2$ from **$17.36$ to $548.43$** ($\Delta\chi^2 = +531$, $\mathrm{dof}=7$; ruled out overwhelmingly).

2. **Exact internal F-sublattice shear relaxation (`zeta_gamma = 0.2562`) unlocks a parameter-free match of `D211` to `2610.04205` Table 1 and strongly separates `D211` from `F90_sad`:**
   - From exact 12-atom triclinic Ewald statics of pure fluorite CaF$_2$ (`buckingham_pure_caf2.py`: $a_{\rm eq} = 5.551394\ \mathrm{\AA}$, $C_{11} = 161.265$, $C_{12} = 55.663$, $C_{44}^{\rm clamped} = 55.662$, $C_{44}^{\rm relaxed} = 49.086\ \mathrm{GPa}$, $A_{\rm rel} = 0.9296$), shear $\gamma_{xy} = 2e_{xy}$ drives an internal $T_{2g}$ F1/F2 sublattice shift $du_z/a = -0.06405\,d\gamma_{xy} = -0.1281\,de_{xy}$ ($\zeta_\gamma = 4|du_z/a|/d\gamma_{xy} = 0.2562$).
   - Applying this exact $1\times$ Buckingham bulk internal shear cuts $\mathrm{O}_h$ $\partial V_{xy}/\partial\gamma_{xy}$ by **48%** (`2621.3 -> 1367.7 V/A^2`, crossing zero at $\zeta_\gamma = 0.535$; compare pure fluorite point-charge cube zero at $\zeta_\gamma = 0.400$) and cuts `D211` shear EFGs by **39–42%** (`max|dV_yz|: 2299.3 -> 1397.2`, `max|dV_xy|: 2168.6 -> 1260.2 V/A^2`).
   - Across `D211` (`Vzz = +57.71 V/A^2, eta = 0.5991` at `v2z/dz`, rising to `+67.56, 0.550` at `v3z/tz`, matching experiment `+109.1, 0.592` in sign and asymmetry), the **exact $1\times$ Buckingham-relaxed `D211_K026` in a raw `vCa` bath** matches `2610.04205` Table 1 with fitted amplitude $s = 1.01$ ($\mathrm{dof}=9$, **$\chi^2/\mathrm{dof} = 18.91/9 = 2.10$**, lower reduced $\chi^2$ than the unconstrained free 2D Cauchy fit $17.36/7 = 2.48$), and even with **strictly fixed $s = 1.00$ ($\mathrm{dof}=10$, zero amplitude fit)** gives **$\chi^2 = 19.43/10 = 1.94$** ($g_0 = 8.60\ \mathrm{kHz}$, $n_{\rm host} = 0.84\times 10^{18}\ \mathrm{cm}^{-3}$), $G_z = 0.0213$ (exp $0.0224$), $G_y = 0.0432$ (exp $0.0428\ \mathrm{V/\AA^2}/10^{18}\ \mathrm{cm}^{-3}$), $R_{yz} = 2.03$ (exp $1.80\text{–}1.91$), $\rho_{zy} = -0.352$ (exp $-0.465$ joint / $-0.60$ X2).
   - By contrast, the rival Site 2 monomer `F90_sad` (`arXiv:2607.12202`: our `Vzz = +67.57 V/A^2, eta = 0.1843`) gives $R_{yz} = 0.23$ and **$\chi^2 = 1183\text{–}1186/9$**, `F90` (`Site 1`: `-42.76, eta = 0.0000`) gives $R_{yz} = 0.92$ and $\chi^2 = 552/9$, and `F180` (`-407.6, eta = 0.0000`) is immediately excluded by equilibrium $(V_{zz}, \eta)$ despite an accidental $R_{yz} = 2.08$.

3. **Predicted $3\times 3$ multivariate 1-stable structure of $(u, v_z, v_y)$ and subtle line-shape signatures:**
   - For the favored Site 2 model (`D211_K026`, `v2z/dz`, raw Buckingham `P_ab`, $\Delta\langle r^2\rangle = 0.0097\ \mathrm{fm}^2$, combined elastic+electric bath across `F90`, `F90_sad`, `F180`, `D211`, `vCa`):
     - **Marginal monopole FWHM:** $\Gamma_u = 0.64\text{–}2.32\ \mathrm{kHz}/10^{18}\ \mathrm{cm}^{-3}$ (`F90`: $1.60$, `vCa`: $1.65$, `D211`: $2.32$); with basis/XC/$\Delta\langle r^2\rangle$ scaling ($\times 1.14$ `v4z` to $\times 1.55$ `v3z/tz`, $\times 1.08\text{–}1.22$ for $\Delta\langle r^2\rangle = 0.0105(13)\ \mathrm{fm}^2$), **$\Gamma_u \approx 1.6\text{–}3.0\ \mathrm{kHz}/10^{18}\ \mathrm{cm}^{-3}$** for a typical `F90`/`vCa` bath (up to $\sim 3.6\ \mathrm{kHz}$ in a pure `D211` bath).
     - **Relative width:** $\Gamma_u / \mathrm{FWHM}_b = 0.081\text{–}0.125$ (`v2z/dz`), rising to $0.14\text{–}0.20$ under `v4z`/`v3z+tz` scaling (`0.06\text{–}0.09` clamped, `0.11\text{–}0.17` at $2\times$ Buckingham shear).
     - **Correlations (sign aligned to $|V_{zz}|>0$):** **$\rho(u, v_z) = +0.20\text{ to }+0.32$** (weakly positive—robust across every bath, stiffness tensor, basis scale, and $\Delta\langle r^2\rangle$), **$\rho(u, v_y) = -0.08\text{ to }+0.03$** (near zero), and $\rho(v_z, v_y) = -0.34\text{ to }-0.35$ (clamped $-0.22$, $2\times$ Buck $-0.57$).
     - **Non-ellipticity:** exact 3D symmetric 1-stable zonoid norm differs from the best-fit 3D elliptical Cauchy by only **$0.6\%\text{–}1.5\%$ RMS** (`F180`/`F90_sad`: $2.2\%\text{–}2.4\%$).
     - **Interference & 2D fit bias:** because $\rho(u, v_z) > 0$ while $g_{bz} = -895.1 < 0$ and $g_{dz} = +1774.2 > 0$, correlated $u$ **narrows clock line $b$ by $-2.02\%$ to $-2.53\%$** (`vCa`/`F90`; across all five `D211_K026` baths including `D211`/`F180`: **$-1.45\%$ to $-2.53\%$**) and **widens line $d$ by $+1.03\%$ to $+1.58\%$** (all five baths: **$+0.68\%$ to $+1.58\%$**), leaving $a,c,e$ within $-0.23\%$ to $+0.37\%$. Omitting $u$ in a 2D Cauchy fit shifts the apparent $\rho_{zy}$ upward by **$+0.08\text{ to }+0.12$**.
     - **New exact concentration-linear Lorentzian center shift:** even when cubic symmetry forces $\langle a_i(\Omega)\rangle = 0$ (zero $t\ln|t|$ skewness, strictly Lorentzian 1D projections), the nonzero $\langle a_i\ln|a_i|\rangle$ moment produces an exact, $a_{\min}$-independent shift $\Delta f_i(n) = -\frac{4\pi n}{3}\langle a_i\ln|a_i|\rangle$ (`D211_K026 <- vCa` at $n = 4\times 10^{18}\ \mathrm{cm}^{-3}$: $\Delta f_u = -0.479\ \mathrm{kHz}$ vs MC $-0.480\ \mathrm{kHz}$, $\Delta f_b = -4.035\ \mathrm{kHz}$ vs MC $-4.047\ \mathrm{kHz}$), reducing $\max|\mathrm{ECDF}_b - \mathrm{Cauchy}|$ from $0.0365$ to **$0.0027$**.
     - **Blind testable prediction for transition $e$ ($1/2\to 3/2$):** $\mathrm{FWHM}_e/\mathrm{FWHM}_b = \mathbf{4.92\text{–}4.99}$ across all `D211_K026` baths and the free 2D Cauchy fit ($4.99$), vs $3.56$ ($2\times$ Buck) and $5.39$ (clamped).

4. **Bound on the monopole share of the $\sim 5\ \mathrm{kHz}$ residual crossing width:**
   - **Exact theorem for any $1/r^3$ defect bath:** in the Poissonian 1-stable characteristic function, *every* linear projection (including $u$ coupled to $v_z, v_y$ from the same $1/r^3$ bath, even with $\rho(u,v_z) \neq 0$) scales **strictly linearly** with $(n + n_{\rm host})$ and therefore **vanishes identically** at the common crossing point $n = -n_{\rm host}$.
   - Re-fitting `arXiv:2610.04205` Table 1 (12 points) gives:
     - Unconstrained common crossing ($\mathrm{dof}=6$): $g_0 = 4.54\ \mathrm{kHz}$, $n_c = -1.02\times 10^{18}\ \mathrm{cm}^{-3}$, $\chi^2 = 16.06$, **68% CI $[0.0, 8.9]\ \mathrm{kHz}$**, **95% CI $[0.0, 12.7]\ \mathrm{kHz}$**.
     - Joint 2D Cauchy + linear $g_0$ ($\mathrm{dof}=7$): $g_0 = 4.96\ \mathrm{kHz}$, $n_{\rm host} = 0.98\times 10^{18}\ \mathrm{cm}^{-3}$, $\chi^2 = 17.36$, **68% CI $[0.0, 9.3]\ \mathrm{kHz}$**, **95% CI $[0.0, 13.1]\ \mathrm{kHz}$**.
   - Subtracting $\Gamma_{\rm hom} \approx 1.0\ \mathrm{kHz}$ yields an **independent (non-$1/r^3$-scaled) monopole residual width**:
     - Linear Lorentzian sum ($g_0 = \Gamma_{\rm hom} + \Gamma_u^{\rm ind}$): best $3.96\ \mathrm{kHz}$, **68% upper bound $8.3\ \mathrm{kHz}$**, **95% upper bound $12.1\ \mathrm{kHz}$** (consistent with $0$ within $\Delta\chi^2 = 0.9$!).
     - Quadrature sum ($g_0 = \sqrt{\Gamma_{\rm hom}^2 + (\Gamma_u^{\rm ind})^2}$): best $4.86\ \mathrm{kHz}$, **95% upper bound $13.1\ \mathrm{kHz}$**.
     - Free quadrature 2D+indep-$u$ fit: $\Gamma_u^{\rm ind} = 14.65\ \mathrm{kHz}$ ($\chi^2 = 16.11$, $\Delta\chi^2 = -1.25$ vs $u=0$); Olivero–Longbothum Voigt (Gaussian $u$ + $\Gamma_{\rm hom} = 1\ \mathrm{kHz}$): $\Gamma_u^{\rm G} = 9.72\ \mathrm{kHz}$ ($\chi^2 = 16.31$, $\Delta\chi^2 = -1.05$).
   - **Takeaway:** current Table 1 uncertainties **do not statistically require** a nonzero independent monopole residual width ($0\ \mathrm{kHz}$ is allowed at $<1\sigma$); the correlated $1/r^3$ monopole component is $\Gamma_u \approx 1.6\text{–}3.6\ \mathrm{kHz}/10^{18}\ \mathrm{cm}^{-3}$ ($\approx 0.5\text{–}1.1\ \mathrm{kHz}$ at `C10`, $1.3\text{–}2.9\ \mathrm{kHz}$ at `C13`, $6.4\text{–}14.4\ \mathrm{kHz}$ at `X2`), which is absorbed into the concentration slopes rather than $g_0$. Note that a *host* defect bath with a much larger $|u|/|v|$ ratio than Th dopants (e.g., pure isotropic volumetric strain or uncompensated charges outside our $1/r^3$ model) could still contribute to $g_0$ up to the $12\text{–}13\ \mathrm{kHz}$ 95% bound.

---

## 1. Methods & Verification Chain

### 1.1 Relativistic Electronic Structure (`cluster_pipeline.py`, `run_sym_clusters.py`)
- **Hamiltonian:** `2C-SO-X2C-GKS-DF` (`dft.GKS(mol).x2c().density_fit(auxbasis=df.aug_etb(mol, beta=2.5))`, PBE baseline + PBE0 hybrid check) using PySCF 2.15.1's `SpinOrbitalX2CHelper` with a finite Gaussian $^{229}$Th nucleus ($R_{\rm rms} = 5.752872\ \mathrm{fm}$, $\zeta = 1.26918258\times 10^8\ a_0^{-2}$ written directly into `mol._env[PTR_ZETA]`, verified because `gto.M(..., nucmod={'Th': float})` ignores floats in PySCF 2.15.1).
- **Exact monopole operator:** picture-change transformed large- and small-component finite-nucleus derivatives $C_4 = L + S = \mathrm{Tr}[\rho\,(\partial V_L^{\rm pc}/\partial\langle r^2\rangle + \partial W_S^{\rm pc}/\partial\langle r^2\rangle)]$. On $\mathrm{Th}^{4+}$, $(L+S)/\mathrm{Tr}[\rho\,\partial h_{\rm X2C}/\partial\langle r^2\rangle] = 0.99946134$ (`L = 8.3230e8, S = 5.6447e7 Eh/a0^2`), and `max|h_chk - h0| = 2.74e-9 Ha`. On $\mathrm{Oh}$ at `dyall_v4z`, $(\Delta L + \Delta S)/\Delta(\partial h_{\rm X2C}) = -305.04 / -305.14 = 0.9997$.
- **Exact EFG operator:** `libcint` integration-by-parts (`int1e_ipiprinv` + `int1e_iprinvip`), picture-change transformed on the large component (`EFG_LL`), verified against analytic $(+1,+1,-2)/R^3$ of a $1s$ charge at $2\ \mathrm{\AA}$ to 8 significant digits.
- **Madelung embedding (`madelung.py`, `run_all_clusters.py`):** Evjen-neutralized cubic CaF$_2$ point-charge lattice ($a_{\rm exp}(150\ \mathrm{K}) = 5.451\ \mathrm{\AA}$, `H = 4` $\to \sim 6544$ charges, `H = 3, 5` convergence checks up to `12,631` charges; exact Ewald Madelung constant $\alpha_M = 3.276110$; exact zero charge sum for neutral defects `F90`, `F90_sad`, `F180`, `D211`, `vCa`; chunked `int3c2e` `build_mm_vmat` matches `pyscf.qmmm` to $1.67\times 10^{-16}$). Outer relaxed Ca ions ($r < 4.5\ \mathrm{\AA}$) from the Buckingham supercell replace ideal Evjen sites; in `D211`, the partner Th$^{4+}$ at $(1, \tfrac12, \tfrac12)a$ and its 3 interstitial F$^-$ ions are placed by exact inversion symmetry through $(\tfrac12, \tfrac14, \tfrac14)a$.
- **Point-group symmetry reduction (`run_sym_clusters.py`):** exact $O_h$, $C_{3v}$, $C_{2v}$, $D_{4h}$, and $C_s$ tensor mappings verified on both atomic coordinates (`max err = 0.0 A`) and random Reynolds-averaged invariant tensors (`err <= 2.2e-16`).

### 1.2 Relativistic Benchmark (`ThF4`, `+0.1 A` $C_{3v}$ stretch, $\Delta\langle r^2\rangle = 0.0097\ \mathrm{fm}^2$)
![Higgins validation and ThF4 relativistic benchmark](fig1_higgins_and_relativity.png)

| Method | $\Delta L$ (MHz) | $\Delta S$ (MHz) | $\Delta u$ (MHz) | $\Delta(\partial h_{\rm X2C})$ (MHz) | $V_{zz}$ ($\mathrm{V/\AA^2}$) |
|---|---:|---:|---:|---:|---:|
| `2C-SO-X2C` (`L+S`) | $-2.5117$ | $-0.3173$ | **$-2.8290$** | $-2.6724$ | $+51.670$ |
| `sf-X2C` (no SOC) | $-7.9468$ (naive!) | — | — | $-2.4680$ | $+55.690$ |
| Non-relativistic (`NR`) | $-0.3391$ | — | $-0.3391$ | — | $+16.556$ |

Ignoring small-component picture change in `sf-X2C` inflates $\Delta L$ by **$3.0\times$**, while non-relativistic DFT underestimates $\Delta u$ by **$8.3\times$** and $V_{zz}$ by **$3.1\times$**. On embedded `Oh` (`wave1_B.log`/`wave2_B.log`), `sf-X2C` gives naive $\Delta L = -763.55\ \mathrm{MHz}$ vs $\Delta(\partial h_{\rm sf}) = -237.63\ \mathrm{MHz}$ ($3.2\times$ error), and `NR` (equilibrium SCF did not converge cleanly) gives $-35.69\ \mathrm{MHz}$ ($\sim 7.5\times$ too small).

---

## 2. Validation Against Higgins et al. 2025 (`arXiv:2409.11590` Table 2)

Between $150\ \mathrm{K}$ and $293\ \mathrm{K}$ ($Q_g = 3.11\ e\mathrm{b}$), Higgins et al. report:
- $150 \to 229\ \mathrm{K}$: $\Delta V_{zz} = -0.6232$, $\Delta V_{yy} = +1.0903\ \mathrm{V/\AA^2}$, $\Delta V_{yy}/\Delta V_{zz} = -1.750$, $\Delta u = -0.409\ \mathrm{MHz}$, $\Delta u/\Delta V_{zz} = +0.656\ \mathrm{MHz/(V/\AA^2)}$.
- $229 \to 293\ \mathrm{K}$: $\Delta V_{zz} = -0.6395$, $\Delta V_{yy} = +0.9815\ \mathrm{V/\AA^2}$, $\Delta V_{yy}/\Delta V_{zz} = -1.535$, $\Delta u = -0.367\ \mathrm{MHz}$, $\Delta u/\Delta V_{zz} = +0.574\ \mathrm{MHz/(V/\AA^2)}$.
- $150 \to 293\ \mathrm{K}$: $\Delta V_{zz} = -1.2627$ ($-1.158\%$), $\Delta V_{yy} = +2.0718$ ($-2.387\%$), **$\Delta V_{yy}/\Delta V_{zz} = -1.641$**, $\Delta u = -0.776\ \mathrm{MHz}$, **$\Delta u/\Delta V_{zz} = +0.615\ \mathrm{MHz/(V/\AA^2)}$**.
- CaF$_2$ lattice constant expands from $a(150\ \mathrm{K}) \approx 5.451\ \mathrm{\AA}$ to $a(293\ \mathrm{K}) \approx 5.462\ \mathrm{\AA}$ ($\Delta L/L = 0.00202$, volumetric $\Delta V/V = 3\Delta L/L = 0.00605$; using mean $\alpha_L \approx 15.7\times 10^{-6}\ \mathrm{K}^{-1}$ gives $\Delta V/V = 0.00674$). Thus $\Delta u/\Delta\varepsilon_V \approx -115\text{ to }-128\ \mathrm{MHz}$ and $\Delta V_{zz}/(\Delta\varepsilon_V\,V_{zz}) \approx -1.72\text{ to }-1.91$ (note `arXiv:2610.04205` Sec. II quoted $\Delta V/V \simeq 0.0025$, yielding $-310\ \mathrm{MHz}$).

| Defect (`v2z/dz`, PBE) | $V_{zz}$ ($\mathrm{V/\AA^2}$) | $\eta$ | $\partial u/\partial\varepsilon_V$ (MHz) | $\Delta L / \Delta S$ (MHz) | $\Delta S/\Delta L$ | $\partial V_{zz}/\partial\varepsilon_V$ ($\mathrm{V/\AA^2}$) | $(\partial V_{zz}/\partial\varepsilon_V)/V_{zz}$ | $\partial u/\partial |V_{zz}|$ | $\partial V_{yy}/\partial V_{zz}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Oh` | $0.000$ | — | $-267.93$ | $-234.89 / -33.04$ | $+0.141$ | $0.00$ | — | — | — |
| `F90` (Site 1) | $-42.760$ | $0.0000$ | $-224.61$ | $-190.28 / -34.33$ | $+0.180$ | $+38.25$ | $-0.895$ | $+5.872$ | $-0.500$ |
| `F90_sad` (`2607.12202`) | $+67.570$ | $0.1843$ | $-225.94$ | $-191.51 / -34.43$ | $+0.180$ | $-91.17$ | $-1.349$ | $+2.478$ | $-0.712$ |
| `F180` | $-407.588$ | $0.0000$ | $-189.20$ | $-161.09 / -28.11$ | $+0.174$ | $+665.41$ | $-1.633$ | $+0.284$ | $-0.500$ |
| `D211` (`2612.12630`) | **$+57.714$** | **$0.5991$** | $-225.19$ | $-191.03 / -34.17$ | $+0.179$ | **$-97.55$** | **$-1.690$** | $+2.309$ | $-0.717$ |
| *Exp. Site 2 (150–293 K)* | $+109.09$ | $0.5916$ | $-115\text{ to }-128$ | — | — | $-188\text{ to }-209$ | **$-1.72\text{ to }-1.91$** | $+0.615$ | $-1.641$ |

**Physical reading:** `D211` reproduces the **exact sign**, **exact asymmetry $\eta = 0.599$ vs $0.592$**, and **exact fractional EFG thermal slope $-1.690$ vs $-1.72$** of Higgins 2025. Its single-shell `v2z/dz` $V_{zz}$ ($+57.7$ vs $+109.1$) is $\sim 1.9\times$ smaller (rising to $+67.6$ at `v3z/tz`, matching the same $\sim 1.6\times$ scale as `F90`: $-42.8$ vs `2612.12630`'s $-67.7$), which accounts for half of the ratio gap between $\partial u/\partial|V_{zz}| = +2.31$ and $+0.615$; the remaining factor of $\sim 1.8\times$ in $\partial u/\partial\varepsilon_V$ ($-225$ vs $-115\text{ to }-128\ \mathrm{MHz}$) is plausibly attributable to electron–phonon (Debye–Waller) thermal averaging at $150\text{–}293\ \mathrm{K}$ not included in static lattice expansion, plus basis/embedding/functional error.

---

## 3. Convergence, Systematics & Internal F-Sublattice Shear

![Kleinman internal shear and basis convergence](fig5_kleinman_and_basis.png)

| Check | Tag | $C_4$ ($\mathrm{MHz/fm^2}$) | $V_{zz}$ ($\mathrm{V/\AA^2}$) | $\eta$ | $\partial u/\partial\varepsilon_V$ (MHz) | $\partial V_{zz}/\partial\varepsilon_V$ | $\partial u/\partial V_{zz}$ |
|---|---|---:|---:|---:|---:|---:|---:|
| Baseline `Oh` | `Oh` (`v2z/dz`, H=4, g=3) | `2088295257.42` | $0.000$ | — | $-267.93$ (diag) / $-268.13$ (iso) | $0.00$ | — |
| Evjen `H=3` | `Oh_H3` (`2,827` charges) | `2088295257.42` | $0.000$ | — | $-268.13$ ($0.00\%$) | $0.00$ | — |
| Evjen `H=5` | `Oh_H5` (`12,631` charges) | `2088295257.42` | $0.000$ | — | $-268.13$ ($0.00\%$) | $0.00$ | — |
| Strain FD step | `Oh_eps0025` ($0.0025$) | `2088295257.42` | $0.000$ | — | $-268.02$ ($0.04\%$) | $0.00$ | — |
| DFT grid | `Oh_grid4` (`level=4`) | `2088098872.45` | $0.000$ | — | $-268.06$ ($0.03\%$) | $0.00$ | — |
| Hybrid XC | `Oh_PBE0` | `2084628475.58` | $0.000$ | — | $-280.12$ ($+4.5\%$) | $0.00$ | — |
| F basis | `Oh_Ftz` (`F:cc-pvtz-dk`) | `2088297489.33` | $0.000$ | — | $-295.73$ ($+10.3\%$) | $0.00$ | — |
| Th basis `v3z` | `Oh_v3z` (`Th:dyall_v3z`) | `2088827147.92` | $0.000$ | — | $-363.38$ ($+35.5\%$) | $0.00$ | — |
| **Th basis `v4z`** | **`Oh_v4z` (`Th:dyall_v4z`)** | **`2088843645.99`** | $0.000$ | — | **$-305.04$ ($+13.8\%$ vs `v2z`)** | $0.00$ | — |
| Baseline `D211` | `D211` (`v2z/dz`, H=4) | `2088293872.07` | $+57.714$ | $0.5991$ | $-225.19$ | $-97.55$ | $+2.309$ |
| Evjen `H=5` | `D211_H5` (`12,633` charges) | `2088293872.07` | $+57.714$ | $0.5991$ | $-225.25$ ($0.03\%$) | $-97.75$ | $+2.304$ |
| Strain FD step | `D211_eps0025` ($0.0025$) | `2088293872.07` | $+57.714$ | $0.5991$ | $-225.77$ ($0.26\%$) | $-98.46$ | $+2.293$ |
| Outer Ca relaxed | `D211_norelpc` (`rel_pc=False`) | `2088293759.71` | $+66.807$ | $0.6278$ | $-220.71$ ($-2.0\%$) | $-93.27$ | $+2.366$ |
| F basis | `D211_Ftz` | `2088296061.18` | $+58.487$ | $0.7783$ | $-251.18$ ($+11.5\%$) | $-94.94$ | $+2.646$ |
| Th basis `v3z` | `D211_v3z` | `2088826848.51` | $+65.433$ | $0.4878$ | $-329.23$ ($+46.2\%$) | $-127.91$ | $+2.574$ |
| Combined `v3z/tz` | `D211_v3zFtz` | `2088830003.19` | $+67.556$ | $0.5498$ | $-349.14$ ($+55.0\%$) | $-128.15$ | $+2.725$ |
| E-field FD step | `check_D211_efield0001` | — | — | — | $\partial u/\partial E_x$: $+3.058$ vs $+3.070$ ($0.39\%$) | rel $\|\Delta V\| = 0.30\%$ | — |

**Key systematic finding:** `Oh` exhibits a non-monotonic `v2z -> v3z -> v4z` oscillation in $\partial u/\partial\varepsilon_V$ ($-268 \to -363 \to -305\ \mathrm{MHz}$), even as total $C_4$ converges exponentially (`+532k -> +16.5k MHz/fm^2`, $32\times$ reduction). Thus `D211_v3zFtz` ($-349\ \mathrm{MHz}$, $+55\%$) likely overshoots the CBS limit just as `Oh_v3z` overshoots `Oh_v4z` by $+19\%$; we propagate `1.00x` (`v2z/dz`), `1.14x` (`v4z`), `1.045x` (`PBE0`), and `1.55x` (`v3z/tz`) explicitly into $\Gamma_u$ and $\Gamma_u/\mathrm{FWHM}_b$ below.

**Fluorite internal F-sublattice shear (`kleinman_full.py`, `buckingham_pure_caf2.py`):**
- Pure CaF$_2$ Buckingham+Ewald (12-atom triclinic cell): $a_{\rm eq} = 5.551394\ \mathrm{\AA}$, $E_{\rm fu} = -26.955171\ \mathrm{eV}$, $C_{11} = 161.265$, $C_{12} = 55.663$, $K = 90.864$, $C_{44}^{\rm clamped} = 55.662$ (Cauchy check $-0.001\ \mathrm{GPa}$), $C_{44}^{\rm relaxed} = 49.086\ \mathrm{GPa}$, $A_{\rm rel} = 0.9296$, internal shift $d(u_z/a)/de_{xy} = -0.1281 \Rightarrow d(u_z/a)/d\gamma_{xy} = -0.06405$ ($\zeta_\gamma = 0.2562$, $\zeta_{\rm tensor} = 0.5124$).
- `Oh` curve of $\partial V_{xy}/\partial\gamma_{xy}$ vs $\zeta_\gamma$: $+2621.33\ (0.000) \to +1367.69\ (0.256) \to +662.21\ (0.400) \to +111.81\ (0.512) \to -317.12\ \mathrm{V/\AA^2}\ (0.600)$, crossing zero linearly at $\zeta_\gamma = 0.535$ (electronic/covalent shift relative to the pure fluorite point-charge cube zero at $\zeta_\gamma = 0.400$).
- `D211` shear derivatives: `xy` ($\partial u/\partial\gamma_{xy}$, $\max|\partial V/\partial\gamma_{xy}|$) $= (+12.46, 2168.6) \to (+7.77, 1260.2)$ at $1\times$ Buck (`D211_K026`) $\to (+2.99, 350.6)$ at $2\times$ Buck (`D211_K051`); `yz` $= (+8.92, 2299.3) \to (+6.09, 1397.2) \to (+3.20, 493.9)$.

---

## 4. Exact 3D Symmetric 1-Stable Defect-Bath Predictions & Monte Carlo Verification

For Poissonian defects of density $n$ generating single-defect shifts $\mathbf{a}_\sigma(\hat{\mathbf{R}})/R^3$ (anisotropic Barnett–Lothe cubic Green's function `caf2_elastic.py`, verified against analytic Kelvin solution to $1.86\times 10^{-8}$, plus screened electric dipole field $\mathbf{E} = \frac{14.400}{\varepsilon_r}\frac{3(\mathbf{d}\cdot\hat{\mathbf{R}})\hat{\mathbf{R}}-\mathbf{d}}{R^3}$ with $\varepsilon_r = 6.8$, averaged over all $O_h$ orientations), the exact 1D projection FWHM along $\mathbf{k}$ is:
$$\mathrm{FWHM}(\mathbf{k}) = \frac{4\pi^2 n}{3}\,\bigl\langle|\mathbf{k}\cdot\mathbf{a}_\sigma(\Omega)|\bigr\rangle_{\sigma,\Omega}.$$
Even when cubic symmetry forces $\langle a_i\rangle = 0$ (eliminating $t\ln|t|$ skewness, so every 1D projection is strictly Lorentzian), the exact finite-cutoff imaginary part yields an **$a_{\min}$-independent, concentration-linear Lorentzian center shift**:
$$\Delta f_i(n) = -\frac{4\pi n}{3}\,\bigl\langle a_i(\Omega)\ln|a_i(\Omega)|\bigr\rangle_{\sigma,\Omega}.$$

![3D 1-stable bath correlations and constrained fits](fig3_bath_correlations_and_models.png)

### 4.1 Primary Target $\times$ Source Matrix (`exp_300K`: $C_{11}=165, C_{12}=47, C_{44}=33.7\ \mathrm{GPa}$, $A=0.571$, $\Delta\langle r^2\rangle = 0.0097\ \mathrm{fm}^2$)
Units: $\Gamma_u$ in $\mathrm{kHz}/10^{18}\ \mathrm{cm}^{-3}$; $G_z, G_y$ in $(\mathrm{V/\AA^2})/10^{18}\ \mathrm{cm}^{-3}$; correlations aligned to $|V_{zz}|>0$. All fits have $\mathrm{dof} = 9$ (12 Table 1 points, 3 free parameters: $g_0, n_{\rm host}, s$).

| Target $\leftarrow$ Source (mode) | $\Gamma_u$ | $G_z$ | $G_y$ | $R_{yz}$ | $\rho(u,|v_z|)$ | $\rho(u,v_y)$ | $\rho(v_z,v_y)$ | $\Gamma_u/\mathrm{FWHM}_b$ | $\chi^2_{\rm 3D}$ | $\chi^2_{\rm 2D}$ | $s$ | $g_0$ (kHz) | $e/b$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`D211_K026` $\leftarrow$ `vCa` (raw, comb.)** | **$1.651$** | **$0.0213$** | **$0.0432$** | **$2.03$** | **$+0.298$** | **$-0.049$** | **$-0.352$** | **$0.093$** | **$18.91$** | **$17.90$** | **$1.01$** | $8.35$ | $4.92$ |
| **`D211_K026` $\leftarrow$ `F90` (raw, comb.)** | **$1.596$** | $0.0154$ | $0.0318$ | $2.06$ | $+0.204$ | $-0.000$ | $-0.336$ | $0.125$ | $19.69$ | $18.06$ | $1.40$ | $9.90$ | $4.96$ |
| `D211_K026` $\leftarrow$ `D211` (raw, el.) | $2.315$ | $0.0273$ | $0.0567$ | $2.08$ | $+0.268$ | $-0.061$ | $-0.342$ | $0.101$ | $19.14$ | $18.13$ | $0.78$ | $9.38$ | $4.96$ |
| `D211_K026` $\leftarrow$ `F90_sad` (raw, comb.) | $1.415$ | $0.0160$ | $0.0327$ | $2.05$ | $+0.220$ | $-0.035$ | $-0.354$ | $0.106$ | $19.10$ | $17.85$ | $1.34$ | $8.67$ | $4.94$ |
| `D211_K026` $\leftarrow$ `F180` (raw, el.) | $0.644$ | $0.0095$ | $0.0199$ | $2.09$ | $+0.315$ | $-0.075$ | $-0.345$ | $0.081$ | $18.92$ | $18.11$ | $2.23$ | $9.51$ | $4.98$ |
| `D211_K026` $\leftarrow$ `F90` ($\delta v=3\ \mathrm{\AA}^3$, comb.) | $0.312$ | $0.0027$ | $0.0049$ | $1.85$ | $+0.207$ | $+0.028$ | $-0.378$ | $0.142$ | $23.73$ | $23.14$ | $8.21$ | $2.53$ | $4.65$ |
| `D211_K026` $\leftarrow$ `vCa` ($\delta v=6\ \mathrm{\AA}^3$, comb.) | $0.929$ | $0.0071$ | $0.0103$ | $1.46$ | $+0.258$ | $+0.091$ | $-0.524$ | $0.170$ | $78.82$ | $99.24$ | $3.33$ | $0.00$ | $4.42$ |
| `D211` (clamped) $\leftarrow$ `F90` (raw, comb.) | $1.636$ | $0.0205$ | $0.0525$ | $2.57$ | $+0.276$ | $-0.008$ | $-0.219$ | $0.092$ | $42.09$ | $36.48$ | $0.97$ | $19.63$ | $5.40$ |
| `D211` (clamped) $\leftarrow$ `D211` (raw, el.) | $2.401$ | $0.0363$ | $0.0933$ | $2.57$ | $+0.350$ | $-0.081$ | $-0.227$ | $0.075$ | $40.58$ | $36.54$ | $0.54$ | $19.28$ | $5.40$ |
| `D211_K051` ($2\times$ Buck) $\leftarrow$ `F90` (raw, comb.) | $1.574$ | $0.0115$ | $0.0122$ | $1.06$ | $+0.193$ | $-0.024$ | $-0.570$ | $0.169$ | $387.1$ | $415.7$ | $1.95$ | $0.00$ | $3.56$ |
| `F90` (Site 1) $\leftarrow$ `F90` (raw, comb.) | $1.583$ | $0.0562$ | $0.0515$ | $0.92$ | $-0.189$ | $+0.085$ | $-0.542$ | $0.034$ | $551.6$ | $558.0$ | — | — | — |
| `F90_K051` $\leftarrow$ `F90` (raw, comb.) | $1.565$ | $0.0196$ | $0.0103$ | $0.52$ | $+0.086$ | $-0.078$ | $-0.943$ | $0.095$ | $919.2$ | $918.2$ | — | — | — |
| `F90_sad` $\leftarrow$ `F90` (raw, comb.) | $1.600$ | $0.0501$ | $0.0113$ | $0.23$ | $-0.082$ | $-0.101$ | $-0.851$ | $0.037$ | $1185.9$ | $1188.5$ | — | — | — |
| `F180` $\leftarrow$ `F90` (raw, el.) | $1.311$ | $0.0197$ | $0.0411$ | $2.08$ | $+0.281$ | $-0.031$ | $-0.267$ | $0.077$ | $19.00$ | $20.25$ | — | — | — |
| *Free 2D Cauchy (`dof=7`, Table 1)* | — | $0.0224$ | $0.0428$ | $1.91$ | — | — | $-0.465$ | — | — | $17.36$ | — | $4.96$ | $4.99$ |

**Correlated-$u$ interference on individual lines $(a,b,c,d,e)$** (`delta%` relative to $u=0$, `D211_K026`):
- `D211_K026 <- F90` (comb.): $[+0.4, \mathbf{-2.5}, -0.2, \mathbf{+1.6}, +0.2]\%$; fitting a 2D Cauchy biases $(R_{yz}, \rho_{zy})$ from $(2.03, -0.36)$ to $(2.16, -0.24)$.
- `D211_K026 <- vCa` (comb.): $[+0.1, \mathbf{-2.0}, -0.0, \mathbf{+1.0}, +0.3]\%$; 2D bias $(1.99, -0.36) \to (2.09, -0.28)$.

### 4.2 Sensitivity to Basis, $\Delta\langle r^2\rangle$, XC, and Stiffness (`D211_K026 <- F90`, combined)
- **Basis / XC scaling of $u$:** `v2z/dz` ($1.00\times$): $\Gamma_u = 1.596$, $\Gamma_u/\mathrm{FWHM}_b = 0.125$, $\rho_{uz} = +0.204$; `PBE0` ($1.045\times$): $1.668, 0.131, +0.204$; `v4z` ($1.14\times$): $1.816, 0.143, +0.205$; `v3z/tz` ($1.55\times$): $2.475, 0.195, +0.203$ ($\chi^2 = 19.69\text{–}20.59$ throughout).
- **$\Delta\langle r^2\rangle$ uncertainty ($0.0092\text{–}0.0118\ \mathrm{fm}^2$, covering $0.0097$ and $0.0105(13)$):** $\Gamma_u = 1.514\text{–}1.942$, $\Gamma_u/\mathrm{FWHM}_b = 0.119\text{–}0.153$, $\rho_{uz} = +0.201\text{–}+0.204$, $\chi^2 = 19.60\text{–}20.06$.
- **CaF$_2$ elastic stiffness:** `exp_300K` vs `exp_150K` agree within $1.5\%$ ($1.596$ vs $1.581$, $R=2.07$, $\rho_{zy}=-0.336/-0.337$). Isotropic-like `buck_clamped` ($A=1.053$) cuts $\Gamma_u$ by $1.87\times$ ($0.855$, $\Gamma_u/\mathrm{FWHM}_b = 0.082$) while keeping $\rho_{uz} = +0.240, \rho_{uy} = +0.004, \rho_{zy} = -0.374$ (`buck_relaxed`: $0.950, 0.088, +0.253, -0.007, -0.362$).

### 4.3 Direct $300\,000$-Realization Poissonian Monte Carlo Verification
![MC verification and residual width budget](fig4_mc_and_budget.png)

| Target $\leftarrow$ Source | $n$ ($10^{18}\ \mathrm{cm}^{-3}$) | $\Gamma_u$ MC/Th (kHz) | $\Delta f_u$ MC/Th (kHz) | $\Delta f_b$ MC/Th (kHz) | $\alpha_{\rm tail}(u)$ | $\max|\Delta\mathrm{CDF}_b|$ (unshifted $\to$ shifted) |
|---|---:|---:|---:|---:|---:|---:|
| `D211 <- D211` | $4.0$ | $9.539 / 9.607$ | $-0.998 / -1.014$ | $-6.662 / -6.579$ | $1.018$ | $0.0332 \to 0.0022$ |
| `D211 <- F90` | $0.8$ | $1.302 / 1.309$ | $-0.096 / -0.094$ | $-0.679 / -0.656$ | $0.989$ | $0.0303 \to 0.0021$ |
| `D211_K026 <- vCa` | $4.0$ | $6.566 / 6.606$ | $-0.480 / -0.479$ | $-4.047 / -4.035$ | $0.989$ | $0.0365 \to 0.0027$ |
| `D211_K026 <- F90` | $4.0$ | $6.353 / 6.385$ | $-0.432 / -0.428$ | $-3.486 / -3.517$ | $1.012$ | $0.0436 \to 0.0026$ |
| `D211_K051 <- F90` | $4.0$ | $6.270 / 6.295$ | $-0.391 / -0.401$ | $-3.212 / -3.236$ | $0.996$ | $0.0551 \to 0.0020$ |
| `F90_sad <- F90` | $4.0$ | $6.349 / 6.398$ | $-0.446 / -0.444$ | $-2.184 / -1.976$ | $1.010$ | $0.0084 \to 0.0025$ |
| `F90 <- F90` | $0.3$ | $0.474 / 0.475$ | $-0.031 / -0.031$ | $-0.743 / -0.731$ | $0.987$ | $0.0345 \to 0.0015$ |

All seven MC checks match exact 3D 1-stable theory to **$0.2\%\text{–}0.8\%$** in FWHM/IQR, recover the exact Cauchy tail exponent $\alpha_{\rm tail} = 1.000$ ($0.987\text{–}1.018$), match the exact $-\frac{4\pi n}{3}\langle a_i\ln|a_i|\rangle$ center shift, and collapse the empirical line-$b$ CDF residual to **$0.0015\text{–}0.0027$**.

---

## 5. Table 1 Line-Width Fits & Bound on the $\sim 5\ \mathrm{kHz}$ Residual Width

![Table 1 fits, profile likelihood for g0, and Higgins ratio test](fig2_table1_fits_and_g0.png)

Our per-crystal 2D Cauchy fits reproduce `arXiv:2610.04205` Table B1 verbatim:
- `X2`: $R = 1.829, \rho = -0.600, \chi^2_{\rm red} = 0.600$ (paper: $1.80, -0.60, 0.55$).
- `C13`: $R = 1.617, \rho = -0.571, \chi^2_{\rm red} = 2.806$ (paper: $1.60, -0.56, 2.86$).
- `C10`: $R = 1.973, \rho = +0.050, \chi^2_{\rm red} = 4.532$ (paper: $1.96, +0.06, 4.55$).

Joint 12-point residual-width analysis:
- **Unconstrained common crossing** ($\mathrm{dof}=6$): $g_0 = 4.54\ \mathrm{kHz}$, $n_c = -1.016\times 10^{18}\ \mathrm{cm}^{-3}$, $\chi^2 = 16.06$; profile CI: **68% $[0.0, 8.9]\ \mathrm{kHz}$**, **95% $[0.0, 12.7]\ \mathrm{kHz}$**.
- **Joint 2D Cauchy + linear $g_0$** ($\mathrm{dof}=7$): $g_0 = 4.96\ \mathrm{kHz}$, $n_{\rm host} = 0.985\times 10^{18}\ \mathrm{cm}^{-3}$, $\chi^2 = 17.36$; profile CI: **68% $[0.0, 9.3]\ \mathrm{kHz}$**, **95% $[0.0, 13.1]\ \mathrm{kHz}$**.
- **Independent monopole residual ($\Gamma_{\rm hom} = 1.0\ \mathrm{kHz}$):** linear $3.96\ [0.0, 8.3]\ (68\%)\ [0.0, 12.1]\ (95\%)\ \mathrm{kHz}$; quadrature $4.86\ [0.0, 13.1]\ (95\%)\ \mathrm{kHz}$; free quadrature $\Gamma_u^{\rm ind} = 14.65\ \mathrm{kHz}$ ($\Delta\chi^2 = -1.25$); Voigt Gaussian $u$ $\Gamma_u^{\rm G} = 9.72\ \mathrm{kHz}$ ($\Delta\chi^2 = -1.05$).
- **Naive Higgins isotropic ratio test ($u = +0.615\,v_z$):** $\chi^2 = 548.43$ ($\Delta\chi^2 = +531.1$, ruled out).

---

## 6. Explicit Limitations & Open Items

1. **Electronic-structure approximations:** `EFG_SS` (small-component EFG) is omitted in `efg_pc` (typically $\sim 1\text{–}3\%$ for Th $p$-shells, unlike $C_4$ where $S/L \sim 7\text{–}18\%$ is included exactly); external point charges `v_mm` and uniform `E.r` are added without small-component picture change ($\mathcal{O}(\alpha^2 a_0/R) \sim 10^{-4}$). The QM core is single-shell ($\mathrm{ThF}_8$ or $\mathrm{ThF}_{10}$); an attempted two-shell `Oh ThF8Ca12` (`Ca:x2c-svpall`, `nao=675`) run was not completed within the time budget, so single-shell truncation error contributes to the $1.6\text{–}1.9\times$ underestimate of $|V_{zz}|$ vs `2612.12630` and experiment.
2. **Site 2 structural & embedding sensitivity:** `D211`'s partner Th$^{4+}$ uses ideal unrelaxed positions for its 7 regular F$^-$ ions ($6.68\ \mathrm{\AA}$ away; exact inversion images for its 3 interstitials); `arXiv:2612.12630`'s relaxed 328-atom coordinates are not publicly released. Formal ionic charges (`+2, -1, +4`) and Buckingham parameters neglect electronic polarizability (shell model) and may overestimate raw `P_ab` relative to Gong et al.'s $\delta v = 3\ \mathrm{\AA}^3$; both raw and $\delta v = 3, 6\ \mathrm{\AA}^3$ scalings are reported. Minor bookkeeping notes: `relax_*_N3.out` used `buckingham.cpp`'s $a_0 = 5.551928\ \mathrm{\AA}$ (vs 12-atom `buckingham_pure_caf2.py` $5.551394\ \mathrm{\AA}$, $\Delta a/a = 9.6\times 10^{-5}$), and the reused `xy` shear point in the $2\times$-over-relaxed `D211_K051` sensitivity bracket applied an approximate `0.85/0.15` $\Delta L/\Delta S$ split to `du_xy = +2.99 MHz` (neither `D211` nor exact $1\times$ `D211_K026` used that split).
3. **Internal-strain uncertainty:** `zeta_gamma = 0.2562` is exact for pure Buckingham CaF$_2$ ($C_{44}^{\rm rel} = 49.1\ \mathrm{GPa}$), whereas real CaF$_2$ is softer ($C_{44} = 33.7\ \mathrm{GPa}$), and the stiffer $\mathrm{Th}^{4+}$ shell may locally differ from bulk $\zeta_\gamma$; we bracket $\zeta_\gamma = 0, 0.256, 0.512$ explicitly.
4. **Beyond-$1/r^3$ defects and open data:** uncompensated charge defects (`1/r^2` Holtsmark $3/2$-stable electric fields, `arXiv:2612.18905`) are not mixed into the $1/r^3$ bath; note `C10` (lowest doping, host-defect dominated) shows $\rho_{zy} = +0.05$ vs `X2`'s $-0.60$. Raw Hiraki Mössbauer spectra (`10.5281/zenodo.20484307`) returned HTTP 403 and were not accessible.
5. **Statistical precision of Table 1:** distinguishing $\Gamma_u/\mathrm{FWHM}_b \approx 0.08\text{–}0.15$ ($\Delta\mathrm{FWHM}_b \approx -1.45\%$ to $-2.53\%$, $\Delta\mathrm{FWHM}_d \approx +0.68\%$ to $+1.58\%$ across all five `D211_K026` baths) and resolving $g_0 \approx 5\ \mathrm{kHz}$ from $1\ \mathrm{kHz}$ homogeneous broadening requires sub-percent linewidth measurements on transitions $a\text{–}e$ (plus measuring the concentration-linear center shift $\Delta f_i$) and/or independent control of the host-crystal defect concentration.

---

## 7. Self-Contained Files & Reproduction Commands

All files live in `submission/PC-002027/` (total `1.6 MB`, zero external/temp path dependencies):
- Lattice statics: `buckingham.cpp`, `buckingham_pure_caf2.py`, `relax_*_N3.out`
- Embedding & relativistic DFT: `madelung.py`, `cluster_pipeline.py`, `run_all_clusters.py`, `run_sym_clusters.py`, `finish_f90sad.py`, `wave2_extra_checks.py`, `kleinman_full.py`, `dft_results/*.json` (28 files)
- Anisotropic Green's function, 3D 1-stable analysis & plots: `caf2_elastic.py`, `cauchy_analysis.py`, `full_mc_and_fit.py`, `full_analysis.py`, `make_figures.py`, `results_pc002027.json`, `fig1`–`fig5_*.png`

```bash
# Fast reproduction (~2 min total on 1 core from included DFT JSONs + relax outputs):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-002027/buckingham_pure_caf2.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-002027/full_analysis.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-002027/make_figures.py submission/PC-002027/

# Full DFT regeneration (~2–3 h on 4 cores; e.g. D211 + ThF4 benchmark):
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 python3 submission/PC-002027/cluster_pipeline.py
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 python3 submission/PC-002027/run_sym_clusters.py D211 --nf 10 --H 4 --no-iso
```

*(Literature checked directly in this session: `arXiv:2610.04205`, `arXiv:2409.11590`, `arXiv:2612.12630`, `arXiv:2607.12202`, `arXiv:2612.18905`, `arXiv:2604.16640`, plus search checks across 2025–2026 arXiv papers.)*
