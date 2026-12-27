# PC-006381: Light- and Strange-Quark-Mass Response of $^{87}\text{Rb}$ and $^{133}\text{Cs}$ Nuclear $g$ Factors

## Executive Summary & Verdict (`partial`)

We compute the logarithmic derivatives $K_q = \partial \ln g / \partial \ln X_q$ (at fixed $X_s$), $K_s = \partial \ln g / \partial \ln X_s$ (at fixed $X_q$), and their sum $K_q + K_s$ (for $X_s \propto X_q$) at the physical point (with $\alpha$ held fixed), where $X_q = m_q/\Lambda_{\rm QCD}$, $m_q = (m_u+m_d)/2$, $X_s = m_s/\Lambda_{\rm QCD}$, and $g = \mu/(I\mu_N)$, for $^{87}\text{Rb}$ ($Z=37, N=50$, $I^\pi = 3/2^-$, valence proton $1p_{3/2}$, $\mu_{\rm exp} = +2.75182\,\mu_N$) and $^{133}\text{Cs}$ ($Z=55, N=78$, $I^\pi = 7/2^+$, valence proton $0g_{7/2}$, $\mu_{\rm exp} = +2.582025\,\mu_N$).

Our calculation combines, within a single finite-difference pipeline:
1. Modern lattice-QCD / covariant B$\chi$PT quark-mass derivatives of $\mu_p, \mu_n, M_N, g_A, F_\pi, m_\pi, m_\rho$ (`nucleon_inputs.py`),
2. Coupled proton–neutron M1 QRPA core spin polarization with chiral-EFT Landau–Migdal parameters ($g=0.19, g'=0.72$, Holt–Kaiser–Weise 2013 [`arXiv:1304.6350`]), finite-range SRC-regulated $\pi$ and $\rho$ central kernels with Fierz/Pauli-verified nuclear-matter Fock shifts, BCS pairing with odd-proton blocking, and $\Delta(1232)$-hole isobar quenching (`m1_rpa.py`),
3. Exact Racah/Legendre closed-core exchange leading-order one-pion-exchange (LO OPE) two-body currents (intrinsic + center-of-mass Sachs) plus the central Yukawa piece of the N$^3$LO $\Delta$-isobar tree current (`racah_2bc.py`, including the $1\leftrightarrow 2$ factor of 2 on $d_{21}'$), benchmarked directly against the 12 near-doubly-magic nuclei ($A=17$–$209$) of Miyagi et al. (2024) [`arXiv:2311.14383`], and
4. Correlated antithetic Monte Carlo uncertainty propagation ($N_{\rm MC} = 50000$, `compute_K_coefficients.py`) covering hadronic, nucleon, spin-orbit, nuclear-radius, full-envelope radius-scaling-prescription, regulator, pairing-gap and decoupled BCS occupation-rearrangement, $\Delta$-hole $g'_{N\Delta}$, N$^3$LO 2BC, and VS-IMSRG-calibrated $2p$-$2h$ tensor/2BC-dressing systematics.

**Primary results (running nuclear magneton $\mu_N = e\hbar / [2 M_N(X_q, X_s) c]$, primary model `M1_cal_R0` with homothetic fixed-$\Delta\epsilon_{\rm ls}$ radius scaling, $N_{\rm MC}=50000$ antithetic draws; full-envelope `sys_R_prescr` and decoupled `sys_bcs_rearr` included):**

| Observable | Running $\mu_N$ (primary) | 68% CI | Fixed $\mu_N^{\rm phys}$ ($K^{\rm fix} = K^{\rm run} - K_N$) | FT2006 (A / B / C, fixed) | Dinh 2009 ($k = k_\mu + k_{hq}$) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $^{87}\text{Rb}$ $K_q$ | $+0.080 \pm 0.108$ | $[-0.028, +0.188]$ | $+0.027 \pm 0.108$ | $-0.074 / -0.046 / -0.016^*$ | $-0.019^*$ |
| $^{87}\text{Rb}$ $K_s$ | $+0.015 \pm 0.041$ | $[-0.025, +0.056]$ | $-0.015 \pm 0.042$ | — $/ -0.010 /$ — | — |
| $^{87}\text{Rb}$ $K_q + K_s$ | $+0.095 \pm 0.115$ | $[-0.020, +0.211]$ | $+0.012 \pm 0.116$ | $-0.074 / -0.056 / -0.016$ | $-0.019$ |
| $^{133}\text{Cs}$ $K_q$ | $-0.049 \pm 0.095$ | $[-0.144, +0.046]$ | $-0.102 \pm 0.095$ | $+0.127 / +0.036 / +0.009^*$ | $+0.002^*$ |
| $^{133}\text{Cs}$ $K_s$ | $-0.014 \pm 0.051$ | $[-0.065, +0.037]$ | $-0.044 \pm 0.052$ | — $/ +0.008 /$ — | — |
| $^{133}\text{Cs}$ $K_q + K_s$ | $-0.063 \pm 0.110$ | $[-0.173, +0.048]$ | $-0.146 \pm 0.111$ | $+0.127 / +0.044 / +0.009$ | $+0.002$ |
| $K_q(^{87}\text{Rb}) - K_q(^{133}\text{Cs})$ | $+0.129 \pm 0.191$ | $[-0.062, +0.320]$ | $+0.129 \pm 0.191$ | $-0.201 / -0.082 / -0.025^*$ | $-0.021^*$ |
| $(K_q+K_s)(^{87}\text{Rb}) - (K_q+K_s)(^{133}\text{Cs})$ | $+0.158 \pm 0.209$ | $[-0.053, +0.369]$ | $+0.158 \pm 0.209$ | $-0.201 / -0.100 / -0.025$ | $-0.021$ |

*$^*$In FT2006 (`nucl-th/0601050` Table III) and Dinh 2009 (`arXiv:0903.2090` Table II), Method A/C values combine $K_q + K_s$ assuming $X_s \propto X_q$. Under the alternative radius-scaling prescriptions (Table 3), `M_R_aws_V0fix2` (fixed $a, V_0, V_{\rm so}\propto R^2$) gives $K_q^{\rm run} = +0.002 / +0.000$ ($\Delta K_q = +0.002$), and `M_R_hom_Vso2` ($\Delta\epsilon_{\rm ls}\propto R^{-2}$) gives $-0.006 / -0.021$ ($\Delta K_q = +0.015$). Quoting instead the midpoint between `M1_cal_R0` and `M_R_aws_V0fix2` with the half-difference (including the multiplicative $\delta J_R \delta K_R^q$ cross-term and BCS rearrangement; Section 6) yields $K_q^{\rm run} = +0.041 \pm 0.065$ ($^{87}\text{Rb}$), $-0.024 \pm 0.080$ ($^{133}\text{Cs}$), $\Delta K_q = +0.065 \pm 0.132$, and $\Delta(K_q+K_s) = +0.095 \pm 0.156$.*

**Why verdict is `partial`:** All 7 modern nucleon-input schemes yield a total spread of only $0.020$–$0.024$ (half-spread $\approx \pm 0.012$) on $K_q^{\rm run}$. However, the full $1\sigma$ uncertainty budget including nuclear many-body, radius-scaling, and BCS-rearrangement systematics ($\pm 0.108$ for $^{87}\text{Rb}$, $\pm 0.095$ for $^{133}\text{Cs}$, $\pm 0.191$ for $\Delta K_q$, $\pm 0.209$ for $\Delta(K_q+K_s)$) is **not** smaller than the prior FT2006 A–B–C model spread ($0.058$ for $^{87}\text{Rb}$, $0.118$ for $^{133}\text{Cs}$, $0.176$ for Rb/Cs). Most strikingly, even the **signs** of $K_q(^{87}\text{Rb})$, $K_q(^{133}\text{Cs})$, and $K_q(^{87}\text{Rb}) - K_q(^{133}\text{Cs})$ are unresolved within $1\sigma$ because they depend on how the ratio $V_{\rm ph}/\Delta\epsilon_{\rm ls}$ varies with nuclear radius $R(X_q)$ (holding $\Delta\epsilon_{\rm ls}$ fixed gives $K_q^{\rm run} = +0.080 / -0.049$, whereas $\Delta\epsilon_{\rm ls}\propto R^{-2}$ cancels the $R^{-2}$ dilution of $V_{\rm ph}$ and gives $-0.006 / -0.021$), together with $2p$-$2h$ tensor/2BC dressing in $^{133}\text{Cs}$ (`M2_imsrg_cal_R0` shifts $K_q$ from $-0.049$ to $+0.003$) and BCS occupation rearrangement across the $85.65\,\text{keV}$ WS $0g_{7/2}$–$1d_{5/2}$ doublet in $^{133}\text{Cs}$ (freeing $v_k^2$ while retaining the primary radius scaling shifts `M1_cal_R0` $K_q(^{133}\text{Cs})$ by $+0.042$ to $-0.007$ at $\Delta_{\rm emp}$ and to $+0.093$ at $0.3\Delta_{\rm emp}$ without retuning $g'$, whereas freeing $v_k^2$ under the two alternative radius prescriptions produces opposite-sign shifts of $-0.069$ and $-0.042$). Full *ab initio* open-shell calculations of $^{133}\text{Cs}$ and $^{87}\text{Rb}$ with $m_q$-varied chiral NN+3N forces, consistent N$^3$LO 2BC, heavy-nucleus $K_R^q$ and $K_{\rm so}^q$, and $N_f=2+1+1$ strange-quark-mass lattice derivatives of $\mu_{p,n}$ remain open.

---

## 1. Literature Triage & Three Key Findings from Existing Papers

We inspected the primary arXiv sources (including the 2025 *Living Rev. Relativ.* update, `arXiv:2410.07281`). No 2011–2026 publication resolves PC-006381 with consistent chiral 2BC, modern lattice-QCD nucleon derivatives, and nuclear core polarization: `arXiv:2410.07281` (lines 1971–2015, 2073–2074) still adopts Flambaum & Tedesco (2006) (`nucl-th/0601050`) and Dinh et al. (2009) (`arXiv:0903.2090`) ($K_{\rm Cs}^q = 0.002, K_{\rm Rb}^q = -0.019$), while citing Luo, Olive, & Uzan (2011) (`arXiv:1107.4154`) for the unresolved model dependence.

Three concrete issues in the prior literature were verified directly from the primary sources:

1. **Fixed- vs. running-magneton convention mismatch (`+K_N^q = +0.0530(75)`, `+K_N^s = +0.0305(99)`):**
   - Boinepalli et al. (2006) (`hep-lat/0604022`, lines 1368–1373) state explicitly that Adelaide lattice form factors are multiplied by $m_N/m_B$ *"in this way the form factors are presented in terms of a constant unit; i.e. the nuclear magneton."* Thus FLTY (2004) (`hep-ph/0402098`) values $\kappa_{p,q}^{\rm fix} = -0.087$, $\kappa_{n,q}^{\rm fix} = -0.118$ are in **constant** magneton units $e\hbar/(2 m_p^{\rm phys} c)$.
   - By contrast, atomic clock parameterizations write $\nu_{\rm hf} \propto g_N (m_e/m_p)$ with **running** $\mu_N(X_q, X_s) = e\hbar/(2 m_p(X_q, X_s) c)$, keeping the proton orbital $g_l^p = 1$ constant — matching Mainz/CLS (2024) (`arXiv:2309.06590`, `content/setup.tex` lines 17 & 27), where $G_M(0) = F_1(0) + F_2(0)$ uses the ensemble's running $m_N(M_\pi)$.
   - Converting fixed $\to$ running adds $+K_N^q = +\sigma_{\pi N}/M_N$ and $+K_N^s = +\sigma_s/M_N$. Once converted, four independent determinations converge closely on $\kappa_{p,q}^{\rm run} \approx -0.035$ (Table 1). Furthermore, `nucl-th/0601050` (`mu20.tex` lines 1057, 1063, 1075) and `arXiv:2410.07281` (Eq. `e.dinhK2`, lines 2012–2015) subtract $-0.048$ from fixed-magneton $K_{\rm Cs}^q$ when replacing $m_e/m_p \to m_e/\Lambda_{\rm QCD}$, double-counting $K_N^q$. The clock differences $K_q(^{87}\text{Rb}) - K_q(^{133}\text{Cs})$ and $(K_q+K_s)(^{87}\text{Rb}) - (K_q+K_s)(^{133}\text{Cs})$ are strictly invariant between conventions.
   - Note also `arXiv:2309.06590` (`content/setup.tex` line 40) uses CLS ensembles on $\mathrm{tr}\,M_q = 2 m_l + m_s = \text{const.}$, so $\partial\ln\mu/\partial\ln m_q|_{\mathrm{tr}M} = K_q - (2 m_q/m_s) K_s \approx K_q - 0.0735\,K_s$, which we apply explicitly when forming our central $\kappa_{p,n}^{q,\rm run}$.

2. **Quadratic-vs.-linear residual-interaction assumption in FT2006:**
   - `nucl-th/0601050` (`mu20.tex` lines 695, 795) estimates the core-polarization mixing fraction as $b \sim (\langle o|V_{ss}|k\rangle / (E_o - E_k))^2$, yielding $\partial \ln b / \partial \ln V_{ss} = +2.00$. In Arima–Horie / M1 RPA linear response, the induced spin $\delta\langle s_z^n\rangle$ is **linear** in $V_{\rm ph}/\Delta\epsilon_{\rm ls}$ and **screened** by $(D + 2V)^{-1}$. Directly differentiating our coupled p-n M1 QRPA (`m1_rpa.py`, aligned `(80, 13.5)` grid, exact `uv_m` and radial overlap `rad_ov`) gives $\partial \ln|\delta\langle s_z^n\rangle|/\partial \ln(g, g', V_{ss}) = (-0.4768, +0.9158, +0.4390)$ for $^{87}\text{Rb}$ and $(-0.6109, +1.5317, +0.9208)$ for $^{133}\text{Cs}$ — a factor of $2.2$–$4.6\times$ smaller than FT2006's $+2.00$ when scaling $V_{ss}$ uniformly.

3. **Dominance of two-body meson-exchange currents in $^{133}\text{Cs}$:**
   - FT2006 (`nucl-th/0601050` line 378) neglects exchange currents and attributes the entire $^{133}\text{Cs}$ shift $\mu_{\rm exp} - \mu_{\rm Schmidt} = +2.582 - 1.717 = +0.865\,\mu_N$ to core polarization ($\langle s_z^n\rangle = -0.103$). In reality, our bare Woods–Saxon LO OPE 2BC already yields $+0.332\,\mu_N$ ($+0.274\,\mu_N$ at $R_{\rm reg}=1.0\,\text{fm}$) in $^{133}\text{Cs}$ (dominated by the center-of-mass Sachs term $+0.335\,\mu_N$, intrinsic $-0.003\,\mu_N$), matching Miyagi et al. (2024) (`arXiv:2311.14383` Table I), where VS-IMSRG(2) gives $\mu_{\rm 2B} = +0.545\,\mu_N$ in $^{133}\text{Sb}$ ($0g_{7/2}$). Thus $\sim 40$–$65\%$ of the $^{133}\text{Cs}$ deviation comes from 2BC, whose quark-mass derivative enters directly through $m_\pi, F_\pi, g_A, M_N$.

---

## 2. Nucleon & Hadronic Quark-Mass Derivatives (`nucleon_inputs.py`)

From the primary literature (`nucleon_inputs.json`):
- **Sigma terms & nucleon mass:** Midpoint of Agadjanov et al. (2023) [`arXiv:2303.08741`] ($\sigma_{\pi N} = 43.7(1.2)(3.4)\,\text{MeV}$, $\sigma_s = 28.6(6.2)(7.0)\,\text{MeV}$) and Hoferichter et al. (2023) [`arXiv:2305.07045`] ($\sigma_{\pi N} = 59.0(3.5)\,\text{MeV}$, shifted to the lattice isospin-symmetric limit $55.9(3.5)\,\text{MeV}$) gives $K_N^q = +0.0530 \pm 0.0075$ and $K_N^s = +0.0305 \pm 0.0099$.
- **Meson masses & $F_\pi$:** From Berengut et al. (2013) [`arXiv:1301.1738`] Table `tab:Kestimates`: $K_\pi^q = 0.494 \pm 0.013$, $K_\pi^s = 0.00 \pm 0.05$, $K_{F_\pi}^q = 0.060 \pm 0.015$ (spanning Berengut $0.048(12)$ and NLO ChPT $0.065$), $K_{F_\pi}^s = 0.00 \pm 0.06$, $K_\rho^q = 0.058 \pm 0.010$ (note: `compute_K_coefficients.py` widens the error from `1301.1738`'s $0.002$ to $0.010$ for scheme spread), $K_\rho^s = 0.02 \pm 0.04$.
- **Axial coupling $g_A$:** Fitting the 16-ensemble CalLat (2018) table [`arXiv:1805.12130`]: linear-$\epsilon$ gives $K_{g_A}^q = -0.0149 \pm 0.0025$ ($\chi^2/\text{dof}=0.89$), quadratic-$\epsilon^2$ gives $-0.0073 \pm 0.0012$ ($1.02$), poly gives $-0.0327 \pm 0.0136$ ($0.81$). We adopt $K_{g_A}^q = -0.0149 \pm 0.015$, $K_{g_A}^s = 0.00 \pm 0.05$.
- **$\Delta(1232)$ mass:** Taking $\sigma_{\pi\Delta} \approx \sigma_{\pi N}$ gives $K_\Delta^q = 0.041 \pm 0.015$, $K_\Delta^s = 0.025 \pm 0.015$ (so $K_{M_\Delta - M_N}^q \approx 0.00 \pm 0.05$).
- **Nuclear-medium derivatives:** From Flambaum & Wiringa (2009) [`arXiv:0807.4943`]: Table `tab:deltar` gives $K_r^q = 0.20$ ($^4\text{He}$) to $0.34$ ($^3\text{H}$), average $0.30$; we adopt $K_R^q = +0.25 \pm 0.15$, $K_R^s = 0.00 \pm 0.05$. Sec. III/V gives $K_{\rm so}^q = -0.22$ ($^5\text{He}\; -0.27$, $^7\text{He}\; -0.16$, $^9\text{Be}\; -0.22$, Walecka $-0.20$); we adopt $K_{V_{\rm so}}^q = -0.22 \pm 0.11$, $K_{V_{\rm so}}^s = 0.00 \pm 0.05$.
- **Short-range Landau–Migdal contacts & regulator:** $K_{g_{\rm SR}}^q = K_{g'_{\rm SR}}^q = 0.00 \pm 0.10$, $K_{g_{\rm SR}}^s = K_{g'_{\rm SR}}^s = 0.00 \pm 0.05$, $K_{R_{\rm reg}}^q = 0.00 \pm 0.05$.

**Table 1: Nucleon magnetic moment derivatives (verified against published tables where noted).**

| Source / Scheme | $\kappa_{p,q}^{\rm fix}$ | $\kappa_{n,q}^{\rm fix}$ | $\kappa_{p,q}^{\rm run}$ | $\kappa_{n,q}^{\rm run}$ | $\kappa_{p,s}^{\rm run}$ | $\kappa_{n,s}^{\rm run}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| LLT (1999) Padé [`hep-lat/9810005`] | $-0.0861$ | $-0.1054$ | $-0.0331$ | $-0.0524$ | $+0.0175^*$ | $+0.0318^*$ |
| NLO SU(3) EOMS [`0805.1419`, `1107.4154`] | $-0.0500$ | $-0.1133$ | $+0.0031$ | $-0.0602$ | $-0.0008$ | $+0.0447$ |
| NLO SU(2) EOMS | $-0.0681$ | $-0.1594$ | $-0.0150$ | $-0.1064$ | $+0.0305$ | $+0.0305$ |
| Xiao (2018) NNLO EOMS exp I [`1803.04251`] | $-0.0862$ | $-0.2359$ | $-0.0332$ | $-0.1828$ | $+0.1497$ | $-0.1352$ |
| Xiao (2018) NNLO EOMS lat I [`1803.04251`] | $-0.0950$ | $-0.2173$ | $-0.0419$ | $-0.1643$ | $+0.0517$ | $+0.1623$ |
| Mainz/CLS (2024) EOMS $\mathcal{O}(p^3)$, $Q^2<0.6$ | — | — | $-0.0269(159)$ | $-0.0861(161)$ | — | — |
| **Mainz/CLS (2024) EOMS $\mathcal{O}(p^3)$, $Q^2<0.7$ (direct)** | — | — | **$-0.0350(148)$** | **$-0.0991(147)$** | — | — |
| **Adopted (w/ $\mathrm{tr}\,M_q$ shift $+0.0735 K_s$)** | — | — | **$-0.0328(200)$** | **$-0.0969(350)$** | **$+0.030(60)$** | **$+0.030(80)$** |

*$^*$Uses FLTY (2004) $\kappa_{p,s}^{\rm fix}=-0.013$, $\kappa_{n,s}^{\rm fix}=+0.0013$ plus $K_N^s = +0.0305$. Strange EM form factors from Mainz (2019) [`1903.12566`] ($\mu^s = -0.020(13)$) and ETMC (2020) [`1909.10744`] ($\mu^s = -0.017(4)_{\rm stat}$) are small and consistent with the adopted scale, while Xiao (2018) exp Set I vs. lat Set I highlights large LEC sensitivity in the strange sector.*

---

## 3. Exact Two-Body Chiral EFT Currents & Benchmarks (`racah_2bc.py`)

We implement the coordinate-space LO OPE magnetic dipole operator (in units of $\mu_N = e/(2M_N)$, $f_\pi = 92.2\,\text{MeV}$), verified against Pastore et al. (2009) [`arXiv:0906.1800`] continuity and Sachs relations and Seutin et al. (2023) [`arXiv:2308.00136`] Eqs. (291)–(305):
$$\boldsymbol{\mu}_{\rm 2B}^{\rm int}(\mathbf{r}) = -\frac{M_N g_A^2 m_\pi}{16\pi f_\pi^2}(\boldsymbol{\tau}_1\times\boldsymbol{\tau}_2)_z e^{-x}\!\left[\left(1+\frac{1}{x}\right)[(\boldsymbol{\sigma}_1\times\boldsymbol{\sigma}_2)\cdot\hat{\mathbf{r}}]\hat{\mathbf{r}} - (\boldsymbol{\sigma}_1\times\boldsymbol{\sigma}_2)\right],$$
$$\boldsymbol{\mu}_{\rm 2B}^{\rm Sachs}(\mathbf{R},\mathbf{r}) = +M_N (\boldsymbol{\tau}_1\times\boldsymbol{\tau}_2)_z V_{1\pi}(r)(\mathbf{r}_1\times\mathbf{r}_2), \qquad x = m_\pi r,$$
where $V_{1\pi}(r) = \frac{g_A^2 m_\pi^3}{48\pi f_\pi^2}[S_{12}(\hat{\mathbf{r}})(1+3/x+3/x^2) + \boldsymbol{\sigma}_1\cdot\boldsymbol{\sigma}_2]e^{-x}/x$ (the $\delta^{(3)}(\mathbf{r})$ vanishes against $\mathbf{r}_1\times\mathbf{r}_2$). Closed/BCS-core exchange matrix elements are evaluated via exact Wigner-$3j/6j$ Legendre recoupling (`F0, F1, GC, GT`) using Bohr–Mottelson spherical Woods–Saxon + spin-orbit + Coulomb wave functions.

We also include the central Yukawa part of the N$^3$LO $\Delta$-isobar tree current (`Pastore 2009` Eq. 1082, $d_8' = 4\mu^* h_A/(9 M_N\Delta)$, $d_{21}' = d_8'/4$), including the factor of $2$ on $d_{21}'$ from the even $+(1\leftrightarrow 2)$ permutation (whereas $d_8'$ already sums over both nucleons $1$ and $2$). Note that `mu_delta_d8_c` retains only the central Yukawa part (omitting the $d_8'$ tensor piece and vanishing identically in $(1s)^3$ $^3\text{H}$, where $2 C_{d_{21}'}$ gives $+0.0162\,\mu_N$ at `b=1.6 fm`). Contact $\delta$ and omitted tensor terms are covered by an explicit $\pm 25\%$ N$^3$LO 2BC truncation error in the uncertainty budget.

**Validation tests (`racah_2bc.py`):**
- **Racah/Legendre vs. direct 4D spherical quadrature** (`r1=1.2, r2=3.2 fm`, `k_max=20, n_x=40`): matches to $\le 3.5\times 10^{-8}$ (`F0`), $2.1\times 10^{-7}$ (`F1`), $2.0\times 10^{-5}$ (`GC`), and $2.6\times 10^{-5}$ (`GT`) across `(1,3/2;0,1/2)`, `(2,5/2;1,3/2)`, `(1,3/2;1,3/2)`.
- **$^3\text{H}$ harmonic-oscillator benchmark** (`b=1.6 fm`, `R_reg=0`): $\mu_{\rm int} = +0.1386\,\mu_N$ (vs. Seutin 2023 NCSM $+0.195\,\mu_N$ with S+D waves; `b=1.3 fm` gives $+0.1498\,\mu_N$), $\mu_{\rm Sachs} = 0.000000$ identically.
- **Nuclear-matter Fujita–Hirata/Miyazawa check:** $\delta g_l^p(\text{OPE}, k_F=1.35\,\text{fm}^{-1}) = +0.0926$ (matching bare WS $S_{V_C} / \langle l_z \rangle = +0.104$–$+0.107$ in $^{131}\text{In}$, $^{133}\text{Sb}$, $^{133}\text{Cs}$, $^{209}\text{Bi}$).
- **Radial/Legendre grid convergence** (beyond our production grid `(80, 13.5, 14, 36)`):
  - `(60, 12.0, 12, 30)`: $^{17}\text{O}\; (-0.0906, -0.0779)$, $^{87}\text{Rb}\; (+0.2566, +0.2124)$, $^{133}\text{Cs}\; (+0.3327, +0.2740)$ (`R_reg=0, 1.0 fm`),
  - `(80, 13.5, 14, 36)`: $^{17}\text{O}\; (-0.0907, -0.0781)$, $^{87}\text{Rb}\; (+0.2564, +0.2126)$, $^{133}\text{Cs}\; (+0.3318, +0.2740)$,
  - `(110, 15.0, 16, 44)`: $^{17}\text{O}\; (-0.0908, -0.0782)$, $^{87}\text{Rb}\; (+0.2563, +0.2128)$, $^{133}\text{Cs}\; (+0.3312, +0.2739)$.
  Production grid is converged to $0.0001$–$0.0006\,\mu_N$ ($0.04\%$–$0.18\%$).
- **Euler scale invariance** (scaling masses/energies by $e^\epsilon$ and lengths including $r_0, r_{0,\rm so}, a, R_{\rm reg}$ by $e^{-\epsilon}$, $\epsilon=10^{-3}$, $R_{\rm reg}=1.0\,\text{fm}$): $^{87}\text{Rb}$ $(6.12\times 10^{-7}, 3.09\times 10^{-5}, 8.82\times 10^{-6})\,\mu_N$ and $^{133}\text{Cs}$ $(3.10\times 10^{-5}, 1.18\times 10^{-6}, 4.54\times 10^{-6})\,\mu_N$ on $(\mu_{\rm int}, \mu_{\rm Sachs}, \mu_\Delta)$.

**Table 2: Benchmark against all 12 nuclei in Miyagi et al. (2024) [`2311.14383`] Table I (aligned `(80, 13.5)` grid; `M0` = un-tuned $g=0.19, g'=0.72$, bare WS 2BC, $\Delta$-hole, $\Delta$-2BC w/ doubled $d_{21}'$; `noD+gl_IV` = no $\Delta$-hole, $\delta g_l^{\rm IV}=-0.09\tau_z$).**

| Nucleus | Orb | $\mu_{\rm 2B}^{\rm WS}$ ($R=0$) | $\mu_{\rm 2B}^{\rm Miy}$ | Miy/Sachs | $\mu_{\rm 1B}^{\rm noD, gl}$ | $\mu_{\rm 1B}^{\rm Miy}$ | `M0` ($\mu_{\rm tot}$) | `M2` ($\mu_{\rm tot}$) | $\mu_{\rm exp}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $^{17}\text{O}$ | $0d_{5/2}$ | $-0.091$ | $-0.161$ | $1.55$ | $-1.695$ | $-1.752$ | $-1.702$ | $-1.588$ | $-1.894$ |
| $^{17}\text{F}$ | $0d_{5/2}$ | $+0.085$ | $+0.157$ | $1.62$ | $+4.567$ | $+4.626$ | $+4.567$ | $+4.447$ | $+4.721$ |
| $^{37}\text{Cl}$ | $0d_{3/2}$ | $+0.211$ | $+0.290$ | $1.59$ | $+0.186$ | $+0.290$ | $+0.673$ | $+0.609$ | $+0.684$ |
| $^{39}\text{K}$ | $0d_{3/2}$ | $+0.208$ | $+0.274$ | $1.51$ | $+0.024$ | $-0.035$ | $+0.530$ | $+0.463$ | $+0.391$ |
| $^{37}\text{Ca}$ | $0d_{3/2}$ | $-0.215$ | $-0.299$ | $1.62$ | $+1.114$ | $+1.055$ | $+0.625$ | $+0.689$ | $+0.745$ |
| $^{39}\text{Ca}$ | $0d_{3/2}$ | $-0.215$ | $-0.284$ | $1.54$ | $+1.269$ | $+1.349$ | $+0.757$ | $+0.823$ | $+1.022$ |
| $^{41}\text{Ca}$ | $0f_{7/2}$ | $-0.178$ | $-0.313$ | $1.57$ | $-1.601$ | $-1.610$ | $-1.796$ | $-1.649$ | $-1.595$ |
| $^{41}\text{Sc}$ | $0f_{7/2}$ | $+0.166$ | $+0.308$ | $1.66$ | $+5.444$ | $+5.482$ | $+5.629$ | $+5.473$ | $+5.431$ |
| $^{131}\text{In}$ | $0g_{9/2}$ | $+0.562$ | $+0.820$ | $1.49$ | $+5.660$ | $+5.536$ | $+6.466$ | $+6.405$ | $+6.312$ |
| $^{133}\text{Sb}$ | $0g_{7/2}$ | $+0.287$ | $+0.545$ | $1.78$ | $+1.983$ | $+1.915$ | $+2.705$ | $+2.554$ | $+3.000$ |
| $^{207}\text{Tl}$ | $2s_{1/2}$ | $+0.196$ | $+0.091$ | — | $+2.322$ | $+2.212$ | $+2.355$ | $+2.343$ | $+1.876$ |
| $^{209}\text{Bi}$ | $0h_{9/2}$ | $+0.405$ | $+0.617$ | $1.47$ | $+2.823$ | $+2.782$ | $+3.762$ | $+3.581$ | $+4.111$ |

All 12 signs of $\mu_{\rm 2B}$ match Miyagi (2024); across the 11 high-$l$ nuclei, $\mu_{\rm 2B}^{\rm Miy}/\mu_{\rm Sachs}^{\rm WS} = 1.58 \pm 0.09$. Turning off $\Delta$-hole and adding the standard $2p$-$2h$ tensor orbital shift $\delta g_l^{\rm IV} = -0.09\tau_z$ reproduces Miyagi's $\mu_{\rm 1B}$ with $\text{RMS} = 0.074\,\mu_N$ across $A=17$–$209$. Against experiment (with $\Delta$-hole and $\Delta$-2BC included), un-tuned `M0` gives $\text{RMS} = 0.243\,\mu_N$ (`M2` with $\eta_S=1.58, \eta_{\rm int}=0.60, \delta g_l^{\rm IV}=-0.09$ gives $0.279\,\mu_N$).

---

## 4. Coupled p-n M1 QRPA, Fock Terms & Model-Space Convergence (`m1_rpa.py`)

The static time-odd linear-response equation $(D + 2V)c = -f_{\rm val}$ includes coupled proton+neutron $J^\pi = 1^+$ 2qp excitations ($l_p = l_h$), short-range Landau–Migdal contacts ($g_{\rm SR}, g'_{\rm SR}$), finite-range SRC-regulated OPE and $\rho$-exchange central kernels, BCS pairing ($\Delta = 12/\sqrt{A}\,\text{MeV}$ for open shells, $0$ for magic shells) with odd-proton blocking, and $\Delta(1232)$-hole isobar quenching.

- **Corrected Fierz/Pauli nuclear-matter Yukawa Fock shifts:** Applying $-P_\sigma P_\tau(\boldsymbol{\sigma}_1\cdot\boldsymbol{\sigma}_2)(\boldsymbol{\tau}_1\cdot\boldsymbol{\tau}_2) = -\frac{9}{4} + \frac{3}{4}\boldsymbol{\sigma}_1\cdot\boldsymbol{\sigma}_2 + \frac{3}{4}\boldsymbol{\tau}_1\cdot\boldsymbol{\tau}_2 - \frac{1}{4}(\boldsymbol{\sigma}_1\cdot\boldsymbol{\sigma}_2)(\boldsymbol{\tau}_1\cdot\boldsymbol{\tau}_2)$ to the Yukawa part $+\frac{g_A^2}{12 f_\pi^2}\frac{m_\pi^2}{q^2+m_\pi^2}(\boldsymbol{\sigma}_1\cdot\boldsymbol{\sigma}_2)(\boldsymbol{\tau}_1\cdot\boldsymbol{\tau}_2)$ gives $g'_{\pi,\rm Fock} = -(g_{\pi,\rm unit}/12)\langle m_\pi^2/(q^2+m_\pi^2)\rangle = -0.0192$ and $g_{\pi,\rm Fock} = +(g_{\pi,\rm unit}/4)\langle m_\pi^2/(q^2+m_\pi^2)\rangle = +0.0576$ at $k_F=1.33\,\text{fm}^{-1}$ (and the matching Fierz sign $g'_{\rho,\rm Fock} = -0.15 g'_{\rho,\rm phys}$, $g_{\rho,\rm Fock} = -3 g'_{\rho,\rm Fock}$ for the delta-removed repulsive $\rho$ Yukawa). Both are calibrated at the physical point to Holt–Kaiser–Weise (2013) [`1304.6350`] ($g = 0.19, g' = 0.72$ in $C_0 = 302\,\text{MeV fm}^3$ units).
- **$\Delta(1232)$-hole quenching convention:** We use prefactor $(16/9) (0.16 C_0 / \Delta_M) g'_{N\Delta}$ with $g'_{N\Delta} = 0.50\,(g'_{\rm tot}/0.72)$, giving $q_{IV}^\Delta = 0.8722$ at $g'_{\rm tot}=0.72$ (`0.8309` in calibrated $^{87}\text{Rb}$ at $g'=1.000$, `0.8829` in $^{133}\text{Cs}$ at $g'=0.652$). Compared against Towner (1987) quark-model coupling $(8/9)(72/25) = 2.56$ ($q_{IV}^\Delta = 0.8257$ at $g'=0.72$), this differs by $\sim 4\%$ in $(f_*/f)(\mu_*/\mu_V)$ and is bracketed by our $g'_{N\Delta} = 0.35$–$0.65$ scan (Table 3).
- **Angular-momentum conservation & convergence (aligned `(80, 13.5)` grid, $r_0 = \Delta r$ Dirichlet BC):** Including both $(u_p v_h - v_p u_h)$ and $\int u_p u_h\,dr$ enforces $j_p = I, j_n = 0$ to machine precision ($<10^{-15}$):
  - **$^{87}\text{Rb}$ ($\Delta N_{\max}=0,2,4,6$):** $\mu_{\rm 1B} = +3.0622$ ($n_b=8$), $+3.0851$ ($52$), $+3.0881$ ($101$), $+3.0857\,\mu_N$ ($149$) — converged to $0.003\,\mu_N$ ($0.1\%$).
  - **$^{133}\text{Cs}$ ($\Delta N_{\max}=0,2,4,6$):** $\mu_{\rm 1B} = +2.3582$ ($n_b=20$), $+2.3516$ ($105$), $+2.3474$ ($189$), $+2.3443\,\mu_N$ ($261$) — converged to $0.004\,\mu_N$ ($0.17\%$).
  - **Radial-grid convergence (`dN=2`):** `(80, 13.5) -> (140, 16.5)` shifts $^{87}\text{Rb}$ $+3.0851 \to +3.0797$ ($-0.18\%$) and $^{133}\text{Cs}$ $+2.3516 \to +2.3530$ ($+0.06\%$).
  - **Isotopic trend ($N=78\to 80\to 82$):** $\mu_{\rm 1B}(^{133}\text{Cs}, ^{135}\text{Cs}, ^{137}\text{Cs}) = +2.352, +2.364, +2.391\,\mu_N$ (exp $+2.582, +2.732, +2.851\,\mu_N$). Neighbors: $^{85}\text{Rb}$ $+1.331$ (exp $+1.353$), $^{89}\text{Y}$ $-0.057$ ($-0.137$), $^{139}\text{La}$ $+2.350$ ($+2.783$).

**Radius-scaling prescription & decoupled BCS occupation control:** With $r_{0,\rm so}=1.27$ fixed (so $R_{\rm so} = r_{0,\rm so} A^{1/3} R_{\rm scale}$ scales once with $R_{\rm scale}$), our primary Jacobian `homothetic_fixed_dEls` scales $(a_{\rm ws}\propto R, V_0\propto R^{-2}, V_{\rm so}\propto R^{+4}, C_0\propto R, \rho_0\propto R^{-3})$ at label-keyed fixed $v_k^2$ (`fix_v2=True`). Direct verification (`radius_physics_diagnostics` in `results_summary.json`) shows this is the unique prescription among our three variants that simultaneously gives physical matter-RMS-radius scaling ($d\ln R_{\rm mat}/d\ln R = +1.014$ for $^{87}\text{Rb}$, $+1.015$ for $^{133}\text{Cs}$), physical valence separation-energy scaling ($K_{|e_{\rm val}|}^q = -0.75$ / $-1.36$, matching Flambaum–Wiringa 2009), and zero double-counting with $K_{\rm so}^q = -0.22 \pm 0.11$ ($d\ln\Delta\epsilon_{\rm ls}/d\ln R = +0.008\,\text{p}, -0.009\,\text{n}$ for $^{87}\text{Rb}$ and $+0.049\,\text{p}, -0.010\,\text{n}$ for $^{133}\text{Cs}$). By contrast, `M_R_aws_V0fix2` gives $d\ln R_{\rm mat}/d\ln R = +0.508 / +0.564$ and unphysical increasing binding with radius ($K_{|e_{\rm val}|}^q = +1.47 / +3.08$; normalizing to unit $\Delta\ln R_{\rm mat}$ shifts it toward `M1_cal_R0` to $+0.0169 / -0.0135$), while `M_R_hom_Vso2` double-counts $K_{\rm so}^q$ via $d\ln\Delta\epsilon_{\rm ls}/d\ln R \approx -2.0$. In `compute_jacobian`, the BCS occupation freeze (`fix_v2`) and the radius-scaling prescription (`radius_mode`) are strictly decoupled so that freeing $v_k^2$ (`fix_v2=False`) retains the full `(a_ws, V0, V_so, C0, rho0)` scaling. Because `M1_cal_R0` sits at one end of the three tabulated prescriptions (while holding the dimensionful residual interaction $C_0 g'$ fixed, `c0_scale=1`, shifts $K_q$ in the opposite direction to $+0.1342$ / $-0.0896$), we retain `M1_cal_R0` as the physically consistent central model and fold the **full distance to the farthest alternative prescription** (`M_R_hom_Vso2` for $^{87}\text{Rb}$ and `M_R_aws_V0fix2` for $^{133}\text{Cs}$) into `sys_R_prescr`, alongside the decoupled BCS occupation-rearrangement shift `sys_bcs_rearr` (Section 6).

---

## 5. Term-by-Term Decomposition, Model Suite & Scheme Sensitivity (`compute_K_coefficients.py`)

**Table 3: Model suite for $^{87}\text{Rb}$ and $^{133}\text{Cs}$ (running $\mu_N$, `CLS2024_EOMS_Q0.7_corr` nucleon inputs).**

| Model | $^{87}\text{Rb}$ $\mu$ ($g'$) | $K_q$ | $K_s$ | $^{133}\text{Cs}$ $\mu$ ($g'$) | $K_q$ | $K_s$ | $\Delta K_q$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `M0_untuned_R0` ($R_{\rm reg}=0$, ps=1) | $+3.402$ (0.72) | $+0.0647$ | $+0.0214$ | $+2.631$ (0.72) | $-0.0512$ | $-0.0127$ | $+0.1159$ |
| `M1_R08` ($R_{\rm reg}=0.8\,\text{fm}$) | $+3.357$ (0.72) | $+0.0579$ | $+0.0213$ | $+2.618$ (0.72) | $-0.0417$ | $-0.0134$ | $+0.0995$ |
| `M1_R10` ($R_{\rm reg}=1.0\,\text{fm}$) | $+3.325$ (0.72) | $+0.0578$ | $+0.0212$ | $+2.602$ (0.72) | $-0.0388$ | $-0.0139$ | $+0.0966$ |
| `M1_R12` ($R_{\rm reg}=1.2\,\text{fm}$) | $+3.293$ (0.72) | $+0.0580$ | $+0.0211$ | $+2.579$ (0.72) | $-0.0359$ | $-0.0145$ | $+0.0938$ |
| `M1_sharp87_R0` ($^{87}\text{Rb}$ ps=0) | $+2.962$ (0.72) | $+0.0691$ | $+0.0175$ | $+2.631$ (0.72) | $-0.0512$ | $-0.0127$ | $+0.1203$ |
| **`M1_cal_R0` (primary, fixed $\Delta\epsilon_{\rm ls}$)** | **$+2.752$ (1.00)** | **$+0.0800$** | **$+0.0153$** | **$+2.582$ (0.65)** | **$-0.0489$** | **$-0.0139$** | **$+0.1289$** |
| `M1_cal_R10` (calibrated, $R_{\rm reg}=1.0$) | $+2.752$ (0.88) | $+0.0684$ | $+0.0157$ | $+2.582$ (0.69) | $-0.0378$ | $-0.0144$ | $+0.1062$ |
| `M1_bcs2bc_R0` (BCS occ in 2BC) | $+3.402$ (0.72) | $+0.0648$ | $+0.0214$ | $+2.620$ (0.72) | $-0.0489$ | $-0.0129$ | $+0.1136$ |
| `M2_imsrg_cal_R0` ($\eta_S=1.58, \delta g_l^{\rm IV}=-0.09$) | $+2.752$ (0.97) | $+0.0639$ | $+0.0170$ | $+2.582$ (0.87) | $+0.0028$ | $-0.0087$ | $+0.0611$ |
| `M_no2bc_R0` (1B only) | $+3.085$ (0.72) | $+0.0645$ | $+0.0205$ | $+2.352$ (0.72) | $-0.0539$ | $-0.0193$ | $+0.1184$ |
| `M_dN0_R0` / `M_dN4_R0` | $+3.379 / +3.405$ | $+0.0658 / +0.0622$ | $+0.0211 / +0.0213$ | $+2.637 / +2.626$ | $-0.0519 / -0.0511$ | $-0.0127 / -0.0128$ | $+0.1177 / +0.1133$ |
| `M_noDhole_R0` (no $\Delta$-hole) | $+3.635$ (0.72) | $+0.0233$ | $+0.0205$ | $+2.461$ (0.72) | $-0.0134$ | $-0.0140$ | $+0.0367$ |
| `M_gpND035_R0` / `M_gpND065_R0` | $+2.752$ (1.09/0.93) | $+0.0745 / +0.0847$ | $+0.0147 / +0.0159$ | $+2.582$ (0.72/0.60) | $-0.0424 / -0.0546$ | $-0.0131 / -0.0147$ | $+0.1170 / +0.1393$ |
| `M_R_aws_V0fix2` ($d\ln\Delta\epsilon_{\rm ls}/d\ln R$: Rb $-0.13/-0.07$, Cs $-0.91/-0.36$) | $+2.752$ (1.00) | $+0.0021$ | $+0.0153$ | $+2.582$ (0.65) | $+0.0004$ | $-0.0139$ | $+0.0017$ |
| `M_R_hom_Vso2` ($d\ln\Delta\epsilon_{\rm ls}/d\ln R$: Rb $-1.99/-2.00$, Cs $-1.93/-2.00$) | $+2.752$ (1.00) | $-0.0063$ | $+0.0153$ | $+2.582$ (0.65) | $-0.0210$ | $-0.0139$ | $+0.0147$ |

**Table 4: Term-by-term Jacobian breakdown of primary model `M1_cal_R0` (running $\mu_N$).**
For $^{87}\text{Rb}$: $\mu_{\rm 1B}=+2.4348$ ($s_z^{p,\rm raw}=+0.2841, s_z^{n,\rm raw}=+0.0468, l_z^p=+1.2159, q_{IV}^\Delta=0.8309$), $\mu_{\rm 2B}=+0.3170$ (int $+0.0553$, Sachs $+0.2026$, $\Delta$ est. $+0.0591$).
For $^{133}\text{Cs}$: $\mu_{\rm 1B}=+2.3030$ ($s_z^{p,\rm raw}=-0.3188, s_z^{n,\rm raw}=-0.0273, l_z^p=+3.8188, q_{IV}^\Delta=0.8829$), $\mu_{\rm 2B}=+0.2791$ (int $-0.0032$, Sachs $+0.3352$, $\Delta$ est. $-0.0529$).

| Param $\theta$ | $^{87}\text{Rb}$ $J_{\rm tot}$ ($J_{\rm 1B}, J_S$) | $\delta K_q$ | $\delta K_s$ | $^{133}\text{Cs}$ $J_{\rm tot}$ ($J_{\rm 1B}, J_S$) | $\delta K_q$ | $\delta K_s$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| $g_p$ | $+0.5359$ ($+0.5359, 0$) | $-0.0176$ | $+0.0161$ | $-0.6528$ ($-0.6528, 0$) | $+0.0214$ | $-0.0196$ |
| $g_n$ | $-0.0929$ ($-0.0929, 0$) | $+0.0090$ | $-0.0028$ | $+0.0657$ ($+0.0657, 0$) | $-0.0064$ | $+0.0020$ |
| $m_\pi$ | $+0.0719$ ($-0.0080, +0.0063$) | $+0.0355$ | $0$ | $+0.0313$ ($+0.0024, +0.1154$) | $+0.0155$ | $0$ |
| $f_\pi$ | $-0.1080$ ($+0.1224, -0.1473$) | $-0.0065$ | $0$ | $-0.3666$ ($-0.1504, -0.2597$) | $-0.0220$ | $0$ |
| $g_A$ | $+0.1080$ ($-0.1224, +0.1473$) | $-0.0016$ | $0$ | $+0.3666$ ($+0.1504, +0.2597$) | $-0.0054$ | $0$ |
| $m_\rho$ | $+0.1148$ ($+0.1148, 0$) | $+0.0067$ | $+0.0023$ | $-0.1636$ ($-0.1636, 0$) | $-0.0095$ | $-0.0033$ |
| $M_N$ | $-0.1310$ ($-0.3173, +0.0914$) | $-0.0070$ | $-0.0040$ | $+0.3468$ ($+0.2662, +0.1391$) | $+0.0184$ | $+0.0106$ |
| $M_\Delta$ | $+0.1494$ ($+0.2397, 0$) | $+0.0061$ | $+0.0037$ | $-0.1448$ ($-0.2310, 0$) | $-0.0059$ | $-0.0036$ |
| $R_{\rm scale}$ | $+0.3733$ ($+0.4545, -0.0688$) | $+0.0933$ | $0$ | $-0.2687$ ($-0.2380, -0.0129$) | $-0.0672$ | $0$ |
| $V_{\rm so}$ | $+0.1726$ ($+0.1710, +0.0016$) | $-0.0380$ | $0$ | $-0.0557$ ($-0.0615, +0.0016$) | $+0.0123$ | $0$ |
| $g_{\rm SR}, g'_{\rm SR}$ | $+0.0003, -0.0792$ | $0$ | $0$ | $-0.0001, +0.0007$ | $0$ | $0$ |
| **Total** | | **$+0.0800$** | **$+0.0153$** | | **$-0.0489$** | **$-0.0139$** |

Notice the clear physical origin of the $R_{\rm scale}$ term: holding $\Delta\epsilon_{\rm ls}$ fixed while expanding $R$ dilutes $V_{\rm ph}/\Delta\epsilon_{\rm ls} \propto R^{-2}$ ($C_0\propto R$ times overlap $\propto R^{-3}$), suppressing negative core polarization in $^{87}\text{Rb}$ ($J_R = +0.373$) and positive core polarization in $^{133}\text{Cs}$ ($J_R = -0.269$). Across all 7 nucleon-input schemes of Table 1 applied to `M1_cal_R0`, $K_q(^{87}\text{Rb}) \in [+0.0757, +0.0958]$ and $K_q(^{133}\text{Cs}) \in [-0.0699, -0.0458]$ (total spread $0.020$–$0.024$, i.e. half-spread $\approx \pm 0.012$). By contrast, $K_s$ swings sharply under Xiao (2018) NNLO exp Set I ($+0.0948$ for $^{87}\text{Rb}$, $-0.1030$ for $^{133}\text{Cs}$) versus $[-0.003, +0.016]$ / $[-0.019, +0.007]$ across the other 6 schemes.

**Numerical checks:**
- **Finite-difference step check (`M0_untuned_R0`):** $^{87}\text{Rb}$ $K_q(\epsilon=10^{-4}, 10^{-3}, 10^{-2}) = (+0.064683, +0.064683, +0.064682)$; $^{133}\text{Cs}$ $(-0.051194, -0.051194, -0.051198)$. For free-$v^2$ $^{133}\text{Cs}$ (`M1_cal_R0`), $K_q(\epsilon=10^{-4}, 10^{-3}, 10^{-2}) = (-0.006903, -0.006904, -0.006969)$, and refining the radial grid `(80, 13.5) -> (110, 15.0)` shifts the free-$v^2$ rearrangement difference only from $+0.0420$ to $+0.0426$.
- **Linearization vs. full nonlinear check** (6 simultaneous random draws with $|\epsilon| \sim 0.02$): maximum relative error on $\mu_{\rm tot}$ is $6.88\times 10^{-5}$ for $^{87}\text{Rb}$, $2.05\times 10^{-5}$ for fixed-$v^2$ $^{133}\text{Cs}$, and $3.56\times 10^{-5}$ for free-$v^2$ $^{133}\text{Cs}$.

---

## 6. Uncertainty Budget, Open-Shell Diagnostic & Atomic Addendum

**Correlated antithetic MC variance budget (`M1_cal_R0`, $N_{\rm MC}=50000$, seed `20261225`, shared $\rho(g_p,g_n)=-0.30$ and shared nuclear systematics):**
All one-sided model systematics (`sys_2p2h_IMSRG`, `sys_R_reg`, `sys_pairing` for $^{87}\text{Rb}$, `sys_bcs_2bc`, `sys_R_prescr`, and `sys_bcs_rearr`) enter at $1.0\times$ the full shift relative to `M1_cal_R0`, while two-sided bracketed parameters (`sys_gpND` from $g'_{N\Delta}=0.35$–$0.65$ and $^{133}\text{Cs}$ `sys_pairing` from `pair_scale` $=0.5$–$1.5$) enter at $0.5\times$ the span. Antithetic Gaussian pairing ensures exact zero mean drift between MC means and deterministic `M1_cal_R0` central values, while MC standard deviations match exact analytic covariance propagation to $\le 0.0007$.

- **Full $1\sigma$ contributions to $K_q^{\rm run}$:**
  - **$^{87}\text{Rb}$** (analytic $0.1078$, MC $0.1078$): `sys_R_prescr` `0.0863` (full distance to farthest variant `M_R_hom_Vso2`), $R_{\rm scale}$ `0.0560`, $V_{\rm so}$ `0.0190`, `2p-2h`/2BC dressing (`M2-M1`) `0.0162`, $R_{\rm reg}$ `0.0116`, $g_p$ `0.0107`, $g'_{\rm SR}$ `0.0079`, $g'_{N\Delta}$ `0.0051`, `sys_pairing` `0.0045`, `sys_bcs_rearr` `0.0000` (since `pair_scale=0` in `M1_cal_R0`).
  - **$^{133}\text{Cs}$** (analytic $0.0947$, MC $0.0952$): `2p-2h`/2BC dressing (`M2-M1`) `0.0517` (using ansatz $K_{\delta g_l}^q = -0.15$ on $\delta g_l^{\rm IV} = -0.09$), `sys_R_prescr` `0.0492` (full distance to farthest variant `M_R_aws_V0fix2`), `sys_bcs_rearr` `0.0420` (full free-$v^2$ shift on `M1_cal_R0`), $R_{\rm scale}$ `0.0403`, $g_p$ `0.0131`, $R_{\rm reg}$ `0.0111`, $V_{\rm so}$ `0.0061`, $g'_{N\Delta}$ `0.0061`, $f_\pi$ `0.0055` (`sys_bcs_2bc` `0.0023`).
  - **$K_q(^{87}\text{Rb}) - K_q(^{133}\text{Cs})$** (analytic $0.1900$, MC $0.1908$): `sys_R_prescr` `0.1356`, $R_{\rm scale}$ `0.0963`, `sys_2p2h_IMSRG` `0.0679`, `sys_bcs_rearr` `0.0420`, $V_{\rm so}$ `0.0251`, $g_p$ `0.0238`, `sys_R_reg` `0.0227`, `sys_gpND` `0.0112`.
- **Full $1\sigma$ contributions to $K_s^{\rm run}$:**
  - **$^{87}\text{Rb}$** (quad $0.0407$, MC $0.0406$): $g_p$ `0.0322`, $R_{\rm scale}$ `0.0187`, $V_{\rm so}$ `0.0086`, $g_n$ `0.0074`, $f_\pi$ `0.0065`, $g_A$ `0.0054` (`sys_R_prescr` $= 0$ since central $K_R^s = 0$, and `M1_cal_R0` has the largest $|J_R|$ among the three radius prescriptions so its $R_{\rm scale}$ error bounds all variants).
  - **$^{133}\text{Cs}$** (quad $0.0516$, MC $0.0513$): $g_p$ `0.0392`, $f_\pi$ `0.0220`, $g_A$ `0.0183`, $R_{\rm scale}$ `0.0134`, $m_\rho$ `0.0065`, $g_n$ `0.0053`, `sys_2p2h_IMSRG` `0.0052` (`sys_bcs_rearr` $= 0.0001$).

**Table 5: Radius-prescription and pairing-rearrangement uncertainty cross-checks (running $\mu_N$, `results_summary.json`).**

| Error-budget convention | $^{87}\text{Rb}$ $K_q$ ($K_q+K_s$) | $^{133}\text{Cs}$ $K_q$ ($K_q+K_s$) | $\Delta K_q$ ($\Delta(K_q+K_s)$) |
| :--- | :---: | :---: | :---: |
| **Primary (full radius envelope + `sys_bcs_rearr`)** | **$+0.080 \pm 0.108$ ($+0.095 \pm 0.115$)** | **$-0.049 \pm 0.095$ ($-0.063 \pm 0.110$)** | **$+0.129 \pm 0.191$ ($+0.158 \pm 0.209$)** |
| Full radius envelope, before `sys_bcs_rearr` | $+0.080 \pm 0.108$ ($+0.095 \pm 0.115$) | $-0.049 \pm 0.085$ ($-0.063 \pm 0.102$) | $+0.129 \pm 0.186$ ($+0.158 \pm 0.205$) |
| Full distance to `M_R_aws_V0fix2` alone, before `sys_bcs_rearr` | $+0.080 \pm 0.101$ ($+0.095 \pm 0.109$) | $-0.049 \pm 0.085$ ($-0.063 \pm 0.102$) | $+0.129 \pm 0.180$ ($+0.158 \pm 0.199$) |
| Full distance to `M_R_aws_V0fix2` alone, with `sys_bcs_rearr` | $+0.080 \pm 0.101$ ($+0.095 \pm 0.109$) | $-0.049 \pm 0.095$ ($-0.063 \pm 0.110$) | $+0.129 \pm 0.185$ ($+0.158 \pm 0.204$) |
| Midpoint (`M1_cal_R0` / `M_R_aws_V0fix2`), half-diff + cross-term + `sys_bcs_rearr` | $+0.041 \pm 0.065$ ($+0.056 \pm 0.075$) | $-0.024 \pm 0.080$ ($-0.038 \pm 0.097$) | $+0.065 \pm 0.132$ ($+0.095 \pm 0.156$) |
| Equal-weight 3-model mixture (3 radius modes, fixed $v^2$) | $+0.025 \pm 0.060$ ($+0.040 \pm 0.071$) | $-0.023 \pm 0.066$ ($-0.037 \pm 0.086$) | $+0.048 \pm 0.117$ ($+0.077 \pm 0.143$) |
| Equal-weight 6-model mixture (3 radius modes $\times$ `{fix, free}` $v^2$) | $+0.025 \pm 0.060$ ($+0.040 \pm 0.070$) | $-0.034 \pm 0.068$ ($-0.048 \pm 0.088$) | $+0.059 \pm 0.104$ ($+0.088 \pm 0.133$) |

All three radius-scaling variants for $^{87}\text{Rb}$ ($[-0.0063, +0.0800]$), the fixed-dimensionful-interaction (`c0_scale=1`) checks (`+0.1342` / `+0.0478` Rb, `-0.0896` / `-0.0617` Cs), all six `(radius_mode, fixed/free v^2)` variants for $^{133}\text{Cs}$ ($[-0.0684, +0.0004]$) and $\Delta K_q$ ($[+0.0017, +0.1289]$), and the 6-model equal-weight mixture's $K_q$ 68% percentile CIs ($[-0.028, +0.084]$ Rb, $[-0.102, +0.033]$ Cs, $[-0.042, +0.159]$ Rb−Cs) match or sit inside the primary $K_q$ 68% CIs ($[-0.028, +0.188]$, $[-0.144, +0.046]$, $[-0.062, +0.320]$). Under every convention in Table 5, zero lies within $1\sigma$ for $^{87}\text{Rb}$, $^{133}\text{Cs}$, $\Delta K_q$, and $\Delta(K_q+K_s)$.

**Open-shell BCS rearrangement diagnostic (decoupled `fix_v2=False`, retaining full `radius_mode` scaling):** On the aligned production grid `(80, 13.5)`, the Woods–Saxon proton levels $0g_{7/2}$ ($-5.8123\,\text{MeV}$) and $1d_{5/2}$ ($-5.7266\,\text{MeV}$) in $^{133}\text{Cs}$ sit $85.65\,\text{keV}$ apart (reflecting the real $81.0\,\text{keV}$ $5/2^+$–$7/2^+$ splitting in $^{133}\text{Cs}$; $95.6\,\text{keV}$ on `(110, 15.0)`). Table 6 reports the decoupled `fix_v2=False` diagnostic across all three radius prescriptions and pairing gaps:

**Table 6: Decoupled BCS occupation-rearrangement diagnostic for calibrated $^{133}\text{Cs}$ (`M1_cal_R0`, $g'=0.652$ unless retuned).**

| Radius scaling (`radius_mode`) | $\Delta/\Delta_{\rm emp}$ | $\frac{d(\epsilon_{1d_{5/2}}-\epsilon_{0g_{7/2}})}{d\ln R}$ (MeV) | $K_q$ (fixed $v^2$) | $K_q$ (free $v^2$) | Shift $\delta K_q$ | $J_R$ (fix $\to$ free) | $J_{V_{\rm so}}$ (fix $\to$ free) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`homothetic_fixed_dEls` (primary)** | **$1.0$** | **$-7.71$** | **$-0.0489$** | **$-0.0069$** | **$+0.0420$** | **$-0.269 \to +0.047$** | **$-0.056 \to +0.113$** |
| `homothetic_fixed_dEls` ($g'$ not retuned) | $0.3$ | $-7.71$ | $-0.0446$ | $+0.0930$ | $+0.1376$ | $-0.254 \to +0.753$ | $-0.062 \to +0.442$ |
| `homothetic_fixed_dEls` ($g'=0.594$ retuned) | $0.3$ | $-7.71$ | $-0.0425$ | $+0.0951$ | $+0.1376$ | $-0.241 \to +0.766$ | $-0.059 \to +0.445$ |
| `fixed_aws_V0fix_Vso2` | $1.0$ | $+6.12$ | $+0.0004$ | $-0.0684$ | $-0.0688$ | $-0.072 \to -0.199$ | $-0.056 \to +0.113$ |
| `fixed_aws_V0fix_Vso2` ($g'$ not retuned) | $0.3$ | $+6.12$ | $-0.0046$ | $-0.3083$ | $-0.3038$ | $-0.093 \to -0.852$ | $-0.062 \to +0.442$ |
| `homothetic_Vso2` | $1.0$ | $-0.08$ | $-0.0210$ | $-0.0634$ | $-0.0424$ | $-0.157 \to -0.179$ | $-0.056 \to +0.113$ |
| `homothetic_Vso2` ($g'$ not retuned) | $0.3$ | $-0.08$ | $-0.0138$ | $-0.1279$ | $-0.1141$ | $-0.130 \to -0.131$ | $-0.062 \to +0.442$ |

The physical mechanism is transparent: under `homothetic_fixed_dEls`, holding $\Delta\epsilon_{\rm ls}$ fixed while scaling $V_0 \propto R^{-2}$ pushes $0g_{7/2}$ up relative to $1d_{5/2}$ ($d(\epsilon_{1d_{5/2}}-\epsilon_{0g_{7/2}})/d\ln R = -7.71\,\text{MeV}$), shifting $J_R$ by $+0.316$ ($+0.079$ in $K_q$), partially offset by the $V_{\rm so}$ occupation shift ($+0.169 \times (-0.22) = -0.037$) for a net $+0.0420$ ($+0.0001$ on $K_s$). Under `fixed_aws_V0fix_Vso2`, $d(\epsilon_{1d_{5/2}}-\epsilon_{0g_{7/2}})/d\ln R = +6.12\,\text{MeV}$ has the opposite sign, yielding $-0.0688$; under `homothetic_Vso2`, the radius-induced doublet motion nearly vanishes ($-0.08\,\text{MeV}$), leaving the pure $V_{\rm so}$ rearrangement ($-0.037$) for a net $-0.0424$. In all cases the shift scales as $\Delta_p^{-1}$ (e.g. $+0.1376$ at $0.3\Delta_{\rm emp}$, independent of whether $g'$ is retuned). Crucially, this shift is **not** a fragile level-crossing artifact of the $85.65\,\text{keV}$ WS spacing: varying $V_{\rm so}$ from $0.90$ to $1.05$ moves $\epsilon_{1d_{5/2}} - \epsilon_{0g_{7/2}}$ from $+468.7\,\text{keV}$ down to $-105.0\,\text{keV}$ while keeping the free-$v^2$ shift stable at $+0.0416$ to $+0.0402$ (because $|\epsilon_{1d_{5/2}} - \epsilon_{0g_{7/2}}| \ll \Delta_p \approx 1.04\,\text{MeV}$), and regulated `M1_cal_R10` ($+0.0428$) and VS-IMSRG-dressed `M2_imsrg_cal_R0` ($+0.0464$) show the same shift. By contrast, varying the pairing gap directly gives a much smaller sensitivity $d\ln\mu/d\ln\Delta_{\rm pair} = -0.0292$ ($J_{\Delta_p} = -0.02390$, $J_{\Delta_n} = -0.00530$; $\pm 0.015$ even for $K_{\Delta_{\rm pair}}^q = \pm 0.5$); calibrating a self-consistent constant-$G$ BCS gap equation to $\Delta_{\rm emp}$ in the `e < 5 MeV` active window ($G_p A = 20.59\,\text{MeV}$, $G_n A = 17.15\,\text{MeV}$, including $R_{\rm scale}$, $V_{\rm so}$, and $M_N$ variations) adds an extra $G(R)$-dependent shift of $-0.0195$ ($G\propto R^0 \to K_q = -0.0264$), $+0.0102$ ($G\propto R^{-2} \to +0.0033$), or $+0.0250$ ($G\propto R^{-3} \to +0.0181$) on top of fixed-$\Delta$ free-$v^2$ (`-0.0069`). For $^{87}\text{Rb}$, `M1_cal_R0` uses a sharp $Z=38$ subshell (`pair_scale=0`) so freeing $v_k^2$ gives $0.0000$; turning on empirical proton pairing (`M0_untuned_R0`, `pair_scale=1.0`, $g'=0.72$) gives $-0.0093$ on $K_q$ ($+0.0647 \to +0.0553$, $\Delta K_s = -0.0009$; $^{133}\text{Cs}$ gives $+0.0425$, $-0.0512 \to -0.0086$). Because the free-$v^2$ shift is a robust open-shell $Z=55$ effect whose sign reverses across radius prescriptions while spherical BCS omits self-consistent $G(X_q)$ and quadrupole deformation, we keep fixed-$v^2$ `M1_cal_R0` as the central value and include the full shift (`+0.0420` for $^{133}\text{Cs}$, `0.0000` for $^{87}\text{Rb}$) as `sys_bcs_rearr` in the correlated uncertainty budget.

**Separate atomic Bohr–Weisskopf hyperfine-clock addendum (not part of nuclear $g$):** Using Dinh et al. (2009) [`arXiv:0903.2090`] Table I ($k_{hr} = -0.0096$ for $^{87}\text{Rb}$, $-0.0242$ for $^{133}\text{Cs}$) with our $K_R^q = +0.25 \pm 0.15$ yields $k_{hq}(^{87}\text{Rb}) = -0.0024 \pm 0.0014$ (Dinh: $-0.0029$) and $k_{hq}(^{133}\text{Cs}) = -0.0060 \pm 0.0036$ (Dinh: $-0.0073$).

---

## 7. What Remains Open (`still_open`)

1. Heavy-nucleus chiral-EFT determinations of the quark-mass response of nuclear radii $K_R^q$, surface diffuseness, and the ratio $V_{\rm ph}/\Delta\epsilon_{\rm ls}$ (which controls even the **signs** of $K_q(^{87}\text{Rb})$, $K_q(^{133}\text{Cs})$, and $K_q(^{87}\text{Rb}) - K_q(^{133}\text{Cs})$), replacing light-nuclei extrapolations (`0807.4943`).
2. Full *ab initio* many-body calculations (e.g., deformed/multi-reference IMSRG or coupled-cluster) of open-shell $^{133}\text{Cs}$ ($Z=55, N=78$, near-degenerate $0g_{7/2}$–$1d_{5/2}$ doublet with prescription- and gap-dependent occupation rearrangement, quadrupole collectivity, $2p$-$2h$ tensor correlations) and $^{87}\text{Rb}$ ($Z=37, N=50$, $pf$–$g_{9/2}$ mixing) with consistently $m_q$-varied chiral NN+3N forces.
3. Full consistent N$^3$LO chiral EFT 2BC (including short-range LECs $d_{8,9,21}'$, $d_8'$ tensor and contact pieces, and momentum-space regulator matching to the NN+3N force) and dynamical calculation of the $m_q$-dependence of the $2p$-$2h$ tensor orbital shift $\delta g_l^{\rm IV}$ and $\Delta$-hole Landau–Migdal coupling $g'_{N\Delta}$.
4. Direct $N_f=2+1+1$ lattice-QCD determinations of the strange-quark-mass derivatives $\partial\ln\mu_{p,n}/\partial\ln m_s$ at the physical point (resolving the sign disagreement between Xiao 2018 exp Set I and lat Set I) and independent verification of $\kappa_{n,q}^{\rm run}$ across multiple lattice discretizations.

---

## 8. Reproduction

All code and JSON outputs are in this directory:
- `nucleon_inputs.py` $\to$ `nucleon_inputs.json` (self-contained)
- `racah_2bc.py` (exact 4D unit test, $^3\text{H}$, 12-nucleus Miyagi benchmark)
- `m1_rpa.py` (coupled p-n M1 QRPA, $\Delta N_{\max}=0,2,4,6$ and radial-grid convergence, FT2006 linearity check)
- `compute_K_coefficients.py` $\to$ `results_summary.json` (~150 s on 1 CPU core)

One-line reproduction command (1 CPU core, $<0.5\,\text{GB}$ RAM):
```bash
bash reproduce.sh
```
