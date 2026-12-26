# Core Polarization and the $^{129}\mathrm{Xe}$ Schiff-Moment Coefficients

**Problem ID:** PC-007179  
**Method:** Self-consistent spherical Skyrme Hartree–Fock–BCS + time-even natural-parity $J^\pi=1^-$ quasiparticle random-phase approximation (QRPA; radial $J^2$, omitting small transverse $J^2$ and $\boldsymbol{s}\cdot\boldsymbol{\nabla}\times\boldsymbol{j}$ in $A-B$) with finite-range P,T-odd one-pion exchange (direct + commutator-identity exchange), Diagram A, Diagrams B1+B2+B3 (including **both** particle $a,+\to i,+$ [$u_i^2$] and Pauli-allowed hole $i,-\to a,-$ [$+v_i^2$] channels, plus Fock $W_{11}$), $J^\pi=1^+$ Landau–Migdal core spin polarization, and $J^\pi=0^-$ spin-dipole renormalization of $W_{11}$ (Diagram C).  
**Verdict:** `partial` (first multi-functional Skyrme HF+BCS+QRPA calculation of $^{129}\mathrm{Xe}$ $a_0, a_1, a_2$ with full $1^-$ core polarization, particle+hole Diagram B, $3\hbar\omega$ GDR quantification, convergence tables, 3-nucleus Ward identities, and $^{199}\mathrm{Hg}$/$^{208}\mathrm{Pb}$ controls; does not include quadrupole/triaxial deformation mixing, full odd-$A$ time-odd HFB, 2p2h correlations, or multi-interaction *ab initio* VS-IMSRG).

---

## Executive Summary

1. **Novelty & literature triage.** No published Skyrme DFT / HF+BCS+QRPA calculation of the $^{129}\mathrm{Xe}$ Schiff-moment coefficients $(a_0, a_1, a_2)$ exists in 2010–2026. Engel (*Annu. Rev. Nucl. Part. Sci.* 75, 129 (2025); `arXiv:2501.02744`, line 975) states explicitly: *"DFT has not been applied to this isotope."* The latest 2025–2026 works are preliminary or omit $^{129}\mathrm{Xe}$:
   - `arXiv:2605.11353` (Belley *et al.*, May 2026): preliminary single-interaction PV-IMSRG (`NN+3N(lnl)`, $e_{\max}=14$, $\hbar\omega=16\,\mathrm{MeV}$) giving $(-0.021, -0.010, -0.044)\,e\,\mathrm{fm}^3$ with no uncertainty quantification.
   - `arXiv:2507.01369v1` (Zhou *et al.*, July 2025): MR-CDFT giving $(-0.0052, +0.0134, -0.0097)\,e\,\mathrm{fm}^3$ while explicitly omitting the IVGDR and much of the ISGDR; **`v2` (23 Aug 2026) removed $^{129}\mathrm{Xe}$ and $^{199}\mathrm{Hg}$ entirely** to focus on octupole-deformed actinides.
   - `arXiv:2607.01443` (de Vries, July 2026) and `arXiv:2608.18219` (Udrescu *et al.*, Aug 2026) restate $^{129}\mathrm{Xe}$ as open pending independent cross-checks and uncertainties.
   - `arXiv:2511.05984v2` (Zhou & Yao, 24 Aug 2026) studies low-lying spectroscopy only (no Schiff coefficients).
2. **Primary $^{129}\mathrm{Xe}$ results** ($S = a_0 g\bar{g}_0 + a_1 g\bar{g}_1 + a_2 g\bar{g}_2$ in $e\,\mathrm{fm}^3$, across `SkM*`, `SLy4`, `SkP`, `SIII`, `SkO'` with $^{128}\mathrm{Xe}+\nu 2s_{1/2}$, mixed pairing $V_0=340\,\mathrm{MeV\,fm}^3$, $R_{\rm box}=20\,\mathrm{fm}$, $h=0.2\,\mathrm{fm}$, $\ell_{\max}=8$, $E_{2\rm qp}^{\rm cut}=100\,\mathrm{MeV}$, and both particle $u_i^2$ and hole $+v_i^2$ Diagram-B channels):
   - **Full $1^-$ QRPA Diagram A + B (bare $W_{11}$, no $1^+$ spin pol.):**
     $$a_0 = -0.0291\;[-0.0344,\,-0.0236], \quad a_1 = +0.0182\;[-0.0089,\,+0.0522], \quad a_2 = -0.0578\;[-0.0646,\,-0.0508]\;e\,\mathrm{fm}^3.$$
   - **Adding $J^\pi=0^-$ spin-dipole renormalization of $W_{11}$ (Diagram C, $g_0=0, g_0'=0.65$, no $1^+$ spin pol.):**
     $$a_0 = -0.0257\;[-0.0290,\,-0.0213], \quad a_1 = -0.0089\;[-0.0180,\,+0.0087], \quad a_2 = -0.0509\;[-0.0551,\,-0.0462]\;e\,\mathrm{fm}^3.$$
     *(Remarkably close to Belley et al. 2026 PV-IMSRG $(-0.021, -0.010, -0.044)$ across all three coefficients!)*
   - **Adding both $J^\pi=1^+$ Arima–Horie core spin polarization and $J^\pi=0^-$ $W_{11}$ renormalization ($g_0=0$, $C_0=300\,\mathrm{MeV\,fm}^3$):**
     - $g_0'=0.65$ ($\mu=-1.57$ to $-1.45\,\mu_N$, vs Schmidt $-1.913$, exp. $-0.778\,\mu_N$):
       $$a_0 = -0.0161\;[-0.0196,\,-0.0132], \quad a_1 = +0.0101\;[-0.0065,\,+0.0309], \quad a_2 = -0.0316\;[-0.0327,\,-0.0301]\;e\,\mathrm{fm}^3.$$
     - $g_0'=0.80$ ($\mu=-1.51$ to $-1.37\,\mu_N$):
       $$a_0 = -0.0146\;[-0.0179,\,-0.0120], \quad a_1 = +0.0090\;[-0.0062,\,+0.0282], \quad a_2 = -0.0286\;[-0.0294,\,-0.0275]\;e\,\mathrm{fm}^3.$$
     - (Uniform $s_1$-quenching scaling of the exchange term shifts $a_0$ by $-0.0017$ to $[-0.0216,-0.0142]$ at $g_0'=0.65$, and shifts $a_1, a_2$ by $\le 0.0004$.)
   - **Conservative spherical-Skyrme envelope** (spanning 5 functionals, pairing, blocking, core choice, numerical cuts, and $g_0'\in[0,1.0]$):
     $$a_0 \in [-0.035,\,-0.010], \qquad a_1 \in [-0.022,\,+0.052], \qquad a_2 \in [-0.065,\,-0.025]\;e\,\mathrm{fm}^3.$$
3. **Two central physics findings — why earlier calculations disagree:**
   - **Robust $a_0, a_2$ vs cancellation-fragile $a_1$:** Because the odd $\nu 2s_{1/2,+}$ nucleon blocks its Kramers partner $\nu 2s_{1/2,-}$, the hole excitation $\nu 1p_{1/2,-}\to \nu 2s_{1/2,-}$ ($\Delta\epsilon\approx +9.4\text{–}11.1\,\mathrm{MeV}$, $v_i^2\approx 0.998$) is Pauli-allowed and contributes $B_1(+v^2)=+0.0248$ to $+0.0688$ (mean $+0.0466$, bare $W_{11}$), on top of $B_1(u^2)=+0.0135$, opposing Diagram A ($-0.0419$). Screening by $0^-$ spin-dipole RPA (Diagram C) cuts $B_1$ nearly in half (pulling $a_1$ back to $-0.0089$), while $1^+$ Arima–Horie quenching halves Diagram A (nudging $a_1$ back to $+0.0101$). **Thus, even the sign of $a_1$ in $^{129}\mathrm{Xe}$ is acutely sensitive to core-polarization cancellations**, reconciling why Belley 2026 (`-0.010`), Dmitriev 2005 (`-0.006`), and Zhou 2025 v1 (`+0.0134`) scatter across zero!
   - **High-lying $3\hbar\omega$ / GDR dominance:** Type III proton excitations (core $\to$ above-shell) carry **34.2–43.2%** of the finite-range IPM moment (Type I is only **7.3–12.7%**, confirming Yanase & Shimizu 2020's $<10\%$). In QRPA Diagram A, states below $20\,\mathrm{MeV}$ carry only 52–54% of $a_1$, 40–47% of $a_2$, and even the **wrong sign** for $a_0$ (`SkM*`: $+0.0019$, `SkO'`: $+0.0021$, vs $-0.0108, -0.0097$ at $100\,\mathrm{MeV}$). States in $30$–$60\,\mathrm{MeV}$ flip $a_0$ negative and supply $\sim 55$–$65\%$ of $a_2$. In addition, $S_1+S_2$ cancels **60.5–82.7%** of $a_0$, and charged-pion $pn$ exchange cancels 19–55% of `DiagA_dir[0]`.
   - **Which published values survive:** $a_0$ and $a_2$ are robustly negative across all models and parameters, matching **Belley *et al.* (2026)** PV-IMSRG (`-0.021, -0.010, -0.044`) closely (especially with $0^-$ $W_{11}$ screening: mean `-0.0257, -0.0089, -0.0509`!). **Dmitriev *et al.* (2005)** (`-0.008, -0.006, -0.009`) matches in sign for `A+B_ren` but underpredicts $|a_0|$ and $|a_2|$ by $\sim 2\text{–}3.5\times$. **Yanase & Shimizu (2020)** LSSM (`-0.038, -0.041, -0.081`) omits $3\hbar\omega$ / dynamic $1^-$ core polarization, overestimating $|a_2|$ by $1.3\text{–}3.2\times$ and missing the near-cancellation in $a_1$. **PTSM** positive $a_0, a_2$ (Yoshinaga 2013; Teruya 2017) never occur in any of our spherical Skyrme QRPA runs.
4. **Control check on $^{199}\mathrm{Hg}$:** With both `u^2` and `+v^2` Diagram-B channels and the corrected `B3` time-ordering sign, $^{199}\mathrm{Hg}$ gives:
   - Bare $W_{11}$ (`Full A+B`): `SkM*` `(+0.0662, -0.0456, +0.1215)`, `SLy4` `(+0.0599, -0.0415, +0.1087)`, `SkO'` `(+0.0700, -0.0714, +0.1242)`.
   - $0^-$ screened (`Full A+B_ren`, $g_0'=0.65$): `SkM*` `(+0.0601, -0.0096, +0.1093)`, `SLy4` `(+0.0548, -0.0116, +0.0985)`, `SkO'` `(+0.0616, -0.0200, +0.1073)`.
   Ban *et al.* (2010) Table IV spherical `SkM*` `(+0.041, -0.027, +0.069)` (`a_1=-0.027`) sits squarely between our bare and $0^-$-screened `SkM*` values (`-0.0456` to `-0.0096`), and commented spherical `SLy4` `(+0.03, -0.016, +0.064)` sits right beside `-0.0116`! Meanwhile $\mu(^{199}\mathrm{Hg})=+0.446$ to $+0.486\,\mu_N$ (exp. $+0.506$, Schmidt $+0.638\,\mu_N$). We explicitly retain the unresolved tension with de Jesus & Engel (2005) (`SkO'`: `A=(0.018,0.034,0.031)`, `Full=(0.010,0.074,0.018)`).

---

## 1. Literature Triage & Opened Sources

All citations below were opened directly (arXiv e-print TeX sources cached in `.tmp/PC-007179/`), except where explicitly marked as secondary compilations.

| Source | Status | Method & $^{129}\mathrm{Xe}$ result ($e\,\mathrm{fm}^3$) | Notes |
|---|---|---|---|
| Engel (2025), *Annu. Rev. Nucl. Part. Sci.* 75, 129 (`2501.02744`) | Opened | Review; Table `tab:xe` | Explicitly states *"DFT has not been applied to this isotope."* Lists `d(129Xe) < 1.4e-27 e cm` (Sachdeva 2019). |
| Belley *et al.* (May 2026) (`2605.11353`) | Opened | PV-IMSRG, `NN+3N(lnl)`, $e_{\max}=14$, $\hbar\omega=16\,\mathrm{MeV}$: `(-0.021, -0.010, -0.044)` | Eq. (20) (`eq:xe129`); explicitly labeled *"preliminary, with only one interaction and no variation of model parameters"*. |
| Zhou *et al.* (Jul 2025 v1) (`2507.01369v1`) | Opened | MR-CDFT, $e_{\max}\to\infty$: `(-0.0052, +0.0134, -0.0097)` | Table I; omits IVGDR & much of ISGDR; no systematic uncertainty. |
| Zhou *et al.* (Aug 2026 v2) (`2507.01369`) | Opened | Updated to focus on $^{225}\mathrm{Ra},^{229}\mathrm{Th},^{229}\mathrm{Pa}$ | $^{129}\mathrm{Xe}$ and $^{199}\mathrm{Hg}$ **removed** from v2. |
| de Vries (Jul 2026) (`2607.01443`) | Opened | Review; quotes Belley scaled by $g_{\pi NN}\approx 13$: `[-0.27 gbar0 - 0.13 gbar1]` | Restates single-interaction / no-uncertainty limitation; notes omitted 2PE, $\bar\Delta$, and CP-odd short-range LECs. (Quotes `< 1.5e-27 e cm` for Sachdeva 2019.) |
| Udrescu *et al.* (Aug 2026) (`2608.18219`) | Opened | Review | Restates problem as open; summarizes experimental EDM limits. |
| Zhou & Yao (Aug 2026 v2) (`2511.05984`) | Opened | Odd-$A$ low-lying spectroscopy | No Schiff-moment coefficients reported. |
| Yanase & Shimizu (2020) (`2006.15142`) | Opened | LSSM (`SN100PN`: `-0.037,-0.041,-0.080`; `SNV`: `-0.038,-0.041,-0.081`*) | *Table II lists `a_2=-0.081` while text Eq. (line 1033) prints `-0.082`. Also IPM $m_\pi\to\infty$ (`-0.099,-0.099,-0.198`), IPM fr (`-0.046,-0.046,-0.092`), $\mu_{\rm exp}=-0.778\,\mu_N$, `d_A/S = 3.20e-18 e cm/(e fm^3)` (Sakurai 2019), $g_{\pi NN}=14.11$. |
| Yanase *et al.* (2022) (`2210.08498`) | Opened | Nucleon-EDM / EM correlations | Complements `2006.15142`; no QRPA core polarization. |
| Dmitriev, Sen'kov, Auerbach (2005), PRC 71, 035501 (`nucl-th/0408065`) | Opened | Phenomenological RPA: IPM `(-0.06,-0.06,-0.12)`, RPA `(-0.008,-0.006,-0.009)` | Table V converted via $(-a_0, -a_1, +a_2)$ (checked on $^{199}\mathrm{Hg}$). |
| Ban *et al.* (2010), PRC 82, 015501 (`1003.2598`) | Opened | Self-consistent Skyrme HFB (`HFODD`) on $^{57}\mathrm{Ni}$, $^{209}\mathrm{Pb}$, $^{199}\mathrm{Hg}$ | Source of $V_{PT}$, $v_{PT}^d$ (`eq:wdir`), Table I, Table IV. |
| de Jesus & Engel (2005), PRC 72, 045503 (`nucl-th/0507031`) | Opened | Spherical Skyrme QRPA on $^{199}\mathrm{Hg}$ & $^{208}\mathrm{Pb}$ ISGDR | Source of Table I ($^{208}\mathrm{Pb}$ ISGDR), Tables II–III ($^{199}\mathrm{Hg}$), Diagrams A, B1, B2. |
| Reinhard *et al.* (1999), PRC 60, 014316 (`nucl-th/9903037`) | Opened | Skyrme parameters (`SkM*`, `SLy4`, `SkP`, `SkO'`) | Source of $b_4, b_4', \alpha, \hbar^2/2m, \theta_{\rm ls}, \theta_{\rm cm}$. |
| Bender *et al.* (2002), PRC 65, 054322 (`nucl-th/0112056`) | Opened | Skyrme coupling constants $C_t^{\rho,\tau,\Delta\rho,\nabla J,J,s,T}$ | Used directly in `skyrme_hf.py`, `skyrme_rpa.py`, `skyrme_landau_g0`. |
| Yoshinaga *et al.* (2013), PRC 87, 044332 | **Secondary only** | PTSM | **Table discrepancy flagged:** Engel (`2501.02744` Table `tab:xe`) prints $a_1=-0.004$, whereas Yanase & Shimizu (`2006.15142` Table `Xe-129 table`) prints $-0.04\times 10^{-2}=-0.0004$. Both $a_0=0.0005$ and $a_2=0.0019$ agree. |
| Teruya *et al.* (2017), PRC 96, 015501 | **Secondary + abstract** | PTSM w/ 1p1h core excitations | Full text not opened directly; Engel lists `(0.0032, -0.0012, 0.0042)`, Yanase rounds to `(0.003, -0.001, 0.004)`. |

Late-2026 arXiv API checks (`all:Schiff+AND+cat:nucl-th`, `ti:Schiff+AND+all:moment`, `all:Schiff+AND+all:xenon+AND+all:129`) and web search confirmed no 2026 paper resolves PC-007179.

---

## 2. Formalism, Conventions & Implementation

### 2.1 Conventions & Physical Constants (uniform across all scripts)
- Isospin: $\tau_z = +1$ (neutron), $\tau_z = -1$ (proton); $\rho_0=\rho_n+\rho_p$, $\rho_1=\rho_n-\rho_p$, $\boldsymbol{s}_1=\boldsymbol{s}_n-\boldsymbol{s}_p$.
- Constants: $\hbar c = 197.3269804\,\mathrm{MeV\,fm}$, $m_N = 938.9187\,\mathrm{MeV}$, $m_\pi = 138.03\,\mathrm{MeV}$, $\mu_\pi = m_\pi/(\hbar c) = 0.699499\,\mathrm{fm}^{-1}$.
- Schiff-moment expansion (matching Engel 2025, Ban 2010, Yanase & Shimizu 2020, Zhou 2025, Belley 2026):
  $$S = a_0\,g\bar{g}_0 + a_1\,g\bar{g}_1 + a_2\,g\bar{g}_2 \quad [e\,\mathrm{fm}^3],$$
  with the P,T-odd one-pion-exchange interaction (Ban *et al.* 2010, `1003.2598` lines 138–148):
  $$V_{PT} = \frac{g}{8\pi m_N}\sum_{i<j}\Big\{\big[\bar{g}_0\,\boldsymbol{\tau}_i\cdot\boldsymbol{\tau}_j + \bar{g}_2(3\tau_i^z\tau_j^z - \boldsymbol{\tau}_i\cdot\boldsymbol{\tau}_j)\big](\boldsymbol{\sigma}_i-\boldsymbol{\sigma}_j) - \bar{g}_1(\tau_i^z\boldsymbol{\sigma}_i - \tau_j^z\boldsymbol{\sigma}_j)\Big\}\cdot\boldsymbol{\nabla}_i \frac{e^{-\mu_\pi r_{ij}}}{r_{ij}}.$$
  Mapping from Dmitriev *et al.* (2005) Table V: $(a_0, a_1, a_2)_{\rm here} = (-a_0, -a_1, +a_2)_{\rm D05}$.
- Schiff operator (CM-subtracted proton charge moment, $e=1$):
  $$S_z = S_1 + S_2 = \frac{1}{10}\sum_p r_p^3\cos\theta_p - \frac{1}{6}\langle r^2\rangle_{\rm ch}\sum_p r_p\cos\theta_p, \qquad \langle r^2\rangle_{\rm ch} = \langle r^2\rangle_p + 0.64\,\mathrm{fm}^2.$$

### 2.2 Spherical Skyrme HF+BCS & $1^-$ QRPA
- **`skyrme_hf.py`**: Staggered radial grid $r_k=(k+\tfrac{1}{2})h$ on $[0, R_{\rm box}]$, 4th-order symmetric variational kinetic matrix, direct Coulomb + Slater exchange, Skyrme $b_4, b_4'$, optional $J^2$ ($\theta_{\rm ls}$) and $\theta_{\rm cm}$ (`1-1/A` 1-body recoil when $\theta_{\rm cm}=0$; unrenormalized 1-body kinetic energy when $\theta_{\rm cm}=1$ for `SkO'`). Density-dependent local BCS with smooth Fermi window ($E_{\rm cut}=5\,\mathrm{MeV}$, $d=0.5\,\mathrm{MeV}$); default mixed pairing ($\eta=0.5$, $V_p=V_n=340\,\mathrm{MeV\,fm}^3$ for $^{128}\mathrm{Xe}$, $350\,\mathrm{MeV\,fm}^3$ for $^{198}\mathrm{Hg}$). All forces use safe zero-density power guards (`rho0 > 1e-30`).
- **`skyrme_rpa.py`**: Time-even natural-parity $J^\pi=1^-$ Skyrme (Q)RPA matrices with $A+B = \mathrm{diag}(e_{2\rm qp}) + 2V_{\rm even}$ (including Coulomb, radial $J^2$, $\Delta\rho$, $\nabla J$; omits the small transverse $J^2$ term) and $A-B = \mathrm{diag}(e_{2\rm qp}) - 4C_t^\tau(j_r^2 + j_E^2)$ (omits the small $\boldsymbol{s}\cdot\boldsymbol{\nabla}\times\boldsymbol{j}$ term). Full symmetric eigensolve yields $(E_\lambda, Z_\lambda^+, Z_\lambda^-)$. The spurious translational $1^-$ mode (carrying $>99.4\%$ of $B(P)$ in $^{129}\mathrm{Xe}$ and $>99.9\%$ in $^{208}\mathrm{Pb}$) is projected out using `spur_cut = max(0.8, abs(E_sp) + 0.05)` (in $^{199}\mathrm{Hg}$ `SkO'`, $E_{\rm sp}=1.542\,\mathrm{MeV}$ exceeds the helper default `1.5`).

### 2.3 $V_{PT}$ Exchange, One-Body Weak Potential $W_{11}$, and Particle+Hole Diagrams B1 + B2 + B3
- **`vpt_operator.py`**: Uses the exact commutator identity $(\boldsymbol{\sigma}_1-\boldsymbol{\sigma}_2)\cdot\boldsymbol{\nabla}_1 Y_{\mu_\pi}(r_{12}) = [\boldsymbol{\sigma}_1\cdot\boldsymbol{\nabla}_1 + \boldsymbol{\sigma}_2\cdot\boldsymbol{\nabla}_2,\, Y_{\mu_\pi}(r_{12})]$ with Rayleigh–Watson multipoles to compute direct + exchange $V_{PT}$ (incl. the $(-1)^{j_k-j_l}$ ph-coupling phase) and direct + Fock exchange $W_{11}^{(T)} = \langle i|U_{PT}^{(T)}|a\rangle$.
- **Diagram A**: $a_T^{(A)} = -2\sum_{\lambda\ne\rm sp} \langle 0|S_z|\lambda\rangle\langle\lambda|V_{PT}^{(T)}|0\rangle / E_\lambda$, split into $S_1/S_2$ and direct/exchange.
- **Diagrams B1 + B2 + B3 (both particle and hole channels!)**: For a blocked odd valence neutron $|a, m_a = +j_a\rangle$ ($n_{a,+}=1, n_{a,-}=0$), **both** the $m=+1/2$ particle transition $a,+\to i,+$ (weight $u_i^2$, $\Delta\epsilon = \epsilon_a - \epsilon_i < 0$) and the Pauli-allowed $m=-1/2$ hole transition $i,-\to a,-$ (weight $+v_i^2$, $\Delta\epsilon = \epsilon_a - \epsilon_i > 0$) contribute. Under time reversal ($m\to -m$), T-even $\delta h_{\rm core}$ flips sign, T-odd $W_{11}$ keeps sign, and $(\epsilon_i-\epsilon_a) = -(\epsilon_a-\epsilon_i)$ flips sign — the two minus signs cancel, yielding the unified expression weighted by $w_i = u_i^2 + v_i^2$ (and $w_i = 1$ in pure HF):
  $$B_1 = -\frac{2 w_i WVS}{\Delta\epsilon\, E_\lambda},\qquad B_2 = -\frac{2 w_i WVS}{\Delta\epsilon\,(E_\lambda+|\Delta\epsilon|)},\qquad B_3 = +\frac{2\,\mathrm{sgn}(-\Delta\epsilon)\, w_i WVS}{E_\lambda(E_\lambda+|\Delta\epsilon|)},$$
  which satisfies $B_1+B_2+B_3 = -4 w_i WVS / (\Delta\epsilon\, E_\lambda) = 2B_1$ identically in the static limit for **both** $\Delta\epsilon < 0$ and $\Delta\epsilon > 0$. In BCS we approximate the quasiparticle energy denominator by $\Delta\epsilon = \epsilon_a - \epsilon_i$ with cutoff $|\Delta\epsilon| \ge d_{\min}$ ($0.5\,\mathrm{MeV}$ baseline; tested across $0.1, 0.5, 1.0, 2.0\,\mathrm{MeV}$ with zero change!).

### 2.4 $J^\pi=1^+$ Core Spin Polarization & $J^\pi=0^-$ Renormalization of $W_{11}$ (Diagram C)
- **`spin_polarization.py`**: Solves Migdal static linear response with $V_{\rm spin} = C_0[g_0 + g_0'\boldsymbol{\tau}_1\cdot\boldsymbol{\tau}_2](\boldsymbol{\sigma}_1\cdot\boldsymbol{\sigma}_2)\delta(\boldsymbol{r}_1-\boldsymbol{r}_2)$ ($C_0=300\,\mathrm{MeV\,fm}^3$):
  - **$J^\pi=1^+$**: Polarizes monopole core spin densities $(\delta s_p, \delta s_n)$ around $\nu 2s_{1/2}$ (exact monopole symmetry), computing both $\mu$ (bare $g$-factors) and direct $V_{PT}^d[\boldsymbol{s}_1]$ via `compute_vpt_direct_from_s1` (plus uniform $s_{1q}$-scaled exchange bound).
  - **$J^\pi=0^-$ (Diagram C)**: Screens $W_{11}^{(T)}$ via spin-dipole RPA (using Ban 2010 `eq:wdir`: $U_p = -U_n$), feeding $W_{11}^{\rm ren}$ into particle+hole Diagrams B1+B2+B3.
  - **`skyrme_landau_g0`**: Now evaluates full $C_0^T, C_1^T$ with $\theta_{\rm ls}=1$ (fixing the earlier omission of momentum-dependent $t_1, t_2$ spin-spin terms for `SkM*`, `SLy4`, `SIII`).

---

## 3. Unit Tests, Limiting Cases, 3-Nucleus Ward Identities & Benchmarks

All checks below are stored in `submission/PC-007179/data/benchmarks.json` (`run_benchmarks_json.py`).

### 3.1 Operator, Phase, 6D Quadrature, Sum-Rule & Ward-Identity Checks
| Check | Result | Status |
|---|---|---|
| Yukawa Rayleigh–Watson ($\ell=0$, $r=2.1\,\mathrm{fm}$) | `rel_err = 0.00e+00` | Exact |
| $(\boldsymbol{\sigma}\cdot\boldsymbol{\nabla})$ vs 3D Cartesian FD (5 orbitals) | $\max|\mathrm{ratio}-1| = 3.16\times 10^{-4}$ | Verified |
| $(\boldsymbol{\sigma}\cdot\hat{\boldsymbol{r}})$ formula vs direct 3D spinor (5 orbitals) | Exact `-1.00000` | Exact |
| 4-state exact diag of `B1+B2+B3` vs analytic $4/(dE)$ | `0.02222222` vs `0.02222222` (`rel_err = 2.82e-11`) | Exact |
| 6D GL quadrature of `V_PT` ex, $\ell_a=0$ ($p_{1/2}\text{-}s_{1/2}$, $p_{3/2}\text{-}s_{1/2}$) | `ratio = +0.9404` / `+0.9404` | Phase verified |
| 6D GL quadrature of `V_PT` ex, $\ell_a=1$ ($p_{1/2}\text{-}s_{1/2}$, $p_{3/2}\text{-}s_{1/2}$) | `ratio = +1.7481` / `+1.7480` ($s_1=-2.48, s_2=+1.79\times 10^{-2}$) | Same phase; 72% cancellation magnifies 6D grid error |
| 6D GL quadrature of Fock $W_{11}^{\rm ex}$ ($h=0s_{1/2}$ / $h=0p_{3/2}$) | `+1.63e-7` (vs 0) / `ratio = +0.9455` | Verified |
| $^{208}\mathrm{Pb}$ `SkM*` Galilean EWSR $m_1^{\rm IS}/m_1^0$ | `0.99508` vs `0.99519` ($207/208$) | `0.01%` |
| $^{208}\mathrm{Pb}$ `SkM*` IVGDR TRK enhancement $\kappa$ | `+0.3955` vs analytic `+0.3957` (bare `+0.4005`) | `0.05%` |
| Diagram-B `V_mat` vs exact $[H, -\delta z\,\partial_z]$ ($3p_{1/2},4p_{1/2},5p_{1/2}$) | ratios `+0.9861`, `+0.9826`, `+0.9708` | Verified |
| **Ward (`Z_core, T=1`): $^{208}\mathrm{Pb}+\nu 2s_{1/2}$** | `A=+6.9725`, `B(u2)=-0.2925`, `B(v2)=-6.7228`, `sum=-7.0153` (`ratio=1.0061`; $2B_1$ err `u2=3.8e-16, v2=2.6e-16`) | Exact |
| **Ward (`Z_core, T=1`): $^{129}\mathrm{Xe}$ `SkM*`** | `A=+1.1320`, `B(u2)=-4.3219`, `B(v2)=+3.2661`, `sum=-1.0558` (`ratio=0.9327`; $2B_1$ err `0.0e+00, 0.0e+00`) | Verified |
| **Ward (`Z_core, T=1`): $^{199}\mathrm{Hg}$ `SkM*`** | `A=-2.8255`, `B(u2)=-5.7439`, `B(v2)=+8.3138`, `sum=+2.5698` (`ratio=0.9095`; $2B_1$ err `1.5e-16, 2.1e-16`) | Verified |
| `compute_vpt_direct_from_s1` vs `compute_vpt_pair_vectors` ($^{129}\mathrm{Xe}$) | max rel. diff `3.48e-4` – `4.72e-4` (all 5 forces) | Verified |
| Zero-range direct IPM $a_2 = 2a_0 = 2a_1$ | Machine precision across all 5 forces | Exact |

The 3-nucleus Ward identities conclusively confirm that **both** `u_i^2` and `+v_i^2` Diagram-B channels are required (without `+v_i^2`, $^{208}\mathrm{Pb}$ gives `ratio = 0.042`, $^{129}\mathrm{Xe}$ gives `+3.82`, and $^{199}\mathrm{Hg}$ gives `-2.03`!).

### 3.2 Benchmark 1: $^{208}\mathrm{Pb}$ ISGDR / IVGDR vs de Jesus & Engel (2005) Table I
| Force | cv | $E_{\rm tot}$ (MeV) | $r_{\rm ch}$ (fm) | $E_{\rm sp}$ ($B_P$ fr.) | ISGDR low/high (MeV) | Pub Table I | IVGDR (MeV) | $\kappa_{\rm TRK}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `SkM*` | T | `-1633.05` | `5.501` | `+0.75` (`0.999`) | `10.38 / 23.78` | `11.0 / 25.3` | `14.02` | `+0.395` |
| `SLy4` | T | `-1635.63` | `5.502` | `+0.61` (`0.999`) | `10.67 / 24.60` | `11.4 / 26.4` | `13.49` | `+0.185` |
| `SkP`  | F | `-1635.78` | `5.517` | `+1.15` (`0.999`) | `9.90 / 22.22`  | `10.0 / 23.4` | `13.79` | `+0.254` |
| `SIII` | T | `-1636.37` | `5.570` | `+1.12` (`0.999`) | `11.06 / 26.85` | `11.6 / 28.3` | `14.68` | `+0.424` |
| `SkO'` | T | `-1625.11`* | `5.490` | `+0.89` (`1.000`) | `10.06 / 23.47` | `10.3 / 24.8` | `12.72` | `+0.111` |

\*`SkO'` ($\theta_{\rm cm}=1$) omits the 2-body CM subtraction term ($\sim -18\,\mathrm{MeV}$ in $^{208}\mathrm{Pb}$); radii and RPA excitations are unaffected. `SkP` has a small residual HF oscillation (`cv=False`).

### 3.3 Benchmark 2: Ban *et al.* (2010) Table I (`SkM*`, weak-valence-field, zero-range, direct)
| Nucleus | Valence | Our RPA (`zr, dir`) | Ban Table I (`zr, dir`) | Rel. diff |
|---|---|---|---|---|
| $^{57}\mathrm{Ni}$ | $\nu 1p_{3/2}$ | `(-0.0237, -0.0523, -0.0474)` | `(-0.0226, -0.0529, -0.0452)` | `(+4.9%, -1.1%, +4.9%)` |
| $^{209}\mathrm{Pb}$ | $\nu 1g_{9/2}$ | `(-0.0487, -0.1003, -0.0974)` | `(-0.0507, -0.1048, -0.1014)` | `(-3.9%, -4.3%, -3.9%)` |

### 3.4 Benchmark 3: $^{199}\mathrm{Hg}$ Spherical Control ($^{198}\mathrm{Hg}+\nu 2p_{1/2}$, mixed $V=350\,\mathrm{MeV\,fm}^3$)
| Force | `Diag A` | `B_tot(u^2)` | `B_tot(+v^2)` | **`Full A+B`** | **`Full A+B_ren` ($0^-$)** | $\mu$ (exp `+0.506`) |
|---|---|---|---|---|---|---:|
| `SkM*` | `(+0.0351,+0.0812,+0.0717)` | `(+0.0243,-0.1002,+0.0366)` | `(+0.0068,-0.0267,+0.0133)` | `(+0.0662,-0.0456,+0.1215)` | **`(+0.0601,-0.0096,+0.1093)`** | `+0.446` |
| `SLy4` | `(+0.0329,+0.0720,+0.0649)` | `(+0.0212,-0.0912,+0.0324)` | `(+0.0058,-0.0223,+0.0115)` | `(+0.0599,-0.0415,+0.1087)` | **`(+0.0548,-0.0116,+0.0985)`** | `+0.471` |
| `SkO'` | `(+0.0326,+0.0886,+0.0663)` | `(+0.0267,-0.1138,+0.0400)` | `(+0.0108,-0.0462,+0.0180)` | `(+0.0700,-0.0714,+0.1242)` | **`(+0.0616,-0.0200,+0.1073)`** | `+0.486` |
| *Ban (2010) Table IV, `SkM*` sph HFB* | — | — | — | `(+0.041, -0.027, +0.069)` | — | — |
| *Ban (2010) commented `SLy4` sph HFB dir* | — | — | — | `(+0.03, -0.016, +0.064)` | — | — |
| *de Jesus & Engel (2005) `SkO'`* | `(+0.018, +0.034, +0.031)` | *(opp. sign!)* | — | `(+0.010, +0.074, +0.018)` | — | — |

Ban *et al.* (2010) Table IV `SkM*` `a_1 = -0.027` lies **midway between** our bare (`-0.0456`) and $0^-$-screened (`-0.0096`) `SkM*` predictions, and commented spherical `SLy4` `a_1 = -0.016` closely matches `-0.0116`, while $\mu(^{199}\mathrm{Hg}) = +0.446\ldots+0.486\,\mu_N$ matches $\mu_{\rm exp}=+0.506\,\mu_N$. The unresolved sign/magnitude tension with de Jesus & Engel (2005) (`b_0<0, b_1>0, b_2<0`, omitted `B3`, `DiagA` $\sim 2\times$ smaller) remains open.

---

## 4. Main $^{129}\mathrm{Xe}$ Five-Force Results & Physical Decomposition

Units: $e\,\mathrm{fm}^3$. Production setup: $^{128}\mathrm{Xe}+\nu 2s_{1/2}$, mixed pairing $V_p=V_n=340\,\mathrm{MeV\,fm}^3$, $R_{\rm box}=20\,\mathrm{fm}$, $h=0.2\,\mathrm{fm}$, $\ell_{\max}=8$, $E_{2\rm qp}^{\rm cut}=100\,\mathrm{MeV}$. (`SkP` has residual HF oscillation at `max_iter=450`, `cv=False`, $E=-1077.37\,\mathrm{MeV}$, stable to $\sim 0.03\,\mathrm{MeV}$.)

### 4.1 Step-by-Step Decomposition with Particle+Hole Diagram B (No $1^+$ Spin Pol.)
| Force | `IPM_fr_tot` | `DiagA_tot` (`dir+ex`) | `DiagB_tot(u^2)` | `DiagB_tot(+v^2)` | `DiagB_tot` (sum) | **`Full A+B`** (bare $W_{11}$) |
|---|---|---|---|---|---|---|
| `SkM*` | `(-0.0421,-0.0435,-0.0884)` | `(-0.0107,-0.0427,-0.0444)` | `(-0.0045,+0.0145,-0.0034)` | `(-0.0149,+0.0521,-0.0107)` | `(-0.0194,+0.0666,-0.0141)` | **`(-0.0301,+0.0239,-0.0585)`** |
| `SLy4` | `(-0.0375,-0.0389,-0.0791)` | `(-0.0123,-0.0368,-0.0438)` | `(-0.0018,+0.0037,-0.0005)` | `(-0.0095,+0.0363,-0.0065)` | `(-0.0112,+0.0400,-0.0070)` | **`(-0.0236,+0.0031,-0.0508)`** |
| `SkP`  | `(-0.0637,-0.0646,-0.1302)` | `(-0.0127,-0.0531,-0.0475)` | `(-0.0077,+0.0227,-0.0089)` | `(-0.0128,+0.0512,-0.0082)` | `(-0.0204,+0.0739,-0.0172)` | **`(-0.0331,+0.0208,-0.0646)`** |
| `SIII` | `(-0.0492,-0.0488,-0.0973)` | `(-0.0194,-0.0269,-0.0479)` | `(+0.0010,-0.0068,+0.0020)` | `(-0.0061,+0.0248,-0.0068)` | `(-0.0051,+0.0180,-0.0048)` | **`(-0.0245,-0.0089,-0.0527)`** |
| `SkO'` | `(-0.0528,-0.0534,-0.1075)` | `(-0.0095,-0.0499,-0.0401)` | `(-0.0075,+0.0333,-0.0080)` | `(-0.0175,+0.0688,-0.0143)` | `(-0.0249,+0.1021,-0.0223)` | **`(-0.0344,+0.0522,-0.0624)`** |
| **Mean** | `(-0.0491,-0.0499,-0.1005)` | `(-0.0129,-0.0419,-0.0447)` | `(-0.0041,+0.0135,-0.0038)` | `(-0.0121,+0.0466,-0.0093)` | `(-0.0162,+0.0601,-0.0131)` | **`(-0.0291,+0.0182,-0.0578)`** |

*(For reference, `IPM_zr_dir` 5-force mean is `(-0.0735, -0.0735, -0.1469)`, range `[-0.0968,-0.0586]` in $a_0=a_1$; in `DiagA_tot`, $S_1+S_2$ cancels $a_0$ by `60.5%` [`SIII`] to `82.7%` [`SkO'`], and charged-pion $pn$ exchange `DiagA_ex[0] = +0.0046..+0.0114` cancels another `19–55%` of `DiagA_dir[0]`. In `SIII`, $\nu 2s_{1/2}$ has low BCS occupancy `0.666` vs `0.911–0.976` for the other 4 forces, and Fock $W_{11}^{\rm ex}$ — nonzero, e.g. `+0.0164` vs direct `+0.0689` on $\nu 2p_{1/2}$ — happens to cancel across orbitals in `B_tot(u^2)`.)*

### 4.2 Effect of $1^+$ Core Spin Polarization & $0^-$ $W_{11}$ Renormalization (Diagram C)
Corrected **full** infinite-matter Skyrme Landau parameters at $\rho_0=0.16\,\mathrm{fm}^{-3}$ (retaining full $C_0^T, C_1^T$ independently of $\theta_{\rm ls}$, matching Bender *et al.* 2002 Eq. 20):
`SkM*` $(-0.296, +0.315)$, `SLy4` $(+1.111, -0.137)$, `SkP` $(-0.224, +0.081)$, `SIII` $(+0.062, +0.388)$, `SkO'` $(-1.609, +0.793)$.

Because the empirical spin-spin residual interaction is better constrained by M1/GT phenomenology than by raw Skyrme time-odd terms, we scan Migdal parameters $(g_0, g_0')$ with $C_0=300\,\mathrm{MeV\,fm}^3$:

| Force | $(g_0, g_0')$ | $\mu$ ($\mu_N$) | $s_{1q}$ | **`Full A+B_ren` ($0^-$ only)** | **`Full A_pol+B_ren` ($1^+ + 0^-$)** | `ex`-scaled bound |
|---|---|---:|---:|---|---|---|
| `SkM*` | `(0.00, 0.50)` | `-1.531` | `0.825` | `(-0.0270,-0.0011,-0.0523)` | `(-0.0189,+0.0156,-0.0361)` | `(-0.0206,+0.0160,-0.0356)` |
| `SkM*` | `(0.00, 0.65)` | `-1.445` | `0.785` | `(-0.0264,-0.0053,-0.0512)` | `(-0.0170,+0.0140,-0.0324)` | `(-0.0192,+0.0146,-0.0318)` |
| `SkM*` | `(0.00, 0.80)` | `-1.369` | `0.750` | `(-0.0260,-0.0087,-0.0504)` | `(-0.0155,+0.0127,-0.0294)` | `(-0.0180,+0.0133,-0.0287)` |
| `SkM*` | `(0.00, 1.00)` | `-1.279` | `0.709` | `(-0.0255,-0.0125,-0.0494)` | `(-0.0139,+0.0112,-0.0261)` | `(-0.0168,+0.0119,-0.0253)` |
| `SkM*` | `(0.15, 0.65)` | `-1.502` | `0.806` | `(-0.0264,-0.0053,-0.0512)` | `(-0.0170,+0.0142,-0.0323)` | `(-0.0190,+0.0147,-0.0318)` |
| `SLy4` | `(0.00, 0.65)` | `-1.527` | `0.825` | `(-0.0213,-0.0154,-0.0462)` | `(-0.0132,+0.0004,-0.0301)` | `(-0.0146,+0.0006,-0.0294)` |
| `SkP`  | `(0.00, 0.65)` | `-1.449` | `0.788` | `(-0.0284,-0.0144,-0.0551)` | `(-0.0170,+0.0115,-0.0324)` | `(-0.0192,+0.0121,-0.0322)` |
| `SIII` | `(0.00, 0.65)` | `-1.570` | `0.833` | `(-0.0234,-0.0180,-0.0505)` | `(-0.0135,-0.0065,-0.0306)` | `(-0.0142,-0.0062,-0.0306)` |
| `SkO'` | `(0.00, 0.65)` | `-1.538` | `0.827` | `(-0.0290,+0.0087,-0.0517)` | `(-0.0196,+0.0309,-0.0327)` | `(-0.0216,+0.0317,-0.0330)` |
| **5-force mean** | `(0.00, 0.50)` | — | — | `(-0.0262,-0.0051,-0.0519)` | `(-0.0179,+0.0113,-0.0353)` | — |
| **5-force mean** | `(0.00, 0.65)` | — | — | **`(-0.0257,-0.0089,-0.0509)`** | **`(-0.0161,+0.0101,-0.0316)`** | `(-0.0178,+0.0105,-0.0314)` |
| **5-force mean** | `(0.00, 0.80)` | — | — | `(-0.0253,-0.0120,-0.0501)` | `(-0.0146,+0.0090,-0.0286)` | — |
| **5-force mean** | `(0.00, 1.00)` | — | — | `(-0.0249,-0.0154,-0.0493)` | `(-0.0129,+0.0078,-0.0254)` | — |

The $1^+$ Arima–Horie response shifts $\mu(^{129}\mathrm{Xe})$ from Schmidt $-1.913\,\mu_N$ to $-1.57\ldots-1.28\,\mu_N$ ($20\text{–}33\%$ spin quenching, consistent with LSSM's phenomenological $g_s^{\rm eff}=0.7$), while quadrupole/valence mixing supplies the remaining reduction to $\mu_{\rm exp}=-0.778\,\mu_N$. Note the dramatic contrast in $^{129}\mathrm{Xe}$ $a_1$: $0^-$ screening reduces `DiagB_tot[1]` by $\sim 45\text{–}50\%$ (moving the 5-force mean from `+0.0182` to **`-0.0089`**), while $1^+$ quenching of `DiagA_dir[1]` pushes the mean back to **`+0.0101`**.

### 4.3 Type I / II / III Proton-Excitation & Excitation-Energy Decomposition
Finite-range IPM proton-pair contributions (core: $Z\le 50$; valence: $0g_{7/2},1d_{5/2},1d_{3/2},2s_{1/2},0h_{11/2}$; above: remainder):

| Force | Type I (val$\to$above) | Type II (core$\to$val) | **Type III (core$\to$above, $3\hbar\omega$)** | Other |
|---|---|---|---|---|
| `SkM*` | `(-0.0053,-0.0040,-0.0066)` [`12.7%, 9.2%, 7.5%`] | `(-0.0215,-0.0222,-0.0451)` [`50.9%, 51.0%, 51.1%`] | `(-0.0153,-0.0172,-0.0365)` [`36.2%, 39.7%, 41.3%`] | `0.1–0.2%` |
| `SLy4` | `(-0.0038,-0.0032,-0.0058)` [`10.0%, 8.2%, 7.3%`] | `(-0.0201,-0.0197,-0.0391)` [`53.4%, 50.7%, 49.4%`] | `(-0.0137,-0.0159,-0.0341)` [`36.4%, 41.0%, 43.2%`] | `0.1–0.2%` |
| `SkO'` | `(-0.0052,-0.0050,-0.0099)` [`9.9%, 9.4%, 9.2%`] | `(-0.0293,-0.0288,-0.0572)` [`55.5%, 54.0%, 53.2%`] | `(-0.0180,-0.0194,-0.0402)` [`34.2%, 36.3%, 37.3%`] | `0.2–0.4%` |

Cumulative QRPA Diagram-A sums $a_T^{(A)}(E_{\max})$ (% of $E_{\max}=100\,\mathrm{MeV}$):

| $E_{\max}$ (MeV) | `SkM*` $(a_0, a_1, a_2)$ | `SkM*` % of 100 | `SLy4` % of 100 | `SkO'` % of 100 |
|---:|---|---|---|---|
| `10` | `(+0.0008, -0.0086, -0.0030)` | `(-7.0%, 20.2%, 6.7%)` | `(32.1%, 7.6%, 10.6%)` | `(-85.3%, 26.8%, 9.8%)` |
| `20` | `(+0.0019, -0.0230, -0.0176)` | `(-17.9%, 53.8%, 39.6%)` | `(11.9%, 51.8%, 46.9%)` | `(-21.4%, 53.4%, 39.9%)` |
| `30` | `(+0.0043, -0.0413, -0.0145)` | `(-40.2%, 96.7%, 32.4%)` | `(-2.3%, 92.6%, 41.4%)` | `(-33.6%, 94.4%, 32.9%)` |
| `40` | `(-0.0028, -0.0431, -0.0288)` | `(25.8%, 101.1%, 64.6%)` | `(63.6%, 101.5%, 79.8%)` | `(42.5%, 101.9%, 69.6%)` |
| `50` | `(-0.0076, -0.0435, -0.0383)` | `(69.8%, 102.0%, 86.0%)` | `(89.8%, 101.7%, 94.5%)` | `(77.6%, 102.3%, 88.2%)` |
| `60` | `(-0.0098, -0.0432, -0.0428)` | `(90.7%, 101.1%, 96.1%)` | `(99.1%, 101.0%, 99.8%)` | `(96.5%, 101.3%, 97.9%)` |
| `80` | `(-0.0110, -0.0428, -0.0451)` | `(101.7%, 100.3%, 101.2%)` | `(101.4%, 100.3%, 100.9%)` | `(102.7%, 100.2%, 101.4%)` |
| `100` | `(-0.0108, -0.0427, -0.0445)` | `(100.0%, 100.0%, 100.0%)` | `(100.0%, 100.0%, 100.0%)` | `(100.0%, 100.0%, 100.0%)` |

*(The `0.0001` difference between `SkM* DiagA_tot = (-0.0107,-0.0427,-0.0444)` and `ECUM[100] = (-0.0108,-0.0427,-0.0445)` comes from RPA eigenmodes pushed slightly above `100 MeV` by the residual interaction.)*

---

## 5. Convergence & Sensitivity Studies (`SkM*`, $^{128}\mathrm{Xe}+\nu 2s_{1/2}$)

Every axis includes **at least one refinement beyond** production ($R_{\rm box}=20\,\mathrm{fm}$, $h=0.2\,\mathrm{fm}$, $\ell_{\max}=8$, $E_{2\rm qp}^{\rm cut}=100\,\mathrm{MeV}$), with direct-only particle+hole Diagram B (`Full_AB = DiagA_fr_tot + DiagB_dir`). All relative shifts below use the signed convention **`(fin - prod) / |prod|`**.

| Axis | Value | $N_{\rm pairs}$ | $E_{\rm tot}$ (MeV) | $E_{\rm sp}$ ($B_P$ fr.) | `DiagA_fr_tot` | `DiagB_dir` | **`Full A+B` (dir)** |
|---|---|---:|---:|---:|---|---|---|
| $R_{\rm box}$ (fm) | `16.0` | `736` | `-1068.9724` | `+1.831 (0.9962)` | `(-0.01056,-0.04271,-0.04434)` | `(-0.00778,+0.06361,-0.01557)` | `(-0.01834,+0.02090,-0.05990)` |
| $R_{\rm box}$ (fm) | **`20.0`** | `967` | `-1068.9725` | `+1.807 (0.9963)` | `(-0.01066,-0.04270,-0.04438)` | `(-0.00772,+0.06320,-0.01545)` | `(-0.01838,+0.02051,-0.05983)` |
| $R_{\rm box}$ (fm) | `24.0` | `1191` | `-1068.9725` | `+1.823 (0.9963)` | `(-0.01057,-0.04272,-0.04438)` | `(-0.00777,+0.06354,-0.01554)` | `(-0.01834,+0.02082,-0.05992)` |
| $R_{\rm box}$ (fm) | `28.0` | `1419` | `-1068.9725` | `+1.815 (0.9963)` | `(-0.01057,-0.04270,-0.04435)` | `(-0.00777,+0.06351,-0.01553)` | `(-0.01833,+0.02080,-0.05989)` |
| $h$ (fm) | `0.250` | `969` | `-1069.1195` | `+1.792 (0.9963)` | `(-0.01058,-0.04281,-0.04447)` | `(-0.00774,+0.06335,-0.01548)` | `(-0.01832,+0.02055,-0.05995)` |
| $h$ (fm) | **`0.200`** | `967` | `-1068.9725` | `+1.807 (0.9963)` | `(-0.01066,-0.04270,-0.04438)` | `(-0.00772,+0.06320,-0.01545)` | `(-0.01838,+0.02051,-0.05983)` |
| $h$ (fm) | `0.150` | `962` | `-1068.9163` | `+1.814 (0.9963)` | `(-0.01062,-0.04259,-0.04437)` | `(-0.00773,+0.06317,-0.01545)` | `(-0.01834,+0.02058,-0.05983)` |
| $h$ (fm) | `0.125` | `965` | `-1068.9084` | `+1.811 (0.9963)` | `(-0.01064,-0.04254,-0.04438)` | `(-0.00772,+0.06316,-0.01545)` | `(-0.01836,+0.02061,-0.05983)` |
| $\ell_{\max}$ | `6..10` | `967` | `-1068.9725` | `+1.807 (0.9963)` | `(-0.01066,-0.04270,-0.04438)` | `(-0.00772,+0.06320,-0.01545)` | `(-0.01838,+0.02051,-0.05983)` |
| $E_{2\rm qp}^{\rm cut}$ (MeV) | `60` | `649` | `-1068.9725` | `+2.072 (0.9958)` | `(-0.01005,-0.04447,-0.04406)` | `(-0.00853,+0.06850,-0.01706)` | `(-0.01858,+0.02403,-0.06112)` |
| $E_{2\rm qp}^{\rm cut}$ (MeV) | `80` | `822` | `-1068.9725` | `+1.950 (0.9960)` | `(-0.01020,-0.04323,-0.04406)` | `(-0.00807,+0.06544,-0.01615)` | `(-0.01828,+0.02221,-0.06020)` |
| $E_{2\rm qp}^{\rm cut}$ (MeV) | **`100`** | `967` | `-1068.9725` | `+1.807 (0.9963)` | `(-0.01066,-0.04270,-0.04438)` | `(-0.00772,+0.06320,-0.01545)` | `(-0.01838,+0.02051,-0.05983)` |
| $E_{2\rm qp}^{\rm cut}$ (MeV) | `120` | `1100` | `-1068.9725` | `+1.725 (0.9965)` | `(-0.01059,-0.04282,-0.04444)` | `(-0.00772,+0.06334,-0.01545)` | `(-0.01832,+0.02052,-0.05989)` |
| $E_{2\rm qp}^{\rm cut}$ (MeV) | `150` | `1279` | `-1068.9725` | `+1.629 (0.9966)` | `(-0.01041,-0.04308,-0.04431)` | `(-0.00771,+0.06343,-0.01542)` | `(-0.01812,+0.02035,-0.05973)` |

*(Every cell matches `data/xe129_results.json` under `convergence_SkM*` verbatim.)*

**Exact per-observable shifts `(fin - prod) / |prod|`:**
- $R_{\rm box}: 20\to 28\,\mathrm{fm}$: `Full_AB` `(+0.26%, +1.44%, -0.09%)`, `DiagA` `(+0.84%, -0.02%, +0.07%)`, `DiagB_dir` `(-0.55%, +0.48%, -0.55%)`, $\Delta E_{\rm tot}=0.0000\,\mathrm{MeV}$.
- $h: 0.200\to 0.125\,\mathrm{fm}$: `Full_AB` `(+0.10%, +0.51%, -0.00%)`, `DiagA` `(+0.17%, +0.35%, -0.01%)`, `DiagB_dir` `(+0.01%, -0.07%, +0.01%)`; $E_{\rm tot}$ drifts by `+0.0640 MeV`.
- $\ell_{\max}: 8\to 10$: **exactly `0.00%` on every observable** (occupied orbitals stop at $\ell=5$).
- $E_{2\rm qp}^{\rm cut}: 100\to 150\,\mathrm{MeV}$: `DiagA` `(+2.36%, -0.89%, +0.16%)`, `DiagB_dir` **`(+0.18%, +0.36%, +0.18%)`**, `Full_AB` **`(+1.45%, -0.76%, +0.17%)`** — remarkably tighter than the particle-only truncation because the dominant hole contribution (`1p1/2`) is well converged!

**Pairing, blocking, `de_min` & core-choice sensitivity (`SkM*`, direct Diagram B):**
| Variant | $\Delta_{p,n}$ (MeV) | `DiagA_tot` | `DiagB_dir` | `Full A+B` (dir) | Shift / notes |
|---|---:|---|---|---|---|
| `mixed_340` (baseline) | `0.68 / 1.03` | `(-0.0107,-0.0427,-0.0444)` | `(-0.0077,+0.0632,-0.0154)` | `(-0.0184,+0.0205,-0.0598)` | — |
| `volume_230` | `0.76 / 1.10` | `(-0.0108,-0.0428,-0.0442)` | `(-0.0077,+0.0633,-0.0155)` | `(-0.0185,+0.0205,-0.0597)` | Pairing half-spread: |
| `mixed_260` | `0.38 / 0.70` | `(-0.0100,-0.0420,-0.0452)` | `(-0.0076,+0.0627,-0.0153)` | `(-0.0177,+0.0207,-0.0604)` | `3.9%, 0.5%, 0.9%` |
| `mixed_420` | `1.03 / 1.40` | `(-0.0111,-0.0432,-0.0438)` | `(-0.0078,+0.0637,-0.0157)` | `(-0.0190,+0.0205,-0.0595)` | across 5 variants |
| `surface_520` | `0.29 / 0.69` | `(-0.0099,-0.0420,-0.0453)` | `(-0.0076,+0.0627,-0.0153)` | `(-0.0175,+0.0207,-0.0606)` | |
| $^{130}\mathrm{Xe}$ core | `0.70 / 0.94` | `(-0.0109,-0.0432,-0.0442)` | `(-0.0086,+0.0652,-0.0173)` | `(-0.0195,+0.0220,-0.0615)` | `(-6.1%, +7.3%, -2.7%)` |
| `N=74` blocked `A` (`2s1/2` excl.) | `0.68 / 1.03` | `(-0.0121,-0.0403,-0.0474)` | `(-0.0071,+0.0586,-0.0141)` | `(-0.0192,+0.0182,-0.0615)` | `A+Bren(.65)=(-0.0158,-0.0092,-0.0548)` |
| `N=75` blocked HF+`A` (`2s1/2` blk.) | `0.72 / 0.92` | `(-0.0125,-0.0413,-0.0477)` | `(-0.0082,+0.0635,-0.0164)` | `(-0.0207,+0.0223,-0.0641)` | `A+Bren(.65)=(-0.0169,-0.0073,-0.0564)` |
| `SM_occ` (no pair) | `0 / 0` | `(-0.0158,-0.0463,-0.0388)` | `(-0.0098,+0.0751,-0.0196)` | `(-0.0256,+0.0288,-0.0583)` | `(-39.1%, +40.4%, +2.5%)` |
| `de_min = 0.1, 1.0, 2.0 MeV` | `0.68 / 1.03` | `(-0.0107,-0.0427,-0.0444)` | `(-0.0077,+0.0632,-0.0154)` | `(-0.0184,+0.0205,-0.0598)` | **Identical** (`0.00%`) |

Excluding $\nu 2s_{1/2}$ from the core $1^-$ QRPA pairs (both in $N=74$ and in true odd-$A$ blocked $N=75$ HF+BCS) shifts `Full_AB` by only `~0.001–0.004`, confirming negligible double-counting between Diagram A and Diagram B.

---

## 6. Comparison with All Published $^{129}\mathrm{Xe}$ Calculations & Atomic EDM Bounds

| Calculation | $a_0$ ($e\,\mathrm{fm}^3$) | $a_1$ ($e\,\mathrm{fm}^3$) | $a_2$ ($e\,\mathrm{fm}^3$) | Key physics / status |
|---|---:|---:|---:|---|
| IPM, contact (Flambaum 1986) | `-0.11` | `-0.11` | `-0.22` | No finite range, no correlations |
| IPM, contact (Yanase 2020) | `-0.099` | `-0.099` | `-0.198` | No finite range, no correlations |
| IPM, finite-range (Dmitriev 2005) | `-0.06` | `-0.06` | `-0.12` | No core polarization |
| IPM, finite-range (Yanase 2020) | `-0.046` | `-0.046` | `-0.092` | No core polarization |
| **Our IPM, fr (`5 Skyrme mean`)** | **`-0.0491`** | **`-0.0499`** | **`-0.1005`** | Matches Yanase 2020 IPM within 7–9% |
| LSSM `SN100PN` (Yanase 2020) | `-0.037` | `-0.041` | `-0.080` | Valence mixing; **no dynamic $1^-$ / $3\hbar\omega$** |
| LSSM `SNV` (Yanase 2020) | `-0.038` | `-0.041` | `-0.081`* | *Text line 1033 prints `-0.082` |
| PTSM (Yoshinaga 2013, secondary) | `+0.0005` | `-0.004`† / `-0.0004`† | `+0.0019` | †10× discrepancy between Engel & Yanase tables |
| PTSM (Teruya 2017, secondary) | `+0.0032` | `-0.0012` | `+0.0042` | Pair-truncated 1p1h |
| Phenom. RPA (Dmitriev 2005) | `-0.008` | `-0.006` | `-0.009` | Sign-converted $(-a_0,-a_1,+a_2)$ |
| MR-CDFT v1 (Zhou 2025 v1; dropped in v2) | `-0.0052` | `+0.0134` | `-0.0097` | **Missing IVGDR & much of ISGDR** |
| PV-IMSRG (Belley 2026, preliminary) | `-0.021` | `-0.010` | `-0.044` | Single interaction, no UQ |
| **This work: `Full A+B` (bare $W_{11}$)** | **`-0.0291 [-0.0344,-0.0236]`** | **`+0.0182 [-0.0089,+0.0522]`** | **`-0.0578 [-0.0646,-0.0508]`** | $1^-$ QRPA + p/h B1+B2+B3 |
| **This work: `Full A+B_ren` ($0^-$, $g_0'=0.65$)** | **`-0.0257 [-0.0290,-0.0213]`** | **`-0.0089 [-0.0180,+0.0087]`** | **`-0.0509 [-0.0551,-0.0462]`** | **Matches PV-IMSRG across all 3!** |
| **This work: `Full A_pol+B_ren` ($1^++0^-$, $g_0'=0.65$)** | **`-0.0161 [-0.0196,-0.0132]`** | **`+0.0101 [-0.0065,+0.0309]`** | **`-0.0316 [-0.0327,-0.0301]`** | $\mu=-1.57..-1.45\,\mu_N$; $a_1$ straddles 0 |

**Illustrative single-coupling atomic EDM bounds** ($|d(^{129}\mathrm{Xe})|<1.4\times 10^{-27}\,e\,\mathrm{cm}$ [Sachdeva 2019, cited in `2501.02744`/`2006.15142`], $d_A/S = 3.20\times 10^{-18}\,e\,\mathrm{cm}/(e\,\mathrm{fm}^3)$ [Sakurai 2019, cited in `2006.15142`], $|S|<4.375\times 10^{-10}\,e\,\mathrm{fm}^3$, $g_{\pi NN}=14.11$):
- `Full A+B_ren` ($g_0'=0.65$, 5-force mean): $|g\bar{g}_{0,2}| < (1.70,\,0.86)\times 10^{-8}$, i.e., $|\bar{g}_{0,2}| < (1.21,\,0.61)\times 10^{-9}$.
- `Full A_pol+B_ren` ($g_0'=0.65$, 5-force mean): $|g\bar{g}_{0,2}| < (2.72,\,1.38)\times 10^{-8}$, i.e., $|\bar{g}_{0,2}| < (1.93,\,0.98)\times 10^{-9}$.
- **No robust single-coupling $^{129}\mathrm{Xe}$ bound can be placed on $|\bar{g}_1|$** from spherical Skyrme QRPA alone because $a_1$ crosses zero across our model variants (`-0.0180` to `+0.0522`).

---

## 7. Uncertainty Budget, Limitations & What Remains Open

1. **Quadrupole / triaxial deformation & shape-coexistence GCM mixing** (dominant omission in transitional $^{129}\mathrm{Xe}$; accounts for the remaining $\mu$ gap from $-1.4\,\mu_N$ to $-0.778\,\mu_N$ and may shift the delicate cancellation in $a_1$).
2. **Model dependence of $1^+$ Arima–Horie & $0^-$ spin-dipole RPA** ($g_0'\in[0,1.0]$ shifts $a_1$ between `-0.0154` and `+0.0182`, $a_0$ between `-0.0291` and `-0.0129`, $a_2$ between `-0.0578` and `-0.0254`; uniform $s_{1q}$-scaled exchange shifts $a_0$ by `-0.0017`).
3. **Skyrme functional spread** (`Full A+B_ren`, $g_0'=0.65$: $a_0$ $\pm 15\%$, $a_2$ $\pm 9\%$, $a_1$ straddles zero).
4. **Odd-$A$ time-odd self-consistent HFB, BCS $\Delta\epsilon = \epsilon_a-\epsilon_i$ approximation, $2p2h$, exchange spin polarization & $\Delta$-isobar terms**, plus the unresolved $^{199}\mathrm{Hg}$ tension with de Jesus & Engel (2005).
5. **Chiral EFT CP-odd forces beyond leading one-pion exchange** (short-range contact LEC, 2PE, $\bar\Delta$, 3N strong forces; cf. `2607.01443`).
6. **Numerical truncation, pairing, blocking & solver residuals** (subdominant): $E_{2\rm qp}^{\rm cut}$ `100->150 MeV` (`+1.45%`, `-0.76%`, `+0.17%`), $R_{\rm box}$ (`<=1.44%`), $h$ (`<=0.51%`, $\Delta E_{\rm tot}=+0.064\,\mathrm{MeV}$), $\ell_{\max}$ (`0.00%`), pairing (`0.5–3.9%`), $d_{\min}$ (`0.00%`), blocking (`~0.001–0.004`), `SkP` (`cv=False`, `~0.03 MeV`), `SkO'` omitted 2-body $E_{\rm cm}$.

**Still open:** A definitive settlement requires multi-interaction *ab initio* VS-IMSRG of $^{129}\mathrm{Xe}$ evolving $V_{PT}$ (incl. 2PE/contact/3N) and $S$ consistently with quantified uncertainties, or triaxial/deformed odd-$A$ HFB + GCM + QRPA capturing both low-lying quadrupole/triaxial mixing (reproducing $\mu_{\rm exp}=-0.778\,\mu_N$) and the full $30$–$60\,\mathrm{MeV}$ GDR/ISGDR response.

---

## 8. Reproduction

Single-core (`<=3 GB` RAM, `~17 min` total from scratch with `--force`):
```bash
./submission/PC-007179/reproduce.sh --force
```
Files: `skyrme_hf.py`, `skyrme_rpa.py`, `vpt_operator.py`, `spin_polarization.py`, `xe129_analysis.py`, `run_benchmarks_json.py`, `benchmarks.py` (unused standalone helper), `reproduce.sh`, `data/xe129_results.json` (158 KB + stage checkpoints), `data/benchmarks.json` (9.3 KB).
