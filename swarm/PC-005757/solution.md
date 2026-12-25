# Sign and Magnitude of the Quark-Disconnected Neutral-Pion-Pole Contribution to Hadronic Light-by-Light Scattering in Lattice QCD (PC-005757)

**Verdict:** `partial` (rigorous convention/contraction reconciliation, matched-kinematics reanalysis of all published lattice datasets, exact 3D HLbL Gâteaux-derivative integration, low-$Q^2$/$r_{\mathrm{cut}}$ systematic discovery, and independent phenomenological/chiral-limit checks; **no** new continuum/infinite-volume lattice QCD gauge ensembles were generated on the 16-CPU-core budget, and the unreleased simulation codes of `arXiv:2411.06349` and `arXiv:2607.27868` cannot be audited directly).

---

## Executive Summary

In isospin-symmetric QCD ($m_u = m_d = m_l$) at physical isospin-averaged quark masses, write the neutral-pion transition form factor (TFF) as $F = F_{\mathrm{conn}} + F_{\mathrm{disc}}$ according to the quark-line Wick contractions of the two electromagnetic currents $J_\mu^{\mathrm{em}}$ with $\pi^0$, and let $A[F]$ denote the 3D Knecht–Nyffeler / Jegerlehner–Nyffeler HLbL pion-pole integral contributing to $a_\mu = (g_\mu - 2)/2$. The leading quark-disconnected shift is the Gâteaux derivative
$$\left.\frac{d}{d\varepsilon} A[F_{\mathrm{conn}} + \varepsilon F_{\mathrm{disc}}]\right|_{\varepsilon=0} = B[F_{\mathrm{conn}}, F_{\mathrm{disc}}] + B[F_{\mathrm{disc}}, F_{\mathrm{conn}}].$$

Our principal findings are:

1. **Conventions and Wick algebra cannot account for the opposite signs across published lattice calculations.** Exact Grassmann Wick algebra, charge factors ($Q_{\mathrm{disc},l}:Q_{\mathrm{disc},s}:Q_{\mathrm{disc},c}:Q_{\mathrm{conn}} = +1:-1:+2:+1$), fermion-loop signs ($(-1)^1$ vs $(-1)^2$), ETMC's isospin-rotated charged-pion correlator $C'_{\mu\nu}$, and the split-even resolvent identities of Lin et al. (2025) Eq. (S15) and BMW (2025) Eq. (B4) all agree to machine precision ($< 10^{-16}$ in an explicit $2^3\times 4$ $SU(3)$ Wilson-Dirac test), and the ratio $F_{\mathrm{disc}}/F_{\mathrm{conn}}$ is strictly invariant under $P^\dagger=\pm P$, $\gamma_5\to-\gamma_5$, $J_\mu\to i J_\mu$, $J_\mu\to -J_\mu$, and $\epsilon^{0123}=\pm 1$.
2. **Direct same-ensemble sign contradiction rules out kinematic ($Q^2$), pion-mass, or lattice-spacing sign flips.** On the identical RBC/UKQCD ensemble type (`24ID` = `24D`, $a^{-1}\approx 1.02\,\mathrm{GeV}$, $m_\pi\approx 140$–$143\,\mathrm{MeV}$), Christ et al. (2023, `arXiv:2208.03834`, $\pi^0\to e^+e^-$) obtain $\mathrm{Im}\,\mathcal{A}_{\mathrm{disc}}/\mathrm{Im}\,\mathcal{A}_{\mathrm{conn}} = -2.88(1.43)\%$ (and $\mathrm{Re}\,\mathcal{A}_{\mathrm{disc}}/\mathrm{Re}\,\mathcal{A}_{\mathrm{conn}} = -2.69(1.74)\%$), whereas Lin et al. (2025, `arXiv:2411.06349v2`) obtain $F_{\mathrm{disc}}(0,0)/F_{\mathrm{conn}}(0,0) = +1.45(25)\%$ ($SO(3)$; $+1.44(25)\%$ $SO(4)$) — a **$2.99\sigma$ ($2.98\sigma$) opposite-sign contradiction** on the same ensemble with overlapping authors (X. Feng, L.-C. Jin).
3. **Matched-kinematics mirror symmetry & resolution of the $\sim 2\times$ magnitude gap.** Converting all vector-PDF data into a single convention, $Q^2 F_{\mathrm{disc}}(-Q^2,-Q^2)$ from Lin et al. (2025, `24D`) is nearly an exact negative mirror image of BMW (2025, $a=0.064\,\mathrm{fm}$) over $Q^2 \in [0.15, 2.15]\,\mathrm{GeV}^2$: best-fit scale $\kappa = \mathrm{Lin}_{24\mathrm{D}}^{\mathrm{pt}}/\mathrm{BMW}_{0.064} = -0.958\,(+0.011/-0.010)$. Yet their published $a_\mu^{\mathrm{disc}}$ magnitudes differ by $\sim 2.2\times$ (`-0.860(181)` vs `+1.92(27)` pt / `+1.70(23)` $U(1)$). We identify **two concrete low-$Q^2$ / long-distance origins**:
   - In BMW (2025), $F_{\mathrm{disc}}(-Q^2,-Q^2)$ turns over toward zero as $Q^2 \to 0$ (our 2D $(c_0+c_1(Q_1^2+Q_2^2))[(1+Q_1^2/M^2)(1+Q_2^2/M^2)]^{-p}$ fit with $p=2.0$ gives $c_0 = -0.57(82)\times 10^{-3}\,\mathrm{GeV}^{-1}$, $\chi^2/\mathrm{dof}=42.3/43$, $\delta A = -0.948\times 10^{-11}$; forcing $|c_0|=3.4\times 10^{-3}\,\mathrm{GeV}^{-1}$ worsens $\chi^2$ by $\Delta\chi^2 = 16.33$, i.e. $4.04\sigma$).
   - In Lin et al. (2025) `amu_rslice.pdf`, **both** `64I` and `24D` exhibit a negative excursion at $r \in [1.8, 3.0]\,\mathrm{fm}$ ($I[1.8..3.0] = -0.743(154)\times 10^{-11}$ on `64I` and $-0.746(405)\times 10^{-11}$ on `24D`, using uncorrelated digitized bin errors as a rough lower bound on true correlated errors), which is discarded by their truncation $r_{\mathrm{cut}} = 1.8\,\mathrm{fm}$.
4. **Refutation of Lin et al. (2025)'s $C_7^{Wr}$ extraction by Lin et al. (2026).** Lin et al. (2025) wrote that the disconnected part of $F_\pi \mathcal{F}_{\pi^0\gamma\gamma}(0,0)$ *"vanishes in the chiral limit"* — which holds in the $SU(3)$ limit ($m_l = m_s = 0$), not generally in the $SU(2)$ chiral limit ($m_l = 0, m_s \neq 0$) — to infer $C_7^{Wr,\mathrm{disc}} = -0.77(7)\times 10^{-3}\,\mathrm{GeV}^{-2}$ (and $C_7^{Wr,\mathrm{tot}} = -1.38(13)\times 10^{-3}\,\mathrm{GeV}^{-2}$). By the PCAC decomposition in Lin et al. (2026, `arXiv:2608.31024`, Eq. (12)), $\Delta K^{\mathrm{IS}} = \hat{\mathcal{K}}^{(3)}(m_\pi^2) - \hat{\mathcal{K}}^{(3)}(0)$ equals $-\frac{64}{3} C_7^{Wr} m_\pi^2 + \mathcal{O}(m_\pi^4)$ strictly for the **total** (`conn + disc`) amplitude (free of any $\mathcal{O}(m_\pi^2)$ splitting $+c_0' m_\pi^2$ between $\hat{\mathcal{K}}^{(3),\mathrm{disc}}(0)$ and $K_0^{\mathrm{disc}}$). On `24D` ($m_\pi = 143.1\,\mathrm{MeV}$), Lin et al. (2025) predict $\Delta K^{\mathrm{IS,tot}}/K_0 = +2.38(22)\%$ vs Lin et al. (2026) $+0.22(26)\%$ (**$6.29\sigma$**; `disc` alone: $+1.45(25)\%$ / $+1.33(12)\%$ vs $-0.14(20)\%$, **$4.99\sigma$ / $6.28\sigma$**; `conn` alone: $+1.05(19)\%$ vs $+0.36(16)\%$, **$2.79\sigma$**), whereas Mainz 2019 ($C_7^{Wr} = +0.16(18)\times 10^{-3}\,\mathrm{GeV}^{-2}$) predicts $-0.28(31)\%$ (**$-1.22\sigma$**, consistent).
5. **Independent sign consistency & continuum estimate.** All five negative-sign lattice collaborations (JLQCD 2012, Mainz 2016/2019/2023/2024, RBC/UKQCD Christ 2023, ETMC 2023, BMW 2025) — including the flavor-decomposed ETMC result ($l<0$, $s>0$, $|c|\approx 0$, net $l+s+c<0$) — agree with zero-free-parameter $\omega$–$\phi$ mass mixing fixed by $M_\omega^2 - M_\rho^2 = 2\delta > 0$ (which also matches $c_\phi/c_\omega < 0$ in Hoferichter et al. 2018 Table 1 and $a_\mu^{\mathrm{HVP,disc}} < 0$, yielding $\delta A_{\mathrm{disc}} = -0.689\times 10^{-11}$; this is a phenomenological consistency check, not a theorem). Pooling the two continuum negative-sign determinations (Mainz 2019 $-1.0(5)$ and BMW 2025 $-1.33(19)$) yields
   $$\left.\frac{d}{d\varepsilon} A[F_{\mathrm{conn}} + \varepsilon F_{\mathrm{disc}}]\right|_{\varepsilon=0} = -1.29(18) \times 10^{-11} \quad (\chi^2/\mathrm{dof} = 0.38/1),$$
   with an additional model/continuum/low-$Q^2$ envelope spanning roughly $-0.9$ to $-1.8 \times 10^{-11}$ (BMW finest-3 plateau $-0.91(10)$, BMW quadratic-$a^2$ $-0.87(43)$, BMW $p=2.0$ $-0.95$, `|Lin 2025 64I|` $-1.59(10)$, Mainz E250 $p=2.0$ $-1.84$). **Strictly speaking, the opposite sign reported by `arXiv:2411.06349` and `arXiv:2607.27868` cannot be pinpointed to a specific line of code without access to their simulation source code, so the overall verdict is `partial`.**

---

## 1. Exact Wick Contractions, Charge Factors, and Convention-Invariance Audit

All algebraic and numerical checks in this section are executed by [verify_wick_signs.py](file://code/verify_wick_signs.py) (exit code 0, all assertions passed).

### 1.1 Grassmann Contractions and Flavor Charge Factors

For $J_\mu^{\mathrm{em}} = \sum_{f=u,d,s,c} Q_f \bar\psi_f \gamma_\mu \psi_f$ with $(Q_u, Q_d, Q_s, Q_c) = (+2/3, -1/3, -1/3, +2/3)$ and $P^0 = \frac{1}{\sqrt{2}}(\bar u \gamma_5 u - \bar d \gamma_5 d)$ (with $P^{0\dagger} = -P^0$ in Euclidean space for Hermitian $\gamma_5$):

- **Connected (1 fermion loop, Grassmann sign $-1$):**
  $$C_{\mathrm{conn}} = (-1) \cdot Q_{\mathrm{conn}} \left\{\mathrm{Tr}[G_l(x,z)\gamma_\mu G_l(z,y)\gamma_\nu G_l(y,x)\gamma_5] + (y,\nu \leftrightarrow z,\mu)\right\},$$
  with $Q_{\mathrm{conn}} = \frac{Q_u^2 - Q_d^2}{\sqrt{2}} = \frac{4/9 - 1/9}{\sqrt{2}} = +\frac{\sqrt{2}}{6}$.
- **Vector-current disconnected (2 fermion loops, Grassmann sign $+1$):**
  $$C_{V\text{-disc}} = (+1) \sum_{f=l,s,c} Q_{\mathrm{disc},f} \left\{\mathrm{Tr}[G_f(y,y)\gamma_\nu]\,\mathrm{Tr}[G_l(x,z)\gamma_\mu G_l(z,x)\gamma_5] + (y,\nu \leftrightarrow z,\mu)\right\},$$
  with $Q_{\mathrm{disc},u}+Q_{\mathrm{disc},d} = \frac{Q_u(Q_u-Q_d) + Q_d(-Q_d+Q_u)}{\sqrt{2}}$ — specifically, since $P^0$ attaches to the light-quark loop with $\pm 1/\sqrt{2}$ and $J^{\mathrm{em}}$ carries $Q_l = +2/3, -1/3$ there:
  $$Q_{\mathrm{disc},l} = \frac{Q_u + Q_d}{\sqrt{2}}(Q_u - Q_d) = +\frac{\sqrt{2}}{6}, \qquad Q_{\mathrm{disc},s} = \frac{Q_s(Q_u - Q_d)}{\sqrt{2}} = -\frac{\sqrt{2}}{6}, \qquad Q_{\mathrm{disc},c} = \frac{Q_c(Q_u - Q_d)}{\sqrt{2}} = +\frac{2\sqrt{2}}{6}.$$
  Hence the exact relative flavor weights are universally
  $$Q_{\mathrm{disc},l} : Q_{\mathrm{disc},s} : Q_{\mathrm{disc},c} : Q_{\mathrm{conn}} = +1 : -1 : +2 : +1,$$
  with a universal relative fermion-loop minus sign between `conn` and `V-disc` (`Tr[(G_l - G_s + 2 G_c)(y,y)\gamma_\nu]`). Including $P^{0\dagger} = -P^0$ yields exact agreement with Mainz 2016 (`arXiv:1607.08174`) Eqs. (24)–(27) and Mainz 2019 (`arXiv:1903.09471`) Eq. (32): $C_{\mathrm{conn}} = +\frac{\sqrt{2}}{6}(c_1 + c_2) = +\frac{\sqrt{2}}{3}\mathrm{Re}[c_1]$ and $C_{V\text{-disc}} = -\frac{\sqrt{2}}{6}(D_I + D_{II})$.
- **Pion-disconnected (2 loops) and fully disconnected (3 loops):** Both carry $\frac{Q_u^2 - Q_d^2}{\sqrt{2}} \mathrm{Tr}[(G_u - G_d)(x,x)\gamma_5] = 0$ identically in isospin-symmetric QCD ($G_u = G_d$).
- **SU(3) flavor limit ($m_s = m_l$):** $G_l - G_s = 0$, so the light+strange disconnected contribution vanishes identically ($|d_l + d_s| = 0.000$ in `verify_wick_signs.py`), leaving only the heavily suppressed charm loop.

### 1.2 Exact Numerical Verification on a $2^3\times 4$ $SU(3)$ Wilson-Dirac Lattice

Using a random $SU(3)$ gauge configuration with non-degenerate quark masses $(m_l, m_s, m_c)$:

| Check | Exact Identity / Result | Numerical Error |
|---|---|---|
| $\gamma_5$-Hermiticity ($G(z,x) = \gamma_5 G^\dagger(x,z)\gamma_5$) | Holds for $l, s, c$ | $< 10^{-11}$ |
| Split-even resolvent (Lin 2025 Eq. (S15)) | $D_l^{-1} - D_s^{-1} = (m_s - m_l) D_l^{-1} D_s^{-1}$ | $1.735\times 10^{-16}$ |
| Split-even resolvent (BMW 2025 Eq. (B4)) | Identical to Eq. (S15) | $1.735\times 10^{-16}$ |
| Direct vs resolvent V-loop $L_V^{(l-s)}$ | Purely imaginary ($-0.0040057696\,i$) | $1.92\times 10^{-17}$ / $1.83\times 10^{-17}$ |
| Mainz vs ETMC rotated $C'_{\mu\nu}$ (`conn`) | $6.96713380\times 10^{-8}$ | $1.455\times 10^{-23}$ |
| Mainz vs ETMC rotated $C'_{\mu\nu}$ (`disc_l`) | $-5.38490141\times 10^{-7}$ | $0.000$ |
| Mainz vs ETMC rotated $C'_{\mu\nu}$ (`disc_s`) | $+4.83252922\times 10^{-7}$ | $0.000$ |
| Mainz vs ETMC rotated $C'_{\mu\nu}$ (`disc_c`) | $-6.92489114\times 10^{-7}$ | $0.000$ |
| SU(3) cancellation ($m_s = m_l$) | $|d_l + d_s| = 0$ | $0.000$ |
| $P^\dagger = +P$ vs $-P$ invariance of $F_d/F_c$ | Sign ratio $+1.0$ | $0.000$ |
| $\gamma_5 \to -\gamma_5$ invariance of $F_d/F_c$ | Sign ratio $+1.0$ | $0.000$ |
| $J_\mu \to i J_\mu$ invariance of $F_d/F_c$ | Sign ratio $+1.0$ | $1.255\times 10^{-14}$ |
| $J_\mu \to -J_\mu$ invariance of $F_d/F_c$ | Sign ratio $+1.0$ | $0.000$ |
| Mainz 2016 Eq. (24) sequential trace | Matches direct $(\nu@z,\mu@y)$ | $8.269\times 10^{-22}$ |
| Single-config reality $c_2 = +c_1^*$ | $|c_2 - c_1^*|$ vs $|c_2 - c_1| = 8.74\times 10^{-7}$ | $6.780\times 10^{-22}$ |
| V-loop $\times$ PV-loop reality | $(ia)(ib) = -ab$ purely real | $\mathrm{Im} = 1.014\times 10^{-21}$ |

### 1.3 Audit of Written Formulas in Published Papers

- **ETMC 2023 (`arXiv:2308.12458`, `p2gg.tex`):** Eq. (11) defines $j_\mu^{(l)} = \frac{1}{6} j_\mu^{0,0} + \frac{1}{2} j_\mu^{1,0}$ with uncharged $j_\mu^{0,0} = \bar\chi\gamma_\mu\chi$, while Eq. (12) defines $j_\mu^{(s)} = -\frac{1}{3}\bar\psi^{(s)}\gamma_\mu\psi^{(s)}$ and $j_\mu^{(c)} = +\frac{2}{3}\bar\psi^{(c)}\gamma_\mu\psi^{(c)}$ *with* charges included. Eq. (17) then writes $+\frac{1}{3}\langle j_\mu^{(s)} j_\nu^{1,-} P^+\rangle - \frac{2}{3}\langle j_\mu^{(c)} j_\nu^{1,-} P^+\rangle$, which is a harmless notation typo double-counting $Q_s, Q_c$ if taken literally. Checking their actual plotted data (`cC211` and `cD211` orbit-10 PDFs) confirms exact consistency `full - conn = (10xVdisc_l + 10xVdisc_s + 10xVdisc_c)/10` with the correct weights $+1:-1:+2$.
- **Lin et al. 2025 (`arXiv:2411.06349v2`, `pi-pole.tex`):** The paper does not write out the explicit Wick-contraction expressions for $C_3^{\mathrm{conn}}$ vs $C_3^{\mathrm{disc}}$ with their Grassmann signs; Eq. (S15) (split-even resolvent) is algebraically exact (checked to $1.7\times 10^{-16}$). Note also that `arXiv:2505.21476v3` (WP25) cites `2411.06349v1`'s `64I` value $1.81(15)\times 10^{-11}$, whereas the updated `v2` reports $1.59(10)\times 10^{-11}$ (and footnote 45 of WP25 uses $59.4(0.9)_{\mathrm{stat}}(1.1)_{\mathrm{syst}}(1.5)_{\mathrm{disc}}[2.1]_{\mathrm{tot}}\times 10^{-11}$).
- **Su, Liu, Sun 2026 (`arXiv:2607.27868`, `Cpt/calculation.tex`):** Lines 43 and 145 place $\gamma_5$ on the **left** of $G^\dagger$ (`... \gamma_5 G^\dagger ...` and `\gamma_\nu P_j \gamma_5 P_j^\dagger`) instead of on the **right** (`... G^\dagger \gamma_5 ...`, since $\gamma_5 (\gamma_5 G^\dagger \gamma_5) = G^\dagger \gamma_5$). In `verify_wick_signs.py`, replacing $\gamma_5$-right with $\gamma_5$-left flips **both** the PV-loop trace and the connected trace by an exact factor of $-1.0$. Crucially, because the typo appears in **both** Eq. (43) (connected) and Eq. (145) (disconnected PV-loop), the two minus signs would *cancel* if implemented identically in both, and only flip $F_{\mathrm{disc}}/F_{\mathrm{conn}}$ if implemented asymmetrically. **We do not claim this LaTeX typo is the bug in their unreleased code.**

---

## 2. Complete Published Landscape in One Common Convention

All 9 lattice studies found (including literature triage via InspireHEP citation searches on `2411.06349` [22 citations] and `2607.27868` [1 citation], confirming no published paper has resolved the sign discrepancy as of December 2026) are placed in the single convention $F_{\mathrm{conn}}(0,0) > 0$, $\delta F = F_{\mathrm{disc}}/F_{\mathrm{conn}}$, and $\delta a_\mu^{\mathrm{disc}} = \left.\frac{d}{d\varepsilon} A[F_{\mathrm{conn}}+\varepsilon F_{\mathrm{disc}}]\right|_{\varepsilon=0}$:

| # | Study (arXiv) | Action / $N_f$ / $J_\mu$ | Disc. Estimator | Ensembles ($a$ [fm], $m_\pi$ [MeV]) | Sign of $F_d/F_c$ | Key Published / Extracted Result |
|---|---|---|---|---|---|---|
| 1 | JLQCD 2012 (`1206.1375`, PRL 109, 182001) | Overlap, $2+1$, local | Low-mode + stochastic | $a=0.11$, $m_\pi=290$–$540$ | **Negative ($-$)** | $F(m_{\pi,\mathrm{phy}}^2,0,0)$: `1.011(19) -> 1.005(20)` (no FS); `1.041(32) -> 1.006(33)` (with FS) |
| 2 | Mainz 2016 (`1607.08174`, PRD 94, 074507) | Wilson, $2$, local | Hierarchical probing | E5 | **Negative ($-$)** | Plots $-100\,A^{\mathrm{disc}}(\tau) > 0$ ($<1\%$ of conn) |
| 3 | Mainz 2019 (`1903.09471`, PRD 100, 034520) | CLS Wilson-clover, $2+1$, local+conserved | HP + stochastic | $a=0.086,0.064,0.050$ | **Negative ($-$)** | $\Delta a_\mu^{\mathrm{disc}} = -1.0(0.3)_{\mathrm{stat}}(0.4)_{\mathrm{sys}} = -1.0(0.5)\times 10^{-11}$ (our linear-$(m_K^2-m_\pi^2)$ refit: `-1.010(0.314)`) |
| 4 | Mainz 2023/2024 (`2311.07330`, `2503.11428`, PoS LATTICE2023/2024) | CLS Wilson-clover, $2+1$ | HP / split-even | 10 ens. incl. **E250** ($a\approx 0.064$, phys. $m_\pi$) | **Negative ($-$)** | E250 31-pt mean `F_d/F_c = -1.48%` over $Q^2\in[0.036, 1.45]\,\mathrm{GeV}^2$; monotonic growth as $m_\pi$ drops |
| 5 | RBC/UKQCD — Christ et al. 2023 (`2208.03834`, PRL 130, 191901) | Möbius DWF, $2+1$, local ($\pi^0\to e^+e^-$) | Point + stochastic | **24ID** ($a^{-1}=1.015\,\mathrm{GeV}$, $m_\pi=140$) | **Negative ($-$)** | `Im A`: conn `+38.58(54)`, disc `-1.11(55)` eV (**`-2.88(1.43)%`**); `Re A`: conn `-23.06(40)`, disc `+0.62(40)` eV (**`-2.69(1.74)%`**) |
| 6 | ETMC 2023 (`2308.12458`, PRD 108, 094514) | Twisted-mass, $2+1+1$, local ($C'_{\mu\nu}$) | HP + deflation (`cB211`) | `cB211` (0.080), `cC211` (0.068), `cD211` (0.057), phys. $m_\pi$ | **Negative ($-$)** | Orbit 10 ($\|\vec q_1\|^2 = 0.516\,\mathrm{GeV}^2$, $\tau=0$): `cC211` **`-0.87(19)%`**, `cD211` **`-1.11(25)%`** (Table in Sec. 3.2) |
| 7 | BMW 2025 (`2305.04570`, PRD 111, 054511) | Staggered, $2+1+1$, conserved 1-link | Split-even + LMA + AMA | 6 spacings $a=0.131$–$0.063\,\mathrm{fm}$, phys. $m_\pi$ | **Negative ($-$)** | Cont. linear $a^2$: **`-1.33(19) × 10^-11`** (our refit: `-1.337(0.188)`, $\chi^2/\mathrm{dof}=3.36/4$); `a=0.064 fm`: `-0.860(0.181)` |
| 8 | RBC/UKQCD — Lin et al. 2025 (`2411.06349v2`) | Möbius DWF, $2+1$, $SO(4)$ coord-space | Split-even / one-end | **24D** ($a^{-1}=1.023\,\mathrm{GeV}$), **64I**, near-phys. $m_\pi$ | **Positive ($+$)** | `24D`: $F_d(0,0)=+4.1(7)\times 10^{-3}\,\mathrm{GeV}^{-1}$ (**`+1.45(25)%`** $SO(3)$, **`+1.44(25)%`** $SO(4)$), $a_\mu^{\mathrm{disc}}=+1.92(27)$ pt / $+1.70(23)$ $U(1)$; `64I`: $+3.4(3)\times 10^{-3}$ (**`+1.27(11)%`**), $a_\mu^{\mathrm{disc}}=+1.59(10)$ (v1: `1.81(15)`) |
| 9 | CLQCD — Su, Liu, Sun 2026 (`2607.27868`) | Clover, $2+1$ | Blending (no split-even) | `C24P29` ($a=0.10530(18)$, $m_\pi=292.7$) | **Positive ($+$)** | Table II ($|\vec q_1|\approx 0.49\,\mathrm{GeV}$): `(-Q^2,-Q^2)` **`+0.78(30)%`**, `(-Q^2,-Q^2/2)` **`+0.82(52)%`**, `(-Q^2,0)` **`+0.96(1.13)%`**; $A_d(0)/A_c(0)=+0.68(10)\%$ |

**Same-ensemble contradiction (`24ID` = `24D`, overlapping authors X. Feng & L.-C. Jin):**
$$\frac{F_{\mathrm{disc}}(0,0)}{F_{\mathrm{conn}}(0,0)}\Big|_{\mathrm{Lin25,\,24D}} = +1.45(25)\% \quad\text{vs}\quad \frac{\mathrm{Im}\,\mathcal{A}_{\mathrm{disc}}}{\mathrm{Im}\,\mathcal{A}_{\mathrm{conn}}}\Big|_{\mathrm{Christ23,\,24ID}} = -2.88(1.43)\%, \qquad \Delta = 2.99\sigma \;\;(2.98\sigma\text{ for }SO(4)).$$
This rules out any kinematic flip between $Q^2=0$ and $Q^2>0$, any $m_\pi$-dependence sign change, and any lattice-spacing artifact as the sole cause. (Also note: `2411.06349` uses `64I` `+1.27(11)%`, which differs from `Christ23` `Im A` by $2.90\sigma$.)

---

## 3. Matched-Kinematics Comparison & ETMC Flavor Decomposition

All curves were extracted directly from vector-PDF drawing primitives in the arXiv sources using [extract_pdf_data.py](file://code/extract_pdf_data.py) and calibrated to PDF tick marks (note: polygon band extraction in `bmw2025_tff_disc_band.csv` splits perimeter vertices into monotonic upper/lower branches to eliminate rounding artifacts; e.g. at $Q^2=2.00\,\mathrm{GeV}^2$, `low=-0.0003116`, `high=-0.0002869 GeV`).

### 3.1 Double-Virtual $Q^2 F_{\mathrm{disc}}(-Q^2,-Q^2)$ Comparison

From [hlbl_pi0_kernel.py](file://code/hlbl_pi0_kernel.py) and [hlbl_analysis_summary.json](file://data/hlbl_analysis_summary.json):

| $Q^2$ [GeV$^2$] | BMW25 (`a=0.064`) [MeV] | Lin25 `24D` pt [MeV] | Lin25 `24D` $U(1)$ [MeV] | Mainz23 E250 $F_d/F_c$ [%] | Ratio `Lin_pt / BMW` |
|---:|---:|---:|---:|---:|---:|
| 0.00 | ($Q^2 F=0$; see Sec. 4.3) | $F(0,0)=+4.1(7)\times 10^{-3}\,\mathrm{GeV}^{-1}$ | `64I`: $+3.4(3)\times 10^{-3}\,\mathrm{GeV}^{-1}$ | $-2.2(2.0)\%$ (@ 0.036) | opposite sign |
| 0.24 | $-0.453(0.024)$ | $+0.587(0.053)$ | $+0.554(0.045)$ | $-1.72(0.22)\%$ | $-1.30$ |
| 0.50 | $-0.642(0.022)$ | $+0.715(0.032)$ | $+0.721(0.025)$ | $-1.53(0.19)\%$ | $-1.11$ |
| 1.00 | $-0.598(0.013)$ | $+0.572(0.024)$ | $+0.598(0.015)$ | $-1.33(0.14)\%$ | $-0.96$ |
| 1.50 | $-0.448(0.010)$ | $+0.402(0.016)$ | $+0.404(0.012)$ | $-0.90(0.17)\%$ | $-0.90$ |
| 2.00 | $-0.299(0.012)$ | $+0.281(0.012)$ | $+0.275(0.008)$ | — | $-0.94$ |
| 2.50 | $-0.167(0.030)$ | $+0.200(0.010)$ | $+0.199(0.006)$ | — | $-1.19$ |

Fitting `Lin_24D_pt = kappa * BMW25(a=0.064)` over 21 points in $Q^2 \in [0.15, 2.15]\,\mathrm{GeV}^2$ gives:
$$\kappa = -0.958 \; (+0.011 / -0.010), \qquad \chi^2/\mathrm{dof} = 53.35/20.$$
(Points read from error bands are correlated across $Q^2$, so the $\chi^2/\mathrm{dof}$ indicates strong shape similarity alongside a mild excess of `Lin 24D` at $Q^2 \lesssim 0.5\,\mathrm{GeV}^2$, which foreshadows the low-$Q^2$ turnover analyzed in Sec. 4.3.)

### 3.2 ETMC 2023 Flavor Decomposition (Orbit 10, $|\vec q_1|^2 = 10(2\pi/L)^2 = 0.516\,\mathrm{GeV}^2$, $\tau=0$)

| Ensemble | $a$ [fm] | $V_{\mathrm{disc},l}/\mathrm{conn}$ | $V_{\mathrm{disc},s}/\mathrm{conn}$ | $V_{\mathrm{disc},c}/\mathrm{conn}$ | Total $(l+s+c)/\mathrm{conn}$ |
|---|---:|---:|---:|---:|---:|
| `cC211.060.80` | 0.06821(12) | $-1.18(0.11)\%$ | $+0.36(0.09)\%$ | $-0.05(0.13)\%$ | **$-0.87(0.19)\%$** |
| `cD211.054.96` | 0.05692(10) | $-1.36(0.13)\%$ | $+0.44(0.11)\%$ | $-0.19(0.18)\%$ | **$-1.11(0.25)\%$** |

Because $Q_{\mathrm{disc},s} = -Q_{\mathrm{disc},l}$ and the light loop dominates over the heavier strange loop ($|G_l| > |G_s|$), $l < 0$ and $s > 0$ yield a net negative sum matching the SU(3)-breaking expectation $(m_s - m_l) > 0$. The charm loop is statistically consistent with zero.

---

## 4. Exact 3D HLbL Kernel, Convergence, and Origin of the $2\times$ Magnitude Gap

All integrations use [hlbl_pi0_kernel.py](file://code/hlbl_pi0_kernel.py), implementing the exact Knecht–Nyffeler / Jegerlehner–Nyffeler / Nyffeler (2016, `arXiv:1602.03398`) weight functions $w_1(Q_1, Q_2, \tau)$ and $w_2(Q_1, Q_2, \tau)$ with mapped Gauss–Legendre quadrature ($Q = 0.35\,(1+u)/(1-u+2\cdot 0.35/Q_{\max})$).

### 4.1 Validation Against Analytic Limits and Published Benchmarks

- **Nyffeler (2016, `arXiv:1602.03398`) Table II extrema check:** `Max w1 = 4.563` (pub: `4.563`), `Min w1 = -0.0044` (pub: `-0.0044`), `Max w2 = 0.495` (pub: `0.495`).
- **Nyffeler (2016) $\tau \to \pm 1$ analytic limits:** ratio of numerical $w_2/\epsilon^{3/2}$ to exact formula at $\epsilon = 10^{-6}$ is `1.000001` ($\tau\to +1$) and `0.999985` ($\tau\to -1$); diagonal $\tau\to -1$ ratios $w_{1,2}/\sqrt{1+\tau}$ at $\epsilon = 10^{-7}$ are `1.000000` ($w_1$) and `0.999999` ($w_2$).
- **Exact Gâteaux-derivative bilinearity:** for $F_{\mathrm{disc}} = -0.015\,F_{\mathrm{conn}}$, $\left.\frac{d}{d\varepsilon} A\right|_0 = -1.748469 = -0.030\,A[F_{\mathrm{conn}}]$ exactly, $A[F_{\mathrm{disc}}] = 0.013114 = 0.015^2 A[F_{\mathrm{conn}}]$, and $A[F_{\mathrm{conn}}+F_{\mathrm{disc}}] - A[F_{\mathrm{conn}}] = -1.735356$ (single-virtual and double-virtual legs contribute $50.00\%$ each for a uniform shift).
- **Published benchmarks ($10^{-11}$):**
  - VMD ($M_V = 0.77\,\mathrm{GeV}$, $F_\pi = 0.0920\,\mathrm{GeV}$): **`56.984`** (JN09: `57.0`); with $F_\pi = 0.092277\,\mathrm{GeV}$: `56.642`.
  - LMD+V: **`62.943`** (JN09: `62.9`).
  - BMW 2025 continuum $z$-expansion: **`58.286`** (pub: `57.8(1.8)(0.9)`).
  - Mainz 2019 ancillary `TFF.dat` ($Q^2\le 4.975\,\mathrm{GeV}^2$ + LMD+V tail): **`58.613`** (`56.413` cut-only; pub: `59.7(3.6)`).

### 4.2 Quadrature & UV-Cutoff Convergence Table ($a_\mu^{\pi^0\text{-pole}} \times 10^{11}$)

| $(n_Q, n_\tau, Q_{\max}\,\mathrm{[GeV]})$ | VMD ($F_\pi=0.092277$) | LMD+V | BMW25 $z$-exp |
|---|---:|---:|---:|
| (24, 16, 10.0) | 56.64929 | 62.85021 | 58.18459 |
| (32, 20, 20.0) | 56.64481 | 62.92102 | 58.26133 |
| (48, 28, 30.0) | 56.64260 | 62.93281 | 58.27466 |
| (64, 36, 50.0) | 56.64221 | 62.93962 | 58.28231 |
| (96, 48, 80.0) | 56.64206 | 62.94193 | 58.28493 |
| (128, 64, 120.0) | 56.64203 | 62.94279 | 58.28589 |

UV cutoff scan at fixed $(n_Q, n_\tau) = (96, 48)$: $Q_{\max} = 2, 5, 10, 20, 50, 80, 150\,\mathrm{GeV}$ gives LMD+V $= 60.504, 62.539, 62.842, 62.918, 62.939, 62.942, 62.943$ and BMW25 $= 56.007, 57.870, 58.177, 58.259, 58.282, 58.285, 58.286$. Results reported below on `(64, 36, 50.0)` are converged to $< 0.004 \times 10^{-11}$ (and $< 0.001 \times 10^{-11}$ for the rapidly falling disconnected integrand).

### 4.3 Low-$Q^2$ ($F_{\mathrm{disc}}(0,0)$) and $r_{\mathrm{cut}}=1.8\,\mathrm{fm}$ Audit: Why $|a_\mu^{\mathrm{disc}}|$ Differs by $2.2\times$

Although $|\mathrm{Lin}_{24\mathrm{D}}^{\mathrm{pt}}/\mathrm{BMW}_{0.064}| = 0.958$ for $Q^2 \in [0.2, 2.2]\,\mathrm{GeV}^2$, their published $a_\mu^{\mathrm{disc}}$ magnitudes differ by $2.2\times$: BMW (`a=0.064 fm`) gives $-0.860(181)\times 10^{-11}$, while Lin (`24D`) gives $+1.92(27)$ (pt) and $+1.70(23)$ ($U(1)$). Testing 2D ansätze in `hlbl_pi0_kernel.py` and [verify_pheno_and_systematics.py](file://code/verify_pheno_and_systematics.py) exposes the exact reason:

1. **Simple 1-VMD extrapolations fail to fit the turnover shape** ($\chi^2/\mathrm{dof} = 112.5/43$ for BMW25, $405.7/14$ for Lin `24D` pt, $900.1/14$ for Lin `24D` $U(1)$), and overestimate $|\delta A|$ (`-1.94`, `+2.96`, `+3.50`). Factorized tripole `(1+Q1^2/M^2)^-1.5 (1+Q2^2/M^2)^-1.5` gives `-1.65` (BMW), `+2.49` (Lin pt), `+2.72` (Lin $U(1)$), `-1.85` (Mainz E250).
2. **Low-$Q^2$ intercept fit $F_{\mathrm{disc}}(-Q_1^2,-Q_2^2) = [c_0 + c_1(Q_1^2+Q_2^2)]\,[(1+Q_1^2/M^2)(1+Q_2^2/M^2)]^{-p}$:**

| Dataset | Fit ($p$, $c_0$) | $c_0$ [$10^{-3}\,\mathrm{GeV}^{-1}$] | $M$ [GeV] | $\chi^2/\mathrm{dof}$ | $\delta A$ [$10^{-11}$] |
|---|---|---:|---:|---:|---:|
| BMW25 (`a=0.064`, 46 `p0` pts) | $p=2.0$, free | $-0.573(0.815)$ | 0.775 | **42.3/43** | **$-0.948$** |
| BMW25 | $p=2.0$, $c_0=0$ | $0$ (fixed) | 0.762 | 42.8/44 | $-0.829$ |
| BMW25 | $p=2.0$, $c_0=-3.4\times 10^{-3}$ | $-3.40$ (fixed) | 0.880 | **58.6/44** | $-1.584$ |
| BMW25 | $p=2.5$, free | $-1.758(0.543)$ | 1.052 | 38.6/43 | $-1.113$ |
| BMW25 | $p=2.5$, $c_0=0$ | $0$ (fixed) | 0.985 | 47.6/44 | $-0.689$ |
| Mainz23 E250 (31 pts) | $p=2.0$, free | $-4.186(1.578)$ | 0.980 | 33.9/28 | **$-1.843$** |
| Mainz23 E250 | $p=2.0$, $c_0=0$ | $0$ (fixed) | 0.744 | 38.6/29 | $-0.978$ |
| Mainz23 E250 | $p=2.5$, free | $-3.914(1.202)$ | 1.262 | 33.6/28 | $-1.753$ |

BMW25's $a=0.064\,\mathrm{fm}$ data strongly prefer a small $|F_{\mathrm{disc}}(0,0)|$ (reproducing their published `-0.860(181)`!) and disfavor forcing $|c_0| = 3.4\times 10^{-3}\,\mathrm{GeV}^{-1}$ (`|Lin 2025 64I|`) by $\Delta\chi^2 = 16.33$ (**$4.04\sigma$**, modulo band correlations). Conversely, Mainz E250 has larger low-$Q^2$ uncertainties and weakly favors nonzero $c_0$ ($\Delta\chi^2 = 4.66$ vs $c_0=0$). **Note:** Because the HLbL kernel peaks around $Q_{1,2} \sim 0.1$–$0.2\,\mathrm{GeV}$ (Sec. 4.1), $F_{\mathrm{disc}}(0,0)$ and the low-$Q^2$ single-virtual slope directly dominate the remaining factor-of-2 magnitude spread between $-0.9$ and $-1.8 \times 10^{-11}$.

3. **Lin et al. (2025) `amu_rslice.pdf` long-distance truncation audit:** Lin et al. (2025) truncate the disconnected $r$-integral at $r_{\mathrm{cut}} = 1.8\,\mathrm{fm}$ (citing large-distance noise, neglecting truncation error). Integrating the digitized discrete slices ($\Delta r = 0.208\,\mathrm{fm}$, Riemann sum; uncertainties assume uncorrelated bins and are therefore only rough lower bounds on true correlated errors):

| Series | $I[r\le 1.8\,\mathrm{fm}]$ | $I[1.8 < r \le 3.0\,\mathrm{fm}]$ | $I[r > 1.8\,\mathrm{fm}]$ | $I[\mathrm{all}]$ |
|---|---:|---:|---:|---:|
| `conn_64I` [$10^{-11}$] | $+50.533(0.151)$ | $+4.977(0.083)$ | $+5.038(0.093)$ | $+55.571(0.177)$ |
| `disc_64I` [$10^{-11}$] | $+1.556(0.050)$ | **$-0.743(0.154)$** | $-0.711(0.212)$ | $+0.846(0.218)$ |
| `disc_24D` [$10^{-11}$] | $+2.111(0.159)$ | **$-0.746(0.405)$** | $-0.403(0.467)$ | $+1.707(0.493)$ |

Notice that **both** `64I` and `24D` display a negative excursion for $r \in [1.8, 3.0]\,\mathrm{fm}$. Note two minor digitization caveats: (i) both disconnected series in `lin2025_amu_rslice.csv` start at $r = 0.419\,\mathrm{fm}$ (omitting the small $r \approx 0.222\,\mathrm{fm}$ bin present in `conn_64I`), and (ii) our uniform-$\Delta r$ Riemann sum gives `conn_64I` $I[\mathrm{all}] = 55.57\times 10^{-11}$ versus `59.08(47)` in Table `tab:syst_budget` (~6% lower due to discrete-bin/missing-tail offset beyond the plotted $r$-window and finite-$r$ slicing vs the full continuum integral). Without raw jackknife covariances one cannot distinguish a physical long-distance ($Q^2\to 0$) turnover from correlated statistical noise, so the neglected $r > 1.8\,\mathrm{fm}$ truncation uncertainty in Lin et al. (2025) is potentially comparable to the entire difference between `|Lin 64I|` ($1.59$) and `BMW 0.064 fm` ($0.86$).

### 4.4 BMW 2025 Continuum-Extrapolation Sensitivity (`amu_disc.pdf`)

Refitting the 6 digitized BMW 2025 ensembles ($a = 0.0634, 0.0770, 0.0937, 0.1103, 0.1156, 0.1314\,\mathrm{fm}$):
- Linear in $a^2$ (all 6): **$-1.337(0.188)\times 10^{-11}$**, slope $+70.3\,\mathrm{fm}^{-2}$, $\chi^2/\mathrm{dof} = 3.36/4$ (reproduces BMW's published $-1.33(19)$).
- Quadratic in $a^2 + a^4$ (all 6): **$-0.872(0.433)\times 10^{-11}$**, $\chi^2/\mathrm{dof} = 1.94/3$.
- Linear in $a^2$ (drop coarsest $a=0.1314\,\mathrm{fm}$): **$-1.252(0.235)\times 10^{-11}$**, $\chi^2/\mathrm{dof} = 3.00/3$.
- Linear in $a^2$ (finest 3): **$-0.869(0.336)\times 10^{-11}$**, $\chi^2/\mathrm{dof} = 0.18/1$.
- Constant (finest 3): **$-0.914(0.100)\times 10^{-11}$**, $\chi^2/\mathrm{dof} = 0.20/2$.

Thus, within BMW's own dataset, the finest 3 points are consistent with a flat plateau near $-0.91(10)$, while the linear-$a^2$ fit driven by the coarser staggered ensembles (subject to taste-breaking shifts) pulls the intercept to $-1.33(19)$.

---

## 5. Independent Phenomenological and Chiral-Limit Checks

Executed in [verify_pheno_and_systematics.py](file://code/verify_pheno_and_systematics.py) (exit code 0).

### 5.1 $\omega$–$\phi$ Mass and Current Mixing (Phenomenological Consistency Check, *Not* a Theorem)

In the ideal basis $(\omega_I, \phi_I) = \left(\frac{\bar u u + \bar d d}{\sqrt{2}}, \bar s s\right)$ with isoscalar EM coupling $J^{I=0} = \frac{1}{3\sqrt{2}}\omega_I - \frac{1}{3}\phi_I$ and OZI-allowed $\pi^0\rho V$ coupling $(g, 0)$:

- **Pure mass mixing** $M^2 = \begin{pmatrix} m_l^2 + 2\delta & \sqrt{2}\delta \\ \sqrt{2}\delta & m_s^2 + \delta\end{pmatrix}$ fixed with **zero free parameters** by $M_\omega^2 - M_\rho^2 = 2\delta = +0.01153\,\mathrm{GeV}^2$ ($\delta = +0.00576\,\mathrm{GeV}^2 > 0$, PDG $M_\rho = 0.77526$, $M_\omega = 0.78266$, $M_\phi = 1.01946\,\mathrm{GeV}$):
  - $F_{\mathrm{disc},l}/g = -\frac{\sqrt{2}\delta}{3(Q^2+m_l^2)^2} < 0$; $F_{\mathrm{disc},s}/g = +\frac{\sqrt{2}\delta}{3(Q^2+m_l^2)(Q^2+m_s^2)} > 0$ (matches ETMC's signs!).
  - $F_{\mathrm{disc}}/g = -\frac{\sqrt{2}\delta(m_s^2-m_l^2)}{3(Q^2+m_l^2)^2(Q^2+m_s^2)} < 0$ (vanishes identically in $SU(3)$ limit $m_s=m_l$, **nonzero** in $SU(2)$ chiral limit $m_l=0, m_s\neq 0$).
  - Timelike residue ratio $r_\phi/r_\omega = -\frac{2\delta}{m_s^2-m_l^2} = -0.0270 < 0$ (same sign as Hoferichter et al. 2018 `arXiv:1808.04823` Table 1: $c_\phi/c_\omega = -0.407/2.86 = -0.1423$; PDG decay-width magnitude $|r_\phi/r_\omega| = 0.0963$).
  - $a_\mu^{\mathrm{HVP,disc}} \propto -\delta(m_s^2-m_l^2)^2 < 0$ (matches the established negative lattice HVP disconnected sign).
  - Numerical predictions: $F_{\mathrm{disc}}(0,0)/F_{\mathrm{conn}}(0,0) = -0.773\%$, $F_{\mathrm{disc},s}/F_{\mathrm{conn}}|_{0.516\,\mathrm{GeV}^2} = +0.28\%$ (ETMC: $+0.36\%$ `cC211`, $+0.44\%$ `cD211`), and **$\delta A_{\mathrm{disc}} = -0.689\times 10^{-11}$**.
- **Pure current mixing** $K = \begin{pmatrix} 1 & \chi \\ \chi & 1\end{pmatrix}$: yields $r_\phi/r_\omega < 0$ for $\chi > 0$, $F_{\mathrm{disc},s} = +\frac{\chi Q^2}{3(Q^2+m_l^2)(Q^2+m_s^2)} > 0$ vanishing at $Q^2=0$, and $F_{\mathrm{disc},l} = \mathcal{O}(\chi^2) > 0$, while shifting $M_\omega^2 - M_\rho^2 < 0$.
- **Caveat:** Pure mass mixing underpredicts $|r_\phi/r_\omega|$ by $3.5$–$5\times$ and falls off too slowly at large $Q^2$ (giving a poor fit to BMW25 $\chi^2/\mathrm{dof} = 1672/44$ when scaled up), while pure current mixing has the wrong sign for $M_\omega^2 - M_\rho^2$. Momentum-dependent $K\bar K$ loops and higher vector resonances ($\omega', \omega'', \phi'$) are clearly required; therefore this serves only as an independent **sign consistency check**, not a proof.

### 5.2 Chiral-Limit Audit of Lin et al. (2025)'s $C_7^{Wr}$ vs Lin et al. (2026)

Lin et al. (2025, `pi-pole.tex` line 1041) wrote: *"Noting that the disconnected contribution to $F_\pi \mathcal{F}_{\pi^0\gamma\gamma}(0,0)$ vanishes in the chiral limit, we therefore can calculate the slope using the data from the 64I ensemble alone, obtaining $C_7^{Wr,\mathrm{disc}} = -0.77(7)\times 10^{-3}\,\mathrm{GeV}^{-2}$."* Crucially, $F_{\mathrm{disc}}(0,0)$ vanishes identically in the **$SU(3)$** flavor limit ($m_l = m_s$), including the $SU(3)$ chiral limit ($m_l = m_s = 0$), **not** generally in the **$SU(2)$** chiral limit ($m_l = 0, m_s \neq 0$) where $K_0^{\mathrm{disc}} = [F_\pi F_{\mathrm{disc}}(0,0)]_{m_l=0,m_s\neq 0}$ can remain nonzero (cf. Sec. 5.1).

In the anomalous PCAC decomposition of Lin et al. (2026, `arXiv:2608.31024`, Eq. (12); Eq. (11) defines $\Delta K = \Delta K^{\mathrm{IS}} + \Delta K^{\mathrm{IB}}$),
$$\Delta K^{\mathrm{IS}} = \left(\hat{\mathcal{K}}^{(3)}(m_\pi^2) - \hat{\mathcal{K}}^{(3)}(0)\right)\Big|_{\delta m = 0}.$$
For the **total** (`conn + disc`) amplitude, anomaly non-renormalization fixes $\hat{\mathcal{K}}^{(3)}(0) = K_0$ identically, so $\Delta K^{\mathrm{IS,tot}} = -\frac{64}{3} C_7^{Wr} m_\pi^2 + \mathcal{O}(m_\pi^4)$ exactly. For `disc` **alone**, $\hat{\mathcal{K}}^{(3),\mathrm{disc}}(0)$ evaluated at $m_\pi = 143.1\,\mathrm{MeV}$ can differ from $K_0^{\mathrm{disc}}$ by an $\mathcal{O}(m_\pi^2)$ splitting $+c_0' m_\pi^2$ (canceled by $-c_0' m_\pi^2$ in `conn`). Evaluating every piece at `24D` ($m_\pi = 143.1\,\mathrm{MeV}$) removes this loophole completely:

| Piece (`24D`, $m_\pi = 143.1\,\mathrm{MeV}$) | Predicted $\Delta K^{\mathrm{IS}}/K_0$ | Measured (`2608.31024` Tab. I) | Tension |
|---|---:|---:|---:|
| `disc` (`24D` $F_d/F_c$, assuming $K_0^{\mathrm{disc}}=0$, $c_0'=0$) | $+1.45(0.25)\%$ | $-0.14(0.20)\%$ | **$+4.99\sigma$** |
| `disc` (`64I` $C_7^{Wr,\mathrm{disc}}=-0.77(7)\times 10^{-3}\,\mathrm{GeV}^{-2}$) | $+1.33(0.12)\%$ | $-0.14(0.20)\%$ | **$+6.28\sigma$** |
| `conn` (`Lin 2025` $C_7^{Wr,\mathrm{conn}}=-0.61(11)\times 10^{-3}\,\mathrm{GeV}^{-2}$) | $+1.05(0.19)\%$ | $+0.36(0.16)\%$ | **$+2.79\sigma$** |
| **`tot = conn + disc` (`Lin 2025` $C_7^{Wr}=-1.38(13)\times 10^{-3}\,\mathrm{GeV}^{-2}$, free of $c_0' m_\pi^2$)** | **$+2.38(0.22)\%$** | **$+0.22(0.26)\%$** | **$+6.29\sigma$** |
| `tot` (`Mainz 2019` $C_7^{Wr}=+0.16(18)\times 10^{-3}\,\mathrm{GeV}^{-2}$, free of $c_0' m_\pi^2$) | $-0.28(0.31)\%$ | $+0.22(0.26)\%$ | $-1.22\sigma$ |

(`2608.31024` also measures $\Delta K^{\mathrm{IS,disc}}/K_0 = +0.04(31)\%$ on `32Dfine`.) Thus the total-amplitude test — completely immune to any $c_0' m_\pi^2$ splitting between `conn` and `disc` — strongly disfavors Lin et al. (2025)'s $C_7^{Wr} = -1.38(13)\times 10^{-3}\,\mathrm{GeV}^{-2}$ (**$6.29\sigma$**), while Mainz 2019's $+0.16(18)\times 10^{-3}\,\mathrm{GeV}^{-2}$ agrees at $-1.22\sigma$. For the disconnected piece specifically, an $SU(3)$-breaking term proportional to $m_s - m_l$ yields an expected $m_l$-derivative shift of $\sim 1.4\% \times m_\pi^2/(m_K^2 - m_\pi^2) \approx 0.13\%$, compatible with $-0.14(20)\%$.

---

## 6. Continuum Estimate, Impact on $a_\mu^{\pi^0\text{-pole}}$, and Open Issues

### 6.1 Continuum Pool & Impact on WP25 / Dispersive $a_\mu^{\pi^0\text{-pole}}$

Combining the two continuum-extrapolated negative-sign determinations (Mainz 2019 $-1.00(50)$ and BMW 2025 $-1.33(19)$):
$$\left.\frac{d}{d\varepsilon} A[F_{\mathrm{conn}} + \varepsilon F_{\mathrm{disc}}]\right|_{\varepsilon=0}^{\text{neg. pool}} = -1.29(18)\times 10^{-11} \qquad (\chi^2/\mathrm{dof} = 0.38/1).$$
As a sign-agnostic *magnitude* sensitivity check, pooling `|Mainz 2019|`, `|BMW 2025|`, and `|Lin 2025 64I|` ($1.59(10)$) gives $1.517(0.087)$ [Birge-scaled $0.099$] $\times 10^{-11}$ ($\chi^2/\mathrm{dof} = 2.57/2$; `BMW25` vs `|Lin25 64I|` magnitude tension $1.21\sigma$, vs `|Lin25 24D U1|` $1.24\sigma$, vs `|Lin25 24D pt|` $1.79\sigma$).

Impact relative to the WP25 footnote-45 baseline $a_\mu^{\pi^0\text{-pole,conn}} = 59.4(1.42)\times 10^{-11}$ (combining `0.9_stat` and `1.1_syst`) and Hoferichter et al. (2018, `arXiv:1808.04823`) dispersive $62.6^{+3.0}_{-2.5}\times 10^{-11}$:

| Scenario | $\delta A_{\mathrm{disc}}$ [$10^{-11}$] | $a_\mu^{\pi^0\text{-pole}}$ [$10^{-11}$] | Tension vs Disp18 |
|---|---:|---:|---:|
| Negative: Mainz19 + BMW25 pool | $-1.29(0.18)$ | $58.11(1.43)$ | $1.56\sigma$ |
| Negative: BMW25 cont. linear-$a^2$ | $-1.33(0.19)$ | $58.07(1.43)$ | $1.57\sigma$ |
| Negative: BMW25 $p=2.0$ ($a=0.064$) | $-0.95(0.18)$ | $58.45(1.43)$ | $1.44\sigma$ |
| Negative: `|Lin25 64I|` ($r\le 1.8\,\mathrm{fm}$) | $-1.59(0.10)$ | $57.81(1.42)$ | $1.66\sigma$ |
| Negative: Mainz23 E250 $p=2.0$ | $-1.84(0.25)$ | $57.56(1.44)$ | $1.75\sigma$ |
| Positive: Lin25 `64I` (published) | $+1.59(0.10)$ | $60.99(1.42)$ | $0.56\sigma$ |

### 6.2 What Remains Open (Why Verdict is `partial`)

1. **Exact root cause in unreleased code:** Neither `arXiv:2411.06349` nor `arXiv:2607.27868` releases its lattice contraction code or raw correlators. We prove no convention/Wick/resolvent/momentum-frame difference can flip the sign, and pinpoint a $2.99\sigma$ contradiction on the same `24ID`=`24D` ensemble, but confirming the exact sign bug requires an independent author check of the raw contraction signs (especially `Christ 2023` vs `Lin 2025` on the exact same `24ID`/`24D` configurations, and `Cpt/calculation.tex` Eqs. (43) & (145) in `2607.27868`).
2. **Low-$Q^2$ ($F_{\mathrm{disc}}(0,0)$), single-virtual $F_{\mathrm{disc}}(-Q^2,0)$, and continuum/IV limits:** No continuum- and infinite-volume-extrapolated lattice table of $F_{\mathrm{disc}}(-Q_1^2, -Q_2^2)$ (especially in the kernel peak $Q_{1,2} \le 0.5\,\mathrm{GeV}$ and single-virtual slice) is publicly released. Generating new physical-mass ensembles is outside a 16-CPU-core budget.
3. **Correlated long-distance errors beyond $r_{\mathrm{cut}}=1.8\,\mathrm{fm}$** in `2411.06349` and **continuum/taste-breaking curvature** in BMW's staggered `amu_disc` extrapolation (`-0.87(43)` quadratic vs `-1.34(19)` linear $a^2$) leave a systematic magnitude envelope of roughly $-0.9$ to $-1.8 \times 10^{-11}$.
4. **Full covariance matrices of digitized plots:** Fits to `BMW25`, `Lin25`, and `Mainz23 E250` PDF curves omit bin-to-bin correlations. (Zenodo API returned HTTP 403 and was not bypassed.)

---

## 7. Files and Exact Reproduction Commands

**Code:**
- [extract_pdf_data.py](file://code/extract_pdf_data.py) — vector-PDF primitive extraction to `submission/PC-005757/data/`.
- [verify_wick_signs.py](file://code/verify_wick_signs.py) — exact Grassmann, $SU(3)$ Wilson-Dirac, ETMC rotation, resolvent, and $\gamma_5$-placement checks.
- [hlbl_pi0_kernel.py](file://code/hlbl_pi0_kernel.py) — exact 3D HLbL kernel, Nyffeler (2016) checks, convergence table, matched kinematics, 2D fits, continuum pools.
- [verify_pheno_and_systematics.py](file://code/verify_pheno_and_systematics.py) — SymPy $\omega$–$\phi$ mass/current mixing, low-$Q^2$ $c_0$ fits, `amu_rslice.pdf` audit, `2608.31024` $C_7^{Wr,\mathrm{disc}}$ check, WP25/Disp18 impact.

**Data (`submission/PC-005757/data/`):** `bmw2025_tff_disc.csv`, `bmw2025_tff_disc_band.csv`, `bmw2025_amu_disc.csv`, `bmw2025_amu_disc_band.csv`, `lin2025_fqq_disc_24D.csv`, `lin2025_amu_rslice.csv`, `mainz2019_damu_disc.csv`, `mainz2019_TFF.dat` (copied from `arXiv:1903.09471/anc/TFF.dat`), `mainz2023_e250_ratio_dv.csv`, `mainz2023_e250_A1.csv`, `etmc2023_cC211_Atilde.csv`, `etmc2023_cD211_Atilde.csv`, `su2026_c24p29_Atau.csv`, `hlbl_analysis_summary.json`, `pheno_and_systematics.json`.

**Run commands (1 CPU core; ~25 s total for the three analysis scripts using pre-extracted `data/`):**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  bash -c '
  PY=<path>
  $PY submission/PC-005757/code/verify_wick_signs.py
  $PY submission/PC-005757/code/hlbl_pi0_kernel.py
  $PY submission/PC-005757/code/verify_pheno_and_systematics.py
'
```
(Re-running `extract_pdf_data.py` additionally requires the arXiv e-print source trees under `./.tmp/pc005757/src_<id>/`.)
