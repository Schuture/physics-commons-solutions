# Chiral Scalar-to-Baryon Mass Hierarchy Below the Conformal Window (PC-012442)

## 1. Summary and Verdict

**Verdict: `partial`.**

For four-dimensional vectorlike $\mathrm{SU}(N_c)$ gauge theories with $N_f$ degenerate fundamental Dirac fermions on the chirally broken side $N_f < N_f^*(N_c)$ of the infrared conformal window, existing continuum-extrapolated lattice data spanning multiple $N_f$ values do not exist, and neither first-principles proof nor current single-spacing $N_f=8$ simulations settle whether $m_D \equiv \mathrm{Re}\sqrt{s_D}$ is strictly zero or strictly positive in the continuum chiral limit $m_f \to 0$, nor the asymptotic $N_f \nearrow N_f^*(N_c)$ scaling of $m_D / M_B$.

Within leading-order (LO) dilaton effective field theory (dEFT) coupled minimally to the lightest baryon ($\delta\mathcal{L}_B = -g_B \chi \bar{B}B$), this work establishes three definite, checkable results:

1. **Exact potential-independent identities, a correction to $R_{S,N_f}$, and a closed-form $V_\Delta$ extrapolation formula** (§3):
   - We prove $\frac{d}{dF_\pi}(M_\pi^2 F_\pi^{2-y}) = \frac{2}{y N_f P}\frac{M_D^2}{F_\pi^{y-1}} > 0$ and the exact LO baryon Feynman–Hellmann slope identity $\eta(m) \equiv \frac{d\ln M_B}{d\ln m} = \frac{d\ln F_\pi}{d\ln m} = \frac{y N_f P}{2}\frac{M_\pi^2}{M_D^2} = \frac{|F_S|}{F_d}$.
   - We show that the diagnostic $R_{S,N_f} \equiv \sqrt{\frac{N_f}{2}}\frac{M_\pi F_\pi}{M_D |F_S|}$ satisfies $R_{S,N_f}(m) = (y\eta(m))^{-1/2} = \sqrt{\frac{4-y}{y}}\sqrt{1 + x(m)^2}$ with $x^2 \equiv (M_D^2 - (M_D)_{\rm GMOR}^2)/(M_D)_{\rm GMOR}^2$, correcting the inverted formula $R_{S,N_f} = (1+x^2)^{-1/2} \le 1$ written in arXiv:2312.13761v3, App. B.3 (note: we did not inspect the paywalled text of the 2026 erratum *Phys. Rev. D* 113, 039902). At LO, the confining phase ($m_D > 0$, $\Delta < 4$) gives $R_{S,N_f} > \sqrt{(4-y)/y}$ increasing as $m \to 0$, whereas the conformal $A>0, B<0, \Delta>4$ branch gives $R_{S,N_f} < \sqrt{(4-y)/y}$.
   - For the two-term potential $V_\Delta(\chi) = \frac{m_d^2 \chi^4}{4(4-\Delta)f_d^2}\left[1 - \frac{4}{\Delta}(\chi/f_d)^{\Delta-4}\right]$ ($\Delta \in (0,4]$, with smooth $\Delta\to 4$ limit $V_4$), we derive the exact identity $\frac{m_d}{M_B(0)} = \frac{M_D(m)}{M_B(m)}\sqrt{1 - (\Delta - y)\eta(m)}$ and $r(m) = F_\pi(m)/f_\pi = \left[\frac{1-(\Delta-y)\eta}{1-(4-y)\eta}\right]^{1/(4-\Delta)}$. Thus proximity to the conformal boundary ($\eta \to (4-y)^{-1} = (1+\gamma_*)^{-1}$) suppresses $m_d/M_B(0)$ parametrically to zero in the $V_\Delta$ family if and only if $4 - \Delta \to 0^+$ (as in Golterman–Shamir dChPT), whereas fixed $\Delta \in (y,4)$ retains a nonzero factor $\sqrt{(4-\Delta)/(1+\gamma_*)}$ relative to $M_D(m)/M_B(m)$.

2. **Joint multi-collaboration LO dEFT + baryon chiral extrapolations for $\mathrm{SU}(3)$, $N_f = 8$ (and $N_f = 4$ benchmark)** (§4–§5):
   - Reproducing three published $N_f = 8$ dEFT benchmarks (arXiv:2512.16863 Table I, arXiv:2305.03665 Table I, arXiv:2401.00267 Table I) to $\le 0.3$ in $\chi^2$, we jointly analyze LSD ($\beta_F = 4.8$, nHYP staggered; arXiv:2306.06095 + arXiv:1807.08411 + arXiv:2106.13534) and LatKMI ($\beta = 3.8$, HISQ; arXiv:1610.07011 + arXiv:2505.08658) datasets using the common $F_\pi \approx 92\text{ MeV}$ convention ($F_\pi^{\rm LSD} = F_\pi^{\rm KMI}/\sqrt{2}$).
   - In LSD $N_f = 8$, $R_{S,8}(m_q)$ rises monotonically from $1.001(89)$ ($am_q=0.00889$) to $1.179(96)$ ($am_q=0.00125$), linear fit $1.162(89) - 20.0(14.2)\,m_q$ ($\chi^2/\text{dof}=0.55/3$), lying above the LO $m_D=0$ prediction $\sqrt{(4-y)/y} = 0.955$ at $y=2.091$ ($\chi^2/\text{dof}=8.37/5$; $4.10/5$ at $y=2$).
   - Tree-level $m_d^{\rm tree}/M_B(0)$ for $N_f = 8$ is controlled primarily by the assumed potential shape:
     - **Unconstrained $V_\Delta$:** LSD 25-pt ($M_\pi,F_\pi,M_d,F_S,M_N$) gives $\chi^2/\text{dof}=5.83/18$, $\Delta = 2.81\,[2.37, 3.23]$ (68% bootstrap), $m_d^{\rm tree}/M_B = 0.424\,[0.361, 0.484]$ (95%: $[0.294, 0.549]$); LSD 30-pt (+$a_0^{(2)}$) gives $0.396$ ($\Delta=3.01$); LSD largest-volume $M_N$ gives $0.418$ ($\Delta=2.91$); LatKMI $n=4$ ($m_f\le 0.020$, $\chi^2/\text{dof}=5.83/9$) gives $0.351$ ($\Delta=2.73$); LatKMI $n=5$ ($m_f\le 0.030$, $\chi^2/\text{dof}=50.58/13$) gives $0.238\,[0.184, 0.302]$ ($\Delta=3.67\,[3.36, 4.00]$).
     - **Logarithmic $V_4$ ($\Delta = 4$, Golterman–Shamir dChPT):** LSD 25-pt gives $\chi^2/\text{dof}=13.63/19$ ($\Delta\chi^2 = +7.81$ relative to $V_\Delta$), $m_d^{\rm tree}/M_B = 0.188\,[0.167, 0.208]$ ($r_1 = 18.3\,[9.0, 48.5]$); LatKMI $n=4$ gives $0.165$; LatKMI $n=5$ gives $0.176\,[0.160, 0.193]$. Both collaborations agree to $\sim 10\%$ under $V_4$.
     - **Truncation non-uniqueness:** Adding a third spurion term $C_2 \chi^{2\Delta-4}$ at fixed $\Delta = 3.06$ on LSD 25-pt shifts $m_d^{\rm tree}/M_B$ across $0.227\text{--}0.481$ while changing $\chi^2$ by $< 0.7$.
     - **Comparison with $N_f = 4$ and QCD:** LSD $N_f = 4$ ($\beta_F=6.6$) gives $m_d^{\rm tree}/M_B = 0.421$ under $V_4$ ($r_1 = 1.26$, $\chi^2/\text{dof}=17.02/6$; LO CFT excluded at $\chi^2/\text{dof}=2224/7$), compared with QCD $\mathrm{Re}\sqrt{s_\sigma}/\bar{m}_N \approx 441/826 \approx 0.53$ ($441/939 \approx 0.47$ at physical $M_N$). Thus under $V_4$, $m_d^{\rm tree}/M_B$ drops by a factor $\approx 2.2$ from $N_f=4$ to $N_f=8$; under unconstrained $V_\Delta$ on LSD, it shows no tree-level drop at all ($\approx 0.42$).
     - **LO $m_D = 0$ (mass-deformed CFT) test:** On LSD 25-pt, pure $A\chi^4$ gives $\chi^2/\text{dof}=35.25/20$ ($\mathrm{AIC}=45.3$, vs $19.8$ for $V_\Delta$ and $25.6$ for $V_4$); on LSD 30-pt, $121.80/25$ (generic CFT $228.00/23$). This excludes **LO** constant-$\gamma^*$ hyperscaling, not NLO-corrected conformal fits (cf. arXiv:2305.03665).

3. **Chiral-limit ($M_\pi = 0$) $D \to \pi\pi$ width and unitarized $0^{++}$ pole shift** (§6):
   - In the chiral limit, a massive dilaton decays to all $N_f^2 - 1$ massless pNGBs with tree-level width $\Gamma_D^{\rm tree}/m_d = \frac{N_f^2 - 1}{32\pi}(m_d/f_d)^2$. At $N_f = 8$ ($N_f^2 - 1 = 63$), the LSD 25-pt $V_\Delta$ fit gives $\Gamma_D^{\rm tree}/m_d = 1.46\,[1.05, 1.97]$ (exceeding unity, so $m_d^{\rm tree}$ is not a good proxy for $\mathrm{Re}\sqrt{s_D}$), whereas $V_4$ gives $0.28\,[0.23, 0.34]$ (LSD) and $0.12\,[0.08, 0.18]$ (LatKMI $n=5$).
   - Applying model unitarizations ($K$-matrix and 1-loop massless-pion bubble resummation across $\mu \in \{m_d, f_d, M_B, \Lambda_\chi\}$ and $c_{\rm sub}\in\{0,1\}$) to the exact LO $\mathrm{SU}(N_f)$ flavor-singlet $J=0$ amplitude yields **two** second-sheet $K$-matrix poles in every $N_f = 8$ fit (a dilaton-dominated pole and a broad Weinberg-like $\pi\pi$ rescattering pole, swapping order near $m_d^{\rm tree}/M_B \sim 0.25\text{--}0.35$). The **lightest** $0^{++}$ pole sits in $m_D^{\rm pole}/M_B \approx 0.16\text{--}0.32$ across both collaborations and both potentials ($0.263 - 0.159i$ [$K$-matrix] and $0.293\text{--}0.311$ [bubble] for LSD $V_\Delta$, alongside a heavier hybridized $K$-matrix pole at $1.053 - 0.252i$; and $0.254 - 0.203i$ [lightest, Weinberg-like] alongside a narrow dilaton-dominated $K$-matrix pole at $0.399 - 0.044i$ for KMI $n=4$ $V_\Delta$). In the decoupled limit $m_d \to \infty$, pure Weinberg $K$-matrix unitarization gives $\mathrm{Re}\sqrt{s_W}/M_B = \sqrt{16\pi/N_f}\,(f_\pi/M_B)$ ($0.230$ at $N_f=8, M_B/f_\pi=10.9$; $0.218$ at $M_B/f_\pi=11.51$), showing a moderate $N_f^{-1/2}$ unitarization suppression of the lightest broad $0^{++}$ pole at fixed $M_B/f_\pi$.

All calculations are single-core and fully reproducible via:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
TMPDIR=./.tmp/PC-012442 python3 submission/PC-012442/analyze_dilaton_baryon.py
```

---

## 2. Literature Context (Opened Primary Sources Only)

- **arXiv:2312.13761v3** (R. Zwicky, *Phys. Rev. D* 110, 014048 (2024), v3 Aug 2025): Explicitly lists as open question (i) in its Conclusions whether the chiral dilaton mass is zero or much smaller than the nucleon mass and how it depends on distance to the conformal boundary. Introduces the diagnostic $R_{S,N_f} = \sqrt{N_f/2}\,m_\pi F_\pi / (m_D F_S)$ in App. B.3, obtaining $R_{S,8}|_{\rm LSD} \approx 1.18 \pm 5\%$ from the lightest LSD mass, and writes $R_{S,N_f} = (1+x^2)^{-1/2} \le 1$ (corrected in §3.1 below). Quotes the Roy-equation $\sigma$ pole $\sqrt{s_\sigma} = (441^{+16}_{-8} - i\,272^{+9}_{-12.5})\text{ MeV}$ and $F_\sigma \approx 93(19)\text{ MeV}$ for QCD. (Note: a 2026 erratum, *Phys. Rev. D* 113, 039902, exists on APS; its text was not accessed.)
- **arXiv:2505.08658v2** (LatKMI Collaboration, *Phys. Rev. D* 112, 114503 (2025), v2 Sep 2026): Adds $am_f = 0.009$ ($48^3\times 64$, $\beta=3.8$, HISQ) to LatKMI's $N_f = 8$ study (`arXiv:1610.07011`, *Phys. Rev. D* 96, 014508 (2017)). Reports $aM_\sigma = 0.112(17)(^0_{33})$, $aM_N = 0.3202(22)$, quadratic chiral nucleon mass $aM_N|_{m_f=0} = 0.1749(92)$ ($\chi^2/\text{dof}=1.10/2$), $M_\sigma^2 = d_0 + d_1 M_\pi^2$ with $d_0 = -0.0066(62)(^{81}_{144})$ and $d_1 = 1.01(20)(^{32}_{49})$ ($\chi^2/\text{dof}=0.21$, dof=3), and $M_\sigma = c_0 + c_1 m_f$ with $c_0 = 0.0526(184)(^{26}_{787})$. Also presents the anti-Veneziano/ladder-SD argument predicting $M_\sigma^2/M_H^2|_{m_f=0} \to \text{const.}$ as $n_f \nearrow n_f^{\rm cr}$ via cancellation of $\beta^{(NP)} \propto -\ln^{-3}(\Lambda/m_D)$ against $\langle G^2 \rangle \propto N_f N_c m_D^4 \ln^3(\Lambda/m_D)$. Also tabulates $N_f = 4$ ($\beta=3.8$) $M_\sigma, M_\pi, F_\pi, M_\rho$ (no $M_N$).
- **arXiv:2512.16863v2** (T. Appelquist, J. Ingoldby, M. Piai, *Phys. Rev. D* 114, 014518 (2026), v2 Jul 2026): Fits LSD $N_f = 8$ ($M_\pi, F_\pi, M_d$; 15 pts) with unconstrained $V(\chi) = A\chi^4 + B\chi^\Delta$, finding $A = 0.527 > 0, B = -0.0328 < 0, \Delta = 3.237 < 4$ ($\chi^2/\text{dof}=2.70/9$), favoring confinement (and $\Delta = 6.03 > 4$ for $\mathrm{SU}(2)$ adjoint $N_f = 1$, favoring conformality). Does **not** include $M_B$, compute $m_D/M_B$, or analyze $D \to \pi\pi$ pole shifts.
- **arXiv:2305.03665** (LSD, *Phys. Rev. D* 108, L091505 (2023)), **arXiv:2306.06095** (LSD, *Phys. Rev. D* 109, 054501 (2024)), **arXiv:2106.13534** (LSD, *Phys. Rev. D* 105, 034505 (2022)), **arXiv:1807.08411** (LSD, *Phys. Rev. D* 99, 014509 (2019)), and **arXiv:2401.00267** (J. Ingoldby, *PoS* LATTICE2023): Provide the $N_f = 8$ and $N_f = 4$ lattice datasets ($M_\pi, F_\pi, M_d, F_S, M_\pi/(k\cot\delta), M_N, \sqrt{8t_0}$) and $V_\Delta / V_4$ fits (no $M_B$ joint fits or pole shifts).
- **arXiv:2003.00114** (M. Golterman, E. T. Neil, Y. Shamir, *Phys. Rev. D* 102, 034515 (2020)) and **arXiv:2407.15606** (M. Golterman, Y. Shamir, 2024): Develop dChPT ($V_4$, $c_1 = \mathcal{O}(n_f^* - n_f)$, $M_\tau^2/(4\pi F_\tau)^2 \propto c_1$) and show that the $4 - \Delta \to 0$ power counting coincides with dChPT while $G \to 0$ at fixed $4-\Delta = \mathcal{O}(1)$ lacks a systematic pseudo-NG expansion unless the quartic coupling $b_0$ is tuned small. In arXiv:2003.00114 Table I–II (fit to arXiv:1807.08411), 4-ensemble dChPT gives $\gamma_* = 0.936(19)$, $d_3 = 3.03(32)$, $\hat{f}_\tau/\hat{f}_\pi = 3.427(88)$ (implying $m_d^{\rm tree}/\hat{f}_\pi = \sqrt{d_3} = 1.74$, $m_d^{\rm tree}/M_B \approx 0.160$ for $M_B/\hat{f}_\pi \approx 10.9$).
- **arXiv:2512.12315v2** (R. Stegeman, R. Zwicky, JHEP, v2 Jun 2026) and **arXiv:2611.21537** (T. Fischbacher, R. Zwicky, Nov 2026) and **arXiv:2508.16501** (R. Zwicky, Aug 2025): Quote the $\mathrm{SU}(3)$ chiral-limit nucleon mass $\bar{m}_N = 826\text{ MeV}$ (Table 1 of arXiv:2512.12315) and treat the $\sigma$ as a dilaton in gravitational form factors and Skyrme-dilaton models; none computes $m_D/M_B$ across $N_f$ or joint $N_f=8$ dEFT+$M_B$ fits.

Searches also checked `arXiv:2609.35371` (*The Peskin–Takeuchi $S$ parameter and vector meson decay constants in $N_f = 8$ QCD*, no $M_\sigma$ or $M_N$ chiral-limit analysis) and arXiv/web queries through Dec 2026 for `m_D/M_B`, `M_sigma/M_N`, `R_{S,8}`, `dChPT baryon`, and `N_f = 4, 6, 8, 10` lattice spectroscopy.

---

## 3. Exact Analytical Results in LO dEFT with Baryon Coupling

Consider the LO Euclidean/Minkowski dEFT Lagrangian (in $d = 4$) for $N_f$ degenerate fundamental Dirac fermions coupled minimally to the lightest baryon field $B$ (cf. arXiv:2305.03665, arXiv:2512.16863, arXiv:2312.13761 Eq. (eq:nucleon)):
$$\mathcal{L}_{\rm LO} = \frac{1}{2}(\partial\chi)^2 - V(\chi) + \frac{P}{4}\chi^2\,\mathrm{Tr}\!\left[\partial_\mu\Sigma(\partial^\mu\Sigma)^\dagger\right] + \frac{R}{4}\chi^y\,\mathrm{Tr}\!\left[\Sigma + \Sigma^\dagger\right] + \bar{B}(i\not{\partial} - g_B \chi)B,$$
where $\Sigma = \exp(2i\pi^a T^a/F_\pi)$, $\mathrm{Tr}(T^a T^b) = \frac{1}{2}\delta^{ab}$ ($a = 1,\dots,N_f^2 - 1$), $R = B_f m$, $P = f_\pi^2/f_d^2 > 0$, $y = 3 - \gamma_* \in (0,4)$, and $V(\chi)$ is any smooth potential with a symmetry-breaking minimum $V'(f_d) = 0$, $V''(f_d) = m_d^2 \ge 0$ (or $f_d = 0$ in the conformal phase). Setting $\Sigma = \mathbb{1}_{N_f}$ yields $W(\chi) = V(\chi) - \frac{N_f R}{2}\chi^y$. At the vacuum $\langle\chi\rangle = F_d(m) > 0$:
$$F_\pi = \sqrt{P}\,F_d, \qquad M_\pi^2 = \frac{R F_d^y}{F_\pi^2} \implies M_\pi^2 F_\pi^{2-y} = C m \;\; \left(C \equiv \frac{B_f}{P^{y/2}}\right),$$
$$V'(F_d) = \frac{y N_f}{2}\frac{M_\pi^2 F_\pi^2}{F_d}, \qquad M_D^2 = V''(F_d) - (y-1)\frac{V'(F_d)}{F_d}, \qquad M_B(m) = g_B F_d(m) = \frac{g_B}{\sqrt{P}} F_\pi(m).$$
From $m\sum_q \bar{\psi}_q\psi_q = -m\,\partial\mathcal{L}_{\rm LO}/\partial m = -\frac{N_f R}{2}\chi^y + \mathcal{O}(\pi^2)$, expanding $\chi = F_d + D$ gives the RG-invariant scalar decay constant $\langle 0 | m\sum_q \bar{\psi}_q\psi_q | D\rangle = F_S M_D^2$:
$$|F_S| = \frac{y N_f M_\pi^2 F_\pi^2}{2 M_D^2 F_d} = \frac{y N_f M_\pi^2 F_\pi}{2 M_D^2}\sqrt{P}.$$

### 3.1 Potential-Independent Identities and Corrected $R_{S,N_f}$

**Proposition 1.** *For any smooth potential $V(\chi)$ at any stable vacuum ($M_D^2 > 0$, $F_d > 0$):*
1. *(Differential reconstruction)*
   $$\frac{d}{dF_\pi}\!\left(M_\pi^2 F_\pi^{2-y}\right) = \frac{2}{y N_f P}\,\frac{M_D^2}{F_\pi^{y-1}} > 0.$$
   *Proof:* Differentiate $V'(F_d) = \frac{y N_f}{2}(Cm) F_d^{y-1}$ with respect to $F_d$, substitute $V''(F_d) = M_D^2 + (y-1)V'(F_d)/F_d$, cancel the $(y-1)$ terms, and use $d/dF_d = \sqrt{P}\,d/dF_\pi$. $\square$

2. *(Baryon Feynman–Hellmann / slope identity)*
   $$\eta(m) \equiv \frac{d\ln M_B}{d\ln m} = \frac{d\ln F_\pi}{d\ln m} = \frac{d\ln F_d}{d\ln m} = \frac{y N_f P}{2}\,\frac{M_\pi^2(m)}{M_D^2(m)} = \frac{|F_S(m)|}{F_d(m)}.$$
   *Proof:* Divide $g(F_\pi) \equiv M_\pi^2 F_\pi^{2-y} = Cm$ by $F_\pi g'(F_\pi)$ from (1); $M_B(m) \propto F_\pi(m) \propto F_d(m)$ gives equality of all logarithmic derivatives, and comparison with $|F_S|$ gives $|F_S|/F_d$. (Note: by Feynman–Hellmann, $\eta(m) = \sigma_{\pi B}(m)/M_B(m)$ at LO.) $\square$

3. *(Corrected $R_{S,N_f}$ diagnostic)* Define $R_{S,N_f}(m) \equiv \sqrt{\frac{N_f}{2}}\frac{M_\pi F_\pi}{M_D |F_S|}$ (arXiv:2312.13761v3, App. B.3) and the generalized dilaton-GMOR mass $(M_D)_{\rm GMOR}^2 \equiv (4-y)y\frac{N_f}{2}\frac{M_\pi^2 F_\pi^2}{F_d^2} = (4-y)\eta(m) M_D^2$. Writing $M_D^2 = (M_D)_{\rm GMOR}^2 (1 + x(m)^2)$ with $x^2 \equiv (M_D^2 - (M_D)_{\rm GMOR}^2)/(M_D)_{\rm GMOR}^2 > -1$, we have:
   $$R_{S,N_f}(m) = \frac{1}{\sqrt{y\,\eta(m)}} = \sqrt{\frac{4-y}{y}}\,\sqrt{1 + x(m)^2}.$$
   *Proof:* Substitute $|F_S| = \frac{y N_f M_\pi^2 F_\pi^2}{2 M_D^2 F_d}$ into $R_{S,N_f}$:
   $$R_{S,N_f} = \sqrt{\frac{2}{N_f P}}\,\frac{M_D}{y M_\pi} = \frac{1}{\sqrt{y \cdot \frac{y N_f P}{2}\frac{M_\pi^2}{M_D^2}}} = \frac{1}{\sqrt{y\,\eta}} = \sqrt{\frac{4-y}{y}}\,\frac{1}{\sqrt{(4-y)\eta}} = \sqrt{\frac{4-y}{y}}\sqrt{1+x^2}. \quad \square$$

   **Correction to arXiv:2312.13761v3, App. B.3:** Setting $y = 2$ ($\gamma_* = 1$) gives $R_{S,N_f} = \sqrt{1+x^2} \ge 1$ whenever $M_D^2 \ge (M_D)_{\rm GMOR}^2$, **opposite** to the expression $R_{S,N_f} = (1+x^2)^{-1/2} \le 1$ printed in arXiv:2312.13761v3 (`bestzero9.tex`, line 2644). Because $|F_S| \propto M_D^{-2}$ at fixed $F_d, M_\pi, F_\pi$, the product $M_D |F_S|$ scales as $M_D^{-1}$, so $R_{S,N_f} \propto M_D \to +\infty$ in both the decoupled limit ($m_d \to \infty$) and the chiral limit with $m_d > 0$ ($M_\pi \propto m^{1/2}, |F_S| \propto m \implies R_{S,N_f} \propto m^{-1/2}$). Moreover, for $V(\chi) = A\chi^4 + B\chi^\Delta$, direct subtraction yields
   $$M_D^2 - (M_D)_{\rm GMOR}^2 = -\Delta(\Delta - 4) B F_d^{\Delta - 2}.$$
   Hence on the confining branch ($A>0, B<0, \Delta<4$), $x^2 > 0$ and $R_{S,N_f}(m) > \sqrt{(4-y)/y}$ (growing as $m \to 0$); at the pure scale-invariant $A\chi^4$ point ($m_d = 0$), $x^2 = 0$ and $R_{S,N_f} = \sqrt{(4-y)/y}$ ($= 0.955$ for $y = 2.091$); and on the conformal branch ($A>0, B<0, \Delta>4$), $x^2 < 0$ and $R_{S,N_f}(m) < \sqrt{(4-y)/y}$.

### 3.2 Closed-Form $V_\Delta$ Master Formula and $N_f \nearrow N_f^*$ Scaling

**Proposition 2.** *For $V_\Delta(\chi) = \frac{m_d^2 \chi^4}{4(4-\Delta)f_d^2}\left[1 - \frac{4}{\Delta}(\chi/f_d)^{\Delta-4}\right]$ with $\Delta \in (0,4)$ and $r(m) \equiv F_d(m)/f_d = F_\pi(m)/f_\pi > 1$:*
$$\frac{m_d}{M_B(0)} = \frac{M_D(m)}{M_B(m)}\,\sqrt{1 - (\Delta - y)\eta(m)}, \qquad r(m) = \left[\frac{1 - (\Delta - y)\eta(m)}{1 - (4 - y)\eta(m)}\right]^{\frac{1}{4-\Delta}},$$
*with the smooth $\Delta \to 4^-$ (Golterman–Shamir $V_4$) limit:*
$$\frac{m_d}{M_B(0)} = \frac{M_D(m)}{M_B(m)}\,\sqrt{1 - (4 - y)\eta(m)}, \qquad r(m) = \exp\!\left[\frac{\eta(m)}{1 - (4 - y)\eta(m)}\right].$$
*Proof:* From $\eta = \frac{1 - r^{\Delta-4}}{4-y + (y-\Delta)r^{\Delta-4}}$, solve directly for $r^{\Delta-4} = \frac{1-(4-y)\eta}{1-(\Delta-y)\eta}$. Substituting into $\frac{M_D^2/F_d^2}{m_d^2/f_d^2} = \frac{4-y + (y-\Delta)r^{\Delta-4}}{4-\Delta}$ cancels the $(4-y)(\Delta-y)\eta$ terms identically, giving $\frac{M_D^2/F_d^2}{m_d^2/f_d^2} = \frac{1}{1-(\Delta-y)\eta}$. Using $M_B(m)/F_d(m) = M_B(0)/f_d = g_B$ yields the result. $\square$

*(All identities in Propositions 1–2 are verified numerically in Step 1 of `analyze_dilaton_baryon.py` across $\Delta \in [1.5, 4]$: `max_err_r = 9.10e-14`, `max_err_RS = 1.78e-15`, `max_err_FH = 6.81e-10`, `max_err_master = 3.58e-8` at $\Delta = 4 - 10^{-7}$.)*

**Consequence for $m_D/M_B$ as $N_f \nearrow N_f^*(N_c)$:**
Comparing the mechanisms in the literature on a common footing:

| Mechanism / Reference | Scaling of $m_d^{\rm tree}/M_B(0)$ as $n_f \nearrow n_f^*$ | Strong suppression $m_D/M_B \ll 1$? |
|---|---|---|
| Exact IRFP conformal dilaton (arXiv:2312.13761) | $m_D = 0$ identically (no $\Delta_{\mathcal O}=2$ op. at $m_f=0$) | Yes (exact zero; unproven) |
| Golterman–Shamir dChPT / $V_4$ ($\Delta \to 4^-$, arXiv:2003.00114, 2407.15606) | $m_d^2/M_B^2 \propto c_1 \propto (n_f^*-n_f)^\alpha \implies m_d/M_B \propto (n_f^*-n_f)^{\alpha/2}$ ($\alpha=1$ default) | Yes (power law in $n_f^* - n_f$) |
| $V_\Delta$ with fixed $\Delta \in (y,4)$ (arXiv:2305.03665, 2512.16863) | As $\eta(m) \to (1+\gamma_*)^{-1}$: $\frac{m_d/M_B(0)}{M_D(m)/M_B(m)} \to \sqrt{\frac{4-\Delta}{1+\gamma_*}}$ | Only if $4-\Delta \to 0^+$ (reduces to dChPT) |
| $V_\Delta$ with $\Delta = y$ ($\Delta < y$) | $m_d/M_B(0) = M_D(m)/M_B(m)$ ($>$ for $\Delta < y$) | No |
| Anti-Veneziano / ladder SD (arXiv:2505.08658) | $\beta^{(NP)}\langle G^2\rangle \sim N_f N_c m_{\rm dyn}^4$ ($\ln^3$ cancels) $\implies m_d/M_B \to \text{const.}$ | Moderate ($\ll 1$ numerically, nonzero limit) |

*(Note: Proposition 2 also reveals why $m_d/M_B$ in $N_f=8$ is exquisitely sensitive to $\Delta$: with $\eta(m) \approx 0.44\text{--}0.47$ close to $(4-y)^{-1} \approx 0.52$, the factor $\sqrt{1-(\Delta-y)\eta}$ swings from $1.00$ at $\Delta = y$ to $0.24\text{--}0.40$ at $\Delta = 4$.)*

---

## 4. Benchmark Reproductions and Potential-Independent Diagnostics

### 4.1 Reproduction of Published $N_f = 8$ Fits

Using `arXiv:2306.06095` Table `tab:data_stat+sys` (same as `arXiv:2512.16863` Tab. 3) and `arXiv:2106.13534` Table `tab:data` (largest volume at each $am_q$), our fitter reproduces all three published benchmarks:

| Benchmark | $\chi^2/\text{dof}$ (ours / pub.) | $y$ (ours / pub.) | $\Delta$ (ours / pub.) | $P = f_\pi^2/f_d^2$ | $m_d^2/f_d^2$ or $(A, B)$ |
|---|---|---|---|---|---|
| arXiv:2512.16863 Tab. I (15 pt, eqs. 1–3) | 2.731/9 / 2.70/9 | 2.089 / 2.081 | 3.200 / 3.237 | 0.1049 / 0.1050 | $A=0.521/0.527$, $B=-0.0293/-0.0328$ |
| arXiv:2305.03665 Tab. I (25 pt, $V_\Delta$) | 21.06/19 / 21.3/19 | 2.096 / 2.091 | 3.06 / 3.06 | 0.1028 / 0.1023 | $m_d^2/f_d^2 = 1.97 / 1.94$ |
| arXiv:2401.00267 Tab. I (25 pt, $V_4$) | 26.62/20 / 26.7/20 | 2.092 / 2.087 | 4 (fixed) | 0.1018 / 0.1011 | $m_d^2/f_d^2 = 0.501 / 0.499$ |

*(Residual differences of $\sim 1\text{--}3\%$ stem from table rounding vs. unrounded data releases and finite-difference delta-method covariances.)* For LatKMI $M_\sigma^2 = d_0 + d_1 M_\pi^2$ ($am_f \in [0.009, 0.030]$, stat errors), we obtain $d_0 = -0.0052(61)$ [pub. $-0.0066(62)$], $d_1 = 0.94(19)$ [pub. $1.01(20)$], $\chi^2/\text{dof} = 1.36/3$ [pub. $0.63/3$]. Note that LatKMI's chiral-log expansion parameter $\chi = 2N_f(M_\pi/4\pi F_{\rm KMI})^2$ (with $F_{\rm KMI}|_{m_f=0} = 0.02120$) ranges over $[4.39, 17.83]$ on $m_f \in [0.009, 0.030]$, far outside the small-$\chi$ regime of Eq. (`chirallog`) in arXiv:2505.08658.

### 4.2 Normalization and Potential-Independent Diagnostics

**Decay-constant convention:** LatKMI normalizes $F_\pi^{\rm KMI}$ to the $131\text{ MeV}$ QCD convention (arXiv:2505.08658, App. C), while LSD uses the $92\text{ MeV}$ convention ($M_\pi a_0^{(2)} \approx -M_\pi^2/(16\pi F_\pi^2)$). Converting via $F_\pi = F_\pi^{\rm KMI}/\sqrt{2}$ aligns the ratios seamlessly: $M_N/F_\pi = 10.19\text{--}11.42$ (LSD $N_f=8$), $11.40\text{--}12.25$ (LatKMI $N_f=8$), and $10.76\text{--}11.13$ (LSD $N_f=4$, $\beta_F=6.6$).

**LSD $N_f = 8$ diagnostics (`arXiv:2306.06095` + `arXiv:1807.08411`):**

| $am_q$ | $R_{S,8}$ | $M_d/F_\pi$ | $M_N/F_\pi$ (1807) | $M_d/M_N$ | $M_d/M_\pi$ | $M_\pi/F_\pi$ |
|---|---|---|---|---|---|---|
| 0.00125 | 1.179(96) | 5.415(239) | 10.74 | 0.515 | 1.448 | 3.741 |
| 0.00222 | 1.089(129) | 5.530(311) | 11.42 | 0.494 | 1.421 | 3.890 |
| 0.00500 | 1.022(77) | 6.047(240) | 11.06 | 0.549 | 1.453 | 4.161 |
| 0.00750 | 1.019(67) | 5.680(200) | 10.19 | 0.561 | 1.334 | 4.258 |
| 0.00889 | 1.001(89) | 5.720(247) | 10.95 | 0.518 | 1.336 | 4.282 |

- **Note on $R_{S,8}(0.00125)$ error:** Propagating the full `tab:data_stat+sys` uncertainties in quadrature gives $1.179 \pm 0.096$ ($\pm 8.2\%$), larger than the $\pm 5\%$ quoted in arXiv:2312.13761v3 Eq. (`eq:RS`).
- **Trend of $R_{S,8}(m_q)$:** It increases monotonically as $m_q$ decreases: constant fit $1.048 \pm 0.038$ ($\chi^2/\text{dof}=2.53/4$); linear fit $1.162(89) - 20.0(14.2)\,m_q$ ($\chi^2/\text{dof}=0.55/3$). Against the LO $m_D=0$ constant $\sqrt{(4-y)/y}$, $\chi^2/\text{dof} = 4.10/5$ at $y=2$ and $8.37/5$ at $y=2.091$. With the corrected relation $R_{S,8} = \sqrt{(4-y)/y}\sqrt{1+x^2}$, this trend points in the **confining** direction ($x^2 > 0$, growing toward $m_q \to 0$).
- **LO baryon Feynman–Hellmann slope test** (using largest-volume $M_N$ from arXiv:1807.08411 Table `tab:spec_results_FV`: $1.814(25)$ at $0.005$ [$48^3$], $1.966(12)$ at $0.0075$ [$48^3$], $2.060(12)$ at $0.00889$ [$32^3$]):

| $[am_i, am_{i+1}]$ | $\eta_F = \Delta\ln F_\pi/\Delta\ln m$ | $\eta_B = \Delta\ln M_N/\Delta\ln m$ | $\eta_\rho = \Delta\ln M_\rho/\Delta\ln m$ | $\eta_S = \langle (y R_{S,8}^2)^{-1}\rangle$ ($y=2.09$) |
|---|---|---|---|---|
| $[0.00125, 0.00222]$ | 0.442(41) | 0.549(262) | 0.438(73) | 0.374 |
| $[0.00222, 0.00500]$ | 0.436(29) | 0.417(96) | 0.393(33) | 0.431 |
| $[0.00500, 0.00750]$ | 0.477(58) | 0.420(37) | 0.495(52) | 0.459 |
| $[0.00750, 0.00889]$ | 0.503(138) | 0.540(50) | 0.600(33) | 0.469 |

All four independent probes ($\eta_F, \eta_B, \eta_\rho, \eta_S$) agree within $\sim 1\sigma$ on every interval (except mild $1.7\sigma$ pull in $\eta_\rho$ at the heaviest interval), supporting the LO dEFT baryon scaling $M_B(m) \propto F_\pi(m) \propto F_d(m)$.

**LatKMI $N_f = 8$ diagnostics (`arXiv:1610.07011` + `arXiv:2505.08658`, largest volume at each $am_f$, conservative symmetrized $\sigma_{M_d}^{\rm tot} = \sqrt{\sigma_{\rm stat}^2 + \max(\sigma_{\rm sys}^+,\sigma_{\rm sys}^-)^2}$):** $M_d/F_\pi$ rises from $3.99(1.32)$ at $am_f = 0.009$ ($M_\pi/F_\pi = 4.97$) to $6.42(1.94)$ at $am_f = 0.060$ ($M_\pi/F_\pi = 6.00$), with $M_d/M_N = 0.350 \to 0.524$ and $M_d/M_\pi = 0.803 \to 1.090$. Compared to LSD at overlapping $M_\pi/F_\pi \sim 4.3\text{--}5.0$, LatKMI's $M_d/M_\pi$ is $\sim 30\text{--}40\%$ lower (reflecting LatKMI's earlier-$t$ disconnected-correlator plateau vs. LSD 2023's upward shift relative to LSD 2018; see Fig. `fig:old_new` of arXiv:2306.06095).

---

## 5. Joint dEFT + Baryon Fits ($N_f = 8$ and $N_f = 4$)

### 5.1 LSD $N_f = 8$ ($\beta_F = 4.8$)

| Fit | Data ($N$) | $\chi^2/\text{dof}$ | AIC | $\Delta$ | $y$ | $P$ | $r_1$ | $m_d^{\rm tree}/M_B$ | $\Gamma_D^{\rm tree}/m_d$ |
|---|---|---|---|---|---|---|---|---|---|
| $V_\Delta$ (no $F_S$) | 20 | 3.77/13 | 17.8 | 3.099 | 2.091 | 0.1055 | 3.05 | 0.378 | 1.150 |
| **$V_\Delta$ (+$F_S$+$M_N$)** | **25** | **5.83/18** | **19.8** | **2.826** | **2.088** | **0.1072** | **2.54** | **0.423** | **1.464** |
| $V_\Delta$ (+$F_S$+$a_0^{(2)}$+$M_N$) | 30 | 22.02/23 | 36.0 | 3.013 | 2.098 | 0.1030 | 2.70 | 0.396 | 1.279 |
| $V_\Delta$, largest-vol $M_N$ (`FV`) | 25 | 7.94/18 | 21.9 | 2.911 | 2.088 | — | 2.60 | 0.418 | — |
| $V_\Delta$, NLO $c_B M_\pi^2/F_\pi^2$ | 25 | 5.66/17 | 21.7 | 2.867 | 2.088 | 0.1069 | 2.57 | 0.471 | 1.420 |
| $V_\Delta$, NLO $c_{Bm} m r^{y-1}$ | 25 | 5.63/17 | 21.6 | 2.874 | 2.088 | 0.1069 | 2.58 | 0.422 | 1.412 |
| $V_4$ (no $F_S$) | 20 | 5.96/14 | 18.0 | 4 | 2.079 | 0.1049 | 18.61 | 0.186 | 0.276 |
| **$V_4$ (+$F_S$+$M_N$)** | **25** | **13.63/19** | **25.6** | **4** | **2.080** | **0.1068** | **18.54** | **0.187** | **0.287** |
| $V_4$ (+$F_S$+$a_0^{(2)}$+$M_N$) | 30 | 28.40/24 | 40.4 | 4 | 2.095 | 0.1021 | 13.29 | 0.196 | 0.312 |
| $V_4$, largest-vol $M_N$ (`FV`) | 25 | 15.27/19 | 27.3 | 4 | — | — | 16.76 | 0.193 | — |
| Unconstrained Eqs. (1–3) | 25 | 5.42/18 | 19.4 | 2.796 | 2.088 | 0.1067 | — | 0.426 | — |
| $m_D = 0$ ($A\chi^4$ dEFT) | 25 | 35.25/20 | 45.3 | — | 1.941 | 0.1241 | — | 0 | — |
| Generic LO CFT | 25 | 34.50/19 | 46.5 | — | $\gamma^*=1.050$ | — | — | 0 | — |
| $m_D = 0$ ($A\chi^4$ dEFT) | 30 | 121.80/25 | 131.8 | — | — | — | — | 0 | — |
| Generic LO CFT | 30 | 228.00/23 | 242.0 | — | — | — | — | 0 | — |

*(NLO baryon terms do not improve AIC and leave $m_d^{\rm tree}/M_B$ unchanged within $11\%$ — note $c_B = 0.0074$ in `NLO_mpisq` has a large error on $M_B/f_\pi = 9.76(3.04)$, while `NLO_mq` keeps $M_B/f_\pi = 10.88(40)$ and $m_d^{\rm tree}/M_B = 0.422$. The unconstrained arXiv:2512.16863 Eqs. (1)–(3) fit with $F_S + M_N$ favors the confining branch $A = 0.490 > 0, B = -0.0089 < 0, \Delta = 2.796 < 4$.)*

**Fixed-$\Delta$ profile (LSD 25-pt):** $\chi^2$ varies smoothly from $11.19$ ($\Delta=1.50$, $m_d^{\rm tree}/M_B=0.583$, $r_1=1.90$) through the minimum $5.83$ ($\Delta=2.83$, $0.423$, $2.54$) to $8.38$ ($\Delta=3.50$, $0.312$, $4.22$), $11.82$ ($\Delta=3.85$, $0.233$, $8.97$), and $13.63$ ($\Delta=4.00$, $0.187$, $18.54$, $\Delta\chi^2 = +7.81$).

**Mass-range convergence (LSD 25-pt subset, $n_{\rm ens} = 3, 4, 5$):**
- $n_{\rm ens}=3$ ($am_q \le 0.005$): $V_\Delta$ gives $\chi^2/\text{dof}=2.41/8$, $\Delta=3.57$, $m_d^{\rm tree}/M_B=0.307$, $r_1=4.61$; $V_4$ gives $2.79/9$, $0.208$, $r_1=11.72$.
- $n_{\rm ens}=4$ ($am_q \le 0.0075$): $V_\Delta$ gives $5.03/13$, $\Delta=2.98$, $0.403$, $r_1=2.75$; $V_4$ gives $9.69/14$, $0.198$, $r_1=14.12$.
- $n_{\rm ens}=5$ ($am_q \le 0.00889$): $V_\Delta$ gives $5.83/18$, $\Delta=2.83$, $0.423$, $r_1=2.54$; $V_4$ gives $13.63/19$, $0.187$, $r_1=18.54$.

**3-term potential truncation test** ($V_3(u)/(m_d^2 f_d^2) = c_0 u^4 + c_1 u^\Delta + \kappa u^{2\Delta-4}$ with $V_3'(1)=0, V_3''(1)=m_d^2 f_d^2$, fixed $\Delta = 3.06$, LSD 25-pt):

| $\kappa$ | $-0.20$ | $-0.10$ | $0.00$ | $+0.10$ | $+0.25$ | $+0.50$ | $+1.00$ |
|---|---|---|---|---|---|---|---|
| $\chi^2/\text{dof}$ | 6.31/19 | 5.90/19 | 6.11/19 | 6.30/19 | 6.45/19 | 6.56/19 | 6.63/19 |
| $m_d^{\rm tree}/M_B$ | 0.481 | 0.429 | 0.388 | 0.356 | 0.320 | 0.277 | 0.227 |
| $r_1$ | 2.22 | 2.54 | 2.86 | 3.14 | 3.47 | 3.84 | 4.24 |

Even at fixed $\Delta = 3.06$, varying the unmeasured higher-order spurion coefficient $\kappa$ shifts $m_d^{\rm tree}/M_B$ by over a factor of $2$ with $\Delta\chi^2 < 0.7$. This demonstrates that existing data do **not** determine $m_d^{\rm tree}/M_B$ independently of the potential ansatz.

### 5.2 LatKMI $N_f = 8$ ($\beta = 3.8$) and Mass-Range Convergence

| Subset ($am_f \le \text{max}$, error) | $V_\Delta$ $\chi^2/\text{dof}$ | $\Delta$ | $y$ | $P$ | $m_d^{\rm tree}/M_B$ | $V_4$ $\chi^2/\text{dof}$ | $V_4$ $m_d^{\rm tree}/M_B$ | LO CFT $\chi^2/\text{dof}$ |
|---|---|---|---|---|---|---|---|---|
| $n=4$ ($0.020$, tot) | 5.83/9 | 2.73 | 2.320 | 0.0405 | 0.351 | 7.32/10 | 0.165 | 155.5/11 |
| $n=5$ ($0.030$, tot) | 50.58/13 | 3.68 | 2.360 | 0.0463 | 0.244 | 51.44/14 | 0.177 | 720.6/15 |
| $n=5$ ($0.030$, half) | 51.40/13 | 3.70 | 2.360 | 0.0445 | 0.236 | 52.18/14 | 0.173 | 721.4/15 |
| $n=5$ ($0.030$, stat) | 52.28/13 | 3.71 | 2.360 | 0.0427 | 0.229 | 52.99/14 | 0.170 | 722.3/15 |
| $n=6$ ($0.040$, tot) | 77.41/17 | 4.00 | 2.385 | 0.0501 | 0.194 | 77.41/18 | 0.194 | 1683.6/19 |
| $n=7$ ($0.060$, tot) | 148.89/21 | 4.00 | 2.411 | 0.0499 | 0.204 | 148.89/22 | 0.204 | 3355.0/23 |

*(Note: LatKMI quotes $0.2\text{--}0.4\%$ statistical-only errors on $M_\pi, F_\pi$, driving the large $\chi^2/\text{dof}$ for $am_f \ge 0.030$ and shifting $y = 2.32\text{--}2.41$ above LSD's $2.08\text{--}2.10$ because the effective $\gamma_m$ drops toward $\sim 0.6$ at heavier $m_f$ where $M_\pi/F_\pi = 5\text{--}6$. At $n=4$, $\chi^2/\text{dof} = 0.65$ is good. Notice also $P \approx 0.041\text{--}0.050$ in LatKMI vs. $0.102\text{--}0.107$ in LSD, reflecting LatKMI's lower $M_\sigma/M_\pi$.)* Unconstrained Eqs. (1)–(3) on LatKMI $n=5$ also favors the confining branch ($\Delta = 3.676$, $A = 0.282 > 0$, $B = -0.0919 < 0$, $m_d^{\rm tree}/M_B = 0.242$, $\chi^2/\text{dof} = 50.83/13$).

### 5.3 Parametric Bootstrap Uncertainties and MC Convergence

Parametric bootstrap ($N_{\rm boot} = 600$, uncorrelated Gaussian resampling):

| Fit (fail/$N_{\rm boot}$) | $m_d^{\rm tree}/M_B$ med. [68%] (95%) | $\Delta$ med. [68%] | $r_1$ med. [68%] | $\Gamma_D^{\rm tree}/m_d$ med. [68%] |
|---|---|---|---|---|
| LSD $V_\Delta$ 25-pt (2/600) | 0.424 [0.361, 0.484] (0.294, 0.549) | 2.81 [2.37, 3.23] | 2.51 [2.12, 3.23] | 1.46 [1.05, 1.97] |
| LSD $V_4$ 25-pt (1/600) | 0.188 [0.167, 0.208] (0.144, 0.224) | 4 (fixed) | 18.27 [9.04, 48.48] | 0.28 [0.23, 0.34] |
| KMI $V_\Delta$ $n=5$ (5/600) | 0.238 [0.184, 0.302] (0.159, 0.365) | 3.67 [3.36, 4.00] | 5.42 [3.64, 11.70] | 0.22 [0.13, 0.41] |
| KMI $V_4$ $n=5$ (8/600) | 0.176 [0.160, 0.193] (0.144, 0.212) | 4 (fixed) | 12.40 [11.17, 14.13] | 0.12 [0.08, 0.18] |

MC sample-size convergence for LSD $V_\Delta$ 25-pt $m_d^{\rm tree}/M_B$: $N=100$: $0.416\,[0.358, 0.485]$; $N=200$: $0.419\,[0.359, 0.492]$; $N=400$: $0.423\,[0.360, 0.484]$; $N=598$: $0.424\,[0.361, 0.484]$ (stable to $\le 0.001$ from $N=400$ to $N=598$).

### 5.4 $N_f = 4$ Benchmark (LSD $\beta_F = 6.6$, 3 mass points; LatKMI $\beta = 3.8$)

For LSD $N_f = 4$ (arXiv:1807.08411, $am_f \in \{0.003, 0.007, 0.015\}$, $M_\pi/F_\pi = 2.74\text{--}4.39$), $M_\sigma/M_N = 0.536, 0.579, 0.608$ and $\Delta\ln F_\pi/\Delta\ln m \approx 0.222$, $\Delta\ln M_N/\Delta\ln m \approx 0.243$. Fixed-$\Delta$ fits give $\chi^2/\text{dof} = 47.63/6$ ($\Delta=2.0$, $m_d^{\rm tree}/M_B=0.607$) down to $17.02/6$ ($\Delta=4.0$, $y=2.095$, $P=0.1614$, $r_1=1.26$, $m_d^{\rm tree}/M_B=0.421$, $\Gamma_D^{\rm tree}/m_d=0.523$; free $\Delta$ hits the upper boundary $\Delta=4.0$). LO CFT is excluded overwhelmingly ($\chi^2/\text{dof}=2224/7$, $\gamma^*=1.94$). LatKMI $N_f=4$ (no $M_N$, 9 pts) likewise prefers $\Delta=4.0$ ($m_d^{\rm tree}/f_\pi = 4.45$, $r_1=1.33$, $\chi^2/\text{dof}=14.09/4$) and excludes LO CFT ($\chi^2/\text{dof}=13704/5$). The elevated $\chi^2/\text{dof} \sim 3$ for $N_f = 4$ reflects expected deviations from LO near-conformal dEFT deep in the QCD-like broken phase.

---

## 6. Chiral-Limit ($M_\pi = 0$) Decay Width and Unitarized $0^{++}$ Pole Position

Because the problem defines $m_D = \mathrm{Re}\sqrt{s_D}$ as the real part of the lightest flavor-singlet $0^{++}$ pole in the $m_f = 0$ limit, any $m_d^{\rm tree} > 0$ lies above the $2M_\pi = 0$ threshold and decays into all $N_\pi = N_f^2 - 1$ massless pNGBs. From $\mathcal{L}_{\rm LO} \supset \frac{f_\pi^2}{4}(\chi/f_d)^2\mathrm{Tr}(\partial\Sigma\partial\Sigma^\dagger) \supset \frac{D}{f_d}(\partial_\mu\pi^a)^2 + \frac{1}{3f_\pi^2}\mathrm{Tr}([\Pi,\partial_\mu\Pi]^2)$:
$$\Gamma_D^{\rm tree} = \frac{N_f^2 - 1}{32\pi}\,\frac{m_d^3}{f_d^2}, \qquad \frac{\Gamma_D^{\rm tree}}{m_d} = \frac{(N_f^2 - 1) P}{32\pi}\left(\frac{m_d}{f_\pi}\right)^2.$$
Hence $D$ is narrow ($\Gamma_D^{\rm tree}/m_d \ll 1$) only when $m_d/M_B \ll \sqrt{\frac{32\pi}{(N_f^2-1)P}}\frac{f_\pi}{M_B}$ ($\approx 0.354$ for $N_f=8, P=0.107, M_B/f_\pi=10.9$).

Projecting the LO $M_\pi = 0$ $\pi^a\pi^b \to \pi^c\pi^d$ amplitude onto the normalized flavor-singlet state $|S\rangle = N_\pi^{-1/2}\sum_a |\pi^a\pi^a\rangle$ (using $\sum_{a,b,e} f^{abe}f^{abe} = N_f(N_f^2-1)$) gives the $J=0$ partial wave (with $\mathrm{Im}\,t_0^0 = |t_0^0|^2$ for $s > 0$):
$$t_0^0(s) = \frac{1}{32\pi}\left[\frac{N_f s}{f_\pi^2} + \frac{(N_f^2 - 1)s^2}{f_d^2(m_d^2 - s)} + \frac{2}{f_d^2}\left(\frac{s}{2} - m_d^2 + \frac{m_d^4}{s}\ln\!\left(1 + \frac{s}{m_d^2}\right)\right)\right].$$
We locate **all** second-Riemann-sheet poles $\sqrt{s_D} = m_D^{\rm pole} - i\Gamma_D^{\rm pole}/2$ (in units of $M_B$) via two model unitarizations:
1. **$K$-matrix** ($\mu$-independent): $1 - i\,t_0^0(s) = 0$ for $\mathrm{Im}\,s < 0$, searched on a 2D grid covering $\mathrm{Re}\sqrt{s} \in [0.05, 1.4]\,\text{scale}$ and $-\mathrm{Im}\sqrt{s} \in [0.01, 0.8]\,\text{scale}$ (and checked both with and without $t,u$-channel exchange). Every finite-$m_d$ fit exhibits **two** distinct poles: a dilaton-dominated pole and a broad Weinberg-like $\pi\pi$ rescattering pole.
2. **One-loop massless-pion bubble resummation** of the dilaton self-energy:
   $$D^{-1}(s) = s - m_d^2 - \frac{N_f^2 - 1}{32\pi^2}\,\frac{s^2}{f_d^2}\left[\ln_{\rm II}\!\left(\frac{-s}{\mu^2}\right) - c_{\rm sub}\right] = 0,$$
   where $\ln_{\rm II}(-s/\mu^2) = \ln(|s|/\mu^2) + i(\arg s - \pi)$ with $\arg s \in (-\pi, 0)$ (so $\mathrm{Im}\,D^{-1}(s - i0^+) = +\frac{N_f^2-1}{32\pi}s^2/f_d^2 = +m_d\Gamma_D^{\rm tree}$). We scan $\mu \in \{m_d, f_d, M_B, \Lambda_\chi = 4\pi f_\pi/\sqrt{N_f}\}$ and $c_{\rm sub} \in \{0, 1\}$. A grid scan over $\mathrm{Re}\sqrt{s} \in [0.05, 2.0]\,M_B$, $-\mathrm{Im}\sqrt{s} \in [0.01, 1.2]\,M_B$ confirms only the single sheet-II pole listed below for `Nf8_LSD_VDelta_25` and `Nf8_KMI_VDelta_n4` (since the pure Weinberg contact term is absent from $D^{-1}$).

| Scenario | $m_d^{\rm tree}/M_B$ | $\Gamma_D^{\rm tree}/m_d$ | $K$-matrix pole 1 (lightest) $\sqrt{s}/M_B$ ($\Gamma/m_P$) | $K$-matrix pole 2 $\sqrt{s}/M_B$ ($\Gamma/m_P$) | Bubble $m_D^{\rm pole}/M_B$ range ($\mu, c_{\rm sub}$) |
|---|---|---|---|---|---|
| QCD $N_f=2$ ref ($f_\pi=86, f_d=93, m_d=500, M_B=880$ MeV) | 0.568 | 0.863 | $0.461 - 0.160i$ (0.69) | $2.269 - 0.737i$ (0.65) | 0.440–0.461 (0.27–0.76) |
| $N_f=4$ LSD $V_4$ | 0.421 | 0.523 | $0.403 - 0.135i$ (0.67) | $0.623 - 0.299i$ (0.96) | 0.347–0.376 (0.21–0.45) |
| $N_f=8$ LSD $V_\Delta$ (25-pt) | 0.423 | 1.464 | **$0.263 - 0.159i$** (1.21) | $1.053 - 0.252i$ (0.48) | **0.293–0.311** (0.27–0.57) |
| $N_f=8$ LSD $V_4$ (25-pt) | 0.187 | 0.287 | **$0.183 - 0.026i$** (0.29) | $0.630 - 0.467i$ (1.48) | **0.161–0.177** (0.13–0.25) |
| $N_f=8$ LSD GS2020 (arXiv:2003.00114) | 0.160 | 0.162 | $0.159 - 0.013i$ (0.16) | $0.426 - 0.360i$ (1.69) | 0.146 ($\mu=M_B, c_0$) |
| $N_f=8$ KMI $V_\Delta$ ($n=4$) | 0.351 | 0.414 | **$0.254 - 0.203i$** (1.60) | **$0.399 - 0.044i$** (0.22) | **0.296–0.318** (0.18–0.31) |
| $N_f=8$ KMI $V_4$ ($n=4$) | 0.165 | 0.092 | **$0.166 - 0.008i$** (0.09) | $0.273 - 0.249i$ (1.82) | **0.155–0.164** (0.07–0.09) |
| $N_f=8$ KMI $V_\Delta$ ($n=5$) | 0.244 | 0.238 | **$0.253 - 0.030i$** (0.24) | $0.285 - 0.224i$ (1.57) | **0.216–0.234** (0.13–0.21) |
| $N_f=8$ KMI $V_4$ ($n=5$) | 0.177 | 0.125 | **$0.178 - 0.011i$** (0.12) | $0.280 - 0.247i$ (1.76) | **0.163–0.174** (0.08–0.11) |
| $N_f=8$ pure Weinberg ($m_d \to \infty$) | $\infty$ | $\infty$ | $0.230 - 0.230i$ (2.00) | — | — |

*(Note: $K$-matrix with $s$-channel only matches full $s+t+u$ to $\le 0.001$ in the lightest $m_D^{\rm pole}/M_B$ across the six $N_f=8$ fits listed above. The QCD $N_f=2$ benchmark shifts $0.568 \to 0.461$, comparable to the Roy pole $441/880 = 0.501$. In the 2-pole $K$-matrix spectrum for $N_f=8$, when $m_d^{\rm tree}/M_B \le 0.24$ [LSD $V_4$, GS2020, KMI $V_4$, KMI $V_\Delta$ $n=5$], the **lightest** pole is the narrow dilaton-dominated state and the broad Weinberg-like pole sits above it; when $m_d^{\rm tree}/M_B \ge 0.35$, the two poles invert/hybridize. In particular, in KMI $V_\Delta$ ($n=4$, $M_B/f_\pi=11.51$), the lightest pole $0.254 - 0.203i$ is the broad Weinberg-like $\pi\pi$ rescattering pole [near pure Weinberg $\sqrt{16\pi/8}/11.51 = 0.218$], while the **narrow dilaton-dominated pole sits at $0.399 - 0.044i$** [above $m_d^{\rm tree}/M_B = 0.351$ and outside $0.16\text{--}0.32$]; similarly, LSD $V_\Delta$ 25-pt has its lightest pole at $0.263 - 0.159i$ alongside a heavier hybridized pole at $1.053 - 0.252i$.)*

**Key physical takeaway:** Because PC-012442 defines $m_D$ as the real part of the *lightest* flavor-singlet $0^{++}$ pole, the $K$-matrix and 1-loop bubble lightest poles across the six $N_f = 8$ fits (LSD $V_\Delta, V_4$; KMI $n=4,5$ $V_\Delta, V_4$) all fall in $m_D^{\rm pole}/M_B \approx 0.16\text{--}0.32$ — **though** the dynamical identity of that lightest pole switches from dilaton-dominated (for $m_d^{\rm tree}/M_B \lesssim 0.24$) to Weinberg-like/hybridized (for $m_d^{\rm tree}/M_B \gtrsim 0.35$, with the narrow dilaton-dominated $K$-matrix pole remaining at $0.399$ in KMI $n=4$ $V_\Delta$ and a heavy hybridized pole at $1.053$ in LSD $V_\Delta$). Also, for LSD $N_f = 8$, the scalar crosses the $2M_\pi$ decay threshold at $am_{\rm thr} = 1.83\times 10^{-4}$ ($0.15\times 0.00125$, $M_\pi/F_\pi = 2.55$) under $V_\Delta$ and $am_{\rm thr} = 1.28\times 10^{-6}$ ($M_\pi/F_\pi = 1.37$) under $V_4$ — well below current simulations.

**Fixed-$N_c=3$ large-$N_f$ pole trend** (illustrative slice holding $N_f P = 0.82$ and $M_B/f_\pi = 10.9$ fixed, as empirically observed across $N_f = 2, 4, 8$):

- At $m_d^{\rm tree}/M_B = 0.05$ or $0.15$, the pole remains narrow and tracks $m_d^{\rm tree}/M_B$ ($0.147\text{--}0.150$ across $N_f = 2\text{--}12$, $\Gamma_D/m_P \le 0.26$).
- At $m_d^{\rm tree}/M_B = 0.40$, the $N_f^2 - 1$ pion channels progressively broaden and suppress the $K$-matrix pole from $0.400$ ($N_f=2$, $\Gamma/m_P=0.24$) $\to 0.363$ ($N_f=4$) $\to 0.312$ ($N_f=6$) $\to 0.270$ ($N_f=8$) $\to 0.238$ ($N_f=10$) $\to 0.214$ ($N_f=12$, $\Gamma/m_P=1.38$), approaching the Weinberg bound $\sqrt{16\pi/N_f}(f_\pi/M_B)$.

---

## 7. Scope, Limitations, and Weakest Step

- **Single lattice spacing & finite-mass regime:** Both $N_f = 8$ datasets are at a single bare coupling (LSD $\beta_F = 4.8$, LatKMI $\beta = 3.8$) without continuum extrapolation; staggered taste breaking and action differences produce a $\sim 30\text{--}40\%$ discrepancy in $M_\sigma/M_\pi$ between LSD 2023 and LatKMI 2025. Data lie at $r_1 = F_{\pi,1}/f_\pi \approx 2.5\text{--}18.5$ (far from the chiral limit and the small-$\chi$ log regime).
- **Neglected correlations & NLO EFT terms:** Published cross-observable covariance matrices are unavailable, so fits are diagonal in observable errors. LO dEFT omits chiral logarithms (which shift $m_d$ upward relative to heavy-mass extrapolations, cf. arXiv:2505.08658) and higher-order spurion terms (shown in §5.1 to allow a factor-$>2$ swing in $m_d^{\rm tree}/M_B$ at fixed $\Delta$).
- **Weakest step:** The chiral-limit pole shift in §6 uses two model unitarizations ($K$-matrix and 1-loop bubble resummation) of **LO** dEFT at $\Gamma_D^{\rm tree}/m_d \sim 1.5$ (for LSD $V_\Delta$), which is outside the controlled perturbative expansion (and omits NLO contact terms, $\sigma\sigma$ loops, crossed-channel unitarity, and baryon loops). Thus the pole-shifted range $m_D^{\rm pole}/M_B \approx 0.16\text{--}0.32$ should be read as a semi-quantitative LO-unitarized estimate, not a rigorous bound.
- **Unresolved:** Distinguishing $m_D = 0$ vs. $m_D > 0$ rigorously in continuum $\mathrm{SU}(N_c)$ below $N_f^*(N_c)$ — and measuring $m_D/M_B$ across $N_f = 4, 6, 8, 9, \dots$ in the continuum limit — requires multi-spacing simulations at much lighter $m_f$ (below the $2M_\pi$ threshold) together with full $I=0$ $\pi\pi$ scattering pole extraction.

## 8. Files

- `submission/PC-012442/analyze_dilaton_baryon.py` — self-contained analysis script.
- `submission/PC-012442/results_data.json` — full numerical output (identity checks, reproductions, diagnostics, fits, profiles, convergence tables, bootstraps, widths, and poles).
- `submission/PC-012442/run_output.txt` — captured console log of the exact reproduction command.
