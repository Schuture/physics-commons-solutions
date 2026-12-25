# Validity of the Schäfer–Teryaev and Related Transverse-Moment Sum Rules for TMD Fragmentation Functions in QCD (PC-015889)

## 1. Executive Summary & Verdict

**Question.** In confining QCD, do the Schäfer–Teryaev (ST) sum rule for the Collins fragmentation function $H_1^\perp$ and analogous transverse-moment sum rules for other TMD fragmentation functions ($D_{1T}^\perp, G_{1T}, H_{1L}^\perp, H_{1T}^\perp$) hold when summed over physical hadrons $H$ only, and in what regularized/renormalized, scheme-specified form (if any) can they hold? What are the exact orphan-state, UV-regulator, and evolution corrections?

**Answer (summary of what is proved and computed here):**

1. **Hadron-only ST sum rule fails generically — with no $z$-suppression from orphan states.** In the gauge-invariant operator definition extended to the confined Hilbert space $\mathcal{E}\otimes\mathcal{B}$ (Collins & Rogers, [`arXiv:2309.03346`](https://arxiv.org/abs/2309.03346)), the exact bare operator identity equates the hadron-summed ST moment to $-\langle \hat P_B^y \rangle_{q^\uparrow}$ (up to the transverse boundary term $\mathcal{B}_T$ at $|\vec\xi_T|\to\infty$). Unlike the longitudinal momentum sum rule ($\mu = -$), which carries an explicit factor of $z = P_b^-/k^-$ that suppresses $z\to 0$ orphans, the transverse component ($\mu = j \in \{1,2\}$) carries **no factor of $z$**. Even a literal $\delta(z)$ orphan distribution yields a finite $\mathcal{O}(\Lambda_{\rm QCD})$ deficit in the hadron-only ST sum rule whenever $\langle \hat P_B^y \rangle_{q^\uparrow} \neq 0$ (Part C, §5.1).

2. **Exact UV-regulator & renormalization classification in the Meissner–Metz–Pitonyak (MMP) 1-loop field-theoretic model ([`arXiv:1002.4393`](https://arxiv.org/abs/1002.4393)).** After independently verifying MMP's 1-loop Cutkosky cuts, Dirac traces, $\mathrm{Im}\,\tilde\Gamma_\pi(k^2) = \mathrm{Im}\,\tilde\Gamma_q(k^2)$, and $D_{1T}^{\perp\,q/q} = -H_1^{\perp\,q/q}$ to $< 10^{-11}$ (and correcting a minor typo in MMP's substitution text: $\vec k_T' = -\frac{z}{1-z}\vec k_T$, not $\frac{1-z}{z}\vec k_T$), we evaluate both the $q/q$ (remnant/orphan analog) and $\pi/q$ (hadron) channels across five regulators (Part A, §3):
   - **Hadron-only channel ($\pi/q$ alone)** diverges doubly logarithmically as $-\frac{g^4 m}{3\cdot 2^{10}\pi^3}[L^2 + \frac{7}{3}L + c_0(r)]$ ($L = \ln(\Lambda^2/m^2)$, $r = m_\pi/m$), with universal subleading coefficient $c_1 = 7/3$ and exact $c_0(r)$ tabulated below (verified numerically to $7\times 10^{-10}$ relative at $\Lambda/m = 10^4$). In $\overline{\text{MS}}$ ($d = 4-2\epsilon$), dropping $q/q$ leaves a $\mu$-dependent $\ln^2(\mu^2/m^2)$ and $\ln(\mu^2/m^2)$ remainder whose exact double-log coefficient differs by a factor of $2$ between phase-space-only dim-reg ($L_\mu^2$) and full $d$-dimensional asymptotic dim-reg ($2L_\mu^2$).
   - **Total ($q/q + \pi/q$) sum rule** vanishes identically for every symmetric hadronic/virtuality regulator: $|\vec P_{h\perp}| < \Lambda$, $k^2 < \Lambda^2$, Lepage–Brodsky cutoff on $k^2$ or $P_{h\perp}^2$, $d=4-2\epsilon$ $\overline{\text{MS}}$ retaining $z^{2-2\epsilon}$, and hadron-coordinate impact-parameter regularization at fixed $b_T^{\rm had} > 0$ (where the single-channel asymptotics match $|\vec P_{h\perp}| < b_0/b_T^{\rm had}$ with $b_0 = 2e^{-\gamma_E}$ and **zero** $\pi^2/6$ shift).
   - **Mismatched / partonic regulators break the total ($q/q + \pi/q$) sum rule even in MMP's 2-body model:**
     * Hard partonic cutoff $|\vec k_T| < \Lambda$ fails pointwise in $z$; after integrating over $z\in(0,1)$, the $L^2, L, \mathcal{O}(1)$ pieces cancel by $z\leftrightarrow 1-z$ antisymmetry, leaving an exact power-suppressed double-log mismatch $\frac{3 g^4 m(1-r^2)}{1024\pi^3}\frac{L^2}{\Lambda^2/m^2}[1+\mathcal{O}(1/L)]$ for $r\neq 1$ (and identically $0$ at $r=1$). By contrast, for the longitudinal $D_1$ momentum sum rule, switching from $|\vec P_{h\perp}|<\Lambda$ to $|\vec k_T|<\Lambda$ yields a **non-vanishing $\mathcal{O}(1)$ shift** $-\frac{g^2}{32\pi^2}$, identical to omitting $z^{-2\epsilon}$ in $d=4-2\epsilon$ dim-reg.
     * Standard **CSS parton-coordinate** $b_T^{\rm CSS}$ (conjugate to $\vec P_{h\perp}/z = -\vec k_T$) breaks the total 2-body ST sum rule at every fixed $b_T^{\rm CSS}>0$ whenever $m_\pi \neq m$ (e.g. $+7.9393\times 10^{-6}$ at $b_T^{\rm CSS} m = 0.5$, $r=0.35$, which is $+11.0\%$ relative to $2m\,\mathrm{ST}_{q/q}(b_T^{\rm had}) = 7.2025\times 10^{-5}$ or $+32.2\%$ relative to $2m\,\mathrm{ST}_{q/q}(b_T^{\rm CSS}) = 2.4680\times 10^{-5}$, converging as $\sim b^2 \ln^2(b_0^2/(b^2 m^2))$ as $b\to 0$).
     * Mismatched hadronic cutoffs $\Lambda_q = \kappa\Lambda_\pi$ ($\kappa\neq 1$) break the total sum rule with a **leading logarithmic divergence** $\frac{g^4 m}{3\cdot 2^{10}\pi^3}[4L\ln\kappa + 4\ln^2\kappa + \frac{14}{3}\ln\kappa]$ (verified to $< 2\times 10^{-6}$ relative).
     * Single-channel $G_{1T}^{(1)\,q/q} = H_{1L}^{\perp(1)\,q/q}$ shifts by exactly $-\frac{11}{3}\cdot\frac{g^2}{96\pi^2} = -\frac{11 g^2}{288\pi^2}$ between $|\vec P_{h\perp}|<\Lambda$ (which equals $\overline{\text{MS}}$ at $\mu=\Lambda$) and $|\vec k_T|<\Lambda$.

3. **Necessary and sufficient condition for vanishing orphan ST deficit in a confining recursive quark-jet model (Part B, §4).** In a strictly positive-definite 2-flavor ($u,d\to\pi^+,\pi^0,\pi^-$) cascade obeying exact event-by-event longitudinal and transverse momentum conservation ($\sum_{n=1}^N z_n + z_B = 1$, $\sum_{n=1}^N \vec P_{n\perp} + \vec P_{B\perp} = \vec 0$) with affine recoil $\vec k_{n\perp} = \alpha(\eta_n)\vec k_{n-1,\perp} - (1-\beta_n)\vec p_{n\perp}$ and direct Wilson-line transverse recoil $\vec w_{n\perp} = -\beta_n \vec p_{n\perp}$, we prove analytically and verify by Monte Carlo ($4\times 10^5$–$2\times 10^6$ events, all z-scores within $[-2.03, +1.20]$):
   $$\mathrm{ST}_H(N) = -\mathrm{ST}_B(N) = A \sum_{n=1}^N \left[\tilde K^{N-n}(1-\beta_n) + \beta_n\right] C^{n-1}$$
   (with $\tilde K = \langle\alpha(\eta)\rangle$, $C$ the isoscalar transverse-spin transfer, and positivity bound $C^2 + \epsilon_C^2 \le 1$, implying $|C|=1\implies A=0$).
   - **Clarification of Bentz et al. ([`arXiv:1603.08333`](https://arxiv.org/abs/1603.08333)):** In the pure collinear-boost cascade ($\alpha = \eta, \beta_n = 0$, $\tilde K = K < 1$, $|C| < 1$), $\mathrm{ST}_B(N) \to 0$ as $N\to\infty$ — *not* automatically from confinement, but specifically because both recoil boosting ($K<1$) and spin depolarization ($|C|<1$) are assumed. In our dynamic rapidity-cutoff simulation ($d_0(\eta)=1$, $C=0.7$, $Y_{\max}=2\text{--}9$), we find an exact Poisson renewal law: $\langle z_B(Y)\rangle \propto e^{-Y}$ while $\mathrm{ST}_H(Y) \propto e^{-(1-C)Y} = e^{-0.300\,Y}$ ($\mathrm{ST}_H(Y) e^{0.3Y} \approx 0.64$ flat across $Y=4\text{--}9$ while $\langle z_B\rangle$ drops by $148\times$), much slower than $z_B$.
   - **Persistent $\mathcal{O}(1)$ orphan violation even as $z_B\to 0$:** For stationary $(\tilde K,\beta,C)$ with $|C|<1$ and $A\neq 0$, $\lim_{N\to\infty}\mathrm{ST}_B(N) = 0$ **if and only if** $\beta = 0$ and $0 \le \tilde K < 1$ (more generally $|\tilde K| < 1$). Either fixed-axis global recoil ($\alpha = 1, \beta = 0 \implies \mathrm{ST}_B(\infty) = -\frac{A}{1-C}$), constant Wilson-line recoil ($\beta_n = \beta_0 > 0 \implies \mathrm{ST}_B(\infty) = -\frac{\beta_0 A}{1-C}$, with diffusive $\langle P_{B\perp}^2\rangle \propto N$), or even a **single early-step** Wilson-line kick ($\beta_1 = \beta_0, \beta_{n\ge 2}=0 \implies \mathrm{ST}_B(\infty) = -\beta_0 A$, with *finite* $\langle P_{B\perp}^2\rangle$) produces a permanent $\mathcal{O}(1)$ violation of the hadron-only ST sum rule while $\langle z_B\rangle \to 0$ exponentially (verified down to $\langle z_B\rangle = 8.8\times 10^{-5}$ at $Y=9$).

4. **Structural obstruction under standard CSS TMD evolution and twist-3 evolution (Part C, §5).**
   - **CSS Fourier-variable / evolution incompatibility:** In QCD, no single fixed impact parameter simultaneously gives (i) the $z$-symmetric Fourier weight $\vec b_T^{\rm had} = \vec\xi_T$ and (ii) a $z$-independent CSS evolution kernel $R(b_T^{\rm CSS}; \mu,\zeta\leftarrow\mu_0,\zeta_0)$. At fixed $b_T^{\rm CSS}$, CSS evolution preserves whatever sum holds at $(\mu_0,\zeta_0)$ (modulo the $z$-dependent nonperturbative ansatz $(g_h - g_c) b^2/z^2$ in KPSY [`arXiv:1505.05589`](https://arxiv.org/abs/1505.05589), where KPSY's fitted $g_h = 0.042\text{ GeV}^2$ shifts our balanced asymmetric test model by $+8.297\times 10^{-3}$, or $+27.95\%$ of its $L^1$ norm), but fixed $b_T^{\rm CSS}$ already violates the 2-body operator identity. Conversely, at fixed $b_T^{\rm had} = b_T^{\rm CSS}/z$, the 1-loop Collins–Soper kernel $\tilde K(z b_T^{\rm had}, Q_0)$ introduces an explicit factor $z^{-\eta_{\rm CS}(Q)}$ with $\eta_{\rm CS}(Q) = \frac{2\alpha_s(Q_0)C_F}{\pi}\ln(Q/Q_0)$, breaking both our balanced asymmetric twist-3 model ($-14.5\%$ at $Q=3$ GeV, $-43.9\%$ at $5$ GeV, $-121\%$ at $10$ GeV, $-4272\%$ at $91.2$ GeV, and **diverging at $z\to 0$** once $\eta_{\rm CS} \ge 1.3$ at $Q\gtrsim 136.6$ GeV!) and MMP's exact 2-body fixed-$b_T^{\rm had}$ sum rule ($-7.60\%$ at $\eta_{\rm CS}=0.3$, $-31.7\%$ at $\eta_{\rm CS}=0.9$).
   - **Twist-3 matching and Kang (2011) evolution ([`arXiv:1012.3419`](https://arxiv.org/abs/1012.3419)):** The 1-loop KPSY matching coefficient $\delta\hat C_{q\gets q}(z,\mu_b)$ (Collins-11 scheme `eq:ch1perp`, Eq. (65); CSS scheme Eq. (70) adds $-2C_F\delta(1-z)$ and $e^+e^-$ adds $\frac{C_F}{4}(\pi^2-8)\delta(1-z)$, both constant rescalings) multiplies the $N=1$ Mellin moment $\sum_h\int_0^1 dz\,\hat H_{h/q}^{(3)}(z,\mu_b)$ by the constant $1 + \frac{\alpha_s(\mu_b)}{\pi}C_F(2 - \frac{\pi^2}{3})$ (verified numerically to $10$ digits), preserving $0\to 0$ while rescaling any nonzero deficit. The homogeneous kernel $A(\hat z) = P_{q\to q}^{h_1}(\hat z)$ yields $\mathrm{ST}(\mu) = \mathrm{ST}(\mu_0)[\alpha_s(\mu)/\alpha_s(\mu_0)]^{C_F/\beta_0}$ (agreeing with Ratcliffe & Teryaev [`arXiv:1406.1604`](https://arxiv.org/abs/1406.1604) on homogeneous stability). However, the full evolution equation (`evlH`, Eq. (31)) includes the inhomogeneous $F$-type quark–gluon–quark term $B(z_h,z,z_1)\hat H_F(z,z_1,\mu^2)$, whose symmetrized $C_F$ integral over $z_h\in[0,\min(z,z_1)]$ is $-\frac{4C_F\min(z,z_1)^3}{3 z^2 z_1^2}\neq 0$. Note that in Kang (`1012.3419`, Eqs. `hd`–`td`), $\hat H_F$ carries an explicit $i$ ($\propto i g F^{+\alpha}$), so under anti-unitary $\mathcal{PT}$ ($i\to -i, \sigma^{\alpha+}\to -\sigma^{\alpha+}, gF^{+\alpha}\to -gF^{+\alpha}$) one gets $\hat H_{F,\rm vac}^{(+)}(z,z_1) = -\hat H_{F,\rm vac}^{(-)}(z,z_1)$ (whereas $\hat E_F$ without $i$ gives $+$); moreover, off-diagonal ($z_1\neq z_2$) universality has not been proved, and for the hadron-only sum $\sum_{h\in H}$ there is no symmetry forcing $\sum_{h\in H}\hat H_{F,h/q} = 0$.

---

## 2. Prior Literature Opened and Exact Novelty

All papers cited below were opened and read directly from source LaTeX in this session (arXiv sources under `.tmp/triage-frag/` and `.tmp/PC-015889/`):

- **Schäfer & Teryaev (1999/2000)**, PRD 61, 077903 [`hep-ph/9908412`]: heuristic transverse-momentum conservation proposal for $H_1^\perp$ and other T-odd FFs.
- **Meissner, Metz & Pitonyak (MMP, 2010)**, PLB 690, 296 [`arXiv:1002.4393`]: formal proof of the ST sum rule assuming completeness $\sum_h \hat P_h^\mu = \hat P^\mu$ and vanishing boundary terms at $\xi_T^j = \pm\infty$; refutation of ST-like rules for $D_{1T}^\perp, G_{1T}, H_{1L}^\perp$; 1-loop pseudoscalar model check. *(Does not include orphan states, regulator mismatch, $b_T$-space, $\overline{\text{MS}}$ finite parts, or TMD evolution.)*
- **Matevosyan, Thomas & Bentz (2012)**, PRD 86, 034025 [`arXiv:1205.5813`]: NJL-jet MC ($N_{\rm Links}=6$, modified Lepage–Brodsky cutoff), reports hadron-only $ST_u = 0.07$, $ST_s = 0.21 \neq 0$, attributing it to remnant quark $\langle p_\perp\rangle$ with no QCD evolution.
- **Bentz, Kotzinian, Matevosyan, Ninomiya, Thomas & Yazaki (2016)**, PRD 94, 034004 [`arXiv:1603.08333`]: proves in a Markovian collinear-boost quark-jet model (Appendix E) that $\langle p_\perp^i\rangle_{\rm rem} = -(\epsilon^{ij} s_j) A \frac{K^N - C^N}{K-C} \to 0$ as $N\to\infty$ when $|K|<1, |C|<1$, recovering the isoscalar ST sum rule. *(Does not include Wilson-line recoil $\beta_n > 0$, fixed-axis recoil $\tilde K=1$, dynamic rapidity stopping, or UV divergences/QCD evolution.)*
- **Yuan & Zhou (2009)**, [`arXiv:0903.4680`] & **Kang (2011)**, PRD 83, 036006 [`arXiv:1012.3419`]: identify the twist-3 Collins correlator $\hat H(z)$ and $\hat H_F(z,z_1)$ and derive the $\mathcal{O}(\alpha_s)$ scale evolution of $\hat H(z,\mu^2)$ including the inhomogeneous $F$-type kernel $B(z_h,z,z_1)$. *(Do not analyze the ST sum rule or orphan states.)*
- **Echevarría, Idilbi & Scimemi (2014)**, [`arXiv:1402.0869`] & **Kang, Prokudin, Sun & Yuan (KPSY, 2015)**, [`arXiv:1505.05589`]: standard CSS TMD evolution of the Collins function in $b_T$-space (with $\vec b_T$ conjugate to $\vec P_{h\perp}/z$), matching to $\hat H^{(3)}_{h/q}(z,\mu_b)$ via $\delta\hat C_{q'\gets q}$, and imposing $S_{\rm NP}^{\rm SIDIS}$ containing $g_h b^2/z_h^2$. *(Do not test ST sum-rule preservation.)*
- **Ratcliffe & Teryaev (2014)**, [`arXiv:1406.1604`]: show stability of ST under an unproved branching-process TMD evolution equation if it vanishes initially; explicitly leave standard CSS TMD evolution open.
- **Metz & Vossen (2016)** [`arXiv:1607.02521`], **TMD Handbook (2023)** [`arXiv:2304.03302`], and **Prokudin (Dec 2026)** [`arXiv:2612.07954`]: continue to quote the ST sum rule as valid without orphan corrections; `2304.03302` notes rigorous renormalized proofs remain open.
- **Collins & Rogers (2023/2024)**, PRD 109, 016006 [`arXiv:2309.03346`]: introduce the extended space $\mathcal{E}\otimes\mathcal{B}$ and orphan deficit ffs; state that ST sum rules are compounded by UV divergences and require re-examination, without performing any calculation.

*(Note: `1002.4393` is the verified arXiv ID for MMP 2010. INSPIRE API searches through Dec 2026 confirmed no published paper solves PC-015889.)*

---

## 3. Part A: Exact UV-Regulator, $\overline{\text{MS}}$, and $b_T$-Space Analysis in MMP (`1002.4393`)

### 3.1 Setup and Independent Cutkosky Verification

In $\mathcal{L}_I = -i g\,\bar\psi\gamma_5\psi\pi$ (quark mass $m$, pion mass $m_\pi$, ratio $r \equiv m_\pi/m$), MMP's 1-loop Collins functions are (in units of $g = m = 1$):
$$H_1^{\perp\,q/q}(z,z^2\vec k_T^2) = \frac{1}{16\pi^3}\frac{1}{1-z} F(k_q^2; r), \qquad H_1^{\perp\,\pi/q}(z,z^2\vec k_T^2) = -\frac{1}{8\pi^3}\frac{r}{1-z} F(k_\pi^2; r),$$
where $k_q^2 = \frac{z}{1-z}\vec k_T^2 + \frac{1}{z} + \frac{r^2}{1-z}$, $k_\pi^2 = \frac{z}{1-z}\vec k_T^2 + \frac{1}{1-z} + \frac{r^2}{z}$, and
$$F(k^2; r) \equiv \frac{\mathrm{Im}\,\tilde\Sigma(k^2)}{(k^2-1)^2} + \frac{\mathrm{Im}\,\tilde\Gamma(k^2)}{k^2-1},$$
with $\mathrm{Im}\,\tilde\Sigma(k^2) = \frac{1}{16\pi^2}(1 - \frac{1-r^2}{k^2})I_1$ and $\mathrm{Im}\,\tilde\Gamma(k^2) = -\frac{1}{8\pi^2}\frac{k^2-1+r^2}{\lambda}[I_1 + (k^2-1-2r^2)I_2]$.

Standalone 4D Dirac + Cutkosky numerical integration (`partA_cutkosky_check.py`) independently verifies at four kinematics $(r, z, k_T) \in \{(0.35, 0.4, 0.9), (0.35, 0.4, 5.0), (1.0, 0.3, 10.0), (1.7, 0.73, 2.5)\}$:
- $\mathrm{Im}\,\tilde\Sigma$ matches MMP to $< 10^{-12}$,
- $\mathrm{Im}\,\tilde\Gamma_\pi(k^2) = \mathrm{Im}\,\tilde\Gamma_q(k^2)$ and the vertex/self-energy trace ratio matches MMP to $< 10^{-11}$,
- $D_{1T}^{\perp\,q/q} = -H_1^{\perp\,q/q}$ holds separately for both self-energy and vertex diagrams to $< 10^{-11}$,
- Exact integrand cancellation $2m\,\mathrm{ST}_{q/q} + m_\pi\,\mathrm{ST}_{\pi/q} = 0$ holds to $< 10^{-11}$ under $z' = 1-z$ and **$\vec k_T' = -\frac{z}{1-z}\vec k_T$** (correcting the minor typo $\vec k_T' = \frac{1-z}{z}\vec k_T$ printed in MMP `1002.4393` below Eq. (42)).

Symbolic Dirac traces (`partA_verify_mmp.py`) also confirm MMP's $G_{1T}^{q/q} = H_{1L}^{\perp\,q/q} = \frac{g^2}{16\pi^3}\frac{(1-z)^2 m^2}{z^3(\vec k_T^2 + \frac{(1-z)^2}{z^2}m^2 + \frac{m_\pi^2}{z})^2}$, and extract the remaining polarized tree-level functions $G_{1L}, H_{1T}, H_{1T}^\perp$ (all of which vanish in MMP's derivation as $0=0$ due to $\sum_{S_h}$).

Changing variables from $k_T^2$ to $k^2$ gives the ST integrals (in units $g^4 m = 1$, letting $\mathrm{ST}_0 \equiv \frac{1}{3\cdot 2^{10}\pi^3} \approx 1.0498546365\times 10^{-5}$):
$$2m\,\mathrm{ST}_{q/q} = +\frac{1}{16\pi^2}\int_0^1 dz\, z(1-z) \int_{k_{\min,q}^2(z)}^{k_{\max,q}^2(z)} dk^2\,(k^2 - k_{\min,q}^2(z))\,F(k^2; r)\,\mathcal{R}_q,$$
$$m_\pi\,\mathrm{ST}_{\pi/q} = -\frac{1}{16\pi^2}\int_0^1 dz\, z(1-z) \int_{k_{\min,\pi}^2(z)}^{k_{\max,\pi}^2(z)} dk^2\,(k^2 - k_{\min,\pi}^2(z))\,F(k^2; r)\,\mathcal{R}_\pi,$$
where $k_{\min,q}^2(z) = \frac{1}{z} + \frac{r^2}{1-z} = k_{\min,\pi}^2(1-z)$, and as $k^2\to\infty$,
$$F(k^2; r) = \frac{\ln k^2 - \frac{1}{2}}{16\pi k^4} + \mathcal{O}\!\left(\frac{\ln k^2}{k^6}\right)$$
(verified numerically at $k^2 = 10^{10}$: relative residual $2.22\times 10^{-10}$ for $r=0.35$, $3.82\times 10^{-10}$ for $r=1.0$, $7.51\times 10^{-10}$ for $r=1.7$).

### 3.2 Regulator (i): Hard Hadronic Cutoff $|\vec P_{h\perp}| < \Lambda$

Here $k_{\max,q}^2(z) = k_{\min,q}^2(z) + \frac{\Lambda^2}{z(1-z)} = k_{\max,\pi}^2(1-z)$, so the total sum vanishes identically for every $\Lambda$ and $r$. Integrating the asymptotic tail with $6\int_0^1 dz\,z(1-z)\ln[z(1-z)] = -\frac{5}{3}$ gives the **single-channel** (orphan-dropped) asymptotic law, with $L \equiv \ln(\Lambda^2/m^2)$:
$$2m\,\mathrm{ST}_{q/q}(|P_{h\perp}|<\Lambda) = -m_\pi\,\mathrm{ST}_{\pi/q}(|P_{h\perp}|<\Lambda) = \frac{g^4 m}{3\cdot 2^{10}\pi^3}\left[L^2 + \frac{7}{3}L + c_0(r)\right] + \mathcal{O}\!\left(\frac{m^2}{\Lambda^2}L^2\right).$$
Exact constants computed at 30-digit precision (`partA_results.json`):
- $r = 0.35$: $c_0 = -0.2512434803$
- $r = 0.4667$ ($m_\pi/m_q \approx 0.14/0.30$): $c_0 = -0.6629854125$
- $r = 1.00$: $c_0 = -2.8264239262$
- $r = 1.70$: $c_0 = -5.2624163230$

**Convergence table ($r = 0.35$, units $g^4 m = 1$):**

| $\Lambda/m$ | $2m\,\mathrm{ST}_{q/q}$ (num) | $m_\pi\,\mathrm{ST}_{\pi/q}$ (num) | Total sum | Asymptotic formula | Residual (num $-$ asymp) |
|---:|---:|---:|---:|---:|---:|
| $10$ | $+3.3369371724\times 10^{-4}$ | $-3.3369371724\times 10^{-4}$ | $-1.1\times 10^{-19}$ | $+3.3282225089\times 10^{-4}$ | $+8.71\times 10^{-7}$ |
| $30$ | $+6.4992429814\times 10^{-4}$ | $-6.4992429814\times 10^{-4}$ | $0$ | $+6.4979267689\times 10^{-4}$ | $+1.32\times 10^{-7}$ |
| $100$ | $+1.1135952332\times 10^{-3}$ | $-1.1135952332\times 10^{-3}$ | $-2.2\times 10^{-19}$ | $+1.1135799782\times 10^{-3}$ | $+1.53\times 10^{-8}$ |
| $300$ | $+1.6430134824\times 10^{-3}$ | $-1.6430134824\times 10^{-3}$ | $0$ | $+1.6430114421\times 10^{-3}$ | $+2.04\times 10^{-9}$ |
| $1000$ | $+2.3396357082\times 10^{-3}$ | $-2.3396357082\times 10^{-3}$ | $0$ | $+2.3396354906\times 10^{-3}$ | $+2.18\times 10^{-10}$ |
| $3000$ | $+3.0815280201\times 10^{-3}$ | $-3.0815280201\times 10^{-3}$ | $0$ | $+3.0815279924\times 10^{-3}$ | $+2.76\times 10^{-11}$ |
| $10000$ | $+4.0109887908\times 10^{-3}$ | $-4.0109887908\times 10^{-3}$ | $0$ | $+4.0109887880\times 10^{-3}$ | $+2.83\times 10^{-12}$ |

At $\Lambda/m = 10^4$, the relative residual is $7.05\times 10^{-10}$ ($r=0.35$), $1.30\times 10^{-9}$ ($r=1.0$), and $2.52\times 10^{-9}$ ($r=1.7$).

### 3.3 Regulator (ii): Hard Partonic Cutoff $|\vec k_T| < \Lambda$, Mismatched Cutoffs, Acceptance Cuts, and Dipole Regulators

Under $|\vec k_T| < \Lambda$, $k_{\max,q}^2(z) = k_{\min,q}^2(z) + \frac{z}{1-z}\Lambda^2$, while $k_{\max,\pi}^2(1-z) = k_{\min,q}^2(z) + \frac{1-z}{z}\Lambda^2$. Pointwise cancellation in $z$ fails completely. After folding $z\leftrightarrow 1-z$, the total sum is
$$\Delta\mathrm{ST}(|k_T|<\Lambda) = \frac{1}{16\pi^2}\int_{1/2}^1 dz\,z(1-z)\int_{\frac{1-z}{z}\Lambda^2}^{\frac{z}{1-z}\Lambda^2} ds\, s\big[F(s+a_1(z);r) - F(s+a_2(z);r)\big],$$
where $a_1(z) = k_{\min,q}^2(z)$ and $a_2(z) = k_{\min,q}^2(1-z)$, so $z(1-z)(a_1 - a_2) = -(1-r^2)(2z-1)$. All $L^2, L, \mathcal{O}(1)$ terms cancel by antisymmetry; the leading nonzero mismatch arises from $1-z \in [r/\Lambda, 1/2]$ and scales as
$$\Delta\mathrm{ST}(|k_T|<\Lambda) \sim \frac{3 g^4 m(1-r^2)}{1024\pi^3}\,\frac{L^2}{\Lambda^2/m^2}\left[1 + \mathcal{O}\!\left(\frac{1}{L}\right)\right]$$
(numerical coefficient $\frac{3(1-r^2)}{1024\pi^3} = 8.2912\times 10^{-5}$ for $r=0.35$, verified via arbitrary-precision log-variable quadrature `partA_extra.py` up to $\Lambda/m = 10^{10}$):

| $\Lambda/m$ | $\Delta\mathrm{ST}(|k_T|<\Lambda)$ ($r=0.35$) | $\Delta\mathrm{ST}\cdot\Lambda^2/L^2$ | Ratio to $\frac{3(1-r^2)}{1024\pi^3}$ |
|---:|---:|---:|---:|
| $10^2$ | $+3.7585557491\times 10^{-7}$ | $4.43067\times 10^{-5}$ | $0.53438$ |
| $10^3$ | $+1.0527607019\times 10^{-8}$ | $5.51564\times 10^{-5}$ | $0.66524$ |
| $10^4$ | $+2.0845609762\times 10^{-10}$ | $6.14332\times 10^{-5}$ | $0.74094$ |
| $10^5$ | $+3.4686243936\times 10^{-12}$ | $6.54223\times 10^{-5}$ | $0.78905$ |
| $10^6$ | $+5.2044450567\times 10^{-14}$ | $6.81680\times 10^{-5}$ | $0.82217$ |
| $10^8$ | $+9.7311211146\times 10^{-18}$ | $7.16954\times 10^{-5}$ | $0.86471$ |
| $10^{10}$ | $+1.5709117639\times 10^{-21}$ | $7.40731\times 10^{-5}$ | $0.89339$ |

The deficit $1 - \text{ratio} \approx 4.9/L$ decays purely as $1/L$ across $8$ decades (similarly for $r=1.7$: ratio $0.6919 \to 0.7896 \to 0.8404$ at $\Lambda/m = 10^4, 10^6, 10^8$, $1-\text{ratio} \approx 5.8/L$); at $r=1.0$, $\Delta\mathrm{ST} = 0$ identically. *(Note: the finite-difference `scipy.integrate.quad` run in `partA_regulators.py` printed roundoff warnings at $\Lambda = 10^4$, so `partA_extra.py` recomputed every point in `mpmath` with log-variable folding, agreeing with `partA_regulators.py` to 11 digits at $\Lambda = 10^2$ and extending cleanly to $\Lambda = 10^{10}$.)*

Other asymmetric cutoffs:
- **Mismatched hadronic cutoffs** $|\vec P_{q\perp}| < \kappa\Lambda_\pi$, $|\vec P_{\pi\perp}| < \Lambda_\pi$ ($\Lambda_\pi/m = 10^3, r=0.35$): exact asymptotic violation $\mathrm{ST}_0[4L\ln\kappa + 4\ln^2\kappa + \frac{14}{3}\ln\kappa]$. At $\kappa = 0.5, 1.5, 2.0, 5.0$, numerical/asymptotic ratios are $0.99999862, 0.99999956, 0.99999965, 0.99999982$ (e.g. $+1.12138\times 10^{-3}$ at $\kappa=5$).
- **Acceptance cut $z > z_{\min}$** ($r=0.35, \Lambda/m=100$): at $z_{\min}=0.001$, $\text{sum}(|P_h|<\Lambda) = +9.06\times 10^{-10}$ vs $\text{sum}(|k_T|<\Lambda) = +3.76\times 10^{-7}$ ($415\times$ larger); at $z_{\min}=0.10$, $+2.79\times 10^{-6}$ vs $+2.88\times 10^{-6}$.
- **Lepage–Brodsky dipole regulator** $G = [1 + (X/\Lambda^2)^2]^{-2}$ ($r=0.35, \Lambda/m=100$): $X = k^2$ and $X = P_{h\perp}^2$ give sum $= 0$ identically; $X = k_T^2$ gives sum $= +6.08\times 10^{-7}$ ($\approx 0.09\%$ of $2m\,\mathrm{ST}_{q/q} = 7.095\times 10^{-4}$).
- **Comparison with $D_1$ longitudinal momentum sum rule:** Under $|\vec P_{h\perp}| < \Lambda$, MMP Eq. (33) (`e:d1_sr_mod`) gives $1$ to $< 10^{-15}$. Under $|\vec k_T| < \Lambda$, it shifts by a **non-vanishing $\mathcal{O}(1)$ finite amount** $\frac{g^2}{16\pi^2}\cdot 2\int_0^1 dz[z(1-z)\ln(1-z) + z^2\ln z] = -\frac{g^2}{32\pi^2}$ (units $g^2/(16\pi^2)$: $-0.48543$ at $\Lambda/m=10$, $-0.49965$ at $10^2$, $-0.499994$ at $10^3$, $-0.49999992$ at $10^4$) — identical to dropping $z^{-2\epsilon}$ in $d=4-2\epsilon$.
- **Single-channel $G_{1T}^{(1)\,q/q} = H_{1L}^{\perp(1)\,q/q}$ ($r=0.35$):** $\frac{g^2}{96\pi^2}[\ln(\Lambda^2/m^2) + c_0]$ with $c_0(|P_h|<\Lambda) = c_0(\overline{\text{MS}}, \mu=\Lambda) = -0.4440691874$ and $c_0(|k_T|<\Lambda) = -4.1107358541$; difference $= -\frac{11}{3} = -3.6666666667$ exact.

### 3.4 Regulator (iii): Dimensional Regularization ($d = 4 - 2\epsilon$, $\overline{\text{MS}}$)

Retaining the exact measure $d^{2-2\epsilon}P_{h\perp} = z^{2-2\epsilon} d^{2-2\epsilon} k_T$, the total sum $2m\,\mathrm{ST}_{q/q} + m_\pi\,\mathrm{ST}_{\pi/q} = 0$ holds identically in $d$ dimensions, so the $1/\epsilon^2, 1/\epsilon$ poles cancel in $\overline{\text{MS}}$ as long as $q/q$ is kept. If $q/q$ is dropped, each channel individually has (in units of $\mathrm{ST}_0 = \frac{g^4 m}{3\cdot 2^{10}\pi^3}$, $L_\mu \equiv \ln(\mu^2/m^2)$):
- **Outer phase-space dim-reg** (inner loop kept 4D, factor $\frac{e^{\epsilon\gamma_E}\mu^{2\epsilon}}{\Gamma(1-\epsilon)}$):
  $$2m\,\mathrm{ST}_{q/q}^{\rm (outer)}(\epsilon) = \mathrm{ST}_0\left[\frac{2}{\epsilon^2} + \frac{2L_\mu + \frac{7}{3}}{\epsilon} + L_\mu^2 + \frac{7}{3}L_\mu + p_0^{\rm outer}(r) + \mathcal{O}(\epsilon)\right],$$
  where $p_0^{\rm outer}(r) = c_0(r) - \frac{\pi^2}{6}$ exact ($-1.8961775471$ at $r=0.35$, $-4.4713579930$ at $r=1.0$, $-6.9073503898$ at $r=1.7$; verified directly at $\epsilon = 0.02, 0.01, 0.005$ with $\mathcal{O}(\epsilon)$ residuals $0.0302, 0.0155, 0.0079$ at $r=0.35$).
- **Full $d$-dimensional asymptotic inner+outer model** ($g_0 = g\mu^\epsilon$, exact $d$-dim cut integrals $I_1^{(d)}, I_2^{(d)}$ at large $k^2$, retaining both $\mathcal{B}(-\epsilon, 1-\epsilon) + \frac{1}{\epsilon} = +\frac{\pi^2}{6}\epsilon + \mathcal{O}(\epsilon^2)$ integrated against $\int_a^\infty x^{-1-2\epsilon}dx = \frac{a^{-2\epsilon}}{2\epsilon}$ to give $+\frac{\pi^2}{12}a^{-2\epsilon}$ and the $I_1^{(d)}/I_1^{(4)}$ angular factor $\frac{\Gamma(1-\epsilon)^2}{\Gamma(2-2\epsilon)} = 1 + 2\epsilon + \mathcal{O}(\epsilon^2)$ multiplying $-\frac{1}{4\epsilon}$):
  $$2m\,\mathrm{ST}_{q/q}^{\rm (full)}(\epsilon) = \mathrm{ST}_0\left[\frac{1}{\epsilon^2} + \frac{2L_\mu + \frac{7}{6}}{\epsilon} + 2L_\mu^2 + \frac{7}{3}L_\mu + p_0^{\rm full}(r) + \mathcal{O}(\epsilon)\right],$$
  with $p_0^{\rm full}(0.35) = 2.6564310083$ and $p_0^{\rm full}(1.0) = 1.6570244228$ (matching numerical Richardson extrapolation at $L_\mu = 0, 1, 2$ to $7+$ digits: $2.656430864, 6.989764398, 15.3230994$ at $r=0.35$ and $1.657024421, 5.990357553, 14.32369195$ at $r=1.0$). **Crucial scheme subtlety:** the UV $1/\epsilon$ pole of the outer $k_T$ integral multiplies the $\mathcal{O}(\epsilon)$ collinear expansion of the inner loop $I_2^{(d)}$, halving the $1/\epsilon^2$ pole from $2$ to $1$ while **doubling** the finite $\ln^2(\mu^2/m^2)$ coefficient from $1$ to $2$! *(Note: in full $d$ dimensions, we evaluated the asymptotic large-$k^2$ expansion of $I_1^{(d)}, I_2^{(d)}$ rather than the finite-mass ${}_2F_1$ inner loop; the $1/\epsilon^2$, $1/\epsilon$, and $L_\mu^2, L_\mu$ coefficients are exact, while $p_0^{\rm full}(r)$ omits the UV-finite $F^{(d)} - F_{\rm as}^{(d)}$ remainder.)*
- **Omitting $z^{-2\epsilon}$:** Because $z(1-z)[(z/(1-z))^\epsilon - ((1-z)/z)^\epsilon]$ is antisymmetric under $z\leftrightarrow 1-z$, the $1/\epsilon$ and $\epsilon^0$ violations vanish identically in the 2-body ST sum (confirmed at $r=0.35$: residual $4.21\times 10^{-3}$ at $\epsilon=10^{-3}$ and $4.21\times 10^{-4}$ at $\epsilon=10^{-4}$, i.e. $\mathcal{O}(\epsilon)$) — unlike $D_1$, where omitting $z^{-2\epsilon}$ gives an $\mathcal{O}(1)$ shift $-\frac{g^2}{32\pi^2}$.

### 3.5 Regulator (iv): Coordinate-Space $b_T$-Regularization ($b_T^{\rm had}$ vs $b_T^{\rm CSS}$)

Contracting $\epsilon_T^{ij}\,i\partial_{b_T^j}\tilde\Delta^{[i\sigma^{i-}\gamma_5]}(z,\vec b_T)$ yields the scalar weight $J_0(P_{h\perp} b_T^{\rm had})$ (using $\frac{2J_1(x)}{x} - J_2(x) = J_0(x)$) in hadron-coordinate space ($\vec b_T^{\rm had}$ conjugate to $\vec P_{h\perp}$), versus $J_0(P_{h\perp} b_T^{\rm CSS}/z) = J_0(k_T b_T^{\rm CSS})$ in standard CSS parton-coordinate space ($\vec b_T^{\rm CSS}$ conjugate to $\vec P_{h\perp}/z = -\vec k_T$).

Since the Mellin transform $\int_0^\infty 2 x^{-1-2\epsilon} J_0(x)\,dx = -\frac{1}{\epsilon}(2^{-2\epsilon})\frac{\Gamma(1-\epsilon)}{\Gamma(1+\epsilon)}$ satisfies $e^{2\epsilon\gamma_E}\frac{\Gamma(1-\epsilon)}{\Gamma(1+\epsilon)} = 1 + \frac{2}{3}\zeta(3)\epsilon^3 + \mathcal{O}(\epsilon^5)$, setting $L_b = \ln(b_0^2/(b_T^2 m^2))$ with $b_0 = 2e^{-\gamma_E} \approx 1.1229189671$ gives **identical** coefficients $1, \frac{7}{3}, c_0(r)$ to $|\vec P_{h\perp}| < b_0/b_T^{\rm had}$ with **zero $\pi^2/6$ shift**:

| $b_T m$ | $2m\,\mathrm{ST}_{q/q}(b_T^{\rm had})$ | Total sum ($b_T^{\rm had}$) | Asymp($b_0/b_T^{\rm had}$) | Diff ($b_T^{\rm had}$) | Total sum ($b_T^{\rm CSS}$, $n_{\rm GL}=40$) |
|---:|---:|---:|---:|---:|---:|
| $0.500$ | $+7.20249955\times 10^{-5}$ | $+1.4\times 10^{-20}$ | $+6.44914202\times 10^{-5}$ | $+7.53\times 10^{-6}$ | $+7.939338\times 10^{-6}$ ($+11.0\%$) |
| $0.200$ | $+2.09422506\times 10^{-4}$ | $-1.1\times 10^{-19}$ | $+2.06906183\times 10^{-4}$ | $+2.52\times 10^{-6}$ | $+7.085909\times 10^{-6}$ ($+3.4\%$) |
| $0.100$ | $+3.62444323\times 10^{-4}$ | $0$ | $+3.61486554\times 10^{-4}$ | $+9.58\times 10^{-7}$ | $+4.627293\times 10^{-6}$ ($+1.3\%$) |
| $0.050$ | $+5.56758371\times 10^{-4}$ | $+1.1\times 10^{-19}$ | $+5.56419392\times 10^{-4}$ | $+3.39\times 10^{-7}$ | $+2.507132\times 10^{-6}$ ($+0.45\%$) |
| $0.020$ | $+8.76115776\times 10^{-4}$ | $-1.1\times 10^{-19}$ | $+8.76035959\times 10^{-4}$ | $+7.98\times 10^{-8}$ | $+9.151543\times 10^{-7}$ ($+0.10\%$) |
| $0.010$ | $+1.16469025\times 10^{-3}$ | $-2.2\times 10^{-19}$ | $+1.16466432\times 10^{-3}$ | $+2.59\times 10^{-8}$ | $+3.834614\times 10^{-7}$ ($+0.03\%$) |
| $0.005$ | $+1.49365367\times 10^{-3}$ | $+2.2\times 10^{-19}$ | $+1.49364515\times 10^{-3}$ | $+8.52\times 10^{-9}$ | $+1.498980\times 10^{-7}$ ($+0.01\%$) |

*(Percentages in the last column are relative to $2m\,\mathrm{ST}_{q/q}(b_T^{\rm had})$; relative to $2m\,\mathrm{ST}_{q/q}(b_T^{\rm CSS}) = 2.467970\times 10^{-5}$ at $b_T m = 0.500$, the mismatch is $+32.2\%$. Quadrature convergence for `sum_css` between $n_{\rm GL}=32$ and $n_{\rm GL}=64$ on $b_T m \in [0.020, 0.500]$: max difference $1.68\times 10^{-10}$ at $b_T m = 0.02$, $4.7\times 10^{-11}$ at $b_T m = 0.50$. At $r=1.0$, `sum_css` $= 0$ identically.)*

---

## 4. Part B: Confining Recursive Quark-Jet Model with Orphan State $B$

### 4.1 Model Definition and Exact Positivity

To test confinement with exact event-by-event longitudinal and transverse momentum conservation, we construct a 2-flavor ($u,d\to \pi^+,\pi^0,\pi^-$) Markovian recursive quark-jet cascade (`partB_quark_jet.py`) initialized with $f_0 = u$ ($Q_0 = +2/3$), $Z_0 = 1$, $\vec k_{0\perp} = 0$, $\vec S_0 = (1,0)$. At each step $n = 1,\dots,N$:
1. Flavor emits $\pi^+$ ($u\to d$) or $\pi^-$ ($d\to u$) with probability $2/3$, or $\pi^0$ (same flavor) with probability $1/3$. Thus $\langle Q_B(N)\rangle = \frac{1}{6} + \frac{1}{2}(-\frac{1}{3})^N \to +\frac{1}{6}$ (note: Collins–Rogers `2309.03346` Eq. (21), `e.charge_sum_rule3`, gives $-e/6$ for $u$ with $n_f = 4$ flavors $\{u,d,s,c\}$; our $n_f = 2$ $\{u,d\}$ model shares the same magnitude $1/6$ with opposite sign under equal $u\leftrightarrow d$ symmetry).
2. Longitudinal fraction $\eta_n = Z_n/Z_{n-1}$ follows $d_0(\eta) = (a+1)\eta^a$ ($K = \frac{a+1}{a+2}$, $K_2 = \frac{a+1}{a+3}$); meson carries $z_n = (1-\eta_n)Z_{n-1}$.
3. Transverse momentum $\vec p_{n\perp}$ is sampled *exactly* (by rejection sampling, no approximation) from the strictly positive-definite Collins-polarized Gaussian kernel
   $$g(\vec p_\perp; \vec S_{n-1}) = \frac{1}{2\pi\sigma^2}e^{-p_\perp^2/(2\sigma^2)}\left[1 + \epsilon_C\frac{2\sigma(S_x p_y - S_y p_x)}{p_\perp^2 + \sigma^2}\right],$$
   whose exact single-step mean is $A \equiv \langle p_y\rangle_{1,\,S_x=1} = \frac{1}{2}\epsilon_C\sigma\big[2 - e^{1/2}E_1(1/2)\big]$ (with $\sigma = 1$, $\langle p_\perp^2\rangle_1 = 2\sigma^2$). Outgoing quark spin $\vec S_n$ transitions with $\langle\vec S_n\rangle = C\vec S_{n-1}$, obeying the strict positivity bound $C^2 + \epsilon_C^2 \le 1$ (note the corollary: $|C|=1 \implies A = 0$).
4. General affine recoil with optional direct Wilson-line transverse recoil fraction $\beta_n \in [0,1]$:
   $$\vec P_{n\perp} = (1 - \alpha(\eta_n))\vec k_{n-1,\perp} + \vec p_{n\perp}, \qquad \vec k_{n\perp} = \alpha(\eta_n)\vec k_{n-1,\perp} - (1-\beta_n)\vec p_{n\perp}, \qquad \vec w_{n\perp} = -\beta_n\vec p_{n\perp}.$$
   Event-by-event conservation $\sum_{n=1}^N z_n + z_B = 1$ ($z_B = Z_N$) and $\sum_{n=1}^N \vec P_{n\perp} + \vec P_{B\perp} = \vec 0$ ($\vec P_{B\perp} = \vec k_{N\perp} + \sum_{n=1}^N \vec w_{n\perp}$) holds to $< 10^{-11}$ on every simulated event (asserted in code). Note that the Wilson line carries $z_{\rm WL} = 0$.

### 4.2 Exact Renewal Theorem (Necessary and Sufficient Condition)

Writing $\tilde K = \langle\alpha(\eta)\rangle$, induction on $N$ yields the exact identity (with $\mathrm{ST}_H(N) \equiv \sum_h\langle\sum_{h_n=h} P_{n,y}\rangle = -\sum_h\int_0^1 dz\,z M_h H_1^{\perp(1)\,h/u}(z;N)$):
$$\mathrm{ST}_H(N) = -\mathrm{ST}_B(N) = A \sum_{n=1}^N \left[\tilde K^{N-n}(1-\beta_n) + \beta_n\right] C^{n-1}.$$
For stationary $(\tilde K, \beta, C)$ with $|C| < 1$ and $A \neq 0$,
$$\lim_{N\to\infty}\mathrm{ST}_B(N) = 0 \quad\Longleftrightarrow\quad \beta = 0 \;\text{ and }\; 0 \le \tilde K < 1$$
(more generally $|\tilde K| < 1$). More generally, any early-step transverse momentum transfer to the Wilson line with $\sum_{n=1}^\infty \beta_n C^{n-1} \neq 0$ leaves a permanent $\mathcal{O}(1)$ deficit $\mathrm{ST}_B(\infty) = -A\sum_{n=1}^\infty \beta_n C^{n-1} \neq 0$ despite $z_B(N) = K^N \to 0$.

### 4.3 Exact vs Monte Carlo Verification Across Five Regimes

Parameters: $a=1$ ($K=2/3$, $K_2=1/2$), $\epsilon_C=0.6$, $C=-0.6$ ($C^2+\epsilon_C^2=0.72\le 1$, $A = 0.3231268103$), $4\times 10^5$ events per point (`partB_results.json`):

| Case ($\alpha$, $\beta_n$) | $N$ | $\langle z_B\rangle$ MC (exact) | $\mathrm{ST}_H$ MC $\pm$ SE | $\mathrm{ST}_H$ exact | $z$-score | $\langle P_{B\perp}^2\rangle$ MC (exact) | Analytic $N\to\infty$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1. Collinear boost ($\eta$, $0$) | 8 | $0.03901$ ($0.03902$) | $+0.00524 \pm 0.00216$ | $+0.00567$ | $-0.20$ | $3.8685$ ($3.8657$) | $0$ |
| 1. Collinear boost ($\eta$, $0$) | 32 | $2\times 10^{-6}$ ($2\times 10^{-6}$) | $+0.00260 \pm 0.00217$ | $+0.000001$ | $+1.20$ | $3.8746$ ($3.8807$) | $0$ |
| 2. Local string ($0$, $0$) | 8 | $0.03895$ ($0.03902$) | $-0.00725 \pm 0.00158$ | $-0.00905$ | $+1.14$ | $1.9978$ ($2.0000$) | $0$ |
| 2. Local string ($0$, $0$) | 32 | $2\times 10^{-6}$ ($2\times 10^{-6}$) | $-0.00209 \pm 0.00158$ | $0$ | $-1.32$ | $2.0017$ ($2.0000$) | $0$ |
| 3. Fixed axis ($1$, $0$) | 16 | $0.00153$ ($0.00152$) | $+0.20326 \pm 0.00608$ | $+0.20190$ | $+0.22$ | $30.7355$ ($30.7960$) | $+A/(1-C) = +0.20195$ |
| 3. Fixed axis ($1$, $0$) | 32 | $2\times 10^{-6}$ ($2\times 10^{-6}$) | $+0.18971 \pm 0.00858$ | $+0.20195$ | $-1.43$ | $61.5556$ ($61.5431$) | $+0.20195$ |
| 4. Wilson const ($\eta$, $0.4$) | 16 | $0.00152$ ($0.00152$) | $+0.08080 \pm 0.00331$ | $+0.08095$ | $-0.05$ | $9.1055$ ($9.1008$) | $+\beta_0 A/(1-C) = +0.08078$ |
| 4. Wilson const ($\eta$, $0.4$) | 32 | $2\times 10^{-6}$ ($2\times 10^{-6}$) | $+0.07484 \pm 0.00411$ | $+0.08078$ | $-1.45$ | $14.0422$ ($14.0246$) | $+0.08078$ |
| 5. Wilson 1st ($\eta$, $0.4\delta_{n1}$) | 16 | $0.00152$ ($0.00152$) | $+0.13030 \pm 0.00225$ | $+0.12927$ | $+0.46$ | $4.1989$ ($4.2027$) | $+\beta_0 A = +0.12925$ |
| 5. Wilson 1st ($\eta$, $0.4\delta_{n1}$) | 32 | $2\times 10^{-6}$ ($2\times 10^{-6}$) | $+0.12772 \pm 0.00225$ | $+0.12925$ | $-0.68$ | $4.1962$ ($4.2007$) | $+0.12925$ |

*(Note: exact $\langle P_{B\perp}^2\rangle$ includes spin-mediated cross-correlations $\mathbb{E}[p_{m,y}p_{n,y}] = A^2 C^{n-m}$ for $m<n$, explaining why Case 1 converges to $3.8807$ rather than $4.0000$. Flavored moments at $N=16$ also match exact analytic formulas within $1.4\sigma$: Case 1 gives $\pi^+=+0.14698$ (MC $+0.14387\pm0.00384$), $\pi^0=+0.00011$ (MC $+0.00538\pm0.00348$), $\pi^-=-0.14677$ (MC $-0.14851\pm0.00376$); Case 4 gives $\pi^+=+0.16896$, $\pi^0=+0.02698$, $\pi^-=-0.11500$, sum $=+0.08095$ (MC $+0.08080\pm0.00331$).)*

**MC sample-size convergence check (Case 4, $N=16$, exact $= +0.080949$):**

| $N_{\rm events}$ | $\mathrm{ST}_H$ MC $\pm$ SE | $z$-score |
|---:|---:|---:|
| $5\times 10^4$ | $+0.067568 \pm 0.009419$ | $-1.42$ |
| $2\times 10^5$ | $+0.078650 \pm 0.004678$ | $-0.49$ |
| $8\times 10^5$ | $+0.084372 \pm 0.002340$ | $+1.46$ |
| $2\times 10^6$ | $+0.082145 \pm 0.001481$ | $+0.81$ |

### 4.4 Dynamic Rapidity Cutoff ($k_n^- \ge \sqrt{m_q^2 + k_{n\perp}^2}$) & Exact Poisson Renewal Law

Setting $a=0$ ($d_0(\eta)=1$, $K=0.5$), $C = +0.7$, $\epsilon_C = 0.5$ ($A_{\rm slow} = 0.26927234$), we stop each event when $Z_n e^{Y_{\max}} < \sqrt{1 + \vec k_{n\perp}^2}$. Because $-\ln\eta_n \sim \mathrm{Exp}(1)$, $N(Y)$ follows a unit-rate Poisson process ($\langle N(Y)\rangle$ grows with slope exactly $1.00$ per unit $Y$), so $\mathbb{E}[C^{N(Y)}] = e^{-(1-C)Y} = e^{-0.300\,Y}$ — strictly slower than both $\langle z_B\rangle \propto e^{-Y}$ and the naive deterministic fixed-$N$ estimate $\ln(1/C)/\ln(1/K) = 0.5146$!

| $Y_{\max}$ | Case 1 $\langle z_B\rangle$ | Case 1 $\mathrm{ST}_H \pm \text{SE}$ | Case 1 $\mathrm{ST}_H e^{0.3Y}$ | Case 4 $\langle z_B\rangle$ | Case 4 $\mathrm{ST}_H \pm \text{SE}$ | Case 4 $\langle P_{B\perp}^2\rangle$ | Case 5 $\mathrm{ST}_H \pm \text{SE}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $2.0$ | $1.28\times 10^{-1}$ | $+0.29539 \pm 0.00189$ | $0.5382$ | $9.54\times 10^{-2}$ | $+0.37147 \pm 0.00204$ | $3.50$ | $+0.35065 \pm 0.00197$ |
| $4.0$ | $1.77\times 10^{-2}$ | $+0.18737 \pm 0.00195$ | $0.6221$ | $1.30\times 10^{-2}$ | $+0.37542 \pm 0.00233$ | $4.39$ | $+0.28445 \pm 0.00205$ |
| $6.0$ | $2.40\times 10^{-3}$ | $+0.10628 \pm 0.00197$ | $0.6429$ | $1.76\times 10^{-3}$ | $+0.36891 \pm 0.00256$ | $5.14$ | $+0.21597 \pm 0.00206$ |
| $7.0$ | $8.80\times 10^{-4}$ | $+0.08312 \pm 0.00197$ | $0.6788$ | $6.48\times 10^{-4}$ | $+0.36897 \pm 0.00266$ | $5.54$ | $+0.18567 \pm 0.00207$ |
| $8.0$ | $3.25\times 10^{-4}$ | $+0.05861 \pm 0.00197$ | $0.6461$ | $2.39\times 10^{-4}$ | $+0.36722 \pm 0.00276$ | $5.92$ | $+0.16584 \pm 0.00207$ |
| $9.0$ | $1.19\times 10^{-4}$ | $+0.04233 \pm 0.00198$ | $0.6299$ | $8.78\times 10^{-5}$ | $+0.36475 \pm 0.00286$ | $6.30$ | $+0.15204 \pm 0.00207$ |

*(Bridge to Part A: if a perturbative $1/p_\perp^2$ differential tail with cutoff $|p_\perp|<\Lambda$ replaces the Gaussian in Case 5, $A_{\rm pert}(\Lambda) = \frac{\epsilon_C}{2}[\ln(1+\Lambda^2/\sigma^2) - \frac{\Lambda^2}{\Lambda^2+\sigma^2}]$, so $\mathrm{ST}_B(\infty) = -0.4 A_{\rm pert}(\Lambda)$ diverges logarithmically from $-0.168$ at $\Lambda/\sigma=3$ to $-1.538$ at $\Lambda/\sigma=10^3$.)*

**Reconciling `1205.5813` and `1603.08333`:** `1603.08333` (Appendix E) proves $\mathrm{ST}_B(N)\to 0$ specifically under Case 1 ($\beta_n = 0$, $\tilde K = K < 1$, $|C|<1$). In QCD, however, finite-rapidity truncation produces a slowly decaying transient $e^{-(1-C)Y}$ (when $C>0$ is large), while T-odd gluon exchange with the Wilson line / flux tube ($\beta_n > 0$) or fixed-axis recoil ($\tilde K = 1$) gives a permanent $\mathcal{O}(1)$ violation even as $z_B \to 0$.

---

## 5. Part C: Operator-Level QCD Proof, Gauge Links, Soft Subtraction, and Evolution

### 5.1 Orphan Momentum Operator $\hat P_B^j$ and Transverse Wilson Links $\mathcal{W}_T$

Extending MMP Eq. (11) to $\mathcal{E}\otimes\mathcal{B}$ replaces $\sum_{h\in H}\hat P_h^\mu = \hat P^\mu$ by $\hat P_H^\mu + \hat P_B^\mu = \hat P^\mu$. In $d = 4 - 2\epsilon$ bare dimensions, setting $\mu = j \in \{1,2\}$ and $\Gamma = i\sigma^{i-}\gamma_5$ in MMP Eq. (12) gives:
$$\sum_{h\in H}\sum_{S_h}\int_0^1 dz\,z\,M_h H_{1,(0)}^{\perp(1)\,h/q}(z) = -\sum_{b\in B}\sum_{S_b}\int_0^1 dz\,z\,M_b H_{1,(0)}^{\perp(1)\,b/q}(z) + \mathcal{B}_T(\infty_T),$$
or in terms of the twist-3 function $\hat H_{h/q}^{(3)}(z) = -2 z M_h H_1^{\perp(1)\,h/q}(z)$ (KPSY `1505.05589` Eq. (60), `eq:relation_to_trento`, matching conventions up to sign):
$$\sum_{h\in H}\int_0^1 dz\,\hat H_{h/q}^{(3)}(z) = -\sum_{b\in B}\int_0^1 dz\,\hat H_{b/q}^{(3)}(z) + \tilde{\mathcal{B}}_T(\infty_T) = 2\sum_{b\in B}\langle \hat P_B^y\rangle_{b,\,S_x=1} + \tilde{\mathcal{B}}_T(\infty_T).$$
Because $\Delta^{[i\sigma^{i-}\gamma_5]} = \frac{\epsilon_T^{ik} P_{b\perp}^k}{z M_b} H_1^\perp$, a $z\to 0$ orphan density $\Delta^{[i\sigma^{i-}\gamma_5]\,b/q}(z,\vec P_{b\perp}) = \delta(z)\rho_{b/q}^{[i\sigma^{i-}\gamma_5]}(\vec P_{b\perp})$ integrates to $\int d^{2-2\epsilon}P_{b\perp}\,P_b^j\,\rho_{b/q}(\vec P_{b\perp}) = \langle\hat P_B^j\rangle_{b,q^\uparrow} = \mathcal{O}(\Lambda_{\rm QCD})$, with **no $z$-suppression** (unlike the longitudinal sum rule, which contains $z\,\delta(z) = 0$).

**Transverse links $\mathcal{W}_T$ at $\xi^+ = \infty^+$:** Differentiating $\mathcal{W}_1(\infty,\xi) = \mathcal{W}_T(\infty^+;\vec\infty_T,\vec\xi_T)\mathcal{W}_L(\infty^+,\xi^+;\vec\xi_T)$ with respect to $\xi_T^j$ yields exact endpoint cancellation of $A^j(\infty^+,\vec\xi_T)$ between $\partial_{\xi_T^j}\mathcal{W}_T = +ig\mathcal{W}_T A^j(\infty^+,\vec\xi_T)$ and $\partial_{\xi_T^j}\mathcal{W}_L$:
$$i\partial_{\xi_T^j}\big[\mathcal{W}_1(\infty,\xi)\psi(\xi)\big] = \mathcal{W}_1(\infty,\xi)\left[i D^j(\xi) + \int_{\xi^+}^{\infty^+} d\zeta^+\,\mathcal{W}(\xi,\zeta)\,g F^{-j}(\zeta)\,\mathcal{W}(\zeta,\xi)\right]\psi(\xi).$$
Thus $\mathcal{W}_T$ does **not** spoil the total-derivative structure in either Feynman gauge ($\mathcal{W}_T = 1$, $F^{-j}$ explicit) or light-cone gauge $A^- = 0$ ($\mathcal{W}_L = 1$, $F^{-j} = \partial_{\xi^+}A^j$ encoded in $\mathcal{W}_T$). In a confining theory with mass gap (and finite rapidity regulator $\zeta$), the correlator decays at $|\vec\xi_T|\to\infty$ (further damped by the Collins–Soper kernel $\tilde K(\xi_T,\mu)$), so $\mathcal{B}_T(\infty_T) = 0$. *(Caveat: in $N\ge 3$-particle final states, $\sum_h P_{h\perp}^j e^{-i\vec P_{h\perp}\cdot\vec\xi_T}$ is NOT equal to $\hat P^j e^{-i\hat{\vec P}_\perp\cdot\vec\xi_T}$ at finite $\vec\xi_T > 0$; it equals $\hat P^j$ only in the UV-singular limit $\vec\xi_T \to 0$. Thus the exact fixed-$b_T^{\rm had}$ cancellation verified in Part A is strictly a 2-body property!)*

### 5.2 Standard CSS TMD Evolution and Soft-Factor Subtraction

In the Collins (2011) definition, the soft-factor subtraction $\mathcal{S}(b_T^{\rm CSS}; \mu, \zeta, y_v)$ and the CSS evolution kernel $R(b_T^{\rm CSS}; \mu,\zeta\leftarrow\mu_0,\zeta_0)$ are functions of $\vec b_T^{\rm CSS}$ (conjugate to $\vec k_T = -\vec P_{h\perp}/z$) and are flavor-universal (spin-, $h$-, and $z$-independent at fixed $\zeta = 2(k^-)^2 e^{-2y_n}$). This creates a **fundamental dichotomy**:
- **At fixed $b_T^{\rm CSS} > 0$:** CSS evolution multiplies $\tilde H_1^{\perp(1)}(z,b_T^{\rm CSS};\mu,\zeta)$ by a $z$- and $h$-independent factor $R$, preserving zero *if* the initial sum vanishes. However, fixed $b_T^{\rm CSS}$ already violates the 2-body operator identity (Part A, §3.5), and phenomenological nonperturbative Sudakov factors $e^{-(g_h - g_c) b_{\rm CSS}^2/z^2}$ (KPSY `1505.05589` lines 736, 1265: $g_h = 0.042\text{ GeV}^2$) explicitly break $z$-independence (for $e^{-g_h b_{\rm CSS}^2/z^2}$ at $g_h = 0.042\text{ GeV}^2, b_{\rm CSS} = 0.5\text{ GeV}^{-1}$, this shifts our balanced asymmetric Model II below by $+8.297\times 10^{-3}$, or $+27.95\%$ of the $L^1$ norm $0.029680$, even at $Q = Q_0$).
- **At fixed $b_T^{\rm had} = b_T^{\rm CSS}/z > 0$:** The bare 2-body identity holds, and $e^{-g_h b_{\rm had}^2}$ is $z$-independent, **but** the 1-loop Collins–Soper kernel evaluates at $\tilde K(z b_T^{\rm had}, Q_0) = -\frac{2\alpha_s(Q_0)C_F}{\pi}\ln(Q_0 z b_T^{\rm had}/b_0)$, multiplying the integrand by the explicit $z$-dependent factor $z^{-\eta_{\rm CS}(Q)}$ where $\eta_{\rm CS}(Q) = \frac{2\alpha_s(Q_0)C_F}{\pi}\ln(Q/Q_0)$ (evolved from fixed $(\mu_0,\zeta_0)=(Q_0,Q_0^2)$ to $(Q,Q^2)$ with $n_f=4, \Lambda_{\rm QCD}=0.25$ GeV, $Q_0=2$ GeV, $b_{\rm had}=0.5\text{ GeV}^{-1}$).

**Numerical test (`partC_qcd_evolution.py`)** on Model II ($H_{\rm asym}(z) = (z^{1.7} - c_{\rm bal} z^{0.3})(1-z)^2$, $c_{\rm bal} = B(2.7,3)/B(1.3,3) = 0.21014632$, $\mathrm{ST}(Q_0) = -3.5\times 10^{-14}$, $L^1 = 0.029680$ — modeling KPSY's unequal favored/unfavored exponents $\alpha_u=1.7, \alpha_d=0.3$):

| $Q$ [GeV] | $\eta_{\rm CS}(Q)$ | $\mathrm{ST}(b_T^{\rm had})/R(b_T^{\rm had})$ | $\mathrm{ST}/L^1$ | $\mathrm{ST}(z > 0.01)$ |
|---:|---:|---:|---:|---:|
| $2.0$ | $0.00000$ | $+1.3\times 10^{-18}$ | $0.00\%$ | $+4.00\times 10^{-4}$ |
| $3.0$ | $0.12479$ | $-4.3008\times 10^{-3}$ | $-14.49\%$ | $-3.51\times 10^{-3}$ |
| $5.0$ | $0.28201$ | $-1.3016\times 10^{-2}$ | $-43.86\%$ | $-1.11\times 10^{-2}$ |
| $10.0$ | $0.49534$ | $-3.5872\times 10^{-2}$ | $-120.86\%$ | $-2.95\times 10^{-2}$ |
| $30.0$ | $0.83347$ | $-1.5238\times 10^{-1}$ | $-513.41\%$ | $-1.00\times 10^{-1}$ |
| $91.2$ | $1.17567$ | $-1.2679$ | $-4271.8\%$ | $-3.17\times 10^{-1}$ |
| $200.0$ | $1.41736$ | **Divergent** ($z^{0.3-\eta}$) | $\infty$ | $-7.21\times 10^{-1}$ |

*(And on the exact bare 2-body MMP model at $b_T^{\rm had} m = 0.5, r = 0.35$, applying $z^{-\eta_{\rm CS}}$ breaks $\mathrm{ST}_{q+\pi}$ from $0$ to $-2.31\%$ ($\eta_{\rm CS}=0.1$), $-7.60\%$ ($0.3$), $-17.71\%$ ($0.6$), and $-31.73\%$ ($0.9$) of $\mathrm{ST}_{q/q}$, with $n_{\rm GL}=24$ vs $48$ convergence $\le 2.3\times 10^{-8}$. Note also that matching at running $\mu_b(z) = b_0/(z b_T^{\rm had})$ likewise breaks $z$-symmetry: at $Q=10$ GeV, $e^{-(S(z)-S(1))} = 0.8829, 1.0532, 1.0564$ at $z=0.1, 0.3, 0.7$, though $\mu_b(z) > Q$ below $z = 0.225$ requires standard $\mu_b \le Q$ capping.)*

### 5.3 Twist-3 Matching (`1505.05589`) and Kang (2011) Evolution (`1012.3419`)

1. **1-loop matching coefficient $\delta\hat C_{q'\gets q}(z,\mu_b)$:** Integrating the Mellin convolution $\int_0^1 dz_h\,[\delta\hat C_{q\gets q}\otimes \hat H^{(3)}](z_h)$ in KPSY's Collins-11 scheme (`1505.05589` Eq. (65), `eq:ch1perp`), $\delta\hat C_{q\gets q}(\hat z) = \delta(1-\hat z) + \frac{\alpha_s}{\pi} C_F \frac{2\hat z}{(1-\hat z)_+}\ln\hat z$, multiplies the $N=1$ moment by the exact constant $1 + \frac{\alpha_s(\mu_b)}{\pi}C_F(2 - \frac{\pi^2}{3})$ (numerically verified at $\alpha_s(\mu_b)=0.34344$: $0.8119873972$ vs $0.8119873971$ exact; balanced input gives $+2.0\times 10^{-12}$). In KPSY's CSS scheme (`eq:ch1perp_css`, Eq. (70)), adding $-2C_F\delta(1-z)$ (and in $e^+e^-$ adding $+\frac{C_F}{4}(\pi^2-8)\delta(1-z)$) likewise shifts the $N=1$ moment by a $z$-independent constant. Thus 1-loop matching preserves $0\to 0$ and rescales any nonzero orphan deficit.
2. **Homogeneous evolution:** Kang (2011) `evlH` (Eq. (31)) has homogeneous kernel $A(\hat z) = C_F[\frac{2\hat z}{(1-\hat z)_+} + \frac{3}{2}\delta(1-\hat z)]$, with $\int_0^1 A(\hat z)\,d\hat z = -\frac{1}{2}C_F$. Thus $\frac{\partial}{\partial\ln\mu^2}\mathrm{ST}(\mu^2) = -\frac{\alpha_s C_F}{4\pi}\mathrm{ST}(\mu^2)$, yielding $\mathrm{ST}(\mu) = \mathrm{ST}(\mu_0)[\alpha_s(\mu)/\alpha_s(\mu_0)]^{C_F/\beta_0}$ ($C_F/\beta_0 = 0.16$ for $n_f=4$: $0.976$ at $2$ GeV, $0.921$ at $5$ GeV, $0.891$ at $10$ GeV, $0.826$ at $91.2$ GeV, $0.783$ at $10^3$ GeV). This reproduces Ratcliffe & Teryaev's (`1406.1604`) homogeneous stability property with the exact QCD anomalous dimension.
3. **Inhomogeneous $F$-type mixing:** The symmetrized $C_F$ part of Kang's kernel $B(z_h,z,z_1)$ (`bz`, Eq. (26)) — which tests only the symmetric combination $\hat H_F^S = \frac{1}{2}[\hat H_F(z,z_1)+\hat H_F(z_1,z)]$; the antisymmetric $C_F$ kernel is $C_F\frac{\min(z,z_1)^2}{z z_1(z_1-z)}$ — satisfies
   $$\int_0^{\min(z,z_1)} dz_h\left[\frac{1}{z z_1^2}\frac{B_{C_F}(z_h,z,z_1)}{1/z - 1/z_1} + (z\leftrightarrow z_1)\right] = -\frac{4 C_F\min(z,z_1)^3}{3 z^2 z_1^2} \neq 0$$
   (verified at four $(z,z_1)$ points to $< 10^{-12}$). Explicit 4D Dirac verification (`partC_qcd_evolution.py`) shows $U_{\mathcal{PT}}\gamma^{\mu*}U_{\mathcal{PT}}^{-1} = +\gamma^\mu$, $\mathcal{PT}(\sigma^{\alpha+}) = -\sigma^{\alpha+}$, $\mathcal{PT}(gF^{+\alpha}) = -gF^{+\alpha}$. Critically, in Kang `1012.3419` (Eqs. `hd`–`td` and text right below), $\hat H_D$ contains $i D_\perp^\alpha$ and $\hat H_F$ replaces $D_\perp^\alpha \to gF^{+\alpha}$ **keeping the explicit $i$** (consistent with $[iD^+, iD_\perp^\alpha] = i g F^{+\alpha}$ and the real EOM relation). Under anti-unitary $\mathcal{PT}$, $i \to -i$ so $\mathcal{PT}(i g F^{+\alpha}) = +i g F^{+\alpha}$ and $\mathcal{PT}$ gives $\hat H_{F,\rm vac}^{(+)}(z,z_1) = -\hat H_{F,\rm vac}^{(-)}(z,z_1)$ (whereas $\hat E_F$, with no explicit $i$, gives $+$). Likewise, the $v$-dressed tensor $M^{\mu\nu} = m^3\frac{v^\mu v_\rho\sigma^{\nu\rho}-(\mu\leftrightarrow\nu)}{(\xi\cdot v)^2}$ is $\mathcal{PT}$-**odd** ($-1$), so contracting with $i g F^{+\alpha}$ is $\mathcal{PT}$-odd (matching $\hat H(z)$). Moreover, off-diagonal ($z_1\neq z_2$) universality $\hat H_F^{(+)} = +\hat H_F^{(-)}$ has **not** been proved (only diagonal $\hat H(z)$ in `0812.3783`/`0803.2632`/`0903.4680`), and for the **hadron-only** sum $\sum_{h\in H}$ anti-unitary $\mathcal{PT}$ maps `out`$\to$`in` so it does not force $\sum_{h\in H}\hat H_{F,h/q} = 0$. Thus exact twist-3 scale evolution mixes the hadron-only ST deficit inhomogeneously with $\hat H_{F,b/q}$ unless the complete-state $\hat H_F$ vanishes dynamically.

*(Note: we also caught an apparent minor discrepancy between Yuan–Zhou `0903.4680` Eq. (7) and Kang `1012.3419` Eq. (bz) in the $C_A$ numerator: $zz_1(z+z_1) - z_h(z^2+z_1^2)$ vs $z_h^2(z^2+z_1^2) - zz_1(z+z_1)$; we used only the $C_F$ piece in our exact closed-form integral check.)*

---

## 6. Direct Verdict on What Can Hold, What Fails, and What Remains Open

- **Hadron-only ST sum rule:** Does **not** hold as an exact theorem in confining QCD — orphan states lack the $z$-suppression factor of the longitudinal momentum sum rule, individual hadronic moments are doubly UV-divergent, and neither CSS evolution nor full twist-3 evolution preserves a hadron-only zero.
- **Exact form that holds (bare/model level):** Only the *complete* sum over $\mathcal{E}\otimes\mathcal{B}$ (ordinary hadrons $H$ **plus** Wilson-line orphan states $B$) in a translation-invariant bare/symmetric scheme ($d=4-2\epsilon$ retaining $z^{2-2\epsilon}$, or $|\vec P_{h\perp}|<\Lambda$ in a 2-body model, with $\mathcal{B}_T(\infty_T)=0$):
  $$\sum_{h\in H}\int_0^1 dz\,\hat H_{h/q}^{(3)}(z) = 2\sum_{b\in B}\langle \hat P_B^y\rangle_{b,\,S_x=1}.$$
  If instead one defines the Collins moment via the renormalized twist-3 operator $\hat H_{h/q}^{(3)}(z,\mu)$ at fixed $\mu$, the *complete* sum is preserved homogeneously if $\sum_{h\in H\cup B}\hat H_{F,h/q}(z,z_1,\mu) = 0$ (which holds perturbatively for $m_q=0$; nonperturbatively, off-diagonal universality of $\hat H_F$ has not been proved, and $\mathcal{PT}$ gives $\hat H_{F,\rm vac}^{(+)} = -\hat H_{F,\rm vac}^{(-)}$).
- **What remains open:** (1) First-principles nonperturbative computation of $\langle \hat P_B^y\rangle_{q^\uparrow}$ and $\sum_{b\in B}\hat H_{F,b/q}(z,z_1,\mu)$ in confining 3+1D QCD (or e.g. a confining 2+1D/3+1D gauge theory with transverse spin and explicit Wilson line); (2) exact determination of whether $\sum_{h\in H\cup B}\hat H_{F,h/q}(z,z_1,\mu) = 0$ nonperturbatively (and at $\mathcal{O}(m_q)$ in 1-loop massive QCD with a Wilson line); (3) full 2-loop $d$-dimensional finite-mass evaluation of MMP's inner loop $I_1^{(d)}, I_2^{(d)}$ (our `partA_extra.py` evaluates its exact asymptotic large-$k^2$ expansion); (4) inclusion of dynamical gluon emission, Melosh/Wigner spin rotations, and baryon channels in the recursive cascade (Part B); (5) exact nonperturbative behavior of $\tilde K(z b_T^{\rm had}, \mu_0)$ and the transverse boundary term $\mathcal{B}_T(\infty_T)$ at large $|\vec\xi_T|$ in QCD.
- **Weakest steps:** (a) In Part B, the direct Wilson-line transverse recoil fraction $\beta_n > 0$ is parameterized phenomenologically rather than derived from QCD confinement dynamics — whether QCD produces $\beta_n > 0$ (giving an $\mathcal{O}(1)$ orphan deficit) or $\beta_n = 0$ (giving a slowly decaying transient) is not computed from first principles. (b) In Part C, the $\eta_{\rm CS}$ table evaluates the 1-loop Collins–Soper kernel at fixed $\mu_0 = Q_0 = 2$ GeV; at $z \ll b_0/(Q_0 b_T^{\rm had})$ higher-order logarithms $\ln(\mu_0 z b_T^{\rm had})$ require resummation (though we also verified symmetry breaking under running $\mu_b(z)$). (c) In Part A, the full $d$-dim finite part $p_0^{\rm full}(r)$ uses the large-$k^2$ asymptotic expansion of $I_1^{(d)}, I_2^{(d)}$ rather than the finite-mass ${}_2F_1$ expression (though the $1/\epsilon^2, 1/\epsilon, L_\mu^2, L_\mu$ coefficients are exact).

---

## 7. Files and Reproduction Command

Files in `submission/PC-015889/`:
- `reproduce.sh` — runs all six scripts below with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1` (expected single-core runtime $\approx 14$ min: `partA_regulators.py` $\approx 9$ min, `partA_extra.py` $\approx 4$ min, others $< 1$ min total; note `partA_regulators.py` emits benign `scipy` `IntegrationWarning`s at line 200 — superseded by `mpmath` in `partA_extra.py` — and line 315 `LB(k_T)`, independently verified via split-point `quad` to $+6.0804502264\times 10^{-7}$, `err = 2.15e-15`)
- `partA_cutkosky_check.py` — independent 4D Dirac + Cutkosky verification of MMP (`< 1e-11`, runtime `< 1s`)
- `partA_regulators.py` & `partA_results.json` — $|\vec P_{h\perp}|<\Lambda$, $|\vec k_T|<\Lambda$, mismatched cutoffs, $z_{\min}$, Lepage–Brodsky, outer dim-reg, $b_T^{\rm had}$ vs $b_T^{\rm CSS}$, $D_1$, $G_{1T}=H_{1L}^\perp$
- `partA_extra.py` & `partA_extra.json` — full $d$-dim asymptotic Laurent check, `mpmath` log-folded $|\vec k_T|<\Lambda$ up to $\Lambda/m = 10^{10}$, $D_1$ $|\vec k_T|<\Lambda$ check
- `partA_verify_mmp.py` — symbolic `sympy` verification of tree-level MMP FFs ($D_1, G_{1L}, G_{1T}, H_{1T}, H_{1T}^\perp, H_{1L}^\perp$)
- `partB_quark_jet.py` & `partB_results.json` — 2-flavor recursive quark-jet MC (Cases 1–5, $n_{\rm ev}$-convergence to $2\times 10^6$, dynamic rapidity cutoff $Y=2\text{--}9$, flavored $\pi^+/\pi^0/\pi^-$ check, UV-tail bridge)
- `partC_qcd_evolution.py` & `partC_results.json` — 4D Dirac $\mathcal{PT}$/Hermiticity check, Kang (2011) kernel checks, CSS evolution breaking (Model II & MMP 2-body), KPSY matching check

Reproduction command (from repository root):
```bash
bash submission/PC-015889/reproduce.sh
```
