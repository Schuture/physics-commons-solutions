# PC-011021: Non-Forward Twist-Three Matching and Evolution of Orbital-Angular-Momentum GTMD Moments

## Executive Summary

We establish three core pillars of the non-forward ($\xi \neq 0$, $\bm{\Delta}_\perp \neq 0$) perturbative theory of canonical orbital-angular-momentum (OAM) moments sensitive to the quark and gluon GTMDs $F_{1,4}^{q,g}(x,\xi,\bm{k}_\perp,\bm{\Delta}_\perp)$, while explicitly delimiting the finite non-logarithmic $\mathcal{O}(\alpha_s)$ matching onto genuine three-parton twist-3 GPDs ($q\bar{q}g$, $ggg$), hadron-level finite twist-2 residuals, and other open pieces (see Section 6):

1. **Pillar 1A — Non-Forward Canonical OAM Projection of Twist-Three GPDs (all four GPDs $H,E,\tilde H,\tilde E$, arbitrary $\xi\in(-1,1)$):**
   - **Quark sector (canonical OAM projection and equivalence with earlier non-forward WW relations):** Skewness derivatives $\partial_\xi$ in non-forward Wandzura–Wilczek (WW) relations were established earlier for a spin-0 pion target by Kivel et al. (`hep-ph/0007315`, Eq. (4)) and for spin-1/2 twist-3 vector and axial-vector GPDs by Kivel & Polyakov (`hep-ph/0010150`) and Aslan et al. (`1802.06243`, Eqs. (61)–(66) and Appendix C, Eqs. (67)–(74)). Here we project those relations onto the canonical OAM and spin-orbit GTMD variables $(V, A, L_{\mathrm{can}}^q, L_{\mathrm{SO}}^q)$ as a compact four-equation `(EoM_V, EoM_A, LIR_V, LIR_A)` system generalizing the $\xi=0$ framework of Hatta & Yoshida (`1207.5332`) and Rajan, Engelhardt & Liuti (`1709.05770`), where `LIR_A` carries $+(1-\xi^2)\partial_\xi\tilde H - \xi^2\partial_\xi\tilde E$ from $z^\mu\frac{\partial\xi}{\partial z_i}\big|_{z=z^- n} = -\frac{\Delta^i}{2\bar P^+}$. We prove symbolically (`DIFF = 0`) that $V = H + E + G_2 + 2(1-\xi^2)G_4$ and $A = \xi(\tilde E+\tilde G_1) + \xi(\tilde H+\tilde G_2) + 2(1-\xi^2)\tilde G_3$ reduce Aslan et al. Appendix C identically to our $W_+^{\mathrm{WW}} = V^{\mathrm{WW}}+A^{\mathrm{WW}}$, `LIR_A`, and closed-form $L_{\mathrm{can}}^{q,\mathrm{WW}}(x,\xi)$, and show that the $x=\pm\xi$ discontinuities of individual twist-3 GPDs ($G_2^{\mathrm{WW}}$ jumps by `-1.9710` at $\xi=0.35$) cancel cleanly in $L_{\mathrm{can}}^{q,\mathrm{WW}}$ and $L_{\mathrm{SO}}^{q,\mathrm{WW}}$. We verify the quark system on exact massive Dirac spinors ($\xi=3/10$), closed-form Mellin moments $n=1\text{–}4$, continuity at $x=\pm\xi$, exact 1-loop QCD $x$-space matching (`DIFF_D = DIFF_E = 0`), and exact 1-loop scalar Yukawa matching (`DIFF_D = DIFF_E = 0` for all $\xi$ and $n=1\text{–}4$), and also formulate the spin-1 target analogue (`LIR_A` RHS $= \partial_\xi\tilde H_{\mathrm{eff}}$) needed for the $g\to q$ parton-target check.
   - **Non-forward genuine twist-3 quark & gluon distributions:** Shifted-denominator formulas for $L_{3+}(x,\xi)$, $L_{3q}(x,\xi)$, $L_{3q,\mathrm{SO}}(x,\xi)$, $L_{3g,S}(x,\xi)$, and $L_{3g,F}(x,\xi)$ satisfy the exact non-forward sum rules $\int_{-1}^1 dx\,(L_{3q}+L_{3g,S})=0$ (verified numerically to $3.2\times 10^{-10}$ analytically and $3.5\times 10^{-6}\text{–}3.2\times 10^{-5}$ on the evolved BMP09 lattice) and $\int_{-1}^1 dx\,L_{3g,F}(x,\xi)=0$ (requiring the shifted incoming gluon leg momentum $u_3 = x_1+\xi$ so that the BMP09 Jacobi symmetry $P_{23}F^+=-F^+$ cancels the integral identically; verified to $5.5\times 10^{-7}\text{–}1.6\times 10^{-5}$ before and after evolution at $\xi=0.3$).
   - **Gluon WW sector (complete non-forward spin-1/2 and spin-1 relations):** Verified all 8 exact free-gluon EoM/LIR identities, derived the exact non-forward spin-1/2 and spin-1 gluon WW solutions $L_+^{g,\mathrm{WW}}(x,\xi)$ including the off-light-cone $\partial_\xi\tilde H_g, \partial_\xi\tilde E_g$ terms, proved that $\mathcal{F}_{1,4}^{g,\mathrm{WW}}(x,\xi) = \frac{1}{2}[(x-\xi)L_+^{g,\mathrm{WW}}+(x+\xi)L_-^{g,\mathrm{WW}}] = x L_{\mathrm{can}}^{g,\mathrm{WW}} - \xi L_{\mathrm{SO}}^{g,\mathrm{WW}}$ is finite and continuous at $x=\pm\xi$ and reproduces our one-loop $q\to g$ and $g\to g$ parton-target coefficients with symbolic `DIFF = 0` in both DGLAP and ERBL for all $\xi$ (after including the $\bm{k}_\perp$-independent ERBL 4-gluon contact term in $H_{g/g}^E, \tilde H_{g/g}^E$), and verified fixed-$\xi$ $n=2,3$ moments to $3.1\times 10^{-14}$ and $1.9\times 10^{-13}$.

2. **Pillar 1B — One-Loop ($\mathcal{O}(\alpha_s)$) Parton-Target Coefficients and Hadron-Level Logarithmic Matching of $F_{1,4}^q$ and $F_{1,4}^g$ (All 4 Channels, All $\xi$):**
   - **On-shell parton-target logarithmic coefficients (all 4 channels $q\to q, g\to q, q\to g, g\to g$, DGLAP and ERBL):** Every partonic channel factorizes through the universal continuous factor
     $$\mathcal{K}(x,\xi) \equiv \frac{1-x}{1-\xi^2}\theta(x-\xi)\theta(1-x) + \frac{x+\xi}{2\xi(1+\xi)}\theta(\xi-|x|),$$
     which is continuous at $x=+\xi$ and vanishes linearly at $x=-\xi$ and $x=1$. We derive all four exact one-loop logarithmic coefficients $\mathcal{P}_{1,4}^{i/j}(x,\xi)$ and verify gauge invariance, continuity, Mellin moments, exact non-forward WW matching in all four channels (`DIFF = 0`, DGLAP & ERBL), $\xi\to 0$ limits matching Hatta–Yao (`1906.07744`, Eq. `(wa)`) with `DIFF = 0`, and total spin conservation $J_{q/q}+J_{g/q}=0$, $J_{\Sigma/g}+J_{g/g}=0$.
   - **Exact hadron-level one-loop logarithmic matching for BOTH quark ($\mathcal{L}_{\mathrm{can}}^q$) and gluon ($\mathcal{F}_{1,4}^g$) OAM GTMDs (all 4 channels, arbitrary $\xi\in(-1,1)$, DGLAP & ERBL):** Combining GTMD UV/rapidity RG invariance with our non-forward quark and gluon WW projections and the one-loop non-forward twist-2 GPD evolution kernels of Bertone et al. (`2311.13941`), we derive the explicit hadron-level small-$|\bm{b}|$ logarithmic matching onto all twist-2 quark and gluon GPDs ($H_j+E_j$, $\tilde H_j$, $\tilde E_j$, $\partial_\xi\tilde H_j$, $\partial_\xi\tilde E_j$ for $j=q,g$), plus the universal Sudakov/rapidity logarithms multiplying tree-level $L_{\mathrm{can}}^q, \mathcal{F}_{1,4}^g$ and the genuine twist-3 logarithms governed by BMP09 $\mathbb{H}^+$. Performing the intermediate $z$-integration analytically gives closed-form single-integral master kernels $\mathcal{M}_{qq,1}^\pm, \mathcal{N}_{qq}^\pm, \mathcal{M}_{qg,1}^{U,\pm}, \mathcal{M}_{qg,1}^{L,\pm}, \mathcal{N}_{qg}^{L,\pm}$ (quarks, $\mathcal{N}^+ = (x-\xi)\partial_\xi[\mathcal{M}_1^+/(x-\xi)]$) and $\mathcal{G}_{gq,1}^{U,+}, \mathcal{G}_{gq,1}^{L,+}, \mathcal{H}_{gq}^{L,+}, \mathcal{G}_{gg,1}^{U,+}, \mathcal{G}_{gg,1}^{L,+}, \mathcal{H}_{gg}^{L,+}$ (gluons, $\mathcal{H}^+ = (x-\xi)^2\partial_\xi[\mathcal{G}_1^+/(x-\xi)^2]$). All four channels match direct double-integral 4-GPD proton evolution at $\xi=0.35$ across DGLAP and ERBL (`<= 2.36e-7` $q\to q$, `<= 5.97e-8` $g\to q$, `<= 2.35e-10` $q\to g$, `<= 1.27e-5` $g\to g$), reduce symbolically (`DIFF = 0`) to exact forward DGLAP WW kernels as $\xi\to 0^+$ across all 18 kernel branches, satisfy the exact $\xi$-independent Ji–Tang–Hoodbhoy first-moment evolution (`<= 5.8e-14`) and forward gluon first-moment evolution (`2.73e-14`), and reduce symbolically (`DIFF = 0` in both DGLAP and ERBL) to all four on-shell parton-target coefficients $\mathcal{P}_{1,4}^{i/j}(x,\xi)$ (explicitly identifying the even-in-$\xi$ $\mathcal{O}(\xi^2)$ spin-1/2 vs spin-1 target difference).
   - **Finite $d=4-2\epsilon$ parton-target $\bm{b}$-space residuals ($\overline{\mathrm{MS}}$, all 4 channels):** We obtain the scheme-independent $q\to q$ parton-target coefficient
     $$\mathcal{C}_{1,4}^{q/q,[1]}(x,\xi,\bm{b};\mu) = C_F\,\mathcal{K}(x,\xi)\left[(1+x)\ln\frac{\mu^2\bm{b}^2}{b_0^2} + (1-x)\right] \quad \left(\times\frac{\alpha_s}{2\pi}\right),$$
     and prove $R_{1,4}^{q/q,[1]}(x,\xi)=(1-x)R_{q/q}^{U/U,[1]}(x,\xi)$, matching Bertone et al. (`JHEP05(2025)183`, `2502.07576`) Table 1 identically in both DGLAP and ERBL, together with $8\times 8$ and 5D $A^+=0$ extra-dimensional proofs showing $R_{1,4}^{q/g,\mathrm{HV}} = R_{1,4}^{g/q,\mathrm{HV}} = R_{1,4}^{g/g,\mathrm{HV}} = 0$, $R_{1,4}^{g/q,\mathrm{CDR}} = C_F\mathcal{K}(x,\xi)(x^2-\xi^2)$, and $R_{1,4}^{g/g,\mathrm{CDR}} = 2C_A\mathcal{K}(x,\xi)\frac{(1-x)(x^2-\xi^2)}{1-\xi^2}$. In ERBL ($|x|<\xi$), the Bessel integrand mass-squared $M_\alpha^2/\bm{\Delta}_T^2 > 0$ has no pinch singularity ($I_E$ agrees with quadrature to $4.4\times 10^{-16}$), whereas $F_{1,4}^{g/q}$ and $F_{1,4}^{g/g}$ are nonzero at $x=+\xi$, generating genuine T-odd gluon-pole terms $\propto is\pi\delta(x\mp\xi)$ in $L_{\mathrm{can}}^g$.

3. **Pillar 2 — Non-Forward One-Loop Twist-3 Evolution Solver (BMP09 $\mathbb{H}^+$ on the shifted hexagon $u_1+u_2+u_3=2\xi$):**
   - We construct a vectorized slice-matrix solver ([evolve_t3_nonforward.py](file://evolve_t3_nonforward.py)) implementing the full flavor-singlet ($2\times 2$ coupled $S^+,F^+$) and flavor-nonsinglet one-loop BMP09 evolution operator $\mathbb{H}^+$, fixing BMP09 Eq. (52) ($\alpha_s/(4\pi)\to\alpha_s/(2\pi)$), Pirnay's `fffkernels.h` extra $N_c$ factor on $b_0$, Pirnay's `t3evol.cpp:394` missing `Fplus_initial = Fplus_final;` update (quantified explicitly), analytic boundary tails $-\ln(1-u/u_{\mathrm{bnd}})$, and exact continuous zero-coordinate limits (**0/88 mismatches** across all 11 kernels).
   - All 13 BMP09 dual/moment eigenvalues at $\xi=0.0$ and $\xi=0.3$ match exact values to $0.000\%\text{–}0.315\%$ at $N_x=81$; off-diagonal $V_{13}^\pm$ moments and $W^\pm$ antisymmetries match exact values to $\sim 10^{-12}$ and $0$.
   - At $\xi=0$, we reproduce Hatta–Yao (`1906.07744`) Table 1 with $10\text{–}30\times$ smaller sum-rule residuals ($6.3\times 10^{-6}\text{–}3.2\times 10^{-5}$ at $N_x=121$, converging cleanly as $\mathcal{O}(\Delta x^2)$).
   - We evolve non-forward IC 1, 2, 3 at $\xi \in \{0.0, 0.1, 0.3, 0.5\}$ for both $1\to 10\text{ GeV}^2$ ($n_f=n'_f=3$) and $2\to 12\text{ GeV}^2$ ($n_f=n'_f=4$, singlet and nonsinglet, with effective exponent $\gamma(\xi,\mu^2)$), and demonstrate that the integrated T-odd gluon pole $\int dx\,S^+(x,x,\xi;\mu^2)$ stays identically zero at $\xi=0$ ($\sim 10^{-18}$) by $PT$ symmetry while turning on dynamically for $\xi\neq 0$ (e.g., $+6.68\times 10^{-3}$ for IC 1 at $\xi=0.3$).

**Verification status:** Both scripts run single-threaded (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`), use $<1\text{ GB}$ RAM, and reproduce [matching_and_ww_results.json](file://matching_and_ww_results.json) (88.1 s) and [evolution_results.json](file://evolution_results.json) (~244 s) cleanly.

---

## 1. Conventions and Relation to Prior Literature

### 1.1 Metric, Levi-Civita, Dirac, and Kinematic Conventions

- Metric: $\eta_{\mu\nu} = \mathrm{diag}(+1,-1,-1,-1)$; light-cone components $v^\pm = (v^0 \pm v^3)/\sqrt{2}$, $a\cdot b = a^+b^- + a^-b^+ - \bm{a}_\perp\cdot\bm{b}_\perp$.
- Levi-Civita: $\epsilon^{0123} = +1$, $\epsilon^{+-12} = -1$, $\epsilon_T^{12} = +1$ (equivalently $\epsilon_T^{ij} = -\epsilon^{+-ij}$); Dirac matrix $\gamma_5 = -i\gamma^0\gamma^1\gamma^2\gamma^3$ (matching Hatta & Yoshida `1207.5332` and Hatta & Yao `1906.07744`, opposite in $\gamma_5$ and $\epsilon_{0123}$ to BMP09 `0909.3410` as noted in HY19 Footnote 2, and opposite in $\gamma_5$ to Aslan et al. `1802.06243`, accounted for explicitly in Section 2.3).
- Kinematics: $\bar P = \frac{1}{2}(P'+P)$, $\Delta = P'-P$, $\Delta^+ = -2\xi\bar P^+$, $P^+ = (1+\xi)\bar P^+$, $P'^+ = (1-\xi)\bar P^+$, $\xi = -\frac{\Delta\cdot z}{2\bar P\cdot z}$ on the light cone $z = z^- n$ ($n^\mu = \delta^\mu_-$). At $\bm{\Delta}_\perp^2 \to 0$, $t = \Delta^2 = -4\xi^2 M^2/(1-\xi^2)$ and $\bar m^2 = M^2 - t/4 = M^2/(1-\xi^2)$.
- Staple-like Wilson line: future/past-pointing $\mathcal{W}_s$ with $s = +1$ (SIDIS / $+\infty$) or $s = -1$ (DY / $-\infty$); eikonal denominator $k^+ + is\delta$ (or $1-\kappa y + is\delta$ with $\kappa = \xi/x$ in Bertone et al. `2502.07576`).
- Color factors: $C_F = (N_c^2-1)/(2N_c) = 4/3$, $C_A = N_c = 3$, $T_R = 1/2$, $b_0 = \frac{11}{3}N_c - \frac{2}{3}n_f$.
- Evolution-time conventions: BMP09 / Pirnay `1307.1272` use
  $$t_P(\mu_0,\mu) = \frac{1}{b_0}\ln\frac{\alpha_s(\mu_0^2)}{\alpha_s(\mu^2)} = \frac{1}{b_0}\ln\frac{\ln(\mu^2/\Lambda_{\mathrm{QCD}}^2)}{\ln(\mu_0^2/\Lambda_{\mathrm{QCD}}^2)}, \qquad \frac{\partial}{\partial t_P}\begin{pmatrix}\mathfrak{S}^+\\ \mathfrak{F}^+\end{pmatrix} = -\mathbb{H}^+\begin{pmatrix}\mathfrak{S}^+\\ \mathfrak{F}^+\end{pmatrix},$$
  whereas HY19 Eq. `(t)` defines $t_{\mathrm{HY}} = 2t_P$, so $\partial/\partial t_{\mathrm{HY}} = -\frac{1}{2}\mathbb{H}^+$.
- BMP09 shifted momentum fractions (for $\tilde x_1 + \tilde x_2 + \tilde x_3 = 2\xi$, $-(1-\xi)\le \tilde x_k \le 1+\xi$):
  $$u_1 \equiv \tilde x_1 = \xi - x_2, \qquad u_2 \equiv \tilde x_2 = x_2 - x_1, \qquad u_3 \equiv \tilde x_3 = x_1 + \xi.$$
  Here $x_1 = u_3-\xi \in [-1,1]$ and $x_2 = \xi-u_1 \in [-1,1]$, so the outgoing leg carries momentum $-u_1\bar P^+ = (x_2-\xi)\bar P^+$, the emitted gluon carries $u_2\bar P^+ = (x_2-x_1)\bar P^+$, and the incoming leg carries $u_3\bar P^+ = (x_1+\xi)\bar P^+$.
- Spinor normalization: $\bar u'(p')\gamma^+ u(p) = 2\bar P^+\sqrt{1-\xi^2}$, $\bar u'(p')\gamma^+\gamma_5 u(p) = 2\lambda\bar P^+\sqrt{1-\xi^2}$, $\bar u'(p')\gamma_5 u(p) = 2\lambda m\xi/\sqrt{1-\xi^2}$ (at $\bm{\Delta}_\perp\to 0$ linear order).
- Canonical OAM GTMD relation: $L_{\mathrm{can}}^q(x,\xi;s) = -\int d^2\bm{k}_\perp\,\frac{\bm{k}_\perp^2}{M^2}F_{1,4}^q(x,\xi,\bm{k}_\perp,\bm{\Delta}_\perp=0;s)$ (and analogously for gluons in Diehl's $H_g(x,0)=xG(x)$, $\tilde H_g(x,0)=x\Delta G(x)$ normalization, with $H_g(-x,\xi)=+H_g(x,\xi)$ and $\tilde H_g(-x,\xi)=-\tilde H_g(x,\xi)$), where the $\mathcal{O}(\bm{\Delta}_\perp)$ part of the $\gamma^+$ GTMD correlator defines $F_{1,4}^q$ via $\frac{i\epsilon_T^{ij} k_\perp^i \Delta_\perp^j}{M^2}F_{1,4}^q$. In impact-parameter ($\bm{b}$) space, defining $\tilde F_{1,4}^i(x,\xi,\bm{b};\mu,\zeta) = \int d^2\bm{k}_\perp\,e^{-i\bm{k}_\perp\cdot\bm{b}}F_{1,4}^i(x,\xi,\bm{k}_\perp,\bm{\Delta}_\perp=0;\mu,\zeta)$ and
  $$\mathcal{L}_{\mathrm{can}}^i(x,\xi,\bm{b};\mu,\zeta) \equiv \frac{4}{M^2}\frac{\partial}{\partial\bm{b}^2}\tilde F_{1,4}^i(x,\xi,\bm{b};\mu,\zeta) = -\int d^2\bm{k}_\perp\,\frac{2|\bm{k}_\perp|}{M^2|\bm{b}|}J_1(|\bm{k}_\perp||\bm{b}|)\,F_{1,4}^i(x,\xi,\bm{k}_\perp,\bm{\Delta}_\perp=0;\mu,\zeta),$$
  the tree-level small-$|\bm{b}|$ limit is directly $\mathcal{L}_{\mathrm{can}}^{i,[0]}(x,\xi,\bm{b};\mu) = L_{\mathrm{can}}^i(x,\xi;\mu)$. (In Bertone et al. `2502.07576` Eq. `(eq:ParemtrizationUnpolGTMD)`, the twist-2 matching of $S_{1,1b}^{0;+;q}$ is proportional to $(\bm{b}\cdot\bm{\Delta}_T)/(M|\bm{b}|)$ and drops out of the $\bm{\Delta}_T^2\to 0$ OAM projection, whereas the twist-3 OAM term enters at $\mathcal{O}(|\bm{b}|)$ as $S_{1,1b}^{0;+;q} \supset \frac{1}{2}M|\bm{b}|\,\mathcal{L}_{\mathrm{can}}^q$.)

### 1.2 Relationship to Prior Literature (Opened Sources Only)

- **Kivel, Polyakov, Schäfer & Teryaev `hep-ph/0007315`** (*PLB* 497, 73 (2001)): derives non-forward Wandzura–Wilczek relations for spin-0 (pion) twist-3 GPDs ($H_3^{\mathrm{WW}}$ in Eq. (4) and $H_A^{\mathrm{WW}}$ in Eq. (13)) from Balitsky–Braun string-operator identities (building on Belitsky & Müller `hep-ph/0007031`), already containing explicit skewness derivatives $\partial_\xi$ and demonstrating $x=\pm\xi$ discontinuities of individual twist-3 GPDs.
- **Kivel & Polyakov `hep-ph/0010150`** (*NPB* 600, 334 (2001)): extends the operator WW relations with $\mathcal{D}_{u,\xi} = u\partial_u + \xi\partial_\xi$ to the spin-1/2 nucleon vector and axial-vector twist-3 correlators.
- **Aslan, Burkardt, Lorcé, Metz & Pasquini `1802.06243`** (*PRD* 98, 014038 (2018)): tabulates the complete WW approximation with $\mathcal{D}_{u,\xi} = u\partial_u + \xi\partial_\xi$ for all eight spin-1/2 twist-3 vector and axial-vector GPDs ($G_{1\text{–}4}^{\mathrm{WW}}, \tilde G_{1\text{–}4}^{\mathrm{WW}}$ in Eqs. (61)–(66) and Appendix C, Eqs. (67)–(74)), proves all eight are discontinuous at $x=\pm\xi$ (and in the quark-target model), and shows how discontinuities cancel in DVCS combinations.
- **BMP09** (Braun, Manashov & Pirnay, `0909.3410`, *PRD* 80, 114002; Erratum *PRD* 86, 119902): derives the one-loop renormalization Hamiltonian $\mathbb{H}^+$ for chiral-even three-parton twist-3 light-ray operators (Eqs. `(HNS)`, `(HFF)`, `(Off)`, `(matrix)`, App. A) and the forward gluon-pole limit (Eq. `(KQe)`). Its Eq. `(52)` contains the typo $\alpha_s/(4\pi)\to\alpha_s/(2\pi)$ noted in HY19 Footnote 5.
- **Pirnay `1307.1272`** (`t3evol` C++ code): implements BMP09 $\mathbb{H}^+$ numerically at $\xi=0$. Beyond the three typos listed in HY19 Footnote 5 (including the extra `Nc` multiplying `beta0(nf)` in `fffkernels.h` lines 65, 90, 117, 142 and `F+_initial.txt` on line 347 of `t3evol.cpp`), we identify a fourth bug: `t3evol.cpp:394` omits `Fplus_initial = Fplus_final;` inside the outer `j` loop. Quantified at $N_x=81$, $\xi=0$, $1\to 10\text{ GeV}^2$, $n'_f=2$, this shifts $L_{\mathrm{pot}}(10)$ by $-0.00072$ (IC 1: `0.16713 -> 0.16641`), $-0.00059$ (IC 2: `0.08169 -> 0.08109`), and $-0.00019$ (IC 3: `0.03382 -> 0.03363`).
- **Hatta & Yoshida `1207.5332`** (*JHEP* 10 (2012) 080): derives the forward ($\Delta^+=0$) twist-3 canonical OAM decomposition into WW and $q\bar qg$/$ggg$ parts and the sum rule $\int_0^1 dx\,(L_{3q}+L_{3g})=0$.
- **Hatta & Yao `1906.07744`** (*PLB* 798, 134941): solves the forward ($\xi=0$) one-loop twist-3 evolution of $L_{3q,3g}(x)$ and $L_{\mathrm{pot}}(\mu^2)$ using `t3evol` (with $N_x=2001$, $\Delta t=0.001$, $n'_f=2$ fixed in the kernels and $n_f=3$ or $4$ in the running coupling).
- **Rajan, Engelhardt & Liuti `1709.05770`**: derives LIR/EoM relations between twist-3 GPDs and $k_T$-moments of twist-2 GTMDs at $\Delta^+=0$ (forward skewness).
- **Echevarria et al. `1602.06953`**: establishes the proper TMD/GTMD definition and Collins-Soper rapidity/UV evolution of leading-twist GTMDs (no twist-3 matching).
- **Rodini & Vladimirov `2204.03856`**: studies definition and evolution of twist-3 TMDs (not non-forward GTMDs).
- **Bertone, del Castillo, Echevarria, del Río & Rodini `2311.13941`** (*PRD* 109, 034023 (2024)): derives and validates the complete one-loop twist-2 non-forward GPD evolution kernels $\mathcal{P}_{i/j}^{[\Gamma],[0]}(y,\kappa)$ across DGLAP and ERBL (used directly in Section 3.2 to construct the hadron-level logarithmic matching of $\mathcal{L}_{\mathrm{can}}^q$).
- **Bertone, Echevarria, del Río & Rodini `2502.07576`** (*JHEP* 05 (2025) 183): computes one-loop matching of all leading-twist (twist-2) GTMDs onto twist-2 GPDs across DGLAP and ERBL, including the non-forward UV/rapidity factor $\ln|1-\kappa^2|-is\pi\theta(|\kappa|-1)$, the $is\delta$ prescription, and Table 1 residuals $r_{i/j}^{Y/\Gamma,[1]}(y,\kappa)$ (does not include $F_{1,4}$ twist-3 matching onto $q\bar qg$/$ggg$ GPDs).
- **Hatta `2607.20761`**: review chapter surveying the proton spin decomposition, gauge-invariant OAM, and open challenges in GTMD evolution.

---

## 2. Pillar 1A: Exact Non-Forward Canonical OAM Decomposition

### 2.1 Four-Equation Quark System and the $\partial_\xi$ Term in `LIR_A`

Define the helicity-odd vector and axial twist-3 GPD combinations $V(x,\xi)$, $A(x,\xi)$ (from $\langle P'|\bar\psi\gamma^i\psi|P\rangle$ and $\langle P'|\bar\psi\gamma^i\gamma_5\psi|P\rangle$ linear in $\bm{\Delta}_\perp$ for $\lambda'=\lambda$, explicitly identified in terms of standard twist-3 GPDs in Section 2.3), the effective twist-2 axial GPD
$$\tilde H_{\mathrm{eff}}(x,\xi) \equiv (1-\xi^2)\tilde H(x,\xi) - \xi^2\tilde E(x,\xi),$$
and the canonical quark OAM and spin-orbit distributions $L_{\mathrm{can}}^q(x,\xi)$, $L_{\mathrm{SO}}^q(x,\xi)$.

**Origin of the $\partial_\xi$ term in the off-light-cone LIR derivation:** In the off-light-cone covariant parameterization of the axial bilocal correlator,
$$z_\mu\langle P'|\bar\psi(-z/2)\gamma^\mu\gamma_5\psi(z/2)|P\rangle = \int_{-1}^1 dx\,e^{-ix\bar P\cdot z}\left[\tilde H(x,\xi)\,\bar u'\not{z}\gamma_5 u + \tilde E(x,\xi)\,\frac{\Delta\cdot z}{2m}\bar u'\gamma_5 u\right] + \mathcal{O}(z^2),$$
the off-light-cone skewness variable $\xi = -\frac{\Delta\cdot z}{2\bar P\cdot z}$ carries explicit $z_i$-dependence:
$$z^\mu \frac{\partial\xi}{\partial z_i}\bigg|_{z=z^- n} = -\frac{\Delta^i}{2\bar P^+}.$$
When taking $\partial/\partial z_i$ and setting $z=z^- n$, the chain rule acts on $\tilde H(x,\xi)$ and $\tilde E(x,\xi)$ inside the axial correlator (producing an $\mathcal{O}(\Delta^i)$ term proportional to $\lambda$). In the spin-1/2 target normalization ($\bar u'\gamma^+\gamma_5 u = 2\lambda\bar P^+\sqrt{1-\xi^2}$), this produces:
$$\sqrt{1-\xi^2}\,\frac{\partial}{\partial\xi}\!\left(\sqrt{1-\xi^2}\,\tilde H\right) - \xi\tilde E - \xi^2\partial_\xi\tilde E = -\xi(\tilde H+\tilde E) + (1-\xi^2)\partial_\xi\tilde H - \xi^2\partial_\xi\tilde E.$$
By contrast, the vector correlator is helicity-even at $\mathcal{O}(\Delta^0)$ and contributes no $\partial_\xi$ term to the helicity-odd `LIR_V`. Thus the **exact non-forward four-equation quark system** for arbitrary $\xi\in(-1,1)$ is:
$$\begin{aligned}
\mathrm{EoM}_V:\quad & xV - \xi A = \tilde H_{\mathrm{eff}} + L_{\mathrm{can}}^q + T_V^{(3)}, \\
\mathrm{EoM}_A:\quad & xA - \xi V = L_{\mathrm{SO}}^q + T_A^{(3)}, \\
\mathrm{LIR}_V:\quad & xV' - \xi A' = \tilde H_{\mathrm{eff}}' - (H+E) + F_V^{(3)}, \\
\mathrm{LIR}_A:\quad & xA' - \xi V' = -\xi(\tilde H+\tilde E) + (1-\xi^2)\partial_\xi\tilde H - \xi^2\partial_\xi\tilde E + F_A^{(3)}.
\end{aligned}$$
Here primes denote $\partial/\partial x$, and $T_{V,A}^{(3)}$, $F_{V,A}^{(3)}$ are the $q\bar q g$ correlator integrals
$$T_V^{(3)}(x,\xi) = \int_{-1}^1 dx_2\,\mathcal{P}\frac{\Phi_a(x,x_2,\xi)+\tilde\Phi_s(x,x_2,\xi)}{x-x_2}, \qquad T_A^{(3)}(x,\xi) = \int_{-1}^1 dx_2\,\mathcal{P}\frac{\Phi_s(x,x_2,\xi)+\tilde\Phi_a(x,x_2,\xi)}{x-x_2},$$
$$F_V^{(3)}(x,\xi) = \int_{-1}^1 dx_2\,\mathcal{P}\frac{(\partial_1-\partial_2)\Phi_a+(\partial_1+\partial_2)\tilde\Phi_s}{x-x_2}, \qquad F_A^{(3)}(x,\xi) = \int_{-1}^1 dx_2\,\mathcal{P}\frac{(\partial_1+\partial_2)\Phi_s+(\partial_1-\partial_2)\tilde\Phi_a}{x-x_2},$$
with $\Phi_{s,a}(x_1,x_2,\xi)=\frac{1}{2}[\Phi_F(x_1,x_2,\xi)\pm\Phi_F(x_2,x_1,\xi)]$ and similarly for $\tilde\Phi_{s,a}$.

**Spin-1 target analogue (for on-shell $g\to q$ checks):** For a spin-1 target with helicity-conserving polarizations $e_1^*=e_2$ ($A_g(0)=B_g(0)=1$, no $\sqrt{1-\xi^2}$ Dirac spinor factor), `LIR_V` has RHS $\tilde H_{\mathrm{eff}}'-2H$ and `LIR_A` has RHS $\partial_\xi\tilde H_{\mathrm{eff}} = -2\xi\tilde H + (1-\xi^2)\partial_\xi\tilde H$.

### 2.2 Closed-Form Non-Forward Quark WW Solution and Exact Mellin Moments

Adding and subtracting the EoM and LIR pairs decouples $W_\pm = V\pm A$ and $L_\pm = L_{\mathrm{can}}^q \pm L_{\mathrm{SO}}^q$:
$$(x\mp\xi)W_\pm = \tilde H_{\mathrm{eff}} + L_\pm + T_\pm^{(3)}, \qquad (x\mp\xi)W_\pm' = \tilde H_{\mathrm{eff}}' - S_\pm + F_\pm^{(3)},$$
where $S_+(x,\xi) = H+E + \xi(\tilde H+\tilde E) - (1-\xi^2)\partial_\xi\tilde H + \xi^2\partial_\xi\tilde E$ and $S_-(x,\xi)=S_+(x,-\xi)$. Integrating from $x$ to $\mathrm{sgn}(x-\xi)$ (boundary condition $W_+(\pm 1)=0$) and integrating $\tilde H_{\mathrm{eff}}'$ by parts cancels $\tilde H_{\mathrm{eff}}(x,\xi)$ identically:
$$L_+^{q,\mathrm{WW}}(x,\xi) = (x-\xi)\int_x^{\mathrm{sgn}(x-\xi)} dz\left[\frac{H+E+\xi(\tilde H+\tilde E)-(1-\xi^2)\partial_\xi\tilde H+\xi^2\partial_\xi\tilde E}{z-\xi} - \frac{\tilde H_{\mathrm{eff}}}{(z-\xi)^2}\right],$$
with $L_-^{q,\mathrm{WW}}(x,\xi) = L_+^{q,\mathrm{WW}}(x,-\xi)$, $L_{\mathrm{can}}^{q,\mathrm{WW}}=\frac{1}{2}(L_+ + L_-)$, and $L_{\mathrm{SO}}^{q,\mathrm{WW}}=\frac{1}{2}(L_+ - L_-)$.

At $x\to\xi^\pm$, both branches share the exact finite limit $\lim_{x\to\xi^\pm}L_+^{q,\mathrm{WW}}(x,\xi) = -\tilde H_{\mathrm{eff}}(\xi,\xi)$ (verified symbolically in [verify_matching_and_ww.py](file://verify_matching_and_ww.py) with polynomial $\xi$-dependent GPDs: both sides equal `-16735901/40000000`).

Exact Mellin moments $L_{\mathrm{can},n}^{q,\mathrm{WW}} = \int_{-1}^1 dx\,x^{n-1}L_{\mathrm{can}}^{q,\mathrm{WW}}(x,\xi)$ (writing $m_{Xk} \equiv \int_{-1}^1 dx\,x^k X$ and $m'_{Xk} \equiv \partial_\xi m_{Xk}$, with $m'_{\tilde H0}=m'_{\tilde E0}=0$ by Lorentz-invariant polynomiality of $g_A(t)$ and $G_P(t)$):
- $n=1$: $\displaystyle L_{\mathrm{can},1}^{q,\mathrm{WW}} = \frac{1}{2}(m_{H1} - m_{\tilde H0}) = J_q(t) - \frac{1}{2}g_A^q(t)$ (**strictly $\xi$-independent**).
- $n=2$: $\displaystyle L_{\mathrm{can},2}^{q,\mathrm{WW}} = \frac{1}{6}\left[2m_{H2}-2m_{\tilde H1}-\xi^2(m_{H0}-m_{\tilde H1}-m_{\tilde E1}) + \xi(1-\xi^2)m'_{\tilde H1} - \xi^3 m'_{\tilde E1}\right]$ (under exact polynomiality $m'_{\tilde H1}=m'_{\tilde E1}=0$, so the $\partial_\xi$ terms first enter at $n=3$).
- $n=3$: $\displaystyle L_{\mathrm{can},3}^{q,\mathrm{WW}} = \frac{1}{12}\left[3m_{H3}-3m_{\tilde H2}+\xi^2(2m_{\tilde H2}+2m_{\tilde E2}-m_{H1}-m_{\tilde H0}) + \xi(1-\xi^2)m'_{\tilde H2} - \xi^3 m'_{\tilde E2}\right]$.
- $n=4$: $\displaystyle L_{\mathrm{can},4}^{q,\mathrm{WW}} = \frac{1}{20}\Big[4m_{H4}-4m_{\tilde H3}-\xi^2(m_{H2}-3m_{\tilde H3}-3m_{\tilde E3}+2m_{\tilde H1}) - \xi^4(m_{H0}-m_{\tilde H1}-m_{\tilde E1}) + \xi(1-\xi^2)m'_{\tilde H3}-\xi^3 m'_{\tilde E3} + \xi^3(1-\xi^2)m'_{\tilde H1}-\xi^5 m'_{\tilde E1}\Big]$.

(Full symbolic output including explicit $m'_{\tilde H0}, m'_{\tilde E0}$ terms is recorded in `matching_and_ww_results.json`.)

**Checks passed (in `verify_matching_and_ww.py`):**
- Massive Dirac quark ($m=2/5$, $\xi=3/10$, exact rational spinors): $\mathrm{EoM}_V$ and $\mathrm{EoM}_A$ vanish identically (`0`); covariant coefficients of $\tilde H$ and $\tilde E$ equal `91/100` ($1-\xi^2$) and `-9/100` ($-\xi^2$) identically.
- One-loop scalar Yukawa ($q\to q+\phi$, no gluons, so $T^{(3)}\equiv F^{(3)}\equiv 0$ identically; chirality flips at the vertex so $\tilde H_Y = -H_Y = -\frac{1}{2}\mathcal{K}(x,\xi)$, $F_{1,4}^Y = +\frac{1}{2}(1-x)\mathcal{K}(x,\xi)$): exact symbolic `DIFF = 0` for moments $n=1,2,3,4$ AND in $x$-space for both DGLAP and ERBL across all $\xi$.

### 2.3 Comparison with Earlier Non-Forward Wandzura–Wilczek Relations (Kivel et al. 2000; Aslan et al. 2018)

The appearance of skewness derivatives $\partial_\xi$ in non-forward Wandzura–Wilczek relations is **not** new to this work:
- For a spin-0 (pion) target, Kivel, Polyakov, Schäfer & Teryaev (`hep-ph/0007315`, Eq. (4) for $H_3^{\mathrm{WW}}$ and Eq. (13) for $H_A^{\mathrm{WW}}$, derived from Balitsky–Braun string-operator identities and building on Belitsky & Müller `hep-ph/0007031`) already obtained explicit $\partial_\xi H_1$ terms and the homogeneity operator $\mathcal{D}_{u,\xi} = u\partial_u + \xi\partial_\xi$ from the same off-light-cone coordinate derivative $\partial/\partial x_\mu$ acting on $\xi = -\Delta\cdot x/(2P\cdot x)$ (the underlying $\mathcal{D}_{u,\xi}$ IBP identity $\partial_u[\frac{u H_1}{u-\xi}] = \frac{u H_1'}{u-\xi} - \frac{\xi H_1}{(u-\xi)^2}$ is checked directly to `0` in `verify_matching_and_ww.py`).
- For a spin-1/2 nucleon target, Kivel & Polyakov (`hep-ph/0010150`) derived the operator-level WW correlators $F_{WW}^\mu, \widetilde{F}_{WW}^\mu$, and Aslan, Burkardt, Lorcé, Metz & Pasquini (`1802.06243`, Eqs. (61)–(66) and Appendix C, Eqs. (67)–(74)) tabulated the complete WW expressions involving $\mathcal{D}_{u,\xi} = u\partial_u + \xi\partial_\xi$ for all eight twist-3 vector and axial-vector GPDs ($G_{1\text{–}4}^{\mathrm{WW}}, \tilde G_{1\text{–}4}^{\mathrm{WW}}$).

**Exact equivalence with Aslan et al. (`1802.06243`):** Taking the helicity-odd ($\lambda'=\lambda$, $\frac{1}{2}[\lambda=+1 - \lambda=-1]$) linear-in-$\bm{\Delta}_\perp$ projection of the Kiptily–Polyakov / Aslan et al. vector and axial-vector GPD parameterizations (`1802.06243`, Eqs. (13)–(14), verified symbolically on exact massive Dirac spinors in `verify_matching_and_ww.py` with their $\gamma_5^{\mathrm{BD}} = +i\gamma^0\gamma^1\gamma^2\gamma^3 = -\gamma_5$ and $\varepsilon_\perp^{12}=+1$, including Aslan Eq. (46) `dirac_1a_check = 0`), our $V(x,\xi)$ and $A(x,\xi)$ are identified **uniquely** as the linear combinations (at $\bm{\Delta}_\perp^2\to 0$, where $t/(4m^2)=-\xi^2/(1-\xi^2)$ and $\bar m^2/m^2 = 1/(1-\xi^2)$):
$$V(x,\xi) = H + E + G_2 + 2(1-\xi^2)G_4, \qquad A(x,\xi) = \xi(\tilde E + \tilde G_1) + \xi(\tilde H + \tilde G_2) + 2(1-\xi^2)\tilde G_3.$$
Substituting Aslan et al. Appendix C (`1802.06243`, Eqs. (61)–(64), or equivalently Eqs. (68)–(74) for $G_2^{\mathrm{WW}}, G_4^{\mathrm{WW}}, \tilde G_1^{\mathrm{WW}}, \tilde G_2^{\mathrm{WW}}, \tilde G_3^{\mathrm{WW}}$; both agree with `DIFF = 0`) into $W_+^{\mathrm{WW}} = V^{\mathrm{WW}} + A^{\mathrm{WW}}$ yields (using $W_+ + W_- = \frac{1}{u-\xi}[\theta(x>\xi)\theta(u>x) - \theta(x<\xi)\theta(u<x)]$):
$$W_+^{\mathrm{WW}}(x,\xi) = \xi\tilde E(x,\xi) - \frac{1-\xi^2}{\xi}\tilde H(x,\xi) + \int_x^{\mathrm{sgn}(x-\xi)} \frac{du}{u-\xi}\left[H + E + \xi\tilde H + \mathcal{D}_{u,\xi}(\xi\tilde E) - \frac{1-\xi^2}{\xi}\mathcal{D}_{u,\xi}(\tilde H)\right].$$
Integrating the $u\partial_u\tilde H$ and $u\partial_u\tilde E$ terms by parts via $\int_x^{\mathrm{sgn}(x-\xi)} \frac{u\,f'(u)}{u-\xi}\,du = -\frac{x}{x-\xi}f(x) + \xi\int_x^{\mathrm{sgn}(x-\xi)} \frac{f(u)}{(u-\xi)^2}\,du$ converts the local term identically into $+\frac{\tilde H_{\mathrm{eff}}(x,\xi)}{x-\xi}$ (`diff_local = 0`) and converts the $1/(u-\xi)$ and $1/(u-\xi)^2$ integrands identically into $S_+(u,\xi)$ and $-\tilde H_{\mathrm{eff}}(u,\xi)$ (`diff_inv1 = 0`, `diff_inv2 = 0` symbolically in `verify_matching_and_ww.py`). Multiplying by $(x-\xi)$ and subtracting $\tilde H_{\mathrm{eff}}$ reproduces our $L_+^{q,\mathrm{WW}}(x,\xi)$ and, upon differentiating with respect to $x$, our `LIR_V` and `LIR_A` (including $+(1-\xi^2)\partial_\xi\tilde H - \xi^2\partial_\xi\tilde E$) identically.

Two physical consequences follow directly from this mapping:
1. **$\xi\to 0$ kinetic vs canonical OAM projection:** In the forward limit, $G_2^{\mathrm{WW}}(x,0) = -(H+E)(x) + \int_x^1\frac{du}{u}(H+E) + \int_x^1\frac{du}{u^2}\tilde H$ satisfies $-\int_{-1}^1 dx\,x\,G_2(x,0) = L_{\mathrm{kin}}^q$ (`1802.06243`, Eq. (1)), whereas $2G_4^{\mathrm{WW}}(x,0) = \frac{\tilde H(x)}{x} - 2\int_x^1\frac{du}{u^2}\tilde H$ has vanishing second moment $\int_0^1 dx\,x\,G_4^{\mathrm{WW}}(x,0) = 0$ (`0` symbolically) yet flips the sign of $\int\frac{du}{u^2}\tilde H$ inside $V = H+E+G_2+2G_4$ so that $x V^{\mathrm{WW}}(x,0) - \tilde H(x) = L_{\mathrm{can}}^{q,\mathrm{WW}}(x,0)$ (`DIFF = 0`).
2. **Cancellation of $x=\pm\xi$ discontinuities in canonical OAM:** As shown by Kivel et al. (`hep-ph/0007315`) and Aslan et al. (`1802.06243`), all eight individual twist-3 GPDs $G_{1\text{–}4}^{\mathrm{WW}}, \tilde G_{1\text{–}4}^{\mathrm{WW}}$ are discontinuous at $x=\pm\xi$ (e.g., for our test model at $\xi=0.35$, $G_2^{\mathrm{WW}}$ jumps by `-1.971018` at $x=+\xi$). In the canonical OAM projection $L_+^{q,\mathrm{WW}} = (x-\xi)W_+^{\mathrm{WW}} - \tilde H_{\mathrm{eff}}$, however, $W_+ + W_-$ has no cut at $x=-\xi$ while the prefactor $(x-\xi)$ cancels the jump at $x=+\xi$, leaving the exact continuous limit $-\tilde H_{\mathrm{eff}}(\xi,\xi)$ from both sides. Consequently, both $L_{\mathrm{can}}^{q,\mathrm{WW}}(x,\xi)$ and $L_{\mathrm{SO}}^{q,\mathrm{WW}}(x,\xi)$ are **continuous at both $x=+\xi$ and $x=-\xi$** (zero jump).

**Scope of novelty in Pillar 1A:** What is new here is not the existence of $\partial_\xi$ terms in non-forward WW relations (already in `hep-ph/0007315`, `hep-ph/0010150`, and `1802.06243`), but specifically (i) casting their helicity-odd canonical OAM projection as the compact `(EoM_V, EoM_A, LIR_V, LIR_A)` GTMD system generalizing `1207.5332` and `1709.05770` to $\xi\neq 0$, (ii) deriving the resulting continuous closed-form $L_{\mathrm{can}}^{q,\mathrm{WW}}(x,\xi)$, its $n=1\text{–}4$ Mellin moments, and the spin-1 target analogue for $g\to q$, and (iii) combining it with the non-forward genuine twist-3 ($L_{3q}, L_{3q,\mathrm{SO}}, L_{3g,S}, L_{3g,F}$) decomposition, shifted sum rules, and one-loop hadron-level matching of Section 3.2.

### 2.4 Non-Forward Genuine Twist-3 Quark Part, T-Odd Gluon Pole, and Gluon System

Defining $S^+(x_1,x_2,\xi) \equiv \Phi_F(x_1,x_2,\xi) + \tilde\Phi_F(x_1,x_2,\xi)$ (which satisfies the $C$+$PT$ constraint $S^+(-x_1,-x_2,-\xi)=-S^+(x_1,x_2,\xi)$ and reduces to HY19 Eq. `(im1)` at $\xi=0$), IBP on $L_{3+}(x,\xi) = -(x-\xi)\int_x^{\mathrm{sgn}(x-\xi)} dy\,F_+^{(3)}(y)/(y-\xi) - T_+^{(3)}(x)$ cancels the boundary term $-T_+^{(3)}(x)$ identically and yields:
$$L_{3+}(x,\xi) = -(x-\xi)\int_x^{\mathrm{sgn}(x-\xi)} dx_1 \int_{-1}^1 dx_2\left[\frac{S^+(x_1,x_2,\xi)}{(x_1-\xi)^2(x_1-x_2)} + \frac{S^+(x_1,x_2,\xi)-S^+(x_2,x_1,\xi)}{(x_1-\xi)(x_1-x_2)^2}\right],$$
with $L_{3-}(x,\xi)$ obtained from $S^+(x_1,x_2,-\xi) = -\Phi_F(x_2,x_1,\xi)+\tilde\Phi_F(x_2,x_1,\xi)$ and $\xi\to-\xi$, so $L_{3q}=\frac{1}{2}(L_{3+}+L_{3-})$ and $L_{3q,\mathrm{SO}}=\frac{1}{2}(L_{3+}-L_{3-})$. Integrating over $x\in[-1,1]$ cancels $\xi$ algebraically and gives:
$$\int_{-1}^1 dx\,L_{3q}(x,\xi) = -\int_{-1}^1 dx_1\int_{-1}^1 dx_2\,\mathcal{P}\frac{\Phi_F(x_1,x_2,\xi)}{x_1-x_2} \equiv -L_{\mathrm{pot}}(\xi), \qquad \int_{-1}^1 dx\,L_{3q,\mathrm{SO}}(x,\xi) = -L_{\mathrm{pot,SO}}(\xi).$$
Here $L_{\mathrm{pot,SO}}(\xi) = \int dx_1 dx_2\,\mathcal{P}\frac{\tilde\Phi_F(x_1,x_2,\xi)}{x_1-x_2}$ vanishes at $\xi=0$ (where $\tilde\Phi_F$ is symmetric under $x_1\leftrightarrow x_2$), but can be nonzero at $\xi\neq 0$ because $PT$ only enforces $\tilde\Phi_F(x_1,x_2,\xi)=+\tilde\Phi_F(x_2,x_1,-\xi)$. In `verify_matching_and_ww.py` at $\xi=0.35$, both identities hold to `-3.21e-10` and `-2.24e-11` respectively. For the T-odd gluon-pole partner (from $\frac{1}{x_1-x_2+is\delta} = \mathcal{P}\frac{1}{x_1-x_2} - is\pi\delta(x_1-x_2)$), the pole contribution is $L_{\mathrm{can}}^{q,\mathrm{odd}}(x,\xi;s) = s\pi\Phi_F(x,x,\xi)$ (generalizing HY19).

**Gluon WW sector (complete non-forward spin-1/2 and spin-1 target relations):** Using exact free-gluon field strengths $F^{\mu\nu}(k)$ and dual $\tilde F^{\mu\nu}(k)$ at $\xi=3/10$, all 8 free-gluon EoM/LIR identities ($2\bar k^+\mathcal{O}_{V}^{+i} = 2\bar k^i\mathcal{O}_V^{++} + i\epsilon_T^{ij}(\Delta^j\mathcal{O}_A^{++}-\Delta^+\mathcal{O}_A^{+j})$ and $V\leftrightarrow A$, for all 4 polarization pairs and $i=1,2$) vanish identically (`0`). Differentiating the off-light-cone covariant gluon correlator $z_\mu z_\nu \langle P'|\mathcal{O}_{V,A}^{\mu\nu}|P\rangle$ with respect to $z_i$ at $\bar P_\perp=0$ brings in the same off-light-cone skewness derivative $\partial\xi/\partial z_i = -\Delta^i/(2\bar P\cdot z)$ as in the quark axial correlator, while the factor of $2$ on $2 z^-\mathcal{O}_{V,A}^{+i}$ gives an overall factor of $1/2$ relative to $2\tilde H_{g,\mathrm{eff}}$. In Diehl's $H_g(x,0)=xG(x)$, $\tilde H_g(x,0)=x\Delta G(x)$ normalization (even $H_g,E_g$, odd $\tilde H_g,\tilde E_g$, with $\tilde H_{g,\mathrm{eff}}=(1-\xi^2)\tilde H_g-\xi^2\tilde E_g$), the **exact non-forward spin-1/2 gluon WW solution** is:
$$L_+^{g,\mathrm{WW}}(x,\xi) = (x-\xi)\int_x^{\mathrm{sgn}(x-\xi)} dz\left[\frac{(H_g+E_g)+\xi(\tilde H_g+\tilde E_g)-(1-\xi^2)\partial_\xi\tilde H_g+\xi^2\partial_\xi\tilde E_g}{(z-\xi)^2} - \frac{2\tilde H_{g,\mathrm{eff}}}{(z-\xi)^3}\right],$$
with $L_-^{g,\mathrm{WW}}(x,\xi) = L_+^{g,\mathrm{WW}}(x,-\xi) = +L_+^{g,\mathrm{WW}}(-x,\xi)$ (for a spin-1 target without the $\sqrt{1-\xi^2}$ Dirac factor, $H_g+E_g=2H_g$ and the $\tilde H_g$ numerator becomes $-\partial_\xi[(1-\xi^2)\tilde H_g] = +2\xi\tilde H_g - (1-\xi^2)\partial_\xi\tilde H_g$). Crucially, while $L_\pm^{g,\mathrm{WW}}(x,\xi)$ have simple $1/(x\mp\xi)$ poles at $x=\pm\xi$ with residue $-\tilde H_{g,\mathrm{eff}}(\pm\xi,\xi)$, the direct non-forward gluon GTMD projection
$$\mathcal{F}_{1,4}^{g,\mathrm{WW}}(x,\xi) \equiv \frac{1}{2}\Big[(x-\xi)\,L_+^{g,\mathrm{WW}}(x,\xi) + (x+\xi)\,L_-^{g,\mathrm{WW}}(x,\xi)\Big] = x\,L_{\mathrm{can}}^{g,\mathrm{WW}}(x,\xi) - \xi\,L_{\mathrm{SO}}^{g,\mathrm{WW}}(x,\xi)$$
is **finite and continuous at both $x=+\xi$ and $x=-\xi$**, odd in $x$, reduces to $x\,L_{\mathrm{can}}^{g,\mathrm{WW}}(x,0)$ at $\xi=0$, and reproduces our exact one-loop $q\to g$ and $g\to g$ parton-target coefficients $\mathcal{P}_{1,4}^{g/q}, \mathcal{P}_{1,4}^{g/g}$ with symbolic `DIFF = 0` in both DGLAP and ERBL for all $\xi$ (Section 3.1). Note that for $x<\xi$ ($u=\xi-x>0$, $d=1+\xi$), $\int_{-1}^x dz/(z-\xi)^2 = +1/u - 1/d$. Verified numerically on a fixed-$\xi$ test profile at $\xi=0.35$: $\lim_{x\to\xi^+}(x-\xi)L_+^{g,\mathrm{WW}}=-0.161705$, $\lim_{x\to\xi^-}(x-\xi)L_+^{g,\mathrm{WW}}=-0.161967$ (exact $-\tilde H_{g,\mathrm{eff}}(\xi)=-0.161836$), and exact moments $\int_{-1}^1 dx\,(x-\xi)^{n-1}L_+^{g,\mathrm{WW}}$ match to `3.11e-14` ($n=2$) and `1.88e-13` ($n=3$).

**Non-forward gluon twist-3 sum rules:** In BMP09 shifted variables ($u_1=\xi-x_2$, $u_2=x_2-x_1$, $u_3=x_1+\xi$),
$$\int_{-1}^1 dx\,L_{3g,S}(x,\xi) = +L_{\mathrm{pot}}(\xi), \qquad \int_{-1}^1 dx\,L_{3g,F}(x,\xi) = -\frac{1}{2}\int_{-1}^1 dx_1\int_{-1}^1 dx_2\left[\frac{F^+(x_1,x_2,\xi)-F^+(x_2,x_1,\xi)}{(x_1-x_2)^2} + \frac{2F^+(x_1,x_2,\xi)}{(x_1+\xi)(x_1-x_2)}\right] = 0.$$
Crucially, the shifted incoming gluon leg momentum $u_3 = x_1+\xi$ (not $x_1-\xi$ or $x_1$) is required so that the second term $\propto F^+(u_1,u_2,u_3)/(u_2 u_3)$ vanishes identically by the Jacobi/Bose antisymmetry $P_{23}F^+=-F^+$ (while the first vanishes by $x_1\leftrightarrow x_2$ antisymmetry).

---

## 3. Pillar 1B: One-Loop ($\mathcal{O}(\alpha_s)$) Parton-Target Coefficients and Hadron-Level Logarithmic Matching of $F_{1,4}$

### 3.1 On-Shell Parton-Target One-Loop Logarithmic Coefficients (All Four Channels)

We first compute the one-loop collinear-logarithmic coefficients of the $\bm{b}$-space canonical OAM GTMD $\mathcal{L}_{\mathrm{can}}^{i/j}(x,\xi,\bm{b};\mu) = \frac{\alpha_s}{2\pi}\mathcal{C}_{1,4}^{i/j,[1]}(x,\xi,\bm{b};\mu) + \mathcal{O}(\alpha_s^2)$ evaluated on **on-shell parton targets** $j \in \{q, g\}$ (where tree-level $\mathcal{L}_{\mathrm{can}}^{i/j,[0]} = 0$). Writing $\mathcal{C}_{1,4}^{i/j,[1]} = -\mathcal{P}_{1,4}^{i/j}\ln\frac{\mu^2\bm{b}^2}{b_0^2} + R_{1,4}^{i/j,[1]}$ ($b_0=2e^{-\gamma_E}$) in terms of the universal continuous factor
$$\mathcal{K}(x,\xi) = \frac{1-x}{1-\xi^2}\theta(x-\xi)\theta(1-x) + \frac{x+\xi}{2\xi(1+\xi)}\theta(\xi-|x|),$$
all four parton-target channels ($-\xi \le x \le 1$, assuming $\xi\ge 0$; for $\xi<0$ use $x$- and $\xi$-parity) take the exact closed forms:

| Channel (parton target) | Color | $\mathcal{P}_{1,4}^{i/j}(x,\xi)$ (coeff of $-\ln\frac{\mu^2\bm{b}^2}{b_0^2}$ at $\frac{\alpha_s}{2\pi}$) | $m_0(\xi) = \int_{-\xi}^1 \mathcal{P}_{1,4}\,dx$ | $\xi\to 0$ limit (per color) | Exact WW match |
|---|---|---|---|---|---|
| $q\to q$ | $C_F$ | $-\mathcal{K}(x,\xi)\,(1+x)$ | $-\frac{2}{3}$ ($\xi$-indep.) | $-(1-x)(1+x)$ | All $\xi$, D & E: `0` (incl. $\partial_\xi\tilde H$ & $\delta(1-x)$) |
| $g\to q$ | $T_R$ | $+\mathcal{K}(x,\xi)\,\frac{x^2+(1-x)^2-\xi^2}{1-\xi^2}$ | $+\frac{1}{3}$ ($\xi$-indep.) | $+(1-x)[x^2+(1-x)^2]$ | All $\xi$ D (`0`); $\xi=\frac{3}{10}$ E (`0`), spin-1 target |
| $q\to g$ | $C_F$ | $-\mathcal{K}(x,\xi)\,(2x-x^2-\xi^2)$ | $\frac{7\xi^2-3}{12}$ | $-x(1-x)(2-x)$ | All $\xi$, D & E: `0` (spin-1/2 target, $\mathcal{F}_{1,4}^g$) |
| $g\to g$ | $2C_A$ | $-\mathcal{K}(x,\xi)\,\frac{x(x^2-x+2)-\xi^2(1+x)}{1-\xi^2}$ | $\frac{7\xi^2-3}{10(1-\xi^2)}$ | $-x(1-x)(2-x+x^2)$ | All $\xi$, D & E: `0` (spin-1 target, incl. 4g ERBL & $\delta$) |

Note on normalization: $g\to q$ is per single quark flavor ($q+\bar q$ carries $2T_R$, and singlet $\Sigma$ carries $2n_f T_R = n_f$); for the gluon channels $q\to g$ and $g\to g$, the canonical OAM density is $L_{\mathrm{can}}^{g/j} = F_{1,4}^{g/j}/x$ (matching $H_g(x,0)=xG(x)$, $\tilde H_g(x,0)=x\Delta G(x)$), so the first moment is $\mathcal{P}m_{-1}(\xi) = \mathcal{P}\int_{-\xi}^1 \frac{dx}{x}\mathcal{P}_{1,4}^{g/j}(x,\xi)$.

Every parton-target channel is **continuous at $x=+\xi$** and **vanishes linearly at $x=-\xi$ and $x=1$**. Additional exact results verified in [verify_matching_and_ww.py](file://verify_matching_and_ww.py):

1. **$q\to q$:** Wilson-line staple attachments `WR` and `WL` give zero odd $F_{1,4}$ contribution. With the non-forward quark GPD kernel $V_{qq}^D = \frac{1+x^2-2\xi^2}{(1-x)(1-\xi^2)}$, $V_{qq}^E = \frac{x+\xi}{(1+\xi)(1-x)}+\frac{x+\xi}{2\xi(1+\xi)}$ (plus endpoint $c_0(\xi)\delta(1-x)$ with $c_0(\xi) = \frac{3}{2} - \ln(1-\xi^2) + 2\ln 2$, giving $(1-\xi^2)\partial_\xi c_0(\xi) = +2\xi$ and hence a $-2\xi\,\delta(1-x)$ contribution inside $S_+ = \dots - (1-\xi^2)\partial_\xi\tilde H$, i.e., `delta_term_sign = -1` in `matching_and_ww_results.json`), our Pillar 1A WW formula matches $\mathcal{P}_{1,4}^{q/q}$ identically (`DIFF_D = 0`, `DIFF_E = 0` symbolically for all $\xi$). Also $m_1(\xi) = -(\xi^2+3)/12\,C_F$.

2. **$g\to q$:** Exact twist-2 box GPDs are
   $$H_{q/g}^D = \frac{x^2+(1-x)^2-\xi^2}{(1-\xi^2)^2}, \qquad H_{q/g}^E = \mathcal{K}_E(x,\xi)\frac{1-2x+\xi}{1-\xi^2},$$
   $$\tilde H_{q/g}^D = \frac{2x-1-\xi^2}{(1-\xi^2)^2}, \qquad \tilde H_{q/g}^E = -\frac{x+\xi}{2\xi(1+\xi)^2},$$
   all continuous at $x=+\xi$, vanishing at $x=-\xi$, with strictly $\xi$-independent moments $m_1(H_{q/g}) = \frac{1}{3}T_R$, $m_0(\tilde H_{q/g})=0$, $m_1(\tilde H_{q/g})=\frac{1}{6}T_R$. Using the spin-1 target `LIR_A` ($\partial_\xi\tilde H_{\mathrm{eff}}$) and $H_{q/g}+E_{q/g}=2H_{q/g}$ (since $A_g(0)=B_g(0)=1$), our WW formula matches $\mathcal{P}_{1,4}^{q/g}$ identically (`DIFF_D = 0` symbolically for all $\xi$; `DIFF_E = 0` at $\xi=3/10$). Also $m_1(\mathcal{P}_{1,4}^{q/g}) = \frac{3-7\xi^2}{30(1-\xi^2)}T_R$.

3. **$q\to g$:** Computed in $A^+=0$ light-cone gauge; exact twist-2 GPDs are
   $$H_{g/q}^D = 1+\frac{(1-x)^2}{1-\xi^2}, \quad \tilde H_{g/q}^D = 1-\frac{(1-x)^2}{1-\xi^2}, \quad H_{g/q}^E = \mathcal{K}_E(x,\xi)(2+\xi-x), \quad \tilde H_{g/q}^E = \mathcal{K}_E(x,\xi)(x+\xi),$$
   with $\xi$-independent $m_0(H_{g/q})=\frac{4}{3}C_F$ and $m_0(\tilde H_{g/q})=\frac{2}{3}C_F$. The exact principal-value moment is
   $$\mathcal{P}m_{-1}^{g/q}(\xi) = \frac{6\xi^2\ln\xi - 5\xi^2 + 5}{6(\xi^2-1)}C_F \xrightarrow{\xi\to 0} -\frac{5}{6}C_F$$
   (verified at $\xi=0.25, 0.45$ to `1.1e-16` and `2.2e-16`), and $\ln\xi$ cancels identically in total angular momentum:
   $$J_{g/q}(\xi) = \mathcal{P}\int_{-\xi}^1 \frac{dx}{x}\left(\tilde H_{g/q} + \mathcal{P}_{1,4}^{g/q}\right) = +\frac{2}{3}C_F = \frac{1}{2}m_0(H_{g/q})$$
   (verified at $\xi=0.25, 0.45$ to `1e-16`). Using our exact non-forward spin-1/2 gluon WW formula of Section 2.4 ($\mathcal{F}_{1,4}^{g/q,\mathrm{WW}} = \frac{1}{2}[(x-\xi)L_+^{g,\mathrm{WW}}+(x+\xi)L_-^{g,\mathrm{WW}}]$ with $E_{g/q}=0$), we verify `DIFF_D = 0` and (on Bose-symmetrized $H_g^{\mathrm{sym}}(x)=H_{g/q}(x)+H_{g/q}(-x)$, $\tilde H_g^{\mathrm{sym}}(x)=\tilde H_{g/q}(x)-\tilde H_{g/q}(-x)$) `DIFF_E = 0` symbolically for **all $\xi$** (as well as $\xi=0$: `DIFF = 0`).

4. **$g\to g$:** Double-gauge verified: the 3-gluon ladder diagram in $A^+=0$ light-cone gauge **including the instantaneous gluon propagator** $k^2 n^\mu n^\nu/(k^+)^2$ matches Feynman gauge (with `lad + WR*(x-xi)/(1-xi) + WL*(x+xi)/(1+xi)`) in both DGLAP and ERBL (max errors across 5 generic points including $(0.07, 0.41)$: $H_{\mathrm{lad}}$: `6.66e-16`, $\tilde H_{\mathrm{lad}}$: `1.11e-15`, $F_{1,4}$: `2.18e-12`). In ERBL ($|x|<\xi$), the $\bm{k}_\perp$-independent 4-gluon contact diagram gives zero to $F_{1,4}^{g/g}$ (so $\mathcal{P}_{1,4}^{g/g}$ is unchanged) while adding the helicity-preserving term $-\frac{x^2-\xi^2}{8\xi}$ (raw, per $2C_A$, vanishing at $x=\pm\xi$) equally to $H_{g/g}^E$ and $\tilde H_{g/g}^E$. Including this 4-gluon ERBL contact term gives the exact full twist-2 gluon GPDs (per $2C_A$, matching Bertone et al. `2311.13941` Eqs. `(KernelFunction_ggU,L)` identically after dividing by $1-\xi^2$):
   $$\begin{aligned}
   H_{g/g}^D &= \frac{x^2-\xi^2}{1-x} + \frac{(1-x)(1+x^2)}{1-\xi^2}, & \tilde H_{g/g}^D &= \frac{x^2-\xi^2}{1-x} + \frac{2x(1-x)}{1-\xi^2}, \\
   \tilde H_{g/g}^E &= \mathcal{K}_E(x,\xi)\,\frac{(\xi-3)x^2 + (\xi^2+3)x + \xi(1+\xi)(1-2\xi)}{2(1-x)}, & H_{g/g}^E &= \tilde H_{g/g}^E + (1-x)^2\mathcal{K}_E(x,\xi).
   \end{aligned}$$
   Note the exact identity $H_{g/g}-\tilde H_{g/g} = (1-x)^2\mathcal{K}(x,\xi)$ across both regions. With the spin-1 target normalization $H_g^{\mathrm{GPD}}=H_{g/g}/(1-\xi^2)$ and endpoint $c_0^g(\xi) = \frac{K_g}{2} - \frac{1}{2}\ln(1-\xi^2) + \dots$ (contributing $-\xi\,\delta(1-x)$ in $S_{g,+}$), our non-forward spin-1 gluon WW formula of Section 2.4 reproduces $\mathcal{P}_{1,4}^{g/g}$ (Bose-symmetrized in ERBL) with symbolic **`DIFF_D = 0` and `DIFF_E = 0` for all $\xi$**! The exact principal-value moment is
   $$\mathcal{P}m_{-1}^{g/g}(\xi) = -2C_A\,\frac{5\xi^4 + 12\xi^2\ln\xi - 16\xi^2 + 11}{12(1-\xi^2)^2} \xrightarrow{\xi\to 0} -\frac{11}{6}C_A.$$
   At $\xi=0$, $L_{\mathrm{can}}^{g/g,\mathrm{WW}}[2P_{gg},\Delta P_{gg}] = \mathcal{P}_{1,4}^{g/g}/x$ (`DIFF = 0`).

5. **Exact total spin conservation at $\xi=0$:**
   - Quark target: $J_{q/q} + J_{g/q} = C_F\big[(-\tfrac{2}{3} + 0) + (-\tfrac{5}{6} + \tfrac{3}{2})\big] = 0$.
   - Gluon target: $J_{\Sigma/g} + J_{g/g} = \big[(\tfrac{2}{3}n_f T_R + 0) + (-\tfrac{11}{6}C_A + \tfrac{11}{6}C_A - \tfrac{2}{3}n_f T_R)\big] = 0$.

### 3.2 Exact Hadron-Level One-Loop Logarithmic Matching for $F_{1,4}^q$ and $F_{1,4}^g$ (All Four Channels, Arbitrary $\xi$)

For a **general spin-1/2 hadron target** (e.g., a longitudinally polarized proton), the parton-target coefficients $\mathcal{P}_{1,4}^{i/j}(x,\xi)$ of Section 3.1 do **not** act as single-GPD convolution kernels because $L_{\mathrm{can}}^{q,\mathrm{WW}}$ and $\mathcal{F}_{1,4}^{g,\mathrm{WW}}$ mix $(H_j+E_j)$, $\tilde H_j$, $\tilde E_j$, $\partial_\xi\tilde H_j$, and $\partial_\xi\tilde E_j$ with different momentum-fraction weights, and because tree-level $L_{\mathrm{can}}^q(x,\xi;\mu), \mathcal{F}_{1,4}^g(x,\xi;\mu)\neq 0$ on a hadron target. Here we derive the **explicit hadron-level one-loop logarithmic matching relations** across all $x\in(-1,1)$ and $\xi\in(0,1)$ for both the $\bm{b}$-space quark canonical OAM GTMD $\mathcal{L}_{\mathrm{can}}^q(x,\xi,\bm{b};\mu,\zeta) \equiv \frac{4}{M^2}\frac{\partial}{\partial\bm{b}^2}\tilde F_{1,4}^q$ ($q\to q$ and $g\to q$) and the $\bm{b}$-space gluon OAM GTMD $\mathcal{F}_{1,4}^g(x,\xi,\bm{b};\mu,\zeta) \equiv \frac{4}{M^2}\frac{\partial}{\partial\bm{b}^2}\tilde F_{1,4}^g$ ($q\to g$ and $g\to g$).

#### 3.2.1 Full Hadron-Level Small-$|\bm{b}|$ Logarithmic Structure

In impact-parameter space, the Fourier transform of the $\mathcal{O}(\bm{\Delta}_\perp)$ helicity-odd term $\frac{i\epsilon_T^{ij}k_\perp^i\Delta_\perp^j}{M^2}F_{1,4}^q$ enters the bilocal quark GTMD correlator directly as $\widetilde W^{[\gamma^+]}(x,\xi,\bm{b},\bm{\Delta}_\perp;\mu,\zeta)\big|_{\text{odd},\,\mathcal{O}(\bm{\Delta}_\perp)} = -\frac{1}{2}\epsilon_T^{ij}b^i\Delta_\perp^j\,\mathcal{L}_{\mathrm{can}}^q(x,\xi,\bm{b};\mu,\zeta)$. Because $\mathcal{L}_{\mathrm{can}}^q(x,\xi,\bm{b};\mu,\zeta) = \frac{4}{M^2}\frac{\partial}{\partial\bm{b}^2}\tilde F_{1,4}^q$ is directly the coefficient of this independent transverse tensor at fixed $\bm{b}\neq 0$, it inherits the exact multiplicative UV and Collins–Soper evolution equations of the leading-twist bilocal GTMD correlator (Echevarria et al. `1602.06953`; Bertone et al. `2502.07576`, Eq. `(DecompositionMatchingCoefficient)` and App. A):
$$\mu^2\frac{d}{d\mu^2}\mathcal{L}_{\mathrm{can}}^q = \frac{\alpha_s}{2\pi}C_F\left[\frac{3}{2} + \ln\frac{\mu^2}{|1-\kappa^2|\zeta} - is\pi\theta(|\kappa|-1)\right]\mathcal{L}_{\mathrm{can}}^q, \qquad \zeta\frac{d}{d\zeta}\mathcal{L}_{\mathrm{can}}^q = -\frac{\alpha_s}{2\pi}C_F L_b\,\mathcal{L}_{\mathrm{can}}^q,$$
where $\kappa = \xi/x$ and $L_b \equiv \ln\frac{\mu^2\bm{b}^2}{b_0^2}$. Matching onto the tree-level collinear distribution $\mathcal{L}_{\mathrm{can}}^{q,[0]}(x,\xi;\mu) = L_{\mathrm{can}}^q(x,\xi;\mu) = L_{\mathrm{can}}^{q,\mathrm{WW}}(x,\xi;\mu) + L_{3q}(x,\xi;\mu)$, RG consistency uniquely fixes **all** $\mathcal{O}(\alpha_s)$ logarithmic terms for a spin-1/2 hadron target:
$$\begin{aligned}
\mathcal{L}_{\mathrm{can}}^q(x,\xi,\bm{b};\mu,\zeta) &= L_{\mathrm{can}}^q(x,\xi;\mu) + \frac{\alpha_s(\mu)}{2\pi}\Bigg\{ C_F\left[-\frac{1}{2}L_b^2 + \left(\frac{3}{2} + \ln\frac{\mu^2}{|1-\kappa^2|\zeta} - is\pi\theta(|\kappa|-1)\right)L_b\right] L_{\mathrm{can}}^q(x,\xi;\mu) \\
&\qquad - \Big[\dot L_{\mathrm{can}}^{q,\mathrm{WW}}(x,\xi;\mu) + \dot L_{3q}(x,\xi;\mu)\Big] L_b + \mathcal{R}_{1,4}^q(x,\xi;\mu) \Bigg\} + \mathcal{O}(\alpha_s^2, \bm{b}^2\Lambda_{\mathrm{QCD}}^2),
\end{aligned}$$
where $\dot L \equiv \frac{2\pi}{\alpha_s}\mu^2\frac{d}{d\mu^2} L$ and $\mathcal{R}_{1,4}^q$ collects the finite non-logarithmic $\mathcal{O}(\alpha_s)$ matching pieces (including $-\frac{\pi^2}{12}C_F L_{\mathrm{can}}^q$, twist-2 finite residuals, and the still-open genuine twist-3 finite matching). Notice three immediate structural features:
1. The Sudakov/UV/rapidity term multiplies $L_{\mathrm{can}}^q(x,\xi;\mu) = L_{\mathrm{can}}^{q,\mathrm{WW}} + L_{3q}$; it is nonzero on a hadron target and **vanishes identically** on an on-shell parton target (where $L_{\mathrm{can}}^{q,[0]} = 0$).
2. The genuine twist-3 collinear logarithm $-\dot L_{3q}[S^+, F^+] L_b$ is determined by the non-forward BMP09 Hamiltonian $\mathbb{H}^+$ solved in Section 4.
3. The twist-2 (Wandzura–Wilczek) collinear logarithm $-\dot L_{\mathrm{can}}^{q,\mathrm{WW}}(x,\xi;\mu) L_b$ is obtained by substituting the exact one-loop non-forward twist-2 GPD evolution equations (Bertone et al. `2311.13941`) into Section 2.2:
   $$\dot F_q(z,\xi) = C_F \int_{-1}^1 dy\,V_{qq}(z,y,\xi)\,F_q(y,\xi) + T_R\int_0^1 dy\,V_{qg}^{[\Gamma]}(z,y,\xi)\,F_g(y,\xi),$$
   for $F \in \{H, E\}$ ($\Gamma=U$; $H_g,E_g$ even in $y$) and $F \in \{\tilde H, \tilde E\}$ ($\Gamma=L$; $\tilde H_g, \tilde E_g$ odd in $y$), where $V_{qq}$ is identical for all four quark GPDs (`max_err = 3.11e-15` vs `2311.13941` Eqs. (27), (32)–(33), $m_0$ error `9.69e-16`, $m_1$ error `1.29e-14`).

#### 3.2.2 Explicit Hadron-Level Twist-2 Convolution Formula ($q\to q$ and $g\to q$, DGLAP and ERBL)

Differentiating $\dot{\tilde H}_q(z,\xi)$ and $\dot{\tilde E}_q(z,\xi)$ with respect to $\xi$ inside $L_+^{q,\mathrm{WW}}$ hits both the evolution kernels $V_{qq}, V_{qg}^L$ and the target GPDs $\tilde H_j(y,\xi), \tilde E_j(y,\xi)$. Interchanging the $z$- and $y$-integrals (Fubini's theorem) and using the exact differential identity
$$\mathcal{N}^+(x,y,\xi) \equiv (x-\xi)\int_x^{\mathrm{sgn}(x-\xi)} dz\left[\frac{V(z,y,\xi)}{(z-\xi)^2} + \frac{\partial_\xi V(z,y,\xi)}{z-\xi}\right] = (x-\xi)\frac{\partial}{\partial\xi}\!\left[\frac{\mathcal{M}_1^+(x,y,\xi)}{x-\xi}\right],$$
where $\mathcal{M}_1^+(x,y,\xi) \equiv (x-\xi)\int_x^{\mathrm{sgn}(x-\xi)} \frac{dz}{z-\xi} V(z,y,\xi)$, yields the **explicit hadron-level twist-2 logarithmic coefficient** $\dot L_{\mathrm{can}}^{q,\mathrm{WW}}(x,\xi;\mu) = \frac{1}{2}\big[\dot L_+^{q,\mathrm{WW}}(x,\xi) + \dot L_-^{q,\mathrm{WW}}(x,\xi)\big]$ (per quark flavor $q$, for $0<\xi<1$):
$$\begin{aligned}
\dot L_+^{q,\mathrm{WW}}(x,\xi;\mu) &= C_F \int_{-1}^1 dy\,\Big\{ \mathcal{M}_{qq,1}^+(x,y,\xi)\,\big[(H_q+E_q) - (1-\xi^2)\partial_\xi\tilde H_q + \xi^2\partial_\xi\tilde E_q\big](y,\xi) \\
&\qquad + \big[\xi\,\mathcal{M}_{qq,1}^+ - (1-\xi^2)\mathcal{N}_{qq}^+\big](x,y,\xi)\,\tilde H_q(y,\xi) + \big[\xi\,\mathcal{M}_{qq,1}^+ + \xi^2\mathcal{N}_{qq}^+\big](x,y,\xi)\,\tilde E_q(y,\xi) \Big\} \\
&+ T_R \int_0^1 dy\,\Big\{ \mathcal{M}_{qg,1}^{U,+}(x,y,\xi)\,(H_g+E_g)(y,\xi) + \mathcal{M}_{qg,1}^{L,+}(x,y,\xi)\,\big[-(1-\xi^2)\partial_\xi\tilde H_g + \xi^2\partial_\xi\tilde E_g\big](y,\xi) \\
&\qquad + \big[\xi\,\mathcal{M}_{qg,1}^{L,+} - (1-\xi^2)\mathcal{N}_{qg}^{L,+}\big](x,y,\xi)\,\tilde H_g(y,\xi) + \big[\xi\,\mathcal{M}_{qg,1}^{L,+} + \xi^2\mathcal{N}_{qg}^{L,+}\big](x,y,\xi)\,\tilde E_g(y,\xi) \Big\},
\end{aligned}$$
with the conjugate branch $\dot L_-^{q,\mathrm{WW}}(x,\xi;\mu)$ obtained by replacing $\xi\to-\xi$ (hence flipping the signs of the explicit $\xi$, $\partial_\xi\tilde H_j$, and $\partial_\xi\tilde E_j$ terms) and using the exact kernel parities:
$$\mathcal{M}_{qq,1}^-(x,y,\xi) = -\mathcal{M}_{qq,1}^+(-x,-y,\xi), \qquad \mathcal{N}_{qq}^-(x,y,\xi) = +\mathcal{N}_{qq}^+(-x,-y,\xi),$$
$$\mathcal{M}_{qg,1}^{U,-}(x,y,\xi) = +\mathcal{M}_{qg,1}^{U,+}(-x,y,\xi), \qquad \mathcal{M}_{qg,1}^{L,-}(x,y,\xi) = -\mathcal{M}_{qg,1}^{L,+}(-x,y,\xi), \qquad \mathcal{N}_{qg}^{L,-}(x,y,\xi) = +\mathcal{N}_{qg}^{L,+}(-x,y,\xi).$$

All three master kernels evaluate in **closed elementary form** (no plus-distributions remain after $z$-integration):

1. **Quark-to-quark master kernel $\mathcal{M}_{qq,1}^+(x,y,\xi)$ ($y\in[-1,1]$, $0<\xi<1$):**
   $$\mathcal{M}_{qq,1}^+(x,y,\xi) = \begin{cases}
   \displaystyle \frac{x-\xi}{y-\xi}\left[\frac{3}{2} + \ln\frac{(y-x)^2}{(x-\xi)(y+\xi)} - \frac{y-x}{y+\xi}\right]\theta(y-x), & x > \xi, \\[10pt]
   \displaystyle -\frac{x-\xi}{y-\xi}\left[\frac{3}{2} + \ln\frac{x-y}{2\xi} + \frac{x-\xi}{2\xi}\right]\theta(x-y) - \left[\frac{x-\xi}{y-\xi}\ln\frac{(\xi-x)(y+\xi)}{2\xi(y-x)} + \frac{x^2-\xi^2}{2\xi(y+\xi)}\right]\theta(y-x), & |x| < \xi, \\[10pt]
   \displaystyle -\frac{x-\xi}{y-\xi}\left[\frac{3}{2} + \ln\frac{(x-y)^2}{(\xi-x)(-y-\xi)} - \frac{y-x}{y+\xi}\right]\theta(x-y), & x < -\xi,
   \end{cases}$$
   with $\mathcal{N}_{qq}^+ = (x-\xi)\partial_\xi[\mathcal{M}_{qq,1}^+/(x-\xi)]$. (Note that at $|x|<\xi$ and $y\to\xi$, $\ln\frac{(\xi-x)(y+\xi)}{2\xi(y-x)}\to 0$, so $\mathcal{M}_{qq,1}^+$ and $\mathcal{N}_{qq}^+$ are smooth across $y=\xi$.)

2. **Gluon-to-quark master kernels $\mathcal{M}_{qg,1}^{U,+}(x,y,\xi)$ and $\mathcal{M}_{qg,1}^{L,+}(x,y,\xi)$ ($y\in[0,1]$, $0<\xi<1$):**
   - For $x > \xi$ (support $y > x$):
     $$\mathcal{M}_{qg,1}^{U,+} = \frac{x-\xi}{(y^2-\xi^2)^2}\left[(y-x)(x-y+2\xi) + (y-\xi)^2\ln\frac{y-\xi}{x-\xi}\right], \quad \mathcal{M}_{qg,1}^{L,+} = \frac{x-\xi}{(y^2-\xi^2)^2}\left[2y(y-x) - (y-\xi)^2\ln\frac{y-\xi}{x-\xi}\right].$$
   - For $x < -\xi$ (support $y > -x$):
     $$\mathcal{M}_{qg,1}^{U,+} = \frac{x-\xi}{(y^2-\xi^2)^2}\left[(x+y)(x+y+2\xi) + (y+\xi)^2\ln\frac{\xi-x}{y+\xi}\right], \quad \mathcal{M}_{qg,1}^{L,+} = \frac{x-\xi}{(y^2-\xi^2)^2}\left[2y(x+y) + (y+\xi)^2\ln\frac{\xi-x}{y+\xi}\right].$$
   - For $|x| < \xi$ and $y > \xi$:
     $$\mathcal{M}_{qg,1}^{U,+} = (x-\xi)\left[\frac{1}{y^2-\xi^2} + \frac{1}{(y-\xi)^2}\ln\frac{2\xi}{y+\xi} - \frac{x+\xi}{\xi(y+\xi)^2} - \frac{1}{(y+\xi)^2}\ln\frac{\xi-x}{2\xi}\right],$$
     $$\mathcal{M}_{qg,1}^{L,+} = (x-\xi)\left[\frac{2y}{(y-\xi)(y+\xi)^2} + \frac{1}{(y-\xi)^2}\ln\frac{2\xi}{y+\xi} + \frac{1}{(y+\xi)^2}\ln\frac{\xi-x}{2\xi}\right].$$
   - For $|x| < \xi$ and $0 < y < \xi$, defining the elementary integrals (with $I_P^{<}, I_P^{0}, I_P^{>}$ for $P=U,L$):
     $$I_U^{<}(a,b) = \frac{\xi(b^2-a^2)+(y^2+3\xi^2)(b-a)+2\xi(y^2+\xi^2)\ln\frac{\xi-b}{\xi-a}}{\xi(y^2-\xi^2)^2}, \quad I_U^{0}(a,b) = \frac{(b-a)+\xi\ln\frac{\xi-b}{\xi-a}}{\xi(y+\xi)^2}, \quad I_U^{>}(a,b) = \frac{(y^2-\xi^2)(b-a)-\xi(b^2-a^2)}{\xi(y^2-\xi^2)^2},$$
     $$I_L^{<}(a,b) = \frac{2y\left[(b-a)+2\xi\ln\frac{\xi-b}{\xi-a}\right]}{(y^2-\xi^2)^2}, \qquad I_L^{0}(a,b) = -\frac{\ln\frac{\xi-b}{\xi-a}}{(y+\xi)^2}, \qquad I_L^{>}(a,b) = -\frac{2y(b-a)}{(y^2-\xi^2)^2},$$
     we have
     $$\mathcal{M}_{qg,1}^{P,+}(x,y,\xi) = -(x-\xi)\begin{cases} I_P^{<}(-\xi, x), & -\xi < x < -y, \\ I_P^{<}(-\xi,-y) + I_P^{0}(-y, x), & |x| < y, \\ I_P^{<}(-\xi,-y) + I_P^{0}(-y, y) + I_P^{>}(y, x), & y < x < \xi, \end{cases}$$
     and $\mathcal{N}_{qg}^{L,+} = (x-\xi)\partial_\xi[\mathcal{M}_{qg,1}^{L,+}/(x-\xi)]$. All three kernels $\mathcal{M}_{qg,1}^{U,+}$, $\mathcal{M}_{qg,1}^{L,+}$, and $\mathcal{N}_{qg}^{L,+}$ are **$C^1$-smooth across $y=\xi$** (verified symbolically: `value_diff = 0`, `slope_diff = 0` for all three).

#### 3.2.3 Verification of Hadron-Level Formula, Parton-Target Reductions, and Ji Sum Rule

All checks are implemented in [verify_matching_and_ww.py](file://verify_matching_and_ww.py) (`hadron_level_matching` in `matching_and_ww_results.json`):
1. **Exact reduction to on-shell parton targets (`DIFF = 0`, DGLAP & ERBL):**
   - **Quark target ($q\to q$):** Setting $H_q=\tilde H_q=\delta(1-y)$, $E_q=\tilde E_q=0$, $\partial_\xi\tilde H_q=\partial_\xi\tilde E_q=0$ directly in the spin-1/2 hadron-level formula cancels all logarithms identically and reproduces $\mathcal{P}_{1,4}^{q/q}(x,\xi) = -C_F\mathcal{K}(x,\xi)(1+x)$ with symbolic `DIFF = 0` in **both** DGLAP ($x>\xi$) and ERBL ($|x|<\xi$).
   - **Spin-1 gluon target ($g\to q$):** Replacing the spin-1/2 target factor $\xi\to 2\xi$ in `LIR_A` (matching Section 2.1) and setting $H_g+E_g = 2\delta(1-y)$, $\tilde H_g = \delta(1-y)$, $\tilde E_g = 0$ cancels all logarithms identically and reproduces the Bose-symmetrized parton-target coefficient $\mathcal{P}_{1,4}^{q/g}(x,\xi) + \mathcal{P}_{1,4}^{q/g}(-x,\xi)$ with symbolic `DIFF = 0` in **both** DGLAP and ERBL. (By contrast, evaluating the spin-1/2 proton formula at the same $\delta(1-y)$ input differs by an explicit even-in-$\xi$ $\mathcal{O}(\xi^2)$ term $-\frac{\xi}{2}[\mathcal{M}_{qg,1}^{L,+}(x,1,\xi)-\mathcal{M}_{qg,1}^{L,-}(x,1,\xi)] = \xi^2[3(1-x)+(1+2x)\ln x] + \mathcal{O}(\xi^4)$, whose first moment vanishes identically; this demonstrates why the spin-1/2 hadron-level $g\to q$ matching cannot be represented as a single-GPD convolution with the spin-1 parton-target kernel at $\xi\neq 0$.)
2. **Exact $\xi\to 0^+$ forward limits (`DIFF = 0`, all 10 branches):** As $\xi\to 0^+$ ($y > x > 0$), all 10 non-forward kernel branches ($\mathcal{M}_{qq,1}^\pm, \mathcal{N}_{qq}^\pm, \mathcal{M}_{qg,1}^{U,\pm}, \mathcal{M}_{qg,1}^{L,\pm}, \mathcal{N}_{qg}^{L,\pm}$) reduce symbolically (`DIFF = 0`) to the exact forward DGLAP WW convolutions.
3. **Direct 4-GPD proton checks ($\xi=0.35$, generic $\xi$-dependent $H_j, E_j, \tilde H_j, \tilde E_j$):** Comparing our single-$y$ closed-form convolution against direct double-integral evaluation of $L_{\mathrm{can}}^{q,\mathrm{WW}}[\dot H_q,\dot E_q,\dot{\tilde H}_q,\dot{\tilde E}_q]$ at $x\in\{-0.65,-0.15,+0.15,+0.65\}$ gives max errors `1.80e-12` (DGLAP) and `2.36e-7` (ERBL) for $q\to q$, and `4.18e-15` (DGLAP) and `5.97e-8` (ERBL) for $g\to q$.
4. **Exact $\xi$-independent Ji–Tang–Hoodbhoy first-moment sum rule:** Integrating $\dot L_{\mathrm{can}}^{q,\mathrm{WW}}(x,\xi)$ over $x\in[-1,1]$ analytically gives $\int_{-1}^1 dx\,\mathcal{M}_{qq,1}^\pm = -\frac{2}{3}y$, $\int_{-1}^1 dx\,\mathcal{N}_{qq}^\pm = 0$, $\int_{-1}^1 dx\,\mathcal{M}_{qg,1}^{U,\pm} = +\frac{1}{3}$, and $\int_{-1}^1 dx\,\mathcal{M}_{qg,1}^{L,\pm} = \int_{-1}^1 dx\,\mathcal{N}_{qg}^{L,\pm} = 0$ (verified numerically to $6.6\times 10^{-15}\text{–}5.8\times 10^{-14}$ for both $y>\xi$ and $y<\xi$). Hence all $\tilde H_j, \tilde E_j, \partial_\xi\tilde H_j, \partial_\xi\tilde E_j$ terms integrate to zero and
   $$\int_{-1}^1 dx\,\dot L_{\mathrm{can}}^{q,\mathrm{WW}}(x,\xi;\mu) = -\frac{4}{3}C_F J_q(t;\mu) + \frac{2}{3}T_R J_g(t;\mu)$$
   holds identically for all $\xi\in(-1,1)$ (single flavor $q$; summing over $n_f$ flavors reproduces the exact Ji–Tang–Hoodbhoy anomalous dimension matrix).

#### 3.2.4 Explicit Non-Forward Hadron-Level Twist-2 Matching for the Gluon OAM GTMD $\mathcal{F}_{1,4}^g$ ($q\to g$ and $g\to g$, All $\xi$)

For the gluon OAM GTMD in impact-parameter space, define $\mathcal{F}_{1,4}^g(x,\xi,\bm{b};\mu,\zeta) \equiv \frac{4}{M^2}\frac{\partial}{\partial\bm{b}^2}\tilde F_{1,4}^g(x,\xi,\bm{b};\mu,\zeta)$ (whose tree-level small-$|\bm{b}|$ limit is the finite, continuous combination $\mathcal{F}_{1,4}^{g,[0]}(x,\xi;\mu) = \mathcal{F}_{1,4}^{g,\mathrm{WW}} + \mathcal{F}_{3g} = x\,L_{\mathrm{can}}^g - \xi\,L_{\mathrm{SO}}^g$, reducing to $x\,L_{\mathrm{can}}^g$ at $\xi=0$). By the exact gluon GTMD UV and Collins–Soper evolution equations (`1602.06953`, `2502.07576`),
$$\begin{aligned}
\mathcal{F}_{1,4}^g(x,\xi,\bm{b};\mu,\zeta) &= \mathcal{F}_{1,4}^g(x,\xi;\mu) + \frac{\alpha_s(\mu)}{2\pi}\Bigg\{ C_A\left[-\frac{1}{2}L_b^2 + \left(K_g + \ln\frac{\mu^2}{|1-\kappa^2|\zeta} - is\pi\theta(|\kappa|-1)\right)L_b\right]\mathcal{F}_{1,4}^g(x,\xi;\mu) \\
&\qquad - \Big[\dot{\mathcal{F}}_{1,4}^{g,\mathrm{WW}}(x,\xi;\mu) + \dot{\mathcal{F}}_{3g}(x,\xi;\mu)\Big] L_b + \mathcal{R}_{1,4}^g(x,\xi;\mu) \Bigg\} + \mathcal{O}(\alpha_s^2, \bm{b}^2\Lambda_{\mathrm{QCD}}^2),
\end{aligned}$$
where $K_g \equiv \frac{b_0}{2C_A} = \frac{11}{6}-\frac{2n_f T_R}{3C_A}$ and $-\dot{\mathcal{F}}_{3g}L_b$ is governed by BMP09 $\mathbb{H}^+$. Substituting the one-loop non-forward gluon evolution equations of Bertone et al. (`2311.13941`, Eqs. `(eq:PUnp)`–`(eq:PLong)`, verified on smooth proton gluon GPDs at $\xi=0.35$ for momentum conservation and the $n=3$ axial anomalous dimension) into the exact non-forward gluon WW relation of Section 2.4, interchanging $z$- and $y$-integrals yields the universal gluon master-kernel identity
$$\mathcal{H}^+(x,y,\xi) \equiv (x-\xi)^2 \int_x^{\mathrm{sgn}(x-\xi)} dz\left[\frac{2\,V(z,y,\xi)}{(z-\xi)^3} + \frac{\partial_\xi V(z,y,\xi)}{(z-\xi)^2}\right] = (x-\xi)^2 \frac{\partial}{\partial\xi}\!\left[\frac{\mathcal{G}_1^+(x,y,\xi)}{(x-\xi)^2}\right],$$
where $\mathcal{G}_1^+(x,y,\xi) \equiv (x-\xi)^2\int_x^{\mathrm{sgn}(x-\xi)} \frac{dz}{(z-\xi)^2}V(z,y,\xi)$. Writing $H_q^+(y,\xi) \equiv \sum_f[H_{q_f}(y,\xi)-H_{q_f}(-y,\xi)]$ (and analogously $E_q^+$) and $\tilde H_q^+(y,\xi) \equiv \sum_f[\tilde H_{q_f}(y,\xi)+\tilde H_{q_f}(-y,\xi)]$ (and analogously $\tilde E_q^+$), the **explicit hadron-level twist-2 logarithmic coefficient** for the gluon OAM GTMD across all $x\in(-1,1)$ and $0<\xi<1$ is $\dot{\mathcal{F}}_{1,4}^{g,\mathrm{WW}}(x,\xi;\mu) = \frac{1}{2}\big[\dot{\mathcal{F}}_+^{g,\mathrm{WW}}(x,\xi) - \dot{\mathcal{F}}_+^{g,\mathrm{WW}}(-x,\xi)\big]$, with:
$$\begin{aligned}
\dot{\mathcal{F}}_+^{g,\mathrm{WW}}(x,\xi;\mu) &= C_F \int_0^1 dy\,\Big\{ \mathcal{G}_{gq,1}^{U,+}(x,y,\xi)(H_q^++E_q^+)(y,\xi) + \mathcal{G}_{gq,1}^{L,+}(x,y,\xi)\big[-(1-\xi^2)\partial_\xi\tilde H_q^+ + \xi^2\partial_\xi\tilde E_q^+\big](y,\xi) \\
&\qquad + \big[\xi\,\mathcal{G}_{gq,1}^{L,+} - (1-\xi^2)\mathcal{H}_{gq}^{L,+}\big]\tilde H_q^+(y,\xi) + \big[\xi\,\mathcal{G}_{gq,1}^{L,+} + \xi^2\mathcal{H}_{gq}^{L,+}\big]\tilde E_q^+(y,\xi) \Big\} \\
&+ 2C_A \int_0^1 dy\,\Big\{ \mathcal{G}_{gg,1}^{U,+}(x,y,\xi)(H_g+E_g)(y,\xi) + \mathcal{G}_{gg,1}^{L,+}(x,y,\xi)\big[-(1-\xi^2)\partial_\xi\tilde H_g + \xi^2\partial_\xi\tilde E_g\big](y,\xi) \\
&\qquad + \big[\xi\,\mathcal{G}_{gg,1}^{L,+} - (1-\xi^2)\mathcal{H}_{gg}^{L,+}\big]\tilde H_g(y,\xi) + \big[\xi\,\mathcal{G}_{gg,1}^{L,+} + \xi^2\mathcal{H}_{gg}^{L,+}\big]\tilde E_g(y,\xi) \Big\}.
\end{aligned}$$

Both master kernel pairs evaluate in **closed elementary form** (verified in `verify_matching_and_ww.py`):

1. **Quark-to-gluon master kernels $\mathcal{G}_{gq,1}^{U,+}(x,y,\xi)$ and $\mathcal{G}_{gq,1}^{L,+}(x,y,\xi)$ ($y\in[0,1]$, $0<\xi<1$):**
   - For $x > \xi$ (support $y > x$):
     $$\mathcal{G}_{gq,1}^{U,+} = (x-\xi)^2\left[\frac{(y-x)(x-\xi+2y)}{(x-\xi)(y^2-\xi^2)} - \frac{2}{y+\xi}\ln\frac{y-\xi}{x-\xi}\right], \quad \mathcal{G}_{gq,1}^{L,+} = (x-\xi)^2\left[\frac{(y-x)(3\xi-x)}{(x-\xi)(y^2-\xi^2)} + \frac{2}{y+\xi}\ln\frac{y-\xi}{x-\xi}\right].$$
   - For $x < -\xi$ (support $y > -x$):
     $$\mathcal{G}_{gq,1}^{U,+} = (x-\xi)^2\left[-\frac{(x+y)(\xi-x+2y)}{(\xi-x)(y^2-\xi^2)} + \frac{2}{y-\xi}\ln\frac{y+\xi}{\xi-x}\right], \quad \mathcal{G}_{gq,1}^{L,+} = (x-\xi)^2\left[-\frac{(x+y)(3\xi-x)}{(\xi-x)(y^2-\xi^2)} + \frac{2}{y-\xi}\ln\frac{y+\xi}{\xi-x}\right].$$
   - For $|x| < \xi$ and $y > \xi$:
     $$\mathcal{G}_{gq,1}^{U,+} = (x-\xi)^2\left[-\frac{x^2-\xi x+2\xi y}{\xi(\xi-x)(y+\xi)} + \frac{2}{y-\xi}\ln\frac{y+\xi}{2\xi} + \frac{2}{y+\xi}\ln\frac{\xi-x}{2\xi}\right],$$
     $$\mathcal{G}_{gq,1}^{L,+} = (x-\xi)^2\left[-\frac{3\xi-x}{(\xi-x)(y+\xi)} + \frac{2}{y-\xi}\ln\frac{y+\xi}{2\xi} - \frac{2}{y+\xi}\ln\frac{\xi-x}{2\xi}\right].$$
   - For $|x| < \xi$ and $0 < y < \xi$, with elementary integrals $J_P^{<}, J_P^{0}, J_P^{>}$ (implemented verbatim in `verify_matching_and_ww.py`), $\mathcal{G}_{gq,1}^{P,+}$ is assembled piecewise on $-\xi<x<-y$, $|x|<y$, and $y<x<\xi$; all three kernels $\mathcal{G}_{gq,1}^{U,+}, \mathcal{G}_{gq,1}^{L,+}, \mathcal{H}_{gq}^{L,+}$ are **$C^1$-smooth across $y=\xi$** (`value_diff = slope_diff = 0`).

2. **Gluon-to-gluon master kernels $\mathcal{G}_{gg,1}^{U,+}(x,y,\xi)$ and $\mathcal{G}_{gg,1}^{L,+}(x,y,\xi)$ ($y\in[0,1]$, $0<\xi<1$, per $2C_A$):**
   Writing $\mathcal{G}_{gg,1}^{P,+} = (x-\xi)^2\,\mathcal{I}_{gg}^{P,+}$ (with $K_g = b_0/(2C_A)$):
   - For $x > \xi$ (support $y > x$):
     $$\mathcal{I}_{gg}^{U,+} = \frac{K_g}{2(y-\xi)^2} + \frac{\ln(y-x)}{(y-\xi)^2} - \frac{3\ln(y-\xi)}{2(y+\xi)^2} - \frac{\ln(y+\xi)}{2(y-\xi)^2} + \frac{y^2-4\xi y+\xi^2}{(y^2-\xi^2)^2}\ln(x-\xi) + \frac{x^3+3x^2\xi-2x^2y-6x\xi^2-2x\xi y-xy^2+6\xi^2y-\xi y^2+2y^3}{2(x-\xi)(y^2-\xi^2)^2},$$
     $$\mathcal{I}_{gg}^{L,+} = \frac{K_g}{2(y-\xi)^2} + \frac{\ln(y-x)}{(y-\xi)^2} + \frac{3\ln(y-\xi)}{2(y+\xi)^2} - \frac{\ln(y+\xi)}{2(y-\xi)^2} - \frac{2(y^2-\xi y+\xi^2)}{(y^2-\xi^2)^2}\ln(x-\xi) + \frac{2y(x-y)(x-2\xi)}{(x-\xi)(y^2-\xi^2)^2}.$$
   - For $x < -\xi$ (support $y > -x$) and $|x|<\xi$ ($y>\xi$ and the Fubini-regularized $0<y<\xi$ subregions `2Bl`, `2Bm`, `2Bg`), all closed-form elementary expressions are constructed explicitly in `verify_matching_and_ww.py` (`hadron_g_to_g`).

3. **Forward ($\xi\to 0^+$) limit and verification of all four non-forward gluon matching checks:**
   - **Forward ($\xi\to 0^+$) limit (`DIFF = 0` for all 8 branches):** As $\xi\to 0^+$ ($y>x>0$), $\mathcal{F}_{1,4}^g(x,0) = x\,L_{\mathrm{can}}^g(x,0)$ and all 8 branches ($\mathcal{G}_{gq,1}^{U,+}, \mathcal{H}_{gq}^{L,+}, \mathcal{G}_{gg,1}^{U,+}, \mathcal{H}_{gg}^{L,+}$ for $x>\xi$ and $-x<-\xi$) reduce symbolically (`DIFF = 0`) to:
     $$\dot L_{\mathrm{can}}^{g,\mathrm{WW}}(x,0) = C_F\int_x^1 dy\left[\mathcal{M}_{gq,U}(w)(H_q^++E_q^+) + \frac{1}{y}\mathcal{M}_{gq,L}(w)\tilde H_q^+\right] + \int_x^1\frac{dy}{y}\left[\left(2C_A\mathcal{M}_{gg,U}(w)+\frac{b_0}{2}w\right)(H_g+E_g) + \frac{1}{y}\left(2C_A\mathcal{M}_{gg,L}(w)-b_0 w\right)\tilde H_g\right],$$
     with $w=x/y$, $\mathcal{M}_{gq,U}(w) = 2-w-w^2+2w\ln w$, $\mathcal{M}_{gq,L}(w) = -4+4w-2w\ln w$, $\mathcal{M}_{gg,U}(w) = 1-\frac{w}{2}-w^2+\frac{w^3}{2}+w\ln[w(1-w)]$, and $\mathcal{M}_{gg,L}(w) = -4+4w-2w\ln[w(1-w)]$. On generic smooth proton GPDs ($n_f=3$), this forward formula matches direct double-integral DGLAP+WW evolution to $\le 4.29\times 10^{-13}$ and its first moment reproduces $\int_0^1 dx\,\dot L_{\mathrm{can}}^{g,\mathrm{WW}}(x,0) = \frac{4}{3}C_F J_q - \frac{3}{2}C_F\Delta\Sigma_q - \frac{2}{3}n_f T_R J_g - \frac{b_0}{2}\Delta G$ to `2.73e-14`.
   - **Exact parton-target reductions at $\xi\neq 0$ (`DIFF = 0`, DGLAP & ERBL):** Evaluating at $y=1$ reproduces $\mathcal{P}_{1,4}^{g/q}(x,\xi)$ (spin-1/2 quark target, Bose-symmetrized in ERBL) and $\mathcal{P}_{1,4}^{g/g}(x,\xi)$ (spin-1 gluon target, Bose-symmetrized in ERBL, with $K_g$ cancelling identically!) with symbolic `DIFF = 0` in both DGLAP and ERBL.
   - **Direct 4-GPD proton checks at $\xi=0.35$ (DGLAP & ERBL):** Comparing our closed-form single-$y$ convolutions against direct double-integral evolution of all four GPDs ($H_j, E_j, \tilde H_j, \tilde E_j, \partial_\xi\tilde H_j, \partial_\xi\tilde E_j$) at $x\in\{-0.65, -0.15, +0.15, +0.65\}$ agrees to `4.67e-15` (DGLAP) and `2.35e-10` (ERBL) for $q\to g$, and `1.74e-8` (DGLAP) and `1.27e-5` (ERBL) for $g\to g$ (via exact outer Leibniz $\xi$-differentiation across the integrable $\ln|z+\xi|$ endpoint).

### 3.3 Exact $d=4-2\epsilon$ Finite $\bm{b}$-Space Parton-Target Residuals and Bertone et al. (2025) Cross-Check

In $d=4-2\epsilon$ dimensions, the $\bm{b}$-space integral $I^m(\bm{b},\bm{q}_1,\bm{q}_2) = 4\pi\int\frac{d^{2-2\epsilon}\bm{k}}{(2\pi)^{2-2\epsilon}}e^{-i\bm{k}\cdot\bm{b}}\frac{k^m}{(\bm{k}-\bm{q}_1)^2(\bm{k}-\bm{q}_2)^2} = -ib^m\int_0^1 d\alpha\,e^{-i\bm{q}_\alpha\cdot\bm{b}}K_0(|\bm{b}|M_\alpha)$ is UV-finite for $|\bm{b}|>0$ and $\bm{\Delta}_\perp\neq 0$, yielding $-\ln(\mu^2\bm{b}^2/b_0^2) - \ln(M_\alpha^2/\mu^2)$ at small $|\bm{b}||\bm{\Delta}_\perp|$. In the collinear subtraction integral $J_{\mathrm{col}}^{mj}$, the factor $(1-\epsilon)$ from $d_\perp/2 = 1-\epsilon$ cancels $1/(2-2\epsilon)$ identically, leaving $\frac{\delta^{mj}}{8\pi}(\frac{1}{\epsilon_{\overline{\mathrm{MS}}}} - \ln\frac{M_\alpha^2}{\mu^2})$. Hence $\ln(M_\alpha^2/\mu^2)$ and the $\bm{\Delta}_\perp$-dependent finite integrals $I_{D/E}(x,\xi)$ cancel identically between bare $\bm{b}$-space and collinear subtraction, leaving $-A_0\ln(\mu^2\bm{b}^2/b_0^2) - A_1$:

- **$q\to q$ (scheme-independent, $\mathrm{HV}=\mathrm{CDR}$):** Using $8\times 8$ Clifford algebra ($\Gamma_\mu = \sigma_3\otimes\gamma_\mu$, $\Gamma_E = i\sigma_1\otimes\mathbb{I}_4$), the $k_{-2\epsilon}^2$ coefficient vanishes identically in both the $d=4$ and $\mathcal{O}(\epsilon)$ pieces, and $A_1/A_0 = +(1-x)/(1+x)$ (`3/17` at $(x,\xi)=(7/10,3/10)$, `9/11` at ERBL $(1/10,3/10)$). On an on-shell quark target (where tree-level $L_{\mathrm{can}}^{q/q,[0]}=0$, so no virtual/rapidity $\delta(1-x)$ term arises),
  $$\mathcal{C}_{1,4}^{q/q,[1]}(x,\xi,\bm{b};\mu) = C_F\,\mathcal{K}(x,\xi)\left[(1+x)\ln\frac{\mu^2\bm{b}^2}{b_0^2} + (1-x)\right] \qquad \left(\times\frac{\alpha_s}{2\pi}\right).$$
  **Exact cross-check vs Bertone et al. (`JHEP05(2025)183`, `2502.07576`) Table 1:** Substituting $y=x$, $\kappa=\xi/x$ into $r_{q/q}^{U/U,[1]}(y,\kappa) = C_F\frac{1+\kappa}{\kappa(1+\kappa y)}$ (at $\alpha_s/(4\pi)$) and dividing by 2 (to $\alpha_s/(2\pi)$) gives $R_{q/q}^{U/U,[1]}(x,\xi) = C_F\mathcal{K}(x,\xi)$ identically in both DGLAP and ERBL (`diff = 0`). Therefore:
  $$R_{1,4}^{q/q,[1]}(x,\xi) = (1-x)\,R_{q/q}^{U/U,[1]}(x,\xi).$$
- **$g\to q$ (HV scheme):** $8\times 8$ Clifford trace yields zero $k_{-2\epsilon}^2$ coefficient (`qg_ke2 = 0`), so $R_{1,4}^{q/g,[1],\mathrm{HV}}(x,\xi) = 0$. (In CDR, averaging over $d-2=2-2\epsilon$ gluon helicities requires specifying the $d$-dimensional $\epsilon_T^{ij}$ projector convention; see Section 6.)
- **$q\to g$:** $8\times 8$ check gives `c4_ke2 = 0` ($R_{1,4}^{g/q,[1],\mathrm{HV}}(x,\xi) = 0$), while summing the measured gluon index over $d-2 = 2-2\epsilon$ dimensions gives `(-2*cE_0)/c4_0 = 40/82 = (x^2-\xi^2)/(2x-x^2-\xi^2)` at $(7/10,3/10)$, so $R_{1,4}^{g/q,[1],\mathrm{CDR}}(x,\xi) = C_F\,\mathcal{K}(x,\xi)(x^2-\xi^2)$ (consistent with $xP_{gq}(x,\epsilon)=1+(1-x)^2-\epsilon x^2$ at $\xi=0$).
- **$g\to g$ (5D $d=4-2\epsilon$ proof in $A^+=0$ light-cone gauge):** In $A^+=0$ gauge, ghosts decouple, collinear Wilson lines equal unity, and the 4-gluon contact term is $\bm{k}_\perp$-independent (contributing `0` to $F_{1,4}^{g/g}$ in all dimensions $d$), so the 3-gluon ladder diagram is complete. Locking the $n_\epsilon = -2\epsilon$ extra-dimensional multiplicity and sign via the exact CDR theorem that $x P_{gg}^{\mathrm{CDR}}(x,\epsilon)$ has zero $\mathcal{O}(\epsilon)$ term (`err = 4.16e-17` at $x=0.6$), symbolic 5D evaluation at both DGLAP $(7/10, 3/10)$ and ERBL $(1/10, 3/10)$ proves $\partial c_{4\mathrm{D}}/\partial k_\varepsilon = \partial c_{\mathrm{ex}}/\partial k_\varepsilon = 0$ and zero mixed `(4d,ex)/(ex,4d)` contractions, giving $R_{1,4}^{g/g,[1],\mathrm{HV}}(x,\xi) = 0$ in HV and the exact closed-form CDR residual (ratio $(-2c_{\mathrm{ex}})/c_{4\mathrm{D}} = 6/55$ at $(7/10,3/10)$ and $-18/23$ at $(1/10,3/10)$):
  $$R_{1,4}^{g/g,[1],\mathrm{CDR}}(x,\xi) = 2C_A\,\mathcal{K}(x,\xi)\,\frac{(1-x)(x^2-\xi^2)}{1-\xi^2} \qquad \left(\times\frac{\alpha_s}{2\pi}\right).$$

### 3.4 ERBL Bessel Structure, $x=+\xi$ Gluon-Pole Behavior, and RG Consistency

- **ERBL mass-squared ($|x|<\xi$):** Closing on $l_2^2=0$ yields $M_\alpha^2/\bm{\Delta}_T^2 = A\alpha(1-\alpha) + B\alpha > 0$ with $A = \frac{(x+\xi)^2}{4\xi^2(1+\xi)^2}$ and $B = \frac{\xi^2-x^2}{4\xi^2(1-\xi^2)}$ (no pinch singularity; continuous with DGLAP at $x=+\xi$). The exact integral $I_E(x,\xi) = \int_0^1 d\alpha\ln[A\alpha(1-\alpha)+B\alpha] = -2 + \ln(A+B) - \frac{1-r}{r}\ln(1-r)$ ($r=A/(A+B)$) agrees with `scipy.integrate.quad` to `4.44e-16` at $(0.1, 0.3)$, and the small-$b$ asymptotic of $\int_0^1 d\alpha\,K_0(bM_\alpha)$ agrees to `2.72e-5` at $b=0.01$.
- **T-odd gluon-pole behavior at $x=+\xi$:** For $q\to q$ and $g\to q$ (quark GTMD), $F_{1,4}$ is regular and T-even at $x=\pm\xi$. For $q\to g$ and $g\to g$ (gluon GTMD), $\mathcal{P}_{1,4}^{g/q}(\xi,\xi) = -C_F\frac{2\xi(1-\xi)}{1+\xi}$ and $\mathcal{P}_{1,4}^{g/g}(\xi,\xi) = -2C_A\frac{2\xi}{(1+\xi)^2}$ are **nonzero** at $x=+\xi$. Hence dividing by $(x\mp\xi + is\delta)$ to form $L_{\mathrm{can}}^g$ generates a genuine T-odd gluon-pole term $\propto is\pi\delta(x\mp\xi)$.
- **RG consistency:** Differentiating the parton-target coefficient gives $\mu^2\frac{d}{d\mu^2}\left(\frac{\alpha_s}{2\pi}\mathcal{C}_{1,4}^{i/j,[1]}\right) = -\frac{\alpha_s}{2\pi}\mathcal{P}_{1,4}^{i/j}(x,\xi)$, which cancels $+\mu^2\frac{d}{d\mu^2}L_{\mathrm{can}}^{i/j,\mathrm{WW}}(\mu)$ (quark channels) and $+\mu^2\frac{d}{d\mu^2}\mathcal{F}_{1,4}^{g/j,\mathrm{WW}}(\mu)$ (gluon channels) identically in **all four** channels ($q\to q, g\to q, q\to g, g\to g$) across both DGLAP and ERBL (`DIFF = 0`). At the hadron level (Section 3.2), the twist-2 logarithms cancel $-\mu^2\frac{d}{d\mu^2}L_{\mathrm{can}}^{q,\mathrm{WW}}(\mu)$ and $-\mu^2\frac{d}{d\mu^2}\mathcal{F}_{1,4}^{g,\mathrm{WW}}(\mu)$ identically, the genuine twist-3 logarithms cancel $-\mu^2\frac{d}{d\mu^2}L_{3q}(\mu)$ and $-\mu^2\frac{d}{d\mu^2}\mathcal{F}_{3g}(\mu)$ via BMP09 $\mathbb{H}^+$ (Section 4), and the universal Sudakov/rapidity terms reproduce $\frac{1}{2}\gamma_F^{q,g}(\mu,\zeta)$.

---

## 4. Pillar 2: Non-Forward One-Loop Twist-3 Evolution (BMP09 $\mathbb{H}^+$)

### 4.1 Numerical Method and Exact Zero-Coordinate Fixes

[evolve_t3_nonforward.py](file://evolve_t3_nonforward.py) discretizes the shifted hexagon $u_1+u_2+u_3=2\xi$, $-(1-\xi)\le u_k \le 1+\xi$, with uniform spacing $\Delta x = 2/(N_x-1)$ (commensurate with $\xi\in\{0.0, 0.1, 0.3, 0.5\}$ for $N_x\in\{41, 81, 121, 161\}$), precomputes dense two-particle matrices along every constant-$u_k$ slice, and integrates $\partial_{t_P}(\mathfrak{S}^+,\mathfrak{F}^+)=-\mathbb{H}^+(\mathfrak{S}^+,\mathfrak{F}^+)$ with classical RK4.

Three technical ingredients are essential for clean non-forward convergence:
1. **Analytic boundary tails in $\widehat{\mathbb{H}}$:** Outside $[u_{\min}, u_{\max}]$, $\phi(v)=0$, so $\int_{u_{\mathrm{bnd}}}^{\pm\infty}\frac{u/v}{v-u}\,dv = -\ln(1-u/u_{\mathrm{bnd}})$ is added analytically on the diagonal.
2. **Trapezoidal half-weights** at interior Heaviside discontinuities $v_i=u_i$ in `Theta_arr` and `K_He1`.
3. **Exact zero-coordinate limits (0/88 mismatches):** Guarding `tA,tB,tC,tD,tE,tF` with $|u_1|,|u_2|\ge 10^{-12}$ and supplying exact analytical limits at $u_1=0$ or $u_2=0$ for `Hp(1,1)`, `Hp(1.5,1)`, `Hm(1.5,1)`, `Hp(1.5,1.5)`, `tHp(1.5,1.5)`, `Hm(1.5,1.5)`, `V13-`, `W+`, `W-`, and `dW` eliminates a subtle $2\times$ double-counting spike along $u_2=0$ at $\xi\neq 0$ (which previously caused a 1% dip at $\xi=0.3, N_x=121$ where $u[Z]=0$ exactly vs $1.1\times 10^{-16}$ at $N_x=81,161$).

**Initial conditions (exact BMP09 symmetry for all $\xi$):** Writing $f_u(u_1,u_2,u_3) = g(u_1,u_3)\prod_{k=1}^3(u_k-u_{\min})(u_{\max}-u_k)$ with $g=\frac{1}{10}$ (IC 1), $-u_1 u_3$ (IC 2), $u_1^2 u_3^2$ (IC 3), and $M_u(a,b,c)=(c^2-a^2)f_u(a,b,c)$, we set
$$S^+ = -2u_2 f_u(u_1,u_2,u_3), \qquad F^+ = M_u(u_1,u_2,u_3) - M_u(u_1,u_3,u_2) + M_u(u_2,u_1,u_3).$$
At $\xi=0$, this reduces identically to HY19 Eqs. `(eqn:init_phiF)–(eqn:init_MF)` (with exact analytical $L_{\mathrm{pot}}(1)$: IC 1 $= 47/200 = 0.235000$, IC 2 $= 781/4200 = 0.185952$, IC 3 $= 1313/18900 = 0.069471$). For all $\xi$, $P_{23}F^+=-F^+$ holds to $\sim 10^{-15}$ both before and after evolution.

### 4.2 Validation: BMP09 Eigenvalues, HY19 Table 1, and Cusp Anomalous Dimensions

**BMP09 dual/moment eigenvalue checks ($N_x=81$, $N_c=3$, $n'_f=2$, all-positive slice $s=0.6$):**

| Kernel | Exact | $\xi=0.0$ (rel. err.) | $\xi=0.3$ (rel. err.) |
|---|---|---|---|
| $\widehat{\mathbb{H}}_{12}^{(qF)}$ | $2.500000$ | $2.499879$ ($0.005\%$) | $2.499955$ ($0.002\%$) |
| $\widehat{\mathbb{H}}_{13}^{(qq)}$ | $2.000000$ | $1.999879$ ($0.006\%$) | $1.999955$ ($0.002\%$) |
| $\mathbb{H}_{12}^{+(qF)}$ | $0.333333$ | $0.333662$ ($0.098\%$) | $0.333662$ ($0.098\%$) |
| $\mathbb{H}_{13}^{+(qq)}$ | $0.500000$ | $0.500000$ ($0.000\%$) | $0.500000$ ($0.000\%$) |
| $\mathbb{H}_{12}^{-(qF)}$ | $0.166667$ | $0.166338$ ($0.197\%$) | $0.166338$ ($0.197\%$) |
| $\mathbb{H}_{13}^d$ | $0.166667$ | $0.166377$ ($0.174\%$) | $0.166377$ ($0.174\%$) |
| $\mathbb{H}_{23}^{e,1}$ | $0.500000$ | $0.500000$ ($0.000\%$) | $0.500000$ ($0.000\%$) |
| $\widehat{\mathbb{H}}_{12}^{(ff)}$ | $3.000000$ | $2.999879$ ($0.004\%$) | $2.999955$ ($0.002\%$) |
| $\mathbb{H}_{12}^{+(ff)}$ | $0.208333$ | $0.208990$ ($0.315\%$) | $0.208990$ ($0.315\%$) |
| $\tilde{\mathbb{H}}_{12}^{+(ff)}$ | $0.041667$ | $0.041667$ ($0.000\%$) | $0.041667$ ($0.000\%$) |
| $\mathbb{H}_{12}^{-(ff)}$ | $0.041667$ | $0.041667$ ($0.000\%$) | $0.041667$ ($0.000\%$) |
| $\mathbb{H}_{QQ}^+(\mathrm{SG})$ (2D) | $9.888889$ ($89/9$) | — | $9.878119$ ($0.109\%$) |
| $\mathbb{H}_{FF}^+(1)$ (2D) | $13.333333$ ($40/3$) | — | $13.292203$ ($0.308\%$) |

Off-diagonal `scipy.integrate.quad` checks: $\int V_{13}^+ = -1.46\times 10^{-12}$ (exact $0$), $\int u_1 V_{13}^+ = 0.2500000000$ (exact $1/4$), $\int V_{13}^- = -7.95\times 10^{-13}$ (exact $0$), $\int u_1 V_{13}^- = 0.0833333333$ (exact $1/12$), $W^\pm$ antisymmetry $= 0.0$.

**Benchmark vs HY19 Table 1 ($\xi=0.0$, $\mu_0^2=1\to 10\text{ GeV}^2$, $n_f=3$, $\Lambda_{\mathrm{LO,GRV98}}=0.204\text{ GeV}$, $n'_f=2$ in kernels, $N_x=121$, $\Delta t=0.002$):**

| Quantity | IC 1 | IC 2 | IC 3 |
|---|---|---|---|
| $L_{\mathrm{pot}}(1)$ exact / ours / HY19 | `0.23500` / `0.23498` / `0.234` | `0.18595` / `0.18589` / `0.185` | `0.06947` / `0.06942` / `0.069` |
| $L_{\mathrm{pot}}(10)$ ours / HY19 | `0.16648` / `0.162` (`2.8%`) | `0.08072` / `0.077` (`4.8%`) | `0.03352` / `0.032` (`4.8%`) |
| $\int (L_{3q}+L_{3g,S})$ at $\mu^2=10$ (HY19) | `+6.67e-6` (`+1.4e-4`) | `+3.21e-5` (`-7.0e-4`) | `+2.00e-5` (`-2.0e-4`) |
| $\int L_{3g,F}$ at $\mu_0^2=1 \to \mu^2=10$ | `+1.19e-5 -> +6.30e-6` | `+6.98e-5 -> +1.61e-5` | `+4.86e-5 -> +9.05e-6` |
| Symmetry errors (`symS`, `symF`) | `8.98e-15`, `8.45e-16` | `6.02e-15`, `2.86e-15` | `6.47e-15`, `4.89e-15` |

The remaining 2–5% gap in $L_{\mathrm{pot}}(10)$ vs HY19 Table 1 is **not** a time-step error (at $N_x=81$, $\Delta t=0.004, 0.002, 0.001, 0.0005$ give `0.0816891003, 0.0816891013, 0.0816891014, 0.0816891014`) and is monotonically shrinking with $N_x$ (see Table below: IC 2 moves `0.08322 -> 0.08169 -> 0.08072 -> 0.08013` as $N_x=41\to 161$, resolving the sharp cusp developed at $u_2\to 0$; while the sum-rule residuals converge as $\mathcal{O}(\Delta x^2)$, $L_{\mathrm{pot}}(10)$ itself converges roughly as $\mathcal{O}(\Delta x)$ — linear extrapolation in $\Delta x$ from $N_x=81,121,161$ gives `~0.0786` (`~0.0784` from $121,161$). HY19 used $N_x=2001$ and also inherited `t3evol.cpp:394`'s minor $-0.0006$ bias on IC 2 plus the charm threshold in `t3evol.cpp` where $t_P$ is `0.06101` at $m_c=1.4\text{ GeV}$ vs pure $n_f=3$ `0.06053`, explaining HY19's `0.077`).

**Effective anomalous dimensions $A_n(12), D_n(12)$ at $\xi=0.0$ ($n'_f=2$, $N_x=121$, HY19 Eq. `(eqn:evol)`):** At moderate $n=2\text{–}6$, $A_n$ (`-3.93, -4.07, -4.36, -4.63, -4.85`) and $D_n$ (`-7.48, -10.45, -12.60, -14.44, -16.13`) follow the expected twist-2 logarithmic slope of $\gamma_{qq}^{n+1}$ (`-2.78` to `-4.89`) and $\gamma_{gg}^{n+1}$ (`-4.87` to `-10.50`) qualitatively with non-universal constant offsets. At $n\ge 8$, the moment-inversion matrix becomes ill-conditioned (`cond = 35.9` at $n=8$, `54.6` at $n=10$) and $x^n$ peaks within a few $\Delta x=1/60$ of $x=1$, so higher $n$ would require a finer/logarithmic grid (noted honestly in Section 6).

### 4.3 Convergence Table ($\xi=0.0$ and $\xi=0.3$, $1\to 10\text{ GeV}^2$, $n'_f=2$, $\Delta t=0.002$)

| $\xi$ | $N_x$ | IC 1 $L_{\mathrm{pot}}(10)$ | IC 2 $L_{\mathrm{pot}}(10)$ | IC 3 $L_{\mathrm{pot}}(10)$ | IC 2 $\sum_{q,gS}$ | IC 2 $L_{3g,F}^1$ |
|---|---|---|---|---|---|---|
| `0.0` | 41 | `0.16772` | `0.08322` | `0.03426` | `+2.48e-4` | `+1.28e-4` |
| `0.0` | 81 | `0.16713` | `0.08169` | `0.03382` | `+6.97e-5` | `+3.52e-5` |
| `0.0` | 121 | `0.16648` | `0.08072` | `0.03352` | `+3.21e-5` | `+1.61e-5` |
| `0.0` | 161 | `0.16603` | `0.08013` | `0.03333` | `+1.84e-5` | `+9.19e-6` |
| `0.3` | 41 | `0.13671` | `0.04225` | `0.03479` | `+1.84e-4` | `+5.29e-5` |
| `0.3` | 81 | `0.13688` | `0.04229` | `0.03515` | `+5.22e-5` | `+1.44e-5` |
| `0.3` | 121 | `0.13673` | `0.04216` | `0.03518` | `+2.41e-5` | `+6.67e-6` |
| `0.3` | 161 | `0.13667` | `0.04211` | `0.03519` | `+1.38e-5` | `+3.73e-6` |

Both sum-rule residuals converge cleanly as exact $\mathcal{O}(\Delta x^2)$ (factor $\approx 4$ when doubling $N_x-1$), while $L_{\mathrm{pot}}(10)$ itself converges roughly as $\mathcal{O}(\Delta x)$ at $\xi=0$ (due to the developing cusp at $u_2\to 0$); at $\xi=0.3$, $L_{\mathrm{pot}}(10)$ changes by `0.04%–0.12%` between $N_x=121$ and $N_x=161$. Time-step convergence at $\xi=0, N_x=81$, IC 2: $\Delta t = 0.004 \to 0.0816891003$, $0.002 \to 0.0816891013$, $0.001 \to 0.0816891014$, $0.0005 \to 0.0816891014$.

### 4.4 Production Non-Forward Evolution Results ($N_x=121$, $\Delta t=0.002$, physical $n'_f = n_f$)

**Table A: $L_{\mathrm{pot}}(\xi;\mu^2)$ evolution from $\mu_0^2=1\to 10\text{ GeV}^2$ ($n_f=n'_f=3$, $\Lambda=0.204\text{ GeV}$, singlet)**

| $\xi$ | IC 1 ($1\to 10$, ratio) | IC 2 ($1\to 10$, ratio) | IC 3 ($1\to 10$, ratio) | IC 1 $\int S^+(x,x,\xi)\,dx$ ($1\to 10$) | Max $|L_{3g,F}^1(10)|$ | Max $|P_{23}F+F|$ |
|---|---|---|---|---|---|---|
| `0.0` | `0.23498 -> 0.16011` (`0.681`) | `0.18589 -> 0.07680` (`0.413`) | `0.06942 -> 0.03192` (`0.460`) | `0 -> +9.59e-19` | `1.55e-5` | `4.88e-15` |
| `0.1` | `0.23332 -> 0.15395` (`0.660`) | `0.17372 -> 0.07356` (`0.423`) | `0.06770 -> 0.03314` (`0.490`) | `0 -> +3.47e-03` | `1.42e-5` | `3.66e-15` |
| `0.3` | `0.22038 -> 0.13199` (`0.599`) | `0.08201 -> 0.04130` (`0.504`) | `0.05811 -> 0.03402` (`0.585`) | `0 -> +6.68e-03` | `6.42e-6` | `6.92e-15` |
| `0.5` | `0.19633 -> 0.10566` (`0.538`) | `-0.07342 -> -0.01902` (`0.259`) | `0.05807 -> 0.02903` (`0.500`) | `0 -> +5.37e-03` | `4.51e-6` | `3.27e-15` |

Note the striking **non-forward T-odd gluon-pole generation**: starting from pure $\Phi_F$ (IC 1, where $S^+(x,x,\xi;\mu_0^2)\equiv 0$), evolution generates a purely odd $\tilde\Phi_F(x,x,0)$ at $\xi=0$ ($\max|S^+(x,x,0)|=0.0348$, integral `9.59e-19` by $PT$), whereas for $\xi\neq 0$ the integrated T-odd gluon pole turns on dynamically (`+3.47e-3`, `+6.68e-3`, `+5.37e-3` at $\xi=0.1, 0.3, 0.5$; for IC 2 it reaches `-1.54e-2` at $\xi=0.5$). With an explicit $\xi$-odd initial term $\Delta S^+ = 0.2\xi\prod_k(u_k-u_{\min})(u_{\max}-u_k)$ added to IC 1, $\int S^+(x,x,\xi)\,dx$ evolves from `0.0211 -> 0.0216` ($\xi=0.1$), `0.0582 -> 0.0517` ($\xi=0.3$), and `0.0800 -> 0.0575` ($\xi=0.5$).

**Table B: Flavor-singlet vs flavor-nonsinglet $L_{\mathrm{pot}}(\xi;\mu^2)$ from $\mu_0^2=2\to 12\text{ GeV}^2$ ($n_f=n'_f=4$, $\Lambda=0.175\text{ GeV}$)**, with effective exponent $\gamma_{\mathrm{eff}}(\xi,\mu^2)$ defined by HY19 Eq. `(ga)`: $L_{\mathrm{pot}}(\mu^2)=L_{\mathrm{pot}}(\mu_0^2)\left(\frac{\ln(\mu_0^2/\Lambda^2)}{\ln(\mu^2/\Lambda^2)}\right)^\gamma$.

| $\xi$ | IC 2 S ratio ($\gamma_{\mathrm{eff}}(12)$) | IC 2 NS ratio ($\gamma_{\mathrm{eff}}(12)$) | IC 3 S ratio ($\gamma_{\mathrm{eff}}(12)$) | IC 3 NS ratio ($\gamma_{\mathrm{eff}}(12)$) |
|---|---|---|---|---|
| `0.0` | `0.5364` (`1.746`) | `0.6044` (`1.411`) | `0.5674` (`1.588`) | `0.6406` (`1.248`) |
| `0.1` | `0.5374` (`1.740`) | `0.6026` (`1.419`) | `0.5873` (`1.491`) | `0.6599` (`1.165`) |
| `0.3` | `0.5750` (`1.551`) | `0.6174` (`1.351`) | `0.6727` (`1.111`) | `0.7435` (`0.831`) |
| `0.5` | `0.4345` (`2.336`) | `0.4991` (`1.948`) | `0.6141` (`1.367`) | `0.6832` (`1.068`) |

Across **every** skewness and initial condition, flavor-singlet evolution suppresses $L_{\mathrm{pot}}$ more strongly than flavor-nonsinglet (due to $q\leftrightarrow ggg$ mixing), and $\gamma_{\mathrm{eff}}$ remains strictly larger than the asymptotic WW subleading exponent $\frac{2(16+3n_f)}{9b_0}\approx 0.75$ at $n_f=4$ (HY19 Eq. `(sub)`), while exhibiting clear $\xi$- and $\mu$-dependence (full 7-scale trajectories at $\mu^2\in\{2,3,4,6,8,10,12\}\text{ GeV}^2$ are in [evolution_results.json](file://evolution_results.json)). At $\xi=0.5$, IC 2 changes sign at $\mu_0^2$ (`-0.0734`) because the factor $-u_1 u_3$ changes sign over the shifted hexagon, producing the larger effective exponent `2.34` (S) / `1.95` (NS).

---

## 5. Exact Summary of All Verification Checks

1. **Symbolic & numerical Pillar 1A/1B, Aslan/Kivel equivalence, and all-4-channel hadron-level matching checks** (`verify_matching_and_ww.py`, 88.1 s):
   - Massive Dirac quark EoM$_V$, EoM$_A$ at $m=2/5, \xi=3/10$: `0`; $\tilde H/\tilde E$ coefficients `91/100`, `-9/100`.
   - Quark $L_+^{q,\mathrm{WW}}$ continuity at $x\to\xi^\pm$: `-16735901/40000000` (exact both sides).
   - **Aslan et al. (`1802.06243`) & Kivel et al. (`hep-ph/0007315`) equivalence:** `dirac_1a_check = 0`; `kivel_0007315_ibp_diff = 0`; exact dictionary $V = H+E+G_2+2(1-\xi^2)G_4$, $A = \xi(\tilde E+\tilde G_1)+\xi(\tilde H+\tilde G_2)+2(1-\xi^2)\tilde G_3$; Eqs. (67)–(74) vs (61)–(64) diffs `0`; $W_+^{\mathrm{WW}}$ after IBP vs ours: `local_term = 0`, `inv1_integrand = 0`, `inv2_integrand = 0`; $\xi\to 0$ $\int_0^1 dx\,x\,G_4^{\mathrm{WW}} = 0$ and $L_{\mathrm{can}}$ diff `0`; at $\xi=0.35$, $G_2^{\mathrm{WW}}$ jump `-1.971018` vs $L_{\mathrm{can}}^{q,\mathrm{WW}}$ jump `0`.
   - Scalar Yukawa chirality-flip $\tilde H_Y=-H_Y$: `DIFF = 0` for $n=1\text{–}4$ and $x$-space DGLAP & ERBL.
   - Non-forward $L_{3q}^1(\xi)+L_{\mathrm{pot}}(\xi) = -3.21\times 10^{-10}$, $L_{3q,\mathrm{SO}}^1(\xi)+L_{\mathrm{pot,SO}}(\xi) = -2.24\times 10^{-11}$ ($\xi=0.35$).
   - 8 free-gluon EoM/LIR identities: `0`; fixed-$\xi$ gluon $L_+^{g,\mathrm{WW}}$ moments `n2_err=3.11e-14`, `n3_err=1.88e-13`; symmetric pole limit `-0.161705` / `-0.161967` vs exact `-0.161836`.
   - **Parton-target 1-loop checks (all 4 channels match exact non-forward WW with `DIFF = 0`):**
     - `q->q`: `WW_diff_D=0`, `WW_diff_E=0`, Bertone Table 1 match `D=0, E=0`, $8\times 8$ $d=4-2\epsilon$ ratio `3/17` (`ke^2=0`), ERBL $I_E$ err `4.44e-16`, $K_0$ asymptotic err ($b=0.01$) `2.72e-5`.
     - `g->q`: `WW_diff_D=0` (all $\xi$), `WW_diff_E=0` ($\xi=3/10$), $8\times 8$ `ke^2=0` (`R14_HV=0`), $\xi$-indep $m_1(H)=1/3, m_0(\tilde H)=0, m_1(\tilde H)=1/6$.
     - `q->g`: `WW_diff_D_all_xi=0`, `WW_diff_E_all_xi=0`, `WW_diff_xi0=0`, `PV_m1_errs=[1.11e-16, 2.22e-16]`, $J_{g/q}=[0.6666666666666666, 0.6666666666666665]$, $8\times 8$ CDR ratio `20/41` (`c4_ke2=0`).
     - `g->g`: `WW_diff_D_all_xi=0`, `WW_diff_E_all_xi=0` (including the 4-gluon ERBL contact term in $H_{g/g}^E,\tilde H_{g/g}^E$), `WW_diff_xi0=0`, double-gauge $A^+=0$ (with instantaneous gluon) vs analytic (and Feynman+WR/WL): `max_err H=6.66e-16`, `tH=1.11e-15`, `F=2.18e-12`, 5D $d=4-2\epsilon$ proof (`P_gg` CDR $\mathcal{O}(\epsilon)$ err `4.16e-17`, `ke^2=0`, $R_{1,4}^{g/g,\mathrm{HV}}=0$, CDR ratios `6/55` at DGLAP $(7/10,3/10)$ and `-18/23` at ERBL $(1/10,3/10)$), spin conservation exact for both quark and gluon targets.
   - **Hadron-level 1-loop logarithmic matching checks (all 4 channels, arbitrary $\xi$):**
     - Bertone et al. (`2311.13941`) twist-2 GPD evolution cross-checks: single-flavor $V_{qq}$ `max_err = 3.11e-15`, `m0_err = 9.69e-16`, `m1_err = 1.29e-14`; $V_{gg}$ at $\xi=0.35$ `U_mom_sumrule_err = 2.24e-13`, `L_m1_anomalous_dim_err = 3.28e-13`.
     - Hadron $q\to q$: parton-target reduction `DGLAP = 0`, `ERBL = 0`; 4-GPD proton single- vs double-integral errors at $\xi=0.35$: `1.80e-12` ($x=-0.65$), `2.35e-7` ($x=-0.15$), `2.36e-7` ($x=+0.15$), `8.44e-13` ($x=+0.65$); Ji sum-rule moment errors at $y=0.65$: `6.55e-15` ($\mathcal{M}_{qq,1}^+$), `2.18e-14` ($\mathcal{N}_{qq}^+$).
     - Hadron $g\to q$: $C^1$ smoothness at $y=\xi$ (`value_diff = slope_diff = 0` for $\mathcal{M}_{qg,1}^{U,+}, \mathcal{M}_{qg,1}^{L,+}, \mathcal{N}_{qg}^{L,+}$); spin-1 parton-target reduction `DGLAP = 0`, `ERBL = 0`; spin-1/2 minus spin-1 series at $y=1$: `xi0 = 0`, `xi1 = 0`, `xi2 = 3(1-x)+(1+2x)ln(x)`; 4-GPD proton errors at $\xi=0.35$: `4.18e-15` ($x=-0.65$), `5.97e-8` ($x=\pm 0.15$), `2.89e-16` ($x=+0.65$); Ji sum-rule moment errors $\le 5.78\times 10^{-14}$ ($y=0.65>\xi$) and $\le 5.27\times 10^{-15}$ ($y=0.20<\xi$).
     - Hadron $q\to g$: $C^1$ smoothness at $y=\xi$ (`value_diff = slope_diff = 0` for $\mathcal{G}_{gq,1}^{U,+}, \mathcal{G}_{gq,1}^{L,+}, \mathcal{H}_{gq}^{L,+}$); spin-1/2 parton-target reduction `DGLAP = 0`, `ERBL = 0`; 4-GPD proton errors at $\xi=0.35$: `4.67e-15` ($x=\pm 0.65$), `2.35e-10` ($x=\pm 0.15$).
     - Hadron $g\to g$: spin-1 parton-target reduction `DGLAP = 0`, `ERBL = 0`; 4-GPD proton errors at $\xi=0.35$: `1.74e-8` ($x=\pm 0.65$), `1.27e-5` ($x=\pm 0.15$).
     - Forward ($\xi\to 0^+$) limits of all 18 non-forward kernel branches (10 quark branches $\mathcal{M}_{qq,1}^\pm, \mathcal{N}_{qq}^\pm, \mathcal{M}_{qg,1}^{U,\pm}, \mathcal{M}_{qg,1}^{L,\pm}, \mathcal{N}_{qg}^{L,\pm}$ + 8 gluon branches $\mathcal{G}_{gq,1}^{U,+(1,3)}, \mathcal{H}_{gq}^{L,+(1,3)}, \mathcal{G}_{gg,1}^{U,+(1,3)}, \mathcal{H}_{gg}^{L,+(1,3)}$) vs exact forward DGLAP WW kernels: all 18 `= 0`.
     - Forward ($\xi=0$) hadron gluon OAM: parton-target reduction `q->g = 0`, `g->g = 0`; first moments `gq_U = 2/3`, `gq_L = -3/2`, `gg_U_reg_err = 5.00e-16`, `gg_L_reg_err = 5.42e-20`; smooth-proton single- vs double-integral errors `<= 4.29e-13` ($x\in\{0.15, 0.45, 0.75\}$) and proton first-moment error `2.73e-14`.
2. **BMP09 evolution checks** (`evolve_t3_nonforward.py`, ~244 s):
   - 0/88 zero-coordinate kernel mismatches (verified separately via Python assertion).
   - All 13 BMP09 dual/moment eigenvalues at $\xi=0.0, 0.3$ match to `0.000%–0.315%` ($N_x=81$).
   - 6 off-diagonal `quad` / antisymmetry checks match to $\sim 10^{-12}$ / `0.0`.
   - Sum rules $\int (L_{3q}+L_{3g,S})=0$ and $\int L_{3g,F}=0$ converge as $\mathcal{O}(\Delta x^2)$ to `3.5e-6–2.4e-5` across all $\xi\in\{0.0,0.1,0.3,0.5\}$ before and after evolution (note: `compute_Lpot_and_sumrules` sets `L3gS_1 = L_pot` algebraically rather than via a separate 2D quadrature of $L_{3g,S}(x,\xi)$, so `sum_q_gS` tests $L_{3q}^1(\xi) + L_{\mathrm{pot}}(\xi) = 0$ directly); `symS`, `P23(F)+F` preserved to `4.4e-16–9.0e-15`.

---

## 6. Exact Scope: Solved vs Still Open

**Solved and verified in this submission:**
1. Exact non-forward ($\xi\in(-1,1)$) quark canonical OAM projection (all 4 GPDs $H,E,\tilde H,\tilde E$) written as a compact four-equation `(EoM_V, EoM_A, LIR_V, LIR_A)` system, proved symbolically equivalent to Aslan et al. (`1802.06243`, Eqs. (61)–(66) & App. C, building on Kivel et al. `hep-ph/0007315` and Kivel & Polyakov `hep-ph/0010150`), together with the continuous closed-form $L_+^{q,\mathrm{WW}}$, $n=1\text{–}4$ Mellin moments, spin-1 target analogue, and shifted genuine twist-3 quark/gluon sum rules (including $u_3=x_1+\xi$ for $L_{3g,F}^1=0$).
2. Exact free-gluon non-forward EoM/LIR identities and complete non-forward spin-1/2 and spin-1 gluon WW formulas $L_+^{g,\mathrm{WW}}(x,\xi)$ and $\mathcal{F}_{1,4}^{g,\mathrm{WW}}(x,\xi) = \frac{1}{2}[(x-\xi)L_+^{g,\mathrm{WW}}+(x+\xi)L_-^{g,\mathrm{WW}}] = x L_{\mathrm{can}}^{g,\mathrm{WW}} - \xi L_{\mathrm{SO}}^{g,\mathrm{WW}}$ (continuous at $x=\pm\xi$, matching one-loop $q\to g$ and $g\to g$ with `DIFF = 0` in DGLAP and ERBL for all $\xi$).
3. Exact one-loop ($\mathcal{O}(\alpha_s)$) **parton-target** logarithmic coefficients $\mathcal{P}_{1,4}^{i/j}(x,\xi)$ AND explicit **hadron-level** one-loop small-$|\bm{b}|$ logarithmic matching relations for **all four** quark/gluon channels ($q\to q, g\to q, q\to g, g\to g$) across DGLAP and ERBL for arbitrary $\xi\in(-1,1)$, specifying all twist-2 GPDs ($H_j+E_j,\tilde H_j,\tilde E_j,\partial_\xi\tilde H_j,\partial_\xi\tilde E_j$, $j=q,g$), closed-form convolution kernels, universal Sudakov/rapidity terms, and genuine twist-3 BMP09 terms (all four channels verified against direct 4-GPD proton evolution, exact $\xi\to 0^+$ forward limits, exact first-moment sum rules, and symbolic `DIFF = 0` parton-target reductions), together with the complete parton-target $d=4-2\epsilon$ finite residuals across all four channels ($R_{1,4}^{q/q,[1]}$ matching Bertone et al. `2502.07576` Table 1, $R_{1,4}^{q/g,[1],\mathrm{HV}}=R_{1,4}^{g/q,[1],\mathrm{HV}}=R_{1,4}^{g/g,[1],\mathrm{HV}}=0$, $R_{1,4}^{g/q,[1],\mathrm{CDR}}$, and $R_{1,4}^{g/g,[1],\mathrm{CDR}}$), ERBL $I_E(x,\xi)$, and T-odd $x=+\xi$ pole analysis.
4. Full non-forward one-loop BMP09 twist-3 evolution solver (`H^+` flavor-singlet and nonsinglet) for arbitrary commensurate $\xi\in(-1,1)$, benchmarked against BMP09 eigenvalues and HY19 Table 1, demonstrating non-forward $L_{\mathrm{pot}}(\xi;\mu^2)$, $\gamma_{\mathrm{eff}}(\xi,\mu^2)$, and dynamic T-odd gluon-pole generation at $\xi\neq 0$.

**Still open (explicitly not claimed here):**
1. **Finite non-logarithmic $\mathcal{O}(\alpha_s)$ 2-to-2 matching coefficients onto genuine three-parton twist-3 GPDs ($q\bar q g$, $ggg$):** We establish the complete hadron-level twist-2 logarithmic matching and the RG-logarithmic structure linking genuine twist-3 terms to BMP09 $\mathbb{H}^+$ across all four channels, but the explicit finite $\mathcal{O}(\alpha_s)$ hard coefficients multiplying $\mathfrak{S}^+(u_1,u_2,u_3)$ and $\mathfrak{F}^+(u_1,u_2,u_3)$ in the small-$|\bm{b}|$ OPE of $F_{1,4}^{q,g}$ (as well as the hadron-level finite non-logarithmic twist-2 matching beyond the parton-target residuals) remain open.
2. **External-gluon CDR convention for $R_{1,4}^{q/g,[1],\mathrm{CDR}}$:** While $R_{1,4}^{q/g,[1],\mathrm{HV}}=0$ and the $8\times 8$ $k_{-2\epsilon}^2$ coefficient vanishes identically (`qg_ke2 = 0`), any non-HV definition with $d$-dimensional external gluon helicity projection requires fixing the $d$-dimensional $\epsilon_T^{ij}$ convention.
3. **Non-forward generalization of the gluon-pole analytic formula (BMP09 Eq. `(KQe)`):** Our solver evolves $S^+(x,x,\xi;\mu^2)$ numerically via the full 2D $\mathbb{H}^+$, but an analytic 1D reduction along $u_2=0$ for $\xi\neq 0$ is not written out.
4. **High-$n$ cusp anomalous dimensions ($n\gtrsim 10$), small-$x$ logarithmic grid, two-loop evolution, quark-mass effects, and non-perturbative $\bm{\Delta}_\perp^2$-dependence** (including the full non-forward $k_\perp^2$-weighted tail near $x=\pm\xi$ where TMD factorization breaks down, as discussed in `2502.07576`).

---

## 7. Deliverables and Exact Reproduction Command

Deliverables in this folder:
- [solution.md](file://solution.md) — this report.
- [verify_matching_and_ww.py](file://verify_matching_and_ww.py) (~88 s) $\to$ [matching_and_ww_results.json](file://matching_and_ww_results.json).
- [evolve_t3_nonforward.py](file://evolve_t3_nonforward.py) (~244 s) $\to$ [evolution_results.json](file://evolution_results.json).
- [result.json](file://result.json), [ISSUE.md](file://ISSUE.md), [RESPONSE.md](file://RESPONSE.md).

Exact single-line reproduction command (run from the submission folder, single-threaded, `< 1 GB` RAM):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_matching_and_ww.py && OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 evolve_t3_nonforward.py
```

---

## References (Opened Sources)

1. N. Kivel, M. V. Polyakov, A. Schäfer, and O. V. Teryaev, *PLB* 497, 73 (2001), `arXiv:hep-ph/0007315`.
2. N. Kivel and M. V. Polyakov, *NPB* 600, 334 (2001), `arXiv:hep-ph/0010150`.
3. V. M. Braun, A. N. Manashov, and B. Pirnay, *PRD* 80, 114002 (2009) [Erratum *PRD* 86, 119902 (2012)], `arXiv:0909.3410`.
4. Y. Hatta and S. Yoshida, *JHEP* 10 (2012) 080, `arXiv:1207.5332`.
5. B. M. Pirnay, *t3evol — Numerical Solution of Twist-three Evolution Equations*, `arXiv:1307.1272`.
6. M. G. Echevarria, A. Idilbi, K. Kanazawa, C. Lorcé, A. Metz, et al., `arXiv:1602.06953`.
7. A. Rajan, M. Engelhardt, and S. Liuti, `arXiv:1709.05770`.
8. F. Aslan, M. Burkardt, C. Lorcé, A. Metz, and B. Pasquini, *PRD* 98, 014038 (2018), `arXiv:1802.06243`.
9. Y. Hatta and X. Yao, *PLB* 798, 134941 (2019), `arXiv:1906.07744`.
10. S. Rodini and A. Vladimirov, `arXiv:2204.03856`.
11. V. Bertone, R. F. del Castillo, M. G. Echevarria, O. del Río, and S. Rodini, *PRD* 109, 034023 (2024), `arXiv:2311.13941`.
12. V. Bertone, M. G. Echevarria, O. del Río, and S. Rodini, *JHEP* 05 (2025) 183, `arXiv:2502.07576` (`doi:10.1007/jhep05(2025)183`).
13. Y. Hatta, *Spin Structure of the Nucleon: Overview*, `arXiv:2607.20761`.
