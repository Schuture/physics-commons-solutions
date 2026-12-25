# PC-015083: Sudakov Matching for Forward Dihadrons in Proton–Nucleus Collisions

**Recommended verdict:** `result` (negative answer to separate diagonal CSS evolution at NLL/single-log accuracy; positive at strict LL/double-log accuracy in the perturbative window $Q_s \ll k_{g\perp} \ll P_\perp$, with exact one-loop finite-$N_c$ and large-$N_c$ color-matrix matching formulas derived and verified across all three forward $pA$ channels, plus the leading-$N_c$ nonlinear 3-coordinate term in the saturation regime $k_{g\perp} \sim Q_s$).

---

## 1. Executive Summary & Exact Scope

**Question.** In inclusive forward production of two nearly back-to-back hard hadrons in $pA$ collisions ($q_\perp \ll P_\perp$, $q_\perp \sim Q_s$, small nuclear $x_g$), can the one-loop small-$x$ cross section be matched using a *separate* Collins–Soper–Sterman (CSS) evolution for each target gluon TMD and each parton-to-hadron TMD fragmentation function (FF), and how are the one-loop logarithms assigned when soft exchanges mix the hard color channels?

**Answer (one-loop eikonal/CSS-window accuracy, all three forward $pA$ channels: $qg^* \to qg$, $gg^* \to q\bar q$, $gg^* \to gg$):**

1. **Double logarithms ($\alpha_s \ln^2(P_\perp^2/\mu_b^2)$) in the perturbative window $Q_s \ll k_{g\perp} \ll P_\perp$: YES — diagonal and assignable separately at all finite $N_c$.**  
   Because $R_{ii} = V_{ii} = C_i S^{(0)}$ for $i \in \{1, 3, 4\}$ (and for leg $1$ in real emissions, $U^\dagger(\mathbf{z})U(\mathbf{z}) = \mathbf{1}$ cancels the shockwave Wilson line), the leading double-log coefficient is strictly diagonal across all Wilson-line TMDs:
   - $q g^* \to q g$: $\frac{C_F+C_A}{2} + \frac{C_F+C_A}{2} = C_F + C_A$ (i.e. $S_{\rm DL} = \frac{\alpha_s}{2\pi}(C_F + C_A)\ln^2(P_\perp^2/\mu_b^2)$),
   - $g g^* \to q \bar q$: $C_A + C_F$,
   - $g g^* \to g g$: $2 C_A$.  
   Crucially, as in DIS dihadrons (`2405.19404`), collinear FFs must be promoted to **TMD FFs** $\overline{D}_{h_1/c}(\zeta_1, b_\perp; \mu_F, P_\perp)$ and $\overline{D}_{h_2/d}(\zeta_2, b_\perp; \mu_F, P_\perp)$ (and the projectile PDF to a TMD PDF $f_a(x_p, b_\perp; \mu_F, P_\perp)$), absorbing $\frac{C_3+C_4}{2}\ln^2(P_\perp^2/\mu_b^2) - (B_3+B_4)\ln(P_\perp^2/\mu_b^2)$ and $\frac{C_1}{2}\ln^2(P_\perp^2/\mu_b^2) - B_1\ln(P_\perp^2/\mu_b^2)$ respectively.

2. **Single logarithms ($\alpha_s \ln(P_\perp^2/\mu_b^2)$): NO — cannot be matched by separate diagonal CSS evolution of the LO target TMDs, both at finite $N_c$ and at strict large $N_c$.**  
   Four distinct, explicitly proved obstructions arise at one loop:
   - **(a) Non-commuting kinematic color-matrix mixing $\gamma^s = \frac{\alpha_s}{\pi}(M_T T + M_U U)$ ($T = \ln z_4$, $U = \ln z_3$, $z_3+z_4=1$):**  
     Even in the perturbative window $Q_s \ll k_{g\perp} \ll P_\perp$ and **even in the strict $N_c \to \infty$ limit**, distinct target gluon TMDs entering the *same* partonic channel receive *different* $z$-dependent single-log coefficients relative to the scalar CSS formula of `2512.21466` at $Q^2 = \hat s = P_\perp^2/(z_3 z_4)$:
     - $qg^* \to qg$: $\mathcal{F}_{qg}^{(1)}$ receives $+N_c \ln z_g$ while $\mathcal{F}_{qg}^{(2)}$ receives $+N_c(\ln z_g + 2\ln z_q)$ (a relative $2N_c \ln(1/z_q)$ mismatch!).
     - $gg^* \to q\bar q$: $\mathcal{F}_{gg}^{(1)}$ receives $+2N_c\frac{z^2\ln(1-z)+(1-z)^2\ln z}{z^2+(1-z)^2}$ while $\mathcal{F}_{gg}^{(2)}$ receives $+N_c \ln[z(1-z)]$.
     - $gg^* \to gg$: even at symmetric $z = 1/2$, $\mathcal{F}_{gg}^{(1)}$, $\mathcal{F}_{gg}^{(2)}$, and $\mathcal{F}_{gg}^{(3)} \equiv F_{\rm WW}|S_F|^2$ receive $-2N_c\ln 2$, $-2N_c\ln 2$, and $-4N_c\ln 2$ respectively (**$1:1:2$ ratio!**) — an $\mathcal{O}(N_c^3)$ operator mixing, *not* $1/N_c^2$-suppressed.
     - In the dilute limit, $[M_T, M_U] \neq 0$ ($\|[M_T, M_U]\|_F = 6.7082$ at $N_c=3$ for $qg \to qg$), and $M_U$ drives the system *outside* the 2D tree-level color-ordered subspace (into $u_\perp$ for $qg\to qg$, and into the tree-absent decuplet $C_7 = \mathbf{10}+\overline{\mathbf{10}}$ for $gg\to gg$).
   - **(b) Finite-$N_c$ non-closure of the LO 2-point Wilson-line operator basis at one loop:**  
     - In $qg^* \to qg$, one-loop soft exchanges generate a **new 2-point Wilson-line TMD** absent at LO:
       $$F_3(\mathbf{x},\mathbf{x}') \equiv \mathrm{Tr}[\mathcal{A}_i(\mathbf{x})\mathcal{A}_i(\mathbf{x}') W_{xx'}] = \frac{1}{g^2}\mathrm{Tr}[(\partial_i V_x) V_x^\dagger V_{x'} (\partial_i V_{x'}^\dagger) V_x V_{x'}^\dagger],$$
       which is Hermitian under $\mathbf{x}\leftrightarrow\mathbf{x}'$ (error $1.57\times 10^{-16}$), shares the dilute limit of $F_1, F_2$, is linearly independent of all 11 existing operators $\{\mathcal{F}_{qg}^{(1,2)}, \mathcal{F}_{gg}^{(1..6)}, \mathcal{F}_{gg}^{(1*,2*)}, F_{\rm WW}\}$ (relative residual `0.7061` at $N_c=3$), and differs cleanly from $F_1$ and $F_2$ in an exact $SU(3)$ MV-model lattice simulation (e.g. at $r Q_s = 1.60$, $\langle F_3 - F_1\rangle = -0.252 \pm 0.018$, crossing above $F_1$ at $r Q_s \approx 2.3$). It enters the single log at $\mathcal{O}(1/N_c^2)$ relative to leading $N_c$ (with exact coefficient $(1-z_q)T + z_q U$ in $2M_T T + 2M_U U$).
     - In $gg^* \to q\bar q$, one-loop soft exchanges generate $\mathcal{F}_{gg}^{(4)} = \mathrm{Tr}[\mathcal{A}_x W \mathcal{A}_{x'} W^\dagger]$ (absent from $gg^*\to q\bar q$ at LO) with coefficient $-(1-z)T - z U$ in $2M_T T + 2M_U U$.
     - In $gg^* \to gg$, our exact all-$N_c$ closed-form mixing matrix $K_{gg}(N_c)$ (verified at $N_c=2,3,4$ to $\le 3.55\times 10^{-14}$) involves $\mathrm{Re}(F_3 S_F^*)$ explicitly for $N_c \ge 4$, which reduces at $N_c=3$ into the 6-operator basis $\{\mathrm{Re}\,\mathcal{F}_{gg}^{(1)}, F_{\rm WW}|S_F|^2, F_{\rm WW}, \mathcal{F}_{gg}^{(2)}, \mathcal{F}_{gg}^{(4)}, \mathcal{F}_{gg}^{(5)}\}$ via an exact $SU(3)$ Cayley–Hamilton identity ($\sigma_{\min} = 5.39\times 10^{-16}$).
   - **(c) Kinematic scale assignment vs `2512.21466` (and NNLL scale-choice spread):**  
     Even ignoring color mixing, the scalar Sudakov of `2512.21466` evaluates `S_{ij->kl}(b, Q^2)` at $Q^2 = x_p x_g s \approx \hat s = P_\perp^2/(z_3 z_4)$ rather than matching the exact $\ln(P_\perp^2/\mu_b^2)$ + $2(M_T T + M_U U)$ structure. Re-evaluating `2512.21466` at $Q^2 = P_\perp^2$ moves the peak height in the right direction at symmetric $z$, yet still fails asymmetrically across $z$ (and overshoots direct $P_\perp^2$ integration at $z=0.5$: `pt/sc = 1.715` vs `direct(P_T^2)/sc = 1.229`, $+40\%$) because no single scalar $Q^2(z)$ can match different TMDs simultaneously. Note also that integrating $S_{\rm tot}(b, P_\perp^2)$ directly up to $P_\perp^2$ vs expanding $S_{\rm scal}(b, \hat s) + I_{\rm SL}(b, \hat s)(2M_T T + 2M_U U)$ differs at NNLL by $\frac{1}{2}(\sum C_i)(T+U)^2$ and $[P_\perp^2, \hat s]$ running, creating an explicit finite-$P_\perp$ NNLL spread (e.g. for $qg^*\to qg$, `ln(s_hat)/sc` vs `direct(P_T^2)/sc` is `1.607` vs `1.229` at $(5, 0.5)$ and `2.037` vs `1.419` at $(5, 0.3)$; see Sec. 7.2).
   - **(d) Saturation regime ($k_{g\perp} \sim Q_s$, $\mathbf{z} \neq \mathbf{x}$) — leading-$N_c$ nonlinear 3-coordinate terms:**  
     In the lifetime-ordered CSS window $z_q z_g k_{g\perp}^2/P_\perp^2 < z_s < z_i k_{g\perp}/P_\perp$ (strictly outside target small-$x$ evolution $x_s > x_g$), soft gluons emitted from the incoming quark *before* the shockwave cross it at $\mathbf{z} \neq \mathbf{x}$ and interfere with outgoing legs $3, 4$ *after* it. Both real and virtual diagrams carry the identical correlators $V_{13}(\mathbf{z}) = R_{13}(\mathbf{z})$ and $V_{14}(\mathbf{z}) = R_{14}(\mathbf{z})$ (verified to $\le 4.1\times 10^{-15}$). Their sum produces two **leading-$N_c$** UV- and IR-finite nonlinear single-log ($\alpha_s N_c \ln(P_\perp^2/Q_s^2)$) terms:
     - On $\mathcal{F}_{qg}^{(2)}$: the BK-like dipole splitting factor $\big[S_F(\mathbf{x},\mathbf{z})S_F(\mathbf{z},\mathbf{x}') - S_F(\mathbf{x},\mathbf{x}')\big] F_{\rm WW}(\mathbf{x},\mathbf{x}')$, yielding a positive anti-BK screening coefficient $\mathcal{B}_{\rm sat}^{(2)}(r Q_s)$ peaking at $+0.2994$ ($r Q_s = 1.5$) in the MV model.
     - On $\mathcal{F}_{qg}^{(1)}$ (and identically in forward photon–jet $q + g^* \to q + \gamma$, illuminating `Marcos-toappear` cited in `2610.26004`): the 3-point correlator $G_2(\mathbf{x},\mathbf{x}';\mathbf{z}) = \frac{1}{N_c}\mathrm{Tr}[\mathcal{A}_x W_{xz}]\mathrm{Tr}[W_{zx'}\mathcal{A}_{x'}] \to \frac{N_c}{g^2}\nabla_x S_F(\mathbf{x},\mathbf{z})\cdot\nabla_{x'} S_F(\mathbf{z},\mathbf{x}')$, which vanishes at $\mathbf{z}=\mathbf{x}$ yet is $\mathcal{O}(N_c^2)$ at $\mathbf{z}\neq\mathbf{x}$!

3. **Quantitative impact vs `2512.21466` (MV-model parton-level study, $Q_{s,p}^2=0.2\,\mathrm{GeV}^2$, $Q_{s,A}^2=1.0\,\mathrm{GeV}^2$):**  
   At $P_\perp = 5\,\mathrm{GeV}$ and $z = 0.5$ ($0.3$), replacing the scalar CSS of `2512.21466` (`Q^2 = s_hat`) with exact matched NLL CSS increases the $q_\perp$-peak height by **+42% (+63%)** in $qg^*\to qg$, **+14% (+31%)** in $gg^*\to q\bar q$, and **+41% (+51%)** in $gg^*\to gg$ (finite-$N_c$ 1-loop matched; **+61% (+104%)**, **+57% (+86%)**, **+64% (+82%)** in large-$N_c$ resummed NLL), narrows the nuclear HWHM by **$-11.5\%$ ($-14.5\%$)** in $qg^*\to qg$, and shifts $R_{pA}(q_\perp = 0.5\,\mathrm{GeV})$ by **$-7.5\%$ ($-9.1\%$)** in $qg^*\to qg$, **$-12.3\%$ ($-15.2\%$)** in $gg^*\to q\bar q$, and **$-10.3\%$ ($-10.7\%$)** in $gg^*\to gg$. The new operator $F_3$ alone shifts the $qg^*\to qg$ peak by **+1.6% to +2.2%** at $z \in [0.3, 0.5]$, $P_\perp \in [5, 20]\,\mathrm{GeV}$. Even including the full non-perturbative Sudakov of `2512.21466` ($C_{\rm NP} = 2.3$), a **+41.4%** peak shift and **$-9.9\%$** HWHM shift survive at $qg^*\to qg$, $P_\perp = 5\,\mathrm{GeV}$, $z = 0.3$.

**Explicit scope boundaries (what is *not* claimed here):**
- We prove the exact one-loop soft/eikonal logarithmic matching (double and single Sudakov logs in the CSS window) and exact SU($N_c$) Wilson-line color algebra; we do **not** compute the finite non-logarithmic $\mathcal{O}(\alpha_s)$ virtual coefficient functions for forward $pA$ dijets (which remain unpublished in the literature; `2009.11930` treats real corrections only).
- We do **not** prove all-order factorization beyond one loop (indeed, the non-closure of the LO 2-point basis at finite $N_c$, the leading-$N_c$ 3-coordinate saturation terms, and the non-vanishing $\mathcal{O}(\alpha_s^2\pi^2\ln^2)$ Glauber/Coulomb commutator shift demonstrate that simple per-TMD CSS does *not* hold; all-order finite-$N_c$ resummation requires an enlarged basis / CSS-JIMWLK evolution).
- Our numerical comparison vs `2512.21466` is at **parton level** using MV-model TMDs (without collinear PDF/FF convolutions, rcBK evolution, or the full off-shell ITMD hard factors of `2512.21466` App. C), isolating the exact perturbative Sudakov-matching effect.

---

## 2. Conventions, Kinematics, and Benchmark Validation (`2405.19404`)

### 2.1 Kinematics and Color-Space Notation
For a $2 \to 2$ subprocess $1(p_1) + 2^*(p_2) \to 3(k_3) + 4(k_4)$ in the correlation limit $q_\perp = |\mathbf{k}_{3\perp}+\mathbf{k}_{4\perp}| \ll P_\perp \approx |\mathbf{k}_{3\perp}| \approx |\mathbf{k}_{4\perp}|$, with projectile along $-$ and nuclear target along $+$ ($z \equiv z_3 = k_3^-/p_1^-$, $z_4 = 1-z$):
$$\hat s = \frac{P_\perp^2}{z_3 z_4}, \qquad \hat t = -z_4 \hat s = -\frac{P_\perp^2}{z_3}, \qquad \hat u = -z_3 \hat s = -\frac{P_\perp^2}{z_4}, \qquad T \equiv \ln\frac{-\hat t}{\hat s} = \ln z_4, \qquad U \equiv \ln\frac{-\hat u}{\hat s} = \ln z_3.$$
Note $\ln(\hat s/P_\perp^2) = -(T+U) = \ln[1/(z_3 z_4)]$.

For the target Wilson lines $V(\mathbf{x}) \equiv V_x$ in the fundamental representation ($\mathrm{Tr}[t^a t^b] = \frac{1}{2}\delta^{ab}$, $C_F = \frac{N_c^2-1}{2N_c}$, $C_A = N_c$, $\beta_0 = \frac{11C_A-2N_f}{12}$ matching `2512.21466`), define:
$$W \equiv W_{xx'} = V(\mathbf{x})V^\dagger(\mathbf{x}'), \qquad S_F(\mathbf{x},\mathbf{x}') \equiv \frac{1}{N_c}\mathrm{Tr}[W_{xx'}], \qquad \mathcal{A}_i(\mathbf{x}) \equiv \frac{i}{g}V(\mathbf{x})\partial_i V^\dagger(\mathbf{x}) = -\frac{i}{g}(\partial_i V(\mathbf{x}))V^\dagger(\mathbf{x}).$$
Omitting the common prefactor $\frac{2}{\alpha_s}$ (and target-space Fourier transform $\int d^2\mathbf{x}\,d^2\mathbf{x}'\,e^{-i\mathbf{k}\cdot(\mathbf{x}-\mathbf{x}')}$):
- $F_1 \equiv \mathrm{Tr}[\mathcal{A}_x W \mathcal{A}_{x'}] = \frac{1}{g^2}\mathrm{Tr}[(\partial_i V_x)(\partial_i V_{x'}^\dagger)]$ ($\widetilde{\mathcal{F}}_{qg}^{(1)}$, dipole TMD),
- $F_{\rm WW} \equiv \mathrm{Tr}[\mathcal{A}_x \mathcal{A}_{x'}]$ (Weizsäcker–Williams operator),
- $F_2 \equiv F_{\rm WW}\,S_F$ ($\widetilde{\mathcal{F}}_{qg}^{(2)}$),
- **$F_3 \equiv \mathrm{Tr}[\mathcal{A}_x \mathcal{A}_{x'} W]$ (new operator discovered in $qg^*\to qg$ at finite $N_c$)**,
- $\mathcal{F}_{gg}^{(1)} \equiv F_1 S_F^*$, $\quad \mathcal{F}_{gg}^{(2)} \equiv \frac{1}{2}(G_2 + G_2^*)$ where $G_2 \equiv \frac{1}{N_c}\mathrm{Tr}[\mathcal{A}_x W^\dagger]\mathrm{Tr}[\mathcal{A}_{x'} W] = -\frac{1}{g^2 N_c}\mathrm{Tr}[(\partial_i V_x^\dagger) V_{x'}]\mathrm{Tr}[V_x(\partial_i V_{x'}^\dagger)]$ (since $\partial_i V^\dagger = -ig V^\dagger \mathcal{A}_i$, $(-ig)^2 = -g^2$ cancels the explicit minus sign in `2512.21466` Eq. `eq:tmds`, so $\mathcal{F}_{gg}^{(2)}$ matches `2512.21466` and `1101.0715` Eqs. `ggtoqqbar`–`dijet` with the exact same sign, giving $\mathcal{F}_{gg}^{(1)} + \mathcal{F}_{gg}^{(2)} > 0$ everywhere at $z = 1/2$!),
- $\mathcal{F}_{gg}^{(3)} \equiv F_{\rm WW}|S_F|^2$ (`2512.21466` Eq. `eq:tmds` convention; note `1503.03421` uses $\mathcal{F}_{gg}^{(3)} = F_{\rm WW}$ and $\mathcal{F}_{gg}^{(6)} = F_{\rm WW}|S_F|^2$),
- $\mathcal{F}_{gg}^{(4)} \equiv \mathrm{Tr}[\mathcal{A}_x W \mathcal{A}_{x'} W^\dagger]$, $\quad \mathcal{F}_{gg}^{(5)} \equiv \mathrm{Tr}[\mathcal{A}_x W^\dagger \mathcal{A}_{x'} W]$.

### 2.2 Exact Soft Anomalous Dimension Normalization & Benchmark on `2405.19404`
Define the color-space matrices (using $\sum_{i=1}^4 T_i = 0$):
$$M_T \equiv -(T_1\cdot T_3 + T_2\cdot T_4), \qquad M_U \equiv -(T_1\cdot T_4 + T_2\cdot T_3), \qquad \gamma^s = \frac{\alpha_s}{\pi}(M_T T + M_U U).$$
In impact-parameter space ($b_\perp$, $\mu_b = c_0/b_\perp$, $c_0 = 2 e^{-\gamma_E}$), the one-loop soft factor satisfies $\partial_{\ln\mu} S = -S\Gamma_S - \Gamma_S^\dagger S$ (consistent with `1506.06170` Sec. VI.F). Promoting the two final-state partons to **TMD FFs** $\overline{D}_{h_1/c}, \overline{D}_{h_2/d}$ (removing the jet-cone terms $C_3\ln(1/R_1^2) + C_4\ln(1/R_2^2)$) and the incoming projectile parton to a TMD PDF $f_a$, the exact one-loop Sudakov exponent (in $e^{-S_{\rm tot}}$) at scale $P_\perp^2$ is obtained from the azimuthally averaged dipole rapidity integrals:
$$J_{12} = J_{34} = -2(T+U), \qquad J_{13} = J_{24} = -2U, \qquad J_{14} = J_{23} = -2T.$$
We verified these numerically via direct 1D rapidity quadrature in `compute_pc015083.py` (`data/algebra_checks.json`, zero warnings):
- $z_1=0.15$: $I_{34} = 4.1191$ (exact $4.1193$), $I_{13} = -3.794240$ (exact $-3.794240$), $I_{23} = +3.794240$ (exact $+3.794240$);
- $z_1=0.30$: $I_{34} = 3.1209$ (exact $3.1213$), $I_{13} = -2.407946$ (exact $-2.407946$), $I_{23} = +2.407946$ (exact $+2.407946$);
- $z_1=0.45$: $I_{34} = 2.7907$ (exact $2.7927$), $I_{13} = -1.597015$ (exact $-1.597015$), $I_{23} = +1.597015$ (exact $+1.597015$).

We also verified the off-shell eikonal integrals: $J(i,i) = \int_{-\infty}^\infty \mathrm{sech}^2 y\,dy = 2.000000000000$ and $J(1,2)$ matches $\ln[4(p_1\cdot p_2)^2/(m_1^2 m_2^2)]$ to $8.86\times 10^{-11}$ at $m_0 = 10^{-3}$.

Using color conservation, $-\sum_{i<j}(T_i\cdot T_j) J_{ij}$ simplifies universally to:
$$S_{\rm tot}(b_\perp, P_\perp^2) = \frac{\alpha_s}{2\pi}\left\{\frac{\sum_{i=1}^4 C_i}{2}\ln^2\frac{P_\perp^2}{\mu_b^2} + \Big[-\sum_{i=1}^4 B_i + \big(2M_T - \sum_{i=1}^4 C_i\big)T + \big(2M_U - \sum_{i=1}^4 C_i\big)U\Big]\ln\frac{P_\perp^2}{\mu_b^2}\right\},$$
with $B_q = \frac{3}{2}C_F$, $B_g = 2\beta_0$ (with the small-$x$ target gluon $B_2 = 2\beta_0$ omitted when matching `2512.21466`'s fixed-coupling convention $\alpha_s(\mu_R)/\alpha_s(\mu_b)\to 1$).

**Exact benchmark check on DIS dihadrons (`2405.19404`, $\gamma^* + g^* \to q + \bar q$):**  
Setting $T_1 = 0$ ($C_1=0, C_2=C_A, C_3=C_4=C_F$) gives $M_T = M_U = C_A/2$, $\sum C_i = C_A + 2C_F$. At photon virtuality $Q_\gamma^2 > 0$ ($\chi^2 = z_1 z_2 Q_\gamma^2/P_\perp^2$), $2p_2\cdot k_3 = P_\perp^2(1+\chi^2)/z_2$ and $2p_2\cdot k_4 = P_\perp^2(1+\chi^2)/z_1$ shift $J_{23}, J_{24}$ by $+2\ln(1+\chi^2)$. Substituting yields:
$$S_{\rm tot}^{\gamma^* g^*\to q\bar q} = \underbrace{2\cdot\frac{\alpha_s C_F}{2\pi}\!\left[\frac{1}{2}\ln^2\frac{P_\perp^2}{\mu_b^2}-\frac{3}{2}\ln\frac{P_\perp^2}{\mu_b^2}\right]}_{\overline{D}_{h_1/q}\,\overline{D}_{h_2/\bar q}\text{ (`2405.19404` Eq. `eq:CSS-TMD`)}} + \underbrace{\frac{\alpha_s N_c}{\pi}\!\left[\frac{1}{4}\ln^2\frac{P_\perp^2}{\mu_b^2} + \left(\ln(1+\chi^2)-\frac{C_F}{N_c}\ln(z_1 z_2)-\bar\beta_0\right)\ln\frac{P_\perp^2}{\mu_b^2}\right]}_{\mathcal{S}(P_\perp,\mu_b)\text{ (`2405.19404` Eq. `eq:Sudakov-WW`)}},$$
where $\bar\beta_0 \equiv \beta_0/N_c = (11N_c - 2N_f)/(12N_c)$. Every sign, factor of 2, and Casimir reproduces `2405.19404` identically.

**Exact relation to `2512.21466` at $Q^2 = \hat s = P_\perp^2/(z_3 z_4)$:**  
Expanding $\frac{1}{2}\ln^2(\hat s/\mu_b^2) = \frac{1}{2}\ln^2(P_\perp^2/\mu_b^2) - (T+U)\ln(P_\perp^2/\mu_b^2) + \frac{1}{2}(T+U)^2$ absorbs $-(\sum C_i)(T+U)\ln(P_\perp^2/\mu_b^2)$ automatically into the scalar Sudakov $S_{ij\to kl}(b_\perp, \hat s)$ of `2512.21466` Eqs. `eq:sqgqg`–`eq:sgggg`. Therefore, up to NNLL/$\mathcal{O}(\alpha_s)$ non-logarithmic terms $\frac{1}{2}(\sum C_i)(T+U)^2$, **the exact NLL difference between full color-matrix matching and `2512.21466` at $Q^2 = \hat s$ is:**
$$\Delta S_{\rm NLL}(b_\perp, \hat s) \equiv S_{\rm tot}^{\rm exact} - S_{ij\to kl}^{(2512)}(b_\perp, \hat s) = \int_{\mu_b^2}^{\hat s}\frac{d\mu^2}{\mu^2}\frac{\alpha_s(\mu)}{2\pi}\,\Big[2 M_T \ln z_4 + 2 M_U \ln z_3\Big] \quad\text{(acting as a matrix on }S^{(0)}\text{)}.$$
(Since $T, U < 0$ and $M_T, M_U$ are predominantly positive, $\Delta S_{\rm NLL} < 0$, meaning `2512.21466` **over-suppresses** the back-to-back peak.)

---

## 3. Channel 1: $q(1) + g^*(2) \to q(3, z_q) + g(4, z_g)$

In the exact LO correlation limit (`1101.0715`), the amplitude decomposes in the 2D color-ordered basis $\{M_1^b = \mathcal{A}_x t^b V_x,\; M_2^b = t^b \mathcal{A}_x V_x\}$ with amplitude vector $v = (1, -z_q)^T$ ($z \equiv z_q$, $z_g = 1-z$, $T = \ln(1-z)$, $U = \ln z$).

### 3.1 Exact Finite-$N_c$ Matrices at $z = x$ ($Q_s \ll k_{g\perp} \ll P_\perp$)
Verified by direct $SU(N_c)$ tensor contraction against random unitary Wilson lines and Hermitian gauge fields (`compute_pc015083.py`, `data/algebra_checks.json`): max errors are $6.67\times 10^{-16}$ ($N_c=2$), $1.04\times 10^{-14}$ ($N_c=3$), $7.06\times 10^{-14}$ ($N_c=4$), $2.20\times 10^{-13}$ ($N_c=5$).

$$S^{(0)} = \begin{pmatrix} \frac{N_c}{2} F_2 - \frac{1}{2N_c} F_1 & -\frac{1}{2N_c} F_1 \\ -\frac{1}{2N_c} F_1 & C_F F_1 \end{pmatrix}, \qquad R_{11} = V_{11} = R_{33} = C_F S^{(0)}, \qquad R_{44} = C_A S^{(0)}.$$
(Matches `1503.03421` Table `tab:TMDsgqqg` exactly! Note: for real emission $1\to 1$, the soft gluon crosses the shockwave at the *same* coordinate $\mathbf{z}$ in amplitude and conjugate amplitude, so $V_z^\dagger t^e V_z V_z^\dagger t^e V_z = C_F\mathbf{1}$ gives $R_{11} = C_F S^{(0)}$ identically.)

$$R_{13} = V_{13} = \begin{pmatrix} \frac{1}{4N_c^2}F_1 - \frac{1}{4}F_2 + \frac{1}{4}F_3 & \left(\frac{1}{4}+\frac{1}{4N_c^2}\right)F_1 \\ \frac{1}{4N_c^2}F_1 + \frac{1}{4}F_3 & \frac{1}{4N_c^2}F_1 \end{pmatrix}, \quad R_{14} = V_{14} = \begin{pmatrix} \frac{N_c^2}{4}F_2 - \frac{1}{4}F_1 & -\frac{1}{4}F_1 \\ -\frac{1}{4}F_3 & -\frac{1}{4}F_1 \end{pmatrix}, \quad R_{34} = \begin{pmatrix} \frac{1}{4}F_3 & \frac{1}{4}F_1 \\ \frac{1}{4}F_1 & -\frac{N_c^2-1}{4}F_1 \end{pmatrix}.$$
(Here $R_{34} = +(T_3\cdot T_4)$.) Then $M_T = R_{13} + C_A S^{(0)} + R_{34} - R_{14}$ and $M_U = R_{14} + C_F S^{(0)} + R_{34} - R_{13}$ (since $-(T_2\cdot T_4) = (T_1+T_3+T_4)\cdot T_4 = -R_{14} + T_3\cdot T_4 + C_A S^{(0)}$).

Contracting with $v = (1, -z)^T$ yields the exact general-$N_c$ coefficients (`data/algebra_checks.json`):

| Operator | $v^T S^{(0)} v$ (LO) | $v^T (2M_T) v$ (coeff. of $T=\ln(1-z)$) | $v^T (2M_U) v$ (coeff. of $U=\ln z$) |
|---|---|---|---|
| $F_1 = \widetilde{\mathcal{F}}_{qg}^{(1)}$ | $\dfrac{N_c^2 z^2 - (1-z)^2}{2N_c}$ | $\dfrac{N_c^4 z^2 - N_c^2 + (1-z)^2}{2N_c^2}$ | $-z^2 + z - 1$ |
| $F_2 = \widetilde{\mathcal{F}}_{qg}^{(2)}$ | $\dfrac{N_c}{2}$ | $\dfrac{N_c^2 - 1}{2}$ | $N_c^2$ |
| **$F_3 = \mathrm{Tr}[\mathcal{A}_x\mathcal{A}_{x'} W]$** | **$0$** | **$1 - z$** | **$z$** |

- **$F_3$ cancels identically in the double log** (where $v^T(R_{13}+R_{14}-R_{34})v = v^T(-(T_1\cdot T_3+T_1\cdot T_4+T_3\cdot T_4))v$ has $F_3$ coefficient $\frac{1-z}{4} + \frac{z}{4} - \frac{1}{4} = 0$), and enters the single log at $\mathcal{O}(1/N_c^2)$ relative to leading $N_c$.
- **Strict large-$N_c$ limit:**
  $$\frac{2M_T T + 2M_U U}{\mathrm{LO}}\Big|_{F_1} \to N_c \ln z_g, \qquad \frac{2M_T T + 2M_U U}{\mathrm{LO}}\Big|_{F_2} \to N_c (\ln z_g + 2\ln z_q).$$
  This matches exact 't Hooft double-line planar dipole counting: $F_1$ ($c_2 = t^{a_4}t^{a_2}$) has planar chain $(1,2),(2,4),(4,3)$ giving $S_{\rm SL}(P_\perp^2) = -2N_c T - 3N_c U$ ($2M_T = N_c, 2M_U = 0$ relative to $-3N_c(T+U)$), while $F_2$ ($c_1 = t^{a_2}t^{a_4}$) has planar chain $(1,4),(4,2),(2,3)$ giving $S_{\rm SL}(P_\perp^2) = -2N_c T - N_c U$ ($2M_T = N_c, 2M_U = 2N_c$).
- **Exact dilute limit ($F_1=F_2=F_3=1$):** With $P = \begin{pmatrix} \frac{1}{2N_c} & \frac{1}{2} & \frac{1}{2} \\ \frac{1}{2N_c} & \frac{1}{2} & -\frac{1}{2} \end{pmatrix}$ mapping the 3D $t$-channel basis $\{C_1 = \delta^{ab}\delta_{dc}, C_2 = d^{abe}t^e, C_3 = if^{abe}t^e\}$ into $\{t^a t^b, t^b t^a\}$, $S^{(0)}$, $M_T$, and $M_U$ match $(P S_3 P^T)/(C_F C_A)$, $(P S_3 M_{T,3} P^T)/(C_F C_A)$, and $(P S_3 M_{U,3} P^T)/(C_F C_A)$ **identically** in SymPy, where $S_3 = \mathrm{diag}(2C_A^2 C_F, (C_A^2-4)C_F, C_A^2 C_F)$, $M_{T,3} = \mathrm{diag}(C_A+C_F, C_F, C_F)$, and
  $$M_{U,3} = \begin{pmatrix} 0 & 0 & 1 \\ 0 & C_A/2 & C_A/2 \\ 2 & (C_A^2-4)/(2C_A) & C_A/2 \end{pmatrix}.$$
  Here $\|[M_{T,3}, M_{U,3}]\|_F = 6.7082$ at $N_c=3$, and $M_{U,3}$ mixes out of the 2D color-ordered subspace into $u_\perp = (-(N_c^2-4)/(2N_c), 1, 0)^T$.

### 3.2 Properties of the New Operator $F_3 = \mathrm{Tr}[\mathcal{A}_x\mathcal{A}_{x'} W]$
- **Hermiticity:** $F_3(\mathbf{x}',\mathbf{x}) = F_3(\mathbf{x},\mathbf{x}')^*$ (verified to $1.57\times 10^{-16}$).
- **Linear independence:** Over 40 random $SU(3)$ configurations $(V_x, V_{x'}, \mathcal{A}_x, \mathcal{A}_{x'})$, the least-squares relative residual of $F_3$ projected onto the 11 operators $\{\mathcal{F}_{qg}^{(1,2)}, F_{\rm WW}, \mathcal{F}_{gg}^{(1,1*,2,2*,3,4,5)}, F_1^*\}$ is **`0.7061`** (`data/algebra_checks.json`).
- **Distinguishability in the MV model:** See Sec. 7 Table — e.g. at $r Q_s = 1.20$, $\langle F_3\rangle = 2.456\pm 0.012$ vs $\langle F_1\rangle = 2.772\pm 0.015$ and $\langle F_2\rangle = 2.753\pm 0.014$ (uncorrelated quadrature: $\langle F_3-F_1\rangle = -0.316\pm 0.019$, **`16.4σ`**; $\langle F_3-F_2\rangle = -0.297\pm 0.018$, **`16.2σ`**; at $r Q_s = 1.60$, `14.2σ` and `18.9σ`, respectively).

---

## 4. Channel 2: $g(1) + g^*(2) \to q(3, z) + \bar q(4, 1-z)$

In the color-ordered basis $\{O_0(1) = \mathcal{A}_x V_x t^{a_1} V_x^\dagger \leftrightarrow t^{a_2}t^{a_1},\; O_0(2) = V_x t^{a_1} V_x^\dagger \mathcal{A}_x \leftrightarrow t^{a_1}t^{a_2}\}$ with amplitude vector $v = (1-z, z)^T$ ($T = \ln(1-z)$, $U = \ln z$), exact finite-$N_c$ verification passes to $2.71\times 10^{-15}$ ($N_c=3$) and $4.53\times 10^{-15}$ ($N_c=4$):
$$S^{(0)} = \begin{pmatrix} \frac{N_c}{2}\mathcal{F}_{gg}^{(1)} - \frac{1}{2N_c}F_{\rm WW} & \frac{N_c}{2}G_2^* - \frac{1}{2N_c}F_{\rm WW} \\ \frac{N_c}{2}G_2 - \frac{1}{2N_c}F_{\rm WW} & \frac{N_c}{2}F_1^* S_F - \frac{1}{2N_c}F_{\rm WW} \end{pmatrix},$$
$$M_T = \begin{pmatrix} -\frac{1}{2}\mathcal{F}_{gg}^{(4)} & -\frac{1}{2}\mathcal{F}_{gg}^{(4)} \\ \frac{N_c^2}{2}G_2 - \frac{1}{2}F_{\rm WW} & \frac{N_c^2}{2}F_1^* S_F - \frac{1}{2}F_{\rm WW} \end{pmatrix}, \qquad M_U = \begin{pmatrix} \frac{N_c^2}{2}\mathcal{F}_{gg}^{(1)} - \frac{1}{2}F_{\rm WW} & \frac{N_c^2}{2}G_2^* - \frac{1}{2}F_{\rm WW} \\ -\frac{1}{2}\mathcal{F}_{gg}^{(4)} & -\frac{1}{2}\mathcal{F}_{gg}^{(4)} \end{pmatrix}.$$
(Matches the moderate-$x$ $3\times 3$ $s$-channel basis identically in SymPy in the dilute limit $\mathcal{F}_{gg}^{(1)}=F_1^* S_F=F_{\rm WW}=\mathcal{F}_{gg}^{(4)}=1, G_2=0$, with row order matching $O_0(1)=t^{a_2}t^{a_1}$, $O_0(2)=t^{a_1}t^{a_2}$.)

For real C-even averages ($F_1^* S_F = \mathcal{F}_{gg}^{(1)}$, $G_2 = G_2^* = \mathcal{F}_{gg}^{(2)}$), contracting with $v = (1-z, z)^T$:

| Operator | $v^T S^{(0)} v$ (LO) | $v^T(2M_T)v$ (coeff. of $T=\ln(1-z)$) | $v^T(2M_U)v$ (coeff. of $U=\ln z$) |
|---|---|---|---|
| $\mathcal{F}_{gg}^{(1)}$ | $\frac{N_c}{2}(2z^2-2z+1)$ | $N_c^2 z^2$ | $N_c^2(1-z)^2$ |
| $\mathcal{F}_{gg}^{(2)}$ | $N_c z(1-z)$ | $N_c^2 z(1-z)$ | $N_c^2 z(1-z)$ |
| $F_{\rm WW}$ | $-\frac{1}{2N_c}$ | $-z$ | $-(1-z)$ |
| **$\mathcal{F}_{gg}^{(4)}$** | **$0$** | **$-(1-z)$** | **$-z$** |

- **New finite-$N_c$ operator:** $\mathcal{F}_{gg}^{(4)} = \mathrm{Tr}[\mathcal{A}_x W \mathcal{A}_{x'} W^\dagger]$ is absent at LO in $gg^*\to q\bar q$ and is generated at one loop at $\mathcal{O}(1/N_c^2)$.
- **Large-$N_c$ non-diagonality:** $\frac{2M_T T + 2M_U U}{\mathrm{LO}}\big|_{\mathcal{F}_{gg}^{(1)}} \to 2N_c \frac{z^2 T + (1-z)^2 U}{z^2+(1-z)^2}$ vs $N_c(T+U)$ on $\mathcal{F}_{gg}^{(2)}$ (for $z \neq 1/2$, differs by $N_c \frac{2z-1}{2z^2-2z+1}\ln\frac{1-z}{z}$, matching exact planar dipole chains $(3,2),(2,1),(1,4)$ and $(3,1),(1,2),(2,4)$).

---

## 5. Channel 3: $g(1) + g^*(2) \to g(3, z) + g(4, 1-z)$

In the 2D adjoint DDM basis $\{O_0(1) = f_{a_1 a_3 c} f_{c a_2 a_4},\; O_0(2) = f_{a_1 a_4 c} f_{c a_2 a_3}\}$, the BCJ identity $t\,A(1,3,4,2) = u\,A(1,4,3,2)$ implies the exact amplitude vector $v = (z, 1-z)^T$ for *all* helicities (verified against the textbook squared amplitude: $3 - \frac{tu}{s^2} - \frac{su}{t^2} - \frac{st}{u^2} \equiv \frac{(s^2-tu)^3}{s^2 t^2 u^2}$, and against `1101.0715` Eq. `factggg`).

### 5.1 Exact All-$N_c$ Closed-Form Mixing Matrices
Verified numerically to $5.35\times 10^{-15}$ ($N_c=2$), $2.14\times 10^{-14}$ ($N_c=3$), and $3.55\times 10^{-14}$ ($N_c=4$) (`data/algebra_checks.json`):
$$S^{(0)}_{11} = S^{(0)}_{22} = N_c^2\,\mathrm{Re}\,\mathcal{F}_{gg}^{(1)} + N_c^2\,\mathcal{F}_{gg}^{(3)} - 2F_{\rm WW} + \mathcal{F}_{gg}^{(4)} + \mathcal{F}_{gg}^{(5)}, \qquad S^{(0)}_{12} = S^{(0)}_{21} = N_c^2\,\mathcal{F}_{gg}^{(2)} + N_c^2\,\mathcal{F}_{gg}^{(3)} - 2F_{\rm WW} + \mathcal{F}_{gg}^{(4)} + \mathcal{F}_{gg}^{(5)},$$
(matching `1503.03421` Table `tab:TMDsgggg` exactly: $S^{(0)}_{11} = 2N_c^2 \Phi_{gg\to gg}^{(1)}$, $S^{(0)}_{12} = N_c^2 \Phi_{gg\to gg}^{(2)}$!), and:
$$M_T = \begin{pmatrix} N_c S^{(0)}_{11} & N_c S^{(0)}_{12} \\ K_{gg}(N_c) & K_{gg}(N_c) \end{pmatrix}, \qquad M_U = \begin{pmatrix} K_{gg}(N_c) & K_{gg}(N_c) \\ N_c S^{(0)}_{12} & N_c S^{(0)}_{22} \end{pmatrix},$$
$$K_{gg}(N_c) = N_c\!\left[-2\,\mathrm{Re}\,\mathcal{F}_{gg}^{(1)} + 4\,\mathrm{Re}(F_3 S_F^*) + N_c^2\,\mathcal{F}_{gg}^{(3)} - F_{\rm WW} - 2\,\mathcal{F}_{gg}^{(2)} - 2\,\mathcal{F}_{gg}^{(4)} + \mathcal{F}_{gg}^{(5)}\right].$$
In the dilute limit ($V\to 1$), $K_{gg}^{\rm dil}(N_c) = N_c^3 = \frac{N_c}{2} S^{(0),\rm dil}_{22}(N_c)$ for all $N_c$.

### 5.2 Exact $SU(3)$ Cayley–Hamilton Identity and $N_c = 3$ 6-Operator Form
At $N_c = 3$, $\mathrm{Re}(F_3 S_F^*)$ is eliminated identically ($\sigma_{\min} = 5.39\times 10^{-16}$, residual $5.55\times 10^{-16}$):
$$\mathrm{Re}\,\mathcal{F}_{gg}^{(1)} + \mathrm{Re}(F_3 S_F^*) - \frac{3}{2}\mathcal{F}_{gg}^{(3)} - \frac{1}{6}F_{\rm WW} + \mathcal{F}_{gg}^{(2)} - \frac{1}{6}\mathcal{F}_{gg}^{(4)} - \frac{1}{6}\mathcal{F}_{gg}^{(5)} = 0,$$
giving $K_{gg}(3) = -18\,\mathrm{Re}\,\mathcal{F}_{gg}^{(1)} - 18\,\mathcal{F}_{gg}^{(2)} + 45\,\mathcal{F}_{gg}^{(3)} - F_{\rm WW} - 4\,\mathcal{F}_{gg}^{(4)} + 5\,\mathcal{F}_{gg}^{(5)}$. Contracting with $v = (z, 1-z)^T$:

| Operator | $v^T S^{(0)} v$ (LO) | $v^T(2M_T)v$ (coeff. of $T=\ln(1-z)$) | $v^T(2M_U)v$ (coeff. of $U=\ln z$) |
|---|---|---|---|
| $\mathrm{Re}\,\mathcal{F}_{gg}^{(1)}$ | $9(2z^2-2z+1)$ | $18(3z^2+2z-2)$ | $18(3z^2-8z+3)$ |
| $\mathcal{F}_{gg}^{(2)}$ | $18z(1-z)$ | $18(1-z)(3z-2)$ | $18z(1-3z)$ |
| $\mathcal{F}_{gg}^{(3)} = F_{\rm WW}|S_F|^2$ | $9$ | $18(5-2z)$ | $18(3+2z)$ |
| $F_{\rm WW}$ | $-2$ | $-2(5z+1)$ | $2(5z-6)$ |
| $\mathcal{F}_{gg}^{(4)}$ | $1$ | $2(7z-4)$ | $2(3-7z)$ |
| $\mathcal{F}_{gg}^{(5)}$ | $1$ | $2(5-2z)$ | $2(3+2z)$ |

*(Symmetry check: $v^T(2M_T)v|_{z\to 1-z} - v^T(2M_U)v \equiv 0$ identically!)*

### 5.3 Strict Large-$N_c$ Limit: $\mathcal{O}(N_c^3)$ Operator Mixing (`1 : 1 : 2` Ratio!)
Even at $N_c \to \infty$, $K_{gg}(N_c)/N_c^3 \to \mathcal{F}_{gg}^{(3)} \neq \frac{1}{2}(\mathrm{Re}\,\mathcal{F}_{gg}^{(1)} + \mathcal{F}_{gg}^{(3)})$, yielding:
$$\frac{2M_T T + 2M_U U}{\mathrm{LO}}\Big|_{\mathcal{F}_{gg}^{(1)}} \to 2N_c \frac{z^2 T + (1-z)^2 U}{z^2+(1-z)^2}, \quad \Big|_{\mathcal{F}_{gg}^{(2)}} \to N_c(T+U), \quad \Big|_{\mathcal{F}_{gg}^{(3)}} \to 2N_c(T+U).$$
At symmetric $z = 1/2$ ($T=U=-\ln 2$, $z^2+(1-z)^2 = 1/2$), these evaluate to $-2N_c\ln 2$, $-2N_c\ln 2$, and $-4N_c\ln 2$ (**ratio $1:1:2$**), reflecting the distinct planar double-line flows $\mathrm{Tr}[t^1 t^3 t^4 t^2]$ ($\mathcal{F}_{gg}^{(1)}$) vs $\mathrm{Tr}[t^1 t^3 t^2 t^4]$ ($\mathcal{F}_{gg}^{(3)}$). In the 8D KS basis ($N_c=3$), $\{C_1,C_2,C_3\}$ decouples while $\{C_4..C_8\}$ is an irreducible $5\times 5$ block in which $M_U$ excites the tree-absent decuplet $C_7$ ($\mathbf{10}+\overline{\mathbf{10}}$).

---

## 6. Saturation Regime ($k_{g\perp} \sim Q_s$, $\mathbf{z} \neq \mathbf{x}$) & Photon–Jet Connection

In $q(1)+A\to q(3)+g(4)+X$, a soft gluon emitted from leg $1$ with longitudinal fraction $z_s$ has target momentum fraction $x_s / x_g = z_q z_g k_{g\perp}^2/(z_s P_\perp^2)$. The target small-$x$ evolution covers $x_s > x_g$ ($z_s < z_q z_g k_{g\perp}^2/P_\perp^2$), whereas the lifetime- and angle-ordered CSS window $z_q z_g k_{g\perp}^2/P_\perp^2 < z_s < z_i k_{g\perp}/P_\perp$ maps to $x_g \frac{z_j k_{g\perp}}{P_\perp} < x_s < x_g$ (strictly outside target BK/JIMWLK evolution $x_s > x_g$, matching the fixed-$x_g$ CSS-JIMWLK setup of `2407.15960`, and giving $\int dz_s/z_s = \frac{1}{2}\ln(P_\perp^2/k_{g\perp}^2) + \ln(1/z_j)$). In this window, $1\to 1$ real has $U^\dagger(\mathbf{z})U(\mathbf{z})=\mathbf{1}$ and legs $3,4$ emit after the shockwave, leaving **only $1\to 3$ and $1\to 4$** dependent on $V(\mathbf{z})$.

We verified exact equality of real and virtual Wilson-line correlators, $V_{13}(\mathbf{x},\mathbf{x}',\mathbf{z}) = R_{13}(\mathbf{x},\mathbf{x}',\mathbf{z})$ and $V_{14}(\mathbf{x},\mathbf{x}',\mathbf{z}) = R_{14}(\mathbf{x},\mathbf{x}',\mathbf{z})$ (max error $\le 9.60\times 10^{-15}$ for $N_c=2..5$), and their exact closed-form expressions in terms of the 3-point correlator $G_2(\mathbf{x},\mathbf{x}';\mathbf{z}) \equiv \frac{1}{N_c}\mathrm{Tr}[\mathcal{A}_x W_{xz}]\mathrm{Tr}[W_{zx'}\mathcal{A}_{x'}] = \frac{1}{g^2 N_c}\mathrm{Tr}[(\partial_i V_x) V_z^\dagger]\mathrm{Tr}[V_z(\partial_i V_{x'}^\dagger)]$:
$$R_{13}(\mathbf{z}) = \left(\frac{F_1}{4N_c^2}-\frac{G_2(\mathbf{z})}{4}\right)\begin{pmatrix}1&1\\1&1\end{pmatrix} + \begin{pmatrix}\frac{1}{4}\mathrm{Tr}[\mathcal{A}_x\mathcal{A}_{x'}W_{zx'}W_{xz}]-\frac{1}{4}F_2 & \frac{1}{4}\mathrm{Tr}[\mathcal{A}_x W_{zx'}\mathcal{A}_{x'}W_{xz}] \\ \frac{1}{4}\mathrm{Tr}[\mathcal{A}_x W_{xz}\mathcal{A}_{x'}W_{zx'}] & 0\end{pmatrix},$$
$$R_{14}(\mathbf{z}) = \begin{pmatrix}\frac{N_c^2}{4}S_F(\mathbf{x},\mathbf{z})S_F(\mathbf{z},\mathbf{x}')F_{\rm WW}-\frac{1}{4}\mathrm{Tr}[\mathcal{A}_x W_{zx'}W_{xz}\mathcal{A}_{x'}] & -\frac{1}{4}\mathrm{Tr}[\mathcal{A}_x W_{zx'}\mathcal{A}_{x'}W_{xz}] \\ -\frac{1}{4}\mathrm{Tr}[\mathcal{A}_x W_{xz}\mathcal{A}_{x'}W_{zx'}] & \frac{N_c^2}{4}G_2(\mathbf{z})-\frac{1}{4}F_1\end{pmatrix}.$$
Subtracting the UV limit $\mathbf{z} = \mathbf{x}$ (where $G_2(\mathbf{x}) = 0$) cancels the off-diagonal terms identically:
$$\Delta R_{13+14}(\mathbf{z}) = \frac{N_c^2}{4}\begin{pmatrix}\big[S_F(\mathbf{x},\mathbf{z})S_F(\mathbf{z},\mathbf{x}')-S_F(\mathbf{x},\mathbf{x}')\big]F_{\rm WW} & 0 \\ 0 & G_2(\mathbf{z})\end{pmatrix} - \frac{G_2(\mathbf{z})}{4}\begin{pmatrix}1&1\\1&1\end{pmatrix} + \begin{pmatrix}\delta_{\rm nc}(\mathbf{z}) & 0 \\ 0 & 0\end{pmatrix},$$
where $\delta_{\rm nc}(\mathbf{z}) = \frac{1}{4}\big(\mathrm{Tr}[\mathcal{A}_x\mathcal{A}_{x'}W_{zx'}W_{xz}]-\mathrm{Tr}[\mathcal{A}_x W_{zx'}W_{xz}\mathcal{A}_{x'}]\big) - \frac{1}{4}(F_3-F_1)$ is subleading in $N_c$ (non-cyclic trace difference; verified to $1.20\times 10^{-15}$ at $N_c=3$ and $5.03\times 10^{-15}$ at $N_c=4$).

**Exact specialization to forward photon–jet production ($q + g^* \to q + \gamma$, $T_4 = 0$):**
$$R_{13}^{(\gamma)}(\mathbf{x},\mathbf{x}',\mathbf{z}) = \frac{N_c}{2}G_2(\mathbf{x},\mathbf{x}';\mathbf{z}) - \frac{1}{2N_c}F_1(\mathbf{x},\mathbf{x}') \qquad (\text{verified to } \le 6.87\times 10^{-16},\; N_c=2..5).$$
Even though $R_{13}^{(\gamma)}(\mathbf{x}) = -\frac{1}{2N_c}F_1$ is $\mathcal{O}(1/N_c^2)$-suppressed in the dilute limit, at $\mathbf{z}\neq\mathbf{x}$ the 3-point correlator $G_2(\mathbf{z}) \xrightarrow{N_c\to\infty} \frac{N_c}{g^2}\nabla_x S_F(\mathbf{x},\mathbf{z})\cdot\nabla_{x'} S_F(\mathbf{z},\mathbf{x}')$ promotes it to **leading $N_c$**, giving a nonlinear $\alpha_s N_c \ln(P_\perp^2/Q_s^2)$ single-log correction with the dipole/BK kernel $-\frac{(\mathbf{x}-\mathbf{x}')^2}{(\mathbf{z}-\mathbf{x})^2(\mathbf{z}-\mathbf{x}')^2}$. This directly illuminates the remark in `2610.26004` (`Marcos-toappear`).

Using the singularity-free conformal Möbius map $w = (z-x)/(z-x') = e^{u+i\theta}$ (Jacobian $du\,d\theta = \frac{r^2 d^2z}{|z-x|^2|z-x'|^2}$), the relative cross section acquires $+\frac{\alpha_s N_c}{2\pi}\ln(P_\perp^2/Q_s^2)\,\mathcal{B}_{\rm sat}^{(2)}(r)$ (half the BK color factor $N_c/2$, times $\Delta Y = \frac{1}{2}\ln(P_\perp^2/Q_s^2)$, times $4\pi/(2\pi^2)$; as a normalization check, setting $1 - S_F(r_1)S_F(r_2)/S_F(r)\to 1$ gives $\mathcal{B}_{\rm sat}^{(2)}\to \frac{1}{2}\ln(P_\perp^2 r^2)$ and reproduces the standard double log $\frac{\alpha_s N_c}{4\pi}\ln^2(P_\perp^2 r^2)$), where the dimensionless single-log coefficients (`data/saturation_bsat.json`) are:
$$\mathcal{B}_{\rm sat}^{(2)}(r) = \frac{1}{4\pi}\int du\,d\theta\left[1 - \frac{S_F(r_1)S_F(r_2)}{S_F(r)}\right], \qquad \mathcal{B}_{\rm sat}^{(1),\rm unnorm}(r) = \frac{1}{4\pi}\int du\,d\theta\left[-\nabla_x S_F(r_1)\cdot\nabla_{x'} S_F(r_2)\right].$$

**Convergence at $r Q_s = 1.0$ (MV dipole $S_F(r) = e^{-\frac{r^2 Q_s^2}{4}\ln(\frac{1}{r\Lambda}+e)}$, $\Lambda/Q_s = 0.241$):**

| $N_g$ | $u_{\max}$ | $\mathcal{B}_{\rm sat}^{(2)}$ | $\mathcal{B}_{\rm sat}^{(1),\rm unnorm}$ |
|---:|---:|---:|---:|
| 120 | 6.0 | 0.254038 | $-0.000414$ |
| 240 | 8.0 | 0.254044 | $-0.000416$ |
| 360 | 10.0 | 0.254044 | $-0.000416$ |
| 480 | 12.0 | 0.254044 | $-0.000416$ |

**Comparison across $r Q_s$ ($N_g=360, u_{\max}=10$), MV vs physical dipole $S_{\rm exp}(r)=(1+rQ_s)e^{-rQ_s}$ (satisfies $S(r_1)S(r_2)\le S(r)$ everywhere):**

| $r Q_s$ | MV $S_F$ | MV $\mathcal{B}_{\rm sat}^{(2)}$ | MV $\mathcal{B}_{\rm sat}^{(1),\rm unnorm}$ | Exp $S_F$ | Exp $\mathcal{B}_{\rm sat}^{(2)}$ | Exp $\mathcal{B}_{\rm sat}^{(1),\rm unnorm}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.1 | 0.991 | $+0.01689$ | $-0.01491$ | 0.995 | $+0.01045$ | $-0.00609$ |
| 0.3 | 0.939 | $+0.07496$ | $-0.03847$ | 0.963 | $+0.05098$ | $-0.01975$ |
| 0.6 | 0.816 | $+0.16414$ | $-0.03863$ | 0.878 | $+0.11729$ | $-0.02362$ |
| 1.0 | 0.618 | $+0.25404$ | $-0.00042$ | 0.736 | $+0.19430$ | $-0.00887$ |
| 1.5 | 0.384 | $+0.29943$ | $+0.05547$ | 0.558 | $+0.26936$ | $+0.01549$ |
| 2.0 | 0.209 | $+0.25330$ | $+0.08494$ | 0.406 | $+0.32584$ | $+0.03219$ |
| 2.5 | 0.100 | $+0.08971$ | $+0.08389$ | 0.287 | $+0.36867$ | $+0.03912$ |

Both UV ($r Q_s \to 0$) and IR ($r_1, r_2 \to \infty$) limits converge cleanly, confirming that these terms are strictly single-logarithmic ($\alpha_s N_c \ln(P_\perp^2/Q_s^2)$) rather than double-logarithmic. (The turnover of MV $\mathcal{B}_{\rm sat}^{(2)}$ at $r Q_s \ge 2$ reflects the well-known MV Gaussian-tail violation of $S(r_1)S(r_2)\le S(r)$ inside $|z|<r/2$; $S_{\rm exp}$ grows monotonically.)

---

## 7. Exact $SU(3)$ MV-Model Lattice Evaluation & Impact vs `2512.21466`

### 7.1 Multi-Slice $SU(3)$ MV Lattice (`data/mv_lattice.json`, $Q_s = 2.0$, $m_{\rm IR} = 0.2$, $L = 16$, $k_{\max} = 8$)

**Trotter convergence in $N_{\rm rap}$ at $r = 0.8$ ($r Q_s = 1.60$, $N_{\rm cfg} = 4000$):**

| $N_{\rm rap}$ | $\langle S_F\rangle$ | $\langle F_1\rangle$ | $\langle F_2\rangle$ | $\langle F_3\rangle$ | $\langle F_{\rm WW}\rangle$ | $\langle\mathcal{F}_{gg}^{(4)}\rangle$ | $\langle\mathcal{F}_{gg}^{(5)}\rangle$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 0.8481 | 1.5224 | 1.5299 | 1.3318 | 1.8527 | 1.8603 | 1.5354 |
| 8 | 0.8191 | 1.7054 | 1.7271 | 1.4668 | 2.1720 | 2.1673 | 1.7648 |
| 16 | 0.7895 | 1.8220 | 1.8751 | 1.5571 | 2.4567 | 2.4520 | 2.0045 |
| 32 | 0.7752 | 1.8441 | 1.9101 | 1.5569 | 2.5601 | 2.5616 | 2.0677 |
| Analytic | 0.7573 | 1.8896 | 2.0633 | — | 2.7247 | — | — |

Finite-difference step check (`eps_fd` $= 10^{-4}, 10^{-5}, 10^{-6}$, $N_{\rm rap}=8, N_{\rm cfg}=2000$): $\langle F_1\rangle = 1.67973389, 1.67973390, 1.67973390$ (8-digit invariance!).

**Full $r$-scan ($N_{\rm rap} = 16$, $N_{\rm cfg} = 6000$, $Q_s = 2.0$, $\epsilon = 10^{-5}$):**

| $r Q_s$ | $\langle S_F\rangle$ | $\langle F_1\rangle$ | $\langle F_2\rangle$ | $\langle F_3\rangle$ | $\langle F_3 - F_1\rangle$ | $\langle F_{\rm WW}\rangle$ | $\langle\mathcal{F}_{gg}^{(4)}\rangle$ | $\langle\mathcal{F}_{gg}^{(5)}\rangle$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.40 | 0.984 | $+4.590\pm 0.021$ | $+4.573\pm 0.021$ | $+4.509\pm 0.020$ | $-0.081$ | $+4.657$ | $+4.657$ | $+4.498$ |
| 0.80 | 0.939 | $+3.769\pm 0.018$ | $+3.727\pm 0.017$ | $+3.527\pm 0.016$ | $-0.242$ | $+4.002$ | $+4.003$ | $+3.555$ |
| 1.20 | 0.872 | $+2.772\pm 0.015$ | $+2.753\pm 0.014$ | $+2.456\pm 0.012$ | $-0.316$ | $+3.214$ | $+3.213$ | $+2.665$ |
| 1.60 | 0.792 | $+1.802\pm 0.014$ | $+1.854\pm 0.012$ | $+1.550\pm 0.011$ | $-0.252$ | $+2.420$ | $+2.415$ | $+1.983$ |
| 2.00 | 0.706 | $+1.014\pm 0.013$ | $+1.155\pm 0.010$ | $+0.900\pm 0.011$ | $-0.114$ | $+1.728$ | $+1.732$ | $+1.484$ |
| 2.50 | 0.605 | $+0.378\pm 0.013$ | $+0.610\pm 0.009$ | $+0.456\pm 0.011$ | $+0.077$ | $+1.125$ | $+1.109$ | $+1.053$ |
| 3.00 | 0.516 | $+0.100\pm 0.013$ | $+0.340\pm 0.008$ | $+0.238\pm 0.012$ | $+0.139$ | $+0.771$ | $+0.799$ | $+0.750$ |
| 3.60 | 0.421 | $-0.046\pm 0.012$ | $+0.183\pm 0.007$ | $+0.122\pm 0.012$ | $+0.168$ | $+0.560$ | $+0.587$ | $+0.508$ |

Notice that $\langle\mathcal{F}_{gg}^{(4)}\rangle \approx \langle F_{\rm WW}\rangle$ closely across all $r Q_s$ in the MV model, whereas $\langle F_3\rangle$ departs markedly from both $\langle F_1\rangle$ and $\langle F_2\rangle$ (up to $-14\%$ below $F_1$ at $r Q_s = 1.6$, crossing above $F_1$ near $r Q_s \approx 2.3$ by linear interpolation between $2.00$ and $2.50$ while $F_1$ turns negative), and $\langle\mathcal{F}_{gg}^{(5)}\rangle$ sits $\sim 18\%$ below $\langle F_{\rm WW}\rangle$ at $r Q_s = 1.6$.

### 7.2 Quantitative Impact vs `2512.21466` (`data/impact_study.json`)
Using 2-loop running $\alpha_s(\mu)$ ($n_f=3$, $\Lambda_{\rm QCD}=0.241\,\mathrm{GeV}$), $b_* = b/\sqrt{1+b^2/b_{\max}^2}$ ($b_{\max}=1.5\,\mathrm{GeV}^{-1}$), exact analytic MV-model formulas for $S_F, F_1, F_2, F_{\rm WW}, \mathcal{F}_{gg}^{(1..3)}$ ($Q_{s,p}^2=0.2\,\mathrm{GeV}^2$, $Q_{s,A}^2=1.0\,\mathrm{GeV}^2$), and $S_F$-interpolated lattice ratios $F_3/F_2, \mathcal{F}_{gg}^{(4)}/F_{\rm WW}, \mathcal{F}_{gg}^{(5)}/F_{\rm WW}$ (clamped to $1.0$ in the dilute limit), we compare four prescriptions on the parton-level $q_\perp$-spectrum ($q_\perp \in [0.05, 8.0]\,\mathrm{GeV}$, 160 points, normalized $R_{pA} \equiv [\sigma_A/Q_{s,A}^2]/[\sigma_p/Q_{s,p}^2]$):
- `sc`: Scalar CSS of `2512.21466` at $Q^2 = \hat s = P_\perp^2/(z(1-z))$.
- `pt`: Scalar CSS of `2512.21466` at $Q^2 = P_\perp^2$ (isolates scale shift vs color mixing).
- `ln`: Exact pole-free large-$N_c$ per-operator resummed NLL (planar-dipole exponentials).
- `fn`: Exact pole-free finite-$N_c$ ($N_c=3$) one-loop matched NLL: $e^{-S_{\rm scal}}[S_{\rm LO}(b) - I_{\rm SL}(b,\hat s)(2M_T T + 2M_U U)]$.

**Hankel quadrature convergence** ($qg^*\to qg$, $P_\perp=10\,\mathrm{GeV}$, $z=0.5$, $Q_s^2=1.0$, `fn`, at $q_\perp = 0.2, 0.5, 1.0, 2.0\,\mathrm{GeV}$):
- $n_b=200, b_{\max}^{\rm grid}=8$: `[0.226214, 0.222755, 0.211067, 0.173975]`
- $n_b=400, b_{\max}^{\rm grid}=10$: `[0.226210, 0.222751, 0.211064, 0.173971]`
- $n_b=600, b_{\max}^{\rm grid}=12$: `[0.226212, 0.222753, 0.211066, 0.173973]` (5–6 significant digits).

**Selected summary table (nuclear target $Q_{s,A}^2 = 1.0\,\mathrm{GeV}^2$, $C_{\rm NP} = 0$; full 44-row table in `data/impact_study.json`):**

| Channel | $P_\perp$ [GeV] | $z$ | Peak `pt/sc` | Peak `ln/sc` | Peak `fn/sc` | $\Delta\mathrm{RMS}_A$ (`fn`) | $\Delta\mathrm{HWHM}_A$ (`fn`) | $\Delta R_{pA}(0.5)$ (`ln` / `fn`) | $F_3$ peak |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $qg^*\to qg$ | 5.0 | 0.15 | 2.604 | 3.158 | 1.972 | $-10.6\%$ | $-17.7\%$ | $-25.5\%$ / $-10.3\%$ | $+1.06\%$ |
| $qg^*\to qg$ | 5.0 | 0.30 | 1.948 | 2.037 | 1.626 | $-10.7\%$ | $-14.5\%$ | $-18.6\%$ / $-9.1\%$ | $+1.63\%$ |
| $qg^*\to qg$ | 5.0 | 0.50 | 1.715 | 1.607 | 1.423 | $-8.5\%$ | $-11.5\%$ | $-13.3\%$ / $-7.5\%$ | $+1.80\%$ |
| $qg^*\to qg$ | 5.0 | 0.70 | 1.777 | 1.525 | 1.368 | $-6.8\%$ | $-9.8\%$ | $-12.7\%$ / $-7.6\%$ | $+1.42\%$ |
| $qg^*\to qg$ | 10.0 | 0.30 | 2.315 | 2.143 | 1.660 | $-4.4\%$ | $-14.6\%$ | $-13.6\%$ / $-6.3\%$ | $+1.83\%$ |
| $qg^*\to qg$ | 10.0 | 0.50 | 2.055 | 1.667 | 1.449 | $-3.6\%$ | $-11.6\%$ | $-9.8\%$ / $-5.3\%$ | $+2.01\%$ |
| $qg^*\to qg$ | 20.0 | 0.50 | 2.263 | 1.690 | 1.461 | $-1.8\%$ | $-11.7\%$ | $-5.7\%$ / $-3.1\%$ | $+2.15\%$ |
| $gg^*\to q\bar q$ | 5.0 | 0.15 | 1.920 | 2.817 | 1.701 | $-8.5\%$ | $-10.4\%$ | $-28.1\%$ / $-16.3\%$ | — |
| $gg^*\to q\bar q$ | 5.0 | 0.30 | 1.668 | 1.858 | 1.312 | $-7.0\%$ | $-4.2\%$ | $-17.7\%$ / $-15.2\%$ | — |
| $gg^*\to q\bar q$ | 5.0 | 0.50 | 1.616 | 1.566 | 1.144 | $-4.4\%$ | $-1.2\%$ | $-9.6\%$ / $-12.3\%$ | — |
| $gg^*\to q\bar q$ | 10.0 | 0.50 | 1.958 | 1.610 | 1.199 | $-2.0\%$ | $-4.0\%$ | $-7.2\%$ / $-6.8\%$ | — |
| $gg^*\to gg$ | 5.0 | 0.15 | 2.474 | 2.465 | 1.782 | $-7.3\%$ | $-13.6\%$ | $-21.9\%$ / $-10.3\%$ | — |
| $gg^*\to gg$ | 5.0 | 0.30 | 1.964 | 1.819 | 1.509 | $-8.1\%$ | $-10.0\%$ | $-17.9\%$ / $-10.7\%$ | — |
| $gg^*\to gg$ | 5.0 | 0.50 | 1.825 | 1.638 | 1.408 | $-7.9\%$ | $-8.4\%$ | $-15.8\%$ / $-10.3\%$ | — |
| $gg^*\to gg$ | 10.0 | 0.50 | 2.184 | 1.712 | 1.466 | $-2.8\%$ | $-10.0\%$ | $-9.5\%$ / $-6.0\%$ | — |

*(Note: at $P_\perp = 20\,\mathrm{GeV}$ for $gg^*\to gg$, the scalar HWHM hits the $8.0\,\mathrm{GeV}$ grid ceiling, so only $P_\perp \le 10\,\mathrm{GeV}$ HWHMs are quoted above. **NNLL scale-choice caveat:** `ln` and `fn` above evaluate $S_{\rm scal}(b, \hat s) + I_{\rm SL}(b, \hat s)(2M_T T + 2M_U U)$, which is exact at NLL. Integrating $S_{\rm tot}(b, P_\perp^2)$ directly up to $P_\perp^2$ — differing by NNLL $\frac{1}{2}(\sum C_i)(T+U)^2$ and $[P_\perp^2, \hat s]$ running — yields smaller finite-$P_\perp$ peak ratios: for $qg^*\to qg$, `ln(s_hat)/sc` vs `direct(P_T^2)/sc` is `1.607` vs `1.229` at $(5, 0.5)$, `2.037` vs `1.419` at $(5, 0.3)$, `3.158` vs `1.822` at $(5, 0.15)$, and `1.667` vs `1.319` at $(10, 0.5)$; likewise `pt/sc = 1.715` at $(5, 0.5)$ overshoots `direct(P_T^2)/sc = 1.229` by $+40\%$.)*

**Sensitivity to $b_{\max}$ and $C_{\rm NP}$ ($qg^*\to qg$, $P_\perp = 5\,\mathrm{GeV}$, $z = 0.3$, $Q_{s,A}^2=1.0$):**
- $b_{\max} = 1.0, 1.5, 2.0\,\mathrm{GeV}^{-1}$ ($C_{\rm NP}=0$): peak `fn/sc` $= 1.654, 1.626, 1.605$; $\Delta\mathrm{HWHM} = -14.9\%, -14.5\%, -13.7\%$.
- $b_{\max} = 1.5\,\mathrm{GeV}^{-1}$, $C_{\rm NP}=2.3$ (`2512.21466` NP Sudakov): peak `fn/sc` $= 1.414$; $\mathrm{HWHM}$ drops from $4.50$ to $4.06\,\mathrm{GeV}$ ($-9.9\%$).

**Higher-order matrix-exponential and Coulomb/Glauber checks (`qg -> qg`, $z=0.3$, dilute $3\times 3$ basis):**
- Exact $\mathrm{Tr}[H_3 e^{-I_{\rm SL} M_{\rm dil}^T} S_3 e^{-I_{\rm SL} M_{\rm dil}}]/\mathrm{LO}$ vs scalar-ratio $e^{-2 I_{\rm SL} \langle M_{\rm dil}\rangle/\langle S_3\rangle}$: differs by $0.13\%$ ($I_{\rm SL}=0.02$), $0.77\%$ ($0.05$), $2.70\%$ ($0.10$), $8.47\%$ ($0.20$), $18.54\%$ ($0.35$) — clean $\mathcal{O}(I_{\rm SL}^2)$ non-commuting matrix-exponential effect.
- Coulomb/Glauber $i\pi$ phase $M_{\rm coul} = T_1\cdot T_2 + T_3\cdot T_4$: cancels **exactly** at one loop for real symmetric $S^{(0)}, H^{(0)}$ (residual `0.00e+00`), and re-emerges at two loops via the non-vanishing commutator $[\gamma^s_{\rm real}, \gamma^s_{\rm coul}]$ (relative shift $-0.0430, -1.2436, -3.8739$ at $I_{\rm SL}=0.01, 0.05, 0.10$, scaling as $\mathcal{O}(I_{\rm SL}^2\pi^2)$).

---

## 8. Closest Prior Results, Literature Audit & Published Typos Flagged

### Sources Opened and Compared
- **`arXiv:2610.26004v1`** (Caucal & Salazar, Oct 2026): Sec. 3.2.2 explicitly states PC-015083 is open and cites `Sun:2014gfa`, `Duan:2024nlr`, and `Marcos-toappear` (in-prep forward $\gamma$+jet saturation study).
- **`arXiv:2512.21466v2`** (Caucal et al., PLB 879, 2026): Eqs. `eq:double-inclusive`, `eq:tmds`, `eq:sqgqg`, `eq:sgggg` use a single scalar Sudakov per channel with collinear FFs, omitting color-matrix mixing, all $\ln z_i$ terms, and new one-loop operators. *(Minor typo noted: line 365 — not line 366, which is the genuine $2 W_{gg\to q\bar q}$ term — writes both $\mathcal{F}_{gg}^{(1,2)}$ and $\mathcal{H}_{gg\to q\bar q}^{(1,2)}$ instead of $\mathcal{F}_{qg}^{(1,2)}$ and $\mathcal{H}_{qg\to qg}^{(1,2)}$ in the $h_1\leftrightarrow h_2$ swapped term.)*
- **`arXiv:2405.19404v1`** (Caucal & Salazar, JHEP 12 (2024) 130): DIS dihadrons ($\gamma^*$ colorless; single WW TMD, no color mixing). Our general formula reproduces Eqs. `eq:CSS-TMD` and `eq:Sudakov-WW` identically.
- **`arXiv:2612.19884`** (Dai et al., Dec 2026): NLO+PS in $qA\to qg$ single-inclusive spectra using scalar dipole Sudakov only.
- **`arXiv:1506.06170`** (Sun, Yuan & Yuan, PRD 92, 094007, 2015; companion to `1405.1105`): Moderate-$x$ $pp$ dijet color-space $H^{(0)}, S^{(0)}, W_{ij}, \Xi, \gamma^s$; no Wilson-line TMDs, no TMD FFs, no CGC shockwave calculation. **Typos verified directly from the opened TeX source (`dijet-sudakov.tex`):**
  1. $H^{(0)}_{qg\to qg}$ (lines 1603–1608) gives $\mathrm{Tr}[H^{(0)} S_3] - h_0^{\rm textbook} = \frac{(N_c^2-2)(s^2+u^2)}{2N_c^2 su}$ (`16.6738` vs `17.5016` at $N_c=3, s=1, t=-0.3, u=-0.7$);
  2. $\Xi_{qg\to qg}^{(3,3)}$ (line 2087) prints $(C_A^2-1)(C_F T + \frac{C_A}{2}U)$ instead of $C_A^2 C_F (C_F T + \frac{C_A}{2}U)$ (ratio $8$ vs $12$ at $N_c=3$);
  3. $S^{(1)}(k_t)$ for $qg\to qg$ (lines 2044–2045) swaps $C_A \leftrightarrow C_F$ on $\ln^2(1/R_{1,2}^2)$; $S^{(1)}(b)$ for $gg\to gg$ (line 2164) prints $\frac{C_F+C_A}{2}\frac{\pi^2}{3}$ instead of $C_A\frac{\pi^2}{3}$; $W^{(v)}_{qg\to qg}$ (line 959) omits $C_A$ on $\beta_0$;
  4. $gg\to \bar q q$ labels $3=\bar q, 4=q$ (swapping $T\leftrightarrow U$ relative to $3=q, 4=\bar q$).
- **`arXiv:1308.2993`** (Mueller, Xiao & Yuan, PRD 88, 114010, 2013): Large-$N_c$ double logs only for $pA$ dijets.
- **`arXiv:1503.03421`** (Kotko et al.) & **`arXiv:1101.0715`** (Dominguez et al.): LO TMD operators and hard factors (`1503.03421` uses $\mathcal{F}_{gg}^{(3)}=F_{\rm WW}$, $\mathcal{F}_{gg}^{(6)}=F_{\rm WW}|S_F|^2$; `1101.0715` Eq. `dijet` matches our sign of $\mathcal{F}_{gg}^{(2)}$).
- **`arXiv:2407.15960`** (Duan, Kovner & Lublinsky): CSS-JIMWLK Hamiltonian at fixed $x$; **`arXiv:2304.03304`** (Caucal et al., DIS back-to-back dijets at NLO); **`arXiv:1703.06163`** (Xiao, Yuan & Zhou, small-$x$ TMDs); **`arXiv:1001.2977`** (Rogers & Mulders, generalized TMD factorization breakdown); **`arXiv:1112.4405`** (Catani, de Florian & Rodrigo, space-like collinear factorization).

### Searches Performed
As documented in `.tmp/triage/cgc.md`, 14 `search_web` queries covering 2024–2026 arXiv preprints on forward $pA$ dijets/dihadrons, Sudakov color mixing, CSS-JIMWLK, virtual $pA$ dijets, and Wilson-line TMD bases (plus direct arXiv e-print downloads of all sources above, discovering `2612.19884`) confirmed that no published paper solves PC-015083.

---

## 9. Weakest Step & Open Remnants

1. **Uncomputed finite non-log $\mathcal{O}(\alpha_s)$ virtual coefficient functions** and full diagram-by-diagram shockwave calculation of $g^*$-initiated (`gg* -> qqbar`, `gg* -> gg`) emissions at $\mathbf{z} \neq \mathbf{x}$ (we proved the exact $\mathbf{z}\neq\mathbf{x}$ formulas for $q+A\to q+g+X$ and $q+A\to q+\gamma+X$, and the exact $\mathbf{z}=\mathbf{x}$ color-matrix formulas for all three channels).
2. **Parton-level MV impact study** (Sec. 7.2) does not include collinear PDF/FF convolutions, rcBK dipole evolution, or the finite-$N_c$ all-order evolution of the enlarged non-closed operator basis (for finite $N_c$, `fn` uses the pole-free one-loop matched formula rather than a matrix exponential on an enlarged operator space).
3. **Trotter discretization in the $SU(3)$ MV lattice:** at $N_{\rm rap}=16$ ($N_{\rm cfg}=6000$), $\langle S_F\rangle = 0.790$ vs exact continuum $0.757$ ($4.3\%$ offset; drops to $2.4\%$ at $N_{\rm rap}=32$, monotonically approaching $0.7573$). Because `F_3/F_2`, `F_gg4/F_WW`, `F_gg5/F_WW` shift weakly between $N_{\rm rap}=16$ and $32$ (`0.830` vs `0.815` for $F_3/F_2$), and $F_3$ itself is a $\sim 1.6\text{–}2.2\%$ peak effect, our quoted impact percentages are robust.
4. **Full all-order resummation of non-global logarithms** ($\mathcal{O}(\alpha_s^2)$) and **$\mathcal{O}(\alpha_s^2 \pi^2 \ln^2)$ Glauber/Coulomb super-leading-log commutators** (illustrated in Sec. 7.2) remain beyond one-loop matching.

---

## 10. Reproduction Command & Files

From the repository root (single-core, zero warnings, ~3 min runtime):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-015083/compute_pc015083.py
```

Deliverables under `submission/PC-015083/`:
- `compute_pc015083.py` — complete self-contained verification, lattice MV, Möbius quadrature, and impact study script.
- `solution.md` — this report.
- `data/algebra_checks.json` — exact finite-$N_c$ errors ($N_c=2..5$), $F_3$ independence & Hermiticity, $SU(3)$ Cayley–Hamilton residual, SymPy formulas, rapidity/eikonal integral checks, and `1506.06170` audit.
- `data/mv_lattice.json` — $N_{\rm rap}=4,8,16,32$ convergence, `eps_fd` invariance check, and 8-point $r$-scan.
- `data/saturation_bsat.json` — conformal Möbius convergence ($N_g=120..480$) and MV vs physical-dipole tables.
- `data/impact_study.json` — Hankel convergence, full 44-row impact scan, $b_{\max}/C_{\rm NP}$ sensitivity, dilute matrix-exponential comparison, and 1-/2-loop Coulomb/Glauber checks.
