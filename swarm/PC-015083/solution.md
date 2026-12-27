# PC-015083: Sudakov Matching for Forward Dihadrons in Proton–Nucleus Collisions

**Recommended verdict:** `result` (negative answer to universal separate CSS evolution at NLL/single-log accuracy; positive at strict LL/double-log accuracy in the perturbative window $Q_s \ll k_{g\perp} \ll P_\perp$).

---

## 1. Executive Summary, Prior Status & Exact Scope

**Question.** In inclusive forward production of two nearly back-to-back hard hadrons in $pA$ collisions ($q_\perp \ll P_\perp$, small nuclear $x_g$), can the one-loop small-$x$ cross section be matched using a *separate* Collins–Soper–Sterman (CSS) evolution for each target parton distribution and each parton-to-hadron fragmentation function, both differential in transverse momentum, and how are the one-loop logarithms assigned when soft exchanges mix the hard color channels?

**Prior status and scope of new contributions.** As already stated in `arXiv:2610.26004` (Sec. 3.2.2, citing Sun, Yuan & Yuan, `arXiv:1405.1105`, PRL 113, 232001 (2014)), for forward two-particle production in proton–nucleus collisions the soft factor is a matrix in color space, so Sudakov resummation mixes the different gluon TMDs rather than acting on each of them separately. We do **not** claim the qualitative existence of color-matrix mixing as new. Our specific additions beyond `arXiv:2610.26004` and `arXiv:1405.1105` / `arXiv:1506.06170` are:
1. **Explicit small-$x$ Wilson-line operator coefficients** ($S^{(0)}, M_T, M_U$ in the local $\mathbf{z}=\mathbf{x}$ window across all three forward $pA$ channels $qg^*\to qg$, $gg^*\to q\bar q$, and $gg^*\to gg$ at finite and large $N_c$, including the exact $SU(3)$ Cayley–Hamilton reduction in $gg^*\to gg$, exact matching to the moderate-$x$ dilute matrices, and exact matching to DIS dihadrons `arXiv:2405.19404`);
2. **Additional finite-$N_c$ 2-point Wilson-line operators** absent at LO in a given channel ($F_3 = \mathrm{Tr}[\mathcal{A}_x \mathcal{A}_{x'} W]$ in $qg^*\to qg$, $\mathcal{F}_{gg}^{(4)}$ in $gg^*\to q\bar q$, and $\mathrm{Re}(F_3 S_F^*)$ for $N_c \ge 4$ in $gg^*\to gg$), together with an exact all-$N_c$ twist-4 ($\mathcal{O}(G^2)$) expansion and a multi-slice $SU(3)$ MV-model lattice evaluation demonstrating $F_3 \neq F_1, F_2$;
3. **Saturation-regime ($\mathbf{z} \neq \mathbf{x}$) leading-$N_c$ nonlinear single-log terms** in $q+A\to q+g+X$ and $q+A\to q+\gamma+X$, plus their explicit numerical inclusion in the $qg^*\to qg$ impact comparison against `arXiv:2512.21466`.

**Main findings (one-loop eikonal/CSS-window accuracy):**

1. **Double logarithms ($\alpha_s \ln^2(P_\perp^2/\mu_b^2)$) in the perturbative window $Q_s \ll k_{g\perp} \ll P_\perp$: YES — diagonal and assignable separately at all finite $N_c$.**  
   Because $R_{ii} = V_{ii} = C_i S^{(0)}$ for $i \in \{1, 3, 4\}$ (and for leg $1$ in real emissions, $U^\dagger(\mathbf{z})U(\mathbf{z}) = \mathbf{1}$ cancels the shockwave Wilson line), the leading double-log coefficient is strictly diagonal across all Wilson-line TMDs: $C_F + C_A$ in $qg^*\to qg$, $C_A + C_F$ in $gg^*\to q\bar q$, and $2C_A$ in $gg^*\to gg$ multiplying $\frac{\alpha_s}{2\pi}\ln^2(P_\perp^2/\mu_b^2)$. As in DIS dihadrons (`arXiv:2405.19404`), collinear FFs must be promoted to **TMD FFs** $\overline{D}_{h_1/c}(\zeta_1, b_\perp; \mu_F, P_\perp)$ and $\overline{D}_{h_2/d}(\zeta_2, b_\perp; \mu_F, P_\perp)$ (and the projectile PDF to a TMD PDF $f_a(x_p, b_\perp; \mu_F, P_\perp)$), absorbing $\frac{C_3+C_4}{2}\ln^2 - (B_3+B_4)\ln$ and $\frac{C_1}{2}\ln^2 - B_1\ln$ respectively.

2. **Single logarithms ($\alpha_s \ln(P_\perp^2/\mu_b^2)$): NO — universal separate CSS evolution fails, with distinct mechanisms at finite $N_c$ versus strict large $N_c$ (Sec. 2.3).**  
   Defining *separate CSS evolution* precisely (Sec. 2.3) as autonomous per-TMD evolution with (i) operator closure (no cross-operator mixing or new operators), (ii) flavor-intrinsic anomalous dimensions $(C_I, B_I)$ and external-parton kinematic rapidity scales $\zeta_I/P_\perp^2 = \text{const}\cdot z_3^{a_I} z_4^{b_I}(1+\chi^2)^{c_I}$, and (iii) operator universality across channels and a common external-parton scale assignment inside each channel:
   - **Why DIS (`arXiv:2405.19404` Eqs. 77–78) passes:** DIS ($\gamma^* g^*\to q\bar q$) has a 1-dimensional color space (one target gluon TMD $G_{\rm WW}$). Setting $\zeta_2 = P_\perp^2(1+\chi^2)^2$ and $\zeta_3 = \zeta_4 = \hat s = P_\perp^2/(z_1 z_2)$ reproduces Eqs. (77)–(78) identically with zero residual (`dis_2405_separate_css_residual = 0.0`); placing $-2C_F\ln(z_1 z_2)$ in $\mathcal{S}(P_\perp,\mu_b)$ in Eq. (78) is merely a scale repartitioning within a single color channel.
   - **What happens at strict large $N_c$:** In the local $\mathbf{z}=\mathbf{x}$ window, Condition (i) *does* hold — no LO 2-point operator turns into another and no new 2-point operator is generated; each LO operator receives a diagonal $z$-dependent single-log coefficient. However, standard separate CSS evolution still fails at strict large $N_c$ for three precise reasons:
     1. *Failure of Condition (iii) (channel-universal / operator-universal scales) at $\mathbf{z}=\mathbf{x}$:* Within a single channel at fixed $(P_\perp, z)$, different target gluon TMDs receive different single-log coefficients ($qg^*\to qg$: $F_1$ vs $F_2$ differ by $-2N_c\ln z_q$; $gg^*\to q\bar q$: $\mathcal{F}_{gg}^{(1)}$ vs $\mathcal{F}_{gg}^{(2)}$ differ for $z\neq 1/2$; $gg^*\to gg$: at $z=1/2$, $\mathcal{F}_{gg}^{(1)}, \mathcal{F}_{gg}^{(2)}, \mathcal{F}_{gg}^{(3)}$ receive $\mathbf{z}=\mathbf{x}$ coefficients in the ratio $1:1:2$ relative to $\hat s$, or $3:3:2$ relative to $P_\perp^2$). Moreover, even allowing each TMD operator its own scale $\zeta_k$, the required scale is **process-dependent**: with fixed projectile/FF scales $\zeta_1=P_\perp^2, \zeta_3=P_\perp^2/z_q^2, \zeta_4=P_\perp^2/z_g^2$, the same dipole TMD $F_1$ requires $\zeta_{F_1}=P_\perp^2/z_q^2$ in $qg^*\to qg$ versus $\zeta_{F_1}=P_\perp^2/z_\gamma^2$ in $qg^*\to q\gamma$.
     2. *Failure of Condition (ii) (kinematic scale / single exponential) at $\mathbf{z}=\mathbf{x}$:* In $gg^*\to q\bar q$ and $gg^*\to gg$, the single C-even operator $\mathcal{F}_{gg}^{(1)}$ receives contributions from *two* distinct planar color flows with weights $(1-z)^2$ and $z^2$ and distinct soft anomalous dimensions ($S_A$ vs $S_B$), yielding a non-power-law rational one-loop weight $2N_c\frac{z^2 T+(1-z)^2 U}{z^2+(1-z)^2}$ and a two-loop non-single-exponential shift $\frac{1}{2}\frac{z^2(1-z)^2}{[z^2+(1-z)^2]^2}(S_A-S_B)^2$. Thus large-$N_c$ ($\mathbf{z}=\mathbf{x}$) evolution diagonalizes only per *planar color-ordered hard-process topology*, not per TMD.
     3. *Failure of Condition (i) (operator closure) in the saturation regime $q_\perp \sim Q_s$ ($\mathbf{z}\neq\mathbf{x}$):* Even at strict large $N_c$, soft gluons emitted before the shockwave generate leading-$N_c$ nonlinear 3-point correlators ($[S_F(\mathbf{x},\mathbf{z})S_F(\mathbf{z},\mathbf{x}')-S_F(\mathbf{x},\mathbf{x}')]F_{\rm WW}$ and $G_2(\mathbf{x},\mathbf{x}';\mathbf{z})$) with the same $\alpha_s N_c \ln(P_\perp^2/Q_s^2)$ single logarithm, breaking even weakest diagonal 2-point matching.
   - **What fails unconditionally at finite $N_c$ (even at $\mathbf{z}=\mathbf{x}$):** True operator-to-operator mixing and non-closure of the LO 2-point Wilson-line basis occur at finite $N_c$: $qg^*\to qg$ generates the new Hermitian 2-point operator $F_3 = \mathrm{Tr}[\mathcal{A}_x\mathcal{A}_{x'}W]$ (linearly independent of 11 existing operators with relative residual `0.7061`; $SU(3)$ MV lattice separation `16.4σ` from $F_1$ and `16.2σ` from $F_2$ at $r Q_s = 1.20$), $gg^*\to q\bar q$ generates $\mathcal{F}_{gg}^{(4)}$, $gg^*\to gg$ involves $\mathrm{Re}(F_3 S_F^*)$ for $N_c\ge 4$ (reducing to 6 operators at $N_c=3$ via an exact $SU(3)$ Cayley–Hamilton identity, $\sigma_{\min}=5.39\times 10^{-16}$), and in the dilute limit $[M_T, M_U]\neq 0$ ($\|[M_T, M_U]\|_F = 6.7082$ at $N_c=3$ for $qg\to qg$) excites tree-absent color channels ($u_\perp$ in $qg\to qg$, decuplet $C_7$ in $gg\to gg$).

3. **Completeness by $q_\perp$ relative to $Q_s$ (Sec. 6.2):**
   - **$Q_s \ll q_\perp \ll P_\perp$, leading twist $(Q_s/q_\perp)^0$:** Our $\mathbf{z}=\mathbf{x}$ single-log result is **complete** across all three channels; all $\mathbf{z}\neq\mathbf{x}$ terms are power-suppressed as $(Q_s/q_\perp)^2\ln^p(q_\perp/Q_s)$, and all 2-point target TMDs collapse to the single dilute gluon distribution $F_{\rm dil}(q_\perp) \propto Q_s^2/q_\perp^2$ (with $\mathcal{F}_{gg}^{(2)} = 0$), recovering the moderate-$x$ dilute color-matrix soft anomalous dimension of `1405.1105` / `1506.06170`.
   - **$Q_s \ll q_\perp \ll P_\perp$, higher twist $(Q_s/q_\perp)^2$:** All non-trivial 2-point operator differences ($F_1-F_2$, $F_3-F_1$, $F_3-F_2$, $F_1-F_{\rm WW}$, $\mathcal{F}_{gg}^{(2)}$, $\mathcal{F}_{gg}^{(1)}-\mathcal{F}_{gg}^{(3)}$, $\mathcal{F}_{gg}^{(5)}-F_{\rm WW}$) first survive at **relative order $(Q_s/q_\perp)^2$** (twist-4, with $\ln(q_\perp/\Lambda)$ enhancements in the MV model; $\mathcal{F}_{gg}^{(4)}-F_{\rm WW}$ cancels at twist-4 and enters at $(Q_s/q_\perp)^4$). Crucially, the leading-$N_c$ $\mathbf{z}\neq\mathbf{x}$ saturation single-log terms enter at this **exact same power** $(Q_s/q_\perp)^2$ (enhanced as $(Q_s/q_\perp)^2\ln^2(q_\perp/Q_s)$ for $\mathcal{B}_{\rm sat}^{(2)} F_2$).
   - **$q_\perp \sim Q_s \ll P_\perp$ (saturation regime):** Both $\mathbf{z}=\mathbf{x}$ and $\mathbf{z}\neq\mathbf{x}$ terms are $\mathcal{O}(1)$ and multiply the same single logarithm $\alpha_s N_c \ln(P_\perp^2/Q_s^2)$. For **$qg^*\to qg$** (and $qg^*\to q\gamma$), combining Sections 3 and 6 gives the complete leading-$N_c$ single logarithm (plus exact finite-$N_c$ $\mathbf{z}=\mathbf{x}$, omitting only the $1/N_c^2$-suppressed non-cyclic 4-point trace $\delta_{\rm nc}(\mathbf{z})$ at $\mathbf{z}\neq\mathbf{x}$). For **$gg^*\to q\bar q$ and $gg^*\to gg$**, our $\mathbf{z}=\mathbf{x}$ single-log coefficients — explicitly including the large-$N_c$ $1:1:2$ ratio at $z=1/2$ and the $SU(3)$ 6-operator matrix — are **only part of the single-log answer** at $q_\perp \sim Q_s$ (and at relative order $(Q_s/q_\perp)^2$ for $q_\perp \gg Q_s$), because the leading-$N_c$ $\mathbf{z}\neq\mathbf{x}$ terms with the same $\alpha_s N_c \ln(P_\perp^2/Q_s^2)$ logarithm are not computed here for the $gg^*$ channels.

4. **Quantitative impact vs `arXiv:2512.21466` (MV-model parton-level study, $Q_{s,p}^2=0.2$, $Q_{s,A}^2=1.0\,\mathrm{GeV}^2$, Sec. 7.2):**
   - For **$qg^*\to qg$ including the leading-$N_c$ $\mathbf{z}\neq\mathbf{x}$ saturation terms** (which add extra Sudakov suppression $-\frac{\alpha_s N_c}{\pi}\ln(P_\perp^2/Q_s^2)\mathcal{B}_{\rm sat}^{(2)}$ on $F_2$ due to shockwave decoherence of before/after interference, shifting the peak by $-2.0\%$ to $-5.3\%$ relative to $\mathbf{z}=\mathbf{x}$ alone): at $P_\perp=5\,\mathrm{GeV}$, $z=0.5$ ($0.3$), the nuclear peak ratio vs `2512.21466` (`Q^2=\hat s`) is **1.365** (**1.573**) with running $\alpha_s$ over $[\max(\mu_b^2,Q_s^2), P_\perp^2]$ and **1.347** (**1.558**) with fixed $\alpha_s(\mu_{\rm sat})$ (compared to partial $\mathbf{z}=\mathbf{x}$-only **1.423** / **1.626**), the HWHM narrows by **$-8.6\%$** (**$-12.5\%$**) running / **$-7.5\%$** (**$-11.7\%$**) fixed (partial: $-11.5\%$ / $-14.5\%$), and $R_{pA}(0.5\,\mathrm{GeV})$ shifts by **$-8.4\%$** (**$-9.4\%$**) running / **$-8.4\%$** (**$-9.0\%$**) fixed (partial: $-7.5\%$ / $-9.1\%$). Including the non-perturbative Sudakov of `2512.21466` ($C_{\rm NP}=2.3$) at $(5, 0.3)$, the peak ratio is **1.395** (running) / **1.392** (fixed) vs **1.414** ($\mathbf{z}=\mathbf{x}$ partial), with HWHM narrowing by **$-9.0\%$** (partial: $-9.9\%$). The new operator $F_3$ alone shifts the $qg^*\to qg$ peak by **+1.6% to +2.2%** at $z\in[0.3,0.5]$, $P_\perp\in[5,20]\,\mathrm{GeV}$.
   - For **$gg^*\to q\bar q$ and $gg^*\to gg$ (partial $\mathbf{z}=\mathbf{x}$ color-matrix matching only, omitting uncomputed $\mathbf{z}\neq\mathbf{x}$ saturation terms):** at $P_\perp=5\,\mathrm{GeV}$, $z=0.5$ ($0.3$), partial finite-$N_c$ $\mathbf{z}=\mathbf{x}$ matching gives peak ratios **1.144** (**1.312**) and **1.408** (**1.509**) (partial large-$N_c$ $\mathbf{z}=\mathbf{x}$: **1.566** / **1.858** and **1.638** / **1.819**) and $R_{pA}(0.5\,\mathrm{GeV})$ shifts of **$-12.3\%$** (**$-15.2\%$**) and **$-10.3\%$** (**$-10.7\%$**).
   - **NNLL scale-choice spread:** Expanding around $Q^2 = \hat s$ vs integrating $S_{\rm tot}(b, P_\perp^2)$ directly up to $P_\perp^2$ differs at NNLL by $\frac{1}{2}(\sum C_i)(T+U)^2$ and $[P_\perp^2, \hat s]$ running (in $qg^*\to qg$, `ln(s_hat)/sc` vs `direct(P_T^2)/sc` is `1.607` vs `1.229` at $(5, 0.5)$ and `2.037` vs `1.419` at $(5, 0.3)$; `pt/sc = 1.715` overshoots `direct(P_T^2)/sc = 1.229` by $+40\%$).

**Explicit scope boundaries (what is *not* claimed here):**
- We do **not** compute the finite non-logarithmic $\mathcal{O}(\alpha_s)$ virtual coefficient functions for forward $pA$ dijets (`2009.11930` treats real corrections only), nor the $\mathbf{z}\neq\mathbf{x}$ saturation terms for $gg^*\to q\bar q$ and $gg^*\to gg$.
- We do **not** prove all-order factorization beyond one loop (all-order finite-$N_c$ resummation requires an enlarged non-closed operator basis / CSS-JIMWLK evolution, plus $\mathcal{O}(\alpha_s^2)$ non-global logarithms and $\mathcal{O}(\alpha_s^2\pi^2\ln^2)$ Coulomb/Glauber commutators).
- Our numerical comparison vs `2512.21466` is at **parton level** using MV-model TMDs (without collinear PDF/FF convolutions, rcBK evolution, or off-shell ITMD hard factors).

---

## 2. Conventions, Kinematics, DIS Benchmark & Definition of Separate CSS Evolution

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
- **$F_3 \equiv \mathrm{Tr}[\mathcal{A}_x \mathcal{A}_{x'} W]$ (new operator generated in $qg^*\to qg$ at finite $N_c$)**,
- $\mathcal{F}_{gg}^{(1)} \equiv F_1 S_F^*$, $\quad \mathcal{F}_{gg}^{(2)} \equiv \frac{1}{2}(G_2 + G_2^*)$ where $G_2 \equiv \frac{1}{N_c}\mathrm{Tr}[\mathcal{A}_x W^\dagger]\mathrm{Tr}[\mathcal{A}_{x'} W] = -\frac{1}{g^2 N_c}\mathrm{Tr}[(\partial_i V_x^\dagger) V_{x'}]\mathrm{Tr}[V_x(\partial_i V_{x'}^\dagger)]$ (since $\partial_i V^\dagger = -ig V^\dagger \mathcal{A}_i$, $(-ig)^2 = -g^2$ cancels the explicit minus sign in `2512.21466` Eq. `eq:tmds`, so $\mathcal{F}_{gg}^{(2)}$ matches `2512.21466` and `1101.0715` Eqs. `ggtoqqbar`–`dijet` with the exact same sign, giving $\mathcal{F}_{gg}^{(1)} + \mathcal{F}_{gg}^{(2)} > 0$ everywhere at $z = 1/2$),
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

**Exact benchmark check on DIS dihadrons (`arXiv:2405.19404`, $\gamma^* + g^* \to q + \bar q$):**  
Setting $T_1 = 0$ ($C_1=0, C_2=C_A, C_3=C_4=C_F$) gives $M_T = M_U = C_A/2$, $\sum C_i = C_A + 2C_F$. At photon virtuality $Q_\gamma^2 > 0$ ($\chi^2 = z_1 z_2 Q_\gamma^2/P_\perp^2$), $2p_2\cdot k_3 = P_\perp^2(1+\chi^2)/z_2$ and $2p_2\cdot k_4 = P_\perp^2(1+\chi^2)/z_1$ shift $J_{23}, J_{24}$ by $+2\ln(1+\chi^2)$. Substituting yields:
$$S_{\rm tot}^{\gamma^* g^*\to q\bar q} = \underbrace{2\cdot\frac{\alpha_s C_F}{2\pi}\!\left[\frac{1}{2}\ln^2\frac{P_\perp^2}{\mu_b^2}-\frac{3}{2}\ln\frac{P_\perp^2}{\mu_b^2}\right]}_{\overline{D}_{h_1/q}\,\overline{D}_{h_2/\bar q}\text{ (`2405.19404` Eq. 77)}} + \underbrace{\frac{\alpha_s N_c}{\pi}\!\left[\frac{1}{4}\ln^2\frac{P_\perp^2}{\mu_b^2} + \left(\ln(1+\chi^2)-\frac{C_F}{N_c}\ln(z_1 z_2)-\bar\beta_0\right)\ln\frac{P_\perp^2}{\mu_b^2}\right]}_{\mathcal{S}(P_\perp,\mu_b)\text{ (`2405.19404` Eq. 78)}},$$
where $\bar\beta_0 \equiv \beta_0/N_c = (11N_c - 2N_f)/(12N_c)$. Every sign, factor of 2, and Casimir reproduces `2405.19404` Eqs. (77)–(78) (`eq:CSS-TMD`, `eq:Sudakov-WW`) identically.

**Exact relation to `2512.21466` at $Q^2 = \hat s = P_\perp^2/(z_3 z_4)$:**  
Expanding $\frac{1}{2}\ln^2(\hat s/\mu_b^2) = \frac{1}{2}\ln^2(P_\perp^2/\mu_b^2) - (T+U)\ln(P_\perp^2/\mu_b^2) + \frac{1}{2}(T+U)^2$ absorbs $-(\sum C_i)(T+U)\ln(P_\perp^2/\mu_b^2)$ automatically into the scalar Sudakov $S_{ij\to kl}(b_\perp, \hat s)$ of `2512.21466` Eqs. `eq:sqgqg`–`eq:sgggg`. Therefore, up to NNLL/$\mathcal{O}(\alpha_s)$ non-logarithmic terms $\frac{1}{2}(\sum C_i)(T+U)^2$ and the $\mathbf{z}\neq\mathbf{x}$ saturation corrections of Sec. 6, **the $\mathbf{z}=\mathbf{x}$ NLL difference between full color-matrix matching and `2512.21466` at $Q^2 = \hat s$ is:**
$$\Delta S_{\rm NLL}^{(\mathbf{z}=\mathbf{x})}(b_\perp, \hat s) \equiv S_{\rm tot}^{(\mathbf{z}=\mathbf{x})} - S_{ij\to kl}^{(2512)}(b_\perp, \hat s) = \int_{\mu_b^2}^{\hat s}\frac{d\mu^2}{\mu^2}\frac{\alpha_s(\mu)}{2\pi}\,\Big[2 M_T \ln z_4 + 2 M_U \ln z_3\Big] \quad\text{(acting as a matrix on }S^{(0)}\text{)}.$$
(Since $T, U < 0$ and $M_T, M_U$ are predominantly positive, $\Delta S_{\rm NLL}^{(\mathbf{z}=\mathbf{x})} < 0$, meaning `2512.21466` **over-suppresses** the back-to-back peak.)

### 2.3 Precise Definition of Separate CSS Evolution, DIS Benchmark & Large-$N_c$ Re-derivation

To make the comparison between DIS (`2405.19404` Eq. 78) and forward $pA$ (at both large $N_c$ and finite $N_c$) completely precise, we define **separate CSS evolution** for a process with projectile TMD PDF $f_a(x_p, b_\perp; \mu, \zeta_1)$, target gluon TMDs $\mathcal{F}^{(k)}(x_g, b_\perp; \mu, \zeta_2^{(k)})$, and final-state TMD FFs $\overline{D}_{h_1/c}(\zeta_{h1}, b_\perp; \mu, \zeta_3)$, $\overline{D}_{h_2/d}(\zeta_{h2}, b_\perp; \mu, \zeta_4)$ as a factorized evolution in which each TMD $\Phi_I$ obeys an autonomous diagonal CSS equation (`2610.26004` Eq. `eq:sudakov`, Collins 2011):
$$\tilde\Phi_I(b_\perp; \mu_H, \zeta_I) = \exp\!\left(-\int_{\mu_b^2}^{\mu_H^2}\frac{d\mu^2}{\mu^2}\frac{\alpha_s(\mu)}{2\pi}\left[C_I \ln\frac{\zeta_I}{\mu^2} - B_I\right]\right)\tilde\Phi_I(b_\perp; \mu_b, \mu_b^2),$$
which at one-loop fixed coupling ($\mu_H = P_\perp$) contributes $\frac{\alpha_s}{2\pi}\left[\frac{C_I}{2}\ln^2\frac{P_\perp^2}{\mu_b^2} + \left(C_I \ln\frac{\zeta_I}{P_\perp^2} - B_I\right)\ln\frac{P_\perp^2}{\mu_b^2}\right]$ to $S_{\rm tot}$, subject to three conditions:
- **(i) Operator closure (no cross-operator mixing):** Each LO TMD operator is multiplied by a scalar factor; no LO operator turns into another operator and no new operator is generated.
- **(ii) Intrinsic anomalous dimensions and kinematic rapidity scales:** $(C_I, B_I)$ depend only on the parton color representation, and each Collins–Soper scale $\zeta_I$ is a kinematic hard scale of the external parton line, $\zeta_I / P_\perp^2 = \text{const}\cdot z_3^{a_I} z_4^{b_I} (1+\chi^2)^{c_I}$ (giving a pure linear combination of $\ln z_3, \ln z_4, \ln(1+\chi^2)$ with constant Casimir weights, and a single exponential per TMD to all orders).
- **(iii) Universality of TMD evolution:** A given target gluon TMD operator (e.g., $F_1$) obeys the same intrinsic CSS evolution across processes (modulo external kinematics tied to its parton line), and inside a fixed partonic channel with fixed external partons and kinematics $(P_\perp, z_3, z_4)$, a single choice of $(\zeta_1, \zeta_2, \zeta_3, \zeta_4)$ applies to all target gluon TMDs (universal per-parton CSS, as assumed in `2512.21466`).

**Why DIS (`arXiv:2405.19404` Eqs. 77–78) satisfies Conditions (i)–(iii):**  
In DIS ($\gamma^* + g^*(2) \to q(3, z_1) + \bar q(4, z_2)$), the hard color space is 1-dimensional (a single target gluon TMD, $G_{\rm WW}$). Choosing the pure kinematic scales
$$\zeta_2 = P_\perp^2 (1 + \chi^2)^2 \quad (\text{on } G_{\rm WW}), \qquad \zeta_3 = \zeta_4 = \hat s = M_{q\bar q}^2 = \frac{P_\perp^2}{z_1 z_2} \quad (\text{on } \overline{D}_{h_1/q}, \overline{D}_{h_2/\bar q})$$
gives $\sum_{I=2,3,4} C_I \ln(\zeta_I/P_\perp^2) = 2C_A \ln(1+\chi^2) - 2C_F \ln(z_1 z_2)$, reproducing the sum of `2405.19404` Eqs. (77) and (78) **identically** with zero residual (verified symbolically in `data/algebra_checks.json`: `dis_2405_separate_css_residual = 0.0`). In `2405.19404`, Eq. (77) simply evaluates $\overline{D}_{h_1/q}, \overline{D}_{h_2/\bar q}$ at $\zeta_3=\zeta_4=P_\perp^2$ and shifts the single common kinematic difference $-2C_F\ln(z_1 z_2)$ into the unique scalar soft factor $\mathcal{S}(P_\perp,\mu_b)$ of Eq. (78). Because the color space is 1-dimensional, this is an exact, unambiguous scale repartitioning within a single diagonal CSS evolution.

**Re-derivation of the large-$N_c$ conclusion for forward $pA$ from Conditions (i)–(iii):**
1. **What DOES hold at strict large $N_c$ in the local $\mathbf{z}=\mathbf{x}$ window:**  
   Condition (i) **holds** at strict large $N_c$ for $\mathbf{z}=\mathbf{x}$: across $qg^*\to qg$, $gg^*\to q\bar q$, and $gg^*\to gg$, no LO 2-point target TMD turns into another operator and no new 2-point operator is generated. Every LO operator is simply multiplied by a diagonal $z$-dependent single-log coefficient. *(In particular, the large-$N_c$ $1:1:2$ ratio in $gg^*\to gg$ at $z=1/2$ is differential per-operator suppression, **not** operator-to-operator mixing.)* Therefore, if one weakened "separate evolution" to require only Condition (i) at one loop in the $\mathbf{z}=\mathbf{x}$ window (allowing an arbitrary process- and operator-dependent $z$-function per LO TMD), strict large $N_c$ would pass; genuine operator-to-operator mixing and non-closure at $\mathbf{z}=\mathbf{x}$ is a **finite-$N_c$** obstruction.
2. **Why strict large $N_c$ STILL fails Conditions (ii)–(iii) at $\mathbf{z}=\mathbf{x}$:**
   - *Failure of Condition (iii) within each channel:* Unlike DIS, every forward $pA$ channel contains multiple target gluon TMDs sharing the exact same gluon Casimir $C_A$ and external kinematics $(P_\perp, z_3, z_4)$, yet receiving different single-log coefficients: $F_1$ vs $F_2$ differ by $-2N_c\ln z_q$ in $qg^*\to qg$; $\mathcal{F}_{gg}^{(1)}$ vs $\mathcal{F}_{gg}^{(2)}$ differ for $z\neq 1/2$ in $gg^*\to q\bar q$; $\mathcal{F}_{gg}^{(1)},\mathcal{F}_{gg}^{(2)}$ vs $\mathcal{F}_{gg}^{(3)}$ differ by $-2N_c\ln 2$ even at $z=1/2$ in $gg^*\to gg$. No single assignment of $(\zeta_1, \zeta_2, \zeta_3, \zeta_4)$ can match them simultaneously.
   - *Failure of Condition (iii) across processes even if each TMD operator gets its own scale $\zeta_k$:* Consider the dipole gluon TMD $F_1$ in $qg^*\to qg$ versus forward photon–jet $q(1)+g^*(2)\to q(3,z_q)+\gamma(4,z_\gamma)$ ($T_4=0$). In $qg^*\to q\gamma$, exact all-$N_c$ color algebra gives $M_T = -1/(2N_c)$, $M_U = C_A/2$, hence $2M_T - \sum C_i = -2C_A$ and $2M_U - \sum C_i = -2C_F$ (`data/algebra_checks.json`), so $S_{\rm SL}^{qg^*\to q\gamma}(P_\perp^2) = -\sum B_i - 2C_A\ln z_\gamma - 2C_F\ln z_q$. With fixed projectile/FF scales $\zeta_1=P_\perp^2$, $\zeta_3=P_\perp^2/z_q^2$, $\zeta_4=P_\perp^2/z_g^2$, the *same* dipole TMD $F_1$ must be assigned $\zeta_{F_1}=P_\perp^2/z_q^2$ in $qg^*\to qg$ (while $\zeta_{F_2}=P_\perp^2$) versus $\zeta_{F_1}=P_\perp^2/z_\gamma^2$ in $qg^*\to q\gamma$ (and similarly with $\zeta_1=\zeta_3=\zeta_4=\hat s$, where $F_1$ requires $-\hat t$ in $qg^*\to qg$ vs a different combination in $qg^*\to q\gamma$). Thus the single-log coefficient belongs to the color flow of the full hard process, not intrinsically to the TMD operator.
   - *Failure of Condition (ii) for $\mathcal{F}_{gg}^{(1)}$ in $gg^*\to q\bar q$ and $gg^*\to gg$:* The single C-even operator $\mathcal{F}_{gg}^{(1)}$ receives contributions from *two* distinct planar color flows with weights $(1-z)^2$ and $z^2$ and distinct soft anomalous dimensions $S_A \neq S_B$ (differing by $2N_c(T-U)$). At one loop this combines into the non-power-law rational weight $2N_c\frac{z^2 T + (1-z)^2 U}{z^2+(1-z)^2}$ (unlike DIS's constant-coefficient $-2C_F\ln(z_1 z_2)$), which cannot be written as $C_A\ln(\zeta/P_\perp^2)$ for any power-law kinematic scale $\zeta = P_\perp^2 z^a(1-z)^b$. Beyond one loop, the sum of two planar exponentials departs from any single exponential $[(1-z)^2+z^2]e^{-\bar S}$ at two loops by $+\frac{1}{2}\frac{z^2(1-z)^2}{[z^2+(1-z)^2]^2}(S_A-S_B)^2$ (`data/algebra_checks.json`). Thus large-$N_c$ ($\mathbf{z}=\mathbf{x}$) resummation diagonalizes only at the level of *planar color-ordered hard-process topologies*, not individual target TMDs.
3. **Failure of Condition (i) even at strict large $N_c$ when $q_\perp \sim Q_s$ ($\mathbf{z}\neq\mathbf{x}$):**  
   Once $\mathbf{z}\neq\mathbf{x}$ is included (Sec. 6), leading-$N_c$ soft emissions generate genuine 3-point nonlinear Wilson-line correlators ($[S_F(\mathbf{x},\mathbf{z})S_F(\mathbf{z},\mathbf{x}')-S_F(\mathbf{x},\mathbf{x}')]F_{\rm WW}$ and $G_2(\mathbf{x},\mathbf{x}';\mathbf{z})$) with the same $\alpha_s N_c\ln(P_\perp^2/Q_s^2)$ single logarithm, breaking Condition (i) (2-point operator closure) even at strict large $N_c$.

| Process / Regime | (i) 2-pt Closure (no mixing / new ops) | (ii) Kinematic $\zeta_I$ & single exp per TMD | (iii) Universal per-parton / per-TMD CSS | Overall Separate CSS Verdict |
|---|---|---|---|---|
| DIS $\gamma^* g^*\to q\bar q$ (`2405.19404`) | **Yes** (1D color space) | **Yes** ($\zeta_2=P_\perp^2(1+\chi^2)^2$, $\zeta_{3,4}=\hat s$) | **Yes** (unique target TMD $G_{\rm WW}$) | **PASSES** |
| Forward $pA$, large $N_c$, $\mathbf{z}=\mathbf{x}$ | **Yes** (diagonal per LO op) | **No** ($\mathcal{F}_{gg}^{(1)}$ splits into 2 planar flows) | **No** ($F_1\neq F_2$; $\zeta_{F_1}$ process-dependent) | **FAILS** (ii)–(iii); diagonal only per planar flow |
| Forward $pA$, large $N_c$, $\mathbf{z}\neq\mathbf{x}$ ($q_\perp\sim Q_s$) | **No** (3-pt nonlinear correlators) | **No** | **No** | **FAILS** (i)–(iii) |
| Forward $pA$, finite $N_c$, $\mathbf{z}=\mathbf{x}$ | **No** ($F_3$, $\mathcal{F}_{gg}^{(4)}$, $[M_T,M_U]\neq 0$) | **No** | **No** | **FAILS** (i)–(iii) unconditionally |

---

## 3. Channel 1: $q(1) + g^*(2) \to q(3, z_q) + g(4, z_g)$

In the exact LO correlation limit (`1101.0715`), the amplitude decomposes in the 2D color-ordered basis $\{M_1^b = \mathcal{A}_x t^b V_x,\; M_2^b = t^b \mathcal{A}_x V_x\}$ with amplitude vector $v = (1, -z_q)^T$ ($z \equiv z_q$, $z_g = 1-z$, $T = \ln(1-z)$, $U = \ln z$).

### 3.1 Exact Finite-$N_c$ Matrices at $\mathbf{z} = \mathbf{x}$ ($Q_s \ll k_{g\perp} \ll P_\perp$)
Verified by direct $SU(N_c)$ tensor contraction against random unitary Wilson lines and Hermitian gauge fields (`compute_pc015083.py`, `data/algebra_checks.json`): max errors are $6.67\times 10^{-16}$ ($N_c=2$), $1.04\times 10^{-14}$ ($N_c=3$), $7.06\times 10^{-14}$ ($N_c=4$), $2.20\times 10^{-13}$ ($N_c=5$).

$$S^{(0)} = \begin{pmatrix} \frac{N_c}{2} F_2 - \frac{1}{2N_c} F_1 & -\frac{1}{2N_c} F_1 \\ -\frac{1}{2N_c} F_1 & C_F F_1 \end{pmatrix}, \qquad R_{11} = V_{11} = R_{33} = C_F S^{(0)}, \qquad R_{44} = C_A S^{(0)}.$$
(Matches `1503.03421` Table `tab:TMDsgqqg` exactly; for real emission $1\to 1$, the soft gluon crosses the shockwave at the *same* coordinate $\mathbf{z}$ in amplitude and conjugate amplitude, so $V_z^\dagger t^e V_z V_z^\dagger t^e V_z = C_F\mathbf{1}$ gives $R_{11} = C_F S^{(0)}$ identically.)

$$R_{13} = V_{13} = \begin{pmatrix} \frac{1}{4N_c^2}F_1 - \frac{1}{4}F_2 + \frac{1}{4}F_3 & \left(\frac{1}{4}+\frac{1}{4N_c^2}\right)F_1 \\ \frac{1}{4N_c^2}F_1 + \frac{1}{4}F_3 & \frac{1}{4N_c^2}F_1 \end{pmatrix}, \quad R_{14} = V_{14} = \begin{pmatrix} \frac{N_c^2}{4}F_2 - \frac{1}{4}F_1 & -\frac{1}{4}F_1 \\ -\frac{1}{4}F_3 & -\frac{1}{4}F_1 \end{pmatrix}, \quad R_{34} = \begin{pmatrix} \frac{1}{4}F_3 & \frac{1}{4}F_1 \\ \frac{1}{4}F_1 & -\frac{N_c^2-1}{4}F_1 \end{pmatrix}.$$
(Here $R_{34} = +(T_3\cdot T_4)$.) Then $M_T = R_{13} + C_A S^{(0)} + R_{34} - R_{14}$ and $M_U = R_{14} + C_F S^{(0)} + R_{34} - R_{13}$ (since $-(T_2\cdot T_4) = (T_1+T_3+T_4)\cdot T_4 = -R_{14} + T_3\cdot T_4 + C_A S^{(0)}$).

Contracting with $v = (1, -z)^T$ yields the exact general-$N_c$ $\mathbf{z}=\mathbf{x}$ coefficients (`data/algebra_checks.json`):

| Operator | $v^T S^{(0)} v$ (LO) | $v^T (2M_T) v$ (coeff. of $T=\ln(1-z)$) | $v^T (2M_U) v$ (coeff. of $U=\ln z$) |
|---|---|---|---|
| $F_1 = \widetilde{\mathcal{F}}_{qg}^{(1)}$ | $\dfrac{N_c^2 z^2 - (1-z)^2}{2N_c}$ | $\dfrac{N_c^4 z^2 - N_c^2 + (1-z)^2}{2N_c^2}$ | $-z^2 + z - 1$ |
| $F_2 = \widetilde{\mathcal{F}}_{qg}^{(2)}$ | $\dfrac{N_c}{2}$ | $\dfrac{N_c^2 - 1}{2}$ | $N_c^2$ |
| **$F_3 = \mathrm{Tr}[\mathcal{A}_x\mathcal{A}_{x'} W]$** | **$0$** | **$1 - z$** | **$z$** |

- **$F_3$ cancels identically in the double log** (where $v^T(R_{13}+R_{14}-R_{34})v = v^T(-(T_1\cdot T_3+T_1\cdot T_4+T_3\cdot T_4))v$ has $F_3$ coefficient $\frac{1-z}{4} + \frac{z}{4} - \frac{1}{4} = 0$), and enters the single log at $\mathcal{O}(1/N_c^2)$ relative to leading $N_c$.
- **Strict large-$N_c$ limit ($\mathbf{z}=\mathbf{x}$):**
  $$\frac{2M_T T + 2M_U U}{\mathrm{LO}}\Big|_{F_1} \to N_c \ln z_g, \qquad \frac{2M_T T + 2M_U U}{\mathrm{LO}}\Big|_{F_2} \to N_c (\ln z_g + 2\ln z_q).$$
  This matches exact 't Hooft double-line planar dipole counting: $F_1$ ($c_2 = t^{a_4}t^{a_2}$) has planar chain $(1,2),(2,4),(4,3)$ giving $S_{\rm SL}(P_\perp^2) = -2N_c T - 3N_c U$ ($2M_T = N_c, 2M_U = 0$ relative to $-3N_c(T+U)$), while $F_2$ ($c_1 = t^{a_2}t^{a_4}$) has planar chain $(1,4),(4,2),(2,3)$ giving $S_{\rm SL}(P_\perp^2) = -2N_c T - N_c U$ ($2M_T = N_c, 2M_U = 2N_c$). As analyzed in Sec. 2.3, $F_1$ and $F_2$ remain diagonal at strict large $N_c$ ($\mathbf{z}=\mathbf{x}$), yet fail universal separate CSS because they differ by $-2N_c\ln z_q$ within the same channel and because $F_1$ requires a different rapidity scale in $qg^*\to qg$ versus $qg^*\to q\gamma$; at $q_\perp\sim Q_s$, the $\mathbf{z}\neq\mathbf{x}$ terms of Sec. 6 add leading-$N_c$ 3-point nonlinear single logs to both $F_1$ and $F_2$.
- **Exact dilute limit ($F_1=F_2=F_3=1$):** With $P = \begin{pmatrix} \frac{1}{2N_c} & \frac{1}{2} & \frac{1}{2} \\ \frac{1}{2N_c} & \frac{1}{2} & -\frac{1}{2} \end{pmatrix}$ mapping the 3D $t$-channel basis $\{C_1 = \delta^{ab}\delta_{dc}, C_2 = d^{abe}t^e, C_3 = if^{abe}t^e\}$ into $\{t^a t^b, t^b t^a\}$, $S^{(0)}$, $M_T$, and $M_U$ match $(P S_3 P^T)/(C_F C_A)$, $(P S_3 M_{T,3} P^T)/(C_F C_A)$, and $(P S_3 M_{U,3} P^T)/(C_F C_A)$ **identically** in SymPy, where $S_3 = \mathrm{diag}(2C_A^2 C_F, (C_A^2-4)C_F, C_A^2 C_F)$, $M_{T,3} = \mathrm{diag}(C_A+C_F, C_F, C_F)$, and
  $$M_{U,3} = \begin{pmatrix} 0 & 0 & 1 \\ 0 & C_A/2 & C_A/2 \\ 2 & (C_A^2-4)/(2C_A) & C_A/2 \end{pmatrix}.$$
  Here $\|[M_{T,3}, M_{U,3}]\|_F = 6.7082$ at $N_c=3$, and $M_{U,3}$ mixes out of the 2D color-ordered subspace into $u_\perp = (-(N_c^2-4)/(2N_c), 1, 0)^T$.

### 3.2 Properties of the New Operator $F_3 = \mathrm{Tr}[\mathcal{A}_x\mathcal{A}_{x'} W]$
- **Hermiticity:** $F_3(\mathbf{x}',\mathbf{x}) = F_3(\mathbf{x},\mathbf{x}')^*$ (verified to $1.57\times 10^{-16}$).
- **Linear independence:** Over 40 random $SU(3)$ configurations $(V_x, V_{x'}, \mathcal{A}_x, \mathcal{A}_{x'})$, the least-squares relative residual of $F_3$ projected onto the 11 operators $\{\mathcal{F}_{qg}^{(1,2)}, F_{\rm WW}, \mathcal{F}_{gg}^{(1,1*,2,2*,3,4,5)}, F_1^*\}$ is **`0.7061`** (`data/algebra_checks.json`).
- **Twist-4 separation & MV lattice distinguishability:** Analytically (Sec. 6.2), $(F_3 - F_1)/(N_c C_F) = -N_c G\nabla^2 G + \frac{N_c}{2}(G')^2 + \mathcal{O}(G^3)$ and $(F_3 - F_2)/(N_c C_F) = -\frac{N_c}{2}G\nabla^2 G + \frac{1}{N_c}(G')^2 + \mathcal{O}(G^3)$, so $F_3$ separates from $F_1, F_2$ at leading $N_c$ starting at relative order $(Q_s/q_\perp)^2$. In the $SU(3)$ MV lattice (Sec. 7.1, `data/mv_lattice.json`), at $r Q_s = 1.20$, $\langle F_3\rangle = 2.456\pm 0.012$ vs $\langle F_1\rangle = 2.772\pm 0.015$ and $\langle F_2\rangle = 2.753\pm 0.014$ (uncorrelated quadrature: $\langle F_3-F_1\rangle = -0.316\pm 0.019$, `16.4σ`; $\langle F_3-F_2\rangle = -0.297\pm 0.018$, `16.2σ`; at $r Q_s = 1.60$, `14.2σ` and `18.9σ`, crossing above $F_1$ at $r Q_s \approx 2.30$).

---

## 4. Channel 2: $g(1) + g^*(2) \to q(3, z) + \bar q(4, 1-z)$

In the color-ordered basis $\{O_0(1) = \mathcal{A}_x V_x t^{a_1} V_x^\dagger \leftrightarrow t^{a_2}t^{a_1},\; O_0(2) = V_x t^{a_1} V_x^\dagger \mathcal{A}_x \leftrightarrow t^{a_1}t^{a_2}\}$ with amplitude vector $v = (1-z, z)^T$ ($T = \ln(1-z)$, $U = \ln z$), exact finite-$N_c$ $\mathbf{z}=\mathbf{x}$ verification passes to $2.71\times 10^{-15}$ ($N_c=3$) and $4.53\times 10^{-15}$ ($N_c=4$):
$$S^{(0)} = \begin{pmatrix} \frac{N_c}{2}\mathcal{F}_{gg}^{(1)} - \frac{1}{2N_c}F_{\rm WW} & \frac{N_c}{2}G_2^* - \frac{1}{2N_c}F_{\rm WW} \\ \frac{N_c}{2}G_2 - \frac{1}{2N_c}F_{\rm WW} & \frac{N_c}{2}F_1^* S_F - \frac{1}{2N_c}F_{\rm WW} \end{pmatrix},$$
$$M_T = \begin{pmatrix} -\frac{1}{2}\mathcal{F}_{gg}^{(4)} & -\frac{1}{2}\mathcal{F}_{gg}^{(4)} \\ \frac{N_c^2}{2}G_2 - \frac{1}{2}F_{\rm WW} & \frac{N_c^2}{2}F_1^* S_F - \frac{1}{2}F_{\rm WW} \end{pmatrix}, \qquad M_U = \begin{pmatrix} \frac{N_c^2}{2}\mathcal{F}_{gg}^{(1)} - \frac{1}{2}F_{\rm WW} & \frac{N_c^2}{2}G_2^* - \frac{1}{2}F_{\rm WW} \\ -\frac{1}{2}\mathcal{F}_{gg}^{(4)} & -\frac{1}{2}\mathcal{F}_{gg}^{(4)} \end{pmatrix}.$$
(Matches the moderate-$x$ $3\times 3$ $s$-channel basis identically in SymPy in the dilute limit $\mathcal{F}_{gg}^{(1)}=F_1^* S_F=F_{\rm WW}=\mathcal{F}_{gg}^{(4)}=1, G_2=0$.)

For real C-even averages ($F_1^* S_F = \mathcal{F}_{gg}^{(1)}$, $G_2 = G_2^* = \mathcal{F}_{gg}^{(2)}$), contracting with $v = (1-z, z)^T$ gives the $\mathbf{z}=\mathbf{x}$ coefficients:

| Operator | $v^T S^{(0)} v$ (LO) | $v^T(2M_T)v$ (coeff. of $T=\ln(1-z)$) | $v^T(2M_U)v$ (coeff. of $U=\ln z$) |
|---|---|---|---|
| $\mathcal{F}_{gg}^{(1)}$ | $\frac{N_c}{2}(2z^2-2z+1)$ | $N_c^2 z^2$ | $N_c^2(1-z)^2$ |
| $\mathcal{F}_{gg}^{(2)}$ | $N_c z(1-z)$ | $N_c^2 z(1-z)$ | $N_c^2 z(1-z)$ |
| $F_{\rm WW}$ | $-\frac{1}{2N_c}$ | $-z$ | $-(1-z)$ |
| **$\mathcal{F}_{gg}^{(4)}$** | **$0$** | **$-(1-z)$** | **$-z$** |

- **New finite-$N_c$ operator:** $\mathcal{F}_{gg}^{(4)} = \mathrm{Tr}[\mathcal{A}_x W \mathcal{A}_{x'} W^\dagger]$ is absent at LO in $gg^*\to q\bar q$ and is generated at one loop at $\mathcal{O}(1/N_c^2)$.
- **Large-$N_c$ ($\mathbf{z}=\mathbf{x}$) structure:** $\frac{2M_T T + 2M_U U}{\mathrm{LO}}\big|_{\mathcal{F}_{gg}^{(1)}} \to 2N_c \frac{z^2 T + (1-z)^2 U}{z^2+(1-z)^2}$ vs $N_c(T+U)$ on $\mathcal{F}_{gg}^{(2)}$ (for $z \neq 1/2$, differing by $N_c \frac{2z-1}{2z^2-2z+1}\ln\frac{1-z}{z}$, reflecting the two planar dipole chains $(3,2),(2,1),(1,4)$ and $(3,1),(1,2),(2,4)$ that both project onto $\mathcal{F}_{gg}^{(1)}$; see Sec. 2.3).
- **Completeness caveat ($q_\perp \sim Q_s$ and twist-4):** At leading twist $(Q_s/q_\perp)^0$ for $q_\perp \gg Q_s$, these $\mathbf{z}=\mathbf{x}$ coefficients are complete (where $\mathcal{F}_{gg}^{(2)}=0$ and $\mathcal{F}_{gg}^{(1)}=F_{\rm WW}=\mathcal{F}_{gg}^{(4)}=F_{\rm dil}$). At $q_\perp \sim Q_s$ (and at relative order $(Q_s/q_\perp)^2$ for $q_\perp \gg Q_s$), they represent **only the $\mathbf{z}=\mathbf{x}$ part** of the single-log result, because leading-$N_c$ $\mathbf{z}\neq\mathbf{x}$ terms with the same $\alpha_s N_c \ln(P_\perp^2/Q_s^2)$ logarithm are not computed here for $gg^*\to q\bar q$.

---

## 5. Channel 3: $g(1) + g^*(2) \to g(3, z) + g(4, 1-z)$

In the 2D adjoint DDM basis $\{O_0(1) = f_{a_1 a_3 c} f_{c a_2 a_4},\; O_0(2) = f_{a_1 a_4 c} f_{c a_2 a_3}\}$, the BCJ identity $t\,A(1,3,4,2) = u\,A(1,4,3,2)$ implies the exact amplitude vector $v = (z, 1-z)^T$ for *all* helicities (verified against the textbook squared amplitude $3 - \frac{tu}{s^2} - \frac{su}{t^2} - \frac{st}{u^2} \equiv \frac{(s^2-tu)^3}{s^2 t^2 u^2}$ and `1101.0715` Eq. `factggg`).

### 5.1 Exact All-$N_c$ Closed-Form Mixing Matrices ($\mathbf{z}=\mathbf{x}$)
Verified numerically to $5.35\times 10^{-15}$ ($N_c=2$), $2.14\times 10^{-14}$ ($N_c=3$), and $3.55\times 10^{-14}$ ($N_c=4$) (`data/algebra_checks.json`):
$$S^{(0)}_{11} = S^{(0)}_{22} = N_c^2\,\mathrm{Re}\,\mathcal{F}_{gg}^{(1)} + N_c^2\,\mathcal{F}_{gg}^{(3)} - 2F_{\rm WW} + \mathcal{F}_{gg}^{(4)} + \mathcal{F}_{gg}^{(5)}, \qquad S^{(0)}_{12} = S^{(0)}_{21} = N_c^2\,\mathcal{F}_{gg}^{(2)} + N_c^2\,\mathcal{F}_{gg}^{(3)} - 2F_{\rm WW} + \mathcal{F}_{gg}^{(4)} + \mathcal{F}_{gg}^{(5)},$$
(matching `1503.03421` Table `tab:TMDsgggg` exactly: $S^{(0)}_{11} = 2N_c^2 \Phi_{gg\to gg}^{(1)}$, $S^{(0)}_{12} = N_c^2 \Phi_{gg\to gg}^{(2)}$), and:
$$M_T = \begin{pmatrix} N_c S^{(0)}_{11} & N_c S^{(0)}_{12} \\ K_{gg}(N_c) & K_{gg}(N_c) \end{pmatrix}, \qquad M_U = \begin{pmatrix} K_{gg}(N_c) & K_{gg}(N_c) \\ N_c S^{(0)}_{12} & N_c S^{(0)}_{22} \end{pmatrix},$$
$$K_{gg}(N_c) = N_c\!\left[-2\,\mathrm{Re}\,\mathcal{F}_{gg}^{(1)} + 4\,\mathrm{Re}(F_3 S_F^*) + N_c^2\,\mathcal{F}_{gg}^{(3)} - F_{\rm WW} - 2\,\mathcal{F}_{gg}^{(2)} - 2\,\mathcal{F}_{gg}^{(4)} + \mathcal{F}_{gg}^{(5)}\right].$$
In the dilute limit ($V\to 1$), $K_{gg}^{\rm dil}(N_c) = N_c^3 = \frac{N_c}{2} S^{(0),\rm dil}_{22}(N_c)$ for all $N_c$.

### 5.2 Exact $SU(3)$ Cayley–Hamilton Identity and $N_c = 3$ 6-Operator Form ($\mathbf{z}=\mathbf{x}$)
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

*(Symmetry check: $v^T(2M_T)v|_{z\to 1-z} - v^T(2M_U)v \equiv 0$ identically.)*

### 5.3 Strict Large-$N_c$ Limit ($\mathbf{z}=\mathbf{x}$ Part Only): Differential `1 : 1 : 2` Ratios
At $N_c \to \infty$ in the local $\mathbf{z}=\mathbf{x}$ window, $K_{gg}(N_c)/N_c^3 \to \mathcal{F}_{gg}^{(3)}$, yielding diagonal per-operator coefficients:
$$\frac{2M_T T + 2M_U U}{\mathrm{LO}}\Big|_{\mathcal{F}_{gg}^{(1)}} \to 2N_c \frac{z^2 T + (1-z)^2 U}{z^2+(1-z)^2}, \quad \Big|_{\mathcal{F}_{gg}^{(2)}} \to N_c(T+U), \quad \Big|_{\mathcal{F}_{gg}^{(3)}} \to 2N_c(T+U).$$
At symmetric $z = 1/2$ ($T=U=-\ln 2$, $z^2+(1-z)^2 = 1/2$), these evaluate to $-2N_c\ln 2$, $-2N_c\ln 2$, and $-4N_c\ln 2$ (**ratio $1:1:2$** relative to $\hat s$, or $+6N_c\ln 2, +6N_c\ln 2, +4N_c\ln 2$, i.e. $3:3:2$, relative to $P_\perp^2$), reflecting the distinct planar double-line flows $\mathrm{Tr}[t^1 t^3 t^4 t^2]$ ($\mathcal{F}_{gg}^{(1)}$) vs $\mathrm{Tr}[t^1 t^3 t^2 t^4]$ ($\mathcal{F}_{gg}^{(3)}$). Note two important qualifications:
1. At strict large $N_c$ and $\mathbf{z}=\mathbf{x}$, no operator turns into another (Sec. 2.3): the $1:1:2$ ratio is differential per-operator suppression that violates universal separate CSS (Conditions (ii)–(iii)), whereas true operator-to-operator mixing into orthogonal channels (such as $M_U$ exciting the tree-absent decuplet $C_7 = \mathbf{10}+\overline{\mathbf{10}}$ in the 8D KS basis) is a finite-$N_c$ effect.
2. **Partial-answer qualification at $q_\perp \sim Q_s$ and twist-4:** As in Sec. 4, the $\mathbf{z}=\mathbf{x}$ coefficients in Sec. 5.1–5.3 (including the $1:1:2$ ratio) are complete at leading twist $(Q_s/q_\perp)^0$ for $q_\perp \gg Q_s$ (where $\mathcal{F}_{gg}^{(1)}=\mathcal{F}_{gg}^{(3)}=F_{\rm WW}=\mathcal{F}_{gg}^{(4)}=\mathcal{F}_{gg}^{(5)}=F_{\rm dil}$ and $\mathcal{F}_{gg}^{(2)}=0$), but represent **only the $\mathbf{z}=\mathbf{x}$ part** of the single-log answer at $q_\perp \sim Q_s$ (and at relative order $(Q_s/q_\perp)^2$ for $q_\perp \gg Q_s$), because the leading-$N_c$ $\mathbf{z}\neq\mathbf{x}$ saturation terms with the same $\alpha_s N_c\ln(P_\perp^2/Q_s^2)$ logarithm are not computed here for $gg^*\to gg$.

---

## 6. Saturation Regime ($k_{g\perp} \sim Q_s$, $\mathbf{z} \neq \mathbf{x}$), Photon–Jet Connection & Twist-4 Scaling

### 6.1 Exact $\mathbf{z} \neq \mathbf{x}$ Correlators, Corrected Sign/Normalization, and Photon–Jet Limit
In $q(1)+A\to q(3)+g(4)+X$, a soft gluon emitted from leg $1$ with longitudinal fraction $z_s$ has target momentum fraction $x_s / x_g = z_q z_g k_{g\perp}^2/(z_s P_\perp^2)$. Target small-$x$ evolution covers $x_s > x_g$ ($z_s < z_q z_g k_{g\perp}^2/P_\perp^2$), whereas the lifetime- and angle-ordered CSS window $z_q z_g k_{g\perp}^2/P_\perp^2 < z_s < z_i k_{g\perp}/P_\perp$ maps to $x_g \frac{z_j k_{g\perp}}{P_\perp} < x_s < x_g$ (strictly outside target BK/JIMWLK evolution $x_s > x_g$, matching the fixed-$x_g$ CSS-JIMWLK setup of `2407.15960`, and giving $\Delta Y = \int dz_s/z_s = \frac{1}{2}\ln(P_\perp^2/k_{g\perp}^2) + \ln(1/z_j)$). In this window, $1\to 1$ real has $U^\dagger(\mathbf{z})U(\mathbf{z})=\mathbf{1}$ and legs $3,4$ emit after the shockwave, leaving **only $1\to 3$ and $1\to 4$** dependent on $V(\mathbf{z})$.

We verified exact equality of real and virtual Wilson-line correlators, $V_{13}(\mathbf{x},\mathbf{x}',\mathbf{z}) = R_{13}(\mathbf{x},\mathbf{x}',\mathbf{z})$ and $V_{14}(\mathbf{x},\mathbf{x}',\mathbf{z}) = R_{14}(\mathbf{x},\mathbf{x}',\mathbf{z})$ (max error $\le 9.60\times 10^{-15}$ for $N_c=2..5$), and their exact closed-form expressions in terms of the 3-point correlator $G_2(\mathbf{x},\mathbf{x}';\mathbf{z}) \equiv \frac{1}{N_c}\mathrm{Tr}[\mathcal{A}_x W_{xz}]\mathrm{Tr}[W_{zx'}\mathcal{A}_{x'}] = \frac{1}{g^2 N_c}\mathrm{Tr}[(\partial_i V_x) V_z^\dagger]\mathrm{Tr}[V_z(\partial_i V_{x'}^\dagger)]$:
$$R_{13}(\mathbf{z}) = \left(\frac{F_1}{4N_c^2}-\frac{G_2(\mathbf{z})}{4}\right)\begin{pmatrix}1&1\\1&1\end{pmatrix} + \begin{pmatrix}\frac{1}{4}\mathrm{Tr}[\mathcal{A}_x\mathcal{A}_{x'}W_{zx'}W_{xz}]-\frac{1}{4}F_2 & \frac{1}{4}\mathrm{Tr}[\mathcal{A}_x W_{zx'}\mathcal{A}_{x'}W_{xz}] \\ \frac{1}{4}\mathrm{Tr}[\mathcal{A}_x W_{xz}\mathcal{A}_{x'}W_{zx'}] & 0\end{pmatrix},$$
$$R_{14}(\mathbf{z}) = \begin{pmatrix}\frac{N_c^2}{4}S_F(\mathbf{x},\mathbf{z})S_F(\mathbf{z},\mathbf{x}')F_{\rm WW}-\frac{1}{4}\mathrm{Tr}[\mathcal{A}_x W_{zx'}W_{xz}\mathcal{A}_{x'}] & -\frac{1}{4}\mathrm{Tr}[\mathcal{A}_x W_{zx'}\mathcal{A}_{x'}W_{xz}] \\ -\frac{1}{4}\mathrm{Tr}[\mathcal{A}_x W_{xz}\mathcal{A}_{x'}W_{zx'}] & \frac{N_c^2}{4}G_2(\mathbf{z})-\frac{1}{4}F_1\end{pmatrix}.$$
Subtracting the UV limit $\mathbf{z} = \mathbf{x}$ (where $G_2(\mathbf{x}) = 0$) cancels the off-diagonal terms identically:
$$\Delta R_{13+14}(\mathbf{z}) = \frac{N_c^2}{4}\begin{pmatrix}\big[S_F(\mathbf{x},\mathbf{z})S_F(\mathbf{z},\mathbf{x}')-S_F(\mathbf{x},\mathbf{x}')\big]F_{\rm WW} & 0 \\ 0 & G_2(\mathbf{z})\end{pmatrix} - \frac{G_2(\mathbf{z})}{4}\begin{pmatrix}1&1\\1&1\end{pmatrix} + \begin{pmatrix}\delta_{\rm nc}(\mathbf{z}) & 0 \\ 0 & 0\end{pmatrix},$$
where $\delta_{\rm nc}(\mathbf{z}) = \frac{1}{4}\big(\mathrm{Tr}[\mathcal{A}_x\mathcal{A}_{x'}W_{zx'}W_{xz}]-\mathrm{Tr}[\mathcal{A}_x W_{zx'}W_{xz}\mathcal{A}_{x'}]\big) - \frac{1}{4}(F_3-F_1)$ is $1/N_c^2$-suppressed (verified to $1.20\times 10^{-15}$ at $N_c=3$ and $5.03\times 10^{-15}$ at $N_c=4$).

**Exact specialization to forward photon–jet production ($q + g^* \to q + \gamma$, $T_4 = 0$):**
$$R_{13}^{(\gamma)}(\mathbf{x},\mathbf{x}',\mathbf{z}) = \frac{N_c}{2}G_2(\mathbf{x},\mathbf{x}';\mathbf{z}) - \frac{1}{2N_c}F_1(\mathbf{x},\mathbf{x}') \qquad (\text{verified to } \le 6.87\times 10^{-16},\; N_c=2..5).$$
Even though $R_{13}^{(\gamma)}(\mathbf{x}) = -\frac{1}{2N_c}F_1$ is $\mathcal{O}(1/N_c^2)$-suppressed in the UV/dilute limit, at $\mathbf{z}\neq\mathbf{x}$ the 3-point correlator $G_2(\mathbf{z}) \xrightarrow{N_c\to\infty} \frac{N_c}{g^2}\nabla_x S_F(\mathbf{x},\mathbf{z})\cdot\nabla_{x'} S_F(\mathbf{z},\mathbf{x}')$ promotes it to **leading $N_c$**, illuminating `Marcos-toappear` cited in `2610.26004`.

**Exact sign and normalization of the $\mathbf{z}\neq\mathbf{x}$ single-log cross-section shift:**  
In LCPT, combining the real emission current $\mathcal{M}_{\rm real}^e(\mathbf{x},\mathbf{z}) = \psi_i(\mathbf{z}-\mathbf{x})[-O_{1z}^e + O_3^e + O_4^e]$ with virtual emissions at $\mathbf{x}$ and $\mathbf{x}'$ (fixed unambiguously by unitarity/KLN cancellation at $\mathbf{x}'=\mathbf{x}$ and verified against Mueller–Xiao–Yuan `arXiv:1308.2993` lines 1833 and 2146 for both $qg\to q\gamma$ and $qg\to qg$), the total $z_s \in [z_q z_g k_{g\perp}^2/P_\perp^2, z_i k_{g\perp}/P_\perp]$ radiation contribution to the cross section is
$$\delta\sigma_{\rm CSS} = -\frac{\alpha_s}{2\pi^2}\int d^2\mathbf{z}\,\frac{r^2}{r_1^2 r_2^2}\,\Delta Y\,v^T\Big[R_{11} + (T_3+T_4)^2 - 2\big(R_{13}(\mathbf{z})+R_{14}(\mathbf{z})\big)\Big]v,$$
where $r = |\mathbf{x}-\mathbf{x}'|$, $r_1 = |\mathbf{x}-\mathbf{z}|$, $r_2 = |\mathbf{z}-\mathbf{x}'|$. At $\mathbf{z}=\mathbf{x}$, the bracket reduces to $C_2 S^{(0)} = N_c S^{(0)}$ and reproduces the target-gluon double log $-\frac{\alpha_s N_c}{4\pi}\ln^2(P_\perp^2 r^2)$. Subtracting $\mathbf{z}=\mathbf{x}$ gives the UV- and IR-finite $\mathbf{z}\neq\mathbf{x}$ saturation single-log shift (dominated by $|\mathbf{z}|\sim 1/Q_s$, $\Delta Y = \frac{1}{2}\ln(P_\perp^2/Q_s^2)$):
$$\delta\sigma_{\rm sat} = +\frac{\alpha_s}{\pi^2}\left(\frac{1}{2}\ln\frac{P_\perp^2}{Q_s^2}\right)\int d^2\mathbf{z}\,\frac{r^2}{r_1^2 r_2^2}\,v^T\Delta R_{13+14}(\mathbf{z})v = -\frac{\alpha_s N_c}{\pi}\ln\frac{P_\perp^2}{Q_s^2}\left[\mathrm{lo}_{F_2}\,\mathcal{B}_{\rm sat}^{(2)}(r) + \mathrm{lo}_{F_1}^{\rm coeff}\,\frac{N_c}{g^2}\mathcal{B}_{\rm sat}^{(1),\rm unnorm}(r)\right],$$
where $\mathrm{lo}_{F_2} = \frac{N_c}{2}F_2$, $\mathrm{lo}_{F_1}^{\rm coeff} = \frac{N_c^2 z^2 - (1-z)^2}{2N_c}$ (neglecting only the $1/N_c^2$ trace $\delta_{\rm nc}(\mathbf{z})$), and using the singularity-free conformal Möbius map $w = (z-x)/(z-x') = e^{u+i\theta}$ ($du\,d\theta = \frac{r^2 d^2 z}{r_1^2 r_2^2}$):
$$\mathcal{B}_{\rm sat}^{(2)}(r) = \frac{1}{4\pi}\int du\,d\theta\left[1 - \frac{S_F(r_1)S_F(r_2)}{S_F(r)}\right], \qquad \mathcal{B}_{\rm sat}^{(1),\rm unnorm}(r) = \frac{1}{4\pi}\int du\,d\theta\left[-\nabla_x S_F(r_1)\cdot\nabla_{x'} S_F(r_2)\right].$$
*(Physical and BK consistency check: at $\mathbf{z}=\mathbf{x}$, before- and after-shockwave emissions interfere destructively, reducing the radiation color factor from $2N_c$ to $N_c$; at $\mathbf{z}\neq\mathbf{x}$, multiple scattering in the shockwave partially decoheres this interference ($S_F(r_1)S_F(r_2) < S_F(r)$), **increasing** radiation and thus adding **further Sudakov suppression** $-\frac{\alpha_s N_c}{\pi}\ln(P_\perp^2/Q_s^2)\mathcal{B}_{\rm sat}^{(2)}(r) < 0$ to $\delta\sigma / \sigma_{\rm LO}$ — identically equal to one step of BK evolution of $S_F(r)$ and of $F_1 = \frac{N_c}{g^2}\nabla_x\cdot\nabla_{x'}S_F$ over $\Delta Y = \frac{1}{2}\ln(P_\perp^2/Q_s^2)$! Note that this corrects a sign and factor-of-2 error in an earlier draft of this section.)*

**Convergence at $r Q_s = 1.0$ (MV dipole $S_F(r) = e^{-\frac{r^2 Q_s^2}{4}\ln(\frac{1}{r\Lambda}+e)}$, $\Lambda/Q_s = 0.241$, `data/saturation_bsat.json`):**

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

Both UV ($r Q_s \to 0$) and IR ($r_1, r_2 \to \infty$) limits converge cleanly, confirming that these terms are strictly single-logarithmic ($\alpha_s N_c \ln(P_\perp^2/Q_s^2)$) rather than double-logarithmic. (The turnover of MV $\mathcal{B}_{\rm sat}^{(2)}$ at $r Q_s \ge 2$ reflects the known MV Gaussian-tail violation of $S(r_1)S(r_2)\le S(r)$ inside $|z|<r/2$; $S_{\rm exp}$ grows monotonically.)

### 6.2 Twist-4 ($(Q_s/q_\perp)^2$) Scaling for $q_\perp \gg Q_s$ and Completeness Map
To determine precisely for which $q_\perp$ relative to $Q_s$ the single-log result is complete and at what power of $Q_s/q_\perp$ the target-TMD operator differences survive, we computed the exact continuum multi-slice MV expansion to $\mathcal{O}(G^2)$ (twist-4) for all 9 two-point operators (`verify_dilute_twist4_scaling()` in `compute_pc015083.py`, `data/dilute_twist4.json`, verified by exact bivariate polynomial arithmetic to max error $0.00$ at $N_c=2$, $8.44\times 10^{-15}$ at $N_c=3$, and $1.78\times 10^{-15}$ at $N_c=4$). Writing $\mathcal{O}(r)/(N_c C_F) = c_0\nabla^2 G + c_{G\Delta}\, G\nabla^2 G + c_{(\nabla G)^2}\,(G')^2 + \mathcal{O}(G^3)$ (where $C_F G(r) = \frac{1}{4}r^2 Q_s^2 \ln(\frac{1}{r\Lambda}+e)$):

| Operator | $c_0$ (leading twist) | $c_{G\Delta}$ (all $N_c$) | $c_{(\nabla G)^2}$ (all $N_c$) | $N_c=3$ $(c_{G\Delta},\, c_{(\nabla G)^2})$ | Leading diff. vs $F_{\rm dil}$ ($q_\perp \gg Q_s$) |
|---|---:|---:|---:|---:|---|
| $F_{\rm WW}$ | $1$ | $-\frac{N_c}{2}$ | $0$ | $(-1.500,\, 0.000)$ | — (baseline) |
| $F_1$ | $1$ | $-C_F$ | $-C_F$ | $(-1.333,\, -1.333)$ | $(Q_s/q_\perp)^2\ln(q_\perp/\Lambda)$ vs $F_{\rm WW}$ |
| $F_2$ | $1$ | $-\frac{N_c}{2}-C_F$ | $-\frac{1}{2N_c}$ | $(-2.833,\, -0.167)$ | $(Q_s/q_\perp)^2$ vs $F_1$ ($1/N_c^2$ on $\ln$) |
| **$F_3$** | $1$ | $-N_c-C_F$ | $+\frac{1}{2N_c}$ | $(-4.333,\, +0.167)$ | $(Q_s/q_\perp)^2\ln(q_\perp/\Lambda)$ vs $F_1, F_2$ (leading $N_c$) |
| $\mathcal{F}_{gg}^{(1)}$ | $1$ | $-2C_F$ | $-\frac{N_c}{2}$ | $(-2.667,\, -1.500)$ | $(Q_s/q_\perp)^2\ln(q_\perp/\Lambda)$ vs $F_{\rm WW}$ |
| $\mathcal{F}_{gg}^{(2)}$ | $0$ | $+\frac{1}{N_c}$ | $+\frac{N_c}{2}$ | $(+0.333,\, +1.500)$ | $(Q_s/q_\perp)^2\ln(q_\perp/\Lambda)$ (leading $N_c$) |
| $\mathcal{F}_{gg}^{(3)}$ | $1$ | $-\frac{N_c}{2}-2C_F$ | $-\frac{1}{N_c}$ | $(-4.167,\, -0.333)$ | $(Q_s/q_\perp)^2$ vs $\mathcal{F}_{gg}^{(1)}$ ($1/N_c^2$ on $\ln$) |
| **$\mathcal{F}_{gg}^{(4)}$** | $1$ | $-\frac{N_c}{2}$ | $0$ | $(-1.500,\, 0.000)$ | **$(Q_s/q_\perp)^4$** vs $F_{\rm WW}$ (cancels at twist-4!) |
| **$\mathcal{F}_{gg}^{(5)}$** | $1$ | $-\frac{5N_c}{2}$ | $+N_c$ | $(-7.500,\, +3.000)$ | $(Q_s/q_\perp)^2\ln(q_\perp/\Lambda)$ vs $F_{\rm WW}$ (leading $N_c$) |

Meanwhile, at $r Q_s \ll 1$, the $\mathbf{z}\neq\mathbf{x}$ saturation terms scale as $\mathcal{B}_{\rm sat}^{(2)}(r) \sim \frac{1}{8}(r Q_s)^2 \ln^2\frac{1}{r Q_s}$ and $N_c\mathcal{B}_{\rm sat}^{(1),\rm unnorm}(r)/F_1(r) \sim -\mathcal{O}(1)\cdot(r Q_s)^2\ln\frac{1}{r Q_s}$ (`data/dilute_twist4.json`). Direct Euler-accelerated Hankel transforms to momentum space ($q_\perp \gg Q_s$, MV model, $Q_s=1, \Lambda=0.241$, zero warnings) confirm that **both** the 2-point operator differences and the $\mathbf{z}\neq\mathbf{x}$ saturation terms survive at the **same** relative order **$(Q_s/q_\perp)^2$** (up to logarithms):

| $q_\perp / Q_s$ | $q_\perp^2 \tilde F_1$ | $q_\perp^2\frac{\tilde F_1 - \tilde F_2}{\tilde F_1}$ | $q_\perp^2\frac{\tilde F_1 - \tilde F_{\rm WW}}{\tilde F_1}$ | $q_\perp^2\frac{\widetilde{\mathcal{F}}_{gg}^{(2)}}{\widetilde{\mathcal{F}}_{gg}^{(1)}}$ | $q_\perp^2\frac{\widetilde{\mathcal{F}}_{gg}^{(1)}-\widetilde{\mathcal{F}}_{gg}^{(3)}}{\widetilde{\mathcal{F}}_{gg}^{(1)}}$ | $q_\perp^2\frac{\widetilde{\mathcal{B}_{\rm sat}^{(2)} F_2}}{\tilde F_1}$ | $q_\perp^2\frac{N_c\widetilde{\mathcal{B}_{\rm sat}^{(1),\rm unnorm}}}{\tilde F_1}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 3.0 | 0.5304 | $-0.289$ | $+1.890$ | $-1.799$ | $+0.610$ | $-0.438$ | $+0.175$ |
| 5.0 | 0.4477 | $-0.975$ | $+2.395$ | $-3.263$ | $-0.787$ | $-3.466$ | $+1.122$ |
| 8.0 | 0.4426 | $-0.709$ | $+3.164$ | $-3.922$ | $-0.763$ | $-6.099$ | $+2.006$ |
| 12.0 | 0.4472 | $-0.675$ | $+3.874$ | $-4.627$ | $-0.700$ | $-8.676$ | $+2.866$ |
| 20.0 | 0.4549 | $-0.728$ | $+4.787$ | $-5.587$ | $-0.739$ | $-12.715$ | $+4.090$ |

**Resulting completeness summary:**
- **$Q_s \ll q_\perp \ll P_\perp$ at leading twist $(Q_s/q_\perp)^0$:** Complete across all three channels (all $\mathbf{z}\neq\mathbf{x}$ terms vanish; all target TMDs collapse to $F_{\rm dil}$, reproducing `1405.1105`/`1506.06170`).
- **$Q_s \ll q_\perp \ll P_\perp$ at twist-4 $(Q_s/q_\perp)^2$, and $q_\perp \sim Q_s \ll P_\perp$:** Operator differences survive at relative order $(Q_s/q_\perp)^2$ (and $\mathcal{O}(1)$ at $q_\perp \sim Q_s$), *simultaneously* with the $\mathbf{z}\neq\mathbf{x}$ saturation terms. Hence for $qg^*\to qg$ (and $qg^*\to q\gamma$), Sections 3 + 6 give the complete leading-$N_c$ single log (plus exact finite-$N_c$ $\mathbf{z}=\mathbf{x}$, missing only $1/N_c^2$ $\delta_{\rm nc}(\mathbf{z})$), whereas for $gg^*\to q\bar q$ and $gg^*\to gg$ our $\mathbf{z}=\mathbf{x}$ coefficients are **only part of the answer** whenever operator differences are retained!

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

Finite-difference step check (`eps_fd` $= 10^{-4}, 10^{-5}, 10^{-6}$, $N_{\rm rap}=8, N_{\rm cfg}=2000$): $\langle F_1\rangle = 1.67973389, 1.67973390, 1.67973390$ (8-digit invariance).

**Full $r$-scan ($N_{\rm rap} = 16$, $N_{\rm cfg} = 6000$, $Q_s = 2.0$, $\epsilon = 10^{-5}$):**

| $r Q_s$ | $\langle S_F\rangle$ | $\langle F_1\rangle$ | $\langle F_2\rangle$ | $\langle F_3\rangle$ | $\langle F_3 - F_1\rangle$ | $\langle F_{\rm WW}\rangle$ | $\langle\mathcal{F}_{gg}^{(4)}\rangle$ | $\langle\mathcal{F}_{gg}^{(5)}\rangle$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.40 | 0.984 | $+4.590\pm 0.021$ | $+4.573\pm 0.021$ | $+4.509\pm 0.020$ | $-0.081$ ($2.8\sigma$) | $+4.657$ | $+4.657$ | $+4.498$ |
| 0.80 | 0.939 | $+3.769\pm 0.018$ | $+3.727\pm 0.017$ | $+3.527\pm 0.016$ | $-0.242$ ($10.1\sigma$) | $+4.002$ | $+4.003$ | $+3.555$ |
| 1.20 | 0.872 | $+2.772\pm 0.015$ | $+2.753\pm 0.014$ | $+2.456\pm 0.012$ | $-0.316$ ($16.4\sigma$) | $+3.214$ | $+3.213$ | $+2.665$ |
| 1.60 | 0.792 | $+1.802\pm 0.014$ | $+1.854\pm 0.012$ | $+1.550\pm 0.011$ | $-0.252$ ($14.2\sigma$) | $+2.420$ | $+2.415$ | $+1.983$ |
| 2.00 | 0.706 | $+1.014\pm 0.013$ | $+1.155\pm 0.010$ | $+0.900\pm 0.011$ | $-0.114$ ($6.6\sigma$) | $+1.728$ | $+1.732$ | $+1.484$ |
| 2.50 | 0.605 | $+0.378\pm 0.013$ | $+0.610\pm 0.009$ | $+0.456\pm 0.011$ | $+0.077$ ($4.4\sigma$) | $+1.125$ | $+1.109$ | $+1.053$ |
| 3.00 | 0.516 | $+0.100\pm 0.013$ | $+0.340\pm 0.008$ | $+0.238\pm 0.012$ | $+0.139$ ($8.0\sigma$) | $+0.771$ | $+0.799$ | $+0.750$ |
| 3.60 | 0.421 | $-0.046\pm 0.012$ | $+0.183\pm 0.007$ | $+0.122\pm 0.012$ | $+0.168$ ($9.8\sigma$) | $+0.560$ | $+0.587$ | $+0.508$ |

This confirms our exact twist-4 results of Sec. 6.2: $\langle\mathcal{F}_{gg}^{(4)}\rangle \approx \langle F_{\rm WW}\rangle$ closely across small/moderate $r Q_s$ (since their difference vanishes identically through $\mathcal{O}(G^2)$!), whereas $\langle F_3\rangle$ sits markedly below $\langle F_1\rangle$ and $\langle F_2\rangle$ at small/intermediate $r Q_s$ (crossing above $F_1$ at $r Q_s = 2.30$ while $F_1$ turns negative), and $\langle\mathcal{F}_{gg}^{(5)}\rangle$ lies $\sim 18\%$ below $\langle F_{\rm WW}\rangle$ at $r Q_s = 1.6$.

### 7.2 Quantitative Impact vs `2512.21466` (`data/impact_study.json`)
Using 2-loop running $\alpha_s(\mu)$ ($n_f=3$, $\Lambda_{\rm QCD}=0.241\,\mathrm{GeV}$), $b_* = b/\sqrt{1+b^2/b_{\max}^2}$ ($b_{\max}=1.5\,\mathrm{GeV}^{-1}$), exact analytic MV-model formulas for $S_F, F_1, F_2, F_{\rm WW}, \mathcal{F}_{gg}^{(1..3)}$ ($Q_{s,p}^2=0.2\,\mathrm{GeV}^2$, $Q_{s,A}^2=1.0\,\mathrm{GeV}^2$), and $S_F$-interpolated lattice ratios $F_3/F_2, \mathcal{F}_{gg}^{(4)}/F_{\rm WW}, \mathcal{F}_{gg}^{(5)}/F_{\rm WW}$ (clamped to $1.0$ in the dilute limit), we compare the following prescriptions on the parton-level $q_\perp$-spectrum ($q_\perp \in [0.05, 8.0]\,\mathrm{GeV}$, 160 points, normalized $R_{pA} \equiv [\sigma_A/Q_{s,A}^2]/[\sigma_p/Q_{s,p}^2]$):
- `sc`: Scalar CSS of `2512.21466` at $Q^2 = \hat s = P_\perp^2/(z(1-z))$.
- `pt`: Scalar CSS of `2512.21466` at $Q^2 = P_\perp^2$.
- `ln (partial, z=x)`: Partial large-$N_c$ per-operator $\mathbf{z}=\mathbf{x}$ NLL (omitting $\mathbf{z}\neq\mathbf{x}$ saturation terms).
- `fn (partial, z=x)`: Partial finite-$N_c$ ($N_c=3$) one-loop matched $\mathbf{z}=\mathbf{x}$ NLL: $e^{-S_{\rm scal}}[S_{\rm LO}(b) - I_{\rm SL}(b,\hat s)(2M_T T + 2M_U U)]$ (omitting $\mathbf{z}\neq\mathbf{x}$ saturation terms).
- `fn+sat (qg*->qg, incl. z!=x)`: Finite-$N_c$ $\mathbf{z}=\mathbf{x}$ **plus** the leading-$N_c$ $\mathbf{z}\neq\mathbf{x}$ saturation single-log terms of Sec. 6.1, using the singularity-free kernel $F_{\rm WW}\frac{1}{4\pi}\int du\,d\theta[S_F(b)-S_F(r_1)S_F(r_2)]$ and $N_c\mathcal{B}_{\rm sat}^{(1),\rm unnorm}(b)$, evaluated with both running $\alpha_s$ over $[\mu_{\rm sat}^2, P_\perp^2]$ (`run`, $\mu_{\rm sat}^2=\max(\mu_b^2, Q_s^2)$) and fixed $\alpha_s(\mu_{\rm sat})$ (`fix`, since $\Delta Y$ is a rapidity integral at $k_{g\perp}\sim \mu_{\rm sat}$) as a scale-choice bracket.

**Hankel quadrature convergence** ($qg^*\to qg$, $P_\perp=10\,\mathrm{GeV}$, $z=0.5$, $Q_s^2=1.0$, `fn`, at $q_\perp = 0.2, 0.5, 1.0, 2.0\,\mathrm{GeV}$):
- $n_b=200, b_{\max}^{\rm grid}=8$: `[0.226214, 0.222755, 0.211067, 0.173975]`
- $n_b=400, b_{\max}^{\rm grid}=10$: `[0.226210, 0.222751, 0.211064, 0.173971]`
- $n_b=600, b_{\max}^{\rm grid}=12$: `[0.226212, 0.222753, 0.211066, 0.173973]` (5–6 significant digits).

**Table A: $qg^*\to qg$ impact summary — partial ($\mathbf{z}=\mathbf{x}$) vs full leading-$N_c$ $\mathbf{z}\neq\mathbf{x}$ saturation terms included ($Q_{s,A}^2=1.0\,\mathrm{GeV}^2$, $C_{\rm NP}=0$):**

| $P_\perp$ [GeV] | $z$ | `pt/sc` | Partial `ln/sc` ($\mathbf{z}=\mathbf{x}$) | Partial `fn/sc` ($\mathbf{z}=\mathbf{x}$) | **`fn+sat/sc`** (`run` / `fix`) | Sat. shift vs partial (`run` / `fix`) | $\Delta\mathrm{HWHM}_A$ (partial $\to$ `+sat run/fix`) | $\Delta R_{pA}(0.5)$ (partial $\to$ `+sat run/fix`) | $F_3$ peak |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 5.0 | 0.15 | 2.604 | 3.158 | 1.972 | **1.929 / 1.917** | $-2.2\%$ / $-2.8\%$ | $-17.7\% \to -16.3\% / -15.9\%$ | $-10.3\% \to -10.4\% / -10.1\%$ | $+1.06\%$ |
| 5.0 | 0.30 | 1.948 | 2.037 | 1.626 | **1.573 / 1.558** | $-3.2\%$ / $-4.1\%$ | $-14.5\% \to -12.5\% / -11.7\%$ | $-9.1\% \to -9.4\% / -9.0\%$ | $+1.63\%$ |
| 5.0 | 0.50 | 1.715 | 1.607 | 1.423 | **1.365 / 1.347** | $-4.1\%$ / $-5.3\%$ | $-11.5\% \to -8.6\% / -7.5\%$ | $-7.5\% \to -8.4\% / -8.4\%$ | $+1.80\%$ |
| 5.0 | 0.70 | 1.777 | 1.525 | 1.368 | **1.314 / 1.296** | $-3.9\%$ / $-5.3\%$ | $-9.8\% \to -6.9\% / -5.7\%$ | $-7.6\% \to -9.0\% / -9.4\%$ | $+1.42\%$ |
| 10.0 | 0.30 | 2.315 | 2.143 | 1.660 | **1.613 / 1.597** | $-2.8\%$ / $-3.8\%$ | $-14.6\% \to -12.6\% / -11.8\%$ | $-6.3\% \to -7.1\% / -7.1\%$ | $+1.83\%$ |
| 10.0 | 0.50 | 2.055 | 1.667 | 1.449 | **1.403 / 1.387** | $-3.1\%$ / $-4.3\%$ | $-11.6\% \to -9.3\% / -8.2\%$ | $-5.3\% \to -6.4\% / -6.5\%$ | $+2.01\%$ |
| 20.0 | 0.50 | 2.263 | 1.690 | 1.461 | **1.429 / 1.417** | $-2.2\%$ / $-3.0\%$ | $-11.7\% \to -10.0\% / -9.1\%$ | $-3.1\% \to -4.1\% / -4.3\%$ | $+2.15\%$ |

**Table B: $gg^*\to q\bar q$ and $gg^*\to gg$ — partial ($\mathbf{z}=\mathbf{x}$ color-matrix matching only, omitting uncomputed $\mathbf{z}\neq\mathbf{x}$ saturation terms; $Q_{s,A}^2=1.0\,\mathrm{GeV}^2$, $C_{\rm NP}=0$, full 44-row table in `data/impact_study.json`):**

| Channel | $P_\perp$ [GeV] | $z$ | `pt/sc` | Partial `ln/sc` ($\mathbf{z}=\mathbf{x}$) | Partial `fn/sc` ($\mathbf{z}=\mathbf{x}$) | Partial $\Delta\mathrm{RMS}_A$ (`fn`) | Partial $\Delta\mathrm{HWHM}_A$ (`fn`) | Partial $\Delta R_{pA}(0.5)$ (`ln` / `fn`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $gg^*\to q\bar q$ | 5.0 | 0.15 | 1.920 | 2.817 | 1.701 | $-8.5\%$ | $-10.4\%$ | $-28.1\%$ / $-16.3\%$ |
| $gg^*\to q\bar q$ | 5.0 | 0.30 | 1.668 | 1.858 | 1.312 | $-7.0\%$ | $-4.2\%$ | $-17.7\%$ / $-15.2\%$ |
| $gg^*\to q\bar q$ | 5.0 | 0.50 | 1.616 | 1.566 | 1.144 | $-4.4\%$ | $-1.2\%$ | $-9.6\%$ / $-12.3\%$ |
| $gg^*\to q\bar q$ | 10.0 | 0.50 | 1.958 | 1.610 | 1.199 | $-2.0\%$ | $-4.0\%$ | $-7.2\%$ / $-6.8\%$ |
| $gg^*\to gg$ | 5.0 | 0.15 | 2.474 | 2.465 | 1.782 | $-7.3\%$ | $-13.6\%$ | $-21.9\%$ / $-10.3\%$ |
| $gg^*\to gg$ | 5.0 | 0.30 | 1.964 | 1.819 | 1.509 | $-8.1\%$ | $-10.0\%$ | $-17.9\%$ / $-10.7\%$ |
| $gg^*\to gg$ | 5.0 | 0.50 | 1.825 | 1.638 | 1.408 | $-7.9\%$ | $-8.4\%$ | $-15.8\%$ / $-10.3\%$ |
| $gg^*\to gg$ | 10.0 | 0.50 | 2.184 | 1.712 | 1.466 | $-2.8\%$ | $-10.0\%$ | $-9.5\%$ / $-6.0\%$ |

*(Note: at $P_\perp = 20\,\mathrm{GeV}$ for $gg^*\to gg$, the scalar HWHM hits the $8.0\,\mathrm{GeV}$ grid ceiling, so only $P_\perp \le 10\,\mathrm{GeV}$ HWHMs are quoted. **NNLL scale-choice spread**, reproduced in `data/impact_study.json` `nnll_direct_PT2_spread`: integrating $S_{\rm tot}(b, P_\perp^2)$ directly up to $P_\perp^2$ — differing at NNLL by $\frac{1}{2}(\sum C_i)(T+U)^2$ and $[P_\perp^2,\hat s]$ running — yields smaller finite-$P_\perp$ peak ratios for $qg^*\to qg$: `ln(s_hat)/sc` vs `direct(P_T^2)/sc` is `1.607` vs `1.229` at $(5,0.5)$, `2.037` vs `1.419` at $(5,0.3)$, `3.158` vs `1.822` at $(5,0.15)$, and `1.667` vs `1.319` at $(10,0.5)$; likewise `pt/sc = 1.715` at $(5,0.5)$ overshoots `direct(P_T^2)/sc = 1.229` by $+40\%$.)*

**Sensitivity to $b_{\max}$ and $C_{\rm NP}$ ($qg^*\to qg$, $P_\perp = 5\,\mathrm{GeV}$, $z = 0.3$, $Q_{s,A}^2=1.0$):**
- $b_{\max} = 1.0, 1.5, 2.0\,\mathrm{GeV}^{-1}$ ($C_{\rm NP}=0$): partial `fn/sc` $= 1.654, 1.626, 1.605$ (`+sat run`: $1.597, 1.573, 1.557$; `+sat fix`: $1.583, 1.558, 1.543$); $\Delta\mathrm{HWHM}$ partial $= -14.9\%, -14.5\%, -13.7\%$ (`+sat run`: $-12.9\%, -12.5\%, -11.9\%$).
- $b_{\max} = 1.5\,\mathrm{GeV}^{-1}$, $C_{\rm NP}=2.3$ (`2512.21466` NP Sudakov): partial `fn/sc` $= 1.414$, **`fn+sat/sc` $= 1.395$ (`run`) / $1.392$ (`fix`)**; $\mathrm{HWHM}$ drops from $4.50$ to $4.06\,\mathrm{GeV}$ (partial, $-9.9\%$) or $4.09\,\mathrm{GeV}$ (`+sat run`, $-9.0\%$).

**Higher-order matrix-exponential and Coulomb/Glauber checks (`qg -> qg`, $z=0.3$, dilute $3\times 3$ basis):**
- Exact $\mathrm{Tr}[H_3 e^{-I_{\rm SL} M_{\rm dil}^T} S_3 e^{-I_{\rm SL} M_{\rm dil}}]/\mathrm{LO}$ vs scalar-ratio $e^{-2 I_{\rm SL} \langle M_{\rm dil}\rangle/\langle S_3\rangle}$: differs by $0.13\%$ ($I_{\rm SL}=0.02$), $0.77\%$ ($0.05$), $2.70\%$ ($0.10$), $8.47\%$ ($0.20$), $18.54\%$ ($0.35$) — clean $\mathcal{O}(I_{\rm SL}^2)$ non-commuting matrix-exponential effect.
- Coulomb/Glauber $i\pi$ phase $M_{\rm coul} = T_1\cdot T_2 + T_3\cdot T_4$: cancels **exactly** at one loop for real symmetric $S^{(0)}, H^{(0)}$ (residual `0.00e+00`), and re-emerges at two loops via the non-vanishing commutator $[\gamma^s_{\rm real}, \gamma^s_{\rm coul}]$ (relative shift $-0.0430, -1.2436, -3.8739$ at $I_{\rm SL}=0.01, 0.05, 0.10$, scaling as $\mathcal{O}(I_{\rm SL}^2\pi^2)$).

---

## 8. Closest Prior Results, Literature Audit & Published Typos Flagged

### Sources Opened and Compared
- **`arXiv:2610.26004v1`** (Caucal & Salazar, Oct 2026): Sec. 3.2.2 states that whether TMD factorization supplemented by CSS resummation for each TMD distribution and fragmentation function can be matched to an NLO small-$x$ calculation for forward two-particle production in $pA$ collisions remains open, and **already explicitly notes that in such processes the soft factor is a matrix in color space, so that Sudakov resummation mixes the different gluon TMDs rather than acting on each of them separately** (citing `arXiv:1405.1105`, `Sun:2014gfa`), while also citing `Duan:2024nlr` (`2407.15960`) and `Marcos-toappear` (ongoing forward $\gamma$+jet saturation study). Accordingly, our novelty claim is strictly limited to what we add beyond `2610.26004` and `1405.1105`: the explicit small-$x$ Wilson-line operator coefficients ($S^{(0)}, M_T, M_U$, twist-4 scaling, and $SU(3)$ Cayley–Hamilton reduction), the additional finite-$N_c$ operators absent at LO ($F_3$, $\mathcal{F}_{gg}^{(4)}$, $\mathrm{Re}(F_3 S_F^*)$ for $N_c\ge 4$) with their MV lattice evaluation, and the explicit $\mathbf{z}\neq\mathbf{x}$ saturation single-log terms for $qg^*\to qg$ and $qg^*\to q\gamma$.
- **`arXiv:1405.1105`** (Sun, Yuan & Yuan, PRL 113, 232001, 2014) & **`arXiv:1506.06170`** (PRD 92, 094007, 2015): Moderate-$x$ $pp$ dijet color-space resummation ($H^{(0)}, S^{(0)}, W_{ij}, \Xi, \gamma^s$), establishing the matrix structure of the soft factor in dijet azimuthal correlations; no small-$x$ Wilson-line TMDs, no TMD FFs, no CGC shockwave calculation. **Typos verified directly from the TeX source of `1506.06170` (`dijet-sudakov.tex`):**
  1. $H^{(0)}_{qg\to qg}$ (lines 1603–1608) gives $\mathrm{Tr}[H^{(0)} S_3] - h_0^{\rm textbook} = \frac{(N_c^2-2)(s^2+u^2)}{2N_c^2 su}$ (`16.6738` vs `17.5016` at $N_c=3, s=1, t=-0.3, u=-0.7$);
  2. $\Xi_{qg\to qg}^{(3,3)}$ (line 2087) prints $(C_A^2-1)(C_F T + \frac{C_A}{2}U)$ instead of $C_A^2 C_F (C_F T + \frac{C_A}{2}U)$ (ratio $8$ vs $12$ at $N_c=3$);
  3. $S^{(1)}(k_t)$ for $qg\to qg$ (lines 2044–2045) swaps $C_A \leftrightarrow C_F$ on $\ln^2(1/R_{1,2}^2)$; $S^{(1)}(b)$ for $gg\to gg$ (line 2164) prints $\frac{C_F+C_A}{2}\frac{\pi^2}{3}$ instead of $C_A\frac{\pi^2}{3}$; $W^{(v)}_{qg\to qg}$ (line 959) omits $C_A$ on $\beta_0$;
  4. $gg\to \bar q q$ labels $3=\bar q, 4=q$ (swapping $T\leftrightarrow U$ relative to $3=q, 4=\bar q$).
- **`arXiv:2512.21466v2`** (Caucal et al., PLB 879, 2026): Eqs. `eq:double-inclusive`, `eq:tmds`, `eq:sqgqg`, `eq:sgggg` use a single scalar Sudakov per channel at $Q^2=\hat s$ with collinear FFs, omitting color-matrix mixing, all $\ln z_i$ terms, new one-loop operators, and $\mathbf{z}\neq\mathbf{x}$ saturation terms. *(Minor typo noted: line 365 — not line 366, which is the genuine $2 W_{gg\to q\bar q}$ term — writes both $\mathcal{F}_{gg}^{(1,2)}$ and $\mathcal{H}_{gg\to q\bar q}^{(1,2)}$ instead of $\mathcal{F}_{qg}^{(1,2)}$ and $\mathcal{H}_{qg\to qg}^{(1,2)}$ in the $h_1\leftrightarrow h_2$ swapped term.)*
- **`arXiv:2405.19404v1`** (Caucal & Salazar, JHEP 12 (2024) 130): DIS dihadrons ($\gamma^*$ colorless; single WW TMD, 1D color space). Our general formula reproduces Eqs. (77)–(78) (`eq:CSS-TMD`, `eq:Sudakov-WW`) identically, and Sec. 2.3 shows why DIS satisfies separate CSS evolution whereas forward $pA$ does not.
- **`arXiv:2612.19884`** (Dai et al., Dec 2026): NLO+PS in $qA\to qg$ single-inclusive spectra using scalar dipole Sudakov only.
- **`arXiv:1308.2993`** (Mueller, Xiao & Yuan, PRD 88, 114010, 2013): Large-$N_c$ double logs for $pA$ photon–jet and dijets (used in Sec. 6.1 as an independent cross-check of the sign and normalization of $R_{13}^{(\gamma)}$ and $R_{14}$).
- **`arXiv:1503.03421`** (Kotko et al.) & **`arXiv:1101.0715`** (Dominguez et al.): LO TMD operators and hard factors (`1503.03421` uses $\mathcal{F}_{gg}^{(3)}=F_{\rm WW}$, $\mathcal{F}_{gg}^{(6)}=F_{\rm WW}|S_F|^2$; `1101.0715` Eq. `dijet` matches our sign of $\mathcal{F}_{gg}^{(2)}$).
- **`arXiv:2407.15960`** (Duan, Kovner & Lublinsky): CSS-JIMWLK Hamiltonian at fixed $x$; **`arXiv:2304.03304`** (Caucal et al., DIS back-to-back dijets at NLO); **`arXiv:2009.11930`** (Iancu & Mulian, real corrections to forward $qA\to qgX$); **`arXiv:1703.06163`** (Xiao, Yuan & Zhou, small-$x$ TMDs); **`arXiv:1001.2977`** (Rogers & Mulders, generalized TMD factorization breakdown); **`arXiv:1112.4405`** (Catani, de Florian & Rodrigo, space-like collinear factorization).

---

## 9. Weakest Step & Open Remnants

1. **Uncomputed $\mathbf{z}\neq\mathbf{x}$ saturation terms for $g^*$-initiated channels (`gg* -> qqbar`, `gg* -> gg`) and finite non-log $\mathcal{O}(\alpha_s)$ virtual coefficient functions:** We proved the exact $\mathbf{z}\neq\mathbf{x}$ single-log formulas for $q+A\to q+g+X$ and $q+A\to q+\gamma+X$, and the exact $\mathbf{z}=\mathbf{x}$ color-matrix formulas for all three channels, so at $q_\perp \sim Q_s$ (and twist-4 $(Q_s/q_\perp)^2$) our $gg^*\to q\bar q$ and $gg^*\to gg$ single-log coefficients and impact numbers are partial ($\mathbf{z}=\mathbf{x}$ only). Finite non-logarithmic $\mathcal{O}(\alpha_s)$ virtual coefficient functions also remain open (`2009.11930` treats real corrections only).
2. **Parton-level MV impact study** (Sec. 7.2) does not include collinear PDF/FF convolutions, rcBK dipole evolution, or all-order finite-$N_c$ evolution of the enlarged non-closed operator basis (for finite $N_c$, `fn` and `fn+sat` use the pole-free one-loop matched formula rather than a matrix exponential on an enlarged operator space).
3. **Trotter discretization in the $SU(3)$ MV lattice:** at $N_{\rm rap}=16$ ($N_{\rm cfg}=6000$), $\langle S_F\rangle = 0.790$ vs exact continuum $0.757$ ($4.3\%$ offset; drops to $2.4\%$ at $N_{\rm rap}=32$, monotonically approaching $0.7573$). Because `F_3/F_2`, `F_gg4/F_WW`, `F_gg5/F_WW` shift weakly between $N_{\rm rap}=16$ and $32$ (`0.830` vs `0.815` for $F_3/F_2$), and $F_3$ itself is a $\sim 1.6\text{–}2.2\%$ peak effect, our quoted impact percentages are robust.
4. **All-order resummation beyond one loop**, including non-global logarithms ($\mathcal{O}(\alpha_s^2)$) and $\mathcal{O}(\alpha_s^2 \pi^2 \ln^2)$ Glauber/Coulomb super-leading-log commutators (illustrated in Sec. 7.2), remains open.

---

## 10. Reproduction Command & Files

From the submission directory (single-core, zero warnings, ~2.3 min runtime):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 compute_pc015083.py
```

Deliverables in this folder:
- `compute_pc015083.py` — complete self-contained verification, exact twist-4 / large-$q_\perp$ scaling, lattice MV, Möbius quadrature, and impact study script.
- `solution.md` — this report.
- `result.json` — structured summary of the revised claim, prior status, verification, and open remnants.
- `RESPONSE.md` — point-by-point response to reviewer requests.
- `data/algebra_checks.json` — exact finite-$N_c$ errors ($N_c=2..5$), $F_3$ independence & Hermiticity, $SU(3)$ Cayley–Hamilton residual, SymPy formulas (incl. DIS separate CSS residual, $qg^*\to q\gamma$ scales, and two-loop $\mathcal{F}_{gg}^{(1)}$ discrepancy), rapidity/eikonal integral checks, and `1506.06170` audit.
- `data/dilute_twist4.json` — exact all-$N_c$ $\mathcal{O}(G^2)$ twist-4 coefficients for all 9 operators (machine precision, $N_c=2,3,4$), small-$r$ coordinate-space scaling, and converged Euler-accelerated large-$q_\perp$ momentum-space ratios ($q_\perp/Q_s = 3..20$).
- `data/mv_lattice.json` — $N_{\rm rap}=4,8,16,32$ convergence, `eps_fd` invariance check, 8-point $r$-scan, $F_3$ separation significances, and $F_3$–$F_1$ crossing point.
- `data/saturation_bsat.json` — conformal Möbius convergence ($N_g=120..480$) and MV vs physical-dipole tables.
- `data/impact_study.json` — Hankel convergence, full 44-row impact scan (incl. `fn+sat` running/fixed $\alpha_s$ for $qg^*\to qg$ and partial $\mathbf{z}=\mathbf{x}$ for all channels), NNLL `direct(P_T^2)` spread, $b_{\max}/C_{\rm NP}$ sensitivity, dilute matrix-exponential comparison, and 1-/2-loop Coulomb/Glauber checks.
